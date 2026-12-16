"""Structure acquisition, chain alignment and pLDDT confidence for the B arm.

The sequence sub-arm (`bcell_scales`) needs nothing but the antigen's residues.
The structure sub-arm needs coordinates, and coordinates arrive by one of three
routes:

  * the user uploads a PDB or mmCIF file;
  * the user gives a UniProt accession and we fetch the AlphaFold model;
  * we take the pasted sequence, checksum it, ask UniProt which entry has that
    exact sequence, and fetch the AlphaFold model for the accession we get back.

The third route is the convenient one and the dangerous one, so this module
spends most of its effort on two guards.

**Numbering.** A structure's residue numbers are whatever the depositor chose.
They agree with "position in the pasted sequence" for AlphaFold models of a
full-length entry and disagree for almost everything else: a construct that
begins at residue 24, a crystal form missing a loop, a chain carrying an
expression tag. Reporting an epitope at structure numbering against a sequence
indexed from 1 is the worst failure mode available to this arm, because the
output looks entirely reasonable. Every structure residue is therefore aligned
to the pasted sequence and carries the sequence position it maps to, or nothing
at all; positions that do not map are dropped rather than guessed.

**Confidence.** AlphaFold stores per-residue pLDDT in the B-factor column. A
region with pLDDT below 50 is one the model is telling you it could not place.
This matters more than it first appears: ElliPro scores *protrusion*, and a
predicted model draws its low-confidence regions as extended, floppy ribbons,
which protrude maximally by construction. Run ElliPro over an AlphaFold model
without looking at pLDDT and it will reliably hand back the regions the model
is least sure about, dressed as its top hits. So pLDDT travels with every
residue and the merge step is expected to use it.

Nothing here predicts anything. Prediction is `bcell_struct_predictors`.
"""

from __future__ import annotations

import gzip
import io
import json
import os
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

# A generic client name. The user's identity is not ours to broadcast.
USER_AGENT = "immunoforge/1.0"

UNIPROT_SEARCH = "https://rest.uniprot.org/uniprotkb/search"
UNIPROT_FASTA = "https://rest.uniprot.org/uniprotkb/{acc}.fasta"
AFDB_API = "https://alphafold.ebi.ac.uk/api/prediction/{acc}"

HTTP_TIMEOUT = 60

# ---------------------------------------------------------------- confidence

#: AlphaFold's own pLDDT bands, as used by the EBI viewer.
PLDDT_BANDS = (
    (90.0, "very high"),
    (70.0, "confident"),
    (50.0, "low"),
    (0.0, "very low"),
)

#: Below this, coordinates are not evidence of anything. AlphaFold's own
#: documentation calls this band "should not be interpreted".
PLDDT_FLOOR = 50.0

#: At or above this, a region is well enough placed to read surface geometry
#: off it without a caveat.
PLDDT_GOOD = 70.0


def plddt_band(value: float) -> str:
    """Name the AlphaFold confidence band a pLDDT value falls in."""
    if value is None or not np.isfinite(value):
        return "unknown"
    for cut, name in PLDDT_BANDS:
        if value >= cut:
            return name
    return "very low"


# ------------------------------------------------------------------- CRC64

def _crc64_table(poly: int = 0xD800000000000000) -> Tuple[int, ...]:
    table = []
    for i in range(256):
        crc = i
        for _ in range(8):
            crc = (crc >> 1) ^ poly if crc & 1 else crc >> 1
        table.append(crc)
    return tuple(table)


_CRC64_TABLE = _crc64_table()


def crc64(seq: str) -> str:
    """The CRC64 checksum UniProt publishes for each sequence.

    ISO 3309, reflected, polynomial 0xD800000000000000 -- the SWISS-PROT
    variant, not CRC-64/XZ and not CRC-64/ECMA. Verified against UniProt's
    published value for P01308 (``C2C3B23B85E520E5``); `test_bcell_structure`
    keeps it verified.
    """
    crc = 0
    for byte in seq.strip().upper().encode("ascii", "ignore"):
        crc = _CRC64_TABLE[(crc ^ byte) & 0xFF] ^ (crc >> 8)
    return f"{crc:016X}"


# -------------------------------------------------------------------- HTTP

#: Retry schedule, in seconds, for a throttled or temporarily failing host.
RETRY_WAITS = (1.0, 3.0, 8.0)


def _get(url: str, *, accept: str = "application/json", retries: int = len(RETRY_WAITS)) -> bytes:
    """Fetch a URL with a generic User-Agent, retrying throttles.

    The EBI rejects urllib's and curl's default agents with a 403, so the
    header is not optional. It names the tool and nothing about the user --
    their identity is not ours to broadcast.

    The EBI also rate-limits: two model downloads in quick succession earn a
    429. That is a normal condition for this arm rather than an error, since a
    multi-protein run fetches several models in a row, so 429 and 5xx are
    retried with a widening wait. A 403 or 404 is not retried; it will not
    become true.
    """
    req = urllib.request.Request(
        url, headers={"User-Agent": USER_AGENT, "Accept": accept}
    )
    last: Optional[Exception] = None
    for attempt in range(retries + 1):
        try:
            with urllib.request.urlopen(req, timeout=HTTP_TIMEOUT) as resp:
                raw = resp.read()
                if resp.headers.get("Content-Encoding") == "gzip":
                    raw = gzip.decompress(raw)
            return raw
        except urllib.error.HTTPError as exc:
            last = exc
            retryable = exc.code == 429 or 500 <= exc.code < 600
            if not retryable or attempt >= retries:
                raise
            wait = RETRY_WAITS[min(attempt, len(RETRY_WAITS) - 1)]
            hdr = exc.headers.get("Retry-After") if exc.headers else None
            if hdr:
                try:
                    wait = max(wait, min(float(hdr), 30.0))
                except ValueError:
                    pass
            time.sleep(wait)
        except urllib.error.URLError as exc:
            last = exc
            if attempt >= retries:
                raise
            time.sleep(RETRY_WAITS[min(attempt, len(RETRY_WAITS) - 1)])
    raise last if last else RuntimeError("unreachable")


class LookupError_(RuntimeError):
    """A structure could not be located. Carries a human-readable reason."""


# ------------------------------------------------------------ UniProt lookup

@dataclass
class UniProtHit:
    accession: str
    entry_name: str
    protein_name: str
    organism: str
    length: int
    reviewed: bool

    @property
    def label(self) -> str:
        star = "reviewed" if self.reviewed else "unreviewed"
        return f"{self.accession} ({self.entry_name}, {self.organism}, {star})"


def _is_reviewed(entry_type: str) -> bool:
    low = (entry_type or "").lower()
    return "reviewed" in low and "unreviewed" not in low


def _parse_uniprot_results(payload: dict) -> List[UniProtHit]:
    hits: List[UniProtHit] = []
    for item in payload.get("results", []) or []:
        desc = item.get("proteinDescription") or {}
        rec = (desc.get("recommendedName") or {}).get("fullName") or {}
        sub = desc.get("submissionNames") or []
        name = rec.get("value") or (
            ((sub[0] or {}).get("fullName") or {}).get("value") if sub else ""
        )
        hits.append(
            UniProtHit(
                accession=item.get("primaryAccession", ""),
                entry_name=item.get("uniProtkbId", ""),
                protein_name=name or "",
                organism=((item.get("organism") or {}).get("scientificName") or ""),
                length=int(((item.get("sequence") or {}).get("length") or 0)),
                # "UniProtKB reviewed (Swiss-Prot)" / "UniProtKB unreviewed
                # (TrEMBL)". Substring order matters: "unreviewed" contains
                # "reviewed".
                reviewed=_is_reviewed(item.get("entryType", "")),
            )
        )
    # Reviewed entries first, then longest -- the full-length parent beats a
    # fragment when both carry the same checksum.
    hits.sort(key=lambda h: (not h.reviewed, -h.length))
    return hits


def uniprot_by_checksum(seq: str) -> List[UniProtHit]:
    """Find UniProt entries whose sequence is *exactly* this one.

    Exact, not similar: the checksum matches the whole sequence or it does not
    match at all. One trailing residue of difference and this returns nothing,
    which is the honest answer -- it means the structure we would have fetched
    is not a structure of this sequence.

    The field is ``checksum``; there is no ``sequence_checksum`` field.
    """
    query = f"checksum:{crc64(seq)}"
    url = (
        UNIPROT_SEARCH
        + "?"
        + urllib.parse.urlencode(
            {
                "query": query,
                "format": "json",
                "size": 25,
                "fields": "accession,id,protein_name,organism_name,length,reviewed",
            }
        )
    )
    try:
        payload = json.loads(_get(url).decode("utf-8"))
    except urllib.error.HTTPError as exc:  # pragma: no cover - network
        raise LookupError_(f"UniProt search failed ({exc.code}).") from exc
    except urllib.error.URLError as exc:  # pragma: no cover - network
        raise LookupError_(f"UniProt is unreachable ({exc.reason}).") from exc
    return _parse_uniprot_results(payload)


_ACC_RE = re.compile(
    r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})$"
)


def looks_like_accession(text: str) -> bool:
    """True for a UniProt accession, by UniProt's own documented pattern."""
    return bool(_ACC_RE.match((text or "").strip().upper()))


def accession_from_fasta_header(header: str) -> str:
    """Pull an accession out of a pasted FASTA header, if there is one."""
    m = re.match(r"^>?\s*(?:sp|tr)\|([A-Z0-9]+)\|", (header or "").strip(), re.I)
    if m:
        return m.group(1).upper()
    first = (header or "").lstrip(">").strip().split()
    if first and looks_like_accession(first[0]):
        return first[0].upper()
    return ""


# ------------------------------------------------------------ AlphaFold fetch

@dataclass
class AlphaFoldEntry:
    accession: str
    version: str
    pdb_url: str
    cif_url: str
    global_plddt: float
    fraction_very_low: float
    sequence: str
    raw: dict = field(repr=False, default_factory=dict)


def alphafold_entry(accession: str) -> AlphaFoldEntry:
    """Ask the AlphaFold DB what model it holds for an accession.

    The API reports the model's own summary confidence, which is worth having
    before anything is downloaded: an entry whose mean pLDDT is in the fifties
    is not a structure to read surface geometry off, and saying so costs one
    request rather than a full prediction run.
    """
    acc = (accession or "").strip().upper()
    if not looks_like_accession(acc):
        raise LookupError_(f"{accession!r} is not a UniProt accession.")
    try:
        payload = json.loads(_get(AFDB_API.format(acc=acc)).decode("utf-8"))
    except urllib.error.HTTPError as exc:
        if exc.code == 404:
            raise LookupError_(
                f"AlphaFold DB holds no model for {acc}."
            ) from exc
        raise LookupError_(f"AlphaFold DB request failed ({exc.code}).") from exc
    except urllib.error.URLError as exc:  # pragma: no cover - network
        raise LookupError_(f"AlphaFold DB is unreachable ({exc.reason}).") from exc

    if not payload:
        raise LookupError_(f"AlphaFold DB holds no model for {acc}.")
    rec = payload[0] if isinstance(payload, list) else payload
    return AlphaFoldEntry(
        accession=acc,
        version=str(rec.get("latestVersion") or rec.get("modelVersion") or ""),
        pdb_url=rec.get("pdbUrl") or "",
        cif_url=rec.get("cifUrl") or "",
        global_plddt=float(rec.get("globalMetricValue") or np.nan),
        fraction_very_low=float(rec.get("fractionPlddtVeryLow") or np.nan),
        sequence=(rec.get("uniprotSequence") or ""),
        raw=rec,
    )


def download(url: str, dest: str) -> str:
    """Download a structure file. Returns the path written."""
    if not url:
        raise LookupError_("No download URL was given.")
    os.makedirs(os.path.dirname(os.path.abspath(dest)) or ".", exist_ok=True)
    try:
        raw = _get(url, accept="*/*")
    except urllib.error.HTTPError as exc:  # pragma: no cover - network
        raise LookupError_(f"Download failed ({exc.code}) for {url}.") from exc
    except urllib.error.URLError as exc:  # pragma: no cover - network
        raise LookupError_(f"Download failed ({exc.reason}).") from exc
    with open(dest, "wb") as fh:
        fh.write(raw)
    return dest


# ------------------------------------------------------------ PDB / mmCIF

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    # Modified residues that are still the parent amino acid for our purposes.
    "MSE": "M", "SEC": "U", "PYL": "O", "HYP": "P", "CSO": "C",
    "PTR": "Y", "SEP": "S", "TPO": "T", "MLY": "K", "KCX": "K",
    "CME": "C", "CSD": "C", "OCS": "C", "M3L": "K", "HIC": "H",
    "FME": "M", "ALY": "K", "ABA": "A", "CGU": "E", "SAC": "S",
}


@dataclass
class Residue:
    """One residue of one chain, as the structure gives it."""

    chain: str
    resseq: int
    icode: str
    resname: str
    aa: str
    plddt: float          # mean B-factor over the residue's atoms
    plddt_ca: float       # the CA atom's B-factor alone
    n_atoms: int
    hetero: bool

    @property
    def key(self) -> str:
        return f"{self.chain}:{self.resseq}{self.icode.strip()}"


@dataclass
class Chain:
    chain_id: str
    residues: List[Residue]

    @property
    def sequence(self) -> str:
        return "".join(r.aa for r in self.residues)

    def __len__(self) -> int:
        return len(self.residues)


@dataclass
class Structure:
    path: str
    chains: Dict[str, Chain]
    fmt: str
    title: str = ""
    is_predicted: bool = False
    warnings: List[str] = field(default_factory=list)

    @property
    def chain_ids(self) -> List[str]:
        return list(self.chains.keys())

    def plddt_array(self, chain_id: str) -> np.ndarray:
        return np.array([r.plddt for r in self.chains[chain_id].residues], float)


def _looks_predicted(path: str, b_values: Sequence[float], title: str) -> bool:
    """Decide whether a B-factor column is really pLDDT.

    Crystallographic B-factors and pLDDT occupy overlapping numeric ranges, so
    there is no clean test. Three signals, any of which is enough: the filename
    is an AlphaFold one, the header says so, or every value sits inside
    [0, 100] with a mean above 25 -- which is true of nearly every predicted
    model and false of most experimental ones, but not reliably enough to be
    the only signal. When this is wrong the cost is a mislabelled confidence
    column, so it is reported rather than assumed.
    """
    base = os.path.basename(path).upper()
    if base.startswith("AF-") or "ALPHAFOLD" in base or base.startswith("MA-"):
        return True
    low = (title or "").lower()
    if "alphafold" in low or "plddt" in low or "esmfold" in low:
        return True
    vals = np.array([v for v in b_values if np.isfinite(v)], float)
    if vals.size == 0:
        return False
    return bool(vals.min() >= 0.0 and vals.max() <= 100.0 and vals.mean() > 25.0)


def parse_pdb(path: str) -> Structure:
    """Parse the first model of a PDB file.

    Only ATOM/HETATM records matter here. Altlocs beyond the first are
    skipped; a second altloc would double-count atoms in the per-residue
    B-factor mean.
    """
    chains: Dict[str, List[Residue]] = {}
    current: Dict[Tuple[str, int, str], Dict] = {}
    order: List[Tuple[str, int, str]] = []
    title_parts: List[str] = []
    all_b: List[float] = []

    with open(path, "r", errors="replace") as fh:
        for line in fh:
            rec = line[:6]
            if rec == "TITLE ":
                title_parts.append(line[10:].strip())
                continue
            if rec in ("ENDMDL",):
                break
            if rec not in ("ATOM  ", "HETATM"):
                continue
            altloc = line[16]
            if altloc not in (" ", "A"):
                continue
            resname = line[17:20].strip().upper()
            aa = THREE_TO_ONE.get(resname)
            if aa is None:
                continue  # water, ligands, nucleotides
            chain_id = line[21].strip() or "A"
            try:
                resseq = int(line[22:26])
            except ValueError:
                continue
            icode = line[26]
            atom = line[12:16].strip()
            try:
                bfac = float(line[60:66])
            except ValueError:
                bfac = float("nan")
            all_b.append(bfac)
            key = (chain_id, resseq, icode)
            slot = current.get(key)
            if slot is None:
                slot = current[key] = {
                    "resname": resname, "aa": aa, "b": [], "ca": float("nan"),
                    "het": rec == "HETATM",
                }
                order.append(key)
            slot["b"].append(bfac)
            if atom == "CA":
                slot["ca"] = bfac

    for key in order:
        chain_id, resseq, icode = key
        slot = current[key]
        bs = [v for v in slot["b"] if np.isfinite(v)]
        chains.setdefault(chain_id, []).append(
            Residue(
                chain=chain_id, resseq=resseq, icode=icode,
                resname=slot["resname"], aa=slot["aa"],
                plddt=float(np.mean(bs)) if bs else float("nan"),
                plddt_ca=slot["ca"], n_atoms=len(slot["b"]), hetero=slot["het"],
            )
        )

    title = " ".join(title_parts).strip()
    return Structure(
        path=path,
        chains={k: Chain(k, v) for k, v in chains.items()},
        fmt="pdb",
        title=title,
        is_predicted=_looks_predicted(path, all_b, title),
    )


_CIF_ATOM_FIELDS = (
    "group_PDB", "label_atom_id", "label_alt_id", "label_comp_id",
    "auth_asym_id", "auth_seq_id", "pdbx_PDB_ins_code", "B_iso_or_equiv",
    "pdbx_PDB_model_num", "label_asym_id", "label_seq_id",
)


def parse_cif(path: str) -> Structure:
    """Parse the atom_site loop of an mmCIF file.

    Enough of mmCIF to read coordinates and B-factors, not a general parser.
    AlphaFold's own CIF files and anything the PDB serves parse; an exotic
    hand-written file may not, and then the PDB route is the fallback.
    """
    cols: Dict[str, int] = {}
    rows: List[List[str]] = []
    in_loop = False
    reading = False
    title = ""
    with open(path, "r", errors="replace") as fh:
        for line in fh:
            s = line.strip()
            if s.startswith("_struct.title"):
                title = s.split(None, 1)[1].strip(" '\"") if len(s.split(None, 1)) > 1 else ""
                continue
            if s == "loop_":
                in_loop, reading, cols = True, False, {}
                continue
            if in_loop and s.startswith("_atom_site."):
                cols[s.split(".", 1)[1]] = len(cols)
                continue
            if cols and s and not s.startswith("_"):
                if s.startswith("#") or s.startswith("loop_"):
                    if reading:
                        break
                    continue
                reading = True
                parts = s.split()
                if len(parts) >= len(cols):
                    rows.append(parts)
                continue
            if reading and (not s or s.startswith("#")):
                break

    if not cols or not rows:
        raise LookupError_(f"No atom_site records found in {os.path.basename(path)}.")

    def col(name: str, row: List[str], default: str = "") -> str:
        i = cols.get(name)
        return row[i] if i is not None and i < len(row) else default

    chains: Dict[str, List[Residue]] = {}
    current: Dict[Tuple[str, int, str], Dict] = {}
    order: List[Tuple[str, int, str]] = []
    all_b: List[float] = []
    first_model = None

    for row in rows:
        model = col("pdbx_PDB_model_num", row, "1")
        if first_model is None:
            first_model = model
        if model != first_model:
            break
        alt = col("label_alt_id", row, ".")
        if alt not in (".", "?", "A"):
            continue
        resname = col("label_comp_id", row).strip().upper()
        aa = THREE_TO_ONE.get(resname)
        if aa is None:
            continue
        chain_id = (col("auth_asym_id", row) or col("label_asym_id", row) or "A").strip()
        raw_seq = col("auth_seq_id", row) or col("label_seq_id", row)
        try:
            resseq = int(raw_seq)
        except ValueError:
            continue
        icode = col("pdbx_PDB_ins_code", row, ".")
        icode = " " if icode in (".", "?", "") else icode
        try:
            bfac = float(col("B_iso_or_equiv", row, "nan"))
        except ValueError:
            bfac = float("nan")
        all_b.append(bfac)
        atom = col("label_atom_id", row).strip().strip('"')
        key = (chain_id, resseq, icode)
        slot = current.get(key)
        if slot is None:
            slot = current[key] = {
                "resname": resname, "aa": aa, "b": [], "ca": float("nan"),
                "het": col("group_PDB", row, "ATOM") == "HETATM",
            }
            order.append(key)
        slot["b"].append(bfac)
        if atom == "CA":
            slot["ca"] = bfac

    for key in order:
        chain_id, resseq, icode = key
        slot = current[key]
        bs = [v for v in slot["b"] if np.isfinite(v)]
        chains.setdefault(chain_id, []).append(
            Residue(
                chain=chain_id, resseq=resseq, icode=icode,
                resname=slot["resname"], aa=slot["aa"],
                plddt=float(np.mean(bs)) if bs else float("nan"),
                plddt_ca=slot["ca"], n_atoms=len(slot["b"]), hetero=slot["het"],
            )
        )

    return Structure(
        path=path,
        chains={k: Chain(k, v) for k, v in chains.items()},
        fmt="cif",
        title=title,
        is_predicted=_looks_predicted(path, all_b, title),
    )


def parse_structure(path: str) -> Structure:
    """Parse a structure file, choosing the parser by content then extension."""
    ext = os.path.splitext(path)[1].lower()
    if ext in (".cif", ".mmcif"):
        return parse_cif(path)
    if ext in (".pdb", ".ent"):
        return parse_pdb(path)
    with open(path, "r", errors="replace") as fh:
        head = fh.read(4096)
    if "_atom_site." in head or head.lstrip().startswith("data_"):
        return parse_cif(path)
    return parse_pdb(path)


# -------------------------------------------------------------- alignment

#: Agreement *within the mapped region*. A structure whose overlapping part
#: disagrees with the pasted sequence this much is a structure of something
#: else, whatever its name says.
MIN_IDENTITY = 0.90

#: How much of the shorter of (chain, sequence) must be in correspondence at
#: all. This is the guard that catches an unrelated protein, which otherwise
#: shows high "identity" across a handful of scattered coincidental matches.
MIN_OVERLAP = 0.60

#: Below this fraction of the sequence covered, structure-based scores exist
#: for too little of the antigen to stand alone; allowed, but flagged.
LOW_COVERAGE = 0.50


@dataclass
class ChainAlignment:
    """How one structure chain lines up with the pasted sequence.

    Four numbers, because "does this structure match this sequence" is four
    questions and collapsing them loses the cases that matter:

    ``identity``        agreement inside the mapped region. Catches the wrong
                        protein, a different isoform, a distant ortholog.
    ``overlap``         how much of the shorter sequence is in correspondence
                        at all. Catches scattered coincidental matches, which
                        can show perfect identity over 30 residues of nothing.
    ``seq_coverage``    how much of the antigen the structure speaks for.
    ``struct_coverage`` how much of the structure the antigen accounts for --
                        low is normal and fine (a cleaved signal peptide, an
                        expression tag, a fusion partner), so it is reported
                        and never used to refuse.

    ``pos`` is the operative output: ``pos[i]`` is the 1-based position in the
    pasted sequence that structure residue ``i`` corresponds to, or 0 where it
    corresponds to nothing. Predictions on unmapped residues are discarded, not
    renumbered by assumption.
    """

    chain_id: str
    pos: np.ndarray
    identity: float
    overlap: float
    seq_coverage: float
    struct_coverage: float
    n_matched: int
    n_mismatched: int
    n_unmapped: int
    offset_uniform: Optional[int]
    notes: List[str] = field(default_factory=list)

    @property
    def n_aligned(self) -> int:
        return self.n_matched + self.n_mismatched

    @property
    def ok(self) -> bool:
        return self.identity >= MIN_IDENTITY and self.overlap >= MIN_OVERLAP

    @property
    def reason(self) -> str:
        """Why this chain was rejected, or an empty string if it was not."""
        if self.identity < MIN_IDENTITY:
            return (f"only {self.identity:.0%} identity in the mapped region "
                    f"(threshold {MIN_IDENTITY:.0%})")
        if self.overlap < MIN_OVERLAP:
            return (f"only {self.overlap:.0%} of it corresponds to the sequence "
                    f"at all (threshold {MIN_OVERLAP:.0%})")
        return ""

    def seq_positions(self) -> np.ndarray:
        return np.unique(self.pos[self.pos > 0])


def align_chain(chain: Chain, seq: str, *, chain_id: str = "") -> ChainAlignment:
    """Map a structure chain onto the pasted sequence.

    Exact-block matching rather than a scoring aligner. That is a deliberate
    choice: anything below 90% identity is refused anyway, and inside that band
    block matching is exact where a scoring aligner would add its own guesses
    at the gap edges. Blocks handle the cases that actually occur -- a
    construct numbered from 24, a crystal form missing a surface loop, a
    cleaved signal peptide, an expression tag.

    Between two matched blocks, an equal-length gap on both sides is a run of
    point substitutions: those residues are mapped and counted as mismatches,
    because their position is unambiguous. An unequal gap is an indel and those
    residues are left unmapped, because their position is not.

    ``autojunk`` is off. With it on, difflib treats any element appearing in
    more than 1% of a sequence over 200 long as noise -- for a protein, most of
    the alphabet -- and would quietly wreck the mapping on exactly the chains
    most worth getting right.
    """
    import difflib

    sseq = chain.sequence
    cid = chain_id or chain.chain_id
    pos = np.zeros(len(sseq), dtype=int)
    notes: List[str] = []

    if not sseq or not seq:
        return ChainAlignment(cid, pos, 0.0, 0.0, 0.0, 0.0, 0, 0, len(sseq),
                              None, ["Chain or sequence is empty."])

    matcher = difflib.SequenceMatcher(None, sseq, seq, autojunk=False)
    blocks = [b for b in matcher.get_matching_blocks() if b.size > 0]

    n_matched = 0
    for b in blocks:
        pos[b.a:b.a + b.size] = np.arange(b.b + 1, b.b + b.size + 1)
        n_matched += b.size

    n_mismatched = 0
    for prev, nxt in zip(blocks, blocks[1:]):
        a0, b0 = prev.a + prev.size, prev.b + prev.size
        gap_s, gap_q = nxt.a - a0, nxt.b - b0
        if gap_s > 0 and gap_s == gap_q:
            pos[a0:a0 + gap_s] = np.arange(b0 + 1, b0 + gap_s + 1)
            n_mismatched += gap_s

    n_aligned = n_matched + n_mismatched
    n_unmapped = int((pos == 0).sum())
    shorter = min(len(sseq), len(seq))

    identity = (n_matched / n_aligned) if n_aligned else 0.0
    overlap = n_aligned / shorter if shorter else 0.0
    seq_coverage = len(np.unique(pos[pos > 0])) / len(seq)
    struct_coverage = n_aligned / len(sseq)

    mapped = np.flatnonzero(pos > 0)
    offset_uniform = None
    if mapped.size:
        deltas = pos[mapped] - (mapped + 1)
        if np.all(deltas == deltas[0]):
            offset_uniform = int(deltas[0])

    al = ChainAlignment(
        chain_id=cid, pos=pos, identity=identity, overlap=overlap,
        seq_coverage=seq_coverage, struct_coverage=struct_coverage,
        n_matched=n_matched, n_mismatched=n_mismatched, n_unmapped=n_unmapped,
        offset_uniform=offset_uniform, notes=notes,
    )

    if not al.ok:
        notes.append(f"Chain {cid} rejected: {al.reason}.")
        return al

    if n_mismatched:
        notes.append(
            f"Chain {cid}: {n_mismatched} residue(s) differ from the pasted "
            f"sequence but sit at unambiguous positions; mapped and flagged."
        )
    if n_unmapped:
        notes.append(
            f"Chain {cid}: {n_unmapped} structure residue(s) map to no sequence "
            f"position and are excluded from predictions."
        )
    if offset_uniform not in (None, 0):
        notes.append(
            f"Chain {cid} is numbered with a constant offset of "
            f"{offset_uniform:+d} against the pasted sequence."
        )
    if seq_coverage < LOW_COVERAGE:
        notes.append(
            f"Chain {cid} covers only {seq_coverage:.0%} of the sequence; "
            f"structure-based scores exist for that part alone."
        )
    return al


def best_chain(structure: Structure, seq: str) -> Tuple[str, ChainAlignment, List[ChainAlignment]]:
    """Pick the chain that best represents the pasted sequence.

    A homomultimer is the common case and any chain will do. A complex with an
    unrelated partner is the case that matters, and there the partner chains
    fall below the thresholds and are discarded rather than scored.
    """
    alignments = [align_chain(ch, seq, chain_id=cid)
                  for cid, ch in structure.chains.items()]
    if not alignments:
        raise LookupError_("The structure contains no protein chains.")
    usable = [a for a in alignments if a.ok]
    if not usable:
        best = max(alignments, key=lambda a: (a.overlap, a.identity))
        raise LookupError_(
            f"No chain of {os.path.basename(structure.path)} matches the pasted "
            f"sequence (best was chain {best.chain_id}: {best.reason}). Check "
            f"that the structure and the sequence are the same protein."
        )
    pick = max(usable, key=lambda a: (a.seq_coverage, a.identity))
    return pick.chain_id, pick, alignments


def residue_frame(structure: Structure, chain_id: str, alignment: ChainAlignment):
    """Per-residue table for one aligned chain, indexed by sequence position.

    The structure's contribution to the B arm's residue grain: where each
    residue sits in the sequence, what the structure calls it, and how much the
    model believes its own coordinates.
    """
    import pandas as pd

    chain = structure.chains[chain_id]
    rows = []
    for res, p in zip(chain.residues, alignment.pos):
        if p <= 0:
            continue
        rows.append({
            "Position": int(p),
            "Struct_Residue": res.aa,
            "Struct_Chain": res.chain,
            "Struct_Resnum": res.resseq,
            "Struct_Icode": res.icode.strip(),
            "Struct_Resname": res.resname,
            "pLDDT": res.plddt if structure.is_predicted else np.nan,
            "B_Factor": np.nan if structure.is_predicted else res.plddt,
            "pLDDT_Band": plddt_band(res.plddt) if structure.is_predicted else "",
            "Low_Confidence": bool(
                structure.is_predicted and np.isfinite(res.plddt)
                and res.plddt < PLDDT_FLOOR
            ),
        })
    df = pd.DataFrame(rows)
    if df.empty:
        return df
    return df.sort_values("Position").reset_index(drop=True)


def confidence_summary(df) -> Dict[str, float]:
    """Summarise a residue frame's confidence, for the run's warnings.

    Reported whether or not anything is gated, because "this model is mostly
    disorder" is the single most useful thing to know before reading a
    structure-based epitope list.
    """
    import pandas as pd

    if df is None or len(df) == 0 or not np.isfinite(df["pLDDT"]).any():
        return {}
    p = df["pLDDT"].to_numpy(float)
    finite = p[np.isfinite(p)]
    return {
        "n": int(finite.size),
        "mean": float(finite.mean()),
        "median": float(np.median(finite)),
        "frac_very_low": float((finite < PLDDT_FLOOR).mean()),
        "frac_good": float((finite >= PLDDT_GOOD).mean()),
    }


# --------------------------------------------------------------- resolver

@dataclass
class Acquisition:
    """The outcome of trying to get coordinates for one antigen."""

    protein: str
    route: str                      # upload | accession | checksum
    path: str = ""
    structure: Optional[Structure] = None
    chain_id: str = ""
    alignment: Optional[ChainAlignment] = None
    accession: str = ""
    model_version: str = ""
    global_plddt: float = float("nan")
    candidates: List[UniProtHit] = field(default_factory=list)
    warnings: List[str] = field(default_factory=list)
    error: str = ""

    @property
    def ok(self) -> bool:
        return bool(self.structure and self.chain_id and not self.error)


def resolve_structure(
    protein: str,
    seq: str,
    *,
    cache_dir: str,
    upload_path: str = "",
    accession: str = "",
    allow_fetch: bool = True,
) -> Acquisition:
    """Get coordinates for one antigen, by whichever route is available.

    Order is upload, then explicit accession, then checksum lookup -- most
    specific first, because an uploaded file is the user telling us exactly
    what they want scored and no amount of database agreement overrides that.

    Every route ends in the same place: a parsed structure with one chain
    chosen and aligned to the pasted sequence, or an ``error`` saying why not.
    Failure here is not fatal to a run; the sequence sub-arm does not need
    coordinates, so the structure sub-arm simply does not contribute.
    """
    acq = Acquisition(protein=protein, route="")

    # ---- route 1: an uploaded file
    if upload_path:
        acq.route = "upload"
        acq.path = upload_path
        if not os.path.exists(upload_path):
            acq.error = f"Uploaded structure for {protein} is missing."
            return acq
    else:
        # ---- route 2: an accession the user gave
        acc = (accession or "").strip().upper()
        if acc and not looks_like_accession(acc):
            acq.error = f"{accession!r} is not a UniProt accession."
            return acq

        # ---- route 3: find the accession from the sequence itself
        if not acc:
            if not allow_fetch:
                acq.error = (
                    "No structure was uploaded and structure lookup is off, so "
                    f"{protein} has no coordinates."
                )
                return acq
            acq.route = "checksum"
            try:
                hits = uniprot_by_checksum(seq)
            except LookupError_ as exc:
                acq.error = str(exc)
                return acq
            acq.candidates = hits
            if not hits:
                acq.error = (
                    f"No UniProt entry has exactly this sequence, so {protein} "
                    "cannot be matched to an AlphaFold model automatically. The "
                    "usual reason is that the pasted sequence is a mature chain, "
                    "a domain or a construct, while UniProt stores the "
                    "precursor: the checksum covers the whole sequence, so one "
                    "cleaved signal peptide is enough to miss. Give the "
                    "precursor's accession or upload a structure -- either "
                    "route aligns to the pasted sequence and carries the "
                    "numbering offset, so a mature chain is handled correctly."
                )
                return acq
            reviewed = [h for h in hits if h.reviewed]
            pool = reviewed or hits
            acc = pool[0].accession
            if len(pool) > 1:
                others = ", ".join(h.label for h in pool[1:4])
                acq.warnings.append(
                    f"{protein}: {len(pool)} UniProt entries share this exact "
                    f"sequence. Using {pool[0].label}; also matched {others}. "
                    "The models differ, the sequence does not."
                )
            if not reviewed:
                acq.warnings.append(
                    f"{protein}: only unreviewed (TrEMBL) entries match this "
                    "sequence, so the accession is less certain than usual."
                )
        else:
            acq.route = "accession"

        if not allow_fetch:
            acq.error = f"Structure lookup is off, so {protein} has no coordinates."
            return acq

        acq.accession = acc
        try:
            entry = alphafold_entry(acc)
        except LookupError_ as exc:
            acq.error = str(exc)
            return acq
        acq.model_version = entry.version
        acq.global_plddt = entry.global_plddt

        if entry.sequence and entry.sequence != seq:
            acq.warnings.append(
                f"{protein}: the AlphaFold model for {acc} is of a sequence that "
                "differs from the one pasted; alignment decides what is usable."
            )

        dest = os.path.join(cache_dir, f"AF-{acc}-F1-model_v{entry.version or 'x'}.pdb")
        if not os.path.exists(dest):
            try:
                download(entry.pdb_url or entry.cif_url, dest)
            except LookupError_ as exc:
                acq.error = str(exc)
                return acq
        acq.path = dest

    # ---- common tail: parse, choose a chain, align
    try:
        structure = parse_structure(acq.path)
    except LookupError_ as exc:
        acq.error = str(exc)
        return acq
    except (OSError, ValueError) as exc:
        acq.error = f"Could not read {os.path.basename(acq.path)}: {exc}"
        return acq

    acq.structure = structure
    try:
        chain_id, alignment, _ = best_chain(structure, seq)
    except LookupError_ as exc:
        acq.error = str(exc)
        return acq

    acq.chain_id = chain_id
    acq.alignment = alignment
    acq.warnings.extend(alignment.notes)

    if structure.is_predicted:
        conf = confidence_summary(residue_frame(structure, chain_id, alignment))
        if conf:
            if conf["frac_very_low"] >= 0.5:
                acq.warnings.append(
                    f"{protein}: {conf['frac_very_low']:.0%} of this model's "
                    f"residues are pLDDT < {PLDDT_FLOOR:.0f} (mean "
                    f"{conf['mean']:.0f}). Surface-geometry predictors score "
                    "protrusion, and a low-confidence region is drawn as an "
                    "extended loop, so such regions tend to score high for a "
                    "reason that is not biology. Treat structure-based hits "
                    "here as unsupported unless the sequence sub-arm agrees."
                )
            elif conf["frac_very_low"] >= 0.2:
                acq.warnings.append(
                    f"{protein}: {conf['frac_very_low']:.0%} of this model's "
                    f"residues are pLDDT < {PLDDT_FLOOR:.0f}; hits inside them "
                    "are flagged rather than trusted."
                )
    elif acq.route == "upload":
        acq.warnings.append(
            f"{protein}: the uploaded structure does not look like a predicted "
            "model, so its B-factor column is read as crystallographic B and no "
            "pLDDT confidence gate is applied."
        )
    return acq
