#!/usr/bin/env python3
"""
Peptide encoding for the advanced binding models.

Two ideas the simple flat encoding in `model.py` misses:

1. **Binding register.** An MHC class II groove is open at both ends, so a
   13-25mer is bound by a 9-residue CORE whose position in the peptide is not
   known in advance. Encoding a fixed 15-mer left-aligned therefore smears
   nine anchor positions across fifteen columns and the motif never sharpens.
   The fix (NN-align / NetMHCIIpan) is to encode a 9-mer core at a given
   OFFSET, plus summary features of the peptide flanking regions, and to let
   the model choose the offset.

2. **Variable length is data, not noise.** `model.py` keeps only the canonical
   length and discards 24% of class I rows (10- and 11-mers) and 23% of
   class II rows. A core at an offset handles any length >= 9.

Feature block per (peptide, offset):

    core BLOSUM62            9 x 20 = 180
    core physicochemical     9 x  5 =  45
    N-flank BLOSUM mean           20
    C-flank BLOSUM mean           20
    flank lengths + peptide len    3
                                 ---
                                 268
"""
from pathlib import Path

import numpy as np

AAS = "ACDEFGHIKLMNPQRSTVWY"
AA_IDX = {a: i for i, a in enumerate(AAS)}
CORE = 9
FLANK = 3          # residues of peptide flanking region summarised each side

# BLOSUM62, rows ordered as AAS, scaled to ~unit range.
BLOSUM62 = np.array([
    [4,0,-2,-1,-2,0,-2,-1,-1,-1,-1,-2,-1,-1,-1,1,0,0,-3,-2],
    [0,9,-3,-4,-2,-3,-3,-1,-3,-1,-1,-3,-3,-3,-3,-1,-1,-1,-2,-2],
    [-2,-3,6,2,-3,-1,-1,-3,-1,-4,-3,1,-1,0,-2,0,-1,-3,-4,-3],
    [-1,-4,2,5,-3,-2,0,-3,1,-3,-2,0,-1,2,0,0,-1,-2,-3,-2],
    [-2,-2,-3,-3,6,-3,-1,0,-3,0,0,-3,-4,-3,-3,-2,-2,-1,1,3],
    [0,-3,-1,-2,-3,6,-2,-4,-2,-4,-3,0,-2,-2,-2,0,-2,-3,-2,-3],
    [-2,-3,-1,0,-1,-2,8,-3,-1,-3,-2,1,-2,0,0,-1,-2,-3,-2,2],
    [-1,-1,-3,-3,0,-4,-3,4,-3,2,1,-3,-3,-3,-3,-2,-1,3,-3,-1],
    [-1,-3,-1,1,-3,-2,-1,-3,5,-2,-1,0,-1,1,2,0,-1,-2,-3,-2],
    [-1,-1,-4,-3,0,-4,-3,2,-2,4,2,-3,-3,-2,-2,-2,-1,1,-2,-1],
    [-1,-1,-3,-2,0,-3,-2,1,-1,2,5,-2,-2,0,-1,-1,-1,1,-1,-1],
    [-2,-3,1,0,-3,0,1,-3,0,-3,-2,6,-2,0,0,1,0,-3,-4,-2],
    [-1,-3,-1,-1,-4,-2,-2,-3,-1,-3,-2,-2,7,-1,-2,-1,-1,-2,-4,-3],
    [-1,-3,0,2,-3,-2,0,-3,1,-2,0,0,-1,5,1,0,-1,-2,-2,-1],
    [-1,-3,-2,0,-3,-2,0,-3,2,-2,-1,0,-2,1,5,-1,-1,-3,-3,-2],
    [1,-1,0,0,-2,0,-1,-2,0,-2,-1,1,-1,0,-1,4,1,-2,-3,-2],
    [0,-1,-1,-1,-2,-2,-2,-1,-1,-1,-1,0,-1,-1,-1,1,5,0,-2,-2],
    [0,-1,-3,-2,-1,-3,-3,3,-2,1,1,-3,-2,-2,-3,-2,0,4,-3,-1],
    [-3,-2,-4,-3,1,-2,-2,-3,-3,-2,-1,-4,-4,-2,-3,-3,-2,-3,11,2],
    [-2,-2,-3,-2,3,-3,2,-1,-2,-1,-1,-2,-3,-1,-2,-2,-2,-1,2,7],
], dtype=np.float32) / 4.0

# Five orthogonal physicochemical scales, each standardised across the 20
# residues. Trees can only split on what is in the columns; hydrophobicity and
# volume are what MHC pockets actually select on, and BLOSUM only encodes them
# implicitly through substitution frequency.
_HYDRO = dict(zip("AVLIPFMWGSTCYNQDEKRH",      # Kyte-Doolittle
    [1.8,4.2,3.8,4.5,-1.6,2.8,1.9,-0.9,-0.4,-0.8,
     -0.7,2.5,-1.3,-3.5,-3.5,-3.5,-3.5,-3.9,-4.5,-3.2]))
_VOL = dict(zip("GASCDPNTEVQHMILKRFYW",         # residue volume A^3
    [60.1,88.6,89.0,108.5,111.1,112.7,114.1,116.1,138.4,140.0,
     143.8,153.2,162.9,166.7,166.7,168.6,173.4,189.9,193.6,227.8]))
_CHARGE = {a: 0.0 for a in AAS}
_CHARGE.update({"D": -1.0, "E": -1.0, "K": 1.0, "R": 1.0, "H": 0.5})
_POLAR = dict(zip("ARNDCQEGHILKMFPSTWYV",       # Grantham polarity
    [8.1,10.5,11.6,13.0,5.5,10.5,12.3,9.0,10.4,5.2,
     4.9,11.3,5.7,5.2,8.0,9.2,8.6,5.4,6.2,5.9]))
_HELIX = dict(zip("AELMQKRHVIWFYCTGNPSD",       # Chou-Fasman helix propensity
    [1.42,1.51,1.21,1.45,1.11,1.16,0.98,1.00,1.06,1.08,
     1.08,1.13,0.69,0.70,0.83,0.57,0.67,0.57,0.77,1.01]))


def _phys_matrix():
    M = np.zeros((20, 5), dtype=np.float32)
    for i, a in enumerate(AAS):
        M[i] = (_HYDRO.get(a, 0.0), _VOL.get(a, 140.0),
                _CHARGE.get(a, 0.0), _POLAR.get(a, 9.0), _HELIX.get(a, 1.0))
    M -= M.mean(0)
    sd = M.std(0); sd[sd == 0] = 1.0
    return M / sd


PHYS = _phys_matrix()
NPHYS = PHYS.shape[1]
FEAT = CORE * 20 + CORE * NPHYS + 20 + 20 + 3


def n_offsets(length, core=CORE):
    """How many 9-mer registers a peptide of this length admits."""
    return max(1, length - core + 1)


def encode_cores(peptides, offsets, core=CORE):
    """
    Encode one (peptide, offset) pair per row.

    `offsets` is the 0-based start of the core in each peptide. A peptide
    shorter than `core` is left-padded with zeros, which the model reads as
    "no residue" rather than as any particular amino acid.
    """
    n = len(peptides)
    X = np.zeros((n, FEAT), dtype=np.float32)
    b_end = core * 20
    p_end = b_end + core * NPHYS
    for i, (pep, o) in enumerate(zip(peptides, offsets)):
        L = len(pep)
        o = int(min(max(o, 0), max(L - core, 0)))
        for j in range(core):
            k = o + j
            if k >= L:
                break
            idx = AA_IDX.get(pep[k])
            if idx is None:
                continue
            X[i, j * 20:(j + 1) * 20] = BLOSUM62[idx]
            X[i, b_end + j * NPHYS:b_end + (j + 1) * NPHYS] = PHYS[idx]

        # peptide flanking regions: mean BLOSUM row over up to FLANK residues
        for side, (lo, hi) in enumerate(((max(0, o - FLANK), o),
                                         (o + core, min(L, o + core + FLANK)))):
            acc = np.zeros(20, dtype=np.float32)
            cnt = 0
            for k in range(lo, hi):
                idx = AA_IDX.get(pep[k])
                if idx is not None:
                    acc += BLOSUM62[idx]
                    cnt += 1
            if cnt:
                X[i, p_end + side * 20:p_end + (side + 1) * 20] = acc / cnt

        X[i, p_end + 40] = min(o, 9) / 9.0                  # N-flank length
        X[i, p_end + 41] = min(max(L - o - core, 0), 9) / 9.0  # C-flank length
        X[i, p_end + 42] = min(L, 25) / 25.0                # peptide length
    return X


def expand_all_offsets(peptides, core=CORE):
    """
    Every register of every peptide, for scanning at prediction time.

    Returns (row_index, offset, X) where row_index maps each encoded row back
    to its peptide, so a max/soft-max pool over registers is a grouped
    reduction on `row_index`.
    """
    idx, offs = [], []
    for i, pep in enumerate(peptides):
        for o in range(n_offsets(len(pep), core)):
            idx.append(i)
            offs.append(o)
    idx = np.asarray(idx, dtype=np.int64)
    offs = np.asarray(offs, dtype=np.int64)
    X = encode_cores([peptides[i] for i in idx], offs, core)
    return idx, offs, X


def pool_max(idx, scores, n):
    """Per-peptide best register, and which register won."""
    best = np.full(n, -np.inf, dtype=np.float64)
    arg = np.zeros(n, dtype=np.int64)
    for r, (i, s) in enumerate(zip(idx, scores)):
        if s > best[i]:
            best[i] = s
            arg[i] = r
    return best, arg


# --------------------------------------------------------------------------
# allele representation
# --------------------------------------------------------------------------
import re as _re


class AlleleEncoder:
    """
    Hierarchical allele features, replacing a flat one-hot.

    A one-hot over training alleles cannot transfer to an allele it has never
    seen - there is no column to put it in - and a fallback to index 0 is
    worse than useless: it scores the new allele as if it were whichever
    allele happens to be first. Measured on mass-spectrometry eluted ligands,
    that is exactly what happened. On the nine alleles in the training set the
    model reached ROC-AUC 0.90-0.98; on alleles outside it, 0.54-0.76.

    So the allele is encoded at three levels of specificity:

        locus        HLA-A, HLA-B, HLA-C, HLA-DRB1, H2-K, ...
        group        the first field, e.g. B*44 - shared by B*44:02 and B*44:03
        allele       the exact allele

    A trained allele lights up all three. An unseen allele lights up the two
    coarser ones and degrades to its group's or locus's average motif instead
    of to an arbitrary allele's. Groups matter because MHC alleles within a
    first-field group share most of their binding pocket; this is the cheap,
    offline approximation to a pseudo-sequence encoding.
    """

    def __init__(self, alleles):
        self.alleles = list(dict.fromkeys(alleles))
        self.loci = sorted({self.locus(a) for a in self.alleles})
        self.groups = sorted({self.group(a) for a in self.alleles})
        self._li = {k: i for i, k in enumerate(self.loci)}
        self._gi = {k: i for i, k in enumerate(self.groups)}
        self._ai = {k: i for i, k in enumerate(self.alleles)}
        self.dim = len(self.loci) + len(self.groups) + len(self.alleles)

    @staticmethod
    def locus(a):
        a = str(a)
        m = _re.match(r"^([A-Za-z0-9]+-[A-Za-z0-9]+)", a.replace("*", "-"))
        if m:
            return m.group(1).split("-")[0] + "-" + m.group(1).split("-")[1]
        return a.split("*")[0] or "unknown"

    @staticmethod
    def group(a):
        a = str(a)
        if "*" in a:
            head, rest = a.split("*", 1)
            return f"{head}*{rest.split(':')[0]}"
        return a

    def transform(self, alleles):
        A = np.zeros((len(alleles), self.dim), dtype=np.float32)
        off_g = len(self.loci)
        off_a = off_g + len(self.groups)
        for i, a in enumerate(alleles):
            li = self._li.get(self.locus(a))
            if li is not None:
                A[i, li] = 1.0
            gi = self._gi.get(self.group(a))
            if gi is not None:
                A[i, off_g + gi] = 1.0
            ai = self._ai.get(a)
            if ai is not None:
                A[i, off_a + ai] = 1.0
        return A

    def coverage(self, allele):
        """Which levels an allele matches: for reporting, not for scoring."""
        return {"locus": self.locus(allele) in self._li,
                "group": self.group(allele) in self._gi,
                "allele": allele in self._ai}


# ---------------------------------------------------------------------------
# Pseudo-sequence allele encoding
# ---------------------------------------------------------------------------
class PseudoEncoder:
    """Describe an allele by its groove residues, not by its name.

    AlleleEncoder above is a hierarchy of names - locus, first field, exact
    allele - and a name carries no information about how the molecule grips a
    peptide. So an allele outside the training set gets a locus-level vector
    and nothing more, which is why zero-shot transfer failed: top-1%
    precision 0.84 on a trained allele against 0.12 on an unseen one, at
    Wilcoxon p = 0.45 against chance.

    This encodes the peptide-binding domain instead, taken from the
    IPD-IMGT/HLA protein alignments (harvest_mhc.py). Two alleles with
    similar grooves get similar vectors whether or not either was trained on,
    which is the property the hierarchy could not have.

    Positions are chosen by how variable they are across the alleles of that
    locus - the conserved ones carry no signal and cost parameters - and each
    is encoded by the same physicochemical scales used for peptides, which is
    5 numbers rather than a 20-wide one-hot.
    """

    def __init__(self, alleles, table, n_positions=40, min_entropy=0.1):
        self.alleles = list(dict.fromkeys(alleles))
        self.n_positions = n_positions
        self.min_entropy = min_entropy
        self.table = table
        self.positions = {}          # locus -> [position index]
        self._vec = {}               # allele -> np.ndarray
        self._build()
        self.dim = self.n_positions * PHYS.shape[1]

    # -- allele naming ------------------------------------------------------
    @staticmethod
    def mhc_class(locus):
        return "II" if str(locus).startswith(("DR", "DQ", "DP")) else "I"

    @staticmethod
    def key(allele):
        """'HLA-A*02:01' or 'A*02:01:01:01' -> ('A', '02:01')."""
        a = str(allele).replace("HLA-", "").strip()
        if "*" not in a:
            return None, None
        locus, rest = a.split("*", 1)
        fields = rest.split(":")
        if len(fields) < 2:
            return locus, None
        return locus, ":".join(fields[:2])

    @classmethod
    def index_table(cls, table):
        """{(locus, 'xx:yy'): domain sequence}, first allele of each group."""
        out = {}
        for allele, locus, dom in zip(table.allele, table.locus, table.domain):
            loc, two = cls.key(allele)
            if two is None:
                continue
            out.setdefault((loc, two), dom)
        return out

    # -- construction -------------------------------------------------------
    def _build(self):
        idx = self.index_table(self.table)
        self._index = idx
        # One position set per CLASS, not per locus. A, B and C share the
        # alpha1/alpha2 numbering and the DRB/DQB/DPB beta1 chains share
        # theirs, so pooling them gives a single comparable vector: feature k
        # means the same residue position whichever locus the allele is from.
        # Per-locus sets gave different widths (A 40, C 33, DRB1 37) and a
        # feature vector whose meaning changed with the allele.
        by_locus = {}
        for (loc, two), dom in idx.items():
            by_locus.setdefault(self.mhc_class(loc), []).append(dom)

        for loc, doms in by_locus.items():
            n = min(len(d) for d in doms)
            ent = []
            for i in range(n):
                col = [d[i] for d in doms if d[i] in AA_IDX]
                if not col:
                    ent.append((0.0, i))
                    continue
                _, counts = np.unique(col, return_counts=True)
                p = counts / counts.sum()
                ent.append((float(-(p * np.log(p)).sum()), i))
            ent.sort(key=lambda t: -t[0])
            keep = [i for e, i in ent
                    if e >= self.min_entropy][:self.n_positions]
            self.positions[loc] = sorted(keep)

        for a in self.alleles:
            v = self.vector(a)
            if v is not None:
                self._vec[a] = v

    def vector(self, allele):
        """Physicochemical encoding of this allele's groove, or None."""
        loc, two = self.key(allele)
        if loc is None:
            return None
        cls = self.mhc_class(loc)
        if cls not in self.positions:
            return None
        dom = self._index.get((loc, two))
        if dom is None:
            return None
        pos = self.positions[cls]
        w = PHYS.shape[1]
        # Fixed width for every allele of every locus, so a class I and a
        # class II vector can sit in the same feature matrix.
        out = np.zeros(self.n_positions * w, dtype=np.float32)
        for k, i in enumerate(pos):
            if i < len(dom):
                j = AA_IDX.get(dom[i])
                if j is not None:
                    out[k * w:(k + 1) * w] = PHYS[j]
        return out

    # -- use ----------------------------------------------------------------
    def transform(self, alleles):
        """(n, dim). An allele with no sequence gets zeros, and says so."""
        out = np.zeros((len(alleles), self.dim), dtype=np.float32)
        for i, a in enumerate(alleles):
            v = self._vec.get(a)
            if v is None:
                v = self.vector(a)
                if v is not None:
                    self._vec[a] = v
            if v is not None:
                out[i] = v
        return out

    def covers(self, allele):
        return self.vector(allele) is not None

    def coverage(self, allele):
        """Same keys AlleleEncoder reports, plus whether a groove is known.

        The stratification callers already do - trained allele / same first
        field / same locus / nothing - stays meaningful here: it still says
        how close the training set got. What changes is that an allele
        outside it is no longer featureless, so `has_sequence` is the new
        question and is reported beside the old ones.
        """
        loc, two = self.key(allele)
        trained = {self.key(a) for a in self.alleles}
        exact = (loc, two) in trained
        group = any(l == loc and t and two and t.split(":")[0] == two.split(":")[0]
                    for l, t in trained)
        locus = any(l == loc for l, _t in trained)
        return {"locus": locus, "group": group, "allele": exact,
                "field": two, "mhc_class": self.mhc_class(loc) if loc else None,
                "has_sequence": self.covers(allele)}


class HybridEncoder:
    """Groove residues AND the allele's identity.

    Pseudo-sequences alone improved ROC-AUC on alleles outside the training
    set (+0.079 on wholly unseen ones) but COST precision in the top 1%
    (-0.042 there, -0.083 at locus-only, -0.023 even on trained alleles).
    Ordering the whole list better while blurring its head is the wrong
    trade for shortlisting, which is what the top 1% is for.

    The likely reason is that 200 continuous features let the model
    interpolate between alleles and lose the sharp, allele-specific peaks a
    one-hot preserves where there is plenty of data. So this keeps both: the
    groove description, which transfers, and the identity, which does not
    transfer but is precise where it applies.
    """

    def __init__(self, pseudo, hierarchy):
        self.pseudo = pseudo
        self.hierarchy = hierarchy
        self.alleles = hierarchy.alleles
        self.dim = pseudo.dim + hierarchy.dim

    def transform(self, alleles):
        return np.hstack([self.pseudo.transform(alleles),
                          self.hierarchy.transform(alleles)])

    def coverage(self, allele):
        c = self.hierarchy.coverage(allele)
        c["has_sequence"] = self.pseudo.covers(allele)
        return c


def load_pseudo(alleles, path=None, n_positions=40):
    """PseudoEncoder from the harvested table, or None if it is absent."""
    import pandas as pd
    p = Path(path) if path else (Path(__file__).resolve().parent
                                 / "data" / "mhc_pseudo.csv")
    if not p.exists():
        gz = p.with_suffix(p.suffix + ".gz")
        if not gz.exists():
            return None
        p = gz
    try:
        tab = pd.read_csv(p)
    except Exception:                                         # noqa: BLE001
        return None
    enc = PseudoEncoder(alleles, tab, n_positions=n_positions)
    return enc if enc.dim else None


def load_hybrid(alleles, path=None, n_positions=40):
    """Groove residues plus allele identity; None if the table is absent."""
    ps = load_pseudo(alleles, path=path, n_positions=n_positions)
    if ps is None:
        return None
    return HybridEncoder(ps, AlleleEncoder(alleles))
