"""BepiPred-3.0 adapter: the sequence sub-arm's learned predictor.

The four propensity scales ship with the engine because they are arithmetic.
BepiPred-3.0 is the opposite: ESM-2 650M embeddings behind a trained ensemble,
a ~2.5 GB weight download, and academic-use-only licensing. So it is
*discovered* beside the folder like netMHCpan and DiscoTope rather than
vendored, and the arm runs happily without it -- the scales still give the
agreement machinery something to agree about.

It belongs to the **sequence** sub-arm, not beside ElliPro and DiscoTope. It
needs no coordinates, it reads the same pasted protein the scales read, and it
answers their question: "which residues of this sequence look like a linear
B-cell epitope?". So its vote joins the sequence agreement count, and a run
with BepiPred installed is a run where that sub-arm has five voters rather than
four. Pooling it with the structure tools would have made "sequence and
structure concur" mean something different depending on what was installed.

Everything below is written against BepiPred-3.0's own source (the
``UberClifford/BepiPred-3.0`` standalone), not its README, because three things
about it are load-bearing and none of them is documented:

  * **The accession is the whole FASTA header line after ``>``**, spaces and
    all, and it is written into ``raw_output.csv`` *unquoted*. A protein named
    ``spike, trimer`` therefore corrupts the CSV, and two proteins with the
    same name become indistinguishable. This module never passes the user's
    names to BepiPred: it writes its own FASTA with generated keys and maps
    back afterwards.
  * **A non-standard residue kills the whole run**, not one protein:
    ``check_accepted_AAs`` calls ``sys.exit``. So the input is checked here
    first, and the offending protein is dropped with a note instead.
  * **ESM-2 truncates at its context length.** For a protein past it, BepiPred
    prints a line to stdout and simply writes *fewer rows* for that accession.
    The rows it does write still start at position 1, so nothing is mis-mapped,
    but the tail silently loses the tool's vote. This module detects the short
    profile and says so.

The one thing that is checked rather than trusted is the mapping: the residue
letters BepiPred echoes back are compared with the input sequence, position by
position, and a mismatch is refused. Silently mis-mapping a per-residue profile
onto a sequence would produce candidates that look fine and are wrong, which is
the same failure mode the structure sub-arm's chain alignment exists to stop.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

# ------------------------------------------------------------- what it produces

#: Column carrying BepiPred's per-residue epitope probability.
SCORE_COL = "B_BepiPred"
#: Its rolling-mean companion ("linear epitope score" in BepiPred's own CSV).
LINEAR_COL = "B_BepiPred_Linear"

#: BepiPred-3.0's own default for variable-threshold prediction, taken from its
#: CLI (``-t``, default 0.1512). Used as the arm's threshold so that a residue
#: this engine calls an epitope is one BepiPred would call an epitope too.
DEFAULT_THRESHOLD = 0.1512

#: ESM-2 650M's context length. Past this BepiPred emits a shorter profile.
ESM_CONTEXT = 1022

#: What BepiPred's CLI imports before it will do anything. Found by running it:
#: ``plotly`` is not optional even when no figure is wanted, because the CLI
#: imports its plotting module unconditionally. Checking only the obvious two
#: (esm, torch) reported a tool as ready that then failed at its first call.
REQUIRES = ("esm", "torch", "pandas", "numpy", "plotly")
PIP_NAMES = ("fair-esm", "torch", "pandas", "numpy", "plotly")

#: Residues ESM-2 accepts. Anything else makes BepiPred exit, so it is caught here.
ACCEPTED = set("LAGVSERTIDPKQNFYMHWCXBUZO.-")

#: The two prediction modes BepiPred offers. ``vt_pred`` (variable threshold on
#: the averaged ensemble probability) is the default and the one whose number
#: the score column carries; ``mjv_pred`` is a majority vote across the
#: ensemble, which produces calls but no comparable per-residue scale.
PRED_MODES = ("vt_pred", "mjv_pred")

BEPIPRED_ENV = "IMMUNOFORGE_BEPIPRED_DIR"
PYTHON_ENV = "IMMUNOFORGE_BEPIPRED_PYTHON"

#: Folder name `install_tools.sh` unpacks the checkout into, under the models
#: directory. Looked for there first, so an install done by the installer needs
#: no configuration at all.
INSTALLED_AS = "BepiPred-3.0"

BEPIPRED_CANDIDATES = (
    "~/bcell-tools/bp3/repo",
    "~/BepiPred-3.0",
    "/opt/BepiPred-3.0",
    "/usr/local/BepiPred-3.0",
)

_CLI = "bepipred3_CLI.py"


def _models_roots() -> List[str]:
    """The folders the rest of the engine searches for its predictors.

    The same three `discover.models_dir` uses, worked out here rather than
    imported: this module has to stay usable on its own, and a missing engine
    package must not turn into a missing predictor.
    """
    roots = []
    env = os.environ.get("ENGINE_MODELS_DIR", "").strip()
    if env:
        roots.append(env)
    here = os.path.dirname(os.path.abspath(__file__))
    roots.append(os.path.dirname(here))              # discover.py's own default
    roots.append("~/local_engines")                  # install_tools.sh's default --dir
    return roots


@dataclass
class ToolStatus:
    """Whether BepiPred can be run, and what was found."""

    name: str
    available: bool
    detail: str = ""
    path: str = ""

    def as_dict(self):
        return {"name": self.name, "available": self.available,
                "detail": self.detail, "path": self.path}


def locate_bepipred(path: Optional[str] = None) -> ToolStatus:
    """Find a BepiPred-3.0 checkout: the directory holding ``bepipred3_CLI.py``."""
    cands: List[str] = []
    if path:
        cands = [path]
    else:
        env = os.environ.get(BEPIPRED_ENV, "").strip()
        if env:
            cands.append(env)
        cands.extend(os.path.join(r, INSTALLED_AS) for r in _models_roots())
        cands.extend(BEPIPRED_CANDIDATES)

    for cand in cands:
        p = os.path.expanduser(str(cand))
        if os.path.isfile(os.path.join(p, _CLI)):
            return ToolStatus("bepipred", True, path=os.path.abspath(p))

    return ToolStatus(
        "bepipred", False,
        "BepiPred-3.0 not found. Install it with "
        "`bash install_tools.sh --only bepipred`, which puts it where this looks, "
        f"or clone UberClifford/BepiPred-3.0 yourself and set ${BEPIPRED_ENV} to "
        f"the checkout directory (the one containing {_CLI}), or set its path in "
        "Settings.",
    )


def bepipred_python(path: Optional[str] = None,
                    python_exe: Optional[str] = None) -> str:
    """The interpreter to run BepiPred with.

    BepiPred needs torch, fair-esm and plotly, which the engine itself has no
    reason to carry, so it normally lives in an environment of its own and is
    driven as a subprocess. That environment is found the same way every other
    tool's is: Settings first, then ``IMMUNOFORGE_BEPIPRED_PYTHON``, then a
    virtualenv beside the checkout (what ``install_tools.sh --venv`` leaves
    there), then a conda environment named for the tool (what it makes by
    default), and the engine's own interpreter last. Each candidate is tried by
    importing the packages, so a half-built environment is passed over instead
    of being used and failing mid-run.
    """
    if python_exe:
        return os.path.expanduser(python_exe)
    here = os.path.dirname(os.path.abspath(__file__))
    if here not in sys.path:
        sys.path.insert(0, here)
    try:
        from common import discover                            # noqa: PLC0415
    except Exception:                                          # noqa: BLE001
        return sys.executable
    found = discover.find_env_python(path or "", PYTHON_ENV, list(REQUIRES), "bepipred")
    return found or sys.executable


def bepipred_status(path: Optional[str] = None,
                    python_exe: Optional[str] = None) -> ToolStatus:
    """Locate BepiPred and check the interpreter that will run it can import esm."""
    st = locate_bepipred(path)
    if not st.available:
        return st
    exe = bepipred_python(st.path, python_exe)
    if not shutil.which(exe) and not os.path.isfile(exe):
        return ToolStatus("bepipred", False,
                          f"interpreter not found: {exe}", st.path)
    try:
        r = subprocess.run([exe, "-c", f"import {', '.join(REQUIRES)}"],
                           capture_output=True, text=True, timeout=120)
    except Exception as e:                                   # noqa: BLE001
        return ToolStatus("bepipred", False, f"could not run {exe}: {e}", st.path)
    if r.returncode != 0:
        last = ((r.stderr or "").strip().splitlines() or [""])[-1]
        return ToolStatus(
            "bepipred", False,
            "BepiPred-3.0 is present but its dependencies are not importable by "
            f"{exe}: pip install {' '.join(PIP_NAMES)}, or point the arm at the "
            "interpreter of the environment where they are."
            + (f" {last}" if last else ""),
            st.path)
    return st


def availability(path: Optional[str] = None,
                 python_exe: Optional[str] = None) -> Dict[str, dict]:
    """``{"bepipred": {...}}``, in the shape the run details already carry."""
    return {"bepipred": bepipred_status(path, python_exe).as_dict()}


# ------------------------------------------------------------- input and output


def check_sequences(seqs: Dict[str, str]) -> Tuple[Dict[str, str], List[str]]:
    """Split the input into what BepiPred will accept and what would kill it.

    BepiPred validates residues with ``sys.exit``, so one bad protein takes the
    whole batch down and the other antigens get no prediction at all. They are
    separated here instead, and the caller reports the ones left out.
    """
    good, notes = {}, []
    for prot, seq in (seqs or {}).items():
        s = (seq or "").upper()
        if not s:
            continue
        bad = sorted(set(s) - ACCEPTED)
        if bad:
            notes.append(
                f"BepiPred-3.0 was not run on '{prot}': ESM-2 does not accept "
                f"{''.join(bad)}. The propensity scales still scored it.")
            continue
        good[prot] = s
    return good, notes


def write_fasta(seqs: Dict[str, str], path: str) -> Dict[str, str]:
    """Write BepiPred's input with generated keys. Returns ``{key: protein}``.

    The keys are ``p0``, ``p1``, ... rather than the user's protein names on
    purpose: BepiPred takes the entire header line as the accession and writes
    it unquoted into a comma-separated file, so a name with a comma in it
    corrupts the output and two proteins with the same name collide.
    """
    back, lines = {}, []
    for i, (prot, seq) in enumerate(seqs.items()):
        key = f"p{i}"
        back[key] = prot
        lines.append(f">{key}")
        lines.extend(seq[j:j + 60] for j in range(0, len(seq), 60))
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")
    return back


def parse_raw_output(path: str) -> Dict[str, pd.DataFrame]:
    """``raw_output.csv`` -> ``{accession: DataFrame[Position, Residue, score, linear]}``.

    BepiPred's header is
    ``Accession,Residue,BepiPred-3.0 score,BepiPred-3.0 linear epitope score``
    and its fourth field is written with a leading space, so the columns are
    matched by name and coerced rather than read positionally and trusted.

    **Position is not in the file at all.** Rows come out in sequence order,
    starting at 1, and that is the only thing tying a score to a residue --
    which is exactly why `profiles` checks the residue letters against the
    input instead of taking the ordering on trust.
    """
    df = pd.read_csv(path, skip_blank_lines=True)
    df.columns = [str(c).strip() for c in df.columns]
    acc_c = df.columns[0]
    res_c = df.columns[1]
    sc_c = next((c for c in df.columns if "score" in c.lower()
                 and "linear" not in c.lower()), None)
    lin_c = next((c for c in df.columns if "linear" in c.lower()), None)
    if sc_c is None:
        raise ValueError(f"no BepiPred score column in {path}: {list(df.columns)}")

    out = {}
    for acc, g in df.groupby(acc_c, sort=False):
        g = g.reset_index(drop=True)
        frame = pd.DataFrame({
            "Position": np.arange(1, len(g) + 1),
            "Residue": g[res_c].astype(str).str.strip().str.upper(),
            SCORE_COL: pd.to_numeric(g[sc_c], errors="coerce"),
        })
        if lin_c is not None:
            frame[LINEAR_COL] = pd.to_numeric(g[lin_c], errors="coerce")
        out[str(acc).strip()] = frame
    return out


def _check_mapping(frame: pd.DataFrame, seq: str, prot: str) -> List[str]:
    """Refuse a profile whose residues are not the sequence's. Returns notes.

    Cheap and decisive. A per-residue profile laid onto the wrong sequence
    produces candidates that look entirely reasonable and are wrong, so the
    letters BepiPred echoes back are compared with the input rather than
    assumed to line up.
    """
    notes = []
    n = len(frame)
    got = "".join(frame["Residue"].tolist())
    want = seq[:n]
    if got != want:
        where = next((i for i in range(min(len(got), len(want)))
                      if got[i] != want[i]), min(len(got), len(want)))
        raise ValueError(
            f"BepiPred-3.0's output does not line up with '{prot}': it reports "
            f"{got[where:where + 8]!r} at position {where + 1} where the sequence has "
            f"{want[where:where + 8]!r}. Refusing to use a profile that would be "
            f"mapped onto the wrong residues.")
    if n < len(seq):
        notes.append(
            f"BepiPred-3.0 scored only the first {n:,} of {len(seq):,} residues of "
            f"'{prot}': ESM-2's context ends at {ESM_CONTEXT:,}. The rest of the "
            f"protein was scored by the propensity scales alone, so the sequence "
            f"sub-arm has one fewer voter there.")
    return notes


def profiles(raw: Dict[str, pd.DataFrame], back: Dict[str, str],
             seqs: Dict[str, str]) -> Tuple[Dict[str, pd.DataFrame], List[str]]:
    """Map BepiPred's output back onto the user's protein names, checked."""
    out, notes = {}, []
    for key, frame in raw.items():
        prot = back.get(key)
        if prot is None:                       # not ours; ignore rather than guess
            continue
        notes += _check_mapping(frame, seqs[prot], prot)
        out[prot] = frame
    missing = [p for k, p in back.items() if p not in out]
    if missing:
        notes.append("BepiPred-3.0 returned nothing for: " + ", ".join(missing[:5])
                     + ("..." if len(missing) > 5 else ""))
    return out, notes


# ------------------------------------------------------------- running it


def run_bepipred(seqs: Dict[str, str], workdir: str,
                 path: Optional[str] = None,
                 python_exe: Optional[str] = None,
                 pred: str = "vt_pred",
                 esm_dir: Optional[str] = None,
                 timeout: int = 7200) -> Tuple[Dict[str, pd.DataFrame], List[str]]:
    """Run BepiPred-3.0 over ``{protein: sequence}``. -> (profiles, notes).

    Never raises for an absent or failing tool: the arm must still produce a
    result from the scales. It *does* raise if the output cannot be trusted --
    a profile that does not match its sequence is worse than no profile.
    """
    notes: List[str] = []
    st = locate_bepipred(path)
    if not st.available:
        return {}, [st.detail]
    if pred not in PRED_MODES:
        raise ValueError(f"pred must be one of {PRED_MODES}")

    good, skip_notes = check_sequences(seqs)
    notes += skip_notes
    if not good:
        return {}, notes + ["BepiPred-3.0 had no sequence it could accept."]

    os.makedirs(workdir, exist_ok=True)
    fa = os.path.join(workdir, "bp3_input.fasta")
    out_dir = os.path.join(workdir, "bp3_out")
    back = write_fasta(good, fa)

    exe = bepipred_python(st.path, python_exe)
    cmd = [exe, os.path.join(st.path, _CLI), "-i", fa, "-o", out_dir, "-pred", pred,
           "-esm_dir", esm_dir or os.path.join(workdir, "esm_encodings")]
    env = dict(os.environ)
    # main.py-style layout: the CLI imports `bp3`, which sits beside it.
    env["PYTHONPATH"] = st.path + os.pathsep + env.get("PYTHONPATH", "")
    try:
        r = subprocess.run(cmd, capture_output=True, text=True,
                           timeout=timeout, cwd=st.path, env=env)
    except subprocess.TimeoutExpired:
        return {}, notes + [f"BepiPred-3.0 did not finish within {timeout}s and was stopped. "
                            f"The run continued on the propensity scales."]
    except Exception as e:                                   # noqa: BLE001
        return {}, notes + [f"BepiPred-3.0 could not be started: {e}"]

    raw_csv = os.path.join(out_dir, "raw_output.csv")
    if r.returncode != 0 or not os.path.isfile(raw_csv):
        tail = (r.stderr or r.stdout or "").strip().splitlines()
        why = tail[-1] if tail else f"exit code {r.returncode}"
        return {}, notes + [f"BepiPred-3.0 produced no output ({why}). The run "
                            f"continued on the propensity scales."]

    raw = parse_raw_output(raw_csv)
    prof, map_notes = profiles(raw, back, good)
    return prof, notes + map_notes


def residue_frames(prof: Dict[str, pd.DataFrame]) -> Dict[str, pd.DataFrame]:
    """The shape `consensus_b.residue_table` merges: Position plus score columns."""
    out = {}
    for prot, f in (prof or {}).items():
        cols = ["Position"] + [c for c in (SCORE_COL, LINEAR_COL) if c in f.columns]
        out[prot] = f[cols].copy()
    return out
