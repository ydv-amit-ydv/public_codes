"""ElliPro and DiscoTope-3.0 adapters for the B arm's structure sub-arm.

Both tools are structure-only and neither is a Python library we can import:
ElliPro is a JAR, DiscoTope-3.0 is a torch program with its own interpreter and
a 1.7 GB ESM-IF1 weight set. So this module invokes them as subprocesses and
normalises what comes back, exactly as the engine already does for netMHCpan
and friends. Nothing here is imported into the run's own process.

Both are optional. An installation with neither still has a working B arm --
the sequence sub-arm needs no coordinates -- so every entry point reports
availability rather than raising, and a run says which predictors it could not
reach instead of failing.

Where `epitope-compare` (``epicmp``) is installed, its locators and runners are
used, because that package already encodes where these tools live and how they
misbehave. Where it is not, the same work is done directly here. The two paths
produce the same normalised frames.

Output shapes, from a real ElliPro 1.0 run rather than from its documentation:

  * ``--table`` gives one row per residue: ``No.,Chain ID,Residue Number,
    Residue Name,Score``. This is the per-residue protrusion profile and the
    cleanest input to the B arm's residue grain.
  * ``--output`` gives *two tables in one file*, separated by a blank line and
    carrying different headers: linear epitopes first, then discontinuous.
  * The discontinuous table's ``Residues`` field is a comma-separated list that
    is **not quoted**, so it spills across CSV columns. A plain reader gets
    nonsense. The parser anchors on both ends of the row instead.
  * The type is spelled ``Discontinous`` in the output, missing an 'u'.

DiscoTope-3.0's ``--struc_type`` matters and is set from whether the structure
is a predicted model: it takes pLDDT into account for ``alphafold`` input and
would otherwise read a confidence column as crystallographic B.
"""

from __future__ import annotations

import csv
import glob
import io
import os
import re
import shutil
import subprocess
import sys
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

# ------------------------------------------------------------- availability


@dataclass
class ToolStatus:
    """Whether one external predictor can be run, and what was found."""

    name: str
    available: bool
    reason: str = ""
    path: str = ""
    detail: str = ""

    def __bool__(self) -> bool:
        return self.available


def _epicmp():
    """Import epicmp if it is installed, else None.

    Never a hard dependency: immunoforge is a public tool and epitope-compare
    is not, so the public tool must work without it.
    """
    try:
        import epicmp  # noqa: F401
        return epicmp
    except Exception:
        return None


def epicmp_status() -> ToolStatus:
    mod = _epicmp()
    if mod is None:
        return ToolStatus("epicmp", False, "epitope-compare is not installed.")
    return ToolStatus(
        "epicmp", True, path=os.path.dirname(getattr(mod, "__file__", "") or ""),
        detail=getattr(mod, "__version__", ""),
    )


# ------------------------------------------------------------------ ElliPro

ELLIPRO_ENV = "IMMUNOFORGE_ELLIPRO_JAR"

ELLIPRO_CANDIDATES = (
    "~/epitope-tools/ellipro/ElliPro.jar",
    "~/epitope-tools/ElliPro.jar",
    "~/bcell-tools/ElliPro.jar",
    "/opt/ellipro/ElliPro.jar",
    "/opt/ElliPro.jar",
)


def check_java() -> ToolStatus:
    exe = shutil.which("java")
    if not exe:
        return ToolStatus("java", False, "No 'java' on PATH; ElliPro needs a JRE.")
    try:
        out = subprocess.run(
            [exe, "-version"], capture_output=True, text=True, timeout=30
        )
    except (OSError, subprocess.SubprocessError) as exc:
        return ToolStatus("java", False, f"Could not run java: {exc}", path=exe)
    blob = (out.stderr or "") + (out.stdout or "")
    m = re.search(r'version "?([0-9][0-9._]*)', blob)
    return ToolStatus("java", True, path=exe, detail=m.group(1) if m else blob.strip()[:40])


def locate_ellipro(jar: Optional[str] = None) -> ToolStatus:
    """Find ElliPro.jar: an explicit path, the env var, epicmp, then the usual places."""
    if jar:
        p = os.path.expanduser(jar)
        if os.path.isfile(p):
            return ToolStatus("ellipro", True, path=p)
        return ToolStatus("ellipro", False, f"No ElliPro JAR at {p}.")

    env = os.environ.get(ELLIPRO_ENV, "").strip()
    if env:
        p = os.path.expanduser(env)
        if os.path.isfile(p):
            return ToolStatus("ellipro", True, path=p, detail=f"from ${ELLIPRO_ENV}")
        return ToolStatus("ellipro", False, f"${ELLIPRO_ENV} points at {p}, which does not exist.")

    mod = _epicmp()
    if mod is not None:
        try:
            from epicmp.ellipro import locate_ellipro as _loc
            p = str(_loc())
            if os.path.isfile(p):
                return ToolStatus("ellipro", True, path=p, detail="via epicmp")
        except Exception:
            pass

    for cand in ELLIPRO_CANDIDATES:
        p = os.path.expanduser(cand)
        if os.path.isfile(p):
            return ToolStatus("ellipro", True, path=p)

    return ToolStatus(
        "ellipro", False,
        "ElliPro.jar not found. Download it from the IEDB tools page and set "
        f"${ELLIPRO_ENV} to its path.",
    )


def ellipro_status(jar: Optional[str] = None) -> ToolStatus:
    java = check_java()
    if not java:
        return ToolStatus("ellipro", False, java.reason)
    found = locate_ellipro(jar)
    if not found:
        return found
    return ToolStatus(
        "ellipro", True, path=found.path,
        detail=f"java {java.detail}" + (f"; {found.detail}" if found.detail else ""),
    )


# ------------------------------------------------- ElliPro output parsing

#: ElliPro writes the type as "Discontinous". Matched case-insensitively and
#: on the prefix, so a future spelling fix does not break the parser.
_DISCONT = "discontin"


def _rows(path: str) -> List[List[str]]:
    with open(path, "r", errors="replace") as fh:
        return [r for r in csv.reader(fh)]


def parse_ellipro_table(path: str) -> pd.DataFrame:
    """Parse ElliPro's ``--table`` output: the per-residue protrusion profile.

    Columns out: ``Struct_Chain``, ``Struct_Resnum``, ``Struct_Resname``,
    ``ElliPro_Residue_Score``.
    """
    if not os.path.exists(path):
        return pd.DataFrame(columns=["Struct_Chain", "Struct_Resnum",
                                     "Struct_Resname", "ElliPro_Residue_Score"])
    df = pd.read_csv(path)
    ren = {
        "Chain ID": "Struct_Chain",
        "Residue Number": "Struct_Resnum",
        "Residue Name": "Struct_Resname",
        "Score": "ElliPro_Residue_Score",
    }
    missing = [k for k in ren if k not in df.columns]
    if missing:
        raise RuntimeError(
            f"ElliPro residue table {os.path.basename(path)} lacks {missing}; "
            f"found {list(df.columns)}."
        )
    df = df.rename(columns=ren)[list(ren.values())].copy()
    df["Struct_Chain"] = df["Struct_Chain"].astype(str).str.strip()
    df["Struct_Resnum"] = pd.to_numeric(df["Struct_Resnum"], errors="coerce").astype("Int64")
    df["ElliPro_Residue_Score"] = pd.to_numeric(df["ElliPro_Residue_Score"], errors="coerce")
    return df.dropna(subset=["Struct_Resnum"]).reset_index(drop=True)


_RES_TOKEN = re.compile(r"^\s*([A-Za-z0-9]+):([A-Z])(-?\d+)([A-Za-z]?)\s*$")


def _parse_residue_list(blob: str) -> List[Tuple[str, int, str, str]]:
    """Parse ``A:A2, A:L3`` into (chain, resnum, one_letter, icode) tuples.

    The one-letter code is ElliPro's own, carried through so the caller can
    check it against the structure rather than trust the numbering alone.
    """
    out = []
    for tok in blob.split(","):
        m = _RES_TOKEN.match(tok)
        if m:
            out.append((m.group(1), int(m.group(3)), m.group(2), m.group(4)))
    return out


def parse_ellipro_epitopes(path: str) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Parse ElliPro's ``--output`` file into (linear, discontinuous) frames.

    One file, two tables, different headers, separated by a blank line -- and
    the discontinuous table's ``Residues`` field is unquoted, so its commas
    spill into neighbouring columns. Rows are therefore read by anchoring on
    both ends: the first two fields and the last three are fixed, and whatever
    sits between them is the residue list. A row whose field count matches its
    header exactly is taken at face value, so a future ElliPro that quotes the
    field properly parses by the ordinary path.
    """
    lin_cols = ["Struct_Chain", "Start", "End", "Peptide", "Length", "ElliPro_Score"]
    dis_cols = ["Patch", "Residues", "Length", "ElliPro_Score", "Chains"]
    if not os.path.exists(path):
        return pd.DataFrame(columns=lin_cols), pd.DataFrame(columns=dis_cols)

    linear: List[Dict] = []
    discont: List[Dict] = []
    header: List[str] = []
    mode = ""

    for row in _rows(path):
        if not row or not any(c.strip() for c in row):
            header, mode = [], ""      # blank line ends a block
            continue
        first = row[0].strip()
        if first.lower().startswith("no."):
            header = [c.strip() for c in row]
            mode = "discont" if "Residues" in header else "linear"
            continue
        if not mode:
            continue

        if mode == "linear":
            if len(row) < len(header):
                continue
            rec = dict(zip(header, [c.strip() for c in row]))
            if _DISCONT in rec.get("Type", "").lower():
                continue
            try:
                linear.append({
                    "Struct_Chain": rec.get("Chain", "").strip(),
                    "Start": int(rec["Start Position"]),
                    "End": int(rec["End Position"]),
                    "Peptide": rec.get("Peptide", "").strip().upper(),
                    "Length": int(rec["Number of Residues"]),
                    "ElliPro_Score": float(rec["Score"]),
                })
            except (KeyError, ValueError):
                continue
        else:
            # Anchored parse: No., Structure | ...Residues... | N, Score, Type
            if len(row) == len(header):
                blob = row[header.index("Residues")]
                tail = row
            elif len(row) > len(header):
                blob = ",".join(row[2:-3])
                tail = row
            else:
                continue
            try:
                n_res = int(tail[-3])
                score = float(tail[-2])
            except (ValueError, IndexError):
                continue
            if _DISCONT not in tail[-1].strip().lower():
                continue
            residues = _parse_residue_list(blob)
            if not residues:
                continue
            if len(residues) != n_res:
                # The count ElliPro states and the list it wrote disagree.
                # Trust neither silently; keep the list and record the clash.
                pass
            discont.append({
                "Patch": int(tail[0]) if tail[0].strip().isdigit() else len(discont) + 1,
                "Residues": residues,
                "Length": len(residues),
                "Declared_Length": n_res,
                "ElliPro_Score": score,
                "Chains": ",".join(sorted({c for c, _, _, _ in residues})),
            })

    lin = pd.DataFrame(linear, columns=lin_cols) if linear else pd.DataFrame(columns=lin_cols)
    dis = pd.DataFrame(discont) if discont else pd.DataFrame(columns=dis_cols)
    return lin, dis


# --------------------------------------------------------- ElliPro runner

@dataclass
class ElliProResult:
    ok: bool
    residues: pd.DataFrame = field(default_factory=pd.DataFrame)
    linear: pd.DataFrame = field(default_factory=pd.DataFrame)
    discontinuous: pd.DataFrame = field(default_factory=pd.DataFrame)
    reason: str = ""
    cmd: List[str] = field(default_factory=list)
    log: str = ""


def run_ellipro(
    pdb_path: str,
    out_dir: str,
    *,
    jar: Optional[str] = None,
    min_score: float = 0.5,
    max_dist: int = 6,
    chains: Optional[Sequence[str]] = None,
    timeout: int = 1800,
) -> ElliProResult:
    """Run ElliPro over one structure and return normalised frames.

    ``--help`` lists ``-o`` for both ``--output`` and ``--table``; the long
    options are used so the two files do not collide.
    """
    status = ellipro_status(jar)
    if not status:
        return ElliProResult(False, reason=status.reason)

    os.makedirs(out_dir, exist_ok=True)
    epi_csv = os.path.join(out_dir, "ellipro_epitopes.csv")
    tab_csv = os.path.join(out_dir, "ellipro_table.csv")

    # Long option names exactly as ElliPro's own --help gives them. Getting one
    # wrong is not an error you see: ElliPro ignores options it does not
    # recognise, writes nothing, and still exits 0. That is why the empty-output
    # check below is a failure rather than an empty result.
    cmd = [
        shutil.which("java") or "java", "-jar", status.path,
        "--input-file", os.path.abspath(pdb_path),
        "--min-score", str(min_score),
        "--max-dist", str(max_dist),
        "--output", epi_csv,
        "--table", tab_csv,
    ]
    if chains:
        # The short form, deliberately. ElliPro's own --help documents
        # "--chains", but passing it makes ElliPro print its usage text, write
        # nothing, and exit 0; "-c" is the form that works. Verified against
        # ElliPro 1.0 rather than taken from the help text.
        cmd += ["-c", ",".join(chains)]

    try:
        proc = subprocess.run(
            cmd, capture_output=True, text=True, timeout=timeout, cwd=out_dir
        )
    except subprocess.TimeoutExpired:
        return ElliProResult(False, reason=f"ElliPro timed out after {timeout}s.", cmd=cmd)
    except OSError as exc:
        return ElliProResult(False, reason=f"Could not start ElliPro: {exc}", cmd=cmd)

    log = (proc.stdout or "") + (proc.stderr or "")
    if proc.returncode != 0:
        return ElliProResult(
            False, reason=f"ElliPro exited {proc.returncode}.", cmd=cmd, log=log[-4000:]
        )

    try:
        residues = parse_ellipro_table(tab_csv)
        linear, discont = parse_ellipro_epitopes(epi_csv)
    except (RuntimeError, OSError, ValueError) as exc:
        return ElliProResult(False, reason=f"Could not read ElliPro output: {exc}",
                             cmd=cmd, log=log[-4000:])

    if residues.empty:
        hint = ""
        if chains:
            hint = (f" Chain(s) {','.join(chains)} may not exist in "
                    f"{os.path.basename(pdb_path)}; ElliPro returns an empty "
                    "table rather than an error for a chain it cannot find.")
        return ElliProResult(
            False, reason="ElliPro produced no per-residue scores." + hint,
            cmd=cmd, log=log[-4000:],
        )
    return ElliProResult(True, residues, linear, discont, cmd=cmd, log=log[-4000:])


# --------------------------------------------------------------- DiscoTope

DISCOTOPE_ENV = "DISCOTOPE3_DIR"

DISCOTOPE_CANDIDATES = (
    "~/epitope-tools/discotope3_web",
    "~/bcell-tools/dt/repo",
    "~/discotope3_web",
    "/opt/discotope3_web",
)

#: DiscoTope's raw output column. Present in every build.
DT_RAW_COL = "DiscoTope-3.0_score"

#: The length- and surface-normalised score the epitope call is made against.
#: Newer builds insert it; the examples shipped with older ones do not have it,
#: and ``--no_calibrated_normalization`` leaves it NaN. So it is preferred when
#: usable and the raw score is the documented fallback, rather than an error.
DT_CAL_COL = "calibrated_score"

DT_EPITOPE_COL = "epitope"


def locate_discotope(path: Optional[str] = None) -> ToolStatus:
    """Find a DiscoTope-3.0 checkout: the directory holding ``discotope3/main.py``."""
    cands: List[str] = []
    if path:
        cands = [path]
    else:
        env = os.environ.get(DISCOTOPE_ENV, "").strip()
        if env:
            cands.append(env)
        mod = _epicmp()
        if mod is not None:
            try:
                from epicmp.runner import locate_discotope as _loc
                cands.append(str(_loc()))
            except Exception:
                pass
        cands.extend(DISCOTOPE_CANDIDATES)

    for cand in cands:
        p = os.path.expanduser(cand)
        if os.path.isfile(os.path.join(p, "discotope3", "main.py")):
            return ToolStatus("discotope", True, path=os.path.abspath(p))

    return ToolStatus(
        "discotope", False,
        "DiscoTope-3.0 not found. Clone discotope3_web and set "
        f"${DISCOTOPE_ENV} to the checkout directory (the one containing "
        "discotope3/main.py).",
    )


def discotope_status(path: Optional[str] = None, python_exe: Optional[str] = None) -> ToolStatus:
    """Report whether DiscoTope-3.0 can actually be run.

    Three things have to be true and each fails differently, so each is
    checked and named: the checkout exists, its XGBoost ensemble has been
    unzipped from ``models.zip``, and torch is importable by the interpreter
    that would run it. The ESM-IF1 weights are not checked here -- they are
    fetched by torch.hub on first use and cached, so their absence is a slow
    first run rather than a failure.
    """
    found = locate_discotope(path)
    if not found:
        return found

    n_models = len(glob.glob(os.path.join(found.path, "models", "XGB_*_of_*.json")))
    if n_models < 10:
        return ToolStatus(
            "discotope", False,
            f"DiscoTope's XGBoost ensemble is not unpacked ({n_models} model "
            f"files found). Run: cd {found.path} && unzip models.zip",
            path=found.path,
        )

    exe = python_exe or sys.executable
    probe = subprocess.run(
        [exe, "-c", "import torch; print(torch.__version__)"],
        capture_output=True, text=True, timeout=300,
    )
    if probe.returncode != 0:
        return ToolStatus(
            "discotope", False,
            "DiscoTope-3.0 needs PyTorch, which this interpreter cannot import. "
            f"Install its requirements, or set a separate interpreter for it. "
            f"({(probe.stderr or '').strip().splitlines()[-1:] or ['']}[0])",
            path=found.path,
        )
    return ToolStatus(
        "discotope", True, path=found.path,
        detail=f"torch {probe.stdout.strip()}, {n_models} XGB models",
    )


@dataclass
class DiscoTopeResult:
    ok: bool
    residues: pd.DataFrame = field(default_factory=pd.DataFrame)
    score_col: str = ""
    reason: str = ""
    cmd: List[str] = field(default_factory=list)
    log: str = ""


def _read_discotope_csvs(out_dir: str) -> pd.DataFrame:
    """Read every ``*_discotope3.csv`` under a DiscoTope output directory."""
    paths = sorted(glob.glob(os.path.join(out_dir, "**", "*_discotope3.csv"),
                             recursive=True))
    frames = []
    for p in paths:
        try:
            df = pd.read_csv(p)
        except (OSError, ValueError):
            continue
        if df.empty:
            continue
        unit = os.path.basename(p)[: -len("_discotope3.csv")]
        df["unit_id"] = unit
        frames.append(df)
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def normalise_discotope(raw: pd.DataFrame) -> Tuple[pd.DataFrame, str]:
    """Normalise DiscoTope output to the B arm's residue columns.

    Returns the frame and the name of the score column that was used, because
    which one it is changes how the number should be read: ``calibrated_score``
    is comparable across proteins of different size and surface area, the raw
    score is not, and the merge step needs to know which it got.
    """
    if raw.empty:
        return pd.DataFrame(), ""

    score_col = DT_RAW_COL
    if DT_CAL_COL in raw.columns and raw[DT_CAL_COL].notna().any():
        score_col = DT_CAL_COL
    elif DT_RAW_COL not in raw.columns:
        raise RuntimeError(
            f"DiscoTope output has neither {DT_CAL_COL!r} nor {DT_RAW_COL!r} "
            f"(found: {list(raw.columns)})."
        )

    out = pd.DataFrame({
        # DiscoTope writes 'pdb' as "<stem>_<chain>"; the chain is the tail.
        "Struct_Chain": raw.get("unit_id", raw.get("pdb", pd.Series(dtype=str)))
                           .astype(str).str.rsplit("_", n=1).str[-1],
        "Struct_Resnum": pd.to_numeric(raw["res_id"], errors="coerce").astype("Int64"),
        "DT_Residue": raw.get("residue", pd.Series(dtype=str)).astype(str),
        "DiscoTope_Score": pd.to_numeric(raw[score_col], errors="coerce"),
        "DiscoTope_Raw": pd.to_numeric(raw.get(DT_RAW_COL), errors="coerce"),
        "DiscoTope_RSA": pd.to_numeric(raw.get("rsa"), errors="coerce"),
    })
    if DT_EPITOPE_COL in raw.columns:
        out["DiscoTope_Epitope"] = (
            raw[DT_EPITOPE_COL].astype(str).str.lower().isin(("true", "1", "1.0"))
        )
    # DiscoTope carries pLDDT itself for a predicted model, under 'pLDDTs'.
    if "pLDDTs" in raw.columns:
        out["DT_pLDDT"] = pd.to_numeric(raw["pLDDTs"], errors="coerce")
    if "alphafold_struc_flag" in raw.columns:
        out["DT_AlphaFold_Input"] = pd.to_numeric(
            raw["alphafold_struc_flag"], errors="coerce"
        ).fillna(0).astype(int).astype(bool)

    out = out.dropna(subset=["Struct_Resnum"]).reset_index(drop=True)
    return out, score_col


def run_discotope(
    pdb_path: str,
    out_dir: str,
    *,
    is_predicted: bool,
    discotope_dir: Optional[str] = None,
    python_exe: Optional[str] = None,
    threshold: float = 0.90,
    cpu_only: bool = True,
    multichain: bool = False,
    timeout: int = 3600,
) -> DiscoTopeResult:
    """Run DiscoTope-3.0 over one structure and return normalised frames.

    ``struc_type`` is set from ``is_predicted`` and is not a formality:
    DiscoTope reads the B-factor column as pLDDT for ``alphafold`` input and as
    crystallographic B for ``solved``, and uses it as a feature either way. Pass
    the wrong one and the scores are quietly wrong rather than absent.

    The structure is staged into a directory of its own because DiscoTope takes
    a directory and scores everything in it.
    """
    status = discotope_status(discotope_dir, python_exe)
    if not status:
        return DiscoTopeResult(False, reason=status.reason)

    out_dir = os.path.abspath(out_dir)
    stage = os.path.join(out_dir, "input")
    results = os.path.join(out_dir, "output")
    os.makedirs(stage, exist_ok=True)
    os.makedirs(results, exist_ok=True)
    staged = os.path.join(stage, os.path.basename(pdb_path))
    if os.path.abspath(pdb_path) != staged:
        shutil.copyfile(pdb_path, staged)

    exe = python_exe or sys.executable
    cmd = [
        exe, os.path.join(status.path, "discotope3", "main.py"),
        "--pdb_dir", stage,
        "--out_dir", results,
        "--struc_type", "alphafold" if is_predicted else "solved",
        "--calibrated_score_epi_threshold", str(threshold),
    ]
    if cpu_only:
        cmd.append("--cpu_only")
    if multichain:
        cmd.append("--multichain_mode")

    try:
        # PYTHONPATH, not just cwd: main.py is run by path, so Python puts
        # *its* directory (discotope3/) on sys.path and not the checkout root,
        # and "from discotope3 import ..." then fails. Setting it here means the
        # adapter works against a plain clone, with no "pip install -e ." step.
        env = {
            **os.environ,
            "PYTHONUNBUFFERED": "1",
            "PYTHONPATH": os.pathsep.join(
                [status.path] + ([os.environ["PYTHONPATH"]] if os.environ.get("PYTHONPATH") else [])
            ),
        }
        proc = subprocess.run(
            cmd, capture_output=True, text=True, timeout=timeout,
            cwd=status.path, env=env,
        )
    except subprocess.TimeoutExpired:
        return DiscoTopeResult(False, reason=f"DiscoTope timed out after {timeout}s.", cmd=cmd)
    except OSError as exc:
        return DiscoTopeResult(False, reason=f"Could not start DiscoTope: {exc}", cmd=cmd)

    log = (proc.stdout or "") + (proc.stderr or "")
    if proc.returncode != 0:
        return DiscoTopeResult(
            False, reason=f"DiscoTope exited {proc.returncode}.", cmd=cmd,
            log=log[-6000:],
        )

    raw = _read_discotope_csvs(results)
    if raw.empty:
        return DiscoTopeResult(
            False, reason="DiscoTope wrote no per-residue predictions.",
            cmd=cmd, log=log[-6000:],
        )
    try:
        residues, score_col = normalise_discotope(raw)
    except RuntimeError as exc:
        return DiscoTopeResult(False, reason=str(exc), cmd=cmd, log=log[-6000:])

    return DiscoTopeResult(True, residues, score_col, cmd=cmd, log=log[-6000:])


# ------------------------------------------------------------- reporting

def availability(jar: Optional[str] = None, discotope_dir: Optional[str] = None) -> Dict[str, ToolStatus]:
    """Report every structure predictor's status in one call, for the run log."""
    return {
        "ellipro": ellipro_status(jar),
        "discotope": discotope_status(discotope_dir),
        "epicmp": epicmp_status(),
    }


# ------------------------------------------------- joining back to sequence

def structure_residue_frame(acq, ellipro: Optional[ElliProResult] = None,
                            discotope: Optional[DiscoTopeResult] = None):
    """Join predictor output onto sequence positions for one antigen.

    Both predictors report against *structure* numbering, which is whatever the
    depositor chose. The alignment in `bcell_structure` already knows which
    sequence position each structure residue maps to, so the join is on
    ``(Struct_Chain, Struct_Resnum)`` and anything that does not join is
    dropped. That is the point of the exercise: a score at structure residue 24
    is not a score at sequence position 24 unless the alignment says so, and a
    prediction we cannot place is worth less than no prediction at all.

    Returns a frame keyed by ``Position``, ready to hand to
    ``consensus_b.residue_table(struct=...)``.
    """
    import bcell_structure as bstruct

    if acq is None or not getattr(acq, "ok", False):
        raise ValueError(
            "structure_residue_frame needs a successful acquisition; this one "
            f"failed with: {getattr(acq, 'error', 'no acquisition')}"
        )
    base = bstruct.residue_frame(acq.structure, acq.chain_id, acq.alignment)
    if base.empty:
        return base

    for result, cols, name in (
        (ellipro, ["ElliPro_Residue_Score"], "ElliPro"),
        (discotope, ["DiscoTope_Score", "DiscoTope_Raw", "DiscoTope_RSA",
                     "DiscoTope_Epitope", "DT_pLDDT"], "DiscoTope"),
    ):
        if result is None or not getattr(result, "ok", False):
            continue
        src = result.residues
        if src is None or src.empty:
            continue
        take = ["Struct_Chain", "Struct_Resnum"] + [c for c in cols if c in src.columns]
        src = src[take].copy()
        src["Struct_Chain"] = src["Struct_Chain"].astype(str).str.strip()
        src["Struct_Resnum"] = pd.to_numeric(src["Struct_Resnum"], errors="coerce").astype("Int64")
        base["Struct_Chain"] = base["Struct_Chain"].astype(str).str.strip()
        base["Struct_Resnum"] = base["Struct_Resnum"].astype("Int64")
        before = len(base)
        base = base.merge(src.drop_duplicates(["Struct_Chain", "Struct_Resnum"]),
                          on=["Struct_Chain", "Struct_Resnum"], how="left")
        assert len(base) == before, f"{name} join changed row count"

    return base


def linear_epitopes_in_sequence(acq, ellipro: ElliProResult, seq: str = "") -> pd.DataFrame:
    """Translate ElliPro's linear epitopes into sequence coordinates.

    ElliPro's linear predictions are already peptide-shaped -- start, end and a
    sequence -- so they can enter the arm's candidate contract directly rather
    than being rebuilt from a residue profile. They are translated, not
    trusted: an epitope whose residues do not map contiguously onto the pasted
    sequence is dropped, and the peptide is re-read from the pasted sequence
    rather than copied from ElliPro's own output, so the two cannot disagree.
    """
    cols = ["Protein", "Start", "End", "Peptide", "Length", "ElliPro_Score",
            "Struct_Chain", "Mapped_Fraction"]
    if ellipro is None or not ellipro.ok or ellipro.linear.empty:
        return pd.DataFrame(columns=cols)

    chain = acq.structure.chains[acq.chain_id]
    # structure residue number -> 1-based sequence position
    num_to_pos = {
        res.resseq: int(p)
        for res, p in zip(chain.residues, acq.alignment.pos) if p > 0
    }
    rows = []
    for _, r in ellipro.linear.iterrows():
        if str(r["Struct_Chain"]).strip() != str(acq.chain_id).strip():
            continue
        nums = list(range(int(r["Start"]), int(r["End"]) + 1))
        mapped = [num_to_pos.get(x) for x in nums]
        present = [m for m in mapped if m]
        if not present:
            continue
        frac = len(present) / len(nums)
        lo, hi = min(present), max(present)
        if hi - lo + 1 != len(present):
            # Maps onto the sequence with a break in it; not one peptide.
            continue
        rows.append({
            "Protein": acq.protein, "Start": lo, "End": hi,
            # Re-read from the pasted sequence, never copied from ElliPro's
            # own Peptide field: if the two ever disagree, the pasted sequence
            # is the one every other arm is indexed against.
            "Peptide": (seq or "")[lo - 1:hi].upper(),
            "Length": hi - lo + 1,
            "ElliPro_Score": float(r["ElliPro_Score"]),
            "Struct_Chain": acq.chain_id, "Mapped_Fraction": frac,
        })
    return pd.DataFrame(rows, columns=cols)


def discontinuous_support(acq, ellipro: ElliProResult) -> pd.DataFrame:
    """Per-residue annotation from ElliPro's discontinuous patches.

    A discontinuous patch is not a peptide and must not be dressed as one: its
    residues are contiguous in space, not in sequence, and a linear peptide cut
    from one does not reproduce the conformational epitope. It is carried as
    per-residue annotation instead -- which patch a residue belongs to and how
    that patch scored -- so a linear candidate can report that it overlaps a
    conformational patch without claiming to be one.
    """
    cols = ["Position", "B_Discont_Patch", "B_Discont_Score", "B_Discont_Support"]
    if ellipro is None or not ellipro.ok or ellipro.discontinuous.empty:
        return pd.DataFrame(columns=cols)

    chain = acq.structure.chains[acq.chain_id]
    num_to_pos = {
        res.resseq: int(p)
        for res, p in zip(chain.residues, acq.alignment.pos) if p > 0
    }
    best: Dict[int, Tuple[int, float]] = {}
    for _, patch in ellipro.discontinuous.iterrows():
        score = float(patch["ElliPro_Score"])
        pid = int(patch["Patch"])
        for ch, num, _aa, _ic in patch["Residues"]:
            if str(ch).strip() != str(acq.chain_id).strip():
                continue
            pos = num_to_pos.get(int(num))
            if pos is None:
                continue
            if pos not in best or score > best[pos][1]:
                best[pos] = (pid, score)
    if not best:
        return pd.DataFrame(columns=cols)
    return pd.DataFrame(
        [{"Position": pos, "B_Discont_Patch": pid, "B_Discont_Score": sc,
          "B_Discont_Support": True}
         for pos, (pid, sc) in sorted(best.items())],
        columns=cols,
    )
