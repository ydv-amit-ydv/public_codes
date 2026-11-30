#!/usr/bin/env python3
"""
af3_tool.py - AlphaFold 3 consistency analysis: crawler + analysis + web GUI in ONE file.

  python af3_tool.py                      -> web GUI in your browser (needs: pip install flask)
  python af3_tool.py <dir> [<dir> ...]    -> analyse these folders (searched recursively)
  python af3_tool.py crawl <root>         -> find AlphaFold runs anywhere below <root>
  python af3_tool.py crawl <root> --analyze   -> find them and analyse them together

Requirements: numpy (+ matplotlib for plots, flask for the GUI).

Point it at a directory that contains any number of AlphaFold 3 jobs (AF Server
downloads such as  fold_<name>_model_<i>.cif + summary_confidences + full_data +
job_request, or local AF3 runs with seed-<s>_sample-<k>/ sub-folders).  It will:

  1. find every job and every model, read structures + confidence files
  2. extract the sequences and group jobs into SEQUENCE SETS
       - identical sequences (same chains, same stoichiometry) -> same set
         (repeat runs / different seeds of the same input)
       - different sets are aligned to each other and classified as
         near-identical / homologous / distinct
  3. WITHIN each set: how much do the models / seeds disagree?
       pairwise TM-score, RMSD, high-confidence-core RMSD, CA-lDDT,
       spread of ranking_score / pTM / ipTM / pLDDT, per-residue RMSF
       -> verdict: is this prediction stable enough to use downstream?
  4. BETWEEN homologous sets: is the difference larger than the run-to-run noise?
       confidence metrics (permutation test + "exceeds noise" check),
       structural distances between sets vs. within sets,
       per-residue pLDDT / structural deviation segments (mapped to both
       numberings, with the mutated positions inside each segment).

Outputs (in <target>/af_consistency_report by default):
  report.txt, summary.json, models.csv, pairs_within.csv, pairs_between.csv,
  per_residue_<set>.csv, cross_<A>_vs_<B>.csv and PNG plots (if matplotlib).

Requirements: Python 3.8+, numpy.   Optional: matplotlib (plots).
Usage:  see top of file   (python af3_tool.py analyze -h for all analysis options)
"""
import argparse
import csv
import hashlib
import io
import itertools
import json
import math
import os
import re
import subprocess
import sys
import tempfile
import threading
import time
import uuid
import webbrowser
import zipfile
from collections import OrderedDict, defaultdict

try:
    import numpy as np
except ImportError:
    sys.exit("numpy is required:  pip install numpy")

# --------------------------------------------------------------------------- #
#  Residue tables
# --------------------------------------------------------------------------- #
THREE2ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "SEC": "U", "PYL": "O", "MSE": "M", "SEP": "S",
    "TPO": "T", "PTR": "Y", "HYP": "P", "MLY": "K", "CSO": "C", "M3L": "K",
    # nucleic acids
    "A": "A", "C": "C", "G": "G", "U": "U", "DA": "A", "DC": "C", "DG": "G",
    "DT": "T", "DU": "U", "I": "I", "DI": "I",
}
NA_NAMES = {"A", "C", "G", "U", "DA", "DC", "DG", "DT", "DU", "I", "DI"}
REP_ATOMS = ("CA", "C1'", "C1*")

_TOKEN_RE = re.compile(r'"[^"]*"|\'[^\']*\'(?=\s|$)|\S+')


# --------------------------------------------------------------------------- #
#  Small helpers
# --------------------------------------------------------------------------- #
def nanmean(x):
    x = [v for v in x if v is not None and not (isinstance(v, float) and math.isnan(v))]
    return float(np.mean(x)) if x else float("nan")


def clean(vals):
    return [float(v) for v in vals
            if v is not None and not (isinstance(v, float) and math.isnan(v))]


def fmt(x, nd=3):
    if x is None:
        return "n/a"
    if isinstance(x, (bool, np.bool_)):
        return str(bool(x))
    if isinstance(x, (int, np.integer)):
        return str(int(x))
    try:
        if math.isnan(x):
            return "n/a"
    except TypeError:
        return str(x)
    return f"{x:.{nd}f}"


def stats(vals):
    v = clean(vals)
    if not v:
        return dict(n=0, mean=float("nan"), sd=float("nan"), min=float("nan"),
                    max=float("nan"), median=float("nan"), range=float("nan"))
    a = np.array(v)
    return dict(n=len(a), mean=float(a.mean()),
                sd=float(a.std(ddof=1)) if len(a) > 1 else 0.0,
                min=float(a.min()), max=float(a.max()),
                median=float(np.median(a)), range=float(a.max() - a.min()))


def safe_name(s):
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", s)[:80]


def segments(mask, min_len=3, max_gap=2):
    """Contiguous True stretches (indices), merging gaps <= max_gap."""
    idx = np.where(mask)[0]
    if len(idx) == 0:
        return []
    segs, start, prev = [], idx[0], idx[0]
    for i in idx[1:]:
        if i - prev - 1 <= max_gap:
            prev = i
            continue
        segs.append((start, prev))
        start = prev = i
    segs.append((start, prev))
    return [(s, e) for s, e in segs if e - s + 1 >= min_len]


# --------------------------------------------------------------------------- #
#  mmCIF reading (minimal, no external dependency)
# --------------------------------------------------------------------------- #
def read_cif(path):
    """Return OrderedDict chain -> list of residues
       residue = dict(seq_id, name, coord(np.array 3), plddt)."""
    cols, data_rows = [], []
    state = 0  # 0 search, 1 header, 2 data
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            s = line.strip()
            if state == 0:
                if s.startswith("_atom_site."):
                    state = 1
                    cols.append(s.split()[0][len("_atom_site."):])
            elif state == 1:
                if s.startswith("_atom_site."):
                    cols.append(s.split()[0][len("_atom_site."):])
                else:
                    state = 2
            if state == 2:
                if not s:
                    continue
                if s.startswith("#") or s.startswith("loop_") or s.startswith("_") \
                        or s.startswith("data_"):
                    break
                data_rows.append(s)
    if not cols:
        raise ValueError("no _atom_site loop")
    ci = {c: i for i, c in enumerate(cols)}

    def col(*names):
        for n in names:
            if n in ci:
                return ci[n]
        return None

    i_chain = col("label_asym_id", "auth_asym_id")
    i_seq = col("label_seq_id", "auth_seq_id")
    i_res = col("label_comp_id", "auth_comp_id")
    i_atom = col("label_atom_id", "auth_atom_id")
    i_x, i_y, i_z = col("Cartn_x"), col("Cartn_y"), col("Cartn_z")
    i_b = col("B_iso_or_equiv")
    i_model = col("pdbx_PDB_model_num")
    i_alt = col("label_alt_id")

    residues = OrderedDict()
    first_model = None
    ncol = len(cols)
    for row in data_rows:
        tok = _TOKEN_RE.findall(row) if ('"' in row or "'" in row) else row.split()
        if len(tok) < ncol:
            continue
        tok = [t[1:-1] if len(t) > 1 and t[0] == t[-1] and t[0] in "'\"" else t for t in tok]
        if i_model is not None:
            if first_model is None:
                first_model = tok[i_model]
            elif tok[i_model] != first_model:
                break
        if i_alt is not None and tok[i_alt] not in (".", "?", "A"):
            continue
        seq_id = tok[i_seq]
        if seq_id in (".", "?"):
            continue  # ligand / non-polymer
        key = (tok[i_chain], seq_id)
        r = residues.get(key)
        if r is None:
            r = residues[key] = dict(chain=tok[i_chain], seq_id=int(seq_id), name=tok[i_res],
                                     rep=None, coords=[], b=[])
        xyz = (float(tok[i_x]), float(tok[i_y]), float(tok[i_z]))
        r["coords"].append(xyz)
        if i_b is not None:
            r["b"].append(float(tok[i_b]))
        if tok[i_atom] in REP_ATOMS and r["rep"] is None:
            r["rep"] = xyz

    chains = OrderedDict()
    for (ch, _), r in residues.items():
        coord = np.array(r["rep"] if r["rep"] is not None else np.mean(r["coords"], axis=0))
        chains.setdefault(ch, []).append(dict(
            seq_id=r["seq_id"], name=r["name"], coord=coord,
            plddt=float(np.mean(r["b"])) if r["b"] else float("nan")))
    for ch in chains:
        chains[ch].sort(key=lambda d: d["seq_id"])
    return chains


def chain_sequence(res_list):
    return "".join(THREE2ONE.get(r["name"], "X") for r in res_list)


def chain_type(res_list):
    na = sum(1 for r in res_list if r["name"] in NA_NAMES)
    return "nucleic" if na > len(res_list) / 2 else "protein"


# --------------------------------------------------------------------------- #
#  Structural comparison
# --------------------------------------------------------------------------- #
def kabsch(P, Q):
    """Rotation R, centroids pc, qc so that (P-pc)@R + qc ~ Q."""
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(U @ Vt))
    D = np.diag([1.0, 1.0, d if d != 0 else 1.0])
    return U @ D @ Vt, pc, qc


def apply(P, T):
    R, pc, qc = T
    return (P - pc) @ R + qc


def rmsd_after_fit(P, Q):
    if len(P) < 3:
        return float("nan")
    return float(np.sqrt(np.mean(np.sum((apply(P, kabsch(P, Q)) - Q) ** 2, axis=1))))


def tm_score(P, Q, L_norm=None):
    """TM-score with fixed residue correspondence (TM-score program style
    heuristic search). Returns (tm, transform)."""
    n = len(P)
    L = L_norm or n
    if n < 3:
        return float("nan"), None
    d0 = 1.24 * (max(L, 19) - 15) ** (1.0 / 3.0) - 1.8
    d0 = max(d0, 0.5)
    d_search = min(max(d0, 4.5), 8.0)
    best, bestT = -1.0, None
    frag_lens = sorted({n, max(n // 2, 4), max(n // 4, 4), min(20, n)}, reverse=True)
    max_starts = {0: 1, 1: 3, 2: 7, 3: 10}
    for k, fl in enumerate(frag_lens):
        if fl > n:
            continue
        nstart = n - fl + 1
        ns = min(nstart, max_starts.get(k, 10))
        starts = sorted({int(round(x)) for x in np.linspace(0, nstart - 1, ns)})
        for s in starts:
            idx = np.arange(s, s + fl)
            for _ in range(20):
                if len(idx) < 3:
                    break
                T = kabsch(P[idx], Q[idx])
                d = np.linalg.norm(apply(P, T) - Q, axis=1)
                tm = float(np.sum(1.0 / (1.0 + (d / d0) ** 2)) / L)
                if tm > best:
                    best, bestT = tm, T
                cut = d_search
                new = np.where(d < cut)[0]
                while len(new) < 3 and cut < 50:
                    cut += 0.5
                    new = np.where(d < cut)[0]
                if np.array_equal(new, idx):
                    break
                idx = new
    return best, bestT


def lddt_ca(P, Q, cutoff=15.0):
    """Global CA-lDDT of model P against reference Q (superposition free)."""
    if len(P) < 3:
        return float("nan")
    dq = np.linalg.norm(Q[:, None, :] - Q[None, :, :], axis=-1)
    dp = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=-1)
    mask = (dq < cutoff)
    np.fill_diagonal(mask, False)
    diff = np.abs(dq - dp)[mask]
    if diff.size == 0:
        return float("nan")
    return float(np.mean([(diff < t).mean() for t in (0.5, 1.0, 2.0, 4.0)]))


def compare_structs(P, Q, plP, plQ, core_cut):
    tm, T = tm_score(P, Q)
    dev = np.linalg.norm(apply(P, T) - Q, axis=1) if T is not None else np.full(len(P), np.nan)
    core = (plP >= core_cut) & (plQ >= core_cut)
    return dict(
        tm=tm,
        rmsd=rmsd_after_fit(P, Q),
        core_rmsd=rmsd_after_fit(P[core], Q[core]) if core.sum() >= 10 else float("nan"),
        n_core=int(core.sum()),
        lddt=0.5 * (lddt_ca(P, Q) + lddt_ca(Q, P)),
    ), dev


# --------------------------------------------------------------------------- #
#  Sequence alignment (semi-global Gotoh, identity scoring)
# --------------------------------------------------------------------------- #
def align(a, b, match=4, mismatch=-2, gap_open=-10, gap_ext=-1):
    """Return list of aligned index pairs (i, j).  End gaps are free."""
    n, m = len(a), len(b)
    NEG = -10 ** 9
    M = [[NEG] * (m + 1) for _ in range(n + 1)]
    X = [[NEG] * (m + 1) for _ in range(n + 1)]  # gap in b (consume a)
    Y = [[NEG] * (m + 1) for _ in range(n + 1)]  # gap in a (consume b)
    M[0][0] = 0
    for i in range(1, n + 1):
        X[i][0] = 0
    for j in range(1, m + 1):
        Y[0][j] = 0
    for i in range(1, n + 1):
        ai = a[i - 1]
        Mi, Mp, Xi, Xp, Yi, Yp = M[i], M[i - 1], X[i], X[i - 1], Y[i], Y[i - 1]
        for j in range(1, m + 1):
            s = match if ai == b[j - 1] else mismatch
            Mi[j] = max(Mp[j - 1], Xp[j - 1], Yp[j - 1]) + s
            Xi[j] = max(Mp[j] + gap_open, Xp[j] + gap_ext, Yp[j] + gap_open)
            Yi[j] = max(Mi[j - 1] + gap_open, Yi[j - 1] + gap_ext, Xi[j - 1] + gap_open)
    # free end gaps: best cell in last row / column
    best, bi, bj, bs = NEG, n, m, "M"
    for j in range(m + 1):
        for st, mat in (("M", M), ("X", X), ("Y", Y)):
            if mat[n][j] > best:
                best, bi, bj, bs = mat[n][j], n, j, st
    for i in range(n + 1):
        for st, mat in (("M", M), ("X", X), ("Y", Y)):
            if mat[i][m] > best:
                best, bi, bj, bs = mat[i][m], i, m, st
    pairs, i, j, st = [], bi, bj, bs
    while i > 0 and j > 0:
        if st == "M":
            pairs.append((i - 1, j - 1))
            prev = M[i][j] - (match if a[i - 1] == b[j - 1] else mismatch)
            i, j = i - 1, j - 1
            st = "M" if M[i][j] == prev else ("X" if X[i][j] == prev else "Y")
        elif st == "X":
            v = X[i][j]
            st = "M" if M[i - 1][j] + gap_open == v else ("X" if X[i - 1][j] + gap_ext == v else "Y")
            i -= 1
        else:
            v = Y[i][j]
            st = "M" if M[i][j - 1] + gap_open == v else ("Y" if Y[i][j - 1] + gap_ext == v else "X")
            j -= 1
        if (st == "X" and i == 0) or (st == "Y" and j == 0):
            break
    pairs.reverse()
    return pairs


def kmer_overlap(a, b, k=3):
    A = {a[i:i + k] for i in range(len(a) - k + 1)}
    B = {b[i:i + k] for i in range(len(b) - k + 1)}
    if not A or not B:
        return 0.0
    return len(A & B) / min(len(A), len(B))


# --------------------------------------------------------------------------- #
#  Statistics
# --------------------------------------------------------------------------- #
def perm_test(a, b, n_iter=20000, seed=0):
    """Two-sided permutation test on difference of means. Returns (diff, p)."""
    a, b = np.array(clean(a)), np.array(clean(b))
    if len(a) < 2 or len(b) < 2:
        return (float(a.mean() - b.mean()) if len(a) and len(b) else float("nan")), float("nan")
    obs = a.mean() - b.mean()
    pool = np.concatenate([a, b])
    na, n = len(a), len(pool)
    tot = pool.sum()
    eps = 1e-12
    if math.comb(n, na) <= n_iter:
        cnt = tot_c = 0
        for comb in itertools.combinations(range(n), na):
            sa = pool[list(comb)].sum()
            d = sa / na - (tot - sa) / (n - na)
            cnt += abs(d) >= abs(obs) - eps
            tot_c += 1
        return float(obs), cnt / tot_c
    rng = np.random.default_rng(seed)
    cnt = 0
    for _ in range(n_iter):
        perm = rng.permutation(n)
        sa = pool[perm[:na]].sum()
        d = sa / na - (tot - sa) / (n - na)
        cnt += abs(d) >= abs(obs) - eps
    return float(obs), (cnt + 1) / (n_iter + 1)


def cliffs_delta(a, b):
    a, b = clean(a), clean(b)
    if not a or not b:
        return float("nan")
    gt = sum(1 for x in a for y in b if x > y)
    lt = sum(1 for x in a for y in b if x < y)
    return (gt - lt) / (len(a) * len(b))


# --------------------------------------------------------------------------- #
#  Discovery
# --------------------------------------------------------------------------- #
SERVER_RE = re.compile(r"^(?P<job>.+)_model_(?P<idx>\d+)\.cif$", re.I)
LOCAL_SAMPLE_DIR_RE = re.compile(r"^seed-(?P<seed>-?\d+)_sample-(?P<sample>\d+)$", re.I)


def load_json(path):
    try:
        with open(path, "r", encoding="utf-8") as fh:
            return json.load(fh)
    except Exception:
        return None


PRUNE_DIRS = {".git", ".svn", ".hg", "node_modules", "__pycache__", "site-packages", ".venv", "venv",
              "$recycle.bin", "system volume information", "windows", "program files",
              "program files (x86)", "programdata", "proc", "sys", "dev", "snap", ".cache", ".conda",
              "anaconda3", "miniconda3", "appdata"}


def prune_nested(paths):
    """Drop duplicates and paths that lie inside another given path."""
    out = []
    norm = sorted({os.path.abspath(p) for p in paths}, key=len)
    for p in norm:
        key = os.path.normcase(p).rstrip("\\/")
        if not any(key == os.path.normcase(q).rstrip("\\/") or
                   key.startswith(os.path.normcase(q).rstrip("\\/") + os.sep) for q in out):
            out.append(p)
    return out


def default_out(targets):
    if len(targets) == 1:
        return os.path.join(targets[0], "af_consistency_report")
    return os.path.join(os.path.expanduser("~"), "AF3_consistency_reports",
                        time.strftime("report_%Y%m%d_%H%M%S"))


def common_base(paths):
    try:
        return os.path.commonpath(paths)
    except ValueError:  # different drives
        return ""


def walk_many(targets, prune=True):
    """os.walk over several roots (sorted), skipping system/tool dirs, ignoring permission errors."""
    for top in targets:
        for root, dirs, files in os.walk(top, onerror=lambda e: None):
            if prune:
                dirs[:] = [d for d in dirs if d.lower() not in PRUNE_DIRS and not d.startswith(".")]
            dirs.sort()
            yield top, root, dirs, files


def first_existing(*paths):
    for p in paths:
        if p and os.path.isfile(p):
            return p
    return None


def glob_one(directory, suffix):
    try:
        for f in sorted(os.listdir(directory)):
            if f.endswith(suffix):
                return os.path.join(directory, f)
    except OSError:
        pass
    return None


def seeds_from_request(req):
    """AF server job_request (list) or local AF3 input json (dict)."""
    if req is None:
        return None, None
    entry = req[0] if isinstance(req, list) and req else req
    if not isinstance(entry, dict):
        return None, None
    seeds = entry.get("modelSeeds")
    return ([str(s) for s in seeds] if seeds else None), entry.get("name")


def discover(targets, out_dir):
    """Return dict job_key -> dict(name, dir, request, models=[...]).
    Walks every target recursively (any depth)."""
    jobs = OrderedDict()
    skip_parts = {"templates", "msas"}
    out_abs = os.path.abspath(out_dir)
    seen_files = set()
    for top, root, dirs, files in walk_many(targets):
        if os.path.abspath(root).startswith(out_abs) or os.path.basename(root).startswith("af_consistency_report"):
            dirs[:] = []
            continue
        rel_parts = set(os.path.relpath(root, top).replace("\\", "/").lower().split("/"))
        if rel_parts & skip_parts:
            continue
        files = [f for f in files if os.path.join(root, f) not in seen_files]
        seen_files.update(os.path.join(root, f) for f in files)
        has_seed_dirs = any(LOCAL_SAMPLE_DIR_RE.match(d) for d in dirs)
        for f in sorted(files):
            if not f.lower().endswith(".cif") or "template" in f.lower():
                continue
            path = os.path.join(root, f)
            dname = os.path.basename(root)
            mdir = LOCAL_SAMPLE_DIR_RE.match(dname)
            ms = SERVER_RE.match(f)
            if mdir:  # local AF3 sample
                parent = os.path.dirname(root)
                job_name = os.path.basename(parent)
                key = ("local", parent)
                seed, sample = mdir.group("seed"), int(mdir.group("sample"))
                summ = first_existing(os.path.join(root, "summary_confidences.json"),
                                      glob_one(root, "summary_confidences.json"))
                full = first_existing(os.path.join(root, "confidences.json"),
                                      glob_one(root, "_confidences.json"))
                req = first_existing(glob_one(parent, "_data.json"))
                label = f"seed{seed}_s{sample}"
            elif ms:  # AF server
                job_name = ms.group("job")
                key = ("server", root, job_name)
                sample = int(ms.group("idx"))
                summ = first_existing(os.path.join(root, f"{job_name}_summary_confidences_{sample}.json"))
                full = first_existing(os.path.join(root, f"{job_name}_full_data_{sample}.json"))
                req = first_existing(os.path.join(root, f"{job_name}_job_request.json"))
                seed = None
                label = f"m{sample}"
            else:
                if has_seed_dirs and f.endswith("_model.cif"):
                    continue  # local top-ranked copy of a sample - skip duplicate
                stem = f[:-4]
                job_name = stem[:-6] if stem.endswith("_model") else stem
                key = ("single", root, job_name)
                sample = 0
                summ = first_existing(os.path.join(root, f"{job_name}_summary_confidences.json"))
                full = first_existing(os.path.join(root, f"{job_name}_confidences.json"))
                req = first_existing(os.path.join(root, f"{job_name}_data.json"))
                seed = None
                label = "m0"
            job = jobs.get(key)
            if job is None:
                job = jobs[key] = dict(name=job_name, dir=root if key[0] != "local" else key[1],
                                       request=req, models=[])
            job["models"].append(dict(path=path, sample=sample, seed=seed, label=label,
                                      summary_path=summ, full_path=full))
    return jobs


# --------------------------------------------------------------------------- #
#  Loading models
# --------------------------------------------------------------------------- #
def load_model(m):
    chains = read_cif(m["path"])
    m["chains"] = chains
    m["chain_seqs"] = OrderedDict((c, chain_sequence(r)) for c, r in chains.items())
    m["chain_types"] = {c: chain_type(r) for c, r in chains.items()}
    s = load_json(m["summary_path"]) if m["summary_path"] else None
    s = s or {}
    m["ptm"] = s.get("ptm")
    m["iptm"] = s.get("iptm")
    m["ranking_score"] = s.get("ranking_score")
    m["fraction_disordered"] = s.get("fraction_disordered")
    hc = s.get("has_clash")
    m["has_clash"] = bool(hc) if hc is not None else None
    m["chain_ptm"] = s.get("chain_ptm")
    m["mean_pae"] = float("nan")
    m["interchain_pae"] = float("nan")
    if m["full_path"]:
        fd = load_json(m["full_path"])
        if fd and fd.get("pae") is not None:
            pae = np.array(fd["pae"], dtype=float)
            m["mean_pae"] = float(np.nanmean(pae))
            tc = fd.get("token_chain_ids")
            if tc is not None and len(set(tc)) > 1 and len(tc) == pae.shape[0]:
                tc = np.array(tc)
                inter = tc[:, None] != tc[None, :]
                m["interchain_pae"] = float(np.nanmean(pae[inter]))
    with open(m["path"], "rb") as fh:
        m["md5"] = hashlib.md5(fh.read()).hexdigest()


def canonical_order(m):
    """Chain order canonicalised by (type, sequence, chain id) so that the same
    complex predicted with different chain letters lines up."""
    return sorted(m["chains"].keys(), key=lambda c: (m["chain_types"][c], m["chain_seqs"][c], c))


def flatten(m, order):
    coords, pl = [], []
    for c in order:
        for r in m["chains"][c]:
            coords.append(r["coord"])
            pl.append(r["plddt"])
    return np.array(coords), np.array(pl)


# --------------------------------------------------------------------------- #
#  Verdicts
# --------------------------------------------------------------------------- #
def reproducibility_level(tm_min, core_rmsd_max, args):
    if tm_min is None or math.isnan(tm_min):
        return "N/A (single model)"
    cr = core_rmsd_max if not math.isnan(core_rmsd_max) else 99
    if tm_min >= args.tm_high and cr <= args.core_rmsd_high:
        return "HIGH"
    if tm_min >= args.tm_mod or cr <= args.core_rmsd_mod:
        return "MODERATE"
    return "LOW"


def confidence_level(plddt, ptm, iptm, is_complex):
    if math.isnan(plddt):
        return "UNKNOWN"
    ptm = float("nan") if ptm is None else ptm
    iptm = float("nan") if iptm is None else iptm

    def ok(v, thr):
        return math.isnan(v) or v >= thr

    if plddt >= 80 and ok(ptm, 0.7) and (not is_complex or ok(iptm, 0.8)):
        return "HIGH"
    if plddt >= 70 and ok(ptm, 0.5) and (not is_complex or ok(iptm, 0.6)):
        return "MEDIUM"
    return "LOW"


def usability(repro, conf, clash, rank_range, args):
    if repro.startswith("N/A"):
        txt = f"SINGLE MODEL - reproducibility cannot be assessed (confidence {conf})"
    elif conf == "LOW":
        txt = ("CONSISTENT BUT LOW CONFIDENCE - models agree, but AF is not confident; "
               "do not over-interpret") if repro == "HIGH" else \
              "UNRELIABLE - low confidence and models disagree"
    elif repro == "HIGH":
        txt = "STABLE - suitable for downstream use"
    elif repro == "MODERATE":
        txt = ("STABLE CORE - use high-pLDDT regions; variable regions "
               "(see per-residue RMSF) need caution")
    else:
        txt = "UNSTABLE - models disagree; run more seeds / do not rely on a single model"
    notes = []
    if clash:
        notes.append("clashes flagged in some models")
    if not math.isnan(rank_range) and rank_range > args.rank_noise:
        notes.append(f"ranking_score spread {rank_range:.3f} > {args.rank_noise}")
    return txt + (" [" + "; ".join(notes) + "]" if notes else "")


# --------------------------------------------------------------------------- #
#  Main analysis
# --------------------------------------------------------------------------- #
def analysis_main(argv=None):
    ap = argparse.ArgumentParser(
        description="Detect AlphaFold 3 jobs / sequence sets in a folder and test "
                    "whether the predictions are stable and whether sets differ meaningfully.")
    ap.add_argument("targets", nargs="+", help="one or more directories (searched recursively)")
    ap.add_argument("--out", help="output dir (default: <target>/af_consistency_report, or "
                                  "./af_consistency_report_<time> for several targets)")
    ap.add_argument("--core-plddt", type=float, default=70.0,
                    help="pLDDT cut-off defining the confident core (default 70)")
    ap.add_argument("--min-identity", type=float, default=0.30,
                    help="min sequence identity to compare two sets structurally (default 0.30)")
    ap.add_argument("--tm-high", type=float, default=0.90, help="min pairwise TM for HIGH reproducibility")
    ap.add_argument("--tm-mod", type=float, default=0.75, help="min pairwise TM for MODERATE reproducibility")
    ap.add_argument("--core-rmsd-high", type=float, default=1.5, help="max core RMSD (A) for HIGH")
    ap.add_argument("--core-rmsd-mod", type=float, default=2.5, help="max core RMSD (A) for MODERATE")
    ap.add_argument("--rank-noise", type=float, default=0.05,
                    help="ranking_score spread regarded as noise (default 0.05)")
    ap.add_argument("--res-plddt-delta", type=float, default=10.0,
                    help="per-residue |dpLDDT| needed to flag a region between sets (default 10)")
    ap.add_argument("--res-dev", type=float, default=3.0,
                    help="per-residue CA deviation (A) needed to flag a region between sets (default 3)")
    ap.add_argument("--max-models", type=int, default=25,
                    help="max models per set used in pairwise comparisons (top by ranking_score)")
    ap.add_argument("--no-offset", action="store_true",
                    help="do not auto-renumber residues from job names like *_112_608")
    ap.add_argument("--no-plots", action="store_true")
    args = ap.parse_args(argv)

    targets = prune_nested([os.path.abspath(t) for t in args.targets])
    for t in targets:
        if not os.path.isdir(t):
            sys.exit(f"Not a directory: {t}")
    target = common_base(targets)
    out = os.path.abspath(args.out) if args.out else default_out(targets)

    def relp(p):
        try:
            return os.path.relpath(p, target) if target else p
        except ValueError:
            return p
    os.makedirs(out, exist_ok=True)

    R = []  # report lines

    def say(s=""):
        R.append(s)
        print(s)

    say("=" * 78)
    say("AlphaFold 3 consistency / difference report")
    for t in targets:
        say(f"Target : {t}")
    say("=" * 78)

    # ---------------- discovery & loading ------------------------------------
    jobs = discover(targets, out)
    if not jobs:
        sys.exit("No AlphaFold model .cif files found.")
    all_models = []
    for key, job in list(jobs.items()):
        req = load_json(job["request"]) if job["request"] else None
        seeds, _ = seeds_from_request(req)
        job["seeds"] = seeds
        good = []
        for m in job["models"]:
            try:
                load_model(m)
            except Exception as e:
                print(f"  ! could not read {m['path']}: {e}")
                continue
            if m["seed"] is None:
                m["seed"] = seeds[0] if seeds and len(seeds) == 1 else ("/".join(seeds) if seeds else "unknown")
            m["job"] = job["name"]
            m["job_dir"] = job["dir"]
            good.append(m)
        if not good:
            del jobs[key]
            continue
        good.sort(key=lambda m: (str(m["seed"]), m["sample"]))
        job["models"] = good
        all_models.extend(good)
        # consistency of sequence inside job
        sigs = {tuple(sorted(m["chain_seqs"].values())) for m in good}
        job["seq_mismatch"] = len(sigs) > 1

    # duplicates (byte-identical model files)
    by_md5 = defaultdict(list)
    for m in all_models:
        by_md5[m["md5"]].append(m)
    dups = [v for v in by_md5.values() if len(v) > 1]

    # ---------------- sequence sets ------------------------------------------
    set_map = OrderedDict()
    for job in jobs.values():
        m0 = job["models"][0]
        sig = tuple(sorted((m0["chain_types"][c], s) for c, s in m0["chain_seqs"].items()))
        set_map.setdefault(sig, []).append(job)
    sets = []
    for i, (sig, sjobs) in enumerate(set_map.items(), 1):
        names = [j["name"] for j in sjobs]
        label = f"S{i}"
        models = [m for j in sjobs for m in j["models"]]
        m0 = models[0]
        order = canonical_order(m0)
        st = dict(id=label, jobs=sjobs, models=models, sig=sig, order=order,
                  seqs=[m0["chain_seqs"][c] for c in order],
                  types=[m0["chain_types"][c] for c in order],
                  name=names[0] if len(set(names)) == 1 else os.path.commonprefix(names).rstrip("_") or names[0])
        st["is_complex"] = len(order) > 1
        st["length"] = sum(len(s) for s in st["seqs"])
        # residue numbering offset from job name (single chain only)
        st["offset"] = 0
        if not args.no_offset and len(order) == 1:
            mm = re.search(r"(\d+)[_-](\d+)$", sjobs[0]["name"])
            if mm and int(mm.group(2)) - int(mm.group(1)) + 1 == st["length"]:
                st["offset"] = int(mm.group(1)) - 1
        for m in models:
            m["set"] = label
            o = canonical_order(m)
            m["xyz"], m["pl"] = flatten(m, o)
            m["mean_plddt"] = float(np.nanmean(m["pl"]))
        sets.append(st)

    say(f"\nFound {len(all_models)} models in {len(jobs)} jobs -> {len(sets)} distinct sequence set(s)\n")
    for st in sets:
        chains_desc = ", ".join(f"{t}:{len(s)}aa" if t == 'protein' else f"{t}:{len(s)}nt"
                                for t, s in zip(st["types"], st["seqs"]))
        say(f"[{st['id']}] {st['name']}   chains: {chains_desc}"
            + (f"   (numbering offset +{st['offset']} from job name)" if st["offset"] else ""))
        for j in st["jobs"]:
            seeds = sorted({str(m['seed']) for m in j['models']})
            say(f"     job {j['name']:<40} {len(j['models'])} models  seeds: {', '.join(seeds)}"
                f"   ({relp(j['dir'])})")
            if j["seq_mismatch"]:
                say("     ! WARNING: models inside this job have different sequences")
        seed_list = [str(m["seed"]) for m in st["models"]]
        if len(st["jobs"]) > 1:
            job_seeds = [frozenset(str(m["seed"]) for m in j["models"]) for j in st["jobs"]]
            shared = set.intersection(*[set(s) for s in job_seeds]) - {"unknown"}
            if shared:
                say(f"     ! jobs share seed(s) {sorted(shared)} - these are NOT independent replicates")
        if len(set(seed_list)) == 1:
            say("     note: all models come from ONE seed (diffusion samples share the same trunk);"
                " run >=3 seeds for robust reproducibility claims")
    if dups:
        say("\n! Byte-identical model files detected (same run counted twice?):")
        for v in dups:
            say("     " + "  ==  ".join(relp(m["path"]) for m in v))

    # ---------------- relationships between sets -----------------------------
    rel = {}
    if len(sets) > 1:
        say("\n" + "-" * 78)
        say("SEQUENCE RELATIONSHIPS BETWEEN SETS")
        say("-" * 78)
    for a, b in itertools.combinations(range(len(sets)), 2):
        A, B = sets[a], sets[b]
        info = dict(identity=0.0, cls="distinct", mapA=None, mapB=None, mutations=[])
        if len(A["seqs"]) == len(B["seqs"]) and A["types"] == B["types"]:
            # greedy chain matching
            cand = []
            for i, sa in enumerate(A["seqs"]):
                for j, sb in enumerate(B["seqs"]):
                    if A["types"][i] == B["types"][j]:
                        cand.append((kmer_overlap(sa, sb), i, j))
            cand.sort(reverse=True)
            usedA, usedB, pairs_ch = set(), set(), []
            for ov, i, j in cand:
                if i not in usedA and j not in usedB:
                    usedA.add(i)
                    usedB.add(j)
                    pairs_ch.append((i, j, ov))
            offA = np.cumsum([0] + [len(s) for s in A["seqs"]])
            offB = np.cumsum([0] + [len(s) for s in B["seqs"]])
            mapA, mapB, ident, alen, muts = [], [], 0, 0, []
            for i, j, ov in sorted(pairs_ch):
                sa, sb = A["seqs"][i], B["seqs"][j]
                if ov < 0.05:
                    continue
                pr = align(sa, sb)
                for x, y in pr:
                    mapA.append(offA[i] + x)
                    mapB.append(offB[j] + y)
                    if sa[x] == sb[y]:
                        ident += 1
                    else:
                        muts.append((len(mapA) - 1, sa[x], sb[y]))
                alen += min(len(sa), len(sb))
            identity = ident / alen if alen else 0.0
            cov = len(mapA) / max(A["length"], B["length"]) if mapA else 0.0
            info.update(identity=identity, coverage=cov, mapA=np.array(mapA, dtype=int),
                        mapB=np.array(mapB, dtype=int), mutations=muts, n_aligned=len(mapA))
            if identity >= 0.95:
                info["cls"] = "near-identical"
            elif identity >= 0.40:
                info["cls"] = "homologous"
            elif identity >= args.min_identity:
                info["cls"] = "distant homologs"
        rel[(a, b)] = info
        say(f"{A['id']} vs {B['id']}: identity {100 * info['identity']:.1f}%"
            + (f", aligned {info.get('n_aligned', 0)} residues, {len(info['mutations'])} substitutions"
               if info["mapA"] is not None else " (different chain composition)")
            + f"  -> {info['cls'].upper()}")

    # ---------------- per-model table -----------------------------------------
    with open(os.path.join(out, "models.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["set", "job", "model", "seed", "sample", "ranking_score", "ptm", "iptm",
                    "mean_plddt", "fraction_disordered", "has_clash", "mean_pae",
                    "interchain_pae", "path"])
        for m in all_models:
            w.writerow([m["set"], m["job"], m["label"], m["seed"], m["sample"],
                        m["ranking_score"], m["ptm"], m["iptm"], round(m["mean_plddt"], 2),
                        m["fraction_disordered"], m["has_clash"], fmt(m["mean_pae"], 3),
                        fmt(m["interchain_pae"], 3), relp(m["path"])])

    def top_models(st, k):
        return sorted(st["models"], key=lambda m: -(m["ranking_score"] if m["ranking_score"] is not None
                                                    else m["mean_plddt"] / 100.0))[:k]

    # ---------------- within-set analysis -------------------------------------
    say("\n" + "-" * 78)
    say("WITHIN-SET REPRODUCIBILITY (models / seeds / repeat jobs of the same sequence)")
    say("-" * 78)
    pw_rows = []
    summary = dict(target=target or "; ".join(targets), targets=targets, out=out, sets=[], cross=[])
    summary["n_models"], summary["n_jobs"] = len(all_models), len(jobs)
    summary["relations"] = [dict(a=sets[a]["id"], b=sets[b]["id"], identity=info["identity"], cls=info["cls"],
                                 n_aligned=info.get("n_aligned", 0), substitutions=len(info["mutations"]))
                            for (a, b), info in rel.items()]
    summary["duplicates"] = [[relp(m["path"]) for m in v] for v in dups]
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        have_plt = not args.no_plots
    except Exception:
        have_plt = False

    for st in sets:
        models = top_models(st, args.max_models)
        ref = models[0]
        st["ref"] = ref
        n = len(models)
        within_job, between_job = [], []
        devs = [np.zeros(len(ref["xyz"]))]
        for i, j in itertools.combinations(range(n), 2):
            mi, mj = models[i], models[j]
            if len(mi["xyz"]) != len(mj["xyz"]):
                continue
            res, _ = compare_structs(mi["xyz"], mj["xyz"], mi["pl"], mj["pl"], args.core_plddt)
            kind = "same_job" if mi["job_dir"] == mj["job_dir"] and mi["job"] == mj["job"] else "diff_job"
            if kind == "same_job" and str(mi["seed"]) != str(mj["seed"]):
                kind = "same_job_diff_seed"
            res.update(set=st["id"], a=f"{mi['job']}:{mi['label']}", b=f"{mj['job']}:{mj['label']}", kind=kind)
            pw_rows.append(res)
            (within_job if kind == "same_job" else between_job).append(res)
        for m in models[1:]:
            if len(m["xyz"]) == len(ref["xyz"]):
                _, d = compare_structs(m["xyz"], ref["xyz"], m["pl"], ref["pl"], args.core_plddt)
                devs.append(d)
        devs = np.array(devs)
        rmsf = np.sqrt(np.mean(devs ** 2, axis=0)) if len(devs) > 1 else np.zeros(len(ref["xyz"]))
        pls = np.array([m["pl"] for m in models if len(m["pl"]) == len(ref["pl"])])
        st["pl_mean"], st["pl_sd"] = pls.mean(0), (pls.std(0, ddof=1) if len(pls) > 1 else np.zeros(pls.shape[1]))
        st["rmsf"] = rmsf

        allp = within_job + between_job
        tm_s = stats([p["tm"] for p in allp])
        cr_s = stats([p["core_rmsd"] for p in allp])
        rm_s = stats([p["rmsd"] for p in allp])
        ld_s = stats([p["lddt"] for p in allp])
        rk = stats([m["ranking_score"] for m in st["models"]])
        pt = stats([m["ptm"] for m in st["models"]])
        ip = stats([m["iptm"] for m in st["models"]])
        pl = stats([m["mean_plddt"] for m in st["models"]])
        fd = stats([m["fraction_disordered"] for m in st["models"]])
        pa = stats([m["mean_pae"] for m in st["models"]])
        clash = any(m["has_clash"] for m in st["models"])

        repro = reproducibility_level(tm_s["min"] if allp else float("nan"), cr_s["max"], args)
        conf = confidence_level(pl["mean"], pt["mean"], ip["mean"] if ip["n"] else None, st["is_complex"])
        verdict = usability(repro, conf, clash, rk["range"], args)
        st["verdict"], st["repro"], st["conf"] = verdict, repro, conf

        say(f"\n[{st['id']}] {st['name']}  ({len(st['models'])} models, {len(st['jobs'])} job(s))")
        say(f"   ranking_score  {fmt(rk['mean'])} +/- {fmt(rk['sd'])}  (range {fmt(rk['min'])}-{fmt(rk['max'])})")
        say(f"   pTM            {fmt(pt['mean'])} +/- {fmt(pt['sd'])}  (range {fmt(pt['min'])}-{fmt(pt['max'])})")
        if ip["n"]:
            say(f"   ipTM           {fmt(ip['mean'])} +/- {fmt(ip['sd'])}  (range {fmt(ip['min'])}-{fmt(ip['max'])})")
        say(f"   mean pLDDT     {fmt(pl['mean'], 1)} +/- {fmt(pl['sd'], 2)}  (range {fmt(pl['min'], 1)}-{fmt(pl['max'], 1)})")
        say(f"   frac. disord.  {fmt(fd['mean'])}    mean PAE {fmt(pa['mean'], 2)} A    clashes: {'YES' if clash else 'no'}")
        if allp:
            say(f"   pairwise TM-score   min {fmt(tm_s['min'])}  median {fmt(tm_s['median'])}   ({len(allp)} pairs)")
            say(f"   pairwise RMSD (all) max {fmt(rm_s['max'], 2)} A  median {fmt(rm_s['median'], 2)} A")
            say(f"   core RMSD (pLDDT>={args.core_plddt:.0f}) max {fmt(cr_s['max'], 2)} A  median {fmt(cr_s['median'], 2)} A")
            say(f"   CA-lDDT              min {fmt(ld_s['min'])}  median {fmt(ld_s['median'])}")
            if within_job and between_job:
                say(f"   TM within-job median {fmt(stats([p['tm'] for p in within_job])['median'])}"
                    f"  vs between-job/seed median {fmt(stats([p['tm'] for p in between_job])['median'])}")
            if tm_s["min"] < args.tm_high and ld_s["min"] >= 0.85:
                say("   note: low TM but high lDDT -> local structure conserved, differences are rigid-body/"
                    "domain or tail motions")
        # variable regions
        var = segments(rmsf > 2.0, min_len=3)
        lowc = segments(st["pl_mean"] < 50, min_len=5)
        off = st["offset"]
        if var:
            say("   variable regions (RMSF > 2 A): " + ", ".join(
                f"{s + 1 + off}-{e + 1 + off} (max {rmsf[s:e + 1].max():.1f} A, pLDDT {st['pl_mean'][s:e + 1].mean():.0f})"
                for s, e in var[:12]) + (" ..." if len(var) > 12 else ""))
        if lowc:
            say("   low-confidence regions (pLDDT < 50): " + ", ".join(
                f"{s + 1 + off}-{e + 1 + off}" for s, e in lowc[:12]))
        say(f"   REPRODUCIBILITY: {repro}    CONFIDENCE: {conf}")
        say(f"   ==> {verdict}")
        say(f"   best model: {relp(ref['path'])}")

        # per residue csv
        with open(os.path.join(out, f"per_residue_{st['id']}_{safe_name(st['name'])}.csv"), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["index", "residue_number", "aa", "plddt_mean", "plddt_sd", "rmsf_A"])
            seq = "".join(st["seqs"])
            for k in range(len(rmsf)):
                w.writerow([k + 1, k + 1 + off, seq[k] if k < len(seq) else "", round(st["pl_mean"][k], 2),
                            round(st["pl_sd"][k], 2), round(float(rmsf[k]), 3)])
        if have_plt:
            x = np.arange(1, len(rmsf) + 1) + off
            fig, ax = plt.subplots(2, 1, figsize=(11, 6), sharex=True)
            for m in models:
                if len(m["pl"]) == len(x):
                    ax[0].plot(x, m["pl"], lw=0.7, alpha=0.6)
            ax[0].plot(x, st["pl_mean"], color="k", lw=1.4, label="mean")
            ax[0].axhline(70, ls="--", c="grey", lw=0.7)
            ax[0].set_ylabel("pLDDT")
            ax[0].set_ylim(0, 100)
            ax[0].set_title(f"{st['id']} {st['name']} - {len(models)} models")
            ax[0].legend(loc="lower right")
            ax[1].plot(x, rmsf, color="C3")
            ax[1].axhline(2, ls="--", c="grey", lw=0.7)
            ax[1].set_ylabel("CA RMSF (A)")
            ax[1].set_xlabel("residue")
            fig.tight_layout()
            fig.savefig(os.path.join(out, f"within_{st['id']}_{safe_name(st['name'])}.png"), dpi=150)
            plt.close(fig)

        summary["sets"].append(dict(
            id=st["id"], name=st["name"], jobs=[j["name"] for j in st["jobs"]], n_models=len(st["models"]),
            seeds=sorted({str(m["seed"]) for m in st["models"]}), length=st["length"],
            ranking_score=rk, ptm=pt, iptm=ip if ip["n"] else None, mean_plddt=pl,
            pairwise_tm=tm_s, pairwise_core_rmsd=cr_s, pairwise_lddt=ld_s,
            reproducibility=repro, confidence=conf, verdict=verdict,
            best_model=relp(ref["path"])))

    # ---------------- between-set analysis ------------------------------------
    pb_rows = []
    comparable = [(a, b) for (a, b), info in rel.items()
                  if info["mapA"] is not None and info["identity"] >= args.min_identity and info.get("n_aligned", 0) >= 10]
    if comparable:
        say("\n" + "-" * 78)
        say("BETWEEN-SET COMPARISON (is the difference larger than run-to-run noise?)")
        say("-" * 78)
        say("Rule: a metric difference is MEANINGFUL only if p < 0.05 (permutation test)")
        say("      AND |difference| exceeds the full within-set spread of both sets.")
    practical = dict(ranking_score=0.02, ptm=0.02, iptm=0.03, plddt_aligned=2.0,
                     fraction_disordered=0.02, mean_pae=0.5)
    for a, b in comparable:
        A, B, info = sets[a], sets[b], rel[(a, b)]
        mA, mB = info["mapA"], info["mapB"]
        say(f"\n{A['id']} ({A['name']})  vs  {B['id']} ({B['name']})   "
            f"identity {100 * info['identity']:.1f}%, {len(info['mutations'])} substitutions")
        if abs(A["length"] - B["length"]) / max(A["length"], B["length"]) > 0.05:
            say("   ! construct lengths differ by >5% - global pTM / pLDDT are not directly comparable")
        cross = dict(a=A["id"], b=B["id"], identity=info["identity"], metrics={}, structure={}, regions=[])
        meaningful = []
        rows = []
        for key, label in (("ranking_score", "ranking_score"), ("ptm", "pTM"), ("iptm", "ipTM"),
                           ("plddt_aligned", "pLDDT (aligned res.)"),
                           ("fraction_disordered", "frac. disordered"), ("mean_pae", "mean PAE")):
            if key == "plddt_aligned":
                va = [float(np.nanmean(m["pl"][mA])) for m in A["models"] if len(m["pl"]) == A["length"]]
                vb = [float(np.nanmean(m["pl"][mB])) for m in B["models"] if len(m["pl"]) == B["length"]]
            else:
                va = clean([m[key] for m in A["models"]])
                vb = clean([m[key] for m in B["models"]])
            if len(va) < 1 or len(vb) < 1:
                continue
            sa, sb = stats(va), stats(vb)
            diff, p = perm_test(va, vb)
            noise = max(sa["range"], sb["range"])
            cd = cliffs_delta(va, vb)
            if not math.isnan(p) and p < 0.05 and abs(diff) > noise and abs(diff) >= practical[key]:
                call = "MEANINGFUL"
                meaningful.append(label)
            elif not math.isnan(p) and p < 0.05:
                call = "marginal (within noise)"
            else:
                call = "no difference" if not math.isnan(p) else "n/a (too few models)"
            rows.append((label, sa, sb, diff, p, noise, cd, call))
            cross["metrics"][key] = dict(a=sa, b=sb, diff=diff, p=p, noise=noise, cliffs_delta=cd, call=call)
        say(f"   {'metric':<22}{A['id'] + ' mean':>10}{B['id'] + ' mean':>10}{'diff':>9}{'noise':>8}{'p':>8}  call")
        for label, sa, sb, diff, p, noise, cd, call in rows:
            nd = 1 if "pLDDT" in label or "PAE" in label else 3
            say(f"   {label:<22}{fmt(sa['mean'], nd):>10}{fmt(sb['mean'], nd):>10}{fmt(diff, nd):>9}"
                f"{fmt(noise, nd):>8}{('<0.001' if p < 0.001 else fmt(p, 3)):>8}  {call}")

        # structural: between vs within
        tA, tB = top_models(A, min(args.max_models, 10)), top_models(B, min(args.max_models, 10))
        btw = []
        for ma in tA:
            for mb in tB:
                if len(ma["xyz"]) != A["length"] or len(mb["xyz"]) != B["length"]:
                    continue
                res, _ = compare_structs(ma["xyz"][mA], mb["xyz"][mB], ma["pl"][mA], mb["pl"][mB], args.core_plddt)
                res.update(a=f"{A['id']}:{ma['job']}:{ma['label']}", b=f"{B['id']}:{mb['job']}:{mb['label']}")
                btw.append(res)
                pb_rows.append(res)
        win = [p for p in pw_rows if p["set"] in (A["id"], B["id"])]
        bt, wt = stats([p["tm"] for p in btw]), stats([p["tm"] for p in win])
        bc, wc = stats([p["core_rmsd"] for p in btw]), stats([p["core_rmsd"] for p in win])
        bl, wl = stats([p["lddt"] for p in btw]), stats([p["lddt"] for p in win])
        say(f"   structure            {'within sets':>18}{'between sets':>18}")
        say(f"   TM-score median      {fmt(wt['median']):>18}{fmt(bt['median']):>18}   (between min {fmt(bt['min'])})")
        say(f"   core RMSD median (A) {fmt(wc['median'], 2):>18}{fmt(bc['median'], 2):>18}")
        say(f"   CA-lDDT median       {fmt(wl['median']):>18}{fmt(bl['median']):>18}")
        if bt["n"] == 0:
            s_call = "n/a"
        elif wt["n"] == 0:
            s_call = "SAME FOLD (no within-set replicates to judge noise)" if bt["median"] >= 0.5 else "DIFFERENT FOLD"
        elif bt["median"] < 0.5:
            s_call = "DIFFERENT FOLD"
        elif bt["median"] >= wt["min"] - 0.01 and (math.isnan(bc["median"]) or math.isnan(wc["max"])
                                                     or bc["median"] <= wc["max"] + 0.3):
            s_call = "INDISTINGUISHABLE - between-set differences are within run-to-run noise"
        elif wt["median"] - bt["median"] <= 0.03:
            s_call = "SAME FOLD, small conformational shift slightly above noise"
        else:
            s_call = "SAME FOLD, conformational difference clearly above noise"
        if "clearly" in s_call or "DIFFERENT" in s_call:
            meaningful.append("3D structure")
        say(f"   structure call: {s_call}")
        cross["structure"] = dict(within_tm=wt, between_tm=bt, within_core_rmsd=wc, between_core_rmsd=bc,
                                  within_lddt=wl, between_lddt=bl, call=s_call)

        # per residue
        dA = A["pl_mean"][mA] - B["pl_mean"][mB]
        sdsum = A["pl_sd"][mA] + B["pl_sd"][mB]
        refA, refB = A["ref"], B["ref"]
        _, dev = compare_structs(refA["xyz"][mA], refB["xyz"][mB], refA["pl"][mA], refB["pl"][mB], args.core_plddt)
        noise_dev = A["rmsf"][mA] + B["rmsf"][mB]
        flag_pl = (np.abs(dA) >= args.res_plddt_delta) & (np.abs(dA) > 2 * sdsum)
        flag_st = (dev >= args.res_dev) & (dev > 2 * noise_dev)
        mut_pos = {k for k, _, _ in info["mutations"]}
        offA, offB = A["offset"], B["offset"]
        say("   per-residue regions exceeding noise:")
        nreg = 0
        for kind, mask in (("pLDDT", flag_pl), ("structure", flag_st)):
            for s, e in segments(mask, min_len=3):
                muts = [f"{x}{mA[k] + 1 + offA}{y}"
                        for k, x, y in info["mutations"] if s - 3 <= k <= e + 3]
                val = (f"mean dpLDDT {dA[s:e + 1].mean():+.1f}" if kind == "pLDDT"
                       else f"max dev {dev[s:e + 1].max():.1f} A")
                txt = (f"     {kind:<9} {A['id']} {mA[s] + 1 + offA}-{mA[e] + 1 + offA} / "
                       f"{B['id']} {mB[s] + 1 + offB}-{mB[e] + 1 + offB}: {val}"
                       + (f"; substitutions nearby: {', '.join(muts[:8])}" + (" ..." if len(muts) > 8 else "")
                          if muts else "; no substitution within +/-3"))
                say(txt)
                cross["regions"].append(dict(kind=kind, a_start=int(mA[s] + 1 + offA), a_end=int(mA[e] + 1 + offA),
                                             b_start=int(mB[s] + 1 + offB), b_end=int(mB[e] + 1 + offB),
                                             value=val, substitutions=muts))
                nreg += 1
        if nreg == 0:
            say("     none")
        else:
            meaningful.append(f"{nreg} local region(s)")

        if meaningful:
            final = ("MEANINGFUL DIFFERENCE in: " + ", ".join(meaningful))
        else:
            final = "NO MEANINGFUL DIFFERENCE - the two sets are equivalent within AlphaFold run-to-run noise"
        say(f"   ==> {final}")
        cross["verdict"] = final
        summary["cross"].append(cross)

        with open(os.path.join(out, f"cross_{A['id']}_vs_{B['id']}.csv"), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow([f"{A['id']}_resnum", f"{A['id']}_aa", f"{B['id']}_resnum", f"{B['id']}_aa", "substitution",
                        f"{A['id']}_plddt", f"{A['id']}_plddt_sd", f"{B['id']}_plddt", f"{B['id']}_plddt_sd",
                        "delta_plddt", "ca_deviation_A", f"{A['id']}_rmsf", f"{B['id']}_rmsf",
                        "flag_plddt", "flag_structure"])
            sa_, sb_ = "".join(A["seqs"]), "".join(B["seqs"])
            for k in range(len(mA)):
                w.writerow([mA[k] + 1 + offA, sa_[mA[k]], mB[k] + 1 + offB, sb_[mB[k]], int(k in mut_pos),
                            round(A["pl_mean"][mA[k]], 2), round(A["pl_sd"][mA[k]], 2),
                            round(B["pl_mean"][mB[k]], 2), round(B["pl_sd"][mB[k]], 2),
                            round(float(dA[k]), 2), round(float(dev[k]), 3),
                            round(float(A["rmsf"][mA[k]]), 3), round(float(B["rmsf"][mB[k]]), 3),
                            int(flag_pl[k]), int(flag_st[k])])
        if have_plt:
            x = mA + 1 + offA
            fig, ax = plt.subplots(3, 1, figsize=(11, 8), sharex=True)
            ax[0].fill_between(x, A["pl_mean"][mA] - A["pl_sd"][mA], A["pl_mean"][mA] + A["pl_sd"][mA], alpha=0.25, color="C0")
            ax[0].plot(x, A["pl_mean"][mA], color="C0", lw=1, label=f"{A['id']} {A['name']}")
            ax[0].fill_between(x, B["pl_mean"][mB] - B["pl_sd"][mB], B["pl_mean"][mB] + B["pl_sd"][mB], alpha=0.25, color="C1")
            ax[0].plot(x, B["pl_mean"][mB], color="C1", lw=1, label=f"{B['id']} {B['name']}")
            ax[0].set_ylabel("pLDDT")
            ax[0].set_ylim(0, 100)
            ax[0].legend(loc="lower right", fontsize=8)
            ax[1].bar(x, dA, color=np.where(flag_pl, "C3", "grey"), width=1.0)
            ax[1].set_ylabel(f"dpLDDT ({A['id']}-{B['id']})")
            ax[2].plot(x, dev, color="k", lw=1, label="CA deviation (best models)")
            ax[2].plot(x, noise_dev, color="C2", lw=1, label="RMSF A + RMSF B (noise)")
            ax[2].set_ylabel("A")
            ax[2].legend(loc="upper right", fontsize=8)
            for k, _, _ in info["mutations"]:
                for a_ in ax:
                    a_.axvline(mA[k] + 1 + offA, color="m", lw=0.3, alpha=0.5)
            ax[2].set_xlabel(f"residue ({A['id']} numbering; magenta = substitutions)")
            ax[0].set_title(f"{A['id']} vs {B['id']}  -  identity {100 * info['identity']:.1f}%")
            fig.tight_layout()
            fig.savefig(os.path.join(out, f"cross_{A['id']}_vs_{B['id']}.png"), dpi=150)
            plt.close(fig)

    # ---------------- write tables / summary ---------------------------------
    def dump_pairs(fn, rows):
        with open(os.path.join(out, fn), "w", newline="") as fh:
            w = csv.writer(fh)
            keys = ["set", "kind", "a", "b", "tm", "rmsd", "core_rmsd", "n_core", "lddt"]
            w.writerow(keys)
            for r in rows:
                w.writerow([r.get(k, "") if not isinstance(r.get(k), float) else round(r[k], 4) for k in keys])

    dump_pairs("pairs_within.csv", pw_rows)
    dump_pairs("pairs_between.csv", pb_rows)

    say("\n" + "=" * 78)
    say("OVERALL")
    say("=" * 78)
    for s in summary["sets"]:
        say(f"{s['id']} {s['name']}: {s['verdict']}")
    for c in summary["cross"]:
        say(f"{c['a']} vs {c['b']}: {c['verdict']}")
    say("\nCaveats: diffusion samples from one seed share the same trunk, so p-values computed over them are")
    say("optimistic; differences confirmed across >=3 independent seeds per set are much more convincing.")
    say("pLDDT/pTM are confidence estimates, not accuracy - consistency between runs does not prove correctness.")
    say(f"\nOutputs written to: {out}")

    with open(os.path.join(out, "report.txt"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(R) + "\n")

    def js(o):
        if isinstance(o, (np.floating,)):
            return None if math.isnan(o) else float(o)
        if isinstance(o, float) and math.isnan(o):
            return None
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, dict):
            return {k: js(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [js(v) for v in o]
        return o

    with open(os.path.join(out, "summary.json"), "w", encoding="utf-8") as fh:
        json.dump(js(summary), fh, indent=2)




# =========================================================================== #
#  CRAWLER - find AlphaFold runs anywhere below one or more roots
# =========================================================================== #
def request_sequences(path):
    """Sequences from an AF server job_request.json or a local AF3 *_data.json."""
    req = load_json(path)
    if req is None:
        return None, []
    entry = req[0] if isinstance(req, list) and req else req
    if not isinstance(entry, dict):
        return None, []
    seqs = []
    for item in entry.get("sequences") or []:
        if not isinstance(item, dict):
            continue
        for kind, v in item.items():
            if isinstance(v, dict) and v.get("sequence"):
                n = v.get("count") or (len(v["id"]) if isinstance(v.get("id"), list) else 1)
                seqs += [(kind.replace("Chain", "").replace("Sequence", ""), v["sequence"])] * int(n)
    return entry.get("name"), seqs


def cif_sequences(path):
    try:
        ch = read_cif(path)
        return [(chain_type(r), chain_sequence(r)) for r in ch.values()]
    except Exception:
        return []


def crawl(roots, name_filter="", max_depth=None, prune=True, stop=None, progress=None):
    """Return list of run folders that contain AlphaFold 3 models.
    Each entry: dir, jobs, n_models, seeds, kind, mtime, chains, seq_key, group."""
    found = OrderedDict()
    ndirs = 0
    flt = (name_filter or "").lower()
    roots = prune_nested([os.path.abspath(os.path.expanduser(r)) for r in roots])
    for top, root, dirs, files in walk_many(roots, prune=prune):
        if stop is not None and stop.is_set():
            break
        ndirs += 1
        if progress and ndirs % 100 == 0:
            progress(ndirs, root, len(found))
        base = os.path.basename(root)
        if base.lower() in ("templates", "msas") or base.startswith("af_consistency_report"):
            dirs[:] = []
            continue
        if max_depth is not None:
            depth = 0 if root == top else os.path.relpath(root, top).count(os.sep) + 1
            if depth >= max_depth:
                dirs[:] = []
        cifs = [f for f in files if f.lower().endswith(".cif") and "template" not in f.lower()]
        if not cifs:
            continue
        msd = LOCAL_SAMPLE_DIR_RE.match(base)
        if msd:
            run_dir, job, kind = os.path.dirname(root), os.path.basename(os.path.dirname(root)), "local AF3"
            e = found.setdefault(run_dir, dict(dir=run_dir, jobs=set(), n_models=0, seeds=set(), kind=kind, req=None, cif=None))
            e["jobs"].add(job)
            e["n_models"] += 1
            e["seeds"].add(msd.group("seed"))
            e["cif"] = e["cif"] or os.path.join(root, cifs[0])
            e["req"] = e["req"] or glob_one(run_dir, "_data.json")
            continue
        has_seed_dirs = any(LOCAL_SAMPLE_DIR_RE.match(d) for d in dirs)
        for f in cifs:
            m = SERVER_RE.match(f)
            if m:
                job, kind = m.group("job"), "AF server"
                req = first_existing(os.path.join(root, f"{job}_job_request.json"))
            elif has_seed_dirs:
                continue
            else:
                job, kind = f[:-4], "single model"
                req = None
            e = found.setdefault(root, dict(dir=root, jobs=set(), n_models=0, seeds=set(), kind=kind, req=None, cif=None))
            e["jobs"].add(job)
            e["n_models"] += 1
            e["cif"] = e["cif"] or os.path.join(root, f)
            e["req"] = e["req"] or req
    if progress:
        progress(ndirs, "", len(found))
    out = []
    groups = OrderedDict()
    for e in found.values():
        names = sorted(e["jobs"])
        if flt and flt not in (" ".join(names) + " " + e["dir"]).lower():
            continue
        seqs = []
        if e["req"]:
            _, seqs = request_sequences(e["req"])
            s, _ = seeds_from_request(load_json(e["req"]))
            if s:
                e["seeds"].update(s)
        if not seqs and e["cif"]:
            seqs = cif_sequences(e["cif"])
        key = hashlib.md5("|".join(sorted(q for _, q in seqs)).encode()).hexdigest()[:8] if seqs else None
        if key and key not in groups:
            groups[key] = len(groups) + 1
        try:
            mtime = time.strftime("%Y-%m-%d %H:%M", time.localtime(os.path.getmtime(e["cif"])))
        except OSError:
            mtime = ""
        out.append(dict(dir=e["dir"], jobs=names, n_models=e["n_models"], seeds=sorted(e["seeds"]),
                        kind=e["kind"], mtime=mtime,
                        chains=", ".join(f"{k}:{len(q)}" for k, q in seqs) if seqs else "?",
                        seq_key=key, group=groups.get(key)))
    return out, ndirs


def crawl_main(argv):
    ap = argparse.ArgumentParser(prog="af3_tool.py crawl",
                                 description="Find AlphaFold 3 runs anywhere below one or more folders.")
    ap.add_argument("roots", nargs="+")
    ap.add_argument("--filter", default="", help="only runs whose name/path contains this text")
    ap.add_argument("--max-depth", type=int, default=None)
    ap.add_argument("--no-prune", action="store_true", help="also enter system / hidden / tool folders")
    ap.add_argument("--group", type=int, default=None, help="only runs of this sequence group number")
    ap.add_argument("--analyze", action="store_true", help="analyse all runs found (together)")
    a, rest = ap.parse_known_args(argv)

    def prog(n, cur, nf):
        print(f"\r  scanned {n} folders, {nf} runs found ", end="", flush=True)

    runs, n = crawl(a.roots, a.filter, a.max_depth, not a.no_prune, progress=prog)
    print()
    if a.group is not None:
        runs = [r for r in runs if r["group"] == a.group]
    print(f"{len(runs)} AlphaFold run folder(s) found ({n} folders scanned)\n")
    print(f"{'grp':>3}  {'models':>6}  {'kind':<12} {'chains':<22} {'modified':<16} job / folder")
    for r in runs:
        print(f"{r['group'] or '-':>3}  {r['n_models']:>6}  {r['kind']:<12} {r['chains'][:22]:<22} {r['mtime']:<16} "
              f"{', '.join(r['jobs'])}\n{'':>65}{r['dir']}")
    print("\n'grp' = identical input sequences (same number -> same sequence set).")
    if a.analyze and runs:
        analysis_main([r["dir"] for r in runs] + rest)


# =========================================================================== #
#  WEB GUI (Flask)
# =========================================================================== #
try:
    from flask import Flask, abort, jsonify, request, send_file, send_from_directory
    HAVE_FLASK = True
except ImportError:  # CLI still works without Flask
    HAVE_FLASK = False

    class Flask:  # minimal stub so the module loads
        def __init__(self, *a, **k):
            self.config = {}
            self.json = type("J", (), {})()

        def _deco(self, *a, **k):
            return lambda f: f
        route = get = post = _deco

SELF = os.path.abspath(__file__)
UPLOAD_ROOT = os.path.join(tempfile.gettempdir(), "af_gui_uploads")
CRAWLS = {}


app = Flask(__name__)
app.json.sort_keys = False
app.config["MAX_CONTENT_LENGTH"] = 4 * 1024 ** 3
RUNS = {}
LOCK = threading.Lock()

OPTIONS = [  # (cli flag, label, default, help)
    ("--core-plddt", "Core pLDDT cut-off", 70, "residues above this define the confident core"),
    ("--min-identity", "Min identity to compare sets", 0.30, "fraction, 0-1"),
    ("--tm-high", "TM-score for HIGH reproducibility", 0.90, ""),
    ("--tm-mod", "TM-score for MODERATE", 0.75, ""),
    ("--core-rmsd-high", "Core RMSD (Å) for HIGH", 1.5, ""),
    ("--core-rmsd-mod", "Core RMSD (Å) for MODERATE", 2.5, ""),
    ("--rank-noise", "ranking_score noise level", 0.05, ""),
    ("--res-plddt-delta", "Per-residue ΔpLDDT to flag", 10, ""),
    ("--res-dev", "Per-residue deviation (Å) to flag", 3.0, ""),
    ("--max-models", "Max models per set", 25, "top by ranking_score"),
]


# --------------------------------------------------------------------------- #
def start_run(targets, out, opts, label=None):
    rid = uuid.uuid4().hex[:10]
    cmd = [sys.executable, "-u", SELF, "analyze", *targets, "--out", out]
    for flag, _, default, _ in OPTIONS:
        v = opts.get(flag)
        if v not in (None, "") and str(v) != str(default):
            cmd += [flag, str(v)]
    if opts.get("--no-offset"):
        cmd.append("--no-offset")
    if opts.get("--no-plots"):
        cmd.append("--no-plots")
    run = dict(id=rid, target="; ".join(targets), out=out, label=label or "; ".join(targets), status="running",
               log=[], started=time.time(), cmd=cmd, returncode=None)
    with LOCK:
        RUNS[rid] = run

    def worker():
        try:
            env = dict(os.environ, PYTHONIOENCODING="utf-8", MPLBACKEND="Agg")
            p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                 text=True, encoding="utf-8", errors="replace", env=env)
            run["proc"] = p
            for line in p.stdout:
                run["log"].append(line.rstrip("\n"))
            p.wait()
            run["returncode"] = p.returncode
            ok = p.returncode == 0 and os.path.isfile(os.path.join(out, "summary.json"))
            run["status"] = "done" if ok else "error"
        except Exception as e:  # pragma: no cover
            run["log"].append(f"GUI error: {e}")
            run["status"] = "error"
        run["finished"] = time.time()

    threading.Thread(target=worker, daemon=True).start()
    return run


def get_run(rid):
    run = RUNS.get(rid)
    if not run:
        abort(404)
    return run


# --------------------------------------------------------------------------- #
@app.route("/")
def index():
    return PAGE.replace("__OPTIONS__", json.dumps(OPTIONS)).replace("__HOME__", json.dumps(os.path.expanduser("~")))


@app.post("/api/run")
def api_run():
    d = request.get_json(force=True)
    raw = d.get("targets") or [d.get("target") or ""]
    targets = [os.path.abspath(os.path.expanduser(t.strip().strip('"'))) for t in raw if t and t.strip()]
    if not targets:
        return jsonify(error="No folder given"), 400
    for t in targets:
        if not os.path.isdir(t):
            return jsonify(error=f"Folder not found: {t}"), 400
    targets = prune_nested(targets)
    out = (d.get("out") or "").strip().strip('"') or default_out(targets)
    label = targets[0] if len(targets) == 1 else f"{len(targets)} selected folders"
    run = start_run(targets, os.path.abspath(out), d.get("options") or {}, label=label)
    return jsonify(id=run["id"])


@app.post("/api/crawl")
def api_crawl():
    d = request.get_json(force=True)
    roots = [r.strip().strip('"') for r in (d.get("roots") or "").split(";") if r.strip()]
    roots = [os.path.abspath(os.path.expanduser(r)) for r in roots]
    bad = [r for r in roots if not os.path.isdir(r)]
    if not roots or bad:
        return jsonify(error="Folder not found: " + ", ".join(bad or ["(empty)"])), 400
    cid = uuid.uuid4().hex[:10]
    st = dict(id=cid, status="running", ndirs=0, current="", nfound=0, results=[], stop=threading.Event())
    CRAWLS[cid] = st
    try:
        depth = int(d.get("max_depth")) if str(d.get("max_depth") or "").strip() else None
    except ValueError:
        depth = None

    def prog(n, cur, nf):
        st["ndirs"], st["current"], st["nfound"] = n, cur, nf

    def worker():
        try:
            res, n = crawl(roots, d.get("filter") or "", depth, bool(d.get("prune", True)), st["stop"], prog)
            st["results"], st["ndirs"] = res, n
            st["status"] = "stopped" if st["stop"].is_set() else "done"
        except Exception as e:
            st["status"], st["error"] = "error", str(e)

    threading.Thread(target=worker, daemon=True).start()
    return jsonify(id=cid)


@app.get("/api/crawl/<cid>")
def api_crawl_status(cid):
    st = CRAWLS.get(cid) or abort(404)
    return jsonify(status=st["status"], ndirs=st["ndirs"], current=st["current"], nfound=st["nfound"],
                   results=st["results"] if st["status"] != "running" else [], error=st.get("error"))


@app.post("/api/crawl/<cid>/stop")
def api_crawl_stop(cid):
    st = CRAWLS.get(cid) or abort(404)
    st["stop"].set()
    return jsonify(ok=True)


@app.post("/api/upload")
def api_upload():
    files = request.files.getlist("files")
    if not files:
        return jsonify(error="no files received"), 400
    rid_dir = os.path.join(UPLOAD_ROOT, uuid.uuid4().hex[:10])
    n = 0
    for f in files:
        rel = os.path.normpath(f.filename.replace("\\", "/")).lstrip("/\\")
        if rel.startswith("..") or os.path.isabs(rel):
            continue
        dest = os.path.join(rid_dir, rel)
        os.makedirs(os.path.dirname(dest), exist_ok=True)
        f.save(dest)
        n += 1
    opts = json.loads(request.form.get("options") or "{}")
    name = request.form.get("name") or "uploaded folder"
    run = start_run([rid_dir], os.path.join(rid_dir, "af_consistency_report"), opts, label=f"{name} (uploaded, {n} files)")
    return jsonify(id=run["id"])


@app.post("/api/load")
def api_load():
    d = request.get_json(force=True)
    p = os.path.abspath(os.path.expanduser((d.get("target") or "").strip().strip('"')))
    for cand in (p, os.path.join(p, "af_consistency_report")):
        if os.path.isfile(os.path.join(cand, "summary.json")):
            rid = uuid.uuid4().hex[:10]
            RUNS[rid] = dict(id=rid, target=p, out=cand, label=p + " (loaded)", status="done",
                             log=["Loaded existing report from " + cand], started=time.time())
            return jsonify(id=rid)
    return jsonify(error="No af_consistency_report/summary.json found there"), 404


@app.get("/api/browse")
def api_browse():
    """Native folder picker (works when the server runs on your own desktop)."""
    result = {}

    def pick():
        try:
            import tkinter as tk
            from tkinter import filedialog
            root = tk.Tk()
            root.withdraw()
            root.attributes("-topmost", True)
            result["path"] = filedialog.askdirectory(title="Select AlphaFold output folder") or ""
            root.destroy()
        except Exception as e:
            result["error"] = str(e)

    t = threading.Thread(target=pick)
    t.start()
    t.join(600)
    if "error" in result:
        return jsonify(error="Native folder picker unavailable here - type or paste the path. (" + result["error"] + ")"), 500
    return jsonify(path=result.get("path", ""))


@app.get("/api/runs")
def api_runs():
    return jsonify([dict(id=r["id"], label=r["label"], status=r["status"], started=r["started"])
                    for r in sorted(RUNS.values(), key=lambda r: -r["started"])])


@app.get("/api/run/<rid>/status")
def api_status(rid):
    run = get_run(rid)
    since = int(request.args.get("since", 0))
    return jsonify(status=run["status"], log=run["log"][since:], n=len(run["log"]))


@app.post("/api/run/<rid>/cancel")
def api_cancel(rid):
    run = get_run(rid)
    p = run.get("proc")
    if p and p.poll() is None:
        p.terminate()
        run["log"].append("-- cancelled by user --")
    return jsonify(ok=True)


@app.get("/api/run/<rid>/result")
def api_result(rid):
    run = get_run(rid)
    out = run["out"]
    try:
        with open(os.path.join(out, "summary.json"), encoding="utf-8") as fh:
            summary = json.load(fh)
    except OSError:
        return jsonify(error="no summary.json"), 404
    models = []
    mp = os.path.join(out, "models.csv")
    if os.path.isfile(mp):
        with open(mp, newline="", encoding="utf-8") as fh:
            models = list(csv.DictReader(fh))
    report = ""
    rp = os.path.join(out, "report.txt")
    if os.path.isfile(rp):
        with open(rp, encoding="utf-8") as fh:
            report = fh.read()
    files = sorted(f for f in os.listdir(out) if os.path.isfile(os.path.join(out, f)))
    return jsonify(summary=summary, models=models, report=report, files=files,
                   out=out, label=run["label"])


@app.get("/run/<rid>/file/<path:name>")
def run_file(rid, name):
    run = get_run(rid)
    return send_from_directory(run["out"], name, as_attachment=request.args.get("dl") == "1")


@app.get("/run/<rid>/zip")
def run_zip(rid):
    run = get_run(rid)
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        for f in os.listdir(run["out"]):
            fp = os.path.join(run["out"], f)
            if os.path.isfile(fp):
                z.write(fp, f)
    buf.seek(0)
    return send_file(buf, mimetype="application/zip", as_attachment=True,
                     download_name="af_consistency_report.zip")


# --------------------------------------------------------------------------- #
PAGE = r"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>AF3 Consistency</title>
<style>
:root{--bg:#f6f7f9;--card:#fff;--ink:#1c2230;--muted:#667085;--line:#e4e7ec;--acc:#3b5bdb;
--ok:#2b8a3e;--okbg:#ebfbee;--warn:#b35c00;--warnbg:#fff4e6;--bad:#c92a2a;--badbg:#fff5f5;--code:#f1f3f5}
@media (prefers-color-scheme:dark){:root{--bg:#12151c;--card:#1a1f29;--ink:#e6e9ef;--muted:#98a2b3;--line:#2b3240;
--acc:#748ffc;--ok:#69db7c;--okbg:#14261a;--warn:#ffa94d;--warnbg:#2a1f12;--bad:#ff8787;--badbg:#2c1616;--code:#11141a}}
*{box-sizing:border-box}body{margin:0;background:var(--bg);color:var(--ink);font:14px/1.45 system-ui,Segoe UI,Roboto,sans-serif}
header{padding:14px 24px;border-bottom:1px solid var(--line);background:var(--card);display:flex;align-items:center;gap:12px}
header h1{font-size:17px;margin:0}header span{color:var(--muted)}
main{max-width:1200px;margin:0 auto;padding:20px 16px 60px}
.card{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:16px 18px;margin-bottom:16px}
h2{font-size:15px;margin:0 0 12px}h3{font-size:14px;margin:0 0 8px}
.row{display:flex;gap:8px;flex-wrap:wrap;align-items:center}
input[type=text],input[type=number]{background:var(--bg);color:var(--ink);border:1px solid var(--line);border-radius:6px;padding:8px 10px;font:inherit}
input[type=text]{flex:1;min-width:240px}input[type=number]{width:100px}
button,.btn{background:var(--acc);color:#fff;border:0;border-radius:6px;padding:8px 14px;font:inherit;cursor:pointer;text-decoration:none;display:inline-block}
button.sec,.btn.sec{background:transparent;color:var(--acc);border:1px solid var(--acc)}
button:disabled{opacity:.5;cursor:default}
details summary{cursor:pointer;color:var(--muted);margin-top:10px}
.opts{display:grid;grid-template-columns:repeat(auto-fill,minmax(250px,1fr));gap:8px 16px;margin-top:10px}
.opts label{display:flex;justify-content:space-between;align-items:center;gap:8px;color:var(--muted)}
pre{background:var(--code);border:1px solid var(--line);border-radius:6px;padding:10px;overflow:auto;font:12px/1.4 ui-monospace,Consolas,monospace;max-height:420px;margin:0}
.badge{display:inline-block;padding:3px 9px;border-radius:999px;font-weight:600;font-size:12px}
.ok{color:var(--ok);background:var(--okbg)}.warn{color:var(--warn);background:var(--warnbg)}.bad{color:var(--bad);background:var(--badbg)}
.neutral{color:var(--muted);background:var(--code)}
.verdict{padding:10px 12px;border-radius:8px;margin:10px 0;font-weight:600}
table{border-collapse:collapse;width:100%;font-size:13px}th,td{padding:5px 8px;border-bottom:1px solid var(--line);text-align:left;white-space:nowrap}
th{color:var(--muted);font-weight:600;cursor:pointer}td.num{text-align:right;font-variant-numeric:tabular-nums}
.tw{overflow-x:auto}
.grid{display:grid;grid-template-columns:repeat(auto-fill,minmax(150px,1fr));gap:8px;margin:8px 0}
.kv{background:var(--bg);border:1px solid var(--line);border-radius:8px;padding:8px 10px}.kv b{display:block;font-size:16px}.kv span{color:var(--muted);font-size:12px}
img.plot{width:100%;border:1px solid var(--line);border-radius:6px;background:#fff;margin-top:8px}
.tabs{display:flex;gap:4px;border-bottom:1px solid var(--line);margin-bottom:14px;flex-wrap:wrap}
.tabs button{background:transparent;color:var(--muted);border-radius:6px 6px 0 0;border-bottom:2px solid transparent}
.tabs button.on{color:var(--ink);border-bottom-color:var(--acc)}
.muted{color:var(--muted)}.hidden{display:none}.err{color:var(--bad);margin-top:8px}
.grp{display:inline-block;min-width:34px;text-align:center;padding:2px 8px;border-radius:999px;font-weight:600;font-size:12px;cursor:pointer;color:#fff}
td.path{font-family:ui-monospace,Consolas,monospace;font-size:12px;color:var(--muted)}
.spin{display:inline-block;width:12px;height:12px;border:2px solid var(--muted);border-top-color:transparent;border-radius:50%;animation:s 1s linear infinite;vertical-align:-2px}
@keyframes s{to{transform:rotate(360deg)}}
ul.files{columns:2;margin:0;padding-left:18px}@media(max-width:640px){ul.files{columns:1}}
</style></head><body>
<header><h1>AlphaFold 3 Consistency</h1><span>Are the runs stable, and do the sequence sets really differ?</span></header>
<main>
<div class="card" id="crawlcard">
  <h2>Find AlphaFold runs on this computer</h2>
  <div class="row">
    <input type="text" id="croot" placeholder="folder(s) to search, separate several with ;">
    <button class="sec" id="cbrowse">Browse…</button>
    <input type="text" id="cfilter" placeholder="name contains (optional)" style="flex:0 1 200px;min-width:140px">
    <input type="number" id="cdepth" placeholder="max depth" title="max folder depth (empty = unlimited)">
    <button id="cgo">Search</button><button class="sec hidden" id="cstop">Stop</button>
  </div>
  <div class="row" style="margin-top:6px"><label class="muted"><input type="checkbox" id="cprune" checked> skip system, hidden and program folders (Windows, AppData, .git, node_modules…)</label></div>
  <div class="muted" id="cstat" style="margin-top:8px"></div>
  <div id="cres" class="hidden" style="margin-top:10px">
    <div class="row" style="margin-bottom:8px">
      <input type="text" id="ctf" placeholder="filter table…" style="flex:0 1 240px;min-width:160px">
      <button class="sec" id="callv">Select visible</button><button class="sec" id="cnone">Clear</button>
      <span class="muted">Click a sequence-group tag to select every run with that sequence.</span>
      <button id="crun" style="margin-left:auto">Analyze selected</button>
    </div>
    <div class="tw" style="max-height:440px;overflow:auto"><table id="ctab"><thead><tr><th></th><th>Seq group</th><th>Job(s)</th><th>Models</th><th>Seeds</th><th>Chains</th><th>Type</th><th>Modified</th><th>Folder</th></tr></thead><tbody></tbody></table></div>
  </div>
</div>

<div class="card" id="setup">
  <h2>…or analyze one folder directly (searched recursively)</h2>
  <div class="row">
    <input type="text" id="target" placeholder="C:\Users\you\Documents\Rebuttal\folds">
    <button class="sec" id="browse">Browse…</button>
    <button id="go">Analyze</button>
    <button class="sec" id="load" title="Open a report that was already generated in this folder">Open previous report</button>
  </div>
  <div class="row" style="margin-top:8px">
    <span class="muted">or upload a folder from this browser:</span>
    <input type="file" id="dirpick" webkitdirectory directory multiple>
  </div>
  <details><summary>Advanced thresholds</summary>
    <div class="opts" id="opts"></div>
    <div class="row" style="margin-top:8px">
      <label class="muted"><input type="checkbox" id="nooffset"> don't renumber residues from job name (e.g. _112_608)</label>
      <label class="muted"><input type="checkbox" id="noplots"> skip plots (faster)</label>
    </div>
    <div class="row" style="margin-top:8px"><span class="muted">Output folder (optional):</span><input type="text" id="outdir" placeholder="default: <folder>\af_consistency_report  (several folders: ~\AF3_consistency_reports\…)"></div>
  </details>
  <div class="err" id="err"></div>
</div>

<div class="card hidden" id="progress">
  <div class="row" style="justify-content:space-between"><h2 id="ptitle" style="margin:0;cursor:pointer" onclick="document.getElementById('log').classList.toggle('hidden')"></h2>
  <button class="sec" id="cancel">Cancel</button></div>
  <pre id="log" style="margin-top:10px"></pre>
</div>

<div id="results" class="hidden">
  <div class="tabs" id="tabs"></div>
  <div id="tab-overview"></div><div id="tab-sets" class="hidden"></div><div id="tab-compare" class="hidden"></div>
  <div id="tab-models" class="hidden"></div><div id="tab-report" class="hidden"></div><div id="tab-files" class="hidden"></div>
</div>
</main>
<script>
const OPTIONS = __OPTIONS__; const HOME = __HOME__;
const $ = s => document.querySelector(s);
const esc = s => String(s ?? "").replace(/[&<>"']/g, c => ({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;","'":"&#39;"}[c]));
const f = (x, d=3) => (x === null || x === undefined || x === "" || Number.isNaN(+x)) ? "–" : (+x).toFixed(d);
let RID = null, since = 0, timer = null;

$("#opts").innerHTML = OPTIONS.map(([flag,label,def,help]) =>
  `<label title="${esc(help)}">${esc(label)}<input type="number" step="any" data-flag="${flag}" value="${def}"></label>`).join("");
try { $("#target").value = localStorage.getItem("af_target") || ""; } catch(e) {}

function options() {
  const o = {};
  document.querySelectorAll("#opts input").forEach(i => o[i.dataset.flag] = i.value);
  if ($("#nooffset").checked) o["--no-offset"] = true;
  if ($("#noplots").checked) o["--no-plots"] = true;
  return o;
}
function err(m) { $("#err").textContent = m || ""; }
async function post(url, body) {
  const r = await fetch(url, {method:"POST", headers:{"Content-Type":"application/json"}, body:JSON.stringify(body)});
  const j = await r.json(); if (!r.ok) throw new Error(j.error || r.statusText); return j;
}

$("#browse").onclick = async () => {
  err(""); $("#browse").disabled = true;
  try { const r = await fetch("/api/browse"); const j = await r.json();
        if (!r.ok) throw new Error(j.error); if (j.path) $("#target").value = j.path; }
  catch(e) { err(e.message); } finally { $("#browse").disabled = false; }
};
$("#go").onclick = async () => {
  err(""); const t = $("#target").value.trim(); if (!t) return err("Enter a folder path.");
  try { localStorage.setItem("af_target", t); } catch(e) {}
  try { const j = await post("/api/run", {target:t, out:$("#outdir").value, options:options()}); track(j.id, t); }
  catch(e) { err(e.message); }
};
$("#load").onclick = async () => {
  err(""); const t = $("#target").value.trim(); if (!t) return err("Enter a folder path.");
  try { const j = await post("/api/load", {target:t}); RID = j.id; showResults(); } catch(e) { err(e.message); }
};
$("#dirpick").onchange = async e => {
  err("");
  const all = [...e.target.files];
  const keep = all.filter(x => { const p = (x.webkitRelativePath || x.name).toLowerCase();
     return (p.endsWith(".cif") || p.endsWith(".json")) && !/(^|\/)(templates|msas)\//.test(p) && !p.includes("af_consistency_report/"); });
  if (!keep.length) return err("No .cif / .json files in that folder.");
  const fd = new FormData();
  keep.forEach(x => fd.append("files", x, x.webkitRelativePath || x.name));
  fd.append("options", JSON.stringify(options()));
  const name = (keep[0].webkitRelativePath || "").split("/")[0];
  fd.append("name", name);
  $("#progress").classList.remove("hidden"); $("#ptitle").innerHTML = `<span class="spin"></span> Uploading ${keep.length} files…`;
  try { const r = await fetch("/api/upload", {method:"POST", body:fd}); const j = await r.json();
        if (!r.ok) throw new Error(j.error); track(j.id, name + " (uploaded)"); }
  catch(e) { err(e.message); }
  e.target.value = "";
};
// ---------------- crawler
let CID = null, ctimer = null, CRES = [], SEL = new Set();
const GCOL = ["#3b5bdb","#e8590c","#2b8a3e","#ae3ec9","#c2255c","#1098ad","#5c940d","#f08c00","#7048e8","#d6336c"];
try { $("#croot").value = localStorage.getItem("af_croot") || HOME; } catch(e) { $("#croot").value = HOME; }
$("#cbrowse").onclick = async () => { err(""); try { const r = await fetch("/api/browse"); const j = await r.json();
  if (!r.ok) throw new Error(j.error); if (j.path) $("#croot").value = j.path; } catch(e) { err(e.message); } };
$("#cgo").onclick = async () => {
  err(""); try { localStorage.setItem("af_croot", $("#croot").value); } catch(e) {}
  try { const j = await post("/api/crawl", {roots:$("#croot").value, filter:$("#cfilter").value, max_depth:$("#cdepth").value, prune:$("#cprune").checked});
    CID = j.id; $("#cgo").disabled = true; $("#cstop").classList.remove("hidden"); clearInterval(ctimer); ctimer = setInterval(cpoll, 500); }
  catch(e) { err(e.message); }
};
$("#cstop").onclick = () => CID && fetch(`/api/crawl/${CID}/stop`, {method:"POST"});
async function cpoll() {
  const r = await fetch(`/api/crawl/${CID}`); const j = await r.json();
  $("#cstat").innerHTML = j.status === "running"
    ? `<span class="spin"></span> ${j.ndirs} folders scanned · ${j.nfound} run folders found · <span class="path">${esc(j.current)}</span>`
    : `${j.status === "stopped" ? "Stopped" : "Done"} — ${j.ndirs} folders scanned, ${j.results.length} AlphaFold run folder(s) found.` + (j.error ? ` <span class="bad badge">${esc(j.error)}</span>` : "");
  if (j.status !== "running") { clearInterval(ctimer); $("#cgo").disabled = false; $("#cstop").classList.add("hidden");
    CRES = j.results; SEL = new Set([...SEL].filter(d => CRES.some(x => x.dir === d))); $("#cres").classList.toggle("hidden", !CRES.length); drawCrawl(); }
}
function visibleRuns() { const q = $("#ctf").value.toLowerCase();
  return CRES.filter(x => !q || (x.jobs.join(" ") + " " + x.dir + " " + x.chains).toLowerCase().includes(q)); }
function drawCrawl() {
  $("#ctab tbody").innerHTML = visibleRuns().map(x => `<tr>
    <td><input type="checkbox" data-d="${esc(x.dir)}" ${SEL.has(x.dir) ? "checked" : ""}></td>
    <td>${x.group ? `<span class="grp" data-g="${x.group}" style="background:${GCOL[(x.group-1)%GCOL.length]}" title="sequence ${esc(x.seq_key)}">G${x.group}</span>` : "–"}</td>
    <td>${esc(x.jobs.join(", "))}</td><td class="num">${x.n_models}</td><td>${esc(x.seeds.join(", ") || "–")}</td>
    <td>${esc(x.chains)}</td><td>${esc(x.kind)}</td><td>${esc(x.mtime)}</td><td class="path">${esc(x.dir)}</td></tr>`).join("");
  $("#ctab tbody").querySelectorAll("input[type=checkbox]").forEach(c => c.onchange = () => { c.checked ? SEL.add(c.dataset.d) : SEL.delete(c.dataset.d); updSel(); });
  $("#ctab tbody").querySelectorAll(".grp").forEach(t => t.onclick = () => { CRES.filter(x => String(x.group) === t.dataset.g).forEach(x => SEL.add(x.dir)); drawCrawl(); });
  updSel();
}
function updSel() { $("#crun").textContent = `Analyze selected (${SEL.size})`; $("#crun").disabled = !SEL.size; }
$("#ctf").oninput = drawCrawl;
$("#callv").onclick = () => { visibleRuns().forEach(x => SEL.add(x.dir)); drawCrawl(); };
$("#cnone").onclick = () => { SEL.clear(); drawCrawl(); };
$("#crun").onclick = async () => {
  err(""); try { const j = await post("/api/run", {targets:[...SEL], out:$("#outdir").value, options:options()}); track(j.id, `${SEL.size} selected folder(s)`); }
  catch(e) { err(e.message); }
};

$("#cancel").onclick = () => RID && fetch(`/api/run/${RID}/cancel`, {method:"POST"});

function track(id, label) {
  RID = id; since = 0; $("#log").textContent = ""; $("#log").classList.remove("hidden"); $("#results").classList.add("hidden");
  $("#progress").classList.remove("hidden"); $("#cancel").classList.remove("hidden");
  $("#ptitle").innerHTML = `<span class="spin"></span> Analyzing ${esc(label)}…`;
  $("#go").disabled = true; clearInterval(timer); timer = setInterval(poll, 700);
}
async function poll() {
  const r = await fetch(`/api/run/${RID}/status?since=${since}`); const j = await r.json();
  if (j.log.length) { const L = $("#log"); L.textContent += j.log.join("\n") + "\n"; L.scrollTop = L.scrollHeight; since = j.n; }
  if (j.status !== "running") {
    clearInterval(timer); $("#go").disabled = false; $("#cancel").classList.add("hidden");
    if (j.status === "done") { $("#ptitle").textContent = "Finished ✓ (log hidden — click to show)"; $("#log").classList.add("hidden"); showResults(); }
    else $("#ptitle").innerHTML = `<span class="bad badge">Failed</span> see log`;
  }
}

function cls(v) {
  v = (v || "").toUpperCase();
  if (v.startsWith("NO MEANINGFUL") || v.startsWith("STABLE -") || v === "HIGH" || v.startsWith("INDISTINGUISHABLE")) return "ok";
  if (v.startsWith("MEANINGFUL") || v.startsWith("UNSTABLE") || v.startsWith("UNRELIABLE") || v === "LOW" || v.includes("DIFFERENT FOLD") || v.includes("CLEARLY")) return "bad";
  if (v.startsWith("SINGLE") || v.startsWith("N/A") || v === "UNKNOWN") return "neutral";
  return "warn";
}
const callCls = c => c === "MEANINGFUL" ? "bad" : c.startsWith("marginal") ? "warn" : c.startsWith("no diff") ? "ok" : "neutral";
const fileUrl = n => `/run/${RID}/file/${encodeURIComponent(n)}`;
const kv = (label, val) => `<div class="kv"><b>${val}</b><span>${esc(label)}</span></div>`;
const ms = s => s && s.n ? `${f(s.mean)} ± ${f(s.sd)}` : "–";

async function showResults() {
  const r = await fetch(`/api/run/${RID}/result`); const D = await r.json();
  if (!r.ok) return err(D.error);
  const S = D.summary, files = D.files;
  $("#results").classList.remove("hidden");
  const tabs = [["overview","Overview"],["sets","Sequence sets"],["compare",`Comparisons (${S.cross.length})`],
                ["models",`Models (${D.models.length})`],["report","Text report"],["files","Downloads"]];
  $("#tabs").innerHTML = tabs.map(([k,l],i) => `<button data-t="${k}" class="${i?"":"on"}">${l}</button>`).join("");
  $("#tabs").querySelectorAll("button").forEach(b => b.onclick = () => {
    $("#tabs").querySelectorAll("button").forEach(x => x.classList.toggle("on", x === b));
    tabs.forEach(([k]) => $("#tab-"+k).classList.toggle("hidden", k !== b.dataset.t)); });
  tabs.forEach(([k],i) => $("#tab-"+k).classList.toggle("hidden", i !== 0));

  // overview
  let h = `<div class="card"><h2>Summary</h2><div class="muted">${esc((S.targets || [S.target]).join(" · "))}</div>
    <div class="grid">${kv("models", S.n_models ?? D.models.length)}${kv("jobs", S.n_jobs ?? "–")}${kv("sequence sets", S.sets.length)}${kv("set comparisons", S.cross.length)}</div>`;
  if ((S.duplicates||[]).length) h += `<div class="verdict warn">Byte-identical model files found (same run counted twice?): ${S.duplicates.map(d => esc(d.join(" = "))).join("; ")}</div>`;
  h += `<h3 style="margin-top:12px">Sequence sets</h3><div class="tw"><table><tr><th>Set</th><th>Name</th><th>Jobs</th><th>Models</th><th>Seeds</th><th>Reproducibility</th><th>Confidence</th><th>Verdict</th></tr>` +
    S.sets.map(s => `<tr><td><b>${s.id}</b></td><td>${esc(s.name)}</td><td class="num">${s.jobs.length}</td><td class="num">${s.n_models}</td><td>${esc(s.seeds.join(", "))}</td>
      <td><span class="badge ${cls(s.reproducibility)}">${esc(s.reproducibility)}</span></td><td><span class="badge ${cls(s.confidence)}">${esc(s.confidence)}</span></td>
      <td style="white-space:normal"><span class="badge ${cls(s.verdict)}">${esc(s.verdict.split(" - ")[0])}</span></td></tr>`).join("") + `</table></div>`;
  if ((S.relations||[]).length) h += `<h3 style="margin-top:14px">Sequence relationships</h3><div class="tw"><table><tr><th>Pair</th><th>Identity</th><th>Aligned</th><th>Substitutions</th><th>Class</th></tr>` +
    S.relations.map(x => `<tr><td>${x.a} vs ${x.b}</td><td class="num">${f(100*x.identity,1)}%</td><td class="num">${x.n_aligned}</td><td class="num">${x.substitutions}</td><td>${esc(x.cls)}</td></tr>`).join("") + `</table></div>`;
  if (S.cross.length) h += `<h3 style="margin-top:14px">Between-set verdicts</h3>` + S.cross.map(c => `<div class="verdict ${cls(c.verdict)}">${c.a} vs ${c.b}: ${esc(c.verdict)}</div>`).join("");
  h += `<p class="muted" style="margin-top:12px">Diffusion samples from one seed share the same trunk, so p-values over them are optimistic — confirm differences with ≥3 seeds per set. pLDDT/pTM are confidence estimates, not accuracy.</p></div>`;
  $("#tab-overview").innerHTML = h;

  // sets
  $("#tab-sets").innerHTML = S.sets.map(s => {
    const png = files.find(n => n.startsWith(`within_${s.id}_`) && n.endsWith(".png"));
    const csvf = files.find(n => n.startsWith(`per_residue_${s.id}_`));
    return `<div class="card"><h2>${s.id} · ${esc(s.name)}</h2>
      <div class="muted">${s.n_models} models · jobs: ${esc(s.jobs.join(", "))} · seeds: ${esc(s.seeds.join(", "))} · ${s.length} residues</div>
      <div class="verdict ${cls(s.verdict)}">${esc(s.verdict)}</div>
      <div class="grid">${kv("ranking_score", ms(s.ranking_score))}${kv("pTM", ms(s.ptm))}${s.iptm ? kv("ipTM", ms(s.iptm)) : ""}
        ${kv("mean pLDDT", s.mean_plddt.n ? f(s.mean_plddt.mean,1)+" ± "+f(s.mean_plddt.sd,2) : "–")}
        ${kv("pairwise TM min / median", f(s.pairwise_tm.min)+" / "+f(s.pairwise_tm.median))}
        ${kv("core RMSD max (Å)", f(s.pairwise_core_rmsd.max,2))}${kv("CA-lDDT min", f(s.pairwise_lddt.min))}
        ${kv("reproducibility", `<span class="badge ${cls(s.reproducibility)}">${esc(s.reproducibility)}</span>`)}
        ${kv("confidence", `<span class="badge ${cls(s.confidence)}">${esc(s.confidence)}</span>`)}</div>
      <div class="muted">Best model: <code>${esc(s.best_model)}</code>${csvf ? ` · <a href="${fileUrl(csvf)}?dl=1">per-residue CSV</a>` : ""}</div>
      ${png ? `<img class="plot" src="${fileUrl(png)}" alt="pLDDT and RMSF for ${s.id}">` : ""}</div>`;
  }).join("");

  // comparisons
  $("#tab-compare").innerHTML = S.cross.length ? S.cross.map(c => {
    const png = files.find(n => n === `cross_${c.a}_vs_${c.b}.png`);
    const st = c.structure || {};
    const rows = Object.entries(c.metrics).map(([k,m]) => { const d = /plddt|pae/.test(k) ? 1 : 3;
      return `<tr><td>${esc(k)}</td><td class="num">${f(m.a.mean,d)}</td><td class="num">${f(m.b.mean,d)}</td><td class="num">${f(m.diff,d)}</td>
      <td class="num">${f(m.noise,d)}</td><td class="num">${m.p === null ? "–" : (m.p < 0.001 ? "<0.001" : f(m.p,3))}</td>
      <td class="num">${f(m.cliffs_delta,2)}</td><td><span class="badge ${callCls(m.call)}">${esc(m.call)}</span></td></tr>`; }).join("");
    const regs = (c.regions||[]).map(r => `<tr><td>${esc(r.kind)}</td><td>${r.a_start}–${r.a_end}</td><td>${r.b_start}–${r.b_end}</td><td>${esc(r.value)}</td>
      <td style="white-space:normal">${esc((r.substitutions||[]).join(", ") || "none within ±3")}</td></tr>`).join("");
    return `<div class="card"><h2>${c.a} vs ${c.b} <span class="muted" style="font-weight:400">· identity ${f(100*c.identity,1)}%</span></h2>
      <div class="verdict ${cls(c.verdict)}">${esc(c.verdict)}</div>
      <h3>Confidence metrics</h3><p class="muted" style="margin:0 0 6px">MEANINGFUL = p &lt; 0.05 and |diff| larger than the full within-set spread (“noise”).</p>
      <div class="tw"><table><tr><th>Metric</th><th>${c.a} mean</th><th>${c.b} mean</th><th>Diff</th><th>Noise</th><th>p</th><th>Cliff's δ</th><th>Call</th></tr>${rows}</table></div>
      <h3 style="margin-top:14px">Structure</h3>
      <div class="tw"><table><tr><th></th><th style="text-align:right">within sets</th><th style="text-align:right">between sets</th></tr>
        <tr><td>TM-score median</td><td class="num">${f(st.within_tm?.median)}</td><td class="num">${f(st.between_tm?.median)}</td></tr>
        <tr><td>core RMSD median (Å)</td><td class="num">${f(st.within_core_rmsd?.median,2)}</td><td class="num">${f(st.between_core_rmsd?.median,2)}</td></tr>
        <tr><td>CA-lDDT median</td><td class="num">${f(st.within_lddt?.median)}</td><td class="num">${f(st.between_lddt?.median)}</td></tr></table></div>
      <div class="verdict ${cls(st.call)}">${esc(st.call || "")}</div>
      <h3 style="margin-top:14px">Residue regions differing beyond noise</h3>
      ${regs ? `<div class="tw"><table><tr><th>Type</th><th>${c.a} residues</th><th>${c.b} residues</th><th>Effect</th><th>Substitutions nearby</th></tr>${regs}</table></div>` : `<p class="muted">None.</p>`}
      <div style="margin-top:8px"><a href="${fileUrl(`cross_${c.a}_vs_${c.b}.csv`)}?dl=1">per-residue comparison CSV</a></div>
      ${png ? `<img class="plot" src="${fileUrl(png)}" alt="per-residue comparison">` : ""}</div>`;
  }).join("") : `<div class="card muted">No pair of sets similar enough to compare (or only one set found).</div>`;

  // models
  const cols = ["set","job","model","seed","ranking_score","ptm","iptm","mean_plddt","fraction_disordered","has_clash","mean_pae","path"];
  $("#tab-models").innerHTML = `<div class="card"><div class="tw"><table id="mt"><thead><tr>${cols.map(c => `<th data-c="${c}">${c}</th>`).join("")}</tr></thead><tbody></tbody></table></div></div>`;
  let sortKey = null, asc = true;
  const drawModels = () => {
    const rows = [...D.models];
    if (sortKey) rows.sort((a,b) => { const x = a[sortKey], y = b[sortKey]; const nx = parseFloat(x), ny = parseFloat(y);
      const v = (!isNaN(nx) && !isNaN(ny)) ? nx - ny : String(x).localeCompare(String(y)); return asc ? v : -v; });
    $("#mt tbody").innerHTML = rows.map(m => `<tr>${cols.map(c => { const v = m[c]; const n = parseFloat(v);
      return `<td class="${!isNaN(n) && c !== "seed" && c !== "model" ? "num" : ""}">${esc(!isNaN(n) && /\./.test(v) && c !== "path" ? n.toFixed(3) : v)}</td>`; }).join("")}</tr>`).join("");
  };
  $("#mt thead").querySelectorAll("th").forEach(th => th.onclick = () => { asc = sortKey === th.dataset.c ? !asc : true; sortKey = th.dataset.c; drawModels(); });
  drawModels();

  $("#tab-report").innerHTML = `<div class="card"><pre style="max-height:none">${esc(D.report)}</pre></div>`;
  $("#tab-files").innerHTML = `<div class="card"><p class="muted">Saved in <code>${esc(D.out)}</code></p>
    <p><a class="btn" href="/run/${RID}/zip">Download all (.zip)</a></p>
    <ul class="files">${files.map(n => `<li><a href="${fileUrl(n)}?dl=1">${esc(n)}</a></li>`).join("")}</ul></div>`;
  $("#results").scrollIntoView({behavior:"smooth"});
}
</script></body></html>
"""

def gui_main(argv):
    ap = argparse.ArgumentParser(prog="af3_tool.py gui", description="Web GUI")
    ap.add_argument("--port", type=int, default=5000)
    ap.add_argument("--no-browser", action="store_true")
    a = ap.parse_args(argv)
    if not HAVE_FLASK:
        sys.exit("The GUI needs Flask:  pip install flask      (command-line use works without it)")
    url = f"http://127.0.0.1:{a.port}"
    print(f"AF3 consistency GUI running at {url}   (Ctrl+C to stop)")
    if not a.no_browser:
        threading.Timer(1.0, lambda: webbrowser.open(url)).start()
    app.run(host="127.0.0.1", port=a.port, debug=False, threaded=True)


def main():
    argv = sys.argv[1:]
    if not argv or argv[0] == "gui" or (argv[0].startswith("--") and argv[0] in ("--port", "--no-browser")):
        return gui_main(argv[1:] if argv and argv[0] == "gui" else argv)
    if argv[0] in ("-h", "--help"):
        print(__doc__.split("Point it at")[0])
        return
    if argv[0] == "crawl":
        return crawl_main(argv[1:])
    if argv[0] == "analyze":
        return analysis_main(argv[1:])
    return analysis_main(argv)


if __name__ == "__main__":
    main()
