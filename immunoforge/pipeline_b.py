"""The B-cell arm: linear B-cell epitopes on the same protein as the T-cell arms.

A sibling of `pipeline.py` (class I) and `pipeline_ii.py` (class II), and it
presents the same interface to `pipeline_dual`: `normalise`, `preview`,
`n_unique`, `stage_plan`, `run`. Inside it is a different shape, because the
arm has no alleles: its finest grain is residue x predictor rather than
peptide x allele, and the per-residue profiles become peptides in
`consensus_b`.

Stage 1 runs the four propensity scales (`bcell_scales.py`), which need
nothing installed. BepiPred-3.0 and the structure sub-arm (ElliPro,
DiscoTope-3.0 via epicmp) attach at the marked seams -- see DESIGN_BCELL.md.
"""
from __future__ import annotations

import json
import os
import time

import pandas as pd

import bcell_scales as scales
import consensus_b
import netmhcpan_app as nm
from common import config, runs, timing

MHC_CLASS = consensus_b.MHC_CLASS
MODEL_KEYS = tuple(s.key.lower() for s in scales.SCALES)

#: Appended as the structure sub-arm lands; kept separate so `preview` can say
#: which sub-arms will actually run and agreement is never pooled across them.
STRUCTURE_MODEL_KEYS: tuple = ()


def normalise(params):
    p = dict(params or {})
    models = {k: True for k in MODEL_KEYS}
    given = {k.lower(): bool(v) for k, v in (p.get("models") or {}).items()}
    if given:
        models.update({k: given.get(k, False) for k in MODEL_KEYS})
    if not any(models.values()):
        raise ValueError("Select at least one B-cell predictor.")
    mode = p.get("mode", "scan")
    nm.check_input_text(p.get("text", ""), mode)
    if mode == "fragments":
        # "many peptides, cut each" is a T-cell idea: it exists so one 20-mer becomes its
        # 9/10/11-mers for an allele to present. A linear B-cell epitope is not cut to a
        # fixed length, so the arm reads such an input as a list of short proteins instead.
        mode = "peptides"
    return {"text": p.get("text", ""), "mode": mode, "models": models,
            "preset": p.get("preset") or "balanced", "rules": p.get("rules") or {},
            "structure": p.get("structure") or None,
            "scales": [s.key for s in scales.SCALES if models[s.key.lower()]]}


def _seqs(p):
    """{protein: sequence} for whichever input mode was used."""
    if p["mode"] == "scan":
        return dict(nm.read_sequences(p["text"]))
    return dict(nm.read_peptides(p["text"]))


def n_unique(p):
    """Residues scored -- the arm's unit of work, as peptides are the T arms'."""
    return int(sum(len(s or "") for s in _seqs(p).values()))


def preview(params):
    p = normalise(params)
    seqs = _seqs(p)
    n_res = sum(len(s or "") for s in seqs.values())
    warns = []
    if not seqs:
        warns.append("No sequence to scan for B-cell epitopes.")
    if scales.EMINI_TABLE_UNVERIFIED and "EMINI" in p["scales"]:
        warns.append(scales.EMINI_TABLE_NOTE)
    if p.get("structure"):
        warns.append("A structure was supplied, but the structure sub-arm (ElliPro, DiscoTope-3.0) "
                     "is not in this build; the run uses the sequence scales only.")
    short = [k for k, s in seqs.items() if len(s or "") < 8]
    if short:
        warns.append(f"{len(short)} input sequence(s) are shorter than 8 aa and cannot hold a "
                     f"reportable linear epitope: {', '.join(list(short)[:4])}"
                     f"{'...' if len(short) > 4 else ''}.")
    # the arm costs no peptide x allele predictions; these keys exist so pipeline_dual
    # can total the work of every arm without special-casing this one
    return {"n_proteins": len(seqs), "n_residues": n_res, "n_peptides": 0, "n_alleles": 0,
            "n_pairs_netmhcpan": 0, "n_pairs_fast": 0, "n_pairs_bigmhc": 0,
            "n_scales": len(p["scales"]), "warnings": warns, "chained": False, "too_big": False}


def stage_plan(p, n_res=None):
    n = n_res if n_res is not None else n_unique(p)
    return [{"name": "bcell_scales", "label": f"B-cell propensity scales ({len(p['scales'])})",
             "work": int(n), "weight": timing.expected_seconds("bcell_scales", n)},
            {"name": "bcell_merge", "label": "B-cell consensus and candidates",
             "work": int(n), "weight": timing.expected_seconds("bcell_merge", n)}]


def run(params, job):
    t0 = time.time()
    p = normalise(params)
    seqs = _seqs(p)
    if not seqs:
        raise ValueError("No valid sequence in the input for the B-cell arm.")
    n_res = sum(len(s or "") for s in seqs.values())
    rules = consensus_b.resolve_rules(p["preset"], p["rules"])
    warns = list(preview(params)["warnings"])

    for st in stage_plan(p, n_res):
        job.stage(st["name"], st["label"], st["weight"], work=st["work"])

    job.update("bcell_scales", msg=f"{len(p['scales'])} scales over {n_res:,} residues", state="running")
    job.log(f"{len(seqs)} protein(s), {n_res:,} residues, scales: {', '.join(p['scales'])}")
    res = consensus_b.analyse(seqs, rules, p["scales"])
    job.finish_stage("bcell_scales", f"{n_res:,} residues scored")

    job.update("bcell_merge", msg="agreement, candidates, clustering", state="running")
    pep, cands, residues = res["peptides"], res["candidates"], res["residues"]
    warns += res["notes"]

    jobdir = config.run_dir(job.id)
    os.makedirs(jobdir, exist_ok=True)
    out = {}
    # "master" for this arm is the residue table: the finest grain there is,
    # the analogue of the T arms' peptide x allele master.
    # job is a JobView, so job.id already carries this arm's prefix ("<run>_c3"): adding
    # another would give "<run>_c3_c3_peptides.csv". The T arms rely on the same thing.
    for name, df in (("master", residues), ("peptides", pep), ("candidates", cands)):
        path = os.path.join(jobdir, f"{job.id}_{name}.csv")
        df.round(6).to_csv(path, index=False) if not df.empty else df.to_csv(path, index=False)
        out[f"{name}_csv"] = path
    # no wet-lab panel on this arm yet (DESIGN_BCELL.md section 8.4); the file is
    # still written so every consumer that zips a panel.csv finds one
    panel_path = os.path.join(jobdir, f"{job.id}_panel.csv")
    pd.DataFrame().to_csv(panel_path, index=False)
    out["panel_csv"] = panel_path
    # The generic endpoints and the results page ask every arm for "pairs" (finest grain)
    # and "summary" (one row per peptide). This arm's analogues are the residue table and
    # the peptide table, so they are pointed at the same files rather than written twice:
    # a reader asking any arm for either name gets the right thing.
    out["pairs_csv"] = out["master_csv"]
    out["summary_csv"] = out["peptides_csv"]

    info = {"mode": p["mode"], "lengths": None, "alleles": [], "models": p["scales"],
            "proteins": list(seqs), "residues": n_res, "input_chars": len(p["text"]),
            "structure": bool(p.get("structure")), "sub_arms": ["sequence"]}
    details = {"job": job.id, "mhc_class": MHC_CLASS, "arm": consensus_b.ARM,
               "preset": p["preset"], "finished": time.strftime("%Y-%m-%d %H:%M:%S"),
               "input": info, "rules": rules, "tools": res["tools"], "funnel": res["funnel"],
               "population": None, "coverage_metric": res["coverage_metric"],
               "warnings": list(dict.fromkeys(warns))}
    dpath = os.path.join(jobdir, f"{job.id}_run_details.json")
    with open(dpath, "w") as f:
        json.dump(details, f, indent=2, default=str)
    out["details_json"] = dpath

    out["consensus"] = {"rules": rules, "funnel": res["funnel"], "panel": [], "curve": [],
                        "suggestions": _suggestions(res, rules), "tools": res["tools"],
                        "coverage_metric": res["coverage_metric"], "population": None,
                        "headline": {"candidates": int(len(cands)), "regions": int(len(cands)),
                                     "panel": 0, "panel_coverage": 0.0}}
    job.finish_stage("bcell_merge", f"{len(pep)} peptide(s), {len(cands)} candidate(s)")

    job.result = {**out, "summary": {
        "peptides": int(len(pep)), "pairs": int(len(residues)),
        "pairs_passed": int(residues["B_Flagged"].sum()) if "B_Flagged" in residues else 0,
        "peptides_passed": int(len(pep)), "residues": n_res,
        "seconds": round(time.time() - t0, 1), "warnings": list(dict.fromkeys(warns)),
        "failed_models": [], "chained": False}}
    job.log(f"B-cell arm done in {time.time() - t0:.1f}s: {len(pep)} peptide(s), {len(cands)} candidate(s)")


def _suggestions(res, rules):
    """Plain-words advice, in the shape report.py already renders for the T arms."""
    advice = []
    pep, residues = res["peptides"], res["residues"]
    if residues is not None and len(residues):
        frac = float(residues["B_Flagged"].mean()) if "B_Flagged" in residues else 0.0
        if frac > 0.5:
            advice.append(
                f"{frac:.0%} of residues are above threshold. The four propensity scales all track "
                f"surface exposure, so they agree far more often than four independent predictors "
                f"would; treat 'majority of 4' as weaker evidence than the same phrase on the T-cell "
                f"arms, and prefer the Strict preset or BepiPred-3.0 for a sharper call.")
        if frac < 0.02:
            advice.append("Almost nothing is above threshold: the antigen may be largely buried or "
                          "strongly hydrophobic. Try the Lenient preset.")
    if not len(pep):
        advice.append("No B-cell candidate survived. Lower the agreement requirement, or widen the "
                      "length range, before concluding the antigen has no linear epitope.")
    elif len(pep) and float(pep["Priority_Score"].max()) < 40:
        advice.append("Every candidate scores low. These scales rank within one run, so a uniformly "
                      "low set usually means a flat profile rather than genuinely poor epitopes.")
    advice.append("These are *linear* epitopes. Most neutralising antibodies bind conformational "
                  "epitopes, which no sequence-only method can see: a structure and the ElliPro / "
                  "DiscoTope sub-arm are the only way to reach those.")
    # no "alleles" key at all: the arm is not allele-restricted, and the report reads this
    # with .get("alleles", {}), so an absent key is the right shape and None is not
    return {"advice": advice}
