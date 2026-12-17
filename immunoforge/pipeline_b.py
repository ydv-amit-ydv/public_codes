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
import bcell_bepipred as bepipred
import bcell_struct_predictors as bstruct_pred
import bcell_structure as bstruct
import comparative
import consensus_b
import netmhcpan_app as nm
from common import config, runs, timing

MHC_CLASS = consensus_b.MHC_CLASS
MODEL_KEYS = tuple(s.key.lower() for s in scales.SCALES)

#: Structure-route predictors. Kept separate from MODEL_KEYS so `preview` can
#: say which sub-arms will actually run, and so agreement is never pooled
#: across them (DESIGN_BCELL.md section 5).
STRUCTURE_MODEL_KEYS = ("ellipro", "discotope")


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
    whole = bool(p.get("whole"))
    if whole and mode != "peptides":
        raise ValueError("Scoring peptides whole needs the peptide input mode: there is nothing "
                         "to score end to end when the input is a protein to scan.")
    # BepiPred is opt-in per run but defaults to on: a user who installed it
    # wants it, and a user who has not installed it is unaffected either way --
    # the stage reports it is absent and the scales carry the sub-arm.
    want_bp = p.get("bepipred")
    want_bp = True if want_bp is None else bool(want_bp)
    return {"text": p.get("text", ""), "mode": mode, "models": models, "whole": whole,
            "bepipred": want_bp, "panel": str(p.get("panel") or ""),
            "preset": p.get("preset") or "balanced", "rules": p.get("rules") or {},
            "structure": None if whole else _normalise_structure(p.get("structure")),
            "scales": [s.key for s in scales.SCALES if models[s.key.lower()]]}


def _cfg_path(model, key):
    """A path from Settings for one of the external tools, or "" if unset."""
    try:
        return (config.model(model) or {}).get(key) or ""
    except Exception:
        return ""


def _normalise_structure(st):
    """Normalise the structure sub-arm's parameters, or None if it is off.

    Off is the default and stays the default. The sequence sub-arm needs
    nothing but the pasted protein; the structure sub-arm needs coordinates,
    two external tools and, on the fetch route, two network services. A run
    that did not ask for it must not acquire it.
    """
    if not st:
        return None
    st = dict(st)
    if not st.get("enabled", True):
        return None
    given = {k.lower(): bool(v) for k, v in (st.get("models") or {}).items()}
    models = {k: given.get(k, True) for k in STRUCTURE_MODEL_KEYS} if given else \
             {k: True for k in STRUCTURE_MODEL_KEYS}
    if not any(models.values()):
        return None

    def one(spec, where):
        spec = dict(spec or {})
        acc = (spec.get("accession") or "").strip().upper()
        if acc and not bstruct.looks_like_accession(acc):
            raise ValueError(f"{acc!r} is not a UniProt accession ({where}).")
        return {"upload": spec.get("upload") or "", "accession": acc}

    # The form carries one accession or upload for the whole box, because
    # scanning several antigens against one structure is not a thing anyone
    # means to do. A caller that does have per-protein structures sends
    # "proteins" instead, and may send both -- a named protein wins.
    default = one(st, "the structure box")
    per = {name: one(spec, repr(name))
           for name, spec in (st.get("proteins") or {}).items()}

    return {
        "models": models,
        "proteins": per,
        "default": default,
        # Looking a sequence up in UniProt and downloading a model are network
        # calls, so they are opt-out and named as what they are.
        "fetch": bool(st.get("fetch", True)),
        # Settings supplies the paths unless the request overrides them, so an
        # installation configures these once rather than on every run. Both
        # tools are optional, so an unknown model giving {"enabled": False}
        # here is the ordinary case and not an error.
        "ellipro_jar": st.get("ellipro_jar") or _cfg_path("ellipro", "command")
                       or _cfg_path("ellipro", "home") or None,
        "discotope_dir": st.get("discotope_dir") or _cfg_path("discotope", "home") or None,
        "discotope_python": st.get("discotope_python") or _cfg_path("discotope", "python") or None,
        "min_score": float(st.get("min_score", 0.5)),
        "max_dist": int(st.get("max_dist", 6)),
        "threshold": float(st.get("threshold", 0.90)),
    }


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
    if p.get("bepipred") and not bepipred.locate_bepipred(_cfg_path("bepipred", "dir")).available:
        warns.append(
            "BepiPred-3.0 was asked for but is not installed, so the sequence "
            "sub-arm runs on the four propensity scales alone. See INSTALL.md 9a.")
    st = p.get("structure")
    if st:
        tools = [k for k in STRUCTURE_MODEL_KEYS if st["models"].get(k)]
        dflt = st.get("default") or {}
        has_default = bool(dflt.get("upload") or dflt.get("accession"))
        named = {n for n, spec in st["proteins"].items()
                 if spec.get("upload") or spec.get("accession")}
        unnamed = [] if has_default else [n for n in seqs if n not in named]
        if has_default and len(seqs) > 1:
            warns.append(
                f"One structure was given for {len(seqs)} proteins, so the same "
                "coordinates are used for each. Any protein the structure does "
                "not match is refused by the alignment rather than scored."
            )
        if unnamed and not st["fetch"]:
            warns.append(
                f"{len(unnamed)} protein(s) have no structure and lookup is off, so "
                f"they are scored from sequence alone: {', '.join(unnamed[:4])}"
                + (" ..." if len(unnamed) > 4 else "")
            )
        elif unnamed:
            warns.append(
                f"{len(unnamed)} protein(s) will be looked up by sequence checksum in "
                f"UniProt and fetched from the AlphaFold DB: {', '.join(unnamed[:4])}"
                + (" ..." if len(unnamed) > 4 else "")
            )
        warns.append(
            f"Structure sub-arm requested ({', '.join(tools)}). A predicted model's "
            "low-confidence regions protrude by construction, so votes are withheld "
            "where pLDDT is below 50 unless the gate is turned off."
            if any(k == "ellipro" for k in tools) else
            f"Structure sub-arm requested ({', '.join(tools)})."
        )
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
    plan = [{"name": "bcell_scales", "label": f"B-cell propensity scales ({len(p['scales'])})",
             "work": int(n), "weight": timing.expected_seconds("bcell_scales", n)}]
    if p.get("bepipred") and bepipred.locate_bepipred(_cfg_path("bepipred", "dir")).available:
        plan.append({"name": "bcell_bepipred", "label": "BepiPred-3.0 (ESM-2 embeddings)",
                     "work": int(n), "weight": timing.expected_seconds("bcell_bepipred", n)})
    st = p.get("structure")
    if st:
        tools = [k for k in STRUCTURE_MODEL_KEYS if st["models"].get(k)]
        n_prot = max(1, len(_seqs(p)))
        plan.append({
            "name": "bcell_structure",
            "label": f"Structures and {len(tools)} structure predictor(s)",
            "work": n_prot,
            "weight": timing.expected_seconds("bcell_structure", n_prot),
        })
    plan.append({"name": "bcell_merge", "label": "B-cell consensus and candidates",
                 "work": int(n), "weight": timing.expected_seconds("bcell_merge", n)})
    return plan


def _bepipred_stage(p, seqs, job=None):
    """Run BepiPred-3.0 over the run's sequences. -> (frames, info, warnings).

    Never fatal. If the tool is missing, broken or slow, the sequence sub-arm
    falls back to the four scales and the run says which voter it lost.
    """
    warns = []
    exe = _cfg_path("bepipred", "python") or None
    st = bepipred.bepipred_status(_cfg_path("bepipred", "dir") or None, exe)
    if not st.available:
        return {}, {"available": False, "detail": st.detail}, [st.detail]

    workdir = os.path.join(config.run_dir(job.id if job else "bp3"), "bepipred")
    try:
        prof, notes = bepipred.run_bepipred(
            seqs, workdir, path=st.path, python_exe=exe,
            esm_dir=_cfg_path("bepipred", "esm_dir") or None)
    except ValueError as e:
        # A profile that does not line up with its sequence: refuse it rather
        # than map scores onto the wrong residues.
        return {}, {"available": True, "detail": str(e)}, [str(e)]
    warns += notes
    frames = bepipred.residue_frames(prof)
    return frames, {"available": True, "path": st.path,
                    "proteins": sorted(frames), "threshold": bepipred.DEFAULT_THRESHOLD}, warns


def _structure_stage(p, seqs, job=None):
    """Acquire coordinates and run the structure predictors, per protein.

    Returns ``(frames, info, warnings)``. Nothing here is fatal: a protein with
    no usable structure simply contributes no structure columns, and the arm
    falls back to what it could always do. The cost of a hard failure would be
    a whole run lost to one antigen that happens not to be in UniProt.
    """
    st = p["structure"]
    frames, warns = {}, []
    want = [k for k in STRUCTURE_MODEL_KEYS if st["models"].get(k)]

    avail = bstruct_pred.availability(st["ellipro_jar"], st["discotope_dir"])
    if "discotope" in want and not avail["discotope"]:
        # discotope_python can make an unavailable checkout available, so ask
        # again with it before reporting the tool as missing.
        avail["discotope"] = bstruct_pred.discotope_status(
            st["discotope_dir"], st["discotope_python"])
    usable = [k for k in want if avail[k].available]
    for k in want:
        if not avail[k].available:
            warns.append(f"{avail[k].name}: {avail[k].reason}")
    if not usable:
        warns.append(
            "No structure predictor could be run, so the B-cell arm used the "
            "sequence sub-arm alone. The sequence scales do not need "
            "coordinates, so the run is complete, not partial."
        )
        return frames, {"requested": want, "ran": [], "proteins": {}}, warns

    cache = os.path.join(config.run_dir(job.id) if job else ".", "structures")
    os.makedirs(cache, exist_ok=True)
    info = {"requested": want, "ran": usable, "proteins": {}}

    for prot, seq in seqs.items():
        spec = st["proteins"].get(prot) or st.get("default") or {}
        acq = bstruct.resolve_structure(
            prot, seq, cache_dir=cache,
            upload_path=spec.get("upload", ""),
            accession=spec.get("accession", ""),
            allow_fetch=st["fetch"],
        )
        rec = {"route": acq.route, "accession": acq.accession,
               "model_version": acq.model_version, "chain": acq.chain_id,
               "global_plddt": acq.global_plddt, "ran": [], "error": acq.error}
        warns.extend(acq.warnings)
        if not acq.ok:
            if acq.error:
                warns.append(f"{prot}: {acq.error}")
            info["proteins"][prot] = rec
            continue
        rec["identity"] = acq.alignment.identity
        rec["seq_coverage"] = acq.alignment.seq_coverage

        ep = dt = None
        outdir = os.path.join(cache, f"{prot}")
        if "ellipro" in usable:
            ep = bstruct_pred.run_ellipro(
                acq.path, os.path.join(outdir, "ellipro"),
                jar=st["ellipro_jar"], min_score=st["min_score"],
                max_dist=st["max_dist"], chains=[acq.chain_id],
            )
            if ep.ok:
                rec["ran"].append("ellipro")
            else:
                warns.append(f"{prot}: ElliPro did not run -- {ep.reason}")
        if "discotope" in usable:
            dt = bstruct_pred.run_discotope(
                acq.path, os.path.join(outdir, "discotope"),
                is_predicted=acq.structure.is_predicted,
                discotope_dir=st["discotope_dir"],
                python_exe=st["discotope_python"],
                threshold=st["threshold"],
            )
            if dt.ok:
                rec["ran"].append("discotope")
                rec["discotope_score_col"] = dt.score_col
                if dt.score_col != bstruct_pred.DT_CAL_COL:
                    warns.append(
                        f"{prot}: DiscoTope wrote no calibrated score, so its raw "
                        "score was used. The raw score is not comparable between "
                        "proteins of different size, so the threshold is only "
                        "meaningful within this run."
                    )
            else:
                warns.append(f"{prot}: DiscoTope did not run -- {dt.reason}")

        if not rec["ran"]:
            info["proteins"][prot] = rec
            continue

        frame = bstruct_pred.structure_residue_frame(acq, ellipro=ep, discotope=dt)
        disc = bstruct_pred.discontinuous_support(acq, ep) if ep is not None else None
        if disc is not None and not disc.empty:
            frame = frame.merge(disc, on="Position", how="left")
        frames[prot] = frame
        info["proteins"][prot] = rec
        if job:
            job.log(f"{prot}: {acq.route} route, chain {acq.chain_id}, "
                    f"{', '.join(rec['ran'])} over {len(frame)} residue(s)")

    return frames, info, warns


def _apply_panel(p, pep, rules):
    """Mark this arm's candidates against a wet-lab panel, and let the flags move the ranking.

    The T arms do more than this: they score the panel's peptides in the same run, so the
    Comparison tab can read a query against them. This arm does not, deliberately. A scale
    reads a residue through a window of its neighbours, so a free 15-mer and the same 15
    residues sitting inside a 300-residue protein are not scored alike -- the free peptide
    has two partial windows at its ends and no flanks at all. Scoring the panel here would
    put two different measurements in one column and call them comparable.

    So the panel does the one thing it can do honestly in a scan: say which candidates are
    already known. To get numbers out of a panel, use the Comparison tab, which scores the
    panel and the queries together as free peptides -- the same context for both.
    """
    panel, pwarns = comparative.parse_panel(p["panel"], default_class=MHC_CLASS)
    warns = [f"wet-lab panel: {w}" for w in pwarns]
    pan = panel[panel["Class"] == MHC_CLASS] if len(panel) else panel
    other = len(panel) - len(pan)
    if not len(pan):
        warns.append(f"wet-lab panel: no row is a B-cell entry, so nothing was matched against this "
                     f"arm. Write 'B' in the first cell of the rows that are antibody epitopes"
                     + (f" ({other} row(s) here are class I or II)." if other else "."))
        return pep, pep[pep["Is_Representative"].astype(bool) & pep["Candidate"].astype(bool)
                        ].reset_index(drop=True), warns, 0, 0
    pep = comparative.annotate(pep, pan, MHC_CLASS)
    pep, note = comparative.score_flags(pep, rules)
    if note:
        warns.append("wet-lab panel: " + note)
    n_val, n_ov = int(pep["Validated"].sum()), int(pep["Overlaps_Validated"].sum())
    warns.append(
        f"wet-lab panel: {len(pan)} tested B-cell peptide(s) read against this arm's candidates; "
        f"{n_val} are a validated epitope and {n_ov} share a {comparative.CORE[MHC_CLASS]}-residue "
        f"stretch with one. The panel was NOT scored alongside and took no part in the ranking: a "
        f"free peptide and the same residues inside a folded protein are not scored alike. Use the "
        f"Comparison tab for numbers from a panel."
        + (f" {other} row(s) in the panel are class I or II and were left to the T arms." if other else ""))
    cands = pep[pep["Is_Representative"].astype(bool) & pep["Candidate"].astype(bool)].reset_index(drop=True)
    return pep, cands, warns, n_val, n_ov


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

    if p["whole"]:
        job.log(f"scoring {len(seqs)} peptide(s) end to end: each is used exactly as given, "
                f"never cut to a region")
    job.update("bcell_scales", msg=f"{len(p['scales'])} scales over {n_res:,} residues", state="running")
    job.log(f"{len(seqs)} protein(s), {n_res:,} residues, scales: {', '.join(p['scales'])}")
    job.finish_stage("bcell_scales", f"{n_res:,} residues scored")

    seq_frames, bp_info = {}, None
    if p["bepipred"] and any(st["name"] == "bcell_bepipred" for st in stage_plan(p, n_res)):
        job.update("bcell_bepipred", msg=f"ESM-2 over {len(seqs)} protein(s)", state="running")
        seq_frames, bp_info, bw = _bepipred_stage(p, seqs, job)
        warns += bw
        job.finish_stage(
            "bcell_bepipred",
            f"{len(seq_frames)} of {len(seqs)} protein(s) scored"
            if seq_frames else "not scored; propensity scales only")

    struct_frames, struct_info = {}, None
    if p["structure"]:
        tools = [k for k in STRUCTURE_MODEL_KEYS if p["structure"]["models"].get(k)]
        job.update("bcell_structure",
                   msg=f"coordinates and {len(tools)} predictor(s)", state="running")
        struct_frames, struct_info, sw = _structure_stage(p, seqs, job)
        warns += sw
        job.finish_stage(
            "bcell_structure",
            f"{len(struct_frames)} of {len(seqs)} protein(s) scored from structure"
            if struct_frames else "no structure scored; sequence sub-arm only")

    res = consensus_b.analyse(seqs, rules, p["scales"], struct=struct_frames or None,
                              whole=p["whole"], seq_ext=seq_frames or None)

    job.update("bcell_merge", msg="agreement, candidates, clustering", state="running")
    pep, cands, residues = res["peptides"], res["candidates"], res["residues"]
    warns += res["notes"]

    n_val = n_ov = 0
    if p["panel"].strip() and not pep.empty:
        pep, cands, pw, n_val, n_ov = _apply_panel(p, pep, rules)
        warns += pw
        res["peptides"], res["candidates"] = pep, cands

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

    info = {"mode": p["mode"], "whole": p["whole"], "lengths": None, "alleles": [], "models": p["scales"],
            "proteins": list(seqs), "residues": n_res, "input_chars": len(p["text"]),
            "structure": struct_info, "bepipred": bp_info,
            "sub_arms": res.get("sub_arms", ["sequence"])}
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
                        "sub_arms": res.get("sub_arms", ["sequence"]), "structure": struct_info,
                        "suggestions": _suggestions(res, rules), "tools": res["tools"],
                        "coverage_metric": res["coverage_metric"], "population": None,
                        "headline": {"candidates": int(len(cands)), "regions": int(len(cands)),
                                     "panel": 0, "panel_coverage": 0.0},
                        "validated": {"n": n_val, "overlaps": n_ov}}
    job.finish_stage("bcell_merge", f"{len(pep)} peptide(s), {len(cands)} candidate(s)")

    job.result = {**out, "summary": {
        "peptides": int(len(pep)), "pairs": int(len(residues)),
        "pairs_passed": int(residues["B_Flagged"].sum()) if "B_Flagged" in residues else 0,
        "peptides_passed": int(len(pep)), "residues": n_res,
        "concordant": int(residues["B_Concordant"].sum()) if "B_Concordant" in residues else 0,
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
