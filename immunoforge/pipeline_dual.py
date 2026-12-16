"""One form, every arm: class I (CTL), class II (HTL) and B-cell on the same protein(s), then the regions where they meet.

Each arm runs its own pipeline in the same job; the protein is read once and the windows of every size are cut once per
class and de-duplicated before any model sees them. The B-cell arm has no alleles and no windows -- it scores residues
(see `pipeline_b`) -- but presents the same interface, so everything below is written over `MODULE` rather than over
"class I and class II". Afterwards the candidate peptides of every arm are grouped into labelled regions (CTL+HTL+B,
CTL+HTL, CTL only, B only, ...), and a single HTML page, per-model CSVs and a zip of everything are written.
"""
import json
import os
import time
import zipfile

import pandas as pd

import consensus
import report
from common import checkpoints, runs, timing
import html_report
import pipeline
import pipeline_b
import pipeline_ii
import regions as regions_mod
from common import config, population
from common.jobview import JobView
import netmhcpan_app as nm

MODULE = {1: pipeline, 2: pipeline_ii, 3: pipeline_b}
ARMS = tuple(sorted(MODULE))
SHARED = ("text", "mode", "preset", "rules", "title")

#: Per arm: the label on the progress bar, the name in log lines and warnings, and the
#: folder it gets inside the output zip. One table instead of `"I" if c == 1 else "II"`
#: in eight places, which is what made a third arm awkward to add.
ARM_LABEL = {1: "MHC I (CTL)", 2: "MHC II (HTL)", 3: "B-cell (linear)"}
ARM_NAME = {1: "MHC class I", 2: "MHC class II", 3: "the B-cell arm"}
ARM_DIR = {1: "classI", 2: "classII", 3: "bcell"}
T_ARMS = (1, 2)                     # the arms that are allele-based, and so have pair tables and rerank


def split(params):
    """-> {1: params for class I or None, 2: ..., 3: the B-cell arm}. Accepts {"c1": {...}, "c2": {...}, "c3": {...},
    shared fields} (flat single-class params are still understood by the old endpoints)."""
    out = {}
    for c in ARMS:
        sub = params.get(f"c{c}")
        if not sub or sub.get("enabled") is False:
            out[c] = None
            continue
        p = {k: v for k, v in sub.items() if k != "enabled"}
        for k in SHARED:
            if k in params:
                p.setdefault(k, params[k])
        p["mhc_class"] = c
        out[c] = p
    return out


def normalise(params):
    parts = split(params)
    if not any(parts.values()):
        raise ValueError("Switch on at least one arm: MHC class I, MHC class II or B-cell.")
    return {c: (MODULE[c].normalise(p) if p else None) for c, p in parts.items()}, parts


def preview(params):
    norm, parts = normalise(params)
    out = {}
    for c, p in parts.items():
        if p:
            out[f"c{c}"] = MODULE[c].preview(p)
    tot = sum(v["n_pairs_netmhcpan"] + v["n_pairs_fast"] + v["n_pairs_bigmhc"] for v in out.values())
    warnings = list(dict.fromkeys(w for v in out.values() for w in v.get("warnings", [])))
    return {"classes": out, "warnings": warnings, "n_predictions": tot,
            "too_big": any(v.get("too_big") for v in out.values())}


def _seqs(text, mode):
    if mode == "scan":
        return dict(nm.read_sequences(text))
    if mode == "fragments":
        return dict(nm.read_peptides(text))      # each input peptide is its own short "protein"
    return {}


def run(params, job):
    t0 = time.time()
    norm, parts = normalise(params)
    classes = [c for c in ARMS if norm[c]]
    views = {c: JobView(job, f"c{c}", ARM_LABEL[c]) for c in classes}
    seqs = _seqs(parts[classes[0]].get("text", ""), parts[classes[0]].get("mode", "scan"))

    # every stage of both classes is on the bar from the start, weighted by the seconds it should take, so the bar and the time left are honest
    plans = {}
    for c in classes:
        plans[c] = MODULE[c].stage_plan(norm[c], MODULE[c].n_unique(norm[c]))
        for st in plans[c]:
            views[c].stage(st["name"], st["label"], st["weight"], work=st["work"])
    job.stage("regions", "Regions and report", weight=timing.expected_seconds("regions", 0))
    popfile = getattr(population.load(config.load().get("population"), config.search_root())[0], "path", None)

    for c in classes:
        fp = checkpoints.fingerprint({**norm[c], "preset": norm[c].get("preset"), "rules": norm[c].get("rules")}, c, runs.ENGINE_VERSION, popfile)
        hit = checkpoints.load(fp, job.id) if params.get("reuse", True) else None
        name = ARM_NAME[c]
        if hit:
            views[c].result, src, age = hit
            job.log(f"{name}: reused the finished result of run {src} ({age / 60:.0f} min ago): same protein, alleles, models and strategy")
            for st in plans[c]:
                views[c].finish_stage(st["name"], f"reused from run {src}")
            continue
        job.log(f"--- {name} ---")
        MODULE[c].run(parts[c], views[c])
        bad = views[c].result["summary"].get("failed_models")
        if bad:
            job.log(f"{name} finished without {', '.join(bad)} (failed): not saved for reuse, so a rerun tries those models again")
        else:
            checkpoints.save(fp, job.id, c, views[c].result)       # kept now, so a later failure or Cancel does not lose this class
            job.log(f"{name} finished and saved; it will be reused if you run this again")
    _finalize(job, params, classes, {c: views[c].result for c in classes}, seqs, t0, parts[classes[0]].get("preset", "balanced"))


def _arm_info(c, inp):
    """One clause describing what an arm ran with, for the report's header line."""
    if c not in T_ARMS:
        return (f"B-cell (linear): {inp.get('residues', 0):,} residues over "
                f"{len(inp.get('proteins') or [])} protein(s), scales {', '.join(inp.get('models') or [])}")
    return (f"class {'I' if c == 1 else 'II'}: {len(inp['alleles'])} alleles, fragment sizes "
            f"{', '.join(map(str, inp.get('lengths') or [])) or 'as given'}, models "
            f"{', '.join(inp['models'])}")


def _finalize(job, params, classes, class_results, seqs, t0, strategy):
    """Regions, report, per-model files and the zip, from the per-class results (fresh or re-ranked)."""
    job.update("regions", msg="grouping candidates into regions", state="running")

    results = {}
    for c in classes:
        r = class_results[c]
        results[c] = {"result": r, "peptides": pd.read_csv(r["peptides_csv"], low_memory=False), "consensus": r["consensus"],
                      "details": json.load(open(r["details_json"]))}
    rules = results[classes[0]]["consensus"]["rules"]
    reg = regions_mod.build(results.get(1, {}).get("peptides"), results.get(2, {}).get("peptides"), seqs,
                            float(rules.get("overlap_fraction", 0.7)), pepb=results.get(3, {}).get("peptides"))
    for c in classes:
        lab = regions_mod.label_peptides(results[c]["peptides"], reg, c)
        results[c]["peptides"] = lab
        newp = os.path.join(config.run_dir(job.id), f"{job.id}_c{c}_peptides_labelled.csv")
        lab.round(6).to_csv(newp, index=False)
        results[c]["result"] = {**results[c]["result"], "peptides_csv": newp}

    jobdir = config.run_dir(job.id)
    paths = {"regions_csv": os.path.join(jobdir, f"{job.id}_regions.csv"), "report_html": os.path.join(jobdir, f"{job.id}_report.html"),
             "bundle_zip": os.path.join(jobdir, f"{job.id}_all_outputs.zip")}
    reg.round(6).to_csv(paths["regions_csv"], index=False)

    warns = list(dict.fromkeys(w for c in classes for w in results[c]["result"]["summary"]["warnings"]))
    pop, _ = population.load(config.load().get("population"), config.search_root())
    info_text = "; ".join(_arm_info(c, results[c]["details"]["input"]) for c in classes)
    html = html_report.build({"title": params.get("title") or "Epitope prediction report", "job": job.id, "strategy": strategy,
                              "engine": runs.BUILD["id"],
                              "regions": reg, "classes": results, "seqs": seqs, "warnings": warns, "rules": rules, "info_text": info_text,
                              "population_text": (f"{pop.label}: {len(pop.freqs)} alleles, regions weighted " +
                                                  ", ".join(f"{k} {v:.2f}" for k, v in pop.region_weights.items())) if pop else "none: coverage is the share of the chosen alleles"})
    with open(paths["report_html"], "w", encoding="utf-8") as f:
        f.write(html)

    permodel = _per_model(results, jobdir, job.id)
    models_by_key = {f"{c}:{t['key']}": path for c in classes for t in results[c]["consensus"]["tools"] for arc, path in permodel if path.endswith(f"_c{c}_{t['key']}.csv")}
    with zipfile.ZipFile(paths["bundle_zip"], "w", zipfile.ZIP_DEFLATED) as z:
        z.write(paths["report_html"], "report.html")
        z.write(paths["regions_csv"], "regions.csv")
        for c in classes:
            r, tag = results[c]["result"], ARM_DIR[c]
            for key, name in (("master_csv", "master"), ("peptides_csv", "peptides"), ("candidates_csv", "candidates"), ("panel_csv", "panel"), ("details_json", "run_details")):
                z.write(r[key], f"{tag}/{name}.{'json' if key.endswith('json') else 'csv'}")
        for arc, path in permodel:
            z.write(path, arc)

    n_dual = int((reg["Arms_Present"] > 1).sum()) if len(reg) else 0
    n_all = int((reg["Arms_Present"] >= len(classes)).sum()) if len(reg) and len(classes) > 1 else 0
    job.finish_stage("regions", f"{len(reg)} regions, {n_dual} reached by more than one arm"
                     + (f" ({n_all} by all {len(classes)})" if len(classes) > 2 else ""))
    s = {"peptides": sum(results[c]["result"]["summary"]["peptides"] for c in classes),
         "pairs": sum(results[c]["result"]["summary"]["pairs"] for c in classes), "regions": int(len(reg)), "regions_dual": n_dual,
         "regions_all_arms": n_all, "arms": list(classes),
         "seconds": round(time.time() - t0, 1), "warnings": warns, "chained": any(results[c]["result"]["summary"]["chained"] for c in classes),
         "pairs_passed": 0, "peptides_passed": 0}
    job.result = {"dual": True, "classes": {str(c): results[c]["result"] for c in classes}, **paths, "summary": s,
                  "consensus": {str(c): results[c]["consensus"] for c in classes}, "permodel": models_by_key}
    job.log(f"done in {s['seconds']}s: {len(reg)} regions ({n_dual} multi-arm)")


def _per_model(results, jobdir, jid):
    """One CSV per tool: for the T arms peptide x allele rows, for the B arm residue rows,
    in both cases carrying only that tool's own columns and its vote."""
    out = []
    for c, d in results.items():
        master = pd.read_csv(d["result"]["master_csv"], low_memory=False)
        for t in d["consensus"]["tools"]:
            if t["col"] not in master:
                continue
            if c not in T_ARMS:
                # the B arm's master is the residue table: one row per residue, and every
                # scale column starts "B_", so the T arms' prefix match would take them all
                cols = [k for k in ("Protein", "Position", "Residue") if k in master]
                keep = cols + [t["col"]] + [k for k in (f"Thr_{t['key']}", f"Vote_{t['key']}") if k in master]
            else:
                cols = [k for k in ["Protein", "Start", "Peptide", "Length", "Allele"] if k in master]
                extra = [k for k in master.columns if k.startswith(t["col"].split("_")[0] + "_") and k not in cols and not k.startswith(("Vote_", "TopPct_"))]
                keep = cols + list(dict.fromkeys([t["col"]] + extra)) + [k for k in (f"Vote_{t['key']}", f"TopPct_{t['key']}") if k in master]
            df = master[list(dict.fromkeys(keep))].dropna(subset=[t["col"]])
            path = os.path.join(jobdir, f"{jid}_c{c}_{t['key']}.csv")
            df.to_csv(path, index=False)
            out.append((f"per_model/{ARM_DIR[c]}_{t['label']}.csv", path))
    return out


LOOSER = {"any": 0, "majority": 1, "all": 2}


def rerank(src_job, params, job):
    """Same predictions, another strategy: rebuilds votes, coverage, ranking, regions and the report from the saved pair tables
    (seconds, no model runs). Pairs that a slow tool never scored because the original strategy ruled them out stay unscored."""
    t0 = time.time()
    src = src_job.result
    if not src or not src.get("dual"):
        raise ValueError("Only finished pipeline runs can be re-ranked.")
    classes = sorted(int(c) for c in src["classes"])
    pop_job_text = params.get("text", "")
    seqs = _seqs(pop_job_text, params.get("mode", "scan"))
    job.stage("rank", "Re-ranking the saved predictions", weight=1.0, total=len(classes))
    job.stage("regions", "Regions and report", weight=timing.expected_seconds("regions", 0))
    out, warns = {}, []
    for c in classes:
        r0 = src["classes"][str(c)]
        if c not in T_ARMS:
            # The B arm keeps no pair table because it has none: its predictors are
            # arithmetic over the sequence, so re-ranking it is just running it again,
            # which costs milliseconds. Doing that keeps a re-ranked run from quietly
            # losing an arm the original run had.
            view = JobView(job, f"c{c}", ARM_LABEL[c])
            details0 = json.load(open(r0["details_json"]))
            pipeline_b.run({**(params.get(f"c{c}") or {}),
                            "text": pop_job_text, "mode": params.get("mode", "scan"),
                            "preset": params.get("preset", "balanced"),
                            "rules": params.get("rules") or {},
                            "models": {k.lower(): True for k in details0["input"]["models"]}}, view)
            res = view.result
            res["summary"] = {**res["summary"], "seconds": round(time.time() - t0, 1)}
            out[c] = res
            job.update("rank", done=len(out), msg=f"{len(out)}/{len(classes)} arms")
            continue
        if not r0.get("base_pkl") or not os.path.exists(r0["base_pkl"]):
            raise ValueError("This run was made before re-ranking existed: its pair table was not kept. Run it again once.")
        base = pd.read_pickle(r0["base_pkl"])
        fok = base.pop("_filters_ok").astype(bool)
        details0 = json.load(open(r0["details_json"]))
        p = {"preset": params.get("preset", "balanced"), "rules": params.get("rules") or {}}
        new = consensus.resolve_rules(c, p["preset"], p["rules"])
        old = details0["rules"]
        looser = (new["bind_rank_max"] > old["bind_rank_max"] or LOOSER.get(str(new["bind_min_agree"]), 1) < LOOSER.get(str(old["bind_min_agree"]), 1))
        if looser and details0["input"].get("funnel", {}).get("mode", "auto") == "auto":
            warns.append(f"Class {'I' if c == 1 else 'II'}: this strategy is looser than the one the run was made with. The slow tools (BigMHC, CD4episcore) "
                         "scored only pairs that could pass the original rules, so some new binders have no slow-tool score. Run again for exact numbers.")
        view = JobView(job, f"c{c}", "MHC I (CTL)" if c == 1 else "MHC II (HTL)")
        res = report.finish(base, c, p, view, details0["input"], list(details0.get("warnings", [])), fok)
        res["summary"] = {**r0["summary"], "warnings": list(dict.fromkeys(details0.get("warnings", []) + warns)), "seconds": round(time.time() - t0, 1)}
        out[c] = res
        job.update("rank", done=len(out), msg=f"{len(out)}/{len(classes)} classes")
    job.finish_stage("rank", "done")
    _finalize(job, params, classes, out, seqs, t0, params.get("preset", "balanced"))

