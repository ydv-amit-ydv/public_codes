"""Peptides in, a vaccine construct out, and the simulated response to it.

The three steps already existed and were joined by hand: predict epitopes, assemble a
construct, simulate the response. Doing that by hand through CSVs on disk is where the
mistakes live, so this runs them as one chain and keeps every intermediate.

Every stage writes its own directory under --out, numbered in the order it ran, and the
whole lot is zipped. The point of keeping the intermediates is that the chain can be
checked by hand at any step: which windows were cut, what each scored, which were
dropped and why, what went into the construct and in what order, and what the simulator
was actually given. A pipeline whose middle cannot be inspected is a pipeline whose
middle is not evidence.

    01_input        the peptides as read, after cleaning
    02_epitopes     every window scored, for every allele
    03_tolerance    how closely each window matches the host proteome
    04_screening    toxicity and allergenicity screens, and what they flagged
    05_selection    what was chosen for the construct, and what was rejected
    06_construct    the sequence, its parts, properties, junctions, coverage
    07_simulation   the time course and its summary        (unless --no-sim)
    manifest.json   inputs, versions, counts, and the limits that apply
    all_stages.zip  all of the above

Read LIMITS below before quoting anything this produces.
"""
import argparse
import datetime
import json
import os
import sys
import zipfile

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SIM = os.path.join(HERE, "immune_sim")
SCREEN = os.path.join(HERE, "Screening_scripts")
for _p in (SIM, SCREEN, HERE):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import construct                                            # noqa: E402
import screen_runner as sr                                 # noqa: E402
from MHC1.BA_EL_scripts import netmhcpan_app as nm          # noqa: E402

# What a reader of these outputs has to know. Measured in this repository, recorded in
# immune_sim/VALIDATION.md, and copied into every manifest so a stage directory that
# outlives this run still carries them.
LIMITS = {
    "class_I_epitopes":
        "The pan-allele class I model reaches a median ROC-AUC of 0.873 on a pathogen it "
        "has never seen. Within an antigen it ranks well; that is what PPV@1% measures.",
    "class_II_epitopes":
        "TREAT HTL SELECTION AS UNRELIABLE. On mass-spectrometry eluted ligands the class II "
        "model scores 0.401-0.686 ROC-AUC, against 0.96-0.999 for class I. Two mouse alleles "
        "score BELOW chance. An allele in the training set does no better than one the model "
        "has never seen as a specific allele, so allele identity contributes almost nothing "
        "and the model is scoring generic peptide properties. Class II registers are open at "
        "both ends, so the single-9-mer-core assumption is much weaker than for class I.",
    "antigen_ranking":
        "This model cannot rank whole antigens against each other: on six real vaccine "
        "antigens at an identical dose, Spearman rho was +0.029 (exact p = 1.000). Use it to "
        "compare variants of one design, never to pick between unrelated antigens.",
    "simulation_bands":
        "Prediction bands are a floor, not a calibrated interval. Held-out coverage of the "
        "nominal 90% band is 86% after widening (73% before), and only the four antibody "
        "series are calibrated at all.",
    "construct_properties":
        "Properties and the design checklist are sequence arithmetic, not predictions. The "
        "junction peptides are real: joining epitopes invents sequence that was in no input, "
        "and those windows are scored here like any other.",
    "screening":
        "Toxicity and allergenicity are ML predictors (ToxinPred3, AlgPred2) plus a FAO/WHO "
        "sequence-homology check, not assays. A clear flag is a reason to drop a candidate; a "
        "clean pass is not a safety guarantee, and the models over-call on short, "
        "low-complexity sequence. When the screening environment is absent nothing is dropped "
        "on these grounds and the manifest says so, the same way it does for self-tolerance.",
}


# ----------------------------------------------------------------- stage plumbing
class Out:
    """Numbered stage directories, so the order the chain ran in survives on disk."""

    def __init__(self, root):
        self.root = root
        self.n = 0
        self.stages = []
        os.makedirs(root, exist_ok=True)

    def stage(self, name):
        self.n += 1
        d = os.path.join(self.root, f"{self.n:02d}_{name}")
        os.makedirs(d, exist_ok=True)
        self.stages.append(os.path.basename(d))
        return d

    def zip(self):
        p = os.path.join(self.root, "all_stages.zip")
        with zipfile.ZipFile(p, "w", zipfile.ZIP_DEFLATED) as z:
            for base, _, files in os.walk(self.root):
                for f in sorted(files):
                    full = os.path.join(base, f)
                    if os.path.abspath(full) == os.path.abspath(p):
                        continue
                    z.write(full, os.path.relpath(full, self.root))
        return p


def _csv(df, path):
    df.to_csv(path, index=False)
    return path


def _json(obj, path):
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=2, default=str)
    return path


# ----------------------------------------------------------------- stages
def read_input(text, out, log):
    """Parent peptides, cleaned, with their names kept."""
    d = out.stage("input")
    recs = nm.read_peptides(text)
    rows, skipped = [], []
    for name, seq in recs:
        bad = sorted(set(seq) - construct.AA)
        if bad:
            skipped.append({"name": name, "sequence": seq,
                            "reason": f"non-standard residues: {''.join(bad)}"})
            continue
        rows.append({"name": name, "sequence": seq, "length": len(seq)})
    df = pd.DataFrame(rows)
    if df.empty:
        raise ValueError("No usable peptides in the input.")
    _csv(df, os.path.join(d, "peptides.csv"))
    if skipped:
        _csv(pd.DataFrame(skipped), os.path.join(d, "skipped.csv"))
    log(f"01 input: {len(df)} peptides, {len(skipped)} skipped")
    return df


def score_epitopes(peps, alleles, out, log, lengths_i, lengths_ii):
    """Score every window of every parent peptide with the pan-allele model.

    Each parent is scanned on its own, so a window is always traceable to the peptide it
    came from. Windows longer than a parent simply do not exist, which is why a short
    parent yields no class II rows at all.
    """
    import predict as PR
    d = out.stage("epitopes")
    frames, notes = [], []
    for r in peps.itertuples():
        for mclass, lens in (("I", lengths_i), ("II", lengths_ii)):
            fit = [L for L in lens if L <= len(r.sequence)]
            if not fit:
                notes.append({"parent": r.name, "mhc_class": mclass,
                              "note": f"parent is {len(r.sequence)} aa, shorter than every "
                                      f"class {mclass} length requested"})
                continue
            try:
                df = PR.scan_pan(r.sequence, alleles or None, lengths=fit)
            except Exception as e:                           # noqa: BLE001
                notes.append({"parent": r.name, "mhc_class": mclass, "note": f"failed: {e}"})
                continue
            if df is None or df.empty:
                continue
            df = df[df.mhc_class == mclass].copy()
            if df.empty:
                continue
            df.insert(0, "parent", r.name)
            df["parent_length"] = len(r.sequence)
            # the same flank accounting the engine pipeline records, for the same reason:
            # a window at a parent's edge has no real neighbours there
            df["flank_N"] = df["start"]
            df["flank_C"] = len(r.sequence) - df["start"] - df["length"]
            frames.append(df)
    if not frames:
        raise ValueError("No epitopes could be scored. Check the alleles and the peptide lengths.")
    allep = pd.concat(frames, ignore_index=True)
    _csv(allep, os.path.join(d, "all_windows.csv"))
    binders = allep[allep.call != "non-binder"].copy()
    _csv(binders, os.path.join(d, "binders.csv"))
    if notes:
        _csv(pd.DataFrame(notes), os.path.join(d, "notes.csv"))
    n1 = int((binders.mhc_class == "I").sum())
    n2 = int((binders.mhc_class == "II").sum())
    log(f"02 epitopes: {len(allep)} windows scored, {len(binders)} binders "
        f"(class I {n1}, class II {n2})")
    return allep, binders


def tolerance(binders, out, log):
    """How closely each binder matches the host proteome.

    A peptide identical to something the host already makes has had its T cells deleted,
    so it cannot drive a response however well it binds. This is the single most
    consequential filter in the chain, and it needs the host proteome to be present: if
    it is not, nothing is filtered and the manifest says so rather than letting a self
    peptide through as if it had been checked.
    """
    import immune_sim_design as DES
    d = out.stage("tolerance")
    table, note = DES._add_host_self(binders.rename(columns={"peptide": "peptide"}))
    _csv(table, os.path.join(d, "binders_host_self.csv"))
    applied = "host_self" in table.columns
    counts = (table.host_self.value_counts().to_dict() if applied else {})
    _json({"applied": applied, "note": note, "counts": counts},
          os.path.join(d, "tolerance.json"))
    log(f"03 tolerance: {'applied, ' + str(counts) if applied else 'NOT APPLIED - ' + str(note)}")
    return table, applied, note


# reasons, in the words used on disk and in the manifest, keyed by the screen's column
_FLAG_REASON = {"Toxicity": "toxic", "Allergenicity": "allergenic (model)",
                "Allergen_Homology": "allergenic (sequence homology)",
                "Neurotoxicity": "neurotoxic", "Haemolysis": "haemolytic"}


def screen_candidates(table, out, log, top_ctl, top_htl, screen_pool, tools, do_screen):
    """Scan the leading non-self binders for toxicity and allergenicity.

    A designed epitope that is itself toxic or allergenic cannot go into a construct, so this
    runs the Raghava-lab safety screens (ToxinPred3 for toxicity, AlgPred2 and a FAO/WHO
    sequence-homology check for allergenicity) over the candidate epitopes and marks the ones
    to drop. IFN-gamma induction is recorded too, as a reason to KEEP an HTL epitope, never to
    drop it.

    Only a bounded pool of the strongest binders per class is screened: the external tools are
    slow, and a window that will never be near selection does not need a safety call. The pool
    is deliberately wider than the construct needs, so dropping a flagged candidate still
    leaves clean sequence behind to fill it.

    Like the host-self filter, this is recorded as applied or not applied rather than assumed:
    if the screening environment is absent, nothing is dropped and the manifest says so.

    Returns (adverse, benefits, applied, note, n_screened):
      adverse   {peptide: [column, ...]} - toxic / allergenic, to be dropped
      benefits  {peptide: [column, ...]} - e.g. IFN-gamma inducers, recorded not dropped
    """
    from common import config
    d = out.stage("screening")

    t = table.copy()
    if "host_self" in t.columns:                             # no point screening what tolerance drops
        t = t[~t.host_self.isin(["identical", "near"])]

    # the pool to screen: the strongest binders per class, with headroom for backfill
    peps = set()
    for mclass, n in (("I", top_ctl), ("II", top_htl)):
        sub = t[t.mhc_class == mclass]
        if sub.empty:
            continue
        best = (sub.groupby("peptide")["pred_IC50_nM"].min()
                   .reset_index().sort_values("pred_IC50_nM"))
        k = screen_pool if screen_pool and screen_pool > 0 else max(n * 4 + 10, n)
        peps.update(best.head(k).peptide)
    peptides = sorted(peps)

    cfg = config.model("screen")
    avail = sr.available(cfg)
    tools = [x for x in tools if x in sr.TOOLS]
    runnable = [x for x in tools if avail.get(x, (False, ""))[0]]
    can_run = bool(do_screen and peptides and cfg.get("python") and runnable)

    adverse, benefits, notes = {}, {}, []
    if not do_screen:
        scr, applied, note = pd.DataFrame({"Peptide": peptides}), False, "screening skipped (--no-screen)"
    elif not peptides:
        scr, applied, note = pd.DataFrame(columns=["Peptide"]), False, "no binders to screen"
    elif not cfg.get("python"):
        scr, applied = pd.DataFrame({"Peptide": peptides}), False
        note = "no screening environment found; nothing dropped for toxicity or allergenicity. " + sr.HINT
    elif not runnable:
        scr, applied = pd.DataFrame({"Peptide": peptides}), False
        note = "none of the requested screens are installed; nothing dropped. " + sr.HINT
    else:
        scr, notes = sr.screen(peptides, cfg, tools=tools)
        adverse, benefits = sr.flags(scr), sr.benefits(scr)
        applied, note = True, "toxicity and allergenicity screens applied"

    _csv(scr, os.path.join(d, "screened.csv"))
    _json({"applied": applied, "note": note,
           "tools_requested": tools,
           "tools_available": {k: avail.get(k, (False, ""))[0] for k in tools},
           "notes": notes,
           "flagged": {p: [_FLAG_REASON.get(r, r) for r in why] for p, why in adverse.items()},
           "benefits": benefits,
           "counts": {"screened": len(peptides), "flagged": len(adverse),
                      "clean": len(peptides) - len(adverse)}},
          os.path.join(d, "screening.json"))
    log(f"04 screening: {len(peptides)} candidate(s) screened, {len(adverse)} flagged "
        f"({'applied' if applied else 'NOT APPLIED - ' + note})")
    return adverse, benefits, applied, note, len(peptides)


def _write_survivor_fasta(sel, path):
    """The clean epitope list, toxic and allergens already removed, as proper FASTA.

    This is the export a reader asks for: the exact sequences that go into the construct, one
    record each, CTL before HTL, with the parent, the binding strength and the allele count on
    the header so the record is traceable without the rest of the run.
    """
    recs, i = [], 0
    for kind in ("CTL", "HTL", "BCELL"):
        s = sel[sel.kind == kind].sort_values("pred_IC50_nM")
        for r in s.itertuples():
            i += 1
            alleles = list(r.alleles) if isinstance(r.alleles, (list, tuple)) else []
            ic50 = f"{float(r.pred_IC50_nM):.1f}nM" if pd.notna(r.pred_IC50_nM) else "NA"
            name = f"{kind}_{i}|parent={r.parent}|IC50={ic50}|n_alleles={len(alleles)}"
            recs.append((name, r.peptide))
    with open(path, "w", encoding="utf-8") as f:
        f.write(construct.to_fasta(recs))
    return len(recs)


def select(table, out, log, top_ctl, top_htl, drop_self, adverse=None, drop_flagged=True):
    """Pick what goes into the construct, and record what did not and why."""
    d = out.stage("selection")
    adverse = adverse or {}
    t = table.copy()
    t["rejected_because"] = ""
    if drop_self and "host_self" in t.columns:
        t.loc[t.host_self == "identical", "rejected_because"] = "identical to the host proteome"
        t.loc[t.host_self == "near", "rejected_because"] = "within one residue of the host proteome"
    if drop_flagged and adverse:
        for pep, why in adverse.items():
            label = "flagged: " + ", ".join(_FLAG_REASON.get(r, r) for r in why)
            t.loc[(t.peptide == pep) & (t.rejected_because == ""), "rejected_because"] = label
    keep = t[t.rejected_because == ""]

    chosen = {}
    for mclass, n, kind in (("I", top_ctl, "CTL"), ("II", top_htl, "HTL")):
        sub = keep[keep.mhc_class == mclass].sort_values("pred_IC50_nM")
        # one entry per peptide, carrying every allele it was predicted to bind
        best = (sub.groupby("peptide")
                   .agg(pred_IC50_nM=("pred_IC50_nM", "min"),
                        alleles=("allele", lambda s: sorted(set(s))),
                        parent=("parent", "first"),
                        mhc_class=("mhc_class", "first"))
                   .reset_index()
                   .sort_values("pred_IC50_nM")
                   .head(n))
        best["kind"] = kind
        chosen[kind] = best
    sel = pd.concat(chosen.values(), ignore_index=True) if chosen else pd.DataFrame()
    _csv(sel, os.path.join(d, "selected.csv"))
    n_fasta = _write_survivor_fasta(sel, os.path.join(d, "survivors.fasta")) if not sel.empty else 0
    rej = t[t.rejected_because != ""]
    if len(rej):
        _csv(rej, os.path.join(d, "rejected.csv"))
    n_self = int(rej.rejected_because.str.contains("host proteome").sum()) if len(rej) else 0
    n_flag = int(rej.rejected_because.str.startswith("flagged").sum()) if len(rej) else 0
    log(f"05 selection: {int((sel.kind == 'CTL').sum())} CTL, {int((sel.kind == 'HTL').sum())} HTL "
        f"into survivors.fasta ({n_fasta} records); rejected {n_self} on tolerance, {n_flag} on screening")
    return sel


def build_construct(sel, out, log, label, adjuvant, ctag, linkers, optimise):
    """Assemble, then report everything that needs no external tool."""
    from common import population, config
    d = out.stage("construct") if label is None else out.stage(f"construct_{label}")

    def lines(kind):
        s = sel[sel.kind == kind]
        return "\n".join(f"{r.peptide}\t{','.join(r.alleles)}" for r in s.itertuples())

    ctl, ctl_order, w1 = construct.parse_epitope_alleles(lines("CTL"))
    htl, htl_order, w2 = construct.parse_epitope_alleles(lines("HTL"))
    if not (ctl_order or htl_order):
        raise ValueError("Nothing survived selection, so there is no construct to build.")
    seq, parts = construct.assemble(ctl_order, htl_order, (), adjuvant, ctag,
                                    optimise_ctl=optimise, linkers=linkers)
    props = construct.properties(seq, construct.DIWV)
    junc = construct.junctions(parts, [9, 15])
    pop, popmsg = population.load(config.load().get("population"), config.search_root())
    cov = construct.coverage_report({**ctl, **htl}, pop)

    with open(os.path.join(d, "construct.fasta"), "w", encoding="utf-8") as f:
        f.write(f">{label or 'construct'} {len(seq)}aa\n")
        for i in range(0, len(seq), 60):
            f.write(seq[i:i + 60] + "\n")
    _csv(pd.DataFrame(parts), os.path.join(d, "parts.csv"))
    _csv(pd.DataFrame(junc), os.path.join(d, "junction_windows.csv"))
    _json({"sequence": seq, "length": len(seq), "properties": props,
           "verdicts": [{"ok": o, "text": m} for o, m in construct.verdicts(props)],
           "junction_summary": construct.junction_summary(parts, [9, 15]),
           "coverage": cov, "population": (pop.label if pop else None),
           "population_note": popmsg, "warnings": w1 + w2},
          os.path.join(d, "construct.json"))
    log(f"06 construct{'' if label is None else ' ' + label}: {len(seq)} aa, "
        f"{len(ctl_order)} CTL + {len(htl_order)} HTL, {len(junc)} junction windows")
    return seq, props


def simulate(seq, out, log, label, days, platform, dose_ug, alleles):
    """Run the simulator on the construct itself, linkers and all."""
    import immune_sim_design as DES
    d = out.stage("simulation") if label is None else out.stage(f"simulation_{label}")
    payload = {"antigen_source": "sequence", "sequence": seq,
               "name": (label or "construct")[:40], "days": days,
               "platform": platform, "alleles": alleles or None}
    if dose_ug:
        payload["dose_ug"] = dose_ug
    res = DES.design(payload)
    # design() returns the time axis alongside the series, not inside it. Writing the
    # series on its own produces 720 rows with no way to tell when any of them happened.
    series = res.get("series") or res.get("timeseries")
    day = res.get("day")
    if series is not None:
        ts = pd.DataFrame(series)
        if day is not None and len(day) == len(ts):
            ts.insert(0, "day", list(day))
        _csv(ts, os.path.join(d, "timeseries.csv"))
    _json({k: v for k, v in res.items() if k not in ("series", "timeseries", "day")},
          os.path.join(d, "simulation.json"))
    log(f"07 simulation{'' if label is None else ' ' + label}: done ({days} days)")
    return res


# ----------------------------------------------------------------- driver
def run(args, log=print):
    out = Out(args.out)
    text = open(args.peptides, encoding="utf-8").read() if args.peptides else args.text
    alleles = [a.strip() for a in (args.alleles or "").split(",") if a.strip()]
    lengths_i = [int(x) for x in args.lengths_i.split(",")]
    lengths_ii = [int(x) for x in args.lengths_ii.split(",")]

    screen_tools = [t.strip() for t in (args.screen_tools or "").split(",") if t.strip()]

    peps = read_input(text, out, log)
    allep, binders = score_epitopes(peps, alleles, out, log, lengths_i, lengths_ii)
    table, tol_applied, tol_note = tolerance(binders, out, log)
    adverse, benefits, scr_applied, scr_note, scr_n = screen_candidates(
        table, out, log, args.top_ctl, args.top_htl, args.screen_pool, screen_tools, not args.no_screen)
    sel = select(table, out, log, args.top_ctl, args.top_htl, not args.keep_self,
                 adverse, not args.keep_flagged)

    built = []
    if args.separate:
        for name in sel.parent.drop_duplicates():
            sub = sel[sel.parent == name]
            safe = "".join(c if c.isalnum() or c in "-_" else "_" for c in str(name))
            try:
                seq, props = build_construct(sub, out, log, safe, args.adjuvant,
                                             args.ctag, None, not args.no_optimise)
            except ValueError as e:
                log(f"   {name}: skipped ({e})")
                continue
            built.append({"label": safe, "sequence": seq, "length": len(seq)})
            if not args.no_sim:
                simulate(seq, out, log, safe, args.days, args.platform, args.dose_ug, alleles)
    else:
        seq, props = build_construct(sel, out, log, None, args.adjuvant, args.ctag,
                                     None, not args.no_optimise)
        built.append({"label": "construct", "sequence": seq, "length": len(seq)})
        if not args.no_sim:
            simulate(seq, out, log, None, args.days, args.platform, args.dose_ug, alleles)

    manifest = {
        "generated": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
        "input": {"peptides": int(len(peps)), "source": args.peptides or "inline",
                  "alleles": alleles or "every allele the model carries",
                  "lengths_class_I": lengths_i, "lengths_class_II": lengths_ii},
        "counts": {"windows_scored": int(len(allep)), "binders": int(len(binders)),
                   "selected_CTL": int((sel.kind == "CTL").sum()),
                   "selected_HTL": int((sel.kind == "HTL").sum())},
        "tolerance": {"applied": tol_applied, "note": tol_note,
                      "effect": ("self and near-self binders were dropped" if tol_applied and not args.keep_self
                                 else "NOT APPLIED: no binder was checked against the host proteome")},
        "screening": {"applied": scr_applied, "note": scr_note, "tools": screen_tools,
                      "candidates_screened": scr_n, "flagged": len(adverse),
                      "benefits": benefits,
                      "effect": ("toxic and allergenic candidates were dropped" if scr_applied and not args.keep_flagged
                                 else "recorded only (--keep-flagged): flagged candidates were NOT dropped" if scr_applied
                                 else "NOT APPLIED: no candidate was screened for toxicity or allergenicity")},
        "constructs": built,
        "simulation": (not args.no_sim),
        "stages": out.stages,
        "LIMITS": LIMITS,
    }
    _json(manifest, os.path.join(args.out, "manifest.json"))
    z = out.zip()
    log(f"manifest + zip: {z}")
    if not tol_applied:
        log("WARNING: the host proteome was not available, so nothing was filtered for self-identity.")
    if not scr_applied and not args.no_screen:
        log("WARNING: the screening environment was not available, so nothing was filtered for "
            "toxicity or allergenicity. " + sr.HINT)
    log("NOTE: class II (HTL) selection rests on a model that scores near chance; see LIMITS in the manifest.")
    return manifest


def main(argv=None):
    ap = argparse.ArgumentParser(description="Peptides -> construct -> immune simulation, keeping every stage.")
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--peptides", help="file of peptides (one per line, or FASTA)")
    src.add_argument("--text", help="peptides inline")
    ap.add_argument("--out", required=True, help="output directory")
    ap.add_argument("--alleles", default="", help="comma-separated; default is every allele the model carries")
    ap.add_argument("--lengths-i", dest="lengths_i", default="9,10", help="class I window sizes")
    ap.add_argument("--lengths-ii", dest="lengths_ii", default="15", help="class II window sizes")
    ap.add_argument("--top-ctl", dest="top_ctl", type=int, default=6)
    ap.add_argument("--top-htl", dest="top_htl", type=int, default=3)
    ap.add_argument("--adjuvant", default="")
    ap.add_argument("--ctag", default="")
    ap.add_argument("--separate", action="store_true", help="one construct per input peptide instead of one combined")
    ap.add_argument("--keep-self", dest="keep_self", action="store_true",
                    help="do not drop binders matching the host proteome (records them instead)")
    ap.add_argument("--no-screen", dest="no_screen", action="store_true",
                    help="skip the toxicity/allergenicity screens entirely")
    ap.add_argument("--keep-flagged", dest="keep_flagged", action="store_true",
                    help="do not drop toxic/allergenic candidates (records the flags instead)")
    ap.add_argument("--screen-tools", dest="screen_tools", default="toxinpred3,algpred2,ifnepitope2",
                    help="comma-separated screens to run (default toxinpred3,algpred2,ifnepitope2)")
    ap.add_argument("--screen-pool", dest="screen_pool", type=int, default=0,
                    help="how many of the strongest binders per class to screen; 0 = auto (top-N x4 + 10)")
    ap.add_argument("--no-optimise", dest="no_optimise", action="store_true", help="keep CTL order as given")
    ap.add_argument("--no-sim", dest="no_sim", action="store_true", help="stop after the construct")
    ap.add_argument("--days", type=float, default=240)
    ap.add_argument("--platform", default="mrna_lnp")
    ap.add_argument("--dose-ug", dest="dose_ug", type=float, default=None)
    a = ap.parse_args(argv)
    run(a)
    return 0


if __name__ == "__main__":
    sys.exit(main())
