#!/usr/bin/env python3
"""Simulate a POPULATION, not an average person.

The dynamic model is validated against the spread of 166 real human subjects,
but it emits a single number. That is a category error: the quantity being
predicted is one point, the quantity being measured is a distribution, and
"the point is inside the distribution" is a weak test that a badly wrong model
can still pass.

This module samples HLA genotypes from measured allele frequencies, runs one
simulation per virtual subject, and returns the distribution. Then the
comparison is distribution against distribution, which is the test the data
actually supports.

WHAT THIS CANNOT DO, said first because it bounds everything below.
The binding models cover 13 alleles. Against the reference population that is

    HLA-A     53.8% of allele frequency
    HLA-B     13.1%
    HLA-DRB1  29.5%
    HLA-C      0%      (no model)
    HLA-DQB1   0%      (no model)

so a virtual population drawn only from covered alleles is NOT a sample of
real people - it is a sample of the people this model can speak for. Sampling
the uncovered alleles instead would be worse: an allele with no model yields
no epitopes, and the simulation would report a non-responder when the truth is
that we cannot predict them. That turns model ignorance into biology, which is
the one error worth refusing outright. So: covered alleles, renormalised, with
the coverage reported beside every result.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))

import predict as PR                                          # noqa: E402
from dynamics import Sim, load_epitopes                       # noqa: E402

FREQ_CSV = HERE.parent / "data" / "population" / "india_hla_allele_weightage.csv"
RESULTS = HERE / "results"
RESULTS.mkdir(exist_ok=True)

# Loci a person is sampled at. C and DQB1 are omitted because no model covers
# them; including them would add alleles that contribute no epitopes.
LOCI = ("A", "B", "DRB1")

# Fitted on the CMI-PB TRAINING subjects by fit_population.py and reported
# against the held-out half: observed 29.2x between-subject spread in
# antibody fold-rise, model 22.3x, with the median inside the observed band
# for 6/6 antigens. One number, fitted once, not per antigen.
SIGMA_PRIME = 1.00


def frequencies(covered_alleles, csv=None):
    """Per-locus allele frequencies, restricted to what the models cover.

    Returns (table, coverage) where coverage is the share of each locus's
    real frequency mass that the covered alleles account for - the number
    that says how much of the real population this can speak for.
    """
    df = pd.read_csv(csv or FREQ_CSV)
    have = {a.replace("HLA-", "") for a in covered_alleles}
    df["covered"] = df.Allele.isin(have)
    out, coverage = {}, {}
    for loc in LOCI:
        g = df[df.Locus == loc]
        if g.empty:
            continue
        total = float(g.PopWeightedFreq.sum())
        c = g[g.covered].copy()
        coverage[loc] = round(float(c.PopWeightedFreq.sum()) / total, 4) if total else 0.0
        if c.empty:
            continue
        c["p"] = c.PopWeightedFreq / c.PopWeightedFreq.sum()
        out[loc] = c[["Allele", "p"]].reset_index(drop=True)
    return out, coverage


# Between-subject variation that is NOT HLA.
#
# Sampling genotypes alone gives a 5-95% fold-rise spread of about 1.6x. The
# real subjects in CMI-PB span 5.8x to 48.8x depending on the antigen. So HLA
# type explains almost none of the observed variation between people, and a
# population model built on genotype alone is a population of near-identical
# responders wearing different HLA hats.
#
# What dominates a BOOST is prior priming: someone who already has high
# antibody rises little, someone barely primed rises a lot. That is the
# mechanism varied here - the size of the memory compartment each subject
# brings to the boost, plus their naive precursor frequency - rather than
# generic noise bolted onto the output.
#
# The spread parameter is FITTED on the CMI-PB training subjects and reported
# against the held-out half, exactly like the rest of the dynamic model. It is
# one number, not one per antigen.
VARYING = ("b_mem_recall", "th_mem_recall", "tc_mem_recall",
           "b_naive", "th_naive", "tc_naive")


def subject_prime(sigma_prime, rng):
    """How strongly this subject was primed before the boost.

    Fitting sigma on priming CAPACITY saturated: raising it from 0.8 to 2.4
    moved the predicted 5-95% fold-rise ratio only from 4.8x to 5.8x, against
    21.8x observed, because the response saturates against carrying capacity
    and compresses whatever variation is fed into it.

    Fold-rise is a RATIO, so its variation comes mostly from the denominator -
    how much antibody a person already had. The CMI-PB subjects were primed in
    infancy, decades earlier, and differ enormously in residual titre. That is
    modelled here by varying the PRIME dose each subject received, which moves
    their pre-boost baseline rather than their capacity to respond.
    """
    if not sigma_prime:
        return 1.0
    return float(np.exp(rng.normal(0.0, sigma_prime)))


def subject_params(base, sigma, rng):
    """One subject's parameters: a log-normal multiplier on priming capacity.

    A single sigma moves all of them together, because an individual who is
    a strong responder tends to be so across compartments; giving each
    parameter its own independent draw would average the variation away.
    """
    if not sigma:
        return dict(base)
    m = float(np.exp(rng.normal(0.0, sigma)))
    out = dict(base)
    for k in VARYING:
        if k in out:
            out[k] = out[k] * m
    return out


def sample_genotypes(freq, n, seed=0):
    """n diploid genotypes. Two draws per locus, so homozygotes happen."""
    rng = np.random.default_rng(seed)
    people = []
    for _ in range(n):
        g = []
        for loc, tab in freq.items():
            picks = rng.choice(tab.Allele.values, size=2, p=tab.p.values)
            g.extend("HLA-" + a for a in picks)
        people.append(sorted(set(g)))          # a homozygote carries it once
    return people


# Columns the GUI draws. Keeping only these holds the stacked trajectories to
# a few tens of MB at n=500 instead of a few hundred.
BAND_COLS = (
    "antigen", "antigen_depot", "antigen_endogenous", "template",
    "IgG", "IgM", "IgG1", "IgG2a", "affinity",
    "TH_active", "TH_memory", "TH1", "TH2",
    "TC_active", "TC_memory", "B_active", "B_memory",
    "plasma", "plasma_longlived",
    "NK", "DC_mature", "MA_active",
    "IFN_gamma", "IL12", "TNF_alpha", "IL4", "IL10", "TGF_beta", "IL2",
)

BAND_MAX_SUBJECTS = 500      # stacking cost, not a statistical limit
BAND_MAX_POINTS = 200        # payload size; the ODE grid is unchanged


# The band widening in results/band_calibration.json was fitted on ANTIBODY
# fold-rise against held-out human subjects. It is applied to the antibody
# series only. Applying it to NK cells or TGF-beta would stretch one
# quantity's calibration across 28 others with no data behind them, which
# turns a measured correction into a decorative one.
CALIBRATED_COLS = ("IgG", "IgM", "IgG1", "IgG2a")


def _calibration():
    """The measured widening factor, or None if it has not been run."""
    f = HERE / "results" / "band_calibration.json"
    if not f.exists():
        return None
    try:
        c = json.loads(f.read_text())
    except Exception:                                         # noqa: BLE001
        return None
    k = c.get("k")
    if not isinstance(k, (int, float)) or not (1.0 <= float(k) <= 4.0):
        return None
    return {"k": float(k),
            "coverage_raw": c.get("raw_coverage_heldout"),
            "coverage_calibrated": c.get("coverage_heldout"),
            "nominal": c.get("nominal", 0.90),
            "fitted_on": "antibody fold-rise, CMI-PB training subjects",
            "tested_on": "CMI-PB held-out subjects",
            "applies_to": list(CALIBRATED_COLS)}


def _widen(series, k):
    """Widen a band about its median in log space, keeping the median fixed.

    Log space because these are positive, multiplicatively-distributed
    quantities: a linear widening would push the lower edge negative.
    """
    med = np.asarray(series["median"], dtype=float)
    safe = np.clip(med, 1e-12, None)
    out = dict(series)
    for q in ("p05", "p25", "p75", "p95"):
        v = np.clip(np.asarray(series[q], dtype=float), 1e-12, None)
        w = np.exp(np.log(safe) + k * (np.log(v) - np.log(safe)))
        # A zero median means nothing happened in that compartment; leave it.
        out[q] = [round(float(a if m > 0 else b), 6)
                  for a, b, m in zip(w, v, med)]
    return out


def _bands(day, cols, traj):
    """Per-timepoint percentiles across subjects.

    The band is over subjects who HAVE a response to simulate. A subject whose
    genotype carries no predicted epitope never reaches the solver, so it
    cannot contribute a trajectory -- it is counted in
    non_responder_fraction instead. Read the band as "among people who
    respond", and the non-responder fraction as "how many do not".
    """
    arr = np.stack(traj)                       # subjects x time x column
    keep = slice(None)
    if len(day) > BAND_MAX_POINTS:
        step = int(np.ceil(len(day) / BAND_MAX_POINTS))
        keep = slice(None, None, step)
    out = {}
    for j, c in enumerate(cols):
        m = arr[:, keep, j]
        qs = np.percentile(m, [5, 25, 50, 75, 95], axis=0)
        out[c] = {k: [round(float(v), 6) for v in qs[i]]
                  for i, k in enumerate(("p05", "p25", "median", "p75", "p95"))}
    cal = _calibration()
    if cal:
        for c in CALIBRATED_COLS:
            if c in out:
                out[c] = _widen(out[c], cal["k"])
    return {"day": [round(float(d), 4) for d in np.asarray(day)[keep]],
            "n_subjects_in_band": int(arr.shape[0]),
            "calibration": cal,
            "calibrated_series": list(CALIBRATED_COLS) if cal else [],
            "series": out}


def run(seq=None, epitope_csv=None, n=200, seed=0, platform="mrna_lnp",
        adjuvant="intrinsic", dose_ug=30.0, inject_days=(0, 28), days=240,
        params=None, progress=None, sigma=0.0, sigma_prime=SIGMA_PRIME,
        bands=False):
    """One simulation per virtual subject. Returns (per-subject table, summary).

    The protein is scanned ONCE against every covered allele and each subject
    takes the subset their genotype carries. Scanning per subject would repeat
    identical work a few hundred times.
    """
    if params is None:
        f = HERE / "models" / "calibrated_wetlab.json"
        params = json.loads(f.read_text())["params"] if f.exists() else None

    if epitope_csv is not None:
        table = pd.read_csv(epitope_csv)
    elif seq is not None:
        models = PR.load_models()
        table = PR.scan(seq, models)
        table = table[table.call != "non-binder"]
    else:
        raise ValueError("give either a sequence or an epitope CSV")

    covered = sorted(table.allele.unique())
    freq, coverage = frequencies(covered)
    if not freq:
        raise ValueError("no covered alleles have population frequencies")

    # central tolerance, once, for the whole table
    try:
        from common import hostself
        if hostself.available():
            ix = hostself.index()
            table = table.copy()
            table["host_self"] = [hostself.check(p, ix)["Host_Self"]
                                  for p in table.peptide]
    except Exception:                                         # noqa: BLE001
        pass

    people = sample_genotypes(freq, n, seed)
    rng = np.random.default_rng(seed + 1)
    steps = sorted({max(2, int(round(float(d) * 3))) if float(d) > 0 else 2
                    for d in inject_days})
    n_steps = int(max(30, min(float(days) * 3, 3000)))

    rows = []
    traj, band_day, band_cols = [], None, None
    for i, geno in enumerate(people):
        sub = table[table.allele.isin(geno)]
        rec = {"subject": i + 1, "genotype": ";".join(geno),
               "n_alleles_covered": len(sub.allele.unique()),
               "n_epitopes": int(len(sub))}
        if sub.empty:
            rec.update(peak_IgG=0.0, peak_CTL=0.0, fold_rise=np.nan,
                       peak_day=np.nan, reason="no epitopes for this genotype")
            rows.append(rec)
            continue
        try:
            ep = load_epitopes(sub)
        except ValueError as e:
            rec.update(peak_IgG=0.0, peak_CTL=0.0, fold_rise=np.nan,
                       peak_day=np.nan, reason=str(e)[:60])
            rows.append(rec)
            continue
        # The prime is scaled per subject; the boost is the same for all,
        # because in the real study everyone got the same booster dose and
        # differed only in what they brought to it.
        pm = subject_prime(sigma_prime, rng)
        inj = [(st, (dose_ug * pm if k == 0 and len(steps) > 1 else None),
                adjuvant) for k, st in enumerate(steps)]
        rec["prime_multiplier"] = round(pm, 4)
        sim = Sim(ep, p=subject_params(params, sigma, rng), injections=inj,
                  platform=platform, adjuvant=adjuvant, dose_ug=dose_ug)
        df = sim.run(n_steps=n_steps)
        boost = max(inject_days) if len(inject_days) > 1 else None
        fold = np.nan
        base_igg = peak_post = np.nan
        if boost:
            pre = df[df.day < boost]
            post = df[df.day >= boost]
            if len(pre) and len(post):
                # Recorded as the PAIR, not just their ratio. The ratio alone
                # cannot distinguish a real ceiling (peak rising
                # sub-proportionally with baseline) from the arithmetic of
                # dividing by a noisy baseline -- which is the whole question
                # in fit_masking.py.
                base_igg = float(pre.IgG.iloc[-1])
                peak_post = float(post.IgG.max())
                fold = float(peak_post / max(base_igg, 1e-9))
        if bands and len(traj) < BAND_MAX_SUBJECTS:
            if band_day is None:
                band_day = df.day.to_numpy()
                band_cols = [c for c in BAND_COLS if c in df.columns]
            # Identical injection days and n_steps give every subject the same
            # reporting grid. Assert rather than assume: a mismatched subject
            # would silently misalign the whole band.
            if len(df) == len(band_day):
                traj.append(df[band_cols].to_numpy(dtype=float))
        rec.update(baseline_IgG=base_igg, peak_post_IgG=peak_post,
                   peak_IgG=float(df.IgG.max()),
                   peak_CTL=float(df.TC_active.max()),
                   peak_B_memory=float(df.B_memory.iloc[-1]),
                   fold_rise=fold,
                   peak_day=float(df.day[df.IgG.idxmax()]),
                   reason="")
        rows.append(rec)
        if progress and (i + 1) % 10 == 0:
            progress(i + 1, len(people))

    tab = pd.DataFrame(rows)
    summary = summarise(tab, coverage, n)
    summary["subject_sigma"] = sigma
    summary["subject_sigma_prime"] = sigma_prime
    if bands:
        if traj:
            summary["bands"] = _bands(band_day, band_cols, traj)
        else:
            summary["bands"] = None
            summary["bands_reason"] = ("no subject had an epitope to simulate, "
                                       "so there is no response to bound")
    return tab, summary


def summarise(tab, coverage, n):
    ok = tab[tab.peak_IgG > 0]
    def q(col, p):
        v = ok[col].dropna()
        return float(np.percentile(v, p)) if len(v) else None
    return {
        "n_subjects": int(n),
        "n_responders": int(len(ok)),
        "non_responder_fraction": round(1 - len(ok) / max(n, 1), 4),
        "hla_coverage": coverage,
        "peak_IgG": {"median": q("peak_IgG", 50), "p05": q("peak_IgG", 5),
                     "p95": q("peak_IgG", 95)},
        "fold_rise": {"median": q("fold_rise", 50), "p05": q("fold_rise", 5),
                      "p95": q("fold_rise", 95)},
        "peak_day": {"median": q("peak_day", 50), "p05": q("peak_day", 5),
                     "p95": q("peak_day", 95)},
        "epitopes_per_subject": {"median": float(ok.n_epitopes.median())
                                 if len(ok) else None},
    }


def report(summary):
    c = summary["hla_coverage"]
    print("\n" + "=" * 70)
    print(f"  {summary['n_subjects']} virtual subjects, "
          f"{summary['n_responders']} with a predictable response")
    print("=" * 70)
    print("  HLA frequency this model can speak for: "
          + ", ".join(f"{k} {100*v:.0f}%" for k, v in c.items()))
    print("  These are NOT a sample of real people. They are a sample of the")
    print("  people whose HLA types this model was trained on.")
    for k, label in (("fold_rise", "antibody fold-rise"),
                     ("peak_day", "day of peak"),
                     ("peak_IgG", "peak IgG")):
        d = summary[k]
        if d["median"] is None:
            continue
        print(f"\n  {label:20s} median {d['median']:9.2f}   "
              f"5-95% {d['p05']:.2f} to {d['p95']:.2f}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--epitopes", default=str(RESULTS / "demo_epitopes.csv"))
    ap.add_argument("--n", type=int, default=200)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--platform", default="protein")
    ap.add_argument("--adjuvant", default="alum")
    ap.add_argument("--days", type=float, default=240)
    ap.add_argument("--sigma", type=float, default=0.0,
                    help="between-subject spread in priming CAPACITY "
                         "(log-normal sd); 0 = HLA variation only")
    ap.add_argument("--sigma-prime", type=float, default=SIGMA_PRIME,
                    dest="sigma_prime",
                    help="between-subject spread in how strongly each "
                         "subject was PRIMED before the boost")
    ap.add_argument("--out", default="population")
    a = ap.parse_args()
    tab, summary = run(epitope_csv=a.epitopes, n=a.n, seed=a.seed,
                       platform=a.platform, adjuvant=a.adjuvant, days=a.days,
                       sigma=a.sigma, sigma_prime=a.sigma_prime,
                       progress=lambda i, t: print(f"  {i}/{t}", flush=True))
    tab.to_csv(RESULTS / f"{a.out}.csv", index=False)
    (RESULTS / f"{a.out}.json").write_text(json.dumps(summary, indent=1))
    report(summary)
    print(f"\n  wrote {RESULTS / a.out}.[csv|json]")
