#!/usr/bin/env python3
"""Fit the between-subject spread on TRAINING subjects, test on held-out ones.

The population model has one free parameter: sigma, the log-normal spread in
priming capacity between people. Fitting it to the observed spread would be
circular if it were then reported against the same subjects, so it is fitted
against the CMI-PB training half and reported against the held-out half -
the same split the rest of the dynamic model uses.

The target is the 5-95% RATIO of antibody fold-rise, not its median: the
median is what the point model was already calibrated on, and what is being
added here is the width.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import dataio                                                 # noqa: E402
import population as POP                                      # noqa: E402
from wetlab_validation import VACCINE_AG, per_subject, split_subjects  # noqa: E402


def observed_spread(subjects, df):
    """5-95% fold-rise ratio per antigen, for one set of subjects."""
    d = df[df.subject_id.isin(subjects)]
    out = {}
    for ag in VACCINE_AG:
        s = pd.DataFrame(per_subject(d, ag))
        if len(s) < 5:
            continue
        f = s.fold_rise.values.astype(float)
        f = f[np.isfinite(f) & (f > 0)]
        if len(f) < 5:
            continue
        lo, hi = np.percentile(f, 5), np.percentile(f, 95)
        out[ag] = {"n": int(len(f)), "p05": float(lo), "p95": float(hi),
                   "ratio": float(hi / max(lo, 1e-9)),
                   "median": float(np.median(f))}
    return out


def model_spread(sigma_prime, n, seed, epitopes):
    tab, _ = POP.run(epitope_csv=epitopes, n=n, seed=seed,
                     sigma_prime=sigma_prime,
                     platform="protein", adjuvant="alum", days=240)
    f = tab.fold_rise.values.astype(float)
    f = f[np.isfinite(f) & (f > 0)]
    if len(f) < 5:
        return None
    lo, hi = np.percentile(f, 5), np.percentile(f, 95)
    return {"p05": float(lo), "p95": float(hi),
            "ratio": float(hi / max(lo, 1e-9)),
            "median": float(np.median(f))}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=120)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--grid", default="0,0.4,0.7,0.9,1.0,1.1,1.3")
    ap.add_argument("--epitopes", default=str(HERE / "results" / "demo_epitopes.csv"))
    a = ap.parse_args()

    df = dataio.read("cmipb_ab_titer")
    train, test = split_subjects(df, seed=0)
    obs_tr = observed_spread(train, df)
    obs_te = observed_spread(test, df)
    target = float(np.median([v["ratio"] for v in obs_tr.values()]))
    print(f"TRAINING subjects: 5-95% fold-rise ratio per antigen")
    for ag, v in obs_tr.items():
        print(f"  {ag:9s} n={v['n']:3d}  {v['p05']:6.2f} to {v['p95']:7.2f}"
              f"   = {v['ratio']:6.1f}x")
    print(f"  target (median across antigens): {target:.1f}x\n")

    rows = []
    for sigma in [float(x) for x in a.grid.split(",")]:
        m = model_spread(sigma, a.n, a.seed, a.epitopes)
        if m is None:
            continue
        err = abs(np.log(m["ratio"]) - np.log(target))
        rows.append({"sigma_prime": sigma, **m, "log_err": err})
        print(f"  sigma_prime {sigma:4.2f}  model {m['p05']:6.2f} to {m['p95']:8.2f}"
              f" = {m['ratio']:6.1f}x   median {m['median']:5.2f}"
              f"   |log err| {err:.3f}", flush=True)

    best = min(rows, key=lambda r: r["log_err"])
    print(f"\n  best sigma_prime on TRAINING subjects: {best['sigma_prime']:.2f} "
          f"({best['ratio']:.1f}x against a target of {target:.1f}x)")

    # held-out
    target_te = float(np.median([v["ratio"] for v in obs_te.values()]))
    m = model_spread(best["sigma_prime"], a.n, a.seed + 99, a.epitopes)
    print(f"\n  HELD-OUT subjects: observed {target_te:.1f}x, "
          f"model {m['ratio']:.1f}x")
    inside = [ag for ag, v in obs_te.items()
              if v["p05"] <= m["median"] <= v["p95"]]
    print(f"  model median fold-rise {m['median']:.2f} lies inside the "
          f"observed 5-95% band for {len(inside)}/{len(obs_te)} antigens")

    out = {"target_train": target, "target_test": target_te,
           "best_sigma_prime": best["sigma_prime"], "grid": rows,
           "heldout_model": m, "observed_train": obs_tr,
           "observed_test": obs_te}
    (HERE / "results" / "population_fit.json").write_text(json.dumps(out, indent=1))
    print(f"\n  wrote {HERE / 'results' / 'population_fit.json'}")


if __name__ == "__main__":
    main()
