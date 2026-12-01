"""Fit antibody epitope masking against the measured ceiling on boosting.

The observation this is fitted to
--------------------------------
In CMI-PB, a subject's post-boost PEAK titre rises only sub-proportionally
with their PRE-boost titre. Regressing log(peak) on log(baseline) across
subjects gives a slope b of about 0.33, independently in the training and
held-out blocks. Ten times the starting antibody buys only about twice the
peak.

Two things could produce the strong negative baseline/fold-rise correlation
that is easy to spot in this data, and only one of them is biology:

  * a real ceiling, in which case peak rises with baseline but slowly, so
    0 < b < 1;
  * the arithmetic of fold_rise = peak / baseline with a noisy baseline,
    which alone would give b = 0.

b = 0.33 with bootstrap CIs excluding zero for 4 of 6 antigens says the
ceiling is real and partial. So it is worth modelling, and the model had no
mechanism for it: antibody CLEARED antigen but did not MASK it.

What is fitted
--------------
One parameter, k_ab_mask: the antibody level at which half of the remaining
antigen's epitopes are inaccessible to a BCR. It is fitted to reproduce the
observed b on the TRAINING subjects and then reported on the held-out ones,
the same protocol as sigma_prime in fit_population.py. One parameter, one
target, one held-out test.
"""
import argparse, json, sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import dataio                                                 # noqa: E402
import population as POP                                      # noqa: E402
from wetlab_validation import per_subject, split_subjects      # noqa: E402

RESULTS = HERE / "results"
AGS = ["PT", "PRN", "FHA", "FIM2/3", "DT", "TT"]


def observed_b(df, subjects):
    """Median slope of log(peak) on log(baseline) across subjects."""
    d = df[df.subject_id.isin(subjects)]
    bs = {}
    for ag in AGS:
        s = per_subject(d, ag)
        s = s[np.isfinite(s.fold_rise) & (s.baseline > 0) & (s.peak > 0)]
        if len(s) < 10:
            continue
        x, y = np.log(s.baseline.values), np.log(s.peak.values)
        if x.std() == 0:
            continue
        bs[ag] = float(np.polyfit(x, y, 1)[0])
    return bs


def model_b(k_mask, n, seed, epitopes, params):
    p = dict(params)
    p["k_ab_mask"] = k_mask
    tab, summary = POP.run(epitope_csv=epitopes, n=n, seed=seed, params=p,
                           platform="protein", adjuvant="alum", days=240)
    s = tab[np.isfinite(tab.baseline_IgG) & np.isfinite(tab.peak_post_IgG)
            & (tab.baseline_IgG > 0) & (tab.peak_post_IgG > 0)]
    if len(s) < 20:
        return None
    x, y = np.log(s.baseline_IgG.values), np.log(s.peak_post_IgG.values)
    if x.std() == 0:
        return None
    b = float(np.polyfit(x, y, 1)[0])
    f = s.fold_rise.values.astype(float)
    f = f[np.isfinite(f) & (f > 0)]
    return {"b": b, "n": int(len(s)),
            "fold_median": float(np.median(f)) if len(f) else np.nan,
            "fold_p05": float(np.percentile(f, 5)) if len(f) else np.nan,
            "fold_p95": float(np.percentile(f, 95)) if len(f) else np.nan,
            "fold_width": float(np.percentile(f, 95) / max(np.percentile(f, 5), 1e-9))
                          if len(f) else np.nan}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=150)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--epitopes", default=str(RESULTS / "demo_epitopes.csv"))
    ap.add_argument("--grid", default="inf,20000,8000,4000,2000,1000,500,250,120")
    a = ap.parse_args()

    base = json.loads((HERE / "models" / "calibrated_wetlab.json").read_text())
    params = base["params"]

    df = dataio.read("cmipb_ab_titer")
    train, test = split_subjects(df, seed=0)
    b_tr = observed_b(df, train)
    b_te = observed_b(df, test)
    target = float(np.median(list(b_tr.values())))
    target_te = float(np.median(list(b_te.values())))

    print("\n" + "=" * 74)
    print("  Fitting antibody epitope masking to the measured boost ceiling")
    print("=" * 74)
    print("  slope b of log(peak) on log(baseline), across human subjects")
    print(f"    TRAINING  median b = {target:.3f}   "
          f"{ {k: round(v, 2) for k, v in b_tr.items()} }")
    print(f"    held-out  median b = {target_te:.3f}   "
          f"{ {k: round(v, 2) for k, v in b_te.items()} }")
    print("\n  b = 1 would mean no ceiling at all; b = 0 would mean the peak "
          "does not\n  depend on the starting titre. The model is fitted to "
          "the TRAINING value.")

    ks = [float("inf") if t.strip() == "inf" else float(t)
          for t in a.grid.split(",")]
    rows, best = [], None
    print(f"\n  {'k_ab_mask':>11s} {'model b':>9s} {'|b-target|':>11s} "
          f"{'fold median':>12s} {'fold 5-95 width':>16s}")
    for k in ks:
        r = model_b(k, a.n, a.seed, a.epitopes, params)
        if r is None:
            print(f"  {k:11.0f}  too few subjects produced a boost")
            continue
        err = abs(r["b"] - target)
        rows.append({"k_ab_mask": k, **r, "err": err})
        print(f"  {k:11.0f} {r['b']:9.3f} {err:11.3f} "
              f"{r['fold_median']:12.2f} {r['fold_width']:15.1f}x")
        if best is None or err < best["err"]:
            best = rows[-1]

    if best is None:
        raise ValueError("no grid point produced a usable run")

    k = best["k_ab_mask"]
    print(f"\n  best on training target: k_ab_mask = {k:.0f}  "
          f"(model b {best['b']:.3f} vs target {target:.3f})")
    print(f"  held-out target b = {target_te:.3f}, so the error against "
          f"HELD-OUT data is {abs(best['b'] - target_te):.3f}")

    unmasked = next((r for r in rows if not np.isfinite(r["k_ab_mask"])), None)
    if unmasked:
        print(f"\n  without masking: b = {unmasked['b']:.3f}, fold 5-95 width "
              f"{unmasked['fold_width']:.1f}x")
        print(f"  with masking:    b = {best['b']:.3f}, fold 5-95 width "
              f"{best['fold_width']:.1f}x")
        moved = abs(unmasked["b"] - target) - abs(best["b"] - target)
        if moved > 0.02:
            print(f"  masking moves b {moved:+.3f} CLOSER to the human value.")
        else:
            print("  masking does not move b meaningfully closer; it should "
                  "not be adopted.")

    out = pd.DataFrame(rows)
    out.round(4).to_csv(RESULTS / "masking_fit.csv", index=False)
    (RESULTS / "masking_fit.json").write_text(json.dumps(
        {"target_train": target, "target_heldout": target_te,
         "observed_train": b_tr, "observed_heldout": b_te,
         "best_k_ab_mask": k, "best": {kk: vv for kk, vv in best.items()},
         "unmasked": unmasked, "n_subjects": a.n}, indent=2))
    print(f"\n  wrote {RESULTS / 'masking_fit.csv'} and masking_fit.json")
    print("  NOTE: nothing is promoted into models/ by this script. Compare, "
          "then decide.\n")


if __name__ == "__main__":
    main()
