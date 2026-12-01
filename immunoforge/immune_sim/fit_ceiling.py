"""Can the model reproduce the measured ceiling on boosting at all?

Humans show slope b = 0.326 for log(peak) on log(baseline): ten times the
starting antibody buys about twice the peak. The model gives b = 0.157 --
its peak is too INSENSITIVE to what a subject brought to the boost.

Antibody epitope masking was the obvious mechanism and it is the wrong one:
it suppresses the peak most in exactly the subjects who start highest, so it
pushes b DOWN (0.157 -> 0.076 across the whole grid, see fit_masking.py).
The model needs the opposite: more reward for prior immunity.

This scans the parameters that could supply it, one at a time, and reports
b together with the targets the model is ALREADY validated against. A change
that fixes b while wrecking the fold-rise magnitude is not an improvement,
so both are printed side by side and nothing is promoted automatically.
"""
import argparse, json, sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import population as POP                                      # noqa: E402
from fit_masking import observed_b                            # noqa: E402
import dataio                                                 # noqa: E402
from wetlab_validation import split_subjects                   # noqa: E402

RESULTS = HERE / "results"


def run_one(params, overrides, n, seed, epitopes):
    p = dict(params)
    p.update(overrides)
    tab, _s = POP.run(epitope_csv=epitopes, n=n, seed=seed, params=p,
                      platform="protein", adjuvant="alum", days=240)
    s = tab[np.isfinite(tab.baseline_IgG) & np.isfinite(tab.peak_post_IgG)
            & (tab.baseline_IgG > 0) & (tab.peak_post_IgG > 0)]
    if len(s) < 20:
        return None
    x, y = np.log(s.baseline_IgG.values), np.log(s.peak_post_IgG.values)
    if x.std() == 0:
        return None
    f = s.fold_rise.values.astype(float)
    f = f[np.isfinite(f) & (f > 0)]
    return {"b": float(np.polyfit(x, y, 1)[0]), "n": int(len(s)),
            "fold_median": float(np.median(f)),
            "fold_width": float(np.percentile(f, 95)
                                / max(np.percentile(f, 5), 1e-9)),
            "peak_day_median": float(np.median(s.peak_day.dropna()))
                               if s.peak_day.notna().any() else np.nan}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=120)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--epitopes", default=str(RESULTS / "demo_epitopes.csv"))
    a = ap.parse_args()

    params = json.loads((HERE / "models" / "calibrated_wetlab.json").read_text())["params"]
    df = dataio.read("cmipb_ab_titer")
    train, test = split_subjects(df, seed=0)
    target = float(np.median(list(observed_b(df, train).values())))
    target_te = float(np.median(list(observed_b(df, test).values())))

    # Each entry: what it does, and why it could plausibly raise b.
    SCANS = [
        ("b_mem_recall", [31.0, 100.0, 300.0, 1000.0],
         "memory B recall: more reward for an existing memory pool"),
        ("f_carry_b", [params.get("f_carry_b", 0.3), 0.6, 1.2, 2.4],
         "B share of lymphocyte carrying capacity: a higher cap stops "
         "every subject hitting the same ceiling"),
        ("b_naive", [1000.0, 300.0, 100.0, 30.0],
         "naive B input: lowering it makes the recall term relatively "
         "more important"),
        ("plasma_diff", [0.6, 1.2, 2.4],
         "plasma differentiation: converts a bigger B pool into more "
         "antibody rather than more B cells"),
    ]

    base = run_one(params, {}, a.n, a.seed, a.epitopes)
    print("\n" + "=" * 78)
    print("  Can any single parameter give the model the human boost ceiling?")
    print("=" * 78)
    print(f"  human b: training {target:.3f}, held-out {target_te:.3f}")
    print(f"  model as shipped: b {base['b']:.3f}   fold median "
          f"{base['fold_median']:.2f}x   fold width {base['fold_width']:.1f}x"
          f"   peak day {base['peak_day_median']:.0f}")
    print("\n  A useful change raises b toward 0.33 WITHOUT moving fold median")
    print("  or peak day away from what the model is already validated on.")

    rows = []
    for name, vals, why in SCANS:
        print(f"\n  {name}  -- {why}")
        print(f"    {'value':>10s} {'b':>7s} {'db':>7s} {'fold med':>9s} "
              f"{'fold width':>11s} {'peak day':>9s}")
        for v in vals:
            r = run_one(params, {name: v}, a.n, a.seed, a.epitopes)
            if r is None:
                print(f"    {v:10.3f}  no usable run")
                continue
            rows.append({"param": name, "value": v, **r})
            print(f"    {v:10.3f} {r['b']:7.3f} {r['b']-base['b']:+7.3f} "
                  f"{r['fold_median']:8.2f}x {r['fold_width']:10.1f}x "
                  f"{r['peak_day_median']:9.0f}")

    out = pd.DataFrame(rows)
    out.round(4).to_csv(RESULTS / "ceiling_scan.csv", index=False)
    best = out.loc[(out.b - target).abs().idxmin()] if len(out) else None
    print("\n  " + "=" * 74)
    if best is None:
        print("  no usable runs")
    else:
        print(f"  closest to the human ceiling: {best['param']} = "
              f"{best['value']:.3f}  ->  b {best['b']:.3f} "
              f"(target {target:.3f})")
        print(f"    fold median {best['fold_median']:.2f}x "
              f"(shipped {base['fold_median']:.2f}x), "
              f"peak day {best['peak_day_median']:.0f} "
              f"(shipped {base['peak_day_median']:.0f})")
        if abs(best["b"] - target) > 0.5 * abs(base["b"] - target):
            print("\n  No single parameter gets close. The flat peak is "
                  "STRUCTURAL, not a\n  parameter value -- see VALIDATION.md.")
    (RESULTS / "ceiling_scan.json").write_text(json.dumps(
        {"target_train": target, "target_heldout": target_te,
         "shipped": base, "scans": rows}, indent=2))
    print(f"\n  wrote {RESULTS / 'ceiling_scan.csv'} and ceiling_scan.json")
    print("  Nothing promoted into models/. Compare, then decide.\n")


if __name__ == "__main__":
    main()
