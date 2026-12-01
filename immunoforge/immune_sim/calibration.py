"""Is the prediction band calibrated?

A 5-95% band claims to contain 90% of subjects. That claim is testable and
almost never tested, so this does it: run the population model, take its
5-95% fold-rise band, and count what fraction of REAL held-out CMI-PB
subjects fall inside it.

Fold-rise is a ratio (post-boost over pre-boost), so it is comparable to
data even though the model's antibody is in arbitrary units. The same is not
true of absolute titre, which is why that is not tested here.

Three numbers come out of this, and they mean different things:

  coverage    fraction of real subjects inside the band. 0.90 is the claim.
              Below 0.90 the band is too narrow and oversells precision.
              Well above 0.90 it is too wide and undersells.
  width       the band's own 95/5 ratio, against the observed one. A band
              can hit 90% coverage by being enormous; width says whether it
              did so honestly.
  median      model median against observed median, which is the separate
              question of whether the centre is right.

Training antigens are reported too, but only the HELD-OUT line is evidence.
"""
import argparse, json, sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import dataio                                                 # noqa: E402
import population as POP                                      # noqa: E402
from wetlab_validation import VACCINE_AG, per_subject, split_subjects  # noqa: E402

RESULTS = HERE / "results"


def model_band(n, seed, epitopes, sigma_prime):
    tab, _ = POP.run(epitope_csv=epitopes, n=n, seed=seed,
                     sigma_prime=sigma_prime, platform="protein",
                     adjuvant="alum", days=240)
    f = tab.fold_rise.values.astype(float)
    f = f[np.isfinite(f) & (f > 0)]
    if len(f) < 20:
        raise ValueError(f"only {len(f)} subjects produced a fold-rise; "
                         "cannot form a band")
    return {"p05": float(np.percentile(f, 5)),
            "p50": float(np.median(f)),
            "p95": float(np.percentile(f, 95)),
            "n": int(len(f))}


def coverage(band, subjects, df):
    """Per-antigen coverage of the model band over real subjects."""
    d = df[df.subject_id.isin(subjects)]
    rows = []
    for ag in VACCINE_AG:
        s = pd.DataFrame(per_subject(d, ag))
        if len(s) < 5:
            continue
        f = s.fold_rise.values.astype(float)
        f = f[np.isfinite(f) & (f > 0)]
        if len(f) < 5:
            continue
        inside = int(((f >= band["p05"]) & (f <= band["p95"])).sum())
        rows.append({
            "antigen": ag, "n": int(len(f)),
            "inside": inside, "coverage": inside / len(f),
            "obs_p05": float(np.percentile(f, 5)),
            "obs_median": float(np.median(f)),
            "obs_p95": float(np.percentile(f, 95)),
            "obs_width": float(np.percentile(f, 95) / max(np.percentile(f, 5), 1e-9)),
        })
    return pd.DataFrame(rows)



def inflate(band, k):
    """Widen the band multiplicatively about its median.

    Working in log space keeps the band positive and keeps the median fixed:
    only the distance to each edge is scaled. k=1 is the raw model band.
    """
    c = np.log(max(band["p50"], 1e-9))
    lo = np.log(max(band["p05"], 1e-9))
    hi = np.log(max(band["p95"], 1e-9))
    return {"p05": float(np.exp(c + k * (lo - c))),
            "p50": band["p50"],
            "p95": float(np.exp(c + k * (hi - c))),
            "n": band["n"]}


def pooled_coverage(band, subjects, df):
    cov = coverage(band, subjects, df)
    if cov.empty:
        return float("nan")
    return float(cov.inside.sum() / max(cov.n.sum(), 1))


def fit_inflation(band, train, df, target=0.90):
    """Smallest k whose TRAINING coverage reaches the nominal 90%.

    Fitted on training subjects only. Held-out coverage is then a real test
    of it, exactly as sigma_prime was fitted and tested in fit_population.
    """
    ks = np.arange(1.0, 4.01, 0.05)
    best = None
    for k in ks:
        c = pooled_coverage(inflate(band, k), train, df)
        if best is None or abs(c - target) < abs(best[1] - target):
            best = (float(k), c)
        if c >= target:
            return float(k), c
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=300)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--epitopes", default=str(RESULTS / "demo_epitopes.csv"))
    ap.add_argument("--sigma-prime", type=float, default=POP.SIGMA_PRIME)
    ap.add_argument("--out", default=str(RESULTS / "band_calibration.csv"))
    a = ap.parse_args()

    df = dataio.read("cmipb_ab_titer")
    train, test = split_subjects(df, seed=0)     # the SAME split as the fit
    band = model_band(a.n, a.seed, a.epitopes, a.sigma_prime)
    width = band["p95"] / max(band["p05"], 1e-9)

    print("\n" + "=" * 74)
    print("  Is the 5-95% prediction band calibrated?")
    print("=" * 74)
    print(f"  model band from {band['n']} virtual subjects, "
          f"sigma_prime={a.sigma_prime}")
    print(f"  fold-rise  p05 {band['p05']:.2f}   median {band['p50']:.2f}"
          f"   p95 {band['p95']:.2f}   width {width:.1f}x")
    print("\n  A 5-95% band claims 90% coverage. Only the held-out block is "
          "evidence.")

    out = []
    for name, subs in (("training", train), ("HELD-OUT", test)):
        cov = coverage(band, subs, df)
        if cov.empty:
            print(f"\n  {name}: no antigen had enough subjects")
            continue
        cov["block"] = name
        out.append(cov)
        tot_in, tot_n = int(cov.inside.sum()), int(cov.n.sum())
        print(f"\n  {name} subjects")
        print(f"    {'antigen':24s} {'n':>4s} {'inside':>7s} {'cover':>7s}"
              f" {'obs median':>11s} {'obs width':>10s}")
        for r in cov.itertuples():
            print(f"    {r.antigen:24s} {r.n:4d} {r.inside:7d} "
                  f"{r.coverage:7.2f} {r.obs_median:11.2f} {r.obs_width:9.1f}x")
        print(f"    {'POOLED':24s} {tot_n:4d} {tot_in:7d} "
              f"{tot_in/max(tot_n,1):7.2f}")

    if out:
        full = pd.concat(out, ignore_index=True)
        full.round(4).to_csv(a.out, index=False)
        print(f"\n  wrote {a.out}")

        held = full[full.block == "HELD-OUT"]
        if len(held):
            c = held.inside.sum() / max(held.n.sum(), 1)
            print("\n  Verdict on the held-out block")
            if c < 0.75:
                print(f"    Coverage {c:.0%} against a claimed 90%. The band is "
                      "TOO NARROW -\n    it oversells how precisely the response "
                      "can be predicted.")
            elif c > 0.97:
                print(f"    Coverage {c:.0%} against a claimed 90%. The band is "
                      "TOO WIDE -\n    it contains almost everyone and so says "
                      "little.")
            else:
                print(f"    Coverage {c:.0%} against a claimed 90%. The band is "
                      "about right.")
            print(f"    Model band width {width:.1f}x against observed "
                  f"{held.obs_width.median():.1f}x (median antigen).")
        # --- empirical widening, fitted on training, tested held-out ---
        k, ktr = fit_inflation(band, train, df)
        wide = inflate(band, k)
        kte = pooled_coverage(wide, test, df)
        print("\n  Empirical widening")
        print("    The nominal 5-95% band is not a confidence interval: it "
              "reaches its")
        print("    claimed coverage only if the model's spread matches "
              "reality, and it")
        print("    does not. So a widening factor is fitted on the TRAINING "
              "subjects")
        print("    and then tested on the held-out ones.")
        print(f"    k = {k:.2f}  ->  band {wide['p05']:.2f} to "
              f"{wide['p95']:.2f}  (width {wide['p95']/max(wide['p05'],1e-9):.1f}x)")
        print(f"    coverage: training {ktr:.0%}   HELD-OUT {kte:.0%}")
        if kte >= 0.85:
            print("    The widened band holds up out of sample. This is the "
                  "one to quote.")
        else:
            print("    The widened band does NOT hold up out of sample; "
                  "widening alone\n    cannot fix it.")
        cal = {"sigma_prime": a.sigma_prime, "n": a.n,
               "raw": band, "raw_coverage_heldout": float(held.inside.sum()
                                                          / max(held.n.sum(), 1)),
               "k": k, "widened": wide,
               "coverage_train": ktr, "coverage_heldout": kte,
               "nominal": 0.90}
        (RESULTS / "band_calibration.json").write_text(json.dumps(cal, indent=2))
        print(f"    wrote {RESULTS / 'band_calibration.json'}")

    print("\n  Caveat: this tests the band on fold-rise only, the one quantity")
    print("  with a real held-out comparison. The bands drawn on the other")
    print("  panels come from the same subject variation but have no data to")
    print("  be checked against, so they are untested there.\n")


if __name__ == "__main__":
    main()
