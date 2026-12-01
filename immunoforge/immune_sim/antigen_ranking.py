"""Can the model rank real vaccine antigens by how strongly people respond?

This is the question C-ImmSim is known to fail: its response barely depends
on which antigen you give it. This project already fixed the direction of
that defect (self protein -> zero, foreign -> non-zero, see VALIDATION.md),
but "not insensitive" is weaker than "quantitatively right". So here is the
harder test.

Six antigens sit in the same acellular pertussis / Td booster that CMI-PB
subjects received, and the real anti-antigen fold-rises differ sixfold
between them (TT ~1.7x, FIM2/3 ~10.6x). The model is given each antigen's
REAL sequence from UniProt, at an identical dose, and nothing else that
distinguishes them. If predicted response magnitude tracks observed, the
model is reading immunogenicity out of sequence. If it does not, it is not,
and that is worth knowing.

What this test can and cannot show
----------------------------------
Equal dose is deliberate: it isolates epitope content from formulation.
Real vaccines do NOT give these antigens at equal dose (PT and FHA are
typically 8 ug, PRN 2.5 ug, FIM 5 ug), and fold-rise also depends on
pre-existing titre, which differs per antigen because of prior exposure and
prior doses. So a correlation here is evidence that epitope content explains
part of the ordering, not that the model captures everything that sets it.
A null result would be evidence that sequence alone does not carry it.

n = 6 antigens. That is small, so the p value is an EXACT permutation test
over all 720 orderings rather than an asymptotic approximation, and the
result is reported as the ordering it is, not as a precise coefficient.
"""
import argparse, itertools, json, sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import dataio                                                 # noqa: E402
import population as POP                                      # noqa: E402
import predict as PR                                          # noqa: E402
from wetlab_validation import per_subject, split_subjects      # noqa: E402

AG_DIR = HERE / "data" / "vaccine_antigens"
RESULTS = HERE / "results"


def read_fasta(path):
    """Every chain in the file, concatenated per record."""
    recs, name, buf = [], None, []
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            if name is not None:
                recs.append((name, "".join(buf)))
            name, buf = line[1:], []
        elif line.strip():
            buf.append(line.strip())
    if name is not None:
        recs.append((name, "".join(buf)))
    return recs


def observed(df, subjects):
    """Median fold-rise per antigen among the given subjects."""
    d = df[df.subject_id.isin(subjects)]
    out = {}
    for ag in sorted(set(df.antigen) & set(json.loads(
            (AG_DIR / "manifest.json").read_text()))):
        s = pd.DataFrame(per_subject(d, ag))
        if len(s) < 5:
            continue
        f = s.fold_rise.values.astype(float)
        f = f[np.isfinite(f) & (f > 0)]
        if len(f) < 5:
            continue
        out[ag] = {"n": int(len(f)), "median": float(np.median(f)),
                   "p05": float(np.percentile(f, 5)),
                   "p95": float(np.percentile(f, 95))}
    return out


def spearman(a, b):
    ra = pd.Series(a).rank().values
    rb = pd.Series(b).rank().values
    ra = ra - ra.mean(); rb = rb - rb.mean()
    den = np.sqrt((ra ** 2).sum() * (rb ** 2).sum())
    return float((ra * rb).sum() / den) if den else float("nan")


def exact_p(a, b):
    """Two-sided exact permutation p over every ordering of b.

    With n=6 there are 720 permutations, so the null distribution is
    enumerated rather than approximated. No normality, no large-n limit.
    """
    obs = spearman(a, b)
    perms = list(itertools.permutations(range(len(b))))
    null = [spearman(a, [b[i] for i in pm]) for pm in perms]
    hits = sum(1 for v in null if abs(v) >= abs(obs) - 1e-12)
    return obs, hits / len(perms), len(perms)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=120,
                    help="virtual subjects per antigen")
    ap.add_argument("--dose", type=float, default=10.0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--seeds", default="",
                    help="extra seeds, comma separated. The protein scans are "
                         "reused, so only the virtual-subject sampling is "
                         "repeated. A headline null result should not depend "
                         "on one draw.")
    ap.add_argument("--out", default=str(RESULTS / "antigen_ranking.csv"))
    a = ap.parse_args()

    man = json.loads((AG_DIR / "manifest.json").read_text())
    df = dataio.read("cmipb_ab_titer")
    _train, test = split_subjects(df, seed=0)        # same split as the fit
    obs = observed(df, test)
    if len(obs) < 4:
        raise ValueError(f"only {len(obs)} antigens have held-out data; "
                         "need at least 4 to rank")

    seeds = [a.seed] + [int(t) for t in a.seeds.split(",") if t.strip()]
    models = PR.load_models()
    rows = []
    for ag in [k for k in man if k in obs]:
        seqs = read_fasta(AG_DIR / man[ag]["file"])
        tabs = []
        for _h, sq in seqs:
            t = PR.scan(sq, models)
            tabs.append(t[t.call != "non-binder"])
        table = pd.concat(tabs, ignore_index=True)
        if table.empty:
            print(f"  {ag}: no predicted binders at all")
            continue
        tmp = RESULTS / f"_ranking_{ag.replace('/', '')}.csv"
        table.to_csv(tmp, index=False)
        # Identical dose, platform and adjuvant for every antigen: the ONLY
        # thing that differs between these runs is the protein sequence.
        per_seed = {}
        for sd in seeds:
            tab, _summary = POP.run(epitope_csv=str(tmp), n=a.n, seed=sd,
                                    platform="protein", adjuvant="alum",
                                    dose_ug=a.dose, days=240)
            fv = tab.fold_rise.values.astype(float)
            fv = fv[np.isfinite(fv) & (fv > 0)]
            per_seed[sd] = float(np.median(fv)) if len(fv) else np.nan
            if sd == a.seed:
                f = fv
        tmp.unlink(missing_ok=True)
        rows.append({
            "antigen": ag,
            "aa": man[ag]["total_aa"], "chains": man[ag]["n_chains"],
            "n_epitopes": int(len(table)),
            "epitopes_per_100aa": round(100 * len(table) / man[ag]["total_aa"], 2),
            "n_alleles": int(table.allele.nunique()),
            "model_median_fold": float(np.median(f)) if len(f) else np.nan,
            **{f"model_median_fold_seed{sd}": per_seed[sd] for sd in seeds},
            "model_responders": int(len(f)),
            "obs_median_fold": obs[ag]["median"],
            "obs_n": obs[ag]["n"],
        })
        r = rows[-1]
        print(f"  {ag:8s} {r['aa']:5d} aa  {r['n_epitopes']:5d} epitopes "
              f"({r['epitopes_per_100aa']:5.2f}/100aa)   model "
              f"{r['model_median_fold']:6.2f}x   observed "
              f"{r['obs_median_fold']:6.2f}x")

    out = pd.DataFrame(rows)
    if len(out) < 4:
        raise ValueError("too few antigens produced a run to correlate")
    out = out.sort_values("obs_median_fold", ascending=False).reset_index(drop=True)
    out.round(4).to_csv(a.out, index=False)

    print("\n" + "=" * 74)
    print("  Does predicted response magnitude track the real one?")
    print("=" * 74)
    print(f"  {len(out)} antigens, real sequences, identical {a.dose:.0f} ug "
          f"dose, {a.n} virtual subjects each")
    print(f"  {'antigen':9s} {'observed':>9s} {'predicted':>10s} "
          f"{'epitopes/100aa':>15s}")
    for r in out.itertuples():
        print(f"  {r.antigen:9s} {r.obs_median_fold:8.2f}x "
              f"{r.model_median_fold:9.2f}x {r.epitopes_per_100aa:15.2f}")

    res = {}
    for label, col in (("predicted fold-rise", "model_median_fold"),
                       ("epitope density", "epitopes_per_100aa"),
                       ("raw epitope count", "n_epitopes")):
        rho, p, npm = exact_p(out.obs_median_fold.tolist(), out[col].tolist())
        res[col] = {"spearman": rho, "p_exact": p, "permutations": npm}
        print(f"\n  observed vs {label}")
        print(f"    Spearman rho {rho:+.3f}   exact p {p:.4f} "
              f"({npm} permutations)")

    if len(seeds) > 1:
        print(f"\n  Seed robustness ({len(seeds)} independent subject draws, "
              f"same scans)")
        rhos = []
        for sd in seeds:
            col = f"model_median_fold_seed{sd}"
            if col not in out.columns:
                continue
            r2, p2, _n2 = exact_p(out.obs_median_fold.tolist(),
                                  out[col].tolist())
            rhos.append(r2)
            print(f"    seed {sd:<4d} rho {r2:+.3f}   exact p {p2:.4f}")
        if rhos:
            print(f"    across seeds: rho {min(rhos):+.3f} to {max(rhos):+.3f}"
                  f"  (median {float(np.median(rhos)):+.3f})")
            res["seed_robustness"] = {"rhos": rhos,
                                      "min": float(min(rhos)),
                                      "max": float(max(rhos)),
                                      "median": float(np.median(rhos))}
            if max(rhos) < 0.5:
                print("    No draw produces a meaningful positive "
                      "correlation, so the null\n    result is not an "
                      "artefact of one sample.")

    rho = res["model_median_fold"]["spearman"]
    p = res["model_median_fold"]["p_exact"]
    print("\n  Verdict")
    if p < 0.05 and rho > 0:
        print("    The model ranks these antigens in the right order, and with "
              "n=6 that\n    ordering is unlikely by chance. Epitope content "
              "carries real signal\n    about relative immunogenicity.")
    elif rho > 0.4:
        print(f"    The ordering leans the right way (rho {rho:+.2f}) but with "
              f"n=6 it is not\n    distinguishable from chance (p {p:.2f}). "
              "Suggestive, not evidence.")
    else:
        print(f"    The model does NOT rank these antigens by observed "
              f"response (rho {rho:+.2f},\n    p {p:.2f}). Predicted magnitude "
              "should not be read as relative\n    immunogenicity between "
              "different antigens.")
    print("\n  Equal dose by design, so this isolates epitope content. Real")
    print("  vaccines dose these antigens differently and fold-rise also "
          "depends")
    print("  on pre-existing titre, so this is one factor, not the whole of it.")

    (RESULTS / "antigen_ranking.json").write_text(json.dumps(
        {"n_antigens": int(len(out)), "dose_ug": a.dose, "n_subjects": a.n,
         "correlations": res,
         "table": out.round(4).to_dict(orient="records")}, indent=2))
    print(f"\n  wrote {a.out} and results/antigen_ranking.json\n")


if __name__ == "__main__":
    main()
