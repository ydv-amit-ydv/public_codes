"""Does training on eluted ligands fix zero-shot allele transfer for class I?

The problem this attacks
------------------------
The class I model is trained on affinity measurements covering 9 alleles. On
an allele it has never seen, PPV@1% falls from 0.835 to 0.125. That gap is
the single biggest limit on using this tool for a person whose HLA type is
not one of the nine. MHC pseudo-sequence encoding was tried and improved
ROC-AUC without improving PPV@1% (see VALIDATION.md).

The other standard route, and NetMHCpan 4.x's headline advance, is to train
on mass-spectrometry eluted ligands alongside affinity. For class I this
project holds 755,074 eluted rows over 32 alleles against 45,971 affinity
rows over 9 -- more than three times the allele coverage. It has never been
tested here for class I. It WAS tested for class II and failed (median
-0.022, better in 2 of 8), but class II had 11 alleles and a swamping
problem, so the class I case is a different question.

Why this needs its own script
-----------------------------
The eluted set is the validation benchmark. Train on it naively and every
benchmark allele becomes a trained allele, the coverage stratification that
makes the result meaningful collapses, and the headline number goes up for
the wrong reason.

So the alleles are partitioned. HELD-OUT alleles contribute NOTHING to
training -- not their affinity rows (they have none), not their eluted rows,
and not their peptides, which are stripped from the training eluted set as
well because a peptide can appear under several alleles. Both models are
then scored on exactly those held-out alleles. That isolates transfer: any
gain is the model generalising from other alleles, not recalling this one.

Two models, same folds, same seed, one difference:
  baseline    affinity only (what ships)
  + eluted    affinity + eluted ligands from the NON-held-out alleles
"""
import argparse, json, sys, warnings
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import dataio                                                 # noqa: E402
from model_pan import (EL_WEIGHT, MAX_LEN, MIN_LEN, BINDER_NM,  # noqa: E402
                       PanEnsemble, SEED, inv_log50k, load_eluted,
                       load_wide, split_by_peptide)
from stats import auc_ci_delong, delong_test, fmt_p           # noqa: E402

RESULTS = HERE / "results"
warnings.filterwarnings("ignore")


def ppv_at(y, p, frac):
    k = max(1, int(round(len(p) * frac)))
    idx = np.argsort(p)[::-1][:k]
    return float(np.mean(y[idx])), k


def eluted_frame(mhc_class):
    el = dataio.read("eluted_ligands")
    return el[(el.mhc_class == mhc_class)
              & (el.length >= MIN_LEN[mhc_class])
              & (el.length <= MAX_LEN[mhc_class])].copy()


def pick_holdout(el, affinity_alleles, n_holdout, seed):
    """Alleles with eluted data, no affinity data, and enough ligands.

    Human alleles only: the set also carries mouse H2 alleles, and a model
    trained on human HLA cannot be asked to transfer across species in the
    same breath as across alleles.
    """
    cand = []
    for a, g in el.groupby("allele"):
        if a in affinity_alleles or not a.startswith("HLA-"):
            continue
        if "*" not in a:                      # "HLA-B40", a serotype not an allele
            continue
        if int((g.label == 1).sum()) >= 150:
            cand.append((a, int((g.label == 1).sum())))
    cand.sort(key=lambda t: -t[1])
    rng = np.random.default_rng(seed)
    # Spread the choice across the candidate list rather than taking the
    # biggest: the largest sets are concentrated in a few loci.
    idx = rng.choice(len(cand), size=min(n_holdout, len(cand)), replace=False)
    return sorted(cand[i][0] for i in idx), cand


def train(mclass, tr, te, el_rows, alleles, realign, encoding, quick):
    peps, ys = tr.peptide.values, tr.y.values
    als, sw = tr.allele.values, np.ones(len(tr))
    if el_rows is not None and len(el_rows):
        peps = np.concatenate([peps, el_rows.peptide.values])
        ys = np.concatenate([ys, el_rows.y.values])
        als = np.concatenate([als, el_rows.allele.values])
        sw = np.concatenate([sw, el_rows.w.values])
        alleles = sorted(set(alleles) | set(el_rows.allele.unique()))
    ens = PanEnsemble(alleles, realign=realign, quick=quick, encoding=encoding)
    ens.fit(peps, ys, als, sw=sw)
    return ens


def score(ens, el, allele):
    g = el[el.allele == allele]
    y = g.label.values.astype(int)
    p = ens.predict(g.peptide.values, np.array([allele] * len(g)))
    return y, np.asarray(p, dtype=float)



def shuffled_allele_auc(ens, el, allele, others, seed=0):
    """AUC when the peptides are scored under the WRONG allele.

    This is the control that decides what the gain actually is. Eluted
    training can teach two different things: allele-specific binding, or the
    allele-INDEPENDENT signature of a presented peptide (length, terminal
    residues, proteasome preferences) which separates real ligands from
    random decoys whatever the allele. The benchmark's decoys are random
    unobserved peptides, so the second alone would raise every number here
    without the model knowing anything new about this allele.

    Scoring under a wrong allele keeps the peptides and destroys the allele
    information. A model that genuinely learned allele specificity should
    lose much more than one that learned a generic presentation signature,
    so it is the GAP (correct minus shuffled) that is informative, not either
    number on its own.
    """
    g = el[el.allele == allele]
    if not others:
        return float("nan")
    rng = np.random.default_rng(seed)
    wrong = rng.choice(others, size=len(g), replace=True)
    y = g.label.values.astype(int)
    p = ens.predict(g.peptide.values, wrong)
    if y.sum() == 0 or y.sum() == len(y):
        return float("nan")
    return float(roc_auc_score(y, np.asarray(p, dtype=float)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--classes", default="I")
    ap.add_argument("--holdout", type=int, default=8,
                    help="alleles held out of BOTH assays")
    ap.add_argument("--realign", type=int, default=4)
    ap.add_argument("--encoding", default="hierarchy")
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()

    out_rows, summary = [], {}
    for mclass in a.classes.split(","):
        df = load_wide(mclass)
        if df.empty:
            print(f"class {mclass}: no affinity data")
            continue
        aff_alleles = sorted(df.allele.unique())
        tr, te = split_by_peptide(df)
        el = eluted_frame(mclass)

        hold, cand = pick_holdout(el, set(aff_alleles), a.holdout, a.seed)
        if len(hold) < 3:
            print(f"class {mclass}: only {len(hold)} usable held-out alleles")
            continue

        print("\n" + "=" * 78)
        print(f"  class {mclass}: do eluted ligands improve an allele the "
              f"model has never seen?")
        print("=" * 78)
        print(f"  affinity alleles (trained):  {len(aff_alleles)}")
        print(f"  candidate transfer alleles:  {len(cand)} "
              f"(human, >=150 ligands, no affinity data)")
        print(f"  HELD OUT of both assays:     {', '.join(hold)}")

        # Everything the held-out alleles touch is removed from training:
        # their own rows, and their peptides wherever else they appear.
        hold_peps = set(el[el.allele.isin(hold)].peptide)
        el_train_src = load_eluted(mclass,
                                   exclude_peptides=set(te.peptide) | hold_peps,
                                   seed=SEED)
        if el_train_src is not None:
            el_train_src = el_train_src[~el_train_src.allele.isin(hold)]
        n_el = 0 if el_train_src is None else len(el_train_src)
        n_al = 0 if el_train_src is None else el_train_src.allele.nunique()
        print(f"  eluted rows used for training: {n_el:,} over {n_al} alleles "
              f"(weight {EL_WEIGHT})")
        print(f"  held-out peptides stripped from training: {len(hold_peps):,}")

        base = train(mclass, tr, te, None, aff_alleles,
                     a.realign, a.encoding, a.quick)
        trt = train(mclass, tr, te, el_train_src, aff_alleles,
                    a.realign, a.encoding, a.quick)

        print(f"\n  {'allele':14s} {'n':>8s} {'lig':>6s} "
              f"{'AUC base':>9s} {'AUC +el':>8s} {'d':>7s} {'p':>9s} | "
              f"{'PPV base':>9s} {'PPV +el':>8s} {'d':>7s}")
        for al in hold:
            y, pb = score(base, el, al)
            _y, pt = score(trt, el, al)
            if y.sum() == 0 or y.sum() == len(y):
                continue
            ab = roc_auc_score(y, pb)
            at = roc_auc_score(y, pt)
            _ab2, _at2, _dd, pv = delong_test(y, pb, pt)
            vb, _k = ppv_at(y, pb, 0.01)
            vt, _k = ppv_at(y, pt, 0.01)
            wrong_pool = [x for x in aff_alleles if x != al]
            sb = shuffled_allele_auc(base, el, al, wrong_pool, a.seed)
            st = shuffled_allele_auc(trt, el, al, wrong_pool, a.seed)
            out_rows.append({
                "mhc_class": mclass, "allele": al, "n": int(len(y)),
                "n_ligands": int(y.sum()),
                "auc_base": round(float(ab), 4), "auc_eluted": round(float(at), 4),
                "auc_diff": round(float(at - ab), 4), "p_delong": float(pv),
                "ppv1_base": round(vb, 4), "ppv1_eluted": round(vt, 4),
                "ppv1_diff": round(vt - vb, 4),
                "pr_base": round(float(average_precision_score(y, pb)), 4),
                "pr_eluted": round(float(average_precision_score(y, pt)), 4),
                "auc_base_shuffled": round(sb, 4),
                "auc_eluted_shuffled": round(st, 4),
                "allele_gap_base": round(float(ab) - sb, 4),
                "allele_gap_eluted": round(float(at) - st, 4),
            })
            r = out_rows[-1]
            print(f"  {al:14s} {r['n']:8,d} {r['n_ligands']:6,d} "
                  f"{ab:9.3f} {at:8.3f} {at-ab:+7.3f} {fmt_p(pv):>9s} | "
                  f"{vb:9.3f} {vt:8.3f} {vt-vb:+7.3f}")

        sub = [r for r in out_rows if r["mhc_class"] == mclass]
        if not sub:
            continue
        d_auc = [r["auc_diff"] for r in sub]
        d_ppv = [r["ppv1_diff"] for r in sub]
        better_auc = sum(1 for v in d_auc if v > 0)
        better_ppv = sum(1 for v in d_ppv if v > 0)
        print(f"\n  across {len(sub)} unseen alleles")
        print(f"    ROC-AUC  median {float(np.median(d_auc)):+.3f}   "
              f"better in {better_auc}/{len(sub)}")
        print(f"    PPV@1%   median {float(np.median(d_ppv)):+.3f}   "
              f"better in {better_ppv}/{len(sub)}")
        gb = [r["allele_gap_base"] for r in sub if np.isfinite(r["allele_gap_base"])]
        gt = [r["allele_gap_eluted"] for r in sub if np.isfinite(r["allele_gap_eluted"])]
        print("\n  CONTROL: how much of that is allele-specific?")
        print("    Scoring the same peptides under a WRONG allele destroys the")
        print("    allele information and keeps everything else. The gap is "
              "what the")
        print("    model actually knows about THIS allele.")
        if gb and gt:
            print(f"    allele gap (correct - wrong AUC)   baseline "
                  f"{float(np.median(gb)):+.3f}   + eluted "
                  f"{float(np.median(gt)):+.3f}")
            if float(np.median(gt)) > float(np.median(gb)) + 0.02:
                print("    The gap WIDENS, so the model learned genuine "
                      "allele specificity,\n    not just what a presented "
                      "peptide looks like in general.")
            elif float(np.median(gt)) < float(np.median(gb)) - 0.02:
                print("    The gap NARROWS: the gain is allele-INDEPENDENT "
                      "presentation signal.\n    The benchmark improves; "
                      "allele-specific knowledge does not.")
            else:
                print("    The gap is unchanged, so the gain is mostly "
                      "allele-independent\n    presentation signal rather "
                      "than new allele specificity.")

        # Does it damage the alleles the model was already good at? The
        # affinity test set is peptide-disjoint and a different assay, so it
        # is the clean place to ask.
        yte = (inv_log50k(te.y.values) < BINDER_NM).astype(int)
        pb_te = base.predict(te.peptide.values, te.allele.values)
        pt_te = trt.predict(te.peptide.values, te.allele.values)
        ab_te, _ci = auc_ci_delong(yte, pb_te)
        at_te, _ci = auc_ci_delong(yte, pt_te)
        _x, _y2, _d, p_te = delong_test(yte, pb_te, pt_te)
        print(f"\n  Held-out AFFINITY test set ({len(te):,} peptides, "
              f"{len(aff_alleles)} trained alleles)")
        print(f"    ROC-AUC  baseline {float(ab_te):.3f}  -> + eluted "
              f"{float(at_te):.3f}   diff {float(at_te-ab_te):+.3f}  "
              f"p {fmt_p(p_te)}")
        if float(at_te) < float(ab_te) - 0.01:
            print("    It COSTS accuracy where the model was already trained.")
        else:
            print("    No loss where the model was already trained.")

        summary[mclass] = {
            "affinity_test_auc_base": round(float(ab_te), 4),
            "affinity_test_auc_eluted": round(float(at_te), 4),
            "affinity_test_p": float(p_te),
            "median_allele_gap_base": float(np.median(gb)) if gb else None,
            "median_allele_gap_eluted": float(np.median(gt)) if gt else None,
            "held_out_alleles": hold, "n_eluted_train": n_el,
            "n_eluted_train_alleles": n_al,
            "median_auc_diff": float(np.median(d_auc)),
            "median_ppv1_diff": float(np.median(d_ppv)),
            "better_auc": better_auc, "better_ppv": better_ppv,
            "n_alleles": len(sub),
        }
        print("\n  Verdict")
        if np.median(d_ppv) > 0.02 and better_ppv > len(sub) / 2:
            print("    Eluted-ligand training improves the top 1% on alleles "
                  "it never saw.\n    This is worth shipping -- re-run the "
                  "full benchmark before deciding.")
        elif np.median(d_auc) > 0.02 and np.median(d_ppv) <= 0.02:
            print("    Better ordering, no better shortlist -- the same "
                  "trade pseudo-sequences\n    made. PPV@1% is the metric "
                  "that matters, so not shippable as-is.")
        else:
            print("    No improvement on unseen alleles. Zero-shot transfer "
                  "is not fixed by\n    adding the second assay either.")

    if out_rows:
        pd.DataFrame(out_rows).to_csv(RESULTS / "eluted_transfer.csv",
                                      index=False)
        (RESULTS / "eluted_transfer.json").write_text(json.dumps(
            {"summary": summary, "rows": out_rows,
             "encoding": a.encoding, "holdout": a.holdout,
             "el_weight": EL_WEIGHT}, indent=2))
        print(f"\n  wrote {RESULTS / 'eluted_transfer.csv'} and "
              f"eluted_transfer.json")
        print("  Nothing promoted. model_pan.py --eluted still defaults to "
              "none.\n")


if __name__ == "__main__":
    main()
