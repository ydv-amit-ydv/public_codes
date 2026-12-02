# Validation

What is validated, against what data, and how confidently. Read the grades
before the numbers.

## Evidence grades

| Grade | Meaning |
|---|---|
| **A** | Measured wet-lab data, **out-of-sample**. A held-out split or an unseen pathogen. The number is a prediction that could have failed. |
| **B** | Measured wet-lab data, **in-sample**. Real data, but the model saw it while fitting. Shows the model *can* fit, not that it generalises. |
| **C** | **Calibrated to published qualitative findings.** No measured dataset. Tuned until it reproduced the *direction* of literature results. A structured prior. |
| **D** | **Assumption.** Set by judgement. Falsifiable in principle, untested here. |

```bash
python3 scorecard.py --robustness 100
python3 fit_population.py            # between-subject spread, held-out tested
python3 calibration.py --n 300       # does the 5-95% band cover 90%? (it covers 73%)
python3 sensitivity.py               # positive and negative controls
python3 validate_eluted.py           # mass-spec eluted ligands
python3 model_pan.py --classes I --encoding pseudo   # the encoding that did not ship
```

---

## Grade A — tested out-of-sample

### Binding prediction on an unseen pathogen

`external_validation.py` retrains with one organism **entirely removed**, then
predicts its epitopes. This is the real use case: a novel pathogen arrives and
must be ranked by a model that has never seen it.

| | Class I | Class II |
|---|---|---|
| Pathogens | 7 | 6 |
| Test peptides | 10,399 | 6,114 |
| Median ROC-AUC | **0.769** (0.662–0.855) | **0.733** (0.470–0.792) |
| Beats amino-acid-composition baseline (BH-corrected) | **7/7** | **2/6** |
| Above chance (BH-corrected) | 7/7 | 4/6 |
| Median ECE | 0.111 | 0.148 |

**This is the number to quote, not 0.916.** The random-split figure in the
main README (0.916 class I) is optimistic: peptides from the same organism are
compositionally similar and often near-duplicates, so a random split leaks.
Honest generalisation to a new pathogen is **~0.77**.

**Class II barely works on a novel pathogen.** It beats a plain amino-acid
composition baseline in only 2 of 6 pathogens, and one case (Influenza A,
n=206) came out at 0.470 — below chance. Class II calls on an unseen pathogen
should be treated as weak evidence. Use the
[`immunoforge`](..) instead where possible.

### Pan-allele core-scan on an unseen pathogen

`external_validation_pan.py` repeats the leave-one-pathogen-out test for
`model_pan.py` — one shared model across all alleles, a sliding 9-mer binding
register chosen by iterative realignment, and a hierarchical allele encoding
(locus / first-field group / exact allele) so an untrained allele falls back
rather than being silently scored as a different one.

16 pathogens, 8 per class, each removed from training entirely.

| | Class I | Class II |
|---|---|---|
| Pathogens | 8 | 8 |
| Usable rows | 36,792 | 18,274 |
| Median ROC-AUC, pan | **0.873** (0.849–0.961) | **0.748** (0.596–0.803) |
| Median ROC-AUC, `model.py` on the shared rows | 0.766 | 0.754 |
| Median difference | **+0.123** | **+0.013** |
| Pan better | 8/8 | 5/8 |
| Significant after BH (paired DeLong) | **7/8** | 3/8 |
| Beats composition baseline after BH | **8/8** | **2/8** |

Per pathogen:

| Pathogen | Class | n | pan | `model.py` | diff | p |
|---|---|---|---|---|---|---|
| Vaccinia virus WR | I | 7,442 | 0.849 | 0.772 | +0.112 | <1e-4 |
| SARS coronavirus Tor2 | I | 2,437 | 0.857 | 0.781 | +0.098 | <1e-4 |
| Homo sapiens | I | 1,888 | 0.861 | 0.764 | +0.112 | <1e-4 |
| Zaire ebolavirus | I | 1,573 | 0.886 | 0.751 | +0.135 | <1e-4 |
| Influenza A virus | I | 1,488 | 0.959 | 0.769 | +0.202 | <1e-4 |
| Giardia lamblia | I | 1,040 | 0.961 | 0.769 | +0.191 | <1e-4 |
| Mycobacterium tuberculosis | I | 812 | 0.952 | 0.662 | +0.285 | <1e-4 |
| Dengue virus 2 | I | 622 | 0.849 | 0.738 | +0.052 | 0.142 |
| Phleum pratense | II | 2,571 | 0.737 | 0.745 | −0.009 | 0.377 |
| Homo sapiens | II | 2,044 | 0.725 | 0.721 | +0.054 | 4.5e-4 |
| Mammarenavirus juninense | II | 868 | 0.803 | 0.792 | +0.011 | 0.516 |
| Mammarenavirus brazilense | II | 840 | 0.788 | 0.764 | +0.024 | 0.170 |
| LCM virus | II | 817 | 0.754 | 0.781 | −0.027 | 0.118 |
| Mammarenavirus guanaritoense | II | 817 | 0.747 | 0.786 | −0.040 | 0.028 |
| Mammarenavirus machupoense | II | 789 | 0.748 | 0.732 | +0.016 | 0.393 |
| SARS coronavirus Tor2 | II | 788 | 0.596 | 0.470 | +0.126 | <1e-4 |

**Class I: the added complexity is worth it.** Median AUC on a pathogen the
model has never seen rises from 0.766 to 0.873, and the gain is significant in
7 of 8 after correction. The one non-significant case (Dengue 2) still favours
the pan model.

**Class II: it is not.** The median difference is +0.013 and the pan model is
*worse* on 3 of 8 pathogens, one of them significantly so. More tellingly it
beats a plain amino-acid-composition baseline in only **2 of 8** — the same
result as the simpler model, and the same conclusion the independent
mass-spectrometry set reached. Two independent lines of evidence now say the
class II layer on an unseen pathogen is close to composition-matching. It
should not be used to make decisions on its own.

The SARS class II row is worth reading carefully rather than as a win: the
pan model's 0.596 beats `model.py`'s 0.470 (below chance) by a wide margin and
with a tiny p-value, but 0.596 is itself barely better than guessing.

### Boost kinetics against measured human data

`wetlab_validation.py` tests the dynamic model against **CMI-PB** — an openly
published NIH dataset of 166 adults given a Tdap boost, with antibody titers
sampled at days 0, 1, 3, 7, 14 and 30.

Harvest it with `python3 harvest_cmipb.py` (open PostgREST API, no key).

Subjects are split in half by ID. Calibration sees only the training half;
`--split test` evaluates on subjects never used.

| Outcome | Literature-calibrated | Wet-lab, single-config | Wet-lab + cross-config | **+ timing targets (shipped)** |
|---|---|---|---|---|
| Fold-rise inside observed subject band | **1/6** | 6/6 | 4/6 | **6/6** |
| Time-to-peak inside band | 6/6 | 6/6 | 6/6 | **6/6** |
| Behaves correctly in other configurations | — | **no** | yes | **yes** |
| Platform benchmarks passed | — | — | 12/13 | **13/13** |

The shipped column adds two cross-configuration constraints on mRNA response
*timing* (`mrna_primary_peak_day` 8–35 d, `mrna_secondary_peak_day` 3–21 d).
They were added because the long-lived plasma cell compartment, introduced to
fix antibody durability, let total IgG climb for two months and put mRNA's
primary peak at **day 61** — while protein+alum stayed correct, because it was
the only arm whose timing anything constrained. Adding the two targets raised
the training objective from 0.0002 to **1.6703**, confirming the violation was
real and not a reporting artefact; re-searching brought it to 2.5e-05 and
recovered the two antigens of fold-rise fit lost to the cross-config
constraints.

Held-out numbers under the shipped parameters: model fold-rise **3.86×**
(observed medians 1.70–10.56× across the six antigens), model peak day
**19.3 d**.

**Two caveats the "6/6 inside the band" line hides.** The subject band is the
5–95% range across individuals and it is very wide — 0.95–34× for fold-rise,
1–31 d for peak day — so sitting inside it is a weak test. Measured against
the bootstrap CI of the *median* instead:

- fold-rise: the model's 3.86× is inside the median CI for 3 of 6 antigens.
  It sits at the 87th and 94th percentile for DT and TT, so it **over-predicts
  the weakly-responding antigens**.
- peak day: the model's 19.3 d is **outside** the median CI (14–14 d) for
  **all six**. CMI-PB samples on days 0/1/3/7/14/30, so an observed peak can
  only land on one of those days and the median is pinned at 14 with no
  spread; the model is ~5 days late against a grid that cannot resolve 5 days.
  This is a real discrepancy, partially masked by the sampling schedule.

The middle column is a warning, not an achievement. Fitting the single CMI-PB
configuration scored 6/6 while producing parameters under which an
unadjuvanted vaccine was 800x *stronger* than an adjuvanted one. Adding
cross-configuration constraints costs two antigens of single-config fit and
buys a model that is not nonsense elsewhere. The right column is the one
shipped.

The first run was a genuine out-of-sample **failure**: the literature-tuned
model predicted a 71× boost against an observed median of 1.7–11.4×, an
overestimate of roughly 10×. Recalibrating against the measured training half
fixed it, and the fix holds on the held-out half.

**Negative control.** Antigens *not* in the vaccine (OVA, Bet v 1, Fel d 1)
rise 1.18× while vaccine antigens rise 2.91× — Mann-Whitney p < 1e-4,
rank-biserial r = 0.744. The signal is real, not an artefact of the analysis.

#### A measurement trap worth knowing

"Boost ratio" is ambiguous and the two readings differ by an order of
magnitude:

- peak-after-boost ÷ **peak-after-prime** ≈ 5.9×
- peak-after-boost ÷ **pre-boost baseline** ≈ 71× (before recalibration)

Wet-lab studies report the second. Calibrating against the first and comparing
against the second is how the 10× error entered. `calibrate.py` now measures
`boost_fold_over_baseline` explicitly.

---

## Grade A — two further datasets, neither in training

### Mass-spectrometry eluted ligands: what a cell actually presents

`harvest_eluted.py` / `validate_eluted.py`. **42,641 peptides** recovered from
the surface of live cells by immunoprecipitation and mass spectrometry, across
**42 alleles and 131 publications**, with 810,179 decoys sampled from the same
parent proteins at the same lengths.

This is independent in *assay technology*, not merely in split. The models are
trained on purified-MHC IC50 values; natural presentation additionally
requires proteasomal cleavage, TAP transport and peptide loading, none of
which an affinity assay measures.

| Class I alleles | n | ROC-AUC | PPV@1% |
|---|---|---|---|
| **In the training set** | 9 | **0.943** | **0.835** |
| First-field group seen only | 5 | 0.735 | 0.143 |
| Locus seen only | 9 | 0.704 | 0.169 |
| Nothing seen | 9 | 0.682 | 0.125 |

| Class II alleles | n | ROC-AUC | PPV@1% |
|---|---|---|---|
| In the training set | 2 | 0.637 | 0.140 |
| First-field group seen only | 1 | 0.605 | 0.167 |
| Locus seen only | 2 | 0.606 | 0.132 |
| Nothing seen | 6 | 0.534 | 0.061 |

**On a trained class I allele the model is strong**: 84% of its top 1% of
peptides are real eluted ligands, at a prevalence of 5%. **On an allele it has
not been trained on it is not usable** for ranking, whatever the ROC-AUC
suggests. **Class II is weak even on a trained allele** — 0.637 ROC-AUC and
14% precision in the top 1%, against a 5% base rate.

> Decoys are peptides mass spectrometry did not detect, not peptides measured
> as unpresented. Absolute ROC-AUC therefore depends on the decoy ratio.
> **PPV@1% is the figure to quote** — it is far less sensitive to it, and it is
> what a designer actually does: take the top few peptides and test them.

### The allele one-hot bug this dataset found

The allele had been encoded as a flat one-hot over training alleles, with an
unseen allele falling back to index 0 — so **HLA-B\*44:03 was scored as if it
were HLA-A\*01:01**. "Pan-allele" meant pooled training, not transfer.
`encoding.AlleleEncoder` replaces it with locus / first-field group / exact
allele, so B\*44:03 inherits the B\*44 group from B\*44:02 and degrades to a
group average rather than to an arbitrary allele.

Paired over the same alleles:

| | one-hot | hierarchical | improved |
|---|---|---|---|
| Trained, ROC-AUC | 0.931 | **0.942** | 9/11 |
| Trained, PPV@1% | 0.772 | **0.809** | 10/11 |
| Untrained, ROC-AUC | 0.608 | **0.679** | 20/32 |
| Untrained, PPV@1% | 0.087 | 0.121 | 16/32 |

The first three are real improvements. The fourth is not: Wilcoxon
**p = 0.45**, and 16 of 32 is a coin flip. The pathological fallback is gone,
but **zero-shot transfer to a new allele is unsolved** and needs real MHC
pseudo-sequences, which this pipeline does not have offline.

### Does the extra model complexity pay off?

On identical cases, the pan core-scan ensemble against per-allele `model.py`:

| | class I | class II |
|---|---|---|
| Random split | 0.916 → **0.921** | 0.782 → **0.765** |
| **Eluted ligands (paired)** | **+0.000**, better in 3/9 | **−0.041**, better in 0/2 |
| **Leave-one-pathogen-out** | 0.766 → **0.873**, 8/8 | 0.754 → 0.748, 5/8 |

On the rebuilt, reproducible figures the core scan does not beat `model.py`
on a class II random split at all (0.765 against 0.782). Where it does win
decisively is class I on an unseen pathogen, +0.107. On class II it buys
**nothing measurable on the independent assay** — on class II they may
cost a little, on two alleles. Stated because it is the result, not the hoped
result: `model.py` remains a reasonable choice, and the
[`immunoforge`](..) consensus is still the
preferred path.

### Measured vaccine fold-rise from 221 clinical trials

`harvest_trials.py` / `validate_trials.py`. **14,364 posted GMFR measurements
from 221 completed trials** on ClinicalTrials.gov. GMFR is the quantity
`calibrate.py` fits, so platform predictions face numbers for the first time.

Clustered by trial, because one trial posts a value per strain, arm and
timepoint — treating 3,500 mRNA rows from 46 trials as independent shrank the
median's CI to 3.60–3.93 and made the model look falsified. Bootstrapping over
trials gives 2.83–5.71.

| Platform | Trials | Observed median [CI] | Model | Percentile |
|---|---|---|---|---|
| protein | 58 | 8.32× [6.75–11.51] | 2.16× | 10th |
| mRNA-LNP | 46 | 4.20× [2.83–5.71] | 2.19× | 9th |
| live-attenuated | 18 | 2.42× [1.79–4.20] | 1.26× | 11th |
| inactivated | 11 | 4.75× [2.20–7.05] | 3.01× | 27th |
| saRNA | 4 | 7.75× [2.75–11.40] | 1.24× | 0th |

Two findings, one reassuring and one not.

**Reassuring**: two wholly independent datasets agree on the order of
magnitude of a vaccine boost — CMI-PB's 166 subjects give a median 2.88×, the
221 trials give 5.71×. The gap is explicable rather than contradictory: every
CMI-PB subject was primed in infancy, so 2.88× is a boost in an already-immune
adult, while the trial set is dominated by primary series in naive subjects.
The model was fitted to the CMI-PB design and sits in the trials' lower tail —
it **under-predicts a primary series**, which is the direction of the error.

**Not reassuring**: the between-platform ordering is **Spearman ρ = -0.10,
permutation p = 0.95 — no relationship at all.** The platform rankings this
model produces are *not* corroborated by the only measured data available.

They have not been tuned to fix that, for a reason that must be weighed
against the result: platform is **not randomised** across trials. A protein
row is often a conjugate vaccine in naive infants; an mRNA row is usually a
COVID-19 vaccine in previously exposed adults. Antigen, age, prior immunity,
schedule and assay all differ. With five platforms the test also has almost no
power. So this is not a clean refutation — but it is evidence against, and it
replaces the "100% robustness" framing that previously stood behind these
claims with nothing better than a confounded null.

**Platform comparison should be treated as hypothesis generation only.**

---

## Three structural defects the targets exposed

Each was found by adding a constraint, not by inspection, and each needed a
change to the model's structure rather than a parameter tweak. They are
recorded here because every one of them passed the previous benchmark suite.

### 1. One carrying capacity for all lymphocytes

`crowd = 1 - total_lymphocytes / k_carry` throttled every proliferating
population together. mRNA-LNP drives a very large CD8 response — 1.3e7 CTL
against a `k_carry` of 1e7 — which drove the term to zero and **switched off B
cell proliferation entirely**. The model produced an mRNA antibody boost of
**0.99×**: no boost at all, flatly contrary to trial data, while passing all
ten benchmarks then in the suite.

T zone and germinal centre are distinct resources; a germinal centre does not
run out of room because the paracortex is full. Capacity is now per lineage
(`f_carry_t`, `f_carry_b`) with a weak shared ceiling.

### 2. B cell proliferation could not exceed B cell death

Proliferation was the **product** of four independent saturating gates (T
help, IL-2, depot antigen, crowding), each below 1, so the effective rate
never beat death plus plasma differentiation. The B pool could not expand at
all: peak activated B was **13 cells** and peak memory B **2.5**, against
100,000 CD4 memory in the same run. The antibody curve still had the right
shape, because a handful of plasma cells with a fitted secretion rate of 22–60
units per cell per day can produce any titre you like.

A germinal centre is a burst of 6–10 divisions over a week, so the gates are
now combined as a **geometric mean**: each can still throttle the reaction
without three of them multiplying the rate to nothing.

**This is why the cell-count targets exist.** Antibody is in arbitrary units,
so a model scored only on titre and timing has a free parameter to hide in.
Four bands close it:

```
peak_B_active      1e3 - 1e6      peak_plasma_total   1e2 - 1e5
peak_B_memory      1e2 - 1e5      igg_durability      0.05 - 0.90
```

### 3. No long-lived plasma cells, so no durable antibody

With a single short-lived plasma pool, modelled IgG always decayed back to
baseline — so no durability statement could be made at all, and the model
could not represent the single most important property of a vaccine. A
bone-marrow long-lived plasma cell compartment was added, exported from mature
germinal centres in proportion to achieved affinity and T help.

### What the fixes bought

| Quantity | Before | After | Target |
|---|---|---|---|
| Peak activated B | 13 | **1,269** | 1e3–1e6 |
| Peak memory B | 2.5 | **1,487** | 1e2–1e5 |
| Peak plasma cells | — | **474** | 1e2–1e5 |
| IgG retained at end of follow-up | ~0 | **70%** | 5–90% |
| mRNA antibody boost (fold over baseline) | **0.99×** | **2.04×** | 2–60× |
| mRNA primary peak day | **61 d** | **within 8–35 d** | 8–35 d |

The last row is the weakness documented in the previous version of this file
as holding in only 57% of parameter draws. It was not a tuning problem. It was
the shared carrying capacity.

---

## A class II improvement that did not work

Class II is the weak half of the epitope layer: median ROC-AUC 0.748 on a
pathogen it has never seen, beating an amino-acid-composition baseline in
only 2 of 8. The obvious explanation is that it is starved of data — 21,394
affinity measurements over **4 alleles**, against 97,746 mass-spectrometry
eluted-ligand rows over **11 alleles** that this project used only for
validation. Training on both assays is what NetMHCIIpan 4.x does.

Tested properly: the same leave-one-pathogen-out folds, run twice, differing
only in whether eluted ligands were added to the training set. Every test
peptide was removed from the eluted rows first — the eluted set has no
organism column, so the held-out pathogen can only be excluded by sequence,
and without that the comparison would have measured leakage.

| pathogen | baseline | + eluted | diff |
|---|---|---|---|
| Phleum pratense | 0.737 | 0.710 | −0.027 |
| Homo sapiens | 0.725 | 0.739 | +0.014 |
| Mammarenavirus juninense | 0.803 | 0.789 | −0.014 |
| Mammarenavirus brazilense | 0.788 | 0.739 | −0.049 |
| LCM virus | 0.754 | 0.737 | −0.017 |
| Mammarenavirus guanaritoense | 0.747 | 0.715 | −0.032 |
| Mammarenavirus machupoense | 0.748 | 0.703 | −0.045 |
| SARS coronavirus Tor2 | 0.596 | 0.629 | +0.033 |

**Median paired change −0.022, better in 2 of 8, Wilcoxon p = 0.156.** It also
drops from beating the composition baseline in 2 of 8 to 1 of 8.

Not significant, but consistently negative — six of eight folds worse — and
nowhere near the **+0.029** reproducibility floor measured earlier in this
file. So it does not ship: `model_pan.py --eluted` defaults to `none`. More
training data that does not measurably help is still a change that would have
to be defended.

The baseline arm of this experiment reproduced the committed figures exactly
(median 0.748, composition 2 of 8), which is what makes the comparison worth
reading at all.

**One implementation flaw is a candidate explanation rather than a
conclusion.** Eluted rows were down-weighted to 0.35 of a real measurement,
because the two assays measure different things. `HistGradientBoostingRegressor`
honours `sample_weight`; `MLPRegressor` does not accept it at all. So for the
neural half of the ensemble the down-weighting was silently ignored and
25,000 eluted rows swamped 14,000 affinity measurements. Whether the idea
fails or only this implementation of it does is a separate question, and it
has not been answered here.

---

## The hardest test: can it rank real antigens? No.

C-ImmSim's known weakness is that its response barely depends on which
antigen you give it. This project fixed the *direction* of that defect —
a self protein now gives zero response where a foreign one gives thousands
(see "Does the simulation read the antigen at all?"). But "not insensitive"
is a much weaker claim than "quantitatively right", and the strong version
is testable against real human data.

Six antigens sit in the same acellular-pertussis / Td booster the CMI-PB
subjects received, and the real anti-antigen fold-rises differ **sixfold**
between them. Each antigen's **real UniProt sequence** was fetched, scanned,
and run at an **identical 10 ug dose** with the same platform and adjuvant,
so the only thing distinguishing the six runs is the protein itself. All
sequences are cached in `data/vaccine_antigens/` so this runs offline.

| antigen | residues | observed fold-rise | **predicted** | epitopes/100aa |
|---|---|---|---|---|
| FIM2/3 | 389 | **10.56x** | 6.03x | 138 |
| PT | 1,007 | 4.63x | 5.23x | 187 |
| FHA | 3,590 | 3.11x | 7.36x | 124 |
| PRN | 910 | 2.54x | 5.97x | 139 |
| DT | 567 | 1.87x | 6.28x | 157 |
| TT | 1,315 | 1.70x | 5.25x | 195 |

Spearman rho **+0.029**, exact p **1.000** over all 720 permutations (with
n = 6 the null is enumerated, not approximated). Epitope density does no
better and points the wrong way: rho −0.543, p 0.297.

A headline null should not rest on one draw of virtual subjects, so it was
repeated on three independent draws with the protein scans held fixed:
rho +0.029 (p 1.000), +0.257 (p 0.658), +0.029 (p 1.000). No draw produces a
meaningful positive correlation, so this is not a sampling artefact.

**The model cannot rank real antigens by immunogenicity.** Observed spans
1.70x to 10.56x, a factor of 6.2. Predicted spans 5.23x to 7.36x, a factor
of 1.4. It compresses the entire range into near-constancy.

The cause is saturation. Every one of these proteins yields hundreds to
thousands of predicted binders — 537 for the smallest, 4,436 for FHA — and
the help and activation terms are deep in their saturating regimes long
before that. The earlier controls already showed this from the other side:
a weak epitope set versus a strong one moves the response 6.2x, but two
*rich* foreign antigens moved it only 1.13x. This test puts a number on that
limitation using real sequences and real human responses, which the earlier
one could not.

So, against C-ImmSim: **better on self/non-self discrimination, no better
on ranking two real foreign antigens.** The honest comparison is a split
decision, not a win.

### What explains the real ordering, then?

Not epitope content. DT and TT sit at the bottom, and those are exactly the
antigens recipients already carry high childhood titres against, which
suggested a ceiling effect. Testing it properly separated two things that
are easy to confuse:

- **Between antigens**, median baseline does not explain the ordering
  (rho +0.600, p 0.242, and the titre units are not comparable across
  antigens anyway, so this comparison is weak by construction).
- **Within each antigen, across subjects**, log baseline predicts log
  fold-rise with rho −0.70, consistently, in all six (−0.56 to −0.95).

That second number is strong but it cannot be taken at face value, because
`fold_rise = peak / baseline` puts baseline in the denominator: noise alone
manufactures a negative correlation. The disambiguating regression is log
peak on log baseline, whose slope b would be 0 if the peak were independent
of the starting titre and 1 if there were no ceiling:

| antigen | n | b | 95% CI |
|---|---|---|---|
| PT | 59 | 0.447 | [+0.24, +0.62] |
| PRN | 59 | 0.082 | [−0.16, +0.34] |
| FHA | 59 | 0.514 | [+0.24, +0.75] |
| FIM2/3 | 31 | 0.354 | [+0.14, +0.54] |
| DT | 31 | 0.298 | [+0.06, +0.44] |
| TT | 31 | 0.008 | [−0.08, +0.07] |

**b = 0.326**, with CIs excluding zero in 4 of 6 — and the training and
held-out blocks give 0.326 independently. So the ceiling is real and
partial: ten times the starting antibody buys about twice the peak. Part of
the −0.70 is biology and part is arithmetic, and neither accounts for it
alone.

This is a mechanism the model lacked. Antibody *cleared* antigen but did not
*mask* it, and masking is what a ceiling on boosting looks like
mechanistically. See the next section.

## A third improvement that did not work: antibody epitope masking

The ceiling above (b = 0.326) is a real mechanism the model lacked. Antibody
*cleared* antigen in the ODE (`ag_clear_ab`) but did not *mask* it, and
masking is what a ceiling on boosting looks like mechanistically: bound
antibody blocks BCR access to its epitope and FcgammaRIIB ligation raises the
B cell's activation threshold. So it was implemented properly —
B-cell-specific, because immune complexes are taken up *better* by DCs and
macrophages through FcgammaR, so T-cell help must not be masked, and
germinal-centre antigen on follicular DCs is antibody-complexed by
construction.

One parameter, `k_ab_mask`, the antibody level at which half the remaining
epitopes are inaccessible. Default `inf`, which is a bit-identical no-op
(verified: max |dIgG| = 0.0 against the pre-change model), so no previously
calibrated result moved.

It pushes the model the wrong way, monotonically across the whole grid:

| k_ab_mask | model b | fold median | fold 5-95 width |
|---|---|---|---|
| inf (off) | **0.157** | 3.42x | 19.2x |
| 20,000 | 0.141 | 3.27x | 19.4x |
| 4,000 | 0.117 | 3.03x | 18.8x |
| 1,000 | 0.096 | 2.81x | 17.0x |
| 120 | 0.076 | 2.44x | 14.6x |

Human b is 0.326. The unmasked model is already at 0.157 — its peak is
**too insensitive** to what a subject brought to the boost, not too
sensitive. Masking suppresses the peak hardest in exactly the subjects who
start highest, so it drives b further down. The fit selects `inf`, which is
to say: do not use this.

The hypothesis was reasonable, the implementation was right, and the data
said no. `k_ab_mask` stays in the model, disabled, because the mechanism is
real biology and a future version with a reworked memory compartment may
need it once b is approached from the correct side.

**What the failure actually revealed** is more useful than the fix would
have been: the model under-rewards prior immunity.

### Where the boost chain breaks

Running one subject at prime doses spanning 100x and taking log-log slopes
against dose localises it exactly:

| quantity at / after the boost | slope vs prime dose |
|---|---|
| baseline IgG at boost | **+0.976** (near proportional) |
| TH memory at boost | +0.873 |
| B memory at boost | +0.679 |
| **activated B peak after boost** | **+0.004** |
| plasma peak | −0.095 |
| peak IgG | +0.182 |

Memory accumulates correctly, and then stops mattering. A subject with
**23x the memory B cells** (193 vs 4,452) mounts an **identical** activated-B
response (3,676 vs 3,933). Everything upstream of B-cell activation scales;
nothing downstream does.

The first suspect was crowding — memory counts toward `b_lym` in `crowd_b`,
so a large memory pool could throttle its own response. Measured, it does
not: `crowd_b` moves only 0.999 to 0.980 across that 23x range, which is why
raising `f_carry_b` 18-fold changed b by −0.001.

The actual mechanism is the clearance term. A subject with a strong prime
carries ~100x more antibody into the boost (97 vs 9,785), and
`ag_clear_ab * Ag * ab_eff` destroys their boost dose before their memory
pool can use it. The model's ceiling is not missing — it is **too severe**,
and it cancels the memory advantage exactly. That is also why adding masking
made b worse: it piled a second suppression on top of one already too strong.

### Four things tried, none shippable

| change | b | cost |
|---|---|---|
| shipped | 0.154 | — |
| `k_ab_mask` (masking) | 0.076–0.157 | wrong direction |
| `f_carry_b` x18 | 0.153 | no effect |
| `b_mem_recall` 31 to 1000 | 0.276 | peak day 42 to 58 d, fold 3.23x to 2.34x |
| `plasma_diff` 0.6 to 1.2 | 0.226 | subject spread collapses 18.8x to 9.7x |
| `ag_clear_ab` to 0 | 0.593 | fold-rise 26x, peak day 12 to 39 d |
| `mem_ag_ratio` (separate memory antigen threshold) | 0.131–0.145 | wrong direction |

Human b is 0.326. `plasma_diff` and `b_mem_recall` each move b a third to a
half of the way there, and each breaks something the model is already
validated on — peak-day timing, fold-rise magnitude, or the between-subject
spread that the prediction bands depend on. Trading a validated target for an
unvalidated one is not an improvement.

The last attempt was the most strongly motivated by the diagnosis: a memory
B cell carries a higher-affinity BCR and a lower activation threshold, which
is why a boost works at a dose that would barely prime. Splitting the antigen
Hill constant so memory activates at a fraction of what naive needs should
have let memory respond after clearance stripped the dose. It did the
opposite (b 0.166 to 0.131, activated-B slope going negative), because
dropping the threshold saturates the memory gate and it stops discriminating
between subjects at all.

**Conclusion: the flat boost peak is structural.** It needs an affinity-
resolved memory compartment whose recall is not gated by the same antigen
pool that pre-existing antibody is destroying — a rebuild of the B-cell side,
not a parameter. Both inert parameters (`k_ab_mask`, `mem_ag_ratio`) stay in
the model at their no-op defaults, numerically verified as exact no-ops
(max |dIgG| = 0.0; b identical to three decimals), so that a future rework
has the mechanisms already wired and the measurements recorded at the site of
the defect.

**What this means for reading the tool:** the model's between-subject spread
is driven by HLA and priming capacity, and it does NOT reproduce the real
dependence of a boost on what the subject already had. So its prediction
bands are too narrow (73% coverage, above) and it will not tell you that a
highly pre-immune person boosts proportionally less.

## Prediction bands, and a check almost nobody runs

Every simulation panel used to show one line. One line implies a precision
the model does not have, so the population run now returns per-timepoint
percentiles across virtual subjects and each panel carries a 5-95% band with
the median drawn on top. The spread comes from the two sources that were
actually fitted and held-out tested: **HLA genotype** sampled from population
frequencies, and **priming capacity** (`sigma_prime`, fitted at 1.00).

A band is a claim, and the claim is testable: a 5-95% interval should contain
90% of subjects. `calibration.py` tests it against held-out CMI-PB subjects,
on antibody fold-rise, the one quantity that is a ratio and therefore
comparable to data despite the arbitrary antibody units.

It fails, and by a margin worth stating plainly:

| block | subjects | inside the band | coverage |
|---|---|---|---|
| training | 228 | 170 | 75% |
| **held-out** | **270** | **198** | **73%** |

| antigen (held-out) | n | coverage | observed median | observed width |
|---|---|---|---|---|
| PT | 59 | 81% | 4.63 | 22.5x |
| PRN | 59 | 64% | 2.54 | 35.9x |
| FHA | 59 | 71% | 3.11 | 53.7x |
| FIM2/3 | 31 | 77% | 10.56 | 50.2x |
| DT | 31 | 71% | 1.87 | 4.4x |
| TT | 31 | 77% | 1.70 | 3.6x |

**73%, not 90%.** The band is too narrow: real people vary more than these
virtual ones. Two causes are separable in that table. The band's own width is
21.5x against an observed 29.2x, so it is under-dispersed. And it is a
*single* band, while observed medians run from 1.70 (TT) to 10.56 (FIM2/3) —
no one band centred at 3.65 can cover a sixfold range of antigen
immunogenicity, which the model does not know because antigen-intrinsic
potency is not something it predicts.

A widening factor fitted on the **training** subjects only, k = 1.25 applied
multiplicatively about the median in log space, reaches 91% on training and
**86% on held-out** — so the shortfall can be corrected empirically and the
correction survives out of sample.

**What ships: the correction where it was measured, and nowhere else.** The
k = 1.25 widening was fitted on antibody fold-rise, so it is applied to the
four **antibody** series (IgG, IgM, IgG1, IgG2a) and to nothing else. Those
panels say so: "widened by a measured 1.25x so that it contains 86% of real
held-out subjects (the raw simulated spread contained only 73%)".

The other 25 series — NK cells, dendritic cells, IL-10, TGF-beta and the
rest — are drawn as the **raw** simulated spread, and their panels say that
too: "there is no human data for this panel, so its width is untested and
likely too narrow". Applying one quantity's calibration to 25 others with no
data behind them would turn a measured correction into a decorative one, and
drawing both kinds of band identically would be the dishonest option.

The widening keeps the median exactly fixed — the median was not what was
calibrated — and works in log space, because these are positive,
multiplicatively distributed quantities and a linear widening would push the
lower edge below zero. With no `band_calibration.json` present the bands fall
back to raw percentiles everywhere and the caption says the coverage has not
been measured in that install. All of this is covered by unit tests: median
preserved, k=1 an exact no-op, zero-median compartments untouched, quantiles
never crossing, and the calibrated set containing no cell or cytokine series.

So: **read an uncalibrated band as a floor on the real spread.** A result
just outside it is not excluded; a result far outside it is genuinely
unusual.

## The one that worked: eluted-ligand training for class I

Zero-shot allele transfer was the biggest limit on the epitope layer. The
model is trained on affinity measurements covering 9 class I alleles; on an
allele it has never seen, PPV@1% fell from 0.835 to 0.125. Pseudo-sequence
encoding was tried for this and failed (next section). The other standard
route, and NetMHCpan 4.x's headline advance, is to train on
mass-spectrometry eluted ligands alongside affinity. For class I this
project holds **755,074 eluted rows over 32 alleles** against 45,971
affinity rows over 9. It had been tested for class II only, where it failed,
and never asked for class I.

### Getting the question right

The eluted set *is* the validation benchmark, so training on it naively
turns every benchmark allele into a trained allele and the headline number
rises for the wrong reason. `eluted_transfer.py` therefore partitions by
allele. The held-out alleles contribute **nothing**: not their eluted rows,
and not their peptides, which are stripped from the training set wherever
else they appear, because a peptide can occur under several alleles. Here
that removed **258,144 peptides** and cut training from 32 alleles to 24.

Two models, same folds, same seed, one difference.

### Result on 8 alleles held out of both assays

| allele | PPV@1% base | PPV@1% + eluted | AUC base | AUC + eluted |
|---|---|---|---|---|
| HLA-C*04:01 | 0.139 | **0.574** | 0.671 | 0.923 |
| HLA-C*05:01 | 0.065 | **0.484** | 0.692 | 0.925 |
| HLA-B*15:01 | 0.205 | **0.605** | 0.740 | 0.914 |
| HLA-B*40:01 | 0.008 | **0.344** | 0.679 | 0.905 |
| HLA-A*29:02 | 0.298 | **0.616** | 0.785 | 0.913 |
| HLA-C*16:01 | 0.139 | **0.456** | 0.770 | 0.929 |
| HLA-B*40:02 | 0.084 | **0.346** | 0.674 | 0.859 |
| HLA-B*27:05 | 0.167 | 0.089 | 0.601 | 0.669 |

**ROC-AUC median +0.179, better in 8/8. PPV@1% median +0.327, better in
7/8.** Every fold p < 1e-4 by DeLong.

The pattern has a mechanism rather than being luck: the largest gains are
**HLA-C**, which has *no affinity training data at all*, so eluted ligands
are its only possible source of information. HLA-B*27:05 is the lone
regression, and B27 is atypical in its P2 anchor.

### Two controls, because a gain that size needs a reason to be believed

**Is it allele-specific, or just "what a presented peptide looks like"?**
Eluted training could teach allele-specific binding, or the
allele-independent signature of presentation — length, terminal residues,
proteasome preference — which separates real ligands from random decoys
whatever the allele. The benchmark's decoys are random unobserved peptides,
so the second alone would lift every number without the model knowing
anything new about the allele in front of it. Scoring the same peptides
under a **wrong** allele keeps the peptides and destroys the allele
information, so the correct-minus-wrong gap is what the model actually knows
about that allele. The gap **widens, +0.031 to +0.083**. The gain is genuine
allele specificity.

**Does it damage what already worked?** On the held-out affinity test set —
a different assay, peptide-disjoint, the 9 trained alleles — ROC-AUC goes
**0.921 to 0.928** (p = 0.0004). It helps slightly there too.

**Independent pathogen-level check.** Leave-one-pathogen-out on affinity
data, which the eluted set cannot contaminate, gives a per-fold median
difference of **+0.008, better in 7/8**. That is small and within the 0.029
rebuild noise floor taken alone, and it is reported as what it is: the
direction is consistently positive, and LOPO tests the *trained* alleles,
where eluted data has least to add. The gains concentrate in the folds that
started weakest (Vaccinia 0.849→0.875, Homo sapiens 0.861→0.899) and vanish
where the baseline was already ≥0.95. There is nothing to win at the
ceiling.

### Shipped, and what it costs

`model_pan.py --eluted` now defaults to **`I`**. Class II is excluded: it was
tested there and failed.

The cost is that **this project's own eluted benchmark is no longer an
independent test of class I.** 222,432 eluted rows over all 32 alleles went
into the shipped model, so `validate_eluted.py` is now measuring fit on
those alleles, not generalisation. Rather than leave that as a footnote
someone might miss, the model records which alleles came in through eluted
training, and `validate_eluted.py` reads that provenance, marks those
alleles **`IN_TRAINING`**, prints a banner saying their numbers measure fit
and must not be quoted, and points at the two tests that are still honest:
`eluted_transfer.py` (alleles held out of both assays) and
`external_validation_pan.py --eluted` (held-out pathogens).

### Not yet verified end to end (read this before trusting the banner)

The shipped default is now `--eluted I`, and `model_pan.py` records the
provenance while `validate_eluted.py` reads it. But the full chain was
**never observed working**: the rebuild on 222,432 eluted rows is roughly
5x slower than the affinity-only build and the session ended before it
finished, so the `IN_TRAINING` banner has not actually been seen to fire.

What that means concretely:

- The **committed `models/pan_report.json` predates this change** and carries
  no `trained_on_eluted` flag. `validate_eluted.py` then takes its documented
  fallback and prints no banner, which is correct for that report but is NOT
  the state the shipped code produces.
- **Rebuild before quoting any eluted-benchmark number**:
  `python3 -c "import model_pan; model_pan.main()" --realign 4 --classes I`,
  then `python3 validate_eluted.py`. The banner and the `IN_TRAINING` stratum
  should appear. If they do not, the provenance plumbing is broken and the
  benchmark is silently reporting training-set performance as validation —
  the exact failure this was built to prevent, so check it first.
- The evidence for the improvement itself does NOT depend on any of this.
  `results/eluted_transfer.{csv,json}` and `results/lopoI_eluted.csv` were
  produced by completed runs and are committed.

That is a real loss of a benchmark in exchange for a real gain in the model.
It is the right trade for a tool meant to be used — a user whose HLA type is
outside the nine trained alleles now gets a shortlist that is roughly 3 to
40 times more precise — but it has to be stated, not absorbed quietly.

## A second improvement that did not work: MHC pseudo-sequences

The largest known weakness of the epitope layer is **zero-shot allele
transfer**. The model is trained on 9 class I alleles; on an allele it has
never seen it scores ROC-AUC 0.682 and PPV@1% 0.125, against 0.943 / 0.835
on a trained allele. That gap is the single biggest limit on using this tool
for a person whose HLA type is not one of the nine.

The textbook fix, and what NetMHCpan does, is to stop treating the allele as
a label and describe it by the **residues lining its binding groove**. Two
alleles with similar grooves should then predict similarly even if neither
was trained. So the groove was extracted properly:

- `harvest_mhc.py` downloads the IPD-IMGT/HLA protein alignments and pulls
  the peptide-binding domain for **41,078 alleles** across A, B, C, DRB1,
  DQB1, DPB1.
- `PseudoEncoder` reduces each to 40 groove positions × 5 physicochemical
  scales = 200 dimensions, replacing the allele one-hot.
- A `HybridEncoder` keeps both the groove description and the allele
  identity, on the theory that identity sharpens predictions for alleles
  that *were* trained.

All three were measured on the same eluted-ligand benchmark, same folds.

| encoding | trained AUC | trained PPV@1% | unknown AUC | unknown PPV@1% |
|---|---|---|---|---|
| allele hierarchy (**shipped**) | 0.943 | **0.835** | 0.682 | **0.125** |
| pseudo-sequence | 0.947 | 0.812 | **0.761** | 0.083 |
| hybrid (both) | 0.947 | 0.800 | 0.665 | 0.086 |

Pseudo-sequences do what the theory says — on an unseen allele ROC-AUC rises
**+0.079** (0.682 → 0.761), well above the 0.029 noise floor established
below, and +0.073 on `group_only`. The model genuinely orders the full
peptide list better for alleles it was never shown.

And it is still not shippable, because **PPV@1% falls everywhere**: −0.042
on unknown alleles, −0.023 even on trained ones. ROC-AUC is an average over
the whole ranking; PPV@1% asks how many of the top 1% are real ligands, and
the top 1% is the only part anyone reads — it is the shortlist you order
peptides from. The groove encoding improves the body of the ranking while
blurring its head. For this tool's actual use, that is the wrong trade.

The hybrid tested the obvious rescue — keep identity so trained alleles stay
sharp — and it was worse than both parents on PPV at every coverage level.
The hypothesis was wrong, not under-implemented.

**What ships:** the allele-hierarchy encoding, unchanged. `--encoding
pseudo` and `--encoding hybrid` remain available and the harvested
pseudo-sequences remain in the repo, because the AUC gain is real and
matters if you want a ranking over a whole proteome rather than a top-1%
shortlist. The default is the one that wins on the metric that decides
which peptides get synthesised.

**Zero-shot allele transfer is not solved by encoding.** It was later solved
by *data* instead — eluted-ligand training, previous section, PPV@1% +0.327
on alleles held out of both assays. That is worth keeping in view: the
binding constraint here was never the model's representation of an allele,
it was never having seen a peptide presented by one.

## Does the simulation read the antigen at all?

A user reported that C-ImmSim returned the same response for an antigenic
protein and for GAPDH under identical parameters. Tested the same way, with
four real proteins fetched from UniProt and everything else held fixed, **this
model had the identical defect**:

| antigen | peak IgG, before the fix |
|---|---|
| GAPDH (human housekeeping) | **1,903** |
| SARS-CoV-2 spike | 1,825 |
| ovalbumin | 1,538 |
| IFN-gamma (human) | 1,691 |

A human housekeeping protein out-responded the spike protein, and peak CD8
was identical across all four to within 1.3%.

### Three causes, measured separately

1. `load_epitopes` rescaled weights so the best epitope of **every** antigen
   became 1.0, giving every antigen a clone priming at full strength however
   bad its best epitope was.
2. A per-allele cap collapsed 2,494 binders and 251 binders to a similar
   handful of clones.
3. Nothing distinguished a human protein from a pathogen's.

Removing the rescaling alone moved the spread from 1.24x to 1.52x, and
raising the caps made it **worse** (1.20x) because the response saturates
against carrying capacity. Cause 3 was the one that mattered.

### The fix: central tolerance

Every epitope is classified against the human proteome by the engine's own
host-proteome check and weighted by how much of that clone survives thymic
selection — identical 0.0, near 0.15, distinct 1.0. The separation is a
property of the data, not a tuned threshold:

| | binders | identical to the host proteome |
|---|---|---|
| GAPDH | 539 | **100%** |
| IFN-gamma | 251 | **100%** |
| SARS-CoV-2 spike | 2,494 | 0% (5.5% near) |
| ovalbumin | 759 | 18.7% |

### Where the model discriminates, and where it does not

Measured, after the fix:

| comparison | ratio |
|---|---|
| self against non-self | 8,755 against **0** |
| a weak epitope set against a strong one | **6.2x** |
| one HLA allele against thirteen | 0 against **1,340** |
| an anchor substitution against a non-anchor one | **24x** |
| two epitope-rich foreign antigens | 1.13x |

The last row is small and is **left alone deliberately**. Two foreign
proteins with thousands of binders each, at the same dose on the same
platform, should give responses of similar size; what differs between them is
which epitopes, not how much antibody. Inventing a spread there would be
fitting a number nobody has measured.

The one-allele row is worth reading twice: with a single class I allele and
no class II epitope there is no CD4 help, so antibody is **zero**. That is
the right immunology and the model was not capable of it before.

### Two of my own test designs were wrong

Recorded because the tests, not the model, were what failed first.

**The scramble check** asserted that a real protein out-responds its shuffled
replicates. That is not immunology: a shuffled protein is still a foreign
protein of the same size and *should* be immunogenic. What must change is
which epitopes are found, so the check is now on epitope identity and the
magnitudes are reported without being asserted on.

**The anchor-mutation check** mutated peptide positions 1-9, which is only
valid for class I — a class II 15-mer's binding core sits somewhere inside
it, so position 2 of the peptide is not position 2 of the core.

**The whole-protein mutation test measures noise.** One substitution in 1,273
residues moves the response by under 2%, and the anchor/non-anchor ordering
came out backwards. An antigen with 2,494 binders does not notice losing one.
Asked where it is sharp — on the peptide itself — the answer is unambiguous:

| substitution | predicted affinity |
|---|---|
| **anchor** residue (sits in the MHC groove) | **26.7x worse** |
| non-anchor residue (points at the T cell) | 1.1x worse |

The model has learned where the groove grips. The sensitivity was real all
along; the whole-protein test could not see it.

`sensitivity.py` runs all of this as a standing check, with replicates, and
`response_depends_on_the_antigen` in the benchmark suite locks in the part
that can be asserted cheaply.

---

## A reproducibility failure, found by rebuilding what was already committed

Rebuilding `model_pan.py` so its report and its weight files came from the
same fit did **not** reproduce the committed figures:

| Random split, ROC-AUC | Committed | Rebuilt | Change |
|---|---|---|---|
| class I, GBM member | 0.920 | 0.917 | −0.003 |
| class I, ensemble | 0.923 | **0.921** | −0.002 |
| class II, GBM member | 0.788 | 0.770 | −0.018 |
| class II, ensemble | 0.794 | **0.765** | **−0.029** |

Every class II allele moved in the same direction (HLA-DRB1\*01:01
0.788→0.757, \*04:01 0.762→0.705, \*07:01 0.787→0.778, \*15:01 0.758→0.739),
so this is not noise in one allele. Everything downstream moved with it: on
the eluted-ligand set, class II trained-allele ROC-AUC went 0.648→0.637 and
PPV@1% 0.202→0.140.

What was checked and ruled out:

- **Not nondeterminism in the current tree.** Three separate processes gave
  bit-identical results (0.770 / 0.708 / 0.765), and forcing
  `OMP_NUM_THREADS=1` gave the same again, so it is not thread-level
  floating-point reduction order.
- **Not the data.** `data/binding_affinity.csv` is unchanged since
  2026-11-25 13:56 and both runs report the same 19,152 class II rows and the
  same 4 alleles.
- **Not the committed code.** `git diff HEAD` is empty for `model_pan.py`,
  `encoding.py`, `model.py` and `stats.py`.

The probable cause: `results/eluted_validation_onehot.csv` exists, written
17:59 that day, and **no script in the tree writes it** — it was produced by
editing the allele encoding to the flat one-hot form, running it, and
reverting. The committed `pan_report.json` was most likely written during
that window, from a tree state that no longer exists, and never regenerated
afterwards. That is consistent with the direction of the change but it is not
proven, and the honest statement is that the earlier figure cannot be
reproduced and the cause was not established with certainty.

**What this means for any future claim about class II.** The reproducible
figure is now 0.765, and the gap to the unreproducible 0.794 is 0.029. A
class II improvement smaller than that cannot be distinguished from whatever
produced this discrepancy on a single run. Class II changes must therefore be
judged on repeated runs with an interval, or on the leave-one-pathogen-out
and eluted-ligand sets, not on one random-split number.

The leave-one-pathogen-out results above are **unaffected**:
`external_validation_pan.py` retrains from scratch inside each fold and never
reads `pan_report.json` or the shipped weights.

---

## A fourth defect, this one in the test rather than the model

With the recalibrated parameters the `live_attenuated_is_most_durable`
benchmark failed. The claim was that a replicating live attenuated vaccine
gives "the longest antigen exposure", measured by days the antigen stays above
**1% of that arm's own peak**. That metric normalises away the thing being
compared: an arm with a 10× higher peak is scored against a 10× higher bar, so
it measures peak shape, not persistence. Live attenuated read 15.7 d against
protein+alum's 19.3 d purely because its peak is 6.4e3 against 6.3e2.

Rescoring on a shared absolute threshold shows the original claim was simply
wrong about the tail:

| Threshold | Live attenuated | Protein + alum |
|---|---|---|
| above 1% of the larger peak (64 units) | **15.7 d** | 11.7 d |
| above 1% of the smaller peak (6.3 units) | 19.3 d | 19.3 d |
| above 1 unit | 22.0 d | **25.0 d** |

An alum depot sustains trace antigen at least as long as replication does.
What live attenuated dominates is the *amount* of antigen over time
(cumulative exposure 44,395 vs 3,489, 12.7×) and the memory it leaves (CTL
memory 450,007 vs 3,984, 113×). The benchmark now asserts those two and
states in its own text that the tail is comparable and not claimed.

This is recorded because it is the same failure mode as the single-config fit
and the unconstrained mRNA timing: a metric that cannot distinguish the
quantity of interest will pass for the wrong reason until something changes
underneath it. The benchmark had been passing on a scale artefact.

---

## Grade C — direction only, with robustness

No measured dataset in this pipeline compares vaccine platforms. These claims
reproduce documented directions (`test_platforms.py`), and `scorecard.py
--robustness` resamples the fitted parameters by ±25% to ask **how
load-bearing the parameter guesses are**.

> Robustness is **not** a probability that the biology is true. It is the
> share of plausible parameter sets giving the stated direction. It answers
> "is this conclusion an artefact of my tuning?", not "is this real".

This check earned its place immediately: it flagged two claims at 19% and 3%
robustness, which turned out to be a **real bug** — calibrating on a single
configuration (protein + alum) produced parameters under which an
*unadjuvanted* vaccine was 800× stronger than an adjuvanted one, because
nothing in the target set ever simulated the alternatives. `calibrate.py` now
carries cross-configuration constraints:

```
adjuvant_effect        alum IgG / no-adjuvant IgG   in [5, 1000]
boost_over_prime_peak  secondary peak / primary     in [1.2, 20]
mrna_ctl_over_protein  mRNA CTL / protein CTL       in [5, 1e4]
```

After the fix, robustness over 100 parameter draws (+-25%):

| Claim | Before | After |
|---|---|---|
| mRNA induces more CD8 than adjuvanted protein | 100% | **100%** |
| AS01 induces more CTL than alum | 99% | **100%** |
| An adjuvant is required for a protein antibody response | 19% | **100%** |
| The secondary response exceeds the primary *in absolute peak* | 3% | **57%** |

### The one claim that remains weak

**Secondary peak > primary peak holds in only 57% of parameter draws.** For
strongly priming platforms such as mRNA the model's primary peak can exceed
its secondary (40,612 vs 11,578), which is not what mRNA vaccine trials show.

The related quantity that *is* validated is the **fold-rise over the pre-boost
baseline** - which is what wet-lab studies actually report, and what
`wetlab_validation.py` tests against CMI-PB. Timing is also right
(21 d -> 13 d). So the model gets the shape and the clinically reported
statistic right, and understates absolute secondary magnitude. Stated in the
benchmark's own docstring rather than tuned away.

---

## Grade D — explicitly not claimed

- **Absolute titer in a named individual.** The model's antibody is in
  arbitrary units. Only ratios and timings are comparable to data.
- **Primary response kinetics.** Every CMI-PB subject was primed in infancy,
  so every time course is a boost. The boost arm is validated; the primary arm
  is not.
- **Platform constants.** Half-lives and doses are order-of-magnitude
  literature values; routing and bias are relative scales. Not fitted.
- **Protection or efficacy.** No challenge or efficacy data anywhere in this
  pipeline. Immunogenicity is not efficacy.
- ~~**A usable shortlist for an untrained HLA allele.**~~ **This limit has
  been lifted.** It used to read: the top 1% is 84% real ligands on a trained
  allele and 13% on an unseen one. Eluted-ligand training raised the unseen
  case to a median 0.456 PPV@1% across 8 alleles held out of both assays
  (+0.327, better in 7/8), with the allele-shuffle control confirming the
  gain is allele-specific. Two *encodings* were tried for this and failed;
  the fix was data. Remaining caveats: HLA-B*27:05 regressed, class II is
  unchanged, and the shortlist on an unseen allele is still worse than on a
  trained one.
- **Class II at all, beyond direction.** Median ROC-AUC 0.748 on an unseen
  pathogen, beating a composition-only baseline in 2 of 8. Four training
  alleles. Adding eluted ligands did not help. Treat class II calls as
  hypotheses.

---

## Statistical methods

`stats.py` — all in one place so every number arrives with an interval:

- **DeLong** variance for ROC AUC: analytic CIs, and paired tests between a
  model and a baseline on the same cases.
- **Percentile bootstrap** for medians, fold-rises and metric differences.
- **Permutation tests** against chance by label shuffling.
- **Benjamini–Hochberg** FDR correction across alleles and pathogens — with 13
  alleles tested, uncorrected p-values would be misleading.
- **Brier score** with Murphy's reliability/resolution decomposition, and
  **expected calibration error**, because a ranking that is well ordered can
  still be badly calibrated as a probability.
- **Mann-Whitney U** with rank-biserial effect size for vaccine vs control.

## Reproducing

```bash
python3 harvest_iedb.py && python3 harvest_cmipb.py
python3 model.py && python3 immunogenicity.py
python3 external_validation.py
python3 calibrate.py --wetlab --iters 1200
python3 wetlab_validation.py --split test --params models/calibrated_wetlab.json
python3 scorecard.py --robustness 100
python3 fit_population.py            # between-subject spread, held-out tested
python3 calibration.py --n 300       # does the 5-95% band cover 90%? (it covers 73%)
python3 sensitivity.py               # positive and negative controls
python3 validate_eluted.py           # mass-spec eluted ligands
python3 model_pan.py --classes I --encoding pseudo   # the encoding that did not ship
```

## The honest summary

The **epitope prediction layer** is validated out-of-sample on a novel
pathogen across 16 leave-one-pathogen-out folds. Class I is solid and the
pan-allele core-scan model is a real improvement: median AUC **0.873** against
0.766 for the simpler per-allele model, significant in 7 of 8 pathogens after
correction, beating a composition baseline in 8 of 8. Class II is weak and the
extra complexity does not help it: median AUC 0.748 against 0.754, better in
only 5 of 8, and beating a composition baseline in only 2 of 8. On the
independent mass-spectrometry set the same comparison came out +0.000 for
class I and **−0.048** for class II. Zero-shot transfer to an allele never seen in
training **was the biggest limit and is now largely fixed**, by training on
eluted ligands rather than by any change of architecture: PPV@1% +0.327
(better in 7/8) and ROC-AUC +0.179 (8/8) on alleles held out of both assays.
The cost is that this project's own eluted benchmark is now partly training
data for class I, which `validate_eluted.py` states in a banner and marks
per allele.

The **boost kinetics** of the dynamic model are validated out-of-sample
against 166 real human subjects, for one formulation (Tdap, protein + alum),
in ratio and timing but not absolute magnitude. Fold-rise and time-to-peak
both sit inside the observed subject band for 6/6 antigens, but the band is
wide: against the bootstrap CI of the median the model is inside for 3/6 on
fold-rise and **0/6 on peak day**, running ~5 days late against a sampling
grid too coarse to resolve 5 days. All 13 platform benchmarks pass, one of
them only after a scale artefact in the benchmark itself was fixed. The
221-trial clinical dataset does **not** corroborate the platform ordering
(Spearman ρ = −0.10, p = 0.95, 5 platforms, not randomised).

Everything about **platform comparison** — mRNA vs protein, circRNA vs mRNA,
adjuvant choice — is a structured prior reproducing literature directions, not
a validated prediction. Treat it as hypothesis generation.

**Antigen comparison is not validated either, and that one is worse.** Given
the real sequences of six antigens from one real booster at an identical
dose, the model's predictions span 1.4x where the measured human responses
span 6.2x, in essentially random order (rho +0.03, exact p 1.00). Everything
saturates: these proteins yield 537 to 4,436 predicted epitopes each, far
past the point where more matters. Use the tool to compare formulations,
doses and schedules **for one antigen**, and to tell a real target from self
protein. Do not use it to choose between two foreign antigens.

The **prediction bands** are a floor, not a confidence interval. The band
labelled "middle 90%" contains 73% of real held-out subjects; widening it by
a measured 1.25x reaches 86%. The model also does not reproduce the real
dependence of a boost on pre-existing titre (slope 0.154 against a human
0.326, identical in training and held-out), and that is structural rather
than a parameter value: seven changes across four mechanisms were measured
and every one either moved it the wrong way or broke peak-day timing,
fold-rise magnitude, or the between-subject spread the bands rest on.

Three attempted improvements were measured and rejected rather than shipped:
MHC pseudo-sequence encoding (+0.079 ROC-AUC on unseen alleles but −0.042
PPV@1%, and the top 1% is the shortlist), class II eluted-ligand training
(median −0.022, better in 2 of 8), and antibody epitope masking (wrong
direction, monotonically). All three remain in the code, disabled, with the
measurements recorded. A tool whose failures are documented to the same
standard as its successes is the point of this file.

### Class II on eluted ligands: near chance, and it was hidden by a caught exception

Fixing `CoreScan.__setstate__` made the class II arm of the eluted-ligand
benchmark produce numbers for the first time. They are bad, and that matters
more than the fix.

| allele | coverage | ligands | AUC | PPV@1% |
|---|---|---|---|---|
| H2-IAg7 | unknown | 186 | 0.401 | 0.000 |
| H2-IAb | unknown | 782 | 0.429 | 0.026 |
| HLA-DRA*01:01/DRB1*08:01 | unknown | 486 | 0.525 | 0.093 |
| HLA-DRB1*03:01 | locus_only | 186 | 0.538 | 0.081 |
| human (pooled) | unknown | 474 | 0.544 | 0.029 |
| HLA-DR | unknown | 725 | 0.554 | 0.117 |
| HLA-DRB1*04:01 | **trained** | 181 | 0.587 | 0.000 |
| HLA-DRB1*01:03 | group_only | 150 | 0.605 | 0.167 |
| HLA-DRA*01:01/DRB1*10:01 | unknown | 238 | 0.650 | 0.167 |
| HLA-DRB1 | locus_only | 387 | 0.674 | 0.182 |
| HLA-DRB1*01:01 | **trained** | 376 | 0.686 | 0.280 |

For comparison, class I on the same benchmark runs 0.96-0.999.

Three things to take from this:

1. **Two mouse alleles score below chance** (0.401, 0.429). That is not weak
   learning, it is anti-correlated: the model prefers peptides the cell does
   not present. Random would be 0.500.
2. **Being in the training set barely helps.** DRB1*04:01 is `trained` and
   scores 0.587 with PPV@1% of exactly 0.000 - of the top 1% of its 3,620
   candidates, none were real ligands. DRB1*01:01, also trained, is the best
   allele at 0.686. Meanwhile `locus_only` HLA-DRB1, which the model has never
   seen as a specific allele, reaches 0.674. Allele identity is contributing
   almost nothing; the model is scoring generic peptide properties.
3. **Both trained alleles got worse, not better,** against the older model
   (0.816 to 0.686, and 0.633 to 0.587). Neither difference is significant
   (p=0.267, p=0.528) on 376 and 181 ligands, so this is not evidence of
   regression - but it is certainly not evidence of improvement.

Class II peptides are long and the binding register is open at both ends, so
the core-scan assumption that one 9-mer register explains the peptide is far
weaker than for class I. The honest statement is that **this model does not
predict class II presentation**, and the class II arm of the eluted benchmark
should be read as a measurement of that failure rather than as a score.

Why it stayed hidden is the more useful lesson. The per-allele loop caught the
`AttributeError` and wrote the message into a results column. A model that
could not predict at all therefore looked exactly like an allele with no data:
`nan`, next row. The benchmark had been reporting a total failure as absent
data for as long as it had existed, and nobody reads an error string in column
14 of a CSV. Catching per-item and recording the message is what made it
invisible; a single unexpected exception type should have stopped the run.
