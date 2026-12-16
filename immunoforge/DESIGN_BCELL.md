# Design: the B-cell arm

Status: **proposal, for review. No code written yet.**

Immunoforge predicts and compares T-cell epitopes on both MHC arms. This
document proposes a third arm — B-cell — so that one run over one protein
yields CTL, HTL *and* B-cell candidates, filtered and sorted together, with
regions that know where all three overlap.

It is written against the code as it stands at `1e6f23c`, and against
`epitope-compare` (`epicmp`) at `b396320` in the `claude_projects` repository.

---

## 1. The finding that shapes everything

The B-cell tooling already exists and is in use, but it does not fit where you
would expect it to fit.

| | Immunoforge Pipeline | epicmp |
|---|---|---|
| input | pasted protein / FASTA / peptide list | a **directory tree of 3D structures** (`.cif`, `.pdb`) |
| unit of analysis | peptide × allele pair | residue, per structure |
| question | is this peptide a candidate epitope? | do predicted epitopes **differ between groups** of structures? |
| output | pair table → peptide table → candidates → regions | per-residue profiles → permutation statistics → report |

Both of epicmp's predictors need a structure. DiscoTope-3.0 builds on ESM-IF1
inverse-folding representations; ElliPro fits ellipsoids and measures
protrusion. `epicmp/linear.py` sounds sequence-shaped but is not — it parses
ElliPro's *linear* predictions, which are still derived from a structure.

So:

> **Nothing currently in either project predicts a B-cell epitope from a bare
> sequence.** Immunoforge's Pipeline is sequence-in. That is the whole gap.

Two consequences worth stating plainly before the design:

- A B arm is **not** a third MHC class. It has no alleles. Therefore it has no
  `%Rank` against random peptides, no allele-set promiscuity, and no
  population-weighted coverage. Roughly half of `consensus.py` does not apply.
- The destination already works. `construct.assemble(ctl=…, htl=…, bcell=…)`
  at `construct.py:235` already takes a `bcell` list and already inserts `KK`
  linkers between B-cell epitopes (`construct.py:35`), computes junctions and
  screens them. **The Construct tab needs no change at all.** You fill that box
  by hand today; the arm's job is to fill it from a run.

---

## 2. The contract to implement

The cheapest correct integration is to **reuse the output contract, not the
code**. `regions.build()` consumes a peptide table through `_items()`
(`regions.py:16`), which needs exactly:

```
Candidate (bool)   Protein   Start   End   Peptide
Priority_Score     Coverage_Candidate     Best_Allele     In_Panel
```

A B arm that emits those columns drops into regions, the results tables, the
`+ Basket` button and the downloads with no change to any of them. `Best_Allele`
and `Coverage_Candidate` are the two that have no B-cell meaning; they are
emitted empty / `NaN` and the consumers are taught to tolerate that (see §6).

`consensus.Tool` (`consensus.py:50`) already carries `allele_dependent: bool`,
and `NetChop` and `CD4episcore` already set it `False`. The dataclass therefore
needs no new field — a B predictor is `allele_dependent=False, cls=3`. What it
does need is a fourth entry in `GROUPS`, since `binding | immunogenicity |
processing` describes nothing a B-cell predictor measures.

---

## 3. Shape of the arm

`pipeline_dual.py:25` is keyed by MHC class:

```python
MODULE = {1: pipeline, 2: pipeline_ii}
```

The proposal is a third key, `3: pipeline_b`, with `split()` reading a `c3`
block alongside `c1` / `c2`. The arm is off by default.

`pipeline_b.py` is a new module, a sibling of `pipeline.py` / `pipeline_ii.py`,
and it does **not** import `consensus.analyse`. It has its own
`consensus_b.py` producing the same contract. Trying to make one
`consensus.py` serve both would mean threading "has no alleles" through
`add_votes`, `peptide_table`, `shortlist`, the coverage frames and the five
`rank_by` branches — a much larger and riskier change than a parallel module
that honours the same column names.

---

## 4. Two input routes

### Route A — sequence (default, lands first)

Takes the same pasted protein as the T arms, so the single-form workflow
actually works. Requires a predictor you do not yet have. Candidates, in
descending order of my preference:

1. **BepiPred-3.0** — ESM-2 embeddings, per-residue, authors' own standalone.
   Current state of the art for sequence-only linear B-cell epitopes, and it
   lines up conceptually with DiscoTope-3.0 (both are protein-language-model
   based), which makes the two routes comparable rather than merely coexistent.
2. **ABCpred** — recurrent net, fixed 16-mer windows. Old and weaker, but tiny
   and trivially vendored.
3. A **propensity-scale baseline** — Parker hydrophilicity, Emini surface
   accessibility, Karplus–Schulz flexibility, Kolaskar–Tongaonkar
   antigenicity. Worth including *regardless* of which learned model is chosen:
   these are pure arithmetic over the sequence, add no install burden, and give
   the arm a second and third independent vote so the agreement machinery has
   something to agree about. They are also what reviewers expect to see.

Recommendation: **BepiPred-3.0 plus the propensity scales.** The scales ship
with the engine; BepiPred is discovered beside the folder like every other
third-party predictor (`common/discover.py`) and the arm degrades to
scales-only when it is absent — the same way the class II arm already degrades
when a tool is missing.

### Route B — structure (optional, when you have one)

A structure upload on the Pipeline form routes to DiscoTope-3.0 and ElliPro
through epicmp. The seam is `epicmp/runner.py`:

```python
run_discotope(...)        # runner.py:82
collect_predictions(...)  # runner.py:157
predictions_wide(...)     # runner.py:200
```

plus the ElliPro adapter in `epicmp/ellipro.py`. These are low-level and
per-structure, so the arm calls **those** and never touches `run_pipeline()`
(`epicmp/pipeline.py:304`) — the group-design inference, strata, permutation
statistics and concordance sections are for comparing *sets* of structures and
have no role in scoring one antigen.

**epicmp is called as an installed external tool, not vendored.** Two reasons:

- `immunoforge` is in the **public** `public_codes` repository;
  `epitope-compare` is in the **private** `claude_projects` one. Copying the
  code in publishes it. That may be fine — it is your code — but it should be a
  decision, not a side effect of an import.
- epicmp already installs itself into `$HOME/epitope-tools` with its own
  virtualenv (`./install.sh`), because DiscoTope needs a specific torch build
  and 1.7 GB of ESM-IF1 weights and ElliPro needs a JVM. Immunoforge already
  runs every predictor "as its own tool in its own interpreter". Calling
  `epicmp` across that boundary is exactly the existing pattern; importing it
  would drag torch into the engine's own environment.

So `common/discover.py` gains `epicmp` detection, and the arm shells out.

---

## 5. Candidates, filtering and sorting

Both routes produce **per-residue scores**. The arm must turn those into
peptide-shaped candidates, because that is what the basket, the construct and
the regions all speak.

```
per-residue score  →  smooth  →  threshold  →  runs of flagged residues
                   →  trim/pad to a synthesisable length  →  candidate peptides
```

Design decisions here, each needing your call:

- **Length.** Linear B-cell epitopes are typically 12–20 aa, against 8–14 and
  11–25 for the T arms. Proposed: report the natural run, and additionally a
  trimmed 15-mer centred on the peak, so that a region has one
  canonical peptide to synthesise. `min_length` default 8, `max_length` 25.
- **Threshold.** Per predictor, with the authors' own default pre-filled
  (BepiPred-3.0 ≈ 0.15 at the residue level; DiscoTope-3.0 has a calibrated
  score; ElliPro is membership of a predicted epitope, which is already
  binary). Exposed in the rules like every other cut-off.
- **Agreement.** The same `any / majority / all` vocabulary the T arms use,
  over however many B predictors ran. This is the one piece of `consensus.py`
  whose logic transfers directly, and `_need()` (`consensus.py:162`) can be
  shared verbatim.
- **Sorting.** `Priority_Score` must come out on the **same 0–100 scale** as
  the T arms (`consensus.py:420`), or `regions.build()` will average
  incommensurable numbers. Proposed weights, mirroring `DEFAULT_WEIGHTS`:
  agreement 0.35, score strength 0.35, surface accessibility 0.20,
  synthesisability 0.10 — with no coverage term, since there are no alleles.

  **This is the weakest point in the design and I want to flag it rather than
  bury it.** `Region_Score` currently means `mean(best priority per arm) +
  DUAL_BONUS`. Averaging a CTL score with an HTL score is already a rough
  comparison; adding a B score computed from a different formula entirely makes
  it rougher. Options: (a) accept it and document it, (b) rank regions by
  *which arms are present* first and score only within that, (c) report three
  scores per region and never combine them. I lean to **(b)** — it is closest
  to how the result is actually used, and `regions.build()` already sorts on
  `_dual` before `Region_Score`, so the mechanism exists.

---

## 6. File-by-file change

| File | Change | Size |
|---|---|---|
| `pipeline_b.py` | **new** — the arm: input → predictors → per-residue → candidates | ~250 lines |
| `consensus_b.py` | **new** — votes, agreement, candidate call, `Priority_Score`, the contract | ~200 lines |
| `bcell_scales.py` | **new** — Parker, Emini, Karplus–Schulz, Kolaskar–Tongaonkar | ~80 lines |
| `MHC_B/` *(name TBD)* | **new** — BepiPred runner + epicmp adapter, as `MHC1/`/`MHC2/` | ~150 lines |
| `pipeline_dual.py` | `MODULE[3]`, `split()` reads `c3`, zip/report wiring | ~30 lines |
| `regions.py` | `TYPE_NAMES` 2-tuple → 3-tuple; bonus scales with arms present; `_items` over `(1,2,3)`; new `B_*` columns | ~40 lines |
| `consensus.py` | `GROUPS` gains a B group; `TOOLS` gains the B entries | ~10 lines |
| `common/discover.py` | find BepiPred and `epicmp` | ~20 lines |
| `html_report.py`, `report.py` | a B section and the three-way region map | ~60 lines |
| `web/index.html` | a `c3` arm block, a B results table, structure upload | ~200 lines |
| `docs.py` | every new column and term, per the project's own rule | ~80 lines |
| `construct.py` | **none** — already takes `bcell` | 0 |
| `epitope-compare` | **none** — called, not changed | 0 |

The `Candidate` / `Priority_Score` contract means the `+ Basket` button
(`web/index.html:1318`) and `BASKET` (`:1774`) need no logic change; the B rows
carry no alleles, which the Construct box already tolerates for hand-typed
B-cell epitopes.

---

## 7. What deliberately stays in epitope-compare

Not everything should move, and the division is clean:

- **Immunoforge** answers *"where are the B-cell epitopes on this antigen, and
  which ones do I put in a construct?"* — one antigen, candidates, filtering,
  sorting, into the basket.
- **epitope-compare** answers *"did these variants change the epitope
  landscape, and is that difference real?"* — many structures, group designs,
  permutation and max-T statistics, chimera mode, the epitope-gain scan,
  concordance between predictors, publication figures.

The second is a different question with a different unit of analysis and real
statistical machinery behind it. Reimplementing any of it inside Immunoforge
would be duplication of the kind you are explicitly trying to avoid. The arm
borrows epicmp's *predictor adapters* and nothing else.

---

## 8. Open questions for you

1. **Which sequence predictor?** BepiPred-3.0 + scales is my recommendation.
   If you would rather not add a third-party install, scales-only is a real
   option for a first pass and makes Route A zero-dependency.
2. **Region scoring with three arms** — options (a)/(b)/(c) in §5. I lean (b).
3. **Should a B candidate be gated by host-proteome identity?** The T arms
   check self-similarity on the MHC-bound 9-mer core (`README.md:146`). A
   linear B-cell epitope has no core, so the unit would have to be the whole
   peptide. Worth having, but it is a separate decision.
4. **Does the wet-lab panel extend to B-cell?** The Comparison tab's panel
   format is `MHC class, epitope, alleles, outcome` — class is `1` or `2`.
   Allowing `B` would let the likelihood-ratio machinery judge B-cell queries
   too, which is arguably the most valuable single thing in this document.
   It is also the largest piece of work, because `comparative.py` assumes
   allele-matched scoring throughout. Proposed: **out of scope for this pass,
   designed for next.**
5. **Publishing epicmp** — calling it as an external tool avoids the question.
   Confirm that is what you want.

---

## 9. Staging

1. **Scales-only B arm, sequence route.** Zero new dependencies, exercises the
   whole contract end-to-end: candidates appear in a run, sort, filter and
   reach the Construct basket. Proves the seam.
2. **BepiPred-3.0** behind `common/discover.py`, with graceful absence.
3. **Three-way regions** and the report's region map.
4. **Structure route** via epicmp.
5. *(Next pass)* B-cell in the Comparison tab.

Stages 1–3 are the useful unit: after them, a single run over a pasted protein
gives you CTL, HTL and B-cell candidates, ranked together, flowing into a
construct — which is what was asked for.
