# Design: the B-cell arm

Status: **proposal, for review. No code written yet.**

**Decided so far (2026-12-16).** The arm runs **four** predictors across both
input routes: BepiPred-3.0 and the propensity scales from sequence, ElliPro and
DiscoTope-3.0 from a structure. A structure is **uploaded** on the Pipeline
form; when only a sequence is given the structure sub-arm reports "no structure
supplied" and the run proceeds on the sequence predictors alone. An optional
folding step is a later addition, not a prerequisite. epicmp is **called as an
installed tool, never vendored** (§4, §8.5).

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

## 4. Two input routes, both in the first pass

The arm has two sub-arms. They are **never pooled** — the same discipline
epicmp already applies to DiscoTope and ElliPro (`epitope-compare/README.md`,
*Predictors*). Each votes on its own scale, and where both ran, the arm reports
their concordance rather than a blended number.

### Route A — sequence

Takes the same pasted protein as the T arms, so the single-form workflow works
with no extra input. **Decided: BepiPred-3.0 plus the propensity scales.**

- **BepiPred-3.0** — ESM-2 embeddings, per-residue, the authors' own
  standalone. Current state of the art for sequence-only linear B-cell
  epitopes, and it lines up conceptually with DiscoTope-3.0 (both are
  protein-language-model based), which makes the two routes comparable rather
  than merely coexistent. Discovered beside the folder like every other
  third-party predictor (`common/discover.py`); the arm degrades to
  scales-only when it is absent, the same way the class II arm already
  degrades when a tool is missing.
- **Propensity scales** — Parker hydrophilicity, Emini surface accessibility,
  Karplus–Schulz flexibility, Kolaskar–Tongaonkar antigenicity. Pure
  arithmetic over the sequence, so they ship with the engine, add no install
  burden, and guarantee the agreement machinery has something to agree about
  even on a bare install. They are also what reviewers expect to see.

*(ABCpred was considered and dropped: a recurrent net on fixed 16-mer windows,
weaker than BepiPred-3.0 and redundant beside it.)*

### Route B — structure

**Decided: both ElliPro and DiscoTope-3.0**, from an **uploaded** structure.
They are genuinely independent — one measures shape, the other learns from
ESM-IF1 representations — which is exactly why epicmp runs both.

`run_ellipro_one()` (`epicmp/ellipro.py:341`) takes a mandatory PDB path
(`-f`); there is no sequence mode. So:

- The Pipeline form gains a **structure upload** (`.pdb`, `.cif`; epicmp's
  `convert.py` already handles cif→PDB and chain extraction).
- With no structure, the sub-arm reports **"no structure supplied"** and the
  run proceeds on BepiPred and the scales. A missing structure never blocks a
  run or fails it.
- An **optional folding step** (ESMFold) is a later addition, deliberately not
  a prerequisite. When it lands, any candidate derived from a predicted model
  must carry that provenance and its per-region confidence, because a
  protrusion index measured on a low-confidence loop is not evidence.

**ElliPro earns its place twice over.** Besides the discontinuous patches, it
emits **linear** peptide predictions — the ones `epicmp/linear.py` parses —
and those are already peptide-shaped, so they map onto the candidate contract
in §2 directly, with no residue-run reconstruction. DiscoTope gives a
calibrated per-residue profile and goes through the smoothing path in §5.

The seam is `epicmp/runner.py`:

```python
run_discotope(...)        # runner.py:82
collect_predictions(...)  # runner.py:157
predictions_wide(...)     # runner.py:200
```

plus `run_ellipro_one()` / `parse_epitopes()` / `parse_table()` in
`epicmp/ellipro.py`. These are low-level and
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

Three of the four predictors produce **per-residue scores**. The arm must turn
those into peptide-shaped candidates, because that is what the basket, the
construct and the regions all speak.

```
per-residue score  →  smooth  →  threshold  →  runs of flagged residues
                   →  trim/pad to a synthesisable length  →  candidate peptides
```

**ElliPro's linear predictions skip this entirely** — they arrive as peptides
with start/end already, so they enter the contract directly. Its
*discontinuous* patches are residue sets that are not contiguous in sequence
and therefore cannot become a linear peptide at all; they are kept as a
**per-residue annotation** on the candidates (`B_Discont_Support`: is this
residue in an ElliPro discontinuous epitope?) rather than forced into a
peptide. That is the honest handling, and it is also the one piece of
information a sequence-only run can never produce — the main reason the
structure route is worth having.

Design decisions here, each needing your call:

- **Length.** Linear B-cell epitopes are typically 12–20 aa, against 8–14 and
  11–25 for the T arms. Proposed: report the natural run, and additionally a
  trimmed 15-mer centred on the peak, so that a region has one
  canonical peptide to synthesise. `min_length` default 8, `max_length` 25.
- **Threshold.** Per predictor, with the authors' own default pre-filled
  (BepiPred-3.0 ≈ 0.15 at the residue level; DiscoTope-3.0 has a calibrated
  score; ElliPro is membership of a predicted epitope, already binary, with
  its own `min_score` / `max_dist` from `epicmp/ellipro.py`). Exposed in the
  rules like every other cut-off.
- **Agreement.** The same `any / majority / all` vocabulary the T arms use,
  over however many B predictors ran. This is the one piece of `consensus.py`
  whose logic transfers directly, and `_need()` (`consensus.py:162`) can be
  shared verbatim. **Agreement is counted within a sub-arm, not across the
  two** — two sequence tools agreeing is a weaker claim than a sequence tool
  and a structure tool agreeing, and averaging them hides exactly that. A
  candidate therefore carries `B_Agree_Seq`, `B_Agree_Struct` and, when both
  ran, a `B_Concordant` flag.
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
| `Bcell/Sequence_scripts/` | **new** — BepiPred-3.0 runner | ~100 lines |
| `Bcell/Structure_scripts/` | **new** — epicmp adapter: ElliPro + DiscoTope, upload handling, cif→PDB, chain pick | ~180 lines |
| `pipeline_dual.py` | `MODULE[3]`, `split()` reads `c3`, structure file through the job, zip/report wiring | ~40 lines |
| `regions.py` | `TYPE_NAMES` 2-tuple → 3-tuple; bonus scales with arms present; `_items` over `(1,2,3)`; new `B_*` columns | ~40 lines |
| `consensus.py` | `GROUPS` gains a B group; `TOOLS` gains the B entries | ~10 lines |
| `common/discover.py` | find BepiPred, `epicmp`, the ElliPro JAR and a JVM | ~30 lines |
| `html_report.py`, `report.py` | a B section, sub-arm concordance, the three-way region map | ~70 lines |
| `web/index.html` | a `c3` arm block, a B results table, structure upload + chain picker | ~230 lines |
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

1. ~~**Which sequence predictor?**~~ **Decided:** BepiPred-3.0 + propensity
   scales, and ElliPro + DiscoTope-3.0 on an uploaded structure. All four, both
   sub-arms in the first pass.
2. **Region scoring with three arms** — options (a)/(b)/(c) in §5. I lean (b).
   **This is now the only question gating implementation.**
3. **Should a B candidate be gated by host-proteome identity?** The T arms
   check self-similarity on the MHC-bound 9-mer core (`README.md:146`). A
   linear B-cell epitope has no core, so the unit would have to be the whole
   peptide. Worth having, but it is a separate decision.
4. ~~**Does the wet-lab panel extend to B-cell?**~~ **Done.** The class cell
   now takes `B` (also `b-cell`, `antibody`, `3`), and the Comparison tab has a
   third arm card. Four things had to change, and the first is the one that
   mattered:

   - **A tested peptide must be scored as the thing that was tested.** The arm's
     normal job is to find a flagged *run* inside a protein, which for a 15-mer
     panel entry would score a shorter peptide and call it the same one.
     `consensus_b.whole_peptides` scores each input end to end instead, and
     builds its rows through the same `_span_row` the scan uses, so a column
     means one thing in both. `B_Flag_Fraction` carries the signal: 1.0 by
     construction for a region the scan found, and genuinely informative for a
     peptide handed in from outside.
   - **No alleles.** The statistics barely used them; `caveats` now takes the
     class and says what is actually different here — weaker signals than MHC
     binding, so smaller ratios; and a linear peptide that tested negative does
     not rule out a conformational epitope.
   - **Length.** B peptides run 8–25 aa, so exact-length baselines would always
     collapse to the whole class. The B arm gets a middle tier of ±3 aa,
     reported as `length_match: "similar"` rather than passed off as exact.
   - **The core.** `CORE[3] = 6`: not an MHC core but the contact determinant an
     antibody reads. A panel peptide shorter than the core used to be indexed
     under a key nothing could match — it would silently never overlap anything.
     That was a real bug for the T arms too; it is fixed for all three.

   The structure sub-arm is forced off for a comparison run: it looks a
   *protein* up in AlphaFold, and a free peptide from a panel is not a protein.

   A B **scan** also carries a panel now, but only to flag its candidates. It
   does not score the panel alongside, and says so: a scale reads a residue
   through a window of its neighbours, so a free 15-mer and the same residues
   inside a 300-residue protein are not scored alike. Putting both in one column
   would compare two different measurements.
5. ~~**Publishing epicmp**~~ **Decided:** called as an installed external tool,
   not vendored. `epitope-compare` stays private and unchanged.
6. **New: which chain?** A structure is usually a multimer. ElliPro takes
   `--chain`; epicmp's `convert.py` already extracts per-chain sequences. The
   arm needs to align the uploaded structure's chain to the pasted antigen
   sequence so residue numbering maps to sequence positions — structure
   numbering frequently does not start at 1 and frequently has gaps. Proposed:
   align, show the user which chain matched and at what identity, and refuse
   rather than guess when nothing matches above ~90 %. **Silently mismapping
   residue numbers would produce candidates that look fine and are wrong**,
   which is the single worst failure mode in this design.

---

## 9. Staging

1. **Scales-only sequence arm.** Zero new dependencies, exercises the whole
   contract end-to-end: candidates appear in a run, sort, filter and reach the
   Construct basket. Proves the seam before any install burden.
2. **BepiPred-3.0** behind its own adapter (`bcell_bepipred.py`), with graceful
   absence. **Done**, late — stages 3 and 4 were built first. One thing the
   design did not anticipate: BepiPred had to be written against its *source*
   rather than its README, because three load-bearing behaviours are
   undocumented. It takes the whole FASTA header as the accession and writes it
   unquoted into a CSV (so protein names never reach it); a single non-standard
   residue `sys.exit`s the whole batch (so the input is pre-filtered); and ESM-2
   truncates at 1022 residues by writing *fewer rows*, which is reported rather
   than silently absorbed. Its output carries no position column, so the residue
   letters are checked against the input before the profile is used.

   **What the live run turned up**, after the adapter had been written and its
   fixtures all passed:

   - `plotly` is a hard dependency of the CLI even when no figure is wanted, so
     a readiness check that tested only `esm` and `torch` reported a tool as
     ready that then failed at its first call. The check now tests everything
     the CLI imports.
   - A `NameError` in `preview()` that **no offline test could have caught**:
     the stage block had been pasted into `preview()` as well as `stage_plan()`,
     where there is no `plan` to append to. It fires only on a machine that
     actually has BepiPred, which no test machine did. There is now a
     regression test that fakes the locator to be that machine.

   Neither bug was in the parsing, which is where the care had gone. Both were
   in the seam between "the tool is installed" and "the tool works".
3. **Three-way regions** and the report's region map.
4. **Structure sub-arm:** upload, chain alignment (§8.6), ElliPro, then
   DiscoTope-3.0, then sub-arm concordance. **Done**, with one change of plan:
   acquisition is not upload-only. A pasted sequence is checksummed (CRC64),
   looked up in UniProt and its AlphaFold model fetched, so the common case
   needs no file at all. Upload and an explicit accession remain, and are tried
   first.
5. *(Dropped)* optional ESMFold for sequence-only antigens. The free ESMFold
   API is retired — `api.esmatlas.com/foldSequence/v1/pdb/` answers 410 and
   points at a successor that needs a key — so folding on demand is no longer a
   drop-in. The AlphaFold DB lookup covers the same need for anything with a
   UniProt entry, and upload covers the rest.
6. *(Next pass)* B-cell in the Comparison tab.

Stages 1–3 are the first useful unit: after them, a single run over a pasted
protein gives you CTL, HTL and B-cell candidates, ranked together, flowing into
a construct. Stage 4 is what makes the arm use the tooling you already own.

### What stage 4 turned up

Two things were learned by running the tools rather than reading about them,
and both changed the design.

**The confidence trap.** ElliPro scores *protrusion* from an ellipsoid fit. A
predicted model draws its low-confidence regions as extended, floppy ribbons,
which protrude maximally by construction — so ElliPro systematically ranks the
coordinates the model least believes as its top hits. On the real AlphaFold
model of human proinsulin, ElliPro's top-scoring linear epitope (45–83) had
**36 of its 39 residues below pLDDT 50**, AlphaFold's own "do not interpret"
line. The prediction is not even wrong — proinsulin's C-peptide really is an
exposed loop — but the method cannot tell an exposed loop from a region it
failed to place, and without pLDDT neither can the reader. Hence the gate,
on by default: where the model does not believe its coordinates the structure
vote is withheld, the score is still reported, and the residue is marked. It
is proportionate rather than blanket — on the AlphaFold model of hen egg
lysozyme (mean pLDDT 98.2, no residue below 50) the results are **identical**
with the gate on and off.

**Numbering is the silent failure.** Structure residue numbers are whatever the
depositor chose, and reporting an epitope at structure numbering against a
sequence indexed from 1 produces output that looks entirely reasonable. Every
structure residue is therefore aligned to the pasted sequence and carries the
position it maps to, or nothing. Identity is measured *inside the mapped
region* and overlap separately, which is what lets a cleaved signal peptide
through (mature lysozyme against the P00698 precursor: 100% identity, −18
offset) while refusing an unrelated protein.

A sanity check, not a benchmark. On hen egg lysozyme, against the eight
antibody contact residues mapped for HyHEL-5 and HyHEL-10:

| view | covers | known contacts | enrichment |
|---|---|---|---|
| sequence scales | 34% | 5/8 | 1.8× |
| ElliPro | 40% | 8/8 | 2.5× |
| DiscoTope-3.0 | 28% | 8/8 | 3.6× |
| either sub-arm | 61% | 8/8 | 1.6× |
| **both concur** | **20%** | **5/8** | **3.1×** |

One antigen and eight residues, so this settles nothing about accuracy. What
it does show is that the plumbing is right, that the structure predictors add
real signal over the scales, and that the *union* of the two sub-arms is the
least selective view on offer — worth remembering when reading a run that used
the default `b_require: any`.

Stage 1 is deliberately first even though all four predictors are agreed: it is
the only stage that touches `pipeline_dual.py`, `regions.py`, `consensus.py`,
the report and the web form, and it is far easier to get that wiring right
against four arithmetic scales than against a torch build and a JVM.
