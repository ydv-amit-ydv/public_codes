# Immunoforge (local)

> The documentation page (`/guide` in the running app, or the *Documentation* link in its header; source `docs.py`) describes every model with its inputs, outputs,
> calculation and references, and explains every term and column. Every table header in the web page has a **?** with the same text.

Immunoforge is one local, offline application with several modules:
epitope prediction (eleven predictors, fused), construct assembly, comparison,
and an immune-response simulation. `server.py` hosts all of them; each
predictor still runs as its own tool in its own interpreter.

It was called the **Epitope Filter Engine** until it grew past being only an
epitope filter. Nothing about an existing install breaks: `engine_config.json`,
`engine_workspace/`, the `epitope-engine` conda environment and the `ENGINE_*`
environment variables are all still found and used if that is what is on disk.

| What | Status |
|---|---|
| **Pipeline** tab: one form, nine models, chained, filters, per-peptide summary | working |
| **B-cell arm**, sequence sub-arm: linear epitopes, four propensity scales (`bcell_scales.py`) | working (values not yet checked against IEDB) |
| **B-cell arm**, sequence sub-arm: BepiPred-3.0, a fifth voter (`bcell_bepipred.py`) | working (verified against a live run) |
| **B-cell arm**, structure sub-arm: ElliPro and DiscoTope-3.0 over an uploaded or fetched structure (`bcell_structure.py`, `bcell_struct_predictors.py`) | working (both tools optional; absent means sequence-only, not a failed run) |
| **B-cell arm** in the Comparison tab and the wet-lab panel (`B` rows, whole-peptide scoring) | working |
| **Simulation** tab: epitopes → T/B/antibody response over months (`immune_sim/`) | working, validated out-of-sample |
| NetMHCpan 4.2: binding affinity + eluted ligand (`MHC1/BA_EL_scripts/`) | working, runs in parallel |
| MixMHCpred 3.0: presentation (`MHC1/BA_EL_scripts/`) | working (reproduces the authors' test output) |
| MHCflurry 2: affinity + processing + presentation (`MHC1/BA_EL_scripts/`) | working (real model checked) |
| PRIME 2.1: immunogenicity (`MHC1/Immunogenicity_scripts/`) | working (reproduces the authors' test output) |
| IEDB Class I immunogenicity (Calis 2013, "Positions to mask") baseline | working, built in |
| BigMHC EL + IM (`MHC1/Immunogenicity_scripts/`) | working |
| NetCTLpan 1.1 + NetChop 3.1 antigen processing, via IEDB's bundle (`MHC1/Processing_scripts/`) | working (real tools checked) |
| MHC class II: NetMHCIIpan EL + BA (4.3 / 4.2 / IEDB default), MixMHC2pred 2.1, CD4episcore (`MHC2/`) | working (real tools checked) |
| MHC class II immunogenicity, per peptide-allele pair: ImmuScope-IM (10-network ensemble), TLimmuno2 (`MHC2/Immunogenicity_scripts/`) | working (TLimmuno2 reproduces the authors' script exactly) |

Third-party predictors are licensed separately and are not stored here.

## The Pipeline tab: all three arms in one run

One form. Paste a protein / FASTA (or a list of peptides), and the page runs **MHC class I (CTL, CD8)** and **MHC class II (HTL, CD4)**
on it in one job. Each arm has its own fragment sizes (all the sizes the models accept are ticked: 8-14 for class I, 11-25 for class II),
alleles (the India population preset comes first when the population file is found), models and chain switch; an arm can be switched off.
A small **?** beside every parameter explains it and gives its default.

0. **Three ways to give the input.** *Cut a protein / FASTA* scans whole sequences. *Peptides exactly as given* takes a list and predicts each
   as it stands. *Many peptides, cut each* takes any number of peptides and cuts **every one** into all the ticked sizes that fit inside it, so a
   list of 20-mers from the literature becomes their 9-, 10- and 11-mers. Each window keeps the name of the peptide it came from (`Protein`) and
   its offset inside it (`Start`), so every row is traceable to its parent; a peptide shorter than every ticked size is used whole and the page
   says so. In the last two modes NetCTLpan and NetChop are switched off, because cleavage depends on the residues flanking the peptide in its
   protein and a short input peptide does not carry them.
   **A pasted DNA or RNA sequence is refused** with an explanation: A, C, G and T are amino-acid letters too, so a nucleotide sequence would
   otherwise be predicted as a peptide and the results would look normal but mean nothing. The check needs length, near-purity and at least three
   different bases, so a poly-alanine or Gly/Thr-rich peptide is never rejected.
1. **Windows are cut once and de-duplicated.** Identical windows (the same sequence at several positions or in several proteins, the same
   peptide from two sizes of a loose list, or one shared by two input peptides) are predicted once and mapped back to **every** place they came
   from; the preview shows how many were merged.
2. **Each arm** runs its models, then the consensus step (see below): votes, agreement, population-weighted coverage, priority score.
3. **Regions.** Candidates of every arm are grouped by position into labelled regions: **CTL+HTL+B**, **CTL+HTL**, **CTL+B**, **HTL+B**,
   **CTL only**, **HTL only**, **B only**. Regions are ranked by **how many arms reach them** first, and by region score only within a tier,
   because the arms score different quantities (the B-cell arm has no alleles, so no population coverage) and averaging them would put a
   number on a comparison the numbers cannot support. Each peptide table carries its `Region_ID`.
4. **Outputs.** The page shows the regions, the candidates and every value per class, the funnel and suggestions, and a downloads tab:
   `report.html` (one self-contained summary page with a map of the protein), `regions.csv`, per class the master CSV (every tool value, vote,
   agreement count and consensus for every peptide x allele), peptides, candidates, minimum panel, run details, one CSV per model, and one zip
   of everything.
5. **Automation.** *Save settings* writes the form as json; `python3 run_cli.py epitope_settings.json -o results/` runs the same thing
   without the page (and `--fasta other.fa` swaps the protein); the page's API takes the same json (`POST /api/pipeline/run`).

How it stays fast (measured on a 4-core machine, HEV genome 2,486 aa, class I sizes 8-14 x 27 alleles = 462,000 predictions):
MixMHCpred 9 s, PRIME 7 s. BigMHC costs about 26 s to start plus 9 ms per pair, for each of EL and IM, so it is chained: EL scores only pairs
that can still become binders (the gate is exact for the agreement rule, so no result changes), and IM scores only pairs already called
binders. Class II chains CD4episcore the same way.

- **Progress:** an overall bar with elapsed time and time left, a bar per model, and a live log. **Cancel** stops the running programs.
  Reloading the page picks the job back up. One job runs at a time.
- **A model that does not know an allele** (MixMHCpred and PRIME have their own allele lists; BigMHC is human only) casts no vote for it;
  the page names the skipped alleles.
- Runs over 3,000,000 predictions per class are refused (use fewer alleles or sizes). Stray characters in a FASTA make the windows containing
  them skip, and the page says so.

## The funnel: which peptides go on to the next model

Each arm has a **Funnel** setting:

- **Automatic** (default): the quick tools (MixMHCpred, NetMHCpan, MHCflurry, PRIME, IEDB, NetCTLpan, NetChop; MixMHC2pred, NetMHCIIpan) score every
  pair. BigMHC EL then scores only the pairs that can still become binders under the agreement rule, BigMHC IM only the pairs already called binders,
  CD4episcore only peptides that bind some allele. The gate is exact for the rule, so nothing a full run would have found is lost.
- **No funnel**: every model scores every pair; the filtering happens afterwards (slowest).
- **Manual**: you list stages. Stage *k* runs its models on the pairs still alive; its **pass rule** decides what goes on: everything, the pairs the
  stage's tools call a hit (any / majority / all of the tools, with your own cut-off or the strategy's), the best N peptides (or pairs), or the best P %.
  Models of one stage run side by side. A model appears in one stage only. Start from a template (cheap tools first, slow ones on the survivors) and edit.

Every pair in the tables carries the flags: `S1_In, S1_Pass, S2_In, ...` (scored in stage k / went on), `Funnel_Reached` (stages that scored it),
`Stopped_At` (the stage that stopped it, 0 = came through) and `Funnel_Alive`. A pair that was dropped is never a candidate, and the run details list
the real counts of each stage (pairs and peptides in and out, seconds). NetCTLpan and NetChop work on whole proteins, so putting them late saves nothing.

**Re-rank**: a finished run keeps its pair table. *Re-rank* (results page) applies another strategy or other rules to the same predictions in seconds
and saves the result as a new run. If the new rules are looser than the ones the slow tools were gated with, the page says some pairs have no slow-tool score.

**Clusters**: overlapping candidate windows (default 70 % of the shorter peptide, anchored on the best one) collapse onto one representative. Each
peptide table has `Cluster_ID, Cluster_Representative, Cluster_Overlap`; a representative also has `Cluster_Size` and `Cluster_Members` ("SEQ@start; ...").
Click a candidate to see the peptides clustered into it.

## Performance and no hanging

Settings > Performance (also `performance` in the json): `threads` per tool (0 = the tool decides), `parallel_models` (how many models of a stage run at
once, sharing the threads), `nice` (process priority, 5 by default so the browser stays smooth), `stall_seconds` (a tool with no CPU, disk or output
activity for this long is stopped and the run says which one; a merely slow tool keeps computing and is never stopped) and `timeout_minutes` (optional hard
limit per call). Cancel stops every running program. Standard input of every tool is closed, so none can wait for a keypress.

**Prediction cache.** NetMHCpan and BigMHC results are stored per allele and peptide in `<workspace>/cache`. A later run on the same peptides (another
strategy, one more allele, or a rerun after a failure further down the pipeline) computes only what is new. The key includes the tool path and its options.
Switch it off with `performance.cache = 0`; clear it under Projects.

**Known tool faults handled:** PRIME 2.1's C++ program never returns for HLA-C*07:06 (it spins at 100 % CPU), so that allele is skipped for PRIME with a note;
PRIME runs one allele per call with a time limit, so any other allele that hangs is given up on instead of stalling the run.

**Using the whole machine.** Settings > Performance and the *Performance* box of the run form choose a profile: **Maximum** (all cores but one on a big
machine; NetMHCpan, PRIME, MixMHCpred, NetMHCIIpan and CD4episcore run that many programs side by side; BigMHC and MHCflurry split the work over several processes,
each with its share of the threads, as memory allows), **Balanced** (half), **Gentle** (a quarter, low priority) or **Automatic** (Maximum with 16+ cores and 16+ GB free,
else Balanced). Thread counts are derived from the machine and the profile; `threads` in Settings is only an override (0 = automatic). The log of every run states what it used.

**Activity feed (to see which engine is stuck).** While a run is going, the progress card lists, for every engine, the batches finished, running and failed
(average and slowest time), and the batches running right now with their size, a few example peptides, how long they have run, the CPU seconds they used and
how long they have been quiet (green: working, yellow: over a minute, red: over three minutes, "may be stuck"). The log has a line when each batch starts and
ends (`▶ NetMHCpan · 9-mers · A*02:01, B*07:02 — 2,453 peptides (e.g. ...)`, `✓ ... done in 41 s`, `✗ ... stalled`). Stopped, failed or timed-out batches are listed
under *Problems* with the reason, and the record is kept with the run in Projects.

**Progress that covers both classes.** All stages of MHC I and MHC II (and the final regions and report) are on the bar from the start, each weighted by the
seconds it should take (predictions x the tool's speed). The speeds are learned: after every run the measured rate of each tool is stored in
`<workspace>/timings.json`, so the bar and the time left follow the real work from the second run on.

**Resume.** When a class finishes it is saved under a fingerprint of everything that decides it (protein, sizes, alleles, models, funnel, filters, strategy,
population file, engine version). Any later run with the same class settings takes the saved result instead of running that class again: if class II fails or you
cancel, press Run again (or *Resume* in Projects) and MHC I is reused in a second; change only the class II alleles and MHC I is still reused. The files are
hard-linked into the new run, so deleting the old run does not break it. Untick *Reuse finished results* to recompute everything.

**A model that fails does not end the run.** If one tool breaks, hangs or returns nothing, the run logs it (`✗ CD4episcore failed and is skipped: ...`), closes that stage
with the reason, adds a warning to the results and goes on with the other models. A class that finished with a failed model is not saved for reuse, so a rerun tries the
failed model again. Only if every selected model fails does the run fail. NetMHCIIpan scores are cached like NetMHCpan's.

**Conda and the shell-based tools.** tcsh, gawk, perl and R (used by the IEDB bundles, MixMHCpred and PRIME) are started with a clean environment: no `LD_LIBRARY_PATH`,
no conda variables, no perl/R paths. With conda active these programs otherwise load conda's libraries instead of the system's; tcsh prints
`libtinfo.so.6: no version information available`, and perl or R can fail without a message, which appeared as CD4episcore failing with
`loop of ufunc does not support argument 0 of type float`. If you still see it: `perl -v` and `R --version` must work in a plain terminal.

**Class II clusters by binding core.** NetMHCIIpan reports the 9-aa core of each window; candidates whose cores overlap (70 %, anchored on the best one) are one cluster, so the
many 15-25-mers around one core collapse into one. `cluster_by` in the rules (or "Cluster by" in the advanced rules) switches back to whole-peptide overlap. Peptide tables
have `Best_Core, Core_Start, Core_End`.

**DQ presets.** With the population file, the class II presets include *population (DR + DQ)*: the common DRB1 alleles plus the common DQB1 alleles as DQA1/DQB1 pairs. The DQA1
partner is the usual one for that DQB1 haplotype (the file types DQB1 only); HLA-DP has no population data.

## Host-proteome identity (self-similarity)

A candidate that equals, or is one residue away from, a protein the host already makes risks tolerance or autoimmunity. Each candidate peptide is
compared with UniProt's reference proteome of the host (human by default; `host_proteome.organism` = `mouse` for mouse studies):

| Column | Meaning |
|---|---|
| `Host_Self` | `identical` (a 9-mer of the peptide occurs exactly in a host protein), `near` (a 9-mer differs in one residue), `distinct` |
| `Host_Exact_Kmers` | how many of its 9-mers occur exactly (a 15-mer has 7 windows) |
| `Host_Best_Identity` | best fraction of identical residues over any 9-mer window against any host 9-mer (blank = below 7/9) |
| `Host_Best_Protein`, `Host_Best_Window`, `Host_Best_Start` | the closest host match and where it is |

- **Download once:** Settings > Host proteome > Download (about 8 MB, kept in the workspace). Or set `host_proteome.fasta` to your own FASTA (plain or `.gz`).
- **Rule** (Strategy > Adjust the rules > Host peptides): *do not check*, *flag only* (default: columns only), *remove identical 9-mers*, *remove identical and
  1-mismatch*. The Strict strategy removes identical ones. A run that must remove peptides will not start until the proteome is downloaded;
  *flag only* just notes that it was not checked. `host_near_min` (default 8/9) moves the "near" threshold.
- **Search:** the 9-mer unit is the MHC-bound core (the whole peptide for 8-mers); longer peptides are judged by their best 9-mer window. The search is exact
  for matches with up to 2 mismatches (a 9-mer with 2 changes keeps one of its three 3-residue blocks), checked against brute force in the tests. Only
  candidates are checked. The index takes about 8 s to build and a few hundred MB of memory for human, built on first use.
- This checks the sequence of the peptide, not whether the host protein is expressed in a relevant tissue.

## One pipeline: results -> basket -> construct -> web engines -> back

The tabs are not separate tools. An epitope found in a run reaches a construct without being
copied by hand:

1. **Collect.** A class I or class II results table has a **+ Basket** button that takes the rows
   currently shown - after your filter and the "only passing" tick - with the alleles each
   peptide binds. The basket survives switching tabs and reloading, because a construct is
   usually assembled from several runs, and the same epitope added twice is still one entry.
2. **Load.** The Construct tab shows what is in the basket and drops it into the CTL, HTL and
   B-cell boxes, each line already carrying its alleles, which is what coverage is computed from.
3. **Out to the web engines.** VaxiJen and AllerTOP have no API and no offline version, so
   **Export FASTA of the epitopes** writes them named `s1, s2 ...` (and copies them to the
   clipboard). Run them there.
4. **Back in.** Paste the result page into the box and press **Read results**: the scores are
   lined up with the peptides they came from by those names, and the page says how many matched.
   **Drop the non-antigens** then removes everything below the threshold from the boxes - 0.4 is
   VaxiJen's own for the protein model, 0.5 for tumour and some virus models.
5. **Build**, with the construct, its coverage and its junctions recomputed from what survived.

## The B-cell arm: antibody epitopes, from sequence and from structure

The third arm answers "where would antibody bind?", and it is shaped differently from the two T-cell
arms because a B-cell epitope has no MHC and no allele. Its finest grain is **residue x predictor**
rather than peptide x allele, so it has no %Rank, no promiscuity over alleles and no population
coverage, and it does not use `consensus.py` at all (`consensus_b.py` reimplements only the voting
that genuinely transfers, and guarantees the same output contract so regions, the results tables,
**+ Basket** and the downloads consume it unchanged).

Four published propensity scales, all shipped with the engine and needing nothing installed:
**Parker** (hydrophilicity, 7-residue window), **Emini** (surface accessibility, a 6-residue
*product*), **Karplus-Schulz** (backbone flexibility, 7) and **Kolaskar-Tongaonkar** (antigenic
propensity, 7, thresholded at the protein's own mean but never below 1.0).

- Each residue is flagged when enough scales put it above their own threshold (any / majority / all).
  **All four track surface exposure**, so they agree far more often than four independent predictors
  would: "majority of 4" here is weaker evidence than the same phrase on a T-cell arm, and the run
  says so when more than half the protein is flagged.
- Runs of flagged residues become candidates: shorter than the minimum are extended symmetrically,
  longer than the maximum are split into stepped windows, because a 60-residue flagged stretch is not
  one epitope and cannot be synthesised as one. `B_Run_*` and `B_Split_From_Run` record which run each
  came from. Windows truncated at a terminus are marked `Partial_Window`, so a 4-residue mean is never
  passed off as a 7-residue one.
- Candidates reach the **Construct** tab's B-cell box through the same basket as the T arms.

### The structure sub-arm

The scales read sequence alone, so they can only find *linear* epitopes. Turn on **Also predict from
structure** and a second sub-arm runs two external tools over a 3D structure: **ElliPro** (protrusion
from an ellipsoid fit, which also yields conformational patches) and **DiscoTope-3.0** (ESM-IF1
inverse-folding embeddings and a 100-model XGBoost ensemble). Both are separate programs, neither is
bundled, and if neither can run the arm falls back to the scales and says which it could not reach --
an installation with no structure tools still gets a complete B arm, not a failed run.

Coordinates come from whichever route you give, most specific first: an **upload**, an explicit
**UniProt accession**, or the pasted sequence itself -- checksummed with CRC64, looked up in UniProt
and its AlphaFold model fetched. The checksum covers the whole sequence, so a mature chain will not
match its own precursor entry; give the accession in that case, and the alignment carries the
numbering offset for you.

The two sub-arms are **counted separately and never pooled**. Four sequence scales and two structure
predictors answer different questions from different evidence, and a majority across the pool would
let either side outvote the other by arithmetic rather than agreement. `b_require` says how they
combine (`any`, `both`, `sequence`, `structure`), and `B_Concordant` marks residues both sub-arms
flagged -- the most selective view the arm offers.

Two things make this trustworthy rather than merely plausible:

- **Numbering.** Structure residue numbers are the depositor's, not the sequence's. Every structure
  residue is aligned to the pasted sequence and carries the position it maps to, or nothing;
  predictions that cannot be placed are dropped rather than renumbered by assumption. A structure of
  a different protein is refused outright.
- **Confidence.** ElliPro scores *protrusion*, and a predicted model draws its low-confidence regions
  as extended ribbons, which protrude by construction -- so it reliably ranks the coordinates the
  model least believes as its top hits. On the real AlphaFold model of human proinsulin, ElliPro's
  best linear epitope had 36 of its 39 residues below pLDDT 50. With the gate on (the default) those
  votes are withheld, the scores are still reported, and the residues are marked. On a confident model
  it does nothing at all: on the AlphaFold model of hen egg lysozyme (mean pLDDT 98.2) the results are
  identical with it on and off.

Conformational patches are carried as per-residue annotation (`B_Discont_*`), never as peptides:
their residues are contiguous in space, not in sequence, and a linear peptide cut from one does not
reproduce the epitope.

**Three honest limits.** These scales find only *linear* epitopes; conformational ones need the
structure sub-arm, and even then they are reported as annotation rather than as synthesisable
peptides. DiscoTope needs PyTorch and ~1.7 GB of weights, so it is absent from most installations.
And the scales' per-residue values have **not** been
checked against IEDB's own output -- there is no offline reference to check them against. The window
arithmetic and each scale's defining invariant are pinned by `test_bcell.py`; the values are not. One
discrepancy is already known and handled: the Emini table shipped here has a geometric mean of 0.584
rather than the published 0.37, so it is probably not Janin's original table. Because the score is a
product, the normaliser is derived from the table's own geometric mean, which keeps the method's
defining property (a random hexapeptide scores exactly 1.0) true whatever the table holds, so
candidate calling is sound; how Emini ranks one residue against another is not verified, and every run
that uses it says so.

### BepiPred-3.0: a fifth voter, not a fifth sub-arm

The four scales are fixed arithmetic over a sliding window. **BepiPred-3.0** is the other kind of
evidence — ESM-2 650M embeddings behind a trained ensemble — and it is the current state of the art
for linear B-cell epitopes from sequence alone. It is optional and discovered rather than
bundled (academic-use-only, ~2.5 GB of weights), but installing it is one command —
`bash install_tools.sh --only bepipred`, which leaves it where the engine looks with nothing
to configure. See `INSTALL.md` §9a.

It belongs to the **sequence** sub-arm, beside the scales, not beside ElliPro and DiscoTope. It needs
no coordinates, it reads the same pasted protein, and it answers the scales' question. So its vote
joins their agreement count: `B_Seq_Run` reads **5** where it ran and **4** where it did not, and the
agreement rule is applied against that number rather than a fixed one. Installing or removing it
therefore changes the denominator honestly instead of silently changing how hard the rule is to pass.
`B_Scales_Above` and `B_Scales_Run` keep meaning the four scales alone.

On hen egg lysozyme, against the same 8 mapped antibody contacts the structure sub-arm was checked
on, BepiPred is the more selective voter and adding it **sharpens** the sub-arm rather than widening
it. One protein and 8 contacts is a sanity check, not a benchmark:

| view | covers | known contacts | enrichment |
|---|---|---|---|
| the four scales alone | 54.3 % | 8/8 | 1.84× |
| BepiPred-3.0 alone | 39.5 % | 7/8 | 2.21× |
| sequence sub-arm, majority of 5 | 41.1 % | 7/8 | 2.13× |

The scales reach all eight, but by flagging over half the protein. BepiPred misses one and flags a
third less. Which you prefer is a real choice, and the run reports both counts so it stays yours.

Two limits the run reports rather than hides:

- **ESM-2 stops at 1022 residues.** Past that, a long protein is scored by the scales alone, the
  denominator drops back to 4 over the tail, and the warning says how much was covered.
- **The profile is checked, not trusted.** BepiPred's output file carries no position column — row
  order is the only thing tying a score to a residue — so the residue letters it echoes back are
  compared with the input and a mismatch is refused outright. A per-residue profile laid on the
  wrong sequence gives candidates that look entirely reasonable and are wrong.

(The engine also never passes your protein names to it: BepiPred takes the whole FASTA header as its
accession and writes it *unquoted* into a comma-separated file, so a protein called `spike, trimer`
would corrupt the output. It gets generated keys and the profile is mapped back afterwards.)

The structure sub-arm (ElliPro and DiscoTope-3.0, through `epitope-compare`) is described above; see
`DESIGN_BCELL.md` for the design and its open questions.

## The Construct tab: assemble, check, screen

Paste your epitopes (CTL, HTL, B-cell), pick an adjuvant and a tag, and get the assembled
construct with its linkers chosen by type: EAAAK after the adjuvant, AAY between CTL epitopes,
GPGPG between HTL, KK between B-cell, GGGS between blocks and before the tag. CTL epitopes are
ordered so those ending in a favoured proteasomal P1 residue come first. Every piece is coloured
and carries its coordinates.

Then, in the same view:

- **Properties and the design checklist** - length, MW, pI, GRAVY, aliphatic index and the
  Guruprasad instability index (all 400 dipeptide weights), each with the usual threshold.
- **Population coverage per region, not one number.** The share of people carrying at least one
  allele that presents at least one epitope in the construct, for every region in the population
  file, with the weakest region named, because that is where another epitope buys the most.
  Each epitope's own coverage is listed beside it.
- **Junction peptides.** Joining epitopes creates sequence that is in none of them: every window
  crossing a seam. An unintended immunogenic, allergenic or toxic junction is the thing nobody
  checks, so they are enumerated with their positions and what they span.
- **Screen peptides** runs toxicity, allergenicity, allergen homology and IFN-gamma over the
  epitopes, the junctions **and** the whole construct, and marks which is which.

An **India HLA allele frequency file is shipped with the engine** (596 alleles, six regions:
Central, East, North, South, West, Northeast), so coverage works on a fresh install with nothing
to download. Point `population.weights_csv` at another weightage CSV to use a different
population; the regions come from that file's own `f_<region>` columns.

## A wet-lab panel inside a normal run: new and known epitopes in one list

The Pipeline form has an optional **wet-lab panel** box (same format as the Comparison tab).
Fill it and a normal whole-protein run becomes a discovery run anchored to experiment: every
candidate is marked

| `Epitope_Status` | meaning |
|---|---|
| `validated` | this exact peptide was tested and worked |
| `overlaps validated` | shares the core stretch (8-mer class I, 9-mer class II, 6-mer B cell) with one that worked, so it is the same epitope at another offset or length |
| `tested negative` | this exact peptide was tested and did **not** work |
| `novel` | nothing in the panel says anything about it |

so the final candidate list is your new peptides and the known ones **together**, clustered and
ranked as usual. A novel peptide that shares a core with a validated one inherits its
credibility, which is exactly the mixed list that is worth taking into a vaccine design.

**The panel never changes the scan's own ranking.** Five tools (BigMHC-IM, Calis, CD4episcore,
ImmuScope, TLimmuno2) have no absolute scale and vote "top q % of the binders in this run", so a
panel dropped into the run would move the denominator the scan is judged by — invisibly. The
panel peptides are therefore scored by the same models in the same run, but the percentile
baseline is taken from the scan alone and the panel is then placed on that same scale. A run
with a panel ranks the scan identically to a run without one, and the tests assert it. Panel
peptides are not candidates from your protein and never appear in the candidate list.

**The B arm carries a panel too, but only to flag.** Its `B` rows mark its candidates
`validated`, `overlaps validated` (a shared 6-mer: the contact determinant an antibody reads,
not an MHC core) or `tested negative`, and the three rules below move its ranking the same way.
What it does **not** do is score the panel alongside, and it says so in the run's warnings. A
propensity scale reads a residue through a window of its neighbours, so a free 15-mer and the
same fifteen residues sitting inside a 300-residue protein are not scored alike — the free
peptide has two partial windows at its ends and no flanks at all. Putting both in one column
would be two different measurements pretending to be one. For numbers out of a B-cell panel,
use the Comparison tab, which scores the panel and the queries together as free peptides.

**You decide what the flags do** (Pipeline form, or `validated_mode` / `validated_negative` /
`validated_bonus` in the rules):

| A validated epitope | |
|---|---|
| `flag` | columns only, ranking untouched |
| `prefer` *(default)* | wins ties, and peptides that failed sink to the bottom |
| `boost` | its priority score gains `validated_bonus` (the untouched value is kept as `Priority_Score_Raw`) |
| `top` | every validated epitope first, whatever it scored |

| A peptide that failed in the wet lab | |
|---|---|
| `flag` *(default)* | columns only |
| `demote` | priority lowered by `validated_bonus` |
| `remove` | dropped from the candidates |

The likelihood ratio against the panel is reported but **never folded into `Priority_Score`**: it
is computed from the same predictor scores that produced that score, so using it to re-rank
would count the same evidence twice. Whether a peptide worked in a wet lab is *independent*
evidence, and that is what these rules act on.

## The Comparison tab: judging a peptide against wet-lab results

Every predictor here is calibrated against **random** peptides, not against real epitopes: a
NetMHCpan %Rank of 0.4 means "in the top 0.4 % of random peptides for binding", which is not a
probability that anything is immunogenic. The Comparison tab answers the question an absolute
cut-off cannot.

Give it peptides whose wet-lab outcome you know (the **panel**) and the peptides you want judged
(the **queries**). Both are scored **in the same run**, with the same alleles and models, so
nothing differs between them except the peptide. Each query then gets a **likelihood ratio**:
how much more typical its score is of peptides that worked than of peptides that did not —
*strong support* (>= 10x), *moderate* (3-10x), *inconclusive*, or *evidence against* (<= 1/3).

**The panel needs both kinds of peptide.** Peptides that worked, alone, cannot give a
confidence: known epitopes score high, but so does a great deal of junk, so a percentile among
positives only ever flatters the query. With no negatives the tab reports *no baseline* rather
than inventing a number. When exporting from IEDB, keep the **Negative** rows: peptides tested
in the same assays that gave no response are the ideal comparison group.

Panel format, one peptide per line, header optional:

```
class, epitope, alleles (comma separated, optional) [, outcome] [, assay] [, name]
1, GILGFVFTL, HLA-A*02:01, positive
1, AAAAAAAAA, HLA-A*02:01, negative
2, PKYVKQNTLKLATGM, HLA-DQA1*05:01/DQB1*02:01, positive
B, KLVALGINAVAYYRG,, positive, ELISA
```

### B-cell rows

The first cell takes **`B`** (also `b-cell`, `antibody`) for an antibody epitope, and the
Comparison tab has a third arm card for it. There is no allele, so leave that cell empty.
**Say `B` explicitly**: a B-cell epitope and a class II epitope are the same length, so nothing
in the peptide reveals which it is, and a blank class is guessed as class I or II from length.

Two things work differently on this arm, and both follow from the same principle — a tested
peptide is the thing that was tested:

- **Each peptide is scored end to end, exactly as given.** The B arm's normal job is to find a
  flagged *region* inside a protein; doing that to a panel entry would score a shorter peptide
  and call it the same one. `B_Flag_Fraction` then says how much of the peptide the arm
  actually likes, and is usually the most informative column here.
- **The structure sub-arm is off.** ElliPro and DiscoTope need a folded protein, and a free
  peptide from a panel has no structure to look up.

Expect **smaller likelihood ratios than the T arms give on a panel of the same size**.
Propensity and surface exposure are weaker signals than MHC binding, so a ratio near 1 means
the arm could not separate your two groups — not that the peptide is uninteresting. And read
`negative` here as *not an epitope as a free peptide*: most antibodies bind conformational
epitopes, which a linear peptide that failed does not rule out.

A bare list of peptides also works (every row counts as positive and the class is taken from the
length), and a pasted IEDB export is recognised by its header. A class II pair such as
`HLA-DQA1*05:01/DQB1*02:01` is one allele, not two.

Also in the output:

- **Which predictor separates *your* panel** (AUC per tool, measured on your own data): the
  honest way to see which of the eleven to trust for this question, rather than which is
  best-known.
- **What each tool says** about each query, so a verdict can be taken apart.
- **What the numbers cannot tell you**, always shown: published epitopes were often found
  *because* a predictor flagged them and are skewed to well-studied alleles, so recovering them
  is partly circular; "positive" spans assays that ask different questions, and binding is not
  immunogenicity; a small panel gives a noisy baseline.
- If any panel peptide ends up without a score, the run **says the baseline is smaller than the
  panel you gave** instead of quietly reporting a confidence built on what survived.

Each class is compared separately, peptides are used exactly as given (never cut), and nothing
is filtered, so the baseline has no holes.

## Runs are isolated from code changes

A stored run is a finished artefact: updating the engine never changes it.

- **Results are read, not recomputed.** Every table, the run details json and the HTML report
  are written when the run happens and served from the workspace afterwards, so reopening an
  old run after an update (or a restart) returns the same numbers.
- **Each run records the build that produced it**: the `VERSION` string and the git commit
  (`engine_version`, `engine_commit`, `engine_build` in `run.json`, shown in Projects and
  printed in the report). The build is read once when the process starts, not when the run is
  saved, so a run started after *Update now* but before the restart is labelled with the code
  that actually ran it.
- **The reuse cache is keyed on the build.** The fingerprint that lets a later run skip a
  finished class includes the build id, so a class result computed by one version is never
  reused by another: after an update the class is recomputed instead of mixing old results
  into a new run.
- **Re-rank** makes a new run that records its own build and keeps `rerank_of` pointing at the
  run it came from.
- Nothing in the workspace is under git, so `git pull` and *Update now* cannot touch runs.

## Updating the engine from the page

Settings shows the installed version and commit and a **Check for updates** button; when the
repository it was cloned from has something newer, an *Update available* badge appears in the
header. **Update now** fast-forwards the code folder, lists the files that changed, and then the
server has to be restarted (**Restart to finish** does it and reloads the page).

- Only the code folder changes. Runs, settings, caches and the learned timings are in the
  workspace, so **an update never changes a finished run**, and every stored run keeps the
  version and commit it was produced with.
- An update is refused while a run is going, and if you have edited tracked files in the code
  folder yourself (it says which). Untracked files such as `.venv` or `__pycache__` are ignored.
- A copy installed by copying files rather than cloning cannot update itself; the card says so
  and gives the command.
- **Repair / install predictors** sits beside it and re-runs the installer over the models
  folder, with its log live in the page. Updating the code deliberately never touches the
  predictors, so when an update fixes the *installer* it only helps once the installer runs
  again — that button is how. It is also the way to install a predictor you skipped, or to fix
  one that was installed by an older version. It is refused while a run is going.

## Single model and Projects

- **Single model** runs one tool on its own (any of the twelve) and keeps everything it reports, with each peptide's position, sorted by the tool's
  main score. Nothing is combined or filtered, and the code path is the one the pipeline uses, so it is the way to double-check a number. The table
  can be cut by a threshold on any column and downloaded as CSV.
- **Projects** lists every run (pipeline or single) with its date, input, result, state, time and size. Each run is stored in the workspace with the
  exact settings and input, so after a restart you can **Open** it (all tabs, report and downloads work again), **Use settings** as a template for a new
  run, rename it, add a note, star it, download it or delete it. A run that was going when the server stopped is shown as *interrupted*.
- **Where the files are:** `workspace_dir` in Settings (default `<models folder>/engine_workspace`, beside the tools, so replacing the code folder
  does not touch it; `IMMUNOFORGE_WORKSPACE` overrides it; `ENGINE_WORKSPACE` still works). Each run is a folder `runs/<id>/` with `run.json` (input, settings, dates, state, tools used,
  engine version) and its outputs.

## Consensus, agreement and population-weighted ranking

Every run ends with a consensus step (`consensus.py`, tested in `test_consensus.py`) that turns the tools' outputs into one ranked answer.

- **Votes.** Each tool casts one vote per peptide-allele pair. Tools with a percentile against random human peptides (NetMHCpan, MixMHCpred,
  MHCflurry, NetMHCIIpan, MixMHC2pred, PRIME, NetCTLpan) vote at an absolute cut-off (binding %Rank <= 2 for class I, 5 for class II by default).
  BigMHC-EL votes at score >= 0.2. Tools with no absolute scale for immunogenicity (BigMHC-IM, IEDB/Calis, CD4episcore, ImmuScope, TLimmuno2) vote relatively: top q %
  among the plausible binders of the run (needs >= 8 of them, otherwise the tool gives no vote and says so).
- **Agreement** = votes / tools that scored the pair, in total and per group (binding, immunogenicity, processing). A pair is a **binder** when
  enough binding tools agree (strict majority by default); the binding consensus is the **median** %Rank of the percentile tools.
- **Population weighting.** Point `population.weights_csv` (Settings) at an HLA allele weightage CSV (`india_hla_allele_weightage.csv` from the
  Epitope Workbench, or drop it beside the engine folder; env `ENGINE_POPULATION_CSV` also works). A peptide's **coverage** is the share of the
  population carrying at least one allele it is a binder for (Hardy-Weinberg per region, loci independent, regions weighted as in the file).
  The weighted agreement and weighted binding rank use allele frequencies as weights. No file: coverage falls back to the share of your
  chosen alleles, and the page says so. Alleles with no data (HLA-DP, mouse) count in agreement but not in coverage.
- **Priority score** = weighted mean of the peptide's percentile standing in the run on coverage, agreement, binding and immunogenicity
  (0.35 / 0.25 / 0.20 / 0.20). Every component is a column, so any other ranking can be rebuilt in a spreadsheet.
- **Strategies** (Balanced, Strict, Max coverage, IEDB cut-offs, Wide net) state every rule; the "Adjust the rules" box overrides single rules.
  Overlapping windows collapse to one region (70 % overlap with the best one); a greedy **minimum panel** reaches the coverage goal.
- **Funnel & suggestions** show where peptides drop out, what each strategy would give on the same data, what single relaxations would add,
  and which common alleles are missing from your selection.
- **Downloads.** `Master CSV`: one row per peptide x allele, every tool's raw value, every vote, agreement counts, consensus, peptide-level
  coverage / rank / cluster / panel marks, sorted best first. Also peptides, candidates, panel and `run details` (json: the exact rules,
  tools, population and warnings behind the run).

## Install it

```bash
git clone https://github.com/ydv-amit-ydv/public_codes.git
```

```bash
cd public_codes/immunoforge && bash start.sh
```

The first run installs the system packages, the engine's environment and every predictor that
does not need a licence form, then opens <http://localhost:5000>. Later runs just open it.
**NetMHCpan 4.2** is the one you *download* yourself, because DTU make you accept their
licence form; installing it is still one command. They send two files:

```bash
bash install_tools.sh --archive ~/Downloads/netMHCpan-4.2*.Linux.tar.gz \
                      --archive ~/Downloads/data.tar.gz
```

Everything else works without it. `--archive` takes any file you had to fetch by hand — it is
also the way past a download host your network cannot reach — and `--from ~/Downloads` takes
every such file at once. See [`INSTALL.md`](INSTALL.md) §5.0 for the list it recognises, and
the rest of that page for the options, the per-tool steps and the troubleshooting.

```
~/local_engines/        <- the predictors (ENGINE_MODELS_DIR)
    netmhc/             <- the NetMHCpan tarball, extracted anywhere below (even nested)
    bigmhc/  gfeller/  iedb/  ImmuScope/  TLimmuno2/
```

Each predictor runs in its own environment, found by name, so the server never imports torch
or TensorFlow. With no config file the server **discovers everything**:

| What | How it is found |
|---|---|
| NetMHCpan | a file named `netMHCpan` that has a `Linux_x86_64/` folder beside it, anywhere under the models folder (up to 6 levels; shallowest wins) |
| BigMHC | a folder with `src/predict.py` and `models/` |
| BigMHC's Python | `BIGMHC_PYTHON` if set, else the conda env (named like `bigmhc` first) that can import torch, numpy, pandas and psutil |
| Scratch dir | `/tmp/epitope_engine` |

- **NetMHCpan's script is never edited.** DTU's script ships with a placeholder
  `NMHOME`; if it is wrong the server runs a patched copy from the scratch dir
  instead. (Editing it yourself is fine too.)
- To search somewhere else: `ENGINE_MODELS_DIR=/path bash start.sh`.
- The Settings tab shows "In use right now" (what was discovered) and the readiness
  checklist for each model.

## Installing MixMHCpred 3.0 and PRIME 2.1

Both are open GitHub repositories (free for academic use; for-profit use needs a licence from
the Ludwig Institute, see their READMEs). Put them beside the other tools and the engine finds them:

```bash
sudo apt install -y g++ perl                 # PRIME's C++ part and script
mkdir -p ~/local_engines/gfeller && cd ~/local_engines/gfeller
git clone --depth 1 https://github.com/GfellerLab/MixMHCpred.git
git clone --depth 1 https://github.com/GfellerLab/PRIME.git
```

MixMHCpred needs only numpy and pandas, which the engine's own environment already has. PRIME
ships a binary for other systems, so the engine rebuilds `lib/PRIME.x` for Linux the first time
PRIME runs. Settings -> **Test run** checks each one with GILGFVFTL on A*02:01. PRIME calls
MixMHCpred, so selecting PRIME needs MixMHCpred installed.

## Installing MHCflurry

Open source (Apache 2.0), runs on torch, needs Python 3.10+, so it gets its own environment:

```bash
conda create -n mhcflurry python=3.11 -y && conda activate mhcflurry
pip install mhcflurry --extra-index-url https://download.pytorch.org/whl/cpu     # CPU-only torch is enough
mhcflurry-downloads fetch models_class1_presentation                              # 160 MB of trained models
```

The engine finds the environment (one named like `mhcflurry` is tried first), checks that the models are
downloaded, and shows the reason in Settings if not. For peptides cut from a protein it passes 15 residues of
flanking sequence on each side, which is what its processing predictor is designed for.

## Installing NetCTLpan and NetChop (IEDB's bundle)

Both are DTU programs that IEDB redistributes inside its next-generation T Cell Class I standalone
(free for academic and non-profit use; the bundle carries DTU's licence text). The engine drives the
bundle's own `tcell_mhci.py` in its own environment:

```bash
sudo apt install -y tcsh gawk
pip install uv                                    # or: curl -LsSf https://astral.sh/uv/install.sh | sh
mkdir -p ~/local_engines/iedb && cd ~/local_engines/iedb
wget https://downloads.iedb.org/nextgen-tools/tcell_mhci/LATEST/IEDB_NG_TC1-v0.2-beta.tar.gz    # 743 MB; the README in that folder names the current file
tar -xzf IEDB_NG_TC1-v0.2-beta.tar.gz
cd ng_tc1-v0.2-beta && uv sync && source .venv/bin/activate && ./configure
```

Then Settings -> **Test run** on `iedb_bundle`. Notes from testing the real tools:

- **They need the protein.** Cleavage depends on the residues around a peptide, so NetCTLpan and NetChop apply when a
  protein is cut into fragments, not to loose peptides (the form switches them off in that mode).
- **NetCTLpan scores 8-11-mers only**; other lengths get no NetCTLpan score and the page says so.
- **One bundle job per allele.** With several alleles in one job the bundle labels every row with the whole allele
  list, so the engine runs alleles separately (up to 4 in parallel).
- **Stray characters** (a `"` or `*` in a FASTA) make NetCTLpan return nothing for the whole protein, so they are
  replaced by `X` first, with a warning. The bundle's programs also hang if their standard input is left open;
  the engine always closes it.
- Speed (warm, 4 cores): the HEV FASTA (4,901 peptides, 3 alleles) takes about 2.5 minutes through all nine models;
  MHCflurry about 45 s, NetCTLpan about 45 s for 3 alleles (it grows with the number of alleles), BigMHC about 25 s
  per model on the chained pairs. The first run is slower while disk caches fill.

## Settings (optional override, edited live in the GUI)

`immunoforge_config.json` is only needed to override discovery or change options such as
`device`. Copy `config.example.json`; every path there defaults to `"auto"`.

- Settings shows the file in an editor. **Save** validates it (bad JSON or wrong
  types are rejected and the file is left untouched) and applies it on the next
  request, no restart.
- **Test run** predicts GILGFVFTL on A*02:01 end to end. The first BigMHC call loads
  the models from disk and can take minutes on a cold cache; later calls are quicker.
- `IMMUNOFORGE_CONFIG=/path/file.json` points the server at a different file (`ENGINE_CONFIG` still works).

```json
"bigmhc": {"python": "~/miniconda3/envs/bigmhc/bin/python", "home": "~/local_engines/bigmhc/bigmhc"}
```

Each model runs as a subprocess with **its own interpreter**, so the server never
imports torch and BigMHC can live in a separate conda env.

## Layout

```
start.sh                    first-run venv + start
server.py            server + Settings + health checks
common/config.py            immunoforge_config.json load / validate / save; resolves 'auto'
common/discover.py          finds the models beside this folder; patched NetMHCpan copy
common/alleles.py           allele presets and spelling (HLA-A*02:01 vs HLA-A02:01)
MHC1/BA_EL_scripts/         NetMHCpan app (standalone or mounted)
MHC1/Immunogenicity_scripts/ BigMHC runner (CLI) + app
test_server.py              config, server, both wrappers (stubs; optional real BigMHC)
```

Run the tests: `python3 test_server.py`. With real BigMHC:
`BIGMHC_PYTHON=<env python> BIGMHC_HOME=<clone> python3 test_server.py`.

## Known limits

- Jobs live in server memory: restarting the server forgets them (finished CSVs stay in
  `/tmp/epitope_engine/jobs`). Only one job runs at a time.

## IEDB Class I immunogenicity (baseline)

IEDB's "Class I pMHC Immunogenicity" model (Calis et al. 2013, *PLoS Comput Biol* 9:e1003266) is
tiny: a 20-value amino-acid scale times nine position weights, with some positions masked. It is
implemented natively here (`calis_immunogenicity.py`), so there is **nothing to download**.

- **Positions to mask**, as on the IEDB site: *1,2,C Terminal (Default)*, *By allele* (IEDB's
  per-allele table; an allele without an entry falls back to the default and the page says so) or
  *Custom* (1-based positions such as `2,5,9`). Default and Custom give the same score for every
  allele; By allele differs per allele.
- **Verified** two ways: it equals IEDB's own `immunogenicity_predictor.py` (next-generation T Cell
  Class I package v0.2-beta) exactly on 28,000 random peptides over all lengths and mask choices,
  and it reproduces all 11,781 peptide scores in the HEV export produced by IEDB's website
  (maximum difference 0.0). `test_server.py` keeps reference values from both.
- Higher means more immunogenic. IEDB defines no cut-off, so the filter is off by default.
- The constants come from IEDB's package (Non-Profit Open Software License 3.0, La Jolla Institute for
  Immunology); the code here is an independent implementation of the published model.

IEDB's full standalone bundle (<https://downloads.iedb.org/nextgen-tools/tcell_mhci/LATEST/>, 743 MB,
`uv` + Python 3.11) also contains NetMHCpan 4.1/4.2, MHCflurry, NetChop and NetCTL for antigen
processing. It is not needed for anything above; it is the place to look if you later want those.

## MHC class II

Switch **MHC class II** at the top of the Pipeline form. Everything is the same idea as class I (one form, progress,
chaining, filters, per-peptide summary), with its own alleles, models and filters:

| Model | Source | What it gives |
|---|---|---|
| **NetMHCIIpan EL + BA** | DTU's program, run through IEDB's T Cell Class II standalone | EL score and %Rank; BA IC50 (nM) and %Rank. Versions 4.3 (default, newest), 4.2, or *IEDB default* (what IEDB's website returns: it reproduces the scores in IEDB web exports) |
| **MixMHC2pred 2.1** | Gfeller lab, GitHub | %Rank per allele (lower = better). Uses the 12-residue context around peptides cut from a protein |
| **CD4episcore** | IEDB (Dhanda et al. 2018), same standalone | CD4 T-cell immunogenicity percentile of the peptide alone, no HLA needed. **Lower = more immunogenic** |

| **ImmuScope-IM** | Shen et al. 2025, Nat Mach Intell (GPL-3.0; weights CC-BY-4.0), own torch environment | CD4 immunogenicity of a peptide-allele **pair**, 0-1, **higher = more immunogenic**; mean of 10 networks. DR, DQ and DP pairs, peptides up to 21 residues |
| **TLimmuno2** | Wang et al. 2023, Brief Bioinform, own TensorFlow 2.15 environment | The same kind of score from a different network (binding-affinity network feeding an immunogenicity network). The raw score is used; the authors' percentile against 90,001 background peptides is not (slow, and the engine ranks within the candidates anyway) |

- **Alleles:** DR (DRB1/3/4/5), DQ and DP as alpha/beta pairs (`HLA-DQA1*05:01/DQB1*02:01`), and mouse I-A / I-E. Presets: the
  IEDB class II reference panel (27 alleles: 15 DR, 6 DQ, 6 DP), DR only, the 7-allele DR set CD4episcore is built on, and mouse. The
  search box looks through MixMHC2pred's full allele table on the server.
- **Lengths:** 11-25 (default 15). Loose peptides may be 9-30 residues.
- **Chain:** CD4episcore only runs for peptides that pass the binding filters for at least one allele; ImmuScope and TLimmuno2 only score the
  pairs already called binders (they cost 1-5 ms a pair). Each votes in the consensus like the other relative immunogenicity tools: top q %
  of the binders of that allele. Pairs longer than 21 residues, single DQ/DP chains and alleles outside the tools' pseudosequence tables
  (about 5,600 names) are left unscored and the run says so.
- A pair passes when every ticked model scored it and met its filter; an allele a tool does not know cannot pass, and the page
  names it. Class I and class II selections are remembered separately.

### Installing the class II tools

```bash
# MixMHC2pred (open source; free for academic use, for-profit use needs a licence, see its README)
cd ~/local_engines/gfeller
git clone --depth 1 https://github.com/GfellerLab/MixMHC2pred.git && cd MixMHC2pred
mkdir -p PWMdef && for sp in Human Mouse; do
  curl -LO https://mixmhc2pred.gfellerlab.org/data/PWMdef/PWMdef_$sp.zip && unzip -oj PWMdef_$sp.zip -d PWMdef
done        # the git repository has the program but not the allele definitions, and they are
            # version-matched to the model: do not mix two sources in PWMdef/ (INSTALL.md 5.3)

# IEDB T Cell Class II standalone: NetMHCIIpan and CD4episcore (1.6 GB; free for academic and non-profit use)
sudo apt install -y tcsh gawk perl r-base-core    # R and perl are needed by CD4episcore's NN-align
pip install uv
mkdir -p ~/local_engines/iedb && cd ~/local_engines/iedb
wget https://downloads.iedb.org/nextgen-tools/tcell_mhcii/LATEST/IEDB_NG_TC2-v0.2.3-beta.tar.gz   # the folder's README names the current file
tar -xzf IEDB_NG_TC2-v0.2.3-beta.tar.gz && cd ng_tc2-v0.2.3-beta && uv sync
```

ImmuScope and TLimmuno2 each keep their own Python environment (the server never imports torch or TensorFlow). Clone them anywhere under
`~/local_engines/` and make the environments next to them (`.venv` inside the clone is found automatically; `IMMUSCOPE_PYTHON` /
`TLIMMUNO2_PYTHON` or Settings -> `models.immuscope.python` / `models.tlimmuno2.python` override):

```bash
cd ~/local_engines
# ImmuScope-IM: code + weights (149.8 MB) + the pseudosequence table, from the authors' Zenodo record 14810445
git clone --depth 1 https://github.com/shenlongchen/ImmuScope.git && cd ImmuScope
curl -L -o w.tgz https://zenodo.org/api/records/14810445/files/ImmuScope-weights.tar.gz/content && tar -xzf w.tgz && rm w.tgz     # -> weights/IM, EL, CD4
mkdir -p data/raw    # only data/raw/pseudosequence.2023.dat is needed from ImmuScope-data.tar.gz (3 GB): stream it instead of keeping the archive
curl -sL https://zenodo.org/api/records/14810445/files/ImmuScope-data.tar.gz/content | tar -xz --wildcards '*pseudosequence.2023.dat'
find . -name pseudosequence.2023.dat       # if it landed in data/data/raw, move it to data/raw/
python3 -m venv .venv && .venv/bin/pip install torch numpy pandas h5py scikit-learn ruamel.yaml tqdm click   # CPU torch is enough
cd ..
# TLimmuno2: the models are in the repository
git clone --depth 1 https://github.com/XSLiuLab/TLimmuno2.git && cd TLimmuno2
python3 -m venv .venv && .venv/bin/pip install "tensorflow-cpu==2.15.1" "numpy<2" pandas        # TF 2.15 (Keras 2): Keras 3 cannot load these models
```

Their drivers (`MHC2/Immunogenicity_scripts/*_driver.py`) are what the engine runs inside those environments: the repositories only ship
training or file-mode scripts. TLimmuno2's driver gives exactly the numbers of the repository's own script (checked); ImmuScope's builds the
tensors the way its data pipeline does and averages the 10 IM networks like its test script. A 20,000-pair benchmark on 4 threads took
about 95 s for ImmuScope and 40 s for TLimmuno2 (including about 20 s TensorFlow start-up).

Then Settings -> **Test run** on `mixmhc2pred`, `iedb_bundle_ii`, `immuscope` and `tlimmuno2`. Notes from testing the real tools:

- **CD4episcore returns nothing ("loop of ufunc does not support argument 0 of type float")** has two causes in IEDB's v0.2.3-beta bundle, both seen on a
  Core Ultra 9 / WSL machine:
  1. `src/imscore.py` line 45 builds the R path from bytes, giving `-R b/usr/bin/R`. Fix:
     `sed -i 's|R_path = subprocess.check_output("which R", shell=True).rstrip()$|R_path = subprocess.check_output("which R", shell=True).rstrip().decode()|' src/imscore.py`
     (run it once only; `grep -n "R_path =" src/imscore.py` must show a single `.decode()`).
  2. NN-align's old statically linked binaries (`src/nnalign/bin/Linux_x86_64/*`, built for kernel 2.6) segfault on very new Intel CPUs
     ("Segmentation fault" before "Uploaded 0 peptides"). Run them through qemu: `sudo apt install qemu-user`, then replace each ELF file `X` by
     a wrapper `exec qemu-x86_64 "$(dirname "$0")/X.real" "$@"` and keep the original as `X.real`.
  Check by hand: `PKYVKQNTLKLATGM` with DRB1*01:01 must give CD4episcore 96.32.
- **`peptide_list` input fails** in the class II standalone (v0.2.3-beta), even in its own README example, and CD4episcore only
  accepts a protein. The engine sends every loose peptide as its own one-window sequence, grouped by length, which gives
  identical numbers (checked: 120 peptides reproduce IEDB's website CD4episcore scores exactly).
- **An unknown allele returns an empty table and no error** from NetMHCIIpan, and MixMHC2pred stops with a message and no output
  file; the engine checks alleles first and reports the ones it skipped.
- IEDB's "combined" immunogenicity method fails in this standalone and is not used.
- Speed (HA protein, 205 peptides, 8 alleles, three models): about 14 seconds.

