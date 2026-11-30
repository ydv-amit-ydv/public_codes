# Protein_Protein_validator

One Python file (`af3_tool.py`) that checks whether **AlphaFold 3** predictions are
stable enough to use, and whether runs of different sequences (variants, genotypes,
constructs, complexes) **really differ** or only differ by run-to-run noise.

It works with AlphaFold Server downloads (`fold_<job>_model_<n>.cif`,
`summary_confidences`, `full_data`, `job_request`) and with local AlphaFold 3 output
(`seed-<s>_sample-<k>/` folders). Files can be buried anywhere in a folder tree.

## Install

```bash
pip install numpy matplotlib flask
```

`numpy` is required. `matplotlib` is for plots and `flask` is for the GUI; the
command line works without them.

## Use

```bash
python af3_tool.py                          # web GUI at http://127.0.0.1:5000
python af3_tool.py <dir> [<dir> ...]        # analyse folders (searched recursively)
python af3_tool.py crawl <root>             # list every AlphaFold run below <root>
python af3_tool.py crawl <root> --filter hev --analyze   # find, then analyse together
python af3_tool.py analyze -h               # all thresholds
```

The GUI has three parts:

- **Find runs.** Searches a folder or drive for AlphaFold runs at any depth,
  skipping system, hidden and program folders. Runs with identical input sequences
  get the same coloured group tag. Tick the runs you want, or click a tag to select
  that group, then **Analyze selected**.
- **Analyze a folder.** Type, browse to or upload a folder; it is searched recursively.
- **Results.** Tabs for the overview, each sequence set, the set-to-set
  comparisons, a sortable model table, the full text report and downloads.

The server only listens on `127.0.0.1`.

## What it decides

1. **Sequence sets.** Jobs with identical chains are pooled (repeat runs, other
   seeds). Different sets are aligned and labelled near-identical, homologous or
   distinct. It warns about reused seeds, single-seed sets and duplicate files.
   Residues are renumbered from job names such as `*_112_608`.
2. **Within each set.** The spread of ranking score, pTM, ipTM, pLDDT and PAE, and
   how much the models agree: pairwise TM-score, RMSD, confident-core RMSD (pLDDT
   ≥ 70), CA-lDDT and per-residue RMSF. Verdicts:
   - STABLE
   - STABLE CORE
   - CONSISTENT BUT LOW CONFIDENCE
   - UNSTABLE / UNRELIABLE
3. **Between related sets.** A difference is **MEANINGFUL** only if a permutation
   test gives p < 0.05 *and* the difference is larger than the full within-set
   spread. It also compares structure within sets against between sets, and lists
   residue regions whose pLDDT or position changes beyond the noise, with the
   substitutions nearby.

Outputs go to `<folder>/af_consistency_report/`, or to
`~/AF3_consistency_reports/<time>/` when several folders are analysed together:
`report.txt`, `summary.json`, CSV tables and PNG plots.

## Caveats

The 5 samples from one seed share the same trunk computation, so p-values
computed over them are optimistic. Confirm a difference with at least 3 seeds per
sequence. pLDDT and pTM measure confidence, not accuracy.
