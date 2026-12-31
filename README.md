# public_codes

## immunoforge

A local, offline workbench for designing and assessing an immunogen. It is one
application with several modules, all in one GUI:

| Module | Does |
|---|---|
| **Pipeline / Single model** | Eleven MHC epitope predictors, fused into one ranked peptide list |
| **Construct** | Assemble chosen epitopes into a vaccine construct, with linkers and screening |
| **Comparison** | Several antigens or settings side by side |
| **Simulation** | What the immune system does with those epitopes over months: T cells, B cells, class switching, affinity maturation, memory, boost response |
| **Sim compare** | Several formulations, doses or antigens on one axis, with +ve/&minus;ve control presets |
| **Evidence** | Whether the simulation works, drawn: the model's prediction against real human subjects, performance on pathogens it has never seen, and the limits stated plainly |
| **Projects / Settings** | Stored runs, per-module install and update, health checks |

It was previously called the Epitope Filter Engine. The name changed when it
stopped being only an epitope filter; an existing install keeps working, and
its settings file, workspace and conda environment are all still found under
their old names.

### Epitope prediction

**Eleven MHC epitope predictors** side by side, fused into one ranked peptide
list — both T-cell arms in one job:

- **MHC class I (CTL/CD8):** NetMHCpan 4.2, MixMHCpred 3.0, MHCflurry 2, PRIME 2.1,
  BigMHC EL + IM, NetCTLpan 1.1, NetChop 3.1, IEDB/Calis immunogenicity (built in)
- **MHC class II (HTL/CD4):** NetMHCIIpan 4.3/4.2, MixMHC2pred 2.1, CD4episcore,
  ImmuScope-IM, TLimmuno2

Each tool votes per peptide-allele pair; the engine reports agreement, population-weighted
coverage (HLA frequencies), a priority score, CTL+HTL regions, a host-proteome self-check,
a minimum allele panel, and a self-contained HTML report. It finds the models on disk
automatically and runs each one in its own interpreter.

**The predictors are not included and not redistributed here** — each has its own licence.

Quick start on Linux / WSL — clone, one command, done:

```bash
git clone https://github.com/ydv-amit-ydv/public_codes.git
```

```bash
cd public_codes/immunoforge && bash start.sh
```

The first run installs everything it can and opens the engine on <http://localhost:5000>;
later runs just open it. The one exception is **NetMHCpan 4.2**, which needs DTU's licence
form — the engine runs without it and tells you where to put it.

Full details, and every step by hand: [`immunoforge/INSTALL.md`](immunoforge/INSTALL.md).
What each model gives and how the consensus works: [`immunoforge/README.md`](immunoforge/README.md).

## immune_sim

A dynamic model of the immune response, in the spirit of **C-ImmSim**, driven by
predicted epitopes and by **vaccine platform physiology**. Give it an antigen and a
formulation — mRNA-LNP, circRNA, saRNA, protein + AS01, adenovirus, live attenuated —
and it simulates the T cell, B cell and antibody response over months: priming, class
switching, affinity maturation, memory, and the faster, larger response to a boost.

It reads epitopes straight from an **`immunoforge` run** (the preferred path —
eleven fused predictors beat anything trained here), and falls back to its own
IEDB-trained models (67,365 affinity records) when the engine has not been run. The circRNA platform pairs with **`circrna_opt`** in this repo.

```bash
cd immune_sim
python3 simulate.py --engine ../immunoforge/engine_workspace/runs/<run_id> --platform mrna_lnp
python3 simulate.py --list-platforms
python3 test_platforms.py     # 10 wet-lab benchmark comparisons
```

Ten benchmarks hold the model to documented findings — mRNA beats protein on CD8
(18,806 vs 3), alum is Th2 while AS01 is Th1, circRNA expresses longer than linear mRNA,
saRNA is dose-sparing, anti-vector immunity blunts a homologous adenoviral boost.
Kinetics are calibrated against nine quantitative immunological targets (all met).

**Validated** against real data, out-of-sample: epitope prediction on 7 unseen pathogens
(leave-one-pathogen-out, median ROC-AUC 0.769 class I), and boost antibody kinetics
against **CMI-PB** — 166 adults given a Tdap boost, with subjects split so evaluation
uses only held-out people. Platform comparisons are *not* validated against data; they
reproduce published directions. Every claim is graded A-D in
[`immune_sim/VALIDATION.md`](immunoforge/immune_sim/VALIDATION.md).

Details: [`immune_sim/README.md`](immunoforge/immune_sim/README.md).

## circrna_opt

`circopt` — a dual-species, structure-aware CDS optimiser for **circRNA vaccines**. It
redesigns the coding sequence of a circular RNA using synonymous codon changes only, so the
protein never changes, while balancing **mouse and human** codon adaptation against secondary
structure folded in **circular mode** (ViennaRNA `--circ`). IRES, UTRs and spacers are declared
as protected regions and are never edited.

Plain Flask + HTML (no Streamlit), a CLI, and 28 unit tests.

Quick start on Linux / WSL:

```bash
git clone https://github.com/ydv-amit-ydv/public_codes.git
cd public_codes/circrna_opt

conda create -y -n circopt python=3.11 && conda activate circopt
conda install -y -c conda-forge -c bioconda derna      # optional seed/comparison arm
pip install -r requirements.txt

python -m circopt.cli selftest
python -m circopt.app                                   # http://localhost:5000
```

Full instructions: [`circrna_opt/README.md`](circrna_opt/README.md) and
[`circrna_opt/INSTALL.md`](circrna_opt/INSTALL.md).

## home_designer

**Home Designer**: our own floor-plan and interior design tool. You draw walls (exterior and interior, typed
exact lengths) and rooms, furnish them from a 337-item catalog, annotate places with notes, and see it all in 3D with real
photo textures, ambient occlusion and real CC0 3D models from Poly Haven. You can also trace over a sketch or photo.
Designs are saved as JSON in `home_designer/designs/` so they're versioned in git. Only Python 3 is needed.

```bash
cd public_codes/home_designer && bash start.sh      # http://127.0.0.1:8765
```

Details: [`home_designer/README.md`](home_designer/README.md).

## Protein_Protein_validator

One-file tool (CLI + local web GUI) that finds AlphaFold 3 runs anywhere on disk,
groups them by sequence, checks whether each prediction is stable across
models and seeds, and tests whether differences between related sequences
exceed run-to-run noise.

```bash
pip install numpy matplotlib flask
python Protein_Protein_validator/af3_tool.py        # GUI at http://127.0.0.1:5000
```

Details: [`Protein_Protein_validator/README.md`](Protein_Protein_validator/README.md).

## OpenPrism (moved)

**OpenPrism** — the open-source scientific graphing and statistics workbench — now has its own repository:
**https://github.com/ydv-amit-ydv/openprism**

```bash
git clone https://github.com/ydv-amit-ydv/openprism.git
cd openprism
python3 start.py --new --new --new --newserveruserdata ~/openprism-data
```

## scotland_yard

The board game **Scotland Yard**, online for 2 to 6 players. A small Flask server keeps
the secret of where Mr. X is, deals the tickets and checks every move; everyone plays in
the browser and joins through a lobby.

```bash
cd public_codes/scotland_yard && bash start.sh
```

Details: [`scotland_yard/README.md`](scotland_yard/README.md).
