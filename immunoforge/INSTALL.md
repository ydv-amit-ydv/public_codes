# Installing the Immunoforge

## Clone it, run one command, done

```bash
git clone https://github.com/ydv-amit-ydv/public_codes.git
```

```bash
cd public_codes/immunoforge && bash start.sh
```

That is the whole installation. The first run:

- installs the system packages the shell-based predictors need (it asks once, with sudo),
- makes the engine's own environment (conda if you have it, otherwise a virtualenv),
- installs `uv`, then downloads and sets up **every predictor that can be installed without
  a licence form** — MixMHCpred, PRIME, MixMHC2pred, BigMHC, MHCflurry, ImmuScope, TLimmuno2
  and both IEDB bundles (NetMHCIIpan, CD4episcore, NetCTLpan, NetChop),
- applies the CD4episcore fix that release needs,
- and opens the engine on <http://localhost:5000>.

Every run after that just opens the engine, in a second. Re-running is always safe: anything
already installed is skipped.

**One thing you must do by hand: NetMHCpan 4.2.** DTU require you to accept their licence on
their own site, so no script may download it. Get the Linux version from
<https://services.healthtech.dtu.dk/services/NetMHCpan-4.2/>, extract it anywhere under
`~/local_engines`, and the engine finds it. Everything else works without it, and the first
run tells you this again at the end. See §6.1.

```
Options you will probably never need:
  bash start.sh --light        skip the two big IEDB bundles (~2.4 GB)
  bash start.sh --no-setup     just start, skip the first-run install
  bash start.sh --setup-only   install, do not open the server
  bash start.sh --redo-setup   run the install again
  bash start.sh --dir DIR      put the predictors somewhere else
  bash start.sh --dry-run      print what the install would do, change nothing
```

Allow about **20 GB** of disk, or about 4 GB with `--light`. The predictors go in
`~/local_engines` (or beside the clone, if you already had them there).

**Written for Ubuntu, including WSL2**, which is what it is developed and tested on. On WSL,
read §2.1 first — where you put the files matters a great deal for speed. macOS runs the
engine but not DTU's Linux binaries (NetMHCpan, NetMHCIIpan, NetCTLpan, NetChop).

---

## The rest of this page

You do not need it to install. It is here for when something breaks, or when you want to do a
step yourself.

The engine is a small Flask app and **contains no predictors**. Each one is third-party
software with its own licence, installed separately, which the engine finds on disk and runs
as a subprocess **in its own environment** — so torch, TensorFlow and the two IEDB bundles
never have to agree about anything.

| | |
|---|---|
| §2 | WSL2, and the system packages the installer puts in |
| §3 | conda (optional, but the smoother path) |
| §4 | the engine itself, and where everything lives |
| §5 | each open-licence predictor by hand |
| §6 | **NetMHCpan** and the IEDB bundles |
| §7 | **verify every model** |
| §8 | troubleshooting the faults we actually hit |
| §9–12 | optional data, variables, updating, licences |

---

## 2. WSL2 and system packages

### 2.1 WSL2

In **Windows PowerShell as administrator**:

```powershell
wsl --install -d Ubuntu-22.04
```

Then open *Ubuntu* from the Start menu and create your user. Check you are on WSL **2**
(`wsl -l -v` in PowerShell must show `VERSION 2`; `wsl --set-version Ubuntu-22.04 2` fixes
it).

Three WSL things that matter here:

**Keep everything in the Linux filesystem.** Install the engine and the tools under your
Linux home (`~/public_codes`, `~/local_engines`) and **never under `/mnt/c/...`**. Crossing
to the Windows drive is 10–50× slower for the many small reads these tools do, and it does
not preserve the execute permission that DTU's and IEDB's shell programs need. To reach
your results from Windows, go the other way: type `\\wsl$\Ubuntu-22.04\home\<you>` in
Explorer, or run `explorer.exe .` from the folder.

**Give WSL enough RAM.** BigMHC, MHCflurry, ImmuScope and TLimmuno2 each load a neural
network; the default WSL allowance can be too small on a 16 GB machine. Create
`C:\Users\<you>\.wslconfig`:

```ini
[wsl2]
memory=12GB
processors=8
swap=4GB
```

Then `wsl --shutdown` in PowerShell and reopen Ubuntu. The engine's *Performance* profile
(Settings) chooses **Maximum** automatically with 16+ cores and 16+ GB free, so what you
grant here decides how parallel the runs are.

**localhost just works.** WSL2 forwards it, so the server started in Ubuntu is reachable at
<http://localhost:5000> from Windows with no extra setup. It binds `127.0.0.1` only, so it
is not exposed to your network.

### 2.2 System packages

```bash
sudo apt update && sudo apt install -y \
    git curl wget unzip \
    g++ perl tcsh gawk r-base-core
```

| Package | Needed by |
|---|---|
| `git`, `curl`/`wget`, `unzip` | fetching everything |
| `g++` | PRIME (the engine rebuilds its C++ binary for Linux on first use) |
| `perl` | PRIME's script, and CD4episcore's NN-align |
| `tcsh`, `gawk` | the IEDB bundles (NetCTLpan, NetChop, NetMHCIIpan, CD4episcore) |
| `r-base-core` | CD4episcore's NN-align |
| `qemu-user` | only if CD4episcore segfaults on a very new Intel CPU — §8.1(b) |

`uv` is needed by both IEDB bundles (§6.2, §6.3) and is not an apt package:

```bash
curl -LsSf https://astral.sh/uv/install.sh | sh
```

Reopen the shell afterwards so `uv` is on `PATH`.

---

## 3. conda (Miniforge)

**Miniforge** is the recommended installer: it is conda with `conda-forge` as the default
channel, and it avoids the licensing question around Anaconda's own `defaults` channel for
commercial and large-organisation use. Any conda (Miniconda, Anaconda, Mambaforge) works.

```bash
curl -L -o /tmp/miniforge.sh "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh"
bash /tmp/miniforge.sh -b -p ~/miniforge3
~/miniforge3/bin/conda init bash
exec bash -l                       # reload the shell so `conda` works
conda --version
```

If you would rather not have conda activate its base environment in every shell:

```bash
conda config --set auto_activate_base false
```

**The engine does not need conda to be active.** It locates each tool's environment by
name, so you never have to activate anything before a run — see §7.

> **No conda, or you prefer virtualenvs?** Everything below works with
> `bash install_tools.sh --venv`, which makes a `.venv` inside each tool's folder instead.
> The one place conda is genuinely easier is TLimmuno2, which needs Python ≤ 3.11
> (§5.7) — and the installer handles that case on its own now, by having uv fetch a
> standalone CPython 3.11. Skip to §4.

### 3.1 `CondaToSNonInteractiveError` — already handled, and what it is

On a stock **miniconda** (not Miniforge) you may have seen every environment-building step
fail at once with:

```
CondaToSNonInteractiveError: Terms of Service have not been accepted for the following channels.
    - https://repo.anaconda.com/pkgs/main
    - https://repo.anaconda.com/pkgs/r
```

Anaconda put their own channels behind a Terms of Service gate that refuses
non-interactive use until it is accepted. One refusal took out six steps of
`install_tools.sh` in a single run: BigMHC, MHCflurry, ImmuScope, TLimmuno2, BepiPred and
the safety screens.

**You do not need to do anything about this.** The installer asks for
`--override-channels -c conda-forge`, which has no such gate, is where these packages
belong, and is what a Miniforge install already defaults to. And if conda refuses anyway
— for this or any other reason — the tool gets a plain virtualenv instead of being lost;
the engine finds either, so nothing downstream can tell the difference.

If you *want* conda environments and your conda is pinned to the Anaconda defaults, accept
them once:

```bash
conda tos accept --override-channels --channel https://repo.anaconda.com/pkgs/main
conda tos accept --override-channels --channel https://repo.anaconda.com/pkgs/r
```

---

## 4. The engine itself

```bash
git clone https://github.com/ydv-amit-ydv/public_codes.git ~/public_codes
cd ~/public_codes/immunoforge
conda env create -f environment.yml          # creates "epitope-engine": python 3.11, flask, pandas

If you created that environment before the Simulation module was added, it
has only flask and pandas and the simulator's Install will say so under
**Settings &rarr; Immune simulation**. Either press Install, which installs
what is missing into the same interpreter, or do it yourself:

```bash
conda run -n immunoforge python -m pip install numpy scipy scikit-learn
```
```

```bash
ENGINE_MODELS_DIR=~/local_engines bash start.sh
```

`start.sh` prints the interpreter it chose and picks it in this order:

1. `$ENGINE_PYTHON`, if you set it
2. the conda environment that is **currently active**, if it has flask and pandas
3. the conda environment named **`epitope-engine`**, active or not ← the normal case
4. `./.venv`, which it creates with flask and pandas if nothing else is found

So `conda activate epitope-engine` is optional. Put the models directory in your profile
and even that argument goes away:

```bash
echo 'export ENGINE_MODELS_DIR=~/local_engines' >> ~/.bashrc
```

Open <http://localhost:5000>. It already works: **IEDB class I immunogenicity (Calis 2013)**
is implemented natively in the engine, so it needs no download and is the one model that is
ready before you install anything. Settings lists every other model as not installed, with
the reason.

### Where things live

```
~/local_engines/                 <- ENGINE_MODELS_DIR: searched for the tools
    netmhc/                      NetMHCpan 4.2             §6.1  (DTU licence form)
    bigmhc/                      BigMHC clone              §5.4
    gfeller/
        MixMHCpred/              MixMHCpred 3.0            §5.1
        PRIME/                   PRIME 2.1                 §5.2
        MixMHC2pred/             MixMHC2pred 2.1           §5.3
    iedb/
        tc1/                     NetCTLpan + NetChop       §6.2  (743 MB)
        tc2/                     NetMHCIIpan + CD4episcore §6.3  (1.6 GB)
    ImmuScope/                   ImmuScope-IM              §5.6
    TLimmuno2/                   TLimmuno2                 §5.7
    engine_workspace/            runs, caches, learned timings, host proteome

~/public_codes/immunoforge/     <- the engine; `git pull` to update
```

**The folder names do not matter.** Discovery searches for each tool by the files inside it
(a `netMHCpan` script beside `Linux_x86_64/`, `src/predict.py` beside `models/`, and so on),
up to 6 levels deep, shallowest match wins. Conda environments are found by name. An
explicit path in `immunoforge_config.json` always overrides discovery.

Your runs and settings live in `engine_workspace/`, **outside** the code folder, so
updating or replacing the engine never touches them.

---

## 5. The open-licence predictors — one command

```bash
cd ~/public_codes/immunoforge
bash install_tools.sh
```

That clones and sets up seven predictors, each in its own conda environment named after it,
into `~/local_engines`:

| Environment | Tool | Class |
|---|---|---|
| *(none needed)* | MixMHCpred 3.0 | I |
| *(none needed)* | PRIME 2.1 | I |
| *(none needed)* | MixMHC2pred 2.1 | II |
| `bigmhc` | BigMHC EL + IM (torch) | I |
| `mhcflurry` | MHCflurry 2 (torch) | I |
| `immuscope` | ImmuScope-IM (torch) | II |
| `tlimmuno2` | TLimmuno2 (TensorFlow 2.15) | II |

Useful flags: `--dry-run` (print, change nothing), `--only bigmhc,tlimmuno2`,
`--dir /other/path`, `--venv` (virtualenvs instead of conda), `--iedb` (also §6.2 and §6.3),
`--archive FILE` and `--from DIR` (§5.0). Re-running skips whatever is already there, so it
is safe after a failure.

All seven are free for academic use. The three Gfeller lab tools require a licence from the
Ludwig Institute for for-profit use — see each repository's README.

### 5.0 When a download will not work: `--archive`

Two different things send you to a browser, and both end the same way — a file sitting in
your Downloads folder that the installer can take from there.

**A host your network cannot reach.** This is not hypothetical: on one install
`mixmhc2pred.unil.ch` simply never answered, and because curl's *own* connect timeout is
five minutes and `--retry` repeats it, the step sat there for a quarter of an hour looking
hung before failing:

```
curl: (28) Connection timed out after 300383 milliseconds
curl: (28) Connection timed out after 300585 milliseconds
curl: (28) Connection timed out after 300552 milliseconds
```

Downloads now give up after 25 seconds of silence and tell you which file to fetch by hand.

**A licence form.** NetMHCpan and NetMHCIIpan are DTU's, and you must accept their terms
yourself; no script may ever fetch those two (§6.1, §6.3).

Either way:

```bash
bash install_tools.sh --archive ~/Downloads/netMHCpan-4.2dstatic.Linux.tar.gz \
                      --archive ~/Downloads/data.tar.gz
```

Everything after the download is done for you: where it goes, unpacking it, the execute bits
a copy off a Windows drive loses, the data folder DTU's readme puts one level too high, and
the environment. `--archive` is repeatable, and `--from ~/Downloads` installs every file in a
folder that the script recognises, leaving the rest of the folder alone.

| What you downloaded | Recognised as |
|---|---|
| `netMHCpan-4.2*.Linux.tar.gz` | the class I program (§6.1) |
| `netMHCIIpan-4.3*.Linux.tar.gz` | a DTU class II standalone, if you have one — the engine normally gets NetMHCIIpan from the IEDB bundle instead (§6.3) |
| `data.tar.gz` | whichever of those two it belongs to |
| `PWMdef_Human.zip`, `PWMdef_Mouse.zip` | MixMHC2pred's allele definitions (§5.3 — read the note there on mixing versions) |
| `IEDB_NG_TC1-*.tar.gz` | the IEDB class I bundle (§6.2) |
| `IEDB_NG_TC2-*.tar.gz` | the IEDB class II bundle (§6.3) |
| `BepiPred-3.0*.zip` | the B-cell sequence predictor (§9a) |

Files are recognised by name. If a name has been changed, say what it is:
`--archive netmhcpan-data=/path/to/whatever.tar.gz`. Anything it does not recognise is
reported and **nothing is installed** — a mistyped path stops the run immediately rather
than surfacing twenty minutes into it. An archive holding a path that would write outside
the folder it unpacks into is refused outright, before it is unpacked.

The rest of this section is what the script does, if you would rather do it by hand or need
to repair one tool.

### 5.1 MixMHCpred 3.0 — class I presentation

```bash
mkdir -p ~/local_engines/gfeller && cd ~/local_engines/gfeller
git clone --depth 1 https://github.com/GfellerLab/MixMHCpred.git
```

Needs only numpy and pandas, which the engine's own environment already has. Nothing to
build, no environment of its own.

### 5.2 PRIME 2.1 — class I immunogenicity

```bash
cd ~/local_engines/gfeller
git clone --depth 1 https://github.com/GfellerLab/PRIME.git
```

PRIME **calls MixMHCpred**, so §5.1 is a prerequisite. The repository ships a binary for
other systems; the engine rebuilds `lib/PRIME.x` for Linux the first time PRIME runs, which
is why `g++` is in §2.2.

### 5.3 MixMHC2pred 2.1 — class II presentation

The repository ships the program but **not** the allele definitions, which are a separate
download — and the one download in this whole page that has actually failed in the field.
The installer tries three sources in order and records which one it used:

1. `https://mixmhc2pred.gfellerlab.org` — the host the project's own README and `NEWS.md`
   name. Today it redirects to the one below, so the two are the same machine; it is listed
   first because it is the documented name and the one that will follow the server if it
   ever moves.
2. `https://mixmhc2pred.unil.ch` — where that redirect currently lands.
3. **The project's own GitHub release**, which is the only copy of these files that is not
   on the Gfeller server, and so the only one that is really a mirror. Its zip carries the
   **human** alleles; the other species are on the website only. The asset is not named in
   the script — release asset names have changed between versions — so the GitHub API is
   asked what the latest release actually carries.

Then `--archive`, as a last resort (§5.0). Point it somewhere else entirely with
`PWM_BASE="https://my-lab-mirror/copy https://mixmhc2pred.unil.ch"`, a space-separated list
of base URLs each serving `/data/PWMdef/PWMdef_<species>.zip`.

By hand:

```bash
cd ~/local_engines/gfeller
git clone --depth 1 https://github.com/GfellerLab/MixMHC2pred.git && cd MixMHC2pred
mkdir -p PWMdef
for sp in Human Mouse; do
  curl -LO https://mixmhc2pred.gfellerlab.org/data/PWMdef/PWMdef_$sp.zip
  unzip -oj PWMdef_$sp.zip -d PWMdef && rm PWMdef_$sp.zip   # -j matters: the zip holds a
done                                                       # PWMdef_Human/ folder, and the
                                                           # engine wants the .txt files flat
```

Without `PWMdef/` the engine reports MixMHC2pred as not ready and names this URL, and a run
that selects it is refused with that reason instead of failing silently.

#### One source fills that folder, and it is never topped up

**This is the part to read before adding a source of your own.** These definition files are
version-matched to the model. MixMHC2pred tracked them in git until v2.0.2 removed them, so

```bash
git checkout v2.0.RC -- PWMdef      # 6,889 files, every species, no download — do not
```

looks like a free offline mirror. It is not. Those are the **2.0** PWMs; the engine installs
the retrained **2.1** model. The file names are identical (`PWMdef/DRB1_01_01.txt`), the
format is identical, and MixMHC2pred loads them without a word of complaint. Every `%Rank`
would then come from one version's PWMs under another version's model, and nothing
downstream — not the engine, not the consensus, not you — could tell. It is a wrong answer
wearing the clothes of a right one, which is why the installer will not use it and
`test_install.py` fails if someone adds it later.

The same reasoning applies to mixing sources: a `PWMdef/` folder that already holds
definitions is **left exactly as it is**, even when a newer source is reachable, because a
half-replaced folder scores some alleles against one version and some against another.
`PWMdef/.source` records where the files came from and when, and the installer prints it.
To change source, delete the folder and run again:

```bash
rm -rf ~/local_engines/gfeller/MixMHC2pred/PWMdef
bash install_tools.sh --only mixmhc2pred
```

### 5.4 BigMHC — class I eluted ligand and immunogenicity

```bash
cd ~/local_engines
git clone --depth 1 https://github.com/KarchinLab/bigmhc.git
conda create -y -n bigmhc python=3.11
conda run -n bigmhc pip install torch --index-url https://download.pytorch.org/whl/cpu numpy pandas psutil
```

The CPU build of torch is enough. The engine looks for an interpreter that can import
`torch, numpy, pandas, psutil`, preferring a conda environment whose name contains
`bigmhc`; `BIGMHC_PYTHON` overrides.

BigMHC is the slowest model (about 26 s to start plus 9 ms per peptide-allele pair, for each
of EL and IM), which is why the engine chains it: EL scores only pairs that can still become
binders and IM only pairs already called binders.

### 5.5 MHCflurry 2 — class I affinity, processing, presentation

Apache 2.0, needs Python ≥ 3.10 and torch:

```bash
conda create -y -n mhcflurry python=3.11
conda run -n mhcflurry pip install mhcflurry --extra-index-url https://download.pytorch.org/whl/cpu
conda run -n mhcflurry mhcflurry-downloads fetch models_class1_presentation     # 160 MB
```

MHCflurry has no repository to clone, so the environment is the whole install — another
reason the conda path is tidier here. With `--venv` you must set
`MHCFLURRY_PYTHON=~/local_engines/mhcflurry-env/bin/python`, which the script tells you.

The engine checks that the models are downloaded and says so in Settings if they are not.
For peptides cut from a protein it passes 15 residues of flanking sequence on each side,
which is what the processing predictor expects.

### 5.6 ImmuScope-IM — class II immunogenicity per peptide-allele pair

Code (GPL-3.0) plus weights (CC-BY-4.0) from the authors' Zenodo record 14810445:

```bash
cd ~/local_engines
git clone --depth 1 https://github.com/shenlongchen/ImmuScope.git && cd ImmuScope

curl -L -o w.tgz https://zenodo.org/api/records/14810445/files/ImmuScope-weights.tar.gz/content
tar -xzf w.tgz && rm w.tgz                 # 149.8 MB -> weights/IM, weights/EL, weights/CD4

# only one file is needed out of a 3 GB archive: stream it, never keep the archive
mkdir -p data/raw
curl -sL https://zenodo.org/api/records/14810445/files/ImmuScope-data.tar.gz/content \
  | tar -xz --wildcards '*pseudosequence.2023.dat'
find . -name pseudosequence.2023.dat       # must end at data/raw/ — move it if it landed in data/data/raw/

conda create -y -n immuscope python=3.11
conda run -n immuscope pip install torch --index-url https://download.pytorch.org/whl/cpu \
    numpy pandas h5py scikit-learn ruamel.yaml tqdm click
```

`IMMUSCOPE_PYTHON` overrides. The engine averages the 10 IM networks the way the authors'
test script does.

### 5.7 TLimmuno2 — class II immunogenicity, second network

The models are in the repository. It needs **TensorFlow 2.15 (Keras 2)** — Keras 3 cannot
load these models — and TF 2.15 has no wheel above Python 3.11, which is exactly the case
conda handles best:

```bash
cd ~/local_engines
git clone --depth 1 https://github.com/XSLiuLab/TLimmuno2.git
conda create -y -n tlimmuno2 python=3.11
conda run -n tlimmuno2 pip install "tensorflow-cpu==2.15.1" "numpy<2" pandas
```

`TLIMMUNO2_PYTHON` overrides.

**On a system whose `python3` is 3.12 or newer and that has no conda** — which is every
current Ubuntu — TensorFlow 2.15.1 has no wheel at all, and the same goes for the screening
tools in §5.9. The installer looks for `python3.11`/`3.10`/`3.9` on the PATH, and failing
that has **uv** fetch a standalone CPython 3.11: about 30 MB, two seconds, no root, and
nothing touched outside `~/.local/share/uv`. `start.sh` installs uv on its first run for
this reason. If you are running `install_tools.sh` on its own and it says it found no older
interpreter:

```bash
curl -LsSf https://astral.sh/uv/install.sh | sh
bash install_tools.sh --only tlimmuno2,screen
```

(The advice this used to give was `sudo apt install python3.11-venv`, which is wrong on
Ubuntu 24.04 and later: there is no `python3.11` package there at all.)

### 5.8 IEDB class I immunogenicity (Calis 2013) — already installed

Nothing to download, no environment. A 20-value amino-acid scale times nine position
weights, implemented natively in `MHC1/Immunogenicity_scripts/calis_immunogenicity.py` and
verified two ways: identical to IEDB's own `immunogenicity_predictor.py` on 28,000 random
peptides across all lengths and mask choices, and reproducing all 11,781 peptide scores in
an IEDB website export (maximum difference 0.0).

---

## 6. NetMHCpan and the IEDB bundles

### 6.1 NetMHCpan 4.2 — class I binding affinity and eluted ligand

DTU academic-licence software. The **download** cannot be scripted — you must accept the
licence on their site — but the install can be, and is.

1. Go to <https://services.healthtech.dtu.dk/services/NetMHCpan-4.2/> and request the
   **Linux** version.
2. Hand whatever they send to the installer. It works out which file is which.

**From the page, if you would rather not use a terminal.** Settings → Engine & updates
→ **Install from a file you downloaded**: choose the tarball, press **Install it**, and
the same installer runs with the log underneath. Only the step that file is for runs, so
one upload cannot set a whole install going. If you upload a `data.tar.gz` and both DTU
programs are installed, use the dropdown to say which one it belongs to — DTU give every
data download the same name.

DTU ship 4.2 in two shapes, and which one you get decides whether there is a second file:

**The `dstatic` build — one file, nothing else to fetch.** `netMHCpan-4.2dstatic.Linux.tar.gz`
is a single statically linked program with its `data/` folder already inside the same
tarball. There is no `Linux_x86_64/` directory and no separate data download:

```bash
cd ~/public_codes/immunoforge
bash install_tools.sh --archive ~/Downloads/netMHCpan-4.2dstatic.Linux.tar.gz
```

**The classic build — two files.** A `netMHCpan` tcsh script beside `Linux_x86_64/bin/`,
with the data as a second download. Pass both, and name the data one so it cannot be
mistaken for the program:

```bash
cd ~/public_codes/immunoforge
bash install_tools.sh --archive ~/Downloads/netMHCpan-4.2b.Linux.tar.gz \
                      --archive netmhcpan-data=~/Downloads/data.tar.gz
```

Either way the installer reports which shape it found, and the engine recognises both. If
you install by hand instead, nothing needs configuring: the engine looks for a file named
`netMHCpan` that sits beside **either** a `Linux_x86_64/` folder **or** a `data/version`
file, and decides which kind it is by reading the file itself (a compiled program has no
`NMHOME` to patch and needs no `Linux_x86_64/bin/` link).

Under WSL, downloading in Windows and pointing at `/mnt/c/Users/<you>/Downloads/...` is
fine — reading a tarball off `/mnt/c` once costs nothing; it is only the *installed* tools
that must not live there. The installer unpacks into `~/local_engines/netmhc/`, sets the
execute bits back (a copy off a Windows drive loses all of them), links the version-named
binary to the bare name the script asks for, and puts the data where 4.2 actually reads it.
Re-running leaves an install that is already there alone.

If you would rather do it by hand, it is two `tar` commands:

```bash
mkdir -p ~/local_engines/netmhc && cd ~/local_engines/netmhc
tar -xzf ~/Downloads/netMHCpan-4.2dstatic.Linux.tar.gz
cd netMHCpan-4.2 && tar -xzf ~/Downloads/data.tar.gz
```

— and then the rest of this section is the list of things that go wrong next, every one of
which the installer does for you.

**You do not need to edit the script.** DTU's `netMHCpan` ships with a placeholder `NMHOME`;
rather than modify your copy, the engine runs a patched copy from its scratch directory
whenever the placeholder is wrong. Editing it yourself also works.

The engine finds any folder with a file named `netMHCpan` beside a `Linux_x86_64/`
directory **or** a `data/version` file, at any depth, so the extra `netMHCpan-4.2/` level
above is harmless. The paragraph above applies to the classic build; the `dstatic` build is
a compiled program with no script in it, so there is no `NMHOME` and nothing to patch.

**"netMHCpan: no binaries found for Linux_x86_64 .../Linux_x86_64/bin/netMHCpan"** is DTU's
own message and it means exactly one thing: that file is not executable, or not there. The
script tests nothing else. The engine now repairs the first case itself (it sets the execute
bit before every run) and the Settings card names the second. By hand:

```bash
ls -l ~/local_engines/netmhc/netMHCpan-4.2/Linux_x86_64/bin/netMHCpan
chmod +x ~/local_engines/netmhc/netMHCpan-4.2/Linux_x86_64/bin/netMHCpan
```

If the file is missing, look at what *is* in that folder:

```bash
ls ~/local_engines/netMHCpan-4.2/Linux_x86_64/bin/
```

- **`netMHCpan-4.2` but no `netMHCpan`** — the program ships under its version name while the
  script asks for the bare one. The engine links them itself; by hand it is
  `cd ~/local_engines/netMHCpan-4.2/Linux_x86_64/bin && chmod +x netMHCpan-4.2 && ln -s netMHCpan-4.2 netMHCpan`.
- **nothing at all** — the software tarball was not extracted (perhaps only the data one was);
  unpack `netMHCpan-4.2b.Linux.tar.gz` again.
- **`Darwin_x86_64/` instead of `Linux_x86_64/`** — that is the macOS download; request the Linux one.

Files ending in `:Zone.Identifier` are Windows metadata that came along with a copy off
`/mnt/c`. They are ignored, and `find ~/local_engines -name '*Zone.Identifier*' -delete`
clears them.

A copy taken off a Windows drive loses the execute bit on **everything**, the `netMHCpan`
script included, not only the program in `bin/`. The engine sets it back across the whole
install before every run; by hand it is:

```bash
chmod +x ~/local_engines/netMHCpan-4.2/netMHCpan ~/local_engines/netMHCpan-4.2/Linux_x86_64/bin/*
```

**"Unable to open(r) file .../Linux_x86_64/data/version"** — the program found its binary and
ran, but 4.2 reads its data from `Linux_x86_64/data`, not from the top of the install. The
readme's "unpack it in the same folder" is easy to follow one level too high. The engine
links it into place when it finds the files at the top; by hand:

```bash
ln -s ../data ~/local_engines/netMHCpan-4.2/Linux_x86_64/data
```

If there is no `data` folder anywhere, it was never downloaded: it is the second file on the
DTU page and it unpacks inside `Linux_x86_64/`.

### 6.2 NetCTLpan 1.1 and NetChop 3.1 — class I antigen processing

DTU programs that IEDB redistributes inside its next-generation T Cell Class I standalone
(free for academic and non-profit use; the bundle carries DTU's licence text). The engine
drives the bundle's own `tcell_mhci.py` in the bundle's own `uv` environment.

```bash
mkdir -p ~/local_engines/iedb && cd ~/local_engines/iedb
wget https://downloads.iedb.org/nextgen-tools/tcell_mhci/LATEST/IEDB_NG_TC1-v0.2-beta.tar.gz   # 743 MB
tar -xzf IEDB_NG_TC1-v0.2-beta.tar.gz
mv ng_tc1-v0.2-beta tc1        # NetCTL refuses a path over 77 characters
cd tc1 && uv sync && ./configure
```

Or, if `downloads.iedb.org` is slow or unreachable from here, download it anywhere and
`bash install_tools.sh --archive ~/Downloads/IEDB_NG_TC1-v0.2-beta.tar.gz` — the short
rename, `uv sync` and `./configure` are then done for you.

Check the `README` in that downloads folder for the current file name if this one is gone.
Needs `tcsh` and `gawk`.

Two things to know before using them:

- **They need the whole protein.** Cleavage depends on the residues around a peptide, so
  these two apply when a protein is cut into fragments, not to a loose peptide list; the
  form switches them off in that mode. Putting them late in a funnel saves nothing.
- **NetCTLpan scores 8–11-mers only.** Other lengths get no score and the page says so.

### 6.3 NetMHCIIpan and CD4episcore — class II binding and immunogenicity

Same licence terms, 1.6 GB. Provides NetMHCIIpan EL + BA in versions 4.3 (default), 4.2 and
*IEDB default*, plus CD4episcore.

```bash
cd ~/local_engines/iedb
wget https://downloads.iedb.org/nextgen-tools/tcell_mhcii/LATEST/IEDB_NG_TC2-v0.2.3-beta.tar.gz
tar -xzf IEDB_NG_TC2-v0.2.3-beta.tar.gz
mv ng_tc2-v0.2.3-beta tc2      # keep the path short here too
cd tc2 && uv sync
```

Or hand the downloaded file over:
`bash install_tools.sh --archive ~/Downloads/IEDB_NG_TC2-v0.2.3-beta.tar.gz`.

Needs `tcsh`, `gawk`, `perl` and `r-base-core`.

**Now apply §8.1** — in this release CD4episcore does not work without it.
`install_tools.sh --iedb` applies fix (a) for you.

---

## 7. Verify every model

```bash
cd ~/public_codes/immunoforge && ENGINE_MODELS_DIR=~/local_engines bash start.sh
```

In the browser, **Settings** shows *In use right now* — every path and environment that was
discovered — and a readiness checklist per model with the reason when something is missing.
Then press **Test run** for each key: it predicts a known peptide end to end through the
real tool.

| Key | Covers | Installed in |
|---|---|---|
| `netmhcpan` | NetMHCpan 4.2 | §6.1 |
| `bigmhc` | BigMHC EL + IM | §5.4 |
| `mixmhcpred` | MixMHCpred 3.0 | §5.1 |
| `prime` | PRIME 2.1 | §5.2 |
| `mhcflurry` | MHCflurry 2 | §5.5 |
| `iedb_bundle` | NetCTLpan, NetChop | §6.2 |
| `mixmhc2pred` | MixMHC2pred 2.1 | §5.3 |
| `iedb_bundle_ii` | NetMHCIIpan, CD4episcore | §6.3 |
| `immuscope` | ImmuScope-IM | §5.6 |
| `tlimmuno2` | TLimmuno2 | §5.7 |

The first BigMHC call loads its models from disk and can take minutes on a cold cache;
later calls are quick.

Two numbers to check by hand if you suspect a tool is wrong:

- **GILGFVFTL on HLA-A\*02:01** — what *Test run* uses for class I.
- **PKYVKQNTLKLATGM on DRB1\*01:01 must give CD4episcore 96.32.** If not, §8.1.

And the test suite, which needs **no predictors at all** (it stubs them), so it is also the
way to check the engine itself after a `git pull`:

```bash
conda run -n epitope-engine python test_server.py      # config, server, API, funnel, workspace
conda run -n epitope-engine python test_consensus.py   # votes, agreement, coverage, priority score
conda run -n epitope-engine python test_host.py        # host-proteome search against brute force
```

All three must print `... passed`. `test_server.py` skips its NetCTLpan and class II
sections when tcsh/gawk/perl/R are absent and says so. To exercise real BigMHC instead of
the stub: `BIGMHC_PYTHON=<env python> BIGMHC_HOME=<clone> conda run -n epitope-engine python test_server.py`.

---

## 8. Troubleshooting the faults we actually hit

### 8.1 CD4episcore returns nothing: "loop of ufunc does not support argument 0 of type float"

Two independent causes in IEDB's class II bundle v0.2.3-beta, both seen on a
Core Ultra 9 / WSL machine. Run these from inside the class II bundle (`~/local_engines/iedb/tc2/`).

**What the error actually means.** It is numpy's, not R's, and it names nothing useful.
`src/predictions.py` right-joins NN-align's output against every peptide asked for:

```python
df_imm_mapped = pd.merge(df_imm, pep_df, on='peptide', how='right')
df_imm_mapped['Imm_score'] = round((1 - df_imm_mapped['Score']) * 100, 4)
```

When NN-align returns **no rows at all**, that join leaves `Score` empty and of dtype
`object`; `round()` then calls `Series.round()`, numpy looks for a `.rint()` method on the
objects in it, and the run dies. So the message always means *NN-align produced nothing* —
cause (b) below, nearly always. The installer now patches that line to coerce the column, so
the failure arrives as "CD4episcore returned nothing", which says what to look at. The
coercion fixes the **message**, never the prediction: if NN-align gives nothing there is
nothing to score, and you still have to fix (a) or (b).

**(a) The R path is built from bytes**, giving `-R b/usr/bin/R`.
`install_tools.sh --iedb` applies this one automatically.

```bash
sed -i 's|R_path = subprocess.check_output("which R", shell=True).rstrip()$|R_path = subprocess.check_output("which R", shell=True).rstrip().decode()|' src/imscore.py
grep -n "R_path =" src/imscore.py        # must show exactly one .decode()
```

Run that `sed` **once only**.

**(b) NN-align's binaries segfault on very new Intel CPUs.** *The installer checks every
one of them and wraps them if any is killed. **That check can pass and the binaries still be
broken**: they are started with no input, and the CPUs this goes wrong on crash only on real
data. So if CD4episcore returns nothing for every batch and the installer said "no qemu
wrapper is applied", this is still the cause. Force it:*

```bash
sudo apt install -y qemu-user
bash install_tools.sh --only iedb2 --qemu      # quick: the bundle is already downloaded
```

*There is one way to be sure before running a whole job - the hand check at the end of this
entry. `PKYVKQNTLKLATGM` with `DRB1*01:01` must give **96.32**. If it gives nothing, wrap.*

*The rest of this entry is what that does, for a manual install.*

**(b) NN-align's binaries segfault on very new Intel CPUs.** The shipped
`src/nnalign/bin/Linux_x86_64/*` are statically linked for kernel 2.6 and crash
("Segmentation fault" before "Uploaded 0 peptides"). Run them under qemu:

```bash
sudo apt install -y qemu-user
cd src/nnalign/bin/Linux_x86_64
for f in *; do
  [ -f "$f" ] && file "$f" | grep -q ELF || continue
  mv "$f" "$f.real"
  printf '#!/bin/sh\nexec qemu-x86_64 "$(dirname "$0")/%s.real" "$@"\n' "$f" > "$f"
  chmod +x "$f"
done
```

Confirm with the hand check: `PKYVKQNTLKLATGM` + `DRB1*01:01` → **96.32**.

### 8.1b NetCTL: "will not work with the current executable path ... at most 77 characters"

IEDB's `./configure` prints this when the bundle sits too deep. The installer avoids it by
renaming the extracted folder to `tc1`, and repairs an older install by renaming it for you
(re-running `bash start.sh --redo-setup` is enough). If you still see it, your home directory
is long: install with a shorter path, `bash start.sh --dir /opt/le`.

### 8.1c MixMHC2pred stays "not ready" after the PWMdef download

The zip contains a `PWMdef_Human/` folder, but the engine needs the `.txt` files **directly**
in `PWMdef/`. Unzip with `-j` (junk paths). An install made before this was fixed is repaired
in place by `bash start.sh --redo-setup` — it flattens the folder instead of downloading again.

### 8.1c-ii The PWMdef download times out, or any download does

```
curl: (28) Connection timed out after 300383 milliseconds
```

The host is not answering from your network. Downloads give up after 25 seconds now rather
than curl's own five minutes, and name the file to fetch by hand. For the PWMdef files
specifically, two more sources are tried first (§5.3). If all of them are unreachable, get
the file anywhere that can and install it from disk — §5.0:

```bash
bash install_tools.sh --archive ~/Downloads/PWMdef_Human.zip
```

The engine needs only `PWMdef_Human.zip` to score human alleles; the Mouse one is optional.
Raise the limits with `FETCH_CONNECT=60 FETCH_MAX_TIME=7200 bash install_tools.sh` if your
line is simply very slow rather than blocked.

### 8.1d "Could not find a version that satisfies the requirement pandas"

Seen while building the BigMHC or ImmuScope environment. `--index-url` *replaces* PyPI, so a
single `pip install torch --index-url <pytorch> numpy pandas ...` looks for pandas on the
PyTorch index, where it does not exist. Install torch on its own:

```bash
pip install numpy pandas h5py scikit-learn ruamel.yaml tqdm click
pip install torch --index-url https://download.pytorch.org/whl/cpu
```

The installer does this correctly now; `bash start.sh --redo-setup` fixes an environment left
empty by the old one.

### 8.2 PRIME hangs

PRIME 2.1's C++ program never returns for **HLA-C\*07:06** (it spins at 100 % CPU), so the
engine skips that allele for PRIME with a note. PRIME is also run one allele per call under
a time limit, so any other allele that hangs is given up on instead of stalling the run.

### 8.3 tcsh prints "libtinfo.so.6: no version information available", or perl/R fail silently

A conda environment is active and these programs are loading conda's libraries instead of
the system's. **The engine already starts tcsh, gawk, perl and R with a cleaned
environment** (no `LD_LIBRARY_PATH`, no conda variables, no perl/R paths) — this is what
fixed CD4episcore failing with the ufunc error. If you still see it, `perl -v` and
`R --version` must work in a plain terminal outside conda.

This is the one real friction between conda and these tools, and it is handled; it is not a
reason to avoid conda.

**"allele list (-listMHC)" on the NetMHCpan card in Settings** is the same thing: the script
ran but printed nothing usable, and the card now shows NetMHCpan's own last line (missing
`NMHOME`, no `tcsh`, and so on). It is a warning, not a failure — NetMHCpan still predicts,
your alleles are simply passed to it without being checked against its list first. Fix it by
making `tcsh` work outside conda and by setting `NMHOME` in the `netMHCpan` script (§3.1).

### 8.4 WSL-specific

- **Everything is slow.** The tools are probably installed under `/mnt/c`. Move them into
  the Linux filesystem (§2.1).
- **"Permission denied" or "not executable"** running a DTU/IEDB program: same cause — a
  Windows drive does not carry the execute bit.
- **A run dies with no message, or the machine swaps hard.** WSL ran out of memory; raise
  `memory=` in `.wslconfig` (§2.1), or pick the **Gentle** performance profile.
- **`conda: command not found` after installing it.** Run `exec bash -l`, or reopen Ubuntu.
- **Clock skew after the laptop sleeps** can break TLS on downloads: `sudo hwclock -s`.

### 8.5 An allele gets no score

A model that does not know an allele casts no vote for it and the page names the skipped
alleles: MixMHCpred and PRIME have their own allele lists, BigMHC is human only, and HLA-DP
and mouse alleles have no population frequency data (they count in agreement but not in
coverage). An unknown allele makes NetMHCIIpan return an empty table with no error and
MixMHC2pred stop with a message and no output file, so the engine checks alleles first and
reports which it skipped.

### 8.6 A FASTA with stray characters

A `"` or `*` in a sequence makes NetCTLpan return nothing for the whole protein, so those
are replaced by `X` first, with a warning. Windows containing other stray characters are
skipped and the page says so.

### 8.7 A model fails mid-run, or you stop a run

The run logs it (`✗ CD4episcore failed and is skipped: ...`), closes that stage with the
reason, warns on the results page and carries on with the other models. Only if *every*
selected model fails does the run fail.

**The models that worked are kept, so running again is cheap.** Each model's output is
stored under a fingerprint of exactly what it was given — the peptides, the alleles, the
settings, the engine version, and where that predictor is installed and when its program
last changed. Press Run again and the log shows

```
↻ NetMHCIIpan: reusing the result an earlier run already produced
↻ MixMHC2pred: reusing the result an earlier run already produced
==> CD4episcore ...
```

so only the model that failed actually runs. That is also how a partial result is
**upgraded**: fix the tool, run the same job again, and the new model joins the ones that
were already there. A run you cancelled, or one cut short by a reboot, keeps whatever had
finished by then in the same way.

Three things worth knowing:

- **A failure is never stored**, only a result. A tool that was broken on Tuesday and fixed
  on Wednesday gets a fresh attempt every time.
- **Change anything that matters and it recomputes.** Different peptides, different
  alleles, different settings, a reinstalled or upgraded predictor — each is a different
  fingerprint. The store can only make a run faster, never change its answer.
- **It is the same switch as the prediction cache.** Settings → Performance → cache off
  disables both; Settings → Stored data clears both. The store is swept of anything
  untouched for 30 days.

This replaces the old behaviour, where a class that finished with a failed model was not
saved at all and pressing Run again recomputed every model, including the ones that had
been fine.

### 8.8 Port 5000 is taken

`PORT=5001 bash start.sh`.

---

## 9. Two optional data files

Both optional; the page says so when either is missing.

**Population HLA frequencies** — needed for population-weighted coverage and the priority
score's coverage term. Point `population.weights_csv` (Settings) at an HLA allele weightage
CSV, for example `india_hla_allele_weightage.csv` from the Epitope Workbench, or drop it
beside the engine folder; `ENGINE_POPULATION_CSV` also works. With no file, coverage falls
back to the share of the alleles *you* selected, and the page says so.

**Host proteome** — for the self-similarity check that flags candidates identical to, or one
residue from, a protein the host already makes. Settings → *Host proteome* → **Download**
(about 8 MB, kept in the workspace), or set `host_proteome.fasta` to your own FASTA (plain
or `.gz`). Set `host_proteome.organism` to `mouse` for mouse studies. A run whose rules must
*remove* self-peptides will not start until this is downloaded; *flag only* (the default)
just notes that it was not checked.

---

## 9a. BepiPred-3.0 (optional, the B-cell sequence sub-arm)

The four propensity scales ship with the engine. **BepiPred-3.0** is the
sequence sub-arm's learned predictor and is optional: it is academic-use-only
and pulls a ~2.5 GB ESM-2 model, so it is discovered rather than bundled. The
B-cell arm works without it.

The installer does all of it:

```bash
cd ~/public_codes/immunoforge
bash install_tools.sh --only bepipred
```

That clones it into `~/local_engines/BepiPred-3.0`, builds it an environment
with the five packages it actually needs, and leaves it where the engine looks
— **nothing to configure.** (If you already downloaded the repository as a zip:
`--archive ~/Downloads/BepiPred-3.0-main.zip`.)

By hand it is a clone and five packages:

```bash
git clone https://github.com/UberClifford/BepiPred-3.0.git ~/bcell-tools/bp3/repo
pip install fair-esm torch pandas numpy plotly
```

Its own pinned 2022 requirements do not build on a current Python; any recent
versions of those five work. `plotly` is not optional: BepiPred's CLI imports
its plotting module unconditionally, even when no figure is asked for, and
without it the run fails at its first call.

A clone of your own is found by environment variable:

```bash
export IMMUNOFORGE_BEPIPRED_DIR=~/bcell-tools/bp3/repo
```

or in **Settings → bepipred → dir**. Without either, these are searched in
order: `$ENGINE_MODELS_DIR/BepiPred-3.0`, `~/local_engines/BepiPred-3.0`,
`~/bcell-tools/bp3/repo`, `~/BepiPred-3.0`, `/opt/BepiPred-3.0`.

Its dependencies almost never live in the engine's own environment, and they do
not have to: the adapter runs BepiPred as a subprocess. The interpreter is
found the same way — **Settings → bepipred → python** first, then
`$IMMUNOFORGE_BEPIPRED_PYTHON`, then a `.venv` beside the checkout, then a conda
environment named `bepipred`, then the engine's own. Each candidate is tried by
importing the five packages, so a half-built environment is passed over rather
than used and failing mid-run.

Check it is found:

```bash
python3 -c "import bcell_bepipred as b; print(b.bepipred_status())"
```

The first run downloads the ESM-2 650M weights to your torch hub cache and will
take a while. Set **bepipred → esm_dir** to keep the per-antigen encodings
somewhere persistent if you will re-run the same antigens.

Two caveats worth knowing before you rely on it:

- **ESM-2's context ends at 1022 residues.** On a longer protein BepiPred scores
  only the start; the rest is judged by the four scales alone. The run says so,
  and the agreement denominator drops from 5 to 4 over the tail rather than
  pretending a vote was cast.
- **It is an ESM-2 forward pass per antigen.** On a CPU that is minutes, not
  milliseconds. It gets its own stage in the progress list for that reason.

## 9b. The B-cell structure predictors (optional)

The B-cell arm works out of the box: its four propensity scales ship with the engine and need
nothing installed. These two add the **structure sub-arm**, which reads a 3D structure instead of
the sequence. Both are optional and independent — install one, both, or neither. With neither, a run
that asks for the structure sub-arm still completes from the scales and says which tool it could not
reach.

### ElliPro (small, no Python)

Needs a JRE and a 20 MB JAR.

```bash
sudo apt install -y default-jre
mkdir -p ~/epitope-tools/ellipro
curl -L -o ~/epitope-tools/ellipro/ElliPro.jar https://downloads.iedb.org/tools/ellipro/LATEST/ElliPro.jar
```

The engine looks in `~/epitope-tools/ellipro/`, `~/epitope-tools/`, `/opt/ellipro/` and `/opt/`, and
at `$IMMUNOFORGE_ELLIPRO_JAR` if you put it elsewhere:

```bash
export IMMUNOFORGE_ELLIPRO_JAR=/path/to/ElliPro.jar
```

### DiscoTope-3.0 (large: PyTorch and ~1.7 GB of weights)

This is the heaviest tool in the engine. Budget about 4 GB of downloads and 6 GB on disk.

```bash
git clone --depth 1 https://github.com/Magnushhoie/discotope3_web.git ~/epitope-tools/discotope3_web
cd ~/epitope-tools/discotope3_web
unzip -q models.zip                     # the 100-model XGBoost ensemble; the code will not start without it
export DISCOTOPE3_DIR=~/epitope-tools/discotope3_web
```

Give it **its own interpreter**. It pins `scikit-learn==1.7.*`, and on a newer scikit-learn it fails
at startup with ``_estimator_type undefined`` — sklearn 1.8 removed the attribute that xgboost still
reads. Sharing the engine's environment therefore means downgrading scikit-learn for everything else,
which is not worth it:

```bash
python3 -m venv --system-site-packages ~/epitope-tools/discotope3_web/venv
~/epitope-tools/discotope3_web/venv/bin/pip install -r ~/epitope-tools/discotope3_web/requirements.txt
~/epitope-tools/discotope3_web/venv/bin/pip install "scikit-learn==1.7.*"
```

Then point the engine at it, in Settings or in `immunoforge_config.json`:

```json
{"models": {"discotope": {"home": "~/epitope-tools/discotope3_web",
                          "python": "~/epitope-tools/discotope3_web/venv/bin/python"}}}
```

The ESM-IF1 weights (1.7 GB) are **not** in the clone. They are fetched by `torch.hub` from
`dl.fbaipublicfiles.com` on the first prediction and cached in `~/.cache/torch/hub/checkpoints/`, so
the first run is slow and needs network. To fetch them ahead of time:

```bash
mkdir -p ~/.cache/torch/hub/checkpoints
curl -L -o ~/.cache/torch/hub/checkpoints/esm_if1_gvp4_t16_142M_UR50.pt \
  https://dl.fbaipublicfiles.com/fair-esm/models/esm_if1_gvp4_t16_142M_UR50.pt
```

### If you already have epitope-compare

Where `epicmp` is importable, the engine uses its locators, so a DiscoTope checkout and an ElliPro
JAR that `epicmp` already knows about are found without any of the variables above.

### Checking

Settings reports both. From a shell:

```bash
python3 -c "import bcell_struct_predictors as b; print(b.availability())"
```

Each entry is either available, or carries the reason and the variable that fixes it.

### Two things worth knowing before you trust the output

- **ElliPro on a predicted model.** It scores *protrusion*, and AlphaFold draws its low-confidence
  regions as extended ribbons, which protrude by construction — so it tends to rank the coordinates
  the model least believes as its top hits. The pLDDT gate is on by default and withholds those
  votes; leave it on unless the structure is experimental, where the B-factor column is not pLDDT.
- **Fetching costs two network calls**, to UniProt and to the EBI. Turn off *Look the sequence up*
  to keep a run offline, and upload a structure or give an accession instead.

---

## 10. Environment variables

All optional; each can be set in `immunoforge_config.json` instead.

| Variable | Effect |
|---|---|
| `ENGINE_MODELS_DIR` | Folder searched for the tools (default: the engine's parent folder) |
| `ENGINE_PYTHON` | Interpreter for the server, overriding the conda search in §4 |
| `IMMUNOFORGE_CONFIG` | Path of the settings JSON (default: `immunoforge_config.json` beside the app). `ENGINE_CONFIG` still works, and an existing `engine_config.json` is still read if no new one exists. |
| `IMMUNOFORGE_WORKSPACE` | Where runs, caches and timings go (default `<models folder>/immunoforge_workspace`; an existing `engine_workspace` is kept and used). `ENGINE_WORKSPACE` still works. |
| `ENGINE_POPULATION_CSV` | HLA frequency CSV (§9) |
| `PORT` | Server port (default 5000) |
| `BIGMHC_PYTHON`, `BIGMHC_HOME` | BigMHC interpreter and clone |
| `MHCFLURRY_PYTHON` | MHCflurry interpreter |
| `IMMUSCOPE_PYTHON` | ImmuScope interpreter |
| `TLIMMUNO2_PYTHON` | TLimmuno2 interpreter |
| `IMMUNOFORGE_DEBUG` | Verbose server logging. `ENGINE_DEBUG` still works. |

`immunoforge_config.json` is only needed to override discovery or change options such as
`device`, thread counts or the performance profile. Copy `config.example.json` —
every path in it is `"auto"`. Settings edits it live: **Save** validates it (bad JSON or a
wrong type is rejected and the file left untouched) and applies it on the next request,
with no restart.

---

## 11. Updating, removing, headless use

```bash
git -C ~/public_codes pull
conda env update -f ~/public_codes/immunoforge/environment.yml --prune   # only if it changed
```

Then re-run the §7 test suite. Your runs and settings are in `engine_workspace/`, outside
the code folder, so they survive. To remove everything:

```bash
rm -rf ~/public_codes ~/local_engines
conda env remove -n epitope-engine -y
for e in bigmhc mhcflurry immuscope tlimmuno2; do conda env remove -n $e -y; done
```

Nothing was installed system-wide except the apt packages in §2.2.

**No browser needed:**

```bash
# press "Save settings" in the page to get the JSON, then
conda run -n epitope-engine python run_cli.py epitope_settings.json -o results/
conda run -n epitope-engine python run_cli.py epitope_settings.json --fasta other.fa -o results/
```

The page's API takes the same JSON: `POST /api/pipeline/run`.

---

## 12. Licences

The engine's own code is in this repository. **Every predictor is licensed separately and
none is redistributed here**: NetMHCpan, NetMHCIIpan, NetCTLpan and NetChop are DTU
academic-licence software (the last two via IEDB's bundles, which carry DTU's licence text);
MixMHCpred, PRIME and MixMHC2pred are free for academic use and need a Ludwig Institute
licence for for-profit use; BigMHC, MHCflurry (Apache 2.0), ImmuScope (GPL-3.0, weights
CC-BY-4.0) and TLimmuno2 are open source. The IEDB bundles are free for academic and
non-profit use. The Calis constants come from IEDB's package (Non-Profit Open Software
License 3.0, La Jolla Institute for Immunology); the code here is an independent
implementation of the published model. Check each tool's own terms before any commercial
use.
