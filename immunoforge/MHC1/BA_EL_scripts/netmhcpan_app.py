"""NetMHCpan 4.2 runner: local Flask GUI for MHC-I binding affinity / eluted ligand.

Paste a FASTA / protein / peptide list, pick alleles (IEDB 27, supertypes, mouse
H-2 presets or any allele NetMHCpan knows) and lengths, and get a sortable
table of EL / BA scores and binder calls.

NetMHCpan itself is DTU-licensed and is NOT in this repository. Point
models.netmhcpan.home in immunoforge_config.json at your own install (see README.md).
"""
import os
import re, shlex, shutil, subprocess, sys, tempfile, threading
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache

import pandas as pd
from flask import Flask, jsonify, request

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
from common import config, envclean, discover, predcache, alleles as allele_lib   # noqa: E402
from common.jobs import run_cmd                              # noqa: E402

AA = set("ACDEFGHIKLMNPQRSTVWY")
ALLELE_RE = re.compile(r"^[A-Za-z0-9:\-_]+$")

# Presets in NetMHCpan spelling; each is filtered against `netMHCpan -listMHC` at runtime.
PRESETS = {k: [allele_lib.netmhcpan_name(x) for x in v["alleles"]] for k, v in allele_lib.PRESETS.items()}


def netmhc_path():
    """The netMHCpan script to run; a patched copy if its NMHOME placeholder was never edited."""
    home = config.model("netmhcpan")["home"]
    if not home:
        return os.path.join(config.search_root(), "netMHCpan-not-found")
    discover.netmhcpan_binary(home)          # puts back an execute bit lost in extraction
    discover.netmhcpan_data(home)            # links the data folder if it was unpacked too high
    return discover.runnable_netmhcpan(home, config.tmp_dir())


def nm_env():
    """Clean env for NetMHCpan's tcsh script; settings re-read per call.

    The same cleaning as every other shell-based tool (common/envclean.py). Dropping only
    LD_LIBRARY_PATH left CONDA_*, PERL* and R_* in place, and with conda active that is
    enough for tcsh to misbehave and for -listMHC to print nothing at all - which then looks
    like "NetMHCpan knows no alleles" rather than an environment problem.
    """
    env = envclean.clean()
    env["TMPDIR"] = config.tmp_dir()
    return env


def listmhc_debug():
    """(names, detail) from `-listMHC`, with the reason when it gives nothing."""
    path = netmhc_path()
    if not path:
        return [], "no netMHCpan script found"
    try:
        r = subprocess.run([path, "-listMHC"], capture_output=True, text=True, env=nm_env(), timeout=120)
    except OSError as e:
        return [], f"could not run it: {e}"
    except subprocess.TimeoutExpired:
        return [], "it did not finish in 120 s"
    names = _list_alleles(path)
    if names:
        return names, f"{len(names)} alleles"
    err = (r.stderr or "").strip().splitlines()
    out = (r.stdout or "").strip().splitlines()
    why = (err[-1] if err else out[-1] if out else "no output at all")
    return [], f"exit {r.returncode}, nothing usable came back. Last line: {why[:160]}"


app = Flask(__name__)


_ALLELE_RE = re.compile(r"^[A-Za-z][A-Za-z0-9]*-[A-Za-z0-9:_.*]+$|^H-2-[A-Za-z0-9]+$")


@lru_cache(maxsize=4)
def _list_alleles(path):
    """Alleles NetMHCpan knows, from `-listMHC`.

    Only names that look like alleles are kept, and a list that comes back implausibly short
    is treated as no list at all. Taking the first token of every line unfiltered meant that
    if the command printed usage text, a tcsh warning or any other noise, the result was a
    non-empty set of rubbish that matched nothing - and the caller then refused the run with
    "none of the selected alleles is known to NetMHCpan", which is true of a rubbish list and
    says nothing about the alleles.
    """
    try:
        r = subprocess.run([path, "-listMHC"], capture_output=True, text=True, env=nm_env())
    except OSError:                       # not installed / wrong path in Settings
        return []
    names = [l.split()[0] for l in r.stdout.splitlines() if l.strip() and not l.startswith("#")]
    # The shape test is the filter: "usage:", "ERROR", a traceback line or a library warning
    # have no allele shape and drop out. No minimum count, because a small list is legitimate
    # (a cut-down install, or the stub the tests run against) and discarding it would throw
    # away a real answer.
    return [n for n in names if _ALLELE_RE.match(n)]


def list_alleles():
    return _list_alleles(netmhc_path())


def to_num(s):
    try:
        return pd.to_numeric(s)
    except (ValueError, TypeError):
        return s


def parse_netmhcpan(stdout):
    """Parse every result table using its own header line."""
    rows, cols = [], None
    for line in stdout.splitlines():
        t = line.split()
        if not t:
            continue
        if t[0] == "Pos":
            cols = t
        elif cols and t[0].isdigit() and len(t) >= len(cols) - 1:
            n = len(cols) - 1                       # BindLevel is optional and two tokens
            row = dict(zip(cols[:n], t[:n]))
            row["BindLevel"] = " ".join(t[n:]).replace("<= ", "")
            rows.append(row)
    return pd.DataFrame(rows)


def read_sequences(text):
    """FASTA or bare lines -> [(name, seq)]."""
    seqs, name, buf = [], None, []
    for line in text.splitlines():
        line = line.strip()
        if line.startswith(">"):
            if buf:
                seqs.append((name or f"seq{len(seqs)+1}", "".join(buf)))
            parts = line[1:].split()
            name, buf = (parts[0] if parts else None), []
        elif line:
            buf.append(line.upper())
    if buf:
        seqs.append((name or f"seq{len(seqs)+1}", "".join(buf)))
    return seqs


NT = set("ACGTUN")


def nucleotide_message(name, seq):
    """Message when `seq` is almost certainly DNA or RNA, else None.

    A, C, G and T are also amino-acid letters (Ala, Cys, Gly, Thr), so a pasted nucleotide
    sequence passes the residue check and would be silently predicted as a peptide. The
    three conditions below (length, near-purity, and at least three different bases) keep
    genuine protein out of it: a poly-alanine stretch, or a short Gly/Thr-rich motif, is
    not rejected.
    """
    s = seq.upper()
    if len(s) < 15:
        return None                                        # too short to call either way
    n = sum(ch in NT for ch in s)
    if n / len(s) < 0.95 or len({ch for ch in s if ch in "ACGTU"}) < 3:
        return None                                        # not pure enough, or one or two letters only
    kind = "RNA" if "U" in s and "T" not in s else "DNA"
    return (f"{name} looks like a {kind} sequence, not protein: {n} of its {len(s)} residues are "
            f"A, C, G, T, U or N. Those are also amino-acid letters, so it would otherwise be "
            f"predicted as a peptide and the results would be meaningless. Translate it to protein "
            f"first — the engine does not translate.")


def _reject_nucleotide(name, seq):
    msg = nucleotide_message(name, seq)
    if msg:
        raise ValueError(msg)


def check_input_text(text, mode):
    """Raise ValueError if the input looks like DNA or RNA.

    Called while a request is being validated, so a nucleotide paste is refused before a
    job is started, instead of failing once the run is already going. build_peptides
    checks again as it cuts.
    """
    if mode in ("peptides", "fragments"):
        for name, seq in read_peptides(text):
            _reject_nucleotide(f"'{seq}'" if mode == "peptides" else name, seq)
    else:
        for name, seq in read_sequences(text):
            _reject_nucleotide(name, seq)


def read_peptides(text):
    """Loose peptide input -> [(name, peptide)].

    FASTA records keep their names; bare tokens (one peptide per line, or whitespace
    separated) become pep1, pep2, ... Repeated names are made unique, because each name
    is carried as the 'Protein' of its windows and has to identify one input peptide.
    """
    if any(l.lstrip().startswith(">") for l in text.splitlines()):
        recs = read_sequences(text)
    else:
        recs = [(None, t) for t in text.split()]
    out, seen = [], {}
    for i, (name, seq) in enumerate(recs, 1):
        n = name or f"pep{i}"
        seen[n] = seen.get(n, 0) + 1
        if seen[n] > 1:
            n = f"{n}#{seen[n]}"
        out.append((n, seq.upper()))
    return out


def context_sequences(text, mode):
    """The sequences that give a window its flanking residues, or None if there are none.

    NetChop scores the bond after a peptide's last residue and NetCTLpan folds a cleavage
    term into its score, so both need the residues around the window, and both look a
    window up by (Protein, Start). Which sequences supply that differs by mode:

    scan       the input proteins.
    fragments  the parent peptides. A window cut from the middle of a 20-mer really does
               carry its neighbours, and build_peptides already labels every window with
               its parent's name and its offset inside it, which is the same coordinate
               system these tools index by. The flanks are short and the windows at the
               parent's ends have none, which is what flank_context() records.
    peptides   none. Rows are emitted as ("peptide", i, pep): every peptide shares one
               name and Start is its position in the list, not an offset into anything,
               so there is no coordinate system to look a cleavage site up in.
    """
    if mode == "scan":
        return read_sequences(text)
    if mode == "fragments":
        return read_peptides(text)
    return None


def flank_context(peps, sequences):
    """Add Flank_N / Flank_C / Cterm_Context to a window table.

    How many real residues sit on each side of the window inside the sequence it was cut
    from, and whether the bond NetChop scores (after the last residue) has anything
    downstream of it at all. A window flush with its parent's C-terminus has none, so its
    cleavage score is the network's padding rather than the protein's sequence: reported,
    flagged, and left for the caller to filter rather than silently dropped.
    """
    out = peps.copy()
    if not sequences:
        return out
    L = {n: len(q) for n, q in sequences}
    start = out["Start"].astype(int)
    plen = out["Peptide"].str.len().astype(int)
    tot = out["Protein"].map(L)
    out["Flank_N"] = (start - 1).where(tot.notna())
    out["Flank_C"] = (tot - (start - 1) - plen).where(tot.notna())
    out["Cterm_Context"] = out["Flank_C"].map(
        lambda v: None if v != v else ("none" if v <= 0 else "partial" if v < 3 else "full"))
    return out


def build_peptides(text, mode, lengths, bounds=(8, 14)):
    """DataFrame[Protein, Start, Peptide] plus a list of warnings. `bounds` = accepted length of loose peptides.

    mode "scan"       cut each FASTA sequence into every chosen window
    mode "peptides"   use the peptides exactly as given (one row each)
    mode "fragments"  many peptides at once, each cut into every chosen window that fits;
                      'Protein' is the input peptide's name and 'Start' the offset inside it,
                      so a window is always traceable back to the peptide it came from
    """
    warns, rows = [], []
    if mode == "fragments":
        for name, seq in read_peptides(text):
            _reject_nucleotide(name, seq)
            bad = set(seq) - AA
            if bad:
                warns.append(f"{name}: non-standard residues {''.join(sorted(bad))}; windows containing them skipped")
            n0 = len(rows)
            for L in lengths:
                for s in range(len(seq) - L + 1):          # empty when the peptide is shorter than L
                    p = seq[s:s + L]
                    if not set(p) - AA:
                        rows.append((name, s + 1, p))
            if len(rows) == n0:                            # nothing could be cut
                if bounds[0] <= len(seq) <= bounds[1] and not bad:
                    rows.append((name, 1, seq))            # shorter than every chosen size: keep it whole
                    warns.append(f"{name}: {len(seq)} aa, shorter than every chosen size; used whole")
                else:
                    warns.append(f"skipped '{name}' ({len(seq)} aa): cannot be cut to the chosen sizes and is "
                                 f"not {bounds[0]}-{bounds[1]} standard aa")
    elif mode == "peptides":
        for i, tok in enumerate(text.replace(">", " ").split(), 1):
            p = tok.upper()
            _reject_nucleotide(f"'{tok}'", p)
            if not (bounds[0] <= len(p) <= bounds[1]) or set(p) - AA:
                warns.append(f"skipped '{tok}' (needs {bounds[0]}-{bounds[1]} standard aa)")
                continue
            rows.append(("peptide", i, p))
    else:
        for name, seq in read_sequences(text):
            _reject_nucleotide(name, seq)
            bad = set(seq) - AA
            if bad:
                warns.append(f"{name}: non-standard residues {''.join(sorted(bad))}; windows containing them skipped")
            for L in lengths:
                for s in range(len(seq) - L + 1):
                    p = seq[s:s + L]
                    if not set(p) - AA:
                        rows.append((name, s + 1, p))
    return pd.DataFrame(rows, columns=["Protein", "Start", "Peptide"]), warns


def run_netmhcpan(peptides, alleles, p, job=None, stage="netmhcpan"):
    """run_netmhcpan_raw behind the prediction cache: only peptide-allele predictions not computed before are run.
    Returns (DataFrame, [log]) exactly like the raw call."""
    logs = []

    def compute(peps, als):
        df, lg = run_netmhcpan_raw(peps, als, p, job, stage)
        logs.extend(lg)
        return df
    sig = ("netmhcpan", netmhc_path(), bool(p["ba"]), p["rankS"], p["rankW"], p.get("t"), p.get("raw", ""))
    df = predcache.fetch("netmhcpan", sig, peptides, list(alleles), compute, allele_lib.canonical, job, stage)
    return df, logs


def run_netmhcpan_raw(peptides, alleles, p, job=None, stage="netmhcpan"):
    """Run NetMHCpan -p. Work is split into tasks of (one peptide length, a few alleles)
    that run in parallel; `job` (optional) gets progress and can cancel. Returns (DataFrame, [log])."""
    cfg = config.model("netmhcpan")
    perf = config.performance()
    workers = cfg.get("workers") or perf["workers"]
    by_len = defaultdict(list)
    for pep in sorted(set(peptides)):
        by_len[len(pep)].append(pep)          # -p needs one length per run
    # enough tasks to keep every worker busy: fewer alleles per call when there are many cores and few (length, allele) combinations
    per_call = max(1, min(cfg.get("alleles_per_call") or 3, -(-len(by_len) * len(alleles) // (2 * workers)) or 1))
    env = nm_env()
    workdir = tempfile.mkdtemp(dir=env["TMPDIR"])
    tasks = []
    for L, peps in sorted(by_len.items()):
        fp = os.path.join(workdir, f"len{L}.pep")
        with open(fp, "w") as f:
            f.write("\n".join(peps) + "\n")
        for i in range(0, len(alleles), per_call):
            tasks.append((L, fp, alleles[i:i + per_call]))
    script = netmhc_path()
    done = [0]
    lock = threading.Lock()
    if job:
        job.update(stage, done=0, total=len(tasks), msg=f"{len(tasks)} runs, {workers} in parallel")

    def one(t):
        L, fp, als = t
        if job:
            job.check()
        cmd = [script, "-p", "-f", fp, "-a", ",".join(als),
               "-rankS", str(p["rankS"]), "-rankW", str(p["rankW"])]
        if p["ba"]:
            cmd.append("-BA")
        if p.get("t") not in (None, ""):
            cmd += ["-t", str(p["t"])]
        if p.get("raw", "").strip():
            cmd += shlex.split(p["raw"])
        r = run_cmd(cmd, env=env, job=job, task={"model": "NetMHCpan", "what": f"{L}-mers \u00b7 {', '.join(a.replace('HLA-', '') for a in als)}",
                                                 "n": len(by_len[L]), "sample": by_len[L][:3]})
        with lock:
            done[0] += 1
            if job:
                job.update(stage, done=done[0], msg=f"{L}-mers: {done[0]}/{len(tasks)} runs finished")
        return t, cmd, r

    frames, logs, failed = [], [], []
    try:
        with ThreadPoolExecutor(max_workers=workers) as ex:
            for t, cmd, r in ex.map(one, tasks):
                logs.append("$ " + " ".join(cmd) + "\n" + r.stdout[-3000:] + r.stderr[-1500:])
                df = parse_netmhcpan(r.stdout)
                if df.empty:
                    failed.append(f"{t[0]}-mers {','.join(t[2])}")
                else:
                    frames.append(df)
    finally:
        shutil.rmtree(workdir, ignore_errors=True)
    if job and failed:
        job.log(f"NetMHCpan returned nothing for: {'; '.join(failed[:5])}" + (" ..." if len(failed) > 5 else ""))
    if not frames:
        return pd.DataFrame(), logs
    df = pd.concat(frames, ignore_index=True).rename(columns={"MHC": "Allele"})
    df["Allele"] = df["Allele"].str.replace("*", "", regex=False)
    for c in df.columns:
        if c not in ("Allele", "Peptide", "Core", "Icore", "Identity", "BindLevel"):
            df[c] = df[c].map(to_num)
    keep = ["Allele", "Peptide", "Core", "Score_EL", "%Rank_EL", "Score_BA", "%Rank_BA",
            "Aff(nM)", "BindLevel"]
    df = df[[c for c in keep if c in df.columns]]
    return df.rename(columns={"Score_EL": "NMP_Score_EL", "%Rank_EL": "NMP_%Rank_EL",
                              "Score_BA": "NMP_Score_BA", "%Rank_BA": "NMP_%Rank_BA",
                              "Aff(nM)": "NMP_Aff_nM", "BindLevel": "NMP_BindLevel"}), logs


@app.get("/api/alleles")
def api_alleles():
    avail = set(list_alleles())
    presets, missing = {}, {}
    for k, v in PRESETS.items():
        presets[k] = [a for a in v if a in avail]
        missing[k] = [a for a in v if a not in avail]
    return jsonify(all=sorted(avail), presets=presets, missing=missing)


@app.post("/api/run")
def api_run():
    d = request.get_json(force=True)
    alleles = [a.replace("*", "") for a in d.get("alleles", [])]
    if not alleles or any(not ALLELE_RE.match(a) for a in alleles):
        return jsonify(error="Select at least one valid allele."), 400
    lengths = sorted({int(x) for x in d.get("lengths", [9]) if 8 <= int(x) <= 14})
    pep_df, warns = build_peptides(d.get("text", ""), d.get("mode", "scan"), lengths)
    if pep_df.empty:
        return jsonify(error="No valid peptides.", warnings=warns), 400
    params = dict(rankS=float(d.get("rankS", 0.5)), rankW=float(d.get("rankW", 2.0)),
                  ba=bool(d.get("ba", True)), t=d.get("t"), raw=d.get("raw", ""))
    try:
        res, logs = run_netmhcpan(pep_df["Peptide"].tolist(), alleles, params)
    except (FileNotFoundError, config.ConfigError) as e:
        return jsonify(error=f"NetMHCpan is not set up: {e}. Check Settings.", warnings=warns), 500
    if res.empty:
        return jsonify(error="NetMHCpan returned no results.", log="\n".join(logs), warnings=warns), 500
    out = pep_df.drop_duplicates().merge(res, on="Peptide")
    out = out.astype(object).where(out.notna(), None)
    return jsonify(rows=out.to_dict("records"), columns=list(out.columns),
                   warnings=warns, log="\n\n".join(logs),
                   n_peptides=int(pep_df["Peptide"].nunique()))


PAGE = r"""<!doctype html><html><head><meta charset="utf-8"><title>NetMHCpan BA/EL</title>
<style>
body{font:14px system-ui,sans-serif;margin:0;display:flex;height:100vh}
#side{width:430px;padding:14px;overflow:auto;background:#f4f6f8;border-right:1px solid #ccd}
#main{flex:1;padding:14px;overflow:auto}
textarea{width:100%;height:150px;font-family:monospace}
h3{margin:14px 0 6px} button{cursor:pointer}
.chip{display:inline-block;background:#dde8ff;border-radius:10px;padding:1px 8px;margin:2px;font-size:12px}
.chip b{cursor:pointer;margin-left:4px}
#alist{height:140px;overflow:auto;background:#fff;border:1px solid #ccd;padding:4px}
.presets button{margin:2px}
table{border-collapse:collapse;font-size:13px} th,td{border:1px solid #ccd;padding:2px 6px}
th{background:#eef;cursor:pointer;position:sticky;top:0} tr.SB{background:#d8f5d8} tr.WB{background:#fff6d0}
label.i{display:block;margin:3px 0} input[type=number]{width:70px}
pre{background:#222;color:#ddd;padding:8px;overflow:auto;max-height:300px}
</style></head><body>
<div id="side">
<h2>NetMHCpan 4.2 - MHC-I BA / EL</h2>
<h3>1. Sequence / peptides</h3>
<label class="i"><input type="radio" name="mode" value="scan" checked> Scan FASTA/protein into k-mers</label>
<label class="i"><input type="radio" name="mode" value="peptides"> Use peptides as given (one per line)</label>
<textarea id="text">&gt;demo
MVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHF</textarea>
<div>Lengths: <span id="lens"></span></div>

<h3>2. Alleles</h3>
<div class="presets" id="presets"></div>
<input id="asearch" placeholder="search all alleles..." style="width:100%;margin-top:4px">
<div id="alist"></div>
<div id="chips"></div>
<button onclick="setSel([])">clear</button>

<h3>3. NetMHCpan options</h3>
<label class="i"><input type="checkbox" id="ba" checked> Binding affinity (-BA)</label>
<label class="i">Strong rank (-rankS) <input type="number" id="rankS" value="0.5" step="0.1"></label>
<label class="i">Weak rank (-rankW) <input type="number" id="rankW" value="2" step="0.1"></label>
<label class="i">Output threshold %rank (-t) <input type="number" id="t" step="0.1" placeholder="all"></label>
<label class="i">Raw extra args <input id="raw" style="width:250px"></label>

<p><button id="go" onclick="run()" style="font-size:16px;padding:6px 18px">Run</button> <span id="status"></span></p>
</div>
<div id="main">
<div id="summary"></div>
<label><input type="checkbox" id="only" onchange="render()"> binders only</label>
<button onclick="csv()">Download CSV</button>
<div id="warn" style="color:#a60"></div>
<div id="tbl"></div>
<details><summary>Raw log</summary><pre id="log"></pre></details>
</div>
<script>
let ALL=[],PRE={},MISS={},SEL=new Set(),DATA=null,sortKey=null,sortDir=1;
const $=id=>document.getElementById(id);
$("lens").innerHTML=[8,9,10,11,12,13,14].map(n=>`<label><input type="checkbox" class="len" value="${n}" ${n==9?"checked":""}>${n}</label> `).join("");
fetch("api/alleles").then(r=>r.json()).then(d=>{ALL=d.all;PRE=d.presets;MISS=d.missing;
 $("presets").innerHTML=Object.keys(PRE).map(k=>`<button onclick='setSel(PRE[${JSON.stringify(k)}])' title="${MISS[k].length?"not in this NetMHCpan: "+MISS[k].join(", "):""}">${k} (${PRE[k].length})</button>`).join("");
 drawList();});
function setSel(a){SEL=new Set(a);drawList();drawChips();}
function drawList(){const q=$("asearch").value.toLowerCase();
 const m=ALL.filter(a=>a.toLowerCase().includes(q)).slice(0,300);
 $("alist").innerHTML=m.map(a=>`<label class="i"><input type="checkbox" ${SEL.has(a)?"checked":""} onchange="tog('${a}',this.checked)"> ${a}</label>`).join("")+(m.length==300?"<i>refine search for more</i>":"");}
function tog(a,on){on?SEL.add(a):SEL.delete(a);drawChips();}
function drawChips(){$("chips").innerHTML=`<div>${SEL.size} selected</div>`+[...SEL].map(a=>`<span class="chip">${a}<b onclick="tog('${a}',false);drawList()">×</b></span>`).join("");}
$("asearch").oninput=drawList;
async function run(){
 $("go").disabled=true;$("status").textContent="running...";
 const body={text:$("text").value,mode:document.querySelector("input[name=mode]:checked").value,
  lengths:[...document.querySelectorAll(".len:checked")].map(x=>+x.value),alleles:[...SEL],
  ba:$("ba").checked,rankS:$("rankS").value,rankW:$("rankW").value,t:$("t").value,raw:$("raw").value};
 const r=await fetch("api/run",{method:"POST",headers:{"Content-Type":"application/json"},body:JSON.stringify(body)});
 const d=await r.json();$("go").disabled=false;$("status").textContent="";
 $("log").textContent=d.log||"";$("warn").textContent=(d.warnings||[]).join(" | ");
 if(d.error){$("summary").innerHTML="<b style='color:#b00'>"+d.error+"</b>";return;}
 DATA=d;render();}
function render(){if(!DATA)return;let rows=DATA.rows.slice();
 if($("only").checked)rows=rows.filter(r=>r.NMP_BindLevel);
 if(sortKey)rows.sort((a,b)=>(a[sortKey]>b[sortKey]?1:a[sortKey]<b[sortKey]?-1:0)*sortDir);
 const sb=DATA.rows.filter(r=>(r.NMP_BindLevel||"").includes("SB")).length, wb=DATA.rows.filter(r=>(r.NMP_BindLevel||"").includes("WB")).length;
 $("summary").innerHTML=`<b>${DATA.n_peptides}</b> unique peptides, ${DATA.rows.length} peptide-allele rows, ${sb} SB / ${wb} WB`;
 $("tbl").innerHTML="<table><tr>"+DATA.columns.map(c=>`<th onclick="srt('${c}')">${c}</th>`).join("")+"</tr>"+
  rows.map(r=>`<tr class="${(r.NMP_BindLevel||"").trim()}">`+DATA.columns.map(c=>`<td>${r[c]??""}</td>`).join("")+"</tr>").join("")+"</table>";}
function srt(k){sortDir=(sortKey==k)?-sortDir:1;sortKey=k;render();}
function csv(){if(!DATA)return;const l=[DATA.columns.join(",")].concat(DATA.rows.map(r=>DATA.columns.map(c=>r[c]??"").join(",")));
 const a=document.createElement("a");a.href=URL.createObjectURL(new Blob([l.join("\n")]));a.download="netmhcpan_results.csv";a.click();}
</script></body></html>"""


@app.get("/")
def index():
    return PAGE


if __name__ == "__main__":
    app.run(host="127.0.0.1", port=int(os.environ.get("PORT", 5000)), threaded=True)
