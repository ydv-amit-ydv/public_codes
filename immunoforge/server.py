"""Immunoforge server: one page with a tab per model plus a Settings tab
whose JSON (immunoforge_config.json) can be edited live.

    python3 server.py          # http://127.0.0.1:5000

Each model keeps its own interpreter/install (see common/config.py); this process
only needs flask and pandas. Settings are re-read on every request, so saving in
the GUI takes effect immediately.
"""
import json
import re
import os, subprocess, sys, threading, time, uuid

from flask import Flask, jsonify, request, send_file
from werkzeug.middleware.dispatcher import DispatcherMiddleware
from werkzeug.serving import run_simple

HERE = os.path.dirname(os.path.abspath(__file__))
for sub in ("MHC1/BA_EL_scripts", "MHC1/Immunogenicity_scripts", "MHC1/Processing_scripts",
            "MHC2/BA_EL_scripts", "MHC2/Immunogenicity_scripts", "Screening_scripts"):
    sys.path.insert(0, os.path.join(HERE, sub))
sys.path.insert(0, HERE)

from common import alleles as allele_lib, config, discover, population            # noqa: E402
from common.jobs import MANAGER                              # noqa: E402
from common import runs, predcache, hostself, selfupdate, runstore      # noqa: E402
import netmhcpan_app, bigmhc_app, bigmhc_runner as bm       # noqa: E402
import mixmhcpred_runner as mx, prime_runner as pr           # noqa: E402
import mhcflurry_runner as mf, iedb_processing as ip         # noqa: E402
import consensus, funnel, models as model_registry
import bcell_structure, pipeline, pipeline_b, pipeline_ii, pipeline_dual, pipeline_single                                  # noqa: E402
import comparative, comparative_run                                                          # noqa: E402
import construct                                                                             # noqa: E402
import mixmhc2pred_runner as mx2, netmhciipan_runner as nn2, cd4episcore_runner as cd4   # noqa: E402
import immuscope_runner as isc_run, tlimmuno2_runner as tl2_run   # noqa: E402
import immune_sim_app                                        # noqa: E402
import pandas as pd                                          # noqa: E402

main = Flask(__name__)


def _check(name, ok, detail="", warn=False):
    """One line on a model's card. warn=True means "worth saying, but the model still runs"."""
    c = {"name": name, "ok": bool(ok), "detail": str(detail)[:600]}
    if warn and not c["ok"]:
        c["warn"] = True
    return c


def _auto(m, key):
    return "  (auto-detected)" if key in m.get("auto", []) else ""


def health_netmhcpan(deep):
    m = config.model("netmhcpan")
    script = netmhcpan_app.netmhc_path()
    # The one card a new install is most likely to see red, so it carries the whole
    # remedy rather than a pointer to it: DTU's download is a licence form, but the
    # install is one command once the two files are on disk (INSTALL.md 6.1).
    missing = (f"not found under {config.search_root()}. DTU must send you the tarball "
               "themselves (services.healthtech.dtu.dk/services/NetMHCpan-4.2/, choose "
               "Linux); then hand it over and the install is done for you: bash "
               "install_tools.sh --archive <netMHCpan-4.2*.Linux.tar.gz>. The dstatic "
               "build is that one file and nothing more; if DTU also gave you a separate "
               "data archive, add --archive netmhcpan-data=<data.tar.gz>")
    checks = [_check("install dir", os.path.isdir(m.get("home") or ""),
                     (m.get("home") or missing) + _auto(m, "home"))]
    checks.append(_check("netMHCpan script executable", os.access(script, os.X_OK), script))
    if not checks[-1]["ok"]:
        return checks
    home = m.get("home") or ""
    # These two are about DTU's own layout. The script builds "Linux_x86_64" from `uname`
    # rather than spelling it out, so the install itself is what says whether it is a real
    # DTU tree; a stub has no such folder and skips them.
    if not os.path.isdir(os.path.join(home, "Linux_x86_64")):
        return checks + _netmhcpan_listmhc(deep)
    state, detail = discover.netmhcpan_binary(home)
    note = {"fixed": " - the execute bit was missing and has been set",
            "linked": " - the program ships under its version name; the engine linked the name the script asks for"}
    checks.append(_check("Linux_x86_64/bin/netMHCpan", state in ("ok", "fixed", "linked"),
                         detail + note.get(state, "")))
    dok, ddetail = discover.netmhcpan_data(home)
    checks.append(_check("data directory", dok, ddetail))
    if not all(c["ok"] for c in checks):
        return checks                    # nothing below can work, and -listMHC would only repeat it
    return checks + _netmhcpan_listmhc(deep)


def _netmhcpan_listmhc(deep):
    checks = []
    netmhcpan_app._list_alleles.cache_clear()
    names, why = netmhcpan_app.listmhc_debug()
    n = len(names)
    # a failing -listMHC does not stop NetMHCpan from predicting (the alleles are then passed
    # straight through), so it is reported as a warning, not as "not ready"
    silent = "nothing at all" in why
    checks.append(_check("allele list (-listMHC)", n > 0, why if n else
                         why + ". Alleles are passed straight to NetMHCpan instead."
                         + (" The usual cause of a silent failure is an active conda environment;"
                            " see INSTALL.md 8.3." if silent else
                            " Fix what it says above first - predictions fail for the same reason."),
                         warn=True))
    if deep:
        res, logs = netmhcpan_app.run_netmhcpan(["GILGFVFTL"], ["HLA-A02:01"],
                                                dict(rankS=0.5, rankW=2.0, ba=True, t=None, raw=""))
        hit = res[res["Peptide"] == "GILGFVFTL"] if not res.empty else res
        got = (not hit.empty) and "SB" in str(hit["NMP_BindLevel"].iloc[0])
        # when it comes back empty, NetMHCpan's own output is the answer - show its last line
        said = [l for l in "\n".join(logs).splitlines() if l.strip() and not l.startswith("$ ")]
        checks.append(_check("GILGFVFTL / A02:01 -> strong binder", got,
                             "ok" if got else "nothing came back. NetMHCpan said: "
                             + (said[-1][:200] if said else "nothing at all")))
    return checks


def health_bigmhc(deep):
    m = config.model("bigmhc")
    py, home = m.get("python", ""), m.get("home", "")
    checks = [_check("python (has torch)" if "python" in m["auto"] else "python", os.path.isfile(py or ""),
                     (py or "no env with torch found; create the bigmhc env or set models.bigmhc.python") + _auto(m, "python")),
              _check("predict.py", os.path.isfile(os.path.join(home, "src", "predict.py")),
                     (home or f"BigMHC clone not found under {config.search_root()}") + _auto(m, "home"))]
    if not all(c["ok"] for c in checks):
        return checks
    r = subprocess.run([py, "-c", "import torch, numpy, pandas, psutil; print('torch', torch.__version__)"],
                       capture_output=True, text=True)
    checks.append(_check("imports (torch, numpy, pandas, psutil)", r.returncode == 0,
                         r.stdout.strip() or r.stderr.strip().splitlines()[-1:]))
    if deep and checks[-1]["ok"]:
        try:
            g = bm.predict(bm.given_peptides(["GILGFVFTL"]), ["HLA-A*02:01"], ["el", "im"])
            checks.append(_check("GILGFVFTL / A*02:01 prediction", True,
                                 f"EL {g['BigMHC_EL'].iloc[0]:.3f}  IM {g['BigMHC_IM'].iloc[0]:.3f}"))
        except Exception as e:
            checks.append(_check("GILGFVFTL / A*02:01 prediction", False, e))
    return checks


def _py_imports(py, mods):
    r = subprocess.run([py, "-c", "import " + ", ".join(mods)], capture_output=True, text=True)
    return r.returncode == 0, (r.stderr.strip().splitlines() or ["ok"])[-1]


def health_mixmhcpred(deep):
    m = config.model("mixmhcpred")
    home, py = m.get("home") or "", m.get("python") or ""
    checks = [_check("install dir", os.path.isfile(os.path.join(home, "MixMHCpred")),
                     (home or f"not found under {config.search_root()} (clone GfellerLab/MixMHCpred there)") + _auto(m, "home")),
              _check("python (numpy, pandas)", bool(py), (py or "none found") + _auto(m, "python"))]
    if not all(c["ok"] for c in checks):
        return checks
    ok, detail = _py_imports(py, ("numpy", "pandas"))
    checks.append(_check("imports (numpy, pandas)", ok, detail if not ok else "ok"))
    if deep and ok:
        try:
            df, _ = mx.predict(["GILGFVFTL"], ["HLA-A*02:01"])
            good = len(df) == 1 and float(df["MixMHC_%Rank"].iloc[0]) < 1.0
            checks.append(_check("GILGFVFTL / A*02:01 prediction", good,
                                 f"%Rank {float(df['MixMHC_%Rank'].iloc[0]):.3f}" if len(df) else "no result"))
        except Exception as e:
            checks.append(_check("GILGFVFTL / A*02:01 prediction", False, e))
    return checks


def health_prime(deep):
    m, mix = config.model("prime"), config.model("mixmhcpred")
    home, py = m.get("home") or "", m.get("python") or ""
    checks = [_check("install dir", os.path.isfile(os.path.join(home, "lib", "PRIME.cc")),
                     (home or f"not found under {config.search_root()} (clone GfellerLab/PRIME there)") + _auto(m, "home")),
              _check("MixMHCpred 3.0 (required by PRIME)", bool(mix.get("home")),
                     mix.get("home") or "not found (clone GfellerLab/MixMHCpred beside PRIME)")]
    if not all(c["ok"] for c in checks):
        return checks
    try:
        elf = open(os.path.join(home, "lib", "PRIME.x"), "rb").read(4) == b"\x7fELF"
    except OSError:
        elf = False
    import shutil
    checks.append(_check("C++ program", elf or bool(shutil.which("g++")),
                         "built for Linux" if elf else ("will be compiled on first use" if shutil.which("g++")
                                                         else "needs compiling and g++ is missing: sudo apt install g++")))
    if not py:
        return checks + [_check("python (numpy, pandas)", False, "none found")]
    if deep and checks[-1]["ok"]:
        try:
            df, _ = pr.predict(["GILGFVFTL"], ["HLA-A*02:01"])
            good = len(df) == 1 and float(df["PRIME_%Rank"].iloc[0]) < 5.0
            checks.append(_check("GILGFVFTL / A*02:01 prediction", good,
                                 f"PRIME %Rank {float(df['PRIME_%Rank'].iloc[0]):.3f}" if len(df) else "no result"))
        except Exception as e:
            checks.append(_check("GILGFVFTL / A*02:01 prediction", False, e))
    return checks


def health_mhcflurry(deep):
    m = config.model("mhcflurry")
    py = m.get("python") or ""
    checks = [_check("python (has mhcflurry)", bool(py),
                     (py or "no environment with mhcflurry found: see README, or set models.mhcflurry.python") + _auto(m, "python"))]
    if not py:
        return checks
    cmd = m.get("command")
    cmd = os.path.join(os.path.dirname(py), "mhcflurry-predict") if not cmd or cmd == "auto" else cmd
    checks.append(_check("mhcflurry-predict", os.path.isfile(cmd), cmd))
    r = subprocess.run([py, "-c", "import os, mhcflurry; from mhcflurry.downloads import get_path; "
                        "p = get_path('models_class1_presentation', test_exists=False); "
                        "print(p); raise SystemExit(0 if os.path.isdir(p) else 3)"], capture_output=True, text=True)
    checks.append(_check("models_class1_presentation downloaded", r.returncode == 0,
                         "ok" if r.returncode == 0 else "run: mhcflurry-downloads fetch models_class1_presentation"
                         if r.returncode == 3 else (r.stderr.strip().splitlines() or ["import mhcflurry failed"])[-1]))
    if deep and all(c["ok"] for c in checks):
        try:
            df, _ = mf.predict(pd.DataFrame({"Protein": ["t"], "Start": [1], "Peptide": ["GILGFVFTL"]}), ["HLA-A*02:01"])
            good = len(df) == 1 and float(df["MHCF_Affinity_nM"].iloc[0]) < 100
            checks.append(_check("GILGFVFTL / A*02:01 prediction", good,
                                 f"{float(df['MHCF_Affinity_nM'].iloc[0]):.1f} nM" if len(df) else "no result"))
        except Exception as e:
            checks.append(_check("GILGFVFTL / A*02:01 prediction", False, e))
    return checks


def health_iedb_bundle(deep):
    import shutil
    m = config.model("iedb_bundle")
    home, py = m.get("home") or "", m.get("python") or ""
    checks = [_check("IEDB bundle folder", os.path.isfile(os.path.join(home, "src", "tcell_mhci.py")),
                     (home or f"not found under {config.search_root()}: download IEDB_NG_TC1-*.tar.gz (see README)") + _auto(m, "home"))]
    if checks[0]["ok"]:
        checks.append(_check("bundle environment (.venv)", bool(py), (py or "run `uv sync` then `./configure` inside the bundle") + _auto(m, "python")))
        miss = [t for t in ("tcsh", "gawk") if not shutil.which(t, path="/usr/bin:/bin")]
        checks.append(_check("tcsh and gawk", not miss, "ok" if not miss else "missing: sudo apt install " + " ".join(miss)))
        if len(home) > 51:
            checks.append(_check("path length", True, f"{len(home)} characters; NetCTL (not NetCTLpan) needs 51 or fewer"))
    if deep and all(c["ok"] for c in checks) and py:
        try:
            df, _ = ip.netctlpan([("t", "MSLLTEVETYVLSIIPSGPLKAEIAQRLEDVFAGKNTDLEVLMEWLKTRPILSPLTKGILGFVFTLTVPSERG")], [9], ["HLA-A*02:01"])
            hit = df[df["Peptide"] == "GILGFVFTL"]
            good = len(hit) == 1 and float(hit["CTLpan_%Rank"].iloc[0]) < 5
            checks.append(_check("NetCTLpan: GILGFVFTL / A*02:01", good,
                                 f"%Rank {float(hit['CTLpan_%Rank'].iloc[0]):.2f}" if len(hit) else "no result"))
        except Exception as e:
            checks.append(_check("NetCTLpan: GILGFVFTL / A*02:01", False, e))
    return checks


def health_mixmhc2pred(deep):
    m = config.model("mixmhc2pred")
    home = m.get("home") or ""
    checks = [_check("MixMHC2pred folder", os.path.isfile(os.path.join(home, "MixMHC2pred_unix")),
                     (home or f"not found under {config.search_root()} (clone GfellerLab/MixMHC2pred there)") + _auto(m, "home"))]
    if not checks[0]["ok"]:
        return checks
    pwm = os.path.join(home, "PWMdef")
    defs = [f for f in os.listdir(pwm) if f.endswith(".txt")] if os.path.isdir(pwm) else []
    have = bool(defs)
    # Where they came from, when the installer recorded it. These files are version-matched
    # to the model and a mixed folder is accepted in silence (INSTALL.md 5.3), so the source
    # belongs on the card next to the count rather than only in a log nobody keeps.
    src = ""
    try:
        with open(os.path.join(pwm, ".source")) as f:
            src = f.readline().strip()
    except OSError:
        pass
    checks.append(_check("allele definitions (PWMdef)", have,
                         (f"{len(defs)} alleles" + (f", from {src}" if src else "")) if have
                         else mx2.HINT))
    if deep and have:
        try:
            import pandas as _pd
            df, _ = mx2.predict(_pd.DataFrame({"Protein": ["t"], "Start": [1], "Peptide": ["PKYVKQNTLKLAT"]}), ["HLA-DRB1*01:01"])
            good = len(df) == 1 and float(df["MIX2_%Rank"].iloc[0]) < 20
            checks.append(_check("PKYVKQNTLKLAT / DRB1*01:01 prediction", good,
                                 f"%Rank {float(df['MIX2_%Rank'].iloc[0]):.2f}" if len(df) else "no result"))
        except Exception as e:
            checks.append(_check("PKYVKQNTLKLAT / DRB1*01:01 prediction", False, e))
    return checks


def _health_pair_tool(name, label, files, mods, runner, deep):
    m = config.model(name)
    home, py = m.get("home") or "", m.get("python") or ""
    checks = [_check(f"{label} folder", bool(home) and all(os.path.isfile(os.path.join(home, *f)) for f in files),
                     (home or f"not found under {config.search_root()} ({runner.HINT})") + _auto(m, "home"))]
    if not checks[0]["ok"]:
        return checks
    checks.append(_check("python environment", bool(py) and os.path.isfile(py), (py or f"no environment with {mods[0]} found; {runner.HINT}") + _auto(m, "python")))
    if not checks[-1]["ok"]:
        return checks
    ok, msg = _py_imports(py, mods)
    checks.append(_check("imports (" + ", ".join(mods) + ")", ok, msg))
    if deep and ok:
        try:
            import pandas as _pd
            df, _ = runner.predict(_pd.DataFrame({"Peptide": ["PKYVKQNTLKLATGM", "AAAAAAAAAAAAAAA"], "Allele": ["HLA-DRB1*01:01"] * 2}))
            hi, lo = float(df.iloc[0, 2]), float(df.iloc[1, 2])
            checks.append(_check("PKYVKQNTLKLATGM scores above poly-A (DRB1*01:01)", hi > lo, f"{hi:.3f} vs {lo:.3f}"))
        except Exception as e:
            checks.append(_check("test prediction", False, e))
    return checks


def health_screen(deep):
    """The safety / function screens: toxicity, allergenicity, IFN-gamma, haemolysis."""
    import screen_runner as _sr
    m = config.model("screen")
    py = m.get("python") or ""
    checks = [_check("screening environment", bool(py),
                     (py or "not found; " + _sr.HINT) + _auto(m, "python"))]
    if not checks[0]["ok"]:
        return checks
    for key, (ok, detail) in _sr.available(m).items():
        spec = _sr.TOOLS[key]
        if not ok and spec.get("optional"):
            checks.append(_check(spec["label"] + " (optional)", True, "not installed; it needs torch"))
            continue
        checks.append(_check(spec["label"], ok, "ok" if ok else detail))
    if deep:
        try:
            df = _sr.predict("toxinpred3", ["GILGFVFTL"], m)
            got = str(df.iloc[0]["Toxicity"])
            checks.append(_check("GILGFVFTL toxicity", "toxin" in got.lower(), got or "no result"))
        except Exception as e:
            checks.append(_check("GILGFVFTL toxicity", False, e))
    return checks


def health_immuscope(deep):
    return _health_pair_tool("immuscope", "ImmuScope", [("ImmuScope", "models", "ImmuScope.py"), ("weights", "IM", "ImmuScope-IM-0.pt"),
                                                        ("data", "raw", "pseudosequence.2023.dat")],
                             ("torch", "numpy", "pandas", "h5py", "sklearn", "ruamel.yaml"), isc_run, deep)


def health_tlimmuno2(deep):
    return _health_pair_tool("tlimmuno2", "TLimmuno2", [("Python", "TLimmuno2.py"), ("Python", "data", "pseudosequence.2016.all.X.dat")],
                             ("tensorflow", "numpy", "pandas"), tl2_run, deep)


def health_iedb_bundle_ii(deep):
    import shutil
    m = config.model("iedb_bundle_ii")
    home, py = m.get("home") or "", m.get("python") or ""
    checks = [_check("IEDB class II bundle folder", os.path.isfile(os.path.join(home, "src", "tcell_mhcii.py")),
                     (home or f"not found under {config.search_root()}: download IEDB_NG_TC2-*.tar.gz (see README)") + _auto(m, "home"))]
    if checks[0]["ok"]:
        checks.append(_check("bundle environment (.venv)", bool(py), (py or "run `uv sync` inside the bundle") + _auto(m, "python")))
        miss = [t for t in ("tcsh", "gawk", "perl", "R") if not shutil.which(t, path="/usr/bin:/bin")]
        checks.append(_check("tcsh, gawk, perl, R", not miss, "ok" if not miss else
                             "missing: " + " ".join(miss) + "  (sudo apt install tcsh gawk perl r-base-core)"))
    if deep and all(c["ok"] for c in checks) and py:
        import pandas as _pd
        rows = _pd.DataFrame({"Protein": ["t"], "Start": [1], "Peptide": ["PKYVKQNTLKLAT"]})
        try:
            df, _ = nn2.predict(rows, ["HLA-DRB1*01:01"], [13], None, kinds=("el",), version="4.3")
            good = len(df) == 1 and float(df["NII_%Rank_EL"].iloc[0]) < 2
            checks.append(_check("NetMHCIIpan: PKYVKQNTLKLAT / DRB1*01:01", good,
                                 f"EL %Rank {float(df['NII_%Rank_EL'].iloc[0]):.2f}" if len(df) else "no result"))
        except Exception as e:
            checks.append(_check("NetMHCIIpan: PKYVKQNTLKLAT / DRB1*01:01", False, e))
        try:
            e = cd4.predict(["PKYVKQNTLKLAT"])
            checks.append(_check("CD4episcore", len(e) == 1, f"score {float(e['CD4_Episcore'].iloc[0]):.2f}" if len(e) else "no result"))
        except Exception as ex:
            checks.append(_check("CD4episcore", False, ex))
    return checks


def health_bepipred(deep):
    """BepiPred-3.0: optional, so an absent tool is reported as not ready, never as an error.

    Without this the form would draw its readiness dot green by default and
    promise a predictor the run cannot reach.
    """
    import bcell_bepipred as _bp
    m = config.model("bepipred") or {}
    st = _bp.locate_bepipred(m.get("dir") or None)
    checks = [_check("BepiPred-3.0 checkout", st.available,
                     (st.path or st.detail) + _auto(m, "dir"))]
    if st.available:
        full = _bp.bepipred_status(m.get("dir") or None, m.get("python") or None)
        checks.append(_check("fair-esm and torch", full.available,
                             "ok" if full.available else full.detail))
    return checks


def health_ellipro(deep):
    """ElliPro: the B arm's structure sub-arm, optional like the rest of that arm.

    Both of these were wired into the arm and tested long before they had a card here, so
    the one page that is supposed to say what is installed was the only place they did not
    exist: the arm would quietly run without them and nothing on screen said why.
    """
    import bcell_struct_predictors as _bs
    m = config.model("ellipro") or {}
    st = _bs.ellipro_status(m.get("jar") or None)
    return [_check("ElliPro.jar", st.available,
                   (st.path or st.reason or "") + _auto(m, "jar"))]


def health_discotope(deep):
    """DiscoTope-3.0: structure sub-arm, optional. See health_ellipro."""
    import bcell_struct_predictors as _bs
    m = config.model("discotope") or {}
    st = _bs.discotope_status(m.get("dir") or None, m.get("python") or None)
    checks = [_check("DiscoTope-3.0 checkout", st.available,
                     (st.path or st.reason or "") + _auto(m, "dir"))]
    ep = _bs.epicmp_status()
    checks.append(_check("epitope-compare (optional)", True,
                         ep.path if ep.available else
                         "not installed - only needed if you want it to locate these two for you"))
    return checks


HEALTH = {"bepipred": health_bepipred, "ellipro": health_ellipro, "discotope": health_discotope, "netmhcpan": health_netmhcpan, "mixmhcpred": health_mixmhcpred, "mhcflurry": health_mhcflurry,
          "prime": health_prime, "iedb_bundle": health_iedb_bundle, "bigmhc": health_bigmhc,
          "mixmhc2pred": health_mixmhc2pred, "iedb_bundle_ii": health_iedb_bundle_ii,
          "screen": health_screen, "immuscope": health_immuscope, "tlimmuno2": health_tlimmuno2,
          "immune_sim": lambda deep: immune_sim_app.health(deep)}


@main.get("/api/config")
def get_config():
    try:
        config.load()
        err = None
    except config.ConfigError as e:
        err = str(e)
    eff = None
    if not err:
        eff = config.effective()
    return jsonify(path=config.CONFIG_PATH, text=config.raw_text(), error=err,
                   models=list(HEALTH), effective=eff)


@main.put("/api/config")
def put_config():
    try:
        config.save_text(request.get_json(force=True).get("text", ""))
    except config.ConfigError as e:
        return jsonify(error=str(e)), 400
    return jsonify(ok=True, path=config.CONFIG_PATH)


#: What an uploaded structure may be. The parser reads PDB and mmCIF; anything
#: else is refused here rather than failing obscurely two stages later.
STRUCTURE_EXTS = (".pdb", ".cif", ".ent", ".mmcif")

#: 40 MB. A very large asymmetric unit is around 30 MB; past that the upload is
#: almost certainly not a single antigen.
STRUCTURE_MAX_BYTES = 40 * 1024 * 1024


@main.post("/api/structure/upload")
def structure_upload():
    """Take a structure file for the B arm's structure sub-arm.

    The file is written under the engine's own upload directory with a
    generated name, and only the name is handed back. The browser never gets to
    choose where anything lands, and a path it sends later is checked against
    this directory before being opened: an upload field that accepted arbitrary
    paths would let a request read any file the server can.
    """
    f = request.files.get("file")
    if f is None or not (f.filename or "").strip():
        return jsonify(error="No file was uploaded."), 400

    ext = os.path.splitext(f.filename)[1].lower()
    if ext not in STRUCTURE_EXTS:
        return jsonify(error=f"{ext or 'that'} is not a structure file; "
                             f"expected one of {', '.join(STRUCTURE_EXTS)}."), 400

    updir = _structure_upload_dir()
    os.makedirs(updir, exist_ok=True)
    name = f"{uuid.uuid4().hex[:12]}{ext}"
    path = os.path.join(updir, name)
    f.save(path)

    size = os.path.getsize(path)
    if size > STRUCTURE_MAX_BYTES:
        os.unlink(path)
        return jsonify(error=f"That file is {size / 1e6:.0f} MB; the limit is "
                             f"{STRUCTURE_MAX_BYTES // (1024 * 1024)} MB."), 400
    if size == 0:
        os.unlink(path)
        return jsonify(error="That file is empty."), 400

    # Parse it now, not at run time. A file that cannot be read is worth saying
    # so about while the user is still looking at the form, and the chain list
    # is what they need to see to know the upload was understood.
    try:
        st = bcell_structure.parse_structure(path)
        chains = {cid: len(ch) for cid, ch in st.chains.items()}
    except Exception as exc:
        os.unlink(path)
        return jsonify(error=f"Could not read that structure: {exc}"), 400
    if not chains:
        os.unlink(path)
        return jsonify(error="That structure holds no protein chains."), 400

    return jsonify(ok=True, path=name, chains=chains, format=st.fmt,
                   predicted=st.is_predicted,
                   note=("The B-factor column looks like pLDDT, so this is read as a "
                         "predicted model and the confidence gate applies."
                         if st.is_predicted else
                         "This does not look like a predicted model, so its B-factor "
                         "column is read as crystallographic B and no pLDDT gate applies."))


@main.post("/api/health/<name>")
def health(name):
    if name not in HEALTH:
        return jsonify(error="unknown model"), 404
    try:
        cfg = config.model(name)
        if not cfg.get("enabled", True):
            return jsonify(ok=False, checks=[_check("enabled", False, "disabled in settings")])
        checks = HEALTH[name](request.args.get("deep") == "1")
    except config.ConfigError as e:
        checks = [_check("settings", False, e)]
    except Exception as e:                                  # health must never 500 the page
        checks = [_check("unexpected error", False, e)]
    return jsonify(ok=all(c["ok"] or c.get("warn") for c in checks), checks=checks)


# ---- pipeline API ----------------------------------------------------------------------
_all_cache = {}


@main.get("/api/alleles")
def api_alleles():
    """Presets (canonical names) and every allele NetMHCpan knows, for the pipeline form."""
    key = netmhcpan_app.netmhc_path()
    if key not in _all_cache:
        seen = {allele_lib.canonical(a) for a in netmhcpan_app.list_alleles()}
        seen |= {a for v in allele_lib.PRESETS.values() for a in v["alleles"]}     # searchable even if NetMHCpan is missing
        _all_cache.clear()
        _all_cache[key] = sorted(seen)
    pre1, pre2 = dict(allele_lib.PRESETS), dict(allele_lib.PRESETS_II)
    pop, msg = _population()
    c1, c2, c3 = population.presets(pop) if pop else (None, None, None)
    if c1:
        pre1 = {f"{pop.label} population (common alleles)": c1, **pre1}
        pre2 = {f"{pop.label} population (common DRB1)": c2, f"{pop.label} population (DR + DQ)": c3, **pre2}
    return jsonify(presets=pre1, all=_all_cache[key], presets_ii=pre2)


def _population():
    return population.load(config.load().get("population"), config.search_root())


@main.get("/api/population")
def api_population():
    pop, msg = _population()
    return jsonify(ok=pop is not None, message=msg, info=pop.info() if pop else None)


def _needed_models(params):
    if _is_dual(params):
        out = []
        for c, p in pipeline_dual.split(params).items():
            out += _needed_models(p) if p else []
        return list(dict.fromkeys(out))
    if int(params.get("mhc_class", 1)) == pipeline_b.MHC_CLASS:
        return []                 # the B-cell arm's scales ship with the engine: nothing to install
    m = params.get("models") or {}
    fun = params.get("funnel") or {}
    if fun.get("mode") == "manual":
        m = {k: True for st in fun.get("stages") or [] for k in st.get("models", [])}
    need = []
    if int(params.get("mhc_class", 1)) == 2:
        if m.get("netmhciipan_el") or m.get("netmhciipan_ba") or m.get("cd4episcore"): need.append("iedb_bundle_ii")
        if m.get("mixmhc2pred"): need.append("mixmhc2pred")
        if m.get("immuscope"): need.append("immuscope")
        if m.get("tlimmuno2"): need.append("tlimmuno2")
        return need
    if m.get("netmhcpan"): need.append("netmhcpan")
    if m.get("mixmhcpred") or m.get("prime"): need.append("mixmhcpred")      # PRIME calls MixMHCpred
    if m.get("prime"): need.append("prime")
    if m.get("mhcflurry"): need.append("mhcflurry")
    if m.get("netctlpan") or m.get("netchop"): need.append("iedb_bundle")
    if m.get("bigmhc_el") or m.get("bigmhc_im"): need.append("bigmhc")
    return need


def _is_dual(params):
    """True for any multi-arm form, including one that switched every T-cell arm off."""
    return any(f"c{c}" in params for c in pipeline_dual.ARMS)


#: Single-arm request -> the module that serves it. The web form always sends
#: per-arm blocks (c1/c2/c3) and so goes through pipeline_dual; this is the
#: route for a request that names one arm directly.
_SINGLE_ARM = {1: "pipeline", 2: "pipeline_ii", 3: "pipeline_b"}


def _pipe(params):
    if _is_dual(params):
        return pipeline_dual
    cls = int(params.get("mhc_class", 1))
    return {1: pipeline, 2: pipeline_ii, pipeline_b.MHC_CLASS: pipeline_b}.get(cls, pipeline)


@main.get("/api/alleles/search")
def api_allele_search():
    """Class II allele search (MixMHC2pred's table has ~350,000 names, so it is searched here, not in the browser)."""
    q = request.args.get("q", "").strip().lower().replace("*", "").replace(":", "").replace("_", "")
    if len(q) < 2:
        return jsonify(hits=[])
    pool = {a for v in allele_lib.PRESETS_II.values() for a in v["alleles"]}
    try:
        home = config.model("mixmhc2pred").get("home")
        if home and os.path.isdir(os.path.join(home, "PWMdef")):
            pool |= set(mx2.allele_map(home))
    except OSError:
        pass
    norm = lambda a: a.lower().replace("*", "").replace(":", "").replace("_", "")
    hits = sorted((a for a in pool if q in norm(a)), key=lambda a: (len(a), a))[:80]
    return jsonify(hits=hits)


@main.post("/api/pipeline/preview")
def pipeline_preview():
    try:
        params = request.get_json(force=True)
        _resolve_structure_uploads(params)
        return jsonify(_pipe(params).preview(params))
    except (ValueError, config.ConfigError) as e:
        return jsonify(hint=str(e))            # normal while the form is half filled: not an HTTP error


def _structure_upload_dir():
    return os.path.join(config.run_dir("uploads"), "structures")


def _resolve_structure_uploads(params):
    """Turn an upload name from the form into a real path, or refuse it.

    The browser is handed a generated file name by /api/structure/upload and
    sends that name back when the run starts. It is resolved here, against the
    upload directory and nothing else: a name that escapes that directory, by
    traversal or by being an absolute path, is rejected rather than opened. The
    form never chooses a path, so anything that looks like one is not from the
    form.

    Mutates `params` in place, which is what every other arm's parameter
    massaging in this file does.
    """
    updir = os.path.realpath(_structure_upload_dir())
    for key in ("c1", "c2", "c3", None):
        sub = params if key is None else params.get(key)
        if not isinstance(sub, dict):
            continue
        st = sub.get("structure")
        if not isinstance(st, dict):
            continue
        specs = [st] + [v for v in (st.get("proteins") or {}).values()
                        if isinstance(v, dict)]
        for spec in specs:
            name = (spec.get("upload") or "").strip()
            if not name:
                spec["upload"] = ""
                continue
            if os.path.isabs(name) or os.sep in name or (os.altsep and os.altsep in name):
                raise ValueError("An uploaded structure is referred to by name, not by path.")
            full = os.path.realpath(os.path.join(updir, name))
            if os.path.dirname(full) != updir or not os.path.isfile(full):
                raise ValueError(
                    "That uploaded structure is no longer available; upload it again."
                )
            spec["upload"] = full
    return params


@main.post("/api/pipeline/run")
def pipeline_run():
    params = request.get_json(force=True)
    try:
        _resolve_structure_uploads(params)
        _pipe(params).normalise(params)
        if _host_error(params):
            return jsonify(error=_host_error(params)), 400
        for name in _needed_models(params):
            if not config.model(name).get("enabled", True):
                return jsonify(error=f"{name} is disabled in Settings."), 400
            bad = [c for c in HEALTH[name](False) if not c["ok"]]
            if bad:
                return jsonify(error=f"{name} is not ready: " + "; ".join(f"{c['name']} ({c['detail']})" for c in bad)), 400
    except (ValueError, config.ConfigError) as e:
        return jsonify(error=str(e)), 400
    job = _submit("pipeline", params, lambda j, mod=_pipe(params): mod.run(params, j))
    return jsonify(id=job.id)


def _submit(kind, params, fn):
    """Queue a job and keep a record of it in the workspace (input, settings, dates, outputs)."""
    prof = params.get("profile")

    def with_profile(j):
        config.set_profile(prof)                  # "max" / "balanced" / "gentle" for this run, else the one in Settings
        e = config.performance()
        j.log(f"performance profile {e['profile']}: {e['workers']} programs side by side, {e['threads']} threads per tool, "
              f"{e['shards']} BigMHC/MHCflurry processes ({e['cpus']} CPU threads, {e['mem_gb']} GB free)")
        try:
            return fn(j)
        finally:
            config.set_profile(None)
    return MANAGER.submit(with_profile, kind, on_create=lambda j: runs.create(j, kind, params), on_finish=runs.finish)


def _job(job_id):
    """A running/recent job, or an old one rebuilt from the workspace (also after a server restart)."""
    return MANAGER.get(job_id) or runs.load_job(job_id)


@main.post("/api/single/preview")
def single_preview():
    try:
        return jsonify(pipeline_single.preview(request.get_json(force=True)))
    except (ValueError, config.ConfigError) as e:
        return jsonify(hint=str(e))


@main.post("/api/construct/build")
def construct_build():
    """Assemble a construct and report everything that needs no external tool.

    Properties, the design checklist, the junction peptides the joining invents, and
    population coverage per region. Screening the peptides is a separate, slower call.
    """
    body = request.get_json(force=True) or {}
    try:
        ctl, ctl_order, w1 = construct.parse_epitope_alleles(body.get("ctl", ""))
        htl, htl_order, w2 = construct.parse_epitope_alleles(body.get("htl", ""))
        bcl, bcl_order, w3 = construct.parse_epitope_alleles(body.get("bcell", ""))
        adjuvant = str(body.get("adjuvant", "")).strip().upper()
        ctag = str(body.get("ctag", "")).strip().upper()
        for name, s in (("adjuvant", adjuvant), ("C-terminal tag", ctag)):
            bad = set(s) - construct.AA
            if bad:
                return jsonify(error=f"The {name} has non-standard residues: {''.join(sorted(bad))}"), 400
        if not (ctl_order or htl_order or bcl_order):
            return jsonify(hint="Paste at least one epitope.")
        seq, parts = construct.assemble(ctl_order, htl_order, bcl_order, adjuvant, ctag,
                                        optimise_ctl=bool(body.get("optimise_ctl", True)),
                                        linkers=body.get("linkers"))
        props = construct.properties(seq, construct.DIWV)
        lengths = [int(x) for x in (body.get("junction_lengths") or [9, 15]) if 8 <= int(x) <= 25]
        junc = construct.junctions(parts, lengths)
        mapping = {**ctl, **htl, **bcl}
        pop, popmsg = population.load(config.load().get("population"), config.search_root())
        cov = construct.coverage_report(mapping, pop)
        return jsonify(sequence=seq, parts=parts, properties=props,
                       verdicts=[{"ok": o, "text": m} for o, m in construct.verdicts(props)],
                       junctions=junc, junction_summary=construct.junction_summary(parts, lengths),
                       coverage=cov, population=(pop.label if pop else None), population_note=popmsg,
                       counts={"ctl": len(ctl_order), "htl": len(htl_order), "bcell": len(bcl_order)},
                       warnings=w1 + w2 + w3)
    except (ValueError, config.ConfigError) as e:
        return jsonify(hint=str(e))


@main.post("/api/construct/vaxijen")
def construct_vaxijen():
    """Parse what VaxiJen's web page gave back, and line it up with the peptides sent.

    VaxiJen has no API and no offline version, so the loop is: export FASTA here, run it
    there, paste the result back. This is the second half of that.
    """
    body = request.get_json(force=True) or {}
    rows, warns = construct.parse_vaxijen(body.get("text", ""), float(body.get("threshold", 0.4) or 0.4))
    sent = [str(p).strip().upper() for p in (body.get("peptides") or []) if str(p).strip()]
    # VaxiJen echoes the FASTA names, so s1..sN map straight back to what was sent
    by_name = {f"s{i}": p for i, p in enumerate(sent, 1)}
    for r in rows:
        r["peptide"] = by_name.get(r["name"], "")
    matched = sum(1 for r in rows if r["peptide"])
    if sent and not matched and rows:
        warns.append(f"None of the {len(rows)} result(s) matched the {len(sent)} peptide(s) exported from here. "
                     f"Was the FASTA from the Export button, with its s1, s2 ... names kept?")
    return jsonify(rows=rows, warnings=warns, matched=matched, sent=len(sent))


@main.post("/api/construct/screen")
def construct_screen():
    """Run the safety screens over the construct, its epitopes and its junction peptides."""
    import screen_runner as _sr
    body = request.get_json(force=True) or {}
    peptides = [str(p).strip().upper() for p in (body.get("peptides") or []) if str(p).strip()]
    if not peptides:
        return jsonify(error="Nothing to screen."), 400
    if len(peptides) > 2000:
        return jsonify(error=f"{len(peptides)} peptides is too many for one screen (limit 2000)."), 400
    cfg = config.model("screen")
    table, notes = _sr.screen(peptides, cfg, tools=body.get("tools"))
    flags = _sr.flags(table)
    return jsonify(columns=list(table.columns),
                   rows=json.loads(table.to_json(orient="records")),
                   flagged=flags, benefits=_sr.benefits(table), notes=notes)


@main.post("/api/comparative/preview")
def comparative_preview():
    """Counts and warnings while the panel is being pasted; never an HTTP error."""
    try:
        return jsonify(comparative_run.preview(request.get_json(force=True)))
    except (ValueError, config.ConfigError) as e:
        return jsonify(hint=str(e))


@main.post("/api/comparative/run")
def comparative_start():
    params = request.get_json(force=True)
    try:
        norm = comparative_run.normalise(params)
    except (ValueError, config.ConfigError) as e:
        return jsonify(error=str(e)), 400
    for c, d in norm["classes"].items():
        for name in _needed_models({**d["p"], "mhc_class": c}):
            if not config.model(name).get("enabled", True):
                return jsonify(error=f"{name} is disabled in Settings."), 400
            bad = [x for x in HEALTH[name](False) if not x["ok"]]
            if bad:
                return jsonify(error=f"{name} is not ready: "
                                     + "; ".join(f"{x['name']} ({x['detail']})" for x in bad)), 400
    job = _submit("comparative", params, lambda j: comparative_run.run(params, j))
    return jsonify(id=job.id)


@main.get("/api/jobs/<job_id>/comparative")
def job_comparative(job_id):
    """The analysis of a finished comparison, read from what the run saved."""
    job = _job(job_id)
    if not job or not job.result:
        return jsonify(error="no result"), 404
    r = job.result
    if r.get("comparative"):
        return jsonify(r["comparative"])
    path = r.get("comparative_json")
    if not path or not os.path.exists(path):
        return jsonify(error="this run is not a comparison"), 404
    with open(path) as f:
        return jsonify(json.load(f))


@main.post("/api/single/run")
def single_run():
    params = request.get_json(force=True)
    try:
        p = pipeline_single.normalise(params)
        for name in pipeline_single.needed(p):
            if not config.model(name).get("enabled", True):
                return jsonify(error=f"{name} is disabled in Settings."), 400
            bad = [c for c in HEALTH[name](False) if not c["ok"]]
            if bad:
                return jsonify(error=f"{name} is not ready: " + "; ".join(f"{c['name']} ({c['detail']})" for c in bad)), 400
    except (ValueError, config.ConfigError) as e:
        return jsonify(error=str(e)), 400
    job = _submit("single", params, lambda j: pipeline_single.run(params, j))
    return jsonify(id=job.id)


@main.get("/api/runs")
def runs_list():
    live = {j: MANAGER.get(j) for j in [r["id"] for r in runs.listing()]}
    out = runs.listing()
    for r in out:                                       # a live job knows its progress better than the file
        j = live.get(r["id"])
        if j and j.state in ("queued", "running"):
            r["state"], r["progress"] = j.state, j.snapshot(False)["progress"]
    return jsonify(runs=out, workspace=config.workspace(), total_size=sum(r["size"] for r in out))


@main.post("/api/runs/<run_id>/rerank")
def runs_rerank(run_id):
    """The same predictions under another strategy: seconds, no model runs; the result is a new run in Projects."""
    body = request.get_json(force=True) or {}
    src, meta = _job(run_id), runs.read(run_id) if run_id.isalnum() else None
    if not src or not meta or src.state != "done":
        return jsonify(error="Only a finished run can be re-ranked."), 400
    preset = body.get("preset") or (meta["params"].get("preset") or "balanced")
    params = {**meta["params"], "preset": preset, "rules": body.get("rules") or {}, "rerank_of": run_id,
              "title": body.get("title") or f"{meta['name']} (re-ranked: {preset})"}
    try:
        for c in (1, 2):
            if params.get(f"c{c}"):
                import consensus
                consensus.resolve_rules(c, preset, params["rules"])
    except ValueError as e:
        return jsonify(error=str(e)), 400
    job = _submit("pipeline", params, lambda j: pipeline_dual.rerank(src, params, j))
    return jsonify(id=job.id)


@main.post("/api/runs/<run_id>/resume")
def runs_resume(run_id):
    """Run a stopped, failed or cancelled run again: the same settings; classes that already finished are reused, not recomputed."""
    meta = runs.read(run_id) if run_id.isalnum() else None
    if not meta:
        return jsonify(error="unknown run"), 404
    params = {**meta["params"], "reuse": True, "resumed_from": run_id}
    if meta["kind"] == "single":
        job = _submit("single", params, lambda j: pipeline_single.run(params, j))
        return jsonify(id=job.id)
    try:
        pipeline_dual.normalise(params)
        if _host_error(params):
            return jsonify(error=_host_error(params)), 400
        for name in _needed_models(params):
            bad = [c for c in HEALTH[name](False) if not c["ok"]]
            if bad:
                return jsonify(error=f"{name} is not ready: " + "; ".join(f"{c['name']} ({c['detail']})" for c in bad)), 400
    except (ValueError, config.ConfigError) as e:
        return jsonify(error=str(e)), 400
    job = _submit("pipeline", params, lambda j: pipeline_dual.run(params, j))
    return jsonify(id=job.id)


@main.get("/api/runs/<run_id>")
def runs_get(run_id):
    m = runs.read(run_id) if run_id.isalnum() else None
    if not m:
        return jsonify(error="unknown run"), 404
    m.pop("log", None)
    return jsonify(m)


@main.put("/api/runs/<run_id>")
def runs_put(run_id):
    body = request.get_json(force=True)
    m = runs.update(run_id, **{k: body[k] for k in ("name", "notes", "starred") if k in body}) if run_id.isalnum() else None
    return (jsonify(ok=True) if m else (jsonify(error="unknown run"), 404))


@main.delete("/api/runs/<run_id>")
def runs_delete(run_id):
    j = MANAGER.get(run_id)
    if j and j.state in ("queued", "running"):
        return jsonify(error="This run is still going: cancel it first."), 400
    try:
        runs.delete(run_id)
    except ValueError as e:
        return jsonify(error=str(e)), 400
    return jsonify(ok=True)


@main.get("/api/jobs/<job_id>")
def job_status(job_id):
    job = _job(job_id)
    return (jsonify(job.snapshot()) if job else (jsonify(error="unknown job (server restarted?)"), 404))


@main.post("/api/jobs/<job_id>/cancel")
def job_cancel(job_id):
    job = _job(job_id)
    if not job:
        return jsonify(error="unknown job"), 404
    job.cancel()
    return jsonify(ok=True)


def _res(job, cls=None):
    """The result dict to read tables from: the job's own, or one class of a combined job."""
    if not job or not job.result:
        return None
    r = job.result
    if r.get("dual"):
        return r["classes"].get(str(cls or min(r["classes"])))
    return r


def _table_path(job, table, cls=None):
    if job and job.result and table == "model":
        return job.result.get("permodel", {}).get(f"{cls}:{request.args.get('key', '')}")
    if job and job.result and table in ("regions", "report", "bundle"):
        return job.result.get({"regions": "regions_csv", "report": "report_html", "bundle": "bundle_zip"}[table])
    r = _res(job, cls)
    if not r:
        return None
    key = {"summary": "summary_csv", "pairs": "pairs_csv", "details": "details_json", "single": "table_csv"}.get(table, f"{table}_csv")
    return r.get(key)


@main.get("/api/jobs/<job_id>/result")
def job_result(job_id):
    path = _table_path(_job(job_id), request.args.get("table", "summary"), request.args.get("cls"))
    if not path:
        return jsonify(error="no result"), 404
    limit = min(int(request.args.get("limit", 5000)), 20000)
    df = pd.read_csv(path, nrows=limit)
    total = sum(1 for _ in open(path)) - 1
    return jsonify(columns=list(df.columns), rows=json.loads(df.to_json(orient="records")), total=total, shown=len(df))


@main.get("/api/jobs/<job_id>/csv")
def job_csv(job_id):
    table = request.args.get("table", "summary")
    path = _table_path(_job(job_id), table, request.args.get("cls"))
    if not path:
        return jsonify(error="no result"), 404
    if table == "single":
        return send_file(path, mimetype="text/csv", as_attachment=True, download_name=os.path.basename(path))
    if table == "details":
        return send_file(path, mimetype="application/json", as_attachment=True, download_name="epitope_run_details.json")
    if table == "report":
        return send_file(path, mimetype="text/html", as_attachment=request.args.get("inline") != "1", download_name="epitope_report.html")
    if table == "bundle":
        return send_file(path, mimetype="application/zip", as_attachment=True, download_name="epitope_all_outputs.zip")
    return send_file(path, mimetype="text/csv", as_attachment=True, download_name=f"epitopes_{table}.csv")


@main.get("/api/jobs/<job_id>/detail")
def job_detail(job_id):
    """Every tool value for one peptide window, per allele (the expandable row in the results)."""
    r = _res(_job(job_id), request.args.get("cls"))
    if not r:
        return jsonify(error="no result"), 404
    df = pd.read_csv(r["master_csv"], low_memory=False)
    df = df[(df["Peptide"] == request.args.get("peptide", "")) & (df["Start"] == int(request.args.get("start", 0)))]
    return jsonify(columns=list(df.columns), rows=json.loads(df.to_json(orient="records")))


@main.get("/api/funnel")
def api_funnel():
    cls = int(request.args.get("mhc_class", 1))
    cat = [{"key": k, "label": sp.label, "cost": sp.cost, "protein": sp.protein, "alleles": sp.alleles}
           for k, sp in model_registry.SPECS.items() if sp.cls == cls]
    return jsonify(models=sorted(cat, key=lambda x: (x["cost"], x["label"])), templates={k: {"label": v[0], "stages": v[1]} for k, v in funnel.templates(cls).items()})


def _version():
    try:
        return open(os.path.join(HERE, "VERSION")).read().strip()
    except OSError:
        return "unknown"


@main.get("/api/version")
def api_version():
    return jsonify(version=_version())


@main.get("/api/update")
def api_update():
    """What is installed and whether a newer engine is on the remote.

    `?check=0` answers from disk without touching the network, for the page's first paint.
    """
    return jsonify(selfupdate.status(check_remote=request.args.get("check", "1") != "0"))


def _job_running():
    return any(j.state in ("queued", "running") for j in list(MANAGER._jobs.values()))


@main.post("/api/update/apply")
def api_update_apply():
    """Fast-forward the code folder. Refused while a run is going, because the run is
    importing this code; the workspace is never touched, so finished runs are unaffected."""
    if _job_running():
        return jsonify(ok=False, error="A run is going. Wait for it to finish (or cancel it) before updating."), 409
    r = selfupdate.apply()
    return jsonify(r), (200 if r.get("ok") else 400)


@main.post("/api/update/repair")
def api_update_repair():
    """Run the installer again over the models folder: fixes what a newer installer fixes.

    The code and the predictors are deliberately kept apart, so updating the code cannot
    repair a predictor that was installed by an older, buggier installer. This closes that
    gap from the page.
    """
    if _job_running():
        return jsonify(ok=False, error="A run is going. Wait for it to finish before repairing."), 409
    body = request.get_json(silent=True) or {}
    r = selfupdate.repair_start(models_dir=config.search_root(), light=bool(body.get("light")))
    return jsonify(r), (200 if r.get("ok") else 400)


@main.get("/api/update/repair")
def api_update_repair_status():
    return jsonify(selfupdate.repair_status())


#: What the page will take as an installable archive. The installer works out which tool
#: each one is for and refuses anything it does not recognise, so this list only has to
#: keep obviously-wrong files from being written to disk at all.
ARCHIVE_EXTS = (".tar.gz", ".tgz", ".zip")
#: NetMHCIIpan's data archive is the biggest of these at a little over 1 GB.
ARCHIVE_MAX_BYTES = 6 * 1024 * 1024 * 1024
#: The names --archive understands after KIND=; the page offers these when a file's own
#: name is ambiguous (DTU call every data download data.tar.gz).
ARCHIVE_KINDS = ("netmhcpan", "netmhcpan-data", "netmhciipan", "netmhciipan-data",
                 "pwmdef", "iedb1", "iedb2", "bepipred")


def _archive_upload_dir():
    return os.path.join(config.run_dir("uploads"), "archives")


@main.post("/api/install/archive")
def api_install_archive():
    """Install a tool from an archive the user downloaded themselves.

    This exists because of NetMHCpan: DTU will not let anything download it for you, so the
    file arrives in someone's Downloads folder and the install then has to happen by hand.
    Handing it to this page is the whole job - it runs the same installer the terminal
    does, with --archives-only so one upload does not start a full install as a side
    effect, and the existing repair log reports it.

    The browser never names the file on disk. Its name is kept only because the installer
    identifies a tarball by its basename, and it is reduced to a bare, safe name first; a
    request cannot choose a directory, an extension outside ARCHIVE_EXTS, or a `kind`
    outside ARCHIVE_KINDS. What is inside the archive is the installer's business: it lists
    the members and refuses absolute and ../ paths before unpacking anything.
    """
    if _job_running():
        return jsonify(ok=False, error="A run is going. Wait for it to finish before installing."), 409
    st = selfupdate.repair_status()
    if st.get("running"):
        return jsonify(ok=False, error="An install is already running; watch the log below."), 409

    f = request.files.get("file")
    if f is None or not (f.filename or "").strip():
        return jsonify(ok=False, error="No file was uploaded."), 400

    base = os.path.basename((f.filename or "").replace("\\", "/")).strip()
    low = base.lower()
    ext = next((e for e in ARCHIVE_EXTS if low.endswith(e)), None)
    if not ext:
        return jsonify(ok=False, error=f"{base or 'That file'} is not an archive; expected "
                                       f"one of {', '.join(ARCHIVE_EXTS)}."), 400
    # keep the name (the installer reads it to tell netMHCpan from its data archive) but
    # only the parts of it that cannot mean anything else
    safe = re.sub(r"[^A-Za-z0-9._-]", "_", base).lstrip(".") or ("archive" + ext)

    kind = (request.form.get("kind") or "").strip().lower()
    if kind and kind not in ARCHIVE_KINDS:
        return jsonify(ok=False, error=f"{kind} is not one of {', '.join(ARCHIVE_KINDS)}."), 400

    declared = request.content_length or 0
    if declared > ARCHIVE_MAX_BYTES:
        return jsonify(ok=False, error=f"That upload is {declared / 1e9:.1f} GB; the limit is "
                                       f"{ARCHIVE_MAX_BYTES // (1024 ** 3)} GB."), 413

    # Each upload gets its own fresh directory and keeps its own name. The name has to
    # survive: ar_kind reads the basename to tell netMHCpan from netMHCpan's data archive,
    # and prefixing it with anything (a request id, say) makes every file unrecognisable.
    # The directory is what keeps two uploads of the same name apart.
    updir = os.path.join(_archive_upload_dir(), uuid.uuid4().hex[:12])
    os.makedirs(updir, exist_ok=True)
    path = os.path.join(updir, safe)
    try:
        f.save(path)
    except OSError as e:
        return jsonify(ok=False, error=f"Could not save the upload: {e}"), 500

    size = os.path.getsize(path)
    if size == 0 or size > ARCHIVE_MAX_BYTES:
        os.unlink(path)
        return jsonify(ok=False, error=("That file is empty." if size == 0 else
                                        f"That file is {size / 1e9:.1f} GB; the limit is "
                                        f"{ARCHIVE_MAX_BYTES // (1024 ** 3)} GB.")), 400

    arg = f"{kind}={path}" if kind else path
    r = selfupdate.repair_start(models_dir=config.search_root(), archives=[arg],
                                archives_only=True)
    if not r.get("ok"):
        os.unlink(path)
        return jsonify(r), 400
    return jsonify(ok=True, name=base, size=size,
                   message=f"Installing from {base} ({size / 1e6:.0f} MB)."), 200


@main.post("/api/update/restart")
def api_update_restart():
    """Restart the server so the new code is loaded. The reply is sent first, then the
    process replaces itself; the page polls /api/version until it answers again."""
    if _job_running():
        return jsonify(ok=False, error="A run is going. Wait for it to finish before restarting."), 409

    def bye():
        time.sleep(0.7)                                  # let the response reach the browser
        os.chdir(HERE)
        os.execv(sys.executable, [sys.executable, *sys.argv])

    threading.Thread(target=bye, daemon=True).start()
    return jsonify(ok=True, message="Restarting; the page will come back in a few seconds.")


@main.get("/guide")
def guide():
    """The documentation page: models, inputs and outputs, methods, columns, glossary, references."""
    import docs
    return docs.page(), 200, {"Content-Type": "text/html; charset=utf-8"}


@main.get("/api/docs")
def api_docs():
    """The short help texts behind the '?' on table headers and result tiles."""
    import docs
    return jsonify(docs.api())


@main.get("/api/host")
def api_host():
    try:
        return jsonify(hostself.status())
    except (ValueError, config.ConfigError) as e:
        return jsonify(error=str(e)), 400


@main.post("/api/host/download")
def api_host_download():
    try:
        org = (request.get_json(silent=True) or {}).get("organism")
        if org and org not in hostself.ORGANISMS:
            return jsonify(error="organism must be " + " or ".join(hostself.ORGANISMS)), 400
        started = hostself.start_download(org)
    except (ValueError, config.ConfigError) as e:
        return jsonify(error=str(e)), 400
    return jsonify(started=started, **hostself.status())


@main.post("/api/host/check")
def api_host_check():
    """Compare pasted peptides (one per line, 5-40 residues) with the host proteome: the same columns a run adds."""
    if not hostself.available():
        return jsonify(error="The host proteome is not downloaded: Settings > Host proteome > Download."), 400
    text = (request.get_json(force=True) or {}).get("text", "")
    peps = list(dict.fromkeys(l.strip().upper() for l in text.splitlines() if l.strip() and not l.startswith(">")))[:5000]
    ix = hostself.index()
    rows = []
    for p in peps:
        r = hostself.check(p, ix) if 5 <= len(p) <= 40 else None
        rows.append({"Peptide": p, **(r or {"Host_Self": "not checked (5-40 standard residues)"})})
    return jsonify(rows=rows, organism=hostself.status()["name"])


def _host_error(params):
    """Validates the rules; a run that must drop host-like peptides cannot start without the proteome (flag mode only warns).

    Only the T-cell arms: the host check compares MHC-bound 9-mer cores, and a linear
    B-cell epitope has no core, so the B arm has no host_mode rule to validate yet
    (DESIGN_BCELL.md section 8.3)."""
    classes = pipeline_dual.T_ARMS if _is_dual(params) else (int(params.get("mhc_class", 1)),)
    classes = tuple(c for c in classes if c in pipeline_dual.T_ARMS)
    for c in classes:
        sub = (params.get(f"c{c}") if _is_dual(params) else params) or params
        r = consensus.resolve_rules(c, sub.get("preset") or params.get("preset") or "balanced", sub.get("rules") or params.get("rules"))
        if r["host_mode"] in ("exclude_identical", "exclude_near") and not hostself.available():
            return ("The host proteome is not downloaded, and this run is set to remove peptides that match it (strategy or rules). "
                    "Settings > Host proteome > Download first.")
    return None


@main.get("/api/cache")
def api_cache_get():
    n, b = runstore.size()
    return jsonify(size=predcache.size(), model_results={"entries": n, "bytes": b})


@main.delete("/api/cache")
def api_cache_clear():
    predcache.clear()
    runstore.clear()
    return jsonify(ok=True)


@main.delete("/api/reset")
def api_reset():
    """Forget what earlier runs computed: the prediction cache and the reusable class results.

    Stored runs are NOT touched: those are finished results and deleting them here would be a
    surprise. Projects deletes a run.
    """
    what = (request.args.get("what") or "all").lower()
    done = {}
    if what in ("all", "cache"):
        predcache.clear()
        done["prediction_cache"] = True
        # each model's finished output, which is what lets a run that lost one model
        # reuse the rest rather than recompute them (common/runstore.py)
        done["model_results"] = runstore.clear()
    if what in ("all", "checkpoints"):
        import shutil
        d = os.path.join(config.workspace(), "checkpoints")
        n = 0
        if os.path.isdir(d):
            n = len([x for x in os.listdir(d)])
            shutil.rmtree(d, ignore_errors=True)
        done["reusable_class_results"] = n
    return jsonify(ok=True, cleared=done)


def _profiles():
    out = {}
    for name in ("gentle", "balanced", "max"):
        config.set_profile(name)
        out[name] = config.performance()
    config.set_profile(None)
    return out


@main.get("/api/performance")
def api_performance_get():
    return jsonify(performance=config.load()["performance"], effective=config.performance(), profiles=_profiles())


@main.put("/api/performance")
def api_performance_put():
    body = request.get_json(force=True)
    try:
        cur = json.loads(config.raw_text())
        perf = {**config.DEFAULT["performance"], **cur.get("performance", {})}
        for k in perf:
            if k in body:
                perf[k] = str(body[k]) if k == "profile" else float(body[k]) if k == "timeout_minutes" else int(body[k])
        cur["performance"] = perf
        config.save_text(json.dumps(cur))
    except (ValueError, config.ConfigError) as e:
        return jsonify(error=str(e)), 400
    return jsonify(performance=perf, effective=config.performance())


@main.get("/api/rules")
def api_rules():
    import consensus
    cls = int(request.args.get("mhc_class", 1))
    return jsonify(presets={k: {"label": consensus.PRESET_INFO[k][0], "why": consensus.PRESET_INFO[k][1], "rules": v}
                            for k, v in consensus.preset_rules(cls).items()}, rank_by=list(consensus.RANK_BY))


@main.get("/api/jobs/<job_id>/report")
def job_report(job_id):
    job = _job(job_id)
    if not job or not job.result:
        return jsonify(error="no result"), 404
    r = job.result
    if r.get("dual"):
        out = {}
        for c, cr in r["classes"].items():
            with open(cr["details_json"]) as f:
                out[c] = {"consensus": cr["consensus"], "details": json.load(f)}
        return jsonify(dual=True, classes=out, summary=r["summary"])
    with open(r["details_json"]) as f:
        details = json.load(f)
    return jsonify(dual=False, classes={"1" if details.get("mhc_class", 1) == 1 else "2": {"consensus": r["consensus"], "details": details}}, summary=r["summary"])


immune_sim_app.register(main)        # Simulation tab + its Install / Update


@main.get("/")
def index():
    with open(os.path.join(HERE, "web", "index.html")) as f:        # re-read so UI edits show on refresh
        return f.read()


runs.mark_interrupted()
try:
    hostself.warm()                                  # build the host-proteome index in the background when it is already downloaded
except Exception:                                    # noqa: BLE001 - a broken config is reported where it is used
    pass
application = DispatcherMiddleware(main, {"/netmhcpan": netmhcpan_app.app, "/bigmhc": bigmhc_app.app})

if __name__ == "__main__":
    run_simple("127.0.0.1", int(os.environ.get("PORT", 5000)), application, threaded=True)
