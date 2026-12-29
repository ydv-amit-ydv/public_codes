"""install_tools.sh: installing from archives you downloaded. Run: python test_install.py

The installer is the one part of the engine that a user meets before anything
else works, and the one part no other test touches. What is checked here is the
`--archive` path, and the order the MixMHC2pred definitions are looked for in:
the licence-gated DTU programs, and every open download for a host that a
particular network cannot reach.

Nothing is downloaded and nothing real is installed. The archives are fakes
shaped like the real ones -- the shape is the whole point, because every bug
this path can have is a shape bug: the data archive unpacked one level too
high, the program shipped under its version name, the execute bit lost on a
copy off a Windows drive, a macOS build requested by mistake.
"""
import functools
import glob
import http.server
import io
import json
import os
import shutil
import subprocess
import sys
import tarfile
import tempfile
import threading
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
SH = os.path.join(HERE, "install_tools.sh")
T = tempfile.mkdtemp()
DL = os.path.join(T, "dl")
os.makedirs(DL)
sys.path.insert(0, HERE)
from common import discover                                                # noqa: E402

checks = 0


def ck(cond, msg):
    global checks
    assert cond, msg
    checks += 1


def run(*args, dirname="models", expect=None, env=None):
    """Run the installer against a fresh (or named) models directory."""
    models = os.path.join(T, dirname)
    os.makedirs(models, exist_ok=True)
    e = dict(os.environ)
    e.update(env or {})
    r = subprocess.run(["bash", SH, "--dir", models, *args], env=e,
                       capture_output=True, text=True, cwd=HERE, timeout=600)
    if expect is not None:
        assert r.returncode == expect, f"exit {r.returncode} (wanted {expect})\n{r.stdout}\n{r.stderr}"
    return r.stdout + r.stderr, models


def tgz(name, files, mode=0o644):
    """A .tar.gz of {path_in_archive: bytes}."""
    p = os.path.join(DL, name)
    with tarfile.open(p, "w:gz") as t:
        for path, data in files.items():
            ti = tarfile.TarInfo(path)
            ti.size = len(data)
            ti.mode = mode
            t.addfile(ti, io.BytesIO(data))
    return p


# ------------------------------------------------------------------ the fakes
#
# DTU ship the program and its data as two separate downloads, both called
# something uninformative, and the program's compiled binary carries the version
# in its name while the tcsh wrapper asks for the bare one. All of that is here.

SCRIPT = (b"#! /bin/tcsh -f\n"
          b"setenv\tNMHOME\t/net/sund-nas.win.dtu.dk/storage/services/www/"
          b"packages/netMHCpan/4.2/netMHCpan-4.2\n")

# mode 0o644 throughout: a copy taken off a Windows drive has no execute bit on
# anything, the wrapper script included, and that is the commonest broken install.
PROG = tgz("netMHCpan-4.2dstatic.Linux.tar.gz", {
    "netMHCpan-4.2/netMHCpan": SCRIPT,
    "netMHCpan-4.2/netMHCpan-4.2.readme": b"readme\n",
    "netMHCpan-4.2/Linux_x86_64/bin/netMHCpan-4.2": b"ELF-ish\n",
})
DATA = tgz("data.tar.gz", {
    "data/version": b"4.2\n",
    "data/MHC_pseudo.dat": b"x\n",
    "data/allelelist": b"x\n",
})

# ------------------------------------------------------------------ 1. naming
#
# A file is recognised by its name, and the one that must NOT be mistaken for
# the data archive is netMHCpan-4.2dstatic: "dstatic" is not "-data", and a
# match on a bare "data" would send the program itself down the data path.

# The script installs things when it is sourced, so the naming function is
# lifted out of it and run on its own rather than the script being sourced.
text = io.open(SH, encoding="utf-8").read()
body = text[text.index("ar_kind() {"):]
body = body[:body.index("\n}\n") + 3]
probe = os.path.join(T, "ar_kind.sh")
io.open(probe, "w", encoding="utf-8").write(
    body + '\nfor f in "$@"; do printf "%s\\t%s\\n" "$f" "$(ar_kind "$f")"; done\n')
kinds = subprocess.run(
    ["bash", probe,
     "netMHCpan-4.2dstatic.Linux.tar.gz", "netMHCpan-4.2b.Linux.tar.gz",
     "netMHCIIpan-4.3e.Linux.tar.gz", "data.tar.gz", "netMHCpan-4.2-data.tar.gz",
     "netMHCIIpan_data.tar.gz", "PWMdef_Human.zip", "pwmdef_mouse.zip",
     "IEDB_NG_TC1-v0.2-beta.tar.gz", "IEDB_NG_TC2-v0.2.3-beta.tar.gz",
     "BepiPred-3.0-main.zip", "holiday-photos.zip",
     "netMHCpan-4.2b.Linux.tar.gz:Zone.Identifier"],
    capture_output=True, text=True, timeout=60, check=True).stdout
got = {}
for line in kinds.splitlines():
    name, _, kind = line.partition("\t")
    got[name] = kind
want = {
    "netMHCpan-4.2dstatic.Linux.tar.gz": "netmhcpan",
    "netMHCpan-4.2b.Linux.tar.gz": "netmhcpan",
    "netMHCIIpan-4.3e.Linux.tar.gz": "netmhciipan",
    "data.tar.gz": "dtu-data",
    "netMHCpan-4.2-data.tar.gz": "netmhcpan-data",
    "netMHCIIpan_data.tar.gz": "netmhciipan-data",
    "PWMdef_Human.zip": "pwmdef",
    "pwmdef_mouse.zip": "pwmdef",
    "IEDB_NG_TC1-v0.2-beta.tar.gz": "iedb1",
    "IEDB_NG_TC2-v0.2.3-beta.tar.gz": "iedb2",
    "BepiPred-3.0-main.zip": "bepipred",
    "holiday-photos.zip": "",                      # not ours: say so, do not guess
    "netMHCpan-4.2b.Linux.tar.gz:Zone.Identifier": "",   # Windows metadata, not an archive
}
for name, kind in want.items():
    ck(got.get(name) == kind, f"{name} read as {got.get(name)!r}, wanted {kind!r}")

print(f"archive naming ok: {len(want)} names, and 4.2dstatic is not read as a data archive")

# ------------------------------------------------------------------ 2. install
#
# The end that matters: after this, discover.py -- the engine's own eyes --
# must find the install, call the binary ok, and find the data.

out, models = run("--only", "netmhcpan", "--archive", PROG, "--archive", DATA, expect=0)
home = discover.find_netmhcpan(models)
ck(home is not None, f"the engine found no netMHCpan install\n{out}")
state, detail = discover.netmhcpan_binary(home)
ck(state == "ok", f"binary: {state} {detail}")
ok, detail = discover.netmhcpan_data(home)
ck(ok, f"data: {detail}")

# the three repairs, each the subject of a paragraph in INSTALL.md 6.1
ck(os.access(os.path.join(home, "netMHCpan"), os.X_OK),
   "the wrapper script is not executable (a copy off a Windows drive loses that)")
binp = os.path.join(home, "Linux_x86_64", "bin", "netMHCpan")
ck(os.path.islink(binp) and os.readlink(binp) == "netMHCpan-4.2",
   "the version-named binary was not linked to the bare name the script asks for")
ck(os.path.isfile(os.path.join(home, "Linux_x86_64", "data", "version")),
   "the data was left where the readme puts it, not where 4.2 reads it")
ck("Linux_x86_64/data" in out, "the data move was not reported")

print("netMHCpan from an archive ok: unpacked, execute bits, binary linked, data in place")

# re-running must change nothing and must not fail
again, _ = run("--only", "netmhcpan", "--archive", PROG, "--archive", DATA,
               dirname="models", expect=0)
ck("already installed" in again, f"a second run did not leave the install alone\n{again}")
ck("already in place" in again, "a second run did not leave the data alone")

print("re-running ok: an install already there is left alone")

# ------------------------------------------------------------------ 3. refusals

# (a) an archive that writes outside the folder it is unpacked into. tar drops a
#     leading "/" but follows "../" without complaint, so this is checked before
#     anything is unpacked, not after.
for name, member in (("netMHCpan-climb.Linux.tar.gz", "../../pwned"),
                     ("netMHCpan-absolute.Linux.tar.gz", "/etc/pwned")):
    p = tgz(name, {member: b"pwned\n"})
    out, models = run("--only", "netmhcpan", "--archive", p, dirname="refuse", expect=2)
    ck("refusing" in out, f"{name} was not refused\n{out}")
    ck(not os.path.exists(os.path.join(T, "pwned")), "a member escaped the target folder")
    ck(not os.path.isdir(os.path.join(models, "netmhc")), "something was unpacked anyway")

# (b) a path that is not there, and a file we have no idea about. Both stop the
#     run before any installing, so a typo does not surface twenty minutes later.
out, _ = run("--only", "netmhcpan", "--archive", os.path.join(DL, "nope.tar.gz"),
             dirname="refuse", expect=2)
ck("no such file" in out, out)
junk = os.path.join(DL, "holiday-photos.zip")
with zipfile.ZipFile(junk, "w") as z:
    z.writestr("a.jpg", "x")
out, _ = run("--only", "netmhcpan", "--archive", junk, dirname="refuse", expect=2)
ck("do not recognise" in out and "KIND=" in out, out)

# (c) the program archive handed over as the data archive: it has no `version`
#     file, which is the only thing that makes a folder the data folder.
out, _ = run("--only", "netmhcpan", "--archive", PROG,
             "--archive", "netmhcpan-data=" + PROG, dirname="wrongdata", expect=1)
ck("holds no version file" in out, out)

# (d) the macOS download, which is the same name but the wrong build
mac = tgz("netMHCpan-4.2b.Darwin.tar.gz", {
    "netMHCpan-4.2/netMHCpan": SCRIPT,
    "netMHCpan-4.2/Darwin_x86_64/bin/netMHCpan": b"mach-o\n",
})
out, _ = run("--only", "netmhcpan", "--archive", "netmhcpan=" + mac,
             dirname="mac", expect=1)
ck("macOS build" in out, out)

print("refusals ok: path traversal, missing file, unknown file, wrong data archive, macOS build")

# ------------------------------------------------------------------ 4. no archive

# With nothing supplied the step is not a failure, it is not wanted: there is
# nothing a script may do about a licence form.
out, models = run("--only", "mixmhcpred", "--dry-run", dirname="none", expect=0)
ck("netmhcpan" in out.split("not requested:")[1].split("\n")[0], out)
out, _ = run("--only", "netmhcpan", dirname="none", expect=1)
ck("licence-gated" in out and "services.healthtech.dtu.dk" in out, out)
ck("--archive" in out, "the hint does not say how to install it once they have it")

print("licence note ok: skipped silently by default, explained when asked for directly")

# ------------------------------------------------------------------ 5. PWMdef
#
# The download that actually failed on a real install: mixmhc2pred.unil.ch never
# answered, and curl's own five-minute connect timeout, retried, cost a quarter
# of an hour. The allele definitions are small, so the way out is to fetch them
# anywhere else and hand them over.

pw = os.path.join(DL, "PWMdef_Human.zip")
with zipfile.ZipFile(pw, "w") as z:
    # the zip holds them one folder deep, which is the bug INSTALL.md 8.1c is about
    z.writestr("PWMdef_Human/DRB1_01_01.txt", "x")
    z.writestr("PWMdef_Human/DRB1_03_01.txt", "x")
models = os.path.join(T, "pwmdef")
os.makedirs(os.path.join(models, "gfeller", "MixMHC2pred", ".git"))      # a clone is already there
out, _ = run("--only", "mixmhc2pred", "--archive", pw, dirname="pwmdef", expect=0)
defs = os.path.join(models, "gfeller", "MixMHC2pred", "PWMdef")
ck(os.path.isfile(os.path.join(defs, "DRB1_01_01.txt")),
   f"the allele definitions are not directly in PWMdef/\n{out}")
ck("nothing downloaded" in out, out)
ck("unil.ch" not in out, "it went to the network anyway")

print("PWMdef from a local zip ok: flattened into PWMdef/, nothing downloaded")

# ------------------------------------------------------------------ 6. --from

# A whole Downloads folder at once, with files that are not ours sitting in it.
# Its own folder, because the refusals above left poisoned archives in DL and a
# --from over those stops the run, which is the right answer and tested there.
FROM = os.path.join(T, "Downloads")
os.makedirs(FROM)
for src in (PROG, DATA, junk):
    shutil.copy(src, FROM)
out, models = run("--only", "netmhcpan", "--from", FROM, dirname="fromdir", expect=0)
ck("file(s) this script recognises" in out, out)
ck(discover.find_netmhcpan(models) is not None, f"--from did not install it\n{out}")
ck("holiday-photos" not in out, "it picked up a file that is not ours")

print(f"--from ok: a Downloads folder is read, {os.path.basename(junk)} left alone")

# ------------------------------------------------------------------ 7. dry run

before = sorted(os.listdir(T))
out, models = run("--only", "netmhcpan", "--archive", PROG, "--archive", DATA,
                  "--dry-run", dirname="dry", expect=0)
ck("tar -xzf" in out, "a dry run did not say what it would unpack")
ck(not os.path.isdir(os.path.join(models, "netmhc")), "a dry run unpacked something")

print("dry run ok: says what it would do, changes nothing")

# ------------------------------------------------------------------ 8. where the
#                                                     MixMHC2pred definitions come from
#
# The program is on GitHub; its per-allele PWM definitions are not, and that is the
# download that failed in the field. It is now tried in order -- the two names of the
# Gfeller server, then the project's own GitHub release -- and a local server stands in
# for all of them here so the whole chain actually runs.
#
# The definitions are version-matched to the model, and that is the danger: 2.0 and 2.1
# use the same file names and the same format, so a folder holding some of each is
# accepted in silence and scores some alleles against the wrong model. Whichever source
# fills PWMdef/ therefore fills all of it, and which one it was is recorded.

SRV = os.path.join(T, "srv")
os.makedirs(os.path.join(SRV, "data", "PWMdef"))
os.makedirs(os.path.join(SRV, "rel"))

HUMAN = ["DRB1_01_01", "DRB1_03_01", "DRB1_15_01", "DPA1_02_01__DPB1_01_01"]
MOUSE = ["H2_IAb", "H2_IAd"]


def defn(allele):
    return f"Allele\t{allele}\nType\tStandard\nn_specificities\t1\n"


# shaped like the real ones: the definitions sit one folder deep inside the zip
for species, alleles in (("Human", HUMAN), ("Mouse", MOUSE)):
    with zipfile.ZipFile(os.path.join(SRV, "data", "PWMdef", f"PWMdef_{species}.zip"), "w") as z:
        for a in alleles:
            z.writestr(f"PWMdef_{species}/{a}.txt", defn(a))

# shaped like a release asset: the whole program tree, definitions inside it, and a .txt
# at the top that is NOT a definition and must not be collected
with zipfile.ZipFile(os.path.join(SRV, "rel", "MixMHC2pred-2.1.zip"), "w") as z:
    for a in HUMAN:
        z.writestr(f"MixMHC2pred-2.1/PWMdef/{a}.txt", defn(a))
    z.writestr("MixMHC2pred-2.1/README.txt", "not a definition\n")
    z.writestr("MixMHC2pred-2.1/test/testData.txt", "peptides\n")

# a release that carries a zip with no definitions in it at all
with zipfile.ZipFile(os.path.join(SRV, "rel", "docs.zip"), "w") as z:
    z.writestr("docs/manual.txt", "x\n")

httpd = http.server.ThreadingHTTPServer(
    ("127.0.0.1", 0),
    functools.partial(http.server.SimpleHTTPRequestHandler, directory=SRV))
httpd.timeout = 30
threading.Thread(target=httpd.serve_forever, daemon=True).start()
BASE = "http://127.0.0.1:%d" % httpd.server_address[1]
DEAD = "http://127.0.0.1:1 http://127.0.0.1:2"      # nothing listens on either


def api(*assets):
    """Write a releases/latest body naming these files under rel/."""
    body = {"tag_name": "v2.1.test",
            "assets": [{"name": a, "browser_download_url": f"{BASE}/rel/{a}"} for a in assets]}
    with io.open(os.path.join(SRV, "api.json"), "w", encoding="utf-8") as f:
        json.dump(body, f)
    return f"{BASE}/api.json"


def clone_at(name):
    """A models dir with the MixMHC2pred clone already in it, so no network is needed."""
    d = os.path.join(T, name, "gfeller", "MixMHC2pred", ".git")
    shutil.rmtree(os.path.join(T, name), ignore_errors=True)
    os.makedirs(d)
    return os.path.join(T, name, "gfeller", "MixMHC2pred", "PWMdef")


def source_of(pwmdef):
    f = os.path.join(pwmdef, ".source")
    return io.open(f, encoding="utf-8").read().splitlines()[0] if os.path.isfile(f) else ""


def defs_in(pwmdef):
    return sorted(n[:-4] for n in os.listdir(pwmdef) if n.endswith(".txt"))


# (a) the first source answers
pwm = clone_at("pwm_a")
out, _ = run("--only", "mixmhc2pred", dirname="pwm_a", expect=0,
             env={"PWM_BASE": BASE})
ck(defs_in(pwm) == sorted(HUMAN + MOUSE), f"{defs_in(pwm)}\n{out}")
ck(source_of(pwm) == BASE, f"source recorded as {source_of(pwm)!r}")

# (b) the first is unreachable, the second answers -- and the 25-second cap is what makes
#     this bearable at all: curl's own default would be five minutes per try, three times.
pwm = clone_at("pwm_b")
out, _ = run("--only", "mixmhc2pred", dirname="pwm_b", expect=0,
             env={"PWM_BASE": "http://127.0.0.1:1 " + BASE, "FETCH_CONNECT": "2"})
ck(defs_in(pwm) == sorted(HUMAN + MOUSE), f"{defs_in(pwm)}\n{out}")
ck(source_of(pwm) == BASE, f"source recorded as {source_of(pwm)!r}")
ck("no definitions from http://127.0.0.1:1" in out, out)

# (c) the Gfeller server is gone entirely, so the project's own release is used. It carries
#     the human alleles only, and nothing in it that is not a definition.
pwm = clone_at("pwm_c")
out, _ = run("--only", "mixmhc2pred", dirname="pwm_c", expect=0,
             env={"PWM_BASE": DEAD, "PWM_API": api("MixMHC2pred-2.1.zip"), "FETCH_CONNECT": "2"})
ck(defs_in(pwm) == sorted(HUMAN), f"{defs_in(pwm)}\n{out}")
ck("README" not in " ".join(defs_in(pwm)), "it collected a .txt that is not a definition")
ck("testData" not in " ".join(defs_in(pwm)), "it collected the test input")
ck(source_of(pwm) == "GitHub release: MixMHC2pred-2.1.zip", repr(source_of(pwm)))
ck("the other species are on the Gfeller server only" in out,
   "it did not say the release covers human alleles only")

# (d) every source fails: say so, and say which single small file fixes it
pwm = clone_at("pwm_d")
out, _ = run("--only", "mixmhc2pred", dirname="pwm_d", expect=1,
             env={"PWM_BASE": DEAD, "PWM_API": api("docs.zip"), "FETCH_CONNECT": "2"})
ck(defs_in(pwm) == [], "something was installed from a release with no definitions in it")
ck("no allele definitions in it" in out, out)
ck("PWMdef_Human.zip" in out and "--archive" in out,
   "the way out was not named")

# (e) a folder that is already filled is left alone, whatever is reachable. This is the
#     version guard: topping up from a second source is what must never happen.
pwm = clone_at("pwm_e")
run("--only", "mixmhc2pred", dirname="pwm_e", expect=0, env={"PWM_BASE": BASE})
before = defs_in(pwm)
out, _ = run("--only", "mixmhc2pred", dirname="pwm_e", expect=0,
             env={"PWM_BASE": DEAD, "PWM_API": api("MixMHC2pred-2.1.zip")})
ck(defs_in(pwm) == before, "a second run changed the definitions")
ck("already present" in out and BASE in out,
   f"a second run did not name the source it already had\n{out}")

print(f"PWMdef sources ok: {len(HUMAN + MOUSE)} definitions, host chain, release mirror, "
      "one source per folder")

# (f) A guard rail, not a behaviour test. MixMHC2pred tracked these definitions in git
#     until v2.0.2 removed them, so `git checkout v2.0.RC -- PWMdef` yields 6,889 of them
#     in one command with no download at all. They are the 2.0 PWMs, the names and format
#     are identical to 2.1's, and MixMHC2pred takes them without complaint -- every %Rank
#     then comes from one version's PWMs under another version's model, invisibly. It is
#     exactly the kind of shortcut a later reader would add in good faith.
sh = io.open(SH, encoding="utf-8").read()
ck("v2.0.RC" in sh, "the note explaining why the git-tracked definitions are not used is gone")
# comments stripped: the note itself spells the command out, which is the point of it
code = "\n".join(l for l in sh.splitlines() if not l.lstrip().startswith("#"))
ck("git checkout" not in code and "git show" not in code,
   "something now takes the definitions out of git history: they are the 2.0 PWMs, and "
   "the installed model is 2.1 -- see the note above PWM_BASE in install_tools.sh")

print("version guard ok: the 2.0 definitions tracked in git are deliberately not a fallback")

# ---------------------------------------------------------------------------------------
# The single-executable ("dstatic") netMHCpan build.
#
# DTU ship netMHCpan-4.2dstatic.Linux.tar.gz as one statically linked program with data/
# already inside it and no Linux_x86_64/ folder at all. Everything here used to require
# that folder, so this build installed correctly and was then invisible to the engine. The
# fixture below is the real archive's shape, taken from a listing of one: the program at
# the top with no execute bit (a copy off a Windows drive has none anywhere), data/version,
# and the macOS AppleDouble junk DTU's own tarball carries.
STATIC = os.path.join(T, "DTUstatic")
os.makedirs(STATIC, exist_ok=True)
ELF = b"\x7fELF\x02\x01\x01\x00" + b"static netMHCpan"
_sd = "netMHCpan-4.2/data"
static_tgz = os.path.join(STATIC, "netMHCpan-4.2dstatic.Linux.tar.gz")
with tarfile.open(static_tgz, "w:gz") as tf:
    def _add(name, data, mode=0o644):
        ti = tarfile.TarInfo(name); ti.size = len(data); ti.mode = mode
        tf.addfile(ti, io.BytesIO(data))
    _add("netMHCpan-4.2/netMHCpan", ELF, 0o644)          # no execute bit, as it arrives
    _add(f"{_sd}/version", b"netMHCpan-4.2d\n")
    _add(f"{_sd}/.DS_Store", b"\x00\x01")
    _add(f"{_sd}/matrices/BLOSUM50", b"x\n")
    _add(f"{_sd}/matrices/._BLOSUM62", b"\x00\x01")
    _add(f"{_sd}/threshold/YYATYRNIFTNTYENIAYWTYNYYTWADLAYLWH.thr.elcont", b"t\n")
    _add(f"{_sd}/training.pseudo", b"p\n")

out, models = run("--only", "netmhcpan", "--archive", static_tgz,
                  dirname="static", expect=0)
ck("single-executable" in out, f"the dstatic build was not recognised as one\n{out}")
ck("second archive" in out, "it did not say the separate data download is not needed")

home = discover.find_netmhcpan(models)
ck(home is not None, "the engine cannot find a dstatic install (no Linux_x86_64/ folder)")
ck(discover.is_static_build(home), "the dstatic program was not read as the program itself")
state, detail = discover.netmhcpan_binary(home)
ck(state in ("ok", "fixed"), f"netmhcpan_binary says {state}: {detail}")
ck(os.access(os.path.join(home, "netMHCpan"), os.X_OK), "the execute bit was not restored")
ok, detail = discover.netmhcpan_data(home)
ck(ok, f"the data that shipped inside the archive was not accepted: {detail}")
ck("shipped inside" in detail, f"the data detail does not say where it came from: {detail}")
# no NMHOME to patch in a compiled program: the path must come back unchanged, and in
# particular reading it as text must not raise
ck(discover.runnable_netmhcpan(home, T) == os.path.join(home, "netMHCpan"),
   "runnable_netmhcpan did not hand back the static program unchanged")
# the engine must also repair a by-hand install, where no installer set the bit
os.chmod(os.path.join(home, "netMHCpan"), 0o644)
state, _ = discover.netmhcpan_binary(home)
ck(state == "fixed" and os.access(os.path.join(home, "netMHCpan"), os.X_OK),
   f"the engine did not put back the execute bit on a by-hand dstatic install ({state})")
ck(not glob.glob(os.path.join(home, "**", "*Zone.Identifier*"), recursive=True),
   "Windows' Zone.Identifier side files were left behind")

print("dstatic netMHCpan ok: installed, found, data accepted, execute bit repaired")

# ---------------------------------------------------------------------------------------
# conda refusing the job.
#
# Anaconda put their own channels behind a Terms of Service gate that refuses
# non-interactive use. On a stock miniconda that single error - CondaToSNonInteractiveError
# - failed six steps of this script in one run. Two things must hold now: environments are
# asked for from conda-forge, which has no such gate, and if conda refuses anyway the tool
# gets a virtualenv instead of being lost.
CONDA_STUB = os.path.join(T, "fakeconda")
os.makedirs(CONDA_STUB, exist_ok=True)
TOS = """CondaToSNonInteractiveError: Terms of Service have not been accepted for the following channels.
    - https://repo.anaconda.com/pkgs/main
    - https://repo.anaconda.com/pkgs/r
"""
io.open(os.path.join(CONDA_STUB, "conda"), "w", encoding="utf-8").write(
    '#!/bin/sh\n'
    'echo "$@" >> "$0.calls"\n'
    'case "$1" in\n'
    '  env) echo "# conda environments:"; exit 0 ;;\n'
    f'  create) cat <<\'EOF\'\n{TOS}EOF\n'
    '          exit 1 ;;\n'
    'esac\n'
    'exit 1\n')
os.chmod(os.path.join(CONDA_STUB, "conda"), 0o755)

env = dict(PATH=CONDA_STUB + os.pathsep + os.environ["PATH"])
out, models = run("--only", "bepipred", "--dry-run", dirname="tos", env=env)
ck("--override-channels -c conda-forge" in out,
   f"environments are not asked for from conda-forge, which is the channel with no ToS gate\n{out}")

calls = os.path.join(CONDA_STUB, "conda.calls")
if os.path.exists(os.path.join(CONDA_STUB, "conda.calls")):
    os.remove(calls)
# a real (non-dry) run: conda refuses, and the step must still finish
out, models = run("--only", "bepipred", dirname="tos2", env=env)
ck("Terms of Service" in out, f"conda's own refusal was swallowed\n{out[-3000:]}")
ck("conda tos accept" in out, "the user was not told how to accept them if they want to")
ck("continuing with a virtualenv" in out, f"the step did not fall back to a virtualenv\n{out[-3000:]}")
ck("FAILED: bepipred" not in out, f"conda's refusal still failed the step\n{out[-3000:]}")
venv = os.path.join(models, "BepiPred-3.0", ".venv", "bin", "python")
ck(os.path.exists(venv), f"no virtualenv was built after conda refused\n{out[-2000:]}")
# and the engine must find that virtualenv without being told
ck(discover.find_env_python(os.path.join(models, "BepiPred-3.0"),
                            "IMMUNOFORGE_BEPIPRED_PYTHON", ("esm",), "bepipred") == venv,
   "the engine does not find the virtualenv conda's refusal fell back to")

print("conda ToS ok: conda-forge is asked for, and a refusal falls back to a virtualenv")

# ---------------------------------------------------------------------------------------
# The CD4episcore empty-result patch.
#
# IEDB right-join NN-align's output against every peptide asked for, so when NN-align
# returns nothing the Score column arrives empty and of dtype object, and round() dies
# inside numpy with a message that names neither CD4episcore nor NN-align. The installer
# coerces the column first. The line below is IEDB's, copied from
# ng_tc2-v0.2.3-beta/src/predictions.py.
CD4 = os.path.join(T, "tc2fix", "src")
os.makedirs(CD4, exist_ok=True)
_orig = ("import pandas as pd\n"
         "def f(df_imm, pep_df):\n"
         "            df_imm_mapped = pd.merge(df_imm, pep_df, on='peptide', how='right')\n"
         "            df_imm_mapped['Imm_score'] = round((1 - df_imm_mapped['Score']) * 100, 4)\n"
         "            return df_imm_mapped\n")
io.open(os.path.join(CD4, "predictions.py"), "w", encoding="utf-8").write(_orig)

def _cd4fix(home):
    """Run just the installer's cd4_score_fix against `home`."""
    sh = io.open(SH, encoding="utf-8").read()
    body = sh[sh.index("cd4_score_fix() {"):]
    body = body[:body.index("\n}\n") + 3]
    f = os.path.join(T, "cd4fix.sh")
    io.open(f, "w", encoding="utf-8").write(
        "set -u\nDRY=0\ninfo(){ printf '%s\\n' \"$*\"; }\n" + body + '\ncd4_score_fix "$1"\n')
    return subprocess.run(["bash", f, home], capture_output=True, text=True, timeout=120).stdout

_home = os.path.join(T, "tc2fix")
_out = _cd4fix(_home)
ck("applied" in _out, f"the CD4episcore fix did not apply\n{_out}")
_txt = io.open(os.path.join(CD4, "predictions.py"), encoding="utf-8").read()
ck("to_numeric(df_imm_mapped['Score'], errors='coerce')" in _txt, "the coercion was not inserted")
ck(_txt.index("to_numeric") < _txt.index("['Imm_score'] = round"), "the coercion landed after the round")
compile(_txt, "predictions.py", "exec")                       # still valid Python
ck("already applied" in _cd4fix(_home), "a second run patched it twice")
ck(io.open(os.path.join(CD4, "predictions.py"), encoding="utf-8").read() == _txt,
   "a second run changed the file again")
# a bundle whose line has moved or gone is left alone rather than mangled
_other = os.path.join(T, "tc2other", "src")
os.makedirs(_other, exist_ok=True)
io.open(os.path.join(_other, "predictions.py"), "w", encoding="utf-8").write("x = 1\n")
ck("not in this bundle version" in _cd4fix(os.path.join(T, "tc2other")),
   "a bundle without that line was not left alone")
ck(io.open(os.path.join(_other, "predictions.py"), encoding="utf-8").read() == "x = 1\n",
   "a bundle without that line was edited anyway")

print("CD4episcore fix ok: coercion inserted once, file still parses, other versions untouched")

print(f"install tests passed ({checks} checks)")
