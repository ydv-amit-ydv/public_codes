"""install_tools.sh: installing from archives you downloaded. Run: python test_install.py

The installer is the one part of the engine that a user meets before anything
else works, and the one part no other test touches. What is checked here is the
`--archive` path: the licence-gated DTU programs, and every open download for a
host that a particular network cannot reach.

Nothing is downloaded and nothing real is installed. The archives are fakes
shaped like the real ones -- the shape is the whole point, because every bug
this path can have is a shape bug: the data archive unpacked one level too
high, the program shipped under its version name, the execute bit lost on a
copy off a Windows drive, a macOS build requested by mistake.
"""
import io
import os
import shutil
import subprocess
import sys
import tarfile
import tempfile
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


def run(*args, dirname="models", expect=None):
    """Run the installer against a fresh (or named) models directory."""
    models = os.path.join(T, dirname)
    os.makedirs(models, exist_ok=True)
    r = subprocess.run(["bash", SH, "--dir", models, *args],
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

print(f"install tests passed ({checks} checks)")
