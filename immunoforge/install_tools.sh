#!/usr/bin/env bash
# Install the open-licence predictors for the Immunoforge.
#
# Conda-based by default: each predictor gets its own conda environment, named so that
# the engine finds it on its own (discover.py prefers an environment whose name contains
# the tool's name). With --venv, or when conda is absent, a virtualenv is made inside
# each tool's folder instead.
#
# Covers the tools that can be fetched without accepting a licence form:
#   MixMHCpred 3.0, PRIME 2.1, MixMHC2pred 2.1, BigMHC, MHCflurry 2, ImmuScope-IM, TLimmuno2
# and, with --iedb, IEDB's two next-generation standalones (NetCTLpan/NetChop and
# NetMHCIIpan/CD4episcore; about 2.4 GB together).
#
# NetMHCpan 4.2 cannot be DOWNLOADED here: DTU require you to accept their licence on
# their own site, so no script can fetch it. Once you have the tarball, this script does
# install it:
#
#   bash install_tools.sh --archive ~/Downloads/netMHCpan-4.2dstatic.Linux.tar.gz \
#                         --archive ~/Downloads/data.tar.gz
#
# --archive takes any file you had to download by hand and puts it where the engine looks,
# with the unpacking, the execute bits and the data folder done for you. See INSTALL.md 6.1.
#
# Every step is skipped when its result is already there, so re-running is safe.
#
# Tested on Ubuntu under WSL2, and run end to end on a container with python3 3.13, no
# conda and no distribution python3.11 - the hardest case, because three steps pin wheels
# that stop at 3.11. Eight of the nine steps installed there (the ninth, MixMHC2pred, only
# because that network blocks all three of its sources). INSTALL.md section 2.2 lists the
# apt packages.
#
# Usage:
#   bash install_tools.sh [--dir DIR] [--iedb] [--only NAME,NAME] [--venv] [--dry-run]
#                         [--archive FILE] [--from DIR] [--archives-only]
#
#   --dir DIR      where the tool folders go (default ~/local_engines)
#   --iedb         also download the two IEDB bundles (large)
#   --only LIST    install only these, comma separated:
#                  mixmhcpred,prime,mixmhc2pred,bigmhc,mhcflurry,immuscope,tlimmuno2,
#                  bepipred,screen,netmhcpan,netmhciipan,iedb1,iedb2
#   --archive FILE install from a file you already downloaded, instead of fetching it.
#                  Repeatable. The file is recognised by its name; to say so yourself,
#                  write --archive KIND=FILE with KIND one of
#                  netmhcpan, netmhcpan-data, netmhciipan, netmhciipan-data,
#                  pwmdef, iedb1, iedb2, bepipred.
#   --archives-only  do only the steps the --archive files are for, nothing else. This is
#                  what the Settings page uses when you hand it a tarball: one upload must
#                  not start a full install as a side effect.
#   --qemu         wrap NN-align's binaries with qemu even though they start here. Use it
#                  when CD4episcore returns nothing on every batch: those binaries crash
#                  on real input on some recent CPUs while starting fine. INSTALL.md 8.1(b).
#   --from DIR     take every archive this script recognises out of DIR (your Downloads
#                  folder, say) and install each one. Nothing else in DIR is touched.
#   --venv         use python3 -m venv instead of conda
#   --dry-run      print what would happen, change nothing

set -u -o pipefail

DIR="$HOME/local_engines"
WANT_IEDB=0
ONLY=""
ARCHIVES_ONLY=0
FORCE_QEMU=0
DRY=0
ARCHIVES=()
FROM=""
FORCE_VENV=0
PY="${PYTHON:-python3}"
TORCH_CPU="https://download.pytorch.org/whl/cpu"

while [ $# -gt 0 ]; do
  case "$1" in
    --dir)     DIR="${2:?--dir needs a path}"; shift 2 ;;
    --iedb)    WANT_IEDB=1; shift ;;
    --only)    ONLY="${2:?--only needs a list}"; shift 2 ;;
    --archives-only) ARCHIVES_ONLY=1; shift ;;
    --qemu)    FORCE_QEMU=1; shift ;;
    --archive) ARCHIVES+=("${2:?--archive needs a file}"); shift 2 ;;
    --from)    FROM="${2:?--from needs a directory}"; shift 2 ;;
    --venv)    FORCE_VENV=1; shift ;;
    --dry-run) DRY=1; shift ;;
    -h|--help) awk 'NR>1 && /^#/ {sub(/^# ?/,""); print; next} NR>1 {exit}' "$0"; exit 0 ;;
    *) echo "unknown option: $1 (try --help)" >&2; exit 2 ;;
  esac
done

DIR="${DIR/#\~/$HOME}"
DONE=(); SKIPPED=(); FAILED=()

say()  { printf '\n\033[1m==> %s\033[0m\n' "$*"; }
info() { printf '    %s\n' "$*"; }
run()  { if [ "$DRY" = 1 ]; then printf '    $ %s\n' "$*"; else eval "$@"; fi; }

# ---------------------------------------------------------------- conda or venv

CONDA=""
if [ "$FORCE_VENV" = 0 ]; then
  if command -v mamba >/dev/null 2>&1; then CONDA="mamba"            # same CLI, much faster solver
  elif command -v conda >/dev/null 2>&1; then CONDA="conda"
  elif [ -n "${CONDA_EXE:-}" ] && [ -x "$CONDA_EXE" ]; then CONDA="$CONDA_EXE"
  fi
fi

env_exists() {                                 # env_exists <name>
  [ -n "$CONDA" ] || return 1
  "$CONDA" env list 2>/dev/null | awk '{print $1}' | grep -qx "$1"
}

# Which kind of environment the tool being installed right now actually got. ensure_env
# sets it; env_has and env_pip read it. It is not simply "is conda here", because conda
# being here is no longer the same as conda working - see conda_refused below.
ENV_MODE=venv

# ensure_env <conda name> <venv dir> <python version> <import check> <pip args...>
#
# Creates the environment if missing and installs the packages if the import check
# fails. Returns the interpreter path in REPLY_PY.
#
# Environments are built from conda-forge with --override-channels. Anaconda put their own
# channels (repo.anaconda.com/pkgs/main and /pkgs/r) behind a Terms of Service gate that
# refuses non-interactive use until it is accepted, and on a stock miniconda that single
# refusal - CondaToSNonInteractiveError - took out six of this script's steps in one run.
# conda-forge has no such gate, is where these packages belong, and is what a Miniforge
# install already defaults to, so asking for it explicitly costs nothing and removes the
# difference between the two kinds of conda.
#
# And if conda refuses anyway, for that reason or any other, the tool gets a plain
# virtualenv instead of being lost. The engine finds either, so nothing downstream can tell
# which one a tool ended up with.
ensure_env() {
  local name="$1" vdir="$2" pyver="$3" check="$4"; shift 4
  local log
  REPLY_PY=""; ENV_MODE=venv
  if [ -n "$CONDA" ]; then
    ENV_MODE=conda
    if env_exists "$name"; then
      info "conda env exists: $name"
    elif [ "$DRY" = 1 ]; then
      info "\$ $CONDA create -y -q -n $name python=$pyver --override-channels -c conda-forge"
    else
      log="$(mktemp)"
      if ! "$CONDA" create -y -q -n "$name" "python=$pyver" \
             --override-channels -c conda-forge >"$log" 2>&1; then
        conda_refused "$name" "$log"
        ENV_MODE=venv
      fi
      rm -f "$log"
    fi
    if [ "$ENV_MODE" = conda ] && [ "$DRY" != 1 ]; then
      REPLY_PY="$("$CONDA" run -n "$name" python -c 'import sys; print(sys.executable)' 2>/dev/null)"
      if [ -z "$REPLY_PY" ]; then
        info "the conda env '$name' does not answer; using a virtualenv instead"
        ENV_MODE=venv
      fi
    fi
  fi
  if [ "$ENV_MODE" = conda ]; then
    info "environment: conda env '$name' (found by the engine automatically)"
  else
    if [ -x "$vdir/bin/python" ]; then
      info "environment exists: $vdir/"
    else
      run "'$PY' -m venv '$vdir'" || return 1
      run "'$vdir/bin/pip' install -q --upgrade pip" || true
    fi
    REPLY_PY="$vdir/bin/python"
    info "environment: $vdir/"
  fi
  [ $# -gt 0 ] || return 0
  env_pip "$name" "$vdir" "$check" "$@"
}

# Say what conda said, then say it does not matter.
conda_refused() {                              # conda_refused <name> <log file>
  local l
  info "conda would not create the environment '$1':"
  while IFS= read -r l; do
    [ -n "$l" ] && info "    $l"
  done < <(grep -v '^ *$' "$2" | head -5)
  if grep -q 'Terms of Service' "$2" 2>/dev/null; then
    info "  That is Anaconda's Terms of Service gate on their own channels. This script asks"
    info "  for conda-forge instead, so seeing it here means your conda is pinned to the"
    info "  defaults. Accept them once if you want conda environments:"
    info "      conda tos accept --override-channels --channel https://repo.anaconda.com/pkgs/main"
    info "      conda tos accept --override-channels --channel https://repo.anaconda.com/pkgs/r"
    info "  You do not have to. A virtualenv is being made instead and the engine finds it."
  fi
  info "  continuing with a virtualenv"
}

env_has() {                                    # env_has <name> <vdir> <module>
  [ "$DRY" = 1 ] && return 1
  if [ "$ENV_MODE" = conda ]; then
    "$CONDA" run -n "$1" python -c "import $3" >/dev/null 2>&1
  else
    [ -x "$2/bin/python" ] && "$2/bin/python" -c "import $3" >/dev/null 2>&1
  fi
}

env_pip() {                                    # env_pip <name> <vdir> <import check> <pip args...>
  local name="$1" vdir="$2" check="$3"; shift 3
  if env_has "$name" "$vdir" "$check"; then
    info "already installed: $check"
    return 0
  fi
  if [ "$ENV_MODE" = conda ]; then
    run "'$CONDA' run -n '$name' pip install -q $*"
  else
    run "'$vdir/bin/pip' install -q $*"
  fi
}

# CPU torch, installed ON ITS OWN.
#
# --index-url REPLACES PyPI rather than adding to it, so a single
#   pip install torch --index-url <pytorch cpu> numpy pandas h5py ...
# sends pip to the PyTorch index for pandas too and dies with
#   "Could not find a version that satisfies the requirement pandas".
# That is exactly what happened, so torch gets its own call and everything else
# comes from PyPI normally.
ensure_torch() {                               # ensure_torch <name> <vdir>
  env_pip "$1" "$2" torch "torch --index-url $TORCH_CPU"
}

# Echo a python3.9-3.11, or nothing. Several pinned wheels (pandas 1.5.x, TensorFlow 2.15)
# stop at 3.11, and building them from source on a newer interpreter fails.
#
# The apt answer this used to give -- "sudo apt install python3.11-venv" -- is wrong on a
# current Ubuntu: 24.04 ships 3.12 and has no python3.11 package at all, 25.04 ships 3.13,
# so the advice sent people to a package that does not exist. uv installs a standalone
# CPython 3.11 in about two seconds and 30 MB, needs no root, and touches nothing system
# wide, so it is asked before anything is given up on. uv is already a dependency of the
# two IEDB bundles, so this is not a new one.
older_python() {
  local c p
  if "$PY" -c 'import sys; sys.exit(0 if sys.version_info[:2] <= (3,11) else 1)' 2>/dev/null; then
    echo "$PY"; return 0
  fi
  for c in python3.11 python3.10 python3.9; do
    command -v "$c" >/dev/null 2>&1 && { echo "$c"; return 0; }
  done
  command -v uv >/dev/null 2>&1 || return 1
  for c in 3.11 3.10; do
    p="$(uv python find "$c" 2>/dev/null)"                 # one uv has already installed
    [ -n "$p" ] && [ -x "$p" ] && { echo "$p"; return 0; }
  done
  info "fetching a CPython 3.11 with uv (no root, nothing installed system wide)" >&2
  uv python install 3.11 >&2 || return 1
  p="$(uv python find 3.11 2>/dev/null)"
  [ -n "$p" ] && [ -x "$p" ] && { echo "$p"; return 0; }
  return 1
}

need() {                                       # need <cmd> <apt package>
  command -v "$1" >/dev/null 2>&1 && return 0
  info "missing: $1   (sudo apt install -y $2)"
  return 1
}

clone() {                                      # clone <url> <target>
  if [ -e "$2/.git" ]; then info "already cloned: $2/"; return 0; fi
  run "git clone --depth 1 '$1' '$2'"
}

# curl's OWN default connect timeout is 300 seconds, and --retry repeats it, so a host
# that silently drops packets costs a quarter of an hour per file and the step looks hung.
# That is exactly what mixmhc2pred.unil.ch did on one install. 25 seconds is generous for a
# handshake; --max-time is for the whole transfer and has to allow for a slow line and a
# 150 MB file, so it is an hour by default and can be raised with FETCH_MAX_TIME.
FETCH_CONNECT="${FETCH_CONNECT:-25}"
FETCH_MAX_TIME="${FETCH_MAX_TIME:-3600}"
IMMUSCOPE_DATA="https://zenodo.org/api/records/14810445/files/ImmuScope-data.tar.gz/content"

fetch() {                                      # fetch <url> <output file>
  [ "$DRY" = 1 ] || info "downloading $(basename "$1")"
  # --progress-bar, not curl's default table: one tidy line per file, and some of these are
  # 150 MB, so silence would look like a hang.
  if run "curl -fSL --progress-bar --retry 2 --retry-connrefused --connect-timeout $FETCH_CONNECT --max-time $FETCH_MAX_TIME -o '$2' '$1'"; then
    return 0
  fi
  info "could not download $1"
  # Set by a caller that has somewhere else to try: saying "fetch it by hand" after the
  # first of three sources, and again after the second, is three times the noise and twice
  # wrong. The caller says it once, at the end, if every source has failed.
  [ "${FETCH_NO_HINT:-0}" = 1 ] && return 1
  info "  If this host is unreachable from your network, fetch the file on any machine that"
  info "  can see it and install it from disk:"
  info "      bash install_tools.sh --archive /path/to/$(basename "$1")"
  return 1
}

wanted() {                                     # wanted <name>
  if [ -n "$ONLY" ]; then
    case ",$ONLY," in *",$1,"*) return 0 ;; *) return 1 ;; esac
  fi
  case "$1" in
    iedb1)       [ "$WANT_IEDB" = 1 ] || [ -n "$AR_IEDB1" ] ;;   # large: only with --iedb,
    iedb2)       [ "$WANT_IEDB" = 1 ] || [ -n "$AR_IEDB2" ] ;;   # or when you hand us the file
    # Nothing to do for these unless you supply the archive, so they are not failures.
    netmhcpan)   [ -n "$AR_NETMHCPAN"   ] || [ -n "$AR_NETMHCPAN_DATA"   ] ;;
    netmhciipan) [ -n "$AR_NETMHCIIPAN" ] || [ -n "$AR_NETMHCIIPAN_DATA" ] ;;
    *) return 0 ;;
  esac
}

step() {                                       # step <name> <label> <function>
  if ! wanted "$1"; then SKIPPED+=("$1"); return 0; fi
  say "$2"
  if "$3"; then DONE+=("$1"); else FAILED+=("$1"); info "FAILED: $1"; fi
}

# ---------------------------------------------------------------- archives you downloaded
#
# Two different things send you to the browser. NetMHCpan and NetMHCIIpan are behind DTU's
# licence form, so no script may ever fetch them. And any of the open downloads can be
# unreachable from a particular network - mixmhc2pred.unil.ch simply never answered on one
# install, and curl sat there for a quarter of an hour per file.
#
# Either way you end up with a file on disk, and --archive takes it from there: where it
# goes, unpacking it, the execute bits, the data folder, the environment. The file is
# recognised by its name, or you can say what it is with --archive KIND=FILE.

AR_NETMHCPAN=""; AR_NETMHCPAN_DATA=""
AR_NETMHCIIPAN=""; AR_NETMHCIIPAN_DATA=""
AR_IEDB1=""; AR_IEDB2=""; AR_BEPIPRED=""
AR_PWMDEF=()
AR_BAD=0
AR_DTU_DATA=""                                 # a bare data.tar.gz: whose, is decided below
AR_KINDS="netmhcpan netmhcpan-data netmhciipan netmhciipan-data dtu-data pwmdef iedb1 iedb2 bepipred"

# What a file is, from its name. Note that "netMHCpan-4.2dstatic" does NOT contain "-data":
# the data archives are matched on that separator for exactly this reason.
ar_kind() {                                    # ar_kind <file name>  -> kind, or nothing
  local b
  b="$(printf '%s' "$1" | tr 'A-Z' 'a-z')"
  case "$b" in
    *zone.identifier*)                            echo "" ;;
    netmhcpan*-data*|netmhcpan*_data*)            echo netmhcpan-data ;;
    netmhciipan*-data*|netmhciipan*_data*)        echo netmhciipan-data ;;
    netmhcpan*.tar.gz|netmhcpan*.tgz)             echo netmhcpan ;;
    netmhciipan*.tar.gz|netmhciipan*.tgz)         echo netmhciipan ;;
    data.tar.gz|data.tgz|data-*.tar.gz)           echo dtu-data ;;
    *pwmdef*.zip)                                 echo pwmdef ;;
    *ng_tc1*|*ng-tc1*)                            echo iedb1 ;;
    *ng_tc2*|*ng-tc2*)                            echo iedb2 ;;
    *bepipred*)                                   echo bepipred ;;
    *)                                            echo "" ;;
  esac
}

# A downloaded archive is data somebody else wrote. tar drops a leading "/" but will happily
# write through "../", so a member that climbs out of the folder we unpack into is refused
# rather than trusted.
ar_safe() {                                    # ar_safe <file>
  local f="$1" names
  case "$f" in
    *.zip) need unzip unzip || return 1
           names="$(unzip -Z1 "$f" 2>/dev/null)" ;;
    *)     names="$(tar -tzf "$f" 2>/dev/null)" ;;
  esac
  if [ -z "$names" ]; then
    info "cannot read $f as an archive: an incomplete download, or not the file you meant"
    return 1
  fi
  if printf '%s\n' "$names" | grep -qE '^/|(^|/)\.\.(/|$)'; then
    info "refusing $f: it holds paths that climb out of the folder it would unpack into"
    return 1
  fi
  return 0
}

ar_add() {                                     # ar_add <kind> <file>
  case "$1" in
    netmhcpan)        AR_NETMHCPAN="$2" ;;
    netmhcpan-data)   AR_NETMHCPAN_DATA="$2" ;;
    netmhciipan)      AR_NETMHCIIPAN="$2" ;;
    netmhciipan-data) AR_NETMHCIIPAN_DATA="$2" ;;
    dtu-data)         AR_DTU_DATA="$2"; return 0 ;;   # named below, once we know whose it is
    pwmdef)           AR_PWMDEF+=("$2") ;;
    iedb1)            AR_IEDB1="$2" ;;
    iedb2)            AR_IEDB2="$2" ;;
    bepipred)         AR_BEPIPRED="$2" ;;
    *) return 1 ;;
  esac
  info "$(basename "$2")  ->  $1"
  return 0
}

# Sort every --archive and --from file into the variables the steps read.
ar_collect() {
  local a k f p found=0
  if [ -n "$FROM" ]; then
    FROM="${FROM/#\~/$HOME}"
    if [ ! -d "$FROM" ]; then
      info "--from: not a directory: $FROM"; AR_BAD=1; return 1
    fi
    while IFS= read -r f; do
      k="$(ar_kind "$(basename "$f")")"
      [ -n "$k" ] && { ARCHIVES+=("$k=$f"); found=$((found + 1)); }
    done < <(find "$FROM" -maxdepth 1 -type f \
               \( -name '*.tar.gz' -o -name '*.tgz' -o -name '*.zip' \) 2>/dev/null | sort)
    info "$FROM: $found file(s) this script recognises"
  fi
  [ ${#ARCHIVES[@]} -gt 0 ] || return 0
  say "Archives you downloaded yourself"
  for a in "${ARCHIVES[@]}"; do
    k=""; f="$a"
    # KIND=FILE, but only when the part before the "=" really is a kind: a path may
    # contain one, and a Windows path brought over by hand certainly may.
    case "$a" in
      *=*) p="${a%%=*}"
           case " $AR_KINDS " in *" $p "*) k="$p"; f="${a#*=}" ;; esac ;;
    esac
    f="${f/#\~/$HOME}"
    if [ ! -f "$f" ]; then
      info "no such file: $f"; AR_BAD=1; continue
    fi
    [ -r "$f" ] || { info "cannot read: $f"; AR_BAD=1; continue; }
    f="$(cd "$(dirname "$f")" && pwd)/$(basename "$f")"      # absolute: steps change directory
    [ -n "$k" ] || k="$(ar_kind "$(basename "$f")")"
    if [ -z "$k" ]; then
      info "do not recognise $(basename "$f")."
      info "  Say what it is: --archive KIND=$f"
      info "  KIND is one of: $AR_KINDS"
      AR_BAD=1; continue
    fi
    ar_safe "$f" || { AR_BAD=1; continue; }
    ar_add "$k" "$f" || { info "unknown kind: $k"; AR_BAD=1; }
  done
  # A plain "data.tar.gz" is what DTU call BOTH data downloads, so it is only unambiguous
  # when one of the two programs is in play.
  if [ -n "$AR_DTU_DATA" ]; then
    local have1="" have2=""
    [ -n "$AR_NETMHCPAN" ] && have1=1
    [ -n "$AR_NETMHCIIPAN" ] && have2=1
    if [ "$DRY" != 1 ]; then
      [ -n "$(dtu_home netMHCpan)" ] && have1=1
      [ -n "$(dtu_home netMHCIIpan)" ] && have2=1
    fi
    if [ -n "$have1" ] && [ -n "$have2" ]; then
      info "both NetMHCpan and NetMHCIIpan are here, and DTU call both data downloads"
      info "  'data.tar.gz', so this one is ambiguous. Say which it is:"
      info "      --archive netmhcpan-data=$AR_DTU_DATA"
      AR_BAD=1
    elif [ -n "$have2" ]; then
      AR_NETMHCIIPAN_DATA="${AR_NETMHCIIPAN_DATA:-$AR_DTU_DATA}"
      info "data.tar.gz  ->  netmhciipan-data"
    else
      AR_NETMHCPAN_DATA="${AR_NETMHCPAN_DATA:-$AR_DTU_DATA}"
      info "data.tar.gz  ->  netmhcpan-data"
    fi
  fi
  return 0
}

# ---------------------------------------------------------------- the DTU programs

# The engine finds a DTU install by its files, not its folder name: any directory holding a
# `netMHCpan` script beside a Linux_x86_64/ folder, at any depth under the models folder. So
# the extra netMHCpan-4.2/ level the tarball creates is harmless.
# DTU ship two shapes. The classic one is a tcsh script beside Linux_x86_64/bin/ with the
# data as a second download; the "dstatic" one is a single static executable with data/
# already inside the same tarball and no platform folder at all. Both count.
dtu_home() {                                   # dtu_home <program>  -> path, or nothing
  local f h
  while IFS= read -r f; do
    h="$(dirname "$f")"
    if [ -d "$h/Linux_x86_64" ] || [ -f "$h/data/version" ]; then
      printf '%s' "$h"; return 0
    fi
  done < <(find "$DIR" -maxdepth 5 -type f -name "$1" 2>/dev/null | sort)
  return 0
}


# install_dtu <program> <software archive> <data archive>
install_dtu() {
  local prog="$1" ar="$2" dat="$3" d="$DIR/netmhc" home="" stage src v ver low
  ver=4.2; [ "$prog" = netMHCIIpan ] && ver=4.3
  low="$(printf '%s' "$prog" | tr 'A-Z' 'a-z')"
  if [ -z "$ar" ] && [ -z "$dat" ]; then
    info "$prog is licence-gated: only DTU can hand you the tarball."
    info "  1. https://services.healthtech.dtu.dk/services/$prog-$ver/   (choose Linux)"
    info "  2. Hand over whatever they gave you - this script works out which is which:"
    info "       bash install_tools.sh --archive ~/Downloads/$prog-$ver*.Linux.tar.gz"
    info "     Most downloads are two files, the program and a separate data archive; add"
    info "     the second the same way, and name it so it cannot be mistaken for the first:"
    info "       bash install_tools.sh --archive ~/Downloads/$prog-$ver*.Linux.tar.gz \\"
    info "                             --archive $low-data=~/Downloads/data.tar.gz"
    info "     The \"dstatic\" build is a single file with the data already inside it; pass"
    info "     that one on its own and there is nothing else to fetch."
    return 1
  fi
  run "mkdir -p '$d'" || return 1
  [ "$DRY" = 1 ] || home="$(dtu_home "$prog")"

  if [ -n "$ar" ]; then
    if [ -n "$home" ]; then
      info "already installed: $home  (delete it to reinstall)"
    else
      run "tar -xzf '$ar' -C '$d'" || return 1
      [ "$DRY" = 1 ] || home="$(dtu_home "$prog")"
      if [ "$DRY" != 1 ] && [ -z "$home" ]; then
        info "unpacked $ar into $d, but it holds no $prog beside either a Linux_x86_64/ folder"
        info "  or a data/version file."
        info "  What came out: $(ls "$d" 2>/dev/null | tr '\n' ' ')"
        info "  A Darwin_x86_64/ folder means this is the macOS build; ask DTU for the Linux one."
        return 1
      fi
      info "installed into $home"
    fi
  fi
  if [ "$DRY" = 1 ]; then
    info "\$ tar -xzf <data archive> -C <install>/Linux_x86_64   (as data/)"
    return 0
  fi
  if [ -z "$home" ]; then
    info "no $prog install to put this data in. Install the program archive first:"
    info "    bash install_tools.sh --archive <the $prog .tar.gz>"
    return 1
  fi

  # A copy taken off a Windows drive loses the execute bit on everything, the script
  # included. The engine sets it back before every run, but doing it now means the Settings
  # card is green the first time you look at it.
  chmod -R u+rwX "$home" 2>/dev/null
  chmod +x "$home/$prog" 2>/dev/null
  chmod +x "$home/Linux_x86_64/bin/"* 2>/dev/null
  find "$home" -name '*Zone.Identifier*' -delete 2>/dev/null
  # the dstatic build is one executable that carries its own data: no bin/ to link into and
  # no second download to wait for, so say it is done and stop here
  if [ ! -d "$home/Linux_x86_64" ] && [ -f "$home/data/version" ]; then
    info "  the single-executable build: its data came with it ($(ls "$home/data" 2>/dev/null | wc -l | tr -d ' ') files in data/),"
    info "  so there is no second archive to fetch."
    [ -x "$home/$prog" ] || info "WARNING: $home/$prog is not executable"
    [ -z "$dat" ] || info "  the data archive you also passed is not needed and was ignored"
    return 0
  fi
  # 4.2 ships the program under its version name while the script asks for the bare one.
  if [ ! -e "$home/Linux_x86_64/bin/$prog" ]; then
    v="$(ls "$home/Linux_x86_64/bin/" 2>/dev/null | grep -E "^$prog-[0-9.]+[a-z]*\$" | head -1)"
    if [ -n "$v" ]; then
      ( cd "$home/Linux_x86_64/bin" && ln -sf "$v" "$prog" ) && info "linked $v -> $prog"
    fi
  fi

  if [ -n "$dat" ]; then
    if [ -f "$home/Linux_x86_64/data/version" ]; then
      info "the data folder is already in place"
    else
      # The archive has been unpacked three different ways by three different people: as
      # data/, as Linux_x86_64/data/, and as loose files. Staging it first settles that
      # without guessing - whatever directory holds `version` becomes Linux_x86_64/data.
      stage="$d/.data-stage.$$"
      rm -rf "$stage"; mkdir -p "$stage" || return 1
      if ! tar -xzf "$dat" -C "$stage"; then
        info "could not unpack $dat"; rm -rf "$stage"; return 1
      fi
      src="$(find "$stage" -maxdepth 3 -type f -name version -print -quit 2>/dev/null)"
      if [ -z "$src" ]; then
        info "$(basename "$dat") holds no version file, so it is not the data archive."
        info "  What is in it: $(ls "$stage" | head -5 | tr '\n' ' ')"
        rm -rf "$stage"; return 1
      fi
      src="$(dirname "$src")"
      mkdir -p "$home/Linux_x86_64" || return 1
      rm -rf "$home/Linux_x86_64/data"
      if mv "$src" "$home/Linux_x86_64/data"; then
        info "data -> $home/Linux_x86_64/data ($(ls "$home/Linux_x86_64/data" | wc -l) files)"
      else
        info "could not move the data into place"; rm -rf "$stage"; return 1
      fi
      rm -rf "$stage"
    fi
  fi

  [ -x "$home/Linux_x86_64/bin/$prog" ] \
    || info "WARNING: $home/Linux_x86_64/bin/$prog is still not there or not executable"
  if [ ! -f "$home/Linux_x86_64/data/version" ]; then
    info "the data archive has not been installed yet. It is the SECOND file on the DTU page:"
    info "    bash install_tools.sh --archive $low-data=/path/to/data.tar.gz"
  fi
  return 0
}

do_netmhcpan()   { install_dtu netMHCpan   "$AR_NETMHCPAN"   "$AR_NETMHCPAN_DATA"; }
do_netmhciipan() { install_dtu netMHCIIpan "$AR_NETMHCIIPAN" "$AR_NETMHCIIPAN_DATA"; }

# Said by the two steps that pin wheels stopping at 3.11, when no such interpreter can be
# found and conda is not there to make one either.
old_python_advice() {                          # old_python_advice <step name> <what pins it>
  info "$2 has no wheel for $("$PY" -V 2>&1 | cut -d' ' -f2), and no python3.9-3.11 was"
  info "found. Install uv and run this step again: it then fetches a standalone CPython"
  info "3.11 itself (~30 MB, no root, nothing outside ~/.local/share/uv)."
  info "    curl -LsSf https://astral.sh/uv/install.sh | sh"
  info "    bash install_tools.sh --only $1"
  info "conda works too (INSTALL.md 3)."
}

# ---------------------------------------------------------------- the tools

do_mixmhcpred() {
  # needs only numpy and pandas, which the engine's own environment already has
  clone https://github.com/GfellerLab/MixMHCpred.git "$DIR/gfeller/MixMHCpred" || return 1
  return 0
}

do_prime() {
  need g++ g++ || info "PRIME needs g++ to rebuild lib/PRIME.x on first use"
  clone https://github.com/GfellerLab/PRIME.git "$DIR/gfeller/PRIME" || return 1
  info "PRIME calls MixMHCpred, so keep that one installed too"
  return 0
}

# ---------------------------------------------------------------- MixMHC2pred's definitions
#
# The program is on GitHub; its per-allele PWM definitions are not, and that download is the
# one that has actually failed in the field (mixmhc2pred.unil.ch never answered, for a
# quarter of an hour per file). So it is tried in order, and what it tried is recorded.
#
# THE THING TO KNOW BEFORE ADDING A SOURCE HERE. These files are version-matched to the
# model. MixMHC2pred tracked them in git until v2.0.2 removed them, so
#
#     git checkout v2.0.RC -- PWMdef
#
# hands you 6,889 of them in one command, for every species, with no download at all. They
# are the 2.0 PWMs. The engine installs the retrained 2.1 model, the file names are
# identical (`PWMdef/DRB1_01_01.txt`), the format is identical, and MixMHC2pred accepts them
# without a word. Every %Rank would then be computed from one version's PWMs under another
# version's model, and nothing downstream could see it. That is a wrong answer dressed as a
# right one, so it is deliberately not a fallback. The same goes for mixing two sources in
# one PWMdef/ folder: whichever source fills it, fills all of it.
#
# mixmhc2pred.gfellerlab.org is the host the project's own README and NEWS.md name. Today it
# redirects to mixmhc2pred.unil.ch, so the two are one machine and trying both buys little --
# but it is the documented name, so it is the one that will follow the server if it moves,
# and the installer should not be the only thing still pointing at the old address.
# Both are overridable, so a lab with its own copy of the definitions can point the
# installer at it without editing anything: PWM_BASE is a space-separated list of base URLs,
# each expected to serve /data/PWMdef/PWMdef_<species>.zip, and they are tried in order.
PWM_BASE="${PWM_BASE:-https://mixmhc2pred.gfellerlab.org https://mixmhc2pred.unil.ch}"
PWM_API="${PWM_API:-https://api.github.com/repos/GfellerLab/MixMHC2pred/releases/latest}"

pwm_count() {                                  # pwm_count <PWMdef dir>
  ls "$1"/*.txt 2>/dev/null | wc -l | tr -d ' \t' 
}

pwm_stamp() {                                  # pwm_stamp <PWMdef dir> <where it came from>
  [ "$DRY" = 1 ] && return 0
  printf '%s\n%s\n' "$2" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" > "$1/.source" 2>/dev/null
  return 0
}

# All of one source, or none of it. Human is what the engine needs; the other species are a
# bonus, so a missing Mouse zip is a note rather than a reason to go to the next host and
# end up with two versions side by side.
pwm_fetch_from() {                             # pwm_fetch_from <clone> <base url>
  local m="$1" host="$2" sp FETCH_NO_HINT=1    # there are more sources after this one
  for sp in Human Mouse; do
    if fetch "$host/data/PWMdef/PWMdef_$sp.zip" "$m/PWMdef_$sp.zip"; then
      run "unzip -ojq '$m/PWMdef_$sp.zip' -d '$m/PWMdef'" || return 1
      run "rm -f '$m/PWMdef_$sp.zip'"
    elif [ "$sp" = Human ]; then
      return 1                                 # the one that matters: try the next source
    else
      info "the Mouse definitions did not come; human alleles are unaffected"
    fi
  done
  [ "$DRY" = 1 ] || [ "$(pwm_count "$m/PWMdef")" -gt 0 ] || return 1
  pwm_stamp "$m/PWMdef" "$host"
  return 0
}

# The project's own GitHub releases: the only copy of these files that is not on the Gfeller
# server, and so the only thing here that is really a mirror. Its README says the release zip
# carries the human definitions; the other species are on the website only.
#
# The asset is not named. Release asset names have changed between versions and a guessed
# name 404s, so the API is asked what the latest release actually carries. Unverified from
# the machine this was written on (no API access there), which is why every step of it is
# checked and a failure just falls through to the --archive message.
pwm_from_release() {                           # pwm_from_release <clone>
  local m="$1" urls u z n before
  if [ "$DRY" = 1 ]; then
    info "\$ curl $PWM_API   (mirror of last resort)"
    return 1
  fi
  info "trying the project's GitHub releases instead"
  urls="$(curl -fsSL --connect-timeout "$FETCH_CONNECT" --max-time 120 \
            -H 'Accept: application/vnd.github+json' "$PWM_API" 2>/dev/null \
          | grep -o '"browser_download_url"[^,}]*' \
          | grep -o 'https\{0,1\}://[^"]*\.zip')"
  if [ -z "$urls" ]; then
    info "  the latest release lists no zip to download"
    return 1
  fi
  z="$m/.release.zip"
  local FETCH_NO_HINT=1
  for u in $urls; do
    info "  $(basename "$u")"
    fetch "$u" "$z" || continue
    if ! ar_safe "$z"; then rm -f "$z"; continue; fi
    before="$(pwm_count "$m/PWMdef")"
    # -j junks the paths, so the definitions land directly in PWMdef/ wherever the zip
    # keeps them; anything that is not a definition is simply not matched.
    unzip -ojq "$z" '*PWMdef*/*.txt' -d "$m/PWMdef" 2>/dev/null \
      || unzip -ojq "$z" '*/PWMdef/*' -d "$m/PWMdef" 2>/dev/null || true
    rm -f "$z"
    n="$(pwm_count "$m/PWMdef")"
    if [ "$n" -gt "$before" ]; then
      pwm_stamp "$m/PWMdef" "GitHub release: $(basename "$u")"
      return 0
    fi
    info "  no allele definitions in it"
  done
  return 1
}

do_mixmhc2pred() {
  local m="$DIR/gfeller/MixMHC2pred" sp host src=""
  clone https://github.com/GfellerLab/MixMHC2pred.git "$m" || return 1
  # The engine needs the definition .txt files DIRECTLY in PWMdef/. The zip holds them in a
  # PWMdef_Human/ folder, so unzip must junk paths (-j); an install made before that fix has
  # them one level too deep and is flattened here instead of being re-downloaded.
  if [ "$DRY" != 1 ] && [ -d "$m/PWMdef" ] && ! ls "$m"/PWMdef/*.txt >/dev/null 2>&1; then
    if find "$m/PWMdef" -mindepth 2 -name '*.txt' -print -quit 2>/dev/null | grep -q .; then
      info "flattening PWMdef (the files were one folder too deep)"
      find "$m/PWMdef" -mindepth 2 -type f -exec mv -f {} "$m/PWMdef/" \; 2>/dev/null
      find "$m/PWMdef" -mindepth 1 -type d -empty -delete 2>/dev/null
    fi
  fi
  # Already filled: left exactly as it is. Topping it up from a second source is the version
  # mix described above, and an install from before this script recorded its source is no
  # reason to go and fetch another one.
  if [ "$DRY" != 1 ] && ls "$m"/PWMdef/*.txt >/dev/null 2>&1; then
    [ -s "$m/PWMdef/.source" ] && src=", from $(head -1 "$m/PWMdef/.source")"
    info "PWMdef already present ($(pwm_count "$m/PWMdef") allele files$src)"
    return 0
  fi
  need unzip unzip || return 1
  # the repository ships the program but not the allele definitions
  run "mkdir -p '$m/PWMdef'" || return 1

  # 1. the zips you downloaded yourself, if you passed any
  if [ ${#AR_PWMDEF[@]} -gt 0 ]; then
    for sp in "${AR_PWMDEF[@]}"; do
      info "unpacking $(basename "$sp")"
      run "unzip -ojq '$sp' -d '$m/PWMdef'" || return 1
    done
    if [ "$DRY" = 1 ] || [ "$(pwm_count "$m/PWMdef")" -gt 0 ]; then
      [ "$DRY" = 1 ] || info "PWMdef: $(pwm_count "$m/PWMdef") allele files, nothing downloaded"
      pwm_stamp "$m/PWMdef" "$(basename "${AR_PWMDEF[0]}") (--archive)"
      return 0
    fi
    info "those zips left no .txt file in PWMdef/; trying the download"
  fi

  # 2. the Gfeller server, under both of its names
  for host in $PWM_BASE; do
    pwm_fetch_from "$m" "$host" && {
      info "PWMdef: $(pwm_count "$m/PWMdef") allele files from $host"
      return 0
    }
    info "no definitions from $host"
  done

  # 3. the one real mirror
  pwm_from_release "$m" && {
    info "PWMdef: $(pwm_count "$m/PWMdef") allele files from the GitHub release"
    info "  (human alleles; the other species are on the Gfeller server only)"
    return 0
  }

  info "none of the sources answered. The files are small and only PWMdef_Human.zip is"
  info "needed to score human alleles. Fetch it on any machine that can reach"
  info "  https://mixmhc2pred.gfellerlab.org/PWMdef"
  info "and install it from disk:"
  info "    bash install_tools.sh --archive /path/to/PWMdef_Human.zip"
  return 1
}

do_bigmhc() {
  clone https://github.com/KarchinLab/bigmhc.git "$DIR/bigmhc" || return 1
  ensure_env bigmhc "$DIR/bigmhc/.venv" 3.11 pandas numpy pandas psutil || return 1
  ensure_torch bigmhc "$DIR/bigmhc/.venv" || return 1
  return 0
}

do_mhcflurry() {
  # MHCflurry has no repository to clone: the conda env (or MHCFLURRY_PYTHON) is all there is
  # --extra-index-url ADDS to PyPI (unlike --index-url), so mhcflurry and its torch
  # dependency can be resolved in one call
  ensure_env mhcflurry "$DIR/mhcflurry-env" 3.11 mhcflurry "mhcflurry --extra-index-url $TORCH_CPU" || return 1
  local py="$REPLY_PY" dl
  if [ "$DRY" = 1 ]; then
    info '$ mhcflurry-downloads fetch models_class1_presentation'
    return 0
  fi
  dl="$(dirname "$py")/mhcflurry-downloads"
  if "$dl" path models_class1_presentation >/dev/null 2>&1; then
    info "models_class1_presentation already downloaded"
  else
    run "'$dl' fetch models_class1_presentation" || return 1   # 160 MB
  fi
  [ "$ENV_MODE" = conda ] || info "no clone to find: export MHCFLURRY_PYTHON=$py"
  return 0
}

do_immuscope() {
  local h="$DIR/ImmuScope" f
  clone https://github.com/shenlongchen/ImmuScope.git "$h" || return 1
  if [ -d "$h/weights/IM" ]; then
    info "weights already present"
  else
    fetch https://zenodo.org/api/records/14810445/files/ImmuScope-weights.tar.gz/content "$h/w.tgz" || return 1
    run "tar -xzf '$h/w.tgz' -C '$h'" || return 1      # 149.8 MB -> weights/IM, EL, CD4
    run "rm -f '$h/w.tgz'"
  fi
  if [ -f "$h/data/raw/pseudosequence.2023.dat" ]; then
    info "pseudosequence table already present"
  else
    # One small file out of a 3 GB archive: streamed into tar, so the archive is never kept.
    #
    # This was the last download in the script still calling curl directly, which meant it
    # was also the last one with no connect timeout -- the same five-minute-per-try silence
    # that made the PWMdef step look hung, except on the longest transfer of the lot.
    #
    # --retry is OFF on purpose here. A retry restarts the transfer from byte zero, and tar
    # has already eaten the first half of the stream, so the second attempt feeds it a
    # second archive header and it dies with a confusing error instead of the clean network
    # one. The whole pipeline is retried instead, tar and all.
    run "mkdir -p '$h/data/raw'" || return 1
    if [ "$DRY" = 1 ]; then
      info "\$ curl .../ImmuScope-data.tar.gz | tar -xz --wildcards '*pseudosequence.2023.dat'"
    else
      local try ok=0
      for try in 1 2 3; do
        [ "$try" = 1 ] || info "retrying the stream (attempt $try of 3)"
        if curl -fSL --progress-bar --no-retry-all-errors --retry 0 \
             --connect-timeout "$FETCH_CONNECT" --max-time "$FETCH_MAX_TIME" \
             "$IMMUSCOPE_DATA" | tar -xz -C "$h" --wildcards '*pseudosequence.2023.dat'; then
          ok=1; break
        fi
      done
      if [ "$ok" != 1 ]; then
        info "could not stream the pseudosequence table out of ImmuScope-data.tar.gz."
        info "  It is one file in a 3 GB archive, so there is no small download for it."
        info "  Fetch it from any machine that can reach zenodo.org:"
        info "      $IMMUSCOPE_DATA"
        info "  then put pseudosequence.2023.dat in $h/data/raw/ by hand."
        return 1
      fi
    fi
    if [ "$DRY" != 1 ] && [ ! -f "$h/data/raw/pseudosequence.2023.dat" ]; then
      f="$(find "$h" -name pseudosequence.2023.dat -print -quit 2>/dev/null)"
      [ -n "$f" ] && run "mv '$f' '$h/data/raw/'"
    fi
  fi
  ensure_env immuscope "$h/.venv" 3.11 h5py numpy pandas h5py scikit-learn ruamel.yaml tqdm click || return 1
  ensure_torch immuscope "$h/.venv" || return 1
  return 0
}

do_tlimmuno2() {
  local h="$DIR/TLimmuno2" py=""
  clone https://github.com/XSLiuLab/TLimmuno2.git "$h" || return 1
  # TensorFlow 2.15 (Keras 2) is required: Keras 3 cannot load these models. conda would
  # simply build the environment on 3.11, but conda can refuse (see conda_refused), and the
  # virtualenv it falls back to is built from $PY - so the older interpreter is resolved
  # here either way, and only its absence WITH no conda is fatal.
  py="$(older_python)"
  if [ -z "$py" ] && [ -z "$CONDA" ]; then
    old_python_advice tlimmuno2 "tensorflow-cpu 2.15.1"
    return 1
  fi
  PY="${py:-$PY}" ensure_env tlimmuno2 "$h/.venv" 3.11 tensorflow '"tensorflow-cpu==2.15.1" "numpy<2" pandas' || return 1
  return 0
}

# BepiPred-3.0: the B-cell arm's learned sequence predictor, the fifth voter beside the four
# propensity scales (which are arithmetic and ship with the engine, so the arm runs without
# this). The repository is small. What is not small is the ESM-2 650M model it embeds with,
# and that is fetched by torch on the FIRST PREDICTION, not here.
#
# Its own requirements.txt pins 2022 versions that no longer build on a current interpreter;
# the four packages below plus torch are what the CLI actually imports. plotly is NOT
# optional: the CLI imports its plotting module unconditionally, even when no figure is
# asked for, and without it the run dies at the first call.
do_bepipred() {
  local h="$DIR/BepiPred-3.0" inner
  if [ -n "$AR_BEPIPRED" ]; then
    if [ "$DRY" != 1 ] && [ -f "$h/bepipred3_CLI.py" ]; then
      info "already installed: $h"
    else
      run "mkdir -p '$h'" || return 1
      case "$AR_BEPIPRED" in
        *.zip) need unzip unzip || return 1
               run "unzip -oq '$AR_BEPIPRED' -d '$h'" || return 1 ;;
        *)     run "tar -xzf '$AR_BEPIPRED' -C '$h'" || return 1 ;;
      esac
      # GitHub's "Download ZIP" unpacks as BepiPred-3.0-main/; the CLI has to sit at the top
      if [ "$DRY" != 1 ] && [ ! -f "$h/bepipred3_CLI.py" ]; then
        inner="$(find "$h" -maxdepth 2 -name bepipred3_CLI.py -print -quit 2>/dev/null)"
        if [ -n "$inner" ]; then
          inner="$(dirname "$inner")"
          info "lifting $(basename "$inner")/ to the top"
          ( shopt -s dotglob; mv "$inner"/* "$h/" ) && rmdir "$inner" 2>/dev/null
        else
          info "that archive holds no bepipred3_CLI.py"; return 1
        fi
      fi
    fi
  else
    clone https://github.com/UberClifford/BepiPred-3.0.git "$h" || return 1
  fi
  ensure_env bepipred "$h/.venv" 3.11 esm 'fair-esm plotly pandas numpy' || return 1
  ensure_torch bepipred "$h/.venv" || return 1
  if [ "$ENV_MODE" = conda ]; then
    info "the engine looks for a conda env named 'bepipred' on its own; if it does not find"
    info "  this one, set Settings -> bepipred -> python to ${REPLY_PY:-<that env>/bin/python}"
  else
    info "the engine uses $h/.venv on its own: nothing to configure"
  fi
  info "the ESM-2 650M weights (~2.5 GB) are fetched on the first prediction, not now"
  return 0
}

# NetCTL refuses to run if its own executable path is longer than 77 characters, and
# "<models>/iedb/ng_tc1-v0.2-beta/method/nctl/nctle/netCTL.1" alone is 57 of them, so a
# normal home directory pushes it over and ./configure warns that NetCTL will not work.
# The engine finds a bundle by its files, not its folder name, so the extracted directory
# is renamed to something short. shorten_bundle also repairs an install done before this.
shorten_bundle() {                             # shorten_bundle <dir> <glob> <short name>
  local d="$1" pat="$2" short="$3" old
  [ -d "$d/$short" ] && return 0
  old="$(find "$d" -maxdepth 1 -name "$pat" -type d -print -quit 2>/dev/null)"
  [ -n "$old" ] || return 1
  run "mv '$old' '$d/$short'" || return 1
  info "renamed $(basename "$old") -> $short (NetCTL needs a path under 78 characters)"
  # a uv/virtualenv records absolute paths in pyvenv.cfg and in every script shebang, so it
  # does not survive its folder being renamed: drop it and let uv sync build it again (seconds)
  if [ "$DRY" != 1 ] && [ -d "$d/$short/.venv" ]; then
    rm -rf "$d/$short/.venv"
    info "removed the bundle's old .venv so it is rebuilt for the new path"
  fi
}

do_screen() {
  # Safety and function screens: ToxinPred3 (toxicity), AlgPred2 (allergenicity),
  # IFNepitope2 (IFN-gamma induction).
  #
  # ToxinPred2 is deliberately NOT installed. It is the previous version of ToxinPred3,
  # trained on whole proteins, and running it over epitopes misfires: it called GILGFVFTL,
  # a benign and very well characterised influenza epitope, a toxin. ToxinPred3 accepts
  # proteins as well as peptides, so one model covers both.
  #
  # The version pins are not cosmetic, they are what makes these run at all:
  #   * scikit-learn 1.2.x — the shipped models are pickled trees from before scikit-learn
  #     1.3 added missing_go_to_left to the node dtype; a newer one refuses to unpickle them.
  #     It is installed LAST because the other packages pull a newer one in.
  #   * pandas 1.5.3 — ToxinPred3 writes a temporary FASTA with to_csv(sep="\n"), which
  #     pandas 2+ rejects as a bad delimiter.
  #   * IFNepitope2 hard-pins pandas==1.4.0 and scikit-learn==1.2.1, neither of which has a
  #     wheel here, so it goes in with --no-deps; 1.5.3 and 1.2.2 run it fine.
  # Resolved whether or not conda is here: conda can refuse, and the virtualenv ensure_env
  # then falls back to is built from $PY.
  local ipy
  ipy="$(older_python)"
  if [ -z "$ipy" ] && [ -z "$CONDA" ]; then
    old_python_advice screen "pandas 1.5.3 and scikit-learn 1.2.x"
    return 1
  fi
  PY="${ipy:-$PY}" ensure_env vaxscreen "$DIR/vaxscreen-env" 3.11 pandas '"numpy<2" "pandas==1.5.3" joblib tqdm' || return 1   # tqdm: IFNepitope2 needs it and --no-deps skips it
  local py="$REPLY_PY"
  [ "$DRY" = 1 ] || [ -n "$py" ] || return 1
  env_pip vaxscreen "$DIR/vaxscreen-env" toxinpred3 toxinpred3 algpred2 || return 1
  if [ "$DRY" = 1 ]; then
    info '$ pip install --no-deps ifnepitope2'
  elif ! "$py" -c "import importlib.util,sys; sys.exit(0 if importlib.util.find_spec('ifnepitope2') else 1)" 2>/dev/null; then
    run "'$py' -m pip install -q --no-deps ifnepitope2" || info "IFNepitope2 did not install; the others still work"
  else
    info "already installed: ifnepitope2"
  fi
  # last word on scikit-learn, whatever the packages above pulled in
  run "'${py:-python3}' -m pip install -q 'scikit-learn==1.2.2'" || return 1
  info "Allergen homology (FAO/WHO rule) uses AlgPred2's own blastp and database: nothing to add."
  info "Two heavier screens are optional, both need torch:"
  info "  HemoPI2 (haemolysis) and NTxPred2 (neurotoxicity). Install both with"
  info "  '${py:-<screening python>}' -m pip install hemopi2 ntxpred2 transformers torch --index-url $TORCH_CPU"
  return 0
}

do_iedb1() {
  local d="$DIR/iedb" t=IEDB_NG_TC1-v0.2-beta.tar.gz h="$DIR/iedb/tc1"
  need tcsh tcsh; need gawk gawk
  need uv uv || { info "uv: curl -LsSf https://astral.sh/uv/install.sh | sh"; return 1; }
  if [ ! -d "$h" ]; then
    if shorten_bundle "$d" 'ng_tc1-*' tc1; then             # repair an earlier install
      run "cd '$h' && uv sync && ./configure" || return 1
      return 0
    fi
    run "mkdir -p '$d'" || return 1
    if [ -n "$AR_IEDB1" ]; then
      info "unpacking $(basename "$AR_IEDB1"): nothing to download"
      run "tar -xzf '$AR_IEDB1' -C '$d'" || return 1
    else
      fetch "https://downloads.iedb.org/nextgen-tools/tcell_mhci/LATEST/$t" "$d/$t" || return 1
      run "tar -xzf '$d/$t' -C '$d'" || return 1
      run "rm -f '$d/$t'"
    fi
    shorten_bundle "$d" 'ng_tc1-*' tc1 || return 1
  else
    info "already extracted"
  fi
  # the bundle keeps its own uv environment; the engine drives its tcell_mhci.py through it
  if [ "$DRY" = 1 ] || [ ! -x "$h/.venv/bin/python" ]; then
    run "cd '$h' && uv sync && ./configure" || return 1
  else
    info "bundle environment already built"
  fi
  if [ "$DRY" != 1 ] && [ ${#h} -gt 20 ]; then
    local probe="$h/method/nctl/nctle/netCTL.1"
    [ ${#probe} -gt 77 ] && info "WARNING: $probe is ${#probe} characters; NetCTL needs 77 or fewer. Use --dir with a shorter path."
  fi
  return 0
}

do_iedb2() {
  local d="$DIR/iedb" t=IEDB_NG_TC2-v0.2.3-beta.tar.gz h="$DIR/iedb/tc2"
  need tcsh tcsh; need gawk gawk; need perl perl; need R r-base-core
  need uv uv || { info "uv: curl -LsSf https://astral.sh/uv/install.sh | sh"; return 1; }
  if [ -d "$h" ]; then
    info "already extracted"
  elif shorten_bundle "$d" 'ng_tc2-*' tc2; then             # repair an earlier install
    :
  else
    run "mkdir -p '$d'" || return 1
    if [ -n "$AR_IEDB2" ]; then
      info "unpacking $(basename "$AR_IEDB2"): nothing to download"
      run "tar -xzf '$AR_IEDB2' -C '$d'" || return 1
    else
      fetch "https://downloads.iedb.org/nextgen-tools/tcell_mhcii/LATEST/$t" "$d/$t" || return 1
      run "tar -xzf '$d/$t' -C '$d'" || return 1
      run "rm -f '$d/$t'"
    fi
    shorten_bundle "$d" 'ng_tc2-*' tc2 || return 1
  fi
  if [ "$DRY" = 1 ] || [ ! -x "$h/.venv/bin/python" ]; then
    run "cd '$h' && uv sync" || return 1
  else
    info "bundle environment already built"
  fi
  # INSTALL.md 8.1(a): src/imscore.py builds the R path from bytes, giving "-R b/usr/bin/R",
  # and CD4episcore then returns nothing. Applied once, guarded by the grep.
  if [ "$DRY" = 1 ]; then
    info '$ sed -i ... src/imscore.py ...   (CD4episcore R-path fix)'
  elif [ ! -f "$h/src/imscore.py" ]; then
    info "src/imscore.py not found: check the bundle version, then INSTALL.md 8.1"
  elif grep -q 'rstrip().decode()' "$h/src/imscore.py"; then
    info "CD4episcore R-path fix already applied"
  else
    sed -i 's|R_path = subprocess.check_output("which R", shell=True).rstrip()$|R_path = subprocess.check_output("which R", shell=True).rstrip().decode()|' "$h/src/imscore.py" \
      && info "applied the CD4episcore R-path fix (INSTALL.md 8.1a)"
  fi
  cd4_score_fix "$h"
  nnalign_fix "$h"
  return 0
}

# CD4episcore reports a numpy error when NN-align gives it nothing.
#
#   src/predictions.py:  df_imm_mapped = pd.merge(df_imm, pep_df, on='peptide', how='right')
#                        df_imm_mapped['Imm_score'] = round((1 - df_imm_mapped['Score']) * 100, 4)
#
# The join is a RIGHT join against every peptide asked for, so when NN-align returns no
# rows at all the Score column comes out of the merge empty and of dtype object. Python's
# round() then calls Series.round(), numpy looks for a .rint() method on the objects in it,
# and the whole run dies with
#
#   loop of ufunc does not support argument 0 of type float which has no callable rint method
#
# which names neither CD4episcore nor NN-align nor the real problem. Coercing the column
# first does not make the prediction work - nothing can, if NN-align returned nothing - but
# it turns a numpy traceback into an empty result, which this engine already reports as
# "CD4episcore returned nothing", with NN-align's own output beside it.
cd4_score_fix() {                              # cd4_score_fix <bundle home>
  local f="$1/src/predictions.py"
  if [ "$DRY" = 1 ]; then
    info '$ sed -i ... src/predictions.py ...   (CD4episcore empty-result fix)'
    return 0
  fi
  [ -f "$f" ] || { info "src/predictions.py not found; skipping the CD4episcore score fix"; return 0; }
  if grep -q "to_numeric(df_imm_mapped\['Score'\]" "$f"; then
    info "CD4episcore empty-result fix already applied"
    return 0
  fi
  if ! grep -q "df_imm_mapped\['Imm_score'\] = round" "$f"; then
    info "CD4episcore: the line this fix patches is not in this bundle version; left alone"
    return 0
  fi
  python3 - "$f" <<'PY' && info "applied the CD4episcore empty-result fix"
import io, re, sys
p = sys.argv[1]
s = io.open(p, encoding="utf-8").read()
pat = re.compile(r"^(\s*)df_imm_mapped\['Imm_score'\] = round", re.M)
m = pat.search(s)
if not m:
    sys.exit(1)
i = m.group(1)
s = s[:m.start()] + (
    f"{i}# empty NN-align result -> object dtype -> numpy rint error; coerce so the\n"
    f"{i}# engine can report 'CD4episcore returned nothing' instead\n"
    f"{i}df_imm_mapped['Score'] = pd.to_numeric(df_imm_mapped['Score'], errors='coerce')\n"
) + s[m.start():]
io.open(p, "w", encoding="utf-8").write(s)
PY
}

# INSTALL.md 8.1(b). NN-align ships statically linked binaries built for kernel 2.6, and on a
# recent Intel CPU they die instantly. CD4episcore then reports
#   "loop of ufunc does not support argument 0 of type float which has no callable rint method"
# which says nothing about the real cause. Run them under qemu instead.
#
# Applied only when a binary really does fail here, so a machine where they work is left alone,
# and it is idempotent: a wrapped binary keeps its original beside it as <name>.real.
nnalign_fix() {
  local dir="$1/src/nnalign/bin/Linux_x86_64" f rc n
  if [ "$DRY" = 1 ]; then
    info '$ wrap the NN-align binaries with qemu-x86_64 if they crash on this CPU'
    return 0
  fi
  [ -d "$dir" ] || { info "NN-align binaries not found; skipping the 8.1(b) check"; return 0; }
  if ls "$dir"/*.real >/dev/null 2>&1; then
    info "NN-align already running under qemu (8.1b applied)"
    return 0
  fi
  # Every binary, not the first one found. The first is often a helper that prints usage
  # and exits 0 on any CPU, and taking that as proof was wrong: a machine whose NN-align
  # crashed on real input was told "no qemu wrapper needed", and CD4episcore then failed
  # every batch with a numpy error from deep inside IEDB's code.
  local crashed="" tested=0
  for f in "$dir"/*; do
    [ -f "$f" ] || continue
    case "$f" in *.real) continue ;; esac
    file "$f" 2>/dev/null | grep -q ELF || continue
    tested=$((tested + 1))
    # Run it through an inner shell: when a command dies from a signal the SHELL prints
    # "Segmentation fault", and only the inner one's stderr can be redirected away.
    bash -c '"$0" </dev/null >/dev/null 2>&1' "$f" 2>/dev/null
    rc=$?
    # 139 = killed by SIGSEGV, 132 = SIGILL.
    [ "$rc" = 139 ] || [ "$rc" = 132 ] && crashed="$crashed $(basename "$f")"
  done
  [ "$tested" -gt 0 ] || { info "no NN-align binary to test"; return 0; }
  if [ "$FORCE_QEMU" = 1 ]; then
    info "wrapping the NN-align binaries under qemu because --qemu was given"
  elif [ -z "$crashed" ]; then
    info "NN-align: $tested binaries start on this CPU, so no qemu wrapper is applied."
    info "  That is not proof they work: they are checked with no input, and the CPUs this"
    info "  goes wrong on crash only on real data. If CD4episcore then returns nothing for"
    info "  every batch, this is the cause - INSTALL.md 8.1(b):"
    info "      sudo apt install -y qemu-user"
    info "      bash install_tools.sh --only iedb2 --qemu"
    return 0
  else
    info "NN-align crashes on this CPU ($crashed ) - that is what makes CD4episcore fail"
  fi
  # qemu-user installs qemu-x86_64; qemu-user-static installs qemu-x86_64-static. Either does.
  local qemu=""
  for q in qemu-x86_64 qemu-x86_64-static; do
    command -v "$q" >/dev/null 2>&1 && { qemu="$q"; break; }
  done
  if [ -z "$qemu" ]; then
    info "  qemu is not installed, so the binaries cannot be wrapped yet. Run:"
    info "      sudo apt install -y qemu-user"
    info "      bash install_tools.sh --only iedb2 --qemu"
    info "  (the second command is quick: the bundle is already downloaded)"
    return 0
  fi
  n=0
  for f in "$dir"/*; do
    [ -f "$f" ] || continue
    case "$f" in *.real) continue ;; esac
    file "$f" 2>/dev/null | grep -q ELF || continue
    mv "$f" "$f.real" || continue
    printf '#!/bin/sh\nexec %s "$(dirname "$0")/%s.real" "$@"\n' "$qemu" "$(basename "$f")" > "$f"
    chmod +x "$f"
    n=$((n + 1))
  done
  info "  wrapped $n NN-align binarie(s) with $qemu (INSTALL.md 8.1b)"
}

# ---------------------------------------------------------------- run

say "Immunoforge: installing predictors into $DIR"
[ "$DRY" = 1 ] && info "(dry run: nothing will be changed)"
if [ -n "$CONDA" ]; then
  info "environments: conda ($CONDA), one per predictor, found by the engine by name"
else
  if [ "$FORCE_VENV" = 1 ]; then
    info "environments: python3 -m venv inside each tool folder (--venv)"
  else
    info "environments: python3 -m venv inside each tool folder"
    info "conda was not found; install Miniforge for the smoother path (INSTALL.md 3)"
  fi
fi
need git git   || exit 1
need curl curl || exit 1
run "mkdir -p '$DIR'" || exit 1

ar_collect

# --archives-only: do the steps these archives are for, and nothing else. The web page's
# upload button uses this - it hands over one file and must not kick off a full install as
# a side effect. Derived here rather than by the caller, because ar_kind is what decides
# what a file is and there should be one copy of those rules.
if [ "$ARCHIVES_ONLY" = 1 ]; then
  only=""
  add_only() { case ",$only," in *",$1,"*) ;; *) only="${only:+$only,}$1" ;; esac; }
  [ -n "$AR_NETMHCPAN" ]        && add_only netmhcpan
  [ -n "$AR_NETMHCPAN_DATA" ]   && add_only netmhcpan
  [ -n "$AR_NETMHCIIPAN" ]      && add_only netmhciipan
  [ -n "$AR_NETMHCIIPAN_DATA" ] && add_only netmhciipan
  [ -n "$AR_IEDB1" ]            && add_only iedb1
  [ -n "$AR_IEDB2" ]            && add_only iedb2
  [ -n "$AR_BEPIPRED" ]         && add_only bepipred
  [ ${#AR_PWMDEF[@]} -gt 0 ]    && add_only mixmhc2pred
  if [ -z "$only" ]; then
    info "--archives-only was given with no archive this script recognises; nothing to do."
    exit 2
  fi
  ONLY="$only"
  info "installing only what these archives are for: $ONLY"
fi
if [ "$AR_BAD" = 1 ]; then
  info ""
  info "Stopping before anything is installed, so a mistyped path does not surface"
  info "twenty minutes from now. Fix the lines above and run the same command again."
  exit 2
fi

step mixmhcpred  "MixMHCpred 3.0 - class I presentation"            do_mixmhcpred
step prime       "PRIME 2.1 - class I immunogenicity"               do_prime
step mixmhc2pred "MixMHC2pred 2.1 - class II presentation"          do_mixmhc2pred
step bigmhc      "BigMHC - class I EL + IM (torch)"                 do_bigmhc
step mhcflurry   "MHCflurry 2 - class I affinity and processing"    do_mhcflurry
step immuscope   "ImmuScope-IM - class II immunogenicity (torch)"   do_immuscope
step tlimmuno2   "TLimmuno2 - class II immunogenicity (TF 2.15)"    do_tlimmuno2
step bepipred    "BepiPred-3.0 - B-cell linear epitopes (ESM-2)"      do_bepipred
step screen      "Safety screens - toxicity, allergenicity, IFN-gamma" do_screen
step netmhcpan   "NetMHCpan 4.2 - class I binding, from your archive" do_netmhcpan
step netmhciipan "NetMHCIIpan - class II binding, from your archive"  do_netmhciipan
step iedb1       "IEDB class I bundle - NetCTLpan, NetChop"         do_iedb1
step iedb2       "IEDB class II bundle - NetMHCIIpan, CD4episcore"  do_iedb2

say "Summary"
[ ${#DONE[@]}    -gt 0 ] && info "installed or already present: ${DONE[*]}"
[ ${#SKIPPED[@]} -gt 0 ] && info "not requested:                ${SKIPPED[*]}"
[ ${#FAILED[@]}  -gt 0 ] && info "failed:                       ${FAILED[*]}"
[ "$WANT_IEDB" = 0 ] && [ -z "$ONLY" ] && info "the IEDB bundles were not requested: add --iedb"

if [ -z "${ENGINE_FROM_START:-}" ]; then
if [ "$DRY" != 1 ] && [ -z "$(dtu_home netMHCpan)" ]; then
cat <<EOF

    NetMHCpan 4.2 is the one thing no script may download: DTU make you accept their
    licence yourself. Request the LINUX version at
      https://services.healthtech.dtu.dk/services/NetMHCpan-4.2/
    They send you two files. Hand both to this script and it does the rest:
      bash install_tools.sh --dir "$DIR" \\
        --archive ~/Downloads/netMHCpan-4.2*.Linux.tar.gz --archive ~/Downloads/data.tar.gz
EOF
fi
cat <<EOF

    Next:
      cd "$(cd "$(dirname "$0")" && pwd)" && ENGINE_MODELS_DIR="$DIR" bash start.sh
    then open http://127.0.0.1:5000 and press Test run for each model under Settings.
EOF
fi

[ ${#FAILED[@]} -gt 0 ] && exit 1
exit 0
