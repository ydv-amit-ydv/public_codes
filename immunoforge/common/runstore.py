"""Each model's own output, kept so that a run which lost one model does not redo the others.

A run can end with some models finished and one not: the tool fails, you press Cancel, the
machine is rebooted. Before this, the finished work was reported and then thrown away -
the whole-class checkpoint is deliberately not written when a model failed (INSTALL.md
8.7), so pressing Run again recomputed every model, including the twelve that had been
fine. On a protein-sized job that is hours.

This stores the result of each model separately, under a fingerprint of everything that
decides it. The next run asks for the same fingerprint, gets the stored frame back without
running anything, and spends its time only on what is actually missing. Re-running is how
you upgrade a partial result: whatever succeeds this time joins what succeeded before.

What this is NOT
----------------
It is not predcache. That stores individual predictions, keyed per allele, inside five
tool runners that were written to use it; it makes a *repeat* prediction cheap. This stores
one model's finished output for one set of inputs, at the single point every model in every
arm already passes through (guard.try_model), which is why it covers the tools predcache
never reached - MixMHCpred, PRIME, MixMHC2pred, MHCflurry, CD4episcore, the IEDB bundles
and the B-cell tools.

Why the fingerprint is strict
-----------------------------
Handing back a stored frame that was computed from different inputs would put wrong numbers
in a result and say nothing, which is worse than any amount of recomputation. So the
fingerprint covers the peptides, the alleles, every parameter the caller says is relevant,
the engine version, and where the tool is installed and when its program last changed. If
anything is unhashable the entry is simply not stored: a miss costs time, a wrong hit costs
a result.
"""
import gzip
import hashlib
import json
import os
import pickle
import time

import pandas as pd

from . import config, selfupdate

#: Bumped when the stored shape changes, so old entries are ignored rather than misread.
FORMAT = 1

#: Entries older than this are swept on write. A fingerprint pins the inputs, so an old
#: entry is never wrong, only unlikely to be wanted again.
MAX_AGE_DAYS = 30


def enabled():
    """Off with the same switch as predcache: one 'reuse work' setting, not two."""
    return bool(config.load().get("performance", {}).get("cache", 1))


def root():
    d = os.path.join(config.workspace(), "modelstore")
    os.makedirs(d, exist_ok=True)
    return d


def digest(obj):
    """A stable digest of whatever a model is about to be given.

    A DataFrame is hashed by its contents, columns included, because for a scan the input
    carries Protein and Start as well as Peptide and all three decide the answer. A list or
    set is order-free: the same peptides asked for in a different order is the same
    question. Anything else is left to json, which refuses what it cannot represent.
    """
    if isinstance(obj, pd.DataFrame):
        if obj.empty:
            return ["df", list(map(str, obj.columns)), 0, ""]
        h = pd.util.hash_pandas_object(obj.sort_index(axis=1), index=False).values
        return ["df", sorted(map(str, obj.columns)), int(len(obj)),
                hashlib.sha1(h.tobytes()).hexdigest()]
    if isinstance(obj, (set, frozenset)):
        return sorted(map(str, obj))
    if isinstance(obj, (list, tuple)):
        return sorted(map(str, obj))
    return obj


def tool_stamp(name):
    """What is installed for `name` right now: its settings, and when its program changed.

    Without this, upgrading NetMHCpan from 4.1 to 4.2 would leave every stored result from
    the old one looking valid, and the next run would quietly report last month's numbers
    from a predictor that is no longer there.
    """
    try:
        cfg = dict(config.model(name) or {})
    except Exception:                               # noqa: BLE001 - a broken config is reported where it is used
        return None
    out = {k: v for k, v in sorted(cfg.items()) if isinstance(v, (str, int, float, bool, type(None)))}
    for k in ("home", "dir", "jar", "python"):
        v = cfg.get(k)
        if v and os.path.exists(v):
            out[k + "@"] = _tool_stamp(v)
    return out


def fingerprint(stage, peptides, alleles, params=None, tool=None):
    """A key for one model's output.

    `peptides` may be a list or the DataFrame the model is about to be handed; see digest.
    `params` is whatever else changes the answer - lengths, thresholds, the sequences a
    scan runs over. `tool` is the model name whose installation should invalidate this.
    """
    try:
        body = {
            "f": FORMAT,
            "s": stage,
            "p": digest(peptides if peptides is not None else []),
            "a": sorted(set(alleles or ())),
            "x": params or {},
            "v": selfupdate.version(),
            "t": tool_stamp(tool) if tool else None,
        }
        # No `default=`: anything json cannot represent must make this fail, not be
        # stringified. An object whose str() is stable but lossy - "<Rules object>" - would
        # give two different settings the same key, and the second run would be handed the
        # first one's numbers.
        return hashlib.sha1(json.dumps(body, sort_keys=True).encode()).hexdigest()[:24]
    except (TypeError, ValueError):
        return None                     # unhashable inputs: no entry, so no chance of a wrong one


def _tool_stamp(path):
    """(path, mtime, size) for the tool's program, so an upgraded tool is a different key."""
    if not path or not os.path.exists(path):
        return path or None
    try:
        st = os.stat(path)
        return [str(path), int(st.st_mtime), st.st_size]
    except OSError:
        return str(path)


def _path(fp):
    return os.path.join(root(), f"{fp}.pkl.gz")


def get(fp):
    """The stored (result, extra) for this fingerprint, or None.

    Returns the pair the caller stored. A damaged or half-written entry reads as a miss and
    is removed: the worst that costs is the time to compute it again.
    """
    if not fp or not enabled():
        return None
    p = _path(fp)
    if not os.path.exists(p):
        return None
    try:
        with gzip.open(p, "rb") as f:
            blob = pickle.load(f)
        if not isinstance(blob, dict) or blob.get("format") != FORMAT:
            return None
        os.utime(p, None)                               # touched, so the sweep keeps what is in use
        return blob["result"], blob.get("extra")
    except (OSError, EOFError, pickle.UnpicklingError, KeyError, ValueError):
        try:
            os.unlink(p)
        except OSError:
            pass
        return None


def put(fp, result, extra=None):
    """Store one model's output. Never raises: failing to store is not a reason to fail a run."""
    if not fp or not enabled():
        return False
    if result is None or (isinstance(result, pd.DataFrame) and result.empty):
        return False                                    # nothing worth handing back later
    p = _path(fp)
    tmp = f"{p}.{os.getpid()}.tmp"
    try:
        with gzip.open(tmp, "wb") as f:
            pickle.dump({"format": FORMAT, "result": result, "extra": extra,
                         "stored": time.time()}, f, protocol=4)
        os.replace(tmp, p)
        _sweep()
        return True
    except (OSError, pickle.PicklingError, TypeError, ValueError, RecursionError):
        try:
            os.unlink(tmp)
        except OSError:
            pass
        return False


def _sweep():
    cut = time.time() - MAX_AGE_DAYS * 86400
    try:
        names = os.listdir(root())
    except OSError:
        return
    for n in names:
        if not n.endswith(".pkl.gz"):
            continue
        f = os.path.join(root(), n)
        try:
            if os.path.getmtime(f) < cut:
                os.unlink(f)
        except OSError:
            pass


def size():
    """(number of entries, bytes)."""
    n = total = 0
    try:
        names = os.listdir(root())
    except OSError:
        return 0, 0
    for name in names:
        if not name.endswith(".pkl.gz"):
            continue
        try:
            total += os.path.getsize(os.path.join(root(), name))
            n += 1
        except OSError:
            pass
    return n, total


def clear():
    """Remove every stored model result. Returns how many went."""
    n = 0
    try:
        names = os.listdir(root())
    except OSError:
        return 0
    for name in names:
        if not name.endswith(".pkl.gz"):
            continue
        try:
            os.unlink(os.path.join(root(), name))
            n += 1
        except OSError:
            pass
    return n
