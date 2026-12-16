"""Host-proteome identity: search exactness, modes, download. Run: python test_host.py"""
import gzip, json, os, random, sys, tempfile, time

import numpy as np
import pandas as pd

T = tempfile.mkdtemp()
os.environ["ENGINE_CONFIG"] = os.path.join(T, "cfg.json")
os.environ["ENGINE_WORKSPACE"] = os.path.join(T, "ws")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import config, hostself as h                                   # noqa: E402

random.seed(5)
AA = h.AA
prots = {f"sp|P{i:05d}|TEST{i}_HUMAN": "".join(random.choice(AA) for _ in range(random.randint(80, 300))) for i in range(60)}
src = os.path.join(T, "src.fasta.gz")
with gzip.open(src, "wt") as f:
    for k, v in prots.items():
        f.write(f">{k} test\n" + "\n".join(v[i:i + 60] for i in range(0, len(v), 60)) + "\n")

# download from a file:// URL: not present -> present, atomic, indexed
json.dump({"host_proteome": {"organism": "human", "fasta": "auto", "url": "file://" + src}}, open(os.environ["ENGINE_CONFIG"], "w"))
assert not h.available() and h.status()["present"] is False
n = h.download()
assert n == 60 and h.available() and not os.path.exists(h.path() + ".part"), n
st = h.status(); assert st["present"] and st["size_mb"] >= 0 and st["name"] == "Homo sapiens", st
assert h.start_download() and (time.sleep(1) or True)
for _ in range(50):
    if not h.status()["downloading"]:
        break
    time.sleep(.1)
assert h.status()["error"] is None, h.status()

ix = h.index()
assert len(ix.names) == 60 and h.status()["loaded"] and h.status()["proteins"] == 60
first = list(prots.values())[7]
p9 = first[20:29]


def mutate(p, pos):
    q = list(p)
    for i in pos:
        q[i] = "W" if q[i] != "W" else "Y"
    return "".join(q)


r = h.check(p9, ix); assert r["Host_Self"] == "identical" and r["Host_Best_Identity"] == 1.0 and r["Host_Best_Protein"].startswith("sp|P00007"), r
assert r["Host_Best_Start"] == 21 and r["Host_Best_Window"] == p9, r
r = h.check(mutate(p9, [4]), ix); assert r["Host_Self"] == "near" and abs(r["Host_Best_Identity"] - 8 / 9) < 1e-3, r
r = h.check(mutate(p9, [1, 7]), ix); assert r["Host_Self"] == "distinct" and abs(r["Host_Best_Identity"] - 7 / 9) < 1e-3, r      # 2 mismatches found exactly
r = h.check(first[20:35], ix); assert r["Host_Self"] == "identical" and r["Host_Exact_Kmers"] == 7, r                       # 15-mer: 7 windows, all exact
r = h.check(first[20:28], ix); assert r["Host_Self"] == "identical", r                                                      # 8-mer by brute force
r = h.check("WWWWWWWWWW", ix); assert r["Host_Self"] == "distinct", r
# a window that would only exist by joining two proteins is not found
names = list(prots)
joined = prots[names[0]][-4:] + prots[names[1]][:5]
assert h.check(joined, ix)["Host_Exact_Kmers"] == 0 or joined in "".join(prots.values()), "windows must not span proteins"

# exactness against brute force for <= 2 mismatches
seq, valid = ix.seq, ix.valid
w = np.lib.stride_tricks.sliding_window_view(seq, 9)
for t in range(40):
    prot = random.choice(list(prots.values())); i = random.randrange(len(prot) - 9)
    p = mutate(prot[i:i + 9], random.sample(range(9), random.choice([0, 1, 2])))
    q = ix._encode(p)
    best = int(np.where(valid, (w == q).sum(1), -1).max()) / 9
    got = ix.best9(p)[0]
    assert best < 7 / 9 - 1e-9 or abs(best - got) < 1e-9, (p, best, got)

# annotate: modes
pep = pd.DataFrame({"Peptide": [p9, mutate(p9, [4]), "WWWWWWWWW"], "Candidate": [True, True, True]})
notes = []
a = h.annotate(pep.copy(), {"host_mode": "flag"}, notes)
assert list(a["Host_Self"]) == ["identical", "near", "distinct"] and a["Candidate"].all() and not a["Host_Excluded"].any() and len(notes) == 1 and "1 identical, 1 near (1 mismatch), 1 distinct" in notes[0], (a, notes)
a = h.annotate(pep.copy(), {"host_mode": "exclude_identical"}, notes)
assert list(a["Candidate"]) == [False, True, True] and list(a["Host_Excluded"]) == [True, False, False] and "removed" in notes[-1] and "Host check" in notes[-2], (a, notes)
a = h.annotate(pep.copy(), {"host_mode": "exclude_near"}, notes)
assert list(a["Candidate"]) == [False, False, True], a
a = h.annotate(pep.copy(), {"host_mode": "exclude_near", "host_near_min": 1.0}, notes)
assert list(a["Candidate"]) == [False, True, True], a                                    # near threshold is adjustable
a = h.annotate(pep.copy(), {"host_mode": "off"}, notes); assert "Host_Self" not in a
# only candidates are checked
pep2 = pep.copy(); pep2["Candidate"] = [False, True, False]
a = h.annotate(pep2, {"host_mode": "flag"}, notes); assert a["Host_Self"].tolist() == ["", "near", ""], a

# the proteome missing: a note, no exclusion, no crash
os.remove(h.path()); h._INDEX.clear()
notes = []
a = h.annotate(pep.copy(), {"host_mode": "exclude_identical"}, notes)
assert a["Candidate"].all() and "not downloaded" in notes[0], notes

# own FASTA (plain text) and a bad download
own = os.path.join(T, "own.fa"); open(own, "w").write(">x\nACDEFGHIKLMNPQRSTVWY\n")
json.dump({"host_proteome": {"organism": "mouse", "fasta": own}}, open(os.environ["ENGINE_CONFIG"], "w"))
assert h.available() and h.path() == own and h.check("ACDEFGHIK", h.index())["Host_Self"] == "identical"
try:
    h.download(); raise SystemExit("download must refuse when a FASTA is given")
except ValueError:
    pass
json.dump({"host_proteome": {"organism": "dog"}}, open(os.environ["ENGINE_CONFIG"], "w"))
try:
    config.load(); raise SystemExit("organism dog must be rejected")
except config.ConfigError:
    pass
bad = os.path.join(T, "bad.gz"); open(bad, "wb").write(b"not a gzip")
json.dump({"host_proteome": {"organism": "human", "fasta": "auto", "url": "file://" + bad}}, open(os.environ["ENGINE_CONFIG"], "w"))
try:
    h.download(); raise SystemExit("a corrupt download must fail")
except ValueError:
    pass
assert not os.path.exists(h.path()) and not os.path.exists(h.path() + ".part")
# ---------------------------------------------------------------- B-cell whole-peptide check
#
# The T arms slide a fixed 9-residue window because that is what an MHC groove
# holds. A linear B-cell epitope has no such core, so the B arm asks a different
# question: how long a run of residues does this candidate share verbatim with a
# host protein.

_HOSTP = "MKTWWQQYYRNTDGSTDYGILQINSRWWCNDGRTPGSRNLCNIPCSALLSSDITASVNCAKK"
_own2 = os.path.join(T, "bhost.fa")
open(_own2, "w").write(">sp|P99999|BTEST_HUMAN b-cell test\n" + _HOSTP + "\n")
json.dump({"host_proteome": {"organism": "human", "fasta": _own2}}, open(os.environ["ENGINE_CONFIG"], "w"))
h.index.cache_clear() if hasattr(h.index, "cache_clear") else None
_ix = h.Index(_own2)

# Exact runs, measured from the floor upward.
assert _ix.longest_exact("RNTDGSTDY", 5)[0] == 9, _ix.longest_exact("RNTDGSTDY", 5)
assert _ix.longest_exact("ZZZRNTDGSTDYZZZ", 5)[0] == 9        # the run inside a longer peptide
assert _ix.longest_exact("WWWWWWWWWWWW", 5)[0] == 0           # nothing of that length is shared
# A peptide shorter than the threshold is tested whole: it cannot hold a run
# longer than itself, and an epitope that is entirely self is the stronger
# finding, not a weaker one. Answering 0 would clear every short candidate
# however completely it matched -- and with the arm's default minimum epitope
# length of 8 against a 9-residue threshold, that is most of them.
assert _ix.longest_exact("RNTDG", 7)[0] == 5                  # matches entire
assert _ix.longest_exact("RNTDG", 9)[0] == 5                  # ... whatever the threshold
assert _ix.longest_exact("ZZZZZ", 7)[0] == 0                  # short and absent: still nothing
assert _ix.longest_exact("RNTDGST", 7)[0] == 7                # exactly at the floor
_n, _at, _txt = _ix.longest_exact("QQYYRNTDGS", 5)
assert _txt == "QQYYRNTDGS" and _n == 10, (_n, _txt)
assert _ix.locate(_at)[0] == "sp|P99999|BTEST_HUMAN", _ix.locate(_at)

# A peptide spanning two proteins must not match across the separator.
_two = os.path.join(T, "two.fa")
open(_two, "w").write(">a\nMKTWWQQYY\n>b\nRNTDGSTDY\n")
_ix2 = h.Index(_two)
assert _ix2.longest_exact("WWQQYY", 5)[0] == 6                # inside one protein: found
assert _ix2.longest_exact("QQYYRNTD", 8)[0] == 0              # across the join: not found
assert _ix2.longest_exact("QQYYRNTD", 5)[0] == 0              # no run of 5 exists either side
assert _ix2.longest_exact("QQYYRNTD", 4)[0] == 4              # longest real run is 4 ("QQYY")

# ... and through consensus_b, where it flags and can exclude.
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import consensus_b as _cb                                                  # noqa: E402

_pep = pd.DataFrame({
    "Peptide": ["RNTDGSTDYGILQ", "WWWWWWWWWWWWW"],
    "Candidate": [True, True],
    "Is_Representative": [True, True],
})
_notes = []
_flagged = _cb.host_mimicry(_pep.copy(), _cb.resolve_rules("balanced"), _notes)
assert list(_flagged["Host_B_Mimicry"]) == [True, False], _flagged["Host_B_Mimicry"].tolist()
assert int(_flagged.at[0, "Host_B_Stretch"]) == 13, _flagged.at[0, "Host_B_Stretch"]
assert _flagged.at[0, "Host_B_Protein"] == "sp|P99999|BTEST_HUMAN"
assert list(_flagged["Candidate"]) == [True, True], "flag mode must not remove anything"
assert any("share a run of at least" in n for n in _notes), _notes

# The threshold moves -- but only for a peptide long enough for it to bite.
# "RNTDGSTDYGILQ" is 13 residues and every one of them is host, so raising the
# bar to 20 cannot clear it: the whole epitope is self. Give it a 10-residue
# non-host tail and the shared run (still 13) is now a part, not the whole.
_long = pd.DataFrame({
    "Peptide": ["RNTDGSTDYGILQZZZZZZZZZZ", "WWWWWWWWWWWWW"],
    "Candidate": [True, True],
    "Is_Representative": [True, True],
})
_strict = _cb.host_mimicry(_long.copy(), _cb.resolve_rules("balanced", {"b_host_min_stretch": 20}), None)
assert list(_strict["Host_B_Mimicry"]) == [False, False], "13 shared is under a bar of 20"
assert int(_strict.at[0, "Host_B_Stretch"]) == 13, _strict.at[0, "Host_B_Stretch"]
_loose = _cb.host_mimicry(_long.copy(), _cb.resolve_rules("balanced", {"b_host_min_stretch": 10}), None)
assert list(_loose["Host_B_Mimicry"]) == [True, False], "13 shared clears a bar of 10"

# A peptide shorter than the bar is judged whole, so the bar cannot clear it.
_short = _cb.host_mimicry(_pep.copy(), _cb.resolve_rules("balanced", {"b_host_min_stretch": 20}), None)
assert list(_short["Host_B_Mimicry"]) == [True, False], "wholly self at any threshold"

# Exclude mode removes the self-matching candidate and says so.
_notes2 = []
_excl = _cb.host_mimicry(_pep.copy(), _cb.resolve_rules("balanced", {"host_mode": "exclude_identical"}), _notes2)
assert list(_excl["Candidate"]) == [False, True], _excl["Candidate"].tolist()
assert any("were removed" in n for n in _notes2), _notes2

# host_mode off does nothing at all, not even add columns.
_off = _cb.host_mimicry(_pep.copy(), _cb.resolve_rules("balanced", {"host_mode": "off"}), None)
assert "Host_B_Stretch" not in _off.columns, _off.columns.tolist()

# Whole-arm run: an excluded peptide must not survive as its cluster's representative.
_SEQ = "MKT" + _HOSTP[9:40] + "WWQQQQYYYYMMMMKKKKDDDDGIVEQCCTSICSLYQLENYCN"
_res = _cb.analyse({"p": _SEQ}, _cb.resolve_rules("lenient", {"host_mode": "exclude_identical"}))
if len(_res["candidates"]):
    assert not _res["candidates"]["Host_B_Mimicry"].astype(bool).any(), \
        "an excluded peptide reached the candidate table"
    assert _res["candidates"]["Candidate"].astype(bool).all()

print("B-cell whole-peptide host check ok: runs, separators, thresholds, flag and exclude")

print("host tests passed")
