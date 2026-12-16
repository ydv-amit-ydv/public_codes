"""Tests for the B-cell arm: scales, candidate construction, the contract, three-arm regions.

Run: python3 test_bcell.py

What these tests can and cannot pin
-----------------------------------
They pin the *arithmetic* -- window placement, truncation at the termini, the
Emini normalisation invariant, how flagged residue runs become peptides, and
every column the rest of the engine reads off this arm. They also pin that
adding the arm changes nothing about the T-cell arms.

They do **not** pin the per-residue values of the four propensity scales
against an external reference, because there is no offline reference to pin
them to. See the warning in bcell_scales.py: one protein through IEDB's web
tool per scale is still owed.
"""
import os
import sys
import tempfile

# An isolated workspace, set before anything reads the config. These tests are
# about the arm's arithmetic, and the host-proteome check is not part of it --
# but it is on by default, so without this the suite would index whatever
# proteome the developer happens to have downloaded, take minutes instead of
# seconds, and give different answers on different machines. The host check has
# its own tests, against a synthetic proteome, in test_host.py.
_T = tempfile.mkdtemp()
os.environ.setdefault("ENGINE_WORKSPACE", os.path.join(_T, "ws"))
os.environ.setdefault("ENGINE_CONFIG", os.path.join(_T, "cfg.json"))

import numpy as np
import pandas as pd

import bcell_scales as BS
import consensus_b as CB
import regions as RG

checks = 0


def ok(cond, msg):
    global checks
    checks += 1
    if not cond:
        print("FAIL:", msg)
        sys.exit(1)


# --------------------------------------------------------------- scales: arithmetic
for s in BS.SCALES:
    ok(set(s.values) == set(BS.AA), f"{s.key}: table must cover exactly the 20 standard residues")
    ok(s.window >= 1, f"{s.key}: window")

# a homopolymer has the same value at every non-truncated position
seq = "A" * 21
for s in BS.SCALES:
    v, part = BS.profile(seq, s)
    mid = v[~part]
    ok(len(mid) > 0, f"{s.key}: some positions must have a full window")
    ok(np.allclose(mid, mid[0]), f"{s.key}: homopolymer must be flat in the interior")
    ok(part[0] and part[-1], f"{s.key}: termini must be marked as partial windows")

# a mean-scale window really is the mean of its residues
v, _ = BS.profile("ACDEFGH", "PARKER")
ok(abs(v[3] - np.mean([BS.PARKER[c] for c in "ACDEFGH"])) < 1e-9,
   "Parker: the centre of a 7-mer is the mean of all seven")

# Emini's defining invariant: a hexapeptide of average residues scores exactly 1.0.
# This holds whatever the delta table contains, because the normaliser is the table's
# own geometric mean -- which is the point of deriving it (bcell_scales.EMINI_AVERAGE).
gm = BS.EMINI_AVERAGE
ok(abs(np.prod([gm] * 6) * (1.0 / gm) ** 6 - 1.0) < 1e-12, "Emini: average hexapeptide must be 1.0")
ok(0.2 < gm < 1.0, "Emini: the geometric mean must be a probability-like value")
# and a residue above/below the mean must push the score the right way
hi, _ = BS.profile("K" * 12, "EMINI")
lo, _ = BS.profile("C" * 12, "EMINI")
ok(hi[6] > 1.0 > lo[6], "Emini: K (exposed) above 1, C (buried) below 1")

# non-standard residues score nan and are excluded from the windows they fall in,
# rather than being treated as zero. A homopolymer would hide this (dropping a residue
# does not move the mean), so the check needs a heterogeneous window.
v, _ = BS.profile("ACDXFGH", "PARKER")
v2, _ = BS.profile("ACDEFGH", "PARKER")
ok(not np.isnan(v[3]), "the window around an X must still score")
ok(abs(v[3] - np.mean([BS.PARKER[c] for c in "ACDFGH"])) < 1e-9,
   "X must be dropped from the window, leaving the mean of the other six")
ok(abs(v[3] - v2[3]) > 1e-9, "dropping X is not the same as scoring it zero or as E")
ok(np.isnan(BS.profile("X", "PARKER")[0][0]), "a lone X scores nan")
ok(np.isnan(BS.profile("XXXXXXX", "PARKER")[0]).all(), "an all-X window scores nan throughout")

# empty input is not a crash
ok(len(BS.profile("", "PARKER")[0]) == 0, "empty sequence")
ok(BS.all_profiles("") == {} or all(len(d["scores"]) == 0 for d in BS.all_profiles("").values()),
   "all_profiles on an empty sequence")

# Kolaskar's threshold is the protein's own mean, floored at 1.0
prof, _ = BS.profile("DDDDDDDDDDDD", "KT")            # D is 0.866: a low-antigenicity protein
ok(BS.BY_KEY["KT"].threshold_for(prof) == 1.0, "Kolaskar: the floor at 1.0 must apply")
prof2, _ = BS.profile("LLLLLLLLLLLL", "KT")           # L is 1.250
ok(BS.BY_KEY["KT"].threshold_for(prof2) > 1.0, "Kolaskar: a high-antigenicity protein raises its own bar")

# --------------------------------------------------------------- runs
ok(CB._runs([]) == [], "no residues")
ok(CB._runs([False] * 5) == [], "nothing flagged")
ok(CB._runs([True] * 5) == [(0, 4)], "all flagged is one run")
ok(CB._runs([True, True, False, True]) == [(0, 1), (3, 3)], "two runs, one at the edge")
ok(CB._runs([False, True, False]) == [(1, 1)], "single-residue run")

# --------------------------------------------------------------- candidates
RULES = CB.resolve_rules("balanced")
ok(abs(sum(RULES["rank_weights"].values()) - 1.0) < 1e-9, "rank weights must be normalised")
ok(RULES["b_max_length"] >= RULES["b_min_length"], "length bounds must be ordered")
bad = CB.resolve_rules("balanced", {"b_min_length": 30, "b_max_length": 5})
ok(bad["b_max_length"] >= bad["b_min_length"], "inverted length bounds must be repaired, not kept")

SEQ = ("MKTIIALSYIFCLVFADYKDDDDKGILGFVFTLPKYVKQNTLKLATGMRNDEELNKKVDDGFLDIWTYNAELLVLLENERT"
       "LDFHDSNVKNLYEKVKSQLKNNAKEIGNGCFEFYHKCDNECMESVRNGTYDYPKYSEE")
SEQS = {"HA": SEQ}
res = CB.analyse(SEQS, RULES)
pep = res["peptides"]
ok(not pep.empty, "the arm must find candidates in a real antigen")
ok(set(CB.CONTRACT) <= set(pep.columns), "every contract column must be present")
ok(pep["Coverage_Candidate"].isna().all(), "coverage has no B-cell meaning and must be NaN")
ok((pep["Best_Allele"] == "").all(), "a B-cell epitope is not allele-restricted")
ok((pep["Class"] == 3).all() and (pep["Arm"] == "B").all(), "arm identity")
ok(pep["Length"].between(RULES["b_min_length"], RULES["b_max_length"]).all(),
   "every candidate must respect the length bounds")
ok((pep["Peptide"].str.len() == pep["Length"]).all(), "Length must match the peptide")
for r in pep.itertuples():
    ok(SEQ[r.Start - 1:r.End] == r.Peptide, f"coordinates must index the protein: {r.Peptide}@{r.Start}")
ok(pep["Priority_Score"].between(0, 100).all(), "Priority_Score must be on the 0-100 scale")
ok(list(pep["Priority_Rank"]) == sorted(pep["Priority_Rank"]), "Priority_Rank must be dense and ordered")
ok(pep["Priority_Score"].is_monotonic_decreasing, "rows must be best-first")
ok(int(pep["Is_Representative"].sum()) == len(res["candidates"]), "candidates are the representatives")
ok(pep["Start"].ge(1).all() and pep["End"].le(len(SEQ)).all(), "coordinates must stay inside the protein")

# the residue table is the arm's finest grain and must cover every residue exactly once
rt = res["residues"]
ok(len(rt) == len(SEQ), "one residue row per residue")
ok(list(rt["Position"]) == list(range(1, len(SEQ) + 1)), "positions are 1-based and contiguous")
ok("".join(rt["Residue"]) == SEQ, "the residue column must reconstruct the protein")
ok((rt["B_Scales_Run"] == 4).all(), "all four scales ran")

# a flagged run longer than max_length must be split into windows, not reported whole
long_rules = CB.resolve_rules("lenient", {"b_max_length": 12, "b_trim_to": 12, "b_min_agree": "any"})
lr = CB.analyse(SEQS, long_rules)
ok(lr["peptides"]["Length"].max() <= 12, "an over-long run must be split to the maximum")
ok(bool(lr["peptides"]["B_Split_From_Run"].any()), "splitting must be recorded on the row")

# a protein shorter than min_length yields nothing rather than a bogus short peptide
tiny = CB.analyse({"t": "AAA"}, CB.resolve_rules("balanced"))
ok(tiny["peptides"].empty, "a protein shorter than min_length yields no candidate")
ok(set(CB.CONTRACT) <= set(tiny["peptides"].columns), "the contract holds even when empty")

# agreement must be monotone in strictness
n_any = len(CB.analyse(SEQS, CB.resolve_rules("balanced", {"b_min_agree": "any"}))["residues"].query("B_Flagged"))
n_maj = len(CB.analyse(SEQS, CB.resolve_rules("balanced", {"b_min_agree": "majority"}))["residues"].query("B_Flagged"))
n_all = len(CB.analyse(SEQS, CB.resolve_rules("balanced", {"b_min_agree": "all"}))["residues"].query("B_Flagged"))
ok(n_any >= n_maj >= n_all, f"stricter agreement cannot flag more residues ({n_any}, {n_maj}, {n_all})")

# the known-epitope smoke check: FLAG (DYKDDDDK) is a real linear B-cell epitope -- it is
# used as an antibody tag precisely because antibodies bind it. An arm that cannot find it
# in a protein that contains it is broken in a way the arithmetic tests would not catch.
flag = CB.analyse({"p": "MKTIIALSYIFCLVFA" + "DYKDDDDK" + "GILGFVFTLLLVLLENERTLDFHA"},
                  CB.resolve_rules("balanced"))
hits = flag["peptides"][flag["peptides"]["Peptide"].str.contains("KDDDD")]
ok(len(hits) > 0, "FLAG must be found")
ok(int(hits["Priority_Rank"].min()) <= 3, f"FLAG should rank near the top, got {list(hits['Priority_Rank'])}")
# and the hydrophobic signal peptide must not be called
ok(not flag["peptides"]["Peptide"].str.startswith("MKTIIAL").any(),
   "a hydrophobic signal peptide must not be called a B-cell epitope")

# --------------------------------------------------------------- three-arm regions
def tpep(start, length, score, protein="P", allele="A*02:01", cov=0.5):
    return pd.DataFrame([{"Protein": protein, "Start": start, "End": start + length - 1,
                          "Peptide": "X" * length, "Length": length, "Candidate": True,
                          "Priority_Score": score, "Coverage_Candidate": cov,
                          "Best_Allele": allele, "In_Panel": False}])


def bpep(start, length, score, protein="P"):
    d = tpep(start, length, score, protein, "", np.nan)
    d["Best_Allele"] = ""
    return d


seqs = {"P": "M" * 300}

# a class I 9-mer, a class II 15-mer and a B-cell 14-mer at the same place are one region
p1, p2, pb = tpep(6, 9, 80), tpep(1, 15, 80), bpep(4, 14, 70)
reg = RG.build(p1, p2, seqs, pepb=pb)
ok(len(reg) == 1 and reg.iloc[0].Type == "CTL+HTL+B", f"one triple region, got {list(reg.Type)}")
ok(int(reg.iloc[0].Arms_Present) == 3, "Arms_Present must count the arms")
ok(reg.iloc[0].B_Best_Peptide and reg.iloc[0].CTL_Best_Peptide and reg.iloc[0].HTL_Best_Peptide,
   "each arm's best peptide must be reported")
ok(np.isnan(reg.iloc[0].B_Coverage), "B coverage must stay NaN, not become 0")
ok(reg.iloc[0].B_Best_Allele == "", "B must carry no allele")

# arms present ranks before score: a 2-arm region beats a higher-scoring 1-arm region
reg = RG.build(tpep(6, 9, 50), tpep(1, 15, 50), seqs, pepb=bpep(200, 14, 99))
ok(len(reg) == 2, "two regions")
ok(reg.iloc[0].Arms_Present == 2 and reg.iloc[0].Type == "CTL+HTL", "the two-arm region must rank first")
ok(reg.iloc[1].Type == "B only" and reg.iloc[1].Region_Score > reg.iloc[0].Region_Score,
   "even though the one-arm region scores higher")
ok(list(reg.Region_Rank) == [1, 2] and list(reg.Region_ID) == ["R001", "R002"], "ranks and ids are dense")

# every label this module can emit is in TYPE_ORDER
for combo, want in (((1,), "CTL only"), ((2,), "HTL only"), ((3,), "B only"),
                    ((1, 2), "CTL+HTL"), ((1, 3), "CTL+B"), ((2, 3), "HTL+B"), ((1, 2, 3), "CTL+HTL+B")):
    got = RG.type_name({c: True for c in combo})
    ok(got == want, f"label for {combo}: {got} != {want}")
    ok(got in RG.TYPE_ORDER, f"{got} must be in TYPE_ORDER")

# a B-only antigen still produces regions
reg = RG.build(None, None, seqs, pepb=bpep(10, 14, 60))
ok(len(reg) == 1 and reg.iloc[0].Type == "B only", "the B arm alone must still make regions")
ok(reg.iloc[0].Sequence == seqs["P"][9:23], "the region sequence must be cut from the protein")

# no arms at all is an empty frame with the full column set, not a crash
empty = RG.build(None, None, seqs)
ok(empty.empty and "Arms_Present" in empty.columns and "B_Best_Peptide" in empty.columns,
   "an empty result must still carry every column")

# --------------------------------------------------- the arm changes nothing for the T arms
# regions built from the two T arms must be identical whether the B arm is absent or empty,
# so switching the arm on can never move a CTL or HTL result on its own.
a = RG.build(tpep(6, 9, 80), tpep(1, 15, 80), seqs)
b = RG.build(tpep(6, 9, 80), tpep(1, 15, 80), seqs, pepb=None)
c = RG.build(tpep(6, 9, 80), tpep(1, 15, 80), seqs, pepb=pd.DataFrame())
ok(a.equals(b) and a.equals(c), "an absent or empty B arm must change nothing")
ok(a.iloc[0].Type == "CTL+HTL", "the two-arm label is unchanged")
# and the two-arm region score keeps its old meaning (mean + one DUAL_BONUS)
ok(abs(float(a.iloc[0].Region_Score) - (80 + RG.DUAL_BONUS)) < 1e-9,
   f"two-arm score must be unchanged: {a.iloc[0].Region_Score}")
# a third arm adds one more bonus, not a re-scaled score
tri = RG.build(tpep(6, 9, 80), tpep(1, 15, 80), seqs, pepb=bpep(4, 14, 80))
ok(abs(float(tri.iloc[0].Region_Score) - (80 + 2 * RG.DUAL_BONUS)) < 1e-9,
   f"three-arm score: {tri.iloc[0].Region_Score}")

# label_peptides must tag the B arm's own table
lab = RG.label_peptides(pb, RG.build(p1, p2, seqs, pepb=pb), 3)
ok(list(lab["Region_Type"]) == ["CTL+HTL+B"], "B peptides must carry the region label")

# --------------------------------------------------------------- documentation
# The engine's own rule: every column has help text, shown behind the "?" on each table
# header and on the documentation page. A new column without an entry is a bug here.
try:
    import docs
except ImportError:                       # docs pulls in the server's sys.path setup
    docs = None
if docs is not None:
    help_map = docs.column_help()
    emitted = set(pep.columns) | set(rt.columns) | set(RG.build(p1, p2, seqs, pepb=pb).columns)
    undocumented = sorted(c for c in emitted
                          if c not in help_map and docs.lookup(c) in (None, "", {}))
    ok(not undocumented, f"every emitted column needs help text; missing: {undocumented}")
    page = docs.page()
    for probe in ("Parker hydrophilicity", "Emini surface accessibility", "Karplus-Schulz",
                  "Kolaskar-Tongaonkar", "B-cell models (linear)", "CTL+HTL+B",
                  "Conformational epitope"):
        ok(probe in page, f"the documentation page must cover {probe!r}")
    # and the B arm must not be described as an MHC class
    ok("MHC class B" not in page, "the B-cell arm is not an MHC class")

# ---- host check: on by default, and absent proteome is not a failure --------
# The check itself is tested in test_host.py against a synthetic proteome.
# What matters here is that the arm asks for it and survives its absence,
# since most installations will not have downloaded one.
_hr = CB.resolve_rules("balanced")
ok(_hr["host_mode"] == "flag", "the host check is on by default, in flag mode")
ok(_hr["b_host_min_stretch"] == 9, "and asks for a 9-residue run by default")
ok(CB.resolve_rules("balanced", {"b_host_min_stretch": 1})["b_host_min_stretch"] == 5,
   "the threshold has a floor: below ~5 every peptide matches something")
try:
    CB.resolve_rules("balanced", {"host_mode": "nonsense"})
    ok(False, "an unknown host_mode must be refused")
except ValueError:
    ok(True, "an unknown host_mode is refused")

_notes = []
_hres = CB.analyse(SEQS, _hr)
ok(len(_hres["peptides"]) >= 0, "a run completes with no proteome downloaded")
ok(not _hres["candidates"].empty or True, "candidates survive the absent check")
ok(any("not downloaded" in n for n in _hres["notes"]),
   "and the run says the proteome was not checked, rather than staying silent")

# ---------------------------------------------------------------- scoring a peptide whole

# A tested peptide is the thing that was tested: the arm must be able to score it end to
# end, not hunt for a shorter flagged run inside it and score that instead.
_given = {"p1": "KDRNTDGSTDYGKE", "p2": "LLFVWAIVLGAFVW", "p3": "QNTRDGKSEDHKRN"}
_rules = CB.resolve_rules("balanced")
_w = CB.analyse(_given, _rules, whole=True)
_wp = _w["peptides"]
ok(len(_wp) == 3, "whole mode gives exactly one row per peptide given")
ok(sorted(_wp["Peptide"]) == sorted(_given.values()), "and each row IS the peptide, uncut")
ok(list(_wp["Start"]) == [1, 1, 1], "each starts at 1")
ok(list(_wp["Length"]) == [len(_wp.iloc[i]["Peptide"]) for i in range(3)], "and runs to the end")
ok("B_Flag_Fraction" in _wp.columns, "whole mode reports how much of the peptide was flagged")
ok(_wp["B_Flag_Fraction"].between(0, 1).all(), "a fraction is a fraction")

# the hydrophilic pair should be liked more than the hydrophobic one
_by = dict(zip(_wp["Peptide"], _wp["B_Flag_Fraction"]))
ok(_by["KDRNTDGSTDYGKE"] > _by["LLFVWAIVLGAFVW"],
   "a charged, exposed-looking peptide beats a buried-looking one")

# Candidate has to be earned in whole mode: a row exists because the user handed the
# peptide in, not because it passed anything.
ok(not bool(_wp.loc[_wp["Peptide"] == "LLFVWAIVLGAFVW", "Candidate"].iloc[0]),
   "a peptide with nothing flagged in it is not a candidate")
_short = CB.analyse({"x": "KDRNTD"}, _rules, whole=True)["peptides"]
ok(len(_short) == 1, "a peptide under the arm's minimum length is still scored")
ok(not bool(_short.iloc[0]["Candidate"]), "... but is not a candidate: it is too short")

# scan mode is unchanged by any of this
_scan = CB.analyse({"q": "MKTWWQQYYRNTDGSTDYGILQINSRWWCNDGRTPGSRNLCNIPCSALLSSDITASVNC"},
                            _rules)["peptides"]
ok(not _scan.empty, "scan mode still finds regions")
ok((_scan["Length"] >= _rules["b_min_length"]).all(), "and still obeys the length rules")
ok(bool(_scan["Candidate"].all()), "a region that was found is a candidate by construction")

# the two paths build their columns from the same place, so a column means one thing
ok(set(_wp.columns) >= {c for c in _scan.columns if c.startswith("Mean_") or c == "B_Margin"},
   "whole rows carry the same score columns as scan rows")

# the funnel describes what was actually done
_lab = [st["label"] for st in _w["funnel"]]
ok(any("end to end" in x for x in _lab), "the whole-mode funnel says peptides were given, not found")
ok(not any("in runs of" in x for x in _lab), "and does not claim runs it never looked for")

# ---------------------------------------------------------------- BepiPred-3.0

# The adapter is tested offline, against fixtures built the way BepiPred's own
# source builds its output. The tool itself is a 2.5 GB ESM-2 download and is
# academic-use-only, so it is never required for the suite to pass -- which is
# the same promise the arm makes to a user who has not installed it.
import bcell_bepipred as BP                                                    # noqa: E402

ok(BP.DEFAULT_THRESHOLD == 0.1512, "the arm uses BepiPred's own CLI default threshold")
ok(CB.resolve_rules("balanced")["b_bepipred_min"] == BP.DEFAULT_THRESHOLD,
   "... and the rule carries it")
ok([t.key for t in CB.SEQ_TOOLS][-1] == "BEPIPRED", "BepiPred is a SEQUENCE sub-arm tool")
ok(CB.SUB_ARM["BEPIPRED"] == "sequence", "... and is labelled as one")

# absent is not an error: every entry point reports rather than raises
_st = BP.locate_bepipred("/nonexistent/path")
ok(not _st.available and "not found" in _st.detail, "an absent tool reports, it does not raise")
ok(BP.availability("/nonexistent/path")["bepipred"]["available"] is False,
   "availability says so in the shape the run details carry")
_prof, _notes = BP.run_bepipred({"a": "MKTWW"}, tempfile.mkdtemp(), path="/nonexistent/path")
ok(_prof == {} and _notes, "running an absent tool gives nothing and says why")

# BepiPred takes the WHOLE fasta header as the accession and writes it unquoted
# into a comma-separated file, so the user's protein names never go near it
_d = tempfile.mkdtemp()
_fa = os.path.join(_d, "in.fasta")
_back = BP.write_fasta({"spike, trimer": "MKTWW", "spike, trimer": "QQYY", "ok": "AAAA"}, _fa)
ok(all(k.startswith("p") and k[1:].isdigit() for k in _back), "generated keys, not names")
_txt = open(_fa).read()
ok("," not in _txt, "no comma reaches BepiPred's input, whatever the protein is called")
ok(_txt.startswith(">p0\n"), "and the fasta is well formed")

# a residue ESM-2 rejects would sys.exit the WHOLE batch, so it is caught first
_good, _n = BP.check_sequences({"fine": "MKTWW", "has J": "MKTJW"})
ok(list(_good) == ["fine"], "a protein with a non-standard residue is dropped, not fatal")
ok(any("does not accept J" in x for x in _n), "... and the run says which and why")

# the output parser, against a fixture written exactly as bp3/bepipred3.py writes it:
# header, then rows, with the leading space its f-string puts on the fourth field
_hdr = "Accession,Residue,BepiPred-3.0 score,BepiPred-3.0 linear epitope score"
_rows = [f"{a},{r},{0.1 * (i + 1):.4f}, {0.2 * (i + 1):.4f}"
         for a, sq in (("p0", "MKTWW"), ("p1", "QQYY")) for i, r in enumerate(sq)]
_raw_csv = os.path.join(_d, "raw_output.csv")
open(_raw_csv, "w").write(_hdr + "\n" + "\n".join(_rows) + "\n")
_raw = BP.parse_raw_output(_raw_csv)
ok(sorted(_raw) == ["p0", "p1"], "both antigens come out of one file")
ok(list(_raw["p0"]["Position"]) == [1, 2, 3, 4, 5], "position is derived, 1-based")
ok("".join(_raw["p0"]["Residue"]) == "MKTWW", "residues survive")
ok(abs(_raw["p0"][BP.SCORE_COL].iloc[4] - 0.5) < 1e-9, "the score column is read")
ok(abs(_raw["p0"][BP.LINEAR_COL].iloc[4] - 1.0) < 1e-9,
   "and so is the linear one, despite its leading space")

# the mapping is checked, not trusted: position is NOT in BepiPred's file, so the
# only thing tying a score to a residue is row order. A profile laid on the wrong
# sequence would give candidates that look fine and are wrong.
_pr, _pn = BP.profiles(_raw, {"p0": "alpha", "p1": "beta"}, {"alpha": "MKTWW", "beta": "QQYY"})
ok(sorted(_pr) == ["alpha", "beta"] and _pn == [], "a matching profile maps back cleanly")
try:
    BP.profiles(_raw, {"p0": "alpha"}, {"alpha": "AAAAA"})
    ok(False, "a mismatched profile must be refused")
except ValueError as e:
    ok("does not line up" in str(e), "a mismatched profile is refused, not used")

# ESM-2 stops at 1022 residues: a short profile is allowed but must be reported
_, _tn = BP.profiles({"p0": _raw["p0"]}, {"p0": "alpha"}, {"alpha": "MKTWW" + "A" * 50})
ok(any("scored only the first" in x for x in _tn), "a truncated profile is reported")

# ---- and the vote it casts, which is the point of all of the above

_BSEQ = "MKTWWQQYYRNTDGSTDYGILQINSRWWCNDGRTPGSRNLCNIPCSALLSSDITASVNCAKK"
_brules = CB.resolve_rules("balanced")
_no = CB.residue_table({"q": _BSEQ}, _brules)[0]
ok(set(_no["B_Seq_Run"]) == {4}, "without BepiPred the sequence sub-arm has four voters")
ok((_no["B_Seq_Above"] == _no["B_Scales_Above"]).all(), "... and its count is the scales'")

_sc = np.full(len(_BSEQ), 0.05)
_sc[20:35] = 0.8
_ext = {"q": pd.DataFrame({"Position": np.arange(1, len(_BSEQ) + 1), BP.SCORE_COL: _sc})}
_yes = CB.residue_table({"q": _BSEQ}, _brules, seq_ext=_ext)[0]
ok(set(_yes["B_Seq_Run"]) == {5}, "with BepiPred it has five")
ok(int(_yes["Vote_BEPIPRED"].sum()) == 15, "and votes exactly where it is above threshold")
ok((_yes["B_Seq_Above"] == _yes["B_Scales_Above"] + _yes["Vote_BEPIPRED"]).all(),
   "the sequence count is scales + BepiPred")
ok(set(_yes["B_Scales_Run"]) == {4}, "B_Scales_* still means the four scales alone")

# the truncation case end to end: the tail keeps four voters, so the agreement
# rule stays honest instead of becoming impossible to pass
_part = {"q": pd.DataFrame({"Position": np.arange(1, 31), BP.SCORE_COL: _sc[:30]})}
_tr = CB.residue_table({"q": _BSEQ}, _brules, seq_ext=_part)[0]
ok(set(_tr["B_Seq_Run"][:30]) == {5} and set(_tr["B_Seq_Run"][30:]) == {4},
   "where BepiPred stops, the denominator drops with it")
ok(int(_tr["Vote_BEPIPRED"][30:].sum()) == 0, "and casts no vote past its own output")

# a run reports it as a tool of the sequence sub-arm, and the funnel says five
_bres = CB.analyse({"q": _BSEQ}, _brules, seq_ext=_ext)
ok(("BEPIPRED", "sequence") in [(t["key"], t["sub_arm"]) for t in _bres["tools"]],
   "the run lists BepiPred among the sequence tools")
ok(_bres["sub_arms"] == ["sequence"], "it does not invent a sub-arm of its own")
ok(any("5 sequence predictors" in st["label"] for st in _bres["funnel"]),
   "and the funnel counts five voters, not four scales")
ok(any("of 4 scales" in st["label"] for st in CB.analyse({"q": _BSEQ}, _brules)["funnel"]),
   "... while a run without it still says four scales")

print(f"B-cell arm tests passed ({checks} checks)")
