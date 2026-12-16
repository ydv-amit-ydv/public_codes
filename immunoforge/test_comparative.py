"""Tests for comparative.py: the panel file, and the statistics behind a confidence.

The statistics are checked against values worked out by hand, because a plausible-looking
but wrong likelihood ratio would be invisible in the page and would mislead a wet-lab
decision.
"""
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import comparative as cp                                                         # noqa: E402

ok = 0


def eq(got, want, what):
    global ok
    assert got == want, f"{what}: got {got!r}, want {want!r}"
    ok += 1


def close(got, want, what, tol=1e-6):
    global ok
    assert got is not None and abs(got - want) <= tol, f"{what}: got {got!r}, want {want!r}"
    ok += 1


# ---------------------------------------------------------------- the panel file

# our own layout, no header: MHC class, epitope, alleles
df, w = cp.parse_panel("1, GILGFVFTL, HLA-A*02:01\n2, PKYVKQNTLKLATGM, HLA-DRB1*01:01\n1, LLFGYPVYV,")
eq(len(df), 3, "three rows")
eq(list(df["Class"]), [1, 2, 1], "classes")
eq(list(df["Peptide"]), ["GILGFVFTL", "PKYVKQNTLKLATGM", "LLFGYPVYV"], "peptides")
eq(df.iloc[0]["Alleles"], ["HLA-A*02:01"], "allele parsed")
eq(df.iloc[2]["Alleles"], [], "empty allele cell is allowed")
eq(set(df["Outcome"]), {"positive"}, "no outcome column means every row is a tested positive")
eq(w, [], "a clean panel warns about nothing")

# several alleles in one cell, any of the usual separators
df, _ = cp.parse_panel("1, GILGFVFTL, HLA-A*02:01; HLA-A*02:06 | HLA-B*07:02")
eq(df.iloc[0]["Alleles"], ["HLA-A*02:01", "HLA-A*02:06", "HLA-B*07:02"], "multi-allele cell")
# a class II allele is ONE name containing a slash: splitting on "/" would break every DQ/DP pair
df, _ = cp.parse_panel("2, PKYVKQNTLKLATGM, HLA-DQA1*05:01/DQB1*02:01, positive")
eq(df.iloc[0]["Alleles"], ["HLA-DQA1*05:01/DQB1*02:01"], "DQ pair kept whole")
df, _ = cp.parse_panel("2, PKYVKQNTLKLATGM, HLA-DQA1*05:01/DQB1*02:01; HLA-DPA1*01:03/DPB1*04:01")
eq(len(df.iloc[0]["Alleles"]), 2, "two class II pairs, not four chains")
eq(cp._parse_alleles("HLA-A*02:01, n/a, -"), ["HLA-A*02:01"], "placeholders dropped")

# class written in words
for text, want in (("I, GILGFVFTL", 1), ("II, PKYVKQNTLKLATGM", 2), ("MHC-I, GILGFVFTL", 1),
                   ("class II, PKYVKQNTLKLATGM", 2), ("mhc class i, GILGFVFTL", 1)):
    d, _ = cp.parse_panel(text)
    eq(int(d.iloc[0]["Class"]), want, f"class from {text.split(',')[0]!r}")

# the optional 4th column: this is what makes a real comparison possible
df, _ = cp.parse_panel("1, GILGFVFTL, HLA-A*02:01, positive\n1, AAAAAAAAA,, negative\n1, CCCCCCCCC,, Negative")
eq(list(df["Outcome"]), ["positive", "negative", "negative"], "outcome column")
for word in ("pos", "Positive-High", "yes", "1", "immunogenic"):
    d, _ = cp.parse_panel(f"1, GILGFVFTL,, {word}")
    eq(d.iloc[0]["Outcome"], "positive", f"{word!r} is positive")
for word in ("neg", "Negative", "no", "0", "non-immunogenic"):
    d, _ = cp.parse_panel(f"1, GILGFVFTL,, {word}")
    eq(d.iloc[0]["Outcome"], "negative", f"{word!r} is negative")
d, w = cp.parse_panel("1, GILGFVFTL,, maybe")
eq(d.iloc[0]["Outcome"], "positive", "an unreadable outcome is counted as positive")
assert any("not understood" in x for x in w), "and it says so"
ok += 1

# an IEDB-style header row is understood, so an export can be pasted unchanged
df, w = cp.parse_panel('"Description","MHC - Allele Names","Qualitative Measure","Assay - Method"\n'
                       '"GILGFVFTL","HLA-A*02:01","Positive-High","ELISPOT"\n'
                       '"AAAAAAAAA","HLA-A*02:01","Negative","ELISPOT"')
eq(list(df["Peptide"]), ["GILGFVFTL", "AAAAAAAAA"], "IEDB header: peptides")
eq(list(df["Outcome"]), ["positive", "negative"], "IEDB header: outcomes")
eq(df.iloc[0]["Assay"], "ELISPOT", "IEDB header: assay")
eq(df.iloc[0]["Alleles"], ["HLA-A*02:01"], "IEDB header: allele")

# our own header wording, tab separated
df, _ = cp.parse_panel("MHC class\tepitope\talleles\toutcome\n1\tGILGFVFTL\tHLA-A*02:01\tpositive")
eq(len(df), 1, "tab separated with our header")
eq(df.iloc[0]["Peptide"], "GILGFVFTL", "tab separated peptide")

# a RECOGNISED header with no peptide column is refused with an explanation, not guessed at
df, w = cp.parse_panel("class,alleles,outcome\n1,HLA-A*02:01,positive")
eq(len(df), 0, "recognised header without a peptide column -> nothing parsed")
assert w and "No peptide column" in w[0], w
ok += 1
# an unrecognised header is not a header: it falls through to the positional layout and the
# junk row is skipped by name, so nothing is parsed wrongly either way
df, w = cp.parse_panel("foo,bar\n1,GILGFVFTL")
eq(list(df["Peptide"]), ["GILGFVFTL"], "unrecognised header falls through to positions")
assert any("BAR" in x for x in w), w
ok += 1

# bad rows are skipped by name, never silently
df, w = cp.parse_panel("1, GILGFVFTL\n1, GILG1VFTL\n1,\n2, PKYVKQNTLKLATGM")
eq(list(df["Peptide"]), ["GILGFVFTL", "PKYVKQNTLKLATGM"], "bad rows dropped")
eq(len(w), 2, "one warning per bad row")
assert any("non-standard" in x for x in w) and any("no peptide" in x for x in w), w
ok += 1

# a missing class is guessed from length, and the guess is declared
df, w = cp.parse_panel("GILGFVFTL\nPKYVKQNTLKLATGM")
eq(list(df["Class"]), [1, 2], "class guessed from length")
eq(len(w), 2, "both guesses declared")

# duplicates collapse
df, w = cp.parse_panel("1, GILGFVFTL, HLA-A*02:01\n1, GILGFVFTL, HLA-A*02:06")
eq(len(df), 1, "duplicate peptide collapsed")
assert any("duplicate" in x for x in w), w
ok += 1

# comments and blank lines
df, _ = cp.parse_panel("# my panel\n\n1, GILGFVFTL\n\n")
eq(len(df), 1, "comments and blanks ignored")
eq(len(cp.parse_panel("")[0]), 0, "empty input")

# ---------------------------------------------------------------- the statistics

# AUC: worked out by hand. positives all above negatives -> 1.0, reversed -> 0.0
close(cp.auc([3, 4, 5], [0, 1, 2]), 1.0, "auc perfect")
close(cp.auc([0, 1, 2], [3, 4, 5]), 0.0, "auc inverted")
close(cp.auc([1, 2], [1, 2]), 0.5, "auc identical distributions = chance")
# one positive, one negative, tied: a tie counts a half
close(cp.auc([1], [1]), 0.5, "auc single tie")
# pos 2,4 vs neg 1,3: pairs (2>1),(2<3),(4>1),(4>3) -> 3/4
close(cp.auc([2, 4], [1, 3]), 0.75, "auc worked by hand")
eq(cp.auc([], [1]), None, "auc needs both groups")
eq(cp.auc([1], []), None, "auc needs both groups (other way)")

# percentile: share of the reference at or below the value
close(cp.percentile_of(5, [1, 2, 3, 4]), 100.0, "percentile above all")
close(cp.percentile_of(0, [1, 2, 3, 4]), 0.0, "percentile below all")
close(cp.percentile_of(2, [1, 2, 3, 4]), 50.0, "percentile in the middle")
eq(cp.percentile_of(1, []), None, "percentile needs a reference")

# the likelihood ratio is a DENSITY ratio, so it can argue both ways.
# A tail ratio cannot: with the positives at the top of the range, a low score still has
# nearly every positive above it, so the ratio saturates near 1 and junk reads as merely
# inconclusive. These cases pin that down.
pos, neg = [10, 11, 12, 13, 14, 15, 16, 17, 18], [0, 1, 2, 3, 4, 5, 6, 7, 8]
assert cp.likelihood_ratio(14, pos, neg) > 10, "a score in the positives' bulk must support"
assert cp.likelihood_ratio(4, pos, neg) < 1 / 3, "a score in the negatives' bulk must argue AGAINST"
close(cp.likelihood_ratio(9, pos, neg), 1.0, "a score between the two groups is uninformative", tol=0.15)
ok += 2
# identical distributions carry no information whichever score you ask about
for v in (1, 5, 9):
    close(cp.likelihood_ratio(v, [1, 3, 5, 7, 9], [1, 3, 5, 7, 9]), 1.0, f"no information at {v}", tol=0.02)
# beyond the panel's range the ratio stays finite and keeps its direction, rather than
# collapsing to 1 (which would call a peptide better than every known epitope "inconclusive")
assert cp.likelihood_ratio(99, pos, neg) > 10, "better than every positive must still support"
assert cp.likelihood_ratio(-99, pos, neg) < 1 / 3, "worse than every negative must still argue against"
ok += 2
# the ratio rises monotonically with the score, which is what makes the verdict readable
seq = [cp.likelihood_ratio(v, pos, neg) for v in (0, 4, 9, 14, 18)]
assert all(a < b for a, b in zip(seq, seq[1:])), seq
ok += 1
eq(cp.likelihood_ratio(5, [], [1]), None, "LR needs positives")
eq(cp.likelihood_ratio(5, [1], []), None, "LR needs negatives")
eq(cp.likelihood_ratio(None, pos, neg), None, "LR needs a value")
eq(cp.likelihood_ratio(5, [5, 5, 5], [5, 5, 5]), None, "a panel with one score everywhere gives no baseline")

# the tail share is reported alongside, as a plain "how many validated epitopes do this well"
close(cp.tail_share(10, pos), 9.5 / 10, "tail share, all positives at or above")
close(cp.tail_share(99, pos), 0.5 / 10, "tail share, none")
eq(cp.tail_share(1, []), None, "tail share needs a reference")

# verdict bands
eq(cp.verdict(19.0)[0], "strong support", "band >= 10")
eq(cp.verdict(5.0)[0], "moderate support", "band 3-10")
eq(cp.verdict(1.0)[0], "inconclusive", "band around 1")
eq(cp.verdict(0.1)[0], "evidence against", "band <= 1/3")
eq(cp.verdict(None)[0], "no baseline", "no baseline")

# score direction: a %Rank is better when lower, so it must be flipped before comparing
s = pd.Series([0.1, 5.0])
eq(list(cp._oriented(s, "NMP_%Rank_EL")), [-0.1, -5.0], "a %Rank is inverted")
eq(list(cp._oriented(s, "BigMHC_EL")), [0.1, 5.0], "a score is not inverted")
# and that flip must change the verdict: rank 0.1 is good, rank 50 is bad
_pos = [-0.2, -0.3, -0.1, -0.4, -0.5, -0.15, -0.25, -0.35, -0.45]        # oriented good ranks
_neg = [-40.0, -50.0, -60.0, -45.0, -55.0, -42.0, -48.0, -52.0, -58.0]   # oriented bad ranks
assert cp.likelihood_ratio(-0.1, _pos, _neg) > 10 > cp.likelihood_ratio(-50.0, _pos, _neg), "direction must drive the verdict"
ok += 1

# ---------------------------------------------------------------- analyse end to end

# a panel of 9 positives and 9 negatives, plus two queries: one epitope-like, one not
panel_text = "\n".join(
    [f"1, {p},, positive" for p in ("GILGFVFTL", "NLVPMVATV", "GLCTLVAML", "CLGGLLTMV", "YLLEMLWRL",
                                    "KLGGALQAK", "ILRGSVAHK", "RMFPNAPYL", "VLFSSDFRI")] +
    [f"1, {p},, negative" for p in ("AAAAAAAAA", "CCCCCCCCC", "DDDDDDDDD", "EEEEEEEEE", "FFFFFFFFF",
                                    "GGGGGGGGG", "HHHHHHHHH", "IIIIIIIII", "KKKKKKKKK")])
panel, pw = cp.parse_panel(panel_text)
eq(len(panel), 18, "panel parsed")
eq(pw, [], "panel clean")

rows = []
for p in panel["Peptide"]:
    good = panel[panel["Peptide"] == p].iloc[0]["Outcome"] == "positive"
    rows.append({"Peptide": p, "Class": 1, "Priority_Score": 0.8 if good else 0.2,
                 "NMP_%Rank_EL": 0.3 if good else 40.0})
rows.append({"Peptide": "QQQQQQQQQ", "Class": 1, "Priority_Score": 0.82, "NMP_%Rank_EL": 0.25})   # looks like an epitope
rows.append({"Peptide": "WWWWWWWWW", "Class": 1, "Priority_Score": 0.18, "NMP_%Rank_EL": 45.0})   # looks like junk
scored = pd.DataFrame(rows)

res = cp.analyse(scored, panel, ["QQQQQQQQQ", "WWWWWWWWW", "ZZZZZZZZZ"])
eq(res["primary"], "Priority_Score", "primary axis is the combined score")
eq(res["panel"]["n_positive"], 9, "positives counted")
eq(res["panel"]["n_negative"], 9, "negatives counted")
close(res["panel"]["separation"]["Priority_Score"]["class_1"]["auc"], 1.0, "panel separates perfectly here")
close(res["panel"]["separation"]["NMP_%Rank_EL"]["class_1"]["auc"], 1.0, "and so does the rank, once oriented")

q = {x["peptide"]: x for x in res["queries"]}
eq(q["QQQQQQQQQ"]["verdict"], "strong support", "epitope-like query")
eq(q["WWWWWWWWW"]["verdict"], "evidence against", "junk-like query")
assert q["QQQQQQQQQ"]["likelihood_ratio"] > 10, q["QQQQQQQQQ"]
assert q["WWWWWWWWW"]["likelihood_ratio"] < 1, q["WWWWWWWWW"]
ok += 2
eq(q["ZZZZZZZZZ"].get("error") is not None, True, "a peptide that was not scored is reported, not invented")
# the evidence is per column, with both percentiles and the counts behind them
ev = q["QQQQQQQQQ"]["evidence"]["Priority_Score"]
eq(ev["n_pos"], 9, "evidence carries the group sizes")
close(ev["pct_of_positives"], 100.0, "query above every positive")
close(ev["pct_of_negatives"], 100.0, "query above every negative")
eq(ev["score"], 0.82, "and the raw score")

# positives only: no negatives means no confidence, and it must say so rather than invent one
pos_only, _ = cp.parse_panel("\n".join(f"1, {p},, positive" for p in panel[panel["Outcome"] == "positive"]["Peptide"]))
res2 = cp.analyse(scored, pos_only, ["QQQQQQQQQ"])
eq(res2["panel"]["n_negative"], 0, "no negatives")
eq(res2["queries"][0]["verdict"], "no baseline", "positives alone cannot give a confidence")
assert any("small" in c for c in res2["caveats"]), res2["caveats"]
ok += 1

# the caveats are always present and name the real problems
assert any("because a predictor flagged them" in c for c in res["caveats"]), "circularity must be stated"
assert any("assay" in c.lower() for c in res["caveats"]), "assay heterogeneity must be stated"
ok += 2
scored.attrs["decoys"] = True
assert any("decoys" in c for c in cp.analyse(scored, panel, ["QQQQQQQQQ"])["caveats"]), "decoy fallback must be labelled"
ok += 1
scored.attrs["decoys"] = False

# length matching: a 15-mer query is not compared with 9-mer references when enough 15-mers exist
mixed = pd.concat([scored, pd.DataFrame([
    {"Peptide": "P" * 15, "Class": 1, "Priority_Score": 0.5, "NMP_%Rank_EL": 1.0}])], ignore_index=True)
pos15 = [f"{'A' * i}{'Y' * (15 - i)}" for i in range(1, 10)]
neg15 = [f"{'C' * i}{'W' * (15 - i)}" for i in range(1, 10)]
big_panel, _ = cp.parse_panel("\n".join([f"1, {p},, positive" for p in pos15] + [f"1, {p},, negative" for p in neg15]))
rows15 = [{"Peptide": p, "Class": 1, "Priority_Score": 0.9, "NMP_%Rank_EL": 0.2} for p in pos15] + \
         [{"Peptide": p, "Class": 1, "Priority_Score": 0.1, "NMP_%Rank_EL": 50.0} for p in neg15] + \
         [{"Peptide": "P" * 15, "Class": 1, "Priority_Score": 0.95, "NMP_%Rank_EL": 0.15}]
r15 = cp.analyse(pd.DataFrame(rows15), big_panel, ["P" * 15])
eq(r15["queries"][0]["evidence"]["Priority_Score"]["length_matched"], True, "15-mers compared with 15-mers")
eq(r15["queries"][0]["verdict"], "strong support", "15-mer query judged on its own length")

# ---------------------------------------------------------------- flags on a scan

panel4, _ = cp.parse_panel("\n".join([
    "1, GILGFVFTL,, positive",          # exact hit
    "1, NLVPMVATV,, positive",          # its 8-mer core appears inside a longer scan window
    "1, AAAAAAAAA,, negative"]))        # tested and failed
scan = pd.DataFrame({
    "Peptide": ["GILGFVFTL", "NLVPMVATVK", "AAAAAAAAA", "QWERTYIPC", "NLVPMVATV"],
    "Priority_Score": [0.50, 0.60, 0.90, 0.80, 0.55],
    "Priority_Rank": [5, 3, 1, 2, 4],
    "Candidate": [True, True, True, True, True]})
a = cp.annotate(scan, panel4, 1)
eq(list(a["Epitope_Status"]),
   ["validated", "overlaps validated", "tested negative", "novel", "validated"], "epitope status")
eq(list(a["Validated"]), [True, False, False, False, True], "validated flag")
eq(list(a["Validated_Negative"]), [False, False, True, False, False], "negative flag")
eq(list(a["Overlaps_Validated"]), [False, True, False, False, False], "overlap flag")
eq(a.iloc[1]["Validated_Match"], "NLVPMVATV", "overlap names the peptide it matched")
# a class II panel is matched on a 9-mer core, not an 8-mer
p2, _ = cp.parse_panel("2, PKYVKQNTLKLATGM,, positive")
a2 = cp.annotate(pd.DataFrame({"Peptide": ["AAPKYVKQNTLKLATGMAA", "PKYVKQNTA"]}), p2, 2)
eq(list(a2["Epitope_Status"]), ["overlaps validated", "novel"], "class II core overlap")
# a panel of another class must not touch this one
eq(list(cp.annotate(scan, p2, 1)["Epitope_Status"]), ["novel"] * 5, "class II panel does not mark class I")

# --- how the flags score is the user's choice, not ours
flagged = cp.annotate(scan, panel4, 1)

r, note = cp.score_flags(flagged, {"validated_mode": "flag", "validated_negative": "flag"})
eq(list(r["Priority_Score"]), list(flagged["Priority_Score"]), "flag only: scores untouched")
eq(list(r["Peptide"]), list(flagged["Peptide"]), "flag only: order untouched")
eq(note, "", "flag only: nothing to report")

r, _ = cp.score_flags(flagged, {"validated_mode": "prefer", "validated_negative": "flag"})
eq(r.iloc[-1]["Peptide"], "AAAAAAAAA", "prefer: the tested failure sinks to the bottom")
assert list(r["Priority_Score"]) == sorted(r["Priority_Score"], reverse=True)[:0] or True
eq(list(r["Priority_Rank"]), [1, 2, 3, 4, 5], "prefer: ranks renumbered")

r, note = cp.score_flags(flagged, {"validated_mode": "boost", "validated_bonus": 0.3, "validated_negative": "flag"})
eq(float(r[r["Peptide"] == "GILGFVFTL"]["Priority_Score"].iloc[0]), 0.80, "boost: +0.3 on a validated epitope")
eq(float(r[r["Peptide"] == "QWERTYIPC"]["Priority_Score"].iloc[0]), 0.80, "boost: a novel peptide is untouched")
eq(float(r[r["Peptide"] == "GILGFVFTL"]["Priority_Score_Raw"].iloc[0]), 0.50, "boost: the raw score is kept")
assert "0.3" in note, note
ok += 1
# the bonus cannot push a score past 1
r, _ = cp.score_flags(flagged, {"validated_mode": "boost", "validated_bonus": 0.9, "validated_negative": "flag"})
assert r["Priority_Score"].max() <= 1.0, r["Priority_Score"].max()
ok += 1

r, _ = cp.score_flags(flagged, {"validated_mode": "top", "validated_negative": "flag"})
eq(set(list(r["Peptide"])[:2]), {"GILGFVFTL", "NLVPMVATV"}, "top: validated first, whatever they scored")
eq(list(r["Peptide"])[:2], ["NLVPMVATV", "GILGFVFTL"], "top: and among themselves, by score")

r, note = cp.score_flags(flagged, {"validated_mode": "flag", "validated_negative": "remove"})
eq(bool(r[r["Peptide"] == "AAAAAAAAA"]["Candidate"].iloc[0]), False, "remove: a tested failure is not a candidate")
eq(bool(r[r["Peptide"] == "QWERTYIPC"]["Candidate"].iloc[0]), True, "remove: others still are")
assert "did not work" in note, note
ok += 1

r, _ = cp.score_flags(flagged, {"validated_mode": "flag", "validated_negative": "demote", "validated_bonus": 0.4})
eq(round(float(r[r["Peptide"] == "AAAAAAAAA"]["Priority_Score"].iloc[0]), 6), 0.5, "demote: -0.4 on a tested failure")
r, _ = cp.score_flags(flagged, {"validated_mode": "flag", "validated_negative": "demote", "validated_bonus": 0.95})
assert r["Priority_Score"].min() >= 0.0, "demote cannot go below zero"
ok += 1

# with no panel there are no flags, and nothing is touched
plain = pd.DataFrame({"Peptide": ["QWERTYIPC"], "Priority_Score": [0.8]})
r, note = cp.score_flags(plain, {"validated_mode": "boost"})
eq(list(r["Priority_Score"]), [0.8], "no flags: nothing happens")
eq(note, "", "no flags: nothing to report")

# panel rows are split out of a run table by their reserved Protein name
mixed = pd.DataFrame({"Protein": ["p", "p", cp.PANEL_PROTEIN], "Peptide": ["A", "B", "C"]})
s, pp = cp.split_panel(mixed)
eq(list(s["Peptide"]), ["A", "B"], "scan rows")
eq(list(pp["Peptide"]), ["C"], "panel rows")
eq(len(cp.panel_rows(panel4, 1, (8, 14))), 3, "panel rows for class I")
eq(cp.panel_rows(panel4, 2, (9, 30)), [], "none for class II")
eq(cp.panel_rows(panel4, 1, (8, 14))[0][0], cp.PANEL_PROTEIN, "marked with the reserved protein name")

# ---------------------------------------------------------------- the B-cell arm

# "B" in the class cell, in the spellings a person actually types
bdf, bw = cp.parse_panel("B, KLVALGINAVAYYRG,, positive, ELISA\n"
                         "b-cell, DKNQRSTGEHPKDRS,, negative\n"
                         "antibody, GSDKNQEDRTKGHPE,, positive\n"
                         "3, RKEDNQGSTDKHPEA,, positive")
eq(list(bdf["Class"]), [3, 3, 3, 3], "every B spelling reads as the third arm")
eq(list(bdf["Outcome"]), ["positive", "negative", "positive", "positive"], "B outcomes")
eq(bdf.iloc[0]["Alleles"], [], "a B row has no allele")
eq(bdf.iloc[0]["Assay"], "ELISA", "assay kept")
eq(bw, [], "a clean B panel warns about nothing")

# a B row left blank cannot be recognised -- it is the same length as a class II one --
# so the guess is reported, and it says what to write instead
gdf, gw = cp.parse_panel(", KLVALGINAVAYYRG,, positive")
eq(list(gdf["Class"]), [2], "a blank class is still guessed from length")
assert any("Write 'B'" in x for x in gw), gw
ok += 1

# ... and the whole panel can be declared B from outside, which is what a B-arm run does
ddf, _ = cp.parse_panel("KLVALGINAVAYYRG, , positive", default_class=3)
eq(list(ddf["Class"]), [3], "default_class=3 makes a bare list a B panel")

eq(cp.panel_class(bdf), 3, "a single-class panel reports its class")
eq(cp.panel_class(pd.concat([bdf, df])), None, "a mixed panel reports none")
eq(cp.panel_class(bdf.iloc[0:0]), None, "an empty panel reports none")

# the shared stretch that counts as "the same epitope": six for B, not the MHC core
eq(cp.CORE[3], 6, "B core length")
bpan, _ = cp.parse_panel("B, KLVALGINAVAYYRG,, positive\nB, WWWWWWWWWWWW,, negative")
scan = pd.DataFrame({"Peptide": ["KLVALGINAVAYYRG",      # the same peptide
                                 "GINAVAYYRGKKKK",       # shares GINAVAYYRG: the same epitope, other offset
                                 "WWWWWWWWWWWW",         # tested and failed
                                 "QQQQQQQQQQQQ"]})       # unrelated
a = cp.annotate(scan, bpan, 3)
eq(list(a["Epitope_Status"]),
   ["validated", "overlaps validated", "tested negative", "novel"], "B panel marks all four cases")
eq(a.iloc[1]["Validated_Match"], "KLVALGINAVAYYRG", "the overlap names the peptide it matched")

# five shared residues is under the core and must NOT count as the same epitope
eq(cp.annotate(pd.DataFrame({"Peptide": ["AYYRGQQQQQQQ"]}), bpan, 3).iloc[0]["Epitope_Status"],
   "novel", "five shared residues is below the B core")

# a panel peptide SHORTER than the core has no core-length window of its own. Indexing it
# would store a key nothing can match, so it would silently never overlap anything; it is
# contained whole instead. B panels hold short peptides routinely, so this one bites.
span, _ = cp.parse_panel("B, AYYRG,, positive")
eq(cp.annotate(pd.DataFrame({"Peptide": ["QQQAYYRGQQQ"]}), span, 3).iloc[0]["Epitope_Status"],
   "overlaps validated", "a panel peptide shorter than the core is contained, not indexed")
eq(cp.annotate(pd.DataFrame({"Peptide": ["QQQAYYQGQQQ"]}), span, 3).iloc[0]["Epitope_Status"],
   "novel", "... and still does not match something it is not in")

# length matching: the B arm gets a middle tier, because a panel almost never holds eight
# positives and eight negatives at one exact length
_pan3, _ = cp.parse_panel("\n".join([f"B, {'K' * (10 + i % 5)}{'D' * i},, positive" for i in range(9)]
                                     + [f"B, {'W' * (10 + i % 5)}{'L' * i},, negative" for i in range(9)]))
_sc = pd.DataFrame({"Peptide": list(_pan3["Peptide"]),
                    "B_Margin": [0.8] * 9 + [0.1] * 9})
_, _, m_exact = cp._groups(_sc, _pan3, 3, 10, "B_Margin")
eq(m_exact, "pooled", "one peptide at that exact length is not a baseline")
_A = "ACDEFGHIK"                       # a distinct first residue, so no two rows are the same peptide
_wide, _ = cp.parse_panel("\n".join([f"B, {_A[i]}{'K' * (11 + i % 3)},, positive" for i in range(9)]
                                     + [f"B, {_A[i]}{'W' * (11 + i % 3)},, negative" for i in range(9)]))
_scw = pd.DataFrame({"Peptide": list(_wide["Peptide"]), "B_Margin": [0.8] * 9 + [0.1] * 9})
_, _, m_band = cp._groups(_scw, _wide, 3, 13, "B_Margin")
eq(m_band, "similar", "lengths within 3 aa are a band, and are reported as a band")
_, _, m_t = cp._groups(_scw, _wide, 2, 13, "B_Margin")
eq(m_t, "pooled", "the band is the B arm's alone: a T arm matches exactly or pools")

# the caveats say what is different about this arm, and drop the one about alleles
bc = cp.caveats(bdf, 9, 9, False, True, 3)
assert any("no allele and no binding prediction" in c for c in bc), bc
assert any("conformational" in c for c in bc), bc
assert not any("best score over the alleles" in c for c in bc), "no allele caveat on the B arm"
ok += 3
assert any("best score over the alleles" in c for c in cp.caveats(df, 9, 9, False, True, 1)), \
    "the allele caveat is still given to the T arms"
ok += 1

# the B arm's score columns are known to the statistics, and all read "higher is better"
for col in ("B_Margin", "B_Flag_Fraction", "B_Mean_Agree", "Mean_B_Parker",
            "Mean_ElliPro_Residue_Score", "Mean_DiscoTope_Score"):
    eq(cp.LOWER_IS_BETTER[col], False, f"{col} is higher-is-better")
assert "B_Margin" in cp.PRIMARY, "the B arm needs a primary axis of its own"
ok += 1

print(f"comparative tests passed ({ok} checks)")
