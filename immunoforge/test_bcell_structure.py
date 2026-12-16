"""Tests for the B arm's structure sub-arm: acquisition, alignment, adapters, merge.

Offline by design. Every network call, the JVM and torch are out of scope here:
the parsers are tested against fixtures written from real ElliPro and DiscoTope
output, and the alignment against synthetic structures. A test that needs the
network would not run in CI and would stop being run at all.

What is deliberately pinned:

  * the CRC64 polynomial, against UniProt's own published checksum. Three
    polynomials are in common use under the name "CRC64" and only one of them
    reproduces UniProt's value; getting it wrong silently sends every structure
    lookup to the wrong entry or to none.
  * ElliPro's unquoted ``Residues`` field and its two-tables-one-file layout.
  * that the pLDDT gate withholds votes in low-confidence regions and does
    nothing at all in confident ones.
  * that a structure of the wrong protein is refused rather than scored.
"""

import os
import sys
import tempfile

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import bcell_structure as bs            # noqa: E402
import bcell_struct_predictors as bp    # noqa: E402
import consensus_b as cb                # noqa: E402

CHECKS = 0


def check(cond, msg):
    global CHECKS
    CHECKS += 1
    if not cond:
        print(f"FAIL: {msg}")
        sys.exit(1)


def eq(a, b, msg):
    check(a == b, f"{msg}: {a!r} != {b!r}")


# UniProt P01308 (INS_HUMAN) and its published CRC64.
INS = ("MALWMRLLPLLALLALWGPDPAAAFVNQHLCGSHLVEALYLVCGERGFFYTPKTRREAEDLQVGQ"
       "VELGGGPGAGSLQPLALEGSLQKRGIVEQCCTSICSLYQLENYCN")
INS_CRC64 = "C2C3B23B85E520E5"


# --------------------------------------------------------------- checksum

def test_crc64():
    eq(bs.crc64(INS), INS_CRC64, "UniProt's published CRC64 for P01308")
    eq(bs.crc64(""), "0000000000000000", "empty sequence")
    # Whitespace and case must not change the checksum, or a pasted sequence
    # and the same sequence with a trailing newline would look like different
    # proteins.
    eq(bs.crc64(INS), bs.crc64(INS.lower()), "case-insensitive")
    eq(bs.crc64(INS), bs.crc64("  " + INS + "\n"), "whitespace-insensitive")
    check(bs.crc64(INS) != bs.crc64(INS[:-1]), "one residue changes the checksum")


def test_accession_shapes():
    for good in ("P01308", "Q6YK33", "A0A0B4J2D5", "P00698"):
        check(bs.looks_like_accession(good), f"{good} is an accession")
    for bad in ("NOTANACC", "ACDEF", "", "12345", "P0130"):
        check(not bs.looks_like_accession(bad), f"{bad} is not an accession")
    eq(bs.accession_from_fasta_header(">sp|P01308|INS_HUMAN Insulin"), "P01308", "sp header")
    eq(bs.accession_from_fasta_header(">tr|I3WAC9|I3WAC9_HUMAN"), "I3WAC9", "tr header")
    eq(bs.accession_from_fasta_header(">my own protein"), "", "no accession in header")


def test_reviewed_flag():
    # "unreviewed" contains "reviewed"; a naive substring test gets this wrong
    # and the reviewed-first ordering silently stops working.
    check(bs._is_reviewed("UniProtKB reviewed (Swiss-Prot)"), "Swiss-Prot is reviewed")
    check(not bs._is_reviewed("UniProtKB unreviewed (TrEMBL)"), "TrEMBL is not reviewed")
    check(not bs._is_reviewed(""), "empty entryType is not reviewed")


# ------------------------------------------------------------ PDB parsing

def make_pdb(seq, *, chain="A", start=1, plddt=None, het=False):
    """Minimal but valid PDB: N, CA, C per residue, B-factor column populated."""
    three = {v: k for k, v in bs.THREE_TO_ONE.items() if len(k) == 3}
    three.update({"A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS",
                  "Q": "GLN", "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE",
                  "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE", "P": "PRO",
                  "S": "SER", "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL"})
    lines = []
    n = 1
    for i, aa in enumerate(seq):
        b = 50.0 if plddt is None else float(plddt[i])
        for atom, x in (("N", 0.0), ("CA", 1.5), ("C", 3.0)):
            rec = "HETATM" if het else "ATOM  "
            lines.append(
                # Columns matter: 13-16 atom, 17 altLoc, 18-20 resname,
                # 22 chain, 23-26 resseq, 61-66 B-factor.
                f"{rec}{n:5d} {atom:<4s} {three[aa]:>3s} {chain}{start+i:4d}    "
                f"{x:8.3f}{0.0:8.3f}{float(i):8.3f}{1.0:6.2f}{b:6.2f}"
            )
            n += 1
    lines.append("END")
    return "\n".join(lines) + "\n"


def write_tmp(text, suffix=".pdb"):
    fd, path = tempfile.mkstemp(suffix=suffix)
    with os.fdopen(fd, "w") as fh:
        fh.write(text)
    return path


def test_pdb_parse():
    seq = "ACDEFGHIKLMNPQRSTVWY"
    # Two decimals: that is all the PDB B-factor field holds, so a fixture
    # with more precision cannot round-trip and would be testing the format,
    # not the parser.
    plddt = [round(v, 2) for v in np.linspace(30, 95, len(seq))]
    path = write_tmp(make_pdb(seq, plddt=plddt))
    st = bs.parse_structure(path)
    eq(st.chain_ids, ["A"], "one chain")
    eq(st.chains["A"].sequence, seq, "sequence round-trips through the PDB")
    eq(len(st.chains["A"]), len(seq), "residue count")
    arr = st.plddt_array("A")
    check(np.allclose(arr, plddt), "B-factor column read as pLDDT")
    check(st.is_predicted, "0-100 B-factors with a high mean look predicted")
    # Residue-level mean is over the residue's own atoms only.
    eq(st.chains["A"].residues[0].n_atoms, 3, "three atoms per residue")
    os.unlink(path)


def test_plddt_bands():
    eq(bs.plddt_band(95.0), "very high", "95 is very high")
    eq(bs.plddt_band(75.0), "confident", "75 is confident")
    eq(bs.plddt_band(55.0), "low", "55 is low")
    eq(bs.plddt_band(44.9), "very low", "44.9 is very low")
    eq(bs.plddt_band(float("nan")), "unknown", "NaN has no band")
    check(bs.PLDDT_FLOOR == 50.0, "the floor is AlphaFold's own 'do not interpret' line")


def test_nonstandard_residues_skipped():
    # Waters and ligands must not become residues; MSE must survive as M.
    seq = "ACDEF"
    body = make_pdb(seq)
    extra = ("HETATM  999  O   HOH A 500       0.000   0.000   0.000  1.00 30.00\n"
             "HETATM 1000 FE    FE A 501       0.000   0.000   0.000  1.00 30.00\n")
    path = write_tmp(body.replace("END", extra + "END"))
    st = bs.parse_structure(path)
    eq(st.chains["A"].sequence, seq, "water and iron are not residues")
    os.unlink(path)


# -------------------------------------------------------------- alignment

def align_of(seq_struct, seq_query, **kw):
    path = write_tmp(make_pdb(seq_struct, **kw))
    st = bs.parse_structure(path)
    al = bs.align_chain(st.chains[list(st.chains)[0]], seq_query)
    os.unlink(path)
    return al


def test_alignment_identical():
    al = align_of(INS, INS)
    eq(al.identity, 1.0, "identical sequences are 100% identical")
    eq(al.offset_uniform, 0, "no offset")
    eq(al.n_unmapped, 0, "nothing unmapped")
    check(al.ok, "identical chain is usable")
    check(np.array_equal(al.pos, np.arange(1, len(INS) + 1)), "positions are 1..n")


def test_alignment_mature_chain():
    """The case that matters most: a cleaved signal peptide.

    The structure is the full precursor, the user pastes the mature chain.
    Identity within the overlap is perfect and only the *structure* coverage is
    low, so this must be accepted with an offset -- not refused. Defining
    identity as matched/len(chain) refuses it, which is wrong.
    """
    al = align_of(INS, INS[24:])
    eq(al.identity, 1.0, "mature chain agrees perfectly where it overlaps")
    eq(al.offset_uniform, -24, "constant offset of -24")
    eq(al.n_unmapped, 24, "the signal peptide maps nowhere")
    eq(al.seq_coverage, 1.0, "the whole pasted sequence is covered")
    check(al.struct_coverage < 0.8, "most but not all of the structure is used")
    check(al.ok, "a mature chain is usable")
    # And the mapping must be right, not merely present.
    eq(int(al.pos[24]), 1, "structure residue 25 is sequence position 1")


def test_alignment_point_mutation():
    mut = INS[:50] + "W" + INS[51:]
    al = align_of(INS, mut)
    eq(al.n_mismatched, 1, "one substitution")
    eq(int(al.pos[50]), 51, "the substituted residue still maps, unambiguously")
    check(al.ok, "a point mutant is usable")
    check(al.identity < 1.0, "identity reflects the mismatch")


def test_alignment_internal_deletion():
    """An indel leaves residues unmapped rather than shifted.

    This is the failure that produces plausible-looking wrong answers: shift a
    loop by six residues and every epitope downstream is reported at the wrong
    position with no sign that anything went wrong.
    """
    al = align_of(INS, INS[:60] + INS[66:])
    eq(al.n_unmapped, 6, "the deleted loop maps nowhere")
    check(al.offset_uniform is None, "an indel means there is no single offset")
    check(al.ok, "a deletion is still usable")
    mapped = al.pos[al.pos > 0]
    check(np.all(np.diff(mapped) > 0), "mapped positions stay monotonic")


def test_alignment_refuses_wrong_protein():
    al = align_of(INS, "MKTIIALSYIFCLVFADYKDDDDKGGSGGSHHHHHHWWWWWWQQQQQQ" * 3)
    check(not al.ok, "an unrelated protein is refused")
    check("corresponds" in al.reason or "identity" in al.reason, "the refusal says why")

    rev = align_of(INS, INS[::-1])
    check(not rev.ok, "a reversed sequence is refused")


def test_best_chain_picks_the_antigen():
    """A complex: the antigen and an unrelated partner. Only the antigen scores."""
    partner = "WWWWWWQQQQQQYYYYYYMMMMMMKKKKKKDDDDDD"
    text = make_pdb(INS, chain="A") + make_pdb(partner, chain="B")
    path = write_tmp(text.replace("END\n", "", 1))
    st = bs.parse_structure(path)
    eq(sorted(st.chain_ids), ["A", "B"], "two chains parsed")
    cid, al, alls = bs.best_chain(st, INS)
    eq(cid, "A", "the antigen's chain is chosen")
    eq(len(alls), 2, "both chains were assessed")
    check(not [a for a in alls if a.chain_id == "B"][0].ok, "the partner chain is rejected")
    os.unlink(path)


def test_residue_frame_drops_unmapped():
    path = write_tmp(make_pdb(INS, plddt=[80.0] * len(INS)))
    st = bs.parse_structure(path)
    seq = INS[24:]
    al = bs.align_chain(st.chains["A"], seq)
    df = bs.residue_frame(st, "A", al)
    eq(len(df), len(seq), "only mapped residues appear")
    eq(int(df["Position"].min()), 1, "positions are sequence positions")
    eq(int(df["Position"].max()), len(seq), "and run to the sequence length")
    eq(df["Struct_Resnum"].min(), 25, "structure numbering is carried alongside")
    check((df["Struct_Residue"].str.cat() == seq), "residue letters match the sequence")
    os.unlink(path)


def test_confidence_summary():
    n = 100
    plddt = [20.0] * 50 + [95.0] * 50
    path = write_tmp(make_pdb("A" * n, plddt=plddt))
    st = bs.parse_structure(path)
    al = bs.align_chain(st.chains["A"], "A" * n)
    conf = bs.confidence_summary(bs.residue_frame(st, "A", al))
    eq(conf["n"], n, "all residues counted")
    check(abs(conf["frac_very_low"] - 0.5) < 1e-9, "half the model is very low")
    check(abs(conf["frac_good"] - 0.5) < 1e-9, "half is confident")
    os.unlink(path)


# ----------------------------------------------------- ElliPro parsing

#: Written from a real ElliPro 1.0 run. Two tables, one file, different
#: headers, blank line between them, and the Residues field unquoted.
ELLIPRO_EPITOPES = """No.,Structure,Chain,Start Position,End Position,Peptide,Number of Residues,Score,Type
1,ins,A,45,83,ERGFFYTPKTRREAEDLQVGQVELGGGPGAGSLQPLALE,39,0.713,Linear
2,ins,A,23,30,AAFVNQHL,8,0.52,Linear

No.,Structure,Residues,Number of Residues,Score,Type
1,ins,A:A2, A:L3, A:W4, A:M5,4,0.868,Discontinous
2,ins,A:Y50, A:T51, A:P52, A:K53, A:T54, A:R55, A:R56, A:E57,8,0.76,Discontinous
"""

ELLIPRO_TABLE = """No.,Chain ID,Residue Number,Residue Name,Score
1,A,1,MET,0.991
2,A,2,ALA,0.909
3,A,3,LEU,0.836
"""


def test_ellipro_epitope_parsing():
    path = write_tmp(ELLIPRO_EPITOPES, ".csv")
    lin, dis = bp.parse_ellipro_epitopes(path)
    eq(len(lin), 2, "two linear epitopes")
    eq(int(lin.iloc[0]["Start"]), 45, "first linear starts at 45")
    eq(int(lin.iloc[0]["End"]), 83, "and ends at 83")
    eq(float(lin.iloc[0]["ElliPro_Score"]), 0.713, "its score")
    check("Linear" not in str(dis.get("Type", "")), "the two tables did not bleed together")

    eq(len(dis), 2, "two discontinuous patches")
    # The unquoted residue list is the whole point.
    first = dis.iloc[0]["Residues"]
    eq(len(first), 4, "four residues parsed out of the unquoted field")
    eq(first[0], ("A", 2, "A", ""), "chain, number and one-letter code")
    eq(int(dis.iloc[0]["Declared_Length"]), 4, "declared length kept for comparison")
    eq(float(dis.iloc[1]["ElliPro_Score"]), 0.76, "second patch score read from the tail")
    eq(len(dis.iloc[1]["Residues"]), 8, "eight residues in the second patch")
    os.unlink(path)


def test_ellipro_table_parsing():
    path = write_tmp(ELLIPRO_TABLE, ".csv")
    df = bp.parse_ellipro_table(path)
    eq(len(df), 3, "three residues")
    eq(list(df.columns), ["Struct_Chain", "Struct_Resnum", "Struct_Resname",
                          "ElliPro_Residue_Score"], "normalised column names")
    eq(float(df.iloc[0]["ElliPro_Residue_Score"]), 0.991, "first score")
    os.unlink(path)


def test_ellipro_table_rejects_wrong_columns():
    path = write_tmp("a,b,c\n1,2,3\n", ".csv")
    try:
        bp.parse_ellipro_table(path)
    except RuntimeError as exc:
        check("lacks" in str(exc), "a wrong table says what is missing")
    else:
        check(False, "a table with the wrong columns must not parse silently")
    os.unlink(path)


def test_missing_output_is_empty_not_fatal():
    lin, dis = bp.parse_ellipro_epitopes("/nonexistent/epitopes.csv")
    check(lin.empty and dis.empty, "missing output gives empty frames")
    check("Start" in lin.columns, "and still carries its columns")


# ------------------------------------------------- DiscoTope normalising

def test_discotope_prefers_calibrated_score():
    raw = pd.DataFrame({
        "pdb": ["x_A"] * 3, "unit_id": ["x_A"] * 3, "res_id": [1, 2, 3],
        "residue": list("ACD"),
        "DiscoTope-3.0_score": [0.1, 0.5, 0.9],
        "calibrated_score": [0.2, 1.1, 2.4],
        "epitope": [False, True, True],
        "rsa": [0.1, 0.5, 0.9], "pLDDTs": [90.0, 80.0, 70.0],
        "alphafold_struc_flag": [1, 1, 1],
    })
    df, col = bp.normalise_discotope(raw)
    eq(col, "calibrated_score", "the calibrated score is preferred")
    check(np.allclose(df["DiscoTope_Score"], [0.2, 1.1, 2.4]), "calibrated values used")
    check(np.allclose(df["DiscoTope_Raw"], [0.1, 0.5, 0.9]), "raw kept alongside")
    eq(list(df["Struct_Chain"]), ["A"] * 3, "chain recovered from the unit id")
    eq(int(df["DiscoTope_Epitope"].sum()), 2, "DiscoTope's own epitope calls carried")
    check(np.allclose(df["DT_pLDDT"], [90.0, 80.0, 70.0]), "pLDDT carried")


def test_discotope_falls_back_to_raw():
    """Builds that write no calibrated score must still be usable.

    The examples shipped with DiscoTope have only the raw column, and
    --no_calibrated_normalization leaves it NaN. Refusing those outright would
    make the adapter brittle for no gain; the score column that was used is
    reported instead, because the two are not on the same scale.
    """
    raw = pd.DataFrame({
        "unit_id": ["x_A"] * 2, "res_id": [1, 2], "residue": list("AC"),
        "DiscoTope-3.0_score": [0.1, 0.9], "rsa": [0.1, 0.9],
    })
    df, col = bp.normalise_discotope(raw)
    eq(col, "DiscoTope-3.0_score", "falls back to the raw score")
    check(np.allclose(df["DiscoTope_Score"], [0.1, 0.9]), "raw values used as the score")

    nan_cal = raw.assign(calibrated_score=[np.nan, np.nan])
    _, col2 = bp.normalise_discotope(nan_cal)
    eq(col2, "DiscoTope-3.0_score", "an all-NaN calibrated column is not used")


def test_discotope_rejects_unscored_output():
    raw = pd.DataFrame({"unit_id": ["x_A"], "res_id": [1], "residue": ["A"]})
    try:
        bp.normalise_discotope(raw)
    except RuntimeError as exc:
        check("neither" in str(exc), "says both score columns are missing")
    else:
        check(False, "output with no score column must not pass")


# ------------------------------------------------------- tool availability

def test_availability_degrades_cleanly():
    """Absent tools report, they do not raise.

    A public installation will usually have neither of these, and the B arm
    still works from sequence alone. Any of these raising would take the whole
    run down with it.
    """
    st = bp.locate_ellipro("/nonexistent/ElliPro.jar")
    check(not st.available, "a missing jar is reported, not raised")
    check("/nonexistent/ElliPro.jar" in st.reason, "the reason names the path")

    dt = bp.locate_discotope("/nonexistent/discotope")
    check(not dt.available, "a missing checkout is reported")
    check("DISCOTOPE3_DIR" in dt.reason, "the reason says how to fix it")

    avail = bp.availability(jar="/nonexistent/x.jar", discotope_dir="/nonexistent/y")
    eq(sorted(avail), ["discotope", "ellipro", "epicmp"], "all three reported")
    for name, status in avail.items():
        check(isinstance(status.reason, str), f"{name} carries a reason string")


# --------------------------------------------------------------- the merge

def struct_frame(seq, *, plddt, ellipro=None, discotope=None, epitope=None):
    """Build a structure frame directly, without needing Java or torch."""
    n = len(seq)
    d = {
        "Position": np.arange(1, n + 1),
        "Struct_Residue": list(seq),
        "Struct_Chain": ["A"] * n,
        "Struct_Resnum": np.arange(1, n + 1),
        "pLDDT": np.array(plddt, float),
        "pLDDT_Band": [bs.plddt_band(v) for v in plddt],
        "Low_Confidence": np.array(plddt, float) < bs.PLDDT_FLOOR,
    }
    if ellipro is not None:
        d["ElliPro_Residue_Score"] = np.array(ellipro, float)
    if discotope is not None:
        d["DiscoTope_Score"] = np.array(discotope, float)
    if epitope is not None:
        d["DiscoTope_Epitope"] = np.array(epitope, bool)
    return pd.DataFrame(d)


SEQ40 = "ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWY"


def test_sequence_only_run_is_unchanged():
    """The structure sub-arm must cost nothing when there is no structure.

    Every existing two-arm and sequence-only run has to produce exactly what it
    did before, or this change is a regression dressed as a feature.
    """
    rules = cb.resolve_rules("balanced")
    res, _ = cb.residue_table({"p": SEQ40}, rules)
    eq(int(res["B_Struct_Run"].max()), 0, "no structure predictors ran")
    eq(int(res["B_Struct_Flagged"].sum()), 0, "nothing flagged by structure")
    eq(int(res["B_Concordant"].sum()), 0, "concordance needs both sub-arms")
    check(res["B_Flagged"].equals(res["B_Seq_Flagged"]),
          "with no structure, the combined flag is the sequence flag")


def test_structure_votes_and_thresholds():
    n = len(SEQ40)
    ep = np.full(n, 0.2); ep[5:15] = 0.9              # above ElliPro's 0.5
    dt = np.full(n, 0.1); dt[10:20] = 2.0             # above DiscoTope's 0.90
    sf = struct_frame(SEQ40, plddt=[95.0] * n, ellipro=ep, discotope=dt)

    rules = cb.resolve_rules("balanced", {"b_struct_min_agree": "any"})
    res, _ = cb.residue_table({"p": SEQ40}, rules, struct={"p": sf})
    eq(int(res["Vote_ELLIPRO"].sum()), 10, "ElliPro votes where it is above 0.5")
    eq(int(res["Vote_DISCOTOPE"].sum()), 10, "DiscoTope votes where it is above 0.90")
    eq(int(res["B_Struct_Run"].max()), 2, "both predictors ran")
    eq(int(res["B_Struct_Flagged"].sum()), 15, "'any' takes the union of the two")

    strict = cb.resolve_rules("balanced", {"b_struct_min_agree": "all"})
    res2, _ = cb.residue_table({"p": SEQ40}, strict, struct={"p": sf})
    eq(int(res2["B_Struct_Flagged"].sum()), 5, "'all' takes only the overlap")


def test_discotope_own_call_is_preferred():
    """Where DiscoTope states an epitope call, that call is used."""
    n = len(SEQ40)
    dt = np.full(n, 5.0)                       # all far above any threshold
    calls = np.zeros(n, bool); calls[0:3] = True
    sf = struct_frame(SEQ40, plddt=[95.0] * n, discotope=dt, epitope=calls)
    rules = cb.resolve_rules("balanced")
    res, _ = cb.residue_table({"p": SEQ40}, rules, struct={"p": sf})
    eq(int(res["Vote_DISCOTOPE"].sum()), 3,
       "DiscoTope's own call wins over re-thresholding its score")


def test_plddt_gate_withholds_low_confidence_votes():
    """The gate exists because of a measured failure, not a hypothetical one.

    On the real AlphaFold model of human proinsulin, ElliPro's top-scoring
    linear epitope had 36 of 39 residues below pLDDT 50. Surface-geometry
    predictors score protrusion and a low-confidence region is drawn as an
    extended loop, so it protrudes for a reason that is not biology.
    """
    n = len(SEQ40)
    ep = np.full(n, 0.9)                        # everything "protrudes"
    plddt = [95.0] * 20 + [30.0] * 20           # half the model is guesswork
    sf = struct_frame(SEQ40, plddt=plddt, ellipro=ep)

    gated = cb.resolve_rules("balanced", {"b_plddt_gate": True})
    res, notes = cb.residue_table({"p": SEQ40}, gated, struct={"p": sf})
    eq(int(res["Vote_ELLIPRO"].sum()), 20, "only the confident half votes")
    eq(int(res["B_Struct_Gated"].sum()), 20, "the rest are recorded as withheld")
    check(any("pLDDT gate" in x for x in notes), "the run says votes were withheld")
    # The score itself is still reported: gating is not censorship.
    check(res["ElliPro_Residue_Score"].notna().all(), "scores are still reported")

    ungated = cb.resolve_rules("balanced", {"b_plddt_gate": False})
    res2, _ = cb.residue_table({"p": SEQ40}, ungated, struct={"p": sf})
    eq(int(res2["Vote_ELLIPRO"].sum()), n, "with the gate off, everything votes")
    eq(int(res2["B_Struct_Gated"].sum()), 0, "and nothing is marked withheld")


def test_plddt_gate_is_inert_on_a_confident_model():
    """Verified against a real case: the AlphaFold model of hen egg lysozyme
    (mean pLDDT 98.2, no residue below 50) scores identically with the gate on
    and off. The gate must bite only where the model admits it cannot place the
    backbone."""
    n = len(SEQ40)
    sf = struct_frame(SEQ40, plddt=[98.0] * n, ellipro=np.full(n, 0.9))
    on, _ = cb.residue_table({"p": SEQ40}, cb.resolve_rules("balanced", {"b_plddt_gate": True}),
                             struct={"p": sf})
    off, _ = cb.residue_table({"p": SEQ40}, cb.resolve_rules("balanced", {"b_plddt_gate": False}),
                              struct={"p": sf})
    check(on["B_Flagged"].equals(off["B_Flagged"]),
          "on a confident model the gate changes nothing")
    eq(int(on["B_Struct_Gated"].sum()), 0, "nothing withheld")


def test_require_modes():
    """The two sub-arms are combined, never pooled into one vote count."""
    n = len(SEQ40)
    ep = np.full(n, 0.2); ep[:20] = 0.9
    sf = struct_frame(SEQ40, plddt=[95.0] * n, ellipro=ep)

    seen = {}
    for mode in cb.REQUIRE_MODES:
        rules = cb.resolve_rules("balanced", {"b_require": mode})
        res, _ = cb.residue_table({"p": SEQ40}, rules, struct={"p": sf})
        seen[mode] = (set(res.loc[res["B_Flagged"], "Position"]),
                      res["B_Seq_Flagged"].to_numpy(bool),
                      res["B_Struct_Flagged"].to_numpy(bool))

    any_set = seen["any"][0]
    both_set = seen["both"][0]
    seq_set = seen["sequence"][0]
    st_set = seen["structure"][0]
    check(both_set <= any_set, "'both' is never broader than 'any'")
    check(seq_set <= any_set, "'sequence' is never broader than 'any'")
    check(st_set <= any_set, "'structure' is never broader than 'any'")
    eq(both_set, seq_set & st_set, "'both' is exactly the intersection")
    eq(any_set, seq_set | st_set, "'any' is exactly the union")

    # An unknown mode must not silently widen the result.
    eq(cb.resolve_rules("balanced", {"b_require": "nonsense"})["b_require"], "any",
       "an unrecognised require mode falls back to 'any'")


def test_both_mode_is_not_relaxed_without_a_structure():
    """'both' with no structure must yield nothing, not fall back to sequence.

    Silently relaxing it would mean a run that asked for agreement between the
    two sub-arms got sequence-only results labelled as agreed.
    """
    rules = cb.resolve_rules("balanced", {"b_require": "both"})
    res, _ = cb.residue_table({"p": SEQ40}, rules)
    eq(int(res["B_Flagged"].sum()), 0, "no structure means 'both' cannot be met")
    check(int(res["B_Seq_Flagged"].sum()) > 0, "though the sequence arm did flag residues")


def test_partial_structure_coverage():
    """A structure covering part of the antigen scores that part only."""
    n = len(SEQ40)
    sf = struct_frame(SEQ40, plddt=[95.0] * n, ellipro=np.full(n, 0.9))
    sf = sf[sf["Position"] <= 20]                 # structure for the first half
    rules = cb.resolve_rules("balanced")
    res, _ = cb.residue_table({"p": SEQ40}, rules, struct={"p": sf})
    eq(int(res["B_Struct_Run"].max()), 1, "one predictor ran")
    covered = res[res["Position"] <= 20]
    bare = res[res["Position"] > 20]
    eq(int(bare["B_Struct_Run"].sum()), 0, "no structure votes past position 20")
    eq(int(bare["B_Concordant"].sum()), 0, "and no concordance there")
    eq(int(covered["Vote_ELLIPRO"].sum()), 20, "the covered half votes")


def test_mixed_proteins_one_with_structure():
    """One antigen with coordinates, one without, in the same run."""
    n = len(SEQ40)
    sf = struct_frame(SEQ40, plddt=[95.0] * n, ellipro=np.full(n, 0.9))
    rules = cb.resolve_rules("balanced")
    res, _ = cb.residue_table({"with": SEQ40, "without": SEQ40}, rules,
                              struct={"with": sf})
    w = res[res["Protein"] == "with"]
    wo = res[res["Protein"] == "without"]
    eq(int(w["B_Struct_Run"].max()), 1, "the one with a structure is scored")
    eq(int(wo["B_Struct_Run"].max()), 0, "the one without is not")
    check(wo["B_Flagged"].equals(wo["B_Seq_Flagged"]),
          "the protein without a structure behaves as sequence-only")


def test_concordance_requires_both_to_have_run():
    n = len(SEQ40)
    sf = struct_frame(SEQ40, plddt=[95.0] * n, ellipro=np.full(n, 0.9))
    rules = cb.resolve_rules("balanced")
    res, _ = cb.residue_table({"p": SEQ40}, rules, struct={"p": sf})
    both = res["B_Seq_Flagged"].to_numpy(bool) & res["B_Struct_Flagged"].to_numpy(bool)
    check(np.array_equal(res["B_Concordant"].to_numpy(bool), both),
          "concordance is exactly both sub-arms agreeing")
    check(np.array_equal(res["B_Sub_Arms"].to_numpy(int),
                         res["B_Seq_Flagged"].astype(int).to_numpy()
                         + res["B_Struct_Flagged"].astype(int).to_numpy()),
          "B_Sub_Arms counts how many sub-arms flagged the residue")


def test_tools_carry_their_sub_arm():
    eq(cb.SUB_ARM["PARKER"], "sequence", "a scale is a sequence tool")
    eq(cb.SUB_ARM["ELLIPRO"], "structure", "ElliPro is a structure tool")
    eq(cb.SUB_ARM["DISCOTOPE"], "structure", "DiscoTope is a structure tool")
    keys = [t.key for t in cb.TOOLS_B]
    check(len(keys) == len(set(keys)), "no duplicate tool keys")
    for t in cb.TOOLS_B:
        check(t.key in cb.SUB_ARM, f"{t.key} declares a sub-arm")
        eq(t.mhc_class if hasattr(t, "mhc_class") else cb.MHC_CLASS, cb.MHC_CLASS,
           f"{t.key} belongs to the B arm")


# ------------------------------------------------------- pipeline wiring

def _pipeline():
    """Import pipeline_b, or None where the engine's sys.path is not set up.

    pipeline_b pulls in the netMHCpan app for its input parsing, which only
    resolves once server.py has extended sys.path. These checks are skipped
    rather than failed when run standalone: they are about wiring, and the
    wiring is exercised for real by test_server.
    """
    try:
        import pipeline_b
        return pipeline_b
    except Exception:
        return None


def test_structure_params_normalise():
    pb = _pipeline()
    if pb is None:
        return
    base = {"text": ">p\n" + SEQ40, "mode": "scan"}

    check(pb.normalise(base)["structure"] is None,
          "the structure sub-arm is off unless asked for")
    check(pb.normalise({**base, "structure": {"enabled": False}})["structure"] is None,
          "enabled:false turns it off")
    check(pb.normalise({**base, "structure": {"models": {"ellipro": False,
                                                         "discotope": False}}})["structure"] is None,
          "asking for no predictors is the same as off")

    st = pb.normalise({**base, "structure": {"proteins": {"p": {"accession": "p01308"}}}})["structure"]
    eq(st["proteins"]["p"]["accession"], "P01308", "accessions are upper-cased")
    eq(st["fetch"], True, "lookup is allowed by default")
    check(all(st["models"][k] for k in pb.STRUCTURE_MODEL_KEYS), "both predictors by default")

    try:
        pb.normalise({**base, "structure": {"proteins": {"p": {"accession": "NOPE"}}}})
    except ValueError as exc:
        check("not a UniProt accession" in str(exc), "a bad accession is refused up front")
    else:
        check(False, "a bad accession must not reach the network")


def test_structure_stage_appears_only_when_asked():
    pb = _pipeline()
    if pb is None:
        return
    base = {"text": ">p\n" + SEQ40, "mode": "scan"}
    plain = [s["name"] for s in pb.stage_plan(pb.normalise(base))]
    eq(plain, ["bcell_scales", "bcell_merge"], "no structure stage by default")
    withs = [s["name"] for s in pb.stage_plan(
        pb.normalise({**base, "structure": {"proteins": {"p": {}}}}))]
    eq(withs, ["bcell_scales", "bcell_structure", "bcell_merge"],
       "the structure stage is added when the sub-arm is on")


def test_missing_tools_do_not_fail_the_run():
    """A public install has neither tool; the arm must still finish."""
    pb = _pipeline()
    if pb is None:
        return
    p = pb.normalise({"text": ">p\n" + SEQ40, "mode": "scan",
                      "structure": {"proteins": {"p": {}}, "fetch": False,
                                    "ellipro_jar": "/nonexistent/x.jar",
                                    "discotope_dir": "/nonexistent/y"}})
    frames, info, warns = pb._structure_stage(p, {"p": SEQ40}, None)
    eq(frames, {}, "no structure frames")
    eq(info["ran"], [], "nothing ran")
    eq(sorted(info["requested"]), ["discotope", "ellipro"], "both were requested")
    check(any("sequence sub-arm alone" in w for w in warns),
          "the run says it fell back to sequence only")
    check(any("/nonexistent/x.jar" in w for w in warns),
          "and names the path it looked for the jar at")
    check(any("DISCOTOPE3_DIR" in w or "/nonexistent/y" in w for w in warns),
          "and says how to point it at DiscoTope")


def main():
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn()
    print(f"B-cell structure sub-arm tests passed ({CHECKS} checks)")


if __name__ == "__main__":
    main()
