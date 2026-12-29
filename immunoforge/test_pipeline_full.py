"""The peptides -> construct -> simulation chain, and the intermediates it must keep.

Runs to the construct only (--no-sim): the simulator has its own tests, and what needs
checking here is that every stage lands on disk with the content a manual reader needs.
"""
import json
import os
import shutil
import sys
import tempfile
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import pipeline_full as PF                                  # noqa: E402

TMP = tempfile.mkdtemp()
pep = os.path.join(TMP, "peps.fa")
open(pep, "w").write(">epA\nMTEQQWNFAGIEAAASAIQGNVTSIHSLLDEGKQSL\n"
                     ">epB\nKRWIILGLNKIVRMYSPTSILDIRQGPKEPFRDYVDRF\n")
out = os.path.join(TMP, "run")

PF.main(["--peptides", pep, "--out", out, "--alleles", "HLA-A*02:01,HLA-DRB1*01:01",
         "--lengths-i", "9", "--lengths-ii", "15", "--no-sim"])

# every stage kept, in the order it ran
have = sorted(d for d in os.listdir(out) if os.path.isdir(os.path.join(out, d)))
assert have == ["01_input", "02_epitopes", "03_tolerance", "04_screening",
                "05_selection", "06_construct"], have

for rel in ("01_input/peptides.csv", "02_epitopes/all_windows.csv", "02_epitopes/binders.csv",
            "03_tolerance/tolerance.json", "04_screening/screened.csv", "04_screening/screening.json",
            "05_selection/selected.csv", "05_selection/survivors.fasta",
            "06_construct/construct.fasta", "06_construct/construct.json",
            "06_construct/parts.csv", "06_construct/junction_windows.csv"):
    p = os.path.join(out, rel)
    assert os.path.getsize(p) > 0, f"empty or missing: {rel}"

# the clean epitope export is proper FASTA, and it is what the construct was built from
fa = open(os.path.join(out, "05_selection/survivors.fasta")).read()
assert fa.startswith(">") and fa.rstrip().endswith(tuple(PF.construct.AA)), "survivors.fasta is not FASTA"

man = json.load(open(os.path.join(out, "manifest.json")))
assert man["counts"]["windows_scored"] > 0 and man["counts"]["binders"] > 0, man["counts"]
assert man["constructs"] and man["constructs"][0]["length"] > 0, man["constructs"]
assert man["simulation"] is False

# the limits travel with the output: a stage directory read on its own still carries them
assert "class_II_epitopes" in man["LIMITS"] and "near chance" not in man["LIMITS"]["class_I_epitopes"]
assert "BELOW chance" in man["LIMITS"]["class_II_epitopes"]
# whether self-filtering actually happened is recorded either way, never assumed
assert man["tolerance"]["applied"] in (True, False) and man["tolerance"]["effect"]
# and the same for the toxicity/allergenicity screen: applied or not, it is on the record
assert man["screening"]["applied"] in (True, False) and man["screening"]["effect"]
assert "screening" in man["LIMITS"]

con = json.load(open(os.path.join(out, "06_construct/construct.json")))
assert set(con["sequence"]) <= PF.construct.AA, "construct has non-standard residues"
assert con["length"] == len(con["sequence"])
# joining epitopes invents sequence that was in no input, and it is scored, not ignored
assert len(open(os.path.join(out, "06_construct/junction_windows.csv")).readlines()) > 1

# the zip holds the stages, not just the summary
z = zipfile.ZipFile(os.path.join(out, "all_stages.zip"))
names = z.namelist()
assert "manifest.json" in names and any(n.startswith("02_epitopes/") for n in names), names
assert "all_stages.zip" not in names                        # must not contain itself

# one construct per parent peptide when asked
out2 = os.path.join(TMP, "run_sep")
PF.main(["--peptides", pep, "--out", out2, "--alleles", "HLA-A*02:01,HLA-DRB1*01:01",
         "--lengths-i", "9", "--lengths-ii", "15", "--no-sim", "--separate"])
man2 = json.load(open(os.path.join(out2, "manifest.json")))
assert len(man2["constructs"]) == 2, man2["constructs"]
assert {c["label"] for c in man2["constructs"]} == {"epA", "epB"}, man2["constructs"]

shutil.rmtree(TMP, ignore_errors=True)
print("pipeline_full ok: 6 stages kept (screening + clean FASTA export included), "
      "manifest carries the limits, separate mode builds one per peptide")
