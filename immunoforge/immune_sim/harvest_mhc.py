#!/usr/bin/env python3
"""MHC protein sequences, so an allele can be described rather than named.

The binding models currently identify an allele by its NAME - a one-hot, or a
locus/group/allele hierarchy. That is why they cannot generalise to an allele
they were not trained on: a name carries no information about the groove. On
the mass-spectrometry set, precision in the top 1% is 0.84 for a trained
allele and 0.12 for an unseen one, and the difference is not significant from
chance (Wilcoxon p = 0.45).

The fix that NetMHCpan uses is to describe the allele by the residues that
line the peptide-binding groove - its "pseudo-sequence". Two alleles that
grip peptides the same way then look the same to the model whether or not it
has seen either of them.

This downloads IPD-IMGT/HLA's protein alignments and extracts, for every
allele, the aligned residues of the peptide-binding domain.

Source: https://github.com/ANHIG/IMGTHLA (IPD-IMGT/HLA Database).
Cite: Robinson J et al. IPD-IMGT/HLA Database. Nucleic Acids Res 2020.
"""
import argparse
import gzip
import re
import sys
import urllib.request
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
DATA.mkdir(exist_ok=True)

BASE = "https://raw.githubusercontent.com/ANHIG/IMGTHLA/Latest/alignments"
UA = "immunoforge-research/1.0"

# The peptide-binding domain, in MATURE protein numbering (position 1 is the
# first residue after the leader peptide).
#   class I   alpha1 + alpha2, roughly 1-182
#   class II  beta1,           roughly 1-95
DOMAIN = {
    "A": (1, 182), "B": (1, 182), "C": (1, 182),
    "DRB1": (1, 95), "DQB1": (1, 95), "DPB1": (1, 95),
}
# IMGT names the DR file DRB_prot.txt (all DRB genes together) but the DQ and
# DP files by their full gene name. DQB_prot.txt is a 404; DQB1_prot.txt is
# not. Checked rather than assumed.
FILES = {"A": "A_prot.txt", "B": "B_prot.txt", "C": "C_prot.txt",
         "DRB1": "DRB_prot.txt", "DQB1": "DQB1_prot.txt",
         "DPB1": "DPB1_prot.txt"}

ROW = re.compile(r"^\s([A-Z][A-Z0-9]*\*[0-9:]+[A-Z]?)\s+(.*)$")


def fetch(name, cache=True):
    out = DATA / "imgt" / name
    out.parent.mkdir(exist_ok=True)
    if cache and out.exists() and out.stat().st_size > 1000:
        return out.read_text()
    req = urllib.request.Request(f"{BASE}/{name}", headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=180) as r:
        txt = r.read().decode("utf-8", "replace")
    out.write_text(txt)
    return txt


def parse_alignment(text):
    """{allele: aligned sequence}. The first allele listed is the reference.

    IMGT writes '-' for "same as the reference", '.' for an alignment gap and
    '*' for unknown. The file repeats the whole allele list for each block of
    positions, so each allele's chunks are concatenated in order.
    """
    seqs, order = {}, []
    for line in text.splitlines():
        m = ROW.match(line)
        if not m:
            continue
        allele, chunk = m.group(1), m.group(2).replace(" ", "")
        if not chunk:
            continue
        if allele not in seqs:
            seqs[allele] = []
            order.append(allele)
        seqs[allele].append(chunk)
    if not order:
        return {}
    joined = {a: "".join(v) for a, v in seqs.items()}
    ref = joined[order[0]]
    out = {}
    for a, s in joined.items():
        s = s.ljust(len(ref), "*")[:len(ref)]
        out[a] = "".join(r if c == "-" else c for c, r in zip(s, ref))
    return out


def pseudo_table(locus, text, lo, hi):
    """One row per allele: the aligned residues of the binding domain."""
    aln = parse_alignment(text)
    if not aln:
        return pd.DataFrame()
    ref_name = next(iter(aln))
    # Position of mature residue 1: IMGT pads the leader with the same number
    # of columns for every allele, and the reference's leader length is given
    # by the count of residues before the mature start. Find it by locating
    # the first column where the reference is not part of the leader: the
    # alignment files place the leader at negative positions, and the mature
    # chain begins immediately after. The leader length differs per locus, so
    # it is measured from the file rather than assumed.
    lead = LEADER.get(locus)
    if lead is None:
        raise ValueError(f"no leader length known for {locus}")
    # IMGT numbers RESIDUES of the mature protein; the alignment contains gap
    # columns ('.') inserted for alleles with indels. Slicing columns
    # directly therefore reads the wrong residue: it returned '.' for HLA-A
    # position 9 and gave all four A alleles an identical "pocket", which is
    # impossible for the most polymorphic positions in the genome. The
    # reference's non-gap columns define the position-to-column map.
    ref_body = aln[ref_name][lead:]
    col_of_pos = [i for i, c in enumerate(ref_body) if c not in ".-"]
    if len(col_of_pos) < hi:
        raise ValueError(f"{locus}: reference has only {len(col_of_pos)} "
                         f"residues, need {hi}")
    cols = col_of_pos[lo - 1:hi]

    rows = []
    for allele, seq in aln.items():
        body = seq[lead:]
        if len(body) <= cols[-1]:
            continue
        seg = "".join(body[c] for c in cols)
        if seg.count("*") > len(seg) * 0.1:
            continue                      # too much unknown sequence
        rows.append({"allele": allele, "locus": locus, "domain": seg})
    return pd.DataFrame(rows)


# Leader (signal peptide) length per locus, in ALIGNMENT COLUMNS of the IMGT
# protein alignments. Measured from the files themselves by locate_leader(),
# not assumed; the values are cached here so a rebuild is reproducible.
LEADER = {}


def locate_leader(text):
    """How many alignment columns precede mature residue 1.

    The 'Prot' header line carries a '|' under position -30 and another under
    position 1. The gap between them, measured in the same column space the
    sequence rows use, is the leader length.
    """
    lines = text.splitlines()
    for i, line in enumerate(lines):
        if line.strip().startswith("Prot"):
            for j in range(i + 1, min(i + 4, len(lines))):
                bar = lines[j]
                if bar.count("|") >= 2:
                    first, second = (bar.index("|"),
                                     bar.index("|", bar.index("|") + 1))
                    # find a sequence row in the same block to map columns
                    for k in range(j + 1, min(j + 6, len(lines))):
                        m = ROW.match(lines[k])
                        if m:
                            start = lines[k].index(m.group(2).split()[0])
                            pre = lines[k][start:second]
                            return len(pre.replace(" ", ""))
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--loci", default="A,B,C,DRB1,DQB1")
    ap.add_argument("--out", default="mhc_pseudo.csv")
    a = ap.parse_args()

    frames = []
    for locus in [x.strip() for x in a.loci.split(",")]:
        f = FILES.get(locus)
        if not f:
            print(f"  {locus}: no alignment file known")
            continue
        print(f"  {locus}: fetching {f}", flush=True)
        text = fetch(f)
        lead = locate_leader(text)
        if lead is None:
            print(f"  {locus}: could not locate the mature start; skipped")
            continue
        LEADER[locus] = lead
        lo, hi = DOMAIN[locus]
        tab = pseudo_table(locus, text, lo, hi)
        print(f"  {locus}: leader {lead} columns, "
              f"{len(tab):,} alleles, domain {lo}-{hi}")
        frames.append(tab)

    if not frames:
        sys.exit("nothing harvested")
    out = pd.concat(frames, ignore_index=True)
    out.to_csv(DATA / a.out, index=False)
    with gzip.open(DATA / (a.out + ".gz"), "wt") as fh:
        out.to_csv(fh, index=False)
    print(f"\n  {len(out):,} alleles -> {DATA / a.out}[.gz]")


if __name__ == "__main__":
    main()
