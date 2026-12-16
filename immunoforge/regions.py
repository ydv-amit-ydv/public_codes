"""Epitope regions: candidate peptides of every arm grouped by where they sit in the protein.

A CTL (class I) peptide, an HTL (class II) peptide and a linear B-cell epitope that overlap are one region. One stretch
of sequence that both T-cell arms recognise and that antibody can reach is the strongest thing a region can be, so
regions are ranked by **which arms are present first**, and by score only within a tier. The grouping is anchored on
the best peptide of each region, as the overlap collapse in consensus.py: a region cannot creep along the protein.

Why arms first, and not one combined score
------------------------------------------
Each arm's `Priority_Score` runs 0-100, but they are not the same quantity. The T arms build theirs from allele
coverage, agreement, binding and immunogenicity; the B arm has no alleles, so its score is built from agreement,
profile strength, surface accessibility and synthesisability. Averaging the three would put a number on a comparison
that the numbers cannot support. Ranking by arms present says exactly what is known -- this region is reachable by
more of the immune system than that one -- and leaves the score to break ties inside a tier, which is what it can
honestly do. See DESIGN_BCELL.md section 5.
"""
import numpy as np
import pandas as pd

from common import peptide_props

#: arm number -> (short tag used in column names, name used in region labels)
ARMS = {1: ("CTL", "CTL"), 2: ("HTL", "HTL"), 3: ("B", "B")}
ARM_ORDER = (1, 2, 3)

#: Added to a region's score per extra arm beyond the first. Kept for the report and
#: for continuity with earlier runs; the ranking no longer depends on it, because
#: `Arms_Present` sorts first.
DUAL_BONUS = 10.0


def type_name(present):
    """present: {arm: bool} -> the region's label, e.g. 'CTL+HTL+B' or 'B only'."""
    tags = [ARMS[c][1] for c in ARM_ORDER if present.get(c)]
    if not tags:
        return ""
    return "+".join(tags) if len(tags) > 1 else f"{tags[0]} only"


#: Every label this module can produce, best first. Useful to callers that want a
#: fixed category order (the report's region map, a group-by in a notebook).
TYPE_ORDER = ("CTL+HTL+B", "CTL+HTL", "CTL+B", "HTL+B", "CTL only", "HTL only", "B only")


def _items(pep, cls):
    if pep is None or pep.empty:
        return pd.DataFrame()
    if "Candidate" not in pep.columns:
        return pd.DataFrame()
    d = pep[pep["Candidate"].astype(bool)].copy()
    d["Class"] = cls
    # the two columns that have no meaning on every arm: a B-cell epitope has no allele
    # and therefore no population coverage. Filled here so the grouping below never
    # has to ask which arm a row came from.
    if "Coverage_Candidate" not in d:
        d["Coverage_Candidate"] = np.nan
    if "Best_Allele" not in d:
        d["Best_Allele"] = ""
    return d


def _cols():
    base = ["Region_Rank", "Region_ID", "Type", "Arms_Present", "Protein", "Start", "End", "Length", "Sequence",
            "Region_Score"]
    for c in ARM_ORDER:
        tag = ARMS[c][0]
        base += [f"{tag}_Peptides", f"{tag}_Best_Peptide", f"{tag}_Best_Allele", f"{tag}_Coverage",
                 f"{tag}_Priority_Score"]
    return base + ["In_Panel", "Synthesis_Notes"]


def build(pep1, pep2, seqs, overlap=0.7, pepb=None):
    """pep1 / pep2 / pepb: peptide tables from each arm's consensus (any may be None).

    seqs: {protein: sequence}. -> regions DataFrame.

    `pepb` is last and keyword-friendly so existing two-arm callers keep working unchanged.
    """
    tables = {1: pep1, 2: pep2, 3: pepb}
    cols = _cols()
    parts = [x for x in (_items(tables[c], c) for c in ARM_ORDER) if not x.empty]
    if not parts:
        return pd.DataFrame(columns=cols)

    it = pd.concat(parts, ignore_index=True).sort_values(
        "Priority_Score", ascending=False, kind="stable").reset_index(drop=True)
    start, end, prot = it["Start"].to_numpy(int), it["End"].to_numpy(int), it["Protein"].to_numpy()
    free = np.ones(len(it), bool)
    groups = []
    for i in range(len(it)):
        if not free[i]:
            continue
        a0, a1 = start[i], end[i]
        ov = np.minimum(end, a1) - np.maximum(start, a0) + 1
        shorter = np.minimum(end - start + 1, a1 - a0 + 1)
        m = free & (prot == prot[i]) & (ov > 0) & (ov / shorter >= overlap)
        m[i] = True
        free &= ~m
        groups.append(np.flatnonzero(m))

    rows = []
    for idx in groups:
        g = it.iloc[idx]
        r = {"Protein": g["Protein"].iloc[0], "Start": int(g["Start"].min()), "End": int(g["End"].max())}
        r["Length"] = r["End"] - r["Start"] + 1
        present = {c: bool((g["Class"] == c).any()) for c in ARM_ORDER}
        r["Type"] = type_name(present)
        r["Arms_Present"] = int(sum(present.values()))
        sc = []
        for c in ARM_ORDER:
            tag = ARMS[c][0]
            gc = g[g["Class"] == c]
            r[f"{tag}_Peptides"] = int(len(gc))
            if gc.empty:
                continue
            best = gc.iloc[0]
            r[f"{tag}_Best_Peptide"] = best["Peptide"]
            r[f"{tag}_Best_Allele"] = best.get("Best_Allele", "")
            cov = gc["Coverage_Candidate"].max()
            r[f"{tag}_Coverage"] = float(cov) if pd.notna(cov) else np.nan
            r[f"{tag}_Priority_Score"] = float(best["Priority_Score"])
            sc.append(float(best["Priority_Score"]))
        r["Region_Score"] = round(float(np.mean(sc)) + DUAL_BONUS * max(0, len(sc) - 1), 2)
        r["In_Panel"] = bool(g["In_Panel"].astype(bool).any()) if "In_Panel" in g else False
        seq = (seqs or {}).get(r["Protein"], "")
        r["Sequence"] = seq[r["Start"] - 1:r["End"]] if seq else ""
        rows.append(r)

    out = pd.DataFrame(rows)
    # arms present first, then score inside the tier: the ranking this module documents
    out = out.sort_values(["Arms_Present", "Region_Score"], ascending=False,
                          kind="stable").reset_index(drop=True)
    out.insert(0, "Region_Rank", range(1, len(out) + 1))
    out.insert(1, "Region_ID", [f"R{i:03d}" for i in out["Region_Rank"]])
    seqs_ok = out["Sequence"].str.len().between(5, 60) & ~out["Sequence"].str.contains(r"[^ACDEFGHIKLMNPQRSTVWY]")
    notes = pd.Series("", index=out.index)
    if seqs_ok.any():
        d = peptide_props.describe(out.loc[seqs_ok, "Sequence"].tolist())
        notes[seqs_ok] = d["Synthesis_Notes"].to_numpy()
    out["Synthesis_Notes"] = notes
    for c in cols:
        if c not in out:
            out[c] = np.nan
    return out[cols]


def label_peptides(pep, regions, cls):
    """Adds Region_ID / Region_Type to a peptide table (by overlap with a region of the same protein)."""
    if pep is None or pep.empty or regions is None or regions.empty:
        return pep
    pep = pep.copy()
    rid, rtype = [""] * len(pep), [""] * len(pep)
    by_prot = {p: g for p, g in regions.groupby("Protein")}
    for k, (p, s, e) in enumerate(zip(pep["Protein"], pep["Start"], pep["End"])):
        g = by_prot.get(p)
        if g is None:
            continue
        hit = g[(g["Start"] <= e) & (g["End"] >= s)]
        if len(hit):
            rid[k], rtype[k] = hit["Region_ID"].iloc[0], hit["Type"].iloc[0]
    pep["Region_ID"], pep["Region_Type"] = rid, rtype
    return pep
