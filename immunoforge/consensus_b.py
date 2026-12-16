"""Consensus for the B-cell arm: per-residue profiles -> candidate peptides.

This is the B-cell analogue of `consensus.py`, and it deliberately does **not**
reuse it. The T-cell consensus is built end to end on a peptide x allele pair
table: votes per pair, promiscuity over alleles, population-weighted coverage,
five allele-aware ranking strategies. A B-cell epitope has no allele, so none
of that applies and threading "has no alleles" through it would do more damage
than writing the sixty lines of voting that genuinely transfer.

What is shared, by import rather than by copy: `consensus._need` (votes
required out of n tools) and `consensus.collapse_overlaps` (clustering
overlapping candidates, anchored so a cluster cannot creep along the antigen).

What this module guarantees is the **output contract** -- the columns
`regions.build` and the results tables consume:

    Candidate  Protein  Start  End  Peptide  Length
    Priority_Score  Coverage_Candidate  Best_Allele  In_Panel

`Coverage_Candidate` is NaN and `Best_Allele` is empty for every B-cell row,
because population coverage is a property of allele binding and a B-cell
epitope has neither. They are emitted, not omitted, so every consumer that
expects the column finds it.

Scale of Priority_Score
-----------------------
0-100, the same as `consensus.peptide_table`, because `regions.build` compares
arms by it. The components differ of necessity (there is no coverage term), so
the number is *commensurable in range but not in meaning* with a CTL or HTL
score. That is why regions rank by which arms are present first and use the
score only within a tier -- see DESIGN_BCELL.md section 5.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

import bcell_scales as scales
import consensus
from common import peptide_props

MHC_CLASS = 3                    # the arm's key in pipeline_dual.MODULE
ARM = "B"
GROUP = "bcell"

#: Sequence-route tools. The structure route (ElliPro, DiscoTope-3.0) appends
#: its own entries here when it lands; `sub_arm` keeps the two apart so
#: agreement is never counted across them (DESIGN_BCELL.md section 5).
TOOLS_B = [
    consensus.Tool(s.key, s.label, s.column, GROUP, "score", "high", False, MHC_CLASS)
    for s in scales.SCALES
]
SUB_ARM = {s.key: "sequence" for s in scales.SCALES}
TOOL_BY_KEY = {t.key: t for t in TOOLS_B}

RULE_FIELDS = ("b_min_agree", "b_min_length", "b_max_length", "b_trim_to", "b_smooth",
               "collapse", "overlap_fraction", "rank_weights", "b_require_scales")

DEFAULT_WEIGHTS = {"agreement": 0.35, "strength": 0.35, "accessibility": 0.20, "synthesis": 0.10}

PRESETS = {
    # permissive: any one scale, natural run lengths
    "lenient":  {"b_min_agree": "any",      "b_min_length": 6,  "b_max_length": 30},
    "balanced": {"b_min_agree": "majority", "b_min_length": 8,  "b_max_length": 25},
    "strict":   {"b_min_agree": "all",      "b_min_length": 10, "b_max_length": 20},
}


def default_rules(**over):
    r = {"b_min_agree": "majority", "b_min_length": 8, "b_max_length": 25, "b_trim_to": 15,
         "b_smooth": 0, "collapse": True, "overlap_fraction": 0.7,
         "rank_weights": dict(DEFAULT_WEIGHTS), "b_require_scales": None}
    r.update({k: v for k, v in over.items() if k in RULE_FIELDS and v is not None})
    return r


def resolve_rules(preset="balanced", overrides=None):
    r = default_rules(**PRESETS.get(preset or "balanced", PRESETS["balanced"]))
    if overrides:
        r.update({k: v for k, v in overrides.items() if k in RULE_FIELDS and v is not None})
    w = {**DEFAULT_WEIGHTS, **(r.get("rank_weights") or {})}
    tot = sum(w.values()) or 1.0
    r["rank_weights"] = {k: v / tot for k, v in w.items()}          # always sums to 1
    r["b_min_length"] = max(1, int(r["b_min_length"]))
    r["b_max_length"] = max(r["b_min_length"], int(r["b_max_length"]))
    return r


# ------------------------------------------------------------------ per-residue

def _smooth(x, w):
    """Extra centred moving average over an already-smoothed profile (0/1 = off)."""
    if not w or w < 2 or len(x) == 0:
        return x
    s = pd.Series(x)
    return s.rolling(int(w), center=True, min_periods=1).mean().to_numpy()


def residue_table(seqs, rules, keys=None):
    """One row per residue of every input sequence, with each scale's profile and vote.

    This is the B arm's finest grain, and the analogue of the T arms' pair
    table: there the unit is peptide x allele, here it is residue x predictor.
    """
    keys = list(keys or [s.key for s in scales.SCALES])
    rows = []
    notes = []
    if scales.EMINI_TABLE_UNVERIFIED and "EMINI" in keys:
        notes.append(scales.EMINI_TABLE_NOTE)

    for prot, seq in (seqs or {}).items():
        seq = (seq or "").upper()
        if not seq:
            continue
        prof = scales.all_profiles(seq, keys)
        n = len(seq)
        d = {"Protein": prot, "Position": np.arange(1, n + 1), "Residue": list(seq)}
        above = np.zeros(n, int)
        run = np.zeros(n, int)
        partial = np.zeros(n, bool)
        for k in keys:
            p = prof[k]
            sc = _smooth(p["scores"], rules.get("b_smooth"))
            col = TOOL_BY_KEY[k].col
            d[col] = sc
            d[f"Thr_{k}"] = p["threshold"]
            # re-threshold after any extra smoothing, so the vote matches the column shown
            yes = np.where(np.isnan(sc), False, sc >= p["threshold"])
            d[f"Vote_{k}"] = yes.astype(int)
            above += yes.astype(int)
            run += (~np.isnan(sc)).astype(int)
            partial |= p["partial"]
        d["B_Scales_Above"] = above
        d["B_Scales_Run"] = run
        d["Partial_Window"] = partial
        rows.append(pd.DataFrame(d))

    if not rows:
        return pd.DataFrame(columns=["Protein", "Position", "Residue", "B_Scales_Above", "B_Scales_Run"]), notes
    res = pd.concat(rows, ignore_index=True)
    need = consensus._need(rules["b_min_agree"], res["B_Scales_Run"])
    res["B_Flagged"] = (res["B_Scales_Above"] >= need).fillna(False)
    if rules.get("b_require_scales"):
        for k in rules["b_require_scales"]:
            if f"Vote_{k}" in res:
                res["B_Flagged"] &= res[f"Vote_{k}"].astype(bool)
    return res, notes


def _runs(mask):
    """Maximal runs of True in a 1-D boolean array -> [(lo, hi)] inclusive, 0-based."""
    m = np.asarray(mask, bool)
    if not m.any():
        return []
    d = np.diff(m.astype(np.int8))
    starts = list(np.flatnonzero(d == 1) + 1)
    ends = list(np.flatnonzero(d == -1))
    if m[0]:
        starts.insert(0, 0)
    if m[-1]:
        ends.append(len(m) - 1)
    return list(zip(starts, ends))


def _place_windows(lo, hi, width, n, score):
    """Split an over-long flagged run into windows of `width`, best placement first.

    A run of 60 flagged residues is not one epitope; it is a flagged stretch.
    Rather than report a 60-mer nobody can synthesise, windows of `width` are
    stepped across it at half-width and kept where they sit highest.
    """
    step = max(1, width // 2)
    out = []
    pos = lo
    while pos + width - 1 <= hi:
        out.append((pos, pos + width - 1))
        pos += step
    if not out or out[-1][1] < hi:                  # always cover the tail
        tail_lo = max(lo, min(hi - width + 1, n - width))
        if tail_lo >= 0:
            out.append((tail_lo, tail_lo + width - 1))
    seen, uniq = set(), []
    for a, b in out:
        if (a, b) not in seen:
            seen.add((a, b))
            uniq.append((a, b))
    return sorted(uniq, key=lambda ab: -float(np.nanmean(score[ab[0]:ab[1] + 1])))


def candidate_peptides(res, seqs, rules):
    """Flagged residue runs -> peptide rows. Returns a DataFrame (not yet scored)."""
    if res is None or res.empty:
        return pd.DataFrame()
    lo_len, hi_len = int(rules["b_min_length"]), int(rules["b_max_length"])
    trim = int(rules.get("b_trim_to") or 0) or hi_len
    trim = min(max(trim, lo_len), hi_len)
    cols = [t.col for t in TOOLS_B if t.col in res.columns]

    rows = []
    for prot, g in res.groupby("Protein", sort=False):
        g = g.sort_values("Position")
        seq = (seqs or {}).get(prot, "") or "".join(g["Residue"])
        n = len(seq)
        flag = g["B_Flagged"].to_numpy(bool)
        # rank placements by how strongly the whole profile sits above threshold
        margin = np.zeros(n)
        for t in TOOLS_B:
            if t.col not in g:
                continue
            k = t.key
            v, thr = g[t.col].to_numpy(float), g[f"Thr_{k}"].to_numpy(float)
            scale = np.nanmax(np.abs(v - thr)) or 1.0
            margin += np.nan_to_num((v - thr) / scale)
        margin /= max(1, len([t for t in TOOLS_B if t.col in g]))

        for lo, hi in _runs(flag):
            length = hi - lo + 1
            if length < lo_len:
                # extend symmetrically to the minimum, if the protein allows it
                want = lo_len - length
                a = max(0, lo - want // 2)
                b = min(n - 1, a + lo_len - 1)
                a = max(0, b - lo_len + 1)
                if b - a + 1 < lo_len:
                    continue                                  # protein shorter than min_length
                spans = [(a, b)]
                extended = True
            elif length > hi_len:
                spans = _place_windows(lo, hi, trim, n, margin)
                extended = False
            else:
                spans = [(lo, hi)]
                extended = False

            for a, b in spans:
                sub = g.iloc[a:b + 1]
                row = {"Protein": prot, "Start": a + 1, "End": b + 1, "Peptide": seq[a:b + 1],
                       "Length": b - a + 1,
                       "B_Run_Start": lo + 1, "B_Run_End": hi + 1, "B_Run_Length": length,
                       "B_Extended": extended, "B_Split_From_Run": length > hi_len,
                       "B_Scales_Run": int(sub["B_Scales_Run"].max()),
                       "B_Agree_Seq": int(sub["B_Scales_Above"].max()),
                       "B_Mean_Agree": round(float(sub["B_Scales_Above"].mean()), 3),
                       "Partial_Window": bool(sub["Partial_Window"].any()),
                       "B_Peak_Position": int(sub["Position"].iloc[int(np.nanargmax(margin[a:b + 1]))]),
                       "B_Margin": round(float(np.nanmean(margin[a:b + 1])), 4)}
                for c in cols:
                    row[f"Mean_{c}"] = round(float(np.nanmean(sub[c])), 4)
                rows.append(row)

    out = pd.DataFrame(rows)
    if out.empty:
        return out
    return out.drop_duplicates(subset=["Protein", "Start", "End"]).reset_index(drop=True)


# ------------------------------------------------------------------ ranking

def _pct(values):
    """Percentile within this run, 0-1, NaN-safe. Flat input -> 0.5 (no information)."""
    v = pd.Series(values).astype(float)
    if v.notna().sum() <= 1 or v.nunique(dropna=True) <= 1:
        return pd.Series(0.5, index=v.index)
    return v.rank(pct=True, na_option="keep").fillna(0.0)


def _synthesis_score(peptides):
    """0-1, from the same checks the construct tab reports. Crude by design: it
    breaks ties between otherwise equal candidates, it does not rank biology."""
    d = peptide_props.describe(list(peptides))
    if d.empty:
        return pd.Series(0.5, index=range(len(peptides)))
    pen = pd.Series(0.0, index=d.index)
    notes = d.get("Synthesis_Notes", pd.Series("", index=d.index)).fillna("")
    pen += notes.str.contains("non-standard", case=False).astype(float) * 1.0
    pen += d.get("N_Cys", pd.Series(0, index=d.index)).fillna(0).clip(upper=2) * 0.15
    pen += (d.get("GRAVY", pd.Series(0.0, index=d.index)).fillna(0.0) > 0.5).astype(float) * 0.25
    pen += notes.str.contains("hydrophobic", case=False).astype(float) * 0.2
    return (1.0 - pen).clip(lower=0.0, upper=1.0)


def rank(pep, rules):
    """Adds Priority_Score (0-100) and Priority_Rank. Mirrors consensus.peptide_table's scale."""
    if pep.empty:
        return pep
    w = rules["rank_weights"]
    agree = (pep["B_Agree_Seq"] / pep["B_Scales_Run"].replace(0, np.nan)).fillna(0.0).clip(0, 1)
    strength = _pct(pep["B_Margin"])
    acc_col = f"Mean_{TOOL_BY_KEY['EMINI'].col}" if "EMINI" in TOOL_BY_KEY else None
    access = _pct(pep[acc_col]) if acc_col and acc_col in pep else pd.Series(0.5, index=pep.index)
    synth = _synthesis_score(pep["Peptide"]).reindex(pep.index).fillna(0.5)

    score = (w["agreement"] * agree + w["strength"] * strength
             + w["accessibility"] * access + w["synthesis"] * synth)
    pep = pep.copy()
    pep["B_Component_Agreement"] = agree.round(4)
    pep["B_Component_Strength"] = strength.round(4)
    pep["B_Component_Accessibility"] = access.round(4)
    pep["B_Component_Synthesis"] = synth.round(4)
    pep["Priority_Score"] = (score * 100).round(2)
    pep = pep.sort_values(["Priority_Score", "B_Margin"], ascending=False,
                          kind="stable").reset_index(drop=True)
    pep.insert(0, "Priority_Rank", range(1, len(pep) + 1))
    return pep


def _cluster(pep, rules):
    """Cluster overlapping candidates with the T arms' own collapse, then mark representatives."""
    pep["Cluster_ID"] = pd.array([pd.NA] * len(pep), dtype="Int64")
    pep["Is_Representative"] = False
    pep["Cluster_Representative"] = ""
    pep["Cluster_Size"] = 0
    pep["Cluster_Members"] = ""
    if pep.empty:
        return pep
    if not rules.get("collapse"):
        pep["Is_Representative"] = True
        pep["Cluster_ID"] = pd.array(range(1, len(pep) + 1), dtype="Int64")
        pep["Cluster_Size"] = 1
        pep["Cluster_Representative"] = pep["Peptide"]
        return pep
    clusters = consensus.collapse_overlaps(pep, float(rules["overlap_fraction"]), by_core=False)
    for cid, c in enumerate(clusters, start=1):
        members = c["members"]
        rep = members[0]                               # pep is best-first, so member 0 is the best
        pep.loc[pep.index[members], "Cluster_ID"] = cid
        pep.loc[pep.index[members], "Cluster_Representative"] = pep.at[pep.index[rep], "Peptide"]
        pep.at[pep.index[rep], "Is_Representative"] = True
        pep.at[pep.index[rep], "Cluster_Size"] = len(members)
        pep.at[pep.index[rep], "Cluster_Members"] = "; ".join(
            f"{pep.at[pep.index[i], 'Peptide']}@{pep.at[pep.index[i], 'Start']}" for i in members)
    return pep


# ------------------------------------------------------------------ the contract

CONTRACT = ("Candidate", "Protein", "Start", "End", "Peptide", "Length",
            "Priority_Score", "Coverage_Candidate", "Best_Allele", "In_Panel")


def _fill_contract(pep):
    """The columns every consumer expects, including the two that have no B-cell meaning."""
    pep["Coverage_Candidate"] = np.nan        # population coverage is an allele property
    pep["Best_Allele"] = ""                   # a B-cell epitope is not allele-restricted
    if "In_Panel" not in pep:
        pep["In_Panel"] = False
    pep["Class"] = MHC_CLASS
    pep["Arm"] = ARM
    return pep


def analyse(seqs, rules, keys=None):
    """seqs: {protein: sequence}. -> the arm's result dict, shaped like consensus.analyse."""
    res, notes = residue_table(seqs, rules, keys)
    pep = candidate_peptides(res, seqs, rules)
    if not pep.empty:
        pep = rank(pep, rules)
        pep = _cluster(pep, rules)
        pep["Candidate"] = True               # reaching here already means it passed agreement and length
        pep = _fill_contract(pep)
        d = peptide_props.describe(pep["Peptide"].tolist())
        if "Synthesis_Notes" in d:
            pep = pep.merge(d[["Peptide", "Synthesis_Notes"]].drop_duplicates("Peptide"),
                            on="Peptide", how="left")
        pep["Synthesis_Notes"] = pep.get("Synthesis_Notes", pd.Series("", index=pep.index)).fillna("")
    else:
        pep = pd.DataFrame(columns=list(CONTRACT) + ["Priority_Rank", "Is_Representative", "Cluster_ID"])
        pep = _fill_contract(pep)

    cands = pep[pep["Is_Representative"].astype(bool)].reset_index(drop=True) if not pep.empty else pep.copy()
    tools_run = [{"key": t.key, "label": t.label, "col": t.col, "group": t.group,
                  "sub_arm": SUB_ARM.get(t.key, "sequence")}
                 for t in TOOLS_B if t.col in res.columns]
    return {"residues": res, "peptides": pep, "candidates": cands, "tools": tools_run,
            "notes": notes, "funnel": funnel(res, pep, rules),
            "coverage_metric": "none: a B-cell epitope is not allele-restricted"}


def funnel(res, pep, rules):
    """The arm's own narrowing, in the same shape report.py renders for the T arms."""
    n_res = int(len(res))
    steps = [("Residues scored", n_res)]
    if n_res:
        steps.append((f"... above threshold in at least "
                      f"{rules['b_min_agree']} of {int(res['B_Scales_Run'].max())} scales",
                      int(res["B_Flagged"].sum())))
    steps.append((f"... in runs of {rules['b_min_length']}-{rules['b_max_length']} aa", int(len(pep))))
    if not pep.empty:
        steps.append(("Candidates after clustering", int(pep["Is_Representative"].sum())))
    return [{"label": k, "n": v} for k, v in steps]
