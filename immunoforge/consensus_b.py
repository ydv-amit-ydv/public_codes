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
import bcell_bepipred as bepipred
import comparative
from common import hostself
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
#: Structure-route tools. Each is a per-residue score with its own epitope
#: threshold, so they enter the residue grain exactly as the scales do -- the
#: difference is the sub-arm they belong to, and that they need coordinates.
#:
#: ``thr_rule`` names the rule that carries the threshold, so a user can move it
#: without editing code. The defaults are each tool's own published default:
#: 0.5 for ElliPro's protrusion score, 0.90 for DiscoTope's calibrated score
#: ("moderate", and the value its own CLI defaults to).
STRUCT_SPECS = (
    {"key": "ELLIPRO",   "label": "ElliPro (protrusion index)",
     "column": "ElliPro_Residue_Score", "thr_rule": "b_ellipro_min"},
    {"key": "DISCOTOPE", "label": "DiscoTope-3.0",
     "column": "DiscoTope_Score",       "thr_rule": "b_discotope_min"},
)

STRUCT_TOOLS = [
    consensus.Tool(d["key"], d["label"], d["column"], GROUP, "score", "high", False, MHC_CLASS)
    for d in STRUCT_SPECS
]
STRUCT_BY_KEY = {d["key"]: d for d in STRUCT_SPECS}
#: BepiPred-3.0 is a sequence predictor, so it joins the scales rather than the
#: structure tools: it reads the same pasted protein and answers their question.
#: Its vote therefore counts in the sequence sub-arm's agreement, which means a
#: run with it installed has five voters there and a run without it has four --
#: and `_need` is computed from how many actually ran, never from how many could
#: have. The threshold is BepiPred's own CLI default.
BEPIPRED_SPEC = {"key": "BEPIPRED", "label": "BepiPred-3.0 (ESM-2)",
                 "column": bepipred.SCORE_COL, "thr_rule": "b_bepipred_min"}
BEPIPRED_TOOL = consensus.Tool(BEPIPRED_SPEC["key"], BEPIPRED_SPEC["label"],
                               BEPIPRED_SPEC["column"], GROUP, "score", "high",
                               False, MHC_CLASS)

SEQ_TOOLS = list(TOOLS_B) + [BEPIPRED_TOOL]
TOOLS_B = TOOLS_B + [BEPIPRED_TOOL] + STRUCT_TOOLS

SUB_ARM = {s.key: "sequence" for s in scales.SCALES}
SUB_ARM[BEPIPRED_SPEC["key"]] = "sequence"
SUB_ARM.update({d["key"]: "structure" for d in STRUCT_SPECS})
TOOL_BY_KEY = {t.key: t for t in TOOLS_B}

#: How the two sub-arms combine into one flag. They are deliberately not pooled
#: into a single vote count: four sequence scales and two structure predictors
#: answer different questions from different evidence, and a majority across the
#: pool would let either side outvote the other by arithmetic rather than
#: agreement (DESIGN_BCELL.md section 5).
REQUIRE_MODES = ("any", "both", "sequence", "structure")

RULE_FIELDS = ("b_min_agree", "b_min_length", "b_max_length", "b_trim_to", "b_smooth",
               "collapse", "overlap_fraction", "rank_weights", "b_require_scales",
               "b_struct_min_agree", "b_require", "b_plddt_gate", "b_ellipro_min",
               "b_discotope_min", "b_bepipred_min",
               "host_mode", "host_near_min", "b_host_min_stretch",
               "validated_mode", "validated_negative", "validated_bonus")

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
         "rank_weights": dict(DEFAULT_WEIGHTS), "b_require_scales": None,
         # structure sub-arm
         "b_struct_min_agree": "any", "b_require": "any",
         "b_plddt_gate": True, "b_ellipro_min": 0.5, "b_discotope_min": 0.90,
         # BepiPred-3.0's own CLI default, so a residue this arm calls an
         # epitope is one BepiPred would call an epitope too.
         "b_bepipred_min": bepipred.DEFAULT_THRESHOLD,
         # Host self-similarity. The same rule the T arms use, so one setting
         # governs the whole run, plus a B-only threshold for the whole-peptide
         # measure below.
         "host_mode": "flag", "host_near_min": 8 / 9, "b_host_min_stretch": 9,
         # What a wet-lab panel does to the ranking. Same three rules, same meanings and
         # same defaults as the T arms, so one setting governs all three.
         "validated_mode": "flag", "validated_negative": "flag", "validated_bonus": 0.10}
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
    if r.get("b_require") not in REQUIRE_MODES:
        r["b_require"] = "any"
    if r.get("host_mode") not in hostself.MODES:
        raise ValueError(f"host_mode must be one of {hostself.MODES}")
    # Below about five residues every peptide matches something in a proteome of
    # millions, so the measure stops carrying information. Nine is the default
    # for two reasons: it is the same unit the T arms use, so the two readings
    # are comparable, and it is the length at which the answer is free -- any
    # run of nine or more contains an exact 9-mer, which the proteome index
    # already knows. Asking for less is more sensitive and much slower, since
    # runs shorter than nine have to be scanned for.
    r["b_host_min_stretch"] = max(5, int(r.get("b_host_min_stretch") or 9))
    if r.get("validated_mode") not in comparative.VALIDATED_MODES:
        raise ValueError(f"validated_mode must be one of {comparative.VALIDATED_MODES}")
    if r.get("validated_negative") not in comparative.NEGATIVE_MODES:
        raise ValueError(f"validated_negative must be one of {comparative.NEGATIVE_MODES}")
    return r


# ------------------------------------------------------------------ per-residue

def _smooth(x, w):
    """Extra centred moving average over an already-smoothed profile (0/1 = off)."""
    if not w or w < 2 or len(x) == 0:
        return x
    s = pd.Series(x)
    return s.rolling(int(w), center=True, min_periods=1).mean().to_numpy()


def residue_table(seqs, rules, keys=None, struct=None, seq_ext=None):
    """One row per residue of every input sequence, with each predictor's score and vote.

    This is the B arm's finest grain, and the analogue of the T arms' pair
    table: there the unit is peptide x allele, here it is residue x predictor.

    ``struct`` is optional: ``{protein: DataFrame}`` carrying ``Position`` and
    whatever the structure predictors produced for that protein, as
    `bcell_struct_predictors` normalises them. Proteins with no structure keep
    their sequence scores and simply have no structure columns -- a run may
    have coordinates for one antigen and not another, and that is reported
    rather than treated as an error.

    The two sub-arms are counted separately and then combined (``b_require``).
    Pooling them into one vote would let four sequence scales outvote two
    structure predictors, or the reverse, by arithmetic rather than agreement;
    they answer different questions from different evidence, and the useful
    signal is whether they *concur*, which only survives if they are counted
    apart.
    """
    keys = list(keys or [s.key for s in scales.SCALES])
    struct = struct or {}
    seq_ext = seq_ext or {}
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
        df = pd.DataFrame(d)

        # BepiPred-3.0, where it ran. It is a fifth voter in this sub-arm, not a
        # separate one: B_Scales_* keep meaning the four scales, and B_Seq_*
        # carry the sub-arm's real totals. Where BepiPred scored only part of a
        # protein (ESM-2's context ends at 1022 residues) the tail simply has
        # one fewer voter, which `_need` handles because it reads B_Seq_Run.
        bdf = seq_ext.get(prot)
        bcol = BEPIPRED_SPEC["column"]
        if bdf is not None and len(bdf):
            keep = [c for c in bdf.columns if c != "Protein"]
            df = df.merge(bdf[keep].drop_duplicates("Position"), on="Position", how="left")
        if bcol in df.columns:
            thr = float(rules.get("b_bepipred_min", bepipred.DEFAULT_THRESHOLD))
            v = pd.to_numeric(df[bcol], errors="coerce")
            ran = v.notna()
            df[f"Thr_{BEPIPRED_SPEC['key']}"] = np.where(ran, thr, np.nan)
            df[f"Vote_{BEPIPRED_SPEC['key']}"] = (ran & (v >= thr)).astype(int)
            df["B_Seq_Above"] = df["B_Scales_Above"] + df[f"Vote_{BEPIPRED_SPEC['key']}"]
            df["B_Seq_Run"] = df["B_Scales_Run"] + ran.astype(int)
        else:
            df["B_Seq_Above"] = df["B_Scales_Above"]
            df["B_Seq_Run"] = df["B_Scales_Run"]

        sdf = struct.get(prot)
        if sdf is not None and len(sdf):
            keep = [c for c in sdf.columns if c != "Protein"]
            df = df.merge(sdf[keep].drop_duplicates("Position"), on="Position", how="left")
        rows.append(df)

    if not rows:
        empty = pd.DataFrame(columns=["Protein", "Position", "Residue",
                                      "B_Scales_Above", "B_Scales_Run",
                                      "B_Seq_Above", "B_Seq_Run"])
        return empty, notes
    res = pd.concat(rows, ignore_index=True)

    # ---- sequence sub-arm
    need = consensus._need(rules["b_min_agree"], res["B_Seq_Run"])
    res["B_Seq_Flagged"] = (res["B_Seq_Above"] >= need).fillna(False)
    if rules.get("b_require_scales"):
        for k in rules["b_require_scales"]:
            if f"Vote_{k}" in res:
                res["B_Seq_Flagged"] &= res[f"Vote_{k}"].astype(bool)

    # ---- structure sub-arm
    res, struct_notes = _structure_votes(res, rules)
    notes.extend(struct_notes)

    # ---- combine
    seq_ok = res["B_Seq_Flagged"].astype(bool)
    st_ok = res["B_Struct_Flagged"].astype(bool)
    has_struct = res["B_Struct_Run"] > 0
    mode = rules.get("b_require", "any")
    if mode == "sequence":
        flagged = seq_ok
    elif mode == "structure":
        flagged = st_ok & has_struct
    elif mode == "both":
        # Where no structure ran there is nothing to agree with, so "both"
        # cannot be satisfied and must not be silently relaxed to "sequence".
        flagged = seq_ok & st_ok & has_struct
    else:
        flagged = seq_ok | (st_ok & has_struct)
    res["B_Flagged"] = flagged.fillna(False)

    # Concordance is only meaningful where both sub-arms actually ran.
    res["B_Concordant"] = (seq_ok & st_ok & has_struct).fillna(False)
    res["B_Sub_Arms"] = (
        seq_ok.astype(int) + (st_ok & has_struct).astype(int)
    )
    return res, notes


def _structure_votes(res, rules):
    """Threshold the structure predictors and count their agreement.

    Two things happen here that do not happen on the sequence side.

    First, pLDDT gating. ElliPro scores protrusion from an ellipsoid fit, and a
    predicted model draws its low-confidence regions as extended ribbons, which
    protrude maximally by construction. On a real AlphaFold model of human
    proinsulin, ElliPro's top-scoring linear epitope had 36 of its 39 residues
    below pLDDT 50 -- the model's own statement that it cannot place them. So
    where the model does not believe its coordinates, the structure vote is
    withheld: the score is still reported, and ``B_Struct_Gated`` says the vote
    was suppressed rather than failed. Turn it off with ``b_plddt_gate`` only
    when the structure is experimental or the low-confidence call is itself
    under test.

    Second, DiscoTope's own epitope call is preferred where it is present.
    ``calibrated_score`` is comparable across proteins and the raw score is not,
    and DiscoTope writes the call it made against whichever it used; trusting
    that beats re-thresholding a number whose scale we may have guessed.
    """
    notes = []
    n = len(res)
    above = np.zeros(n, int)
    ran = np.zeros(n, int)

    gate = bool(rules.get("b_plddt_gate", True))
    low = (res["Low_Confidence"].fillna(False).astype(bool).to_numpy()
           if "Low_Confidence" in res.columns else np.zeros(n, bool))
    gated_any = np.zeros(n, bool)

    for spec in STRUCT_SPECS:
        key, col = spec["key"], spec["column"]
        if col not in res.columns:
            continue
        vals = pd.to_numeric(res[col], errors="coerce").to_numpy(float)
        if not np.isfinite(vals).any():
            continue
        thr = float(rules.get(spec["thr_rule"], 0.5))
        res[f"Thr_{key}"] = thr

        if key == "DISCOTOPE" and "DiscoTope_Epitope" in res.columns:
            called = res["DiscoTope_Epitope"].fillna(False).astype(bool).to_numpy()
            yes = np.where(np.isfinite(vals), called, False)
        else:
            yes = np.where(np.isfinite(vals), vals >= thr, False)

        present = np.isfinite(vals)
        if gate:
            suppressed = yes & low
            gated_any |= suppressed
            yes = yes & ~low

        res[f"Vote_{key}"] = yes.astype(int)
        above += yes.astype(int)
        ran += present.astype(int)

    res["B_Struct_Above"] = above
    res["B_Struct_Run"] = ran
    res["B_Struct_Gated"] = gated_any

    if ran.max() if n else 0:
        need = consensus._need(rules.get("b_struct_min_agree", "any"),
                               pd.Series(ran, index=res.index))
        res["B_Struct_Flagged"] = (
            (pd.Series(above, index=res.index) >= need) & (pd.Series(ran, index=res.index) > 0)
        ).fillna(False)
    else:
        res["B_Struct_Flagged"] = pd.Series(False, index=res.index)

    if gate and gated_any.any():
        notes.append(
            f"pLDDT gate: {int(gated_any.sum())} residue(s) scored above a "
            "structure predictor's threshold but sit in regions the model "
            "places with pLDDT < 50, so their structure vote was withheld. "
            "Surface-geometry predictors score protrusion, and a low-confidence "
            "region is drawn as an extended loop, so it protrudes for a reason "
            "that is not biology."
        )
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


def _margin_profile(g, n):
    """How far above its own threshold each residue sits, averaged over the tools.

    Each tool is divided by its own largest deviation first, so a scale whose
    numbers happen to be large does not drown one whose numbers are small.
    """
    margin = np.zeros(n)
    used = 0
    for t in TOOLS_B:
        if t.col not in g:
            continue
        v, thr = g[t.col].to_numpy(float), g[f"Thr_{t.key}"].to_numpy(float)
        scale = np.nanmax(np.abs(v - thr)) or 1.0
        margin += np.nan_to_num((v - thr) / scale)
        used += 1
    return margin / max(1, used)


def _span_row(prot, g, seq, margin, a, b, cols):
    """One peptide row for residues a..b (0-based, inclusive) of one protein.

    Shared by the two ways a peptide row is made -- a flagged run found by the
    scan, and a whole peptide given to the arm -- so that every column means
    exactly the same thing in both. That matters more than it looks: the
    Comparison tab reads a wet-lab panel's scores against a scan's on these
    very columns, and a column that meant two things would compare nothing.
    """
    sub = g.iloc[a:b + 1]
    row = {"Protein": prot, "Start": a + 1, "End": b + 1, "Peptide": seq[a:b + 1],
           "Length": b - a + 1,
           "B_Scales_Run": int(sub["B_Scales_Run"].max()),
           # B_Agree_Seq is the SEQUENCE SUB-ARM's agreement, so it counts
           # BepiPred too where it ran -- B_Seq_Run says out of how many.
           "B_Seq_Run": int(sub["B_Seq_Run"].max()),
           "B_Agree_Seq": int(sub["B_Seq_Above"].max()),
           "B_Mean_Agree": round(float(sub["B_Seq_Above"].mean()), 3),
           "B_Flag_Fraction": round(float(sub["B_Flagged"].astype(bool).mean()), 4),
           "Partial_Window": bool(sub["Partial_Window"].any()),
           "B_Peak_Position": int(sub["Position"].iloc[int(np.nanargmax(margin[a:b + 1]))]),
           "B_Margin": round(float(np.nanmean(margin[a:b + 1])), 4)}
    for c in cols:
        row[f"Mean_{c}"] = round(float(np.nanmean(sub[c])), 4)
    return row


def whole_peptides(res, seqs, rules):
    """Every input sequence scored as one peptide, end to end. -> DataFrame (not yet scored).

    `candidate_peptides` asks "where in this protein is there an epitope?".
    This asks a different question: "how epitope-like is *this* peptide?" --
    the question a wet-lab panel answers, where the peptide is the thing that
    was tested and cutting it would be testing something else. The length
    rules do not apply: a peptide that was synthesised at 24 residues is 24
    residues long whatever the arm would have trimmed it to.

    `B_Flag_Fraction` is the column that carries most of the signal here: for
    a region found by the scan it is 1.0 by construction, but for a peptide
    handed in from outside it says how much of it the arm actually likes.
    """
    if res is None or res.empty:
        return pd.DataFrame()
    cols = [t.col for t in TOOLS_B if t.col in res.columns]
    rows = []
    for prot, g in res.groupby("Protein", sort=False):
        g = g.sort_values("Position")
        seq = (seqs or {}).get(prot, "") or "".join(g["Residue"])
        n = len(seq)
        if n == 0:
            continue
        rows.append({**_span_row(prot, g, seq, _margin_profile(g, n), 0, n - 1, cols),
                     "B_Run_Start": 1, "B_Run_End": n, "B_Run_Length": n,
                     "B_Extended": False, "B_Split_From_Run": False})
    return pd.DataFrame(rows)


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
        margin = _margin_profile(g, n)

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
                rows.append({**_span_row(prot, g, seq, margin, a, b, cols),
                             "B_Run_Start": lo + 1, "B_Run_End": hi + 1, "B_Run_Length": length,
                             "B_Extended": extended, "B_Split_From_Run": length > hi_len})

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
    agree = (pep["B_Agree_Seq"] / pep["B_Seq_Run"].replace(0, np.nan)).fillna(0.0).clip(0, 1)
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


#: Columns the B arm's whole-peptide host check adds.
HOST_B_COLUMNS = ["Host_B_Stretch", "Host_B_Match", "Host_B_Protein",
                  "Host_B_Position", "Host_B_Mimicry"]


def host_mimicry(pep, rules, notes=None):
    """Whole-peptide self-similarity, the measure a linear B-cell epitope needs.

    `hostself.annotate` already ran and gives the same 9-mer view the T arms
    get, which is worth having for comparability. It is not the right unit
    here, though: it slides a fixed 9-residue window because that is what an
    MHC groove holds, and a linear B-cell epitope has no such core. Antibody
    contacts a short contiguous stretch of surface, so the question is how long
    a run of residues this candidate shares verbatim with a host protein.

    Exact runs only, and no mismatch tolerance. One substitution in a short
    stretch usually abolishes the cross-reactivity this is meant to catch, so
    counting near-misses would inflate the signal rather than sharpen it.

    A candidate shorter than the threshold is tested whole: it cannot contain a
    run longer than itself, and an epitope that is entirely self is a stronger
    finding than a longer one containing a self run, not a weaker one.

    Flags, and in an exclude mode removes. The thresholds are not a safety
    claim: a shared run is a reason to look, not proof of cross-reactivity, and
    plenty of self-matching epitopes are perfectly usable.
    """
    if pep is None or pep.empty or rules.get("host_mode") == "off":
        return pep
    for c in HOST_B_COLUMNS:
        pep[c] = False if c == "Host_B_Mimicry" else (
            np.nan if c in ("Host_B_Stretch", "Host_B_Position") else "")
    if not hostself.available():
        return pep                      # hostself.annotate already said so

    ix = hostself.index()
    min_len = int(rules.get("b_host_min_stretch") or 7)
    sel = pep.index[pep["Candidate"].astype(bool)]
    cache = {}
    for i in sel:
        seq = pep.at[i, "Peptide"]
        got = cache.get(seq)
        if got is None:
            n, at, text = ix.longest_exact(seq, min_len)
            prot, pos = ix.locate(at) if at >= 0 else ("", None)
            got = cache[seq] = (n, text, prot, pos)
        n, text, prot, pos = got
        pep.at[i, "Host_B_Stretch"] = n
        pep.at[i, "Host_B_Match"] = text
        pep.at[i, "Host_B_Protein"] = prot
        pep.at[i, "Host_B_Position"] = pos if pos is not None else np.nan
        # A peptide shorter than the threshold qualifies by matching entire:
        # the threshold asks for a run of at least `min_len`, or for the whole
        # peptide where that is shorter. Comparing against `min_len` alone
        # would clear every candidate below it, including ones that are
        # completely self.
        pep.at[i, "Host_B_Mimicry"] = bool(n and n >= min(min_len, len(seq)))

    flagged = pep["Host_B_Mimicry"].astype(bool)
    if notes is not None and len(sel):
        n_flag = int(flagged.loc[sel].sum())
        if n_flag:
            longest = int(pep.loc[sel, "Host_B_Stretch"].max())
            n_whole = int((pep.loc[sel, "Host_B_Stretch"].fillna(0)
                           >= pep.loc[sel, "Peptide"].str.len()).sum())
            whole = (f", {n_whole} of them matching entire" if n_whole else "")
            notes.append(
                f"Whole-peptide host check: {n_flag} of {len(sel)} candidate(s) "
                f"share a run of at least {min_len} residues with the host "
                f"proteome, or match it entire if shorter (longest {longest}"
                f"{whole}). A shared run is a reason to look, not proof of "
                f"cross-reactivity. Columns Host_B_Stretch, Host_B_Match, "
                f"Host_B_Protein."
            )
        else:
            notes.append(
                f"Whole-peptide host check: no candidate shares a run of "
                f"{min_len} residues or more with the host proteome."
            )

    if rules.get("host_mode") in ("exclude_identical", "exclude_near") and flagged.any():
        pep["Candidate"] = pep["Candidate"].astype(bool) & ~flagged
        if "Host_Excluded" in pep.columns:
            pep.loc[flagged, "Host_Excluded"] = True
        if notes is not None:
            notes.append(
                f"{int(flagged.sum())} candidate(s) were removed for sharing a "
                f"run of {min_len} residues or more with the host proteome."
            )
    return pep


def analyse(seqs, rules, keys=None, struct=None, whole=False, seq_ext=None):
    """seqs: {protein: sequence}. -> the arm's result dict, shaped like consensus.analyse.

    ``struct`` is optional per-protein structure data; see `residue_table`.
    ``whole`` scores each input sequence as one peptide instead of looking for
    flagged runs inside it -- see `whole_peptides`. The Comparison tab uses it,
    because a tested peptide must be scored as the thing that was tested.
    """
    res, notes = residue_table(seqs, rules, keys, struct=struct, seq_ext=seq_ext)
    pep = whole_peptides(res, seqs, rules) if whole else candidate_peptides(res, seqs, rules)
    if not pep.empty:
        pep = rank(pep, rules)
        pep = _cluster(pep, rules)
        if whole:
            # In whole mode a row exists because the user handed the peptide in,
            # not because it passed anything, so "Candidate" has to be earned.
            lo, hi = int(rules["b_min_length"]), int(rules["b_max_length"])
            pep["Candidate"] = (pep["B_Flag_Fraction"] > 0) & pep["Length"].between(lo, hi)
        else:
            pep["Candidate"] = True           # reaching here already means it passed agreement and length
        pep = _fill_contract(pep)
        d = peptide_props.describe(pep["Peptide"].tolist())
        if "Synthesis_Notes" in d:
            pep = pep.merge(d[["Peptide", "Synthesis_Notes"]].drop_duplicates("Peptide"),
                            on="Peptide", how="left")
        pep["Synthesis_Notes"] = pep.get("Synthesis_Notes", pd.Series("", index=pep.index)).fillna("")
    else:
        pep = pd.DataFrame(columns=list(CONTRACT) + ["Priority_Rank", "Is_Representative", "Cluster_ID"])
        pep = _fill_contract(pep)

    # Host checks run on the peptide table before representatives are taken, so
    # an excluded peptide cannot be the one that represents its cluster.
    if not pep.empty:
        pep = hostself.annotate(pep, rules, notes)
        pep = host_mimicry(pep, rules, notes)

    cands = pep[pep["Is_Representative"].astype(bool) & pep["Candidate"].astype(bool)
                ].reset_index(drop=True) if not pep.empty else pep.copy()
    tools_run = [{"key": t.key, "label": t.label, "col": t.col, "group": t.group,
                  "sub_arm": SUB_ARM.get(t.key, "sequence")}
                 for t in TOOLS_B
                 if t.col in res.columns and res[t.col].notna().any()]
    sub_arms = sorted({t["sub_arm"] for t in tools_run})
    return {"residues": res, "peptides": pep, "candidates": cands, "tools": tools_run,
            "notes": notes, "funnel": funnel(res, pep, rules, whole), "sub_arms": sub_arms,
            "coverage_metric": "none: a B-cell epitope is not allele-restricted"}


def funnel(res, pep, rules, whole=False):
    """The arm's own narrowing, in the same shape report.py renders for the T arms."""
    n_res = int(len(res))
    steps = [("Residues scored", n_res)]
    if n_res:
        # The sequence sub-arm's own count, not the combined flag: this step is
        # "what the scales said", and reporting the union here would credit the
        # scales with residues only the structure predictors flagged.
        n_seq = int(res["B_Seq_Run"].max())
        n_scale = int(res["B_Scales_Run"].max())
        what = (f"{n_seq} sequence predictors" if n_seq > n_scale
                else f"{n_scale} scales")
        steps.append((f"... above threshold in at least "
                      f"{rules['b_min_agree']} of {what}",
                      int(res["B_Seq_Flagged"].sum())))
    if n_res and "B_Struct_Run" in res and int(res["B_Struct_Run"].max()) > 0:
        n_struct = int(res["B_Struct_Run"].max())
        steps.append((f"... above threshold in at least "
                      f"{rules.get('b_struct_min_agree', 'any')} of {n_struct} "
                      f"structure predictor(s)", int(res["B_Struct_Flagged"].sum())))
        if int(res["B_Struct_Gated"].sum()):
            steps.append(("... votes withheld where the model places the residue "
                          "with pLDDT < 50", -int(res["B_Struct_Gated"].sum())))
        steps.append((f"... flagged by {rules.get('b_require', 'any')} of the two sub-arms",
                      int(res["B_Flagged"].sum())))
        steps.append(("... where sequence and structure concur",
                      int(res["B_Concordant"].sum())))
    if whole:
        steps.append(("Peptides given, each scored end to end", int(len(pep))))
        if not pep.empty:
            steps.append(("... with at least one flagged residue",
                          int(pep["Candidate"].astype(bool).sum())))
    else:
        steps.append((f"... in runs of {rules['b_min_length']}-{rules['b_max_length']} aa", int(len(pep))))
        if not pep.empty:
            steps.append(("Candidates after clustering", int(pep["Is_Representative"].sum())))
    return [{"label": k, "n": v} for k, v in steps]
