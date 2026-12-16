"""Classical propensity scales for linear B-cell epitopes.

Four published scales, each a per-residue value smoothed over its own window.
They are pure arithmetic over the sequence: no model, no weights, no install,
so the B-cell arm has something to run on a bare install and the agreement
machinery always has more than one opinion to combine.

They are *weak* predictors individually — that is not a secret, it is why they
are used together and why BepiPred-3.0 sits beside them. Their value here is
that they are independent of each other in what they measure (hydrophilicity,
surface accessibility, backbone flexibility, antigenic propensity) and
completely reproducible.

Window convention
-----------------
Each scale assigns its window's value to the **centre** residue. At the two
termini the window is truncated to what exists rather than left unscored, so a
genuine epitope at residue 1 or at the C-terminus is still reported; residues
scored from a partial window are flagged in ``Partial_Window`` so nothing
pretends a 3-residue mean is a 7-residue one.

Thresholds
----------
Two of the four have sequence-dependent thresholds, as their authors defined
them:

* Kolaskar-Tongaonkar: the mean antigenic propensity of *this* protein, floored
  at 1.0 (the authors' rule: below 1.0, use 1.0).
* Parker: the mean of the smoothed profile of this protein.

Emini and Karplus-Schulz have fixed thresholds (1.0), because both are already
expressed relative to an average residue.

.. warning::
   The numeric tables below are transcribed from the published papers and
   **have not been checked against IEDB's own output**. The window arithmetic
   and each scale's defining invariant are pinned by ``test_bcell_scales.py``;
   the per-residue *values* cannot be pinned without an external reference.
   Before these scales are relied on for anything that leaves the lab, run one
   protein through IEDB's web tool for each scale and diff the profiles.

   One discrepancy is already known and handled: see ``EMINI_TABLE_NOTE``.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

AA = "ACDEFGHIKLMNPQRSTVWY"

# Parker, Guo & Hodges (1986) Biochemistry 25:5425 -- HPLC retention coefficients.
PARKER = {
    "A": 2.1, "C": 1.4, "D": 10.0, "E": 7.8, "F": -9.2, "G": 5.7, "H": 2.1,
    "I": -8.0, "K": 5.7, "L": -9.2, "M": -4.2, "N": 7.0, "P": 2.1, "Q": 6.0,
    "R": 4.2, "S": 6.5, "T": 5.2, "V": -3.7, "W": -10.0, "Y": -1.9,
}

# Kolaskar & Tongaonkar (1990) FEBS Lett 276:172 -- antigenic propensity.
KOLASKAR = {
    "A": 1.064, "C": 1.412, "D": 0.866, "E": 0.851, "F": 1.091, "G": 0.874,
    "H": 1.105, "I": 1.152, "K": 0.930, "L": 1.250, "M": 0.826, "N": 0.776,
    "P": 1.064, "Q": 1.015, "R": 0.873, "S": 1.012, "T": 0.909, "V": 1.383,
    "W": 0.893, "Y": 1.161,
}

# Karplus & Schulz (1985) Naturwissenschaften 72:212 -- normalised average
# backbone flexibility (B-value based).
KARPLUS = {
    "A": 0.984, "C": 0.906, "D": 1.068, "E": 1.094, "F": 0.915, "G": 1.031,
    "H": 0.950, "I": 0.927, "K": 1.102, "L": 0.935, "M": 0.952, "N": 1.048,
    "P": 1.049, "Q": 1.037, "R": 1.008, "S": 1.046, "T": 0.997, "V": 0.931,
    "W": 0.904, "Y": 0.929,
}

# Emini et al. (1985) J Virol 55:836 -- fractional surface probability.
EMINI = {
    "A": 0.49, "C": 0.26, "D": 0.78, "E": 0.84, "F": 0.42, "G": 0.48,
    "H": 0.66, "I": 0.34, "K": 0.97, "L": 0.40, "M": 0.48, "N": 0.81,
    "P": 0.75, "Q": 0.84, "R": 0.95, "S": 0.65, "T": 0.70, "V": 0.36,
    "W": 0.51, "Y": 0.76,
}
# Emini normalises so that a hexapeptide of average residues scores exactly 1.0,
# which is what makes the 1.0 threshold mean "more exposed than random sequence".
# The paper states that constant as 0.37. Because the score is a *product*, the
# value that gives a random hexapeptide 1.0 is the **geometric** mean of the delta
# table, so it is derived here rather than hard-coded: the invariant is what the
# method is defined by, and it must hold whatever the table contains.
EMINI_PUBLISHED_AVERAGE = 0.37
EMINI_AVERAGE = float(np.exp(np.mean(np.log(list(EMINI.values())))))

#: True when the transcribed table does not reproduce the published constant.
#: This does **not** affect the threshold (see above) -- the profile is still
#: calibrated so that random sequence sits at 1.0 -- but it does mean the
#: per-residue values below are not Janin's originals, so Emini's *ranking* of
#: residues against each other is unverified. Surfaced in the run's warnings.
EMINI_TABLE_UNVERIFIED = abs(EMINI_AVERAGE - EMINI_PUBLISHED_AVERAGE) > 0.02
EMINI_TABLE_NOTE = (
    f"Emini surface accessibility: the delta table in bcell_scales.py has a geometric mean of "
    f"{EMINI_AVERAGE:.3f}, not the published {EMINI_PUBLISHED_AVERAGE:.2f}, so it is probably not "
    f"Janin's original table. The profile is normalised by the table's own geometric mean, so the "
    f"1.0 threshold still means 'more exposed than a random hexapeptide' and candidate calling is "
    f"sound; but how Emini ranks one residue against another is unverified. Check the table against "
    f"IEDB's own Emini output before relying on this scale on its own."
) if EMINI_TABLE_UNVERIFIED else ""


@dataclass(frozen=True)
class Scale:
    key: str
    label: str
    column: str
    values: dict = field(repr=False)
    window: int
    combine: str                  # "mean" | "emini"
    threshold: float | None       # None: derived from the protein (see threshold_for)
    citation: str

    def threshold_for(self, profile: np.ndarray) -> float:
        """The cut-off for this scale on this protein."""
        if self.threshold is not None:
            return self.threshold
        if self.key == "KT":
            # the authors' rule: the protein's own average, but never below 1.0
            return max(1.0, float(np.nanmean(profile)))
        return float(np.nanmean(profile))


SCALES = (
    Scale("PARKER", "Parker hydrophilicity", "B_Parker", PARKER, 7, "mean", None,
          "Parker, Guo & Hodges 1986, Biochemistry 25:5425"),
    Scale("EMINI", "Emini surface accessibility", "B_Emini", EMINI, 6, "emini", 1.0,
          "Emini et al. 1985, J Virol 55:836"),
    Scale("KS", "Karplus-Schulz flexibility", "B_Flex", KARPLUS, 7, "mean", 1.0,
          "Karplus & Schulz 1985, Naturwissenschaften 72:212"),
    Scale("KT", "Kolaskar-Tongaonkar antigenicity", "B_Antigenicity", KOLASKAR, 7, "mean", None,
          "Kolaskar & Tongaonkar 1990, FEBS Lett 276:172"),
)
BY_KEY = {s.key: s for s in SCALES}


def _windows(n: int, width: int):
    """Yield (centre_index, lo, hi, partial) for a centred window over n residues.

    ``hi`` is exclusive. An even width puts the extra residue after the centre,
    which is what Emini's 6-residue window does.
    """
    before = (width - 1) // 2
    after = width - 1 - before
    for i in range(n):
        lo, hi = max(0, i - before), min(n, i + after + 1)
        yield i, lo, hi, (hi - lo) != width


def profile(seq: str, scale: Scale | str) -> tuple[np.ndarray, np.ndarray]:
    """Per-residue smoothed score for one scale.

    Returns ``(scores, partial)``: the profile, and a boolean mask marking the
    residues whose window had to be truncated at a terminus. Residues outside
    the 20 standard amino acids score ``nan`` and are excluded from every
    window they fall in, rather than being silently treated as zero.
    """
    s = BY_KEY[scale] if isinstance(scale, str) else scale
    seq = (seq or "").upper()
    n = len(seq)
    out = np.full(n, np.nan)
    partial = np.zeros(n, bool)
    if n == 0:
        return out, partial

    raw = np.array([s.values.get(c, np.nan) for c in seq])
    known = ~np.isnan(raw)

    for i, lo, hi, trunc in _windows(n, s.window):
        vals = raw[lo:hi][known[lo:hi]]
        if len(vals) == 0:
            continue
        if s.combine == "emini":
            # Sn = (prod delta_i) * (1 / 0.37)^n, with n the residues actually used,
            # so a truncated terminal window stays on the same scale as a full one.
            out[i] = float(np.prod(vals)) * (1.0 / EMINI_AVERAGE) ** len(vals)
        else:
            out[i] = float(np.mean(vals))
        partial[i] = trunc or len(vals) != (hi - lo)
    return out, partial


def all_profiles(seq: str, keys=None) -> dict:
    """{scale key: {"scores", "partial", "threshold", "above"}} for the chosen scales."""
    chosen = [BY_KEY[k] for k in keys] if keys else list(SCALES)
    out = {}
    for s in chosen:
        scores, partial = profile(seq, s)
        thr = s.threshold_for(scores) if np.isfinite(scores).any() else float("nan")
        with np.errstate(invalid="ignore"):
            above = scores >= thr
        out[s.key] = {"scores": scores, "partial": partial, "threshold": thr,
                      "above": np.where(np.isnan(scores), False, above)}
    return out
