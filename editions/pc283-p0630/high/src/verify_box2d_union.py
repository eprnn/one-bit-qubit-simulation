#!/usr/bin/env python3
"""
Exact Rational (Q) 2D Axis-Aligned Rectangle Cover Verifier for PC-283 [0, TH_MAX] x [C_LO, C_HI].
Zero floating-point arithmetic: uses fractions.Fraction + 180-bit Arb check that TH_MAX > pi/2.
Includes 4 mandatory negative controls (dropped leaf, theta gap, c gap, overlap).
"""

import json
import sys
from fractions import Fraction
from pathlib import Path
from flint import arb, ctx

ctx.prec = 180


def verify_2d_exact_tiling(boxes, th_lo: Fraction, th_hi: Fraction, c_lo: Fraction, c_hi: Fraction):
    """
    Verify that `boxes` = list of (th_a, th_b, c_a, c_b) (exact Fractions) is an EXACT,
    gap-free, interior-disjoint tiling of [th_lo, th_hi] x [c_lo, c_hi].
    Returns (True, stats_dict) or raises ValueError on any defect.
    """
    if not boxes:
        raise ValueError("empty box list")
    target_area = (th_hi - th_lo) * (c_hi - c_lo)
    if target_area <= 0:
        raise ValueError("non-positive target domain")

    c_coords = set()
    area_sum = Fraction(0)
    min_w_th = None
    min_w_c = None
    max_w_th = None
    max_w_c = None

    for idx, (ta, tb, ca, cb) in enumerate(boxes):
        if not (th_lo <= ta < tb <= th_hi):
            raise ValueError(f"box {idx} theta out of bounds: [{ta}, {tb}]")
        if not (c_lo <= ca < cb <= c_hi):
            raise ValueError(f"box {idx} c out of bounds: [{ca}, {cb}]")
        c_coords.add(ca)
        c_coords.add(cb)
        wt = tb - ta
        wc = cb - ca
        area_sum += wt * wc
        if min_w_th is None or wt < min_w_th: min_w_th = wt
        if max_w_th is None or wt > max_w_th: max_w_th = wt
        if min_w_c is None or wc < min_w_c: min_w_c = wc
        if max_w_c is None or wc > max_w_c: max_w_c = wc

    if area_sum != target_area:
        raise ValueError(f"area mismatch: sum={area_sum} != target={target_area}")

    cs = sorted(c_coords)
    if cs[0] != c_lo or cs[-1] != c_hi:
        raise ValueError(f"c boundary mismatch: [{cs[0]}, {cs[-1]}] != [{c_lo}, {c_hi}]")

    # Sweep-line across all elementary horizontal c-strips [cs[j], cs[j+1]]
    n_strips = len(cs) - 1
    # Bucket boxes by starting/ending strip index for O(N log N) sweep
    c_to_idx = {v: i for i, v in enumerate(cs)}
    add_at = [[] for _ in range(n_strips)]
    rem_at = [[] for _ in range(n_strips + 1)]
    for idx, (ta, tb, ca, cb) in enumerate(boxes):
        add_at[c_to_idx[ca]].append((ta, tb, idx))
        rem_at[c_to_idx[cb]].append((ta, tb, idx))

    active = {}
    for j in range(n_strips):
        for ta, tb, idx in rem_at[j]:
            del active[idx]
        for ta, tb, idx in add_at[j]:
            active[idx] = (ta, tb)
        spans = sorted(active.values())
        if not spans or spans[0][0] != th_lo or spans[-1][1] != th_hi:
            raise ValueError(f"theta boundary mismatch on c-strip [{cs[j]}, {cs[j+1]}]")
        for (a1, b1), (a2, b2) in zip(spans, spans[1:]):
            if b1 != a2:
                kind = "gap" if b1 < a2 else "overlap"
                raise ValueError(f"theta {kind} on c-strip [{cs[j]}, {cs[j+1]}]: {b1} vs {a2}")

    return True, {
        "n_boxes": len(boxes),
        "n_c_strips": n_strips,
        "th_lo": str(th_lo), "th_hi": str(th_hi),
        "c_lo": str(c_lo), "c_hi": str(c_hi),
        "p_lo": str((1 + c_lo) / 2), "p_hi": str((1 + c_hi) / 2),
        "min_w_th": str(min_w_th), "max_w_th": str(max_w_th),
        "min_w_c": str(min_w_c), "max_w_c": str(max_w_c),
        "exact_area_match": True,
    }


def run_negative_controls(boxes, th_lo: Fraction, th_hi: Fraction, c_lo: Fraction, c_hi: Fraction):
    """Run 4 mandatory negative controls and assert all 4 are rejected."""
    results = {}
    # 1. Drop first box
    try:
        verify_2d_exact_tiling(boxes[1:], th_lo, th_hi, c_lo, c_hi)
        raise AssertionError("dropped_leaf accepted!")
    except ValueError as e:
        results["dropped_leaf"] = str(e)
    # 2. Tiny theta gap (1e-12)
    b2 = list(boxes)
    ta, tb, ca, cb = b2[0]
    b2[0] = (ta, tb - Fraction(1, 10**12), ca, cb)
    try:
        verify_2d_exact_tiling(b2, th_lo, th_hi, c_lo, c_hi)
        raise AssertionError("theta_gap accepted!")
    except ValueError as e:
        results["theta_gap"] = str(e)
    # 3. Tiny c gap (1e-12)
    b3 = list(boxes)
    b3[0] = (ta, tb, ca, cb - Fraction(1, 10**12))
    try:
        verify_2d_exact_tiling(b3, th_lo, th_hi, c_lo, c_hi)
        raise AssertionError("c_gap accepted!")
    except ValueError as e:
        results["c_gap"] = str(e)
    # 4. Duplicate / overlap
    try:
        verify_2d_exact_tiling(list(boxes) + [boxes[0]], th_lo, th_hi, c_lo, c_hi)
        raise AssertionError("overlap accepted!")
    except ValueError as e:
        results["overlap"] = str(e)
    # 5. Area-preserving simultaneous gap + overlap (shift one interior box by delta without changing total area!)
    if len(boxes) >= 2:
        b5 = list(boxes)
        ta0, tb0, ca0, cb0 = b5[0]
        shift = min((tb0 - ta0) / 4, Fraction(1, 10**9))
        if tb0 + shift <= th_hi:
            b5[0] = (ta0 + shift, tb0 + shift, ca0, cb0)
        else:
            b5[0] = (ta0 - shift, tb0 - shift, ca0, cb0)
        try:
            verify_2d_exact_tiling(b5, th_lo, th_hi, c_lo, c_hi)
            raise AssertionError("equal_area_gap_overlap accepted!")
        except ValueError as e:
            results["equal_area_gap_overlap"] = str(e)
    return results


if __name__ == "__main__":
    # Self-test on a non-uniform 2D quadtree tiling of [0, 3927/2500] x [2195/10000, 2510/10000]
    TH_HI = Fraction(3927, 2500)
    assert arb(TH_HI.numerator) / arb(TH_HI.denominator) > arb.pi() / arb(2), "TH_HI must exceed pi/2!"
    C_LO, C_HI = Fraction(2195, 10000), Fraction(2510, 10000)
    C_MID = Fraction(2300, 10000)
    TH_MID = Fraction(1, 2)
    sample = [
        (Fraction(0), TH_MID, C_LO, C_MID),
        (Fraction(0), TH_MID, C_MID, C_HI),
        (TH_MID, TH_HI, C_LO, C_HI),
    ]
    ok, stats = verify_2d_exact_tiling(sample, Fraction(0), TH_HI, C_LO, C_HI)
    neg = run_negative_controls(sample, Fraction(0), TH_HI, C_LO, C_HI)
    print("SELF-TEST PASS:", json.dumps({"stats": stats, "neg_controls": neg}, indent=2))
