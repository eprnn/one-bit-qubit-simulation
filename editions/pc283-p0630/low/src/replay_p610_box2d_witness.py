#!/usr/bin/env python3
"""
100% SOLVER-FREE INDEPENDENT 180-BIT ARB + EXACT RATIONAL 2D (theta, c)-BOX WITNESS REPLAYER
=============================================================================================
ZERO scipy, ZERO numpy, ZERO max-flow, ZERO LP, ZERO binary64 in ANY acceptance check!

Given ONLY:
  1. Frozen exact-rational correlated Protocol 0 law JSON (law_p610_L16.json, c_0 = 11/50)
  2. Exported 2D-box witness JSON (or .json.gz) for ([th_a, th_b] cap [0, pi/2]) x [c_a, c_b]

Independently verifies from scratch in 180-bit flint.arb + exact Python Fractions/BigInt:
  1. Frozen law validity, unit pair-weight sum, strict marginal headroom W_r > E_{0,r}.
  2. Shifted-center target (th_0, c_star) with exact universal Cauchy-Schwarz cap R(t),
     exact branch-1 endpoint lower bound, and joint sub-box 2D modulus eps_r^hi.
  3. Exact unit mass sum_r (G_cap_r - F*_{th_0, c_star, r}(G_cap_r)) containing 1.
  4. Every band's dyadic breakpoints, monotone slopes, Mode-U / Mode-S tangent inequalities,
     top slope g_last >= gmax_r^hi, and Canonical Prefix Zero-Spike supply sum.
  5. Exact rational base-flow bounds 0 <= r_int[e]/2^45 <= Q_e on EVERY expanded edge,
     zero outflow at zero-slope nodes, ordered tiny-node reservations, BigInt sub-flow
     conservation/demands, and 180-bit Arb edgewise capacity on EVERY nonzero used edge!
"""

import copy
import gzip
import json
import sys
import time
from fractions import Fraction
from flint import arb, ctx

from arb_fstar_exact import arb_max0
from arb_fstar_shifted import BandArbCacheShifted

ctx.prec = 180


def frac_to_arb(fr: Fraction) -> arb:
    return arb(fr.numerator) / arb(fr.denominator)


def arb_ceil_int(x: arb) -> int:
    z = arb(0)
    if x <= z:
        return 0
    u = x.upper()
    k = int(float(u.ceil().mid()))
    if k < 0:
        k = 0
    while not (arb(k) >= x):
        k += 1
    while k > 0 and (arb(k - 1) >= x):
        k -= 1
    assert arb(k) >= x and (k == 0 or not (arb(k - 1) >= x))
    return k


def int_B_arb(a: arb, c: arb, s: arb) -> arb:
    if a == arb(0):
        return arb(0)
    return arb(0.5) * a * (s * s + c * c * a * a).sqrt() + (s * s / (arb(2) * c)) * (c * a / s).asinh()


def _arb_R_ratio(c0: arb, s0: arb, cs: arb, ss: arb, t: arb) -> arb:
    if cs == c0:
        return arb(1)
    num = (ss * ss + cs * cs * t * t).sqrt() + cs * t
    den = (s0 * s0 + c0 * c0 * t * t).sqrt() + c0 * t
    return num / den


def arb_band_max_rho_shifted_upper(c0: arb, s0: arb, cs: arb, ss: arb, t_lo: arb, t_hi: arb, E_r: arb, theta_0: arb, n_sub: int = 8) -> arb:
    sin_th = theta_0.sin()
    cos_th = theta_0.cos()
    ss_sin = ss * sin_th
    z = arb(0); p1 = arb(1)
    if t_hi > z:
        B0_hi = (s0 * s0 + c0 * c0 * t_hi * t_hi).sqrt()
        b1 = (E_r * (arb(2) * cs * t_hi) / (B0_hi + c0 * t_hi)).upper()
    else:
        b1 = z
    band_cap = (E_r * _arb_R_ratio(c0, s0, cs, ss, t_lo).upper().max(_arb_R_ratio(c0, s0, cs, ss, t_hi).upper())).upper()

    def eval_box(a: arb, b: arb):
        B0_a = (s0 * s0 + c0 * c0 * a * a).sqrt()
        den_lo = (B0_a + c0 * a).lower()
        a_min = min(abs(a), abs(b)) if (a * b >= z) else z
        a_max = max(abs(a), abs(b))
        sq_hi = (p1 - a_min * a_min).sqrt().upper() if a_min < p1 else z
        num2_hi = arb_max0(cs * b + ss_sin * sq_hi + a_max * cos_th).upper()
        box_cap = (E_r * _arb_R_ratio(c0, s0, cs, ss, a).upper().max(_arb_R_ratio(c0, s0, cs, ss, b).upper())).upper()
        ub = (E_r * num2_hi / den_lo).upper().min(box_cap)
        m = (a + b) * arb(0.5)
        sq_m = (p1 - m * m).sqrt() if abs(m) < p1 else z
        B0_m = (s0 * s0 + c0 * c0 * m * m).sqrt()
        den_m = B0_m + c0 * m
        n2_m = arb_max0(cs * m + ss_sin * sq_m + abs(m) * cos_th)
        lb = (E_r * n2_m / den_m).lower()
        return ub, lb

    dt = (t_hi - t_lo) / arb(n_sub)
    boxes = []
    best_lb = b1
    for k in range(n_sub):
        a = t_lo + dt * arb(k)
        b = t_lo + dt * arb(k + 1) if k + 1 < n_sub else t_hi
        ub, lb = eval_box(a, b)
        if lb > best_lb:
            best_lb = lb
        boxes.append((ub, a, b))
    for _ in range(28):
        idx = max(range(len(boxes)), key=lambda i: float(boxes[i][0]))
        ub, a, b = boxes[idx]
        if float(ub - best_lb) < 1e-9 or float(b - a) < 1e-12:
            break
        boxes.pop(idx)
        m = (a + b) * arb(0.5)
        for aa, bb in ((a, m), (m, b)):
            u2, l2 = eval_box(aa, bb)
            if l2 > best_lb:
                best_lb = l2
            if u2 >= best_lb:
                boxes.append((u2, aa, bb))
    max_ub = max((x[0] for x in boxes), default=b1)
    return max_ub.max(b1).min(band_cap)


def arb_band_min_rho_shifted_lower(c0: arb, s0: arb, cs: arb, ss: arb, t_lo: arb, t_hi: arb, E_r: arb, theta_0: arb, n_sub: int = 32) -> arb:
    z = arb(0); p1 = arb(1)
    sin_th = theta_0.sin()
    cos_th = theta_0.cos()
    ss_sin = ss * sin_th
    if t_hi <= z:
        if cos_th <= cs or t_hi == z:
            return z
        at_min = -t_hi
        sq_max = (p1 - at_min * at_min).sqrt() if at_min < p1 else z
        num_lo = arb_max0(at_min * (cos_th - cs) - ss_sin * sq_max)
        if num_lo <= z:
            return z
        B0_hi = (s0 * s0 + c0 * c0 * t_hi * t_hi).sqrt()
        return (E_r * num_lo / (B0_hi + c0 * t_hi)).lower().max(z)
    if t_lo < z:
        return z
    dt = (t_hi - t_lo) / arb(n_sub)
    best_lo = None
    for k in range(n_sub):
        a = t_lo + dt * arb(k)
        b = t_lo + dt * arb(k + 1) if k + 1 < n_sub else t_hi
        B0_a = (s0 * s0 + c0 * c0 * a * a).sqrt()
        v1_lo = (E_r * (arb(2) * cs * a) / (B0_a + c0 * a)).lower()
        B0_b = (s0 * s0 + c0 * c0 * b * b).sqrt()
        den_hi = (B0_b + c0 * b).upper()
        sq_a = (p1 - a * a).sqrt() if a < p1 else z
        min_abs_D = arb_max0(a * cos_th - ss_sin * sq_a)
        v2_lo = (E_r * (cs * a + min_abs_D) / den_hi).lower()
        seg_lo = v1_lo.max(v2_lo).max(z)
        if best_lo is None or seg_lo < best_lo:
            best_lo = seg_lo
    return best_lo if best_lo is not None else z


def arb_eps_box2d_upper(
    c0: arb, s0: arb, cs: arb, ss: arb,
    t_lo: arb, t_hi: arb, E_r: arb,
    th_a: arb, th_b: arb, h_th: arb,
    c_a: arb, c_b: arb, h_c: arb, n_sub: int = 16
) -> arb:
    z = arb(0); p1 = arb(1); half_pi = arb.pi() / arb(2)
    ta_cl = th_a.lower().max(z)
    tb_cl = th_b.upper().min(half_pi)
    ca_th = ta_cl.cos().upper()
    cb_th = tb_cl.cos().lower()
    sb_th = tb_cl.sin().upper()
    chord_h = (arb(2) * (h_th * arb(0.5)).sin()).upper()

    assert c_a > z and c_b < p1
    s_lo_J = (p1 - c_b * c_b).sqrt().lower()
    s_hi_J = (p1 - c_a * c_a).sqrt().upper()
    cs_hi_J = (c_b / s_lo_J).upper()

    dt = (t_hi - t_lo) / arb(n_sub)
    best_tot = z
    for k in range(n_sub):
        a = t_lo + dt * arb(k)
        b = t_lo + dt * arb(k + 1) if k + 1 < n_sub else t_hi
        B0_a = (s0 * s0 + c0 * c0 * a * a).sqrt()
        den_lo = (B0_a + c0 * a).lower()

        a_min = min(abs(a), abs(b)) if (a * b >= z) else z
        a_max = max(abs(a), abs(b))
        sq_hi = (p1 - a_min * a_min).sqrt().upper() if a_min < p1 else z

        th_act = (E_r * ss * h_th / den_lo).upper()
        th_crd = (E_r * (ss * ca_th * sq_hi + a_max * sb_th) * chord_h / den_lo).upper()
        if b <= z and (ss * sb_th * sq_hi + a_max * ca_th).upper() <= (cs * a_min).lower():
            th_box = z
        elif a >= z and (ss * sb_th * sq_hi + b * ca_th).upper() <= (cs * a).lower():
            th_box = z
        else:
            th_box = th_act.min(th_crd)

        if h_c <= z:
            c_box = z
        elif b <= z:
            if (s_hi_J * sb_th * sq_hi + a_max * ca_th).upper() <= (c_a * a_min).lower():
                c_box = z
            else:
                c_box = (E_r * (a_max + cs_hi_J * sb_th * sq_hi) * h_c / den_lo).upper()
        else:
            term2 = (b + cs_hi_J * sb_th * sq_hi).upper()
            if (a * cb_th - s_hi_J * sb_th * sq_hi).lower() >= (c_b * b).upper():
                c_box = (E_r * term2 * h_c / den_lo).upper()
            else:
                term1 = (arb(2) * b).upper()
                c_box = (E_r * term1.max(term2) * h_c / den_lo).upper()

        tot_k = (th_box + c_box).upper()
        if tot_k > best_tot:
            best_tot = tot_k

    return best_tot


def load_json_auto(path: str):
    if path.endswith(".gz"):
        with gzip.open(path, "rt", encoding="utf-8") as f:
            return json.load(f)
    with open(path, "r", encoding="utf-8") as f:
        return json.load(f)


def replay_box2d_witness(law_path: str, witness: dict) -> tuple[bool, dict]:
    t0 = time.time()
    try:
        J = load_json_auto(law_path)
        p_frac = Fraction(J["p"])
        c_frac = Fraction(J["c"])
        if c_frac != 2 * p_frac - 1:
            return False, {"reason": "bad_p_c"}
        L = int(J["L"])
        n_bands = int(J["n_bands"])
        if n_bands != 2 * L:
            return False, {"reason": "bad_n_bands"}
        c_a = frac_to_arb(c_frac)
        s_a = (arb(1) - c_a * c_a).sqrt()

        t_den = int(J["t_edges_denom"])
        t_fracs = [Fraction(int(x), t_den) for x in J["t_edges_num"]]
        if len(t_fracs) != n_bands + 1 or t_fracs[0] != -1 or t_fracs[L] != 0 or t_fracs[-1] != 1:
            return False, {"reason": "bad_t_edges"}
        for k in range(n_bands):
            if not (t_fracs[k] < t_fracs[k + 1]):
                return False, {"reason": "non_increasing_t_edges"}
        t_arbs = [frac_to_arb(fr) for fr in t_fracs]

        E_arbs = []
        for r in range(n_bands):
            tl, th_e = t_arbs[r], t_arbs[r + 1]
            if r < L:
                Er = (int_B_arb(-tl, c_a, s_a) - int_B_arb(-th_e, c_a, s_a)) - arb(0.5) * c_a * (tl * tl - th_e * th_e)
            else:
                Er = (int_B_arb(th_e, c_a, s_a) - int_B_arb(tl, c_a, s_a)) + arb(0.5) * c_a * (th_e * th_e - tl * tl)
            E_arbs.append(Er)

        w_den = int(J["w_denom"])
        edges = []
        w_fracs = []
        W_fracs = [Fraction(0) for _ in range(n_bands)]
        w_sum = Fraction(0)
        for r, sb, num in J["edges_nonzero"]:
            r, sb, num = int(r), int(sb), int(num)
            if not (0 <= r < sb < n_bands and num > 0):
                return False, {"reason": "bad_law_edge"}
            wf = Fraction(num, w_den)
            edges.append((r, sb))
            w_fracs.append(wf)
            W_fracs[r] += wf
            W_fracs[sb] += wf
            w_sum += wf
        if w_sum != Fraction(1):
            return False, {"reason": f"law_weights_sum_{w_sum}"}
        for r in range(n_bands):
            if not (frac_to_arb(W_fracs[r]) > E_arbs[r]):
                return False, {"reason": f"no_marginal_headroom_band_{r}"}

        # 2. Exact 2D box parameters [th_a, th_b] x [c_a, c_b]
        th_a_frac = Fraction(witness["th_a"])
        th_b_frac = Fraction(witness["th_b"])
        c_a_frac = Fraction(witness["c_a"])
        c_b_frac = Fraction(witness["c_b"])
        if not (Fraction(0) <= th_a_frac < th_b_frac):
            return False, {"reason": "bad_th_endpoints"}
        if not (Fraction(0) < c_a_frac <= c_b_frac < Fraction(1)):
            return False, {"reason": "bad_c_endpoints"}
        th_0_frac = (th_a_frac + th_b_frac) / 2
        h_th_frac = (th_b_frac - th_a_frac) / 2
        c_star_frac = (c_a_frac + c_b_frac) / 2
        h_c_frac = (c_b_frac - c_a_frac) / 2

        th_a = frac_to_arb(th_a_frac); th_b = frac_to_arb(th_b_frac)
        th_0 = frac_to_arb(th_0_frac); h_th = frac_to_arb(h_th_frac)
        c_a_a = frac_to_arb(c_a_frac); c_b_a = frac_to_arb(c_b_frac)
        cs = frac_to_arb(c_star_frac); h_c = frac_to_arb(h_c_frac)
        ss = (arb(1) - cs * cs).sqrt()
        if not (th_0 <= arb.pi() / arb(2)):
            return False, {"reason": "th_0_gt_half_pi"}
        arb_tol = float(witness.get("arb_tol", 1e-8))

        band_xs_hex = witness["band_xs_hex"]
        band_sl_hex = witness["band_sl_hex"]
        band_mode_u = witness["band_mode_u"]
        if len(band_xs_hex) != n_bands or len(band_sl_hex) != n_bands or len(band_mode_u) != n_bands:
            return False, {"reason": "bad_band_array_lengths"}

        # 3. Independent 180-bit Arb verification of every band envelope!
        eps_hi_arbs = []
        band_d_fracs = []
        band_d_arbs = []
        band_q_arbs = []
        band_sup_arbs = []
        band_zero_mask = []
        tot_q_check = arb(0)

        for r in range(n_bands):
            sgn = -1 if r < L else +1
            Er = E_arbs[r]
            tl, th_e = t_arbs[r], t_arbs[r + 1]
            eps_r = arb_eps_box2d_upper(c_a, s_a, cs, ss, tl, th_e, Er, th_a, th_b, h_th, c_a_a, c_b_a, h_c, n_sub=16)
            gmin_r = arb_band_min_rho_shifted_lower(c_a, s_a, cs, ss, tl, th_e, Er, th_0, n_sub=32)
            gmax_r = arb_band_max_rho_shifted_upper(c_a, s_a, cs, ss, tl, th_e, Er, th_0, n_sub=8)
            eps_hi_arbs.append(eps_r)

            bcache = BandArbCacheShifted(c_a, s_a, cs, ss, tl, th_e, Er, th_0, sgn, n_init=None)
            G_cap = Er if (c_star_frac == c_frac) else (gmax_r.upper() + arb(1e-9))
            fs_Gcap = bcache.F_star(G_cap, tol=arb_tol, max_splits=350)
            q_b0 = G_cap - fs_Gcap
            tot_q_check += q_b0

            x_fracs = [Fraction(float.fromhex(hx)) for hx in band_xs_hex[r]]
            sl_fracs = [Fraction(float.fromhex(hx)) for hx in band_sl_hex[r]]
            m_r = len(x_fracs) - 1
            if m_r < 1 or len(sl_fracs) != m_r - 1:
                return False, {"reason": f"bad_band_len r={r}"}
            if x_fracs[0] != Fraction(0) or x_fracs[-1] != Fraction(1):
                return False, {"reason": f"bad_band_endpoints r={r}"}
            d_fracs = [x_fracs[k + 1] - x_fracs[k] for k in range(m_r)]
            if any(df <= 0 for df in d_fracs) or sum(d_fracs, Fraction(0)) != Fraction(1):
                return False, {"reason": f"bad_band_deltas r={r}"}
            for k in range(m_r - 1):
                if sl_fracs[k] < 0 or (k > 0 and sl_fracs[k - 1] > sl_fracs[k]):
                    return False, {"reason": f"non_monotone_slopes r={r} k={k}"}

            x_arbs = [frac_to_arb(xf) for xf in x_fracs]
            d_arbs = [frac_to_arb(df) for df in d_fracs]
            g_arbs = [frac_to_arb(gf) for gf in sl_fracs]

            use_mode_u = bool(band_mode_u[r])
            if use_mode_u:
                if not (gmin_r >= eps_r and gmin_r > arb(0)):
                    return False, {"reason": f"mode_u_invalid r={r}"}
                dm_hi = eps_r
                fs_eps = arb(0)
            else:
                fs_eps = bcache.F_star(eps_r, tol=arb_tol, max_splits=350) if eps_r > arb(0) else arb(0)
                dm_hi = arb_max0(eps_r - fs_eps).upper()

            cum_y = arb(0)
            q_band_arbs = []
            for k in range(m_r - 1):
                gk = g_arbs[k]
                qk = gk * d_arbs[k]
                cum_y += qk
                q_band_arbs.append(qk)
                c_tilde = gk * x_arbs[k + 1] - cum_y
                if use_mode_u:
                    if gk <= gmin_r:
                        req_c = arb(0)
                    else:
                        req_c = arb_max0(bcache.F_star(gk, tol=arb_tol * 5.0, max_splits=300)).upper()
                        if not (c_tilde >= req_c):
                            req_c = arb_max0(bcache.F_star(gk, tol=arb_tol * 0.5, max_splits=600)).upper()
                    if not (c_tilde >= req_c):
                        return False, {"reason": f"mode_u_tangent_fail r={r} k={k}"}
                else:
                    if sl_fracs[k] == Fraction(0):
                        if not (c_tilde >= arb(0)):
                            return False, {"reason": f"mode_s_zero_tangent_fail r={r} k={k}"}
                    elif gk >= gmax_r:
                        if not (c_tilde >= gk - q_b0.lower()):
                            return False, {"reason": f"mode_s_split_top_fail r={r} k={k}"}
                        if eps_r > arb(0) and dm_hi > arb(0):
                            if not ((arb(1) - x_arbs[k + 1]) * eps_r >= dm_hi):
                                return False, {"reason": f"mode_s_xstar_fail r={r} k={k}"}
                    else:
                        if gk + eps_r <= gmin_r:
                            req_c = arb(0)
                        else:
                            fs_ge = bcache.F_star(gk + eps_r, tol=arb_tol * 5.0, max_splits=300)
                            req_c = arb_max0(fs_ge - fs_eps).upper()
                            if not (c_tilde >= req_c):
                                fs_ge = bcache.F_star(gk + eps_r, tol=arb_tol * 0.5, max_splits=600)
                                req_c = arb_max0(fs_ge - fs_eps).upper()
                        if not (c_tilde >= req_c):
                            return False, {"reason": f"mode_s_tangent_fail r={r} k={k}"}

            q_last = q_b0 - cum_y
            g_last = q_last / d_arbs[-1]
            if not (g_last >= gmax_r):
                fs_Gcap = bcache.F_star(G_cap, tol=arb_tol * 0.25, max_splits=600)
                q_b0 = G_cap - fs_Gcap
                q_last = q_b0 - cum_y
                g_last = q_last / d_arbs[-1]
            if not (g_last >= gmax_r):
                return False, {"reason": f"top_slope_too_low r={r}"}
            q_band_arbs.append(q_last)

            if use_mode_u:
                sup_r_arbs = [(eps_r * d_arbs[k]).upper() for k in range(m_r)]
            else:
                pos_int = [k for k in range(m_r - 1) if sl_fracs[k] > Fraction(0)]
                if pos_int:
                    tot_d_pos = sum((d_arbs[k] for k in pos_int), arb(0))
                    sup_r_arbs = [arb(0)] * m_r
                    tot_sup = arb(0)
                    for k in pos_int[:-1]:
                        sk = (dm_hi * d_arbs[k] / tot_d_pos).upper()
                        sup_r_arbs[k] = sk
                        tot_sup += sk
                    rem_k = (arb_max0(dm_hi - tot_sup.lower()) + arb(1e-40)).upper()
                    sup_r_arbs[pos_int[-1]] = rem_k
                    tot_sup += rem_k
                    if not (tot_sup >= dm_hi):
                        return False, {"reason": f"mode_s_supply_sum_fail r={r}"}
                elif eps_r > arb(0) and dm_hi > arb(0) and ((arb(1) - x_arbs[-2]) * eps_r >= dm_hi):
                    sup_r_arbs = [arb(0)] * (m_r - 1) + [dm_hi]
                elif m_r >= 2:
                    D_r_hi = ((g_last - g_arbs[-2]) * d_arbs[-1]).upper().max(dm_hi)
                    sup_r_arbs = [arb(0)] * (m_r - 1) + [D_r_hi]
                else:
                    sup_r_arbs = [q_b0.upper()]

            band_d_fracs.append(d_fracs)
            band_d_arbs.append(d_arbs)
            band_q_arbs.append(q_band_arbs)
            band_sup_arbs.append(sup_r_arbs)
            band_zero_mask.append([sl_fracs[k] == Fraction(0) for k in range(m_r - 1)] + [False])

        if not (arb(1) in tot_q_check):
            return False, {"reason": f"total_target_mass_ne_1 {tot_q_check}"}

        # 4. Flatten nodes & verify exact rational base-flow edge bounds on EVERY expanded edge!
        offs = [0]
        da_fracs_flat = []; da_arbs_flat = []; q_arbs_flat = []; sup_arbs_flat = []; is_zero_slope = []; bn = []
        for r in range(n_bands):
            m_r = len(band_d_fracs[r])
            for k in range(m_r):
                da_fracs_flat.append(band_d_fracs[r][k])
                da_arbs_flat.append(band_d_arbs[r][k])
                q_arbs_flat.append(band_q_arbs[r][k])
                sup_arbs_flat.append(band_sup_arbs[r][k])
                is_zero_slope.append(band_zero_mask[r][k])
                bn.append(r)
            offs.append(len(da_fracs_flat))
        N = len(da_fracs_flat)

        f_scale_pow2 = int(witness["f_scale_pow2"])
        if f_scale_pow2 <= 0:
            return False, {"reason": "bad_f_scale_pow2"}
        F_SCALE = 1 << f_scale_pow2
        F_SCALE_ARB = arb(F_SCALE)
        r_int_list = witness["r_int"]
        is_full_list = witness["is_full_uv"]
        n_ge = sum(len(band_d_fracs[r]) * len(band_d_fracs[sb]) for r, sb in edges)
        if len(r_int_list) != n_ge or len(is_full_list) != n_ge:
            return False, {"reason": f"bad_edge_vector_len {len(r_int_list)} != {n_ge}"}

        eu = []; ev = []; ep = []; edge_map = {}; net_r_int = [0] * N
        in_edges_by_target = [[] for _ in range(N)]
        ei = 0
        for idx, (r, sb) in enumerate(edges):
            wf = w_fracs[idx]
            or_, os_ = offs[r], offs[sb]
            nr, ns = len(band_d_fracs[r]), len(band_d_fracs[sb])
            for iu in range(nr):
                u = or_ + iu
                wdu = wf * da_fracs_flat[u]
                for iv in range(ns):
                    v = os_ + iv
                    Q_e_frac = wdu * da_fracs_flat[v]
                    raw_r = r_int_list[ei]; raw_full = is_full_list[ei]
                    if type(raw_r) is not int or type(raw_full) is not int or raw_full not in (0, 1):
                        return False, {"reason": f"bad_edge_int_or_full_flag e={ei}"}
                    if is_zero_slope[u] and is_zero_slope[v]:
                        return False, {"reason": f"positive_edge_between_two_zero_slope_nodes e={ei}"}
                    expected_full = 1 if (is_zero_slope[v] and not is_zero_slope[u]) else 0
                    if raw_full != expected_full:
                        return False, {"reason": f"is_full_mismatch e={ei}"}
                    if raw_full == 0:
                        if raw_r < 0 or Fraction(raw_r, F_SCALE) > Q_e_frac:
                            return False, {"reason": f"r_int_out_of_exact_Q_bounds e={ei}"}
                        if is_zero_slope[u] and raw_r != 0:
                            return False, {"reason": f"nonzero_outflow_at_zero_slope e={ei}"}
                        net_r_int[u] += raw_r
                        net_r_int[v] -= raw_r
                    eu.append(u); ev.append(v); ep.append(idx)
                    edge_map[(u, v)] = ei
                    in_edges_by_target[v].append((ei, True, u))
                    in_edges_by_target[u].append((ei, False, v))
                    ei += 1

        def exact_base_dir_cap_arb(edge_i: int, forward_uv: bool) -> arb:
            u_e, v_e = eu[edge_i], ev[edge_i]
            Q_e = frac_to_arb(w_fracs[ep[edge_i]] * da_fracs_flat[u_e] * da_fracs_flat[v_e])
            if is_full_list[edge_i] == 1:
                return Q_e if forward_uv else arb(0)
            r_a = arb(int(r_int_list[edge_i])) / F_SCALE_ARB
            return r_a if forward_uv else (Q_e - r_a)

        # 5. Pure 180-bit Arb node residuals, supplies, and complementary 2D-box demands!
        W_below_frac = [Fraction(0) for _ in range(n_bands)]
        for idx, (r, sb) in enumerate(edges): W_below_frac[sb] += w_fracs[idx]
        zero_frac_band = [
            sum((band_d_fracs[r][k] for k in range(len(band_d_fracs[r])) if band_zero_mask[r][k]), Fraction(0))
            for r in range(n_bands)
        ]
        W_above_zero_frac = [Fraction(0) for _ in range(n_bands)]
        W_below_zero_frac = [Fraction(0) for _ in range(n_bands)]
        for idx, (r, sb) in enumerate(edges):
            W_above_zero_frac[r] += w_fracs[idx] * zero_frac_band[sb]
            W_below_zero_frac[sb] += w_fracs[idx] * zero_frac_band[r]

        res_hi_arbs = [arb(0)] * N; res_lo_neg_arbs = [arb(0)] * N; tot_out_arb = arb(0)
        for u in range(N):
            r_u = bn[u]
            if is_zero_slope[u]:
                out_u_arb = (arb(net_r_int[u]) / F_SCALE_ARB) + da_arbs_flat[u] * frac_to_arb(W_below_zero_frac[r_u])
            else:
                out_u_arb = (arb(net_r_int[u]) / F_SCALE_ARB) + da_arbs_flat[u] * frac_to_arb(W_below_frac[r_u] + W_above_zero_frac[r_u])
            tot_out_arb += out_u_arb
            res_u = out_u_arb - q_arbs_flat[u]
            res_hi_arbs[u] = arb_max0(res_u).upper()
            res_lo_neg_arbs[u] = arb_max0(-res_u).upper()
        if not (arb(1) in tot_out_arb):
            return False, {"reason": f"total_base_outflow_ne_1 {tot_out_arb}"}

        sup_in_arbs = [(res_hi_arbs[u] + sup_arbs_flat[u]).upper() for u in range(N)]
        dem_out_rem_arbs = [(res_lo_neg_arbs[v] + da_arbs_flat[v] * eps_hi_arbs[bn[v]]).upper() for v in range(N)]

        # 6. Exact ordered tiny-node reservation audit
        tf_arbs = [arb(0)] * N
        for entry in witness.get("tiny_ops", []):
            v_tiny = int(entry[0]); tf_fr = Fraction(entry[1])
            if not (0 <= v_tiny < N) or tf_arbs[v_tiny] > arb(0):
                return False, {"reason": f"bad_or_dup_tiny_node v={v_tiny}"}
            if not (Fraction(0) < tf_fr < Fraction(1, 10)):
                return False, {"reason": f"tiny_tf_out_of_range v={v_tiny}"}
            tf_v = frac_to_arb(tf_fr)
            in_caps = []; tot_in_arb = arb(0)
            for edge_i, is_fwd, src_u in in_edges_by_target[v_tiny]:
                c_a = exact_base_dir_cap_arb(edge_i, is_fwd)
                if c_a.lower() > arb(0):
                    if tf_arbs[src_u] > arb(0):
                        return False, {"reason": f"tiny_conflict_already_collapsed v={v_tiny} src={src_u}"}
                    in_caps.append((src_u, c_a)); tot_in_arb += c_a.lower()
            if not (tf_v * tot_in_arb.lower() >= dem_out_rem_arbs[v_tiny]):
                return False, {"reason": f"tiny_reservation_insufficient v={v_tiny}"}
            tf_arbs[v_tiny] = tf_v
            for src_u, c_a in in_caps:
                dem_out_rem_arbs[src_u] = (dem_out_rem_arbs[src_u] + (tf_v * c_a.lower()).upper()).upper()
            dem_out_rem_arbs[v_tiny] = arb(0)

        def exact_rem_dir_cap_arb(u_e: int, v_e: int):
            if u_e < v_e:
                ei_k = edge_map.get((u_e, v_e))
                if ei_k is None: return None
                c_base = exact_base_dir_cap_arb(ei_k, True)
            else:
                ei_k = edge_map.get((v_e, u_e))
                if ei_k is None: return None
                c_base = exact_base_dir_cap_arb(ei_k, False)
            tf_v = tf_arbs[v_e]
            return ((arb(1) - tf_v) * c_base.lower()).lower() if tf_v > arb(0) else c_base.lower()

        # 7. Sub-flow conservation & 180-bit Arb edgewise capacity verification
        SC_SUB_INT = int(witness["sc_sub_int"])
        if SC_SUB_INT <= 0: return False, {"reason": "bad_sc_sub_int"}
        SC_SUB_ARB = arb(SC_SUB_INT)
        H = int(witness["H"])
        if not (0 <= H < N): return False, {"reason": "bad_hub_H"}
        mode = str(witness["mode"])

        def check_triples(triples, name: str):
            out_d = [0] * N; in_d = [0] * N; emap = {}
            for item in triples:
                u, v, val = int(item[0]), int(item[1]), int(item[2])
                if not (0 <= u < N and 0 <= v < N and u != v and val > 0):
                    return False, f"invalid_triple_{name}"
                if (u, v) not in edge_map and (v, u) not in edge_map:
                    return False, f"non_base_edge_{name}_{u}_{v}"
                if (u, v) in emap:
                    return False, f"duplicate_edge_{name}_{u}_{v}"
                emap[(u, v)] = val; out_d[u] += val; in_d[v] += val
            return True, (out_d, in_d, emap)

        ok1, d1 = check_triples(witness["F_in"], "F_in")
        if not ok1: return False, {"reason": d1}
        ok2, d2 = check_triples(witness["F_out"], "F_out")
        if not ok2: return False, {"reason": d2}
        ok3, d3 = check_triples(witness["F_cyc"], "F_cyc")
        if not ok3: return False, {"reason": d3}
        out_1, in_1, emap_1 = d1; out_2, in_2, emap_2 = d2; out_3, in_3, emap_3 = d3
        C_H_arb = (sup_in_arbs[H] + dem_out_rem_arbs[H]).upper()

        if mode == "sequential_disjoint":
            for u in range(N):
                if u == H: continue
                req_in_u = arb_ceil_int(sup_in_arbs[u] * SC_SUB_ARB)
                if out_1[u] - in_1[u] < req_in_u:
                    return False, {"reason": f"F_in_demand_fail u={u}"}
                req_out_u = arb_ceil_int(dem_out_rem_arbs[u] * SC_SUB_ARB)
                if in_2[u] - out_2[u] < req_out_u:
                    return False, {"reason": f"F_out_demand_fail u={u}"}
                if out_3[u] != in_3[u]:
                    return False, {"reason": f"F_cyc_conservation_fail u={u}"}
            req_cyc = arb_ceil_int(C_H_arb * SC_SUB_ARB)
            if out_3[H] != in_3[H] or out_3[H] < req_cyc:
                return False, {"reason": f"F_cyc_hub_fail"}
            tot_used = {}
            for em in (emap_1, emap_2, emap_3):
                for key, val in em.items(): tot_used[key] = tot_used.get(key, 0) + val
            n_used_edges = len(tot_used)
            for (u_e, v_e), iv in tot_used.items():
                cap_lo = exact_rem_dir_cap_arb(u_e, v_e)
                if cap_lo is None or not (arb(iv) <= cap_lo * SC_SUB_ARB):
                    return False, {"reason": f"edge_cap_exceeded ({u_e},{v_e})"}
        else:
            return False, {"reason": f"unknown_mode_{mode}"}

        return True, {
            "th_a": str(th_a_frac), "th_b": str(th_b_frac),
            "c_a": str(c_a_frac), "c_b": str(c_b_frac),
            "N": N, "n_ge": n_ge, "H": H, "mode": mode, "sc_sub_int": SC_SUB_INT,
            "n_tiny_ops": len(witness.get("tiny_ops", [])),
            "n_used_edges": n_used_edges, "elapsed_s": round(time.time() - t0, 3),
        }
    except Exception as exc:
        return False, {"reason": f"exception: {type(exc).__name__}: {exc}"}


def run_tamper_negative_controls(law_path: str, witness: dict) -> dict:
    res = {}
    # 1. F_in - 1
    w1 = copy.deepcopy(witness)
    if w1["F_in"]:
        if w1["F_in"][0][2] > 1: w1["F_in"][0][2] -= 1
        else: w1["F_in"].pop(0)
        ok, info = replay_box2d_witness(law_path, w1)
        assert not ok, f"Tamper 1 passed: {info}"
        res["tamper_1_Fin_minus1"] = info["reason"]
    # 2. F_out - 1
    w2 = copy.deepcopy(witness)
    if w2["F_out"]:
        if w2["F_out"][0][2] > 1: w2["F_out"][0][2] -= 1
        else: w2["F_out"].pop(0)
        ok, info = replay_box2d_witness(law_path, w2)
        assert not ok, f"Tamper 2 passed: {info}"
        res["tamper_2_Fout_minus1"] = info["reason"]
    # 3. r_int > Q_e
    w3 = copy.deepcopy(witness)
    idx_nf = next(i for i, fl in enumerate(w3["is_full_uv"]) if fl == 0)
    w3["r_int"][idx_nf] += 10**15
    ok, info = replay_box2d_witness(law_path, w3)
    assert not ok, f"Tamper 3 passed: {info}"
    res["tamper_3_rint_gt_Qe"] = info["reason"]
    # 4. F_cyc capacity overflow
    w4 = copy.deepcopy(witness)
    if w4["F_cyc"]:
        w4["F_cyc"] = [[u, v, val * 10**9] for u, v, val in w4["F_cyc"]]
        ok, info = replay_box2d_witness(law_path, w4)
        assert not ok, f"Tamper 4 passed: {info}"
        res["tamper_4_Fcyc_cap_overflow"] = info["reason"]
    # 5. Claimed c-interval inflation (c_b += 1/100 without re-certifying!)
    w5 = copy.deepcopy(witness)
    w5["c_b"] = str(Fraction(w5["c_b"]) + Fraction(1, 100))
    ok, info = replay_box2d_witness(law_path, w5)
    assert not ok, f"Tamper 5 (c-interval inflation) passed: {info}"
    res["tamper_5_c_interval_inflation"] = info["reason"]
    return res


if __name__ == "__main__":
    if len(sys.argv) < 3:
        print("Usage: replay_p610_box2d_witness.py <law_json> <witness1.json[.gz]> [witness2 ...]")
        sys.exit(2)
    law_path = sys.argv[1]
    w_paths = sys.argv[2:]
    first_w = None
    for wp in w_paths:
        w = load_json_auto(wp)
        if first_w is None: first_w = w
        ok, info = replay_box2d_witness(law_path, w)
        print(f"  [{'REPLAY PASS!!' if ok else 'REPLAY FAIL  '}] {wp.split('/')[-1]} -> {info}", flush=True)
        if not ok: sys.exit(1)
    print("=== 5 MANDATORY TAMPER CONTROLS ===", flush=True)
    for k, v in run_tamper_negative_controls(law_path, first_w).items():
        print(f"  [REJECTED (GOOD!!)] {k:30s} -> {v}", flush=True)
    assert "scipy" not in sys.modules and "numpy" not in sys.modules
    print("  [PASS] Confirmed ZERO scipy/numpy loaded in sys.modules!", flush=True)
