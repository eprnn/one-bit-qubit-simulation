#!/usr/bin/env python3
"""
100% ZERO-SCIPY, ZERO-NUMPY 180-BIT FLINT.ARB + EXACT BIGINT GMP TWO-FACE 2D (theta, c)-BOX CERTIFIER & REPLAYER
WITH EXACT BAND-MASS TENT-DEBT LEMMA!
=================================================================================================================
Combines:
  1. Shifted-center fixed-Q 2D (theta, c)-box 180-bit Arb envelopes (exact universal Cauchy-Schwarz cap R(t),
     exact Branch-1 lower bound, joint sub-box active-branch + chord + Branch-1 dead-zone 2D modulus eps_r^hi).
  2. Exact Band-Mass Tent-Debt Lemma on every unclipped band r (where |D_{theta,c}(t,phi)| >= c|t| across the box):
       q_{theta,c}(B_r) = ((|t_{r+1}^2 - t_r^2|)/2) * (cos(theta) + sign(t) * c)
       eta_r^- = K_r * (cos(theta_0) - cos(theta_b) + h_c),  eta_r^+ = K_r * (cos(theta_a) - cos(theta_0) + h_c)
       Face 0: q_{theta,c}(A_r) >= F_0^-(x) - min(eps_r x, eta_r^- + eps_r(1-x))
       Face 1: q_{theta,c}(A_r^c) <= F_0^+(y) + min(eps_r y, eta_r^+ + eps_r(1-y))
     Implemented exactly via dyadic breakpoints x_r^- >= (1 + eta_r^-/eps_r)/2 and x_r^+ <= (1 - eta_r^+/eps_r)/2.
  3. Exact ordered Two-Face GMP Dinic Max-Flow Theorem (prefix-split z_k=0 for k>=j vs reverse-prefix y_k=0 for k<j,
     exact BigInt scale w_den * M^2, zero binary64 rounding, full pre-deletion incidence, directed implication arcs).
  4. Built-in 100% solver-free independent witness replay verifying every tangent, tent breakpoint, arc bound,
     exact conservation, cut capacity, and polynomial objective = 0 with ZERO numpy, ZERO scipy, ZERO C++ solver!
"""

import hashlib
import json
import math
import subprocess
import sys
import time
from fractions import Fraction
from pathlib import Path
from flint import arb, ctx

from arb_fstar_exact import arb_max0
from arb_fstar_shifted import BandArbCacheShifted
from replay_p610_box2d_witness import (
    frac_to_arb,
    int_B_arb,
    arb_band_max_rho_shifted_upper,
    arb_band_min_rho_shifted_lower,
    arb_eps_box2d_upper,
)

ctx.prec = 180
DEFAULT_SOLVER = str(Path(__file__).resolve().parent / "flow_gmp")
TENT_DYADIC_BITS = 16
TENT_DYADIC_SCALE = 1 << TENT_DYADIC_BITS
BP_DYADIC_BITS = 18
BP_DYADIC_SCALE = 1 << BP_DYADIC_BITS


def _nextafter_down(x: float) -> float:
    return math.nextafter(x, 0.0)


def _nextafter_up(x: float) -> float:
    return math.nextafter(x, math.inf)


def _linspace(a: float, b: float, n: int):
    if n <= 1:
        return [a]
    step = (b - a) / (n - 1)
    return [a + i * step for i in range(n)]


def _dyadic_ceil(x_arb: arb) -> float:
    """Return a dyadic float d = k / 2^16 with arb(d) >= x_arb."""
    k = int((x_arb * arb(TENT_DYADIC_SCALE)).upper().ceil().unique_fmpz())
    k = max(1, min(TENT_DYADIC_SCALE - 1, k))
    d = k / TENT_DYADIC_SCALE
    while arb(d) < x_arb and k < TENT_DYADIC_SCALE - 1:
        k += 1
        d = k / TENT_DYADIC_SCALE
    return d


def _dyadic_floor(x_arb: arb) -> float:
    """Return a dyadic float d = k / 2^16 with arb(d) <= x_arb."""
    k = int((x_arb * arb(TENT_DYADIC_SCALE)).lower().floor().unique_fmpz())
    k = max(1, min(TENT_DYADIC_SCALE - 1, k))
    d = k / TENT_DYADIC_SCALE
    while arb(d) > x_arb and k > 1:
        k -= 1
        d = k / TENT_DYADIC_SCALE
    return d


def _arb_interval(lo: arb, hi: arb) -> arb:
    """Return an Arb ball enclosing [lo.lower(), hi.upper()]."""
    l = lo.lower()
    u = hi.upper()
    if l > u:
        l, u = u, l
    mid = (l + u) / arb(2)
    rad = (u - l) / arb(2)
    return arb(mid.mid(), rad.upper())


def _clamp_u_ball(num: arb, den: arb) -> arb:
    """Rigorous Arb ball enclosure of clamp(num / den, -1, 1) for den >= 0 (safe when 0 in den)."""
    if den > arb(0):
        q = num / den
        lo = q.lower().max(arb(-1)).min(arb(1))
        hi = q.upper().max(arb(-1)).min(arb(1))
        return _arb_interval(lo, hi)
    du = den.upper()
    if num > du:
        return arb(1)
    if num < -du:
        return arb(-1)
    return arb(0, 1)


def _acos_and_sin_enclosure(u_ball: arb):
    """Given u_ball subset [-1, 1], return rigorous Arb balls enclosing (arccos(u), sqrt(1 - u^2))."""
    lo = u_ball.lower().max(arb(-1)).min(arb(1))
    hi = u_ball.upper().max(arb(-1)).min(arb(1))
    # arccos is strictly decreasing on [-1, 1]
    a_lo = hi.acos() if hi < arb(1) else arb(0)
    a_hi = lo.acos() if lo > arb(-1) else arb.pi()
    a_ball = _arb_interval(a_lo, a_hi)
    # sqrt(1 - u^2) on [lo, hi]: max is at smallest |u|, min is at largest |u|
    abs_max = abs(lo).max(abs(hi)).min(arb(1))
    abs_min = abs(lo).min(abs(hi)).min(arb(1)) if (lo > arb(0) or hi < arb(0)) else arb(0)
    s_lo = arb_max0(arb(1) - abs_max * abs_max).sqrt()
    s_hi = arb_max0(arb(1) - abs_min * abs_min).sqrt()
    s_ball = _arb_interval(s_lo, s_hi)
    return a_ball, s_ball


def _band_mass_eta_all32(
    tl: arb, th_e: arb, th_a: arb, th_0: arb, th_b: arb, c_a: arb, c_b: arb, cs: arb, h_th: arb, h_c: arb, n_sub: int = 8
):
    """
    Rigorous 180-bit Arb upper bounds (eta_minus, eta_plus) on band-mass variation
    q_{theta,c}(B_r) - q_{theta_0,c_*}(B_r) across [th_a, th_b] x [c_a, c_b] for ALL 32 BANDS
    (exact closed-form on unclipped bands + exact Leibniz C^1 derivative enclosure on clipped bands!).
    Also returns (unclipped_flag, K_r_arb_or_None).
    """
    t_min = abs(tl).min(abs(th_e))
    cos_b = th_b.cos()
    if t_min > arb(0) and cos_b > c_b:
        lhs = t_min * (cos_b - c_b)
        rhs = (arb(1) - c_a * c_a).sqrt() * (arb(1) - t_min * t_min).sqrt() * th_b.sin()
        if lhs >= rhs:
            K_r = abs(th_e * th_e - tl * tl) / arb(2)
            eta_m = arb_max0(K_r * (th_0.cos() - cos_b + h_c)).upper()
            eta_p = arb_max0(K_r * (th_a.cos() - th_0.cos() + h_c)).upper()
            return True, eta_m, eta_p, K_r

    # General clipped-band exact Leibniz C^1 derivative bound on Nbar(theta, c, t):
    #   dNbar/dtheta = (|t| sin(theta) (pi - a1 - a2) + s sqrt(1-t^2) cos(theta) (s1 + s2)) / pi
    #   dNbar/dc     = t + (|t| (a2 - a1) - (c/s) sqrt(1-t^2) sin(theta) (s1 + s2)) / pi
    th_ball = _arb_interval(th_a, th_b)
    c_ball = _arb_interval(c_a, c_b)
    s_ball = (arb(1) - c_ball * c_ball).sqrt()
    cos_th = th_ball.cos()
    sin_th = th_ball.sin()
    pi_a = arb.pi()
    cs_ratio = c_ball / s_ball

    dt = (th_e - tl) / arb(n_sub)
    eta_tot = arb(0)
    for j in range(n_sub):
        u_j = tl + dt * arb(j)
        v_j = tl + dt * arb(j + 1)
        t_ball = _arb_interval(u_j, v_j)
        abs_t = abs(t_ball)
        rt_ball = arb_max0(arb(1) - t_ball * t_ball).sqrt()
        A = abs_t * cos_th
        b = s_ball * rt_ball * sin_th
        m = c_ball * abs_t
        u1 = _clamp_u_ball(m - A, b)
        u2 = _clamp_u_ball(-m - A, b)
        a1, s1 = _acos_and_sin_enclosure(u1)
        a2, s2 = _acos_and_sin_enclosure(u2)
        dth = (abs_t * sin_th * (pi_a - a1 - a2) + s_ball * rt_ball * cos_th * (s1 + s2)) / pi_a
        dc = t_ball + (abs_t * (a2 - a1) - cs_ratio * rt_ball * sin_th * (s1 + s2)) / pi_a
        eta_tot += (v_j - u_j) * (abs(dth).upper() * h_th + abs(dc).upper() * h_c)
    eta_u = eta_tot.upper()
    return False, eta_u, eta_u, None


class TwoFaceBox2DCertifier:
    def __init__(self, law_path: str, solver_path: str = DEFAULT_SOLVER):
        self.law_path = str(law_path)
        self.solver_path = solver_path
        raw = Path(law_path).read_bytes()
        self.law_sha256 = hashlib.sha256(raw).hexdigest()
        J = json.loads(raw.decode("utf-8"))
        self.p_frac = Fraction(J["p"])
        self.c_frac = Fraction(J["c"])
        assert self.c_frac == 2 * self.p_frac - 1
        self.L = int(J["L"])
        self.n_bands = int(J["n_bands"])
        assert self.n_bands == 2 * self.L
        self.c_a = frac_to_arb(self.c_frac)
        self.s_a = (arb(1) - self.c_a * self.c_a).sqrt()

        t_den = int(J["t_edges_denom"])
        self.t_fracs = [Fraction(int(x), t_den) for x in J["t_edges_num"]]
        assert len(self.t_fracs) == self.n_bands + 1
        assert self.t_fracs[0] == -1 and self.t_fracs[self.L] == 0 and self.t_fracs[-1] == 1
        for k in range(self.n_bands):
            assert self.t_fracs[k] < self.t_fracs[k + 1]
        self.t_arbs = [frac_to_arb(fr) for fr in self.t_fracs]

        self.E_arbs = []
        for r in range(self.n_bands):
            tl, th = self.t_arbs[r], self.t_arbs[r + 1]
            if r < self.L:
                Er = (int_B_arb(-tl, self.c_a, self.s_a) - int_B_arb(-th, self.c_a, self.s_a)) - arb(0.5) * self.c_a * (tl * tl - th * th)
            else:
                Er = (int_B_arb(th, self.c_a, self.s_a) - int_B_arb(tl, self.c_a, self.s_a)) + arb(0.5) * self.c_a * (th * th - tl * tl)
            self.E_arbs.append(Er)

        self.w_den = int(J["w_denom"])
        self.edges = []
        self.w_nums = []
        self.W_fracs = [Fraction(0) for _ in range(self.n_bands)]
        w_sum = Fraction(0)
        seen = set()
        for r, sb, num in J["edges_nonzero"]:
            r, sb, num = int(r), int(sb), int(num)
            assert 0 <= r < sb < self.n_bands and num > 0, "No self-edges allowed (r < sb required)!"
            assert (r, sb) not in seen
            seen.add((r, sb))
            wf = Fraction(num, self.w_den)
            self.edges.append((r, sb))
            self.w_nums.append(num)
            self.W_fracs[r] += wf
            self.W_fracs[sb] += wf
            w_sum += wf
        assert w_sum == Fraction(1)
        for r in range(self.n_bands):
            assert frac_to_arb(self.W_fracs[r]) > self.E_arbs[r]

    def build_envelopes(
        self,
        th_a_frac: Fraction,
        th_b_frac: Fraction,
        c_a_frac: Fraction,
        c_b_frac: Fraction,
        m_interior: int = 20,
        arb_tol: float = 1e-8,
        use_tent_debt: bool = True,
        band_xs_hex=None,
        band_sl_hex=None,
        band_mode_u_in=None,
        band_xm_hex_in=None,
        band_xp_hex_in=None,
    ):
        assert Fraction(0) <= th_a_frac < th_b_frac
        assert Fraction(0) < c_a_frac <= c_b_frac < Fraction(1)
        th_0_frac = (th_a_frac + th_b_frac) / 2
        h_th_frac = (th_b_frac - th_a_frac) / 2
        cs_frac = (c_a_frac + c_b_frac) / 2
        h_c_frac = (c_b_frac - c_a_frac) / 2

        th_a = frac_to_arb(th_a_frac); th_b = frac_to_arb(th_b_frac)
        th_0 = frac_to_arb(th_0_frac); h_th = frac_to_arb(h_th_frac)
        c_a_a = frac_to_arb(c_a_frac); c_b_a = frac_to_arb(c_b_frac)
        cs = frac_to_arb(cs_frac); h_c = frac_to_arb(h_c_frac)
        ss = (arb(1) - cs * cs).sqrt()
        assert th_0 <= arb.pi() / arb(2), f"Midpoint {th_0_frac} > pi/2"

        band_x_f = []; band_sl_exact = []; band_mode_u = []
        band_xm_out = []; band_xp_out = []
        band_d_fracs = []; band_q_arbs = []
        band_debt_m_arbs = []; band_debt_p_arbs = []
        tot_q = arb(0)
        n_tent_bands = 0

        for r in range(self.n_bands):
            sgn = -1 if r < self.L else +1
            tl, th_e, Er = self.t_arbs[r], self.t_arbs[r + 1], self.E_arbs[r]
            eps_r = arb_eps_box2d_upper(self.c_a, self.s_a, cs, ss, tl, th_e, Er, th_a, th_b, h_th, c_a_a, c_b_a, h_c, n_sub=16)
            gmin_r = arb_band_min_rho_shifted_lower(self.c_a, self.s_a, cs, ss, tl, th_e, Er, th_0, n_sub=32)
            gmax_r = arb_band_max_rho_shifted_upper(self.c_a, self.s_a, cs, ss, tl, th_e, Er, th_0, n_sub=8)

            unclipped, eta_m, eta_p, K_r = _band_mass_eta_all32(tl, th_e, th_a, th_0, th_b, c_a_a, c_b_a, cs, h_th, h_c, n_sub=8)

            bcache = BandArbCacheShifted(self.c_a, self.s_a, cs, ss, tl, th_e, Er, th_0, sgn, n_init=None)
            G_cap = Er if (cs_frac == self.c_frac) else (gmax_r.upper() + arb(1e-9))
            q_b0 = G_cap - bcache.F_star(G_cap, tol=arb_tol, max_splits=350)
            if unclipped:
                q_exact_unclip = K_r * (th_0.cos() + arb(sgn) * cs)
                if not q_b0.overlaps(q_exact_unclip):
                    return False, {"reason": f"unclip_q_mismatch r={r}"}
            tot_q += q_b0

            if band_xs_hex is not None:
                # Replay mode: independently verify every exported breakpoint, slope, and tent peak!
                use_mode_u = bool(band_mode_u_in[r])
                xm_hex = None if band_xm_hex_in is None else band_xm_hex_in[r]
                xp_hex = None if band_xp_hex_in is None else band_xp_hex_in[r]
                xm_frac = None if xm_hex is None else Fraction(float.fromhex(xm_hex))
                xp_frac = None if xp_hex is None else Fraction(float.fromhex(xp_hex))

                if xm_frac is not None:
                    if not (use_mode_u and eps_r > arb(0)):
                        return False, {"reason": f"tent_m_illegal r={r}"}
                    req_xm = (arb(1) + eta_m / eps_r) / arb(2)
                    if not (frac_to_arb(xm_frac) >= req_xm and Fraction(0) < xm_frac < Fraction(1)):
                        return False, {"reason": f"tent_m_bound_fail r={r}"}
                if xp_frac is not None:
                    if not (eps_r > arb(0)):
                        return False, {"reason": f"tent_p_illegal r={r}"}
                    req_xp = (arb(1) - eta_p / eps_r) / arb(2)
                    if not (frac_to_arb(xp_frac) <= req_xp and Fraction(0) < xp_frac < Fraction(1)):
                        return False, {"reason": f"tent_p_bound_fail r={r}"}

                if not use_mode_u:
                    fs_eps = bcache.F_star(eps_r, tol=arb_tol, max_splits=350) if eps_r > arb(0) else arb(0)
                    dm_hi = arb_max0(eps_r - fs_eps).upper()
                else:
                    fs_eps = arb(0); dm_hi = eps_r

                x_fracs = [Fraction(float.fromhex(hx)) for hx in band_xs_hex[r]]
                sl_fracs = [Fraction(float.fromhex(hx)) for hx in band_sl_hex[r]]
                m_r = len(x_fracs) - 1
                if m_r < 1 or len(sl_fracs) != m_r - 1 or x_fracs[0] != 0 or x_fracs[-1] != 1:
                    return False, {"reason": f"bad_band_geom r={r}"}
                if xm_frac is not None and xm_frac not in x_fracs:
                    return False, {"reason": f"tent_m_missing_bp r={r}"}
                if xp_frac is not None and xp_frac not in x_fracs:
                    return False, {"reason": f"tent_p_missing_bp r={r}"}
                d_fracs = [x_fracs[k + 1] - x_fracs[k] for k in range(m_r)]
                if any(df <= 0 for df in d_fracs) or sum(d_fracs, Fraction(0)) != 1:
                    return False, {"reason": f"bad_band_deltas r={r}"}
                for k in range(m_r - 1):
                    if sl_fracs[k] < 0 or (k > 0 and sl_fracs[k - 1] > sl_fracs[k]):
                        return False, {"reason": f"non_monotone_slopes r={r} k={k}"}
                x_arbs = [frac_to_arb(xf) for xf in x_fracs]
                d_arbs = [frac_to_arb(df) for df in d_fracs]
                g_arbs = [frac_to_arb(gf) for gf in sl_fracs]
                cum_y = arb(0); q_ba = []
                for k in range(m_r - 1):
                    gk = g_arbs[k]; qk = gk * d_arbs[k]; cum_y += qk; q_ba.append(qk)
                    c_tilde = gk * x_arbs[k + 1] - cum_y
                    if use_mode_u:
                        if gk <= gmin_r:
                            req_c = arb(0)
                        elif gk >= gmax_r:
                            # Exact Legendre dual for g >= max(rho_0): F_0^*(g) = g - q_b0 identically!
                            req_c = arb_max0(gk - q_b0).upper()
                        else:
                            req_c = arb_max0(bcache.F_star(gk, tol=arb_tol * 5.0, max_splits=300)).upper()
                            if not (c_tilde >= req_c):
                                req_c = arb_max0(bcache.F_star(gk, tol=arb_tol * 0.5, max_splits=600)).upper()
                        if not (c_tilde >= req_c):
                            return False, {"reason": f"mode_u_tangent_fail r={r} k={k}"}
                    else:
                        if sl_fracs[k] == 0:
                            if not (c_tilde >= arb(0)):
                                return False, {"reason": f"mode_s_zero_tan_fail r={r} k={k}"}
                        elif gk + eps_r <= gmin_r:
                            if not (c_tilde >= arb(0)):
                                return False, {"reason": f"mode_s_low_tan_fail r={r} k={k}"}
                        else:
                            req_c = arb_max0(bcache.F_star(gk + eps_r, tol=arb_tol * 5.0, max_splits=300) - fs_eps).upper()
                            if not (c_tilde >= req_c):
                                req_c = arb_max0(bcache.F_star(gk + eps_r, tol=arb_tol * 0.5, max_splits=600) - fs_eps).upper()
                            if not (c_tilde >= req_c):
                                return False, {"reason": f"mode_s_tangent_fail r={r} k={k}"}
                q_last = q_b0 - cum_y
                if not (q_last / d_arbs[-1] >= gmax_r):
                    q_b0 = G_cap - bcache.F_star(G_cap, tol=arb_tol * 0.25, max_splits=600)
                    q_last = q_b0 - cum_y
                if not (q_last / d_arbs[-1] >= gmax_r):
                    return False, {"reason": f"top_slope_low r={r}"}
                q_ba.append(q_last)
                xs_kept = [float.fromhex(hx) for hx in band_xs_hex[r]]
                sl_kept_int = [float.fromhex(hx) for hx in band_sl_hex[r]]
                xm_val = None if xm_hex is None else float.fromhex(xm_hex)
                xp_val = None if xp_hex is None else float.fromhex(xp_hex)
            else:
                # Generation mode: decide All-32-Band Tent-Debt breakpoints first!
                # Soundness & tightness rule:
                # - Face 1 (xp_val): Tent-Debt ALWAYS helps EVERY band (Mode U AND Mode S), never creates negative bottom nodes!
                # - Face 0 (xm_val): Activate ONLY when gmin_r >= eps_r (so Mode U has lower[k] >= 0 on every node;
                #   on bands with gmin_r < eps_r, Mode S already handles the >= 0 plateau floor without negative nodes!).
                xm_val = None; xp_val = None
                if use_tent_debt and eps_r > arb(0):
                    if eta_m < eps_r * arb(0.95) and (gmin_r >= eps_r and gmin_r > arb(0)):
                        xm_cand = _dyadic_ceil((arb(1) + eta_m / eps_r) / arb(2))
                        if 0.0 < xm_cand < 1.0 and arb(xm_cand) >= (arb(1) + eta_m / eps_r) / arb(2):
                            xm_val = xm_cand
                    if eta_p < eps_r * arb(0.95):
                        xp_cand = _dyadic_floor((arb(1) - eta_p / eps_r) / arb(2))
                        if 0.0 < xp_cand < 1.0 and arb(xp_cand) <= (arb(1) - eta_p / eps_r) / arb(2):
                            xp_val = xp_cand

                # Unshifted Mode U is ALWAYS sound when xm_val is active (TwoFace handles any sign of lower[i])!
                # Without Tent-Debt on Face 0, prefer Mode S when gmin_r < eps_r to clip negative slopes cleanly.
                use_mode_u = (xm_val is not None) or ((gmin_r >= eps_r) and (gmin_r > arb(0)))
                fracs = [0.0002, 0.0008, 0.002, 0.005, 0.012, 0.025] + _linspace(0.05, 0.96, max(6, m_interior - 6))
                if use_mode_u:
                    fs_eps = arb(0); dm_hi = eps_r
                    g_base_f = max(0.0, float(gmin_r.lower()))
                    while arb(g_base_f) > gmin_r and g_base_f > 0.0:
                        g_base_f = _nextafter_down(g_base_f)
                    gmax_f = float(gmax_r)
                    cand_g = [g_base_f]
                    if gmax_f > g_base_f + 1e-9:
                        for fr in fracs:
                            gv = g_base_f + fr * (gmax_f - g_base_f)
                            if g_base_f + 1e-9 < gv < gmax_f - 1e-8 and gv > cand_g[-1] + 1e-9:
                                cand_g.append(gv)
                    lines_g = []; lines_f_hi = []; lines_f_arbs = []
                    for gv in cand_g:
                        ga = arb(gv)
                        if ga <= gmin_r:
                            f_hi = arb(0); f_pad = 0.0
                        else:
                            f_hi = arb_max0(bcache.F_star(ga, tol=arb_tol * 5.0, max_splits=300)).upper()
                            f_pad = _nextafter_up(float(f_hi)) + 1e-11
                        lines_g.append(gv); lines_f_hi.append(f_pad); lines_f_arbs.append(f_hi)
                else:
                    fs_eps = bcache.F_star(eps_r, tol=arb_tol, max_splits=350) if eps_r > arb(0) else arb(0)
                    dm_hi = arb_max0(eps_r - fs_eps).upper()
                    g_base_f = float(arb_max0(gmin_r - eps_r).lower())
                    while arb(g_base_f) + eps_r > gmin_r and g_base_f > 0.0:
                        g_base_f = _nextafter_down(g_base_f)
                    gmax_f = float(gmax_r)
                    g_max_low_f = max(g_base_f, float((gmax_r - eps_r).lower()))
                    cand_g = [g_base_f]
                    if g_max_low_f > g_base_f + 1e-9:
                        for fr in fracs:
                            gv = g_base_f + fr * (g_max_low_f - g_base_f)
                            if g_base_f + 1e-9 < gv < g_max_low_f - 1e-9 and gv > cand_g[-1] + 1e-9:
                                cand_g.append(gv)
                    if g_max_low_f > cand_g[-1] + 1e-9 and g_max_low_f < gmax_f - 1e-9:
                        cand_g.append(g_max_low_f)
                    lines_g = []; lines_f_hi = []; lines_f_arbs = []
                    for gv in cand_g:
                        ga = arb(gv)
                        if gv == 0.0 or (ga + eps_r <= gmin_r):
                            f_hi = arb(0); f_pad = 0.0
                        else:
                            f_hi = arb_max0(bcache.F_star(ga + eps_r, tol=arb_tol * 5.0, max_splits=300) - fs_eps).upper()
                            f_pad = _nextafter_up(float(f_hi)) + 1e-11
                        lines_g.append(gv); lines_f_hi.append(f_pad); lines_f_arbs.append(f_hi)

                g_top_f = _nextafter_up(gmax_f); g_top_a = arb(g_top_f)
                assert g_top_a >= gmax_r
                c_top_arb = (g_top_a - q_b0.lower()).upper()
                lines_g.append(g_top_f); lines_f_hi.append(_nextafter_up(float(c_top_arb)) + 1e-11); lines_f_arbs.append(c_top_arb)

                hg = [lines_g[0]]; hf = [lines_f_hi[0]]
                for g, fh in zip(lines_g[1:], lines_f_hi[1:]):
                    while len(hg) >= 2 and (fh - hf[-1]) / (g - hg[-1]) <= (hf[-1] - hf[-2]) / (hg[-1] - hg[-2]) + 1e-11:
                        hg.pop(); hf.pop()
                    hg.append(g); hf.append(fh)
                xs = [0.0]
                for k in range(len(hg) - 1):
                    xk = (hf[k + 1] - hf[k]) / (hg[k + 1] - hg[k])
                    xk = min(1.0, max(xs[-1], xk))
                    # Quantize interior breakpoints UP to 2^18 dyadics: monotonically increases all c_tilde_k
                    # while shrinking M from 2^53 to 2^18 (scale 52 digits -> 19 digits, 3.2x smaller witnesses!).
                    if 0.0 < xk < 1.0:
                        xk = min(1.0, math.ceil(xk * BP_DYADIC_SCALE) / BP_DYADIC_SCALE)
                    xs.append(xk)
                xs.append(1.0)
                sl_kept = []; xs_kept = [0.0]
                for k in range(len(hg)):
                    if xs[k + 1] - xs[k] > 1e-11:
                        sl_kept.append(hg[k])
                        xs_kept.append(xs[k + 1])
                xs_kept[-1] = 1.0

                # Compute exact top slope BEFORE inserting any tent breakpoints in the last interval!
                m_pre = len(sl_kept)
                cum_pre = arb(0)
                for k in range(m_pre - 1):
                    cum_pre += frac_to_arb(Fraction(sl_kept[k])) * frac_to_arb(Fraction(xs_kept[k + 1]) - Fraction(xs_kept[k]))
                q_last_pre = q_b0 - cum_pre
                s_top_arb = q_last_pre / frac_to_arb(Fraction(1) - Fraction(xs_kept[-2]))
                if not (s_top_arb >= gmax_r):
                    q_b0 = G_cap - bcache.F_star(G_cap, tol=arb_tol * 0.25, max_splits=600)
                    q_last_pre = q_b0 - cum_pre
                    s_top_arb = q_last_pre / frac_to_arb(Fraction(1) - Fraction(xs_kept[-2]))
                if not (s_top_arb >= gmax_r):
                    return False, {"reason": f"top_low_pre r={r}"}
                g_top_split = float(s_top_arb.lower())
                while arb(g_top_split) > s_top_arb:
                    g_top_split = _nextafter_down(g_top_split)

                # Insert exact dyadic tent breakpoints (preserving piecewise-linear L_r(x) identically!)
                to_insert = []
                if xp_val is not None:
                    to_insert.append(xp_val)
                if xm_val is not None:
                    to_insert.append(xm_val)
                for xt in sorted(set(to_insert)):
                    if xt in xs_kept:
                        continue
                    for idx in range(len(xs_kept) - 1):
                        if xs_kept[idx] < xt < xs_kept[idx + 1]:
                            if idx == len(xs_kept) - 2:
                                # Splitting the last interval: use verified g_top_split (gmax_r <= g_top_split <= s_top_arb)
                                if not (arb(g_top_split) >= gmax_r):
                                    # Cannot safely split top interval; drop this tent breakpoint cleanly
                                    if xt == xm_val:
                                        xm_val = None
                                    if xt == xp_val:
                                        xp_val = None
                                    break
                                xs_kept.insert(idx + 1, xt)
                                sl_kept.insert(idx, g_top_split)
                            else:
                                xs_kept.insert(idx + 1, xt)
                                sl_kept.insert(idx, sl_kept[idx])
                            break

                m_r = len(sl_kept)
                x_fracs = [Fraction(x) for x in xs_kept]
                d_fracs = [x_fracs[k + 1] - x_fracs[k] for k in range(m_r)]
                assert sum(d_fracs, Fraction(0)) == 1
                x_arbs = [frac_to_arb(xf) for xf in x_fracs]
                d_arbs = [frac_to_arb(df) for df in d_fracs]
                g_arbs = [frac_to_arb(Fraction(g)) for g in sl_kept]
                sl_to_req = {g: fa for g, fa in zip(lines_g, lines_f_arbs)}
                cum_y = arb(0); q_ba = []
                for k in range(m_r - 1):
                    gk = g_arbs[k]; qk = gk * d_arbs[k]; cum_y += qk; q_ba.append(qk)
                    c_tilde = gk * x_arbs[k + 1] - cum_y
                    if gk == arb(0):
                        req_c = arb(0)
                    elif use_mode_u and gk >= gmax_r:
                        req_c = arb_max0(gk - q_b0).upper()
                    elif sl_kept[k] in sl_to_req:
                        req_c = sl_to_req[sl_kept[k]]
                    else:
                        req_c = arb_max0(bcache.F_star(gk, tol=arb_tol * 5.0, max_splits=300)).upper() if use_mode_u else arb_max0(bcache.F_star(gk + eps_r, tol=arb_tol * 5.0, max_splits=300) - fs_eps).upper()
                    if not (c_tilde >= req_c):
                        return False, {"reason": f"tan_fail r={r} k={k}"}
                q_last = q_b0 - cum_y
                if not (q_last / d_arbs[-1] >= gmax_r):
                    return False, {"reason": f"top_low r={r}"}
                q_ba.append(q_last)
                sl_kept_int = sl_kept[:-1]
                xm_frac = None if xm_val is None else Fraction(xm_val)
                xp_frac = None if xp_val is None else Fraction(xp_val)

            if xm_frac is not None or xp_frac is not None:
                n_tent_bands += 1

            # Face 0 debt vector debt_m[k] (subtracted from q_ba[k], floored):
            if xm_frac is not None:
                # Exact piecewise-linear Tent-Debt T_r^-(x): +eps_r*Delta_k below x_r^-, -eps_r*Delta_k above x_r^-
                debt_m = []
                for k in range(m_r):
                    if x_fracs[k + 1] <= xm_frac:
                        debt_m.append((eps_r * d_arbs[k]).upper())
                    elif x_fracs[k] >= xm_frac:
                        debt_m.append((-eps_r * d_arbs[k]).upper())
                    else:
                        return False, {"reason": f"tent_m_straddle r={r} k={k}"}
            elif use_mode_u:
                debt_m = [(eps_r * d_arbs[k]).upper() for k in range(m_r)]
            elif m_r >= 2:
                debt_m = [arb(0)] * m_r
                debt_m[m_r - 2] = dm_hi
            else:
                debt_m = [q_b0.upper()]

            # Face 1 debt vector debt_p[k] (added to q_ba[k], ceiled, reverse-prefix fills from RIGHT x=1 down to 0):
            if xp_frac is not None:
                # Exact piecewise-linear Tent-Debt T_r^+(y): +eps_r*Delta_k for x_k >= x_r^+, -eps_r*Delta_k for x_{k+1} <= x_r^+
                debt_p = []
                for k in range(m_r):
                    if x_fracs[k] >= xp_frac:
                        debt_p.append((eps_r * d_arbs[k]).upper())
                    elif x_fracs[k + 1] <= xp_frac:
                        debt_p.append((-eps_r * d_arbs[k]).upper())
                    else:
                        return False, {"reason": f"tent_p_straddle r={r} k={k}"}
            else:
                debt_p = [(eps_r * d_arbs[k]).upper() for k in range(m_r)]

            band_x_f.append(xs_kept); band_sl_exact.append(sl_kept_int); band_mode_u.append(use_mode_u)
            band_xm_out.append(xm_val); band_xp_out.append(xp_val)
            band_d_fracs.append(d_fracs); band_q_arbs.append(q_ba)
            band_debt_m_arbs.append(debt_m); band_debt_p_arbs.append(debt_p)

        if not (arb(1) in tot_q):
            return False, {"reason": f"tot_q_ne_1 {tot_q}"}
        return True, {
            "band_x_f": band_x_f, "band_sl_exact": band_sl_exact, "band_mode_u": band_mode_u,
            "band_xm": band_xm_out, "band_xp": band_xp_out,
            "band_d_fracs": band_d_fracs, "band_q_arbs": band_q_arbs,
            "band_debt_m_arbs": band_debt_m_arbs, "band_debt_p_arbs": band_debt_p_arbs,
            "n_tent_bands": n_tent_bands,
        }

    def _build_scaled_instance(self, env: dict):
        band_d_fracs = env["band_d_fracs"]
        band_q_arbs = env["band_q_arbs"]
        band_debt_m_arbs = env["band_debt_m_arbs"]
        band_debt_p_arbs = env["band_debt_p_arbs"]

        M = max(w.denominator for group in band_d_fracs for w in group)
        scale = self.w_den * M * M
        scale_arb = arb(scale)

        groups = []; bins = []; lower = []; upper = []
        for r, group in enumerate(band_d_fracs):
            ids = []
            for k, w in enumerate(group):
                assert M % w.denominator == 0, "Dyadic denominator divisibility check"
                ids.append(len(lower))
                bins.append(int(w * M))
                lo_i = int(((band_q_arbs[r][k] - band_debt_m_arbs[r][k]) * scale_arb).lower().floor().unique_fmpz())
                hi_i = int(((band_q_arbs[r][k] + band_debt_p_arbs[r][k]) * scale_arb).upper().ceil().unique_fmpz())
                lower.append(lo_i); upper.append(hi_i)
            groups.append(ids)

        pairs = []; incidence = [0] * len(lower)
        for (r, sb), weight in zip(self.edges, self.w_nums):
            for i in groups[r]:
                wi = weight * bins[i]
                for j in groups[sb]:
                    v = wi * bins[j]
                    pairs.append((i, j, v))
                    incidence[i] += v; incidence[j] += v
        assert sum(incidence) == 2 * scale
        complement = [m - u for m, u in zip(incidence, upper)]
        return scale, groups, pairs, lower, complement

    @staticmethod
    def _solve_or_replay_face(groups, coeff, pairs, keep_set, reverse: bool, solver_path=None, witness_raw: str = None):
        n = len(coeff)
        src, sink = n, n + 1
        unary = coeff.copy()
        arcs = []
        for i, j, w in pairs:
            if i in keep_set and j in keep_set:
                arcs.append((i, j, w))
                unary[i] -= w
        target = 0
        for i in sorted(keep_set):
            b = unary[i]
            if b < 0:
                arcs.append((src, i, -b))
                target -= b
            elif b > 0:
                arcs.append((i, sink, b))
        for group in groups:
            for i, j in zip(group, group[1:]):
                if i in keep_set and j in keep_set:
                    arcs.append((i, j, target + 1) if reverse else (j, i, target + 1))

        if witness_raw is None:
            data = f"{n + 2} {len(arcs)} {src} {sink}\n" + "".join(f"{i} {j} {w}\n" for i, j, w in arcs)
            raw = subprocess.check_output([solver_path, "--witness"], input=data, text=True)
        else:
            raw = witness_raw

        lines = raw.splitlines()
        fl = lines[0].split(); cut = lines[1].split(); used = lines[2].split()
        assert len(fl) == 2 and fl[0] == "FLOW" and cut[0] == "REACH" and used[0] == "USED"
        reach = set(map(int, cut[1:]))
        value = int(fl[1])
        assert len(used) == len(arcs) + 1 and src in reach and sink not in reach
        assert reach <= keep_set | {src}
        div = [0] * (n + 2)
        cutcap = 0
        for (i, j, w), tok in zip(arcs, used[1:]):
            x = int(tok)
            assert 0 <= x <= w
            div[i] += x; div[j] -= x
            if i in reach and j not in reach:
                cutcap += w
        assert div == [0] * n + [value, -value] and cutcap == value <= target
        selected = reach - {src}
        objective = sum(coeff[i] for i in selected) - sum(w for i, j, w in pairs if i in selected and j in selected)
        assert objective == value - target
        return {
            "saturated": (objective == 0 and value == target),
            "optimum": str(objective),
            "flow": str(value),
            "required": str(target),
            "arcs": len(arcs),
            "selected": sorted(selected),
            "raw": raw,
            "witness_sha256": hashlib.sha256(raw.encode("ascii")).hexdigest(),
        }

    def certify_box2d(
        self,
        th_a_frac: Fraction,
        th_b_frac: Fraction,
        c_a_frac: Fraction,
        c_b_frac: Fraction,
        m_interior: int = 20,
        arb_tol: float = 1e-8,
        use_tent_debt: bool = True,
        pivot_bands=(3, 15, 25),
        export_witness: bool = False,
    ):
        t0 = time.time()
        ok_env, env = self.build_envelopes(
            th_a_frac, th_b_frac, c_a_frac, c_b_frac,
            m_interior=m_interior, arb_tol=arb_tol, use_tent_debt=use_tent_debt,
        )
        if not ok_env:
            return False, env
        scale, groups, pairs, lower, complement = self._build_scaled_instance(env)
        all_ids = set(range(len(lower)))
        last_opt = None
        for r in pivot_bands:
            band = groups[r]
            if len(band) < 2:
                continue
            k = len(band) // 2
            f0 = self._solve_or_replay_face(groups, lower, pairs, all_ids - set(band[k:]), False, self.solver_path)
            if not f0["saturated"]:
                last_opt = (r, "face0", f0["optimum"], len(f0["selected"]))
                continue
            f1 = self._solve_or_replay_face(groups, complement, pairs, all_ids - set(band[:k]), True, self.solver_path)
            if not f1["saturated"]:
                last_opt = (r, "face1", f1["optimum"], len(f1["selected"]))
                continue
            info = {
                "th_a": str(th_a_frac), "th_b": str(th_b_frac),
                "c_a": str(c_a_frac), "c_b": str(c_b_frac),
                "m_interior": m_interior, "arb_tol": arb_tol,
                "n_tent_bands": env["n_tent_bands"],
                "nodes": len(lower), "base_edges": len(pairs),
                "pivot_band": r, "pivot_split": k,
                "arcs_f0": f0["arcs"], "arcs_f1": f1["arcs"],
                "sha_f0": f0["witness_sha256"], "sha_f1": f1["witness_sha256"],
                "elapsed_s": round(time.time() - t0, 3),
            }
            if export_witness:
                info["witness"] = {
                    "schema": "pc283_twoface_box2d_tent_v2",
                    "law_sha256": self.law_sha256,
                    "th_a": str(th_a_frac), "th_b": str(th_b_frac),
                    "c_a": str(c_a_frac), "c_b": str(c_b_frac),
                    "m_interior": m_interior, "arb_tol": arb_tol,
                    "band_xs_hex": [[x.hex() for x in xs_r] for xs_r in env["band_x_f"]],
                    "band_sl_hex": [[g.hex() for g in sl_r] for sl_r in env["band_sl_exact"]],
                    "band_mode_u": env["band_mode_u"],
                    "band_xm_hex": [None if v is None else v.hex() for v in env["band_xm"]],
                    "band_xp_hex": [None if v is None else v.hex() for v in env["band_xp"]],
                    "pivot_band": r, "pivot_split": k,
                    "scale": str(scale),
                    "face0_raw": f0["raw"],
                    "face1_raw": f1["raw"],
                }
            return True, info
        return False, {"reason": "twoface_not_saturated", "last_opt": last_opt, "n_tent_bands": env["n_tent_bands"], "elapsed_s": round(time.time() - t0, 3)}

    def replay_witness(self, witness: dict):
        """100% solver-free independent replay (ZERO flow_gmp, ZERO scipy, ZERO numpy!)."""
        t0 = time.time()
        try:
            assert witness.get("schema") == "pc283_twoface_box2d_tent_v2"
            assert witness["law_sha256"] == self.law_sha256
            th_a = Fraction(witness["th_a"]); th_b = Fraction(witness["th_b"])
            c_a = Fraction(witness["c_a"]); c_b = Fraction(witness["c_b"])
            ok_env, env = self.build_envelopes(
                th_a, th_b, c_a, c_b,
                m_interior=int(witness["m_interior"]),
                arb_tol=float(witness["arb_tol"]),
                band_xs_hex=witness["band_xs_hex"],
                band_sl_hex=witness["band_sl_hex"],
                band_mode_u_in=witness["band_mode_u"],
                band_xm_hex_in=witness["band_xm_hex"],
                band_xp_hex_in=witness["band_xp_hex"],
            )
            if not ok_env:
                return False, env
            scale, groups, pairs, lower, complement = self._build_scaled_instance(env)
            assert str(scale) == str(witness["scale"])
            r = int(witness["pivot_band"]); k = int(witness["pivot_split"])
            band = groups[r]
            assert 0 < k < len(band)
            all_ids = set(range(len(lower)))
            f0 = self._solve_or_replay_face(groups, lower, pairs, all_ids - set(band[k:]), False, None, witness["face0_raw"])
            f1 = self._solve_or_replay_face(groups, complement, pairs, all_ids - set(band[:k]), True, None, witness["face1_raw"])
            if not (f0["saturated"] and f1["saturated"]):
                return False, {"reason": "face_not_saturated", "opt0": f0["optimum"], "opt1": f1["optimum"]}
            assert "scipy" not in sys.modules and "numpy" not in sys.modules
            return True, {
                "th_a": str(th_a), "th_b": str(th_b), "c_a": str(c_a), "c_b": str(c_b),
                "n_tent_bands": env["n_tent_bands"],
                "nodes": len(lower), "base_edges": len(pairs), "pivot_band": r, "pivot_split": k,
                "arcs_f0": f0["arcs"], "arcs_f1": f1["arcs"], "elapsed_s": round(time.time() - t0, 3),
            }
        except Exception as exc:
            return False, {"reason": f"exception: {type(exc).__name__}: {exc}"}
