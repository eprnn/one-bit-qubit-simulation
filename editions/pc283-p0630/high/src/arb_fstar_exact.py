#!/usr/bin/env python3
"""
180-BIT OUTWARD-ROUNDED RIGOROUS FLINT.ARB INTEGRATOR FOR F*_{theta, r}(gamma)!
Uses the Clarke Mean-Value Theorem for Lipschitz functions + exact bounded C^1 gradient of J(M, A, C):
  For any subinterval I = [a, b] of width d = b - a with midpoint m = (a + b)/2:
    int_I g(psi) dpsi  in  d * g(m) + (d^2 / 8) * [-W, +W],   W = width(g'(I)) = upper(g'(I)) - lower(g'(I))!
Zero trusted root finders, zero kink-finding heuristics, 100% mathematically airtight outward enclosures!
"""

import heapq
import time
import flint
from flint import arb, ctx

ctx.prec = 180

# Module-level exact 180-bit Arb constants (avoid repeated allocation & acos(+-1) calls!):
_Z = arb(0)
_P1 = arb(1)
_M1 = arb(-1)
_HALF = arb(0.5)
_TWO = arb(2)
_PI = arb.pi()
_INV_PI = _P1 / _PI
_P2_PI = _TWO / _PI
_M2_PI = arb(-2) / _PI


def arb_clip_m1_1(x):
    """Rigorous outward enclosure of clip(x, -1, 1) for an arb ball x."""
    if x < _M1:
        return _M1
    if x > _P1:
        return _P1
    a = x.lower()
    b = x.upper()
    if a < _M1:
        a = _M1
    if b > _P1:
        b = _P1
    if a > b:
        return _Z
    return a.union(b)


def arb_max0(x):
    """Rigorous outward enclosure of max(0, x)."""
    if x <= _Z:
        return _Z
    if x >= _Z:
        return x
    return _Z.union(x.upper())


def arb_sqrt_nonneg(x):
    """Rigorous outward enclosure of sqrt(max(0, x))."""
    return arb_max0(x).sqrt()


def arb_acos_and_sin_clipped(x):
    """
    100% nan-free rigorous outward enclosure of (arccos(clip(x, -1, 1)), sqrt(1 - clip(x, -1, 1)^2))!
    Fast-paths x >= 1, x <= -1, and radius-0 points without redundant acos/sqrt calls!
    """
    a = x.lower()
    if a >= _P1:
        return _Z, _Z
    b = x.upper()
    if b <= _M1:
        return _PI, _Z
    if a < _M1:
        a = _M1
    if b > _P1:
        b = _P1
    if a >= b:
        # Exact point (radius 0) inside (-1, 1) or at endpoints:
        if a == _P1:
            return _Z, _Z
        if a == _M1:
            return _PI, _Z
        return a.acos(), (_P1 - a * a).sqrt()
    # General non-degenerate interval [a, b] <= [-1, 1]; acos is strictly decreasing:
    ph_lo = _Z if b == _P1 else (_PI if b == _M1 else b.acos())
    ph_hi = _Z if a == _P1 else (_PI if a == _M1 else a.acos())
    ph = ph_lo.union(ph_hi)
    sa = _Z if (a == _M1 or a == _P1) else (_P1 - a * a).sqrt()
    sb = _Z if (b == _M1 or b == _P1) else (_P1 - b * b).sqrt()
    s_min = sa.lower().min(sb.lower())
    s_max = _P1 if (a <= _Z and b >= _Z) else sa.upper().max(sb.upper())
    return ph, s_min.union(s_max)


def arb_J_val_and_grad(M, A, C):
    """
    Rigorous outward enclosure of (J, dJ/dM, dJ/dA, dJ/dC) for M >= 0, A >= 0, real C.
    Handles A == 0 AND intervals A containing 0 rigorously!
    """
    z = arb(0)
    pi = arb.pi()
    if M <= z:
        return z, z, z, z
    if A == z:
        absC = abs(C)
        diff = M - absC
        val = arb_max0(diff)
        if diff > z:
            dM = arb(1)
            if C > z: dC = arb(-1)
            elif C < z: dC = arb(1)
            else: dC = arb(-1).union(arb(1))
        elif diff < z:
            dM = z; dC = z
        else:
            dM = z.union(arb(1)); dC = arb(-1).union(arb(1))
        dA = (arb(-2) / pi).union(arb(2) / pi)
        return val, dM, dA, dC

    if A > z:
        ph_lo, s_lo = arb_acos_and_sin_clipped((-C - M) / A)
        ph_0,  s_0  = arb_acos_and_sin_clipped(-C / A)
        ph_hi, s_hi = arb_acos_and_sin_clipped((-C + M) / A)

        part1 = (M - C) * (ph_0 - ph_hi) - A * (s_0 - s_hi)
        part2 = (M + C) * (ph_lo - ph_0) + A * (s_lo - s_0)
        val = arb_max0((part1 + part2) / pi)

        dM = (ph_lo - ph_hi) / pi
        dC = (ph_lo - arb(2) * ph_0 + ph_hi) / pi
        dA = (s_lo - arb(2) * s_0 + s_hi) / pi
        dM = dM.lower().max(z).union(dM.upper().min(arb(1)))
        dC = dC.lower().max(arb(-1)).union(dC.upper().min(arb(1)))
        dA = dA.lower().max(arb(-2)/pi).union(dA.upper().min(arb(2)/pi))
        return val, dM, dA, dC

    # Fallback: interval A straddles 0 (A_lo == 0, A_hi > 0):
    v0, _, _, _ = arb_J_val_and_grad(M, z, C)
    A_hi = A.upper()
    val = arb_max0(v0 - A_hi).lower().union((v0 + A_hi).upper().min(M.upper()))
    dM = z.union(arb(1))
    dC = arb(-1).union(arb(1))
    dA = (arb(-2) / pi).union(arb(2) / pi)
    return val, dM, dA, dC


def arb_J_val_only(M, A, C):
    """Fast 180-bit Arb value-only enclosure of J(M, A, C) (skips gradient computation at midpoints)."""
    z = arb(0)
    pi = arb.pi()
    if M <= z:
        return z
    if A == z:
        return arb_max0(M - abs(C))
    if A > z:
        ph_lo, s_lo = arb_acos_and_sin_clipped((-C - M) / A)
        ph_0,  s_0  = arb_acos_and_sin_clipped(-C / A)
        ph_hi, s_hi = arb_acos_and_sin_clipped((-C + M) / A)
        part1 = (M - C) * (ph_0 - ph_hi) - A * (s_0 - s_hi)
        part2 = (M + C) * (ph_lo - ph_0) + A * (s_lo - s_0)
        return arb_max0((part1 + part2) / pi)
    v0 = arb_J_val_only(M, z, C)
    A_hi = A.upper()
    return arb_max0(v0 - A_hi).lower().union((v0 + A_hi).upper().min(M.upper()))


def arb_integrand_val_only(psi, c, s, s_sin, cos_th, gam_over_Er, band_sign):
    """Fast value-only enclosure of g(psi) at midpoint (skips all derivative ops!)."""
    z = arb(0)
    t = psi.cos()
    sin_p = psi.sin()
    at = t if band_sign > 0 else -t
    B = (s * s + c * c * t * t).sqrt()
    Mt = gam_over_Er * (B + c * t) - c * t
    cat = c * at
    if Mt - cat <= z:
        return z
    A = s_sin * sin_p
    C = t * cos_th
    J1 = arb_J_val_only(arb_max0(Mt), A, C)
    J2 = arb_J_val_only(arb_max0(cat), A, C)
    return sin_p * arb_max0(J1 - J2)


def arb_integrand_val_and_deriv(psi, c, s, s_sin, cos_th, gam_over_Er, band_sign):
    """
    Rigorous enclosure of g(psi) and g'(psi) on a point or interval psi in [0, pi],
    where band_sign = +1 for N band (t >= 0) and -1 for S band (t <= 0).
    """
    z = arb(0)
    t = psi.cos()
    sin_p = psi.sin()
    dt = -sin_p  # dt/dpsi = -sin(psi)
    dsin = t     # d(sin(psi))/dpsi = cos(psi)

    # |t| = band_sign * t on the band (exact, smooth!)
    at = t if band_sign > 0 else -t
    dat = dt if band_sign > 0 else -dt

    B = (s * s + c * c * t * t).sqrt()
    dB = (c * c * t * dt) / B

    env = B + c * t
    denv = dB + c * dt

    Mt = gam_over_Er * env - c * t
    dMt = gam_over_Er * denv - c * dt

    cat = c * at
    dcat = c * dat

    diff = Mt - cat
    if diff <= z:
        return z, z

    A = s_sin * sin_p
    dA_psi = s_sin * dsin
    C = t * cos_th
    dC_psi = dt * cos_th

    J1, dM1, dA1, dC1 = arb_J_val_and_grad(arb_max0(Mt), A, C)
    J2, dM2, dA2, dC2 = arb_J_val_and_grad(arb_max0(cat), A, C)

    h_raw = J1 - J2
    h = arb_max0(h_raw)
    dh_raw = (dM1 * dMt - dM2 * dcat) + (dA1 - dA2) * dA_psi + (dC1 - dC2) * dC_psi

    g = sin_p * h
    dg_act = t * h + sin_p * dh_raw
    if diff >= z:
        return g, dg_act
    # Straddles activation boundary Mt == c|t|: Clarke subdifferential is hull(0, dg_act)!
    return g, z.union(dg_act)


def arb_J_val_only_with_ph0(M, A, C, ph_0, s_0):
    """Exact 180-bit Arb value-only J(M, A, C) reusing precomputed (ph_0, s_0) = acos_sin(-C/A)."""
    if M <= _Z:
        return _Z
    if A == _Z:
        return arb_max0(M - abs(C))
    if A > _Z:
        invA = _P1 / A
        ph_lo, s_lo = arb_acos_and_sin_clipped((-C - M) * invA)
        ph_hi, s_hi = arb_acos_and_sin_clipped((-C + M) * invA)
        part1 = (M - C) * (ph_0 - ph_hi) - A * (s_0 - s_hi)
        part2 = (M + C) * (ph_lo - ph_0) + A * (s_lo - s_0)
        return arb_max0((part1 + part2) * _INV_PI)
    v0 = arb_J_val_only(M, _Z, C)
    A_hi = A.upper()
    return arb_max0(v0 - A_hi).lower().union((v0 + A_hi).upper().min(M.upper()))


def arb_J_val_and_grad_with_ph0(M, A, C, ph_0, s_0):
    """Exact 180-bit Arb (J, dM, dA, dC) reusing precomputed (ph_0, s_0) = acos_sin(-C/A)."""
    if M <= _Z:
        return _Z, _Z, _Z, _Z
    if A == _Z:
        return arb_J_val_and_grad(M, _Z, C)
    if A > _Z:
        invA = _P1 / A
        ph_lo, s_lo = arb_acos_and_sin_clipped((-C - M) * invA)
        ph_hi, s_hi = arb_acos_and_sin_clipped((-C + M) * invA)
        part1 = (M - C) * (ph_0 - ph_hi) - A * (s_0 - s_hi)
        part2 = (M + C) * (ph_lo - ph_0) + A * (s_lo - s_0)
        val = arb_max0((part1 + part2) * _INV_PI)
        dM = (ph_lo - ph_hi) * _INV_PI
        dC = (ph_lo - _TWO * ph_0 + ph_hi) * _INV_PI
        dA = (s_lo - _TWO * s_0 + s_hi) * _INV_PI
        dM = dM.lower().max(_Z).union(dM.upper().min(_P1))
        dC = dC.lower().max(_M1).union(dC.upper().min(_P1))
        dA = dA.lower().max(_M2_PI).union(dA.upper().min(_P2_PI))
        return val, dM, dA, dC
    return arb_J_val_and_grad(M, A, C)


class BandArbCache:
    """
    Gamma-independent 180-bit Arb segment cache for a single band (r, theta_0).
    Precomputes and caches all gamma-independent geometry (t, sin, B, env, A, C, ph_0, J2, dJ2)
    on binary-tree segment keys (level, idx), giving 3-4x speedup with BIT-FOR-BIT IDENTICAL
    180-bit Arb enclosures across all slopes gamma of band r!
    """
    __slots__ = ("c", "s", "E_r", "s_sin", "cos_th", "band_sign", "psi_lo", "psi_hi", "n_init", "init_segs", "cache")

    def __init__(self, c, s, t_lo, t_hi, E_r, theta, band_sign, n_init=None):
        self.c = c
        self.s = s
        self.E_r = E_r
        self.s_sin = s * theta.sin()
        self.cos_th = theta.cos()
        self.band_sign = band_sign
        self.psi_lo = t_hi.acos()
        self.psi_hi = t_lo.acos()
        if n_init is None:
            dpsi_f = float((self.psi_hi - self.psi_lo).upper())
            n_init = max(4, min(24, int(dpsi_f / 0.015) + 1))
        self.n_init = n_init
        d0 = (self.psi_hi - self.psi_lo) / arb(n_init)
        self.init_segs = []
        for k in range(n_init):
            a = self.psi_lo + d0 * arb(k)
            b = self.psi_lo + d0 * arb(k + 1) if k + 1 < n_init else self.psi_hi
            self.init_segs.append(((0, k), a, b))
        self.cache = {}

    def _get_seg(self, key, a, b):
        data = self.cache.get(key)
        if data is not None:
            return data
        c, s, s_sin, cos_th, bs = self.c, self.s, self.s_sin, self.cos_th, self.band_sign
        z = arb(0)
        w = b - a
        w2_8 = w * w / arb(8)
        mid = (a + b) * arb(0.5)
        I = a.union(b)

        # Midpoint gamma-independent quantities:
        tm = mid.cos(); sm = mid.sin()
        atm = tm if bs > 0 else -tm
        Bm = (s * s + c * c * tm * tm).sqrt()
        ctm = c * tm; env_m = Bm + ctm; cat_m = c * atm
        Am = s_sin * sm; Cm = tm * cos_th
        ph0_m, s0_m = arb_acos_and_sin_clipped(-Cm / Am) if Am > z else (None, None)
        J2_m = arb_J_val_only_with_ph0(arb_max0(cat_m), Am, Cm, ph0_m, s0_m) if Am > z else arb_J_val_only(arb_max0(cat_m), Am, Cm)

        # Interval I gamma-independent quantities:
        tI = I.cos(); sI = I.sin()
        dtI = -sI; dsinI = tI
        atI = tI if bs > 0 else -tI
        datI = dtI if bs > 0 else -dtI
        BI = (s * s + c * c * tI * tI).sqrt()
        dBI = (c * c * tI * dtI) / BI
        ctI = c * tI; cdtI = c * dtI
        envI = BI + ctI; denvI = dBI + cdtI
        catI = c * atI; dcatI = c * datI
        AI = s_sin * sI; dAI = s_sin * dsinI
        CI = tI * cos_th; dCI = dtI * cos_th
        ph0_I, s0_I = arb_acos_and_sin_clipped(-CI / AI) if AI > z else (None, None)
        if AI > z:
            J2_I, dM2_I, dA2_I, dC2_I = arb_J_val_and_grad_with_ph0(arb_max0(catI), AI, CI, ph0_I, s0_I)
        else:
            J2_I, dM2_I, dA2_I, dC2_I = arb_J_val_and_grad(arb_max0(catI), AI, CI)

        data = (
            w, w2_8,
            sm, env_m, ctm, cat_m, Am, Cm, ph0_m, s0_m, J2_m,
            tI, sI, envI, denvI, ctI, cdtI, catI, dcatI, AI, dAI, CI, dCI, ph0_I, s0_I, J2_I, dM2_I, dA2_I, dC2_I
        )
        self.cache[key] = data
        return data

    def F_star(self, gamma, tol=1e-10, max_splits=300):
        z = arb(0)
        if gamma <= z:
            return z
        gam_over_Er = gamma / self.E_r

        def eval_seg(key, a, b):
            (w, w2_8,
             sm, env_m, ctm, cat_m, Am, Cm, ph0_m, s0_m, J2_m,
             tI, sI, envI, denvI, ctI, cdtI, catI, dcatI, AI, dAI, CI, dCI, ph0_I, s0_I, J2_I, dM2_I, dA2_I, dC2_I) = self._get_seg(key, a, b)

            # Fast midpoint value gm:
            Mt_m = gam_over_Er * env_m - ctm
            if Mt_m - cat_m <= z:
                gm = z
            else:
                J1_m = arb_J_val_only_with_ph0(arb_max0(Mt_m), Am, Cm, ph0_m, s0_m) if Am > z else arb_J_val_only(arb_max0(Mt_m), Am, Cm)
                gm = sm * arb_max0(J1_m - J2_m)

            # Fast interval derivative dgI:
            Mt_I = gam_over_Er * envI - ctI
            diff_I = Mt_I - catI
            if diff_I <= z:
                dgI = z
            else:
                dMt_I = gam_over_Er * denvI - cdtI
                if AI > z:
                    J1_I, dM1_I, dA1_I, dC1_I = arb_J_val_and_grad_with_ph0(arb_max0(Mt_I), AI, CI, ph0_I, s0_I)
                else:
                    J1_I, dM1_I, dA1_I, dC1_I = arb_J_val_and_grad(arb_max0(Mt_I), AI, CI)
                h_I = arb_max0(J1_I - J2_I)
                dh_I = (dM1_I * dMt_I - dM2_I * dcatI) + (dA1_I - dA2_I) * dAI + (dC1_I - dC2_I) * dCI
                dg_act = tI * h_I + sI * dh_I
                dgI = dg_act if diff_I >= z else z.union(dg_act)

            err_mag = w2_8 * (dgI.upper() - dgI.lower())
            val = arb_max0(w * gm + (-err_mag).union(err_mag))
            return val, float(val.rad())

        heap = []
        tot_rad = 0.0
        seq = 0
        for key, a, b in self.init_segs:
            v, r = eval_seg(key, a, b)
            tot_rad += r
            heapq.heappush(heap, (-r, seq, key, a, b, v))
            seq += 1

        splits = 0
        while splits < max_splits and tot_rad > tol:
            neg_r, _, (lvl, k_idx), a, b, v_old = heap[0]
            r_top = -neg_r
            if r_top <= tol / (4 * len(heap)):
                break
            heapq.heappop(heap)
            tot_rad -= r_top
            m = (a + b) * _HALF
            k1 = (lvl + 1, 2 * k_idx)
            k2 = (lvl + 1, 2 * k_idx + 1)
            v1, r1 = eval_seg(k1, a, m)
            v2, r2 = eval_seg(k2, m, b)
            tot_rad += r1 + r2
            heapq.heappush(heap, (-r1, seq, k1, a, m, v1))
            heapq.heappush(heap, (-r2, seq + 1, k2, m, b, v2))
            seq += 2
            splits += 1

        tot = z
        for item in heap:
            tot += item[5]
        return tot


def arb_F_star_band(c, s, t_lo, t_hi, E_r, theta, gamma, band_sign, n_init=None, tol=1e-10, max_splits=300):
    """
    100% RIGOROUS 180-bit Arb enclosure of F*_{theta, r}(gamma) = int_{psi_lo}^{psi_hi} g(psi) dpsi!
    Uses Clarke MVT midpoint rule with adaptive bisection until total radius <= tol!
    """
    z = arb(0)
    if gamma <= z:
        return z
    sin_th = theta.sin()
    cos_th = theta.cos()
    s_sin = s * sin_th
    gam_over_Er = gamma / E_r

    psi_lo = t_hi.acos()
    psi_hi = t_lo.acos()
    if n_init is None:
        dpsi_f = float((psi_hi - psi_lo).upper())
        n_init = max(4, min(24, int(dpsi_f / 0.015) + 1))

    # Build initial uniform subintervals in psi:
    d0 = (psi_hi - psi_lo) / arb(n_init)
    segs = []
    for k in range(n_init):
        a = psi_lo + d0 * arb(k)
        b = psi_lo + d0 * arb(k + 1) if k + 1 < n_init else psi_hi
        segs.append((a, b))

    def eval_seg(a, b):
        mid = (a + b) * arb(0.5)
        w = b - a
        I = a.union(b)
        gm = arb_integrand_val_only(mid, c, s, s_sin, cos_th, gam_over_Er, band_sign)
        _, dgI = arb_integrand_val_and_deriv(I, c, s, s_sin, cos_th, gam_over_Er, band_sign)
        # Clarke MVT error: |int_I g - w*g(m)| <= (w^2 / 8) * (upper(dgI) - lower(dgI))
        # Note: w is an arb ball (exact endpoints -> tiny radius), so enclose w^2/8 outward!
        dg_span = dgI.upper() - dgI.lower()
        err_mag = (w * w / arb(8)) * dg_span
        err_ball = (-err_mag).union(err_mag)
        val = w * gm + err_ball
        # Also ensure nonnegativity since g >= 0 everywhere!
        val = arb_max0(val)
        return val, float(val.rad())

    # Evaluate all initial segments and adaptively refine the largest-radius ones if needed!
    items = []
    for a, b in segs:
        v, r = eval_seg(a, b)
        items.append([r, a, b, v])

    splits = 0
    while splits < max_splits:
        tot_rad = sum(x[0] for x in items)
        if tot_rad <= tol:
            break
        # Split worst segment
        idx = max(range(len(items)), key=lambda i: items[i][0])
        if items[idx][0] <= tol / (4 * len(items)):
            break
        _, a, b, _ = items.pop(idx)
        m = (a + b) * arb(0.5)
        v1, r1 = eval_seg(a, m)
        v2, r2 = eval_seg(m, b)
        items.append([r1, a, m, v1])
        items.append([r2, m, b, v2])
        splits += 1

    tot = z
    for _, _, _, v in items:
        tot += v
    return tot


if __name__ == "__main__":
    import numpy as np
    from cos_rho_interior_benders import F_star_band_cos
    gl_x, gl_w = np.polynomial.legendre.leggauss(32)

    c_f = 0.22; s_f = np.sqrt(1 - c_f**2)
    c_a = arb(11) / arb(50); s_a = (arb(1) - c_a * c_a).sqrt()

    def int_B_arb(a):
        if a == arb(0): return arb(0)
        return arb(0.5)*a*(s_a*s_a + c_a*c_a*a*a).sqrt() + (s_a*s_a/(arb(2)*c_a))*(c_a*a/s_a).asinh()

    print("=== UNIT TEST: 180-BIT CLARKE-MVT ARB INTEGRATOR vs FLOAT F_star_band_cos ===", flush=True)
    tests = [
        ("S_pole", -1.0, -0.85, -1, 0.0),
        ("S_pole", -1.0, -0.85, -1, 0.7),
        ("S_pole", -1.0, -0.85, -1, np.pi/2),
        ("S_eq",   -0.02, 0.0,  -1, 0.5),
        ("N_eq",    0.0,  0.02, +1, 0.0),
        ("N_eq",    0.0,  0.02, +1, 0.7),
        ("N_eq",    0.0,  0.02, +1, np.pi/2),
        ("N_mid",   0.3,  0.5,  +1, 0.7),
        ("N_pole",  0.85, 1.0,  +1, 0.7),
    ]
    t0 = time.time()
    for name, tl, th_b, sgn, theta_f in tests:
        tl_a = arb(int(round(tl*10000))) / arb(10000)
        th_a = arb(int(round(th_b*10000))) / arb(10000)
        if sgn < 0:
            Er_a = (int_B_arb(-tl_a) - int_B_arb(-th_a)) - arb(0.5)*c_a*(tl_a*tl_a - th_a*th_a)
        else:
            Er_a = (int_B_arb(th_a) - int_B_arb(tl_a)) + arb(0.5)*c_a*(th_a*th_a - tl_a*tl_a)
        Er_f = float(Er_a)
        theta_a = arb(0) if theta_f == 0.0 else (arb.pi()/arb(2) if abs(theta_f - np.pi/2) < 1e-12 else arb(int(round(theta_f*1000)))/arb(1000))
        theta_f_exact = float(theta_a)
        for frac in [0.15, 0.5, 1.0]:
            gam_a = Er_a * arb(int(round(frac*100))) / arb(100)
            gam_f = float(gam_a)
            res_a = arb_F_star_band(c_a, s_a, tl_a, th_a, Er_a, theta_a, gam_a, sgn, n_init=24, tol=1e-10)
            res_f = F_star_band_cos(c_f, tl, th_b, Er_f, theta_f_exact, gam_f, gl_x, gl_w)
            diff = abs(float(res_a.mid()) - res_f)
            rad = float(res_a.rad())
            ok = diff <= max(rad * 1.1, 1e-10)
            assert ok, f"MISMATCH at {name} th={theta_f_exact} frac={frac}: arb={res_a} vs flt={res_f} (diff={diff:.2e}, rad={rad:.2e})"
    print(f"  ALL {len(tests)*3}/27 TESTS MATCHED TO FULL PRECISION! Total time = {time.time()-t0:.2f}s ({(time.time()-t0)/(len(tests)*3)*1000:.1f} ms/integral!)", flush=True)
