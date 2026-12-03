#!/usr/bin/env python3
"""
180-BIT OUTWARD-ROUNDED FLINT.ARB INTEGRATOR FOR SHIFTED-CENTER FIXED-Q TARGET F*_{theta, c_star, r}(gamma)!
Separates FROZEN law measure mu_r (c_0, s_0, E_{0,r}, env = B_0(|t|) + c_0*t)
from target state (c_star, s_star) in the numerator:
  rho_{theta, c_star, r}^{(Q)}(t, phi) = E_{0,r} * [2*c_star*t_+ + (|D(theta, c_star)| - c_star*|t|)_+] / (B_0(|t|) + c_0*t).
Bit-for-bit identical to BandArbCache when c_star == c_0!
"""
import heapq
from flint import arb, ctx
from arb_fstar_exact import (
    _Z, _P1, _HALF,
    arb_max0,
    arb_acos_and_sin_clipped,
    arb_J_val_only,
    arb_J_val_and_grad,
    arb_J_val_only_with_ph0,
    arb_J_val_and_grad_with_ph0,
)

ctx.prec = 180


class BandArbCacheShifted:
    """
    Gamma-independent 180-bit Arb segment cache for fixed frozen band mu_r (c_0, s_0, E_{0,r})
    evaluated against ANY target state (c_star, s_star) at polar angle theta!
    """
    __slots__ = (
        "c0", "s0", "c_star", "s_star", "E_r", "s_star_sin", "cos_th",
        "band_sign", "psi_lo", "psi_hi", "n_init", "init_segs", "cache",
    )

    def __init__(self, c0, s0, c_star, s_star, t_lo, t_hi, E_r, theta, band_sign, n_init=None):
        self.c0 = c0
        self.s0 = s0
        self.c_star = c_star
        self.s_star = s_star
        self.E_r = E_r
        self.s_star_sin = s_star * theta.sin()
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
        c0, s0 = self.c0, self.s0
        cs, ss_sin, cos_th, bs = self.c_star, self.s_star_sin, self.cos_th, self.band_sign
        z = arb(0)
        w = b - a
        w2_8 = w * w / arb(8)
        mid = (a + b) * arb(0.5)
        I = a.union(b)

        # Midpoint gamma-independent quantities:
        tm = mid.cos(); sm = mid.sin()
        atm = tm if bs > 0 else -tm
        B0m = (s0 * s0 + c0 * c0 * tm * tm).sqrt()
        env_m = B0m + c0 * tm
        cstm = cs * tm
        cat_m = cs * atm
        Am = ss_sin * sm; Cm = tm * cos_th
        ph0_m, s0_m = arb_acos_and_sin_clipped(-Cm / Am) if Am > z else (None, None)
        J2_m = arb_J_val_only_with_ph0(arb_max0(cat_m), Am, Cm, ph0_m, s0_m) if Am > z else arb_J_val_only(arb_max0(cat_m), Am, Cm)

        # Interval I gamma-independent quantities:
        tI = I.cos(); sI = I.sin()
        dtI = -sI; dsinI = tI
        atI = tI if bs > 0 else -tI
        datI = dtI if bs > 0 else -dtI
        B0I = (s0 * s0 + c0 * c0 * tI * tI).sqrt()
        dB0I = (c0 * c0 * tI * dtI) / B0I
        envI = B0I + c0 * tI
        denvI = dB0I + c0 * dtI
        cstI = cs * tI; csdtI = cs * dtI
        catI = cs * atI; dcatI = cs * datI
        AI = ss_sin * sI; dAI = ss_sin * dsinI
        CI = tI * cos_th; dCI = dtI * cos_th
        ph0_I, s0_I = arb_acos_and_sin_clipped(-CI / AI) if AI > z else (None, None)
        if AI > z:
            J2_I, dM2_I, dA2_I, dC2_I = arb_J_val_and_grad_with_ph0(arb_max0(catI), AI, CI, ph0_I, s0_I)
        else:
            J2_I, dM2_I, dA2_I, dC2_I = arb_J_val_and_grad(arb_max0(catI), AI, CI)

        data = (
            w, w2_8,
            sm, env_m, cstm, cat_m, Am, Cm, ph0_m, s0_m, J2_m,
            tI, sI, envI, denvI, cstI, csdtI, catI, dcatI, AI, dAI, CI, dCI, ph0_I, s0_I, J2_I, dM2_I, dA2_I, dC2_I,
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
             sm, env_m, cstm, cat_m, Am, Cm, ph0_m, s0_m, J2_m,
             tI, sI, envI, denvI, cstI, csdtI, catI, dcatI, AI, dAI, CI, dCI, ph0_I, s0_I, J2_I, dM2_I, dA2_I, dC2_I) = self._get_seg(key, a, b)

            Mt_m = gam_over_Er * env_m - cstm
            if Mt_m - cat_m <= z:
                gm = z
            else:
                J1_m = arb_J_val_only_with_ph0(arb_max0(Mt_m), Am, Cm, ph0_m, s0_m) if Am > z else arb_J_val_only(arb_max0(Mt_m), Am, Cm)
                gm = sm * arb_max0(J1_m - J2_m)

            Mt_I = gam_over_Er * envI - cstI
            diff_I = Mt_I - catI
            if diff_I <= z:
                dgI = z
            else:
                dMt_I = gam_over_Er * denvI - csdtI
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
