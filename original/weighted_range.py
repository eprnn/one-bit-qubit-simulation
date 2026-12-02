"""Outward uniform Hall tent over c, setting and target cut mass."""
import argparse
from fractions import Fraction

import numpy as np
from flint import arb, ctx, fmpq

SCALE = 10**9


def low(value):
    return int((value*SCALE).lower().floor().unique_fmpz())


def high(value):
    return int((value*SCALE).upper().ceil().unique_fmpz())


def nonnegative(values):
    return (
        np.array([max(0, low(value)) for value in values], dtype=np.int64),
        np.array([min(SCALE, high(value)) for value in values], dtype=np.int64),
    )


def floor_product(a, b):
    return (a*b)//SCALE


def ceiling_product(a, b):
    return -((-a*b)//SCALE)


def epsilon(c):
    value = arb(c)
    return -value+(1-value*value)*value.atanh()/value


def rational(text):
    value = Fraction(text)
    return fmpq(value.numerator, value.denominator)


def boxes(c_lower, c_upper, polar, latitudes, azimuths, cut_bins):
    c_lo, c_hi = arb(c_lower), arb(c_upper)
    s_lo=(1-c_hi*c_hi).sqrt()
    s_hi=(1-c_lo*c_lo).sqrt()
    eps_hi=epsilon(c_lower)
    eps_lo=epsilon(c_upper)
    if not eps_lo > 0:
        raise ValueError("epsilon must be positive on each input interval")
    # The north density is minimized at t=1. The pole value increases
    # with c since epsilon'(c) < -1-c on (0,1).
    density_lower = 2*(1-c_lo)-4*eps_hi
    if density_lower < 0:
        return "NEGATIVE_FIRST_LAW", density_lower, None, None, None
    if not density_lower > 0:
        return "FIRST_LAW_UNRESOLVED", density_lower, None, None, None
    thetas=[arb.pi()*j/(2*polar) for j in range(polar+1)]
    etas=[arb.pi()*j/(2*latitudes) for j in range(latitudes+1)]
    phis=[arb.pi()*j/azimuths for j in range(azimuths+1)]
    tc_l,tc_h=nonnegative([a.cos() for a in thetas])
    ts_l,ts_h=nonnegative([a.sin() for a in thetas])
    lc_l,lc_h=nonnegative([a.cos() for a in etas])
    ls_l,ls_h=nonnegative([a.sin() for a in etas])
    pc_l=np.array([max(-SCALE,low(a.cos())) for a in phis[1:]],dtype=np.int64)[None,:]
    pc_h=np.array([min(SCALE,high(a.cos())) for a in phis[:-1]],dtype=np.int64)[None,:]
    t_l,t_h=lc_l[1:,None],lc_h[:-1,None]
    sine_l,sine_h=ls_l[:-1,None],ls_h[1:,None]
    radial_weight=np.maximum(0,lc_l[:-1]-lc_h[1:])
    # G is decreasing in t, hence its minimum on each radial box is at cos(eta_left).
    envelope=np.array([low(2*((s_lo*s_lo+c_hi*c_hi*a.cos()**2).sqrt()-c_hi*a.cos()))
                       for a in etas[:-1]],dtype=np.int64)[:,None]
    ct_l=floor_product(low(c_lo),t_l)
    ct_h=ceiling_product(high(c_hi),t_h)
    worst = None
    for i in range(polar):
        baseline_l=floor_product(tc_l[i+1],t_l)
        baseline_h=ceiling_product(tc_h[i],t_h)
        transverse_l=floor_product(floor_product(low(s_lo),ts_l[i]),sine_l)
        transverse_h=ceiling_product(ceiling_product(high(s_hi),ts_h[i+1]),sine_h)
        phased_l=np.minimum(floor_product(transverse_l,pc_l),floor_product(transverse_h,pc_l))
        phased_h=np.maximum(ceiling_product(transverse_l,pc_h),ceiling_product(transverse_h,pc_h))
        dot_l,dot_h=baseline_l+phased_l,baseline_h+phased_h
        abs_l=np.maximum(np.maximum(dot_l,-dot_h),0)
        abs_h=np.maximum(np.abs(dot_l),np.abs(dot_h))
        r_l=2*np.maximum(0,abs_l-ct_h)
        r_h=2*np.maximum(0,abs_h-ct_l)
        complement_l = np.maximum(0, envelope-r_h)
        scaled_r = r_l*cut_bins
        scaled_complement = complement_l*cut_bins
        for j in range(cut_bins):
            # w=nu(A) lies in [j/cut_bins,(j+1)/cut_bins]. Both denominators
            # below are strictly positive even for the first and last bins.
            tent = np.minimum(scaled_r//(j+1), scaled_complement//(cut_bins-j))
            row_integrand = tent.sum(axis=1, dtype=np.int64)
            numerator = sum(int(a)*int(b) for a,b in zip(row_integrand,radial_weight))
            if worst is None or numerator < worst[0]:
                worst = numerator, i, j
    numerator, polar_band, cut_band = worst
    # Antipodal symmetry doubles the north-hemisphere integral.
    bound = fmpq(numerator, azimuths*SCALE*SCALE)
    margin = arb(bound)-eps_hi
    status = "POS" if margin > 0 else "HALL_UNRESOLVED"
    return status, density_lower, bound, margin, (polar_band, cut_band)


def main():
    global SCALE
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lower", type=rational, default=rational(".56"))
    parser.add_argument("--upper", type=rational, default=rational(".652"))
    parser.add_argument("--width", type=rational, default=rational(".004"))
    parser.add_argument("--polar", type=int, default=96)
    parser.add_argument("--latitudes", type=int, default=96)
    parser.add_argument("--azimuths", type=int, default=192)
    parser.add_argument("--cut-bins", type=int, default=32)
    parser.add_argument("--scale", type=int, default=10**9)
    parser.add_argument("--require-all", action="store_true")
    args = parser.parse_args()
    SCALE = args.scale
    assert 0<args.lower<=args.upper<1 and args.width>0
    assert 1<=SCALE<=10**9 and args.azimuths>0 and args.cut_bins>0
    assert args.polar>0 and args.latitudes>0
    # Cell values are at most 2*SCALE before the cut scaling. The
    # weighted integral is accumulated with arbitrary-precision integers.
    assert 2*SCALE*args.cut_bins*args.azimuths < 2**63
    ctx.prec = 160
    lower = args.lower
    positive = []
    worst_margin = None
    print(f"scale={SCALE} angular_boxes={args.polar}x{args.latitudes}x{args.azimuths} "
          f"cut_bins={args.cut_bins}", flush=True)
    while True:
        upper = min(lower+args.width, args.upper)
        status, density, bound, margin, bands = boxes(
            lower, upper, args.polar, args.latitudes, args.azimuths, args.cut_bins
        )
        details = ""
        if bound is not None:
            polar_band, cut_band = bands
            w_lo = fmpq(cut_band, args.cut_bins)
            w_hi = fmpq(cut_band+1, args.cut_bins)
            details = (f" tent_lower={bound} margin={margin.str(18)} "
                       f"worst_w=[{w_lo},{w_hi}] worst_polar_band={polar_band}")
            if worst_margin is None or margin.lower() < worst_margin[0]:
                worst_margin = margin.lower(), lower, upper
        print(f"c=[{lower},{upper}] density_bound={density.str(18)}{details} {status}", flush=True)
        if status == "POS":
            if positive and positive[-1][1] == lower:
                positive[-1] = positive[-1][0], upper
            else:
                positive.append((lower, upper))
        if upper == args.upper:
            break
        lower = upper
    print("Covered c intervals:", ", ".join(f"[{lo},{hi}]" for lo,hi in positive))
    if worst_margin is not None:
        print(f"Smallest margin lower endpoint {worst_margin[0].str(20)} "
              f"on [{worst_margin[1]},{worst_margin[2]}]")
    if args.require_all and positive != [(args.lower, args.upper)]:
        raise SystemExit("The requested interval lacks a complete certificate.")


if __name__ == "__main__":
    main()
