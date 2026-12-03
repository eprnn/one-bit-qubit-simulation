"""Outward Hall tent for the normalized positive-part first proposal."""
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


def rational(text):
    value = Fraction(text)
    return fmpq(value.numerator, value.denominator)


def primitive(c, s, t):
    z = c*t
    return (t*(s*s+z*z).sqrt()+(s*s/c)*(z/s).asinh()-c*t*t)/2


def first_mass(c, a):
    """Integrate (G-a*nu)_+ using its exact piecewise primitive."""
    c_ball, a_ball = arb(c), arb(a)
    s = (1-c_ball*c_ball).sqrt()
    crossover = arb(1)
    if a > (1-c)/2:
        crossover = s/(2*(a_ball*(c_ball+a_ball)).sqrt())
    return (primitive(c_ball,s,arb(1))+primitive(c_ball,s,crossover)
            -a_ball*crossover*crossover)


def a_bracket(c):
    """Enclose the unique normalization root in a dyadic interval."""
    lower, upper = fmpq(0), fmpq(1)
    if not first_mass(c,lower) > 1:
        raise ValueError("An initial first-law mass above one is required")
    while not first_mass(c,upper) < 1:
        upper *= 2
    for _ in range(44):
        midpoint = (lower+upper)/2
        mass = first_mass(c,midpoint)
        if mass > 1:
            lower = midpoint
        elif mass < 1:
            upper = midpoint
        else:
            break
    return lower, upper


def boxes(c_lower, c_upper, polar, latitudes, azimuths, cut_bins, a_lower, a_upper):
    c_lo, c_hi = arb(c_lower), arb(c_upper)
    s_lo=(1-c_hi*c_hi).sqrt()
    s_hi=(1-c_lo*c_lo).sqrt()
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
    a_north_l = 4*floor_product(low(arb(a_lower)),t_l)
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
        # G+delta=max(G,a*nu). The correction vanishes in the south,
        # where r and G have their reflected northern values.
        south_complement = np.maximum(0, envelope-r_h)
        north_complement = np.maximum(0, np.maximum(envelope,a_north_l)-r_h)
        scaled_r = r_l*cut_bins
        scaled_south = south_complement*cut_bins
        scaled_north = north_complement*cut_bins
        for j in range(cut_bins):
            # w=1-nu(A) lies in [j/cut_bins,(j+1)/cut_bins]. Both denominators
            # below are strictly positive even for the first and last bins.
            r_term = scaled_r//(j+1)
            south_tent = np.minimum(r_term, scaled_south//(cut_bins-j))
            north_tent = np.minimum(r_term, scaled_north//(cut_bins-j))
            row_integrand = (south_tent+north_tent).sum(axis=1, dtype=np.int64)
            numerator = sum(int(a)*int(b) for a,b in zip(row_integrand,radial_weight))
            if worst is None or numerator < worst[0]:
                worst = numerator, i, j
    numerator, polar_band, cut_band = worst
    bound = fmpq(numerator, 2*azimuths*SCALE*SCALE)
    margin = arb(bound)-arb(a_upper)
    status = "POS" if margin > 0 else "HALL_UNRESOLVED"
    return status, bound, margin, (polar_band, cut_band)


def main():
    global SCALE
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lower", type=rational, default=rational(".46"))
    parser.add_argument("--upper", type=rational, default=rational(".52"))
    parser.add_argument("--width", type=rational, default=rational(".002"))
    parser.add_argument("--polar", type=int, default=192)
    parser.add_argument("--latitudes", type=int, default=192)
    parser.add_argument("--azimuths", type=int, default=384)
    parser.add_argument("--cut-bins", type=int, default=48)
    parser.add_argument("--scale", type=int, default=10**9)
    parser.add_argument("--require-all", action="store_true")
    args = parser.parse_args()
    SCALE = args.scale
    assert 0<args.lower<=args.upper<1 and args.width>0
    assert 1<=SCALE<=10**9 and args.azimuths>0 and args.cut_bins>0
    assert args.polar>0 and args.latitudes>0
    # Each tent is at most 2*SCALE*cut_bins from its r term. We sum
    # both hemispheres in int64, then integrate rows as Python integers.
    assert 4*SCALE*args.cut_bins*args.azimuths < 2**63
    ctx.prec = 160
    lower = args.lower
    positive = []
    worst_margin = None
    print(f"scale={SCALE} angular_boxes={args.polar}x{args.latitudes}x{args.azimuths} "
          f"cut_bins={args.cut_bins}", flush=True)
    previous_a = a_bracket(lower)
    while True:
        upper = min(lower+args.width, args.upper)
        next_a = previous_a if upper == lower else a_bracket(upper)
        # For fixed a, G and the first-law mass both decrease with c.
        a_lower, a_upper = next_a[0], previous_a[1]
        if a_upper > 1:
            raise ValueError("The fixed-point angular bounds require a <= 1")
        status, bound, margin, bands = boxes(
            lower, upper, args.polar, args.latitudes, args.azimuths, args.cut_bins,
            a_lower, a_upper,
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
        print(f"c=[{lower},{upper}] a=[{a_lower},{a_upper}]{details} {status}", flush=True)
        if status == "POS":
            if positive and positive[-1][1] == lower:
                positive[-1] = positive[-1][0], upper
            else:
                positive.append((lower, upper))
        if upper == args.upper:
            break
        lower = upper
        previous_a = next_a
    print("Covered c intervals:", ", ".join(f"[{lo},{hi}]" for lo,hi in positive))
    if worst_margin is not None:
        print(f"Smallest margin lower endpoint {worst_margin[0].str(20)} "
              f"on [{worst_margin[1]},{worst_margin[2]}]")
    if args.require_all and positive != [(args.lower, args.upper)]:
        raise SystemExit("The requested interval lacks a complete certificate.")


if __name__ == "__main__":
    main()
