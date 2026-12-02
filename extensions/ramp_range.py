"""Outward Hall bounds for the ramp-and-plateau north backup."""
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


def backup(t, gain, plateau):
    value = gain*t
    if value < plateau:
        return value
    if value > plateau:
        return plateau
    return value.min(plateau)


def envelope(c, t):
    z = c*t
    return 2*((1-c*c+z*z).sqrt()-z)


def northern_baseline(c, t, switch):
    return 4*c*(t-switch).nonnegative_part()


def a_bracket(c_lower, c_upper, gain, switch, panels):
    """Use exact radial endpoint sums for a root valid on an entire c box."""
    c_lo, c_hi = arb(c_lower), arb(c_upper)
    plateau = gain*switch
    ts = [arb(j)/panels for j in range(panels+1)]
    g_l = np.array([low(envelope(c_hi,t)) for t in ts[1:]], dtype=np.int64)
    g_h = np.array([high(envelope(c_lo,t)) for t in ts[:-1]], dtype=np.int64)
    b_l = np.array([max(0,low(northern_baseline(c_lo,t,switch))) for t in ts[:-1]], dtype=np.int64)
    b_h = np.array([high(northern_baseline(c_hi,t,switch)) for t in ts[1:]], dtype=np.int64)
    nu_l = np.array([max(0,low(backup(t,gain,plateau))) for t in ts[:-1]], dtype=np.int64)
    nu_h = np.array([high(backup(t,gain,plateau)) for t in ts[1:]], dtype=np.int64)
    target = 2*panels*SCALE
    south_l = int(g_l.sum(dtype=np.int64))
    south_h = int(g_h.sum(dtype=np.int64))

    def mass_lower(a):
        north = np.maximum(0,g_l+b_l-ceiling_product(a,nu_h))
        return south_l+int(north.sum(dtype=np.int64))

    def mass_upper(a):
        north = np.maximum(0,g_h+b_h-floor_product(a,nu_l))
        return south_h+int(north.sum(dtype=np.int64))

    if mass_lower(0) <= target or mass_upper(2*SCALE) >= target:
        raise ValueError("The trial normalization bracket [0,2] was not certified")
    lo, hi = 0, 2*SCALE
    while hi-lo>1:
        mid = (lo+hi)//2
        if mass_lower(mid)>target:
            lo = mid
        else:
            hi = mid
    a_lo = lo
    lo, hi = 0, 2*SCALE
    while hi-lo>1:
        mid = (lo+hi)//2
        if mass_upper(mid)<target:
            hi = mid
        else:
            lo = mid
    a_hi = hi
    return a_lo, a_hi, fmpq(mass_lower(a_lo),target), fmpq(mass_upper(a_hi),target)


def boxes(c_lower, c_upper, polar, latitudes, azimuths, cut_bins, a_lower, a_upper, gain, switch):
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
    radial = [a.cos() for a in etas]
    envelope_l = np.array([low(envelope(c_hi,t)) for t in radial[:-1]],dtype=np.int64)[:,None]
    above_switch_l = np.array([max(0,low(northern_baseline(c_lo,t,switch)))
                               for t in radial[1:]],dtype=np.int64)[:,None]
    a_ball = arb(a_lower)/SCALE
    plateau = gain*switch
    # The function a*nu(t)-b(t) is concave in the north. At the lower a
    # and upper c its minimum on each radial cell occurs at an endpoint.
    corrections = [low(a_ball*backup(t,gain,plateau)-northern_baseline(c_hi,t,switch))
                   for t in radial]
    north_envelope_l = np.maximum(envelope_l,
                                   np.minimum(corrections[:-1],corrections[1:])[:,None])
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
        # r=f-k*nu is the antipodally even residual plus a north baseline.
        south_complement = np.maximum(0, envelope_l-r_h)
        north_complement = np.maximum(0, north_envelope_l-r_h)
        scaled_south_r = r_l*cut_bins
        scaled_north_r = (r_l+above_switch_l)*cut_bins
        scaled_south = south_complement*cut_bins
        scaled_north = north_complement*cut_bins
        for j in range(cut_bins):
            # v=nu(A) lies in [j/cut_bins,(j+1)/cut_bins]. Both denominators
            # below are strictly positive even for the first and last bins.
            south_tent = np.minimum(scaled_south_r//(j+1), scaled_south//(cut_bins-j))
            north_tent = np.minimum(scaled_north_r//(j+1), scaled_north//(cut_bins-j))
            row_integrand = (south_tent+north_tent).sum(axis=1, dtype=np.int64)
            numerator = sum(int(a)*int(b) for a,b in zip(row_integrand,radial_weight))
            if worst is None or numerator < worst[0]:
                worst = numerator, i, j
    numerator, polar_band, cut_band = worst
    bound = fmpq(numerator, 2*azimuths*SCALE*SCALE)
    margin = bound-fmpq(a_upper,SCALE)
    status = "POS" if margin > 0 else "HALL_UNRESOLVED"
    return status, bound, margin, (polar_band, cut_band)


def main():
    global SCALE
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lower", type=rational, default=rational(".40"))
    parser.add_argument("--upper", type=rational, default=rational(".46"))
    parser.add_argument("--width", type=rational, default=rational(".002"))
    parser.add_argument("--gain", type=rational, default=rational("7.6"))
    parser.add_argument("--panels", type=int, default=2048)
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
    assert 4<=args.gain<=8 and 0<args.panels<10**8
    # Gain <= 8 implies the normalized plateau is <= 4. For a <= 2,
    # paired fixed-point products are bounded by 8*SCALE**2.
    assert 8*SCALE*args.cut_bins*args.azimuths < 2**63
    ctx.prec = 160
    gain = arb(args.gain)
    switch = 1-(1-4/gain).sqrt() if args.gain>4 else arb(1)
    lower = args.lower
    positive = []
    worst_margin = None
    print(f"scale={SCALE} angular_boxes={args.polar}x{args.latitudes}x{args.azimuths} "
          f"cut_bins={args.cut_bins} panels={args.panels} gain={args.gain}", flush=True)
    while True:
        upper = min(lower+args.width, args.upper)
        a_lower,a_upper,mass_lower,mass_upper = a_bracket(lower,upper,gain,switch,args.panels)
        status, bound, margin, bands = boxes(
            lower, upper, args.polar, args.latitudes, args.azimuths, args.cut_bins,
            a_lower, a_upper, gain, switch,
        )
        details = ""
        if bound is not None:
            polar_band, cut_band = bands
            v_lo = fmpq(cut_band, args.cut_bins)
            v_hi = fmpq(cut_band+1, args.cut_bins)
            details = (f" tent_lower={bound} margin={margin} "
                       f"worst_v=[{v_lo},{v_hi}] worst_polar_band={polar_band}")
            if worst_margin is None or margin < worst_margin[0]:
                worst_margin = margin, lower, upper
        print(f"c=[{lower},{upper}] a=[{fmpq(a_lower,SCALE)},{fmpq(a_upper,SCALE)}] "
              f"mass_at_bracket=[{mass_lower},{mass_upper}]{details} {status}", flush=True)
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
        print(f"Smallest margin lower endpoint {worst_margin[0]} "
              f"on [{worst_margin[1]},{worst_margin[2]}]")
    if args.require_all and positive != [(args.lower, args.upper)]:
        raise SystemExit("The requested interval lacks a complete certificate.")


if __name__ == "__main__":
    main()
