"""Bounded outward replay of c in [2/5,21/50] with a fixed ramp backup."""
from collections import deque
from fractions import Fraction

from flint import arb, ctx, fmpq

import ramp_range as ramp


def intervals(lower, upper, width):
    start = Fraction(lower)
    stop, step = Fraction(upper), Fraction(width)
    while start < stop:
        end = min(start+step, stop)
        yield start, end
        start = end


def refine(intervals_to_check, evaluate, budget, max_depth):
    """Keep successful boxes and bisect only failed ones, with a hard work cap."""
    pending = deque((lo,hi,0) for lo,hi in intervals_to_check)
    positive = []
    unresolved = []
    evaluations = 0
    while pending and evaluations < budget:
        lo,hi,depth = pending.popleft()
        evaluations += 1
        margin = evaluate(lo,hi,depth)
        if margin > 0:
            positive.append((lo,hi,margin))
        elif depth < max_depth:
            midpoint = (lo+hi)/2
            pending.appendleft((midpoint,hi,depth+1))
            pending.appendleft((lo,midpoint,depth+1))
        else:
            unresolved.append((lo,hi))
    unresolved.extend((lo,hi) for lo,hi,_ in pending)
    return positive, unresolved, evaluations


def fmpq_exact(value):
    return fmpq(value.numerator, value.denominator)


def main():
    ctx.prec = 160
    ramp.SCALE = 10**8
    gain = arb(fmpq(38,5))
    switch = 1-(1-4/gain).sqrt()
    polar, latitudes, azimuths, cut_bins = 224,224,448,64
    panels = 2048
    budget, max_depth = 25,2
    schedule = [*intervals(".4",".405",".001"),
                *intervals(".405",".411",".0015"),
                *intervals(".411",".42",".00225")]
    print(f"gain=38/5 scale={ramp.SCALE} angular_boxes={polar}x{latitudes}x{azimuths} "
          f"cut_bins={cut_bins} panels={panels} budget={budget} max_depth={max_depth}", flush=True)

    def evaluate(lo,hi,depth):
        c_lo,c_hi = fmpq_exact(lo),fmpq_exact(hi)
        a_lo,a_hi,m_lo,m_hi = ramp.a_bracket(c_lo,c_hi,gain,switch,panels)
        status,tent,margin,(theta,cut) = ramp.boxes(
            c_lo,c_hi,polar,latitudes,azimuths,cut_bins,a_lo,a_hi,gain,switch,
        )
        print(f"c=[{lo},{hi}] depth={depth} a=[{fmpq(a_lo,ramp.SCALE)},{fmpq(a_hi,ramp.SCALE)}] "
              f"mass_at_bracket=[{m_lo},{m_hi}] tent_lower={tent} margin={margin} "
              f"worst_v=[{fmpq(cut,cut_bins)},{fmpq(cut+1,cut_bins)}] "
              f"worst_polar_band={theta} {status}",flush=True)
        return Fraction(int(margin.numerator),int(margin.denominator))

    positive,unresolved,evaluations = refine(schedule,evaluate,budget,max_depth)
    print(f"evaluations={evaluations} certified_boxes={len(positive)}")
    if unresolved:
        skipped = ", ".join(f"[{lo},{hi}]" for lo,hi in unresolved)
        print(f"Unresolved c intervals: {skipped}")
        raise SystemExit(1)
    last = Fraction(2,5)
    for lo,hi,margin in positive:
        assert last==lo<hi and margin>0
        last = hi
    assert last==Fraction(21,50)
    print(f"Covered c interval: [2/5,21/50]; minimum_margin={min(m for _,_,m in positive)}")


if __name__ == "__main__":
    main()
