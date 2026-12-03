"""Independent analytic mass and bounded subdivision branch checks."""
from fractions import Fraction

from flint import arb, ctx, fmpq

import ramp_range as ramp
from ramp_gap import refine


def primitive(c, s, t, sign):
    z = c*t
    return (t*(s*s+z*z).sqrt()+(s*s/c)*(z/s).asinh()+sign*c*t*t)/2


def analytic_mass(c_exact, a_exact, gain, switch):
    """Integrate the positive radial intervals on the ramp and plateau."""
    c,a = arb(c_exact),arb(a_exact)
    s = (1-c*c).sqrt()
    if a_exact == 0:
        ramp_root = None
        ramp_stop = switch
    else:
        slope = a*gain/4
        ramp_root = s/(2*(slope*(c+slope)).sqrt())
        ramp_stop = switch.min(ramp_root)
    intercept = (4*c+a*gain)*switch/2
    plateau_root = (intercept*intercept-s*s)/(2*c*intercept)
    plateau_start = switch.max(plateau_root).min(arb(1))
    mass_south = primitive(c,s,arb(1),-1)
    mass_ramp = primitive(c,s,ramp_stop,-1)-a*gain*ramp_stop*ramp_stop/4
    mass_plateau = (primitive(c,s,arb(1),1)-primitive(c,s,plateau_start,1)
                    -intercept*(1-plateau_start))
    return mass_south+mass_ramp+mass_plateau,ramp_root,plateau_root


def check_mass_branches():
    ctx.prec = 160
    ramp.SCALE = 10**8
    gain = arb(fmpq(38,5))
    switch = 1-(1-4/gain).sqrt()
    assert (gain*(switch-switch*switch/2)/2).contains(1)
    for c,branch in ((fmpq(2,5),"two pieces with a gap"),
                     (fmpq(21,50),"both pieces meet at switch")):
        without_subtraction,_,_ = analytic_mass(c,fmpq(0),gain,switch)
        high_subtraction,_,empty_plateau = analytic_mass(c,fmpq(2),gain,switch)
        assert without_subtraction>1>high_subtraction and empty_plateau>1
        lo,hi,_,_ = ramp.a_bracket(c,c,gain,switch,2048)
        left_mass,l_stop,l_start = analytic_mass(c,fmpq(lo,ramp.SCALE),gain,switch)
        right_mass,r_stop,r_start = analytic_mass(c,fmpq(hi,ramp.SCALE),gain,switch)
        assert left_mass>1>right_mass
        if c==fmpq(2,5):
            assert l_stop<switch<l_start<1 and r_stop<switch<r_start<1
        else:
            assert l_stop>switch>l_start and r_stop>switch>r_start
        print(f"c={c} {branch}; analytic masses at root bracket "
              f"low={left_mass.str(16)}, high={right_mass.str(16)} PASS")
    print("full-profile and empty-plateau trial branches PASS")


def check_subdivision_branches():
    zero,half,one = Fraction(0),Fraction(1,2),Fraction(1)
    whole = [(zero,one)]

    def evaluate(lo,hi,depth):
        return Fraction(3,4)-(hi-lo)

    positive,unresolved,count = refine(whole,lambda lo,hi,depth: one,1,1)
    assert positive==[(zero,one,one)] and not unresolved and count==1
    positive,unresolved,count = refine(whole,evaluate,3,1)
    assert [(lo,hi) for lo,hi,_ in positive]==[(zero,half),(half,one)]
    assert not unresolved and count==3
    positive,unresolved,count = refine(whole,evaluate,2,1)
    assert [(lo,hi) for lo,hi,_ in positive]==[(zero,half)]
    assert unresolved==[(half,one)] and count==2
    positive,unresolved,count = refine(whole,evaluate,3,0)
    assert not positive and unresolved==whole and count==1
    print("immediate success, bisection, budget cap, and depth cap PASS")


if __name__ == "__main__":
    check_mass_branches()
    check_subdivision_branches()
