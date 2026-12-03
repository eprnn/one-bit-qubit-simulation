"""Independent endpoint quadrature checks on the positive-part normalization."""
from flint import arb, ctx, fmpq

from positivepart_range import a_bracket


def mass_enclosure(c, a, cells=2048):
    """Use monotone radial quadrature on the two hemispheres."""
    c_ball, a_ball = arb(c), arb(a)
    s2 = 1-c_ball*c_ball
    scale = 10**12
    lower_sum = 0
    upper_sum = 0
    for j in range(cells+1):
        t = arb(j)/cells
        z = c_ball*t
        g = 2*((s2+z*z).sqrt()-z)
        q = g+g-4*a_ball*t
        # South plus north density is G + max(0,G-4*a*t).
        lower_value = max(g.lower(), q.lower())
        upper_value = max(g.upper(), q.upper())
        if j:
            lower_sum += int((lower_value*scale).lower().floor().unique_fmpz())
        if j<cells:
            upper_sum += int((upper_value*scale).upper().ceil().unique_fmpz())
    return fmpq(lower_sum,2*cells*scale), fmpq(upper_sum,2*cells*scale)


def main():
    ctx.prec = 160
    for c in (fmpq(11,25), fmpq(23,50), fmpq(1,2), fmpq(13,25)):
        lower, upper = a_bracket(c)
        left = lower-fmpq(1,500)
        right = upper+fmpq(1,500)
        left_mass_lower, _ = mass_enclosure(c,left)
        _, right_mass_upper = mass_enclosure(c,right)
        assert 1<left_mass_lower and right_mass_upper<1
        assert 0<lower<upper<1 and upper-lower<=fmpq(1,2**44)
        print(f"c={c} a=[{lower},{upper}] "
              f"quadrature_left_mass_lower={left_mass_lower} "
              f"quadrature_right_mass_upper={right_mass_upper} PASS")


if __name__ == "__main__":
    main()
