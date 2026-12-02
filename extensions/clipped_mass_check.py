"""Check cap quadrature against a separate analytic antiderivative."""
from flint import arb, ctx

from clipped_range import cap_mass, epsilon, rational


def primitive(c, s, t):
    z = c*t
    return (t*(s*s+z*z).sqrt()+(s*s/c)*(z/s).asinh()-c*t*t)/2


def exact_cap_mass(c, alpha, eps):
    c, alpha = arb(c), arb(alpha)
    s = (1-c*c).sqrt()
    crossover = s/(2*(alpha*eps*(c+alpha*eps)).sqrt())
    if crossover > 1:
        return alpha
    if not crossover < 1:
        raise ValueError("Crossover enclosure straddles the endpoint")
    excess = primitive(c,s,arb(1))-primitive(c,s,crossover)
    return alpha*crossover*crossover+excess/eps


def main():
    ctx.prec = 160
    alpha = rational("1.05")
    for value in (".52", ".54", ".55", ".56"):
        c = rational(value)
        eps = epsilon(c)
        analytic = exact_cap_mass(c,alpha,eps)
        lower, upper = cap_mass(c,c,eps,eps,alpha,256)
        assert arb(lower) < analytic < arb(upper)
        print(f"c={c} p={(1+c)/2} analytic_mass={analytic.str(21)} "
              f"quadrature=[{lower},{upper}] PASS")


if __name__ == "__main__":
    main()
