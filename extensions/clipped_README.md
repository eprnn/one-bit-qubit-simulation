# Clipped north subtraction for independent visible proposals

A capped radial profile certifies the direction-sampling Hall inequalities
for every setting on $c\in[0.52,0.56]$, or $p=(1+c)/2\in[0.76,0.78]$.
The normalized slack $H(A)/[\nu(A)(1-\nu(A))]$ exceeds $0.0692$ for all
cuts with $0<\nu(A)<1$. This range meets the earlier weighted construction
at $p=0.78$. The continuous-selection argument applies to the two new
proposal laws. [Earlier weighted reduction](weighted_range-README.md) ·
[Continuous-selection proof](visible_range-README.md) · [Primary run](clipped_main.txt).

## Probability laws and Hall bound

Densities are relative to uniform sphere probability measure $\sigma$.
Write $t=\lambda_z$, $\nu=4t_+$, $G=2[\sqrt{1-c^2+c^2t^2}-c|t|]$,
$\varepsilon=\int G\,d\sigma-1$ and $r=f_x-c\nu$. The backup keeps density
$\nu$. With the fixed rational $\alpha=21/20$, give the first proposal density
$$
b=\min(\alpha\nu,G/\varepsilon),\qquad
M=\int b\,d\sigma,\qquad
\kappa=b/M,\qquad
\mu=G-\varepsilon\kappa.
$$
Here $M$ is the actual mass of $b$. It is a one-dimensional integral with
north measure $dt/2$. When $M\ge1$, the normalized density $\kappa$
satisfies $\kappa\ll\nu$, $\kappa\le (\alpha/M)\nu$ and
$\varepsilon\kappa\le G/M$. Therefore $\mu$ has unit mass and is pointwise
nonnegative. The primary replay shows $M>1.01337$, so $\mu>0.0116$
on the whole sphere using $G\ge2(1-c)\ge0.88$.

For $v=\nu(A)$, the Hall slack for the independent pair is
$$
H(A)=(1-v)(G-r)(A)+v r(A^c)-\varepsilon(1-v)\kappa(A).
$$
For $0<v<1$, put $w=1-v$. Dividing yields
$$
\frac{H(A)}{v(1-v)}\ge
\int\min\!\left(\frac{r}{w},\frac{G-r}{1-w}\right)d\sigma
-\frac{\alpha\varepsilon}{M}.
$$
For $v=0$, absolute continuity gives $\kappa(A)=0$, so $H(A)=(G-r)(A)\ge0$.
For $v=1$, the subtraction term vanishes and $H(A)=r(A^c)\ge0$.

## Exact bounds and checks

For each rational $c$ box the checker bounds $M$ by partitioning $t\in[0,1]$
into equal rational intervals. Since $G$ decreases with both $c$ and $t$
and $\varepsilon$ decreases with $c$, a lower bound for $b$ on a cell is
$$
\min\!\left(4\alpha t_{\rm lo},
\frac{G(c_{\rm hi},t_{\rm hi})}{\varepsilon(c_{\rm lo})}\right).
$$
The upper bound uses the opposite endpoints. Floors and ceilings at a fixed
integer scale and the exact cell areas give rational bounds $M_\ell,M_h$.
The checker verifies $M_\ell\ge1$ and uses the rational ratio upper bound
$\alpha/M_\ell$, which is below $1.0362$ on the primary interval. Separate
outward angular and cut-mass boxes, as in the earlier weighted reduction,
lower-bound the tent. Arb encloses the subtraction penalty using the ratio
upper bound and $\varepsilon(c_{\rm lo})$.

A separate Arb evaluation uses the profile crossover
$t_*=\sqrt{1-c^2}/[2\sqrt{\alpha\varepsilon(c+\alpha\varepsilon)}]$
and an analytic primitive of $G/2$. It checks the mass quadrature at
$p=0.76,0.77,0.775,0.78$. The primary run uses 20 gap-free boxes in $c$.
A second run uses odd angular partitions, cut and mass partition counts,
and scale $10^8$. It passes $p\in[0.76,0.775]$ with slack above $0.0688$.
[Analytic mass check](clipped_mass_check.txt) · [Rounding stress](clipped_stress.txt).

## Reproduction

From this directory:

```sh
python -m pip install -r ../original/requirements.txt
python -B clipped_range.py --require-all
python -B clipped_mass_check.py
python -B clipped_range.py --lower .52 --upper .55 --width .003 --polar 97 --latitudes 95 --azimuths 191 --cut-bins 37 --mass-cells 383 --scale 100000000 --require-all
```

The following controls both exit with status 1. The first proves $M<1$
for $\alpha=1$ at $p=0.76$. The second has $M>1$ and deliberately too few
angular and cut boxes to certify Hall.
[Cap control](clipped_cap_control.txt) · [Hall resolution control](clipped_hall_control.txt).

```sh
python -B clipped_range.py --lower .52 --upper .52 --alpha 1 --require-all
python -B clipped_range.py --lower .52 --upper .52 --polar 1 --latitudes 1 --azimuths 1 --cut-bins 1 --require-all
```

The feasibility threshold for this family remains open below $p=0.76$.
