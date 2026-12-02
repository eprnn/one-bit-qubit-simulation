# Weighted Hall bound for two visible proposals

The default replay certifies the Hall inequalities for every measurement
setting and measurable output set on $c\in[0.560,0.652]$, or
$p=(1+c)/2\in[0.780,0.826]$. For $v=\nu(A)\in(0,1)$ the normalized
slack exceeds $0.1133$ throughout. This uses the same first and backup
laws and the same continuous-selection argument as the unweighted proof.
[Unweighted proof and conventions](visible_range-README.md) ·
[Default replay](../original/weighted_range-full.txt).

## Weighted cut bound

Write $r=f_x-c\nu$, $G=2[\sqrt{1-c^2+c^2t^2}-c|t|]$, $\mu=G-\varepsilon\nu$
and $w=1-v$. The exact Hall identity gives
$$
\frac{H(A)}{v(1-v)}=\frac{(G-r)(A)}{v}+\frac{r(A^c)}{1-v}-\varepsilon
\ge \int \min\left(\frac{r}{w},\frac{G-r}{1-w}\right)\,d\sigma-\varepsilon.
$$
At $v=0$ and $v=1$ the original Hall identity gives $H(A)\ge0$
from $0\le r\le G$. The integrand is antipodally even.

For $w\in[j/m,(j+1)/m]$ in the open unit interval, the two nonnegative
terms in the minimum are bounded below by
$$
\frac{m r_\ell}{j+1},\qquad
\frac{m\max(0,G_\ell-r_h)}{m-j}.
$$
Both expressions also give bounds on the open portions of the first and
last intervals. Here $r_\ell,r_h$ and $G_\ell$ are outward angular box bounds.
The script floors both scaled quotients by integer division, takes their
minimum and integrates with lower area weights. It doubles the northern
integral, minimizes the resulting rational over setting and cut bins,
and subtracts an Arb upper enclosure of $\varepsilon$.

The first-proposal density on the north is minimized at $t=1$ since
$G$ decreases with $t$ and $\varepsilon>0$. The pole density is
$2(1-c)-4\varepsilon(c)$ and increases with $c$. Indeed
$\varepsilon'(c)=-1+1/c-(1+c^{-2})\operatorname{atanh}(c)<-1-c$
using $\operatorname{atanh}(c)>c$. The left endpoint of each parameter
box therefore controls positivity of the first law. At $c=0.55$ the pole
value is below $-0.03687$, so that proposal has negative density on a
neighborhood. On the default certified interval the first density on
the northern hemisphere exceeds $0.0173$.
[Negative-density control](weighted_range-negative-control.txt).

## Reproduction

From this directory:

```sh
python -m pip install -r ../original/requirements.txt
python -B ../original/weighted_range.py --require-all
python -B ../original/weighted_range.py --lower .55 --upper .55 --require-all
python -B ../original/weighted_range.py --lower .56 --upper .56 --polar 1 --latitudes 1 --azimuths 1 --cut-bins 1 --require-all
```

The default run uses 23 exact parameter boxes, 96-by-96-by-192 angular
boxes and 32 cut intervals. The two controls each exit with status 1.
The final control intentionally uses too few boxes to prove Hall even
though the first density is positive. [Unresolved Hall control](weighted_range-unresolved-control.txt).

One additional probe at rational $c=0.557$ certifies the connected
range up through $0.652$ with normalized slack above $0.1086$ and
northern first density above $0.0009657$. A second run with integer scale
$10^8$, odd angular dimensions, and 37 cut bins checks its lower end up to
$c=0.5755$. Neither replay locates the smallest feasible parameter.
[Extended exact replay](weighted_range-extended.txt) ·
[Rounding stress replay](weighted_range-stress.txt).

```sh
python -B ../original/weighted_range.py --lower .557 --upper .652 --width .005 --require-all
python -B ../original/weighted_range.py --lower .557 --upper .5755 --width .003 --polar 97 --latitudes 95 --azimuths 191 --cut-bins 37 --scale 100000000 --require-all
```
