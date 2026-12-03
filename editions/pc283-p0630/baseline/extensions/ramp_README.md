# Ramp-and-plateau north backup

A capped linear backup of gain $g=38/5$ gives a direction-sampling
certificate at $p=0.70$, with normalized Hall slack above $0.00315$.
Twenty-one exact parameter boxes cover the connected interval
$p\in[0.71,0.73]$ with normalized slack above $0.00161$.
The earlier positive-part cosine certificate starts at $p=0.73$.
A separate schedule certifies the intervening interval
$p\in[0.70,0.71]$. [Gap certificate](ramp_gap_README.md) ·
[Isolated point replay](ramp_p70_refined.txt) ·
[Lower band](ramp_join.txt) · [Middle band](ramp_bridge.txt) ·
[Upper band](ramp_upper.txt) · [Earlier cosine calculation](positivepart_README.md).

Google Gemini 4 Neon proposed the ramp-and-plateau backup and supplied
numerical candidate gains. Anthropic Claude Fable 5.2 selected and checked
six adjoining bands extending the calculation to $p=0.66$.
[Adjoining gains](ramp_gain_README.md)

This verification recomputes the probability
laws and the Hall bounds with outward arithmetic.

## Probability laws

Let $c=2p-1$, $t=\lambda_z$, $Q(t)=\sqrt{1-c^2+c^2t^2}$,
$D=x\cdot\operatorname{diag}(\sqrt{1-c^2},-\sqrt{1-c^2},1)\lambda$ and
$G=2[Q(t)-c|t|]$. These are densities relative to uniform sphere
probability measure $\sigma$. The target and its setting envelope are
$$
f_x=r_0+4ct_+,\qquad r_0=2[|D|-c|t|]_+,\qquad F=G+4ct_+.
$$
For rational $g\ge4$ put $T=1-\sqrt{1-4/g}$ and $\nu=g\min(t_+,T)$.
Its mass is $g(T-T^2/2)/2=1$. The plateau is $M=gT$.
Subtract the common baseline $k\nu$, with $k=4c/g$, from the target
and the envelope. Their residual densities are
$$
r=r_0+b,\qquad E=G+b,\qquad b=4c(t-T)_+.
$$
The first proposal is $\mu=(E-a\nu)_+$, with $a$ chosen so that
$\int\mu\,d\sigma=1$. This equals $(F-(a+k)\nu)_+$.
The mass decreases continuously and strictly with $a$, since every
finite $a$ leaves a positive interval near the equator where $\nu>0$.
The checker proves mass above one and below one at opposite ends of
its root bracket. It uses exact Riemann sums over equal rational radial
cells, with outward lower and upper values for the monotonically
varying $G$, $b$ and $\nu$. The enclosures hold over each full rational
$c$ box. In each output row, `mass_at_bracket` records a lower mass
bound at the lower solution bracket and an upper mass bound at the
upper solution bracket.

## Hall bound

Write $\delta=(a\nu-E)_+$ and $h=E-r+\delta$. Then
$\mu=E-a\nu+\delta$ and $\int h\,d\sigma=a+k$.
For $v=\nu(A)$ the lower output slack is
$$
f_x(A)-v\mu(A)=(1-v)r(A)+v h(A^c)-a v(1-v).
$$
At $v=0$ this is $r(A)\ge0$, and at $v=1$ it is $h(A^c)\ge0$.
For interior cuts the normalized slack is bounded below by
$$
\int\min\!\left(\frac{r}{v},\frac{h}{1-v}\right)d\sigma-a.
$$
This lower output inequality for all sets is equivalent by complements
to the upper Hall inequality. The compactness and measurability proof
therefore applies to these independent proposals.
[Continuous-selection proof](visible_range-README.md).

The angular checker pairs antipodal cells. Since $r_0$ and $G$ are
antipodally even, in the south it uses $r_0$ and $G-r_0$. In the north
it uses $r_0+b$ and $\max(G,a\nu-b)-r_0$. The function $a\nu-b$ is
concave in $t\ge0$, so its lower bound on each radial cell can be
computed from the two endpoints, using the lower $a$ and upper $c$.
Within a cut bin the checker uses upper denominators and lower
numerators, including for the open part of each endpoint bin. The
weighted cell sums and the final difference from $a$ are exact
rationals. [Angular conventions](visible_range-README.md).

## Reproduction

From this directory:

```sh
python -m pip install -r ../original/requirements.txt
python -B ramp_range.py --lower .4 --upper .4 --polar 224 --latitudes 224 --azimuths 448 --cut-bins 64 --scale 100000000 --require-all
python -B ramp_range.py --lower .42 --upper .43 --width .001 --require-all
python -B ramp_range.py --lower .43 --upper .445 --width .002 --require-all
python -B ramp_range.py --lower .445 --upper .46 --width .005 --require-all
python -B ramp_range.py --lower .46 --upper .46 --gain 4 --require-all
python -B ramp_log_check.py
```

The gain-four limit has $T=1$, $b=0$ and recovers the cosine backup.
Its independent radial normalization and angular calculation pass at
$p=0.73$. The coarser angular run at $p=0.70$ is unresolved, as is the
same grid at the supplied candidate $p=0.65$, $g=7.8$. Their outward
lower slack bounds are approximately $-0.0013683$ and $-0.0293439$,
respectively. These are limits of the sufficient test at the chosen
resolution. The verifier exits with status 1 for an unresolved requested
box when `--require-all` is supplied.
[Cosine control](ramp_cosine_control.txt) · [Coarse point control](ramp_p70.txt) ·
[Candidate diagnostic](ramp_p65_diagnostic.txt) ·
[Exact coverage and margin audit](ramp_log_check.txt).
