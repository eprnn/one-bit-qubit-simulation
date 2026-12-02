# Positive-part first proposal with a cosine backup

This verifier certifies the direction-sampling Hall inequalities for every
setting on $c\in[0.46,0.52]$, or $p=(1+c)/2\in[0.73,0.76]$. For every cut
with $0<\nu(B)<1$, the normalized Hall slack exceeds $0.00837$.
The result uses two independent proposals that Alice sees before selecting
one. [Primary replay](positivepart_full.txt) ·
[Continuous-selection proof](visible_range-README.md).

Google Gemini 4 Neon proposed the positive-part first law and its corrected
Hall bound. Anthropic Claude Opus 5.5 checked the weighted Hall margin at
$p=0.83$ and the raw-proposal positivity boundary near $p=0.778$.
This verifier derives the normalization bracket and recomputes the
positive-part bound with outward arithmetic.

## Normalization and sign of the correction

Use uniform sphere probability measure $\sigma$, $t=\lambda_z$,
$s=\sqrt{1-c^2}$, $Q(t)=\sqrt{s^2+c^2t^2}$, and the density conventions
of the earlier weighted calculation. The backup has density $\nu=4t_+$.
Write $G=2[Q(t)-c|t|]$, $\varepsilon=\int G\,d\sigma-1$ and
$r=f_x-c\nu$, where $0\le r\le G$ and $\int r\,d\sigma=1-c$. The first
proposal is
$$
\mu=(G-a\nu)_+,\qquad \delta=(a\nu-G)_+,
$$
with $a$ chosen so $\int\mu\,d\sigma=1$. The algebraic identity
$\mu=G-a\nu+\delta$ fixes the sign at each point. It also gives
$a=\varepsilon+\int\delta\,d\sigma$.

For $t\ge0$, let $F$ be the primitive of $Q-ct$ vanishing at zero,
$$
F(t)=\frac12\left[tQ(t)+\frac{s^2}{c}\operatorname{asinh}(ct/s)-ct^2\right].
$$
The positive part on the north extends up to $t_*=1$ if
$a\le(1-c)/2$. For larger $a$, the crossover is
$t_*=s/[2\sqrt{a(c+a)}]$. The total mass of the first law is
$F(1)+F(t_*)-at_*^2$. The southern term $F(1)$ is below one and the
mass at $a=0$ is above one in the certified range. The mass is continuous
and strictly decreasing in finite $a$ because each finite $a$ leaves a
positive interval adjacent to the equator. Arb bisection gives exact
rational brackets for the unique root at each parameter endpoint. Since
$G$ decreases with $c$, the root also decreases with $c$, so the endpoint
brackets enclose the root throughout each parameter box. An independent
monotone radial quadrature checks broad normalization brackets at four
points. [Mass controls](positivepart_mass_check.txt).

## Hall tent

For $v=\nu(B)$, direct substitution in
$H(B)=v+(1-v)\mu(B)-f_x(B)$ gives
$$
H(B)=(1-v)(G-r+\delta)(B)+v r(B^c)-a v(1-v).
$$
For $0<v<1$ and $w=1-v$, this implies
$$
\frac{H(B)}{v(1-v)}\ge
\int\min\!\left(\frac{r}{w},\frac{G-r+\delta}{1-w}\right)d\sigma-a.
$$
For $v=0$ one has $H(B)=(G-r+\delta)(B)\ge0$. For $v=1$ the
slack is $r(B^c)\ge0$.

The angular checker pairs each north cell with its antipodal south cell.
The densities $r$ and $G$ are even under reflection through the origin.
The correction vanishes in the south. On the north use
$G+\delta=\max(G,a\nu)$, so a lower bound is the larger of the lower
bounds for $G$ and $a\nu$. The verifier encloses both tents separately
before adding their integrated contributions. For $w\in[j/m,(j+1)/m]$
it uses the lower numerators and upper denominators $(j+1)/m$ and
$(m-j)/m$. These denominators cover the interiors of the endpoint bins.
The correction uses the lower bracket on $a$, while the final subtraction
uses the upper bracket. Both the tent integral and the final bound are
checked with outward rounding. [Angular conventions](visible_range-README.md).

## Reproduction

From this directory:

```sh
python -m pip install -r ../original/requirements.txt
python -B positivepart_range.py --require-all
python -B positivepart_mass_check.py
python -B positivepart_range.py --lower .46 --upper .468 --width .001 --polar 193 --latitudes 191 --azimuths 383 --cut-bins 49 --scale 100000000 --require-all
```

The primary run uses 30 parameter boxes, 192-by-192-by-384 angular boxes
and 48 cut bins. The alternate scale and odd grid give a uniform margin
above 0.0107 on $c\in[0.46,0.468]$. At $p=0.72$ the same primary angular
grid leaves the test unresolved and exits with status 1. This leaves the cosine-backup test unresolved at that point. The
[ramp construction](ramp_README.md) covers the state at $p=0.72$. [Rounding stress replay](positivepart_stress.txt) ·
[Unresolved point control](positivepart_p72.txt).

```sh
python -B positivepart_range.py --lower .44 --upper .44 --require-all
```
