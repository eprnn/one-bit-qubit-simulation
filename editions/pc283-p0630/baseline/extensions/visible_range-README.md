# Continuum Hall bound for two visible independent proposals

This derivation gives the continuum Hall criterion, the measurable
selection argument, and the interval arithmetic conventions used in
the certificate. Alice sees both independent proposals. The target
direction density and cosine-law backup are
from Renner and Quintino's Protocol 0. [Renner and Quintino, Eq. (10)
and Protocol 0](https://arxiv.org/html/2207.12457).

## Analytic reduction

Use the uniform probability measure $\sigma$ on the sphere and
$t=\lambda_z$. Put $s=\sqrt{1-c^2}$,
$D=x\cdot\operatorname{diag}(s,-s,1)\lambda$ for the unit measurement
direction $x$, and $Q(t)=\sqrt{s^2+c^2t^2}$. The target, backup,
envelope and first-proposal densities relative to $\sigma$ are
$$
f_x=2[ct+\max(c|t|,|D|)],\quad
\nu=4t_+,\quad
G=2[Q(t)-c|t|],\quad
\mu=G-\varepsilon\nu,
$$
where $\varepsilon=N(c)-1=-c+(1-c^2)\operatorname{atanh}(c)/c$.
We use the same symbols for the corresponding measures when
evaluating sets. The integral of $G$ is $N(c)$, while $\nu$
has unit mass. Thus $\mu$ has unit mass. On the north,
$G-\varepsilon\nu\ge 2(1-c)-4\varepsilon$ when
$\varepsilon>0$. The interval checker verifies that lower bound
is positive.

Write $r=f_x-c\nu$. Since $|D|\le Q(t)$, one has $0\le r\le G$.
Its integral is $R=1-c$. For the normalization of $f_x$, note that
$2\max(|ct|,|D|)=|ct+D|+|ct-D|$. The uniform-sphere mean of
$|w\cdot\lambda|$ is $\|w\|/2$, and the two vector norms in this
identity are $\|cz\pm\operatorname{diag}(s,-s,1)x\|=1\pm c x_z$.
Under the antipodal map the northern
and southern values of $r$ match exactly. For example, with
$t>0$, both $r(\lambda)$ and $r(-\lambda)$ equal
$2[\max(ct,|D|)-ct]$. Thus with
$g=\min(r,G-r)$ and $I_N=\int_N g\,d\sigma$,
the full-sphere integral of $g$ is $2I_N$.

For any measurable output set $A$, put $v=\nu(A)$. The Hall
slack for two independent proposals is
$$
\begin{aligned}
H(A)&=\nu(A)+(1-v)\mu(A)-f_x(A)\\
    &=(1-v)(G-r)(A)+v r(A^c)-\varepsilon v(1-v)\\
    &\ge v(1-v)(2I_N-\varepsilon).
\end{aligned}
$$
The lower bound also covers $v=0,1$. For $0<v<1$, it certifies a
normalized slack $H(A)/(v(1-v))$ simultaneously over every set.
No partition of $A$ is used.

## Why Hall suffices for continuous directions

On any finite Borel partition of the sphere, the probability of a
proposal pair is $\mu_i\nu_j$. The only eligible output cells of
the pair are $i,j$. The finite max-flow min-cut condition for
routing pair probability to output demands is the Hall inequality
above for every union of cells. Choose an actual proposed direction
from the selected cell. As the partition mesh shrinks to zero, the
output law converges weakly to the desired law because the cell
masses are exact. The triple laws of the two proposals and the
selected direction live on a compact space. A weakly convergent
subsequence keeps the fixed product proposal marginal, the desired
output marginal, and the closed support relation in which the output
equals one of the inputs.

A jointly measurable rule across settings follows from this compact
coupling argument. The admissible triple laws have nonempty compact
fibres over the measurement sphere and a closed graph. The output
marginal depends continuously on $x$, and the other constraints
are fixed. A Borel selector of triple laws can be obtained by
successively intersecting each fibre with the first intersecting
closed ball from a countable dense list, with radii tending to zero.
For each finite prefix the nonempty intersection condition is a
compact projection. The selected nested intersections give a unique,
Borel-dependent triple law. Its first-selection submeasure, defined
by the output equalling the first input, is dominated by the fixed
product law of the pair. Taking conditional densities on nested
finite partitions of the pair space and a pointwise limsup gives
a jointly Borel Radon–Nikodym derivative, by martingale convergence
with respect to the fixed product law. This derivative is the
first-selection probability.

## Outward boxes

For north polar angle $\eta\in[0,\pi/2]$, measurement angle
$\theta\in[0,\pi/2]$, and folded azimuth
$\phi\in[0,\pi]$, the dot product is
$$
D=\cos\theta\cos\eta+s\sin\theta\sin\eta\cos\phi .
$$
The reduced angular range follows from the sign freedom in $x$
and azimuthal rotation about the north axis. Azimuth half-folding
uses the symmetry of cosine. A radial cell $[\eta_j,\eta_{j+1}]$
and one of $m$ equal azimuth cells has probability area
$(\cos\eta_j-\cos\eta_{j+1})/(2m)$. The angular grids partition
these entire ranges and enclose the values inside each box.

Each $c$ interval has exact rational endpoints. Trigonometric
endpoint values, $s$ at its two extremes and $\varepsilon$ at
the left endpoint are enclosed with Arb. The use of the left
endpoint follows from
$$
\varepsilon'(c)=-1+\frac1c-(1+c^{-2})\operatorname{atanh}(c)<0.
$$
Use that $G$ decreases with $c$ and with $t\ge0$, so its
lower endpoint is $G(c_{\rm upper},\cos\eta_j)$.
Sine and cosine are monotone on the selected latitude and
azimuth ranges, so scaled integer endpoints enclose each whole
cell. Multiplication rounds by exact floor or ceiling integer
division. Individual fixed-point products have magnitude at most
$10^{18}$ for the chosen scale and fit signed 64-bit integers.
The final weighted sums use arbitrary-precision Python integers.
If $r_\ell,r_h,G_\ell$ are the local bounds, then
$g\ge\max(0,\min(r_\ell,G_\ell-r_h))$.
Summing these bounds against outward area weights gives the
printed exact rational lower bounds for $I_N$.

See the [weighted bound](weighted_range-README.md) for the corresponding
cut-mass enclosure and [§5 of the original proof](../original/PROOF.md)
for the essential weighted arithmetic run.
