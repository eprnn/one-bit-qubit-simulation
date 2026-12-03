# Exact one-bit simulation of local projective measurements on known pure two-qubit states

Erno Pirinen

## Abstract

We construct an exact classical simulation of every pair of local projective measurements on a known pure two-qubit state for $p\in[63/100,1]$, where $p$ is the larger squared Schmidt coefficient. The shared seed is independent of the settings and Alice sends at most one bit to Bob. The bit selects one of two shared directions. We derive a continuum Hall criterion for selecting the steering distribution. A fixed correlated pair covers the lower band from $0.630$ to $0.640$. Independent proposals and an analytic tail cover the remaining states. The proof is computer-assisted. It combines interval arithmetic on 6,763 state or state–angle boxes, finite Lean checks, and a written measurable-selection argument.

**Theorem.** For every known pure two-qubit state with larger **squared** Schmidt coefficient $p\in[63/100,1]$, there exists a classical protocol with a shared seed whose law may depend on the state and is fixed before the settings are chosen. For that state, one jointly measurable protocol reproduces the four joint Born probabilities for every pair of local binary projective measurements, with at most one classical bit from Alice to Bob. The parties use the known local Schmidt bases. On the pair-selection branch Alice uses two independent private uniform coins, also independent of the shared seed, for the index and her outcome. Deterministic projective measurements follow by the marginal argument and the product endpoint can be sampled locally. The interval is a sufficient range. The computer-assisted proof uses reproducible interval checks with shared verifiers and a partial Lean formalization.

## Introduction

Does one classical bit plus shared randomness suffice to reproduce the joint probabilities of every local projective measurement on every pure two-qubit state? Toner and Bacon established the maximally entangled case [[1]](https://doi.org/10.1103/PhysRevLett.91.187904). Gisin asked in 2007 for a finite Bell-like inequality that holds for every one-bit model and is violated by some partially entangled two-qubit state [[2]](https://arxiv.org/pdf/quant-ph/0702021v2#page=4). Renner and Quintino posed the all-settings simulation question after proving that a trit suffices for all such states [[3]](https://doi.org/10.22331/q-2023-10-24-1149). Their one-bit protocol applies when the envelope mass $N(p)$ in Eq. (21) is at most one, with a sufficient range reported as approximately $0.835\le p\le1$ in the published abstract. Sidajaya et al. obtained numerical evidence for the general one-bit conjecture [[4]](https://doi.org/10.22331/q-2023-10-24-1150). We prove that the one-bit interval extends down to $p=0.630$, improving the $p=0.660$ endpoint of our earlier public certificate [[5]](https://github.com/eprnn/one-bit-qubit-simulation/tree/560b59755ac4141589e98e7ae7c3bffb888ce98a). The range $1/2<p<0.630$ remains unresolved here.

Alice's setting determines a steering distribution on Bloch directions. A single bit selects one of two shared directions. A continuum Hall criterion certifies the selection even when $N(p)>1$ and allows one jointly measurable rule across settings. Renner and Quintino suggested that dropping independence of the two shared directions might extend their approach. We realize it on the lower band with a correlated law shared by all those states. Interval arithmetic checks the numerical bounds, and a partial Lean formalization checks the finite reductions and joins. The signed proof edition includes the [fixed-bridge argument](https://github.com/eprnn/one-bit-qubit-simulation/blob/pc283-p0630-v1/editions/pc283-p0630/proof/FIXED-BRIDGE.md) and [verification guide and archived inputs](https://github.com/eprnn/one-bit-qubit-simulation/releases/tag/pc283-p0630-v1).

## 1. Communication model

Both parties know the state and its local Schmidt bases. It suffices to work with
$$
 |\psi_p\rangle=\sqrt p\,|00\rangle+\sqrt{1-p}\,|11\rangle,\qquad
 \tfrac12\le p\le1 .
$$
For each fixed state we seek one protocol for all pairs of settings $x,y$. The shared seed has a law fixed before the settings are chosen. Alice may use independent local randomization to produce her outcome $\alpha$ and a message $M\in\{0,1\}$ from $x$ and the seed. Bob uses $y$, the seed and $M$ to produce $\beta$. The target law for binary projectors $P_{\alpha\mid x}$ and $Q_{\beta\mid y}$ is
$$
 \Pr(\alpha,\beta\mid x,y,\psi_p)
   =\langle\psi_p|P_{\alpha\mid x}\otimes Q_{\beta\mid y}|\psi_p\rangle .
$$

Rank-one projectors are represented by Bloch directions. A party with a deterministic projective measurement may use a fixed direction and overwrite the simulated outcome with the deterministic value. The other party's marginal is independent of that choice. At $p=1$ the state is a product and the outcomes can be sampled locally. The construction below uses continuous shared draws and establishes measurable existence. The theorem concerns exact joint probabilities for known pure states. Mixed states, general POVMs and efficient finite-precision implementations lie outside its scope.

## 2. A direction law and the outcome rule

Put $c=2p-1$, $s=\sqrt{1-c^2}$ and $T=\operatorname{diag}(s,-s,1)$. Write $z=(0,0,1)$, $t=\lambda_z$ for $\lambda\in S^2$, and $\sigma$ for uniform sphere probability measure. For a real $u$, let $u_+=\max(u,0)$. Alice's Born probability for $\alpha=\pm1$ is $\pi_\alpha=(1+\alpha c x_z)/2$. The corresponding conditional state of Bob has unit Bloch vector $v_\alpha$ satisfying
$$
 \pi_\alpha v_\alpha=\tfrac12(cz+\alpha Tx).
$$
This follows by taking the partial trace against $(I+\alpha x\cdot\boldsymbol{\sigma})/2$ in the Pauli expansion of $|\psi_p\rangle\langle\psi_p|$.

Following Renner and Quintino's directional representation, set
$$
 g_{x,\alpha}(\lambda)=4\pi_\alpha(v_\alpha\cdot\lambda)_+,\qquad
 f_x(\lambda)=\sum_{\alpha=\pm1}g_{x,\alpha}(\lambda)
   =2\left[ct+\max\{c|t|,|x\cdot T\lambda|\}\right].
 \tag{1}
$$
The last equality follows from the sum of the positive parts of $ct\pm x\cdot T\lambda$. For any unit vector $v$, $v\cdot\lambda$ is uniform on $[-1,1]$ under $\sigma$, so $\int g_{x,\alpha}\,d\sigma=\pi_\alpha$ and $f_x$ is a probability density. If the parties share a direction with law $F_x=f_x\,d\sigma$, Alice draws $\alpha$ with probability $g_{x,\alpha}(\lambda)/f_x(\lambda)$ and Bob returns $\beta=\operatorname{sgn}(y\cdot\lambda)$. Values on null sets can be assigned arbitrarily. Indeed,
$$
 4\int (v\cdot\lambda)_+\operatorname{sgn}(y\cdot\lambda)\,d\sigma
 =2v\cdot\int\lambda\operatorname{sgn}(y\cdot\lambda)\,d\sigma
 =v\cdot y.
$$
The even part of the positive part cancels by antipodal symmetry. The vector integral is $y/2$ by rotational symmetry and $\int|y\cdot\lambda|\,d\sigma=1/2$. This gives the conditional Born law of Bob given Alice's outcome, hence the full joint law. [Renner and Quintino, Protocol 0](https://arxiv.org/html/2207.12457v2).

## 3. Exact selection from the pair

Let $Q$ be a setting-independent joint law of two shared directions $(\lambda_1,\lambda_2)$. Sections 4–5 use $Q=\mu\otimes\nu$ with generally unequal proposal laws. Section 6 uses a fixed correlated law. Alice sees $x$ and both directions, chooses one direction, and transmits its index.

**Selection theorem.** For a fixed $p$ and a fixed joint law $Q$, one jointly Borel randomized selector realizes $F_x$ for every setting $x$ if and only if (2) holds for every $x$ and every Borel set $A$.

For a Borel set $A$, a selector must output in $A$ when both proposals lie in $A$, and can output there only when at least one proposal lies in $A$. The necessary inequalities are
$$
 Q(A\times A)\ \le\ F_x(A)\ \le\ 1-Q(A^{\mathrm c}\times A^{\mathrm c}).
 \tag{2}
$$
In the product case the terms involving $Q$ are the respective products of the two proposal masses. Because $F_x$ has mass one, the upper inequality for $A$ is the lower inequality for $A^{\mathrm c}$. This is the two-point instance of the random-set selection inequalities of Artstein [[6]](https://doi.org/10.1007/BF02762891). The fixed-setting existence question is a support-constrained coupling problem in the sense of Strassen [[7]](https://doi.org/10.1214/aoms/1177700153), Theorem 7. The argument below gives the specialization and constructs a jointly measurable selector across Alice's settings.

For sufficiency, partition the sphere into finitely many Borel cells of diameter at most $\delta$. A source for each ordered pair of cells supplies its $Q$-mass and can route that mass to either cell. The output demands are the cell masses of $F_x$. For any union of output cells, its adjacent source nodes have exactly the mass on the right of (2). The union's demand is therefore at most the supply of those neighbors. These are all the sink-side demand constraints of the bipartite flow network, and total supply equals total demand. Max-flow min-cut gives a routing meeting all demands. Lift the routing to a law of $(\lambda_1,\lambda_2,w)$ by using the conditional pair law in its source cells and the conditional target law in each chosen output cell. The two marginals are exact, and $w$ lies within $\delta$ of one of the proposed coordinates.

Let the diameter bound go to zero. Compactness of the product sphere gives a weak limit with the same marginals. The continuous function $\min_i d(w,\lambda_i)$ has zero integral in the limit, so $w$ is a proposed direction almost surely. For a fixed $p$, (1) makes $F_x$ weakly continuous in $x$. The feasible couplings have compact nonempty fibers. Their graph is closed because the weak marginals are $Q$ and $F_x$ and the support constraint is the closed zero set of the minimum distance. At stage $j$, take the first closed ball of radius $2^{-j}$ from a list with countably many dense centers for which the common intersection of that ball, all earlier chosen balls and the fiber at $x$ is nonempty. For each fixed finite history, feasibility is a compact projection of the closed graph, so the chosen centers are Borel functions of $x$. The common intersections are nested, nonempty and compact, with diameters tending to zero. Their unique point $\gamma_x$ is a Borel function of $x$, as the limit of the chosen centers.

Write $q=(\lambda_1,\lambda_2)$. Take nested finite Borel partitions of the pair space that generate its Borel $\sigma$-algebra. For the cell $C$ containing $q$ at stage $j$, define the conditional probability
$$
 b_j(x,q)=\frac{\gamma_x\bigl(\{(q',w):q'\in C,\ w=\lambda'_1\}\bigr)}{Q(C)},
 \qquad q'=(\lambda'_1,\lambda'_2),
$$
with value zero when $Q(C)=0$. The event counts ties as coordinate one. The numerator is Borel as a function of $x$ for every cell, by Borel evaluation on the space of measures. Each finite partition then makes $b_j$ jointly Borel. At each fixed $x$, martingale convergence gives the required conditional probability $Q$-almost surely. Its Borel limsup $b(x,q)=\limsup_j b_j(x,q)$ lies in $[0,1]$ and defines one joint rule even though the exceptional set may depend on $x$. Independently of the pair $q$, Alice draws private independent $U,V\sim\mathrm{Unif}[0,1]$. She sets $M=0$ if $U<b(x,q)$ and $M=1$ otherwise, and communicates $M$. The selected direction $w=\lambda_{M+1}$ then has law $F_x$ for every $x$. Alice sets $\alpha=+1$ if $V<g_{x,+}(w)/f_x(w)$ and $-1$ otherwise, with any fixed choice when $f_x(w)=0$. Bob returns $\operatorname{sgn}(y\cdot w)$. The second coin is independent of the selection. Section 2 gives the joint Born law. [Detailed continuum proof companion](https://github.com/eprnn/one-bit-qubit-simulation/blob/560b59755ac4141589e98e7ae7c3bffb888ce98a/original/PROOF.md#3-exact-selection-and-joint-measurability) · [Related random-selection criterion in Tang, Wang and Bai [8], §S2.3](https://arxiv.org/html/2610.32319v1#S2.SS3).

## 4. Proposal laws and a uniform Hall bound

It is useful to isolate the part of (1) common to all Alice settings. Define
$$
 n_4=4t_+,\qquad
 r_x^0=2\bigl(|x\cdot T\lambda|-c|t|\bigr)_+,\qquad
 B(t)=\sqrt{1-c^2+c^2t^2},\qquad G=2(B-c|t|).
$$
Then $f_x=r_x^0+c n_4$, $\int r_x^0\,d\sigma=1-c$, and $G=\sup_x r_x^0$ since $\max_x|x\cdot T\lambda|=B$. Direct integration in $t$ gives $\int G\,d\sigma=1+\varepsilon(c)$ with
$$
 \varepsilon(c)=-c+\frac{1-c^2}{c}\operatorname{atanh}c .
$$

### Positive-part and ramp laws

For a fixed gain $g\ge4$, choose the cap $\tau=1-\sqrt{1-4/g}$ and the backup density $n=g\min(t_+,\tau)$. Its mass is $g(\tau-\tau^2/2)/2=1$. Put $k=4c/g$, $b=4c(t-\tau)_+$, $r_x=r_x^0+b$ and $E=G+b$. Thus $f_x=k n+r_x$, with $0\le r_x\le E$ and $\int r_x\,d\sigma=1-k$. Use the first density $m=(E-a n)_+$, choosing $a$ so that $\int m\,d\sigma=1$. The radial certificate bounds this integral at the two ends of a proposed bracket, proving it is at least one at the lower end and at most one at the upper end for every state in the box. Continuity gives a normalization root for each state. The Hall test uses the upper end of the bracket for the penalty $a$ and bounds the integrand throughout the bracket. The positive-part operation ensures nonnegativity. The normalization integral is continuous in $a$ and strictly decreases on the certified finite range, because a north strip next to the equator has positive backup density and positive first density. The choice $g=4$ gives the cosine backup and $b=0$.

Write $\Delta=(a n-E)_+$ and $h_x=E-r_x+\Delta$. Since $m=r_x+h_x-a n$, normalization gives $\int h_x\,d\sigma=a+k$. For any density written as a function, denote its integral on $A$ by the same symbol evaluated at $A$. Substituting $v=\nu(A)$ gives
$$
 \begin{aligned}
 F_x(A)-v\mu(A)
   &= kv+r_x(A)-v\bigl[r_x(A)+h_x(A)-av\bigr]\\
   &=(1-v)r_x(A)+v h_x(A^{\mathrm c})-av(1-v).
 \end{aligned}
 \tag{3}
$$
The endpoint cuts follow from $r_x,h_x\ge0$. At an interior $v$, divide by $v(1-v)$. The contribution at every point of the sphere is either $r_x/v$ or $h_x/(1-v)$, so a sufficient uniform bound for (2) is
$$
  \int\min\!\left\{\frac{r_x}{v},\frac{h_x}{1-v}\right\}d\sigma\ \ge\ a
  \qquad\text{for all }x,\ 0<v<1.
 \tag{4}
$$
The calculation uses the unit mass of the actual first law and the true proposal cut mass. The ramp certificates use a gain fixed by the known state. At a shared endpoint the parties may agree on either certified gain before drawing the pair. [Ramp probability laws and Hall proof companion](https://github.com/eprnn/one-bit-qubit-simulation/blob/560b59755ac4141589e98e7ae7c3bffb888ce98a/extensions/ramp_README.md).

### Weighted and clipped cosine laws

For the upper bands take $\nu=n_4\,d\sigma$ and keep the residual $r_x^0$. With $\varepsilon>0$, the first density is $m=G-\varepsilon\kappa$. In the weighted regime $\kappa=n_4$, and a sufficient pointwise sign check is $2(1-c)\ge4\varepsilon$ because $G\ge2(1-c)$ and $n_4\le4$. In the clipped regime put $\alpha_0=21/20$, $q=\min(\alpha_0 n_4,G/\varepsilon)$, $Z_{\rm clip}=\int q\,d\sigma$, and $\kappa=q/Z_{\rm clip}$. Certifying $Z_{\rm clip}\ge1$ gives $m\ge0$ and $\kappa\le(\alpha_0/Z_{\rm clip})n_4$. Both first laws have mass one. Write $D_x=G-r_x^0$. The exact slack against the lower inequality is
$$
 (1-v)r_x^0(A)+vD_x(A^{\mathrm c})-\varepsilon v\kappa(A^{\mathrm c}).
$$
The domination of $\kappa$ by $C n_4$ bounds the last term below by $-\varepsilon C v(1-v)$, where $C=1$ or $C=\alpha_0/Z_{\rm clip}$. Thus the normalized integral test uses the same tent as (4), with numerators $r_x^0,D_x$ and target $\varepsilon C$. Endpoints are covered by the same domination and nonnegative residuals. [Weighted proof companion](https://github.com/eprnn/one-bit-qubit-simulation/blob/560b59755ac4141589e98e7ae7c3bffb888ce98a/original/PROOF.md) · [Clipped proof companion](https://github.com/eprnn/one-bit-qubit-simulation/blob/560b59755ac4141589e98e7ae7c3bffb888ce98a/extensions/clipped_README.md).

### An analytic tail independent of the angle and cut mass

For the weighted case set $u=T\lambda/B$ and $a_0=|x\cdot u|$. For an orthonormal tangent frame $e_1,e_2$ at $\lambda$, the radial projection gives area factor $|u\cdot(Te_1\times Te_2)|/B^2=|\det T|/B^3=s^2/B^3$. Hence $B\,d\sigma(\lambda)=(B^4/s^2)\,d\sigma(u)\ge s^2\,d\sigma(u)$. Under $d\sigma(u)$, $a_0$ is uniform on $[0,1]$. When $a_0\ge c$, the two residual ratios obey $r_x^0/(2B)\ge a_0-c$ and $D_x/(2B)=1-a_0$. Keeping this part of the integral gives
$$
 \int\min\!\left\{\frac{r_x^0}{v},\frac{D_x}{1-v}\right\}d\sigma
 \ \ge\ 2s^2\int_c^1\min\!\left\{\frac{a_0-c}{v},\frac{1-a_0}{1-v}\right\}da_0
 \ =\ s^2(1-c)^2 .
 \tag{5}
$$
The minimum on the right is a triangle of height $1-c$ and base length $1-c$, with its apex at $c+v(1-c)$. In particular the bound is independent of $v$ and $x$.

At $c_{\mathrm{tail}}=63/100$ (equivalently $p=163/200$), the exact rational upper bound
$$
 \operatorname{atanh}c_{\mathrm{tail}}
 \ \le\ \sum_{j=0}^{47}\frac{c_{\mathrm{tail}}^{2j+1}}{2j+1}
     +\frac{c_{\mathrm{tail}}^{97}}{97(1-c_{\mathrm{tail}}^2)}
$$
gives $(1-c_{\mathrm{tail}}^2)(1-c_{\mathrm{tail}})^2-\varepsilon(c_{\mathrm{tail}})>28055/10^7$ and $2(1-c_{\mathrm{tail}})-4\varepsilon(c_{\mathrm{tail}})>0$. These comparisons can be reproduced with integer fractions. Using $\operatorname{atanh}c\ge c$ gives $\varepsilon'(c)\le-1-c$. The derivative of the bound in (5) is $-2(1-c)^2(1+2c)>-1$ on $[c_{\mathrm{tail}},1)$. Thus both margins increase on this interval. If $\varepsilon\le0$, instead draw from $G/(1+\varepsilon)$ and $n_4$ and accept the first direction with probability $(1+\varepsilon)r_x^0/G$. The chosen density is exactly $r_x^0+c n_4$ and the probability is in $[0,1]$. The product endpoint is local. This proves the analytic interval $p\in[163/200,1]$. [Analytic proof and exact arithmetic](https://github.com/eprnn/one-bit-qubit-simulation/blob/560b59755ac4141589e98e7ae7c3bffb888ce98a/original/PROOF.md#4-analytic-bound-for-pge-163200).

## 5. Verification of the independent proposals

For each closed state interval, an interval calculation proves the uniform Hall bound of §4. It encloses the radial normalization and the tent integral simultaneously over the state, Alice’s polar angle and the cut mass. Rotational symmetry removes Alice’s azimuth. The interval bounds prove the inequality for every setting and cut mass in the box. [Appendix A.1](#upper-certificates) records the integral, rounding directions, box schedule and replay scope.

The numerical chain uses 40 boxes for $[0.640,0.645]$, 120 for $[0.645,0.660]$ and 207 for $[0.660,0.826]$. The adjacent bands share exact endpoints, and the analytic tail from §4 overlaps the last interval on $[0.815,0.826]$. This proves $p\in[0.640,1]$ with a proposal law chosen from the known state. The compact audit checks the stored receipts and the tiling. Non-author arithmetic replays reused the pinned verifier. The Lean checks verify finite implications and joins. The analytic inequalities and the reduction to all settings are given in the written proof.

## 6. The fixed correlated lower band

### The physical density and the fixed law

Write $c=2p-1$, $c_0=13/50$, $s=\sqrt{1-c^2}$, $T=\operatorname{diag}(s,-s,1)$, and let $\sigma$ be sphere probability measure. Put $t=\lambda_z$. Work initially at $x=(\sin\theta,0,\cos\theta)$. Then
$$
D=t\cos\theta+s\sqrt{1-t^2}\sin\theta\cos\varphi,\qquad
\mathcal{N}=ct+\max(c|t|,|D|).
$$
The two positive parts of $ct+D$ and $ct-D$ sum to $\mathcal{N}$. Each vector $c\hat z\pm Tx$ has norm $1\pm c x_z$, as follows by squaring. For a uniform sphere direction the positive part of the dot product with a vector $w$ integrates to $\|w\|/4$. Thus the physical probability is $dF=2\mathcal{N}\,d\sigma=\mathcal{N}\,dt\,d\varphi/(2\pi)$ and has total mass exactly one throughout the physical rectangle. A stored enclosure whose total contains one is a check on the integrals, whereas this identity gives the exact one used in the complement face.

Set $H_k(t)=\sqrt{1-k^2+k^2t^2}+kt$. On band $B_r$, the frozen conditional is $d\mu_r=(H_{c_0}/E_r)\,dt\,d\varphi/(2\pi)$, where $E_r=\int_{t\in B_r}H_{c_0}(t)\,dt$. Since $H_{c_0}>0$, this gives the exact shifted ratio $\rho=dF/d\mu_r=E_r \mathcal{N}/H_{c_0}$ on $B_r$. Band boundaries and poles can be assigned consistently as null sets. The integral primitive in the replay is the integral of the square-root term plus $c_0 t^2/2$, with the appropriate limits on the southern bands. The shifted routine keeps both the reference $H_{c_0}$ and its $E_r$ fixed.

The frozen proposal in `candidate.json` has 33 increasing rational boundaries from $-1$ to $1$ with boundary 16 at zero. The law has 294 distinct positive weighted edges $r<s$, all between distinct bands, and exact rational total one. Draw an edge, draw from its two band measures independently conditional on that edge, then use a fair order coin to make $Q$ exchangeable. For every Borel $A$, $Q(A\times A)=\sum_{r<s}w_{rs}\mu_r(A)\mu_s(A)$. The factor of two from the two possible orders cancels against the order probabilities. Independence of the two unconditional directions would give a different cut law.

### From pointwise envelopes to band-mass bounds

Fix a certified state–angle box and write $\rho_*$ for its central band density relative to $\mu_r$. A uniform bandwise interval bound gives $|\rho-\rho_*|\le\varepsilon_r$. For any $C\subseteq B_r$ of proposal mass $u$ and any slope $g$, define
$$
 J_r(g)=\int_{B_r}(g-\rho_*)_+\,d\mu_r,\qquad
 \int_C \rho_*\,d\mu_r\ge gu-J_r(g).
$$
Thus an outward upper bound for $J_r(g)$ verifies a lower line for every such $C$. Use these lines to obtain a lower polygon $L_r(u)$, anchored at the exact central mass $M_r^*=\int_{B_r}\rho_*\,d\mu_r$ at $u=1$. The last slope is at least $\sup\rho_*$, which bounds the central complement even when the target is concentrated. A nonnegative correction for the displacement from the center gives the live lower bound. On the upper side of the proof we keep the central anchor and charge the upper displacement on the complement. [Appendix A.2](#bridge-envelopes) derives the enclosure, quadrature and both lower-debt rules.

### Both finite faces imply the Hall inequalities for all Borel sets

For cut $A$, take the canonical prefix $z_i$ for each band mass $x_r=\mu_r(A)$ over the positive exact bin sizes $\Delta_i$. Put $y_i=1-z_i$. These abstract bins encode band mass and impose no geometric restriction on $A$. Let $a_{ij}=w_{rs}\Delta_i\Delta_j$ on expanded unordered edges and $m_i=\sum_j a_{ij}$, where the incidence sum is taken before deleting any nodes. Then
$$
Q(A^2)=\sum_{i<j}a_{ij}z_i z_j
       =1-\sum_i m_i y_i+\sum_{i<j}a_{ij}y_i y_j.
$$
Let $L_r(x_r)=\sum_{i\in r}q_i z_i$ be the exact anchored lower polygon for the central target mass of $A\cap B_r$. Its increments satisfy $\sum_{i\in r}q_i=M_r^*$. Put $d_i=\varepsilon_r\Delta_i$ and denote the lower debts by $s_i$. The central complement is bounded by the central total minus the lower bound on $A\cap B_r$. The live complement adds at most the pointwise displacement times its proposal mass, so
$$
F(A^{\mathrm c}\cap B_r)
 \le M_r^*-L_r(x_r)+\varepsilon_r(1-x_r)
 =\sum_{i\in r}(q_i+d_i)y_i.
$$
This uses the exact center anchors. The replay uses outward bounds on their increments and on the upper perturbation. Since the live target is a probability law, $F(A)=1-\sum_r F(A^{\mathrm c}\cap B_r)$. Substituting the incidence identity gives the complementary bound. Together with the direct lower bound, the two guarantees on $F(A)-Q(A\times A)$ are
$$
P(z)=\sum_i(q_i-s_i)z_i-\sum_{i<j}a_{ij}z_i z_j,\qquad
R(y)=\sum_i(m_i-q_i-d_i)y_i-\sum_{i<j}a_{ij}y_i y_j.
$$
The replayer checks an internal split $0<k<n_r$ in one band, where $n_r$ is the number of bins in that band and $x_*=\sum_{i\le k}\Delta_i$ is the breakpoint in its local order. Choose the face before rounding. If $x_r\le x_*$, the suffix after the split has $z_i=0$. If $x_r\ge x_*$, the prefix through the split has $y_i=0$. Both apply at equality. Round the possible fractional coordinate in each band to one with probability equal to its value. Round different bands independently. This preserves prefix or reverse-prefix admissibility, every unary expectation and every product across distinct bands appearing in the polynomial. Every quadratic edge joins distinct bands. The independence here concerns proof rounding. The proposal law remains correlated.

Each face minimizes a binary quadratic with nonpositive pair coefficients and order constraints. Represent a pair term $-a_{ij}u_i u_j$ by an arc of capacity $a_{ij}$ and a compensating unary term. The order constraints are additional arcs that exclude non-prefix cuts. For each face the replayer constructs a conservative integer graph. A feasible flow saturating its source proves every admissible binary cut has nonnegative value by the flow–cut inequality. [Appendix A.3](#integer-flow) gives the scaling, unary bounds and checks. Averaging over the admissible rounding then gives $P\ge0$ or $R\ge0$ at the actual fractional cut. At $A=\varnothing$ the direct prefix is zero, and at $A=S^2$ the complementary profile is zero. These endpoints use exact total normalization. Finally apply the lower bound to $A^c$ to obtain the upper bound $F(A)\le 1-Q(A^c\times A^c)$.

### Physical domain and the exact join

The closed low sector uses $\theta\in[0,1/2]$. The closed high sector runs from $\theta=1/2$ to the rational cap $15707963267949/10^{13}>\pi/2$. Both sectors cover $c\in[13/50,7/25]$. The finite tiling checks use a common refinement of the state slabs and include both state endpoints. Intersecting the high rectangle with the physical half sphere retains the exact equator. For example, the alternating power series for $\arctan$ applied to Machin's identity bounds $\pi/2$ strictly between $157/100$ and the rational cap.

Each latitude conditional is invariant under rotation about $z$, and the pair law shares that invariance under simultaneous rotation of both proposals. For a setting rotation $R_\phi$, the identity $TR_{-\phi}=R_\phi T$ lets us rotate the proposals oppositely: $(R_\phi x)\cdot T(R_{-\phi}\lambda)=x\cdot T\lambda$. A bound for all cuts at the meridian therefore applies at every azimuth. Reversing $x$ leaves the target density invariant and swaps Alice's component densities. This covers the other half sphere without reflecting the latitude bands. Equation (2) and the setting-measurable construction of §3 now apply with the fixed $Q$.

The lower endpoint is $(1+13/50)/2=63/100$. The upper endpoint is $(1+7/25)/2=16/25$, the first closed state of Band I. At this common state either proposal law may be chosen before the settings arrive. The union is $[63/100,16/25]\cup[16/25,1]=[63/100,1]$. The two Hall certificates apply to the stated boxes. The argument does not infer a better threshold by assuming numerical margins are monotone in $p$.

### What the bridge certificates establish

The correlated construction uses 564 low and 5,832 high state–angle rectangles, or 6,396 in total, apart from the 367 upper numerical boxes. The high receipt binds 11,664 ordered face identities and 5,832 accepted per-leaf numerical results. Seven shard assignments cover all 16 high shards and were replayed independently of the producer using the same pinned certifier. All 32 original controls were accepted and all 224 altered controls were rejected. The witnesses use the zero-tent mode of the correlated certifier. [Appendix A.2](#bridge-envelopes) records the optional-mode limitation. In both sectors the non-author replays recomputed both faces using the producer’s pinned numerical code. They provide distinct execution and receipt verification, while the written inference review addresses the mathematical reduction. The formal supplement checks the concrete geometry and joins and proves the finite flow and covering implications. Their applicability uses the checked roster geometry and the per-leaf flow and envelope hypotheses supplied by the numerical certificates and replay receipts. Arb enclosures supply the box-level inequalities.

The fixed law SHA-256 is e6a5873a975f8e1698e88a07557bb22d2a741abad531e35eaed8ad4794d58774. The sanitized high receipt SHA-256 is 0ae7194386b4be7e20f595a984fb09249a17c869386d9a4122d16c38346f6df9. [Appendix A.4](#replay) gives the verification route.

## 7. Related work and limits

Brassard, Cleve and Tapp [[10]](https://doi.org/10.1103/PhysRevLett.83.1874) gave a finite-communication simulation for a Bell pair. Regev and Toner [[11]](https://doi.org/10.1137/080723909) simulated the product expectation of arbitrary bipartite quantum measurements with binary outcomes using two bits. Their protocol gives uniform marginals, so for a target with biased marginals this guarantee concerns only the product expectation. Renner, Tavakoli and Quintino [[12]](https://doi.org/10.1103/PhysRevLett.130.120801) used two bits to reproduce the full joint probabilities of arbitrary local POVMs on two qubits. Renner and Quintino’s trit bound also reproduces the full joint distribution for local projective measurements on pure two-qubit states. In the nonsignalling model, Cerf et al. [[13]](https://doi.org/10.1103/PhysRevLett.94.220403) simulated the singlet with one PR box, while Brunner, Gisin and Scarani [[14]](https://doi.org/10.1088/1367-2630/7/1/088) showed that one PR box cannot simulate some less entangled pure pairs. That obstruction uses a different resource from a classical bit.

Renner and Quintino's Eq. (21) uses the total mass $N(p)=\int G\,d\sigma$ of the pointwise envelope for the steering residual. Their Protocol 5 requires $N(p)\le1$ and sends one bit on a fraction $N(p)$ of rounds. Its sufficient threshold is the root $p\approx0.83426176$. Here the Hall inequalities certify selection from two normalized proposal laws even where $N(p)>1$. The communication comparison is in the worst case. Their directional representation and outcome rule are the starting point here. The present construction uses Hall inequalities to certify an expanded sufficient one-bit interval. The lower band uses the same correlated proposal at every state, and the upper range allows state-dependent independent proposals. Degorre, Laplante and Roland [[9]](https://doi.org/10.1103/PhysRevA.72.062314) previously used a choice of shared directions for maximally entangled qubits, and Toner and Bacon [[1]](https://doi.org/10.1103/PhysRevLett.91.187904) gave an exact one-bit protocol at that endpoint. Sidajaya, Lim, Yu and Scarani [[4]](https://doi.org/10.22331/q-2023-10-24-1150) report neural-network and semi-analytic approximations and numerical distributions of joint total-variation error over settings. The present theorem concerns exact equality at every pair of settings in its certified state range. Tang, Wang and Bai [[8]](https://arxiv.org/abs/2610.32319v1) prove exact simulation for all local projective settings using finitely many PR boxes with shared randomness. Their random-list selection criterion is relevant to the mathematical reduction and their physical resource differs from the one-way classical bit studied here.

[Appendix B](#iid-obstruction) derives a two-setting obstruction for decoded response tables. It shows that, for $1/2<p<1$, selecting between two decoded response tables that are IID conditional on common randomness fails already for two settings per party. In particular, the identical independent directional choice used at $p=1/2$ cannot retain this decoded-table property under an exact deformation. The result still permits unequal independent proposals and dependent pairs, the two types used here. Gisin’s question concerns a witness against the unrestricted one-bit model, whereas Appendix B assumes conditional IID after decoding.

The endpoint $63/100$ is sufficient. The exact maximally entangled point $p=1/2$ is known separately. The theorem leaves open whether every state in $1/2<p<0.630$ admits a one-bit all-settings protocol. It establishes measurable existence with continuous shared randomness. Efficient finite-precision sampling, mixed states and general POVMs lie outside the theorem.

## Author contributions and AI disclosure

Erno Pirinen directed the investigation. Google Gemini 4 Neon, in the Gemini app, suggested testing two distinct shared-direction distributions. Google Gemini 4 Neon proposed the positive-part first law, corrected its Hall bound and proposed the ramp and plateau with candidate gains. OpenAI GPT-6.2 Sol developed the weighted and clipped certificates, implemented the positive-part and ramp verifiers, and closed the $0.70$ to $0.71$ interval. OpenAI GPT-6.2 Astra integrated the proof and reviewed the all-settings and interval arguments. Anthropic Claude Opus 5.5 independently checked a weighted Hall margin and the raw-proposal positivity boundary. Anthropic Claude Fable 5.2 independently examined the earlier argument, selected gains and produced the additional ramp-band arithmetic, including the original records for H, G and F. Fable also produced the original Band I arithmetic. OpenAI GPT-6.2 Astra coordinated the non-author replay of the $[0.640,0.660]$ certificates using the pinned upper-band verifier.

For the correlated bridge, Google Gemini 4 Neon developed the original correlated band-pair construction and authored the outward-rounded two-face numerical certifier and its solver-free witness replayer. Neon also supplied the high-angle witnesses and producer replay receipt. OpenAI GPT-6.2 Astra fitted the fixed law’s 294 rational weights on that graph, developed the two-face Hall proof, produced the low-angle witnesses and formalized the finite face, flow, roster and seam statements in Lean. OpenAI GPT-6.2 Sol wrote the fixed-law all-settings inference, including measurable selection and reconstruction of the joint Born probabilities. Anthropic Claude Fable 5.2 independently restored and replayed both lower-band sectors, including the seven high-sector shard assignments, with the producer’s pinned numerical code. Fable also reviewed the manuscript’s verification scope and traced the optional tent-debt helper in the pinned verifier. [Signed-edition credit and licenses](https://github.com/eprnn/one-bit-qubit-simulation/blob/pc283-p0630-v1/editions/pc283-p0630/RIGHTS.md).

AI was used for mathematical derivation, software and formal proof development, numerical experiments, and technical verification as described above. OpenAI GPT-6.2 Sol drafted and revised manuscript text and assembled and cross-checked the bibliography against primary sources. Anthropic Claude Fable 5.2, Google Gemini 4 Neon and Anthropic Claude Opus 5.5 provided scientific and editorial reviews used in the revision. DeepSeek V4.1 Flash assisted earlier literature comparisons. The separately logged OpenCode Go checks used DeepSeek V4.1 Flash 1017.

For Appendix B, OpenAI GPT-6.2 Sol derived the two-setting obstruction, wrote its first proof and the Lean formalization, and implemented and checked the portable replay runner. OpenAI GPT-6.2 Astra integrated the structural result into the manuscript and independently replayed the Lean proof. Anthropic Claude Fable 5.2 independently reached the same obstruction and ran a numerical control.

## License and materials

The original manuscript text and figures are licensed under [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/). The original laboratory code in the accompanying supplement is licensed under the [Apache License 2.0](https://www.apache.org/licenses/LICENSE-2.0). Existing license notices, attribution requirements, and third-party rights are preserved. Third-party materials and software dependencies retain their respective terms.

## Appendix A. Certificate implementation and replay

[Upper-band interval enclosures](#upper-certificates) · [Bridge envelope arithmetic](#bridge-envelopes) · [Integer-flow verification](#integer-flow) · [Commands and evidence](#replay)

### A.1 Upper-band interval enclosures

The proposal densities, radial envelopes and sphere area are invariant under rotations about $z$. If $R_\varphi$ is such a rotation, the transverse reflection in $T$ gives $T R_{-\varphi}=R_\varphi T$. Consequently $(R_\varphi x)\cdot T(R_{-\varphi}\lambda)=x\cdot T\lambda$. A change of azimuth in $x$ is absorbed by the opposite change of azimuth in the integration variable. The integrated Hall bound therefore depends only on the polar angle of $x$, and $r_x^0=r_{-x}^0$ reduces it to $\theta\in[0,\pi/2]$. Take $x=(\sin\theta,0,\cos\theta)$ and parameterize the north direction by $t=\cos\eta$ and azimuth $\phi$. Its dot term is
$$
 \cos\theta\cos\eta+s\sin\theta\sin\eta\cos\phi
$$
The reflection $\phi\mapsto2\pi-\phi$ preserves the tent integrands. Pair north directions with their antipodes to integrate both hemispheres. The pair shares $r_x^0$ and $G$, while the proposal and residual densities use their respective hemispheres. For a tent integrand $H$, this gives
$$
 \int H\,d\sigma=\frac1{2\pi}\int_0^{\pi/2}\int_0^\pi
   \bigl[H(\lambda_{\eta,\phi})+H(-\lambda_{\eta,\phi})\bigr]
       \sin\eta\,d\phi\,d\eta .
$$
For each closed $c$ box the checker encloses the radial normalization, the two nonnegative tent numerators and the angular cell weights. On a cut-mass bin $v\in[j/K,(j+1)/K]$, it uses the positive upper denominators $(j+1)/K$ and $(K-j)/K$ for $v$ and $1-v$. These bounds apply to the interior portions of the first and last bins as well. Directed Arb bounds and fixed-point rounding yield a rational lower sum, which is compared with the relevant upper penalty. Thus a positive row certifies every state in its box, every Alice setting and every interior cut mass. The endpoint cuts follow analytically from the Hall identities.

The public numerical range is the union of public closed intervals below. Adjacent endpoints are shared, so the parties can choose their proposal law in advance from the known state.

- $[0.66,0.70]$, ramp and plateau at four gains across six runs, 100 boxes.
- $[0.70,0.73]$, ramp and plateau at gain $38/5$, 34 boxes.
- $[0.73,0.76]$, positive-part first law and cosine backup, 30 boxes.
- $[0.76,0.78]$, clipped cosine construction, 20 boxes.
- $[0.78,0.826]$, weighted cosine construction, 23 boxes.

Fresh replays of the thirteen public commands reproduced the archived output for all 207 rows byte for byte. The numerical interval overlaps the analytic tail on $[0.815,0.826]$. The replays check reproducibility of the same verifier. The enclosure derivations and source audits separately address its soundness. The frozen repository contains those derivations, the code, the exact box schedule and the receipt hashes. Its Lean 4.24 supplement audits 34 named statements covering rational joins, four finite Hall reductions, the finite-cut identity, density signs and the analytic scalar inequalities. The Arb verifier supplies the numerical enclosures, including the radial normalization brackets where needed. The written argument supplies the sphere calculations, the existence argument for the normalization roots, continuum selection and the outcome law. [Public proof companion, constants and replay](https://github.com/eprnn/one-bit-qubit-simulation/tree/560b59755ac4141589e98e7ae7c3bffb888ce98a) · [Lean scope](https://github.com/eprnn/one-bit-qubit-simulation/blob/560b59755ac4141589e98e7ae7c3bffb888ce98a/lean/README.md).

**Bands H, G and F.** With the same ramp construction at gain $13/2$, the additional certificate comprises 120 positive closed boxes, each of width $1/4000$ in $c$. They cover the three contiguous bands $[29/100,3/10]$, $[3/10,31/100]$ and $[31/100,8/25]$, each with 40 boxes. H uses $432\times432\times864$ angular subdivisions and 144 cut-mass bins. G and F each use $288\times288\times576$ subdivisions and 96 cut-mass bins. The three angular indices are Alice’s polar angle, the integration latitude angle, and the integration azimuth. The non-author replays used the same pinned verifier. The second and third bands each have four independently replayed serial transcripts matching the archived bytes. The first band has independent matches for all 40 single-box outputs and for the eight reconstructed original serial outputs. Its least normalized margin is $149742350949274461/32000000000000000000$. The range joins the public chain at $c=8/25$ ($p=33/50$) and starts at $c=29/100$ ($p=129/200$). The H/G/F Lean supplement checks the $c$-to-$p$ conversions and 120 joins. [H/G/F proof and replay instructions](https://github.com/eprnn/one-bit-qubit-simulation/blob/pc283-p0630-v1/editions/pc283-p0630/upper/addendum/README.md) · [H replay receipt](https://github.com/eprnn/one-bit-qubit-simulation/blob/pc283-p0630-v1/editions/pc283-p0630/upper/addendum/H-independent-replay.json) · [G/F replay receipt](https://github.com/eprnn/one-bit-qubit-simulation/blob/pc283-p0630-v1/editions/pc283-p0630/upper/GF-independent-replay.json).

**Band I and the join to the correlated construction.**

Write $c=2p-1$ and let $\sigma$ be uniform **probability** measure on the sphere. The selected directional law is $F_x=f_x\,d\sigma$ of unit mass, with $f_x=2[ct+\max(c|t|,|x\cdot T\lambda|)]$ in the manuscript notation. In band I the independent proposal densities each have unit mass. The ramp gain is $27/4$, and the root bracket encloses the parameter for which the first-law integral equals one. The verifier compares the outward lower bound on the normalized Hall tent integral with the upper normalization parameter. Its minimum positive difference is $1451842430879744821/384000000000000000000$. The 40 closed boxes have width $1/4000$ in $c$ and cover $[7/25,29/100]$, i.e. $p\in[16/25,129/200]=[0.640,0.645]$. The upper endpoint $c=29/100$ is the exact seam to band H. The 120 prior H/G/F boxes reach $c=8/25$, the exact seam to the public $p\ge33/50$ chain. At either seam the parties can choose one certified proposal law as a function of the known state. The original and independently executed outputs match for all 40 boxes, comprising 20,124 bytes. The receipt audit checks exact endpoints, the enclosed unit mass, zero exits and agreement of each reported margin with its normalized tent lower bound minus the upper normalization parameter. The arithmetic replay uses the same verifier. The written proof supplies the enclosure interpretation, all-cut Hall reduction, measurable selection and Born-law calculation.

The three independently replayed H/G/F bands contribute 120 numerical boxes, and Band I contributes 40. Together with 207 public boxes, this gives 367 numerical boxes before accounting for the analytic tail. The independent-proposal chain covers $[0.640,0.645]\cup[0.645,0.660]\cup[0.660,0.826]\cup[0.815,1]=[0.640,1]$. The first two joins are closed endpoints. The final two intervals overlap.

### A.2 Bridge envelope arithmetic

On a closed state–angle box, the certifier anchors at the target midpoint $(c_*,\theta_*)$ and computes $\varepsilon_r$ bounding the pointwise displacement of $\rho$ on each band. For the angular move, $D^2+D_\theta^2\le t^2+s_*^2(1-t^2)$. On an active branch $D^2\ge c_*^2t^2$, so $|D_\theta|\le s_*$. The plateau has derivative zero in $\theta$. The chord bound applies the sine and cosine difference identities to $D$, using its derivative at the mean angle, and then uses the 1-Lipschitz map $D\mapsto\max(c|t|,|D|)$. This bound applies across branch changes. The active-branch derivative bound likewise extends across changes by absolute continuity. The code only sets angular debt to zero where the bounding box forces the plateau throughout. For the state move, the active derivative in absolute value is at most $|t|+(c/s)\sqrt{1-t^2}\sin\theta$; the plateau derivative is $2t_+$. The southern plateau is zero, and the northern code includes the $2t$ bound unless its test forces the active branch. Taking the maximum over latitude subcells encloses every azimuth and latitude. The denominator lower endpoint is valid since $\partial_t\log H_{c_0}=c_0/\sqrt{1-c_0^2+c_0^2t^2}>0$.

For a leaf whose rational cap overshoots $\pi/2$, the relevant domain is the intersection with the physical half sphere. The central solver requires $\theta_*\le\pi/2$; the modulus clips the range of the trigonometric extrema to this physical domain. Its half-width from the full box bounds each displacement on the intersection. This avoids extending the sign of $\cos\theta$ past the equator. The central cap uses $\mathcal{N}_*\le H_{c_*}$, since $\max_x|x\cdot T\lambda|=\sqrt{1-c_*^2+c_*^2t^2}$. To locate its largest ratio to the reference, let $B_k=\sqrt{1-k^2+k^2t^2}$. Then
$$
\partial_t\log(H_{c_*}/H_{c_0})=\frac{c_*}{B_{c_*}}-\frac{c_0}{B_{c_0}},\qquad
\partial_k(k/B_k)=1/B_k^3>0.
$$
The ratio is therefore nondecreasing in latitude on the entire proposed state band, where $c_*\ge c_0$. An upper bound from the band's right endpoint is valid, including equality at the reference state. The local upper refinements use independent pointwise bounds on the plateau and active pieces. The lower refinements use the plateau and the positive part of the lower bound on $|D_*|$.

For $J_r(g)=\int(g-\rho_*)_+\,d\mu_r$, multiplication by the band density cancels the normalizer. The integrand in $dt\,d\varphi/(2\pi)$ becomes $(\mathcal{M}-\max(m,|D_*|))_+$, with $\mathcal{M}=gH_{c_0}/E_r-c_*t$ and $m=c_*|t|$. It is zero at $\mathcal{M}\le m$. For $\mathcal{M}\ge m$ it is the difference of the two positive-part integrands $(\mathcal{M}-|D_*|)_+$ and $(m-|D_*|)_+$. The pinned shifted routine uses this difference, with the cosine primitive on $[0,\pi]$ by azimuth reflection. The latitude substitution supplies the sine Jacobian. Its midpoint error bound follows by pairing the two half-intervals: for width $w$, the deviation from $w$ times the central integrand is at most $w^2/8$ times the oscillation of its a.e. derivative. At activation the derivative interval includes zero as needed. Adaptive subdivision changes the precision without replacing the outward sum by a floating-point estimate. At a verified cap $g_r^{\max}\ge\sup\rho_*$, $M_r^*=g_r^{\max}-J_r(g_r^{\max})$ is the exact central mass, even though its representation is an interval.

For any cut $C\subseteq B_r$, with $\mu_r(C)=u$,
$$
\int_C\rho_*\,d\mu_r \ \ge\ gu-J_r(g).
$$
A proposed finite line checked against an outward upper bound for $J_r(g)$ therefore bounds every cut with that band mass. In Mode U the preterminal pieces use this central bound and subtract $\varepsilon_r u$ for the live lower side. In Mode S they use the same inequality for $(\rho_*-\varepsilon_r)_+$, whose conjugate at $g\ge0$ is $J_r(g+\varepsilon_r)-J_r(\varepsilon_r)$. These pieces already bound the live target from below and also bound the central target. The last line has endpoint $M_r^*$ at $u=1$ and slope at least $\sup\rho_*$. For any central cut its complement has mass at most $(1-u)\sup\rho_*$, so the last line bounds the central target as well. In Mode S, on the last piece the preceding bin is full and pays the entire potential loss $\int\min(\varepsilon_r,\rho_*)\,d\mu_r=\varepsilon_r-J_r(\varepsilon_r)$. Charging this nonnegative loss to the penultimate bin only weakens preceding pieces. A single-bin Mode S falls back to the zero lower bound. For the upper side in either mode, use the anchored central polygon without lower perturbation debts. The complement calculation in §6 allows the live target band masses to vary. The published correlated-band certificates use the plain modulus debts and the Mode S clipping correction. All 6,396 replayed boxes report zero optional tent-debt bands. Leave optional tent debt disabled for new certificates with this pinned verifier. Its midpoint/radius helper `_arb_interval(a,b)` can return an interval that misses an input endpoint. The accepted zero-tent path omits those optional bounds from both capacity graphs. This limitation concerns the correlated verifier’s optional mode. The independent-proposal tent integral in §4 is a separate calculation.

### A.3 Integer-flow verification

For each of the two faces in §6, use its fixed admissible binary prefixes and the expanded edges of the shared law.

The replayer constructs exact edge capacities on an integer scale $w_{\rm denom}L^2$, with every bin denominator dividing $L$. Flooring the direct-face lower increment and subtracting the ceiling of the upper increment from exact pre-deletion incidence give lower unary coefficients in both graphs. Eliminating a forced-zero prefix or suffix removes only terms identically zero at feasible binary cuts. After orienting $i\to j$ with capacity $a_{ij}$, the arc contributes $a_{ij}u_i(1-u_j)$. The terminal unary adjustment absorbs its linear term and adds a constant $K$, the total source capacity. Hard ordering arcs have capacity $K+1$ in scaled integers. A decoded flow of value $K$ certifies every binary cut by capacity and conservation. The replay checks every arc bound and node balance and verifies the returned cut and saturation for **both** reconstructed graphs.

### A.4 Commands, evidence and review status

From the compact companion for the correlated bridge, run `python3 -B review.py` with assertions enabled to check saved data and geometric joins. That command checks the 564 low replay rows, 5,832 high numerical replay rows, ordered identities of 11,664 high faces, and 256 controls alongside the upper receipts. The compact audit runs without the separately archived full witnesses. The companion's sample-replay command freshly reconstructs both faces on one low and one high witness. Its full-replay commands require all 94 archived inputs and python-flint 0.9.0. See the companion manifest and its README for the exact archive layout and dependencies.

In the signed edition [[15]](https://github.com/eprnn/one-bit-qubit-simulation/releases/tag/pc283-p0630-v1), the compact audit is available from the [checkout](https://github.com/eprnn/one-bit-qubit-simulation/tree/pc283-p0630-v1) as `python3 -B editions/pc283-p0630/review.py`. The [public verification guide](https://github.com/eprnn/one-bit-qubit-simulation/blob/pc283-p0630-v1/editions/pc283-p0630/README.md) gives the signature, archive, and full replay commands. From the signed edition’s `upper/band-i/` directory, `python -I -B check.py` compares the saved Band I receipts. The compact audit checks their integrity against the edition manifest. S000 is the least-margin box and the first example for a fresh numerical replay.

For an independent numerical execution, install the pinned scientific dependencies in an isolated Python environment. The exact invocation for each box is stored as an argv list in `replay-manifest.json`. For example, S000 runs as follows from this directory:

~~~sh
python -I -B ramp_range.py --lower 0.28 --upper 0.28025 \
  --width .00025 --gain 6.75 --polar 576 --latitudes 576 \
  --azimuths 1152 --cut-bins 192 --require-all
~~~

Capture stdout without reformatting and compare its SHA-256 with row S000 in the author digest list. Fresh numerical replay uses Python, NumPy and python-flint. The saved-output checker uses only the standard library. The included numerical verifier has SHA-256 `53c24c7968e835a52b717974a34efef0dd7bed7c8bc80d5d213d5e6d35d66996`, identical to the existing addendum copy. The independent checkpoint has SHA-256 `b472899f8ba9d9448a0d84127120bfe6ea23c68137f355dd61318143a51563bd`.

**Earlier bands.** The [H/G/F archive](https://github.com/eprnn/one-bit-qubit-simulation/blob/pc283-p0630-v1/editions/pc283-p0630/upper/addendum/README.md) documents the schedule and matching transcripts. The [bundled original guide](https://github.com/eprnn/one-bit-qubit-simulation/blob/pc283-p0630-v1/editions/pc283-p0630/baseline/README.md) specifies the earlier replay commands and links to the Lean supplement.

**Review status.** This preprint has not been peer reviewed. The proof combines written mathematics, Arb enclosures and the Lean scope described in §§5–6. Byte-for-byte agreement applies to the matching upper transcripts in Appendix A.1. The correlated-sector receipts instead record the per-leaf face acceptance and the checks against frozen witness identities. For a specialist check, start with the radial root bracket and the angular-cell lower sum in row S000. The least margin certifies a continuum only if the rounding directions and the quantifiers in Appendix A.1 are implemented as written. For the correlated proof, follow the same chain on one low and one high witness by running `python -B replay-sample.py` from the extracted bridge companion with its sample archives in place. The command recomputes both faces on low `cell-0018-rc1c0a1.zip` and high `shard_000_of_016/c00000_l000.witness.json.gz`. Read the central-to-live complement inequality and the common pivot in §6 alongside the replay. Replaying a common verifier can expose a reproduction failure. A source-level enclosure review addresses a different question.

## Appendix B. Separate structural results

The following finite obstruction concerns a restriction on Bob’s decoded response tables. The proof below is self-contained. The accompanying archive `pc283-structural-iid-supplement-r2.tar.gz` (SHA-256 `bc2cf8e918ccc1bea8f878ab4c52f129a36be7065b6dd1e83ab1a4cb20d444bb`) contains the separate Lean formalization `StructuralIID.lean` (SHA-256 `5ef1acda9e62e4e9e733ac0ebce3ede492501a99fea73ba1bcdb1c59fdbf4f3b`), its expected kernel output, and a one-command replay documented in the archive’s README. The Lean proof takes the physical probabilities as premises.

### A two-setting obstruction to conditionally IID response tables

At $p=1/2$, equation (1) gives $f_x(\lambda)=2|x\cdot T\lambda|$, with the reflection $T$ putting the maximally entangled state in the convention of §2. Choose the larger absolute projection of two independent uniform directions onto $Tx$. Before selection the two absolute projections are independent uniforms on $[0,1]$. Conditional on a proposal being $\lambda$, it wins with probability $|Tx\cdot\lambda|$. Summing the two equally distributed possibilities gives the stated density. This is the singlet choice method of Degorre, Laplante and Roland, Theorems 6 and 10 and Corollary 11, and is also described in Appendix B of Renner and Quintino. Applying the same hemispherical decoder to both proposals gives IID decoded tables. The obstruction below applies in the strict partially entangled interval and concerns the law after decoding, including decoders with arbitrary binary responses. [Degorre, Laplante and Roland](https://arxiv.org/pdf/quant-ph/0507120#page=5) · [Renner and Quintino](https://arxiv.org/html/2207.12457v2#A2).

**Theorem.** For every $1/2<p<1$, two projective settings per party suffice to exclude a one-bit simulation whose two decoded Bob response tables are conditionally independent and identically distributed given a setting-independent common variable.

For the two Bob settings $y_+,y_-$, a decoded table $B_m=(b_m(y_+),b_m(y_-))$ specifies the signs Bob would return on receiving message $m$. Alice may choose her outcome and message jointly using her setting, the shared seed and private randomness. Bob's local coins may be sampled in advance. The hypothesis concerns the law of $(B_0,B_1)$ after decoding. Independent random bits supplied to a decoder can yield different or dependent tables.

**Proof.** Take Alice's settings to be $X=e_x$ and $Z=e_z$, and Bob's to be $y_\pm=(\pm s,0,c)$, with $c=2p-1$ and $s=2\sqrt{p(1-p)}$. Define the observable quantities

$$
\begin{aligned}
 \mathcal{F} &= P(+,-\mid X,y_+)+P(-,-\mid X,y_-),\\
 \mathcal{G} &= P(-,-\mid Z,y_+)+P(-,-\mid Z,y_-)-P_A(-\mid Z).
\end{aligned}
$$

Write $W=(-,-)$. If both candidate tables equal $W$, Alice's sign at $X$ contributes to one of the two terms in $\mathcal{F}$ for either message. At $Z$, let $B$ be the selected table. Then $\mathcal{G}$ is the expectation of $\mathbf1_{\{A=-\}}(\mathbf1_{\{B=W\}}-\mathbf1_{\{B=(+,+)\}})$. Thus $\mathcal{F}\ge\Pr(B_0=B_1=W)$ and $\mathcal{G}\le\Pr(B_0=W\text{ or }B_1=W)$. These statements compare the model's predetermined entries across two separate measurement contexts.

Conditional on the common variable $R$, let $q_R$ be the common single-table probability of $W$ and put $q=\mathbb E q_R$. Conditional independence and Jensen's inequality give

$$\mathcal{F}\ge\mathbb E q_R^2\ge q^2,\qquad
\mathcal{G}\le2q-\mathbb E q_R^2\le2q-q^2.$$

In particular $\mathcal{G}-k\mathcal{F}\le1/(1+k)$ for every $k\ge0$, by maximizing $2q-(1+k)q^2$. At Alice setting $X$, outcome $+$ steers Bob to $y_+$ and outcome $-$ to $y_-$. Each forbidden cell in $\mathcal{F}$ therefore vanishes. At $Z$, outcome $-$ occurs with probability $1-p$ and prepares $-e_z$, giving Bob a minus with probability $(1+c)/2$ on either axis. Thus $\mathcal{G}=c(1-p)>0$, whereas $\mathcal{F}=0$ forces $q=0$ and $\mathcal{G}\le0$. $\square$

**Unequal independent proposals suffice for these four contexts.** For each $x\in\{X,Z\}$, independently prepare a shared triple $(a_x,b_{x,+},b_{x,-})$ before the settings arrive. Draw $a_x$ with Alice's Born marginal and, given $a_x$, draw the two Bob entries independently from their respective Born conditionals. Alice outputs $a_x$ and sends the index of the triple for her setting. Bob reads the requested entry. This reproduces each joint row exactly. The two tables assign $W$ probabilities $0$ and $p(1-p)$, respectively. Each pattern $(b_+,b_-)$ even admits a strict hemispherical realization with normal proportional to $b_+y_++b_-y_-$, since $|y_+\cdot y_-|<1$. A shared fair permutation of the two slots, with Alice adjusting the message index, makes the pair exchangeable and preserves the simulation. Exchangeability alone therefore does not imply the theorem's restriction. The obstruction is compatible with the use of unequal proposal laws in the preceding construction.

## References

1. Toner, B. F. and Bacon, D. [Communication Cost of Simulating Bell Correlations](https://doi.org/10.1103/PhysRevLett.91.187904). Phys. Rev. Lett. 91, 187904 (2003).
2. Gisin, N. [Bell inequalities: many questions, a few answers](https://arxiv.org/abs/quant-ph/0702021v2). arXiv:quant-ph/0702021v2 (2007), §III.C, question 1.
3. Renner, M. J. and Quintino, M. T. [The minimal communication cost for simulating entangled qubits](https://doi.org/10.22331/q-2023-10-24-1149). Quantum 7, 1149 (2023).
4. Sidajaya, P., Lim, A. D., Yu, B. and Scarani, V. [Neural network approach to the simulation of entangled states with one bit of communication](https://doi.org/10.22331/q-2023-10-24-1150). Quantum 7, 1150 (2023).
5. PC-283 project. [PC-283 one-bit simulation certificate, original $p\ge 0.660$ edition](https://github.com/eprnn/one-bit-qubit-simulation/tree/560b59755ac4141589e98e7ae7c3bffb888ce98a). Archived source and proofs.
6. Artstein, Z. [Distributions of random sets and random selections](https://doi.org/10.1007/BF02762891). Israel J. Math. 46, 313–324 (1983).
7. Strassen, V. [The existence of probability measures with given marginals](https://doi.org/10.1214/aoms/1177700153). Ann. Math. Statist. 36, 423–439 (1965).
8. Tang, Z., Wang, X. and Bai, G. [Finite Nonsignalling Resources Suffice to Simulate Entangled Qubits](https://arxiv.org/abs/2610.32319v1). arXiv:2610.32319v1 (2026).
9. Degorre, J., Laplante, S. and Roland, J. [Simulating quantum correlations as a distributed sampling problem](https://doi.org/10.1103/PhysRevA.72.062314). Phys. Rev. A 72, 062314 (2005).
10. Brassard, G., Cleve, R. and Tapp, A. [Cost of Exactly Simulating Quantum Entanglement with Classical Communication](https://doi.org/10.1103/PhysRevLett.83.1874). Phys. Rev. Lett. 83, 1874–1877 (1999).
11. Regev, O. and Toner, B. [Simulating Quantum Correlations with Finite Communication](https://doi.org/10.1137/080723909). SIAM J. Comput. 39, 1562–1580 (2009).
12. Renner, M. J., Tavakoli, A. and Quintino, M. T. [Classical Cost of Transmitting a Qubit](https://doi.org/10.1103/PhysRevLett.130.120801). Phys. Rev. Lett. 130, 120801 (2023).
13. Cerf, N. J., Gisin, N., Massar, S. and Popescu, S. [Simulating Maximal Quantum Entanglement without Communication](https://doi.org/10.1103/PhysRevLett.94.220403). Phys. Rev. Lett. 94, 220403 (2005).
14. Brunner, N., Gisin, N. and Scarani, V. [Entanglement and non-locality are different resources](https://doi.org/10.1088/1367-2630/7/1/088). New J. Phys. 7, 88 (2005).
15. PC-283 project. [PC-283 proof edition $p\ge 0.630$](https://github.com/eprnn/one-bit-qubit-simulation/releases/tag/pc283-p0630-v1). Signed tag `pc283-p0630-v1` (2026).
