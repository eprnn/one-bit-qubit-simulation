# Proof of the one-bit simulation interval

**Theorem.** Let $p\in[39/50,1]$ be fixed and known to Alice and Bob. For the state
$\lvert\psi_p\rangle=\sqrt p\lvert00\rangle+\sqrt{1-p}\lvert11\rangle$,
there is a shared-randomness protocol with one bit from Alice to Bob per trial that returns exactly the joint Born probabilities for every pair of local binary projective measurements. The subrange $p\ge163/200$ has a purely analytic proof. For a general pure two-qubit state with these Schmidt coefficients, the parties transform their measurement directions into its Schmidt bases.

## 1. The target distribution and outputs

Let $U$ be uniform probability measure on $S^2$, put $c=2p-1$, $s=\sqrt{1-c^2}$, $T=\operatorname{diag}(s,-s,1)$, and let $z=(0,0,1)$. Write $t=\lambda_z$ for $\lambda\in S^2$ and $a_+=\max(a,0)$ for a real number $a$. The product endpoint $c=1$ can be sampled locally, so below take $c<1$.

Given Alice's direction $x\in S^2$, the probability of her outcome $\alpha=\pm1$ is $p_\alpha=(1+\alpha c x_z)/2$. The conditional pure state of Bob has unit Bloch vector $v_\alpha$ with
$$
p_\alpha v_\alpha=(cz+\alpha Tx)/2.
$$
This follows by expanding the Schmidt state's density matrix in the Pauli basis and tracing out Alice after her projector $(I+\alpha x\cdot\sigma)/2$.

Following Renner and Quintino's Protocol 0, define
$$
g_{x,\alpha}(\lambda)=4p_\alpha(v_\alpha\cdot\lambda)_+,\qquad
f_x(\lambda)=g_{x,+}(\lambda)+g_{x,-}(\lambda)
           =2\left[ct+\max(c|t|,|x\cdot T\lambda|)\right].
$$
The last identity uses $(u+v)_++(u-v)_+=u+\max(|u|,|v|)$. Each $g_{x,\alpha}$ has integral $p_\alpha$ under $U$, since for a fixed unit vector the scalar product with a uniform direction is uniform on $[-1,1]$. Once both parties share a vector $\lambda$ with law $f_x\,dU$, Alice samples $\alpha$ with probabilities $g_{x,\alpha}(\lambda)/f_x(\lambda)$ and Bob outputs $\beta=\operatorname{sgn}(y\cdot\lambda)$ for his direction $y$. Values on zero-density sets can be arbitrary.

Conditioned on $\alpha$, the density is $4(v_\alpha\cdot\lambda)_+$. For a unit vector $v$,
$$
4\int (v\cdot\lambda)_+\operatorname{sgn}(y\cdot\lambda)\,dU
=2\int (v\cdot\lambda)\operatorname{sgn}(y\cdot\lambda)\,dU
=v\cdot y.
$$
The even part cancels by antipodal symmetry and $\int \lambda\,\operatorname{sgn}(y\cdot\lambda)\,dU=y/2$ by rotational symmetry. This gives Bob's Born probabilities conditioned on $\alpha$ and therefore the full joint probabilities. For a degenerate measurement, the party may run the protocol with an arbitrary binary projective direction and then overwrite their own outcome with the deterministic value. The other party’s marginal is independent of that direction.

## 2. Two proposed directions and their selection inequalities

Define the fixed north-hemisphere density $b=4t_+$, of integral one. For each Alice setting the residual $r_x=f_x-cb$, its common envelope $E=\sup_x r_x$, and their difference $D_x=E-r_x$ are
$$
\begin{aligned}
r_x(\lambda)&=2\bigl(|x\cdot T\lambda|-c|t|\bigr)_+,\\
B(\lambda)&=|T\lambda|=\sqrt{s^2+c^2t^2},\\
E(\lambda)&=2\bigl(B(\lambda)-c|t|\bigr),\\
D_x(\lambda)&=E(\lambda)-r_x(\lambda).
\end{aligned}
$$
In the envelope, $B(\lambda)\ge c|t|$ and equality in the maximization of $|x\cdot T\lambda|$ holds for $x=T\lambda/B(\lambda)$. All three functions are nonnegative, and the residual, envelope and difference are even under $\lambda\mapsto-\lambda$. Their integrals are $1-c$, $1+\epsilon$, and $c+\epsilon$, respectively, where direct integration over $|t|$ gives
$$
\epsilon(c)=-c+\frac{1-c^2}{c}\operatorname{atanh}c.
$$

When $\epsilon\le0$, the published rejection construction immediately samples $f_x\,dU$ with one index bit. Draw one vector with density $E/(1+\epsilon)$ and another independently with density $b$. Choose the first with probability $(1+\epsilon)r_x/E$ and the second otherwise. The selected contributions are $r_x\,dU$ and $cb\,dU$. This proof uses only $\int E\le1$ and $r_x\le E$. [Renner and Quintino, Appendix D](https://arxiv.org/html/2207.12457v2#A4)

For $\epsilon>0$, use fixed independent proposal laws $\mu$ and $\nu$ of densities $E-\epsilon b$ and $b$ with respect to $U$. The first integrates to one. Its nonnegativity follows whenever
$$
2(1-c)-4\epsilon\ge0.
$$
Indeed, on $t\ge0$ the envelope $2(\sqrt{s^2+c^2t^2}-ct)$ decreases in $t$, and $b\le4$. On the south hemisphere the subtraction vanishes.

For each fixed $x$, let $F_x$ be the target probability law with density $f_x$. Write $r_x(A)=\int_A r_x\,dU$ and use the same convention for $D_x$. With $v=\nu(A)$ for a Borel set $A$, substitution of $F_x(A)=cv+r_x(A)$ and $D_x(S^2)=c+\epsilon$ gives
$$
F_x(A)-\mu(A)\nu(A)
=(1-v)r_x(A)+vD_x(A^{\mathrm c})-\epsilon v(1-v).
$$
For $v=0$ or $v=1$, the right side is nonnegative. For $0<v<1$, divide by $v(1-v)$. Thus it is sufficient that
$$
\frac{r_x(A)}v + \frac{D_x(A^{\mathrm c})}{1-v}\ \ge\ \epsilon
\quad\text{for all }x,A.
\tag{1}
$$
By complements, the lower inequality $F_x(A)\ge\mu(A)\nu(A)$ also gives $F_x(A)\le 1-\mu(A^{\mathrm c})\nu(A^{\mathrm c})$. These two inequalities characterize the possible laws of one selected vector from the shared pair, as proved next.

## 3. Exact selection and joint measurability

Let $Q=\mu\otimes\nu$ and view a proposed pair as $q=(\lambda_1,\lambda_2)\in S^2\times S^2$. If an output is one of its coordinates, the probability of output in $A$ is at least $Q(A\times A)$ and at most $1-Q(A^{\mathrm c}\times A^{\mathrm c})$. Conversely, suppose the inequalities hold for a target law $F$ and every Borel $A$.

Take a finite Borel partition of $S^2$ into cells of diameter at most $\delta$. For each ordered cell pair $(i,j)$, put the supply $Q(C_i\times C_j)$ at a source vertex that can route to either output cell $i$ or $j$. Assign the output demands $F(C_k)$. The finite max-flow min-cut theorem yields a routing meeting all demands because the demand in a union of cells is at most the total supply incident to that union. That cut condition is precisely the upper inequality applied to the union. Total supply and demand are both one. Lift this routing to a law of $(q,w)$ by using the conditional pair law within each routed source cell pair and the conditional target law within its chosen output cell. Cells of zero supply or demand need no conditional sample. This coupling has exact marginals $Q$ and $F$, and $\min_i d(w,\lambda_i)\le\delta$.

Take partitions with $\delta\to0$. The triple space is compact, so a sequence of the lifted couplings has a weakly convergent subsequence. Marginals persist in the weak limit, and the expectation of the continuous function $\min_i d(w,\lambda_i)$ tends to zero. Consequently the limit coupling has $w=\lambda_1$ or $w=\lambda_2$ almost surely.

For fixed $p$, the laws $F_x$ vary weakly continuously in $x$ because $f_x$ is bounded and jointly continuous. The feasible couplings $\pi_x$ have nonempty compact fibers and a closed graph in $S^2$ times the compact metrizable space of probability measures on the triple space. Closedness follows from weak continuity of the marginals and the closed support relation. A jointly Borel choice $x\mapsto\pi_x$ can be obtained directly. At stage $n$ choose the first ball in a countable dense list of closed balls of radius $2^{-n}$ whose intersection with the previous choices meets the fiber. For each fixed finite history, feasible $x$ form a compact projection of the closed graph intersected with finitely many closed balls. Thus each stage is Borel. The nested nonempty compact intersections have diameters tending to zero, and their limit defines a Borel map.

To implement a jointly Borel conditional decision, take nested finite Borel partitions of the candidate-pair space generating its Borel sets. At a cell $C$ containing $q$, use the probability
$$
\frac{\pi_x\{(q',w):q'\in C,\ w=\lambda_1'\}}{Q(C)}
$$
with zero assigned to null cells. Each such function of $(x,q)$ is Borel. For each fixed $x$, martingale convergence gives a $Q$-almost sure limit to the conditional probability of choosing the first coordinate, counting ties as first. A jointly Borel limsup implements the same conditional probability. Alice uses that probability and an independent uniform draw to choose the first coordinate, otherwise the second. She sends its index as one bit. This proof allows continuous shared randomness and proves existence of a measurable selector without an efficiency bound. [Tang, Wang and Bai, §S2.3 for the general random-selection criterion](https://arxiv.org/html/2610.32319v1#S2.SS3)

## 4. Analytic bound for $p\ge 163/200$

For $0<v<1$, the left side of (1) is at least
$$
\int \min\left(\frac{r_x}{v},\frac{D_x}{1-v}\right)dU.
$$
Change variables to $u=T\lambda/B$. The spherical Jacobian is $d\Omega_u=s^2 d\Omega_\lambda/B^3$, from the action of $T$ on oriented area followed by radial projection. Accordingly
$$
B\,dU(\lambda)=\frac{B^4}{s^2}\,dU(u)\ \ge\ s^2\,dU(u).
$$
Let $a=|x\cdot u|$, uniform on $[0,1]$ under $U(u)$. Restrict the integral to $a\ge c$. There $r_x/(2B)=a-c|u_z|\ge a-c$ and $D_x/(2B)=1-a$. It follows that
$$
\begin{aligned}
\int \min\left(\frac{r_x}{v},\frac{D_x}{1-v}\right)dU
&\ge 2s^2\int_c^1\min\left(\frac{a-c}{v},\frac{1-a}{1-v}\right)da\\
&=s^2(1-c)^2.
\end{aligned}
$$
The two affine pieces meet at $a=c+v(1-c)$, with height $1-c$ and base length $1-c$. The bound is uniform in $x$ and $v$.

At $c_*=63/100$, the analytic Hall margin $(1-c_*^2)(1-c_*)^2-\epsilon(c_*)$ exceeds 0.0028055, and the lower bound on north proposal density is positive. Both comparisons follow by upper bounding $\operatorname{atanh}(c_*)$ by the sum of its first 48 terms plus $c_*^{97}/[97(1-c_*^2)]$.

~~~python
from fractions import Fraction as Q

c = Q(63, 100)
s2 = 1 - c*c
atanh_upper = sum(c**(2*j+1) / (2*j+1) for j in range(48))
atanh_upper += c**97 / (97*s2)
eps_upper = -c + s2*atanh_upper/c
assert s2*(1-c)**2 - eps_upper > Q(28055, 10**7)
assert 2*(1-c) - 4*eps_upper > 0
~~~

For $c\in[c_*,1)$, $\operatorname{atanh}c\ge c$ gives
$$
\epsilon'(c)=-(1+c^{-2})\operatorname{atanh}c+c^{-1}-1\le-1-c.
$$
The derivative of $(1-c^2)(1-c)^2$ is $-2(1-c)^2(1+2c)>-1$ on this interval, using $2(1-c_*)^2\cdot3<1$. Thus the Hall margin increases and $2(1-c)-4\epsilon(c)$ increases. The positive-surplus proposal remains valid while $\epsilon>0$. For $\epsilon\le0$ the rejection construction in §2 applies. This proves the analytic range.

## 5. Interval certificate for $39/50\le p\le 413/500$

For every $0<v<1$ the left side of (1) is at least
$$
J(x,c,v)=\int\min\left(\frac{r_x}{v},\frac{D_x}{1-v}\right)dU.
$$
Both integrands in the minimum are antipodally even. For the north integral, rotate azimuth around $z$ and use $x\mapsto-x$ to reduce Alice’s polar angle to $\theta\in[0,\pi/2]$. Put $t=\cos\eta$ and use $\phi\mapsto2\pi-\phi$ to take $\phi\in[0,\pi]$. Absorb the transverse reflection in $T$ into the azimuth convention. Then
$$
d=\cos\theta\cos\eta+s\sin\theta\sin\eta\cos\phi,
\qquad r=2(|d|-ct)_+,\qquad D=E-r.
$$
It follows that
$$
J(x,c,v)=\frac1\pi
  \int_0^{\pi/2}\int_0^\pi \min(r/v,D/(1-v))\sin\eta\,d\phi\,d\eta.
$$
The factor $1/\pi$ includes both antipodal and azimuthal symmetry. The certificate minimizes over $\theta,c,v$ and integrates only in $\eta,\phi$.

The verifier uses 96 equal polar bins in $\theta$, 96 equal latitude bins in $\eta$, 192 equal azimuthal bins in $\phi$, and 32 equal bins in the scalar cut mass. The log names the scalar bin variable `w`. The proof uses $v$, and every bin in $[0,1]$ is covered. For a bin $v\in[j/n,(j+1)/n]$ with $n=32$, the denominator upper bounds are $(j+1)/n$ and $(n-j)/n$. They are strictly positive in every bin, and the proof applies these box bounds only to $0<v<1$. The endpoints were proved in §2.

- Cosine decreases on the angle domains and sine increases on $[0,\pi/2]$. The code encloses their endpoint values with 160-bit Arb balls, outward-rounds to multiples of $10^{-9}$, and combines enclosing extrema with signed fixed-point products. This yields lower and upper bounds on $d$, $|d|$, $ct$, and then $r$.
- The envelope $E=2(\sqrt{1-c^2+c^2t^2}-ct)$ decreases in both $t\in[0,1]$ and $c\in(0,1)$. For $t$, use $ct\le B$ in the derivative. For $c$, the square-root term is nonincreasing and $-ct$ is also nonincreasing. The envelope minimum is at the largest $t$ and largest $c$ of the box. The program encloses this endpoint from below to get $E_{\rm lo}$, so $D\ge D_{\rm lo}=\max(0,E_{\rm lo}-r_{\rm hi})$.
- The box integrand is bounded below by the minimum of $nr_{\rm lo}/(j+1)$ and $nD_{\rm lo}/(n-j)$, both rounded down. The latitude weight is bounded below by the outward-rounded difference of endpoint cosines. The exact azimuth weight, with the normalization above, is $1/192$.
- The program sums the weighted bounds for each polar and cut bin, then takes their minimum on a $c$ band. Each signed trigonometric product has factors of magnitude at most $10^9$ and is within the signed 64-bit range. The lower integrand bounds before cut scaling are at most $2\cdot10^9$, and the code guards their row sums against overflow. The final weighted sum uses Python integers.
- The maximal $\epsilon$ is at the lower end of each $c$ band by the derivative in §4. The smallest value of the north density bound $2(1-c)-4\epsilon(c)$ is also at the lower end, since its derivative is positive. Both comparisons use outward enclosures.

The required replay command is

~~~sh
python -B weighted_range.py --require-all
~~~

It checks 23 closed rational bands of width $1/250$ covering $[14/25,163/250]$ with shared endpoints. It exits unsuccessfully if the strict margin is unproved for a band, if a density condition fails, or if coverage is incomplete. The smallest certified $J-\epsilon$ exceeds $0.1133$ and the north proposal density is uniformly greater than $0.0173$. Full rational bounds and Arb enclosures are in the [saved output](weighted_range-full.txt). This interval corresponds to $p\in[39/50,413/500]$, which overlaps the analytic result of §4 and completes the theorem.

## Prior work

The directional representation, envelope, posterior output rule and original continuum sufficient threshold come from Renner and Quintino. Their §7 formulates the general two-direction selection problem. Degorre, Laplante and Roland's choice method already compares two shared candidates for maximally entangled qubits. Tang, Wang and Bai reuse the same positive-part residual in the maximal local decomposition and cite the Strassen–Artstein criterion for a random candidate list. Their construction coordinates a larger list using nonsignalling PR boxes. The present proof uses the fixed pair of densities in §2 and the uniform Hall bounds in §§4–5 for the classical one-bit model. [Renner and Quintino, Protocol 0 and Appendix D](https://arxiv.org/html/2207.12457v2) · [Degorre, Laplante and Roland, Theorems 6 and 10](https://arxiv.org/html/quant-ph/0507120) · [Tang, Wang and Bai, Eq. (7), §S2.3 and Theorem 1](https://arxiv.org/html/2610.32319v1)
