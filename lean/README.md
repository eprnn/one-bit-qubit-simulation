# Lean supplement for PC-283

This supplement checks exact parameter arithmetic and mathematical reductions used in §§2–4 of the PC-283 proof. The result in the accompanying materials concerns exact one-bit simulation of projective measurements on known pure two-qubit states for the larger squared Schmidt coefficient $p \ge 33/50=0.66$.

## Verification scope

| Claim | Verification |
| --- | --- |
| The 13 numerical intervals, their 207 rational rows, and the overlap with the analytic interval | Lean checks the supplied row endpoints for positive width and exact adjacency from $c=8/25$ to $163/250$, and proves the real-parameter joins and analytic overlap under $c=2p-1$. |
| Weighted, clipped, positive-part and ramp proposal laws | Lean proves finite Hall-tent reductions using the residual and proposal laws, with normalization and the corresponding tent bound as inputs. The clipped reduction uses the pointwise domination $\kappa\le(\alpha/M)\nu$. The ramp calculation checks $g(T-T^2/2)/2=1$ at the specified switch. |
| Proposal density signs | Lean checks the pointwise signs of the cosine and ramp backups, the positive-part first laws, and the clipped and weighted first laws under their scalar bounds. It also checks the analytic weighted and normalized-envelope rejection branches. Arb supplies the clipped mass bound $M\ge1$ and the numerical weighted pole bound $2(1-c)-4\epsilon\ge0$. The written proof and its certificates establish the continuous normalization roots. |
| Finite selection cuts | Lean proves the product mass available to a cut and its equivalence, for all cuts, to the complementary lower Hall bound. The paper applies max-flow min-cut. |
| Analytic scalar margin | Lean checks the exact 48-term plus tail arithmetic at $c_*=63/100$, bounds the real inverse hyperbolic tangent by that rational value, and proves both inequalities throughout $63/100\le c<1$ using the derivative bound on the envelope surplus. |
| Outward angular and cut-mass estimates | The 13 Arb/Python computations certify the strict bounds for every row of the numerical range. Lean checks the endpoints of these rows. |
| Passage to the sphere and exact simulation | The written proof supplies the sphere change of variables, continuity, weak compactness, measurable selection, and outcome sampling. |

The row lists in `PC283.lean` retain the order of the saved stdout files. The six added ramp runs cover $c\in[8/25,2/5]$, where they meet the earlier 107-row chain.

## Check

Use Lean 4.24.0 and the pinned Mathlib dependency graph. From this directory with Lean and Lake available, obtain the Mathlib cache and run the kernel check.

```sh
lake exe cache get
lake env lean PC283.lean
```

The `#print axioms` lines audit 34 named theorems. Exact comparisons use Lean's kernel reduction. The expected dependencies are `propext`, `Classical.choice`, and `Quot.sound`.
