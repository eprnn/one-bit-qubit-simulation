# Two exact flow certificates for an angular cell

**Validated as a sufficient test.** Let each band be partitioned into positive exact fractions Δᵢ summing to one. For a cut A let xᵣ=μᵣ(A), and let z be the canonical prefix with Σᵢ∈ᵣ Δᵢzᵢ=xᵣ. Every band profile consists of ones, at most one fractional entry, then zeros. Set y=1−z. Assume a unit-mass exchangeable law with no same-band pairs and conditionally independent samples with the designated band measures. Expand each unordered band-pair weight to aᵢⱼ=wᵣₛΔᵢΔⱼ once per unordered cell pair. Then mᵢ=Σⱼaᵢⱼ and Σᵢ<ⱼ aᵢⱼ=1.

The hypotheses about the target are the uniform bounds

    F(A) ≥ Σ(qᵢ−sᵢ)zᵢ,        F(A) ≥ 1−Σ(qᵢ+dᵢ)yᵢ.

For the second, the frozen construction uses the center lower polygon Lᵣ(x)=Σqᵢzᵢ below the center minimum at x and touching the exact center band mass at x=1. Hence at the center F₀(Aᶜ∩Bᵣ)≤Σ qᵢyᵢ. The uniform density displacement at most εᵣ adds εᵣ(1−xᵣ), giving raw complement debt dᵢ=εᵣΔᵢ. Global target normalization supplies the leading one. The y profile is reverse-prefix and uses the same q indices. The hub-flow construction's residual-corrected demands and post-reservation capacities are separate quantities. For the first bound, s must be the previously justified lower-envelope debt for the applicable mode across the entire cell.

## Face reduction and interpolation

Choose l<h in one band. Every canonical profile satisfies z_h=0 or z_l=1. On the first face the lower Hall difference is at least

    P(z)=Σ(qᵢ−sᵢ)zᵢ−Σᵢ<ⱼ aᵢⱼzᵢzⱼ.

On the second face y_l=0. Substituting z=1−y into Q(A×A) gives 1−Σ mᵢyᵢ+Σaᵢⱼyᵢyⱼ. Therefore the difference is at least

    R(y)=Σ(mᵢ−qᵢ−dᵢ)yᵢ−Σᵢ<ⱼ aᵢⱼyᵢyⱼ.

In either face round the optional fractional entry in each band to one with probability equal to its value. Round different bands independently. This preserves prefix or reverse-prefix order, the fixed zero, each unary mean and every product appearing in the objective. Binary nonnegativity on the respective face implies fractional nonnegativity by expectation. Same-band pair terms would invalidate this rounding argument in general, including a product of an entry with itself. Testing the lower Hall inequality for all A also gives the upper inequality by complementation.

Choose adjacent l,h if possible: moving h down to l+1 only shrinks the first face, while keeping the second. Distinct indices matter. If a single pivot is fractional, selecting the first inequality at one rounded endpoint and the second at the other need not bound the same inequality at the original profile. Likewise, a negative optimum rejects this proof test and need not be a physical counterexample.

## Exact binary network

For either polynomial let αᵢ be an exact rational lower bound on its unary coefficient. Orient every unordered edge i→j arbitrarily, put capacity aᵢⱼ on it, and set bᵢ=αᵢ−Σ_{i→j}aᵢⱼ. For a selected (source-side) node this arc contributes aᵢⱼuᵢ(1−uⱼ). Add i→sink of capacity bᵢ for bᵢ>0 and source→i of capacity −bᵢ for bᵢ<0. Cut capacity equals the lower-bounded polynomial plus T=Σ(−bᵢ)₊. Add directed implications higher→lower for prefix cuts and lower→higher for reverse-prefix cuts. Force the specified zero with node→sink. Capacity strictly greater than T suffices on every hard arc, because the all-zero cut has capacity T. Exact feasible flow of value T, equivalently saturation of all source arcs plus node conservation and edge capacities, proves the minimum is T. For T=0 the zero flow suffices. Forced zeros can instead be eliminated with their implied zeros before building the graph; keep the original complement coefficients mᵢ when doing so.

Use the same exact aᵢⱼ in mᵢ and the quadratic, and use lower(qᵢ−sᵢ) on the first face and lower(mᵢ−qᵢ−dᵢ) on the second. Algebraically exact equalities, especially zero-slope or fully saturated incidence pieces, should be implemented as exact rationals whenever proved by the source formulas. An interval merely containing zero does not authorize replacing a negative lower endpoint by zero. A conservative negative rounding can prevent certification of a genuine equality. The empty endpoint objective and the complement constant cancel identically by normalization; introducing an approximate constant there would likewise defeat a zero-margin test. This review validates the proof and witness specification, without asserting feasibility for any candidate angular cell.
