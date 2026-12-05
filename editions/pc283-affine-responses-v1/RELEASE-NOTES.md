# Two affine sign responses fail near maximal entanglement

For the state √p |00⟩ + √(1−p) |11⟩, write c = 2p−1. There exists c₁ > 0 such that, for every 0 < c ≤ c₁, choosing between two affine sign responses for Bob cannot reproduce all joint Born probabilities for all pairs of local binary projective measurements with one classical bit from Alice to Bob.

A shared random draw made before the measurement choices fixes Bob’s two response tables. Each table answers a direction y by the sign of u·y−τ, where u is a unit vector. The thresholds, normals and measurable tie rules may be correlated across the two tables. Alice may randomize both her outcome and the bit, using her own measurement direction and the entire shared draw.

The earlier centred-hemisphere result fixes both thresholds at zero and gives an explicit interval. Allowing nonzero thresholds enlarges the response class. The proof in this release establishes an existential near-Bell interval for that larger class. [Earlier accepted submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/207)

The proof gives existence of c₁ without a numerical value. At the Bell endpoint c = 0 an exact one-bit protocol exists. Whether one bit suffices for arbitrary Bob response tables at every partially entangled state remains open.

The approximate semianalytical models fitted by Sidajaya, Lim, Yu and Scarani use two affine Bob responses, so that form cannot give an exact simulation for 0 < c ≤ c₁. [Sidajaya, Lim, Yu and Scarani, *Quantum* 7, 1150 (2023), §2.2.2](https://doi.org/10.22331/q-2023-10-24-1150)

The evidence is a written proof with arithmetic spot checks. The affine theorem has no Lean formalization.

AI systems derived, wrote and checked the proofs under Erno Pirinen’s direction. The archive identifies each contribution. This result has not been peer reviewed.

## Research collaboration

If a result here strikes you as worth pursuing, I’d welcome an independent check, a reference I should know about, or a collaboration to develop it for a peer-reviewed journal. Please tell me which paper you read and what caught your attention.

[Contact Erno](https://ernopirinen.com/contact/)
