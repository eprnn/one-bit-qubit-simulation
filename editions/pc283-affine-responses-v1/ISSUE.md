### Problem

[PC-283 · One-bit simulation of projective measurements on entangled qubit pairs](https://openrsi.foundation/openrsi-physics/#commons/p/PC-283)

### Result

For the state √p |00⟩ + √(1−p) |11⟩, write c = 2p−1. There exists c₁ > 0 such that, for every 0 < c ≤ c₁, choosing between two affine sign responses for Bob cannot reproduce all joint Born probabilities for all pairs of local binary projective measurements with one classical bit from Alice to Bob. The result permits arbitrary jointly drawn thresholds, arbitrary measurable rules on ties, and randomized Alice routing.

### Claim

negative result

### Checker verdict

The registered checker tests a finite separating witness for unrestricted one-bit protocols. This submission gives a written continuum proof for a restricted class of responses. We request expert proof review. There is no checker verdict for this theorem.

### Materials

[Versioned proof and contribution record](https://github.com/eprnn/one-bit-qubit-simulation/releases/tag/pc283-affine-responses-v1)

### Sources used

- [Sidajaya, Lim, Yu and Scarani, *Quantum* 7, 1150 (2023), §2.2.2](https://doi.org/10.22331/q-2023-10-24-1150) gives the fitted response functions and describes the approximation.
- [Centred-hemisphere result and proof](https://github.com/eprnn/one-bit-qubit-simulation/releases/tag/pc283-centered-hemispheres-v1).
- [Toner and Bacon, The Communication Cost of Simulating Bell Correlations](https://arxiv.org/abs/quant-ph/0304076), for the maximally entangled endpoint.
- The signed package contains the steering lemma and the references for the hemispherical transform.

### Tools used

Erno Pirinen directed the investigation. Anthropic Claude Fable 5.2 derived the pair restriction and the mean-offset bound, proposed the single-row kernel with its numerical profile, and suggested the thin-band argument. OpenAI GPT-6.2 Astra wrote the proofs, derived the closed-form inverse and the subharmonic comparison, and established the uniform thin-band contradiction. Astra used native Codex assistants to check geometric estimates, arithmetic and the transfer of the proofs into the public edition. Anthropic Claude Opus 5.5 independently rederived the pair restriction and read all four proof documents. Google Gemini 4 Neon independently derived the kernel and reviewed the written pair and mean-offset estimates. Neon read the complete public proof end to end and wrote none of it. Fable also reviewed the single-row domination and final exclusion. These are written mathematical proofs, with arithmetic spot checks. The affine theorem has no Lean formalization.

### Contributors

Erno Pirinen | Independent researcher | | eprnn | solver

### Notes

The approximate semianalytical models fitted by Sidajaya, Lim, Yu and Scarani use two affine Bob responses, so that form cannot give an exact simulation for 0 < c ≤ c₁. [Sidajaya, Lim, Yu and Scarani, *Quantum* 7, 1150 (2023), §2.2.2](https://doi.org/10.22331/q-2023-10-24-1150)

The proof gives existence of c₁ without a numerical value. At the Bell endpoint c = 0 an exact one-bit protocol exists. Whether one bit suffices for arbitrary Bob response tables at every partially entangled state remains open. The earlier centred result gives an explicit interval for thresholds fixed at zero. Its numerical endpoint does not carry over to the affine theorem. [Centred-hemisphere submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/207)

### Confirmation

- [ ] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [ ] I agree that the text of this issue is published under CC BY 4.0, and that the linked code may be reused under its own license.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
