### Problem

[PC-283 · One-bit simulation of projective measurements on entangled qubit pairs](https://openrsi.foundation/openrsi-physics/#commons/p/PC-283)

### Result

For the known pure two-qubit state $\sqrt p\,|00\rangle+\sqrt{1-p}\,|11\rangle$ with $1/2<p\le1099/2000$, no one-bit protocol choosing between two ordinary centered hemisphere responses can reproduce all joint Born probabilities for every pair of local binary projective measurements. Bob’s signed normals can have any joint distribution fixed before the inputs, and Alice can randomize her bit and outcome. The maximally entangled state $p=1/2$ is outside the theorem: there the protocol of Toner and Bacon, which has this form, succeeds.

### Claim

negative result

### Checker verdict

The registered checker expects a finite separating witness against the unrestricted one-bit model. Here a continuum inequality excludes a restricted class. We request expert proof review. For comparison, the following verdict was recorded on a different submission in issue #35, when the expected witness file was absent. [Earlier checker run](https://github.com/OpenRSI-Foundation/physics-commons/issues/35#issuecomment-7355497845)

```json
{"valid": false, "level": "A", "milestone": "L0", "score": 0, "improves_record": false}
```

The packaged endpoint replay certifies a positive exact scalar margin of 16941648079285039792999187/375000000000000000000000000000. No Commons checker milestone is claimed.

### Materials

[Written proof, exact checker, frozen inputs and scope figure](https://github.com/eprnn/one-bit-qubit-simulation/releases/tag/pc283-centered-hemispheres-v1)

### Sources used

- The proof and endpoint certificate are included in the [versioned package](https://github.com/eprnn/one-bit-qubit-simulation/releases/tag/pc283-centered-hemispheres-v1).
- At maximal entanglement one classical bit suffices. [Toner and Bacon](https://arxiv.org/abs/quant-ph/0304076)
- Renner and Quintino describe the partially entangled simulation problem and their sufficient one-bit range. [Quantum 7, 1149](https://doi.org/10.22331/q-2023-10-24-1149)

### Tools used

Erno Pirinen directed the investigation. Anthropic Claude Fable 5.2 and Google Gemini 4 Neon developed the original perpendicular-setting obstruction. Neon developed the preceding counting argument and independently audited the final endpoint. OpenAI GPT-6.2 Astra integrated the angular and counting arguments with Codex research assistance on the variational certificate. Anthropic Claude Opus 5.5 reviewed earlier versions of the angular method and read the released written proof end to end. Verification uses standard-library Python integer and rational arithmetic.

### Contributors

Erno Pirinen | Independent researcher | | eprnn | solver

### Notes

The theorem excludes **only** one-bit protocols whose two Bob response tables are ordinary centered odd hemispheres $y \mapsto \operatorname{sgn}(w \cdot y)$ on $0 < c \le 99/1000$ — it does **not** cover non-hemisphere odd $\pm 1$ response tables (such as 1-flip/multi-crossing, banded, or general measurable Bob decoders), the Bell point $c = 0$, biases $c > 99/1000$ ($p > 1099/2000$), or general POVM/multi-bit protocols.

Here c = 2p − 1. The endpoint margin is a proof quantity. Positivity at the closed upper endpoint suffices because the certified scalar lower bound decreases over the interval. Neon reproduced the primary calculation, independently recomputed the scalar margin, and checked a sample of the three-dimensional budgets. The written proof supplies the continuum steps. The release includes no theorem-specific Lean proof. The unrestricted one-bit question remains open. [Earlier PC-283 thread](https://github.com/OpenRSI-Foundation/physics-commons/issues/35) · [Six-setting protocols](https://github.com/OpenRSI-Foundation/physics-commons/issues/206)

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0, and that the linked code may be reused under its own license.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
