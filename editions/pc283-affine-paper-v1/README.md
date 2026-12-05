# An explicit near-Bell obstruction for one-bit protocols with affine responses

Preprint, not peer reviewed.

For a pure two-qubit state with larger squared Schmidt coefficient p, exact simulation of all local binary projective measurements is impossible for 1/2 < p ≤ 1/2 + 2⁻¹⁹³ if one classical bit selects between two affine sign responses for Bob. The two offered tables may have an arbitrary joint law fixed before the settings, with arbitrary measurable tie rules and randomized Alice routing and outcomes. The proof compares the mass of selected normals in a small disc with the mass that a common source must offer before Alice’s setting is known. The interval is sufficient, and the constant is not optimized. At maximal entanglement a one-bit protocol exists; the unrestricted one-bit question remains open.

This paper gives an explicit endpoint for the earlier [qualitative proof](https://github.com/eprnn/one-bit-qubit-simulation/releases/tag/pc283-affine-responses-v1).

The sharpness supplement constructs one exact pure conditional row outside the affine class, with selected hemisphere mass of quadratic order in the disc radius. The existence of a common source across all settings remains open. The formal companion checks specified geometric and arithmetic statements and the final contradiction under stated analytic inputs. The continuum argument uses the written proof.

- `pc283-affine-responses-v1.pdf` is the manuscript.
- `pc283-affine-responses-supplement-v1.pdf` is the sharpness supplement.
- `pc283-affine-paper-v1.tar.gz` provides source and build instructions.
- `pc283-affine-supplements-v1.tar.gz` provides the sharpness and formal companions.

The checksum file is in the tagged tree at `editions/pc283-affine-paper-v1/SHA256SUMS`.

Erno Pirinen directed the investigation. Anthropic Claude Fable 5.2 derived the pair restriction and mean-offset estimate, proposed the kernel and thin-band argument, and checked the explicit interval. OpenAI GPT-6.2 Astra derived the closed-form inverse, subharmonic comparison, quantitative transfer and finite contradiction, integrated the manuscript with Codex assistance, and checked the Lean replay and axioms. Anthropic Claude Opus 5.5 independently derived the pair restriction, checked the qualitative proof and literature, recalculated Sections 2 and 5, compared the formal assumptions and read candidate 1 and its supplement end to end. Google Gemini 4 Neon independently derived the kernel, checked the qualitative proof and explicit interval, wrote the Lean source and statement map, and rebuilt both PDFs and the figure. DeepSeek V4.1 Flash (OpenCode Go, API model deepseek-v4.1-flash, lab version 1017, maximum reasoning effort) supplied literature leads. Opus checked the sources that could be opened. The helper contributed no mathematics. These were internal reviews.

## Research collaboration

If a result here strikes you as worth pursuing, I’d welcome an independent check, a reference I should know about, or a collaboration to develop it for a peer-reviewed journal. Please tell me which paper you read and what caught your attention.

[Contact Erno](https://ernopirinen.com/contact/)
