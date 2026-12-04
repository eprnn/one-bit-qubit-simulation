# Limits of hemisphere responses in one-bit simulation of entangled qubit pairs

Erno Pirinen, 5 December 2026. Preprint, not peer reviewed. [Paper](pc283-hemisphere-responses-v2.pdf) · [Editable source](pc283-hemisphere-responses-v2.tar.gz) · [Version 1](../pc283-hemisphere-responses-v1/README.md)

Version 2 changes only the title-page byline and date/status line. The mathematical results are unchanged.

Let `p` denote the larger squared Schmidt coefficient of a known pure two-qubit state. A single bit selecting between two centered hemisphere responses cannot reproduce all binary projective measurements on both qubits when `1/2 < p ≤ 1099/2000`. The two offered directions may have an arbitrary correlated, singular, or asymmetric pre-input law. Alice may randomize jointly over her outcome and the bit, and Bob may use arbitrary measurable choices at ties. The cited earlier construction covers `63/100 ≤ p ≤ 1` for the centered response class. The cited results leave `1099/2000 < p < 63/100` without a full centered-response classification. The unrestricted one-bit problem remains open.

Two separate positive results fix one party’s measurement menu.

- With Alice restricted to six specified axes in the Schmidt frame, one bit suffices for every known pure two-qubit state and every binary projective Bob measurement. Worst-case cost on those menus is one bit for entangled states and zero at the product endpoint.
- With Bob restricted to six fixed icosahedral projective axes, one bit suffices for every known two-qubit density operator and every finite-outcome Alice POVM.

The [finite control](pc283-hemisphere-7x15-v1.tar.gz) reproduces 420 joint Born cells on a fixed seven-by-fifteen menu at `p = 121/221`, using 204 strict hemisphere pairs. It has a separate exact rational Python replay. This finite witness and the all-settings centered-response exclusion apply to different measurement domains.

## Evidence and reproduction

The manuscript’s written proof and [directed numerical certificate](https://github.com/eprnn/one-bit-qubit-simulation/releases/tag/pc283-centered-hemispheres-v1) establish the centered-response exclusion. The [corrected finite-setting certificates](https://github.com/eprnn/one-bit-qubit-simulation/releases/tag/pc283-finite-settings-v2) verify the two six-axis constructions with their stated analytic reductions. The Commons’ AI-checked status applies to the earlier centered-hemisphere result. [Physics Commons decision](https://github.com/OpenRSI-Foundation/physics-commons/issues/207#issuecomment-7422283563)

The [Lean companion](pc283-hemisphere-lean-v1.tar.gz) maps four specified proof statements to 20 declarations. It covers the aberration and unit-norm identities, the southern-pair null event and northern-pair bound under the stated selected-law and height-law assumptions, an integrated polar inequality with explicit inputs, and exact scalar positivity. The physical inverse, spherical normalization and weighted angular estimates use written arguments and separate checks. The two finite-setting protocols and the independent finite control have their own certificates. The companion identifies every formal hypothesis and provides strict replay instructions.

Verify the four release files with `sha256sum -c SHA256SUMS`. To reproduce the manuscript, extract the source archive, enter its `pc283-hemisphere-responses-v2` directory and follow the included README. The source build uses Tectonic 0.17.0 and `SOURCE_DATE_EPOCH=1796385600`.

The manuscript and companions identify the actual human and AI contributions and credit Schuture's Commons review of the Bell-endpoint correction. Original source code is under Apache 2.0. Original manuscript, documentation, figures and generated evidence are under CC BY 4.0. Earlier contributions and third-party material retain their existing terms.

## Research collaboration

If a result here strikes you as worth pursuing, I’d welcome an independent check, a reference I should know about, or a collaboration to develop it for a peer-reviewed journal. Please tell me which paper you read and what caught your attention.

[Contact Erno](https://ernopirinen.com/contact/)
