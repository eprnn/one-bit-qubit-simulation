# One-bit simulation of projective measurements on entangled qubit pairs

## Revised preprints · 12 December 2026

These preprints update the layout, AI contributions and verification statements. The affine paper also clarifies the proof in Section 3. Its exclusion interval is unchanged. The papers have not been peer reviewed.

**Exact one-bit simulation of local projective measurements on known pure two-qubit states** · v2.0.1

[PDF](editions/pc283-preprint-v2.0.1/paper.pdf) · [Source](editions/pc283-preprint-v2.0.1/paper-source.zip) · [Changes](editions/pc283-preprint-v2.0.1/EDITION-NOTES.md) · [GitHub release](https://github.com/eprnn/one-bit-qubit-simulation/releases/tag/pc283-preprint-v2.0.1) · [Paper page](https://ernopirinen.com/research/one-bit-qubit-simulation/) · [Zenodo](https://doi.org/10.5281/zenodo.25127682)

**An explicit near-Bell obstruction for one-bit protocols with affine responses** · v1.0.1

[PDF](editions/pc283-affine-paper-v1.0.1/pc283-affine-responses-v1.0.1.pdf) · [Source](editions/pc283-affine-paper-v1.0.1/pc283-affine-responses-v1.0.1-paper-source.zip) · [Changes](editions/pc283-affine-paper-v1.0.1/EDITION-NOTES.md) · [GitHub release](https://github.com/eprnn/one-bit-qubit-simulation/releases/tag/pc283-affine-paper-v1.0.1) · [Paper page](https://ernopirinen.com/research/pc283-affine-responses/) · [Zenodo](https://doi.org/10.5281/zenodo.25127630)

**Limits of hemisphere responses in one-bit simulation of entangled qubit pairs** · v2.0.1

[PDF](editions/pc283-hemisphere-responses-v2.0.1/paper.pdf) · [Source](editions/pc283-hemisphere-responses-v2.0.1/paper-source.zip) · [Changes](editions/pc283-hemisphere-responses-v2.0.1/EDITION-NOTES.md) · [GitHub release](https://github.com/eprnn/one-bit-qubit-simulation/releases/tag/pc283-hemisphere-responses-v2.0.1) · [Paper page](https://ernopirinen.com/research/pc283-hemisphere-responses/) · [Zenodo](https://doi.org/10.5281/zenodo.25127685)

**Local models for the lossy singlet: one-sided efficiency 5000/9057 and equal efficiencies 10000/14057** · v1.0.1

[PDF](editions/singlet-detection-paper-v1.0.1/singlet-detection.pdf) · [Source](editions/singlet-detection-paper-v1.0.1/paper-source.zip) · [Changes](editions/singlet-detection-paper-v1.0.1/EDITION-NOTES.md) · [GitHub release](https://github.com/eprnn/one-bit-qubit-simulation/releases/tag/singlet-detection-paper-v1.0.1) · [Paper page](https://ernopirinen.com/research/singlet-detection/) · [Zenodo](https://doi.org/10.5281/zenodo.25127700)

## Research and earlier materials

For a known pure two-qubit state whose larger squared Schmidt coefficient is **p ≥ 63/100**, shared randomness and at most one classical bit from Alice to Bob suffice to reproduce the joint Born probabilities for every pair of local binary projective measurements. The new lower band uses a correlated pair of proposed directions. This sufficient condition leaves the interval 1/2 < p < 63/100 open in this work.

The [3 December 2026 proof companion](editions/pc283-p0630/README.md) contains the proof, source and replay records. From this checkout, run `python3 -B editions/pc283-p0630/review.py` to check the compact evidence. The [signed edition and witness archives](https://github.com/eprnn/one-bit-qubit-simulation/releases/tag/pc283-p0630-v1) support a complete numerical replay. The edition applies Apache License 2.0 to original code and CC BY 4.0 to original proof, documentation and results, with the enclosed credits and third-party notices.

[Preprint, version 2](https://github.com/eprnn/one-bit-qubit-simulation/releases/tag/pc283-preprint-v2) · [Zenodo](https://doi.org/10.5281/zenodo.24780708)

## Hemisphere response limits and finite-setting protocols

The [5 December 2026 manuscript, version 2](editions/pc283-hemisphere-responses-v2/README.md) ([Zenodo](https://doi.org/10.5281/zenodo.24848171)) collects the near-Bell exclusion for centered hemisphere responses, two separate finite-setting protocols, and their reproduction material. [Version 1](editions/pc283-hemisphere-responses-v1/README.md) was published on 4 December 2026.

## Local models for the lossy singlet

[Manuscript, editable sources and verification supplement](editions/singlet-detection-paper-v1/README.md) · [Zenodo](https://doi.org/10.5281/zenodo.24848061)

## Affine response limits near maximal entanglement

[Manuscript, editable sources and verification supplements](editions/pc283-affine-paper-v1/README.md) · [Zenodo](https://doi.org/10.5281/zenodo.24854489)

## Earlier edition

The account below describes the earlier p ≥ 0.66 result and includes the subsequently confirmed Gemini app attribution. The original signed account is at [commit 560b597](https://github.com/eprnn/one-bit-qubit-simulation/tree/560b59755ac4141589e98e7ae7c3bffb888ce98a).

# Exact one-bit simulation of pure two-qubit states for $p\ge 0.66$

For a known pure two-qubit state whose larger squared Schmidt coefficient is $p\ge 33/50=0.66$, Alice and Bob can reproduce the exact joint Born probabilities for every pair of local projective measurements using shared randomness and one classical bit from Alice to Bob. The parties know the state and work in its Schmidt bases. Their shared randomness is independent of the measurement settings. This is a partial result for Physics Commons problem PC-283. [Problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-283) · [Protocol and proof](original/PROOF.md)

## Proof and coverage

The protocol draws two independent shared directions from distributions that depend on the state. Alice sees both, selects a direction using her measurement setting and sends its index. The selected direction has the required law when the Hall inequalities hold for every measurable cut. The measurable selection argument and the outcome rule in §§1–3 of the original proof apply to each pair of proposal laws below. The same proof handles deterministic projective measurements and the product endpoint. [Original proof](original/PROOF.md) · [Continuum Hall and angular bounds](extensions/visible_range-README.md)

Write $c=2p-1$. The numerical certificate covers the following closed intervals.

- $p\in[0.66,0.70]$, ramp-and-plateau backups at four gains across six adjoining bands, 100 boxes. The bands meet at $53/80$, $133/200$, $67/100$, $17/25$ and $69/100$, and join the previous ramp certificate at $7/10$. [Adjoining gains, exact endpoints and normalization](extensions/ramp_gain_README.md)
- $p\in[0.70,0.73]$, ramp-and-plateau backup of gain $38/5$. The lower schedule covers $[0.70,0.71]$ in 13 boxes. Three adjoining bands cover $[0.71,0.73]$ in 21 boxes. [Ramp proof](extensions/ramp_README.md) · [Lower schedule](extensions/ramp_gap_README.md)
- $p\in[0.73,0.76]$, positive-part first proposal with a cosine backup, 30 boxes. [Positive-part proof](extensions/positivepart_README.md)
- $p\in[0.76,0.78]$, clipped north subtraction, 20 boxes. [Clipped proof](extensions/clipped_README.md)
- $p\in[0.78,0.826]$, weighted Hall bound, 23 boxes. [Original proof, §5](original/PROOF.md)

Each box uses outward bounds over its full parameter interval, every Alice setting and all cut masses. The exact rational endpoints give 207 contiguous boxes covering $c\in[8/25,163/250]$. The analytic argument in §4 covers $p\in[0.815,1]$ and overlaps the interval certificate on $[0.815,0.826]$. [Analytic continuation and arithmetic bounds](original/PROOF.md)

The protocol proves existence and allows continuous shared randomness. Finite-precision implementation and efficiency are outside its scope, as are mixed states and general POVMs. The interval $1/2<p<0.66$ remains open here. At $p=1/2$ an existing one-bit protocol applies. [Scope and prior work](original/README.md) · [Prior one-bit protocols](original/PROOF.md#prior-work)

## Reproduce the certificate

From this directory, Python's standard library suffices to check the SHA-256 manifest and read all thirteen saved stdout files. The verifier checks the number, positive status and exact endpoints of every row. For the six adjoining-gain receipts it also checks the rational normalization signs and Hall margins. The plan prints each core command, working directory, expected exit code and stdout file.

```sh
python3 -B replay.py verify
python3 -B replay.py plan core
```

For a fresh CPU replay, use CPython 3.14.10, the reference version recorded for the original weighted run. The requirements file pins python-flint 0.9.0 and NumPy 2.5.5. [Original verification log](original/log.md) · [Pinned dependencies](original/requirements.txt)

```sh
python3.14 -m venv .venv
. .venv/bin/activate
python -m pip install -r original/requirements.txt
python -B replay.py run core
```

The core replay first checks all 207 recorded rows, then requires exit status zero and byte-identical stdout for each of the thirteen certificate commands. The seven commands for the earlier $p\ge0.70$ range matched on a fresh CPU replay on 2026-12-02, taking 108.2 seconds including environment setup. A second fresh CPU replay reproduced all six adjoining-gain transcripts byte for byte in 88.6 seconds including setup. Use `python -B replay.py run gain` to replay just those six. The analytic continuation is derived in the proof, with a separate exact rational calculation at its lower endpoint. [Analytic continuation](original/PROOF.md) · [Verification log](log.md) · [Arithmetic replay output](check_output.txt)

Optional normalization, alternate-grid, and expected-failure checks are available with `python -B replay.py run controls`. Some controls deliberately leave a sufficient test unresolved and expect exit status 1.

The accompanying Lean 4.24 supplement checks the rational joins, four finite Hall reductions, signs of the proposal densities, the finite-cut identity and the analytic scalar bounds. All 34 inspected theorems use only standard Lean axioms. The outward angular enclosures are certified by Arb. The continuous jointly measurable selection and the final outcome law are established in the written proof. [Lean statements, scope and reproduction](lean/README.md)

## Credit and licenses

Erno Pirinen directed the investigation. The research used the following AI systems.

- Google Gemini 4 Neon, in the Gemini app, suggested testing two distinct shared-direction distributions for the original protocol. Google Gemini 4 Neon proposed the positive-part first law, corrected its Hall bound, and proposed the ramp-and-plateau backup with candidate gains. [Positive-part contribution](extensions/positivepart_README.md) · [Ramp contribution](extensions/ramp_README.md)
- OpenAI GPT-6.2 Sol developed the weighted and clipped certificates, implemented the positive-part and ramp certificates, and closed the gap between 0.70 and 0.71. OpenAI GPT-6.2 Astra directed the integration and reviewed the all-settings proof, parameter joins and interval bounds. The weighted, clipped and positive-part reviews checked separately derived angular enclosures. The ramp review audited the source, tested branches and replayed the certificate. [Original protocol](original/PROOF.md) · [Gap calculation](extensions/ramp_gap_README.md)
- Anthropic Claude Opus 5.5 checked the weighted Hall margin at $p=0.83$ and the raw-proposal positivity boundary near $p=0.778$. Anthropic Claude Fable 5.2 independently examined the earlier argument and tested its Hall margins on a numerical grid. Fable 5.2 also selected the gains and ran the outward-rounded checks for the six new bands. A DeepSeek V4.1 Flash literature check compared the prior exact result, numerical studies and work with nonsignalling resources. [Original attribution](original/README.md)

The directional representation, envelope and outcome rules build on Renner and Quintino's work. The original proof also discusses Degorre, Laplante and Roland's two-candidate choice method and Tang, Wang and Bai's use of the Strassen–Artstein random-selection criterion. [Prior work and references](original/PROOF.md#prior-work)

The code in this release is licensed under Apache License 2.0. The proof, documentation and results are licensed under CC BY 4.0. Both license texts and the original files are preserved under `original/`. [Code license](original/LICENSE-CODE.txt) · [Text license](original/LICENSE-TEXT.txt)
