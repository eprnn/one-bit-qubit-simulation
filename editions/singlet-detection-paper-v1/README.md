# Local models for the lossy singlet: one-sided efficiency 5000/9057 and equal efficiencies 10000/14057

When detectors miss particles, up to what detection efficiency can a local classical model still reproduce all spin measurements on a maximally entangled pair of qubits? With one perfect detector, we give a model in which the other fires with probability 5000/9057 (about 55.21%). It reproduces all six outcome probabilities, including the two in which that detector stays silent, for every pair of projective measurement axes. A single centered hemisphere response on the perfect side cannot exceed one half, even with an arbitrary shared source law. Our construction uses a second response with two changes of sign in positive latitude. Applying the role-exchange construction of Gisin and Gisin gives two independently firing detectors with equal efficiency 10000/14057 (about 71.14%) and the correct nine outcome probabilities. The earlier values, from the model of Gisin and Gisin (1999), are 1/2 and 2/3. Both new values are achievable lower bounds. The optimal efficiencies remain open.

Research preprint by Erno Pirinen. It has not been peer reviewed.

The [earlier signed result](https://github.com/eprnn/one-bit-qubit-simulation/releases/tag/singlet-one-sided-detection-v1) includes the one-sided models and their exact verification programs. This paper gives the mechanism, the single-hemisphere characterization and the equal-efficiency construction. It does not settle the unrestricted one-bit simulation problem for partially entangled states.

- `singlet-detection.pdf` is the manuscript.
- `singlet-detection-paper-v1.tar.gz` contains the editable sources and build instructions.
- `singlet-detection-supplement-v1.tar.gz` contains the three Lean files, their pinned configuration, the exact Legendre check and the script `figures.py` for both plots.

The [tagged checksum file](https://github.com/eprnn/one-bit-qubit-simulation/blob/singlet-detection-paper-v1/editions/singlet-detection-paper-v1/SHA256SUMS) pins all three downloads. Formal verification covers the statements identified in the paper. The sphere-integral result assumes a uniform law on the sphere.

## Research collaboration

If a result here strikes you as worth pursuing, I’d welcome an independent check, a reference I should know about, or a collaboration to develop it for a peer-reviewed journal. Please tell me which paper you read and what caught your attention.

[Contact Erno](https://ernopirinen.com/contact/)
