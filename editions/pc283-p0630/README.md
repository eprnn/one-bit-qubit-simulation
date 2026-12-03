# Exact one-bit simulation for known pure two-qubit states

**Claim.** For each known pure two-qubit state whose larger squared Schmidt coefficient satisfies p ∈ [63/100, 1], a classical protocol with a setting-independent shared seed and at most one bit from Alice to Bob reproduces all four joint Born probabilities for every pair of local binary projective measurements. The seed can depend on the state, and Alice can use private randomness. The result includes deterministic projective measurements and the product endpoint. Whether one bit suffices throughout the remaining partially entangled regime 1/2 < p < 63/100 remains open. External specialist review is pending. [Fixed-law derivation](proof/FIXED-BRIDGE.md) · [Two-face proof](proof/TWO-FACES.md) · [Earlier public result](baseline/README.md)

## Read the proof

For p ∈ [63/100, 16/25], the shared pair uses one correlated proposal law that is independent of the state and of both measurement settings throughout this band. The law has 294 positive edge weights and 32 conditional measures, evaluated at the reference c₀ = 13/50 and kept fixed as c = 2p − 1 varies. Its SHA-256 is `e6a5873a975f8e1698e88a07557bb22d2a741abad531e35eaed8ad4794d58774`. The two faces of each box bound the Hall condition for all measurable cuts. The written proof derives the normalized target law, extends the bounds to all settings, constructs a jointly measurable selector, and checks the four Born probabilities. [Proposal law](high/src/candidate.json) · [Bridge proof](proof/FIXED-BRIDGE.md)

The 564 low and 5,832 high closed rectangles cover the state range 13/50 ≤ c ≤ 7/25. The two sectors meet exactly at polar angle θ = 1/2 radian. The rational upper cap 15707963267949/10¹³ radians strictly exceeds π/2. The high sector contributes 11,664 ordered face identities. The exact seam at p = 16/25 joins Band I, whose upper endpoint p = 129/200 joins H, G and F. Those bands reach the original public chain at p = 33/50. The numerical part of the public chain ends at p = 413/500 and overlaps the analytic tail starting at p = 163/200. [Geometry and joins](formal/Fixed.lean) · [Band I receipts](upper/band-i/verified-export.json) · [H, G and F](upper/addendum/README.md) The older proofs and nested README files preserve their original dates, public endpoints and review labels. This top-level guide states the scope of this edition.

## Check the compact reader

Obtain `pc283-q630-reader.tar.gz` and `SHA256SUMS` from the same signed release as this guide. Check the release fingerprint against the signed record using the separately verified signer identity. Check the compact archive before extracting, then run the reader check in a clean directory. These commands assume that the downloaded files are in the current directory and that `pc283-reader` does not yet exist.

```sh
grep -E '  pc283-q630-reader\.tar\.gz$' SHA256SUMS | sha256sum -c - &&
    mkdir pc283-reader &&
    tar -xzf pc283-q630-reader.tar.gz -C pc283-reader &&
    cd pc283-reader &&
    python3 -B review.py
```

The check uses standard-library Python 3.11 or later with assertions enabled. It hashes the compact files, checks the upper transcripts and joins, checks the high producer record and the 564 independent low result rows, verifies the exact geometry of all 6,396 original rectangles, then reconciles the complete independent high evidence. The high receipt separately records structurally decoded face identities and per-leaf accepted numerical replays. The numerical worker did not emit new in-process face hashes. The 32 original and 224 altered-witness control records are checked against the exact roster. The compact check verifies saved outputs and their identities and can run without the large archives. [Independent high checker](high/independent/check.py) · [Original high producer receipt](high/replay_receipt.jsonl)

The formal supplement checks the concrete geometry and joins, finite rounding and two-face implications, and the flow-to-cut argument. The box-level physical predicates are explicit hypotheses in its continuous endpoint implications. The saved Arb evidence supplies the numerical inequalities, and the written proof supplies the sphere calculations, selection and Born-law argument. For a kernel replay install Lean 4.24.0 and set up the pinned Mathlib package in `baseline/lean/`. From the extracted reader directory run:

```sh
reader=$PWD
(cd baseline/lean && lake exe cache get)
(cd baseline/lean && lake env lean PC283.lean)
(cd baseline/lean && LEAN_BIN="$(lean --print-prefix)/bin/lean" lake env bash "$reader/formal/check.sh")
```

[Pinned Lean setup](baseline/lean/README.md) · [Formal declarations](formal/Fixed.lean) · [Formal replay log](formal/checked.log)

## Recompute numerical witnesses

For the additional witness downloads, use the same release as the compact reader. The 78 low checkpoint TARs and 16 high TARs hold about 6.87 GB of transport data together. The compact reader already creates the high/shards_v2/ directory through its sixteen roster files. The explicit mkdir below also supports staging from a source checkout. The sixteen high files are individually named `shard_000_of_016_witnesses.tar` through `shard_015_of_016_witnesses.tar`. Keep the TARs intact. With all assets in the directory containing `SHA256SUMS`, check the download bytes and stage the archives in the extracted reader:

```sh
sha256sum -c SHA256SUMS &&
    tar -xf pc283-q630-low-checkpoints.tar -C pc283-reader &&
    mkdir -p pc283-reader/high/shards_v2 &&
    cp shard_*_of_016_witnesses.tar pc283-reader/high/shards_v2/ &&
    cd pc283-reader &&
    python3 -B review.py --full-hashes &&
    python3 -m venv ../q630-env &&
    . ../q630-env/bin/activate &&
    python -m pip install -r low/src/requirements.txt &&
    python -B replay-sample.py
```

An optional tent-debt optimization in this archived verifier has an interval helper that can under-enclose. Every one of the 6,396 lower-band witnesses uses zero tent bands; use the published verifier only for that documented mode when checking new witnesses.

The two-witness sample recomputes both faces on one identified low and one identified high witness with python-flint 0.9.0. To recompute every witness, retain the installed environment and run the following from the extracted reader. The commands require additional scratch space for the restored low corpus. A full numerical run is substantially more expensive than the saved-evidence check. The high command uses one worker, and the verifier also supports local parallel workers.

```sh
out=$(mktemp -d) || exit 1
for archive in low/checkpoints/*.tar; do
    python -B low/src/driver.py restore --archive "$archive" --out "$out/low" || exit 1
done
python -B low/src/driver.py audit --out "$out/low" --part 0/1 --complete --replay &&
python -B high/verify_q630_hiangle_offvm.py high/src/candidate.json \
    --shards-dir high/shards_v2 --workers 1 --replay-all \
    --write-replay-receipt "$out/high-replay.jsonl"
```

[Sample results](sample-check.log) · [Source and attribution](RIGHTS.md) · [Existing Physics Commons issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/35)
