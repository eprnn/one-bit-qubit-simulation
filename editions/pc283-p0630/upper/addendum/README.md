# PC-283 data extension from 0.66 to 0.645

**Private reviewer candidate, revision 2. All three added bands now have independent arithmetic replays. The public release covers $p\ge0.66$.**

The candidate extends the frozen exact one-bit simulation to every known pure two-qubit state whose larger squared Schmidt coefficient is $p\ge129/200=0.645$. The claim covers all pairs of local binary projective settings, with shared randomness independent of the settings and one classical bit from Alice to Bob. The original proof covers $p\ge33/50$ and supplies the protocol, output rules and measurable selection argument. [Frozen source at commit 560b59755ac4141589e98e7ae7c3bffb888ce98a](https://github.com/eprnn/one-bit-qubit-simulation/tree/560b59755ac4141589e98e7ae7c3bffb888ce98a) · [PC-283 venue discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/35)

For the added interval, the existing ramp-and-plateau construction uses gain $g=13/2$. This gain depends only on the known state range. Both parties can choose it before drawing their shared directions. The original normalization and all-settings Hall reduction use the bounds certified by the unchanged `ramp_range.py`. The gain and certificates supply the only additions to the argument. Each endpoint join is inclusive, and at $p=33/50$ the parties can also use the frozen protocol choice. [Ramp construction and Hall proof at the frozen commit](https://github.com/eprnn/one-bit-qubit-simulation/blob/560b59755ac4141589e98e7ae7c3bffb888ce98a/extensions/ramp_README.md)

## Coverage and evidence

Use $c=2p-1$. Each box has width $1/4000$ in $c$, with 2,048 normalization panels and fixed-point scale $10^9$.

- **H** covers $c\in[29/100,3/10]$, or $p\in[129/200,13/20]$. Eight original serial transcripts contain five positive boxes each, with angular grid $432\times432\times864$ and 144 cut bins. Their smallest reported Hall margin is $149742350949274461/32000000000000000000$. The independent replay ran all 40 boxes separately. Every box exited zero and matched its reference bytes. All eight reassembled serial parts matched their original stdout byte streams. The output was returned off the runtime and the runtime was released at 18:21:51 UTC on 2 December 2026. [Independent H evidence](H-independent-replay.json) · [First H transcript](receipts/H01.txt)
- **G** covers $c\in[3/10,31/100]$, or $p\in[13/20,131/200]$. Four serial parts contain ten positive boxes each, with angular grid $288\times288\times576$ and 96 cut bins. An independent replay matched all four original stdout byte streams and exited zero. [Lowest G transcript](receipts/G4.txt)
- **F** covers $c\in[31/100,8/25]$, or $p\in[131/200,33/50]$. It uses the same grid and part sizes as G. An independent replay matched all four original stdout byte streams and exited zero. [Lowest F transcript](receipts/F4.txt)

The extension comprises 120 positive rational boxes and meets the frozen release at $c=8/25$. The interval $1/2<p<129/200$ remains open in this work. The maximally entangled endpoint has an existing one-bit protocol. Mixed states, general POVMs and efficient finite-precision implementations lie outside the claim.

## Inspect or replay

From this directory, the standard-library checker verifies the archived serial stdout hashes, the frozen verifier and dependency pins, the original exit codes and `POS` statuses, every rational endpoint and all joins, the normalization bracket signs, and the exact positive Hall margins. It checks that every transcript's coverage line and reported minimum agree with its rows. It reconstructs the expected single-box H stdout bytes from the archived rows and checks their digests and the eight serial digests against the portable independent replay record. The separate arithmetic replay below recomputes the angular enclosures.

```sh
sha256sum -c SHA256SUMS
python -B check.py
python -B check.py commands --band H
```

[Input plan and archived digests](inputs.json) · [Standard-library checker](check.py) · [Unchanged verifier](ramp_range.py) · [Pinned dependencies](requirements.txt)

For a fresh arithmetic replay, use an isolated Python environment with the pinned packages. The recorded H run used Python 3.13.18. These commands produce and run the original serial parts in ascending parameter order, stopping on nonzero verifier exits. Select `--band G` or `--band F` for the other bands, or omit the option to replay all three.

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python -B check.py commands --band H > replay-H.sh
sh replay-H.sh
python -B check.py --band H --rerun-dir rerun
```

The package contains one copy of each archived stdout. F and G originate from the independent byte-matched export. H retains the original serial transcripts and records the independent match using only content hashes, result statuses and reproducibility metadata. The verifier and license texts come from the frozen public source. [Code license](LICENSE-CODE.txt) · [Text and results license](LICENSE-TEXT.txt)

## Lean endpoint check

Lean 4.24.0 checked both directions of the exact parameter conversion at 0.645, 0.650, 0.655 and 0.660. It also checked the 120 F/G/H interval joins through the lower endpoint of the published coverage. The original verifier supplies each numerical enclosure. From the frozen release’s Lean project, run the following command with the path to this addendum. [Frozen Lean project](https://github.com/eprnn/one-bit-qubit-simulation/tree/560b59755ac4141589e98e7ae7c3bffb888ce98a/lean)

```sh
lake env lean /path/to/addendum/EndpointJoins.lean
```
