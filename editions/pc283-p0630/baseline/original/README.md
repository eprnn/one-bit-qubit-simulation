# Exact one-bit simulation for partially entangled qubit pairs

For every pure two-qubit state with larger squared Schmidt coefficient **$p\ge 39/50=0.78$**, shared randomness and a single classical bit from Alice to Bob exactly reproduce the joint probabilities of **all local binary projective measurements**. The state is known to both parties and the shared randomness is independent of their inputs.

[Proof](PROOF.md) gives an analytic argument for $p\ge 163/200=0.815$ and a certified interval calculation from $p=39/50$ through $p=413/500=0.826$. The two ranges overlap and establish the stated interval. The new range extends the sufficient threshold of Renner and Quintino's published one-bit protocol, $p_0\approx 0.8342617567$. The construction gives a partial result for [Physics Commons PC-283](https://openrsi.foundation/openrsi-physics/#commons/p/PC-283). The interval $1/2<p<39/50$ remains outside this result. The maximally entangled endpoint $p=1/2$ already has an exact one-bit protocol. The task’s registered checker validates negative Bell-separation certificates. This positive protocol comes with an independent arithmetic verifier and a proof for expert review. [Renner and Quintino, §5 and Appendix D](https://arxiv.org/html/2207.12457v2)

Alice and Bob use shared randomness to draw two independent proposal directions from fixed distributions. Alice may use both directions and her own setting to select an index, which she sends in one bit. A Hall-type inequality guarantees that selection with the exact target law is possible jointly measurably for all Alice settings. The proof uses the Renner–Quintino outcome responses. It imposes no finite precision or computational efficiency bound on the parties' selection procedure and makes no priority claim for the representation, selection criterion, or use of two directions.

## Reproduce the interval certificate

Use Python 3.12 or later and install the pinned packages in an isolated environment.

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python -B weighted_range.py --require-all
```

This checks 23 closed rational bands covering $c=2p-1\in[14/25,163/250]$. The command fails if any band lacks a positive certificate or coverage is incomplete. The minimum Hall margin exceeds 0.1133. See the [complete output](weighted_range-full.txt), [derivation and rounding bounds](PROOF.md), and [work log](log.md).

## Credit and licenses

Erno Pirinen directed this AI-assisted research. A Google Gemini research agent proposed testing two distinct candidate distributions. OpenAI Codex agents using GPT-6.2 developed and checked the proof, literature comparison and interval verifier. [Erno Pirinen’s research](https://ernopirinen.com/#research) · [GitHub](https://github.com/eprnn) [Prior work and attribution](PROOF.md#prior-work)

Original code is available under the [Apache License 2.0](LICENSE-CODE.txt). The written proof, documentation and results are available under [CC BY 4.0](LICENSE-TEXT.txt).
