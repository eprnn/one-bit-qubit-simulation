# Research and verification log

The published one-bit protocol of Renner and Quintino provides a target density and separate residual and fixed components. We retained their outcome responses and tested a selector with access to both shared directions. For the proposed marginals, the Hall inequalities reduce to a lower bound involving the overlap of the residual and its complement in the continuum envelope. [Proof and primary sources](PROOF.md)

A parameter-uniform analytic bound gives $p\ge 0.815$. The endpoint $p=0.78$ uses the interval certificate in `weighted_range.py`. The certified interval overlaps the analytic range between $p=0.815$ and $p=0.826$.

The certificate computes a lower bound on each angular box and integrates with exact fixed-point integer arithmetic. The library used for outward enclosure is python-flint 0.9.0. The replay used Python 3.14.10 and NumPy 2.5.5.

```sh
python -B weighted_range.py --require-all
```

The replay matched [the saved certificate log](weighted_range-full.txt) byte for byte. It reported 23 contiguous bands giving continuous coverage of $c\in[14/25,163/250]$. Three independent ingredients enter the proof of the continuum result. The arithmetic checker verifies the interval inequalities, the analytic argument covers larger $p$, and the measure-theoretic argument turns those inequalities into a jointly measurable selection rule.

The positive protocol is intended for expert review under [PC-283](https://openrsi.foundation/openrsi-physics/#commons/p/PC-283). The supplied arithmetic verifier is part of this proof and the task’s registered checker is for negative Bell-separation certificates.
