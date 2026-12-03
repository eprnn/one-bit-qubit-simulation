# Closing the ramp certificate gap from p = 0.70 to p = 0.71

The ramp-and-plateau backup of gain $38/5$ satisfies the
all-settings Hall inequalities throughout $p\in[0.70,0.71]$.
The normalized slack for every cut of nonzero, nonunit backup
mass is greater than $0.000874$. Together with the adjoining
certificate this yields a connected interval $p\in[0.70,0.73]$
with the same gain. [Proposal, Hall proof and attribution](ramp_README.md) ·
[Gap replay](ramp_gap_main.txt) · [Exact join audit](ramp_gap_audit.txt).

The rows enclose rational intervals in $c=2p-1$. The fixed schedule
uses progressively narrower boxes toward the lower endpoint. The
$[0.40,0.405]$ segment uses width $0.001$, $[0.405,0.411]$ uses width
$0.0015$, and $[0.411,0.42]$ uses width $0.00225$. The verifier can
bisect an unresolved box twice and caps all angular evaluations at 25.
All 13 scheduled boxes passed directly. It exits with status 1 and
lists the exact outstanding intervals if the budget or depth limit
leaves any part of the range unproved.

The exact smallest lower slack bound is
$1567945738018283/1792000000000000000$ on $c\in[2/5,401/1000]$.
An alternate scale $10^9$ and odd partitions independently pass that
box with lower bound $843352305016042813/898000000000000000000$.
[First-box stress replay](ramp_gap_stress.txt).

## Independent branch checks

The main verifier uses outward radial sums for first-law normalization.
An independent analytic check integrates the positive ramp and plateau
segments. With $s=\sqrt{1-c^2}$, $Q(t)=\sqrt{s^2+c^2t^2}$ and
$A=(4c+ag)T/2$, the two segment boundaries before clamping to their
supports are
$$
t_1=\frac{s}{2\sqrt{(ag/4)(c+ag/4)}},\qquad
 t_2=\frac{A^2-s^2}{2Ac}.
$$
The positive part below the switch $T$ extends up to $t_1$. Above the
switch it starts at $t_2$. The new check proves the low- and high-$a$
first-law mass signs at each endpoint and distinguishes the two-piece
profile with a gap at $p=0.70$ from the positive profile on both sides
of the switch at $p=0.71$. It also checks trial profiles with a full or
empty plateau and exercises the subdivision success, bisection, and
both exhaustion branches independently of the angular calculation.
[Branch checks](ramp_gap_checks.txt).

## Reproduction

From this directory:

```sh
python -m pip install -r ../original/requirements.txt
python -B ramp_gap.py
python -B ramp_gap_checks.py
python -B ramp_range.py --lower .4 --upper .401 --width .001 --polar 225 --latitudes 223 --azimuths 449 --cut-bins 65 --panels 2053 --scale 1000000000 --require-all
python -B ramp_gap_audit.py
```
