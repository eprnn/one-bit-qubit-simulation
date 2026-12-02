# Adjoining ramp gains for $p\in[0.66,0.70]$

Anthropic Claude Fable 5.2 selected the gains and ran six outward-rounded interval checks using the existing ramp verifier. The six bands contain 100 closed rational boxes. Their minimum certified normalized Hall margin is $239918376801475123/153600000000000000000$, greater than $0.00156$. [Ramp proof](ramp_README.md) · [Lowest band stdout](ramp_gain_25-4_p6600-p6625.txt)

## Normalization and selection

For a fixed state write $c=2p-1$ and let $t$ be the north coordinate of the proposed direction. In each band take its fixed gain $g$, set $T=1-\sqrt{1-4/g}$ and use the north backup density $\nu=g\min(t_+,T)$ relative to uniform sphere probability measure. Its mass is $g(T-T^2/2)/2=1$. Subtract the common baseline $k\nu$, with $k=4c/g$, from the target $f_x$ and its setting envelope. The residuals are $r=r_0+b$ and $E=G+b$, where $b=4c(t-T)_+$ and $r_0,G$ are defined in the ramp proof. They satisfy $0\le r\le E$ and $\int r=1-k$. [Definitions and radial bounds](ramp_README.md)

The first proposal is $\mu=(E-a\nu)_+$. The two certified mass signs bracket a solution to $\int\mu=1$ throughout each parameter box. The integral is continuous and strictly decreasing at finite $a\ge0$, since a north strip next to the equator has positive backup density and positive first-law density. Thus $a$ is determined by the known state and the chosen gain. Both proposal laws are probabilities and are independent of the measurement settings.

Put $\delta=(a\nu-E)_+$ and $h=E-r+\delta$, so $\mu=E-a\nu+\delta$. For a measurable cut $A$ with $v=\nu(A)$, the lower Hall difference is
$$
f_x(A)-v\mu(A)=(1-v)r(A)+v h(A^{\mathrm c})-av(1-v).
$$
The endpoint cuts follow from $r,h\ge0$. For $0<v<1$ the verifier lower-bounds the normalized difference by integrating the pointwise minimum of $r/v$ and $h/(1-v)$, then subtracting the upper bound on $a$. The checked positive margins hold for every Alice setting and cut mass. The complementary Hall inequality and the measurable selection proof apply to each pair of normalized independent proposal laws. At any shared endpoint both certified choices are available. The parties can agree on the gain from the known state before drawing the pair, and Alice still sends only the selected index. [Hall calculation](ramp_README.md) · [Measurable selection and outcome rules](../original/PROOF.md)

## Bands and exact replay

Write $c=2p-1$. All ranges include both endpoints. Each receipt uses angular boxes $192\times192\times384$, 48 cut bins, 2048 radial panels and fixed-point scale $10^9$.

- $c\in[8/25,13/40]$, or $p\in[33/50,53/80]$. Gain $25/4$, width $1/4000$, 20 boxes. [Saved stdout](ramp_gain_25-4_p6600-p6625.txt)
- $c\in[13/40,33/100]$, or $p\in[53/80,133/200]$. Gain $25/4$, width $1/4000$, 20 boxes. [Saved stdout](ramp_gain_25-4_p6625-p6650.txt)
- $c\in[33/100,17/50]$, or $p\in[133/200,67/100]$. Gain $25/4$, width $1/2000$, 20 boxes. [Saved stdout](ramp_gain_25-4_p6650-p6700.txt)
- $c\in[17/50,9/25]$, or $p\in[67/100,17/25]$. Gain $23/4$, width $1/1000$, 20 boxes. [Saved stdout](ramp_gain_23-4_p6700-p6800.txt)
- $c\in[9/25,19/50]$, or $p\in[17/25,69/100]$. Gain $11/2$, width $1/500$, 10 boxes. [Saved stdout](ramp_gain_11-2_p6800-p6900.txt)
- $c\in[19/50,2/5]$, or $p\in[69/100,7/10]$. Gain $5$, width $1/500$, 10 boxes. The band meets the gain-$38/5$ ramp certificate at $p=7/10$. [Saved stdout](ramp_gain_5_p6900-p7000.txt) · [Adjoining certificate](ramp_gap_README.md)

From the top-level directory, `python -B replay.py plan gain` prints the exact six commands. After installing the pinned requirements, `python -B replay.py run gain` runs each with `--require-all` and compares its output byte for byte with the corresponding receipt. [Reproduction steps](../README.md#reproduce-the-certificate)
