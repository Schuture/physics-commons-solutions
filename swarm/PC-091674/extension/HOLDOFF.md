# Disabling the detector between hits in the pulsed test

**Computer-assisted theorem and proposed electronics.** Use the one-port steering test of [D13](AFFINE.md), with a detector that can require up to **10 microseconds** to recover at 10 MHz. Keep illuminating on the same schedule during every hold-off. A residual afterpulse can itself cause more afterpulses. With cumulative conditional log hazard at most 0.05 per recorded hit after hold-off, the **171 of 200** test has power over **98%** against the same ideal-camera ceiling. Even counting all disabled gates the dose ratio exceeds 3.57 at the guaranteed win probability. This is a separate prediction for the primary local trial. The bright correlation control has different detector loading.

| Hazard cap $r$ | Win probability above | Test power above | Dose ratio above |
|---|---:|---:|---:|
| 0 | 0.9121 | 0.9971 | 4.03 |
| 0.001 | 0.9118 | 0.9970 | 4.02 |
| 0.01 | 0.9095 | 0.9957 | 3.93 |
| 0.05 | 0.8985 | 0.9803 | 3.57 |
| 0.10 | 0.8828 | 0.9055 | 3.12 |
| 0.20 | 0.8442 | 0.3808 | 2.27 |

All rows have size below 0.000167 under the camera null. The last row illustrates the distinction between a per-round advantage and high power for a specific test. The table uses no measured detector values and gives sufficient tolerances. The nominal prediction interval in D13 is for the original recovered detector.

## 1. Conditional response specification

Keep all D13 assumptions on illumination, source, transfer, efficiency, dark counts, fairness and information available to the comparator. Replace the binary detector law alone. For each batch of $M=30{,}000{,}000$ slots start the detector fully reset, for example with a shuttered interval before **each** batch and a finite physical memory shorter than that interval. Use the same public reset schedule for every input. The wall time for such intervals is additional to the 20 minutes live. There is no adaptive exposure. After a recorded hit $Y_i=1$, disable the next $g$ whole slots, with $1\le g\le100$ fixed in advance. In those slots $Y=0$ identically. Only recorded hits start a hold-off. At $g=100$ the first possible new hit is 101 slots after the previous one.

Let $L$ be the D13 conditional Poisson mean of the detector in a fresh slot given its vertex, including dark counts. Put $\nu=\mathbb E L$ and $p=\mathbb E(1-e^{-L})$ averaged over the fresh private vertex. These are fixed within a batch for a given source and transfer. Require on every enabled slot
$$
 p\ \le\ \Pr(Y_i=1\mid\mathcal H_{i-1})\
  \le\ 1-\exp\left(-\nu-\sum_{j<i}r_{i-j}Y_j\right),
 \qquad r_l\ge0,\quad r_l=0\ (l\le g),\quad \sum_l r_l\le r . \tag{V1}
$$
Here the history includes the order, fixed apparatus and past events, before drawing the fresh command. It suffices that these bounds hold given the order and past recorded bits and round parameters. Use a deterministic bounding sequence conditional on the parameters fixed before the round. At zero added hazard, a fully recovered slot satisfies both bounds by Jensen. Additional triggers with conditional probability at most $1-\exp(-\sum r_lY_{i-l})$ given a prompt miss satisfy the upper bound. Branching, dependence and suppression of afterpulses are permitted under (V1). A reduction of prompt efficiency when re-enabled must still respect the lower bound. Unrecorded hits that prolong recovery or store charge must be accounted for in verifying (V1).

Check the conditional response after controlled triggers and long quiet intervals, including disabled illumination, repeated triggers, the first enabled gate and long tails. An average afterpulse fraction or manufacturer dead time alone does not certify (V1). D8 describes related hardware considerations. Validating a history-uniform bound from a device model is an experimental assumption. D13 §6 still reports the dose lower confidence limit from the score without this detector model.

## 2. A comparison with independent counts

Let $a=M\nu_A$ and $b=M\nu_B$ for dim and bright orientations. In units of counts, D13 §5 before any thinning gives
$$
 0\le a\le0.901+1.798\,\eta/0.45 <3.2,\qquad
 b-a\ge4.148\,\eta/0.45,\qquad
             0\le L\le t=3.8\cdot10^{-7}.
$$
Indeed the dim bound at efficiency 0.45 there is below 2.698 including the common dark allowance 0.90027. Its signal term scales linearly, as does the gap. The bound on $L$ follows by comparing D13's binary penalty $3M[\mu(1+b_{\rm power})(0.55 V_B+3\cdot10^{-6})]^2$ with $3Mt^2$. Here $b_{\rm power}=0.0003$. These inequalities are checked by [holdoff.py](holdoff.py) using [affine_test.py](affine_test.py).

**Dim batch, upper coupling.** Generate independent Poisson immigrants with mean $\nu_A$ in every slot. Each particle born in any slot sends independent Poisson offspring of means $r_l$ at lags $l$, with the same rule for descendants. The probability a slot is occupied, conditional on this augmented past, has the form on the right in (V1) with particle numbers in place of bits. It dominates the required hit probability whenever earlier bits were dominated. Couple using a fresh uniform for the occupation and the actual bit, then draw the Poisson number conditional on occupation. This realizes the specified conditional bit law and the branching process by induction. Continue descendants past the batch and add unused offspring intensity to reach $r$ at every parent, at any positive lag. The total dim count is dominated by $T$ from Poisson $a$ immigrants with independent Poisson $r$ family sizes for direct offspring. Its mean is $a/(1-r)$ by summing generation expectations.

**Bright batch, lower coupling.** Generate independent Poisson variables of mean $\nu_B$ for all slots. On an enabled gate couple the occupation and recorded hit by a common uniform. The expected excess of the Poisson number over the hit, counting positive parts only, is
$$
 \nu_B-(1-e^{-\nu_B})+
   (1-e^{-\nu_B}-\Pr(Y_i=1\mid\mathcal H_{i-1}))_+
       \le \nu_B-p \le t^2/2 .
$$
In a disabled gate the expected excess is at most $t$. The expected total number of such gates is at most $g M t/(1-r)$ by the same domination as for A. The chance of losing even a single prompt count in this comparison is thus at most
$$
             E=M t^2(1+g/(1-r)),                                \tag{V2}
$$
with spare factor two on the enabled term. The upper and lower processes can use separate fresh randomness for the two batches in either order. Their marginal comparison laws are fixed independently of earlier realized bits, so $T$ and the Poisson sum $B$ of mean $b$ are independent conditional on round parameters. This construction only uses the conditional laws of the actual bits and the reset. Even if a lost prompt in one process is informative about the other, the union bound (V2) applies. Hence the chance of ordering correctly is at least
$$
                 \Pr(B>T)+\tfrac12\Pr(B=T)-E .                    \tag{V3}
$$
The camera always sees the **entire** ideal pulse sequence, with no detector hold-off.

## 3. Exact lower sums

Let $H(z)$ generate the total progeny of one immigrant including itself. Then $H=z\exp(r(H-1))$ and the generating function of $T$ is $\exp(a(H-1))$. Thus
$$
 \Pr(T=0)=e^{-a},\qquad
 \Pr(T=j)= e^{-a-jr}\frac{a(a+jr)^{j-1}}{j!},\quad j\ge1 .
$$
For a direct coefficient proof, multiply the $j$th coefficient by $j$, differentiate the generating function and extract the residue of $z^{-j}a H'(z)\exp(a(H(z)-1))$. Substitute $u=H(z)$ to get the coefficient of $u^{j-1}$ in $a\exp((a+jr)(u-1))$. The residue substitution follows on Laurent monomials by the derivative rule for all powers except $-1$, for which the logarithmic derivative has residue one since the linear coefficient of $H$ is nonzero.

Use 3200 bins $i\le1000a\le i+1$. Increase $a$ to $(i+1)/1000$ for the dim comparison, and decrease $b$ to
$$
          [i+\max(4148,\lfloor4148(i-901)/1798\rfloor)]/1000
$$
for the bright comparison. This is conservative by adding independent immigrants or removing Poisson points. For each rounded pair and each tabulated $r$, sum only $0\le T\le B\le44$ with ties weighted by one half. Omitted terms are nonnegative. Exponentials $e^{-x}$ use $(1-x/2^{35})^{2^{35}}$ rounded down throughout in units of $10^{-25}$ with $0\le x\le20$. The inequality follows from $1-v\le e^{-v}$. Round each probability down on that same grid. The minimum lower sum is in bin 2699 in each row. Subtract (V2) with $g=100$, round the resulting probability down as in the table and apply the exact binomial tail at this floor by sequential domination. Check the dose ratio by D13 §4 at the rounded probability. Keep the camera slot brightness unchanged when increasing dose.

Run [holdoff.py](holdoff.py) with no arguments for the checks or use the procedure in [LAB.md](LAB.md) for two observed batches. The scripted example checks the first permitted slot and rejects a hit on the last disabled slot.

