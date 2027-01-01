# A clocked four-strip test with detector recovery and afterpulsing

**Computer-assisted theorem and proposed electronics.** In D1 one needs a linear photon counter. Here only a hit bit per detector per nanosecond is used. Raw clicks, even rejected ones, restart a recovery veto on all active ports. The controller extends the exposure, with a hard cap on the entire ledger. A half-tick correction is important. Charging whole ticks for hits biases rates in a way that need not disappear with more photons.

With the D1 scene task and the model below, including the five reference scans and all recovery time, the total risk is below **0.00983** with either of these incident budgets. The detector qualification is conditional.

| Silent ticks required | Incident budget | Lower bound on perfect camera / receiver | Peak total seed rate in a stretch |
|---|---:|---:|---:|
| 100 ns | 10,916,250,000 | 3.0738 | 0.511 |
| 500 ns | 11,182,500,000 | 3.0006 | 0.018 |

Use seed rates per incident photon and the D1 example flux $10^7$ per second. The long veto permits smaller instantaneous rates. Both rows apply to D1's local phase errors emulated by four sign choices per scene point. The large peak in the short row also permits the rare bright intervals of D3's reset control, for which we give a forecast only. The tighter local rate bounds below are used for the risk result in both rows. A separate flux assumption and clock would be needed for a different tick length in incident units. For a reproduction run see §6.

## 1. Acquisition

Let $N=10.65\cdot10^9$ and measure duration in expected incident photons, so a tick has length $b=0.01$. Each of the 18 input-setting commands has target $T=N_i/3$ from D1, hence $T\ge3.5\cdot10^8$. Allow at most $L=512$ stretches per command with prescribed positive targets $T_s$ summing to $T$. For example, the angles of a controlled image and the two independent stage errors can be programmed as successive stretches. No command label inside a mixture reaches the reconstruction. Stretch boundaries are chosen by the controller. All stretches start recovered. Require true resets, or shuttered waits giving this property, between them. Count all illuminated time, including veto and any overhead. Allow in total at most $0.001N$ additional illuminated units for switches. During such overhead do not add command counts, and require the peak and reset conditions.

* In a stretch enable the ports of that setting together. The next $G$ complete ticks after **any** nonempty tick are ineligible. This applies to triggers on already finished ports and in ineligible ticks too. Use $G=100$ or $500$. A tick reports a bit on each port that fired at least once. Multiple ports can report in the same tick.
* Maintain an exposure counter on each active port. In an eligible tick, on each port still below its target, credit one full tick if empty, half if hit. In the latter case also add **one** to the port's output count. No credit or count in ineligible ticks. Retire each port for counting at its first crossing of $T_s$. End on the tick when all ports have reached it. Discard all extra records for inference. Keep the timing and raw hit data for audit.
* Abort on reaching $cN$ raw occupied port-ticks over the entire run or on exhausting $(1+\alpha)N$ illuminated units before finishing. Use $(c,\alpha)=(0.0238,0.025)$ or $(0.0097,0.05)$ respectively. Return **zero** on abort. The cap may be fully spent with any unused illumination ignored. This makes the comparator in D2 applicable even if the wall time used for inference depends on the data.
* Otherwise pool the retained bits, summing by port and input, and use D1 equation (E2) and its original fallback with the **original** $N_i$. Project the calibrated result to the radius-$\sqrt{24}$ ball. No flux normalization using the extra wall time is wanted.

## 2. Detector and transfer assumptions

The following gives a sufficient stochastic model, with rates conditional on all earlier controller and apparatus history. A seed is a primary detection candidate, including dark counts. In eligible ticks on each port $j$ there is an independent Poisson stream at a constant rate $\lambda_{sj}$ per incident photon for that stretch. Report each port hit by at least one of its seeds. In particular, electronics that suppress a simultaneous hit in another port need a different analysis. Only the first seed on a given port in that tick matters for the retained signal. The clocks for those first arrivals use fresh exponential waits conditional on the past.

During veto, raw outputs can include both seeds and descendants. Seeds there may be suppressed by blindness. Assume the conditional seed supply in any tick is Poisson or dominated by Poisson with mean at most $b$ times the applicable total rate ceiling. In an eligible tick the ceiling is the actual sum $\sum_j\lambda_{sj}$. In veto or extra illuminated ticks the ceiling is the peak in the table, denoted $H$. Total raw occupied bits are bounded by assigning to each seed a cluster size including itself. Use fresh dominating marks with
$$
              {\mathbb P}(K\ge k)=0.05^{k-1},\qquad k\ge1.
$$
They can be larger than the actual clusters. Equivalently, for the proof it suffices that conditional on the past the total newly assigned size has generating function at $z=1.02$ at most $\exp\{b\,(\text{ceiling})[0.95z/(1-0.05z)-1]\}$. This holds for independent dominating marks. Charge them at the seed's tick even for future descendants. No cluster emits before its seed and descendants do not reach an eligible tick. For example, every afterpulse must be within $G$ subsequent ticks of an observed raw bit, including in an afterpulse chain. Common electrical events cannot add false coincidences in an eligible tick. These hypotheses concern the **reported** process. An unknown supply of late hits surviving a long silent gap would have to enter the eligible rate model.

Let $\bar r_j=\sum_s \lambda_{sj}T_s/T$ for that command, $r_j$ its D1 rate and $D_j$ the port ceilings from D7 §2. In both local runs require
$$
 \begin{aligned}
 |\bar r_j-r_j|&\le 0.5\cdot10^{-9}+10^{-6} D_j ,\\
 \lambda_{sj}&\le B_j=(0.0007,0.004,0.0007,0.004,0.012,0.012,0.004,0.004)_j,\qquad
 \sum_j\lambda_{sj}\le0.018 .
 \end{aligned}                                                    \tag{D8.1}
$$
Only active ports of a setting appear in the last sum. The comparison rates $r_j$ can use **any** common stationary D1 instrument in the tolerance box. Thus the tolerance in (D8.1) is an extra mismatch on top of the fitted instrument. The actual rates may be chosen from history at the start of each stretch, under these bounds. Require that for the targets in any prefix of the run, including the full target of the current stretch,
$$
                         \sum_{s,j} T_s\lambda_{sj}\le0.008 N .   \tag{D8.2}
$$
For fixed stretches it suffices to check the total. For the reset forecast require D3's nominal means, the short veto, and peak $H=0.511$ also on eligible ticks.

Here are elementary checks on the ceilings. In the local sign implementation a half-phase error has size $\arcsin\sqrt{c_j}<0.023$. Thus before taps the first probability in an even run is bounded by $(1.751/8+0.023)^2$ and the second by $(1.801/16+0.023)^2$. For the odd setting use $(1.001/8+0.023)^2$ and at most $1/2+1.001/16+0.023$ for either second-stage result. Applying the taps, loss and dark bounds proves (D8.1)'s instantaneous ceilings for this realization without a bright bypass. Weak stationary admixtures are allowed if they obey the ceilings. For the **averaged** (D8.2), put
$$
 a=0.00051+(1.751/8)^2,\quad d=0.00051+(1.801/16)^2,\quad o=0.00051+(1.001/8)^2 .
$$
The total in either even setting is bounded by $0.51[a(1+7d)/8+0.001(9/32)]+2(2.2\cdot10^{-6})$. The odd setting is bounded by $0.51[o+0.01+0.001(0.505)]+4(2.2\cdot10^{-6})$. The mean of the three is below 0.007, covering even the nominal reset. A reset implemented with occasional bright flips reaches the larger instantaneous ceiling by the simple bound of total efficiency plus four dark rates. The reset control need not satisfy the local (D8.1).

**Hardware status, heuristic.** At one of its typical configurations the [Excelitas SPCM-AQRH manual, p. 7](https://www.excelitas.com/sites/default/files/assets/product/document/27464.pdf) lists a 24 ns dead time. That same page discusses the afterpulse window and gating transients. [Ziarkash et al.](https://arxiv.org/abs/1701.03783) report substantial detector variation and higher-order afterpulsing. Dead time alone cannot certify either row. Test the distribution of inter-arrival times including veto extensions, the conditional rate after silence, the response in the first live tick after a switch, spurious cross-channel events and the assigned rate envelope before claiming the comparison. The empirical hardware examples do not verify our tail or efficiency assumptions.

## 3. The exposure cap

Work up to the earliest of completion, the raw cap or the time cap. Up to and including a tick first reaching the raw cap, at most
$$
                  N+18 L b + (b/2)cN
$$
units are spent on eligible ticks. For each stretch consider the last port to reach target, or one still active at the start of the current tick. Credited exposure is at most the target plus one tick, and each earlier occupied tick costs at most another half-tick. Veto time is at most $Gb\,cN$ by a union bound on discarded intervals. Adding the overhead gives strictly less than $(1+\alpha)N$. Thus an early stop requires at least $cN$ occupied bits.

Up to this stopping time the sum of the per-tick seed mean ceilings is bounded by $(0.008+H\alpha)N$, using (D8.2) on the scheduled parts and the peak on all extras. Multiplying the conditional generating function bounds while subtracting each predictable exponent gives a nonnegative supermartingale, of expectation at most one also at our bounded stopping time by summing conditional increments. If $cN$ bits have occurred, their assigned size is at least $cN$. Using $\log z\ge1-1/z$, the abort probability is at most
$$
        \exp\left\{-N\left[c(1-1/z)-
                  (0.008+H\alpha)(z-1)/(1-0.05z)\right]\right\}<e^{-60}.      \tag{D8.3}
$$
This permits dependence of the scheduled wall times on the preceding records. It does not require observing the seeds or classifying afterpulses.


## 4. Coupling the digital signal to 48 Poisson clocks

For each command-port keep a separate unit-rate Poisson process $P_j$. The clocks for all 48 input-port pairs are independent. In this section $j$ includes the input when needed. Advance that clock only while this port is counted in an eligible tick. Run it at speed $\lambda_{sj}$ until its first point or the end of the tick. Conditional on the past, unused Poisson waits are exponential, even after censoring at a tick boundary, by the identity $\Pr(X>s+t\mid X>s)=e^{-t}$ at rate one. Hence this realizes the observation law. Further physical seed arrivals in the rest of a hit tick, hits on retired ports, veto events and cluster marks may use extra randomness with their specified conditional laws. On completion, for some random cumulative clock readings $A_j$, the data are exactly $P_j(A_j)$. We never condition a Poisson law on those readings.

Within an accepted hit tick let $u\in[0,1]$ be the fraction before the first point. Given the preceding history and a hit on this port, $u$ has density proportional to $\exp(-b\lambda_{sj}u)$. It is at least $1-b\lambda_{sj}$ since the normalization integral is at most one. Thus the conditional mean differs from $1/2$ by at most $b\lambda_{sj}$. For $C_j$ total retained hits, any peak bound $B\ge\lambda_{sj}$ and any deterministic $K>0$, on completion with $C_j\le K$,
$$
       |A_j-T\bar r_j|
       \le b B\{L+b B K+\sqrt{30K}\}                              \tag{D8.4}
$$
except on an event of probability at most $2e^{-60}$. The first term covers target overshoots and the second the mean discrepancy. For the last term center each hit's $\lambda_{sj}u/B$ by its conditional mean. A centered variable of range length one has log mgf bounded by $t^2/8$. The second derivative is a tilted variance at most $1/4$ by the distance to the midpoint, and the value and slope vanish at zero. Pay this bound only on hits, by revealing the hit bit before its fraction. Multiplying these bounds up to the end, or the first hit exceeding $K$, gives a supermartingale for the running sum with log penalty $t^2/8$ times the hits. On the indicated event apply Markov to each sign with $t=4\sqrt{30/K}$. Thus no assumption of independent hidden fractions conditional on the entire record is needed.

**Local risk calculation.** Set $K=0.02T$. Until the caps, $A_j\le0.018(T+bL+b cN/2)<0.0181 T$ on completion. The probability of completion with more than $K$ hits is at most $e^{-60}$ by the Poisson generating function at $1.05$ on this deterministic upper interval. With $B=B_j$ in (D8.4) the right side divided by $T$ is at most $0.5\cdot10^{-6}B_j$. Consequently, outside a set of probability at most $145e^{-60}<10^{-14}$ including abort,
$$
             |A_j-Tr_j|\le T e_j/2,\qquad
             e_j=2\cdot10^{-9}+5\cdot10^{-6}D_j                    \tag{D8.5}
$$
simultaneously, by (D8.1) and direct arithmetic. For D8 project the final calibrated normalized vector to the radius-$\sqrt{24}$ ball on **all** non-aborted records. This cannot increase error because all target vectors are in the ball. On the exceptional event the squared loss is at most 96.

Here is how we propagate (D8.5) without an independence assumption on the actual counts. Evaluate the D1 linear vectors also on the baseline clocks $P_j(Tr_j)$, which are independent Poisson data. The norm of the change in one input vector on the good event is bounded by
$$
             H_i=\frac3{N_i}\sum_j \|w_j\|\,Z_{ij},\qquad
             w_j=D W_{j,\cdot}^{\top},
$$
where the $Z_{ij}$ are counts on the **deterministic** windows of length $T e_j$ about $Tr_j$, truncating at zero if necessary. They are independent across input-port indices. They can depend on the baseline vector. No independence from it is needed. Upper bounds $d_p$ on $\|H_i\|_{L^p}$ use the smallest $N_i=N_{\min}$. Indeed the scalar cumulants of order $h$ are bounded by
$$
        \kappa_h=\sum_j(3\|w_j\|/N_{\min})^h (N_{\min}/3)e_j .
$$
These increase as exposure decreases. Raw moments are bounded by $a_0=1$, $a_i=\sum_{h=1}^i\binom{i-1}{h-1}\kappa_h a_{i-h}$ by differentiating the mgf. Use $d_p=a_p^{1/p}$. In these formulas $D$ is the diagonal normalization matrix of D1.

Let $E$ be the random slope error relative to the **baseline** $A$ and $R$ the pre-inverse residual, as in D1 §4 but calculated on the actual data. Apply the following bounds with each random variable multiplied by the good-event indicator. Use $v_E,j_E,v,j$ of D1 with D7's sharper variance bounds. Write $b_0=0.00905$, $\delta_0=0.065$, $t=0.43$. By the triangle inequality, D1's Poisson moments and the Lebesgue bound $1.81$ in D7,
$$
 \begin{aligned}
 \|E\|_{L^p}&\le e_p^*=M_p(v_E,j_E)^{1/p}+d_p\sum_i\|\ell_i\|,\qquad p=2,4,12,\\
 \|R\|_{L^2}&\le r_2=(v+b_0^2)^{1/2}+2.81d_2,\\
 \|R\|_{L^4}&\le r_4=(M_4(v,j)+6b_0^2v+4b_0 jv+b_0^4)^{1/4}+2.81d_4 .
 \end{aligned}
$$
The Frobenius norm is used for $E$. For $R$ the perturbation has one scene term plus the five terms with coefficients $\int L_i\,d\mu$. By the same resolvent bound as in (E4), including calibration failure on the good event, total risk is at most
$$
 \frac{r_2^2+2 e_2^*r_4^2/(1-t)+(e_4^*)^2r_4^2/(1-t)^2}{(1-\delta_0)^2}
      +24\left(\frac{e_{12}^*}{t-\delta_0}\right)^{12}+96\cdot10^{-14}<0.00983 .
$$
The supplied arithmetic uses upper rational roots throughout. This coupling step can also bound other perturbations of integrated eligible rates if the independent-clock construction and (D8.5) are justified for them.

## 5. Digital prediction

For each of the nominal D3 profiles run the local and reset programs separately, with fresh references, at the **short** guard. The local run alone can instead use the long guard. Keep the same matched camera and shutter exposure as in D3. Let $\widehat V$ be the statistic computed from the retained counts just as in D3. The following predictions are for its observed ratios, dividing the camera/local comparison by the mode-arm overhead $1+\alpha$ to price the full cap. The shot-noise identity (P1) for a Poisson sample does not assert the variance of this digital experiment. These quantities test Poisson-equivalent count levels, and D8's separate minimax guarantee uses the actual digital law.

| Comparison | Guard | $+$ interval | $-$ interval |
|---|---:|---:|---:|
| Matched camera / local | 100 ns | 36.39–37.22 | 40.77–41.70 |
| Matched camera / local | 500 ns | 35.53–36.34 | 39.80–40.71 |
| Reset / local | 100 ns | 7.52–7.76 | 8.30–8.57 |

Each interval is a pre-data bound of coverage at least 95% for a single comparison. For both mode arms with exact nominal means write $\mu_j=Tr_j$. Locally $\mu_j\ge700$ by dark counts, and for reset $\mu_j\ge6000$ by the $f/4$ term except in the two last ports, where the transmitted signal alone gives the bound. There $1-a\ge1-1/64$ and the second-stage probabilities are at least $7/16$. Use peaks $B=0.018,0.511$ respectively. The first time the number of retained hits exceeds $2\mu_j$ the port's clock is at most $\mu_j+bB(L+\mu_j)$, including the final tick which starts below target and has at most $2\mu_j$ previous hits. This is at most $1.01\mu_j$. The chance of crossing is at most $e^{-60}$ by the Poisson generating function at $1.5$. Use $K=2\mu_j$ in (D8.4). It gives $|A_j-\mu_j|\le0.001\mu_j$ simultaneously with the same exceptional probability bound as in §4.

All weights of $\widehat V$ are nonnegative. Thus we can bracket it, outside this small exception, by evaluating the same statistic on the independent clocks at the **fixed** endpoints $(1\pm\epsilon)\mu_j$, $\epsilon=0.001$. For the camera use $\epsilon=0$. On each side use deviation
$$
            h=\sqrt{10(1+\epsilon)U/N}+\frac{5\max_j\|w_j^{\rm lin}\|^2}{3N}
$$
about $(1\pm\epsilon)V$, with $U,V,w^{\rm lin}$ of D3. For a weighted sum of independent Poisson variables of variance $v$ and maximum absolute jump $d$, the centered log mgf in either direction is at most $vt^2/[2(1-td/3)]$ for $0<t<3/d$, by the power series and $k!\ge2\cdot3^{k-2}$ for $k\ge2$. Taking $t=\sqrt{10/v}/(1+(d/3)\sqrt{10/v})$ bounds the probability of exceeding $\sqrt{10v}+5d/3$ by $e^{-5}$. Four deviations and the two exceptional probabilities cost less than 0.05. Divide the appropriate endpoints, as in D3.

## 6. Control files and audit

Run [recovery.py](recovery.py) without arguments for the rational certificates, or follow [LAB](LAB.md). The plan uses half-tick targets rounded **up**. This is exactly equivalent to crossing the real threshold because the running credits lie on the half-tick lattice. For D3's angle weights the code reduces cosine to $[0,\pi/2]$, uses D3's rational $\pi$ enclosure and Taylor through 36 with error at most $2^{37}/37!$, adds the angle error and the grid quantization error, and checks equality of the two endpoint ceilings. L+ and L- denote the relative phase additions $\pm2\arcsin\sqrt{0.0005}$ on top of the measurement setting. The reset stretches use phase additions $0,\pi$. The k labels are D3's 32 angles in zero-based order. Their quadrature exactness is only needed for the prediction. The uniform risk experiment permits any fixed scene with the stated response. Archive the private schedule and raw hits separately from the blinded six-row reconstruction.

The replay code advances through empty runs in one step. It checks the order, mask width, per-port target crossings, veto restarts and exact stop boundary. The indicated caps are **online** safeguards. Post-run replay cannot protect against excess illumination, missing hit records, unreported overhead or inadequate reset. The generated CSV is a controller specification, with no claim of implementation on a particular FPGA.

