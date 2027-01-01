# Detector noise, loss and whether an empty gate can be recognized

**Proved.** Detectors can have a different effect from premeasurement stray light. This file treats two shot-noise experiments with explicitly specified classical readout. It permits adaptive *one-photon* measurements, including nonlinear estimates, and bounds the best performance in that class. [THEORY.md](THEORY.md) and [SORTING.md](SORTING.md) still give joint-measurement bounds on the optical terms. For H the dark-count term holds even with auxiliary photons and adaptive passive networks by [PASSIVE](PASSIVE.md). We make no detector lower-bound claim against noiseless quantum memories followed by one final decision.

## 1. Models and result

Each setting is an arbitrary finite-outcome one-photon POVM. Every output has an independent Poisson dark process. We use a common dark mean $d_0$ per live output, $0\le d_0\le1$, and efficiency $\eta\in(0,1]$. These can depend on $m,\Delta$. Counts are number resolving, with no saturation, dead time or pileup. The rate is specified per time equivalent to one incident photon, so changing the flux at fixed dark rate changes $d_0$. The signal includes the backgrounds of (1) of THEORY. The following cases differ in the source and clock.

* **H, heralded.** One photon is incident per time gate. With probability $\eta$ add its one output click to the vector of independent dark counts of mean $d_0$ per port. Otherwise observe just those dark counts. Even a trial giving zero or many counts is charged. The herald identifies the gate, without reporting a loss.
* **P, Poisson exposures.** A setting is used for an exposure of specified mean incident photon number $N$ with no herald, giving independent Poisson counts of means $N(\eta p_j+d_0)$ when $p$ is the optical output distribution. This is Poisson splitting, with independent detector noise. A finite sequence of exposures, including their lengths and settings, can be chosen from preceding counts, with total incident mean at most the budget on every history. There is no phase-sensitive joint operation between incident photons.

Write $n$ for the fixed number of gates or total budget in the respective units. Let $F_{\rm opt}$ be $F$ of Theorem 1, $F+t b^{2l}$ of Theorem 2, or $F+c$ for a worst-case calibrated channel in (S1). With the corresponding quantifiers the mode-arm threshold is
$$
 \boxed{\displaystyle \eta n \doteq
       a^{-2m}\big(F_{\rm opt}+d_{\rm eff}\big),\qquad
 d_{\rm eff}=\begin{cases}(1-\eta)d_0/\eta&\text{H},\\
                           d_0/\eta&\text{P}.
              \end{cases}}                                     \tag{D1}
$$
Only two live ports at a time suffice for this log law. In H at unit efficiency one can identify entirely dark-free gates by retaining trials with exactly one click in total. A fixed dark rate then costs a constant in this two-port scheme. In P an isolated event carries no such guarantee, even at unit efficiency. The difference is a property of these statistical experiments. For a dark *fraction* per detected signal photon use $d_0/\eta$ directly.

### Proof of the dark-count lower bounds

Use the pair in THEORY §3. Before noise its one-copy trace-norm difference is at most $(2\Delta)^m/m!\le e^{Cm}a^m$. For example differentiate $|e_{s\Delta u}\rangle\langle e_{s\Delta u}|$ in $s$ at orders through $m$. The product rule and $\|\partial_s^j e_{s\Delta u}\|\le\Delta^j$ give this Taylor remainder bound after cancellation. Jitter is a common mixture of unitary translations, and known optical contamination and random unitaries cannot increase it. Thus in any one setting
$$
 \sum_j(p_j^+-p_j^-)^2\le\left(\sum_j|p_j^+-p_j^-|\right)^2
      \le e^{Cm}a^{2m}.                                         \tag{D2}
$$
For H with $\eta<1$, $d_0>0$, take the dark-only law as reference. The likelihood ratio of count vector $x$ under either hypothesis is $1-\eta+\eta\sum_j p_j^\pm x_j/d_0$. The negative likelihood is bounded below by $1-\eta$. Independence, the Poisson variance and $\sum_j(p_j^+-p_j^-)=0$ bound the one-step chi-squared divergence by
$$
 \frac{\eta^2}{(1-\eta)d_0}\sum_j(p_j^+-p_j^-)^2 .
$$
For P with $d_0>0$ use the Poisson relative entropy formula and $\log x\le x-1$ to obtain an upper bound $N\eta^2\sum_j(p_j^+-p_j^-)^2/d_0$. Relative entropy is at most chi-squared divergence by the same log inequality. For adaptive experiments the chain rule follows by factoring the likelihood and conditioning on the past. The total relative entropy in either model is at most $n\eta e^{Cm}a^{2m}/d_{\rm eff}$ when $d_{\rm eff}>0$. Thus the TV is at most $1/2$ for sufficiently small constant times the proposed dark term. Here one can use Pinsker's inequality, or reduce to an event by convexity of $x\log x$ and bound the binary divergence by twice the squared probability difference using its second derivative. The testing argument proves the dark term.

For the optical part, dark readout can be simulated classically from noiseless outcomes and erasures. In P the whole record can be simulated using a Poisson process on a fixed interval of length $n$ in exposure units, with rate $\eta$ and an independent copy of the optical state at each arrival. Unused arrivals are discarded. The arrival times are independent of the image. Condition on the total $M\sim{\rm Pois}(\eta n)$ and the times, apply (9) of THEORY with $M$ copies, then use $\mathbb E\sqrt M\le\sqrt{\eta n}$. For H use the erasure result there. This proves the lower bounds, including their quantifiers in (S1).

### Proof of the upper bounds

A normalized rank-one projector with probability $p$ can be read against its complement. In H use the indicator of exactly one count in the first port and zero in the second. Its success probability is
$$
 e^{-2d_0}\,[\eta p+(1-\eta)d_0].
$$
Undo the known factor, subtract the offset and divide by $\eta$. The variance per gate is at most $e^2(p+d_{\rm eff})/\eta$. In P use the first count divided by the exposure, subtract $d_0$ and divide by $\eta$. Variance times exposure is $(p+d_{\rm eff})/\eta$. These formulas also hold for any binary POVM effect. Split the budget among the polynomial number of settings needed for each finite matrix in THEORY or SORTING, then among its eigenprojectors. For an observable $K$ the variance times incident count costs at most a polynomial factor times
$$
 \eta^{-1}\{\operatorname{tr}R K^2+d_{\rm eff}\|K\|_{\rm HS}^2\}
$$
by independence of settings, where $R$ denotes the actual optical input to that measurement. The corrected finite matrices in those proofs have Hilbert–Schmidt norms at most $e^{Cm}a^{-m}$.

For (S1) the correction $K'-K$ after polar compensation may have high rank. Measure it separately as the binary effect $(I+(K'-K)/\|K'-K\|)/2$ if nonzero. Its variance cost is bounded by $C\|K'-K\|^2(1+d_{\rm eff})/\eta$, sufficient by the operator bound in SORTING. The finite $K$ at the channel output has the stated second moment by the same rms estimate without the correction. For (S3) do the same with the bounded diagonal contribution proportional to $L_{00}$ there. Its squared norm already has the required optical suppression. Integer rounding costs only the number of settings in H. This proves (D1). A proof with uncalibrated optics and only finite modal projections is in [CALIBRATION.md](CALIBRATION.md).

## 2. Position readout

For camera comparisons a finite total dark intensity is meaningful on the full field. For definiteness take a known probability density $g$ on the image plane and total independent Poisson dark mean $D_0\le1$ per incident photon, marks drawn from $g$. The signal efficiency is $\eta_D$. In H retain isolated detections as above with $e^{-D_0}$ in place of $e^{-2d_0}$. In P use the full Poisson integral of each bounded statistic in CAMERA §1. In both cases subtract the known offset and normalize. By bounding the statistic by its supremum, (C1) holds with the upper bound multiplied by $C(1+D_{\rm eff})$, where $D_{\rm eff}$ is given in (D1) with $D_0,\eta_D$. The lower bound follows by data processing as before. Thus finite dark-to-signal ratio preserves the direct exponent. For variable efficiency and unbounded $D_{\rm eff}$ the extra term is necessary, for example if $g(x)\ge c(1+|x|)^{-d-1}$. Use the continuous version of the likelihood calculation above, replacing the sum in (D2) by $\int (p_+-p_-)^2/g\le e^{Cm}a^{2m}$ by CAMERA §3. The H likelihood relative to dark-only is $1-\eta_D+(\eta_D/D_0)\sum_{x\ {\rm observed}}p_\pm(x)/g(x)$ by conditioning on the number of dark counts, and the Poisson variance identity follows by conditioning on their number. In P the same conditioning gives the continuous relative entropy bound. We make no assumption of spatially white noise with finite total flux over an infinite plane.
