# Blinded optical test against the whole separable class

**Computer-assisted theorem and proposed experiment.** A second, independent proposal tests the mechanism in [PAIRS](PAIRS.md) at order **two**, using a Hong–Ou–Mandel (HOM) interferometer. It requires no auxiliary photons at the analyzer. This is a *different* noise model and source from the four-coefficient experiment. For fresh Gaussian tilt shared within a pair, even a **lossless** separable receiver needs at least 51,340,250 pairs (integer budget) for total risk $0.01$ on the first two Legendre coefficients. A simultaneous centroid and spread measurement, with imperfect contrast and photon loss, suffices with 39,300,000 pairs **including reference pairs** under §2. This is a certified ratio above 1.30.

The shorter statistical decision per trial in §3 is suitable for testing the separation. For two blinded inputs of known shapes, the same noisy two-photon interference predicts **88.289%** correct at the specified operating point versus **at most 74.020%** for any separable receiver at unit throughput. The latter would require at least **2.54 times the budget** to match that score. The proposed repeated test charges 80 million mean incident photons in total. The forecast is 167 to 185 wins out of 200 (95% prediction), with a preregistered threshold of 168. All numbers are conditional predictions, with no laboratory data used.

## 1. A separable information bound with explicit constants

Use the 1D pupil of THEORY and $\Delta=1/20$. The incident state of a pair is the product of the two point projectors at $x=Z+\Delta U$, $y=Z+\Delta V$, averaged over independent $U,V\sim\mu$ and a common unreported $Z\sim N(0,1)$. Each pair has a fresh independent $Z$. This finite test uses a larger tilt than the sufficient range in Theorem 8. All calculations below are direct. Source states, pair tags and the distribution of the error may be given to the designer. No data tag gives $Z$ or either of the object draws. Separable effects are defined on the spatial Hilbert spaces as in PAIRS §1. Any processing with induced effects outside this class, including possible use of entangled ancillary systems, is excluded from the *separable* benchmark. Any biased decision rule is permitted.

For a hard subfamily let $U=\sqrt{2\lambda}\,S$, $0<\lambda\le1/2$, $S$ arcsine on $[-1,1]$, and likewise $V$ with an independent $T$. These are densities with second moment $\lambda$. The following bound includes arbitrary simultaneous separable effects, with no independent-pair readout requirement:
$$
 I_{\rm sep}(\lambda)\le N C\Delta^4,\qquad C=217/72,               \tag{H1}
$$
for $N$ incident pairs. It holds also for a one-parameter path along which the different $\lambda_i$ change at speeds $\pm1$ within this interval. We prove it for every finite partition of the output, which suffices for decisions and bounded squared loss.

### One product test

First use pupil vectors real for the conjugation $J f(t)=\overline{f(-t)}$. All point vectors $e_x$ and their real derivatives are real for $J$. Thus for a real rank-one product effect let $a(x)=\langle v,e_x\rangle,b(y)=\langle w,e_y\rangle$ be real amplitudes and put $A=a^2,B=b^2$. Its probability is $p=\mathbb E A(x) B(y)$. Put $v_s=2(1-S^2)$, $v_t=2(1-T^2)$, $c=(v_s+v_t)/2$, $d=(v_s-v_t)/2$. Integration by parts in the arcsine law gives $\mathbb E S f(S)=\mathbb E(1-S^2)f'(S)$, since the boundary factor $\sqrt{1-S^2}$ vanishes. Thus
$$
 \partial_\lambda p=\frac{\Delta^2}{2}
       \mathbb E\{v_s A''B+v_t AB''\}.
$$
For the $c$ term use $(AB)''-2A'B'$ and for the $d$ term $(A'B-AB')'$, with derivatives along the common $Z$. Integrating the total derivatives against the Gaussian twice and once respectively gives
$$
 \partial_\lambda p=\frac{\Delta^2}{2}\mathbb E [ab\, L],
 \qquad
 L=c(Z^2-1)ab-8c\,a'b'+2dZ(a'b-ab').                            \tag{H2}
$$
The amplitudes and derivatives are bounded by the input vector norms, which justifies all the operations, including differentiation on the open parameter interval.

Let $l$ be the two-photon vector giving $L$ on the product test, obtained by substituting $e_x,e'_x,e_y,e'_y$ for $a,a',b,b'$. By Cauchy–Schwarz,
$$
 (\partial_\lambda p)^2/p\le \operatorname{tr} W E,\qquad
 W=(\Delta^4/4)\mathbb E |l\rangle\langle l|.
$$
Here $E$ is the product effect. The four vector terms are orthogonal pointwise since $\langle e_x,e'_x\rangle=0$ and $\|e'_x\|^2=1/3$. Also $\mathbb E v_s=1$, $\operatorname{Var}v_s=1/2$ from the arcsine second and fourth moments. Therefore
$$
 \operatorname{tr} W=\frac{\Delta^4}{4}
 \left\{\frac54(2+64/9)+\frac14\frac83\right\}
 = C\Delta^4 .                                                  \tag{H3}
$$

For complex product effects replace each local factor by its real part in this conjugation. A rank-one projector becomes the sum of the outer products of the real and imaginary parts. This preserves probabilities and derivatives. To write the bound on the original effect, replace $W$ by the average of $W$ and its transposes on either and both factors in a real basis. Indeed for Hermitian factors the transpose is conjugation by $J$, and moving each transpose across the trace gives this formula. These transposes are trace class here, directly by the four-term expansion of $l$ and integrability of the outer products of each term pair after swapping indices on one rail. Trace is unchanged. This argument uses Cauchy–Schwarz for sums and needs no positivity of a partial transpose on entangled effects. Denote the resulting bound by $\widetilde W$.

### Tensorization and consequences

Write $\rho_i,\dot\rho_i$ for the pair state and its derivative along the chosen path. The latter has trace zero and is trace class by the point-projector derivatives. For a fully product effect, squaring the sum of the differentiated terms gives
$$
 \frac{\dot p^2}{p}\le\operatorname{tr}\left[
 \sum_i \widetilde W_i\otimes\rho_{\ne i}
 +2\sum_{i<j}\dot\rho_i\otimes\dot\rho_j\otimes\rho_{\ne i,j}
 \right]E .                                                     \tag{H4}
$$
Tensor factors are in their original order. Cross terms are exact. If a probability vanishes its derivative vanishes by positivity, and the quotient there is taken to be zero. Extend by Cauchy–Schwarz to sums and by lower semicontinuity to the closed separable cone as in PAIRS. Summing over effects kills all cross terms and proves (H1). Independent pair counts of known law can be revealed, giving the same bound with $N$ the expected count. All bounds apply in particular if the perfect apparatus can simulate readout losses and noise of a separable instrument. The restriction on the measurement, including the spatial input with no side channel for the random shifts, is essential.

For the fixed risk comparison choose prior $4\sin^2(2\pi\lambda)$ on $[0,1/2]$, with prior Fisher information $16\pi^2$. The second Legendre coefficient is $\sqrt5(3\lambda-1)/2$. Integrating the estimation error times the joint score as in [FINITE_CAMERA](FINITE_CAMERA.md) gives Bayes risk at least
$$
 \frac{45/4}{16\pi^2+N C\Delta^4}.                              \tag{H5}
$$
The prior vanishes at the endpoints, and the isolated endpoint $\lambda=0$ has zero prior mass. The integration is justified first for finite outcomes and bounded estimates by the score bound, and extends to all estimates by clipping to the target range then rounding to finer finite grids in this range. With random pair counts use the bound conditional on counts and Jensen's inequality. Requiring at most $0.01$ gives the necessary count in the opening paragraph. For arithmetic, $\pi<355/113$ follows from $\pi=16\arctan(1/5)-4\arctan(1/239)$ by the tangent addition formula and the alternating series checked in the script.

## 2. Measuring the two coefficients together

### Hardware and observations

Overlap the two photon rails at a balanced beam splitter with the same orientation of the pupil, and count photons in each output. Resolve each output further into the two signs of a half-pupil interferometer. This is the one-stage version of [EXPERIMENT](EXPERIMENT.md) with quadrature set for a point mean $\sin x$. In the basis of the left and right half pupil translated to identical local coordinates, this is the Pauli observable with purely imaginary off-diagonal entries, sign chosen for the stated mean. A photon pair contributes
$$
 Y=(s_1+s_2)/2,\quad s_i\in\{1,-1\},\qquad
 C_s={\bf1}_{\text{one photon in each beam-splitter output}} .
$$
Only the sign sum is needed, so two identical signs in the same port pose no labeling problem with number resolution.

Assume independent, mode-independent efficiency $\eta\ge0.8$ per incident photon and no spurious accepted pairs for this uniform guarantee. For a full pair assume stationary unobserved internal-mode overlap described by a swap expectation $v\in[0.995,1]$, independent of $x,y$. This is the zero-delay visibility. The two signs and coincidences need not be independent. All four channels must have calibrated equal response and photon-number resolution, including two photons in a channel. Loss may occur before the receiver or at equal-efficiency counters under pure loss, which commutes with a passive unitary by transforming the independent vacuum loss modes by the same unitary. The common Gaussian width and sine gain are specified here. **No estimate of $v$ or $\eta$ is supplied.**

Put $\operatorname{sinc} x=\sin(x)/x$ with continuous value one, $d=x-y$, $\bar x=(x+y)/2$. Conditional on the two positions and no loss,
$$
 \begin{split}
 \mathbb E Y&=(\sin x+\sin y)/2=:y_0,\\
 \mathbb E Y^2&=(1+\sin x\sin y)/2,\\
 \mathbb E C_s&=(1-v\operatorname{sinc}^2 d)/2,\\
 \mathbb E Y C_s&=\tfrac12 y_0(1-v\operatorname{sinc}^2(d/2)).
 \end{split}                                                     \tag{H6}
$$
To check these, the same sign analyzer on each port commutes with the spatially uniform beam splitter. Ignoring output rail labels leaves the sum and product of signs as on the two inputs. Coincidence after the splitter projects onto the antisymmetric part, by expanding the products of $(a^\dagger\pm b^\dagger)/\sqrt2$. The spatial overlap is $\operatorname{sinc}d$ and tracing the internal swap gives the factor $v$. The sign observable between the two input waves has real matrix element $\sin(\bar x)\operatorname{sinc}(d/2)$, by integrating over a half pupil. Use $\operatorname{sinc}d=\cos(d/2)\operatorname{sinc}(d/2)$ and $y_0=\sin(\bar x)\cos(d/2)$ in the swap term of the last equation. This also proves it when an internal density matrix is mixed.

### Budget, estimator and risk

Use 22,000,000 incident scene pairs and 17,300,000 reference pairs at the same point in both rails ($U=V=0$). These can be fixed counts or Poisson means. The two runs are independent, with exactly the same visibilities. Retain the first $N=14,000,000$ full scene pairs and $N_r=11,000,000$ full reference pairs. If there are too few return zero for the target, charging all pairs. The probability of this fallback is at most $2e^{-100}$ from the binomial or Poisson lower-tail bound $\exp[-(\bar N-N)^2/(2\bar N)]$ for mean $\bar N>N$, obtained by the exponential Markov inequality. This event depends only on loss flags and source counts. Conditional on enough pairs, the retained data have their ordinary full-pair law.

Put $a_0=e^{-1/2}$ and $v_0=0.9975$. Let $t_1,t_2$ be the two independent **half-sample** scene means of $Y/(a_0\Delta)$, and $\bar C_s,\bar C_r$ the full coincidence fractions. Report
$$
 \widehat\beta_1=\sqrt3(t_1+t_2)/2,\qquad
 \widehat\beta_2=\frac{\sqrt5}{2}\left[3\left\{
      t_1t_2+\frac{3(\bar C_s-\bar C_r)}{v_0\Delta^2}\right\}-1\right].       \tag{H7}
$$
The point reference subtracts the actual floor. The remaining gain tolerance enters the bias.

Let $\mu_1=\mathbb E U$, $V=\operatorname{Var}U$, $t=\mathbb E\sin(\Delta U)/\Delta$. By the Gaussian characteristic function $t_i$ have mean $t$. Then $|t-\mu_1|\le\Delta^2/6$, $|t|\le1$ and $t^2\le1-V+\Delta^2/3$. By (H6), $\mathbb E Y^2\le3/4$, since even $\mathbb E_Z\sin^2(Z+\Delta u)\le1/2$ on this support. Put $K=3e/4$, $q=K/(N\Delta^2)$. The variance of $(t_1+t_2)/2$ is at most $q$, and of $t_1t_2$ at most $4t^2 q+4q^2$ by independence.

By averaging a cosine over the difference of two uniform frequencies,
$$
 d^2/3-2d^4/45\le1-\operatorname{sinc}^2d\le d^2/3 .
$$
Use $\mathbb E d^2=2\Delta^2 V$, $|d|\le2\Delta$ and (H6). With $v_*=0.995$, the variance estimator $\widehat V=3(\bar C_s-\bar C_r)/(v_0\Delta^2)$ has
$$
 |\mathbb E\widehat V-V|\le V\big[(1-v_*)/(2v_0)+8\Delta^2/(15v_0)\big],
\quad
 \operatorname{Var}\widehat V
 \le\frac{9}{v_0^2\Delta^4}\left[
   \frac{1-v_*}{2}(1/N+1/N_r)+\frac{\Delta^2 V}{3N}\right].
$$
To control dependence, average $y_0$ in (H6) over $Z$, giving modulus at most $a_0\Delta$. Subtract the common baseline $(1-v)/2$ from the coincidence mean in the covariance. The two remaining terms are bounded by $a_0\Delta$ times $(1/2)\mathbb E[d^2/12+d^2/3]$. Thus $|\operatorname{Cov}(Y,C_s)|\le(5/12)a_0\Delta^3 V$. By the independent halves this gives $2|\operatorname{Cov}(t_1t_2,\widehat V)|\le5/(v_0 N)$.

The scene-dependent terms in the variance bound are maximal using $V=0$, since $4K>3/v_0^2$. Use $V\le1$ in the bias separately. The total risk is at most
$$
 \begin{aligned}
 &3[q+(\Delta^2/6)^2]+16 e^{-100}\\
 &+\frac{45}4\left\{
 \left(\frac{1-v_*}{2v_0}+\frac{8\Delta^2}{15v_0}+\frac{\Delta^2}3\right)^2
 +4(1+\Delta^2/3)q+4q^2
 +\frac{9(1-v_*)}{2 v_0^2\Delta^4}(1/N+1/N_r)
 +\frac5{v_0 N}\right\}<0.009657 .
 \end{aligned}                                                    \tag{H8}
$$
The fallback loss is bounded by $3+5=8$. The rational check uses $e^{-100}<2^{-100}$ and an upper enclosure of $e$ by its series. This proves the uniform claim.


## 3. A pre-data test with two counters and no centroid channel

The following is a simpler alternative run, requiring only gated coincidences between the two beam-splitter outputs. It tests a specific positive prediction of the model. Passing it alone does not certify the worst-case MSE or asymptotic exponents.

1. Use the narrow and broad arcsine objects from §1 with $\sqrt{2\lambda}=1/10,1$ respectively. In each of 200 rounds make two batches with equal mean incident exposure $N_0=100,000$ **pairs each**. A private fair bit determines which object comes first. Use new random object and tilt draws per pair. Keep enough separation in time between pairs to avoid assigning partners incorrectly, or verify the explicit count law below. Never disclose labels, ramp commands or common shifts to the analyzer. Source preparation and the tracker of the private bits must be separate from the decision software.
2. Lock the answer **before the next round**. Assign the larger coincidence count to the broad object. Break ties using an independent fair bit. Precommit to all 200 answers, counting every round, and unblind after acquisition. At a pair delivery rate of 10,000/s the two batches occupy 20 seconds of live exposure per round. The full test takes 4,000 seconds live at this example rate.
3. Report the score and both count distributions. The decision threshold is **at least 168 correct**. The error analysis below permits use of previous rounds to design a competing separable apparatus. Future rounds are unavailable at decision time. No feedback about correctness is required.

### Separable null

As $\lambda$ for the first input goes from $1/200$ to $1/2$, let the second run on the reverse path. In a binary decision the derivative of the acceptance probability is bounded by $\sqrt{I p(1-p)}\le\sqrt{I}/2$ by Cauchy–Schwarz or the binary Fisher formula, also by continuity at zeros. By (H1), for the entire round $I\le 2N_0 C\Delta^4$, even if the ideal receiver can coordinate every photon of both batches. It can also observe the pair counts if they are independent Poisson of means $N_0$. The correct probability under a fair swap is therefore at most
$$
 \frac12+\frac{99/200}{4}\sqrt{2N_0 C\Delta^4}<0.740195 .         \tag{H9}
$$
This bound applies conditionally on all past classical data in a sequential separable experiment. More generally a separable instrument is permitted fresh resources and no nonseparable memory effect across the current input photons. Since every such conditional success probability is at most this bound, the total wins are stochastically bounded above by a binomial with $200$ trials and that probability. For example use independent uniform variables to realize each conditional Bernoulli decision, increasing its threshold to the bound. The probability of reaching 168 is less than **0.000515**.

### Alternative and power

For the forecast take independent Poisson incoming pair counts, response $\eta=0.70$ per arm, $v=0.995$, and independent false coincidences giving an additional Poisson mean $N_0 b_0$ per batch with $b_0=0.0001$. The total recorded coincidences are independent Poisson with respective means
$$
 N_0\left[\frac{\eta^2}{2}
   \left(1-v\mathbb E\operatorname{sinc}^2(\Delta\sqrt{2\lambda}(S-T))\right)
       +b_0\right].
$$
This follows from splitting and (H6). These are approximately 152.79935 and 132.70314 for broad and narrow, respectively. The model assumes no other uncorrelated mark or time dependence. In particular multipair effects or dead time that alter this distribution must be measured separately. The probability of a correct answer per round lies in $[0.8828912,0.8828913]$ by the exact enclosure below. Inverting (H9), a separable receiver would require at least 254,111 pairs per batch (integer) to reach even the lower endpoint. The **200-round 95% prediction interval** is $[167,185]$ wins, with power above **0.9729** at the chosen decision threshold. These intervals describe shot and decision noise under the stated rates. They do not include uncertainty in the apparatus parameters.

With equal response within a round, the power lower bound remains valid for $\eta\ge0.70$, $v\ge0.995$, $0\le b_0\le0.0001$. Indeed the count comparison with fair tie break is the maximum-likelihood decision for the two swapped Poisson laws. The less sensitive pair of means can be reproduced by thinning both records by the ratio of the coefficients of $1-\mathbb E\operatorname{sinc}^2$, then adding the same independent Poisson offset to both. This offset is nonnegative since $(1-v)/v$ decreases with $v$, the thinning is at most one and the target $b_0$ is no smaller. The precise two-sided prediction interval above uses the displayed nominal values only.

### Arithmetic and finite settings

Run [pair_test.py](pair_test.py). It evaluates the overlap by averaging the degree-16 cosine polynomial on the two differences, using the arcsine moments $\binom{2j}j/4^j$, and the uniform-frequency difference moments $2^{2j+1}/[(2j+1)(2j+2)]$. The absolute remainder is bounded by $(4\Delta\sqrt{2\lambda})^{18}/18!$ by Taylor through degree 17. To form Poisson probabilities of a rate in $[l,h]$, propagate the unnormalized weights times $10^{40}$ from order zero up to 600, multiplying by $l/k$ or $h/k$ and rounding down or up to integers at every step. The remaining sum is bounded by the last upper weight times $(h/601)/(1-h/602)$. Take the lower and upper sums over ordered count pairs including half of ties, allow all tail contributions on the upper side, and divide by opposite bounds for the product of normalizations. The binomial tails and inversion of (H9) use fractions. All stated inequalities are checked by assertions.

For a finite list of ramp settings the Gaussian can be replaced by its 64-node Gauss–Hermite rule for variance one, and each arcsine by $\cos((j+1/2)\pi/8)$ with the eight equal weights, times the stated radius. Use **independent random** selection, including independent object draws in the two rails. The following bounds refer to exact nodes and probabilities. The Gaussian nodes are roots of the monic degree-64 orthogonal polynomial for $N(0,1)$ with weights the integrals of their cardinal polynomials. Roots are simple and real by orthogonality. Polynomial division by the monic polynomial proves exactness through degree 127. Integrating the squares of the cardinal polynomials proves positivity. The degree-128 quadrature moment is at most the true moment by subtracting the square of the monic polynomial. The arcsine rule is exact through degree 15 by summing the cosine progression for each Chebyshev polynomial. For variation of the common shift the pair projector has trace norm of derivative order $k$ at most $4^k$ by the product rule on two plane waves and two adjoints. For a single object coordinate the corresponding bound is $(2\Delta)^k$. Taylor remainders thus bound the trace norm discrepancy per pair by
$$
 2\,8^{64}/64!+4(2\Delta)^{16}/16!.
$$
For the first term use $\mathbb E Z^{128}=128!/(2^{64}64!)$. Telescoping, even using the full trace norm for TV and the expected count for Poisson batches, the cumulative probability error over the test is below $10^{-18}$. The stated test size and power allow this slack. Finite precision of ramp implementation, correlations and leaking labels are separate experimental issues. A small change in a **common** shift does not affect the coincidence formulas, but can affect the separable benchmark.

### Laboratory scope and precedent

[Parniak et al.](https://arxiv.org/pdf/1803.07096) already exploit the collective symmetry test and its invariance to common translations for two incoherent sources. Their Eqs. (6)–(7) and experiment make visibility a central issue. [Meskine et al.](https://arxiv.org/pdf/2309.10633v2) report up to 99.5% visibility in a different HOM measurement of delay. The present targets are demanding. In particular a 99.5% visibility maintained while programming spatial wavefronts, together with 70% throughput and a stable coincidence clock, is **an assumption to test**. A useful implementation is a source of pairs separated into two rails, pulse-synchronized independent phase ramps for the object offsets and a common random ramp for the larger shift, identical flat pupil illumination, delay matching, a balanced splitter and bucket coincidence detection. Confirm no systematic dependence on the hidden sequence with sham trials of equal inputs. Turn off the common tilt as a negative control on the *benchmark*, and deliberately decorrelate the tilts to check loss of the HOM signal. For example, with independent $N(0,1)$ shifts the cosine average in the overlap acquires the factor $\exp[-(t-s)^2]$ for the two uniform pupil frequencies $t,s$, by the Gaussian characteristic function. Neither control is used for a decision in the budget above. Herald generation and tuning light outside the entrance plane are not included in the incident imaging budget. This is an emulation of paired input states, with no claim that unsynchronized passive imaging of thermal light supplies the assumed pairs.

