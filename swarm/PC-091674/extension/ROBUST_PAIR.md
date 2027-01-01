# A toleranced blind test with digital tilt commands

**Computer-assisted theorem.** This is an alternative to the shorter nominal protocol in D4, [PAIR_TEST](PAIR_TEST.md). Choose the protocol before data taking. Here an imperfect pair source and 99% visibility are allowed. The alternative uses more and larger tilts and more rounds. The image family and decision stay the same. This test compares a noisy lower bound on success with an upper bound for **every separable receiver at unit efficiency** for the same spatial input experiment.

Use 800 rounds of two independent Poisson batches each of mean $N=100{,}000$ incident pairs. This costs **320 million** mean incident photons, about 4 h 27 min of live acquisition at 10,000 pairs/s. Use a private fair swap and lock the answer before the next round. Call the larger coincidence total broad and break ties independently and fairly. In the tolerance box below,
$$
 \Pr_{\rm sep}(\text{correct})\le0.72459,\qquad
 \Pr_{\rm HOM}(\text{correct})\ge0.80315 .
$$
At **621 or more correct** the one-sided size is below **0.000495** and power is above **0.9734**. These bounds include the allowed errors. They describe a witness for the two-input task. They do not certify the minimax MSE by observing a win count.

## 1. Input contract

Use indistinguishable spatial pupils as in D4, two independent object draws and an unreported common tilt per pair. In diffraction units the realized positions must have a representation
$$
 x=\sigma K/4+A b S+J_1+e_1,\qquad
 y=\sigma K/4+A b T+J_2+e_2 .
$$

* $1.9\le\sigma\le2.1$ is the scale of the common drive, $0.04975\le A\le0.05025$ the object scale. The half-support command is $0.05$. These gain ranges allow static calibration errors. The two $b$ values are $1/10$ and 1. A Gaussian target here has larger rms than in D4.
* Draw $K$ from the 65-value table in [tilt_table.py](tilt_table.py). This uses a single uniform 64-bit integer per pair and the first exclusive upper endpoint larger than that integer. $S,T$ are independently uniform among the eight values $\cos((j+1/2)\pi/8)$ for $j=0,\ldots,7$, independent of $K$. Their printed approximations are within $10^{-12}$, by bracketing the eight roots of $T_8$. Charge rounding error to $e_i$. Use the actual probabilities even for rare tilt commands. The realized grid ends at $\pm 8\sigma$. The table weights approximate a Gaussian on the lattice.
* An extra random translation $(J_1,J_2)$, **independent of the three commands and of the hidden order**, may have any joint law with $\mathbb E(J_1-J_2)^2\le0.01^2$. In particular arbitrary further common translation is allowed. No small absolute bound on this component is needed.
* The residual nonlinear or systematic deviations can depend on all these variables, even the input label. Require $|e_i|\le h=0.00005$. In units of the difference in phase across the normalized slit, the unmodeled allowance per wave is $0.1$ mrad. Larger common offsets, global gain errors and independent random fluctuations can be included only as specified in the preceding items.
* Use new independent draws per pair and the same gains and law of $J$ within a round. No side information about commands, tilts, residuals, hidden objects or timing patterns may be accessible to the analyzer. Its only input dependent on the image label is the specified mixture of spatial states. Independent resources or a clock reporting incident pair counts may be given to a separable observer. As in D4 this is a controlled source experiment. A scan that gives many copies of the same fresh tilt changes the null.
* For the HOM alternative use common within-round detector response $\eta\in[0.70,1]$, swap visibility $v\in[0.990,1]$ and independent Poisson false coincidences of mean $N b_0$ per batch with $0\le b_0\le0.0001$. The overlap model of D4 must hold throughout the tilt range. Keep dead time, double arrivals, gating and excess variance within that observation law. All ranges may vary between rounds independently of the new private bits, even conditional on prior records. No camera, centroid channel or labels from the source enter the rule.

## 2. Why a finite drive suffices in the separable bound

Replace the common Gaussian of width $\sigma$ by the table. We show the trace norm change per pair is below $10^{-12}$ **including** the discretization of both object coordinates, before adding $J,e$. The angular commands are dimensionless as in (H6). A point product translated by a common displacement has trace-class projector $P(z)=e^{-izT_0}P(0)e^{izT_0}$ where $T_0$ is the sum of the two pupil coordinates, of norm at most 2. This extends to an entire trace-class function with $\|P(x+iy)\|_1\le e^{4|y|}$. Put $f(z)$ equal to $P(z)$ times the normalized Gaussian density of width $\sigma$ continued to complex $z$.

At real frequency $\omega$ the Fourier integral of $f$ has trace norm at most
$$
 \exp[-\sigma^2(|\omega|-4)_+^2/2].
$$
Indeed move the integration line in the decaying direction a distance $\sigma^2(|\omega|-4)_+$ using Cauchy's theorem. The three possible factors are $e^{-|\omega y|}$, $e^{4|y|}$ and $e^{y^2/(2\sigma^2)}$. Vertical edges vanish by Gaussian decay. Apply the scalar proof on matrix elements and use the same integrated trace norm bound. For step $s=\sigma/4$, $s\sum_{k\in\mathbb Z} f(ks)$ equals the sum of the Fourier integrals at $2\pi j/s$, $j\in\mathbb Z$. To see this, periodize $s f$ with period $s$ and integrate its Fourier coefficients term by term. The resulting series is absolutely convergent in trace norm, and equals this continuous periodic function by uniqueness of scalar Fourier coefficients on matrix elements.

For $j\ne0$, $\sigma(2\pi |j|/s-4)\ge(24-8.4)|j|$, so the nonzero-frequency terms cost at most $2e^{-121}/(1-e^{-121})$ in total. Removing $|k|\ge33$ costs at most
$$
 (1/4)e^{-1089/32}/(1-e^{-67/32})
$$
by summing scalar masses, since $2/(4\sqrt{2\pi})<1/4$. Normalizing the truncated positive sum costs at most twice the combined bounds since its trace differs from one by at most their sum.

For each nonnegative $k\le32$ the table approximates $e^{-k^2/32}$ by the reciprocal positive Taylor sum through order 160 for $e^{k^2/32}$. The error is at most $2\cdot32^{161}/161!<10^{-40}$ including the geometric tail. The $\ell^1$ error after normalization is at most $4\cdot65\cdot10^{-40}$ by the triangle inequality and the central mass 1 before normalization. Round the noncentral probabilities to multiples of $2^{-64}$ and use the central entry to restore total one, costing at most $64\cdot2^{-64}$. Finally the two arcsine discretizations contribute at most $4(0.101)^{16}/16!$ by the derivative proof in D4 with $2A<0.101$. The script checks these errors by rational arithmetic. The result is uniform over the object commands and the two gains.

## 3. The separable null including errors

For continuous inputs before the errors, repeat (H2) with $Z/\sigma$ standard normal. Gaussian integration by parts multiplies the first and third terms of $L$ by $\sigma^{-2}$ and $\sigma^{-1}$ respectively, with the standardized variable in place of $Z$. Thus (H1) holds with $\Delta=A$ and
$$
 C_\sigma=\frac5{16}(2/\sigma^4+64/9)+1/(6\sigma^2).
$$
For an event with probability $p$ the path derivative obeys $|p'|\le\sqrt{2NC_\sigma A^4\,p(1-p)}$. Integrate the derivative of $\arcsin(2p-1)$ when $0<p<1$. At the endpoints one can first use $\arcsin((1-\delta)(2p-1))$ and let $\delta\downarrow0$. Over path length $99/200$ of the two opposed scales, the two event probabilities differ by at most
$$
 \sin\left(\frac{99}{400}\sqrt{2NC_\sigma A^4}\right)
$$
by subtracting sines at angles in $[-\pi/2,\pi/2]$. The argument here is below one. The success probability under a fair swap is bounded by half of one plus that difference.

Telescoping the trace norm approximation in §2 costs at most $2N\,10^{-12}$ in a round on average over Poisson counts. Adding the $J$ terms cannot increase separable discrimination, since they are a common mixture of tensor products of local unitaries. To include the residual $e_i$ couple the same underlying draws and compare pure conditional spatial inputs. Their squared overlap per pair is $\operatorname{sinc}^2(e_1)\operatorname{sinc}^2(e_2)\ge1-2h^2/3$. For $M$ pairs the total trace distance is thus at most $h\sqrt{2M/3}$, by the pure-state formula. Averaging the mixtures and using Jensen's inequality gives $h\sqrt{4N/3}$ even if the perturbations are aligned adversarially. These are probability errors, so the overall ceiling is
$$
 \frac12+\frac12\sin\left(\frac{99}{400}\sqrt{2NC_{1.9}(0.05025)^4}\right)
       +2N\,10^{-12}+h\sqrt{4N/3}<0.72459.                       \tag{R3}
$$

## 4. The interference prediction including errors

Let $C_b=\mathbb E[1-\operatorname{sinc}^2(x-y)]$ for each object, and $\delta=0.01$, $A_-=0.04975$, $A_+=0.05025$. The overlap is independent of $K$ before the nonlinear deviations. Without $J,e$, D4 gives $C_{1/10}\le A_+^2/300$ and
$$
 C_1-C_{1/10}\ge (0.99/3)A_-^2-A_+^4/10,
$$
since $\mathbb E (S-T)^2=1$ and $\mathbb E (S-T)^4=9/4$ also for the eight-command law.

Write $\omega$ for the difference of two uniform pupil frequencies. Then $\operatorname{sinc}^2 a=\mathbb E_\omega\cos(\omega a)$ and $\mathbb E\omega^2=2/3$. Without $e$, the integrand of the average overlap is $|\mathbb E e^{i\omega A b S}|^2\mathbb E\cos(\omega(J_1-J_2))$. The first factor is nonnegative and nonincreasing in $b$ here, by symmetry and monotonicity of the cosine on the relevant positive arguments. The second factor is at least $1-2\delta^2$. Thus including $J$ increases the narrow deficit by at most $\delta^2/3$ and retains at least $1-2\delta^2$ times the lower bound on the difference of deficits. Adding $e$ changes a deficit by at most
$$
 E_b=(4/3)h(A_+ b+\delta+h)
$$
using the derivative bound $|\partial_t\mathbb E_\omega\cos(\omega t)|\le(2/3)|t|$, $\mathbb E|A b(S-T)+J_1-J_2|\le A_+ b+\delta$, and the second derivative bound $2/3$ with step at most $2h$. Therefore
$$
 \begin{aligned}
 C_{1/10}&\le B=A_+^2/300+\delta^2/3+E_{1/10},\\
 C_1-C_{1/10}&\ge G=(1-2\delta^2)[(0.99/3)A_-^2-A_+^4/10]-E_{1/10}-E_1>0 .
 \end{aligned}
$$

The actual mean coincidences are $N[\eta^2(1-v+v C_b)/2+b_0]$ by independent Poisson splitting. To lower-bound success, use the two comparison means
$$
 m_0=N[0.7^2(1-0.99+0.99 B)/2+0.0001],\qquad
 m_1=m_0+N\cdot0.7^2\cdot0.99 G/2 .
$$
Indeed thin the two actual records by the ratio of comparison to actual mean differences and add the same independent Poisson mean to each to reach $m_0$ on the narrow batch. This added mean is nonnegative by $G\le C_1-C_{1/10}$, $B\ge C_{1/10}$ and the monotonicity used in D4. For any allowed pair of narrow and broad means, compare the artificial experiment that offers them in either order with a fair bit. Thinning and addition in that experiment are independent of the bit. The order test with fair ties maximizes correct decisions for the two swapped laws by the likelihood ratio, and its two conditional success probabilities are equal. Thus the comparison holds for each actual order, even if the small nonlinear errors change with the order. The means are about $256.0370$ and $275.7065$. These are the conservative comparison values, not limits on each measured count.

The Poisson and binomial computations use the same enclosures as D4, with a fifth-order sine upper bound in (R3) and rational upper square roots checked by squaring. Conditional Bernoulli domination gives the stated size and power even under the allowed variation between rounds. Run [tilt_table.py](tilt_table.py) to recompute. To export the source design, run it with the option `--table EMPTY_DIRECTORY`. Keep source control physically separate from the decision recorder. A total angular accuracy expressed as a single rms figure does not imply the conditions in §1.
