# One detector and two squares, a disk experiment

**Computer-assisted theorem and proposed experiment.** Two images have the same moments through degree three. A single detector behind two reflection interferometers is predicted to order them correctly in **97.8974%** of rounds with only 300,000 mean incident photons per image. The ceiling for *any* rule using ideal full-plane direct detection is **58.42%**. At that optical score the ideal camera would need **more than 86 times** the photons. With simultaneous tolerances below, the corresponding limits are $>90.2\%$ versus $<66.4\%$, and $>9.3$ times the nominal dose. These are bounds for a specific binary task. The 14-coordinate reconstruction guarantee in [ZERNIKE](ZERNIKE.md) has a different ledger.

In a control change only the correlation of two path errors. Hold **both single-stage responses** fixed. The expected count difference is unchanged. Its variance grows by a factor between **16.06813 and 16.06814**, and the prediction falls to **68.6429%** correct. No data were collected. The direct-detection ceilings and power calculations are conditional on the stated optical and preparation models.

## 1. Apparatus and inputs

Use the circular pupil of [THEORY](THEORY.md). Let $d=\Delta=1/4$. A point at $X$ gives the unit wave $e_X(t)=\exp(-i_{\rm imag}X\cdot t)$ on the pupil. Use two equiprobable four-point ensembles.

* **A** has the four axial points $(\pm d,0),(0,\pm d)$.
* **B** is A rotated by $\pi/4$, with all sign choices $(\pm d/\sqrt2,\pm d/\sqrt2)$.

They have the same center, isotropic second moment and vanishing third moments. The normalized polynomial $\sqrt{10}\Re(u_1+i_{\rm imag}u_2)^4$ has expectation $+\sqrt{10}$ in A and $-\sqrt{10}$ in B. In each batch the four points are an incoherent mixture on **every** photon. Hidden labels include source location, switch history, arrival tags tied to the source choice and the true order. A label-free stationary Poisson superposition from four independent emitters is one model. Alternatively make independent random angle choices at a trusted source for individual arrivals. Deterministic scanning with readable position-dependent timing can leak the answer.

**Receiver.** Use two balanced common-path or stabilized imaging interferometers. In the first compare the pupil to its reflection $R_x$ under $t_x\mapsto-t_x$. Send **only the difference port** into the second stage. Compare to the reflection $R_y$ under $t_y\mapsto-t_y$ there and count just its difference port. Keep the same pupil scale and center through the relays. The detector integrates the entire transmitted spatial field. Unobserved light is charged. The ideal operator is $(I-R_y)(I-R_x)/4$, projecting on the sector odd about *both* axes. The first port must carry an image into the second. A single-mode fiber between the two can erase the required information.

A single stage with relative phase $\delta$ acts at its difference port by $(I-e^{i_{\rm imag}\delta}R_j)/2$. Put $C_j=\sin^2(\delta/2)$. An even input passes with power $C_j$, an odd one with $1-C_j$. This includes a fixed phase error. For programmed tests one can switch between $\delta=0,\pi$ with the prescribed joint frequencies. Use independent fresh errors across arrivals, or deterministic dwell fractions of the stationary Poisson flux if the records are pooled. The joint law of the two stages of a given photon matters. Require the same law on both images.

At the nominal setting use efficiency $\eta=1/2$ including optics and detector after the parity selection. Use independent additive dark mean $b=2\cdot10^{-6}$ per incident photon, e.g. 20 Hz at $10^7$ incident photons/s. Put $c_x=c_y=0.0005$ where $c_j=\mathbb E C_j$. For the local setting take $w=\mathbb E(C_x C_y)=c_x c_y$. In the control flip both stage assignments on the same fraction $0.0005$ of arrivals, so $w=0.0005$. Equivalently use a shuttered phase table with the four programmed combinations and fractions $1-c_x-c_y+w,c_x-w,c_y-w,w$. Residual apparatus errors count toward the **total** error law. A fixed and unobserved random phase through a whole run generally has different statistics.

**Live time.** One round has two independent Poisson batches each of mean $N=300{,}000$ incident photons. At the stated rate a batch takes 30 ms. One hundred rounds cost 60 million incident photons or 6 s of live illumination. An independent 100-round correlation control costs another 60 million. Budget separately any illumination during switching, source checks, preliminary tuning and detector characterization. No other records are needed to choose the larger count. Rapid programmed $\pi$ flips may be impractical at these duty fractions. Fixed small phases on each stage realize the local test. The control can instead use the specified Poisson dwell fractions with switches in shuttered gaps. In an optical emulation use the phase-gradient scale from D1 with a **circular** clear aperture. Power and visibility at each setting, pupil registration and shape, total transfer into a dark port and absence of timing leaks must be validated. A stalled or afterpulsing detector can change the test.

## 2. The prediction

Write $f(x)=2J_1(x)/x$ for the real disk transform and define
$$
       L=(1-f(2d))/2,\qquad q=(1-2f(\sqrt2 d)+f(2d))/4 .
$$
The unperturbed probabilities for passing the odd-odd test in the two ensembles **with the named stage errors** are
$$
       a=w+(c_x+c_y-4w)L/2,\qquad
       a'=a+(1-c_x-c_y)q .                                       \tag{Q1}
$$
Indeed the two marginal odd probabilities for a point are $(1-f(2|X_j|))/2$. The joint odd probability follows by averaging the product of the two parity projectors, using $\langle R_x R_y\rangle=f(2d)$. It is zero on A and $q$ on B. On A the averaged marginal odd probabilities are $L/2$, and on B they are $L/2+q$. On the four joint parity sectors the stage operators act by scalars, so add powers after multiplying the corresponding success probabilities. This gives (Q1). A global flip can greatly increase the count variance without changing the contrast.

Record one integer per batch. Order the higher total as B, breaking ties by an independent fair coin. The nominal means are $\lambda_A=N(\eta a+b)$ and $\lambda_B=N(\eta a'+b)$.

| Protocol | Mean A | Mean B | Probability of correct order | 95% prediction interval in 100 rounds |
|---|---:|---:|---:|---:|
| Local | 1.79607 | 7.84602 | $[0.97897430,0.97897431]$ | 95 to 100 |
| Common flips | 74.44027 | 80.49022 | $[0.68642863,0.68642864]$ | 59 to 78 |

The intervals are separate shot-noise predictions. The variance of the count difference is $\lambda_A+\lambda_B$. We evaluate the win probability by summing two independent Poisson masses over strict order and half of ties, with the rational tail control of D4 §3. The amplitudes use the alternating series in D9 through order 18 and its next term. See [square_test.py](square_test.py). No fitted parameter from the test sample enters the prediction.

## 3. Ideal camera ceiling including preparation errors

In addition to the nominal case, take the following simultaneous tolerances. Within each square each weight may differ from $1/4$ by a **relative** amount $\epsilon\le4\cdot10^{-4}$, with weights summing to one. Points can move or be smeared by at most $\delta=10^{-4}$ in the units of $X$. This includes actual densities by moving each point a little inward and replacing it by a small disk within the allowed support. Each actual mean batch size is in $N(1\pm\delta_N)$ with $\delta_N=10^{-4}$. The camera may know both source laws and the two corresponding mean fluxes. The hidden fair swap is drawn independently of its information. No other mark is correlated with the order.

Let $H$ denote the $L^2$ distance of square roots of probability densities, with no factor $1/\sqrt2$. For the two nominal ensembles $H^2<4.788\cdot10^{-8}$ by [AIRY](AIRY.md). Shifting a point by $v$ changes its camera square root by norm at most $|v|/2$. This follows from the reverse triangle inequality, unitary focal propagation and $\int(t\cdot v)^2d\lambda=|v|^2/4$. For coupled mixtures the same estimate holds in rms by applying the reverse triangle inequality in the mixture variable before integrating over positions.

To bound the weight change let $F_i$ be the four normalized focal **amplitudes**, $\bar F$ their average and $p$ the average of $|F_i|^2$. The perturbed density $p'$ is at least $(1-\epsilon)p$. Subtract $|\bar F|^2$ from each intensity in the weighted difference since the weight changes sum to zero. Cauchy–Schwarz gives pointwise
$$
   |p'-p|\le2\epsilon\sqrt p
                    \left(\sum_i |F_i-\bar F|^2/4\right)^{1/2}.
$$
The integrated variance about $\bar F$ is at most the average squared distance to the unshifted point amplitude, hence at most $d^2/4$. Apply this before moving the points. Therefore an upper bound for the perturbed single-photon distance is
$$
      H_*=\sqrt{4.788\cdot10^{-8}}+\delta+
                                      \frac{2\epsilon d}{2-\epsilon}.
$$
For a pair of Poisson intensity measures corresponding to individual batches the squared distance of their square roots is at most $N x$, with
$$
         x=(1+\delta_N) H_*^2+\delta_N^2/(1-\delta_N).
$$
Indeed the squared difference of the square roots of the two fluxes adds separately to their geometric mean times the squared single-photon distance.

The affinity of Poisson records is the exponential of minus half the squared root-intensity distance, by integrating over the positions and summing the series in the count. Swapping two independent batches squares that affinity. Hence even with knowledge of the model and **any** decision rule on both ideal position records, the probability of success is at most
$$
                  \frac12+\frac12\sqrt{1-\exp(-2N x)} .           \tag{Q2}
$$
This is the TV bound by Cauchy–Schwarz. At nominal preparation set $x=4.788\cdot10^{-8}$. The two ceilings at the stated $N$ are 0.5842 nominal and 0.664 perturbed, rounded out. The script also checks that (Q2) at $86N$ nominal is below 0.97897430 and at $9.3N$ perturbed below 0.902. It uses an odd Taylor lower bound for the negative exponential after dividing the argument by eight, then raising to power eight. The ratios compare nominal mean exposure units at the same allowed tolerances for a **two-image order test**.

## 4. Optical power with simultaneous imperfections

Use independent Poisson outputs with the commanded preparation bounds, common $\eta\in[0.45,0.55]$, additive dark count per nominal incident opportunity at most $3\cdot10^{-6}$, and
$$
        0\le c_x,c_y\le0.001,\qquad w\le2\cdot10^{-6}.
$$
These are for the local trial. The additive mean is common within a round, or scales with the same fractional flux changes as the optical counts. Allow also a residual error of norm at most $2\cdot10^{-4}$ in the complex field delivered to the counted port before the common efficiency. This error is measured against the two specified stage operations on each normalized point input. An rms bound over independent optical fluctuations suffices. This is a stringent field tolerance separate from the two stage extinctions. It is an assumption, not inferred from a deep single-stage null.

Let $c=0.001$, $a_*=2\cdot10^{-6}+cL$, $s=2\cdot10^{-4}+\delta/2$. On every A input the modeled power is at most $a_*$, since for one axial direction the marginal term is $(c_j-2w)L$. B inputs have equal power at most $a_*+q$. Changing weights can reduce the difference in (Q1) by at most $\epsilon c L$ since both marginal coefficients $c_j-2w$ are in $[-c,c]$. On using the placement and residual field bounds the root powers change by at most $s$ by the triangle inequality. Thus before efficiency the difference is at least
$$
         D=(1-2c)q-\epsilon c L
                    -2s(\sqrt{a_*}+\sqrt{a_*+q})-s^2 .
$$
Define $V(t)=0.55(\sqrt t+s)^2+3\cdot10^{-6}$. The smaller detected mean is at most $B_*=N(1+\delta_N)V(a_*)$ and the gap at least
$$
       G_*=N\left(0.45D-\delta_N(V(a_*)+V(a_*+q))\right)>0.
$$
The code gives $B_*<4.137$ and $G_*>4.633$. Comparing counts is the maximum-likelihood decision for a fair swap of two fixed ordered Poisson means. Its success is smallest at the maximum base $B_*$ and minimum gap $G_*$. Indeed thinning both records by the ratio of the smaller to larger gaps and adding independent common-rate Poisson counts generates these harder laws. Rational evaluation gives success $>0.902$ at this joint endpoint. The bounds apply conditionally for any fixed apparatus within the model. Hidden coupled drifts choosing different laws within one round would need a separate analysis.

## 5. Blinding and a falsifiable criterion

Use 100 independent fair swaps in the local test. Allow all prior data and the best possible direct camera rule, but commit each answer before the next round. The conditional win probability is at most 0.664 in the camera model. By sequential coupling with independent uniforms, a binomial with parameters 100 and 0.664 dominates the score. **At least 82 correct** has null probability below **0.000406**. The lower binomial comparison at 0.902 gives power above **0.9963**. No early stopping, deletion of ties or selection after seeing both noise conditions is allowed. Keep the correlation control separate. An independent detector calibration and checks on the hidden source specification are necessary for interpreting a win. If the absolute placement, weight or brightness tolerance cannot be validated, the camera ceiling in this version cannot be used.

See [LAB.md](LAB.md) for the private order key, recorder and scorer. Printed means and percentages round for presentation. The script uses worst-case rational bounds.

**Prior apparatus.** [Ang, Nair and Tsang, Fig. 3](https://arxiv.org/pdf/1606.00603) already give a two-stage reflection interferometer for estimating a separation vector. Their second stage uses the first symmetric output. Here the second stage uses the antisymmetric output. The fourth-order square contrast, blindness to lower moments, all-camera certificate and switch of the within-photon error correlation are the points of the proposed measurement. The interferometers themselves are prior art.

