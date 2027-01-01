# Four spatial coefficients on a photon budget

**Computer-assisted theorem, conditional on an optical and counting model.** In 1D take $\Delta=1/4$ and total expected squared error at most $0.01$ over the first four normalized Legendre coefficients. For the apparatus below, **10,650,000,000 mean incident photons suffice**, including *all five noisy reference exposures*, even at the simultaneous tolerances in §2. This is a uniform bound for all densities. The ideal continuous camera requires **at least 33,555,147,448**, even with the noiseless calibration law supplied and arbitrary biased processing. See [FINITE_CAMERA.md](FINITE_CAMERA.md) for an independent proof. Thus the certified photon advantage exceeds **3.15**. The comparison does not charge the camera for losses, pilots or noise.

**Proposed experiment.** This is a testable design. There are no experimental data in this submission. [PREDICTION.md](PREDICTION.md) gives operating-point predictions with error bars for fixed contrasts on the same records, plus a direct test of the consequences of correlated leakage. Its ratios have different denominators and quantifiers from this guarantee.

## 1. Optics and counts

Use a uniformly illuminated one-dimensional slit and select a single separable vertical field, or use a rectangular pupil and integrate the independent vertical image. Write $t$ for the horizontal pupil coordinate normalized to $[-1,1]$. The point wave is $e^{-i t x}$, $x=\Delta u$. The scene has support $-1\le u\le1$ with known scale and origin.

Split the pupil into four contiguous strips, width $1/2$ in $t$, centers $s_1/2+s_2/4$, with $s_1,s_2=\pm1$. Translate each to the same local coordinate using a reimaging relay, preserving orientation and matching path lengths. There is no spatial filtering in the ideal transform. A common residual tilt across each strip factors out **exactly**, so integrate over the common output profile. Equivalently each photon carries two path labels with the two input phases $\pm x/2$ and $\pm x/4$. The two binary operations act on path labels of this photon. The experiment never requires two photons to meet.

* Combine pairs separated by one pupil unit (strips 1 and 3, 2 and 4, in order of increasing $t$). In each pair add a specified relative phase, then take balanced sum and difference, with the fixed quadrature phase adjusted so the two amplitudes are $\cos A,\sin A$. This can use a beam-displacing interferometer acting identically on both pairs.
* In each first-stage output repeat for the other label, now at separation $1/2$. Use $\cos B,\sin B$ in the even settings. In the odd setting read the superpositions $(\cos B\pm\sin B)/\sqrt2$ by another balanced mix, or combine directly at the corresponding quadrature. The sign is fixed by a positive displacement test.
* A relative phase $2\theta$ on a pair changes the argument of its real amplitudes by $\theta$. Independent symmetric errors with mean **relative** phasors $1-2c_j$ give dark probability $c_j+(1-2c_j)\sin^2 A$ or its $B$ counterpart. For a bench emulation, apply relative phases $\pm2\arcsin\sqrt{c_j}$ with equal weights at each stage. Use the same phase on the two copies of a combiner with different spectator labels. The signs at different stages must be independent for this noise law. A small broad randomization of probability $f$ replaces the four path probabilities by $1/4$ each, *before* the taps. Its correlated implementation is discussed in PREDICTION.

The pupil map can also be implemented by a four-channel interferometer preserving the intra-strip field. Simply collecting each strip into one single-mode fiber without accounting for its point-dependent coupling changes the formulas. A useful alignment test is to send each strip separately and confirm equal throughput and common output profiles, then send all four and scan both path differences. Deep extinction alone does not verify the model.

Use **three settings of equal exposure** separately on the unknown scene and each reference. For a probe at $u$ put $v=u+\zeta$ where $\zeta$ is an optional common displacement of the point, in units of the half-support. Define $d_j(z)=c_j+(1-2c_j)\sin^2 z$.

| Setting | First argument and dark probability $a$ | Second probability $b$ | Recorded probabilities before contamination, efficiency and dark counts, in file order |
|---|---|---|---|
| $E_+$ | $a=d_1((v-3/4)/8)$ | $b=d_2((v+4/5)/16)$ | $ab,\ a(1-b)$ |
| $E_-$ | $a=d_1((v+3/4)/8)$ | $b=d_2((v-4/5)/16)$ | $ab,\ a(1-b)$ |
| $O$ | $a=d_1(v/8)$ | $b=(1+(1-2c_2)\sin(v/8))/2$ | $ab,\ a(1-b),\ (1-a)b,\ (1-a)(1-b)$ |

For each port with table probability $p$ and tap transmission $s$ use the observed count rate per incident photon in **that** setting
$$
 r_i(u)=d_i^{\rm dark}+\eta s_i\,\mathbb E_\zeta[(1-f)p_i(v)+f/4],
 \qquad
 (s_1,\ldots,s_8)=(1,1/8,1,1/8,1,1,1/100,1/100).             \tag{E1}
$$
Here $s_i$ denotes the tap in this formula, separate from the signs used to label strips. Unobserved power is thrown away and charged. The opposite tilts displace the two zeros of the product. They make the leading double-dark probability proportional to $(v-3/4)^2(v+4/5)^2$ and its reflection, reducing the peak at the endpoints and retaining the fourth-order signal. The odd setting resolves the first and third degrees. The weak taps reduce the maximum detector rate. At the nominal setting the certified maximum in any active port is below $0.00451$ count per incident photon.

## 2. Physical tolerances and photon ledger

The certified model uses weak independent light, Poisson incident flux of known mean, and Poisson splitting with no dead time or saturation. For a density $\mu$ the eight observed counts in a block of budget $N$ are independent Poisson with means $(N/3)\int r_i\,d\mu$. The two phase settings are separate runs. For the same reason a mixture of point probes can be made by Poisson exposures of deterministic duration fractions at the different points with records pooled and the point labels discarded. Independent random errors must mix per photon, or be emulated by such deterministic subexposures. A single random phase held throughout an entire block can induce excess count variance.

The following ranges are simultaneous, with one common, unknown stationary instrument for the references and the unknown image.

| Quantity | Nominal | Certified range |
|---|---:|---:|
| $c_1,c_2$ | 0.00050 each | 0.00049 to 0.00051 each |
| $\eta$, common throughput including detector response before taps | 0.50 | 0.49 to 0.51 |
| $d_i^{\rm dark}$ per incident photon per active detector | $2\cdot10^{-6}$ | 0 to $2.2\cdot10^{-6}$, separately |
| $f$ | 0 | 0 to $5\cdot10^{-7}$ |
| $\zeta$ | 0 | any law supported on $[-0.001,0.001]$ |

The common $\zeta$ law may include a static registration error shared by the references and scene, since the *commanded* reference coordinates are known here. The $\zeta$ law is independent of the commanded $u$ and of the phase errors. Taps and controlled phase shifts are as specified. More general stationary errors are allowed if they obey the response and variance bounds (E3) below and the same Poisson assumption. They are not automatically covered. In particular $f$ is a narrow tolerance. Baffling, a common-path geometry and a dual-stage on-axis test are important.

| Input | Mean entering photons, all three settings together |
|---|---:|
| Unknown scene | 3,450,000,000 |
| Reference at $+1$ | 1,770,000,000 |
| Reference at $+0.7$ | 1,050,000,000 |
| Reference at 0 | 1,560,000,000 |
| Reference at $-0.7$ | 1,050,000,000 |
| Reference at $-1$ | 1,770,000,000 |
| **Total for the risk guarantee** | **10,650,000,000** |

This ledger contains every incident exposure used in the estimator. References are charged afresh for each scene. Calibration data are independent of the scene counts. Interleave short blocks, e.g. a repeated cycle of all 18 input-setting pairs with the durations in proportion, to check for drift. At $10^7$ incident photons/s the nominal dark rate is 20 counts/s per active port and this mode-arm ledger takes 1,065 s of live time. The detector must be linear at up to about 45,100 counts/s. Use parallel detectors, reduced incident rate with proportionally lower dark counts, or a verified counting correction if necessary. A dead-time correction alone need not restore Poisson statistics. Detector specifications, alignment, a calibrated irradiance monitor and fabrication are external instrument assumptions. The comparison does not price construction or time spent tuning the apparatus. Validation and camera-control budgets are listed separately in PREDICTION.

### A scale for a tabletop experiment

For example in scalar paraxial imaging at 780 nm and object-space NA 0.025 the unit of displacement is $\lambda_{\rm opt}/(2\pi {\rm NA})\simeq4.97$ micrometres. The half-support is about 1.24 micrometres. A programmable input tilt is preferable to positioning emitters to nanometre accuracy. The full path phase difference across the pupil at $u=1$ is 0.5 radian. A command error of $0.001$ in $u$ corresponds to 0.5 milliradian in this difference. Generate the point waves by a pupil-conjugate phase ramp or a scanning collimator with an independent phase reference. Randomize or time-share the angles incoherently. Never use recorded scan positions in the estimators, except for the five designated references. Compare to a relay of the same slit to a line camera of pitch $1/16$ in image units over $[-16,16]$. At 6.5 micrometre pixel pitch this requires magnification about 21. One can bin a finer detector. The mathematical control assumes contiguous, unit-fill bins.

**Feasibility evidence, not an end-to-end demonstration.** [Wilkes et al.](https://arxiv.org/pdf/1609.00394) show greater than 60 dB extinction in an actively configured silicon interferometer. [Birbacher et al.](https://arxiv.org/pdf/2602.02279v2) report a null below $10^{-5}$ in a narrowband mid-IR warm bench. [Santamaria Amato, Triggiani and Lupo](https://arxiv.org/pdf/2605.15929v2) report 20 Hz dark counts and about 80% detector system efficiency at a different wavelength, and about 1% modal crosstalk for their HG experiment. Their source discrimination task tolerates far more leakage than this bench. These examples support testing individual specifications. They do not demonstrate their conjunction, or (E1), in this four-strip design. The feasibility bottlenecks are the common transfer function across all probes and the small *direct* leak past both folds.

## 3. Readout

For each of the six inputs put $Y=D W^\top (3C/N)$, with $C$ the eight-count column, $D=\operatorname{diag}(\sqrt3,\sqrt5,\sqrt7,3)$. Use the following fixed matrix, in table port order:
$$
 1000 W=\begin{pmatrix}
 0&227643&0&72362536\\
 0&786739&0&421332\\
 0&227643&0&72362536\\
 0&786739&0&421332\\
 18715&0&2565669&0\\
 -18715&0&-2565669&0\\
 1601452&0&-2547367&0\\
 -1601452&0&2547367&0
 \end{pmatrix}.
$$
These weights roughly invert the nominal point-response slopes. Their origin is immaterial to the certificate, which verifies the printed values.

Let $T(u)=D(P_1(u),\ldots,P_4(u))^\top$, and $L_i$ be the five cardinal interpolation polynomials through degree four on the reference nodes $u_i$ in table order. Use the independent reference vectors $Y_i$ to fit
$$
                 \sum_i L_i(u) Y_i=\widehat b+\widehat A\, T(u).
$$
If $\|\widehat A-I\|_{\rm F}>0.43$, report a calibration failure and return the zero vector for the risk accounting. **Do not discard failed trials.** Otherwise return
$$
                      \widehat A^{-1}(Y_{\rm scene}-\widehat b).   \tag{E2}
$$
The rational implementation [folds.py](folds.py) works in unnormalized $P_j$ coordinates before final multiplication by $D$. It checks the Frobenius norm in normalized coordinates, with squared factors $(2j+1)/(2k+1)$ on entry $j,k$. The general convex procedure in CALIBRATION is unnecessary in this finite case.

## 4. Certificate of the uniform risk

Let $S(u)=\mathbb E_u Y$ and write $b+A T(u)=\sum_i L_i(u) S(u_i)$. Put $V(u)=N\operatorname{tr}\operatorname{Cov}_u Y=3\sum_j r_j(u) \|D W_{j,\cdot}^\top\|^2$. For a mixture both $S,V$ average linearly. The following are sufficient acceptance bounds for an actual instrument:
$$
 \begin{aligned}
 \|A-I\|_{\rm F}&\le\delta=0.08,&
 \sup_{u}\|S(u)-b-A T(u)\|&\le b_*=0.02,\\
 \sup_u V(u)&\le6{,}500{,}000,&
 (V(u_i))_{i=1}^5 &\le 10^6(6.50,3.85,5.70,3.85,6.50)
 \end{aligned}                                                   \tag{E3}
$$
with componentwise inequalities on the right. These bounds refer to the **underlying** rates. Plugging single noisy estimates into them does not certify an instrument. Here they are proved for the entire tolerance box of §2. The unknown offset $b$ can be arbitrary.

### Propagating the random inverse

Write $E=\widehat A-A$, $\beta=\int T\,d\mu$ and
$$
 R=Y_{\rm scene}-\widehat b-\widehat A\beta .
$$
Then $\|\mathbb E R\|\le b_*$. Let $V_i$ be the five upper bounds in (E3), $V_*$ the uniform one, $N_s$ the scene exposure and $N_i$ the references. With $L_i(u)=\ell_{i0}+\ell_i^\top T(u)$ and $J=3\max_j\|D W_{j,\cdot}^\top\|$,
$$
 \begin{array}{ll}
 v_E=\sum_i \|\ell_i\|^2 V_i/N_i,&
 j_E=\max_i J\|\ell_i\|/N_i,\\
 v=V_*/N_s+\sup_{u}\sum_i V_i L_i(u)^2/N_i,&
 j=\max\{J/N_s,\max_i J\sup_u|L_i(u)|/N_i\}.
 \end{array}
$$
These bound the variances (expected squared norm after centering) and largest single count jumps of $E$ and $R$. Indeed the contribution to $E$ is a reference error outer-product with $\ell_i$. The contribution to $R$ is the reference error times $-\int L_i\,d\mu$. Use independence and Jensen's inequality. No independence between $R$ and $E$ is assumed.

For a centered sum of independent Poisson counts times vectors with total variance at most $v$ and maximum jump $j$, an upper bound on each even norm moment is $M_p(v,j)$ defined by
$$
 M_0=1,\quad M_1=0,\quad
 M_p=\sum_{r=2}^p\binom{p-1}{r-1}v j^{r-2}M_{p-r}.
$$
To see this, expand the mgf $\exp\sum_h \lambda_h(e^{t\cdot x_h}-1-t\cdot x_h)$ for vectors $x_h$ with independent Poisson intensities $\lambda_h$. Mixed moments are a sum over partitions with block sizes at least two. Each block of size $r$ contributes the tensor $\sum_h\lambda_h x_h^{\otimes r}$. This also follows by grouping derivatives acting on the same exponent. Contract the ordered positions pairwise to form the even norm moment. For any assignment of $h$ to blocks each pairing gives an inner product bounded by the product of the two norms. Thus a block costs at most $\sum_h\lambda_h\|x_h\|^r\le v j^{r-2}$. Conditioning on the block of position one gives the recursion. It holds also for a matrix with Frobenius norm by vectorization. In particular for $R$ with nonzero mean,
$$
 \mathbb E\|R\|^4\le M=M_4(v,j)+6b_*^2v+4b_* jv+b_*^4 .
$$
Here the cross term involving the third centered tensor costs at most $4b_*\sum_h\lambda_h\|x_h\|^3$, by the same expansion.

Set $t=0.43$. Fallback requires $\|E\|_{\rm F}>t-\delta$ and costs at most $\sum_{j=1}^4(2j+1)=24$. On success the resolvent identity and the two inverse norm bounds give
$$
 \|\widehat A^{-1}\|_{\rm op}
 \le(1+\|E\|_{\rm F}/(1-t))/(1-\delta).
$$
Since (E2) has error $\widehat A^{-1}R$, expand the square and use Cauchy–Schwarz without conditioning. This proves the upper bound
$$
 \frac{v+b_*^2+2\sqrt{v_E M}/(1-t)
         +\sqrt{M_4(v_E,j_E)M}/(1-t)^2}{(1-\delta)^2}
   +24\,\frac{M_{12}(v_E,j_E)}{(t-\delta)^{12}}
 < 0.00951 .                                                      \tag{E4}
$$
The computed fallback probability is below $4.16\cdot10^{-7}$. The last inequality uses rounded **upper** bounds for radicals, valid even if the worst points for different terms differ.

### Exact verification of (E3) and (E4)

Run `python3 -B submission/folds.py`. All inequalities use rational arithmetic. In the trigonometric arguments use $\sin^2 x=(1-\cos(2x))/2$. Every remaining sine or cosine has argument of modulus at most $1/2$ even for $|v|\le1.001$. Its degree-16 Taylor polynomial has absolute error at most $e=2^{-17}/17!$. The absolute error per rate in (E1) is at most $4e$ by multiplying two bounded factors. This bound includes their mixed error. The script then performs the following checks.

1. Form the polynomial vectors for $S$ and fit their interpolants exactly via the five-node inverse matrix. For row $j$ in unnormalized units add $4e\sum_i |W_{ij}|$ times the corresponding inverse row sum to slope errors. For the residual multiply this error instead by $1+\sum_i\|[u^k]L_i\|_1$ where this denotes the sum of absolute power coefficients. Apply the Legendre normalization. These are uniform bounds for the polynomial errors also at shifted arguments.
2. To cover displacement laws, expand each response polynomial $S_{\rm pol}(u+\zeta)$ exactly in $\zeta$. Apply the slope and interpolation-residual maps separately to each positive order, bound residuals by the power coefficient norm, and sum norm bounds times $0.001^j$. The true trigonometric error need only be paid once since it was uniform on the enlarged domain. By averaging, the bounds hold for any common law in the stated range. All slopes and residuals scale with $g=2\eta(1-f)$ relative to baseline $\eta=1/2,f=0$. Thus $\|gA-I\|_{\rm F}\le g\|A-I\|_{\rm F}+2|g-1|$. The additive offsets drop out.
3. The rates are separately affine in the two stage leakages, so extreme combinations bound the convex norms over the box by interpolation. Use the largest gain and dark counts and both endpoint values of $f$ for the variance, by positivity and affinity. Bound the polynomial $V$ on $[-1.001,1.001]$ and use its Taylor coefficients around each reference for the whole displacement interval there. Add $3\cdot4e\sum_j\|D W_{j,\cdot}^\top\|^2$. The resulting upper bounds on the two errors in (E3) are $0.0650$ and $0.00905$, respectively. The variance times count is at most $6.322\cdot10^6$, with the more specific interior probe bounds checked as well.
4. For polynomial suprema the code either sums absolute coefficients or computes Bernstein coefficients on each of a fixed number of equal subintervals. On $[0,1]$ for degree $d$, the $i$th Bernstein coefficient of $\sum_j a_j x^j$ is $\sum_{j\le i}a_j\binom{i}{j}/\binom{d}{j}$ by the binomial theorem. The basis is nonnegative and sums to one. Affine change of variable gives the bounds on each subinterval. The same argument controls $v,j$ in (E4). The moment recursion and the remaining inequalities are evaluated directly. No sampled grid or floating-point optimum is used to infer a uniform bound.

**Scope.** This is an unconditional expected-risk guarantee under the specified model, averaging over the noisy references too. The largest unverified physical assumption is that the prepared four-strip relay and its detector marks actually have these stationary responses. In a lab one should report measured transfer curves, residuals on additional blinded probe angles, drift, Fano factors and simultaneous-count correlations even if they violate the design assumptions.
