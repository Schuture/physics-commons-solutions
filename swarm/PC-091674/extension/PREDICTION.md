# A blinded test of the noise prediction

**Computer-assisted, conditional forecasts with finite-sample error control.** This is a preregistration proposal. No observation has been made. The plan produces two results with distinct meanings.

* Use [EXPERIMENT.md](EXPERIMENT.md), including the fitted matrix and the failure rule, to test recovery of the unknown coefficients. The factor **3.15** there is a rigorous lower bound on a ratio of necessary to sufficient worst-case counts.
* On the **same records** use the fixed linear estimates below to measure the photon cost as a function of the error correlations. Their exact variance scales as $1/N$ and can be estimated from just the counts. In the nominal model the forecast at order four is **37.72** for a camera of matched efficiency divided by the mode receiver, and **7.64** for global resets divided by local errors. The first ratio would be **18.80** with ideal camera detection. These are predictions for two specific instruments and data reductions. They are neither estimates of an unrestricted quantum optimum nor error bars for the 3.15 guarantee.

## 1. Controlled images and change of error law

In units of the known support use
$$
 d\mu_\pm(u)=(1\pm\tfrac34 T_4(u))\frac{du}{\pi\sqrt{1-u^2}},
 \qquad T_4(u)=8u^4-8u^2+1 .
$$
The first three coefficients agree, the fourth differs by $315/256$ (compare the leading coefficients or integrate the polynomial). Thus identifying a centroid, width, or skew cannot distinguish the two. The integrable endpoint behavior can be synthesized by scanning $u=\cos\theta$ with dwell proportional to $1\pm0.75\cos(4\theta)$ on $[0,\pi]$. A particularly simple exact quadrature control is to use $\theta_i=(i+1/2)\pi/32$, $i=0,\ldots,31$, with weights $(1\pm0.75\cos4\theta_i)/32$. It gives the same polynomial averages through degree 59, by summing the first 63 cosine harmonics. All target and truncated response calculations below stay within this degree after multiplying by the tilt. The tail bounds apply to these discrete profiles too. Do not let the scan order or the illumination label enter the data reduction. Randomize block order and blind the sign. A single controlled profile tests the ratio. Alternating the two signs tests whether the recovered contrast is genuine.

Take the nominal conditions in (E1), a total of $N=10.65\cdot10^9$ incident photons in the mode experiment divided as there, and $N$ on the camera for the same scene. The matched camera has $\eta_D=0.5$, 512 contiguous bins of width $1/16$ over $[-16,16]$, an independent Poisson dark rate per bin of $d_D=2\cdot10^{-8}$ per incident photon, and an equal-time independent shutter record to estimate the dark offset. The camera outside the window is ignored with its photon cost paid. A perfect-detection control uses $\eta_D=1$, no dark, the same bins. It is a mathematical comparison. The camera in the separate *converse* has infinite field and no bins.

**Switch the correlations.** On a second mode run, each with its own references, replace independent local error power $c_1=c_2=0.0005$ by $c_1=c_2=0$ and $f=0.001$. With probability $f$ randomize both path labels, e.g. replace both relative phases by independent uniform angles on that common event. The phase average dephases each equal-power input and gives $1/4$ at every output in every setting. This can be emulated with a programmed deterministic fraction $f$ of the live time and four independent-sign combinations of phase offsets $0,\pi$. For the local condition, visit all four independent combinations of the smaller phase errors in EXPERIMENT §1. Randomization laws refer to the **total** disturbance, including residual hardware errors. Hidden correlated leakage can wash out the contrast. Never use event labels in inference.

The single-stage mean dark probability at zero, with intentional tilts off, is the same, $0.0005$. The joint probability changes from $c^2$ to $c/2$. In a separate on-axis check of $10^8$ photons per condition, no taps on the test port and 20 Hz dark at $10^7$ photons/s, the predicted single-stage count is 25,200 per condition if that marginal is measured with one detector. The predicted double-dark counts are **212.5 versus 12,700**, including the dark offsets. For the observed double-dark ratio the conservative 95% interval is $[39.34,111.50]$ about a mean-rate ratio of $59.76$. This inexpensive check can reject the independent-error assumption before attempting the full inverse problem. If single-stage and double-dark checks are done separately charge $4\cdot10^8$ diagnostic photons. They are not used by the reconstruction.

**Costs.** One sign with the two mode conditions and one matched camera record uses $31.95$ billion incident photons. At the example flux this is 3,195 s of live time plus 1,065 s of camera shutter time. Both signs with completely fresh references cost twice this. Add 40 s for the four diagnostics. Instrument setup, motion and resetting times are separate. A high-throughput camera can shorten its exposure if its per-photon noise is rescaled in the formula. Use unsaturated linear, photon-resolving data, or revise the noise model if there is appreciable read noise, dead time, inter-pixel coupling, pulse bunching or other excess variance. These are proposed settings and acceptance checks. The numerical technology assumptions are not a claim of turnkey feasibility.

## 2. What is measured

For either arm let $C_i$ be independent Poisson counts of mean $N p_i$, where $p_i$ includes allocation and loss. Consider a fixed estimator $b+\sum_i w_i C_i/N$ with vector $w_i$. Set
$$
 B=\|\mathbb E\widehat\beta-\beta\|,\quad
 V=\sum_i p_i\|w_i\|^2,\quad U=\sum_i p_i\|w_i\|^4,\qquad
 \widehat V=\sum_i\|w_i\|^2 C_i/N .
$$
Then
$$
 {\rm MSE}=B^2+V/N,\quad N_{0.1}=\frac{V}{0.01-B^2},\qquad
 \mathbb E\widehat V=V,\quad {\rm Var}\,\widehat V=U/N .           \tag{P1}
$$
Here $N_{0.1}$ is the exposure for this image at fixed proportions, meaningful for $B<0.1$. A measured $\widehat V$ tests the variance slope. Bias should be checked separately against blinded known inputs. A single squared reconstruction error is a poor proxy for expected loss.

**Mode arm.** Use $Y$ and the matrix in EXPERIMENT. For this fixed-gain test retain the nominal slopes and use all five reference exposures for an additive correction
$$
 \widehat\beta_{\rm lin}=Y_{\rm scene}
          -\sum_i (N_i/N_t)[Y_i-T(u_i)],\qquad N_t=\sum_i N_i .
$$
Thus the $w$ vectors are the normalized port weights times $3N/N_s$ for the scene and $-3N/N_t$ for references, with no data-selected gains. This auxiliary test is more sensitive to gain misspecification than (E2). For the global reset law refreeze the weights **before** measurement. In units of $1/1000$ the first two rows (repeated twice) and the two odd rows (each followed by its negative) are
$$
 (0,227611,0,72344639),\quad (0,787387,0,784147),\quad
 (18713,0,2564374,0),\quad (1601587,0,-2417810,0).
$$
They are obtained from the nominal polynomial response evaluated under the changed law by multiplying the original $W$ on the right by the inverse fitted slope in unnormalized coordinates, then rounding. The code uses these new weights for the change-of-correlation forecast. The separate robust theorem does not include $f=0.001$.

**Camera.** The following algorithm specifies the exact frozen weights. The table of bin centers is implicit in the edges. Let $P_i(u)$ be the rational approximations to the ideal bin probabilities given in §4. For an order $m\le4$ form $C_{ij}=[T_j]P_i$, $j=0,\ldots,m$. With $C_+$ the nonconstant columns, let $H_{ij}$ be $C_{ij}/C_{i0}$ rounded to the $10^{-24}$ grid, $j>0$. Take $T_{ij}=[T_i]P_j^{\rm Legendre}$ for $1\le i,j\le m$ using ordinary Legendre polynomials. Compute
$$
 W_D=H(C_+^\top H)^{-1}T
$$
and round its entries to the $10^{-9}$ grid. All rounding here is nearest with ties to even. The actual estimator in raw Legendre units has offset $[T_0]P_j^{\rm Legendre}-(C_0^\top W_D)_j$ and adds $W_D^\top(C_{\rm scene}-C_{\rm shutter})/(\eta_D N)$. Finally multiply by the Legendre normalizations. The inversion is nonsingular by exact arithmetic. The control gets the assumed optical response for free. The estimate $\widehat V$ uses **both** scene and shutter counts with positive squared weights.

## 3. Prediction intervals and reading the result

For each ratio $V_D/V_Q$, the code encloses both $V$'s and the $U$'s. With probability at least 0.95 the ratio of the two measured slopes lies in
$$
 \left[\frac{V_D-\sqrt{40 U_D/N}}{V_Q+\sqrt{40 U_Q/N}},
       \frac{V_D+\sqrt{40 U_D/N}}{V_Q-\sqrt{40 U_Q/N}}\right].   \tag{P2}
$$
This uses two Chebyshev inequalities and a union bound. The denominator lower bound is checked positive. Identical arithmetic with the two means as their Poisson variances gives the double-dark diagnostic interval. These are **pre-data prediction intervals per comparison**, with no normal or large-count approximation. They cover shot fluctuations conditional on the specified stationary rates. They do not include model or manufacturing uncertainty. No joint 95% claim over all rows is made.

| Test profile and comparison | Exposure ratio from (P1) | Predicted variance-slope ratio | 95% band for its observed ratio |
|---|---:|---:|---:|
| $+$, matched camera / local | 37.724 | 37.724 | 36.97–38.51 |
| $+$, perfect detection in the binned camera / local | 18.796 | 18.796 | 18.43–19.18 |
| $+$, global reset / local | 7.637 | 7.637 | 7.43–7.85 |
| $-$, matched camera / local | 42.264 | 42.264 | 41.42–43.15 |
| $-$, global reset / local | 8.429 | 8.429 | 8.20–8.66 |

For the $+$ profile the fixed estimates reach expected total MSE 0.01 at approximately **2.320 billion** entering photons (local mode, references included), **17.717 billion** (global reset), **43.606 billion** (ideal binned camera) and **87.521 billion** (matched camera). To directly operate all receivers at this risk, scale the exposures accordingly, preserving fractions and shutter ratios. At the smaller equal test exposure, (P2) probes the predicted variance law without a long camera risk run.

**Where to look.** For the $+$ profile the matched-camera to local **variance** ratios for orders 1, 2, 3 and 4 are about $0.00017,\ 0.0061,\ 0.131,\ 37.72$. In this scan we retain the first $m$ outputs of the *same* deliberately attenuated four-coefficient receiver, and refit the camera weights at each order. The advantage becomes visible at **four** in this protocol. This is not a claim of optimal crossover among redesigned lower-order receivers. The fourth coordinate is where the camera must extract a very weak even signal by subtracting lower angular structure. The double-dark channel has separated the product optically.

## 4. Reproducing the enclosures

[forecast.py](forecast.py) uses exact rational formulas. Averages under the test density follow by multiplication by $1\pm 3T_4/4$ and the arcsine moments $\binom{2j}j/4^j$ at even orders $2j$ (odd ones vanish). Mode rate errors are bounded in EXPERIMENT. For each coordinate add the weighted absolute errors to the modulus of its estimated mean discrepancy, or subtract down to zero for a lower bound. Square, apply the normalization and sum. Apply the same absolute-value rules directly to $V,U$. Bounds are rounded outward in [verification.txt](verification.txt).

Here is the error analysis for [camera_bins.py](camera_bins.py). In diffraction units the primitive relative to zero of $\pi$ times the point intensity is
$$
 J(y)=\sum_{\substack{l\ge1\\l\ {\rm odd}}}
 (-1)^{(l-1)/2}\frac{2^l y^l}{l(l+1)!}
$$
by the series for $1-\cos 2y$. At bin edge $x=i/16$ expand $J(x-u/4)$ through $l=171$ and retain powers of $u$ through $M=15$. For $|x|+1/4\le X=16.25$ the sum of absolute omitted-power coefficients from $l>171$ is at most $e_t=2(2X)^{173}/174!$ by a geometric bound even after expanding the shifts. For the whole bin probability before truncating $l$, the remainder after Taylor expansion in $u$ through $M$ is bounded by
$$
 \frac{1}{16\pi}\frac{(1/2)^{M+1}}{(M+1)!}.
$$
Indeed the triangular Fourier representation bounds the absolute derivative of order $M+1$ of the shifted intensity by $2^{M+1}\Delta^{M+1}/\pi$. Combine the two edge errors $2e_t/\pi$ with the bin remainder. The implementation divides by a rational lower bound for $\pi$ from the alternating arctangent series in $\pi=16\arctan(1/5)-4\arctan(1/239)$ (verified by the tangent addition formula and quadrant). Use the relative interval width times one for this normalization since a probability is at most one. Each stored coefficient is rounded to $10^{-30}$. This gives absolute error at most $1.451\cdot10^{-20}$ per bin. The calibration matrix is a definition of the printed procedure, so the only statistical approximation is in predicting its means, controlled by the above error. The ideal detection binned camera has **uniform** bias at most 0.005151 and variance times incident count at most 630,340,964 by the same Bernstein bound as EXPERIMENT. Thus 63,201,769,093 photons suffice at total MSE 0.01 in that ideal binned control.

## 5. Data files

Run from the directory containing `submission/`:

```sh
python3 -B submission/readout.py local.csv --camera camera.csv --correlated reset.csv
```

The two optional switches can be omitted. Mode CSVs have no header, six rows labeled `scene`, `+1`, `+0.7`, `0`, `-0.7`, `-1` in that order, each followed by eight nonnegative integer counts in the order of EXPERIMENT §1. Use the ledger there. The matched-camera CSV has rows `scene`, `shutter` each followed by the 512 integer counts from left to right. The shutter time is matched, with the camera budget $N$ as above. The worksheet reports both (E2) and the linear control on the local record and gives the ratio estimates. It does not infer that a dataset satisfies (E1).
