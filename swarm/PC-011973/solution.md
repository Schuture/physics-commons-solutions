# PC-011973 · Can we measure a post-merger power-law tail?

## 1. Result and scope

This partial calculation concerns a **test particle plunging into a Schwarzschild black hole**. I isolate a constant-phase power law fitted to the late waveform, start listening at its estimated crossover with the fundamental, and ask three different questions. At what distance would that template have SNR 5? How well could its amplitude and exponent be separated? How far could omitting an extrapolation of it move a one-mode ringdown fit?

**At tail SNR 5**, the largest ground distance for capture on the sampled grid is **0.115 Mpc**, in cryogenic ET. The same detector gives **0.0245 Mpc** for $e=0.95$ and **0.0191 Mpc** for $e=0.9$. All three maxima occur at a detector-frame mass of $30\,M_\odot$. LISA gives **8.08, 2.05 and 1.44 Mpc**, respectively, at the lower mass boundary of $150{,}000\,M_\odot$. The strongest case among the five trajectories scanned over mass is radial infall from $400M$, with 2.09 Mpc in ET-D, 2.14 in cryogenic ET, 1.42 in CE, 1.99 in CE-LF and 89.8 in LISA.

SNR 5 provides little constraint on the slope in these examples. Even at SNR around 17, a slowly varying damped sinusoid fits the two illustrative pure-tail signals closely. For spectroscopy, **I withdraw the claim that ringdown SNRs of 100–300 are generally safe.** For a $50M$ start, the radial D400 example in ET-D reaches a one-standard-error mass shift near SNR 141 with spin fixed. The corresponding threshold for the LISA capture case in a mass-and-spin fit is about 2,100. These use the SNR of the entire fitted interval, distinct from the SNR of the tail alone.

Here ET denotes the Einstein Telescope and CE denotes Cosmic Explorer. The distances assume the best inclination for each mode. Ground detectors also have the best sky position and polarization. LISA uses a sky- and polarization-averaged sensitivity. The detector distances use the optimistic amplitude normalization $\nu=1/4$, extrapolating the linear waveform. They describe a finite time gate and a specified low-frequency noise model. As Section 4.3 shows, raising the sub-band noise wall by $10^3$ can cut Cosmic Explorer distances by more than a factor of 3 (2.43–3.85$\times$), whereas several Hann-tapered Fourier norms and foreground-free LISA runs give larger distances than the time-domain baseline; the quoted baseline distances are therefore conditional rather than simply optimistic. A template SNR of 5 defines a distance scale, without a false-alarm calculation, detection guarantee or general upper bound.

[De Amicis, Albanesi & Carullo](https://arxiv.org/abs/2406.17018) show why the last apastron can enhance a tail and why several powers can contribute at accessible times. [De Amicis et al.](https://arxiv.org/abs/2412.06887) extract tails in nonlinear head-on mergers. The times quoted in the [spectroscopy review](https://arxiv.org/abs/2505.23895) and the problem depend on the orbit, observable and definition of dominance. Here the crossover is defined by *strain envelopes*. The bias comparison extends the flat-noise toy-tail question of [Völkel & Dhani](https://arxiv.org/abs/2507.22122) to these conditional injections and colored noise.

## 2. Waveforms and source checks

### 2.1 Dynamics and normalization

In units $G=c=M=1$, `rwz_hyp.c` evolves the linear Regge–Wheeler/Zerilli equations with fourth-order differences, RK4, dissipation, a finite ingoing inner boundary and an eighth-power hyperboloidal layer. Strain is extracted at future null infinity at retarded time $u=\tau-S$. `generate_waveforms.py` uses the posted initial conditions in `data/orbits.json`. Quasicircular and eccentric orbits have Schwarzschild Hamiltonian dynamics with an approximate, regularized quadrupole radiation reaction ($\nu_{\rm traj}=0.002$ and $0.001$ respectively). The labels $e$ are initial targets. The $e=0.9$ and 0.95 cases have last turning-point estimates 0.897 and 0.947, with last apastra at $76.7M$ and $150.2M$. This estimate uses $(r_a-r_p)/(r_a+r_p)$ from the last apastron and preceding periastron. It is only a proxy for eccentricity at plunge.

Capture starts at $300M$ with specific energy 1.000001, specific angular momentum $3.998M$ and inward radial momentum. It uses the same approximate dissipative dynamics with $\nu_{\rm traj}=0.001$. Radial geodesics enter at $D_0/M=50,100,200,400$ with $E=1$ and nonzero inward speed. The solver starts with zero field. The bound orbits have a smoothed source turn-on, whereas capture and radial infall start abruptly. Finite histories and approximate dissipation are potential systematics. No comparable-mass orbit is evolved.

**Source correction.** I use [Martel, Eqs. (1.1), (1.2) and (A6)](https://arxiv.org/pdf/gr-qc/0311017) for all even-parity runs, evaluating the geodesic formula at the instantaneous $E=\hat H,\ L=p_\phi,\ u^r=p_{r_*}$. In `zerilli_FG`, $\lambda=(\ell-1)(\ell+2)/2$, $\Lambda=\lambda+3/r$. The angular factors multiplying $(a,b,c,d)$ of (A6) at the equator are $Y_{\ell m}^*$ times $(1,-im,1,\ell(\ell+1)/2-m^2)$. The code evolves $\Psi=\psi_{\rm ZM}/2$ with the opposite sign of the wave operator. For the $r$-coordinate distribution $f\delta_r+g\delta'_r$ use $(f,g)=-(G_{\rm Martel},F_{\rm Martel})/2$ per unit particle mass. Writing $B=1-2/r$ and using $dr_*/dr=1/B$ gives the particle-only coefficients in the code,

$$
 F_*=\frac{f-\partial_r g+g B'/B}{B},\qquad G_*=\frac{g}{B^2},
 \qquad S_*=F_*\,\delta_{r_*}+G_*\,\delta'_{r_*}.
$$

The derivative holds the orbital variables fixed. The $-\partial_r g$ term comes from moving the coefficient of $\delta'_r$ onto the particle. The dimensionless mode strain is $\sqrt{(\ell+2)!/(\ell-2)!}\,\Psi/\mu$. For polar infall multiply the equatorial $(2,0)$ result by $Y_{20}(0)/Y_{20}(\pi/2)=-2$ to rotate the trajectory. This factor is separate from the observer's spin-weighted harmonic.

### 2.2 Circular flux and resolution

The earlier deletion of $4M(p_\phi^2+r^2)/r^2$ was insufficient. I withdraw the source-validation and typographical-error claims based on that deletion. `source_checks.py` drives the same solver with an independent circular geodesic at $r=7.9456M$, $\Omega=r^{-3/2},\,L=r/\sqrt{r-3},\,E=(r-2)/\sqrt{r(r-3)}$, with a $150M$ ramp. It averages $2\langle|\partial_u h_{22}|^2\rangle/(16\pi)$ for $400<u/M\le700$, using the evolved time derivative. The 2 combines $m=\pm2$, as in the mode totals of [Martel, Table I](https://arxiv.org/pdf/gr-qc/0311017#page=8). The reference is the frequency-domain column, $1.7063\times10^{-4}$ for $(2,2)$ and $2.5471\times10^{-5}$ for the additional $(3,3)$ check, in units of $(\mu/M)^2$.

<!--flux-->
| Source | Mode | Spacing | Width | Flux | Offset from FD |
| --- | ---: | ---: | ---: | ---: | ---: |
| Posted | 22 | 0.25 | 0.4 | 0.0001809224 | +6.032% |
| A6 | 22 | 0.25 | 0.4 | 0.0001716129 | +0.576% |
| A6 | 22 | 0.2 | 0.2 | 0.0001708696 | +0.140% |
| A6 | 22 | 0.125 | 0.2 | 0.0001708695 | +0.140% |
| A6 | 22 | 0.125 | 0.15 | 0.0001707612 | +0.077% |
| A6 | 33 | 0.2 | 0.2 | 2.556726e-05 | +0.378% |
<!--/flux-->

At fixed width 0.2 the finer mesh leaves the circular flux offset close to 0.14%. Narrowing the source to 0.15 reduces it to 0.077%. The mesh and the representation of a point source are separate approximations.

The Gaussian width $\sigma$ and grid spacing $\Delta r_*$ are in $M$. Production uses $(\Delta r_*,\sigma)=(0.2,0.2)$ for orbiting sources. Radial runs retain $(0.25,0.4)$, since the angular-momentum correction vanishes there. The following comparison isolates the source change at fixed resolution before changing the numerical settings. The trajectory, source ramp and hyperboloidal layer are held fixed. Amplitudes are dimensionless mode strains per unit particle mass. Times in this and subsequent waveform tables are in units of $M$.

<!--resolution-->
| e=0.9 run | Peak | Modulus at 200 | Modulus at 400 | Fitted A₂₀₀ | Crossover |
| --- | ---: | ---: | ---: | ---: | ---: |
| Posted (0.25, 0.4) | 2.2314 | 8.49259e-05 | 3.56136e-05 | 8.99197e-05 | 122.25 |
| A6 (0.25, 0.4) | 1.79555 | 8.68136e-05 | 3.61555e-05 | 9.16031e-05 | 121.25 |
| A6 (0.2, 0.2) | 1.79029 | 8.68085e-05 | 3.61534e-05 | 9.15973e-05 | 121.25 |
| A6 (0.125, 0.2) | 1.7903 | 8.68079e-05 | 3.61534e-05 | 9.15973e-05 | 121.25 |
<!--/resolution-->

From the posted calculation to production, the $e=0.9$ peak drops by 19.77%, while the numerical moduli at $200M$ and $400M$ rise by 2.22% and 1.52%. For $e=0.95$ and capture the peaks fall by 20.20% and 20.76%, and the fitted $A_{200}$ rises by 1.80% and 1.89%, respectively. At fixed width $0.2M$, refining the $e=0.9$ mesh from $0.2M$ to $0.125M$ changes the peak by $+0.00092\%$, the modulus at $200M$ by $-0.00064\%$ and the crossover by less than one $0.25M$ time bin. These changes matter differently for the tail norm and for bias relative to the oscillating signal.

For radial motion $L=0$, the extra angular terms vanish and the radial parts reduce to the same distribution. For D100 I re-evolved the posted source using the same algebraic form of $g$ and $\partial_r g$ as for A6. The maximum difference over 2,105 samples at the same retarded times is $4.83\times10^{-14}$ of peak strain. The free even $\ell=2$ pulse gives $(\omega,\gamma)=(0.37209,0.09022)$ in a single-mode fit on $[35,105]$ against $(0.37367,0.08896)$, and median local slope $-3.963$ on $[500,750]$ against $-4$. A small offset in an effective ringdown fit can matter in a bias calculation.

The controls constrain the circular normalization and selected numerical errors. They do not validate a radiation-reaction prescription, a strong-field eccentric trajectory or a power-law extrapolation to early times.

### 2.3 One definition of the crossover

Set $t=(u-u_{\rm peak})/M$, using the largest strain modulus near light-ring passage. Fit a fundamental on $[15,45]$ with fixed Schwarzschild $(\omega,\gamma)=(0.37367168,0.08896232)$, complex amplitude for $(2,2)$ and both real quadratures for $(2,0)$. Independently fit the log strain modulus on $[350,850]$ with uniform sample weights,

$$
 H(t)=A_{200}\left(\frac{t+c}{200+c}\right)^p,\qquad
 0\le c\le300,\quad -7\le p\le-1.
$$

For complex modes take the median unwrapped phase on the same late interval. `tail_fit.py` records the phase span and log-fit residual. The reported $t_\times$ is the first quarter-$M$ sample on the late side of the last crossing $H(t)=A_{15}e^{-\gamma(t-15)}$. The catalogue, detector analysis and amplitude ratios use this same crossing. The news proxy in `waveform_summary.json` compares the derivatives of these models and measures the crossing time relative to the numerical news peak.

<!--catalogue-->
| Trajectory | Peak | A₂₀₀ | Numerical modulus at 200 | c | p | Crossover | Tail / peak at crossing |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| circ_e0.0 | 1.4487 | 1.122e-08 | 8.877e-08 | 0 | -4.108 | 227 | 4.604e-09 |
| ecc_e0.2 | 1.4745 | 8.734e-09 | 9.287e-08 | 216.3 | -6.711 | 230.25 | 3.699e-09 |
| ecc_e0.4 | 1.5296 | 9.932e-08 | 9.029e-08 | 300 | -3.373 | 198.25 | 6.571e-08 |
| ecc_e0.6 | 1.612 | 2.076e-06 | 1.976e-06 | 300 | -3.535 | 162.75 | 1.693e-06 |
| ecc_e0.7 | 1.6637 | 7.45e-06 | 7.033e-06 | 300 | -3.473 | 148 | 6.557e-06 |
| ecc_e0.8 | 1.7228 | 2.599e-05 | 2.42e-05 | 300 | -3.265 | 134 | 2.395e-05 |
| ecc_e0.9 | 1.7903 | 9.16e-05 | 8.681e-05 | 300 | -2.748 | 121.25 | 8.194e-05 |
| ecc_e0.95 | 1.8277 | 0.0001674 | 0.0001632 | 300 | -2.298 | 116 | 0.0001397 |
| capture_n1 | 1.8683 | 0.000478 | 0.0004952 | 262 | -2.357 | 102.75 | 0.0004467 |
| rad_D50 | 1.0294 | 0.0004995 | 0.0005124 | 102.8 | -3.898 | 71 | 0.004226 |
| rad_D100 | 1.0226 | 0.001126 | 0.001194 | 178.7 | -3.566 | 69.75 | 0.004951 |
| rad_D200 | 1.0217 | 0.001535 | 0.001659 | 170.1 | -2.751 | 69.5 | 0.004969 |
| rad_D400 | 1.0213 | 0.001729 | 0.001822 | 80.09 | -2.021 | 67 | 0.006223 |
<!--/catalogue-->

The late numerical phases span 0.226, 0.228 and 0.186 rad for $e=0.9$, $e=0.95$ and capture. Their RMS residuals in log modulus are 0.00542, 0.00305 and 0.00066. The constant polarization is a property of the fitted model, an approximation to those data.

These are finite-window effective fits. Several values of $c$ reach the upper limit. Both $A_{200}$ and the crossover use backward extrapolation, and the numerical modulus at $200M$ can contain a residual QNM. The bias exercise extrapolates still further. An effective $p$ here does not measure the asymptotic Price exponent. The higher-mode files are numerical diagnostics only.

## 3. Detector conventions and likelihood

### 3.1 Polarization and amplitude

Let $M_d=(1+z)M_{\rm src}$. Multiply a mode by $G M_d\nu |{}_{-2}Y_{\ell m}|/(c_{\rm light}^2 D_L)$, with $\nu=q/(1+q)^2$. The angular factor is $\sqrt{5/(4\pi)}$ for face-on $(2,2)$ and $\sqrt{15/(32\pi)}$ for equatorially viewed $(2,0)$. Holding the waveform fixed, SNR and the distance scales multiply by $4q/(1+q)^2$ relative to the tables. For example, $q=10$ gives a factor $40/121$ and a cryogenic ET capture distance of 0.03794 Mpc. This is an amplitude rescaling only.

A constant-phase tail has $(h_+,h_\times)=H(t)(\cos\phi_t,-\sin\phi_t)$ up to the strain scale. At zenith the three ideal independent $60^\circ$ ET instruments have response vectors of length $\sin 60^\circ$ separated by $120^\circ$ in polarization space. Thus $\sum_i F_iF_i^T=(9/8)I_2$, so the norm uses **$3/(2\sqrt2)$ times the full envelope** for either mode. For CE or A+ align the single right-angle instrument with this linear polarization (factor 1). LISA uses equal effective weights for the two polarizations. The tail norm, drift projection, tapered statistic and Fisher calculation all use this convention. For one projected nonoscillating tail only the product $A_{200}(F_+\cos\phi_t-F_\times\sin\phi_t)$ enters the data. An unknown direction and intrinsic amplitude would be degenerate.

As a control, changing just the response on the posted $20\,M_\odot$, 180-sample cryogenic ET grid gives the following distances in Mpc. The analytic rescaling for those $(2,2)$ entries is $1/(\sqrt2|\cos\phi_t|)$, which `review_controls.py` checks by recomputing the norm directly.

<!--control-->
| Trajectory | Posted | Full envelope | Analytic rescaling |
| --- | ---: | ---: | ---: |
| Capture | 0.136659 | 0.10494 | 0.10494 |
| e=0.95 | 0.00660878 | 0.0239845 | 0.0239845 |
| e=0.9 | 0.00128503 | 0.0183943 | 0.0183943 |
<!--/control-->

On the same posted inputs, the corrected CE values are 0.05675, 0.01189 and 0.00964 Mpc for capture, $e=0.95$ and $e=0.9$. The corresponding CE-LF values are 0.08335, 0.01746 and 0.01411 Mpc. These and the ET-D replay are in `review_controls.json` under `other_detectors`.

### 3.2 Noise model and sampling

The supplied two-column files in `data/psds` give frequency (Hz) and amplitude spectral density (strain per square root Hz). Interpolate the squared curves in log-log coordinates. ET-D and [ET 10 km cryogenic](https://arxiv.org/abs/2303.15923) start at 2 Hz, CE 40 km and its low-frequency configuration at 5 Hz, and A+ at 10 Hz. Above the last table entry the PSD is held constant as in the submission. For LISA use the [Robson–Cornish–Liu](https://arxiv.org/abs/1803.01944) analytic sensitivity with the four-year foreground and $f_l=3\times10^{-5}$ Hz. Extending these prescriptions to the sampling Nyquist frequency is part of the numerical experiment.

For a real series on a finite interval use $\rho^2=h^T C^{-1} h$ with

$$
 C_{jk}=F_{\rm net}^{-2}\int_0^{1/(2\Delta t_{\rm phys})}
 S_{\rm eff}(f)\cos[2\pi f(t_j-t_k)_{\rm phys}]\,df .
$$

Here $\Delta t_{\rm phys}=(GM_d/c_{\rm light}^3)\Delta t$. Use the PSD as given above $f_l$, and $10^{12} S_{\rm ref}$ below it, with $S_{\rm ref}=S_n(100\,{\rm Hz})$ on the ground and $S_n(0.01\,{\rm Hz})$ for LISA. The step at $f_l$ and choice of sub-band power are modeling assumptions. A finite gate does not remove their influence.

`noise.py` computes the covariance as a Toeplitz part plus a positive low-frequency correction. A padded cosine transform integrates a spectrum temporarily flattened below a join. Quadrature on the wall and on the remaining low band restores the difference as weighted sine and cosine columns $B$. This avoids subtracting large, almost equal entries of the full covariance. For $C=T+BB^T$ in scaled units the fast calculation uses

$$
 h^T C^{-1}h=\min_a\{(h-Ba)^TT^{-1}(h-Ba)+a^Ta\}.
$$

The Gohberg–Semencul formula applies $T^{-1}$ using its first column. Long records use a preconditioned solve checked against its actual residual. A separate dense implementation uses a Cholesky factor of $T$ and a singular-value decomposition of the whitened correction. Production intervals use the centers of $N$ equal bins. The controls with both endpoints included reproduce the original sampling convention.

### 3.3 Numerical checks

`diagnostics.py` compares the fast and dense implementations, repeats the original direct frequency quadrature and doubles the new quadrature densities at fixed time sampling. It also rotates each of the three complex high-eccentricity and capture waveforms, including rotations putting the tail on the imaginary axis or across a phase branch cut, and refits from scratch.

- A white-noise sinusoid gives SNR 31.62278 both analytically and in the covariance calculation. An in-band 60 Hz Gaussian burst in ET-D gives 69.453866 in time and 69.453870 in frequency.
- For five detector, mass and waveform combinations on $[50,800]$, the tail norm and nonlinear omission threshold of Section 6 agree to within $10^{-10}$ fractionally between the dense and fast methods at 440 samples. Replacing the new covariance by the posted quadrature changes them by less than 0.03%. Doubling the new quadrature densities at 440 and 3,520 samples changes them by less than 0.034%. These comparisons hold the time grid fixed.
- Across the six detector configurations in Section 4 the largest relative change under rephasing was below $4.2\times10^{-8}$ for the tested distances and thresholds. The tests use $20\,M_\odot$ on the ground and $150{,}000\,M_\odot$ for LISA.

## 4. Where could the tail be seen?

### 4.1 Distance scales

The primary statistic is the norm of $H$ on $[t_\times,850]$. At fixed detector-frame mass $D_5=D_L\rho/5$ is the distance for an expected tail SNR of 5. It assumes the template, gate, timing and orientation are known. In particular, changing $D_L$ at fixed $M_d$ changes the implied source-frame mass if the redshift changes.

I rank masses by this **same unprojected norm**, separately for each waveform and detector. The scan has 1,440 midpoint samples per interval. I repeat the leading three masses with 2,880 and 5,760 samples and report the best of those three at 5,760. The ground grid covers $20$–$1,000\,M_\odot$, every $2\,M_\odot$ through $60\,M_\odot$ and more sparsely above. The LISA grid covers $1.5\times10^5$–$1.5\times10^7\,M_\odot$. `mass_scan` contains every grid point. The very high mass part of the previous LISA scan is dropped from the claim because of its sensitivity to the low-frequency prescription.

**Each cell gives $D_5$ in Mpc, with $M_d/M_\odot$ in parentheses.** D100 and D400 mean radial infall from those initial radii in units of $M$. These are sampled maxima. A peak at the edge says little about masses beyond the grid.

<!--horizons-->
| Detector | e=0.9 | e=0.95 | Capture | D100 | D400 |
| --- | ---: | ---: | ---: | ---: | ---: |
| ET-D | 0.0183 (30) | 0.02345 (30) | 0.1098 (30) | 1.694 (50) | 2.092 (52) |
| ET cryo | 0.0191 (30) | 0.02451 (30) | 0.1148 (30) | 1.781 (30) | 2.142 (50) |
| CE | 0.009635 (20) | 0.01187 (20) | 0.05876 (20) | 1.144 (20) | 1.416 (28) |
| CE-LF | 0.01404 (20) | 0.01736 (20) | 0.08591 (20) | 1.644 (20) | 1.991 (28) |
| A+ | 0.0001613 (20) | 0.0002434 (1,000) | 0.001037 (20) | 0.03218 (20) | 0.04461 (20) |
| LISA | 1.444 (150,000) | 2.045 (150,000) | 8.08 (150,000) | 77.47 (325,000) | 89.82 (350,000) |
<!--/horizons-->

At the 30 selected masses the largest fractional changes relative to 5,760 samples are 0.510% at 1,440 and 0.251% at 2,880. In seven cases at least two finalists lie within 0.3% of the largest distance. Rechecking those close candidates at 11,520 midpoints preserves their winners and changes the winning distances by at most 0.055%. The preferred mass can be poorly localized. For D400 the 11,520-point ET-D distances at $52$ and $50\,M_\odot$ are 2.09171 and 2.09065 Mpc. In LISA at $350{,}000$ and $375{,}000\,M_\odot$ they are 89.7704 and 89.7678 Mpc. The extra digits here allow comparisons between grids.

At a common mass of $20\,M_\odot$ and 1,440 midpoints in cryogenic ET, the fitted quasicircular tail gives $3.89\times10^{-6}$ Mpc, compared to 0.02399 Mpc for $e=0.95$. A large increase with eccentricity still leaves a short distance scale. `ecc_and_headon_sweep` gives the common-mass comparisons for every quadrupole run.

The following comparison separates the changes in response, source and sampling. Each row uses the **same** $20\,M_\odot$ cryogenic ET case. The source update also changes grid spacing, Gaussian width and the fitted gate. The last column retains that mass even if the finer mass search prefers another one. The A6 columns use the new covariance integration method.

<!--steps-->
| Trajectory | Response only, 180 | A6, 180 | A6, 1,440 midpoints |
| --- | ---: | ---: | ---: |
| Capture | 0.10494 | 0.11233 | 0.10764 |
| e=0.95 | 0.023984 | 0.024877 | 0.023991 |
| e=0.9 | 0.018394 | 0.019126 | 0.018403 |
<!--/steps-->

There was also a mass-selection issue in the previous LISA headline. On the posted 180-sample grid, 6.616 Mpc for capture was the value at $450{,}000\,M_\odot$. The same data gave 7.923 Mpc at $150{,}000\,M_\odot$. The polarization correction leaves both LISA controls unchanged. For the revised waveform at the latter mass, the 180-sample value is 8.356 Mpc and the refined result is 8.080 Mpc.

For example, at $M_{\rm src}=10^5\,M_\odot$ and $z=0.5$ the detector-frame mass is $150{,}000\,M_\odot$. A flat matter-plus-cosmological-constant model with $H_0=67.4$ km/s/Mpc and $\Omega_m=0.315$ gives $D_L=2{,}927.08$ Mpc. At this actual distance the 1,440-point LISA SNRs are 0.01382 for capture, 0.00350 for $e=0.95$, 0.00247 for $e=0.9$ and 0.125 for D400. The separate `lisa_mass_redshift_map` samples source masses $10^5$ to $10^7\,M_\odot$ and redshifts 0.5 to 4. It includes detector masses above the range ranked in the table.

### 4.2 Amplitude, slope and a preceding fundamental

For the local Fisher calculation with $c$ fixed, the derivatives for $(\ln A_{200},p)$ are $H$ and $H\ln[(t+c)/(200+c)]$. Invert their noise-weighted Gram matrix and scale errors linearly with distance. A third column $pH[1/(t+c)-1/(200+c)]$ allows the shift to vary locally. This unbounded derivative calculation is a sensitivity test at a fitted boundary. It does not implement a prior on $c$. A large fractional error warns against a Gaussian interpretation.

For a known-frequency, known-damping fundamental I also remove its best-fit quadratures from the tail in the whitened data. For a complex rotating mode in two polarization channels the coefficients are linked by one complex amplitude. For one real channel they span cosine and sine independently. $D_{5,\perp Q}$ uses only the residual. This tests confusion with a specified fundamental, without fitting its frequency, overtones or a general merger signal.

Distances below are in Mpc at the masses selected by $D_5$, without a second optimization for slope precision.

<!--fisher-->
| Case | D₅ | D₅ after QNM projection | σ(A₂₀₀)/A₂₀₀ at SNR 5 | σ(p) at SNR 5 | D at σ(p)=0.5 | Same, c free |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| ET cryo e=0.9 | 0.0191 | 0.0188 | 2.89 | 3.28 | 0.00291 | 0.000219 |
| ET cryo e=0.95 | 0.0245 | 0.0241 | 3.16 | 3.08 | 0.00398 | 0.000334 |
| ET cryo Capture | 0.115 | 0.113 | 3.09 | 3.01 | 0.0191 | 0.00147 |
| ET cryo D100 | 1.78 | 1.69 | 2.4 | 2.85 | 0.312 | 0.0186 |
| ET cryo D400 | 2.14 | 2.01 | 3.38 | 2.37 | 0.452 | 0.0359 |
| LISA e=0.9 | 1.44 | 1.43 | 1.22 | 1.96 | 0.369 | 0.0356 |
| LISA e=0.95 | 2.05 | 2.02 | 1.32 | 1.78 | 0.575 | 0.0616 |
| LISA Capture | 8.08 | 7.99 | 1.35 | 1.78 | 2.26 | 0.237 |
| LISA D100 | 77.5 | 74 | 1.65 | 2.2 | 17.6 | 1.41 |
| LISA D400 | 89.8 | 85.4 | 1.9 | 1.56 | 28.8 | 3.12 |
<!--/fisher-->

For capture in cryogenic ET, the known fundamental removes only about 2% of the distance. Estimating the slope is harder. At SNR 5 the local uncertainty in $p$ exceeds 3, and the fractional amplitude error exceeds unity. The distance for $\sigma(p)=0.5$ falls from 0.0191 to 0.00147 Mpc if $c$ can vary. The analogous LISA distances are 2.26 and 0.237 Mpc.

### 4.3 Dependence on the assumed gate, noise and shape

Subtracting a whitened quadratic drift means projecting off $1,t,t^2$ on the gate. A second comparison uses a Hann-tapered Fourier norm, $4\int_{f_l}^\infty|\tilde h|^2/S_n\,df$ for SNR squared, including the same response. Its $2000M$ endpoint extends the fitted power law beyond the numerical data. These statistics answer different questions and do not bracket an unknown true SNR.

The following distances in Mpc hold the Section 4.1 masses fixed. The first four columns use 1,440 midpoints. The higher wall replaces $10^{12}$ by $10^{15}$ below the cutoff. The raised cutoff alone changes $f_l$ to 5 Hz for ET, 10 Hz for CE and $10^{-4}$ Hz for LISA. The last two columns use 4,096 time samples and give the endpoint in units of $M$.

<!--stress-->
| Case | Baseline | Wall ×1,000 | Raised cutoff | Drift removed | Hann 850 | Hann 2,000 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| ET cryo D400 | 2.15 | 1.01 | 0.463 | 1.64 | 1.82 | 0.242 |
| ET cryo Capture | 0.115 | 0.0416 | 0.0204 | 0.094 | 0.867 | 0.124 |
| ET cryo e=0.9 | 0.0191 | 0.00666 | 0.0032 | 0.0159 | 0.151 | 0.0214 |
| CE D400 | 1.42 | 0.584 | 0.353 | 1.24 | 3.24 | 0.427 |
| CE Capture | 0.0588 | 0.0166 | 0.0107 | 0.0358 | 1.64 | 0.208 |
| CE e=0.9 | 0.00964 | 0.00264 | 0.00164 | 0.00587 | 0.288 | 0.0366 |
| LISA D400 | 90.1 | 70.1 | 66.9 | 87.8 | 15.9 | 2.45 |
| LISA Capture | 8.09 | 6.45 | 5.39 | 7.63 | 10 | 1.24 |
| LISA e=0.9 | 1.45 | 1.15 | 0.952 | 1.36 | 1.81 | 0.22 |
<!--/stress-->

Raising the sub-band wall by $10^3$ lowers the baseline distance by factors of 2.14–2.87 in cryogenic ET (3.02 for $e=0.95$ in `diagnostics.json`), 2.24–3.08 in ET-D, 2.43–3.65 in CE (3.54 for capture, 3.65 for $e=0.9$, and 3.85 for $e=0.95$ in `diagnostics.json`, exceeding a factor of 3), and 1.25–1.29 in LISA. Raising $f_l$ alone lowers ground distances in the table by factors of 4.02–5.99 (up to 6.59 for ET-D $e=0.95$ in `diagnostics.json`) and LISA distances by 1.35–1.52 (1.57 for $e=0.95$ in `diagnostics.json`). Conversely, lowering the wall to $10^{11}\,S_{\rm ref}$ increases distances by 19–39% on the ground and 3–13% in LISA, and removing the LISA foreground alone changes the baseline D400 and capture distances in this test from 90.1 to 120.4 and 8.09 to 10.77 Mpc, respectively. The Hann window can itself introduce measurable in-band time dependence, giving norms larger than the time-domain baseline in several cases: `Hann 850` exceeds the baseline for cryogenic ET capture and $e=0.9$ (0.867 vs 0.115 Mpc; 0.151 vs 0.0191 Mpc), all three CE rows in the table (D400: 3.24 vs 1.42; capture: 1.64 vs 0.0588; $e=0.9$: 0.288 vs 0.00964 Mpc), and LISA capture and $e=0.9$ (10.0 vs 8.09 and 1.81 vs 1.45 Mpc), and `Hann 2,000` (extending the fitted power law to $2{,}000M$) still exceeds the baseline for cryogenic ET capture and $e=0.9$ (0.124 vs 0.115 and 0.0214 vs 0.0191 Mpc) and CE capture and $e=0.9$ (0.208 vs 0.0588 and 0.0366 vs 0.00964 Mpc). Because different noise-wall, foreground, and gating choices move the distances substantially in both directions, the quoted baseline distances are not simply optimistic.

The slow envelope puts much of its power at frequencies where the detector is noisy. Its inferred norm depends on how the unknown low-frequency background and the start of the record are treated. Increasing time resolution addresses discretization only. It does not remove this modeling dependence.

## 5. Distinguishing a power law from a free damped sinusoid

`exact_bayes.py` gives two deliberately loud zero-noise injections of the fitted D400 tail on $[67,900]$ with 360 midpoint samples. The competing real waveform is $a_f A_{\rm ref}e^{-(t-67)/\tau}\cos[\omega(t-67)+\phi]$. Here $A_{\rm ref}$ is the injected strain amplitude at $200M$. Independent uniforms are used for $a_f\in[0,40]$, $\omega\in[0,0.1]$, $\ln\tau\in[\ln 10,\ln 4000]$ and $\phi\in[0,2\pi)$. For the tail the sign and $c$ are fixed, with uniforms on $A_{200}/A_{\rm ref}$ in strain units from 0 to 10 and $p$ from $-7$ to $-0.5$. The amplitude scales therefore use injection information. These are illustrative priors.

Only the amplitude integral is analytic. The remaining quadrature uses 1,301 slope points and a $161\times161$ grid in frequency and log damping time with 128 phases, denser near zero frequency. A separate bounded-amplitude fit estimates the likelihood gain. Each log ratio below has the power law in the numerator.

<!--bayes-->
| Detector | Mass | Mpc | SNR | ln B vs noise | ln B vs sinusoid | Δ ln L | Posterior p | Fisher σ(p) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| ET-D | 100 | 0.5 | 17.09 | 140.91 | 6.191 | 0.2042 | -1.567 ± 0.529 | 0.728 |
| LISA | 1,000,000 | 20.0 | 17.45 | 146.45 | 5.838 | 0.5485 | -1.825 ± 0.431 | 0.446 |
<!--/bayes-->

In both examples a nearly nonoscillating exponential is competitive at maximum likelihood. Halving the frequency and log-damping grid densities changes the log Bayes factors against the sinusoid by less than 0.002, and halving the phase density by less than 0.006. The greater integrated preference for the tail depends on how the priors distribute probability over the competing shapes. In particular a large Bayes factor against noise alone would not identify curvature backscattering. These examples use a pure template as the data and give no false-alarm calibration for a search.

## 6. Bias from omission in a one-mode fit

### 6.1 What the threshold means

On $[t_s,800]$ I inject the fundamental fitted in Section 2.3 **plus** the extrapolated tail, then fit a single fundamental with no tail. For the radial case use the real part with the measured sign of the tail. For $(2,2)$ retain both polarizations in ET and LISA. In CE rotate both the mode and the tail to the same tail-aligned real detector. The signal phase relative to the QNM still matters. I also repeat the fit on the numerical waveform as a separate diagnostic. Its discrepancy relative to the reference fundamental includes all modeling and numerical residuals, so it cannot be assigned to the tail alone.

`spectroscopy.py` performs a zero-noise local nonlinear fit of the angular frequency, positive damping rate and two Cartesian amplitude coefficients. The Fisher covariance at the reference fundamental includes both amplitude nuisance parameters. For comparison with the posted thresholds I retain the same transformation to fractional mass and signed spin coordinates. With $w_0=0.37367168$, $g_0=0.08896232$, use the shifted [Berti, Cardoso & Will, Table VIII](https://arxiv.org/pdf/gr-qc/0512160#page=41) fit

$$
 w(\chi)=w_0+1.1568[1-(1-\chi)^{0.1292}],\quad
 Q(\chi)=w_0/(2g_0)+1.4187[(1-\chi)^{-0.4990}-1].
$$

Invert $Q=\omega/(2\gamma)$ and $M_f/M=w(\chi)/\omega$ locally, including small signed excursions through zero. With $J$ the model derivatives and $\delta h$ the omitted component, the linear comparison is $\delta\theta=(J^TC^{-1}J)^{-1}J^TC^{-1}\delta h$ in the same coordinates. The principal threshold is

$$
 \rho_{\rm crit}=\rho_{\rm win}\left[\max_{i=M_f/M,\,\chi}
 \frac{|\Delta\theta_i|}{\sigma_i}\right]^{-1}.
$$

Here $\rho_{\rm win}$ uses the actual injection on the *fitted interval*, and $\sigma_i$ are marginal Fisher errors at that same amplitude. Rescaling both components together cancels from the threshold. The criterion tests the marginal errors separately. For $(2,0)$ the $(2,2,0)$ spin dependence is only a reporting convention inherited from the submission. It is physically inappropriate for measuring the spin from an axisymmetric mode. I therefore give a second, Schwarzschild mass-only fit at fixed spin for radial signals, scaling both $\omega$ and $\gamma$ by $M/M_f$.

### 6.2 Why the old numbers changed

At $t_s=50$, holding the **posted** waveforms fixed gives the following controls. At $50\,M_\odot$ in ET-D, D400 gives 198 and 315 on the 220- and 880-point inclusive grids. For $e=0.9$ at $450{,}000\,M_\odot$ in LISA the corresponding values are 40,837 and 39,453. The changes under refinement are substantial in some cases. As the grid is refined the implied Nyquist frequency also changes.

There is a separate optimization error. At $1.5\times10^6\,M_\odot$ in LISA the original capture calculation gives the following thresholds on the **same posted covariance at each resolution**. The middle column changes the simplex stopping tolerance from $10^{-5}$ to $10^{-11}$. The final column uses the independent fit. The reported 880-sample discrepancy is reproducible.

<!--optimizer-->
| Samples | Original simplex | Tighter simplex | Cartesian fit |
| --- | ---: | ---: | ---: |
| 220 | 192629 | 194807 | 194806 |
| 880 | 592081 | 335652 | 335654 |
<!--/optimizer-->

For the new waveforms I cross-checked the fit against a separate trust-region least-squares solve, using dense whitening, physical mass and spin coordinates, log amplitude, phase and finite-difference derivatives. On 880 midpoints starting at $50M$, the two nonlinear thresholds agree within $7.4\times10^{-8}$ fractionally over the five cases in `diagnostics.json` under `fit_check`. Agreement at a fixed resolution is only a solver test.

### 6.3 Refined results

The table uses the detector-frame masses of Section 4.1 in solar masses for ET, CE and LISA. Each threshold entry spans the last two midpoint calculations, showing a single value where they round alike. The first two threshold columns use the shifted mass and spin coordinates. The last two columns are the radial mass-only results. These are numerical ranges, without source, fit-family, noise or statistical systematics.

For each start the sequence begins at 880, doubles through 14,080, and continues to 28,160 or 56,320 if either the primary or fixed-spin threshold moves by more than 2%. For the additional checks below I include 28,160 samples even when the change is smaller. A final pass at the sampled maxima adds one doubling if either threshold still moves by more than 1% and the finer grid has at most 56,320 samples. The full sequences, inclusive controls, component shifts, marginal errors, direct frequency and damping thresholds, and linear estimates are in `data/results/spectroscopy.json`.

<!--bias-->
| Case | Mass | 30M | 50M | 30M, spin fixed | 50M, spin fixed |
| --- | ---: | ---: | ---: | ---: | ---: |
| ET-D e=0.9 | 30 | 380,935–381,747 | 61,840–61,932 | — | — |
| ET-D e=0.95 | 30 | 204,113–204,145 | 145,334–145,909 | — | — |
| ET-D Capture | 30 | 45,365–45,378 | 18,111–18,142 | — | — |
| ET-D D100 | 50 | 655.2 | 772.2–779.7 | 4,560–4,581 | 179.7–179.9 |
| ET-D D400 | 52 | 460.5 | 589.8–591.2 | 3,496–3,515 | 140.9–141.0 |
| ET cryo e=0.9 | 30 | 406,769–408,113 | 59,269–59,384 | — | — |
| ET cryo e=0.95 | 30 | 203,339–203,370 | 164,878–165,929 | — | — |
| ET cryo Capture | 30 | 44,878–44,894 | 19,082–19,132 | — | — |
| ET cryo D100 | 30 | 333.2–333.4 | 253.0–254.5 | 583.5–585.8 | 77.0 |
| ET cryo D400 | 50 | 438.4 | 728.1–731.2 | 2,279–2,290 | 133.2–133.3 |
| CE e=0.9 | 20 | 530,008–530,272 | 28,591 | — | — |
| CE e=0.95 | 20 | 160,832–160,844 | 65,434–65,450 | — | — |
| CE Capture | 20 | 29,814–29,815 | 39,623–39,650 | — | — |
| CE D100 | 20 | 331.3 | 200.0 | 488.4–488.5 | 75.0 |
| CE D400 | 28 | 348.5 | 395.3–395.7 | 708.4–708.8 | 99.0 |
| CE-LF e=0.9 | 20 | 97,983–98,028 | 14,129–14,130 | — | — |
| CE-LF e=0.95 | 20 | 119,090–119,144 | 18,236–18,241 | — | — |
| CE-LF Capture | 20 | 17,594–17,598 | 5,734–5,736 | — | — |
| CE-LF D100 | 20 | 242.6–242.7 | 56.7 | 161.7 | 42.4 |
| CE-LF D400 | 28 | 290.8–291.0 | 95.2–95.3 | 228.7–228.8 | 64.8 |
| LISA e=0.9 | 150,000 | 34,083–34,262 | 2,738–2,740 | — | — |
| LISA e=0.95 | 150,000 | 16,472–16,573 | 4,342–4,369 | — | — |
| LISA Capture | 150,000 | 3,302–3,310 | 2,090–2,103 | — | — |
| LISA D100 | 325,000 | 201.1–202.6 | 58.8–59.1 | 168.5–169.8 | 36.8–36.9 |
| LISA D400 | 350,000 | 168.7–169.9 | 57.7–58.0 | 148.1–149.3 | 34.6 |
<!--/bias-->

Here are selected sequences at $t_s=50$ with the revised source. In particular, the $e=0.9$ LISA row at $450{,}000\,M_\odot$ uses the new oscillating signal as well as the new late fit. Section 6.2 uses the posted fits instead. The first two grids include both endpoints. All columns from the second 880 onward use midpoints. The table includes the masses highlighted in the review for comparison with the sampled maxima.

<!--sampling-->
| Case | Mass | 220 incl. | 880 incl. | 880 mid. | 1,760 | 3,520 | 7,040 | 14,080 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| ET-D D400 | 52 | 203.9 | 314.6 | 459.0 | 514.0 | 560.9 | 584.1 | 589.8 |
| ET-D D400 | 50 | 197.8 | 315.2 | 473.4 | 537.0 | 592.0 | 618.3 | 624.7 |
| ET-D Capture | 30 | 11,790 | 14,524 | 16,590 | 17,494 | 17,985 | 18,111 | 18,142 |
| LISA D400 | 350,000 | 128.9 | 94.6 | 67.3 | 62.4 | 59.9 | 58.7 | 58.0 |
| LISA Capture | 150,000 | 968.4 | 4,270 | 3,275 | 2,569 | 2,303 | 2,185 | 2,130 |
| LISA Capture | 1,500,000 | 126,205 | 120,441 | 119,012 | 119,411 | 119,641 | 119,779 | 119,857 |
| LISA e=0.9 | 150,000 | 5,704 | 2,990 | 2,807 | 2,771 | 2,753 | 2,745 | 2,740 |
| LISA e=0.9 | 450,000 | 197,273 | 47,538 | 40,474 | 38,930 | 38,119 | 37,707 | 37,500 |
<!--/sampling-->

A further test in `refinement.py` keeps the same outer times and compares how the two grid conventions approach one another. It includes the other nearly optimal LISA D400 mass.

<!--endpoints-->
| Case | Mass | 14,080 incl. | 28,160 incl. | 14,080 mid. | 28,160 mid. |
| --- | ---: | ---: | ---: | ---: | ---: |
| ET-D D400 | 52 | 566.9 | 579.4 | 589.8 | 591.2 |
| ET-D D400 | 50 | 597.7 | 612.4 | 624.7 | 626.3 |
| LISA Capture | 150,000 | 2,205 | 2,139 | 2,130 | 2,103 |
| LISA e=0.9 | 150,000 | 2,746 | 2,741 | 2,740 | 2,738 |
| LISA e=0.95 | 150,000 | 4,442 | 4,378 | 4,369 | 4,342 |
| LISA D400 | 350,000 | 58.9 | 58.1 | 58.0 | 57.7 |
| LISA D400 | 375,000 | 69.9 | 69.0 | 68.8 | 68.4 |
| LISA e=0.9 | 450,000 | 37,782 | 37,535 | 37,500 | 37,396 |
| LISA Capture | 1,500,000 | 119,757 | 119,844 | 119,857 | 119,898 |
<!--/endpoints-->

The two masses with nearly equal LISA D400 distances give different biases. At $350{,}000$ and $375{,}000\,M_\odot$ the 28,160-point midpoint thresholds are 57.7 and 68.4. For ET-D at $50\,M_\odot$, the coarse D400 result of 198–315 rises to 625–626 on 14,080 and 28,160 midpoints. Using both endpoints gives 598 and 612 on these fine grids. At $20\,M_\odot$ the ET-D D400 threshold is only 84.2–84.4, even with 7,040 and 14,080 midpoints. The LISA $e=0.9$ threshold at $450{,}000\,M_\odot$ is 37,396–37,500 on the two fine midpoint grids, over an order of magnitude higher than at $150{,}000\,M_\odot$.

Across these nine cases, the largest difference between the two time grids relative to the midpoint value falls from 4.33% at 14,080 samples to 2.22% at 28,160. Doubling the frequency quadrature densities at 14,080 midpoints changes the thresholds by less than 0.0013%. The spread between the two finest midpoint results measures just one source of error. At the original $1.5\times10^6\,M_\odot$ detector-frame mass, the updated capture threshold is about 120,000. The much lower value near 2,100 at the low-mass edge illustrates why the mass must accompany each estimate.

Of the 50 detector, waveform and start combinations at the selected masses, 39 end at 14,080 midpoint samples, nine at 28,160 and two at 56,320. The largest change on the last doubling is 0.9622% relative to the finer value, including the fixed-spin fits. For LISA at $150{,}000\,M_\odot$, the two extra 56,320-point runs give 2,090 for capture starting at $50M$ and 34,083 for $e=0.9$ starting at $30M$. These are incorporated in the ranges in the first table of Section 6.3.

**Interpretation.** For the ET-D D400 example at $52\,M_\odot$ with a $50M$ start, fixing the spin changes the threshold from about 590 to about 141. Constraining both frequency and damping to a common mass scale changes the uncertainty and the bias projection. In cryogenic ET for D100, the mass-and-spin comparison itself gives 253–255 at $30\,M_\odot$. In LISA at $350{,}000\,M_\odot$ the corresponding D400 threshold is about 58. The LISA capture and $e=0.9$ synthetic thresholds at the distance-maximizing grid mass of $150{,}000\,M_\odot$ are about 2,100 and 2,740. The bias of the fitted tail alone in those last two experiments is below one marginal error at SNR 300. The radial examples illustrate the risk of using a single threshold across this set.

The nonlinear and linear calculations can differ. For D400 with $t_s=50$ on 28,160 midpoints, the ET-D mass-and-spin comparison gives 591 versus 628 from the linear shift. In LISA the pair is 57.7 versus 49.6. The LISA nonlinear shift in the comparison coordinates is $(+0.0316,+0.1074)$, large enough for linearization to matter. The physical spin-fixed mass threshold there is 34.6.

**Other residuals.** Using the numerical waveform directly at $t_s=50$, the ET-D D400 comparison gives 53.2 and 56.0 at 1,760 and 3,520 midpoints. The synthetic threshold on the latter grid is 561. For LISA capture at $150{,}000\,M_\odot$ the analogous numerical-waveform values are 701 and 728, compared with 2,303 for the synthetic signal at 3,520. These are finite-sampling diagnostics with cubic interpolation of the numerical strain. The fit reference itself comes from $[15,45]$. The residual mixes errors in that reference, other modes or prompt response, the actual tail and numerical error. I withdraw the specific attribution of such differences to overtones.

**Extrapolation matters.** At $30\,M_\odot$ in cryogenic ET for $e=0.9$, extending the allowed shift to $500M$ gives $c=469.5$, $p=-3.28$ and changes $D_5$ from 0.01914 to 0.01075 Mpc. The $t_s=50$ threshold shifts from 59,861 to 135,024. Changing only the fit start to $400M$ gives 0.01969 Mpc and 57,802. For D400 in ET-D at $52\,M_\odot$, the later fit changes 2.100 to 1.767 Mpc and 561 to 692. These stress tests hold time sampling fixed at 1,440 midpoints for distances and 3,520 for bias, recomputing the tail and its crossover in each case. The changes can exceed those from numerical sampling by a wide margin.

## 7. Limits and reproduction

The result leaves Kerr spin dependence, nonlinear comparable masses, the mapping from initial eccentricity to astrophysical plunge conditions, joint multimode inference, full inspiral–merger conditioning, realistic noise nonstationarity, memory, calibration and event rates open. The strong amplitude extrapolation in mass ratio and the early-time continuation of a late fit are especially important qualifications. A smaller distance or a high ringdown SNR alone does not resolve shape degeneracies.

From this folder run `bash repro.sh` for the full one-core pipeline (GCC, Python 3, NumPy 2 and SciPy 1.15 or compatible). `bash repro.sh --analysis` starts from the supplied waveforms and source tests. `bash repro.sh --verify` checks the saved results. No internet access is needed. Run `python3 tables.py --check` to compare the generated tables in this text with the packaged numbers, or `python3 tables.py --write` to update them after a new run. The scripts read the supplied spectra, the frozen initial conditions and a small historical comparison file, `data/posted_controls.json`, copied from the submitted results. The latter is used only in controls.

- `generate_waveforms.py` and `rwz_hyp.c` rebuild the 15 waveform files and `data/waveform_summary.json`. `source_checks.py` writes `source_checks.json`.
- `analyze_measurability.py` writes `measurability_results.json`. `tail_fit.py` and `noise.py` are common to the calculations.
- `review_controls.py`, `spectroscopy.py`, `refinement.py` and `diagnostics.py` write their respective JSON files. `exact_bayes.py` writes `exact_bayesian_evidence.json`. All analysis outputs are in `data/results/`.

