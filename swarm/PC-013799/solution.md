# PC-013799 · Nuclear broadening of reconstructed dijets and jet-tagged recoil in small-$x$ DIS

## 1. Answer at a matched EIC benchmark

**Partial model result.** The simulated away-side RMS width increases by **0.00617 ± 0.00176 rad (1.82%)** for reconstructed anti-$k_T$ $R=0.4$ dijets in $e+\mathrm{Au}$ relative to $e+p$. For a tagged jet measured against the rest of the visible momentum in a pseudorapidity interval of width 3, the corresponding shift is **0.00978 ± 0.00131 rad (2.78%)**. The two leading visible hadrons give **0.00597 ± 0.00225 rad (1.67%)**. Errors are Monte Carlo statistics only. Jet-tagged recoil is a candidate for further study. Whether any EIC window is experimentally distinguishable remains open.

Both targets use the same energy per nucleon pair $\sqrt{s_{eN}}=90$ GeV, virtuality $Q^2=4$ GeV$^2$, inelasticity $y=0.85$, hard transverse scale $P=4$ GeV, momentum sharing $z_1=z_2=1/2$, and cuts within each channel. The leading-power fractions are

$$
x_B=\frac{Q^2}{ys}=5.81\times10^{-4},\qquad
x_g=\frac{Q^2+4P^2}{ys}=9.88\times10^{-3}.
$$

The original 90 GeV benchmark rounds the [EIC electron–gold design endpoint of 89 GeV](https://eic.jlab.org/Requirements/GLOBAL.html). The higher-energy examples in the files, including 140 GeV, are extrapolations for gold. The nominal minimum-bias model uses $S_{\rm Au}=S_p^{2.67}$. This exponent multiplies the dipole opacity. A saturation-scale ratio would need to be extracted separately.

With $a=|\Delta\phi-\pi|$ on the away side and $w=0.3\pi$, all quoted angular widths use

$$
\sigma_T=\sqrt{\frac{\int_{a\le w}a^2\,dN_T}{\int_{a\le w}dN_T}},
\qquad \Delta\sigma=\sigma_{\rm Au}-\sigma_p,\qquad
B=100\frac{\Delta\sigma}{\sigma_p}\ \%.
$$

Here $T$ denotes the target. For folded event angles $0\le\Delta\phi\le\pi$, $a=\pi-\Delta\phi$. Mirroring gives the same RMS on $[0.7\pi,1.3\pi]$. There is no fitted pedestal subtraction. An overall nuclear area or yield factor cancels separately for each target.

**Selection matters.** In the analytic model, integrating over imbalance with both effective parton magnitudes in $[3,5]$ GeV gives **+0.00460 rad** for the $R=0.4$ dijet model and **+0.00538 rad** for the fixed-fragmentation dihadron model. The previously quoted **+0.0078 and +0.0080 rad** and the original scan tables are **equal-parton-$p_T$ slices**, $p_{1T}=p_{2T}=P$. Neither analytic projection implements the event study's final-state cuts. Their numbers are not directly comparable with the Pythia and FastJet results.

## 2. Closest earlier results and contribution

- [Ke et al., arXiv:2609.04964, Eq. (3) and Figs. 3–6](https://arxiv.org/pdf/2609.04964) already showed in eHIJING that nuclear broadening remains accessible in **global hadronic recoil** after hadronization at an EIC, even as the leading-dihadron separation is strongly diluted. They sum hadron momenta over Breit-frame $|y_h|<2$ and study recoil moments and unfolding. [Lin and Zhou, arXiv:2609.02280](https://arxiv.org/pdf/2609.02280) proposed using a tagged jet and an interval of hadronic recoil for gluon tomography. Section 4 uses an interval centered on the jet and reports a specific **angular** width against the vector remainder.
- [Zheng et al., arXiv:1403.2413, Table II](https://arxiv.org/pdf/1403.2413#page=9) already identified initial-state showers as the largest contributor to the away-side dihadron width in $e+p$ at an EIC. Their RMS relative to the full result is 0.25 with intrinsic $k_T$, 0.72 after initial showers, 0.81 after final showers and 1.00 including fragmentation transverse momentum. Those are ratios for one target. Here we track the difference between two targets. [Cassar et al., arXiv:2503.08447, Figs. 1–2](https://arxiv.org/pdf/2503.08447) found large smearing from both initial showers and fragmentation in forward di-$\pi^0$ correlations in 200 GeV $p+p$ collisions at RHIC. The away-side peak in their study changed little upon adding the final-state shower alone to the initial-state shower.
- [Duan et al., arXiv:2609.03434, §5.3 and Fig. 8](https://arxiv.org/pdf/2609.03434) already gave matched $e+p$ and $e+\mathrm{Au}$ dihadron RMS widths. For example, at $20\times250$ GeV they found $0.430\to0.463$ rad. Their full pair kinematics, shower, cuts and energy differ from this benchmark. [Caucal et al., arXiv:2512.21466](https://arxiv.org/pdf/2512.21466) studied forward proton–nucleus versus proton–proton widths and areas with Sudakov recoil in the context of STAR and FoCal.

The contribution here is the **numerical Au-minus-proton shift for reconstructed jets and for the jet-tagged fiducial-recoil angle under specified selections**. Recoil sensitivity, initial-shower smearing and matched dihadron broadening have precedents. The analytic projections and changes of physics settings below help interpret the numerical estimates.

## 3. Analytic model and the pair-imbalance correction

### 3.1 Spectrum and smearing

The calculation in `cgc_core.py` is a back-to-back color glass condensate (CGC) model using NLO ingredients and Collins–Soper–Sterman (CSS) resummation from [Caucal et al., arXiv:2308.00022](https://arxiv.org/pdf/2308.00022) for dijets and [Caucal and Salazar, arXiv:2405.19404](https://arxiv.org/pdf/2405.19404) for dihadrons. It uses fixed kinematics and phenomenological smearing. It is not a full NLO event calculation.

We use $N_c=C_A=3$ and $C_F=4/3$. With the [CCNU ciBK proton dipole](README.md#dipole-input), $x_0=0.03$, write $\Gamma_T=-\ln S_T$ and use $\Gamma_{\rm Au}=c\Gamma_p$ with $c=2.67$ after proton evolution. In the Gaussian approximation the coordinate-space unpolarized and linearly polarized Weizsäcker–Williams (WW) inputs are proportional to

$$
\frac{1-e^{-(N_c/C_F)\Gamma_T}}{\Gamma_T}
\left(\Gamma_T''+\frac{\Gamma_T'}{b},\quad
      \Gamma_T''-\frac{\Gamma_T'}{b}\right).
$$

Here $b$ is the transverse Fourier distance in GeV$^{-1}$. The separate Woods–Saxon impact parameter in fm is denoted $b_{\rm imp}$. The code takes derivatives by automatic differentiation, combines the longitudinal and transverse photon contributions and transforms with $J_0$ and $J_2$. In `compute_qt_spectrum` the hard correction factors are floored at 0.05. The transverse dihadron coefficient uses the $R=1$ dijet expression with a finite scheme shift. Define the model density at fixed hard scale by

$$
F_T(q,\theta)=F_{0,T}(q)+2 F_{2,T}(q)\cos(2\theta),
\quad F_{n,T}\equiv dN_T^{(n)} .
$$

The dijet projection retains the two harmonics. Omitting the second harmonic changes the $R=0.4$ finite-cut shift in §3.3 from +0.00460 to +0.00401 rad (`variations` → `dijet_R04` → `common` → `no_cos2`). The dihadron and fiducial proxies use the azimuthally averaged component only. No higher harmonics are included.

For clarity, with $\chi^2=Q^2/(4P^2)$, $b_*=b/\sqrt{1+(b/b_{\max})^2}$, $b_{\max}=1.5$ GeV$^{-1}$ and $\mu_b=2e^{-\gamma_E}/b_*$, the perturbative factor is

$$
S_{\rm pert}=\exp\left[-\int_{\mu_b^2}^{P^2}\frac{d\mu^2}{\mu^2}
\frac{\alpha_s(\mu)}{\pi}\left(\frac{A}{2}\ln\frac{P^2}{\mu^2}+B_s\right)\right].
$$

The perturbative factor is unity for $\mu_b\ge P$. The default coupling is one loop with three light flavors, $\Lambda=0.24$ GeV and $\alpha_s/\pi\le0.24$. Let $D=N_c\ln(1+\chi^2)-(11N_c-2n_f)/12$. All three choices include the nonperturbative exponent $(C_A/C_F)(g_2/2)\ln(P/\sqrt{2.4\,{\rm GeV}^2})\ln(b/b_*)$ with $g_2=0.84$.

| Model | $A$ | $B_s$ | Additional smearing |
|---|---:|---|---|
| Dijet | $N_c$ | $D-C_F\ln(z_1z_2R^2)$ | $2g_\Lambda b^2$ in the exponent, $g_\Lambda=0.10$ GeV$^2$, and a Gaussian of width 0.04 rad on the pair angle |
| Dihadron | $N_c+2C_F$ | $D-C_F\ln(z_1z_2)-3C_F/2$ | $b^2\langle j_T^2\rangle(\zeta_1^{-2}+\zeta_2^{-2})/4$, with $\langle j_T^2\rangle=0.18$ GeV$^2$ and $\zeta=(0.60,0.50)$ |
| Fiducial proxy | $N_c$ | $D+C_F c_{\rm fid}(3)$ | $(C_A/C_F)\,0.106\,{\rm GeV}^2\,b^2$ and the clamped perturbative integrand of §3.4 |

The Gaussian factors enter with a minus sign in the logarithm of the spectrum in coordinate space. The dijet angular Gaussian approximates finite resolution. The dihadron model uses two fixed fragmentation fractions and transverse smearing, without an integral over fragmentation fractions or an ordering of final hadrons. The fiducial proxy changes the recoil kernel and uses the leading hard factor. It does not construct a tagged jet from particles.

### 3.2 What the old slices measure

In `scan_results.json` and `dijet_scan.csv`, `dihadron_scan.csv` and `fiducial_scan.csv` the two **parton magnitudes are fixed and equal** while the angle varies. Then $q=2P\sin(a/2)$ and $\mathbf P\cdot\mathbf q=0$ at symmetric sharing. The code keeps the hard scale at the common magnitude, even though the true half-difference magnitude would be $P\cos(a/2)$. This samples a restricted set of directions with $\cos(2\theta)=-1$ and $F_{0}-2F_{2}$ for jets. It also has **no** event-generator input cutoff at $0.85P$.

| Equal-parton-$p_T$ slice, 4/4 GeV | $\sigma_p$ | $\sigma_{\rm Au}$ | $\Delta\sigma$ | Shared variation | Dipole variation |
|---|---:|---:|---:|---:|---:|
| Unsmeared, azimuthally averaged partons | 0.10432 | 0.13174 | +0.02741 | — | — |
| Dijet $R=0.4$ | 0.35150 | 0.35929 | +0.00779 | 0.00549 | 0.00960 |
| Fixed-fragmentation dihadron | 0.33048 | 0.33852 | +0.00804 | 0.00295 | 0.01024 |
| Fiducial proxy, $\Delta\eta=3$ | 0.25560 | 0.26815 | +0.01255 | 0.01486 | 0.01395 |

All entries are in radians, from `benchmarks` → `EIC_90_midPT`. In the slice study, shared variations are applied to both targets and combined in quadrature using half the endpoint difference, or the full difference for one-sided changes. Dipole variation is the largest absolute change from the alternate evolution and minimum-bias geometry, also including the MV model for jets. These are model sensitivity measures. The `SNR` fields in the slice output are ratios to selected variations, with no experimental significance interpretation. These spreads cannot be attached to the integrated results. The `asym_bin_check` comparison at 4.5/3.5 GeV (+0.00480 rad for dijets) is another single configuration.

### 3.3 Integrating over pair imbalance at fixed vector $P$

The new calculation in `integrate_imbalance.py` fixes the vector half-difference magnitude, as in the event generator. For $\theta=\angle(\mathbf P,\mathbf q)$ take

$$
\mathbf k_1=\mathbf P+\mathbf q/2,\quad
\mathbf k_2=-\mathbf P+\mathbf q/2,\quad
p_{1,2}^2=P^2+q^2/4\pm Pq\cos\theta .
$$

The transverse change of variables has unit Jacobian. Integrating over the common azimuth and conditioning on $P=|\mathbf P|$ leaves $q\,dq\,d\theta$. The angular deviation follows from the cross and dot products,

$$
a(q,\theta)=\operatorname{atan2}\big(Pq|\sin\theta|,P^2-q^2/4\big).
$$

For cuts $L\le p_1,p_2\le U$, at a given $q$ one needs
$Pq|\cos\theta|\le\min\{U^2-P^2-q^2/4,\ P^2+q^2/4-L^2\}$.
This restricts the angle at large $q$ even if the input $q$ distribution is isotropic. Let $M_j(a)=\mathbb{E}[(a+\epsilon)^j\,\mathbf{1}_{|a+\epsilon|\le w}]$, where $\epsilon$ is the 0.04 rad Gaussian for dijets and zero for the other channels. For each target we compute

$$
I_{j,T}=\int_{0.02\,{\rm GeV}}^{0.85P} q\,dq
\int_0^{2\pi}d\theta\,
\mathbf{1}_{L\le p_1,p_2\le U}\,F_T(q,\theta)M_j(a),
\qquad \sigma_T=\sqrt{I_{2,T}/I_{0,T}}.
$$

Thus the **unnormalized** spectra contribute according to their yields before forming the two widths. An average of widths or a uniform average of normalized angular curves would change the weighting.

| Finite cuts at $P=4$ GeV, $L=3$, $U=5$ GeV | $\sigma_p$ (rad) | $\sigma_{\rm Au}$ (rad) | $\Delta\sigma$ (rad) | $B$ |
|---|---:|---:|---:|---:|
| Dijet $R=0.4$ | 0.32880 | 0.33339 | +0.00460 | 1.40% |
| Dijet $R=0.8$ | 0.34398 | 0.34780 | +0.00383 | 1.11% |
| Fixed-fragmentation dihadron | 0.31069 | 0.31607 | +0.00538 | 1.73% |
| Fiducial proxy, $\Delta\eta=3$ | 0.25299 | 0.26271 | +0.00972 | 3.84% |

Differences and percentages use unrounded widths. These are **parton** cuts. For example, when $q\le3.4$ GeV the triangle inequality puts both magnitudes in $[2.3,5.7]$ GeV, so the wide interval below accepts all input orientations. The fixed-fragmentation channel retains the same partonic cuts and the same $\zeta_i$ as the slice.

| Selection at the benchmark | $q_{\max}$ (GeV) | Dijet $R=0.4$ shift (rad) | Dihadron model shift (rad) |
|---|---:|---:|---:|
| Equal 4/4 GeV slice **with** the generator $q$ interval | 3.4 | +0.00727 | +0.00742 |
| Both in [3.5, 4.5] GeV | 3.4 | +0.00533 | +0.00544 |
| Both in [3, 5] GeV | 3.4 | +0.00460 | +0.00538 |
| Both in [2, 6] GeV | 3.4 | +0.00385 | +0.00492 |
| Both in [3, 5] GeV, tighter recoil cut | 2.4 | +0.00303 | +0.00304 |

The first row retains the old nominal scale and uses $da=dq/[P\sqrt{1-q^2/(4P^2)}]$. Restricting $q$ alone leaves a larger slice shift than the integral. Allowing the recoil to point partly along $\mathbf P$ lets it change the momentum magnitudes while generating little angular deflection. The phase-space weight and the definition of the hard scale also change. See `equal_slice_with_q_cut` and `selections` in `imbalance_results.json`.

### 3.4 Model dependence and EIC coverage

The following are **recomputed shifts**, in radians, with the [3,5] GeV cuts. Shared settings are varied identically for both targets. Target alternatives change the nuclear prescription or the pair of dipole inputs.

| Source of variation | Dijet $R=0.4$ | Fixed-fragmentation dihadron |
|---|---:|---:|
| Nominal | +0.00460 | +0.00538 |
| Shared scale factor 0.5, 2 | +0.00344, +0.00545 | +0.00411, +0.00611 |
| $g_2=0.42$, 1.26 | +0.00501, +0.00422 | +0.00592, +0.00490 |
| Jet $g_\Lambda=0$, 0.25 GeV$^2$ | +0.00550, +0.00329 | — |
| Angular resolution 0, 0.08 rad | +0.00463, +0.00449 | — |
| $\langle j_T^2\rangle=0.10$, 0.30 GeV$^2$ | — | +0.00627, +0.00420 |
| Nuclear exponent $c=2.50$, 5.82 | +0.00414, +0.01233 | +0.00486, +0.01430 |
| Woods–Saxon minimum bias, $b_{\rm imp}\le3$ fm | +0.00552, +0.00714 | +0.00645, +0.00833 |
| Separate proton and nuclear kc-rcBK evolution | +0.01048 | +0.01178 |

The scale change replaces $\alpha_s(\mu)$ by $\alpha_s(c_{\rm scale}\mu)$ in the integral and varies the hard renormalization scale with its explicit logarithm. These variations (`imbalance_results.json` → `variations`) are neither a probability distribution nor a total theory error. The alternate evolution starts at $x_0=0.025$ with initial parameters $Q_{s0}^2=0.10$ and 0.267 GeV$^2$ and evolves the targets separately. Its shift differs from the nominal one by an amount comparable to the nominal signal itself. Changing $c$ to $197^{1/3}\simeq5.82$ is a stress test. In the Woods–Saxon option, $R_{\rm Au}=6.38$ fm, diffuseness 0.535 fm and weights proportional to $b_{\rm imp}T_A(b_{\rm imp})\,db_{\rm imp}$ give mean exponents of about 2.670 and 3.649. The WW inputs are averaged over this geometry before calculating the widths. The resulting minimum bias differs from using a single mean exponent.

The **fiducial analytic proxy is particularly sensitive to modeling**. Following the clamping prescription of [Lin and Zhou, Supplemental Material](https://arxiv.org/pdf/2609.02280), it sets negative perturbative integrands to zero. At $P=4$ GeV and $Q^2=4$ GeV$^2$, $c_{\rm fid}(3)=-1.7254$ and $S_{\rm pert}$ at $b=(0.5,1,2,5)$ GeV$^{-1}$ is approximately $(1,1,1,0.983)$. The perturbative suppression is weak. Varying the common scale thus misses much of the sensitivity to nonperturbative smearing. For the unclamped variant the minimum sampled density with the [3,5] GeV cuts is $-0.0188$ times the unpolarized peak. We withhold its width.

The grid in `imbalance_scan.csv` uses $[0.75P,1.25P]$, $q\in[0.02\,{\rm GeV},0.85P]$, $y=0.85$, $Q^2\in\{1,2,4,10,25\}$ GeV$^2$, $P\in\{2.5,3,4,5,6,8,12\}$ GeV and $x_g\le0.025$. The original 181 points per channel include 46 at 45, 63 or 90 GeV. Across those 46 the largest $R=0.4$ and dihadron model shifts are +0.00831 and +0.00801 rad at 90 GeV, $Q^2=1$ GeV$^2$, $P=2.5$ GeV. Perturbative control is questionable at these low scales. The remaining energies are 140, 318, 1300 and 3500 GeV.

As a check at **89 GeV**, the $Q^2=4$, $P=4$ setting gives $x_g=0.01010$ and integrated shifts of +0.00458 (dijet) and +0.00536 rad (dihadron model). To stay below $10^{-2}$ in the leading-power estimate one can use $Q^2=2$ GeV$^2$, $P=3$ GeV, for which $x_g=0.00564$ and the shifts are +0.00702 and +0.00741 rad (`energy_check`). These are possible points for testing the model. The computed $x_g$ neglects terms of order $q^2/(ys)$, which matter near an $x_g$ threshold. At the 90 GeV benchmark the accepted dijet $\langle q^2\rangle_{\rm Au}/P^2=0.172$ and the input reaches $q/P=0.85$. The cutoff check above illustrates the uncertainty from using a leading-power description so far from the correlation limit.

## 4. Reconstructed final states

### 4.1 Event generation and matched selections

In `pythia_fastjet_study.py`, $\mathbf k_{1,2}$ are generated by the vector construction in §3.3 with **no equality constraint on their magnitudes**. The azimuth of $\mathbf q$ relative to $\mathbf P$ is uniform. The sampler uses $q\,dq$ times the unpolarized WW transform on $[0.02\,{\rm GeV},0.85P]$, with a 200-point cumulative distribution. The sole recoil input before final-state evolution is either the bare distribution or one modified by a WW Sudakov factor. The latter uses $A=N_c$, $B_s=D-C_F\ln(z_1z_2)$, a nonnegative integrated perturbative exponent and the $g_2$ term, without the analytic jet-cone and fragmentation smearing. We label it “WW” below. It includes a wide-angle soft term and nonperturbative recoil. Pythia's own initial-state shower is off.

The input is an idealized $q\bar q$ pair of flavor $u,d,s$ with weights $4:1:1$ in the photon–target center-of-mass frame, positive axis along the photon. The nominal color treatment pairs each outgoing parton with an opposite-color companion of mass 0.3 GeV, $p_z=-0.001$ GeV and zero transverse momentum to form two strings. [Pythia 8.319](https://arxiv.org/abs/2203.11601) applies time-like showers starting at $P$ and Lund fragmentation with `StringPT:sigma = 0.335` GeV. [FastJet 3.5.2](https://arxiv.org/abs/1111.6097) clusters the final visible particles. The following cuts are identical for gold and proton.

- **Dijets.** Take the two highest-$p_T$ anti-$k_T$ jets with $\eta_J>0.2$. Require $p_{T,1}>0.65P$ and $p_{T,2}>0.45P$, i.e. 2.6 and 1.8 GeV at the benchmark. Use $R=0.4$ unless indicated.
- **Leading hadrons.** Select the two highest-$p_T$ final visible hadrons (`isHadron()`) with $\eta>0.5$, requiring $p_{T,1}>0.45P$ and $p_{T,2}>0.25P$. These are 1.8 and 1.0 GeV. The original `dihadron_scaled` selection admitted all visible particles, including photons. We retain it as a separate proxy. Its candidate list also has a 1 GeV floor, relevant below $P=4$ GeV.
- **Fiducial recoil angle.** Require a leading $R=0.4$ jet with $\eta_J>0.2$, $p_{T,J}>0.65P$. Sum the transverse momenta of all visible final particles with $p_T>10^{-4}$ GeV and $|\eta_i-\eta_J|\le1.5$ to form $\boldsymbol\ell$. The tagged jet is included in the sense that its particles are subject to the same interval cut. Set $\mathbf r=\boldsymbol\ell-\mathbf p_{T,J}$, require $|\mathbf r|>0.30P$ and measure $\Delta\phi(\mathbf p_{T,J},\mathbf r)$. This observable has no second-jet requirement.

### 4.2 Widths and simulation statistics

For 40,000 generated events per target (`EIC90_S3_FULL_indep`), the table gives accepted counts inside the angular window, widths in radians and **paired Monte Carlo standard errors only**. The same events can enter several rows. The nominal seed is 230 for both targets, with 100000 added for Pythia.

| Observable | $n_p$ / $n_{\rm Au}$ | $\sigma_p$ | $\sigma_{\rm Au}$ | $\Delta\sigma\ \pm$ MC error | $B$ |
|---|---:|---:|---:|---:|---:|
| Reconstructed $R=0.4$ dijets | 24,022 / 23,637 | 0.33917 | 0.34533 | +0.00617 ± 0.00176 | 1.82% |
| Leading visible hadrons | 18,377 / 18,477 | 0.35764 | 0.36361 | +0.00597 ± 0.00225 | 1.67% |
| Original all-visible leading pair | 24,823 / 24,754 | 0.35053 | 0.35809 | +0.00755 ± 0.00186 | 2.16% |
| Jet against fiducial remainder | 30,574 / 30,322 | 0.35248 | 0.36226 | +0.00978 ± 0.00131 | 2.78% |

For the distinct momentum observable $\sqrt{\langle|\boldsymbol\ell|^2\rangle}$ the change is $1.613\to1.656$ GeV (+2.70%) among tagged events, before the remainder and angular cuts. The input $\sqrt{\langle q^2\rangle}$ goes from 1.572 to 1.612 GeV (+2.53%) over all generated events. Similar percentages on different selections cannot establish perfect recovery. The fiducial and dijet angular estimates also differ in acceptance. Their difference alone does not isolate a radiation mechanism.

The original statistical errors combined separate single-target errors in quadrature. The two targets share recoil quantiles, azimuths, flavors and starting seeds. Their subsequent shower histories can diverge. In the revision we retain the original estimate as `stat_err_quadrature` for comparison (+0.00617 ± 0.00210 rad for dijets) and calculate `stat_err` for the difference by generated event index. Let $m_{iT}$ count accepted pairs in event $i$, $s_{iT}$ sum their $a^2$, and $\bar m_T=N^{-1}\sum_i m_{iT}$. For each target the first-order influence of an event on the RMS is

$$
u_{iT}=\frac{s_{iT}-\sigma_T^2m_{iT}}{2\sigma_T\bar m_T},
\qquad
{\rm SE}(\Delta\sigma)=\frac{\operatorname{sd}_i(u_{i{\rm Au}}-u_{ip})}{\sqrt N}.
$$

Rejected events have $m=s=0$. This accounts for common input draws and for multiple associated particles in the ancillary per-trigger samples. Errors on the pre-shower **difference** can be very small because the draws are highly correlated. No such pairing is assumed for experimental data. Neither these errors nor the event counts quantify EIC reach.

### 4.3 What changes the width difference?

The first two rows below use the input partons with only the common recoil and angle ranges. The last two use the jet cuts of §4.1. The first three samples contain 30,000 generated events per target and the last has 40,000. Labels S0–S3 refer to `pythia_fastjet_results.json`.

| Objects and physics included | $\sigma_p$ | $\sigma_{\rm Au}$ | $\Delta\sigma\ \pm$ MC error (rad) |
|---|---:|---:|---:|
| S0, bare WW partons | 0.15166 | 0.17084 | +0.01917 ± 0.00015 |
| S1, partons with WW Sudakov | 0.27927 | 0.28635 | +0.00708 ± 0.00003 |
| S2, $R=0.4$ jets after time-like showers | 0.30987 | 0.31572 | +0.00585 ± 0.00124 |
| S3, $R=0.4$ jets after showers and Lund fragmentation | 0.33917 | 0.34533 | +0.00617 ± 0.00176 |

The WW Sudakov input broadens both distributions and reduces the *difference* before either jet reconstruction or fragmentation. This is the largest change in the sequence. Subsequent steps change the objects and acceptance as well as the dynamics. The S2 and S3 shifts are close on the scale of their errors. These runs do not separate a unique initial-shower contribution or show that fragmentation effects cancel.

The next table varies the event model relative to S3. Each alternative uses 30,000 generated events per target. Entries are Au-minus-proton angular RMS differences in radians with simulation errors. The hadron column always requires visible hadrons.

| Alternative | $R=0.4$ dijet | Leading hadrons | Fiducial angle |
|---|---:|---:|---:|
| Omit WW Sudakov, retain showers and Lund | +0.01330 ± 0.00185 | +0.01091 ± 0.00244 | +0.02516 ± 0.00141 |
| Connect $q\bar q$ by a single string | +0.00620 ± 0.00415 | +0.00223 ± 0.00388 | +0.00824 ± 0.00310 |
| $c=5.82$ stress test | +0.01648 ± 0.00204 | +0.01572 ± 0.00262 | +0.02531 ± 0.00154 |
| Separate kc-rcBK evolution | +0.00659 ± 0.00207 | +0.00474 ± 0.00266 | +0.01424 ± 0.00160 |
| Woods–Saxon, $b_{\rm imp}\le3$ fm | +0.00834 ± 0.00201 | +0.00647 ± 0.00260 | +0.01554 ± 0.00151 |

For the single string, the original all-visible pair gives $-0.00064\pm0.00329$ rad. Both pair estimates in that model are compatible with zero within simulation statistics. With the central geometry, the fiducial width changes from 0.35403 to 0.36957 rad (4.39%). This is an ideal impact-parameter restriction on the nuclear model. A centrality tag in data would require a response model and checks of selection bias.

The cuts themselves matter. In the S3 sample, requiring *both* jets to exceed $0.70P$ gives $+0.01496\pm0.00380$ rad. Increasing the radius to 0.8 with the original thresholds gives $+0.00815\pm0.00119$ rad. For the fiducial angle the shifts at $\Delta\eta=1$ and 4 are $+0.00873\pm0.00158$ and $+0.00998\pm0.00130$ rad. Requiring $p_{T,i}\ge0.15$ GeV and $\eta_i>0.2$ in the width-3 sum gives $+0.01041\pm0.00133$ rad. These overlapping selections do not provide independent determinations.

A separate jet-smearing test (`EIC90_det_smear`) uses 0.03 rad Gaussian azimuthal resolution and relative transverse-momentum resolution $0.50/\sqrt{E_J/{\rm GeV}}\oplus0.03$ on preselected jets. It gives $+0.00227\pm0.00213$ rad for dijets and $+0.00849\pm0.00160$ rad for the fiducial angle. The recoil sum itself remains unsmeared. This test has limited statistical precision and omits particle response and acceptance losses.

At the **lower hard scale** $P=3$ GeV and $Q^2=2$ GeV$^2$ with the same $y$ and energy ($x_g=0.00552$), `EIC90_lowPT3` gives $+0.00790\pm0.00254$ rad for dijets, $+0.00692\pm0.00273$ rad for leading hadrons and $+0.01673\pm0.00184$ rad for the fiducial angle. This 30,000-event-per-target example also lowers all scaled momentum thresholds. Both the perturbative uncertainty and the challenge of reconstructing low-energy jets limit its interpretation.

## 5. Numerical checks and comparisons

### 5.1 Finite-cut analytic projection

The standard integration uses Gauss–Legendre quadrature. For $[L,U]=[(1-h)P,(1+h)P]$ the cut begins to restrict the angle at $q=2hP$. We split the integral there and use $q-2hP\propto u^2$ in the upper panel to resolve the endpoint. The direct Hankel transform integrates in $b$ out to the WW interpolation cutoff of 80 GeV$^{-1}$, with panels at the Sudakov knots. The table gives shifts in radians for [3,5] GeV. Extra digits show numerical changes only.

| Calculation | Dijet $R=0.4$ | Fixed-fragmentation dihadron |
|---|---:|---:|
| 32 $q$ nodes per panel, 20 azimuth, 4 radial per panel | +0.00459669 | +0.00538228 |
| 64, 40, 6 (standard) | +0.00459669 | +0.00538228 |
| 128, 80, 10 | +0.00459669 | +0.00538228 |
| 128, 80, 10 with WW and Sudakov tables doubled to 1000 and 440 | +0.00459406 | +0.00537949 |
| Original Ogata transform, $N=600$, step 0.015, 150 $q$ table points | +0.00459399 | +0.00537703 |
| Ogata, $N=900$, step 0.010, 300 points | +0.00459540 | +0.00537909 |

The changes from the transform and interpolation tables exceed those from refining the angular and radial quadrature alone. Rebuilding both targets with $c=1$ gives zero difference in all four channels (`imbalance_results.json` → `convergence`).

**Independent projection check.** `cartesian_check.py` uses the original 150-point spectrum, places $\mathbf P$ along the horizontal axis, intersects the annulus in $(q_x,q_y)$ with the two momentum cuts, and subtracts the two azimuths directly. It integrates the Gaussian numerically. At order 192 it gives +0.00459393 and +0.00537704 rad. The absolute differences from the polar calculation with that same spectrum are $6.41\times10^{-8}$ and $1.44\times10^{-8}$ rad (`cartesian_results.json`). This checks the measure, cuts and angular smearing. The two projections share the underlying spectrum.

**Positivity.** At each quadrature $q$ we check both endpoints of the accepted $\cos(2\theta)$ range, since the density is linear in that variable. Of 724 finite-cut grid rows, 721 give width differences. In 46 of those, the $R=0.8$ density is negative at some orientations *outside* the cuts. Three fiducial rows have negative density *within* the cuts. We leave their shifts blank. They occur at $(\sqrt{s},Q^2,P)=(90,25,6),(140,10,8),(140,25,8)$ in GeV units. With the doubled tables and fine quadrature the lowest density relative to the unpolarized peak remains $-6.03\times10^{-4}$, $-8.37\times10^{-5}$ and $-5.27\times10^{-4}$ respectively (`positivity_check`). This test samples the radial range. It gives no guarantee between nodes. The legacy slice procedure clips negative values to zero and holds the lowest tabulated spectrum value below 0.02 GeV. We keep those outputs for comparison only.

### 5.2 Checks against other calculations

In `validation_results.json`, a separate evolution with identical target inputs gives a nuclear ratio of unity at each of seven recoil points at both leading order and with the NLO ingredients. The computed $c_{\rm fid}$ values for interval widths 1, 2 and 3 are 1.274, $-0.431$ and $-1.725$. These checks exercise normalization and the recoil kernel.

The comparison to [Caucal et al., Figs. 2–3](https://arxiv.org/pdf/2308.00022#page=4) uses a separate evolution at $x_B=0.00055$, $A^{1/3}=6$. At $q=1$ GeV the nuclear zeroth harmonic is $7.64\times10^{-9}$ in the figure convention, versus roughly $6.9\times10^{-9}$ read from the figure. The second harmonic ratio at $q=1.5,2.5$ GeV is 0.96% and 2.32%, versus about 0.5% and 1.2%. The harmonic differs appreciably.

For the $20\times250$ GeV comparison with [Duan et al., Fig. 8](https://arxiv.org/pdf/2609.03434), `cal_2609_Ep250` uses $Q^2=5.5$ GeV$^2$, $y=0.70$, $P=3.6$ GeV and $c=2.57$. The leading visible trigger above 2 GeV is paired with all visible associates in [1,2] GeV, with $\eta>0.5$. We get $0.3980\to0.4048$ rad or $+0.00681\pm0.00311$ rad, well below the published shift of +0.033 rad. The code label `2609` refers to the momentum thresholds only. Their figure averages over $4<Q^2<8$ GeV$^2$ and $0.6<y<0.8$ with $0.1<z_h<0.5$. Our fixed-point comparison applies no $z_h$ cut. The particle selection and radiation model also differ. The ancillary analytic `cal_2609_03434` uses fixed unequal parton magnitudes. Neither comparison calibrates a nuclear uncertainty for the benchmark.

### 5.3 Event inputs and precision

`verify_event_inputs.py` integrates the actual input sampler. Linear interpolation of the inverse cumulative distribution makes $q$ uniform within each tabulation interval with probability equal to its CDF increment. Integrating over these intervals and uniform orientation, with no cut on the individual parton momenta, gives shifts of +0.019287 rad (S0) and +0.007034 rad (S1). The corresponding samples give +0.019174 and +0.007079 rad. Replaying the draws with a dot-product angle and deleting one matched event at a time gives jackknife errors 0.00014739 and 0.00003119 rad, compared with the linearized 0.00014735 and 0.00003119 rad. This check isolates the sampling of imbalance before showering. Section 3.3 uses different recoil kernels and parton cuts.

In S3 all 40,000 events per target completed. Among the first 200 events for each target, the maximum norm of the transverse momentum mismatch, summing *all* final particles before visibility cuts relative to the input system, was below $1.3\times10^{-12}$ GeV. This checks the injected parton systems only.

The statistics check in `pythia_fastjet_results.json` → `convergence` repeats the same two S3 selections at another seed (700), with only the relevant radius and interval evaluated. The rows reuse that seed and should not be combined as independent measurements. The 60,000-event shifts are consistent with the separate 40,000-event results in §4.2.

| Generated per target | Dijet $R=0.4$ shift (rad) | Fiducial angle shift (rad) |
|---:|---:|---:|
| 5,000 | +0.00985 ± 0.00486 | +0.00905 ± 0.00380 |
| 15,000 | +0.00689 ± 0.00291 | +0.00950 ± 0.00218 |
| 30,000 | +0.00932 ± 0.00204 | +0.00960 ± 0.00153 |
| 60,000 | +0.00623 ± 0.00146 | +0.00954 ± 0.00109 |

## 6. What can be concluded about an EIC window?

The matched simulations resolve a positive difference within their nominal settings. The fiducial angle and tighter dijet selections merit comparison with the usual two-jet selection. Even at fixed energy the shift varies with the recoil cut, choice of objects and nuclear model. A change in the absolute width, the peak height or the number of pairs per trigger need not track the Au-minus-proton RMS difference. The low-$P$ region can yield larger shifts while bringing the perturbative and nonperturbative scales closer together.

There are three main limitations.

1. **Hard scattering and nuclear input.** The calculation is conditional on a single $P,z,y,Q^2$ at each point. It uses the back-to-back approximation with a Gaussian WW construction and neglects full non-back-to-back quadrupole dynamics, power corrections in $q^2/P^2$ and $Q_s^2/P^2$, other hard channels such as photon–quark scattering and higher orders. The nominal dipole prescription evolves the proton first. The alternate evolution and geometry are sensitivity tests.
2. **Radiation and fragmentation.** The analytic kernels and the WW input followed by a time-like shower are two modeling choices. The two give no statistical estimate of theory uncertainty. A fixed pair of fragmentation fractions cannot represent the full leading-hadron selection. The event generator here starts from the outgoing pair and model color partners. Target remnants, nuclear breakup and cold-nuclear-matter energy loss could change both jet and recoil observables.
3. **Distinguishability.** The event counts in §4 were chosen for numerical sampling. Establishing a measurable window requires matched rates and luminosities, background and detector response, control of angular and momentum migrations, an experimentally realizable centrality estimator and correlated uncertainties for the two targets. Those ingredients are outside this calculation. A positive simulated difference alone neither selects nor rules out an experimental window.

## 7. Reproduction

The [README](README.md) gives the pinned checkpoint, dependencies and commands. Run `bash run_all.sh` from this folder to regenerate the calculations and `result.json`. The optional `python3 verify_event_inputs.py` performs the input replay in §5.3. To check the supplied data without generating events, run `python3 verify_results.py`. It checks the checkpoint digest, the match between slice and integrated grid coordinates, the withheld entries, the width arithmetic, convergence and equal-target checks, the event summaries and agreement with `result.json`.
