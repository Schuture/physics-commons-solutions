# PC-002826 · Photon couplings of symmetrons and $n\ne1$ chameleons

## 1. Result and scope

**Partial result.** Stellar cooling and published CAST helioscope results give complementary information on the photon scale $M_\gamma$ for specified chameleons and symmetrons. The estimates apply on the transparent part of parameter space. All scales refer to the photon operators with the conventional factor of $1/4$ in §2. We find **no electron-scale bound from this analysis**. The disformal scattering rate has a photon–electron degeneracy, and the cross section used in the original submission does not predict the measured xenon energy distribution.

* For chameleons with $\Lambda=2.4$ meV and $\beta_m=100$, the solar luminosity and calibrated horizontal-branch (HB) estimates put the weak-coupling edges of the excluded regions at $M_\gamma\simeq2.425\times10^9$ and $1.515\times10^{10}$ GeV, respectively. These are nearly the same across the powers in §4. CAST's own tachocline analysis gives about $4.3\times10^7$ GeV for $n=2,4,6$. Our separate full-Sun CAST estimate is a sensitivity comparison only. The mass selection changes appreciably at $\Lambda=1\,\mu\mathrm{eV}$.
* For a symmetron with $\mu=1$ meV and $\beta_m=10^{15}$, the **linear production** level at $0.03L_\odot$ moves from $\log_{10}D=43.092$ in a magnetic tachocline model to $39.388$ with full-Sun Primakoff and magnetic production. Here $D=2M_{\rm Pl}^2/(M_\gamma^2\sqrt{\lambda})$. This comparison holds the scalar background fixed.
* For the **quadratic photon vertex**, at $\mu=1$ meV and $\beta_m=9.143\times10^{23}$, the pair cooling intervals in the two-scattering-channel estimate are approximately $(0.0143,30.92)$ GeV in the Sun, $(0.114,364.69)$ GeV in HB and $(413,2586)$ GeV for SN1987A. They assume light, dilute scalars, negligible additional opacity and the other conditions in §6. Earlier one-sided cooling bounds on the same $\gamma\gamma\to\phi\phi$ process were given by [Olive and Pospelov](https://arxiv.org/pdf/0709.3825#page=10) (SN1987A), [Cox, Dolan and Hiskens](https://arxiv.org/pdf/2412.17308) (HB and SN1987A), and [Gan et al., Appendix F, Eq. (F4) / HTML Eq. (197)](https://arxiv.org/pdf/2504.11522), whose massless Maxwell–Boltzmann bounds convert to $M_\gamma\gtrsim2.55$ TeV (SN1987A), $354$ GeV (HB), and $113$ GeV (red giants, RG, stronger than our solar upper edge of $30.92$ GeV). Our calculation adds Bose–Einstein photon statistics and finite plasma mass $\omega_p$, local symmetron effective mass $m_s(\rho)$, full AGSS09 radial solar integration, explicit two-channel photon-plus-nucleon escape boundaries $\tau_N+\tau_\gamma<1$ (showing that nucleon scattering closes SN1987A above $\beta_m=8.48\times10^{28}$, HB above $2.68\times10^{32}$, and the Sun above $1.20\times10^{33}$, so the solar window extends below HB's $0.114$ GeV photon-trapping edge—and a $0.45\,M_\odot$ RG core's $\sim0.08\text{–}0.09$ GeV scale—and remains transparent across $2.68\times10^{32}\le\beta_m<1.20\times10^{33}$ for light scalars where SN1987A, HB, and denser RG cores are nucleon-opaque), and a joint comparison with broken-phase linear channels at fixed $\lambda$ (§6.4).

For symmetrons, the exclusions here come from stellar tests. The helioscope comparison is a sensitivity estimate. The quoted precision distinguishes numerical calculations. The astrophysical and detector models are substantially less precise. These are separate benchmark tests, without a combined confidence level or a global viability claim.

## 2. Models and conventions

Use natural units, mostly-plus metric, $M_{\rm Pl}=(8\pi G)^{-1/2}=2.43536\times10^{18}$ GeV, canonical scalar kinetic and Maxwell terms and, in both models, $\partial_\mu\phi\,\partial_\nu\phi\,T_e^{\mu\nu}/M_e^4$. Lower-case $m_e$ denotes the electron mass. Matter density $\rho$ in the equations is rest energy density, with $1\,{\rm g\,cm^{-3}}=4.31013\times10^{18}\ {\rm eV}^4$. We use density-only, local minima and neglect changes to the background from the photon and disformal sectors. The expansion requires small photon kinetic corrections and a valid low-energy effective theory.

**Scale convention.** The terms below include $1/4$. To use the magnitudes of the literal operator coefficients in the problem, multiply every reported $M_\gamma$ (both ends of an interval) by **4 for a chameleon** and **2 for a symmetron**. Rate comparisons do not determine the sign of a coupling.

### 2.1 Chameleon

$$
{\cal L}_{\rm int}=-\frac{\beta_m\rho}{M_{\rm Pl}}\phi
-\frac{\phi F_{\mu\nu}F^{\mu\nu}}{4M_\gamma},\qquad
\beta_\gamma=\frac{M_{\rm Pl}}{M_\gamma},\qquad
V=\Lambda^4+\frac{\Lambda^{4+n}}{\phi^n}.
$$

For $n>0$, $\beta_m>0$ and $\phi>0$ the minimum and mass are

$$
\phi_{\min}=\left(\frac{n M_{\rm Pl}\Lambda^{4+n}}{\beta_m\rho}\right)^{1/(n+1)},
\qquad m^2=\frac{(n+1)\beta_m\rho}{M_{\rm Pl}\phi_{\min}}.
$$

Thus $m^2\propto\rho^{(n+2)/(n+1)}$. The even negative example $n=-4$ uses $V=\lambda_c\phi^4/4$ up to a constant, $\lambda_c=4$ for the stated power law. Then $\phi_{\min}=-[\beta_m\rho/(\lambda_c M_{\rm Pl})]^{1/3}$ and $m^2=3\lambda_c\phi_{\min}^2$. All these branches have a stable classical minimum with increasing mass. This is the screening criterion used to select powers. For example, at $n=4$ the supplied torsion and atom curves give $\beta_m\simeq11.6$ and $2728$ at $\Lambda=2.4$ meV, bracketing the benchmark. This check does not test all fifth-force data.

### 2.2 Symmetron

$$
{\cal L}_{\rm int}=-\frac{\beta_m\rho}{2M_{\rm Pl}^2}\phi^2
-\frac{\phi^2 F_{\mu\nu}F^{\mu\nu}}{4M_\gamma^2},
\qquad V=-\frac{\mu^2}{2}\phi^2+\frac{\lambda}{4}\phi^4,\quad \lambda>0.
$$

Write $\rho_*=\mu^2 M_{\rm Pl}^2/\beta_m$, $x=\rho/\rho_*$. In a homogeneous medium,

$$
\sqrt{\lambda}\,\phi_0=\mu\sqrt{\max(1-x,0)},\qquad
m_s^2=\mu^2\begin{cases}2(1-x),&x<1,\\ x-1,&x\ge1.\end{cases}
$$

The sign of the broken minimum is immaterial here. For fluctuations $s_\phi=\phi-\phi_0$ the linear photon coupling is

$$
g_{\rm lin}=\frac{2\phi_0}{M_\gamma^2}
=\frac{D\sqrt{\lambda}\,\phi_0}{M_{\rm Pl}^2},
\qquad M_\gamma=M_{\rm Pl}\sqrt{\frac{2}{D\sqrt{\lambda}}}.
$$

We match the magnitude of the magnetic mixing vertex in [Banks, Davis and Visinelli (BDV), Eq. (17)](https://arxiv.org/pdf/2604.09283#page=6), hence $D=\beta_\gamma^{\rm BDV}/\sqrt\lambda$ **in that vertex convention**. The quadratic contact term for fluctuations survives in both phases. The linear coupling vanishes when symmetry is restored. For example, $\rho_t\simeq0.20\ {\rm g\,cm^{-3}}$ at the tachocline while the adopted rock and liquid xenon densities are $2.7$ and $2.94\ {\rm g\,cm^{-3}}$. For $\rho_t<\rho_*<2.94\ {\rm g\,cm^{-3}}$, the tachocline can be broken and xenon symmetric. The rock has its own transition at $2.7$. Local propagation requires $\omega>m_s$ along the path.

## 3. What a recoil measurement would determine

### 3.1 Recoil kinematics

[Vagnozzi et al., Appendix C](https://arxiv.org/pdf/2103.15834#page=18) obtain $k'\simeq k$ and $E'_e-m_e\simeq(1-\cos\theta)\omega^2/m_e$ in Eqs. (C16) and (C24) of arXiv v3 (the relations cited as 60 and 68 in the review). The integrated disformal cross section in (C27), $m_e^2\omega^4/(8\pi^2 M_e^8)$, still has an outgoing scalar. It supplies no justification for setting the deposited energy equal to $\omega$.

For a free stationary electron and negligible projectile mass, imposing the final electron mass shell gives

$$
\omega'=\frac{\omega}{1+(\omega/m_e)(1-\cos\theta)},\qquad
E_R=\omega-\omega',\qquad
E_R^{\max}=\frac{2\omega^2}{m_e+2\omega}.
$$

At $\omega=3$ keV the maximum recoil is **0.03482 keV** (leading expansion $0.03523$ keV). The 29 centers of the supplied [XENONnT data](https://doi.org/10.1103/PhysRevLett.129.161805) span $1.5$–$29.5$ keV. Reaching the first center in this free-particle test takes $\omega\ge(E_R+\sqrt{E_R^2+2m_e E_R})/2=20.34$ keV. Bin centers are distinct from thresholds. This test does not exclude an energetic solar tail, resolution leakage or inelastic response of a bound atom.

A recoil prediction requires folding the incident spectrum with $d\sigma_{\rm Xe}/dE_{\rm dep}$, then with the measured-energy response and selection efficiency. A bound-electron ionization calculation must account for the escaping scalar, the binding energies and momentum transfer. We withdraw the full-deposition fit and all inferred $M_e$ limits for **both** models. No xenon likelihood or alternate conformal exclusion is used. The bin-by-bin kinematic calculation is in `chameleon_bounds.py`, function `recoil_check`.

### 3.2 The degeneracy remains

At fixed mass profile, in the optically thin regime, one insertion of the disformal operator in a detection amplitude gives an $M_e^{-8}$ rate factor. With photon production, a putative signal contribution would scale as

$$
R_c\ \propto\ \beta_\gamma^2 M_e^{-8}\ \propto\ M_\gamma^{-2}M_e^{-8},
\qquad
R_{s,\rm lin}\ \propto\ D^2 M_e^{-8}\ \propto\ \lambda^{-1}M_\gamma^{-4}M_e^{-8}.
$$

The contact pair flux instead has the $M_\gamma^{-4}$ factor without a VEV. At fixed scalar parameters it gives the same symmetron slope. These proportionalities presume the flux and response shapes are fixed and ignore other production and detection operators. The slopes of constant-rate lines in $(\log M_e,\log M_\gamma)$ are $-4$ and $-2$. The [chameleon](figures/chameleon_degeneracy_Mgamma_Me.png) and [symmetron](figures/symmetron_degeneracy_Mgamma_Me.png) figures illustrate these directions using arbitrary rate normalizations. The bars below them show the separate photon-only restrictions in §6.4 for explicit parameter choices.

Cooling and CAST can restrict $M_\gamma$ without a disformal detection amplitude **provided electron interactions do not impede escape**. Even a valid upper bound $X$ on $\beta_\gamma({\rm eV}/M_e)^4$ and a separate upper bound $B$ on $\beta_\gamma$ would allow every positive $M_e$ in the domain of the model by choosing $0<\beta_\gamma<\min[B,X(M_e/{\rm eV})^4]$. The same argument holds with $D$. An intersection at a chosen photon coupling would be conditional on fixing that coupling. There is no marginal lower limit on $M_e$ from these two inequalities.

## 4. Linear photon production and laboratory comparison

### 4.1 Calculations

We follow the transverse solar channels of [O'Shea et al.](https://arxiv.org/pdf/2406.01691) with the following explicit normalization. Write $g=1/M_\gamma$ for a chameleon or $g=g_{\rm lin}(r)$ for a symmetron. For local mass $m$, let $k_\gamma^2=\omega^2-\omega_p^2$, $k_s^2=\omega^2-m^2$, $f=(e^{\omega/T}-1)^{-1}$, $u=(k_\gamma^2+k_s^2)/(2k_\gamma k_s)$ and $v=\kappa^2/(2k_\gamma k_s)$. Include only open modes. The two source terms integrated over a spherical shell are

$$
\frac{d^2\dot N_P}{dr\,d\omega}=
 \frac{\alpha g^2}{4\pi}r^2 n_Z f\,\omega^2\frac{k_s}{k_\gamma}
 \int_{-1}^1\frac{1-z^2}{(u-z)(u+v-z)}\,dz,\qquad
n_Z=\frac{\kappa^2 T}{4\pi\alpha},
$$
$$
\frac{d^2\dot N_B}{dr\,d\omega}=
 \frac{2g^2}{\pi}r^2\langle B_\perp^2\rangle f
 \frac{\omega k_s^3\Gamma_\gamma}
 {(\omega_p^2-m^2)^2+\omega^2\Gamma_\gamma^2}.
$$

The Primakoff expression includes both transverse bath modes. We use the supplied AGSS09 $\kappa$, with electrons already included in $n_Z$. The magnetic term uses free-free and Thomson damping (tabulated Gaunt factors in `data/agss09.npz`). The default radial field amplitudes are $(1600,27,3.5)$ T in the radiative, tachocline and convective components of `b_solar_ev2`, with angular factor $4/5$. Solar estimates use $L=\int \omega\,d\dot N$ and $L_{\max}=0.03 L_\odot$. The grid spans $r/R_\odot=0.0015$–$0.985$.

**HB.** Use the Primakoff term in pure helium at $10^4\ {\rm g\,cm^{-3}}$, $T=8.6$ keV, giving $\omega_p=2.038$ keV and $\kappa=27.20$ keV. For linear emission we normalize the allowed central specific loss to the massless result at $g=6.6\times10^{-11}\ {\rm GeV}^{-1}$, the [Ayala et al. axion benchmark](https://arxiv.org/pdf/1406.6053). This gives $37.39\ {\rm erg\,g^{-1}\,s^{-1}}$. Applying $10\ {\rm erg\,g^{-1}\,s^{-1}}$ directly instead gives a massless scale $2.93\times10^{10}$ GeV. The calibration is a proxy for a stellar profile, without a new stellar-evolution fit. The two-photon channel has a different temperature dependence and uses its own stated cut in §6.

**Inverse Primakoff estimate.** Denote the angular integral above by $I(u,v)$. The scalar equilibrium number density per unit energy is $f\omega k_s/(2\pi^2)$ and the speed is $k_s/\omega$. Dividing the production rate per unit volume and energy by their product gives the net attenuation per unit length in the same static-target approximation,
$$
\frac{d\tau_P}{dr}=\frac{\alpha g^2 n_Z}{8}\frac{\omega^2}{k_\gamma k_s}I(u,v).
$$
This includes both final transverse states. We evaluate it for light scalars, on the central paths in §6.1, with 256 angular nodes for the Sun and 512 for HB. It is a check at representative energies, without a transport solution.

**CAST data.** [The 2018 GridPix analysis, Table 3](https://arxiv.org/pdf/1808.00066#page=17) gives observed 95% upper limits on $\beta_\gamma$ of $5.69\times10^{10}$ for $n=2$ and $5.67\times10^{10}$ for $n=4,6$. They correspond to $M_\gamma>4.28\times10^7$ and $4.30\times10^7$ GeV respectively in the convention of §2. These published exclusions use CAST's nonresonant tachocline model, $1<\beta_m<10^6$, at the dark-energy scale. We do not transfer them to other potentials, symmetrons or a different source spectrum.

**CAST sensitivity to the modeled flux.** For comparison we use the rounded reference $\beta_\gamma=5.7\times10^{10}$ with a nominal $10$ T shell at $0.70R_\odot$ of width $0.01R_\odot$ and a light coherent reference particle. For a coupling parameter $a$ ($\beta_\gamma$ or $D$), calculate
$$
S_a=\int_{0.2\,{\rm keV}}^{10\,{\rm keV}}d\omega\,
\frac{d\dot N}{a^2d\omega}
\left(\frac{M_{\rm Pl}g_{\rm bore}}{a}\right)^2
\operatorname{sinc}^2\!\left(\frac{m_{\rm bore}^2 L}{4\omega}\right),
\qquad
a_{\rm proxy}=5.7\times10^{10}(S_{\rm ref}/S_a)^{1/4}.
$$
Here $\operatorname{sinc} y=\sin y/y$, $L=9.26$ m, $R=2.15$ cm and $\rho_{\rm bore}=10^{-12}\ {\rm g\,cm^{-3}}$. The positive-power bore mass has a floor $1/(0.55 R)$. We require $m_{\rm Pb}<5$ keV at $11.34\ {\rm g\,cm^{-3}}$. For symmetrons we impose an approximate geometric cut for a broken bore with $\mu R>\pi/\sqrt2$ and quote only $\mu\le1$ meV, avoiding under-resolved rapid oscillations. We apply the same $9$ T bore field to both signals, so its normalization cancels. This is a flat-response flux and coherence recast of the **linear** signal. The source normalization requires care.

[CAST, p. 5](https://arxiv.org/pdf/1808.00066#page=5) uses a random-walk model with $L_{\rm ref}=0.10L_\odot$ at $\beta_\gamma=6.46\times10^{10}$. At this same coupling the unscaled local damping formula for the $10$ T shell gives just $5.3974\times10^{-7}L_\odot$. Using this shell directly as the reference made the original recast too strong. We **withdraw the recast exclusion in the original submission**. We now use only the shell's spectral shape and multiply its reference flux by
$$
F_{\rm ref}=\frac{0.10}{L_{\rm shell}(6.46\times10^{10})/L_\odot}
=1.85273\times10^5 .
$$
This multiplies $S_{\rm ref}$ alone. It does not rescale the tested full-Sun spectra or the $30$ T symmetron comparison. At $n=2,\ \Lambda=2.4$ meV, $\beta_m=100$, the inferred scale decreases by $F_{\rm ref}^{1/4}=20.75$ from the original $3.177\times10^9$ to $1.531\times10^8$ GeV. At fixed $\lambda$ the symmetron scale decreases by $F_{\rm ref}^{1/8}$. These values are **proxies only**. Luminosity matching does not reconstruct the reference spectrum in the detector, angular acceptance, response or likelihood. We use none of these proxies as exclusions.

### 4.2 Chameleon benchmarks

At $\beta_m=100$, the following table gives core masses, solar and HB **upper edges** of the excluded $M_\gamma$ regions in the transparent approximation, and the separate CAST sensitivity proxy. For example, in the light $n=2$ case solar energy loss exceeds the cut for $M_\gamma<2.425\times10^9$ GeV while the scalars escape. The central inverse-Primakoff $\tau=1$ estimates for light scalars are $607$ GeV in the Sun at 3 keV and $4.28\times10^3$ GeV in HB at $3T$. Thus a solar or HB edge does not exclude arbitrarily small $M_\gamma$. The CAST comparison also requires solar escape.

<!-- chameleon-table -->
| $\Lambda$ | $n$ | $m_{\odot,c}$ (eV) | $m_{\rm HB}$ (eV) | Solar | HB | CAST proxy |
|---|---:|---:|---:|---:|---:|---:|
| 2.4 meV | $1/2$ | 2.023 | 66.78 | 2.425 | 15.15 | 0.1531 |
| 2.4 meV | $2/3$ | 1.485 | 42.64 | 2.425 | 15.15 | 0.1531 |
| 2.4 meV | 1 (reference) | 0.9871 | 22.97 | 2.425 | 15.15 | 0.1531 |
| 2.4 meV | 2 | 0.5734 | 9.407 | 2.425 | 15.15 | 0.1531 |
| 2.4 meV | 3 | 0.4727 | 6.511 | 2.425 | 15.15 | 0.1531 |
| 2.4 meV | 4 | 0.4369 | 5.418 | 2.425 | 15.15 | 0.1531 |
| 2.4 meV | 6 | 0.4209 | 4.631 | 2.425 | 15.15 | 0.1531 |
| 2.4 meV | 10 | 0.4438 | 4.378 | 2.425 | 15.15 | 0.1531 |
| 2.4 meV | 50 | 0.7798 | 6.623 | 2.425 | 15.15 | 0.1531 |
| 2.4 meV | 200 | 1.502 | 12.37 | 2.425 | 15.15 | 0.1531 |
| any | $-4$ | 0.06517 | 0.264 | 2.425 | 15.15 | 0.1531 |
| $1\,\mu{\rm eV}$ | $1/2$ | $2.378\times10^{5}$ | $7.852\times10^{6}$ | — | — | — |
| $1\,\mu{\rm eV}$ | $2/3$ | $8.019\times10^{4}$ | $2.302\times10^{6}$ | — | — | — |
| $1\,\mu{\rm eV}$ | 1 (reference) | $1.658\times10^{4}$ | $3.859\times10^{5}$ | — | — | — |
| $1\,\mu{\rm eV}$ | 2 | $1.376\times10^{3}$ | $2.258\times10^{4}$ | — | 11.15 | — |
| $1\,\mu{\rm eV}$ | 3 | 428.8 | $5.907\times10^{3}$ | 2.413 (P only) | 14.89 | —* |
| $1\,\mu{\rm eV}$ | 4 | 221.1 | $2.742\times10^{3}$ | 2.432 | 15.1 | 0.1538 |
| $1\,\mu{\rm eV}$ | 6 | 109.3 | $1.202\times10^{3}$ | 2.426 | 15.14 | 0.1532 |
| $1\,\mu{\rm eV}$ | 10 | 62.84 | 619.9 | 2.426 | 15.15 | 0.1531 |
| $1\,\mu{\rm eV}$ | 50 | 48.03 | 407.9 | 2.425 | 15.15 | 0.1531 |
| $1\,\mu{\rm eV}$ | 200 | 77.98 | 642.3 | 2.426 | 15.15 | 0.1532 |
<!-- /chameleon-table -->

Solar, HB and CAST proxy columns are in $10^9$ GeV. A dash denotes an omitted estimate. We keep the original analysis cuts $m_{\odot,c}<T_{\odot,c}=1335$ eV for Sun and CAST, and $m_{\rm HB}\le10T_{\rm HB}$ for HB. These define the sampled regimes. A failed mass cut does not establish trapping or rule out production in outer shells. In particular, the original claim of trapping at $n=50,200$ and $1\,\mu\mathrm{eV}$ contradicted the masses in the saved calculation. Both now appear in the table.

\* For $n=3$ at $1\,\mu\mathrm{eV}$, $m(r)$ crosses $\omega_p(r)$. The sampled magnetic enhancement is sensitive to both the field and resolution. Holding the 300-energy grid fixed, the combined solar scale in units of $10^9$ GeV is $7.17$, $8.61$, $10.03$ and $30.08$ on 200, 400, 800 and all 1968 radii. The Primakoff scale stays between $2.4132$ and $2.4135$. We quote a Primakoff baseline here and withhold the corresponding resonant CAST estimate as a constraint. The unfiltered model outputs are retained for comparison in `results/chameleon_results.json`. See the [matter-coupling scan](figures/chameleon_Mgamma_vs_betam.png).

The laboratory channels carry different assumptions. For instance, with a $2.33$ eV laser, a vacuum density of $10^{-12}$ and wall density of $8\ {\rm g\,cm^{-3}}$, the simple GammeV–CHASE mass window $m_{\rm vac}<2.33\ {\rm eV}<m_{\rm wall}$ opens in the displayed $1\,\mu\mathrm{eV}$ examples. We use this only as a mass-window check. For [Elder and Sakstein's hydrogen model](https://arxiv.org/pdf/2305.15638), $\langle r^{-2}\rangle_{1s,2s}=(2,1/4)/a_0^2$ gives $(2-1/4)/2=7/8$ in the linearized photon shift. At $n=1,\ \beta_m=10^3,\ \Lambda=2.4$ meV the formal pure electromagnetic scale is $411.4$ GeV ($622.0$ GeV with coefficient 2). The assumed matter-dominated proton interior fails there. We do not use this or the auxiliary magnetic moment, afterglow or starlight estimates as exclusions.

### 4.3 Symmetron linear production levels

The solar magnetic shell comparison uses $B_t=30$ T at $0.70R_\odot$, width $0.01R_\odot$, with $\langle B_\perp^2\rangle=2B_t^2/3$. The full calculation integrates both terms in §4.1 at all radii with $\rho<\rho_*$. The entries are $\log_{10}D$ at the indicated single-channel level. They are conversion factors for a specified $\lambda$, subject to the escape and background checks below. In particular we omit every opaque core from this table, including for solar production entering CAST.

<!-- linear-table -->
| $\mu$ | $\beta_m$ | Shell | Full Sun | HB | CAST proxy |
|---|---:|---:|---:|---:|---:|
| 0.1 meV | $9.143\times10^{21}$ | 44.092 | 40.388 | 39.594 | 41.588 |
| 0.1 meV | $9.143\times10^{26}$ | 44.095 | 41.215 | — | 41.914 |
| 0.1 meV | $4.611\times10^{28}$ | 44.331 | 42.628 | — | 42.524 |
| 1 meV | $10^{15}$ | 43.092 | 39.388 | 38.593 | 40.588 |
| 1 meV | $9.143\times10^{23}$ | 43.092 | 39.388 | 38.594 | 40.588 |
| 1 meV | $9.143\times10^{28}$ | 43.095 | 40.215 | — | 40.914 |
| 1 meV | $4.611\times10^{30}$ | 43.331 | 41.628 | — | 41.524 |
| 1 eV | $9.143\times10^{29}$ | 40.086 | 36.388 | 35.594 | — |
<!-- /linear-table -->

A missing HB entry here has $\phi_0^{\rm HB}=0$. At $\mu=1$ meV, $\beta_m=10^{15}$, adding the full solar channels lowers the $D$ level by a factor $5055$ ($3.704$ dex). At $\rho_*=1.5\rho_t$ ($\beta_m=4.6114\times10^{30}$) the change is $1.703$ dex, with $L_P/L_B\simeq1124$ on the default grid. This is a change in $D$, so the gain in $M_\gamma$ at fixed $\lambda$ is its square root. In the weak-screening limit $M_\gamma=\sqrt{2\mu M_\gamma^{\rm cham}/\sqrt\lambda}$ at the corresponding linear level. For instance at $1$ meV, $\beta_m=10^{15}$ the solar level corresponds to $0.06964\,\lambda^{-1/4}$ GeV.

Linear-only levels can be inside the pair cooling or opaque region. For instance at $1$ meV and $4.6114\times10^{30}$, the formal solar level at $\lambda=1$ is $0.00528$ GeV, already below the photon scattering edge in §6. Also the prescribed VEV requires that the added magnetic mass term $B^2/M_\gamma^2$ be small relative to $|\mu^2-\beta_m\rho/M_{\rm Pl}^2|$ where production matters. A level failing these conditions does not give a stand-alone exclusion. Section 6 explains the separate pair calculation.

## 5. Two photons to two scalars

### 5.1 Precedents and scale conversions

Three earlier works already bounded the quadratic photon coupling via thermal $\gamma\gamma\to\phi\phi$ stellar cooling. We refine these estimates for the symmetron operator in §2.2 without equating the full potentials of the different models.

1. **[Olive and Pospelov (OP), arXiv:0709.3825](https://arxiv.org/pdf/0709.3825)** used $\gamma\gamma\to\phi\phi$ for SN1987A cooling with the same core density, temperature and specific-loss criterion as here, Eqs. (3.9)–(3.12). OP's field has kinetic coefficient $M_*^2/2$ and gauge function $B_F=1+\xi_F(\phi_{\rm OP}-\phi_F)^2/2+\cdots$, Eqs. (2.2)–(2.3). For the canonically normalized fluctuation $\varphi=M_*\delta\phi_{\rm OP}$ the term is $-\xi_F\varphi^2 F^2/(8M_*^2)$. Thus, for positive $\xi_F$,
$$
C\equiv M_*/\sqrt{\xi_F},\qquad M_\gamma=\sqrt{2}\,C,\qquad
\frac{Q}{T^9}=\frac{A_C}{C^4}=\frac{A_\gamma}{M_\gamma^4},
\quad A_\gamma=4A_C .
$$
Their quoted $C\gtrsim3$ TeV corresponds to **$M_\gamma\gtrsim4.24$ TeV**.

2. **[Cox, Dolan and Hiskens, Phys. Rev. D 113, 115031 (2026), arXiv:2412.17308](https://arxiv.org/pdf/2412.17308)** (§IV.B and Appendix A) derived massless Maxwell–Boltzmann $\gamma\gamma\to\chi\chi$ cooling bounds for $\mathcal{L}\supset \frac{\alpha}{8\pi\Lambda_s^2}\chi^2 F^2$, so $M_\gamma=\sqrt{2\pi/\alpha}\,\Lambda_s\simeq29.343\,\Lambda_s$. Their HB ($\Lambda_s\gtrsim12.1$ GeV) and SN1987A ($\Lambda_s\gtrsim86.1$ GeV) bounds correspond to **$M_\gamma\gtrsim355.1$ GeV** and **$2.526$ TeV**, respectively; they also studied SN1987A trapping with proto-neutron-star profiles for photon-induced couplings alone (without a separate symmetron matter coupling $\beta_m$).

3. **[Gan et al., JHEP 02 (2026) 043, arXiv:2504.11522](https://arxiv.org/pdf/2504.11522)** (Eq. (3) and Appendix F, Eq. (F4), numbered Eq. (197) in the arXiv HTML version) used the quadratic operator $+\phi^2 F^2/(8\Lambda_\gamma^2)$, giving $M_\gamma=\sqrt{2}\,\Lambda_\gamma$ (matching $C$ in magnitude). Following Raffelt and Cox et al., their massless Maxwell–Boltzmann one-zone cooling limits are $\Lambda_\gamma\gtrsim1.8$ TeV (SN1987A), $250$ GeV (HB), and $80$ GeV (red giants, RG, at $\rho=10^6\ {\rm g\,cm^{-3}}$, $T=8.6$ keV, $\epsilon_{\max}=10\ {\rm erg\,g^{-1}\,s^{-1}}$), which convert in our convention to **$M_\gamma\gtrsim2.55$ TeV** ($2546$ GeV), **$354$ GeV** ($353.6$ GeV), and **$113$ GeV** ($113.1$ GeV), respectively. In particular, their RG upper edge ($113$ GeV) is stronger than our solar pair upper edge ($30.92$ GeV).

Compare the massless emissivity coefficients before including plasma effects.

<!-- coefficient-table -->
| Massless gas | $A_C$ | $A_\gamma$ |
|---|---:|---:|
| OP Eq. (3.10) | $\pi\zeta(3)/63=0.0599424$ | 0.239770 |
| This integral, Maxwell–Boltzmann | $3/(2\pi^5)=0.00490165$ | 0.0196066 |
| This integral, Bose–Einstein | $3\zeta(4)\zeta(5)/(2\pi^5)=0.00550107$ | 0.0220043 |
<!-- /coefficient-table -->

**We use the last row for a massless thermal photon gas.** It counts independent momenta, the relative flux, and the initial and final identical pairs. The ratio of the OP coefficient to ours is $10.8965$. This comparison uses zero plasma mass throughout.

### 5.2 Normalization by two methods

Write $s$ for positive center-of-mass energy squared. Up to an overall phase, the vertex is
$$
\frac{2}{M_\gamma^2}\big[(k_1\cdot k_2)g^{\mu\nu}-k_2^\mu k_1^\nu\big].
$$
For massless photons, only the two parallel linear polarization combinations in the center-of-mass frame contribute. Each has squared amplitude $s^2/M_\gamma^4$. Thus the polarization **sum** is $2s^2/M_\gamma^4$ and the initial-state **average** is $s^2/(2M_\gamma^4)$. With a $1/2!$ for the real scalar pair the massless cross section is
$$
\sigma=\frac{\overline{|\mathcal M|^2}}{32\pi s}
=\frac{s}{64\pi M_\gamma^4}=\frac{s}{256\pi C^4}.
$$
The test in `verify.py` contracts two field strengths with explicit transverse four-vectors and checks both this cross section and the crossed one in §6.1. For $\omega=\sqrt{s}/2$ per incoming photon this is $\omega^2/(64\pi C^4)$, half the expression in OP (3.9) under this reading of $\omega$.

**Kinetic average.** Let $n_\gamma=2\zeta(3)T^3/\pi^2$ include both polarizations. Draw photon energies independently with density proportional to $E^2 f(E)$, and $z=\cos\theta$ uniformly on $[-1,1]$. Here $s=2E_1E_2(1-z)$ and the Møller flux velocity is $1-z$. Counting unordered incident pairs gives
$$
Q=\frac{n_\gamma^2}{2}\left\langle
(E_1+E_2)(1-z)\,\sigma(s)\right\rangle
=\frac{n_\gamma^2}{96\pi C^4}\langle E\rangle\langle E^2\rangle,
$$
since $\langle(1-z)^2\rangle=4/3$. Inserting
$\langle E^j\rangle=(j+2)!\zeta(j+3)T^j/[2\zeta(3)]$
gives $A_C=0.00550107$. Evaluating $n_\gamma^2\langle2E\,E^2/(32\pi C^4)\rangle$ with a **single** photon energy gives $n_\gamma^2\langle E^3\rangle/(16\pi C^4)$, exactly OP (3.10). This algebra accounts for the discrepancy without assuming details of their calculation. A collision in the thermal frame generally has unequal energies and a nonzero center-of-mass velocity.

**Invariant phase space.** For $d\Pi_i=d^3k_i/[(2\pi)^3\,2E_i]$, the independently implemented integral is
$$
Q=\frac{1}{2!2!}\int d\Pi_1d\Pi_2\, f_1 f_2(E_1+E_2)
\frac{\sqrt{1-4m_s^2/s}}{8\pi}
\Theta(s-4m_s^2)\sum_{\rm pol}|\mathcal M|^2 .
$$
The square root over $8\pi$ is the integrated two-body phase space before the final symmetry factor. Integrating out the overall direction and azimuth gives $d\Pi_1d\Pi_2=k_1 k_2\,dE_1dE_2dz/(32\pi^4)$, with $k_i$ now momentum magnitudes. With $M_\gamma^4$ factored out the massless integral becomes
$$
Q M_\gamma^4=\frac{8}{1024\pi^5}\frac83\,
2\left(\int_0^\infty E^3 f\,dE\right)
\left(\int_0^\infty E^4 f\,dE\right).
$$
For Boltzmann weights the moments are $3!T^4$ and $4!T^5$, giving $6T^9/\pi^5$. For Bose weights the extra factors are $\zeta(4)$ and $\zeta(5)$. [Gan et al., Eq. (3) and Appendix F, Eqs. (F1)–(F4) / HTML Eq. (197)](https://arxiv.org/pdf/2504.11522) also obtain the Boltzmann value $3/(2\pi^5)$ in Eq. (F3), derive the SN1987A, HB and RG bounds in Eq. (F4)/(197), and discuss the discrepancy with OP. Their $\Lambda_\gamma$ is $C$ in magnitude. Our comparison in the coefficient table is to their integrated emissivity (F3). The cross section here already includes the identical-final-state factor, so one must use the same counting when comparing with an integral such as (F1) where both factors are explicit. See also [Cox, Dolan and Hiskens, Appendix A and §IV](https://arxiv.org/pdf/2412.17308) for pair cooling and the separate problem of transport.

### 5.3 Plasma treatment and numerical comparison

We retain the original approximate transverse prescription, $E_i^2=k_i^2+\omega_p^2$, unit pole residues and $s=2(\omega_p^2+E_1E_2-k_1k_2z)$. Writing $a=E_1E_2$ and $b=k_1k_2$, the CM transverse polarization sum times $M_\gamma^4$ is $8(a-bz)^2$. As a sensitivity test, transverse basis vectors perpendicular and parallel to the collision plane **in the fluid frame** give $4[(a-bz)^2+(az-b)^2]$. They coincide for $\omega_p=0$. Both omit longitudinal modes, widths and detailed plasma dispersion.

At $T=30$ MeV, $\rho=3\times10^{14}\ {\rm g\,cm^{-3}}$ and $\epsilon_{\max}=10^{19}\ {\rm erg\,g^{-1}\,s^{-1}}$, $Q_{\max}=\rho_{\rm natural}\epsilon_{\max}\hbar/c^2=9.46970\times10^{-15}\ {\rm MeV}^5$. The *production* edge $M_{\rm hi}=(Q M_\gamma^4/Q_{\max})^{1/4}$ for light scalars is

<!-- sn-levels -->
| Inputs held at the same specific loss cut | $M_{\rm hi}$ (TeV) |
|---|---:|
| OP (3.10) coefficient inserted into our unit conversion | 4.725 |
| Two independent, massless Boltzmann photons | 2.527 |
| Massless Bose photons | 2.601 |
| Bose photons, $\omega_p=9$ MeV, CM transverse, $A_\gamma=0.0215227$ | 2.586 |
| Same mass, fluid-frame transverse, $A_\gamma=0.0213830$ | 2.582 |
<!-- /sn-levels -->

The first row recomputes the earlier coefficient with identical units and cuts. OP's **rounded published figure** converts to 4.24 TeV, as distinct from this recomputation. The plasma shift in our reference prescription is $-0.55\%$ in $M_{\rm hi}$. At fixed $\omega_p/T$ and negligible scalar mass the edge scales as $T^{9/4}\rho^{-1/4}\epsilon_{\max}^{-1/4}$. Core modeling therefore matters much more than numerical integration error.

The table below compares all prior $\gamma\gamma\to\phi\phi$ cooling bounds in our $M_\gamma$ convention against the step-by-step light-scalar production edges obtained here (all numbers in GeV, generated from `results/symmetron_results.json`):

<!-- prior-pair-table -->
| Source | Prior bound ($M_\gamma$, GeV) | MB, $\omega_p=0$ | BE, $\omega_p=0$ | BE + $\omega_p$ (CM) | Fluid test |
|---|---:|---:|---:|---:|---:|
| SN1987A | OP 4243 (4725); Cox 2526; Gan 2546 | 2527 | 2601 | 2586 | 2582 |
| HB | Cox 355.1; Gan 353.6 | 355.56 | 365.97 | 364.69 | 364.30 |
| RG (diag.) | Gan 113.1 | 112.44 | 115.73 | 94.36 | 91.24 |
| Sun (AGSS09) | — | 30.12 | 31.01 | 30.92 | 30.90 |
<!-- /prior-pair-table -->

Our massless Maxwell–Boltzmann column agrees with Cox et al. and with Gan et al. Eq. (F4)/(197) up to their two-digit rounding ($1.787\to1.8$ TeV, $251.4\to250$ GeV, $79.5\to80$ GeV). Replacing Maxwell–Boltzmann with Bose–Einstein statistics raises every production edge by $[\zeta(4)\zeta(5)]^{1/4}=1.0293$ ($+2.93\%$). Including the transverse plasma mass then shifts $M_{\rm hi}$ by $-0.55\%$ (SN1987A), $-0.35\%$ (HB), and $-0.27\%$ (Sun), with CM versus fluid-frame differences at most $0.17\%$. For the RG diagnostic row ($\rho=10^6\ {\rm g\,cm^{-3}}$, $T=8.6$ keV), relativistic pure-He degeneracy gives $p_F=409$ keV, $E_F=655$ keV, and $\omega_p=\sqrt{4\pi\alpha n_e/E_F}=18.00\ {\rm keV}\simeq2.09\,T$; this lowers the transverse-only estimate by $-18.5\%$ to $94.36$ GeV (CM) or $91.24$ GeV (fluid), still roughly three times stronger than our solar upper edge ($30.92$ GeV). Indicative opacity checks for two self-consistent $0.45\,M_\odot$ He core profiles with central density $\rho_c=10^6\ {\rm g\,cm^{-3}}$—a uniform sphere ($R=5.98\times10^8$ cm) and an $n=3/2$ Lane–Emden degenerate polytrope ($R=1.09\times10^9$ cm)—give radial column $(5.0\text{–}6.0)\times10^{14}\ {\rm g\,cm^{-2}}$, $\beta_N^{\rm RG}\simeq(6.0\text{–}6.6)\times10^{31}$, and a characteristic photon-trapping scale $G_{\rm RG}\simeq0.076\text{–}0.088$ GeV; at $\omega_p/T=2.09$, the reduction in transverse photon density ($n_\gamma(\omega_p)/n_\gamma(0)=0.414$) is nearly compensated by the rise in mean photon energy ($\langle E_\gamma\rangle_{\omega_p}=4.14\,T$ versus $2.70\,T$), shifting $G_{\rm RG}$ by $<1\%$ (factor $0.9935$). Because $\omega_p\gtrsim2T$ makes longitudinal plasmons and degenerate plasma dispersion order-unity important in RG cores, we omit RG from our transverse-only exclusion windows.

**What this calculation adds to Gan et al. Eq. (F4)/(197), Cox et al. and OP:** (i) Bose–Einstein statistics and finite photon plasma mass $\omega_p$ with a transverse-projector sensitivity check; (ii) the symmetron's density-dependent effective mass $m_s(\rho)$ and light-scalar reporting cut across broken and symmetric phases; (iii) a full AGSS09 radial solar integration with local $\omega_p(r)$ and $m_s(\rho(r))$ rather than a one-zone estimate; (iv) explicit two-channel photon-plus-nucleon escape boundaries $\tau_N(\beta_m)+\tau_\gamma(M_\gamma)<1$ (§6) that convert one-sided bounds into finite open windows and show where nucleon opacity closes SN1987A, HB and the Sun; and (v) a direct comparison with the broken-phase linear symmetron channels in the same parameter space (§6.4).

## 6. Escape and revised pair windows

### 6.1 Which part of a cooling curve is used?

The bare $\phi^2 F^2$ vertex contains neither $\beta_m$ nor $\lambda$. The **cooling test** depends on the medium and the other interactions. The local mass in §2 changes phase space. In addition the matter term includes
$$
-\frac{\beta_m m_N}{2M_{\rm Pl}^2}s_\phi^2\bar N N .
$$
For a slowly recoiling target the two identical scalar legs cancel the $1/2$ and $\bar u u\simeq2m_N$. The angle-independent amplitude has magnitude $2\beta_m m_N^2/M_{\rm Pl}^2$, giving
$$
\sigma_N\simeq\frac{\beta_m^2m_N^2}{4\pi M_{\rm Pl}^4},\qquad
\tau_N=\int\frac{\rho}{m_N}\sigma_N\,dr
=\frac{\beta_m^2m_N}{4\pi M_{\rm Pl}^4}\int\rho\,dr
\equiv \left(\frac{\beta_m}{\beta_N}\right)^2.
$$
We use $m_N=0.938272$ GeV and count free nucleons incoherently. Equivalently multiply the column in $\rm g\,cm^{-2}$ divided by $m_N$ in grams by the cross section in $\rm cm^2$. The radial solar column uses all 1968 AGSS09 nodes, extending the innermost value to zero radius. The HB and SN columns are uniform $\rho R$. We apply this central-column veto also to the single-scalar core estimates and to the solar flux underlying CAST. Suppressing an estimate by this veto leaves emission from shorter paths or thin shells unresolved.

For $\phi\gamma\to\phi\gamma$, crossing the same photon vertex and averaging the one incoming photon gives $\overline{|\mathcal M|^2}=t^2/M_\gamma^4$ in the massless limit. Integrating $dt/(16\pi s^2)$ over $-s<t<0$ gives $\sigma_{\phi\gamma}=s/(48\pi M_\gamma^4)$. Keep the characteristic-energy estimate $s_{\rm typ}=2(2.7T_c)(2.7T(r))$ and $n_\gamma=2\zeta(3)T^3/\pi^2$. Thus
$$
\tau_\gamma=(G/M_\gamma)^4,\qquad
G^4=\int n_\gamma\,s_{\rm typ}\,dr/(48\pi).
$$
This scattering prescription uses light targets and representative energies even when the emission integral includes a plasma mass. It is a transport estimate of lower accuracy than the production quadrature.

<!-- column-table -->
| Source | Core $T$ | Core $\rho$ ($\rm g\,cm^{-3}$) | Path | Column ($\rm g\,cm^{-2}$) | $\beta_N$ | $G$ (GeV) |
|---|---:|---:|---|---:|---:|---:|
| Sun | 1.335 keV | 150.5 | center to $0.985 R_\odot$ | $1.5004\times10^{12}$ | $1.1990\times10^{33}$ | 0.01426 |
| HB | 8.6 keV | $10^{4}$ | $3\times10^{9}$ cm | $3\times10^{13}$ | $2.6814\times10^{32}$ | 0.11392 |
| SN1987A | 30 MeV | $3\times10^{14}$ | 10 km | $3\times10^{20}$ | $8.4792\times10^{28}$ | 412.68 |
<!-- /column-table -->

The solar upper edge follows from $\int 4\pi r^2 Q(r)\,dr=0.03L_\odot$. The one-zone HB cut is $10\ {\rm erg\,g^{-1}\,s^{-1}}$ at $\omega_p=2.04$ keV. The SN cut is given in §5.3. We use the following open interval **only if** $\tau_N<1$ and the lower endpoint is smaller than the upper one.
$$
\boxed{\quad G(1-\tau_N)^{-1/4}<M_\gamma<M_{\rm hi}\quad}
\qquad\Longleftrightarrow\qquad
\tau_N+\tau_\gamma<1\quad\text{and excess energy loss.}
$$
In the light limit the SN interval closes at $\beta_m=\beta_N\sqrt{1-(G/M_{\rm hi})^4}\simeq8.4764\times10^{28}$, slightly before $\tau_N=1$. No exclusion is assigned below the escape edge or for an empty interval. We restrict the relativistic estimates to $\max(m_s(\rho_c),\sqrt2\mu)\le0.01\,T_c$. This cut defines the reporting range. Local phase space in the emission integral uses $m_s(\rho)$ throughout.

### 6.2 Per-benchmark correction

All $\tau$ columns below are **nucleon depths** at the unrounded $\beta_m$. The three choices at each mass set $\rho_*$ to $10^4\rho_{\odot,c}$, $0.1\rho_{\odot,c}$ and $1.5\rho_t$, respectively. A check mark means the two-opacity test gives the open interval stated below the table. A dash means **no free-streaming exclusion**.

<!-- escape-table -->
| $\mu$ | $\beta_m$ | $\tau_N^\odot$ | $\tau_N^{\rm HB}$ | $\tau_N^{\rm SN}$ | Sun | HB | SN interval (GeV) |
|---|---:|---:|---:|---:|:---:|:---:|---:|
| 0.1 meV | $9.143\times10^{21}$ | $5.82\times10^{-23}$ | $1.16\times10^{-21}$ | $1.16\times10^{-14}$ | ✓ | ✓ | (412.7, 2586) |
| 0.1 meV | $9.143\times10^{26}$ | $5.82\times10^{-13}$ | $1.16\times10^{-11}$ | $1.16\times10^{-4}$ | ✓ | ✓ | (412.7, 2586) |
| 0.1 meV | $4.611\times10^{28}$ | $1.48\times10^{-9}$ | $2.96\times10^{-8}$ | 0.2958 | ✓ | ✓ | (450.5, 2586) |
| 1 meV | $9.143\times10^{23}$ | $5.82\times10^{-19}$ | $1.16\times10^{-17}$ | $1.16\times10^{-10}$ | ✓ | ✓ | (412.7, 2586) |
| 1 meV | $9.143\times10^{28}$ | $5.82\times10^{-9}$ | $1.16\times10^{-7}$ | 1.163 | ✓ | ✓ | — |
| 1 meV | $4.611\times10^{30}$ | $1.48\times10^{-5}$ | $2.96\times10^{-4}$ | $2.96\times10^{3}$ | ✓ | ✓ | — |
| 1 eV | $9.143\times10^{29}$ | $5.82\times10^{-7}$ | $1.16\times10^{-5}$ | 116.3 | ✓ | ✓ | — |
| 1 eV | $9.143\times10^{34}$ | $5.82\times10^{3}$ | $1.16\times10^{5}$ | $1.16\times10^{12}$ | — | — | — |
| 1 eV | $4.611\times10^{36}$ | $1.48\times10^{7}$ | $2.96\times10^{8}$ | $2.96\times10^{15}$ | — | — | — |
| 1 keV | $9.143\times10^{35}$ | $5.82\times10^{5}$ | $1.16\times10^{7}$ | $1.16\times10^{14}$ | — | — | — |
| 1 keV | $9.143\times10^{40}$ | $5.82\times10^{15}$ | $1.16\times10^{17}$ | $1.16\times10^{24}$ | — | — | — |
| 1 keV | $4.611\times10^{42}$ | $1.48\times10^{19}$ | $2.96\times10^{20}$ | $2.96\times10^{27}$ | — | — | — |
| 1 MeV | $9.143\times10^{41}$ | $5.82\times10^{17}$ | $1.16\times10^{19}$ | $1.16\times10^{26}$ | — | — | — |
| 1 MeV | $9.143\times10^{46}$ | $5.82\times10^{27}$ | $1.16\times10^{29}$ | $1.16\times10^{36}$ | — | — | — |
| 1 MeV | $4.611\times10^{48}$ | $1.48\times10^{31}$ | $2.96\times10^{32}$ | $2.96\times10^{39}$ | — | — | — |
| 1 GeV | $9.143\times10^{47}$ | $5.82\times10^{29}$ | $1.16\times10^{31}$ | $1.16\times10^{38}$ | — | — | — |
| 1 GeV | $9.143\times10^{52}$ | $5.82\times10^{39}$ | $1.16\times10^{41}$ | $1.16\times10^{48}$ | — | — | — |
| 1 GeV | $4.611\times10^{54}$ | $1.48\times10^{43}$ | $2.96\times10^{44}$ | $2.96\times10^{51}$ | — | — | — |
<!-- /escape-table -->

In the checked rows the solar window is $(0.0143,30.92)$ GeV and the HB window is $(0.114,364.69)$ GeV at displayed precision. Relative to the earlier one-sided massless-Boltzmann bounds of [Gan et al., Appendix F, Eq. (F4) / HTML Eq. (197)](https://arxiv.org/pdf/2504.11522) ($M_\gamma\gtrsim2.55$ TeV for SN1987A, $354$ GeV for HB, and $113$ GeV for RG), [Cox et al.](https://arxiv.org/pdf/2412.17308) ($2.53$ TeV SN1987A, $355$ GeV HB) and [Olive and Pospelov](https://arxiv.org/pdf/0709.3825#page=10) (SN1987A), these windows add Bose statistics, finite $\omega_p$, local symmetron mass checks, radial AGSS09 solar integration, and explicit $\tau_N(\beta_m)+\tau_\gamma(M_\gamma)<1$ escape boundaries. Although Gan et al.'s RG upper edge ($113$ GeV) exceeds the solar upper edge ($30.92$ GeV), the solar window extends below HB's photon-trapping edge ($0.0143<M_\gamma\le0.114$ GeV, and below the indicative $0.45\,M_\odot$ RG photon-trapping scale of $0.076\text{–}0.088$ GeV in §5.3) and remains transparent across $2.68\times10^{32}\le\beta_m<1.20\times10^{33}$ (for light scalars, $\mu\lesssim9$ eV) where SN1987A, HB, and denser RG cores ($\beta_N^{\rm RG}\simeq(6.0\text{–}6.6)\times10^{31}$) are nucleon-opaque ($\tau_N\ge1$). We withdraw the earlier SN intervals at $4.611\times10^{30}$ (1 meV), $9.143\times10^{29}$ and $4.611\times10^{36}$ (1 eV), and $9.143\times10^{35}$ (1 keV). The [symmetron scan](figures/symmetron_bounds_vs_betam.png) and `results/symmetron_results.json` use the same rule. Every record contains `pair_prod` with `sun`, `hb` and `sn` entries. Each has `tau_N`, a mass check, `status` and `window_GeV`. A null interval carries no cooling claim.

### 6.3 Limits of the escape test

These are **conditional, single-channel windows**. The light contact production calculation applies with a negligible scalar bath and negligible exchange diagrams. In the broken phase a cubic scalar interaction can also enter through the linear photon vertex. Its tree-level correction to the contact amplitude scales as $m_s^2/s$ far above threshold. Electron interactions are taken weak enough not to affect propagation. Additional inverse conversions, decays, scalar self-interactions, changes in the background and matter-induced production are outside this two-opacity model. For example, nucleon-bremsstrahlung pair emission ($NN\to NN\phi\phi$) estimated in [Olive and Pospelov, Eqs. (3.13)–(3.15)](https://arxiv.org/pdf/0709.3825#page=10) at $M_{\rm Pl}/\sqrt{\beta_m}\sim 15$ TeV ($\beta_m\sim 3\times 10^{28}$, up to soft-emission cancellations) is negligible at our §6.4 worked slice ($M_{\rm Pl}/\sqrt{\beta_m}=2.55\times 10^3$ TeV) but illustrates why the largest transparent SN $\beta_m$ rows require treating the photon channel in isolation. The estimates require those effects to be negligible for the interpretation given. In particular, a value of $\lambda$ appearing in a conversion of $D$ does not guarantee a dilute gas.

Two scale checks show why a sharp trapping boundary is only indicative.

* For a massless thermal gas, $\langle E_\gamma\rangle=3\zeta(4)T/\zeta(3)$ and the pair-produced mean scalar energy is $4\zeta(5)T/\zeta(4)$ from the collision-weighted energy distribution. Including $\langle(1-z)^2\rangle=4/3$ in $\langle\sigma v\rangle$ and using these means increases the photon opacity by a factor $1.893$ relative to the characteristic-energy estimate. For the one-zone SN this moves $G$ from $413$ to $484$ GeV. We retain the original reference convention to isolate the nucleon correction.
* In a fully coherent nucleus of mass $A m_N$ the same Born approximation scales $\sigma$ by $A^2$ and divides the target density by $A$. In a pure helium gas this would quadruple $\tau_N$, halving the HB $\beta_N$. It does not change any HB decision in the table. Nuclear correlations, degeneracy, recoil and the actual distribution of path lengths can modify these estimates. At extremely large $\beta_m$ the point-particle approximation can itself break down. Large extrapolated depths flag discarded benchmarks, without a quantitative transport prediction there. By contrast, at the transparency ceilings $\beta_N$ of §6.1, the effective matter scale $M_{\rm Pl}/\sqrt{\beta_N}$ equals $70.3$ GeV (Sun), $148.7$ GeV (HB) and $8.36$ TeV (SN1987A), remaining well above $m_N$ and $T_c$, with Born nucleon-scattering amplitudes $2\beta_N m_N^2/M_{\rm Pl}^2\le3.6\times10^{-4}$ and $T_c/G<10^{-4}$ across all reported pair windows.

Scattering through order-one depth does not in general imply thermalization. We leave diffusion, a possible scalar photosphere, and multizone SN evolution open.

### 6.4 Explicit portions of the exclusion regions

To exhibit where the photon tests can be applied together, take $M_e$ large enough to neglect disformal interactions in the stars and overburden. The following lower ends of the **tested ranges** are chosen to check the transparent approximation. They have no statistical meaning. Within each range, a linear test disfavors scales **below** its own edge. The SN entry is a separate open interval.

<!-- worked-table -->
| Parameters | Tested $M_\gamma$ (GeV) | Sun edge (GeV) | HB edge (GeV) | SN pair (GeV) |
|---|---:|---:|---:|---:|
| $n=4,\ \Lambda=2.4$ meV, $\beta_m=100$ | $\ge10^9$ | $2.425\times10^{9}$ | $1.515\times10^{10}$ | — |
| $\mu=1$ meV, $\beta_m=9.143\times10^{23}$, $\lambda=10^{-16}$ | $\ge100$ | 696 | 1738 | $(413,2586)$ |
<!-- /worked-table -->

For example, in the symmetron row the SN test stops at its scattering edge, while the solar and HB tests still operate around $400$ GeV. Here the SN pair window $(413,2586)$ GeV refines the earlier one-sided bounds of Olive and Pospelov, Cox et al. and Gan et al. Eq. (F4)/(197) by combining the Bose + $\omega_p$ upper edge with the explicit $\tau_N+\tau_\gamma<1$ escape boundary and placing it alongside the broken-phase linear Sun ($696$ GeV) and HB ($1738$ GeV) tests in the same fixed-$\lambda$ slice. The luminosity-matched CAST proxy in that row would be $175$ GeV. It is omitted from the exclusions. The inferred regions have no disformal detection factor and do not supply an electron coupling measurement. In particular, do not extend this fixed-$\lambda$ example down to the low solar and HB endpoints of §6.2. The inverse Primakoff depth for a fixed symmetron background rises as $M_\gamma^{-4}$. The extra opacity assumed negligible for the contact windows must be checked for any such extension.

The following checks use the lower end of each range, where optical depths are largest. The reverse Primakoff depth is proportional to $g^2$ in the light limit. For the symmetron an envelope is obtained with $g\le 2\mu/(\sqrt\lambda M_\gamma^2)$. With the same paths and energies as in §4.2 the solar and HB depths are $3.68\times10^{-13}$ and $1.83\times10^{-11}$ for the chameleon, and at most $1.47\times10^{-10}$ and $7.32\times10^{-9}$ for the symmetron in this estimate. The maxima on the 120 sampled CAST energies through the Sun are $1.69\times10^{-12}$ and $6.78\times10^{-10}$. The symmetron's additional photon plus nucleon depths in the Sun and HB are below $2\times10^{-12}$.

On the solar profile, taking the maximum quadrupolar angular amplitude $1.5 B(r)$, the chameleon source ratio $\beta_\gamma B^2/(2\beta_m\rho)$ is at most $0.0372$ and the symmetron magnetic mass correction relative to $|\mu^2-\beta_m\rho/M_{\rm Pl}^2|$ is at most $2.20\times10^{-5}$ for the default field. The magnetic source in the dilute CAST bore can dominate the gas term. Replacing $\rho$ by $\rho+\beta_\gamma B^2/(2\beta_m)$ in the chameleon bore mass at $9$ T gives a maximum phase $m_{\rm bore}^2L/(4\omega)=2.32\times10^{-5}$ in this example, so coherence is maintained. The fractional symmetron mass-squared correction there is $3.09\times10^{-10}$.

For this symmetron $\phi_0/M_\gamma\le10^{-6}$, and $\rho_*=1.505\times10^6\ {\rm g\,cm^{-3}}$ restores the symmetry in the SN core. As a scale check on the choice of $\lambda$, a fictitious thermal massless scalar bath gives a very small quartic collision count there. With $\sigma_{ss}=36\lambda^2/(32\pi s)$, $E=2.7T$ and no final Bose enhancement, $R\int d^3p\,f(p)\sigma_{ss}(1-z)/(2\pi)^3=9\lambda^2\zeta(2)T^2 R/(32\pi^3 E)=8.4\times10^{-17}$. Self-collisions would not themselves measure energy transfer to the star. These checks are recorded by `benchmark_checks.py` in `results/transparent_benchmarks.json`.

## 7. Numerical checks and limitations

### 7.1 Linear calculations

The table compares the chameleon $n=2,\ \Lambda=2.4$ meV, $\beta_m=100$ with the symmetron $\mu=1$ meV at $\beta_m=10^{15}$ and at the fixed $4.6114\times10^{30}$ point near the tachocline transition. $N_z$ is the Gauss–Legendre angular order. The first four rows interpolate AGSS09 onto logarithmic radii. The other rows use the supplied radii. All luminosity energy grids in this table start at 10 eV.

<!-- linear-convergence -->
| $N_r$ | $N_\omega$ | $N_z$ | $\omega_{\max}$ (keV) | $M_\gamma^\odot/(10^9\,{\rm GeV})$ | $\log_{10}D$ | Near transition $\log_{10}D$ |
|---:|---:|---:|---:|---:|---:|---:|
| 100 | 150 | 64 | 30 | 2.426607 | 39.388127 | 41.620518 |
| 200 | 200 | 64 | 30 | 2.425134 | 39.388391 | 41.624740 |
| 400 | 300 | 64 | 30 | 2.425160 | 39.388386 | 41.628096 |
| 800 | 500 | 64 | 30 | 2.424893 | 39.388434 | 41.627665 |
| 1968 | 800 | 64 | 30 | 2.424880 | 39.388436 | 41.627845 |
| 1968 | 800 | 128 | 30 | 2.424877 | 39.388437 | 41.627845 |
| 1968 | 800 | 128 | 50 | 2.424880 | 39.388436 | 41.627844 |
<!-- /linear-convergence -->

Changing the default $(400,300,64,30)$ row to the last moves the solar chameleon scale by $0.012\%$ and the full-Sun symmetron levels by about $0.00005$ and $0.00025$ dex. This test concerns the indicated benchmarks. The 100-point grid misses most of the narrow magnetic component near the tachocline. The $L_P/L_B$ ratio there changes from 1124 on the 400-point grid to 1119 on the raw grid. No such precision is assumed on resonances. In the weak-screening comparison to the $n=2$ benchmark, the 1 meV symmetron has a flux-weighted bore coherence factor $0.9999586$. Including the fourth root of this factor in the CAST comparison gives agreement in the effective linear couplings to better than $10^{-7}$ relative.

In the separate CAST energy integral, changing from 400 radii and 120 equally spaced energies to the 1968 original radii and 960 energies shifts the $n=2$ proxy from $1.53110$ to $1.52988$ in units of $10^8$ GeV. The symmetron $\log_{10}D$ changes from $40.58813$ to $40.58847$ for the reference case and from $41.52392$ to $41.52391$ near the transition. Each reference shell is normalized over 10 eV to 30 keV using 300 logarithmically spaced energies. We use the default mesh for comparison with the original submission. The shell plasma parameters are taken from the grid point nearest $0.70R_\odot$. This mesh comparison does not test the assumed reference spectrum or detector response.

For $n=2$ switching from zero magnetic field to the default to the high field $(3000,50,4)$ T changes $M_\gamma^\odot$ from $2.418$ to $2.425$ to $2.443$ in units of $10^9$ GeV. For a fixed spectrum the edge scales as $L_{\max}^{-1/2}$. A massless transverse Primakoff check at $g=10^{-10}\ {\rm GeV}^{-1}$ gives $L/L_\odot=1.7543\times10^{-3}$ and $\Phi=3.578\times10^{11}\ {\rm cm^{-2}s^{-1}}$ at 1 AU. Using half the prefactor and $\kappa^2=8\pi\alpha\,\mathtt{nbar}/T$ instead reduces this luminosity by a factor of 3.3345. The bundled $\kappa$ agrees with $\sqrt{4\pi\alpha\,\mathtt{nbar}/T}$ within $0.014\%$. These are source normalization checks only.

### 7.2 Pair calculation

In `pair_production.py` the two independent photon momenta $p_i/T$ are integrated using $N_p$ Gauss–Legendre nodes each. The angular variable is mapped to the allowed range, with a quadratic change of variable at the upper endpoint to smooth the final-state threshold. The massless errors below are relative to the analytic coefficients in §5. The last two columns include the plasma mass with negligible scalar mass.

<!-- pair-convergence -->
| $N_p$ | $N_z$ | $p_{\max}/T$ | MB error | Bose error | $A_\gamma$ at $\omega_p/T=0.3$ | $M_{\rm hi}^{\rm SN}$ (GeV) |
|---:|---:|---:|---:|---:|---:|---:|
| 32 | 8 | 40 | $<10^{-11}$ | $<10^{-11}$ | 0.0215226507 | 2586.203844 |
| 64 | 12 | 50 | $<10^{-11}$ | $<10^{-11}$ | 0.0215226974 | 2586.205247 |
| 96 | 20 | 60 | $<10^{-11}$ | $<10^{-11}$ | 0.0215226975 | 2586.205250 |
| 128 | 24 | 70 | $<10^{-11}$ | $<10^{-11}$ | 0.0215226975 | 2586.205250 |
<!-- /pair-convergence -->

For the Sun and HB the following direct calculations at $\mu=1$ meV and $\beta_m=10^{15}$ keep $p_{\max}/T=50$. The solar integral initially uses uniformly spaced radii, then all 1968 supplied radii plus the center. HB has no radial grid.

<!-- radial-table -->
| $N_r$ | $N_p$ | $N_z$ | Direct Sun (GeV) | HB (GeV) |
|---:|---:|---:|---:|---:|
| 41 | 64 | 12 | 30.914712 | 364.689148 |
| 81 | 64 | 12 | 30.916102 | 364.689148 |
| 161 | 64 | 12 | 30.918181 | 364.689148 |
| 321 | 64 | 12 | 30.918294 | 364.689148 |
| 641 | 64 | 12 | 30.920535 | 364.689148 |
| 1969 | 64 | 12 | 30.920876 | 364.689148 |
| 161 | 96 | 20 | 30.918181 | 364.689147 |
<!-- /radial-table -->

To avoid repeating the massless calculation on every shell for every parameter, the scan uses
$$
L_4(m)\simeq L_{4,\rm raw}(0)+[L_{4,161}(m)-L_{4,161}(0)],\qquad L_4=L\,M_\gamma^4.
$$
The direct all-shell results with finite mass at both the reference point and the $1$ eV, $\beta_m=9.143\times10^{29}$ point are checked by `verify.py`. This refinement replaces the original sparse solar estimate of $31.0$ GeV. The current value is $30.92$ GeV at the precision quoted for the windows.

An independent calculation in `verify.py` uses the analytically integrated angle for $m_s=0$, giving $16(a^2+b^2/3)$ in the CM prescription or $32(a^2+b^2)/3$ in the fluid prescription. The remaining moments factorize. It uses adaptive integration in the one-zone models and a Simpson integral on the raw Sun, with a separate conversion to cgs. The respective solar edges are $30.92088$ GeV (main) and $30.92075$ GeV (independent). For nonzero $m_s>0$ in the massless-photon Maxwell–Boltzmann limit, `verify.py` also checks `pair_prod_Q_M4` against the exact one-dimensional modified Bessel $K_2$ integral over $s\ge4m_s^2$ (agreeing to $<10^{-12}$ at $m_s/T=0.01$ and $<5\times10^{-5}$ up to $m_s/T=2$) as well as an unmapped quadrature at simultaneous $(\omega_p/T,m_s/T)=(0.3,0.5)$ ($<2\times10^{-7}$), verifies the 64-point Gauss–Legendre Primakoff integrals in the Sun and HB against the closed-form analytic angular integral $I(u,v)$ ($<5\times10^{-6}$ in solar $M_\gamma$ and $<5\times10^{-5}$ in HB emissivity), and independently recomputes the $30$ T symmetron tachocline shell and full-Sun Primakoff-plus-magnetic levels ($3.704$ and $1.703$ dex gains). The code also checks the kinematic endpoints, nucleon and photon columns, prior-bound conversions and RG diagnostics, empty-window logic, omission of unsupported linear levels and all 11 tabulated cases. The differences between quadratures are distinct from the choices of stellar profiles, transverse modes, magnetic fields and scattering model.

### 7.3 What remains open

This extends the solar-tachocline symmetron calculation and compares specified $n\ne1$ chameleons across stellar and laboratory probes. The [published solar-chameleon XENONnT study](https://arxiv.org/pdf/2511.01655) is a prior combined-coupling benchmark. We do not derive a corrected detection limit. A differential bound-electron calculation, detailed stellar transport, longitudinal modes (including a full degenerate RG pair calculation where $\omega_p\simeq2.1\,T$), a CAST likelihood refit, a nonlinear proton-interior calculation and a global matter-coupling fit remain outside this result.

## 8. Reproduction

From the directory containing this file, use Python 3.10 or later and the packages in `requirements.txt`. The supplied data suffice for an offline run. To regenerate numerical results, verify the saved tables and redraw all four figures, run

```sh
sh reproduce.sh
```

To check the saved results without rerunning the full scans, run `python3 verify.py`. In particular, `results/chameleon_results.json` contains the source, mass, recoil and convergence checks. `results/symmetron_results.json` contains the linear levels, the OP, Cox et al. and Gan et al. comparisons, the two-opacity results and the quadrature tests. `python3 tables.py --write` refreshes the marked Markdown tables after an intentional change to the calculation. The worked examples and CAST mesh tests are in `results/transparent_benchmarks.json`. The input datasets and their provenance are listed in [data/SOURCES.md](data/SOURCES.md). The figures are provided in both PNG and vector PDF.
