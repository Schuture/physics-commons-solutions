# PC-005269 · Chiral high harmonics from crossing beams in an absorbing gas

## 1. Result and scope

**Two incident colours suffice for coherent interference over the emitting layer in the example below.** With 1770 nm and 885 nm beams at 1° half-angle, 60 µm waists, 0.500 bar at 490 K and 0.5% prescribed ionization, the forward 3D calculation in the central H22 angular window gives an enantiomer contrast of **+0.225%** for a 1.2 mm gas slab. The 250 Mb analogue scenario gives a **5.44 µm intensity attenuation length**, hence a **10.88 µm field weighting length**. The estimated chiral mismatch and chiral–achiral slip accumulate only 0.109 and 0.0058 rad in that field length. Moving to a different angle, density or harmonic can change this ordering.

This is a partial result for a prescribed, phase-locked continuous-wave field and a randomly oriented model molecule. I use a nonperturbative two-colour strong-field approximation (SFA) for the local dipole, a carvone-based **dispersion model**, and a **limonene-based absorption scale** with a sensitivity sweep. The contrast is conditional on those choices. For equal-angle plane waves in a normally dispersive gas with nonnegative plasma density and no differential dipole-phase gradients, the two colours cannot exactly match both real source wave vectors to one outgoing mode. A third frequency provides one way to meet that stronger requirement. Even with both mismatches zero, absorption limits the contributing depth.

The open part concerns crossing beams and high orders. [Löhr et al.](https://arxiv.org/abs/2610.05271) treated third-harmonic sensing in free space and a capillary. [Li et al.](https://arxiv.org/abs/2609.12944) treated third-harmonic topological charge in thin powder films. I use Löhr et al. as a dispersion reference and a separate low-order check. [Mayer et al.](https://arxiv.org/pdf/2612.09919) studied high harmonics from focused vector beams using a thin gas jet. Here the two-colour high-order calculation evaluates the microscopic source throughout the crossing-beam volume and propagates it to the exit. The alternative three-colour source in Section 6 is illustrative only.

## 2. Gas density, dispersion and absorption

### 2.1 Vapour constraint

For carvone (CAS 99-49-0), the [NIST Chemistry WebBook, SI Antoine table](https://webbook.nist.gov/cgi/cbook.cgi?ID=C99490&Mask=4&Units=SI) gives, from [Stull (1947)](https://doi.org/10.1021/ie50448a022),

$$
\log_{10}(p_{\rm sat}/{\rm bar})=5.02972-\frac{2348.261}{T/{\rm K}-33.473},
\qquad 330.6\le T/{\rm K}\le500.7 .
$$

The implied saturation temperature at 0.50 bar is 473.99 K. I use the total pre-ionization molecular density $N=10^5 p_{\rm bar}/(k_B T)$, the singly ionized fraction $\eta$, $N_n=(1-\eta)N$ for both emitters and absorbers, and $N_e=\eta N$ for the plasma. The pressure is the carvone partial pressure before ionization. All components of the vapour path are assumed to be at the stated temperature. The check concerns equilibrium saturation only.

| Case | $p$ (bar) | $T$ (K) | $p_{\rm sat}$ (bar) | $N$ (m$^{-3}$) |
|---|---:|---:|---:|---:|
| Main | 0.500 | 490 | 0.7691 | $7.391\times10^{24}$ |
| Dilute | 0.020 | 404 | 0.0492 | $3.586\times10^{23}$ |
| **Old, formal density only** | 0.500 | 404 | 0.0492 | $8.964\times10^{24}$ |

The old point exceeds saturation. Throughout this revision the 0.50 bar operating point uses **490 K** unless explicitly marked formal.

### 2.2 Real part of the wave number

Write $k_0=\omega/c$, $\lambda=1770$ nm, $\omega=2\pi c/\lambda$ and $\omega_p^2=N_e e^2/(\epsilon_0m_e)$. For $j\omega$ I use

$$
k_j=j k_0\left[1+(1-\eta)(n_{j,0}-1)-\frac{\omega_p^2}{2j^2\omega^2}\right].
$$

At the pump wavelengths, $n_{j,0}-1=\chi_j/2$ for the neutral gas at density $N$. I fit $1/\chi$ linearly in inverse wavelength squared to the three reference susceptibilities $(2.92,3.52,4.37)\times10^{-5}$ at $(800,400,800/3)$ nm in [Löhr et al., Table II](https://arxiv.org/pdf/2610.05271). Their 50 mbar, 404 K values set a **density normalization**. The fitted model is

$$
\chi_j=\frac{p_{\rm bar}}{0.050}\frac{404\ {\rm K}}{T}
 \frac{2.85784\times10^{-5}}{1-(159.346\ {\rm nm}/(\lambda/j))^2}.
$$

The fit residuals are $+1.91,-3.50,+1.72$ percent. Both the extension to 1770 nm and temperature scaling at fixed molecular polarizability are assumptions. At high orders the reference **real neutral** index is one, with the plasma term retained. This separates the absorption test from uncertain real dispersion. The two parts of a measured spectrum would be linked by causality. Section 4 shows the sensitivity to a real-index shift.

### 2.3 Cross section and units

H21 and H22 correspond to 14.71 and 15.41 eV. I use the gas-phase **limonene** spectrum of [M. A. Śmiałek et al., *Phys. Chem. Chem. Phys.* 14, 2056–2064 (2012), Fig. 11 and §§3.3, 5.4](https://doi.org/10.1039/C2CP22847E). Limonene ($\mathrm{C}_{10}\mathrm{H}_{16}$) shares the cyclic, unsaturated ten-carbon framework of carvone ($\mathrm{C}_{10}\mathrm{H}_{14}\mathrm O$). The carbonyl and differing electronic structure make the transfer uncertain. At these energies the authors inferred **total photoabsorption** from electron energy loss extrapolated to the optical limit, normalized to photon absorption at 9 eV. The reported electron-impact uncertainty is about 10% for limonene. It does not cover transferring the scale to carvone.

I use two anchors for an approximate cross section. The first row of the [MPI-Mainz tabulation](https://www.uv-vis-spectral-atlas-mainz.org/uvvis_data/cross_sections/Terpenes/Limonene%28C10H16%29_Smialek%282012%29_298K_116-285nm.txt) of the 298 K photon data is 116.0 nm, $1.094888\times10^{-16}$ cm$^2$ (10.6883 eV, 109.4888 Mb). This [spectral atlas](https://doi.org/10.5194/essd-5-365-2013) series stops below the energies of H21 and H22. For the high-energy anchor I use the approximate scale of the broad maximum of the electron-scattering curve in [Fig. 11, p. 2062](https://scispace.com/pdf/limonene-electronic-state-spectroscopy-by-high-resolution-svogjo9h1h.pdf#page=7), about 325 Mb around 17–19 eV. In `absorption.py` the scenario rises linearly from the 116 nm value to 325 Mb at 18 eV and stays at 325 Mb to 19 eV. This gives 228.0 Mb at H21 and 248.7 Mb at H22, rounded to **230 and 250 Mb**. The linear interpolation is my approximation. No pointwise measurement at either harmonic or measured carvone cross section is assumed. The **20 and 100 Mb** cases suggested in review independently test sensitivity to much weaker absorption.

The code uses $1\ {\rm Mb}=10^{-18}\ {\rm cm}^2=10^{-22}\ {\rm m}^2$ and

$$
\mu_q=N_n\sigma_q,\qquad
\ell_{\rm abs}=1/\mu_q\quad\text{(intensity)},\qquad
\ell_F=2/\mu_q\quad\text{(field)} .
$$

For the old density and **all neutral** gas, 20, 100 and 250 Mb give 55.78, 11.16 and 4.46 µm. Conversely, to have $\ell_{\rm abs}=0.353,\ 1,\ 5.27,\ 20$ mm would take $3.16,\ 1.12,\ 0.212,\ 0.0558$ Mb respectively. I withdraw the previous sub-mm to mm absorption estimate. The following H22 comparison includes the 0.5% ionized fraction.

| Case | $\ell_{\rm abs}$ at 20 Mb (µm) | 100 Mb (µm) | 250 Mb (µm) | $\ell_F$ at 250 Mb (µm) |
|---|---:|---:|---:|---:|
| Main | 67.99 | 13.60 | 5.44 | 10.88 |
| Dilute | 1401 | 280.3 | 112.1 | 224.2 |
| Old, formal | 56.06 | 11.21 | 4.48 | 8.97 |

## 3. How the signal propagates

### 3.1 Crossing geometry and detector

The two beams propagate along $(\pm\sin\alpha,0,\cos\alpha)$. Their fundamental polarizations are $(\cos\alpha,0,\mp\sin\alpha)$ and both second harmonics are along $y$. The beams are balanced. The fundamental phases at the common focus are equal and the $2\omega$ phases are $0,\pi$. For equal plane-wave amplitudes at the focus, with $\psi_j=k_jx\sin\alpha$, this gives

$$
\mathbf E_1\propto\cos\alpha\cos\psi_1\,\hat x-i\sin\alpha\sin\psi_1\,\hat z,
\qquad \mathbf E_2\propto i\sin\psi_2\,\hat y .
$$

The pseudoscalar $[\mathbf E_2^*\cdot(\mathbf E_1^*\times\mathbf E_1)](\mathbf E_1\cdot\mathbf E_1)$ is generically nonzero. The prescribed paraxial fields include the local Gaussian envelopes, curvatures and Gouy phases in tilted coordinates $x_\pm=x\cos\alpha\mp z\sin\alpha$, $z_\pm=z\cos\alpha\pm x\sin\alpha$.

The labels $R,S$ mean the model coordinates in Section 7.1 and their inversion, respectively. Swapping those labels reverses the reported contrast. At a common angular sample write $\mathbf E_{R,S}=\mathbf E_a\pm\mathbf E_c$. I report

$$
\Delta I=I_R-I_S=4\,{\rm Re}(\mathbf E_a^\dagger\mathbf E_c),
\qquad C=\frac{2\Delta I}{I_R+I_S}=\frac{\Delta I}{I_a+I_c},
\qquad I_j=\|\mathbf E_j\|^2 .
$$

For an aperture, integrate the intensities and cross term over the same $dk_x\,dk_y$ before taking the ratio. The two-colour detector uses $k_f=k_1\sin\alpha$ and $\lvert k_x-mk_f\rvert<0.8 k_f$, integrating over resolved $k_y$, with $m=0$ for even orders and $m=+1$ for odd orders. I also evaluate the **single outgoing direction** $k_x=(m+0.4)k_f,\ k_y=0$. For the focused H22 case that is 0.3173 mrad in the medium. The exact $k_x=0$ H22 ray is dark by symmetry for these phases. The central window contains the lobes on either side of it. [The symmetry argument](proof.md#3-absorption-bound-and-the-axial-node) also explains why the direction and aperture must be specified.

### 3.2 Absorbing angular spectrum

With time dependence $e^{-iq\omega t}$ the outgoing wave numbers and projector are

$$
\tilde k_q=k_q+i\mu_q/2,\quad
\kappa=\sqrt{\tilde k_q^2-k_x^2-k_y^2},\quad {\rm Im}\,\kappa\ge0,\quad
\Pi=I-\mathbf K\mathbf K^T/\tilde k_q^2,\quad \mathbf K=(k_x,k_y,\kappa).
$$

The positive real branch is used for propagating waves. Write the transverse Fourier transform of the polarization as $P_j(k_x,k_y,z)e^{iK_jz}$ with a real carrier $K_j$. The forward solution at the gas exit $b$, for entrance $b-L$ and no incident harmonic, is

$$
\mathbf E_j(b)=\frac{i(q k_0)^2}{2\epsilon_0\kappa}\Pi\, e^{iK_jb}
\int_0^L P_j(k_x,k_y,b-u)\, e^{-D_j u}\,du,\qquad
 D_j={\rm Im}\,\kappa+i(K_j-{\rm Re}\,\kappa).
$$

For the SFA calculation $K_j=qk_1\cos\alpha$ for both terms, so the envelope still contains the full local two-colour slip. This is a 3D volume integral, including the distance from each source slice to the exit. The solver interpolates the **source** linearly on each axial interval and integrates its product with the complex exponential analytically. It uses only decaying factors and a series near $D_j=0$. The common output carrier phase cancels from the intensities. Interface reflections and further absorbers outside the gas are excluded.

### 3.3 Phase lengths versus attenuation

For a single pair with constant envelopes at a fixed exit and nearly normal output, a term with real mismatch $\Delta_j$ has complex effective length

$$
F_j(L)=\frac{1-e^{-(\mu_q/2+i\Delta_j)L}}{\mu_q/2+i\Delta_j}.
$$

In the transparent limit this is $Le^{-i\Delta_j L/2}\operatorname{sinc}(\Delta_j L/2)$ with $\operatorname{sinc}x=\sin x/x$. Each term has a $\pi$ phase length $L_j=\pi/\lvert\Delta_j\rvert$. The relative source phase length is $L_s=\pi/\lvert\Delta_a-\Delta_c\rvert$. The measured interference includes $F_a^*F_c$, both microscopic phases and any relative exit phase. There need be no zero of $\Delta I$ exactly at $L_s$.

With positive absorption, the matched length is $\ell_F(1-e^{-L/\ell_F})$. Its square reaches 90% of its limiting value at $-\ell_F\log(1-\sqrt{0.9})\simeq5.94\ell_{\rm abs}$. For a long uniform slab the interference **magnitude factor**, relative to both paths perfectly matched with the same loss, is

$$
R_\infty=\frac{1}{\sqrt{1+(\Delta_c\ell_F)^2}\sqrt{1+(\Delta_a\ell_F)^2}} .
$$

This is a product of field magnitudes, independent of the sign of the detected cross term. With varying sources the [integral bound](proof.md#3-absorption-bound-and-the-axial-node) still excludes unlimited quadratic growth. Small slip over the contributing depth is useful only if the individual mismatches also allow buildup and the projected amplitudes overlap.

## 4. Mismatches for the crossing beams

### 4.1 Carrier calculation

For signed phase Fourier indices $n_{j,\pm}$ define $N_j=n_{j,+}+n_{j,-}$, $d_j=n_{j,+}-n_{j,-}$. A channel producing $q\omega$ has $N_1+2N_2=q$, $m=d_1+2d_2\equiv q\bmod 2$. Inversion of the isotropic ensemble makes $N_1+N_2$ odd for the enantiomer-even term $a$ and even for the enantiomer-odd term $c$. Reflection in $y$ selects $y$ polarization for even $q$ and the $xz$ plane for odd $q$. The projection onto the same detection polarization still matters. The signed indices label a strong-field response expanded in optical phases.

Put $\delta=k_2-2k_1$. At equal half-angles the source carrier has
$$
 K_x=(m k_1+d_2\delta)\sin\alpha,\qquad K_z=(q k_1+N_2\delta)\cos\alpha .
$$
Compute both mismatches against **one** outgoing $k_x,k_y$. Different $K_x$ centres can contribute at that output through finite beam widths. Their displacement matters for overlap, and must not be counted as a difference of two output propagation phases.

For comparison with the original numbers define a nominal focal mismatch at the order centre $(k_x,k_y)=(m k_f,0)$,
$$
\Delta(N_2)=(q k_1+N_2\delta)\cos\alpha-\sqrt{k_q^2-m^2 k_f^2}
-\frac{q-2N_2}{z_{R1}}-\frac{N_2}{z_{R2}}+\frac1{z_{R1}},
\qquad z_{Rj}=\frac{\pi j w_{0j}^2}{\lambda}.
$$
The last three terms are a near-axis Gaussian Gouy estimate with effective output Rayleigh range $z_{R1}$. Omit them for the plane-wave value. At small angles the purely geometric part is approximately $-k_1\alpha^2(q^2-m^2)/(2q)$. The estimates use real $k_q$, omit additional local dipole and beam-overlap gradients and use the minimal pair $(N_2^c,N_2^a)=(0,+1)$ for even $q$, $(+1,0)$ for odd $q$. Thus
$$
\Delta_a-\Delta_c=(N_2^a-N_2^c)\left(\delta\cos\alpha+2/z_{R1}-1/z_{R2}\right).
$$
Other pairs have other slips. Neither the effective output Gouy term nor a fitted dipole phase is added to the numerical propagator.

For H22, $m=0$, $\alpha=1^\circ$, $w_{01}=w_{02}=60$ µm and $\eta=0.005$, the main point gives in m$^{-1}$

$$
\Delta_c=\underbrace{-11895.2}_{\rm geometry}+\underbrace{5182.9}_{22k_1-k_{22}}
-\underbrace{3286.5}_{\rm focal\ estimate}=-9998.8,\qquad
\Delta_a=-9466.5,\qquad \Delta_a-\Delta_c=+532.3 .
$$

| Density case | $\Delta_c$ (m$^{-1}$) | $L_c$ (mm) | $L_a$ (mm) | $L_s$ (mm) | $R_\infty$ at 250 Mb |
|---|---:|---:|---:|---:|---:|
| Main | −9998.8 | 0.3142 | 0.3319 | 5.902 | 0.989 |
| Dilute | −14929.6 | 0.2104 | 0.2140 | 12.607 | 0.083 |
| Old, formal | −8895.7 | 0.3532 | 0.3785 | 5.275 | 0.994 |

**The old 0.353 mm and 5.27 mm are phase scales at the formal density.** At 250 Mb its field length is only 8.97 µm. Neither old length measures the usable gas depth. At lower density the geometric and Gouy terms persist as absorption weakens. For example, in the dilute case $\lvert\Delta_c\rvert\ell_F=3.35$ while the slip over $\ell_F$ is only 0.056 rad. Individual mismatch can still dominate.

### 4.2 Angular and material dependence

For the main H22 density, with the same waists and nominal order, the uniform-source diagnostic gives

| Half-angle | $L_c$ (µm) | $L_s$ (mm) | $R_\infty$ at 250 Mb |
|---:|---:|---:|---:|
| 0.5° | 2916 | 5.90 | 0.9999 |
| 1° | 314.2 | 5.90 | 0.989 |
| 2° | 68.77 | 5.90 | 0.804 |
| 5° | 10.64 | 5.91 | 0.0885 |
| 10° | 2.652 | 5.95 | 0.0060 |

The individual phase length falls below $\ell_F$ at large angles. At 1°, the 20 Mb case gives significant individual mismatch ($1.36$ rad per field length) with relatively little slip ($0.072$ rad). These values describe a chosen pair. They do not include its strength, polarization or near-cancellation with other channels.

As a sensitivity test only, add $-N_n r_e(\lambda/q)^2 Z_{\rm eff}/(2\pi)$ to the real harmonic index. Taking $Z_{\rm eff}=0,2,8,16$ gives $\Delta_c=-9999,-6664,+3339,+16677$ m$^{-1}$ at 1°. The common output contribution cancels from the pair slip. A measured dispersive spectrum could substantially shift any setting based on individual mismatch, including the tuning examples in Section 6.

![H22 phase lengths, attenuation scales and the angular matching factor](fig1_coherence_lengths.png)

### 4.3 Local phase of the actual projected source

The balanced central ray has zero amplitude. For the displaced H22 ray of Section 3 I instead measure the local slope of each nonzero Fourier component using
$$
\Delta_j^{\rm loc}(z)=22k_1\cos\alpha-{\rm Re}\,\kappa
 +\frac{\arg[P_j(z+h)P_j^*(z-h)]}{2h}
$$
for the carrier-free $y$ component. Here $h=1$ µm. Filtering the Fourier index of the **common** $2\omega$ phase isolates $N_2$ while retaining the transverse mode integral. At focus the $(0,+1)$ pair gives $-9037$ and $-8695$ m$^{-1}$, hence **0.348 mm** for the chiral phase length and **9.18 mm** for the slip. The $(0,-1)$ slip slope is instead $-404$ m$^{-1}$. At the exit $z=+0.6$ mm the $(0,+1)$ slip is about $410$ m$^{-1}$ (7.67 mm). This local derivative uses the prescribed beams smoothly continued through the evaluation point. It is not a fitted oscillation period of the integrated intensity. Both the dependence on $z$ and the presence of multiple $N_2$ explain why a single constant slip cannot describe the full trace.

## 5. Three-dimensional propagation results

### 5.1 Focused two-colour HHG

The gas extends from $-0.6$ to $+0.6$ mm, with the beam waists at zero. The two fundamental beam amplitudes are each half the peak field parameter of 0.022 a.u. ($1.70\times10^{13}$ W cm$^{-2}$ for the corresponding linear field), and the second-harmonic field ratio is 0.08 in each beam. The model has $I_p=8.59$ eV and the monochromatic $I_p+3.17 U_p$ cutoff estimate is H34.75. The two-colour SFA source includes both half cycles of the short trajectory. Section 7 gives its numerical specification.

For an absorption-only comparison I reuse exactly the same source at the **main** density for all rows. Let $Y=(I_a+I_c)/(I_a+I_c)_{\sigma=0}$ and $J=\Delta I/(I_a+I_c)_{\sigma=0}$ in the H22 window. Only $C$ is normalized to the surviving signal in that row.

| $\sigma$ (Mb) | $Y$ | $J$ | Window $C$ (%) | Displaced ray $C$ (%) |
|---:|---:|---:|---:|---:|
| 0, lossless control | 1 | $-5.13\times10^{-5}$ | −0.00513 | +0.00880 |
| 20 | 0.3016 | $+6.04\times10^{-4}$ | +0.2003 | +0.2043 |
| 100 | 0.02668 | $+5.99\times10^{-5}$ | +0.2245 | +0.2271 |
| 250, proxy | 0.004390 | $+9.87\times10^{-6}$ | +0.2248 | +0.2273 |

At a fixed exit of $+0.6$ mm, the last 10, 50 and 100 µm contribute 0.361, 0.981 and 0.99987 times the full-slab $\Delta I$ at 250 Mb. These are ratios of coherent results with different entrance positions. The corresponding ratios at 20 Mb are 0.0128, 0.245 and 0.687. They need not be monotone, since earlier fields can subtract from later ones.

The H22 contrast increases in magnitude while the mean intensity falls to 0.439% of its lossless value at 250 Mb. Suppressing upstream contributions changes cancellations. In particular the small lossless window difference is sensitive to phase and source modelling. In the **dilute** case the same H22 calculation gives $C=+0.249\%$ at 250 Mb. Relative contrast alone gives no absolute sensitivity.

**Separating density from loss.** As a formal control only, I repeated this focused calculation at 0.500 bar and 404 K using exactly the revised source prescription, grid and detector (`exit_layer.json`, `formal_only`). At 0, 20, 100 and 250 Mb its window contrasts are $+0.25251\%,+0.19877\%,+0.21826\%,+0.21806\%$. Refining the grid as in the combined check of Section 7.2 gives $+0.25248\%$ and $+0.21807\%$ at the two endpoints. Thus changing density has a large effect on the lossless cancellation in this example. At 250 Mb the change between the two temperatures is only 0.0068 percentage points. The controlled rows supersede the original contrasts, which also used different weak-field handling and sampling.

The following two-colour runs all use the main density, ionization and beam parameters. The thin reference is the single source plane $z=0$ with the same projection. The lossless controls also use the revised density, source cutoff and quadrature.

| $q$ | $m$ | Proxy (Mb) | $\ell_{\rm abs}$ (µm) | Thin $C$ (%) | Lossless 3D $C$ (%) | Absorbing 3D $C$ (%) |
|---:|---:|---:|---:|---:|---:|---:|
| 16 | 0 | 120 | 11.33 | +0.066 | +0.160 | +0.048 |
| 18 | 0 | 170 | 8.00 | +0.123 | +0.190 | +0.090 |
| 20 | 0 | 210 | 6.48 | +0.206 | +0.153 | +0.148 |
| 21 | 1 | 230 | 5.91 | −0.018 | −0.043 | +0.085 |
| 22 | 0 | 250 | 5.44 | +0.311 | −0.005 | +0.225 |
| 23 | 1 | 270 | 5.04 | +0.116 | +0.112 | +0.166 |
| 26 | 0 | 325 | 4.18 | +0.599 | +1.362 | +0.450 |

### 5.2 What becomes of the 20 mm comparison?

I reran the wide-beam comparison with the operating points of Section 6, both with loss and with $\sigma=0$. Both use 300 µm waists. H22 is the two-colour SFA window. H21 here uses the on-axis three-colour illustration. The H21 row in Section 5.1 uses the two-colour SFA source. The different orders, detectors and microscopic models preclude an absolute comparison between them. Normalize within each trace.

* **Fixed exit** at $+10$ mm. Add gas upstream, keeping the emitting end and the optical phases there fixed. At the proxy losses the 20 mm signal has effectively saturated after about 0.1 mm. Even at 20 Mb, the H22 and H21 fractions at 1 mm are 0.9977 and 0.9986.
* **Fixed entrance** at $-10$ mm. Move the exit from $-10$ to $+10$ mm, as in the original comparison. Although the contributing depth is short, the exit samples different beam envelopes and relative optical phases. Sign changes in such a scan are not evidence of coherent accumulation over the whole gas.

| Fixed exit, proxy loss | $\ell_{\rm abs}$ (µm) | $\Delta I(10\,\mu{\rm m})/\Delta I(20\,{\rm mm})$ | 50 µm | 100 µm | 5 mm |
|---|---:|---:|---:|---:|---:|
| Two colours, H22 | 5.45 | 0.3560 | 0.9788 | 0.99977 | 1.0000 |
| Three colours, H21 | 5.97 | 0.3218 | 0.9699 | 0.99954 | 1.0000 |

| Moving exit, $\Delta I(L)/\Delta I(5\,{\rm mm})$ | 5 mm | 10 mm | 15 mm | 20 mm |
|---|---:|---:|---:|---:|
| Two colours, H22, lossless | 1 | 1.456 | 1.121 | 0.227 |
| Two colours, H22, 250 Mb | 1 | $\simeq0$ | 1.134 | 0.264 |
| Three colours, H21, lossless | 1 | 4.177 | 8.862 | 13.473 |
| Three colours, H21, 230 Mb | 1 | 1.114 | 1.032 | 0.795 |

**I withdraw the interpretation of the 20 mm lossless curves as physical coherent buildup in this vapour.** For a perfectly matched, uniform H21 source at the three-colour point, $\ell_F=11.93$ µm. At 20 mm the squared effective length divided by $L^2$ is only $3.56\times10^{-7}$ (even at 20 Mb, $4.71\times10^{-5}$). Exact real matching cannot change this limit.

**Control with the posted H21 source.** The revised H21 example also changes the source and detector (Section 6.2). To isolate absorption, `legacy_control.py` separately retains the posted Gaussian powers, spin coefficient and scalar sum over transverse wave numbers. At the old formal density it recovers the posted lossless ratios $1.00,4.30,9.89,16.79$. That cumulative quadrature gave the moving endpoint full weight at intermediate lengths and half weight at 20 mm. Integrating each interval as in Section 3.2 gives a 20-to-5 mm ratio of 17.697 without loss, 0.767 at 230 Mb. At the **main** density with retuned angle the corresponding ratios are 17.410 and 0.804 (0.814 at 20 Mb). At 230 Mb the 20 mm difference is only $2.93\times10^{-7}$ of its lossless value there. With this old source the conclusion is the same. `legacy_control.json` gives the 81- and 321-plane comparisons.

![Absorbing H22 and H21 with a fixed or moving exit, with lossless controls](fig2_two_vs_three_color.png)

## 6. When do two frequencies suffice?

There are two questions.

1. **Interference over a finite emitting depth.** For approximately constant sources compare $\min(L,\ell_F)$ to both individual phase scales and to $L_s$, allowing also for the actual overlap length of the beams. A useful small-phase criterion is that the absolute phases and their difference be small in radians across that depth. A common polarization, nonzero modal projections and suitable relative phase are also needed. The main H22 example meets this criterion at the proxy loss. A third frequency is unnecessary there. It cannot compensate attenuation. An isolated $I_c$ measurement would not by itself distinguish the signs of the two enantiomers.
2. **Exact simultaneous matching of real carriers.** For the equal-angle plane waves, the parity rules force $\delta N_2=N_2^a-N_2^c$ to be odd. In a homogeneous medium at positive density with $n_{2,0}>n_{1,0}$, $0\le\eta<1$ and $\omega_p^2\ge0$,
$$
k_2-2k_1=2k_0(1-\eta)(n_{2,0}-n_{1,0})+\frac{3\omega_p^2}{4c\omega}>0 .
$$
Consequently $\delta N_2(k_2-2k_1)\cos\alpha$ cannot vanish for forward propagation. The **focal estimate** has the same obstruction for $w_{02}\ge w_{01}/2$ with negligible differential dipole-phase gradient. At unequal angles a minimal exchange of two fundamental photons against one second harmonic still fails the vector triangle test. These statements concern the specified channels and carrier model. Finite beams have angular width and additional phase gradients. See [proof.md](proof.md) for the derivations, including the precise minimal-exchange restriction.

If long, transparent, simultaneously matched buildup is required and the equal-angle geometry, normal dispersion and negligible differential phase terms are held fixed, one must change the available phase-matching degrees of freedom. An independently injected third carrier can supply that freedom. If the only allowed change is to inject more frequencies, the equal-angle obstruction requires at least one extra frequency for exact matching. The H21 construction below exhibits one such choice. There is no general frequency threshold for detecting a finite signal. For example, a spectator exchange with collinear $2\omega,4\omega$ still has $k_4-2k_2>0$ under normal dispersion between those two frequencies.

### 6.1 Two-colour settings

The wide-beam example of Section 5.2 uses $\alpha=0.5^\circ$ and tunes $\eta$ to zero the **focal estimate** of $\Delta_c$. This gives $\eta=0.7538\%$, $\Delta_a-\Delta_c=447.23$ m$^{-1}$ and $L_s=7.025$ mm. Its plane-wave $\Delta_c$ before the focal correction is $+131.46$ m$^{-1}$. At 250 Mb the nominal slip in one field length is 0.00488 rad, with $R_\infty=0.99999$. Even at 20 Mb it is only 0.0610 rad, with $R_\infty=0.9981$. The potential gain from eliminating this slip alone is small.

**Unequal angles.** A nonminimal exchange can satisfy $\mathbf k_{2,+}+\mathbf k_{1,-}-3\mathbf k_{1,+}=0$. One obtains
$$
\sin^2\alpha_1=(k_2^2-4k_1^2)/(12k_1^2),\qquad
\sin\alpha_2=(4k_1/k_2)\sin\alpha_1 .
$$
For H22 let $n^c=(11+m/2,11-m/2,0,0)$, $n^a=n^c+(-3,1,1,0)$. Here $m$ labels the **fundamental** imbalance of the chiral source. I solve $22k_1\cos\alpha_1=\sqrt{k_{22}^2-(m k_1\sin\alpha_1)^2}$ together with these equations. This distinguishes the on-axis setting from the $m=+2$ setting, which requires the transverse term. This is a vector construction only. Symmetry may cancel a matched amplitude, especially on axis.

**Capillary.** Use $\beta_j=k_j-u_j^2/(2j k_0a^2)$ at large $k_0 a$, with positive zeros $u_j$ of $J_1$ for the chosen modes. Set $22\beta_1=\beta_{22}$ and $\beta_2=2\beta_1$. The coefficient of $a^{-2}$ in the latter mismatch has sign $2u_1^2-u_2^2/2$. TM$_{01}$ with TE$_{02}$ has $7.0156<2(3.8317)$, so the waveguide and gas slips have the same sign. TE$_{03}$ uses $10.1735$ and permits cancellation. For even H22 the local polarization is **azimuthal** in this geometry, so I use TE$_{01}$ output, which has the same leading root as the original TM$_{01}$ assignment. For the three selected modes the locus of simultaneous zeros has $pa^2/T=9.800\times10^{-12}$ bar m$^2$ K$^{-1}$. Only the zero locus has this scaling. The unknown high-order overlap with a two-node TE$_{03}$ field, wall losses and gas absorption preclude deducing a guided yield from the real propagation constants alone. The bulk gas intensity length at the main capillary point is about 5.44 µm for 250 Mb.

### 6.2 Three-colour example and updated settings

For H21 take collinear $x$-polarized $\omega$ and $y$-polarized $4\omega$, and counter-rotating $3\omega$ beams at $\pm\alpha_3$ in the $yz$ plane. Two on-axis contributions have
$$
K_A=15 k_1+2k_3\cos\alpha_3,\qquad K_B=17 k_1+k_4.
$$
Path $A$ takes one photon from each $3\omega$ beam. Path $B$ uses a zero-net-number spin term from the $3\omega$ field. Imposing $K_A=K_B=k_{21}$ (here $k_{21}$ is the H21 wave number) fixes $\eta$ and $\cos\alpha_3=(2k_1+k_4)/(2k_3)$. Transverse carrier momenta cancel.

To test propagation, let $g_j$ be the unit-peak Gaussian envelopes including phase in their own tilted frames. The two retained $x$-polarized tensor terms are proportional to
$$
P_A=g_1^{15} g_{3+}g_{3-}\cos^2\alpha_3,\qquad
P_B=0.05(1+0.3i)\,g_1^{17}g_4
(\lvert g_{3+}\rvert^2+\lvert g_{3-}\rvert^2)\sin\alpha_3.
$$
These use the actual fundamental phase powers and one spin projection per beam ([tensor check](proof.md#2-checks-on-the-exceptions)). The arbitrary coefficient is illustrative. I integrate over $x,y$ for the axial Fourier component at each $z$ and use the same absorbing vector propagator. This changes the old envelope prescription and detector. The lossless row in Section 5.2 uses these **same revised sources**, so the loss comparison itself does not change them.

The neglected achiral $21\omega$ term driven by the fundamental alone has $21k_1-k_{21}=4k_1-k_4=-2186$ m$^{-1}$ at the main point. This is only 0.026 rad in one field length. Absorption therefore also prevents relying on destructive propagation to filter that background. The illustrative coefficient and omitted channels leave any absolute yield or contrast advantage undetermined.

| Real-phase condition | 0.500 bar, 490 K | 0.020 bar, 404 K |
|---|---|---|
| H22, equal angles, $w_0=300$ µm, nominal $\Delta_c=0$ | $\eta=0.7538\%$, $\alpha=0.500^\circ$, $L_s=7.025$ mm | $\eta=0.5000\%$, $\alpha=0.1004^\circ$, $L_s=131.85$ mm |
| H22, unequal angles, $m=0$ | $\eta=0.9007\%$, $0.4000^\circ,\ 0.8000^\circ$ | $\eta=0.9007\%$, $0.08810^\circ,\ 0.17621^\circ$ |
| H22, unequal angles, $m=+2$ | $\eta=0.9022\%$, $0.4003^\circ,\ 0.8006^\circ$ | $\eta=0.9022\%$, $0.08818^\circ,\ 0.17635^\circ$ |
| H22, TM$_{01}$ + TE$_{03}$ to TE$_{01}$ | $\eta=0.5556\%$, radius 98.0 µm | $\eta=0.5556\%$, radius 444.9 µm |
| H21, $(\omega,3\omega,4\omega)$ | $\eta=1.4132\%$, $\alpha_3=8.486$ mrad | $\eta=1.4132\%$, $\alpha_3=1.869$ mrad |

The dilute equal-angle example tunes the angle at fixed $\eta$ because the smaller gas term leaves less geometric mismatch to compensate. These are separate operating points. The quoted digits facilitate checking the equations and carry no experimental tolerance claim.

## 7. Microscopic model and numerical checks

### 7.1 Local high-order response

`chiral_sfa.py` uses four centres at $(0,0,0),(1.6,0,0),(0,2.1,0),(0,0,2.7)$ bohr and their inversions. The momentum-space orbital is proportional to $\sum_a c_a\exp(-0.5 k^2-i\mathbf k\cdot\mathbf R_a)$ with $c=(1,-0.70,0.55,-0.45)$. The scattering potential is $-\sum_a Z_a\exp(-0.80\lvert\mathbf r-\mathbf R_a\rvert^2)$ with $Z=(6,2,1.5,1)$ in atomic units. Recombination includes the plane-wave term and the on-shell first-Born term. The principal-value contribution is omitted in the propagated model. Orientation averaging uses $8\times16\times16$ Euler nodes. For real recombination and ionization momenta, rotational covariance gives

$$
\mathbf M_{R,S}=A\mathbf k_r+B\mathbf k_i\pm C_m(\mathbf k_r\times\mathbf k_i).
$$

I tabulate these coefficients on $15\times13\times11$ uniformly spaced nodes in $\lvert\mathbf k_r\rvert\in[0.15,2.25]$, $\lvert\mathbf k_i\rvert\in[0.05,1.35]$ (a.u.) and their angle cosine in $[-0.95,0.95]$. The SFA solves the complex-time return equations for $\mathbf p=-\int_{t_i}^{t_r}\mathbf A\,dt/(t_r-t_i)$, $(\mathbf p+\mathbf A(t_i))^2/2=-I_p$, $(\mathbf p+\mathbf A(t_r))^2/2=q\omega-I_p$, using continuation from linear driving. Each saddle contributes its Hessian and spreading factors, the action phase $e^{-iS}$ with
$$
S=\int_{t_i}^{t_r}\left[\tfrac12(\mathbf p+\mathbf A)^2+I_p\right]dt-q\omega t_r,
$$
and the tabulated molecular factor at the **real parts** of the saddle momenta. This last replacement and clamping of the molecular interpolation coordinates at their table edges are model approximations. A prescribed $\eta$ is used independently of the microscopic ionization amplitude.

At each voxel the fundamental ellipse is reduced by a rotation and a common phase to $F(\hat x+i\varepsilon\hat z)/\sqrt{1+\varepsilon^2}$. The orthogonal field is $r F e^{-i\phi}\hat y$ in this frame. The canonical table demodulates the action, Fourier analyzes 12 phases of $\phi$ using reflection symmetry, retains $\lvert N_2\rvert\le3$, and uses cubic interpolation on 11 field, 5 nonnegative ellipticity and 5 ratio nodes. I solve the canonical field-table spline equations directly to resolve weak chiral coefficients. The table covers the active field region. For the propagated model the low-field cutoff is
$$
F_{\min}=\max\left(0.011,\ 1.05\times2\omega^{3/2}\sqrt{(q-I_p/\omega)/3.17}\right)
$$
in atomic units. Below it I set the source to zero. Across the next 0.001 a.u. I multiply by $\sin^2[\pi(F-F_{\min})/(2\times0.001)]$. This replaces clipping weak-field voxels up to the lowest plateau sample. It is a restriction of the SFA calculation near cutoff. The new lossless controls also use this restriction.

### 7.2 Checks on what is numerically resolved

* **Propagation.** Analytic constant and linearly varying sources test both choices of exit, zero loss and nonzero loss up to optical depth 5883. The maximum error normalized to the largest analytic amplitude is below $2\times10^{-14}$. A two-carrier oblique test at $k_x=0.45 k_q$ including the complex longitudinal wave number gives relative error below $10^{-12}$. This checks the sign and factor of two in the field attenuation.
* **Model probes.** At the test momenta in `material_checks` the chiral norm is $1.982\times10^{-3}$, falling below $10^{-15}$ for a planar control. Relative changes in the achiral and chiral norms at 2048 versus 10976 orientations are $2.42\times10^{-10}$ and $1.25\times10^{-10}$. Molecular table errors there are $4.76\times10^{-5}$ and $1.71\times10^{-3}$. At five in-plateau H22 fields, direct saddle evaluation and the canonical interpolant differ by at most 0.21% and 0.47%, respectively. These probes provide local checks only.
* **Low-order reference.** The separate characteristic-equation test `verify_2610_table1` gives 4.713, 39.947 and 8.431 mm versus 4.69, 38.82 and 8.40 mm in [Löhr et al., Table I](https://arxiv.org/pdf/2610.05271) for their THG, FWM and SFG parameters. It checks the low-order mode convention only.

The production transverse box spans $2.4w_0$ in both directions. The tapered source vanishes at its edges. There is a direct Fourier sum at Gauss–Legendre nodes in the specified $k_x$ aperture and an FFT along $y$. The following tests vary the H22 grid at 250 Mb. $\Delta I$ uses a common arbitrary scale throughout this table.

| Check | $N_x,N_y,N_z,N_{k_x}$ | Window $C$ (%) | $\Delta I$ |
|---|---|---:|---:|
| Coarse | 256, 32, 61, 12 | 0.224811 | 0.0066896 |
| Main | 384, 48, 121, 16 | 0.224842 | 0.0066937 |
| Finer $x$ | 512, 48, 121, 16 | 0.224843 | 0.0066927 |
| Finer $y$ | 384, 64, 121, 16 | 0.224842 | 0.0066930 |
| Finer $z$ | 384, 48, 481, 16 | 0.224853 | 0.0066946 |
| Wider box, same spacing | 480, 60, 121, 16 | 0.224842 | 0.0066937 |
| Combined | 512, 64, 241, 24 | 0.224851 | 0.0066934 |

With the same real-space grid, increasing aperture quadrature from 16 to 24 nodes changes $C$ by less than $10^{-6}$ percentage points. The proxy on-axis to displaced-ray power ratio is below $10^{-25}$. On the wide-beam grids the interior step changes from 50 to 25 µm, with 5 µm spacing within 100 µm of either end. Refining the two-colour transverse grid from $512\times48$ to $768\times64$ and the axial grid together changes the moving-exit 20-to-5 mm ratio from 0.26373 to 0.26387. For the illustrative three-colour calculation the corresponding change ($64^2$ to $96^2$) is 0.79548 to 0.79547. Near zeros, ratios of small differences are sensitive and I round accordingly.

**Axial integration.** With 10 µm spacing the intensity attenuation length is smaller than one step. The exponential varies rapidly even when the demodulated source changes slowly. On the displaced ray a trapezoid applied to the *full integrand* overestimates $I_a+I_c$ by 14% relative to the exponential integration at 2.5 µm. With the exponential integrated analytically the 10 µm result is 0.0086% below that reference. This check uses the same transverse sampling in both calculations.

**Direct exit-layer check.** `exit_layer.py` resamples the last 240 µm of the focused H22 calculation at 0.25 µm intervals. It applies Simpson's rule to the full complex integrand, evaluates the $y$-source projection explicitly, and forms $I_R$ and $I_S$ separately. It shares the beam and SFA model but uses independent propagation quadrature. At 250 Mb, 240 µm is about 22 field lengths. The check gives $C=0.224854\%$ and $\Delta I=0.00669468$. The latter differs from the full-slab production result by 0.0141%. It also gives 0.999874 for the ratio of the last 100 to the last 240 µm. At 200 and 300 Mb the corresponding 240 µm contrasts are $0.22493\%$ and $0.22477\%$, while $I_a+I_c$ changes from 4.644 to 2.069 in the same arbitrary units. This tests the local sensitivity to the interpolated cross section. It does not assign a confidence interval to the analogue.

**Microscopic sensitivity.** Retabulating H22 at $15\times9\times7$ field, ellipticity and ratio nodes with 16 phases and $\lvert N_2\rvert\le5$ gives $C=0.22629\%$ on the main propagation grid, a change of 0.00145 percentage points. Both short-trajectory half cycles were returned at every sampled point (1375 per standard table and 6615 on the finer table). The $(0,+1)$ slip slopes on the finer table are 342.23 and 409.61 m$^{-1}$ at focus and exit, compared with 342.27 and 409.56 m$^{-1}$ on the standard table. Changing the 0.001 a.u. taper width to 0, 0.0005 and 0.0015 a.u. gives $0.22359\%,0.22420\%,0.22544\%$, respectively. The microscopic choices have a larger effect here than the spatial refinements.

![Axial integration and sensitivity of the angular-window contrast](fig3_convergence.png)

## 8. Interpretation and reproduction

The main result concerns interference from **two crossing colours at nonperturbative high orders in a model gas**. It is possible to have useful phase coherence over the last few micrometres even though perfect real phase matching fails. The short emitting depth limits both the accumulated slip and the available signal. A localized exit layer can still be sensitive to the relative optical phase *at that exit*. The far-field mode and the way the length is varied must therefore be specified.

The principal material uncertainties are the complex carvone spectrum and actual ionization history. The calculation omits ion absorption, resonant structure, thermal changes of the molecular response, depletion, Kerr effects, time-dependent plasma and pulse evolution. The model orbital, continuum and short-trajectory prescription do not establish the magnitude or sign for a real molecule. The capillary solutions address the real propagation constants. Predicting their signal would require modal overlaps, coupling and wall losses. A comparison of absolute two- and three-colour yields would also require a microscopic three-colour calculation with competing channels.

### Reproduction

From the directory containing this file, use Python with NumPy, SciPy and Matplotlib. Versions used here were Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 and Matplotlib 3.10.8. No downloads are needed with those packages installed.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 benchmarks_and_scans.py
python3 legacy_control.py
python3 exit_layer.py
python3 make_figures.py
python3 verify.py
```

* `python3 benchmarks_and_scans.py --analytic` prints the gas, phase, tuning and propagation-kernel tests without rebuilding the microscopic tables. The full command writes `results_data.json`. Inputs and tabulation details are in `analytic` and `sfa_tables`. `focused`, `wide`, `convergence` and `microscopic` contain the numerical results. `losses` holds the fixed-entrance runs and `fixed_exit` the upstream extensions. `CD_pct` denotes $100C$.
* `absorption.py` supplies the cross-section anchors and vapour fit. `dispersion.py` and `three_color_and_capillary.py` supply the wave numbers and phase settings. `chiral_sfa.py` and `maxwell_3d.py` supply the response, beam geometry, angular transforms and field propagation. The separate `legacy_control.py` writes `legacy_control.json`. `exit_layer.py` writes the direct quadrature and the separate formal H22 density control to `exit_layer.json`.
* `python3 verify.py` by itself uses the saved data and the Python standard library. It independently recomputes the density, absorption, dispersion fit, vector residuals and uniform-slab factors, checks the stored traces and refinements, and compares the historical ratios. It does not recompute molecular orbitals. See [proof.md](proof.md) for the analytical restrictions.
