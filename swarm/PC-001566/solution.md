# PC-001566 · Focused-beam Maxwell–SBE propagation through up to 50 µm of model silicon

## 1. Result

**Partial result.** A cylindrical, single-azimuthal-mode Maxwell solver with a local two-band semiconductor Bloch equation (SBE) follows a focused pulse through **50 µm**, or 25 vacuum driving wavelengths. The field varies with radius and depth. Both propagation directions evolve inside the computational window. The thick-slab records contain the prompt reflection and first transmission. Later round trips fall outside these records.

For a 2.0 µm, 24 fs intensity-FWHM pulse with vacuum peak field 4.32 GV/m and waist 2.5 µm, **only H1 (the driver) and H3 give clear transmitted peaks at 50 µm**. H5, H7 and H9 are not clearly distinguishable from the local background. We make no higher-order identification there. The posted 50 µm run with radial SBE stride 4 took 992.9 s with 243 MiB peak resident memory on one CPU thread. This is a cost for the stated approximations.

**The 20 and 50 µm transmitted spectra are not shown to be converged.** At 10 µm the stride-4 run with a return pass differs from the static stride-2 run by **−16.76% in transmitted H7 band yield and +80.52% in its on-axis far-field fluence**. The stride-2 moving run without the return pass differs by −1.12% and +0.74%, respectively. The good agreement of total reflectance with a return pass (0.37548 versus 0.37624) does not extend to all harmonic observables.

At 20 µm, increasing the axial step from 10 to 20 nm at stride 4 lowers transmitted H3 energy by 2.37%. On the 20 nm grid, reducing the stride from 4 to 2 raises that energy by 4.46%. Coarsening from 10 to 40 nm at stride 4 lowers H3 energy by 26.69% at 20 µm and 28.36% at 50 µm. These tests hold the time step fixed. Neither thickness has a stride-2 comparison on the original 10 nm grid.

At **1 µm**, the transmitted H1, H3, H5 and H7 band yields change by at most 2.92% in the axial grid and time-step comparison and 0.19% in the radial grid comparison. Reflected H7 is much more sensitive. These are differences between particular calculations. They do not bound pointwise spectral errors or the error after propagation through tens of micrometres.

## 2. Relation to the open question

[Hejazi et al.](https://arxiv.org/html/2608.20306v1) report time-domain Maxwell–SBE propagation in Si up to 5 µm. We use their Table 1 cosine coefficients. The present reduction trades angular and electronic degrees of freedom for propagation distance. It retains vector diffraction, longitudinal fields and facet reflections in the retained mode. A translating mesh limits the number of field and material cells evolved at each step. It can discard backward radiation that leaves the mesh.

The calculation addresses the cost of following a focused beam over many wavelengths in a restricted geometry. A single azimuthal mode is a model of the three-dimensional field, with no independent variation of the crystal or incident beam around the axis. The nonlinear current is driven by a scalar transverse projection. The calculation omits nonlinear coupling to additional azimuthal modes and a general anisotropic, multiband response. It also leaves open a matched quantitative comparison with a separate thin-sample solver and convergence of both angular spectra including delayed echoes. Related approaches include [Maxwell–TDDFT for Si films](https://arxiv.org/abs/2210.14430) and [propagation with interface effects in thicker samples](https://arxiv.org/abs/2405.12307).

## 3. Model and observables

### 3.1 Maxwell grid and source

The slab occupies $0\le z\le L$ in vacuum. The incident beam is linearly $x$-polarized, with its vacuum focus at the front surface. In cylindrical coordinates we retain
$$
(E_r,E_\phi,E_z)=(e_r\cos\phi,e_\phi\sin\phi,e_z\cos\phi),\quad
(H_r,H_\phi,H_z)=(h_r\sin\phi,h_\phi\cos\phi,h_z\sin\phi).
$$
All six amplitudes depend on $r,z,t$. In the interior, with $\epsilon=\epsilon_0\epsilon_\infty$, the equations are
$$
\begin{aligned}
\mu_0\dot h_r &= e_z/r+\partial_z e_\phi, &
\epsilon\dot e_r &= h_z/r-\partial_z h_\phi-j_r,\\
\mu_0\dot h_\phi &= \partial_r e_z-\partial_z e_r, &
\epsilon\dot e_\phi &= \partial_z h_r-\partial_r h_z-j_\phi,\\
\mu_0\dot h_z &= -\partial_r(r e_\phi)/r-e_r/r, &
\epsilon\dot e_z &= \partial_r(r h_\phi)/r-h_r/r-j_z .
\end{aligned}
$$
We use a staggered Yee grid. $e_r,h_\phi,h_z$ are at half-integer radii and $e_\phi,e_z,h_r$ at integer radii. On the axis $e_z=0$, $e_\phi(0)=-e_r(\Delta r/2)$ and $h_r(0)=h_\phi(\Delta r/2)$ implement regularity to grid accuracy. The interior staggered $z$ derivative uses the two differences spanning one and three cells, weighted $9/8$ and $-1/24$, divided by $\Delta z$. Near slab and source interfaces the stencil falls back to second order. Tangential electric-field planes exactly on a facet have material weight $1/2$. The outer zones use graded damping.

The on-axis vacuum waveform at focus is $E_0\exp[-(t-t_0)^2/(2\sigma^2)]\cos[\omega_0(t-t_0)]$, with $\sigma=24\,\mathrm{fs}/(2\sqrt{\ln2})$ and $t_0=85\,\mathrm{fs}$ for the nonlinear comparison runs. The field envelope varies as $\exp(-r^2/w_0^2)$. The total-field/scattered-field plane is at $-0.40$ µm. The source uses 48-point Gauss–Legendre quadrature of the propagating angular spectrum up to $6/w_0$, omitting $k_\perp\ge0.999\,\omega/c$. Reflected and transmitted fields are recorded at $-0.80$ µm and $L+0.60$ µm respectively.

### 3.2 Current and optical background

In atomic units let $a$ be the Si lattice constant (5.431 Å), $u=ka/2$, and $W=1/a^3$. The gap $E_g$ and dipole $d$ are cosine series in $u$ using the conduction minus valence coefficients and dipole coefficients in `maxwell_sbe_bor.c`. The gaps at $u=0,\pi$ are 3.30828 and 4.24306 eV. We follow $k_t=k_0+A(t)$, $\dot A=-E$, with $N_k$ equally spaced initial points over a period. $E$ is the interpolated $x$ projection $(e_r-\bar e_\phi)/2$, with the bar averaging the two neighbouring radial nodes. The Bloch vector $\mathbf s=(s_u,s_v,s_w)$ starts at $(0,0,1)$ and evolves according to
$$
\dot{\mathbf s}=(-2d(k_t)E,0,-E_g(k_t))\times\mathbf s
              -(s_u,s_v,0)/T_2,\qquad T_2=8\,\mathrm{fs}.
$$
With primes denoting derivatives in $k$, the source current is
$$
J_{\rm SBE}=\frac{W}{N_k}\sum_{k_0}
\left[d\,(E_g s_v-s_u/T_2)-E d's_u-E_g'(1-s_w)/2\right].
$$
The code uses a midpoint field and vector potential, with a Cayley rotation between two half dephasing steps. For rotation vector $\boldsymbol\Omega$ it takes $\mathbf b=\Delta t\boldsymbol\Omega/2$, $\mathbf h=\mathbf b(1+|\mathbf b|^2/3)$ and adds $2[\mathbf h\times\mathbf s+\mathbf h\times(\mathbf h\times\mathbf s)]/(1+|\mathbf h|^2)$ to the vector. The rotation alone preserves length in exact arithmetic. Dephasing reduces transverse coherence. This description follows the implementation and does not imply fourth-order accuracy of the coupled scheme. See also the [solid HHG tutorial by Yue and Gaarde](https://arxiv.org/abs/2111.08669).

A background pole and $M$ linearized SBE poles update all components through auxiliary differential equations (ADE). With photon energy $x$ in eV, the two background permittivities are
$$
\epsilon_{\rm bg,A}=1+\frac{615.993}{10^2-x^2},\qquad
\epsilon_{\rm bg,B}=2.290+\frac{92.055}{4.364^2-x^2-i\,0.588x}.
$$
Model A is used for the focused thick runs. B tests the effect of a different loss model in the thin series. In the continuum two-band target the additional linear susceptibility in atomic units is
$$
\chi^{(1)}(\omega)=4\pi W\left\langle
\frac{2d^2 E_g}{E_g^2-(\omega+i/T_2)^2}\right\rangle_u .
$$
The ADE samples $u=(m+1/2)\pi/M$, $0\le m<M$, with damping $2/T_2$ and squared resonance $E_g^2$, omitting the target's $1/T_2^2$ frequency correction. On active nodes a separately advanced linear reference driven by $E$ is subtracted from $J_{\rm SBE}$ at the same half step. This difference corrects the transverse current, with opposite sign in the $e_\phi$ equation and no nonlinear $z$ component. The reference uses `jnew` in `sbe_step_slot`. Spatial interpolation and the two different time updates leave residual errors even at low field.

For $w_0=2.5$ µm, the main runs use $\Delta r=100$ nm, $R_{\max}=10$ µm, $\Delta z=10$ nm, $\Delta t=21.980502$ as, $N_k=32$ and $M=12$. The field thresholds for starting and retiring an SBE state are $10^{-3}$ and $5\times10^{-4}$ times $2E_0/(1+3.453)$. Retirement also requires $\max_k(|s_u|+|s_v|)<5\times10^{-4}$. Restarting discards the previous microscopic state. A stride $s_r$ samples the correction at $(m s_r+1/2)\Delta r$ with four-point Lagrange interpolation and a reflected node near the axis. Changing $s_r$ from 4 to 2 reduces the nonlinear sampling interval from 400 to 200 nm on the same Maxwell mesh.

### 3.3 Window and time record

The 11 µm window checks a sampled $r e_r^2$ centroid every fourth step. Forward shifts start only after $t_0+2.5\,\mathrm{FWHM}=145$ fs and when the centroid reaches the middle of the window. The code shifts fields and material state together, discards trailing rows, clears incoming rows and stops at the back buffer. Inside the window Maxwell's equations allow waves of either sign of $k_z$. Late radiation returning to the entrance after the front monitor leaves the window is missing. A separate 10 µm test reverses the motion once to follow an echo. This does not restore discarded material states or sum the echo train.

The 20 and 50 µm records have 21,846 and 38,235 steps. In both archived runs the first shift occurs at 145.05 fs. The metadata field `obsR_exit_fs` logs that first shift. The front monitor continues to be sampled until it leaves the moving mesh. The nominal duration is $240\,\mathrm{fs}+3.60L/c$, rounded up to a whole step. Samples outside the window are zero. The analysis multiplies the recorded waveforms, including any zeros, by a Tukey window of parameter 0.15. The archived maps have 32,768 and 65,536 FFT points respectively. Padding samples a finite record more densely and does not lengthen the physical observation.

### 3.4 Angular spectra and comparison metrics

Define $e_x=(e_r-\bar e_\phi)/2$ and $e_+=(e_r+\bar e_\phi)/2$. On each plane take their temporal transforms including $\Delta t$ and form the order-zero and order-two Hankel transforms
$$
F_0=2\pi\int\widetilde e_x J_0(k_\perp r)r\,dr,\quad
F_2=2\pi\int\widetilde e_+ J_2(k_\perp r)r\,dr,\quad
k_\perp=(\omega/c)\sin\theta .
$$
The azimuthal mean of the one-sided far-field energy density for the retained mode is
$$
S(\theta,\omega)=\frac{\epsilon_0\omega^2\cos^2\theta}{4\pi^3 c}
\left(|F_0|^2+|F_2|^2+\tfrac12\tan^2\theta\,|F_0-F_2|^2\right).
$$
The two principal-plane terms before averaging are $|F_0-F_2|^2/\cos^2\theta$ and $|F_0+F_2|^2$. The stored averages `SR_avg` and `ST_avg` have units J s sr$^{-1}$, indexed by frequency and polar angle from the outgoing axis. These are electric-field projections in the exterior vacuum. The analysis assumes outgoing propagating waves on each observation plane. The numerical integral uses the sampled radial aperture. The standard analysis cuts at $R_{\max}-1.6$ µm, including the first 0.4 µm of the 2 µm radial damping layer. Finite aperture, finite collection cone and temporal taper all affect the comparison with integrated flux.

Set $q=\omega/\omega_0$, $B_h=\{|q-h|\le0.45\}$ and $d\mu=2\pi\sin\theta\,d\theta$. We use trapezoids on the bins inside the band and the 46 angles $0^\circ,1^\circ,\ldots,45^\circ$, with angles in radians in the weights. For either side,
$$
A_h(\theta)=\int_{B_h}S\,d\omega,\qquad
U_h=\int A_h\,d\mu,\qquad
\theta_{\rm rms}^2=\int\theta^2 A_h\,d\mu/U_h .
$$
$A_h(0)$ is the band-integrated far-field value in J/sr (`dUdO_0`). The near-field statistic `onaxis_peak` instead measures the maximum squared Fourier amplitude at the innermost radial cell. **Every band integral includes background.** The integration rule by itself supplies no evidence for a peak. In particular, blueshift can put weight beyond a band boundary.

For a comparison from $a$ to $b$ we use signed changes $100(X_b/X_a-1)$ in yield and on-axis value. Two complementary differences are
$$
D_\theta=\tfrac12\int|A_b/U_b-A_a/U_a|\,d\mu,\qquad
D_{\theta\omega}=\frac{\int_{B_h}\int |S_b-S_a|\,d\mu\,d\omega}{U_a}.
$$
We report both in percent. $D_\theta$ is total variation of the normalized angular distributions, so overall gain alone gives zero. $D_{\theta\omega}$ also responds to spectral reshaping and absolute intensity. The explicit on-axis test is useful because the solid-angle weight vanishes there.

## 4. Validation and thin-sample overlap

The archived vacuum run (`bench_vac2`, 12 µm, waist 2.5 µm) gives $T=1.000726$ and a spurious reflected fraction of $4.64\times10^{-5}$. This tests injection and free propagation. It is not a frequency-independent detection limit. For a 1 µm slab and a 5 µm waist, `print_tables.py` weights normal-incidence Airy powers with the reconstructed incident Gaussian spectrum on 0.50–0.74 eV using 65,536 FFT points. The Airy amplitudes use the continuum target permittivity from §3.2. The finite-beam simulations include angular spread and finite recording time.

| Linear benchmark | Airy $R$ | Computed $R$ | Airy $T$ | Computed $T$ |
|---|---:|---:|---:|---:|
| Constant $n=3.453$ | 0.62322 | 0.62203 | 0.37678 | 0.37799 |
| Model A | 0.60750 | 0.60642 | 0.36941 | 0.37043 |
| Model B | 0.57619 | 0.57514 | 0.34366 | 0.34455 |
| A, SBE enabled at $10^6$ V/m | 0.60751 | 0.60602 | 0.36940 | 0.37137 |

For the nonlinear **5 µm waist** series the following are cone-integrated band energies and the transmitted band centroid $\bar q_h=\int qS\,d\mu\,d\omega/U_h$ in the same band. The 1 µm A case is `nl_L1_strong`. The others are the `siA_w5` and `siB_w5` cases in `data/summary.json`.

| Model | $L$ (µm) | R H3 (J) | T H3 (J) | R H7 (J) | T H7 (J) | T $\bar q_3$ | T $\bar q_7$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| A | 0.05 | 4.10e−13 | 4.07e−13 | 7.56e−16 | 9.07e−16 | 3.003 | 7.031 |
| A | 1 | 7.12e−13 | 7.07e−12 | 6.60e−19 | 1.30e−15 | 3.014 | 7.109 |
| A | 5 | 1.50e−13 | 5.71e−12 | 3.52e−18 | 3.44e−15 | 3.096 | 7.297 |
| B | 1 | 2.87e−14 | 2.62e−12 | 2.92e−20 | 3.15e−17 | 3.001 | 6.997 |
| B | 5 | 4.79e−15 | 4.41e−13 | 2.61e−19 | 2.59e−18 | 3.101 | 7.191 |

The 50 nm A film gives nearly equal R and T H3 energies. The transmitted H3 and H7 centroids shift upward from 1 to 5 µm in both models, qualitatively consistent with the higher-frequency shift in [Hejazi et al., §3.4 and Fig. 6](https://arxiv.org/html/2608.20306v1). The large change of T H7 between A and B at 5 µm illustrates the importance of the background. [Figure 1](figures/fig1_benchmarks.png) shows the vacuum and linear tests. [Figure 3](figures/fig3_thickness_evolution.png) shows the thin-film band integrals, axial field and thickness dependence. These are **internal calculations**. The 5 µm waist and 2 µm wavelength coincide with that paper's Table 3. The field of 4.32 GV/m corresponds to a vacuum peak intensity of 2.48 TW/cm², compared with 1 TW/cm² in that table. The background, transverse geometry and angle integration also differ. The comparison does not establish agreement in absolute HHG yield.

## 5. What the shorter convergence tests establish

### 5.1 Static slab at 1 µm

Model A, $w_0=2.5$ µm. Each entry is $100|U_{\rm case}/U_{\rm reference}-1|$ in **percent**. Both columns of case names refer to `data/summary.json`. The grid runs start from `c1_sr2`. The stride comparisons use `c1_eps1e-3` so the field thresholds are fixed. The reference `c1_ref` instead has stride 1 and gating disabled.

| Change tested | Case | Reference | T H1 | T H3 | T H5 | T H7 | R H1 | R H3 | R H5 | R H7 |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Gating | `c1_eps1e-3` | `c1_ref` | 0.00025 | 0.00150 | 0.00043 | 0.00957 | 0.00011 | 0.0217 | 0.259 | 30.83 |
| Tighter gating | `c1_eps1e-4` | `c1_ref` | 0.00026 | 0.00138 | 0.00500 | 0.0132 | 0.00012 | 0.0161 | 0.122 | 8.00 |
| Stride 2 vs 1 | `c1_sr2` | `c1_eps1e-3` | 6.6e−7 | 0.00445 | 0.0187 | 0.0276 | 0.00019 | 0.0317 | 0.0882 | 10.03 |
| Stride 4 vs 1 | `c1_sr4` | `c1_eps1e-3` | 0.000092 | 0.0408 | 0.0536 | 0.449 | 0.00473 | 0.606 | 1.050 | 5.34 |
| $N_k$ 32 vs 64 | `c1_sr2` | `c1_Nk64` | 0.000024 | 0.000082 | 0.000081 | 0.00135 | 0.000017 | 0.00194 | 0.00040 | 0.148 |
| $M$ 12 vs 24 | `c1_sr2` | `c1_M24` | 1.7e−8 | 0.000045 | 0.00037 | 0.00040 | 4.2e−8 | 0.000031 | 0.00093 | 0.064 |
| $\Delta r$ 100 vs 50 nm | `c1_sr2` | `c1_dr50` | 0.0502 | 0.0343 | 0.0874 | 0.189 | 0.0264 | 0.170 | 0.516 | 13.15 |
| $\Delta z$ 20 vs 5 nm | `c1_dz20` | `c1_dz5` | 1.204 | 4.193 | 9.56 | 13.44 | 0.462 | 4.27 | 2.09 | 388.4 |
| $\Delta z$ 10 vs 5 nm | `c1_sr2` | `c1_dz5` | 0.224 | 0.937 | 1.983 | 2.912 | 0.0689 | 0.0914 | 1.823 | 28.35 |
| $\Delta t$ 21.98 vs 10 as | `c1_sr2` | `c1_dt10` | 0.158 | 0.622 | 1.526 | 2.237 | 0.0378 | 1.576 | 3.708 | 41.02 |
| $\Delta t$ 14 vs 10 as | `c1_dt14` | `c1_dt10` | 0.0395 | 0.157 | 0.383 | 0.692 | 0.00943 | 0.394 | 0.915 | 6.71 |
| $R_{\max}$ 10 vs 14 µm | `c1_sr2` | `c1_Rmax14` | 1.3e−5 | 1.7e−5 | 2.4e−5 | 0.00065 | 0.00027 | 0.00010 | 0.00314 | 1.84 |

The $\Delta z=20,10,5$ nm cases use $\Delta t=42.19,21.98,11.11$ as respectively under CFL control. The radial comparison also changes $\Delta t$ to 21.10 as and the stride-2 SBE interval to 100 nm. The fixed-grid time test shows a contribution comparable to the axial comparison. The differences should not be attributed to spatial truncation alone, or added as independent uncertainties.

Two angular diagnostics illustrate the scope. Relative to the 5 nm run, `c1_sr2` changes the transmitted H7 yield by +2.91%, $A_7(0)$ by +3.07% and its RMS angle by +0.012°. For reflected H7 the corresponding changes are +28.35%, +51.23% and +4.67°. Comparing `c1_sr2` with `c1_ref` changes the reflected H7 yield by 43.95% through gating and stride together. These checks do not test every angular bin.

At this thickness the **isolated change from stride 4 to 2** (`c1_sr4` to `c1_sr2` with all other settings fixed) changes transmitted H3 by +0.0363% in yield and −0.0551% on axis. For transmitted H7 those changes are +0.423% and −1.002%. This direct comparison sets the context for the much larger combined differences at 10 µm.

### 5.2 Static grid, moving window and return pass at 10 µm

The static comparison uses stride 2 and the same active-cell thresholds as the moving calculations. $R,T$ below are ratios of integrated Poynting flux to incident flux. H7 columns describe transmission only.

| Case | Stride | Forward / reverse shifts | $R$ | $T$ | $U_7$ (J) | $A_7(0)$ (J/sr) | Peak angle | RMS angle |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `conv_mw_ref_L10` | 2 | 0 / 0 | 0.37624 | 0.36925 | 5.26465e−18 | 2.65074e−17 | 6° | 11.327° |
| `conv_wmw_11.0` | 2 | 57 / 0 | 0.29841 | 0.36599 | 5.20564e−18 | 2.67039e−17 | 6° | 11.180° |
| `siA_w25_L10_fp` | 4 | 57 / 57 | 0.37548 | 0.36561 | 4.38231e−18 | 4.78516e−17 | 0° | 10.281° |

Signed differences in transmission from the static row are as follows.

| Moving case | Observable | H1 | H3 | H5 | H7 |
|---|---|---:|---:|---:|---:|
| Stride 2, no return | $U_h$ (%) | −0.883 | +0.002 | +0.058 | −1.121 |
| | $A_h(0)$ (%) | −0.937 | +1.601 | +3.902 | +0.741 |
| Stride 4, return | $U_h$ (%) | −0.964 | −3.293 | −3.902 | −16.760 |
| | $A_h(0)$ (%) | −0.940 | +1.213 | +13.195 | +80.522 |
| | $D_\theta$ (%) | 0.041 | 2.060 | 4.192 | 9.902 |
| | $D_{\theta\omega}$ (%) | 5.096 | 4.263 | 12.238 | 25.798 |

The echo calculation changes stride, window trajectory and record duration (25,485 steps versus 16,382 for the other two). This is a warning about the combined approximation. It does not isolate stride. In reflection the echo run changes the H7 band yield by only −0.57% yet gives $D_{\theta\omega}=17.62\%$ in that band. [Figure 5a](figures/fig5_review_diagnostics.png) shows the change in the H7 angular maximum. The archive provides full maps for the static and echo cases and scalar summaries for the stride-2 moving case. We leave unavailable profile differences blank in `data/ten_um.csv`.

## 6. Which thick-slab features are resolved?

### 6.1 Local spectral contrast

Figure 2 shows the computed spectra on a common absolute scale, including background.

![Figure 2. Angularly resolved reflection and transmission on the posted grids at 5, 20 and 50 µm.](figures/fig2_angular_spectra.png)

[Figure 5b](figures/fig5_review_diagnostics.png) marks the local maxima at 50 µm. For a reproducible check, form $I(q)=\int S_T(\theta,q\omega_0)\,d\mu$ and compare the largest value in the band with the largest value in the union of the two adjacent frequency intervals,
$$
C_h=\frac{\max_{|q-h|\le0.45} I(q)}
           {\max_{0.50\le |q-h|\le0.80} I(q)} .
$$
This is a local contrast diagnostic. It has no statistical noise model, and it cannot separate overlapping orders or assign the origin of an isolated feature. A distant floor at orders 11.5–12.5 does not test whether a line stands out from its immediate surroundings.

| Posted stride-4 map | H1 | H3 | H5 window | H7 window | H9 window |
|---|---:|---:|---:|---:|---:|
| 20 µm, $C_h$ | 3,705 | 4.245 | 0.395 | 0.424 | 0.639 |
| 50 µm, $C_h$ | 5,082 | 4.637 | 0.805 | 0.645 | 0.285 |

At 50 µm the H1 and H3 maxima are near $q=1.051$ and 3.260. Repeating the comparison with adjacent ranges $0.45<|q-h|\le0.80$ or $0.55\le|q-h|\le0.85$ gives $C_3=2.68$ or 8.58 and keeps $C_5,C_7,C_9$ below one. A maximum near a band edge can be the wing of a neighbouring feature. At 20 µm the maxima in the H5 and H7 bands lie at $q=5.446$ and 7.447, at the last retained bins. We therefore restrict the **thick-slab transmission discussion to H1 and H3** at both lengths. No interpretation of a feature near order 11 is attempted.

The extra 50 µm run with $\Delta z=40$ nm gives local contrasts of 4,565, 4.367, 0.608, 0.429 and 0.081 for the same odd orders. H5, H7 and H9 remain below their adjacent maxima. This agreement in peak identification is compatible with appreciable sensitivity of the H3 energy itself.

### 6.2 Posted spectra and sensitivity tests

The following values from the archived maps use the same $45^\circ$ collection cone as the comparisons. R is the prompt reflection. Invariance of the prompt signal with thickness is expected when the monitor exits before a return from the far surface. It cannot establish saturation of the full reflected signal.

| $L$ (µm) | Posted $R$ / $T$ | R H1 / H3 (J) | T H1 / H3 (J) | T $A_1(0)$ / $A_3(0)$ (J/sr) | T RMS H1 / H3 |
|---|---|---|---|---|---|
| 20 | 0.29840 / 0.25916 | 1.854e−9 / 9.35e−16 | 1.5751e−9 / 1.8479e−14 | 7.0429e−9 / 1.0280e−13 | 18.881° / 14.256° |
| 50 | 0.29840 / 0.07123 | 1.854e−9 / 9.35e−16 | 4.5082e−10 / 4.4531e−17 | 1.3052e−9 / 4.1697e−16 | 16.946° / 13.622° |

The archived total angular integral of transmission over the stored frequency range differs from the transmission-plane Poynting log by −2.15% at 20 µm and +1.89% at 50 µm. This is a consistency check with different apertures, time taper and discrete flux conventions. Agreement for total energy would be dominated by the driver and would provide little constraint on H3.

On the stored angular grid the transmission maxima of $A_1$ and $A_3$ lie at $0^\circ$ at 20 µm. At 50 µm the corresponding angles are $7^\circ$ and $0^\circ$. These are sampled maxima with a $1^\circ$ grid. [Figure 6](figures/fig6_thick_profiles.png) shows the normalized angular distributions. The on-axis value is reported separately because the solid-angle measure gives that bin zero weight. The underlying samples are in [profiles.csv](data/profiles.csv) and the absolute energies, peak positions and contrasts in [bands.csv](data/bands.csv).

**Propagation tests.** At 20 µm we test three axial steps at stride 4, and two strides at 20 nm. At 50 µm we test two axial steps at stride 4. There is no 50 µm stride test in these data. The additional calculations use the same Model A pulse, time step (21.980502 as), total recording time for each thickness, 11 µm window, radial mesh, gating, $N_k=32$ and $M=12$. The shifts are nominally 80 nm, i.e. eight rows at 10 nm, four at 20 nm and two at 40 nm, clipped at the final shift. The observation planes and facets remain grid aligned. The adaptive shift times can change with the fields.

At 40 nm the nominal 2.70 µm vacuum buffer beyond the slab rounds to 2.72 µm. The discrete incident energy changes by −0.0598% for 10→20 nm and −0.251% for 10→40 nm. The table uses absolute band energies. The last columns of `data/changes.csv` also give the changes after division by each run’s incident energy.

Each arrow points from the denominator case to the comparison case. $D_\theta$ measures the change of normalized angular shape and $D_{\theta\omega}$ is the relative absolute difference across the frequency–angle map (§3.4). The table compares transmission in the fixed bands, including any background.

| $L$ (µm) | Change | Band | $\Delta U$ (%) | $\Delta A(0)$ (%) | $\Delta\theta_{\rm rms}$ (°) | $D_\theta$ (%) | $D_{\theta\omega}$ (%) |
|---:|---|---|---:|---:|---:|---:|---:|
| 20 | 10→20 nm, stride 4 | H1 | +0.315 | −0.143 | +0.0368 | 0.145 | 0.636 |
| 20 | 10→20 nm, stride 4 | H3 | −2.37 | −3.51 | +0.06 | 0.369 | 3.47 |
| 20 | stride 4→2, 20 nm | H1 | +0.141 | +0.0203 | +0.021 | 0.062 | 0.18 |
| 20 | stride 4→2, 20 nm | H3 | +4.46 | +0.199 | +0.492 | 2.19 | 4.54 |
| 20 | 10→40 nm, stride 4 | H1 | +1.87 | −0.691 | +0.202 | 0.828 | 3.39 |
| 20 | 10→40 nm, stride 4 | H3 | −26.69 | −30.98 | +0.357 | 2.27 | 27.56 |
| 50 | 10→40 nm, stride 4 | H1 | +0.611 | −0.811 | +0.0964 | 0.503 | 2.92 |
| 50 | 10→40 nm, stride 4 | H3 | −28.36 | −28.06 | +0.357 | 2.39 | 28.60 |

At 20 µm on the 20 nm grid, the stride change raises H3 energy from 1.804×10⁻¹⁴ to 1.885×10⁻¹⁴ J. Its on-axis value changes by only +0.199%, while the RMS angle increases from 14.316° to 14.808°. The yield and profile respond differently to the change in sampling.

At 20 µm, coarsening from 10 to 40 nm lowers the H3 band energy from 1.848×10⁻¹⁴ to 1.355×10⁻¹⁴ J. The angular distribution changes less after normalization ($D_\theta=2.27\%$). Dividing the band energies by their respective incident energies changes the yield difference from −26.69% to −26.50%. The incident-energy change is too small to account for the H3 sensitivity.

At 50 µm the same coarsening changes the H3 energy from 4.453×10⁻¹⁷ to 3.190×10⁻¹⁷ J and the on-axis value from 4.170×10⁻¹⁶ to 3.000×10⁻¹⁶ J/sr. Its RMS angle increases from 13.622° to 13.979°. The sampled H1 and H3 peak angles stay at 7° and 0° respectively. A comparison of peak angles alone would miss the yield change.

An axial coarsening checks sensitivity to the spatial discretization. It provides no convergence rate or bound on the error at 10 nm. The finer radial sampling on the original axial mesh still needs testing. The recorded timings for these controls were obtained under shared load and are excluded from the cost comparison in §7.

**Scale of the axial discretization.** For a real sinusoid of wavenumber $k$, the ratio of the numerical to the exact interior $z$ derivative is
$$
\frac{2}{x}\left[\frac98\sin(x/2)-\frac1{24}\sin(3x/2)\right],\qquad x=k\Delta z .
$$
For this check only we choose $k=h\omega_0\,\mathrm{Re}(n_A(h\omega_0))/c$ using the linear target. The periods are 579.26 nm for H1 and 181.05 nm for H3. On the 10, 20 and 40 nm grids H3 has 18.10, 9.05 and 4.53 cells per period. The derivative changes by −0.00675%, −0.106% and −1.553%, respectively, relative to the analytic derivative. The H1 values are −0.000065%, −0.00104% and −0.0164%. This is a check of the interior stencil only (`print_tables.py`). It omits interface stencils, absorption, frequency shifts, phase accumulation and nonlinear generation. In particular, a 40 nm run is a large coarsening for H3. These percentages cannot be used as yield or angular error estimates.

### 6.3 Sensitivity of the numerical integrals

We also varied the integration rule **on the same stored spectra**. First we interpolated $S$ linearly to both endpoints $h\pm0.45$ and included the two small end intervals in the trapezoidal integrals. Separately, at fixed original frequency bins, we replaced the angular trapezoids by Simpson's rule up to $42^\circ$ and the $3/8$ rule for the final three intervals. The changes use the original integrals as denominators.

| Posted T map | Band | Endpoints, $\Delta U$ (%) | Endpoints, $\Delta A(0)$ (%) | Endpoints, $D_\theta$ (%) | Simpson, $\Delta U$ (%) | Simpson, $\Delta\theta_{\rm rms}$ (°) |
|---|---|---:|---:|---:|---:|---:|
| 20 µm | H1 | +0.00229 | +0.00144 | 0.00021 | +0.0743 | −0.0061 |
| 20 µm | H3 | +0.570 | +0.783 | 0.0826 | +0.0893 | −0.0063 |
| 50 µm | H1 | +0.00019 | +0.00019 | 0.00003 | +0.0475 | −0.0036 |
| 50 µm | H3 | +0.576 | +0.635 | 0.0743 | +0.2094 | −0.0144 |

H3 has significant weight near its upper band edge. Neither integration check can detect unresolved angular structure between samples, estimate finite-record leakage or bound propagation errors.

For the new controls we can also evaluate the Hankel integrals at new angles, using the same recorded transmitted fields. `check_angles.py` evaluates 91 angles from 0° to 45° over $0.05\le q\le3.9$, checks the shared integer-angle samples, and compares 0.5° with 1° sampling in H1 and H3. For the 20 µm, 40 nm case, the H1 and H3 yields rise by 0.054% and 0.063% on the finer angular grid. In H3 the normalized profile at 0.5° differs by 0.053% in total variation from the linearly interpolated 1° profile, each normalized on the finer grid. This comparison changes only the output angles. For the 50 µm, 40 nm case the corresponding yield changes are +0.035% and +0.117%, and the H3 profile difference is 0.218%. See `data/angle_check.csv`. The original stride-4 maps have no stored half-degree samples.

## 7. Cost and interpretation

[Figure 4](figures/fig4_scaling_and_convergence.png) shows the cost series and the 1 µm yield tests. The single-thread measurements below are from the original `data/summary.json`. The C timer includes initialization and stepping, stops before writing the plane files and excludes Python post-processing. The solver reports Linux peak resident memory in MiB. Timings depend on hardware and load.

| $L$ (µm) | Grid and stride | $M$ | Saved planes | Steps | Window / full axial cells | Wall (s) | SBE (s) | Peak MiB |
|---:|---|---:|---|---:|---:|---:|---:|---:|
| 1 | static, 1, ungated | 12 | yes | 11,466 | 650 / 650 | 116.52 | 63.94 | 205.95 |
| 2 | static, 1, ungated | 12 | no | 12,012 | 750 / 750 | 209.67 | 133.35 | 150.50 |
| 5 | static, 1, ungated | 16 | yes | 13,651 | 1050 / 1050 | 577.16 | 381.26 | 290.36 |
| 1 | static, 4 | 12 | no | 11,466 | 650 / 650 | 58.08 | 8.79 | 117.99 |
| 2 | static, 4 | 12 | no | 12,012 | 750 / 750 | 99.22 | 26.01 | 126.09 |
| 5 | static, 4 | 12 | no | 13,651 | 1050 / 1050 | 220.78 | 70.02 | 149.76 |
| 10 | static, 2 | 12 | yes | 16,382 | 1550 / 1550 | 539.29 | 229.45 | 301.45 |
| 10 | moving, 2 | 12 | yes | 16,382 | 1100 / 1550 | 413.15 | 173.16 | 249.00 |
| 10 | moving, 4, echo | 12 | yes | 25,485 | 1100 / 1550 | 518.54 | 141.05 | 265.25 |
| 20 | moving, 4 | 12 | yes | 21,846 | 1100 / 2550 | 489.24 | 152.88 | 240.11 |
| 50 | moving, 4 | 12 | yes | 38,235 | 1100 / 5550 | 992.90 | 357.58 | 242.99 |

With fixed transverse mesh, resolutions, number of material variables and number of traversals, both record length and the number of axial cells of a static slab grow linearly with $L$ up to additive constants. A static full sweep then has quadratic large-$L$ work. Keeping the field and microscopic state in a fixed-width window makes work per step bounded, including the cost of shifting arrays, and thus gives linear large-$L$ stepping work in this model. The window state has bounded size. Allocated time traces scale as $O(N_r N_{\rm rec})$ and the axial diagnostic as $O(N_{z,\rm global})$. The two measured peak memory values at 20 and 50 µm do not imply constant total storage. There is no measured 50 µm static baseline here.

Model A's effective absorption is part of the result. Even the continuum linear target gives an intensity attenuation coefficient $2\omega\,\mathrm{Im}(n)/c\simeq0.0332$ µm$^{-1}$ at 0.62 eV with constant $T_2$. Model B gives 0.121 µm$^{-1}$. Neither is an experimental calibration of deep-bulk Si. The radial flux diagnostic (`Rad_frac`, about 3.36% of incident energy at 50 µm) uses $r=7.8$ µm for the focused grid. The residual $1-R-T-\mathrm{Rad}$ can include material loss, fields left in the grid and unobserved radiation. The separate left-window loss diagnostic uses only one tangential field product and is not used to infer echo energy.

## 8. Reproduction and data guide

Use Python 3 with NumPy 2, SciPy and Matplotlib, and GCC for the optional field reruns. Run from the directory containing this folder, with the folder named `submission`. The scripts locate the saved data relative to themselves. A typical check from the compact data is

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 submission/run_sweep.py audit
python3 submission/print_tables.py
python3 submission/review_spectra.py --check
python3 submission/test_transform.py
python3 submission/check_angles.py
python3 submission/make_figures.py
```

`print_tables.py` recomputes the linear references and band comparisons from the archived summary. `review_spectra.py` reintegrates the maps in double precision, checks the two orders of integration and tests the principal-plane average. Across the eight original maps, both sides and odd bands through H9, the largest relative difference from the archived summaries is $3.66\times10^{-6}$ in $U_h$, $3.48\times10^{-6}$ in $A_h(0)$ and $4.05\times10^{-7}$ in RMS angle. This tests reading and integrating float32 data. It is separate from convergence of the field solution.

`run_sweep.py audit` checks the grid and duration against the case settings. In particular it matches the frequency and angle bins of all eight stored original maps. The old driver defaults for FFT padding and number of angles would have given different grids. The original plane traces were not part of the archive, so this audit does not independently recover the aperture or taper. We use the values in the submitted analysis code.

`test_transform.py` uses $e_x=\exp(-r^2/w^2)$ and $e_+=0.4(r/w)^2e_x$ times an integer number of optical cycles. With $b=(k_\perp w/2)^2$, their spatial transforms are $\pi w^2 e^{-b}$ and $0.4 b\pi w^2 e^{-b}$. The largest error in the principal-plane or mean spectrum, relative to the analytic on-axis value, falls from $1.67\times10^{-5}$ to $4.17\times10^{-6}$ as $\Delta r/w$ falls from 0.01 to 0.005. This tests the transform and its units.

[`data/README.md`](data/README.md) gives units and case names. `review_spectra.py --write` regenerates the CSVs. For a field rerun, the following commands compile the solver and store fresh results under `.tmp/pc1566` without changing published files.

```sh
python3 submission/compare_kernels.py
python3 submission/run_sweep.py list
python3 submission/run_sweep.py run revision
python3 submission/run_sweep.py compare revision
python3 submission/check_angles.py --extract --output .tmp/pc1566/fine
```

The `baselines` and `ten` groups reproduce the stride-4 and 10 µm controls. Individual case names also work. `run published` covers the archived cases and can take many hours. Use a fresh work directory with `--work` or specify `--force` after changing inputs. `--kernel scalar` keeps the original loops. The optional `--kernel row` groups the ADE updates by radius, caches sponge factors and vectorizes independent microscopic operations with SIMD, preserving the order of the current sum. Neither variant starts worker threads. `compare_kernels.py` compares the two implementations with floating-point contraction disabled on a short moving slab. It checks both temporal traces, the axial file and non-timing metadata. This is an implementation test, separate from a physical benchmark.

The `revision` group uses the saved controls listed in `data/review_runs.json`. The `direct` group requests stride 2 at 10 nm and stride 4 at 20 nm for both thicknesses. The `factorial` group also includes stride 2 at 20 nm. The separate `coarse` group uses a 40 nm axial step at stride 4. To compare freshly computed controls with the posted stride-4 spectra, use

```sh
python3 submission/run_sweep.py run direct
python3 submission/review_spectra.py --runs .tmp/pc1566/data --write
```

For the new controls the default build uses the row loops. The short comparison of the row and scalar builds gave byte-identical temporal and axial arrays over 2,844 steps with ten window shifts and a peak of 1,510 active nodes. This checks the implementation on a small grid. It does not check long-time sensitivity to compiler settings.

A second check uses the posted 20 µm, 10 nm, stride-4 settings. Run `python3 submission/check_prompt.py` to repeat the first 155 fs with the row implementation. After 7,052 steps the left edge of the moving window was at grid index 336, beyond the reflection monitor at 200. Since this case has no return pass, the solver records zeros there for the remainder. The script restores those zeros to the full record length of 21,846 samples before applying the taper and radial transform. The relative frequency–angle $L^1$ differences from the archived prompt reflection are $2.07\times10^{-6}$% for H1 and $2.23\times10^{-6}$% for H3. This tests reproduction of the prompt reflection, with no inference about transmission or late reflected light.
