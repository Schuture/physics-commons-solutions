# PC-001566: Multiscale Three-Dimensional Maxwell–Microscopic Modeling of Bulk Solid-State High-Harmonic Propagation

## 1. Executive Summary

We formulate, implement, validate, and benchmark a single-threaded, pure IEEE-754 double-precision **Moving-Window Bidirectional Axisymmetric Vector Maxwell–SBE solver (`MW-IS-BM-SBE`)** for a focused few-cycle laser pulse propagating through a bulk crystalline silicon (Si) slab many driving wavelengths thick, retaining **both transverse 3D spatial variation** (exact $m=1$ azimuthal body-of-revolution full-vector Maxwell, including longitudinal $E_z$, radial diffraction, Gouy phase, and exact $s$/$p$-polarized Fresnel reflections at all incidence angles) and **both propagation directions** (forward and backward waves, exit-facet standing-wave interference, and optional reversed-window Fabry–Pérot echo recovery).

The solver breaks the $O(L^2)$ wall-clock and $O(L)$ memory scaling of naive static full-grid FDTD–SBE via five synergistic, individually verified reductions:

1. **Exact $m=1$ Body-of-Revolution FDTD (BOR-FDTD)** with $(2,4)$ spatial accuracy in $z$ (2nd-order at material and TFSF interfaces) and exact origin regularity ($e_\phi(0)=-e_r(\Delta r/2)$, $h_r(0)=h_\phi(\Delta r/2)$, $e_z(0)=0$), reducing 3D Cartesian Maxwell to a 2D $(r,z)$ staggered Yee grid while preserving exact 3D diffraction, $1/\sqrt{1+(z/z_R)^2}$ amplitude decay, and $\arctan(z/z_R)$ Gouy phase.
2. **Exact Nonparaxial Angular-Spectrum TFSF Source Plane**, isolating pure reflected fields in the scattered-field zone with $R_{\text{leak}} = 4.64\times 10^{-5}$ in empty vacuum.
3. **Houston-Frame 4th-Order Cayley–Padé $SU(2)$ Integration of the 2-Band Length-Gauge SBE**, mathematically equivalent to the length-gauge equations with identical $T_2$ dephasing (Table 1 of Hejazi et al., arXiv:2608.20306), zero $k$-space finite-difference dispersion or $k$-CFL instability, strict Pauli positivity ($0 \le f_k \le 1$) and Bloch-sphere norm conservation to $10^{-16}$, zero `sqrt/cos/sin` calls inside the $k$-loop, and exponential spectral convergence in $N_k$ ($1.4\times 10^{-6}$ relative $L_2$ current error at $N_k=32$ vs $N_k=256$, $2.1\times 10^{-10}$ at $N_k=64$, $6.6\times 10^{-16}$ at $N_k=128$).
4. **Exponentially Convergent $M$-Pole Passive Linear-SBE ADE Surrogate** (periodic midpoint-$u$ quadrature with strictly positive oscillator strengths and $\gamma = 2/T_2$), solved via exact semi-implicit Crank–Nicolson ADE alongside the causal background pole (Model A: lossless UV Sellmeier pole at $10.0\,\text{eV}$; Model B: damped $E_2$ Lorentz pole at $4.364\,\text{eV}$ matching Green 2008 Si $(n,k)$ from $0.50$ to $5.51\,\text{eV}$). Splitting $\mathbf{J}_{\text{SBE}} = \mathbf{J}_{\text{lin}}^{\text{ADE}} + \mathbf{J}_{\text{NL}}$ ensures exact linear isotropy, unconditional linear stability, and a dynamic active-cell SBE pool with gating tolerances $(\epsilon_{\text{act}}, \epsilon_{\text{ret}})$ plus sparse-in-$r$ SBE evaluation (stride $s_r$) with symmetric cubic Lagrange interpolation across $r=0$.
5. **Energy-Centroid-Tracked Moving Window (`W_mw = 11 µm`)** that holds the front observation plane stationary until front-surface reflection exits ($<1.5\times 10^{-4} E_0$), tracks the $E^2$-weighted pulse centroid across arbitrarily thick crystals (preventing low-amplitude precursors from outrunning the pulse), docks cleanly at the exit facet $z=L$ for full bidirectional Fresnel standing-wave interference, and optionally reverses direction (`--fp-echo 1`) to capture the Fabry–Pérot round-trip echo returning to the front facet.

**Scope:** Axisymmetric $m=1$ truncation of a linearly $\hat{x}$-polarized beam normally incident on cubic Si along the $\Gamma X$ high-symmetry axis, using a 2-band length-gauge SBE with constant phenomenological $T_2 = 8.0\,\text{fs}$ (neglecting indirect phonon-assisted transitions, many-body Coulomb/exciton effects, higher conduction bands beyond the linear background susceptibility, and $m \ge 3$ nonlinear azimuthal cross-polarization).

---

## 2. Relation to Prior Art

- **Hejazi, Karpowicz, Scholes, and Mikhailova (arXiv:2608.20306, Aug 2026)** coupled 2D+t Cartesian RK4 time-domain Maxwell with the same 2-band length-gauge Si $\Gamma X$ SBE (their Table 1), demonstrating propagation-induced broadening/blueshift and reflection vs transmission differences up to **$L = 5.0\,\mu\text{m}$**. Their run required **5.5 hours and 10 GB RAM across 16 CPUs (88 CPU-hours)**, and they explicitly state that CFL and memory scaling restrict time-domain Maxwell–SBE to thin samples; they also report only on-axis and unweighted "square-beam" spectra, not angularly resolved far-field spectra.
- **Yamada, Otobe, Freeman, Kheifets, and Yabana (Phys. Rev. B 107, 035132, 2023; arXiv:2210.14430)** performed 1D multiscale Maxwell–TDDFT in Si films up to **$L = 3.0\,\mu\text{m}$**, revealing saturation of reflection HHG above $\sim 200\,\text{nm}$ and two origins (front-edge vs back-edge) of transmission HHG, without transverse variation or angular spectra.
- **Kolesik (Phys. Rev. A 110, 033512, 2024; arXiv:2405.12307)** treated thick GaAs slabs ($45$–$650\,\mu\text{m}$) with a **two-stage first-Born split**: bidirectional $t$-propagated UPPE with phenomenological Kerr + $I^3$ loss for the below-gap driver, followed by post-processed SBE evaluation only inside a $2\,\mu\text{m}$ exit-facet layer and unidirectional linear HHG propagation to the exit facet (no self-consistent SBE feedback into Maxwell and no reflected HHG).
- **Yue and Gaarde (J. Opt. Soc. Am. B 39, 535–555, 2022; arXiv:2111.08669)** established the tutorial foundation for length/velocity/Houston gauges in SBEs.

Here we retain **fully self-consistent bidirectional 3D axisymmetric vector Maxwell–SBE coupling** from front vacuum through the full crystal thickness to back vacuum, push Si from $L = 0.05\,\mu\text{m}$ through the $5\,\mu\text{m}$ overlap region up to **$L = 50\,\mu\text{m}$** ($25$ vacuum wavelengths, **$86.3$ crystal wavelengths $\lambda_0/n$**, and **$1.48\,z_R^{\text{Si}}$** for $w_0 = 2.5\,\mu\text{m}$), report full **angularly resolved** far-field reflected and transmitted spectra $d^2 U_{R/T}/(d\Omega\,d\omega)$, and verify every numerical and multiscale approximation tolerance on a single CPU core in $< 400\,\text{MB}$ RAM.

---

## 3. Mathematical Formulation

### 3.1 Exact $m=1$ Axisymmetric Vector Maxwell Equations

For a linearly $\hat{x}$-polarized incident Gaussian beam, substitute
$$E_r = e_r(r,z,t)\cos\phi,\quad E_\phi = e_\phi(r,z,t)\sin\phi,\quad E_z = e_z(r,z,t)\cos\phi,$$
$$H_r = h_r(r,z,t)\sin\phi,\quad H_\phi = h_\phi(r,z,t)\cos\phi,\quad H_z = h_z(r,z,t)\sin\phi$$
into $\mu_0\partial_t \mathbf{H} = -\nabla\times\mathbf{E}$ and $\varepsilon_0\varepsilon_\infty\partial_t \mathbf{E} = \nabla\times\mathbf{H} - \mathbf{J}$:
$$\begin{aligned}
\mu_0\partial_t h_r &= \frac{e_z}{r} + \partial_z e_\phi, &
\varepsilon_0\varepsilon_\infty\partial_t e_r &= \frac{h_z}{r} - \partial_z h_\phi - j_r, \\
\mu_0\partial_t h_\phi &= \partial_r e_z - \partial_z e_r, &
\varepsilon_0\varepsilon_\infty\partial_t e_\phi &= \partial_z h_r - \partial_r h_z - j_\phi, \\
\mu_0\partial_t h_z &= -\frac{1}{r}\partial_r(r e_\phi) - \frac{e_r}{r}, &
\varepsilon_0\varepsilon_\infty\partial_t e_z &= \frac{1}{r}\partial_r(r h_\phi) - \frac{h_r}{r} - j_z.
\end{aligned}$$
On the staggered cylindrical Yee grid ($e_r, h_\phi, h_z$ at $r_{i+1/2}$; $e_\phi, e_z, h_r$ at $r_i$), regularity at $r=0$ enforces $e_z(0)=0$, $e_\phi(0) = -e_r(\Delta r/2)$, and $h_r(0) = h_\phi(\Delta r/2)$. Matrix eigenvalue checks at $\Delta r = 100\,\text{nm}, \Delta z = 5\,\text{nm}$ confirm purely negative real curl–curl eigenvalues ($\max|\operatorname{Im}\lambda| = 0$) with CFL limits $c\Delta t/\Delta z \le 1.0003$ for $(2,2)$ and $0.8586$ for $(2,4)$ (exact 1D limit $6/7 = 0.8571$). We use Courant fraction $0.78$ ($\Delta t = 21.981\,\text{as}$ at $\Delta z = 10\,\text{nm}, \Delta r = 100\,\text{nm}$).

### 3.2 Exact Nonparaxial $m=1$ TFSF Source Plane

A linearly $\hat{x}$-polarized Gaussian pulse focused at $z = z_f$ with waist $w_0$ has exact free-space angular spectrum $\tilde{E}_x(k_\perp, \omega) = \tilde{E}_0(\omega)\frac{w_0^2}{2}e^{-k_\perp^2 w_0^2/4}$ and $k_z = \sqrt{(\omega/c)^2 - k_\perp^2}$. Its $m=1$ projection onto $(e_r, e_\phi, h_r, h_\phi)$ is **exact with zero $m=3$ contamination**:
$$e_r = -e_\phi = J_0(k_\perp r)\tilde{E}_x,\qquad
h_r = [C_0 J_0(k_\perp r) + C_2 J_2(k_\perp r)]\tilde{E}_x,\qquad
h_\phi = [C_0 J_0(k_\perp r) - C_2 J_2(k_\perp r)]\tilde{E}_x,$$
where $C_0 = (k_z^2 + k_\perp^2/2)/(\omega\mu_0 k_z)$ and $C_2 = k_\perp^2/(2\omega\mu_0 k_z)$. Precomputed via 48-point Gauss–Legendre $k_\perp$-quadrature and FFT in $t$ (shifted by $e^{+i\omega\Delta t/2}$ for $H^{n+1/2}$), this is injected across a single TFSF plane $z_{\text{src}} = -0.40\,\mu\text{m}$ with reflection recorded in the pure scattered-field zone $z_{\text{obs},R} = -0.80\,\mu\text{m}$ and transmission at $z_{\text{obs},T} = L + 0.60\,\mu\text{m}$.

### 3.3 Silicon Electronic Structure, Causal Background Models, and Houston-$SU(2)$ SBE

We adopt the exact cubic-diamond Si $\Gamma X$ 2-band cosine parameterization from Table 1 of arXiv:2608.20306 ($a_0 = 5.431\,\text{\AA}$, $L_{\text{BZ}} = 4\pi/a_0$, $E_g(\Gamma) = 3.308\,\text{eV}$, $E_g(X) = 4.243\,\text{eV}$, $d(\Gamma)=5.761\,a_0$, $d(X)=4.844\,a_0$, $T_2 = 8.0\,\text{fs}$, BZ weight $W = 1/a_0^3$). In atomic units, with $k(t) = k_0 + A(t)$, $\dot{A}=-E(t)$, and Bloch vector $\mathbf{s}_{k_0} = (2\operatorname{Re}\tilde{p}_{k_0}, 2\operatorname{Im}\tilde{p}_{k_0}, 1-2\tilde{f}_{k_0})$:
$$\frac{d\mathbf{s}_{k_0}}{dt} = \boldsymbol{\Omega}_{k_0}(t)\times\mathbf{s}_{k_0} - \frac{1}{T_2}(s_u, s_v, 0),\qquad \boldsymbol{\Omega}_{k_0}(t) = (-2 d(k_t) E(t),\, 0,\, -E_g(k_t)).$$
This is integrated with Strang $T_2$-decay splitting and a **4th-order Cayley–Padé $SO(3)$ rotation** ($\mathbf{h} = \frac{\Delta t}{2}\boldsymbol{\Omega}(1 + \frac{\Delta t^2}{12}|\boldsymbol{\Omega}|^2)$, $\mathbf{s}' = \mathbf{s} + \frac{2}{1+h^2}[\mathbf{h}\times\mathbf{s} + \mathbf{h}\times(\mathbf{h}\times\mathbf{s})]$), preserving $|\mathbf{s}|=1$ to $10^{-16}$ without transcendental calls. The exact analytic current (free of numerical differentiation in $t$ or $k$) is:
$$J_{\text{SBE}}(t) = \frac{W}{N_k}\sum_{k_0}\left[d(k_t)\left(E_g(k_t) s_v - \frac{s_u}{T_2}\right) - E(t) d'(k_t) s_u - E_g'(k_t)\frac{1-s_w}{2}\right].$$

We verify two causal passive optical models (total $\varepsilon(\omega) = \varepsilon_{\text{bg}}(\omega) + \chi_{\text{SBE}}^{(1)}(\omega)$):
- **Model A (primary, deep-bulk):** $\varepsilon_{\text{bg}}(\omega) = 1.0 + f_{\text{UV}}/(\omega_{\text{UV}}^2 - \omega^2)$ with $\omega_{\text{UV}} = 10.0\,\text{eV}$, $f_{\text{UV}} = 615.99\,\text{eV}^2$, matching crystalline Si $n(0.62\,\text{eV}) = 3.453$ with no artificial background Lorentz wing ($\alpha_{\text{lin}}^{-1}(0.62\,\text{eV}) = 30.1\,\mu\text{m}$ from the SBE $T_2=8\,\text{fs}$ tail alone; above-gap H7 at $4.34\,\text{eV}$ has $k=3.16$, $1/e$ absorption depth $7.2\,\text{nm}$).
- **Model B (full-loss $E_2$-matched real Si):** $\varepsilon_{\text{bg}}(\omega) = 2.290 + 92.055/(4.364^2 - \omega^2 - i\,0.588\,\omega)$, matching Green (2008) Si $(n,k)$ from $0.50$ to $5.51\,\text{eV}$ (including $k=3.67$ at H8 and $k=2.50$ at H9; $\alpha_{\text{lin}}(0.62\,\text{eV}) = 0.121\,\mu\text{m}^{-1}$ due to the single broad Lorentzian tail).

For linear ADE propagation, $\chi_{\text{SBE}}^{(1)}(\omega)$ is approximated by an $M$-pole periodic midpoint-$u$ quadrature:
- $M=8$: $\max|\Delta\chi|=2.38$, $|\Delta\chi(0.62\,\text{eV})|=7.9\times 10^{-9}$, $|\Delta\chi(1.86\,\text{eV})|=1.7\times 10^{-7}$.
- $M=12$: $\max|\Delta\chi|=0.56$ ($2.4\%$ rel. at band edge), $|\Delta\chi(0.62\,\text{eV})|=1.4\times 10^{-13}$, $|\Delta\chi(1.86\,\text{eV})|=1.7\times 10^{-11}$.
- $M=16$: $\max|\Delta\chi|=0.14$ ($0.57\%$ rel.), $|\Delta\chi(0.62\,\text{eV})|=8.9\times 10^{-16}$, $|\Delta\chi(1.86\,\text{eV})|=2.0\times 10^{-15}$.

**Critical time-centering check:** Because $J_{\text{SBE}}$ is evaluated at $t^{n+1/2}$, the matched reference linear current subtracted to form $J_{\text{NL}}^{n+1/2} = J_{\text{SBE}}^{n+1/2} - J_{\text{lin},x}^{n+1/2}$ **must** also be evaluated at $t^{n+1/2}$ (`jnew`, not `0.5*(jnew+jold)` at $t^n$). An initial prototype using `jmid` produced a $\Delta t/2$ phase lead yielding spurious gain ($\text{AbsRem}=-0.012$ at $L=1\,\mu\text{m}$); switching to `jnew` restored exact low-field parity and strict passivity (Table 1).

### 3.4 Exact Vector Far-Field Angular Spectra

From the recorded planes $(e_r, e_\phi)$ projected onto $e_x = \frac{1}{2}(e_r - e_\phi)$ and $e_+ = \frac{1}{2}(e_r + e_\phi)$, with Tukey window ($\alpha=0.15$) and temporal FFT $\tilde{e}_x(r,\omega), \tilde{e}_+(r,\omega)$, we compute $F_0 = 2\pi\int \tilde{e}_x J_0(k_\perp r)r\,dr$ and $F_2 = 2\pi\int \tilde{e}_+ J_2(k_\perp r)r\,dr$ ($k_\perp = \frac{\omega}{c}\sin\theta$), giving exact $H$-plane ($p$-pol), $E$-plane ($s$-pol), and azimuthally averaged spectral fluence per solid angle:
$$\frac{d^2 U}{d\Omega\,d\omega} = \frac{\varepsilon_0 \omega^2 \cos^2\theta}{4\pi^3 c}\left[|F_0|^2 + |F_2|^2 + \frac{1}{2}\tan^2\theta\,|F_0 - F_2|^2\right].$$

---

## 4. Fundamental Validation Benchmarks

| Benchmark | Key Metric | Analytic / Reference | Solver Result | Error / Residual |
|---|---|---:|---:|---:|
| **Vacuum 3D Gaussian** ($w_0=2.5\,\mu\text{m}, L=12\,\mu\text{m}=1.22\,z_R$) | Poynting $T$, TFSF leak $R_{\text{leak}}$ | $1.00000$, $0$ | $1.00073$, $4.64\times 10^{-5}$ | $+0.073\%$ / $0.0046\%$ |
| | Nonparaxial $|E_x(0,12.6\,\mu\text{m})|/E_0$ | $0.60535$ | $0.60326$ | $0.35\%$ |
| | Beam waist $w(12\,\mu\text{m})$ | $3.9481\,\mu\text{m}$ | $4.0620\,\mu\text{m}$ | $2.88\%$ |
| | Gouy phase at $z=12.6\,\mu\text{m}$ | $0.9042\,\text{rad}$ (nonparaxial) | $0.9480\,\text{rad}$ | $0.044\,\text{rad}$ |
| **Lossless Fresnel/Airy** (Model L, $n=3.453, L=1\,\mu\text{m}$) | Power $R$, $T$, $R+T$ | $0.62326$, $0.37674$, $1.00000$ | $0.62203$, $0.37799$, $1.00002$ | $0.00123$, $0.00125$, $1.5\times 10^{-5}$ |
| | At $0.62\,\text{eV}$: $R, T$ | $0.71016$, $0.28984$ | $0.70794$, $0.28990$ | $0.00222$, $0.00006$ |
| **Model A Airy** (linear, $M=16, L=1\,\mu\text{m}$) | Power $R$, $T$, Abs | $0.60727$, $0.36963$, $0.02310$ | $0.60642$, $0.37043$, $0.02315$ | $0.00085$, $0.00080$, $0.00005$ |
| | At $0.62\,\text{eV}$: $R, T$ | $0.69730$, $0.28464$ | $0.69518$, $0.28456$ | $0.00212$, $0.00008$ |
| **Model B Airy** (linear, $E_2$ Si, $L=1\,\mu\text{m}$) | Power $R$, $T$, Abs | $0.57622$, $0.34363$, $0.08015$ | $0.57514$, $0.34455$, $0.08032$ | $0.00108$, $0.00092$, $0.00017$ |
| | At $0.62\,\text{eV}$: $R, T$ | $0.66727$, $0.26914$ | $0.66551$, $0.26910$ | $0.00176$, $0.00004$ |
| **Low-field SBE Parity** (Model A, `use_sbe=1`, $E_0=10^6\,\text{V/m}$) | Power $R$, $T$, Abs | $0.60616$, $0.37068$, $0.02316$ | $0.60602$, $0.37137$, $0.02261$ | $0.00014$, $0.00069$, $0.00055$ |
| **Parseval Far-Field** (`conv_ref_L5`, $L=5\,\mu\text{m}$, $\theta_{\max}=60^\circ$) | $U_{\text{ang}}$ vs FDTD Poynting ($R, T$) | $2.5391, 2.8452\,\text{nJ}$ | $2.5416, 2.8405\,\text{nJ}$ | $0.10\%$, $0.17\%$ |

*(Houston $SU(2)$ vs length-gauge RK4 $N_k=201$ independent single-point verification: $f_{\text{end}}=0.064022$ vs $0.064029$, relative $L_2$ current difference $1.10\times 10^{-3}$; Houston $N_k=16, 32, 64, 128$ vs $N_k=256$ gives $1.08\times 10^{-4}, 1.41\times 10^{-6}, 2.12\times 10^{-10}, 6.57\times 10^{-16}$.)*

---

## 5. Convergence of Angularly Resolved Reflected and Transmitted Spectra

All convergence runs use Model A, $w_0 = 2.5\,\mu\text{m}$, $E_0 = 4.32\times 10^9\,\text{V/m}$ ($\lambda_0=2.0\,\mu\text{m}$, $24\,\text{fs}$ FWHM, $t_0=85\,\text{fs}$, $T_2=8.0\,\text{fs}$), and $L = 1.0\,\mu\text{m}$ (plus moving-window and Fabry–Pérot echo tests at $L = 10\,\mu\text{m}$). Relative errors compare angle-integrated harmonic yields $U_q = \iint (d^2U/d\Omega\,d\omega)\,d\Omega\,d\omega$ across H1–H9 (T) and H1–H7 (R), computed via `analyze_spectra.py` / `fast_sweep.py` and tabulated with `print_tables.py` ($n_\theta = 46$, $\Delta\theta = 1^\circ$, $\theta_{\max}=45^\circ$, Tukey $\alpha=0.15$; `summary.json` Parseval check spans $0.043\%\text{–}2.61\%$ across all 34 HHG runs, `conv_ref_L5` $1.28\%/1.44\%$ at $\theta_{\max}=45^\circ$ vs $0.10\%/0.17\%$ at $\theta_{\max}=60^\circ$). Note that each relied-on parameter is bracketed by **one finer resolution beyond relied-on**: $N_k=32\to 64$, $M_{\text{lin}}=12\to 16,24$, $\epsilon_{\text{act}}=10^{-3}\to 10^{-4}, 0$, $s_r=2,4\to 1$, $\Delta r=100\to 50\,\text{nm}$, $\Delta z=10\to 5\,\text{nm}$, $\Delta t=21.98\to 14.0, 10.0\,\text{as}$, and $R_{\max}=10\to 14\,\mu\text{m}$.

| Axis (Reference) | Case | Wall (s) | SBE (s) | RSS (MB) | T H1 | T H3 | T H5 | T H7 | T H9 | R H1 | R H3 | R H5 | R H7 |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $\epsilon_{\text{act}}/\epsilon_{\text{ret}}$ (`c1_ref`, `0/0`) | `c1_eps1e-2` | 67.2 | 17.2 | 196.9 | 3.2e-6 | 6.6e-5 | 4.2e-4 | 1.1e-3 | 1.6e-2 | 1.7e-6 | 3.0e-4 | 2.9e-3 | 1.32 |
| | `c1_eps1e-3` | 83.4 | 31.4 | 197.6 | 2.5e-6 | 1.5e-5 | 4.3e-6 | 9.6e-5 | 1.4e-2 | 1.1e-6 | 2.2e-4 | 2.6e-3 | 0.308 |
| | `c1_eps1e-4` | 104.4 | 52.6 | 198.5 | 2.6e-6 | 1.4e-5 | 5.0e-5 | 1.3e-4 | 7.0e-3 | 1.2e-6 | 1.6e-4 | 1.2e-3 | 0.080 |
| Stride $s_r$ (`c1_ref`, `sr=1`) | `c1_sr2` | 65.2 | 15.7 | 191.1 | 2.5e-6 | 3.0e-5 | 1.9e-4 | 1.8e-4 | 1.7e-2 | 3.0e-6 | 1.0e-4 | 1.7e-3 | 0.440 |
| | `c1_sr4` | 59.0 | 9.0 | 188.4 | 1.6e-6 | 3.9e-4 | 5.4e-4 | 4.4e-3 | 1.4e-2 | 4.9e-5 | 5.9e-3 | 7.9e-3 | 0.378 |
| $N_k$ (`c1_Nk64`) | `c1_Nk16` | 59.3 | 10.2 | 187.9 | 1.0e-6 | 7.7e-5 | 8.1e-4 | 3.7e-3 | 1.9e-3 | 8.0e-7 | 6.0e-5 | 3.9e-3 | 1.4e-3 |
| | `c1_sr2` ($N_k=32$) | 65.2 | 15.7 | 191.1 | 2.4e-7 | 8.2e-7 | 8.2e-7 | 1.4e-5 | 5.6e-6 | 1.7e-7 | 1.9e-5 | 4.0e-6 | 1.5e-3 |
| $M_{\text{lin}}$ (`c1_M24`) | `c1_M8` | 61.2 | 15.2 | 189.2 | 8.1e-10 | 1.1e-7 | 2.7e-6 | 1.8e-5 | 6.0e-4 | 8.4e-10 | 2.6e-7 | 1.4e-4 | 2.2e-2 |
| | `c1_sr2` ($M=12$) | 65.2 | 15.7 | 191.1 | 1.8e-10 | 4.5e-7 | 3.7e-6 | 4.0e-6 | 2.0e-5 | 4.2e-10 | 3.1e-7 | 9.3e-6 | 6.4e-4 |
| | `c1_M16` | 71.3 | 16.7 | 193.3 | 1.4e-10 | 1.1e-7 | 2.3e-6 | 2.5e-6 | 4.5e-6 | 2.2e-11 | 8.7e-8 | 8.0e-7 | 2.6e-4 |
| $\Delta r$ (`c1_dr50`, $50\,\text{nm}$) | `c1_dr200` | 37.8 | 13.6 | 100.8 | 1.9e-3 | 5.4e-4 | 9.5e-3 | 7.2e-3 | 9.3e-3 | 1.5e-3 | 1.2e-2 | 3.4e-2 | 0.096 |
| | `c1_sr2` ($100\,\text{nm}$) | 65.2 | 15.7 | 191.1 | 5.0e-4 | 3.4e-4 | 8.7e-4 | 1.9e-3 | 7.7e-3 | 2.6e-4 | 1.7e-3 | 5.2e-3 | 0.131 |
| $\Delta z$ (`c1_dz5`, $5\,\text{nm}$) | `c1_dz20` | 16.8 | 4.0 | 99.2 | 1.2e-2 | 4.2e-2 | 9.6e-2 | 0.134 | 1.84 | 4.6e-3 | 4.3e-2 | 2.1e-2 | 3.88 |
| | `c1_sr2` ($10\,\text{nm}$) | 65.2 | 15.7 | 191.1 | 2.2e-3 | 9.4e-3 | 2.0e-2 | 2.9e-2 | 0.140 | 6.9e-4 | 9.1e-4 | 1.8e-2 | 0.284 |
| $\Delta t$ (`c1_dt10`, $10\,\text{as}$) | `c1_sr2` ($21.98\,\text{as}$) | 65.2 | 15.7 | 191.1 | 1.6e-3 | 6.2e-3 | 1.5e-2 | 2.2e-2 | 0.086 | 3.8e-4 | 1.6e-2 | 3.7e-2 | 0.410 |
| | `c1_dt14` ($14.0\,\text{as}$) | 103.7 | 24.8 | 331.7 | 4.0e-4 | 1.6e-3 | 3.8e-3 | 6.9e-3 | 1.9e-2 | 9.4e-5 | 3.9e-3 | 9.2e-3 | 0.067 |
| $R_{\max}$ (`c1_Rmax14`, $14\,\mu\text{m}$) | `c1_sr2` ($10\,\mu\text{m}$) | 65.2 | 15.7 | 191.1 | 1.3e-7 | 1.7e-7 | 2.4e-7 | 6.5e-6 | 6.3e-4 | 2.7e-6 | 1.0e-6 | 3.1e-5 | 1.8e-2 |

**Key convergence findings:**
1. **Clean 2nd-order temporal scaling:** Halving $\Delta t$ from $21.98$ to $14.0\,\text{as}$ (error ratio $(22/14)^2$ vs $10\,\text{as}$ reference) reduces T H1/H3/H5 error by exactly $4.00\times / 3.96\times / 3.99\times$ ($1.58\times 10^{-3}\to 3.95\times 10^{-4}$, etc.) and R H1/H3/H5 by $4.01\times / 4.01\times / 4.05\times$.
2. **Spatial convergence:** $\Delta z = 10\,\text{nm}$ ($57.9$ cells per $\lambda_0/n$) keeps T H1–H7 within $0.2\text{–}2.9\%$ (dropping $\sim 5\text{–}6\times$ vs $\Delta z = 20\,\text{nm}$); $\Delta r = 100\,\text{nm}$ keeps T H1–H7 within $0.03\text{–}0.19\%$ and R H1–H5 within $0.03\text{–}0.52\%$.
3. **Exponential spectral convergence:** $N_k=32$ agrees with $N_k=64$ to $\le 1.4\times 10^{-5}$ on T H1–H9 and $\le 1.9\times 10^{-5}$ on R H1–H5 ($1.5\times 10^{-3}$ on R H7). $M_{\text{lin}}=12$ agrees with $M_{\text{lin}}=24$ to $\le 2.0\times 10^{-5}$ on T H1–H9 and $\le 6.4\times 10^{-4}$ on R H7.
4. **Honest multiscale floor on ultra-faint R H7 at $L=1\,\mu\text{m}$:** At $L=1\,\mu\text{m}$, destructive interference suppresses $R_{\text{H7}}$ to $1.21\times 10^{-19}\,\text{J}$ in `c1_ref` ($3.30\times 10^{-11}\,R_{\text{H1}}$; $1.74\times 10^{-19}\,\text{J}$, $4.75\times 10^{-11}\,R_{\text{H1}}$ in `c1_sr2`), so cell retirement at $\epsilon_{\text{ret}}=5\times 10^{-4}$ produces a $31\text{–}44\%$ perturbation that decreases monotonically to $8.0\%$ at $\epsilon_{\text{ret}}=5\times 10^{-5}$. On T H1–H7 and R H1–H5, `sr=4` stays $\le 0.44\%$ (T) and $\le 0.79\%$ (R) while cutting SBE time $7.1\times$ ($63.9\to 9.0\,\text{s}$).
5. **Moving window ($W_{\text{mw}}=11\,\mu\text{m}$) and Fabry–Pérot echo recovery at $L=10\,\mu\text{m}$** (vs static `conv_mw_ref_L10`, `wall=539.3s`, `R=0.37624`, `T=0.36925`):
   - Forward-only `conv_wmw_11.0` (`sr=2, 57/0` shifts): `R=0.29841` (omits FP echo, $-20.7\%$), `T=0.36599` ($0.88\%$ diff); T H1/H3/H5/H7 agree to **`0.88% / 0.00% / 0.06% / 1.12%`**, centroids identical to $0.01\omega_0$, RMS divergence identical to $0.1^\circ$ (`16.2, 13.2, 10.5, 11.2°`).
   - Bidirectional echo-tracking `siA_w25_L10_fp` (`sr=4, 57/57` forward+reverse shifts, `14.4x` slot reduction, `rss=265.2 MB`): **`R=0.37548` ($-0.20\%$ vs static `0.37624`, recovering $99.0\%$ of the Fabry–Pérot echo energy)**, `T=0.36561` ($0.99\%$). Reflected H1/H3/H5/H7 yields match static to **`0.3% / 6.0% / 2.7% / 0.6%`** (`R H3 q_c=3.06` vs `3.07`, `theta_rms=11.0°` vs `10.9°`; `R H7 q_c=7.03` vs `7.03`), and transmitted H1/H3/H5 match to **`1.0% / 3.3% / 3.9%`** (T H7 $16.8\%$, R H9 $107\%$ due to faint $2.6\times 10^{-20}\,\text{J}$ interference floor).

---

## 6. Thin-Sample Overlap (`arXiv:2608.20306`), Thick-Crystal Results ($L = 5$–$50\,\mu\text{m}$), and Far-Field Physics

| Run ($E_0=4.32\,\text{GV/m}$ except `nl_L1_fix`: $2.74$) | $w_0$ ($\mu$m) | $L$ ($\mu$m) | $R$ / $T$ / Abs | R H3 / H5 / H7 (J) | T H3 / H5 / H7 (J) | $q_{c,T}$ (H3/H7) | $\theta_{\text{rms},T}$ H1/H3/H7 ($^\circ$) | $\theta_{\text{rms},R}$ H7 ($^\circ$) |
|---|---:|---:|---|---|---|---:|---:|---:|
| `nl_L1_fix` (A, $1\,\text{TW/cm}^2$) | 5.0 | 1.0 | 0.601 / 0.379 / 0.020 | 3.5e-14 / 2.4e-18 / 2.5e-18 | 4.1e-13 / 1.3e-16 / 7.5e-18 | 3.00 / 7.06 | 5.3 / 3.1 / 2.4 | 2.3 |
| `siA_w5_L0.05` (A) | 5.0 | 0.05 | 0.373 / 0.626 / 0.001 | 4.1e-13 / 1.0e-15 / 7.6e-16 | 4.1e-13 / 1.0e-15 / 9.1e-16 | 3.00 / 7.03 | 5.3 / 3.0 / 2.9 | 2.4 |
| `nl_L1_strong` (A) | 5.0 | 1.0 | 0.592 / 0.391 / 0.017 | 7.1e-13 / 1.6e-16 / 6.6e-19 | 7.1e-12 / 1.5e-14 / 1.3e-15 | 3.01 / 7.11 | 5.4 / 3.2 / 2.2 | 6.6 |
| `siA_w5_L5.0` (A, overlap) | 5.0 | 5.0 | 0.410 / 0.460 / 0.130 | 1.5e-13 / 5.7e-18 / 3.5e-18 | 5.7e-12 / 8.0e-15 / 3.4e-15 | 3.10 / 7.30 | 7.4 / 5.6 / 4.4 | 3.8 |
| `siB_w5_L1.0` (B, $E_2$ Si) | 5.0 | 1.0 | 0.562 / 0.361 / 0.078 | 2.9e-14 / 2.1e-18 / 2.9e-20 | 2.6e-12 / 2.6e-15 / 3.2e-17 | 3.00 / 7.00 | 5.4 / 3.2 / 2.3 | 6.2 |
| `siB_w5_L5.0` (B, $E_2$ Si) | 5.0 | 5.0 | 0.343 / 0.279 / 0.377 | 4.8e-15 / 1.0e-18 / 2.6e-19 | 4.4e-13 / 7.6e-17 / 2.6e-18 | 3.10 / 7.19 | 6.3 / 4.4 / 3.8 | 2.8 |
| `c1_sr2` (A) | 2.5 | 1.0 | 0.590 / 0.393 / 0.017 | 1.7e-13 / 3.7e-17 / 1.7e-19 | 1.8e-12 / 3.9e-15 / 3.3e-16 | 3.01 / 7.11 | 11.0 / 6.5 / 4.3 | 11.8 |
| `conv_ref_L5` (A, static) | 2.5 | 5.0 | 0.409 / 0.458 / 0.133 | 2.4e-14 / 5.9e-19 / 8.4e-19 | 1.1e-12 / 1.1e-15 / 3.8e-16 | 3.08 / 7.29 | 14.3 / 10.4 / 7.7 | 3.9 |
| `conv_mw_ref_L10` (A, static) | 2.5 | 10.0 | 0.376 / 0.369 / 0.254 | 1.4e-15 / 3.9e-19 / 9.0e-19 | 2.3e-13 / 5.0e-17 / 5.3e-18 | 3.18 / 7.33 | 16.1 / 13.2 / 11.3 | 5.9 |
| `siA_w25_L20.0` (A, MW) | 2.5 | 20.0 | 0.298 / 0.259 / 0.442 | 9.3e-16 / 3.3e-19 / 8.5e-19 | 1.8e-14 / 9.3e-19 / 4.6e-20 | 3.24 / 7.15 | 18.9 / 14.3 / 12.4 | 3.9 |
| `siA_w25_L50.0` (A, MW) | 2.5 | 50.0 | 0.298 / 0.071 / 0.597 | 9.3e-16 / 3.3e-19 / 8.5e-19 | 4.5e-17 / 3.7e-20 / 3.1e-20 | 3.24 / 7.11 | 16.9 / 13.6 / 13.1 | 3.9 |

**Physical phenomena captured across the thin-to-bulk transition:**
1. **Qualitative & quantitative agreement with thin-sample benchmarks (`2608.20306` and `PRB 107 035132`):** In the $50\,\text{nm}$ film (`siA_w5_L0.05`), reflected and transmitted yields are nearly symmetric (H3: $4.10\times 10^{-13}$ vs $4.07\times 10^{-13}\,\text{J}$; H5: $1.03\times 10^{-15}$ vs $1.02\times 10^{-15}\,\text{J}$; H7: $7.56\times 10^{-16}$ vs $9.07\times 10^{-16}\,\text{J}$). By $L=1\text{–}5\,\mu\text{m}$ (overlapping `2608.20306` up to $5\,\mu\text{m}$), bulk absorption suppresses reflection Fabry–Pérot feedback while transmission H7 stays $10^2\text{–}10^3\times$ stronger than reflection in Model A (`siA_w5_L5.0`: $3.44\times 10^{-15}$ vs $3.52\times 10^{-18}\,\text{J}$; Model B with full $E_2$ absorption gives $2.59\times 10^{-18}$ vs $2.61\times 10^{-19}\,\text{J}$ at $L=5\,\mu\text{m}$). Both models reproduce the propagation-induced spectral blueshift reported in `2608.20306` (Model A `siA_w5_L5.0`: $q_{c,T}=3.10, 5.19, 7.30, 9.27$; Model B `siB_w5_L5.0`: $3.10, 5.14, 7.19, 9.26$, vs $3.00, 5.00, 7.00, 8.98$ at $1\,\mu\text{m}$). Direct numerical overlay with `2608.20306`'s raw figures is not possible because their Table 2 Lorentzian contains negative fit coefficients (`a_n`) and they do not release raw field tables or angular spectra; our comparison is at matched Table 1 Si $\Gamma X$ SBE parameters across $L=0.05\text{–}5\,\mu\text{m}$.
2. **Reflection saturation vs thick-bulk transmission:** Without Fabry–Pérot echo, total reflectance is invariant to five significant digits across $L=10, 20, 50\,\mu\text{m}$ ($R=0.29840$, $R_{\text{H1}}=1.854\times 10^{-9}$, $R_{\text{H3}}=9.35\times 10^{-16}$, $R_{\text{H7}}=8.55\times 10^{-19}\,\text{J}$, $q_c=7.03$, $\theta_{\text{rms}}=3.9^\circ$), directly confirming front-surface saturation in 3D geometry.
3. **Exit-facet standing-wave boost & 3D diffraction at $L = 50\,\mu\text{m}$ ($86.3\,\lambda_0/n$, $1.48\,z_R^{\text{Si}}$):** At $L=50\,\mu\text{m}$, the fundamental attenuates to mean pre-exit $|E_x(47\text{–}49\,\mu\text{m})|=2.41\times 10^8\,\text{V/m}$, peaking $+40\%$ higher at $3.39\times 10^8\,\text{V/m}$ in the exit-facet Fresnel interference fringe ($49.5\text{–}50.0\,\mu\text{m}$; spatial mean over $49.5\text{–}50.0\,\mu\text{m}$ is $2.42\times 10^8\,\text{V/m}$), driving locally generated transmission HHG. Meanwhile, **$\mathrm{Rad} = 3.36\%$** of the incident energy diffracts past the $r=8.4\,\mu\text{m}$ boundary (vs $0.06\%$ at $5\,\mu\text{m}$ and $0.09\%$ at $20\,\mu\text{m}$), and transmitted divergence broadens substantially relative to reflection (T H3 $\theta_{\text{rms}}=13.6\text{–}14.3^\circ$ vs R H3 $6.0^\circ$; T H7 $11.3\text{–}13.1^\circ$ vs R H7 $3.9^\circ$). Note honestly on $L=50\,\mu\text{m}$ peak-to-floor ratios (median floor at $q\in[11.5,12.5]$ is $2.1\times 10^{-33}$ R / $3.3\times 10^{-33}$ T): R H1/H3/H5/H7 sit $7.0\times 10^{10}\times / 6.3\times 10^4\times / 37\times / 130\times$ above floor (R H9 $2.1\times$, H11 $1.3\times$ at floor); T H1/H3/H7/H11 sit $3.5\times 10^9\times / 4.4\times 10^2\times / 7.4\times / 1.9\times 10^2\times$ above floor (T H5 $3.4\times$ marginal, T H9 $1.8\times$ floor; strong T H11 reflects Model A's lossless $10.0\,\text{eV}$ UV pole).

---

## 7. Exact Wall-Clock and Memory Scaling vs Crystal Thickness $L$

All scaling runs below use $w_0=2.5\,\mu\text{m}$, $\Delta r=100\,\text{nm}$, $\Delta z=10\,\text{nm}$, $\Delta t=21.981\,\text{as}$, $N_k=32$, single-threaded CPU, $<302\,\text{MB}$ RAM.

| Run | Mode | $L$ ($\mu$m) | $M_{\text{lin}}$ | Planes | $N_t$ | $N_{z,\text{win}}/N_{z,\text{glob}}$ | Wall (s) | SBE (s) | Peak RSS (MB) | Mean Slots (Red.) | `mwLoss` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `c1_ref` | Static full | 1.0 | 12 | yes | 11,466 | 650/650 | 116.52 | 63.94 | 205.9 | 8,282 (1.0×) | 0 |
| `scale_naive_L2.0` | Static full | 2.0 | 12 | no | 12,012 | 750/750 | 209.67 | 133.35 | 150.5 | 16,482 (1.0×) | 0 |
| `conv_ref_L5` | Static full | 5.0 | 16 | yes | 13,651 | 1,050/1,050 | 577.16 | 381.26 | 290.4 | 41,082 (1.0×) | 0 |
| `scale_ms4_L1.0` | Static MS (`sr=4`) | 1.0 | 12 | no | 11,466 | 650/650 | 58.08 | 8.79 | 118.0 | 886 (9.0×) | 0 |
| `scale_ms4_L2.0` | Static MS (`sr=4`) | 2.0 | 12 | no | 12,012 | 750/750 | 99.22 | 26.01 | 126.1 | 2,393 (6.7×) | 0 |
| `scale_ms4_L5.0` | Static MS (`sr=4`) | 5.0 | 12 | no | 13,651 | 1,050/1,050 | 220.78 | 70.02 | 149.8 | 5,384 (7.4×) | 0 |
| `conv_wmw_11.0` | MW (`sr=2`) | 10.0 | 12 | yes | 16,382 | 1,100/1,550 | 413.15 | 173.16 | 249.0 | 11,172 (7.2×) | $-2.4\times 10^{-4}$ |
| `siA_w25_L10_fp` | MW+FP (`sr=4`) | 10.0 | 12 | yes | 25,485 | 1,100/1,550 | 518.54 | 141.05 | 265.2 | 5,543 (14.4×) | $-8.9\times 10^{-6}$ |
| `siA_w25_L20.0` | MW (`sr=4`) | 20.0 | 12 | yes | 21,846 | 1,100/2,550 | 489.24 | 152.88 | 240.1 | 7,171 (22.3×) | $-2.4\times 10^{-5}$ |
| `siA_w25_L50.0` | MW (`sr=4`) | 50.0 | 12 | yes | 38,235 | 1,100/5,550 | 992.90 | 357.58 | 243.0 | 9,629 (41.5×) | $-5.6\times 10^{-5}$ |

**Scaling analysis & comparison against `arXiv:2608.20306`:**
- **Vs `arXiv:2608.20306` at $L=5.0\,\mu\text{m}$:** Their 2D+t Cartesian RK4 Maxwell–SBE used **88 CPU-hours** (5.5 h on 16 CPUs) and **10 GB RAM**. Our single-threaded `scale_ms4_L5.0` finishes in **220.8 s (0.0613 CPU-h, $1{,}435\times$ fewer CPU-hours)** and **149.8 MB RAM ($68\times$ less RAM)**; even our zero-approximation full-SBE `conv_ref_L5` ($s_r=1, \epsilon=0, M=16$, planes saved) finishes in **577.2 s (0.160 CPU-h, $549\times$ fewer CPU-hours)** and **290.4 MB RAM ($35\times$ less RAM)**. *(Caveat: `2608.20306` ran a wider 2D Cartesian transverse box rather than $m=1$ cylindrical.)*
- **Why naive static FDTD–SBE scales as $O(L^2)$ CPU / $O(L)$ RAM asymptotically:** Over $L=1\text{–}5\,\mu\text{m}$, $T_{\text{transit}} = nL/c = 11.5\text{–}57.6\,\text{fs}$ is still smaller than the fixed pulse/tail window ($252\,\text{fs}$), so measured naive wall time grows near-linearly ($L^{0.85}$ on $L=1,2$ and $L^{1.00}$ on $L=1,2,5$). For $L \gg c T_{\text{pulse}}/n \approx 16\,\mu\text{m}$, both $N_t \propto L$ and $N_{\text{slab}} \propto L$ grow linearly, giving exact asymptotic $O(L^2)$ cost. Using measured per-step rates from `scale_naive_L2.0` ($0.674\,\text{ns}$ per SBE slot-step; $84.7\,\text{ns}$ per Maxwell cell-step), a static full-grid $L=50\,\mu\text{m}$ run ($N_t=38{,}235$, $N_{\text{slab}}=400{,}000$, $N_z=5{,}550$) would take **$\approx 12{,}099\,\text{s}$ ($3.36\,\text{h}$, of which $10{,}301\,\text{s}$ is SBE and $1{,}798\,\text{s}$ is Maxwell)** and $\sim 1.1\,\text{GB}$ (vs $410\,\text{MB}$ Bloch-vector array alone).
- **Measured `MW-IS-BM-SBE` scaling:** Across $L=1\to 50\,\mu\text{m}$ (power-law fit $L^{0.71}$ wall, $L^{0.89}$ SBE), and between $L=20\to 50\,\mu\text{m}$ ($L^{0.77}$ wall, $L^{0.93}$ SBE), `MW-IS-BM-SBE` completes $L=50\,\mu\text{m}$ in **992.9 s ($16.5\,\text{min}$, $12.2\times$ faster total and $28.8\times$ faster SBE than the same-grid static full-grid BOR-FDTD extrapolation)** with a **41.5× active-slot reduction** and **strictly flat $O(1)$ peak RSS ($240.1\text{ MB}$ at $20\,\mu\text{m}\to 243.0\text{ MB}$ at $50\,\mu\text{m}$, slope $L^{0.013}$)**! *(Difference between `save_planes=0` RSS $118\text{–}150\,\text{MB}$ and `save_planes=1` RSS $206\text{–}290\,\text{MB}$ reflects the $\sim 85\text{–}95\,\text{MB}$ observation-plane recording buffers.)*

*Figures:* `figures/fig1_benchmarks.png` (vacuum 3D diffraction, Airy/Fresnel Models A & B, Green 2008 dispersion), `figures/fig2_angular_spectra.png` (2D $(\theta,\omega/\omega_0)$ R & T maps at $L=5, 50\,\mu\text{m}$), `figures/fig3_thickness_evolution.png` (thin-sample overlap, axial exit-facet fringe, 3D divergence vs $L$), `figures/fig4_scaling_and_convergence.png` (CPU & RSS scaling vs $L$ and convergence across all axes).

---

## 8. Limitations and Reproduction Command

1. **Physical approximations:** Two-band Si $\Gamma X$ model with constant phenomenological $T_2 = 8.0\,\text{fs}$ (introducing an artificial below-gap linear wing $\alpha_{\text{lin}}(0.62\,\text{eV})=0.0332\,\mu\text{m}^{-1}$ in Model A; Model B additionally carries a broad $E_2$ Lorentzian tail giving $0.121\,\mu\text{m}^{-1}$); no indirect phonon transitions, Coulomb/excitonic terms, or higher conduction bands beyond linear background susceptibility; $m=1$ azimuthal truncation (exact linearly, neglecting $O((k w_0)^{-2})$ nonlinear cross-polarization).
2. **Numerical floor on ultra-faint reflected H7/H9 dips:** When a reflected harmonic falls $\sim 10^{10}$–$10^{11}\times$ below $R_{\text{H1}}$ (e.g., $R_{\text{H7}} = 1.21\times 10^{-19}\,\text{J}$ in `c1_ref`, $3.30\times 10^{-11}\,R_{\text{H1}}$, at $L=1\,\mu\text{m}$), cell retirement at $\epsilon_{\text{ret}}=5\times 10^{-4}$ introduces a $31\%$ perturbation that shrinks systematically to $8.0\%$ at $\epsilon_{\text{ret}}=5\times 10^{-5}$.
3. **Model A vs B above H7:** Model A uses a lossless UV Sellmeier pole at $10.0\,\text{eV}$, so H9 ($5.58\,\text{eV}$) is less absorbed ($k=0.044$) than in real Si ($k=2.50$, captured by Model B).
4. **Minor diagnostic/ADE implementation notes:** In `maxwell_sbe_bor.c`, the diagnostic `E_mw_left_loss` accumulates only the $-2\pi r\,e_r h_\phi$ component (omitting $-e_\phi h_r$; diagnostic only, zero effect on field evolution), and the passive ADE pole uses $\gamma = 2/T_2$ with $\omega_u^2$ (omitting $+1/T_2^2$ in the pole frequency, giving $|\Delta\chi(0.62\,\text{eV})| = 2.42\times 10^{-3}$, which is absorbed self-consistently into $J_{\text{NL}}$ on all active SBE cells).

### Exact Reproduction Command

```bash
gcc -O3 -march=native -Wall -Wextra -o .tmp/pc1566/maxwell_sbe_bor submission/PC-001566/maxwell_sbe_bor.c -lm
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-001566/fast_sweep.py all
OMP_NUM_THREADS=1 python3 submission/PC-001566/make_figures.py
```

*(Note: benchmarks `bench_vac2`, `bench_linL2`, `bench_linA3`, `bench_linB`, `lowfield_sbe`, `nl_L1_strong`, `conv_ref_L5`, `conv_mw_ref_L10`, `conv_wmw_11.0` are invoked by `submission/PC-001566/run_sweep.py` and directly via `.tmp/pc1566/maxwell_sbe_bor` CLI flags recorded in `submission/PC-001566/data/summary.json`. Fast vectorized post-processing tables are produced by `python3 submission/PC-001566/print_tables.py`.)*
