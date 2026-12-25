# PC-003020: Measurable Differences Between Local Optical Force Laws in Dielectric Liquids

## Executive Summary

For a linear, isotropic, nonmagnetic ($\mu=\mu_0$, $\mathbf{M}=\mathbf{0}$), charge-free ($\rho_f=0,\mathbf{J}_f=\mathbf{0}$) compressible liquid with weak optical absorption and dispersion, we formulate the self-consistent coupled conservation law of momentum and energy across seven competing local optical force formulations: **Helmholtz with empirical electrostriction + Abraham (`H-emp`)**, **Helmholtz with Clausius–Mossotti / Lorentz–Lorenz local field + Abraham (`H-LL`)**, **Microscopic Ampère / Einstein–Laub / Chu-dipole (`MA/EL/Chu-d`)**, **bare Abraham (`A`)**, **bare Minkowski (`M`)**, **bare vacuum-form Lorentz (`Vac`)**, and **vacuum-form Lorentz + binding-energy and electrostrictive material stress (`Vac+Bind`)**, plus the **Gladstone–Dale (`GD`)** and **Böttcher/Onsager cavity (`Cav`, arXiv:2506.01993)** electrostriction closures.

Our main findings are:

1. **Exact gauge-equivalence vs. gauge-invariant separation (proved analytically, checked symbolically with SymPy and numerically to $4.39\times10^{-15}$ in FDTD):**
   - Any isotropic stress redefinition $\mathbf{T}\to\mathbf{T}-\psi\mathbf{I}$ accompanied by the matching fluid pressure redefinition $p_0\to\tilde p=p_0-\psi$ cancels identically in the observable mass density $\rho(\mathbf r,t)$, fluid velocity $\mathbf v(\mathbf r,t)$, and free-surface displacement $h(\mathbf r,t)$. Consequently, static normal-incidence free-surface bulging (e.g. Astrath et al. 2014, PMC4102109) cancels $\gamma_e\equiv\rho(\partial\varepsilon_r/\partial\rho)$ identically, yielding $P_{\rm rad}=\frac{2}{c}\frac{n-1}{n+1}I$ regardless of $\gamma_e$.
   - Conversely, holding the field-free equation of state $p_0(\rho,s)$ fixed (or coupling $\mathbf g_{\rm EM}$ to the kinetic mass flux $\rho\mathbf v$ in continuity $\partial_t\rho+\nabla\cdot(\rho\mathbf v)=0$) produces **three real, gauge-invariant, measurable differences** between the competing continuum local force laws (plus a fourth testable difference in an ad-hoc step-discontinuity interface-averaging prescription):
     1. **Electrostrictive bulk coupling $\gamma_e$** (radial acoustic wave amplitude & Brillouin coupling): `H-emp` uses empirical $\gamma_e^S=\rho(\partial\varepsilon_r/\partial\rho)_S=2n\rho c_s^2(\partial n/\partial p)_S$; `H-LL` uses $(n^2-1)(n^2+2)/3$; `MA/EL/Chu-d` use $n^2-1$ (omitting the local-field factor); bare `A` and `M` give zero bulk electrostriction.
     2. **Anisotropic $C=2$ quadrupole force and vorticity in bare `Vac`**: $\mathbf f_{\rm vac}=-(\nabla\cdot\mathbf P)\mathbf E+\partial_t\mathbf P\times\mathbf B=\frac{1}{2}\varepsilon_0(\varepsilon_r-1)\nabla|\mathbf E|^2-(\mathbf P\cdot\nabla)\mathbf E+\mathbf f_{\rm Ab}$ in homogeneous bulk (nonzero curl; for a linearly $x$-polarized Gaussian beam, it pushes purely perpendicular to polarization, halving the $C=0$ axis peak to $0.500\times$ `MA/EL` and creating a giant $C=2$ acoustic wave with $|C_2/C_0|=6.81$ at $r=100\,\mu$m, $t=70$ ns in water). Restoring the material binding-energy + electrostrictive stress converts `Vac` identically into `H-emp` (`Vac+Bind` $\equiv$ `H-emp`).
     3. **Dynamic Abraham force $\frac{nn_g-1}{c^2}\partial_t(\mathbf E\times\mathbf H)$** (ultrashort longitudinal pulses, $\tau\lesssim 1$ ps): In water at 532 nm ($\tau=100$ fs, $F_{\rm inc}=1$ J/cm$^2$), omitting the Abraham force (`M + H-emp`) **flips the sign** of the co-propagating mass density wave from compression ($\delta\rho_{\rm co}=+1.023\times10^{-9}$ kg/m$^3$) to rarefaction ($-1.232\times10^{-9}$ kg/m$^3$). First-order optical dispersion ($n^2-1\to nn_g-1$) enhances the Abraham contribution in water at 532 nm by $+3.67\%$.
     - *Separate prescription test (oblique $p$-polarized interface averaging, `PMC12662082`):* The arithmetic average $\langle E_z^2\rangle$ (`f_MA^(p)`) of `arXiv:2304.06784` Eq. (21) / `PMC12662082` Eq. (4) differs from the geometric average $E_{z,i}E_{z,t}$ (`f_lit^(p)`) by $7.63$ nm at $\theta_i=66^\circ$ for a 5 W, $w_0=50\,\mu$m air–water beam (with proper cycle-averaged intensity; §3.4). Crucially, exact integration of the continuum `MA/EL` force across any smooth transition layer obeying Gauss's law gives the **geometric mean `f_lit^(p)` identically**, so this tests an ad-hoc step-discontinuity averaging choice rather than a difference between continuum `MA/EL` and `Helmholtz`.

2. **Resolution of the local-field dispute against opened primary data (IAPWS R9-97 & Waxler–Weir 1963) and audit of Astrath et al. (2022–2024):**
   - For **water**, the true empirical $\gamma_e^{\rm emp}$ (`0.8719` adiabatic at 25°C, 532 nm; `0.8790` at 4°C, 532 nm from IAPWS R9-97; `0.8525 ± 0.0139` isothermal at 24.8°C, 587.6 nm from Waxler & Weir 1963) lies **nearly midway** between `MA/EL` ($n^2-1$: **$-10.0\%$ to $-10.6\%$** low) and `H-LL` ($(n^2-1)(n^2+2)/3$: **$+12.8\%$ to $+14.7\%$** high).
   - For **nonpolar liquids** (Waxler & Weir 1963 Tables 1–2, 587.562 nm, 24.80–54.34°C, isothermal quasi-static density derivatives), **`MA/EL` ($n^2-1$) fails by $-22.0\%$ to $-23.9\%$**, and the cavity/Böttcher formula (arXiv:2506.01993) fails by **$-13.2\%$ to $-15.3\%$**, while **`H-LL` is only $+4.3\%$ to $+9.3\%$ above empirical** (`CCl4`: $\gamma_e^{\rm emp}=1.448\pm0.011$ at 24.8°C vs. `MA` $1.126$, `H-LL` $1.548$; `Benzene`: $1.613\pm0.016$ vs. `MA` $1.246$, `H-LL` $1.763$). Thus **neither** local-field-free `MA/EL` **nor** exact constant-polarizability `H-LL` matches all tested liquids; **among the tested closures, only the thermodynamically self-consistent empirical closure `H-emp`** ($\gamma_e^S=\rho(\partial\varepsilon_r/\partial\rho)_S$, not a zero-parameter microscopic model) matches every measured liquid while satisfying thermodynamic reciprocity ($\partial n/\partial p = \kappa_S \gamma_e^S/(2n)$). Local-field enhancement is genuinely required in dense nonpolar liquids (and predicted to be even larger for liquid $\text{CS}_2$ at 1550 nm where $n=1.5885$ gives `LL/MA = 1.508`).
   - **Audit of Astrath et al. (2023, `PMC9826844`)**: Combining (i) their Table A.1 $\partial n/\partial p$ values (`1.40e-10` vs. IAPWS `1.445e-10 Pa^-1` at 25°C; `1.68e-10` vs. `1.608e-10 Pa^-1` at 4°C), (ii) air–quartz–water vs. air–water Fresnel transmission (`t_agw^2/t_aw^2 = 0.9836`, incoherent `T_agw/T_aw = 0.9836`), (iii) 532 vs. 632.8 nm dispersion, and (iv) `c_s = 1496.7` vs. `1481 m/s`, the **exact self-consistent `H-emp` PIL trough-to-peak amplitude** exceeds Astrath's plotted `MA` prediction by **$+5.3\%$ at 4°C** (`1.0529×`, proxy `1.0530×`) and **$+14.3\%$ at 25°C** (`1.1426×`, proxy `1.1318×`). Because the far-field PIL signal scales with excitation waist as $S_{\rm t2p}\propto w_e^{-1.564}$ (not $F_0\propto w_e^{-4}$), matching Astrath's `MA` curve via $w_e$ alone requires **$-3.31\%$ in $w_e$ at 4°C** (local-slope $-3.23\%$) and **$-8.62\%$ in $w_e$ at 25°C** (local-slope $-8.17\%$), whereas `H-LL` exceeds `MA` by $+18.8\%$ (4°C) and $+28.0\%$ (25°C) in amplitude proxy. Because the reported `<1%` uncertainty reflects only shot-to-shot statistical standard error of the mean (not systematic $w_e$, $E_p$, thermal, or $\partial n/\partial p$ calibration error), 4°C water alone cannot definitively rule out `H-emp` in favor of `MA`, while 25°C mixes electrostriction with a ~16% thermal wave—and we identify **nonpolar liquids ($\text{CCl}_4$, benzene, $\text{CS}_2$)** as decisive discriminators (`H-emp` exceeds `MA` by $+28\%\text{ to }+31\%$ in $\text{CCl}_4$/benzene, i.e. `MA` is $22\%\text{–}24\%$ below `H-emp`, and in $\text{CS}_2$ `H-LL` exceeds `MA` by $+50.8\%$). Note that we could not open the Nature SI PDF of Astrath et al. (2024, `PMC10920765`; HTTP 503), so we do not make quantitative claims about the six organic-liquid fits in that SI.

3. **Analytical bound check on Anghinoni et al. (2025, `arXiv:2506.09964v1` / `10.1103/9lfj-vc1n`):**
   - For the proposed 100 fs, 1 mJ, $w_0=100\,\mu$m pulse in fused silica ($L=1$ mm, $F_{\rm inc}=6.37$ J/cm$^2$, $Z=\rho c_L=1.287\times10^7$ Pa$\cdot$s/m), exact 1D momentum conservation bounds the maximum surface displacement from **100% single-pass photon-momentum transfer** at $u_{\max}=F_{\rm inc}/(cZ)=16.51$ pm (**$33.01$ pm** even for 100% reflection). The Abraham–Minkowski surface pressure gives $u_{\rm surf}=6.10$ pm, while the **exact traveling bipolar bulk Abraham force** ($\int f_{\rm Ab}\,dt=0$) produces only $u_{\rm free,Ab}=0.346$ fm (and co-moving layer shift $u_{\rm MDW}=0.189$ fm at $\gamma_e=1.00$, or $0.157$ fm at typical $\gamma_{12}=n^4 p_{12}=1.203$)—nearly five orders of magnitude below the `50 pm` reported in `arXiv:2506.09964v1` (whose Eq. (9) omits the $-nz/c$ pulse-retardation coordinate inside the Gaussian envelope, whose Eq. (10)/(3) Abraham term omits a factor of $n$, and whose stated `0.5 TW/cm^2` is ~`72–102×` below $F_{\rm inc}/(\tau\sqrt{\pi})$–$F_{\rm inc}/(\tau\sqrt{\pi/2})$).

---

## 1. Self-Consistent Continuum Conservation Law and Force-Law Classification

Consider a linear, isotropic, nonmagnetic ($\mu=\mu_0$, $\mathbf M=0$), charge-free ($\rho_f=0$, $\mathbf J_f=0$) compressible liquid with $\mathbf D=\varepsilon_0\varepsilon_r\mathbf E$, $\mathbf P=\varepsilon_0(\varepsilon_r-1)\mathbf E$, $\mathbf B=\mu_0\mathbf H$, and refractive index $n=\sqrt{\varepsilon_r}$. We use the sign convention

$$\mathbf f_X = \nabla\cdot\mathbf T_X - \partial_t\mathbf g_X, \qquad P_X = -(\partial_t u_X + \nabla\cdot\mathbf S_X),$$

with divergence on the second index, $(\nabla\cdot\mathbf T)_i = \partial_j T_{ij}$, and total conservation law

$$\partial_t(\mathbf g_{\rm mech}+\mathbf g_X) + \nabla\cdot(\mathbf\Pi_{\rm mech}-\mathbf T_X) = \mathbf 0.$$

From the Helmholtz free energy density $f(\rho,T,\mathbf E)=f_0(\rho,T)-\frac{1}{2}\varepsilon_0\varepsilon_r(\rho,T)|\mathbf E|^2$ (equivalently internal energy $u(\rho,s,\mathbf D)=u_0(\rho,s)+|\mathbf D|^2/(2\varepsilon_0\varepsilon_r)$ for fast acoustic motions), virtual work yields the unique static total stress tensor in an isotropic fluid (matching Eq. (51) of Schulte Westhoff `2611.38225` specialized to a liquid):

$$\sigma_{ij}^{\rm tot} = -p_0(\rho,s)\,\delta_{ij} + T_{ij}^{\rm M} + \frac{1}{2}\varepsilon_0\gamma_e|\mathbf E|^2\delta_{ij}, \qquad \gamma_e \equiv \rho\left(\frac{\partial\varepsilon_r}{\partial\rho}\right)_{s\text{ or }T},$$

where $p_0(\rho,s)$ is the **field-free thermodynamic pressure** at the actual local $(\rho,s)$ and

$$T_{ij}^{\rm M} = E_i D_j + H_i B_j - \frac{1}{2}(\mathbf E\cdot\mathbf D + \mathbf H\cdot\mathbf B)\delta_{ij}$$

is the Minkowski stress (symmetric for isotropic nonmagnetic liquids, so $\mathbf T_{\rm A}=\mathbf T_{\rm M}$). Using Maxwell's equations, $\nabla\cdot\mathbf T_{\rm M} - \partial_t(\mathbf D\times\mathbf B) = -\frac{1}{2}\varepsilon_0|\mathbf E|^2\nabla\varepsilon_r$, giving the exact momentum equation coupled to mass continuity $\partial_t\rho+\nabla\cdot(\rho\mathbf v)=0$:

$$\rho\frac{D\mathbf v}{Dt} = -\nabla p_0(\rho,s) + \mathbf f_{\rm H+Ab}, \qquad \mathbf f_{\rm H+Ab} = -\frac{1}{2}\varepsilon_0|\mathbf E|^2\nabla\varepsilon_r + \frac{1}{2}\varepsilon_0\nabla(\gamma_e|\mathbf E|^2) + \frac{n^2-1}{c^2}\partial_t(\mathbf E\times\mathbf H).$$

### Table 1: Exact Comparison of Competing Local Formulations (Linear, Isotropic, Nonmagnetic, Nondispersive Liquid)

| Formulation | $\mathbf g_X$ | $\mathbf T_X - \mathbf T_{\rm vac}$ | Bulk force $\mathbf f_X$ ($\nabla\varepsilon_r=0$) | Difference $\mathbf f_X - \mathbf f_{\rm H+Ab}$ | Power $P_X$ |
|---|---|---|---|---|---|
| `H-emp` (= `Vac+Bind`) | $\mathbf E\times\mathbf H/c^2$ | $\mathbf E\otimes\mathbf P - \frac{1}{2}\mathbf E\cdot\mathbf P\,\mathbf I + \frac{1}{2}\varepsilon_0\gamma_e^{\rm emp}E^2\mathbf I$ | $\frac{1}{2}\varepsilon_0\gamma_e^{\rm emp}\nabla E^2 + \mathbf f_{\rm Ab}$ | $0$ | $\mathbf f_{\rm vac}\cdot\mathbf V_i + \mathbf f_{{\rm L},e}\cdot\mathbf W$ |
| `H-LL` | $\mathbf E\times\mathbf H/c^2$ | same with $\gamma_e^{\rm LL}=\frac{(n^2-1)(n^2+2)}{3}$ | $\frac{1}{2}\varepsilon_0\gamma_e^{\rm LL}\nabla E^2 + \mathbf f_{\rm Ab}$ | $\frac{1}{2}\varepsilon_0(\gamma_e^{\rm LL}-\gamma_e^{\rm emp})\nabla E^2$ | same with $\gamma_e^{\rm LL}$ |
| `MA` = `EL` = `Chu-d` | $\mathbf E\times\mathbf H/c^2$ | $\mathbf E\otimes\mathbf P$ (EL/MA) | $\frac{1}{2}\varepsilon_0(n^2-1)\nabla E^2 + \mathbf f_{\rm Ab}$ | $\frac{1}{2}\varepsilon_0(n^2-1-\gamma_e^{\rm emp})\nabla E^2$ | $P_{\rm vac}-\partial_t(\frac{1}{2}\mathbf E\cdot\mathbf P)$ |
| `A` (bare) | $\mathbf E\times\mathbf H/c^2$ | $\mathbf E\otimes\mathbf P - \frac{1}{2}\mathbf E\cdot\mathbf P\,\mathbf I$ | $\mathbf f_{\rm Ab}$ | $-\frac{1}{2}\varepsilon_0\gamma_e^{\rm emp}\nabla E^2$ | $\frac{1}{2}(\mathbf E\cdot\partial_t\mathbf P-\mathbf P\cdot\partial_t\mathbf E)$ |
| `M` (bare) | $\mathbf D\times\mathbf B$ | $\mathbf E\otimes\mathbf P - \frac{1}{2}\mathbf E\cdot\mathbf P\,\mathbf I$ | $\mathbf 0$ | $-\frac{1}{2}\varepsilon_0\gamma_e^{\rm emp}\nabla E^2 - \mathbf f_{\rm Ab}$ | $\frac{1}{2}(\mathbf E\cdot\partial_t\mathbf P-\mathbf P\cdot\partial_t\mathbf E)$ |
| `Vac` = `Chu-c` (bare) | $\varepsilon_0\mathbf E\times\mathbf B$ | $\mathbf 0$ | $\frac{1}{2}\varepsilon_0(n^2-1)\nabla E^2 - (\mathbf P\cdot\nabla)\mathbf E + \mathbf f_{\rm Ab}$ | $-(\mathbf P\cdot\nabla)\mathbf E + \frac{1}{2}\varepsilon_0(n^2-1-\gamma_e^{\rm emp})\nabla E^2$ | $\mathbf E\cdot\partial_t\mathbf P$ |

Here $\mathbf f_{\rm Ab} \equiv \frac{n^2-1}{c^2}\partial_t(\mathbf E\times\mathbf H) = \partial_t(\mathbf P\times\mathbf B)$, while in the schematic `H-emp`/`H-LL` power decomposition (following `2611.38225` two-species notation), $\mathbf V_i$ is the ionic/bulk matter velocity, $\mathbf W=\mathbf V_e-\mathbf V_i$ is the bound-electron velocity relative to the ions, and $\mathbf f_{{\rm L},e}$ is the macroscopic Lorentz force density on bound electrons (so $\mathbf f_{{\rm L},e}\cdot\mathbf W$ accounts for recoverable binding-energy storage and heat). In linear, isotropic, nonmagnetic, nondispersive media, `MA`, `EL`, and dipolar Chu (`Chu-d`) are **algebraically identical point by point**, and bare `Vac` equals bound-charge Chu (`Chu-c`). All **16** symbolic tensor/force/power/surface/smooth-layer/lossy-power identities pass identically in `verify_identities_and_eos.py` (`SymPy`), and an independent 3D numerical check on a 3-wave exact Maxwell superposition confirms every identity to $\le 7.7\times10^{-11}$ (finite-difference floor for $h=10^{-6}$).

**Important non-obvious correction on bare `Vac` in optical bulk:** For static fields ($\mathbf B=0$), $\mathbf f_{\rm vac}^{(E)}=-(\nabla\cdot\mathbf P)\mathbf E=\mathbf 0$ in a homogeneous liquid. At *optical* frequencies, however, $\partial_t\mathbf B\neq 0$, so $\partial_t\mathbf P\times\mathbf B = \mathbf f_{\rm Ab} - \mathbf P\times\partial_t\mathbf B = \mathbf f_{\rm Ab} + \frac{1}{2}\varepsilon_0(n^2-1)\nabla|\mathbf E|^2 - (\mathbf P\cdot\nabla)\mathbf E \neq \mathbf f_{\rm Ab}$ (verified numerically: $\|\mathbf f_{\rm vac}-\mathbf f_{\rm Ab}\|=0.199$ while $\|\mathbf f_{\rm vac}-[\frac{1}{2}\varepsilon_0(n^2-1)\nabla E^2-(\mathbf P\cdot\nabla)\mathbf E+\mathbf f_{\rm Ab}]\|=7.7\times10^{-11}$). Thus bare `Vac` carries an anisotropic $C=2$ dipole-gradient remainder and nonzero curl ($\nabla\times\mathbf f_{\rm vac}\neq 0$) until paired with the binding-energy stress $\frac{1}{2}(\mathbf E\otimes\mathbf P+\mathbf P\otimes\mathbf E)-\frac{1}{2}(\mathbf E\cdot\mathbf P)\mathbf I+\frac{1}{2}\varepsilon_0\gamma_e^{\rm emp}E^2\mathbf I$, which recovers `H-emp` identically.

### Theorem 1 (Gauge Equivalence vs. Measurable Differences)
1. **Pure gauge (unobservable):** Shifting $\mathbf T_X\to\mathbf T_X-\psi\mathbf I$ and simultaneously shifting the mechanical pressure variable $p_0\to\tilde p=p_0-\psi$ leaves the acoustic system for $(\delta\rho,\mathbf v)$ invariant identically:
   $$\nabla^2\tilde p - c_s^{-2}\partial_t^2\tilde p = \nabla\cdot(\mathbf f_X-\nabla\psi) + c_s^{-2}\partial_t^2\psi \iff \nabla^2 p_0 - c_s^{-2}\partial_t^2 p_0 = \nabla\cdot\mathbf f_X.$$
   Numerically, comparing `A + material electrostriction` ($\tilde p$ shifted by $\psi=\frac{1}{2}\varepsilon_0\gamma_e^{\rm emp}|\mathbf E|^2$, peak shift $|\tilde p - p_0|/p_{\max}=1.958$) against `H-emp` gives $\max|p_{\rm phys}-p_{\rm H-emp}|/p_{\max}=4.39\times10^{-15}$ (machine precision).
2. **Static normal-incidence surface cancellation:** At an air–liquid interface ($z=0$) with tangential field $E_\parallel$ and static bulk equilibrium $p_0=p_{\rm amb}+\frac{1}{2}\varepsilon_0\gamma_e E_\parallel^2$, the total normal stress jump is $\sigma_{zz}^{\rm air}-\sigma_{zz}^{\rm liq}=\frac{1}{2}\varepsilon_0(\varepsilon_r-1)E_\parallel^2=\frac{2}{c}\frac{n-1}{n+1}I$. The coefficient $\gamma_e$ cancels identically (confirmed symbolically). Hence normal-incidence equilibrium surface-bulging experiments (e.g. `PMC4102109`) cannot distinguish `H-emp`, `H-LL`, `MA/EL`, `A`, or `M`.
3. **Thermodynamic self-consistency (Maxwell relation):** The **same** material constant $\gamma_e^S=\rho(\partial\varepsilon_r/\partial\rho)_S$ that governs the bulk electrostrictive force $\mathbf f_{\rm es}=\frac{1}{2}\varepsilon_0\nabla(\gamma_e^S|\mathbf E|^2)$ also fixes the adiabatic piezo-optic readout coefficient:
   $$\left(\frac{\partial n}{\partial p}\right)_S = \frac{\kappa_S}{2n}\gamma_e^S = \frac{\gamma_e^S}{2n\rho_0 c_s^2}.$$
   Assigning $\gamma_e^{\rm MA}=n^2-1$ to the force while using empirical $(\partial n/\partial p)_S$ in the readout violates thermodynamic reciprocity unless an extra non-conservative optical dissipation mechanism is postulated (as in Partanen et al. 2023, `arXiv:2211.08040`, where the microscopic mechanism is explicitly left unspecified).
4. **Weak dispersion and weak absorption:** For a quasi-monochromatic pulse of carrier frequency $\omega_0$, real permittivity $\varepsilon_r'(\omega_0,\rho)$, group index $n_g=n+\omega_0\partial n/\partial\omega$, and small absorption coefficient $\alpha_e$, the cycle-averaged bulk force becomes (using $\langle|\mathbf E|^2\rangle=\frac{1}{2}|\tilde{\mathbf E}|^2$)
   $$\langle\mathbf f\rangle = \frac{1}{2}\varepsilon_0\nabla\!\left[\gamma_e^S(\omega_0)\langle|\mathbf E|^2\rangle\right] + \frac{nn_g-1}{c^2}\partial_t\langle\mathbf E\times\mathbf H\rangle + \frac{n\alpha_e}{c}I\,\hat{\mathbf z},$$
   coupled to the heating source $\alpha_e I$ in the thermal/acoustic equations. For water at 532 nm ($\alpha_e=0.045$ m$^{-1}$), the absorption radiation-pressure force $n\alpha_e I/c=2.0\times10^{-10}I$ N/m$^3$ is $\sim10^5\times$ weaker than the radial electrostrictive force ($2.7\times10^{-5}I$ N/m$^3$ for $w_e=100\,\mu$m), while the thermal expansion wave $-\frac{\beta\alpha_e}{c_p}\partial_t I$ is $\sim16\%$ (`16.3%`) of the electrostrictive wave peak at 25°C and suppressed to $<0.1\%$ at true 4.00°C (`0.30%` relative to `H-emp` / `0.34%` relative to `MA` using Table A.1's $\beta=5\times10^{-6}$ K$^{-1}$).

5. **Nonlinear and lossy power-work test (at rest):** For a rigid body at rest ($\mathbf v_H=0$), `M` and `A` yield $P_M=P_A=\frac{1}{2}(\mathbf E\cdot\partial_t\mathbf P-\mathbf P\cdot\partial_t\mathbf E)$, which is nonzero both for lossless nonlinear response ($P=\alpha_{\rm nl}E^3$) and for lossy linear response (cycle average $\frac{1}{2}\omega\varepsilon_0(\varepsilon_r-1)E_0^2\sin\phi = q_{\rm th}$), despite zero work of their force on a stationary body, confirming Schulte Westhoff (`2611.38225`).

---

## 2. Quantitative Comparison Against Opened Primary Experimental Data

We compare candidate electrostriction couplings $\gamma_e$ against **only primary reference data that we directly downloaded and read**:
- **IAPWS R9-97** (official 1997 release, `R9-97.pdf`, Eq. (1), Table 1): refractive index of liquid water to $1.5\times10^{-5}$ (5–60°C, 0.40–0.70 $\mu$m, ambient) and $2\times10^{-4}$ (up to 150 MPa).
- **Waxler & Weir (1963)**, *J. Res. Natl. Bur. Stand. A* **67A**(2), 163–171 (`waxler1963.pdf`, Tables 1–3, visually read from high-resolution scan; $\lambda=587.562$ nm He line, pressures up to 1128 bar, reported reproducibility $\pm1\times10^{-4}$, $\sigma_n=5\times10^{-5}$, $\sigma_v=5\times10^{-5}$ cm$^3$/g). Quadratic fits of $n^2$ vs. $\ln(\rho/\rho_0)$ give RMS index residuals of $(2.0\text{–}6.5)\times10^{-5}$, confirming clean transcription and fit fidelity.

### Table 2: Empirical $\gamma_e$ vs. Local Force Models (Opened Primary Sources)

| Liquid, $T$, $\lambda$ (source) | $n_0$ | $\gamma_e^{\rm emp}$ | `MA/EL` ($n^2-1$) | `H-LL` ($\frac{(n^2-1)(n^2+2)}{3}$) | `GD` ($2n(n-1)$) | `Cav` (`2506.01993`) |
|---|---|---|---|---|---|---|
| Water, 25.0°C, 532 nm (IAPWS, $S$) | 1.33489 | **0.8719** | 0.7819 (**−10.3%**) | 0.9857 (**+13.1%**) | 0.8941 (+2.5%) | 0.8651 (−0.8%) |
| Water, 25.0°C, 632.8 nm (IAPWS, $S$) | 1.33162 | **0.8593** | 0.7732 (**−10.0%**) | 0.9725 (**+13.2%**) | 0.8832 (+2.8%) | 0.8552 (−0.5%) |
| Water, 4.0°C, 532 nm (IAPWS, $S$) | 1.33633 | **0.8790** | 0.7858 (**−10.6%**) | 0.9916 (**+12.8%**) | 0.8989 (+2.3%) | 0.8695 (−1.1%) |
| Water, 24.80°C, 587.6 nm (W&W, $T$) | 1.33293 | **0.8525 ± 0.0139** | 0.7767 (**−8.9%**) | 0.9778 (**+14.7%**) | 0.8875 (+4.1%) | 0.8592 (+0.8%) |
| Water, 34.50°C, 587.6 nm (W&W, $T$) | 1.33177 | **0.8593 ± 0.0143** | 0.7736 (**−10.0%**) | 0.9731 (**+13.2%**) | 0.8837 (+2.8%) | 0.8557 (−0.4%) |
| Water, 54.34°C, 587.6 nm (W&W, $T$) | 1.32866 | **0.8450 ± 0.0142** | 0.7653 (**−9.4%**) | 0.9606 (**+13.7%**) | 0.8734 (+3.4%) | 0.8463 (+0.2%) |
| **CCl$_4$**, 24.80°C, 587.6 nm (W&W, $T$) | 1.45791 | **1.4484 ± 0.0106** | 1.1255 (**−22.3%**) | 1.5478 (**+6.9%**) | 1.3352 (−7.8%) | 1.2517 (**−13.6%**) |
| **CCl$_4$**, 34.50°C, 587.6 nm (W&W, $T$) | 1.45197 | **1.4557 ± 0.0098** | 1.1082 (**−23.9%**) | 1.5176 (**+4.3%**) | 1.3125 (−9.8%) | 1.2324 (**−15.3%**) |
| **CCl$_4$**, 54.34°C, 587.6 nm (W&W, $T$) | 1.44067 | **1.3888 ± 0.0090** | 1.0755 (**−22.6%**) | 1.4611 (**+5.2%**) | 1.2697 (−8.6%) | 1.1958 (**−13.9%**) |
| **Benzene**, 24.80°C, 587.6 nm (W&W, $T$) | 1.49859 | **1.6133 ± 0.0161** | 1.2458 (**−22.8%**) | 1.7631 (**+9.3%**) | 1.4944 (−7.4%) | 1.3858 (**−14.1%**) |
| **Benzene**, 34.50°C, 587.6 nm (W&W, $T$) | 1.49221 | **1.5873 ± 0.0093** | 1.2267 (**−22.7%**) | 1.7283 (**+8.9%**) | 1.4690 (−7.5%) | 1.3645 (**−14.0%**) |
| **Benzene**, 54.34°C, 587.6 nm (W&W, $T$) | 1.47910 | **1.5223 ± 0.0081** | 1.1877 (**−22.0%**) | 1.6580 (**+8.9%**) | 1.4173 (−6.9%) | 1.3212 (**−13.2%**) |
| *CS$_2$, 1550 nm (parametric, `2603.25472`)* | *1.5885* | *not in opened src* | *1.5233* | *2.2968 (1.508× MA)* | *1.8697* | *1.6923* |

*(14 state points are stored in `identities_and_eos.json`: 5 IAPWS R9-97 + 9 Waxler & Weir 1963; 12 empirical rows are tabulated above, omitting the redundant IAPWS water 24.8°C 587.6 nm cross-check and 4.0°C 632.8 nm probe line for brevity. At 24.8°C, 587.6 nm: W&W $\gamma_e^T=0.8525\pm0.0139$ agrees within $1.0\sigma$ with IAPWS $\gamma_e^T=0.8668$. Isothermal vs. adiabatic difference in water at 25°C is only $0.28\%$ ($\gamma_e^T=0.8744$ vs. $\gamma_e^S=0.8719$) and $0\%$ at 4°C. Waxler & Weir 1963 test isothermal quasi-static density derivatives, i.e., optical-frequency $\gamma_e$ absent non-conservative local-field suppression. Note: the cavity formula `Cav` from van Duivenbode et al. `arXiv:2506.01993` is the $a\to\infty$ limit of Böttcher's equation already tested in Waxler & Weir 1963 Eq. (3) p. 170; it matches polar water within 1% accidentally while failing by $-14\%$ on nonpolar $\text{CCl}_4$ and benzene!)*

![Electrostriction coupling vs. primary data](figures/fig1_gamma_e_vs_experiments.png)

### Audit of Astrath et al. (2022–2024) Optical PIL Experiments (`PMC9021243`, `PMC9826844`, `PMC10920765`)

In `PMC9021243` (2022, water) and `PMC9826844` (2023, water at 4°C and 25°C), the electrostrictive PIL signal amplitude proxy scales as $S_{\rm ESW}\propto \gamma_e^{\rm force}\,(\partial n/\partial p)_{\rm probe}\,t_{\rm interface}^2$. Comparing Table A.1 of `PMC9826844` against self-consistent IAPWS R9-97 + air–quartz–water Fresnel transmission ($n_g=1.458$, coherent $t_{\rm agw}^2/t_{\rm aw}^2=0.9836$ at 25°C / $0.9838$ at 4°C, matching incoherent power ratio $T_{\rm agw}/T_{\rm aw}=0.9836$ / $0.9838$) and computing the **exact far-field PIL trough-to-peak signal** (`simulate_coupled_acoustics.py`, including $c_s=1496.7$ vs. $1481$ m/s):

- **Water 25°C** (532 nm pump, 632.8 nm probe): Table A.1 uses $\partial n/\partial p=1.40\times10^{-10}$ Pa$^{-1}$ (vs. IAPWS adiabatic $1.4446\times10^{-10}$ Pa$^{-1}$, $+3.2\%$). The self-consistent `H-emp` amplitude proxy is **$1.1318\times$** Astrath's `MA` prediction (`H-LL`: **$1.2795\times$**), and the **exact `PIL_t2p` ratio** (including $c_s$) is **$1.1426\times$** (`+14.3%`). Because in the broad-beam regime ($\tau_p\ll w_e/c_s$) peak pressure scales as $p_{\rm es}^{\max}\propto E_p c_s / w_e^3$ (local log-slope `-2.894` at 9 ns, `-3.002` at 1 ns) and the far-field PIL trough-to-peak signal probed by $w_p=269\,\mu$m has local log-slope **`-1.564`** wrt $w_e$ (`+0.945` wrt $c_s$), reproducing self-consistent `H-emp` ($w_e=100\,\mu$m) with Astrath's `MA` curve via $w_e$ alone requires **`w_e = 91.38 um` (`-8.62%` exact root; `-8.17%` from local log-slope)**.
- **Water 4°C**: Table A.1 uses $\partial n/\partial p=1.68\times10^{-10}$ Pa$^{-1}$ (vs. IAPWS $1.6075\times10^{-10}$ Pa$^{-1}$, $-4.3\%$). Self-consistent `H-emp` gives **$1.0530\times$** in amplitude proxy (`H-LL`: **$1.1880\times$**) and **$1.0529\times$** (`+5.3%`) in exact `PIL_t2p`—equivalent to **`w_e = 96.69 um` (`-3.31%` exact root; `-3.23%` from local log-slope `-1.567`)**.
- Thus at 4°C (pure ESW), the `+5.3%` gap remains well within plausible combined systematic uncertainty ($w_e$, $E_p$, cuvette reflections, $\partial n/\partial p$), whereas at 25°C the `+14.3%` gap would require a larger combined systematic shift (though 25°C also contains a `16.3%` thermal wave whose subtraction adds model dependence).
- Note also two minor algebraic discrepancies found while checking `PMC9826844` Eq. (10): (i) `i c_s alpha [chi(-i c_s alpha) - chi(i c_s alpha)]` has the opposite sign for compression (we use $+2\,\mathrm{Im}[\chi(-ic_s\alpha)]$, giving positive on-axis compression verified by FDTD), and (ii) the $-h(0)\sin(\omega t)/\omega$ boundary term in `g_TEW` is absent when solving the first-order system with $p(0)=0, v(0)=0$ and causal source $I(t)H(t)$ (differing by $\sim1.3\%$ at 25 ns). Our cross-check using Table A.1 gives $p_{\rm th,max}(25^\circ\text{C})=650.33$ Pa and $p_{\rm th,max}(4^\circ\text{C})=11.56$ Pa (ratio `56.3`, vs. `588 Pa` and `10.4 Pa`, ratio `56.5`, reported in `PMC9826844` Fig. 3b,e — an unexplained constant factor of `1.106` relative to our exact Hankel and FDTD solutions, while our instantaneous-deposition ceiling is `784.3 Pa`).
- In `PMC9021243`, Astrath et al. compared `MA` ($\gamma_e=0.782$) only against `H-LL` ($0.986$, $+26\%$ higher) and never against `H-emp` ($0.872$, $+11.5\%$ above `MA`). Moreover, the reported `<1%` uncertainty is the statistical standard error of the mean across $\ge15$ runs, omitting systematic $E_p$, $w_e$ ($\sim1.6\times$ amplification in PIL trough-to-peak, $\sim2.9\times$ in peak pressure), and $\partial n/\partial p$ calibration error. Thus **water PIL does not refute `H-emp`**, and decisively testing `MA/EL` vs. `H-emp` vs. `H-LL` requires **high-index nonpolar liquids** such as $\text{CCl}_4$, benzene, or $\text{CS}_2$.

---

## 3. Coupled EM–Acoustic Simulations and Analytical Cross-Checks

### 3.1 Benchmark A: Cylindrical Acoustic + Thermal + PIL Response (9 ns Gaussian Pulse)

Parameters follow `PMC9826844` ($E_p=2.0$ mJ, $w_e=100\,\mu$m, $\tau=9$ ns, $\xi=20$ ns, $\lambda_e=532$ nm, $\lambda_p=632.8$ nm, $w_p=269\,\mu$m, $V=5.1$, $L=5$ mm; pure electrostriction $A_e=0$ for $\text{CCl}_4$ and benzene using Waxler & Weir 1963 isothermal sound speed $c_T=(\rho\kappa_T)^{-1/2}$).

| Liquid | `H-emp` $p_{\rm es}^{\max}$ (Pa) | `H-LL` $p_{\rm es}^{\max}$ (Pa) | `MA/EL` $p_{\rm es}^{\max}$ (Pa) | `GD` $p_{\rm es}^{\max}$ (Pa) | `Cav` $p_{\rm es}^{\max}$ (Pa) | Bare `A`/`M` $p_{\rm es}^{\max}$ |
|---|---|---|---|---|---|---|
| Water 25°C | **3996.69** (PIL t2p: 3.130%) | 4518.33 (3.521%) | 3584.28 (2.823%) | 4098.37 | 3965.57 | 0.00 |
| Water 4°C | **3842.47** (PIL t2p: 3.244%) | 4334.69 (3.659%) | 3434.96 (2.900%) | 3929.44 | 3800.79 | 0.00 |
| $\text{CCl}_4$ 24.8°C | **3355.07** | 3585.32 | 2607.11 | 3092.82 | 2899.50 | 0.00 |
| Benzene 24.8°C | **4893.78** | 5348.18 | 3778.92 | 4533.00 | 4203.53 | 0.00 |

![Pressure profiles and PIL signals](figures/fig2_pil_and_pressure_profiles.png)

**Cylindrical FDTD vs. exact Hankel-transform Green's function convergence table (Water 25°C, `H-emp`):**

| Grid | $N_r$ | $R_{\max}$ (mm) | $\Delta r$ ($\mu$m) | $\Delta t$ (ns) | CFL | $p_{\rm axis}^{\max}$ (Pa) | Rel. $L_\infty$ vs. Hankel | Rel. $L_2$ vs. Hankel |
|---|---|---|---|---|---|---|---|---|
| `coarse` | 100 | 1.2 | 12.0 | 2.00 | 0.249 | 4319.09 | $1.271\times10^{-2}$ | $2.857\times10^{-2}$ |
| `medium` | 200 | 1.2 | 6.0 | 1.00 | 0.249 | 4346.59 | $3.134\times10^{-3}$ | $7.067\times10^{-3}$ |
| `relied` | 400 | 1.2 | 3.0 | 0.50 | 0.249 | 4352.12 | $7.868\times10^{-4}$ | $1.749\times10^{-3}$ |
| **`finer`** | **800** | **1.6** | **2.0** | **0.25** | **0.187** | **4353.00** | **$3.621\times10^{-4}$** | **$8.104\times10^{-4}$** |
| `domain_chk` | 400 | 1.8 | 4.5 | 0.50 | 0.166 | 4349.40 | $1.840\times10^{-3}$ | $4.142\times10^{-3}$ |

*(Hankel quadrature convergence: `n_alpha=200` and `400` vs. `800` both agree to $8.81\times10^{-6}$ rel. $L_\infty$. Exact discrete gauge-equivalence control `A + material electrostriction` vs. `H-emp`: $\max|p_{\rm phys}-p_{\rm H-emp}|/p_{\max}=4.39\times10^{-15}$ while $|\tilde p-p_{\rm phys}|/p_{\max}=1.958$.)*

### 3.2 Benchmark B: 2D Azimuthal ($C=0$ vs. $C=2$) Test of Bare `Vac` vs. `MA/EL` vs. `H-emp`

Solving the 2D spectral acoustic equation for a linearly $x$-polarized Gaussian pulse (Water 25°C, snapshot $t=70$ ns, ring $r=100\,\mu$m):
- `H-emp`: $p_{\rm axis}=2285.48$ Pa, $C_0=161.24$ Pa, **$C_2=0.00$ Pa**, $\max|\nabla\times\mathbf f|=0$.
- `MA/EL`: $p_{\rm axis}=2049.65$ Pa, $C_0=144.60$ Pa, **$C_2=0.00$ Pa**, $\max|\nabla\times\mathbf f|=0$.
- Bare `Vac`: $p_{\rm axis}=1024.83$ Pa (**exact $0.5\times$ `MA/EL`, rel. err $0.000$**), $C_0=72.30$ Pa, **$C_2=492.45$ Pa** ($|C_2/C_0|=6.811$), $\max|\nabla\times\mathbf f|=1.778\times10^4$ N/m$^4$.
- Convergence ($N=64, 128, 256$): $p_{\rm axis}=1024.832, 1024.826, 1024.825$ Pa; $C_2=492.335, 492.455, 492.462$ Pa.
In solids where $p_{11}\neq p_{12}$, a real $C=2$ elastic driving mode does exist (`Xi et al. 2021`, `arXiv:2004.09828`, fused silica fiber observing both $C=2$ and $C=0$ mechanical modes); in an inviscid liquid, the isotropic fluid EOS leaves no static $C=2$ electrostrictive stress, and the binding-energy stress cancels bare `Vac`'s $C=2$ component identically.

### 3.3 Benchmark C: 1D Longitudinal Ultrashort Pulse (Abraham vs. Minkowski vs. Dispersion)

For a supersonic pulse ($v_g=c/n_g\gg c_s$, Mach $\sim1.5\times10^5$) with $f_z = \frac{\alpha_{\rm Ab}}{c^2}\partial_t S_t + \frac{\alpha_{\rm es}}{2nc}\partial_z S_t$, exact analytical integration gives the co-moving mass density wave and permanent parcel shift:

$$\delta\rho_{\rm co}(\zeta) = \frac{1}{v_g^2-c_s^2}\left(\frac{v_g\alpha_{\rm Ab}}{c^2}-\frac{\alpha_{\rm es}}{2nc}\right)S_t(\zeta), \qquad u_{\rm perm} = \frac{v_g^2}{\rho_0(v_g^2-c_s^2)}\left(\frac{\alpha_{\rm Ab}}{c^2}-\frac{\alpha_{\rm es}}{2ncv_g}\right)F_t.$$

For **water at 532 nm, 25°C** ($n=1.33489$, $n_g=1.35641$, $F_{\rm inc}=1$ J/cm$^2$, $\tau=100$ fs, $F_t=0.9794$ J/cm$^2$):
- `H-emp + disp Ab` ($\alpha_{\rm Ab}=nn_g-1=0.8107$, $\gamma_e=0.8719$): $\delta\rho_{\rm co}=+1.023\times10^{-9}$ kg/m$^3$ (compression), $u_{\rm perm}=+0.0402$ fm, $u_{\rm free,Ab}=+0.0886$ fm, $u_{\rm surf,AM}=6.41$ pm.
- `H-emp + nondisp Ab` ($\alpha_{\rm Ab}=n^2-1=0.7819$): $\delta\rho_{\rm co}=+9.429\times10^{-10}$ kg/m$^3$ (`Ab` term smaller by $3.54\%$, i.e. dispersion boosts `Ab` by $+3.67\%$).
- `Minkowski + H-emp` ($\alpha_{\rm Ab}=0$): $\delta\rho_{\rm co}=-1.232\times10^{-9}$ kg/m$^3$ (**rarefaction — sign flip!**), $u_{\rm perm}=-0.0484$ fm, $u_{\rm free,Ab}=0$.
- `H-LL + disp Ab`: $\delta\rho_{\rm co}=+8.619\times10^{-10}$ kg/m$^3$; `MA/EL + disp Ab`: $+1.150\times10^{-9}$ kg/m$^3$.
- For $\tau=1$ ps at the same fluence $F_{\rm inc}=1$ J/cm$^2$, all peak $\delta\rho_{\rm co}$ values scale cleanly by $10^{-1}$ while integrated displacements $u_{\rm perm}$ and $u_{\rm free,Ab}$ remain unchanged.

**1D FDTD vs. exact supersonic MDW convergence table (Water 100 fs, `H-emp + disp Ab`):**

| $N_z$ | $\Delta z$ ($\mu$m) | $\Delta t$ (fs) | Bulk rel. $L_\infty$ | Bulk rel. $L_2$ | Rigid-wall mass-deficit err vs. $-\rho_0 u_{\rm perm}$ |
|---|---|---|---|---|---|
| 400 | 0.500 | 0.905 | $2.900\times10^{-5}$ | $2.512\times10^{-5}$ | $2.640\times10^{-7}$ |
| 800 | 0.250 | 0.452 | $7.250\times10^{-6}$ | $6.279\times10^{-6}$ | $2.641\times10^{-7}$ |
| 1600 | 0.125 | 0.226 | $1.813\times10^{-6}$ | $1.570\times10^{-6}$ | $2.641\times10^{-7}$ |
| **3200** | **0.0625** | **0.113** | **$4.531\times10^{-7}$** | **$3.924\times10^{-7}$** | **$2.619\times10^{-7}$** |

**Exact 1D momentum-conservation check on `arXiv:2506.09964v1` (`10.1103/9lfj-vc1n`, fused silica, $Q=1$ mJ, $w_0=100\,\mu$m, $\tau=100$ fs, $n=1.453$, $Y=70$ GPa, $\nu=0.17$, $\rho=2200$ kg/m$^3$, $c_L=5848$ m/s):**
- Absolute upper bound from 100% single-pass photon-momentum transfer: $u_{\max}=F_{\rm inc}/(cZ)=16.51$ pm (**$33.01$ pm** even for 100% reflection — still below `50 pm`!).
- Dielectric A–M surface radiation pressure: $u_{\rm surf}=6.10$ pm.
- Traveling nondispersive bulk Abraham force (zero time integral): $u_{\rm free,Ab}=0.3456$ fm, $u_{\rm perm}=0.1886$ fm with $\gamma_e=1.00$ (or $u_{\rm perm}=0.1566$ fm with typical fused-silica $\gamma_{12}=n^4 p_{12}=1.203$ for $p_{12}=0.270$, leaving $u_{\rm free,Ab}=0.3456$ fm unchanged; illustrative $n_g=1.467$ shifts `u_free_Ab` to `0.3519` fm).
- Thus the `50 pm` surface displacement attributed to the bulk Abraham force in `arXiv:2506.09964v1` exceeds the single-pass photon-momentum ceiling by $3.03\times$ (full-reflection ceiling by $1.51\times$) and the traveling bulk Abraham force by $1.45\times10^5\times$. Three separate issues appear in `arXiv:2506.09964v1`: (i) Eq. (9) omits the $-nz/c$ pulse-retardation term inside the Gaussian envelope (for a simultaneous full bipolar pulse on $[0,L]$, free-surface response is still only $0.346$ fm, or $0.119$ fm interior/missing-$n$; only an unphysical one-sided half-pulse gives $324.5$ pm, or $471.5$ pm with $n$ restored); (ii) Eq. (10)/(3) is exact on the electrostriction term ($f_{\rm es,true}/f_{\rm es,2506}=1$) but the **Abraham term omits a factor of $n$** ($f_{\rm Ab,true}/f_{\rm Ab,2506}=n$, from dropping $n$ in $H_t=n\varepsilon_0 c E_t$); and (iii) $Q=1$ mJ, $w_0=100\,\mu$m, $\tau=100$ fs imply $F_{\rm inc}=6.37$ J/cm$^2$ and $I_0=50.8$ TW/cm$^2$ for $E\propto e^{-(t-\xi)^2/\tau^2}$ (or $35.9$ TW/cm$^2$ for $I\propto e^{-t^2/\tau^2}$), $\sim72\text{–}102\times$ above the paper's stated `0.5 TW/cm^2` (though our momentum bound depends only on $F_{\rm inc}$, independent of $\tau$).

### 3.4 Oblique-Incidence Air–Water Surface Averaging Test (`PMC12662082` Check)

Evaluating the 2D Young–Laplace Green's function (`PMC12662082` Eqs. (2)–(7), $P_0=5$ W, $w_0=50\,\mu$m, $\varepsilon_{r1}=1.0003$, $\varepsilon_{r2}=1.7689$, $\gamma=72.8$ mN/m, $g=9.79$ m/s$^2$, properly cycle-averaged $A=(\varepsilon_{r2}-\varepsilon_{r1})P_0/(2\pi n_1 c w_0^2)$): normal incidence gives $45.4828$ nm matching the exact Hankel $E_1(\frac{1}{4}a^2w_0^2)$ expression to all six digits; at $\theta_i=66^\circ$ ($p$-pol., elliptical profile), arithmetic $\langle E_z^2\rangle$ (`f_MA^(p)`) gives $82.22$ nm vs. geometric $E_{z,i}E_{z,t}$ (`f_lit^(p)`) $74.59$ nm (difference $7.63$ nm, confirming measurability above sub-nm PIM noise; note `PMC12662082` omits the $1/2$ cycle-average factor in its Eq. (4) text and the square root in defining $a$, while stating $\sim4$ nm difference). **Important distinction:** exact `SymPy` integration of the continuum `MA/EL` force $\mathbf f_{\rm MA}=-\frac{1}{2}\varepsilon_0|\mathbf E|^2\nabla\varepsilon_r+\frac{1}{2}\nabla(\mathbf P\cdot\mathbf E)$ across any smooth transition layer $\varepsilon_r(z)$ obeying Gauss's law $D_z=\varepsilon_0\varepsilon_r E_z=\text{const}$ (minus the bulk equilibrium pressure jump) yields the **geometric mean $E_{z,1}E_{z,2}$ (`f_lit^(p)`) identically** (confirmed as symbolic check #16). Thus `f_MA^(p)` arises solely from the ad-hoc step-discontinuity arithmetic averaging prescription in `arXiv:2304.06784` Eq. (21) / `PMC12662082` Eq. (4), not from the continuum `MA/EL` force law itself.

![Convergence, ultrashort MDW, and oblique surface bulge](figures/fig3_ultrashort_and_convergence.png)

---

## 4. Scope, Limitations, and What Remains Open

- **Scope:** Classical, linear, isotropic, nonmagnetic ($\mu=\mu_0$), charge-free dielectric liquids with weak absorption ($\alpha_e L\ll1$) and weak dispersion. Magnetization, spin, hidden momentum in magnetic media, strong Kerr/Raman/ionization nonlinearity, and fluctuation-induced (Casimir) forces are outside scope.
- **Unresolved experimental points:**
  1. Direct raw PIL transient fits for the six organic liquids in Astrath et al. (2024, `PMC10920765`, notably chloroform where `LL/MA` is large) could not be audited because the Nature SI PDF returned HTTP 503.
  2. High-precision optical-frequency $\gamma_e$ measurements with full systematic uncertainty budgets ($w_e$, $E_p$, cuvette reflections, $(\partial n/\partial p)_S$) in nonpolar high-$n$ liquids (e.g. $\text{CCl}_4$, benzene, $\text{CS}_2$) using PIL and/or absolute Brillouin gain spectroscopy remain needed to test conclusively whether optical-frequency electrostriction matches $\gamma_e^{S,\rm emp}$ or exhibits the non-conservative suppression postulated in `arXiv:2211.08040`.
  3. Direct experimental detection of the transient bulk Abraham mass density wave ($\delta\rho_{\rm co}\sim10^{-9}$ kg/m$^3$, $u_{\rm free,Ab}\sim0.1\text{–}0.4$ fm at J/cm$^2$ fluences in 1D) in a dielectric liquid remains open.
  4. In Waxler & Weir (1963), only isothermal $\gamma_e^T$ is measured. Using Tait fits to their volumetric data (`CCl4`: $\kappa_T=1.063\times10^{-9}$ Pa$^{-1}$, standard $c_p=856$ J/(kg$\cdot$K), $c_p/c_v\approx 1.46\text{–}1.49$; `Benzene`: $\kappa_T=9.712\times10^{-10}$ Pa$^{-1}$, $c_p=1738$ J/(kg$\cdot$K), $c_p/c_v\approx 1.44\text{–}1.47$), the implied adiabatic shifts $\delta\gamma_e^S/\gamma_e^T$ from finite-difference $(\partial n/\partial T)_\rho$ across 24.8–54.34°C are **$+0.18\%$ to $+3.53\%$ for $\text{CCl}_4$** (and $+3.61\%$ using W&W's high-pressure value $(\partial n/\partial T)_\rho=+4.8\times10^{-5}$ K$^{-1}$ at $v=0.60$ mL/g, which shifts `H-LL` from $+6.9\%$ to **`+3.1%`**, `MA` to **`-25.0%`**, and `Cav` to **`-16.6%`**) and **$+0.24\%$ to $+1.11\%$ for benzene**—reinforcing rather than overturning the rejection of `MA` and `Cav`.

## 5. Reproduction

Single-threaded reproduction command from the repository root:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-003020/verify_identities_and_eos.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-003020/simulate_coupled_acoustics.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-003020/make_figures.py
```

### Files Produced
- [verify_identities_and_eos.py](file://verify_identities_and_eos.py)
- [simulate_coupled_acoustics.py](file://simulate_coupled_acoustics.py)
- [make_figures.py](file://make_figures.py)
- [identities_and_eos.json](file://data/identities_and_eos.json)
- [simulations_summary.json](file://data/simulations_summary.json)
- [axis_profiles.json](file://data/axis_profiles.json)
- [pil_signals.json](file://data/pil_signals.json)
- [fig1_gamma_e_vs_experiments.png](file://figures/fig1_gamma_e_vs_experiments.png)
- [fig2_pil_and_pressure_profiles.png](file://figures/fig2_pil_and_pressure_profiles.png)
- [fig3_ultrashort_and_convergence.png](file://figures/fig3_ultrashort_and_convergence.png)

## References (Opened Primary Sources Only)
1. B. Schulte Westhoff, *The electromagnetic energy–momentum tensor in dielectrics: What force and work decide*, arXiv:2611.38225 (2026; arXiv header lists *Annals of Physics*, no volume/page assigned yet).
2. B. Schulte Westhoff, *Same macroscopic fields, different local mechanical loads: An electromechanical closure diagnostic*, Phys. Rev. Applied 26, 054011 (2026), arXiv:2612.23030.
3. B. Schulte Westhoff, *Stored energy and mechanical load in deformable dielectrics: What the macroscopic fields determine* (2026), arXiv:2611.30347.
4. B. Anghinoni, M. Partanen, N. G. C. Astrath, *A local model for the optical energy and momentum transfer in dielectric media and the microscopic origin of Abraham's force density*, Phys. Rev. A 110, 033513 (2024), arXiv:2403.08752.
5. B. Anghinoni, M. Partanen, N. G. C. Astrath, *The microscopic Ampère formulation for the electromagnetic force density in linear dielectrics*, Eur. Phys. J. Plus 138, 1034 (2023), arXiv:2304.06784.
6. M. Partanen, B. Anghinoni, N. G. C. Astrath, J. Tulkki, *Time-dependent theory of optical electro- and magnetostriction*, Phys. Rev. A 107, 023525 (2023), arXiv:2211.08040.
7. B. Anghinoni, L. C. Malacarne, G. V. B. Lukasievicz, B. Lendl, M. L. Baesso, N. G. C. Astrath, *Optical force density and surface displacements in transparent dielectrics due to non-ionizing sub-picosecond laser excitation*, Phys. Rev. A (2025), doi:10.1103/9lfj-vc1n, arXiv:2506.09964v1.
8. N. G. C. Astrath et al., *Unveiling bulk and surface radiation forces in a dielectric liquid*, Light Sci. Appl. 11, 103 (2022), PMC9021243.
9. N. G. C. Astrath et al., *The role of electrostriction in the generation of acoustic waves by optical forces in water*, Photoacoustics 29, 100445 (2023), PMC9826844.
10. N. G. C. Astrath et al., *Towards a comprehensive characterization of spatio-temporal dependence of light-induced electromagnetic forces in dielectric liquids*, Sci. Rep. 14, 5595 (2024), doi:10.1038/s41598-024-56176-1, PMC10920765.
11. N. G. C. Astrath et al., *Unravelling the effects of radiation forces in water*, Nat. Commun. 5, 4363 (2014), PMC4102109.
12. B. Anghinoni et al., *Radiation-pressure-induced surface deformation of transparent liquids due to laser beams under oblique incidence*, Photoacoustics (2025), PMC12662082.
13. S. M. Barnett, *The quantum optics of media*, Phil. Trans. R. Soc. A (2024), PMC11667586.
14. X. Xi et al., *Experimental investigation of the angular symmetry of optical force in a solid dielectric*, Optica 8, 1435 (2021), arXiv:2004.09828.
15. J. van Duivenbode, A.-J. Faber, R. Lavrijsen, *A refinement of the Lorentz local field expression with impact on the Clausius-Mossotti and Lorentz-Lorenz models* (2026), arXiv:2506.01993.
16. S. Seiderer et al., *Giant Brillouin gain in frozen CS$_2$ capillaries*, Optica 13, 1415 (2026), arXiv:2603.25472.
17. IAPWS R9-97, *Release on the Refractive Index of Ordinary Water Substance as a Function of Wavelength, Temperature and Pressure* (1997).
18. R. M. Waxler and C. E. Weir, *Effect of Pressure and Temperature on the Refractive Indices of Benzene, Carbon Tetrachloride, and Water*, J. Res. Natl. Bur. Stand. A 67A(2), 163–171 (1963).
