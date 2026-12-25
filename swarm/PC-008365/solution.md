# Quantitative Pressure and Hole-Doping Dependence of $T_c$ in Bilayer Nickelates (PC-008365)

## Verdict: `partial`

We solve the finite-$U$ two-component bilayer $t\text{–}V\text{–}U\text{–}J$ model via the exact Dynamic Schwinger Boson (DSB) equations, the static-uniform even-frequency Bethe–Salpeter (BS) Cooper instability, and the 2D Nambu–Gor'kov superfluid stiffness Nelson–Kosterlitz criterion ($T_{\mathrm{BKT}}$), driven solely by **independently constrained** ab-initio and RIXS parameters $(J_\perp, \delta_z, t_x, V, U)$ with **zero fitting to $T_c$**. We compare directly against measured hydrostatic-pressure trajectories in bulk $\mathrm{La_3Ni_2O_7}$ (`[Li25]`) and compressively strained $\mathrm{La_2LnNi_2O_7}$ / $\mathrm{(La,Pr)_3Ni_2O_7}$ films (`[Os26]`, `[Lq26]`), ambient-pressure epitaxial strain and $\mathrm{Ln}$ substitution (`[Os26]`, `[Zd25]`, `[Cx26]`), and film hole doping (`[Lu26]`), alongside the competing one-orbital Hund $t\text{–}J_\perp$ slave-boson mean-field (SBMF) baseline (`[LPYW24]`, `[Ch26b]`).

**Core answer:** Across the published ab-initio parameter uncertainty space, the minimal two-component theory **does not robustly or uniquely predict** the quantitative magnitude, peak pressure, high-pressure decline, lanthanide $c$-axis trend, or hole-doping response of $T_c$ without tuning. Instead, it exhibits **extreme threshold sensitivity to the $d_{z^2}$ valence-bond-solid (VBS) crossover** near $\delta_z = 0$ and to three unresolved input/calibration uncertainties: (i) a **factor-of-5 spread** in published $J_\perp(P)$, (ii) a **factor-of-2 ambiguity** in mapping Wannier hybridization $t_\parallel^{xz}$ to $V_{\mathrm{DSB}}$, and (iii) the **$d_{z^2}$ filling $\delta_z$** (DFT $\delta_z^{\mathrm{Ch}} \approx 0.03\text{–}0.11$ vs. DMFT $\delta_z \approx 0.14\text{–}0.24$ in pressurized bulk; $\delta_z = -0.061 < 0$ in Wannier TB vs. hole-doped $\delta_z > 0$ in strained films). Conditional order-of-magnitude agreement with measured $T_c^{\mathrm{mid}}/T_c^{\mathrm{onset}}$ emerges in specific parameter corners (e.g., DMFT-enhanced $\delta_z \ge 0.10$, $V = t_\parallel^{xz}$, nonmonotonic $J_\perp(P)$, giving $T_{\mathrm{BKT}} = 65\text{–}78\text{ K}$ for $P=18\text{–}50\text{ GPa}$ or $0.3T_{\mathrm{pair}} = 49\text{–}62\text{ K}$ for $P=18\text{–}70\text{ GPa}$ [$42.3\text{ K}$ at $15\text{ GPa}$, $39.2\text{ K}$ at $80\text{ GPa}$] in bulk; and a striking unified $\delta_z < 0 \to 0$ VBS-collapse hypothesis for both `[Lu26]` doping and `[Os26]` $\mathrm{Ln}$ substitution), but fails simultaneously across all trajectories under a single parameter convention.

---

## 1. Literature Status and Unresolved Open Question

Through late 2026, published two-component and one-orbital papers had **not** performed an independently constrained quantitative comparison across bulk pressure, film pressure, $\mathrm{Ln}$ substitution, and calibrated film hole doping:

- **Wang & Yang (`[WY26r]`, arXiv:2606.15298v2, 17 Sep 2026)** explicitly list as Open Question 1: *"Quantitative comparisons with experiments, including the detailed pressure and doping dependences of $T_c$, are still lacking."*
- **Wang, Yuan & Yang (`[WY26]`, arXiv:2606.04821v2, 15 Jun 2026; rev. 24 Aug 2026)** solve the finite-$U$ DSB $t\text{–}V\text{–}U\text{–}J$ model at fixed illustrative slices ($V = 0.5t$, $U = 7t$, $J = 0.1t, 0.2t, 0.3t, 0.5t$) and multiply $T_{\mathrm{pair}}$ by a heuristic factor of $0.3$ to tentatively mimic phase fluctuations. They interpret $J = 0.5t$ as bulk and $J = 0.1t$ as thin film, attributing dome-like $T_c$ in Sr-doped, pressurized, and over-oxidized films qualitatively to the $J = 0.1t$ hole-doping curve.
- **Chen et al. (`[Ch26b]`, arXiv:2603.14519v5, 15 Jul 2026)** study the **competing single-orbital Hund $t\text{–}J_\perp$ model** (`[LPYW24]`) where $n_x$ (not $\delta_z$) controls filling. Their Sec. II.4.2 Fig. 6(b) shows qualitative right-triangle agreement for bulk $T_c^{\mathrm{onset}}(P)$ using `[Yi25]` DFT $J_\perp^z(P)$ mapped through DMRG spin correlations, but on a separate axis (their SBMF scale is well above the 83 K experimental peak), and treats doping/strain qualitatively.
- **Experimental benchmarks:** `[Li25]` (bulk $\mathrm{La_3Ni_2O_7}$ to 104 GPa), `[Os26]` (*Nat. Mater.* `s41563-026-02695-3`, AP $\mathrm{La_2LnNi_2O_7}$ series and hydrostatic pressure on $\mathrm{La_2SmNi_2O_7}$ and $\mathrm{La_2NdNi_2O_7}$ films to 20 GPa), `[Lq26]` (*Nat. Commun.* 17, 3276, pressurized $\mathrm{(La,Pr)_3Ni_2O_7}$ films to 13 GPa), `[Lu26]` (arXiv:2603.12196, Ca-calibrated oxygen-stoichiometry half-dome in $\mathrm{La_2SmNi_2O_{7+\delta}}$ films), and `[Wa26]` (*Phys. Rev. Lett.* 136, 066002, Sr-doped films).

---

## 2. Theoretical Framework and Numerical Methods

### 2.1 Two-component DSB + Bethe–Salpeter + 2D BKT (`dsb_solver.py`)

We implement Eqs. (S1)–(S15) of `[WY26]` (finite $U$; reducing to Eqs. (5)–(9) of `[WY25]` as $U \to \infty$), representing correlated $d_{z^2}$ electrons by bosonic spinons $b_{lis}$ and fermionic holons/doublons $\chi_{li}, \zeta_{li}$ obeying $\langle n_b + n_\chi + n_\zeta \rangle = 1$ (Lagrange multiplier $\lambda$) and $\langle n_\chi - n_\zeta \rangle = \delta_z$ (chemical potential $\mu'$):
- Hybridization vertex: $H_{\mathrm{hyb}} = -\sum_{l,\mathbf{k},\mathbf{p},s} V \xi_{\mathbf{k}} (b_{l,\mathbf{p}+\mathbf{k},s}^\dagger \chi_{l\mathbf{p}} + s \zeta_{l,\mathbf{p}+\mathbf{k}}^\dagger b_{l\mathbf{p},-s}) c_{l\mathbf{k}s} + \mathrm{h.c.}$ with $\xi_{\mathbf{k}} = \cos k_x - \cos k_y$.
- **Critical $V$-mapping discovery:** In `[WY25]` Eq. (1), $V_{i,i+\hat x} = -V_{i,i+\hat y} = V/2$, giving Fourier amplitude $V\xi_{\mathbf{k}}$. In Wannier tight-binding (`[Yi25]` Table 1; `[Ch26]` Table 1), the hopping matrix element itself is $V_{i,i+\hat x} = -V_{i,i+\hat y} = t_\parallel^{xz} \approx 0.19\text{–}0.31\text{ eV} \approx 0.43\text{–}0.52\,t_x$, whose Fourier amplitude is $2 t_\parallel^{xz}\xi_{\mathbf{k}}$. Moreover, `[WY26]` Eq. (S5) writes $-2V\xi_{\mathbf{q}}$ while keeping $V^2$ (not $4V^2$) in Eq. (S9). We therefore propagate **all three** physically motivated mappings without fitting:
  1. $V = t_\parallel^{xz}$ ($\approx 0.5\,t$, matching the numerical value used in `[WY25]`/`[WY26]`),
  2. $V = \sqrt{Z_x}\cdot 2 t_\parallel^{xz}$ ($\approx 0.80\text{–}0.92\,t$, accounting for $d_{x^2-y^2}$ quasiparticle weight $Z_x^{-1}: 1.60\to 1.29$ from `[Zh26]` Fig. 11; $d_{z^2}$ renormalization is already generated dynamically by the slave particles),
  3. $V = 2 t_\parallel^{xz}$ ($\approx 0.95\text{–}1.05\,t$, exact bare Wannier Fourier transform).
- Self-energies $\Sigma_c, \Sigma_\chi, \Sigma_\zeta, \Sigma_b$ follow Eq. (S9) verbatim (note: $\Sigma_\zeta(i\omega_n) = -\frac{2V^2}{\beta}\sum_m \bar{G}_c(i\omega_m) G_b(i\omega_n - i\omega_m) \Leftrightarrow -2V^2 G_c(\tau)G_b(\tau)$) and are solved in imaginary time via midpoint tail-subtracted FFTs with exact $C_{4v}$ ($k_x \ge k_y$) folding and safeguarded depth-$4$ Anderson acceleration (7× speedup, exact convergence to $\le 3\times 10^{-6}$ in 10–16 iterations).
- The static-uniform ($q = 0$) interlayer spin-singlet Cooper instability solves the exact Bethe–Salpeter equation (S13)–(S15), symmetrized as $K = D^{1/2} \tilde{\Gamma}^0 D^{1/2}$ with $D(i\omega_n) = \frac{2}{\beta}\langle \xi_{\mathbf{k}}^4 |G_c(\mathbf{k},i\omega_n)|^2\rangle_{\mathbf{k}}$; we explicitly verify the leading eigenvector has pure even-frequency parity ($\langle v_0, \mathcal{R}v_0\rangle = +1.0000$, anisotropic $s^\pm$ gap $\propto \xi_{\mathbf{k}}^2$).
- **Matched transition criteria:** We report four distinct temperature scales (never equating crossover scales to $T_c$):
  1. $T_\Delta$: onset of interlayer spinon singlet amplitude $\Delta > 0$ (pseudogap/VBS crossover, **not** SC).
  2. $T_{\mathrm{pair}}$: exact Cooper pairing onset where $\lambda_{\max}^{\mathrm{even}}(K) = 1.0$ (upper bound; most comparable to $T_c^{\mathrm{onset}}$).
  3. $0.3\,T_{\mathrm{pair}}$: `[WY26]`'s heuristic phase-fluctuation estimate.
  4. $T_{\mathrm{BKT}}$: 2D bilayer superfluid stiffness $\rho_s(T)$ computed from the Nambu–Gor'kov diamagnetic + paramagnetic current-current bubble (including $\Sigma_c(i\omega_n)$ and Ward-identity vertex corrections $\partial_{k_x}(\xi_{\mathbf{k}}^2\Sigma_c)$, verified $\rho_s(\Delta=0) = 0$ identically), solving the Nelson–Kosterlitz jump $T_{\mathrm{BKT}} = \frac{\pi}{2}\rho_s(T_{\mathrm{BKT}})$ with anisotropic $s^\pm$ gap $\Delta_{\mathbf{k}}(T) = \Delta_0(T)\xi_{\mathbf{k}}^2$ normalized to $2\Delta_{\max}(0)/T_{\mathrm{pair}} = 8.0$ (sensitivity checked across $4.3, 7.5, 9.0$ and undamped $\Sigma_c = 0$). Comparable to $T_c^{\mathrm{zero}}/T_c^{\mathrm{mid}}$.

### 2.2 Competing One-Orbital Hund $t\text{–}J_\perp$ SBMF Baseline (`hund_sbmf.py`)

Implements Appendix C of `[LPYW24]` and Sec. III.2 Eqs. (4)–(6) of `[Ch26b]` ($J_\parallel = 0$, $t_\perp = 0$, $n = n_x/2$, $\delta_h = 1 - n_x$, bond/pair decoupling $-3J_\perp/8$) in both pure SBMF ($g_t = \delta_h, g_J = 1$) and Gutzwiller-renormalized SBMF ($g_t = 2\delta_h/(1+\delta_h), g_J = 4/(1+\delta_h)^2$).

---

## 3. Exact Checks, Convergence, and Literature Benchmarks

All data are stored in [benchmarks_convergence.json](file://benchmarks_convergence.json).

### 3.1 Algebraic, Conservation, and Implementation Checks

| Check | Solver | Exact Reference | Error / Notes |
|---|---|---|---|
| FFT convolution $\max|\Sigma_c - \Sigma_c^{\mathrm{ref}}|$ ($T=0.05$, $N_{\mathrm{ref}}=4096$) | FFT midpoint | Direct Matsubara sum | $2.47\times 10^{-4}$ |
| FFT convolution $\max|\Sigma_b - \Sigma_b^{\mathrm{ref}}|$ | FFT midpoint | Direct Matsubara sum | $2.47\times 10^{-4}$ |
| FFT convolution $\max|\Sigma_\zeta - \Sigma_\zeta^{\mathrm{ref}}|$ | FFT midpoint | Direct Matsubara sum | $4.95\times 10^{-4}$ |
| Constraint $|n_b + n_\chi + n_\zeta - 1|$ ($U=\infty$ / $U=7$) | $1.45\times 10^{-13}$ / $2.22\times 10^{-16}$ | $0$ | Machine precision |
| Doping constraint $|(n_\chi - n_\zeta) - 0.15|$ ($U=7$) | $2.34\times 10^{-12}$ | $0$ | Machine precision |
| Boson gap equation $\frac{1}{\beta}\sum (\gamma_b^2 - \Delta^2)^{-1}$ vs $1/J$ ($J=0.14$) | $7.142857144$ | $7.142857143$ | Rel. err $2.07\times 10^{-10}$ |
| Bare BS kernel $\tilde{\Gamma}^0(i\pi T, -i\pi T)$ vs brute-force Eq. (S13) | $9.935627748156593$ | $9.935627748156591$ | Machine precision |
| Leading BS eigenvector parity $\langle v_0, \mathcal{R}v_0\rangle$ | $+1.000000$ | $+1$ (even $s^\pm$) | Exact |
| Ward identity $\rho_s(\Delta = 0)$ | $0.000000$ | $0$ | Exact |
| $\rho_s(\Delta=0.2, T=0.02)$ vs $T=0$ free bound | $0.2086$ | $\le 0.3295$ | Consistent |
| Hund SBMF dimer limit ($n_x=0.9999, J=1$) | $T_{\mathrm{pair}}=0.18687$ | $3/16 = 0.18750$ | $0.33\%$; $\Delta_\perp^2+\chi_\perp^2=1.000000$ |
| Hund SBMF weak coupling ($J_\perp=0.60, n_x=0.60$) | $2\Delta_{\mathrm{MF}}/T_{\mathrm{pair}} = 3.550$ | $3.528$ (BCS) | $0.6\%$ (finite-$T$) |

### 3.2 Grid and Cutoff Convergence (Refined One Step Past Production)

Production settings: `nk = 24`, `N_freq = 512`, `M_win = 64`, `M_sum = 256` (`hund_sbmf`: `nk = 64`).

| Parameter | Values Tested | Leading $\lambda_{\mathrm{BS}}$ (or $T_{\mathrm{pair}}$) | Prod. vs Finest |
|---|---|---|---|
| `nk` ($V=0.5, U=\infty, J=0.14, T=0.021$) | `16 / 24 / 32 / 48` | `0.62684 / 0.62509 / 0.62497 / 0.62486` | `0.036%` |
| `nk` ($V=1.0, U=7, J=0.50, \delta_z=0.08, T=0.030$) | `16 / 24 / 32 / 48` | `0.74426 / 0.70912 / 0.71957 / 0.71964` | `1.46%` ($\Delta$: `0.006%`) |
| `N_freq` ($V=0.5, U=7, J=0.50, \delta_z=0.15, T=0.025$) | `256 / 512 / 1024 / 2048` | `1.01902 / 1.01923 / 1.01927 / 1.01928` | `0.006%` |
| `M_win` ($V=0.5, U=7, J=0.50, \delta_z=0.40, T=0.015$) | `1 / 8 / 16 / 32 / 64 / 128` | `1.1329 / 1.5355 / 1.5401 / 1.54044 / 1.540461 / 1.540462` | `4×10⁻⁷` |
| `M_sum` (same point) | `64 / 128 / 256 / 512` | `1.54046101 / 1.54046103 / 1.54046103 / 1.54046103` | `2×10⁻¹¹` |
| Hund SBMF `nk` ($J_\perp=0.8, n_x=0.60$) | `32 / 64 / 128 / 256` | `0.014660 / 0.014924 / 0.014922 / 0.014922` | `0.015%` |

*Finite-`nk` note for $T_{\mathrm{BKT}}$:* At $P=30\text{ GPa}$ (`V_txz|J_zh8|dz_dmft_static`), independent verifier refinement gave `nk = 24 / 32 / 48` $\to \rho_s(0.1T_{\mathrm{pair}}) = 0.01161 / 0.01057 / 0.01053$ and $T_{\mathrm{BKT}} = 65.8 / 62.6 / 60.7\text{ K}$ ($-7.7\%$, partly due to the `0.15*max|eps|` Fermi-surface window in `xi2_max_fs`). Also `N_freq_use = 256` vs. `512` agrees to `0.07%` at $0.1T_{\mathrm{pair}}$.

### 3.3 Benchmark Against `[WY25]` and `[WY26]` — Systematic $1.6\times$ Calibration Discrepancy

Our exact implementation of Eqs. (5)–(9) of `[WY25]` reproduces $n_b, n_\chi, n_c, \Delta, J_{\max} = 0.14$, $T_\Delta \approx 0.085$, and $-\mathrm{Im}\,\Sigma_c(0) \approx 0.24$ quantitatively (with first-order onset $J_c \approx 0.09\text{–}0.10$ at $V=0.5, T=0.01$ — at $J=0.10$ our solver gives $\Delta=0.0733, n_b=0.8767$ — slightly below the published $J_c \approx 0.12$), **yet systematically gives a smaller Bethe–Salpeter eigenvalue at the published $T_c$ values across all $V$**:

| `[WY25]` Fig. 2(c) Peak | $V$ | $J_{\max}$ | $T_{\mathrm{pub}}$ | $\lambda_{\mathrm{BS}}(T_{\mathrm{pub}})$ | $T_{\mathrm{pair}}(\lambda=1.0)$ | $T_{\mathrm{pair}}(\lambda=0.625)$ |
|---|---|---|---|---|---|---|
| | `0.25` | `0.04` | `0.0073` | `0.5712` | `0.0043` | `0.0067` |
| | `0.50` | `0.14` | `0.0210` | `0.6251` | `0.0120` | `0.0210` |
| | `0.75` | `0.25` | `0.0410` | `0.5770` | `0.0210` | `0.0377` |
| | `1.00` | `0.38` | `0.0640` | `0.5505` | `0.0307` | `0.0571` |

Similarly, against `[WY26]` Fig. 1(a) ($V=0.5, U=7, J=0.5$): at $\delta_d = 0.10, 0.15, 0.20$, published $0.3T_{\mathrm{pair}} = 0.0118, 0.0123, 0.0115$ vs. our exact $0.3T_{\mathrm{pair}}(\lambda=1.0) = 0.0067, 0.0076, 0.0079$ and $0.3T_{\mathrm{pair}}(\lambda=0.625) = 0.0100, 0.0113, 0.0116$. In addition, `[WY26]` Fig. 1(a)'s VBS cusp sits near $\delta_d \approx +0.02\text{–}0.04$ (vs. our exact Eq. (S9) minimum at $\delta_d = +0.01$, where $\lambda_{\mathrm{BS}} = 0.0241$ at $T=0.025$ and $0.0270$ at $T=0.004$), and their $\Delta(\delta_d)$ decays faster ($0.402 \to 0.173 \to 0$ at $\delta_d \approx 0.48$) than both our constant-$J$ DSB ($0.430 \to 0.274$, matching the exact $T\to 0$ dimer formula $\Delta = \frac{J}{2}\sqrt{n_b(n_b+2)} = 0.433, 0.312$) and diluted $J(1-|\delta_d|)^2$ ($0.430 \to 0.075$).

We **do not** introduce an ad-hoc rescaling factor; exact $\lambda_{\mathrm{BS}} = 1.0$ is our primary criterion, and $\lambda_{\mathrm{BS}} = 0.625$ is reported explicitly as a systematic sensitivity check (raising nonzero bulk $T_{\mathrm{pair}}$ by $1.48\text{–}2.05\times$ on the first three benchmarked curves, and up to $3.67\times$ near the $15\text{ GPa}$ onset threshold of `V_2txz|J_zh4|dz_ch`; overall range $1.48\text{–}3.67\times$).

---

## 4. Independently Constrained Ab-Initio and RIXS Parameters (`datasets.py`)

Zero parameters are fitted to $T_c$. All curves are digitized/tabulated from opened papers:

- **Bulk $t_x, V_{\mathrm{tb}} = t_\parallel^{xz}$:** `[Yi25]` Table 1 ($P=0\text{–}100$ GPa): $t_x = 0.397 \to 0.593\text{ eV}$, $t_\parallel^{xz} = 0.189 \to 0.310\text{ eV}$ ($0\to 80$ GPa). Realistic $t_2, t_3, n_x$ cross-check: `[Ch26]` Table 1 (experimental structures, $21.6\text{–}100$ GPa).
- **Bulk $U_{z^2}(P)$:** `[Zh26]` Fig. 2(a) cRPA ($U_{\mathrm{Zh}} = 4.03\text{–}4.19\text{–}3.90\text{ eV}$, extended below $14.1$ GPa via `[Ve26]` ratio) and `[Ve26]` Fig. 3(e) cRPA ($U_{\mathrm{Ve}} = 2.55\text{–}3.47\text{–}3.39\text{ eV}$).
- **Bulk $J_\perp(P)$ ($S=1/2$ convention, factor-of-5 spread!):**
  - `J_yi`: `[Yi25]` Fig. 3(a) TB2J ($U=2\text{ eV}$, anchored to RIXS): $0.136\,(0) \to 0.713\,(30) \to 0.561\,(50) \to 0.126\,(80)\text{ eV}$.
  - `J_zh8` / `J_zh4`: `[Zh26]` Fig. 6(b) TB2J ($U_{\mathrm{cRPA}}\approx 4\text{ eV}$; Eq. 9 $|e|=1$ convention gives $8|J_{z^2}| = 0.229\,(15) \to 0.286\,(30) \to 0.341\,(50) \to 0.215\,(80)\text{ eV}$; $4|J_{z^2}|$ is half that; anchored to `[Cx24]` $0.141\text{ eV}$ at $P=0$).
  - `J_se_ve`: `[Ve26]` Fig. 3(c,e) bare $4t_z^2/U_z$ scaled to $0.141\text{ eV}$ at $P=0$: **monotonic** $0.141 \to 0.163\,(30) \to 0.208\,(80)\text{ eV}$.
- **Bulk $\delta_z(P)$:**
  - `dz_yi`: `[Yi25]` Table 1 two-orbital TB ($-0.015 \to 0.017\,(30) \to 0.063\,(80)$).
  - `dz_ch`: `[Ch26]` Table 1 full TB ($0.000 \to 0.071\,(30) \to 0.111\,(80)$, only $\Delta\delta_z = +0.04$ across $30\text{–}80$ GPa; $n_x = 0.565 \to 0.611$).
  - `dz_dmft_static` / `dz_dmft_dyn`: `dz_ch` rigidly shifted to match `[Cr23]` Table 1 at $29.5$ GPa ($\delta_z = 0.14$ static cRPA, $0.24$ dynamical cRPA; $0.00$ in $Amam$ $P<12$ GPa).
- **Bulk AP and strained-film RIXS — major correction to `[WY26]`'s assumed thin-film $J$:** `[WY26]` assumes thin films lie at $J = 0.1t \approx 47\text{ meV}$. Actual RIXS data give bulk AP $J_\perp = 0.141 \pm 0.007\text{ eV}$ (`[Cx24]` Fig. 3, $S=1/2$, $J_z S = 67.2\text{–}73.9\text{ meV}$), and `[Zd25]` (arXiv:2502.03178v5, $|S_i|=1$) measures $J_z = 44.4$ (SLAO, $-2.0\%$), $38.1$ (LAO, $-1.2\%$), $35.0$ (bulk, $0\%$), and $\le 24.2\text{ meV}$ (STO, $+1.9\%$). Using the convention-independent ratio $|J_z(\varepsilon)|/|J_z(0)| = [0.691, 1.000, 1.089, 1.269]$ gives $J_\perp^{\mathrm{SLAO}} = 0.179\text{ eV} \approx 0.38\,t_x$ — **27% larger** than bulk AP (confirmed within $\sim 10\text{ meV}$ by `[Cx26]`, arXiv:2604.21899v2, which also finds $2\times$ larger magnon damping $\gamma \approx 40\text{ meV}$ and no discernible magnon shift upon oxygen annealing). Relative to pressurized bulk HP (`J_yi = 0.71 eV`, `J_zh8 = 0.29–0.34 eV`), SLAO is smaller, but it is **$3.8\times$ larger than $0.1t$**.

---

## 5. Quantitative Results Across All Trajectories

Full numerical outputs are in [trajectories_results.json](file://trajectories_results.json) and [supplement_checks.json](file://supplement_checks.json).

![Bulk pressure trajectories, core-24 uncertainty envelope, matched criteria, and exact Shapley decomposition](file://fig1_bulk_pressure_and_shapley.png)

### 5.1 Bulk $\mathrm{La_3Ni_2O_7}$ Hydrostatic Pressure (`[Li25]`: $T_c^{\mathrm{onset}} = [0, 83.0, 68.0, 53.4, 38.0]\text{ K}$, $T_c^{\mathrm{mid}} \approx [0, 59, 56.7, 41.2, 12.4]\text{ K}$, $T_c^{\mathrm{zero}} = [0, 12.0, 8.2, 3.4, 0]\text{ K}$ at $P = [0, 18, 30, 50, 80]\text{ GPa}$)

Across the core 24 independently constrained combinations ($3\,V \times 4\,J \times 2\,\delta_z$ at $U_{\mathrm{Zh}}$, $\lambda_{\mathrm{BS}}=1.0$), the **uncertainty envelope spans 0 to 377 K** in $T_{\mathrm{pair}}$ and **0 to 169 K** in $T_{\mathrm{BKT}}$ (Fig. 1b):

| Model ($U_{\mathrm{Zh}}$ unless noted) | $T_{\mathrm{pair}}$ [K] (`0,18,30,50,80`) | $T_{\mathrm{BKT}}$ [K] (`0,18,30,50,80`) | Peak $T_p$ (GPa) | $T_p(80)/T_{\mathrm{pk}}$ | RMSE $T_p$ vs onset | RMSE $0.3T_p$ vs mid | RMSE $T_{\mathrm{BKT}}$ vs mid / zero |
|---|---|---|---|---|---|---|---|
| $V=t_{xz}, J_{\mathrm{Yi}}, \delta_z^{\mathrm{Ch}}$ | `0, 0, 129, 154, 120` | `0, 0, 109, 123, 32` | 164.7 (60) | 0.73 | 79.5 K | 30.3 K | 60.8 / 86.0 K |
| $V=t_{xz}, J_{\mathrm{Yi}}, \delta_z^{\mathrm{DMFT}}$ | `0, 162, 184, 207, 131` | `0, 103, 135, 122, 25` | 206.7 (50) | 0.63 | 120.8 K | 21.4 K | 61.9 / 110.5 K |
| $V=t_{xz}, J_{\mathrm{Zh8}}, \delta_z^{\mathrm{Ch}}$ | `0, 0, 0, 128, 158` | `0, 0, 0, 106, 63` | 160.8 (70) | 0.98 | 76.0 K | 45.1 K | 63.2 / 52.2 K |
| $V=t_{xz}, J_{\mathrm{Zh8}}, \delta_z^{\mathrm{DMFT}}$ | `0, 143, 165, 190, 172` | `0, 65, 66, 78, 43` | 194.5 (60) | 0.88 | 110.5 K | 23.5 K | 28.3 / 62.2 K |
| $V=t_{xz}, J_{\mathrm{Zh4}}, \delta_z^{\mathrm{DMFT}}$ | `0, 109, 125, 145, 114` | `0, 29, 30, 36, 20` | 144.5 (50) | 0.79 | 68.5 K | 21.3 K | 22.2 / 25.4 K |
| $V=t_{xz}, J_{\mathrm{Ve}}, \delta_z^{\mathrm{DMFT}}$ | `0, 118, 136, 148, 172` | `0, 37, 36, 38, 42` | 171.5 (80) | **1.00** | 81.4 K | 23.0 K | 20.9 / 31.7 K |
| $V_{\mathrm{ren}}, J_{\mathrm{Yi}}, \delta_z^{\mathrm{DMFT}}$ | `17, 223, 323, 329, 158` | `16, 133, 162, 123, 18` | 333.8 (40) | 0.47 | 227.0 K | 44.2 K | 76.4 / 130.6 K |
| $V_{\mathrm{ren}}, J_{\mathrm{Zh8}}, \delta_z^{\mathrm{DMFT}}$ | `0, 174, 236, 272, 234` | `0, 93, 72, 75, 36` | 278.3 (60) | 0.84 | 176.6 K | 37.0 K | 31.8 / 74.3 K |
| $V_{\mathrm{ren}}, J_{\mathrm{Zh8}}^{\mathrm{dil}}, \delta_z^{\mathrm{dyn}}$ | `0, 156, 165, 183, 88` | `0, 22, 22, 23, 6` | 182.8 (50) | 0.48 | 99.9 K | **16.1 K** | 29.0 / **15.1 K** |
| $V=2t_{xz}, J_{\mathrm{Zh4}}, \delta_z^{\mathrm{Ch}}$ | **`140`**, `51, 77, 112, 158` | **`115`**, `50, 67, 87, 32` | 168.4 (70) | 0.94 | 56.5 K | 33.8 K | 36.4 / 57.7 K |
| $V=t_{xz}, J_{\mathrm{Yi}}, \delta_z^{\mathrm{Ch}}, \lambda=0.625$ | `0, 0, 199, 241, 195` | `0, 0, 162, 181, 67` | 251.9 (70) | 0.77 | 143.3 K | 36.1 K | 101.9 / 132.1 K |

Five sharp physical findings emerge:
1. **All 24 core $T_{\mathrm{pair}}$ curves miss the 18 GPa peak position** ($P_{\mathrm{peak}}^{\mathrm{theory}}(T_{\mathrm{pair}}) = 40\text{–}80\text{ GPa}$). For $T_{\mathrm{BKT}}$, the peak-pressure distribution across the 24 core curves is $\{70\text{ GPa}: 7,\; 60: 4,\; 15: 4,\; 30: 3,\; 0: 3,\; 50: 2,\; 18: 1\}$ — mode $70\text{ GPa}$ ($7/24$), with $16/24$ in $30\text{–}70\text{ GPa}$ and only one curve (`V_2txz|J_zh8|dz_dmft_static`, $117.0\text{ K}$ vs. $114.7\text{ K}$ at $P=0$) peaking at $18\text{ GPa}$ alongside a spurious $P=0$ superconducting state.
2. **Nonmonotonic $J_\perp(P)$ is strictly necessary for the high-$P$ decline:** Monotonic `J_se_ve` produces $T_{\mathrm{pair}}$ rising monotonically to $80\text{ GPa}$ ($T(80)/T_{\mathrm{pk}} = 1.00$), whereas `J_yi` and `J_zh8` bend $T_{\mathrm{pair}}$ and $T_{\mathrm{BKT}}$ downward above $50\text{–}60\text{ GPa}$.
3. **DFT $\delta_z^{\mathrm{Ch}}$ is trapped in the VBS gap at 18–30 GPa** for $V = t_{xz}$ and $V_{\mathrm{ren}}$ with `J_yi`/`J_zh8` ($T_{\mathrm{pair}} = 0\text{ K}$ at $P=18\text{ GPa}$, where experiment peaks at $83\text{ K}$!). `[Yi25]` TB $\delta_z^{\mathrm{Yi}} \le 0.063$ yields $T_{\mathrm{pair}} = 0\text{ K}$ across **all** $P \ge 15\text{ GPa}$. Switching to `[Cr23]` DMFT static $\delta_z = 0.14$ immediately collapses the VBS gap and raises $T_{\mathrm{pair}}(30\text{ GPa})$ from $0 \to 165\text{–}236\text{ K}$!
4. **Bare Wannier $V = 2t_{xz}$ breaks the $P=0$ VBS gap:** All 8 $V=2t_{xz}$ curves give $T_{\mathrm{pair}}(0) = 140\text{ K}$ ($T_{\mathrm{BKT}} = 115\text{ K}$) even at $\delta_z = 0$ (no SDW order is included in $t\text{–}V\text{–}U\text{–}J$). With $V_{\mathrm{ren}} = \sqrt{Z_x}2t_{xz}$ and `J_zh8`, $T_{\mathrm{pair}}(0) = 0\text{ K}$ is restored.
5. **Robustness checks:** Replacing $U_{\mathrm{Zh}}$ by $U_{\mathrm{Ve}}$ shifts $T_{\mathrm{pair}}$ by $< 5\text{ K}$ (insensitivity to $U$ in the Mott regime); setting $U = \infty$ kills $T_{\mathrm{pair}}$ at all $P$ for `dz_ch`. Adding realistic $t_2, t_3, n_x(P)$ from `[Ch26]` Table 1 (`V_txz, J_zh8, dz_ch`, $P=[22,30,40,60,80]$ GPa) shifts $T_{\mathrm{pair}}$ from `[0, 0, 0, 128, 158]` to **`[79, 102, 125, 149, 155] K`** — moving the $22\text{–}30\text{ GPa}$ onset out of the VBS gap via realistic Fermi-surface van Hove proximity, yet still rising monotonically to $80\text{ GPa}$. Varying $2\Delta_{\max}/T_{\mathrm{pair}} \in [4.3, 9.0]$ changes $T_{\mathrm{BKT}}$ moderately at $P=30\text{–}80\text{ GPa}$ (e.g., `26.4 -> 85.8 K` at $P=30\text{ GPa}$ for $V_{\mathrm{ren}}, J_{\mathrm{Zh8}}, \delta_z^{\mathrm{DMFT}}$; BCS `4.3` suppresses $T_{\mathrm{BKT}}$ well below $T_{\mathrm{BKT}}(8.0)$), and $\Sigma_c$ damping reduces $T_{\mathrm{BKT}}$ from $219\text{ K}$ (`bare8`) to $72\text{ K}$ (`dressed8`) in the NFL regime!

### 5.2 Exact 5-Player Shapley Decomposition of $\Delta T_{\mathrm{pair}}(P)$ (Zero Residual)

Over all $2^5 = 32$ coalitions of $(\delta_z, J_\perp, t, V, U)$ (`sum_shapley == Delta_T` to $10^{-12}\text{ K}$, Fig. 1d):

| Case | Branch (GPa) | $T_a \to T_b$ (K) | $\Delta T$ | $\phi(\delta_z)$ | $\phi(J_\perp)$ | $\phi(t)$ | $\phi(V)$ | $\phi(U)$ |
|---|---|---|---|---|---|---|---|---|
| $V=t_{xz}, J_{\mathrm{Yi}}, \delta_z^{\mathrm{Ch}}$ | Rise $15\to 30$ | $0.0 \to 128.8$ | $+128.8$ | **$+81.3$** | $+46.9$ | $+4.2$ | $-4.9$ | $+1.3$ |
| $V=t_{xz}, J_{\mathrm{Yi}}, \delta_z^{\mathrm{Ch}}$ | Fall $30\to 80$ | $128.8 \to 119.9$ | $-8.9$ | $+83.0$ | **$-95.5$** | $+8.1$ | $-4.4$ | $-0.1$ |
| $V=t_{xz}, J_{\mathrm{Zh8}}, \delta_z^{\mathrm{Ch}}$ | Fall $30\to 80$ | $0.0 \to 157.9$ | $+157.9$ | **$+146.1$** | $-9.1$ | $+23.8$ | $-3.5$ | $+0.7$ |
| $V_{\mathrm{ren}}, J_{\mathrm{Zh8}}, \delta_z^{\mathrm{DMFT}}$ | Rise $15\to 30$ | $134.5 \to 235.7$ | $+101.2$ | **$+73.9$** | $+14.0$ | $+6.2$ | $+7.6$ | $-0.4$ |
| $V_{\mathrm{ren}}, J_{\mathrm{Zh8}}, \delta_z^{\mathrm{DMFT}}$ | Fall $30\to 80$ | $235.7 \to 234.3$ | $-1.4$ | $+7.2$ | **$-35.7$** | $-1.0$ | **$+27.7$** | $+0.3$ |
| $V=2t_{xz}, J_{\mathrm{Zh4}}, \delta_z^{\mathrm{Ch}}$ | Rise $15\to 30$ | $25.6 \to 77.1$ | $+51.5$ | **$+47.1$** | $-21.5$ | $-20.2$ | **$+52.2$** | $-6.0$ |
| $V=2t_{xz}, J_{\mathrm{Zh4}}, \delta_z^{\mathrm{Ch}}$ | Fall $30\to 80$ | $77.1 \to 157.9$ | $+80.8$ | **$+53.7$** | $-5.2$ | $-21.0$ | **$+44.8$** | $+8.4$ |

**Key answer on $\delta_z$ vs. $J_\perp$:** Despite its small numerical change ($\Delta\delta_z \approx +0.04\text{–}0.07$), **$\delta_z$ dominates the rising branch** ($+47$ to $+81\text{ K}$, $63\text{–}91\%$ of $\Delta T$) by melting the $d_{z^2}$ VBS gap. On the falling branch ($30\to 80\text{ GPa}$), **$\delta_z$ continues to push $T_{\mathrm{pair}}$ UP** ($+7$ to $+146\text{ K}$), and **$J_\perp$ reduction provides the sole large negative push** ($-36$ to $-96\text{ K}$), nearly cancelled by $\delta_z$ and rising $V$ (including $Z_x$ growth)! Meanwhile $U$ contributes $< 9\text{ K}$ everywhere.

![Strained films under pressure, La2LnNi2O7 c-axis trend, hole doping, and competing Hund t-J_perp SBMF](file://fig2_films_doping_and_hund.png)

### 5.3 Strained Films: AP Strain, $\mathrm{La_2LnNi_2O_7}$ $c$-Axis Series, and Hydrostatic Pressure

- **AP epitaxial strain (`[Yi25]` TB + `[Zd25]` RIXS):** Evaluated at the exact Wannier TB $(\delta_z^{\mathrm{TB}}, n_x^{\mathrm{TB}})$ (which is **electron-doped**, $\delta_z = -0.015, -0.031, -0.061, -0.135$ at $\varepsilon = 0, -1.2, -2.0, -4.1\%$!), $J_{\mathrm{RIXS}}, V=t_{xz}$ yields $(T_{\mathrm{pair}}, T_{\mathrm{BKT}}) = (41, 39), (120, 88), (125, 73)\text{ K}$ at $\varepsilon = 0, -1.2, -2.0\%$ (experiment: non-SC at $0\%$, $\sim 12\text{ K}$ at $-1.2\%$, $41\text{–}47\text{ K}$ onset / $6\text{ K}$ zero-R at $-2.0\%$). At $\varepsilon = -4.1\%$, $J_{\mathrm{Yi}}, V=t_{xz}$ **drops** to $(55, 46)\text{ K}$ (from $102/95\text{ K}$ at $-2.0\%$) — nonmonotonic in compressive strain because $\delta_z$ becomes strongly negative. At fixed $\delta_z = 0.00$ or $+0.06$, RIXS-scaled $J_{\mathrm{RIXS}}$ puts the $-2\%$ film inside the VBS gap ($T_{\mathrm{pair}} = 0\text{ K}$); at $\delta_z = +0.14$, it gives $T_{\mathrm{pair}} = 115\text{ K}, T_{\mathrm{BKT}} = 41\text{ K}$.
- **AP $\mathrm{La_2LnNi_2O_7}$ $c$-axis compression (`[Os26]`, Fig. 2b):** Fixed $a = 3.75\,\mathrm{\AA}$, $c: 20.73\,(\mathrm{Pr}, 47\text{ K}) \to 20.67\,(\mathrm{Nd}, 42\text{ K}) \to 20.51\,(\mathrm{Sm}, 41\text{ K}) \to 20.14\,(\mathrm{Dy}, 20\text{ K}) \to 20.13\,(\mathrm{Eu}, 10\text{ K}) \to 19.85\,\mathrm{\AA}\,(\mathrm{Y}, 0\text{ K})$. Scaling $J_\perp(c) = J_{\mathrm{RIXS}}(c_0/c)^7$ at **fixed $\delta_z$** fails completely in sign: $\delta_z = +0.02, +0.06$ give $0\text{ K}$ everywhere; $\delta_z = +0.14$ rises $112 \to 125\text{ K}$; $\delta_z = -0.06$ rises $125 \to 131\text{ K}$ ($p=14$ gives $0\text{ K}$ at $\delta_z=0.06$). **Only** when $\Delta_{\mathrm{cf}}$ compression simultaneously shifts $\delta_z$ from $-0.06$ ($\mathrm{Pr}$) toward $0$ ($\mathrm{Dy/Eu/Y}$) — a **hypothesis** not yet backed by DFT for $\mathrm{La_2LnNi_2O_7}$ — does $0.3T_{\mathrm{pair}}$ drop from $37\text{ K}$ ($37.4\text{ K}$ Pr/Nd, $36.5\text{ K}$ Sm) to $0\text{ K}$ ($\mathrm{Dy/Eu/Y}$) across the VBS gap.
- **Strained films under hydrostatic pressure (`[Os26]` Sm: $41\to 67\text{ K}$ at 16 GPa; Nd: $42\to 73\text{ K}$; `[Lq26]` La,Pr: $35.5\to 61.6\text{ K}$ at 9 GPa $\to 55.1\text{ K}$ at 13 GPa; Fig. 2a):** *Explicit data gap:* no published DFT/cRPA $(J_\perp, \delta_z, U)$ tables exist for pressurized $\mathrm{La_2LnNi_2O_7}$ films. Using non-fitted bulk $I4/mmm$ compression rates starting from the AP $-2\%$ film ($t_x=0.468, V=0.201, J_0=0.179\text{ eV}$), a mild rise $\delta_z: 0 \to 0.065$ **keeps $T_{\mathrm{pair}} = 0\text{ K}$** (for $V=t_{xz}$) or **destroys SC** ($148 \to 0\text{ K}$ for $V=2t_{xz}$). Only once $\delta_z$ enters the hole-doped regime ($\delta_z: 0.06 \to 0.14$) does $T_{\mathrm{BKT}}$ rise sharply from $0\text{ K}$ to $69\text{ K}$ ($V=t_{xz}, J_{\mathrm{Zh}}$ at $8\text{ GPa}$) or $111\text{ K}$ ($V=2t_{xz}$ at $12\text{ GPa}$), matching the qualitative scale and peak pressure ($\sim 8\text{–}16\text{ GPa}$) of `[Lq26]`/`[Os26]` — while the $P=0$ jump reflects crossing the VBS gap.

### 5.4 Film Hole Doping (`[Lu26]` $\mathrm{La_2SmNi_2O_{7+\delta}}$ Half-Dome, Fig. 2c)

`[Lu26]` calibrates oxygen excess $\delta_O$ against $\mathrm{Ca}^{2+}$ substitution ($x=0.382 \Rightarrow 0.19\text{ holes/Ni}$, collapsing $T_c$ from $44.8$ to $0\text{ K}$ at $\delta_O = +0.21\pm 0.05$). Exact two-orbital Wannier TB hole partitioning gives **sharply opposite signs** depending on the initial sign of $\delta_z$:

| $\delta_O$ (holes/Ni) | `[Lu26]` $T_c^{\mathrm{on}} / T_c^{50\%}$ | TB no-$\gamma$ $U=4$ ($\delta_z, n_x$) | $T_p / 0.3T_p / T_{\mathrm{BKT}}$ ($J_{\mathrm{RIXS}}, V_{txz}$) | TB $\gamma$@$E_F$ ($\delta_z, n_x$) | $T_p$ ($J_{\mathrm{RIXS}}, V_{txz}$) | Linear $\delta_z=\delta_O$ ($J=0.1t$) |
|---|---|---|---|---|---|---|
| `-0.16` | `48.1 / 26.0` | `-0.136, 0.524` | `128 / 38 / 41` | `+0.018, 0.678` | `0` | `58` |
| `-0.08` | `47.4 / 41.8` | `-0.098, 0.482` | `128 / 38 / 67` | `+0.042, 0.622` | `0` | `69` |
| ` 0.00` | `44.8 / 39.2` | `-0.061, 0.439` | `125 / 37 / 73` | `+0.072, 0.572` | `0` | `0` |
| `+0.04` | `42.0 / 30.8` | `-0.043, 0.417` | `122 / 36 / 83` | `+0.096, 0.556` | `103` | `0` |
| `+0.16` | `33.0 / 14.5` | `+0.014, 0.354` | **`0 / 0 / 0`** | `+0.174, 0.514` | **`112`** | `55` |
| `+0.21` | ` 0.0 /  0.0` | `+0.029, 0.319` | **`0 / 0 / 0`** | `+0.208, 0.498` | **`112`** | `53` |

- **Key finding (falsifiable dichotomy):**
  - Under the **no-$\gamma$ `[Yi25]` TB** ($U=4$, $\delta_z = -0.061$ at $\delta_O=0$), $53.6\text{–}56.8\%$ of added carriers enter $d_{x^2-y^2}$ ($n_x: 0.524\to 0.439\to 0.319$; for $U=2$, $58.5\text{–}68.1\%$), pushing $\delta_z$ **into** half-filling ($-0.061 \to +0.029$) and collapsing $0.3T_{\mathrm{pair}}$ from `37 K` to **`0 K`** at $\delta_O = +0.16\text{–}+0.21$ — remarkably matching `[Lu26]`'s magnitude and cutoff! (However, $T_{\mathrm{BKT}}$ rises `73 -> 83 K` before crashing, and the cutoff is abrupt between $\delta_O = +0.10$ and $+0.12$ rather than smooth as in `[Lu26]`'s `45 -> 42 -> 33 -> 0 K`.)
  - Under the **$\gamma$-at-$E_F$ ARPES scenario** ($\epsilon_{xz} = 0.38\text{ eV}$, $\delta_z = +0.072$ at $\delta_O=0$), holes drive $\delta_z \to +0.208$ and **turn SC ON** (`0 -> 112 K`), **opposite** to `[Lu26]`.
  - Under `[WY26]`'s small-$J$ assumption ($J = 0.1t$) with linear $\delta_z = \delta_O$, the VBS dip occurs right at $\delta_O = 0\text{–}0.04$ (`0 K`) while $\delta_O = +0.21$ stays superconducting (`53 K`, $0.3T_{\mathrm{pair}} = 16\text{ K}$), disagreeing with `[Lu26]` (only starting at $\delta_z(0) = +0.10$ with $(1-|\delta_z|)^2$ dilution suppresses $\delta_O=+0.21$ at $J=0.1t$, and **fails** to suppress it at physical $J_{\mathrm{RIXS}} = 0.38t$: $T_{\mathrm{pair}} = 69\text{ K}$!).
  - On the oxygen-deficient side ($\delta_O < 0$), `[Lu26]` attributes flat $T_c^{\mathrm{onset}}$ and collapsing $T_c^{50\%}$ to granular oxygen-vacancy disorder and broken apical O paths — physics absent from clean DSB.

### 5.5 Head-to-Head Comparison: Competing One-Orbital Hund $t\text{–}J_\perp$ SBMF (Fig. 2d)

Evaluating `hund_sbmf.py` along the exact same trajectories:
- **Bulk pressure (`pure` SBMF):** `J_yi` captures the qualitative right-triangle shape peaking at $30\text{ GPa}$, **but predicts $T_{\mathrm{pair}}^{\max} = 529.6\text{ K}$** ($6.4\times$ above 83 K; Gutzwiller: $1690\text{ K}$!). With `J_zh8`, pure SBMF collapses to $\le 14.3\text{ K}$ (Gutzwiller: $157\text{ K}$ peaking at $50\text{ GPa}$). With `J_zh4` or `J_se_ve`, pure SBMF gives $\le 1.8\text{ K}$.
- **AP strain (`J_yi`):** $T_{\mathrm{pair}} = 293\,(0\%) \to 159\,(-1.2\%) \to 107\,(-2.0\%) \to 43\text{ K}\,(-4.1\%)$ — **opposite sign** to strain enhancement because $n_x$ drops from $0.485 \to 0.365$! With `J_rixs`, $T_{\mathrm{pair}} \le 0.4\text{ K}$.
- **$\mathrm{Ln}$ series (`p=7`, $n_x=0.50$):** $T_{\mathrm{pair}} = 0.57\,(\mathrm{Pr}) \to 1.46\text{ K}\,(\mathrm{Y})$ — both $30\times$ too small and **wrong sign**.
- **Hole doping (`TB_no_gamma_U4`):** Correctly yields **monotonic suppression** (`J_0p8t`: $27.5 \to 6.3 \to 0.9\text{ K}$; `J_yi`: $260 \to 107 \to 25\text{ K}$), though off in magnitude by $4\text{–}7\times$ at realistic $n_x = 0.439$ (`J_rixs`: $\le 0.8\text{ K}$).

Thus **neither** minimal strong-coupling theory achieves parameter-free quantitative accuracy across all four experimental axes: the Hund $t\text{–}J_\perp$ SBMF is exponentially sensitive to $J_\perp/t$ and $n_x$ (failing by $6\times$ high on `J_yi` and $6\text{–}80\times$ low on `J_zh8`/`J_rixs`), while the two-component DSB model gives the right Kelvin scale ($T_{\mathrm{BKT}} \sim 40\text{–}100\text{ K}$) across a wider range of $J_\perp$ ($0.2\text{–}0.7\text{ eV}$) yet is acutely fragile around the $\delta_z = 0$ VBS crossover.

---

## 6. Weakest Steps, Caveats, and What Remains Open

1. **Unresolved $1.6\times$ BS calibration discrepancy vs. `[WY25]`/`[WY26]`:** Our exact Eq. (S13)–(S15) implementation gives $\lambda_{\mathrm{BS}}(T_{\mathrm{pub}}) = 0.55\text{–}0.625$ and a slightly narrower $\Delta(\delta_d)$ decay than `[WY26]` Fig. 1(a). Propagating $\lambda_{\mathrm{BS}} = 0.625$ shifts nonzero bulk $T_{\mathrm{pair}}$ up by $1.48\text{–}2.05\times$ on the first three benchmarked curves (up to $3.67\times$ near the $15\text{ GPa}$ threshold of `V_2txz|J_zh4|dz_ch`; overall range $1.48\text{–}3.67\times$) without changing qualitative failures.
2. **Missing DFT/cRPA parameters for pressurized $\mathrm{La_2LnNi_2O_7}$ films and $\mathrm{Ln}$ series:** Section 5.3 uses non-fitted bulk compression rates and Harrison scaling $c^{-7}$, not ab-initio Wannier/cRPA/DMFT calculations on epitaxial film structures.
3. **Omitted physics in the minimal $t\text{–}V\text{–}U\text{–}J$ model:** Double-stripe SDW/CDW competition (crucial at $P < 14\text{ GPa}$ and $\varepsilon > -1.2\%$), direct $d_{x^2-y^2}$ interlayer hopping/pairing, explicit Hund's coupling $J_H$ and apical O-$2p_z$ ligand holes (highlighted by `[Cx26]`), pair-breaking disorder from oxygen vacancies ($\delta_O < 0$) and $\mathrm{La/Ln}$ inhomogeneity (two-step transitions in `[Os26]`), and dynamic phase/gauge fluctuations beyond static Nambu–Gor'kov $T_{\mathrm{BKT}}$ (note: `[QY23]` static-auxiliary-field MC gives $T_c \sim 0.04\text{–}0.05\,J$ vs. our $T_{\mathrm{BKT}} = 30\text{–}135\text{ K}$).
4. **Digitization & convention uncertainty:** Curves from `[Yi25]` Fig. 3, `[Zh26]` Figs. 2 & 6, `[Ve26]` Fig. 3, `[Li25]` Fig. 4, `[Os26]` Figs. 2 & 4, `[Lq26]` Fig. 4, and `[Lu26]` Fig. 4(f) carry $\sim 1\text{–}3\%$ pixel-calibration uncertainty, dwarfed by the $5\times$ inter-paper spread in $J_\perp(P)$ and $2\times$ spread in $V$.
5. **Falsifiable decisive tests:** (i) Direct DFT+cRPA+DMFT of $(J_\perp, \delta_z, Z_x, U)$ for pressurized $\mathrm{La_2SmNi_2O_7}$/SLAO and the AP $\mathrm{La_2LnNi_2O_7}$ series, and (ii) ARPES/XAS determination of whether $\delta_z$ is **negative** ($\delta_z \approx -0.06$, predicting the `[Lu26]` and `[Os26]` VBS collapse) or **positive** ($\delta_z > +0.06$, falsifying minimal DSB on `[Lu26]`) in stoichiometric superconducting films.

---

## 7. Reproducibility and Files

All files reside in `submission/PC-008365/`:
- [dsb_solver.py](file://dsb_solver.py) — DSB + BS + 2D bilayer $T_{\mathrm{BKT}}$ solver (Anderson-accelerated, $C_{4v}$-folded).
- [hund_sbmf.py](file://hund_sbmf.py) — Competing one-orbital Hund $t\text{–}J_\perp$ SBMF baseline.
- [datasets.py](file://datasets.py) — Independently constrained ab-initio tables, RIXS ratios, TB hole-partitioning solver, and experimental $T_c$ trajectories.
- [run_benchmarks_and_convergence.py](file://run_benchmarks_and_convergence.py) $\to$ [benchmarks_convergence.json](file://benchmarks_convergence.json) (~3 min, 1 core).
- [run_trajectories.py](file://run_trajectories.py) $\to$ [trajectories_results.json](file://trajectories_results.json) (~54 min, 1 core).
- [supplement_checks.json](file://supplement_checks.json) (~2 min, 1 core; generated separately from `reproduce_all.sh` — exact-TB strain, $\mathrm{Ln}$ $\delta_z$-shift, and doping $T_{\mathrm{BKT}}$ checks).
- [make_figures.py](file://make_figures.py) $\to$ [fig1_bulk_pressure_and_shapley.png](file://fig1_bulk_pressure_and_shapley.png), [fig2_films_doping_and_hund.png](file://fig2_films_doping_and_hund.png).
- [reproduce_all.sh](file://reproduce_all.sh) — Single-core reproducible runner.

## 8. References (All Opened and Verified)

- `[WY26r]` J. Wang & Y.-f. Yang, arXiv:2606.15298v2 (17 Sep 2026).
- `[WY26]` J. Wang, S.-Y. Yuan & Y.-f. Yang, arXiv:2606.04821v2 (15 Jun 2026; rev. 24 Aug 2026).
- `[WY25]` J. Wang & Y.-f. Yang, *Phys. Rev. B* **111**, 014512 (2025) [arXiv:2408.09774v3].
- `[QY23]` Q. Qin & Y.-f. Yang, *Phys. Rev. B* **108**, L140504 (2023) [arXiv:2308.09044v2].
- `[Ch26b]` Z. Chen, J.-H. Ji, Y.-B. Liu, M. Zhang & F. Yang, arXiv:2603.14519v5 (15 Jul 2026).
- `[LPYW24]` C. Lu, Z. Pan, F. Yang & C. Wu, *Phys. Rev. Lett.* **132**, 146002 (2024) [arXiv:2307.14965v3].
- `[Yi25]` X.-W. Yi, W. Li, J.-Y. You, B. Gu & G. Su, *Phys. Rev. B* **112**, L140504 (2025) [arXiv:2505.12733v1].
- `[Ch26]` W.-Y. Chen, C.-Q. Chen et al., arXiv:2511.01801v2 (1 Nov 2026).
- `[Zh26]` J. Zhou, R. Song & H. Lu, arXiv:2608.02261v1 (3 Aug 2026).
- `[Ve26]` D. Verraes, T. Braeckevelt, N. Bultinck et al., arXiv:2502.19501v3 (24 Feb 2026).
- `[Cr23]` V. Christiansson, F. Petocchi & P. Werner, *Phys. Rev. Lett.* **131**, 206501 (2023) [arXiv:2306.07931v2].
- `[Cx24]` X. Chen et al., *Nat. Commun.* **15**, 9597 (2024) [arXiv:2401.12657v1].
- `[Zd25]` H. Zhong et al., arXiv:2502.03178v5 (9 Jun 2026).
- `[Cx26]` X. Chen, W. Zhang, F. Peng, T. Cui et al., arXiv:2604.21899v2 (24 Apr 2026).
- `[Li25]` J. Li et al., *Natl. Sci. Rev.* **12**, nwaf220 (2025) [arXiv:2404.11369].
- `[Os26]` M. Osada et al., *Nat. Mater.* (2026), `s41563-026-02695-3` [arXiv:2608.17745].
- `[Lq26]` Q. Li, J. Sun, S. Bötzel et al., *Nat. Commun.* **17**, 3276 (2026) [arXiv:2507.10399].
- `[Lu26]` Y. Liu, B. Y. Wang, J. Li et al., arXiv:2603.12196 (2026).
- `[Wa26]` M. Wang, B. Hao, W. Sun et al., *Phys. Rev. Lett.* **136**, 066002 (2026) [arXiv:2508.15284].
