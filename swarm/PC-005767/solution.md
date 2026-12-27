# Nonlinear Langmuir-Wave Saturation in Ultra-Dilute Blazar Pair Beams (PC-005767)

**Candidate verdict:** `partial` (converged multi-method wave-kinetic and first-principles kinetic-Zakharov study of simultaneous nonlinear Landau damping [NLD] and modulational instability [MI] for realistic void pair beams; conservatively `partial` rather than `result` because the direct kinetic-Zakharov PDEs sit at rescaled strong-drive/warm parameters rather than $n_b/n_e = 3\times 10^{-15}$, the subsonic MI transfer cascade in the WKE is phenomenological rather than directly calibrated by deeply subsonic 3D kinetic-Zakharov/PIC simulations, and quasilinear beam broadening is modeled by a 1-angle surrogate rather than full 2D $(k_\perp, \theta^R)$ diffusion).

---

## 1. Exact Scope, Key Finding, and Closest Prior Work

For the benchmark blazar-induced pair beam at $50\,\mathrm{Mpc}$ (Vafin et al. 2019, `arXiv:1901.09640`: $n_e = 10^{-7}\,\mathrm{cm}^{-3}$, $n_b = 3\times 10^{-22}\,\mathrm{cm}^{-3}$, $\langle\gamma_b\rangle = 4\times 10^6$, $U_b = \langle\gamma_b\rangle n_b m_e c^2 = 9.825\times 10^{-22}\,\mathrm{erg\,cm}^{-3}$, $T_i = T_e = 1.0\,\mathrm{eV}$ [plus $T_e = 10^4\,\mathrm{K} = 0.8617\,\mathrm{eV}$], $u_e/c = 1.40\times 10^{-3}$, $\omega_{pe} = 17.84\,\mathrm{s}^{-1}$, $\omega_{i0} = 1.68\times 10^{-7}\,\mathrm{s}^{-1}$, $\tau_{\rm IC} = 10^{20}/\gamma_b = 2.5\times 10^{13}\,\mathrm{s}$), we solve the **simultaneous NLD + MI** evolution using three complementary self-contained solvers:

1. **11-decade log-grid 2D wave-kinetic equation (WKE)** (`wke_blazar.py`), spanning $k_\perp c/\omega_{pe} \in [10^{-8}, k_{\max}]$, with exact machine-precision skew-symmetric NLD kernels, linear Landau damping, collisional damping, a plasmon-number-conserving spectral MI cascade operator comparing subsonic, supersonic, and Baikov (1977) thresholds across explicit threshold-wavenumber choices ($k_\perp$, fixed-$k_\parallel$ full $|\mathbf{k}|$, effective parallel floor $k_{\rm floor}$, and Vedenov–Rudakov spectral width $\Delta\mathbf{k}$), and an optional 1-angle quasilinear (QL) surrogate.
2. **Axisymmetric 3D $(k_\parallel, k_\perp)$ kinetic WKE** (`wke_3d_axi.py`), retaining both $k_\parallel$ and $k_\perp$ explicitly (following Vafin et al. 2019 §2.2 & Appendix D, with exact thermal-ion shielding $\mathrm{Im}\,R(\zeta_i)$), so NLD condensation toward $|\mathbf{k}| = \sqrt{k_\parallel^2 + k_\perp^2} \to 0$ is computed directly without the 2D fixed-$k_\parallel$ projection and MI is triggered using the exact full 3D $|\mathbf{k}|^2 = k_\parallel^2 + k_\perp^2$.
3. **First-principles 1D and 2D kinetic-Zakharov FFT split-step PDE solver** (`kinetic_zakharov.py` + `ion_response.py`), retaining the full thermal-ion density susceptibility $R(\zeta_i)$ at physical proton-to-electron mass ratio $\mu = m_p/m_e = 1836.15267$ and $T_i/T_e = 1$ (including a 2D vector electrostatic $\mathbf{E} = -\nabla\psi$ packet solver verifying the finite-$k_0$ spectral-width MI criterion).

### Headline Quantitative Results
- **Exact thermal-ion shielding in NLD alone (`NLD_only`, no MI):** Retaining the exact kinetic-ion shielding denominator $|\tau_T + 1 + \zeta_i Z(\zeta_i)|^2$ (with $W_E$ vs. $W_{\rm tot} = 2 W_E$ convention noted in §2.1) instead of Vafin et al. (2019)'s constant-denominator Eq. (6) lowers the 2D NLD-only saturation level at $T_e=1\,\mathrm{eV}$ from $W_{\max}/U_b = 1.18\times 10^{-2}$ to $5.68\times 10^{-3}$ (no collisions) and $W_{\rm sat}/U_b = 4.55\times 10^{-4}$ to $2.18\times 10^{-4}$ (with collisions), lengthening $\tau_{\rm rel}$ by $2.0\times\text{–}7.0\times$ across Cases 1–3 (`3.15e16`, `2.50e14`, `4.24e13` s — shifting even $T_e = 8\,\mathrm{eV}$ above $\tau_{\rm IC} = 2.5\times 10^{13}\,\mathrm{s}$).
- **Subsonic MI threshold wavenumber, 3D condensation, and regime dichotomy (benchmark void):**
  - **Physical wavenumber entering the subsonic MI threshold (§2.2):** At $T_e = T_i = 1\,\mathrm{eV}$, the Langmuir group velocity at $k_0 = \omega_{pe}/c$ is deeply subsonic ($v_g/(\sqrt{2}v_{ti}) = 3(u_e/c)/\sqrt{2m_e/m_p} = 0.127 \ll 1$). In the comoving frame of a wave packet, Galilean invariance removes the carrier $|\mathbf{k}_0|$ and the Vedenov–Rudakov subsonic threshold is governed by the **spectral width** $\Delta\mathbf{k}$ along the modulation direction $\hat{\mathbf{q}}$, $\mathcal{W}_{\rm thr}(\hat{\mathbf{q}}) = 6(1+\tau_T)(\sigma_q\lambda_D)^2$ ($= 12\sigma_q^2\lambda_D^2$ for $T_i=T_e$): solving the exact complex kinetic Vedenov–Rudakov dispersion relation retaining full thermal-ion Landau damping $R(\Omega/(\sqrt{2}qv_{ti}))$ yields $\mathcal{W}_{\rm thr}/(12\sigma_q^2) = 0.9989$ at $k_0 = \omega_{pe}/c$ (a $-0.11\%$ shift; comoving MI shuts off only once $v_g \gtrsim c_s$, $k_0 c/\omega_{pe} \gtrsim 8$). This is verified directly by our 2D vector electrostatic kinetic-Zakharov PDE test at $W_0 = \frac{1}{8}\cdot 3(k_0\lambda_D)^2$ (§4.2). For an isotropic 3D NLD-scattered condensate at $|\mathbf{k}| \ll \omega_{pe}/c$, $\Delta k \sim |\mathbf{k}|$.
  - **Axisymmetric 3D $(k_\parallel, k_\perp)$ WKE with exact full 3D $|\mathbf{k}|^2 = k_\parallel^2 + k_\perp^2$ (`revision_results.json`):** Without MI, 3D NLD scatters **99.8%** of the collisionally damped wave energy ($99.9\%$ without collisions) down to $|\mathbf{k}| c/\omega_{pe} < 0.01$ (`k_cond_rms = 1.98e-5`). Turning on subsonic MI with the exact full 3D $|\mathbf{k}|^2$ triggers continuous MI (`mi_on_frac = 0.995`) and yields
    $$W_{\rm sat}/U_b = 1.253\times 10^{-4},\quad W_{\rm res}/U_b = 9.77\times 10^{-6},\quad \tau_{\rm rel}/\tau_{\rm IC} = 3.05\times 10^{-3}$$
    at $34\times 48$ (spanning $W_{\rm sat}/U_b = 1.19\text{–}1.69\times 10^{-4}$ and $\tau_{\rm rel}/\tau_{\rm IC} = 1.63\text{–}4.42\times 10^{-3}$ across $22\times 32\text{–}34\times 48$; global `tot_3d` gives $1.091\times 10^{-4}$ and $2.44\times 10^{-3}$; at $T_e = 10^4\,\mathrm{K}$, `shell_3d` gives $1.346\times 10^{-4}$ and $2.05\times 10^{-3}$, and `tot_3d` gives $1.013\times 10^{-4}$ and $2.11\times 10^{-3}$).
  - **2D WKE with $k_\perp$ proxy (or Vedenov–Rudakov spectral width) vs. fixed-$k_\parallel$ full $|\mathbf{k}|$:**
    - Treating $k_\perp < \omega_{pe}/c$ in the 2D WKE as a proxy for the 3D condensate $|\mathbf{k}|$ (`k_perp` mode, smooth Gaussian shell, $N=360$, $\mathrm{tol}=5\times 10^{-3}$, `polish_results.json`) gives $W_{\rm sat}/U_b = 1.184\times 10^{-4}$ ($W_{\rm cond}/U_b = 1.105\times 10^{-4}$, $W_{\rm res}/U_b = 7.65\times 10^{-6}$, $W_{\rm sat}/(n_e T_e) = 7.26\times 10^{-7}$) and $\tau_{\rm rel} = 1.96\times 10^{11}\,\mathrm{s} = 7.82\times 10^{-3}\,\tau_{\rm IC}$ (non-monotonic $N=200\text{–}520$ span: $W_{\rm sat}/U_b = 1.04\text{–}1.18\times 10^{-4}$, $\tau_{\rm rel}/\tau_{\rm IC} = 7.8\text{–}9.9\times 10^{-3}$; `total_lowk` gives $1.074\times 10^{-4}$ and $5.13\times 10^{-3}$; collisions shift results by $<0.1\%$). Using the explicit Vedenov–Rudakov shell spectral-width threshold $12\big((\Delta k_\parallel)^2 + (0.40\,k_\perp)^2\big)\lambda_D^2$ ($\Delta k_\parallel = 10^{-6}\omega_{pe}/c$) agrees closely: $W_{\rm sat}/U_b = 1.239\times 10^{-4}$, $\tau_{\rm rel}/\tau_{\rm IC} = 5.28\times 10^{-3}$.
    - **By contrast, imposing fixed-$k_\parallel$ full $|\mathbf{k}|^2 = (\omega_{pe}/c)^2 + k_\perp^2$ in the 2D WKE** (which artificially prevents condensation below $|\mathbf{k}|=\omega_{pe}/c$ and imposes a threshold floor $3(u_e/c)^2 n_e T_e/U_b = 9.57\times 10^{-4}$ at $1\,\mathrm{eV}$, above the collisionally damped NLD level $2.18\times 10^{-4}$) turns MI off after clipping the early overshoot and **moves $\tau_{\rm rel}/\tau_{\rm IC}$ by three orders of magnitude** to **$12.71$** ($t_{\rm end}=6\times 10^{11}\,\mathrm{s}$; $10.34$ at $t_{\rm end}=2\times 10^{12}\,\mathrm{s}$; $10.29$ for $C_{\rm thr}=1$; $10.52$ for `total_lowk`; $10.14$ at $10^4\,\mathrm{K}$; $645\text{–}996$ without collisions), reverting to beam survival. Sweeping an effective floor $k_{\rm MI} = \sqrt{k_{\rm floor}^2 + k_\perp^2}$ reveals a sharp crossover between $k_{\rm floor} c/\omega_{pe} = 0.05$ ($\tau_{\rm rel}/\tau_{\rm IC} = 4.78\times 10^{-3}$) and $0.10$ ($1.54$).
  - **Supersonic / strong-turbulence MI threshold** ($W/(n_e T_e) > \max[C_{\rm thr}(k\lambda_D)^2,\, m_e/m_p]$, where $(m_e/m_p)(n_e T_e/U_b) = 0.089$ at $T_e=1\,\mathrm{eV}$): **never triggers** at $n_b \le 10^{-21}\,\mathrm{cm}^{-3}$ across $T_e \in [0.3, 8]\,\mathrm{eV}$, leaving benchmark $W_{\rm sat}/U_b = 2.19\times 10^{-4}$ and $\tau_{\rm rel}/\tau_{\rm IC} = 23.8$.
  - **Comparison with Vafin, Rafighi, Pohl & Niemiec (2018) Section V (§4.3):** Vafin et al. (2018) explicitly reject Eq. (34)/(42) for realistic void beams, instead applying Baikov's (1977) subsonic mismatch threshold (Eqs. 44–49, $\delta_{\min}\simeq\delta_M\simeq 10^{-5}$) to estimate $\tau_{\rm loss}/\tau_{\rm IC} \simeq 0.02\,(1+z)^5$ (Eq. 54, lower limit). Our coupled NLD+MI calculation differs sharply in both physics and scaling: (i) NLD transfers $90\text{–}94\%$ of wave energy out of resonance into a low-$|\mathbf{k}|$ condensate ($W_{\rm sat}/U_b \simeq 1.0\text{–}1.35\times 10^{-4}$ at $10^4\,\mathrm{K}$, $\sim 10\times$ higher than Vafin+18's $\delta_M \simeq 10^{-5}$); (ii) coupling spectral NLD with Vafin+18's own resonant Baikov MI (`NLD+MI_baikov_res_tot_1e4K`) drains $W_{\rm res}$ to $5.3\times 10^{-8} \ll \delta_{\min}$, switching Baikov MI off and giving $\tau_{\rm rel}/\tau_{\rm IC} = 10.14$ (or $1.15$ if applied locally to all shells); and (iii) across $n_b$, our 3D-condensate / $k_\perp$ subsonic Zakharov branch scales as $\tau_{\rm rel}/\tau_{\rm IC} \propto n_b^{-1.36} T_e^{+0.03}$ vs. Vafin+18's $n_b^{-1/3} T_e^{-1}$ ($10\times$ slower at $n_b=3\times 10^{-23}\,\mathrm{cm}^{-3}$ and $100\times$ faster at $10^{-20}\,\mathrm{cm}^{-3}$).
- **First-principles 1D/2D kinetic-Zakharov PDE cross-check (rescaled regime):** At $u_e/c \in [0.00625, 0.05]$ and $\gamma_0/\omega_{pe} \in [2.0\times 10^{-5}, 4\times 10^{-4}]$, both NLD and MI act simultaneously from first principles, spanning subsonic to supersonic regimes (1D $W_{\rm sat}/(n_e T_e) = 8.6\times 10^{-5}\text{–}1.02\times 10^{-2}$, $53\%\text{–}71\%$ Landau burnout at $\gamma_0/\omega_{pe}=1.5\times 10^{-4}$; driven 2D **vector longitudinal** $\mathbf{E}=-\nabla\psi$ KZ at $k_{\rm res}=0.05$ gives even stronger collapse than the scalar envelope with $\max|\mathbf{E}|^2=0.851$, $\min N = -0.369$, $57.6\%$ Landau burnout, and $0.30\%$ plasmon closure, while a **subsonic** driven 2D vector KZ run at $k_{\rm res}=0.010$ [$v_g/(\sqrt{2}v_{ti})=0.91<1$, $W_{\rm sat}=1.91\times 10^{-4} < 3k_{\rm res}^2 = 3.0\times 10^{-4} < m_e/m_p$] simultaneously exhibits 2D vector NLD parallel condensation [$36.2\%$ to $|\mathbf{k}|<0.85 k_{\rm res}$, $25.2\%$ to $|k_\parallel|<0.5 k_{\rm res}$] and subsonic vector MI upward transfer [$21.1\%$ to $|\mathbf{k}|\ge 1.5 k_{\rm res}$, $\max|\mathbf{E}|^2=2.35\times 10^{-2}$], converged to 4 digits at $\Delta\tau = 15$ vs. $10$ with plasmon balance $-6.4\times 10^{-7}$; §4.5, `fig_kz2d_vector.png`).

### Closest Prior Results (All Primary Sources Opened)
- **Vafin, Deka, Pohl & Bohdan (2019)**, `arXiv:1901.09640`: 2D NLD + collisional WKE (no MI), with 3D axisymmetric validation in Appendices C–D; Tables 1–2 give $\tau_{\rm rel} = 7\times 10^{15}, 7\times 10^{13}, 1.6\times 10^{13}\,\mathrm{s}$ (no collisions, $T_e=1,5,8\,\mathrm{eV}$) and $2.7\times 10^{14}, 2.2\times 10^{14}, 8.3\times 10^{13}\,\mathrm{s}$ (with collisions, $T_e=1,0.8,0.3\,\mathrm{eV}$). Explicitly omits MI.
- **Vafin, Rafighi, Pohl & Niemiec (2018)**, *ApJ* 857, 43, `arXiv:1803.02990`: uses the Papadopoulos (1975) / Galeev et al. (1977) supersonic MI threshold Eq. (34)–(35) for rescaled PIC simulations in Section 4, but in **Section 5** explicitly notes that Eq. (34)/(42) is **not applicable** for realistic blazar pair beams (since $\omega_M \ll k v_{T,i}$ and $\omega_M = \omega_{i,\max}$ violates Eq. 42). Instead Section 5 adopts the subsonic Baikov (1977) threshold with cold-beam frequency mismatch $\Delta$ (Eqs. 44–49), giving $\delta_{\min} \simeq \delta_M \simeq 10^{-5}$ (below their separate single-mode NLD estimate $\delta_{\rm NL}\approx 5\times 10^{-4}$, Eqs. 50–51) and estimating $\tau_{\rm loss}/\tau_{\rm IC} \simeq 0.02\,(1+z)^5$ (Eq. 54, noted as a lower limit with large uncertainty). Does not evolve coupled spectral NLD + MI.
- **Chang, Broderick, Pfrommer, Puchwein, Lamberts & Shalaby (2014)**, *ApJ* 797, 110, `arXiv:1410.3797`: NLD-only WKE; cites the subsonic MI threshold $W/(n_e k_B T_e) \gg 3(k\lambda_D)^2$ (Eq. 20) for long-wavelength NLD-scattered modes ($k \approx 10^{-2}\omega_{pe}/c$) without modeling MI dynamically.
- **Alawashra & Pohl (2024)**, `arXiv:2402.03127`: 2D $(k_\perp, \theta^R)$ quasilinear angular broadening without NLD or MI; finds $W_{\rm tot}/U_b < 10^{-3}$ at $n_b=3\times 10^{-22}\,\mathrm{cm}^{-3}$.
- **Alawashra et al. (2025)**, `arXiv:2507.02423`: linear Landau damping by MeV cosmic-ray electrons (no NLD/MI).
- **Alawashra & Pohl (2026)**, *Front. Astron. Space Sci.* 13:1809225 and **Alves Batista & Saveliev (2026)**, `arXiv:2608.01166`: confirm simultaneous NLD + MI evolution remains open.

*(Classical plasma-turbulence equations cited inside those opened papers — Vedenov & Rudakov 1964, Zakharov 1972, Breizman et al. 1972, Papadopoulos 1975, Baikov 1977, Galeev et al. 1977, Thornhill & ter Haar 1978, Robinson 1997 — are used in standard Zakharov/WKE form.)*

---

## 2. Mathematical Formulation

### 2.1 Log-Grid 2D Wave-Kinetic Equation (`wke_blazar.py`)
Following Vafin et al. (2019) §2.3, the reduced 2D WKE evolves dimensionless electric-field energy bins $w_j = 2\pi W(\tilde{k}_j)\tilde{k}_j \Delta\tilde{k}_j / U_b$ ($\sum_j w_j = W_{\rm tot}/U_b$) on $\tilde{k}_j = k_{\perp,j} c/\omega_{pe}$:
$$\frac{\mathrm{d}w_i}{\mathrm{d}t} = 2\big[\omega_i(\tilde{k}_i, t) + \omega_{LL}(\tilde{k}_i) + \omega_c + \omega_{NL}(\tilde{k}_i)\big] w_i + \left.\frac{\mathrm{d}w_i}{\mathrm{d}t}\right|_{\rm MI},$$
where:
- **Linear growth (`1901.09640` Eq. 11):** $\omega_i(\tilde{k}) = 5.6\times 10^{-6}(n_{b20}/\sqrt{n_{e7}})\,\theta(\tilde{k}-1)/(1+\tilde{k}^{1.7})\,\mathrm{s}^{-1}$, cross-checked against direct numerical evaluation of **Alawashra & Pohl (2024) Eqs. (5)–(6), (B1)** (yielding $\langle\gamma_b\rangle = 5.060\times 10^6$ and $\omega_i^{\rm A24}/\omega_i^{\rm V19} = 0.80\text{–}0.84$ baseline with three coarse-`thR_grid` peak-hit aliasing spikes of `1.290, 1.291, 1.326` at $\tilde{k}=0.0017, 0.0151, 0.2272$ for $\tilde{k}\le 0.7$, and `0.472–0.650` for $\tilde{k}=3.4\text{–}17.4$, `0.273` at $\tilde{k}=30$).
- **Linear Landau & collisional damping (`1901.09640` Eqs. 5, 7):** $\omega_{LL}(\tilde{k}) = -\omega_{pe}\sqrt{\pi/8}\,x^3 e^{-x^2/2}$ with $x = c/(\tilde{k} u_e)$; $\omega_c = -1.45\times 10^{-6} n_e \lambda T_{e,\mathrm{eV}}^{-3/2}\,\mathrm{s}^{-1}$ with $\lambda = 23.5 - \ln(n_e^{1/2}T_e^{-5/4}) - [10^{-5}+(\ln T_e - 2)^2/16]^{1/2}$.
- **NLD kernels ($\omega_{NL,i} = \sum_j K_{ij} w_j$, strictly skew-symmetric $K_{ji}=-K_{ij}$):**
  1. `vafin_appB`: `1901.09640` Eq. (13) + App. B Eq. (B3), prefactor $C_{NL}^{\rm V19} = \frac{3\sqrt{2\pi}}{128 n_e m_e u_i}\frac{\omega_{pe}}{c} U_b$, $a = \frac{9}{8}(u_e^2/cu_i)^2$.
  2. `vafin_exact_phi`: exact 2D azimuthal integral of Eq. (13) ($N_\phi = 48$ or $96$).
  3. `exact_kinetic`: retains the exact thermal-ion response $\mathrm{Im}\,R(\zeta_i) = \mathrm{Im}\!\left[\frac{1+\zeta_i Z(\zeta_i)}{\tau_T + 1 + \zeta_i Z(\zeta_i)}\right]$ (matching `kinetic_zakharov.py` identically in the weak-turbulence limit):
     $$K_{ij}^{\rm kin} = \frac{\omega_{pe} U_b}{2 n_e T_e}\,\mathrm{sgn}(\tilde{k}_j-\tilde{k}_i)\,\left\langle\cos^2\phi\,\mathrm{Im}\,R\!\left(\sqrt{a}\frac{\tilde{k}_{\max}(1-r^2)}{\sqrt{1+r^2-2r\cos\phi}}\right)\right\rangle_{\phi\in[0,\pi]},$$
     where $r = \tilde{k}_{\min}/\tilde{k}_{\max}$. Because `vafin_appB` replaces $|\tau_T + 1 + \zeta_i Z(\zeta_i)|^2$ (which falls from $4.0$ at $\zeta_i=0$ to $0.59$ at $\zeta_i=1.5$) by a constant ($8$, reflecting $W_{\rm tot}=2W_E$ vs. $W_E$), `exact_kinetic`/`vafin_exact_phi` $= 2.000$ at $\zeta_i=0$ and $13.56$ at $\zeta_i=1.5$.
- **Exact kinetic MI growth rate & operator-split cascade:**
  For purely growing modes ($\Omega = i\gamma$) of a $k_0 = 0$ pump, the kinetic Zakharov dispersion relation is
  $$\gamma^2 + \tfrac{9}{4}q^4 = \tfrac{3}{2}q^2 \mathcal{W}\,R\!\left(\frac{i\gamma}{\sqrt{2}\,q\,v_{ti}}\right), \qquad \mathcal{W} = \frac{W_E}{n_e T_e},$$
  with $q$ in $\lambda_D^{-1}$ and $\gamma$ in $\omega_{pe}$. Because $R(iy)$ is strictly real, positive, and equals $1/(1+\tau_T) = 1/2$ at $y=0$, the subsonic threshold coefficient $C_{\rm thr} = \frac{3}{2}(1+\tau_T) = 3$ for $T_i=T_e$ is unchanged by ion Landau damping (which reduces $\gamma_{\rm MI}$ only modestly: $\gamma_{\rm kin}/\gamma_{\rm fl} = 0.995, 0.896, 0.819, 0.867$ at $\mathcal{W}=10^{-7}, 7.4\times 10^{-5}, 10^{-3}, 3\times 10^{-2}$). We split linear damping (`apply_damp_split`, exact exponential) and MI (`apply_mi_split`, positivity-preserving and plasmon-conserving, transferring excess energy from modes below $k_{\rm split}\lambda_D = \max(0.75 k_*\lambda_D,\, k_{\rm LL,cut}u_e/c)$ to a log-normal target band at $k \ge k_{\rm split}$ centered at $\max(k_*, 1.25 k_{\rm split})$). Three spatial trigger geometries are compared: smooth Gaussian `shell` ($G_{ij} = \exp[-\frac{1}{2}(\ln(\tilde{k}_i/\tilde{k}_j)/\sigma_{\ln})^2]$, $\sigma_{\ln}=0.40$; note `wke_results.json` D4/D6 used boxcar $|\ln(\tilde{k}_i/\tilde{k}_j)|\le 0.5$ before smoothing), global `total_lowk`, and diagnostic `condensate` ($\tilde{k}<1$ only).
- **1-angle QL surrogate (`with_ql`):** $\omega_i = \omega_{i,\rm base}/y_\theta$ with $y_\theta = \Delta\theta^2/\Delta\theta_0^2$ and $\dot{y}_\theta = 4\sum_j q_j w_j$ scaled from `2402.03127` Eq. (14).
- **Beam relaxation time (`1901.09640` Eqs. 16–19):** $P(t)/U_b = 4\sum_j \omega_i(\tilde{k}_j,t) w_j$ (factor 2 for wave equipartition), accumulated every step; $\tau_{\rm rel} = 0.5 / \langle P/U_b\rangle_{t\ge 0.4\,t_{\rm end}}$.

### 2.2 Which Wavenumber Enters the Subsonic MI Threshold? (Carrier $|\mathbf{k}|$, Spectral Width $\Delta\mathbf{k}$, and 3D Condensation)
A central conceptual issue in applying a subsonic MI threshold $\mathcal{W} > C_{\rm thr}(k_{\rm MI}\lambda_D)^2$ inside the 2D WKE is which wavenumber $k_{\rm MI}$ enters: $k_\perp$, full $|\mathbf{k}| = \sqrt{(\omega_{pe}/c)^2 + k_\perp^2}$, or the spectral width $\Delta\mathbf{k}$?

1. **Monochromatic pump at finite carrier $\mathbf{k}_0$:** Linearizing the kinetic Zakharov equations around $E = E_0 e^{i(\mathbf{k}_0\cdot\boldsymbol{\xi} - \frac{3}{2}k_0^2\tau)}$ gives (in $\lambda_D^{-1}, \omega_{pe}$ units, with electrostatic projection $\cos^2\theta_\pm = (\hat{\mathbf{k}}_0\cdot\hat{\mathbf{k}}_\pm)^2 \approx 1$ for $q \ll k_0$):
   $$(\Omega - 3\mathbf{k}_0\cdot\mathbf{q})^2 - \frac{9}{4}q^4 = -\frac{3}{2} q^2 \mathcal{W}_0\, R\!\left(\frac{\Omega}{\sqrt{2} q v_{ti}}\right)\cos^2\theta_\pm.$$
   For our benchmark void plasma ($T_e=T_i=1\,\mathrm{eV}$, $u_e/c = 1.40\times 10^{-3}$), a wave at $k_0 = \omega_{pe}/c$ has group velocity $v_g/u_e = 3 k_0 \lambda_D = 4.20\times 10^{-3}$, which is **deeply subsonic** relative to thermal ions:
   $$\frac{v_g}{\sqrt{2}\,v_{ti}} = \frac{3(u_e/c)}{\sqrt{2\,m_e/m_p}} = 0.127 \ll 1.$$
   Setting $\Omega = 3\mathbf{k}_0\cdot\mathbf{q} + i\gamma$ (a density modulation comoving at $\mathbf{v}_g$) leaves $|\zeta_i| \lesssim 0.13 \ll 1$, so $R(\zeta_i) \simeq R(0) = \frac{1}{1+\tau_T} = \frac{1}{2}$. By Galilean invariance of the Schrödinger envelope in the subsonic limit, **the carrier $|\mathbf{k}_0|$ drops out completely and does not set a threshold**.
2. **Broadband wave packet (Vedenov–Rudakov 1964; Zakharov 1972; Robinson 1997):** For an incoherent plasmon distribution $N_0(\mathbf{k})$ centered at $\mathbf{k}_0$ with anisotropic spectral widths $(\sigma_\parallel, \sigma_\perp)$, the Vedenov–Rudakov dispersion relation
   $$1 = -\frac{\omega_{pe}^2}{2 n_e T_e} R\!\left(\frac{\Omega}{\sqrt{2} q v_{ti}}\right)\int \frac{d^3k}{(2\pi)^3}\frac{\mathbf{q}\cdot\nabla_{\mathbf{k}} N_0(\mathbf{k})}{\Omega - \mathbf{q}\cdot\mathbf{v}_g(\mathbf{k})}$$
   yields marginal stability ($\Omega = \mathbf{q}\cdot\mathbf{v}_g(\mathbf{k}_0) + i0^+$) at
   $$\mathcal{W}_{\rm thr}(\hat{\mathbf{q}}) = 6(1+\tau_T)\,(\sigma_q\lambda_D)^2 = 12\,(\sigma_q\lambda_D)^2 \quad (T_i = T_e), \qquad \sigma_q^2 = \hat{q}_\parallel^2 \sigma_\parallel^2 + \hat{q}_\perp^2 \sigma_\perp^2.$$
   (For a Lorentzian half-width $\Delta_q$, the exact contour integral gives $\gamma(q) = \sqrt{\frac{3}{2}\frac{\mathcal{W}}{1+\tau_T}q^2 - \frac{9}{4}q^4} - 3 q \Delta_q$, yielding the identical threshold $\mathcal{W} > 6(1+\tau_T)(\Delta_q\lambda_D)^2$.) Retaining the **full complex** thermal-ion response $R(\Omega/(\sqrt{2}qv_{ti}))$ in the small-$q$ Gaussian dispersion relation $1 - \frac{\mathcal{W}}{6\sigma_q^2}R(\frac{u}{\sqrt{2}v_{ti}})[1+\zeta_p Z(\zeta_p)]=0$ (`exact_vedenov_rudakov_threshold` in `wke_blazar.py`, stored in `revision_results.json`) confirms that finite-$k_0$ ion Landau damping shifts the threshold by only $-0.11\%$ at $k_0 = \omega_{pe}/c$ ($\mathcal{W}_{\rm thr}/(12\sigma_q^2) = 0.9989$, growing root $u_i/(3\sigma_q) = 0.606$ vs. $0.605$ at $k_0=0$ for $\mathcal{W}=24\sigma_q^2$) and $-1.9\%$ at $k_0 = 5\omega_{pe}/c$ ($0.9809$); comoving subsonic MI turns off only once $v_g \gtrsim c_s$ ($k_0 c/\omega_{pe} \gtrsim 8$, where $\mathrm{Re}\,R(v_g/\sqrt{2}v_{ti})$ changes sign: `grows_at_2x = False` for $k_0 = 10, 15\,\omega_{pe}/c$). Moreover, solving the exact **finite-$q$ Wigner–Moyal** broadband dispersion relation (`exact_finite_q_vr_growth`) confirms that finite $k_0 = \omega_{pe}/c$ alters peak growth rate $\gamma_{\max}$ by $<0.9\%$ relative to $k_0=0$ across $\mathcal{W}/\mathcal{W}_{\rm thr} \in [1.2, 10]$ (with $\gamma_{\rm exact}/\gamma_{\rm WKE} = 0.18, 0.35, 0.53, 0.80, 0.94$ at $1.2, 1.5, 2, 4, 10\times\mathcal{W}_{\rm thr}$, well within our $C_{\rm rate} \in [0.2, 3.0]$ sensitivity bracket). Thus **spectral width $\Delta\mathbf{k}$**, not carrier $|\mathbf{k}_0|$, sets the subsonic MI threshold; for a Gaussian shell of log-width $\sigma_{\ln} = 0.40$ and narrow parallel width $\Delta k_\parallel \sim 10^{-6}\omega_{pe}/c$, $12\big((\Delta k_\parallel)^2 + (\sigma_{\ln} k_\perp)^2\big)\lambda_D^2 = 1.92\,(k_\perp\lambda_D)^2$ (nearly identical to $3(k_\perp\lambda_D)^2$). Note, however, that *full 2D/3D self-focusing collapse* to high $k$ requires the packet to be narrow in **both** parallel and perpendicular directions ($\mathcal{W} \gtrsim C_{\rm thr}(\Delta k_\parallel^2 + \Delta k_\perp^2)\lambda_D^2$), as verified directly in §4.2.
3. **2D projection vs. true 3D NLD condensation:** In Vafin et al. (2019)'s 2D reduction (§2.3, Fig. C1 right panel), the 3D non-resonant condensate at $|\mathbf{k}| \to 0$ is mapped onto $k_\perp < \omega_{pe}/c$ on a formal $k_\parallel = \omega_{pe}/c$ plane with a Heaviside truncation $\theta(k_\perp c/\omega_{pe}-1)$. Setting $k_{\rm MI} = k_\perp$ in `wke_blazar.py` treats $k_\perp < \omega_{pe}/c$ as a **proxy for the 3D condensate wavenumber $|\mathbf{k}| = \sqrt{k_\parallel^2 + k_\perp^2} \ll \omega_{pe}/c$** (whose isotropic width is $\Delta k \sim |\mathbf{k}|$, as in Chang et al. 2014 Eq. 20). Conversely, setting $k_{\rm MI} = \sqrt{(\omega_{pe}/c)^2 + k_\perp^2}$ inside the 2D WKE artificially pins the condensate at $|\mathbf{k}| \ge \omega_{pe}/c$ (equivalent to requiring stationary zero-$v_g$ trapping without $k_\parallel$ condensation, or a broad parallel width $\Delta k_\parallel \sim \omega_{pe}/c$). To eliminate this 2D projection ambiguity directly, we implement a full axisymmetric 3D $(k_\parallel, k_\perp)$ WKE (§2.3).
4. **Implemented `mi_k_mode` options in `wke_blazar.py`:** `k_perp` ($k_{\rm MI}=k_\perp$, 3D-condensate proxy), `k_full` ($k_{\rm MI} = \sqrt{(\omega_{pe}/c)^2 + k_\perp^2}$), `k_floor` ($k_{\rm MI} = \sqrt{k_{\rm floor}^2 + k_\perp^2}$), `spectral_width` ($k_{\rm MI} = \sqrt{(\Delta k_\parallel)^2 + (\sigma_{\ln} k_\perp)^2}$), and `baikov_v18` / `baikov_v18_res` (Vafin et al. 2018 Eqs. 44–48).

### 2.3 Axisymmetric 3D $(k_\parallel, k_\perp)$ Kinetic WKE (`wke_3d_axi.py`)
Following Vafin et al. (2019) §2.2 and Appendix D, we discretize $(k_\parallel, k_\perp)$ directly on $N_\parallel - 1$ log-spaced bins $k_\parallel c/\omega_{pe} \in [10^{-5}, 0.98]$ plus the resonant sheet at $k_\parallel c/\omega_{pe} = 1.0$ ($\Delta k_\parallel c/\omega_{pe} = 10^{-6}$, where $\omega_i = \omega_{i0}/(1 + \tilde{k}_\perp^{1.7})$ for all $k_\perp$, with no artificial $k_\perp=1$ step), crossed with $N_\perp$ log-spaced $k_\perp$ bins ($22\times 32$, $28\times 40$, $34\times 48$). Accounting for $W(-k_\parallel, k_\perp) = W(+k_\parallel, k_\perp)$ by averaging over $s = \pm 1$ and $\phi \in [0, \pi]$ gives the strictly skew-symmetric exact kinetic 3D NLD kernel:
$$K_{ab}^{\rm 3D} = \frac{\omega_{pe} U_b}{2 n_e T_e} \cdot \frac{1}{2}\sum_{s=\pm 1}\left\langle\frac{(k_{\perp a}k_{\perp b}\cos\phi + s\,k_{\parallel a}k_{\parallel b})^2}{|\mathbf{k}_a|^2|\mathbf{k}_b|^2}\,\mathrm{Im}\,R\!\left(\sqrt{a}\frac{|\mathbf{k}_b|^2 - |\mathbf{k}_a|^2}{|\mathbf{k}_b^{(s)} - \mathbf{k}_a|}\right)\right\rangle_{\phi\in[0,\pi]},$$
with discrete plasmon conservation $\le 9.1\times 10^{-17}$. Subsonic MI uses the **exact full 3D wavenumber** $|\mathbf{k}| = \sqrt{k_\parallel^2 + k_\perp^2}$ in $W_{\rm thr} = C_{\rm thr}(|\mathbf{k}|\lambda_D)^2$, both in radial shell-local (`shell_3d`, $\sigma_{\ln}=0.40$ in $\ln|\mathbf{k}|$) and global (`tot_3d`) forms.

### 2.4 Kinetic-Zakharov FFT Split-Step PDE (`kinetic_zakharov.py` + `ion_response.py`)
In dimensionless units $\tau = \omega_{pe} t$, $\boldsymbol{\xi} = \mathbf{x}/\lambda_D$, $|E|^2 = W_E/(n_e T_e)$, $N = \delta n/n_e$, $\mu = m_p/m_e = 1836.15267$, $\tau_T = T_i/T_e = 1$:
$$i\partial_\tau E + \tfrac{3}{2}\nabla^2 E - \tfrac{1}{2} N E = i\hat{\Gamma} E, \qquad N_{\mathbf{q},\Omega} = -R\!\left(\frac{\Omega}{\sqrt{2}|\mathbf{q}| v_{ti}}\right)(|E|^2)_{\mathbf{q},\Omega},$$
using an 8-pole ($K=4$ conjugate pairs) strictly passive ($\max\mathrm{Im}\,p_m = -0.451 < 0$) symmetric rational expansion of $R(z)$ with Strang splitting, exact pole integrating factors, and $2/3$-rule dealiasing. For the finite-$k_0$ packet verification (§4.2), `run_kz_2d_vector_packet` additionally solves the **2D vector longitudinal** Zakharov equation $i\partial_\tau \mathbf{E} + \frac{3}{2}\nabla(\nabla\cdot\mathbf{E}) - \frac{1}{2}\mathcal{P}_L(N\mathbf{E}) = 0$, enforcing exact longitudinality $\mathbf{E}_{\mathbf{k}} \parallel \hat{\mathbf{k}}$ via midpoint RK2 on $\mathcal{P}_L(N\mathbf{E})$.

---

## 3. Unit Tests, Limiting Cases, and Published Benchmarks

### 3.1 Verification Suite (`data/unit_tests.json`, `data/revision_results.json`)
| Test | Metric | Value | Reference |
|---|---|---:|---|
| 8-pole passive fit of $R(z)$ ($\tau_T=1$) | $\max|R_{\rm fit}-R_{\rm exact}|$ on $[0,200]$ | `2.962e-3` | `wofz` exact |
| 8-pole fit on imaginary MI axis | $\max|R_{\rm fit}(iy)-R_{\rm exact}(iy)|$ | `1.013e-4` | `wofz` exact |
| Static & fluid asymptotics | $R(0)$ / $c_1$ / $c_2$ | `0.500003` / `-7.52e-7` / `-0.500002` | `0.5` / `0` / `-0.5` |
| KZ 1D plasmon conservation ($\Gamma=0$, no dealias) | $|\Delta\mathcal{N}|/\mathcal{N}$ | `5.471e-13` | `0` |
| KZ 1D linear kinetic MI ($W_0=10^{-2}, q=0.03$) | rel. err. (`9.502e-4` vs `9.513e-4`) | `1.133e-3` | exact root |
| KZ 1D linear fluid MI ($W_0=10^{-2}, q=0.03$) | rel. err. (`1.0971e-3` vs `1.0978e-3`) | `6.404e-4` | exact quartic |
| KZ 1D 2-wave NLD ($k_1=0.02, k_2=0.01, W_2=10^{-6}, \zeta_i=1.3635$) | rel. err. (`-5.321e-7` vs `-5.609e-7`) | `5.133e-2` | weak-turb. exact |
| 2D WKE skew-symmetric NLD conservation | `vafin_appB` / `exact_phi` / `exact_kinetic` | `4.00e-17` / `0.00` / `5.59e-17` | `0` |
| 3D axi WKE skew-symmetric NLD conservation | `22×32` / `28×40` / `34×48` | `6.1e-17` / `2.7e-17` / `4.1e-17` | `0` |
| 2D vector KZ finite-$k_0$ plasmon drift (`broad`/`mono`) | $|\Delta W|/W_0$ over $\omega_{pe}t = 3\times 10^6$ | `1.0e-11` / `4.1e-11` | `0` |

### 3.2 Benchmark vs. Vafin et al. (2019) Tables 1–2 (`data/wke_results.json`)
| Case | $T_e$ [eV] | Coll. | Ref. $\tau_{\rm rel}$ [s] | `vafin_appB` $\tau_{\rm rel}$ [s] | `exact_phi` $\tau_{\rm rel}$ [s] | `exact_kinetic` $\tau_{\rm rel}$ [s] | `exact_kin` $W_{\max}/U_b$ |
|---|---:|:---:|---:|---:|---:|---:|---:|
| 1 | 1.0 | No | `7.00e15` | `4.473e15` | `5.612e15` | `3.149e16` | `5.682e-3` |
| 2 | 5.0 | No | `7.00e13` | `4.142e13` | `4.526e13` | `2.500e14` | `1.302e-2` |
| 3 | 8.0 | No | `1.60e13` | `1.032e13` | `1.214e13` | `4.238e13` | `1.599e-2` |
| 4 | 1.0 | Yes | `2.70e14` | `2.087e14` | `2.038e14` | `4.133e14` | `5.653e-3` |
| 5 | 0.8 | Yes | `2.20e14` | `1.246e14` | `1.212e14` | `2.439e14` | `4.797e-3` |
| 6 | 0.3 | Yes | `8.30e13` | `4.082e13` | `4.087e13` | `8.192e13` | `3.166e-3` |

All 6 `vafin_appB` and `exact_phi` cases match Vafin et al. (2019) within $1.2\text{–}2.0\times$ across 3 orders of magnitude, with Case 1 peak energy $W_{\max}/U_b = 1.184\times 10^{-2}$ (matching `1901.09640` Fig. 6's $\sim 10^{-2}$). Exact kinetic ion shielding lowers $W_{\max}$ by $\sim 2.1\times$ and lengthens $\tau_{\rm rel}$ by $2.0\text{–}7.0\times$.

---

## 4. Main Results and Ablations

### 4.1 4-Way WKE Ablations at Benchmark Void Parameters ($n_e=10^{-7}\,\mathrm{cm}^{-3}$, $n_b=3\times 10^{-22}\,\mathrm{cm}^{-3}$, $\langle\gamma_b\rangle=4\times 10^6$)
| Model (source JSON) | $T_e$ [eV] | Coll. | $W_{\rm sat}/U_b$ | $W_{\rm cond}/U_b$ | $W_{\rm res}/U_b$ | $\tau_{\rm rel}/\tau_{\rm IC}$ | MI frac | $\Delta\theta/\Delta\theta_0$ | Energy bal. |
|---|---:|:---:|---:|---:|---:|---:|---:|---:|---:|
| `NLD_only_vafin_coll` (`wke`) | 1.0 | Y | `4.550e-4` | `4.55e-4` | `3.96e-8` | `1.17e+1` | 0.00 | 1.00 | `-3.9e-3` |
| `NLD_only_kin_nocoll` (`wke`) | 1.0 | N | `5.699e-3` | `5.70e-3` | `1.37e-21` | `1.27e+3` | 0.00 | 1.00 | `-6.7e-3` |
| `NLD_only_kin_coll` (`wke`) | 1.0 | Y | `2.181e-4` | `2.18e-4` | `3.40e-8` | `2.33e+1` | 0.00 | 1.00 | `-5.8e-3` |
| `QL_only_coll` (`wke`, 1-angle) | 1.0 | Y | `9.626e-1` | `1.03e-24` | `7.57e-1` | `1.25e-2` | 0.00 | 472.8 | `+5.6e-4` |
| `MI_sub_only_tot_coll` (`wke`) | 1.0 | Y | `3.553e-3` | `1.03e-24` | `9.73e-4` | `1.69e-5` | 0.99 | 1.00 | `+2.2e-1` |
| `MI_sub_only_shell_coll` (`wke`) | 1.0 | Y | `4.113e-1` | `1.03e-24` | `3.98e-1` | `3.47e-6` | 0.99 | 1.00 | `+5.3e-2` |
| `NLD+MI_sup_coll` (`wke`) | 1.0 | Y | `2.190e-4` | `2.19e-4` | `3.38e-8` | `2.38e+1` | 0.00 | 1.00 | `-5.8e-3` |
| `NLD+MI_sub_cond_coll` (`wke`, diag.) | 1.0 | Y | `5.263e-3` | `1.11e-4` | `4.93e-3` | `1.21e-5` | 0.84 | 1.00 | `+2.6e-2` |
| `NLD+MI_sub_tot_coll` (`wke`, $k_\perp$) | 1.0 | Y | `1.074e-4` | `9.56e-5` | `1.15e-5` | `5.13e-3` | 1.00 | 1.00 | `+5.5e-5` |
| `NLD+MI_sub_tot+QL` (`wke`, $k_\perp$) | 1.0 | Y | `9.328e-5` | `8.44e-5` | `9.10e-6` | `7.81e-3` | 1.00 | 1.1 | `+5.1e-5` |
| **`NLD+MI_sub_shell_coll` (`polish`, 2D $k_\perp$)** | 1.0 | Y | **`1.184e-4`** | **`1.105e-4`** | **`7.646e-6`** | **`7.824e-3`** | 0.990 | 1.000 | `+7.24e-4` |
| `NLD+MI_sub_shell_C1` (`polish`, 2D $k_\perp$) | 1.0 | Y | `1.406e-4` | `1.172e-4` | `2.239e-5` | `2.671e-3` | 0.990 | 1.000 | `+8.47e-4` |
| `NLD+MI_sub_shell_nocoll` (`polish`, 2D $k_\perp$) | 1.0 | N | `1.184e-4` | `1.105e-4` | `7.640e-6` | `7.830e-3` | 0.990 | 1.000 | `+7.25e-4` |
| `NLD+MI_sub_shell_vafin` (`polish`, 2D $k_\perp$) | 1.0 | Y | `3.453e-4` | `2.953e-4` | `4.943e-5` | `1.210e-3` | 0.990 | 1.000 | `+1.27e-3` |
| `NLD+MI_sub_shell+QL` (`polish`, 2D $k_\perp$) | 1.0 | Y | `1.149e-4` | `1.072e-4` | `7.586e-6` | `8.131e-3` | 0.990 | 1.021 | `+7.12e-4` |
| `NLD+MI_sub_shell_1e4K` (`polish`, 2D $k_\perp$) | 0.862 | Y | `9.867e-5` | `9.211e-5` | `6.242e-6` | `1.008e-2` | 0.990 | 1.000 | `+7.32e-4` |
| `NLD+MI_sub_shell_w4x` (`polish`, $n_b/4$) | 0.862 | Y | `9.267e-5` | `9.015e-5` | `2.570e-6` | `1.001e-1` | 0.990 | 1.000 | `+9.85e-4` |

*(Boxcar-shell `NLD+MI_sub_shell_coll` in `wke_results.json` gives $W_{\rm sat}/U_b = 1.234\times 10^{-4}$, $\tau_{\rm rel}/\tau_{\rm IC} = 4.31\times 10^{-3}$. Note `MI_sub_only_tot_coll` [`bal=+0.222`] and `MI_sub_only_shell_coll` [`bal=+0.053`] exhibit larger balance errors from unbounded resonant pile-up without NLD drain.)*

### 4.2 Sensitivity to MI Threshold Wavenumber, Axisymmetric 3D WKE, and 2D Vector KZ Check (`data/revision_results.json`, `fig_mi_k_sensitivity.png`)

**Table 4.2a — 2D WKE dependence on threshold wavenumber $k_{\rm MI}$ ($T_e=1\,\mathrm{eV}$ unless noted, $N=360$, `exact_kinetic`):**
| Variant | $k_{\rm MI} c/\omega_{pe}$ | $C_{\rm thr}$ | Coll. | $W_{\rm sat}/U_b$ | $W_{\rm cond}/U_b$ | $W_{\rm res}/U_b$ | $\tau_{\rm rel}/\tau_{\rm IC}$ | MI frac | Bal. err. |
|---|---|---:|:---:|---:|---:|---:|---:|---:|---:|
| `shell_k_perp_1eV` (3D proxy) | $k_\perp$ | 3 | Y | `1.184e-4` | `1.105e-4` | `7.646e-6` | `7.824e-3` | 0.990 | `+7.2e-4` |
| `shell_specw_VR12_1eV` (Vedenov–Rudakov) | $\sqrt{10^{-12}+(0.4k_\perp)^2}$ | 12 | Y | `1.239e-4` | `1.122e-4` | `1.132e-5` | `5.283e-3` | 0.990 | `+7.6e-4` |
| `shell_specw_C3_1eV` | $\sqrt{10^{-12}+(0.4k_\perp)^2}$ | 3 | Y | `2.562e-4` | `9.206e-5` | `1.549e-4` | `3.839e-4` | 0.990 | `+7.9e-4` |
| `kfloor_0.01` | $\sqrt{0.01^2 + k_\perp^2}$ | 3 | Y | `1.188e-4` | — | `7.951e-6` | `7.523e-3` | 0.990 | `+7.0e-4` |
| `kfloor_0.05` | $\sqrt{0.05^2 + k_\perp^2}$ | 3 | Y | `1.219e-4` | — | `1.253e-5` | `4.775e-3` | 0.996 | `+3.1e-4` |
| `kfloor_0.10` (crossover) | $\sqrt{0.10^2 + k_\perp^2}$ | 3 | Y | `1.074e-4` | — | `3.889e-8` | `1.540e+0` | 0.999 | `+4.8e-4` |
| `kfloor_0.20` | $\sqrt{0.20^2 + k_\perp^2}$ | 3 | Y | `1.074e-4` | — | `7.151e-9` | `8.173e+0` | 0.999 | `+4.0e-4` |
| `kfloor_0.50` | $\sqrt{0.50^2 + k_\perp^2}$ | 3 | Y | `1.074e-4` | — | `4.911e-8` | `1.032e+1` | 0.001 | `-1.6e-4` |
| **`shell_k_full_1eV_6e11`** ($t_{\rm end}=6\times 10^{11}$) | $\sqrt{1 + k_\perp^2}$ | 3 | Y | `1.161e-4` | `1.160e-4` | `5.180e-8` | **`1.271e+1`** | 0.000 | `-1.7e-3` |
| `shell_k_full_1eV_2e12` ($t_{\rm end}=2\times 10^{12}$) | $\sqrt{1 + k_\perp^2}$ | 3 | Y | `1.074e-4` | `1.073e-4` | `3.045e-8` | `1.034e+1` | 0.000 | `-1.3e-3` |
| `shell_k_full_1eV_C1` | $\sqrt{1 + k_\perp^2}$ | 1 | Y | `1.074e-4` | `1.073e-4` | `5.079e-8` | `1.029e+1` | 0.000 | `-4.9e-4` |
| `tot_k_full_1eV_6e11` (`total_lowk`) | $\sqrt{1 + k_\perp^2}$ | 3 | Y | `1.075e-4` | `1.074e-4` | `5.145e-8` | `1.052e+1` | 0.000 | `-5.6e-4` |
| `shell_k_full_1e4K` ($T_e=0.8617\,\mathrm{eV}$) | $\sqrt{1 + k_\perp^2}$ | 3 | Y | `8.948e-5` | `8.941e-5` | `5.948e-8` | `1.014e+1` | 0.000 | `-1.4e-3` |
| `shell_k_full_1eV_nocoll` | $\sqrt{1 + k_\perp^2}$ | 3 | N | `1.744e-3` | `1.744e-3` | `1.352e-21` | `6.447e+2` | 0.560 | `-1.9e-3` |
| `tot_k_full_1eV_nocoll` | $\sqrt{1 + k_\perp^2}$ | 3 | N | `9.591e-4` | `9.591e-4` | `1.352e-21` | `9.961e+2` | 0.304 | `-6.5e-4` |

The sharp $320\times$ transition between $k_{\rm floor} c/\omega_{pe} = 0.05$ (`4.78e-3`) and $0.10$ (`1.54`) has a simple physical origin: at $k_{\rm floor}=0.10$, the per-shell threshold floor $3(0.10\,u_e/c)^2(n_e T_e/U_b) = 9.57\times 10^{-6}$ integrated across the low-$k$ bins reaches the NLD choking level $W_{\rm cond}/U_b \simeq 1.07\times 10^{-4}$, suppressing resonant regrowth by $200\times$. At $k_{\rm floor} = 1.0$ (`k_full`), the floor $9.57\times 10^{-4}$ exceeds the entire collisionally damped NLD level ($2.18\times 10^{-4}$), so MI only clips the early overshoot ($W_{\max}/U_b: 5.68\times 10^{-3}\to 1.46\times 10^{-3}$) and turns off at late time, yielding $\tau_{\rm rel}/\tau_{\rm IC} \approx 10.3\text{–}12.7$ (about $2\times$ shorter than `NLD_only_kin_coll`'s $23.3$ because the clipped early peak decays collisionally to the regrowth threshold earlier).

**Table 4.2b — Axisymmetric 3D $(k_\parallel, k_\perp)$ kinetic WKE using exact full 3D $|\mathbf{k}|^2 = k_\parallel^2 + k_\perp^2$ (`wke_3d_axi.py`):**
| Run | Grid | $T_e$ [eV] | Coll. | MI | $W_{\rm sat}/U_b$ | $W_{\rm cond}/U_b$ | $W_{\rm res}/U_b$ | $\tau_{\rm rel}/\tau_{\rm IC}$ | $f(|\mathbf{k}|<0.01)$ | $k_{\rm cond,rms}$ | Bal. err. |
|---|---|---:|:---:|:---:|---:|---:|---:|---:|---:|---:|---:|
| `3D_NLD_only_nocoll_1eV` | $28\times 40$ | 1.0 | N | Off | `4.717e-3` | `4.708e-3` | `3.815e-6` | `1.020e+1` | **0.999** | `1.85e-5` | `-1.5e-2` |
| `3D_NLD_only_nocoll_34x48` | $34\times 48$ | 1.0 | N | Off | `4.597e-3` | `4.597e-3` | `6.183e-7` | `7.004e+1` | **1.000** | `1.75e-5` | `-1.5e-2` |
| `3D_NLD_only_coll_1eV` | $28\times 40$ | 1.0 | Y | Off | `2.148e-4` | `2.144e-4` | `3.633e-7` | `1.214e+1` | **0.998** | `1.98e-5` | `-1.5e-2` |
| `3D_NLD_only_coll_34x48` | $34\times 48$ | 1.0 | Y | Off | `2.107e-4` | `2.089e-4` | `1.800e-6` | `1.235e+1` | **0.987** | `2.25e-5` | `-1.5e-2` |
| `3D_NLD_MI_shell_22x32` | $22\times 32$ | 1.0 | Y | `shell_3d` | `1.189e-4` | `1.122e-4` | `6.728e-6` | `4.424e-3` | 0.097 | `2.77e-1` | `+1.6e-3` |
| `3D_NLD_MI_shell_28x40` | $28\times 40$ | 1.0 | Y | `shell_3d` | `1.691e-4` | `1.508e-4` | `1.827e-5` | `1.629e-3` | 0.096 | `3.21e-1` | `+1.0e-3` |
| **`3D_NLD_MI_shell_34x48`** | **$34\times 48$** | **1.0** | **Y** | **`shell_3d`** | **`1.253e-4`** | **`1.155e-4`** | **`9.769e-6`** | **`3.047e-3`** | **0.100** | **`2.90e-1`** | **`+1.3e-3`** |
| `3D_NLD_MI_tot_22x32` | $22\times 32$ | 1.0 | Y | `tot_3d` | `1.091e-4` | `9.688e-5` | `1.221e-5` | `2.438e-3` | 0.889 | `4.30e-4` | `+1.2e-4` |
| `3D_NLD_MI_tot_28x40` | $28\times 40$ | 1.0 | Y | `tot_3d` | `1.091e-4` | `9.688e-5` | `1.221e-5` | `2.438e-3` | 0.888 | `4.28e-4` | `+1.2e-4` |
| **`3D_NLD_MI_tot_34x48`** | **$34\times 48$** | **1.0** | **Y** | **`tot_3d`** | **`1.091e-4`** | **`9.688e-5`** | **`1.221e-5`** | **`2.438e-3`** | **0.888** | **`4.29e-4`** | **`+1.2e-4`** |
| `3D_NLD_MI_shell_1e4K` | $28\times 40$ | 0.862 | Y | `shell_3d` | `1.346e-4` | `1.201e-4` | `1.453e-5` | `2.049e-3` | 0.100 | `3.36e-1` | `+1.2e-3` |
| `3D_NLD_MI_tot_1e4K` | $28\times 40$ | 0.862 | Y | `tot_3d` | `1.013e-4` | `8.713e-5` | `1.412e-5` | `2.108e-3` | 0.861 | `4.49e-4` | `+1.4e-4` |
| `3D_NLD_MI_shell_0p3eV` | $28\times 40$ | 0.3 | Y | `shell_3d` | `1.485e-4` | `3.960e-5` | `1.088e-4` | `3.572e-4` | 0.117 | `2.19e-1` | `+2.2e-3` |
| `3D_NLD_MI_shell_5eV` | $28\times 40$ | 5.0 | Y | `shell_3d` | `2.801e-4` | `2.663e-4` | `1.361e-5` | `4.440e-3` | 0.075 | `9.40e-2` | `+8.6e-4` |
| `3D_var_VR12_1eV` (dyn. variance) | $28\times 40$ | 1.0 | Y | `var_3d_VR12` | `4.378e-6` | — | `4.378e-6` | `6.799e-3` | — | — | `+2.2e-1` |
| `3D_baikov_res_1e4K` (V18 res.) | $28\times 40$ | 0.862 | Y | `baikov_3d` | `1.073e-4` | — | `1.438e-7` | `8.163e+0` | — | — | `+1.2e-2` |
| `3D_A24_shell_1e4K` (A24 Eq. B1) | $28\times 40$ | 0.862 | Y | `shell_3d` | `1.460e-4` | — | `1.523e-5` | `1.519e-3` | — | — | `+1.5e-3` |
| `3D_A24_tot_1e4K` (A24 Eq. B1) | $28\times 40$ | 0.862 | Y | `tot_3d` | `1.303e-4` | — | `2.327e-5` | `9.939e-4` | — | — | `+1.8e-4` |

When $k_\parallel$ is evolved freely in 3D, NLD scatters $98.7\%\text{–}99.8\%$ of the collisionally damped condensate ($99.9\%\text{–}100\%$ without collisions) to $|\mathbf{k}| c/\omega_{pe} < 0.01$, removing the artificial fixed-$k_\parallel$ floor and confirming that exact full-3D-$|\mathbf{k}|$ subsonic MI yields rapid cooling across $T_e \in [0.3, 5.0]\,\mathrm{eV}$ ($\tau_{\rm rel}/\tau_{\rm IC} = 3.57\times 10^{-4}\text{–}4.44\times 10^{-3}$; at $T_e=1\,\mathrm{eV}$, $W_{\rm sat}/U_b \simeq 1.09\text{–}1.25\times 10^{-4}$ and $\tau_{\rm rel}/\tau_{\rm IC} \simeq 2.44\text{–}3.05\times 10^{-3}$, with global `tot_3d` converged to 4 significant digits across $22\times 32\to 28\times 40\to 34\times 48$, and `NLD_only_coll` converged within $1.9\%$ in $W_{\rm sat}$ and $1.7\%$ in $\tau_{\rm rel}$; note that `NLD_only_nocoll`'s $\tau_{\rm rel}$ [`10.2` vs `70.0`] reflects coarse log-grid sensitivity in the high-$k_\perp \in [30, 100]$ residual tail, whereas its condensation fraction `0.999–1.000` and $W_{\rm sat}$ [`4.72→4.60e-3`] are converged). Driving the 3D WKE directly with the realistic Alawashra & Pohl (2024) Eq. (B1) growth profile (`3D_A24_shell/tot_1e4K`) gives $\tau_{\rm rel}/\tau_{\rm IC} = 1.52\times 10^{-3}$ (shell) / $9.94\times 10^{-4}$ (tot), closely matching Vafin+19 Eq. (11). Using the dynamic 3D spectral variance $12(\sigma_\parallel^2+\sigma_\perp^2)\lambda_D^2$ (`3D_var_VR12_1eV`) triggers MI directly on the narrow linear resonant peak even before NLD builds a condensate, also giving $\tau_{\rm rel}/\tau_{\rm IC} = 6.80\times 10^{-3}$ (with larger split balance error `+0.22` absent NLD drain). Conversely, coupling 3D NLD with Vafin+18's resonant Baikov threshold (`3D_baikov_res_1e4K`) still drains $W_{\rm res}$ to $1.44\times 10^{-7} \ll \delta_{\min}$, shutting Baikov MI off (`mi = 0.002`) and yielding $\tau_{\rm rel}/\tau_{\rm IC} = 8.16$. The $\sim 2\times$ shorter $\tau_{\rm rel}$ in 3D vs. 2D `k_perp` arises because the 3D resonant sheet has no artificial $k_\perp = 1$ Heaviside cutoff.

**Table 4.2c — First-principles 2D vector electrostatic kinetic-Zakharov check ($k_{0\parallel}\lambda_D = 4\times 10^{-3}$, $v_g/(\sqrt{2}v_{ti}) = 0.364$, $W_0 = 6\times 10^{-6} = \frac{1}{8}\cdot 3k_0^2\lambda_D^2$, $64^2$, $\omega_{pe}t_{\rm end}=3\times 10^6$):**
| Packet geometry | $(\Delta k_\parallel, \Delta k_\perp)/k_0$ | $\max|\mathbf{E}|^2/W_0$ ($t=0\to\max\to\mathrm{end}$) | $\max|\mathbf{E}|^2$ | Sideband $f_{\rm sb}$ | High-$k$ ($>2k_0$) | $k_{\rm rms}\lambda_D$ | Drift $|\Delta W|/W_0$ |
|---|---|---:|---:|---:|---:|---:|---:|
| `vector_narrow` (`dt=200`) | $(0.1, 0.1)$ | `3.93 → 163.45 → 163.45` | `9.81e-4` | `0.030 → 0.895` | `1.23e-5 → 3.41e-3` | `0.0040 → 0.0033` | `1.8e-6` |
| `vector_narrow_dt100` (`dt=100`) | $(0.1, 0.1)$ | `3.93 → 163.45 → 163.45` | `9.81e-4` | `0.030 → 0.895` | `1.23e-5 → 3.41e-3` | `0.0040 → 0.0033` | `2.3e-7` |
| `vector_mono` (seed $10^{-2}$) | $(0, 0)$ | `1.35 → 16.88 → 16.88` | `1.01e-4` | `0.010 → 0.303` | `1.21e-3 → 9.79e-4` | `0.0040 → 0.0040` | `4.1e-11` |
| `vector_sheet` | $(0, 1.0)$ | `4.48 → 6.05 → 6.01` | `3.63e-5` | `1.6e-5 → 0.000` | `1.68e-2 → 4.92e-3` | `0.0052 → 0.0047` | `2.1e-11` |
| `vector_filam` | $(1.0, 0)$ | `6.39 → 11.00 → 4.99` | `6.60e-5` | `5.2e-3 → 0.002` | `2.53e-2 → 1.34e-3` | `0.0045 → 0.0022` | `3.2e-10` |
| `vector_broad` | $(1.0, 1.0)$ | `5.97 → 7.52 → 5.73` | `4.51e-5` | `0.011 → 0.008` | `6.18e-2 → 1.55e-2` | `0.0053 → 0.0042` | `1.0e-11` |
| `vector_narrow_96x96` ($96^2$) | $(0.1, 0.1)$ | `3.71 → 249.04 → 249.04` | `1.49e-3` | `0.030 → 0.897` | `6.08e-5 → 4.77e-2` | `0.0040 → 0.0041` | `2.0e-5` |
| `vector_broad_96x96` ($96^2$) | $(1.0, 1.0)$ | `6.73 → 7.81 → 5.72` | `4.69e-5` | `0.026 → 0.010` | `2.48e-1 → 4.59e-2` | `0.0066 → 0.0044` | `3.0e-12` |

This directly confirms §2.2: even $8\times$ below $3(|\mathbf{k}_0|\lambda_D)^2$, a narrow packet collapses into supersonic cavitons ($\max|\mathbf{E}|^2 = 1.80\,m_e/m_p$ at $64^2$, identical to 5 digits at `dt=100` vs `200`, and strengthening to $2.74\,m_e/m_p$ with $784\times$ high-$k$ transfer at $96^2$), whereas an isotropic broad packet ($\Delta k = k_0$) remains completely MI-stable at both $64^2$ and $96^2$ and only undergoes downward NLD drift.

### 4.3 Comparison with Vafin, Rafighi, Pohl & Niemiec (2018) Section V (`data/revision_results.json`, `fig_mi_k_sensitivity.png` panel d)
In Section 5 of `arXiv:1803.02990`, Vafin et al. (2018) explicitly show that the supersonic threshold Eq. (34)/(42) does not apply to realistic void pair beams and instead use Baikov (1977) Eqs. (10)–(11) (their Eqs. 44–49) with the cold-beam frequency mismatch $\Delta \approx -8.8\times 10^{-8}\omega_{pe}(n_{b20}/(n_{e7}\gamma_6))^{1/3}$ at $\theta \approx 0.33\,\mathrm{rad}$. For $n_{b20}=0.03$, $n_{e7}=1$, $\gamma_6=4$, $T_4=1$ ($T_e=10^4\,\mathrm{K}=0.8617\,\mathrm{eV}$), they find $\delta_{\min} \simeq 6\times 10^{-6} T_4 \gamma_6^{-4/3}(n_{e7}/n_{b20})^{2/3} \simeq 10^{-5}$ (`9.79e-6`), $\delta_M \simeq 10^{-5}$ (`1.09e-5`, Eq. 49), and
$$\frac{\tau_{\rm loss}}{\tau_{\rm IC}} \simeq 2.2\times 10^{-4}\,\frac{\gamma_6^{7/3}}{T_4}\left(\frac{n_{e7}}{n_{b20}}\right)^{1/3}(1+z)^5 \simeq 0.02\,(1+z)^5 \qquad (\text{Vafin+18 Eq. 54; } 0.018\text{ at } z=0,\; 0.045\text{ at } z=0.2),$$
noting this is a lower limit with large uncertainties (and using $\tau_{\rm IC}^{-1} \simeq 1.3\times 10^{-14}\,\mathrm{s}^{-1}\gamma_6(1+z)^4$, giving $\tau_{\rm IC}(z=0)=1.92\times 10^{13}\,\mathrm{s}$ vs. $2.5\times 10^{13}\,\mathrm{s}$ in Vafin et al. 2019).

Our coupled spectral NLD + MI results differ from Vafin et al. (2018) in four concrete ways:
1. **Spectral separation of total vs. resonant energy:** Vafin+18 compare MI ($\delta_M\simeq 10^{-5}$) and NLD ($\delta_{\rm NL}\approx 5\times 10^{-4}$) separately via single-mode rates and assume all wave energy $\delta_M$ stays resonant ($\tau_{\rm loss}^{-1}\simeq 2\delta_M\omega_{i,\max}$), using the cold-beam reactive shift Eq. (46) (whereas realistic broad beams are kinetic). In our coupled 3D-condensate / $k_\perp$ subsonic Zakharov branch at $T_e=10^4\,\mathrm{K}$, NLD drains $90\text{–}94\%$ of the energy out of resonance into a low-$|\mathbf{k}|$ condensate, raising total energy $\sim 10\times$ above Vafin+18 ($W_{\rm sat}/U_b = 9.87\times 10^{-5}$ in 2D, $1.01\text{–}1.35\times 10^{-4}$ in 3D) while leaving $W_{\rm res}/U_b = 6.24\times 10^{-6}$ (2D) to $1.45\times 10^{-5}$ (3D) and $\tau_{\rm rel}/\tau_{\rm IC} = 1.01\times 10^{-2}$ (2D) / $2.05\text{–}2.11\times 10^{-3}$ (3D) — within a factor of $2\text{–}9$ of Vafin+18's $z=0$ estimate ($0.018$), despite operating by an entirely different condensate-regulated mechanism.
2. **Adding spectral NLD to Vafin+18's own Baikov threshold (`wke_baikov_v18`):** Applying Baikov Eqs. (44)–(48) alone on resonant modes (`MI_only_baikov_res_1e4K`) caps $W_{\rm res}/U_b = 9.68\times 10^{-6} \simeq \delta_{\min}$, matching Vafin+18 Eq. (48) (note `bal=+0.22` without NLD drain). However, turning on spectral NLD alongside resonant Baikov MI (`NLD+MI_baikov_res_tot_1e4K`) drains $W_{\rm res}/U_b$ down to $5.31\times 10^{-8} \ll \delta_{\min}$, shutting resonant Baikov MI off (`mi_on_frac = 0.004`, `bal=+5.5e-3`) and increasing $\tau_{\rm rel}/\tau_{\rm IC}$ to **`10.14`** ($\sim 560\times$ longer than Eq. 54 at $z=0$). Even applying the Baikov threshold locally across all shells including the condensate (`NLD+MI_baikov_all_sh_1e4K`, `bal=+1.4e-3`) yields $\tau_{\rm rel}/\tau_{\rm IC} = 1.15$ ($\sim 64\times$ longer than Eq. 54 at $z=0$; `0.97` at $1\,\mathrm{eV}$).
3. **Fixed-$k_\parallel$ full-$|\mathbf{k}|$ branch:** At $T_e=10^4\,\mathrm{K}$, `shell_k_full_1e4K` gives $\tau_{\rm rel}/\tau_{\rm IC} = 10.14$ ($\sim 560\times$ longer than Vafin+18 at $z=0$).
4. **Scaling with $n_b$ and $T_e$ (`nb_scan_1e4K`, $T_e=10^4\,\mathrm{K}$, $N=280$):**

| $n_b$ [$\mathrm{cm}^{-3}$] | Vafin+18 Eq. (54) ($z=0$ / $z=0.2$) | 2D NLD+MI ($k_\perp$) | 2D NLD+MI (full $|\mathbf{k}|$) | 2D NLD+Baikov (all shells) | 2D NLD only |
|---:|---:|---:|---:|---:|---:|
| `3e-23` | `3.87e-2` / `9.64e-2` | `3.88e-1` | `1.32e+1` | `5.61e+0` | `1.32e+1` |
| `1e-22` | `2.59e-2` / `6.45e-2` | `3.67e-2` | `1.31e+1` | `3.20e+0` | `1.46e+1` |
| `3e-22` | `1.80e-2` / `4.47e-2` | `7.82e-3` | `1.43e+1` | `1.08e+0` | `5.24e+1` |
| `1e-21` | `1.20e-2` / `3.00e-2` | `6.30e-4` | `1.73e+2` | `4.04e-3` | `1.74e+2` |
| `3e-21` | `8.35e-3` / `2.08e-2` | `7.34e-5` | `3.34e+1` | `2.08e-3` | `5.30e+1` |
| `1e-20` | `5.59e-3` / `1.39e-2` | `5.62e-5` | `7.40e-1` | `3.86e-4` | `2.49e+1` |

Whereas Vafin+18 Eq. (54) scales weakly as $\tau_{\rm loss}/\tau_{\rm IC} \propto n_b^{-1/3} T_e^{-1}$, our 30-point $(n_b, T_e)$ boxcar-shell phase diagram (`wke_results.json`, $k_\perp$ proxy) scales steeply as $\tau_{\rm rel}/\tau_{\rm IC} \propto n_b^{-1.36} T_e^{+0.03}$ ($10\times$ slower than Vafin+18 at $n_b=3\times 10^{-23}\,\mathrm{cm}^{-3}$ and $100\times$ faster at $10^{-20}\,\mathrm{cm}^{-3}$), while fixed-$k_\parallel$ full-$|\mathbf{k}|$ remains $\gg 1$ for all $n_b \le 3\times 10^{-21}\,\mathrm{cm}^{-3}$.

5. **Cosmological redshift scaling (`redshift_scan_1e4K`, $n_e(z)=10^{-7}(1+z)^3\,\mathrm{cm}^{-3}$, $\tau_{\rm IC}(z)=\tau_{\rm IC,0}(1+z)^{-4}$, $T_e=10^4\,\mathrm{K}$, $n_b=3\times 10^{-22}\,\mathrm{cm}^{-3}$):**

| $z$ | Vafin+18 Eq. (54) ($\propto (1+z)^5$) | 2D NLD+MI ($k_\perp$, $\propto (1+z)^{7.45}$) | 3D axi exact $|\mathbf{k}|$ (`tot_3d`, $\propto (1+z)^{8.47}$) | 2D NLD+MI (full $|\mathbf{k}|$) | 2D NLD+Baikov (all shells) | 2D NLD only |
|---:|---:|---:|---:|---:|---:|---:|
| `0.0` | `1.80e-2` | `7.82e-3` | `2.11e-3` | `9.50e+0` | `1.08e+0` | `1.45e+1` |
| `0.2` | `4.48e-2` | `3.24e-2` | `9.85e-3` | `1.16e+1` | `3.16e+0` | `1.22e+1` |
| `0.5` | `1.37e-1` | `1.90e-1` | `6.52e-2` | `1.46e+1` | `8.87e+0` | `1.51e+1` |
| `1.0` | `5.75e-1` | `1.59e+0` | `7.46e-1` | `1.98e+1` | `1.84e+1` | `1.96e+1` |
| `1.5` | `1.76e+0` | `6.92e+0` | `4.97e+0` | `2.48e+1` | `2.48e+1` | `2.47e+1` |

Because higher $n_e(z)\propto(1+z)^3$ both lowers $\omega_i\propto n_e^{-1/2}$ and raises the condensate MI threshold, our coupled NLD+MI cooling ratio steepens dramatically to $\tau_{\rm rel}/\tau_{\rm IC} \propto (1+z)^{7.45}$ (2D $k_\perp$) and $(1+z)^{8.47}$ (3D `tot_3d`), vs. Vafin+18's $(1+z)^5$, shifting the $\tau_{\rm rel}=\tau_{\rm IC}$ horizon from Vafin+18's $z\simeq 1.2$ to $z_{\rm crit} \approx 0.9\text{–}1.1$ (and leaving fixed-$k_\parallel$ full $|\mathbf{k}|$ above $9.5$ at all $z \ge 0$).

### 4.4 MI-Operator Sensitivity Bracket & $(n_b, T_e)$ Phase Diagram (`data/wke_results.json`)
- **18-run sensitivity cube** ($C_{\rm rate}\in\{0.2,1.0,3.0\}$, $k_*\lambda_D\in\{0.18,0.25,0.35\}$, $C_{\rm thr}\in\{1.0,3.0\}$, boxcar shell, $k_\perp$ proxy, $T_e=1\,\mathrm{eV}$): $W_{\rm sat}/U_b \in [1.149, 1.486]\times 10^{-4}$ ($\pm 13\%$) and $\tau_{\rm rel}/\tau_{\rm IC} \in [1.771, 5.233]\times 10^{-3}$ (energy balance $1.4\text{–}6.0\times 10^{-4}$). Stronger NLD (`exact_kinetic` vs. `vafin_appB`) lowers $W_{\rm sat}$ and *lengthens* $\tau_{\rm rel}$ (`7.82e-3` vs `1.21e-3`) because stronger condensate-to-resonant scattering keeps $W_{\rm res}$ smaller.
- **30-point phase diagram** ($T_e\in\{0.3,0.8617,1,5,8\}\,\mathrm{eV}$, $n_b\in[3\times 10^{-23},10^{-20}]\,\mathrm{cm}^{-3}$, 4-panel `fig_phase_diagram.png`):
  - `NLD+MI_sub_sh` (boxcar shell, $k_\perp$ proxy, `wke_results.json`): $W_{\rm sat}/U_b \in [1.89\times 10^{-5}, 3.42\times 10^{-4}]$, $\tau_{\rm rel}/\tau_{\rm IC} \in [3.10\times 10^{-5}, 0.274]$ (`mi_on_frac = 0.95–0.99`, 30/30 points $<1$). Global `NLD+MI_sub_tot` has **4/30** low-$n_b$/high-$T_e$ points with $\tau_{\rm rel}/\tau_{\rm IC} > 1$: `(0.8617, 1e-21): 20.83`, `(5.0, 3e-23): 1.23`, `(8.0, 1e-22): 3.56`, and `(8.0, 3e-22): 1.13`.
  - `NLD+MI_sub` with fixed-$k_\parallel$ full $|\mathbf{k}|$ (`phase_diagram_kfull` in `revision_results.json`, smooth shell, $N=240$): sustained MI (`mi_on_frac >= 0.5`) triggers in only **9/30** dense cells ($n_b \ge 10^{-21}$ at $0.3\,\mathrm{eV}$, $n_b = 10^{-20}$ at $0.86\text{–}1\,\mathrm{eV}$, $n_b \ge 3\times 10^{-21}$ at $5\text{–}8\,\mathrm{eV}$), leaving $\tau_{\rm rel}/\tau_{\rm IC} \ge 1$ in **22/30** points (including **19/20** points with $n_b \le 10^{-21}\,\mathrm{cm}^{-3}$, where only `(8 eV, 1e-21)` drops below $1$ purely via NLD without MI).
  - `NLD+MI_sup`: triggers MI only in 4/30 dense cold corners (`mi_on_frac = 3.8e-6–8.4e-5`); otherwise matches `NLD_only`.

### 4.5 First-Principles 1D & 2D Kinetic-Zakharov PDEs (`data/polish_results.json`, `kz1d_results.json`, `kz2d_results.json`)
**Quasi-saturated 1D KZ ($\gamma_0/\omega_{pe}=1.5\times 10^{-4}$, $W_0=10^{-5}$, $t_{\rm end}=2.6\times 10^5/\omega_{pe}$, `dt=2.0`, $L=32\cdot 2\pi/k_{\rm res}$):**
| Mode | $u_e/c$ | $N$ | $W_{\rm sat}/(n_e T_e)$ | $W_{\rm cond}/(n_e T_e)$ | $W_{\rm res}/(n_e T_e)$ | $W_{\rm high}/(n_e T_e)$ | $k_{\rm eff}\lambda_D$ | $W_c/(3k_{\rm eff}^2)$ | LL frac | Late slope | Plasmon bal. |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `kinetic` | 0.0500 | 1024 | `1.020e-2` | `6.713e-3` | `3.431e-3` | `6.016e-5` | `2.230e-2` | 4.50 | 0.526 | `+1.099` | `+1.2e-5` |
| `kinetic` | 0.0250 | 2048 | `7.041e-3` | `2.827e-3` | `3.444e-3` | `7.699e-4` | `1.216e-2` | 6.37 | 0.687 | `+0.635` | `+2.3e-5` |
| `kinetic` | 0.0125 | 4096 | `7.984e-3` | `1.709e-3` | `3.284e-3` | `2.992e-3` | `6.556e-3` | 13.25 | 0.708 | `+0.187` | `+2.0e-5` |
| `fluid` | 0.0250 | 2048 | `6.786e-3` | `2.873e-3` | `3.255e-3` | `6.586e-4` | `1.247e-2` | 6.16 | 0.738 | `-0.068` | `+1.2e-4` |
| `static` | 0.0250 | 2048 | `9.034e-3` | `3.232e-3` | `4.778e-3` | `1.023e-3` | `1.261e-2` | 6.78 | 0.782 | `+0.217` | `+1.3e-4` |

*(The `kinetic` runs remain slowly rising rather than fully flat: $W_{\rm tot}(t)$ rises $4.50\times 10^{-3}\to 1.46\times 10^{-2}$ for $u_e/c=0.050$, $4.66\times 10^{-3}\to 8.84\times 10^{-3}$ for $0.025$, and $5.44\times 10^{-3}\to 8.79\times 10^{-3}$ for $0.0125$; only `fluid` [`-0.068`] reaches a flat plateau. In the separate early-nonlinear 1D drive scan in `kz1d_results.json`, $u_e/c=0.025$, $\gamma_0/\omega_{pe}\in\{2.5\times 10^{-5}\text{–}4\times 10^{-4}\}$ spans $W_{\rm sat}/(n_e T_e) = 8.63\times 10^{-5}\text{–}7.82\times 10^{-3}$ [final $W_{\rm end}$ up to $2.17\times 10^{-2} = 39.8\,m_e/m_p$], passing continuously from subsonic to supersonic, and $u_e/c=0.00625, N=8192$ caps the NLD condensate at $W_{\rm cond}/(3k_{\rm eff}^2)=1.08$ at $t=1.6\times 10^5/\omega_{pe}$.)*

**2D Kinetic-Zakharov supercritical collapse ($L_x=L_y=1005.3\,\lambda_D$, $\gamma_0/\omega_{pe}=1.5\times 10^{-4}$, $k_{\rm res}=0.05$, $\Delta k_\parallel=0.015$):**
| Tag | Grid | $t_{\rm end}$ | $W_{\rm sat}/(n_e T_e)$ | $W_{\rm cond}$ | $W_{\rm high}$ | $\max|E|^2$ | $\min N$ | LL frac | Plasmon bal. |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `2D_kin_128` | `128²`, `dt=2` | `5e4` | `3.328e-3` | `1.537e-3` | `1.263e-4` | `0.500` | `-0.243` | 0.315 | `+1.8e-1` |
| `2D_fl_128` | `128²`, `dt=2` | `5e4` | `2.695e-3` | `1.191e-3` | `7.538e-5` | `0.408` | `-0.227` | 0.242 | `+1.5e-1` |
| `2D_kin_128_W2e4` | `128²`, `dt=2` | `3.2e4` | `1.860e-3` | `8.086e-4` | `6.513e-5` | `0.543` | `-0.233` | 0.069 | `+4.3e-2` |
| `2D_kin_256_head` | `256²`, `dt=2` | `4e4` | `1.019e-3` | `3.481e-4` | `4.853e-6` | `0.256` | `-0.297` | 0.048 | `+1.3e-4` |
| `2D_kin_256_W2e4` | `256²`, `dt=2` | `3.2e4` | `5.941e-4` | `1.501e-4` | `1.261e-5` | `0.043` | `-0.012` | 0.064 | `+1.3e-11` |
| `2D_kin_256_dt1_ref` (pre-collapse) | `256²`, `dt=1` | `3e4` | `9.054e-5` | `1.538e-5` | `3.161e-6` | `0.003` | `0.000` | 0.111 | `+7.2e-13` |
| **`2D_vec_128_collapse` (vector $\mathbf{E}=-\nabla\psi$)** | **`128²`, `dt=2`** | **`5e4`** | **`4.418e-3`** | **`1.979e-3`** | **`6.926e-4`** | **`0.851`** | **`-0.369`** | **0.576** | **`-3.0e-3`** |
| **`2D_vec_sub_dt15` (subsonic vector, $k_{\rm res}=0.01$)** | **`128²`, `dt=15`** | **`2.4e5`** | **`1.913e-4`** | **`4.222e-5`** | **`2.760e-5`** | **`0.0235`** | **`-0.0079`** | **0.000** | **`-2.2e-6`** |
| `2D_vec_sub_dt10_conv` (+1 $\Delta\tau$ ref.) | `128²`, `dt=10` | `2.4e5` | `1.913e-4` | `4.222e-5` | `2.760e-5` | `0.0235` | `-0.0079` | 0.000 | `-6.4e-7` |
| `2D_vec_sub_static` (MI-only, zero NLD) | `128²`, `dt=15` | `2.4e5` | `1.518e-4` | `2.137e-5` | `3.650e-5` | `0.0087` | `-0.0034` | 0.000 | `-1.1e-7` |

*(Dealiasing at $k_{\max}=0.267\,\lambda_D^{-1}$ on scalar `128²` clips $15\text{–}18\%$ of collapsed caviton energy; `256²` [$k_{\max}=0.533\,\lambda_D^{-1}$] reduces `bal` to $\le 1.3\times 10^{-4}$, with a $4.0\times$ white-noise seed dilution inside the beam-driven strip shifting collapse onset by $\Delta t \approx \ln 4/(2\gamma_0)\approx 4620/\omega_{pe}$. Switching to the **exact 2D vector longitudinal** field $\mathbf{E}=-\nabla\psi$ (`2D_vec_128_collapse`, `fig_kz2d_vector.png`) removes the scalar-envelope caveat and exhibits stronger collapse [$\max|\mathbf{E}|^2=0.851$, $\min N=-0.369$], $57.6\%$ direct Landau burnout, $30.9\%$ parallel condensation [$|k_\parallel|<0.5 k_{\rm res}$], and $0.30\%$ plasmon closure. In the **subsonic** driven 2D vector run [`2D_vec_sub_dt15`, $k_{\rm res}=0.010$, $v_g/(\sqrt{2}v_{ti})=0.91<1$, $L=10053\,\lambda_D$, $\gamma_0=2\times 10^{-5}$, $\Delta k_\parallel=0.001$], even while mean energy $W_{\rm sat}=1.91\times 10^{-4}$ [$W_{\rm end}=4.54\times 10^{-4}$] stays below $m_e/m_p=5.45\times 10^{-4}$ and below $3(k_{\rm res}\lambda_D)^2=3.0\times 10^{-4}$ during onset, simultaneous 2D vector NLD parallel condensation [$f_{\rm cond}=36.2\%$, $f(|k_\parallel|<0.5 k_{\rm res})=25.2\%$] and subsonic vector MI upward transfer [$f(|\mathbf{k}|\ge 1.5 k_{\rm res})=21.1\%$, caviton peaks $\max|\mathbf{E}|^2=0.0235$] emerge together from first principles, identical to 4 digits at `dt=15` vs. `dt=10` with plasmon balance $-6.4\times 10^{-7}$. Comparing against the pure-MI zero-NLD `static` ablation [`2D_vec_sub_static`, $f_{\rm cond}=21.1\%$, $f(|k_\parallel|<0.5 k_{\rm res})=14.4\%$, $f_{\rm high}=30.8\%$, $\max|\mathbf{E}|^2=0.0087$, `bal=-1.1e-7`] isolates NLD directly: kinetic ions increase condensate and parallel-condensation fractions by $1.72\text{–}1.75\times$ and boost caviton self-focusing peaks by $2.7\times$.)*

---

## 5. Convergence Tables (Including One Refinement Beyond Headline)

### 5.1 Smooth Gaussian Shell-Local 2D WKE (`polish_results.json`, $T_e=1\,\mathrm{eV}$, coll ON, $k_\perp$ proxy, $t_{\rm end}=3\times 10^{10}\,\mathrm{s}$)
| $N_k$ | `tol` | $k_{\min}$ | $W_{\rm sat}/U_b$ | $W_{\rm cond}/U_b$ | $\tau_{\rm rel}/\tau_{\rm IC}$ | Energy bal. |
|---:|---:|---:|---:|---:|---:|---:|
| 200 | `1e-2` | `1e-8` | `1.0672e-4` | `9.911e-5` | `8.252e-3` | `+1.02e-3` |
| 280 | `5e-3` | `1e-8` | `1.0419e-4` | `9.780e-5` | `9.916e-3` | `+6.66e-4` |
| **360 (head)** | **`5e-3`** | **`1e-8`** | **`1.1838e-4`** | **`1.105e-4`** | **`7.824e-3`** | **`+7.24e-4`** |
| **520 (+1 ref.)** | **`2e-3`** | **`1e-8`** | **`1.1207e-4`** | **`1.052e-4`** | **`8.889e-3`** | **`+2.85e-4`** |
| 360 | `5e-3` | `1e-6` | `1.1004e-4` | `1.041e-4` | `1.057e-2` | `+8.07e-4` |
| 360 | `5e-3` | `1e-10` | `1.0595e-4` | `9.802e-5` | `7.995e-3` | `+4.98e-4` |

*($N_\phi = 48 \to 96$ on boxcar shell in `wke_results.json` is identical to 5 significant digits. Across $N_k=200\to 520$ convergence is non-monotonic, spanning $W_{\rm sat}/U_b = 1.042\text{–}1.184\times 10^{-4}$ [$\pm 6.4\%$] and $\tau_{\rm rel}/\tau_{\rm IC} = 7.82\text{–}9.92\times 10^{-3}$. Axisymmetric 3D WKE convergence across $22\times 32 \to 28\times 40 \to 34\times 48$ is in Table 4.2b: `shell_3d` spans $W_{\rm sat}/U_b = 1.189\text{–}1.691\text{–}1.253\times 10^{-4}$ and $\tau_{\rm rel}/\tau_{\rm IC} = 4.42\text{–}1.63\text{–}3.05\times 10^{-3}$, while global `tot_3d` is identical to 4 digits [`1.091e-4`, `2.438e-3`] across all three grids.)*

### 5.2 Quasi-Saturated 1D Kinetic-Zakharov (`polish_results.json`, $u_e/c=0.025$, $\gamma_0/\omega_{pe}=1.5\times 10^{-4}$, $t_{\rm end}=2.6\times 10^5$)
| Tag | $N$ | $\Delta\tau$ | $W_{\rm sat}/(n_e T_e)$ | $W_{\rm cond}/(n_e T_e)$ | LL frac | Late slope | Plasmon bal. |
|---|---:|---:|---:|---:|---:|---:|---:|
| `N1024_dt2` | 1024 | 2.0 | `7.8722e-3` | `3.047e-3` | `0.488` | `+0.771` | `+1.8e-1` |
| **Head (`N=2048, dt=2`)** | **2048** | **2.0** | **`7.041e-3`** | **`2.827e-3`** | **`0.687`** | **`+0.635`** | **`+2.3e-5`** |
| `N2048_dt1` (+1 $\Delta\tau$ ref.) | 2048 | 1.0 | `7.0453e-3` | `2.851e-3` | `0.692` | `+0.625` | `+1.2e-5` |
| **`N4096_dt2` (+1 $N$ ref.)** | **4096** | **2.0** | **`7.8538e-3`** | **`3.221e-3`** | **`0.698`** | **`+0.311`** | **`-1.1e-11`** |

---

## 6. Honest Limitations and Weakest Step

1. **Regime gap and subsonic MI cascade calibration (weakest step):** Direct 1D/2D kinetic-Zakharov PDE simulations sit at rescaled parameters ($u_e/c \ge 0.00625$, $\gamma_0/\omega_{pe} \ge 2.5\times 10^{-5}$), $4.5\text{–}36\times$ warmer and $\sim 10^3\text{–}10^4\times$ more strongly driven than real void beams ($\omega_{i0}/\omega_{pe}=9.4\times 10^{-9}$, deeply subsonic $\mathcal{W}\sim 7\times 10^{-7}\ll m_e/m_p$). While our 2D vector KZ test verifies the spectral-width onset criterion at $W_0 = \frac{1}{8}\cdot 3k_0^2\lambda_D^2$ and our axisymmetric 3D WKE verifies condensation to $|\mathbf{k}|\ll \omega_{pe}/c$, the nonlinear high-$k$ MI transfer rate in the WKE remains modeled rather than calibrated by a deeply subsonic 3D kinetic-Zakharov or PIC simulation.
2. **Threshold-model sensitivity:** As quantified in §4.2, the rapid-cooling branch ($\tau_{\rm rel}/\tau_{\rm IC} \sim (2\text{–}8)\times 10^{-3}$) hinges on NLD condensation reaching $|\mathbf{k}| c/\omega_{pe} \lesssim 0.05$ (or narrow comoving spectral width $\Delta k \lesssim 0.05\,\omega_{pe}/c$) with subsonic MI active down to $\mathcal{W} \sim 10^{-7}\text{–}10^{-6}$. If an additional mechanism prevented low-$|\mathbf{k}|$ condensation (effective floor $k_{\rm floor} c/\omega_{pe} \ge 0.10$, or fixed-$k_\parallel$ full $|\mathbf{k}|$) or raised the effective MI threshold toward $m_e/m_p$, the beam would revert to the survival branch ($\tau_{\rm rel}/\tau_{\rm IC} \approx 10\text{–}24$).
3. **1-angle global QL surrogate vs. full 2D $(k_\perp, \theta^R)$ QL + NLD + MI:** Our single-angle surrogate gives $\Delta\theta/\Delta\theta_0 = 1.00\text{–}1.10$ alongside subsonic NLD+MI, but misses the narrow $\theta^R$ peak of Alawashra & Pohl (2024) (`2402.03127`). Scaling `2402.03127` Fig. 3's doubling time linearly to $W_{\rm res}\simeq 7.65\times 10^{-6} U_b$ gives $t_{\rm double}\sim 3.3\times 10^{10}\,\mathrm{s}$, shorter than $\tau_{\rm rel}\simeq 2.0\times 10^{11}\,\mathrm{s}$; full 2D $(k_\perp, \theta^R)$ QL broadening coupled to NLD+MI therefore remains open.
4. **Additional omitted physics:** Our driven vector KZ PDEs are 2D rather than 3D (and scalar `128²` has $15\text{–}18\%$ dealiasing loss, reduced to $0.30\%$ in 2D vector `128²` and $\le 1.3\times 10^{-4}$ on scalar `256²`); void density inhomogeneities, weak IGMF, and MeV cosmic-ray linear Landau damping (`2507.02423`) are omitted. The 18-run sensitivity cube and 30-point $k_\perp$-proxy phase diagram in `wke_results.json` used the earlier boxcar shell (within $4\%$ in $W_{\rm sat}$ and $1.8\times$ in $\tau_{\rm rel}$ of smooth Gaussian).

---

## 7. Files and Exact Reproduction Commands

- Code: `ion_response.py`, `kinetic_zakharov.py`, `wke_blazar.py`, `wke_3d_axi.py`, `run_all.py`, `polish_runs.py`, `revision_runs.py`
- Data (`data/`): `unit_tests.json`, `wke_results.json`, `kz1d_results.json`, `kz2d_results.json`, `polish_results.json`, `revision_results.json`
- Figures: `fig_kz1d_results.png`, `fig_kz2d_collapse.png`, `fig_kz2d_vector.png`, `fig_wke_benchmark.png`, `fig_phase_diagram.png`, `fig_mi_k_sensitivity.png`

Exact reproduction (from the submission directory, MAX 2 CPU threads):
```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 python3 -u run_all.py --part all
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 python3 -u polish_runs.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 python3 -u revision_runs.py
```
*(Timing on 2 CPU cores: `run_all.py --part all` ~55 min, `polish_runs.py` ~17 min, `revision_runs.py` ~28 min.)*
