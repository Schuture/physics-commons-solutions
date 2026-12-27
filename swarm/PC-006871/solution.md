# Phase Stiffness and Superconducting Coherence in the Ultradilute SrTiO₃ Pair Fluid (`PC-006871`)

**Verdict:** `partial`

## Executive Summary

We solve the finite-temperature conserving Nambu–Gor'kov and Ward-identity-consistent superfluid phase-stiffness equations (Bethe–Salpeter $\ell=1$ current-vertex equation in the $\tau_0, \tau_3, \tau_1$ channels) together with the two-body vacuum bipolaron problem (including $\ell=1$ odd-frequency $p$-wave center-of-mass mixing and direct 2D finite-$Q$ verification) for the exact three-mode polar $\mathrm{SrTiO}_3$ model posed in `PC-006871` (`arXiv:2607.18757`, Cui, Sous, Millis, and Reichman, July 2026) in the self-consistent $GV$ ($n\to 0$ $\mathrm{scGW}$) approximation. Using a pole-subtracted direct-Lorentzian Matsubara formulation alongside the sparse-IR $\tau_F$ engine, we extend both the conserving stiffness and the fixed-grid two-body bipolaron calculations cleanly down to $T = 0.15\ \mathrm{K}$ (and exact $T = 0$ for the vacuum bipolaron).

Across the ultradilute regime ($n \lesssim 3\times 10^{16}\ \mathrm{cm}^{-3}$), thermal phase fluctuations strongly suppress global 3D phase coherence below the linearized pairing onset $T_{\mathrm{pair}}(n)$:

- **Benchmark density $n = 10^{16}\ \mathrm{cm}^{-3}$** ($T_F = 0.9353\ \mathrm{K}$, $Z_{k_F}^{GV} = 1.9305$, $T_F^* \equiv E_F/Z_{k_F} = 0.4845\ \mathrm{K}$ [vs `arXiv:2607.18757` $\mathrm{scGW}$: $Z_{k_F}=1.8862$, $T_F^*=0.4959\ \mathrm{K}$, $T_{\mathrm{pair}}=0.7908\ \mathrm{K}$]):
  - Our exact $GV$ pairing onset is **$T_{\mathrm{pair}} = 0.7870\ \mathrm{K}$** ($1.624\,T_F^*$; within $0.48\%$ of `arXiv:2607.18757` $\mathrm{scGW}$).
  - The finite-$\Delta$ transition at $T_{\mathrm{pair}}$ is **continuous (second-order)**, reaching a low-$T$ gap $\Delta_0(0.15\ \mathrm{K}) = 1.279\ \mathrm{K}$ (frozen-$\Sigma_N$) / $1.304\ \mathrm{K}$ (full self-consistent Nambu–Gor'kov) $\approx 1.63\text{–}1.66\,T_{\mathrm{pair}}$ and compact internal pair RMS size $\xi_{\mathrm{pair}} \approx 12.2\text{–}13.7\ \mathrm{nm}$ (frozen) / $12.3\text{–}13.3\ \mathrm{nm}$ (full), much smaller than the inter-pair spacing $d_B = (n/2)^{-1/3} = 58.48\ \mathrm{nm}$ (confirming preformed-pair / BEC-crossover character).
  - Crucially, momentum dependence of the polaronic self-energy ($Z_k \approx 1.565\text{–}1.589$) reduces the single-polaron effective mass to **$m_p^*/m^* = Z_\omega/Z_k \approx 1.232\text{–}1.233$** as $T \to 0$, far below $Z_\omega \approx 1.930$.
  - Directly evaluating the conserving mean-field phase stiffness ($f = \frac{1}{2}\rho_s (\nabla\theta)^2$, $\rho_{\mathrm{dia}} = n/(4m^*) = 1.0527\times 10^{-3}\ \mathrm{K/nm}$) down to $T = 0.15\ \mathrm{K}$ (where bare BCS Yosida depletion is $<0.03\%$) gives **$\rho_s^{\mathrm{MF}}(0.15\ \mathrm{K})/\rho_{\mathrm{dia}} = 0.8093$** at $n_{\mathrm{ex}} = 75$ (**$0.8097$** at $n_{\mathrm{ex}} = 110$, $\rho_s^{\mathrm{MF}} = 8.52\times 10^{-4}\ \mathrm{K/nm}$; frozen and full self-consistent Nambu–Gor'kov agree to $<0.01\%$; anomalous $\tau_1$ vertex $<0.06\%$), rather than $1/Z_\omega \approx 0.52$. Via the dilute pair-fluid relation $\rho_s = n/(2m_B)$, this corresponds to $m_B/(2m^*) = \rho_{\mathrm{dia}}/\rho_s^{\mathrm{MF}} = \mathbf{1.235\text{–}1.236}$.
  - Evaluating the two-body vacuum bipolaron mass on a **fixed** radial momentum grid (eliminating the moving-grid discretization error in $E_{\mathrm{pol}}$ that caused $n_k$-drift in the earlier finite-difference estimate) and cooling into the low-$T$ regime ($T \le 0.20\ \mathrm{K}$, where thermal Pauli blocking and residual thermal density vanish) yields **$m_B/(2m^*) = 1.224$ (fixed-$\Sigma_{\mathrm{rel}}$) / $1.225$ (full FD) at $T = 0.16\ \mathrm{K}$** (converged to $\le 0.13\%$ for $n_k = 240\text{–}640$), saturating to **$1.233\text{–}1.240$ for $T \le 0.10\ \mathrm{K}$** ($T = 0$: $E_b = 1.295\text{–}1.296\ \mathrm{K}$, $\xi_{\mathrm{pair}} = 17.13\ \mathrm{nm}$). All three independent microscopic mass scales — $m_p^*/m^* = 1.232$, vacuum $m_B/(2m^*) = 1.224\text{–}1.240$, and $\rho_{\mathrm{dia}}/\rho_s^{\mathrm{MF}}(0.15\ \mathrm{K}) = 1.235\text{–}1.236$ — agree to within $\sim 1\%$.
  - Thermal quasiparticle depletion is $<4\%$ at $T = 0.35\ \mathrm{K}$ and $<0.2\%$ for $T \le 0.20\ \mathrm{K}$. Thermal **phase fluctuations** dominate, yielding two continuum/lattice 3D phase-coherence **estimates** (neither of which is a rigorous bound on $T_c$):
    - **3D XY lattice estimate with inter-pair spacing cutoff $a = d_B = 58.48\ \mathrm{nm}$** ($k_B T_\theta^{\mathrm{XY}} = 2.2018\,\rho_s^{\mathrm{MF}} a$): **$T_\theta^{\mathrm{XY}}(d_B) = 0.110\ \mathrm{K}$** at $T = 0.15\ \mathrm{K}$ (**$0.227\,T_F^*$**, $0.117\,T_F$, $0.140\,T_{\mathrm{pair}}$; $0.104\ \mathrm{K}$ at $0.35\ \mathrm{K}$).
    - **Dilute 3D ideal bipolaron BEC estimate** ($T_{\mathrm{BEC}} = \frac{2\pi}{m_B}[n/(2\zeta(3/2))]^{2/3} = 3.3125\,\rho_s^{\mathrm{BEC}} d_B$): bare $m_B = 2m^*$ gives $0.2039\ \mathrm{K}$ ($0.421\,T_F^*$, $0.218\,T_F$). Using our converged microscopic pair mass $m_B/(2m^*) = 1.224\text{–}1.240$ ($T = 0.16\ \mathrm{K}$ through $T \to 0$, matching $\rho_{\mathrm{dia}}/\rho_s^{\mathrm{MF}}(0.15\ \mathrm{K}) = 1.235$) gives **$T_{\mathrm{BEC}}(m_B) = 0.165\text{–}0.167\ \mathrm{K}$** (**$0.340\text{–}0.344\,T_F^*$**, **$0.176\text{–}0.178\,T_F$**; $0.168\text{–}0.170\ \mathrm{K} = 0.35\,T_F^*$ if evaluated at $T = 0.20\ \mathrm{K}$).
    - **Status of the naive pair-size XY formula ($a = \sqrt{\pi}\xi_{\mathrm{pair}} \approx 23.6\ \mathrm{nm}$, giving $\sim 0.044\ \mathrm{K} \approx 0.09\,T_F^*$)**: As explained in Sec. 4.5, in the compact-pair regime $\sqrt{\pi}\xi_{\mathrm{pair}} < d_B$, the internal pair radius $\xi_{\mathrm{pair}}$ decouples from the macroscopic condensate healing/phase-coherence length $\xi_{\mathrm{phase}} \gtrsim d_B$. Applying $a = \sqrt{\pi}\xi_{\mathrm{pair}} < d_B$ assigns $\sim (d_B/a)^3 \approx 15$ independent phase variables per composite boson, predicts an unphysical $T_c \to 0$ limit for point-like bosons ($\xi_{\mathrm{pair}} \to 0$), and violates the $n^{2/3}$ Bose-condensation scaling ($T_\theta \propto n^1$). The physical XY UV cutoff is $a = \max(d_B, \sqrt{\pi}\xi_{\mathrm{pair}})$, so the pair-size formula does not apply to compact pairs and is excluded from our $T_c$ estimate range.
    - **Resulting estimate at $n = 10^{16}\ \mathrm{cm}^{-3}$**: Combining the 3D XY ($a=d_B$) and ideal bipolaron BEC estimates (alongside unitary BCS–BEC crossover suppression, $0.152\,T_F / 1.23 \approx 0.12\,T_F \approx 0.12\ \mathrm{K}$) places **$T_c(10^{16}\ \mathrm{cm}^{-3}) \approx 0.11\text{–}0.17\ \mathrm{K}$** (**$T_c/T_F^* \approx 0.22\text{–}0.35$**, **$T_c/T_F \approx 0.12\text{–}0.18$**, **$T_c/T_F^{\mathrm{qp}} \approx 0.14\text{–}0.22$**), a **$4.7\times\text{–}7.2\times$ suppression** (roughly **$5\times\text{–}7\times$**) below $T_{\mathrm{pair}} = 0.787\ \mathrm{K}$.
- **Ultradilute density range ($n = 10^{15}\text{–}3\times 10^{16}\ \mathrm{cm}^{-3}$)**: Directly computed low-$T$ conserving stiffness stays nearly density-independent ($\rho_s^{\mathrm{MF}}/\rho_{\mathrm{dia}} \approx 0.79\text{–}0.81$), giving a flat plateau **$T_c(n)/T_F^*(n) \approx 0.22\text{–}0.35$** ($T_c \propto n^{2/3}$) while $T_{\mathrm{pair}}(n)/T_c(n)$ widens rapidly toward lower density ($3.3\times\text{–}5.1\times$ at $3\times 10^{16}$, $4.7\times\text{–}7.2\times$ at $10^{16}$, $7\times\text{–}11\times$ at $3\times 10^{15}$, and $11\times\text{–}16\times$ at $10^{15}\ \mathrm{cm}^{-3}$).

---

## 1. Model, Units, and Literature Triage

### 1.1 Exact Model Parameters

We use Hartree atomic units ($\hbar = m_e = e = 4\pi\epsilon_0 = 1$, $E_h/k_B = 315775.02\ \mathrm{K}$, $a_0 = 0.05291772\ \mathrm{nm}$):
- Isotropic parabolic band, $m^* = 2.1\,m_e$.
- Bare polar interaction:
  $$V(q, i\nu) = \frac{4\pi}{\epsilon_\infty q^2} \prod_{j=1}^{3} \frac{\nu^2 + \omega_{\mathrm{TO},j}^2}{\nu^2 + \omega_{\mathrm{LO},j}^2} \equiv \frac{4\pi}{\epsilon_\infty q^2} F_3(\nu)$$
  with $\epsilon_\infty = 6.16$, $\omega_{\mathrm{TO}} = (1.24, 22.39, 73.24)\ \mathrm{meV}$, $\omega_{\mathrm{LO}} = (21.80, 55.72, 102.14)\ \mathrm{meV}$.
- Derived static permittivity and Fröhlich couplings:
  - $\epsilon_0 = \epsilon_\infty \prod_j (\omega_{\mathrm{LO},j}/\omega_{\mathrm{TO},j})^2 = 22932.92$ ($\epsilon_0/\epsilon_\infty = 3722.88$, $F_3(0) = 2.6861\times 10^{-4}$).
  - Mode Fröhlich couplings $\alpha_j = (0.0285, 1.1216, 1.8728)$, total $\sum_j \alpha_j = 3.0229$, effective $\omega_{\mathrm{LO,eff}} = \sum_j \alpha_j \omega_{\mathrm{LO},j}/\sum_j \alpha_j = 84.16\ \mathrm{meV}$.
- Benchmark scales at $n = 10^{16}\ \mathrm{cm}^{-3}$: $n a_0^3 = 1.48185\times 10^{-9}$, $k_F = 3.527\times 10^{-3}\,a_0^{-1}$, $E_F = 0.0806\ \mathrm{meV}$ ($T_F = 0.93529\ \mathrm{K}$), $d_e = n^{-1/3} = 46.42\ \mathrm{nm}$, $d_B = (n/2)^{-1/3} = 58.48\ \mathrm{nm}$, $\rho_{\mathrm{dia}} = n/(4m^*) = 1.0527\times 10^{-3}\ \mathrm{K/nm}$, and charged-Bose-gas scales (for bare $m_B=2m^*, q_B=2e, \epsilon_0=22933$): $T_{\mathrm{BEC}}(2m^*) = 0.2039\ \mathrm{K}$, $\omega_{p,B} = 0.1964\ \mathrm{K}$ ($\omega_{p,B}/T_{\mathrm{BEC}} = 0.963$), $r_{s,B} = 0.502$; for dressed bipolarons ($m_B/(2m^*) \approx 1.232$): $T_{\mathrm{BEC}}(m_B) = 0.1655\ \mathrm{K}$, $\omega_{p,B} = 0.1769\ \mathrm{K}$ ($\omega_{p,B}/T_{\mathrm{BEC}} = 1.069$), $r_{s,B} = 0.619$.

### 1.2 Literature Triage (Not Already Solved)

We opened and read the full text of the source paper `arXiv:2607.18757v1` (Cui, Sous, Millis, Reichman, July 2026), whose Sec. IV explicitly leaves the superfluid phase stiffness and fluctuation thermodynamics of the ultradilute pair fluid open. Its companion repository (`zhcui/migdal_preview`) contains only normal-state and linearized-gap data (`efstar_line.csv` and `z_scan.csv`). Searches across arXiv and the web through December 2026 found no later paper solving `PC-006871`. We also verified benchmark and crossover-length-scale references cited below:
- V. J. Emery and S. A. Kivelson, *Nature* **374**, 434 (1995) (3D XY phase-fluctuation scale in low-superfluid-density superconductors).
- F. Pistolesi and G. C. Strinati, *Phys. Rev. B* **49**, 6356 (1994) and *Phys. Rev. B* **53**, 15168 (1996); F. Palestini and G. C. Strinati, *Phys. Rev. B* **89**, 224508 (2014), `arXiv:1406.4396` (decoupling of internal pair size $\xi_{\mathrm{pair}}$ from condensate healing / phase-coherence length $\xi_{\mathrm{phase}}$ in the BEC regime).
- R. Haussmann, W. Rantner, S. Cerrito, and W. Zwerger, *Phys. Rev. A* **75**, 023610 (2007), `cond-mat/0608282` (self-consistent conserving BCS–BEC crossover thermodynamics).
- E. Burovski, N. Prokof'ev, B. Svistunov, and M. Troyer, *Phys. Rev. Lett.* **96**, 160402 (2006), `cond-mat/0602224`, and *New J. Phys.* **8**, 153 (2006), `cond-mat/0605350`; E. Burovski, E. Kozik, N. Prokof'ev, B. Svistunov, and M. Troyer, *Phys. Rev. Lett.* **101**, 090402 (2008), `0805.3047` (diagrammatic determinant Monte Carlo at unitarity: $T_c/E_F = 0.152(7)$).
- P. Arnold and G. Moore, *Phys. Rev. E* **64**, 066113 (2001), `cond-mat/0103227` (3D $O(2)$ $\phi^4$ field theory for dilute Bose gas $T_c$ shift: weak repulsion shifts $T_c$ upward above ideal $T_{\mathrm{BEC}}$).

---

## 2. Numerical Formulation and Conventions

### 2.1 Conventions

For a slow phase twist of the pair field $\Delta(\mathbf{r}) = \Delta e^{2i\mathbf{q}_s\cdot\mathbf{r}}$ ($\nabla\theta = 2\mathbf{q}_s$), the grand-potential density expands as
$$\Omega(\mathbf{q}_s) = \Omega(0) + \frac{1}{2}\rho_s (\nabla\theta)^2 = \Omega(0) + 2\rho_s q_s^2,$$
with clean Galilean-invariant $T=0$ limit $\rho_s = n/(4m^*)$ and dilute-Bose-pair limit ($n_B = n/2$, mass $m_B$) $\rho_s = n_B/m_B = n/(2m_B)$. The 3D XY transition on a cubic lattice with spacing $a$ obeys $k_B T_\theta^{\mathrm{XY}} = 2.2018\,\rho_s a$ (since $K_c = 1/2.20184 \approx 0.454165$), while the ideal 3D Bose–Einstein condensation temperature satisfies
$$k_B T_{\mathrm{BEC}} = \frac{2\pi}{m_B}\left(\frac{n_B}{\zeta(3/2)}\right)^{2/3} = 3.3125\,\rho_s^{\mathrm{BEC}}\,d_B, \qquad \frac{T_{\mathrm{BEC}}}{T_F} = \frac{2\pi}{(6\pi^2\zeta(3/2))^{2/3}} \cdot \frac{2m^*}{m_B} = 0.218035 \cdot \frac{2m^*}{m_B}.$$

### 2.2 Solver Architecture (`solver_core.py`, `nambu_stiffness.py`, `bipolaron_pair.py`)

1. **Radial Coulomb kernels (`solver_core.py`)**: Exact piecewise-linear analytic antiderivative for the $\ell=0$ logarithmic Coulomb kernel $M_0(k,p)$ (with analytic series in $k<0.12p$ and $p<0.12k$ to eliminate cancellation across 4 decades of $k$), plus cell-averaged $\ell=1$ kernel $M_1(k,p)$.
2. **Two independent Matsubara convolution engines**:
   - **Sparse-IR $\tau_F$ engine (`T >= 0.35 K`)**: `sparse-ir` ($\Lambda=10^9$ for $T\ge 0.40\ \mathrm{K}$, $\Lambda=10^8$ for $T<0.40\ \mathrm{K}$, $\epsilon_{\mathrm{IR}}=10^{-12}$) augmented with low-$m$ odd/even frequencies and geometric high-$m$ coverage, paired with well-conditioned direct sum weights `W_mats_F` (exact low-$m$ sum + 6-point Gauss–Legendre in $\ln\omega$ + analytic $1/\omega^2$ tail) and analytic BCS/quasiparticle reference subtraction.
   - **Pole-subtracted direct-Lorentzian Matsubara engine (`T = 0.70 K` down to `T = 0.15 K` for stiffness and exact `T = 0` for the vacuum bipolaron)**: Below $T \approx 0.30\ \mathrm{K}$, the IR $\omega_F \to \tau_F$ pseudoinverse develops a spurious low-frequency zig-zag eigenmode amplified near $\tau \to \beta$ by $\Delta F_3(\tau)$ and $G^2$. To eliminate this completely and reach $T \le T_c$ and exact $T = 0$, we integrate the three partial-fraction phonon Lorentzians $\Delta F_3(\nu) = -\sum_{j=1}^3 C_j \omega_{\mathrm{LO},j}^2 / (\nu^2 + \omega_{\mathrm{LO},j}^2)$ analytically on smoothly matched Matsubara-to-geometric frequency panels (`make_smooth_w_grid`, `build_lorentz_K`, `w_max = 50000 Ha`), combined with **exact analytic residue subtraction** of the reference Green's function $G_{\mathrm{ref}}$ (`sig_dyn_pole_exact`, `sig_dyn_bcs_ref_exact`, matching IR to $6.1\times 10^{-13}$ relative on bare $G_0 V$) and the $\ell=1$ current-vertex reference $G_{1,0}^{\mathrm{ref}}, G_{1,3}^{\mathrm{ref}}$ (`sig_dyn_G1ref_exact_03`, matching IR to $5.2\times 10^{-12}$ relative). This resolves the narrow $\omega_{\mathrm{LO}}$ peak at $\omega' = \omega$ for all $\omega$ and $k$, converges cleanly in $\sim 12$ iterations at every $T$ down to $T = 0$, and agrees with the fixed-grid IR engine to 5 digits at $T = 0.50, 0.38, 0.30\ \mathrm{K}$.
3. **Self-consistent Nambu–Gor'kov $GV$ (`nambu_stiffness.py`)**: Solves the gauge-pinned normal self-energy $\Sigma_{\mathrm{rel}} = \Sigma_N - \mathrm{Re}\Sigma_N(0,0)$ and anomalous self-energy $\Phi(k,i\omega_m) = +\mathcal{C}_0[W, F]$ (direct `FW_even` kernel, audited against `tauF` to $\le 10^{-4}$ relative error) with decoupled nested Anderson acceleration (`SigN`-only inner loop, safeguarded `Phi`-only outer loop). At $n=10^{16}\ \mathrm{cm}^{-3}$, full Nambu $\Sigma_N$ feedback shifts $\rho_s^{\mathrm{MF}}$ by $+1.1\text{–}1.7\%$ near $T_{\mathrm{pair}}$ ($0.60\text{–}0.74\ \mathrm{K}$) and by $<0.01\%$ at $T = 0.15\ \mathrm{K}$ (`0.80931` frozen vs `0.80934` full).
4. **Conserving phase stiffness (Bethe–Salpeter $\ell=1$ current vertex)**: Solves the coupled linear $\ell=1$ vertex equation for $\mathbf{\Lambda}_1 = (v_{\mathrm{bare}} + \Sigma_{1,0})\tau_0 + \Sigma_{1,3}\tau_3 + \Sigma_{1,1}\tau_1$ via `scipy.sparse.linalg.gmres` (`rtol=1e-8` to `1e-9`) and evaluates
   $$\rho_s = \frac{1}{4}\left[\frac{n}{m^*} + \frac{1}{3\pi^2 m^*}\int_0^\infty dk\,k^3 \frac{1}{\beta}\sum_m G_{1,0}(k,i\omega_m)\right]$$
   with analytic bare-BCS reference subtraction for $G_{1,0}$.
5. **Two-body bipolaron solver (`bipolaron_pair.py`)**: Solves the $n\to 0$ Dyson equation and Thouless condition $\lambda(Q=0; T, \mu_{\mathrm{eff}}^*) = 1$ on a **fixed** $\mu_{\mathrm{eff}}$-independent radial momentum grid (`make_fixed_bipolaron_kgrid`, $k_\mu^{\mathrm{ref}} = \sqrt{2m^*\cdot 1.5\ \mathrm{K}}$). Holding the momentum grid fixed is essential: because $E_{\mathrm{pol}} \approx -191.6\ \mathrm{meV} \approx -2223\ \mathrm{K}$ is four orders of magnitude larger than the binding energy $E_b \approx 1.30\ \mathrm{K}$, allowing $k_\mu$ to vary with $|\mu_{\mathrm{eff}}|$ injects a momentum-grid discretization shift in $E_{\mathrm{pol}}$ into $\mu_{\mathrm{phys}}(\mu_{\mathrm{eff}}^*+h) - \mu_{\mathrm{phys}}(\mu_{\mathrm{eff}}^*-h)$ and $\mu_{\mathrm{phys}}(0) - \mu_{\mathrm{phys}}(\mu_{\mathrm{eff}}^*)$. With a fixed grid, exact binding energy $E_b^{\mathrm{ex}} = 2[\mu_{\mathrm{phys}}(0) - \mu_{\mathrm{phys}}(\mu_{\mathrm{eff}}^*)]$ and exact pair effective mass
   $$m_B = \frac{d\lambda/d\mu_{\mathrm{phys}}}{-4\,\partial\lambda/\partial Q^2}$$
   (evaluated via fixed-$\Sigma_{\mathrm{rel}}$ $Z_\omega\,\partial\lambda/\partial\mu_{\mathrm{eff}}$, full finite-difference $d\lambda/d\mu_{\mathrm{phys}}$, and independent direct 2D $\ell=0,1,2$ finite-$Q$ solves) converge rapidly in $n_k$, $n_{\mathrm{ex}}$, $h$, $n_\theta$, and $Q$.

---

## 3. Limiting-Case Checks and Ward Identity Validation

| Check | Observable | Result | Reference / Exact |
|---|---|---|---|
| Empty-band 3-pole analytic $\Sigma$ | $\max\lvert\Sigma_{\mathrm{num}}-\Sigma_{\mathrm{exact}}\rvert$ | $6.07\times 10^{-15}\ \mathrm{Ha}$ (rel $1.35\times 10^{-12}$) | $0$ |
| Pole-subtracted `G0V` vs IR | $\max\lvert\Sigma_{\mathrm{ex}}-\Sigma_{\mathrm{IR}}\rvert$ | $5.55\times 10^{-15}\ \mathrm{Ha}$ (rel $6.06\times 10^{-13}$) | $0$ |
| Pole-subtracted `G1_ref` vs IR | $\max\lvert S_{0,\mathrm{ex}}-S_{0,\mathrm{IR}}\rvert$ | $1.89\times 10^{-13}$ (rel $5.20\times 10^{-12}$) | $0$ |
| One-shot $G_0V$ mass factor | $Z_\omega(k=0)$ | $2.51138$ | $1+\sum\alpha_j/2 = 2.51147$ |
| Bare-$G_0$ bipolaron mass ($T\to 0$) | $m_B/(2m^*)$ | $1.0011$ (direct $T=0$) / $1.0062$ (IR) | $1.0000$ |
| Contact BCS ($T=0.5\ \mathrm{K}, \Delta=1.5\ \mathrm{K}$) | $\rho_{\mathrm{lad}}/\rho_{\mathrm{dia}}$ | $0.8013920054$ (diff $3.57\times 10^{-10}$) | $0.8013920050$ (exact Yosida) |
| Static attractive Yukawa + Fock ($T=0.3\ \mathrm{K}, \Delta=3\ \mathrm{K}$) | $\rho_{\mathrm{lad}}/\rho_{\mathrm{dia}}$ | $0.999825$ | $1.0000$ (Galilean invariance) |
| Static Yukawa + Fock normal ($T=1.8\ \mathrm{K}$, $v_{\mathrm{eff}}/v_b=0.503$) | $\rho_{\mathrm{bub}}/\rho_{\mathrm{dia}} \to \rho_{\mathrm{lad}}/\rho_{\mathrm{dia}}$ | $-0.6672 \to -0.0149$ | $0$ (quadrature residual) |
| Normal-state Ward ($n=10^{16}\ \mathrm{cm}^{-3}, T=1.0\ \mathrm{K}$, IR) | $\mathrm{bub} / v_0 / \mathrm{lad}$ | $+0.52882 / +3.456\times 10^4 / +4.458\times 10^{-4}$ | $0$ ($10^8\times$ cancellation) |
| Normal-state Ward ($n=10^{17}\ \mathrm{cm}^{-3}, T=2.0\ \mathrm{K}$, IR) | $\mathrm{bub} / v_0 / \mathrm{lad}$ | $+0.54884 / +3.458\times 10^3 / +3.187\times 10^{-4}$ | $0$ |
| Normal-state Ward ($n=10^{18}\ \mathrm{cm}^{-3}, T=5.0\ \mathrm{K}$, IR) | $\mathrm{bub} / v_0 / \mathrm{lad}$ | $+0.56678 / +3.462\times 10^2 / +4.399\times 10^{-4}$ | $0$ |

The normal-state Ward identity cancels a bare $v_0$-vertex term of $+3.46\times 10^4\,\rho_{\mathrm{dia}}$ down to $+4.5\times 10^{-4}\,\rho_{\mathrm{dia}}$ in the IR solver (and down to $-3.6\times 10^{-3}\,\rho_{\mathrm{dia}}$ at $n_{\mathrm{ex}} = 110$ in the pole-subtracted direct-Lorentzian solver, scaling monotonically as $O(n_{\mathrm{ex}}^{-2})$: $-1.16\times 10^{-2}, -6.53\times 10^{-3}, -3.58\times 10^{-3}$ for $n_{\mathrm{ex}} = 45, 75, 110$).

---

## 4. Results

### 4.1 Temperature Dependence at $n = 10^{16}\ \mathrm{cm}^{-3}$ (`n1e16_T_scan.csv`, `lowT_stiffness.csv`)

With $T_{\mathrm{pair}}^{GV} = 0.78700\ \mathrm{K}$, $T_F = 0.9353\ \mathrm{K}$, $Z_{k_F} = 1.9305$, $T_F^* = 0.4845\ \mathrm{K}$, $d_B = 58.48\ \mathrm{nm}$, and $\rho_{\mathrm{dia}} = 1.0527\times 10^{-3}\ \mathrm{K/nm}$:

| $T$ (K) | $T/T_{\mathrm{pair}}$ | Mode / Engine | $\mu_{\mathrm{eff}}$ (K) | $\Delta_0$ (K) | $\xi_{\mathrm{pair}}$ (nm) | $\rho_{\mathrm{BCS}}/\rho_{\mathrm{dia}}$ | $\rho_{\mathrm{bub}}/\rho_{\mathrm{dia}}$ | $\rho_{\mathrm{lad}}/\rho_{\mathrm{dia}}$ | $\rho_{\mathrm{dia}}/\rho_{\mathrm{lad}}$ | $T_\theta^{\mathrm{XY}}(d_B)$ (K) |
|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.810 | 1.029 | frozen (IR) | $+0.018$ | 0.019 | 11.98 | — | 0.5329 | 0.0007 | — | 0.0001 |
| 0.795 | 1.010 | frozen (IR) | $+0.078$ | 0.003 | 12.10 | — | 0.5332 | 0.0005 | — | 0.0001 |
| 0.785 | 0.997 | frozen (IR) | $+0.109$ | 0.113 | 12.21 | — | 0.5357 | 0.0065 | — | 0.0009 |
| 0.775 | 0.985 | frozen (IR) | $+0.105$ | 0.277 | 12.23 | — | 0.5469 | 0.0366 | — | 0.0050 |
| 0.760 | 0.966 | frozen (IR) | $+0.100$ | 0.413 | 12.28 | — | 0.5633 | 0.0807 | — | 0.0109 |
| 0.740 | 0.940 | frozen (IR) | $+0.094$ | 0.538 | 12.33 | — | 0.5844 | 0.1371 | — | 0.0186 |
| 0.740 | 0.940 | **full** (IR) | $+0.068$ | 0.550 | 12.31 | — | 0.5853 | **0.1395** | — | 0.019 |
| 0.700 | 0.889 | frozen (IR) | $+0.083$ | 0.715 | 12.45 | — | 0.6240 | 0.2422 | 4.129 | 0.0328 |
| 0.700 | 0.889 | **full** (IR) | $+0.034$ | 0.731 | 12.40 | — | 0.6255 | **0.2461** | 4.063 | 0.033 |
| 0.600 | 0.762 | frozen (IR) | $+0.064$ | 0.984 | 12.75 | 0.694 | 0.7078 | 0.4617 | 2.166 | 0.0626 |
| 0.600 | 0.762 | **full** (IR) | $-0.043$ | 1.004 | 12.64 | — | 0.7101 | **0.4669** | 2.142 | 0.063 |
| 0.500 | 0.635 | frozen (IR) | $+0.059$ | 1.137 | 13.05 | 0.848 | 0.7701 | 0.6223 | 1.607 | 0.0843 |
| 0.400 | 0.508 | frozen (IR) | $+0.072$ | 1.225 | 13.33 | 0.936 | 0.8121 | 0.7287 | 1.372 | 0.0988 |
| 0.350 | 0.445 | frozen (IR) | $+0.084$ | 1.251 | 13.46 | 0.963 | 0.8261 | 0.7636 | 1.310 | 0.1035 |
| 0.350 | 0.445 | **full** (direct, $n_{\mathrm{ex}}=75$) | $-0.171$ | 1.273 | 13.16 | 0.970 | 0.8268 | **0.7636** | 1.310 | 0.1035 |
| 0.300 | 0.381 | frozen (direct, $n_{\mathrm{ex}}=75$) | $+0.100$ | 1.266 | 13.56 | 0.981 | 0.8350 | 0.7840 | 1.276 | 0.1063 |
| 0.250 | 0.318 | frozen (direct, $n_{\mathrm{ex}}=75$) | $+0.118$ | 1.275 | 13.64 | 0.992 | 0.8409 | 0.7989 | 1.252 | 0.1083 |
| 0.200 | 0.254 | frozen (direct, $n_{\mathrm{ex}}=75$) | $+0.138$ | 1.279 | 13.70 | 0.998 | 0.8439 | 0.8065 | 1.240 | 0.1093 |
| 0.200 | 0.254 | **full** (direct, $n_{\mathrm{ex}}=75$) | $-0.193$ | 1.303 | 13.28 | 0.999 | 0.8440 | **0.8070** | 1.239 | 0.1094 |
| 0.150 | 0.191 | frozen (direct, $n_{\mathrm{ex}}=75$) | $+0.155$ | 1.279 | 13.73 | 0.9998 | 0.8449 | 0.8093 | 1.236 | 0.1097 |
| 0.150 | 0.191 | **full** (direct, $n_{\mathrm{ex}}=75$) | $-0.194$ | 1.304 | 13.29 | 0.9999 | 0.8449 | **0.8093** | **1.236** | **0.1097** |

*(Refining the direct-Lorentzian frequency grid at $T = 0.15\ \mathrm{K}$ gives full-Nambu $\rho_{\mathrm{lad}}/\rho_{\mathrm{dia}} = 0.80859, 0.80934, 0.80974$ for $n_{\mathrm{ex}} = 45, 75, 110$, extrapolating to $0.8101$ and $\rho_{\mathrm{dia}}/\rho_s^{\mathrm{MF}} = 1.234\text{–}1.236$, $T_\theta^{\mathrm{XY}}(d_B) = 0.1098\ \mathrm{K}$; momentum-grid refinement at $T = 0.20\ \mathrm{K}, n_{\mathrm{ex}} = 45$ gives $0.80537, 0.80550, 0.80554$ for $n_k = 240, 340, 440$, a $0.02\%$ shift.)*

Key features:
1. **Second-order pairing onset**: Seeding above $T_{\mathrm{pair}}$ ($0.795, 0.810\ \mathrm{K}$) decays to $\Phi \approx 0$ ($\rho_{\mathrm{lad}}/\rho_{\mathrm{dia}} \le 7\times 10^{-4}$), while below $T_{\mathrm{pair}}$ $\Delta_0$ rises continuously to $1.279\ \mathrm{K}$ (frozen) / $1.304\ \mathrm{K}$ (full) at $0.15\ \mathrm{K}$ (with high-frequency repulsive tail $\Phi_\infty \approx -20\Delta_0$ and sign-change node near $\omega_{\mathrm{node}} \approx 16\ \mathrm{meV}$).
2. **Direct low-$T$ saturation without extrapolation**: At $T = 0.15\ \mathrm{K}$ (inside the $T_c$ window), thermal quasiparticle depletion is $<0.03\%$ and $\rho_s^{\mathrm{MF}}/\rho_{\mathrm{dia}}$ saturates cleanly at **$0.809\text{–}0.810$** (matching $m^*/m_p^* = 1/1.232 = 0.812$). Frozen and full self-consistent Nambu–Gor'kov agree to $0.003\%$ in $\rho_s^{\mathrm{MF}}$ at $T = 0.15\ \mathrm{K}$ even though full Nambu feedback drives $\mu_{\mathrm{eff}}$ negative ($-0.194\ \mathrm{K}$) and increases $\Delta_0$ by $+2.0\%$. All direct-Lorentzian rows converge cleanly (`sc_conv=1, conv_ladder=1`, GMRES residual $<10^{-9}$).

### 4.2 Density Scan Across $n = 10^{15}\text{–}10^{18}\ \mathrm{cm}^{-3}$ (`density_summary.csv`, `lowT_stiffness.csv`)

Using the pole-subtracted direct-Lorentzian engine ($n_{\mathrm{ex}} = 75, n_k = 240$), we now directly evaluate low-$T$ conserving stiffness at all four ultradilute densities $n = 10^{15}, 3\times 10^{15}, 10^{16}, 3\times 10^{16}\ \mathrm{cm}^{-3}$ down to $T = 0.15\text{–}0.25\ \mathrm{K}$ (where bare BCS Yosida is $0.990\text{–}1.000$), while keeping the $10^{17}$ and $10^{18}\ \mathrm{cm}^{-3}$ pure-lattice $GV$ points (which omit carrier RPA screening $\Pi$) to show the crossover from compact pairs ($\sqrt{\pi}\xi_{\mathrm{pair}} \ll d_B$) to overlapping BCS pairs ($\sqrt{\pi}\xi_{\mathrm{pair}} > d_B$). In the table below, $T_{\mathrm{BEC}}(m_B)$ uses our converged low-$T$ pair mass $m_B/(2m^*) = 1.232$ (spanning $1.224\text{–}1.240$, i.e. $\pm 0.7\%$).

| $n$ ($\mathrm{cm}^{-3}$) | $T_F$ (K) | $Z_{k_F}^{GV}$ | $T_F^*$ (K) | $T_{\mathrm{pair}}^{GV}$ (K) | $T_{\mathrm{pair}}/T_F^*$ | $d_B$ (nm) | Lowest $T/T_{\mathrm{pair}}$ | $\mu_{\mathrm{eff}}$ (K) | $\Delta_0$ (K) | $\xi_{\mathrm{pair}}$ (nm) | $\sqrt{\pi}\xi_{\mathrm{pair}}/d_B$ | $\rho_{\mathrm{lad}}/\rho_{\mathrm{dia}}$ | $T_\theta^{\mathrm{XY}}(d_B)$ (K) | $T_{\mathrm{BEC}}(m_B)$ (K) | Dressed $r_{s,B}$ / $\omega_{p,B}/T_{\mathrm{BEC}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $10^{15}$ | 0.2015 | 1.9306 | 0.1044 | 0.3789 | 3.630 | 126.0 | 0.40 (0.150 K) | $-1.047$ | 0.426 | 16.64 | 0.234 | 0.7848 | 0.0229 | 0.0356 | 1.333 / 1.570 |
| $3\times 10^{15}$ | 0.4191 | 1.9306 | 0.2171 | 0.5281 | 2.432 | 87.36 | 0.28 (0.150 K) | $-0.710$ | 0.731 | 15.76 | 0.320 | 0.8032 | 0.0488 | 0.0742 | 0.924 / 1.306 |
| $10^{16}$ | 0.9353 | 1.9305 | 0.4845 | 0.7870 | 1.624 | 58.48 | 0.19 (0.150 K, full) | $-0.194$ | 1.304 | 13.29 | 0.403 | 0.8093 | 0.1097 | 0.1655 | 0.619 / 1.069 |
| $3\times 10^{16}$ | 1.9455 | 1.9305 | 1.0078 | 1.1605 | 1.152 | 40.55 | 0.22 (0.250 K) | $+1.951$ | 2.076 | 11.64 | 0.509 | 0.8092 | 0.2282 | 0.3443 | 0.429 / 0.890 |
| $10^{17}$ | 4.3412 | 1.9305 | 2.2487 | 1.7973 | 0.799 | 27.14 | 0.52 (0.935 K) | $+6.476$ | 3.271 | 9.61 | 0.628 | 0.6992 | 0.4399 | 0.7683 | 0.287 / 0.728 |
| $10^{18}$ | 20.150 | 1.9315 | 10.43 | 3.9277 | 0.376 | 12.60 | 0.52 (2.042 K) | $+39.02$ | 7.450 | 8.45 | 1.189 | 0.6921 | 2.0211 | 3.5657 | 0.133 / 0.496 |

Across $n = 10^{15}\text{–}3\times 10^{16}\ \mathrm{cm}^{-3}$, $\rho_s^{\mathrm{MF}}(T\to 0)/\rho_{\mathrm{dia}}$ stays flat at $0.79\text{–}0.81$ (at $10^{15}\ \mathrm{cm}^{-3}, 0.15\ \mathrm{K}$ residual Yosida is $0.990$, giving $0.785/0.990 = 0.793$; at $3\times 10^{15}\text{–}3\times 10^{16}\ \mathrm{cm}^{-3}$ it is directly $0.803\text{–}0.809$), and $\xi_{\mathrm{pair}}$ grows smoothly toward the vacuum two-body bipolaron radius $17.13\ \mathrm{nm}$ as $n \to 0$.

### 4.3 Vacuum Bipolaron ($E_b$, $\xi_{\mathrm{pair}}$, $m_B$) Down to $T = 0$ and Convergence (`bipolaron_runs.csv`, `bipolaron_nk_conv.csv`, `bipolaron_2d_conv.csv`)

Two issues affected the earlier $T = 0.38\ \mathrm{K}$ bipolaron mass ($m_B/(2m^*) = 1.06\text{–}1.10$ fixed-$\Sigma_{\mathrm{rel}}$ vs $1.37$ finite-difference):
1. **Moving-grid artifact in finite-difference $\mu_{\mathrm{phys}}$**: In the original `build_polaron_tuned`, setting $k_\mu = \sqrt{2m^*\max(|\mu_{\mathrm{eff}}|, T)}$ shifted the radial momentum grid between $\mu_{\mathrm{eff}}^* \pm h$ (and between $0$ and $\mu_{\mathrm{eff}}^*$), leaking a discretization shift in the large polaron energy $E_{\mathrm{pol}} \approx -191.6\ \mathrm{meV}$ into $\mu_{\mathrm{phys}}(\mu_{\mathrm{eff}}^*+h) - \mu_{\mathrm{phys}}(\mu_{\mathrm{eff}}^*-h)$ and causing non-convergence ($m_B/(2m^*) = 1.372, 1.243, 1.197, 1.164$ for $n_k = 240, 340, 440, 640$ at $0.38\ \mathrm{K}$). Holding the radial momentum grid fixed (`make_fixed_bipolaron_kgrid`) immediately restores $<0.16\%$ convergence across $n_k = 240\text{–}640$ at all temperatures.
2. **Thermal Pauli-blocking artifact at $T \sim E_b/2$**: Evaluating the zero-temperature Thouless-pole mass ratio $m_B = (d\lambda/d\mu_{\mathrm{phys}})/(-4\partial\lambda/\partial Q^2)$ at $T = 0.38\text{–}0.50\ \mathrm{K}$ — where $T$ is comparable to the quasiparticle binding scale $|\mu_{\mathrm{eff}}^*|/Z_\omega = 0.41\text{–}0.54\ \mathrm{K}$ — artificially lowers the apparent pair mass because the thermal occupation factor $1 - f(\xi_{\mathbf{k}+\mathbf{Q}/2}) - f(\xi_{-\mathbf{k}+\mathbf{Q}/2})$ suppresses $\partial\lambda/\partial\mu$ more strongly than $-\partial\lambda/\partial Q^2$. An independent bare-$G_0$ diagnostic at fixed $\mu = -0.65\ \mathrm{K}$ (whose exact $T=0$ pair mass is $2m^*$) directly confirms this: the apparent bare-$G_0$ ratio drops to $0.8428$ at $0.50\ \mathrm{K}$ and $0.8895$ at $0.38\ \mathrm{K}$, rising smoothly through $0.9271$ ($0.30\ \mathrm{K}$), $0.9750$ ($0.20\ \mathrm{K}$), $0.9895$ ($0.16\ \mathrm{K}$), and $1.0002\text{–}1.0011$ for $T \le 0.10\ \mathrm{K}$.

Using the fixed-grid pole-subtracted direct-Lorentzian solver (`nk = 340, n_ex = 45, h = 0.02 K`), we track the vacuum bipolaron cleanly from $T = 0.50\ \mathrm{K}$ down to exact $T = 0$:

| $T$ (K) | $n^*$ ($\mathrm{cm}^{-3}$) | $\mu_{\mathrm{eff}}^*$ (K) | $E_b^{\mathrm{ex}}$ (K) | $E_b^{Z_\omega}$ (K) | $\xi_{\mathrm{pair}}$ (nm) | $Z_\omega$ | $m_p^*/m^*$ | $d\mu_{\mathrm{eff}}/d\mu_{\mathrm{phys}}$ | $m_B/(2m^*)$ ($Z_\omega$ pert) | $m_B/(2m^*)$ (full FD) | $m_B/(2m_p^*)$ (FD) | 2D / pert ($Q=10^{-3}$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.50 | $2.59\times 10^{15}$ | $-0.7961$ | 0.5768 | 0.8247 | 14.26 | 1.9306 | 1.1971 | 2.5268 | 0.9550 | 1.0987 | 0.9178 | — |
| 0.38 | $1.06\times 10^{15}$ | $-1.0382$ | 0.8017 | 1.0756 | 15.32 | 1.9305 | 1.2148 | 2.2857 | 1.0584 | 1.1473 | 0.9444 | 0.9914 |
| 0.30 | $4.59\times 10^{14}$ | $-1.1487$ | 0.9324 | 1.1901 | 16.05 | 1.9305 | 1.2238 | 2.1405 | 1.1282 | 1.1795 | 0.9638 | — |
| 0.25 | $2.32\times 10^{14}$ | $-1.1961$ | 1.0054 | 1.2393 | 16.47 | 1.9304 | 1.2278 | 2.0615 | 1.1688 | 1.1985 | 0.9761 | — |
| 0.20 | $9.81\times 10^{13}$ | $-1.2270$ | 1.0717 | 1.2712 | 16.82 | 1.9304 | 1.2305 | 1.9970 | 1.2033 | 1.2151 | 0.9875 | 0.9907 |
| **0.16** | **$4.26\times 10^{13}$** | **$-1.2407$** | **1.1200** | **1.2854** | **17.02** | **1.9304** | **1.2318** | **1.9598** | **1.2236** | **1.2253** | **0.9947** | **0.9906** |
| 0.15 | $3.42\times 10^{13}$ | $-1.2428$ | 1.1315 | 1.2876 | 17.05 | 1.9304 | 1.2320 | 1.9529 | 1.2274 | 1.2272 | 0.9961 | — |
| 0.10 | $1.32\times 10^{13}$ | $-1.2475$ | 1.1864 | 1.2925 | 17.14 | 1.9304 | 1.2324 | 1.9336 | 1.2377 | 1.2329 | 1.0004 | — |
| 0.05 | $6.83\times 10^{12}$ | $-1.2479$ | 1.2390 | 1.2928 | 17.15 | 1.9304 | 1.2324 | 1.9314 | 1.2390 | 1.2337 | 1.0011 | — |
| **0.00** | **$0$** | **$-1.2504$** | **1.2957** | **1.2954** | **17.13** | **1.9304** | **1.2331** | **1.9295** | **1.2396** | **1.2333** | **1.0001** | **0.9905** |

*(Cross-check against fixed-grid sparse-IR at $T = 0.50, 0.38, 0.30\ \mathrm{K}$ agrees to 4–5 digits: e.g., at $0.38\ \mathrm{K}, n_k = 340$, IR gives $m_B/(2m^*) = 1.0587$ fixed-$\Sigma_{\mathrm{rel}}$ / $1.1473$ full FD vs $1.0584 / 1.1473$ direct-Lorentzian. As $T \to 0$, $d\mu_{\mathrm{eff}}/d\mu_{\mathrm{phys}} \to 1.9295$ matches $Z_\omega = 1.9304$ to $0.05\%$, $E_b^{\mathrm{ex}} = 1.2957\ \mathrm{K}$ matches $E_b^{Z_\omega} = 1.2954\ \mathrm{K}$ to $0.02\%$, and $m_B/(2m^*) = 1.233\text{–}1.240$ matches both $m_p^*/m^* = 1.233$ and $\rho_{\mathrm{dia}}/\rho_s^{\mathrm{MF}}(0.15\ \mathrm{K}) = 1.235\text{–}1.236$ to within $0.5\%$.)*

**Fixed-grid bipolaron convergence (`bipolaron_nk_conv.csv`, `bipolaron_2d_conv.csv`):**

| $T$ (K) | $n_k$ | $n_{\mathrm{ex}}$ | $h$ (K) | $\mu_{\mathrm{eff}}^*$ (K) | $\xi_{\mathrm{pair}}$ (nm) | $m_B/(2m^*)$ ($Z_\omega$ pert) | $m_B/(2m^*)$ (full FD) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.38 | 240 | 45 | 0.02 | $-1.0422$ | 15.32 | 1.0594 | 1.1484 |
| 0.38 | 340 | 45 | 0.02 | $-1.0382$ | 15.32 | 1.0584 | 1.1473 |
| 0.38 | 440 | 45 | 0.02 | $-1.0366$ | 15.33 | 1.0580 | 1.1469 |
| 0.38 | 640 | 45 | 0.02 | $-1.0354$ | 15.33 | 1.0577 | 1.1466 |
| 0.20 | 240 | 45 | 0.02 | $-1.2302$ | 16.81 | 1.2039 | 1.2160 |
| 0.20 | 340 | 45 | 0.02 | $-1.2270$ | 16.82 | 1.2033 | 1.2151 |
| 0.20 | 440 | 45 | 0.02 | $-1.2257$ | 16.83 | 1.2031 | 1.2147 |
| 0.20 | 640 | 45 | 0.02 | $-1.2247$ | 16.83 | 1.2030 | 1.2144 |
| 0.16 | 240 | 45 | 0.02 | $-1.2438$ | 17.00 | 1.2240 | 1.2262 |
| **0.16** | **340** | **45** | **0.02** | **$-1.2407$** | **17.02** | **1.2236** | **1.2253** |
| 0.16 | 440 | 45 | 0.02 | $-1.2395$ | 17.02 | 1.2235 | 1.2249 |
| **0.16** | **640** | **45** | **0.02** | **$-1.2385$** | **17.03** | **1.2233** | **1.2246** |
| 0.16 | 340 | 30 | 0.02 | $-1.2397$ | 17.02 | 1.2233 | 1.2255 |
| 0.16 | 340 | 60 | 0.02 | $-1.2410$ | 17.02 | 1.2237 | 1.2252 |
| 0.16 | 340 | 45 | 0.01 | $-1.2407$ | 17.02 | 1.2236 | 1.2252 |
| 0.16 | 340 | 45 | 0.04 | $-1.2407$ | 17.02 | 1.2236 | 1.2255 |

Across $n_k = 240 \to 640$ at $T = 0.16\ \mathrm{K}$, $m_B/(2m^*)$ changes by only $0.055\%$ ($Z_\omega$ pert) and $0.13\%$ (full FD); $n_{\mathrm{ex}} = 30 \to 60$ shifts it by $\le 0.04\%$; $h = 0.01 \to 0.04\ \mathrm{K}$ shifts it by $0.02\%$. Direct 2D ($\ell=0,1,2$) finite-$Q$ verification at $T = 0.16\ \mathrm{K}$ (`bipolaron_2d_conv.csv`) confirms exact angular and $O(Q^2)$ convergence:
- Angular quadrature ($Q=0.001\,a_0^{-1}$): $n_\theta = 8, 12, 16$ all give `dlam_Q2_2d / dlam_Q2_pert = 0.99057` (5-digit invariance).
- Step size ($n_\theta = 12$): $Q = 0.0005, 0.001, 0.002, 0.004\,a_0^{-1}$ give `ratio = 0.99804, 0.99057, 0.96222, 0.86805` ($1-\mathrm{ratio} = 0.00196, 0.00943, 0.03778, 0.13195$, scaling as $Q^2 \to 0$ and confirming exact agreement between the $\ell=1$ perturbation theory and direct 2D solve as $Q \to 0$).

### 4.4 Stiffness Convergence Tables (`n = 10^{16}\ \mathrm{cm}^{-3}, T = 0.70\ \mathrm{K}` and `T = 0.15–0.20 K`)

All grids include **one finer grid beyond the relied-on setting** (`nk=240, lam=1e9, tol=1e-6` for IR at $0.70\ \mathrm{K}$; `nk=240, n_ex=75` for direct-Lorentzian at $0.15\text{–}0.20\ \mathrm{K}$):

**IR momentum grid at $T = 0.70\ \mathrm{K}$ (`lam=1e9, tol=1e-6`, `conv_nk.csv`):**

| $n_k$ | $Z_{k_F}$ | $\lambda_{\mathrm{lin}}$ | $\Delta_0$ (K) | $\xi_{\mathrm{pair}}$ (nm) | $\rho_{\mathrm{bub}}/\rho_{\mathrm{dia}}$ | $\rho_{\mathrm{lad}}/\rho_{\mathrm{dia}}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 180 | 1.93105 | 1.02375 | 0.7193 | 12.443 | 0.62481 | 0.24457 |
| **240** (relied on) | 1.93075 | 1.02346 | 0.7152 | 12.449 | 0.62405 | 0.24219 |
| 320 | 1.93058 | 1.02330 | 0.7129 | 12.452 | 0.62360 | 0.24080 |
| **420** (finer) | 1.93048 | 1.02322 | 0.7116 | 12.454 | 0.62336 | 0.24004 |

**IR frequency cutoff $\Lambda$ (`nk=240, tol=1e-6`, `conv_lam.csv`) and SCF tolerance (`nk=240, lam=1e9`, `conv_tol.csv`):**
- $\Lambda_{\mathrm{IR}} = 10^8, 10^9, 10^{10}$ ($N_{\omega_F} = 290, 296, 300$) give $\rho_{\mathrm{lad}}/\rho_{\mathrm{dia}} = 0.24219, 0.24219, 0.24149$ ($0.29\%$ shift for $10^9 \to 10^{10}$).
- `tol` $= 10^{-5}, 10^{-6}, 10^{-7}, 10^{-8}$ give $\Delta_0 = 0.71534, 0.71523, 0.71523, 0.71523\ \mathrm{K}$ and $\rho_{\mathrm{lad}}/\rho_{\mathrm{dia}} = 0.242248, 0.242189, 0.242189, 0.242189$ (zero change to 6 digits for $10^{-6} \to 10^{-8}$).

**Direct-Lorentzian low-$T$ stiffness convergence at $n = 10^{16}\ \mathrm{cm}^{-3}$:**
- Momentum grid at $T = 0.20\ \mathrm{K}$ ($n_{\mathrm{ex}} = 45$): $n_k = 240, 340, 440$ give $\rho_{\mathrm{lad}}/\rho_{\mathrm{dia}} = 0.80537, 0.80550, 0.80554$ ($0.02\%$ shift).
- Frequency panel density at $T = 0.15\ \mathrm{K}$ ($n_k = 240$, full Nambu–Gor'kov): $n_{\mathrm{ex}} = 45, 75, 110$ ($N_\omega = 914, 1499, 2165$) give $\rho_{\mathrm{lad}}/\rho_{\mathrm{dia}} = 0.80859, 0.80934, 0.80974$ ($0.05\%$ shift from $75 \to 110$, extrapolating to $0.8101$).

### 4.5 Fluctuation Reduction, $T_c(n)$, and $T_c(n)/T_F^*(n)$

Combining the directly computed low-$T$ conserving mean-field phase stiffness $\rho_s^{\mathrm{MF}}(T,n)$, the internal pair size $\xi_{\mathrm{pair}}(T,n)$, and the converged low-$T$ two-body bipolaron mass $m_B$ clarifies the phase diagram of the ultradilute pair fluid ($n \le 3\times 10^{16}\ \mathrm{cm}^{-3}$):

1. **Thermal quasiparticle depletion vs phase fluctuations**: At $n = 10^{16}\ \mathrm{cm}^{-3}$, the gap $\Delta_0(0.15\ \mathrm{K}) \approx 1.28\text{–}1.30\ \mathrm{K}$ far exceeds the phase-coherence scale ($0.11\text{–}0.17\ \mathrm{K}$), so for $T \le 0.20\ \mathrm{K}$ quasiparticle depletion of $\rho_s^{\mathrm{MF}}$ is $<0.2\%$; global coherence is governed by **thermal phase fluctuations** and finite-$Q$ pair motion.
2. **Comparison of 3D phase-coherence estimates at $n = 10^{16}\ \mathrm{cm}^{-3}$** ($T_F = 0.9353\ \mathrm{K}$, $T_F^* = E_F/Z_{k_F} = 0.4845\ \mathrm{K}$, $T_F^{\mathrm{qp}} \equiv E_F m^*/m_p^* = 0.759\ \mathrm{K}$, $T_{\mathrm{pair}}^{GV} = 0.7870\ \mathrm{K}$):
   - **3D XY lattice estimate with inter-pair spacing cutoff $a = d_B = 58.48\ \mathrm{nm}$** (using directly computed $\rho_s^{\mathrm{MF}}(0.15\ \mathrm{K})/\rho_{\mathrm{dia}} = 0.8093\text{–}0.8097$): **$T_\theta^{\mathrm{XY}}(d_B) = 0.110\ \mathrm{K}$** (**$0.227\,T_F^*$**, $0.117\,T_F$, $0.145\,T_F^{\mathrm{qp}}$, $0.140\,T_{\mathrm{pair}}$). Note that the cubic XY prefactor $2.2018$ is $0.665\times$ the continuum ideal-BEC prefactor $3.3125$.
   - **Continuum dilute ideal 3D bipolaron BEC estimate**, $T_{\mathrm{BEC}} = 0.218035\,T_F\,(2m^*/m_B)$: bare $m_B=2m^*$ gives $0.2039\ \mathrm{K}$ ($0.421\,T_F^*$, $0.218\,T_F$). Using our converged low-$T$ bipolaron mass $m_B/(2m^*) = 1.224\text{–}1.240$ ($T = 0.16\ \mathrm{K}$ to $T = 0$, consistent with $\rho_{\mathrm{dia}}/\rho_s^{\mathrm{MF}}(0.15\ \mathrm{K}) = 1.235\text{–}1.236$) gives **$T_{\mathrm{BEC}}(m_B) = 0.165\text{–}0.167\ \mathrm{K}$** (**$0.340\text{–}0.344\,T_F^*$**, **$0.176\text{–}0.178\,T_F$**, **$0.217\text{–}0.220\,T_F^{\mathrm{qp}}$**; or $0.168\text{–}0.170\ \mathrm{K} = 0.347\text{–}0.350\,T_F^*$ at $T = 0.20\ \mathrm{K}$ where $\sim 2\%$ thermal Pauli blocking remains).
   - **Why the pair-size XY cutoff $a = \sqrt{\pi}\xi_{\mathrm{pair}}$ does not apply to compact pairs ($\sqrt{\pi}\xi_{\mathrm{pair}} < d_B$)**: Evaluating the naive BCS Emery–Kivelson formula with the internal pair RMS radius $a = \sqrt{\pi}\xi_{\mathrm{pair}} \approx 23.6\ \mathrm{nm}$ at $n = 10^{16}\ \mathrm{cm}^{-3}$ gives $2.2018\,\rho_s^{\mathrm{MF}}\sqrt{\pi}\xi_{\mathrm{pair}} = 0.044\ \mathrm{K}$ ($0.091\,T_F^*$). However, across the BCS–BEC crossover, the internal (intra-pair) radius $\xi_{\mathrm{pair}}$ decouples from the macroscopic condensate healing / phase-coherence length $\xi_{\mathrm{phase}}$ (Pistolesi & Strinati, *Phys. Rev. B* **49**, 6356 (1994) and **53**, 15168 (1996); Palestini & Strinati, *Phys. Rev. B* **89**, 224508 (2014)): in the overlapping-pair BCS limit ($\sqrt{\pi}\xi_{\mathrm{pair}} > d_B$, reached here near $n \sim 10^{18}\ \mathrm{cm}^{-3}$ where $\sqrt{\pi}\xi_{\mathrm{pair}} = 15.0\ \mathrm{nm} > d_B = 12.6\ \mathrm{nm}$), $\xi_{\mathrm{phase}} \sim \xi_{\mathrm{pair}}$ sets the vortex-core cutoff; in the compact-pair BEC regime ($\sqrt{\pi}\xi_{\mathrm{pair}} < d_B$, all $n \lesssim 3\times 10^{16}\ \mathrm{cm}^{-3}$), $\xi_{\mathrm{pair}}$ shrinks to the microscopic two-body molecular size while $\xi_{\mathrm{phase}} \gtrsim d_B$. Using $a = \sqrt{\pi}\xi_{\mathrm{pair}} < d_B$ in a coarse-grained 3D XY lattice is unphysical for three concrete reasons:
     1. *Degree-of-freedom overcounting*: at $n = 10^{16}\ \mathrm{cm}^{-3}$, a cubic cell of side $a = 23.6\ \mathrm{nm}$ contains only $(a/d_B)^3 \approx 0.065$ pairs, assigning $\sim 15$ independent XY phase variables per composite boson at wavelengths shorter than the inter-boson spacing where no continuum phase field exists.
     2. *Wrong point-boson ($\xi_{\mathrm{pair}} \to 0$) limit*: for point-like composite bosons at fixed $n_B$ and $m_B$, $2.2018\,\rho_s \sqrt{\pi}\xi_{\mathrm{pair}} \to 0$, contradicting the finite condensation temperature $T_{\mathrm{BEC}} = 3.3125\,\rho_s d_B$.
     3. *Wrong dilute density scaling*: because $\xi_{\mathrm{pair}}$ saturates to the two-body bipolaron radius ($17.1\ \mathrm{nm}$) as $n \to 0$, $2.2018\,\rho_s \sqrt{\pi}\xi_{\mathrm{pair}} \propto n^1$ vanishes parametrically faster than $T_{\mathrm{BEC}} \propto n^{2/3}$ and $T_F^* \propto n^{2/3}$ (by $\sqrt{\pi}\xi_{\mathrm{pair}}/d_B \propto n^{1/3}$).
     The physically appropriate 3D XY UV cutoff across the crossover is therefore $a = \max(d_B, \sqrt{\pi}\xi_{\mathrm{pair}})$, which equals $d_B$ throughout the compact-pair regime $n \lesssim 3\times 10^{16}\ \mathrm{cm}^{-3}$ and smoothly crosses over to $\sqrt{\pi}\xi_{\mathrm{pair}}$ in the BCS regime. We therefore exclude the $0.044\ \mathrm{K}$ naive pair-size value from our $T_c$ estimate range.
   - **Estimates, not bounds, and crossover / charged-Bose-gas context**: Neither the 3D XY ($a=d_B$) value nor the ideal 3D BEC value is proven to bound the true $T_c$. Weak repulsive boson interactions actually shift $T_c$ slightly *above* ideal $T_{\mathrm{BEC}}$ ($\Delta T_c / T_{\mathrm{BEC}} \approx +1.3\,a_s n_B^{1/3}$; Arnold & Moore 2001), whereas pair-breaking fluctuations in the crossover reduce $T_c$ below ideal $T_{\mathrm{BEC}}$ (unitary neutral Fermi gas QMC gives $T_c/T_F = 0.152(7)$ vs $0.218$ ideal BEC [Burovski et al. 2006, 2008]; rescaled by $m^*/m_p^* \approx 1/1.232$, this corresponds to $\approx 0.123\,T_F \approx 0.115\ \mathrm{K} \approx 0.24\,T_F^*$, right inside our XY–BEC window). Conversely, strong long-range Coulomb correlations or bipolaron–bipolaron attraction in the charged pair fluid (at dressed $m_B \approx 2.46\,m^*$, $r_{s,B} = 0.62$ and $\omega_{p,B}/T_{\mathrm{BEC}} = 1.07$ at $10^{16}\ \mathrm{cm}^{-3}$, growing to $r_{s,B} = 1.33$ and $\omega_{p,B}/T_{\mathrm{BEC}} = 1.57$ at $10^{15}\ \mathrm{cm}^{-3}$) could in principle depress $T_c$ below the cubic-XY estimate.
   - **Resulting estimate at $n = 10^{16}\ \mathrm{cm}^{-3}$**: **$T_c \approx 0.11\text{–}0.17\ \mathrm{K}$** (**$T_c/T_F^* \approx 0.22\text{–}0.35$**, **$T_c/T_F \approx 0.12\text{–}0.18$**, **$T_c/T_F^{\mathrm{qp}} \approx 0.14\text{–}0.22$**), suppressing global phase coherence by **$4.7\times\text{–}7.2\times$** (roughly **$5\times\text{–}7\times$**) below $T_{\mathrm{pair}} = 0.787\ \mathrm{K}$.
3. **Density scaling across $n = 10^{15}\text{–}3\times 10^{16}\ \mathrm{cm}^{-3}$**: Both the directly computed 3D XY ($a=d_B$) estimate and the ideal bipolaron BEC estimate scale as **$n^{2/3}$** — tracking **$T_F^*(n) \propto n^{2/3}$** — yielding a nearly flat plateau **`T_c(n)/T_F*(n) ≈ 0.22–0.35`** ($0.220\text{–}0.227\,T_F^*$ for 3D XY and $0.340\text{–}0.344\,T_F^*$ for ideal bipolaron BEC across $10^{15}\text{–}3\times 10^{16}\ \mathrm{cm}^{-3}$):
   - $n = 3\times 10^{16}\ \mathrm{cm}^{-3}$: $T_c \approx 0.23\text{–}0.35\ \mathrm{K}$ ($0.23\text{–}0.34\,T_F^*$), $3.3\times\text{–}5.1\times$ below $T_{\mathrm{pair}} = 1.161\ \mathrm{K}$.
   - $n = 10^{16}\ \mathrm{cm}^{-3}$: $T_c \approx 0.11\text{–}0.17\ \mathrm{K}$ ($0.23\text{–}0.34\,T_F^*$), $4.7\times\text{–}7.2\times$ below $T_{\mathrm{pair}} = 0.787\ \mathrm{K}$.
   - $n = 3\times 10^{15}\ \mathrm{cm}^{-3}$: $T_c \approx 0.049\text{–}0.075\ \mathrm{K}$ ($0.22\text{–}0.34\,T_F^*$), $7\times\text{–}11\times$ below $T_{\mathrm{pair}} = 0.528\ \mathrm{K}$.
   - $n = 10^{15}\ \mathrm{cm}^{-3}$: $T_c \approx 0.023\text{–}0.036\ \mathrm{K}$ ($0.22\text{–}0.34\,T_F^*$), $11\times\text{–}16\times$ below $T_{\mathrm{pair}} = 0.379\ \mathrm{K}$.
   Thus the preformed-pair window $T_{\mathrm{pair}}(n)/T_c(n)$ widens rapidly toward lower density, diverging as $n \to 0$ toward the finite $T = 0$ two-body bipolaron binding scale ($E_b = 1.295\text{–}1.296\ \mathrm{K}$). Conversely, by $n = 10^{18}\ \mathrm{cm}^{-3}$, $\sqrt{\pi}\xi_{\mathrm{pair}} = 15.0\ \mathrm{nm} > d_B = 12.6\ \mathrm{nm}$ and $T_F^* = 10.4\ \mathrm{K} > T_{\mathrm{pair}} = 3.93\ \mathrm{K}$ (weak-coupling BCS regime, where phase fluctuations are minor and $T_c \approx T_{\mathrm{pair}}$).

---

## 5. Scope, Limitations, and Reproduction

### 5.1 Honest Scope & Weakest Step

1. **Vertex-free $GV$ ($n\to 0$ $\mathrm{scGW}$) approximation**: All calculations neglect crossed-phonon / vertex corrections in the normal self-energy, pairing kernel, and bipolaron mass/interactions. At total $\sum_j\alpha_j = 3.02$ (intermediate Fröhlich coupling), multi-phonon vertex corrections can renormalize $E_b$, $m_B$, and $T_{\mathrm{pair}}$ noticeably.
2. **Electronic screening $\Pi(q,i\nu)$**: Our finite-$\Delta$ Nambu–Gor'kov and stiffness calculations use the pure-lattice $GV$ interaction (no carrier RPA screening $\Pi$). Comparison to `arXiv:2607.18757` `efstar_line.csv` / `z_scan.csv` shows that at $n = 10^{16}\ \mathrm{cm}^{-3}$, $GV$ and $\mathrm{scGW}$ agree to $0.48\%$ in $T_{\mathrm{pair}}$ ($0.7870$ vs $0.7908\ \mathrm{K}$) and $2.35\%$ in $Z_{k_F}$ ($1.9305$ vs $1.8862$). For $n \ge 10^{17}\ \mathrm{cm}^{-3}$, carrier screening suppresses $T_{\mathrm{pair}}$ relative to $GV$.
3. **Thermal fluctuation mapping (weakest step)**: Mapping the conserving mean-field stiffness $\rho_s^{\mathrm{MF}}(T)$ and converged two-body bipolaron mass $m_B$ to a continuum 3D coherence temperature $T_c(n)$ relies on comparing 3D XY ($a=d_B$) and ideal-BEC / crossover estimates rather than a non-perturbative finite-$Q$ diagrammatic Monte Carlo or conserving $T$-matrix solution of the retarded long-range Coulomb–phonon pair fluid (where charged-boson plasma screening at dressed $r_{s,B} \approx 0.62\text{–}1.33$ and $\omega_{p,B}/T_{\mathrm{BEC}} \approx 1.07\text{–}1.57$ enters across $10^{15}\text{–}10^{16}\ \mathrm{cm}^{-3}$).
4. **Frozen normal-state $\Sigma_N$ in density scans**: Verified directly against full self-consistent Nambu–Gor'kov at $n = 10^{16}\ \mathrm{cm}^{-3}$ across $T = 0.74, 0.70, 0.60, 0.35, 0.20, 0.15\ \mathrm{K}$: agreement in $\rho_s^{\mathrm{MF}}$ is within $1.7\%$ near $T_{\mathrm{pair}}$ and $<0.01\%$ at $T = 0.15\ \mathrm{K}$.

### 5.2 Exact Reproduction Commands

All scripts run cleanly on **1 CPU core** (`< 1 GB` RAM) directly from inside this folder:
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -u run_suite_1.py
python3 -u run_finish.py
python3 -u run_revision.py
python3 -u run_revision.py --part checks
```
Key data files in this folder: `n1e16_T_scan.csv`, `lowT_stiffness.csv`, `density_summary.csv`, `extra_density_rows.csv`, `bipolaron_runs.csv`, `bipolaron_nk_conv.csv`, `bipolaron_2d_conv.csv`, `conv_nk.csv`, `conv_lam.csv`, `conv_tol.csv`, `checks_and_ref.json`, `finish_suite.json`, `revision_suite.json`, `revision_checks.json`.
