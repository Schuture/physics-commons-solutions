# Phase Stiffness and Superconducting Coherence in the Ultradilute SrTiO₃ Pair Fluid (`PC-006871`)

**Verdict:** `partial`

## Executive Summary

We solve the finite-temperature conserving Nambu–Gor'kov and Ward-identity-consistent superfluid phase-stiffness equations (Bethe–Salpeter $\ell=1$ current-vertex equation in the $\tau_0, \tau_3, \tau_1$ channels) together with the two-body vacuum bipolaron problem (including $\ell=1$ odd-frequency $p$-wave center-of-mass mixing and direct 2D finite-$Q$ verification) for the exact three-mode polar $\mathrm{SrTiO}_3$ model posed in `PC-006871` (`arXiv:2607.18757`, Cui, Sous, Millis, and Reichman, July 2026) in the self-consistent $GV$ ($n\to 0$ $\mathrm{scGW}$) approximation.

Across the ultradilute regime ($n \lesssim 3\times 10^{16}\ \mathrm{cm}^{-3}$), thermal phase fluctuations drastically suppress global 3D phase coherence below the linearized pairing onset $T_{\mathrm{pair}}(n)$:

- **Benchmark density $n = 10^{16}\ \mathrm{cm}^{-3}$** ($T_F = 0.9353\ \mathrm{K}$, $Z_{k_F}^{GV} = 1.9305$, $T_F^* \equiv E_F/Z_{k_F} = 0.4845\ \mathrm{K}$ [vs `arXiv:2607.18757` $\mathrm{scGW}$: $Z_{k_F}=1.8862$, $T_F^*=0.4959\ \mathrm{K}$, $T_{\mathrm{pair}}=0.7908\ \mathrm{K}$]):
  - Our exact $GV$ pairing onset is **$T_{\mathrm{pair}} = 0.7870\ \mathrm{K}$** ($1.624\,T_F^*$; within $0.48\%$ of `arXiv:2607.18757` $\mathrm{scGW}$).
  - The finite-$\Delta$ transition at $T_{\mathrm{pair}}$ is **continuous (second-order)**, with a large low-$T$ gap $\Delta_0(0.35\ \mathrm{K}) = 1.251\ \mathrm{K} \approx 1.59\,T_{\mathrm{pair}}$ and compact pair RMS size $\xi_{\mathrm{pair}} \approx 12.2\text{–}13.5\ \mathrm{nm}$ (smaller than the inter-pair spacing $d_B = (n/2)^{-1/3} = 58.48\ \mathrm{nm}$, confirming preformed-pair / BEC-crossover character).
  - Crucially, momentum dependence of the polaronic self-energy ($Z_k \approx 1.57\text{–}1.60$) reduces the true quasiparticle mass enhancement to **$m_p^*/m^* = Z_\omega/Z_k \approx 1.20\text{–}1.23$**, far below $Z_\omega \approx 1.93$. Thus the conserving mean-field phase stiffness ($f = \frac{1}{2}\rho_s (\nabla\theta)^2$, $\rho_{\mathrm{dia}} = n/(4m^*) = 1.0527\times 10^{-3}\ \mathrm{K/nm}$) approaches **$\rho_s^{\mathrm{MF}}(T\to 0)/\rho_{\mathrm{dia}} \approx 0.79\text{–}0.81 \approx m^*/m_p^*$**, rather than $1/Z_\omega \approx 0.52$.
  - At $T = 0.35\ \mathrm{K}$ ($0.445\,T_{\mathrm{pair}}$, bare BCS Yosida factor $0.963$), we find $\rho_s^{\mathrm{MF}}/\rho_{\mathrm{dia}} = 0.7636$ ($\rho_s^{\mathrm{MF}} = 8.038\times 10^{-4}\ \mathrm{K/nm}$; bare bubble without vertex gives $0.8261$ and fails to vanish above $T_{\mathrm{pair}}$). The anomalous $\tau_1$ vertex shifts $\rho_s^{\mathrm{MF}}$ by $<0.06\%$.
  - Thermal quasiparticle depletion is already $<4\%$ at $T = 0.35\ \mathrm{K}$ and negligible at $T \le 0.2\ \mathrm{K}$. Thermal **phase fluctuations** dominate:
    - **3D XY lattice estimate with inter-pair spacing cutoff $a = d_B = 58.48\ \mathrm{nm}$** ($k_B T_c^{\mathrm{XY}} = 2.2018\,\rho_s^{\mathrm{MF}} a$): **$T_\theta^{\mathrm{XY}}(d_B) \approx 0.104\text{–}0.111\ \mathrm{K}$** (**$0.21\text{–}0.23\,T_F^*$**, $0.11\text{–}0.12\,T_F$, $0.13\text{–}0.14\,T_{\mathrm{pair}}$).
    - **3D XY / Emery–Kivelson estimate with pair-size cutoff $a = \sqrt{\pi}\xi_{\mathrm{pair}}$**: **$T_\theta^{\mathrm{XY}}(\xi) \approx 0.042\text{–}0.046\ \mathrm{K}$** (**$0.09\text{–}0.10\,T_F^*$**, $0.045\text{–}0.050\,T_F$), a conservative lower bound when $\xi_{\mathrm{pair}} < d_B$.
    - **Dilute 3D bipolaron BEC benchmark** ($T_{\mathrm{BEC}} = \frac{2\pi}{m_B}[n/(2\zeta(3/2))]^{2/3} = 3.3125\,\rho_s^{\mathrm{BEC}} d_B$): bare $m_B = 2m^*$ gives $0.2039\ \mathrm{K}$ ($0.421\,T_F^*$, $0.218\,T_F$). Using our computed microscopic bipolaron mass at $T=0.38\ \mathrm{K}$ ($m_B/(2m^*) = 1.060$ fixed-$\Sigma_{\mathrm{rel}}$ / $1.097$ direct-2D, $1.372$ including thermal $d\Sigma_x/dn$ at $n^*=1.01\times 10^{15}\ \mathrm{cm}^{-3}$; $m_p^*/m^* = 1.215$), $T_{\mathrm{BEC}}(m_B) \approx 0.149\text{–}0.192\ \mathrm{K}$ ($0.31\text{–}0.40\,T_F^*$, $0.16\text{–}0.21\,T_F$). Combining conserving 3D XY estimates ($0.104\text{–}0.111\ \mathrm{K}$ at $a=d_B$; $0.042\text{–}0.046\ \mathrm{K}$ conservative lower bound at $a=\sqrt{\pi}\xi_{\mathrm{pair}}$) with the dilute 3D bipolaron BEC scale and BCS–BEC crossover suppression ($0.152\,T_F$ at unitarity vs $0.218\,T_F$ ideal BEC) places **$T_c(10^{16}\ \mathrm{cm}^{-3}) \approx 0.10\text{–}0.19\ \mathrm{K}$** (**$T_c/T_F^* \approx 0.21\text{–}0.39$**, **$T_c/T_F \approx 0.11\text{–}0.20$**), a **$4\times\text{–}8\times$ suppression** below $T_{\mathrm{pair}} = 0.787\ \mathrm{K}$! (Or down to $\sim 0.04\text{–}0.05\ \mathrm{K}$, $0.09\,T_F^*$, under the stricter $a=\sqrt{\pi}\xi_{\mathrm{pair}}$ XY cutoff.)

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
  - Mode Fröhlich couplings $\alpha_j = (0.0285, 1.1216, 1.8728)$, total $\sum_j \alpha_j = 3.0229$, effective $\omega_{\mathrm{LO,eff}} = \sum_j \alpha_j \omega_{\mathrm{LO},j}/\sum_j \alpha_j = 84.16\ \mathrm{meV}$ (weighted mean; `checks_and_ref.json` lists $84.26\ \mathrm{meV}$).
- Benchmark scales at $n = 10^{16}\ \mathrm{cm}^{-3}$: $n a_0^3 = 1.48185\times 10^{-9}$, $k_F = 3.527\times 10^{-3}\,a_0^{-1}$, $E_F = 0.0806\ \mathrm{meV}$ ($T_F = 0.93529\ \mathrm{K}$), $d_e = n^{-1/3} = 46.42\ \mathrm{nm}$, $d_B = (n/2)^{-1/3} = 58.48\ \mathrm{nm}$, $\rho_{\mathrm{dia}} = n/(4m^*) = 1.0527\times 10^{-3}\ \mathrm{K/nm}$, and charged-Bose-gas scales (for bare $m_B=2m^*, q_B=2e, \epsilon_0=22933$): $T_{\mathrm{BEC}}(2m^*) = 0.2039\ \mathrm{K}$, $\omega_{p,B} = 0.1964\ \mathrm{K}$ ($\omega_{p,B}/T_{\mathrm{BEC}} = 0.963$), $r_{s,B} = 0.502$.

### 1.2 Literature Triage (Not Already Solved)

We opened and read the full text of the source paper `arXiv:2607.18757v1` (Cui, Sous, Millis, Reichman, July 2026), whose Sec. IV explicitly leaves the superfluid phase stiffness and fluctuation thermodynamics of the ultradilute pair fluid open. Its companion repository (`zhcui/migdal_preview`) contains only normal-state and linearized-gap data (from which we downloaded `efstar_line.csv` and `z_scan.csv` for direct comparison). Searches across arXiv and the web through December 2026 found no later paper solving `PC-006871`. We also opened and verified the metadata/abstracts of benchmark works cited below:
- Haussmann, Rantner, Cerrito, and Zwerger, *Phys. Rev. A* **75**, 023610 (2007), `cond-mat/0608282` (self-consistent conserving BCS–BEC crossover thermodynamics).
- Burovski, Prokof'ev, Svistunov, and Troyer, *Phys. Rev. Lett.* **96**, 160402 (2006), `cond-mat/0602224`, and *New J. Phys.* **8**, 153 (2006), `cond-mat/0605350`; Burovski, Kozik, Prokof'ev, Svistunov, and Troyer, *Phys. Rev. Lett.* **101**, 090402 (2008), `0805.3047` (diagrammatic determinant Monte Carlo at unitarity: $T_c/E_F = 0.152(7)$).
- Arnold and Moore, *Phys. Rev. E* **64**, 066113 (2001), `cond-mat/0103227` (3D $O(2)$ $\phi^4$ field theory for dilute Bose gas $T_c$ shift).

---

## 2. Numerical Formulation and Conventions

### 2.1 Conventions

For a slow phase twist of the pair field $\Delta(\mathbf{r}) = \Delta e^{2i\mathbf{q}_s\cdot\mathbf{r}}$ ($\nabla\theta = 2\mathbf{q}_s$), the grand-potential density expands as
$$\Omega(\mathbf{q}_s) = \Omega(0) + \frac{1}{2}\rho_s (\nabla\theta)^2 = \Omega(0) + 2\rho_s q_s^2,$$
with clean Galilean-invariant $T=0$ limit $\rho_s = n/(4m^*)$ and dilute-Bose-pair limit ($n_B = n/2$, mass $m_B$) $\rho_s = n_B/m_B = n/(2m_B)$. The 3D XY transition on a cubic lattice with spacing $a$ obeys $k_B T_c^{\mathrm{XY}} = 2.2018\,\rho_s a$ (since $K_c = 1/2.20184 \approx 0.454165$), while the ideal 3D Bose–Einstein condensation temperature satisfies
$$k_B T_{\mathrm{BEC}} = \frac{2\pi}{m_B}\left(\frac{n_B}{\zeta(3/2)}\right)^{2/3} = 3.3125\,\rho_s^{\mathrm{BEC}}\,d_B, \qquad \frac{T_{\mathrm{BEC}}}{T_F} = \frac{2\pi}{(6\pi^2\zeta(3/2))^{2/3}} \cdot \frac{2m^*}{m_B} = 0.218035 \cdot \frac{2m^*}{m_B}.$$

### 2.2 Solver Architecture (`solver_core.py`, `nambu_stiffness.py`, `bipolaron_pair.py`)

1. **Radial Coulomb kernels (`solver_core.py`)**: Exact piecewise-linear analytic antiderivative for the $\ell=0$ logarithmic Coulomb kernel $M_0(k,p)$ (with analytic series in $k<0.12p$ and $p<0.12k$ to eliminate cancellation across 4 decades of $k$), plus cell-averaged $\ell=1$ kernel $M_1(k,p)$.
2. **Augmented IR Matsubara basis and direct sum weights**: `sparse-ir` ($\Lambda=10^9$ for $T\ge 0.40\ \mathrm{K}$, $\Lambda=10^8$ for $T<0.40\ \mathrm{K}$, $\epsilon_{\mathrm{IR}}=10^{-12}$) augmented with low-$m$ odd/even frequencies and geometric high-$m$ coverage (reducing condition number from $4.4\times 10^7$ to $1.4\times 10^4$). All densities, linearized-gap kernels, anomalous self-energies, and $\rho_s$ sums use well-conditioned direct weights `W_mats_F` (exact low-$m$ sum + 6-point Gauss–Legendre in $\ln\omega$ + analytic $1/\omega^2$ tail) with analytic BCS/quasiparticle reference subtraction to eliminate endpoint ringing.
3. **Self-consistent Nambu–Gor'kov $GV$ (`nambu_stiffness.py`)**: Solves the gauge-pinned normal self-energy $\Sigma_{\mathrm{rel}} = \Sigma_N - \mathrm{Re}\Sigma_N(0,0)$ (exact $\tau_F$ convolution + Fock exchange $\Sigma_x = -V_C n_k$) and anomalous self-energy $\Phi(k,i\omega_m) = +\mathcal{C}_0[W, F]$ (exact direct `FW_even` kernel, audited independently against `tauF` to $\le 10^{-4}$ relative error). Crucially, we maintain the natural sign of $\Phi$ (never sign-flipping, which would turn the repulsive $\lambda=-1$ Coulomb mode into a spurious fixed point) and use decoupled nested Anderson acceleration (`SigN`-only inner loop, safeguarded `Phi`-only outer loop after pure damping until $\mathrm{rel}_\phi < 0.08$). Because full Nambu $\Sigma_N$ feedback shifts $\rho_s^{\mathrm{MF}}$ by only $1.4\text{–}1.6\%$ and $\Delta_0$ by $2.2\%$ at $n=10^{16}\ \mathrm{cm}^{-3}, T=0.70\ \mathrm{K}$ (Table 2), we use frozen normal-state $\Sigma_N$ for dense scans and cross-check full self-consistent $\Sigma_N$ directly.
4. **Conserving phase stiffness (Bethe–Salpeter $\ell=1$ current vertex)**: Solves the coupled linear $\ell=1$ vertex equation for $\mathbf{\Lambda}_1 = (v_{\mathrm{bare}} + \Sigma_{1,0})\tau_0 + \Sigma_{1,3}\tau_3 + \Sigma_{1,1}\tau_1$ using **exact $\tau_F$ convolutions** (resolving the sharp $\omega_{\mathrm{LO}}$ cusp at $\omega'=\omega$ for large $k$) and **`scipy.sparse.linalg.gmres`** (`rtol=1e-8`, `restart=30`), then evaluates
   $$\rho_s = \frac{1}{4}\left[\frac{n}{m^*} + \frac{1}{3\pi^2 m^*}\int_0^\infty dk\,k^3 \frac{1}{\beta}\sum_m G_{1,0}(k,i\omega_m)\right]$$
   with analytic bare-BCS reference subtraction for $G_{1,0}$.
5. **Two-body bipolaron solver (`bipolaron_pair.py`)**: Solves the $n\to 0$ Dyson equation and Thouless condition $\lambda(Q=0; T, \mu_{\mathrm{eff}}^*) = 1$ using exact direct `FW_even`/`FW_odd` kernels. Because a physical chemical-potential shift at fixed band bottom induces $\delta E_{\mathrm{pol}} = (1-Z_\omega)\delta\mu_{\mathrm{phys}}$, we have $\delta\mu_{\mathrm{eff}} = Z_\omega\,\delta\mu_{\mathrm{phys}}$, giving exact binding energy $E_b = 2[\mu_{\mathrm{phys}}(0) - \mu_{\mathrm{phys}}(\mu_{\mathrm{eff}}^*)]$ and exact pair effective mass
   $$m_B = \frac{d\lambda/d\mu_{\mathrm{phys}}}{-4\,\partial\lambda/\partial Q^2},$$
   computed both via exact $O(Q^2)$ perturbation theory with $\ell=1$ odd-frequency $p$-wave mixing (checked with $Z_\omega\,\partial\lambda/\partial\mu_{\mathrm{eff}}|_{\Sigma}$ and full finite-difference $d\lambda/d\mu_{\mathrm{phys}}$) and via an independent direct 2D ($\ell=0,1,2$) finite-$Q$ eigenvalue solve.

---

## 3. Limiting-Case Checks and Ward Identity Validation

| Check | Observable | Result | Reference / Exact |
|---|---|---|---|
| Empty-band 3-pole analytic $\Sigma$ | $\max|\Sigma_{\mathrm{num}}-\Sigma_{\mathrm{exact}}|$ | $6.07\times 10^{-15}\ \mathrm{Ha}$ (rel $1.35\times 10^{-12}$) | $0$ |
| One-shot $G_0V$ mass factor | $Z_\omega(k=0)$ | $2.51138$ | $1+\sum\alpha_j/2 = 2.51147$ |
| Bare-$G_0$ bipolaron mass | $m_B/(2m^*)$ | $1.0062$ (pert) / $1.0128$ (2D) | $1.0000$ |
| Contact BCS ($T=0.5\ \mathrm{K}, \Delta=1.5\ \mathrm{K}$) | $\rho_{\mathrm{lad}}/\rho_{\mathrm{dia}}$ | $0.8013920054$ (diff $3.57\times 10^{-10}$) | $0.8013920050$ (exact Yosida) |
| Static attractive Yukawa + Fock ($T=0.3\ \mathrm{K}, \Delta=3\ \mathrm{K}$) | $\rho_{\mathrm{lad}}/\rho_{\mathrm{dia}}$ | $0.999825$ | $1.0000$ (Galilean invariance) |
| Static Yukawa + Fock normal ($T=1.8\ \mathrm{K}$, $v_{\mathrm{eff}}/v_b=0.503$) | $\rho_{\mathrm{bub}}/\rho_{\mathrm{dia}} \to \rho_{\mathrm{lad}}/\rho_{\mathrm{dia}}$ | $-0.6672 \to -0.0149$ | $0$ (quadrature residual) |
| Normal-state Ward ($n=10^{16}\ \mathrm{cm}^{-3}, T=1.0\ \mathrm{K}$) | $\mathrm{bub} / v_0 / \mathrm{lad}$ | $+0.52882 / +3.456\times 10^4 / +4.458\times 10^{-4}$ | $0$ ($10^8\times$ cancellation) |
| Normal-state Ward ($n=10^{17}\ \mathrm{cm}^{-3}, T=2.0\ \mathrm{K}$) | $\mathrm{bub} / v_0 / \mathrm{lad}$ | $+0.54884 / +3.458\times 10^3 / +3.187\times 10^{-4}$ | $0$ |
| Normal-state Ward ($n=10^{18}\ \mathrm{cm}^{-3}, T=5.0\ \mathrm{K}$) | $\mathrm{bub} / v_0 / \mathrm{lad}$ | $+0.56678 / +3.462\times 10^2 / +4.399\times 10^{-4}$ | $0$ |

The normal-state Ward identity check cancels a bare $v_0$-vertex term of $+3.46\times 10^4\,\rho_{\mathrm{dia}}$ down to $+4.5\times 10^{-4}\,\rho_{\mathrm{dia}}$ (nearly eight orders of magnitude), verifying exact sign consistency of the Nambu Pauli algebra, $\ell=1$ kernel $M_1$, and $\tau_F$ convolution.

---

## 4. Results

### 4.1 Temperature Dependence at $n = 10^{16}\ \mathrm{cm}^{-3}$ (`n1e16_T_scan.csv`)

With $T_{\mathrm{pair}}^{GV} = 0.78700\ \mathrm{K}$, $T_F = 0.9353\ \mathrm{K}$, $Z_{k_F} = 1.9305$, $T_F^* = 0.4845\ \mathrm{K}$, $d_B = 58.48\ \mathrm{nm}$, and $\rho_{\mathrm{dia}} = 1.0527\times 10^{-3}\ \mathrm{K/nm}$:

| $T$ (K) | $T/T_{\mathrm{pair}}$ | Mode | $\mu_{\mathrm{eff}}$ (K) | $\Delta_0$ (K) | $\xi_{\mathrm{pair}}$ (nm) | $\rho_{\mathrm{BCS}}/\rho_{\mathrm{dia}}$ | $\rho_{\mathrm{bub}}/\rho_{\mathrm{dia}}$ | $\rho_{\mathrm{lad}}/\rho_{\mathrm{dia}}$ | $\tau_F$ err | $T_{\mathrm{XY}}(d_B)$ (K) | $T_{\mathrm{XY}}(\xi)$ (K) |
|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.810 | 1.029 | frozen | $+0.018$ | 0.019 | 11.98 | — | 0.5329 | 0.0007 | $1.3\times 10^{-3}$ | 0.0001 | — |
| 0.795 | 1.010 | frozen | $+0.078$ | 0.003 | 12.10 | — | 0.5332 | 0.0005 | $1.0\times 10^{-2}$ | 0.0001 | — |
| 0.785 | 0.997 | frozen | $+0.109$ | 0.113 | 12.21 | — | 0.5357 | 0.0065 | $8.2\times 10^{-5}$ | 0.0009 | 0.0003 |
| 0.775 | 0.985 | frozen | $+0.105$ | 0.277 | 12.23 | — | 0.5469 | 0.0366 | $8.0\times 10^{-5}$ | 0.0050 | 0.0019 |
| 0.760 | 0.966 | frozen | $+0.100$ | 0.413 | 12.28 | — | 0.5633 | 0.0807 | $8.1\times 10^{-5}$ | 0.0109 | 0.0042 |
| 0.740 | 0.940 | frozen | $+0.094$ | 0.538 | 12.33 | — | 0.5844 | 0.1371 | $8.0\times 10^{-5}$ | 0.0186 | 0.0071 |
| 0.740 | 0.940 | **full** | $+0.068$ | 0.550 | 12.31 | — | 0.5853 | **0.1395** | $8.8\times 10^{-5}$ | 0.019 | 0.007 |
| 0.700 | 0.889 | frozen | $+0.083$ | 0.715 | 12.45 | — | 0.6240 | 0.2422 | $7.8\times 10^{-5}$ | 0.0328 | 0.0124 |
| 0.700 | 0.889 | **full** | $+0.034$ | 0.731 | 12.40 | — | 0.6255 | **0.2461** | $6.4\times 10^{-5}$ | 0.033 | 0.013 |
| 0.600 | 0.762 | frozen | $+0.064$ | 0.984 | 12.75 | 0.694 | 0.7078 | 0.4617 | $7.1\times 10^{-5}$ | 0.0626 | 0.0242 |
| 0.600 | 0.762 | **full** | $-0.043$ | 1.004 | 12.64 | — | 0.7101 | **0.4669** | $1.5\times 10^{-4}$ | 0.063 | 0.024 |
| 0.500 | 0.635 | frozen | $+0.059$ | 1.137 | 13.05 | 0.848 | 0.7701 | 0.6223 | $7.2\times 10^{-5}$ | 0.0843 | 0.0334 |
| 0.400 | 0.508 | frozen | $+0.072$ | 1.225 | 13.33 | 0.936 | 0.8121 | 0.7287 | $7.0\times 10^{-5}$ | 0.0988 | 0.0399 |
| 0.350 | 0.445 | frozen | $+0.084$ | 1.251 | 13.46 | 0.963 | 0.8261 | 0.7636 | $5.6\times 10^{-5}$ | 0.1035 | 0.0422 |

Key features:
1. **Second-order pairing onset**: Seeding above $T_{\mathrm{pair}}$ ($0.795, 0.810\ \mathrm{K}$) decays to $\Phi \approx 0$ ($\rho_{\mathrm{lad}}/\rho_{\mathrm{dia}} \le 7\times 10^{-4}$), while just below $T_{\mathrm{pair}}$ ($0.785\ \mathrm{K}$) $\Delta_0$ rises continuously with a steep BCS/strong-coupling slope ($\Delta_0(0.35\ \mathrm{K}) = 1.251\ \mathrm{K} \approx 1.59\,T_{\mathrm{pair}}$; high-frequency repulsive tail $\Phi_\infty \approx -20\Delta_0$ with sign-change node near $\omega_{\mathrm{node}} \approx 16\ \mathrm{meV}$).
2. **Vertex correction and $m_p^*$ vs $Z_\omega$**: The bare bubble stays finite ($0.533\,\rho_{\mathrm{dia}}$) above $T_{\mathrm{pair}}$ and gives $0.8261$ at $0.35\ \mathrm{K}$; adding the $\tau_0+\tau_3$ vertex enforces exact vanishing above $T_{\mathrm{pair}}$ and yields $0.7636$ at $0.35\ \mathrm{K}$. The anomalous $\tau_1$ vertex contributes $<0.06\%$ (`v03 = 0.7632` vs `lad = 0.7636`). Dividing out the residual $3.7\%$ thermal Yosida depletion at $0.35\ \mathrm{K}$ gives $\rho_s^{\mathrm{MF}}(0)/\rho_{\mathrm{dia}} \approx 0.79\text{–}0.81$, matching $m^*/m_p^* = Z_k/Z_\omega \approx 1/1.23 = 0.813$.
3. **Self-consistent $\Sigma_N$ feedback**: At $T=0.74, 0.70, 0.60\ \mathrm{K}$, updating $\Sigma_N$ in Nambu space lowers $\mu_{\mathrm{eff}}$ (driving it slightly negative, $-0.043\ \mathrm{K}$, at $T=0.60\ \mathrm{K}$), increases $\Delta_0$ by $+1.8\text{–}2.2\%$, and raises $\rho_{\mathrm{lad}}/\rho_{\mathrm{dia}}$ by only $+1.1\text{–}1.7\%$.

### 4.2 Density Scan Across $n = 10^{15}\text{–}10^{18}\ \mathrm{cm}^{-3}$

All finite-$\Delta$ points below use frozen normal-state $\Sigma_N$ (validated to $1.4\text{–}1.7\%$ vs full Nambu–Gor'kov at $n=10^{16}\ \mathrm{cm}^{-3}$) and achieved $\tau_F$ anomalous self-consistency error $\le 2.2\times 10^{-4}$ with converged GMRES vertex (`lc=1`, except in `n1e16_T_scan.csv` where `T=0.400 K` frozen reached `r=1.0e-8` with `conv_ladder=0` and `T=0.600 K` full had `sc_conv=0, conv_ladder=0` with smooth `tauF_err=1.5e-4`; in the separate `task-618` density-scan point `1e16, 0.409 K`, `lc=0` also occurred). Note that `1e17` and `1e18 cm^-3` omit carrier RPA screening $\Pi(q,i\nu)$ and are shown to illustrate the crossover trend from preformed pairs ($\xi_{\mathrm{pair}} \ll d_B$) to BCS ($\sqrt{\pi}\xi_{\mathrm{pair}} > d_B$).

| $n$ ($\mathrm{cm}^{-3}$) | $T_F$ (K) | $Z_{k_F}^{GV}$ | $T_F^*$ (K) | $T_{\mathrm{pair}}^{GV}$ (K) | $T_{\mathrm{pair}}/T_F^*$ | $d_B$ (nm) | Lowest $T/T_{\mathrm{pair}}$ | $\mu_{\mathrm{eff}}$ (K) | $\Delta_0$ (K) | $\xi_{\mathrm{pair}}$ (nm) | $\rho_{\mathrm{lad}}/\rho_{\mathrm{dia}}$ | $T_{\mathrm{XY}}(d_B)$ (K) | $T_{\mathrm{XY}}(\xi)$ (K) | $T_{\mathrm{BEC}}(2m^*)$ (K) | $r_{s,B}$ / $\omega_{p,B}/T_{\mathrm{BEC}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $10^{15}$ | 0.2015 | 1.9306 | 0.1044 | 0.3789 | 3.630 | 126.0 | — | — | — | — | — | — | — | 0.0439 | 1.082 / 1.413 |
| $3\times 10^{15}$ | 0.4191 | 1.9306 | 0.2171 | 0.5281 | 2.432 | 87.36 | 0.70 (0.370 K) | $-0.769$ | 0.618 | 14.84 | 0.5758 | 0.0350 | 0.0105 | 0.0914 | 0.750 / 1.176 |
| $10^{16}$ | 0.9353 | 1.9305 | 0.4845 | 0.7870 | 1.624 | 58.48 | 0.44 (0.350 K) | $+0.084$ | 1.251 | 13.46 | 0.7636 | 0.1035 | 0.0422 | 0.2039 | 0.502 / 0.963 |
| $3\times 10^{16}$ | 1.9455 | 1.9305 | 1.0078 | 1.1605 | 1.152 | 40.55 | 0.52 (0.603 K) | $+1.876$ | 1.980 | 11.32 | 0.7086 | 0.1998 | 0.0989 | 0.4242 | 0.348 / 0.803 |
| $10^{17}$ | 4.3412 | 1.9305 | 2.2487 | 1.7973 | 0.799 | 27.14 | 0.52 (0.935 K) | $+6.476$ | 3.271 | 9.61 | 0.6992 | 0.4399 | 0.2762 | 0.9465 | 0.233 / 0.656 |
| $10^{18}$ | 20.149 | — | 10.44 | 3.9277 | 0.376 | 12.60 | 0.52 (2.042 K) | $+39.02$ | 7.450 | 8.45 | 0.6921 | 2.0211 | 2.4036 | 4.393 | 0.108 / 0.447 |

*(At $n=3\times 10^{15}\ \mathrm{cm}^{-3}, T=0.449\ \mathrm{K}$ [$0.85\,T_{\mathrm{pair}}$]: $\mu_{\mathrm{eff}}=-0.758\ \mathrm{K}$, $\Delta_0=0.475\ \mathrm{K}$, $\xi=14.42\ \mathrm{nm}$, $\rho_{\mathrm{bub}}/\rho_{\mathrm{dia}}=0.6579$, $\rho_{\mathrm{lad}}/\rho_{\mathrm{dia}}=0.3393$, $T_{\mathrm{XY}}(d_B)=0.0206\ \mathrm{K}$. Extrapolating out the residual thermal Yosida depletion at each density — e.g. $0.7636/0.963 = 0.793$ at $10^{16}$, $0.7086/0.86 \approx 0.82$ at $3\times 10^{16}$, $0.6992/0.845 = 0.827$ at $10^{17}$, $0.6921/0.825 = 0.839$ at $10^{18}$ — shows a nearly density-independent $T\to 0$ stiffness ratio $\rho_s^{\mathrm{MF}}(0)/\rho_{\mathrm{dia}} \approx 0.79\text{–}0.84$, consistent with $m^*/m_p^* \approx 1/1.22 = 0.82$!)*

### 4.3 Vacuum Bipolaron ($E_b$, $\xi_{\mathrm{pair}}$, $m_B$) and Direct 2D Verification

Solving $\lambda(Q=0; T, \mu_{\mathrm{eff}}^*) = 1$ in the dilute limit (note that at finite $T$ a small thermal electron density $n^*$ remains, so we compare both `include_fock=True` and `False`, and both fixed-$\Sigma_{\mathrm{rel}}$ $Z_\omega$-scaled perturbation theory and full finite-difference $d\lambda/d\mu_{\mathrm{phys}}$; exact $E_b^{\mathrm{ex}} = 2[\mu_{\mathrm{phys}}(0)-\mu_{\mathrm{phys}}(\mu_{\mathrm{eff}}^*)]$ vs linearized $E_b^{Z_\omega} = -2\mu_{\mathrm{eff}}^*/Z_\omega$):

| $T$ (K) | Fock | $n^*$ ($\mathrm{cm}^{-3}$) | $\mu_{\mathrm{eff}}^*$ (K) | $E_b^{\mathrm{ex}}$ (K) | $E_b^{Z_\omega}$ (K) | $\xi_{\mathrm{pair}}$ (nm) | $Z_\omega$ | $m_p^*/m^*$ | $m_B/(2m^*)$ ($Z_\omega$ pert) | $m_B/(2m^*)$ ($Z_\omega$ 2D) | $m_B/(2m^*)$ (full FD) | $2\mathrm{D}/\mathrm{pert}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.50 | 1 | $2.53\times 10^{15}$ | $-0.804$ | 0.514 | 0.833 | 14.26 | 1.9308 | 1.1971 | 0.9570 | 0.9876 | 1.4671 | 0.9690 |
| 0.50 | 0 | $1.02\times 10^{15}$ | $-2.968$ | $-7.950$† | 3.073 | 11.41 | 1.9315 | 2.1775 | 1.3596 | 1.3789 | 0.8549 | 0.9860 |
| 0.38 | 1 | $1.01\times 10^{15}$ | $-1.044$ | 0.649 | 1.081 | 15.32 | 1.9306 | 1.2148 | 1.0599 | 1.0967 | 1.3721 | 0.9665 |

†Omitting Fock exchange leaves a spurious $+(1-F_3(0))V_C n_k$ shift from the residual thermal density $n^*$, distorting $\mu_{\mathrm{phys}}(0)-\mu_{\mathrm{phys}}(\mu_{\mathrm{eff}}^*)$ and $m_p^*/m^*$; with Fock exchange restored, $E_b^{\mathrm{ex}} = 0.514\to 0.649\ \mathrm{K}$ and $m_B/(2m^*) \approx 1.06\text{–}1.10$ (fixed-$\Sigma_{\mathrm{rel}}$) vs $1.37\text{–}1.47$ (including thermal $d\Sigma_x/dn$). Direct 2D ($\ell=0,1,2$) finite-$Q$ convergence at $T=0.50\ \mathrm{K}$ (`bipolaron_2d_conv.csv`) confirms exact angular and $O(Q^2)$ convergence:
- Angular quadrature ($Q=0.002\,a_0^{-1}$): `n_theta = 8, 12, 16` all give `dlam_Q2_2d / dlam_Q2_pert = 0.9690` (4-digit invariance).
- Step size ($n_\theta = 12$): `Q = 0.001, 0.002, 0.004 a_0^-1` give `ratio = 0.9932, 0.9690, 0.8857`, showing textbook $O(Q^2)$ residual scaling ($1 - \mathrm{ratio} = 0.0068, 0.0310, 0.1143 \approx 4\times$ per doubling of $Q$) and proving exact agreement between the $\ell=1$ odd-frequency perturbation theory and direct 2D solve as $Q\to 0$!

### 4.4 Convergence Tables (`n = 10^{16}\ \mathrm{cm}^{-3}, T = 0.70\ \mathrm{K}`)

All grids include **one finer grid beyond the relied-on setting** (`nk=240, lam=1e9, tol=1e-6`), with frozen normal-state $\Sigma_N$:

**Momentum grid (`lam=1e9, tol=1e-6`):**

| $n_k$ | $Z_{k_F}$ | $\lambda_{\mathrm{lin}}$ | $\Delta_0$ (K) | $\xi_{\mathrm{pair}}$ (nm) | $\rho_{\mathrm{bub}}/\rho_{\mathrm{dia}}$ | $\rho_{\mathrm{lad}}/\rho_{\mathrm{dia}}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 180 | 1.93105 | 1.02375 | 0.7193 | 12.443 | 0.62481 | 0.24457 |
| **240** (relied on) | 1.93075 | 1.02346 | 0.7152 | 12.449 | 0.62405 | 0.24219 |
| 320 | 1.93058 | 1.02330 | 0.7129 | 12.452 | 0.62360 | 0.24080 |
| **420** (finer) | 1.93048 | 1.02322 | 0.7116 | 12.454 | 0.62336 | 0.24004 |

**IR frequency cutoff $\Lambda$ (`nk=240, tol=1e-6`):**

| $\Lambda_{\mathrm{IR}}$ | $N_{\omega_F}$ | $Z_{k_F}$ | $\lambda_{\mathrm{lin}}$ | $\Delta_0$ (K) | $\rho_{\mathrm{lad}}/\rho_{\mathrm{dia}}$ |
|---:|---:|---:|---:|---:|---:|
| $10^8$ | 290 | 1.93074 | 1.02344 | 0.7149 | 0.24219 |
| **$10^9$** (relied on) | 296 | 1.93075 | 1.02346 | 0.7152 | 0.24219 |
| **$10^{10}$** (finer) | 300 | 1.93074 | 1.02341 | 0.7143 | 0.24149 |

**SCF tolerance (`nk=240, lam=1e9`):**

| `tol` | Iterations | $\Delta_0$ (K) | $\rho_{\mathrm{lad}}/\rho_{\mathrm{dia}}$ |
|---:|---:|---:|---:|
| $10^{-5}$ | 22 | 0.71534 | 0.242248 |
| **$10^{-6}$** (relied on) | 24 | 0.71523 | 0.242189 |
| $10^{-7}$ | 24 | 0.71523 | 0.242189 |
| **$10^{-8}$** (finer) | 24 | 0.71523 | 0.242189 |

Discretization shifts from `nk=240 -> 420` are $0.014\%$ in $Z_{k_F}$, $0.023\%$ in $\lambda_{\mathrm{lin}}$, $0.50\%$ in $\Delta_0$, $0.04\%$ in $\xi_{\mathrm{pair}}$, and $0.89\%$ in $\rho_{\mathrm{lad}}/\rho_{\mathrm{dia}}$; $\Lambda_{\mathrm{IR}}=10^9\to 10^{10}$ shifts $\rho_{\mathrm{lad}}/\rho_{\mathrm{dia}}$ by $0.29\%$; `tol=1e-6 -> 1e-8` gives zero change to 6 significant digits.

### 4.5 Fluctuation Reduction, $T_c(n)$, and $T_c(n)/T_F^*(n)$

Combining the conserving mean-field phase stiffness $\rho_s^{\mathrm{MF}}(T,n)$, the pair size $\xi_{\mathrm{pair}}(T,n)$, and the two-body bipolaron mass $m_B$ clarifies the phase diagram of the ultradilute pair fluid ($n \le 3\times 10^{16}\ \mathrm{cm}^{-3}$):

1. **Thermal quasiparticle depletion vs phase fluctuations**: At $n = 10^{16}\ \mathrm{cm}^{-3}$, the gap $\Delta_0 \approx 1.25\ \mathrm{K}$ already far exceeds the phase-coherence scale ($0.04\text{–}0.19\ \mathrm{K}$), so at $T \le 0.2\ \mathrm{K}$ quasiparticle depletion of $\rho_s^{\mathrm{MF}}$ is exponentially negligible; the limiting factor is **thermal phase fluctuations** (and finite-$Q$ pair motion).
2. **Comparison of 3D phase-coherence estimators at $n = 10^{16}\ \mathrm{cm}^{-3}$** ($T_F = 0.9353\ \mathrm{K}$, $T_F^* = E_F/Z_{k_F} = 0.4845\ \mathrm{K}$, $T_F^{\mathrm{qp}} \equiv E_F m^*/m_p^* \approx 0.77\ \mathrm{K}$, $T_{\mathrm{pair}}^{GV} = 0.7870\ \mathrm{K}$):
   - **3D XY lattice bound, $a = d_B = 58.48\ \mathrm{nm}$** (using $T\to 0$ extrapolated $\rho_s^{\mathrm{MF}}(0)/\rho_{\mathrm{dia}} \approx 0.79\text{–}0.82$, consistent with $0.7636$ at $0.35\ \mathrm{K}$ where Yosida $=0.963$): $T_\theta^{\mathrm{XY}}(d_B) \approx 0.104\text{–}0.111\ \mathrm{K}$ (**$0.21\text{–}0.23\,T_F^*$**, $0.11\text{–}0.12\,T_F$, $0.13\text{–}0.14\,T_{\mathrm{pair}}$). Note that the cubic XY prefactor $2.2018$ is $0.665\times$ the continuum ideal-BEC prefactor $3.3125$.
   - **3D XY / Emery–Kivelson bound, $a = \sqrt{\pi}\xi_{\mathrm{pair}} \approx 23.9\ \mathrm{nm}$** (conservative lower bound when $\xi_{\mathrm{pair}} < d_B$): $T_\theta^{\mathrm{XY}}(\xi) \approx 0.042\text{–}0.046\ \mathrm{K}$ (**$0.09\text{–}0.10\,T_F^*$**, $0.045\text{–}0.050\,T_F$).
   - **Continuum ideal 3D bipolaron BEC**, $T_{\mathrm{BEC}} = 0.2180\,T_F\,(2m^*/m_B)$: bare $m_B=2m^*$ gives $0.2039\ \mathrm{K}$ ($0.421\,T_F^*$, $0.218\,T_F$); our microscopic bipolaron mass at $T=0.38\ \mathrm{K}$ gives $0.186\text{–}0.192\ \mathrm{K}$ (fixed-$\Sigma_{\mathrm{rel}}$ $m_B/(2m^*)=1.060\text{–}1.097$) or $0.144\text{–}0.149\ \mathrm{K}$ (full FD $1.372$ pert / $1.420$ 2D including thermal $d\Sigma_x/dn$).
   - **BCS–BEC crossover and charged-Bose-gas context**: In neutral 3D continuum fermions, diagrammatic determinant QMC (`cond-mat/0602224`, `0805.3047`) finds $T_c/T_F = 0.152(7)$ at unitarity, rising toward $0.218$ in the deep BEC limit (with weak repulsion initially shifting $T_c$ slightly upward; `cond-mat/0103227`, `cond-mat/0608282`). For charged bipolarons at $n=10^{16}\ \mathrm{cm}^{-3}$ ($\epsilon_0 = 22933$, $m_B \approx 2.1\text{–}2.7\,m^*$), $r_{s,B} \approx 0.53\text{–}0.69$ and $\omega_{p,B}/T_{\mathrm{BEC}} \approx 0.99\text{–}1.13$, so long-range Coulomb interaction is moderate at $10^{16}$ and grows stronger toward $10^{15}\ \mathrm{cm}^{-3}$ ($r_{s,B} \gtrsim 1.1$, $\omega_{p,B}/T_{\mathrm{BEC}} \gtrsim 1.4$).
   - **Resulting estimate at $n = 10^{16}\ \mathrm{cm}^{-3}$**: **$T_c \approx 0.10\text{–}0.19\ \mathrm{K}$** (**$T_c/T_F^* \approx 0.21\text{–}0.39$**, **$T_c/T_F^{\mathrm{qp}} \approx 0.13\text{–}0.25$**, **$T_c/T_F \approx 0.11\text{–}0.20$**), suppressing coherence by **$4\times\text{–}8\times$ below $T_{\mathrm{pair}} = 0.787\ \mathrm{K}$** (with $T_\theta^{\mathrm{XY}}(\xi) \approx 0.042\text{–}0.046\ \mathrm{K}$ as a stricter pair-core lower bound).
3. **Density scaling for $n \le 3\times 10^{16}\ \mathrm{cm}^{-3}$**: Both $T_\theta^{\mathrm{XY}}(d_B)$ and $T_{\mathrm{BEC}}(m_B)$ scale as **$n^{2/3}$** — tracking **$T_F^*(n) \propto n^{2/3}$** (since $Z_{k_F} = 1.9305\text{–}1.9306$ and $\rho_s^{\mathrm{MF}}(0)/\rho_{\mathrm{dia}} \approx 0.79\text{–}0.82$ are nearly constant in $GV$ across $3\times 10^{15}\text{–}10^{17}\ \mathrm{cm}^{-3}$) — yielding a nearly flat plateau **`T_c(n)/T_F*(n) ≈ 0.21–0.39`** (for $n \sim 3\times 10^{15}\text{–}3\times 10^{16}\ \mathrm{cm}^{-3}$, e.g. at $3\times 10^{16}\ \mathrm{cm}^{-3}$: $T_\theta^{\mathrm{XY}}(d_B) \approx 0.22\text{–}0.23\ \mathrm{K} \approx 0.22\,T_F^*$, $T_{\mathrm{BEC}}(2m^*)=0.424\ \mathrm{K}$, $T_{\mathrm{pair}}=1.161\ \mathrm{K}$; at $3\times 10^{15}\ \mathrm{cm}^{-3}$: $T_\theta^{\mathrm{XY}}(d_B) \approx 0.047\ \mathrm{K} \approx 0.22\,T_F^*$, $T_{\mathrm{BEC}}(2m^*)=0.091\ \mathrm{K}$, $T_{\mathrm{pair}}=0.528\ \mathrm{K}$), while the preformed-pair window **$T_{\mathrm{pair}}(n)/T_c(n)$ widens rapidly** toward lower density ($5\times$ at $3\times 10^{16}$, $4\text{–}8\times$ at $10^{16}$, $\sim 6\text{–}11\times$ at $3\times 10^{15}$, and diverging as $n\to 0$ toward the finite two-body bipolaron binding energy $E_b \sim 0.65\text{–}1.08\ \mathrm{K}$!). Conversely, by $n = 10^{18}\ \mathrm{cm}^{-3}$, $\sqrt{\pi}\xi_{\mathrm{pair}} = 15.0\ \mathrm{nm} > d_B = 12.6\ \mathrm{nm}$ and $T_F^* = 10.4\ \mathrm{K} > T_{\mathrm{pair}} = 3.93\ \mathrm{K}$ (weak-coupling BCS limit, where phase fluctuations are unimportant and $T_c \approx T_{\mathrm{pair}}$).

---

## 5. Scope, Limitations, and Reproduction

### 5.1 Honest Scope & Weakest Step

1. **Vertex-free $GV$ ($n\to 0$ $\mathrm{scGW}$) approximation**: All calculations neglect crossed-phonon / vertex corrections in both the normal self-energy, the pairing kernel, and the bipolaron mass/bipolaron–bipolaron interaction. At total $\sum_j\alpha_j = 3.02$ (intermediate Fröhlich coupling), multi-phonon vertex corrections can renormalize $E_b$, $m_B$, and $T_{\mathrm{pair}}$ noticeably.
2. **Electronic screening $\Pi(q,i\nu)$**: Our finite-$\Delta$ Nambu–Gor'kov and stiffness calculations use the pure-lattice $GV$ interaction (no carrier RPA screening $\Pi$). Comparison to `arXiv:2607.18757` `efstar_line.csv` / `z_scan.csv` shows that at $n = 10^{16}\ \mathrm{cm}^{-3}$, $GV$ and $\mathrm{scGW}$ agree to $0.48\%$ in $T_{\mathrm{pair}}$ ($0.7870$ vs $0.7908\ \mathrm{K}$) and $2.35\%$ in $Z_{k_F}$ ($1.9305$ vs $1.8862$; the small $\sim 2.1\text{–}2.4\%$ $Z_{k_F}$ offset persists uniformly across $n=10^{16}\text{–}10^{18}\ \mathrm{cm}^{-3}$ and $k_{\max}, n_k$ checks, and does not affect our qualitative ratios). For $n \ge 10^{17}\ \mathrm{cm}^{-3}$, carrier screening suppresses $T_{\mathrm{pair}}$ relative to $GV$ ($1.797$ vs $\sim 1.6\ \mathrm{K}$ at $10^{17}$; larger at $10^{18}$).
3. **Thermal fluctuation mapping (weakest step)**: Mapping the conserving mean-field stiffness $\rho_s^{\mathrm{MF}}(T)$ and microscopic bipolaron mass $m_B$ to a continuum 3D phase-coherence temperature $T_c(n)$ relies on comparing 3D XY lattice estimates ($a=d_B$ and $a=\sqrt{\pi}\xi_{\mathrm{pair}}$) with ideal/crossover 3D Bose-gas condensation (`cond-mat/0602224`, `cond-mat/0608282`), rather than a non-perturbative finite-$Q$ diagrammatic Monte Carlo or full conserving $T$-matrix solution of the retarded long-range Coulomb-phonon pair fluid (where charged-boson plasma screening at $r_{s,B} \sim 0.5\text{–}5$ and $\omega_{p,B}/T_{\mathrm{BEC}} \sim 1\text{–}3$ also enters below $10^{16}\ \mathrm{cm}^{-3}$).
4. **Frozen normal-state $\Sigma_N$ in density/convergence scans**: Verified against full self-consistent Nambu–Gor'kov at $n=10^{16}\ \mathrm{cm}^{-3}, T=0.74, 0.70, 0.60\ \mathrm{K}$ to within $1.7\%$ in $\rho_s^{\mathrm{MF}}$ and $2.2\%$ in $\Delta_0$.

### 5.2 Exact Reproduction Commands

All scripts run on **1 CPU core** (`< 1 GB` RAM):
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=$PWD/.tmp
python3 -u work/PC-006871/run_suite_1.py
python3 -u work/PC-006871/run_finish.py
```
Outputs are stored in `submission/PC-006871/` (`n1e16_T_scan.csv`, `checks_and_ref.json`, `extra_density_rows.csv`, `conv_nk.csv`, `conv_lam.csv`, `conv_tol.csv`, `bipolaron_runs.csv`, `bipolaron_2d_conv.csv`, `finish_suite.json`).
