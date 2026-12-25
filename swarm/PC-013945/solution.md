# PC-013945: Higher Odd-Angular-Momentum Pairing in Thick Rhombohedral Graphene Quarter Metals

**Recommended verdict:** `partial` (definitive **negative** answer within the realistic acoustic-phonon single-flavor Eliashberg/LGE framework through $n = 32$ layers, plus a verified weak-coupling chiral $f_+$-wave candidate in an uncontrolled dynamical-RPA-Coulomb cross-check at $n = 12$ that remains open pending full vertex/$Z(\omega_n)$ treatment and experiment).

---

## 1. Main Answer & Exact Scope

**Question posed (`files/problems.json`, from Chou, Zhu, Sau & Das Sarma, `arXiv:2512.23790`, *Phys. Rev. Lett.* 137, 026001 (2026)):** Does rhombohedral (ABC-stacked) $n$-layer graphene with $n > 6$ layers, gated into a single-flavor (spin- and valley-polarized) quarter metal, host superconductivity whose leading order parameter lies in the $C_3$-distinct odd-parity $m = 0$ irrep containing $L = \pm 3$ ($f$-wave-like, distinct from $m = \pm 1$ containing $L = \pm 1, \mp 5$), and does the growth of Berry curvature with thickness drive this transition rather than merely suppressing $T_c$?

**Answer (within the stated continuum $2n\times 2n$ SWMc + Hartree + acoustic-phonon LGE scope):**

1. **No observable $f$-wave ($m = 0$) transition occurs in the realistic acoustic-phonon model for $n = 7\text{--}12, 16, 20, 26, 32$:**
   - Across **401 strictly converged** ($\max_l |\Delta u_l| < 2\times 10^{-6}\text{ eV}$, non-semimetallic) self-consistent dual-gate Hartree points for $n = 7\text{--}20$ ($D/\epsilon_0 \in [0.2, 1.5]\text{ V/nm}$, $n_e \in [0.3, 2.5]\times 10^{12}\text{ cm}^{-2}$, $\epsilon_r = 4$, 4-flavor valence + 1-flavor doped screening, monolayer coupling $g_0 = 0.474\text{ eV}\cdot\text{nm}^2$, exact $C_3$-projected Bloch form factors, trigonal warping $\gamma_3$, pair-breaking static LGE at $T = 50\text{ mK}$):
     - **Every strong-coupling point** ($\max_m \lambda_m \ge 1.0$: **65 / 65**; $\ge 0.5$: **117 / 117**) has its leading instability in the **$m = +1$ ($p_+$-wave, $L = +1$ weight $0.985\text{--}1.000$, winding $w = +1$) channel**, **zero** in $m = 0$ ($f$-wave).
     - The `m = 0` channel wins in `69 / 401` (`17.2%`) **exclusively weak-coupling** points, with maximum eigenvalue **$\lambda_{m=0}^{\max} = 0.2258$** (`n = 8, D = 1.2 V/nm, n_e = 0.5×10^{12} cm^{-2}`, 6-pocket topology, `m=+1` at `0.2222`, margin only `1.6%`). Among all $n > 6$ points where $\lambda_{m=0} \ge 0.5$, the largest ratio $\lambda_{m=0}/\max(\lambda_{m=\pm 1})$ is **`0.6223`** (`n = 10, D = 0.8 V/nm, n_e = 1.3×10^{12} cm^{-2}`, `m0 = 0.623` vs `m1 = 1.002`).
     - An independent **159-point bare-linear-$V_z$ scan** ($n = 7\text{--}16$, $V_z \in [10, 45]\text{ meV}$) gives the exact same result: **41 / 41** points with $\lambda \ge 0.5$ (**11 / 11** with $\lambda \ge 1.0$) win in $m = +1$; largest $m = 0$ winning eigenvalue is `0.2095`.
     - In the **full Matsubara frequency-dependent $C_3$-projected phonon LGE** (both with and without normal-state quasiparticle renormalization $Z(\mathbf{k}, \omega_n)$), **all 11 layer-wise maximal-SC points** ($n = 4\text{--}12, 16, 20$) remain in **$m = +1$** ($L = +1$, $w = +1$). Of the top 5 static $m = 0$ winning points, **3 flip back to $m = +1$** dynamically (`n = 8, D = 1.2, n_e = 0.5`; `n = 12, D = 1.0, n_e = 0.5`; `n = 12, D = 0.8, n_e = 1.7`), while the remaining two (`n = 9, D = 1.2, n_e = 0.3` and `0.7`) retain $m = 0$ (`domL = +3`, `w = +3` for annular `0.7`) only at **$\mu_{m=0} = 0.045\text{--}0.046$** (~22× below the critical threshold $\mu = 1$ at $T = 5\times 10^{-3}\Omega_0$). Moreover, independent verification (`verifier-2`, `#52`) showed that `(9, 1.2, 0.7)` is itself fragile to $0.18\%$ Hartree-grid variation (`u_out = 229.68 -> 230.10 meV` flips it to `m=+1`, `mu0 = 0.0171 < mu1 = 0.0202`, `r = 0.848`), further strengthening the negative conclusion. Even inflating $g$ by $4\times$ leaves `n = 9, D = 1.2, n_e = 0.7` at $\mu_{m=0} = 0.16$ (still $>6\times$ below threshold). Bulk dilution $g(n) = g_0/n$ suppresses all thick-stack phonon eigenvalues further ($\mu_Z \le 0.095$ for $n \ge 7$ at $T = 5\times 10^{-3}\Omega_0$).
     - In the **surface-state limit** ($n = 12, 16, 20, 26, 32$ damped Hartree at $D/\epsilon_0 = 0.8\text{ V/nm}$, all converged to $\le 2\times 10^{-6}\text{ eV}$), $u_{\mathrm{surf}} = u_0 - u_1$ saturates to $21.5\text{--}23.2\text{ meV}$, the bulk field $u_{n/2-1}-u_{n/2} \to 0$, and **$m = +1$ wins 14 / 15 points** — including $n = 32, n_e = 1.3\times 10^{12}\text{ cm}^{-2}$ ($\overline{\mathcal{B}k^2}_{\mathrm{DOS}} = 25.22$, `m0 = 0.388` vs `m1 = 1.200`, ratio `0.323`).

2. **Why Berry-curvature growth fails to drive an observable phonon-mediated $f$-wave transition (causal mechanism):**
   - **Analytical chiral-limit saturation:** For $|k| < k^* = \gamma_1/v_0 = 0.5754\text{ nm}^{-1}$ ($r = v_0 k/\gamma_1 < 1$, $n_e < 2.63\times 10^{12}\text{ cm}^{-2}$), the holomorphic surface state has $\mathcal{B}_N(k) k^2 \to 2r^2/(1-r^2)^2$ as $N \to \infty$ (crossing the idealized `2.5` threshold at $r \approx 0.648$, $n_e \approx 1.11\times 10^{12}\text{ cm}^{-2}$), diverging as $(N^2-1)/6$ only right on the ring $r = 1$.
   - **Realistic suppression & non-ideal form factors:** Across the **304** converged $n > 6$ points with $\overline{\mathcal{B}k^2}_{\mathrm{DOS}} \ge 2.5$, replacing the ideal LLL form factor with the realistic Bloch form factor + pair breaking shifts the winning counts from `{m=+1: 113, m=0: 99, m=-1: 92}` (ideal LLL) to **`{m=+1: 216, m=0: 67, m=-1: 21}`** (for single-contour points: `{m=-1: 37, m=0: 35, m=+1: 34}` $\to$ **`{m=+1: 72, m=0: 31, m=-1: 3}`**). Controlled ablations at `n = 12, D = 0.8, n_e = 1.7` directly demonstrate this causal flip: with $\gamma_3 = 0$, ideal LLL strongly favors $m = 0$ (ratio `1.82`), whereas the full Bloch form factor flips the winner back to $m = +1$ (ratio `0.34`).
   - **Exponential suppression in the surviving $m = 0$ pockets:** Whenever the full Fermi surface truly sits inside the high-$\mathcal{B}k^2$ ring so that $m = 0$ wins, the pairing eigenvalue drops by $15\text{--}100\times$ relative to the $m = +1$ peak at the same $n$ (where strong pairing is anchored on inner contours / pockets with smaller local $\mathcal{B}k^2$).

3. **Important open caveat — Dynamical RPA-screened Coulomb cross-check (`KL-dyn`):**
   - Informed by `arXiv:2610.14480` and `arXiv:2612.15749`, we cross-checked static and dynamical RPA-screened Coulomb pairing ($d_M = 30\text{ nm}$, $\epsilon_r = 5$, full Bloch form factors, **no** normal-state $Z(\omega_n)$ or vertex corrections — uncontrolled at $r_s \gg 1$):
     - **Static RPA** favors **$m = -1$ ($p_-$)** at **7 / 7** points tested ($n = 4, 6, 7, 8, 9, 11, 12$), never $m = 0$.
     - **Dynamical RPA** ($\Lambda_c = 25\text{ meV}$) reproduces the `2612.15749` dynamical chirality reversal ($m = -1 \to m = +1$) at $n = 4$ and extends it to **$n = 6, 7, 11$** (all strong-coupling maxima, $\lambda = 2.74\text{--}19.75$).
     - At the high-$\mathcal{B}k^2$ single-contour point `n = 12, D = 0.8 V/nm, n_e = 1.7×10^{12} cm^{-2}`, dynamical RPA **does** yield a leading chiral **$f_+$ ($m = 0, L = +3, w = +3$)** instability: using `hartree_damped` (`run_inf_clean.py`), $\lambda_{m=0} = 0.503, 0.840, 1.114$ for $\Lambda_c = 15, 25, 35\text{ meV}$ ($d_M = 30\text{ nm}$) and $0.720$ ($d_M = 15\text{ nm}, \Lambda_c = 25\text{ meV}$), beating $m = -1$ ($L = +5$) by $5.6\text{--}8.1\%$ and $m = +1$ ($L = +1$) by $9.8\text{--}13.4\%$. Using `hartree_qm_sc` (`exp3_checks.json`, Sec. 3.5 table) gives $\lambda_{m=0} = 0.843$ at $\Lambda_c = 25\text{ meV}, d_M = 30\text{ nm}$ ($0.3\%$ difference). Independent polarization-grid verification (`verifier-2`, `#52`) confirms this is not an `nk_pol = 41` artifact: at $T = 1.0\text{ K}$, `nk_pol = 41/61/81` gives `m0 = 0.893/0.888/0.891`, `r = 1.059/1.060/1.059` (and `n_om = 28` gives `m0 = 0.882, r = 1.060`); at $T = 2.0\text{ K}$, `nk_pol = 41/81` gives `m0 = 0.966/0.963, r = 1.055` (`T = 0.1/1.0/2.0 K` sensitivity: `m0 = 0.843/0.893/0.966`). Determining whether this survives Coulomb $Z(\omega_n)$, vertex corrections, and competing CDW/Wigner-crystal/half-metal orders remains open.

4. **Scope limitations (explicit):** Single-flavor band-structure + Hartree model (no full Hartree–Fock exchange band renormalization or Stoner phase-boundary competition against half-metal/dual-surface/CDW orders; no Coulomb pseudopotential $\mu^*$ combined with phonons; no vertex corrections beyond Migdal, noting $v_F/v_s$ is $\mathcal{O}(1)$; and when $\eta_{\mathbf{k}} \neq 0$, the dynamic pair kernel retains only the real even-frequency odd-parity component $\pi Z\omega_n / ((Z\omega_n)^2 + \eta_{\mathbf{k}}^2)$, omitting the imaginary cross term that couples to odd-frequency even-parity pairing admixtures). Claims apply strictly to the tested $n = 4\text{--}12, 16, 20, 26, 32$ and $(n_e, D)$ ranges and Ghazaryan et al. (2023) SWMc parameters (with $\pm 15\%$ parameter sensitivity checked).

---

## 2. Exact Model, Conventions & Validation Against `arXiv:2512.23790`

### 2.1 SWMc Hamiltonian & Shared Parameters
Basis $(A_1, B_1, \dots, A_n, B_n)$, $2n\times 2n$ continuum Hamiltonian from Ghazaryan, Holder, Berg & Serbyn, *Phys. Rev. B* **107**, 104502 (2023) [`arXiv:2211.02492`, Methods]:
- $\gamma_0 = 3.1$, $\gamma_1 = 0.38$, $\gamma_2 = -0.015$, $\gamma_3 = -0.29$, $\gamma_4 = -0.141$, $\delta = 0.0105\text{ eV}$, $a = 0.246\text{ nm}$, $v_i = \frac{\sqrt{3}}{2} a \gamma_i$ ($v_0 = 0.6604\text{ eV}\cdot\text{nm}$, $k^* = \gamma_1/v_0 = 0.5754\text{ nm}^{-1}$).
- $\pi = \tau k_x + i k_y$, outer non-dimer sites $A_1, B_n$ have $\delta = 0$, all other sites $\delta$.
- Blocks: $H_{l,l} = \begin{pmatrix} u_l+\delta_l^A & v_0\pi^\dagger \\ v_0\pi & u_l+\delta_l^B\end{pmatrix}$, $H_{l,l+1} = \begin{pmatrix} v_4\pi^\dagger & v_3\pi \\ \gamma_1 & v_4\pi^\dagger\end{pmatrix}$, $H_{l,l+2} = \begin{pmatrix} 0 & \gamma_2/2 \\ 0 & 0\end{pmatrix}$.
- Sign convention matched to `arXiv:2512.23790` Fig. S1 and positive Berry curvature $\mathcal{B}(\mathbf{k}) = \Omega_{xy}(\mathbf{k}) = -2\,\mathrm{Im}\mathcal{Q}_{xy}(\mathbf{k}) > 0$: **$\tau = -1$, $u_0 > u_{n-1}$** ($D > 0$), verified numerically to give `kF(0°, 60°, 120°, 180°) = (0.141, 0.273, 0.141, 0.273) nm^{-1}` and `max(Bk^2) = 4.07, 6.12, 8.51` for $n=4, 5, 6$ (matching Fig. S1 colorbars `4.0, 6, 8`), and positive static pairing phase $\langle u_{\mathbf{k}}|u_{\mathbf{k}'}\rangle\langle u_{-\mathbf{k}}|u_{-\mathbf{k}'}\rangle \sim e^{+i\mathcal{B}k_F^2\sin(\theta_{\mathbf{k}}-\theta_{\mathbf{k}'})}$ favoring $L = +1, +3, +5$.
- Acoustic phonons (`arXiv:2512.23790`): $V(\nu_n, \mathbf{q}) = g\,\omega_{\mathbf{q}}^2/(\omega_{\mathbf{q}}^2 + \nu_n^2)$, $\omega_{\mathbf{q}} = v_s|\mathbf{q}|$, $g_0 = 0.474\text{ eV}\cdot\text{nm}^2$, $\hbar v_s = 13.1642\text{ meV}\cdot\text{nm}$ ($v_s = 2\times 10^6\text{ cm/s}$), $\Omega_0 = \sqrt{2} v_s k_F$.
- Dual-gate Hartree (`d_il = 0.335 nm`, $\epsilon_r = 4$, 1 active flavor at $n_e$ + 3 neutral flavors screening via filled valence bands): exact 1D Gauss law with $F_{l,l+1} = D/\epsilon_0 + (e/\epsilon_0)(\sum_{m\le l}\delta n_m - n_e/2)$ and $u_{l+1}-u_l = -e d_{\mathrm{il}} F_{l,l+1}/\epsilon_r$.

### 2.2 Exact $C_3$ Symmetry & Pair Fermi-Surface Formulation
- Exact $C_3$ unitary $U_R = \operatorname{diag}(e^{i\tau l 2\pi/3}, e^{i\tau(l+1)2\pi/3})_{l=0}^{n-1}$ verified to $\|U_R H(\mathbf{k}) U_R^\dagger - H(R_{2\pi/3}\mathbf{k})\| < 10^{-13}$ for all $n = 4\text{--}20$.
- Odd-parity ($\Delta(-\mathbf{k}) = -\Delta(\mathbf{k})$) even-frequency pairing splits into three exact $C_3$ irreps labeled in the smooth outer-sublattice gauge ($A_1 > 0$, where $U_R[A_1] = 1$ eliminates layer-$n$-dependent phase shifts):
  - $m = 0$ ($f$-wave-like): $L \in \{\pm 3, \pm 9, \pm 15, \dots\}$
  - $m = +1$ ($p_+$-like): $L \in \{+1, -5, +7, -11, \dots\}$
  - $m = -1$ ($p_-$-like): $L \in \{-1, +5, -7, +11, \dots\}$ (note $L = +5$ lies here, **not** in $m = 0$!)
- Exact $C_6$-symmetric pair Fermi surface $\tilde{\xi}_{\mathbf{k}} = \frac{1}{2}(E(\mathbf{k})+E(-\mathbf{k})) - \mu = 0$ with exact odd trigonal-warping mismatch $\eta_{\mathbf{k}} = \frac{1}{2}(E(\mathbf{k})-E(-\mathbf{k}))$ (residual $\le 10^{-15}\text{ eV}$ on typical loops). Static pair susceptibility uses exact digamma sum $\chi(\eta) = \operatorname{Re}[\psi(\frac{1}{2}+\frac{\Lambda_c+i\eta}{2\pi T}) - \psi(\frac{1}{2}+\frac{i\eta}{2\pi T})]$. Dynamic LGE includes exact $\omega_n \pm \omega_n'$ phonon kernel, $\eta_{\mathbf{k}}$ in $P(\mathbf{k}, \omega_n) = \pi Z\omega_n/((Z\omega_n)^2+\eta_{\mathbf{k}}^2)$, and optional normal-state Migdal $Z(\mathbf{k}, \omega_n)$.

### 2.3 Validation Against `arXiv:2512.23790` (`validate_2512_23790.py`)

| Benchmark | Parameters | Computed | Reference (`2512.23790`) | Diff |
|---|---|---:|---:|---:|
| Table S1 ($L=1, \mathcal{B}=0$) | $T=10^{-3}\Omega_0, N=800$ | `3.25305` | `3.25304` | `+0.00001` |
| Table S1 | $T=10^{-3}\Omega_0, N=1600$ | `3.24390` | `3.24390` | `0.00000` |
| Table S1 | $T=10^{-3}\Omega_0, N=4000$ | `3.24307` | `3.24306` | `+0.00001` |
| Table S1 | $T=5\times 10^{-4}\Omega_0, N=4000$ | `2.93299` | `2.93299` | `0.00000` |
| Table S1 | $T=10^{-4}\Omega_0, N=8000$ | `2.43802` | `2.43802` | `0.00000` |
| Fig. 1 ($\mathcal{B}=0, T=10^{-3}\Omega_0$) | $L = 1 / 3 / 5$ | `3.2431 / 11.0439 / 20.3124` | `3.2431 / 11.0439 / 20.3124` | `0.0000` |
| Fig. 3 ($L=1, T=10^{-3}\Omega_0$) | $\mathcal{B}k_F^2 = 0 / 0.2 / 0.4 / 0.6$ | `3.2431 / 1.3468 / 0.7591 / 0.5888` | `3.2431 / 1.3468 / 0.7591 / 0.5888` | `0.0000` |
| Fig. 4 ($\lambda = 1$) | $\mathcal{B}k_F^2 = 2.4 \to 2.5$ | `L1: 1.37e-3 > L3: 9.94e-4` $\to$ `L3: 1.14e-3 > L1: 9.62e-4` | crossover `~2.5` | exact |
| Fig. 4 ($\lambda = 1$) | $\mathcal{B}k_F^2 = 4.4 \to 4.5$ | `L3: 3.29e-4 > L5: 2.50e-4` $\to$ `L5: 2.74e-4 > L3: 2.62e-4` | crossover `~4.5` | exact |
| Fig. 4 peaks | $\mathcal{B}k_F^2 = 1 / 3 / 5$ | `1.63e-2 / 1.53e-3 / 3.34e-4` | Fig. 4 curves | exact |
| Dynamic $C_3$ hybrid `12+52` | $\mathcal{B}k_F^2=0.6, T=10^{-3}$ | $\alpha_c(m=+1)=0.59367$ | `0.5888` | `0.8%` |
| Dynamic $C_3$ hybrid `12+52` | $\mathcal{B}k_F^2=3.0, T=1.53\times 10^{-3}$ | $\alpha_c(m=0)=1.01054$, `domL=3` | `~1.00` | `1.0%` |
| Dynamic $C_3$ hybrid `12+52` | $\mathcal{B}k_F^2=5.0, T=3.34\times 10^{-4}$ | $\alpha_c(m=-1)=1.02806$, `domL=5, w=5` | `~1.00` | `2.8%` |
| Chiral-limit analytic $\mathcal{B}_N k^2$ (sublattice-staggered pure $\Psi_A$) | $n=20, r=0.4$ / $r=0.6$ | `0.453515` / `1.757806` | `0.453515` / `1.757811` | `5.3e-13` / `5.8e-6` |
| $Z(\pi T)$ telescoping check | $\lambda=1$, $\mathcal{B}=0$ / $\mathcal{B}k_F^2=1$ | `1.98534` / `1.46196` | `2.000` / `1+e^{-1}I_0(1)=1.46576` | `<0.8%` |
| Gauge invariance | random phases, $n=4$ | eigenvalue diff `1.4e-14` | `0` | exact |

*(Provenance note on `validation_2512_23790.json`: the saved `chiral_check` block ran the earlier $\tau = +1$, $V_z = 0.5\text{ meV}$ sweep where `n=20, r=0.4/0.6` gave `-0.45352 / -1.75876` [residual vs `inf` `9.7e-14 / 1.07e-6`], while the sublattice-staggered pure-$\Psi_A$ check reported above ran in the follow-up diagnostic; `fig_s1` saved `n=4` only at $\tau = +1$ [`bk2_dos = -0.3967`], whereas the production sign convention $\tau = -1, V_z > 0$ gives positive $\mathcal{B}$ matching Fig. S1 orientation.)*

---

## 3. Main Numerical Results

### 3.1 Broad Hartree-Screened Map ($n = 4\text{--}20$, `exp1_hartree_map.json`)

Scan: $D/\epsilon_0 \in \{0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.5\}\text{ V/nm}$, $n_e \in \{0.3, 0.5, 0.7, 0.9, 1.1, 1.3, 1.5, 1.7, 1.9, 2.2, 2.5\}\times 10^{12}\text{ cm}^{-2}$ (`77` pts per $n$, `847` total; static pair-breaking LGE at $T = 50\text{ mK}$, $\Lambda_c = \Omega_0$, $g_0 = 0.474\text{ eV}\cdot\text{nm}^2$). Note: for $n = 4\text{--}16$, **0** non-semimetallic points failed Hartree convergence; for $n = 20$, `31` points had Anderson overshoots and are **strictly excluded** from statistics below (replaced by converged damped Hartree in Sec. 3.3).

| $n$ | Conv. ok | Semi. | $m=0$ wins (`pb50`) | Max $\lambda_{m=0}$ (winning) | Winners ($\lambda\ge 0.5$) | Winners ($\lambda\ge 1.0$) |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 77 | 0 | 9 | `0.0074` | `m+1: 7` | `m+1: 3` |
| 5 | 77 | 0 | 0 | `—` | `m+1: 13` | `m+1: 4` |
| 6 | 66 | 11 | 8 | `0.0159` | `m+1: 16` | `m+1: 7` |
| 7 | 66 | 11 | 4 | `0.1123` | `m+1: 17` | `m+1: 10` |
| 8 | 57 | 20 | 8 | `0.2258` | `m+1: 18` | `m+1: 10` |
| 9 | 55 | 22 | 17 | `0.2214` | `m+1: 17` | `m+1: 7` |
| 10 | 55 | 22 | 2 | `0.0869` | `m+1: 15` | `m+1: 8` |
| 11 | 55 | 22 | 9 | `0.1317` | `m+1: 14` | `m+1: 9` |
| 12 | 54 | 23 | 21 | `0.1927` | `m+1: 14` | `m+1: 8` |
| 16 | 48 | 29 | 7 | `0.0893` | `m+1: 13` | `m+1: 8` |
| 20* | 11 | 33 | 1 | `0.0459` | `m+1: 9` | `m+1: 5` |

*\*Excludes 31 Anderson-unconverged $n = 20$ points; converged $n = 12\text{--}32$ damped Hartree shown in Sec. 3.3.*

**Bare linear $V_z$ cross-check** ($n = 7\text{--}16$, $V_z \in \{10,20,30,45\}\text{ meV}$, `159` ok points, `exp1_linear_map.json`): `m=0` wins `30/159` with max $\lambda_{m=0} = 0.2095$; $\lambda \ge 0.5$: **`m=+1: 41 / 41`**; $\lambda \ge 1.0$: **`m=+1: 11 / 11`**.

**Effect of ideal LLL vs realistic Bloch form factor** across all `304` converged $n > 6$ points with $\overline{\mathcal{B}k^2}_{\mathrm{DOS}} \ge 2.5$:
- Ideal LLL (`eta = 0`): `m=+1: 113, m=0: 99, m=-1: 92`.
- Realistic Bloch + pair breaking (`50 mK`): **`m=+1: 216, m=0: 67, m=-1: 21`** (max winning $\lambda_{m=0} = 0.2258$).
- Single-contour subset (`106` pts): ideal LLL `m=-1: 37, m=0: 35, m=+1: 34` $\to$ realistic **`m=+1: 72, m=0: 31, m=-1: 3`** (max winning $\lambda_{m=0} = 0.1668$).

### 3.2 Dynamic Frequency-Dependent $C_3$ Phonon LGE (with & without $Z(\omega_n)$, `exp2_dynamic_results.json`)

Evaluated at $T = 5\times 10^{-3}\Omega_0$ (hybrid `12+32` or `12+20` frequencies, $\Lambda = 6\Omega_0$, full $\eta_{\mathbf{k}}$, exact Bloch $\mathcal{F}_{\mathbf{k},\mathbf{k}'}$). $\mu_m \ge 1$ is required for SC at $T = 5\times 10^{-3}\Omega_0$.

| Point (`n, D, n_e`) | $\overline{\mathcal{B}k^2}_{\mathrm{DOS}}$ | `noZ` win ($r$) | `noZ` $(\mu_0,\mu_1,\mu_{-1})$ | $Z(\pi T)$ | `Z` win ($r$) | `Z` $(\mu_0,\mu_1,\mu_{-1})$ | `domL` (`m0, m1`) | $w$ (`m0, m1`) | $T_c^{\mathrm{noZ}}$ (`m1`, mK) |
|---|---:|---|---|---:|---|---|---|---:|---:|
| `best_sc` `(4, 1.0, 0.3)` | 0.30 | `m1` (`0.135`) | `(0.15, 1.12, 0.53)` | 5.12 | `m1` (`0.111`) | `(0.05, 0.41, 0.17)` | `(3, 1)` | `(3, 1)` | 1524 |
| `best_sc` `(5, 1.0, 0.7)` | 0.30 | `m1` (`0.103`) | `(0.27, 2.62, 1.26)` | 8.82 | `m1` (`0.089`) | `(0.04, 0.47, 0.19)` | `(3, 1)` | `(3, 1)` | 12682 |
| `best_sc` `(6, 1.0, 1.1)` | 0.60 | `m1` (`0.098`) | `(0.14, 1.41, 0.57)` | 4.75 | `m1` (`0.081`) | `(0.04, 0.50, 0.15)` | `(3, 1)` | `(3, 1)` | 4301 |
| `best_sc` `(7, 1.0, 1.5)` | 0.76 | `m1` (`0.096`) | `(0.15, 1.54, 0.52)` | 4.18 | `m1` (`0.086`) | `(0.05, 0.58, 0.16)` | `(3, 1)` | `(3, 1)` | 6759 |
| `best_sc` `(8, 1.0, 1.9)` | 0.86 | `m1` (`0.098`) | `(0.19, 1.96, 0.53)` | 4.25 | `m1` (`0.096`) | `(0.07, 0.73, 0.18)` | `(3, 1)` | `(3, 1)` | 19396 |
| `best_sc` `(9, 0.8, 1.1)` | 2.47 | `m1` (`0.137`) | `(0.17, 1.24, 0.13)` | 2.39 | `m1` (`0.169`) | `(0.14, 0.83, 0.09)` | `(3, 1)` | `(3, 1)` | 16778 |
| `best_sc` `(10, 1.0, 2.2)` | 1.51 | `m1` (`0.084`) | `(0.10, 1.19, 0.25)` | 2.54 | `m1` (`0.089`) | `(0.06, 0.64, 0.13)` | `(3, 1)` | `(3, 1)` | 4026 |
| `best_sc` `(11, 0.8, 1.3)` | 6.94 | `m1` (`0.439`) | `(0.24, 0.54, 0.07)` | 1.80 | `m1` (`0.452`) | `(0.20, 0.45, 0.06)` | `(3, 1)` | `(3, 1)` | `<T_lo` |
| `best_sc` `(12, 0.8, 1.3)` | 5.28 | `m1` (`0.280`) | `(0.57, 2.05, 0.26)` | 3.21 | `m1` (`0.331`) | `(0.38, 1.15, 0.16)` | `(3, 1)` | `(3, 1)` | 21932 (`Z`: 2445) |
| `best_sc` `(16, 0.8, 1.7)` | 6.65 | `m1` (`0.255`) | `(0.30, 1.16, 0.12)` | 2.19 | `m1` (`0.305`) | `(0.24, 0.79, 0.09)` | `(3, 1)` | `(3, 1)` | 23978 |
| `best_sc` `(20, 0.8, 1.9)` | 8.70 | `m1` (`0.286`) | `(0.26, 0.90, 0.09)` | 1.84 | `m1` (`0.329`) | `(0.22, 0.66, 0.07)` | `(3, 1)` | `(3, 1)` | `<T_lo` |
| `top_m0_0` `(8, 1.2, 0.5)` | 8.59 | **`m1`** (`0.851`) | `(0.06, 0.07, 0.04)` | 1.14 | **`m1`** (`0.856`) | `(0.06, 0.07, 0.04)` | `(3, 1)` | — | `<T_lo` |
| `top_m0_1` `(9, 1.2, 0.3)` | 11.50 | `m0` (`1.020`) | `(0.05, 0.05, 0.03)` | 1.08 | `m0` (`1.020`) | `(0.05, 0.05, 0.03)` | `(3, 7)` | — | `<T_lo` |
| `top_m0_2` `(9, 1.2, 0.7)` | 10.45 | `m0` (`1.147`) | `(0.05, 0.04, 0.03)` | 1.11 | `m0` (`1.144`) | `(0.04, 0.04, 0.03)` | `(3, 7)` | `(3, 1)` | `<T_lo` |
| `top_m0_3` `(12, 1.0, 0.5)` | 15.01 | **`m1`** (`0.831`) | `(0.05, 0.05, 0.03)` | 1.16 | **`m1`** (`0.837`) | `(0.04, 0.05, 0.03)` | `(3, 1)` | — | `<T_lo` |
| `top_m0_4` `(12, 0.8, 1.7)` | 15.74 | **`m1`** (`0.922`) | `(0.06, 0.06, 0.04)` | 1.07 | **`m1`** (`0.924`) | `(0.06, 0.06, 0.04)` | `(3, 1)` | `(3, 1)` | `<T_lo` |

*Notes:* Harmonic weight $|c_1|^2$ for `best_sc` `m=+1` is `0.985–1.000`; $|c_3|^2$ for `best_sc` `m=0` is `0.991–1.000` (with frequency sign change `True` on `m=0` because static attraction is weak). At `top_m0_2` (`n=9, D=1.2, n_e=0.7`, annular), `m=0` is a nodeless chiral-like mixture `{L=3: 0.598, L=9: 0.375}` with `w=3`, and `m=+1` is `{L=1: 0.419, L=7: 0.554}`. Under bulk dilution $g(n) = g_0/n$, all `best_sc` ($n \ge 7$) drop to $\mu_Z(m=1) \in [0.033, 0.095]$ and $\mu_Z(m=0) \in [0.006, 0.032]$. Coupling sweep at $T = 2\times 10^{-3}\Omega_0$ with $Z$ and pair breaking (`exp2_ablations.json`): even at **`4 g_0`**, `top_m0_2` stays at $\mu_{m=0} = 0.16$ (ratio `1.14`), and `n=8, 11, 12` stay in `m=+1` (`ratio = 0.86, 0.48, 0.92`).

*(Large $T_c^{\mathrm{noZ}}$ values in the last column reflect omission of $Z(\omega_n)$ and Coulomb $\mu^*$ as well as $v_F/v_s \sim \mathcal{O}(1)$ vertex corrections — included strictly to compare `m=0` vs `m=+-1`.)*

### 3.3 Clean $n \to \infty$ Surface-State Limit (Damped Hartree, $D/\epsilon_0 = 0.8\text{ V/nm}$, `exp2_inf_clean.json`)

All 15 points converged to `err <= 2.0e-6 eV` (simple damped mixing `mix=0.10`, zero overshoots), non-semimetallic, single-surface localized (`w_bot = 0.00` except `0.03` at `n=12, ne=1.7`):

| $n$ | $n_e$ | $u_{\mathrm{out}}$ (meV) | $u_{\mathrm{surf}}/u_{\mathrm{bulk}}$ (meV) | $\overline{\mathcal{B}k^2}_{\mathrm{DOS}}$ | Topo | $\lambda_{m=0}$ | $\lambda_{m=+1}$ | Ratio | Winner |
|---:|---:|---:|---:|---:|---|---:|---:|---:|---|
| 12 | 0.9 | 112.5 | `24.5 / 3.5` | 1.23 | `single` | 0.212 | 1.178 | 0.180 | `m+1` |
| 12 | 1.3 | 122.7 | `24.1 / 4.4` | 5.50 | `mixed_c1_p6` | 1.495 | 3.176 | 0.471 | `m+1` |
| 12 | 1.7 | 132.3 | `23.4 / 5.3` | 15.77 | `single` | 0.166 | 0.160 | 1.036 | `m0`* |
| 16 | 0.9 | 108.9 | `24.0 / 1.3` | 1.16 | `single` | 0.180 | 1.055 | 0.170 | `m+1` |
| 16 | 1.3 | 120.2 | `23.3 / 2.0` | 9.37 | `mixed_c1_p6` | 0.648 | 1.583 | 0.409 | `m+1` |
| 16 | 1.7 | 131.1 | `22.5 / 2.8` | 6.22 | `mixed_c3_p0` | 1.445 | 3.047 | 0.474 | `m+1` |
| 20 | 0.9 | 105.0 | `23.7 / 0.4` | 1.12 | `single` | 0.166 | 1.011 | 0.164 | `m+1` |
| 20 | 1.3 | 117.9 | `23.1 / 1.0` | 16.02 | `mixed_c1_p6` | 0.606 | 1.492 | 0.407 | `m+1` |
| 20 | 1.7 | 130.0 | `22.1 / 1.6` | 10.28 | `mixed_c3_p0` | 0.705 | 1.645 | 0.429 | `m+1` |
| 26 | 0.9 | 98.9 | `23.4 / -0.2` | 1.09 | `single` | 0.154 | 0.974 | 0.159 | `m+1` |
| 26 | 1.3 | 114.2 | `22.8 / 0.3` | 1.53 | `mixed_c1_p4` | 0.236 | 1.047 | 0.226 | `m+1` |
| 26 | 1.7 | 127.1 | `21.7 / 0.8` | 14.67 | `mixed_c3_p0` | 0.570 | 1.387 | 0.411 | `m+1` |
| 32 | 0.9 | 92.4 | `23.2 / -0.4` | 1.13 | `single` | 0.161 | 0.969 | 0.166 | `m+1` |
| 32 | 1.3 | 107.8 | `22.4 / -0.0` | 25.22 | `mixed_c1_p6` | 0.388 | 1.200 | 0.323 | `m+1` |
| 32 | 1.7 | 122.0 | `21.5 / 0.3` | 19.65 | `mixed_c3_p0` | 0.544 | 1.301 | 0.418 | `m+1` |

*\*Flips to `m+1` dynamically (`r=0.924`) and in direct 2D-BZ (`m1=0.180 > m0=0.167`).*

### 3.4 Controlled Ablations (`exp2_ablations.json`, dynamic $T = 5\times 10^{-3}\Omega_0$, no $Z$)

| `(n, D, n_e)` | $\overline{\mathcal{B}k^2}$ (full / $\gamma_3=0$) | `Tr g/|Ω|` | `full+pb` | `full+nopb` | `full+LLL` | `γ3=0+Bloch` | `γ3=0+LLL` |
|---|---:|---:|---|---|---|---|---|
| `(4, 0.8, 0.52)` | `1.16 / 0.99` | 1.06 | `m1 (0.11)` | `m1 (0.11)` | `m1 (0.14)` | `m1 (0.11)` | `m1 (0.11)` |
| `(6, 0.8, 0.80)` | `1.74 / 1.51` | 1.04 | `m1 (0.11)` | `m1 (0.14)` | `m1 (0.40)` | `m1 (0.13)` | `m1 (0.27)` |
| `(8, 1.2, 0.50)` | `8.59 / 8.89` | 1.13 | `m1 (0.85)` | `m1 (0.94)` | `m1 (0.97)` | `m1 (0.94)` | **`m0 (1.03)`** |
| `(9, 1.2, 0.70)` | `10.45 / 10.81` | 1.16 | `m0 (1.15)` | `m0 (1.08)` | `m0 (1.07)` | `m0 (1.03)` | `m0 (1.05)` |
| `(11, 0.8, 1.30)` | `6.94 / 5.05` | 1.04 | `m1 (0.44)` | `m1 (0.52)` | `m1 (0.61)` | `m1 (0.40)` | **`m-1 (0.80)`** |
| `(12, 0.8, 1.70)` | `15.74 / 4.16` | 1.08 | **`m1 (0.92)`** | **`m1 (0.98)`** | **`m0 (1.14)`** | **`m1 (0.34)`** | **`m0 (1.82)`** |

### 3.5 Cross-Checks: Direct 2D-BZ, Finite-$\mathbf{Q}$, Parameter Sensitivity, Holes & RPA Coulomb

- **Direct 2D-BZ Cooper-bubble (no `E_sym` linearization, `exp3_checks.json`):** Agrees on winner at `n=4 (m1)`, `n=6 (m1)`, `n=9 D=1.2 ne=0.7 (m0: 0.039)`, `n=11 (m1)`, and flips both marginal static `m0` wins `n=8 D=1.2 ne=0.5 (0.092, m1)` and `n=12 D=0.8 ne=1.7 (0.180, m1)` back to `m=+1`. (Magnitude differs because `2D-BZ` caps `M <= 650` points while `pfs` integrates the exact contour.)
- **Finite-$\mathbf{Q}$ pair-momentum scan ($|\mathbf{Q}| \le 0.12\text{ nm}^{-1}$):** `best_Q / Q=0` ratio is `1.032` (`n=6`), `2.230` (`n=9, D=1.2, ne=0.7`: `0.054 -> 0.119`, still far below `1.0`), `1.107` (`n=11`), `1.138` (`n=12`).
- **Hartree & SWMc sensitivity (`n=8 D=0.8 ne=1.5` and `n=10 D=0.8 ne=1.7`, 20 runs):** `m=+1` wins **19 / 20** runs across $\epsilon_r \in \{4,5,6\}$, `val_deg = 1 vs 4`, $\gamma_3 \times \{0.85, 1.15\}$, $\gamma_2 = 0$, $\gamma_4 \times \{0.85, 1.15\}$, and $\delta = 0$ (sole flip: `n=10, delta=0`, `m0=0.082` vs `m1=0.082`, ratio `1.004`).
- **Hole-doping spot check (`n=7, 8, 10`, $V_z = 25\text{ meV}$, $n_h \in \{0.6, 1.0, 1.4, 1.8\}\times 10^{12}\text{ cm}^{-2}$):** $\overline{\mathcal{B}k^2} < 0$, so `m=-1` ($p_-$) wins `11 / 12` points (sole `m=0`: `n=8, nh=0.6`, `m0=0.158` vs `m-1=0.141`).
- **Static & Dynamical RPA-screened Coulomb (`d_M = 30 nm`, $\epsilon_r = 5$, no $Z(\omega_n)$):**

| `(n, D, n_e)` | $\overline{\mathcal{B}k^2}$ | `KL-stat` `(m0, m1, m-1)` | `KL-stat` win | `KL-dyn` ($\Lambda_c=25\text{ meV}$) `(m0, m1, m-1)` | `KL-dyn` win |
|---|---:|---|---|---|---|
| `(4, 0.8, 0.52)` | 1.16 | `(0.031, 0.000, 0.500)` | `m-1` | `(1.753, 2.740, 2.253)` | `m+1` |
| `(6, 0.8, 0.80)` | 1.74 | `(0.123, 0.006, 1.290)` | `m-1` | `(4.120, 5.885, 4.482)` | `m+1` |
| `(7, 1.0, 1.50)` | 0.76 | `(0.134, 1.119, 3.806)` | `m-1` | `(7.017, 19.753, 12.312)` | `m+1` |
| `(8, 1.2, 0.50)` | 8.59 | `(0.263, 0.052, 0.481)` | `m-1` | `(1.016, 1.015, 1.014)` | `m0` (`0.1%`) |
| `(9, 1.2, 0.70)` | 10.45 | `(0.155, 0.024, 0.248)` | `m-1` | `(0.505, 0.500, 0.501)` | `m0` (`1.0%`) |
| `(11, 0.8, 1.30)` | 6.94 | `(0.093, 0.003, 1.653)` | `m-1` | `(7.377, 7.979, 6.416)` | `m+1` |
| `(12, 0.8, 1.70)` | 15.74 | `(0.028, 0.001, 0.203)` | `m-1` | `(0.843, 0.764, 0.791)` | **`m0` (`L=3, w=3`)** |

Additional `KL-dyn` checks at `(12, 0.8, 1.70)` using `hartree_damped` (`run_inf_clean.py`): `d_M=30nm, Lc=15meV`: `m0=0.503 > m-1=0.468 > m1=0.457` (`L=3, w=3`); `Lc=25meV`: `m0=0.840 > m-1=0.789 > m1=0.762` (vs `0.843` above from `hartree_qm_sc`, `0.3%` diff); `Lc=35meV`: `m0=1.114 > m-1=1.055 > m1=1.015`; `d_M=15nm, Lc=25meV`: `m0=0.720 > m-1=0.666 > m1=0.635`. Independent polarization-grid & temperature convergence (`verifier-2`, `#52`, `T=1.0 K, n_om=20`): `nk_pol=41/61/81` gives `Pi0=3.311/3.436/3.469`, `m0=0.893/0.888/0.891 (L=3,w=3)`, `r=1.059/1.060/1.059` (`n_om=28`: `m0=0.882, r=1.060`); at `T=2.0 K`, `nk_pol=41/81` gives `m0=0.966/0.963, r=1.055`.

---

## 4. Convergence Tables (`n = 8, D = 0.8 V/nm, n_e = 1.30×10^{12} cm^{-2}`, `exp3_checks.json`)

| Parameter | Values tested | `m0` | `m1` | Ratio `m0/m1` |
|---|---|---:|---:|---:|
| `n_wedge` (`N_k = 3 n_wedge`) | `12 / 16 / 24 / 36 / 48` | `0.3930 / 0.3836 / 0.4079 / 0.3981 / 0.4001` | `0.7420 / 0.7253 / 0.7696 / 0.7515 / 0.7552` | `0.5296 / 0.5289 / 0.5300 / 0.5297 / 0.5298` |
| `nk_cart` | `101 / 161 / 221` | `0.407921 / 0.407944 / 0.407950` | `0.769602 / 0.769643 / 0.769654` | `0.530042 / 0.530043 / 0.530043` |
| `n_omega` (dyn, `T=5e-3 Ω0`) | `28 / 40 / 56 / 76` | `0.147512 / 0.147511 / 0.147510 / 0.147510` | `0.390412 / 0.390373 / 0.390360 / 0.390354` | `0.377838 / 0.377871 / 0.377883 / 0.377888` |
| `cutoff_ratio` (`Λ/Ω0`) | `5.0 / 8.0 / 12.0 / 18.0` | `0.147510 / 0.147510 / 0.147510 / 0.147511` | `0.390358 / 0.390362 / 0.390364 / 0.390366` | `0.377884 / 0.377881 / 0.377879 / 0.377877` |
| Hartree `(nk, k_max)` | `(35,0.88) / (45,0.88) / (61,0.88) / (45,1.05)` | `u_out`: `121.35 / 121.21 / 121.41 / 119.80 meV` | `gap`: `67.48 / 67.28 / 67.42 / 66.44 meV` | — |

*(Note: `n=20, D=1.0, n_e=2.2` in `exp1_hartree_map.json` was an Anderson overshoot giving spurious `bk2=-0.21`; damped Hartree gives `u_out=212.1 meV`, `bk2=5.00`, `m1=1.202 > m0=0.173`.)*

---

## 5. Sources Opened & Checked

- Chou, Zhu, Sau & Das Sarma, *Phys. Rev. Lett.* **137**, 026001 (2026), [`arXiv:2512.23790`](https://arxiv.org/abs/2512.23790) (LaTeX source `arXiv_update.tex`, `Fig4.pdf`, `S1.pdf` opened).
- Ghazaryan, Holder, Berg & Serbyn, *Phys. Rev. B* **107**, 104502 (2023), [`arXiv:2211.02492`](https://arxiv.org/abs/2211.02492) (SWMc Hamiltonian & parameters opened).
- Chou & Das Sarma, *Pairing from dynamical screening in a single-flavor metal with Berry curvature* (Dec 9, 2026), [`arXiv:2612.15749`](https://arxiv.org/abs/2612.15749) (LaTeX source opened: $n=4$ dynamical chirality reversal, no $n>6$).
- Primeau, Zhang & Lin, *Quantum Geometry and Pair Breaking in Intra- and Intervalley Superconductivity of Rhombohedral Graphene* (Oct 10, 2026), [`arXiv:2610.14480`](https://arxiv.org/abs/2610.14480) (LaTeX source opened: $n=4$, Berry curvature / quantum metric & exact chiral-limit form factor).
- Sourounis & Oppeneer, *Phonon-Mediated Superconductivity near Phase Boundaries in Rhombohedral Multilayer Graphene* (Oct 13, 2026), [`arXiv:2610.18286`](https://arxiv.org/abs/2610.18286) (LaTeX source opened: $s$-wave only, $n=3\text{--}6$).
- Hua et al. (Jul 2026), [`arXiv:2607.06520`](https://arxiv.org/abs/2607.06520) (PDF extracted: R6G QM/QM′ SC quartet, $n=6$ only).
- Thick-stack experimental abstracts opened: [`arXiv:2605.17890`](https://arxiv.org/abs/2605.17890) (R7G, half-metal), [`arXiv:2507.18598`](https://arxiv.org/abs/2507.18598) (R8G/hBN-R7G, dual-surface semimetal), [`arXiv:2511.17423`](https://arxiv.org/abs/2511.17423) (R~13G, unpolarized side of spin transition), [`arXiv:2611.31861`](https://arxiv.org/abs/2611.31861) (hBN-R17G, valley-imbalanced spin-polarized), [`arXiv:2611.23232`](https://arxiv.org/abs/2611.23232) (VHS CDW/PDW RG).

## 6. Reproduce Commands

```bash
cd submission/PC-013945
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u validate_2512_23790.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u run_exp1_map.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u run_exp2_dynamic_and_ablation.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u run_exp3_checks.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u run_inf_clean.py
```

Outputs stored in `submission/PC-013945/`: `validation_2512_23790.json`, `exp1_hartree_map.json`, `exp1_linear_map.json`, `exp2_dynamic_results.json`, `exp2_ablations.json`, `exp2_inf_limit.json`, `exp2_inf_clean.json`, `exp2_sensitivity_and_holes.json`, `exp3_checks.json`.
