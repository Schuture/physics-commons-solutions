# Normal-state $\gamma$ hole pocket in pressurized bulk $\mathrm{La}_3\mathrm{Ni}_2\mathrm{O}_7$ (PC-012045)

## Summary and Verdict

**Verdict: `partial`.**

We do **not** claim an unconditional resolution for real pressurized bulk $\mathrm{La}_3\mathrm{Ni}_2\mathrm{O}_7$, because direct bulk high-pressure momentum-resolved probes (ARPES or quantum oscillations) are unavailable and full charge-self-consistent five-orbital+$p$ DFT+CDMFT / $GW$+CDMFT with dynamical $U(\omega)$ and in-plane nonlocal correlations lies beyond a single-core computation.

Within the canonical downfolded bilayer two-orbital ($e_g$) Wannier Hubbard models of pressurized bulk $\mathrm{La}_3\mathrm{Ni}_2\mathrm{O}_7$ ($P \approx 29.5\text{ GPa}$, $n = 3.0$ electrons per Ni dimer), however, we obtain a **controlled, cross-validated, quantitative map** of the $\gamma$-pocket Lifshitz transition using three independent paramagnetic solvers—self-consistent Hartree-Fock (HF), zero-bath-error two-site bilayer Rotationally Invariant Slave-Boson / Gutzwiller (RISB-dimer and RISB-single), and finite-temperature Exact-Diagonalization Cluster DMFT (ED-CDMFT up to $N_b=8$ bath orbitals, $M=12$ modes/spin, and single-site ED-DMFT up to $N_b=6$):

1. **Resolution of the single-site DMFT vs. dimer CDMFT contradiction:** Enforcing a site-local self-energy ($\Sigma_{z_+} = \Sigma_{z_-}$, as in single-site DFT+DMFT) keeps the $\gamma$ pocket **present** across all tested $U \in [0, 5.0]\text{ eV}$ ($n_z \approx 0.83\text{–}0.85$, $E_{z_+}(M)-\mu \approx +0.15\text{–}0.17\text{ eV}$). Allowing an interlayer self-energy ($\Sigma_{z_-} \neq \Sigma_{z_+}$) drives a sharp, positive-feedback Lifshitz transition (continuous in `Sakakibara2024` Table-1 model and in `Luo2023` for $J/U \le 0.125$ [`jump <= 0.0007 eV`], but **weakly first-order with a narrow bistability/coexistence window** in `Luo2023` for $J/U \ge 0.15$ [`jump = 0.026–0.129 eV`]) that suppresses $\gamma$ below $E_F$ once $U > U_c^\gamma(J/U, \Delta_{\mathrm{dc}}, t_{ij})$.
2. **Double-counting synergy and exact $J/U = 0.20$ triple point:** For the Kanamori interaction ($U' = U - 2J$), the static HF orbital shift is
   $$\Sigma_x^{\mathrm{HF}} - \Sigma_z^{\mathrm{HF}} = \frac{U - 5J}{2}(n_z - n_x),$$
   which **vanishes identically at $J/U = 0.20$**. At $J/U = 0.20$ in Luo et al. (2023), all three double-counting schemes (`none`, `hf_bare`, `hf_sc`) give identical equations and coincide to five decimal places on any fixed branch in RISB-dimer, yielding a **DC-invariant pure dynamical Lifshitz transition** at $U_c^\gamma \approx 3.85\text{–}3.88\text{ eV}$ at $n_k=40$ (narrow coexistence window $U \in [3.77, 3.90]\text{ eV}$: cold-start bisection gives $3.848$ for `none` and $3.877$ for `hf_bare`/`hf_sc`; weak-seed upper spinodal $3.903$; $n_k=96$ bisection $3.773\text{ eV}$, jump $0.058\text{ eV}$ — confirmed independently in `ED6(1,2,1,2)`: $+0.0029\text{ eV}$ at $U=3.70, J=0.74$ and $-0.0864\text{ eV}$ at $U=4.18, J=0.836$, bracketing $U_c^\gamma \approx 3.72\text{ eV}$). For realistic cRPA Hund's ratios $J/U \approx 0.15\text{–}0.162 < 0.20$, **static HF polarization alone** leaves $\gamma$ intact ($E_M = +0.117\text{ eV}$ at $U=3.7, J=0.6$), and **pure dynamical interlayer correlations alone** (`dc = hf_sc`) also leave $\gamma$ intact in Luo et al. (2023) ($+0.093\text{ eV}$ in RISB-dimer, $+0.070\text{ eV}$ in `ED6(1,2,1,2)`). Only their **nonlinear positive-feedback synergy** (`dc = none`: HF shifts $n_z$ upward by $\sim 0.036$, triggering a $2.5\times$ amplification of $\Delta\Sigma_{z_\pm}$ from $0.42$ to $1.04\text{ eV}$ in RISB and from $0.85$ to $1.72\text{ eV}$ in `ED6`) collapses $\gamma$ below $E_F$ at $U=3.7, J=0.6$ (`RISB`: $-0.035\text{ eV}$; `ED6`: $-0.060\text{ eV}$; `ED8`: $-0.086\text{ eV}$ [`err=6.6e-3`, `use_boltzmann=False`]) and $U=4.18, J=0.63$ (`RISB`: $-0.129\text{ eV}$; `ED6`: $-0.151\text{ eV}$). Moreover, subtracting HF double counting **reverses the sign of $dU_c^\gamma/d(J/U)$** (from positive under `none` to negative under `hf_sc`).
3. **Hyper-sensitivity to small hoppings ($t_2^x$, $t_4^{xz}$):** Truncating Luo et al. (2023) to nearest-neighbor hoppings (as in the Table-1-truncated model of Sakakibara et al. 2024; Table 1 lists "Important parameter values" from RESPACK and its full Wannier fit may contain unlisted longer-range hoppings) leaves the bare $M$-point energy within $17\text{ meV}$ ($+0.145$ vs $+0.161\text{ eV}$) yet raises bare $n_z$ by $\approx 0.02\text{–}0.024$, pushing $U_c^\gamma$ down by $\sim 1.1\text{–}2.1\text{ eV}$ so that $\gamma$ disappears **even with full `dc = hf_sc` subtraction** (Table-1-truncated `Sakakibara2024` at $U=3.7, J=0.6$: $-0.071\text{ eV}$ in RISB-dimer; `ED6(1,2,1,2)` gives $-0.156\text{ eV}$ with the caveat that `ED6 Sak hf_sc` is **unconverged**, `err=0.039`, doublet GS `[4,5,1]`, `fit_errs[0]=0.37`, `n_imp` sum `2.31` vs `3.00`, and `ED6 Sak none` gives $-0.375\text{ eV}$ with `err=0.0016`, `[4,5,1]`). Ablation ($n_k=40$) identifies $t_2^x$ ($-183\text{ meV}$ shift in `hf_sc`) and $t_4^{xz}$ ($-120\text{ meV}$ shift) as the dominant levers.
4. **Pressure revival (14.1–90 GPa):** Along an illustrative hydrostatic trajectory spanning the cRPA endpoints reported in Zhou et al. (`arXiv:2608.02261`: $U_{d_{z^2}} \approx 4.18\text{ eV}$ at $30\text{–}60\text{ GPa}$, $3.85\text{ eV}$ at $90\text{ GPa}$, $J_H \approx 0.63\text{ eV}$; intermediate values $3.95, 4.15, 4.00\text{ eV}$ and uniform `hop_scale` $0.96 \to 1.15$ are illustrative interpolations), `dc = none` dimer RISB finds $\gamma$ **absent** across superconducting pressures $14.1\text{–}45\text{ GPa}$ ($-0.129$ to $-0.087\text{ eV}$) and **reviving** above $\sim 55\text{–}60\text{ GPa}$ ($+0.026\text{ eV}$ at $60\text{ GPa}$, $+0.102\text{ eV}$ at $90\text{ GPa}$) as $U/W$ drops—bridging Ryee et al. (2024) at $29.5\text{ GPa}$ and Zhou et al. (2026) at higher pressure. With `dc = hf_sc`, $\gamma$ stays present across $14.1\text{–}90\text{ GPa}$.
5. **3D $I4/mmm$ interbilayer hopping and doping pinning:** By body-centered tetragonal $I4/mmm$ symmetry, the leading interbilayer hopping $t_{\mathrm{ib},1}^z$ between adjacent bilayers at $(\pm a/2, \pm a/2, \pm c/2)$ carries form factor $4\cos(k_x/2)\cos(k_y/2)e^{\pm i k_z c/2}$, which **vanishes identically at $M = (\pi, \pi)$**. Its only effect on $E_{z_+}(M)-\mu$ is an indirect $\mu$ shift of $-4$ to $-8\text{ meV}$ (for $t_{\mathrm{ib},1}^z = 0.02\text{–}0.04\text{ eV}$). Only a direct vertical $t_{\mathrm{ib},c}^z$ opens a $k_z$ dispersion of width $4t_{\mathrm{ib},c}^z$ at $M$ (creating a 3D closed pocket near $k_z=0$ in the marginal $U=3.7$ `dc=none` case, while leaving $U=4.18$ `dc=none` submerged at all $k_z$). In the $\gamma$-absent regime ($U=4.18$, `dc=none`), doped holes or electrons ($\delta = n - 3.0 \in [-0.20, +0.25]$) enter almost exclusively $d_{x^2-y^2}$, pinning $n_z \in [0.943, 0.964]$ and keeping $\gamma$ below $E_F$.

---

## 1. Literature Audit (Opened Primary Sources through Late 2026)

All references below were fetched and read directly in this session:

- **Luo et al., PRL 131, 126001 (2023)** [`arXiv:2305.15564`]: Tabulates the 4-orbital ($e_g$) Wannier tight-binding model (Table 1) and 11-orbital $d$-$p$ model (Table 2) for pressurized $\mathrm{La}_3\mathrm{Ni}_2\mathrm{O}_7$; $\gamma$ pocket present at bare level.
- **Sakakibara et al., PRL 132, 106002 (2024)** [`arXiv:2306.06039`]: Independent $I4/mmm$ ($P=29.5\text{ GPa}$) RESPACK Wannier model (Table 1 lists $\Delta E, t_\perp^z, t_1^z, t_1^x, t_3^{xz}$); $\gamma$ pocket present at bare level.
- **Gu et al. (2023)** [`arXiv:2306.07275`]: High-pressure bilayer $e_g$ model with $\alpha, \beta, \gamma$ pockets (cited as DFT baseline by Ryee et al. 2024).
- **Inoue, Yamakawa, Onari, Kontani, Commun. Phys. 9, 115 (2026)** [`arXiv:2503.12925`; `doi:10.1038/s42005-026-02511-z` (Nature URL returned HTTP 503; arXiv HTML opened)]: 29.5 GPa tetragonal tight-binding model without interbilayer hopping; $\gamma$ pocket present.
- **Shilenko & Leonov, PRB 108, 125105 (2023)** [`arXiv:2306.14841`]: Single-site DFT+DMFT; retains two electron pockets and the $d_{z^2}$ hole pocket at $M$.
- **Lechermann et al., PRB 108, L201121 (2023)** [`arXiv:2306.05121`]: Five-orbital Ni $3d$ + ligand DFT+DMFT (FLL DC, $U=10, J_H=1\text{ eV}$); retains flattened $\gamma$ pocket around $M$ at $T=80\text{ K}$ and notes non-2D warping of $\alpha$ and $\gamma$.
- **Christiansson, Petocchi, Werner, PRL 131, 206501 (2023)** [`arXiv:2306.07931`]: Static DFT+DMFT at $\beta=50\text{ eV}^{-1}$ ($\sim 232\text{ K}$) gives DFT-like occupations ($n_x=0.64, n_z=0.86$/Ni) for $U\in[3,5]\text{ eV}$; dynamical $U^{\mathrm{cRPA}}(\omega)$ shifts to $n_x=0.74, n_z=0.76$; suppressed-order $GW$+EDMFT shifts strongly to $n_x=0.16, n_z=1.34$/Ni (with in-plane stripe charge instability).
- **Ouyang et al., PRB 109, 115114 (2024)** [`arXiv:2311.10066`]: Single-site CT-HYB DFT+DMFT with exact DC at $T=80$ and $290\text{ K}$; retains hole pocket at $M$.
- **Ryee, Witt, Wehling, PRL 133, 096002 (2024)** [`arXiv:2310.17465`]: Two-site bilayer dimer CDMFT (CT-HYB, $U=3.7, J=0.6, U'=2.5\text{ eV}$, $T=1/145\text{ eV}\simeq 80\text{ K}$, 29.5 GPa, no DC subtraction, no $k_z$ hopping). Single-site DMFT gives $n_z\simeq 0.85$ and preserves $\gamma$; dimer CDMFT gives $n_z\simeq 0.93$, $\Sigma_{z_+}(i\omega_n) < \Sigma_{z_-}(i\omega_n)$ at low $\omega_n$, and eliminates $\gamma$. States HF shift $\operatorname{Re}\Sigma_{x_\pm}(i\omega_\infty)-\operatorname{Re}\Sigma_{z_\pm}(i\omega_\infty)\approx 0.1\text{ eV}$ does not alter FS topology.
- **Ryee, Witt, Sangiovanni, Wehling (2025/2026)** [`arXiv:2506.21480v3`]: Explicitly states the "three vs two FS pockets" controversy remains unresolved.
- **Zhou, Song, Lu (Aug 2026)** [`arXiv:2608.02261`]: Pressure-dependent cRPA + single-site CT-HYB DFT+DMFT (exact DC, $T=80\text{ K}$, $\beta=145\text{ eV}^{-1}$, $I4/mmm$, $14.1\text{–}90\text{ GPa}$). Finds cRPA $U_{d_{z^2}}$ peaking at $\approx 4.18\text{ eV}$ ($30\text{–}60\text{ GPa}$) and decreasing to $\approx 3.85\text{ eV}$ ($90\text{ GPa}$) with nearly constant $J_H \approx 0.63\text{ eV}$; predicts growth of the $\gamma$ pocket with pressure.
- **JPCM review** [`doi:10.1088/1361-648x/ae4155`]: Restates the $\alpha, \beta, \gamma$ band description and notes open correlation questions. *(Note: `doi:10.1093/nsr/nwaf373` returned HTTP 403 and was not read.)*

Web searches through late 2026 found no bulk high-pressure ARPES or quantum oscillation measurement resolving the $\gamma$ pocket, and no published two-site CDMFT/RISB study mapping the $(U, J/U, \Delta_{\mathrm{dc}}, t_2^x, t_4^{xz}, P, \delta, t_{\mathrm{ib}})$ Lifshitz boundary.

---

## 2. Models, Symmetries, and Double-Counting Formulation

### 2.1 Tight-binding Hamiltonians (`models.py`)

We work in the bonding/antibonding (BA) basis $(x_+, z_+, x_-, z_-)$ with $d_{\pm,m} = (d_{Am} \pm d_{Bm})/\sqrt{2}$ and filling $n = 3.0$ electrons per Ni dimer ($1.5$/Ni, $\mathrm{Ni}^{2.5+}$):
- **Model L (`Luo2023`, Table 1 of PRL 131, 126001 [2023], eV):** $t_1^x=-0.483$, $t_1^z=-0.110$, $t_2^x=0.069$, $t_2^z=-0.017$, $t_3^{xz}=0.239$, $t_4^{xz}=-0.034$, $t_\perp^x=0.005$, $t_\perp^z=-0.635$, $\epsilon^x=0.776$, $\epsilon^z=0.409$. Bare ($nk=48, T=0$): $\mu_0 = 0.000865\text{ eV}$, $n_x^{(0)} = 0.6622$, $n_z^{(0)} = 0.8373$, $E_{z_+}(M)-\mu_0 = +0.1451\text{ eV}$ ($nk=40, 80\text{ K}$: $+0.1438\text{ eV}$).
- **Model S (`Sakakibara2024`, Table 1 of PRL 132, 106002 [2024], eV):** $t_1^x=-0.491$, $t_1^z=-0.117$, $t_3^{xz}=-0.242$, $t_\perp^z=-0.664$, $\Delta E = \epsilon^x - \epsilon^z = 0.372$ (other entries zero as not tabulated in Table 1). Bare ($nk=48, T=0$): $n_x^{(0)} = 0.6456$, $n_z^{(0)} = 0.8544$, $E_{z_+}(M)-\mu_0 = +0.1612\text{ eV}$. *(Note: `models.py` at `nk=120` gives $n_z^{(0)}=0.8570, E_{z_+}(M)-\mu_0 = +0.1599\text{ eV}$ for Model S and $n_z^{(0)}=0.8368, +0.1441\text{ eV}$ for Model L.)*
- **3D $I4/mmm$ extension:** Nearest-neighbor interbilayer hopping to $(\pm a/2, \pm a/2, \pm c/2)$ adds $4 t_{\mathrm{ib},1}^z \cos(k_x/2)\cos(k_y/2)e^{\pm i k_z c/2}$ to $H_{AB}(\mathbf{k})$, yielding off-diagonal $\mp i\, 4t_{\mathrm{ib},1}^z \cos(k_x/2)\cos(k_y/2)\sin(k_z c/2)$ in the BA basis. Because it is odd under $k_z \to -k_z$, the local cluster Green's function remains strictly diagonal in $(x_+, z_+, x_-, z_-)$, and **at $M=(\pi,\pi)$ it vanishes identically**. Direct vertical interbilayer hopping $2 t_{\mathrm{ib},c}^z \cos(k_z c)$ is added as a bounding sensitivity test.

By exact $C_4$ symmetry ($V(\mathbf{k}) \propto \cos k_x - \cos k_y$ averages to zero) and bilayer mirror parity $P = (-1)^{N_{x_-} + N_{z_-}}$, the local cluster Green's function $G^{\mathrm{loc}}(i\omega_n)$, self-energy $\Sigma(i\omega_n)$, and RISB matrices $(\mathcal{R}, \Lambda, \Lambda^c)$ are strictly $4\times 4$ diagonal in the BA basis. At $M=(\pi,\pi)$, $V(\mathbf{k})=V'(\mathbf{k})=0$ identically, so the $\gamma$ band top is governed purely by $z_+$: $E_{z_+}(M, k_z) - \mu = T_z(M) + t_\perp^z + 2 t_{\mathrm{ib},c}^z \cos(k_z c) + \operatorname{Re}\Sigma_{z_+}(0) - \mu$.

### 2.2 Interaction and double counting (`fock.py`, `solvers.py`)

Each Ni site carries the rotationally invariant Slater-Kanamori interaction ($U' = U - 2J$, $J_{\mathrm{sf}} = J_{\mathrm{ph}} = J$, with density-density ablation $J_{\mathrm{sf}} = J_{\mathrm{ph}} = 0$). Transformed exactly to the BA basis (80 normal-ordered quartic terms), it conserves $(N_\uparrow, N_\downarrow, P)$ and matches direct site-basis exact diagonalization to $5\times 10^{-15}\text{–}1.8\times 10^{-14}\text{ eV}$ across sectors $(1,1), (2,1), (2,2), (3,1), (3,2)$ and reproduces the exact single-site $N=2$ multiplet $\{U'-J, U'+J, U-J, U+J\} = \{1.9, 3.1, 3.1, 4.3\}\text{ eV}$ at $U=3.7, J=0.6$.

In a single-shell $e_g$-only Wannier model, any orbital-independent DC shift (e.g., FLL, AMF, or nominal in a pure $e_g$ shell) is absorbed identically into $\mu$. The physically relevant DC ambiguity is therefore the **relative $x\text{--}z$ crystal-field shift** $\Delta_{\mathrm{dc}} \equiv \Sigma_x^{\mathrm{DC}} - \Sigma_z^{\mathrm{DC}}$:
- `none`: $\Sigma_m^{\mathrm{DC}} = 0$ (matches Ryee et al. 2024). Retains the full static HF shift $\Sigma_x^{\mathrm{HF}} - \Sigma_z^{\mathrm{HF}} = \frac{U-5J}{2}(n_z - n_x)$.
- `hf_bare`: subtracts $\Sigma_m^{\mathrm{HF}}[n_x^{(0)}, n_z^{(0)}]$ evaluated at bare DFT occupations.
- `hf_sc`: subtracts self-consistent $\Sigma_m^{\mathrm{HF}}[n_x, n_z]$ at interacting occupations, isolating **purely dynamical** orbital polarization and interlayer correlations.

*(Explicit $d\text{--}p$ DC sensitivity from Luo Table 2 11-orbital Löwdin downfolding, `lowdin_dp.py`, is also reported below.)*

---

## 3. Exact-Limit Verification of Solvers

All solvers were tested in `fock.py`, `verify_limits.py`, and direct inline checks:

| Test | Result |
|---|---|
| Site vs. BA Kanamori Hamiltonian | $\max|E_{\mathrm{site}} - E_{\mathrm{BA}}| \le 1.8\times 10^{-14}\text{ eV}$ across 5 sectors |
| Single-site $N=2$ Kanamori multiplet ($U=3.7, J=0.6$) | `[1.9, 3.1, 3.1, 4.3]` exact to $10^{-12}$ |
| $U=0$ limit (`HF`, `RISB-single`, `RISB-dimer`) | `err_mu`, `err_nz`, `err_eM` $\le 9\times 10^{-16}$ |
| $U=0$ limit (`ED-single`, `ED-dimer`, $80\text{ K}$) | $\max|\Sigma| \le 2.3\times 10^{-4}$ (`ED-single`: $8.8\times 10^{-6}$); `err_mu, err_eM` $\le 7.0\times 10^{-4}$ (Matsubara truncation $N_\omega=200$) |
| Half-filled 1-band Hubbard Gutzwiller ($n_k=48, \beta=10^4, U_c = 3.239967$) | $Z_{\mathrm{RISB}}$ matches $1-(U/U_c)^2$ to $7.33\times 10^{-15}$ ($U=0.5$), $2.77\times 10^{-12}$ ($1.0$), $2.22\times 10^{-15}$ ($2.0$), $2.14\times 10^{-9}$ ($2.8$) |
| Direct variational Gutzwiller energy min. (2-site Hubbard dimer, $U=1.0, t_{1z}=-0.25, t_\perp^z=-0.635$) | `RISB-dimer` root vs. direct constrained $E_{\mathrm{kin}} + E_{\mathrm{emb}}$ min: $\Delta^p_0 = 0.8847$ vs $0.8841$, $Z = 0.9549$ vs $0.9549$, $n_d = 0.8684$ vs $0.8678$ (tiny $6\times 10^{-4}$ offset from finite-$\beta$ entropy term omitted in $E_{\mathrm{kin}}$) |
| Exact DC-invariance theorem at $J/U = 0.20$ | `none`, `hf_bare`, `hf_sc` agree to **5 decimal places** across $U=3.7\text{–}4.5\text{ eV}$ (`eM_phys`: `+0.05613, +0.03537, -0.10025, -0.16099` on the continued branch) |

*Implementation notes:* (a) In `solve_ed_cdmft` / `_ed_impurity_green`, when `sector_hint is None` (iteration `it==0` only), spin-imbalanced doublet sectors `|nu - nd| = 1` are skipped; for all `it >= 1`, both doublet partners `(nu_gs±1, nu_gs)` and `(nu_gs, nu_gs±1)` are evaluated symmetrically to preserve SU(2). (b) In `solve_risb` with `dc_mode="hf_sc"`, `hf_self_energy` evaluates the static HF shift using the quasiparticle density `dp` rather than the physical impurity density `nd_imp` (at $U=3.7, J=0.6$, `none`, $n_z$ differs by `0.0016` between the two).

Note on RISB cluster occupations: in cluster RISB, the physical occupation $\langle d_l^\dagger d_l\rangle_\Phi$ differs from the quasiparticle (Luttinger) occupation $\Delta_l^p = 1 - \langle f_l^\dagger f_l\rangle_\Phi$ because incoherent Hubbard-band weight transfers from bonding $z_+$ to antibonding $z_-$ (checked directly in the 2-site Hubbard dimer, where $\Delta_{z_+}^p$ increases while $\langle d_{z_+}^\dagger d_{z_+}\rangle$ decreases as $U$ grows). Reported `n_z` and `eM_phys` use the Luttinger/quasiparticle density $\Delta_l^p$ and pole condition $E_{z_+}^{\mathrm{phys}}(M) - \mu = \epsilon_t(M) + (\Lambda_{z_+} - \mu)/Z_{z_+}$ governing the Fermi-surface crossing.

---

## 4. Convergence Tables

### 4.1 $k$-mesh and temperature convergence (`RISB-dimer`, Luo 2023, $U=3.7, J=0.6$, `dc=none`)

| $n_k$ | $n_z$ | $\Delta\Sigma_{z_\pm}$ (eV) | $E_M^{\mathrm{phys}}$ (eV) | $E_M^{\mathrm{QP}}$ (eV) | `err` | $\gamma$ |
|---:|---:|---:|---:|---:|---:|:---:|
| 16 | 0.94539 | 1.04088 | $-0.05987$ | $-0.04321$ | $4.9\times 10^{-11}$ | No |
| 24 | 0.94570 | 1.06270 | $-0.03984$ | $-0.02883$ | $1.8\times 10^{-12}$ | No |
| 32 | 0.94607 | 1.05830 | $-0.03477$ | $-0.02513$ | $5.2\times 10^{-11}$ | No |
| 48 | 0.94552 | 1.04307 | $-0.03529$ | $-0.02547$ | $7.9\times 10^{-13}$ | No |
| 64 | 0.94569 | 1.04816 | $-0.03555$ | $-0.02567$ | $4.5\times 10^{-11}$ | No |
| **96** | **0.94566** | **1.04712** | **$-0.03547$** | **$-0.02561$** | $9.4\times 10^{-12}$ | **No** |

$E_M^{\mathrm{phys}}$ is converged to $< 0.3\text{ meV}$ from $n_k=48$ to $96$.

Temperature sweep (`RISB-dimer`, $n_k=48$, $U=3.7, J=0.6$, `dc=none`):
- $\beta = 20\text{ eV}^{-1}$ ($580\text{ K}$): $n_z = 0.90680$, $\Delta\Sigma_{z_\pm} = 0.61882$, $E_M^{\mathrm{phys}} = +0.01404\text{ eV}$ ($\gamma$ thermally revived).
- $\beta = 50$ ($232\text{ K}$): $n_z = 0.93384$, $\Delta\Sigma_{z_\pm} = 0.89962$, $E_M^{\mathrm{phys}} = -0.00871\text{ eV}$ ($\gamma$ absent).
- $\beta = 145$ ($80\text{ K}$): $n_z = 0.94552$, $\Delta\Sigma_{z_\pm} = 1.04307$, $E_M^{\mathrm{phys}} = -0.03529\text{ eV}$.
- $\beta = 300$ ($39\text{ K}$): $n_z = 0.94558$, $\Delta\Sigma_{z_\pm} = 1.04448$, $E_M^{\mathrm{phys}} = -0.03647\text{ eV}$.
- $\beta = 1000$ ($12\text{ K}$): $n_z = 0.94544$, $\Delta\Sigma_{z_\pm} = 1.04155$, $E_M^{\mathrm{phys}} = -0.03585\text{ eV}$.

Forward/backward continuation across $U = 3.20\text{–}4.00\text{ eV}$ ($J/U=0.6/3.7$, `dc=none`, step `0.05 eV`) showed no hysteresis at that step size (steep jump between $U=3.55$: $+0.0401\text{ eV}, n_z=0.9154$ and $U=3.60$: $-0.0131\text{ eV}, n_z=0.9437$). However, fine bisection (`fix_risb_pd.py`, `tol_u = 0.002–0.005 eV`) reveals a **weakly first-order discontinuous jump** in `Luo2023` for $J/U \ge 0.15$ (`jump = 0.0255 eV` at $J/U=0.162$, $0.0575\text{–}0.0686\text{ eV}$ at $J/U=0.200$, $0.1286\text{ eV}$ at $J/U=0.250$ `none`), with a narrow **bistability/coexistence window** confirmed explicitly at $J/U=0.200, n_k=40$: at $U=3.86$ and $3.87\text{ eV}$, weak- and strong-coupling seeds converge to distinct roots (`+0.0239 / -0.0382 eV` and `+0.0257 / -0.0403 eV`, `diff = 0.062–0.066 eV`; weak-seed upper spinodal $U_c^+ = 3.903\text{ eV}$). By contrast, `Sakakibara2024` (Table 1) and `Luo2023` for $J/U \le 0.125$ are continuous (`jump <= 0.0007 eV`).

### 4.2 ED-CDMFT bath convergence ($N_b = 0, 4, 6, 8$; $M = 4, 8, 10, 12$ modes/spin)

Benchmark `Luo2023`, $T = 80\text{ K}$ ($\beta = 145\text{ eV}^{-1}$), $n_k = 32$, full Kanamori interaction (`ed_results.json`, `ed_final_summary.json`):

| Solver / Bath | Case | $n_x$ | $n_z$ | $Z_{(x+,z+,x-,z-)}$ | $\Delta\Sigma_{z_\pm}(0)$ | $E_M(0)$ (eV) | $\operatorname{Re}G_{z_+}(M,i\omega_0)$ | `err` / GS sector | $\gamma$ |
|---|---|---:|---:|---|---:|---:|---:|---|:---:|
| `ED-single(2,2)` | U3.7, `none` | 0.655 | 0.845 | `[0.47, 0.28]` | 0.000 | $+0.1572$ | $-5.14$ | $6.1\times 10^{-3}$ / `[2,2]` | Yes |
| `ED-single(3,3)` | U3.7, `none` | 0.664 | 0.836 | `[0.41, 0.26]` | 0.000 | $+0.1643$ | $-4.86$ | $4.5\times 10^{-3}$ / `[4,4]` | Yes |
| `RISB-single` | U3.7, `none` | 0.668 | 0.832 | `[0.79, 0.68]` | 0.000 | $+0.1538$ | — | $<10^{-10}$ | Yes |
| `HI(0,0,0,0)` | U3.7, `none` | 0.506 | 0.994 | `[0.92,0.58,0.92,0.46]` | $+3.395$ | $-1.5786$ | $+0.63$ | $4.5\times 10^{-4}$ / `[1,1,0]` | No |
| `ED4(1,1,1,1)` | U3.7, `none` | 0.546 | 0.954 | `[0.29,0.38,0.34,0.25]` | $+2.023$ | $-0.2937$ | $+3.25$ | $2.9\times 10^{-2}$ / `[2,3,1]` | No |
| `ED6(2,1,2,1)` | U3.7, `none` | 0.549 | 0.951 | `[0.47,0.49,0.53,0.23]` | $+2.111$ | $-0.2605$ | $+3.73$ | $3.9\times 10^{-3}$ / `[3,3,0]` | No |
| `ED6(1,2,1,2)` | U3.7, `none` | 0.560 | 0.940 | `[0.43,0.40,0.61,0.21]` | $+1.717$ | $-0.0605$ | $+9.14$ | $9.4\times 10^{-4}$ / `[5,5,0]` | No |
| **`ED8(2,2,2,2)`** | **U3.7, `none`** | **0.563** | **0.937** | **`[0.46,0.40,0.53,0.21]`** | **$+1.609$** | **$-0.0855$** | **$+8.32$** | $6.6\times 10^{-3}$ / `[5,5,0]` | **No** |
| `RISB-dimer` | U3.7, `none` | 0.554 | 0.946 | `[0.82,0.72,0.82,0.67]` | $+1.043$ | $-0.0353$ | — | $7.9\times 10^{-13}$ | No |
| `ED4(1,1,1,1)` | U3.7, `hf_sc` | 0.556 | 0.944 | `[0.35,0.39,0.16,0.17]` | $+2.226$ | $-0.1210$ | $+6.77$ | $4.2\times 10^{-3}$ / `[2,3,1]` | No* |
| **`ED6(1,2,1,2)`** | **U3.7, `hf_sc`** | **0.614** | **0.886** | **`[0.53,0.44,0.62,0.21]`** | **$+0.847$** | **$+0.0699$** | **$-9.58$** | $8.5\times 10^{-4}$ / `[5,5,0]` | **Yes** |
| `RISB-dimer` | U3.7, `hf_sc` | 0.630 | 0.870 | — | $+0.419$ | $+0.0931$ | — | $<10^{-10}$ | Yes |
| **`ED6(1,2,1,2)`** | **U4.18, `none`** | **0.557** | **0.943** | **`[0.38,0.35,0.57,0.19]`** | **$+2.005$** | **$-0.1508$** | **$+5.66$** | $9.5\times 10^{-4}$ / `[5,5,0]` | **No** |
| `RISB-dimer` | U4.18, `none` | 0.552 | 0.948 | — | $+1.328$ | $-0.1284$ | — | $<10^{-10}$ | No |
| **`ED6(1,2,1,2)`** | **U4.18, `hf_sc`** | **0.615** | **0.885** | **`[0.49,0.39,0.58,0.16]`** | **$+0.996$** | **$+0.0666$** | **$-8.77$** | $9.8\times 10^{-4}$ / `[5,5,0]` | **Yes** |
| `RISB-dimer` | U4.18, `hf_sc` | 0.625 | 0.875 | — | $+0.517$ | $+0.0863$ | — | $<10^{-10}$ | Yes |
| `ED6(1,2,1,2)` | U3.7, $J=0.74$ | 0.580 | 0.920 | `[0.38,0.36,0.56,0.11]` | $+1.894$ | $+0.0029$ | $-0.90$ | $1.0\times 10^{-3}$ / `[5,5,0]` | Yes |
| `ED6(1,2,1,2)` | U4.18, $J=0.836$ | 0.574 | 0.926 | `[0.28,0.30,0.49,0.09]` | $+2.607$ | $-0.0864$ | $+6.77$ | $8.8\times 10^{-4}$ / `[5,5,0]` | No |
| `ED6(1,2,1,2)` | Sak. U3.7, `none` | 0.555 | 0.945 | `[0.57,0.42,0.32,0.37]` | $+1.471$ | $-0.3749$ | $+2.62$ | $1.6\times 10^{-3}$ / `[4,5,1]` | No |
| `ED6(1,2,1,2)` | Sak. U3.7, `hf_sc` | 0.570 | 0.930 | `[0.57,0.41,0.34,0.32]` | $+1.378$ | $-0.1556$ | $+5.76$ | $3.9\times 10^{-2}$ / `[4,5,1]` | No |

*Bath-fit & convergence note:* `ED4(1,1,1,1)` places only 1 bath pole per orbital, yielding an odd-electron doublet GS `[2,3,1]` and spuriously suppressing $\gamma$ even for `dc=hf_sc` (marked `No*`). Upgrading to 2 bath poles for $z_\pm$ in `ED6(1,2,1,2)` restores the closed-shell singlet GS `[5,5,0]` in all Luo2023 runs, cuts the $z_+$ bath-fit error to $4\times 10^{-4}\text{–}3.5\times 10^{-3}$ ($z_-$ to $0.008$), and matches zero-bath `RISB-dimer` within $18\text{–}25\text{ meV}$ across all four Luo `(U, dc)` benchmarks. Residual caveats in `ED6(1,2,1,2)`: (i) the 1-pole `x+` bath retains `fit_err = 0.26–0.29`, giving an impurity particle-number deficit (`n_imp` sum `2.72` vs `3.00` in Luo U3.7 `none`) and exaggerated `d_sig_x_pm_iw0 = -0.255 eV` (vs RISB `-0.025` / `ED6(2,1,2,1)` `-0.035`); (ii) **`ED6 Sak U3.7 J0.6 hf_sc` is unconverged** (`err=0.039`, doublet GS `[4,5,1]`, `fit_errs[0]=0.37`, `n_imp` sum `2.31` vs `3.00`, `-0.1556` vs RISB `-0.0713 eV`), and `ED6 Sak none` is slightly above tol (`err=0.0016`, `[4,5,1]`, `-0.3749` vs RISB `-0.2195 eV`). Upgrading further to `ED8(2,2,2,2)` ($M=12$, peak RSS `887 MB`, `use_boltzmann=False`, 8 iters, `err=6.6e-3`, unconverged below `2e-3` tol) cuts the $x_\pm$ bath-fit errors by $4\times$ (`[0.287, 0.0006, 0.1285, 0.0081]` $\to$ `[0.0773, 0.0006, 0.0363, 0.0067]`) and raises `n_imp(x+)` from $0.21$ to $0.39$, while keeping $n_z$ ($0.940 \to 0.937$), $Z_{z_+}$ ($0.40 \to 0.40$), $Z_{z_-}$ ($0.21 \to 0.21$), and $E_M(0)$ ($-0.0605 \to -0.0855\text{ eV}$, $\gamma$ absent) tightly consistent.

*(Note: in `ED4` at `weight_pow=0.0`, uniform Matsubara weighting under-fits $\omega_0=0.0217\text{ eV}$ and failed to converge, `err=7.2`; `weight_pow=1.0` was used throughout. Also full Kanamori vs. density-density differs by only $1.2\text{ meV}$ in RISB-dimer and $60\text{ meV}$ in unconverged `ED4`—both give $\gamma$ absent at $U=3.7, J=0.6$, `none`.)*

---

## 5. Main Results

![2D (U, J/U) phase diagram](fig1_phase_diagram.png)

### 5.1 Critical $U_c^\gamma(J/U)$ phase boundaries (`RISB-dimer`, cold-start bisection, $n_k=40, \beta=145\text{ eV}^{-1}$, 0 unconverged points)

All 6 previously unconverged `Luo2023` grid points were repaired (`err <= 3.7e-12`, 0 unconverged entries remaining in `risb_results.json`), and $U_c^\gamma(J/U)$ was determined by exact bisection (`tol_u = 0.002–0.005 eV`) instead of coarse linear interpolation:

| $J/U$ | Luo `none` | Luo `hf_bare` | Luo `hf_sc` | Sak. `none` | Sak. `hf_sc` |
|---:|---:|---:|---:|---:|---:|
| 0.050 | $2.919\text{ eV}$ | $>5.5$ | $>5.5$ | $2.091\text{ eV}$ | $>5.5$ |
| 0.100 | $3.230\text{ eV}$ | $>5.5$ | $>5.5$ | $2.220\text{ eV}$ | $>5.5$ |
| 0.125 | $3.419\text{ eV}$ | $5.183\text{ eV}$ | $>5.5$ | $2.296\text{ eV}$ | $4.193\text{ eV}$ |
| 0.150 | $3.538\text{ eV}$* | $4.412\text{ eV}$* | $>5.5$ | $2.386\text{ eV}$ | $3.290\text{ eV}$ |
| 0.162 | $3.585\text{ eV}$* | $4.216\text{ eV}$* | $5.202\text{ eV}$* | $2.439\text{ eV}$ | $3.060\text{ eV}$ |
| 0.180 | $3.682\text{ eV}$* | $4.015\text{ eV}$* | $4.381\text{ eV}$* | $2.526\text{ eV}$ | $2.817\text{ eV}$ |
| **0.200** | **$3.848\text{ eV}$*** | **$3.877\text{ eV}$*** | **$3.877\text{ eV}$*** | **$2.630\text{ eV}$** | **$2.630\text{ eV}$** |
| 0.220 | $4.038\text{ eV}$* | $3.778\text{ eV}$* | $3.527\text{ eV}$* | $2.751\text{ eV}$ | $2.493\text{ eV}$ |
| 0.250 | $4.685\text{ eV}$* | $3.749\text{ eV}$* | $3.226\text{ eV}$* | $2.981\text{ eV}$ | $2.349\text{ eV}$ |

*\*Discontinuous first-order jump in `Luo2023` for $J/U \ge 0.15$ (`jump = 0.019–0.129 eV`). At $J/U = 0.200$, the equations for `none`, `hf_bare`, and `hf_sc` are algebraically identical; cold-start bisection lands at $3.848$ (`none`) vs. $3.877$ (`hf_bare`/`hf_sc`) inside the narrow bistability window ($U \in [3.77, 3.90]\text{ eV}$; weak-seed upper spinodal $3.903\text{ eV}$). High-resolution $n_k=96$ bisection gives `Luo J/U=0.200`: $3.773\text{ eV}$ (identical for `none` and `hf_sc`, `jump = 0.058 eV`), `Luo J/U=0.162 none`: $3.577\text{ eV}$ (`jump = 0.023 eV`), `Sak J/U=0.162 none`: $2.435\text{ eV}$ (`jump = 0.0003 eV`), and `Sak J/U=0.162 hf_sc`: $3.056\text{ eV}$ (`jump = 0.0002 eV`).*

For the continuous crystal-field/DC shift sweep (`dc_mode='hf_sc'` plus $\Delta_{\mathrm{dc}} = \Sigma_x^{\mathrm{DC}} - \Sigma_z^{\mathrm{DC}}$ in Luo 2023), $\gamma$ disappears for $\Delta_{\mathrm{dc}} < -0.1159\text{ eV}$ ($U=3.7, J=0.6$) and $\Delta_{\mathrm{dc}} < -0.1096\text{ eV}$ ($U=4.18, J=0.63$).

![Matsubara self-energy Re Sigma_l(iwn)](fig2_self_energy.png)

### 5.2 Luo 2023 vs. Sakakibara 2024 Table-1-truncated ablation ($U=3.7, J=0.6$, `RISB-dimer`, $n_k=40$)

*Note: Table 1 of Sakakibara et al. (PRL 132, 106002, 2024; `arXiv:2306.06039`) lists "Important parameter values" from RESPACK; its full Wannier model may include unlisted longer-range hoppings, so `Sakakibara2024` here denotes the Table-1-truncated model. Bare values use $n_k=48$; correlated values use $n_k=40$ (at $n_k=96$, `Luo none` is $-0.0355\text{ eV}$ and `Sakakibara none` is $-0.2280\text{ eV}$).*

| Model variant | Bare $n_z$ | Bare $E_M$ (eV) | `none` $E_M$ (eV) | `hf_sc` $E_M$ (eV) |
|---|---:|---:|---:|---:|
| `Luo2023` (full) | 0.8373 | $+0.1451$ | $-0.0378$ | $+0.0930$ |
| `Luo + t_perp_z = -0.664` | 0.8452 | $+0.1314$ | $-0.0625$ | $+0.0842$ |
| `Luo + t2x = 0` | 0.8614 | $+0.1286$ | $-0.2494$ | $-0.0901$ |
| `Luo + t2z = 0` | 0.8369 | $+0.2003$ | $+0.1064$ | $+0.1586$ |
| `Luo + t2x = t2z = 0` | 0.8599 | $+0.1853$ | $-0.1761$ | $-0.0146$ |
| `Luo + t4xz = 0` | 0.8341 | $+0.1128$ | $-0.1616$ | $-0.0266$ |
| `Luo + t2=t4=tpx=0, tpz=-0.664` | 0.8589 | $+0.1406$ | $-0.2531$ | $-0.1045$ |
| `Sakakibara2024` (Table 1) | 0.8544 | $+0.1612$ | $-0.2195$ | $-0.0713$ |

### 5.3 Hydrostatic pressure trajectory, doping/O-vacancies, and 3D $I4/mmm$ hopping

![Pressure trajectory and doping sensitivity](fig3_pressure_doping.png)

**cRPA pressure trajectory (illustrative interpolation spanning `Zhou et al. 2026` endpoints: HTML text reports $U_{d_{z^2}} \approx 4.18\text{ eV}$ at $30\text{–}60\text{ GPa}$, $3.85\text{ eV}$ at $90\text{ GPa}$, and $J_H \approx 0.63\text{ eV}$; intermediate values $3.95, 4.15, 4.00\text{ eV}$ and uniform `hop_scale` $0.96\to 1.15$ are illustrative interpolations not tabulated verbatim in the HTML text; `RISB-dimer` vs `RISB-single`):**

| $P$ (GPa) | $U$ (eV) | `hop_scale` | Dimer `none` $E_M$ | Dimer `hf_sc` $E_M$ | Single `none` $E_M$ |
|---:|---:|---:|---:|---:|---:|
| 14.1 | 3.95 | 0.96 | $-0.1286$ (No) | $+0.0801$ (Yes) | $+0.1449$ (Yes) |
| 30.0 | 4.18 | 1.00 | $-0.1307$ (No) | $+0.0930$ (Yes) | $+0.1518$ (Yes) |
| 45.0 | 4.18 | 1.04 | $-0.0874$ (No) | $+0.1032$ (Yes) | $+0.1603$ (Yes) |
| 60.0 | 4.15 | 1.08 | $+0.0259$ (Yes) | $+0.1147$ (Yes) | $+0.1691$ (Yes) |
| 75.0 | 4.00 | 1.12 | $+0.0849$ (Yes) | $+0.1286$ (Yes) | $+0.1787$ (Yes) |
| 90.0 | 3.85 | 1.15 | $+0.1019$ (Yes) | $+0.1429$ (Yes) | $+0.1862$ (Yes) |

**3D $I4/mmm$ interbilayer hopping (`RISB-dimer`, $n_k=28, n_{k_z}=12$):**
- $U=3.7$, `none`: $t_{\mathrm{ib},1}^z = 0.02, 0.04\text{ eV}$ ($t_{\mathrm{ib},c}^z = 0$) shifts $E_M$ slightly downward from $-0.0340$ to $-0.0384, -0.0403\text{ eV}$ (flat in $k_z$). Adding $t_{\mathrm{ib},c}^z = 0.02\text{ eV}$ opens $[-0.0475, +0.0325]\text{ eV}$ (3D closed pocket around $k_z=0$).
- $U=4.18$, `none`: even $t_{\mathrm{ib},1}^z = t_{\mathrm{ib},c}^z = 0.04\text{ eV}$ leaves $[-0.2134, -0.0534]\text{ eV}$ ($\gamma$ absent at all $k_z$).
- $U=4.18$, `hf_sc`: all tested $t_{\mathrm{ib}} \le 0.04\text{ eV}$ stay positive ($[+0.0044, +0.1644]\text{ eV}$).

**11-orbital $d\text{--}p$ double-counting sensitivity (`lowdin_dp.py`, Luo Table 2, `no_pp`):**
Omitting $p\text{--}p$ terms reproduces Table 1 hoppings to $1\text{–}3\%$ ($t_\perp^z=-0.615, t_1^x=-0.496, t_1^z=-0.113, t_3^{xz}=+0.237\text{ eV}$). Shifting $\epsilon_d - \epsilon_p$ by $\delta\epsilon_d = \pm 1\text{ eV}$ yields slopes $d\Delta E_{\mathrm{eff}}/d\epsilon_d = -0.0356$ and $d(E_{z_+}(M)-\epsilon_x^{\mathrm{eff}})/d\epsilon_d = +0.0872$ (and $dt_\perp^z/d\epsilon_d = +0.1433$). *(Including $t_4=-0.577$ with an inferred $p_x\text{--}p_y$ phase sign gives $t_1^x=-0.887\text{ eV}$, overshooting Table 1, so only `no_pp` is used as a semi-quantitative bound.)*

---

## 6. Limitations and What Remains Open

1. **Double counting and full $d\text{--}p$ / charge self-consistency:** Our strongest result is that at $J/U \approx 0.15\text{–}0.162$ in Luo (2023), $\gamma$ is **absent** without HF subtraction (`dc=none`) and **present** with HF subtraction (`dc=hf_sc`). Resolving which effective crystal field applies to real bulk $\mathrm{La}_3\mathrm{Ni}_2\mathrm{O}_7$ requires charge-self-consistent 5-orbital+$p$ DFT+CDMFT or double-counting-free $GW$+CDMFT (extending Christiansson et al. 2023 to the paramagnetic dimer with dynamical screening).
2. **In-plane nonlocal correlations and $U(\omega)$:** Two-site dimer CDMFT captures the dominant interlayer self-energy ($\Sigma_{z_-}-\Sigma_{z_+}$) but omits in-plane spin/stripe fluctuations (e.g., $\mathbf{Q} = (\pi, \pm\delta)$ seen in $GW$+EDMFT) and frequency-dependent screening $U(\omega)$.
3. **Model truncation sensitivity:** Because $t_2^x$ and $t_4^{xz}$ shift the correlated $E_M$ by $120\text{–}183\text{ meV}$, pressure-resolved *ab initio* full-range Wannier Hamiltonians (including actual $t_{\mathrm{ib},c}^z(P)$) are required rather than uniform `hop_scale`.
4. **Finite bath & `ED8` scope:** `ED6(1,2,1,2)` keeps residual bath-fit errors of $0.26\text{–}0.29$ on $x_+$ ($0.0004\text{–}0.0035$ on $z_+$); `ED8(2,2,2,2)` ($M=12$, `use_boltzmann=False`, 8 iters) was completed only for `U=3.7, J=0.6, dc=none` (confirming `x±` errors drop $4\times$ while $E_M$ stays $-0.0855\text{ eV}$).
5. **Direct experiment:** Bulk high-pressure ARPES or quantum oscillations (and precision Hall/thermopower modeling) remain necessary for definitive experimental verification.

---

## 7. Files and Reproduction

All scripts and data reside in `submission/PC-012045/`:
- `models.py` — Luo (2023) & Sakakibara (2024) TB models, 3D $I4/mmm$ $k_z$ terms, irreducible BZ grids.
- `fock.py` — Exact BA-basis Kanamori Hamiltonian, parity-decomposed Fock sector builder, Lanczos continued fraction.
- `solvers.py` — `solve_hf`, `solve_risb` (`single` & `dimer`), and `solve_ed_cdmft` (`single` & `dimer`, $N_b=0,4,6,8$).
- `verify_limits.py` — Exact $U=0$, Gutzwiller, and benchmark checks.
- `run_risb_study.py` $\to$ `risb_results.json` (~12 min, 1 core).
- `lowdin_dp.py` $\to$ `lowdin_dp_results.json` (<1 s, 1 core).
- `run_ed_study.py` $\to$ `ed_results.json` (~25 min, 1 core).
- `run_ed_final.py` / `ed_final_summary.json` (8 `ED6` + `ED8 #1` archive from run, 887 MB peak RSS).
- `save_fig2_sigma.py` $\to$ `ed_sigma_curves.json` (~8 min, 1 core).
- `make_plots.py` $\to$ `fig1_phase_diagram.png`, `fig2_self_energy.png`, `fig3_pressure_doping.png`.
- `reproduce_all.sh` — Full single-core reproduction command (`bash submission/PC-012045/reproduce_all.sh`).
