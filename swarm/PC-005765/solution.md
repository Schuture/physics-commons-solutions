# Non-Ideal Magnetic Coupling in the Ionized Surroundings of Population III Protostars (`PC-005765`)

**Verdict:** `partial` (rigorous coupled radiative-chemistry Elsasser mapping across the Pop III disk parameter space + exact linear Hall–AD–Ohmic MRI dispersion analysis + controlled 2D axisymmetric stratified shearing-box MHD vs. NIMHD simulations with explicit $\eta_{\rm num}$ audit; full 3D non-axisymmetric global RMHD with dynamically coupled lithium chemistry and self-consistent jet launching remains beyond CPU scope).

---

## Executive Summary

We directly test whether Ohmic resistivity, ambipolar diffusion (AD), and the Hall effect alter magnetic coupling, disk structure, and angular-momentum transport around radiating Population III protostars when lithium chemistry and stellar EUV/LW/`5.39–13.6 eV` Li I photoionization are included:

1. **Reconciling Meziani et al. (2026, `arXiv:2602.02953`) and Nakauchi, Omukai & Susa (2019, `arXiv:1904.08336`):**
   - At `2602.02953`'s warm, weakly magnetized inner-disk conditions ($r=10\,\mathrm{au}$, $T=8000\,\mathrm{K}$, $n_{\rm H}=10^{12}\,\mathrm{cm}^{-3}$, $y_e=10^{-4}$, $\beta=10^9$), we reproduce $t_{\rm NI}^{\rm O,H,A}(l=r)/t_{\rm dyn} = (1.74\times 10^{12},\, 8.72\times 10^{13},\, 4.99\times 10^{17})$, matching their reported $>(10^{10}, 10^6, 10^7)$. Evaluating at the scale height $l=H$ lowers these by $(r/H)^2 = 45.4\times$ to $(3.84\times 10^{10},\, 1.92\times 10^{12},\, 1.10\times 10^{16})$, still solidly ideal in the hot ionized inner disk.
   - However, **two omissions** in `2602.02953` change the regime dramatically outside the hot inner disk ($r\sim 10\text{–}2000\,\mathrm{au}$, $T\sim 300\text{–}1600\,\mathrm{K}$, moderate $\beta=1\text{–}10^4$): (i) `2602.02953` omits lithium completely from its chemical network, and (ii) using $l=r$ masks local MHD scales ($H$ and $\lambda_{\rm MRI}$).
   - Our 15-species minimal network reproduces Nakauchi et al. (2019) Figs. 2b/3/8 in one-zone collapse: $\mathrm{Li}^+$ dominates positive charge across $n_{\rm H}=10^8\text{–}10^{18}\,\mathrm{cm}^{-3}$, thermal Li photoionization raises $y_e$ by **$6.3\times$–$17.5\times$** at $n_{\rm H}=10^{15}\text{–}10^{17}\,\mathrm{cm}^{-3}$, and omitting Li drops $y_e$ by **$325\times$** ($10^{10}$), **$2,660\times$** ($10^{12}$), **$1.86\times 10^4\times$** ($10^{14}$), and **$1.95\times 10^5\times$** ($10^{16}\,\mathrm{cm}^{-3}$).

2. **Sub-question 1A — Disk Elsasser maps & 5-toggle ablation (`r = 1–2000 au`, `z/H = 0–4`):**
   - **Omitting Li (`T1`/`T3` vs. `T5`):** Catastrophic in the cooler molecular disk at $\beta = 100$: midplane $\Lambda_{\rm AD}$ collapses by **$2,400\text{–}5,000\times$** ($1.04\text{–}1.14 \to 2.29\times 10^{-4}\text{–}4.30\times 10^{-4}$), $|\Lambda_{\rm H}|$ by **$1.3\times 10^5\text{–}4.4\times 10^5\times$** ($3.12\text{–}20.1 \to 2.46\times 10^{-5}\text{–}4.62\times 10^{-5}$), and $\Lambda_{\rm O}$ by **$6.0\times 10^5\text{–}1.7\times 10^6\times$** ($206\text{–}249 \to 1.22\times 10^{-4}\text{–}4.12\times 10^{-4}$). The decoupled disk fraction $f_{\Lambda<1}$ jumps from **`0.19` to `0.72–0.73`** (midplane `m_{\Lambda<1}` from **`0.00` to `0.75–0.80`**, and `0.90` at $\beta=10^4$).
   - **With Li included (`T2`/`T4`/`T5`):** At $t_{\rm age}=30\,\mathrm{kyr}$, **most of the dense midplane stays marginally coupled to coupled** (`m_{\Lambda<1} = 0.00`, $\min_{\rm mid}\Lambda_{\rm AD} = 1.04\text{–}1.14$, $\min_{\rm mid}|\Lambda_{\rm H}| = 3.12\text{–}20.1$, $\min_{\rm mid}\Lambda_{\rm O} = 206\text{–}249$ at $\beta=100$ for $M_*=27\,M_\odot$, $\dot{M}=10^{-3}\,M_\odot\,\mathrm{yr}^{-1}$). Non-ideal decoupling ($\Lambda_{\rm AD} \approx 0.047\text{–}0.088$, $|\Lambda_{\rm H}| \approx 1.1\text{–}4.9$) concentrates in the outer tenuous flared disk ($r \approx 300\text{–}2000\,\mathrm{au}$, $z/H \approx 1.5\text{–}4.0$), covering **`18–29%`** of grid cells across $\beta = 10\text{–}10^4$ (plus a narrow thermal-Li recombination notch near $r\approx 15.3\,\mathrm{au}$, $n_{\rm H}\approx 2.6\times 10^{14}\,\mathrm{cm}^{-3}$, $T\approx 1584\,\mathrm{K}$ resolved by $40\times 17$ refinement where $\min_{\rm mid}|\Lambda_{\rm H}|$ dips to `7.05` at $\beta=100$, i.e., `0.70` at $\beta=10^4$).
   - **Role of stellar `5.39–13.6 eV` Li I photoionization (`T5` vs. `T4`) — crucial geometric finding:** Along **radial grazing rays** through the midplane ($z/H \le 2$), the inner disk wall reaches $N_{\rm H} \sim 10^{29}\text{–}10^{30}\,\mathrm{cm}^{-2}$, so H I/H$_2$ Rayleigh scattering and H$^-$ bound-free opacity extinguish even `5.39–13.6 eV` photons ($\tau_R \gtrsim 10^4$). Thus radial grazing Li-I photoionization yields only a modest **upper-surface** boost in `alpha_visc` (`min|Λ_H|: 1.11 → 1.63`, `+47%`; `min Λ_AD: 0.0728 → 0.0842`, `+16%`; `f_{\Lambda<1}: 0.21 → 0.19` for ZAMS and `0.20 → 0.18` for bloated $10^4\,\mathrm{K}$ protostar) and `0%` change in the shadowed `cold_Q1` midplane. **By contrast, under diffuse/scattered *vertical* UV irradiation** (`vertical_UV`, where vertical column is orders of magnitude below the radial wall), $\min \Lambda_{\rm AD}$ jumps **`47×` (`0.0470 → 2.22`)**, midplane $\Lambda_{\rm AD}$ jumps **`6.4×` (`1.04 → 6.68`)**, and **`f_{\Lambda<1}` drops to `0.00` everywhere**.
   - **Scaling with $\beta$ and stellar age:** Analytic scaling verified to $<3.1\times 10^{-5}$ shows $\Lambda_{\rm O} \propto \beta^{-1}$, $|\Lambda_{\rm H}| \propto \beta^{-1/2}$, and $\Lambda_{\rm AD} \approx \mathrm{const}$ across $\beta = 1\text{–}10^4$. As protostellar age grows from $10\,\mathrm{kyr} \to 30\,\mathrm{kyr} \to 100\,\mathrm{kyr} \to 1\,\mathrm{Myr}$, slow $\mathrm{Li}^+$ recombination lowers `cold_Q1` midplane $\Lambda_{\rm AD}$ from `1.53 → 1.04 → 0.527 → 0.493` (`f_{\Lambda<1}: 0.13 → 0.19 → 0.24 → 0.29`, `m_{\Lambda<1}: 0.00 → 0.00 → 0.10 → 0.07`).

3. **Sub-question 1B — Linear Hall–AD–Ohmic MRI & 2D axisymmetric stratified shearing-box NIMHD:**
   - **Linear MRI dispersion (Balbus & Terquem 2001 / Wardle 1999):** In the lowest-$\Lambda$ radial-ray zones from 1A ($\Lambda_{\rm AD}=0.031\text{–}0.084$, $|\Lambda_{\rm H}|=0.148\text{–}15.1$, $\beta=10\text{–}10^4$), peak growth rate $\sigma_{\max}/\Omega_K$ is suppressed by **`80.3–97.0%`** relative to ideal MRI (`0.75 Ω_K`). At high plasma $\beta=10^4$ (`coldQ1_ZAMS_b1e4`, $|\Lambda_{\rm H}|=0.148 < 0.5$), polarity dictates survival vs. total shutoff: **$\mathbf{B}_0\cdot\boldsymbol{\Omega}>0$ (`Hall+`) retains $\sigma_{\max}=0.148\,\Omega_K$ (`-80.3%`, $K_{\max}=0.080$), while $\mathbf{B}_0\cdot\boldsymbol{\Omega}<0$ (`Hall-`) shuts off identically ($\sigma_{\max}=0.000$, `-100.0%`)**. Without Li (`T1`), nominal `Hall+` peaks at $K\approx 0.004\text{–}0.009$, corresponding to wavelengths $\lambda \gtrsim 100\text{–}300\,H$ that cannot fit inside a thin disk.
   - **2D axisymmetric `(x,z)` stratified shearing-box MHD vs. NIMHD (`subq1b_shearingbox.cpp`, CT `divB ≤ 1.5e-12`, `η_phys/η_num = 7.1–10.6` at `64×192`, `19.4–29.1` at `128×384`):** In a strongly non-ideal bracket matching the outer Pop III low-$\Lambda$ zone ($\beta_0=100$, $\Lambda_{\rm O}=10$, $|\Lambda_{\rm H}|=1.0$, $\Lambda_{\rm AD}=1.5$, $t_{\rm end}=22\,\Omega_K^{-1} \approx 3.5$ orbits):
     - **High-$\Lambda$ null control ($\Lambda=10^3$)** reproduces Ideal MHD to **`0.07%`** in late-time Maxwell stress $\alpha_M$ (`1.9536` vs. `1.9549`), **`0.08%`** in late-time $E_{\rm mag}$ (`0.5041` vs. `0.5045`), and **`0.000`** in midplane density drop (`+0.355` vs. `+0.355`).
     - **Full NIMHD vs. Ideal:** **`Hall+`** cuts peak $\alpha_M$ by **`-76.6%`** (`7.19 → 1.68`), late-time $\alpha_M$ by **`-81.4%`** (`1.95 → 0.36`), and late-time $E_{\rm mag}$ by **`-67.3%`** (`0.50 → 0.16`), while driving a double-peaked current-sheet evacuation (`final ρ_mid/ρ_0 = 0.316`). **`Hall-`** cuts peak $\alpha_M$ by **`-94.2%`** (`7.19 → 0.42`), late-time $\alpha_M$ by **`-93.7%`** (`1.95 → 0.12`), and late-time $E_{\rm mag}$ by **`-86.8%`** (`0.50 → 0.067`), preserving a smooth hydrostatic midplane (`final ρ_mid/ρ_0 = 1.011`). The **`Hall+/Hall-` polarity ratio** is **`4.04×`** (peak $\alpha_M$), **`2.96×`** (late $\alpha_M$), and **`2.48×`** (late $E_{\rm mag}$).
     - **Term isolation:** `AD-only` suppresses late $\alpha_M$ by **`-86.5%`** (`0.264`), while `Hall+ only` sustains `1.417` (`-27.5%`, **`5.4×` above `AD-only`**, strongest evacuation `ρ_mid = 0.036`) and `Hall- only` drops to `0.534` (`-72.7%`, `2.65×` below `Hall+ only`).
     - **Resolution doubling (`128×384`):** Linear-phase MRI growth rates converge to **`0.40%`** (`bracket_pos`: `0.6420 → 0.6446 Ω_K`) and **`1.26%`** (`ideal`: `0.6978 → 0.6890 Ω_K`). Because the LCG perturbation seed is grid-index dependent, `ideal_128` enters nonlinearity `1.25 Ω_K^-1` later (`peak α_M = 6.28`, `late α_M = 2.07`, `+6.1%` vs. `64×192`, `divB = 3.28e-12`) and `bracket_pos_128` enters `2.25 Ω_K^-1` later (`final α_M = 0.379`, `divB = 1.37e-12`, `η_max/η_num = 29.1`).

**Bottom-line answer to `PC-005765`:** Non-ideal effects are **not** universally negligible around Pop III protostars. They are negligible in the hot inner disk ($r\lesssim 10\,\mathrm{au}$ or $T\gtrsim 2000\,\mathrm{K}$, matching `2602.02953`) and whenever scattered vertical UV reaches the outer disk (`vertical_UV`: $\Lambda_{\rm AD}\ge 2.22$, $|\Lambda_{\rm H}|\ge 3.59$). They **do** become order-unity or smaller ($\Lambda_{\rm AD}\sim 0.03\text{–}1$, $|\Lambda_{\rm H}|\sim 0.15\text{–}5$ for $\beta=10\text{–}10^4$) in the cooler, radially shadowed outer/upper disk ($r\sim 200\text{–}2000\,\mathrm{au}$, plus a narrow thermal-Li notch near $15\,\mathrm{au}$), where omitting Li overstates decoupling by $10^3\text{–}10^6\times$, and where included Hall+AD terms shift linear MRI growth by `80–100%` and 2D stratified Maxwell stress by `77–94%` with a `3–4×` Hall polarity asymmetry.

---

## 1. Literature Context & Exact Open Gap

Only papers opened directly are cited with verbatim content:

- **Maki & Susa (2007, PASJ; `arXiv:0704.1853`, abstract opened):** 1D collapse + accretion-phase calculation without stellar Li photoionization or detailed-balance reverse reactions; concluded magnetic flux dissipation is negligible.
- **Nakauchi, Omukai & Susa (2019, MNRAS; `arXiv:1904.08336`, HTML read):** Built the 15-species minimal Li/H/He/D charge network (Table 3; 23 reversible pairs = 46 reactions, Eq. 12–13 detailed balance + thermal photon trapping $1 - e^{-\tau_{\rm cont}}$) and exact conductivity/diffusivity tensor (Eqs. 35–42; Fig. 8 uses $B = B_0 n_{\rm H}^{2/3}$ with $B_0=(1, 10^{-2}, 10^{-4})\,\mu\mathrm{G}$). Showed $\mathrm{Li}^+$ dominates cations over $n_{\rm H}\sim 10^{10}\text{–}10^{18}\,\mathrm{cm}^{-3}$ with no stellar feedback.
- **Sadanari et al. (2023, MNRAS; `arXiv:2212.08075`, HTML read, §4.3):** 3D collapse simulations with **ambipolar diffusion only** (no Ohmic, Hall, or radiation feedback) up to protostar formation; explicitly noted that physical $\eta_{\rm AD}$ must exceed numerical resistivity $\eta_{\rm num}$ (estimated from resolution and turbulent velocity, Lesaffre & Balbus 2007).
- **Sharda & Menon (2025, MNRAS; `arXiv:2405.18265`, HTML checked):** 3D ideal RMHD (no NIMHD or Li evolved).
- **Meziani et al. (2026, `arXiv:2602.02953`, HTML read, §III.2):** Cosmological zoom-in ideal RMHD ($M_*=27\,M_\odot$, $L_*=1.3\times 10^5\,L_\odot$, $\dot{M}_{\rm in}\sim 3\times 10^{-4}\text{–}5\times 10^{-3}\,M_\odot\,\mathrm{yr}^{-1}$, $\beta\sim 10^9\text{–}10^{10}$). Post-processed Wardle (2007) diffusivities with $t_{\rm NI}\sim r^2/|\eta|$ and reported *"we find at the radii of interest $t_{\rm NI}^{\rm O,H,A}/t_{\rm dyn} > (10^{10}, 10^6, 10^7)$, justifying our neglect of NIMHD"*. **Verified omission:** zero lithium species in their chemical network.
- **Pustovoit et al. (2026, `arXiv:2611.08603`, HTML checked):** Cites Sadanari+2023 to justify ideal MHD; no NIMHD evolved.
- **Primary atomic/chemical rate sources opened directly:** Glover & Abel (2008, `arXiv:0803.1768`), Glover & Savin (2009, `arXiv:0809.0780`), Bovino et al. (2011, `arXiv:1102.3812` Table 1), Pinto & Galli (2008, `arXiv:0804.2856` Table 1), Verner et al. (1996, `astro-ph/9601009` + official `phfit2.f`).

---

## 2. Methods & Code Structure

All code and outputs reside in `work/PC-005765/`:

- **`chemistry_nimhd.py`:** 15-species (`H, H2, e, H+, H2+, H3+, H-, He, He+, D, HD, D+, Li, LiH, Li+`) Nakauchi+2019 Table 3 minimal network with exact detailed balance (NIST Li I electronic levels + rot-vib $\mathrm{H}_2/\mathrm{HD}/\mathrm{H}_2^+/\mathrm{H}_3^+/\mathrm{LiH}$ partition functions; `H6/H7` ratio checked to 16 digits), Verner+1996 `phfit2.f` photoionization cross sections (verified at threshold: Li I `1.498 Mb` at `5.392 eV`, H I `6.346 Mb` at `13.60 eV`, He I `7.435 Mb` at `24.59 eV`), John (1988) $\mathrm{H}^-$ photodetachment (peak `39.83 Mb` at `1.40 eV`), Dalgarno/Dalgarno–Williams H I and $\mathrm{H}_2$ Rayleigh scattering, Wolcott-Green+2011 $\mathrm{H}_2$ LW self-shielding, Pinto & Galli (2008) Table 1 + Osterbrock (1961) Langevin momentum-transfer rates, and Nakauchi+2019 Eqs. (36)–(42) $\eta_{\rm O}, \eta_{\rm H}$ (signed), and $\eta_{\rm AD}$.
- **`benchmark_nakauchi19.py`:** One-zone collapse benchmark ($n_{\rm H}=10^2\to 10^{20}\,\mathrm{cm}^{-3}$) integrated in $0.25$-dex `Radau` steps with exact analytic Jacobian.
- **`subq1a_disk_map.py`:** Outward-marching radial-grazing RT + vertical-hydrostatic Pop III disk solver across $r\in[1,2000]\,\mathrm{au}$, $z/H\in[0,4]$ for `alpha_visc` ($\alpha_{\rm SS}=0.05$, $Q\ge 1$ cap) and shadowed `cold_Q1` ($Q=1$, molecular $T_{\rm mid}$), ZAMS ($T_{\rm eff}=4.5\text{–}9.5\times 10^4\,\mathrm{K}$) vs. bloated ($10^4\,\mathrm{K}$) protostars, `const_beta` vs. `const_B`, radial vs. diffuse `vertical_UV`, and 5 toggles (`T1..T5`). Uses a Numba `@njit`-compiled conservative Backward-Euler integrator with exact positivity damping (plus log-interval `Radau` fallback if invariants drift). Note: an initial prototype using post-hoc clamping `y_new[y_new<0]=0` leaked charge ($5.3\times 10^{-10}$) in the bloated $T4/T5$ run and was completely replaced with strict conservative positivity damping + invariant guards before producing all reported results.
- **`subq1b_linear_mri.py`:** Exact $4\times 4$ matrix eigenvalue solver for Balbus & Terquem (2001) / Wardle (1999) vertical-field axisymmetric MRI with Ohmic, signed Hall, and AD.
- **`subq1b_shearingbox.cpp`:** Custom C++/OpenMP 2D axisymmetric $(x,z)$ locally isothermal ($c_s=\Omega=1$, $q=1.5$) shearing-box MHD+NIMHD solver using constrained transport (exact corner $E_y$ keeping $\nabla\cdot\mathbf{B}=0$ to $\sim 10^{-12}$ after fixing an initial active-boundary `bz` overwrite), van Leer PLM / LLF fluxes, Heun RK2 ideal update, and SSP-RK3 subcycled non-ideal induction (`Ohmic`, signed `Hall`, `AD`). Stratified domain: $L_x=2H$, $L_z=6H$, hydrostatic-extrapolated outflow diode `z` BCs, $\rho_{\rm floor}=10^{-3}$.
- **`run_subq1b_suite.py` & `make_figures.py`:** Orchestrate linear MRI evaluation, unit verification, box diagnostics, and Figures 1–4.

---

## 3. Benchmarks & Verification Tests

### 3.1 One-zone collapse benchmark vs. Nakauchi+2019 (`benchmark_nakauchi19.py`)

- **Conservation (Full, `rtol=1e-8`):** `H: 2.66e-15`, `He: 2.17e-15`, `D: 9.64e-15`, `Li: 9.02e-15`, `charge: 1.22e-18`.
- **ODE tolerance convergence:** `rtol 1e-6 vs 1e-8` max rel diff in $y_e$: **`3.59e-8`**; `1e-8 vs 1e-9`: **`3.04e-8`**.

| $\log_{10} n_{\rm H}$ | $T$ [K] | $y_e$ (Full) | $y_e$ (No thermal Li) | Full/NoTh | $y_e$ (No Li) | Full/NoLi | $y(\mathrm{Li}^+)$ | $y(\mathrm{H}^+)$ | $y(\mathrm{H}_3^+)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 200 | 1.33e-9 | 1.33e-9 | 1.0× | 1.30e-9 | 1.0× | 6.55e-11 | 1.35e-9 | 1.21e-12 |
| 8 | 708 | 6.48e-11 | 6.48e-11 | 1.0× | 1.25e-12 | 51.8× | 6.48e-11 | 6.57e-17 | 2.32e-17 |
| 10 | 1096 | 6.33e-11 | 6.33e-11 | 1.0× | 1.95e-13 | 325× | 6.33e-11 | 1.52e-28 | 0.00 |
| 12 | 1318 | 5.37e-11 | 5.37e-11 | 1.0× | 2.02e-14 | 2,660× | 5.37e-11 | 1.10e-27 | 1.45e-26 |
| 14 | 1660 | 2.42e-11 | 2.33e-11 | 1.0× | 1.30e-15 | 1.86e4× | 2.42e-11 | 7.72e-28 | 4.86e-24 |
| 15 | 1820 | 6.89e-11 | 1.09e-11 | **6.3×** | 4.52e-16 | 1.52e5× | 6.89e-11 | 2.66e-25 | 9.79e-22 |
| 16 | 1778 | 6.86e-11 | 5.97e-12 | **11.5×** | 3.51e-16 | 1.95e5× | 6.86e-11 | 1.54e-26 | 4.84e-22 |
| 17 | 1980 | 6.93e-11 | 3.97e-12 | **17.5×** | 5.53e-16 | 1.25e5× | 6.93e-11 | 5.01e-26 | 4.44e-21 |
| 18 | 2818 | 4.64e-10 | 4.27e-10 | 1.1× | 1.40e-11 | 33.2× | 4.64e-10 | 1.42e-15 | 4.19e-13 |
| 19 | 5012 | 4.23e-7 | 4.23e-7 | 1.0× | 4.23e-7 | 1.0× | 4.69e-10 | 2.52e-7 | 1.60e-7 |
| 20 | 8913 | 3.51e-4 | 3.51e-4 | 1.0× | 3.51e-4 | 1.0× | 4.54e-10 | 3.34e-4 | 6.12e-6 |

![One-zone collapse benchmark and magnetic diffusivities](fig1_nakauchi19_benchmark.png)

### 3.2 Benchmark vs. Meziani et al. (2026, `2602.02953` §III.2)

- Warm inner-disk ionized state ($10\,\mathrm{au}$, $T=8000\,\mathrm{K}$, $n_{\rm H}=10^{12}\,\mathrm{cm}^{-3}$, $y_e=10^{-4}$, $\beta=10^9$):
  - $t_{\rm NI}^{\rm O,H,A}(l=r)/t_{\rm dyn} = (1.74\times 10^{12},\, 8.72\times 10^{13},\, 4.99\times 10^{17})$ [published: $>(10^{10}, 10^6, 10^7)$].
  - At $l=H$: $(3.84\times 10^{10},\, 1.92\times 10^{12},\, 1.10\times 10^{16})$; $\Lambda = (76.8,\, 3.84\times 10^3,\, 2.20\times 10^7)$.
- Full `warm_2602` profile ($r=1\text{–}2000\,\mathrm{au}$, no Li, $\beta=10^9$): minimum $t_{\rm NI}(l=r)/t_{\rm dyn} = (3.47\times 10^2,\, 5.46\times 10^3,\, 3.59\times 10^6)$ occurs in the cool outer $600\,\mathrm{K}$ tail; shrinking $l$ to $H$ lowers the minimum to `12.7`, and to $\lambda_{\rm MRI}$ lowers it to `1.01e-6`.

### 3.3 Sub-question 1A numerical convergence & invariants

- Photon-energy grid (`n_ebins = 40 -> 80 -> 160`): `eb40 vs 160` = **`0.0`**, `eb80 vs 160` = **`0.0`** (at midplane `cold_Q1`, where radial wall blocks FUV).
- ODE tolerance (`rtol = 1e-6 vs 1e-10`): **`1.25e-12`**.
- Analytic $\beta$-scaling check (`β=1` direct vs. scaled from `β=100`): $\Lambda_{\rm O}$ rel err **`0.0`**, $|\Lambda_{\rm H}|$ **`9.03e-7`**, $\Lambda_{\rm AD}$ **`3.09e-5`**.
- Invariants across `cold_Q1` reference run: `max_cons_err = 3.95e-8` (dominated by `D`/`Li` relative to trace `Y_Li=4.7e-10`), `max_q_err = 2.53e-11`.
- Spatial/optical-depth grid doubling (`20×9 -> 40×17`): `mid_min_LAD` shifts `1.040 (1341 au) → 0.789 (1646 au)` (`31.9%`), and `mid_min_|LH|` shifts **`20.08 (404 au) → 7.045 (15.3 au)`** (`185%`) because the $40\times 17$ grid resolves a narrow **thermal-Li recombination notch** at $r\approx 15.3\,\mathrm{au}$ ($n_{\rm H}=2.55\times 10^{14}\,\mathrm{cm}^{-3}$, $T=1584\,\mathrm{K}$, $y_e=5.86\times 10^{-12}$).

### 3.4 C++ shearing-box unit verification & numerical resistivity (`subq1b_shearingbox.cpp`)

- **Ohmic 1D sinusoidal decay (`rel_l2_err`):** `nx=32`: `6.044e-4` → `nx=64`: `1.511e-4` → `nx=128`: `3.777e-5` (exact `4.000×` = **2nd order**).
- **AD-$\perp$ linear decay (`B_x=1, J\perp B_0`):** `nx=32`: `6.044e-4` → `nx=64`: `1.511e-4` → `nx=128`: `3.777e-5` (exact **2nd order**, identical to Ohmic).
- **AD-$\parallel$ force-free null (`B_z=1, J\parallel B_0`):** `nx=64`: `1.105e-9` (exact zero parallel dissipation).
- **Hall whistler wave (`nz=64 -> 128`):** `rel_err = 2.241e-4 -> 5.605e-5` (exact `4.000×` = **2nd order**), **`amp_ratio = 1.00000000`**.
- **Numerical resistivity $\eta_{\rm num}$ (advected `By` decay, Sadanari+2023 §4.3):** `nx=32`: `5.231e-3`, `nx=64`: `1.884e-3`, `nx=128`: `6.865e-4` (`2.74×` per doubling).
- **Exact linear MRI match (`nz=128`, $K=0.65$):**

| Case | Analytic $\sigma/\Omega_K$ | C++ $\sigma/\Omega_K$ | Rel. error |
|---|---:|---:|---:|
| Ideal | 0.68581 | 0.68288 | **0.43%** |
| Ohmic ($\eta_O=0.01$) | 0.40747 | 0.40464 | **0.69%** |
| AD ($\eta_{AD}=0.01$) | 0.40747 | 0.40464 | **0.69%** |
| Hall+ ($\eta_H=0.01, b_0=+0.1$) | 0.74995 | 0.74663 | **0.44%** |
| Hall- ($\eta_H=0.01, b_0=-0.1$) | 0.49879 | 0.49518 | **0.72%** |
| All+ ($b_0=+0.1$) | 0.52218 | 0.51929 | **0.55%** |
| All- ($b_0=-0.1$) | 0.42884 | 0.42578 | **0.71%** |

---

## 4. Sub-question 1A Results: 5-Toggle Ablation & Parameter Sweep

Representative fiducial ablation ($M_*=27\,M_\odot$, $\dot{M}=10^{-3}\,M_\odot\,\mathrm{yr}^{-1}$, `coldQ1` also shown at $\dot{M}=10^{-2}$ for $\beta=10,10^4$):

| Config | Toggle | $\min\Lambda_{\rm O}$ | $\min|\Lambda_{\rm H}|$ | $\min\Lambda_{\rm AD}$ | $\min_{\rm mid}\Lambda_{\rm O}$ | $\min_{\rm mid}|\Lambda_{\rm H}|$ | $\min_{\rm mid}\Lambda_{\rm AD}$ | $f_{\Lambda<1}$ | $m_{\Lambda<1}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `alpha_ZAMS_b100` | `T1_noLi_noRad` | 1.22e-4 | 2.46e-5 | 2.20e-4 | 1.22e-4 | 2.46e-5 | 2.29e-4 | 0.72 | 0.75 |
| `alpha_ZAMS_b100` | `T2_Li_noRad` | 1.31e+1 | 1.11e+0 | 7.46e-2 | 2.06e+2 | 3.12e+0 | 1.14e+0 | 0.21 | 0.00 |
| `alpha_ZAMS_b100` | `T3_noLi_fullRad` | 1.22e-4 | 2.46e-5 | 2.20e-4 | 1.22e-4 | 2.46e-5 | 2.29e-4 | 0.72 | 0.75 |
| `alpha_ZAMS_b100` | `T4_Li_EUV_LW` | 1.31e+1 | 1.11e+0 | 7.28e-2 | 2.06e+2 | 3.12e+0 | 1.14e+0 | 0.21 | 0.00 |
| `alpha_ZAMS_b100` | `T5_Full` | 1.31e+1 | **1.63e+0** | **8.42e-2** | 2.06e+2 | 3.12e+0 | 1.14e+0 | **0.19** | 0.00 |
| `alpha_bloated_b100` | `T4_Li_EUV_LW` | 1.31e+1 | 1.11e+0 | 7.53e-2 | 2.06e+2 | 3.12e+0 | 1.14e+0 | 0.20 | 0.00 |
| `alpha_bloated_b100` | `T5_Full` | 1.31e+1 | **1.63e+0** | **8.77e-2** | 2.06e+2 | 3.12e+0 | 1.14e+0 | **0.18** | 0.00 |
| `coldQ1_ZAMS_b100` | `T1_noLi_noRad` | 4.12e-4 | 4.62e-5 | 4.24e-4 | 4.12e-4 | 4.62e-5 | 4.30e-4 | 0.73 | 0.80 |
| `coldQ1_ZAMS_b100` | `T2/T4/T5` | 3.95e+1 | 1.48e+0 | 4.70e-2 | 2.49e+2 | 2.01e+1 | 1.04e+0 | 0.19 | 0.00 |
| `coldQ1_ZAMS_b1e4` | `T1_noLi_noRad` | 4.12e-6 | 4.62e-6 | 4.24e-4 | 4.12e-6 | 4.62e-6 | 4.30e-4 | 0.81 | 0.90 |
| `coldQ1_ZAMS_b1e4` | `T5_Full` | 3.95e-1 | 1.48e-1 | 4.70e-2 | 2.49e+0 | 2.01e+0 | 1.04e+0 | 0.29 | 0.00 |
| `coldQ1_ZAMS_b10` | `T5_Full` | 3.95e+2 | 4.68e+0 | 4.70e-2 | 2.49e+3 | 6.35e+1 | 1.04e+0 | 0.19 | 0.00 |

![Pop III disk Elsasser maps across toggles](fig2_disk_elsasser_maps.png)

**Sensitivities (`cold_Q1`, $M_*=27$, $\dot{M}=10^{-3}$, $\beta=100$, `T5_Full`):**
- $\alpha_{\rm SS} = 0.01$ and $0.30$: identical (`min_LAD = 0.0470`, `mid_LAD = 1.04`) because $Q=1$ fixes $\Sigma$ independently of $\alpha_{\rm SS}$.
- `const_B` vertically (instead of `const_beta`): lifts `min|Λ_H|` `1.48 → 4.43` and `min Λ_O` `39.5 → 44.8`, leaving `min_LAD = 0.0470` and `f_{\Lambda<1}=0.19`.
- **`vertical_UV` (scattered/diffuse vertical irradiation):** lifts `min|Λ_H|` `1.48 → 3.59`, `min_LAD` **`0.0470 → 2.22` (`47×`)**, `mid_LAD` **`1.04 → 6.68` (`6.4×`)**, and drops **`f_{\Lambda<1}` to `0.00`**.
- **Age $t_{\rm age}$:** `10 kyr`: `mid_LAD=1.53, f<1=0.13, m<1=0.00` → `30 kyr`: `1.04, 0.19, 0.00` → `100 kyr`: `0.527, 0.24, 0.10` → `1 Myr`: `0.493, 0.29, 0.07` (with `T2=T4=T5` at `1 Myr` under radial ray blocking).
- **Full 96-model parameter sweep ($M_*\in\{10,27,60,150\}$, $\dot{M}\in\{10^{-4},10^{-3},10^{-2}\}$, $\beta\in\{1,10,100,10^4\}$):** Lowest midplane `Λ_AD` is `0.859` ($M_*=60$, `cold_Q1`, $r=2000\,\mathrm{au}$, `m<1=0.07`); global lowest cell across the entire sweep is `alpha_visc`, $M_*=150$, $\dot{M}=10^{-2}$, $r=193\,\mathrm{au}$, $z/H=4.0$ ($\Lambda_{\rm AD}=0.0310$, $|\Lambda_{\rm H}|=15.1$ at $\beta=1$).

---

## 5. Sub-question 1B Results: Linear MRI & 2D Stratified Shearing-Box NIMHD

### 5.1 Exact linear Hall–AD–Ohmic MRI growth rates (worst cells from 1A)

| Case (from 1A worst cell) | $\Lambda_{\rm O}$ | $|\Lambda_{\rm H}|$ | $\Lambda_{\rm AD}$ | $\sigma_+/\Omega_K$ ($K_+$) | $\sigma_-/\Omega_K$ ($K_-$) | $\Delta\sigma_+$ | $\Delta\sigma_-$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `alpha_ZAMS_b100__T1_noLi` | 1.22e-4 | 2.46e-5 | 6.50e-4 | 0.591 (0.004)* | 0.000 (0.001) | -21.2% | **-100.0%** |
| `alpha_ZAMS_b100__T4_Li_EUV_LW` | 5.23e+4 | 3.77 | 7.28e-2 | 0.061 (0.066) | 0.047 (0.058) | -91.8% | -93.7% |
| `alpha_ZAMS_b100__T5_Full` | 6.47e+4 | 4.63 | 8.42e-2 | 0.069 (0.076) | 0.056 (0.068) | -90.8% | -92.6% |
| `alpha_bloated_b100__T4` | 2.81e+3 | 1.13 | 7.53e-2 | 0.080 (0.077) | 0.031 (0.049) | -89.3% | -95.8% |
| `alpha_bloated_b100__T5_Full` | 6.85e+4 | 4.91 | 8.77e-2 | 0.071 (0.079) | 0.058 (0.071) | -90.5% | -92.2% |
| `coldQ1_ZAMS_b100__T5_Full` | 6.18e+3 | 1.48 | 4.70e-2 | 0.047 (0.047) | 0.023 (0.033) | -93.7% | -96.9% |
| `coldQ1_ZAMS_b1e4__T5_Full` | 6.18e+1 | **0.148** | 4.70e-2 | **0.148** (0.080) | **0.000** (0.001) | **-80.3%** | **-100.0%** |
| `coldQ1_ZAMS_b10__T5_Full` | 6.18e+4 | 4.68 | 4.70e-2 | 0.039 (0.043) | 0.031 (0.038) | -94.8% | -95.8% |
| Global worst (`M=150, z/H=4`) | 9.80e+5 | 15.1 | 3.10e-2 | 0.024 (0.027) | 0.022 (0.026) | -96.8% | -97.0% |

*\*Note:* For `T1` (`no Li`), $K_+=0.004\text{–}0.009$ corresponds to vertical wavelengths $\lambda = 2\pi H v_{Az}/(K_+ c_s) \approx 100\text{–}300\,H$, which exceed the disk thickness and are physically suppressed by finite-$H$ stratification.

![Exact linear Hall-AD-Ohmic MRI dispersion map](fig3_linear_mri.png)

### 5.2 2D axisymmetric stratified shearing-box MHD vs. NIMHD (`β_0 = 100`, `t_end = 22 Ω_K^-1`)

Low-$\Lambda$ bracket runs use $\Lambda_{\rm O}=10$, $|\Lambda_{\rm H}|=1.0$, $\Lambda_{\rm AD}=1.5$ ($\eta_{\rm O}=2.0\times 10^{-3}$, $\eta_{\rm H}=2.0\times 10^{-2}$, $\eta_{\rm AD}=1.33\times 10^{-2}$ in $c_s=\Omega=H=1$ units; $\eta/\eta_{\rm num} = 7.08\text{–}10.62$ at $64\times 192$, `19.4–29.1` at $128\times 384$). Late-time means cover $t\in[13.2, 22.0]\,\Omega_K^{-1}$.

| Run | Grid | Peak $\alpha_M$ ($t$) | Late $\alpha_M$ ($\Delta$ vs. Ideal) | Late $E_{\rm mag}$ ($\Delta$ vs. Ideal) | $\rho_{\rm drop}$ (final $\rho_{\rm mid}$) | $\max|\nabla\cdot\mathbf{B}|$ | $\eta_{\max}/\eta_{\rm num}$ |
|---|---|---:|---:|---:|---:|---:|---:|
| `ideal_64` | 64×192 | 7.1944 (20.25) | 1.9549 (ref) | 0.5045 (ref) | +0.355 (0.110) | 9.84e-13 | 0.00 |
| `highlam_ctrl_64` ($\Lambda=10^3$) | 64×192 | 7.1457 (20.25) | 1.9536 (**-0.07%**) | 0.5041 (**-0.08%**) | +0.355 (0.111) | 1.50e-12 | 0.01 |
| `bracket_pos_64` (Full Hall+) | 64×192 | 1.6830 (22.00) | 0.3634 (**-81.4%**) | 0.1649 (**-67.3%**) | +0.140 (**0.316**) | 6.49e-13 | 10.62 |
| `bracket_neg_64` (Full Hall-) | 64×192 | 0.4169 (21.50) | 0.1229 (**-93.7%**) | 0.0666 (**-86.8%**) | -0.011 (**1.011**) | 4.80e-13 | 10.62 |
| `bracket_ad_64` (AD only) | 64×192 | 1.0585 (22.00) | 0.2640 (**-86.5%**) | 0.1266 (**-74.9%**) | +0.040 (0.642) | 5.87e-13 | 7.08 |
| `bracket_hallp_64` (Hall+ only) | 64×192 | 3.7267 (21.00) | 1.4170 (**-27.5%**) | 0.4804 (**-4.8%**) | +0.485 (0.036) | 1.08e-12 | 10.62 |
| `bracket_halln_64` (Hall- only) | 64×192 | 1.4334 (21.75) | 0.5339 (**-72.7%**) | 0.2195 (**-56.5%**) | +0.123 (0.197) | 1.16e-12 | 10.62 |
| `ideal_128` | 128×384 | 6.2764 (21.50) | 2.0739 (+6.1% vs 64) | 0.5485 (+8.7% vs 64) | +0.503 (0.019) | 3.28e-12 | 0.00 |
| `bracket_pos_128` | 128×384 | 0.3787 (22.00) | 0.0758 (seed-delayed*) | 0.0444 (seed-delayed*) | -0.027 (1.075) | 1.37e-12 | 29.13 |

*\*Phase-shift note & linear-phase growth-rate convergence (`α_M ∈ [10^-4, 10^-2]`):* The grid-index LCG seed shifts `ideal_128` by `+1.25 Ω_K^-1` (`t=[10.50, 13.75]`) and `bracket_pos_128` by `+2.25 Ω_K^-1` (`t=[14.00, 17.25]`), so fixed-`t=22` late-window means of `bracket_pos_128` reflect an earlier nonlinear stage (avoid quoting fixed-window `bracket_pos_128` vs. `ideal_128` as a steady-state ratio!). The phase-independent linear-phase growth rates confirm clean resolution convergence and Hall polarity asymmetry: `ideal_64 = 0.6978` vs. `ideal_128 = 0.6890 Ω_K` (**`1.26%`**), `bracket_pos_64 = 0.6420` vs. `bracket_pos_128 = 0.6446 Ω_K` (**`0.40%`**), `bracket_neg_64 = 0.6375`, `bracket_ad_64 = 0.6449`, `bracket_hallp_64 = 0.7106` (exceeding ideal!), `bracket_halln_64 = 0.6496 Ω_K`.

![2D axisymmetric stratified shearing-box MHD vs NIMHD](fig4_shearingbox.png)

---

## 6. Limitations & Weakest Step

1. **2D axisymmetric shearing-box geometry:** Cannot capture 3D non-axisymmetric parasitic Kelvin–Helmholtz/tearing modes (which limit channel-mode amplitudes $\alpha_M$ well below the 2D `~0.4–7` peaks seen here), spiral gravitational waves ($Q\sim 1$), global magnetic flux transport, or self-consistent bipolar jet launching.
2. **Static chemistry / spatially constant $\eta$ in the dynamical box:** Sub-question 1B evaluates constant $(\eta_{\rm O}, \eta_{\rm H}, \eta_{\rm AD})$ chosen from 1A's lowest-$\Lambda$ outer/surface regime rather than evolving the 15-species chemistry and $\eta(z, B)$ dynamically on the fly inside the shearing box.
3. **1D radial-grazing vs. 2D/3D scattered UV & fixed disk profiles:** The stark difference between radial grazing (`f<1 = 0.19`, `5.39–13.6 eV` blocked at $N_{\rm H}\sim 10^{30}\,\mathrm{cm}^{-2}$) and vertical diffuse UV (`f<1 = 0.00`, `min_LAD = 2.22`) proves that true 2D/3D scattered-UV radiative transfer around the inner disk wall controls whether the outer Pop III disk stays completely ideal or enters the Hall+AD regime. We also omit H I Lyman-series resonant wings between $10.2$ and $13.6\,\mathrm{eV}$ (leaving `5.39–10.2 eV` open) and do not treat X-rays or cosmic rays from the protostellar shock/jet.
4. **Residual grid sensitivity at the `r≈15.3 au` thermal-Li notch:** Doubling the 1A spatial grid (`20×9 → 40×17`) reveals a narrow recombination dip at $r\approx 15.3\,\mathrm{au}$ ($\Lambda_{\rm H}$ drops `20.08 → 7.05` at $\beta=100$).
