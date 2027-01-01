# Non-Ideal Magnetic Coupling in the Ionized Surroundings of Population III Protostars (`PC-005765`)

**Verdict:** `partial` (coupled radiative-chemistry Elsasser mapping across the Pop III disk parameter space with grid-convergence and `Radau` verification + exact linear Hall–AD–Ohmic MRI dispersion analysis + verified 2D axisymmetric stratified shearing-box MHD vs. NIMHD runs demonstrating operator accuracy, linear MRI agreement, and delayed channel-mode breakout before runaway 2D box evacuation; nonlinear saturated transport in 3D non-axisymmetric global RMHD with dynamically coupled lithium chemistry and 2D/3D scattered-UV transfer remains open).

---

## Executive Summary

We test whether Ohmic resistivity, ambipolar diffusion (AD), and the Hall effect alter magnetic coupling and linear/local disk stability around radiating Population III protostars when lithium chemistry and stellar EUV/LW/`5.39–13.6 eV` Li I photoionization are included:

1. **Reconciling Meziani et al. (2026, `arXiv:2602.02953`) and Nakauchi, Omukai & Susa (2019, `arXiv:1904.08336`):**
   - At `2602.02953`'s warm, weakly magnetized inner-disk conditions ($r=10\,\mathrm{au}$, $T=8000\,\mathrm{K}$, $n_{\rm H}=10^{12}\,\mathrm{cm}^{-3}$, $y_e=10^{-4}$, $\beta=10^9$), we reproduce $t_{\rm NI}^{\rm O,H,A}(l=r)/t_{\rm dyn} = (1.74\times 10^{12},\, 8.72\times 10^{13},\, 4.99\times 10^{17})$, matching their reported $>(10^{10}, 10^6, 10^7)$. Evaluating at the scale height $l=H$ lowers these by $(r/H)^2 = 45.4\times$ to $(3.84\times 10^{10},\, 1.92\times 10^{12},\, 1.10\times 10^{16})$, still solidly ideal in the hot ionized inner disk.
   - However, **two omissions** in `2602.02953` change the regime outside the hot inner disk ($r\sim 10\text{–}2000\,\mathrm{au}$, $T\sim 300\text{–}1600\,\mathrm{K}$, moderate $\beta=1\text{–}10^4$): (i) `2602.02953` omits lithium completely from its chemical network, and (ii) using $l=r$ masks local MHD scales ($H$ and $\lambda_{\rm MRI}$).
   - Our 15-species minimal network reproduces Nakauchi et al. (2019) Figs. 2b/3/8 in one-zone collapse: $\mathrm{Li}^+$ dominates positive charge across $n_{\rm H}=10^8\text{–}10^{18}\,\mathrm{cm}^{-3}$, thermal Li photoionization raises $y_e$ by **$6.3\times$–$17.5\times$** at $n_{\rm H}=10^{15}\text{–}10^{17}\,\mathrm{cm}^{-3}$, and omitting Li drops $y_e$ by **$325\times$** ($10^{10}$), **$2,660\times$** ($10^{12}$), **$1.86\times 10^4\times$** ($10^{14}$), and **$1.95\times 10^5\times$** ($10^{16}\,\mathrm{cm}^{-3}$).

2. **Sub-question 1A — Grid-checked disk Elsasser maps & 5-toggle ablation (`r = 1–2000 au`, `z/H = 0–4`):**
   - **Grid-checked fiducial models with Li (`T5_Full`, $M_*=27\,M_\odot$, $\dot{M}=10^{-3}\,M_\odot\,\mathrm{yr}^{-1}$, $\beta=100$, $t_{\rm age}=30\,\mathrm{kyr}$, radial rays):** Both fiducial disk structures contain localized midplane $\Lambda < 1$ zones when properly integrated and grid-checked across `20×9`, `40×17`, and `80×17`:
     - **`cold_Q1`:** `5.0%` of midplane radial points (`m_{\Lambda<1} = 0.050` across all three grids) have $\Lambda < 1$ in the outer midplane ($r\approx 1400\text{–}2000\,\mathrm{au}$), reaching $\min_{\rm mid}\Lambda_{\rm AD} = 0.580$ at $2000\,\mathrm{au}$ (`0.0%` shift between `40×17` and `80×17`; exact `Radau` gives `0.572`), $\min_{\rm mid}|\Lambda_{\rm H}| = 1.47$ (`40×17`) / `1.46` (`80×17`), and $\min_{\rm mid}\Lambda_{\rm O} = 21.8$ / `19.4`; across all cells, `21.2%` have $\Lambda < 1$ ($\min\Lambda_{\rm AD} = 0.027\text{–}0.029$ in the tenuous outer flared disk).
     - **`alpha_visc`:** `10.0%` of midplane radial points on `40×17` and `80×17` (`5.0%` on `20×9`) have $\Lambda < 1$ in an inner-midplane Hall-dominated zone ($r\approx 13\text{–}25\,\mathrm{au}$), reaching $\min_{\rm mid}|\Lambda_{\rm H}| = 0.691$ (`40×17`) / `0.646` (`80×17`, exact `Radau`: `0.649`), $\min_{\rm mid}\Lambda_{\rm O} = 4.42$, while $\min_{\rm mid}\Lambda_{\rm AD} = 1.073$ stays above unity; across all cells, `22.8–23.0%` have $\Lambda < 1$ ($\min\Lambda_{\rm AD} = 0.053\text{–}0.054$).
   - **96-model parameter sweep (`T5_Full`, `20×9`, $M_*\in\{10,27,60,150\}\,M_\odot$, $\dot{M}\in\{10^{-4},10^{-3},10^{-2}\}\,M_\odot\,\mathrm{yr}^{-1}$, $\beta\in\{1,10,100,10^4\}$, exact cell-by-cell $\beta$ scaling):** **`61` of `96` models** have at least one midplane cell with $\Lambda < 1$: `9/24` at $\beta=1$ (`0/12` `alpha_visc`, `9/12` `cold_Q1`), `10/24` at $\beta=10$ (`1/12`, `9/12`), `18/24` at $\beta=100$ (`6/12`, `12/12`), and `24/24` at $\beta=10^4$. Only high-$\dot{M}$ or high-$M_*$ `alpha_visc` disks at $\beta\le 100$ (e.g., all $\dot{M}=10^{-2}\,M_\odot\,\mathrm{yr}^{-1}$ `alpha_visc` models, plus $M_*=150\,M_\odot$ at $\dot{M}=10^{-4}\text{–}10^{-3}$ for $\beta\le 100$) and $M_*=150\,M_\odot$ `cold_Q1` at $\beta\le 10$ remain $\Lambda \ge 1$ throughout the midplane.
   - **Omitting Li (`T1`/`T3` vs. `T5`, `20×9`, $\beta=100$):** Midplane $\Lambda_{\rm AD}$ collapses by **`2,015×` (`cold_Q1`: `0.580 → 2.88×10⁻⁴`) to `5,223×` (`alpha_visc`: `1.073 → 2.05×10⁻⁴`)**, $|\Lambda_{\rm H}|$ by **`3.7×10⁴–4.5×10⁴×`**, and $\Lambda_{\rm O}$ by **`7.1×10⁴–8.4×10⁴×`**. The decoupled disk fraction $f_{\Lambda<1}$ jumps from **`0.21–0.22` to `0.73–0.74`** (midplane `m_{\Lambda<1}` from **`0.05` to `0.75–0.80`**, and `0.90` at $\beta=10^4$).
   - **Role of stellar `5.39–13.6 eV` Li I photoionization (`T5` vs. `T4`) — radial vs. vertical geometry:** Along **radial grazing rays**, inner-disk columns reach $N_{\rm H} \sim 10^{29}\text{–}10^{30}\,\mathrm{cm}^{-2}$, so H I/H$_2$ Rayleigh scattering and H$^-$ bound-free opacity block `5.39–13.6 eV` photons through $z/H\le 2$, yielding only a small upper-surface lift in `alpha_visc` (`min Λ_AD: 0.0622 → 0.0647`, `+3.9%` ZAMS and `+6.6%` bloated; `f_{\Lambda<1}: 0.24 → 0.22`) and `0%` change in shadowed `cold_Q1`. **Under diffuse/scattered vertical UV irradiation** (`vertical_UV`, `40×17`), `cold_Q1` jumps **`69×`** in global $\min\Lambda_{\rm AD}$ (`0.0286 → 1.985`) and **`11.1×`** in midplane $\Lambda_{\rm AD}$ (`0.580 → 6.419`), removing all $\Lambda < 1$ cells (`f_{\Lambda<1} = 0.00`, `m_{\Lambda<1} = 0.00`). In `alpha_visc` (`40×17`), `vertical_UV` likewise eliminates outer-disk AD decoupling (`mid Λ_AD: 1.073 → 6.331`, cutting `f_{\Lambda<1}` from `0.228` to `0.066`), while the optically thick inner midplane ($r\approx 15\,\mathrm{au}$) retains its Hall dip (`min_mid |Λ_H| = 0.690`, `m_{\Lambda<1} = 0.10`).
   - **Age scaling (`cold_Q1`, $\beta=100$, `20×9`):** As $t_{\rm age}$ increases from `10 kyr → 30 kyr → 100 kyr → 1 Myr`, slow $\mathrm{Li}^+$ recombination lowers midplane $\Lambda_{\rm AD}$ from `1.078 → 0.580 → 0.532 → 0.498` (`f_{\Lambda<1}: 0.15 → 0.21 → 0.25 → 0.28`; `m_{\Lambda<1}: 0.00 → 0.05 → 0.10 → 0.10`).

3. **Sub-question 1B — Exact linear Hall–AD–Ohmic MRI & 2D axisymmetric stratified shearing-box tests:**
   - **Linear MRI dispersion (Balbus & Terquem 2001 / Wardle 1999):** At the lowest-$\Lambda$ outer-flared zones from 1A (`T5_Full`, $\beta=10\text{–}10^4$, $\Lambda_{\rm AD}=0.0276\text{–}0.0663$, $|\Lambda_{\rm H}|=0.158\text{–}5.00$), peak linear growth rate $\sigma_{\max}/\Omega_K$ is suppressed by **`88.7–98.1%`** vs. ideal `0.75 Ω_K`, with complete **`-100.0%` shutoff** for $\mathbf{B}_0\cdot\boldsymbol{\Omega}<0$ (`Hall-`) at $\beta=10^4$ (`coldQ1_ZAMS_b1e4`, $|\Lambda_{\rm H}|=0.158 < 0.5$; `Hall+` retains `0.085 Ω_K`, `-88.7%`). At the `40×17` midplane worst cells ($\beta=100$), `alpha_visc` ($r=15.3\,\mathrm{au}$, $\Lambda_{\rm O}=5.85$, $|\Lambda_{\rm H}|=0.691$, $\Lambda_{\rm AD}=12.4$) exhibits strong Hall polarity splitting (`0.686 Ω_K`, `-8.6%` for `Hall+` vs. `0.364 Ω_K`, `-51.5%` for `Hall-`), while `cold_Q1` ($r=2000\,\mathrm{au}$, $\Lambda_{\rm AD}=0.580$) drops `-56.6%` / `-57.7%` (`0.326` / `0.317 Ω_K`).
   - **2D axisymmetric `(x,z)` stratified shearing-box verification & blowout audit (`subq1b_shearingbox.cpp`, CT `divB ≤ 3.3×10⁻¹²`):** The C++ solver passes 2nd-order Ohmic, AD-$\perp$, and Hall whistler unit tests, exact AD-$\parallel$ null (`1.1×10⁻⁹`), and reproduces analytic linear Hall–AD–Ohmic MRI growth rates to `0.43–0.72%`. For stratified 2D tests, we use an **illustrative order-unity non-ideal test bracket** ($\beta_0=100$, $\Lambda_{\rm O}=10$, $|\Lambda_{\rm H}|=1.0$, $\Lambda_{\rm AD}=1.5$; $\eta/\eta_{\rm num}=7.1\text{–}10.6$ at `64×192`, `19.4–29.1` at `128×384`) — chosen so all three terms are simultaneously resolved above numerical resistivity, **not** matched to the strongly AD-dominated outer-disk worst cells of 1A (which have $\Lambda_{\rm O}\sim 10^2\text{–}10^5$ and $\Lambda_{\rm AD}\sim 0.03\text{–}0.07$).
   - **Withdrawal of saturated transport-suppression claims:** Continuing the `64×192` runs from $t=22$ to $t=40\,\Omega_K^{-1}$ demonstrates that **none of the 2D axisymmetric net-vertical-flux stratified runs reach a saturated steady state**. Because 2D axisymmetry excludes 3D non-axisymmetric parasitic modes and has outflow boundaries without mass replenishment, **every extended run (`ideal_64`, `bracket_pos_64`, `bracket_neg_64`, `bracket_ad_64`, `bracket_hallp_64`) undergoes runaway channel-mode growth that empties the midplane to the density floor $\rho_{\rm floor}=10^{-3}$ by $t=30.5\text{–}36.5\,\Omega_K^{-1}$**, driving transient $\alpha_M$ spikes of `4.9–17.6` as gas pressure collapses (specifically, `bracket_neg_64` peaks at $\alpha_M = 13.51$ at $t=35.0$, mean `3.76` over $t\in[28,36]$, hitting $\rho_{\rm mid}=10^{-3}$ at $t=37.25$; `bracket_pos_64` peaks at `9.33` at $t=30.75$; `ideal_64` peaks at `17.58` at $t=36.75$). Earlier fixed-window ($t\in[13.2,22]$) stress reductions (`81%`, `94%`, etc.) and Hall polarity stress ratios are therefore **withdrawn**; the 2D runs establish only linear-phase growth-rate convergence (`0.40%` for `bracket_pos`, `1.26%` for `ideal`), high-$\Lambda$ null agreement (`0.07%` through $t=22$), and delayed onset of nonlinear channel breakout (`t(\alpha_M\ge 1.0)`: `16.75` ideal → `21.00` Hall+ → `29.50` Hall-; `t(\rho_{\rm mid}\le 0.5)`: `18.00` → `21.00` → `27.25`).

**Bottom-line answer to `PC-005765`:** Non-ideal magnetic coupling is **not** universally negligible around radiating Pop III protostars. It is negligible in the hot inner disk ($r\lesssim 10\,\mathrm{au}$ or $T\gtrsim 2000\,\mathrm{K}$, reconciling `2602.02953`) and throughout `cold_Q1` if diffuse vertical UV reaches the disk (`vertical_UV`: $\Lambda_{\rm AD}\ge 1.99$, $|\Lambda_{\rm H}|\ge 1.47$, $f_{\Lambda<1}=0$). Under radial stellar irradiation, however, $\Lambda < 1$ occurs across `21–23%` of grid cells in both fiducial $\beta=100$ disks — including localized midplane regions (`5%` outer-midplane AD in `cold_Q1`, `10%` inner-midplane Hall in `alpha_visc` at `40×17`/`80×17`, and `61/96` models across the $\beta=1\text{–}10^4$ sweep) — where omitting Li overstates decoupling by $10^3\text{–}10^5\times$ and exact linear MRI growth rates drop by `52–100%` depending on location, $\beta$, and Hall polarity. Quantifying nonlinear saturated angular-momentum transport and disk structural changes requires 3D non-axisymmetric simulations that resolve parasitic modes and scattered UV transfer.

---

## 1. Literature Context & Exact Open Gap

Only papers opened directly are cited with verbatim content:

- **Maki & Susa (2007, PASJ; `arXiv:0704.1853`):** 1D collapse + accretion-phase calculation without stellar Li photoionization or detailed-balance reverse reactions; concluded magnetic flux dissipation is negligible.
- **Nakauchi, Omukai & Susa (2019, MNRAS; `arXiv:1904.08336`):** Built the 15-species minimal Li/H/He/D charge network (Table 3; 23 reversible pairs = 46 reactions, Eq. 12–13 detailed balance + thermal photon trapping $1 - e^{-\tau_{\rm cont}}$) and conductivity/diffusivity tensor (Eqs. 35–42; Fig. 8 uses $B = B_0 n_{\rm H}^{2/3}$ with $B_0=(1, 10^{-2}, 10^{-4})\,\mu\mathrm{G}$). Showed $\mathrm{Li}^+$ dominates cations over $n_{\rm H}\sim 10^{10}\text{–}10^{18}\,\mathrm{cm}^{-3}$ with no stellar feedback.
- **Sadanari et al. (2023, MNRAS; `arXiv:2212.08075`, §4.3):** 3D collapse simulations with **ambipolar diffusion only** (no Ohmic, Hall, or radiation feedback) up to protostar formation; explicitly noted that physical $\eta_{\rm AD}$ must exceed numerical resistivity $\eta_{\rm num}$.
- **Sharda & Menon (2025, MNRAS; `arXiv:2405.18265`):** 3D ideal RMHD (no NIMHD or Li evolved).
- **Meziani et al. (2026, `arXiv:2602.02953`, §III.2):** Cosmological zoom-in ideal RMHD ($M_*=27\,M_\odot$, $L_*=1.3\times 10^5\,L_\odot$, $\dot{M}_{\rm in}\sim 3\times 10^{-4}\text{–}5\times 10^{-3}\,M_\odot\,\mathrm{yr}^{-1}$, $\beta\sim 10^9\text{–}10^{10}$). Post-processed Wardle (2007) diffusivities with $t_{\rm NI}\sim r^2/|\eta|$ and reported $t_{\rm NI}^{\rm O,H,A}/t_{\rm dyn} > (10^{10}, 10^6, 10^7)$, omitting all lithium species from the chemical network.
- **Pustovoit et al. (2026, `arXiv:2611.08603`):** Cites Sadanari+2023 to justify ideal MHD; no NIMHD evolved.
- **Primary atomic/chemical rate sources:** Glover & Abel (2008, `arXiv:0803.1768`), Glover & Savin (2009, `arXiv:0809.0780`), Bovino et al. (2011, `arXiv:1102.3812` Table 1), Pinto & Galli (2008, `arXiv:0804.2856` Table 1), Verner et al. (1996, `astro-ph/9601009` + official `phfit2.f`).

---

## 2. Methods & Code Structure

All code and data files live together in the submission folder and run directly with relative paths:

- **`chemistry_nimhd.py`:** 15-species (`H, H2, e, H+, H2+, H3+, H-, He, He+, D, HD, D+, Li, LiH, Li+`) Nakauchi+2019 Table 3 minimal network with exact detailed balance, Verner+1996 `phfit2.f` photoionization cross sections (Li I `1.498 Mb` at `5.392 eV`, H I `6.346 Mb` at `13.60 eV`, He I `7.435 Mb` at `24.59 eV`), John (1988) $\mathrm{H}^-$ photodetachment (peak `39.83 Mb` at `1.40 eV`), Dalgarno / Dalgarno–Williams H I and $\mathrm{H}_2$ Rayleigh scattering, Wolcott-Green+2011 $\mathrm{H}_2$ LW self-shielding, Pinto & Galli (2008) Table 1 + Osterbrock (1961) Langevin momentum-transfer rates, and Nakauchi+2019 Eqs. (36)–(42) $\eta_{\rm O}, \eta_{\rm H}$ (signed), and $\eta_{\rm AD}$.
- **`benchmark_nakauchi19.py`:** One-zone collapse benchmark ($n_{\rm H}=10^2\to 10^{20}\,\mathrm{cm}^{-3}$) integrated in $0.25$-dex `Radau` steps with exact analytic Jacobian.
- **`subq1a_disk_map.py`:** Outward-marching radial-grazing RT + vertical-hydrostatic Pop III disk solver across $r\in[1,2000]\,\mathrm{au}$, $z/H\in[0,4]$ for `alpha_visc` and `cold_Q1`, ZAMS vs. bloated protostars, `const_beta` vs. `const_B`, radial vs. diffuse `vertical_UV`, and 5 toggles (`T1..T5`). Uses a Numba `@njit`-compiled conservative Backward-Euler integrator with positivity damping, per-step active-species change control ($\le 12\%$), and a strict all-species detailed-balance equilibrium criterion (`_is_true_eq`), with `scipy` `Radau` fallback if ever needed. **Two bugs from the initial submission were identified and fixed:** (i) an early-exit criterion using the fastest H/H$_2$ rate (`rmax * s_cur > 1e8`) plus silent acceptance of step-limited states had previously stopped $\mathrm{Li}^+$ recombination prematurely at $r\approx 15\text{–}150\,\mathrm{au}$ (creating spurious grid-dependent dips and overestimating midplane $\Lambda$); and (ii) the 96-model sweep's $\beta$-scaling loop had copied `mid_frac_lt_1` and `frac_cells_Lam_lt_1` from $\beta=100$ instead of recomputing them cell-by-cell at each $\beta$. Both are fixed and verified directly against `scipy` `Radau(rtol=1e-9)` and direct $\beta=1$ runs.
- **`subq1b_linear_mri.py`:** Exact $4\times 4$ matrix eigenvalue solver for Balbus & Terquem (2001) / Wardle (1999) vertical-field axisymmetric MRI with Ohmic, signed Hall, and AD.
- **`subq1b_shearingbox.cpp`:** Custom C++/OpenMP 2D axisymmetric $(x,z)$ locally isothermal ($c_s=\Omega=1$, $q=1.5$) shearing-box MHD+NIMHD solver using constrained transport (`divB ≤ 3.3×10⁻¹²`), van Leer PLM / LLF fluxes, Heun RK2 ideal update, and SSP-RK3 subcycled non-ideal induction. Stratified domain: $L_x=2H$, $L_z=6H$, hydrostatic-extrapolated outflow diode `z` BCs, $\rho_{\rm floor}=10^{-3}$.
- **`run_subq1b_suite.py` & `make_figures.py`:** Orchestrate linear MRI evaluation, unit tests, extended shearing-box diagnostics, and Figures 1–4.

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
- Full `warm_2602` profile ($r=1\text{–}2000\,\mathrm{au}$, no Li, $\beta=10^9$): minimum $t_{\rm NI}(l=r)/t_{\rm dyn} = (2.55\times 10^2,\, 4.01\times 10^3,\, 2.54\times 10^6)$ occurs in the cool outer $600\,\mathrm{K}$ tail; shrinking $l$ to $H$ lowers the minimum to `9.36`, and to $\lambda_{\rm MRI}$ lowers it to `7.39e-7`.

### 3.3 Sub-question 1A numerical convergence, `Radau` check & invariants

- Photon-energy grid (`n_ebins = 40 -> 80 -> 160`, `cold_Q1` midplane): `0.0` rel diff.
- ODE tolerance (`rtol = 1e-6 vs 1e-10`): **`5.87e-12`**.
- Exact `scipy` `Radau(rtol=1e-9)` spot check on midplanes (`15.3–2000 au`): `cold_Q1` at `2000 au` gives $\Lambda_{\rm AD} = 0.5724$ vs. `0.5798` (`1.3%`); `alpha_visc` at `15.3 au` gives $|\Lambda_{\rm H}| = 0.649$ vs. `0.646` (`80×17`, `0.5%`), confirming complete elimination of the previous premature-exit error.
- Exact cell-by-cell $\beta$-scaling check (`β=1` direct vs. scaled from `β=100` on `20×9`): $\Lambda_{\rm O}$ rel err **`8.7e-16`**, $|\Lambda_{\rm H}|$ **`9.0e-7`**, $\Lambda_{\rm AD}$ **`6.4e-6`**, `mid_frac_lt_1` diff **`0.0`**, `frac_cells_Lam_lt_1` diff **`0.0`**.
- Invariants across `cold_Q1` reference run: `max_cons_err = 1.13e-7`, `max_q_err = 6.53e-11`.
- **Spatial/optical-depth grid convergence (`20×9 → 40×17 → 80×17`, $M_*=27\,M_\odot$, $\dot{M}=10^{-3}$, $\beta=100$, `T5_Full`):**

| Model | Grid | $\min_{\rm mid}\Lambda_{\rm O}$ | $\min_{\rm mid}|\Lambda_{\rm H}|$ | $\min_{\rm mid}\Lambda_{\rm AD}$ | $m_{\Lambda<1}$ | $f_{\Lambda<1}$ | $\min\Lambda_{\rm AD}$ |
|---|---|---:|---:|---:|---:|---:|---:|
| `cold_Q1` (radial) | 20×9 | 26.3 | 1.563 | 0.580 | **0.050** | 0.211 | 0.0276 |
| `cold_Q1` (radial) | 40×17 | 21.8 | 1.472 | 0.580 | **0.050** | 0.212 | 0.0286 |
| `cold_Q1` (radial) | 80×17 | 19.4 | 1.458 | 0.580 | **0.050** | 0.212 | 0.0273 |
| `alpha_visc` (radial) | 20×9 | 6.93 | 0.728 | 1.073 | **0.050** | 0.222 | 0.0647 |
| `alpha_visc` (radial) | 40×17 | 4.42 | 0.691 | 1.073 | **0.100** | 0.228 | 0.0540 |
| `alpha_visc` (radial) | 80×17 | 4.42 | 0.646 | 1.073 | **0.100** | 0.230 | 0.0532 |
| `cold_Q1` (`vertical_UV`) | 40×17 | 21.8 | 1.472 | 6.419 | **0.000** | **0.000** | 1.985 |
| `alpha_visc` (`vertical_UV`) | 40×17 | 4.42 | 0.690 | 6.331 | **0.100** | **0.066** | 0.218 |

Between `40×17` and `80×17`, `mid_min_LAD` converges to **`0.0%`** in both models, `mid_min_|LH|` to **`0.98%`** (`cold_Q1`) and **`6.9%`** (`alpha_visc`), `m_{\Lambda<1}` to **`0.0%`** (`5.0%` and `10.0%`), and `f_{\Lambda<1}` to **`0.0–1.0%`**.

### 3.4 C++ shearing-box unit verification & numerical resistivity (`subq1b_shearingbox.cpp`)

- **Ohmic 1D sinusoidal decay (`rel_l2_err`):** `nx=32`: `6.044e-4` → `nx=64`: `1.511e-4` → `nx=128`: `3.777e-5` (exact `4.000×` = **2nd order**).
- **AD-$\perp$ linear decay (`B_x=1, J\perp B_0`):** `nx=32`: `6.044e-4` → `nx=64`: `1.511e-4` → `nx=128`: `3.777e-5` (exact **2nd order**).
- **AD-$\parallel$ force-free null (`B_z=1, J\parallel B_0`):** `nx=64`: `1.105e-9`.
- **Hall whistler wave (`nz=64 -> 128`):** `rel_err = 2.241e-4 -> 5.605e-5` (exact **2nd order**), `amp_ratio = 1.00000000`.
- **Numerical resistivity $\eta_{\rm num}$ (advected `By` decay, Sadanari+2023 §4.3):** `nx=32`: `5.231e-3`, `nx=64`: `1.884e-3`, `nx=128`: `6.865e-4`.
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

## 4. Sub-question 1A Results: 5-Toggle Ablation & 96-Model Parameter Sweep

Representative fiducial ablation (`20×9` grid, $M_*=27\,M_\odot$, $\dot{M}=10^{-3}\,M_\odot\,\mathrm{yr}^{-1}$; `coldQ1` also shown at $\dot{M}=10^{-2}$ for $\beta=10,10^4$):

| Config | Toggle | $\min\Lambda_{\rm O}$ | $\min|\Lambda_{\rm H}|$ | $\min\Lambda_{\rm AD}$ | $\min_{\rm mid}\Lambda_{\rm O}$ | $\min_{\rm mid}|\Lambda_{\rm H}|$ | $\min_{\rm mid}\Lambda_{\rm AD}$ | $f_{\Lambda<1}$ | $m_{\Lambda<1}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `alpha_ZAMS_b100` | `T1_noLi_noRad` | 9.77e-5 | 1.98e-5 | 2.03e-4 | 9.77e-5 | 1.98e-5 | 2.05e-4 | 0.73 | 0.75 |
| `alpha_ZAMS_b100` | `T2_Li_noRad` | 6.93e+0 | 7.28e-1 | 6.23e-2 | 6.93e+0 | 7.28e-1 | 1.07e+0 | 0.24 | 0.05 |
| `alpha_ZAMS_b100` | `T3_noLi_fullRad` | 9.77e-5 | 1.98e-5 | 2.03e-4 | 9.77e-5 | 1.98e-5 | 2.05e-4 | 0.73 | 0.75 |
| `alpha_ZAMS_b100` | `T4_Li_EUV_LW` | 6.93e+0 | 7.28e-1 | 6.22e-2 | 6.93e+0 | 7.28e-1 | 1.07e+0 | 0.24 | 0.05 |
| `alpha_ZAMS_b100` | `T5_Full` | 6.93e+0 | 7.28e-1 | **6.47e-2** | 6.93e+0 | 7.28e-1 | 1.07e+0 | **0.22** | 0.05* |
| `alpha_bloated_b100` | `T4_Li_EUV_LW` | 6.93e+0 | 7.28e-1 | 6.22e-2 | 6.93e+0 | 7.28e-1 | 1.07e+0 | 0.24 | 0.05 |
| `alpha_bloated_b100` | `T5_Full` | 6.93e+0 | 7.28e-1 | **6.63e-2** | 6.93e+0 | 7.28e-1 | 1.07e+0 | **0.22** | 0.05 |
| `coldQ1_ZAMS_b100` | `T1_noLi_noRad` | 3.12e-4 | 3.50e-5 | 2.88e-4 | 3.12e-4 | 3.50e-5 | 2.88e-4 | 0.74 | 0.80 |
| `coldQ1_ZAMS_b100` | `T2/T4/T5` | 2.63e+1 | 1.48e+0 | 2.76e-2 | 2.63e+1 | 1.56e+0 | 5.80e-1 | 0.21 | 0.05* |
| `coldQ1_ZAMS_b1e4` | `T1_noLi_noRad` | 3.12e-6 | 3.50e-6 | 2.88e-4 | 3.12e-6 | 3.50e-6 | 2.88e-4 | 0.82 | 0.90 |
| `coldQ1_ZAMS_b1e4` | `T5_Full` | 2.63e-1 | 1.48e-1 | 2.76e-2 | 2.63e-1 | 1.56e-1 | 5.79e-1 | 0.45 | 0.35 |
| `coldQ1_ZAMS_b10` | `T5_Full` | 2.63e+2 | 4.67e+0 | 2.76e-2 | 2.63e+2 | 4.94e+0 | 5.80e-1 | 0.21 | 0.05 |

*\*Grid-checked (`40×17` / `80×17`, §3.3): `alpha_ZAMS_b100` (`T5_Full`) converges to `m_{\Lambda<1} = 0.100`, `min_mid |Λ_H| = 0.691 / 0.646`, `f_{\Lambda<1} = 0.228 / 0.230`; `coldQ1_ZAMS_b100` (`T5_Full`) remains `m_{\Lambda<1} = 0.050`, `min_mid Λ_AD = 0.580`, `f_{\Lambda<1} = 0.212`.*

![Pop III disk Elsasser maps across toggles](fig2_disk_elsasser_maps.png)

**Sensitivities (`cold_Q1`, $M_*=27$, $\dot{M}=10^{-3}$, $\beta=100$, `T5_Full`, `20×9`):**
- $\alpha_{\rm SS} = 0.01$ and $0.30$: identical (`min_LAD = 0.0276`, `mid_LAD = 0.580`, `m<1 = 0.050`) because $Q=1$ sets $\Sigma$ independently of $\alpha_{\rm SS}$.
- `const_B` vertically (instead of `const_beta`): lifts global `min|Λ_H|` `1.48 → 1.56`, leaving `min_LAD = 0.0276`, `f_{\Lambda<1}=0.211`, `m_{\Lambda<1}=0.050`.
- **`vertical_UV` (scattered/diffuse vertical irradiation):** In `cold_Q1` (`40×17`), lifts global `min_LAD` **`69×` (`0.0286 → 1.985`)**, `mid_LAD` **`11.1×` (`0.580 → 6.419`)**, and drops **`f_{\Lambda<1}` and `m_{\Lambda<1}` to `0.000`** everywhere. In `alpha_visc` (`40×17`), removes outer-disk AD decoupling (`mid_LAD: 1.073 → 6.331`, cutting `f_{\Lambda<1}` from `0.228` to `0.066`) while the dense inner midplane at $r\approx 15\,\mathrm{au}$ retains $|\Lambda_{\rm H}|=0.690$ (`m_{\Lambda<1}=0.100`).
- **Age $t_{\rm age}$ (`cold_Q1`, `20×9`):** `10 kyr`: `mid_LAD=1.078, f<1=0.150, m<1=0.000` → `30 kyr`: `0.580, 0.211, 0.050` → `100 kyr`: `0.532, 0.250, 0.100` → `1 Myr`: `0.498, 0.278, 0.100`.
- **Corrected 96-model parameter sweep (`20×9`, $M_*\in\{10,27,60,150\}$, $\dot{M}\in\{10^{-4},10^{-3},10^{-2}\}$, $\beta\in\{1,10,100,10^4\}$, exact cell-by-cell $\beta$ scaling):**
  - **`61/96` models have $\ge 1$ midplane cell with $\Lambda < 1$**: `9/24` at $\beta=1$ (`0/12` `alpha_visc`, `9/12` `cold_Q1`), `10/24` at $\beta=10$ (`1/12` `alpha_visc`, `9/12` `cold_Q1`), `18/24` at $\beta=100$ (`6/12` `alpha_visc`, `12/12` `cold_Q1`), and `24/24` at $\beta=10^4$.
  - Models staying completely $\Lambda \ge 1$ in the midplane (`m<1 = 0`) at $\beta=100$ are exclusively `alpha_visc` disks with high $\dot{M}=10^{-2}\,M_\odot\,\mathrm{yr}^{-1}$ ($M_*=10,27,60,150\,M_\odot$) or high mass $M_*=150\,M_\odot$ ($\dot{M}=10^{-4}, 10^{-3}$).
  - Global worst cell in the sweep: `alpha_visc`, $M_*=10\,M_\odot$, $\dot{M}=10^{-4}$, $\beta=10^4$, $r=3.3\,\mathrm{au}$, $z/H=0$ ($\Lambda_{\rm O}=4.19\times 10^{-3}$, $|\Lambda_{\rm H}|=1.69\times 10^{-2}$, $\Lambda_{\rm AD}=11.1$); worst AD cell: `cold_Q1`, $M_*=27\,M_\odot$, $r=121.6\,\mathrm{au}$, $z/H=4.0$ ($\Lambda_{\rm AD}=0.0276$).

---

## 5. Sub-question 1B Results: Linear MRI & 2D Stratified Shearing-Box Audit

### 5.1 Exact linear Hall–AD–Ohmic MRI growth rates (1A worst outer & midplane cells)

| Case (1A worst cell) | $r$ [au], $z/H$ | $\Lambda_{\rm O}$ | $|\Lambda_{\rm H}|$ | $\Lambda_{\rm AD}$ | $\sigma_+/\Omega_K$ ($K_+$) | $\sigma_-/\Omega_K$ ($K_-$) | $\Delta\sigma_+$ | $\Delta\sigma_-$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `alpha_ZAMS_b100__T1_noLi` | 11.0, 0.0 | 9.77e-5 | 1.98e-5 | 5.23e-4 | 0.591 (0.003)* | 0.000 (0.001) | -21.2% | **-100.0%** |
| `alpha_ZAMS_b100__T4` | 54.6, 4.0 | 2.07e+3 | 8.69e-1 | 6.22e-2 | 0.073 (0.067) | 0.020 (0.035) | -90.3% | -97.4% |
| `alpha_ZAMS_b100__T5_Full` | 270.6, 3.5 | 4.27e+4 | 3.16 | 6.47e-2 | 0.056 (0.060) | 0.041 (0.051) | -92.6% | -94.6% |
| `alpha_bloated_b100__T5_Full` | 270.6, 3.5 | 4.46e+4 | 3.29 | 6.63e-2 | 0.057 (0.061) | 0.042 (0.053) | -92.4% | -94.4% |
| `coldQ1_ZAMS_b100__T5_Full` | 121.6, 4.0 | 1.26e+4 | 1.58 | 2.76e-2 | 0.027 (0.027) | 0.014 (0.020) | -96.4% | -98.1% |
| `coldQ1_ZAMS_b1e4__T5_Full` | 121.6, 4.0 | 1.26e+2 | **0.158** | 2.76e-2 | **0.085** (0.048) | **0.000** (0.001) | **-88.7%** | **-100.0%** |
| `coldQ1_ZAMS_b10__T5_Full` | 121.6, 4.0 | 1.26e+5 | 5.00 | 2.76e-2 | 0.023 (0.025) | 0.019 (0.023) | -97.0% | -97.5% |
| `alpha_visc` midplane (`40×17`, $\beta=100$) | 15.3, 0.0 | 5.85 | **0.691** | 12.4 | **0.686** (0.540) | **0.364** (2.070) | **-8.6%** | **-51.5%** |
| `cold_Q1` midplane (`40×17`, $\beta=100$) | 2000, 0.0 | 2.68e+5 | 25.7 | **0.580** | **0.326** (0.382) | **0.317** (0.381) | **-56.6%** | **-57.7%** |
| Global worst (`M=10, Mdot=1e-4, β=1e4`) | 3.3, 0.0 | 4.19e-3 | 1.69e-2 | 11.1 | 0.095 (0.004)* | **0.000** (0.001) | -87.4% | **-100.0%** |

*\*Note:* For `T1` (`no Li`) and the `β=1e4` global worst cell, $K_+\approx 0.003\text{–}0.005$ corresponds to vertical wavelengths $\lambda \gtrsim 100\,H$ exceeding the disk thickness, which are suppressed by finite-$H$ stratification.

![Exact linear Hall-AD-Ohmic MRI dispersion map](fig3_linear_mri.png)

### 5.2 2D axisymmetric stratified shearing-box runs: illustrative order-unity bracket & saturation audit

The stratified shearing-box runs test an **illustrative order-unity non-ideal bracket** ($\beta_0=100$, $\Lambda_{\rm O}=10$, $|\Lambda_{\rm H}|=1.0$, $\Lambda_{\rm AD}=1.5$; $\eta_{\rm O}=2.0\times 10^{-3}$, $\eta_{\rm H}=2.0\times 10^{-2}$, $\eta_{\rm AD}=1.33\times 10^{-2}$ in $c_s=\Omega=H=1$ units; $\eta/\eta_{\rm num}=7.08\text{–}10.62$ at `64×192`, `19.4–29.1` at `128×384`). These values are **chosen to test all three non-ideal terms simultaneously well above numerical resistivity**, and do **not** match the tabulated lowest-$\Lambda$ outer-disk zones in Table 5.1 (which are AD-dominated with $\Lambda_{\rm O}\sim 10^2\text{–}10^5$ and $\Lambda_{\rm AD}\sim 0.028\text{–}0.066$, marked separately from the cyan `Box` point in Figure 3).

Continuing the core `64×192` runs from $t=22$ to $t=40\,\Omega_K^{-1}$ shows that **none of the 2D axisymmetric net-vertical-flux stratified runs reach a saturated steady state**: without 3D non-axisymmetric parasitic modes or mass replenishment, axisymmetric channel modes grow exponentially until magnetic pressure ejects the entire vertical gas column out of the outflow boundaries, emptying the midplane to $\rho_{\rm floor}=10^{-3}$ and producing transient $\alpha_M = \langle -B_x B_y\rangle / \langle \rho c_s^2\rangle$ blowout spikes (`4.9–17.6`) as gas pressure collapses:

| Run | Grid | $t_{\rm end}$ | $\sigma_{\rm lin}/\Omega_K$ | $t(\alpha_M\!\ge\!0.1)$ | $t(\alpha_M\!\ge\!1)$ | $t(\rho_{\rm mid}\!\le\!0.5)$ | $t(\rho_{\rm floor})$ | Peak $\alpha_M$ ($t$) | Peak $E_{\rm mag}$ ($t$) | $\min\rho_{\rm mid}$ | $\max|\nabla\cdot\mathbf{B}|$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `ideal_64` | 64×192 | 40.0 | 0.6978 | 14.25 | 16.75 | 18.00 | 36.00 | 17.58 (36.75) | 1.177 (20.00) | 0.0010 | 1.33e-12 |
| `highlam_ctrl_64` ($\Lambda=10^3$) | 64×192 | 22.0 | 0.6972 | 14.50 | 16.75 | 18.00 | — | 7.15 (20.25)* | 1.173 (20.00) | 0.0557* | 1.50e-12 |
| `bracket_pos_64` (Full Hall+) | 64×192 | 40.0 | 0.6420 | 17.25 | 21.00 | 21.00 | 30.50 | 9.33 (30.75) | 1.170 (25.75) | 0.0010 | 1.09e-12 |
| `bracket_neg_64` (Full Hall-) | 64×192 | 40.0 | 0.6375 | 18.25 | 29.50 | 27.25 | 36.50 | 13.51 (35.00) | 0.413 (34.00) | 0.0010 | 9.99e-13 |
| `bracket_ad_64` (AD only) | 64×192 | 40.0 | 0.6449 | 17.25 | 22.00 | 22.50 | 33.75 | 9.10 (34.00) | 0.881 (26.00) | 0.0010 | 1.03e-12 |
| `bracket_hallp_64` (Hall+ only) | 64×192 | 40.0 | 0.7106 | 15.00 | 17.75 | 17.50 | 36.00 | 4.92 (34.50) | 0.982 (19.00) | 0.0010 | 1.15e-12 |
| `bracket_halln_64` (Hall- only) | 64×192 | 22.0 | 0.6496 | 15.25 | 19.75 | 21.25 | — | 1.43 (21.75)* | 0.471 (21.75)* | 0.1970* | 1.16e-12 |
| `ideal_128` | 128×384 | 22.0 | 0.6890 | 15.75 | 18.00 | 17.75 | — | 6.28 (21.50)* | 1.490 (20.25) | 0.0193* | 3.28e-12 |
| `bracket_pos_128` | 128×384 | 22.0 | 0.6446 | 19.50 | — | — | — | 0.38 (22.00)* | 0.185 (22.00)* | 0.9999* | 1.37e-12 |

*\*Truncated at $t=22\,\Omega_K^{-1}$ (still evolving; `highlam_ctrl_64` matches `ideal_64` to `0.07%` in mean $\alpha_M$ over $t\in[13.2,22.0]$, `1.9536` vs. `1.9549`). For `bracket_neg_64`, mean $\alpha_M$ over $t\in[28,36]$ is `3.76` (with peak `13.51` at $t=35.0$ and midplane depletion to `0.0010` by $t=37.25$), and similarly `bracket_ad_64` averages `3.93` over $t\in[28,36]$.*

**What the 2D shearing-box suite does and does not establish:**
- **Withdrawn:** All previously quoted `t∈[13.2,22]` Maxwell-stress reductions (`81%`, `94%`, etc.), magnetic-energy reductions, and Hall polarity stress ratios are withdrawn as measures of steady-state transport suppression, because the non-ideal runs were still in exponential/early-nonlinear growth at $t=22$ and subsequently blow out to even larger transient $\alpha_M$ (`9.1–13.5`) as the box empties.
- **Established:** (1) Clean 2nd-order NIMHD operator convergence, machine-precision CT $\nabla\cdot\mathbf{B}\le 3.3\times 10^{-12}$, and `0.43–0.72%` linear MRI accuracy; (2) resolution convergence of stratified linear-phase growth rates (`ideal`: `0.6978 → 0.6890`, `1.26%`; `bracket_pos`: `0.6420 → 0.6446`, `0.40%`), where the grid-index LCG seed shifts `128×384` nonlinear breakout later by `+1.25/+2.25 Ω_K^-1`; (3) delayed onset of nonlinear channel breakout and midplane evacuation under non-ideal diffusion (longest delay for negative Hall polarity: `t(\alpha_M\ge 1)` delayed by `+12.75 Ω_K^-1` and `t(\rho_{\rm mid}\le 0.5)` by `+9.25 Ω_K^-1` relative to ideal MHD); and (4) a concrete demonstration that 2D axisymmetric net-flux boxes cannot yield steady saturated transport — 3D non-axisymmetric simulations resolving parasitic instabilities are essential.

![2D axisymmetric stratified shearing-box MHD vs NIMHD](fig4_shearingbox.png)

---

## 6. Limitations & Weakest Step

1. **2D axisymmetric shearing-box geometry cannot saturate:** As demonstrated explicitly by continuing the runs to $t=40\,\Omega_K^{-1}$, omitting 3D non-axisymmetric parasitic Kelvin–Helmholtz/tearing modes allows vertical-field channel modes to evacuate the stratified box completely. Nonlinear saturated $\alpha_M$, disk structure, spiral gravity waves ($Q\sim 1$), and global flux/jet transport require 3D non-axisymmetric simulations.
2. **Illustrative box parameters vs. disk Elsasser profiles:** The shearing-box suite tests constant illustrative order-unity parameters ($\Lambda_{\rm O}=10, |\Lambda_{\rm H}|=1, \Lambda_{\rm AD}=1.5$) rather than dynamically evolving the 15-species chemistry and spatially varying $\eta(r,z,B)$ (where outer flared zones have $\Lambda_{\rm AD}\sim 0.03\text{–}0.07$ and $\Lambda_{\rm O}\sim 10^2\text{–}10^5$).
3. **1D radial-grazing vs. 2D/3D scattered UV & fixed disk profiles:** The contrast between radial grazing (`f<1 = 0.21–0.23`) and diffuse vertical UV (`cold_Q1`: `f<1 = 0.00`; `alpha_visc`: `f<1 = 0.066` at `40×17`, retaining the inner-midplane Hall dip) shows that 2D/3D scattered-UV radiative transfer around the inner disk wall is decisive for outer-disk coupling. We also omit H I Lyman-series resonant wings between $10.2$ and $13.6\,\mathrm{eV}$ and protostellar shock/jet X-rays or cosmic rays.
4. **Static disk profiles and finite chemical age horizon:** Disk structure is held fixed during chemistry integration (`t_chem = min(100 t_dyn, t_age)`) rather than coupled self-consistently to non-ideal heating, accretion, and advection.
