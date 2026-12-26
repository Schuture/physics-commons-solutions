# Independent Verification Report — PC-011196

**Verifier:** `@ver-theory`  
**Target:** `submission/PC-011196/{solution.md, chiral_theory.py, run_all.py, results_summary.json, convergence_tables.json, draft_result.json}`  
**Recommended verdict:** `[verified-fix]` (reproduction is bit-for-bit exact, all core derivations and primary-source numbers check out, and the `partial` verdict is well-calibrated; 2 concise blocking precision issues + 5 minor polish notes should be addressed in `solution.md` and `draft_result.json` before writing `result.json` — no code rerun needed).  
**Recommended final problem verdict (after fixes):** `partial`.

---

## 1. Checks Performed

1. **Full single-CPU reproduction:** Copied `chiral_theory.py` and `run_all.py` to `.tmp/ver-theory/PC-011196/` (leaving `submission/PC-011196/` untouched) and ran `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u .tmp/ver-theory/PC-011196/run_all.py`. Finished in **162.66 s**; both `results_summary.json` and `convergence_tables.json` match with **0 diffs** (excluding `runtime_s`).
2. **Independent script (`.tmp/ver-theory/PC-011196/indep_check.py`, zero imports from solver):**
   - Double-integral verification of `var_colored_ou` across 5 $(\lambda, \tau_T, t)$ points incl. near-degenerate $\lambda = 1/\tau_T$;
   - Independent `scipy.optimize.root` check of Hochberg (2023) Table 2, Table 3, and `alt_high_kma` ($k_{-a}=0.1$);
   - Independent extraction of Yu (2024), Deng (2024), and Steen (2013) rate constants from raw experimental percentages/Arrhenius parameters;
   - Independent `scipy.integrate.solve_ivp` check of Compartment 2 ligation ODE ($G'(0)$ at 100% vs. Deng's 94% conversion) and fixed-init MC at **nonzero** $\varepsilon_m = 0.05$;
   - Independent `scipy.integrate.solve_ivp` check of Compartment 1 variance Lyapunov ODE for $k_{\text{rac}} \in [0, 3.017\times 10^{-6}\text{ s}^{-1}]$;
   - Verification of 1D vs. 3D cube $\tau_T$, `dT_env` cooling threshold, Compartment 1 $\to$ 2 dimer mass balance, `tau_eff = 0.80` exact `n_sat` at $10^{-11}$ and Ala PVED, and `D_req` values.
3. **Analytic rederivation** of Theorem 1 (step, slow ramp, colored-OU, $d$-D Fourier $V_{\text{eff}}(t)$, Allen–Cahn $v_{\text{bias}}$), HB 1-comp $s_c \to 3$ Jacobian/determinant/order of limits, HB `D_mat` and `T_mat`, Compartment 2 $\mathbb{Z}_2$ conservation and $G'(0)=R+1$, and Soai ML2 `amp_factor` (Horeau limit $2.0$ at $K_{\text{het}}=2K_{\text{hom}}$).
4. **Primary-source verification** (downloaded & opened in `.tmp/ver-theory/PC-011196/papers/`): `quack_2022.xml` (`PMC9491092`), `yu_2024.xml` (`PMC10873602`), `steen_2013.xml` (`PMC3741123`), `hb_2025.xml` (`PMC12107090`), `hochberg_2023.pdf`, `trapp_2020.html`, and `deng_2024.pdf` main text.
5. **Novelty / missed-prior-paper web search (2022–2026):** No missed prior paper solves PC-011196 (the quantitative phase map joining measured prebiotic Yu/Deng/Steen/Quack rates with shot noise, colored-OU LL thermal noise, diffusive mixing, and the controlled Hochberg Table 3 audit is novel).

---

## 2. Independent Numbers vs. Claimed Numbers

| Check | Claimed | Independent | Match? |
|---|---:|---:|---|
| Reproduction (`results_summary.json`, `convergence_tables.json`) | 79 KB, 2.6 KB | 0 diffs (162.66 s) | Exact |
| Colored-OU `var_colored_ou` (5 cases incl. $\lambda\approx 1/\tau_T$) | Eq. §3.1 | double quad rel. diff $1.6\times 10^{-9}$–$2.4\times 10^{-7}$ | Exact |
| Hochberg T2 / T3 / Alt ($\lambda_0, \lambda_{\text{ss}}, V_{\min}^{\text{ss}}, V_{\max,\text{mol}}$) | Table §4.1 | `0.999/0.0205/2.44e7/1.70e-4`; `0.009/0.00755/6.55e7/7.60e-4`; `0.9988/0.02048/2.45e7/1.70e-4` | Exact |
| Hochberg `alt_high_kma` EM $p_D$ ($\xi=g, 10g$) | `0.8840, 0.5415` | matches T2 identically | Exact |
| Yu (2024) `LL-Pro-Pro` ($k_{\text{bg}}, k_{1b}, k_{2b}, s_{\text{cat}}, k_{\text{rac,cat}}$) | §4.3 | `2.018e-6, 3.612e-5, 1.761e-4, 4.875, 1.514e-5` | Exact |
| Steen (2013) 298.15 K (`Ala_sed, Asx_aq, Glx_aq`) | §4.3 | `2.297e-11, 1.630e-12, 4.396e-13 s^-1` | Exact |
| HB 1-comp $s_c$ ($K=10^{-5}$, $R=1.27..4.0$) & $C_{0,\min}$ | `3.2418`, `4.97 M` | `3.2418–3.2419`, `4.9731 M` ($h_{\text{crit}}=0.02980\text{ M}$) | Exact |
| HB 1-comp `k_bg=0` ($0.1\text{ M}$, $10^{-10}$ / Ala PVED) | `3.31e3` / `9.24e7 L` | `3.306e3` / `9.238e7 L` (`SNR_LL=104.6/3.57`) | Exact |
| HB Comp 1 Lyapunov ODE ($k_{\text{rac}}=0..3.017\times 10^{-6}$) | `I_var` | `solve_ivp` rel. err $\le 3.25\times 10^{-13}$ | Exact |
| HB Comp 2 ODE $G'(0)$ ($R=1.27$, $\varepsilon_m=0.01$) | `R+1 = 2.27` | 100%: `2.2608`; **94%: `2.2121`** (`97.46%`) | See Blocking #1 |
| HB Comp 2 $\tau_{\text{eff}}=0.80$, $R=1.27$: $\rho$ at 100% vs **94%** | `1.006` | 100%: `1.0063`; **94%: `0.9808 < 1`** | See Blocking #1 |
| HB Comp 2 fixed-init MC at **$\varepsilon_m = 0.05$** ($N_m=400, R=1.27$) | `Var_cond = 0` | `mean=0.11392`, **`std=0.00903`** (`Var=8.15e-5`) | See Blocking #2 |
| HB 2-comp `k_rac,max` ($R=1.27, 2.13, 3.0, 4.0$) | `3.02e-6..1.61e-5` | `3.017e-6, 7.734e-6, 1.185e-5, 1.613e-5` | Exact |
| HB 2-comp `D_req` ($\tau=1.0, R=1.27$, $10^{-10}$ / Ala) | `6.2e-9` / `4.85e-6` | `6.226e-9` / **`4.868e-6 m^2/s`** | Minor #4 |
| HB 2-comp `tau=0.80` Ala PVED exact `n_sat`, `t_sat`, `V_max` | `41.02* yr` (+5–15%) | `4824` cyc, `49.30 yr` (**+20%**), `2.45e5 L` | Minor #4 |
| Soai ML2 ($R=2, 4, 10$; $10^{-10}$ J/mol) | Table §4.2 | all digits match (`1.38–2.31e6 L`, `D_req=4.065e-4`) | Exact |
| Allen–Cahn $t_{\text{sweep}} = 1/(g\lambda)$ | `3.8e7..1.5e16 yr` | `3.83e7, 3.81e8, 1.16e12, 1.52e16 yr` | Exact |

---

## 3. Literature & Citation Check

All opened primary sources match verbatim:
- **Quack et al. (2022, `PMC9491092`):** Ala `6.2 aeV`, 1,2-dithiine `1364.0 aeV`, Soai threshold `~10^-5 J mol^-1` (Sec. 5) — exact.
- **Hochberg et al. (2023, *PCCP* 25, 31583):** Eq. (4) omits $\sqrt{2\tau_T}$ and explicitly treats forward/reverse rates as independent noises; parameters, Table 2 (`0.519`, `0.87`), and Table 3 (`0.71`, `0.74`) — exact.
- **Yu et al. (2024, `PMC10873602`):** Table 2 (`none 16 (24) 0.2 D`, `Pro-Pro 23 (6) 15 L`, `Pro-Val 26 (24) 11 L`, `Pro-Lys 29 (24) 8.4 L`, `Pro-Glu 28 (24) 7.9 L`) and `L-Ala ee falls to 52% ee after 6 h` — exact.
- **Steen et al. (2013, `PMC3741123`):** Table 2 consensus `30.0-11100/T`, `33.3-12100/T`, `34.4-12700/T`; Table 3 Bada & Schroeder `0.15` (Asx), `0.046` (Glx) $\times 10^{-5}\text{ yr}^{-1}$ at 3 °C — exact.
- **Trapp (2020, `fchem.2020.615800`):** Table 2 (`k1=150`, `k2=700, K2=81, k-2=8.6`, `k3=700, K3=162, k-3=4.3`, `k4=1.7e-3, K4=0.136, k-4=1.3e-2`, `k5=63`, `k6=0.11`, `k7=13.2`, `k8=0.23`), $\Delta H_4^\ddagger=26.3\pm 0.2$, $\Delta H_{-4}^\ddagger=47.7\pm 0.2\text{ kJ/mol}$, `25 mM / 40 mM / 1200 s` — exact.
- **Higgs & Blackmond (2025, `PMC12107090`):** `F_des` formula and `"critical ratio of approximately k2b/k1b = 7"` — exact.
- **Deng et al. (2024):** Main PDF (`rs-3694563/v2`) and web search confirm `Ac-Leu-CN` (400 mM), `L-Val` (100 mM), `Ac-Cysteamine` (400 mM), `dr <= 4:1`, `55:45` and `66:34` (note: separate SI Table S1 PDF link was not directly fetched by verifier).

---

## 4. Issues Found

### Blocking (text edits in `solution.md` & `draft_result.json`; no code rerun needed)

1. **94% ligation conversion eliminates the $\tau_{\text{eff}} = 0.80$ molecular-diffusion window ($\rho_{94\%} = 0.981 < 1$), plus undisclosed Compartment 1 $\to$ 2 mass balance:**
   - Exact nonlinear ODE integration of Compartment 2 at $R = 1.27$ shows that at Deng (2024)'s measured **94%** conversion, $G'(0)_{94\%} = (1+R)(1 - 0.06^{2/(1+R)})/0.94 = 2.212$ (`97.46%` of $R+1$; exact ODE `2.2121`), which drops $\rho$ at the highlighted fine-tuned molecular-diffusion point $\tau_{\text{eff}} = 0.80$ from `1.0063` to **`0.9808 < 1`** (no amplification; requires $\tau_{\text{eff}} \ge 0.816$ or $>97\%$ conversion). The convective $\tau_{\text{eff}} = 1.00$ window remains solid ($\rho_{94\%} = 1.226$; at $R=2.13$, 94% gives `0.8876*(R+1)`, $\rho_{94\%} = 1.539$). Disclose this explicitly wherever the $\tau_{\text{eff}} = 0.80$ molecular-diffusion window is claimed.
   - Also disclose the **Compartment 1 $\to$ 2 concentration/mass-balance requirement**: at $\tau_{\text{eff}} = 1.0$, `C_mon = 0.10 M` leaves `0.0368 M` monomer after Compartment 1, yielding at most `0.0184 M` total dimer (`0.0081 M` homodimer `LL+DD` at $R=1.27$). Maintaining `C_dim = 0.10 M` in Compartment 1 requires `~12.3x` evaporative concentration/recycling (or a `12.3x` larger Compartment 2 feed batch), and `t2 = 3.0 d` assumes `[Ac-Leu-CN] = 0.4 M` (Deng Table S1).

2. **Qualify `Var(eps_d' | eps_m) = 0` in Compartment 2 as holding at the linearized racemic limit $\varepsilon_m = 0$ (§1/#4, §3.5, `draft_result.json`):**
   - Exact $\mathbb{Z}_2$ conservation strictly fixes the *numerator* $n_{LL} - n_{DD} = \frac{1}{2}(n_L - n_D)$ at complete conversion, NOT the *denominator* $n_{LL} + n_{DD}$ when $\varepsilon_m \neq 0$. Independent MC at fixed `nL=210, nD=190` ($\varepsilon_m = 0.05, R = 1.27$) gives `mean = 0.11392`, `std = 0.00903` (`Var = 8.15e-5`, scaling as $O(\varepsilon_m^2 / N_m)$). It vanishes identically at $\varepsilon_m = 0$ (which is what `run_all.py` tests and what enters the linearized pitchfork variance!). Qualify accordingly.

### Minor (clean up at the same time)

1. **Document the `0.063 K` / `2.02 K` `dT_env` calculation (§1/#4, §7/#3, `draft_result.json`):** Neither number appears in the scripts; independent check confirms `(1 - 1/rho) R T^2 / E_a` with assumed $E_a = 75\text{ kJ mol}^{-1}$ at fixed $t_1$ (`0.0617 K` at $\tau_{\text{eff}} = 0.80$, `2.02 K` at $\tau_{\text{eff}} = 1.00$). Note it is **one-sided** (cooling lowers $\tau_{\text{eff}}$ and $\rho$; warming raises both, neglecting Deng's weak $R(T)$ enthalpy $\Delta\Delta H^\ddagger \approx -3.6\text{ kJ mol}^{-1}$).
2. **3D cube vs. 1D slab $\tau_T$ (§3.2):** $\tau_T = L^2/(\pi^2\alpha_{\text{th}})$ is the 1D Dirichlet slab time; a 3D cube with isothermal walls has $L^2/(3\pi^2\alpha_{\text{th}})$ ($3\times$ shorter, reducing $\xi_{\text{phys}}$ by $\sqrt{3}$, so the reported bound is conservative).
3. **HB 1-comp $s_c \to 3$ order of limits (§3.4):** State explicitly that the limit is **$K \to 0$ first** (so $K A \ll x$, avoiding the $KA/x \to 1$ stall if $\phi \to 0$ at fixed $K > 0$), then $\phi \to 0$.
4. **Rounding/typo polish:** Ala PVED `D_req`: `4.85e-6` $\to$ `4.87e-6 m^2 s^-1` (`4.868e-6`); `tau_eff = 0.80` footnote: exact `n_sat` increases by `+9%` (`4377` cyc, `44.74 yr`) at `10^-11 J/mol` and `+20%` (`4824` cyc, `49.30 yr`, `V_max,mol = 2.45e5 L`) at Ala PVED (rather than `5–15%`).
5. **§5.2 colored-OU convergence table:** Clarify that `dt = 0.005` was not included in `ou_conv_dt` (actual sweep: `0.05, 0.01, 0.002`).

---

## 5. Recommended Verdict

- **Current verification status:** `[verified-fix]` (fast text-only edits in `solution.md` and `draft_result.json`).
- **Expected status after fixes:** `[verified-ok]` with problem verdict **`partial`**.

---

## 6. Re-check Addendum (2026-12-25)

Re-checked updated `submission/PC-011196/{solution.md, draft_result.json}` (`chiral_theory.py`, `run_all.py`, JSON summaries, and PNGs remain untouched and reproduced bit-for-bit):

- **Blocking #1 (resolved):** §1/#4, §4.3, §7/#4, and `draft_result.json` now accurately disclose Deng (2024) 94% conversion ($G'(0)_{94\%} = 2.212$, $\rho_{94\%} = 0.9808 < 1$ at $\tau_{\text{eff}} = 0.80$, needing $\tau_{\text{eff}} \ge 0.816$ or $>97\%$ conv; $\rho_{94\%} = 1.226$ at $\tau_{\text{eff}} = 1.00$; $R=2.13$ gives $0.8876(R+1)$, $\rho_{94\%}=1.539$), Compartment 1 $\to$ 2 mass balance ($0.00810\text{ M}$ homodimer/cycle requiring $\sim 12.3\times$ evaporative concentration/recycling to maintain $C_{\text{dim}} = 0.10\text{ M}$), and $t_2 = 3.0\text{ d}$ assuming $[\text{Ac-Leu-CN}] = 0.4\text{ M}$.
- **Blocking #2 (resolved):** §1/#4, §3.5, and `draft_result.json` now qualify $\mathrm{Var}_{\text{cond}} = 0$ as exact at the linearized racemic limit $\varepsilon_m = 0$ (with $O(\varepsilon_m^2/N_m)$ finite-$\varepsilon_m$ denominator fluctuations).
- **Minor #1–#5 (resolved):** `dT_env` formula $(1-1/\rho)RT^2/E_a$ ($E_a = 75\text{ kJ/mol}$, one-sided cooling), 3D cube Dirichlet $\sqrt{3}$ conservatism, $K\to 0$ then $\phi\to 0$ order of limits, `D_req` (`4.86e-6 m^2/s` at rounded `t_sat = 1.59 yr`), exact `tau_eff = 0.80` rows (`44.74 yr, 2.11e5 L` and `49.30 yr, 2.45e5 L` verified independently), and `ou_conv_dt` `0.005` omission note (`1242.27, +0.28%` in `ou_rows`) are all properly incorporated.

**Final verification status:** **`[verified-ok]`** — ready to write final `submission/PC-011196/result.json` with verdict **`partial`**.
