# PC-001513 (`partial`): Multi-Angle, Multi-Energy Fast Flavor Conversion Closures in a 1D Steady Burrows–Goshy Accretion-Shock Model

This folder contains the self-contained code, bundled 3D Fornax neutrino luminosity/energy data, generated tables, figures, and full technical write-up ([solution.md](solution.md)) for a `partial` result on open problem **PC-001513** (*Feedback of collective neutrino flavor conversion on a core-collapse supernova*).

## Scope and Framing

- **What is solved:** A 1D steady-state Burrows–Goshy (1993) stalled accretion-shock and gain-layer hydrodynamics model ($M_{\rm PNS} = 1.4\,M_\odot$, $R_\nu = 40\,\text{km}$, $Y_e = 0.5$, exact Rankine–Hugoniot strong-shock jump with $8.8\,\text{MeV/nucleon}$ Fe dissociation capped at $0.35 v_1^2$ beyond $R_s = 153.1\,\text{km}$, photon + relativistic $e^\pm$ + nucleon EOS, exact free-nucleon weak heating/cooling, implicit `Radau` IIA integration) coupled to **8 conservation-checked multi-angle, multi-energy fast flavor conversion (FFC) subgrid prescriptions** applied to genuine sign-reversing ELN–XLN angular crossings (`none`, `akaho_bgk_3f`, `ect_box_2f`, `ect_power_2f`, `gt26_edep_2f`, `gt26_edep_3f`, `gt26_fd_2f`, `swap_tail_3f`).
- **Primary independent variables:** All headline critical-luminosity shifts $\Delta L_{\nu_e,\rm crit}/L_{\nu_e,\rm crit}$ (negative helps shock revival) are stated **directly as functions of the prescribed source neutrino spectral ratios** $(L_{\nu_x}/L_{\nu_e}, \langle E_{\nu_x}\rangle/\langle E_{\nu_e}\rangle)$, **inner boundary condition** ($\rho(R_\nu) = 10^{11}\,\text{g cm}^{-3}$ vs. $\tau_{\nu_e}(R_\nu) = 2/3$), **angular crossing geometry** (baseline crossing depth $A/B = 0.4$ and fixed minor crossing-sector angular weight $W_{\min} = 0.35$, actual $N_\mu = 32$ Gauss–Legendre weight $0.357$, varied across $W_{\min} = 0.10\text{–}0.70$), and **onset radius** $r_{\rm FFC}$.
- **Illustrative $\dot{M}$ labels only:** This 1D steady-state model does **not** internally map mass accretion rate $\dot{M}$ to emitted source spectra. Holding source spectra fixed across an $8\times$ change in $\dot{M}$ ($0.10\text{–}0.80\,M_\odot\,\text{s}^{-1}$) produces a `0.00 pp` span in $\Delta L_{\rm crit}/L_{\rm crit}$ under $(\rho=10^{11}, \text{decoupling})$ and $\le 1.0\,\text{pp}$ under $\tau_{\nu_e}(R_\nu)=2/3$ or finite $r_{\rm FFC}$, whereas varying $L_{\nu_x}/L_{\nu_e}$ alone at fixed $\dot{M}$ swings $\Delta L_{\rm crit}/L_{\rm crit}$ across zero and reverses its sign. Any $\dot{M}$ labels paired with a 5-point spectral sequence (`illustrative_spectral_trajectory` in `bg93_Lcrit_curves.csv`, plus the paired states in `fixed_L_shock_radius.csv` and `sensitivity_rffc_AB.csv`) are **strictly illustrative** and are not derived from a simulation fit.
- **What remains open:** Time-dependent 2D/3D general-relativistic radiation hydrodynamics with self-consistent in-situ ELN-crossing generation, swapping dynamics, $Y_e$ evolution, multi-D convection/SASI, proto-neutron-star cooling feedback linking $\dot{M}$ to source spectra, and full emitted-signal predictions.

## Summary of Main Quantitative Results (Matching `solution.md`)

1. **Primary dependence on $L_{\nu_x}/L_{\nu_e}$ and inner boundary condition at baseline $(A/B = 0.4,\; W_{\min} = 0.35)$ (`spectral_ratio_Lcrit_grid.csv`, `solution.md` Sec. 2):**
   - At fixed $\langle E_{\nu_x}\rangle/\langle E_{\nu_e}\rangle = 1.35$ ($E_e = 12.0, E_{\bar\nu_e} = 14.5, E_x = 16.2\,\text{MeV}$, $L_{\bar\nu_e}/L_{\nu_e} = 0.90$, $R_\nu = 40\,\text{km}$, $Y_e = 0.5$, decoupling-layer FFC, fixed inner density $\rho(R_\nu)=10^{11}\,\text{g cm}^{-3}$, obeying exact $\Delta L_{\rm crit}/L_{\rm crit} = q_{\rm heat\_ratio}^{-1} - 1$ strictly independent of $\dot{M}$ and $R_\nu$) across $L_{\nu_x}/L_{\nu_e} = 0.40, 0.50, 0.55, 0.60, 0.65, 0.70, 0.85, 1.05$:
     - `akaho_bgk_3f` (and identical `gt26_edep_3f`): `+18.19, +9.94, +6.24, +2.77, -0.47, -3.52, -11.63, -20.54%`
     - `gt26_fd_2f` (crossing-scaled smooth Fermi–Dirac 2f): `+18.84, +10.89, +7.37, +4.10, +1.05, -1.80, -9.32, -17.54%`
     - `swap_tail_3f` (high-$E$ swap ceiling $R_{\rm high}=0.05$): `+16.96, +7.45, +3.25, -0.64, -4.25, -7.61, -16.44, -25.99%`
     - `ect_box_2f` / `ect_power_2f`: `+13.05, +7.28, +4.61, +2.07, -0.35, -2.66, -8.98, -16.24%`
   - Replacing $\rho(R_\nu) = 10^{11}\,\text{g cm}^{-3}$ with $\tau_{\nu_e}(R_\nu) = 2/3$ introduces an opacity factor $L_{\rm eff,crit}(\kappa_1)/L_{\rm eff,crit}(\kappa_0) \propto (\kappa_1/\kappa_0)^{0.1422}$ (at reference $\dot{M} = 0.35\,M_\odot\,\text{s}^{-1}$), raising $\Delta L_{\rm crit}/L_{\rm crit}$ by `+2.19` to `+4.07 pp` across $L_x/L_e = 0.40\text{–}1.05$ for the three headline closures (`+2.47` to `+3.42 pp` BGK; `+2.19` to `+3.18 pp` FD; `+2.75` to `+4.07 pp` Swap) and shifting the zero-crossing $(L_{\nu_x}/L_{\nu_e})_{\rm crit}$ upward by `+0.046` to `+0.048` (at $E_x/E_e = 1.35$: BGK `0.6425 → 0.6888`, `gt26_fd_2f` `0.6681 → 0.7145`, `swap_tail_3f` `0.5915 → 0.6374`).

2. **Fixed-spectra $\dot{M}$-invariance vs. $L_{\nu_x}/L_{\nu_e}$ sign reversal at fixed $\dot{M}$ (`mdot_invariance_check.csv`, `sensitivity_Lx_over_Le.csv`, `solution.md` Sec. 3):**
   - Holding spectra fixed at $(L_x/L_e = 0.70, E_x/E_e = 1.35)$ across $\dot{M} = 0.10\text{–}0.80\,M_\odot\,\text{s}^{-1}$ gives a total $\Delta L_{\rm crit}/L_{\rm crit}$ span of `0.00 pp` under $(\rho=10^{11}, \text{decoupling})$, `0.67–1.02 pp` under $(\tau_{\nu_e}=2/3, \text{decoupling})$, and `0.04–0.60 pp` under finite $r_{\rm FFC}$.
   - Varying only $L_{\nu_x}/L_{\nu_e}$ at fixed $\dot{M}$ reverses the sign under both inner BCs (e.g., at fixed $\dot{M}=0.20$: BGK $\rho=10^{11}$ swings from `+12.99%` at $0.45$ and `+5.25%` at $0.55$ to `-12.68%` at $0.85$ and `-17.37%` at $0.95$; at fixed $\dot{M}=0.55$: `+17.45%` at $0.40$ and `+9.19%` at $0.50$ to `-4.28%` at $0.70$ and `-9.84%` at $0.80$).

3. **33 bundled 3D Fornax snapshots at baseline $(A/B = 0.4,\; W_{\min} = 0.35)$ (`fornax_snapshots_heating_shift.csv`, `fornax_bg93_tau23.csv`, `solution.md` Sec. 1):**
   - Across 9 progenitors (`9M–60M`, $t = 0.20\text{–}0.70\,\text{s}$, $L_x/L_e \in [0.423, 0.946]$, $E_x/E_e \in [1.089, 1.401]$): under $\rho = 10^{11}$, `5/33` help shock revival for BGK (`-14.05%` to `+27.31%`), `ect_power_2f`, and `gt26_edep_*`, `3/33` for `gt26_fd_2f` (noting a `~2 pp` `NE=48` GL-snapping sensitivity on `9M t=0.20 s`), and `11/33` for `swap_tail_3f` (`-19.49%` to `+30.09%`).
   - Under $\tau_{\nu_e}(R_\nu) = 2/3$, all five quasi-stationary closures drop to `3/33` (`9M t=0.20 s` and `12M t=0.70 s` flip from `-1.30%` to `+1.96%` and `+1.38%` under BGK) and `swap_tail_3f` drops to `5/33` as all six of its $\rho=10^{11}$ sign flips over BGK revert to hindering (`+0.56%` to `+2.10%`).

4. **Sensitivity to minor crossing-sector angular weight $W_{\min} \in [0.10, 0.70]$ (`sensitivity_Wmin_thresholds_fornax.csv`, `sensitivity_Wmin_Lcrit_shifts.csv`, `sensitivity_Wmin_fornax_snapshots.csv`, `solution.md` Sec. 4):**
   - Because $W_{\min} = 0.35$ is an illustrative schematic baseline choice rather than uniquely fixed by CCSN transport, varying $W_{\min}$ from `0.10` to `0.70` (actual $N_\mu = 32$ GL weight `0.118` to `0.732`) at $A/B = 0.4, E_x/E_e = 1.35$ shifts the zero-crossing $(L_x/L_e)_{\rm crit}$ strongly downward:
     - `akaho_bgk_3f` / `ect_*` / `gt26_edep_*`: `0.6938 → 0.5765` ($\rho=10^{11}$) and `0.7438 → 0.6180` ($\tau_{\nu_e}=2/3$)
     - `gt26_fd_2f` (production `NE=48`): `0.7299 → 0.5932` ($\rho=10^{11}$) and `0.7801 → 0.6348` ($\tau_{\nu_e}=2/3$); under exact $E_{\rm th}$-split continuum-energy quadrature (`wmin_extra_audit.json`, removing the `NE=48` $S(E_{\rm th}^+)$ GL-snapping bias), `gt26_fd_2f` converges to `0.6885 → 0.5729` (within `-0.005` of BGK) and `3/33 → 17/33` Fornax counts (`5/33` at $W_{\min}=0.35$)
     - `swap_tail_3f`: `0.6387 → 0.5307` ($\rho=10^{11}$) and `0.6883 → 0.5719` ($\tau_{\nu_e}=2/3$)
   - This `-0.117` shift in BGK $(L_x/L_e)_{\rm crit}$ exceeds both the closure spread (`-0.051`) and the inner-BC shift (`+0.046`), flips the sign of $\Delta L_{\rm crit}/L_{\rm crit}$ in the intermediate spectral-ratio band (e.g., BGK $\rho=10^{11}$ at $L_x/L_e=0.60$: `+4.77% → -2.01%`; at $0.65$: `+2.17% → -6.02%`, and even flips fixed-$L$ stalled shock radius at $L_x/L_e=0.65$ from `-1.0%` contraction to `+6.6%` expansion while doubling $\Delta\langle E_{\nu_e}\rangle$ from `+0.77` to `+1.46 MeV`; extreme ratios $L_x/L_e \le 0.50$ stay hindering and $\ge 0.85$ stay helping for all closures, $W_{\min}$, and both BCs), and shifts the 3D Fornax helping counts from `3/33 → 17/33` for BGK under $\rho=10^{11}$ (`3/33 → 14/33` in exact continuum split-angle quadrature and at $N_\mu = 128$, `0.6980 → 0.5816`; `3/33 → 7/33` under $\tau_{\nu_e}=2/3$, confirmed to `0.02–0.05 pp` by fine-$R_s$ `0.2 km` BG93 solves), `3/33 → 11/33` (`3/33 → 10/33` continuum; `3/33 → 6/33` under $\tau_{\nu_e}=2/3$) for `gt26_fd_2f`, and `5/33 → 20/33` (`3/33 → 17/33` under $\tau_{\nu_e}=2/3$) for `swap_tail_3f`. Furthermore, $15\%$ deeper $\nu_x$ decoupling ($R_{\nu_x}/R_\nu = 0.85$) at fixed $W_{\min}=0.35$ swings BGK $(L_x/L_e)_{\rm crit}$ from `0.5697` (forward crossing, `17/33`) to `0.8822` (oblique crossing, `2/33`).
   - Conversely, the inner-BC upward threshold shift (`+0.041` to `+0.050`), the high-$E$ swap-ceiling reduction below BGK (`swap_tail_3f` lowering $(L_x/L_e)_{\rm crit}$ by `-7.94%` relative to BGK at $E_x/E_e=1.35$ and `-8.46%` at $1.40$ at every $W_{\min}$), and fixed-spectra $\dot{M}$-invariance (`<= 0.90 pp` verified directly at $W_{\min}=0.10, 0.35, 0.70$) all hold across the full $W_{\min} = 0.10\text{–}0.70$ range.

## Reproduction

```bash
bash run.sh
```

The script is 100% self-contained (zero network calls; uses the bundled 27-file `data_angave/` directory, default `WORKERS=2`, runtime ~38 min on 2 CPU cores) and regenerates every CSV, figure (`fig1`–`fig4`), `summary.json`, and `wmin_extra_audit.json` directly from `physics_bg.py`, `analyze_pc001513.py`, and `audit_wmin_extra.py` (`634` deduplicated `Radau` IIA BG93 solves + fine-$R_s$, exact split-angle, fixed-$L$ $R_s$, and angular-ablation audits, `0` fallbacks).

## File Inventory

| File / Directory | Description |
|---|---|
| `README.md` | Overview, restated spectral-ratio / inner-BC / $W_{\min}$ summary, and file inventory |
| `solution.md` | Full technical write-up, derivations, tables, verification, and limitations |
| `result.json` | Machine-readable claim, scope, closest prior work, verification, and weakest step |
| `physics_bg.py` | EOS, Rankine–Hugoniot shock jump, weak heating/cooling, angular crossing builder, and 8 FFC closures + Stage 0 self-tests |
| `analyze_pc001513.py` | Master driver generating primary CSV tables, `summary.json`, and `fig1`–`fig4` |
| `audit_wmin_extra.py` | Supplementary verification driver ($N_\mu=32/64/128$ convergence, exact split-interval continuum $W_{\min}$, deeper $\nu_x$ decoupling, fixed-$L$ $R_s$/$\Delta\langle E_{\nu_e}\rangle$ vs. $W_{\min}$, `gt26_fd_2f` exact $E_{\rm th}$-split energy convergence, universal ELN angular-ratio identity & smooth forward-peaked crossings, fine-$R_s$ borderline $\tau_{\nu_e}=2/3$, and $W_{\min}=0.10/0.70$ $\dot{M}$-invariance) |
| `run.sh` | Single-command end-to-end reproduction script |
| `summary.json`, `wmin_extra_audit.json` | Aggregated diagnostics, thresholds, conservation audit, $W_{\min}$ checks, fine-$R_s$ audits, and fallback counts |
| `data_angave/` | Bundled 27 angle-averaged 3D Fornax neutrino files (`9M–60M`, 3 species; Vartanyan et al. 2019b; Burrows et al. 2020) |
| `bifurcation_curves.csv`, `bifurcation_curves_tau23.csv` | Zero-crossing $(L_x/L_e)_{\rm crit}(E_x/E_e)$ curves at baseline $(A/B=0.4,\; W_{\min}=0.35)$ under $\rho=10^{11}$ and $\tau_{\nu_e}=2/3$ |
| `spectral_ratio_Lcrit_grid.csv`, `spectral_ratio_2d_surface.csv` | Primary BG93 $\Delta L_{\rm crit}/L_{\rm crit}$ grid across $L_x/L_e=0.40\text{–}1.05$ ($E_x/E_e=1.35$) and 2D $(E_x/E_e, L_x/L_e)$ surface under both inner BCs |
| `sensitivity_Lx_over_Le.csv`, `mdot_invariance_check.csv` | $L_x/L_e$ sign-reversal sweeps at fixed $\dot{M}=0.20, 0.55$ and fixed-spectra $\dot{M}$-invariance checks across $\dot{M}=0.10\text{–}0.80$ |
| `fornax_snapshots_heating_shift.csv`, `fornax_bg93_tau23.csv` | All 33 3D Fornax snapshots at baseline $W_{\min}=0.35$ plus direct BG93 $\rho=10^{11}$ and $\tau_{\nu_e}=2/3$ verification on 13 key snapshots |
| `sensitivity_Wmin_thresholds_fornax.csv`, `sensitivity_Wmin_Lcrit_shifts.csv`, `sensitivity_Wmin_fornax_snapshots.csv`, `sensitivity_Wmin_angular_ablations.csv` | Full $W_{\min} \in [0.10, 0.70]$ sensitivity of thresholds, direct BG93 $\Delta L_{\rm crit}/L_{\rm crit}$ shifts and sign flips, 33-snapshot Fornax counts, $N_\mu=32/64/128$ convergence, and deeper-$\nu_x$ decoupling ablations |
| `bg93_Lcrit_curves.csv` | Fixed-ratio benchmark (`fixed_ratios_Lx070`) and explicitly labeled `illustrative_spectral_trajectory` ($\dot{M}$ labels illustrative only) |
| `fixed_L_shock_radius.csv`, `sensitivity_rffc_AB.csv` | Fixed-$L$ stalled shock-radius response and $(r_{\rm FFC}, A/B)$ sensitivity at illustrative spectral states |
| `convergence_table.csv` | ODE (`Radau` vs. independent `RK4`) and $(N_E, N_\mu)$ quadrature convergence table |
| `fig1_bifurcation_map_fornax.png` | Bifurcation map in $(E_x/E_e, L_x/L_e)$ with 33 Fornax snapshots ($A/B=0.4,\; W_{\min}=0.35$) |
| `fig2_bg93_Lcrit_bifurcation.png` | Primary $L_x/L_e$ & inner-BC dependence and $\dot{M}$-invariance vs. $L_x/L_e$ sign-reversal diagnostic ($W_{\min}=0.35$) |
| `fig3_rffc_sensitivity.png` | Onset-radius $r_{\rm FFC}$ sensitivity at illustrative enhancing vs. suppressing states ($W_{\min}=0.35$) |
| `fig4_wmin_sensitivity.png` | Zero-crossing threshold $(L_x/L_e)_{\rm crit}$ and 3D Fornax helping counts vs. minor crossing-sector angular weight $W_{\min}$ |
