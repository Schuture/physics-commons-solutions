# PC-004214: Coupled Electron and Proton Firehose Instabilities in the Expanding Solar Wind

**Verdict:** `partial` (linear Vlasov–Maxwell theory and coupled 2D-spectrum expanding-box electromagnetic quasilinear evolution at physical proton-to-electron mass ratio $\mu = m_p/m_e = 1836$ vs. reduced $\mu \in \{25, 100, 400\}$; fully nonlinear saturation beyond weak-turbulence quasilinear validity remains open).

For the full technical write-up, equations, benchmarks, and convergence analysis, see [`solution.md`](solution.md). The authoritative machine-readable summary is [`result.json`](result.json) (`draft_result.json` is superseded).

---

## Summary of Results

In a collisionless, homogeneous electron–proton plasma with $T_{s\parallel} > T_{s\perp}$ ($A_s \equiv T_{s\perp}/T_{s\parallel} < 1$, $\beta_{s\parallel} \equiv 8\pi n_s T_{s\parallel}/B_0^2$) in a perpendicular expanding box ($a_\perp(t) = 1 + t/\tau_{\rm exp}$, $B_0, n \propto a_\perp^{-2}$, $a_\parallel = 1$):

### 1. Expanding-Box Coupled Quasilinear Evolution at $\mu = 1836$

- **Base expanding run ($\beta_{p0}=\beta_{e0}=1.0$, $\tau_{\rm exp}\Omega_{p0}=520$, equal CGL anisotropy, $a_\perp: 1 \to 2.5$):**
  - Proton-scale firehose turns on earlier when both species are coupled: $a_{\perp,\rm onset} = 1.458$ (`joint`) vs. $1.761$ (`p_only` and `uncoupled_add`, $-40\%$ in time), before oblique aperiodic electron firehose (a-EFI) activates.
  - Final proton anisotropy is more isotropic: $A_p = 0.773$ (`joint`) vs. $0.633$ (`p_only` / `uncoupled_add`), with $A_e = 0.523$ and $W_{p,\rm pk} = 0.592$ vs. $0.401$.
  - **Electrons supply 62.1% of the energy extracted by proton-scale firehose modes** (`60.2–64.9%` across convergence refinements and pure-a-PFI runs).
- **Electron-scale wave suppression against matched baselines:**
  - Across the five original convergence configurations, peak electron-scale wave energy $W_{e,\rm pk} = \max\langle\delta B_e^2\rangle/B_0^2$ in `joint` runs is **11.0–37.1 times below matched `e_only` runs** using the same $k$-grid, `dt_max_factor`, seeding, and `rescan_every` settings:
    - Base (`8×10; 6×8`, `dt_max_factor=0.08`, `rescan_every=8`): **37.1×** (`2.16e-3` vs. `8.02e-2`)
    - Finer time step/rescan (`CONV_EXP_dt_fine`, `dt_max_factor=0.04`, `rescan_every=4`): **14.5×** (`1.98e-3` vs. `2.86e-2`)
    - Refined grid (`CONV_EXP_grid_fine`, `12×14; 9×11`, `dt_max_factor=0.06`, `rescan_every=4`): **16.5×** (`1.41e-3` vs. `2.32e-2`)
    - Lower seeding (`CONV_EXP_seed_1e8`, `W_seed=1e-8`, `rescan_every=8`): **18.5×** (`4.19e-3` vs. `7.76e-2`)
    - Equal-per-mode seeding (`CONV_EXP_eq_seed`, `rescan_every=8`): **11.0×** (`7.02e-3` vs. `7.76e-2`)
  - With every-step rescanning (`rescan_every=1`, `dt_max_factor=0.04`), the matched `e_only / joint` ratio stabilizes at **13.4–16.6×** (`13.4×` on `6×8`: `8.46e-4` vs. `1.13e-2`; `16.6×` on `9×11`: `3.79e-4` vs. `6.29e-3`).
  - Against matched `uncoupled_add` runs (sharing `joint`'s proton-limited macro-step cadence), suppression is **3.5–14.3×** (`14.3×` base, `5.0–5.1×` at `rescan_every=4`, and `3.5–4.0×` at `rescan_every=1`).
- **Resolution and rescan sensitivity of the electron-only peak:**
  - The `e_only` peak $W_{e,\rm pk}$ itself is strongly sensitive to rescan cadence and $k$-grid resolution, spanning `8.02e-2` (base `6×8`, `rescan_every=8`) down to `2.86e-2` (`dt_fine`, `rescan_every=4`), `2.32e-2` (refined `9×11`, `rescan_every=4`), and `6.29e-3` (refined `9×11`, `rescan_every=1`)—a `12.7×` range while final $A_{e,\rm fin}$ stays pinned near marginal stability (`0.528–0.596`).
  - Single-parameter ablations isolate `rescan_every` as the primary numerical driver (`7.3×` drop from `8` to `1` on `6×8`), discrete $k$-grid refinement as a `1.8–2.1×` factor, and subcycle `dt_max_factor` as a `1.0–2.5%` effect at fixed `rescan_every`. Physically, near-marginal oblique a-EFI wave-generation efficiency $|\dot U_e/\dot K_{e\parallel}|$ drops `14.3×` from `10.5%` ($\Lambda_e=0.812$) to `0.73%` ($\Lambda_e=0.688$), so larger threshold overshoots convert more of the same pitch-angle relaxation into magnetic wave energy.
- **Slower expansion, unequal $\beta$, and non-expanding benchmark ($\mu = 1836$):**
  - Slower expansion ($\tau_{\rm exp}\Omega_{p0}=5000$): proton onset `1.379` vs. `1.586`, final $A_p=0.746$ vs. `0.636` (`p_only`) / `0.589` (`uncoupled_add`), `59.2%` electron energy share, $W_{e,\rm pk}=2.08\times 10^{-2}$ vs. matched `e_only` $7.73\times 10^{-2}$ (`3.7×`) and `uncoupled_add` $1.53\times 10^{-2}$.
  - Unequal initial $\beta$ ($\tau_{\rm exp}\Omega_{p0}=520$): for $(\beta_{p0},\beta_{e0})=(0.5, 1.5)$, `71.4%` electron share, onset `1.515` vs. `2.236`, $A_{p,\rm fin}=0.748$ vs. `0.526`, $W_{e,\rm pk}=3.44\times 10^{-2}$ vs. matched `e_only` $9.79\times 10^{-2}$ (`2.8×`); for $(1.5, 0.5)$, `34.0%` electron share and a-EFI never ignites through $a_\perp=2.5$ ($W_{e,\rm pk}=1.00\times 10^{-6}$ vs. matched `e_only` $5.17\times 10^{-2}$); for $(0.5, 0.5)$ through $a_\perp=3.0$, `57.0%` electron share, onset `1.777` vs. `2.249`, and $W_{e,\rm pk}=3.00\times 10^{-4}$ vs. matched `e_only` $9.31\times 10^{-2}$ (`311×`).
  - Non-expanding López et al. (2022) Case 2 ($\beta_{p\parallel}=\beta_{e\parallel}=2.5, A_p=0.1, A_e=0.4$): `joint` cuts proton onset `2.6×` (`12.5 -> 4.82/Omega_p`), boosts $W_{p,\rm pk}$ `11.4×` (`0.0220 -> 0.2515`), lifts $A_p$ (`0.125 -> 0.435`) and $A_e$ (`0.451 -> 0.740` vs. `uncoupled_add`), with electrons supplying `43.5%` of proton-mode energy.

### 2. Linear Vlasov–Maxwell Theory ($\mu = 1836$ vs. $25, 100, 400$)

- **Sub-EFI 4D $\to$ 3D collapse:** For $\Lambda_e = \frac{1}{2}\beta_{e\parallel}(1-A_e) \le 0.60$ (below oblique a-EFI onset), electrons act at proton scales through an analytical un-FLR-damped tension tensor ($1.30\%$ Frobenius error at $k=(0.4, 3.0)\,d_p^{-1}$), collapsing parallel proton firehose (p-PFI) peak growth rates across 25 of 26 active identical-$\Lambda_e$ pairs ($\beta_{e\parallel}\in[0.3, 7.0]$) to $\le 0.0005\,\Omega_p$ (with one disclosed coarse-scan outlier at $(\beta_{p\parallel},A_p)=(2.5,0.5), (\beta_{e\parallel},A_e)=(0.6,0.85)$) and oblique a-PFI within $0.0\text{–}16.8\%$.
- **Mass-ratio decoupling law:** At active a-EFI ($\beta_{p\parallel}=5.0, \beta_{e\parallel}=2.5, A_e=0.35$, comparing $A_p=0.15$ vs. $1.0$), the proton-to-electron peak growth-rate shift falls as $2004\,\mu^{-1.377}\%$, from **$+18.14\%$** at $\mu=25$ and **$+4.22\%$** at $\mu=100$ to **$+0.81\%$** at $\mu=400$ and **$+0.05\%$** at $\mu=1836$. Reduced $\mu=25$ also collapses wavenumber separation $k_{\rm a\text{-}EFI}/k_{\rm a\text{-}PFI}$ (`7.59 -> 1.26` in López+22 Case 2; `25.50 -> 3.13` at $\beta=2.2$), introduces $-21.7\%$ premature electron-FLR damping of a-PFI at $k=(0.5,3.8)\,d_p^{-1}, A_e=0.3$, and eliminates the high-$\beta$ a-PFI $\to$ p-PFI dominance flip at $\beta_{p\parallel} \approx 3.0\text{–}3.1$ ($A_p=0.1, A_e=1.0$).
- **Bi-$\kappa$ suprathermal tails ($\mu=1836$):** Heavy tails ($\kappa \le 8$) flip single-species ($A_e=1.0$) $\beta=2.5, A_p=0.1$ to p-PFI dominance ($\kappa=4$: `0.1223` vs. `0.0979 Omega_p`), while anisotropic electrons ($A_e=0.4$) preserve a-PFI dominance (`0.3752` vs. `0.3020 Omega_p`).

### 3. Limitations and What Remains Open

Peak proton-scale wave energies reach $W_{p,\rm pk} = \langle\delta B^2\rangle/B_0^2 \approx 0.37\text{–}0.67$, exceeding weak-turbulence quasilinear validity; reported $W_{p,\rm pk}$ values are bi-Maxwellian quasilinear upper bounds rather than fully nonlinear saturation predictions. Fully nonlinear saturation at $\mu=1836$ (e.g. 3D expanding kinetic PIC capturing wave–wave cascading, particle trapping, and nonthermal parallel electron tails), dynamic bi-$\kappa$ quasilinear evolution, electron heat-flux/drift effects, minor ions, and unequal initial proton/electron anisotropy in the evolution runs remain open.

---

## Folder Contents

- `README.md` — this overview.
- `solution.md` — complete derivation, benchmarks, quantitative tables, convergence analysis, and caveats.
- `result.json` — authoritative structured claim, verification log, and weakest-step summary.
- `draft_result.json` — superseded pre-review tombstone pointing to `result.json`.
- `vlasov_dispersion.py` — exact electromagnetic Vlasov–Maxwell dispersion solver (bi-Maxwellian and bi-$\kappa$).
- `analytic_check.py` — analytical asymptotic electron tensor, high-$\mu$ decoupling, and near-marginal a-EFI wave-generation efficiency checks.
- `run_linear_study.py` — López et al. (2022) benchmarks, 4D parameter-space map, mass-ratio scaling, bi-$\kappa$, CGL onset, and high-resolution marginal oblique a-EFI threshold scans.
- `quasilinear_ebm.py` — exact resonant + non-resonant quasilinear energy-transfer rates and verification suite.
- `fast_ql_ebm.py` — expanding-box and non-expanding coupled 2D-spectrum quasilinear driver, 4-way ablations, matched convergence pairs, and `e_only` sensitivity checks.
- `make_figures.py` — generates `fig1_lopez_benchmark_and_mu.png` through `fig4_convergence_and_slower_exp.png`.
- `data/` — JSON/NPZ numerical outputs generated by the scripts above.
- `fig1_lopez_benchmark_and_mu.png`, `fig2_4d_collapse_and_bikappa.png`, `fig3_ql_nonexp_and_exp_ablations.png`, `fig4_convergence_and_slower_exp.png` — diagnostic figures.

---

## Reproduction

Requires `numpy`, `scipy`, and `matplotlib` (≤ 2 CPU cores):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 -u vlasov_dispersion.py && \
OMP_NUM_THREADS=1 python3 -u analytic_check.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 -u run_linear_study.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 -u fast_ql_ebm.py && \
python3 make_figures.py
```

---

## Primary References

- López, R. A., Micera, A., Lazar, M., Poedts, S., Lapenta, G., Zhukov, A. N., Boella, E., & Shaaban, S. M. (2022), *ApJ*, [arXiv:2205.02338](https://arxiv.org/html/2205.02338)
- Péters de Bonhome, M., et al. (2026), *ApJL*, [arXiv:2605.01895](https://arxiv.org/html/2605.01895)
- Micera, A., et al. (2020), *ApJ* 893, 130, [arXiv:1907.08502](https://arxiv.org/html/1907.08502)
- Walters, J., et al. (2024), *ApJ* 975, 290, [arXiv:2408.04788](https://arxiv.org/html/2408.04788)
- Verscharen, D., et al. (2022), *Front. Astron. Space Sci.*, [arXiv:2206.10403](https://arxiv.org/html/2206.10403)
- Riquelme, M. A., et al. (2023), [arXiv:2309.16751](https://arxiv.org/abs/2309.16751)
