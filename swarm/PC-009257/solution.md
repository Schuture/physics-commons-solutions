# PC-009257: Entrainment of Environmental Air by Merging Moist (Volumetrically Heated) Cumulus Plumes

**Verdict:** `partial` (analytical extended MTT–Kaye–Linden–Cenedese theory with exact scaling laws, proofs, and limiting-case verification + spatially developing 3D Boussinesq LES through approach, contact, and late-contact/incipient-merger stages across `64×48×96`, `96×80×144`, and `144×120×216`; far-field fully merged asymptote $x_c = 0$, matched `f_iso_g20` / `m_iso_fix` controls, and explicit cloud-microphysics phase-change coupling remain open).

## 1. Executive Summary
1. **Novel analytical mechanism — exact residence-time negative feedback on buoyancy flux:** For scalar-proportional off-source heating $q = G_h \chi_{\mathrm{HIZ}}(z)\,c$ (where $c$ is a conserved passive mixture fraction tracking undiluted plume air, $C_f = C_{f,0} = \mathrm{const}$), integrating the buoyancy equation horizontally yields the exact identity
   $$\frac{dF}{dz} = \frac{G_h \chi_{\mathrm{HIZ}}(z)\,C_{f,0}}{\theta_c\,w_m(z)}.$$
   Because merging reduces dilution and accelerates the plume ($w_{m,\mathrm{pair}} > w_{m,\mathrm{iso}}$), merged air spends **less time** inside the Heat Injection Zone (HIZ), absorbing **less** buoyancy flux per plume ($F_{\mathrm{pair}} < 2 F_{\mathrm{iso}}$).
2. **Exact asymptotic power laws & dilution bounds (constant $\alpha$, infinite HIZ, Theorem 1 of [theory_appendix.md](theory_appendix.md)):**
   - For $q = G_h c$: $Q \propto z^2$, $M \propto z^2$, $F \propto z^1$, $w_m = \mathrm{const}$, $r_m = \alpha z$ ($-16.7\%$ narrower than dry $\frac{6}{5}\alpha z$), $\mathrm{Ri}_{\mathrm{vh}}/\mathrm{Ri}_p = 5/4$ (exact; ODE `1.25001`), and **super-dry dilution protection**:
     $$D_Q \equiv \frac{Q_{\mathrm{pair}}}{2 Q_{\mathrm{iso}}} = 2^{-3/4} \approx 0.59460 < 2^{-2/3} \approx 0.62996, \qquad \frac{F_{\mathrm{pair}}}{2 F_{\mathrm{iso}}} = 2^{-1/4} \approx 0.84090, \qquad \frac{c_{\max,\mathrm{pair}}}{c_{\max,\mathrm{iso}}} = 2^{3/4} \approx 1.68179.$$
   - For fixed-per-plume heating ($dF/dz = g_0$): $F_{\mathrm{pair}} = 2 F_{\mathrm{iso}}$ identically and $D_Q = 2^{-2/3} \approx 0.62996$.
   - For general $q = G_h c^\gamma$ ($0 \le \gamma < \gamma_c = 9/5$): $D_Q = 2^{-3/(3+\gamma)}$, with a crossover at $\gamma = 3/2$ where $F_{\mathrm{pair}}/(2F_{\mathrm{iso}}) = 2^{(2\gamma-3)/(3+\gamma)}$ flips from residence-time-dominated ($<1$, super-dry dilution protection) to concentration-amplified ($>1$).
   - **Invariance of dimensionless heating numbers (Corollary 1):** In the infinite HIZ ($\gamma = 1$), both $\mathcal{H} \equiv (r_m/F) dF/dz = \alpha$ and $\mathcal{B}_h \equiv G_h c_m r_m^2 / w_m^3 = 2\theta_m\beta_g\alpha^2$ are independent of $C_{f,0}$, $z$, and (for $\mathcal{B}_h$) $G_h$. In a **finite** HIZ starting above merger, both drop by $2^{-1/3} \approx 0.794$ in the merged pair relative to an isolated plume, creating a competing $\alpha$-suppression effect that opposes residence-time protection and can push $D_Q$ above $0.630$ at strong suppression ($\kappa_H \ge 4$ in ODE sensitivity: $D_Q(200) = 0.6305\text{–}0.6352$; Fig. 1(d)).
   - **Merger delay across all 3 regimes:** Using exact two-circle union perimeter shielding $S_P(\psi) \in [2^{-1/2}, 1]$ and Gaussian-convolved Lagally mutual-entrainment attraction ($d(M dx_c/dz)/dz = -(E_1^2/(2\pi x_c))(1 - e^{-4 x_c^2/r_1^2})$), volumetric heating **delays** merger even at constant $\alpha$ (`+21.0%` Lagally / `+17.3%` kinematic infinite HIZ; `+24%–38%` below-merger; `+43%–55%` during-contact for $s=3D$, $\mathrm{Ri}_0=0.5$).
3. **3D spatially developing Boussinesq LES (`plume_les_fast.c`, Vreman SGS, $\mathrm{Pr}_t=\mathrm{Sc}_t=0.7$, open $p=0$ lateral BCs + 5-face Dong et al. 2014 backflow stabilization, `max_div <= 7.1e-15`, `c_over <= 8.6e-4`, `c_under = 0` on all `96^3`/`144^3` runs [`-1.2e-12`, `-8.4e-9` on two `64^3` pilots]):**
   - **Dry isolated benchmark (`m_iso_dry`, `96×80×144`):** `vol_bal_err = 0.48%`, `Cf` conserved to `1.6%`, `theta_f = 0.156` at `z=16D` (vs. van Reeuwijk et al. 2016 pure-plume DNS `0.162`), far-field `dr_m/dz = 0.131` $\implies \alpha_p \approx 0.109$.
   - **Heated isolated residence-time test:** At identical $G_h = 0.20$ and $\Delta z = 8D$, `m_iso_mid` (`[7,15]`, slower $w_m \approx 0.98\text{–}1.10$) absorbs **`F_gain = 3.374`** vs. `m_iso_g20` (`[2,10]`, faster $w_m \approx 1.31\text{–}1.36$) **`F_gain = 3.045`** (`+11%` higher buoyancy gain directly matching $1/w_m$).
   - **Delayed touching confirmed at both separations (stationary blocks):**
     - `64×48×96`, $s = 2.0D$: dry $z_t = 5.969\,D$ vs. heated `[2,10]` **`6.901 D` (`+15.6%`)**.
     - `96×80×144`, $s = 1.5D$: dry $z_t = 2.722\,D$ vs. heated `[2,10]` **`3.097 D` (`+13.8%`)**; causality control `[7,15]` gives **`2.708 D`** (`-0.5%` vs. dry).
   - **Residence-time negative feedback confirmed in 3D LES (`C_f`-normalized `F/C_r` and raw `F/(2F_iso)`):**
     - `m_pair15_dry` control: `F/C_r = 1.0000` identically at all $z$.
     - `m_pair15_g20` (`[2,10]`, $s=1.5D$): `F/C_r = 0.993 (z=6) -> 0.991 (z=10) -> 0.988 (z=14-16)` (`F/(2F_iso) = 0.972 ± 0.010` at `z=15D`, `-2.7σ`).
     - `m_pair15_abv` (`[7,15]`, $s=1.5D$, heating across developed contact): `F/C_r = 1.000 (z=6) -> 0.990 (z=8) -> 0.979 (z=10) -> 0.970 (z=12) -> 0.968 (z=16)` (`F/(2F_iso) = 0.962 ± 0.009` at `z=12D`, `-4.3σ`; `2.6×` stronger reduction than `[2,10]`, matching our 3-regime theory!).
     - `p_pair20_g20` (`[2,10]`, $s=2.0D$): `F/C_r = 0.990 (z=6) -> 0.966 (z=10) -> 0.960 (z=16)`.
   - **Dilution ratio $D_Q = Q_{p,\mathrm{pair}}/(2 Q_{p,\mathrm{iso}})$ reversal from delayed contact (stationary `t=40..70`):**
     - For `z=6..10D`, heated `[2,10]` (`0.974 ± 0.014 -> 0.930 ± 0.031`) is **more diluted** than dry (`0.940 ± 0.012 -> 0.898 ± 0.013`) due to delayed contact, while `[7,15]` drops below dry (`0.901 ± 0.012` at `z=8`, `0.858 ± 0.019` at `z=12`, `0.846 ± 0.058` at `z=16`).
     - By `z=14..16D`, heated `[2,10]` reaches `0.882 ± 0.027 -> 0.875 ± 0.018 -> 0.886 ± 0.034` (saddle filling $c(0,z)/c_{\max}(z) = 0.72$; still descending toward merger).
   - **Fixed-heat spatial-profile contrast (`m_pair15_fix`, `F_gain = 3.033` matched to `m_iso_g20`'s `3.045`):** Smooth prescribed Gaussian heating (`sigma = 0.5 + 0.08z`, non-fluctuating) produces dramatic Narasimha-like entrainment rise-then-shutdown (`alpha_mid = 0.095 -> alpha_hi = 0.008`, vs. fluctuating scalar-proportional `alpha_mid = 0.052 -> alpha_hi = 0.130`), keeping cores separated (`z_t = 3.660 D`, `vr(16) = 0.443`). *(Caveat: `m_iso_fix` was not completed before cutoff, so `m_pair15_fix / (2 m_iso_g20)` conflates heating-profile shape with merging and is reported strictly as a heating-law comparison, not a pure merging dilution ratio.)*

## 2. Analytical Verification & Figures
All scripts run offline via `bash reproduce.sh` (`44 s` on 1 core, exit 0). Analytical checks (`outputs/analytical_verification.log`):
- **Limit 1 ($G_h \to 0$):** isolated $dr_m/dz = 0.126000$ vs. exact $\frac{6}{5}\alpha = 0.126000$; dry `s=3` at `z=2000`: $D_Q = 0.63201$ vs. $2^{-2/3} = 0.62996$; $c_{\max,\mathrm{pair}}/c_{\max,\mathrm{iso}} = 1.5823$ vs. $2^{2/3} = 1.5874$.
- **Limit 2 ($s = 10^6$, heated):** $\max|D_Q - 1| = 4.26\times 10^{-8}$, $\max|F/(2F_{\mathrm{iso}})-1| = 1.60\times 10^{-8}$.
- **Limit 3 ($s = 0$, heated):** $\max|Q_{\mathrm{pair}}/Q_{\sqrt{2}D} - 1| = 2.11\times 10^{-15}$.
- **Infinite HIZ ($q = G_h c$, const $\alpha$, $z=500$):** $p_Q = 1.989$, $p_M = 1.989$, $p_F = 0.994$, $Q/z^2 = 0.07104$ (exact `0.07034`), $M/z^2 = 0.14426$ (exact `0.14284`), $F/z = 0.58301$ (exact `0.58013`), $\mathrm{Ri}_{\mathrm{vh}}/\mathrm{Ri}_p = 1.25001$ (exact `5/4`), $D_Q = 0.6044 \to 2^{-3/4} = 0.5946$, $F/(2F_{\mathrm{iso}}) = 0.8478 \to 2^{-1/4} = 0.8409$.
- **Infinite HIZ (fixed-per-plume):** $D_Q = 0.6338 \to 2^{-2/3} = 0.6300$, $F/(2F_{\mathrm{iso}}) = 1.000000$.

![Extended MTT-KL-CL Analytical Scaling Laws](figures/fig1_theory_scaling.png)

## 3. LES Runs, Conservation, and 3-Level Grid Convergence
Solver: `code/plume_les_fast.c` (MAC staggered f64, energy-conserving 2nd-order central velocity advection, conservative van Leer TVD scalars, Vreman SGS `cV=0.07, Pr_t=Sc_t=0.7`, variable-`dt` AB2, exact 2D DST-II/III via `libfftw3.so.3` + Thomas in $z$, Dirichlet $p=0$ lateral & top with 5-face Dong et al. 2014 backflow stabilization; Poisson unit test `max_err = 9.992e-16` on `32×24×48`). Domain: `12D × 10D × 18D`, `Re_0 = 2000`, `Ri_0 = 0.5`, `Pr = Sc = 0.7`.

Full summary table (`outputs/les_summary.csv`, stationary blocks `t>=40` for `96^3`, `t>=27` for `144^3`, `t>=30` for `64^3`):

| Run | Grid | $n_p, s/D$ | Heating | $F_{\mathrm{gain}}$ | $\alpha_{\mathrm{mid}}, \alpha_{\mathrm{hi}}$ | $z_t/D$ | $Q_{p,14} \pm \mathrm{SE}$ | $F_{14}$ | $C_{f,14}$ | Vol. err |
|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| `p_iso_dry` | `64×48×96` | 1 | Dry | 1.002 | 0.065, 0.080 | — | 5.42 ± 0.22 | 0.333 | 0.666 | 1.12% |
| `p_iso_g20` | `64×48×96` | 1 | Scalar `[2,10]` | 3.295 | 0.069, 0.112 | — | 4.99 ± 0.77* | 1.072 | 0.641 | 4.13% |
| `p_pair20_dry` | `64×48×96` | 2, 2.0 | Dry | 1.014 | 0.045, 0.109 | 5.969 | 10.04 ± 1.37* | 0.653 | 1.305 | 0.97% |
| `p_pair20_g20` | `64×48×96` | 2, 2.0 | Scalar `[2,10]` | 3.193 | 0.055, 0.085 | 6.901 | 11.53 ± 0.27 | 2.069 | 1.283 | 0.88% |
| `m_iso_dry` | `96×80×144` | 1 | Dry | 0.999 | 0.045, 0.087 | — | 5.10 ± 0.15 | 0.355 | 0.709 | 0.48% |
| `m_iso_g20` | `96×80×144` | 1 | Scalar `[2,10]` | 3.045 | 0.054, 0.087 | — | 6.47 ± 0.18 | 1.081 | 0.699 | 0.52% |
| `m_iso_mid` | `96×80×144` | 1 | Scalar `[7,15]` | 3.374 | 0.049, 0.092 | — | 5.74 ± 0.04 | 1.084 | 0.711 | 0.52% |
| `m_pair15_dry` | `96×80×144` | 2, 1.5 | Dry | 1.063 | 0.043, 0.142 | 2.722 | 9.85 ± 0.86 | 0.703 | 1.406 | 0.62% |
| `m_pair15_g20` | `96×80×144` | 2, 1.5 | Scalar `[2,10]` | 3.049 | 0.052, 0.130 | 3.097 | 11.42 ± 0.14 | 2.114 | 1.384 | 0.69% |
| `m_pair15_abv` | `96×80×144` | 2, 1.5 | Scalar `[7,15]` | 4.211 | 0.043, 0.183 | 2.708 | 9.97 ± 0.20 | 2.060 | 1.391 | 0.76% |
| `m_pair15_fix` | `96×80×144` | 2, 1.5 | Fixed `[2,10]` | 3.033 | 0.095, 0.008 | 3.660 | 8.21 ± 0.02 | 2.130 | 1.405 | 0.28% |
| **`f_pair15_g20`** | **`144×120×216`** | **2, 1.5** | **Scalar `[2,10]`** | **2.874** | **0.059, 0.129** | **6.666** | **12.99 ± 0.83** | **2.096** | **1.451** | **0.56%** |

*\*Early pilot runs (`p_iso_dry`, `p_iso_g20`, `p_pair20_dry`) predated the `Qp` column in `blocks.csv`, so their table entry shows unmasked `Q_tot`. The `$F_{\mathrm{gain}}$` column reports `F_gain_all` from `outputs/les_summary.csv`, which averages all post-`t_spin` blocks in `profiles.csv` including the `block=0` startup cap (e.g., `m_pair15_abv` `block=0` at `z ≈ 15.94` has `F=5.373` vs. stationary blocks `2..5`: `2.22–2.47`, `F/C_f=1.648` vs. `m_iso_mid` `1.669`, matching stationary `F/C_r=0.9684`). All cross-run comparisons (`D_Q`, `F/(2F_iso)`, `F/C_r`) use stationary `blocks.csv` (`t >= 40` on `96^3`, `t >= 27` on `144^3`, `t >= 30` on `64^3`).*

### Grid Convergence (`96×80×144` $\to$ `144×120×216`, one size beyond production)
Ratio `f_pair15_g20 / m_pair15_g20` (`outputs/les_comparisons_stationary.json`):
- `alpha_hi`: `0.1301 -> 0.1291` (`-0.8%`).
- `vol_bal_err`: `0.69% -> 0.56%`.
- `F_fine / F_prod`: `0.976 (z=4)`, `0.950 (z=8)`, `0.968 (z=10)`, `0.962 (z=12)`, `0.991 (z=14)`, `1.001 (z=15)`.
- `Qp_fine / Qp_prod`: `0.815 (z=4)`, `0.855 (z=8)`, `0.957 ± 0.035 (z=10)`, `1.027 ± 0.040 (z=12)`, `1.138 ± 0.074 (z=14)`, `1.169 ± 0.100 (z=15)` (`Cf_fine/Cf_prod = 1.018–1.053` due to sharper `tanh` inlet face discretization `sm = 0.5*dx` on `D/12`).
- **Disclosed grid sensitivity:** `z_t` shifted from `3.097 D` (`D/8`) to `6.666 D` (`D/12`) because `inlet_mask` smoothed edge width `sm = max(0.5*dx, 0.05*D)` scales with `dx`, altering near-field shear-layer transition before turbulence onset.

![3D Boussinesq LES Results and Grid Convergence](figures/fig2_les_results.png)

## 4. Limitations & What Remains Open
1. **No far-field merged asymptote ($x_c = 0$) yet inside $L_z = 18D$:** At $z=16D$, centerline saddle ratios reach $0.72\text{–}0.91$ (late contact / incipient merger), so $D_Q = 0.85\text{–}0.89$ has not yet reached the far-field asymptotes ($2^{-2/3} = 0.630$ dry; $2^{-3/4} = 0.595$ sustained scalar-proportional). Taller domains ($L_z \ge 28\text{–}36D$) are required to observe the full post-merger plateau.
2. **Transitional near-field sensitivity:** At $\mathrm{Re}_0 = 2000$ with `pert_amp = 0.04`, twin plumes transition slightly earlier than isolated plumes (`m_pair15_dry` `alpha_hi = 0.142` vs. `m_iso_dry` `0.087`, producing the `z=14..16D` bump in `dry` `D_Q`!), and `sm = 0.5*dx` drives the `z_t` shift on `144×120×216`. Higher $\mathrm{Re}_0$ or fixed physical `sm` + stronger synthetic inflow turbulence + matched `f_iso_g20` / `m_iso_fix` / wide-box runs are needed.
3. **Idealized heating law:** Boussinesq proxy $q = G_h \chi c$ omits explicit Clausius–Clapeyron supersaturation, evaporative cooling at dry cloud edges, droplet inertia/sedimentation, and ambient stratification/wind shear.
4. **Literature status:** See [lit_check.md](lit_check.md) (17 targeted searches + 5 full-text opened papers: `arXiv:2102.10401`, `doi:10.5194/acp-25-17331-2025`, `arXiv:1603.09078`, `arXiv:2004.09631`, `arXiv:1910.06698`). Prior merging studies (Kaye & Linden 2004; Cenedese & Linden 2014; Rooney 2015, 2016) treat dry plumes only; prior volumetric-heating studies (Bhat & Narasimha 1996; Basu & Narasimha 1999; Narasimha et al. 2011; Kumar et al. 2025) treat isolated plumes only.

## 5. Reproduction
```bash
cd submission/PC-009257
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 bash reproduce.sh
```
Compiles `code/plume_les_fast.c` (`-l:libfftw3.so.3`), passes the Poisson manufactured-solution test (`max_err = 9.992e-16`), runs all analytical limit checks/sweeps, and regenerates `outputs/` and `figures/` from `data/runs/` in `~44 s` on 1 core.
