# PC-004825: Timing of 3D Magnetic Nulls, Internal Separators, and Two-Sided Flux Supply in Three Magnetopause FTE Births (Vlasiator 6D `FHA`)

## 1. Exact Claim & Scope

In the global 3D+3V hybrid-Vlasov Earth magnetosphere simulation **Vlasiator 6D `FHA`** (pure southward IMF $\mathbf{B}_{\mathrm{sw}} = -5\hat{\mathbf{z}}\;\mathrm{nT}$, $B_y = 0$, zero dipole tilt, $\mathbf{v}_{\mathrm{sw}} = -750\hat{\mathbf{x}}\;\mathrm{km\,s^{-1}}$, $n_{\mathrm{sw}} = 10^6\;\mathrm{m^{-3}}$, finest AMR spacing $\Delta x = 1000\;\mathrm{km} \approx 0.157\,R_E$ at the dayside magnetopause; dataset Suni & Horaites 2024, CC BY 4.0, also analyzed in Pfau-Kempf et al. 2025 and Horaites et al. 2026), we trace 3D magnetic nulls (all sign-change trilinear cubes via 27-seed damped Newton refinement, storing both opposite-diagonal Poincaré–Hopf degrees), null-to-null macro-separators ($d_{AB} \ge 1.5\,\Delta x$, 360-ray bidirectional fan-ring bisection at `ds_fac = 0.15`), the global 4-domain topological separator (`vg_connection` closed/open-N/open-S/IMF boundary, verified by direct 3D RK4 field-line tracing), and two-sided closed-island poloidal flux budgets across **three subsolar FTE births** at **1–2 s cadence** (`1040–1212 s`, 1 s cadence on `1048–1070 s` and `1114–1136 s`; 85 dayside-cropped snapshots).

**Uniform flux-onset definition (applied identically to all three events):**
For each FTE, let $\Phi_{\mathrm{pol}}(t) = \int \min(\psi_N - \psi_O,\,\psi_S - \psi_O)\,dy$ be the closed-island poloidal flux on the $B_z = 0$ magnetopause surface for that FTE's O-line (isolating $z_O \ge 1.0\,R_E$ in Event A to exclude the pre-onset equatorial remnant at $z \le 0.6\,R_E$, and using the comoving box in Events B and C). Let $\Phi_{\min}$ be the pre-growth baseline minimum (at $t_{\min}$) and $\Phi_{\max}$ the peak over the analysis window. Our **primary uniform flux-onset time $t_{\Phi 10}$** is the first timestamp $t \ge t_{\min}$ at which $\Phi_{\mathrm{pol}}(t) \ge \Phi_{\min} + 0.10\,(\Phi_{\max} - \Phi_{\min})$ for at least two consecutive frames and continues rising. We also report $1\%$, $2\%$, $5\%$, and $25\%$ thresholds identically across all three events alongside pre-growth baseline variability ($\sigma_{\mathrm{base}}$).

**Main result (strictly `partial`, scoped to `FHA`: southward IMF $B_y = 0$, zero tilt, $\Delta x = 1000\;\mathrm{km}$, no kinetic electrons):**

1. **Null and internal macro-separator timing relative to uniform 10% flux onset (and threshold sensitivity):**
   - **Event A (isolated virgin northward-moving FTE, `t = 1040–1078 s`, 1 s cadence on `1048–1070 s`):**
     - Under the **uniform 10% criterion**, flux onset occurs at **$t_{\Phi 10} = 1061\;\mathrm{s}$** (raw; $1063\;\mathrm{s}$ SOR `divB`-cleaned; $1062\;\mathrm{s}$ / $1063\;\mathrm{s}$ with the unclipped original comoving routine; $1059\;\mathrm{s}$ in the strict fixed `[1.0, 4.0] R_E` box), and 3D multi-turn field-line coiling jumps from `1.02` to `11.02` turns at `t = 1060 s`.
     - **The ordering between flux onset and the first new local 3D null pair depends on the onset threshold:** the first local null pair (`O_spiral` pair at $z \approx 1.2\text{–}1.4\,R_E$) appears at **`1056 s`** (raw / $\sigma = 0.5\Delta x$) or **`1057 s`** ($\sigma = 1.0\Delta x$ and SOR-cleaned; `1058 s` under deeper SOR cleaning) — **4–6 s *before* the uniform 10% flux onset** (`1061–1063 s`, or `2–3 s` before the strict `[1,4]` 10% onset at `1059 s`), **but *after* the earliest embryonic $B_x$-reversal / 1% flux emergence** (`t = 1054–1055 s`, $\Phi_{\mathrm{pol}} = 0.0024\text{–}0.0047\;\mathrm{MWb}$, which stands cleanly above the strictly zero `0.0000 MWb` quiet upper-box baseline over `1040–1051 s`, though before multi-turn coiling develops). A uniform `1–2%` threshold cannot be applied across all three events because it falls below the pre-growth active-sheet fluctuation level in Event C ($\sigma_{\mathrm{base}} = 0.0106\;\mathrm{MWb} \approx 3.3\%$ of rise), whereas `10%` exceeds $3\sigma_{\mathrm{base}}$ in all three events.
     - **Internal null-to-null macro-separators ($d_{AB} \ge 1.5\,\Delta x$) still appear *after* 10% flux onset across all five Event A configurations**, though the margin depends on smoothing and cleaning: single-frame separator onset $t_{S1}$ follows $t_{\Phi 10}$ by **`9–11 s`** in three configurations (`1072 s` at $\sigma=0$ raw; `1070 s` at $\sigma=0.5\Delta x$ with `hit = 0.6` and `1.0`; `8–10 s` relative to the original `1062 s` onset), and by only **`1–2 s`** in two configurations (`1064 s` vs `1063 s` [`+1 s`] in SOR-cleaned $\sigma=0$; `1063 s` vs `1061 s` [`+2 s`, or `+1 s` vs original `1062 s`] at $\sigma=1.0\Delta x$). Both early `1063 s` and `1064 s` appearances are single-frame transient local separators along the southern X-line; sustained ($\ge 2$-frame) macro-separators $t_{S2}$ first appear at `1068–1072 s` (`7–11 s` after $t_{\Phi 10}$), and `S_mac = 0` on `64–83%` of 10%→90% growth frames.
   - **Event B (southward-moving FTE from active-sheet trough, `t = 1092–1142 s`, 1 s cadence on `1114–1136 s`) and Event C (quasi-stationary subsolar FTE from heavily null-populated active sheet, `t = 1180–1212 s`, 2 s cadence):**
     - Under **every** flux-onset threshold (`1%–25%`; uniform `10%` onset at `t = 1124–1125 s` in Event B and `t = 1192 s` in Event C [or `1194 s` from the `1190 s` inflection]), pre-existing 3D nulls and internal macro-separators are **already present** in the active current sheet before flux buildup begins (`t_N, t_S1 = 1104–1115 s` in B; `1180 s` in C). During coherent growth, internal macro-separators are intermittent in Event B (`S_mac = 0` on `47–71%` of growth frames) and **decrease in count and voltage** during Event C (`N: 17–21 → 5–7`, `S_mac: 4–12 → 0–1`).

2. **Two-sided X-minus-O flux budget and topological identity of the supplying X-line (replacing the withdrawn v1 inference):**
   - We **withdraw** the earlier inference that the pre-existing northern X-line supplies most of the FTE flux (which compared unsubtracted $V_{X,N}$ to $d\Phi_{\mathrm{pol}}/dt$). By Faraday's law on the $B_z = 0$ magnetopause, closed-island poloidal flux grows at the difference between the **limiting** bounding X-line voltage and the O-line voltage, $V_{X,\mathrm{lim}} - V_O = \int [E_y(X_{\mathrm{lim}}) - E_y(O)]\,dy$.
   - Across **all three events**, the slice-by-slice limiting X-minus-O voltage $V_{X,\mathrm{lim}} - V_O$ (and its non-ideal counterpart using $E'_y = E_y + v_z B_x$, matching to $\le 0.3\;\mathrm{kV}$) closes $d\Phi_{\mathrm{pol}}/dt$ accurately:
     - **Event A (`1061–1074 s`):** The **southern crest $X_S$** limits **`99–100%`** of $\Phi_{\mathrm{pol}}$ (`V_O = 43.1–44.0 kV` isolated, `49.8–51.5 kV` original unclipped comoving; `V_{X,S} - V_O = 22.4 / 21.3 kV` isolated and `25.3 / 23.4 kV` original, matching `dPhi/dt = 25.1–26.1 kV`; `V_{X,N} - V_O = 18.7–21.4 kV`). Topologically, the pre-existing global 4-domain separator (`z_sep4 = +3.1 → +4.6 R_E`) runs along the **northern crest $X_N$** (`|z_{X,N} - z_sep4| = 0.07–0.10 R_E`, `91–97%` 4-domain contact), whereas the **flux-limiting southern X-line $X_S$ (`z_{X,S} = +2.07 → +1.00 R_E`) forms away from any separator**: `3.3–3.4 R_E` south of $z_{\mathrm{sep},4}$ with **`0.0%`** 4-domain contact and **`0.0%`** open-North (`cn=1`) cells through `1074 s` (embedded inside `{closed=0, open-South=2, IMF=3}`, confirmed by direct 3D RK4 tracing), only **`1.4–4.7%`** of its active $y$-span within $2\,\Delta x$ of any `ref=3` null-to-null macro-separator during growth (`0.0%` through `1070 s` raw), and `2.3–4.3 R_E` (min) / `3.3–6.8 R_E` (median) from global `ref=2` null-to-null separators at `1054, 1058, 1066, 1072 s` (a single meridional `ref=2` segment touches one flank point at `1062 s`). Only at `t = 1076–1078 s` (after >90% of flux growth) does $X_S$ begin punching through the open-South layer to spawn open-North flux (`4d[X_S] = 7.1% → 14.3%`).
     - **Event B (`1124–1140 s`):** Also **`100%` south-limited** (`V_O = 22.7–23.5 kV`, `V_{X,S} - V_O = 34.9 kV` raw / `36.2 kV` cln vs `dPhi/dt = 34.6 / 37.8 kV`; `V_{X,N} - V_O = 34.0–34.6 kV`, or `55.0 kV` with an unrestricted `5 R_E` crest window). During pre-growth decay (`1100–1112 s`), $V_{X,S} - V_O$ is negative (`-4.5` to `-0.5 kV`) and crosses zero right at the `1114 s` trough while $V_{X,N} - V_O$ stays `+15` to `+35 kV`. The supplying southern X-line $X_S$ (`z = -0.9 → -3.0 R_E`) lies **`6.2 R_E` south** of the global 4-domain separator (`z_sep4 = +2.4 → +4.4 R_E`), with **`0.0%`** 4-domain contact and only **`1.9–3.6%`** of its span within $2\,\Delta x$ of any `ref=3` macro-separator during growth (`0.0%` on `1127–1138 s` raw).
     - **Event C (`1192–1206 s`):** **Mixed-side** (`f_S = 0.65` raw / `0.61` cln, shifting from `0.94` south-limited at `1192 s` to `0.31` north-limited at `1206 s`); `V_O = 47.3–48.4 kV`, `V_{X,N} - V_O = 20.7 / 20.1 kV`, `V_{X,S} - V_O = 26.9 / 26.6 kV`, and the slice-by-slice limiting rate `V_{X,lim} - V_O = 21.4 / 20.9 kV` closely matches `dPhi/dt = 19.9 / 20.7 kV`. Here the global 4-domain separator sweeps directly across the FTE from $X_N$ (`54–58%` 4-domain contact during growth, `80%` at `1190 s`) across $O$ (`1200 s`) toward $X_S$ (`23–24%` growth mean, rising to `32–44%` at `1202–1212 s`), while `ref=3` null-to-null macro-separators cover `11–16%` of $X_S$ and `8–9%` of $X_N$ during growth (down from `30–63%` pre-growth).

**Scope limitation (must not be overclaimed):** All results apply strictly to pure southward-IMF ($B_y = 0$), zero-tilt, ion-kinetic hybrid-Vlasov FTEs in Vlasiator run `FHA` ($\Delta x = 1000\;\mathrm{km}$, no kinetic electrons). While the primary flux-rate closure uses the 2D magnetopause flux function $\psi(z) = \int B_x\,dz$ and exact 3D curved-surface Stokes audits confirm 3D tilt, slope, and flank end-cap corrections are $+3.8\%$ (Event A), $-5.4\%$ (Event B), and $-13.6\%$ (Event C) (Table 6A), these results do **not** settle **interlaced double-flux-tube FTEs under nonzero IMF $B_y$**, nonzero dipole tilt, resistive MHD tearing onset, electron-scale kinetic reconnection, full time-dependent 3D Lagrangian flux-tube source tracing, or the very first FTE at $t < 501\;\mathrm{s}$. Thus the verdict on the general problem is **`partial`**.

---

## 2. Dataset, Coordinate Validation & Solver Benchmarks

- **Dataset:** J. Suni & K. Horaites (2024), *Vlasiator 6D 'FHA' dataset*, Fairdata Etsin (`urn:nbn:fi:att:3ce0f038-2c69-4c7c-8f67-7a71e9e57b56`, CC BY 4.0), accessed via HTTP Range (`206 Partial Content`) from CSC Allas (`bulk1/bulk1.0000501.vlsv`–`bulk1.0001612.vlsv`, 1112 snapshots at 1.0 s cadence). Only `CellID`, `vg_b_vol`, `vg_e_vol`, `proton/vg_v`, `proton/vg_rho`, `vg_fluxrope`, and `vg_connection` (`224.7 MB/snap` vs `11.57 GB/snap` full file) were fetched and cropped to $x \in [-2, 16]\,R_E$, $|y|, |z| \le 16\,R_E$.
- **Vlasiator citations (per Rules of the Road):** U. Ganse et al. (2023), *Phys. Plasmas* 30, 042902; M. Palmroth et al. (2018), *Living Rev. Comput. Astrophys.* 4:1; Y. Pfau-Kempf et al. (2025), *Ann. Geophys.* 43, 469–488; K. Horaites et al. (2026), arXiv:2602.02330 (*JGR: Space Physics*).
- **AMR decoding & divergence cleaning (`ref=3`, $\Delta x = 1000\;\mathrm{km}$):**
  - `198,016` finest-level dayside cells spanning $x \in [7.93, 12.48]\,R_E$, $y,z \in [-9.65, +9.65]\,R_E$.
  - Upstream solar wind ($x > 25\,R_E$): $\langle\mathbf{B}\rangle = (-2.6\times 10^{-5},\, 2.0\times 10^{-6},\, -4.974)\;\mathrm{nT}$; equatorial magnetosphere ($6 < x < 8\,R_E$, $|y|,|z| < 1\,R_E$): $\langle B_z\rangle = +97.34\;\mathrm{nT}$, `vg_connection = 0`.
  - Divergence residual inside `ref=3` ($\sum|\partial_i B_i| > 1\;\mathrm{nT/Mm}$): median $|\nabla\cdot\mathbf{B}| / \sum|\partial_i B_i| = 0.013\text{–}0.015$. Masked 3D red-black SOR projection (`clean_divB_sor`, 800 iterations, $\omega = 1.80$) reduces the interior median from `0.013` to `0.0045–0.0047` with median $|\Delta\mathbf{B}| = 0.04\;\mathrm{nT}$ (p95 `0.24 nT`).
- **Topological solver (`topo3d.py`):**
  - Searches **every** sign-change trilinear cube with 27-seed (`3×3×3`) backtracking-damped Newton refinement (`|B|² < 10⁻¹² nT²`), collecting up to 8 distinct roots per cube and storing both opposite-diagonal Poincaré–Hopf degrees (`deg`, `deg_alt`).
  - Analytical divergence-free 3D double-null test ($L=2.5, \alpha=0.7$, shifted $(0.13, -0.09, 0.11)\,R_E$, $h = 0.25\,R_E$): recovered both nulls (`deg = deg_alt = ±1.0`) and the single separator (`min_d_dx = 0.499`).
  - **Voltage integration match (`sep_voltage_and_curve`):** re-traces with the exact `ds_fac`, `max_steps`, `hit_fac`, and `r_earth` from `trace_separators`, returning `NaN` on any non-hit. Across all **14** matrix configs (`339` traced macro-separators), **`n_seps_unmatched = 0`**. Reports both signed `|∫ E_∥ ds|` and upper bound `∫ |E_∥| ds`.
- **Direct RK4 validation of `vg_connection` (`analyze_flux_and_separators.py`, `ref2_audit`):**
  - On 16 representative snapshots across Events A (`1054, 1058, 1062, 1066, 1072, 1076`), B (`1114, 1122, 1126, 1132, 1138`), and C (`1186, 1194, 1198, 1204, 1210`), direct bidirectional RK4 field-line tracing on the global `ref=2` composite grid ($x \in [0, 14]\,R_E$, $|y|,|z| \le 14\,R_E$, Earth boundary $r = 4.8\,R_E$) agrees with cell-stored `vg_connection` (`0`=closed, `1`=open-N, `2`=open-S, `3`=IMF) on `272/304 (89.5%)` non-trapped magnetopause crossings overall (`99/112` in Event A [`16/17`–`19/22` during growth, `12/18` at mature `1076 s`], `89/91` [`16/16`–`20/21`] in Event B, and `84/101` [`14/20`–`21/22`] in Event C, with discrepancies concentrated near mature/active FTE boundaries where lines coil past `1500` RK4 steps or differ between `ref=2` and `ref=3`).

---

## 3. Quantitative Results, Flux Budgets & Robustness Tables

### Table 1: Uniform 10% Flux-Onset & 14-Config Robustness Matrix (`summary_matrix.json`, 360-ray `ds_fac = 0.15`, `un = 0`)

Box definitions: **Event A** ($y \in [-3.5, 3.5]\,R_E$, $z_c = 1.4 + 0.045(t-1056)$, $z_{\mathrm{lo}} = \max(0.5, z_c-1.5)$, $z_{\mathrm{hi}} = z_c+1.5$; O-line isolated at $z_O \ge 1.0\,R_E$ for clean `0.0000 MWb` baseline on `1040–1051 s`); **Event B** ($y \in [-3.5, 4.0]\,R_E$, $z_c = 0.7 - 0.052(t-1092)$, $z_c \pm 1.6$); **Event C** ($y \in [-2.5, 4.0]\,R_E$, $z_c = 0.3 - 0.015(t-1180)$, $z_c \pm 1.6$). Onset times $t_{\Phi 2}$ and $t_{\Phi 10}$ use the **same** sustained $\ge 2$-frame fractional-rise criterion across all 14 rows; growth-phase means are evaluated on the 10%→90% $\Phi_{\mathrm{pol}}$ interval starting at $t_{\Phi 10}$.

| Run | $\sigma/\Delta x$ | `cln` | `hit` | $\Phi_{\mathrm{pol}}$ [MWb] | $t_{\Phi 2}$ | **$t_{\Phi 10}$** | $t_{V10}$ | $t_{N2}$ | $t_{S1}$ | $t_{S2}$ | $d\Phi/dt$ | $\bar V_{X,S}\!-\!\bar V_O$ | $\bar V_{X,N}\!-\!\bar V_O$ | $\bar V_{X,\mathrm{lim}}\!-\!\bar V_O$ | $\overline{\sum|\int E_\parallel\,ds|}$ | $\overline{\sum\int|E_\parallel|\,ds}$ | $f_{S=0}$ |
|---|---:|:---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `EventA_iso_s0p0` | 0.0 | N | 0.6 | 0.00→0.44 | 1057 | **1061** | 1061 | 1056 | **1072** | 1072 | 25.1 | 22.4 | 18.7 | 22.2 | 2.3 | 4.8 | **0.83** |
| `EventA_iso_s0p0_cln` | 0.0 | Y | 0.75 | 0.00→0.42 | 1059 | **1063** | 1061 | 1057 | **1064** | 1070 | 25.2 | 21.3 | 19.3 | 21.3 | 2.3 | 3.4 | 0.64 |
| `EventA_iso_s0p5` | 0.5 | N | 0.6 | 0.00→0.44 | 1057 | **1061** | 1061 | 1056 | **1070** | 1070 | 25.1 | 22.4 | 18.7 | 22.2 | 0.9 | 1.8 | 0.75 |
| `EventA_iso_s1p0` | 1.0 | N | 0.6 | 0.00→0.44 | 1057 | **1061** | 1061 | 1057 | **1063** | 1068 | 25.1 | 22.4 | 18.7 | 22.2 | 0.6 | 1.0 | 0.67 |
| `EventA_hit1p0` | 0.5 | N | 1.0 | 0.00→0.44 | 1057 | **1061** | 1061 | 1056 | **1070** | 1070 | 25.1 | 22.4 | 18.7 | 22.2 | 0.4 | 0.7 | 0.75 |
| `EventB_s0p0` | 0.0 | N | 0.6 | 0.08→0.76 | 1120 | **1125** | 1122 | 1104 | 1104 | 1110 | 34.6 | 34.9 | 34.0 | 34.9 | 1.6 | 3.3 | 0.57 |
| `EventB_s0p0_cln` | 0.0 | Y | 0.75 | 0.08→0.85 | 1120 | **1124** | 1122 | 1104 | 1104 | 1112 | 37.8 | 36.2 | 34.6 | 36.2 | 1.4 | 4.5 | 0.47 |
| `EventB_s0p5` | 0.5 | N | 0.6 | 0.08→0.76 | 1120 | **1125** | 1122 | 1104 | 1114 | 1114 | 34.6 | 34.9 | 34.0 | 34.9 | 1.5 | 3.7 | 0.64 |
| `EventB_s1p0` | 1.0 | N | 0.6 | 0.08→0.76 | 1120 | **1125** | 1122 | 1104 | 1104 | 1138 | 34.6 | 34.9 | 34.0 | 34.9 | 0.2 | 4.2 | 0.71 |
| `EventB_hit1p0` | 0.5 | N | 1.0 | 0.08→0.76 | 1120 | **1125** | 1122 | 1110 | 1115 | 1118 | 34.6 | 34.9 | 34.0 | 34.9 | 1.0 | 2.8 | 0.71 |
| `EventC_s0p0` | 0.0 | N | 0.6 | 0.21→0.52 | 1184 | **1192** | 1194 | 1180 | 1180 | 1180 | 19.9 | 26.9 | 20.7 | 21.4 | 6.1 | 15.2 | 0.14 |
| `EventC_s0p0_cln` | 0.0 | Y | 0.75 | 0.21→0.57 | 1184 | **1192** | 1194 | 1180 | 1180 | 1180 | 20.7 | 26.6 | 20.1 | 20.9 | 8.7 | 21.7 | 0.00 |
| `EventC_s0p5` | 0.5 | N | 0.6 | 0.21→0.52 | 1184 | **1192** | 1194 | 1180 | 1180 | 1180 | 19.9 | 26.9 | 20.7 | 21.4 | 5.1 | 11.3 | 0.29 |
| `EventC_s1p0` | 1.0 | N | 0.6 | 0.21→0.52 | 1184 | **1192** | 1194 | 1180 | 1180 | 1180 | 19.9 | 26.9 | 20.7 | 21.4 | 3.5 | 10.3 | 0.43 |

*(All rates/voltages in kV. With the unclipped original Event A comoving routine [`z_O` unrestricted, `t >= 1057 s`, Table 3 below], Event A has `t_Phi10 = 1062 s` [raw] / `1063 s` [`cln`], `dPhi/dt = 26.1 / 25.4 kV`, `V_O = 49.8 / 51.5 kV`, and `V_{X,S} - V_O = 25.3 / 23.4 kV`; on `1062–1072 s` specifically, `V_O = 48.3–51.6 kV` across all 10 frames [`48.3–50.2 kV` on the 2 s subset] and `V_{X,S} - V_O = 17.5–29.6 kV` [mean `25.1 kV` across all 10 frames, `25.4 kV` on the 2 s subset]. In Event C, taking the `1190 s` pre-rise inflection `0.229 MWb` as baseline shifts `t_Phi10` from `1192 s` to `1194 s`, still `14 s` after pre-existing nulls and separators.)*

### Table 2: Multi-Threshold Flux-Onset Sensitivity & Background Floor (`flux_budget_and_topology.json`)

| Event / box ($\sigma = 0$) | Baseline $\Phi_{\min}$ [MWb] | $\sigma_{\mathrm{base}}$ [MWb] | $\Phi_{\max}$ [MWb] | $t_{1\%}$ | $t_{2\%}$ | $t_{5\%}$ | **$t_{10\%}$** | $t_{25\%}$ | $t_{N2}$ (raw/cln) | $t_{S1}$ (all configs) | $t_{S2}$ (all configs) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Event A (`z_O ≥ 1`, raw) | 0.0000 | 0.0000 | 0.4414 | 1055 | 1057 | 1059 | **1061** | 1065 | 1056 / 1057 | 1063–1072 | 1068–1072 |
| Event A (`z_O ≥ 1`, `cln`) | 0.0000 | 0.0000 | 0.4207 | 1057 | 1059 | 1061 | **1063** | 1066 | 1057 | 1064 | 1070 |
| Event A (`orig`, $t\ge 1057$, raw) | 0.0123 | 0.0030 | 0.4414 | 1058 | 1059 | 1060 | **1062** | 1065 | 1056 / 1057 | 1063–1072 | 1068–1072 |
| Event A (strict `[1,4]`, raw) | 0.0000 | 0.0000 | 0.2436 | 1054 | 1056 | 1058 | **1059** | 1063 | 1056 / 1057 | 1064–1072 | 1070–1072 |
| Event B (raw) | 0.0752 | 0.0023 | 0.7638 | 1119 | 1120 | 1122 | **1125** | 1129 | 1104 / 1104 | 1104–1115 | 1110–1138 |
| Event B (`cln`) | 0.0816 | 0.0029 | 0.8540 | 1119 | 1120 | 1122 | **1124** | 1129 | 1104 | 1104 | 1112 |
| Event C (raw) | 0.2077 | 0.0106 | 0.5247 | 1182* | 1184* | 1190 | **1192** | 1196 | 1180 / 1180 | 1180 | 1180 |
| Event C (`cln`) | 0.2144 | 0.0115 | 0.5657 | 1182* | 1184* | 1186* | **1192** | 1196 | 1180 | 1180 | 1180 |

*(`*` indicates threshold $\Delta\Phi \cdot f < 3\sigma_{\mathrm{base}}$ in Event C: $1\%$ and $2\%$ of Event C's rise are $0.0032$ and $0.0063\;\mathrm{MWb}$, smaller than $1\sigma_{\mathrm{base}} = 0.0106\;\mathrm{MWb}$, triggering inside the flat pre-growth plateau `1180–1188 s`. By contrast, `10%` exceeds $3\sigma_{\mathrm{base}}$ in all three events.)*

### Table 3: Two-Sided X-minus-O Flux Budget & Topological Separator Test (`flux_budget_and_topology.json`, 10%→90% growth means)

| Event / config | Window [s] | $d\Phi/dt$ [kV] | $f_S$ (south-lim) | $\bar V_O$ [kV] | $\bar V_{X,S}\!-\!\bar V_O$ | $\bar V_{X,N}\!-\!\bar V_O$ | $\bar V_{X,\mathrm{lim}}\!-\!\bar V_O$ | Non-ideal $V'_{X,\mathrm{lim}}\!-\!V'_O$ | $X_S$ 4-dom frac | $X_N$ 4-dom frac | $|z_{X,S}\!-\!z_{\mathrm{sep},4}|$ [$R_E$] | $|z_{X,N}\!-\!z_{\mathrm{sep},4}|$ [$R_E$] | $X_S$ near `ref=3` sep ($\le 2\Delta x$) | $X_N$ near `ref=3` sep ($\le 2\Delta x$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Event A (`z_O≥1`, raw) | 1061–1074 | **25.13** | **0.99** | 43.08 | **+22.39** | +18.71 | **+22.24** | +22.25 | **0.000** | **0.974** | **3.30** | **0.07** | **0.014** | 0.017 |
| Event A (`z_O≥1`, `cln`) | 1063–1076 | **25.21** | **1.00** | 44.02 | **+21.34** | +19.29 | **+21.34** | +21.37 | **0.006** | **0.931** | **3.42** | **0.10** | **0.047** | 0.017 |
| Event A (`orig`, raw) | 1062–1074 | **26.08** | **0.99** | 49.75 | **+25.30** | +20.10 | **+25.13** | +25.13 | **0.000** | **0.944** | **3.43** | **0.07** | — | — |
| Event A (`orig`, `cln`) | 1063–1074 | **25.36** | **1.00** | 51.49 | **+23.35** | +21.44 | **+23.35** | +23.36 | **0.000** | **0.908** | **3.44** | **0.10** | — | — |
| Event B (raw, $3\,R_E$ crest) | 1125–1140 | **34.62** | **1.00** | 22.68 | **+34.85** | +33.99 | **+34.85** | +34.86 | **0.000** | 0.155 | **6.18** | 1.91 | **0.019** | 0.002 |
| Event B (`cln`, $3\,R_E$ crest) | 1124–1140 | **37.81** | **1.00** | 23.54 | **+36.20** | +34.61 | **+36.20** | +36.36 | **0.000** | 0.171 | **6.16** | 1.66 | **0.036** | 0.000 |
| Event B (raw, $5\,R_E$ crest) | 1125–1140 | **34.96** | **1.00** | 22.68 | **+35.46** | +55.04 | **+35.46** | +35.22 | **0.000** | 0.494 | **6.23** | **0.30** | — | — |
| Event C (raw) | 1192–1204 | **19.93** | **0.65** | 47.25 | +26.89 | +20.70 | **+21.42** | +21.56 | 0.229 | 0.584 | 2.11 | 0.71 | 0.157 | 0.076 |
| Event C (`cln`) | 1192–1206 | **20.73** | **0.61** | 48.39 | +26.59 | +20.11 | **+20.85** | +21.00 | 0.236 | 0.537 | 2.00 | 0.95 | 0.110 | 0.090 |
| Event C (raw, $5\,R_E$ crest) | 1192–1204 | **18.04** | **0.62** | 47.28 | +22.77 | +17.48 | **+17.71** | +18.36 | 0.210 | 0.577 | 2.50 | 0.65 | — | — |

*(Notes: (i) in Event A, the ~2.7 kV difference between `dPhi/dt = 25.1 kV` and `V_{X,lim} - V_O = 22.2 kV` under `z_O >= 1 R_E` arises because curved flank slices at $|y| > 2\,R_E$ climb northward across the $z_O = 1.0\,R_E$ cutoff during growth; in the unclipped `orig` comoving routine, `V_{X,lim} - V_O = 25.13 kV` matches `dPhi/dt = 26.08 kV` to `< 1 kV`; (ii) in Event B, widening the crest search from $3\,R_E$ to $5\,R_E$ lets $X_N$ reach the distant northern 4-domain separator at $z_{\mathrm{sep},4} \approx +3.3\text{–}4.4\,R_E$, reducing $|z_{X,N} - z_{\mathrm{sep},4}|$ from `1.91` to `0.30 R_E` and raising $\bar V_{X,N} - \bar V_O$ to `+55.0 kV`, while leaving $\Phi_{\mathrm{pol}}$, $f_S = 1.00$, and $\bar V_{X,S} - \bar V_O$ essentially unchanged because $X_S$ is 100% limiting.)*

**Global `ref=2` null-to-null separator audit (`flux_budget_and_topology.json`, `ref2_audit`):**
- **Event A:** At `t = 1054, 1058, 1066, 1072 s`, every global `ref=2` null-to-null separator ($r > 5\,R_E$) lies `2.30–4.32 R_E` (min) / `3.25–6.84 R_E` (median) away from $X_S$. At `t = 1062 s`, a single north–south meridional segment connects one null on $X_S$ (`y=+0.81, z=+1.30`) to the northern null on $X_N$ (`y=+0.52, z=+4.18`), touching $X_S$ at one point (`min = 0.32 R_E`, `med = 1.29 R_E`, absent on finer `ref=3`); only at mature `t = 1076 s` does a flank-to-northern-null separator sweep across the dayside (`min = 0.03 R_E`, `med = 1.05 R_E`).
- **Event B:** Median distance from $X_S$ to global `ref=2` separators is `1.13–13.79 R_E` (`10.65 R_E` min at `1126 s`, `4.67 R_E` min at `1138 s`; localized single-point touches at `1114, 1122, 1132 s` with median `1.13–1.57 R_E`).
- **Event C:** Active-sheet separators thread the flanks and core (`med = 0.48–1.58 R_E` for $X_S$, `0.58–1.35 R_E` for $X_N$ across `1186–1210 s`).

### Table 4: Event A Strict Upper-Box Full 1 s Birth Sequence (`make_eventA_birth_table.py` → `eventA_birth_table.json`)

Every quantity is computed strictly inside $y \in [-3.5, 3.5]\,R_E$, $z \in [1.0, 4.0]\,R_E$ (quiet baseline `1040–1051 s` identically `0.0000 MWb` with `1 (1,0) / 0` raw and cleaned on all 8 sampled frames; `BxC` at $(y=-0.08, z=+2.28)$; `cln` uses 800-iter SOR `divB: 0.013 → 0.0046`, `hit_fac = 0.75`).

| $t$ [s] | $\Phi_{[1,4]}$ | $V_{\mathrm{FR}>2}$ | $V_O^{[1,4]}$ | $V_{X,S}\!-\!V_O$ | $V_{X,N}\!-\!V_O$ | $B_x^{\mathrm{ctr}}$ | Raw $N(X,O)$ / $S$ | `cln` $N(X,O)$ / $S$ | `max_xz_turns` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1040–1051 | 0.0000 | 0.00–0.02 | 0.0–2.1 | −0.1–0.0 | 0.0–0.4 | +0.18–+0.47 | 1 (1,0) / 0 | 1 (1,0) / 0 | — |
| 1052 | 0.0003 | 0.02 | 5.3 | +0.2 | +1.9 | +0.16 | 1 (1,0) / 0 | 1 (1,0) / 0 | 0.91 |
| 1053 | 0.0009 | 0.02 | 7.4 | +0.6 | +3.5 | +0.05 | 1 (1,0) / 0 | 1 (1,0) / 0 | — |
| 1054 | **0.0024** | 0.03 | 10.4 | +1.6 | +6.0 | **−0.07** | 1 (1,0) / 0 | 1 (1,0) / 0 | 0.90 |
| 1055 | **0.0047** | 0.09 | 13.9 | +2.4 | +7.8 | −0.19 | 1 (1,0) / 0 | 1 (1,0) / 0 | 0.90 |
| 1056 | 0.0078 | 0.12 | 14.9 | +3.2 | +8.3 | −0.33 | **3 (1,2)** / 0 | **1 (1,0)** / 0 | 0.89 |
| 1057 | 0.0118 | 0.18 | 17.7 | +4.2 | +11.0 | −0.48 | 3 (1,2) / 0 | **3 (1,2)** / 0 | 1.02 |
| 1058 | 0.0173 | 0.26 | 23.0 | +6.5 | +12.7 | −0.64 | 4 (3,1) / 0 | 2 (0,2) / 0 | 1.01 |
| 1059 | **0.0245** | 0.32 | 29.9 | +8.1 | +12.9 | −0.79 | 3 (2,1) / 0 | 4 (2,2) / 0 | 1.02 |
| 1060 | 0.0333 | 0.38 | 33.1 | +10.0 | +11.1 | −0.92 | 3 (2,1) / 0 | 3 (1,2) / 0 | **11.02** |
| 1061 | 0.0447 | 0.46 | 33.1 | +12.2 | +10.6 | −1.07 | 2 (1,1) / 0 | 3 (1,2) / 0 | 11.99 |
| 1062 | 0.0579 | 0.60 | 33.3 | +12.5 | +7.5 | −1.21 | 2 (1,1) / 0 | 2 (1,1) / 0 | 11.99 |
| 1064 | 0.0865 | 0.89 | 35.8 | +15.2 | +4.0 | −1.47 | 2 (1,1) / 0 | 3 (2,1) / **1** | — |
| 1068 | 0.1615 | 1.46 | 36.9 | +21.2 | +0.0 | −1.98 | 2 (0,2) / 0 | 2 (0,2) / 0 | — |
| 1070 | 0.1909 | 1.79 | 38.0 | +22.7 | −2.5 | −2.16 | 4 (1,3) / 0 | 6 (2,4) / **1** | — |
| 1072 | 0.2114 | 2.24 | 37.5 | +24.4 | −4.4 | −2.21 | 6 (1,5) / **3** | 6 (1,5) / **3** | — |
| 1074 | 0.2278 | 2.46 | 42.0 | +23.3 | −7.7 | −2.19 | 6 (1,5) / **4** | 4 (1,3) / 0 | — |
| 1076 | 0.2406 | 2.74 | 44.0 | +25.8 | −7.7 | −2.14 | 7 (1,6) / **1** | 4 (1,3) / **2** | 39.61 |
| 1078 | 0.2436 | 2.88 | 45.8 | +26.9 | −8.9 | −2.05 | 4 (1,3) / 0 | 4 (1,3) / 0 | — |

*(Note: in the strict `[1.0, 4.0]` box, `10%` of `0.2436 MWb` is crossed at **`t = 1059 s`** [`0.0245 MWb`], one second before `max_xz_turns` jumps `1.02 → 11.02` at `1060 s`; `V_{X,S} - V_O` tracks the 1 s change $d\Phi_{[1,4]}/dt$ to $\sim 0.5\;\mathrm{kV}$ across `1054–1068 s`, after which the northern crest exits above $z = 4.0\,R_E$ and `V_{X,N} - V_O` turns negative at the ceiling.)*

### Table 5: Cadence Subsampling & Null Polarity Robustness

**Cadence sensitivity ($\sigma = 0.5\,\Delta x$, `hit_fac = 0.6`, 1 s vs 2 s vs 4 s):**
- Event A (`1048–1070 s`): `t_Phi10 = 1061 / 1062 / 1064 s`, `t_N1 = 1056 / 1056 / 1056 s`, `t_X1 = 1058 / 1058 / 1060 s`, `t_S1 = 1070 / 1070 / none`.
- Event B (`1114–1136 s`): `t_Phi10 = 1125 / 1126 / 1126 s` (full-window 10% threshold; `1123 / 1124 / 1122 s` if normalized to the `1114–1136 s` sub-window), `t_N1 = t_X1 = t_S1 = 1114 s` at all three cadences.

**Null polarity robustness $R_{\mathrm{div}} = \min_i|\mathrm{Re}\,\lambda_i| / |\mathrm{tr}\,J|$ & raw $\det(J)$ A/B flip fraction (across all 14 configs; `X-type` combines `X_real` + `X_weak_spiral`):**

| Setting | `X-type` count | med $R_{\mathrm{div}}$ | frac($>1.5$) | med $|\nabla\cdot\mathbf{B}|/\|J\|_F$ | `flip_AB` | `O_spiral` count | med $R_{\mathrm{div}}$ | frac($>1.5$) | med $|\nabla\cdot\mathbf{B}|/\|J\|_F$ | `flip_AB` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $\sigma = 0.0$ | 222 | 1.37 | 0.46 | 0.0068 | 0.09 | 269 | 0.90 | 0.33 | 0.0057 | 0.08 |
| $\sigma = 0.0$ (`cln`) | 225 | 0.76 | 0.34 | 0.0087 | 0.08 | 268 | 0.66 | 0.27 | 0.0075 | 0.10 |
| $\sigma = 0.5\Delta x$ | 200 | 1.42 | 0.48 | 0.0058 | 0.10 | 242 | 1.02 | 0.31 | 0.0054 | 0.07 |
| $\sigma = 1.0\Delta x$ | 176 | 1.31 | 0.47 | 0.0047 | 0.03 | 201 | 0.96 | 0.36 | 0.0044 | 0.04 |

### Table 6: Exact 3D Stokes' Theorem Closure, 3D RK4 Cross-Sectional FTE Flux Census, and SOR `∇·B` Convergence (`deep_3d_and_sor_checks.py` → `deep_3d_and_sor_checks.json`)

**A. Exact 3D curved-magnetopause Stokes' theorem audit ($\Phi_{3\mathrm{D}} = \iint (B_x - B_y \partial_y x_{\mathrm{MP}})\,dy\,dz$ and $V_{3\mathrm{D}} = V_{2\mathrm{D}} + \Delta V_{\mathrm{tilt}} + \Delta V_{\mathrm{slope}} + \Delta V_{\mathrm{cap}}$):**

| Event & window | $\Phi_{S,3\mathrm{D}}$ vs $\Phi_{S,2\mathrm{D}}$ | $d\Phi_{S,3\mathrm{D}}/dt$ [kV] | Mean $V_{2\mathrm{D},S}$ [kV] | Mean 3D corr (tilt+slope+cap) | Mean **$V_{3\mathrm{D},S}$** [kV] | Mean $V_{2\mathrm{D},N}$ → **$V_{3\mathrm{D},N}$** [kV] |
|---|---:|---:|---:|---:|---:|---:|
| Event A (`orig`, `1062–1072 s`) | +7.3% to +10.0% | **27.0** | +24.7 | **+0.9** (+3.8%) | **+25.7** | +20.4 → +15.8 (−4.6) |
| Event B (`1126–1138 s`) | −11.1% to −17.3% | **31.6** | +34.3 | **−1.9** (−5.4%) | **+32.4** | +32.7 → +21.6 (−11.1) |
| Event C (`1194–1204 s`) | −2.2% to −3.8% | **24.7** | +27.0 | **−3.7** (−13.6%) | **+23.3** | +20.4 → +17.9 (−2.5) |

*(3D curvature, tilt, slope, and flank end-cap corrections change the limiting southern rate by only `+3.8%` in Event A and `-5.4%` in Event B while pulling the northern patch downward by `−4.6` and `−11.1 kV`; in all three events the exact 3D Stokes EMF $V_{3\mathrm{D},S}$ closes exact curved-surface $d\Phi_{S,3\mathrm{D}}/dt$ to `0.8–1.4 kV`.)*

**B. Direct 3D RK4 field-line connectivity census inside the FTE cross-section (`vg_fluxrope > 2` across $y \in \{-1.5, 0, +1.5\}\,R_E$, `max_steps = 2500` on global `ref=2`):**
- **Event A (`1058 → 1072 s`, `6 → 42` cells):** **`0.0%` open-North and `0.0%` IMF** at every snapshot through `t = 1072 s` in both direct RK4 tracing and `vg_connection`; the growing cross-section is `83–92%` open-South at `1058–1066 s`, developing a `14–63%` long helically trapped core (`> 157 R_E` path length) at `1066–1076 s` with `0–17%` closed inner edge. Open-North flux first enters the FTE cross-section at **`t = 1076 s`** (`2.0%` RK4, `n = 51` cells), after >90% of flux buildup.
- **Event B (`1114 → 1138 s`, `18 → 59` cells):** **`0.0%` open-North and `0.0%` IMF** throughout growth in both RK4 and `vg_connection` (`48–88%` open-South, `2–52%` helically trapped, `0–13%` closed edge).
- **Event C (`1186 → 1204 s`, `21 → 48` cells):** Directly transitions from `0.0%` open-North at `1186 s` (`57%` closed, `19%` open-South, `24%` trapped) through `3.3%` open-North / `50%` open-South at `1194 s` and `43.9%` IMF / `17%` open-South at `1198 s` to **`20.8%` open-North RK4 (`52.1%` `vg_connection`)** and `43.8%` IMF at `1204 s`, confirming the 4-domain separator sweep in full 3D.

**C. Event A SOR `∇·B` convergence & multi-pass ladder (`1055–1072 s`):**
- Single-pass masked SOR (`omega = 1.80`) is identically converged from `n_iter = 400` through `3200` (`divB: 0.0130 → 0.0046`, median $|\Delta\mathbf{B}| = 0.040\;\mathrm{nT}$). Sequential 1-, 2-, and 3-pass SOR (`n_iter = 600`/pass) lowers `divB` further (`0.0130 → 0.0046 → 0.0030 → 0.0023`, total median $|\Delta\mathbf{B}| = 0.035\;\mathrm{nT}$, p95 `0.27 nT`):
  - Eliminates the marginal `t = 1056 s` null pair at 1 pass (`N_comov: 2 → 0`), and eliminates `t = 1057 s` at 3 passes (`N_comov: 2 → 1 → 0`), shifting first cleaned nulls to `t = 1058 s` (`N_comov = 2` persists across all 3 passes), while also shrinking the tiny `t = 1055 s` embryonic flux (`0.0047 → 0.0005 → 0.0001 MWb`).
  - The single-frame `t = 1064 s` macro-separator (`S = 1`, `Vsig = 6.6 kV`) persists identically across `n_iter = 400..3200`, across `hit_fac = 0.60` and `0.75`, and across 1-, 2-, and 3-pass SOR (`S = 0` at `1063 s` throughout), confirming it is not a `hit_fac` or under-converged-SOR artifact.

**D. Local plasma reconnection & QSL diagnostics along $X_S$, $O$, and $X_N$ (`reconnection_qsl_diagnostics`):**
- Confirms physically that the non-separator southern crest $X_S$ in Events A and B is an **active quasi-separatrix layer (QSL) reconnection line**, not a 2D geometric artifact:
  - **Event A (`1062–1072 s`):** $X_S$ carries a stronger current sheet ($J_y = 17.4\text{–}17.6\;\mathrm{nA/m^2}$ vs $14.1\text{–}15.4$ at $X_N$), diverging reconnection outflow ($\partial v_z/\partial z = +19.2\text{ to }+20.5\;\mathrm{mHz}$, vs converging $-1.0\text{ to }-16.9\;\mathrm{mHz}$ at $O$), stronger non-ideal dissipation ($\mathbf{J}\cdot\mathbf{E}' = 29.0\text{–}31.7\;\mathrm{pW/m^3}$, nearly $2\times$ $O$'s $16.8\text{–}17.8\;\mathrm{pW/m^3}$ and exceeding $X_N$'s $21.1\text{–}28.3\;\mathrm{pW/m^3}$), and strongly elevated finite-arclength magnetic squashing factor ($\mathrm{med}\,Q = 169\text{–}244$, $30\text{–}50\times$ higher than $O$'s $3.6\text{–}7.2$).
  - **Event B (`1126–1138 s`):** $X_S$ shows $J_y = 15.6\text{–}17.2\;\mathrm{nA/m^2}$, diverging $\partial v_z/\partial z = +6.7\text{ to }+7.0\;\mathrm{mHz}$ (vs $-11.8\text{ to }-19.6\;\mathrm{mHz}$ at $O$), $\mathbf{J}\cdot\mathbf{E}' = 16.7\text{–}23.2\;\mathrm{pW/m^3}$ ($3\text{–}4\times$ $O$'s $4.5\text{–}8.3\;\mathrm{pW/m^3}$), and $\mathrm{med}\,Q = 95\text{–}203$ (vs $4.2\text{–}5.0$ at $O$).
  - **Event C (`1194–1204 s`):** Both $X_S$ ($\mathbf{J}\cdot\mathbf{E}' = 31\text{–}35\;\mathrm{pW/m^3}$, $\mathrm{med}\,Q = 171\text{–}227$) and $X_N$ ($\mathbf{J}\cdot\mathbf{E}' = 28\text{–}35\;\mathrm{pW/m^3}$, $\mathrm{med}\,Q = 223\text{–}243$) are symmetrically active reconnection QSLs/separators bracketing the converging O-line ($\partial v_z/\partial z = -15\text{ to }-29\;\mathrm{mHz}$, $\mathrm{med}\,Q = 3.9\text{–}7.4$).

**E. Independent topological & `∇·B → 0` verification (`independent_topo_checks.py` → `independent_topo_checks.json`):**
- **Exhaustive solid-angle Poincaré–Hopf degree certificate (no Newton solver):** Scanning all `17,010–20,439` `ref=3` cells in Event A's comoving box (`1052–1064 s`, plus `2×2×2` trilinear subdivision on all low-$|\mathbf{B}|$/sign-change cells) confirms **exact zero** topological nulls under both face triangulations at `1052 s` and `1054 s` (`deg(A,B) = sub2 = (0,0)`), an incipient diagonal-dependent pair at `1055 s` (`(0,2)`, `newton = 0`) right at `0.0047 MWb` emergence, and **100% agreement** (`sub2 = (2,2), (2,2), (4,4), (3,3), (4,4), (4,4)` vs `newton = 2, 2, 4, 3, 4, 4`) across `1056–1064 s` (zero missed trilinear nulls).
- **Exact minimum-$L_2$ Helmholtz–Hodge centered-divergence projection (`(D D^T)λ = D B` via CG):** Drives centered `|∇·B|` on every interior `ref=3` cell from `0.013` down to **`2.1–2.5 × 10⁻¹⁴`** (`dB_med = 0.038–0.040 nT`), independently confirming that marginal `1056–1057 s` nulls vanish (`N = 0`, shifting first nulls to `1058 s`, `N = 2` `O_spiral`, matching 3-pass SOR) while the `1055 s` embryonic flux drops to `0.0000 MWb`. Critically, under machine-precision `div(B)` cleaning, a 2-frame local macro-separator (`S = 1`, `Vsig = 8.3–8.6 kV`, identical at `hit = 0.60` and `0.75`) appears at `t = 1063–1064 s` (`S = 0` at `1062 s`; `phi_iso = 0.0380 → 0.0510 MWb`, `phi_1_4 = 0.0271 → 0.0376 MWb`), sitting **within `±1 s` of the cleaned comoving 10% onset** (`-1 s` vs HH-projected `1064 s`, `0 s` vs SOR-cleaned `1063 s`, `+1 s` vs HH strict `[1,4]` `1062 s`, `+2 s` vs raw `1061 s`) — underscoring how tight the `1–2 s` separator margin in the cleaned/smoothed Event A configs is.
- **Full 3D null separatrix-curtain (72-ray fan + spines) audit vs $X_S$:** In Event A (`1058–1072 s`), the northern-separator null's full fan+spine curtain lies median `6.0–8.8 dx` (`0.95–1.38 R_E`) from $X_S$ (`9–15%` within $2\Delta x$ during `1062–1072 s`), and even combining all local nulls' fans and spines, only `11–27%` of $X_S$ lies within $1\Delta x$ (`11%` at `1070–1072 s`). In Event B (`1126, 1132 s`), the northern curtain lies median `3.9–5.8 dx` away (`8–13%` within $2\Delta x$) and only `6–19%` of $X_S$ lies within $1\Delta x$ of any null fan or spine, confirming most of $X_S$ is detached even from 3D null separatrix surfaces.

### Figures
- `fig_eventA_mp_maps.png`: $B_x$ on the $B_z = 0$ magnetopause surface at `t = 1052, 1055, 1056, 1058, 1062, 1068, 1076, 1078 s`, showing the cyan dashed **global 4-domain topological separator** $z_{\mathrm{sep},4}$ hugging the pre-existing northern X-line $X_N$ while Event A and its supplying southern X-line $X_S$ grow $2\text{–}3.5\,R_E$ further south, with open-North breakthrough inside Event A only at `t = 1076–1078 s`.
- `fig_flux_budget_and_sep4.png`: 2×3 summary across Events A, B, and C showing (top) $z_{X,N}, z_O, z_{X,S}$ against the global 4-domain separator $z_{\mathrm{sep},4}(t)$ and (bottom) Faraday-law flux-budget closure $d\Phi_{\mathrm{pol}}/dt$ vs $V_{X,S}-V_O$, $V_{X,N}-V_O$, $V_{X,\mathrm{lim}}-V_O$, and $V_O$.
- `fig_3d_stokes_and_qsl.png`: 3-panel summary of Table 6 showing (a) exact 3D Stokes closure ($d\Phi_{S,3\mathrm{D}}/dt$, $V_{2\mathrm{D},S}$, $V_{3\mathrm{D},S}$, $V_{3\mathrm{D},N}$), (b) full 3D RK4 cross-sectional FTE connectivity census across Events A–C, and (c) local QSL squashing factor $Q$ and dissipation $\mathbf{J}\cdot\mathbf{E}'$ at $X_S$, $O$, and $X_N$.
- `fig_eventA_timeline.png`, `fig_eventB_timeline.png`, `fig_eventC_timeline.png`: 4-panel timelines showing $\Phi_{\mathrm{pol}}$ & $V_{\mathrm{FR}>2}$; the two-sided X-minus-O flux budget vs $d\Phi_{\mathrm{pol}}/dt$ and internal macro-separator voltages; 3D nulls; and macro-separators across $\sigma = 0, 0.5, 1.0\,\Delta x$.

---

## 4. Weakest Step & What Remains Open

- **Weakest steps:**
  1. **Sensitivity of marginal null creation, polarity, and transient separators to the ~1% numerical `∇·B` residual** in cell-centered `vg_b_vol` (raw $\det(J)$ vs trace-free $J_{\mathrm{df}}$ flips A/B polarity on `8–10%` of nulls overall; 1-pass and 3-pass masked SOR remove the marginal `t = 1056–1057 s` `O_spiral` pairs, shifting first cleaned nulls to `1057 s` and `1058 s`, while preserving a 1-frame separator at `1064 s` only `1 s` after `10%` flux onset; under exact minimum-$L_2$ Helmholtz–Hodge projection to `divB ~ 2×10⁻¹⁴`, first nulls likewise start at `1058 s` while the local separator appears at `1063–1064 s`, within `±1 s` of cleaned comoving `10%` onset).
  2. **2D flux-function approximation vs 3D source tracing:** While our exact 3D Stokes' theorem audit (Table 6A) proves that curved-magnetopause tilt, slope, and flank end-cap terms alter the limiting $V_{X,S} - V_O$ rate by only `+3.8%` (Event A), `-5.4%` (Event B), and `-13.6%` (Event C) — closing exact 3D $d\Phi_{S,3\mathrm{D}}/dt$ to `0.8–1.4 kV` — and direct 3D RK4 cross-sectional tracing confirms the FTE connectivity evolution (Table 6B), full time-dependent 3D Lagrangian tracking of individual reconnected flux bundles (especially under nonzero IMF $B_y$) remains open.
- **Still open:**
  1. Nonzero-IMF-$B_y$ and nonzero-dipole-tilt global simulations (interlaced double-flux-tube FTEs around a global tilted separator);
  2. Observed spacecraft FTEs, resistive MHD tearing-mode onset, higher spatial resolution ($\Delta x \ll 1000\;\mathrm{km}$ / electron kinetics), and the very first FTE at $t < 501\;\mathrm{s}$;
  3. Exact divergence-free staggered (`fsgrid`) face-field separator reconstruction and full 3D Lagrangian flux-tube tracing.

---

## 5. Closest Prior Result

- Horaites et al. (2026), arXiv:2602.02330 (*JGR: Space Physics*): analyzes `FHA`, identifies 3D nulls segmenting FTEs into opposite-helicity flux ropes at `t = 1165 s`, without tracing null/separator birth timing or two-sided flux supply.
- Pfau-Kempf et al. (2025), *Ann. Geophys.* 43, 469–488: tracks FTE flux ropes globally in `FHA` without locating 3D nulls or separators.
- Mao et al. (2026), *Plasma Phys. Control. Fusion*, `10.1088/1361-6587/ae81e5`: shows in lab-MHD (SPERF–TREX) that a secondary island converts an X-line into a null pair + separator — consistent with Event A's late internal null/separator proliferation (`1070–1076 s`).

---

## 6. Exact Reproduction Commands

All scripts live in this folder and default to reading snapshots from `snaps/` (or `--snaps <dir>`):

```bash
# 1. Fetch dayside-cropped plasma snapshots from CSC Allas (CC BY 4.0, 85 files)
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python3 fetch_fha.py --out snaps --plasma --workers 4 \
  --indices 1040 1042 1044 $(seq 1046 2 1078) $(seq 1049 2 1069) \
            $(seq 1092 2 1142) $(seq 1115 2 1135) $(seq 1180 2 1212)

# 2. Reproduce Table 4 (strict [1.0, 4.0] full 1 s birth sequence -> eventA_birth_table.json)
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
  python3 make_eventA_birth_table.py --snaps snaps

# 3. Reproduce Tables 2 & 3 (two-sided X-minus-O flux budget, uniform multi-threshold onsets,
#    4-domain & ref=3/ref=2 separator proximity, RK4 validation -> flux_budget_and_topology.json)
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
  python3 analyze_flux_and_separators.py --snaps snaps --out flux_budget_and_topology.json

# 4. Reproduce the 14-config robustness matrix (-> results/*.json), summary_matrix.json, and all 5 PNGs
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
  python3 run_event_matrix.py --snaps snaps --out results
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python3 summarize_pc004825.py --results results --budget flux_budget_and_topology.json --out .
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python3 make_mp_maps.py --snaps snaps --out fig_eventA_mp_maps.png
# 5. Reproduce Table 6 & fig_3d_stokes_and_qsl.png (SOR convergence & 1/2/3-pass ladder,
#    exact 3D Stokes audit, 3D RK4 FTE flux census, and local QSL/reconnection diagnostics)
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
  python3 deep_3d_and_sor_checks.py --snaps snaps --out deep_3d_and_sor_checks.json --fig fig_3d_stokes_and_qsl.png

# 6. Reproduce Table 6E (solid-angle degree certificate, exact min-L2 Helmholtz-Hodge divB->0,
#    and full 3D null fan/spine separatrix-curtain audit -> independent_topo_checks.json)
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
  python3 independent_topo_checks.py --snaps snaps --out independent_topo_checks.json
```
