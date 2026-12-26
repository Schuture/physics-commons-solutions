# PC-004825: Timing of 3D Magnetic Nulls and Internal Separator Branches Relative to Flux Buildup in Magnetopause FTEs (Vlasiator 6D `FHA`)

## 1. Exact Claim & Scope

In the global 3D+3V hybrid-Vlasov Earth magnetosphere simulation **Vlasiator 6D `FHA`** (pure southward IMF $\mathbf{B}_{\mathrm{sw}} = -5\hat{\mathbf{z}}\;\mathrm{nT}$, $B_y = 0$, zero dipole tilt, $\mathbf{v}_{\mathrm{sw}} = -750\hat{\mathbf{x}}\;\mathrm{km\,s^{-1}}$, $n_{\mathrm{sw}} = 10^6\;\mathrm{m^{-3}}$, finest AMR spacing $\Delta x = 1000\;\mathrm{km} \approx 0.157\,R_E$ at the dayside magnetopause; dataset Suni & Horaites 2024, CC BY 4.0, also analyzed in Pfau-Kempf et al. 2025 and Horaites et al. 2026), we trace 3D magnetic nulls (all sign-change trilinear cubes via 27-seed damped Newton refinement, reporting both opposite-diagonal Poincaré–Hopf degrees), macro-separators ($d_{AB} \ge 1.5\,\Delta x$, 360-ray bidirectional fan-ring bisection at `ds_fac = 0.15`), and independent flux-rope/reconnection-onset metrics across **three subsolar FTE births** at **1–2 s cadence** (`1046–1212 s`, 1 s cadence on `1048–1070 s` and `1114–1136 s`; `96` cropped `.npz` files cached in `.tmp/pc004825/snaps/`, `2.6 GB`, including the coarse survey snapshots).

**Main result (strictly `partial`, scoped to `FHA`: southward IMF $B_y = 0$, zero tilt, $\Delta x = 1000\;\mathrm{km}$, no kinetic electrons):**

**Internal separator branches inside an FTE do *not* precede the onset of the FTE's flux buildup in an isolated virgin birth (Event A); early central $B_x$ reversal, `vg_fluxrope` rise, and closed-island flux buildup begin *before* any new local 3D nulls or internal separators appear, and in all three events the bulk of the FTE's poloidal flux growth is supplied by the pre-existing bounding X-line ($\bar V_{X,N} = \int E_y\,dy \approx 57\text{–}73\;\mathrm{kV}$, vs $d\Phi_{\mathrm{pol}}/dt \approx 21\text{–}38\;\mathrm{kV}$), while internal macro-separators contribute far smaller mean signed voltages ($\overline{\sum|\int E_\parallel\,ds|} \approx 0.2\text{–}9.2\;\mathrm{kV}$; upper bound $\overline{\sum\int |E_\parallel|\,ds} \approx 0.7\text{–}22.6\;\mathrm{kV}$).** Specifically:

1. **Event A — Isolated virgin northward-moving FTE (`t = 1046–1078 s`, 1 s cadence on `1048–1070 s`):**
   - In the strict upper magnetopause box ($y \in [-3.5, +3.5]\,R_E$, $z \in [1.0, 4.0]\,R_E$, Table 2), only the single pre-existing northern primary `X_real` null ($z \approx 3.5\text{–}3.8\,R_E$) exists through **`t = 1055 s`** in **both** raw and masked 3D SOR `∇·B`-cleaned fields (`raw_S = cln_S = 0`).
   - Early onset occurs during **`t = 1052–1055 s`** (note carefully: the strong `min B_x` in `|y| > 1.5` at `1048–1054 s` is a **decaying older remnant**, `BxF: -7.89 → -4.97 nT`, not Event A itself; Event A's own central `(y=-0.08, z=+2.28)` $B_x$ first crosses zero at **`t = 1054 s`** (`-0.07 nT`), `V_FR>2` jumps `0.03 → 0.09 R_E³` at **`t = 1055 s`**, `Φ_pol[1,4]` climbs `0.0000 → 0.0047 MWb`, and strict `V_{X,N}[1,4]` climbs `1.3 → 21.7 kV`). Note: independent 3D coiling checks show multi-turn closed coiling develops *after* `1055 s` (`t = 1054–1055 s` is early $B_x$ reversal and `vg_fluxrope` onset; maximum `(x,z)` field-line winding inside `[1,4]` jumps from `~0.9–1.0` open/sheared baseline turns at `1052–1058 s` to `12.0` turns at `1062 s` and `39.6` turns at `1076 s`).
   - The **first new 3D null pair** (`O_spiral` pair at the trailing edge $y \approx -0.3, +0.4\,R_E$, $z \approx 1.3\text{–}1.4\,R_E$) appears at **`t = 1056 s`** in raw/`σ=0.5` (`1057 s` at `σ=1.0`). Masked 3D SOR solenoidal projection (`divB: 0.0130 → 0.0046`, $\Delta B$ med `0.04 nT`, p95 `0.24 nT`) **eliminates this `t = 1056 s` pair** (`N = 2 → 0` in the comoving box; `3 → 1` in `[1,4]`), shifting first cleaned nulls to **`t = 1057 s`** (and a deeper `divB → 0.0023` SOR pass in independent verification eliminates `t = 1057 s` as well, shifting first cleaned nulls to `t = 1058 s`!).
   - **Internal macro-separators ($d_{AB} \ge 1.5\,\Delta x$)** are absent through **`t = 1070 s`** at $\sigma = 0.0$ (`t_S1 = 1072 s`, `17–18 s` after onset, when $\Phi_{\mathrm{pol}} = 0.321\;\mathrm{MWb}$: `S_mac = 3` at `1072 s` with `4.31 dx O→O`, `5.38 dx X→O`, `21.0 dx O→X`, `∑|∫E_∥ds| = 16.5 kV`, `∑∫|E_∥|ds = 37.5 kV`; `S_mac = 4` at `1074 s`, `11.3 / 20.5 kV`; `S_mac = 1` at `1076 s`, `0.5 / 1.0 kV`; `S_mac = 0` at `1078 s`). With smoothing or `∇·B` cleaning, first macro-separators appear at **`t = 1070 s`** ($\sigma = 0.5$, `hit = 0.6, 1.0`; `0.2 / 1.1 kV`), **`1064 s`** (`σ=0.0` SOR-cleaned; `6.6 / 7.9 kV`), or **`1063 s`** (`σ=1.0`). Across all 5 Event A configs, `S_mac = 0` on **`64–82%`** of 10%→90% growth frames, with mean `∑|∫E_∥ds| = 0.4–2.5 kV` (`∑∫|E_∥|ds = 0.7–5.3 kV`) vs `V_{X,N} = 69.8–72.9 kV` and `dΦ_pol/dt = 25.4–26.1 kV`.
   - *(Correction from v1: the earlier fixed-diagonal `|deg| < 0.5` filter in `topo3d.py` missed real thin-sheet trilinear nulls at `1060–1078 s`, undercounting `t = 1072–1078 s` nulls and missing the `1072–1076 s` raw macro-separators. Removing that skip shifts Event A's raw `t_S1` from `none` to `1072 s` — still `17–18 s` after onset.)*

2. **Event B — Southward-moving FTE from a decaying active-sheet trough (`t = 1092–1142 s`, 1 s cadence on `1114–1136 s`):**
   - Unlike virgin Event A, the comoving sheet already carries `N = 4–9` persistent `X_real`/`O_spiral` nulls and intermittent macro-separators during the pre-growth trough (`t_S1 = 1104 s` at `σ=0, 0_cln, 1.0`; `1114–1115 s` at `σ=0.5`).
   - During rapid growth (`t = 1120–1130 s`, $\Phi_{\mathrm{pol}}: 0.093 \to 0.294\;\mathrm{MWb}$, $V_{\mathrm{FR}>2}: 0.89 \to 2.02\,R_E^3$), macro-separators are **intermittent and weak** (`S_mac = 0` on `47–71%` of 10%→90% growth frames across all 5 Event B configs; at `σ=0.0` `1120–1130 s` hits `S_mac = 1–2` at `1120, 1122, 1125–1127 s` with `0.2–8.1 kV` signed / `0.2–9.4 kV` upper bound; at `hit_fac = 1.0` `1121–1130 s` are all `S_mac = 0`). Over the growth window, `dΦ_pol/dt = 34.6–37.8 kV`, $\bar V_{X,N} = 56.7\text{–}58.1\;\mathrm{kV}$, mean `∑|∫E_∥ds| = 0.2–1.6 kV` ($\le 4.6\%$ of $d\Phi/dt$), and mean `∑∫|E_∥|ds = 2.8–4.5 kV`.

3. **Event C — Quasi-stationary subsolar FTE from a heavily null-populated active sheet (`t = 1180–1212 s`, 2 s cadence):**
   - The pre-existing decaying sheet already holds `N = 11–21` nulls and `S_mac = 4–12` macro-separators (`∑|∫E_∥ds| = 20–35 kV`, `∑∫|E_∥|ds = 43–95 kV` at `σ=0.0`) **before** Event C's flux rises at `t = 1192–1194 s` ($\Phi_{\mathrm{pol}}: 0.229 \to 0.525\;\mathrm{MWb}$, $V_{\mathrm{FR}>2}: 1.54 \to 2.43\,R_E^3$).
   - Crucially, **topological complexity *decreases* during coherent growth**: at `σ=0.0`, `N` drops from `17–21` (`1180–1186 s`) to `5–7` (`1208–1212 s`), and `S_mac` drops from `4–12` to `0–1` (`0.0 kV` on `1204, 1208–1212 s`), while `V_{X,N}` rises `51.7 → 70.8 kV`. Growth-phase mean: `dΦ_pol/dt = 21.2–21.6 kV`, $\bar V_{X,N} = 68.5\text{–}69.0\;\mathrm{kV}$, `∑|∫E_∥ds| = 3.4–9.2 kV`, `∑∫|E_∥|ds = 10.0–22.6 kV` (`f_{S=0} = 0.00–0.50`).

**Scope limitation (must not be overclaimed):** All results apply strictly to southward-IMF ($B_y = 0$), zero-tilt, ion-kinetic hybrid-Vlasov FTEs in Vlasiator run `FHA` ($\Delta x = 1000\;\mathrm{km}$, no kinetic electrons). They do **not** settle **interlaced double-flux-tube FTEs under nonzero IMF $B_y$**, nonzero dipole tilt, resistive MHD tearing-mode onset, or the very first FTE at $t < 501\;\mathrm{s}$ (not stored in `bulk1/`). Thus the verdict on the general problem is **`partial`**. Distinguishing virgin birth (Event A) from active-sheet rebirth (Events B, C) is essential because pre-existing nulls/separators from decaying earlier FTEs routinely inhabit active sheets before new flux buildup.

---

## 2. Dataset, Coordinate Validation & Solver Benchmarks

- **Dataset:** J. Suni & K. Horaites (2024), *Vlasiator 6D 'FHA' dataset*, Fairdata Etsin (`urn:nbn:fi:att:3ce0f038-2c69-4c7c-8f67-7a71e9e57b56`, CC BY 4.0), accessed via HTTP Range (`206 Partial Content`) from CSC Allas (`bulk1/bulk1.0000501.vlsv`–`bulk1.0001612.vlsv`, 1112 snapshots at 1.0 s cadence; verified timestamps `501.005 s`, `1165.001 s`, `1166.004 s`, `1612.001 s`). Only `CellID`, `vg_b_vol`, `vg_e_vol`, `proton/vg_v`, `proton/vg_rho`, `vg_fluxrope`, and `vg_connection` (`224.7 MB/snap` vs `11.57 GB/snap` full file) were fetched and cropped to $x \in [-2, 16]\,R_E$, $|y|, |z| \le 16\,R_E$.
- **Vlasiator citations (per Rules of the Road):** U. Ganse et al. (2023), *Phys. Plasmas* 30, 042902; M. Palmroth et al. (2018), *Living Rev. Comput. Astrophys.* 4:1; Y. Pfau-Kempf et al. (2025), *Ann. Geophys.* 43, 469–488; K. Horaites et al. (2026), arXiv:2602.02330 (*JGR: Space Physics*).
- **AMR decoding verification (`t = 1165 s`, `xcells_ini=128, ycells_ini=92, zcells_ini=92`, `max_ref=3`):**
  - Upstream solar wind ($x > 25\,R_E$, `n = 169,280`): $\langle\mathbf{B}\rangle = (-2.6\times 10^{-5},\, 2.0\times 10^{-6},\, -4.974)\;\mathrm{nT}$.
  - Equatorial magnetosphere ($6 < x < 8\,R_E$, $|y|,|z| < 1\,R_E$): $\langle B_z\rangle = +97.34\;\mathrm{nT}$ (pure dipole $+90.19\;\mathrm{nT}$ at $x = 7\,R_E$), all `vg_connection = 0`.
  - Finest AMR (`ref=3`, $\Delta x = 1000\;\mathrm{km}$): `198,016` dayside cells spanning $x \in [7.93, 12.48]\,R_E$, $y,z \in [-9.65, +9.65]\,R_E$.
  - Divergence residual inside `ref=3` ($\sum|\partial_i B_i| > 1\;\mathrm{nT/Mm}$, `n = 122,974`): median $|\nabla\cdot\mathbf{B}| / \sum|\partial_i B_i| = 0.0154$ (p90 = `0.0552`). Masked 3D red-black SOR projection (`clean_divB_sor`, 800 iterations, $\omega = 1.80$) reduces the interior median from `0.013` to `0.0046` with median $|\Delta\mathbf{B}| = 0.04\;\mathrm{nT}$ (p95 `0.24 nT`).
- **Topological solver (`topo3d.py`, fixed & validated):**
  - Searches **every** sign-change trilinear cube (no fixed-diagonal `|deg| < 0.5` skip) with 27-seed (`3×3×3`) backtracking-damped Newton refinement (`|B|² < 10⁻¹² nT²`), collecting up to 8 distinct roots per cube and storing **both** opposite-diagonal Poincaré–Hopf degrees (`deg`, `deg_alt`).
  - Analytical divergence-free 3D double-null test ($L=2.5, \alpha=0.7$, shifted by $(0.13, -0.09, 0.11)\,R_E$, $h = 0.25\,R_E$): recovered `B=(0.13, -0.09, 2.61)` (`deg = deg_alt = -1.0`) and `A=(0.13, -0.09, -2.39)` (`deg = deg_alt = +1.0`), and 90-ray fan-ring bisection (`ds_fac = 0.15, hit_fac = 0.5`) recovered the single separator (`min_d_dx = 0.499`).
  - **Voltage integration match (`sep_voltage_and_curve`):** re-traces using the **exact** `ds_fac`, `max_steps`, `hit_fac`, and `r_earth` stored by `trace_separators` and returns `NaN` (not `0.0`) on any non-hit. Across all **14** matrix configs (`339` traced macro-separators), **`n_seps_unmatched = 0`**! Reports **both** the signed magnitude `|∫ E_∥ ds|` (`Vpar_signed_kV`) and upper bound `∫ |E_∥| ds` (`Vpar_abs_kV`).
  - **Global `y`-asymmetry check:** `FHA` exhibits genuine nonzero $y$-reflection asymmetry (independent verification: median $|\Delta B_x|=0.29, |B_y^++B_y^-|=0.39, |\Delta B_z|=0.64\;\mathrm{nT}$, p90 `4.9 nT`), so off-axis null pairs are real 3D symmetry-breaking crossings, not pure roundoff.

---

## 3. Quantitative Results & Convergence/Robustness Tables

### Table 1: Full 14-Config Robustness Matrix (`summary_matrix.json`, 360-ray `ds_fac = 0.15`, `un = 0`)

Box definitions: **Event A** ($y \in [-3.5, 3.5]\,R_E$, $z_c = 1.4 + 0.045(t-1056)$, $z_{\mathrm{lo}} = \max(0.5, z_c-1.5)$, $z_{\mathrm{hi}} = z_c+1.5$; 1 s on `1048–1070 s`); **Event B** ($y \in [-3.5, 4.0]\,R_E$, $z_c = 0.7 - 0.052(t-1092)$, $z_c \pm 1.6$; 1 s on `1114–1136 s`); **Event C** ($y \in [-2.5, 4.0]\,R_E$, $z_c = 0.3 - 0.015(t-1180)$, $z_c \pm 1.6$; 2 s).

| Run | $\sigma/\Delta x$ | `cln` | `hit` | $\Phi_{\mathrm{pol}}$ [MWb] | $t_{\Phi 10}$ | $t_{V10}$ | $t_{N2}$ | $t_{X2}$ | $t_{O\in\mathrm{FR}}$ | $t_{S_{\mathrm{mac}}\ge 1}$ | $d\Phi/dt$ [kV] | $\bar V_{X,N}$ [kV] | $\overline{\sum|\int E_\parallel\,ds|}$ | $\overline{\sum\int|E_\parallel|\,ds}$ | $f_{S=0}$ |
|---|---:|:---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `EventA_iso_s0p0` | 0.0 | N | 0.6 | 0.01→0.44 | 1062 | 1061 | 1056 | 1058 | 1056 | **1072** | 26.1 | 69.8 | 2.5 | 5.3 | **0.82** |
| `EventA_iso_s0p0_cln` | 0.0 | Y | 0.75 | 0.00→0.42 | 1063 | 1061 | **1057** | 1059 | 1057 | 1064 | 25.4 | 72.9 | 1.1 | 1.7 | 0.70 |
| `EventA_iso_s0p5` | 0.5 | N | 0.6 | 0.01→0.44 | 1062 | 1061 | 1056 | 1058 | 1056 | 1070 | 26.1 | 69.8 | 1.0 | 2.0 | 0.73 |
| `EventA_iso_s1p0` | 1.0 | N | 0.6 | 0.01→0.44 | 1062 | 1061 | 1057 | 1057 | 1057 | 1063 | 26.1 | 69.8 | 0.7 | 1.1 | 0.64 |
| `EventA_hit1p0` | 0.5 | N | 1.0 | 0.01→0.44 | 1062 | 1061 | 1056 | 1058 | 1056 | 1070 | 26.1 | 69.8 | 0.4 | 0.7 | 0.73 |
| `EventB_s0p0` | 0.0 | N | 0.6 | 0.08→0.76 | 1125 | 1122 | 1104 | 1104 | 1104 | 1104 | 34.6 | 56.7 | 1.6 | 3.3 | 0.57 |
| `EventB_s0p0_cln` | 0.0 | Y | 0.75 | 0.08→0.85 | 1124 | 1122 | 1104 | 1104 | 1104 | 1104 | 37.8 | 58.1 | 1.4 | 4.5 | 0.47 |
| `EventB_s0p5` | 0.5 | N | 0.6 | 0.08→0.76 | 1125 | 1122 | 1104 | 1104 | 1104 | 1114 | 34.6 | 56.7 | 1.5 | 3.7 | 0.64 |
| `EventB_s1p0` | 1.0 | N | 0.6 | 0.08→0.76 | 1125 | 1122 | 1104 | 1104 | 1104 | 1104 | 34.6 | 56.7 | 0.2 | 4.2 | 0.71 |
| `EventB_hit1p0` | 0.5 | N | 1.0 | 0.08→0.76 | 1125 | 1122 | 1110 | 1110 | 1110 | 1115 | 34.6 | 56.7 | 1.0 | 2.8 | 0.71 |
| `EventC_s0p0` | 0.0 | N | 0.6 | 0.23→0.52 | 1194 | 1194 | 1180 | 1180 | 1180 | 1180 | 21.2 | 68.5 | 6.3 | 15.7 | 0.17 |
| `EventC_s0p0_cln` | 0.0 | Y | 0.75 | 0.24→0.57 | 1194 | 1194 | 1180 | 1180 | 1180 | 1180 | 21.6 | 69.0 | 9.2 | 22.6 | 0.00 |
| `EventC_s0p5` | 0.5 | N | 0.6 | 0.23→0.52 | 1194 | 1194 | 1180 | 1180 | 1180 | 1180 | 21.2 | 68.5 | 4.8 | 10.8 | 0.33 |
| `EventC_s1p0` | 1.0 | N | 0.6 | 0.23→0.52 | 1194 | 1194 | 1180 | 1180 | 1180 | 1180 | 21.2 | 68.5 | 3.4 | 10.0 | 0.50 |

*(Growth-window means $d\Phi/dt$, $\bar V_{X,N}$, voltages, and $f_{S=0}$ are evaluated on the 10%→90% $\Phi_{\mathrm{pol}}$ interval for $t \ge 1057, 1114, 1190\;\mathrm{s}$.)*

### Table 2: Event A Strict Upper-Box 1 s Birth Sequence (`make_eventA_birth_table.py` → `eventA_birth_table.json`)

Every quantity is computed **strictly** inside $y \in [-3.5, 3.5]\,R_E$, $z \in [1.0, 4.0]\,R_E$ (except `Phi[1,3.4]` capped at $z \le 3.4$, `BxC` at $(y=-0.08, z=+2.28)$, `BxF` on $|y| > 1.5$, and `cln` using 800-iter SOR `divB: 0.013 → 0.0046`, `hit_fac = 0.75`).

| $t$ [s] | $\Phi_{[1,4]}$ | $\Phi_{[1,3.4]}$ | $V_{\mathrm{FR}>2}$ [$R_E^3$] | $V_{X,N}^{[1,4]}$ [kV] | $B_x^{\mathrm{ctr}}$ [nT] | $B_x^{\mathrm{min,flk}}$ [nT] | Raw $N(X,O)$ / $S$ | `cln` $N(X,O)$ / $S$ | Raw `|∫E|`/`∫|E|` [kV] |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1048 | 0.0000 | 0.0000 | 0.00 | 1.3 | +0.44 | −7.89 | 1 (1,0) / 0 | 1 (1,0) / 0 | 0 / 0 |
| 1050 | 0.0000 | 0.0000 | 0.01 | 1.3 | +0.33 | −6.99 | 1 (1,0) / 0 | 1 (1,0) / 0 | 0 / 0 |
| 1052 | 0.0003 | 0.0003 | 0.02 | 7.3 | +0.16 | −6.25 | 1 (1,0) / 0 | 1 (1,0) / 0 | 0 / 0 |
| 1053 | 0.0009 | 0.0009 | 0.02 | 10.9 | +0.05 | −5.91 | 1 (1,0) / 0 | 1 (1,0) / 0 | 0 / 0 |
| 1054 | **0.0024** | 0.0024 | 0.03 | **16.4** | **−0.07** | −5.47 | 1 (1,0) / 0 | 1 (1,0) / 0 | 0 / 0 |
| 1055 | **0.0047** | 0.0047 | **0.09** | **21.7** | **−0.19** | −4.97 | 1 (1,0) / 0 | 1 (1,0) / 0 | 0 / 0 |
| 1056 | 0.0078 | 0.0078 | 0.12 | 23.1 | −0.33 | −4.49 | **3 (1,2)** / 0 | **1 (1,0)** / 0 | 0 / 0 |
| 1057 | 0.0118 | 0.0118 | 0.18 | 28.7 | −0.48 | −4.01 | 3 (1,2) / 0 | 3 (1,2) / 0 | 0 / 0 |
| 1058 | 0.0173 | 0.0173 | 0.26 | 35.6 | −0.64 | −3.54 | 4 (3,1) / 0 | 2 (0,2) / 0 | 0 / 0 |
| 1060 | 0.0333 | 0.0333 | 0.38 | 44.1 | −0.92 | −2.79 | 3 (2,1) / 0 | 3 (1,2) / 0 | 0 / 0 |
| 1062 | 0.0579 | 0.0579 | 0.60 | 40.8 | −1.21 | −2.11 | 2 (1,1) / 0 | 2 (1,1) / 0 | 0 / 0 |
| 1064 | 0.0865 | 0.0780 | 0.89 | 39.8 | −1.47 | −1.50 | 2 (1,1) / 0 | 3 (2,1) / **1** | 0 / 0 |
| 1068 | 0.1615 | 0.1039 | 1.46 | 36.9 | −1.98 | −1.51 | 2 (0,2) / 0 | 2 (0,2) / 0 | 0 / 0 |
| 1070 | 0.1909 | 0.1169 | 1.79 | 35.5 | −2.16 | −1.80 | 4 (1,3) / 0 | 6 (2,4) / **1** | 0 / 0 |
| 1072 | 0.2114 | 0.1265 | 2.24 | 33.1 | −2.21 | −2.03 | 6 (1,5) / **3** | 6 (1,5) / **3** | 16.5 / 37.5 |
| 1074 | 0.2278 | 0.1278 | 2.46 | 34.4 | −2.19 | −2.32 | 6 (1,5) / **4** | 4 (1,3) / 0 | 11.3 / 20.5 |
| 1076 | 0.2406 | 0.1246 | 2.74 | 36.3 | −2.14 | −2.54 | 7 (1,6) / **1** | 4 (1,3) / **2** | 0.5 / 1.0 |
| 1078 | 0.2436 | 0.1234 | 2.88 | 36.9 | −2.05 | −2.78 | 4 (1,3) / 0 | 4 (1,3) / 0 | 0 / 0 |

*(Note: $\Phi_{[1,4]}$ and $\Phi_{[1,3.4]}$ measure the closed-crest $\psi(z) = \int B_x\,dz$ prominence $\min(\psi_N, \psi_S) - \psi_O$ capped within each $z$-interval, hence saturate as the northern crest exits above $z = 3.4\text{–}4.0\,R_E$; the comoving box in Table 1 captures monotonic growth to `0.441 MWb`.)*

### Table 3: Cadence Subsampling Sensitivity ($\sigma = 0.5\,\Delta x$, `hit_fac = 0.6`)

| Event / window | $\Delta t$ [s] | Frames | $t_{\Phi 10}$ [s] | $t_{V10}$ [s] | $t_{N\ge 1}$ [s] | $t_{X\ge 1}$ [s] | $t_{S_{\mathrm{mac}}\ge 1}$ [s] |
|---|---:|---:|---:|---:|---:|---:|---:|
| Event A (`1048–1070`) | 1 | 23 | 1061.0 | 1057.0 | 1056.0 | 1058.0 | 1070.0 |
| Event A (`1048–1070`) | 2 | 12 | 1062.0 | 1058.0 | 1056.0 | 1058.0 | 1070.0 |
| Event A (`1048–1070`) | 4 | 6 | 1064.0 | 1060.0 | 1056.0 | 1060.0 | none |
| Event B (`1114–1136`) | 1 | 23 | 1123.0 | 1121.0 | 1114.0 | 1114.0 | 1114.0 |
| Event B (`1114–1136`) | 2 | 12 | 1124.0 | 1122.0 | 1114.0 | 1114.0 | 1114.0 |
| Event B (`1114–1136`) | 4 | 6 | 1122.0 | 1122.0 | 1114.0 | 1114.0 | 1114.0 |

### Table 4: Null Polarity Robustness $R_{\mathrm{div}} = \min_i|\mathrm{Re}\,\lambda_i| / |\mathrm{tr}\,J|$ & Raw $\det(J)$ Flip Fraction

| Setting | `X_real` count | med $R_{\mathrm{div}}$ | frac($>1.5$) | med $|\nabla\cdot\mathbf{B}|/\|J\|_F$ | `flip_AB` | `O_spiral` count | med $R_{\mathrm{div}}$ | frac($>1.5$) | med $|\nabla\cdot\mathbf{B}|/\|J\|_F$ | `flip_AB` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $\sigma = 0.0$ | 222 | 1.37 | 0.46 | 0.0068 | 0.09 | 269 | 0.90 | 0.33 | 0.0057 | 0.08 |
| $\sigma = 0.0$ (`cln`) | 225 | 0.76 | 0.34 | 0.0087 | 0.08 | 268 | 0.66 | 0.27 | 0.0075 | 0.10 |
| $\sigma = 0.5\Delta x$ | 200 | 1.42 | 0.48 | 0.0058 | 0.10 | 242 | 1.02 | 0.31 | 0.0054 | 0.07 |
| $\sigma = 1.0\Delta x$ | 176 | 1.31 | 0.47 | 0.0047 | 0.03 | 201 | 0.96 | 0.36 | 0.0044 | 0.04 |

*(Note: global 1-step $h$-Laplacian SOR cuts global median $|\nabla\cdot\mathbf{B}|/\sum|\partial_i B_i|$ by $\sim 3\times$ [`0.013 → 0.0046`], whereas inside sub-grid-sharp current sheets right at nulls, trilinear-cube $|\mathrm{tr}\,J|/\|J\|_F$ remains `~0.008` and `flip_AB` stays `8–10%` overall — reaching `2/6` at `t=1074`, `4/7` at `1076`, and `2/4` at `1078` in Event A.)*

### Figures (in `submission/PC-004825/`)
- `fig_eventA_mp_maps.png`: $B_x$ on the $B_z = 0$ magnetopause surface at `t = 1052, 1055, 1056, 1058, 1062, 1068, 1076, 1078 s` (updated with fixed `topo3d.py` recovering all nulls in thin sheets).
- `fig_eventA_timeline.png`, `fig_eventB_timeline.png`, `fig_eventC_timeline.png`: 4-panel stacked timelines showing $\Phi_{\mathrm{pol}}$ & $V_{\mathrm{FR}>2}$; $V_{X,N}$ vs **both** signed $\sum|\int E_\parallel\,ds|$ and upper bound $\sum\int |E_\parallel|\,ds$; total/`X_real`/`O_spiral in FR` nulls; and macro-separators across $\sigma = 0, 0.5, 1.0\,\Delta x$.

---

## 4. Weakest Step & What Remains Open

- **Weakest step:** **Sensitivity of `O_spiral` null creation/polarity and long-range separators to the ~1% numerical `∇·B` residual** in `vg_b_vol`. Removing `∇·B` via masked SOR eliminates the marginal `t = 1056 s` `O_spiral` pair (and `1057 s` in a deeper `divB → 0.0023` pass), strengthening Event A's lag between onset and null creation; meanwhile raw `det(J)` vs trace-free `J_df` flips A/B polarity on `8–10%` of nulls overall (up to `4/7` at `1076 s`), and `2D` $\psi(z)$ neglects $\partial B_y/\partial y$ at flanks.
- **Still open:**
  1. Nonzero-IMF-$B_y$ and nonzero-dipole-tilt global simulations (interlaced double-flux-tube FTEs around a global tilted separator);
  2. Higher spatial resolution ($\Delta x \ll 1000\;\mathrm{km}$ / electron kinetics) and the very first FTE at $t < 501\;\mathrm{s}$;
  3. Exact divergence-free staggered (`fsgrid`) face-field separator reconstruction eliminating the residual `∇·B` uncertainty.

---

## 5. Closest Prior Result & Prior-Work Searches

- Horaites et al. (2026), arXiv:2602.02330 (*JGR: Space Physics*): analyzes `FHA`, identifies 3D nulls segmenting FTEs into opposite-helicity flux ropes at `t = 1165 s`, without tracing null/separator birth timing.
- Pfau-Kempf et al. (2025), *Ann. Geophys.* 43, 469–488: tracks FTE flux ropes globally in `FHA` without locating nulls or separators.
- Mao et al. (2026), *Plasma Phys. Control. Fusion*, `10.1088/1361-6587/ae81e5`: shows in lab-MHD (SPERF–TREX) that a secondary island converts an X-line into a null pair + separator — consistent with Event A's post-growth internal cluster/separator formation (`1070–1076 s`).
- Search log: `.tmp/triage-turb.md` (23 `search_web` queries + arXiv + OpenAlex + Fairdata Metax v3 + CSC Allas Swift).

---

## 6. Exact Reproduction Commands

```bash
# 1. Fetch dayside-cropped plasma snapshots from CSC Allas (CC BY 4.0, 96 files / 2.6 GB cached in .tmp/pc004825/snaps/)
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python3 submission/PC-004825/fetch_fha.py --out .tmp/pc004825/snaps --plasma --workers 4 \
  --indices $(seq 1046 2 1078) $(seq 1049 2 1069) $(seq 1092 2 1142) $(seq 1115 2 1135) $(seq 1180 2 1212)

# 2. Reproduce Table 2 (strict [1.0, 4.0] box, raw + SOR divB-cleaned, ~4.5 min on 2 cores)
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
  python3 submission/PC-004825/make_eventA_birth_table.py

# 3. Reproduce the 14-config robustness matrix (~40 min on 2 cores), summary_matrix.json, and all 4 PNGs
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
  python3 .tmp/pc004825/run_event_matrix.py
cp .tmp/pc004825/results/*.json submission/PC-004825/results/
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python3 submission/PC-004825/summarize_pc004825.py
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python3 submission/PC-004825/make_mp_maps.py
```
