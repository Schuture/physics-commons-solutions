# PC-015722: Quantitative Test of Interaction-Induced Hyperfine Mixing for the 0.39 ms Ultracold ⁸⁷Rb–⁴⁰K⁸⁷Rb Complex Lifetime

## Verdict & Scope

- **Answer (negative):** **No.** For the experimental entrance channel of Nichols et al. (*Phys. Rev. X* **12**, 011049 (2022), `arXiv:2105.14960`) — `⁸⁷Rb |F_a=1, m_{F_a}=1⟩ + ⁴⁰K⁸⁷Rb |X¹Σ⁺, v=0, N=0, m_I(K)=-4, m_I(Rb)=+1/2⟩` at `T = 480 nK`, `B = 30 G`, `E = 17 V/cm` (extrapolated to light-free `1064 nm` trap intensity) — interaction-induced hyperfine couplings, **alone or together with complete breaking of mechanical rotational angular-momentum (`J_r`) conservation**, **cannot** account for the measured **`τ_c = 0.39(6) ms`** complex lifetime within statistical/RRKM, multi-block random-matrix (RMT), or sparse-regime multichannel quantum-defect (MQDT) theory.
- **Exact scope:** Applies to the `⁸⁷Rb + ⁴⁰K⁸⁷Rb` ground-hyperfine-atom collision complex under statistical/RMT + MQDT dynamics calibrated on a 3D diatomics-in-molecules (DIM) PES, all-electron PySCF `UKS/PBE0` (`x2c-svpall`/`x2c-tzvpall`) Fermi-contact spin densities, and published full-dimensional quantum/ab initio constants. Does **not** perform full-dimensional 3-atom nonadiabatic coupled-channel scattering with all six angular momenta (which without spins required ~3 months on 272 A100 GPUs in Kendrick et al. 2026). Does **not** exclude non-statistical mechanisms such as weakly coupled long-range near-threshold states (`Croft, Kendrick & Hutson 2026`, `arXiv:2604.27623`), quantum scars, or correlated many-body dynamics.

---

## Executive Summary Table (Nichols et al. 2022 Entrance Channel)

Exact baseline: `τ₀ = 2.80–3.62 ns` per parity & `⁸⁷Rb` exchange-symmetry sector (Kendrick et al. 2026 exact 3D quantum CC: `2.80 ns` adiabatic, `3.38 ns` 2×2 diabatic; Frye & Hutson 2021: `3.62 ns` with `g_ABC=1`; our 3D DIM QC: `2.50 ns`, trajectory escape: `2.31–2.66 ns`). `QDT` open-channel count at `B = 30 G` is **`N_o^eff = 1.0000`**.

| Hypothesis | Mechanism | Multiplicity vs `ρ₀` (`w_sym=0.625, w_anti=0.375`) | `τ_RRKM` (`τ₀ = 2.80 ns`) | `τ_RRKM` (`τ₀ = 3.38 ns`) | `τ_RRKM` (`τ₀ = 11 ns`*) | Ratio to `390 μs` (`τ₀ = 3.38 ns`) | Dynamically reachable? |
|---|---|---:|---:|---:|---:|---:|---|
| **H0** | Spin spectator, `J_r = 0` | `1.00×` | `0.0028 μs` | `0.0034 μs` | `0.011 μs` | `115,000×` short | — |
| **H1a** | `⁸⁷Rb` Fermi-contact only (`m_{I_K}=-4` frozen, `J_r=0`) | `~2.63×` (`3` sym, `2` anti) | `0.0074 μs` | `0.0089 μs` | `0.029 μs` | `44,000×` short | **Partial** (`Ω_FC_Rb = 0.19–0.36` at `τ₀`; mixes `F` blocks `η=0.95` once coupled) |
| **H1** | Full FC mixing (incl. `⁴⁰K`, `J_r = 0`, `M_F = -5/2`) | `14.75×` (`17` sym, `11` anti) | `0.0413 μs` | `0.0499 μs` | `0.162 μs` | **`7,820×` short** | **No** (`⁴⁰K` frozen: `Ω_FC_K = 0.032` at `13.5 ns`, `η = 0.29`, `IPR = 1.30/120`) |
| **H2** | Spin + weak `J_r ∈ {0,2}`, `J` conserved | `35.84×` | `0.100 μs` | `0.121 μs` | `0.394 μs` | **`3,220×` short** | **No** (`Ω_SR ≤ 0.001`, `Ω_dip = 0.0021`, `Ω_NEQ = 1.7×10⁻⁴` at `τ₀`) |
| **H3** | All `288` spin states + all `J_r`, `J` conserved (`P(J)`) | `585.6×` (max sector `1261×`) | `1.64 μs` | `1.98 μs` (max `4.26 μs`) | `6.44 μs` | **`197×` short** (max `92×`) | **No** (needs `λ_SR ≳ 100` even at `2.0 μs`) |
| **H4** | H3 + `B`-field mixes all `J ∈ [5/2, 15/2]` (`M_J=-5/2`) | `5,056×` (`5948.5` sym) | `14.2 μs` | `17.1 μs` (sym `20.1 μs`) | `55.6 μs` | **`22.8×` short** (`7.0×` at `11 ns`) | **No** (no Table S1 change `30→300 G`) |
| **H5** | External DC `E`-field mixes `J` up to `J_max` (parity broken) | `(J_max+1)² × 153`† | needs `J_max ≈ 29.2` | needs `J_max ≈ 26.5` | needs `J_max ≈ 14.2` | `1.00×` | **No** (`E_crit = 26.9 kV/cm` at `τ₀`; no change `17→343 V/cm` in Table S1) |

\* Sensitivity column using the `11 ns` value cited in Nichols et al. (2022) (Christianen et al. 2019b / Karman private comm. 2020). Note: Mayle et al. (2012)'s `237.6 ns` (`~270 ns` quoted in Nichols) is diagnosed in Sec. 1 as a `~90×` spurious `(2n+1)` overcount.  
† Using `∑_{J=5/2}^{J_max} (2J+1) × (0.625×180 + 0.375×108) = (J_max+1)² × 153` (parity broken by `E`; exact formula in `step1_state_counting_and_baselines.py` accounts for missing `J=1/2, 3/2`).

---

## 1. Reconciliation of Published Spin-Free Baseline Lifetimes (`τ₀`)

Prior papers cite seemingly incompatible spin-free lifetimes for `⁸⁷Rb + ⁴⁰K⁸⁷Rb`: `270 ns` (Nichols 2022, citing Mayle 2012), `237 ns` (Kendrick 2026, citing Mayle 2012), `11 ns` (Nichols 2022, citing Karman 2020 / Christianen 2019b), `3.62 ns` (Frye & Hutson 2021 Table 1), and `2.80–3.38 ns` (Kendrick et al. 2026 Table 2). Script `step1_state_counting_and_baselines.py` reconciles every single one:

### 1.1 Diagnosis of the `~90×` Spurious `(2n+1)` Factor in Mayle, Ruzic & Bohn (2012)

In `arXiv:1203.6868` (PRA **85**, 062712), Table 2 reports `ρ_rv = 4.95 mK⁻¹` for `Rb+KRb` (`D_e = 1684 cm⁻¹`, `C₆ = 8798 a.u.`), giving `τ_rv = h ρ_rv / k_B = 237.6 ns` (`2.4×10⁻⁷ s` in Table 3; `+10%` triplet states mentioned in Sec. II.3 yields `261 ns`, near the `270 ns` cited in Nichols 2022). Reproducing Mayle's exact 1D Lennard-Jones sinc-DVR bound-state sum (`L = n`, `v ≤ 25`, `n ≤ 100`, window `±5 K`):

| `v_max` \ `n_max` | `10` | `20` | `40` | `60` | `80` | `100` |
|---|---:|---:|---:|---:|---:|---:|
| **True coupled `J=0`** (`mK⁻¹`), `v_max=0` | `0.0096` | `0.0133` | `0.0157` | `0.0172` | `0.0180` | `0.0185` |
| **True coupled `J=0`** (`mK⁻¹`), `v_max=25` | `0.0137` | `0.0212` | `0.0313` | `0.0418` | `0.0496` | **`0.0554`** (`2.66 ns`) |
| **Uncoupled `M_L+m_n=0` with `(2n+1)`**, `v_max=0` | **`0.11`** | **`0.22`** | **`0.36`** | **`0.51`** | **`0.62`** | **`0.71`** |
| *Mayle (2012) Table 1*, `v_max=0` | *0.12* | *0.23* | *0.38* | *0.53* | *0.66* | *0.79* |
| **Uncoupled `M_L+m_n=0` with `(2n+1)`**, `v_max=25` | `0.15` | `0.38` | `0.98` | `2.06` | `3.16` | **`4.21`** |
| *Mayle (2012) Table 1*, `v_max=25` | *0.20* | *0.49* | *1.29* | *2.34* | *3.59* | ***4.94*** |

Table 1 of Mayle (2012) explicitly states *"for `J=0`, `M_L+m_n=0`"*. In a coupled `J=0` basis there is **1** state per `(v, n, α)`, NOT `2n+1`. Including the uncoupled `(2n+1)` degeneracy (which mixes `J = 0, …, 2n`) inflates `ρ_rv` by `12×` at `n_max=10` and `76–89×` at `n_max=100`, creating the entire `238 ns` (`270 ns`) discrepancy! (The residual ~13% difference between `4.21` and `4.94` reflects our Dunham `KRb` curve vs Mayle's spectroscopic RKR/Morse curve; `0.0%` of counted channels had `E_{v,n} > D_e`.) Once corrected, **Mayle's own model gives `55.4 K⁻¹` (`2.66 ns`)**, matching all modern 3D calculations.

### 1.2 Agreement of All True 3D `J=0` Baselines

| Source / Method | `k_B ρ₀` (`K⁻¹`) | `τ₀ = 2πħ ρ₀` (ns) | Exchange / Parity Convention |
|---|---:|---:|---|
| Mayle (2012) Table 1 corrected (`−(2n+1)`) | `55.4` | `2.66` | `J=0`, `g_ABC=1`, 1D LJ |
| Our 3D QC LJ (`D_e=1902 cm⁻¹`, `C₆=7696 a.u.`, grid `180×60` / `260×90`) | `74.48` / `74.48` | `3.574` / `3.575` | `g_ABC=1` (matches Frye & Hutson!) |
| Our 3D QC LJ (`D_e=1902 cm⁻¹`, `g_ABC=2`) | `37.24` | `1.787` | Single `Rb₂` exchange sym |
| Frye & Hutson (2021) `2109.07435` Table 1 | `75.5` | `3.62` | `g_ABC=1`, single parity, `N=0` |
| Our 3D DIM QC (`R_S=20 a₀`, `D_e=1704 cm⁻¹` / `1904 cm⁻¹`) | `52.00` / `54.98` | `2.50` / `2.64` | Single `Rb₂` exchange sym (`g_ABC=2`) |
| Our 3D DIM Trajectory Escape (`R_S=18, 20 a₀`, `dt=0.25 fs`) | — | `2.31`, `2.66` | Single `Rb₂` exchange sym |
| **Kendrick et al. (2026) `OSTI 3029235` Table 2 (adiabatic `J=0`)** | `58.3` even / `59.3` odd | **`2.80`** (`5.64` both) | Exact 3D APH quantum CC |
| **Kendrick et al. (2026) `OSTI 3029235` Table 2 (2×2 diabatic `J=0`)** | `~70.5` even / `~71.4` odd | **`3.38`** (`6.81` both) | Exact 3D 2-state diabatic CC |
| Christianen/Karman quote in Nichols (2022) | `229` | `11.0` | ~3× above `3.38 ns` (carried as upper sensitivity) |

---

## 2. Exact 288-State Symmetry-Adapted Counting, Open Channels & QDT

In `step1_state_counting_and_baselines.py`, we construct the explicit `2×4×9×4 = 288`-dimensional uncoupled spin space `|m_S, m_{I_a}, m_{I_1}, m_{I_2}⟩` (`S=1/2`, `I_a=I_2=3/2` for identical bosonic `⁸⁷Rb`, `I_1=4` for `⁴⁰K`) and the exact nuclear permutation operator `P_{a2}` (`m_{I_a} ↔ m_{I_2}`):

- **`P_{a2} = +1` (symmetric `Rb₂` nuclear spin, 10 of 16):** **`180` states**; `n_F^sym(F=0.5..7.5) = [1, 2, 3, 4, 4, 3, 2, 1]`.
- **`P_{a2} = -1` (antisymmetric `Rb₂` nuclear spin, 6 of 16):** **`108` states**; `n_F^anti(F=0.5..7.5) = [0, 1, 2, 3, 3, 2, 1, 0]`.
- Since `H_total` (including `H_FC`, `H_SR`, `H_dip`, `H_NEQ`, Zeeman, and Stark) is strictly symmetric under exchanging the two identical `⁸⁷Rb` nuclei, the `sym` and `antisym` manifolds **never mix** — each entrance channel evolves as an incoherent/independent sum over two symmetry sectors!
- **Nichols (2022) entrance `|F_a=1, m_{F_a}=1; m_{I_1}=-4, m_{I_2}=+1/2; J_r=0⟩`** (`M_J = -5/2`, parity `+1`):
  - Exact weights: **`w_sym = 0.625`**, **`w_anti = 0.375`**.
  - Exact `P(J)` for `J = [5/2, 7/2, 9/2, 11/2, 13/2]`: `[0.4667, 0.3394, 0.1515, 0.0382, 0.0042]` (`J=15/2` has `P=0` since `F_a=1` caps `F≤6.5`).
  - `H1` (`J_r=0` FC only): `17` (`sym`), `11` (`antisym`), weighted **`14.75`** (`28` without exchange sym).
  - `Rb`-only FC (`m_{I_K}=-4` frozen, `m_S+m_{I_a}+m_{I_2}=+3/2`): **`5`** states total (**`3` sym, `2` antisym**).
  - `H3` (all `288` spins + all `J_r`, parity `+1` weight `1` for `J_r=0` and `(2J_r+1)/2` for `J_r>0`, conserving `J`): `J=2.5..7.5` gives `sym = [541.5, 722.0, 902.0, 1081.5, 1261.0, 1440.5]`, `anti = [325.0, 433.5, 541.5, 649.0, 756.5, 864.0]`; `P(J)`-weighted **`585.58×`** (max populated sector `J=6.5, sym`: **`1261.0×`**, `P=0.00367`).
  - `H4` (`B` mixes all `J ∈ [5/2, 15/2]` at fixed `M_J=-5/2`, parity `+1`): `sym = 5948.5×`, `anti = 3569.5×`, weighted **`5056.38×`**.

### Exact Open Channels `N_o^eff(B)` with QDT Centrifugal Transmission

Diagonalizing `H_mol(⁴⁰K⁸⁷Rb, N=0)` (`c₄ = -2030.4 Hz`, `g_K = -0.324`, `g_{Rb} = 1.834`, `σ_K = 1321 ppm`, `σ_{Rb} = 3469 ppm`; Aldegunde et al. 2008 Table 5) and Breit-Rabi `H_at(⁸⁷Rb)` (`A_hf = 3417.3413 MHz`), and solving the exact radial `-C₆/R⁶ + L(L+1)/(2μR²)` Schrödinger equation (`C₆ = 7696 a.u.`, Kotochigova 2010 Table 1; `E_β = 44.143 μK`, `β = 195.04 a₀`, `ā = 93.23 a₀ = 49.33 Å`, `k₂^univ = 7.633×10⁻¹¹ cm³/s`):

- **QDT validation (`L=0, E=480 nK`):** numerical `C⁻² = 0.049721` vs exact Gribakin-Flambaum `ā k = 0.049843` (**ratio `0.9975`**).
- **`B = 0 G`:** `N_o(L=0) = 4`, `N_o(L>0 raw) = 38`, **`N_o^eff(QDT) = 4.0000`**.
- **`B = 30 G`:** `N_o(L=0) = 1`, `N_o(L>0 raw) = 10` (highest: `KRb(-4,3/2)+Rb|1,1⟩`, `ΔE = 43.51 kHz = 2.09 μK`, `L_min = 2`, `C⁻² = 1.872×10⁻⁶`, `T_exit = 7.49×10⁻⁶`), **`N_o^eff(QDT) = 1.0000`**.
- **`B = 300 G`:** `N_o(L=0) = 1`, `N_o(L>0 raw) = 6` (highest: `ΔE = 419.8 kHz = 20.15 μK`, `L_min = 2`, `T_exit = 1.93×10⁻³`), **`N_o^eff(QDT) = 1.0032`**.
- **`B = 542 G`:** `N_o(L=0) = 1`, `N_o(L>0 raw) = 6`, **`N_o^eff(QDT) = 1.0085`**.

Thus `L ≥ 2` spin-exchange exit channels are strongly suppressed by the `L=2` centrifugal barrier at `B = 30–542 G`, leaving `N_o^eff ≈ 1` (confirming we do not artificially shorten `τ_RRKM` by dividing by raw `N_o = 11`).

---

## 3. 3D Classical DIM Trajectories & All-Electron PySCF Hyperfine Calibration

### 3.1 DIM PES, Stationary Points & Convergence Table

Using the exact 2×2 DIM formalism (Man, Groenenboom & Karman, PRL **129**, 243401 (2022), `arXiv:2203.13598` Sec. VIII) with spectroscopic Morse parameters (`Rb₂ X`: `D_e=3993.5 cm⁻¹`, `ZPE=28.1`, `r_e=4.21 Å`; `Rb₂ a`: `250, 6.8, 6.06`; `KRb X`: `4217.8, 37.8, 4.068`; `KRb a`: `249, 9.0, 5.90`) integrated by 4th-order symplectic PEFRL with analytic Hellmann-Feynman forces (`step2_krb2_trajectories.cpp`):

- Reaction endothermicity `Rb + KRb → K + Rb₂`: **`214.6 cm⁻¹`** (Nichols 2022: `214 cm⁻¹`).
- `C_{2v}` global minimum: **`-1703.8 cm⁻¹`** at `r_Rb2 = 11.45 a₀, r_KRb = 8.15 a₀` (cf. Kendrick 2026 MRCI Table 1: `-1901.9 cm⁻¹` at `10.43, 8.043 a₀`).
- `C_{2v}` conical-intersection seam minimum: **`-807.0 cm⁻¹`** at `r_Rb2 = 8.85 a₀, r_KRb = 8.75 a₀` (cf. Kendrick 2026: `-1356.6 cm⁻¹` at `8.736, 8.374 a₀`).

| Run | `n_traj` | `dt` (fs) | `de_scale` | `V_min` (`cm⁻¹`) | `τ_RRKM^QC` (ns) | `τ_stick(16/18/20 a₀)` (ns) | `⟨p_K⟩` | `⟨p_Rb⟩` | `⟨(p₁−p₂)²⟩` | `⟨d²⟩` (`a.u.²`) | `CI frac` | `max|dE|` (`cm⁻¹`) | `max|J|` (`ħ`) |
|---|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|
| `traj_main` | 400 | 0.25 | 1.000 | `-1703.8` | `2.496` | `1.72 / 2.31 / 2.66` | `0.2951` | `0.3525` | `0.7442` | `0.0492` | `3.7×10⁻⁵` | `0.78` | `7.3×10⁻¹¹` |
| `traj_dt0125` | 200 | 0.125 | 1.000 | `-1703.8` | `2.496` | `1.49 / 2.18 / 2.30` | `0.2998` | `0.3501` | `0.7446` | `0.0492` | `3.8×10⁻⁵` | `0.50` | `6.9×10⁻¹¹` |
| `traj_de1902` | 250 | 0.25 | 1.116 | `-1903.7` | `2.639` | `1.85 / 2.15 / 3.04` | `0.3002` | `0.3499` | `0.7385` | `0.0489` | `3.6×10⁻⁵` | `1.30` | `7.0×10⁻¹¹` |

Notice the complete invariance across `2×` smaller `dt` and `+11.6%` deeper well (`-1903.7 cm⁻¹`), and the exact agreement between `τ_stick(18–20 a₀) = 2.15–3.04 ns`, `τ_RRKM^QC = 2.50–2.64 ns`, and Kendrick et al. (2026)'s exact 3D quantum CC `2.80 ns`! (The residual `0.5–1.3 cm⁻¹` worst-case `max|dE|` occurs when a trajectory passes through the sharp adiabatic CI cusp; `0.03–0.07%` of the well depth, with `|J|` conserved to `<10⁻¹⁰ ħ`. *Metadata note:* `traj_main_meta.json` was generated just prior to a 1-line `printf` unit fix for `kB_rho0_QC_Kinv`, so that single field displays `5.18×10¹²` instead of `51.998`; the fix is in `step2_krb2_trajectories.cpp` and verified in `traj_dt0125_meta.json` (`51.998`) and `traj_de1902_meta.json` (`54.981`), while `tau_RRKM_QC_ns = 2.496` and all ACF/sample outputs are identical.)

### 3.2 All-Electron PySCF Calibration of Fermi-Contact Spin Populations

Script `step2b_pyscf_hyperfine_calib.py` evaluates `UKS/PBE0` density-fitted Fermi-contact densities on 16 `KRb₂` geometries (`x2c-svpall`) plus 2 basis-convergence checks (`x2c-tzvpall`), all 18 converged. Normalizing `p_eff = A_FC(KRb₂) / A_FC(free atom)` in the same basis cancels the missing X2C picture-change transform on `δ(r)` and DFT core spin-polarization (raw free-atom values: `x2c-tzvpall` `⁴⁰K = -322.1 MHz` vs exp `-285.7 MHz`, `UHF = -268.3 MHz`; `⁸⁷Rb = 6639.1 MHz` vs exp `3417.3 MHz` because the relativistic `x2c` basis contracts Rb core `s` shells without the X2C operator transform).

Selected benchmark comparisons (`A_scaled = p_eff × A_FC^exp`):

| Geometry | `A_scaled (Rb₁, Rb₂, K)` (MHz) | `p_DFT (Rb₁, Rb₂, K)` | `p_DIM (Rb₁, Rb₂, K)` | `d_DFT` (D)* |
|---|---|---|---|---:|
| `C2v_min_OSTI` (`x2c-svpall`) | `[1632, 1632, +16.5]` | `[0.478, 0.478, -0.058]` | `[0.667, 0.667, -0.333]` | `1.071` |
| `C2v_min_OSTI` (`x2c-tzvpall`) | `[1592, 1592, +15.9]` | `[0.466, 0.466, -0.056]` | `[0.667, 0.667, -0.333]` | `1.147` |
| `LinK_R12` (`x2c-svpall`) | `[2082, 2384, +60.0]` | `[0.609, 0.698, -0.210]` | `[0.483, 0.821, -0.304]` | `0.409` |
| `LinK_R12` (`x2c-tzvpall`) | `[2024, 2351, +55.7]` | `[0.592, 0.688, -0.195]` | `[0.483, 0.821, -0.304]` | `0.407` |
| `LinRb_R10` (`x2c-svpall`) | `[2213, -770, -180.0]` | `[0.648, -0.225, +0.630]` | `[0.649, -0.333, +0.684]` | `1.131` |
| `LinRb_R12` (`x2c-svpall`) | `[2616, -817, -130.1]` | `[0.766, -0.239, +0.455]` | `[0.904, -0.251, +0.347]` | `2.244` |
| `LinRb_R24` (`x2c-svpall`) | `[3421, +0.7, +0.1]` | `[1.001, 0.000, 0.000]` | `[1.000, -0.003, +0.003]` | `1.382` |
| `CI_C2v_OSTI` (`x2c-svpall`) | `[345, 345, -146.9]` | `[0.101, 0.101, +0.514]` | `[0.667, 0.667, -0.333]`† | `1.891` |

\* Note PBE0 overestimates the `KRb` monomer dipole (`1.134 D` vs exp `0.566 D`, factor `2.00×`). We therefore test a `2.5×`–`3×` dipole sensitivity for Stark `J`-breaking in Secs. 5–6.  
† At `CI_C2v_OSTI`, DFT landed on the nearly degenerate `²A₁` sheet of the CI (`p_K > 0.5`) while DIM landed on `²B₂` (`p_K < 0`), directly confirming the CI proximity.

- **Basis convergence (`x2c-svpall → x2c-tzvpall`):** `p_eff` changes by **`≤ 2.8%`** (`0.478 → 0.466` and `0.609 → 0.592`).
- **Global RMS calibration factor (`DFT / DIM_VB`) across all 16 converged geometries:** **`cal_Rb = 0.869`**, **`cal_K = 1.018`**, confirming the 2×2 DIM valence-bond model captures Jachymski et al. (2022)'s `>1 GHz` Rb shifts and hundreds-of-MHz K shifts quantitatively.

### 3.3 Feingold-Peres Spectral Densities & Window-Cutoff Convergence

From `traj_main_acf.csv` (`3.86×10⁶` samples, Hann-windowed cosine transform in `step3_multiblock_rmt_mqdt.py`):

| `t_cut` (ps) | `S_{p_K}(0)` (fs) | `S_{p_Rb}(0)` (fs) | `S_{p_diff}(0)` (fs) | `S_d(0)` (`a.u.² ps`) | `S_{Y2,KRb}(0)` (fs) | `S_{Y2,Rb2}(0)` (fs) |
|---:|---:|---:|---:|---:|---:|---:|
| `8.0` | `53.1` | `74.5` | `250.0` | `0.0072` | `41.4` | `63.5` |
| `15.0` | `63.8` | `89.7` | `308.0` | `0.0072` | `65.2` | `91.6` |
| **`25.0`** (primary) | **`73.0`** | **`98.9`** | **`349.1`** | **`0.0075`** (`0.0482 D² ps`) | **`99.2`** | **`127.3`** |
| `35.0` | `79.7` | `102.3` | `370.5` | `0.0077` | `133.0` | `161.6` |

Notice `S_{p_K}, S_{p_Rb}, S_{p_diff}, S_d` are well converged between `15` and `35 ps` (`±10%`; `τ_ACF ≈ 1.2–1.3 ps`), and `S_{p_diff}(6.835 GHz) = 342.7 fs` (`98.2%` of `S(0)` — broadband fluctuation relative to `6.835 GHz`). `S_{Y2}` drifts gently upward (`65 → 133 fs`) due to slow `J=0` lobe tumbling; even a `10×` larger `S_{Y2}` keeps `Ω_NEQ < 0.001`!

---

## 4. Validation Against Liu et al. (2025) (`arXiv:2407.08891`)

For `⁸⁷Rb |2,2⟩ + ⁴⁰K⁸⁷Rb |0,0,-4,1/2⟩` (`M_F = -3/2`, exact `33`-state spin subspace, `B = 30 G`, `τ_c = 0.54(10) ns`), exact unitary time propagation `iħ d|ψ⟩/dt = H_FC(t) |ψ⟩` over the 40 saved trajectories (mean duration `269 ps`, half of `0.54 ns` because of short-range escape) gives:
- **`P(|2,2⟩) = 0.721`**, **`P(|2,1⟩) = 0.165`**, **`P(|1,1⟩) = 0.108`**, **`P(|1,0⟩) = 0.0013`**, **`P(|1,-1⟩) = 0.0000`**.
- Fermi's Golden Rule rate at `6.835 GHz` (exact matrix element): `Γ_Rb = 9.39×10⁷ s⁻¹`, `Γ_K = 1.99×10⁶ s⁻¹` → `P_flip(0.54 ns) = 0.0505` (with coherent multi-bounce enhancement raising `|1,1⟩` to `~0.11` in `0.27 ns`, scaling to `~0.20–0.40` over `0.54 ns`, vs Liu et al.'s back-of-the-envelope estimate `0.53`–`1`).
- Consistent with Liu et al. (2025): `|1,0⟩` double-flips are strongly suppressed (`0.13%`), while exothermic `|2,2⟩ → |1,1⟩` imparts `6.835 GHz` kinetic energy allowing products to escape the dark mask (unlike near-degenerate `|2,2⟩ → |2,1⟩`). This validates the magnitude of our PySCF-calibrated `A_m^{FC}(t)` spectral densities.

---

## 5. Dynamical Mixing Thresholds & Multi-Block GOE RMT

Using our calibrated spectral densities (`t_cut = 25 ps`, `cal_Rb = 0.869`, `cal_K = 1.018`), the dimensionless Feingold-Peres mixing parameters `Ω` (threshold `Ω ≈ 1`) are:

| `τ` regime | `Ω_FC(Rb)` | `Ω_FC(Rb_diff)` | `Ω_FC(K)` | `Ω_SR` (CI proxy, upper*) | `Ω_dip` (`10 MHz`) | `Ω_NEQ(Rb)` | `Ω_NEQ(K)` | `E_crit` Stark (`DIM` / `2.5×d`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Spin-free `3.38 ns` | `0.192` | `0.362` | **`0.016`** | **`0.001`** | `0.0021` | `0.00017` | `0.00003` | `26,888` / `10,755 V/cm` |
| `H1` (`50 ns`) | `0.738` | `1.39` | **`0.062`** | `0.004` | `0.0082` | `0.00065` | `0.00013` | `6,989` / `2,796 V/cm` |
| `H3` (`2.0 μs`) | `4.68` | `8.80` | `0.394` | **`0.015`** | `0.052` | `0.0041` | `0.00080` | `1,105` / `442 V/cm` |
| `H4` (`17 μs`) | `13.6` | `25.6` | `1.15` | `0.042` | `0.151` | `0.012` | `0.0023` | `379` / `152 V/cm` |
| Exp. `390 μs` | `65.4` | `122.8` | `5.50` | `0.20` | `0.72` | `0.057` | `0.011` | `79` / `32 V/cm` |

\* Spin-rotation proxy models the CI spike of Liu et al. (2025) Fig. 4b (`ε₀(gap) = 10 + 1000/(1+(gap/150 cm⁻¹)²) MHz`, assuming anisotropic tensor magnitude equals isotropic scalar as a generous upper bound). Even if the true MRCI surface visits the CI `100×` more often (`CI_frac = 4×10⁻³` instead of `4×10⁻⁵`), `Ω_SR` rises only `10×` to `0.01` at `3.38 ns` and `0.15` at `2.0 μs` — still `< 1`.

### Multi-Block GOE RMT Convergence (`N_per_state = 16` vs `24`, `30` realizations each)

| Test (blocks, `tot_dim` at `N=24`) | `η` (`N=16`) | `η` (`N=24`) | `IPR N_eff` (`N=24`) | `τ_med / τ_unc` (`N=16 / N=24`) | Verdict |
|---|---:|---:|---:|---:|---|
| `FC_mixing_Jr0` (`[4,4,4,3,2]`, `408`) | `0.905±0.156` | `0.946±0.098` | `21.0 / 408` | `4.16 / 3.75` (of `4.25` max) | `Rb` FC **scrambles** `F`-blocks (`J_r=0`) |
| `K_only_after_Rb` (`[1,1,1,1,1]`, `120`, `τ=13.5 ns`) | `0.277±0.180` | `0.293±0.146` | `1.30 / 120` | `1.12 / 1.20` | **`⁴⁰K` does NOT mix** (`Ω_K = 0.0324`) |
| `J_r` sweep: `uncoupled` (`312`) | `0.22` | `0.16` | `1.00 / 312` | `1.00 / 1.00` | Poisson baseline |
| `J_r` sweep: `NEQ + dip` | `0.20` | `0.19` | `1.05 / 312` | `0.73 / 0.96` | `J_r` conserved |
| `J_r` sweep: `SR λ=1, E=0` | `0.23` | `0.19` | `1.05 / 312` | `0.73 / 1.07` | **`J_r` conserved** |
| `J_r` sweep: `SR λ=10, E=0` | `0.22` | `0.23` | `1.13 / 312` | `0.83 / 1.06` | `J_r` conserved |
| `J_r` sweep: **`SR λ=100, E=0`** | **`0.60`** | **`0.61`** | **`2.89 / 312`** | `1.00 / 1.91` | **Matches Liu 2025 Fig. S4 (`λ_SR ≥ 100`)!** |
| `J_r` sweep: `SR λ=1, E=17 V/cm` | `0.18` | `0.19` | `1.06 / 312` | `0.61 / 0.96` | No Stark mixing at `17 V/cm` |
| `J_r` sweep: `SR λ=1, E=343 V/cm` | `0.41` | `0.40` | `1.58 / 312` | `0.64 / 1.31` | Weak onset only (if `H1` already held!) |
| `J_r` sweep: `SR λ=1, E=343 V/cm (3×d)` | `0.74` | `0.73` | `3.86 / 312` | `1.54 / 2.47` | Would shift `τ` with `E` — **contradicts Table S1!** |

*(Note: `J_r` sweep starts at `τ_ref = 17 τ₀ = 57.5 ns`, already assuming full `H1` mixing — a generous upper bound. At `τ₀ = 3.38 ns`, `SR λ=100` corresponds to `Ω_SR = 0.1` and `E = 343 V/cm` to `Ω_Stark = 0.013`.)*

---

## 6. External-Field, Optical-Trap Leakage & Sparse-MQDT Loopholes

1. **1064 nm optical-trap leakage (`I_{H,leak} = 5.01 W/cm²`, Nichols SM Sec. III):** Even with a conservative `Δα = 500 a.u.` rank-2 polarizability anisotropy, `H_AC` is `~10² Hz`, giving `Ω_AC = 2.1×10⁻⁸` at `3.38 ns`, `6.3×10⁻⁷` at `3.0 μs`, and `7.1×10⁻⁶` at `390 μs` (and `4.5×10⁻⁵` even at `I = 31.7 W/cm²`, Table S1). Completely negligible.
2. **DC Stark bootstrap & Nichols Table S1:** At `τ₀ = 3.38 ns`, `E_crit = 26.9 kV/cm` (`10.8 kV/cm` at `2.5×` dipole), so `E = 17 V/cm` gives `Ω ≤ 0.0016` and cannot bootstrap `J`-breaking. Even if `H4` (`17 μs`) were already reached, increasing `E` from `17 → 343 V/cm` would push `Ω_Stark` from `0.04 → 0.90` (`2.26` at `2.5×d`), causing a pronounced lifetime jump — directly contradicted by Table S1 (`R = 0.018(2)` vs `0.018(2) μs⁻¹`).
3. **Sparse/intermediate MQDT (`600` realizations, `C₆ = 7696 a.u.`, `T = 480 nK`):** Extending Xu & Bohn (2026) `arXiv:2604.12063` to `H1`, `H3`, and `H4`:
   - `spin_free (3.38 ns)`: `d = 14,190 μK`, `med⟨Q⟩ = 0.2 ns`, `p90 = 5.4 ns`, **`P(>390 μs) = 0.0000`**.
   - `H1 (50 ns)`: `d = 960 μK`, `med⟨Q⟩ = 3.2 ns`, `p90 = 76.9 ns`, **`P(>390 μs) = 0.0000`**.
   - `H3 (1.98 μs)`: `d = 24.2 μK`, `med⟨Q⟩ = 138.7 ns`, `p90 = 3.13 μs`, **`P(>390 μs) = 0.0000`**.
   - `H4 (17.1 μs, x=1 / x=10)`: `d = 2.81 μK`, `med⟨Q⟩ = 8.34 / 11.17 μs`, `p90 = 41.9 / 38.5 μs`, `P(>390 μs) = 0.0017 / 0.0000`.
4. **Hierarchical dark-state resonance loophole (Xu & Bohn Sec. V):** Explaining `390 μs` via a single fine-tuned dark resonance requires `Γ_d/h = 1/(2π×390 μs) = 408 Hz = 19.6 nK`. While the single-field chance of hitting a dark state within `k_B T = 0.48 μK` is `2.0%` (`H3`) or `17%` (`H4`), tuning `B` from `30 → 300 G` (`270 G × 33.5 μK/G ≈ 9 mK`) sweeps across **`~3,200` spacings** in `H4` (`~370` in `H3`), contradicting Table S1 (`0.018(2)` vs `0.017(2) μs⁻¹`).

---

## 7. Testable Isotope & Hyperfine-State Signatures

Using exact spin dimensions, identical-nucleus exchange splits, and Frye & Hutson (2021) Eq. (8) mass scaling anchored to `τ₀ = 3.38 ns` (from `step1_state_counting_and_baselines.py`):

| Collision System (ground hyperfine unless noted) | Spin dim | `sym / anti` split | `τ₀` (ns) | `τ_H3^max` (`μs`, `J` cons.) | `τ_H4` (`μs`, `B`-mix) |
|---|---:|---|---:|---:|---:|
| `⁸⁷Rb + ⁴⁰K⁸⁷Rb` (Nichols, `\|-4, 1/2⟩`) | `288` | `180 / 108` (`w = 0.625 / 0.375`) | `3.38` | `3.89` (weighted `1.98`) | `16.06` (`17.09` incl. `J=15/2`) |
| `⁸⁷Rb + ⁴⁰K⁸⁷Rb` (ground, `\|-4, 3/2⟩`) | `288` | `180 / 108` (`w = 0.875 / 0.125`) | `3.38` | `3.89` (weighted `1.65`) | `17.04` |
| `⁸⁵Rb + ⁴⁰K⁸⁵Rb` (`I_Rb=5/2`) | `648` | `378 / 270` | `3.26` | `10.74` | `59.09` |
| `⁸⁷Rb + ³⁹K⁸⁷Rb` (`I_K=3/2`) | `128` | `80 / 48` | `3.26` | `1.17` | `2.13` |
| `⁸⁷Rb + ⁴¹K⁸⁷Rb` (`I_K=3/2`) | `128` | `80 / 48` | `3.51` | `1.21` | `2.20` |
| `⁸⁵Rb + ³⁹K⁸⁵Rb` | `288` | `168 / 120` | `3.15` | `3.52` | `6.57` |
| `⁴⁰K + ⁴⁰K⁸⁷Rb` (identical fermion `⁴⁰K`) | `648` | `360 / 288` | `2.17` | `7.63` | `43.60` |
| `³⁹K + ³⁹K⁸⁷Rb` (identical boson `³⁹K`) | `128` | `80 / 48` | `2.10` | `0.77` | `1.39` |

**Sharp experimental test:** If hyperfine mixing *were* responsible for `0.39 ms`, replacing `⁴⁰K → ³⁹K` (`⁸⁷Rb + ³⁹K⁸⁷Rb`) would shorten `τ_c` by **`3.3×–8×`** (`τ_H3^max: 3.89 → 1.17 μs`, `τ_H4: 17 → 2.1 μs`), replacing `⁸⁷Rb → ⁸⁵Rb` would lengthen it **`2.8×–3.7×`**, and `⁸⁷Rb |1,1⟩ + ⁴⁰K⁸⁷Rb |-4, 3/2⟩` vs `|-4, 1/2⟩` would show a bi-exponential `180/108 = 1.67×` decay with `w_sym` changing from `0.625 → 0.875`. Conversely, observing `~0.4 ms` independently of `I_K` and `I_Rb` decisively excludes hyperfine scrambling.

*(Minor note on `τ_H4` in the isotope table: `step1`'s helper used the average spin count `(n_sym+n_anti)/4` per sector; the exact `w_sym/w_anti`-weighted value for Nichols is `17.09 μs`, shown in the Executive Summary.)*

---

## 8. Weakest Steps, Open Alternatives & References

- **Weakest steps:**
  1. Classical 2×2 DIM PES (`V_min = -1704 cm⁻¹`, `CI_min = -807 cm⁻¹`) vs MRCI (`-1902 cm⁻¹`, `-1357 cm⁻¹`), and empirical CI-spike profile `ε₀(gap)` rather than ab initio `g`-tensor surface — mitigated by `de_scale = 1.116` sensitivity check (`-1904 cm⁻¹`), `λ_SR = 1..1000` sweep, and the hard `H3` upper bound (`1.64–2.12 μs`) which is **independent** of `ε₀` and `A_FC` dynamics.
  2. Absence of full-dimensional nonadiabatic quantum scattering with spins (e.g., geometric-phase + Majorana spin-flip interference near the CI) and omission of exact `K` exchange-symmetry `ρ_e`/`ρ_o` splitting (`58.3` vs `59.3 K⁻¹`, `<2%`).
  3. Raw nonrelativistic PySCF `δ(r)` operator lacks the X2C picture-change transformation (cancels in `p_eff = A_FC(KRb₂)/A_FC(atom)`), and PBE0 overestimates the `KRb` dipole `2×` (bracketed via `2.5×–3×` dipole sweeps).
  4. `S_{Y2}(0)` grows gently between `t_cut = 15 → 35 ps` (`65 → 133 fs`), inconsequential because `Ω_NEQ` and `Ω_dip` are `2–4` orders of magnitude below `1`.
  5. Note `step1` Table 7 `τ_H4` uses `(n_sym+n_anti)/4` vs exact `w_sym/w_anti` (`16.06` vs `17.09 μs` for Nichols), and `traj_main_meta.json` retains a pre-fix `printf` field for `kB_rho0_QC_Kinv` (fixed in source; `tau_RRKM_QC_ns=2.496` and all ACF/sample files unaffected).
- **Still open:** What *actually* produces `τ_c = 0.39(6) ms` in Nichols et al. (2022)? Leading candidates outside the hyperfine-mixing hypothesis are (i) long-range near-threshold bound states weakly coupled to the short-range chaotic bath (`Croft, Kendrick & Hutson 2026`, `arXiv:2604.27623`), (ii) quantum scars / non-ergodic phase-space trapping, or (iii) unmodeled light-assisted / correlated many-body dynamics.

### References Opened & Verified
1. Nichols et al., *Phys. Rev. X* **12**, 011049 (2022) — `https://arxiv.org/abs/2105.14960`
2. Jachymski, Gronowski & Tomza, *Phys. Rev. A* **106**, L041301 (2022) — `https://arxiv.org/abs/2110.07501`
3. Liu et al., *Nature Chem.* **17**, 688 (2025) — `https://arxiv.org/abs/2407.08891`
4. Xu & Bohn, `arXiv:2604.12063v3` (Oct 2026) — `https://arxiv.org/abs/2604.12063`
5. Kendrick, Li, Kłos & Kotochigova, *Phys. Chem. Chem. Phys.* **28**, 9223 (2026) — `https://www.osti.gov/servlets/purl/3029235`
6. Croft, Kendrick & Hutson, `arXiv:2604.27623v2` (Oct 2026) — `https://arxiv.org/abs/2604.27623`
7. Man, Groenenboom & Karman, *Phys. Rev. Lett.* **129**, 243401 (2022) — `https://arxiv.org/abs/2203.13598`
8. Bause et al., *J. Phys. Chem. A* **127**, 729 (2023) — `https://arxiv.org/abs/2211.10223`
9. Frye & Hutson, *New J. Phys.* **23**, 125008 (2021) — `https://arxiv.org/abs/2109.07435`
10. Christianen, Karman & Groenenboom, *Phys. Rev. A* **100**, 032708 (2019) — `https://arxiv.org/abs/1905.06691`
11. Mayle, Ruzic & Bohn, *Phys. Rev. A* **85**, 062712 (2012) — `https://arxiv.org/abs/1203.6868`
12. Aldegunde, Rivington, Żuchowski & Hutson, *Phys. Rev. A* **78**, 033434 (2008) — `https://arxiv.org/abs/0807.1907`
13. Aldegunde & Hutson, *Phys. Rev. A* **96**, 042506 (2017) — `https://arxiv.org/abs/1708.05734`
14. Kotochigova, *New J. Phys.* **12**, 073041 (2010) — `https://arxiv.org/abs/1003.2672`

*(Note: APS Supplemental Material for `PhysRevA.106.L041301` returned HTTP 403 Cloudflare challenge and was not accessed.)*

---

## Reproduction Commands (1 CPU core)

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 submission/PC-015722/step1_state_counting_and_baselines.py
g++ -O3 -std=c++17 submission/PC-015722/step2_krb2_trajectories.cpp -o <path> -lm
<path> --ntraj 400 --tacf 0.6 --dtfs 0.25 --seed 42 --out submission/PC-015722/data/traj_main
<path> --ntraj 200 --tacf 0.4 --dtfs 0.125 --seed 77 --out submission/PC-015722/data/traj_dt0125
<path> --ntraj 250 --tacf 0.4 --dtfs 0.25 --descale 1.116 --seed 88 --out submission/PC-015722/data/traj_de1902
python3 submission/PC-015722/step2b_pyscf_hyperfine_calib.py
python3 submission/PC-015722/step3_multiblock_rmt_mqdt.py
```
Outputs are stored in `submission/PC-015722/data/{step1_summary.json, traj_*_{meta.json,acf.csv}, traj_main_samples.csv, step2b_pyscf_hyperfine.json, step3_summary.json}`.
