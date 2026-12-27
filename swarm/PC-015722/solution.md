# PC-015722: Quantitative Test of Interaction-Induced Hyperfine Mixing for the 0.39 ms Ultracold ⁸⁷Rb–⁴⁰K⁸⁷Rb Complex Lifetime

## Verdict & Scope

- **Answer (negative):** **No.** For the experimental entrance channel of Nichols et al. (*Phys. Rev. X* **12**, 011049 (2022), `arXiv:2105.14960`) — `⁸⁷Rb |F_a=1, m_{F_a}=1⟩ + ⁴⁰K⁸⁷Rb |X¹Σ⁺, v=0, N=0, m_I(K)=-4, m_I(Rb)=+1/2⟩` at `T = 480 nK`, `B = 30 G`, `E = 17 V/cm` (extrapolated to light-free `1064 nm` trap intensity) — interaction-induced hyperfine couplings, **alone or together with complete breaking of mechanical rotational angular-momentum (`J_r`) conservation**, **cannot** account for the measured **`τ_c = 0.39(6) ms`** complex lifetime within statistical/RRKM, multi-block random-matrix (RMT), or sparse-regime multichannel quantum-defect (MQDT) theory.
- **Exact scope:** Applies to the `⁸⁷Rb + ⁴⁰K⁸⁷Rb` ground-hyperfine-atom collision complex under statistical/RMT + MQDT dynamics calibrated on a 3D diatomics-in-molecules (DIM) PES, all-electron PySCF `UKS/PBE0` (`x2c-svpall`/`x2c-tzvpall`) Fermi-contact spin densities, and published full-dimensional quantum/ab initio constants. Does **not** perform full-dimensional 3-atom nonadiabatic coupled-channel scattering with all six angular momenta (which without spins required ~3 months on 272 A100 GPUs in Kendrick et al. 2026). Does **not** exclude non-statistical mechanisms such as weakly coupled long-range near-threshold states (`Croft, Kendrick & Hutson 2026`, `arXiv:2604.27623`), quantum scars, or correlated many-body dynamics.

---

## Executive Summary Table (Nichols et al. 2022 Entrance Channel)

Exact baseline: `τ₀ = 2.80–3.62 ns` per parity & `⁸⁷Rb` exchange-symmetry sector (Kendrick et al. 2026 exact 3D quantum CC: `2.80 ns` adiabatic, `3.38 ns` 2×2 diabatic; Frye & Hutson 2021: `3.62 ns` with `g_ABC=1`; our 3D DIM QC: `2.50 ns`, trajectory escape: `2.31–2.66 ns`). `QDT` open-channel count at `B = 30 G` is **`N_o^eff = 1.0000`**. Primary counts are reported per fixed nuclear-spin exchange sector (`P_{a2}^{spin} = ±1`, entrance weights `w_sym = 0.625, w_anti = 0.375`); Sec. 2 also lists the full bosonic `P_{a2}^{tot} = P_{a2}^{space} P_{a2}^{spin} = +1` upper bounds (factor `~1.86–1.92×` larger when the antisymmetric contact term `A_- S·(I_a - I_2)` couples `e × sym ↔ o × anti`).

| Hypothesis | Mechanism | Multiplicity vs `ρ₀` (`w_sym=0.625, w_anti=0.375`) | `τ_RRKM` (`τ₀ = 2.80 ns`) | `τ_RRKM` (`τ₀ = 3.38 ns`) | `τ_RRKM` (`τ₀ = 11 ns`*) | Ratio to `390 μs` (`τ₀ = 3.38 ns`) | Dynamically reachable? |
|---|---|---:|---:|---:|---:|---:|---|
| **H0** | Spin spectator, `J_r = 0` | `1.00×` | `0.0028 μs` | `0.0034 μs` | `0.011 μs` | `115,000×` short | — |
| **H1a** | `⁸⁷Rb` FC only (`m_{I_K}=-4` frozen, `J_r=0`, `F_Rb` cons.) | `1.00×` (`2.00×` in `P_tot=+1`; `2.63×` if Zeeman mixes `F_Rb`) | `0.0028 μs` (`0.0056` `P_tot`) | `0.0034 μs` (`0.0068` `P_tot`) | `0.011 μs` (`0.022` `P_tot`) | `115,000×` (`57,700×`) short | **Pairwise only** (`A_+ S·(I_a+I_2)` diagonal; `A_-` pairs `e×sym ↔ o×anti`) |
| **H1** | Full isotropic FC (`Σ A_i S·I_i`, `J_r = 0`, **`F` conserved**) | **`3.11×`** (max `4`; `5.97×` in `P_tot=+1`) | `0.0087 μs` | **`0.0105 μs`** (`0.0202` `P_tot`) | `0.0342 μs` | **`37,100×` short** (`19,300×` `P_tot`) | **No** (`⁴⁰K` frozen: `Ω_FC_K = 0.016–0.029`, within-`F` `η = 0.25–0.38`) |
| **H1b** | `J_r = 0`, fixed `M_F = -5/2` (`F` mixed by Zeeman + FC) | **`14.75×`** (`17` sym, `11` anti; `28.0×` in `P_tot=+1`) | `0.0413 μs` | **`0.0499 μs`** (`0.0946` `P_tot`) | `0.162 μs` | **`7,820×` short** (`4,120×` `P_tot`) | **Partial at `30 G`** (Zeeman `F`-mixing `η = 0.48–0.70`, full at `300 G`; still blocked by frozen `⁴⁰K`) |
| **H2** | Spin + weak `J_r ∈ {0,2}`, `J` conserved | `35.84×` (`68.3×` `P_tot`) | `0.100 μs` | `0.121 μs` | `0.394 μs` | **`3,220×` short** | **No** (`Ω_SR ≤ 0.001`, `Ω_dip = 0.0021`, `Ω_NEQ = 1.7×10⁻⁴` at `τ₀`) |
| **H3** | All `288` spin states + all `J_r`, `J` conserved (`P(J)`) | `585.6×` (max `1261×`; `1090×` `P_tot`) | `1.64 μs` | `1.98 μs` (max `4.26 μs`; `3.68` `P_tot`) | `6.44 μs` | **`197×` short** (max `92×`; `106×` `P_tot`) | **No** (needs `λ_SR ≳ 100` even at `57.5 ns` / `2.0 μs`) |
| **H4** | H3 + `B`-field mixes all `J ∈ [5/2, 15/2]` (`M_J=-5/2`) | `5,056×` (`5948.5` sym; `9518×` `P_tot`) | `14.2 μs` | `17.1 μs` (`32.2 μs` `P_tot`) | `55.6 μs` (`104.7` `P_tot`) | **`22.8×` short** (`12.1×` `P_tot`; `7.0×` at `11 ns`) | **No** (no Table S1 change `30→300 G`) |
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
| **Kendrick et al. (2026) `OSTI 3029235` Table 2 (2×2 diabatic `J=0`)** | `70.5` even / `71.4` odd | **`3.38`** (`6.81` both) | Exact 3D 2-state diabatic CC |
| Christianen/Karman quote in Nichols (2022) | `229` | `11.0` | ~3× above `3.38 ns` (carried as upper sensitivity) |

---

## 2. Exact 288-State Symmetry-Adapted Counting, Open Channels & QDT

In `step1_state_counting_and_baselines.py`, we construct the explicit `2×4×9×4 = 288`-dimensional uncoupled spin space `|m_S, m_{I_a}, m_{I_1}, m_{I_2}⟩` (`S=1/2`, `I_a=I_2=3/2` for identical bosonic `⁸⁷Rb`, `I_1=4` for `⁴⁰K`), total spin `F² = (S + I_a + I_1 + I_2)²`, total Rb+electron spin `F_Rb² = (S + I_a + I_2)²`, and the nuclear-spin permutation operator `P_{a2}^{spin}` (`m_{I_a} ↔ m_{I_2}`):

- **`P_{a2}^{spin} = +1` (symmetric `Rb₂` nuclear spin, 10 of 16):** **`180` states**; `n_F^sym(F=0.5..7.5) = [1, 2, 3, 4, 4, 3, 2, 1]`.
- **`P_{a2}^{spin} = -1` (antisymmetric `Rb₂` nuclear spin, 6 of 16):** **`108` states**; `n_F^anti(F=0.5..7.5) = [0, 1, 2, 3, 3, 2, 1, 0]`.
- **Exact symmetry selection rules (verified explicitly by matrix commutators `< 10⁻¹¹` in `step1` and `step3`):**
  1. **Total spin `F` conservation under isotropic Fermi contact:** Every contact term `A_i(R) S·I_i` is a rank-0 total-spin scalar, so `[H_FC(R), F²] = 0` and `[H_FC(R), F_z] = 0` identically. Consequently, pure isotropic Fermi-contact mixing at `J_r = 0` **cannot mix different `F` manifolds**; reaching the fixed-`M_F` manifold (`14.75` states) requires an additional `F`-mixing term such as the Zeeman interaction `H_Z = g_S μ_B B S_z - Σ g_I μ_N B I_{iz}` (`ΔF = ±1`). Likewise, with `m_{I_K}` frozen, the Rb contact interaction `A_a S·I_a + A_2 S·I_2` strictly conserves `F_Rb = |S + I_a + I_2|`.
  2. **Bosonic exchange symmetry `P_{a2}^{tot} = P_{a2}^{space} P_{a2}^{spin} = +1`:** The symmetric contact terms `A_+ S·(I_a + I_2)` and `A_K S·I_1` (as well as `H_Z`) commute with `P_{a2}^{spin}` and preserve `e × sym` and `o × anti` separately. However, the antisymmetric contact term `A_-(R) S·(I_a - I_2)` (where `A_- = (A_a - A_2)/2`) is odd in both spatial exchange and nuclear-spin exchange (`{S·(I_a - I_2), P_{a2}^{spin}} = 0`), so it conserves total bosonic symmetry `P_{a2}^{tot} = +1` while coupling `|ψ_e⟩|χ_sym⟩ ↔ |ψ_o⟩|χ_anti⟩` at fixed `(F_Rb, F)`. We therefore report both the fixed-`P_{a2}^{spin}` weighted count (primary) and the full bosonic `P_{a2}^{tot} = +1` upper bound (`n_sym ρ_e + n_anti ρ_o ≈ n_tot ρ_0`, since `ρ_e ≈ ρ_o` to `<2%` in Kendrick et al. 2026).

- **Nichols (2022) entrance `|F_a=1, m_{F_a}=1; m_{I_1}=-4, m_{I_2}=+1/2; J_r=0⟩`** (`M_J = M_F = -5/2`, parity `+1`):
  - Exact nuclear-spin exchange weights: **`w_sym = 0.625`**, **`w_anti = 0.375`**.
  - Exact joint weights `P(F, P_{a2}^{spin})` for `F = J = [5/2, 7/2, 9/2, 11/2, 13/2]`:
    - Total `P(J)`: `[0.4667, 0.3394, 0.1515, 0.0382, 0.0042]` (`J=15/2` has `P=0` since `F_a=1` caps `F ≤ 6.5`).
    - `P_sym(J)`: `[0.2417, 0.2303, 0.1174, 0.0319, 0.0037]`; `P_anti(J)`: `[0.2250, 0.1091, 0.0341, 0.0063, 0.0005]`.
  - **H1a (`⁸⁷Rb` FC only, `m_{I_K}=-4` frozen, `J_r=0`, `F_Rb` conserved):** Populated `F_Rb ∈ {3/2, 5/2}` (`P = 0.40, 0.60`) each have `n_sym = 1, n_anti = 1`, giving **`1.00×`** at fixed `P_{a2}^{spin}` (`0.0034 μs`) and **`2.00×`** in `P_{a2}^{tot} = +1` (`0.0068 μs`). Reaching the fixed-`M_Rb = +3/2` count (`3` sym, `2` anti, weighted `2.625×`, `5` total) requires Zeeman `F_Rb`-mixing.
  - **H1 (Pure isotropic FC `Σ A_i S·I_i`, `J_r = 0`, `F` strictly conserved):**
    `∑_F [P_sym(F) n_F^sym(F) + P_anti(F) n_F^anti(F)] =` **`3.1117×`** (conditional means `3.55` sym, `2.38` anti; max single sector `4` at `F = 7/2, 9/2`), giving **`0.0105 μs`** (`0.011 μs`) at `τ₀ = 3.38 ns`. In full `P_{a2}^{tot} = +1`, `∑_F P(F) n_F^tot(F) =` **`5.9734×`** (max `7`), giving **`0.0202 μs`**.
  - **H1b (`J_r = 0`, fixed `M_F = -5/2`, `F` mixed by Zeeman + FC):** `17` (`sym`), `11` (`antisym`), weighted **`14.75×`** (`0.0499 μs` at `3.38 ns`), or **`28.0×`** (`0.0946 μs`) in `P_{a2}^{tot} = +1`.
  - **H3 (all `288` spins + all `J_r`, parity `+1` weight `1` for `J_r=0` and `(2J_r+1)/2` for `J_r>0`, conserving `J`):** `J=2.5..7.5` gives `sym = [541.5, 722.0, 902.0, 1081.5, 1261.0, 1440.5]`, `anti = [325.0, 433.5, 541.5, 649.0, 756.5, 864.0]`; `P(J, P_{a2}^{spin})`-weighted **`585.58×`** (`1.98 μs`; max populated sector `J=6.5, sym`: `1261.0×`, `4.26 μs`, `P=0.00367`). In full `P_{a2}^{tot} = +1`: **`1089.87×`** (`3.68 μs`; max sector `2017.5×`, `6.82 μs`).
  - **H4 (`B` mixes all `J ∈ [5/2, 15/2]` at fixed `M_J=-5/2`, parity `+1`):** `sym = 5948.5×`, `anti = 3569.5×`, weighted **`5056.38×`** (`17.1 μs`). In full `P_{a2}^{tot} = +1`: **`9518.0×`** (`32.2 μs` at `3.38 ns`, still `12.1×` short of `390 μs`).

### Exact Open Channels `N_o^eff(B)` with QDT Centrifugal Transmission

Diagonalizing `H_mol(⁴⁰K⁸⁷Rb, N=0)` (`c₄ = -2030.4 Hz`, `g_K = -0.324`, `g_{Rb} = 1.834`, `σ_K = 1321 ppm`, `σ_{Rb} = 3469 ppm`; Aldegunde et al. 2008 Table 5) and Breit-Rabi `H_at(⁸⁷Rb)` (`A_hf = 3417.3413 MHz`), and solving the exact radial `-C₆/R⁶ + L(L+1)/(2μR²)` Schrödinger equation (`C₆ = 7696 a.u.`, Kotochigova 2010 Table 1; `E_β = 44.143 μK`, `β = 195.04 a₀`, `ā = 93.23 a₀ = 49.33 Å`, `k₂^univ = 7.633×10⁻¹¹ cm³/s`):

- **QDT validation (`L=0, E=480 nK`):** numerical `C⁻² = 0.049721` vs exact Gribakin-Flambaum `ā k = 0.049843` (**ratio `0.9975`**).
- **`B = 0 G`:** `N_o(L=0) = 4`, `N_o(L>0 raw) = 38`, **`N_o^eff(QDT) = 4.0000`**.
- **`B = 30 G`:** `N_o(L=0) = 1`, `N_o(L>0 raw) = 10` (highest: `KRb(-4,3/2)+Rb|1,1⟩`, `ΔE = 43.51 kHz = 2.09 μK`, `L_min = 2`, `C⁻² = 1.872×10⁻⁶`, `T_exit = 7.49×10⁻⁶`), **`N_o^eff(QDT) = 1.0000`**.
- **`B = 300 G`:** `N_o(L=0) = 1`, `N_o(L>0 raw) = 6` (highest: `ΔE = 419.8 kHz = 20.15 μK`, `L_min = 2`, `T_exit = 1.93×10⁻³`), **`N_o^eff(QDT) = 1.0032`**.
- **`B = 542 G`:** `N_o(L=0) = 1`, `N_o(L>0 raw) = 6` (highest `36.3 μK`, still below the `83.2 μK` `L=2` barrier, `T_exit = 5.23×10⁻³`), **`N_o^eff(QDT) = 1.0085`**.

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

Notice the invariance across `2×` smaller `dt` and `+11.6%` deeper well (`-1903.7 cm⁻¹`), and the close agreement between `τ_stick(18–20 a₀) = 2.15–3.04 ns`, `τ_RRKM^QC = 2.50–2.64 ns` (`k_B ρ_0 = 52.00` and `54.98 K⁻¹`), and Kendrick et al. (2026)'s exact 3D quantum CC `2.80 ns`. (The residual `0.5–1.3 cm⁻¹` worst-case `max|dE|` occurs when a trajectory passes near the sharp adiabatic CI cusp; `0.03–0.07%` of the well depth, with `|J|` conserved to `<10⁻¹⁰ ħ`.)

### 3.2 All-Electron PySCF Calibration of Fermi-Contact Spin Populations

Script `step2b_pyscf_hyperfine_calib.py` evaluates `UKS/PBE0` density-fitted Fermi-contact densities on 16 `KRb₂` geometries (`x2c-svpall`) plus 2 basis-convergence checks (`x2c-tzvpall`), all 18 converged. Normalizing `p_eff = A_FC(KRb₂) / A_FC(free atom)` in the same basis cancels the missing X2C picture-change transform on `δ(r)` and DFT core spin-polarization (raw free-atom values: `x2c-tzvpall` `⁴⁰K = -322.1 MHz` vs exp `-285.7 MHz`; `⁸⁷Rb = 6639.1 MHz` vs exp `3417.3 MHz` because the relativistic `x2c` basis contracts Rb core `s` shells without the X2C operator transform).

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

Notice `S_{p_K}, S_{p_Rb}, S_{p_diff}, S_d` are well converged between `15` and `35 ps` (`±10%`; `τ_ACF ≈ 1.2–1.3 ps`), and `S_{p_diff}(6.835 GHz) = 342.7 fs` (`98.2%` of `S(0)` — broadband fluctuation relative to `6.835 GHz`). `S_{Y2}` drifts gently upward (`65 → 133 fs`) due to slow `J=0` lobe tumbling; even a `10×` larger `S_{Y2}` keeps `Ω_NEQ < 0.001`.

---

## 4. Validation Against Liu et al. (2025) (`arXiv:2407.08891`)

For `⁸⁷Rb |2,2⟩ + ⁴⁰K⁸⁷Rb |0,0,-4,1/2⟩` (`M_F = -3/2`, exact `33`-state spin subspace, `B = 30 G`, `τ_c = 0.54(10) ns`), exact unitary time propagation `iħ d|ψ⟩/dt = H_FC(t) |ψ⟩` over the 40 saved trajectories (`traj_main_samples.csv.gz`, mean duration `269 ps`, half of `0.54 ns` because of short-range escape) gives:
- **`P(|2,2⟩) = 0.721`**, **`P(|2,1⟩) = 0.165`**, **`P(|1,1⟩) = 0.108`**, **`P(|1,0⟩) = 0.0013`**, **`P(|1,-1⟩) = 0.0000`**.
- Fermi's Golden Rule rate at `6.835 GHz` (exact matrix element): `Γ_Rb = 9.39×10⁷ s⁻¹`, `Γ_K = 1.99×10⁶ s⁻¹` → `P_flip(0.54 ns) = 0.0505` (with coherent multi-bounce enhancement raising `|1,1⟩` to `~0.11` in `0.27 ns`, scaling to `~0.20–0.40` over `0.54 ns`, vs Liu et al.'s back-of-the-envelope estimate `0.53`–`1`).
- Consistent with Liu et al. (2025): `|1,0⟩` double-flips are strongly suppressed (`0.13%`), while exothermic `|2,2⟩ → |1,1⟩` imparts `6.835 GHz` kinetic energy allowing products to escape the dark mask (unlike near-degenerate `|2,2⟩ → |2,1⟩`). This validates the magnitude of our PySCF-calibrated `A_m^{FC}(t)` spectral densities.

---

## 5. Dynamical Mixing Thresholds & Multi-Block GOE RMT

Using our calibrated spectral densities (`t_cut = 25 ps`, `cal_Rb = 0.869`, `cal_K = 1.018`), the dimensionless Feingold-Peres mixing parameters `Ω` (threshold `Ω ≈ 1`) are:

| `τ` regime | `Ω_FC(Rb)` | `Ω_FC(Rb_diff)` | `Ω_FC(K)` | `Ω_SR` (CI proxy, upper*) | `Ω_dip` (`10 MHz`) | `Ω_NEQ(Rb)` | `Ω_NEQ(K)` | `E_crit` Stark (`DIM` / `2.5×d`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Spin-free `3.38 ns` | `0.192` | `0.362` | **`0.016`** | **`0.001`** | `0.0021` | `0.00017` | `0.00003` | `26,888` / `10,755 V/cm` |
| `H1` (`F` cons., `10.5 ns`) | `0.339` | `0.638` | **`0.029`** | **`0.001`** | `0.0038` | `0.00030` | `0.00006` | `15,241` / `6,096 V/cm` |
| `H1b` (`M_F` fixed, `50 ns`) | `0.740` | `1.39` | **`0.062`** | `0.002` | `0.0082` | `0.00065` | `0.00013` | `6,991` / `2,796 V/cm` |
| `H3` (`2.0 μs`) | `4.68` | `8.80` | `0.394` | **`0.015`** | `0.052` | `0.0041` | `0.00080` | `1,105` / `442 V/cm` |
| `H4` (`17 μs`) | `13.6` | `25.6` | `1.15` | `0.042` | `0.151` | `0.012` | `0.0023` | `379` / `152 V/cm` |
| Exp. `390 μs` | `65.4` | `122.8` | `5.50` | `0.20` | `0.72` | `0.057` | `0.011` | `79` / `32 V/cm` |

\* Spin-rotation proxy models the CI spike of Liu et al. (2025) Fig. 4b (`ε₀(gap) = 10 + 1000/(1+(gap/150 cm⁻¹)²) MHz`, assuming anisotropic tensor magnitude equals isotropic scalar as a generous upper bound). Even if the true MRCI surface visits the CI `100×` more often (`CI_frac = 4×10⁻³` instead of `4×10⁻⁵`), `Ω_SR` rises only `10×` to `0.01` at `3.38 ns` and `0.15` at `2.0 μs` — still `< 1`.

### Multi-Block GOE RMT Convergence (`N_per_state = 16` vs `24`, `30` realizations each)

Because `H_FC = Σ_i A_i(R) S·I_i` strictly conserves `F` (zero matrix elements between different `F` blocks), we separate `J_r = 0` mixing into:
1. **Within-`F` Fermi-contact mixing (`F = 7/2`, `M_F = -5/2`):** In the exact coupled basis `|I_{Rb2}, F_Rb; F=7/2, M_F=-5/2⟩` (4 `sym` + 3 `anti` = 7 states), `S·(I_a + I_2)` is strictly diagonal; only weak `⁴⁰K` contact (`σ_{A_K} = 3.39 MHz` vs `d₀ = 295.9 MHz`) acts within fixed `P_{a2}^{spin}`, while `A_- S·(I_a - I_2)` (`σ_{A_-} = 37.8 MHz`) couples `e × sym ↔ o × anti` pairwise at fixed `F_Rb`.
2. **Between-`F` Zeeman mixing (`J_r = 0`, exact 6 `sym` `F`-blocks `[3, 4, 4, 3, 2, 1]` for `F = 5/2..15/2`, sum `17`):** Coupled only between adjacent `F` blocks (`ΔF = ±1`) via `H_Z = g_S μ_B B S_z` (`g_S μ_B B / h = 84.1 MHz` at `30 G`, `840.7 MHz` at `300 G`), using the exact spin-pair RMS `||S_z(F→F+1)||_F / √(n_F n_{F+1}) = [0.143, 0.147, 0.182, 0.188, 0.333]` and completeness-preserving Lorentzian rovibrational overlap of width `Γ_ov = d₀ = 295.9 MHz` (optimal overlap) and `1000 MHz` (hyperfine spreading).
3. **`⁴⁰K`-only mixing** across `m_I(K)` blocks at a generous `4 τ₀ = 13.5 ns` (max single-`F` `sym` sector) baseline, and **`J_r = 0..4` mixing sweeps** at both the generous `17 τ₀ = 57.5 ns` (`H1b` fixed-`M_F` `sym` upper bound) and the corrected `4 τ₀ = 13.5 ns` (`H1` single-`F` `sym`) baselines.

| Test (blocks, `tot_dim` at `N=24`) | `η` (`N=16`) | `η` (`N=24`) | `IPR N_eff` (`N=24`) | `τ_med / τ_unc` (`N=16 / N=24`) | Verdict |
|---|---:|---:|---:|---:|---|
| `FC_within_F=7/2`: `sym`-only (`4`, `96`, `K` FC only) | `0.300±0.197` | `0.253±0.165` | `1.14 / 96` | `1.17 / 1.13` | **No mixing** inside fixed `(F, P_spin)` |
| `FC_within_F=7/2`: `P_tot=+1` (`7`, `168`, `Rb A_- + K`) | `0.322±0.122` | `0.377±0.135` | `4.10 / 168` | `1.39 / 2.10` | **Pairwise** `e×sym ↔ o×anti` only; `⁴⁰K` unmixed |
| `Zeeman_F_Jr0`: `B = 0 G` (`[3,4,4,3,2,1]`, `408`) | `0.116±0.075` | `0.113±0.055` | `1.00 / 408` | `1.00 / 1.00` | Exact `F`-conservation control |
| `Zeeman_F_Jr0`: `B = 30 G`, `Γ_ov = d₀` (`408`) | `0.736±0.126` | `0.697±0.091` | `4.35 / 408` | `2.96 / 2.76` (of `5.67` max) | **Partial** `F`-mixing (upper bound†) |
| `Zeeman_F_Jr0`: `B = 30 G`, `Γ_ov = 1 GHz` (`408`) | `0.506±0.102` | `0.479±0.086` | `2.44 / 408` | `2.01 / 2.05` (of `5.67` max) | **Partial** `F`-mixing (upper bound†) |
| `Zeeman_F_Jr0`: `B = 300 G`, `Γ_ov = d₀ / 1 GHz` (`408`) | `0.955 / 0.943` | `0.968 / 0.965` | `53.5 / 47.7` | `4.44–4.41 / 4.58–5.33` | Near-complete `F`-mix (still capped at `0.050 μs`) |
| `K_only_after_Rb` (`[1,1,1,1,1]`, `120`, `τ=13.5 ns`) | `0.262±0.139` | `0.281±0.127` | `1.30 / 120` | `1.15 / 1.42` | **`⁴⁰K` does NOT mix** (`Ω_K = 0.0324`) |
| `J_r` sweep (`17 τ₀`): `uncoupled` (`312`) | `0.19` | `0.17` | `1.00 / 312` | `1.00 / 1.00` | Poisson baseline |
| `J_r` sweep (`17 τ₀`): `NEQ + dip` | `0.18` | `0.19` | `1.05 / 312` | `0.94 / 1.01` | `J_r` conserved |
| `J_r` sweep (`17 τ₀`): `SR λ=1, E=0` | `0.19` | `0.19` | `1.05 / 312` | `1.23 / 1.15` | **`J_r` conserved** (`4 τ₀`: `η = 0.20`, `IPR = 1.03`) |
| `J_r` sweep (`17 τ₀`): `SR λ=10, E=0` | `0.22` | `0.23` | `1.13 / 312` | `1.26 / 1.23` | `J_r` conserved |
| `J_r` sweep (`17 τ₀`): **`SR λ=100, E=0`** | **`0.61`** | **`0.64`** | **`2.91 / 312`** | `1.43 / 1.77` | **Matches Liu 2025 Fig. S4 (`λ_SR ≥ 100`)** (`4 τ₀`: `η = 0.44`) |
| `J_r` sweep (`17 τ₀`): `SR λ=1, E=17 V/cm` | `0.21` | `0.20` | `1.06 / 312` | `0.89 / 1.05` | No Stark mixing at `17 V/cm` |
| `J_r` sweep (`17 τ₀`): `SR λ=1, E=343 V/cm` | `0.41` | `0.40` | `1.58 / 312` | `1.12 / 1.03` | Weak onset only if `H1b` held (`4 τ₀`: `η = 0.31`) |
| `J_r` sweep (`17 τ₀`): `SR λ=1, E=343 V/cm (3×d)` | `0.69` | `0.70` | `3.90 / 312` | `1.98 / 1.98` | Would shift `τ` with `E` — **contradicts Table S1!** |

† The `Zeeman_F_Jr0` test treats each `F` block as internally scrambled (an upper bound, since `FC_within_F=7/2` shows `⁴⁰K` remains unmixed at `J_r = 0`). Even under this upper bound, `B = 30 G` only partially mixes `F` blocks, and even complete `F`-mixing at `300 G` saturates at `H1b` (`14.75×`, `0.050 μs`).

---

## 6. External-Field, Optical-Trap Leakage & Sparse-MQDT Loopholes

1. **1064 nm optical-trap leakage (`I_{H,leak} = 5.01 W/cm²`, Nichols SM Sec. III):** Even with a conservative `Δα = 500 a.u.` rank-2 polarizability anisotropy, `H_AC` is `~10² Hz`, giving `Ω_AC = 2.1×10⁻⁸` at `3.38 ns`, `6.3×10⁻⁷` at `3.0 μs`, and `7.1×10⁻⁶` at `390 μs` (and `4.5×10⁻⁵` even at `I = 31.7 W/cm²`, Table S1). Completely negligible.
2. **DC Stark bootstrap & Nichols Table S1:** At `τ₀ = 3.38 ns`, `E_crit = 26.9 kV/cm` (`10.8 kV/cm` at `2.5×` dipole), so `E = 17 V/cm` gives `Ω ≤ 0.0016` and cannot bootstrap `J`-breaking. Even if `H4` (`17 μs`) were already reached, increasing `E` from `17 → 343 V/cm` would push `Ω_Stark` from `0.04 → 0.90` (`2.26` at `2.5×d`), causing a pronounced lifetime jump — directly contradicted by Table S1 (`R = 0.018(2)` vs `0.018(2) μs⁻¹`).
3. **Sparse/intermediate MQDT (`1,000` realizations, `C₆ = 7696 a.u.`, `E_β = 44.143 μK`, `τ_β = 173.0 ns`, `T = 480 nK`):** Extending Xu & Bohn (2026) `arXiv:2604.12063` with the **exact** energy derivatives of the threshold functions `A'(E) = ā/(2√E)` and `G'(E) = 1/3 - ā²` in `K(E) = A(E) K_sr(E) / (1 + G(E) K_sr(E))`,
   `Q(E) = 2ħ K'(E)/(1 + K²) = Q_res(E) + Q_thr(E)`, integrated on the smooth variable `u = √(E / k_B T)` (`n_u = 800`, verified against `n_u = 1600`):
   - In the sparse regime (`d ≫ k_B T`), the threshold term `Q_thr` dominates and sets a level-spacing-independent delay scale `τ_thr = τ_β ā · 2/√(π k_B T / E_β) = 895 ns ≈ 0.90 μs` (with `Q_thr` taking either sign depending on the Cauchy-distributed `K_sr`, so `median(|⟨Q⟩|) ≈ 0.85–0.93 μs`, or `1.21–1.30 μs` if the hard-sphere-like van der Waals background phase shift `Q_bg = 2ħ d(-k ā)/dE` is also added). Meanwhile the strictly positive resonant-only part `Q_res` stays orders of magnitude smaller until `H4`.

| Regime (`τ_RRKM`, `d`) | Full `med |⟨Q⟩|` (μs) | Full `p90 |⟨Q⟩|` (μs) | Full+`Q_bg` `med |⟨Q⟩|` (μs) | Resonant-only `med ⟨Q_res⟩` / `p90` | `P(|⟨Q⟩| > 390 μs)` |
|---|---:|---:|---:|---|---:|
| `spin_free` (`3.38 ns`, `14,199 μK`) | `0.862` | `4.36` | `1.28` | `0.2 ns` / `3.3 ns` | **`0.0000`** |
| `H1` (`F` cons., `10.5 ns`, `4,563 μK`) | `0.850` | `4.23` | `1.23` | `0.6 ns` / `9.4 ns` | **`0.0000`** |
| `H1b` (`M_F` fixed, `50 ns`, `963 μK`) | `0.854` | `4.43` | `1.21` | `3.2 ns` / `44.6 ns` | **`0.0000`** |
| `H3` (`1.98 μs`, `24.25 μK`) | `0.928` (`0.935`*) | `6.42` (`6.42`*) | `1.30` | `133 ns` / `3.59 μs` | **`0.0000`** |
| `H4` (`17.1 μs`, `2.81 μK`, `x=1`) | `8.69` (`8.69`*) | `45.5` (`44.9`*) | `7.79` | `8.49 μs` / `44.8 μs` | **`0.0000`** |
| `H4` (`17.1 μs`, `2.81 μK`, `x=10`) | `12.21` | `39.7` | `11.31` | `10.75 μs` / `38.7 μs` | **`0.0010`** |

   \* Grid-convergence check at `n_u = 1600` confirms `H3` and `H4` medians and 90th percentiles to within `1.3%` and `P(|⟨Q⟩| > 390 μs) = 0.0000`. Thus including `dA/dE` and `dG/dE` lifts the sparse-regime median `|⟨Q⟩|` to `~0.9–1.3 μs` (matching Xu & Bohn's threshold scale) without bringing any regime near `390 μs`.
4. **Hierarchical dark-state resonance loophole (Xu & Bohn Sec. V):** Explaining `390 μs` via a single fine-tuned dark resonance requires `Γ_d/h = 1/(2π×390 μs) = 408 Hz = 19.6 nK`. While the single-field chance of hitting a dark state within `k_B T = 0.48 μK` is `2.0%` (`H3`) or `17%` (`H4`), tuning `B` from `30 → 300 G` (`270 G × 33.5 μK/G ≈ 9 mK`) sweeps across **`~3,200` spacings** in `H4` (`~370` in `H3`), contradicting Table S1 (`0.018(2)` vs `0.017(2) μs⁻¹`).

---

## 7. Testable Isotope & Hyperfine-State Signatures

Using exact spin dimensions, identical-nucleus exchange splits, and Frye & Hutson (2021) Eq. (8) mass scaling anchored to `τ₀ = 3.38 ns` (from `step1_state_counting_and_baselines.py`):

| Collision System (ground hyperfine unless noted) | Spin dim | `sym / anti` split | `τ₀` (ns) | `τ_H3^max` (`μs`, `J` cons.) | `τ_H4` (`μs`, `B`-mix) |
|---|---:|---|---:|---:|---:|
| `⁸⁷Rb + ⁴⁰K⁸⁷Rb` (Nichols, `\|-4, 1/2⟩`) | `288` | `180 / 108` (`w = 0.625 / 0.375`) | `3.38` | `3.89` (weighted `1.98`) | `16.06` (`17.09` weighted) |
| `⁸⁷Rb + ⁴⁰K⁸⁷Rb` (ground, `\|-4, 3/2⟩`) | `288` | `180 / 108` (`w = 0.875 / 0.125`) | `3.38` | `3.89` (weighted `1.65`) | `17.04` |
| `⁸⁵Rb + ⁴⁰K⁸⁵Rb` (`I_Rb=5/2`) | `648` | `378 / 270` | `3.32` | `10.74` | `59.09` |
| `⁸⁷Rb + ³⁹K⁸⁷Rb` (`I_K=3/2`) | `128` | `80 / 48` | `3.32` | `1.17` | `2.13` |
| `⁸⁷Rb + ⁴¹K⁸⁷Rb` (`I_K=3/2`) | `128` | `80 / 48` | `3.44` | `1.21` | `2.20` |
| `⁸⁵Rb + ³⁹K⁸⁵Rb` | `288` | `168 / 120` | `3.26` | `3.52` | `6.57` |
| `⁴⁰K + ⁴⁰K⁸⁷Rb` (identical fermion `⁴⁰K`) | `648` | `360 / 288` | `2.24` | `7.63` | `43.60` |
| `³⁹K + ³⁹K⁸⁷Rb` (identical boson `³⁹K`) | `128` | `80 / 48` | `2.18` | `0.77` | `1.39` |

**Sharp experimental test:** If hyperfine mixing *were* responsible for `0.39 ms`, replacing `⁴⁰K → ³⁹K` (`⁸⁷Rb + ³⁹K⁸⁷Rb`) would shorten `τ_c` by **`3.3×–8×`** (`τ_H3^max: 3.89 → 1.17 μs`, `τ_H4: 17 → 2.1 μs`), replacing `⁸⁷Rb → ⁸⁵Rb` would lengthen it **`2.8×–3.7×`**, and `⁸⁷Rb |1,1⟩ + ⁴⁰K⁸⁷Rb |-4, 3/2⟩` vs `|-4, 1/2⟩` would shift `w_sym` from `0.625 → 0.875` (if `P_{a2}^{spin}` sectors remain decoupled). Conversely, observing `~0.4 ms` independently of `I_K` and `I_Rb` decisively excludes hyperfine scrambling.

*(Minor note on `τ_H4` in the isotope table: `step1`'s helper uses the average spin count `(n_sym+n_anti)/4` per sector; the exact `w_sym/w_anti`-weighted value for Nichols is `17.09 μs`, shown in the Executive Summary.)*

---

## 8. Weakest Steps, Open Alternatives & References

- **Weakest steps:**
  1. Classical 2×2 DIM PES (`V_min = -1704 cm⁻¹`, `CI_min = -807 cm⁻¹`) vs MRCI (`-1902 cm⁻¹`, `-1357 cm⁻¹`), and empirical CI-spike profile `ε₀(gap)` rather than ab initio `g`-tensor surface — mitigated by `de_scale = 1.116` sensitivity check (`-1904 cm⁻¹`), `λ_SR = 1..100` sweep, and the hard `H3` upper bound (`1.64–2.12 μs` per fixed `P_{a2}^{spin}`, or `3.05–3.95 μs` in full `P_{a2}^{tot} = +1`) which is **independent** of `ε₀` and `A_FC` dynamics.
  2. Absence of full-dimensional nonadiabatic quantum scattering with spins (e.g., geometric-phase + Majorana spin-flip interference near the CI) and omission of exact `e`/`o` spatial DOS splitting (`58.3` vs `59.3 K⁻¹`, `<2%`).
  3. Raw nonrelativistic PySCF `δ(r)` operator lacks the X2C picture-change transformation (cancels in `p_eff = A_FC(KRb₂)/A_FC(atom)`), and PBE0 overestimates the `KRb` dipole `2×` (bracketed via `2.5×–3×` dipole sweeps).
  4. `S_{Y2}(0)` grows gently between `t_cut = 15 → 35 ps` (`65 → 133 fs`), inconsequential because `Ω_NEQ` and `Ω_dip` are `2–4` orders of magnitude below `1`.
  5. Note `step1` Table 7 `τ_H4` uses `(n_sym+n_anti)/4` vs exact `w_sym/w_anti` (`16.06` vs `17.09 μs` for Nichols), and in `open_channels_qdt` `N_o^eff(542 G) = 1.0085` sums raw `T_exit` rather than `T_exit/T_elastic` (`0.047`; at `30 G` `N_o^eff` remains `1.00007`).
- **Still open:** What *actually* produces `τ_c = 0.39(6) ms` in Nichols et al. (2022)? Leading candidates outside the hyperfine-mixing hypothesis are (i) long-range near-threshold bound states weakly coupled to the short-range chaotic bath (`Croft, Kendrick & Hutson 2026`, `arXiv:2604.27623`), (ii) quantum scars / non-ergodic phase-space trapping, or (iii) unmodeled light-assisted / correlated many-body dynamics.

### References Opened & Verified
1. Nichols et al., *Phys. Rev. X* **12**, 011049 (2022) — `https://arxiv.org/abs/2105.14960`
2. Jachymski, Gronowski & Tomza, *Phys. Rev. A* **106**, L041301 (2022) — `https://arxiv.org/abs/2110.07501`
3. Liu et al., *Nature Chem.* **17**, 688 (2025) — `https://arxiv.org/abs/2407.08891`
4. Xu & Bohn, *Phys. Rev. A* **114**, 042802 / `arXiv:2604.12063v3` (2026) — `https://arxiv.org/abs/2604.12063`
5. Kendrick, Li, Kłos & Kotochigova, *Phys. Chem. Chem. Phys.* **28**, 9223 (2026) — `https://www.osti.gov/servlets/purl/3029235`
6. Croft, Kendrick & Hutson, `arXiv:2604.27623v2` (2026) — `https://arxiv.org/abs/2604.27623`
7. Man, Groenenboom & Karman, *Phys. Rev. Lett.* **129**, 243401 (2022) — `https://arxiv.org/abs/2203.13598`
8. Bause et al., *J. Phys. Chem. A* **127**, 729 (2023) — `https://arxiv.org/abs/2211.10223`
9. Frye & Hutson, *New J. Phys.* **23**, 125008 (2021) — `https://arxiv.org/abs/2109.07435`
10. Christianen, Karman & Groenenboom, *Phys. Rev. A* **100**, 032708 (2019) — `https://arxiv.org/abs/1905.06691`
11. Mayle, Ruzic & Bohn, *Phys. Rev. A* **85**, 062712 (2012) — `https://arxiv.org/abs/1203.6868`
12. Aldegunde, Rivington, Żuchowski & Hutson, *Phys. Rev. A* **78**, 033434 (2008) — `https://arxiv.org/abs/0807.1907`
13. Aldegunde & Hutson, *Phys. Rev. A* **96**, 042506 (2017) — `https://arxiv.org/abs/1708.05734`
14. Kotochigova, *New J. Phys.* **12**, 073041 (2010) — `https://arxiv.org/abs/1003.2672`

---

## Reproduction Commands (1 CPU core, run inside this directory)

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 step1_state_counting_and_baselines.py
g++ -O3 -std=c++17 step2_krb2_trajectories.cpp -o step2_krb2_trajectories -lm
./step2_krb2_trajectories --ntraj 400 --tacf 0.6 --dtfs 0.25 --seed 42 --out data/traj_main
./step2_krb2_trajectories --ntraj 200 --tacf 0.4 --dtfs 0.125 --seed 77 --out data/traj_dt0125
./step2_krb2_trajectories --ntraj 250 --tacf 0.4 --dtfs 0.25 --descale 1.116 --seed 88 --out data/traj_de1902
python3 step2b_pyscf_hyperfine_calib.py
python3 step3_multiblock_rmt_mqdt.py
```
Outputs are stored in `data/{step1_summary.json, traj_*_{meta.json,acf.csv}, traj_main_samples.csv.gz, step2b_pyscf_hyperfine.json, step3_summary.json}`.
