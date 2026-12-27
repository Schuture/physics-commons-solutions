# PC-015722: Quantitative Test of Interaction-Induced Hyperfine Mixing for the 0.39 ms Ultracold ⁸⁷Rb–⁴⁰K⁸⁷Rb Complex Lifetime

## Summary of Main Result

For the experimental entrance channel of Nichols et al. (*Phys. Rev. X* **12**, 011049 (2022)) — `⁸⁷Rb |F_a=1, m_{F_a}=1⟩ + ⁴⁰K⁸⁷Rb (v=0, N=0, m_I(K)=-4, m_I(Rb)=+1/2)` at `T = 480 nK` and `B = 30 G` — exchange-symmetry-resolved RRKM counting with a spin-free baseline `τ₀ = 3.38 ns` (Kendrick et al. 2026 2×2 diabatic 3D quantum CC) and `N_o^eff = 1.0000` effective open channel gives:

- **Pure isotropic Fermi-contact mixing at `J_r = 0` (`H1`, total spin `F` strictly conserved):** **`0.0105 μs`** (`3.11×`; `0.0202 μs` allowing antisymmetric `P_{a2}^{tot} = +1` coupling; `0.0342 μs` at `τ₀ = 11 ns`).
- **`J_r = 0`, fixed `M_F = -5/2` (`H1b`, requiring an added `F`-mixing term such as the Zeeman interaction):** **`0.050 μs`** (`14.75×`; `0.0946 μs` in `P_tot = +1`; `0.162 μs` at `τ₀ = 11 ns`).
- **All `288` spin states and all `J_r` with total `J` conserved (`H3`, model-independent RRKM upper bound for all internal couplings):** **`1.98 μs`** (`585.6×`; max single sector `4.26 μs`; `3.68 μs` in `P_tot = +1`; `6.44 μs` at `τ₀ = 11 ns`).
- **Truncated magnetic-field scenario mixing `J = 5/2–15/2` at fixed `M_J` (`H4`, NOT an upper limit):** **`17.1 μs`** (`5,056×`; `32.2 μs` in `P_tot = +1`; `55.6 μs` at `τ₀ = 11 ns`). Once `J_r` is broken, Zeeman + `J_r`-changing couplings can climb past `J = 15/2` (confirmed by exact Wigner-6j multi-`J` RMT; reaching `0.39 ms` at conserved parity requires `J_max ≈ 37.9`, or `27.4` in `P_tot = +1`, at `τ₀ = 3.38 ns`), and dynamical exclusion of `J > 15/2` is an **unvalidated model assumption** because our DIM/spin-rotation trajectory model does not reproduce Liu et al. (2025)'s `>95% |1,1⟩` transfer or `0.54 ns` `J_r` non-conservation.
- **Sparse-regime MQDT (with exact threshold derivatives `dA/dE` and `dG/dE`):** `τ_thr = 0.90 μs`, yielding full median `|⟨Q⟩| = 0.85–0.93 μs` and `P(|⟨Q⟩| > 390 μs) = 0.0000` for spin-free through `H3` (and still `P(>390 μs) = 0.0000` for `H3` in `P_tot = +1` at `3.68 μs` and at `τ₀ = 11 ns` up to `11.99 μs`; `8.69–12.2 μs`, `P(>390 μs) = 0.0000–0.0010` for truncated `H4`).

Within statistical/RRKM, multi-block GOE RMT, and sparse-MQDT models, internal interaction-induced hyperfine couplings — alone or together with complete breaking of `J_r` conservation at conserved total `J` — therefore do not account for the measured `0.39(6) ms` lifetime. See [`solution.md`](solution.md) for the full analysis and [`result.json`](result.json) for the structured summary.

## Contents

- `solution.md` — full technical writeup, tables, Liu et al. (2025) discrepancy audit, and references.
- `result.json` — machine-readable verdict, quantitative summary, verification notes, and caveats.
- `step1_state_counting_and_baselines.py` — Mayle (2012) `(2n+1)` reconciliation, 3D QC baselines, exact 288-state symmetry-adapted counting (`H1a`, `H1`, `H1b`, `H2`, `H3`, truncated `H4`, parity-conserved `H4_ext`, `H5`), QDT `N_o^eff(B)`, `C_{2v}` rotational energetic ceiling, and isotope predictions.
- `step2_krb2_trajectories.cpp` — 3D symplectic 2×2 DIM trajectory code (C++17, includes `<array>`, compiles warning-free on GCC 13+).
- `step2b_pyscf_hyperfine_calib.py` — all-electron PySCF `UKS/PBE0` (`x2c-svpall`/`x2c-tzvpall`) Fermi-contact calibration.
- `step3_multiblock_rmt_mqdt.py` — Feingold-Peres spectral densities, Liu et al. (2025) trajectory comparison/discrepancy audit, multi-block GOE RMT (`N=16` vs `24`), exact-derivative sparse MQDT (`n_u=800` vs `1600`) with complex-momentum pole-narrowing and absorbing-MQDT laser-chop checks, and exact Wigner-6j multi-`J` Zeeman RMT / illustrative centrifugal `J`-ladder analysis.
- `data/` — all output JSON/CSV files, including `traj_main_samples.csv.gz`.

## Reproduction (1 CPU core)

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 step1_state_counting_and_baselines.py
g++ -O3 -std=c++17 -Wall -Wextra step2_krb2_trajectories.cpp -o step2_krb2_trajectories -lm
./step2_krb2_trajectories --ntraj 400 --tacf 0.6 --dtfs 0.25 --seed 42 --out data/traj_main
gzip -f data/traj_main_samples.csv
./step2_krb2_trajectories --ntraj 200 --tacf 0.4 --dtfs 0.125 --seed 77 --out data/traj_dt0125
./step2_krb2_trajectories --ntraj 250 --tacf 0.4 --dtfs 0.25 --descale 1.116 --seed 88 --out data/traj_de1902
rm -f data/traj_dt0125_samples.csv data/traj_de1902_samples.csv
python3 step2b_pyscf_hyperfine_calib.py
python3 step3_multiblock_rmt_mqdt.py
```
