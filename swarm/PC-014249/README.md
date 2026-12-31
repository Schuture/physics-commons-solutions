# PC-014249: Finite-Length Current Singularity in the Line-Tied Hahm–Kulsrud–Taylor Slab

Numerical study of the 3D line-tied Hahm–Kulsrud–Taylor (HKT) reduced-MHD slab (`a = 0.25`, `k = 2π`, `δ = 0.05`, `B_0 = (0, x, 1)`, line-tied endplates at `z = 0, L`, sliding deformed conducting sidewalls) within the `S_1 + S_2`-symmetric subspace, extending Zhou et al. (2018, [arXiv:1705.03390](https://arxiv.org/abs/1705.03390)) from `L < 20` up to `L = 27.70–28.0`.

## Summary of Current Results (Partial Result)

- **Exact `J ≡ 1` full-domain `S_1`-symmetric spectral solver (`code/hkt_gen_sym.c`, `SYMX`):** Removes a spurious `x_0 = 0` V-kink present in the earlier half-domain `[0, a]` discretization (`code/hkt_gen_nt.c`), achieves strictly lower potential energy `V` at `L = 26–27.5`, and converges Newton–CG with a separable even/odd-`y` spectral preconditioner.
- **Converged smooth equilibria through `L = 26.0` (strictly past Zhou et al.'s extrapolated `L_n ≈ 25.81`):**
  - `L = 24.0`: `h_mid ∈ [0.13472, 0.13490]` (`0.13%` across 2 grids), full-axis `<j_z>_ax = 10.550 ± 0.025` (`j_z(0) = 10.47`, `j_z(L/2) = 10.56`).
  - `L = 25.0`: `h_mid ∈ [0.09954, 0.09966]` (`0.12%` across 2 grids), full-axis `<j_z>_ax = 14.525 ± 0.053` (`j_z(0) = 14.36`, `j_z(L/2) = 14.55`).
  - `L = 26.0` (3 `SYMX` grids up to `56×81×36`, `159,560` DOFs): `h_mid ∈ [0.06379, 0.06413]` (`0.53%` spread), interior `<j_z>_int ∈ [22.95, 23.06]` (`0.48%` spread), full-axis `<j_z>_ax = 23.00 ± 0.13` on `56×81×36` (`j_z(0) = 22.52`, `97.7%` of `<j_z>_int = 23.05`), `j_z(L/2) ∈ [22.99, 23.06]` (`0.33%` spread).
- **Bracketed `h_mid` at `L = 27.0–27.5`, with axial current `j_z` already unconverged from `L = 27.0` onward:**
  - `L = 27.0` (8 `SYMX` grids/mappings, including conformal Möbius `β_y = 0.25`): `h_mid ∈ [0.02689, 0.02820]` (`4.7%` spread; `0.027455` on lowest-energy `56×81×36`), while `<j_z>_ax ∈ [48.37, 54.33]` (`11.6%` spread; axis stds `2.30–9.11`), `<j_z>_int ∈ [53.02, 55.36]` (`4.3%` spread; single-grid stds `0.17–2.91`), `j_z(0) ∈ [27.72, 45.98]`, and `j_z(L/2) ∈ [41.62, 57.86]` (`32.6%` spread).
  - `L = 27.25` (3 `SYMX` grids): `h_mid ∈ [0.01818, 0.01861]` (`2.35%` spread), while `<j_z>_ax ∈ [67.29, 78.22]` (`15.0%` spread), `<j_z>_int ∈ [78.25, 81.70]` (`4.3%` spread), `j_z(0) ∈ [29.99, 56.47]`, and `j_z(L/2) ∈ [79.07, 81.47]`.
  - `L = 27.50` (4 `SYMX` grids/mappings, including conformal Möbius `β_y = 0.25`): `h_mid ∈ [0.00832, 0.01046]` (`6.5%` between the two finest sine grids `0.00832–0.00888`), while `<j_z>_ax ∈ [109.6, 153.0]`, `<j_z>_int ∈ [136.2, 173.0]`, `j_z(0) ∈ [32.45, 69.51]`, and `j_z(L/2) ∈ [141.5, 168.5]`.
- **Suggestive extrapolated `L_c ≈ 27.72–27.76` (not an established bound; earlier `27.60–27.63` estimate withdrawn):**
  - Strictly positive states persist at `L = 27.60` (`h_mid = 0.004757` on `48×65×32` and `0.005266` on `56×81×36`, matching the out-of-sample `L ≤ 27.5` power-law prediction `0.00495` vs exponential `0.0230`) and `L = 27.70` (`h_mid = 0.001603` on `48×65×32` and `0.001997` on `56×81×36`, strongly unconverged in `j_z`), directly ruling out the withdrawn `27.60–27.63` estimate, while `L = 28.0` hits the `h → 0` positivity barrier (`h_mid = 3.16×10⁻⁶`, `min h_ov = −1.38×10⁻⁶`).
  - Power-law and linear-tail fits on `L ∈ [24, 27.5]` (and `L ≤ 27.70`) extrapolate to `L_c ≈ 27.72–27.76`, strictly below the converged linear threshold `L_f(0.05) = 28.395–28.41`, but do not prove finite-`L` blowup or exclude an exponentially thin smooth current sheet (`h_mid ≪ 10⁻³`) beyond `L = 27.76`.
- **Compressible cross-check (`p_0 = 0.1 − x²/2`, `γ = 5/3`, `code/hkt_comp.c`):** `max|J − 1|` decreases monotonically from `0.00392` (`L = 6`) to `0.00192` (`L = 26`) with `h_comp − h_inc ∈ [−0.0022, +0.0005]` for `L ≤ 24` (`L ≥ 26` remains L-BFGS-limited).

## Repository Layout

- `solution.md` — full write-up, tables, formulation, limitations, and exact reproduction commands.
- `result.json` — structured summary of verdict, claim, verification, and open items.
- `ISSUE.md`, `RESPONSE.md` — issue summary and review response.
- `code/` — `hkt_gen_sym.c`, `hkt_gen_nt.c`, `hkt_gen.c`, `hkt_comp.c`, `hkt3d.c`, `linear_hkt.py`, `linear_fd2d.py`, `analyze_gen.py`, `analyze_sol.py`, `make_figures_and_tables.py`.
- `data/` — `delta05_scan.csv`, `delta05_convergence.csv`, `delta05_grid_spreads.csv`, `fits_summary.json`, `comp_vs_incomp.csv`, `delta10_scan.csv`, `linear_d05_verified.csv`, `axis_*.csv`, `xmid_*.csv`, and `solutions/*.bin` (all 48 binary snapshots, including all `L = 27.5, 27.60, 27.70, 28.0`, and conformal Möbius files).
- `fig1_hmid_and_j_vs_L.png`, `fig2_convergence_and_scaling.png`, `fig3_sheet_collapse_and_comp.png` — figures generated directly from `data/solutions/*.bin`.

## Quick Verification (No Solver Rerun Needed)

```bash
# Independent 3x-oversampled spectral check on headline binary solutions
python3 code/analyze_gen.py --ov 3 \
  data/solutions/sym_L26_56_81_36_a88.bin \
  data/solutions/sym_L27_56_81_36_a90.bin \
  data/solutions/sym_L27p25_56_81_36_a90.bin \
  data/solutions/sym_L27p5_56_81_36_a90.bin \
  data/solutions/sym_L27p70_48_65_32.bin \
  data/solutions/sym_L27p70_56_81_36_a90.bin \
  data/solutions/sym_L28_48_65_32.bin

# Rebuild all CSV/JSON tables and figures from packaged data/solutions/*.bin
python3 code/make_figures_and_tables.py
```

Full compilation, unit tests (`-testgrad`, `-testhv`), and continuation commands for regenerating every binary snapshot are given in `solution.md` (*Exact Reproduction Commands*).
