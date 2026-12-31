# PC-002025: Pairing Pressure and Gap Beyond the Leading Hierarchy in High-Isospin QCD

Reproducible code, data, plots, and writeup for the $T = 0$, $\mu_B = 0$, finite-$\mu_I$ ($\mu_u = -\mu_d = \mu = \mu_I^{\rm NPLQCD}/2$, $N_c = 3$, $N_f = 2$ massless flavors) pairing gap and pressure study in `solution.md`.

## Summary of Main Results

1. **Cutoff-independent complete 6-function $O(4)$-regulated covariant Landau-gauge 1-loop HDL 2PI CJT Eliashberg calculation** (solving coupled $(A_\pm, \xi_\pm, \Delta_\pm)$ including the spatial self-energy $\Sigma_v$ and off-Fermi-surface $P_L^{0i}$ kernels, with $W_\Lambda(K) = [1 + (K/\Lambda)^8]^{-1}$, vacuum $Z_2 = 1$ to $0.014\%$ on refined grid / $0.22\%$ on production grid, and exact 2PI stationarity $|P_{\rm full} - P_{\rm stat}|/P_{\rm SB} \approx 3\times 10^{-11}$):
   - **UV-cutoff & regulator independence at $g = 2.0$:** $\delta P/P_{\rm SB} = +0.01616, +0.01668, +0.01691, +0.01687, +0.01688$ for $\Lambda/\mu = 6, 10, 20, 30, 60$ ($\le 0.24\%$ variation over $20\text{--}60\mu$), $+0.01697 / +0.01691 / +0.01677$ for $p = 6, 8, 12$, and $+0.01673\text{ to }+0.01697$ for vacuum-subtracted rectangular boxes across aspect ratios $(10,20), (30,60), (20,20), (20,10)\mu$; 4-grid discretization convergence is within $0.82\%$ through $(68, 48, 80, 64)$, and weak-coupling validation extends down to $g = 0.5$.
   - **Physical gap and pairing pressure at $\mu_I^{\rm NPLQCD} = 2.0\text{ GeV}$ ($X = 1$, 3-loop $N_f = 3\to 5$ $\overline{\rm MS}$ $\alpha_s(M_Z) = 0.1180$):** $\Delta_{\rm pole} = 65.2\text{ MeV}$ ($\delta P/P_{\rm SB} = 0.0144$, $v_F = 0.752$) with gapped quark-loop screening and $77.2\text{ MeV}$ ($\delta P/P_{\rm SB} = 0.0219$) with running $\alpha_s(Q)$ ($Q_{\rm IR} = 0.65\text{ GeV}$), still $\sim 5.7\times$ smaller than Son's $J = 0$ weak-coupling gap ($370.5\text{ MeV}$).
   - **Comparison with NPLQCD (`arXiv:2406.09273`, `publish_data.h5`, 2000 bootstraps):** Within this 1-loop HDL 2PI CJT truncation, self-consistent pairing does not materially extend quantitative agreement with lattice QCD: at $X = 1$, the lowest $\mu_I^{\rm NPLQCD}$ with diagonal RMS pull $\le 1\sigma$ moves only from $3.0\text{ GeV}$ (ungapped NNLO pQCD, RMS $= 1.009$ at $2.8\text{ GeV}$) to a cutoff-stable $2.8\text{ GeV}$ (`HDL_2D_gapped` RMS $= 0.9681, 0.9677, 0.9676$ for $\Lambda/\mu = 10, 20, 30$), while correlated $p_{\rm SVD} \ge 0.05$ remains at $2.8\text{ GeV}$ and $X \in [0.5, 2]$ band RMS $\le 1\sigma$ remains at $2.4\text{ GeV}$. Pairing accounts for only $3\text{--}7\%$ of the $+0.390$ excess over NNLO pQCD at $\mu_I = 2.0\text{ GeV}$.

2. **Sharp three-momentum cutoff ($|\mathbf{p}|, |\mathbf{q}| < \Lambda$) and $\overline{\rm MS}$ audit of `arXiv:2403.18010` Eqs. (52)–(54) / Table 1 and `arXiv:2610.25882` Eqs. (40)–(42):**
   - Explicit $24\times 24$ (color$\times$flavor$\times$Dirac) and $48\times 48$ (Nambu$\times$color$\times$flavor$\times$Dirac) traces (`verify_24x24_traces()` in `rjb_exact_2loop.py`) and independent Feynman-gauge $Z_\psi$ RG cancellation confirm an omitted flavor factor $N_f = 2$ between Line 2 and Line 3 of `2403.18010` Eq. (52) (`Line 2 / Line 3 = 2.000000`, max dev $4.9\times 10^{-16}$) and between Eq. (40) and Eq. (42) of `2610.25882`.
   - Fitting all 12 parameters of Eq. (54) with the same sharp three-momentum cutoff $|\mathbf{p}|, |\mathbf{q}| < \Lambda$ yields the cutoff-normalization-invariant coefficient $c_{2,3} = -8.018\times 10^{-5}$ (analytic $-2/(16\pi^2)^2 = -8.020\times 10^{-5}$, universal across sharp 3D, sharp 4D, and $\overline{\rm MS}$ with $\mu_{\rm ren} = \Lambda$), $21.2\times$ smaller than Table 1's $-0.0017(1)$ ($10.6\times$ smaller restoring $N_f = 2$), with sharp-3D $c_{2,1} = -4.008\times 10^{-5}$ (literal Eq. 52) or $-8.016\times 10^{-5}$ (vacuum tadpoles dropped) and $c_{1,0}, c_{2,0}, c_{2,2}$ $900\text{--}1700\times$ smaller than Table 1. General covariant gauge $\xi$ $8\times 8$ traces (`verify_gauge_invariance_c23()`) show $(16\pi^2)^2 c_{2,3}^{\rm cross}(\xi) = -2\xi$ and $c_{2,3}^{\rm anom}(\xi) = +(6 + 2\xi)$, summing to gauge-invariant $+6$; because $c_{2,3} \neq 0$ in Feynman gauge, Eq. (52) alone does not define a cutoff-normalization- or scheme-independent $\gamma_1^{(2)}$.

3. **Exact 2PI $\mathcal{O}(g)$ condensation-pressure prefactor ($\Delta_*$ vs $\Delta_{\rm pole}$):**
   - In the pure 2PI Son-log limit, $\delta P = \frac{N_c}{2\pi^2}\mu^2 \Delta_*^2(1 - g/6 + \mathcal{O}(g^2)) = \frac{N_c}{2\pi^2}\mu^2 \Delta_{\rm pole}^2(1 + g/6 + \mathcal{O}(g^2))$, confirming the $+g/6$ factor of `2312.11443` Eq. (92), `2406.09273` Eq. (9), and `2508.19728` Eq. (143) ($b_{-1} = -3\pi^2/2 \implies 1 - b_{-1} g/(9\pi^2) = 1 + g/6$) when expressed in terms of the physical pole gap $\Delta_{\rm pole} = Z(\Delta_{\rm pole})\Delta_*$, while $1 - g/6$ applies in terms of the unrenormalized Fermi-surface gap function $\Delta_* \equiv \Delta(0,\mu)$.

## Files

- `solution.md`: complete writeup, tables, and derivations.
- `result.json`: structured summary of claims, verification, and open items.
- `eliashberg_2d.py`: 1D exact-HDL covariant Landau-gauge Eliashberg solver and exact angular kernels.
- `full_2d_and_lattice.py`: 3-loop $\overline{\rm MS}$ RK4 $\alpha_s(Q)$, NNLO ungapped baseline, explicit $8\times 8$ Dirac–Nambu kernel check (`verify_8x8_cjt_kernels`), vacuum Landau-gauge $Z_2$ check (`verify_vacuum_z2`), and complete 6-function $O(4)$-regulated 2D HDL 2PI CJT solver.
- `rjb_exact_2loop.py`: sharp 3D-cutoff and $\overline{\rm MS}$ evaluators of `2403.18010` Eq. (52) / `2610.25882` Eq. (40), 12-parameter Eq. (54) fitter, explicit $24\times 24$/$48\times 48$ trace and $Z_\psi$ RG check (`verify_24x24_traces`), direct real-axis 3D quadrature check including literal Eq. (52) numerator (`verify_direct_real_axis_3d`), 4-regulator Fermi-surface residue check (`verify_fs_residues`), and general covariant gauge $\xi$ $8\times 8$ trace check (`verify_gauge_invariance_c23`).
- `bootstrap_utils.py`: NPLQCD `publish_data.h5` loader, correlated SVD $\chi^2$, and exact $\ln\mu$ thermodynamics.
- `run_all_pc002025.py`: master driver reproducing `results_data.json`.
- `make_plots.py`: regenerates `fig1_eos_comparison.png`, `fig2_gap_and_audits.png`, and `fig3_cutoff_and_ggb_audit.png` from `results_data.json`.
- `results_data.json`: full numerical output dataset.

## Reproduction

Download `publish_data.h5` from `https://arxiv.org/src/2406.09273v3/anc/publish_data.h5`, then run (~25 min on 1 CPU core):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  NPLQCD_H5=/path/to/publish_data.h5 \
  python3 -u run_all_pc002025.py && \
OMP_NUM_THREADS=1 python3 make_plots.py
```

Fast standalone checks of the $24\times 24$/$48\times 48$ traces, sharp-3D Eq. (54) fit, and $8\times 8$ CJT kernels:

```bash
python3 rjb_exact_2loop.py
python3 full_2d_and_lattice.py
```
