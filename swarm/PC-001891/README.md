# PC-001891: Specific heat and four-point susceptibility in 3D frustration-limited domain models

**Partial result** — full derivations, tables, and discussion are in [`solution.md`](solution.md), and the structured summary is in [`result.json`](result.json).

## Result

For the three-dimensional Tarjus–Kivelson–Nussinov–Viot (TKV) frustration-limited domain mosaic with volume weighting, independent Poisson switching, $\kappa = 1$, and zero barrier shift ($m_{\rm sh} = 0$), let $X = \ln(\tau_\alpha/\tau_\infty)$, $\epsilon = 1 - T/T^*$, and let $c_{\rm tot}$ be the total heat capacity. Because the domain-size distribution gives $\ln\tau$ a spread growing as $W \propto X^{1/2}$, the limiting **fixed-$K$ temperature slopes** $d\ln Y/d\ln X$ for $Y = (\chi_{4,\rm coop}^\star,\, c_{\rm tot}\chi_{4,\rm therm}^\star)$ (the cooperative peak and $c_{\rm tot}$ times the thermal peak) are:

- **KKT** ($\nu = 2/3$): **$(1/4,\; 1/4)$**
- **3D Coulomb strain** ($\nu = 0.6301,\ \eta = 0.0363$): **$(-0.135303,\; -0.201188)$**

These limits are taken as $T \to T^*$ from below using progressively smaller frustration $K \to 0$ across successive temperature intervals so that the barrier $\Delta E^*/T$ tends to infinity (with characteristic domain size $L^*$ much larger than the correlation length $\xi_0$, $L^*/\xi_0 \gg 1$). At any fixed nonzero $K$, the barrier vanishes as $T \to T^*$.

Key consequences and companion model results:

- **Coulomb-strain peak trend:** In the large-barrier scaling regime, the Coulomb-strain $\chi_4$ peak decreases slowly with $X$ (measured summed-peak slope $-0.139820$ over $\epsilon = 10^{-6}$ to $2\times 10^{-6}$).
- **KKT thermal-to-cooperative ratio:** At fixed $T$, both KKT peak heights carry the same explicit $K^{-1}$ factor, so their ratio depends on $c_{\rm tot}$ and the chosen amplitudes rather than growing as $K^{-1/2}$. At $T/T^* = 0.999$, lowering $K$ over six decades (from $1.001 \times 10^{-10}$ to $1.001 \times 10^{-16}$) changes the separate-peak ratio from $0.962$ to $1.014$ and the summed-peak thermal fraction $\mathcal R$ from $0.490$ to $0.503$.
- **Heat capacity and RFOT baseline:** In the chosen heat-capacity prescription, frustration raises the bulk contribution $c_{\rm bulk}$ for KKT and lowers it for Coulomb strain. The RFOT comparison (exponents $\theta = \psi = 2$) is a single-size estimate.
- **Large-$N$ spherical model and Hartree benchmark (Level 2):** The 3D Coulomb-frustrated spherical model yields closed-form avoided-criticality scaling functions for $c_v$ and the static Gaussian four-point plateau $\chi_4^{\rm G}(\infty)$, with two-time conditioning on the endpoint norms only and a corresponding static energy-covariance bound. The near-shell scalar Brazovskii Hartree coexistence reduction gives a bare Ising disordered-side benchmark at the ordering temperature $T_{\rm DO}$ of $\chi_4^{\rm G}(T_{\rm DO}^+) = 5.5568$, $c_v(T_{\rm DO}^+) = 0.4237$ (ratio $13.1136$).
- **3D lattice Monte Carlo (Level 3):** The archived lattice dataset comprises 151 summarized runs and 9 full lag curves across 3D Coulomb-frustrated and unfrustrated Ising (97 runs, 6 curves), 5-state clock (23 runs, 1 curve), and weakly first-order 3-state Potts (31 runs, 2 curves) models. In the Coulomb-frustrated Ising swap series, the log–log slope of the spin-overlap plateau $\chi_{4,\infty}^{(Q)}$ against the structure-factor maximum $S_{\max}$, $d\ln\chi_{4,\infty}^{(Q)} / d\ln S_{\max}$, is $0.88$–$1.12$ for frustration $Q = 0.005$–$0.20$ versus $0.52$–$0.53$ at $Q = 0$ ($L = 16, 20$). Across the frustrated Ising inverse-Laplacian Coulomb (`lap`) series, the peak-wavevector mode decays close to exponentially on average (series-mean stretching exponent $0.96$–$1.05$).
- **What remains open:** These model comparisons with unfrustrated ordering do not identify the local geometry (icosahedral versus crystal-compatible) of an off-lattice 3D molecular liquid. Constant-pressure $c_p(T)$, off-lattice 3D liquid tests with independently measured local order, and simulated 3D models with activated non-exponential domain dynamics remain open.

### Level 1 asymptotic and final-window slopes

Put $C = \max_t \chi_{4,\rm coop}(t)$, $H = \max_t \chi_{4,\rm therm}(t)$, $S = \max_t \chi_4(t)$, and $s_Y = d\ln Y/d\ln X$ at fixed $K$. The measured columns evaluate the final window $\epsilon = 1 - T/T^* \in [10^{-6}, 2\times 10^{-6}]$ with unit barrier/surface amplitudes ($b = B_0 = 1$) and initial barrier $\Delta E^*/T = 10^{10}$.

| Strain law | Limiting $(s_C,\, s_{c_{\rm tot}H})$ | Measured $s_C$ | Measured $s_{c_{\rm tot}H}$ | Measured $s_H$ | Measured $s_S$ |
|---|---|---:|---:|---:|---:|
| KKT ($\nu = 2/3$) | $1/4,\; 1/4$ | $0.250000$ | $0.250000$ | $0.250001$ | $0.250000$ |
| Coulomb ($\nu = 0.6301, \eta = 0.0363$) | $-0.135303,\; -0.201188$ | $-0.135303$ | $-0.201188$ | $-0.146439$ | $-0.139820$ |

## Contents

- `solution.md` — full analytical derivations, tables, Figure 1, and scope discussion.
- `result.json` — machine-readable claim, verification summary, and open questions.
- `report.md` — concise summary of the revision, verification checks, and open questions.
- `level1_fld_mosaic.py` — Level 1 size-distributed FLD mosaic quadrature and single-size RFOT comparison; writes `data/level1_data.json`.
- `verify_level1.py` — independent Level 1 check using log-lifetime adaptive quadrature, finite-difference heat capacities and fixed-lag derivatives, derivative-free peak optimization, profile checks, and five-temperature fixed-$K$ fits ($K = 10^{-22}$).
- `verify_grid.py` — optional direct integration in dimensionless domain size $x = L/L^*$ across all 36 finite grid points and global refinement check over all 60 records.
- `plot_level1.py` — regenerates `data/mosaic_profiles.png` (Figure 1).
- `level2_spherical.py` — Level 2 3D Coulomb-frustrated spherical scaling, finite-cutoff tail subtraction, Gaussian two-time sampling check, and Brazovskii Hartree coexistence constants; writes `data/level2_data.json`.
- `coulomb_mc.cpp`, `potts3d.cpp` — C++17 Monte Carlo programs for 3D Coulomb-frustrated Ising/clock and 3-state Potts models.
- `analyze_all.py` — analyzes `data/mc_summary.json` (151 runs) and audits the 9 saved lag curves in `data/curves/`.
- `replay_curves.py` — lists or replays the 9 archived Monte Carlo curves from their saved seeds.
- `run_all.sh` — compiles the C++ codes and runs Levels 1–3 (`--smoke` adds three short simulations).
- `data/` — generated Level 1–2 datasets, Figure 1, 151-run MC summary, and 9 full lag curves.

## Reproduction

Level 1 alone requires only Python with NumPy and SciPy (plus Matplotlib for `plot_level1.py`):

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 level1_fld_mosaic.py
python3 verify_level1.py
python3 verify_grid.py      # optional direct size-coordinate and global refinement check
python3 plot_level1.py      # optional Figure 1 regeneration
```

To compile the C++17 lattice codes and run Levels 1–3 together (with three short Monte Carlo smoke tests), then optionally replay all nine archived Monte Carlo lag curves from their saved seeds:

```bash
bash run_all.sh --smoke
python3 replay_curves.py --all
```
