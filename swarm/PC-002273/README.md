# PC-002273: Primordial Black Hole Production in Strongly Supercooled First-Order Phase Transitions

Numerical pipeline, verification datasets, figures, and technical report ([`solution.md`](solution.md)) for open problem **PC-002273** (*partial result*, strictly scoped to the voxel-resolved regime $\beta/H_V \ge 2.5$).

## Overview

This folder implements a three-stage pipeline combining multi-bubble false-vacuum domain (FVD) statistics in an expanding FLRW background with dynamical 1D spherical GR–scalar–radiation collapse:

1. **Stage 1 — 3D Poisson–Boolean Multi-Bubble FVD Monte Carlo (`fvd_mc.cpp`):**
   - Evolves the coupled FLRW background **with vacuum-to-radiation energy conversion** ($\tilde\rho_v = F(t) = e^{-I(t)}$, $d\tilde\rho_r/dt + 4H\tilde\rho_r = -d\tilde\rho_v/dt$, `arXiv:2305.04924` Eq. 12; `vac_conv=1` default) forward in $N = \ln a$ from early radiation domination ($a_0 = 10^{-6}$), giving $H_s = 0.505\text{–}0.613$ and $a_s H_s = 0.908\text{–}0.937$ across $\beta/H_V = 2.5\text{–}5.0$ ($\alpha_p = 100, I_s = 4.6, v_w = 1$).
   - Stratified Palm importance sampler with a 1-Lipschitz adaptive octree for continuous core volume $V_{\rm core}(C, R_0)$ and inscribed radius $R_{\rm in}$, gyration semi-axes $(a \ge b \ge c)$, and exact logarithmic shrinking-4-volume survival exponents $I_{\rm int}(C; \Delta t)$ (`log10_n_density` and `I_int_*` stored directly in log space to prevent underflow).
2. **Stage 2 — 1D Spherical GR + Quartic Scalar + Radiation + $\Gamma_\phi$ (`gr_fvd.cpp`):**
   - Evolves the Misner–Sharp / 3+1 system with quartic scalar potential (`arXiv:2601.21878v2` Eq. 9), ideal radiation fluid ($w = 1/3$), covariant scalar-to-radiation transfer $Q_\nu = -\Gamma_\phi(u^\alpha\partial_\alpha\phi)\partial_\nu\phi$, $1+\log$ Bona–Massó slicing, and Berger–Oliger AMR (with exact origin restriction).
   - Uses a non-singular $(B E_{\rm fl}, B S_{r,\rm fl})$ 5th-order Shu–Osher WENO5-Z + LLF relativistic fluid scheme (`fluid_hrsc=1` default, exact at $r = 0$) and strongly hyperbolic momentum-constraint damping ($\mathcal{C}_2 = U' + B\Gamma(K + 2U/R) - 4\pi B R S_r$) under $1+\log$ slicing, preserving 4.33–4.43th-order convergence on `arXiv:2601.21878v2` while eliminating near-origin numerical artifacts at late times.
   - Establishes a stopping-time-independent $\alpha_{\rm sc} = 100$ boundary: clean dispersal for $r_i \le 0.30$ (verified through $t = 20$ at $N = 3000$, $t = 8$ at $N = 6000$, $t = 12$ at `max_refine=2`, and automatic finite-time dispersal exit at $t = 4.10\text{–}5.19$ for $\Gamma_\phi = 0.5$), clean Type A collapse for $r_i \ge 0.31$ (verified at $N = 3000$ and $N = 6000$), and Type B collapse for $r_i \ge 1.00$.
3. **Stage 3 — Log-Space PBH Abundance Convolution (`compute_fpbh.py`):**
   - Combines Stage 1 ensembles with filtered Stage 2 collapse maps strictly in log space (`logsumexp`, no `lp < -600` discard cut or `-999` underflow placeholder, with $\Delta t_{H_V} = \Delta t_{{\rm AH},H_s}/H_s$), reporting `nan` (`none sampled`) when zero cavities satisfy a criterion.

## Headline Results ($\alpha_p = 100, I_s = 4.6, v_w = 1$, Coupled Background `vac_conv=1`)

Because multi-bubble FVDs are strongly elongated ($\langle R_{\rm eq}/R_{\rm in}\rangle_{\rm mw} = 2.60\text{–}3.20$, $\langle c/a\rangle_{\rm mw} = 0.347\text{–}0.385$), mapping 3D cavities onto 1D spherical-GR thresholds yields an **approximate two-prescription sensitivity range** rather than a rigorous upper or lower bound on true 3D collapse. All values below are $\log_{10}\beta_s$ ($\log_{10}\beta_{\rm ref} = \log_{10}\beta_s + 0.500$ at $t_{\rm ref} = 10\,t_s$; $\log_{10}f_{\rm PBH}^{10^6\text{ GeV}} = \log_{10}\beta_s + 15.2342$):

| $\beta/H_V$ | $H_s$ | $a_s H_s$ | Optimistic `R_eq` + $P_{\rm surv}$ | $c/a \ge 0.5$ | Conservative `R_in` + $P_{\rm surv}$ (finite) | `ESS_b` (`R_eq`) | $n_{\rm coll}^{R_{\rm in}}$ (`ESS`) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2.5 | 0.505 | 0.937 | **$-4.65$** | $-5.61$ | **$-24.10$** | 48.4 | 2629 (1.01) |
| 3.0 | 0.530 | 0.926 | **$-5.03$** | $-6.00$ | **$-32.28$** | 58.8 | 2836 (3.02) |
| 4.0 | 0.575 | 0.913 | **$-5.88$** | $-6.66$ | **$-48.21$** | 49.3 | 2386 (1.00) |
| 5.0 | 0.613 | 0.908 | **$-7.14$** | $-7.88$ | **$-73.44$** | 20.5 | 2327 (1.01) |

Key parameter trends at $\beta/H_V = 3.0, I_s = 4.6$:
- **Wall velocity ($v_w = 1.0 \to 0.9 \to 0.7$, $\alpha_p = 100$):** `R_eq` drops $-5.03 \to -5.82 \to -9.93$; finite `R_in` drops $-32.28 \to -46.82 \to -114.95$ ($n_{\rm coll} = 2770$).
- **Supercooling ($\alpha_p = 100 \to 10 \to 3 \to 1$, $v_w = 1$):** strictly monotonic decrease in both `R_eq` ($-5.03, -5.80, -6.56, -10.11$) and `R_in` ($-32.28, -39.18, -53.44, -91.95$).
- **Covariant scalar-to-radiation transfer ($\Gamma_\phi$):** in the `arXiv:2601.21878v2` near-threshold benchmark ($V_F = 10^{-5}$), raising $\Gamma_\phi/H_i$ from $0$ to $0.5$ converts a Type A collapse ($M_{\rm AH}/M_H = 0.491$) into a Type B collapse ($1.670$, a $3.4\times$ mass boost).

Low-$\beta/H_V$ runs ($\beta/H_V \in \{1.5, 2.0\}$) are segregated as diagnostics in [`solution.md`](solution.md) Section 3.5 due to mild volume-budget overcounts (`sum_nV_over_F = 1.10–1.28`).

## Repository Contents

- [`solution.md`](solution.md) — Full technical write-up, equations, verification tables, origin-constraint audit, and caveats.
- [`result.json`](result.json) — Structured claim, verification summary, and open problems.
- [`fvd_mc.cpp`](fvd_mc.cpp) — Stage 1 coupled-background 3D Poisson–Boolean FVD Palm Monte Carlo solver.
- [`gr_fvd.cpp`](gr_fvd.cpp) — Stage 2 1D spherical GR + quartic scalar + radiation + $\Gamma_\phi$ solver.
- [`compute_fpbh.py`](compute_fpbh.py) — Stage 3 log-space abundance convolution, threshold tables, and literature comparisons.
- [`make_figures.py`](make_figures.py) — Reproduces all four summary figures from `data/`.
- `data/` — Saved GR tables (`gr_conv.csv`, `gr_2601_bench.csv`, `gr_supercooled.csv`, `gr_thresholds.csv`, `gr_origin_audit.csv`, `gr_dispersal_trace.csv`), MC validation and scan tables (`mc_box_val.csv`, `mc_is_conv.csv`, 16× `mc_scan_*.csv` + `mc_islands_*.csv`), and Stage 3 outputs (`fpbh_summary.csv`, `fpbh_spectra.csv`).
- `figures/` — `fig1_gr_convergence_and_gphi.png`, `fig2_mc_geometry_and_conv.png`, `fig3_fpbh_mass_function.png`, and `fig4_origin_audit_and_dispersal.png`.

## Reproducing Results

Requirements: `g++` (C++17 with OpenMP) and Python 3 (`numpy`, `matplotlib`).

```bash
export OMP_NUM_THREADS=2
g++ -O3 -fopenmp -std=c++17 gr_fvd.cpp -o gr_fvd
g++ -O3 -fopenmp -std=c++17 fvd_mc.cpp -o fvd_mc

# Stage 2: stopping-time-independent alpha_sc=100 dispersal vs Type A collapse
./gr_fvd tag=sc_a100_r0.25 init_mode=1 alpha_sc=100 phi_T=0.05 lam=4 ri=0.25 rmax=6 l_wall=0.06 N=3000 max_refine=1 slicing=1 n_bm=0.5 fluid_hrsc=1 tmax=20.0 post_ah_time=0.0
./gr_fvd tag=sc_a100_r0.30 init_mode=1 alpha_sc=100 phi_T=0.05 lam=4 ri=0.30 rmax=6 l_wall=0.06 N=3000 max_refine=1 slicing=1 n_bm=0.5 fluid_hrsc=1 tmax=20.0 post_ah_time=0.0
./gr_fvd tag=sc_a100_r0.31 init_mode=1 alpha_sc=100 phi_T=0.05 lam=4 ri=0.31 rmax=6 l_wall=0.06 N=3000 max_refine=1 slicing=1 n_bm=0.5 fluid_hrsc=1 tmax=5.0 post_ah_time=0.0

# Stage 1: coupled-background MC example (beta/H_V=5.0, vac_conv=1, log-space I_int)
./fvd_mc mode=is beta_H=5.0 alpha_p=100 vac_conv=1 I_s=4.6 v_w=1.0 n_samp=900 max_dump=900 M_loc=51 R_pad_fac=8.0 edges=0.05,0.13,0.22,0.338,0.395,0.52,0.75,1.06 seed=303 dump=data/mc_islands_b5.0_a100_Is4.6.csv > data/mc_scan_b5.0_a100_Is4.6.csv

# Stage 3: regenerate gr_thresholds.csv, fpbh_summary.csv, fpbh_spectra.csv, and all 4 figures
OMP_NUM_THREADS=1 python3 compute_fpbh.py
OMP_NUM_THREADS=1 python3 make_figures.py
```
