# PC-001351: Screened-Monopole Phoretic Monolayer Model for Au–Pt Janus Clustering

This folder contains the analytical derivation, C++17 particle-resolved Brownian dynamics simulator, archived simulation data, and verification scripts for our **partial result** on problem **PC-001351** (*Mechanism of dynamic clustering in fuel-driven Janus colloids*). Full details are in [`solution.md`](solution.md).

## Main Claim, Parameter Provenance, and Conditionality

Within a 2D sedimented monolayer of spherical autophoretic Janus colloids above a planar no-slip, no-flux wall in a 3D diffusing solute (far-field screened monopole chemistry), our parameters fall into three distinct categories:

1. **Measured Lyon Au–Pt single-particle & steric parameters** (Theurkauff et al. 2012; Ginot et al. 2015, 2018): radius $a = 1.1\,\mu\text{m}$, translational diffusivity $D_t = 0.21\,\mu\text{m}^2\,\text{s}^{-1}$, rotational persistence time $\tau_r = D_r^{-1} = 8.0\,\text{s}$ ($\tilde{D}_t = 1.388$), effective steric diameter $d_{\text{eff}} = 2.6\,a$, and cluster cutoff $r_{\text{cl}} = 3.1\,a$.
2. **Assumed / idealized theoretical inputs (NOT measured for Lyon Au–Pt swimmers):** idealized Anderson (1989) translational phoretic coupling $\alpha_t = 2.0$ (with $\alpha_{\text{osm}} = 0$), assumed sedimented center-to-wall height $h = 1.15\,a$, and idealized no-flux wall reflection $\Lambda_c = 1.0$.
3. **Cluster-regime calibrated parameters:** inverse chemical screening length $\kappa a = 0.20$ and weak chemo-repulsive torque $\alpha_r = -0.025$ (variant $-0.030$).

**Conditionality:** Both the finite-cluster steady state at $(\kappa a = 0.20, \alpha_r = -0.025)$ and the calibrated values of $(\kappa a, \alpha_r)$ are **strictly conditional on assuming $\alpha_t = 2.0$ and $h = 1.15\,a$**. At $N = 600, \phi = 0.09, \text{Pe} = 62.5$ with all other parameters fixed (3 seeds each, `data/batch3_sensitivity.jsonl`):
- Varying $\alpha_t = 1.0 \to 4/3 \to 1.5 \to 2.0 \to 2.5 \to 3.0$ sweeps $S_w$ from $5.87 \pm 0.02$ through $26.01 \pm 0.47$ ($33.7 \pm 2.3$ at $N=1000$, $33.2 \pm 3.5$ with periodic FFT-Ewald) to $179.3 \pm 20.6$ (individual seeds $142$–$213$, aster-polarized coarsening with $m_1 = +0.665, \mathcal{R}_\Omega = 0.29$).
- Varying assumed $h/a$ from $1.05 \to 2.00$ monotonically lowers $S_w$ from $30.8 \pm 1.5$ to $15.8 \pm 1.5$.
- Recalibrating $\kappa a = 0.20 \to 0.35$ at $\alpha_t = 3.0$ restores a nearly identical finite-cluster state ($S_w = 26.5 \pm 2.6$, $\langle N\rangle_{\ge 3} = 11.08 \pm 0.19$, $m_1 = -0.012$).

## Key Partial Matches and Residual Quantitative Mismatches

Conditional on $\alpha_t = 2.0$ and $h = 1.15\,a$, the calibrated baseline reproduces a passive fluid at $v_0 = 0$, low-density onset near $\phi \approx 3\%$, finite non-collapsing clusters across $N = 400$–$4000$ at $\phi = 0.09, \text{Pe} = 62.5$, a single-peaked truncated power-law CSD ($\gamma = 1.60 \pm 0.04$), near-isotropic perimeter orientations ($m_1 = +0.009 \pm 0.004$), and $\mathcal{R}_\Omega = 0.87 \pm 0.002$. Substantial quantitative mismatches remain:
- **Speed slope ($N \ge 3$):** Comparing directly with Theurkauff et al.'s (2012) mean size of clusters with at least three colloids (measured slope $1.6\,\text{s}/\mu\text{m}$ at $\phi = 0.05$), our matching $\langle N\rangle_{\ge 3}(v_0)$ gives slope $0.52\,\text{s}/\mu\text{m}$ over $v_0 \in [0, 4]\,\mu\text{m/s}$ and $0.31\,\text{s}/\mu\text{m}$ over active speeds $v_0 \in [1, 4]\,\mu\text{m/s}$ (3-seed confirmation: $0.49$ and $0.25\,\text{s}/\mu\text{m}$; applying a $1\,\text{s}$ kinetic-persistence filter in `data/pers_v*_csd.txt` slightly reduces the slope to $0.41$–$0.42$ and $0.22$–$0.24\,\text{s}/\mu\text{m}$, and recalibrating to $\alpha_t = 3.0, \kappa a = 0.35$ gives $0.45$ and $0.23\,\text{s}/\mu\text{m}$)—roughly one-third down to one-sixth of $1.6\,\text{s}/\mu\text{m}$. High-speed growth above $4\,\mu\text{m/s}$ rolls off sublinearly within this model (not claimed as a match to Ginot et al. 2015 Fig. 4).
- **Translational velocity variance:** Dynamic pairwise orientation correlations elevate $\mathcal{R}_v$ to $2.12 \pm 0.01$ at $\text{Pe} = 62.5$ (vs. $\sim 1.0$ experimentally).
- **High-density percolation and cutoff $N_c$:** Percolation sets in by bare $\phi \approx 0.15$ (vs. $\sim 0.50$), and $N_c = 77 \pm 11$ (vs. $\sim 35$, shifting to $49 \pm 12$ at $\alpha_r = -0.030$).
- **Untested models and experiments:** Coupled evolving 3D solute-field models (such as Mabillard et al. `arXiv:2610.26657`) are not tested here (ablation A6 slows only self-propulsion at fixed phoretic coupling), and independent two-particle measurements of $(\alpha_t, h, \kappa a, \alpha_r)$ remain open.

## Files and Reproducibility

- `solution.md`: Complete analytical derivations, convergence tables, baseline comparison, sensitivity/ablation results, and open questions.
- `result.json`: Structured summary of claim, verification, weakest steps, and open gaps.
- `sim_janus.cpp`: C++17 Brownian dynamics simulator.
- `analyze_results.py`: Analytical checks (non-circular Eq. 2 Monte Carlo, Langevin sign check, Swan–Brady RPB subspace-invariance checks, irregular-cluster analysis) and statistical summaries of `data/*.jsonl`.
- `reproduce.sh`: Run `./reproduce.sh` (~20 s) to compile, run force-kernel cross-checks, and verify all analytical checks and archived `data/` tables; run `./reproduce.sh all` to rerun all Batches 1–3 on $\le 2$ CPU cores.
- `data/`: Archived simulation outputs (`batch1_main.jsonl`, `batch2_ablations.jsonl`, `batch2_convergence.jsonl`, `batch3_sensitivity.jsonl`, `batch3_speed_seeds.jsonl`, plus `*_csd.txt`, `*_kin.txt`, and `ginot_base_s1_clusters.txt`).
