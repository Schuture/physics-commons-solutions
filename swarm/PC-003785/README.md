# PC-003785: Boundary Bias in Simulations of Inflation from Strongly Inhomogeneous Initial Data

This folder contains the full-GR code, reproducible scripts, numerical data, figures, and technical writeup addressing open problem **PC-003785** (*Do periodic boundaries bias simulations of inflation from strongly inhomogeneous data?*).

## Summary of Main Result (`partial`)

Comparing **matched** single-lump inflaton initial data across asymptotically flat (`AF`), asymptotically homogeneous expanding (`FLRW`), and compact/periodic (`PER_EQ` closed $S^3$ in 1+1D; Cartesian three-torus `T3` in 3+1D) boundaries using the peak-matched $L_4$ floor $\phi(x) = [(\phi_0^4 - \phi_{\rm bg}^4)G(x)^4 + \phi_{\rm bg}^4]^{1/4}$ (matching the core lump profile and curvature to $O((\phi_{\rm bg}/\phi_0)^4) < 10^{-3}$ while transitioning smoothly to $\phi_{\rm bg}$):

- **3+1D octant pure-Cartesian BSSN (`tierb/`):** For $V = \frac12 m^2\phi^2$ ($\phi_0 = \phi_{65} = 3.194185$, $\phi_{\rm bg} = 0.55$ on `FLRW`/`T3`) and single $\ell = 2$ lumps ($c/a \in \{0.5, 1.0, 2.0\}$) in the $\epsilon = 0, \psi = 1$ data family—where only scalar momentum $\Pi = 0$ and free transverse-traceless shear $A_{ij}^{\rm TT} = 0$ vanish initially, while non-uniform mean curvature $K$ induces substantial longitudinal shear $A_{ij} \neq 0$ ($\max\sqrt{A_{ij}A^{ij}} \in [0.82, 1.20]$ near $R_{\rm vol}^{(60)}$, with $K_{\rm bg} = 0$ on `AF`, $-0.517$ on `FLRW`, and $-0.85$ to $-0.96$ on `T3`)—the fixed-time ($t = 4.0$), $O(\Delta x_0^4)$ origin-extrapolated 60 e-fold proper-volume radius threshold $R_{\rm vol}^{(60)}$ at $48^3$ agrees to **sub-percent** across all three boundaries:
  - **Oblate ($c/a = 0.5$):** `AF = 5.7147`, `FLRW = 5.7053` (`AF/FLRW = +0.17%`), `T3 (L=14) = 5.6651` (`T3/FLRW = -0.70%`).
  - **Spherical ($c/a = 1.0$):** `AF = 5.0540`, `FLRW = 5.0512` (`AF/FLRW = +0.06%`), `T3 (L=14) = 5.0464` (`T3/FLRW = -0.10%`).
  - **Prolate ($c/a = 2.0$):** `AF = 5.4742`, `FLRW = 5.4741` (`AF/FLRW = +0.00%`), `T3 (L=14) = 5.4527` (`T3/FLRW = -0.39%`).
  Both the `AF`-versus-`FLRW` (`0.00%` to `+0.17%`) and `T3`($L=14$)-versus-`FLRW` (`-0.70%` to `-0.10%`) shifts are sub-percent and unresolved at current resolutions. Quoted 3+1D shifts include the constraint-induced differences in exterior longitudinal shear $A_{ij}$ and mean curvature $K_{\rm bg}$ between boundaries.
- **1+1D spherical isotropic-gauge constrained GR (`gr1d_iso_sph.cpp`):**
  - For $V = \frac12 m^2\phi^2$ with matched $\Pi_0 \in [-0.15, +0.30]$, `AF`, matched `FLRW`, and `PER_EQ` ($L=12$) agree to $\le 0.74\%$ in $\sigma_{\rm prop}^{(60)}$ (at $\Pi_0 = 0$, fixed $t=4.0, N_r=900$: `AF = 5.0590`, `FLRW (L4) = 5.0496` [`-0.19%`], `FLRW (L6, L8) = 5.0543` [`-0.09%`], `PER_EQ = 5.0684` [`+0.19%`]).
  - In the well-resolved York-scaled shear family ($\sigma = 4.0, \epsilon = 0.02, A_0 \in [-0.50, +0.50]$, $t = 2.0, N_r = 900$), `AF`, `FLRW`, and `PER_EQ` agree within `0.06–0.17` e-folds at matched $\sigma_{\rm prop}$.
  - For the Starobinsky plateau ($\phi_0 = \phi_{65} = 1.099465$, $\phi_{\rm bg} = 0.1$) at fixed late time $t = 4.0$, `AF` and matched `FLRW` give identical 60 e-fold thresholds (`7.5586` vs. `7.5586`, `0.00%` shift), with `PER_EQ` giving `7.5039` ($L=10$) and `7.5664` ($L=20$).
- **Correction from earlier drafts:** Earlier drafts used an additive FLRW profile $\phi_{\rm bg} + (\phi_0 - \phi_{\rm bg})G(x)$, which shrank the lump amplitude by $17.2\%$ ($3.194 \to 2.644$) and produced an artificial $9\text{--}11\%$ `AF`-vs.-`FLRW` shift (and $8\text{--}10$ e-fold shear-scan gap), alongside unconverged cell-center/stopping-time `T3/FLRW` shifts (`+2.0%` to `+2.7%`). Those claims have been withdrawn. The periodic causal-origin question remains open.

## Files and Reproduction

- **Main report & metadata:** `solution.md`, `result.json`, `tierb/tierb_summary.md`.
- **Tier A (1+1D spherical):**
  ```bash
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u run_pc003785.py
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u run_causal_conv.py
  ```
  Generates `results.json`, `eps_crit_fig2.csv`, `fig9_af60.csv`, `profile_sensitivity.csv`, `pi_thresholds.csv`, `shear_scan.csv`, `shear_scan_sig4.csv`, `starobinsky_scan.csv`, `causal_connection.csv`, `causal_convergence.csv`, `convergence.csv`, and `fig1`–`fig3`.
- **Tier B (3+1D octant BSSN, inside `tierb/`):**
  ```bash
  OMP_NUM_THREADS=2 python3 -u run_tierb_id_audit.py
  OMP_NUM_THREADS=2 python3 -u run_tierb_thresh_conv.py
  OMP_NUM_THREADS=2 python3 -u run_tierb.py
  python3 plot_tierb_rev.py
  ```
  Generates `tierb_initial_shear_K.csv`, `tierb_matched_profile_check.csv`, `results_tierb_thresh_conv.json`, `tierb_thresh_conv_{runs,summary}.csv`, `results_tierb.json`, `tierb_{af60,matched_Rvol3_n48,thresholds,box_t3,convergence}.csv`, and `fig4`–`fig6`.
