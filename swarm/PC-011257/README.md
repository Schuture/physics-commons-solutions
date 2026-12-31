# PC-011257: Conditional Two-Sided Bounds on the Comoving Lepton-to-Ion Ratio in Gamma-Ray-Bright Blazar Jets

Reproducible offline analysis and solution for open problem **PC-011257** (*Lepton-to-ion number ratio in gamma-ray-bright blazar jets*).

## Reproduction

Run the entire physics unit-test suite (Tests A–L) and full analysis pipeline offline on 1 CPU core (~250 s):

```bash
bash run_all.sh
```

Cleaned input tables and SHA-256 provenance live in `data/`; all generated tables, JSON summaries, and publication figures are written to `outputs/` and `figures/`.

## Summary of Main Results

All bounds are expressed in terms of $\xi/A$ (where $\xi \equiv (n'_{e^-} + n'_{e^+})/n'_i$ is the total comoving lepton-to-ion number ratio and $A$ is the mean ion mass number; intrinsic optical circular polarization constrains $\xi/Z = 1/(1-2f)$) and use strictly matched **two-sided** jet powers, conditional on the published one-zone SED fits, cold ions (plus fitted relativistic protons in the lepto-hadronic sample), and stated lobe/MAD/BLR priors. No unconditional universal value of $\xi$ is claimed.

1. **Exact Compton-rocket drag & Klein–Nishina + flattened-BLR tensor (`physics.py`, `figures/fig1_kn_compton_rocket.png`):**
   - Exact ERF$\to$comoving 4-force integration recovers the Sikora et al. (1996) isotropic Thomson drag coefficient ($t_{\rm dec}^{\rm exact}/t_{\rm cool}^{\rm exact} = 3$; numerically `3.0064`), matches lab-frame Rybicki & Lightman (1979) with the $(1+\beta\beta_e\mu_e)$ number-density Jacobian to `2.61e-16`, and explains the factor-of-2 ratio to Ghisellini & Tavecchio (2010) Eq. (4) ($t_{\rm dec}^{\rm exact}/t_{\rm cool}^{\rm GT10} = 3 \times 2/3 = 2.000$, numerically `2.0088`).
   - Full Klein–Nishina scattering plus BLR flattening ($\theta_{\rm BLR} = 90^\circ \to 15^\circ$ at $r = 0.5\,R_{\rm BLR}$) relaxes the isotropic Thomson ceiling by $12.3\times$ (`0.26 -> 3.19`).

2. **Kang, Chen & Wu (2014) — 30 one-zone leptonic LSP blazars (`outputs/kang2014_per_source_bounds.csv`, `outputs/kang2014_mc_summary.json`, `figures/fig2_kang2014_per_source.png`, `figures/fig5_pr_audit_and_crossmatch.png`):**
   - Because 28/30 rows of Kang et al. Table 2 omit $1/(1+z)$ in $R = c\delta t_{\rm var}/(1+z)$, headline results lead with $(1+z)^2$-corrected two-sided jet powers spanning **Case A** (Table 2 post-processing bug only: $P_B, P_e, P_{p,0}$ divided by $(1+z)^2$) and **Case B** (SED fit also used $R_{\rm noz} = c\delta t_{\rm var}$ preserving $N_{\rm tot}$: $P_B/(1+z)^2$, $P_e(1+z)$, $P_{p,0}(1+z)$):
     - At duty cycle $f_{\rm duty} = 1$, corrected powers exceed the two-sided lobe limit even for pure pairs ($\xi\to\infty$) in **7–17/30** (Godfrey–Shabala 2013: 7 Case A, 17 Case B), **6–8/30** (Willott $f_W=10$: 6 Case A, 8 Case B), and **11–15/30** (Ineson IC: 11 Case A, 15 Case B) sources (comparison on uncorrected published Table 2 powers: 23, 14, and 24 of 30).
     - A first-principles $P_r$ radiative audit confirms Kang's SED code used $R_{\rm noz}$ (reproducing Table 2 to `0.038 dex` vs a `+2.92` slope, $r=+0.995$, at $R_z$), favoring Case B; an exact Syn+SSC+EC-IR similarity-invariant refit at $R_z$ (Case C) gives 19, 11, and 22/30 infeasible.
     - Cross-matching **23/30** overlapping blazars against Rodrigues et al. (2024)'s independent consistent fits at the exact same 151 MHz lobe powers gives **8–9/23** (GS13 and Ineson IC) and **6–7/23** (Willott $f_W=10$) infeasible at $f_{\rm duty}=1$.
     - Across the corrected Case A–Case B Monte Carlo envelope ($N_{\rm MC}=50{,}000$), the sample-median lower bound on $\xi/A$ spans **1.00** to **7.8** (Case A) or **$>96 / \infty$** (Case B, conditional finite median `96.9`).

3. **Rodrigues et al. (2024) — 324 one-zone lepto-hadronic Fermi-LAT blazars (`outputs/rodrigues2024_per_source_bounds.csv`, `outputs/rodrigues2024_summary.json`, `figures/fig3_rodrigues2024_windows.png`):**
   - Includes the fitted slow-cooling relativistic-proton power $P_{p,\rm rel} = 1.5\Gamma^2\beta L'_{p,\rm inj}$ (nonzero in 106/324 at best fit and 62/324 at $1\sigma$ min) in both the MAD14 ($P_{\rm jet} \le 14 L_{\rm disk}$) and Eddington ($P_{\rm jet} \le L_{\rm Edd}$) budgets:
     - **FSRQs (241):** MAD14 `[bound / unconstrained / infeasible]` = **`[17 / 153 / 71]`** (best fit) and **`[17 / 190 / 34]`** ($1\sigma$ min); Eddington infeasible = **`77`** (best) / **`35`** ($1\sigma$ min) (comparison omitting $L'_{p,\rm inj}$: `[17 / 207 / 17]` and `12`).
     - **BL Lacs (77, best = $1\sigma$ min):** MAD14 = **`[21 / 40 / 16]`** (`61` feasible windows); Eddington infeasible = **`9`** (`68` feasible windows; vs `2` omitting $L'_{p,\rm inj}$).
     - **Non-leptonic neutrino candidates (62, $L'_{p,\min}>0$):** MAD14 = **`[2 / 14 / 46]`** (best) / **`[1 / 26 / 35]`** ($1\sigma$ min); Eddington infeasible = **`49`** / **`36`**.
   - **Cooled steady-state KN Compton-rocket ceilings (`CR90`, H+He II BLR + IR torus):** Because Rodrigues et al. (2024) `AM³` fits are cooled steady states, all headline FSRQ Compton-drag ceilings and windows use the exact finite-volume KN-cooled steady-state electron distribution (`exact_ss_electron_distribution`, reducing drag by median `0.114×` relative to uncooled injection), reported for both dynamical-time choices:
     - **Blob crossing time $t_{\rm dyn,blob} = \Gamma R'_b/c$:** finite `CR90` median **`12.24`** (`16–84%: 3.38–65.07`, 141 finite); feasible FSRQ `MAD14 <= CR90` windows open for **`169/241`** (best fit, out of 170 MAD14-feasible) and **`204/241`** ($1\sigma$ min, out of 207 MAD14-feasible) under cold-matter+lepton inertia, and for **all `170` (best) and `207` (min)** once magnetic (`+mag`) or relativistic-proton (`+U'_p_rel`) inertia is included (Eddington: **`163` best, `204` min** matter-only; **`164` best, `206` min** with `+U'_p_rel`). Strictly two-sided bounded FSRQs (`8` at best fit and $1\sigma$ min) span wide brackets such as `PKS 2325+093` `[2.85, 116.4]`, `PKS B1319-093` `[2.09, 161.8]`, and `PKS 1329-049` `[1.48, 57.0]` (best fit).
     - **Dissipation-radius crossing time $t_{\rm dyn,diss} = R_{\rm diss}/(\beta c)$:** finite `CR90` median **`3.20`** (`0.23–66.06`, 180 finite); feasible FSRQ `MAD14 <= CR90` windows are **`123/241`** (best fit) and **`154/241`** ($1\sigma$ min) matter-only (`125` best, `157` min `+mag`; `125` best, `155` min `+U'_p_rel`; `127` best, `157` min `+mag+p_rel`; flattened BLR `CR30`: **`133` best, `165` min**; Eddington: **`119` best, `153` min**), with `10` strictly two-sided bounded FSRQs (e.g., `PKS 2325+093` `[2.85, 191.9]`, `PKS 2227-08` `[4.51, 217.0]` best / `[2.68, 217.0]` min).

4. **Spine–sheath two-zone polytope & optical circular polarization (`outputs/spine_sheath_example.json`, `outputs/optical_cp_bounds.csv`, `figures/fig4_envelope_and_spine_sheath.png`):**
   - Illustrative structured jet ($\Gamma_s=15, \Gamma_\ell=3, \Gamma_{\rm rel}=2.668$) yields asymptotic minima $\xi_s/A_s \ge 4.00$, $\xi_\ell/A_\ell \ge 8.00$, with mutual KN sheath drag capping $\xi_s/A_s \le 61.05$ (tightening $\xi_\ell/A_\ell \ge 8.56$).
   - Optical CP nondetections (Liodakis et al. 2022a, 2024) firmly exclude low-pair jets only in high-$B$ hadronic fits (e.g., 3C 279 at $B=43\text{ G}$: $3\sigma$ $\xi/Z \ge 7.91$, $f \ge 0.437$), not leptonic $B \sim 0.5\text{--}1\text{ G}$ fits.

## Directory Contents

- `solution.md` — full technical writeup, tables, derivations, and discussion of open degeneracies.
- `result.json` — machine-readable structured summary of claims, verification checks, and open questions.
- `physics.py` — cosmology, lobe calibrations, PL/BPL moments, exact finite-volume steady-state electron continuity solver, vectorized full-KN + log-$d^2$ BLR Compton-rocket integrator, CP & Tavecchio (2025) bounds, and unit tests (Tests A–L).
- `analyze_pc011257.py` — full analysis pipeline (Parts 1–5 + 23-blazar cross-match) and figure generator.
- `data_prepare.py` — upstream table parser and provenance builder.
- `run_all.sh` — single offline reproduction entry point.
- `data/` — cleaned offline datasets (`kang2014_lsp30.csv`, `rodrigues2024_324_clean.csv`, `provenance.json`).
- `outputs/` — all generated CSV/JSON tables and convergence audits.
- `figures/` — `fig1` through `fig5`.
