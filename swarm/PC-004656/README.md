# PC-004656: Excitations, 11A Locally Favored Structures, and CRRs Tracked Simultaneously in Three 3D Kob–Andersen Liquids

This directory contains the code, datasets, summary scripts, figures, and analysis for **PC-004656** (*Spatiotemporal link between short-time excitations, locally favored structures, and long-time cooperatively rearranging regions in supercooled liquids*), evaluated as a **partial result** on multi-seed independent-run MD ensembles of three 3D Kob–Andersen mixtures: **LJ-KA 2:1** ($\rho=1.40$), **LJ-KA 80:20** ($\rho=1.20$), and purely repulsive **WCA-KA 80:20** ($\rho=1.20$).

## Summary of Revised Findings

1. **Excitation–CRR connection (same-window vs. strictly prior, discrete vs. avalanche, gapped vs. adjacent, and species-stratified nulls):**
   - Acknowledging that Ortlieb et al. (*Nat. Commun.* **14**, 2621, 2023; `arXiv:2103.08060`, Fig. 4(d)) already reported rising excitation–CRR particle overlap upon supercooling, same-window avalanche–CRR Jaccard overlap ($J = 0.30\text{--}0.37$ vs. random $0.013\text{--}0.017$) is largely matched by single-particle mobility ($J_{\mathrm{mob}} = 0.24\text{--}0.31$) and met or exceeded by spatially clustering a mobility-matched sample ($J_{\mathrm{mob,cl}} = 0.33\text{--}0.40$).
   - Taking excitations strictly **before** the CRR displacement window $[t_s, t_s + \tau_W]$ enriches later top-5% CRRs $\sim 1.8\text{--}3.2\times$ above uniform random placement in supercooled runs (vanishing to $1.00 \pm 0.03$ at $T=1.50$).
   - Comparing observed and null values with **identical weighting** on both sides resolves three distinct behaviors:
     - **Discrete excitations in the commitment-gapped window (`gapp`, $[t_s-\tau_W-t_{\mathrm{pers}}, t_s-t_{\mathrm{pers}})$, zero frame overlap with $[t_s, t_s+\tau_W]$):** exceed the original 22-stratum *species-blind* prior-mobility null in 19/22 saved multi-seed supercooled runs for top-5% CRRs (`+5.7–5.8%` at milder state points, `+17.3%` in WCA $T=0.31$ and `+12.7%` in LJ 80:20 $T=0.455$ at $\tau_W=100$; similarly in `ex_jacc` [19/22] and fixed-displacement CRRs [19/22]). An independent 25-run verification ensemble (`data/prior_controls/`) confirms that this species-blind excess persists under identically weighted pooled estimators (21/22 runs, `+8.4–16.8%`, vs. 18/22 equal-window, `+7.8–14.7%`), and shows that it is primarily driven by small-B-particle over-representation in discrete $a=0.5\sigma$ excitations ($f_B = 0.54\text{--}0.67$ vs. $0.47\text{--}0.57$ in the species-blind null). Stratifying the prior-mobility null by species (A and B separately) eliminates the excess across four of five supercooled ensembles (`-1.3%` to `+1.6%`) and halves the deepest ensemble (`LJ 80:20 T=0.455`, `+7.3 ± 2.5%` eq-win / `+9.4 ± 0.9%` pooled), which further drops to `+2.6 ± 3.1%` (11/22 overall) under a boundary-safe box-averaged species-stratified null.
     - **Prior avalanches and self-excluded neighbors in `gapp`:** avalanche Jaccard overlap (`av_jacc`) and self-excluded neighbor enrichment (`R_nb13`) do not systematically exceed the mobility-matched null across the 22 multi-seed supercooled runs (9/22 runs each).
     - **Adjacent (`adj`) and short (`short`) prior windows:** discrete `R_ex` falls *below* the mobility-matched null in 17/22 (`adj`) and 20/22 (`short`) supercooled runs (and even at $T=1.50$), because the excitation detector's post-jump plateau and persistence interval overlap into $[t_s, t_s+\tau_W]$.

2. **Prospective (pre-window) 11A persistence and non-LFS active/quiescent zone controls:**
   - Measuring 11A motif occupancy strictly *before* $[t_s, t_s+\tau_W]$ reduces subsequent CRR participation prospectively ($R_{\mathrm{tot}} = 0.56\text{--}0.67 \to R_{P,\mathrm{pre}} = 0.20\text{--}0.45$) without closing the gap to short-window excitation depletion ($R_{\mathrm{EX}|\mathrm{LL}} = 0.04\text{--}0.15$). The near-zero in-window $R_P$ largely reflected conditioning on motif survival *during* the CRR window.
   - Applying the same external-excitation active/quiescent zone criterion ($r_{\mathrm{erode}} = 2.0\sigma$) to non-LFS particles yields the same strong active/quiescent contrast ($R_{\mathrm{nLFS,act}} = 1.39\text{--}1.82$ vs. $R_{\mathrm{nLFS,qui}} = 0.18\text{--}0.31$). Inside active zones, dissolved LFS remain consistently **depleted** relative to non-LFS particles across all supercooled ensembles and all three CRR definitions ($R_{D,\mathrm{act}} / R_{\mathrm{nLFS,act}} = 0.63\text{--}0.91 < 1$).
   - Accordingly, earlier interpretations that the in-window decomposition quantitatively explains the LFS–EX vs. LFS–CRR gap without circularity, that dissolved motifs with an external excitation account for active-zone over-representation in CRRs, or that this reflects crowding-amplified CRR over-representation of dissolved motifs are **withdrawn**.

3. **Matched-$\tau_\alpha$ cross-model comparisons and statistical reproducibility:**
   - Independent-run Welch comparisons (Pair A: WCA $T=0.36$ vs. LJ 80:20 $T=0.52$; Pair B: WCA $T=0.31$ vs. LJ 80:20 $T=0.455$ at $\tau_W=100$) confirm strong contrasts in 11A abundance $f_{\mathrm{LFS}}$ and continuous lifetime $\tau_{\mathrm{LFS}}^{\mathrm{cont}}$ while showing no statistically significant cross-model difference in instantaneous $R_{\mathrm{CRR}|\mathrm{LFS}_0}$ or short-range turnover coupling $\Lambda_{\mathrm{rate}}$.
   - Because chaotic NVT MD trajectories diverge exponentially under small floating-point/compiler differences, results are **statistically reproducible** across independent-run ensembles rather than bit-for-bit identical across machines or compiler flags.

## Files in This Folder

- `solution.md` — Full revised writeup, definitions, tables (Tables 1A–1C, 2, 3), and open questions.
- `result.json` — Structured claim, scope, prior-work summary, and verification metadata.
- `sim_glass.cpp` — C++17 MTK Nosé–Hoover NVT MD integrator + FIRE partial-quench minimizer.
- `analyze_glass.cpp` — C++17 simultaneous analyzer (exact Malins TCC 11A + unit test, continuous Keys/Ortlieb/Lang excitations, 3 CRR definitions, same-window and strictly prior mobility-matched nulls with identical equal-window/pooled weighting and species-stratified controls, pre-window motif persistence, and non-LFS zone controls).
- `summarize.py` — Verifies exact algebraic identity closures across all JSON datasets, prints identically weighted Table 1B/1C summaries, and regenerates the figures.
- `reproduce.sh` — Reproduction script (`--quick` ~5 min statistical check; `--full` full multi-seed ensemble).
- `data/` — Original convergence/sensitivity suite (`data/*.json`), primary multi-seed ensembles (`data/ensemble/`), and extended identically weighted & species-stratified prior-control ensembles (`data/prior_controls/`).
- `figures/` — `lfs_crr_decomposition.png` (Figure 1) and `prior_excitation_controls.png` (Figure 2).

## Quick Verification & Reproduction

```bash
# Verify exact algebraic identity closures, print prior-excitation summaries, and regenerate figures:
python3 summarize.py

# Quick end-to-end compile, TCC 11A unit test, MD + analysis check (~5 min on 1 core):
bash reproduce.sh --quick

# Full multi-seed ensemble reproduction (~60 min on 2 cores; set SIM_IEEE=1 to disable -ffast-math):
bash reproduce.sh --full
```
