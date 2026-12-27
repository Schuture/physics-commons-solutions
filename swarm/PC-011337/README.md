# PC-011337 · Far-forward nucleon energy correlators in small-$x$ $e+\mathrm{Au}$ vs $e+p$ DIS

**Status:** Partial result (revised). See [solution.md](solution.md) for the full analysis, [tables.md](tables.md) for the complete numerical appendix, [result.json](result.json) for the machine-readable claim, and [report.md](report.md) for the verification summary and sources.

## Revised claim

In the sampled single-gluon running-coupling Balitsky–Kovchegov (rcBK) plus Pythia 8.319 colour-octet model (with no colour-singlet contribution assumed), showering and string fragmentation strongly reduce the normalized low-angle $\mathrm{Au}/p$ contrast at two benchmark points while preserving a finite response to halving the nuclear initial-condition factor $c_A$. All quoted uncertainties are Monte Carlo (MC) sampling standard errors only; physical model dependence within the octet channel is comparable to the $c_A$ shift in the energy-cut observable, and the existence of a hadron-level plateau and the attainable $Q_s$ precision remain open.

The earlier half-plateau calibration at $\theta = 40\text{ rad}$, its point counts and associated kinematic barrier, the colour-octet-to-singlet topology switch as an uncertainty, and all projected $Q_s$ fractional errors and rejection significances are **withdrawn**.

## Summary of verified results

### 1. Octet hadron-level benchmarks and nuclear-input response

Normalized three-band ratios $R(c_A) = P_{\mathrm{Au},1}(c_A)/P_{p,1}$ in the lowest angular band ($[0.20, 0.35)\text{ rad}$ at $89\text{ GeV}$; $[0.10, 0.25)\text{ rad}$ at $140\text{ GeV}$). Uncertainties within each ensemble are paired delete-one-batch jackknife MC standard errors including independent hard-pool redraws and the shared proton denominator. The $140\text{ GeV}$ comparison is a hypothetical equal-energy benchmark for gold (nominal EIC $18 \times 110\text{ GeV}$ $e+\mathrm{Au}$ has $\sqrt{s} \approx 89\text{ GeV}$).

| Benchmark ($\sqrt{s}$, $x_B$, $Q^2$) | Selection | Matched hard $R(1)$ | Final $R(1)$ | Final $R(0.5)$ | $\delta R = R(0.5) - R(1)$ | $S_c = \delta R / (-0.5)$ | $S_Q = \delta R / \ln[Q_s(0.5)/Q_s(1)]$ |
|---|---|---:|---:|---:|---:|---:|---:|
| $89\text{ GeV}$, $3\times10^{-3}$, $18\text{ GeV}^2$ (60k attempts/target) | inclusive | $0.7292 \pm 0.0108$ | $0.96729 \pm 0.00325$ | $0.98470 \pm 0.00312$ | $+0.01741 \pm 0.00276$ | $-0.03481 \pm 0.00551$ | $-0.04401 \pm 0.00697$ |
| $89\text{ GeV}$, $3\times10^{-3}$, $18\text{ GeV}^2$ (60k attempts/target) | $2E < Q$ | $0.5701 \pm 0.0188$ | $0.95910 \pm 0.00373$ | $0.97787 \pm 0.00314$ | $+0.01877 \pm 0.00329$ | $-0.03754 \pm 0.00657$ | $-0.04746 \pm 0.00831$ |
| $140\text{ GeV}$, $10^{-3}$, $10\text{ GeV}^2$ (300k events/target) | inclusive | $0.8421 \pm 0.0054$ | $0.96651 \pm 0.00085$ | $0.98352 \pm 0.00100$ | $+0.01701 \pm 0.00081$ | $-0.03401 \pm 0.00162$ | $-0.04388 \pm 0.00209$ |
| $140\text{ GeV}$, $10^{-3}$, $10\text{ GeV}^2$ (300k events/target) | $2E < Q$ | $0.4991 \pm 0.0241$ | $0.96641 \pm 0.00144$ | $0.98130 \pm 0.00157$ | $+0.01489 \pm 0.00146$ | $-0.02979 \pm 0.00291$ | $-0.03843 \pm 0.00376$ |

- **Matching precision and sample counts:** rounding the final inclusive $R(1)$ values to four decimals gives $0.9673 \pm 0.0032$ at $89\text{ GeV}$ and $0.9665 \pm 0.0009$ at $140\text{ GeV}$. At $89\text{ GeV}$, 12 batches of 5,000 attempts per target retained 59,977 $p$, 59,995 $\mathrm{Au}(1)$, and 59,996 $\mathrm{Au}(0.5)$ events (excluding 32 failed hadronizations from both matched profiles); at $140\text{ GeV}$, all 300,000 attempts per target succeeded.
- **Octet Lund variations at $140\text{ GeV}$** (80,000 events per target and setting; independent-ensemble MC errors; no probability assigned):
  - Soft parameters $(a_{\mathrm{Lund}}, b_{\mathrm{Lund}}/\text{GeV}^{-2}, \sigma_{p_T}/\text{GeV}) = (1.00, 0.60, 0.50)$ shift $R(1)$ relative to baseline by $+0.0101 \pm 0.0017$ (inclusive) and $+0.0215 \pm 0.0035$ ($2E < Q$), with $\delta R = +0.0058 \pm 0.0039$ for $2E < Q$ in that run.
  - Hard parameters $(0.30, 1.50, 0.25)$ (in the same units) shift $R(1)$ relative to baseline by $-0.0099 \pm 0.0028$ (inclusive) and $-0.0103 \pm 0.0048$ ($2E < Q$).
- **Facility scan ($140$–$3464\text{ GeV}$, 8 baseline octet points):** the energy-cut contrast ratio $D = (1 - R_{\mathrm{had,cut}})/(1 - R_{\mathrm{det}})$ against the deterministic fixed-$x_B$ finite-angle reference at $L = 200\text{ GeV}$ spans $-0.0493 \pm 0.0094$ to $+0.0942 \pm 0.0137$.
- **Error scope:** MC sampling standard errors only at fixed model and numerical settings; no collider counting statistics, model priors, or detector resolution are folded in. Archived singlet and 10,000-event controls in `pythia_nec_results.json` do not enter the revised analysis.

### 2. Finite-reference LL parton shape marker

Using freshly computed Hankel transforms of the rcBK dipole $S(r, Y)$ through $\ell_t = 420\text{ GeV}$, the finite-reference half-height angle $h_T(a; L)$ solving $H_T^{\mathrm{LL}}(h; L) = \tfrac{1}{2} H_T^{\mathrm{LL}}(a; L)$ satisfies:

- At $a = 0.5\text{ rad}$ and $L = 200\text{ GeV}$, $\mathrm{Au}(c_A=1)$ values span $0.2375$–$0.3587\text{ rad}$ across all 23 kinematic points ($0.3408\text{ rad}$ at the nominal $140\text{ GeV}$ point). Maximum relative changes versus $L = 200\text{ GeV}$ are 0.190% at $L = 25\text{ GeV}$ and 0.0025% at $L = 400\text{ GeV}$. All 23 roots lie below $0.5\text{ rad}$ by construction.
- At $a = 1.3\text{ rad}$ and $L = 200\text{ GeV}$, $\mathrm{Au}(1)$ values span $0.3430$–$0.8965\text{ rad}$ (maximum $L=25$ vs $200\text{ GeV}$ change 1.557%, 3 points $\le 0.5\text{ rad}$), but massless finite-angle dipole corrections reach +77.95% versus +3.57% at $a = 0.5\text{ rad}$.
- Independent integration-by-parts cross-checks (`angle_audit.py`) confirm half-height residuals $\le 3.93 \times 10^{-6}$ across 36 checks. These markers test shape stability at a fixed reference angle and do not calibrate a physical plateau.

## What remains open

Whether the normalized hadron-level NEC exhibits a measurable suppression-to-plateau transition at accessible electron-ion collider kinematics, how to relate a measured angular feature to $Q_s(x, A)$, and what precision survives realistic remnant, fragmentation, nonlinear multi-gluon initial-state radiation, NLO, nuclear breakup, and detector uncertainties. These calculations neither establish nor rule out such an extraction.

## Files and reproduction

- **Documents:** [solution.md](solution.md) (main write-up), [tables.md](tables.md) (auto-generated appendix), [profiles.png](profiles.png) (8-bin profiles at $140\text{ GeV}$), [result.json](result.json) (structured claim), [report.md](report.md) (verification and sources).
- **Code and scripts:** `nec_cgc_parton.py` (rcBK solver and LL/full-dipole scan), `angle_audit.py` (independent integration-by-parts check), `octet_replicas.py` (independent octet batch generator), `qs_identifiability.py` (paired jackknife analysis), `tables.py` (appendix renderer), `plot_profiles.py` (figure renderer), `verify.py` (data, scalar-rebuilt MC, singlet-invariance, and headline consistency checks), `archival_check.py` (standalone historical audit of withdrawn entries), `pythia_nec_study.py` (event generator and historical controls), `study_config.py` (kinematics and seeds), `run_all.sh` (reproduction driver), `requirements.txt` (pinned environment).
- **Data:** `rcbk_dipoles.npz`, `replicas/*.json`, `nec_cgc_parton_results.json`, `angle_audit.json`, `qs_identifiability_results.json`, `historical_blocks.json`, `pythia_nec_results.json`.

Run from this directory (install `requirements.txt` for full regeneration; `--verify` needs only NumPy, `--analysis` adds Matplotlib, `--from-grid` adds SciPy, and `--full` adds `pythia8mc`):

```bash
bash run_all.sh --verify     # Verify saved outputs, scalar MC rebuild, singlet invariance, and headline consistency
bash run_all.sh --analysis   # Rebuild qs_identifiability_results.json, tables.md, profiles.png, and verify
bash run_all.sh --from-grid  # Also recompute extended F_g transforms, parton scan, and angle_audit.json
bash run_all.sh --full       # Regenerate rcBK grid, parton scan, historical controls, and all event batches
```
