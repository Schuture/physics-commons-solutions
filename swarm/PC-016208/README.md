# PC-016208: Numerical-Relativity Accuracy Requirements for Loud LISA Massive Black Hole Binary Signals

**Claim:** partial result

## Summary of Result

Using 18 public, MD5-verified multi-resolution SXS Catalog v3 simulations (66 SpEC `Lev` datasets, 3–5 resolutions each: mass ratios $q = 1\text{–}10$, aligned spins up to $\chi_{\rm eff} = +0.98$, strong precession $\chi_{1\perp} = 0.78\text{–}0.90$, eccentricity $e = 0.18\text{–}0.27$, and archived lengths up to 174.4 orbits before merger, plus short merger-only `SXS:BBH:0165`) evaluated in a static equal-armlength LISA TDI-2.0 $(A_2, E_2, T_2)$ response with the SciRDv1 + 4-year Galactic white-dwarf foreground PSD at a fixed reference orientation ($\iota = \pi/3, \phi_0 = 0.7, \lambda_L = 1.0, \beta_L = \pi/6, \psi_L = 1.2$; supplemented by a 24-draw isotropic orientation Monte Carlo on 6 runs), we compute finite-resolution truncation differences between the two finest archived levels (`Lev_{max-1}` vs `Lev_{max}`) across $M_{\rm det} \in [10^5, 10^7]\,M_\odot$ and SNR $\rho \in [10^2, 10^4]$.

After exact nonlinear 8D optimization of $(\ln M_{\rm det}, \ln d_L, t_c, \phi_0, \iota, \psi_L, \lambda_L, \beta_L)$ on all 390/390 level-pair/mass combinations (with $\phi_0 + \pi$ parity partners and rescaled neighboring-mass warm starts) plus 3 aligned-spin 3.5PN intrinsic parameter fits $(\eta, \chi_s, \chi_a)$, the required amplitude-error improvement factor $F_{h,\mathrm{bf11}} = \rho\sqrt{2\mathcal{M}_{\mathrm{bf,11}}}$ (indistinguishability criterion $\rho_{\rm res} < 1$, mismatch factor $F_{\mathcal{M}} = F_h^2$) is:

| $\rho$ | $M_{\rm det}$ [$M_\odot$] | Median $F_{h,\mathrm{bf11}}$ | Min–Max $F_{h,\mathrm{bf11}}$ | Pass ($F_{h,\mathrm{bf11}} \le 1$) | Pass after SpEC-26 ($10\times$ amp.) |
|---:|---:|---:|---:|---:|---:|
| $10^3$ | $10^5$ | **2.8** | 0.63–63.3 | 3/18 | 12/18 |
| $10^3$ | $10^6$ | **2.3** | 0.30–30.8 | 6/18 | 14/18 |
| $10^3$ | $10^7$ | **4.8** | 0.08–159 | 4/18 | 10/18 |
| $10^4$ | $10^5$ | **27.9** | 6.34–633 | 0/18 | 3/18 |
| $10^4$ | $10^6$ | **23.4** | 3.04–308 | 0/18 | 6/18 |
| $10^4$ | $10^7$ | **47.7** | 0.81–1,588 | 2/18 | 4/18 |

- **Overall suite maximum at $\rho = 10^4$:** **1,588** (`SXS:BBH:1110`, $q=7$, 174 orbits, at $M_{\rm det} = 10^7\,M_\odot$, with 11D bias factor $F_{\mathrm{bias},11} = 5{,}436$). Mass-specific maxima at $10^5$ and $10^6\,M_\odot$ are **633** (`SXS:BBH:1415`, 147 orbits) and **308** (precessing `SXS:BBH:1205`).
- **8D mismatch reduction at $10^6\,M_\odot$:** Exact nonlinear 8D optimization cuts $\mathcal{M}_{t,\phi}$ by **1.1$\times$–11,650$\times$** across all 14 non-precessing runs (1.1$\times$–1.8$\times$ on eccentric `1360`/`1357`, 7.7$\times$ on near-extremal aligned `0172`, 55$\times$–97$\times$ on `0304`/`1167`, and 193$\times$–11,650$\times$ on the remaining 9 quasi-circular non-precessing runs).
- **Inclination scaling at $10^6\,M_\odot$ ($\ell_{\max}=8$):** Moving from face-on ($\iota = 0^\circ$) to edge-on ($\iota = 90^\circ$) increases $\mathcal{M}_{t,\phi}$ by **1.2$\times$–11,900$\times$** across all 7 tested runs (1.2$\times$–16$\times$ on precessing `1215`/`0165`, 6.8$\times$ on eccentric `1360`, and 64$\times$–11,900$\times$ on quasi-circular non-precessing `1107`/`1154`/`1110`/`1220`).
- **Multi-resolution convergence at $10^6\,M_\odot$:** Consecutive `Lev`-pair mismatches decrease monotonically in 16/18 runs for $\mathcal{M}_{\rm ext,NL}$ (17/18 for $\mathcal{M}_{\rm bf,11}$, 11/18 for $\mathcal{M}_{t,\phi}$), with only eccentric `1357` and `1360` stalling/regressing at `Lev4–5`.
- **Length scaling:** Both `SXS:BBH:1415` (10–140 orbits) and `SXS:BBH:2265` (10–62 orbits) exhibit steep best-fit inspiral mismatch growth $\mathcal{M}_{\rm bf,11} \propto N_{\rm orb}^\beta$ with $\beta = 2.74 \pm 0.78$ and $3.11 \pm 0.47$ at $3\times 10^5\,M_\odot$ ($1.10 \pm 0.43$ and $1.19 \pm 0.33$ at $10^6\,M_\odot$), whereas `SXS:BBH:1110` is already merger-ringdown-dominated at $N = 10$ orbits.

## Scope and Open Parts

This study is strictly scoped to finite-resolution truncation differences across these 18 archived SXS v3 runs. Still open are 15D precessing-spin parameter fits and full Bayesian posteriors (including sky-mode reversals), absolute error against infinite resolution for stalled/non-monotonic runs, finite-radius extrapolation vs CCE and BMS-frame errors, PN-NR hybridization errors over $10^3$–$10^5$ orbits, mass ratios $q > 10$, eccentricities $e > 0.3$, unequal/flexing LISA arms, and multi-source global-fit residuals.

## Contents & Reproduction

- `solution.md` — full technical write-up, tables, validation, and literature review
- `result.json` — structured claim, verification record, and weakest-step summary
- `download_sxs.py` & `sxs_manifest.json` — CaltechDATA downloader and MD5 manifest (18 runs, 66 `Lev` datasets, 282.2 MB total)
- `sxs_rpdmb.py` — pure-Python SXS v3 RPDMB decoder and exact Wigner $D$-matrix rotation
- `lisa_tdi.py` — equal-arm LISA TDI-1.5/2.0 $(A, E, T)$ response and SciRDv1 + 4 yr WD foreground PSD
- `pn_derivatives.py` — 3.5PN aligned-spin phase and leading mode-amplitude derivatives
- `run_experiments.py` — Stages A–F analysis pipeline
- `make_figures.py` — generates `figures/fig1..fig5.png` from `results/*.json`
- `results/*.json` — full reproducible outputs for Stages A–F
- `figures/fig1..fig5.png` — summary figures
- `reproduce.sh` — end-to-end reproduction script

```bash
bash reproduce.sh
```
