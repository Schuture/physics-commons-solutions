# PC-003218: Origin of the Spectral Slope Discrepancy Between Galactic Cosmic-Ray Protons and Helium Nuclei

## Summary of Main Result

Using a single coupled 1D slab-halo nuclear transport network (`{p, 4He, 3He, C, N, O, B, Heavy}`) with physical Coste et al. (2012) / Génolini et al. (2018) / Evoli et al. (2019) cross sections calibrated jointly to AMS-02 `B/C`, `3He/4He`, `C/O`, and `O` ($X_{\mathrm{esc}}(10 / 100 / 1000\text{ GV}) = 9.63 / 2.90 / 1.16\text{ g/cm}^2$), we confront 21 source models against direct space data (**Regime I**, $15\text{ GV}$–$126\text{ TV}$, $N = 279$: AMS-02 + CALET + DAMPE 2026) and five-decade data (**Regime II**, $15\text{ GV}$–$11.2\text{ PV}$, $N = 317$: Regime I + LHAASO-KM2A-WFCTA 2026 across `EPOS-LHC`, `QGSJet-II-04`, and `SIBYLL-2.3d`).

- **Spallation ceiling and Evoli, Aloisio & Blasi (2019) multi-species injection requirement:** Nuclear spallation with identical power-law sources gives $\Delta\gamma_{\mathrm{spall}}(p-\mathrm{He}_{\mathrm{tot}}) = +0.0519$ at $50\text{ GV}$ and $+0.0391$ at $100\text{ GV}$, collapsing to $+0.0089$ at $1\text{ TV}$ (systematic bracket $[+0.0071, +0.0104]$), excluding spallation-only `M0` ($\chi^2 = 1227.3$ Regime I; $1450.9\text{–}1574.5$ Regime II). Meanwhile, heavy oxygen spallation ($\Delta\gamma_{\mathrm{spall}}(\mathrm{He}-\mathrm{O}) = +0.101$ at $100\text{ GV}$) requires helium to be injected harder than oxygen by $\Delta\gamma_{\mathrm{He-O,src}} = -0.056 \pm 0.008$, confirming Evoli, Aloisio & Blasi (2019)'s finding at AMS-02 energies that protons, helium, and heavier nuclei require separate injection spectra.
- **Three surviving five-decade models ($\chi^2/\mathrm{dof} < 0.70$ across `EPOS-LHC / QGSJet-II-04 / SIBYLL-2.3d`):**
  1. **`M3d_FreeO_SepCut`** (13 params; two-class species-broken SNR with free O/C source index and separate p and He rigidity cutoffs + universal-DSA PeVatron): **$\chi^2 = 212.4 / 201.1 / 205.4$, AIC $= 238.4 / 227.1 / 231.4$** (Regime I: $141.7$, AIC $167.7$) — lower $\chi^2$, AIC, and BIC than baseline-budget `M2e` and `M3c` on all three hadronic models, with $\gamma_{p,A} = 2.373\text{–}2.386$, $\gamma_{\mathrm{He},A} = 2.318\text{–}2.331$, $\gamma_{\mathrm{O,C},A} = 2.378\text{–}2.394$, $R_{c,p,A} = 26.6\text{–}38.7\text{ TV}$, and $R_{c,\mathrm{He},A} = 497\text{–}629\text{ TV}$ ($12.9\text{–}23.6\times$ higher in rigidity).
  2. **`M2e_WN_PeVatron`** (12 params; radially stratified Wolf–Rayet WN He-enriched cavity with one shared cutoff + universal-DSA PeVatron): baseline **$\chi^2 = 245.0 / 208.1 / 275.1$, AIC $= 269.0 / 232.1 / 299.1$** (deep-polished within identical parameter bounds in `part3_diagnostics.py`: **$194.3 / 184.5 / 198.5$, AIC $= 218.3 / 208.5 / 222.5$**).
  3. **`M3c_Univ3_Cut`** (15 params; three universal-DSA classes with rigidity-identical cutoffs per class, requiring $\mathcal{E}_{\mathrm{He}} \ge 433\times$ and $\mathrm{He/O} \approx 83\text{–}674$ in Class B): baseline **$\chi^2 = 240.6 / 212.8 / 216.8$, AIC $= 270.6 / 242.8 / 246.8$** (deep-polished: **$212.4 / 201.0 / 208.5$, AIC $= 242.4 / 231.0 / 238.5$**).
- **What the comparison still distinguishes:** Across all three LHAASO hadronic models (even under deep polishing and $\pm 15\%$ $X_{\mathrm{esc}}$ variations), the data exclude spallation-only `M0`, all tested evolving-Mach $A/Z$ injection models (`M1a`–`M1c`, $\chi^2 \ge 417.0$), single-component cavities (`M2a`–`M2c`), WC and uniform-metal H-depleted cavities (`M2b`–`M2d`, $\chi^2 \ge 310.4$), all two-class universal-DSA superpositions (`M3a`–`M3b`, $\chi^2 \ge 348.3$; plus Tomassetti 2015), locked-O `M3d_Ctrl_AZ26` ($376.9\text{–}438.7$), **shared-cutoff `M3d_FreeO_SharedCut`** (12 params: $\chi^2 = 308.3 / 282.3 / 301.6$ globally, $318.6 / 297.5 / 301.6$ sub-PeV; Regime I: $145.2$), and canonical single-scale cutoff ratios ($r_c = 0.5$ equal $E_{\mathrm{tot}}$: $305.0 / 279.4 / 305.4$; $r_c = 2.0$ equal $E_{k/n}$: $253.3 / 245.2 / 239.7$). Every surviving model requires He injected harder than both p and O/C plus an ISM-like universal-DSA PeVatron ($R_c = 3.66\text{–}6.49\text{ PV}$).
- **What remains open:** Discriminating among `M3d_FreeO_SepCut`, `M2e_WN_PeVatron`, and `M3c_Univ3_Cut` (via direct `C`, `O`, and `Fe` spectra across $10\text{–}500\text{ TV}$ and overlapping direct `H/He` at $80\text{–}250\text{ TV}$) and identifying a microphysical origin for separate p, He, and O/C injection slopes plus $R_{c,\mathrm{He}} \gg R_{c,p}$ (if `M3d_FreeO_SepCut` reflects a single source class rather than an effective multi-population proxy).

## Files

- `solution.md` — Complete technical report, derivations, 21-model comparison table, high-rigidity `He/O` discriminator table, convergence tables, and references.
- `result.json` — Structured summary of claim, open questions, verification, and limitations.
- `data/crdb_hadronic.json` — Cached offline CRDB v4.2 datasets (AMS-02, CALET, DAMPE 2026, LHAASO 2026 across 3 hadronic models, Voyager 1).
- `fetch_data.py` — Offline data integrity verification (and optional CRDB v4.2 fetcher).
- `nuclear_transport.py` — Coupled 1D slab-halo nuclear transport solver and joint AMS-02 calibration.
- `part1_m3_populations.py` $\to$ `part1_m3_results.json` — Analytical M3 bounds, Tomassetti (2015) benchmark, and `M0`, `M3a`–`M3c`, `M3d_Ctrl_AZ26`, `M3d_FreeO_SharedCut`, `M3d_FreeO_SepCut` fits.
- `part2_m1_m2_mechanisms.py` $\to$ `part2_m1_m2_results.json` — M1 analytical bounds, ambient-temperature ionization test, M2 radial-gradient bounds, `M1a`–`M1c` and `M2a`–`M2e` fits, cross-section invariance, Voyager 1 check, and convergence.
- `part3_diagnostics.py` $\to$ `part3_diagnostics.json` — Five-decade observational summary, non-canceling differential cross-section bracket, `M3d_FreeO_SepCut`/`M3c`/`M2e` $N_R$ convergence, high-rigidity `He/O` predictions, `M3d` O-cutoff sensitivity, sub-PeV shared-cutoff basin check, physical cutoff-ratio profile ($r_c \in \{0.5, 1, 2, 4, 8\}$), symmetric deep-polish convergence audit, and differential grammage ranking check.
- `run_all.py` — Single-command deterministic offline reproduction driver.

## Reproduction

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_all.py
```

Deterministic offline runtime is ~18 minutes on 1 CPU core.
