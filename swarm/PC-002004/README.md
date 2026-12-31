# PC-002004: Forbidden Beta-Decay and Electron-Capture Rates in Superheavy Nuclei ($104 \le Z \le 118$)

Self-contained partial solution addressing relativistic bound-electron EC and continuum-$\beta^+$ wave-function corrections, clean `DD-PC1`/`DD-PCX` functional spread and 13-model $Q_{\text{EC}}$ uncertainties, Monte Carlo propagation to weak branching fractions, re-evaluation of the published *Phys. Rev. C* **111**, L051305 (2025) candidate list under `NUBASE2026`/`AME2026`, and comparison with measured ground-state branches and total half-lives.

## Reproduce (single CPU core, ~119 s)
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python3 run_weak_analysis.py
OMP_NUM_THREADS=1 python3 qec_multimodel.py
```

## Key Reconciled Numbers
- **Bound-EC suppression (DHFS vs. LO):** $25.3\%$ ($^{257}\text{Rf}$, $Z=104$) to $29.3\%$ ($^{294}\text{Og}$, $Z=118$).
- **Continuum $\beta^+$ phase-space ratio ($Z_d=104\text{--}117$, $W_0^+=3\text{--}10$):** net $f_1^{\text{scr}}/f_1^{\text{pt}} = 0.997\text{--}1.107$ (unique $2^-$: $0.601\text{--}0.905$); largest clean (non-placeholder) $Z \ge 104$ $\beta^+$ fraction rises from $2.80\%$ (LO) to $4.19\%$ (rel.) in $^{261}\text{Hs}$.
- **Clean `DD-PCX/DD-PC1` spread ($n=245$ in $Z=104\text{--}118$, excluding 3 unphysical `EC=1e10` & `Bp<1e9` placeholders `Mt276`, `Rg282`, `Nh287`; $n=289$ all-$Z$):** median $1.201$ ($+0.079\,\text{dex}$), $7.35\% \ge 2\times$, 10 outliers $\ge 3\times$ (9 excluding $^{283}\text{Rg}$). By contrast, a 49-nucleus cross-family check across all 15 elements $Z=104\text{--}118$ against Skyrme `SLy4` HF+BCS+QRPA (Sarriguren 2021, 2022; allowed $1^+$ only) shows `1.132 dex` ($13.5\times$) RMS in $1^+$ GT alone (`1.568 dex` / $37.0\times$ vs. total $1^++\text{FF}$).
- **Published *Phys. Rev. C* 111, L051305 Table S2 ($Z \ge 104$: 28 rows = 26 consistent-both-functional candidates from the paper's 45 + 2 `DD-PC1`-only rows $^{259}\text{Db}$ and $^{282}\text{Rg}$):**
  - **2 of 26** consistent-both-functional candidates drop below $5\%$ ($^{290}\text{Fl}$: $0.08\%$ from `NUBASE2026` $T_{1/2}$; $^{270}\text{Hs}$: $4.87\%$ from lepton suppression + `DD-PCX` averaging + $Q_{\text{EC}}$ MC skewness), and **3 of 28** published Table S2 rows drop below $5\%$ (adding borderline $^{259}\text{Db}$: $4.15\%$ from lepton suppression).
  - **$^{282}\text{Rg}$ is NOT counted as removed:** its unphysical `DD-PCX` placeholder (`EC(1-)=1e10` alongside `Bp(1-)=2.36e6 s`) is excluded and it is retained on `DD-PC1` alone at $12.38\%$ `[6.70, 21.60%]` (`DD-PCX` unresolved). **$^{286}\text{Nh}$** stays above $5\%$ at $5.59\%$ `[3.12, 9.69%]`. In total, **25 of 28** published Table S2 $Z \ge 104$ rows (**24 of 26** two-functional) remain $\ge 5\%$.
  - *(Historical `arXiv:2409.04620v1` bridge: $^{290}\text{Mc}$ and $^{263}\text{Rf}$ were already removed by Ravlić & Nazarewicz in PRC 111, L051305; against v1's 27 `EC_SHE`-present $Z \ge 104$ rows, **3 of 27** drop below $5\%$ — $^{290}\text{Fl}$, $^{290}\text{Mc}$, $^{270}\text{Hs}$ — plus absent $^{263}\text{Rf}$, while $^{282}\text{Rg}$ is retained on `DD-PC1` and $^{286}\text{Nh}$ stays above $5\%$.)*
- **Unmeasured-branch $b_w = \lambda_w T/\ln 2 > 1$ flags (verbatim `NUBASE2026`, $Z \ge 104$):** 5 nuclei — $^{286}\text{Mc}$ ($880\%$; $0.22\%$ at Oganessian+2022 $20\,\text{ms}$), $^{267}\text{Sg}$ ($248\%$), $^{265}\text{Db}$ ($153\%$, `#` $T_{1/2}$), $^{266}\text{Bh}$ ($123\%$), and $^{262}\text{Db}$ ($116\%$).
- **Measured branches & experimental upper limits ($104 \le Z \le 107$):** Among the 7 `NUBASE2026` $104 \le Z \le 106$ ground-state `B+=` entries (conditional $b_w^{\text{cond}}$), $^{255}\text{Rf}$ (`B+=0.06 2` in `NUBASE2026`, reported as an upper limit from zero identified $^{255}\text{Lr}$ $\alpha$'s by Chakma et al., *PRC* **107**, 014326, 2023) gives $14.19\%$ `[12.51, 16.04%]` ($\lambda_w T/\ln 2 = 16.53\%$, $\ge 275.5\times$ lower-bound overprediction, $z=+15.5$), the 6 positive measurements give RMS `0.453 dex` (`1.013 dex` all 7), and upper limits further constrain $^{260}\text{Db}$ (Bemis et al., *PRC* **16**, 1146, 1977: $b_{\text{EC}} < 2.5\%$ vs. predicted $10.15\%$, $4.06\times$, $P>99.99\%$) and $^{262}\text{Db}$ (non-$\alpha$ ceiling $b_w \le 52 \pm 4\%$ vs. $116.4\%$, $2.24\times$, $P=99.5\%$; $^{260}\text{Bh}$ $<18\%$ is consistent with $1.58\%$).

## Contents
- `solution.md`: full analysis, benchmarks, tables, audit notes, and references.
- `result.json`: structured summary of the revised partial claim and verification.
- `dirac_atomic.py`, `run_weak_analysis.py`, `qec_multimodel.py`, `prepare_data.py`: reproducible solvers and analysis pipeline.
- `data/`: primary snapshots (`ec_she_ddpc1.txt`, `ec_she_ddpcx.txt`, `ravlic_prc2025_table_s2.csv`, `ravlic_table_s2.csv`, `ravlic_no_stat_unc.txt`, `sarriguren_sly4_z104_118.csv`, `ame_nubase_z101_118.csv`, `qec_multimodel_z101_118.csv`, `PROVENANCE.md`, etc.).
- `results/`: deterministically regenerated CSV tables and `summary_metrics.json`.
