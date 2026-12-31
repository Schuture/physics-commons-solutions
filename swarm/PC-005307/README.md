# PC-005307: Internal Molecular versus Compact Multiquark Structure of $T_{cc}(3875)^+$

Coupled-channel three-body $DD\pi$ + one-pion-exchange (OPE) + compact bare-core/CDD-pole + lattice-$I=1$ Lippmann–Schwinger analysis of LHCb Run 1+2 $T_{cc}(3875)^+$ public HEPData (`ins1915358`, $N=867$ `sPlot`-weighted $D^0D^0\pi^+$ events, plus `Fig 4a`, `Fig 4b`, and `Fig 5b`).

## Summary of Current Results

All numbers below are reproduced directly by `run_all.py` (`results_summary.json`) and `run_coverage.py` (`coverage_summary.json`) and match `solution.md`, `result.json`, and `ISSUE.md`.

### 1. Upper Limits on Compact Admixture $Z_{\rm bare}$ (Full 3-Body + OPE + Lattice-$I=1$, $\beta = -1$)

| Estimator / Variant | 90% CL $Z_{\rm bare}$ ($\Delta=2.71$) | 95% CL $Z_{\rm bare}$ ($\Delta=3.84$) | Notes |
|---|---:|---:|---|
| **Nominal unbinned $2 s_W \Delta\text{NLL}_w$ ($B_2$)** | **$< 0.336$** | **$< 0.424$** | $\Lambda=0.5$ GeV sharp, $\Delta m_{4q}=+50$ MeV, $N_{\rm GL}=96$; $\pm 0.005$ across 9 cutoffs/regulators |
| Unbinned $B_1$–$B_3$ & resolution ($s_{\rm res}\in[1.00,1.10]$) envelope | up to $< 0.412$ | up to $< 0.508$ | $B_3$ gives the widest $B_n$-only limit |
| **Unbinned $B'_{20}$ (LHCb 3-body non-$D^*$ bg)** | **$< 0.526$** | **$< 0.604$** | Reproduces LHCb systematic UBW $|g| > 5.05 / 4.23$ GeV |
| **Unbinned $B'_{21}$ (LHCb 3-body non-$D^*$ bg, $P_1$)** | **$< 0.530$** | **$< 0.607$** | Widest unbinned variant among all 23 systematics |
| Real refit 58-bin Bohm–Zech scaled-Poisson ($B_2$) | $< 0.346$ | $< 0.441$ | Per-bin $s_b = y_b / \sigma_b^2$, empty bin restored |
| Real refit 58-bin extended weighted-Poisson $s_W$ ($B_2$) | $< 0.423$ | $< 0.518$ | Exact $y_3 = -0.397$ ($< 0.415 / < 0.511$ clamping $y_3 \to 0$) |
| **Real refit 57-bin Neyman $\chi^2_{57}$, bin-center ($B_2$)** | **$< 0.537$** | **$< 0.623$** | Optimizes $C_0$ and all yields ($\chi^2_{57,\min}=47.09$) |
| **Real refit 57-bin Neyman $\chi^2_{57}$, bin-integrated ($B_2$)** | **$< 0.629$** | **$< 0.714$** | 5-pt Gauss–Legendre bin integration |

Calibrated 2D `sPlot` pseudo-experiments ($N_{\rm toys}=1000$ per $Z_{\rm true}$) yield $\ge 96.0\%$ (at $\Delta=2.71$) and $\ge 98.9\%$ (at $\Delta=3.84$) one-sided coverage for $2 s_W \Delta\text{NLL}_w$ under both $B_2$ and $B'_{20}$, subject to the caveat that public 1D HEPData requires reconstructing rather than replaying LHCb's 2D $(m_{D^0_1}, m_{D^0_2})$ fit.

### 2. High-$Z_{\rm bare}$ Exclusion Significances (Full 3-Body + OPE + Lattice-$I=1$, $\beta = -1$)

- At $Z_{\rm bare} = 0.85$: $\Delta = 14.94$ ($3.9\sigma$; $4.0\sigma$ crossed at $Z_{\rm bare} = 0.875$, reaching $4.1\sigma$ / $\Delta = 17.17$ at $Z_{\rm bare} = 0.90$) for nominal unbinned $B_2$ $2 s_W \Delta\text{NLL}_w$; $\Delta = 9.33\text{--}9.44$ ($3.1\sigma$; $3.3\sigma$ at $Z_{\rm bare} = 0.90$) for unbinned $B'_{20}/B'_{21}$; and $\Delta = 6.06\text{--}13.59$ ($2.5\text{--}3.7\sigma$; $2.6\text{--}4.0\sigma$ at $Z_{\rm bare} = 0.90$) across refitted binned estimators under $B_2$.

### 3. Ampuku et al. (`arXiv:2511.13003`) Three-Solution Degeneracy

- **`Mol.1` and `Mol.2`:** Both admit acceptable $D^0D^0\pi^+$ refits once $(C_0, \beta)$ vary ($\Delta = 0.36$ and $-1.91$), and both are ruled out by the $I=1$ constraint (lattice QCD repulsion + LHCb `Fig 5b`: `Mol.1` gives $a_0^{I=1}=+70.80$ fm; `Mol.2` binds a spurious $T_{cc}^{++}$ at $3.8788$ GeV, $E_B = 1.10$ MeV).
- **`M+C`:** Fixed Table 2 parameters ($\beta = +0.29$, $m_{4q}=3.8757$ GeV) give $\Delta = 168.12$ ($161.47$ varying only $m_{4q}$), but holding $C_1 = -0.31$ and profiling all four parameters $(C_0, g_0, m_{4q}, \beta)$ leaves the branch to $Z_{\rm bare} = 0$ if $Z_{\rm bare}$ is unconstrained, and at $Z_{\rm bare} = 0.90\text{--}0.92$ ($\Gamma_{\rm pole}=6.0\text{--}7.6$ keV) gives under $B_2$: $\Delta = 22.3\text{--}25.4$ ($4.7\text{--}5.0\sigma$) for $\beta \in [0, 1]$ ($45.0\text{--}48.8$ for $\Delta m_{4q} \le 2$ MeV), $16.7\text{--}17.9$ ($4.1\text{--}4.2\sigma$) for $\beta = -1$, $16.4\text{--}17.7$ ($4.1\text{--}4.2\sigma$, hitting $\beta = -1.5$) for $\beta \in [-1.5, 1.5]$, and $9.25\text{--}10.17$ ($3.0\text{--}3.2\sigma$) for unrestricted real $\beta$ (at unphysically large prompt isospin violation $\beta = +3.06\text{--}3.27$). Under $B'_{20}/B'_{21}$ this weakens to $8.9\text{--}11.0$ ($3.0\text{--}3.3\sigma$) for $\beta = -1$ or $|\beta| \le 1.5$, and $4.37\text{--}7.54$ ($2.1\text{--}2.7\sigma$) for unrestricted $\beta$. In our full 3-body + OPE + lattice-$I=1$ model, allowing near-isoscalar $\beta \in [-1.5, -0.5]$ shifts the 90%/95% CL limits negligibly ($0.337/0.426$ under $B_2$; $0.535/0.614$ under $B'_{20}$).

## Reproduction

```bash
# Main analysis pipeline (~6 min on 1 CPU core, exit 0, zero warnings under -W always)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -W always run_all.py

# 2D sPlot pseudo-experiment coverage study (2 CPU cores)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_coverage.py
```

## Files

- `tcc_core.py`: Core physics library (HEPData loaders, LHCb resolution & $B_n / B'_{nm}$ backgrounds, UBW & Ampuku benchmarks, 4-channel 3-body + OPE + compact/CDD/$C_2$ LSE solver, exact Woodbury accelerator, Baru–Hanhart spectral density, generalized Weinberg sum rule).
- `run_all.py`: End-to-end driver producing `results_summary.json`.
- `run_coverage.py`: 2D `sPlot` pseudo-experiment coverage driver producing `coverage_summary.json`.
- `data/`: Local copies of LHCb HEPData `ins1915358` and `ins1915457` CSV tables.
- `solution.md`, `result.json`, `ISSUE.md`, `RESPONSE.md`, `README.md`.
