# PC-007408: Stationary Wavelength Distributions in the 1D Stochastic Brauns–Marchetti Nonreciprocal Cahn–Hilliard Model

This folder contains the revised submission, code, and data for **PC-007408** (*Can conserved noise select a wavelength of nonreciprocal Cahn–Hilliard waves?*).

## Main Result (Partial Result, Moderate Noise $D \in [0.06, 0.12]$)

At fixed moderate conserved noise $D \in [0.06, 0.12]$ ($D_{11}=-1, D_{12}=-0.20, D_{21}=0.20, D_{22}=0.1, \kappa=1, \bar{\phi}=\bar{\psi}=0$, equal noise $D_\phi=D_\psi=D$), distinct initial wave trains converge to a common, $L$- and IC-independent **stationary spacing distribution** with a finite mean peak spacing $L/\langle n\rangle$ — ruling out box-size-growing coarsening and persistent initial-condition arrest in this regime — **not** selection of a single sharp wavelength and **not** the asymptotically weak-noise ($D\to 0^+$) limit.

All **32/32** core NRCH trajectories (with no run exclusions) pass one uniform Heidelberger–Welch stationarity rule applied strictly to droplet density $\rho(t)=n(t)/L$ (`stationarity.py`; the earlier unsmoothed spectral centroid $\lambda_k=2\pi/\langle|k|\rangle$ has been retired because its high-$k$ noise tail is logarithmically UV-divergent in 1D and biased by harmonics, $D$, $\Delta x$, and $\Delta t$):

- **$D=0.08$ (all $16/16$ passing, $L=100\text{--}800$, including extended `L=400 n1` [$T=300\text{k}$] and `L=800 n2` [$T=160\text{k}$]):** $\rho^* = 0.02309 \pm 0.00038$, $L/\langle n\rangle = 43.51 \pm 0.79$ (excluding those two runs gives $43.59 \pm 0.87$; $L=200\text{--}800$ gives $42.67 \pm 0.50$). Across $L=200\text{--}800$, the stationary spacing distribution is $L$-invariant and broad: $\mathrm{IQR} = 23.03 \pm 0.55$ (mean quartiles $[30.0, 53.0]$), $\mathrm{IQR}/\mathrm{med} = 0.563 \pm 0.010$, $\mathrm{CV} = 0.393 \pm 0.010$, Fano factor $\mathrm{Var}(n)/\langle n\rangle = 0.232 \pm 0.013$.
- **$D=0.06$ (all $8/8$ passing, $L=200$ [$T=250\text{k}\text{--}400\text{k}$] and $L=400$ [$T=220\text{k}$]):** $\rho^* = 0.02119 \pm 0.00027$, $L/\langle n\rangle = 47.26 \pm 0.61$ ($L=400$: $46.27 \pm 0.48$, range $[45.02, 47.30]$; $L=200$: $48.24 \pm 0.92$). Compared to $D=0.08$, the spacing spread narrows sharply and detector-independently — at $L=400$, $\mathrm{IQR}$ falls from $22.98\pm 0.79$ ($[30.1, 53.1]$) to $13.96\pm 1.41$ ($[39.2, 53.2]$, $p=0.0030$), $\mathrm{IQR}/\mathrm{med}$ from $0.569$ to $0.304$ ($p=0.0019$), $\mathrm{CV}$ from $0.403$ to $0.246$ ($p=0.0040$), and Fano factor from $0.249$ to $0.088$ ($p=0.0010$; matched $L=200, 400$: $p \le 4.4\times 10^{-5}$ on all five spread metrics) — while remaining appreciably broad ($\mathrm{CV}\approx 0.25$). Three droplet detectors and the noise/resolution-insensitive spatial autocorrelation length $2 r_{\min}$ agree within $1.5\text{--}2.8\%$ at $D=0.06$. A passing supplemental $L=800$ check (`n28`: $L/\langle n\rangle = 45.88$, $\mathrm{IQR}=[38.6, 53.4]=14.81$, $\mathrm{CV}=0.259$, $2 r_{\min}=48.37$) matches $L=400$, while extending `n12` to $T=240\text{k}$ reveals slow single-polarity drift (flagged unconverged).
- **$D=0.10, 0.12$ ($L=200$, $4/4$ passing each) and $D=0.05$ check:** Default-detector $L/\langle n\rangle$ is $39.26\pm 1.54$ ($D=0.10$) and $37.06\pm 0.36$ ($D=0.12$), with broad spreads ($\mathrm{CV}=0.455, 0.471$; $\mathrm{IQR}/\mathrm{med}=0.635, 0.655$), though at $D\ge 0.08$ mean spacing becomes detector-dependent ($14\text{--}34\%$ shift between permissive and strict detectors, reversing the mean-spacing ordering at $L=400$ and at $D\ge 0.10$, where wave autocorrelation loses its secondary peak). Below $D=0.06$, an exploratory $D=0.05, L=400$ ($T=100\text{k}$) check already stalls with multi-IC hysteresis (`n2` at $65.94$ vs. `nhi` at $48.69$).

## Contents

- `solution.md` — full technical write-up and tables
- `result.json` — structured summary of claim, open parts, verification, and limitations
- `nrch1d.c` — C99 solver (`fv` and `spec` discretizations, `cn` and `be` steppers)
- `stationarity.py` — uniform Heidelberger–Welch CvM + split-half + Madras–Sokal $N_{\mathrm{eff}}$ module on $\rho(t)=n(t)/L$
- `verify_independent.py` — independent pure-Python/NumPy solver cross-check
- `reproduce_verify.py` — full verification script auditing all datasets, analytic benchmarks, stationarity windows, spread statistics, observable audit, and C-vs-Python cross-checks
- `data/` — JSON summaries (`batch1_summary.json`, `d_sweep_summary.json`, `observable_audit.json`, `conv_refined.json`, `d07_L400_summary.json`, `weak_noise_local_spread.json`, `d06_L800_check.json`, `d05_mixing_check.json`, `relaxed_catalog.json`, `rates.json`, `batch3_summary.json`, `independent_py.json`) and compressed time series (`data/timeseries/*.csv.gz`)
- `searches.txt` — literature search log

## Reproduction

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 reproduce_verify.py
```
