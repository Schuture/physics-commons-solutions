# PC-011973 · Post-merger power-law tail measurability (Schwarzschild test-particle partial result)

This package contains the waveforms, analysis scripts, numerical controls, and write-up for a partial calculation of post-merger power-law tail measurability and single-mode ringdown bias in Einstein Telescope (ET), Cosmic Explorer (CE), A+, and LISA.

- **Verdict:** `partial`
- **Model scope:** Linear Schwarzschild test-particle Regge–Wheeler/Zerilli perturbations (`rwz_hyp.c`, using [Martel Eq. (A6)](https://arxiv.org/abs/gr-qc/0311017) for all even-parity sources; production circular $(2,2)$ flux at $r=7.9456M$ is $1.70870\times 10^{-4}$, $+0.140\%$ relative to Martel Table I) extrapolated in amplitude to symmetric mass ratio $\nu = 1/4$ ($q = 1$).
- **Observable and detector response:** Constant-phase shifted power-law tail $H(t) = A_{200}[(t+c)/(200+c)]^p$ fitted on $[350M, 850M]$ and gated on $[t_\times, 850M]$ from the strain-envelope crossover $t_\times$. Ground distances use the full tail envelope with optimal linear-polarization response ($3/\sqrt{8} \approx 1.061$ for an overhead ET triangle, $1$ for an aligned right-angle CE/A+ detector) and best inclination; LISA uses the sky- and polarization-averaged sensitivity of Robson, Cornish & Liu (2019) with the 4-year Galactic confusion foreground.

## Key Results

### Sampled SNR-5 tail distance scales ($D_5$ in Mpc; detector-frame mass $M_d/M_\odot$ in parentheses)

Values are sampled grid maxima at $5{,}760$ midpoint samples for the conditional post-crossover template norm (`solution.md` Section 4.1, `result.json`):

| Detector | $e=0.9$ | $e=0.95$ | Capture ($r_0=300M$) | Radial $D_0=100M$ | Radial $D_0=400M$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| ET-D triangle | 0.0183 (30) | 0.02345 (30) | 0.1098 (30) | 1.694 (50) | **2.092** (52) |
| ET 10 km cryo triangle | **0.0191** (30) | **0.02451** (30) | **0.1148** (30) | 1.781 (30) | **2.142** (50) |
| CE 40 km | 0.009635 (20) | 0.01187 (20) | 0.05876 (20) | 1.144 (20) | **1.416** (28) |
| CE 40 km LF | 0.01404 (20) | 0.01736 (20) | 0.08591 (20) | 1.644 (20) | **1.991** (28) |
| A+ | 0.0001613 (20) | 0.0002434 (1,000) | 0.001037 (20) | 0.03218 (20) | 0.04461 (20) |
| LISA | **1.444** (150,000) | **2.045** (150,000) | **8.08** (150,000) | 77.47 (325,000) | **89.82** (350,000) |

- At $\nu=1/4$, the sampled SNR-5 distances for polar radial infall ($D_0=400M$) are **2.09 Mpc** (ET-D), **2.14 Mpc** (cryogenic ET), **1.42 Mpc** (CE), **1.99 Mpc** (CE-LF), and **89.8 Mpc** (LISA).
- For marginally unbound capture ($r_0=300M$), the sampled SNR-5 distances reach **0.115 Mpc** on the ground (cryogenic ET at $30\,M_\odot$) and **8.08 Mpc** in LISA (at the $150{,}000\,M_\odot$ lower grid boundary). Bound plunges at $e=0.95$ and $e=0.9$ reach **0.0245** and **0.0191 Mpc** in cryogenic ET ($30\,M_\odot$) and **2.05** and **1.44 Mpc** in LISA ($150{,}000\,M_\odot$).
- Measuring the decay exponent $p$ or distinguishing a tail from a slowly varying damped sinusoid is harder than achieving template SNR 5: at SNR 5 in cryogenic ET and LISA, local Fisher uncertainties give $\sigma(p) \approx 1.6$–$3.3$ even with $c$ fixed (`solution.md` Section 4.2), and in two zero-noise $D_0=400M$ examples at SNR $\approx 17$, a nearly non-oscillating damped sinusoid matches the pure tail within $\Delta\ln\mathcal{L} \approx 0.20$–$0.55$, with prior-dependent $\ln B \approx 5.8$–$6.2$ (`solution.md` Section 5).

### Single-mode spectroscopy bias thresholds ($\rho_{\rm crit}$ on $[t_s, 800M]$)

**The earlier general safety statement for ringdown SNRs of 100–300 is withdrawn.** Omitting the backward-extrapolated tail from a single-mode ringdown fit produces a one-marginal-error shift above a fitted-window SNR threshold $\rho_{\rm crit}$ that depends strongly on detector-frame mass, fit start time $t_s$, detector PSD, and parameter model (`solution.md` Section 6.3). For axisymmetric $(2,0)$ radial infalls, the shifted $(2,2,0)$ mass-and-spin chart is retained only for comparison with the initial submission; the Schwarzschild mass-only (spin-fixed) fit provides the physically consistent radial baseline.

Selected sampling-converged ranges (spanning the two finest midpoint grids $(N/2, N)$ with $N=14{,}080$–$56{,}320$, final doubling change $\le 0.97\%$, max $0.962\%$, across all 50 selected cases):

| Case | $M_d/M_\odot$ | $t_s=30M$ (220 chart) | $t_s=50M$ (220 chart) | $t_s=30M$ (spin fixed) | $t_s=50M$ (spin fixed) |
| --- | ---: | ---: | ---: | ---: | ---: |
| ET-D D400 | 52 | 460.5 | **589.8–591.2** | 3,496–3,515 | **140.9–141.0** |
| ET cryo D400 | 50 | 438.4 | 728.1–731.2 | 2,279–2,290 | 133.2–133.3 |
| ET cryo D100 | 30 | 333.2–333.4 | 253.0–254.5 | 583.5–585.8 | 77.0 |
| CE D400 | 28 | 348.5 | 395.3–395.7 | 708.4–708.8 | 99.0 |
| CE-LF D400 | 28 | 290.8–291.0 | 95.2–95.3 | 228.7–228.8 | 64.8 |
| CE-LF D100 | 20 | 242.6–242.7 | 56.7 | 161.7 | 42.4 |
| LISA D400 | 350,000 | 168.7–169.9 | **57.7–58.0** | 148.1–149.3 | **34.6** |
| LISA Capture | 150,000 | 3,302–3,310 | **2,090–2,103** | — | — |
| LISA $e=0.9$ | 150,000 | 34,083–34,262 | **2,738–2,740** | — | — |
| ET-D Capture | 30 | 45,365–45,378 | 18,111–18,142 | — | — |
| ET cryo Capture | 30 | 44,878–44,894 | 19,082–19,132 | — | — |
| ET-D $e=0.9$ | 30 | 380,935–381,747 | 61,840–61,932 | — | — |
| ET cryo $e=0.9$ | 30 | 406,769–408,113 | 59,269–59,384 | — | — |

## Limits and Model Sensitivities

Although the amplitude rescaling to $\nu=1/4$ and optimal ground orientation/polarization alignment are optimistic, **the quoted baseline distances are not simply optimistic or upper bounds** (`solution.md` Section 4.3). Because the slowly decaying tail puts substantial power near and below the detector seismic/acceleration roll-off, the inferred distance depends strongly on the low-frequency noise prescription and gating convention in both directions:

- **Sub-band noise wall and cutoff:** Raising the sub-band noise wall by $10^3$ (from $10^{12}$ to $10^{15}\,S_{\rm ref}$ below $f_l$) cuts the 1,440-midpoint baseline distances by factors of 2.14–2.87 in cryogenic ET (3.02 for $e=0.95$ in `diagnostics.json`), 2.24–3.08 in ET-D, **2.43–3.85 in CE** (exceeding 3 for capture at 3.54, $e=0.9$ at 3.65, and $e=0.95$ at 3.85; 2.43 for D400), and 1.25–1.29 in LISA. Raising $f_l$ alone (to 5 Hz in ET, 10 Hz in CE, $10^{-4}$ Hz in LISA) reduces tested ground distances by factors of 4.0–6.6 (4.02–5.99 in the Section 4.3 table; up to 6.59 for ET-D $e=0.95$) and LISA distances by 1.35–1.57×.
- **Cases exceeding the baseline:** Lowering the sub-band wall to $10^{11}\,S_{\rm ref}$ increases distances by 19–39% on the ground and 3–13% in LISA. Omitting the LISA Galactic confusion foreground raises LISA D400 and capture distances by ~33% (90.1 to 120.4 Mpc and 8.09 to 10.77 Mpc at the 1,440-midpoint baseline). Likewise, **Hann-tapered frequency-domain norms are larger than the time-domain baseline in several cases**: on $[t_\times, 850M]$, `Hann 850` exceeds the baseline for cryogenic ET capture and $e=0.9$ (0.867 vs 0.115 Mpc; 0.151 vs 0.0191 Mpc), all three CE cases in Section 4.3 (D400: 3.24 vs 1.42; capture: 1.64 vs 0.0588; $e=0.9$: 0.288 vs 0.00964 Mpc), and LISA capture and $e=0.9$ (10.0 vs 8.09 and 1.81 vs 1.45 Mpc), and even `Hann 2,000` (extending the fitted power law to $2{,}000M$) remains larger than the baseline for cryogenic ET capture and $e=0.9$ (0.124 vs 0.115 and 0.0214 vs 0.0191 Mpc) and CE capture and $e=0.9$ (0.208 vs 0.0588 and 0.0366 vs 0.00964 Mpc), because tapering injects in-band spectral content near $f \sim 1/T$.
- **Backward extrapolation and open physics:** Both $D_5$ and $\rho_{\rm crit}$ extrapolate an effective power law fitted on $[350M, 850M]$ backward to $t_\times$ or $t_s=30$–$50M$; relaxing $c\le 500M$ or shifting the fit start to $400M$ changes $D_5$ and $\rho_{\rm crit}$ by tens of percent to a factor of ~2 (`solution.md` Section 6.3), exceeding numerical discretization error ($\le 0.97\%$, max $0.962\%$, final midpoint change; $\le 2.23\%$, max $2.22\%$, endpoint-vs-midpoint spread at 28,160 samples). Kerr spin, comparable-mass nonlinear waveforms, physical plunge-eccentricity mapping, full inspiral–merger–tail and multimode coherent inference, nonstationary noise, calibration, and event rates remain open.

## Reproduction and Files

Requirements: GCC, Python 3, NumPy 2, and SciPy 1.15 (or compatible). No internet access is required.

```bash
bash repro.sh --verify     # Fast consistency check of saved results and replays
python3 tables.py --check  # Verify all tables in solution.md and result.json against saved JSON
bash repro.sh --analysis   # Re-run all detector, spectroscopy, Bayesian, and diagnostic analyses
bash repro.sh              # Full end-to-end rebuild including rwz_hyp.c and all 15 waveforms
```

### File layout

- `solution.md`: Detailed derivation, numerical controls, tables, and discussion.
- `result.json`: Machine-readable claim, caveats, and numerical summary.
- `report.md`: Summary of findings, checks performed, and sources consulted.
- `rwz_hyp.c`, `generate_waveforms.py`, `source_checks.py`: Hyperboloidal RWZ solver, 15 waveform builds, and Martel Table I / radial / resolution controls.
- `tail_fit.py`, `noise.py`, `analyze_measurability.py`: Tail fitting, Toeplitz + low-frequency covariance likelihood, mass scans, Fisher matrices, and Hann-window norms.
- `spectroscopy.py`, `refinement.py`, `review_controls.py`, `diagnostics.py`, `exact_bayes.py`: Nonlinear/linear bias sequences, endpoint/quadrature refinements, historical controls, rephasing/sensitivity diagnostics, and illustrative numerical-quadrature Bayesian evidence examples.
- `tables.py`, `verify.py`, `repro.sh`: Table generator/checker, verification suite, and reproduction runner.
- `data/`: Frozen initial conditions (`orbits.json`), supplied PSDs (`psds/`), generated waveforms (`waveforms/`, `waveform_summary.json`), historical control parameters (`posted_controls.json`), and all JSON outputs (`results/`).
