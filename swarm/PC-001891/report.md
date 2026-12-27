# PC-001891 revision report

## Main result

This is a partial result for specified domain, spherical, and lattice-spin models. The domain calculation uses a three-dimensional TKV mosaic with volume weighting, independent Poisson switching, $\kappa = 1$, zero barrier shift, and an additive thermal term. While the relative spread in domain size shrinks, the spread of log lifetimes grows as $W \propto X^{1/2}$, lowering the single-size cooperative exponent by $1/2$ and the thermal exponent (up to $1/c_{\rm tot}$) by $1$.

Let $X = \ln(\tau_\alpha/\tau_\infty)$, $C = \max_t \chi_{4,\rm coop}(t)$, $H = \max_t \chi_{4,\rm therm}(t)$, and $S = \max_t \chi_4(t)$. The limiting slopes are fixed-$K$ temperature slopes $d\ln Y/d\ln X$ within each interval, taking $T \to T^*$ from below with progressively smaller $K \to 0$ between intervals so that $\Delta E^*/T$ tends to infinity. At any fixed positive $K$, the barrier vanishes as $T \to T^*$.

| Strain law | Limiting slopes for $C, c_{\rm tot}H$ | Measured $C$ | Measured $c_{\rm tot}H$ | Measured $H$ | Measured $S$ |
|---|---|---:|---:|---:|---:|
| KKT ($\nu = 2/3$) | $1/4,\, 1/4$ | $0.250000$ | $0.250000$ | $0.250001$ | $0.250000$ |
| Coulomb ($\nu = 0.6301, \eta = 0.0363$) | $-0.135303,\, -0.201188$ | $-0.135303$ | $-0.201188$ | $-0.146439$ | $-0.139820$ |

The final-window measurements above use $\epsilon = 1 - T/T^*$ from $10^{-6}$ to $2 \times 10^{-6}$ with initial $\gamma = 10^{10}$. Section 2.3 of `solution.md` gives four preceding windows per prescription and finite-temperature examples. At fixed $T/T^* = 0.999$, lowering $K$ over six decades changes the KKT separate-peak ratio $H/C$ from $0.962$ to $1.014$ (and the summed-peak thermal fraction $\mathcal R$ from $0.490$ to $0.503$), reflecting their shared explicit $K^{-1}$ factor. The RFOT comparison assumes a single size. The posted issue's `Result` field and `README.md` are synchronized with these corrected size-averaged values, `result.json`, and `solution.md`.

## Reproduction

Run these commands in this directory (all numerical inputs are included):

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 level1_fld_mosaic.py
python3 verify_level1.py
python3 verify_grid.py
python3 plot_level1.py
```

`level1_fld_mosaic.py` writes `data/level1_data.json`. `verify_level1.py` independently integrates in log lifetime $\lambda = \gamma x^2$, computes the response via the log-lifetime score covariance and fixed-lag finite differences, computes heat capacities by five-point free-energy differences, and performs derivative-free peak optimization. Across all 60 reoptimized peak heights in the slope windows, agreement is within $1.7 \times 10^{-10}$ relative; across all 60 parameter records, heat capacities agree within $1.79 \times 10^{-8}$ absolute; fixed-lag finite differences of $F$ reconstruct the 20 thermal peak heights within $6.27 \times 10^{-8}$ relative; peak-normalized summed profiles at seven scaled lags match the limiting shape within $8.82 \times 10^{-6}$ absolute; and independent five-temperature fits at $K = 10^{-22}$ yield $(0.249995, 0.249997)$ for KKT and $(-0.135322, -0.201203)$ for Coulomb strain. `verify_grid.py` reoptimizes all 36 finite grid points directly in $x$ (within $8.3 \times 10^{-8}$ relative) and verifies global refinement across all 60 records (within $10^{-10}$ relative). `plot_level1.py` regenerates `data/mosaic_profiles.png`.

For Levels 2 and 3, `bash run_all.sh --smoke` recompiles `coulomb_mc.cpp` and `potts3d.cpp`, runs Level 1, regenerates `data/level2_data.json`, reanalyzes the 151 archived summaries and 9 full lag curves (`analyze_all.py`, 260 lags and 520 reconstructed bounds within $1.7 \times 10^{-6}$ absolute), and runs three short tests. `python3 replay_curves.py --all` replays all nine archived production curves with saved seeds; all nine match the archived JSON files byte for byte, and the regenerated Level 1–2 datasets and Figure 1 match byte for byte.

## Sources

Key references are [Tarjus et al. (2005), Eqs. (30)–(38)](https://arxiv.org/pdf/cond-mat/0509127) and [Berthier and Biroli (2011), Sec. IV.D.2 and Eqs. (31)–(32)](https://arxiv.org/pdf/1011.2578), along with [Sausset and Tarjus (2010)](https://arxiv.org/abs/0909.0201), [Turci, Tarjus and Royall (2017)](https://arxiv.org/abs/1609.03044), [Grousson, Tarjus and Viot (2001)](https://arxiv.org/abs/cond-mat/0104364), [Grousson, Tarjus and Viot (2002)](https://arxiv.org/abs/cond-mat/0111305), [Esterlis, Kivelson and Tarjus (2017)](https://arxiv.org/abs/1705.03971), [Brazovskii (1975)](https://www.jetp.ras.ru/cgi-bin/dn/e_041_01_0085.pdf), [Geissler and Reichman (2004)](https://journals.aps.org/pre/abstract/10.1103/PhysRevE.69.021501), and [Janke and Villanova (1996)](https://arxiv.org/abs/hep-lat/9612008).

## What remains open

The domain size distribution, size entropy, local overlap, independent Poisson switching, and additive thermal term are phenomenological inputs. The lattice spin controls probe aspects of ordering and relaxation with finite-size, sampling, and equilibration uncertainties. None of these calculations identifies the local geometry of a supercooled molecular liquid; a microscopic test in ordinary off-lattice 3D liquids with independent measurements of icosahedral and crystal-compatible order, constant-pressure $c_p(T)$, and spatially resolved dynamic correlations remains open.
