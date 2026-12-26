# PC-001891 revision report

## Main result

This is a partial result for specified domain and spin models. The corrected domain calculation uses independent Poisson switching, volume weighting, an unshifted barrier and an additive thermal term. The relative spread in domain size shrinks while the spread of log lifetimes grows. The cooperative peak is proportional to the inverse width and the thermal peak to its inverse square, in addition to their single-size factors.

Let $X=\ln(\tau_\alpha/\tau_\infty)$, $C=\max_t\chi_{4,\rm coop}(t)$, $H=\max_t\chi_{4,\rm therm}(t)$ and $S=\max_t\chi_4(t)$. The revised slopes are temperature slopes $d\ln Y/d\ln X$ at fixed $K$ in each window. Smaller frustration between successive windows keeps $\Delta E^*/T$ large as $T$ approaches $T^*$ from below. At fixed positive $K$ the barrier would eventually vanish.

| Strain law | Limiting slopes for $C,c_{\rm tot} H$ | Measured $C$ | Measured $c_{\rm tot} H$ | Measured $H$ | Measured $S$ |
|---|---|---:|---:|---:|---:|
| KKT | $1/4,1/4$ | 0.250000 | 0.250000 | 0.250001 | 0.250000 |
| Coulomb | $-0.135303,-0.201188$ | −0.135303 | −0.201188 | −0.146439 | −0.139820 |

The measurements here use $\epsilon=1-T/T^*$ from $10^{-6}$ to $2\times10^{-6}$, with $\gamma$ starting near $10^{10}$. Section 2.3 of `solution.md` gives four preceding pairs for each prescription and less extreme finite-temperature examples. At fixed $T/T^*=0.999$, lowering $K$ by six decades changes the KKT ratio $H/C$ from 0.962 to 1.014. Both share the same explicit $K^{-1}$ power. The RFOT row describes a single size.

## Reproduction

Run these commands in the replacement folder. All numerical inputs are included.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 level1_fld_mosaic.py
python3 verify_level1.py
python3 plot_level1.py
```

The first program writes `data/level1_data.json`. Its `slopes` entries contain the peak heights at both endpoints, the measured slopes and refinement runs. The second uses adaptive integration in a different variable, a covariance for the response, finite differences for the heat capacity and derivative-free peak optimization. Its 60 reoptimized peak heights agree to within $2\times10^{-9}$ relative. The maximum absolute heat-capacity discrepancy among 60 parameter records was $1.79\times10^{-8}$. Direct differences of $F$ at fixed lag reconstruct the thermal peaks to within $6.3\times10^{-8}$ relative. At seven scaled lags for each endpoint of the two final pairs, the peak-normalized sum agrees with the predicted shape to within $8.9\times10^{-6}$ absolute. An independent five-temperature fit at $K=10^{-22}$ gives $(0.249995,0.249997)$ for KKT and $(-0.135322,-0.201203)$ for Coulomb strain. The optional third command regenerates Figure 1. An additional check, `python3 verify_grid.py`, reoptimizes the peaks at all 36 finite grid points directly in the size coordinate and reruns all 60 parameter records with finer quadrature and lag resolution.

For the other models, `bash run_all.sh --smoke` includes the first two commands, recompiles the C++ programs, regenerates `data/level2_data.json`, reanalyzes the archived 151 lattice summaries and nine lag curves and runs three short tests. `python3 replay_curves.py` lists the commands for the nine archived seeds. After compilation, add a curve name or `--all` for longer replays. See Section 6 of `solution.md`. In a clean copy, the two regenerated numerical datasets and Figure 1 matched the supplied outputs byte for byte.

The spherical calculation also corrects the reduced time and the energy covariance after conditioning on both endpoint norms. A finite-cutoff check for the spherical integrals at $Q=10^{-8}$ separates the maximum grid error of $0.453\%$ from a $3.16\%$ maximum finite-cutoff deviation from the limiting theory over $|x|\le2$.

The lattice comparison separates the missing uniform-mode contribution for single-spin updates and compares Potts temperatures at fixed size. The nine full curves allow checks at 260 lags, including 520 energy bounds reconstructed from the two static responses. The other runs are represented by their original summary statistics. Missing fitted values are now JSON nulls. All nine production runs with saved seeds and full lag curves replayed byte for byte, including both Potts sizes and the $L=20$ Ising examples at $Q=0,0.02,0.10$.

## Sources and tools

The problem, posted issue, three review requests and original solution, code and datasets define the scope of the revision. The main source checks were [Tarjus et al. (2005), Eqs. (30)–(38)](https://arxiv.org/pdf/cond-mat/0509127) for the distribution and dielectric weighting and [Berthier and Biroli (2011), Sec. IV.D.2 and Eqs. (31)–(32)](https://arxiv.org/pdf/1011.2578) for the open question and the ensemble dependence of the thermal term.

Other references checked for context include [Sausset and Tarjus](https://arxiv.org/abs/0909.0201), [Turci et al.](https://arxiv.org/abs/1609.03044), [Grousson et al. (2001)](https://arxiv.org/abs/cond-mat/0104364), [Grousson et al. (2002)](https://arxiv.org/abs/cond-mat/0111305), [Esterlis et al.](https://arxiv.org/abs/1705.03971), [Brazovskii](https://www.jetp.ras.ru/cgi-bin/dn/e_041_01_0085.pdf), [Geissler and Reichman](https://journals.aps.org/pre/abstract/10.1103/PhysRevE.69.021501) and [Janke and Villanova](https://arxiv.org/abs/hep-lat/9612008).

Calculations used Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3, Matplotlib 3.10.8, Bash and g++ 11.4.0 with C++17. SymPy 1.14.0 was used to cross-check algebra. Markdown and formula checks used Mistune 3.1.4 and latex2mathml 3.78.1. From the parent directory, `python3 check.py submission` returns `format ok`. It checks file presence, minimum text lengths and parseability of the result. It does not assess the physics.

## What remains open

The distribution, entropy per domain, local overlap and thermal model are inputs. The lattice spin controls test aspects of ordering and relaxation with finite-size, sampling and equilibration uncertainty. None of these calculations identifies the local geometry of a supercooled molecular liquid. A microscopic test with independent measurements of icosahedral and crystal-compatible order, a constant-pressure specific heat and spatially resolved dynamic correlations through relaxation remains open.
