# PC-002360 revision report

## Main result

The result remains partial. In the stated spin-bundle sector the quotient and CP action constrain the sum of bare boundary angles modulo $2\pi$. The leading triangular texture on the positive-sign branch gives a vanishing tree-level determinant phase and a CKM angle of 1.12347 radians. The model is an effective theory with tuned singlet masses.

The split triplets shift $1/\alpha_6(M_c)$ by $-3.57814$. The old running also counted twice the number of Dirac triplets in each vector-like pair. Counting four per pair and resolving their physical thresholds gives $1/\alpha_6(M_c)=21.226$. We impose $8.773\times10^{16}$ GeV as a conservative Wilson scale. There, one allowed unit coefficient induces $3.48149\times10^{-10}$ in the determinant. For the conditional distribution in Section 6 of [the solution](solution.md), the selected phase terms give a median of $1.1771\times10^{-9}$ and a pass fraction of 0.04617 in 100,000 draws. Independent integration of the same linear distribution gives 0.04666. The former generic stability claim is withdrawn.

These tests keep the fitted couplings and matched scalar potential fixed. The dimension-six coefficients range from $-5.6$ to $5.6$ and the portals from $-1$ to $1$. Each unit portal shifts a mass entry by $2.00\times10^{32}\ {\rm GeV}^2$, over $10^{13}$ times either retained diagonal $\eta$ mass squared. All five scale pairs previously identified as safe admit a violating mass perturbation at the working cutoff. The revised 30-point scan uses a matched singlet vacuum at each scale.

## Reproduction

In the folder containing this report and the Python files, run

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 verify_nb_uv.py
python3 audit.py
python3 determinant_bound.py
```

The numerical inputs are in [fit_input.json](fit_input.json) and the source files. The original fit is frozen at its real pre-mixing matrices. No external data or network access is required. The tested versions are Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 and mpmath 1.3.0. Only the independent audit needs mpmath. Run with assertions enabled.

- [verify_nb_uv.py](verify_nb_uv.py) checks the projection and selection rules. [benchmark.py](benchmark.py) reconstructs the vacuum, the colored spectrum and one-loop running. [thresholds.py](thresholds.py) computes the reference and neutral scalar contributions. [quality.py](quality.py) forms the correlated determinant responses and performs the scan. They generate [results_data.json](results_data.json).
- [audit.py](audit.py) imports none of those modules. It reconstructs the threshold shift from $\log|\det Y|$, solves the six Cartesian stationary equations in a fixed gauge, evaluates full mass-matrix loop traces and derivatives of complex determinants with 60-digit arithmetic, and checks the Monte Carlo fraction against Fourier inversion. It also tests the portal expansion by diagonalizing seven mixed scalar modes at selected inputs. The independent grid witnesses in [audit_data.json](audit_data.json) vary only one coefficient at a time.
- [determinant_bound.py](determinant_bound.py) uses exact rational arithmetic to bound the omitted orders in the selected mass determinant phases, conditional on loose input intervals. The triangular distribution of a single pair of independent coefficients bounds the working pass probability below 0.0511 even after allowing for this error. This check is part of the audit and can also run independently without third-party packages. [CERTIFICATE.md](CERTIFICATE.md) gives the argument and scope.
- [RESPONSE.md](RESPONSE.md) addresses the review in order. [result.json](result.json) gives the narrowed platform claim. The platform format check verifies file presence and JSON structure only.

### Finding the results

The table gives the JSON keys for each review point. In the numerical files, `X` in a triplet mass or threshold label refers to the lower two components of the quark multiplets.

| Review point | `results_data.json` | `audit_data.json` |
|---|---|---|
| 1. Triplet masses and running | `colored_spectrum`, `rg_running` | `running`, `spectrum` |
| 2. Phase and stability | `loops` and the `theta_budget` entries `comparisons`, `sensitivity`, `working`, `convergence`, `former_window`, `scan` | `single_unit_direct_phase`, `split_yukawa_quantiles`, `distribution`, `conditional_bounds`, `grid` |
| 3. Portal shifts and curvature | `portal_matching`, `potential` | `scalar_mixing` |

## Sources consulted

The starting materials were the problem statement and prior-result list, the posted issue, the three review requests, and the submitted solution, numerical script and JSON files. The calculations used Python and the packages above. Additional checks used Ruff for Python, markdown-it-py for tables and KaTeX for equations. The following papers and notes were consulted for conventions and the boundary with prior work.

- [Benabou et al., Clearing up the Strong CP problem](https://arxiv.org/html/2510.18951v1) for the higher-dimensional gauge interpretation.
- [Vecchi, Section II](https://arxiv.org/html/2507.10680v1#S2) for the quotient, topological charges and matching argument.
- [Asadi et al., Chiral Nelson–Barr Models](https://arxiv.org/abs/2212.03882) and [Valenti and Vecchi, Super-Soft CP Violation](https://arxiv.org/abs/2106.09108) for the earlier field-theory constructions.
- [Arzate and Iascau](https://arxiv.org/abs/2610.30773) and [Yokozaki](https://arxiv.org/abs/2610.08002) for the scope of the relaxion and supersymmetry results in the problem record.
- [Dine and Draper](https://arxiv.org/abs/1506.05433) and [Valenti and Vecchi on the CKM phase](https://arxiv.org/abs/2105.09122) for radiative and quality issues.
- [Alves and Nishi, Effective description of Nelson–Barr models and the theta parameter](https://arxiv.org/html/2506.03257v1#S7) for the distinction between the leading logarithm and matching terms.
- [Particle Data Group, QCD review, Eq. (9.3)](https://pdg.lbl.gov/2024/reviews/rpp2024-rev-qcd.pdf#page=2) for the Dirac flavor normalization and the running variable.
- [University of Texas QCD beta-function notes, Eqs. (102)–(104)](https://web2.ph.utexas.edu/~vadim/Classes/2019f/qcd-beta.pdf#page=20) for the separate Weyl and Dirac index factors.
- [Serone, Section 3](https://arxiv.org/pdf/1205.6207#page=6) for the 5D cutoff convention and its uncertainty.
- [Dreiner, Haber and Martin](https://arxiv.org/abs/0812.1594) and [ETH Zurich quantum field theory notes](https://edu.itp.phys.ethz.ch/hs14/QFT1HS14/QFT1HS14Notes.pdf#page=81) for background on spinor conventions.

## What remains open

The disconnected gauge group, allowed bundles, CP-invariant measure and aligned high-scale VEVs are hypotheses. A microscopic completion, the twisted-anomaly check, selection of the determinant sign and stabilization of the hierarchy are missing. Portal draws require retuning the matched mass matrix. The calculation omits general real spurion corrections to the fit, full flavor running, tower and unification thresholds, and full multi-loop matching to low-energy QCD. The finite grid checks only the specified terms and cannot exclude other parameter regions.
