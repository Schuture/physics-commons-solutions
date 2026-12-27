# Revision report for PC-013896

## Main result

The 23-run classical SU(3) fit gives a low-conductivity normalization of $7.05\pm0.42$ with conditional fit errors. All four fitted points below $\tilde\sigma=0.29$ use $aN_cg^2T=1.5$. The central fixed-three-flavor mapping spans $\tilde\sigma=0.0763$–$0.2003$ at 0.5–100 GeV. We propagate the slope estimate (6.17), Hamiltonian comparators (7.81–11.45) and normalizations inferred from independent spacing checks. The resulting sensitivity range is $G=5.81$–$11.45$. At 1 GeV the central $\Gamma_s/T^4$ is 0.008934. Its separate plateau and scale intervals are [0.007389, 0.01430] and [0.004164, 0.02366].

At 1, 2 and 3 GeV the preliminary Lattice 2023 continuum fit with common three-flavor running is 2.776, 2.633 and 2.578 times the central model rates. It exceeds the upper scale edges by 4.8%, 22.7% and 30.7%. Scale and plateau variation together cover those central poster values. These ranges carry no probability assignment. The corrected Bonanno et al. reference is in the replacement issue text, solution, result and reply.

At $\tilde\sigma=0.10$, 12 independent chains per spacing give rescaled $F$ of 5.77 ± 1.01, 7.22 ± 2.09 and 7.89 ± 1.26 at $A=1.2,1.5,2.0$, respectively. These estimates use lag $\Delta t N_c g^2T=12$. Changing only the cooling depth at $A=1.5$ from 0.75 to 1.50 gives a paired shift of $-0.56\pm0.31$. The spacing check informs the systematic only. The three spacings and short trajectories do not establish a continuum limit.

## Reproduction and checks

Run the following from the revised submission directory using the archived inputs.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 running_and_matching.py
python3 analyze_spacing.py
python3 match_and_analyze.py
python3 paper_tables.py
python3 verify_analysis.py
python3 make_figures.py
```

An offline rebuild from inputs and source files reproduced all seven generated CSV files, three generated JSON files and five figures byte for byte. Section 6 of `solution.md` gives the optional C++ commands. The tested environment used Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3, Matplotlib 3.10.8 and GCC 11.4.0 with one OpenMP thread. The publication inputs were checked with web search, PDF inspection, `pdftotext` and `curl`. The two raw ancillary file digests and the selection for the packaged CSV are in `inputs/README.md`.

* `verify_analysis.py` checks all 237 historical lag conversions, repeats the fits by normal equations and QR decomposition, and checks the rate columns independently. Across 192 temperatures from 0.5 through 10 GeV and three scales, the maximum relative rate shift under independent running and matching is 0.042% or less. For the 61 poster evaluations from 0.2 to 3 GeV it is below 0.067%.
* `analyze_spacing.py` recovers all 288 lag records of the new chains and paired controls from their histories. `verify_analysis.py` independently checks the chain errors by jackknife and inverts the model for each spacing by root finding. A fresh C++ build reproduced the self-test and seven selected trajectory/log pairs byte for byte. These were the first two seeds at $N_s=9,12$, the first seed at $N_s=15$ and the first two paired cooling controls.
* `inputs/audit_sources.py` verified the 33-run selection of input fields and all 982 paired ancillary rows against the original files.
* `paper_tables.py` checks the tables printed in the solution. `rates_2p1.csv`, `poster_comparison.csv` and `extrapolation_check.csv` give the numerical comparisons. The independent numerical tests supplement the platform format check.
* `inputs/selftest.txt` records the operator and evolution tests. The original submission provides lag summaries for the 33 historical runs. The supplied data support recomputing their reductions, with the statistical limitations described in Section 2.

## Sources consulted

The platform problem, issue, review and original submission set the scope and supply the historical data. The following sources support the comparisons and model inputs.

* M. Barroso, G. D. Moore and J. H. Weber, [Lattice 2023 poster](https://indico.fnal.gov/event/57249/contributions/270661/attachments/169511/227503/PosterLattice2023.pdf), Eq. (7) and Fig. 4, for the preliminary 4D comparison.
* C. Bonanno, F. D'Angelo, M. D'Elia, L. Maio and M. Naviglio, [arXiv:2308.01287v3](https://arxiv.org/abs/2308.01287v3), Table II and the ancillary [logarithmic](https://arxiv.org/src/2308.01287v3/anc/sphaleron_rate_2p1QCD_vs_T_ans_log.dat) and [power-law](https://arxiv.org/src/2308.01287v3/anc/sphaleron_rate_2p1QCD_vs_T_ans_pow.dat) fits.
* [Moore and Tassler](https://arxiv.org/pdf/1011.1167), Eqs. (1.3)–(1.5), (4.1), Secs. II and V and Table III, for normalization, spacing convention, limitations and comparison. [Guin and Sharma](https://arxiv.org/abs/2604.07256) provide the prior ultrasoft study. [Barroso Mancha and Moore](https://arxiv.org/abs/2210.05507) provide the separate pure-glue reference.
* [Arnold and Yaffe](https://arxiv.org/abs/hep-ph/9912306), [Laine, Schicho and Schröder](https://arxiv.org/abs/1911.09123), [coupling evolution](https://arxiv.org/abs/hep-ph/9701390) and [mass evolution](https://arxiv.org/abs/hep-ph/9703284) for perturbative inputs. Additional context on high temperatures and time scales came from [arXiv:2603.01577](https://arxiv.org/abs/2603.01577) and [arXiv:2601.08221](https://arxiv.org/abs/2601.08221).

## Remaining limitations

The correction distinguishes preliminary 4D evidence through 3 GeV from lower-temperature measurements and their extrapolations. A controlled continuum result at physical light and strange masses for the long-time observable remains open. The classical model uses unprojected noise and encodes quarks only in perturbative inputs. Its weak-coupling limit is imposed. The analysis leaves cutoff effects, axial feedback and the onset of the weak-coupling law in QCD unresolved.
