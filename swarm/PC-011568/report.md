# PC-011568 revision report

## Main result

The original linked deposit contains aggregate results but lacks the engine header and configuration records. This revision supplies a complete self-contained implementation (`glass2d_engine.hpp`, `preparation.hpp`, `sim_glass2d.cpp`, `prepare.cpp`) and complete raw data (`data/configs.tsv`, `data/gamma.tsv` with 47,780 rows across all 486 accepted boxes, `data/harm.tsv`, `data/modes.tsv`, `data/pw.tsv`, and `data/minima.txt.gz` with all 490 minima). The original aggregate remains available for comparison in `audit/`. The result is partial.

For the 16 states, let y be the transverse window coefficient times the squared frequency scale, p the Debye estimate in the same units and n the local count per particle up to half that scale. The relative fits give y ≈ 2.0167 p + 314.96 n and y ≈ 2.0445 p + 1.967 A4, where A4 is the rescaled integral over 0.15–0.50 of the scale. Held-out mean absolute errors are 0.1177 and 0.1197 dex. The advantage over a count alone is uncertain. A shear-modulus IQR baseline has a lower point error of 0.0855 dex under the same relative loss. At the three KA temperatures in descending order, a ceiling of 2 gives band counts 70, 76, 83 and full coverage gives 91, 96, 103. At IPL12 0.03 the new Debye estimator is 0.00841 and a frequency-preserving rank substitution gives 0.00983. Neither reproduces the published 0.018. The empirical comparison leaves the published statement about stable glasses intact.

## Reproduction

From the directory containing `solution.md` run the following commands.

```bash
python3 audit/check_deposit.py
python3 analyze_11568.py
python3 sensitivity.py
python3 audit/check_fits.py
python3 verify.py
```

`audit/check_deposit.py` checks the inventory and archived means, `audit/check_fits.py` independently rebuilds the main raw-to-fit arithmetic, and `verify.py` differentiates the potential independently, solves sparse systems and reconstructs saved local directions on eight selected minima. See `README.md` for compilation, a single-configuration example, auxiliary checks and full regeneration. Tested with g++ 11.4, LAPACK, OpenBLAS, Python 3.10.19, NumPy 2.2.6, pandas 2.3.3 and SciPy 1.15.3. Replaying all 30 small KA boxes from archived minima and independently from Monte Carlo preparation reproduced all five raw tables byte for byte. The optional command `python3 audit/replay_ka.py` repeats the first comparison. Add `--prepare` for the second. A clean regeneration from the supplied measurements reproduced the summary, bootstrap and all other derived tables byte for byte. Independent likelihood checks verified the spectral exponents and all the frequencies above 2.0 in both versions of the KA bands.

## Sources and scope

* Supplied problem, issue, review, original code, aggregate and solution. The [linked Git tree](https://github.com/Schuture/physics-commons-solutions/tree/2ad180c8cf2c82b308b895584631893c3e855594/swarm/PC-011568) was checked against the supplied files. `audit/deposit.json` records the inventory.
* E. Flenner and G. Szamel, [The origin of sound damping in amorphous solids](https://arxiv.org/abs/2406.18667v2), [published text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11988416/). See Eqs. (2) and (7), Table 1, Fig. 5B, the section on damping without defects and the simulation methods. The [Dryad record](https://doi.org/10.5061/dryad.cz8w9gjd8) was consulted for its inventory. Published comparison values come from the paper.
* Context from the problem record includes the [generalized Debye calculation](https://arxiv.org/abs/2504.15878), the [review of the harmonic theory](https://arxiv.org/abs/2505.04026) and [fluctuating elasticity](https://arxiv.org/abs/2211.01137). No external data enter the new regressions.

## What remains open

The exact effect of the historical cutoff on the original configurations is unknown. A paired test on fresh lists isolates censoring for the replacement search. It does not establish that every local direction was found. Frequencies alone do not determine their coupling to transverse strain. The asymptotic relation across interactions, the effect of equilibration, and a matched comparison with the published plane-wave procedure remain open.
