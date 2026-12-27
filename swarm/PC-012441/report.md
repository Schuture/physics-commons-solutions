# PC-012441 revision report

## Result

This is a partial answer within one-loop coupled-channel SU(3) IAM. With GNP02 and a chiral-limit decay constant of 80 MeV, the continuation of the physical-mass σ across the pion cut ends at 415.00 − 217.99i MeV. The all-cuts shadow pole becomes the pure singlet at 312.02 − 144.72i MeV. The scalar octet is at 421.51 − 324.90i MeV. The all-cuts continuation is adjacent above the common threshold. Oller and Oset already found finite chiral-limit masses. The revision compares like flavor channels and limits the stated addition to the closed-form one-loop reduction, a count in a specified rectangle and the LEC scan.

The exclusion of poles near zero applies to the exactly massless amplitude at fixed parameters. With small positive common masses the plain IAM generates real poles that follow a leading Adler zero. At 20 and 5 MeV their energies over the eight labels are 9.715570–9.715628 MeV and about 2.363051 MeV. Interval arithmetic checks the sign change in each of 16 brackets. The pole energy divided by the common meson mass tends to √2/3. These poles are distinct from the broad resonance. The modified-IAM test is confined to the decoupled singlet.

## Reproduction

From the submission directory, run the following commands.

```bash
python3 review_checks.py
python3 adler_certificate.py
python3 massless_certificate.py
```

The first script recomputes the comparisons and tests the residues and quadrature. The other two scripts use the Python standard library and integer intervals. Their assumptions and derivations are in `CERTIFICATE.md`. Run `bash reproduce.sh` to rebuild all numerical data and figures and check consistency against the manuscript and reply. The longer run includes mass trajectories and reverse continuation on finer grids. The run uses one numerical thread. Tested with Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3, SymPy 1.14.0, mpmath 1.3.0 and Matplotlib 3.10.8. The platform command `python3 check.py submission` checks format only.

## Verification

The reproduction run from a folder without generated data or figures passed. All 12 calculated JSON files and three figures agreed byte for byte with the submission. The two independent implementations were also compared away from the proposed roots at 160 massless determinant values and 90 positive-mass partial waves. The largest discrepancies divided by the greater of one and the reference modulus were 6.05e−15 and 3.25e−15, respectively. The six reverse tracks in §4.3 agreed at shared mass points within 1.8e−11 MeV. These are checks on numerical implementation. The format checker returned `valid: true` and `format ok`.

## Sources and tools

The supplied problem, issue, reviews and original solution were compared with the following sources via the arXiv text and PDF viewer.

* [Oller and Oset, Fig. 9 and text before Eq. (76)](https://arxiv.org/abs/hep-ph/9809337) and [Oller, §3.4](https://arxiv.org/abs/1909.00370) for prior chiral-limit results and rounded complex poles.
* [Peláez, Rabán and Ruiz de Elvira, Fig. 6](https://arxiv.org/html/2606.14634v1) for the earlier IAM trajectories, sheet interpretation and finite singlet and octet scales.
* [Gómez Nicola and Peláez, Appendix B](https://arxiv.org/abs/hep-ph/0109056) for the scattering amplitudes, input tables and crossed cuts. [Gómez Nicola, Peláez and Ríos, Eqs. (11)–(16)](https://arxiv.org/abs/0712.2763) for Adler artifacts and the scalar modified IAM.
* [Nebreda and Peláez](https://arxiv.org/abs/1001.5237), [Bijnens and Ecker](https://arxiv.org/abs/1405.6488) and [Molina and Ruiz de Elvira](https://arxiv.org/abs/2005.13584) for LEC inputs or auxiliary variations.
* [Bijnens et al.](https://arxiv.org/abs/hep-ph/9707291), [Colangelo, Gasser and Leutwyler](https://arxiv.org/abs/hep-ph/0103088) and [Zwicky](https://arxiv.org/abs/2312.13761) for the auxiliary two-loop SU(2), threshold and dilaton comparisons.
* The earlier platform record on [lattice-constrained pion scattering](https://arxiv.org/abs/2304.03762), [gravitational form factors](https://arxiv.org/abs/2508.18537) and [pion-mass variation in a coupled model](https://arxiv.org/abs/2401.08379).

## Remaining limitations

The one-loop extrapolation leaves the nonperturbative QCD endpoint open. The plain IAM can have overlapping crossed and right-hand cuts at unequal masses. The large mismatch of full matrix rims at 500 MeV is retained as a diagnostic. The trajectory calculations are discrete checks for specified choices of inputs and paths. The auxiliary fixed-trace path loses reliable branch identification and is excluded from the endpoint evidence. The pole counts apply to the indicated massless model, bounded complex-energy domain and eight continuation labels. No full coupled-channel modified IAM, two-loop SU(3) analysis or model-independent uncertainty is claimed.
