# PC-012441 revision report

## Result

This is a partial answer within one-loop coupled-channel SU(3) IAM. With GNP02 and a chiral-limit decay constant of 80 MeV, the all-cuts shadow pole (sheet V, crossing all three cuts), which is adjacent to the physical amplitude once all three pseudoscalar thresholds merge at s = 0, ends at the pure SU(3) singlet 312.02 − 144.72i MeV (spanning (306.6–312.1) − i(126.9–184.9) MeV across ten published LEC sets), alongside the scalar octet at 421.51 − 324.90i MeV. The GNP02 pole at 415.00 − 217.99i MeV (415.0 − 218.0i MeV) is the pole continued across the ππ cut only (label II); it tracks the physical-mass σ with its original cut label and is not adjacent to the physical amplitude in the chiral limit. Oller and Oset (1999) already found finite chiral-limit singlet and octet scales in N/D (quoted in Oller 2020 as roughly 400 − 250i and 500 − 350i MeV), and Peláez, Rabán, and Ruiz de Elvira (2026) already showed one-loop IAM trajectories; the stated addition here is limited to the closed-form massless one-loop reduction, the certified bounded-domain pole counts across eight continuation labels, and the ten-LEC-set scan.

The local exclusion of poles near s = 0 applies only to the exactly massless amplitude (m_u = m_d = m_s = 0) at fixed finite parameters. Along the positive-mass approach with small equal common masses M_π = M_K = M_η = M0, the plain IAM generates distinct unphysical real subthreshold poles following the leading singlet Adler zero with E/M0 → √2/3 ≈ 0.4714 on all eight continuation labels (9.715570–9.715628 MeV at M0 = 20 MeV and ≈ 2.363051 MeV at M0 = 5 MeV for GNP02 at F0 = 80 MeV). Interval arithmetic checks the sign change in each of the 16 brackets to ±10⁻¹⁰ MeV. The modified-IAM check is confined to the decoupled singlet.

The second revision round updated the issue summary (`ISSUE.md`, including title, `Result`, and `Sources used`), added a matching `README.md`, aligned `result.json`, upgraded `massless_certificate.py` (`CERTIFICATE.md` §§1–3; `solution.md` §§3.2, 4.1–4.2) to certify the §1 all-eight-label spectral-norm disk (`0 < |E| ≤ 206.9 MeV` for GNP02, `> 203.1 MeV` across all ten LEC sets), zero-free real- and imaginary-axis boundary strips (`[200, 1200] × [-1, 0]` and `[0, 1] × [-700, -200]` MeV, closing the entire punctured domain `([0, 1200] × [-700, 0]) \ {0}` MeV across all eight labels), the Global Sheet V Theorem uniqueness ratios and integer-interval global upper bounds (`Re E1/F0 < 3.9020`, `|E1|/F0 < 4.5283`, `Re E8s/F0 < 5.6835`, `|E8s|/F0 < 6.6533`, cross-checked against `rigor_summary.json`), and all 30 printed poles of `solution.md` §4.2 across all ten LEC sets to `±0.05 MeV`, upgraded `adler_certificate.py` (`CERTIFICATE.md` §5; `solution.md` §3.3) with first-order dual-number integer intervals to certify strict monotonicity (`d/dx det(D/u) < 0`) across both all 16 `±10⁻¹⁰` MeV brackets and the entire `x ∈ [0.20, 0.36]` search interval (proving global uniqueness and simplicity on `[0.20, 0.36]` for every label), added an algebraic uniqueness proof (`CERTIFICATE.md` §3) and all-eight-label M0 = 0 physical-rim adjacency check in `review_checks.py` (showing upper-I matches lower-V uniquely to ≤ 2.73 × 10⁻⁹ at δ = 10⁻¹⁰ GeV² while every other label differs by > 0.35 and lower-II by 1.11–2.08 in matrix norm and 0.340–0.742 in the ππ element, documented in `solution.md` §7), added a 50-digit `mpmath` μ-independence check for label II (`414.996616018 − 217.989382831i MeV`, `< 10⁻⁴⁵`) in `rigor_checks_and_plots.py` and a full subthreshold reduced mIAM denominator check (`H_V(x) > 1.469, 1.497` on `[0.01, 3.99]`) in `review_checks.py`, and extended `verify_submission.py` to enforce consistency across all summary texts, dual-number derivatives, ten-LEC-set certificates, and numerical tables.

## Reproduction

From the submission directory, run the fast verification checks:

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 review_checks.py
python3 adler_certificate.py
python3 massless_certificate.py
```

Run `bash reproduce.sh` to rebuild all 12 JSON tables and three figures from scratch under single-threaded execution and run `verify_submission.py`. Tested with Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3, SymPy 1.14.0, mpmath 1.3.0, and Matplotlib 3.10.8.

## Verification

A clean-folder reproduction run starting with only the source scripts, documentation, and `result.json` passed with exit code 0, and all 12 regenerated JSON files and three PNG figures matched byte for byte. Independent off-root transcriptions agreed within 6.05 × 10⁻¹⁵ (160 massless determinants) and 3.25 × 10⁻¹⁵ (90 positive-mass partial waves). Six reverse half-step continuations agreed with forward trajectories within 1.8 × 10⁻¹¹ MeV at shared nodes. `verify_submission.py` confirmed consistency across `solution.md`, `CERTIFICATE.md`, `README.md`, `ISSUE.md`, `RESPONSE.md`, and `result.json`.

## Sources and tools

* [Oller and Oset, Fig. 9 and text before Eq. (76)](https://arxiv.org/abs/hep-ph/9809337) and [Oller, §3.4](https://arxiv.org/abs/1909.00370) for prior chiral-limit results and rounded complex poles.
* [Peláez, Rabán, and Ruiz de Elvira, Fig. 6](https://arxiv.org/html/2606.14634v1) for the earlier IAM trajectories, sheet interpretation, and finite singlet and octet scales.
* [Gómez Nicola and Peláez, Appendix B](https://arxiv.org/abs/hep-ph/0109056) for the scattering amplitudes, input tables, and crossed cuts; [Gómez Nicola, Peláez, and Ríos, Eqs. (11)–(16)](https://arxiv.org/abs/0712.2763) for Adler artifacts and the scalar modified IAM.
* [Nebreda and Peláez](https://arxiv.org/abs/1001.5237), [Bijnens and Ecker](https://arxiv.org/abs/1405.6488), and [Molina and Ruiz de Elvira](https://arxiv.org/abs/2005.13584) for LEC inputs and auxiliary variations.
* [Bijnens et al.](https://arxiv.org/abs/hep-ph/9707291), [Colangelo, Gasser, and Leutwyler](https://arxiv.org/abs/hep-ph/0103088), and [Zwicky](https://arxiv.org/abs/2312.13761) for the auxiliary two-loop SU(2), threshold, and dilaton comparisons.
* The earlier platform record on [lattice-constrained pion scattering](https://arxiv.org/abs/2304.03762), [gravitational form factors](https://arxiv.org/abs/2508.18537), and [pion-mass variation in a coupled model](https://arxiv.org/abs/2401.08379).

## Remaining limitations

The one-loop extrapolation leaves the nonperturbative three-flavor QCD endpoint open. The plain IAM can have overlapping crossed and right-hand cuts at unequal masses (with the 500 MeV rim-mismatch diagnostic retained). Trajectory tracking relies on discrete continuation along specified paths (with the fixed-trace diagnostic excluded from endpoint evidence). Certified pole counts apply to the massless one-loop model, the specified complex-energy rectangle (excluding the real axis), and the eight channel-sign continuation labels. No full coupled-channel modified IAM, two-loop SU(3) analysis, or model-independent uncertainty is claimed.
