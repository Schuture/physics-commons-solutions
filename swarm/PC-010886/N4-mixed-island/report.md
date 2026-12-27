# A mixed-correlator enclosure for the 3D Ising data

**Computer-assisted (certified).** For the unitary three-dimensional CFT problem in block N4, the initial box [0.5, 0.5896875] × [0.5, 3] implies
**(Δσ, Δε) ∈ (0.51814722, 0.518151105) × (1.41260558, 1.41264568)**.
The enclosure contains the reference values (0.518148806, 1.41262528). Every point of the complement in the initial box is excluded, including the boundary of the smaller rectangle. Its width in Δσ is **0.000003885**. Without imposing an OPE direction the enclosure is (0.5181416, 0.518164) × (1.41253, 1.412764), of width 0.0000224. The direction scan proves the three requested rungs and gives a width below all three thresholds in N5.

**Computer-assisted (certified).** Write a = λσσε and b = λεεε for operators with unit two-point coefficient. The sign of ε can be chosen to make a positive, since zero is excluded. The joint inequalities of §9 give the following bounds.

| Quantity | Strict lower bound | Strict upper bound |
| --- | ---: | ---: |
| b/a | 1.456836 | 1.456933 |
| a | 1.05184295 | 1.05186281 |
| b | 1.53239 | 1.53247783 |

These give two-sided bounds for both quantities asked about in N6. A separate Ward-identity calculation gives c_T/c_B > 0.946537, with c_B the free real scalar normalization. The dimension and OPE calculations do not need that identity.

## Scope and proof

**Proved (setup).** Assume ordinary local unitary CFT axioms including convergent radial OPE, a unique vacuum and internal ℤ₂ symmetry. Apart from the identity there is precisely one scalar primary of each charge below dimension 3. These are σ (odd) and ε (even). All further scalars from 3 upward and all allowed spinning primaries from the unitarity bound upward are included. The assumptions include a stress tensor at dimension 3. Neither an isolated spin-2 contribution nor uniqueness of the stress tensor is imposed. The dimension and OPE inequalities even permit omission of the stress tensor. The reference numbers enter only as search guidance and a final containment check.

**Computer-assisted (certified), strengthening for CFTs.** Section 13 also allows one relevant nonidentity scalar dimension per charge with arbitrary positive multiplicities and proves both multiplicities are one. For this extension only, the argument uses crossing with different operators in the putative degenerate spaces. The default check includes two additional order-7 rows from `multiplicity.jsonl`. They can also be checked separately with `python3 multiplicity.py`.

**Proved (method).** The proof uses the two identical four-point functions and the mixed one with its permutations. A linear combination of the five Taylor crossing equations has a scalar action on odd states and a symmetric matrix action on even states. At sufficiently high radial energy it has the requisite sign on each state separately, for either sign under reversal of a scalar pair. Thus the complete tower of spins and descendants contributes with nonnegative sign by radial quantization. Only finitely many lower levels per spin need a Casimir recurrence. Exact divisions and outward interval calculations handle the entire exchanged-dimension half-lines. The closed tiles include all projective directions of (a,b) by a rational coverage test. The proof, including the treatment at shortening and the order of deductions for magnitude bounds, is in §§1–6 of `NOTES.md`.

**Computer-assisted (certified).** The original three-correlator proof uses 572 integer functionals through Taylor order 49, including 198 with projective arcs. There are 35,060 groups of sign checks. The exact partition tests 3,570 closed cells in the dimension complement and 1,589 for the enclosure without scanning. Each cell is checked in every required direction.

## Additional enclosures

**Computer-assisted (certified), joint bounds.** A further 9 affine inequalities on (Δσ, Δε, b/a, 1/a²) cut the projection down to a polygon with 12 sides, of area below 26.2541% of the scanned rectangle. The data in `projection/polygon.json` give the vertices, a lift for each vertex and nonnegative rational weights implying each edge inequality. In particular **1.05184295094 ≤ a ≤ 1.05186280189** by integer square-root comparisons. In physical coordinates (Δσ, Δε, a, b) the four-dimensional outer volume is **below 1.523%** of the dimension rectangle times the a and b intervals in the table above. At fixed dimensions the enclosing interval for a has width at most 0.00000720. At fixed dimensions and a, that for b has width at most 0.00001697. See §9 for 11 short rational certificates and a second calculation of the projected area.

**Computer-assisted (certified), spectrum.** Section 15 has 56 weight bounds. Of these, 32 give positive lower bounds on open intervals, covering 23 pairs of charge and spin. Of the open intervals, 28 are disjoint within each charge and spin, forcing at least 13 even and 15 odd primary multiplets with nonzero couplings above dimension 3. They force, for example, a further even scalar in (3.803, 3.856), an odd scalar in (5.185, 5.402) and a coupled even spin-2 primary in (5.47, 5.551). They also allow a quantitative statement near the stress tensor. If the invariant stress tensor has c_T/c_B ≥ 0.95, its even spin-2 companions in [3, 3.01) carry more than 0.0047 in total squared coupling in the normalization of Eq. (1). Such companions may be degenerate with the stress tensor.

**Computer-assisted (certified), weaker hypotheses.** Section 14 permits any number of extra scalar primaries of either charge from G upwards, retaining only one scalar dimension per charge strictly below G. These are independent calculations with smaller input boxes.

| G | Initial range of Δσ | Initial range of Δε | Enclosure of Δσ | Enclosure of Δε |
| --- | --- | --- | --- | --- |
| 2.9 | [0.5, 0.54] | [0.5, 2.9] | (0.518137, 0.518175) | (1.41245, 1.41288) |
| 2.75 | [0.5, 0.525] | [0.5, 2.75] | (0.518131, 0.518226) | (1.41232, 1.413) |

**Computer-assisted (certified), stability under small couplings.** Section 16 permits any number of additional relevant scalar primaries. Sum the squared couplings to σσ and εε for the extra even scalars and to σε for the extra odd scalars. Suppose that sum is at most 0.001 and **either** of the following holds.

* σ is a lowest odd scalar. Extra even scalars may have any dimension down to 1/2.
* Extra even scalars have dimension at least 0.50125 and extra odd scalars have dimension at least 0.51. No ordering of σ is needed.

From [0.5, 0.5625] × [0.5, 3], either condition gives **(0.51793, 0.51864) × (1.409, 1.417)** and **1.437 < b/a < 1.477**. The same proof without scanning gives (0.5176625, 0.5192325) × (1.406, 1.421). Section 16 and [the supplement](stability/README.md) give more general sufficient conditions using weighted sums reaching the scalar unitarity bound. The extra weights matter to these tests. At Δ = 0.500001 the simpler finite sign inequality has a strictly negative upper endpoint on 48 of the first 132 rows and 26 of the 45 rows for the added strip.

**Computer-assisted (certified), separate verification of §16.** For the first condition use `python3 stability/primaries.py --workers 8` and `python3 extension/strip.py --workers 8`. The checks use 132 and 45 rows respectively. For the second use `python3 stability/enclose.py --workers 6` and `python3 stability/floors.py --workers 4`. This uses 139 rows with 258 further scalar inequalities. The independent integer implementation in `alternate/stability.py`, `extension/integer.py` and `extension/integer_floors.py` verified both calculations. See `logs/alternate-stability.log`, `logs/strip-integer.log`, and `logs/floors-integer.log`. Use `python3 export_checker.py --extended clean16` to isolate these 32 files separately from the main proof.

## Reproduce

Run in `submission/` on Linux. Python 3.10 and python-flint 0.9.0 were used here. The main verifier imports no numerical optimizer. The oblique bounds and four-dimensional volume use standard Python fractions in `projection/corollaries.py` and `projection/volume.py`.

```sh
python3 -m pip install -r requirements.txt
python3 verify.py --workers 8
```

**Numerical (running times).** Require normal exit and the final `VERIFIED` line. The run with the optional Fourier comparisons, joint constraints, Ward and spectral checks in `logs/full.log` took 46 minutes 37 seconds on eight workers. For a short proof of all three requested rungs alone use `python3 verify.py --core --direct`. It gives width 0.00045 from [0.5, 0.57] × [0.5, 3]. A four-worker run exported with `python3 export_checker.py --core small`, using just six modules and six data files, took 114.915 seconds. A repeat on the final files took 95.075 seconds (`logs/final-core.log`). The eight-worker version in a fresh copy of the hand-in took 66.130 seconds (`logs/handin-core.log`). A different implementation in `alternate/` uses fixed-point integer intervals and an independent angular recurrence. Run `python3 alternate/recheck.py --workers 6` for that shorter proof (699.345 seconds in an 11-file export), or add `--refined` for width 0.000098. An order-15 option, `python3 quick.py`, also checks two-sided OPE bounds. The full parallel check includes the Ward calculation, which can also be run separately with `python3 ward.py` after verifying the rectangle.

**Computer-assisted (certified), combined check.** To isolate the 78 proof inputs in a new directory, use `python3 export_checker.py clean`. The next command works in `submission/` or in that directory. It includes the main proof, then verifies the extra conclusions including both scalar thresholds in §14. Use a new directory for the output. Run the second from `submission/`, passing `clean/replay` if the isolated copy was used. It cross-checks the tables, certificate counts, search plans and printed statement against the results of the first. The logs alone do not certify signs. The combined run took 68 minutes 45 seconds on eight workers, see `logs/everything.log`.

```sh
python3 verify_all.py --workers 8 --out replay
python3 audit_bundle.py replay
```

**Computer-assisted (certified), independent tests.** At all 572 centers and 2,288 corners of the main rows a separate implementation using the original block normalization checks the applicable identity and light inequalities, with additional regular and tail tests at the center. Use `python3 audit_points.py --workers 4`. A second check, `python3 audit_spins.py --workers 4`, tests all regular spins retained in each row at two dimensions each, 63,696 finite comparisons with exact arithmetic in ℚ(√2). An optional check of the infinite tails uses exact full-degree polynomials in the external powers, a separate Taylor recurrence and integer enclosures of √2. Run `python3 audit_tail.py` to check all 1,086 records of §§1–15 this way. Use `--stability` for 235 additional records of §16 and `--strip` for the final 39. Across five regular-spin checks and three independent tail checks, the same 1,360 distinct records give 140,892 finite comparisons and 1,144,584 tail controls. The separate `python3 audit_spectrum.py --workers 4` tests all 56 reported weights at 5,040 combinations in physical units. Run `python3 audit_index.py --integer` to cross-check the saved record sets and numbers. See `NOTES.md` §§7–10 for additional tests and failure cases.

**Numerical (presentation and search).** `coverage.html` is an offline viewer. `search/README.md` describes the exploratory Python, NumPy and SciPy code and how to reconstruct selected functionals. The integer data and verification logs are in `certificates/` and `logs/`. The format command `python3 check.py submission` in the parent directory checks file format only.

## Sources consulted through 25 December 2026

* **Computer-assisted (certified), as reported by the authors.** [Reehorst, Theorem 2, §10 and Appendices F–G](https://arxiv.org/pdf/2610.20701v1) and [Physics Commons #6652, Theorem 1](https://github.com/bochencs/pc10886-3d-ising-bootstrap-wider-window-n2/blob/05927cfa4ac309f3e62061de8c3c47c4a863c18a/PROOF.md) give prior certified single-correlator dimension enclosures with a spin-2 gap. The latter starts at [0.5005, 1.1] in Δσ, a wider upper range. [#4312, Theorems 2–3](https://github.com/xiaohuang-6/pc-10886-3d-ising-bootstrap-lambda-sse/blob/5da13683f99632b9cb051e06a761bdc562a4d6ac/proof.md) bounds a², including a conditional result without the gap. I read the supplied issue texts and pinned proofs and inspected part of the #6652 verifier. I did not rerun their certificates or rely on their data.
* **Proved (background conventions).** [Pappadopulo et al., Eqs. (5.11)–(5.17)](https://arxiv.org/pdf/1208.6449v3), [Hogervorst and Rychkov, Eqs. (2.8)–(2.16), (3.1)–(3.7)](https://arxiv.org/pdf/1303.1111v2), [Hogervorst, Osborn and Rychkov, Eqs. (2.3)–(2.7)](https://arxiv.org/pdf/1305.1321v3), and [Kos, Poland and Simmons-Duffin, Eqs. (3.2)–(3.16)](https://arxiv.org/pdf/1406.4858v1) are the main sources for the radial and mixed-correlator conventions.
* **Numerical.** [Kos et al., Eqs. (2.1)–(2.5) and (3.1)–(3.5)](https://arxiv.org/pdf/1603.04436v1) give the closest comparison for the same system. [Chang et al., Table 1](https://arxiv.org/pdf/2411.15300v2) gives the collection's reference values. [Chang et al., Tables 1 and 3](https://arxiv.org/pdf/2612.29505v1) give more precise numerical values with additional assumptions. The provenance and search limits, including Zenodo access limitations, are in `NOTES.md` §8.

The search included [Physics Commons](https://openrsi.foundation/openrsi-physics/ising-3d/), GitHub, journal records, arXiv, [Zenodo](https://doi.org/10.5281/zenodo.21708207) and [Hexagon](https://hexagonmath.org/pdf/2612.02399v2). For unitarity and the radial algebra see [Rychkov, Eqs. (3.59), (3.62), (3.70)–(3.71)](https://arxiv.org/pdf/1601.05000v2). Other references, the exact identities used, and the limits on what was checked are in §§2–4, 7–8 and 11–12 of the notes.

## What remains open

**Numerical (failed attempts).** Some numerical proposals even at the reference point appeared viable in double precision and failed on the light exchange when tested in interval arithmetic. Section 10 explains the failed conventions, mixed-field signs, conditioning and overflow tests. None of those candidates participates in verification.

**Proved (scope).** This outer enclosure does not establish that any point inside is realized by a CFT, uniqueness, or a lattice scaling limit. Extending the upper end of the starting window is a separate problem. Without a window there is a counterexample at (2,2) in §12, given by the operator algebras of two even-fermion observable theories with factor exchange. Section 11 explains why splitting the spin-2 contribution prevents this scalar system with multiplicities from giving an upper bound on the central charge.
