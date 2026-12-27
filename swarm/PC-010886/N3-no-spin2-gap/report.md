# Track 2 · Ising N3

**Computer-assisted (certified).** I obtain a gap-free mixed-correlator enclosure from the whole interval $1/2\le\Delta_\sigma\le0.588$, strictly wider than the N1 starting interval $[0.505,0.5405]$. There is a relevant even scalar in $\sigma\times\sigma$, and
\[
   0.51814575<\Delta_\sigma<0.518154,\qquad
   1.412576<\Delta_\epsilon<1.412675 .
\]
The widths are $0.00000825$ and $0.000099$. The piecewise bounds in §1 of the notes reduce the remaining area to at most $5.91\times10^{-10}$. With positive $\lambda_{\sigma\sigma\epsilon}$, the bounds also give
\[
 1.051825245<\lambda_{\sigma\sigma\epsilon}<1.0518791807,\qquad
 1.5320858082<\lambda_{\epsilon\epsilon\epsilon}<1.5327412435 .
\]

Assume a unitary 3D CFT with internal $\mathbb Z_2$, one relevant odd scalar primary $\sigma$ in the stated window, at most one relevant nonidentity even scalar primary and a stress tensor. Use ordinary reflection-positive convergent OPEs with a unique vacuum and relevance $D<3$. All other scalar primaries may be at or above three. The only lower bounds on spinning exchanges are the ordinary unitarity bounds $D\ge\ell+1$. There is no assumed separation of the stress tensor from another spin two, twist gap, OPE estimate, or central charge input. In fact the main certificate does not need stress exchange. The conditional result does not establish the existence or uniqueness of a CFT or a lattice scaling limit.

## How to reproduce

Work in `submission/`. Run the following commands on Linux with Python 3.10 or later, NumPy, Python headers, `g++` with C++17 support and GMP headers and library.

```sh
sha256sum -c output/checker.sha256
python3 verify.py
```

The first command checks input identity. The second checks the proof independently of the search. The 1,785 functional records comprise 1,298 dimension exclusions, 29 OPE records and 458 supplementary records. It compiles `intops.cpp`, uses up to eight workers, checks every input functional, all infinite remainders and continuous ranges, and checks the region covers. Its numerical dependencies do not include a conic optimizer. See [NOTES.md](NOTES.md) §§1–7 and 9 for the dimension proof, and §17 for the final coupling bounds. [result.json](result.json) is the formal result statement.

**Computer-assisted (certified).** I ran the full verifier in an isolated directory containing the 34 files in `output/checker.sha256`, pinned to eight logical CPUs. The verifier reported PASS in 1876.9 seconds, with total elapsed time 31 minutes 34.43 seconds including cleanup. See [the verification log](output/verify.txt) and [the input check](output/manifest.txt).

* For a small first check, `python3 quick.py` uses just Python and NumPy. It verifies an order-nine mixed exclusion of $[0.5005,0.56]\times[0.9,1.23]$ in about 15 seconds, checking the first 24 records with full integer tables. This includes the entire generalized-free curve in N1. The full enclosure requires `verify.py`.
* `python3 geometry.py` performs a second coverage sweep with axes reversed. `python3 claims.py` compares printed bounds against their targets. The main cover and its dependencies can be inspected in [atlas.html](atlas.html) locally. Rebuild that map with `python3 search/atlas.py`. The map has no role in certification.
* `python3 diagnostics.py` runs the separate arithmetic, small-case and numerical tests. These also use mpmath and the exploratory scripts' dependencies. `python3 review.py` performs a separate highest-order check without table compression. `python3 baseline.py` rechecks seven selected signs entirely on the Python integer path. `python3 search/history.py` checks discovery records. See [search/README.md](search/README.md) and [output/](output/).
* From the run root, `python3 check.py submission` is only a format test. It reports a valid submission with claimed verdict `proved`. It does not judge the signs or the analytic arguments.

## What changes without the gap

**Proved reduction.** I used the antipodal radial frame with a specific reweighting of the mixed block. Reflection positivity gives positive state coefficients, with an angular-spin sign for the alternating ordering. Below a chosen grouping threshold I compute a finite set of moments by exact polynomial division in the radial Casimir recursion. For all energies beyond the grouping, each functional has a sign on the entire compactified energy and angular-momentum range. Thus no uncontrolled tail is dropped. I combine the isolated even and odd scalar terms using the same three-point constant. Some of the difficult dimension boxes require unconditional ratio and size estimates on the whole box first. All signs are established on closed rectangles with rational, quadratic-integer or outward-bounded arithmetic. The endpoint $\Delta_\sigma=1/2$ has a short harmonic proof in §7.

**Computer-assisted (certified).** The records extend the lower endpoint of the earlier N2 result to unitarity and the no-gap upper endpoint beyond N1. If one starts as high as $1.1$, a sufficient additional restriction *only above* $s=0.588$ is to remove the **open interval** $(3.135,4.85)$ from coupled even spin two. Thus all spin-two dimensions in $[3,3.135]$ can still be allowed. Removing $(3.1,5.5)$ there suffices through $1.352$. Sections 11 and 14 give weight versions of both kinds of conditions. With no extra restrictions in the main window, §§13 and 15 show that even the spin-two weight near three and in $(5.37,5.63)$ must be nonzero. For example, in the Legendre normalization of the notes,
\[
   0.282<\sum_{\ell=2,\ 3\le D\le 3.01}
        \kappa_{\sigma\sigma\mathcal O}^2(4r_*)^{D-3}<0.283745,
       \qquad r_*=3-2\sqrt 2 .
\]
This concerns total primary weight and does not identify the first operator above the stress tensor. A separate upper estimate incorporating the varying $s$ and the Ward conversion in §13 give $C_T/C_B>0.946518$ without any gap, with $C_B$ for one real free scalar.

**Proved limitation.** For each fixed finite list of Euclidean derivative tests, positive identical-scalar data with nonzero stress survive on $\Delta_\epsilon=2\Delta_\sigma$ throughout N1. The argument in §8 spans the stress response by the Wick tower, retaining positivity by taking the stress weight sufficiently small. It extends to continuous compact-open tests and an open tube around the curve. [TANGENT.md](TANGENT.md) also gives an exactly crossing-symmetric first variation and positive data with full compact-set crossing error $O(p^2)$ at small squared stress weight $p$. The weight and the tower corrections can depend on the tests. This does not construct a fixed positive-stress solution of infinite crossing. There is a related finite-test obstruction for mixed Wick powers at $s\ge1$. **Computer-assisted (certified).** A separate success with the single correlator is the mandatory scalar weight in $(1.001,1.479)$ throughout N1, even with arbitrarily many scalars, in §16.

**Computer-assisted (certified), with analytic estimates.** With the Wick leading dimension $e=2s$ in N1, full crossing requires $\lambda_{\sigma\sigma\epsilon}^2+\frac12(1+\cos(2\pi s))\,\kappa_T^2\le 2$. Thus the exact Wick coupling cannot persist in the presence of stress. [DIAGONAL.md](DIAGONAL.md) also proves a quantitative error of $O(1/m)$ for the same conclusion at derivative order $m$, without a restriction on how many spins change. Its polynomial comparisons are in the verifier. This improves on the diagonal case of the generalized-free upper bound in [Paulos and Zheng](https://arxiv.org/pdf/2107.01215), (3.15), by measuring a loss due to stress. [SUMRULE.md](SUMRULE.md) gives an explicit positive sum over radial energies, an error estimate with only finitely many derivatives, and a version (G17) throughout the surviving single-correlator range on both sides of $e=2s$. [STABILITY.md](STABILITY.md) shows that saturation at $e=2s$ fixes the entire Wick function and gives quantitative conclusions for finite jets and perturbed scalar data. It also identifies the limiting contact term under a near-saturation condition, to be compared with Paulos and Zheng (5.10)–(5.12). The final comparison in (W22) gives a second-order loss even after including every descendant of the leading scalar. Whether a full solution with stress exists with a reduced coupling at $e=2s$ remains open here. The guide at the end of §8 lists the analytic supplements by question. None of these supplemental analyses is required to verify the main mixed enclosure.

**Proved.** Full identical-scalar crossing with a stress term requires twist below $2s$ at every sufficiently large even spin, by [SPIN.md](SPIN.md). Its §8 also gives a finite-order result. With the stress weight bounded below in N1, crossing through order $m$ forces this conclusion at every sufficiently large even spin up to $c m$ for some constant $c>0$. Even allowing conserved currents at all such spins is insufficient if the twists there belong only to the two sequences $1+2n,2s+2n$. Under that restriction in each bounded twist band, at sufficiently high spins, [RIGIDITY.md](RIGIDITY.md) proves that the only solution is Wick for $1/2<s<3/4$. This last statement is an obstruction for a restricted spectrum and no such restriction enters the enclosure.

**Refuted.** If the initial upper bound is removed altogether in addition to the gap, the remaining hypotheses do not imply an Ising island. Section 12 checks a product of two copies of the bosonic local algebra of a free Majorana fermion. Their swap gives the internal symmetry, with $(s,e)=(2,2)$ and zero $\lambda_{\sigma\sigma\epsilon}$. This is an actual counterexample to that stronger variant. The largest possible gap-free starting window and all-order single-correlator exclusion with positive stress in N1 remain open here.

## Sources and tools

I used the supplied collection and issue snapshots, with public results through **25 December 2026**. The literature search included arXiv, journal articles, Zenodo, DataCite, GitHub, Hexagon and Physics Commons. I make no priority claim. Precise source locations, assumptions and comparisons are in [NOTES.md §10](NOTES.md) and alongside the proofs.

* [Reehorst, arXiv:2610.20701](https://arxiv.org/pdf/2610.20701), Theorem 2 (8.3), §10, Lemmas 11–14 and Appendix G, with [Zenodo](https://doi.org/10.5281/zenodo.21708207), is the exact reference for N1 and the mixed setup.
* The strongest earlier wider-window result I found is [Physics Commons #6652](https://github.com/OpenRSI-Foundation/physics-commons/issues/6652), Theorem 1, with upper endpoint $1.1$ under the $11/2$ gap and inner box $(0.5095,0.5260)\times(1.26,1.48)$. I inspected the pinned proof, checker and recurrence. [Physics Commons #4312](https://github.com/OpenRSI-Foundation/physics-commons/issues/4312), Theorems 1–3, gives exact OPE bounds. I checked the statement and argument. Neither earlier certificate is a dependency.
* [Kos, Poland and Simmons-Duffin](https://arxiv.org/pdf/1406.4858), (3.2)–(3.5) and (3.9)–(3.16), [Hogervorst and Rychkov](https://arxiv.org/pdf/1303.1111), (2.13)–(2.16), (3.6)–(3.12), and [Hogervorst, Osborn and Rychkov](https://arxiv.org/pdf/1305.1321), (2.3)–(2.7), provide crossing and block conventions. I also compared the radial and scalar results cited in §10. The mixed numerical benchmarks include [Kos et al.](https://arxiv.org/pdf/1603.04436), (2.3)–(2.5) and Fig. 1, and [Chang et al.](https://arxiv.org/pdf/2411.15300), Table 1 and §4. None of the numerical islands is an input to the proof.
* The Mellin estimates are related to the discussion in [Penedones, Silva and Zhiboedov](https://arxiv.org/pdf/1912.11100), (30), (33)–(37). The first-variation argument takes inspiration from the Mellin representation and contact freedom in [Gopakumar and Sinha](https://arxiv.org/pdf/1809.10975), (2.1), (2.8), (2.11). I derive the relevant residues and bounds.
* Tools included Python, exact integer and rational arithmetic, C++ and GMP, NumPy, SciPy, Clarabel, mpmath, web and repository searches, text extraction from papers, and local shell scripts. The exploratory optimization used floating point. Only checked integer witnesses and explicitly bounded arithmetic enter the certified calculation.

