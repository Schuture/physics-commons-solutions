# Report on the three-dimensional scalar gap

**Result [proved].** For \(L=\log(2/\delta)\) and every \(0<\delta\le1/2\), I obtain
\[
 W_3(\delta)\ \ge\
       \max\left\{.000625\,\frac{\delta^2}{\log L},\
                  .00929\,\frac{\delta^2}{L}\right\}.
\]
Consequently **every exponent strictly above two** is attainable. For instance \(W_3(\delta)\ge .0000594\,\delta^{2.000001}\) on the whole interval. The endpoint \(p=2\) remains open. All widths are for the spectral parameter \(\lambda\) in the question. I used the definition as given. The proofs and reproducibility files are in the submission directory. The stronger uniform double-logarithm estimate uses smooth potentials throughout.

## Period and construction [proved]

For the first estimate above the following cubic cells suffice. The side is measured in wavelengths at the **actual gap midpoint**.

| \(L\) range | \(n\) | side in wavelengths |
|---|---:|---:|
| \(\log 4\le L<8\) | \(\lceil145 L/\delta^2\rceil\) | \([37.5n,75n]\) |
| \(8\le L<228\) | \(\lceil20.25(L+8)/\delta^2\rceil\) | \([37.5n,75n]\) |
| \(228\le L\) | \(\lceil963\log L/\delta^2\rceil\) | \([400n,800n]\) |

For the second estimate use \(n=\lceil53.68 L/\delta^2\rceil\) with side in \([37.5n,75n]\) through contrast .106, and the integer-certified examples in example/CERTIFICATE.md above that contrast. The first of the seven rows used in this combination covers contrasts from .103834 to .132256, with width at least .00007770 and side between 6982 and 7750 wavelengths. For \(\log(2/\delta)\ge10^{6000}\), the supplementary ENVELOPE.md gives a larger coefficient .00375 in the first estimate, taking \(n=\lceil160\log L/\delta^2\rceil\) and side in \([400n,800n]\) midpoint wavelengths. These cells need not be primitive.

The central observation is that an approximately uniform grid in **energy** makes the one-dimensional allowed bands add in a controlled way. On the simplest grid each of three fractional parts is at most \(1/4\). Thus a gap remains between sums with different integer parts. At one energy inside this gap, the density is chosen so the scalar pencil becomes a tensor sum shifted by a constant. A bounded inverse then gives an open spectral exclusion for the pencil, with both ends of the containing gap located by free test functions. The main analytic problems are closing the trajectory while keeping the energy grid, and controlling the trace potential uniformly over the whole period.

## Where to read [proved]

- NOTES.md §§1–6 give a shorter independent proof of \(W_3\ge1.5\cdot10^{-6}\delta^2/L\), already sufficient for every \(p>2\), by rounding an angular velocity and localizing. All the estimates needed for that conclusion appear in those sections. See §7 for the audit, and §§8–9 for the guide to the other proofs.
- ACTION.md closes exact orbits by moving the band edges at fixed slit areas. ENERGY.md and MOMENTUM.md obtain exponential moments using two coordinate systems. RICE.md §§1–2 give the variable grid and a bound from vertical strips. For the sharper single-log constants, RICE.md counts excursions and TRANSFORM.md improves the estimate under exponential tilt.
- For the first displayed bound see ARCS.md. Its §6 combines the three ranges, using UNIFORM.md §7 for the first two. UNIFORM.md also gives a coefficient .0005 with periods \(300n\) throughout. The sharper construction uses one common integration parameter for the phase derivatives over all gaps. It uses the perturbed-operator argument of PARTNER.md, which identifies a phase shift by \(\pi\) in every linear coordinate with the partner in a first-order factorization. This gives a tractable formula for phase derivatives. Controlling those derivatives on two length scales permits clipping the highest excursions while keeping the low Fourier modes fixed. The proof includes separate low- and high-energy error estimates. The most delicate checks are (R4)–(R11) in ARCS.md, with (U6), (U9) in UNIFORM.md and (B8), (B12)–(B15) and (B25)–(B26) from PARTNER.md. The earlier CLIP.md gives an independent variant avoiding the partner calculation.
- ENVELOPE.md obtains the .00375 coefficient on the indicated very small range by a weighted partial fraction estimate for neighboring products and a bound on short Fourier integrals that keeps track of their lengths. The transfer of this estimate to the final spectral error is in its §§4–5.
- CHIRP.md rules out **all** gaps at sufficiently small contrast for an additive class. Normalize a proposed midpoint to 1. On two axes use finite sums of smooth chirps as in (Y1) with uniform bounds on the number of terms, scaled phase derivatives and envelopes. The periods on these axes can be up to any fixed multiple of \(\delta^{-2}\) wavelengths. Section 5 there also covers binary gratings with smoothly varying duty cycles and fast phase derivative bounded away from zero. The third axis can be arbitrary bounded periodic. The argument uses a normal form on the line away from a finite set of resonances, then a winding calculation for two transfers with fixed energy sum. This obstruction has a qualitative contrast threshold.
- TYPICAL.md proves that the unmodified line potential on the grids (V1) has oscillation at least \(.0004\sqrt{(\log n)/n}\) except on a set of phase measure at most \(e^{-n^{.01}}\) once \(\log n\ge10^5\). Thus polynomially many uniform phase trials typically cannot improve the single-logarithm dependence in the exact design of its §1.1, even with arbitrary recentering. The proof uses a contour estimate on the even part of the trace and conditional independence of a subset of roots.
- DENSE.md reduces the period for a prescribed uniform grid, with a matching necessary period up to any fixed tolerance. PACKED.md combines this with the double-logarithmic loss on an explicit, much smaller range of contrasts. It uses the local energy of the quasimomentum and shows that the line spectra before and after clipping are close in both directions below energy 2.
- SEPARABLE.md proves that exponents below two are impossible in the fully additive class and bounds the necessary length of each period. CHANNELS.md proves \(b\le10^7\delta^2\) already for \(V(x,y)=v(x)+U(y)\) with a periodic line and an arbitrary periodic plane. These obstructions include all the constructions. The supplemental capacity arguments refine the constants for fully additive media. For unrestricted media DETUNING.md proves \(W_3\le10^{70}(1+\log(1/\delta))^5\delta^{5/3}\). The restrictions in PROFILE.md and DIRECTIONAL.md concern Fourier power and angular localization. None of these upper-bound arguments is used for the lower bounds.

## Reproduction and checks

**Numerical.** Run the following from the workspace root.

~~~sh
python3 check.py submission
bash submission/run_checks.sh numerical
bash submission/run_checks.sh exploratory
bash submission/run_checks.sh compiled 2
~~~

Only the first command is the supplied format check. Its output has been “format ok, claimed verdict: proved”. It does not adjudicate any mathematical statement. The other commands run the small-case checks, exploratory computations and comparisons of the search kernels. They use the workspace's .tmp directory for new output. Captured individual outputs accompany the scripts, plus run logs named with the suffix -checks.out. For a short check of the main argument, from submission run the following.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 scripts/torus_checks.py
python3 scripts/elementary_checks.py
python3 scripts/partner_bounds.py
python3 scripts/uniform.py
python3 scripts/arcs.py
python3 scripts/envelope.py
python3 scripts/chirp.py
python3 scripts/chirp_binary.py
python3 scripts/typical.py
python3 scripts/powers.py
~~~

The numerical run included 56 scripts and the exploratory run included nine. Both runs reproduced the stored outputs byte for byte. The three compiled checks and the accelerated arithmetic comparison matched after excluding timings. All 11 integer certificate outputs matched exactly. I also ran the format check and a selection of ten tests from a fresh copy of the submission. The small cases test identities, inequality directions, discretized operators, endpoint arithmetic and worst-case constants. They are separate from the analytic proofs. The asymptotic thresholds can be far outside direct simulation, so the scripts check the local calculations on small examples and evaluate large-scale inequalities in log variables.

**Integer certificates [proved].** The proof of the finite layered results uses exact integer enclosures. To check one example from the workspace root run

~~~sh
python3 submission/example/verify.py submission/example/layers140.json
~~~

To check all rows using six workers, use either command below. The first uses plain Python. The second uses C++17 and Boost.Multiprecision for the same integer recurrences.

~~~sh
bash submission/run_checks.sh certificates 6
bash submission/run_checks.sh accelerated 6
~~~

The large rows are time-consuming. Both modes compare the results to the stored per-row outputs. The verifier proves exclusion over whole intervals by a winding count and enclosure of the traces of the two endpoint matrices. See example/CERTIFICATE.md for the proof, example/SEARCH.md for regenerating trial data, and example/combine.py for rational checks on combining the rows. The search has no role in the certified implication from the integer data. No finite-grid band plot is used as proof of a gap.

**Tools.** I used the local shell, Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3, mpmath 1.3.0, g++ 11.4.0, Boost.Multiprecision, the supplied checker, and web search and PDF reading for sources. All computation was local to the job. The elementary analytic proof requires no software.

## Sources and seed use [proved as used]

I used the 2026-12-24 freeze date. I opened the following sources before using the specified facts.

- K. Pankrashkin, [Spectral theory of differential operators, 2022](https://uol.de/f/5/inst/mathe/personen/konstantin.pankrashkin/spec22/spectral-2022-lectures.pdf), Proposition 2.7, Theorem 3.8, Proposition 3.16, Corollary 3.17 and Theorem 4.14. These supply the multiplication representation, spectral and resolvent facts, and Schrödinger domain and core statements described in NOTES.md §7. Basic calculus, linear algebra, integration, Fourier analysis and elementary probability are taken for granted.
- K. Haliste, [On an extremal configuration for capacity](https://archive.ymsc.tsinghua.edu.cn/pacm_download/116/7504-11512_2006_Article_BF02386362.pdf), Theorem 1 and proof on pp. 97–100. I used the column rearrangement idea for a supplementary upper bound, giving the required argument for Dirichlet tests directly in CAPACITY.md.
- For context I opened I. Binder, D. Damanik, M. Goldstein and M. Lukic, [Almost periodicity in time of solutions of the KdV equation](https://arxiv.org/pdf/1509.07373), Proposition 4.2, and P. Kuchment, [An overview of periodic elliptic operators](https://arxiv.org/pdf/1510.00971v4), Theorem 5.5(6). Neither is required. Exploratory searches included [Lovett and Meka](https://arxiv.org/abs/1203.5747), nonlinear discrepancy, the symplectic interpretation of phase selection, chirped gratings, and [positive-density Lieb–Thirring inequalities](https://arxiv.org/abs/1108.4246). No theorem from those searches is used.

I consulted the supplied task, heuristics, seed summary, independent review and prior-claims check. The moving roots, polynomial identity and localization idea in attempt-B §5 Lemma F and the single-energy separation in that section and attempt-A §3 are rederived in NOTES.md. The exponential multiplier device of attempt-B Appendix A.1 Lemma R is rederived in SEPARABLE.md and extended in CHANNELS.md. Upper-bound starting ideas came from attempt-B Theorem D, attempt-C Theorem A and attempt-C §1 Lemma 1. The relevant finite-dimensional arguments are included in CROSSINGS.md and TWOSCALE.md. I do not assume the correctness of any unrefereed seed theorem. The Maxwell existence result and the width heuristics in the question are background only.

## Limits and failed approaches [heuristic]

I have no log-free lower bound \(c\delta^2\) or matching unrestricted upper bound. In the additive class the residual loss is a double logarithm. The elementary absolute trace bound is of order one on a useful grid. Random phases at one point do not ensure control over the whole orbit. Rounding an exact orbit can spoil its polynomial integral, which is why the elementary proof compares locally with unrounded orbits. For the sharper estimate, directly removing excursions can change low energies too much. Even after preserving low modes the proof needs the tail of the removed part smaller than a power of the log of the grid size. Attempts to balance only the leading linear phase harmonics left significant mixed terms, and the winding obstruction for a finite sum of smooth chirps is now proved in CHIRP.md. The unrestricted upper bound loses precision for couplings between nearly opposite directions in the presence of low-frequency power. Details and failed trials are in the relevant proof files and progress.md. These results address the three-dimensional scalar target. I make no claim about the guessed optimal Maxwell or two-dimensional width laws.
