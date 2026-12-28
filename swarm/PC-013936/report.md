# Initial ballistic atom-count slope after the condensate quench

## Main result

**Proved as an all-orders prediction of paired quench hydrodynamics. Heuristic for the full microscopic quantum limit.** In the thermodynamic one-dimensional condensate of density \(d\), switch to interaction \(2c\delta(x)\), \(c>0\), with dispersion \(k^2\). Count once at the final time. The interval slope differs from the stationary ballistic fluctuation theory (BFT) used by [Horváth, Doyon & Ruggiero, §VI B](https://doi.org/10.1103/gds2-l18d). The first difference is negative at order six for every finite \(c/d>0\). Both partners must use a single fluctuating occupation in the initial state. In coordinates with straight trajectories this gives the bare sign twice, in the effective choice of reservoir and in the tilt. The physical partitioning problem still uses a dressed sign.

With the measure \(dk/(2\pi)\), the LL kernel \(K(k,q)=2c/[c^2+(k-q)^2]\), \(K^-(k,q)=K(k,q)-K(k,-q)\) on \(k,q>0\), \(v=2k\), \(p(y)=\log(1+e^y)\), solve
\[
 \ell_j=\log\frac{d_j^2 c^2}{k^2(k^2+c^2/4)}+Kp(\ell_j),\qquad d_L=d,\quad d_R=d e^\lambda .
\]
Set \(\ell_m=(\ell_L+\ell_R)/2\), \(\Pi=(p(\ell_L)+p(\ell_R))/2\). The answer, with both ends accounted for by the denominator \(2T\), is
\[
 Z=\Pi-p(\ell_m-K^-Z),\qquad
 g=-2\int_0^\infty v(k) Z(k)\,\frac{dk}{2\pi}.
\]
The map contracts on bounded nonnegative functions. This gives a real analytic function at every finite real field. It is strictly below \(f_{\rm dyn}\) whenever \(\lambda\ne0\).

To compute the difference use only the unbiased solution. Put \(n=p'(\ell_L)\), \(\chi=n(1-n)\), \(h=(1-Kn)^{-1}1,\ w=(1-Kn)^{-1}v,\ M=w'(0)\), \(\alpha=\lim_{k\to0}\chi(k)/k^2\), and \(\Gamma=[(1-Kn)^{-1}K(\chi h|w|)]\!(0)\). Then
\[
 {\cal C}=\frac{\alpha h(0)^2\Gamma^4}{2\pi M^3}>0,\qquad
 g-f_{\rm dyn}=-\frac5{12}{\cal C}\lambda^6+O(|\lambda|^7).
\]
The first five derivatives agree. At sixth order the difference is \(-300{\cal C}\). The suppression comes from two field factors, the width of the interval swept by the velocity zero, a transposed current weight vanishing linearly, and the quadratic hole susceptibility. The stationary prediction also has a nonanalytic absolute seventh power. At fixed \(c/d=3\) the **computer-assisted** values for the sixth derivatives divided by \(d^2\) are \(-18.46269\) for the interval and \(-18.24034\) for BFT, each within \(0.00008\). The difference is \(-0.222354903\) within \(10^{-9}\). At the journal benchmark \(c/d=1/2\) the difference is \(-0.007068334\) within \(10^{-9}\).

The key control is an optimization over both ends before taking the separation limit. The relative entropy inequality is saturated for the globally optimal interleaving of four preimages for each rapidity pair. The optimum reduces to a single cutoff. The leading correction to the log moment beyond the initial Poisson term and \(2Tg\) is \(16(dc)^2(e^\lambda-1)^2 T^3/(3\pi X^2)\). The remainder is controlled with any fixed number of field derivatives. A direct edge calculation gives the same result without assuming decay of pair correlations.

**Dependence on the initial fluctuations.** The bound (Y1) in susceptibility.md is relative to the susceptibility integrated over the actual interval swept by the velocity zero. It extends to general even reference fillings with the same paired relative-entropy cost and the indicated tail bound. If \(\chi(k)\sim a_*|k|^p\), \(p\ge0\), then \(f_{\rm dyn}-g\) has leading power \(p+4\). A constant susceptibility at zero would give fourth order. Exact equality near zero field requires a whole band of zero susceptibility. Neither case describes the condensate, whose quadratic susceptibility is fixed by its exact thermodynamic solution.

**Additional tests.** In the same variational theory with the stationary unpaired input the excess over the interval result is \(360{\cal C}\) in the sixth derivative. The excess over the stationary BFT flow is \(60{\cal C}\). This separation explains why a two-point calculation alone cannot determine the sign. A separate microscopic hard-rod calculation exhibits an opposite-sign fourth derivative between BFT and the exact particle-current law at occupied fraction \(1/3\). In a second LL experiment, two condensates of definite initial numbers remove the operator ordering ambiguity. Their unequal-density junction discriminates the three ballistic prescriptions already in the variance. An empty left half yields an exact support bound that both unrestricted stationary continuations violate at large positive transfer field. Those tests have different preparations from the main interval problem.

## Reading and reproduction

The run directory contains the original format checker. The graded directory is submission. In the copy of this report in submission, file references below are relative to that directory.

* Read **brief/paper.pdf** for the seven-page exposition and **NOTES.md** for the result, assumptions and linked proof index. The main proof uses thermodynamics.md, interval.md, cutoff.md, stationary.md and protocol.md. The initial cell law and transport theorem are in cell-law.md and cell-transport.md.
* Read checks/README.md for package versions, installation and full commands. From the run directory the quick checks are below.

      python3 check.py submission
      python3 submission/checks/readback.py
      python3 submission/checks/polynomials.py

* For a quick numerical prediction at a chosen coupling and field, use the example below with NumPy and SciPy. The optional third input is the last derivative requested. See checks/predict.md for the recursion and resolution checks.

      python3 submission/checks/predict.py 3 1.0986122886681098 8 --cut 64

* With NumPy, SciPy and python-flint 0.9.0 on the Python path, recompute all four sets of rigorous numerical enclosures using the following command.

      bash submission/checks/reproduce.sh

* Scripts and saved data include analytic error bounds for the integral equations, residuals evaluated in ball arithmetic, and independently solved direct-flow and coupling-limit tests. The latter tests are **numerical**, with mesh refinement and iteration diagnostics. The separate PDF sources and plotting scripts are under brief. The checker tests file format only. Its output is valid, milestone L0, score 0 for the claimed verdict “proved”. It gives no mathematical assessment.

## Sources and search scope

The freeze date was 2026-12-25. I treated the supplied screening and selection documents as leads. I searched by titles, authors, arXiv identifiers, the two new preprints, LL counting and quench hydrodynamics, stationary BFT and hard-rod current cumulants. I checked the equations against the journal PDF or the indicated preprints. This is a comparison with the results identified below, without a claim of exhaustive priority.

* The target is [Horváth, Doyon & Ruggiero, Phys. Rev. Research 8, 023350, journal PDF](https://harvest.aps.org/v2/journals/articles/10.1103/gds2-l18d/fulltext), (6)–(8), (20)–(23), (55)–(63) and the following discussion. I also checked [arXiv v3](https://arxiv.org/pdf/2411.14406v3) and the [companion theory](https://arxiv.org/pdf/2507.05954v2). The discussion permits fourth or sixth onset and leaves the correction coefficient to future work.
* The paired initial law and saddle are from [Horváth & Bertini, §§III–IV, (50)–(51), (59)–(60), (68)–(69), conclusions p. 20](https://arxiv.org/pdf/2609.09139v1). The competing ordered product and bare sign are in [Travaglino et al., (3), (6), (9)–(10), (13) and supplementary (52)](https://arxiv.org/pdf/2606.20445v1). The application to the original one-time count is explicitly qualified in protocol.md. Earlier comparisons include [Bertini et al., App. E](https://arxiv.org/pdf/2306.12404v3), [Horváth & Rylands, (26)–(31)](https://arxiv.org/pdf/2312.02929v2) and [Travaglino et al. on multi-time charges](https://arxiv.org/pdf/2607.19208v1).
* The thermodynamic solution and energy convention use [De Nardis et al., (1), (7), (18)–(29)](https://arxiv.org/pdf/1308.4310v4). The forward potential and straight trajectories were checked in [Hübner & Doyon, Results 1 and 4 and supplemental (28)](https://arxiv.org/pdf/2406.18322v3), their [well-posedness work, Theorem 8](https://arxiv.org/pdf/2411.04922v2) and [Kethepalli et al., §3](https://scipost.org/10.21468/SciPostPhys.20.4.105/pdf). I also consulted [Doyon & Hübner on wave packets](https://arxiv.org/pdf/2307.09307v3) for the microscopic distinction.
* For periodic-cell inputs I used [Brockmann, (41)–(42)](https://arxiv.org/pdf/1402.1471v3), [Brockmann et al., (46)](https://arxiv.org/pdf/1403.7469v2) and consulted [Chen on overlaps](https://arxiv.org/pdf/2003.02711v5). I use the periodic Bethe basis theorem as an input. For [Dorlas](https://doi.org/10.1007/BF02097001) I could access the primary abstract, not the full Springer text. I checked the result through [Emsiz's introduction](https://arxiv.org/pdf/1009.4487v1) and [van Diejen's center-of-mass reduction, Theorem 6.3](https://arxiv.org/pdf/math-ph/0604029v1).
* Stationary and inhomogeneous comparisons use [Doyon, Perfetto, Sasamoto & Yoshimura, §4.2 and §§5.2–5.4](https://scipost.org/10.21468/SciPostPhys.15.4.136/pdf), [Myers et al., (14), (17), (24) and App. D](https://scipost.org/10.21468/SciPostPhys.8.1.007/pdf), [Perfetto & Doyon](https://scipost.org/10.21468/SciPostPhys.10.5.116/pdf) and [Mondal, Mukherjee & Kundu, (43), (50)–(52), App. B](https://arxiv.org/pdf/2610.03180v1).
* Tools used included web and literature search, direct PDF retrieval, Poppler text extraction and rendering, Python, NumPy, SciPy, SymPy for algebraic checks, python-flint/Arb for rigorous enclosures, Matplotlib and Typst. No cluster work was submitted.

## What is open

The main result answers the requested **ballistic prediction**. It assumes the paired quench-action fluctuation principle and deterministic propagation on the scale of the boundary log ratio. I proved the initial cell spectral rate from the finite-volume inputs and the ordered limits for a particular process using those probabilities and prescribed classical transport. Its agreement with the coherent, unmeasured quantum gas would need a separate dynamical argument. In particular a fixed-ratio error small compared to interval length need not be small compared to time. There is also no unconditional equivalence of the two quantum operator orderings at fixed phase. A direct test on the original observable should resolve the sixth cumulant at \(c/d\) near three and remove the finite-length term, for example by using two lengths. A complementary test is the predicted unequal-time current covariance at the number-sharp junction.
