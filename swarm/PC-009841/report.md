# Research report for PC-009841

## Outcome

**Proved, with computer assistance.** My claim is the full fixed-parameter sampling theorem. For every fixed squeezing $r>0$, filling $0<\alpha\le1$, TV tolerance $0<\epsilon<1$ and Haar failure fraction $0<\delta<1$ there exists a classical randomized algorithm of worst-case polynomial cost in $m$. Given the active count $k=\lceil\alpha m\rceil$ and the actual interferometer at polynomial bit precision it samples the entire $m$-bit mask with
\[
                \Pr_U\{d_{\rm TV}(P_U,Q_U)\le\epsilon\}\ge1-\delta
\]
at every size. This uses efficiently specified fixed physical parameters as in the screening statement. The proof chooses several finite constants separately for each tuple, including a switch size for the fallback by existence on the informative side. It is a mathematical construction with no practical cost claim. The full argument needs independent review. The checker tests format only.

**Stronger statement.** Both error parameters can be prescribed inverse polynomials with arbitrary fixed powers. With $\rho=\alpha\sinh^2 r$, at $\alpha(3+\rho)<2$ the [excursion argument](excursion.md) converts the whole-mask estimator into a sampler with these tolerances by path reversal on a graph of circuits. The proof uses only the error at large sizes. The case $\alpha(3+\rho)\ge2$ follows from [fixedplane, §5](fixedplane.md).

The [assembled theorem and algorithm](theorem.md) links the lemmas in proof order. [NOTES.md](NOTES.md) also covers the statistical results and earlier methods. Set $s=\sinh^2 r,\ \rho=\alpha s$. The law undergoes a transition at $\alpha(3+\rho)=2$.

* At $\alpha(3+\rho)\ge2$ the algorithm samples the total, proposes from the Haar mean of the occupation law, and tests acceptance by one determinant coefficient for containment. It works at the transition even though the second moment at fixed typical total and click counts grows as $m^{1/4}$ there. See the [two-copy reduction](twocopy.md), [critical rates](rates.md) and [containment proof](containment.md). This branch includes an executable implementation.
* At $\alpha(3+\rho)<2$ I prove [mean absolute weight accuracy](transfer.md) to arbitrary inverse polynomial order summed over all masks. Its original proof near the transition uses the [three-mode expansion](packet.md), [count estimates](radial.md), [alignment](alignment.md), and [rotation estimates](packetspin.md) with [polynomial computation](packetcost.md). The extension to every fixed point in this region uses the following replacements. [Vacuum constraints](null.md) and [smooth windows on the amplitude](localize.md) permit using [a strict local count and angle bound](curvature.md) in place of the global one. [Conditioning on the support](subspace.md) changes the two-copy estimate. The [scalar spin inequality](scalar.md) holds throughout by [interval arithmetic](rounding.md) and [an analytic end estimate](thin.md). At sufficiently small squeezing it also follows from [an analytic argument](weak.md). A local chain and a dimension-growth method convert the estimates into a sampler. This branch has proofs and algorithmic specifications.


In the informative region, $\alpha(3+\rho)<2$, there is a sharp statistical obstruction. The true mask carries linear mutual information about the circuit. A single separated singular value is visible on its clicked rows. Its direction also distinguishes the true mask from a candidate reweighted by containment, even with circuit-dependent normalization. The access exponent for individual entries is two. A sampler reading at most $m^2/(\log m)^{54}$ adaptively selected entries has TV error tending to one. The [entry-access theorem](entries.md) relies on the [spectral result](spectrum.md). The new sampler there uses full matrix access.

A separate transition describes sequential sampling. With $\beta=(1+(2-\alpha)s)/(1+\rho)^2$, I can generate the joint mask on any predetermined fraction $f$ of the outputs for $f\beta\le1$. For fixed $0<f<1$ the next bit has a nonvanishing squared prediction advantage over the mean click rate precisely at $f\beta>1$. The predictor uses order $\log m$ products with the matrix and its adjoint. I can now reach arbitrarily small fixed excess risk in polynomial time. This accuracy still does not control the sum of errors over the remaining bits. The full TV proof uses this single-site calculation to initialize its field solver.

**Exact information law, proved analytically for all parameters.** [Heterodyne interpolation](entropy.md) gives the limiting entropy density, the log likelihood under the true law and the optimal exponential proposal rate. [A second proof](optimal.md) establishes uniqueness of the scalar maximization and identifies the exact optimal next-click risk in the original experiment. It identifies a single macroscopic eigenvalue of the unread one-particle matrix given the network and prefix precisely when $f\beta>1$. Evaluating its direction is a computational issue. This conditional one-particle matrix differs from the pair matrix used in the explicit polynomial predictor.

There is also a [sharp window for the proposal method](window.md). For sequences tending to any fixed positive critical point the polynomial guarantee extends to $(\beta-1)_+=O((\log m/m)^{1/3})$. Beyond that scale the true log likelihood concentrates at $C_\rho m(\beta-1)^3$, with $C_\rho=2\rho(1+\rho)^4/[3(\rho+2)^2(2\rho+1)^2]$. The information about the clicked basis beyond its subspace sets in at a [different scale](orientation.md), $\beta-1$ of order $m^{-1/4}$. I obtain [an explicit likelihood correction](crossover.md) there. The upper bounds in these window results use the first integer certificate.

**Algorithmic progress over the whole region.** The [matrix iteration](iteration.md) uses a fixed number of products to give an asymptotically optimal forecast with auxiliary measurements. A [spectral initialization](efficient.md) removes the auxiliary measurements and attains the full prediction optimum with $O(\log m)$ products for each fixed accuracy. The same two vectors determine [the leading optical score](score.md), the derivative of the log likelihood with respect to rotating the circuit, for every fixed prefix shorter than the full mask. The [resulting generator](coding.md) samples a distribution with polynomial-time point probabilities and $o(m)$ mean relative entropy from the target at every filling and squeezing. The weaker [pilot-based generator](blocks.md) illustrates that a small error per mode can coexist with near-perfect TV separation.

[Information after spectral reduction](layers.md) separates the exact entropy law into the amount captured by the clicked subspace, the additional amount in the leading direction, and the remaining amount in the rest of the basis. They start at cubic, fourth and fifth order, respectively, taking the large-system limit first. The [weighted quadrature test](fifth.md) detects the fifth-order signal even in a simultaneous finite-size limit with $\beta-1$ of order $m^{-1/5}$. A [conditional two-copy computation](residual.md) also gives the matching lognormal likelihood law and TV distance, using [a displacement integral](displacement.md).

**A local chain and three extensions, proved with the same first certificate for the extensions.** The [local mixing theorem](mixing.md) holds on every network, without a sign check. It gives relaxation time $O(m)$ when local conditional weights are given. Correcting the determinant by [clicked-frame harmonics](harmonics.md) yields a [polynomial sampler](continuation.md) for $(\beta_m-1)_+=O(m^{-1/4-\xi})$ for each fixed $\xi>0$. Resolving one direction and using [unequal particle blocks](rectangular.md) then gives the [second extension](secondstep.md) to $O(m^{-1/5-\xi})$. Resolving a [second direction](twoaxes.md) gives the [third extension](thirdstep.md) to $O(m^{-1/6-\xi})$. The last two guarantees are asymptotic, with existence of an all-size algorithm by finite fallback for each fixed sequence and tolerance. All three extensions can sample in a regime where polynomial lists independent of the circuit provably fail.

**Polynomial approach at any power, proved with the same first certificate.** A [recursive construction](recursive.md) reaches $(\beta_m-1)_+=O(m^{-\xi})$ for every fixed $\xi>0$ near a positive critical point. It uses [a local coherent-state integral](symbol.md) on the measurement side. On the input side [conditioning under a number tilt](compression.md) permits repeated matches to directions chosen from the Gaussian covariance. This extension has a power-dependent degree and an asymptotic bound with the same finite fallback convention. The code for the fixed closed sampling region does not implement the asymptotic extensions.

**A limit of a direct extension, proved analytically.** I used the full-mask prediction field in an [exact recentering](recenter.md) to positive one-mode states with zero annihilator mean. In the independent-rotation second moment with this empirical law, the strict central spin comparison holds. At some fixed dilute parameters the [maximal spin nevertheless gives exponential divergence](opposite.md). This obstruction concerns the independent-rotation model, with the fitted fields held fixed.

**High-accuracy evaluation and sampling.** A [logarithmic-degree evaluator](logdegree.md) computes a conditional score to arbitrary inverse polynomial mean-square error with a strict spin gap. [Conditioning on the clicked spectrum](fixedplane.md) gives this gap in the dilute examples and near the transition, assuming a centered measurement, zero source and fresh internal Haar rotation. In the physical problem Section 5 of the same file also upgrades both sampling regions to polynomial cost for arbitrary inverse polynomial TV error and Haar exceptional fraction. This uses the first sign certificate and allows the polynomial cost exponent to depend on the error exponents.

**Zero-source field and sampling reduction, proved analytically.** The [field equation](field.md) has a locally unique nonzero solution of the predicted type on a true mask throughout $\beta>1$, computable to exponentially small error in polynomial time. Its [stability proof](stability.md) uses a volume comparison whose cost is exactly the information rate on the exponential scale. The [dimension growth reduction](growth.md) permits sampling at fixed parameters from high-accuracy weights at those parameters without passing through an intermediate critical regime.

**Extra count information, proved with computer assistance.** I can [sample the mask, total and selected photon counts jointly](marks.md). For any fixed parameters the number of additional sites may be $C\log m$ for every fixed $C$. When $\beta\le1$ it can be $\lfloor m^{2/3-\xi}\rfloor$ at every fixed $0<\xi<2/3$. This also gives sampling at prescribed even total $n=\rho m+O(\sqrt{m\log m})$ for arbitrary fixed density $\rho>0$. A separate [mixed-detector comparison](mixed.md) allows a fixed fraction $0\le f<1$ of number-resolving sites whenever $(1+f\rho)\beta<1$. In particular at full filling an arbitrarily small fixed positive fraction of threshold detectors suffices. There is a matching transition for statistical separation from the Haar mean. These extensions are independent of the claim about the original endpoint.

**Finite check for the fitted-field branch, additional result.** The [validation procedure](validation.md) searches for an accurate tuning without knowing the successful constants or the switch size. A [one-sided weight test](audit.md) bounds excess probability by testing the fitted branch and the Jacobian under fresh rotations. [Three rotation averages](twirltest.md) can be computed exactly up to controlled precision by formal Gaussian contraction, using that the support projection differs from the clicked-coordinate projection by bounded rank. A forward and reverse path experiment then gives a statistical lower test for the mass actually reached. The preliminary search takes polynomial **expected** time at each fixed tuple and gives the all-size TV guarantee. This is an additional mathematical algorithm with no executable implementation. The fixed-constant worst-case proof in theorem §§1–7 stands separately.

## Reproduction

From the workspace root with Python 3.9 or newer and a standard x86-64 Linux GCC toolchain, use

```bash
set -e -o pipefail
mkdir -p .tmp
export TMPDIR="$PWD/.tmp"
python3 check.py submission
for name in certificate fraction_certificate spin_checks split_checks sampler_checks fiber_checks harmonic_checks
do
    python3 -B "submission/$name.py" | diff - "submission/$name.txt"
done
g++ -std=c++17 -O3 -fopenmp -ffp-contract=off -fno-fast-math -fno-math-errno \
    submission/spin_bound.cpp -o .tmp/spin_bound
OMP_NUM_THREADS=6 .tmp/spin_bound > .tmp/spin.out
diff -u submission/spin_bound.txt .tmp/spin.out
```

The C++ check is a proof by enclosures. It uses binary64 round-to-nearest with gradual underflow. [The verification notes](rounding.md) specify the error allowances and explain which comparisons prove the strict signs. The recorded output has zero failures in 512 derivative boxes and in the three groups with 34,302, 43,179 and 41,068 accepted leaves. On other toolchains the counts could vary. A passing proof requires zero failures in all four checks. Check the printed bounds and exit status. The analytic tails and coverage are part of the proof. This verification alone does not check the rest of the mathematical argument. An optional sensitivity check in [rounding §5](rounding.md) gives the same counts and zero failures after widening the coefficient roundoff allowances by a factor of eight.


The first command checks submission format only. All seven Python comparisons should have empty output. The first two scripts are integer sign proofs with 637 and 522 nonzero monomials respectively. The second certificate is needed for the prefix extension. The last five are diagnostic comparisons with independent calculations in exact rational arithmetic. They include direct propagation for rational complex circuits and all tested photon splits. No numerical fit is used. The [sampler](classical_sampler.py) includes the finite decision rule and bit precision. [Implementation notes](implementation.md) give the input format, an example and a proof of the rounding bounds. The sampler diagnostic computes the entire two-mode distribution including the timeout by counting dyadic thresholds. There is no benchmark of its runtime. The [conditional Haar calculation](fiber.md) uses a formal Gaussian in two real variables per revealed mode to evaluate a posterior likelihood after partial network access. The sixth diagnostic checks it against direct Fock propagation in 272 cases. The [seventh check](harmonic_checks.md) compares unequal-count harmonic projections with direct two-color propagation and particle reduction in 438 finite examples. It includes the adjoint tests needed to check the normalization of the contraction algorithm.

For an independent algebra check use SymPy (tested with version 1.14.0).

```bash
python3 -B submission/identities.py | diff - submission/identities.txt
```

This verifies 35 rational identities from the proofs. During review I corrected a missing term in the numerator of the weighted curvature sign in [fraction §3](fraction.md). The corrected sign still has a single crossing. The symbolic calculation checks the polynomial and derivative as well as identities from the field, vacuum, curvature and scalar arguments. This diagnostic is separate from the enclosures and from the two integer sign proofs.

For the mixed-detector extension only, also reproduce the additional exact sign proof with SymPy.

~~~bash
python3 -B submission/mixed_sign.py | diff - submission/mixed_sign.txt
~~~

This checks a polynomial with 95 positive integer coefficients, as well as two central identities.

An additional exact diagnostic exercises the [forward and reverse path test](validation.md) using only the standard library.

~~~bash
python3 -B submission/return_checks.py | diff - submission/return_checks.txt
~~~

It propagates both walks separately on finite graphs through dimension three with two different sets of intermediate tables, then tests the averaging rule and domination in 378 rational cases. This diagnostic checks the return identity, not the full fitted-field sampler.

## Sources and tools

I treated the two supplied AI-written reports as leads. I used the literature through December 25, 2026, with the explicit exception requested for the December 27 collaborator claim.

* I checked the [pinned bank statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/9aeccf05c917e13eb36f39033dcb986a9e0f73dd/data/commons/p/492.json), [Qingyun Qian's Physics Commons #10746](https://github.com/OpenRSI-Foundation/physics-commons/issues/10746), and the [linked proof, correction and algorithm at f66ade7](https://github.com/QingyunQian/OpenProblemHunter/tree/f66ade7e8369921e510ceda692f1084fef2d2295/problems/PC-009841). The posted result covers all squeezing at full filling, plus a neighborhood of full filling for $s<1$. [My comparison](prior.md) addresses the normalization correction and explains why the fixed-degree sampler fails across the new boundary.
* The problem context comes from [Hangleiter and Eisert, Section VII.C.1](https://arxiv.org/pdf/2206.04079) and [Quesada, Arrazola and Killoran on threshold GBS](https://arxiv.org/pdf/1807.01639). I checked the loss assumptions in [Lim, Theorem 2 and Appendix E](https://arxiv.org/pdf/2611.01434) and [Angrisani and Mhiri, Theorem III.1](https://arxiv.org/pdf/2611.08444), and the scope of the function-computation and measurement results in [Dou et al.](https://arxiv.org/pdf/2609.38882) and [Baumann et al.](https://arxiv.org/pdf/2612.03989).
* The proof builds on the two-copy representation in [Kolarovszki et al., equations 21, 26 and 29](https://arxiv.org/pdf/2604.15258), and uses a Gaussian cycle conditioning argument related to [Banerjee and Ma, Proposition 1](https://arxiv.org/pdf/1804.00567). For concentration and the log-Sobolev estimate I used [Elizabeth Meckes, Chapter 5](https://case.edu/artsci/math/mwmeckes/elizabeth/Haar_book.pdf). The forward-product lower bound uses [Mingo and Popa, Theorem 9(ii) and Corollaries 29 and 33](https://arxiv.org/pdf/1411.6173).
* Other background checks included [threshold versus parity sampling with Fock inputs](https://arxiv.org/pdf/2608.24008), [Gaussian hiding](https://arxiv.org/pdf/2608.19314), [anticoncentration in GBS](https://arxiv.org/pdf/2312.08433), [anticoncentration and entanglement](https://arxiv.org/pdf/2609.01241) and [the positive-P benchmarking study](https://arxiv.org/pdf/2604.12330). I use none of these as a sampling or hardness assumption.
* In exploring possible derivative-to-TV estimates I also consulted [Eskenazis and Ivanisvili on Gaussian tail spaces](https://webusers.imj-prg.fr/~alexandros.eskenazis/reverse-freud.pdf) and [Mendel and Naor on spectral calculus](https://web.math.princeton.edu/~naor/homepage%20files/calculus.pdf). No such estimate is assumed in the proofs.
* For the local mixing result I compared [Crosson and Bowen, Theorem 1](https://arxiv.org/pdf/1703.10133) and the two ground-state sampling constructions of Bravyi and coauthors [using Metropolis](https://arxiv.org/pdf/2112.08499) and [using a continuous-time chain](https://arxiv.org/pdf/2207.07044).
* For the norm estimate I used the independent GOE strong convergence theorem of Schultz as stated immediately after [Collins and Male, Theorem 1.2](https://arxiv.org/pdf/1105.4345). The extension to paired quadratures is proved in stability.md.
* I used GitHub and web search for the sources, curl and pdftotext for local reading, and Python, SymPy, NumPy and SciPy for exploratory algebra and checks. The seven Python comparisons above use only the standard library. The optional symbolic check and additional sign calculation for mixed detectors use SymPy. I used GCC and OpenMP for the C++ enclosure certificate.

## What remains open

My main uncertainty is the scope for error in a long proof, especially in the root change of variables with the two simultaneous phase rotations and in the numerical enclosures. The later all-parameter proof has no unresolved lemma that I know of. It gives no usable bounds on the constants of the informative branch. The additional validation search avoids supplying those constants but has only an expected time bound. Its finite derivative bounds, acceptance margins and contraction rules warrant separate review. A natural next step is an explicit worst-case time bound on parameter selection. The polynomial degree can depend on the fixed powers of the inverse error tolerances. A cost bound polynomial jointly in size and inverse tolerances would be a further result. Structured circuit families and a general solution for fully number-resolving detectors remain open.
