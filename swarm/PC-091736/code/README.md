# Reproducing the checks

Run from the run directory. Only the provided Python environment is needed. The command `bash submission/code/replay.sh` repeats eleven shorter offline checks and compares the results byte for byte to the saved files. All numerical values here are diagnostics. No numerical lower bound, sample minimum or fit is used in an analytic proof.

~~~bash
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
./files/python submission/code/check_optics.py small exact
./files/python submission/code/check_optics.py high
./files/python submission/code/check_covariance.py
bash submission/code/pilot_checks.sh
./files/python submission/code/six.py --max-m 30 --reps 3
./files/python submission/code/higher_sld.py --alpha 1
./files/python submission/code/higher_sld.py --alpha 5/3
./files/python submission/code/higher_sld.py --alpha 1 --dps 265 --deltas 1e-6 1e-8
./files/python submission/code/higher_sld.py --alpha 5/3 --dps 265 --deltas 1e-6 1e-8
./files/python submission/code/verify_tables.py
~~~

The 190-digit runs take about 21 minutes each on the supplied node, and each of the 265-digit runs about 15 minutes. They can run concurrently on four CPU cores. The saved text files avoid the need to repeat them. The finite examples are deterministic. Use the same script options for comparable output.

## Scope of each test

* **Numerical.** [small.txt](small.txt) contains the conditional unit pair, array before and after elimination of moment 4, the imaginary derivative of the bispectrum, two three-station per-arrival checks and the ranges over 168 unequal-gap points. The visibility comes from a Rodrigues series. For the pair the primitive is \(((\operatorname{atanh} v+\arctan v)/(2v)-1)/v^4\) for visibility \(v\). The code solves the SLD linear equations on real symmetric and imaginary skew coordinates and checks their residuals. At \(\delta=0.0004\) the projected ratio is 0.0000752044641412. At \((\delta,s,t)=(0.1,0.0001,0.5)\) the odd and fourth per-input values are \(2.47408451531\,10^{-10},4.49434098202\,10^{-14}\) for diffusion and \(5.41410435871\,10^{-10},1.05902659208\,10^{-13}\) for exponent \(5/3\).
* **Computer-assisted finite identities.** The same output includes the rational projection identities at every degree for 3 through 12 stations and exact dilation weights. See also the general algebra in [the Lean folder](../lean/README.md).
* **Numerical.** [high.txt](high.txt) has 24 top-order contrast tests at 120 digits. Columns are station count, exponent \(\beta\) in \(r=\delta^\beta\), size, derivative divided by \(\delta^{2k}\), spectral second moment divided by \(D_k+s^\alpha\), squared derivative over second moment divided by the predicted order and, for four stations, SLD information divided by that order. These tests use the normalized all-distinct sector with other parameters fixed. The code computes the second moment as the squared norm of the corrected observable applied to Cholesky factors.
* **Numerical.** [covariance.txt](covariance.txt) gives the pair and imaginary-triangle long-lag tests in the header's normalization. The pair is the compensated cosine with the visibility divided out. The code uses the covariance of all increments across both time intervals and a complex Fourier expansion. The final lines test minimum normalized eigenvalues for irregular grids using a fixed seed. They illustrate the uniform theorem and do not establish it.
* **Numerical.** [pilots.txt](pilots.txt) uses a falling-factorial expansion over label partitions to average over pilot POVM outcomes. The pilot count can be very large without simulation. The pilot tags are taken in the coincident limit with separate photons. This diagnostic is a continuous limit of fixed-tag examples, with no assumption of a positive Poisson probability of ties. Group tags remain unequal. Columns give \(m,q,\alpha,\delta,n_0\), the scaled diagonal derivative, its pilot-only part, row variance divided by \(d^k\), the information of the randomized row estimator divided by calibrated order, and the norm of the inverse residual. The target is \(2m-2\). Information here is per selected group, omitting the rate-independent selection constants and within-cell replication in the theorem. The scaled pair information in the rough three-station case shrinks as predicted, while the diffusion pair and rough triple approach positive levels.
* **Computer-assisted finite identities.** [six.txt](six.txt) checks the six-input polynomial by exact integer arithmetic. It uses integer station coordinates, clears all interpolation denominators, and expands in a size variable \(t\) and common error \(u\). Witness differential errors start at \(u^3\). The polarized quadratic for two different witnesses is evaluated directly. Each array size runs three seeded samples for every degree. In the last sample at the highest degree, the columns after the case count show the first nonzero \(t\)-power for the six \(u\)-powers 0 through 5. A dash means beyond the computed degree. Each tested expansion has zero coefficients below the lower convex boundary of \(t^p+t^{\lceil p/2\rceil}u^3+tu^6\). The symbolic proof for all inputs is in proofs.tex.
* **Numerical.** [higher_diffusion.txt](higher_diffusion.txt) and [higher_rough.txt](higher_rough.txt) extend the five-station tests to the whole normalized 120-state sector and the full seven-parameter inverse. With 190 working digits the script checks the spectral reconstruction residual against the smallest eigenvalue and the inverse residual against the identity. The last seven entries give efficient information for moments 2 through 8 divided by \(\delta^{2j}/(D_{k_j}+s^\alpha)\). The tests do not estimate asymptotic constants. [precision_diffusion.txt](precision_diffusion.txt) and [precision_rough.txt](precision_rough.txt) repeat all the \(\delta=10^{-6}\) rows at 265 digits and add \(\delta=10^{-8}\). [Table verification](verify_tables.txt) confirms that all ten smallest eigenvalues and 70 information entries on the overlapping rows agree at the displayed precision. No bound on the relative error is inferred from that agreement.

## Additional tests of the adaptive and group-size results

Run these from the project root. The pilot and tree tests use mpmath and SymPy. The closed-law calculator and the exact grid, homogeneous-polynomial and rate tests use standard Python, except for symbolic polynomial expansions in check_split.py.

~~~bash
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
./files/python submission/code/split_law.py --j 10 --alpha 5/3 --b 12/5
./files/python submission/code/phase_diagram.py
./files/python submission/code/check_split.py
./files/python submission/code/span.py --max-k 15
./files/python submission/code/check_diagram.py
./files/python submission/code/make_diagram.py > .tmp/replica.json
cmp .tmp/replica.json submission/code/diagram.json
./files/python submission/code/all_rates.py --through 96 --max-den 20
./files/python submission/code/tracked_split.py
./files/python submission/code/tracked_split.py --odd
./files/python submission/code/tracked_split.py --dps 265
./files/python submission/code/tracked_split.py --odd --dps 265
./files/python submission/code/reuse.py
./files/python submission/code/reuse.py --dps 230 > .tmp/reuse230
./files/python submission/code/reuse.py --dps 300 > .tmp/reuse300
cmp submission/code/reuse.txt .tmp/reuse230
cmp .tmp/reuse230 .tmp/reuse300
./files/python submission/code/tree.py
bash submission/code/pilot_odd.sh
./files/python submission/code/pilot_moments.py --m 7 --q 3 --alpha 5/3 --target 11 --dps 190 --deltas 1e-4 1e-8 1e-12
~~~

* **Proved formula, calculator.** [split_law.py](split_law.py) takes the exponent \(b\) in \(\lambda\asymp\delta^{-b}\) and returns the power of \(\delta\), the power of \(\log(1/\delta)\) and the least group for full order. Specify rational inputs as integers, decimals or fractions. The result applies whenever the array contains the moment, so there is no array-size input. The displayed example gives powers \(37/2,78/5,73/5,14,69/5,68/5\) for sizes 1 through 6 with no logarithms. It needs six.
* **Computer-assisted illustration.** [phase_diagram.py](phase_diagram.py) uses Matplotlib to generate the PNG and SVG for the report. [The exact endpoints](phase_diagram.txt) use \(b/(6k/5)\) as the horizontal coordinate. The script constructs all possible crossings of affine terms by rational arithmetic, evaluates the interior of each resulting interval and checks each endpoint separately. Only the conversion to plot coordinates uses floating point.
* **Computer-assisted finite identities.** [split.txt](split.txt) checks the polynomial identities in §14 symbolically, compares the sufficient and necessary exponents on a lattice of 74,725 points including ties, then checks the critical rates at 4,012 points in a line arrangement. It also compares the exact singleton and pair loss powers at each calibrated onset in this test. [all_rates.txt](all_rates.txt) orders the group-size results across rate bands for the listed rational path exponents. It checks the maximum over bands against Corollary 15. The 21,125,808 cases cover 127 rational exponents with denominator up to 20 and degrees through 96. The strings of digits give that maximum in order of increasing \(k\) starting at one. The general theorems use analytic comparisons.
* **Computer-assisted finite identities.** [span.txt](span.txt) provides an independent check of spatial power generation at \(5/3\). It multiplies ordinary homogeneous monomials by charge power sums in increasing expenditure order and tests when the pure antisymmetric power first belongs to their span. It works in the full polynomial ring before evaluating on a grid. Projection to signed monomial orbits is valid because the charge operations commute with exchange of the leading two variables and permutation of the witnesses. Elimination uses integers with common factors removed. There are 720 tests at \(q=3,4,5,\ 1\le k\le15,\ \zeta=1/2,1,\ldots,k\). This is separate from the probability and adaptive arguments.
* **Computer-assisted finite identities.** [diagram.json](diagram.json) and [diagram.txt](diagram.txt) give an alternative set of sparse contrasts for four small grids. A row lists the first two indices, the remaining witness indices and an integer coefficient. Permute all witnesses with multiplicity and antisymmetrize the first two slots. The checker verifies 13,126 vanishing contractions by direct enumeration on coordinates \(0,\ldots,k\), without row reduction. It uses ordinary monomials of degree below \(k\), products of up to \(q\) total station counts and up to two pair counts. A test is required when the exponent in the list of §13 is strictly below the unrestricted exponent at any of the specified corners. The coordinates of the corners in the checker are \(6(\zeta,\xi)\) in the notation of §14. It also checks the nonzero pure responses \(-24,240,-48,240\). The generator finds such examples by solving for the orbit coefficients using falling factorials and exact integer row reduction. The analytic construction in §14 supersedes this search.
* **Numerical.** [tracked_split.txt](tracked_split.txt) applies the divided-difference contrasts directly at \(m=6,j=10,\alpha=5/3,\zeta=2\) with 200 digits. It averages a pilot-dependent binary effect on unequal group tags using the same clustered pilot limit as pilots.txt. The last columns give the nominal unnormalized mean over \(D=d^{E_q}\), total derivative and pilot contribution over \(\delta^j\), and binary information over \(\delta^{2j}/D\) for one selected group, with other parameters fixed. The binary effect is a normalized contrast projector after applying the estimated multipliers, divided by the conservative squared-norm bound \((2m)^{2q}\). The small constants reflect this choice. These values test conditional responses and leakage. They omit nuisance inversion and schedule probabilities. [tracked_odd.txt](tracked_odd.txt) repeats this calculation for \(m=7,j=11\) on the same rate band and group sizes two through six. At each size add \(i\) times the difference of a one-station translate and the original contrast. The difference kills powers through five. The remaining tiny imaginary parts in the output are numerical roundoff. These examples test a single derivative, with the same clustering of pilot tags and distinct group tags as in the even calculation. The higher-precision runs [for moment 10](tracked_even_265.txt) and [for moment 11](tracked_odd_265.txt) at 265 digits agreed with the 200-digit runs for all 120 real values in the four reported quantities at the displayed precision. The maximum absolute imaginary term in the odd runs was below \(6\times10^{-216}\) at 200 digits and below \(4\times10^{-281}\) at 265. The script verify_tables.py compares the saved files offline.
* **Numerical.** [reuse.txt](reuse.txt) includes two separate batches of phase measurements and two groups at unequal times sharing their readouts. The first test per scenario takes one photon in each batch, so all tags are distinct. Other tests are cluster limits for each batch. The derivatives of both batches and of each readout enter a three-column inverse for moment four. The measurement here is the spectral readout of the actual sum of the contrasts. The joint mean of the two outputs is computed from the same pilot powers, retaining all cross-covariances of the phase trajectory. The variances are divided by \(s^2=d^2+dv\) for the pairs and \(s^2=d^2\) for the triples. The last three columns are correlation, correlation divided by \(v\), and \(4s^2/\mathrm{Var}(Z_1+Z_2)\) for outputs whose derivative in the fourth-moment direction is \(\delta^4\). This is a fixed-configuration check, before selection costs. The printed results agree at 130, 230 and 300 digits.
* **Numerical.** [tree.txt](tree.txt) evaluates two feedback trees on six distinct tags with direct summation of station strings at 65 digits. The settings are seeded, and the measurement order and group choices depend on earlier bits. The script computes the direct leaf derivative for the fourth moment and the prior plus cross terms from integration by parts. The maximum discrepancies are below \(1.5\times10^{-70}\) for derivatives of leaf probabilities scaled by \(\delta^{-4}\). A negative control retaining the diagonal gives errors above \(4\times10^{-6}\). The last column eliminates the second and third moments in the finite classical Fisher matrix. These trees test the identity only and are not claimed to be efficient receivers.
* **Numerical.** [pilot_odd.txt](pilot_odd.txt) and [pilot11.txt](pilot11.txt) repeat the pilot integration for moments \(3,5,7,9,11\) at \(5/3\), with the other columns retained. The last run uses all eleven local parameters on seven stations and takes about 46 minutes on one CPU here. The inverse residuals in that run are below \(3\times10^{-195}\) in the 190-digit calculation. These are computed residuals, with no certification of that many significant digits.

## Search and original-script replication

For an optional fresh read-only search of public indexes run
~~~bash
./files/python submission/code/screen_titles.py
./files/python submission/code/bibliography.py
~~~
The first uses a cache below .tmp, and --cached reuses the eight saved pages if available. [titles.txt](titles.txt) and [catalogues.txt](catalogues.txt) record the search snapshot, with Google redirect challenges omitted. Availability and results can change.

The independent optical scripts require no candidate files. The comparison rerun of the supplied files used the following commands separately, without modifying them.
~~~bash
export PYTHONDONTWRITEBYTECODE=1
./files/python files/design/sanity.py
for f in optics_tests high_orders covariance; do ./files/python files/review/$f.py; done
./files/python files/review/screen.py
~~~
The concatenated middle three outputs agreed exactly with the supplied text, and the monthly screen returned the same counts and ID checksums. The independent parser uses broader selection terms. The design regression and all supplied numerical tables agreed with independent evaluation to the precision displayed.

