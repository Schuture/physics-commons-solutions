# Reproducing the checks
From the run root, use the supplied Python 3.12. The scripts can also run with a current Python 3 with NumPy, SciPy and SymPy. They read no private data. Only the optional listings fetch uses the network, by public GET.
```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
./files/python submission/code/audit.py
./files/python submission/code/trees.py
./files/python submission/code/coefficients.py
./files/python submission/code/ensembles.py
```
Run with assertions enabled. The exact local ensemble calculations can take over a minute. The output of the four programs, in order, is
```
K4 subsets 64 witnesses 2704 ambiguous sectors 348 outcomes 12639 TV 0
binomial marginal and all 12 variance tests passed
finite lower bound 3/56, limit bracket (0.12288028,0.12288030)
k 3 total cubics 128 promise count 128
k 4 total cubics 16384 promise count 16384
both IQP budgets passed
log permanent coefficients 1 -7/2 25/3 -51/4
integrated Wick multigraphs 47
tree normalization up to k=7 passed
diagonal messages 63 passed
ray coefficients: both formulas, fillings 1/3, 2/3, 1 and degrees 0 through 6 passed
geometric basis thinning: 192 tests passed
all colorings, counts (2,1), degrees 1 through 4 passed
cubic gates: exact reconstruction and rate bounds for 36 sectors
nested subsets: 5 sectors and 71 positive differences checked
```

- **Computer-assisted.** The audit uses an independent Laplace recurrence and ordered deletions, binomial splitter substitutions, exact finite gap enumeration, and rational bounds from alternating series. The two finite inequalities in §6.7 use this script. The elementary lower bound on the limiting success probability needs no computation.
- **Computer-assisted cross-checks.** The tree test replaces the scalar function by a polynomial of a complex Gaussian matching its first four analytic moments to enable exact Wick integration. It separately checks the tree probabilities and the equality between diagonal messages and direct contraction. Small integer products in the NumPy part have conservative bound $3^5 9^5$ on each summed value. The coefficient tests compare low-degree terms against direct sums of squared permanents, including collisions. The ensemble tests use rational complex unitaries, exact null spaces, projector arithmetic and positive pivots. These examples supplement the analytic proofs. They do not test asymptotic complexity empirically.

## Public title screen
```bash
./files/python submission/code/listings.py --fetch --extended > .tmp/listings.txt
./files/python submission/code/listings.py > .tmp/base.txt
```
The first run fetches public monthly category listings to .tmp/listings. The second reuses a subset. The original categories gave 11,326 distinct arXiv records. The extended screen including optics, combinatorics and discrete mathematics gave 15,897. The dated digest lines appear in [the search record](../SEARCH.md). Future title changes can alter them. The code extracts titles through an HTML parser.

## Build and format
```bash
tectonic submission/proofs.tex
python3 check.py submission
```
Tectonic 0.15.0 was used. The last command only verifies format.

## Additional finite checks
```bash
./files/python submission/code/cycles.py
OPENBLAS_NUM_THREADS=1 ./files/python submission/code/overlaps.py
```
The first command uses exact rational arithmetic and integer flows, with output
```
8 extreme local matrices and the rational transmission test passed
configurations 31 cycles 372 cuts 1116 flow checks 34596
```
**Computer-assisted check.** The flow checks are on the complete 3-by-3 bipartite graph with counts from zero through two and margins three. Every ordered pair is tested under six search orders, including changes crossing subtrees, pruning of cycles and comparison with integral disjoint packing. This tests the combinatorial lemmas independently of the optical weights.

The second command is optional and uses SciPy. **Numerical exploration only.** I tested whether an alternative local bound based on shifted magnitudes could apply even without dilution. It maximizes the largest eigenvalue of a symmetric three-port matrix. Off-diagonal entries sum products of the absolute amplitudes of two output counts differing by a unit transfer (1), arbitrary changes including a transfer between those ports (2), or a transfer only between those ports of any size (3). The first column is photon number, the second the choice just described. The floating-point results with seed 42 were
```
2 1 1.026615
2 2 1.975027
2 3 1.321284
3 1 1.315886
3 2 3.953386
3 3 1.974103
```
No optimality or certified inequality is claimed. This attempt was set aside and no proof depends on it.

## Contraction, single-photon displacements and conditional simulation
Run the following commands with one numerical linear algebra thread. The small floating-point examples also require SciPy.
```bash
export OPENBLAS_NUM_THREADS=1
./files/python submission/code/recovery.py
./files/python submission/code/displaced.py
./files/python submission/code/prediction.py
./files/python submission/code/reset.py
```
```
two-photon contraction and infinitesimal sharpness: 120 transmission pairs
balanced dimensions: 21
Charlier slot means: 14
color inner products and squared norms: 811
displaced complex prefix coefficients: 30
residual photon number and linear amplitude passed
3 3 0.125 mean conditional TV, chain, TV of mean signed difference 0.0839011 0.0120164 0.0832342
3 3 0.03125 mean conditional TV, chain, TV of mean signed difference 0.00703689 0.000182623 0.00703632
4 3 0.125 mean conditional TV, chain, TV of mean signed difference 0.0495872 0.00833531 0.0461503
4 3 0.03125 mean conditional TV, chain, TV of mean signed difference 0.00258667 0.000140701 0.00235105
exact projected jump expansion, constraint sets and entries 8 544
numerical complex Gram maps and dual identities 168 1848
near-singular numerical update checks 26
```
**Computer-assisted checks.** The first two scripts use finite algebraic computations. They compare the two-mode loss and deletion matrices with their claimed sharp constants, count balanced coordinates, check the slot means and color inner products for the displaced polynomial, and test complex prefix and single-mode identities. The fourth script uses SymPy for the first line of its output. It constructs density entries directly by permanent recursion, with factorials absorbed into the basis, and tests the entire click expansion through sector three in three inputs. All eight subsets of constraints and all equal-total entry pairs are included for a fixed complex Gram matrix and direction. This homogeneous identity is valid with unnormalized data.

**Numerical checks.** The third script uses 256 private disk draws per example with seed 123. It calculates the exact small-instance creation polynomial in floating point and enumerates the sequential probabilities of counts 0, 1 and 2 in random order. The columns after transmission are the mean TV conditional on those choices, the sum of conditional squared Hellinger distances averaged under true prefixes, and half the one-norm of the sample mean of signed errors after undoing the permutation. The last number is a finite-sample diagnostic with sampling error. A directly callable floating-point example is provided as the sample function. The last two lines of the fourth script check matrix Gram representations, their duals and clipping in complex floating point. The finite calculations do not prove the asymptotic bounds.

## Bernoulli frame estimate and polynomially flat example
```bash
OPENBLAS_NUM_THREADS=1 ./files/python submission/code/flatness.py
```
```
resolvent drift identities 4
complex covariance and missing-input bounds 20 405
parallel groups, binomial generating functions and likelihood norms 22
Haar projection factorial simplifications 3762
```
**Computer-assisted checks.** Symbolic derivatives test the deterministic change and stationary point used in the log determinant. The five-mode complex reflection gives a count law by direct polynomial multiplication, used to check the off-diagonal covariance and the linear test on a state with one missing input photon. The construction checks use the Laguerre polynomial directly, exact binomial counts, and a convolution over multiplicities accounting for all collisions in each named group through size 23. The factorial comparison uses the unsimplified raising and lowering factors. The asymptotic existence and error claims are proved separately.

## Signed pair calculation

```bash
./files/python submission/code/pairs.py
```
```
matching expansion: 1024 sets, 674 nonzero coefficients
edge group partitions: 32768 graphs checked
optical prefix and H through degree 4 passed
tilted Poisson splits: 321 for 21 count vectors
```

**Computer-assisted cross-checks.** In §15 the matching expansion is checked with a zero and a negative value of the unregularized factor. The edge grouping test is an independent subset recursion. A three-photon complex example uses a direct creation polynomial, a two-mode prefix, formal series division and every marking of each count vector through size five. All comparisons use exact arithmetic.

## Cyclic tensor bounds

```bash
OPENBLAS_NUM_THREADS=1 ./files/python submission/code/tours.py
```
```
cycle merging with independent signs: 51
polarization at degree 3 passed for 20 symmetric entries
polarization at degree 4 passed for 35 symmetric entries
```

**Computer-assisted cross-checks.** The first test explicitly sums all attachment choices on compositions of four slots with two-dimensional integer matrices. Each signed matrix product is bounded entrywise by $2^4(3\cdot4)^4$, safely within the integer type. The second compares exact factorial cumulants to the expansion of a permanent for a complex frame with two parallel directions. These checks supplement Lemmas 15.2 and 15.4.

## Finite differences and overlap corrections

```bash
./files/python submission/code/contacts.py
```
```
weighted differences 35 Gram entries 517
internal conflicts and background witnesses 828
incidence truncation 32 subsets
```

**Computer-assisted cross-checks.** This tests the weighted difference identity of Lemma 17.2 and compares the direct Gram sum to an independent bipartite cover calculation on a finite repulsive gas with hard exclusions, soft interactions and repeated labels. The conflict check integrates individual witness probabilities exactly and enumerates all internal graphs. The incidence truncation test compares the edge expansion with inclusion-exclusion over the incident vertices. Exact fractions are used. The all-size proof in §17 does not require these special instances.

## States with missing photons

```bash
./files/python submission/code/holes.py
```
```
hole loss: 2536 matrix units at specified transmissions, 32196 entries
```

**Computer-assisted cross-check.** All hole-number matrix units on one through six sites at two rational transmissions are compared by exact fractions. One implementation explicitly traces over the set of lost photons and the other uses the reduced-hole expansion of Theorem 18.1.

## Conditional regression and the balanced purification

```bash
./files/python submission/code/regression.py
```
```
moment identities, projection vectors, skew-null vectors, forbidden cases, missing-label formulas
140 63 80 0 80
140 63 84 0 84
140 63 110 86 60
```

**Computer-assisted cross-checks.** This implements exact Gaussian rational arithmetic on three occupied columns in four modes. The examples are a Fourier frame, a complex reflection and the first three columns of the identity. An ordinary polynomial basis for the measured space and a bitset for the holes give independent constructions of the thinned law, spin vectors, the exponential in the projection, and its interpretation as a count polynomial. The skew-operator relation is checked on every real count indicator, including tests on directions with a forbidden list. The last column checks the shuffled-list rule of §21 by summing over all options for the deleted labels with their sampling weights and comparing with the direct full vector result. The all-size bounds of §§19 and 21 are analytic.

## Conserved edge totals

```bash
./files/python submission/code/portcaps.py
```
```
lift entries and marginal insertions
1742 321
1742 192
```

**Computer-assisted cross-checks.** In four modes the output matrix of the occupied-input projector is computed by direct summation over squarefree inputs. A different implementation uses all input occupations, signed derangements on marked blocks and a sum over unmarked spectator occupations. Every matrix element is compared through degree four, which also covers all allowed entries of every capped compression at those degrees. Marginalization over unobserved outputs is independently compared with the projected-state insertion formula for every subset of ports. We used a Fourier gate at full filling and a complex reflection with one vacancy. All operations use exact Gaussian rationals.

## Counting after the local rotation

```bash
./files/python submission/code/rotation.py
```
```
sites  creation terms  output groups  pairs after Cauchy-Schwarz
1 2 2 2
2 14 13 14
3 83 55 89
4 510 239 564
5 3237 971 3647
6 21089 3995 23889
7 139981 16010 157873
```

**Computer-assisted cross-check.** The two local actions in Lemma 19.4 are verified by rational matrix multiplication at the angle with tangent 3/4. All input configurations for the creation step on up to seven sites are enumerated. The test bounds the number of assignments per output and the multiplicity of each pair after separating erased sites by Cauchy–Schwarz. The all-size proof is analytic.

## Two-mode gates followed by three-mode gates

```bash
./files/python submission/code/projective.py
./files/python submission/code/pathratio.py
```
```
312 [2.0, 1.05700401, 0.00024747]
7596 [2.0, 1.05700401, 0.15564806, 0.00024449]
vertices  comparisons  zeros  distinct path calls
2 8 2 25
4 64 26 426
6 512 351 5013
```

**Computer-assisted checks.** The first test compares the integrated quadratic costs against the bound of §22 on two graphs with complex rational gates. It computes both complete amplitude vectors by link assignments, sums over independent loss labels at transmission 4/5 and checks each depth in exact arithmetic. The displayed cost sums at increasing depth are rounded for readability. The second test compares all formal coefficients of the directed path computation in §23 with direct enumeration of reversed links. It uses every orientation of parallel triples, the complete graph on four vertices, and the complete bipartite graph with three vertices per side, including negative turn weights and 379 vanishing final answers.

## Fixed-size thinning, Fourier equality and a uniform gap

```bash
OPENBLAS_NUM_THREADS=1 ./files/python submission/code/fixed.py
./files/python submission/code/commute.py
```
```
exact Fourier array entries 84
exact sizes and pair survival checks 343
numerical block norm tests 3800
commutator finite differences 144 one-hole insertions 48
```

**Computer-assisted checks.** The first two lines come from polynomial multiplication over the third roots of unity and exhaustive deletion masks up to twelve positions. The last line checks the spectator dependence in §26 by a direct action of the number operator on Fock monomials with complex coefficients, including positive shifts onto two vacuum modes. **Numerical.** The middle line compares singular norms after balancing and centering, for every fixed pair of totals and three mixed laws at each size through seven. No floating point inequality enters a proof.

## Stability, collective modes and total scattering

~~~bash
./files/python submission/code/stability.py
./files/python submission/code/collective.py
./files/python submission/code/scatter.py
~~~
~~~
Fock against subset moments 168
conditional variance and limiting ratio 68
diagonal and averaged commutators 52
local replacement 81
squeezed coefficients 260 Gram identities 1
hole cutoffs 4096
decoded nonzero outcomes 10
phase grid moments 729 19
formal resolvent 2 3 5 882 12
formal resolvent 3 3 4 1060 25
~~~

**Computer-assisted cross-checks.** All comparisons are exact. The stability test compares the ordinary Fock polynomial with a calculation on subsets for the constant-vector rotation with a vacuum port, and checks the commutator using complex Fock entries. The collective test inserts a formal parameter multiplying the occupied matrix and contracts the two-mode kernels directly through order three in that parameter. It compares the resulting coefficients with the bilinear exponential for a complex three-mode example. It also compares decoding against physical binomial thinning using signs to integrate the multilinear hole monomials exactly. The scattering test checks the discrete Fourier specification of the grid and compares the formal trace-log and resolvent expansion with ordinary amplitudes after local encoding. Its last two lines give the input and output mode counts, maximum expansion order, number of formal monomials and number of reference terms. The tests include orders above the number of photons, where cancellation is necessary.

## Sharp envelope and a partly Haar device

~~~bash
./files/python submission/code/envelope.py
./files/python submission/code/bath.py
~~~
~~~
three identities, cubic root in 21634127/25000000 86536509/100000000
all terms at one sensor 160
group projections, nonzero, marked and compressed entries 15 9 1044 73
harmonic determinant 3 1 -2
harmonic determinant 3 2 -27/5
harmonic determinant 3 3 -11992/105
Haar two-mode matrix units 1 4
Haar two-mode matrix units 2 9
Haar two-mode matrix units 3 16
~~~

**Computer-assisted checks.** All comparisons use exact arithmetic. The first script brackets the cubic root by rational evaluations, checks the scalar formulas and tests the operator expansion in §30. The second applies a complex four-mode interferometer with two designated directions. It compares phase coefficient extraction with explicit orthogonal projections and checks marked entry reconstruction and compression for each nonzero outcome. It compares the determinant in §31 to harmonic projection on ordinary symmetric bases with general input matrices. The Haar integral is evaluated by integrating monomials of the squared mixing amplitudes, which have a uniform two-mode simplex law. Only the modulus of each single matrix unit contribution is needed there. These are finite checks of identities, without a test of asymptotic constants.

## Arbitrary designated rows

~~~bash
./files/python submission/code/light.py
~~~
~~~
marginal envelopes, joint trace tests, compressed entries 10 20 77
determinant factorizations, averaged monomials 1 35
hole entries 20
~~~

**Computer-assisted checks.** This script uses the symmetric-sector utilities of `bath.py`. For a complex rational non-square isometry it compares the joint permanent against explicit amplitudes and complementary Schmidt matrices, retaining the background parameter symbolically. It tests the determinant factorization and averages all multilinear diagonal powers exactly. It also compares the complementary hole operators on each of the four sectors.

## Cubic graphs in the original order at high transmission
```bash
./files/python submission/code/ternary.py
./files/python submission/code/shift.py
./files/python submission/code/gates.py
```
The first two exact checks give
```
tree and perturbation inequalities passed
full reflection shift 8*sqrt(6)/243 + 8*sqrt(2)/81 + 32*sqrt(3)/81 + 64/81
coherent mask acceptance passed
K4 rigid, flexible, assignments 237 0 256
K4 rigid, flexible, assignments 64 0 64
residue sign cycles 7
output support union 1408 multi-mismatch calls 4260 two-list branches 2130
integrated costs [2.0, 0.7681220703, 0.1313213778, 0.0002732875]
```
**Computer-assisted checks.** The first script verifies scalar bounds and finite constructions in §§33–34. The second uses exact Gaussian rationals with a unit phase choice for double occupation, represented by the polynomial $z^2/(1+i)$. The unnormalized output coefficients use the usual factorials for norms. It compares the form recursion with an independent direct expansion in 12 variables for a toy product of local tensors in fixed number sectors. The example exercises several mismatches, two nontrivial sums and collisions. The general local tensors need not be output states of tritters. Printed costs are rounded after exact checks. Keep `projective.py` beside `shift.py`.

**Numerical exploration.** The last script takes 100,000 random complex QR factors and looks for large shifted products, without testing any proof inequality. At incident count shift one the largest sampled values are about 0.7071, 1.4033, 2.1488 at one, two and three occupied inputs respectively. It prints the individual contributions indexed by the next port discrepancy, the moduli attaining the sampled values and additional shifts. The shift index in the printout starts at zero.

## Exceptional inputs and random restrictions
```bash
./files/python submission/code/weak.py
./files/python submission/code/frame.py
```
These return
```
source entries 330
raised Hermite coefficients 69
selector matrix entries 1024 power entries 28
leading walk patterns 196
Jacobi moments 117
Fourier projection entries 1024 support 8
```
**Computer-assisted checks.** `weak.py` tests the ordinary and exceptional block formula in §35 with complex integer matrices, extracting every exceptional Fock entry and comparing with direct repeated permanents. It tests the partial transpose and a creation identity on four directions with exact complex-rational entries. `frame.py` constructs the product Bernoulli basis explicitly and compares the matrix and empty-block powers to direct evaluation on the individual outcomes. It enumerates the leading walk patterns up to six columns visited in the sign background. It also compares finite tridiagonal powers with the series of the stated Cauchy transform, and verifies the Fourier example with a 32 by 32 projection. All comparisons are exact. The limit and threshold proofs are analytic.

## Growing degree at arbitrary filling
Run
```bash
./files/python submission/code/newton.py
./files/python submission/code/lift.py
```
The exact outputs are
```
group norms 295
disjoint moment thresholds 3
replica polynomials 48 nonconstant cases 18
exact averaged tour 8104862
hypergraphs 2304 meeting the partition condition 1236
partial masks 132
marked energies 440
active-order checks 23 nonzero 13
```

**Computer-assisted checks.** The first program tests the product norm using a four-photon, five-mode rational rotation. It checks disjoint slots in the trace moment under three nontrivial filters, replication and constant coefficient cancellation for the exact and truncated ratios, and the expectation of a matrix tour that visits two labels twice. For these finite filter tests the grouping is based on the one-body matrix and an artificially large threshold, so that events pass or fail within the test. They check identities that hold for any such grouping compatible with disjoint copies. The auxiliary hypergraph enumeration tests a disjoint connectivity criterion from an earlier approach, unused by the final proof.

The second program exercises the matrix of §39 directly. Its first check uses an equal tail of up to ten million sites and one exceptional coordinate. In these two-dimensional coordinates it includes ratios of very small nonzero probabilities. It also checks weighted energies on all marked slices of short lists with the full exceptional mask. Its active-order test compares the signed permutation expansion on all tuples with independent summation of the inactive positions in advance, then tests both against a repeated-row permanent. These are finite identity checks. The integrated norm estimate and the summation bound are analytical.

## Transporting the orthogonal vectors

Run
```bash
./files/python submission/code/transfer.py
```
The output is
```
normal ordering 8064
two-site rotation blocks 28
transported null tests 576
double-step ratios 14400
derivative witnesses 199
```

**Computer-assisted checks.** The script checks the signed normal ordering identity on all pairs of equal-size subsets of five sites and all measured subsets. Rational rotation parameters give exact checks of the transport on the paired and unpaired subspaces. It constructs vectors orthogonal at each measured occupation, transports them, and checks orthogonality and the predicted diagonal factors in rotated coordinates. The remaining assertions check the binomial ratio in the double insertion count and the squared norm ratio in the derivative example through degree 201. The proof of §41 does not use a numerical fit.

## Unconditional interpolation law on three small interferometers

Run
~~~bash
./files/python submission/code/prefixlaw.py
~~~

**Computer-assisted checks.** This is a direct evaluation of the exact polynomial in §38.1, with the nonnegative clipping, normalization, fallback rule and binomial mixture of the sampler. It enumerates subsets and partial records, so it does not implement the faster growing-degree estimator of §40. The comparison law is obtained by multiplying the full ideal creation polynomial and retaining uniformly chosen slots of each final occupation. Conditional on a total of at most $k+1$, the laws agree exactly. Indeed the longest history used then has length at most $k$, so interpolation is exact even with coincidences. Summing the exact TV errors over disjoint number sectors gives the full TV. It is checked against the upper bound $\Pr(J>k+1)$, independently of the asymptotic estimates in the manuscript.

Each TV line gives the interferometer, interpolation degree, transmission, and rounded multiple of the exact rational TV. The other lines count partial records examined across degrees, records forbidden by the ideal process, negative weights before clipping, and all-zero fallbacks. The three cases use the normalized four-dimensional Walsh matrix, a six-mode rational reflection with five photons, and a fully occupied Walsh block with a fifth photon in an isolated mode.

~~~
Walsh 1 1/5 TV x 10^8 rounded 720000
Walsh 1 9/10 TV x 10^8 rounded 40095000
Walsh 2 1/5 TV x 10^8 rounded 60000
Walsh 2 9/10 TV x 10^8 rounded 24603750
Walsh 3 1/5 TV x 10^8 rounded 0
Walsh 3 9/10 TV x 10^8 rounded 0
Walsh prefixes, forbidden, negative, fallbacks 101 0 48 0
reflection 1 1/5 TV x 10^8 rounded 539915
reflection 1 9/10 TV x 10^8 rounded 33062074
reflection 2 1/5 TV x 10^8 rounded 76437
reflection 2 9/10 TV x 10^8 rounded 24988781
reflection 3 1/5 TV x 10^8 rounded 4656
reflection 3 9/10 TV x 10^8 rounded 8592308
reflection 4 1/5 TV x 10^8 rounded 0
reflection 4 9/10 TV x 10^8 rounded 0
reflection prefixes, forbidden, negative, fallbacks 829 0 796 0
Walsh+spectator 1 1/5 TV x 10^8 rounded 715378
Walsh+spectator 1 9/10 TV x 10^8 rounded 41133825
Walsh+spectator 2 1/5 TV x 10^8 rounded 66857
Walsh+spectator 2 9/10 TV x 10^8 rounded 24955232
Walsh+spectator 3 1/5 TV x 10^8 rounded 1745
Walsh+spectator 3 9/10 TV x 10^8 rounded 3220855
Walsh+spectator 4 1/5 TV x 10^8 rounded 0
Walsh+spectator 4 9/10 TV x 10^8 rounded 0
Walsh+spectator prefixes, forbidden, negative, fallbacks 333 24 192 0
~~~
