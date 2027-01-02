# Reproducing the checks

Run these commands at the run root, with assertions enabled. The supplied Python was 3.12.16 with SymPy 1.14.0, mpmath 1.3.0, NetworkX 3.7, NumPy 2.4.6 and SciPy 1.17.1. The exact eight-site series tests need python-flint. The original long layouts are much faster with gmpy2. No large test data are needed. The mathematical results in the main reduction do not depend on floating-point output.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p .tmp
./files/python -B submission/code/square_exact.py
./files/python -B submission/code/identities.py
./files/python -B submission/code/bases.py
./files/python -B submission/code/radius.py
./files/python -B submission/code/layout.py
./files/python -B submission/code/tiles.py --all
./files/python -B submission/code/compile_grid.py
./files/python -B submission/code/batch.py
./files/python -B submission/code/trimers.py
./files/python -B submission/code/saturation.py
./files/python -B submission/code/magnetization.py --extend
./files/python -B submission/code/spectra.py
./files/python -B submission/code/spectra.py .12 .10 .08 .06
```

The two high-precision spectrum commands can take several minutes. `spectra.py ring` runs the ring alone. The default geometric stress run without `--all` skips the two largest sign enumerations. For the eight-site rational expansion use a small local environment.

```bash
./files/python -m venv --system-site-packages .tmp/cert
PIP_CACHE_DIR="$PWD/.tmp/pip" .tmp/cert/bin/python -m pip install python-flint==0.9.0 gmpy2==2.3.2
.tmp/cert/bin/python -B submission/code/six_exact.py
.tmp/cert/bin/python -B submission/code/eight.py
.tmp/cert/bin/python -B submission/code/bridge_exact.py
for layout in review design
do
    .tmp/cert/bin/python -B submission/code/compile_grid.py --layout "$layout"
    .tmp/cert/bin/python -B submission/code/compile_grid.py --layout "$layout" --scale II
done
```

## Exact and computer-assisted checks

* `fermion.py` supplies independent occupation matrices by differentiating exterior powers. `square_exact.py` checks the isolated ring by real-rooted sign variations, a rational spectral filter and residual bounds. It reports the bracket, a pair of modulus witnesses for each of four sites, a pass on the rational inequalities, the uniform-square counts at 24 and a failure of the written path-size inequality at $10^8$ pairs. The proof of the contact obstruction uses these certified inequalities. See Appendix C.
* `identities.py` checks both orders of the singlet-mediated exchange, the projected fermion sign and compression of the two orientations of the loop, and the resolvent coefficient. On two sites with three slices and three sites with two slices it checks every one-species signed trace and the full squared-minor sum by independent exact matrix products. It prints three pass lines.
* `bases.py` checks all the quadratic-form coefficients of the independent-set chain, detailed balance and the basis Poincaré inequality on three rational examples with zero minors. It compares the good mass to the sum of squared principal minors. The rows (rank, number of independent sets, bases, good mass) are `(2,9,4,202/121)`, `(3,24,8,322/121)` and `(3,41,19,5435/1331)`. These tests supplement the proof for general rank in Section 2.
* `radius.py` tests all three radius adjustments of Section 17 with exact rational elimination. It checks the positive Perron eigenvector equation, all required links, edge changes and the row bound on complete 4 by 4 and 6 by 6 grids. It reports radii $3/50$ and $1/16384$, with largest denominator bit lengths 635 and 1,877 respectively. It also checks a rational trimer endpoint for the fixed center. The two-dimer example for Corollary 22 iterates the contraction with 120 fractional bits and rounds to 96 fractional bits on a 4 by 4 grid. The signed mass imbalance is nonzero before the repair. It tests all edge corrections against the bound, verifies the unchanged bottom three rows of horizontal bonds, and reports radius $3/50$ and maximum denominator bit length 471. The worked example uses shorter dyadics with exact checks of the answer in place of the conservative worst-case precision. These are tests of the radius arithmetic alone.
* `six_exact.py` certifies all ten six-site points of `spectra.py` with absolute error $10^{-11}$ in each of the three dimensionless ratios. For a shorter run append `0.14` to the command. It uses rational polynomial arithmetic in the 300, 90 and 6 dimensional blocks with all doublons. Each PASS line reports the three checked interval centers. Appendix A states the counts, units and endpoint rule. Newton steps suggest brackets whose validity is checked by exact root counting. No precision assumption about the floating-point data enters the checks.
* `eight.py` starts in the 70 and 280 zero-doublon basis states at minimum nonnegative magnetization. It enumerates all one- and two-hop words including their signs and then works with matrices of exact rational Taylor coefficients. See Section 13.7 for the justification that the inertia calculation certifies the expansion through degree 17. The nonzero pivot ranks are 68 for neutral and 210, 35, 32, 1 with one missing electron. Both leave dimension two through the last degree. The last line reports $D=1/2-x^6+x^{12}(4+7x^4/2-9x^5)+O(x^{18})$. The finite certificate is independent of the asymptotic proof for extended grids.
* `bridge_exact.py` uses the same rational Schur algorithm to test two other eight-site graphs in both hierarchies. It prints four PASS lines. On the pure singlet crossing the first four nonzero pivot ranks in the charged block are 175, 70, 32, 2. On the marked square they are 210, 35, 32, 1. The code checks all coefficients through physical degree 133 for $r=64$ and degree 21 for $r=8$. The corrections at degree $2r+4$ are 0 and $1/24$ in the difference. Appendix D gives both sector tables and the normalized hopping formulas.
* `layout.py` builds the graph from integer coordinates, records the matching and classifies all nonbacktracking first returns of length below 16. For all 16 sign patterns on a 2 by 2 grid the minimum exterior port separations are 120 for both long layouts and 14 for the short one. It also tests 3 by 4 and 4 by 3 grids. `tiles.py --all` tests another 2,304 signed rectangles of four shapes, verifying the complete list of nonempty dimer sets that coincide for different weak edges. It checks tiled arrays with between 4 and 25 copies, and the exponent arithmetic for 21 parameter choices. In the stretched 2,187-bond test the counts are 108,348 sites, 24 marks, eight crossings and minimum separation 852. These are finite tests of the general proofs in Sections 5 and 14.

## A working deterministic reduction

`compile_grid.py` implements the active and complete square graphs of Sections 4–8 with both 729-bond layouts and the 81-bond layout, from a normalized signed spin-dot-product rectangle. The theorem also gives alternative maps. This executable uses the four- or six-stage rational recursion and retains neither a spin nor a Fock matrix. It does not implement the optional trimer or replication variants. It is usable with standard Python integers. The optional `gmpy2` package speeds up large integer calculations.

With no argument the layout is short, the scale is II and the source has weights $-1/4,1/2,3/8,-1/8$ on a 2 by 2 rectangle and thresholds $-1/2,-3/8$. This is a YES instance already by trial singlets on the two vertical bonds. It gives

```text
vertices, marks, crossings, separation: (916, 6, 2, 14)
edge count, subdivision exponents, x exponent: 929 [39, 121, 367, 1105] 1742
denominator exponent: 62712 gap numerator bits: 24608
output SHA256: 7088dd04ab33386ab09a51284cb4d2a64d3576f2fd2c1062915782cb497f0db9
```

To emit the instance, append `--write .tmp/example.txt`, using a new file name. The header is `N edgecount p a_num b_num`. Each subsequent row is `x1 y1 x2 y2 t_num`. The coordinates, counts and common denominator exponent $p$ are decimal. The three types of numerators are hexadecimal without prefixes, and all energies and hoppings share denominator $2^p$. The file digest covers ASCII bytes with a newline after every row. The program checks every row sum, both promise gaps, the signs of all simulated bonds and the combined analytical budget.

For other inputs use `--input file.json`. The normalized format is

```json
{"width":2,"height":2,"weights":["-1/4","1/2","3/8","-1/8"],"a":"-1/2","b":"-3/8"}
```

Both dimensions must be at least two, with even area. List every right or downward bond from each vertex, traversing rows from top left with right before down. Supply exact rational strings with absolute strength at most $1/2$. Missing input edges have strength zero.

The stress test `batch.py` compiles 20 inputs. It tests all 16 sign patterns with rational magnitudes, an all-zero source at gap $2^{-29}$, both orientations of a six-site source at gap $3^{-13}$, and a problem with a gap exceeding one and an input rounded to zero before replacement. It independently reconstructs the underlying output graphs, tests the degrees and checks the printed threshold spacing against the product of subdivision scales. Its digest is `22a35f50ebf53a5c9bbc2e1323eccf691c4a88b1bed0f7772975a6255ae2be7a`. These checks concern the map and its arithmetic.

**Complete grids and independent output verification.** Add `--full-square` to use the smallest even side containing the active layout, translate its bounding box to the origin, set $N$ before choosing the mesh, and include every other bond with numerator one. The example below also tests the NO direction with a second set of thresholds. Use fresh output file names.

```bash
./files/python -B submission/code/compile_grid.py --full-square --write .tmp/full.txt
.tmp/cert/bin/python -B submission/code/readback.py .tmp/full.txt
echo '{"width":2,"height":2,"weights":["-1/4","1/2","3/8","-1/8"],"a":"-1","b":"-7/8"}' > .tmp/no.json
./files/python -B submission/code/compile_grid.py --input .tmp/no.json --full-square --write .tmp/no.txt
.tmp/cert/bin/python -B submission/code/readback.py .tmp/no.txt --no
```

Both outputs have 23,104 sites, 45,904 edges and denominator exponent 62,892. The YES and NO file digests are respectively `d9fa936e1d8381c8677cd8952f1a7617dae3416a7fc472d7d45d32156abd42c3` and `0e458879ca225676536edd58c76eac4b169af91d1b00264f415c2db4dfb42677`. The second source is NO by the sum of the least eigenvalues of the four bonds. The hopping matrices coincide since only the comparison thresholds moved.

`readback.py` shares the coordinate layout with the compiler. It independently generates the signed paths from the ternary digits, reverses each layer starting at the final arrays, and checks the exact shifts, bounds and rounded thresholds using fractions. It reads every line of the emitted ASCII file and checks all coordinates, degrees, weights and the two promised spacings. For each active hopping it compares to an independent Arb enclosure at $p+128$ bits. There is no truncation of the exterior Green functions in this check. On the forest the pivot pointing from $u$ toward parent $v$ is $d_{u\to v}=1-\sum_{z\ne v}h_{uz}^2/d_{z\to u}$, summing over exterior neighbors. Eliminate leaves toward a source $b$ with unit right side there. The response at $b$ is the reciprocal of its full pivot. Multiplying by $h_{uv}/d_{v\to u}$ along the unique path gives the response at any other port. This computes all required entries with 678 distinct pivots including the terminal leaves. All 929 active hoppings had absolute error below 0.446 mesh units, with largest error in $[0.445711270414,0.445711270416]$ on each example. The tests verify the finite mapping. They rely on the analytical theorem for its implications for charge energies.

**Long layouts.** The same signed input with `--layout review` and `--layout design` gives 7,788 and 7,628 sites, respectively. They have 7,801 and 7,641 edges, six marks, two crossings and separation 120. The subdivision exponents are $39,121,367,1105,3319,9960$ and $k=15023$. Both default to choice I, with denominator exponent 2,223,404. Explicit `--scale II` uses exponent 540,828. The numerator of each threshold gap has 210,548 bits. The long case at I took about 46 seconds with gmpy2. The default is to stream bytes into a digest. Avoid writing both long cases concurrently, since the hexadecimal outputs would be several gigabytes each.

| Layout | Scale | Output SHA-256 |
|---|---|---|
| review | I | `503a6c0292c0fc6614b00086b8c799079aec0da41a845c8f18fb289bdc16e747` |
| design | I | `9f506543adf44c70dd800bc01591cac7dd613a14889a7318c5b84e6f9829f6d3` |
| review | II | `30cd79dc16704aefedb10b7e0c89de4ed74cd9f345ea5de6951d5b9edf94f49c` |
| design | II | `b1d914d33fdd6158aa42a228604277babb5a568c6035266220eb204ff88c85a4` |

I also replayed two of the long cases with the complete square. Run these without an output path to stream into the digest.

```bash
.tmp/cert/bin/python -B submission/code/compile_grid.py --layout review --full-square
.tmp/cert/bin/python -B submission/code/compile_grid.py --layout design --scale II --full-square
```

Both gave 1,790,244 sites, 3,577,812 edges, $k=15031$ and gap numerator bit length 210,676. The review layout at I had denominator exponent 2,224,588 and digest `3968173c3bf9cbed7a653fd3196299a49a497bc722f63752bb18afa1f4a8b932`. The design layout at II had exponent 541,116 and digest `e31b10dcc55ace34096d05bf89ba22ce804a550c74bf668ad7b5395974345d75`. The independent `readback.py` check above is specific to the two smaller complete outputs.

**Interval justification.** For $x=2^{-k}$ the arithmetic encloses each normalized weight in integer intervals with unit $2^{-P}$, $P=(r+24)k+128$. Addition, subtraction, multiplication, positive division and square root round outwards, using integer division and integer square roots. In computing a tree weight, factor from each incident flow sum the power of $x$ of its matched edge, carry the resulting net power outside the square root, and apply interval square root to the remaining order-one ratio. This handles in particular the outgoing private link of order $x^{10}$ in I. At each tree port group, eliminate the terminal leaves analytically. Solve the scalar quadratic form after restricting the exterior to distance at most $R=17$ for II, $R=22$ for I from that group. Any walk starting and ending in the group that leaves this ball has at least $m=2(R+1)$ internal hops. In the positive series of Section 6.3 their contribution is at most
\[
 16x^2(8x^\ell)^m<2^{-P},\qquad \ell=1\text{ for II},\quad \ell=2\text{ for I},
\]
by the at most two starting links and two ending links and $(2+\ell m)k-4-3m>P$. The missing tail therefore enlarges the upper endpoint by one unit. On a forest, eliminating a leaf with diagonal $d$, incident weight $h$ and right-hand side $b$ adds $b^2/d$ to the form, subtracts $h^2/d$ from its neighbor's diagonal and adds $hb/d$ to its neighbor's right-hand side. All divisors are checked to be positive. The final interval must lie inside the allowed two output mesh units around every printed hopping. Anchor probability intervals check the flow estimate as well. General polynomial-time arithmetic can alternatively use the full inverse as in Section 8.

## Numerical diagnostics

* `spectra.py` diagonalizes the full minimal-magnetization blocks with mpmath at 42 decimal digits. At the asymmetric ring crossing it gives $r=28.01760627689394$, a higher doublet offset $0.0031617218214$, and gap above eight $0.0267714084026$. The half-ranges of the contact singular values are approximately 0.01076952 and 0.07504634, each twice. The six-site output columns are the upper and lower doublet offsets in units of $4y^{22}/3$ and the next excitation from the quartet in units of $y^{20}$. At $y=0.20$ the three values are $(1.01892442402,-0.00583529946,0.974282989)$. At $y=0.06$ they are $(1.00234045601,-0.00004405881,0.997611183)$. No fit to these numbers is used in the proof.
* `trimers.py` evaluates all virtual states of two identical three-site chains for four endpoint orientations. The last line confirms orientation independence. For the isolated cost $29/64$ the root is near $0.0358995933$, with $\alpha\simeq0.4711319538$, $J_c\simeq1.775540138$, $c\simeq-1.002544035$, $c_{23}\simeq-11.96609398$, $\gamma\simeq9.0094911$. This floating-point root is a diagnostic. The proof calibrates the total cost, including the encoded offset.
* `saturation.py` compares the generalized eigenvalue $\lambda_*$, a direct enumeration of matchings for $\kappa$ and the spin transition on eight small weighted rectangles. At each size it also checks the charge bounds against two direct sector minima inside the physical interval. The critical values are before restricting to the interval in the theorem. In units of hopping, subtract the polarized energy. On the zero-doublon and excited spaces write the resulting hopping as blocks $A,C,C^*,F$ with $A\ge0$ and $C^*\ker A=0$. The excited block also has $\mathcal N_d/t$. Completing the square gives the unconstrained critical inverse hopping as the negative least eigenvalue of $\mathcal N_d^{-1/2}(F-C^*A^+C)\mathcal N_d^{-1/2}$. The program checks the signs on both sides using the original matrix. For uniform 2 by 2 it reports $0.25,1,0.05381261$ for the three quantities. For uniform 4 by 2 it gives $0.04920889,0.20382043,0.01181905$. The analytic comparison in Section 15 holds for all orders under its stated assumptions.
* `magnetization.py --extend` computes spin-resolved thresholds using a version of the same Schur comparison with one kinetic coordinate fixed to zero. Every vector can be adjusted at that coordinate by a multiple of the polarized eigenvector, which is nonzero there and annihilated by the coupling. The resulting sparse positive system replaces the pseudoinverse. At $4\times4$, for one and two allowed down spins, the critical values are approximately $(0.0061665001,0.0061665001)$ on the uniform square, $(0.0035185286,0.0031170432)$ on the compensated square and $(0.0178674237,0.0151618403)$ on the uniform torus. The $6\times6$ one-down-spin thresholds in the same order are $0.0010386799,0.0012263543,0.0069196286$. The torus is only a separate test of Section 15.1. Omitting `--extend` skips the two-down-spin sectors at $4\times4$.

## Literature screen

`recent.py` reads only public arXiv list pages, saving them under `.tmp`. On a fresh directory run

```bash
./files/python -B submission/code/recent.py --fetch > .tmp/recent.json
```

With the pages already present, omit `--fetch`. The script validates the totals reported by each monthly listing, normalizes the titles, deduplicates by identifier, and writes selected titles to `.tmp/screened.tsv`. The recorded run counted 10,450 distinct entries in the six original categories, 17,676 in the twelve-category expansion, 154 keyword matches and 27 pages. The normalized title SHA-256 was `18a4aabacc75061b9a0ab085f754b2359ab1b7e259dbd4be55fa25e4523f45f5`. `recent-results.json` contains URLs, page digests, counts and selected identifiers. Page contents and cross-lists can change. This selection is a search aid, with no implication of exhaustive priority.
