# W1 independent checks

All commands here start in the run directory. No network or extra packages are needed with the supplied environment. Captured outputs are under `submission/code/logs`. Runtimes are approximate wall seconds per process on this node. Use the same floating-point library and one BLAS thread for reproducibility. The assertions are diagnostics, with tolerances visible in the scripts. Do not use Python's `-O` option.

```bash
mkdir -p .tmp
export TMPDIR="$PWD/.tmp" PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
./files/python submission/code/identities.py
./files/python submission/code/finite.py
./files/python submission/code/likelihood.py
./files/python submission/code/conditional.py
./files/python submission/code/slopes.py
./files/python submission/code/words.py
./files/python submission/code/suffixes.py
./files/python submission/code/pinned.py
```

These default tests take about 10–15 seconds together. The Python used here was 3.12.16, NumPy 2.4.6, SciPy 1.17.1 and SymPy 1.14.0. The scripts were written independently for W1. They do not import the repair or review code.

## Finite formal and symbolic checks

### Lean

Use Lean 4.35.0 with the shared read-only Mathlib installation. Only the small template must be copied. Run in a fresh subdirectory of `.tmp`. Runs of the two files took about 10 s and 4 s respectively, excluding environment setup.

```bash
source $LEAN_ENV/scripts/env.sh
mkdir -p .tmp
work=$(mktemp -d "$PWD/.tmp/freeze.XXXXXXXX")
cp -r $LEAN_ENV/template/. "$work/"
cp submission/code/Freeze.lean submission/code/Tags.lean "$work/"
(cd "$work" && lake env lean -j 2 Freeze.lean && lake env lean -j 2 Tags.lean)
```

The sources have no holes. The nine `#print axioms` outputs in `logs/lean.txt` and `logs/tags.txt` list only `propext`, `Classical.choice` and `Quot.sound`. No build of the template's example is required.

- `Frozen.one_hit` proves the exact first-hit identity in a possibly noncommutative operator ring. `Frame.ι` maps scalar functions to multipliers and `Frame.d` lists fixed ordered directions. Use one identity slot with zero coefficient derivative for zeroth-order terms. `Frame.rule` is the single product rule and `Frame.contraction` is the unscaled coefficient hit. The \(1/m\) is already in a derivative slot. There is no commutation hypothesis on the directions.
- `Frozen.suffix` assumes the moving-word bound for all words up to a fixed length in the coefficient classes of K.5. Its `Gauge` only uses triangle inequalities and the value at zero. For this application take the norm of the operator applied to the original array on the specified open set. The conclusion bounds a moving prefix acting on a frozen suffix of length \(s\), allowing the factor \(s!\).
- To apply `Budget`, keep the scalar size of each coefficient hit as a separate label on the vertex. A hit of two vertices of scales \(a,b\) has scale \(ab\Delta\) and becomes ordinary. Keep finite sums inside that vertex. At fixed total length, the variable-word estimate applies by expansion, with the coefficient bounds of K.5 increased finitely many times. Use `ok r` for the family still admitting \(r\) rounds of such contractions. For instance start with the original vertices in `ok D` for maximal length \(D\), and at each descending level retain the last family and add all their pairwise hits. This avoids needing uniform bounds for arbitrary depths.
- `Frozen.pay` proves the hit-weight condition for \(t=m^{-1/4}\), \(\Delta=t^2\), and input weights \(at^i,bt^j\) with \(i,j\le1\). `Frozen.tagged` gives the final \(t^{\sum i}\) bound from the moving-word hypothesis at unit initial scales. All of these finite statements apply separately at each size. The root geometry, coefficient estimates, analytic integration by parts and moving-word bound are proved in the write-up and are outside the formalization.

### Support and adjoint induction in `Tags.lean`

- `LocalTags.boundary` gives the localized difference of squares from the two first-order adjoint identities and two cutoff product rules. Its pairing is the real part of the original pairing.
- `LocalTags.Model` describes a word of \(l\) tags, with a length bound \(L\), cost normalized by \(\Delta^{l/2}\) on support \(s\), and outer support index \(R\). A right tag is a null or the two-body difference. A left tag is an adjoint. Validity includes enough unused derivative estimates, as it does for `Budget`. Validity is invariant under permutation of the letters. The operator value need not be.
- `Rules` records only local inequalities. A crossing and a right terminal error are charged to an earlier normalized norm, for instance the maximum of the finitely many smaller-tag terms, with the number of summands absorbed in \(K'\). For an adjoint, `X` is the cutoff norm, `a` bounds the earlier terms, and the comparison costs the norm of the corresponding null word on support \(s+1\). The proof in K.5 gives these hypotheses by coefficient hits, commutation and weak integration by parts. The symbols `K` in Lean and \(K'\) in K.5 stand for the same bound.
- `LocalTags.absorb` proves the quadratic absorption. `goRight` handles \(s+l\le R+1\) with \(l>0\), `goLeft` handles \(s+l\le R\) and calls the former lemma at the next support. `LocalTags.all_tags` bounds the normalized cost by \(B((2L+3)K')^n\) from an ordinary bound \(B\), for every \(l\le n\) and \(s+l\le R\). The statements quantify over abstract models. They check the finite implications, leaving the analytic verification of `Rules` in the written proof.

### Symbolic arithmetic

`identities.py` took 0.40 s. It differentiates the complete three-coordinate map before simplifying its determinant, checks all seven restricted limiting divergences and the pivot from the leading trace table, and differentiates the click count and \(M\) for the F14 slope reduction. It also checks the two skew-basis covariances in dimensions 1–5. See `logs/identities.txt`. These equalities use exact symbolic arithmetic given their scalar inputs. They check neither limiting assumptions nor positivity.

## Numerical checks

### Finite sectors and root charts

`root.py` plants regular roots with freely chosen \(v=0.126,c=0.55,\nu=1\) at fixed seeds. Given \(M,Y\), the three input squared lengths solve the norm and pairing equations for \(U^\dagger M\) and \(U^\dagger Y\). Their images are matched by two independent frame completions. Only points satisfying numerical inverse and pivot guards are used. They test local identities and need not be typical, aligned, or likely under the experiment. `jets.py` uses square-free Taylor variables for ordered variations of a moving implicit solution. `fock.py` uses normalized occupation strings for the full sector and a separate pairing recursion for requested amplitudes.

`finite.py` took 1.88 s for \(m=5,\ldots,10\) with four photons. It re-solves the root in \(m^2\) central differences, tests the ket, columns and divergence, and takes the determinant of the entire phase transformation derivative in the Haar frame. The maximum absolute log-Jacobian error was \(3.98\cdot10^{-10}\). The null, two-body and Casimir tests passed. The threshold commutator was nonzero at every point. A periodic first-order adjoint test with a nonconstant cutoff also checks the boundary terms. Deleting the divergence produced discrepancies as large as \(1.77\cdot10^{-4}\).

For K10, direct spectral evaluation of two finite test windows was compared to discrete Fourier inversion over the exact occupation range. The maximum error was \(1.23\cdot10^{-16}\). With the original quotient kept fixed, changing just the operator center to its translated value gave errors between \(2.25\cdot10^{-4}\) and \(3.55\). This countercheck concerns the exact Fourier identity. K10 itself is an integral bound. See `logs/finite.txt`.

### Smoothing for K-A

`likelihood.py` took 2.47 s. For diagonal and mixed circuits of 5, 6, 8, 10 and 12 modes and two means it computes every click probability by determinant containment and inclusion-exclusion. It checks the smoothed density comparison, bit edge ratios, KL sign, variance iteration, and the derivative of the smoothed mean against finite differences. The largest mean derivative error was below \(2\cdot10^{-8}\). Diagonal circuits include impossible masks. See `logs/likelihood.txt`.

### Ordered words and different suffix lengths

`words.py` compares chronological variations of the masked amplitudes to all ordered Leibniz forests acting by creation and annihilation on the full normalized sector. Equal ordered trees are memoized with their exact multiplicities. The zero-edge term of a pure power is also compared to repeated application of the frozen centered number operator. The letter `P` denotes the sum of the three centered derivatives, `1`, `2` and `3` are the individual derivatives, `x` and `y` are moving ordinary operators, and `s` is scalar multiplication. The reported error divides the Euclidean discrepancy by the sum of the Euclidean norms of the forest terms including multiplicity.

```bash
./files/python submission/code/words.py --m 8 --n 4 --words P 33 yx1 123 PPPP 3x12 x2s13 PPPPPP 3333333 123xy123 3333333333 PPPPPPPPPP
./files/python submission/code/words.py --m 6 --n 6 --words 123xy123x
./files/python submission/code/words.py --m 10 --n 4 --words PPPPPPPP 33333333 32sy1xP21
```

The runs took about 354, 758 and 1568 seconds, respectively. See `logs/test_words8.txt`, `logs/test_words6.txt` and `logs/test_words10.txt`. Both tenth powers enumerated \(10!\) forests with 16,796 distinct ordered forms each. The worst scaled discrepancy was \(1.96\cdot10^{-13}\). The nine-letter word at ten modes gave \(1.52\cdot10^{-17}\).

`suffixes.py` tests every possible frozen suffix, keeping the preceding moving factors active on all the suffix coefficients. It adds adjoints `a,b,c` of the null fields for the pairs \((Z,V_d),(Z,e_1),(e_1,V_d)\), and the corresponding nulls `A,B,C`. For \(d\) complex directions, polarization uses \(zG+\bar zG^\dagger\) and extracts the \(z^d\) harmonic from \(d+1\) equally spaced phases on a half period. This works because the exponents are \(d,d-2,\ldots,-d\). One route uses a common polarizing phase and inserts a frozen frame at the prefix endpoint. The other polarizes the incoming slots locally at each contraction and counts only forests where every suffix derivative acts on the ket. The allowed count at prefix length \(p\) is \(j!/(j-p)!\). A final null in the moving product gives a further vanishing check. The default four words took about 2.4 s and passed, see `logs/suffshort.txt`.

```bash
./files/python submission/code/suffixes.py --m 8 --n 6 --words 1aP3b2sxC
./files/python submission/code/suffixes.py --m 8 --n 6 --words 1aP3b2sB
./files/python submission/code/suffixes.py --m 8 --n 6 --words PP3aPP3aP
./files/python submission/code/suffixes.py --m 10 --n 4 --words aP1x3B2yc
```

The tests enumerate 362,880 ordered terms at full order nine and 40,320 at order eight. They check all the intermediate suffix lengths as well. The absolute criterion in the code is \(10^{-10}(1+\sum \|\text{term}\|)\), and the last column is the absolute discrepancy divided by \(\max(10^{-30},\sum \|\text{term}\|)\).

| Log | Runtime | Numerical outcome |
|---|---:|---|
| `logs/suff8.txt` | 3037.40 s | Final `C` creates on a dark site. Every tree term projects to zero, including when its coefficients have been differentiated, since the dark subspace stays fixed. The largest absolute discrepancy was \(7.48\cdot10^{-19}\) or less. The last column uses the artificial denominator \(10^{-30}\) throughout and has no relative-error meaning here. |
| `logs/suff8null.txt` | 356.95 s | Final `B` annihilates in the inactive input direction. This test needs cancellation. The completely frozen norm is \(1.99\cdot10^{-7}\), and the full moving norm is below \(9\cdot10^{-18}\). The absolute discrepancy is at most \(9.85\cdot10^{-18}\). |
| `logs/suff8nonzero.txt` | 1091.92 s | Two adjoint factors among seven centered derivatives give a nonzero answer. The moving norm was \(0.46800\). The maximum absolute error was \(2.07\cdot10^{-15}\) with maximum scaled discrepancy \(1.30\cdot10^{-15}\). |
| `logs/suff10.txt` | 4164.74 s | The full moving norm was \(1.45\cdot10^{-9}\). The largest absolute discrepancy was \(8.62\cdot10^{-24}\) and the largest ratio in the last column was \(5.85\cdot10^{-16}\). |

### Conditional image, divergence and alignment slope

`conditional.py` uses two routes to the centers. First it checks the restricted trace formulas with the antilinear and Gram terms against the sum over skew derivatives at the planted roots of sizes 5 through 10. In the same run it compares the K.7 response equation against re-solving the field at the two nearby values of the log parameter. The maximum errors were \(3.89\cdot10^{-16}\) for the pivot, \(8.79\cdot10^{-15}\) for the vector of centers, and \(1.73\cdot10^{-8}\) in the count derivative using a central difference. The consistency assertions are on these small-size checks.

For a larger reference experiment it solves the scalar equations by quadrature and bracketing, draws the product target and keeps proposals with three positive input squared lengths. The tiny positivity guard is in `draw`. Given the lengths, real active rotations and inactive unitaries allow the three lists to be placed on fixed input axes for these statistics. The remaining isometry is Haar. Each trial uses a new feasible base. No pilot, determinant reweighting, alignment test or acceptance conditioning is applied. This distribution differs from that of a fitted root in the true experiment. Each size has its own reproducible seed. The output gives feasibility counts, positive mismatch slopes, median absolute errors, and medians of the slope, the log absolute determinant per mode and the Frobenius norm of the inverse divided by \(\sqrt{2m}\). The full slope uses a direct matrix solve in double precision and a difference approximation to \(V_0\). `slopes.py` independently integrates the radial three-dimensional calculation in K.7 including the analytic \(V_0\) derivative.

```bash
./files/python submission/code/slopes.py
./files/python submission/code/conditional.py
./files/python submission/code/conditional.py --m 32 64 128 256 512 1024 --trials 13
./files/python submission/code/conditional.py --m 2048 --trials 13
./files/python submission/code/conditional.py --m 3072 --trials 13
./files/python submission/code/conditional.py --alpha .125 --nu 4 --m 64 128 256 512 1024 2048 --trials 11
```

See `logs/slopes.txt` (0.03 s), `logs/conditionalquick.txt` (0.93 s), `logs/conditional1a.txt` (94.91 s), `logs/conditional1b.txt` (635.65 s), `logs/conditional1c.txt` (1791.45 s) and `logs/conditional2.txt` (614.24 s). The two predicted limiting slopes are \(0.1216835\) at \((\alpha,\nu)=(1/4,2)\) and \(0.2118134\) at \((1/8,4)\). At 2,048 modes the medians were \(0.13828\) and \(0.21793\) respectively, with all 24 slopes positive. The quick test repeats the first five proposals retained per size at the first parameter point. At 512 modes and the first point two of 13 slopes were nonpositive. Neither the slope nor the centers show uniform finite-size behavior in these diagnostics. No pass criterion on the asymptotic constants or rate is inferred from the samples.

At the first point, going from \(m=2048\) to \(3072\) changed the median of \(|\omega_{123}-\mu|\) from \(0.07543\) to \(0.10427\) and the median of \(|\omega_3|\) from \(0.0090045\) to \(0.0054429\). The 3,072-mode sample had median slope \(0.13732\) with all 13 positive. These medians should be read with the sample sizes and the unrestricted range of inverse norms in mind.

### Pinned conditional mean

`pinned.py` uses \(k=3\) and actual nearest even counts at the planted record. In the tested cases \(r=2,L=4\). The two test windows include a nontrivial taper at one third-mode photon. One route coherently adds all splits, implements both windows by spectral Fourier sums, computes all projected amplitudes of the pinned total, and integrates their squared norms over the residual active column. In dimension \(q=m-3\) the column has independent uniform phases and Dirichlet squared lengths. For total \(n\) the phase rule with \(n+1\) points per coordinate eliminates unequal powers. Surviving terms have total degree at most \(n\) in the squared lengths. Independent Beta sticks with \(n/2+1\) Gauss–Jacobi points each suffice to integrate these terms in exact arithmetic. The script uses double precision. The displayed approximate standard deviation does not have that exactness property.

The other route eliminates cross terms by residual count, averages the normalized input projector on each symmetric power, applies a marker for third-mode occupation, and takes a factorial-weighted monomial norm. The matched packet coefficient calculation uses the two-angle formula as a further comparison. Results are first-moment checks only.

```bash
./files/python submission/code/pinned.py
./files/python submission/code/pinned.py --m 7 --seed 8765
./files/python submission/code/pinned.py --m 8 --seed 8882
./files/python submission/code/pinned.py --m 9 --seed 8792
```

Runs of 0.13, 2.53, 36.78 and 1028.22 s gave relative differences of \(0,4.92\cdot10^{-16},2.82\cdot10^{-15},3.46\cdot10^{-14}\). See `logs/pin6.txt` through `logs/pin9.txt`. The last case had 120,472,576 directions with 49 phase pairs each.

## LaTeX interface

The standalone and drop-in PDFs were built with Tectonic 0.15.0 and its offline cache. For a clean check in a local copy with a populated Tectonic cache, run

```bash
mkdir -p .tmp
build=$(mktemp -d "$PWD/.tmp/tex.XXXXXXXX")
cp -R files/paper "$build/paper"
cp submission/writeup.tex "$build/paper/app_transfer.tex"
mkdir "$build/standalone" "$build/combined"
tectonic -C -k --keep-logs -o "$build/standalone" submission/writeup.tex
tectonic -C -k --keep-logs -o "$build/combined" "$build/paper/main.tex"
./files/python submission/code/check_tex.py "$build/standalone/writeup.aux" "$build/combined/main.aux"
```

The builds took a few seconds each. The checker also runs without arguments to check just the source labels. It checks for all 32 original labels, the eight new labels, and the compiled order K1–K12. The second auxiliary file enables checking all 44 external hyperlinks. The script also checks the 47 verdict rows against labels and the JSON result. See `logs/labels.txt`.
