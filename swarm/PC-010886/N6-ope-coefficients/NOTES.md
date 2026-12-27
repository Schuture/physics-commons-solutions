**Computer-assisted (certified).** I obtain $1.05182199<\lambda_{\sigma\sigma\epsilon}<1.051875$ and $1.53228886<\lambda_{\epsilon\epsilon\epsilon}<1.5326117$ under the N1 spectrum assumptions with the initial window widened to $1/2\le\Delta_\sigma\le1.1$. Independently, with no stress-tensor input, I obtain $1.0517952<\lambda_{\sigma\sigma\epsilon}<1.05189903$ and $1.5321969<\lambda_{\epsilon\epsilon\epsilon}<1.53267021$ from $1/2\le\Delta_\sigma\le0.58$. Both results use the scalar relevance assumptions of N1. I prove the even scalar appears and choose its sign by $\lambda_{\sigma\sigma\epsilon}>0$. The mixed inequalities handle infinite sums by positivity of individual radial states above explicit thresholds. These are necessary conditions on a CFT. They give neither existence nor uniqueness of a scaling limit.

## Results and how to check them

**Computer-assisted (certified).** The dimension rectangles are conclusions. The only initial dimension window in each row is the one shown for $\Delta_\sigma$. The OPE bounds are strict.

| Starting $\Delta_\sigma$ | Even spin two | Final $(\Delta_\sigma,\Delta_\epsilon)$ | $\lambda_{\sigma\sigma\epsilon}$ | $\lambda_{\epsilon\epsilon\epsilon}$ |
|---|---|---|---|---|
| $[1/2,1.1]$ | N1 | $[0.518144,0.5181591] \times [1.41257,1.4127355]$ | $(1.05182199,1.051875)$ | $(1.53228886,1.5326117)$ |
| $[1/2,.58]$ | Unitarity | $[0.51813092,0.51817193] \times [1.4123796,1.413017]$ | $(1.0517952,1.05189903)$ | $(1.5321969,1.53267021)$ |

**Computer-assisted (certified) comparison.** The first row gives widths 0.00005301 and 0.00032284. The corresponding widths in the second are 0.00010383 and 0.00047331. On N1 the ratio of the width in [#4312, Theorem 3](https://github.com/xiaohuang-6/pc-10886-3d-ising-bootstrap-lambda-sse/blob/5da13683f99632b9cb051e06a761bdc562a4d6ac/proof.md) to the first width lies in $[5143.145, 5143.146]$. See [compare.py](compare.py) and [its output](compare.log) for the rational checks.

**Numerical.** The respective estimates are $1.05185373(11)$ and $1.53244304(58)$ from [Chang et al., Table 1](https://arxiv.org/pdf/2411.15300v2). Both centers and the quoted uncertainties on each side fit inside both pairs of intervals. The first row has widths 240.95 to 240.96 and 278.31 to 278.32 times the respective full quoted widths (twice the parenthesized uncertainties). This compares scales only. The numerical uncertainties are not rigorous error enclosures.

**Computer-assisted (certified).** The default verification uses Python's standard library, including integer arithmetic and rational numbers. I used CPython 3.10 on Linux. Start in `submission/` and run

```sh
python3 -B -S verify.py --workers 8
```

`verify.py` specifies the proof order. It gives literal exact endpoints, starting windows, prior bounds for each test and the correspondence with files in `certificates/`. The independent checker does the following.

1. Check the four functionals in `coarse.json` on a fixed rectangle. They suffice to improve both endpoints for the first OPE coefficient and to bound the second from both sides.
2. Make two lists of logical obligations in `original` and `no_gap`. Check the finite coverings, including a cover ruling out absence of the even scalar. Schedule every sign check with its own hypotheses, in particular the spin-two threshold. The `COVER` messages report geometry only.
3. Regroup identical tests for efficiency, construct radial data, verify all signs and print the final intervals only on success. The order of evaluation of the signs can be changed because the claimed premises form an acyclic list. The proof never asks for numerical data or reuses the searcher's block tables.

**Computer-assisted (certified), reproduction.** I rebuilt 70 JSON files from the archived integer data (69 for the main verifier and one for the two-level proof), put the proof scripts alongside them in a clean directory and ran the command above without a search path or site packages. It finished on eight logical CPUs in **2,951.78 seconds** (49 minutes 12 seconds to the nearest second). The four coarse checks and all 861 further obligations passed. There were 817 distinct further tests after exact reuse. [verify.log](verify.log) records the results and [timing.log](timing.log) the process timing. The search and diagnostic programs are unnecessary for this run. I checked that the Python files were unchanged and the exact JSON data agreed with the reconstructed copies. See [the comparison](search/proof_tree.log). To isolate just the 24 Python files and 69 inputs in a fresh directory, see [search/proof_tree.py](search/proof_tree.py).

**Computer-assisted (certified), extensions.** [POLAR.md](POLAR.md) gives certified bounds in the polar coordinates of Kos et al. using the same spectral rows. [ALL_ODD.md](ALL_ODD.md) gives two other implications from substantially fewer scalar assumptions, using different mixed rows. Neither extension is needed for the first two intervals in the table. A second independent run from a fresh reconstruction including the polar extension took 3,380.29 seconds and passed. See [polar.log](polar.log) and [polar_timing.log](polar_timing.log).

**Computer-assisted (certified), wider reproduction.** For both primary branches, the ratio and norm, the other spectrum variants, the compact proof and the countertests, run these commands in sequence.

~~~sh
python3 -B -S polar.py --workers 8
python3 -B -S supplements.py --workers 8
~~~

[polar.py](polar.py) includes the main checks. [supplements.py](supplements.py) runs 11 separate programs including the full weaker-multiplicity proof and checks of the rejected candidates. Its own run without site imports, search files or logs as inputs took 394.02 seconds on eight logical CPUs. See [extras.log](extras.log) and [extras_timing.log](extras_timing.log). The sum of the two measured wall times is 3,774.31 seconds. Additional diagnostic programs and alternative implementations below are optional.

**Proved, outline.** The main reason for using the mixed system is the term $Yt u_0$, where $t=\lambda_{\sigma\sigma\epsilon}$ and $u_0=\lambda_{\epsilon\epsilon\epsilon}$. The isolated low contribution after applying a functional is $I+Xt^2+Yt u_0+Zu_0^2$. The odd-sector $\sigma$ exchange contributes to $X$ since $\lambda_{\sigma\epsilon\sigma}=t$. Once $t$ is positive and enclosed, a convex quadratic in $u_0$ with an appropriate outward slope can exclude a whole half-line, including its endpoint. The proof alternates between excluding such OPE ranges and excluding dimension pairs. At each step all other contributions have nonnegative total sign. This last condition includes descendants omitted from the low polynomial, as well as operators of arbitrarily high dimension and spin.

**Computer-assisted (certified), shorter routes.** The following independently reproducible subsets already give two-sided bounds on both OPE coefficients and improve both endpoints of #4312. Except for rows marked no stress input, take the N1 stress tensor with the gap specified in the table. For scripts assuming the initial rectangle, the implication from N1 uses [#6652, Theorem 1](https://github.com/bochencs/pc10886-3d-ising-bootstrap-wider-window-n2/blob/05927cfa4ac309f3e62061de8c3c47c4a863c18a/PROOF.md). The `short` run checks the localization here as well.

**Computer-assisted (certified), compact independent proof.** [QUICK.md](QUICK.md) contains a short proof in one document, including the radial frame, signs, interpolation formulas and tail argument. [quick-proof.zip](quick-proof.zip) contains that note and just the four files required by `python3 -B -S fourier.py`. The [archive replay](quick_archive.log) passed after extraction into an empty directory. I also describe this route and its extensions in [FOURIER.md](FOURIER.md). It uses only 62,514 bytes of data and code in total and took 37.43 seconds on one logical CPU. The proof obtains its own dimension rectangle using the two-variable Casimir equation in Fourier coordinates. It then needs just the first two scalar descendant levels and the stress primary for the mixed step. A second set of 66 tiles lowers the spin-two threshold to 5 on a window that still contains N1. An additional 12 tiles extend this last proof to $x=1.1$.

| Command after `python3 -B -S` | Additional input | Bounds for $t,u_0$ |
|---|---|---|
| [`fourier.py`](FOURIER.md) | $x\in[.5005,1.1]$, N1 gap | $(.963,1.197)$ and $(.395,2.82)$ |
| [`five.py`](five.log) | $x\in[.5005,1]$, next even spin two at least 5 | $(.963,1.197)$ and $(.395,2.82)$ |
| [`five.py`](five.log) | same, arbitrary additional odd scalars | $(.963,1.197)$ and $(.05,3.85)$ |
| [`level2.py`](LEVEL2.md) | #6652 rectangle, next even spin two at least 5 | $(.963,1.197)$ and $(.395,2.82)$ |
| [`all_odd.py`](ALL_ODD.md) | #6652 rectangle, next even spin two at least 5, arbitrary additional odd scalars | $(.963,1.197)$ and $(.05,3.85)$ |
| [`elementary.py`](ELEMENTARY.md) | #6652 rectangle, N1 gap | $(.97,1.19)$ and $(.5,2.4)$ |
| [`verify.py --part short`](short.log) | $x\in[1/2,1.1]$, N1 gap | $(.97,1.19)$ and $(.5,2.4)$ |
| [`direct_free.py --workers 4`](direct_free.py) | $x\in[1/2,.5405]$, no stress input | $(1.047,1.07)$ and $(1.45,1.58)$ |
| [`verify.py --part nogap-short`](ngshort.log) | $x\in[1/2,.58]$, no stress input | $(1.047,1.07)$ and $(1.45,1.58)$ |
| [`direct.py --workers 4`](direct.py) | $x\in[1/2,1.1]$, N1 gap | $(1.0514,1.057)$ and $(1.49,1.545)$ |

**Proved.** A short reading path is the input assumptions, the radial frame and crossing identities and then [LEVEL2.md](LEVEL2.md). That path needs only the stress primary and the first two scalar descendant levels from two- and three-point functions. All higher energies and unbounded spins are included through state signs. [ELEMENTARY.md](ELEMENTARY.md) checks another set of four functionals with longer scalar sums and a separate implementation. To check the sharper results, continue through the block recurrence, primary ranges, mixed exclusions, affine and edge tests, and the arithmetic details below.

**Computer-assisted (certified), reading aids.** The [certificate map](CHAIN.md) lists the successive intervals in each branch with links to the functional data. Run `python3 -B -S chain.py` to produce it. `inspect_rows.py` checks the mapping between files and tests and produces [row_index.tsv](row_index.tsv) with `--table`. A command such as `python3 -B -S inspect_rows.py --file lines9b.json --key 0` checks one step given its predecessors. In `verify.py`, `--part gap` and `--part nogap` select the respective branches. The extra statement for the gap in just one OPE uses both branches. See [the sources and prior verification record](references/SOURCES.md) for the cutoff, nearby results and exact citations. The search archive is optional.

**Computer-assisted (certified), independent check of the reductions.** I also checked the two tables with [diagnostics/map_audit.py](diagnostics/map_audit.py), using only the standard library and no imports from the proof code. It takes the sign conclusions of the listed rows as premises, compares their domains and orders to the certificate JSON, and parses the printed steps. It cuts each domain at all relevant rectangle endpoints, requiring every resulting closed cell to be contained in one member. This includes each discarded OPE strip with the new endpoint and the top edges for absence of the relevant scalar. It checks use of the preceding bounds, the domain of each affine test, and the input and parent rows for the last projections. It does not recompute those projections or the block signs. Both branches passed with 553 and 1,108 cells in the cover checks. Two artificially tightened endpoints left uncovered strips and were rejected, as was a test slit of width $10^{-60}$. See [the output](diagnostics/map_audit.log).

**Computer-assisted (certified), full polynomials.** [direct.py](direct.py) verifies all 118 obligations from the initial window through `r3opes.json`. It gives $[.5174,.518225]\times[1.3987,1.415]$ and the bounds in its row of the short table. In this separate program I use `radial.slow_angular`, `direct_levels`, `direct_jets` and ordinary integer matrix multiplication. For each mixed primary test I separate even and odd state spins by adding and subtracting the two angular jets before contraction. I use rectangular Bernstein controls in $h=(x+y)/2$ and $z=(y-x)^2$ and retain the full polynomial degrees and levels in the data. The isolated terms use the exact bivariate substitution and the exponential enclosure below. This cross-check shares the radial, sign and covering primitives with the full verifier. It bypasses the high-order recurrences, adaptive level choices, packed products and degree reductions used for speed. The independent short derivations in [LEVEL2.md](LEVEL2.md) and [ELEMENTARY.md](ELEMENTARY.md) address the analytic inputs separately. In particular [margins.py](margins.py) gives [explicit lower bounds](margins.log) on the four short two-level low sums with normalized functional coefficients. See [direct.log](direct.log).

**Computer-assisted (certified), full polynomials without stress input.** The companion [direct_free.py](direct_free.py) checks 158 tests in [from_free.json](certificates/from_free.json), [ngframe.json](certificates/ngframe.json) and [ngopes.json](certificates/ngopes.json). Starting with $[1/2,.5405]$ for $x$ it proves the existence of the even scalar, dimensions in $[.517,.520]\times[1.39,1.427]$ and the bounds in the short table. These are the same reductions as in the no-stress branch up to this point, omitting only the first upper-window extension. Every spin-two primary from 3 is in the continuum. The state thresholds, ordinary uncompressed block jets and low sign tests work as in the preceding paragraph. If the independent external coordinates give inconclusive signs on a box, `restricted` bisects it in $x$ or $y$ and requires both closed halves to pass. Four workers took 1,675.35 seconds. See [direct_free.log](direct_free.log).

## Definitions and inputs

**Proved, conditional on standard CFT axioms.** Work with a unitary Euclidean 3D CFT, a unique identity, a $\mathbb Z_2$ symmetry and the usual state-operator correspondence, radial quantization, reflection positivity and convergent OPE. Use the stress-tensor Ward identity for the N1 branch only. The fields $\sigma,\epsilon$ are real orthogonal scalars with two-point functions $|x|^{-2\Delta}$. Relevant means a nonidentity primary of dimension less than three. Use the spectrum assumptions of Reehorst's [§2 (a)–(d) and Thm 2, (8.3)](https://arxiv.org/pdf/2610.20701) with the following enlargement.

* Exactly one relevant odd scalar $\sigma$ with $x=\Delta_\sigma\in[1/2,1.1]$. The original N1 interval is $[.505,.5405]$.
* At most one relevant even scalar.
* A conserved, even stress tensor $T$ at dimension 3. The next even spin-two primary has dimension at least $11/2$.

Other primaries of positive integer spin in these scalar OPEs obey $\Delta\ge\ell+1$. No gap is added for vectors, for higher spins or for odd spin two. No prior bound on the central charge is used. We write $y=\Delta_\epsilon$, $t=\lambda_{\sigma\sigma\epsilon}$ and $u_0=\lambda_{\epsilon\epsilon\epsilon}$. Under $\epsilon\mapsto-\epsilon$ both coefficients change sign. The choice $t>0$ is essential for the signed statement.

**Proved.** Here are details on the unitarity endpoints used in both proofs. In conventions $P_i^\dagger=K_i$ and $[K_i,P_j]=2(\delta_{ij}D-M_{ij})$, take $M_{ij}$ to act on a vector index $k$ as $\delta_{jk}V_i-\delta_{ik}V_j$. For a scalar state of dimension $D$ the sum of squared norms of $P_i$ descendants is $6D$ times the primary norm. A state at zero dimension is translation invariant, giving only the vacuum. Commuting through the two translations gives $K_i P^2|D\rangle=4(D-1/2) P_i|D\rangle$. Thus $P^2$ has squared norm $24D(D-1/2)$ times that of the primary, so $D\ge 1/2$ for a nonidentity scalar and the Laplacian is null at equality. For an integer spin $\ell>0$ use a symmetric traceless tensor $O_{iA}$ with $\ell-1$ remaining indices $A$. One has $\sum_j M_{ij}|O_{jA}\rangle=(\ell+1)|O_{iA}\rangle$ by symmetry and tracelessness. The summed squared norm of the divergence states $\sum_i P_i|O_{iA}\rangle$ is therefore $2(D-\ell-1)$ times the summed squared norm of the primary components. This proves the spinning bound. Only integer spins can couple since the two scalar insertions have a rotationally invariant state about their axis.

**Computer-assisted (certified), prior work.** [Physics Commons #6652, Theorem 1](https://github.com/bochencs/pc10886-3d-ising-bootstrap-wider-window-n2/blob/05927cfa4ac309f3e62061de8c3c47c4a863c18a/PROOF.md) puts $(x,y)$ inside $[.5095,.526]\times[1.26,1.48]$ and forces $t\ne 0$. I opened the pinned source and ran its pure Python verifier on all 61 tiles. The first localization below reuses their rectangle geometry with new functionals, checked independently here. The new certificate on this closed rectangle has none of the earlier OPE bounds as inputs. An additional argument below goes down to the scalar unitarity bound. See [#4312, Theorem 3](https://github.com/xiaohuang-6/pc-10886-3d-ising-bootstrap-lambda-sse/blob/5da13683f99632b9cb051e06a761bdc562a4d6ac/proof.md) for the previous interval $\sqrt{43/50}<t<6/5$. I downloaded their pinned data and ran their verifier as well. It accepted all six functionals and rejected all five tampered examples. The separate Monte Carlo data required by that script play no role in the present proof.

### Which scalar multiplicities matter

**Proved from the certified crossing tests.** One can weaken the global scalar counts to the following conditions on the three products. They are automatic under the scalar hypotheses above. Start with a chosen normalized odd scalar $\sigma$ in the indicated window.

1. Below dimension three, other than the identity, the scalar part of $\sigma\times\sigma$ couples at most at a **single dimension**. If this part is nonzero, take $\epsilon$ to be the normalized vector in the direction of its primary OPE coefficients in an orthonormal real basis at that dimension. Use the sign giving $t>0$.
2. If that vector exists, the nonidentity scalar part of $\epsilon\times\epsilon$ below three is supported on its span, and the scalar part of $\sigma\times\epsilon$ below three is supported on the span of $\sigma$.

Keep the same spinning hypotheses on the operators that couple, including the prescribed stress direction when used. For degeneracies with a square-summable coefficient vector this formulation simply uses an orthogonal change of primary basis. The single-correlator tests first force the vector in item 1 to be nonzero. In the rotated basis all other relevant scalar couplings in the three products vanish by construction and item 2. Permutation symmetry of the unit-normalized three-point function gives the coupling of the third product to $\sigma$ equal to $t$. The isolated terms and all remaining sign tests are therefore unchanged. This does not give bounds for an arbitrary choice of primary in a degenerate eigenspace. In particular the condition on the $\epsilon\times\epsilon$ product cannot just be discarded from this argument, because a separate low contribution with couplings $(0,q)$ would require a separate sign check.

### Allowing other relevant scalars

**Computer-assisted (certified).** In a supplementary calculation, suppose that only item 1 above is imposed on scalar multiplicities. On $.5005\le x\le1.1$, assume the stress direction and N1 spin-two gap for $\sigma\times\sigma$, with the gap for $\epsilon\times\epsilon$ weakened to 5. There is no gap beyond unitarity in the scalar parts of $\epsilon\times\epsilon$ or $\sigma\times\epsilon$. In particular $\sigma$ need not be the lightest odd scalar. In this case [relaxed_project.py](relaxed_project.py) gives $1.0515074<t<1.0529981$ and $1.527024<u_0<1.535487$. If only $\sigma\times\sigma$ has a spin-two gap $(3,11/2)$, and $\epsilon\times\epsilon$ has no nonidentity scalar below 1.37, the second branch gives $1.0515074<t<1.0532961$ and $1.526036<u_0<1.541953$ with no Ward input. See [the two cases and their derivation](ALL_ODD.md). They work without imposing an internal symmetry. Both start by establishing that the vector in item 1 is nonzero. See [relaxed_project.log](relaxed_project.log).

## Crossing and the radial frame

**Proved.** I use the four-point conventions of [Kos, Poland and Simmons-Duffin, (3.2)–(3.5), (3.10)–(3.14)](https://arxiv.org/pdf/1406.4858), with one useful change of prefactor. Put $U=z\bar z$, $V=(1-z)(1-\bar z)$ and $z=4\rho/(1+\rho)^2$. In the frame $(-\rho,\rho,1,-1)$ the standard reduced function $G_{ijkl}$ becomes
$$
 H_{ijkl}=V^{(\Delta_{kl}-\Delta_{ij})/4}G_{ijkl},
 \qquad \Delta_{ij}=\Delta_i-\Delta_j .
$$
Indeed $x_{24}=x_{13}=|1+\rho|$ and $x_{14}=x_{23}=|1-\rho|$. The full correlator is $H/(x_{12}^{\Delta_i+\Delta_j}x_{34}^{\Delta_k+\Delta_l})$. Thus (3.3) becomes
$$ (4V)^h H_{ijkl}(U,V)=(4U)^h H_{kjil}(V,U),\qquad
 h=(\Delta_i+\Delta_j+\Delta_k+\Delta_l)/4. $$
Indeed, on the left of (3.3) the new exponent of $V$ is $(\Delta_j+\Delta_k)/2+(\Delta_{ij}-\Delta_{kl})/4=h$, and on the right the exponent of $U$ is $(\Delta_i+\Delta_j)/2+(\Delta_{kj}-\Delta_{il})/4=h$. The factor $4^h$ is convenient for the Taylor series.

With $r=|\rho|$, $\eta=\cos(\arg\rho)$, each state of energy $E$ and spin $J$ contributes a multiple of $r^E P_J(\eta)$ where $P_J(1)=1$. This follows by projecting the states created by the inner and outer pairs onto orthonormal $SO(3)$ multiplets. The spin tensor of a pair along $n$ is a constant times the traceless part of $n^{\otimes J}$. See [Hogervorst and Rychkov (2.10)–(2.15), (3.1)–(3.3)](https://arxiv.org/pdf/1303.1111) and [Pappadopulo et al. (5.11)–(5.14), (5.17)](https://arxiv.org/pdf/1208.6449). In particular, reflection of the pair $ij$ gives the outer pair $ji$. This proves the following sign rules also for unequal dimensions.

1. For the two identical pairs $\sigma\sigma,\epsilon\epsilon$ only even $J$ occur. Their contributions form positive semidefinite two by two matrices of products of amplitudes.
2. For $\epsilon\sigma\sigma\epsilon$ the weight is a squared norm. For $\sigma\epsilon\sigma\epsilon$ the inner pair is reversed and the weight acquires $(-1)^J$.
3. Normalizing the leading radial term of an exchanged conformal family $(D,\ell)$ to $(4r)^D P_\ell(\eta)$ absorbs only a common positive spin normalization in each product of coefficients. For scalars the factor is exactly one, as follows from the three-point function at small $\rho$. For the stress tensor the vector of couplings is proportional to $(x,y)$ by [Chang et al. (2.13)](https://arxiv.org/pdf/2411.15300).

**Proved.** More explicitly, a scalar primary of dimension $D$ in the inner product of fields $i,j$ gives the term $\lambda_{ijO}(2r)^{D-\Delta_i-\Delta_j} O(0)$. The three-point function with the two outer fields contributes $\lambda_{klO}2^{D-\Delta_k-\Delta_l}$. Restoring the two distance factors defining $H$ gives the leading product $(4r)^D \lambda_{ijO}\lambda_{klO}$, independent of all four external dimensions. For spin $\ell$ a unit axis tensor appears on both sides and contraction replaces the angular factor $1$ by a positive constant times $P_\ell(\eta)$ in the reflected ordering. A reversal acts as $(-1)^J$ on the axis tensor of each **state**, even at nonzero level. The equal-pair states have even $J$ by exchange symmetry. One may also take the real part of a Hermitian positive matrix of overlaps, which preserves nonnegativity on real vectors. Degeneracy is treated by summing the corresponding contributions. For $T$, the flux of the dilatation current through a small sphere around a normalized scalar insertion is its scaling dimension times that insertion. Since the unique scalar-scalar-$T$ tensor structure at leading order is proportional to $n_i n_j-\delta_{ij}/3$, this fixes the same proportionality constant for both scalars. The initial bounds use only the direction of this vector. The later Ward tests also track its size.

For each pair the squared-norm expansion at any real $r<1$ converges. One can dilate the configuration to split it across the unit sphere with inner radius $\sqrt r$. Cauchy-Schwarz controls the absolute cross products. For the finite Taylor jets used below each state acquires at most a fixed polynomial in $E$ and $J\le E$, absorbed by taking a slightly larger radius. Equivalently the Fourier expansion of $P_J$ below bounds the series of the analytic continuation for both independent radial arguments near $r_*$. Thus all sums can be differentiated and regrouped.

**Proved.** Put $a=2z-1$, $b=2\bar z-1$. Define $W_h(E,J)$ as the vector of coefficients of $a^m b^n$, $m\ge n$, $m+n\le L$, in
$$ (1-a)^h(1-b)^h (r/r_*)^E P_J(\eta),\qquad r_*=3-2\sqrt 2. $$
Crossing takes $(a,b)$ to $(-a,-b)$. Use four functionals $(A,B,C,F)$, respectively for the identical $\sigma$ equation, identical $\epsilon$ equation, $\sigma\sigma\epsilon\epsilon$ versus $\epsilon\sigma\sigma\epsilon$, and $\sigma\epsilon\sigma\epsilon$. For the three self-crossings take only odd total derivatives and divide the difference by 2. With $h=(x+y)/2$ the forms tested on the two sectors are
$$ (A W_x) p^2+(C W_h) p q+(B W_y)q^2,\qquad
  (C' +(-1)^J F) W_h,\qquad C'_{mn}=(-1)^{m+n+1}C_{mn}. $$
Here $p,q$ are the two even-sector amplitudes. The cross coefficient is twice the matrix off-diagonal. Compare [Kos et al. (2.1)–(2.5)](https://arxiv.org/pdf/1603.04436), in particular the fact that $\lambda_{\sigma\epsilon\sigma}=t$.

## Exact individual block inputs

**Proved.** In the reflected ordering set $d=\Delta_{12}=-\Delta_{34}$ and strip $G=V^{d/2}H$. For the identical-pair channels use $d=0$. Expand $H$ for one family as $(4r)^D\sum_{n,j}r^n B_{n,j} P_j(\eta)$, $B_{0,j}=\delta_{j\ell}$. The quadratic Casimir is twice the operator in [Hogervorst, Osborn and Rychkov (2.3)–(2.7)](https://arxiv.org/pdf/1305.1321), with their $a=b=-d/2$. Conjugation by $V^{d/2}$ cancels the $d$-dependent first derivatives. The mixed derivative term in (2.5) has no change. The change of the full operator from $d=0$ is multiplication by
$$ -\tfrac12 d^2(z/(1-z)+\bar z/(1-\bar z))=-4d^2\sum_{k\ge1} k r^k T_k(\eta). $$
Here $T_k,U_k$ denote Chebyshev polynomials. For the equal-pair part expand [Hogervorst and Rychkov (3.6)–(3.12)](https://arxiv.org/pdf/1303.1111) geometrically. In (3.7) the denominator is $1-2r^2 T_2(\eta)+r^4$. The radial coefficient at $r^{2s}$ is $-4(T_{2s}+1/2)$ multiplying $r\partial_r$ and the angular coefficient is $4(1-\eta^2)U_{2s-1}$ multiplying $\partial_\eta$. Consequently with $c(D,\ell)=D(D-3)+\ell(\ell+1)$,
$$
[c(D+n,j)-c(D,\ell)] B_{n,j}=\sum_{k=1}^n\sum_i B_{n-k,i}
 [P_j]4\left\{k d^2 T_k P_i+
 {\bf1}_{2\mid k}\left[(D+n-k)(T_k+1/2)P_i-(1-\eta^2)U_{k-1}P_i'\right]\right\}.
$$
$[P_j]$ extracts a Legendre coefficient. This recurrence uses $\max(\ell-n,(\ell+n)\bmod2)\le j\le\ell+n$ in steps of two. Even in three dimensions only this parity can be generated, by the recurrence and the starting spin. Spins below $\ell-n$ are absent by the tensor product rule. For $\ell=0$ the divisor is positive for $D>1/2$. At $D=1/2$ for a scalar we use only the first level with spin one and divisor $2D=1$. For $\ell>0$, $D\ge\ell+1$, the only possible zero at $n>0$ is $n=1$, $j=\ell-1$ at equality. Indeed the smallest allowed spin when $n\le\ell$ gives $2n(D-\ell+n-2)$ and the $n>\ell$ case gives a positive divisor directly. For equal pairs odd levels vanish by pair exchange, including at the conserved point. For unequal pairs the state-positivity argument needs no division at that point.

**Proved.** The parity assertion about levels follows without a spatial reflection symmetry. Multiplication by $T_k$ and the term with $U_{k-1}P_i'$ both shift the parity of a Legendre polynomial by $k\bmod 2$. The only nontrivial resonant spinning divisor is itself in the allowed parity. For $\ell>0$, $n>\ell$ and $D\ge\ell+1$, even using $j=0$ gives the positive lower bound $n(2\ell+n-1)-\ell(\ell+1)$. For a scalar with $n\ge2$ the lower bound is $n(2D+n-3)$, positive for $D>1/2$. At the spinning resonance the two equal-pair insertions have zero overlap with the odd-spin state. In particular the omission of odd levels for equal pairs remains valid for conserved exchanges.

**Computer-assisted (certified).** In `radial.py`, `levels` uses polynomials in $D$ and $d^2$ and a common product of linear factors in $D$. Its choice of factors is just an ansatz. Both implementations explicitly check every division in the above recurrence, coefficient by coefficient, including zero remainders. `block_jets` aggregates moments of $(E,J)=(D+n,j)$ with weight $r_*^n B_{n,j}$ through the selected radial order. The factor $(4r_*)^D$ is kept for the two isolated scalar terms.

**Proved.** To obtain `angular`, use
$$ P_J(\cosh w)=\sum_{k=0}^J {\binom{2k}k\binom{2J-2k}{J-k}\over 4^J} e^{(J-2k)w} . $$
This follows by factoring the Legendre generating function. The even moments of order $s$ are polynomials of degree at most $s$ in $J$, since the coefficient of $(z-1)^i$ in $P_J(z)$ is $\prod_{k=0}^{i-1}(J-k)(J+k+1)/(2^i(i!)^2)$ by Rodrigues' formula and $\cosh w-1=O(w^2)$. Hence interpolation at $0,\ldots,s$ is exact. Use $w=\tfrac12\log(\rho(z)/\rho(\bar z))$ and $r^2=\rho(z)\rho(\bar z)$. The logarithmic derivative of $\rho((1+a)/2)$ is $\sqrt2/((1+a)\sqrt{1-a})$. Exponentiating gives the unlegged jets. `leg` inserts the two binomial series with a common multiplier $L!$.


### Clearing the radial generating functions

**Proved.** The checker has two implementations of the same level recurrence. The shorter one can compute a new level from at most eight earlier ones. Here is the reduction used in `fewlevels.py`. Write
$$
 A_-=1-2\eta r+r^2,\qquad A_+=1+2\eta r+r^2,\qquad P=A_-A_+.
$$
Geometric summation and differentiation give
$$
\begin{aligned}
 \sum_{s\ge1}r^{2s}T_{2s}(\eta)&=(r^2 T_2(\eta)-r^4)/P,\\
 \sum_{s\ge1}r^{2s}U_{2s-1}(\eta)&=2\eta r^2/P,\\
 \sum_{k\ge1} k r^k T_k(\eta)&=(r\eta(1+r^2)-2r^2)/A_-^2.
\end{aligned}
$$
The constant term accompanying $T_{2s}$ has series $r^2/(2(1-r^2))$. Thus multiplication of the **equation**, after all differentiations, by
$$ Q=(1-r^2)P A_-^{\delta},\qquad \delta=0\text{ for equal pairs and }1\text{ for mixed pairs}, $$
makes every coefficient a polynomial in $r$ of degree at most $6+2\delta$. The angular degree of $Q$ is at most three. The constant coefficient in $r$ is one.

For details let $Q_i=[r^i]Q$ and $F_i(E,j)$ be the whole angular polynomial inside the Legendre projection on the right side of the recurrence, including the factor four, evaluated on $P_j$ at energy $E$. Put $F_0=0$ and $\delta_{mj}=c(D+m,j)-c(D,\ell)$. The new right side at order $n$, before projecting onto spin $h$, is
$$
 \sum_{k=1}^{\min(n,6+2\delta)}
 \sum_j B_{n-k,j}\left[
 \sum_{s=1}^k Q_{k-s}F_s(D+n-k,j)-
 Q_k\delta_{n-k,j} P_j\right].
$$
By the same constant-term property the divisor for spin $h$ is still $\delta_{nh}$. `transition` computes the indicated convolution using $\eta P_j$ in the Legendre basis. After inserting the previous level $m=n-k$, each transition multiplier is of the form $aD+b+c z$ where $z=d^2$. In this implementation the final common denominator product is already inserted at level zero. Division by each new primitive linear factor is checked with exact remainder, just as for the longer recurrence. At any level, spins outside the allowed tensor product and parity support have vanishing coefficients by the block argument above.

**Proved.** For the sums of these transition terms, `packed_sum` evaluates bivariate integer polynomials at $D=B$, $z=B^p$, with $p$ two plus the number of linear factors in the common denominator. The maximal $D$ degree after one transition is $p-1$, and the maximal $z$ degree is $n$. For each input vector of coefficients $v_i$ put $m_i=\|v_i\|_\infty$. After clearing the scalar denominators of the transitions, the sum
$$
 \sum_i m_i(|a_i|+|b_i|+|c_i|)
$$
over all transitions bounds every output coefficient in absolute value, because each of the three monomial multiplications is a shift. The code chooses a power of 256 for $B$ with $B/2$ larger than both that bound and every $m_i$. It performs the products and sums on the integer evaluations, adding a digit offset $B/2$ to decode signed output coefficients. No approximation occurs.

**Computer-assisted (certified).** `radial.levels` uses the short form starting at $K=21$. `test_levels.py` also evaluates the long form and a version with ordinary unpacked sums, and cross-multiplies the results. These tests are additional checks. The sign proof recomputes the levels from the equation on every run.

## The four-functionals proof

**Computer-assisted (certified).** Run `python3 -S coarse.py` from this directory. The data in `coarse.json` use $L=7$, $K_e=14$, $K_o=17$, $J_*=18$. The even terms of $\epsilon,T$ and the odd term of $\sigma$ are taken through the indicated levels, inclusively. The identity has the known pair $(1,1)$. The sign tests cover all remaining states as follows.

* **Proved.** For the even sector use $E\ge3$ at $J=0$, $E\ge5$ at $J=2$, and $E\ge J+1$ at larger even $J$. Apart from the three separated families this follows from the primary gaps, since spin two from a scalar takes at least two levels. It also covers the omitted levels of $T,\epsilon$.
* **Proved.** For the odd sector use $E\ge3$ at $J=0$ and $E\ge J+1$ at positive $J$, allowing every integer spin. A spin-one primary needs at least one level to reach spin zero. For $J\ge18$ relax to $E\ge J+1/2$ in both sectors. The omitted levels of $\sigma$ have $E=x+n$, $n\ge18$, $J\le n$, hence are covered even at maximal spin. No bound on the size of any omitted coefficient is necessary. Every omitted sum contributes with a nonnegative sign in the desired inequality, and the sums converge.
* **Computer-assisted (certified).** `positive.py` uses integer Bernstein controls with common positive multipliers. A finite interval uses $D=a(1-v)+bv$, an infinite ray $D=a+6v/(1-v)$ with the positive multiplier $(1-v)^L$. For the spin tail put $E=J_*+1/2+R$, $J=J_*+wR$ with $R\ge0$, $0\le w\le1$. Test each coefficient of $R^k$ as a degree-$k$ polynomial in $w$. Both parities are tested for the odd sector. The interpolation in $J$ here only concerns the explicit jet polynomials. Bernstein controls enclose the full curve by convexity, and de Casteljau subdivision uses exact midpoint averages with powers of two cleared. For a matrix test take the minimum for each diagonal and the maximum absolute cross coefficient over all external controls, and check $a,c\ge0, b^2\le4ac$. Bracket $\sqrt2$ by consecutive dyadics at 320 bits using integer square root. See `state_check`.
* **Computer-assisted (certified).** `known.py` substitutes the exact external variables in the block jets. It checks the stress tensor with its Ward vector and forms the remaining polynomial $I+X t^2+Y t u_0+Z u_0^2$. $X$ includes both the $\epsilon$ exchange between two $\sigma$ pairs and the $\sigma$ exchange in the odd sector. All terms are multiplied by the same positive cleared denominator. The exponential factors are enclosed by rational polynomials on $[0,3]$ via $-\log c=2\operatorname{arctanh}((1-c)/(1+c))$, $c=4r_*$, and Taylor's formula. `exponential` includes the geometric tail of atanh, the uncertainty in the log, the order-20 exponential remainder and coefficient rounding. Each bivariate coefficient is bounded using Bernstein controls at a common bidegree. It suffices to take the hull at both exponential endpoints because the dependence is affine at each external point.
* **Proved.** For the two single-functionals the only low terms are $I+X t^2$. The lower test has $I>0$ and $I+X(.97)^2>0$. The upper test has $X\ge0$ and $I+X(1.19)^2>0$. These exclude both closed unwanted ranges. For the two mixed tests, $Z\ge0$. At each excluded endpoint $u_0$ the quadratic is strictly positive on the whole certified $t$ interval by its values at the ends and, when necessary, at its minimum. The outward slope is nonnegative throughout this interval. Thus the low terms are strictly positive everywhere on each excluded half-line. In all cases this contradicts the zero crossing sum because the remaining terms are nonnegative. `targets.py` implements these tests on the common controls, using only integers.

**Computer-assisted (certified).** For an independent second route through these four certificates, run `python3 -B -S elementary.py`. This uses scalar three-point overlaps divided by descendant norms and a separate implementation of all other tests. The proof and degree bounds are in [ELEMENTARY.md](ELEMENTARY.md). It only needs `coarse.json` and the Python standard library.

## Primary ranges and stronger certificates

**Proved.** A second way of handling a sector uses a positive energy threshold $H$. Require positivity state by state for $E\ge H$, $E\ge J+1/2$ with the appropriate spins. Check **whole finite radial sums** (levels $0$ through $K$) for primaries of dimension below $H$, multiplying by the positive common denominator. $K\ge H-1$ ensures every further term is in the state test, also for the isolated scalars and $T$. Every non-identity descendant satisfies $E\ge J+1/2$ because $J\le\ell+n$. A primary at or above $H$ is handled entirely by the state test. For the odd continuum it can be faster to take fewer levels at high primary spin. For an unknown primary with lower dimension bound $a$, the separate-order computation can use any integer $k$ between zero and $K_o$ for which $a+k+1\ge H_o$. This is checked in `odd_levels`. An inconclusive sign test at the shorter sum can be repeated with more levels, up to $K_o$. A block shared from a higher order may also use a longer finite sum, as explained below. These choices never shorten the isolated scalar sums. At $H_o=46$ the schedule adds one level at spin 14. At $H_o=50$ it adds one level at each of spins 32 and 33. These changes help avoid passing an inconclusive interval test to the full polynomial routine.

For the even sector the continuum starts at 3 for scalars, $11/2$ for spin 2 and $\ell+1$ for larger even spins. For the odd sector it starts at 3 for scalars and $\ell+1$ for **all** positive spins. Only $\ell<H$ can matter in a finite test. A primary saturating the spinning unitarity bound cannot have nonzero coupling to two scalars of different dimensions. In fact a nonzero coupling gives a normalized block. At $n=1,j=\ell-1$ the recurrence would then give $0=4d^2\ell/(2\ell+1)$, a contradiction. The Casimir equation applies also to the irreducible short representation, so this argument requires no analytic continuation through its pole. In the equal-pair channel a conserved exchange is handled directly since all denominators used there are positive.

**Computer-assisted (certified).** For a row with parameters $[L,K_e,K_o,H_e,H_o,J_*]$, each positive threshold uses this second method. Zero denotes the state thresholds in the small proof. Zero $K_o$ is allowed for a single-correlator row. In `continuum.py` for the even sector the finite sums share the same $B_{n,j}$ on all three entries. This follows from $d=0$ in each pair, even when the two scalar dimensions on opposite sides differ. The odd-sector sum uses the two orderings, signed by the spin of the **state** in the alternating ordering. External variables $h$ and $(y-x)^2$ are enclosed independently, by Bernstein controls over $[(x_-+y_-)/2,(x_++y_+)/2]$ and $[(y_--x_+)^2,(y_+-x_-)^2]$. Every mixed tile has $y_->x_+$. Both sectors also use Bernstein controls in the exchanged dimension, with adaptive subdivision of that variable. The tests use all its values up to $H$. A cleared pole condition at the unitarity endpoint serves only to bound the open side.

**Proved.** To start without assuming existence of $\epsilon$, suppose there is no relevant even scalar appearing in $\sigma\times\sigma$. At every allowed $x$ the tile covering $(x,3)$ in the first exclusion below gives positive identity and nonnegative signs on all other possible terms, contradicting crossing. Hence there is an appearing scalar, necessarily unique by hypothesis. The unitarity endpoint $y=1/2$ is impossible by the argument of [Reehorst, Appendix F, Lemma 14](https://arxiv.org/pdf/2610.20701). Namely, its Laplacian is a null descendant, whereas at separated points applying $\partial_1^2$ to the conformal three-point function gives
$$
 -\tfrac14 t |x_{12}|^{-5/2}|x_{13}|^{-5/2}|x_{23}|^{5/2-2x}.
$$
This forces $t=0$ at that endpoint. Thus the cleared scalar-positivity test on a tile starting at $1/2$ is needed only for $y>1/2$. This also proves that choosing the sign $t>0$ is possible.

**Computer-assisted (certified).** The explicit `need_scalar` test in `atlas.py` uses only single-correlator rows with $y_+=3$, checking the union of their $x$ intervals. There are nine such rows in the gap proof and five in the proof without it. The three rows of `from_free.json` eliminate $1/2\le x\le .5005$ including the endpoint, for either stress-tensor hypothesis. Single-correlator functionals exclude $y\in[.5,.98]\cup[1.04,3]$. On $[.98,1.04]$ a mixed order-nine functional has positive identity and a positive semidefinite low matrix in $(t,u_0)$. It uses **only** levels zero and one for $\sigma$. The latter coefficient is $B_{1,1}=2(y-x)^2/x$, regular also at $x=1/2$. For the odd sector $H_o=2$ suffices. Every omitted $\sigma$ term has $E\ge 5/2$ and every other odd primary has dimension at least two. Thus there is no division by a null-state denominator, and no need to extrapolate the result for $x>1/2$ by continuity.

**Computer-assisted (certified).** Each exclusion tile has positive identity and nonnegative remaining terms throughout its closed rectangle, subject to this endpoint convention. The function `cover` in `paving.py` cuts at all rational horizontal-coordinate endpoints and checks that the closed vertical intervals of rectangles spanning each strip cover its full height. The input is the previous rectangle, the cover consists of excluded tiles and the next rectangle.

|File|Exclusions|Remaining $x$|Remaining $y$|
|---|---:|---|---|
|Starting window| |$[.5,1.1]$|$[.5,3]$|
|`from_free.json`|3|$[.5005,1.1]$|$[.5,3]$|
|`outer.json`|61|$[.5095,.526]$|$[1.26,1.48]$|
|`frame1.json`|14|$[.516,.51825]$|$[1.37,1.415]$|
|`strips.json`|3|$[.5165,.518225]$|$[1.37,1.415]$|

**Computer-assisted (certified).** On this last rectangle `base_s.json` uses order 17 with even radial levels through 24 and `base_e.json` uses order 11 with both sectors through 16. The same low-term tests as above give
$$
1.05<t<1.064,\qquad 1.40<u_0<1.58.
$$
Integer functionals are in order $A,B,C,F$, and within each vector by increasing $m+n$ then increasing $n$ for $m\ge n$. A compact single vector stores only odd $m+n$, the other three vectors vanish. A row consists of the four rational box endpoints in the order $x_-,x_+,y_-,y_+$, its six parameters and its functional. The bounds themselves are fixed in the checker. See `verify.py` for the sequence of tests.

## Excluding dimension pairs with the mixed equations

**Proved.** The low polynomial can also exclude a whole tile with a known interval $[a,b]$ for $t$, $a>0$. With $v=u_0/t$, divide it by $t^2$. This gives
$$ X+I/t^2+Yv+Zv^2. $$
Its coefficients are affine in $1/t^2$ at fixed external dimensions. It suffices to test, at both $w=a,b$, positive definiteness of the matrix with diagonals $X+I/w^2,Z$ and off-diagonal $Y/2$. Positivity then holds for every real $v$, by convexity. In `targets.py` this is `discard`. The matrices must pass for every common control. Wherever the checker has lower and upper bounds for controls, it uses the lower bounds on both diagonals and the larger absolute value on the cross coefficient.

**Computer-assisted (certified).** Using $[a,b]=[1.05,1.064]$, `reduce3.json` gives 22 single exclusions plus seven mixed exclusions. The rational cover test gives the remaining rectangle
$$ [.5174,.518225]\times[1.3987,1.415]. $$
On the entire rectangle `r3opes.json` gives
$$ 1.0514<t<1.057,\qquad 1.49<u_0<1.545. $$
The signs follow in the order of the two $t$ bounds first and the two $u_0$ bounds second. A mixed $t$-lower row requires $I>0$ and the matrix test just described at $a$, implying positivity for all $0<t\le a$. A mixed $t$-upper row checks positive definiteness at $b$ and positive semidefiniteness at $1/t^2=0$. This covers $t\ge b$. The $t$ rows here can also be single-correlator rows.

**Computer-assisted (certified).** Further stages use the same argument. The counts here refer to whole rectangles with a single functional on each.

|Mixed and single exclusion file|Tiles|Remaining $x$|Remaining $y$|OPE file|$t$|$u_0$|
|---|---:|---|---|---|---|---|
|`reduce4.json`|44|$[.518,.518225]$|$[1.40945,1.4139]$|`op4.json`|$(1.0515,1.053)$|$(1.525,1.535)$|
|`reduce4b.json`|17|$[.51805,.518225]$|$[1.4105,1.41351]$|`op4b.json`|$(1.0515,1.0528)$|$(1.529,1.534)$|
|`reduce5.json`|28|$[.5181,.51819]$|$[1.41175,1.4133]$|`op5.json`|$(1.05165,1.0521)$|$(1.5305,1.5335)$|
|same rectangle|0|$[.5181,.51819]$|$[1.41175,1.4133]$|`op5C.json`|$(1.0517,1.05205)$|$(1.531,1.533)$|
|`reduce6.json`|29|$[.51812,.518175]$|$[1.4121,1.41308]$|`op6b.json`|$(1.05175,1.052)$|$(1.5315,1.533)$|
|`reduce7t.json`|38|$[.518135,.5181675]$|$[1.41237,1.41289]$|`ope7u.json`|$(1.05179,1.05192)$|$(1.532,1.53272)$|

**Computer-assisted (certified).** The four rows of `ope7u.json` are of order 35. The first is tested on exactly the displayed rectangle. The other three cover $[.518135,.51817]\times[1.41237,1.41289]$. With the resulting $t$ bounds, six additional tiles in `reduce7u.json` remove the right-hand strip, giving the certified rectangle
$$[.518135,.518165]\times[1.41237,1.41289].$$
This step uses the new $t$ interval only after both of its endpoints have been proved on the previous rectangle.

### Joint restrictions and edge tests

**Proved.** On a positive OPE rectangle $[a,b]\times[c,d]$, one can exclude a closed subrectangle directly. At each control take lower bounds on all four coefficients in
$$ I+X t^2+Y t u_0+Z u_0^2. $$
This is allowed even for $Y$ because $t u_0>0$. On a ray from the origin the expression is affine in the square of the distance. Its minimum on the intersection with a closed rectangle occurs on the boundary. Each edge requires strict positivity of a univariate quadratic $A s^2+B s+C$. Test both ends and, only if $A>0$ and $-B/(2A)$ is interior, test $4AC>B^2$. These operations are implemented in the `box` branch of `targets.low_signs` and checked against exact comparisons in `test_boxes.py`. In `Proof.refine` the two other coordinates and the opposite limit keep their previously proved values throughout each individual test. No improvements made within that call are used to justify each other.

**Proved.** Another consequence of crossing is a joint linear inequality involving dimensions and OPE coefficients. Fix a rational affine form
$$ q(v)=w\cdot v-b,\qquad v=(x,y,t,u_0). $$
After the state, continuum and stress tests, let $P$ be the lower polynomial just described, including its positive scale factor. At any possible CFT parameters in the box, $P\le0$. If every tensor Bernstein control of $P-\beta q$ is strictly positive for a single $\beta>0$, it follows that $q<0$. This argument applies separately to each desired direction $w$.

Use degrees $(m,m,2,2)$ on the four-dimensional box, where $m$ is the common external control degree of the low polynomial. The affine controls of $q$ are its values at the physical points corresponding to $(i/m,j/m,k/2,l/2)$ in unit coordinates. For $P$ the last two variables have ordinary quadratic Bernstein controls. In particular $t$ on $[a,b]$ has controls $a,(a+b)/2,b$ and $t^2$ has $a^2,ab,b^2$. The cross term uses the product of the two linear lists. This follows by expanding in the Bernstein basis. For each pair of controls $p,r$ of $P,q$, require $p>0$ if $r=0$, impose $\beta<p/r$ if $r>0$ and $\beta>p/r$ otherwise. Strict separation of the two rational endpoints, including zero among the lower limits, is sufficient. Independent common positive rescalings of the two polynomials leave existence of such a $\beta$ unchanged. The file `affine.py` makes these comparisons by integer cross multiplication. The script `test_affine.py` checks the construction against a separate calculation using fractions.

**Computer-assisted (certified).** On the last rectangle and the preceding OPE ranges from `ope7u.json`, in that order, the four rows of `planes7v.json` give
$$
 -5.32342<y-13x<-5.32321,\qquad
 1.47561<t+0.3y<1.47566 .
$$
They describe correlations that would be lost by giving four individual intervals alone. The original rectangle of each functional is used for the high sign tests. The preceding dimension and OPE intervals are used for the affine test.

**Computer-assisted (certified).** The two order-37 functionals in `lines8a.json` give $x>.518138$ and $y>1.41243$ by the same test with the two negative coordinate directions. Next, on $[.518135,.518165]\times[1.4128,1.41289]$ the row of `reduce8a.json` gives a strict positive edge test throughout the OPE box from `ope7u.json`. Together they leave
$$
 [.518138,.518165]\times[1.41243,1.4128].
$$
The four rows in `narrow8a.json` now apply the edge tests with the previous OPE box and, successively, one of the following four closed restrictions per row,
$$
 t\le1.0518,\quad t\ge1.0519,\quad u_0\le1.5321,\quad u_0\ge1.5327.
$$
They have orders 37, 37, 35 and 35. Thus throughout the resulting region
$$
 1.0518<t<1.0519,\qquad 1.5321<u_0<1.5327.
$$

**Computer-assisted (certified).** An additional joint restriction from the rectangle and OPE interval immediately preceding `lines8a.json` is
$$
 {u_0\over t}>1.45657.
$$
This uses the order-37 row in `angle8b.json` and the affine form $1.45657t-u_0$. The positivity of $t$ fixes the direction of the comparison. Separately, the row in `reduce8b.json` is tested with the new OPE ranges over the whole bottom strip up to and including $y=1.41247$. This leaves
$$
 [.518138,.518165]\times[1.41247,1.4128].
$$

### Retaining the stress-tensor magnitude

**Proved.** Here we use the stress tensor and gap in N1. In the spin-two continuum above the gap, and in the tails, we still require positivity for arbitrary couplings. For the isolated dimension-3 spin-two block let $c=c_T/c_B>0$ in the convention of [Chang et al., (2.4)–(2.6), (2.8)–(2.9), (2.13)](https://arxiv.org/pdf/2411.15300v2). For completeness, in Cartesian indices the tensor two-point function has the coefficient $c_T$ multiplying the inversion tensor acting on symmetric traceless two-tensors, with $c_B=3/(2(4\pi)^2)$. The flux of the dilatation generator gives the three-point coefficient of the unit tensor with two copies of a normalized scalar of dimension $\delta$ as
$$
 -{3\delta\over 2(4\pi)\sqrt{c_T}}
$$
in front of $n_i n_j-\delta_{ij}/3$ in the three-point frame. Indeed the radial contraction of this structure is $2/3$, the angular integral of one is $4\pi$, and the generator carries the minus sign in (2.4). The same three-point coefficient occurs in the scalar-pair expansion, by taking a scalar instead of the tensor to infinity in the unique three-point structure. Contracting two such tensors gives $\eta^2-1/3=(2/3)P_2(\eta)$. Thus the coefficient multiplying the normalized block with leading term $(4r)^3P_2$ in pair channels $i,j$ is exactly $\delta_i\delta_j/c$. A simultaneous change in sign of the two tensor couplings would have no effect.

**Proved.** Write $P=I+Xt^2+Ytu_0+Zu_0^2$ as above and let $W$ include $(4r_*)^3$ and the contraction of the finite stress block against $(x,y)$ on both sides. Instead of requiring $W\ge0$, the low expression that must be nonpositive is now
$$
 c P+ W .
$$
This follows by multiplying the functional sum by $c>0$ and using nonnegativity of all remaining terms. To exclude $0<c\le a$ require $W>0$ and $aP+W>0$ at every point of the OPE box. To exclude $c\ge b$ require $P>0$ and $bP+W>0$ there. For a known $a<c<b$ it suffices to check both endpoint values $aP+W,bP+W$ on an unwanted subrectangle of the OPE box. In each case the implication is by affine dependence on $c$ and the edge tests already proved.

**Computer-assisted (certified).** These tests are `clo`, `cup` and `cbox` in `stress.py`. In the Ward branch of `known.low_values`, first multiply the contracted jet numerator in $\mathbb Z[\sqrt 2]$ by $(4r_*)^3=6336-4480\sqrt 2$. Multiply by the two scalar denominator polynomials and take the same reduced control transform as for $I$. Include the common integer scale from the exponential enclosure and divide out the positive stress denominator $S\prod_f(6+f)$, rounding the lower bound down and the upper up. This puts $W$ in exactly the scale of $P$. The sign-only branch needs no relative scale. `test_stress.py` checks the Ward and identity scales by rational comparison with direct jets. It also checks the free scalar at $x=1/2$. In its four-point function the coefficient of $r^3P_2$ is $64/3$. The normalized dimension-one scalar contributes $8\cdot 2/3$, leaving $16=4^3x^2$ for the stress tensor.

**Computer-assisted (certified).** The two order-35 rows of `ward8b.json` give
$$
 .94651<c_T/c_B<.94656.
$$
They cover the dimension rectangle starting at $y=1.41243$ and use exactly the OPE ranges from `narrow8a.json`. Since the two Ward sign tests are uniform, they can be applied on the current smaller rectangle. No constraint on the magnitude of the stress coefficient was used to derive these ranges.

**Computer-assisted (certified).** On the preceding dimension and OPE rectangles the two order-39 functionals in `lines9a.json` give $x>.518141$ and $y>1.412515$ by the affine test. With the same OPE rectangle seven further exclusions in `right8b.json` cover the strip $.518162\le x\le .518165$ at all remaining $y$. In particular we have
$$
 [.518141,.518162]\times[1.412515,1.4128]
$$
as an enclosing rectangle.

**Computer-assisted (certified).** Use the OPE ranges of `narrow8a.json` and the three order-39 rows in `narrow9a.json` to exclude the strips $t\ge1.05189$, $u_0\le1.53217$ and $u_0\ge1.53265$. This gives
$$
  1.0518<t<1.05189,\qquad 1.53217<u_0<1.53265.
$$
All three tests use only the direction of the stress-tensor coupling. The preceding bound on $c_T/c_B$ is an independent consequence.

**Computer-assisted (certified).** On these ranges the two order-39 affine tests in `lines9b.json` give $x>.518143$ and $y<1.41276$. The resulting dimension rectangle is $[.518143,.518162]\times[1.412515,1.41276]$.

**Computer-assisted (certified).** On this domain the two order-41 rows of `narrow10a.json` exclude $1.051885\le t\le1.05189$ and $1.53217\le u_0\le1.53223$ by the same edge tests. This gives $1.0518<t<1.051885$ and $1.53223<u_0<1.53265$.

**Computer-assisted (certified).** The order-41 affine test in `lines10a.json` gives $y>1.41255$, reducing the dimension enclosure to
$$[.518143,.518162]\times[1.41255,1.41276].$$

**Computer-assisted (certified).** The three order-41 edge tests in `narrow10b.json` give $t<1.051884$ and $1.532245<u_0<1.53263$.

**Computer-assisted (certified).** The order-41 lower $t$ functional in `narrow10c.json` excludes $1.0518\le t\le1.051811$. It uses the new OPE bounds and the dimension box of `lines10a.json`.

**Computer-assisted (certified).** On the same dimension rectangle, apply the order-43 edge functional in `narrow11a.json` to $1.532245\le u_0\le1.532257$ throughout $1.051811\le t\le1.051884$. This gives the strict inequality $u_0>1.532257$.

**Computer-assisted (certified).** The two order-43 rows in `narrow11b.json` then exclude $t\ge1.05188$ and $u_0\ge1.532613$ by the same tests on the respective edges.

**Computer-assisted (certified).** On the same dimension rectangle the order-43 functional in `narrow11c.json` excludes $1.051811\le t\le1.0518148$. The search produced this vector by adding a multiple of the earlier lower-bound vector, extended by zeros. As with all the other rows, the proof checks all its signs again from the resulting integers.

**Computer-assisted (certified).** With the preceding OPE rectangle, `right11.json` covers $x\ge.5181591$ up to the old right edge. There are four rows, of orders 41, 41, 43, 41, with successive $y$ endpoints $1.41255,1.41262,1.41269,1.412725,1.41276$. This gives
$$[.518143,.5181591]\times[1.41255,1.41276].$$

**Computer-assisted (certified).** The order-43 affine test in `left11.json` gives $x>.518144$. Here the candidate from the numerical search failed the Ward sign test. Adding a small rational multiple of the order-35 lower central charge functional gave a new candidate. The exact proof needs only the final integer vector and uses the Ward direction alone.

**Computer-assisted (certified).** With this smaller rectangle the order-43 signed dimension test in `bottom11.json` gives $y>1.412564$. Thus the remaining rectangle is $[.518144,.5181591]\times[1.412564,1.41276]$.

**Computer-assisted (certified).** A further affine test `floor11.json`, again of order 43, excludes $y\le1.41257$ on the remaining rectangle. It likewise uses a corrected integer vector and the Ward direction. This leaves $[.518144,.5181591]\times[1.41257,1.41276]$.

**Computer-assisted (certified).** On this last dimension rectangle, the order-47 edge test in `narrow12a.json` gives $t>1.05182199$ using the preceding OPE intervals.

**Computer-assisted (certified).** At the same order the edge functional in `narrow12b.json` rules out $t\ge1.05187502$ in the remaining OPE box.

**Computer-assisted (certified).** The order-47 edge test in `narrow12c.json` further excludes $u_0\le1.53228886$ on the preceding bounds for $x,y,t,u_0$.

## Independent proof without the spin-two gap

**Proved.** For this result, use $[.5,.58]$ as the initial $x$ interval. Keep the scalar relevance assumptions. Remove the stress-tensor gap. In fact, the argument needs no stress-tensor input in this part. Put **every** even spin-two exchange in the continuum starting at 3 with any coupling vector. The case $D=3$ itself is included in the even block test. No coarse zero-threshold substitution is used here. Any additional positivity test on the Ward vector is then redundant. A passing test on a smaller subset of vectors cannot weaken the separate requirement of matrix positivity over the whole continuum.

**Computer-assisted (certified).** The independent `no_gap` proof in `verify.py` sets the spin-two continuum threshold in `continuum.py` to 3 throughout. The 146 rectangles in `expandng.json` first exclude the upper strip down to $x=.5405$. After the three `from_free.json` tiles, starting from $[.5005,.5405]\times[.5,3]$, `ngframe.json` has 151 exclusion rows covering everything outside
$$[.517,.520]\times[1.39,1.427].$$
For mixed exclusions in this frame the identity must be strictly positive, and the matrix with diagonals $X,Z$ and cross term $Y$ must be positive semidefinite. Thus no OPE bound is needed as input. For the existence and endpoint arguments use the single-correlator top and bottom tiles as before. Thereafter `ngopes.json` gives $1.047<t<1.07$ and $1.45<u_0<1.58$.

**Computer-assisted (certified).** A further 43 rectangles in `ngreduce.json` use the preceding $t$ interval and give
$$[.5178,.5188]\times[1.409,1.418].$$
The four certificates in `ngope4.json` give $1.0505<t<1.055$ and $1.52<u_0<1.545$ on that rectangle.

**Computer-assisted (certified).** With that $t$ interval `ngreduce5.json` has 34 further rows, yielding
$$[.518,.5185]\times[1.4106,1.41608].$$
The independent OPE rows in `ngope5.json` give $1.0508<t<1.053$ and $1.527<u_0<1.538$.

**Computer-assisted (certified).** The next 32 tiles in `ngreduce6.json`, using the preceding $t$ interval, leave
$$[.51807,.518325]\times[1.4113,1.41418].$$
On this whole region `ngope6.json` yields $1.0515<t<1.0523$ and $1.5305<u_0<1.534$.

**Computer-assisted (certified).** The 47 exclusions in `ngreduce7.json` now give
$$[.518102,.5182]\times[1.41175,1.41348].$$
The four functionals of order 33 in `ngope7v.json` then give $1.05165<t<1.052$ and $1.53175<u_0<1.533$ throughout this smaller region.

**Computer-assisted (certified).** Using the four order-35 rows in `ngnarrow8a.json` with the preceding OPE box, the edge tests exclude the closed unwanted subrectangles and give
$$
 1.05172<t<1.05197,\qquad 1.53186<u_0<1.53293.
$$
No stress-tensor magnitude is needed.

**Computer-assisted (certified).** On this dimension and OPE box, the four affine tests in `nglines9a.json` give the new dimension enclosure
$$
 [.518115,.51819]\times[1.41218,1.41328].
$$
Each test uses one order-37 functional with one signed coordinate direction. The next four order-37 rows in `ngnarrow9a.json` refine the OPE bounds by the same edge test, giving
$$
 1.05175<t<1.05194,\qquad 1.53197<u_0<1.53285.
$$

**Computer-assisted (certified).** The four order-39 edge tests in `ngnarrow9b.json` then give $1.05178<t<1.05193$ and $1.53204<u_0<1.53281$.

**Computer-assisted (certified).** At this stage the four affine tests in `nglines10a.json`, each of order 39, reduce the dimension box further to
$$[.518121,.51818]\times[1.41222,1.41317].$$

**Computer-assisted (certified).** The four order-43 tests in `ngnarrow11a.json` apply to this rectangle with the preceding OPE bounds. They give
$$1.051795<t<1.05191,\qquad 1.53214<u_0<1.532727.$$

**Computer-assisted (certified).** On this OPE box the four order-43 signed dimension tests in `nglines11a.json` give
$$[.518127,.518172]\times[1.41232,1.41305].$$

**Computer-assisted (certified).** At order 47 the edge functional in `ngnarrow12a.json` excludes $t\ge1.05189904$ inside the preceding OPE box.

**Computer-assisted (certified).** A further order-47 test in `ngnarrow12b.json` now excludes $u_0\ge 1.53267021$ within that OPE box.

**Computer-assisted (certified).** At this point the order-47 test in `ngnarrow12c.json` excludes $u_0\le 1.53219689$ in the remaining OPE box.

### A gap in just one OPE

**Proved from the two certified covers.** The conclusions of the no-gap calculation also hold for $1/2\le x\le 1.1$ if no spin-two primary of dimension in the **open** interval $(3,11/2)$ occurs in $\sigma\times\sigma$. There is no condition on spin-two operators coupling only to $\epsilon\times\epsilon$. Even at 3, arbitrary multiplicity and coupling vectors are allowed. For $x\le .58$ this follows from the no-gap calculation as written. For $x\in[.58,1.1]$ the single-correlator tests in `outer.json` already exclude the entire height $1/2\le y\le3$. The subroutine `one_channel_transition` checks this additional cover directly. These rows test the finite block at $(D,\ell)=(3,2)$ for a nonnegative sign, so any sum of squared amplitudes at that point is allowed. If a relevant even scalar does not appear, use the same top edge at $y=3$ as in the existence argument. This gives a useful variant of the hypotheses if the gap is only known in the external $\sigma$ correlator.

**Proved from the certified covers.** For the same window $[1/2,1.1]$, even the open gap $(3,5)$ in $\sigma\times\sigma$ alone suffices for the no-stress conclusions. Run the default proof, [five.py](five.py) and [five_high.py](five_high.py), using only the initial localization in `five.py`. For $x\in[.58,1]$ this localization excludes the entire height since its retained rectangle has $x\le .526$. The 12 additional tests in `five_high.py` exclude $[1,1.1]$ for every $y$ and also in the absence of an appearing scalar. Below $.58$ use the no-stress proof as before. Both supplementary covers are purely single-correlator and test the isolated spin-two block at dimension three with arbitrary squared amplitude. See [FOURIER.md](FOURIER.md).

### Why the window in the stress-free calculation matters

**Refuted for the relaxation.** One cannot simply replace $0.58$ by $1.1$ in the conclusion based only on unitary scalar crossing, the two scalar counts and no stress-tensor input. The following analytic example solves that relaxed mixed system. It is not a counterexample under N1, or a claim about local CFTs required to have a stress tensor.

**Proved.** Take the three-dimensional generalized free scalar $\phi$ of dimension one. Here are direct details of the construction at separated points. Give $\phi$ the covariance $|X-Y|^{-2}$ and define products by Wick pairing, forbidding contractions within each normal-ordered insertion. Conformal covariance follows from the two-point transformation law and crossing follows from symmetry of the pairings. For radial reflection of two one-particle insertions with radii $r,s<1$ and unit directions $n,m$, the Gram kernel is
$$
 \frac{1}{1-2rs\,n\cdot m+r^2s^2}
     =\sum_{k=0}^\infty (rs)^k U_k(n\cdot m).
$$
It is positive definite in the sense of nonnegative Gram matrices. To see this, put $A(n)=i(n_1\sigma_1+n_2\sigma_2+n_3\sigma_3)$ using the Pauli matrices. The unitary $A(n)^*A(m)$ has determinant one and trace $2n\cdot m$, hence eigenvalues $e^{\pm i\theta}$ with $\cos\theta=n\cdot m$. The trace of its action on the $k$th symmetric power is $\sum_{j=0}^k e^{i(k-2j)\theta}=U_k(\cos\theta)$. This is the Hilbert-Schmidt inner product of the two matrices acting on that symmetric power. Tensor products and symmetrization give the Wick state spaces, with the same positivity, including all mutual cross products of amplitudes.

The one-particle levels have dimensions $1+k$, each of finite multiplicity. The $k$th term is homogeneous polynomial of degree $k$ in the position vector on either side, and so is generated by derivatives. Wick products add dimensions. The radial series and each fixed finite product of them converge inside the separating sphere, since $|U_k|\le k+1$. Expanding the uncontracted fields of a pair in this series gives the state expansion of its OPE. At each energy one may decompose into translation descendants from lower energies and their orthogonal complement, which is annihilated by special conformal generators by radial adjointness. Thus these are positive conformal families, with the usual mixed signs.

Use the symmetry $\phi\mapsto-\phi$. Below dimension three the nonidentity scalars are just $\sigma=\phi$ and $\epsilon={:}\phi^2{:}/\sqrt2$, with $x=1$, $y=2$. The extra one-particle states at dimension two are a vector. In particular the cubic is at the excluded relevance endpoint of three. There is no even spin-two state of dimension three, since in the two-particle space dimension three allows only one derivative. Wick counting gives $t=2/\sqrt2=\sqrt2$ and $u_0=8/(\sqrt2)^3=2\sqrt2$. Both exceed even the upper endpoints of the short proof. This also illustrates why imposing the upper starting dimension or a spin-two hypothesis changes the mathematical question.

**Computer-assisted (certified) checks.** The supplementary script `test_window.py` checks the Gram expansion through degree 20 in Legendre polynomials, all five Wick orderings at four exact collinear configurations, and the two squared OPE coefficients. The proof above applies to all configurations and energies.

## Final use of the low polynomials together

**Proved.** Each branch has a last step which can use several of its verified functionals at once. In the stress-tensor branch it uses the certified bounds on $c$. Let $v=(x,y,t,u_0,h_c)$ with $h_c=1/c$. On the other branch omit the last entry. The domain given in the data file is a common closed box, containing the bounds already proved in that branch, on which the calculation below is made. In the data the last pair of limits, when present, is still for $c$. The checker inverts and reverses this pair for $h_c$.

**Proved.** The rows used are identified by the stem of a certificate filename followed by an underscore and its row key. Each must already be in the same branch, with a dimension rectangle containing the dimension part of this common box. For each such row $r$ we have proved the required continuum and state inequalities. Independently of which low sign the row proved earlier, we have the necessary inequality
$$
 I_r+X_r t^2+Y_r t u_0+Z_r u_0^2+W_r h_c\le 0.
$$
Here $W_r$ uses the same Ward normalization as in the stress-tensor test. In the branch without this hypothesis there is no $W_r h_c$ term, since all spin-two exchanges were included in the continuum. Importantly, these inequalities are imposed at the **same** $(x,y,t,u_0)$ and, when applicable, at the same inverse central charge.

**Proved.** Compute new lower controls on the common dimension rectangle by `known.low_values` with degree 9. Within a row the common cleared denominator is positive everywhere on the rectangle. Different rows can have different positive factors since their inequalities hold separately. The direction of each inequality permits using lower controls for all terms, because $t,u_0,h_c$ are positive. In the two OPE variables use degrees 2 and 2, with exactly the square and product controls of the affine test. In the inverse charge variable use degree 1 if present. This gives a lower polynomial in a common tensor Bernstein basis with 900 or 1800 controls. The errors of the degree reduction, square-root and exponential enclosures have already been included. Clear the remaining positive denominators separately in each row. If $p_{r,j}$ are its resulting integer controls, put
$$
 M_r=\max(1,\max_j |p_{r,j}|),\qquad
 G_{r,j}=\left\lfloor 10^{20}p_{r,j}/M_r\right\rfloor.
$$
The polynomial with these last controls divided by $10^{20}$ is still nonpositive at a possible CFT. This follows by positive scaling and nonnegativity of every tensor basis function. There is no assertion that every control is nonpositive.

**Proved.** For a requested bound $d\cdot v<b$ choose the nonnegative integers $m_r$ in the file. At every control index $j$ check strictly
$$
 b-d\cdot v_j+\sum_r {m_r G_{r,j}\over 10^{22}10^{20}}>0.
$$
Here $v_j$ are the ordinary affine controls, at the fractional coordinates given by indices divided by degrees. The basis functions sum to one, so the corresponding polynomial is positive throughout the box. At a CFT the sum of the last terms is nonpositive, proving $b-d\cdot v>0$. For an upper limit take $d$ to be the positive coordinate vector, for a lower limit the negative one, with the signed bound in each case. A lower bound on $c$ becomes an upper bound on $h_c$ and conversely. None of the new limits uses another new limit.

**Computer-assisted (certified).** The implementation is [envelope.py](envelope.py). In [chart12.json](chart12.json) and [ngchart12.json](ngchart12.json), keys of `weights` enumerate the limits starting at zero in the order $x_{\min},x_{\max},y_{\min},y_{\max},t_{\min},t_{\max},u_{0,\min},u_{0,\max}$, then the lower and upper limits of $c$ if used. A missing key retains the preceding limit. [project_only.py](project_only.py) recomputes these last inequalities conditional on the preceding signs. The default replay includes all these checks and the prerequisites. [test_envelope.py](test_envelope.py) compares against a separate rational construction, checks values at rational arguments and tests failures including equality at a purported strict endpoint.

**Heuristic.** To find the multipliers I solved a small linear program in floating point with one inequality for each control and rounded the multipliers. Only the displayed integer test entered the proof.

**Computer-assisted (certified).** With the stress tensor and gap, the 5 strict bounds in `chart12.json` use 10 rows, giving the final results including any limits retained from the preceding steps
$$
 [0.518144,0.5181591] \times [1.41257,1.4127355],\qquad
 1.05182199<t<1.051875,\qquad 1.53228886<u_0<1.5326117.
$$
The same procedure gives $0.9465178<c_T/c_B<0.9465509$.


**Computer-assisted (certified).** The additional pairs of inequalities below come from the same calculation. In the file each entry of `bands` gives a direction, then a lower and upper limit. The corresponding two `band_weights` entries are for the lower and upper comparisons in that order. This allows conditional bounds at specific dimensions, for instance by subtracting $0.3y$ from the first pair of limits.

$$
 1.4756322<t+0.3y<1.4756569.
$$
$$
 -5.3234109<y-13x<-5.3232641.
$$
$$
 6.7914118<5t+u_0<6.7919847.
$$
$$
 1.6348694<t+0.43x+0.255y<1.6348925.
$$
$$
 2.2954034<t+2.4x<2.2954272.
$$

**Proved from the certified inequalities.** For instance if $x\le .51815$ then $t>1.0518434$, while if $x\ge .51815$ then $t<1.0518672$. These are implications from the last band. No choice of side is assumed.

**Numerical comparison.** [compare_joint.py](compare_joint.py) checks the product of the five intervals obtained by taking the numerical values and quoted uncertainties for $x,y,t,u_0,c$ in [Chang et al., Table 1](https://arxiv.org/pdf/2411.15300v2). It fits strictly inside the respective coordinate bounds in both branches where applicable and satisfies all the displayed bands. The corner check suffices because the coordinates are affine, using the reciprocal coordinate for $c$. This is a comparison of ranges, with no statistical interpretation of the product. See [compare_joint.log](compare_joint.log).

**Computer-assisted (certified).** Without stress-tensor input, the 7 strict bounds in `ngchart12.json` use 9 rows, giving the final results including any limits retained from the preceding steps
$$
 [0.51813092,0.51817193] \times [1.4123796,1.413017],\qquad
 1.0517952<t<1.05189903,\qquad 1.5321969<u_0<1.53267021.
$$

### Polar projection

**Computer-assisted (certified).** For the first branch the same inequalities imply $1.4567214457<u_0/t<1.4571017096$ and $1.8585600345<\sqrt{t^2+u_0^2}<1.8588527024$. These use eight additional tests across the two branches, four per branch. The new objective polynomials are $u_0-bt$ and $t^2+u_0^2-b$ with appropriate signs. They reuse the same low grids and spectral assumptions. [POLAR.md](POLAR.md) explains the arithmetic, gives the results for both branches and compares with the numerical ratio in [Kos et al., (3.3)](https://arxiv.org/pdf/1603.04436v1). Use `python3 -B -S polar.py --workers 8` to check the main proof and this extension together.

## Faster outward rounding in the checker

**Proved.** Two reductions in polynomial degree can speed up the interval tests. Neither requires any data from the numerical search. The common primitive is `local_controls` in `paired.py`. For $x\in[a,b]$, $0\le a\le b$, let $x=c+rw$, $c=(a+b)/2$, $r=(b-a)/2$ and $w\in[-1,1]$. Retain degrees through $d$ in
$$ (c+rw)^i=\sum_{j=0}^i\binom ij c^{i-j}r^j w^j. $$
The sum of all higher coefficients bounds the absolute error. Convert the retained part to Bernstein controls on $[-1,1]$. With a common positive integer scale $T$ this produces a matrix $M$ and radii $R$ such that
$$ |T x^i-\sum_k b_k(w)M_{ki}|\le R_i $$
for the degree-$d$ Bernstein basis $b_k$ on that interval.

**Computer-assisted (certified).** For mixed primary ranges, apply this with degree four or higher in $h$. The leg coefficient matrix $G$ includes both odd-channel functionals applied to their respective jets. Use controls $MG$ and componentwise errors $R|G|$. For a jet column $A+B\sqrt 2$ the scaled approximation $A\cdot\mathrm{UNIT}+B\cdot\mathrm{SQ}$ has error at most $|B|$, where $\mathrm{UNIT}=2^{320}$ and $\mathrm{SQ}=\lfloor2^{320}\sqrt2\rfloor$. The code in `compact.py` further reduces the integer sizes, with the following error bound. In the mixed spinning tests it keeps 126 bits in the leading entries of each jet column and in the largest leg controls, or 202 bits at $(L,\ell)=(47,36)$ because of cancellation. The bounds below hold for either choice.

**Proved.** Let $J$ denote the exact jet column scaled by $\mathrm{UNIT}$ and $v$ a row of leg coefficients, with the corresponding common scale. Round the approximate jet down to $2^k Z$ for some nonnegative integer $k$ chosen per column. Then
$$\|J-2^k Z\|_\infty\le e=\|B\|_\infty+2^k-1.$$
This follows from the integer remainder before dividing by $2^k$. For the legs, write $V=MG$ and $E=R|G|$. Round $V$ down to $2^q B'$ with the same $q$ for all controls. The radius
$$D_i=\left\lceil (E_i+2^q-1)/2^q\right\rceil$$
bounds the combined remainder in units of $2^q$. Thus, for each control row $b$ of $B'$, the lower bound on the contraction, after subtracting uniform errors, is
$$ 2^{q+k}(b\cdot Z-D\cdot |Z|)-e\,2^q(\max_{b'}\|b'\|_1+\|D\|_1). $$
Indeed the leg vector is a convex combination of the rows $2^q b$ plus an error bounded by $2^q D$. Contract first with $2^k Z$ and then bound its replacement by $J$ using the triangle inequality. This gives lower coefficients for each monomial in $D$ and $z=(y-x)^2$, safe because both are nonnegative. Apply the same reduction, now to $z$ at degree three or higher, subtracting the remainder radius times the absolute coefficient. The full degree of the cleared polynomial in $D$ is kept.

**Computer-assisted (certified).** For isolated scalars, `local.py` uses degree nine or sixteen in each external dimension for the higher-order mixed tests. If a known one-variable factor $f$ multiplies the input, convolve each row of $M$ with its coefficients and the error row with their absolute values to get controls and radii for $x^i f(x)$. Round the controls down to scale $2^{320}$, rounding the radii up and adding one unit. Let $X,R_x$ and $Y,R_y$ be the resulting control matrices and error rows. For the real bivariate coefficient matrix let $C$ be its approximation at scale $2^{320}$ obtained with $\mathrm{SQ}$, $E$ the entrywise error bound. Use
$$ C_x=XC,\qquad E_x=|X|E+\mathbf1 R_x(|C|+E). $$
This is the triangle inequality for the product of uncertain factors, where $\mathbf1$ repeats the bound on every row. Repeat along the other axis to obtain controls $C_xY^T$ within radii $E_x|Y|^T+(|C_x|+E_x)R_y^T\mathbf1^T$. Thus all terms have the same scale $2^{960}$ before the common exponential multiplier is accounted for. As before each endpoint polynomial for the exponential is tested. Since the identity occurs additively with positive multiplier, only its lower controls are needed. For the ordinary OPE and exclusion tests a full-degree fallback is available. Affine and Ward tests must pass at one of the reduced degrees.

**Proved.** For order $L\ge17$ in the reduced isolated-term tests, `oddscalar.py` replaces the $\sigma$ term in $X$ by a lower polynomial. The multiplier of $X$ in the low sum is always $t^2\ge0$. Lowering $X$ preserves the sufficiency of all tests, including positive definiteness and testing both ends of an interval in $t$. It has no effect on the slope in $u_0$. The stored ordinary and alternating jets are multiplied by the leg matrices of $C'$ and $F$, respectively. These are exactly half the sum and half the difference of the leg matrices for even and odd $J$. Use the contraction bound above, with zero leg error before rounding, **on the monomial coefficients**. Round down again when undoing the scale $\mathrm{UNIT}$. This is safe since all remaining monomials $h^i D^j z^q$ are nonnegative. The implementation then substitutes $D=x$, $z=(y-x)^2$ in this new polynomial and encloses its product with the positive exponential just as before. `test_oddscalar.py` checks these lower bounds by direct exact contraction.

**Proved.** The optional use of packed rows within the code is exact. To multiply two integer matrices let $a$ be the maximum absolute row sum of the first matrix and $b$ the largest absolute entry of the second. Choose a radix $R$ which is a power of 256 with $R/2>\max(ab,b)$. Encode each row of the second matrix as an integer in base $R$ after adding $b$ to each entry. Multiply these integers by the entries of a row of the first matrix and sum. If that row sums to $s$, add the integer $(R/2-bs)\sum_{j=0}^{n-1}R^j$ where $n$ is the output width. The result, by distributivity, has digits equal to the desired entries plus $R/2$, all in $[0,R-1]$. Decoding with integer byte operations therefore recovers the exact dot products.


### Correlations of external dimensions

**Proved.** For the single-state and equal-pair primary tests at high order, `smalllegs.py` uses the same enclosure as above with degree five in each leg variable separately. It restores a common positive scale by taking the least common multiple of the three transform denominators. The routine `both_bounds` adds and subtracts the contraction radius, giving paired lower and upper controls. Since the remaining monomials are $E^aJ^b$ or $D^a$ with nonnegative arguments, all subsequent substitutions and subdivisions used here have nonnegative entries. This keeps each pair an enclosure of the respective Bernstein control. In the unreduced version a pair is instead obtained by using the two bracketing dyadics for $\sqrt{2}$.

**Proved.** Independent hulls can test combinations of endpoints that do not actually occur together. On failure, `joint.py` uses the following stronger tests. Write $i,j\in[0,1]$ for the normalized coordinates of $x,y$ with interval widths $p,q$. For $p+q>0$ the normalized coordinate of $h=(x+y)/2$ is $H=(pi+qj)/(p+q)$. For univariate Bernstein controls $v_0,\ldots,v_m$ let $l(t)$ be the line between $v_0$ and $v_m$. Its degree-$m$ controls are $l(k/m)$. Consequently
$$
 l(t)+\min_k (v_k-l(k/m))
 \ \le\ \sum_k v_k b_k(t)
 \ \le\ l(t)+\max_k (v_k-l(k/m)).
$$
Here $b_k$ is the normalized Bernstein basis. Use the lower line on the lower controls of each diagonal at $i,j$ and both enclosing lines on the cross term at $H$. Each of the two resulting matrices is affine in $(i,j)$, so it suffices to check its four corner values by convexity. The actual matrix lies between the two cross coefficients with no smaller diagonal terms. Hence it is positive semidefinite too. The implementation clears the factor $m$ and checks the larger absolute cross coefficient.

**Proved.** In the mixed-primary test write $l=y_--x_+$, $u=y_+-x_-$ and $G=(p(1-i)+qj)/(p+q)$. Thus $y-x=l+(u-l)G$. The normalized coordinate $Z$ of $z=(y-x)^2$ satisfies
$$
 0\le G-Z=G(1-G)\frac{u-l}{u+l}\le\gamma=\frac{p+q}{4(u+l)}.
$$
Take a rectangular array of lower controls $v_{kt}$ of degrees $m,n$ in $H,Z$ after a control in $D$ has been selected. Put $a=v_{m0}-v_{00}$, $b=v_{0n}-v_{00}$. A lower bound for the value on the entire box is
$$
 \min_{k,t}\left(v_{kt}-ak/m-bt/n\right)
 +\min_{i,j\in\{0,1\}}(aH+bG)-\gamma\max(0,b).
$$
The first term bounds the Bernstein polynomial after subtracting the linear part. The second and third bound the linear part itself. The checker accepts this test only if the bound is nonnegative. If both external widths vanish one can choose the weights $(1,0)$ for the normalized coordinates, since all the represented variables are constant. These tests, including their use on enclosures, are exercised separately in `test_joint.py` and `test_legs.py`.

### Direct moments for finite sums and individual states

**Proved.** The following gives the second, faster transform in `separable.py`. The direct substitution in `radial.direct_jets` and this transform use exactly the same $B_{n,j}$. The latter integrates powers of the angular Fourier index against a **finite** spin distribution before taking the two Taylor series. It is used starting at order 11 for mixed sums and order 17 for equal-pair sums. For equal pairs take only one parity, and only the zeroth power of the squared dimension difference.

Write $L$ for the functional order, $K$ for the last level and $J=\ell+K$. Define $G$ triangular, with a common positive denominator $e$ cleared, by
$$
 G_{mi}=e [a^m]\frac{1}{i!}
  \left(\frac{1}{\sqrt2}\log\frac{\rho((1+a)/2)}{r_*}\right)^i.
$$
The logarithmic derivative above gives `triangular` by differentiating the powers. Let $U_{nj}$ be the integer polynomial $C\prod_f(2D+f)B_{n,j}$ returned by `levels`, with $z$ now denoting the squared external difference. For $k$ even let $M_k(j)$ be $4^J$ times the corresponding Fourier moment of $P_j$ from the preceding formula, an integer. In each parity of state spin separately form, for $a+k\le L$,
$$
 R_{ak}= (\sqrt2)^{a\bmod 2}\sum_{n,j} U_{nj} r_*^n M_k(j)(D+n)^a .
$$
For $d=i+j$, $s=\lceil L/2\rceil$ the next array is
$$
 H_{ij}=2^{s-\lceil d/2\rceil}
 \sum_{k\text{ even},\ k\le d}
 ([X^k]\,(1+X)^i(1-X)^j) R_{d-k,k}.
$$
Indeed the powers on the two analytic radial arguments are $(D+n+\omega)/2$ and $(D+n-\omega)/2$, with $\omega$ the Fourier index. Odd powers of $\omega$ integrate to zero. After inserting the two logarithms the leftover factor is $(\sqrt2/2)^d$, represented exactly by the displayed powers of two and $\sqrt2$. The result is $G H G^t$ with only $m+n\le L$ needed. Adding or subtracting the two spin parities gives the ordinary or alternating jets. Their scale is $C e^2 4^J 2^s$ times the denominator product.

**Proved.** This calculation uses integer polynomial evaluation for speed. Put $P=L+1+\#\{f\}$ counting multiplicity. The input numerator polynomials have $D$-degree at most $P-L-1$ and the output has $D$-degree less than $P$. Degrees in $z$ are at most $K$. Evaluating at $D=B,\ z=B^P$ for a sufficiently large radix $B$ packs all coefficients into a single integer for each rational component. Each input coefficient is encoded with an offset of $B/2$ and the evaluation of the offset polynomial subtracted. Because all operations on these polynomials are additions, integer scalings and multiplications by $D+n$, the resulting integers are evaluations of the exact final polynomials.

Let $t_*$ be the sum of the absolute values of **all** coefficients of all $U_{nj}$, $A$ the maximum absolute row sum of $G$, and $N=\max(J,K+1)$. A common bound on the absolute values of input and output digits, before the offset, is
$$ t_*\,2\cdot6^K 4^J N^L 2^{s+L} A^2 . $$
Each rational component of $r_*^n$ is bounded by $6^n$ by taking the two real conjugates. The extra $\sqrt2$ can cost at most a factor two. The moment is bounded by $4^J j^k$ with $0^0=1$. The absolute coefficient sum of $(D+n)^a$ is $(1+n)^a$. The binomial-product coefficient sum in absolute value is at most $2^d$, and the two triangular transforms cost at most $A^2$. The two parities partition the original terms summed in $t_*$. The code takes a power of 256 with $B/2$ strictly larger than this bound. Adding $B/2$ at every output position gives ordinary nonnegative digits less than $B$, which are decoded by byte operations. Intermediate carries do not matter because only final values are decoded.

**Computer-assisted (certified).** `test_separable.py` compares both implementations by cross multiplication, including the different positive common denominators. This serves as a separate consistency test. In the faster odd-block check one last size reduction is possible. Since $D\ge0$, replacing every coefficient $c$ at all external controls by $\lfloor c/2^q\rfloor$ for a single $q\ge0$ gives a lower polynomial after division by the positive common factor $2^q$. This step precedes the Bernstein transformation in $D$.

**Proved.** The same transform computes the universal angular table for state tests when $L\ge17$. In `angfast.py`, let $m_k(J)$ denote the normalized angular moment of order $k$, obtained by the exact interpolation above, and $h$ the common denominator of all its coefficients. Use $h E^a m_k(J)$ as the integer input to `change` in place of $R_{ak}$. The extra $\sqrt 2$ for odd $a$ is implicit, as in `radial.angular`. A common multiplier for the output is $h e^2 2^s$. The exponent of $E$ and the power of $J$ are both at most $L$, also in total degree. Pack at $E=B,J=B^{L+1}$ and bound each digit in absolute value by the maximum absolute input coefficient times $A^2 2^{s+L}$, by the same argument. Divide by a common integer gcd only at the end.

**Computer-assisted (certified) checks.** The tests in `test_angfast.py` compare all state coefficients to those from the rational implementation for small and selected larger orders. The additional `test_even_jets.py` uses the two finite transforms on even exchanges. Besides [the default cases](test_even_jets.log), I compared all 786,000 integer entries for $L=47$, $K=52$ at spins $0,2,16,20,24,48$. See [the high-order log](test_even_jets47.log). I also compared 1,248,000 entries for a mixed exchange at spin 48 and cut 7 in both orderings. See [test_separable47.log](test_separable47.log). With a deterministic test functional, [test_oddscalar.py](test_oddscalar.py) checked the isolated $\sigma$ lower approximation against both full jets at order 47 and cut 52, on [320,544 monomial coefficients](test_oddscalar47.log). The additional invocations for these checks are

~~~sh
python3 -B -S test_even_jets.py 47,0,52 47,2,52 47,16,52 47,20,52 47,24,52 47,48,52
python3 -B -S test_separable.py 47,48,7
python3 -B -S test_oddscalar.py 47,52
~~~

**Proved.** The transforms in `reduce.py` factor out the gcd of each row of $G$ and put the two positive factors back after multiplication. For output index $(m,n)$ with $m\ge n$, the second triangular transform only uses intermediate columns $j\le n\le m$. This justifies ignoring $j>m$ in its input.

### Shorter external polynomial with a certified remainder

**Proved.** In a mixed spinning table of order $L\ge31$ with $K\ge16$, the checker can avoid constructing all $K+1$ coefficients of the external variable $z=(y-x)^2$ in the jet array. This reduction in `focus.py` applies only to tables for $\ell>0$. It uses neither a change of radial cut nor a change of degree in $D$. Write
$$
 z=c+w,\quad c=75/94,\quad 0\le w\le1/256 .
$$
The checker verifies these two inequalities on the entire external rectangle at every use. The normalized coordinate of $w$ on the actual interval agrees with that of $z$. The correlated screen therefore uses the same formula for $G-Z$ as above.

**Proved.** Fix a power $D^i$ in $U_{nj}$ and write its coefficient as $\sum_{q=0}^n v_q z^q$. Multiply every coefficient by $94^K$. For degrees $r\le m=12$ of $w$ retain the exact numbers
$$
 \sum_{q\ge r} W_{rq}v_q,\qquad
 W_{rq}=\binom{q}{r}75^{q-r}94^{K-q+r}.
$$
For each power $D^i$ let
$$
 E_{nji}=\sum_q |v_q|\sum_{m<r\le q} W_{rq}\,256^{K-r}.
$$
The error in this coefficient, for the scaled polynomial, is bounded by $E_{nji}/256^K$. The retained polynomials go through the same exact finite transforms described above. The absolute coefficient sum $t_*$ in the packing bound is computed anew for these polynomials.

**Proved.** The function `radii` propagates the discarded part by nonnegative polynomial operations. Apply the moment transform with $E_{nj}=\sum_i E_{nji}D^i$ in place of $U_{nj}$. Replace $r_*^n$ by $11^n64^{K-n}$, using $3-2\sqrt{2}<11/64$ by squaring. Bound every residual $\sqrt{2}$ by $2$. Add all state spins with the same sign. This bounds both parities and their sum or difference since the Fourier moments at even $k$ are nonnegative, as are the coefficients of $(D+n)^a$. In the next two transforms take absolute values of the binomial-product coefficients in $H$ and of the entries of $G$. Thus the resulting nonnegative array bounds the error coefficient by coefficient after multiplication by $64^K 256^K$. Its unsigned radix packing needs only $P$ digits. With the previous $A,N,s,J$ each digit is bounded by
$$
 \left(\sum_{n,j,i} E_{nji}\right)64^K4^J N^L\,2^{1+s+L} A^2,
$$
by the same absolute-sum argument. The radix strictly exceeds this bound.

**Proved.** For each $D^i$ take the maximum $R_i$ of these bounds over all derivative indices. Add
$$ \left\lceil 2^{320}R_i/(64^K256^K)\right\rceil $$
to the jet error $e$ of the **constant** coefficient in $w$ only. At every allowed $w$ the remainder can be regarded as a perturbation of precisely this coefficient. The error bound for contracting the legs is uniform in such perturbations. With $w\ge0$, all subsequent lower control calculations apply to powers of $w$ just as before for $z$. The omitted powers have therefore been included in the lower bound.

**Computer-assisted (certified) checks.** `test_focus.py` compares the retained coefficients and the error radius with the full direct jets in both spin orderings for five small parameter choices. It also checks the resulting lower controls after contracting the legs and verifies rejection outside the radius. Finiteness of these tests does not limit the proof, which recomputes the radii for every shortened table.

**Computer-assisted (certified) checks at order 47.** [test_focus47.py](test_focus47.py) checks this reduction by computing the **full** transformed mixed arrays first and then applying the translation $z=75/94+w$ by the binomial theorem. For each component and each power of $D$ it compares the coefficients up to $w^{12}$ as exact integers, including the scale $94^K$. For the higher powers, if the shifted radical pair at $w^j$ is $(a_j,b_j)$, it brackets $2^{320}(a_j+b_j\sqrt2)$, takes the larger absolute endpoint and sums these bounds with weights $256^{K-j}$. After multiplying by $64^K$ this must be at most $2^{320} R_i$ as computed by the production formula. This comparison shares the triangular transform but reverses the order of the translation and the jet calculation. It tests both orderings. The following runs passed, totaling 17,347,200 exact entries and 667,200 absolute remainders. Each command is preceded by `python3 -B -S`.

| Arguments | Exact entries | Absolute remainders |
|---|---:|---:|
| [`test_focus47.py 11,44`](test_focus47_11.log) | 3,900,000 | 150,000 |
| [`test_focus47.py 14,41`](test_focus47_14.log) | 3,837,600 | 147,600 |
| [`test_focus47.py 32,24`](test_focus47_32.log) | 3,369,600 | 129,600 |
| [`test_focus47.py 33,23`](test_focus47_33.log) | 3,276,000 | 126,000 |
| [`test_focus47.py 36,19`](test_focus47_36.log) | 2,964,000 | 114,000 |

### Reuse of mixed spinning blocks

**Proved.** The verifier may also reuse mixed spinning blocks between nearby derivative orders, via `share.py`. In the preferred ordering of Taylor coefficients, $m+n$ increases first, so the list for order $L$ is a prefix of that for $R>L$. All jets at the smaller indices are unchanged up to a common positive scale. The two halves of the contracted leg vector refer to the ordinary and alternating Taylor series, each in that same order. Append the required number of zeros to **each half separately**, including the corresponding radii. Contract the resulting enclosures with the higher-order table. This computes the lower functional with the higher table's positive scale. The prefactor-leg scale itself is unchanged by this padding. For spin $\ell>0$ the available table may also use a different level $k$. The test enforces $(\ell+1)+k+1\ge H_o$ for the current certificate and repeats the denominator check for this $k$. All earlier levels are included and every omitted level is therefore covered by this certificate's state test. The continuum is still tested up to this certificate's $H_o$. The isolated scalar block uses its original cut. All tables are generated anew by the verifier.

**Computer-assisted (certified) checks.** `test_share.py` compares the padding rule to computing the complete leg transform at higher order, including its factorial and Bernstein scales, and checks rejection of an inadequate cut. `test_mft.py` checks mixed spinning and scalar blocks against a different expansion. For independent generalized free fields of dimensions $a,b$, put $s=a+b$. The reflected product has radial function $(4r)^s(1-2r\eta+r^2)^{-s}$, directly by cross contractions. For every $m,j\ge0$ take the exchange $D=s+2m+j$, spin $j$, with squared external difference $(a-b)^2$. The test uses [Karateev, Kravchuk and Simmons-Duffin, (2.18), (3.119)–(3.122)](https://arxiv.org/pdf/1809.05111) as a formula to compare against. Specifically, multiply (3.119) by $4^{2m+j}j!/[2^j(1/2)_j]$ after factoring out $(4r)^s$, with positive leading sign for the reflected ordering. This converts their monic angular polynomial to $P_j$. For the reversed pair take the reflected function at $-\eta$ and use the sign at each state spin. The resulting identities hold exactly through order 20 for the four test cases in `test_mft.log`. The proof of the bounds uses no mean-field coefficient formula.

## Independent diagnostics

**Computer-assisted (certified) checks and numerical diagnostics.** Run `python3 -B -S diagnostics/run_tests.py` to exercise the 35 additional test programs, including the exact symbolic Casimir substitutions, the interval tests, small numerical comparisons and deliberate corruptions of certificates. I ran these from a clean copy restricted to eight logical CPUs. [The test log](diagnostics/alltests.log) records success in 183.04 seconds. This command uses the default sizes except for the worker count of the long mixed test. The additional order-47 invocations above have separate logs. The mathematical certificate does not infer a sign over an interval from any point checks.

**Proved.** There is another way to calculate point values for cross-checking, by extracting Fourier coefficients directly from the unmodified Casimir equation. Use the ordering $G_{\sigma\epsilon\sigma\epsilon}=H_{\sigma\epsilon\sigma\epsilon}$ with $d=y-x$, or $d=0$ in the equal-pair channels. Here denote the two radial variables by $A=\rho(z)$ and $B=\rho(\bar z)$. Write
$$
 G = 4^D (AB)^{(D-\ell)/2} \sum_{i,j} v_{ij} A^i B^j.
$$
For total degree $\ell$, $v_{ij}=(-4)^{-\ell}\binom{2i}i\binom{2j}j$. The Casimir parameters in [Hogervorst, Osborn and Rychkov (2.3)–(2.7)](https://arxiv.org/pdf/1305.1321v3) are $(d/2,-d/2)$. Set $p=i+(D-\ell)/2$, $q=j+(D-\ell)/2$, $g=p(p-1)+q(q-1)-c(D,\ell)/2$. Substituting $z=4A/(1+A)^2$ and its barred counterpart and clearing $(A-B)(1-AB)$ gives the multiplier of $v_{ij} A^i B^j$ in the equation
$$
\begin{aligned}
 (A-B)(1-AB)\left[
 g-\sum_{k\ge1}\left((2p\,{\bf1}_{2\mid k}+d^2 k(-1)^k) A^k+
 (2q\,{\bf1}_{2\mid k}+d^2 k(-1)^k) B^k\right)\right]\\
 {}+pB(1-A^2)-qA(1-B^2).
\end{aligned}
$$
At each new degree solve the equations of $A^{i+1}B^j$ for $i\ge j$ in increasing order of $j$, with pivot $g-q$. Use symmetry to fill in the other half. This procedure applies to nonsingular test points, skipping odd levels at $d=0$. One recovers the reflected ordering by multiplying by $(-1)^{i+j}$ **on each term**. The reflected Fourier coefficients must be nonnegative by the Legendre Fourier identity and positivity of radial states.

**Computer-assisted (certified) checks.** [test_pde.py](test_pde.py) substitutes exact test series back into the Casimir equations in both orderings. [audit_pde.py](audit_pde.py) instead solves the triangular equations and compares to the Legendre construction on small cases. I checked 2,142 Fourier coefficients as fractions in the latter comparison. These finite tests are independent of the functional sign proof.

**Computer-assisted (certified) polynomial checks.** [FOURIER.md](FOURIER.md) also details two larger checks of the radial recursion. [test_long_equal.py](test_long_equal.py) independently verifies all 990,600 equal-pair numerator coefficients for even spins 0 through 48 and even levels through 52. [test_long_mixed.py](test_long_mixed.py) substitutes the alternating-order Fourier coefficients directly into the displayed equation for all 49 spins 0 through 48 with spin-dependent level cuts given there. The 59,950 zero residuals are polynomial identities in both $D$ and $d^2$, using a proved bound to separate integer coefficients. These additional tests are independent of the sign replay.

**Computer-assisted (certified) point checks.** For a further diagnostic with an independent error calculation, [audit_exact.py](audit_exact.py) compares the low polynomials used in the final projections with the Fourier method. This script checks all of the rows used there at the corners, at relative coordinates $(1/3,5/7)$, and at $(.518148806,1.41262528)$ when contained. It checks the lower estimates for $I,X,Y,Z$ and, where used, the coefficient of $1/c$. It checks the upper estimates for $Y,Z$ and the coefficient of $1/c$ as well. For the reference side evaluate the degree-nine controls at the point and divide by
$$
2^L L!\,{\tt UNIT}^3\,T\, f_\sigma(x) f_\epsilon(y),
$$
where $T$ is the scale of the exponential polynomial and each $f$ includes its positive integer constant from clearing the finite block. For the comparison side solve the Fourier equations in fractions. For a one-variable leg $f=(1-a)^h(\rho/\rho_*)^q$ use
$$
 (1-a^2) f'=\left[-h(1+a)+q\sqrt 2\sqrt{1-a}\right]f
$$
to compute coefficients directly in $\mathbb Q(\sqrt 2)$. This avoids the moment calculation and the rational pole representation of the verifier. In particular this path has its own calculation of the crossing transformation on the mixed block.

**Proved.** In the diagnostic use $Q=2^{640}$. Integer square root gives the floor of $Q$ times each algebraic number, reversing the direction for a negative coefficient of $\sqrt2$. Enclose $(4r_*)^D$ using the binary expansion of $D$, with outward-rounded successive positive square roots. After 500 iterations the remaining exponent in units of the last root is in $[0,2)$, so enclosing the extra factor between the square of the lower root and 1 suffices. Write $S,G$ for the integer matrices of the scaled Fourier and leg coefficients. Their entry errors are at most one. Thus $J=SG$ has absolute errors bounded by $R=|S|{\bf1}+{\bf1}|G|+{\bf1}{\bf1}$, where each $\mathbf1$ is an all-ones matrix of the appropriate size. Then the absolute errors of $G^tJ$ are bounded by $|G|^t R+{\bf1}^t(|J|+R)$. Divide by $Q^3$ and apply the functional with the corresponding absolute-value bound on the error. The point tests in [audit_exact.log](audit_exact.log) supplement the full-box inequalities.

**Computer-assisted (certified) point checks.** The diagnostic [audit_spins.py](audit_spins.py) obtains independent interval results from this Fourier method for some difficult spinning examples. For each accepted order-47 row and each of its four corners, it encloses the three entries of the even finite sum at $\ell=16,20,24$ and $D=\ell+1$ through level 52. With lower diagonal estimates $p,q$ and the cross coefficient enclosed in $[a,b]$ it checks $p,q>0$ and $4pq>\max(a^2,b^2)$. In the odd sector it uses $\ell=11,14,32,33,36$ at $D=\ell+1+10^{-5}$, with the level cuts $55-\ell$ except for $32,33$ where it keeps one further level. It checks that the two orderings combined have strictly positive sign. The same interval calculation reproduces the three negative signs on the discarded vector described below. See [audit_spins.log](audit_spins.log). All these checks are at points only.

**Numerical.** The remaining tests in [audit_pde.py](audit_pde.py) compare functional contractions. [audit_all.py](audit_all.py) uses the direct two-variable calculation at 70 decimal digits to check example signs from the proof list, including energy tails, spinning primary blocks and the isolated terms. [audit_points.py](audit_points.py) uses additional points, in particular the claimed dimension endpoints for individual high-order affine cuts. The Taylor coefficients of each variable are obtained from the binomial expansion of the square root and powers of the resulting series in [sample.py](sample.py). These tests can catch a normalization, crossing sign, or degree error shared between the search and checker. They do not prove positivity on any open set.

### Behavior near the unitarity bounds

**Proved.** A further consistency test concerns degenerating descendant norms. Put $z=d^2$ in the radial recurrence. For a spinning primary the first possible pole at $D_0=\ell+1$ occurs at $(n_*,j_*)=(1,\ell-1)$. The residue there is
$$
 R(z)=\frac{2\ell z}{2\ell+1}.
$$
This follows by dividing the first-level right hand side by $2(D-\ell-1)$. For a scalar the corresponding data are $D_0=1/2$, $(n_*,j_*)=(2,0)$ and
$$
 R(z)=\frac{(1/2-2z)^2}{3}.
$$
Indeed the level-two scalar weight is $(D-2z)^2/[3D(2D-1)]$ from the overlap calculation in [LEVEL2.md](LEVEL2.md). In both cases the singularity is at most simple and
$$
 \mathop{\rm Res}_{D=D_0} B_{n,j}(D,\ell,z)
 =R(z) B_{n-n_*,j}(D_0+n_*,j_*,z)
$$
with missing terms equal to zero. To see this, take residues in the recurrence, observing that $c(D_0,\ell)=c(D_0+n_*,j_*)$. All later divisors on the allowed spins are nonzero. The resulting initial datum is $R(z)$ at the indicated spin and level, and the recurrence thereafter is precisely that of the shifted family. At $z=0$ for $\ell>0$, the pole disappears, all odd levels vanish and the even levels tend to the conserved result. This calculation is a test of the finite blocks only. The proofs of the endpoint exclusions use the direct arguments above.

**Computer-assisted (certified) checks.** [test_poles.py](test_poles.py) divides by the derivative of the common denominator at the simple pole, comparing 16,320 rational coefficients of the residue polynomials, including zero coefficients, for nine choices of spin and radial order. It also checks 979 coefficients at zero external difference using numerator derivatives. **Numerical.** As a separate check I compared 621 Fourier coefficients in the independent two-variable Casimir calculation at distance $10^{-30}$ from the pole with the residue formula. After stripping the radial powers as above, the shifted family acquires the monomial $AB$ since $n_*+\ell-j_*=2$.

## Failed approaches and scope

**Refuted (computer-assisted, certified).** It does not suffice to apply the same mixed witnesses to a larger allowed spectrum. In [FULL_TAIL.md](FULL_TAIL.md) I check both rows of `base_e.json` on three additional primaries at one rational pair of external dimensions. Both give **strictly negative** signs on all three full conformal blocks. [full_tail.py](full_tail.py) verifies these six examples through level 80 and bounds the infinite remainders by an absolute estimate independent of their signs. They test only the indicated functionals. The bounds in [ALL_ODD.md](ALL_ODD.md) use new functionals.

**Numerical.** At higher derivative orders, errors in preparing the change of basis for the search could be much larger than the signs being resolved. In the archived `compare_bits.py` comparison at order 47, the largest absolute difference between corresponding entries of two numerical matrices prepared at 220 and 580 bits exceeded $10^5$. The 320 and 580 bit versions rounded to identical binary64 matrices in this experiment. I increased the precision of the precomputation and kept more terms in the subsequent numerical matrix products. None of this precision tuning affects the checker. Its own outward bounds include rounding errors regardless of cancellation.

**Numerical.** I also tried the simpler overlap approach without isolating a stress tensor. The runs in the archived `freebrief.log` use orders 7, 9 and 11. They found some candidates for $t$ but failed to get the endpoints for $u_0$. The successful no-gap proof uses the finite sums for the spinning primary blocks. At the opposite end of the complexity range, the order-51 numerical searches in `mplus51.log` stopped without usable functionals, including after changing the conditioning of the search matrices. Neither search failure provides a bound on what these methods could yield.

**Numerical.** Both intervals contain the estimates $1.05185373(11)$ and $1.53244304(58)$ in [Chang et al., Table 1](https://arxiv.org/pdf/2411.15300). The estimates are used for comparison and diagnostic tests. No neighborhood of those estimates is assumed in the proof.

**Heuristic and limitations.** Sampled conic optimization is used to find candidate integer functionals. In particular a single broad upper functional targeting $1.155$ failed with this relaxation. Failure to find a functional does not establish feasibility of a CFT. This proof gives no eigenvalue bound from the sign of an uncontrolled numerical tail and assumes no identification with a lattice scaling limit.


**Refuted (computer-assisted, certified).** An order-25 trial found in floating point appeared to exclude a rectangle containing the estimates of Chang et al. The trial fails an exact necessary condition of this certificate method. Run `python3 -S -B test_rejection.py` on the saved rejected row. At the rational point $(.518148806,1.41262528)$ the Ward-contracted stress polynomial, before the positive overall radial factor and with maximum absolute functional component scaled to one, is between $-10^{-12}$ and $-9\cdot10^{-13}$. This refutes applicability of that particular finite-sum test. It says nothing negative about the underlying CFT. This example prompted a change in the numerical derivative evaluation.

**Refuted (computer-assisted, certified).** A different order-35 trial to show $u_0<1.53275$ on $[.518135,.51817]\times[1.41237,1.41289]$ fails the stress test at the upper right corner. In the same normalization the stress polynomial there is strictly between $-3\cdot 10^{-18}$ and $-9\cdot 10^{-19}$. The second test in `test_rejection.py` verifies this sign. The accepted upper functional is a different vector.

**Refuted (computer-assisted, certified).** A numerical order-47 candidate targeting $t>1.051822$ fails even at the lower left corner $(.518144,1.41257)$ of its dimension rectangle. This is a rejection of one candidate, independent of the status of that inequality for other vectors. [test_cancel.py](test_cancel.py) uses [the saved row](diagnostics/rejected47.json), with the largest absolute functional coefficient normalized to one. For an even primary of dimension $\ell+1$ take levels 0 through 52 and divide out the common positive $(4r_*)^{\ell+1}$. The exact enclosures of the resulting quadratic forms are as follows.

| $\ell$ | $(p,q)$ | Value lies strictly between |
|---|---|---|
|16|$(1,27/4)$|$-6.04\cdot10^{-13}$ and $-6.03\cdot10^{-13}$|
|20|$(1,1)$|$-1.062\cdot10^{-8}$ and $-1.061\cdot10^{-8}$|
|24|$(1,0)$|$-2.681\cdot10^{-6}$ and $-2.680\cdot10^{-6}$|

**Numerical.** I checked all three point values independently by direct solution in the two Fourier variables. See [test_cancel.log](test_cancel.log). In particular, at spin 24 the value is about $-2.68052\cdot10^{-6}$ whereas the final preconditioned floating point constraints suggested a positive first diagonal. The comparison is recorded in the archived `mplus47.log`, in the `inspect_live12` diagnostic. This motivated recomputing the first channel after a second basis change and testing higher-accuracy matrix products in the search. The exact checks use the saved integers directly.

**Refuted (computer-assisted, certified).** All three order-47 signs are also negative on the corresponding **infinite** conformal blocks. See [FULL_TAIL.md](FULL_TAIL.md) and [full_cancel.log](full_cancel.log) for the angular norm estimate, the longer Fourier sums through levels 192 or 196 and the geometric tails. This negative result does not concern any of the accepted rows.

**Computer-assisted (certified) checks.** The separate script `test_mutations.py` first accepts an unmodified small certificate. It then checks that the verifier rejects the 18 altered inputs and invalid steps listed in `test_mutations.log`. These include two holes of width or height $10^{-120}$, an uncovered dimension corner, an unjustified use of the Ward bound, insufficient level and spin thresholds and a changed OPE claim. These negative controls do not by themselves prove soundness.
