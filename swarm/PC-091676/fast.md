# Near-linear synthesis at growing soliton number

**Status. Proved.** The quadratic sweep in [synthesis.md](synthesis.md) can be accelerated. The result here is a complexity theorem, separate from the implementation producing the numerical experiments.

## Statement and comparison

In the setting of §§1–4 of the synthesis proof, assume \(n_{\rm samp}\) is at most polynomial in \(N\), with samples requested in spatial order at one time. At any prescribed polynomial accuracy \(N^{-D}\) and with failure probability \(O(N^{-P})\), absolute field synthesis requires at most
\[
        O\big((N+n_{\rm samp})\log^3 N\big)
\]
arithmetic and elementary function operations with \(O(\log N)\) bits per real number. The constants may depend on \(D,P\) and the target and observation bounds. This gives \(O(N\log^5 N)\) operations per launch list (T8), including at a propagated time. Storage apart from input and output can be \(O(N\log N)\) words. The input is the discrete data in log and phase form at sufficiently high logarithmic precision, as in the synthesis proof. Evaluation or sampling of an arbitrary measurable target is a separate task.

For comparison, in the notation of [Vaibhav, Part I](https://arxiv.org/pdf/1704.00951), with \(K\) eigenvalues and \(n\) samples, the fast Darboux algorithm has cost \(O(Kn+n\log^2 n)\). This paper's target regime has both counts growing together up to log factors. Our estimates concern this random ensemble and include the precision dependence. We use the classical logarithmic multipole expansion, see [Greengard and Rokhlin](https://web.stanford.edu/class/cme324/classics/greengard-rokhlin.pdf), §2. The main issue is how to group the *changes* of the sum even though the next flip decisions depend on all the preceding ones.

## 1. A deterministic estimate for skipping labels

Write \(r=\log N\) and set
\[
 b_i(x,s)=\lambda_i(x)-\sum_{j\ne i}s_jG_{ij},\qquad
 d_i(x,s)=s_i b_i(x,s).
\]
Here \(b_i(x,s)\) is just a real bracket, unrelated to the complex norming constant. A sign vector is good at \(x\) if all its \(d_i\ge-2r\). Suppose \(x'\ge x\), \(s\) is good at \(x\), and we know \(d_i(x',s')\ge-2r\) **only at the labels with changed signs**. Under the separation and compactness conditions of (C2), with a fixed \(C_1\),
\[
 \begin{split}
  -C_1 r &\le b_i(x',s')-b_i(x,s)
          \le 2\eta_i(x'-x)+C_1 r\quad\text{for every }i,\\
 d_i(x,s)&\le 2\eta_{\max}(x'-x)+(C_1+2)r
                                     \quad\text{if }s_i\ne s_i'.
 \end{split}                                                        \tag{F1}
\]
Indeed put \(\delta_j=(s'_j-s_j)/2\). The bracket change is \(2\eta_i(x'-x)-2\sum_{j\ne i}\delta_jG_{ij}\). At a positive charge this change is at least \(-4r\), at a negative charge at most \(4r\). Apply the argument of (P4) of [the receiver proof](readout.md) with circles of radius \(N^{-2b-10}\) and separation \(N^{-b}\). The potential of the changed charges on positive circles is bounded above by \(\eta(x'-x)+O(r)\), and on negative circles bounded below by \(-O(r)\). The variation of the barrier over a circle is \(O(1)\) since \(x'-x=O(N)\). Subtract the barrier and use subharmonicity off positive circles for the upper bound. Use the negative potential off negative circles for the lower one. Removing self potentials at the centers costs \(O(r)\). This proves the first line of (F1). The second follows since on a changed sign \(d_i(x,s)+d_i(x',s')\) is plus or minus the bracket change. No bound on the number of changes was assumed.

## 2. Spatial subdivision and the update rule

Cover the requested interval, starting far enough left for the all-minus vector, by a complete binary subdivision into leaves of a common width \(h\in[r/2,r]\) for large \(N\). One can take dyadic \(h\) and extend the right end so the number of leaves is a power of two. The total length stays \(O(N)\). All endpoints are deterministic. Store a single global vector of current signs, initially all minus. For each node \([a,a+R]\) when entered, use the following invariants.

* The vector \(s\) is good at \(a\).
* Keep a list containing all \(i\) with \(d_i(a,s)\le B R\), for a sufficiently large fixed \(B\), and numerical approximations of their brackets and the phases (L7). Extra entries, except at the root where all are allowed, will have \(d_i(a,s)\le BR+2\). When referring to numerical approximations we require absolute error below \(1/4\) for comparisons, and the finer precision of the synthesis proof for field generation. Phase errors are on the circle.

At a leaf synthesize using its entrance signs and lists as in §§3–4 of the synthesis proof. The constant \(B\) is large enough that the list includes every label needed by the truncation test there. The phase and log shift within a leaf are affine in \(x\) before phase reduction. Next advance to \(a+h\) and perform the improving reversals of §2 of the synthesis proof, testing **only within this list**, until no tested \(d_i\) is below \(-r\) at computed precision. Each reversal updates the list by direct summation of the change, one term per label, omitting self. Return the net set of sign changes within the leaf, with their increments \(s'_i-s_i\).

The entrance signs have log-weight deficit \(O(r^2)\) at the exit by the synthesis proof, since the left margins are good and the width is at most \(r\). Every reversal improves by at least \(r/2\). Hence there are at most \(O(r)\) reversals even with the restriction. At termination each tested margin is at least \(-2r\), so (F1) applies. Every untested label had margin above \(Bh\) at entry, and its sign stayed fixed. Thus its exit margin is at least \(Bh-2\eta_{\max}h-C_1 r\), which is positive for large enough \(B\). This proves the first invariant at the exit without having tested all signs. The constant in (F1) is independent of \(B\).

At an internal node save the entrance list, signs on that list and its data. Enter the left child with those entries whose computed margin is at most \(BR/2+1\). After the left child returns, update **the saved list** to the midpoint using affine advance and the returned net sign increments, by the batched sum of §3. Retain all computed margins at most \(BR/2+1\) for entry into the right child. This loses no eligible label. Indeed at the midpoint, by induction, all margins are good. If a missing label changed sign, (F1) gives an entrance margin at most \(\eta_{\max}R+(C_1+2)r\). If its sign was unchanged but its midpoint margin is at most \(BR/2\), its entrance margin was at most \(BR/2+\eta_{\max}R+C_1r\). Both are at most \(BR\) for \(B\) sufficiently large since \(R\ge 2h\). Such labels were present in the saved list. This proves the second invariant. Finally return the net changes over the node by merging the two change lists, canceling opposite changes of a sign. All changes are confined to the parent list since each child list is a subset. This completes the induction. The first list with all entries is initialized by §3, including the all-minus shifts.

For size bounds use (C2) against the optimizing signs at each entrance. The number of labels with margins at most \(BR+2\) is bounded by the number of optimizing margins at most \(C_B R\). The latter count is \(O(R)\) simultaneously on this tree with the required probability by (L9) and the exponential count argument of (T1), since \(R\ge r/2\). The constants can absorb a union bound over \(O(N)\) nodes. The signs actually chosen by the algorithm need no independence. A leaf has \(O(r)\) entries, with \(O(r^2)\) total work to reverse signs there apart from the sample solves. The bounds involving (C2),(T1) for the full and truncated matrices, as well as for the log-weight deficit, use only the same deterministic entrance points and the additional grid tests of the synthesis proof.

## 3. Batched logarithmic and angular shifts

For \(m\) sources and targets in total, with integer source weights of magnitude at most 2, we require
\[
                \sum_{j\ne i} w_j \log\frac{z_i-z_j}{z_i-\bar z_j}.
\]
Its real part gives minus the Green sum, its imaginary part the phase increment modulo \(2\pi\). This integrality means one can choose a different branch of log on every separated pair of boxes. We show the cost \(O(m\log^2 N)\) to any prescribed inverse-power absolute precision in these quantities. This also applies to the initial sum. For the image points include the whole sum then subtract the self image if present.

Use sufficiently accurate dyadic coordinates from the start, with errors so small that separation survives with half the constant. The resulting error per log difference, with imaginary error taken on the circle, is bounded by \(C N^b\) times the coordinate error. Put points in a fixed square and subdivide dyadically into half-open squares, down to side length less than \(N^{-b}/20\). For every pair of target and source points use the first level where the closed squares do not touch. This exists except at an omitted coincidence. At a level each square is paired with at most 36 others since their parents must touch or coincide. Nonempty lists and the pairs can be generated by sorting and searching integer box indices in \(O(m\log N)\) per level. The procedure works also when a target lies on a subdivision line, using the chosen dyadic approximations to assign it.

For a source square of side \(a\), center \(c\), and a paired target \(z\), we have \(|z-c|\ge3a/2\). Precompute the moments of the sources \(u\) in the box,
\[
                M_k=\sum_{u}w(u)((u-c)/a)^k,\qquad 0\le k\le p .
\]
The summed logarithm at \(z\) is
\[
           M_0\log(z-c)-\sum_{k=1}^p \frac{M_k}{k}
                      \left(\frac{a}{z-c}\right)^k
\]
up to an error bounded by \(C\sum_u|w(u)|\,2^{-p}\), modulo \(2\pi i\). In fact the expansion parameter is bounded by \(\sqrt2/3<1/2\). Thus \(p=C'\log N\) works with \(C'\) sufficiently large. The bases of both power recursions have modulus uniformly below one. Moment weights, partial sums and log moduli grow at most polynomially, as do the inverse box sizes. The powers can be formed by successive multiplication. Per elementary operation errors \(N^{-A'}\) with sufficiently large fixed \(A'\) therefore make the total rounding error smaller than any prescribed inverse power. This follows directly by summing the multiplication errors for the bounded powers, summing over at most \(N\) weights and \(O(\log N)\) degrees, then over all levels. The only potentially large factors in forming bases and logs are a fixed power of the inverse box size, paid when forming the base, not at every power. For the argument of the center difference one may rotate into a sector with positive real part and take an arctangent of a bounded ratio. There is no test of the side of a branch cut to high precision. All evaluations need \(O(\log N)\) bits, with arbitrary constant as before. The work per level, including the moments for all source boxes and the sums for each target's bounded set of partners, is \(O(m\log N)\). Only one level at a time is needed.

## 4. Total cost

At a node of spatial width \(R\) the batched sum has \(m=O(R)\). At each spatial depth the widths sum to \(O(N)\), and the number of depths is \(O(\log N)\). The batched cost including initialization is thus \(O(N\log^3 N)\). All list manipulations can be done by sorted indices within this bound. The saved lists along a recursion path have total size \(O(N)\), and one batch needs at most \(O(N\log N)\) words. The sample solves still cost \(O(n_{\rm samp}\log^3 N)\). Bookkeeping of integer signs is exact. Corrections to a log or phase add to its stored value, and the batch weights are exact sign differences even if the prior decision to change a sign depended on rounding. Allowing for all additions by increasing \(A'\) gives the required precision, including in the leaf solves. As in §4 of the synthesis proof, the error estimates can be applied up to a first putative failure of the operation bound and rule it out. This proves the statement.

The corresponding **bit** work is \((N+n_{\rm samp})\operatorname{polylog}N\) with classical arithmetic and elementary functions. This bound permits every position and phase in a launch to be retained. We do not assert this speed for estimating a general compact test of the measured spectrum, or a speedup from running the tree at the modest sizes of the numerical experiments.

