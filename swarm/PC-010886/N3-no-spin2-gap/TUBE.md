# A uniform open set surviving any fixed finite set of single-correlator tests

**Proved.** This strengthens the obstruction in §8 of [NOTES.md](NOTES.md). It deals with changes of rank as the external dimension varies. It also allows a *strict increase* of the spin-two gap past the Wick value, and simultaneous opening of a small extra twist gap at **all** higher spins. The amounts are test-dependent.

## A. Statement

Fix a compact interval $I\subset(1/2,1)$, for example all of N1. Fix a finite list of continuous real linear tests on analytic functions on $\Omega^2$ with the compact-open topology of §8. Use the identical-scalar crossing residual
\[
 ((1-z)(1-w))^s G(z,w)-(zw)^sG(1-z,1-w).
\]
This covers in particular a fixed finite list of Euclidean evaluations and derivatives at interior points in the common domain. The argument also works after analytic, possibly $s$-dependent changes of the kinematic factors, with the same compact bounds locally uniformly in complex $s$.

There are $\eta>0$ and an integer $N$ such that for **every**
\[
    s\in I,\qquad |e-2s|\le\eta,\qquad
    |L-\sqrt2|\le\eta,\qquad 0<p\le\eta,                        \tag{U1}
\]
there are positive single-correlator data passing all these tests exactly. They have unit identity, a sole coupled relevant scalar of dimension $e$ and coupling $L$, and a dimension-three spin-two primary of squared coupling $p$. Every other nonidentity primary has
\[
                            D-\ell\ge 2s+\eta .                 \tag{U2}
\]
In particular, even the gap $2+2s+\eta$ in spin two is allowed by these tests. One can use at most $N$ primaries, counting full conformal blocks. One can alternatively keep the Wick primaries at all spins with radial tower number $n\ge1$, i.e. dimensions $2s+\ell+2n$ for $n\ge1$, with just finitely many changes in that part of the spectrum. When $e=2s+\eta$ all nonidentity twists except that of stress obey (U2). The gap can be made strictly larger than the Wick value even if one elects to keep a leading Wick tail at large spin to maintain accumulation at $2s$ and only asks the stronger gap in spin two.

In particular, for the single-correlator problem no fixed finite collection of these tests can certify any improvement at all to the initial $s$ interval, or even exclude a uniform strip around the Wick scalar dimension, by using positivity of the stress strength with no numerical lower bound. This statement does not include arbitrary singular tests supported on the cuts, or a uniform lower bound on $\eta$ as test lists grow. In fact a tower obeying (U2) for all the indicated spins cannot give a single solution with $p>0$ at all orders by TWIST.md. In (U1) the data themselves may vary freely with the tests. There is no assumption or implication here of an actual CFT with finitely many primaries.

## B. Spanning in all even spins

**Proved.** Let $F_\ell(s,D)$ be the vector of responses on a block, **divided by** $4^D$. Throughout, the spin is even. The original response is $4^D F_\ell(s,D)$. For a fixed $\ell$, fixed $s$ and any fixed number of $s$ derivatives, the analytic estimate (7) of §8 holds on a sufficiently far right half-plane, with exponential type strictly less than $\pi$ in the imaginary direction. In fact the proof given there uses just the following changes. At level $n$ use angular degree $\ell+n$ in the Legendre estimates. Replace $6$ by $\ell(\ell+1)$ in the eigenvalue difference. For example, for $\Re D\ge 4+\ell(\ell+1)$ and $n\ge2$,
\[
 |n(2D+n-3)+j(j+1)-\ell(\ell+1)|\ge \tfrac13 n(n+|D|).
\]
Indeed the real part is at least $n(n+\Re D)$ and the imaginary part is $2n\Im D$. The norm of each raising term is at most $C_\ell(n+|D|)$ times the lower-level norm. The same product estimate as in §8 gives a polynomial bound in the level. On any compact $D$ set off the finite-level poles this large-$n$ argument still applies from some level on. Hence there is analytic continuation in $D$ to every physical long dimension and, for even spinning exchange, across the short point by §3. For the scalar there is continuation to $D=0$ past the possible pole at $1/2$ by going around it. At zero the recursion gives just the identity. In detail $c_{2,0}=-2$, $c_{2,2}=4$ there, and all later even-level divisors are positive. The constant solution gives all higher coefficients zero. The convergence argument is uniform on compact parameter sets and $s$ derivatives cost only derivatives of fixed kinematic factors. The vector is real analytic in $s$ for real dimensions, with tests complexified as in §8.

Fix any integer $n_0\ge 2$, as large as desired. Consider the countable list of columns
\[
  F_\ell(s,D_{\ell n}),\quad
  \partial_D F_\ell(s,D_{\ell n}),\qquad
  D_{\ell n}=2s+\ell+2n,\quad n\ge n_0,\quad \ell=0,2,\ldots .     \tag{U3}
\]
A row killing these columns kills all $F_\ell(s,D)$, by (7)–(8) for each spin separately and continuation. This remains true for rows formed from a linear combination of finitely many $s$ derivatives of $F_\ell$ at a fixed $s$, where the derivatives are taken at fixed $D$. More precisely, if a combination $g_\ell(D)$ of those derivatives vanishes with $\partial_D g_\ell$ at all the prescribed dimensions for that spin, then $g_\ell$ vanishes identically. One can take $4^D F_\ell$ and its derivatives as the physical columns without changing the span, by a triangular change of the pair of columns at each node.

## C. Making the spanning argument uniform in $s$

**Proved.** The size of a perturbation allowed by a naive inverse matrix argument could go to zero at rank drops. Here is a way to avoid that issue. Work near any $s_0$ of the interval. Let $q$ be the maximum size of a minor of (U3) whose determinant does not vanish identically in a neighborhood of $s_0$. These are analytic functions on a common real interval. Thus all larger minors vanish throughout this interval by analytic continuation. The $q=0$ case needs no adjustments by §B.

Take the $q$ rows of such a minor, and operate on them as follows, applying the very same row operations to the responses at independently variable $D$. Whenever the minor vanishes at $s_0$ and the rows on the entire list (U3) have rank below $q$ there, take a constant invertible row operation making a row vanish there on the entire list. Divide this row by $s-s_0$. All columns of (U3) extend analytically. So do the responses at independent $D$ in their domains of analyticity. Indeed, before dividing, the row evaluated at $s_0$ on independent $D$ is a finite linear combination of the derivatives at fixed $D$ in §B. Its value and $D$ derivative vanish on (U3) at $s_0$, so this row vanishes identically in $D$. This proves removability by division of its power series. It also justifies evaluating the transformed independent-$D$ columns along the moving nodes at each step. The same argument covers the identity. Each division lowers the order of vanishing of the originally chosen determinant by one. Thus after finitely many steps the $q$ transformed rows have some invertible $q$-column minor at $s_0$, possibly with different columns. Use this latter minor throughout a sufficiently small closed neighborhood.

Write $\widehat F_\ell$ for the transformed responses. Vanishing of a sum of these implies vanishing of the original responses for the same data, **including at $s_0$**. Indeed for every column, express it in the transformed basis of $q$ columns by the inverse minor. At $s\ne s_0$ the same coefficients express the entire original column in the original versions of these basis columns. This follows by the rank bound and §B, with the row operations invertible on the selected rows. By continuity this identity persists at $s_0$, giving a common continuous matrix mapping transformed vectors back to original ones. This works for all dimensions, including the identity, and by continuity for convergent sums.

The transformed responses satisfy, locally uniformly for real $s$, all physical $D$ and all even $\ell$,
\[
       \|4^D\widehat F_\ell(s,D)\|\le C\,B_{D,\ell}(R),           \tag{U4}
\]
where $B_{D,\ell}(R)$ is the aligned positive block at radial coordinate $R<1$ in (1). To prove this before row operations, take the finite union of compact sets controlling the tests and bound the powers of both radial coordinates by $R$ in both channels. The estimate of §8 with $j\le D+n$ applies uniformly, with bounded kinematic factors also for $s$ on a small complex circle around $s_0$. On that circle the finite row operations are bounded. Apply the Cauchy formula in $s$ at **fixed** real $D$ to get (U4) on a smaller neighborhood, using removability. No bound on derivatives of OPE coefficients or uniform asymptotic in spin is required.

## D. Positive perturbations

**Proved.** Use the original Wick weights at $s$. Every node in the finite invertible minor has strictly positive weight, uniformly in a sufficiently small neighborhood. Positivity is proved in §8 and continuity also follows by finite triangular subtraction. In the radial expansion of $u^s+(u/v)^s$, after removing $(4r)^{2s}$, the coefficients are analytic in $s$. At order $k$, subtract the descendants of primaries with $\ell+2n<k$ and read off the weights of the new primaries in the Legendre basis, including the factors $4^{\ell+2n}$. This is a finite recursion with nonsingular denominators.

For nodes used in the minor, allow variation of weight and/or dimension, according to the columns used. The derivative of the resulting sum of transformed responses with respect to these coordinates is invertible, if one uses normalized weights multiplying $\widehat F_\ell$ and holds that weight fixed when changing a dimension. The derivative column then includes the strictly positive normalized weight. In physical terms this amounts to changing the actual squared coupling by an additional positive factor $4^{-\Delta D}$. The image includes a ball of fixed positive radius about the original sum, uniformly near $s_0$. To see this, the inverse derivatives are uniformly bounded on the smaller closed neighborhood. The contraction argument at the end of §8 works on a ball of uniformly small radius by continuity of the finite derivative matrices. Take that radius small enough to preserve all positivities and keep every adjusted twist above $2s+1$. The freedom to choose $n_0\ge2$ leaves ample slack.

Now discard all Wick primaries above a sufficiently large cutoff, retaining in particular the entire selected minor. The error in the transformed equations tends to zero uniformly. For $R<R'<1$ the ratio of aligned block values is at most $(R/R')^D$ by positivity. Thus (U4) bounds the omitted responses by a constant times a decaying geometric factor times the Wick four-point function at $R'$, uniformly bounded in $s$. We may take the cutoff in $\ell+2n$. We can also discard only the high-spin tail of the $n=0$ tower. All unperturbed transformed Wick equations vanish before discarding. This follows off $s_0$ by Wick crossing and at $s_0$ by the same uniform convergence and continuity.

Choose the cutoff large enough to fit the error in a quarter of the available ball. There are only finitely many remaining $n=0$ spinning nodes. Move all their dimensions up by $\eta$, move the leading scalar and its coupling as in (U1), and add the stress term. All these changes have uniformly small transformed response by continuity. Take $\eta$ small enough that their joint effect is less than half the available radius and $1/2<e<3$, $L>0$. Correct the total error using the higher nodes of the minor. This gives exact equality for the tested equations and proves (U2). For a gap only at spin two one may forgo discarding altogether and move just the leading spin-two dimension, with the same scalar and stress perturbations and the same correction. Finally cover $I$ by finitely many such neighborhoods. Use the smallest perturbation allowance and the largest chosen cutoff. This proves the uniform assertion.

## E. Wider external windows with Wick powers

**Proved.** In the mixed Wick construction of §8, for any fixed compact $I\subset[1,3)$ and any fixed finite list of the indicated scalar tests, there is again a **uniform** $\eta>0$ permitting $0<p\le\eta$ and a spin-two gap $2+2s+\eta$. Here keep the Wick scalar data fixed, including $e=2s$. Take only spin two in (U3). Use the full response of the common outer product of the vector with entries $k$ for the diagonal pairs of Wick powers $O_k$, zero for unequal pairs. Section 8 proves this structure and its agreement with the stress Ward ratios. The extra leg factors are analytic in $s$ on the relevant compact sets. The rank argument and the positive correction apply verbatim to the stress insertion and the upward shift by $\eta$ of the leading two-particle spin-two node. The original equations vanish in the untransformed coordinates, so in this version it suffices to annihilate the finite **change** in transformed coordinates. All other coupled spin-two families are either higher two-particle ones or have at least three particles and dimension at least $3s+2$. This follows by counting the translation indices needed for spin two. Thus they already meet this gap for $\eta<1$. As in §8 this gives formal scalar bootstrap data, with no claim of a full stress-tensor operator algebra.


**Numerical diagnostics.** `python3 search/tube.py` checks a rank drop by exact determinant calculations and uses finite radial sums for the first- and third-order tests at three choices of $s$. It samples a change of the scalar data, the insertion of stress, upward shifts in a finite part of the leading tower and a correction in the higher coefficients. These examples just illustrate the local linear algebra. In particular the small parameter used in the script is not asserted to work in (U1) for any specified list of tests. The analytic proof gives existence.

