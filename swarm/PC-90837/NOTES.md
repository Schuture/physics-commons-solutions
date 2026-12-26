**Partial solution.** I give a proof of milestone 1 for an explicit cofinite set \(\mathcal I\) of positive integers. The key is to remove the alternating spinor phase exactly at integer spin and compare a pair of finite quantum traces with classical sphere integrals through a common sequence of integrations. I obtain \(cS^2e^{-\pi S}\le\inf_{\ell\ {\rm even},\,\ell\ge4}\gamma_\ell(S)\le\Delta(S)\) for all sufficiently large integer \(S\), and \(\Delta(S)e^{\pi S}/S^2\to C_{\rm Haldane}\in(0,\infty)\) along the integers. I also give independent results valid at either spin parity, including an explicit convergence estimate for the periodic gaps. I do not obtain a numerical onset for the large-spin theorem or settle every remaining spin. The proof is a long analytic argument open to review, with no numerical hypotheses.

# The finite-ring Haldane gap

## Statement and proof of milestone 1

**Proved in these notes.** Use the spin matrices and even periodic Heisenberg Hamiltonian of the question, with unit coupling. In the definition below let \(N\) be a circumference, \(T>0\) a rational time, and put
\[
 \begin{split}
 K&=\lceil 16(1+2TNS(S+1))\rceil,\\
 B_S(N,T)&=\sum_{k=0}^{K}
       \operatorname{Tr}\left(\left[T\{NS(S+1)1-H_N\}\right]^k\right)/k!,\\
 n&=2^{8S},\qquad t=n/S,\\
 \mathcal I&=\left\{S\in\mathbb Z_{\ge1}\ \bigg|\ 
               400 B_S(n,t)^4\le401 B_S(2n,2t)\right\}.
 \end{split}
\]
The trace is rational, as is clear in the basis of [XIIa](proof/12a-explicit.md). Then

1. \(\mathcal I\) contains **every sufficiently large positive integer**.
2. At every \(S\in\mathcal I\), the full spacing is at least \(S(\log2)\,2^{-8S}\) for every even \(\ell\ge 2^{8S}\), and the infimum over all even \(\ell\ge4\) is strictly positive.

The rational predicate specifies a set without using the unknown constants of an asymptotic proof. No instance of that predicate needs to be run to prove either conclusion. Part 1 is the substantive assertion. In fact the proof gives a much smaller sufficient rectangle and a stronger lower bound on the tail.

**Proof organization.** The numbered sections linked below, including the estimates and constructions in the files under `proof/`, are parts of this proof. A label such as (VII.2) is an equation, VII.2 without parentheses is a subsection. The argument through XIIa is sufficient for the stated milestone. Later sections are separate strengthenings, tests of other approaches and obstructions. [Sources and credits](SOURCES.md) gives the versions, theorem and equation numbers for the references in square brackets. The words **proved** and **refuted** mark mathematical arguments or their conclusions, including proofs of implications whose premises are explicitly stated. **Computer-assisted (certified)** refers to exact, repeatable arithmetic checks. **Numerical** and **heuristic** statements are separate from the deductions. Items labelled open name missing estimates.

### 1. Reduction to a single pair of tori

**Proved.** Write \(F(\ell,t)=\log\operatorname{Tr}e^{-tH_\ell}\), with all states in the trace. Define
\[
 p=2F(\ell,t)-F(\ell,2t),\quad q=2F(\ell,t)-F(2\ell,t),
 \quad D=4F(\ell,t)-F(2\ell,2t).
\]
The power-sum proof is in [XII.1–2](proof/12-gap.md), using the two directions as in [O, T]. In time the weights are \(e^{-E_i(\ell)}\). In space, use a word of ordered insertions of \(iS^a\) at each bond, with each slot a matching. The word matrix is real symmetric by time reversal. Taking the slot mesh to zero gives the spatial trace as a limit of sums of absolute eigenvalues to the power \(\ell\), for even \(\ell\). The same finite matrix serves all these circumferences before the limit.

For either list, with power \(u\), divide by the largest weight to that power, delete one leading term and call the remaining sum \(s_u\). Then the log defect \(d_u=2\log Z_u-\log Z_{2u}\) satisfies
\[
 \log(1+s_u)\le d_u\le2\log(1+s_u),\qquad
 s_{2u}\le s_u^2.
\]
In particular \(D=2p+q(\ell,2t)=2q+p(2\ell,t)\) is nonnegative. If \(D(\ell,t)\le1/200\), then \(D(2\ell,2t)\le64D(\ell,t)^2\). The residual after removing the linear term in the spatial log sum is nonnegative and decreasing. This gives \(p(m,t)\le4D(\ell,t)\) for all even \(m\in[\ell,2\ell]\). Apply this between successive doubled lengths. Since the deleted temporal sum on a ring \(m\) includes \(e^{-t\gamma_m}\), one obtains
\[
                 \inf_{m\ge\ell,\ m\ {\rm even}}\gamma_m
                                \ge(\log2)/t .
\]
All shorter rings at the fixed spin have positive spacing by the sign change, connectivity and singlet test of XII.2. That subsection also checks \(\gamma_4=1\). This reduction has no parity-of-spin input.

It remains to construct, analytically, \(\ell\) and \(t=\alpha\ell/S\), \(1/3\le\alpha\le2/3\), with \(D(\ell,t)\le1/200\) and \(\log\ell=\pi S+O(\log S)\) for **all sufficiently large integer spins**. The argument below gives this for a fixed terminal square of side \(m\) enlarged by \(L^N\). Henceforth \(L\) in the scale analysis is the blocking factor. In I–V \(n=2S\) counts strands. In XII and most of the later finite-chain arguments \(n\) counts sites.

### 2. Integer spin and the complex action

**Proved.** Fix \(M\) a large integer and set \(\tau_0=1/(2M)\), \(b_*=S/2\). Use \(w=M\ell\) time slices each of exact duration \(\tau/S\), \(\tau=\tau_0+z/b_*\) with \(z\) bounded. Shift the energy by \(\ell S^2\) for this calculation. The shift cancels from \(D\).

* [I](proof/01-trace.md) inserts the exact spin-coherent resolution of the identity at every vertex using the symmetric \(2S\)-fold spinor representation. Adjacent columns use opposite spin directions. For vertical and horizontal link phases \(u_i,v_i^{\rm h}\) of the underlying unstaggered spinors put \(F_i=u_i v_{i+\hat t}^{\rm h}/(u_{i+\hat x}v_i^{\rm h})\). The identity
  \[
       \prod_i u_i^{2S(-1)^x}=\prod_i F_i^{S(-1)^x}
  \]
  is single valued at integer \(S\). With principal powers the half-odd-integer analogue is **refuted** by the four-spinor configuration in I.2. In particular single-valued exponents are used even on the exceptional configurations. On nearly antipodal vertical links insert one auxiliary scalar circle variable per dyad and extract the constant coefficient. This avoids small denominators in (I.4).
* [II](proof/02-local.md) expands the exact slice exponential in ordered swaps. Connected words of degree \(r\) use at most \(r+1\) strands. A tree estimate and interpolation in \(1/(2S)\) control the local log expansion through its first correction uniformly in spin and circumference. To find the leading Hessian, take the large-spin limit at **fixed order** and at most two external fields in the occupation basis. Only finitely many occupations enter. The linked expansion gives a common radius of convergence, which justifies identifying this Hessian with (II.4).
* [III](proof/03-contour.md) deforms the coherent projector integral on the complex quadric **before** any singular normalization. The linear tangent is \(1-iWJ\) in (II.6). The nonlinear shift is (III.1), with a slowly varying cutoff suppressing it near large chords. The differential has a strict margin for expanding the log Jacobian. The localized lower estimate (III.2) uses both the real and imaginary Hessians. The gain from the tilt dominates its quadratic loss by \(DW\le1\), with commutator errors made small by the cutoff construction. In particular the leading precision is real scalar with jet
  \[
       K_{\tau_0}(k,\omega)=M^{-1} k^2+M\omega^2+O(|(k,\omega)|^4).
  \]
  The contour argument uses the exchange normalization and the actual heat kernel of the bilinear Hamiltonian.
* [IV](proof/04-class.md) and [IVa](proof/04a-support.md) give the density, norms, support and mask conventions. [V](proof/05-input.md) places the deformed integral in this class. One cannot deduce a local fourth-order remainder merely from the total quadratic form on a torus. The real quadratic terms can be collected by unordered pairs. The imaginary ones are oriented triangles with staggered coefficients \(C\). Their boundary is zero up to the range error. The translation prism gives \(C=-\partial PC/2-P\partial C/2\), by \(U_x C=-C\). Each tetrahedral boundary yields a triple product of three differences whose cubic vanishes in the tangent plane. This is a local identity through the required order. For large chords, V.3 restores the original leading terms with spatial weights near the largest gradients before using (III.2). The bound (V.5) pays for entire connected corrections.

The density on each layer has (IV.7), namely a volume factor, a real quadratic energy clipped at large gradients with coefficient \(b\), local terms on their good graphs, and a sum over disjoint exceptional components required to cover every bad edge. The local terms are \(bP_4+I_2+a\cdot B+f\), using relative transverse coordinates. Here \(a\) has two real entries, the coefficients of the second variations on affine tangent fields in the two directions. Reflections exclude mixed affine terms. The compensated quadratics \(I_2\) and the regular errors \(f\) have zero affine Hessian in bulk. For the initial quantum density the quartic is fixed and
\[
          a=(b_*-b)(1,1)+z(2M,-2M)+a_{\rm uv}+o(1).
\]
The vector \(a_{\rm uv}\) includes the Jacobian. No estimate on the trace is made by exponentiating a small uncontrolled error per microscopic site.


### 3. The common integration step

**Proved.** [VI](proof/06-free.md) uses the normalized block observation (VI.1) with an internal weighted mean \(Q\) and a fallback on small means. It preserves the partition function at any chosen precision. The first quantum block has widths \(L,ML\), so the jet above becomes \(|p|^2\) in the new momenta. All further blocks, and all ordinary classical blocks, have widths \(L,L\). In the free calculation
\[
 C=(K+Q^*Q)^{-1},\qquad P=CQ^*,\qquad K'=1-QP .
\]
The alias formula (VI.4) gives contraction by \(C_1/L^2\) in a fixed strip for differences with the same jet after the first step. The maps in (VI.6) complete squares with norm one, also for the first rectangular observation.

For an integration from layer \(j\) to \(j-1\) write
\[
 H_j=H+j\gamma,\quad \gamma=\frac{\log L}{2\pi},\quad
 g=b_j^{-1/2},\quad r=\lceil(\log H_j)^3\rceil,\quad R=r^2,\quad
 p_j=(\log H_j)^{P_0},\quad t_j=p_j/\sqrt{H_j}.
\]
Here \(t_j\) is a chord threshold, unrelated to the physical inverse temperature. The coupling \(b_j\) is in \([H_j/2,2H_j]\) with bounded successive increments. The thresholds are fixed across the comparisons. In particular no derivative of a moving bad-edge test is needed.

* [VII.1](proof/07-step.md) states the step bounds, proved through X. The large-gradient inequality is (VII.4)–(VII.7). The shift on the old edges is at most \(C t_j/L\), by using the clipped new gradient in (VI.6). Uncontrolled incoming edges and observations and the required outgoing bad edges are grouped in neighborhoods. Keep the entire sum of near rows there. Its real energy, in exponent units, is at least \(c_L p_j^2\) per such primary. This is a bound on the compulsory product.
* [VIII](proof/08-gaussian.md) freezes spins in the inner neighborhoods and adds one normalized Gaussian in the normal direction at each other site. The affine Gram matrix is a principal submatrix of a pinned positive operator. Truncate power series for its inverse and inverse square root at degree \(r\) in the change of variables. Keep the exact residuals (VIII.4) and expand the long log determinant paths. This gives windows of order \(R\) even for irregular deleted sets.
* [IX](proof/09-integration.md) gives the bounds for joint products, including a changed factor. For discontinuous tests, condition on the ambient variables at **all** their moving reads at once, using (IX.3), and change the marginal variables to the physical spins and normal components. The bounded spectrum permits fixed powers of the total support size under differentiation. The Gaussian density itself stays in the integral. These losses are absorbed by the neighborhood bound. Disjoint complete records use independent integrations. Only the part with empty outgoing inventory is put in a connected logarithm. The forbidden terms in this logarithm and changes of masks are returned to the covering sum by the exact identities of IVa and IX.4.
* [X](proof/10-extraction.md) identifies the low orders by connected Gaussian moments, controlling the remainders in the actual densities. It is important to estimate the isolated transport of \(f\) at its projected anchor before summing over a support hit. At short loads the linear prediction in the old graph is affine up to \(O(L^{-2})\) in normalized directions, with slope \(O(L^{-1})\). The zero affine Hessian then gives \(O(L^{-3})\) for the deterministic response, including two derivatives. The first noise correction is odd. The remaining integral error in (X.5) has a factor \(R^D/p_j^2\) with fixed \(D\). At higher derivatives one can keep the noise. Long loads use the spare price from projecting paths. Summing over the \(O_M(L^2)\) old anchors gives the contraction (X.4). The marked estimates use seven derivatives for a difference and eight for an individual input.

The quartic recurrence is independent of the couplings, affine terms and errors. The compensated quadratic recurrence is triangular below it. Beyond the affine increment \(\alpha(P_4)-(b'-b)(1,1)\), the affine error has the small marked bound (X.9). These are the facts needed for a trajectory of unbounded length. Smallness of an unmarked error at one step alone would not suffice.

### 4. The reference square

**Proved.** Use the classical nearest-neighbor \(S^2\) model with normalized area and energy \(\tfrac12\sum|dq|^2\). This part adapts [C3, C4] and the moment argument of [DG]. The following seven sections give the classical inputs. They can be read after X and before XI. For the sole purpose of milestone 1 there is also a shorter route in [XI.2](proof/11-comparison.md), invoking the specified results of [C3] directly, with an unspecified power of \(S\) in the lower bound. Both routes require the quantum estimates I–X.

1. [A](proof/reference/A-step.md) keeps two more orders in the classical calculation. Square symmetry including inversion improves the diagonal bounds to \(C/L^2\). The drift at a step with \(h\) preceding steps has form \(b'-b=\alpha_h+\kappa_h/b+O_L(H_j^{-5/4})\). The last exponent gives a summable error.
2. [B](proof/reference/B-drift.md) identifies \(\alpha_h=-\gamma+O_L(\theta^h)\) and \(\kappa_h=-\gamma/(2\pi)+O_L(\theta^h)\) for some \(\theta<1\). The Laplace coefficients are computed on fixed squares and compared across one blocking step. The argument uses no uniform truncation of a formal perturbation series on a growing torus.
3. [C](proof/reference/C-trajectory.md) uses
   \[
          \vartheta_j=H_j+\frac1{2\pi}\log(H_j/H),\qquad
          b_N=\vartheta_N+s .
   \]
   The admitted offsets \(s\) include a fixed interval larger than the rounding error in selecting \(N\). The \(b_j\)'s stay within bounded distance of \(\vartheta_j\). At equal terminal coupling, histories of depths \(N\ge K\) and \(K\) have terminal discrepancies \(O_H(L^{-(2-\upsilon)K})\) per site, for a chosen small \(\upsilon>0\).
4. [D](proof/reference/D-integration.md) gives the needed **relative** comparison for growing terminal squares. It uses the positive classical base law, reflection and local filling estimates. This argument is only applied where the base law has that positivity.
5. [F](proof/reference/F-stiffness.md) and [G](proof/reference/G-mixing.md) prove the preliminary square estimate (E.1) at a length \(C\exp((4\pi-\eta)b)\), \(\eta>0\). [E](proof/reference/E-box.md) combines it with C–D. Match to a shorter history of depth \(K\) on the same terminal square of side \(m_K=L^{(1-z_0)K+O(1)}\). Choose \(\upsilon<2z_0\), \(z_0<\eta/(2\pi)\). Its bare side \(m_K L^K\) beats the preliminary length while the comparison loss \(m_K^2 L^{-(2-\upsilon)K}\) tends to zero. Fixing a sufficiently large \(K\) now gives a **fixed** \(m=m_K\), independent of \(N\) and \(S\), with
   \[
       0\le4\log Z^{\rm cl}_{b_N}(mL^N,mL^N)
          -\log Z^{\rm cl}_{b_N}(2mL^N,2mL^N)\le2^{-10}.
   \]

In particular this is an estimate of the partition functions with their extensive parts canceled. No equivalence of a quantum and a classical continuum theory is assumed.


### 5. Matching and closing the argument

**Proved.** [XI](proof/11-comparison.md) uses the ordinary \(b_j\) as **external** common precisions. One can keep the shorter list of polynomials in IV.7 also on the ordinary side. Comparing infinitesimal long waves at alignment on arbitrarily large squares at a fixed layer identifies its affine coefficients by (XI.3). This removes a possible ambiguity from different ways of storing the errors.

Put \(h=N-j\) and write \(\delta a_h\) for the difference of the two affine vectors. The leading increment difference \(c_h\) depends only on the two free and quartic histories. It decreases geometrically after the first step. For the other differences, use the norm \(D_h\) of XI.3 with regular part weighted by \(g^{-14/5}\), leaving an extra \(g^{1/5}\) on the history error. Equations (VII.1)–(VII.2) and (X.7)–(X.9) give
\[
 \begin{split}
   D_{h+1}&\le qD_h+C_L(|\delta a_h|+r_0^h),\\
   \delta a_{h+1}&=\delta a_h+c_h+\eta_h,\qquad
   |\eta_h|\le o_H(1)(D_h+|\delta a_h|+r_0^h)
 \end{split}
\]
for \(h\ge1\), \(q,r_0<1\), with a bounded first step. Choose \(N\) by rounding \(\vartheta_N\) to \(b_*+\operatorname{av}(a_{\rm uv}+\sum c_h)\) as in (XI.5). The parameter \(s\) changes the two input coefficients equally, and \(z\) changes them oppositely. Prescribe trial differences \(x_h\) of size \(\le A_0\rho^h\), \(\max(q,r_0)<\rho<1\), in the forward step. The displayed inequalities bound the sum of the remaining \(\eta_i\) by \(o_H(1)\rho^h\) with a fixed multiplier. Return the affine trial values by summation **backwards** from zero and adjust \(s,z\) by (XI.8). This continuous finite-dimensional map takes the box into itself. At a fixed point every output agrees with its prescribed input for the next step. The two actual representations then differ by \(O_{H,L}(\rho^N)\) in the terminal norms.

The order of choices matters here. Fix \(M\) for small positive time, the contour and free data prescriptions, and the classical slack from F–G. Allow the support price margins and take \(L\) large for the strict diagonal contractions. Fix \(P_0\) to absorb the fixed mesh powers. The free and quartic histories determine the centering vector before the affine and subsequent caps are fixed. Choose those caps with the trial margins of XI.3, then \(H\) large, then the side \(m\) from E. Finally take \(S\) sufficiently large and use the rounded \(N\) and the fixed point. Constants depending on \(m,H\) in the last comparison need only be finite.

At terminal sides \(m\) and \(2m\), after removal of the common per-site factors of each run separately, the ordinary integrals have a fixed positive lower bound by restriction to a common small cap. Telescope the products of covering weights and use the exponent bounds on the **fixed** volume, as in (XI.9). The log moduli therefore differ by \(O_{H,L,m}(\rho^N)\). Restoring scalars cancels them in each fourfold comparison. The original traces are positive. This gives (XI.10),
\[
   D(\ell,M\tau\ell/S)\le 2^{-10}+O_{H,L,m}(\rho^N)\le1/200,
   \qquad \ell=m L^N .
\]
In particular
\[
 N\log L=\pi S-\log S+O(1),\qquad
       \Delta(S)\ge c S^2 e^{-\pi S}
\]
by [XII.3](proof/12-gap.md). With the shortcut using [C3] the first equality has right side \(\pi S+O(\log S)\), sufficient below.

For [XIIa](proof/12a-explicit.md), double this rectangle until \(r=2^k\ell\le n<2r\). As \(8\log2>\pi\), \(k\to\infty\). Interpolation of the two power sums gives \(D(n,n/S)\le40D(r,2^k M\tau\ell/S)\to0\). The positive Taylor sum in the definition of \(\mathcal I\) approximates each shifted trace from below with relative factor at most \(1+2^{-20}\), by the bond norm and factorial bound. Thus the defining inequality holds eventually. Conversely that rational inequality at **any** integer \(S\) gives \(e^{D(n,t)}\le(401/400)(1+2^{-20})^4<1+1/200\). The reduction in step 1 finishes both assertions. This concludes the proof of milestone 1.

## Stronger large-spin results

**Proved in the indicated additional sections.** These arguments can be checked independently of each other where the dependencies below permit.

* [XIII](proof/13-sectors.md) proves that the full level spacing is the excitation energy for the lowest state of magnetization one, and \(\gamma_n\ge 2/n\), at either parity. This uses stability of the signed heat symbol and a field estimate by spatial reflection, following [Y, W]. [XIV](proof/14-seam.md) carries the comparison through a temporal half-turn. [XV](proof/15-uniform.md) uses two observation depths and spatial interpolation to control intermediate lengths. The result is
  \[
      \inf_{n\ge4,\ n\ {\rm even}}\gamma_n(S)\ge cS^2e^{-\pi S}
  \]
  for all sufficiently large integer \(S\), with one absolute \(c>0\). The earlier positive minimum on the finitely many smaller sizes per spin had no such rate.
* [XVIIa](proof/17a-block.md) gives the matching upper bound \(\Delta(S)\le C S^2e^{-\pi S}\) directly from I–XII and A–G. Two disjoint classical observations force a subleading row-transfer eigenvalue, detectable in the ordinary trace. A comparison at fixed scaled sizes and a forward estimate on dyadic gaps transfer the bound. [XVI](proof/16-sources.md) and [XVII](proof/17-upper.md) give a separate method with local insertions.
* [XX](proof/20-limit.md) gives convergence of the spacings under the small-defect test, including odd lengths and arbitrary proper rotations of the closing bond at sufficiently large lengths. [XXXI](proof/31-prefactor.md) uses XX and XVIIa to prove
  \[
        \lim_{S\to\infty,\ S\in\mathbb Z}
               e^{\pi S}\Delta(S)/S^2=C_{\rm Haldane}\in(0,\infty).
  \]
  A backward estimate approximates this gap by a defect on a fixed scaled rectangle with an error uniform in the spins. Two admissible block sizes \(L,3L\) and density of the offset sequence rule out a residual dependence on the rounded number of steps. The value of \(C_{\rm Haldane}\) is open. [XLIV](proof/44-isotropy.md) identifies the corresponding spatial rate \(\mu(S)\sim\Delta(S)/(2S)\), also using XLI–XLIII.
* [LVII](proof/57-mass.md) evaluates the mean offset in (XI.4) as \(1/2+(\log 2)/(4\pi)\). Consequently \(C_{\rm Haldane}=e^{-\pi}C_{\rm sq}/\sqrt2\), where \(C_{\rm sq}=\lim_{b\to\infty}e^{2\pi b}\mu(b)/b\) uses the full ordinary square-lattice row-transfer mass at precision \(b\). The proof compares the first inverse-coupling coefficients on fixed finite tori. The calculation with a staggered field must remove that field **after** extracting the coefficient and then correct for the fluctuating direction of the row mean. This extra calculation is unnecessary for the existence of the positive limit.
* [LIII](proof/53-scaling.md) gives the limiting list of levels at any fixed positive scaled circumference \(x=\lim n/A_S\), \(A_S=e^{\pi S}/S\), in time units \(T_S=A_S/(2S)\). In particular \(T_S\gamma_n\to g_1(x)>0\) with continuous \(g_1\), \(g_1(0)=+\infty\), \(g_1(\infty)=C_{\rm Haldane}/2\) as extended limits. The corresponding prefactor for the infimum over even lengths exists and equals \(2\min_{0<x\le\infty}g_1(x)>0\).
* [LIV](proof/54-rotor.md), [LV](proof/55-angular.md) and [LVI](proof/56-charges.md) analyze shorter lengths and fixed magnetizations. For example if \(n/A_S\to0\) along even lengths and integer spins tending to infinity, \(n\gamma_n(S)\log(A_S/n)/(4\pi S)\to1\). LV also has an **independent** argument, with no scale recursion, for \(n\delta_n(j)\to2j(j+1)\) when \(S\to\infty,\ (\log n)^2/S\to0\) at either spin parity. Here \(\delta_n(j)\) is the excitation energy of the lowest state at magnetization \(j\), fixed. It uses the adjacent pencils of XLV, concentration under the coherent measurement, and the angular curvature inequality (LV.11). In particular the fixed-length value \(n\gamma_4\) at \(n=4\) agrees with (LV.1).


## What can be shown without the large-spin comparison

**Proved.** These results were obtained in trying to close the finite remainder. The following arguments use elementary parts of I and XII–XIII where indicated, with no hypothesis that the spin is large.

| Sections | Conclusion |
|---|---|
| [XIX](proof/19-polarization.md), [XXI](proof/21-triplet.md), [XXXIII](proof/33-interior.md), [XXXIV](proof/34-balance.md) | The unit-winding twist expectation has strict sign \((-1)^S\) at every integer spin. At half-odd-integer spin it has a simple zero in the staggered angular perturbation. There is a formula (XXI.8) for the gap in terms of probability measures on roots of winding polynomials. At nonexceptional wave numbers every root carries positive mass. |
| [XXIII](proof/23-half-turn.md), [XXIV](proof/24-rotation.md), [XXXIII](proof/33-interior.md) | The full spacing at a spatial half-turn is the absolute splitting of the two specified parity sectors. At any nontrivial flux the first two levels are separated from the third and have zero charge along the rotation axis. The signed comparison (XXIV.2) has error \(O_S(1/n)\). |
| [XXV](proof/25-purity.md), [XXVI](proof/26-checkerboard.md), [XXVII](proof/27-criterion.md), [XXVIII](proof/28-form-factor.md), [XXIX](proof/29-modulus.md) | At every spin and every even \(n\ge4\), \(\lvert\gamma_n-\Delta\rvert\le4\cdot10^{15}(2S+1)^4(\log n)/n\). Thus the liminf is a limit, also if it is zero. There is a quantitative local triplet matrix element bound. |
| [XXXVII](proof/37-matching.md), [XXXVIII](proof/38-boundary.md), [XXXIX](proof/39-excess.md), [XL](proof/40-pairs.md), [LII](proof/52-renewal.md) | The number of matching pairs from one given even subset into one given odd subset has a Bernoulli sum law. The one-pair amplitudes satisfy \(P(d)\le80000(1+\log d)^2/(2S d^2)\) at odd distance \(d\le n/2\). Equation (LII.1) would imply a gap from a sufficiently stronger tail. |
| [XLI](proof/41-thermal.md), [XLII](proof/42-ground.md), [XLIII](proof/43-rate.md) | The spatial transfer rate at inverse temperature \(T\) is at least \(1/(4(1+TS(S+1)))\). It tends to a finite \(\mu(S)\) as \(T\to\infty\), positive exactly when \(\Delta(S)>0\). The ground energy per site has finite-size error \(O_S((1+\log n)^2/n^2)\). |
| [XLV](proof/45-curvature.md), [XLVI](proof/46-field.md) | The magnetization-sector minima are strictly convex for arbitrary positive bond strengths. In the homogeneous ring \(\delta_n(j)\to j\Delta(S)\) for each fixed positive integer \(j\). |
| [XLVII](proof/47-relative.md), [XLVIII](proof/48-spin-rate.md), [XLIX](proof/49-diameter.md), [L](proof/50-pinching.md) | The diameter spin correlation, twist curvature and ground-energy defects give the same exponential rate with the specified distance factors, including when it vanishes. Three one-size sufficient tests are in (L.2). The trace estimate (L.1) sharpens XXV. |

## Gaps, obstructions and checks

**Open.** The remaining obstacle to milestone 2 is control at fixed spins outside the large-spin argument. The estimates in the step lemma require an initial precision \(S/2\) sufficiently large after all fixed choices. Enlarging the ring alone does not make that precision large. The one-size tests in L, the tail test in LII, and the positive measure representation in XXI give no proof here that all remaining spins pass. For example XL falls short of the \(d^{-4-\epsilon}\) sufficient bound in LII. The sign in XIX gives no quantitative separation. The statement that the gap is positive for **every** integer spin remains open in this submission.

**Refuted approaches and corrections.** Each of the following has an argument or certificate with its precise scope.

* [XVIII](proof/18-obstruction.md) disproves a comparison of the gaps at two spins by a fixed factor uniformly over arbitrary positive bond strengths. Its dimer construction uses inhomogeneous bonds. The homogeneous comparison remains open.
* [XXII](proof/22-powers.md) disproves sufficiency of specified stability, sign and symmetry data alone for a lower bound on (XXI.8). [XXXV](proof/35-singlets.md) constructs real stable vectors orthogonal to the true ground vector with nonsinglet fraction tending to zero. No low-energy estimate on those examples is inferred.
* [XXX](proof/30-words.md) disproves a termwise positivity proposal for the translated neutral trace. **Computer-assisted (certified)** arithmetic in XXX.2 also locates nonreal zeros of five entire functions of the cosine of the spatial twist, including the unrestricted heat trace at spin one, circumference four, time three. This is an obstruction to a real-root argument in that variable.
* [XXXII](proof/32-diffusion.md) excludes a scalar differential representation with real principal part under the stated block and equivariance hypotheses. [XXXVI](proof/36-folding.md) classifies the site partitions permitting a positive matrix evolution with separated changes of basis. [LI](proof/51-kennedy.md) classifies product bases giving nonpositive off-diagonal entries after the displayed Kennedy–Tasaki unitary at integer \(S\ge2\). The allowed matrices are permutation equivalents of the Marshall matrix.
* [XXXVII.3](proof/37-matching.md) checks a sign error in [SAO, v2, p. 4, (12)–(13)] by an explicit two-singlet example. The prefactor in the physical basis there should be \((-1)^k\). This concerns the displayed formulas only.

**Review priorities.** My least certain part is the uniformity of the long comparison proof, particularly the joint estimates with hard tests in IX.2–3, the single-error estimate (X.4) and their use for a marked change in XI.3. Important checks are that neighborhoods pay for discontinuous factors only in joint products, that the leading constants of the diagonal contractions can be chosen before \(L\), and that both runs use the same thresholds. The sharper power of \(S\) also depends on the calibration in reference B. No machine proof of these steps is claimed. The shorter route invoking [C3] in XI.2 bypasses the separate higher-order classical derivation for milestone 1.

**Numerical.** [Report and reproduction instructions](report.md) and [the run log](reproduction.txt) accompany the scripts and text captures in [diagnostics](diagnostics/). The tests check signs, estimates, normalizations and intermediate constructions on small instances and simplified examples. They cannot establish the required uniformity in the iteration depth, volume or spin. Exploratory failed tests are identified in the corresponding sections or scripts. The only conclusions here requiring computer assistance concern particular negative examples in XXX. The checker tests the format only.

