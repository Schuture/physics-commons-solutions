# A transport estimate for quadratic matrix pencils

**Proved.** In the notation of [energy.md](energy.md), for the actual, mass-dependent spectra in all three problems, I obtain
\[
 \begin{aligned}
 |\{E\in[1/2,4]:\operatorname{dist}(E,Z)>\rho\}|
            &\le 2^{90} L\delta^2/\rho,\qquad \rho>0,\\
 \sum_{\lambda_c\in[\lambda_*,2\lambda_*]}w^2
            &\le 2^{95} L^2\delta^2 .                         \tag{Q1}
 \end{aligned}
\]
Here \(Z=\Sigma/\lambda_*\), \(\Sigma\) is the spectrum in \(\lambda\), the reference energy \(\lambda_*>0\) is arbitrary, \(L=\log_2(2/\delta)\), and \(0<\delta\le1/2\). This strengthens (E1)–(E2). It uses no estimates on angular transport. Instead, I extend the exterior-power argument of [separable.md](separable.md) §1. The added term quadratic in momentum cannot just be dropped over a fixed interval. I alter the complex parameter so that this term is accurate on the real interval of interest and decays at imaginary infinity. There is a price on the rest of the real line. After summing over the velocity cuts this price is only quadratic in the perturbations. Applying the calculation on short intervals keeps the weighted integral over those rays bounded independently of the approximation order.

All statements in §§1–5 are **proved**. I use the background in NOTES.md §§1–2 and the elementary matrix and disk arguments of separable.md §1.

## 1. The finite-dimensional estimate

Let \(D,V_0\) be any two real diagonal matrices of size \(m\), \(\|V_0\|\le 4\). Let \(B_0,B_1,B_2\) be Hermitian, and put
\[
 A(x)=D+2xV_0+x^2 I+B_0+xB_1+x^2 B_2,\quad
 U(x)=\exp(-iS A(x)),\qquad
 B_*^2=\sum_{j=0}^2 \|B_j\|_F^2 ,
\]
with Frobenius norms. If \(N\ge2\) is an integer and \(0<S\le 2^{2N}\), then
\[
     \int_{-1/2}^{1/2}\|[V_0,U(x)]\|_F^2\,dx
                \le 2^{38} S N B_*^2 .                       \tag{Q2}
\]
In particular the constant does not depend on \(m\) or the spacings of the diagonal entries. The scalar quadratic term makes no contribution to the commutator norm and we omit it when approximating the evolution.

I first prove the local version, with \(B_0+xB_1+x^2B_2\) replaced by \(B_0+(x/N)B_1+(x/N)^2 B_2\) and upper bound \(2^{34} S B_*^2\). In the calculation through (Q8) the three matrices refer to this local version.

### 1.1. A change of parameter

In the upper half-plane take
\[
 w=\frac{z}{1+\sqrt{1-z}\sqrt{1+z}},\quad
 a=(1-1/N)^2,\quad
 g(z)=z+\frac{w}{1+a w^2},\qquad
 h(z)=g(z)(1-(-w^2)^N)^2,                                    \tag{Q3}
\]
where the square roots have positive real part. Here \(w\) is local notation, unrelated to gap width. The product of the two square roots has positive real part, as their arguments have opposite signs and absolute values less than \(\pi/2\). We have \(z=2w/(1+w^2)\), and \(w\) belongs to the upper half of the open unit disk. Indeed this holds on the positive imaginary axis, and exit across the diameter or the unit circle would give a real \(z\). In particular
\[
             \operatorname{Im}g
    =\operatorname{Im}z+\frac{(1-a|w|^2)\operatorname{Im}w}{|1+a w^2|^2}>0.
\]
All three functions have continuous limits on the finite real line. As \(|z|\to\infty\) in the closed half-plane, \(w\to i\), \(1+w^2=2w/z\), \(g=z+O_N(1)\), \(h=O_N(1/|z|)\), so \(h\) is bounded on this half-plane.

On \([-1,1]\) the functions are real. On \([-1/2,1/2]\) one has \(|w|\le.27\), \(1\le g'\le2\) by differentiating \(2w/(1+w^2)\), and \(|g|\le1\). The image interval contains \([-1/2,1/2]\). On this short interval,
\[
      |h-g|+|h^2-g^2|\le16\cdot 2^{-2N}.
\]
For example \(|(-w^2)^N|\le 2^{-2N}\), so \(|h-g|\le3\cdot 2^{-2N}\), \(|h|\le2\).

On the remaining rays of the real line the key cost is
\[
       \int_{|z|>1}\frac{|h(z)/N|^2+|h(z)/N|^4}{\operatorname{Im}g(z)}
                                \,dz\le2^{20} .              \tag{Q4}
\]
In fact, \(w=e^{i\theta}\) with \(\cos\theta=1/z\), \(\sin\theta>0\). Writing \(b=|z|\), the identity \(|1+a w^2|^2=(1-a)^2+4a/b^2\) gives
\[
 \operatorname{Im}g\ge \frac{\sqrt{1-b^{-2}}}{4(1/N+N/b^2)},\qquad
 |g|\le2b,\qquad |h|\le8\min(b,N^2/b).
\]
For the last inequality use \(|1-(-w^2)^N|\le\min(2,N|1+w^2|)\). On \(1<b\le N\) the integrand is bounded by \(2^{16}/(N\sqrt{1-b^{-2}})\), with integral at most \(2^{16}\) since \(\int_1^N(1-b^{-2})^{-1/2}db=\sqrt{N^2-1}\). On \(b>N\) use \(2^{16}(N^2/b^2+N^4/b^4)/N\) and integrate. This gives (Q4) on summing both sides.

## 2. The minors and the price of the outer rays

Order the diagonal \(v_i\) of \(V_0\) nonincreasingly. At a cut \(v_k>v_{k+1}\) put \(J=\{1,\ldots,k\}\), using subscript \(J\) for a principal submatrix. Define
\[
 \begin{split}
 H(z)&=D+B_0+2g(z)V_0+(h(z)/N) B_1+(h(z)/N)^2 B_2,\\
 F_k(z)&=\exp(iS\operatorname{tr} H(z)_J)
                        \det\big(\exp(-iS H(z))\big)_J .
 \end{split}
\]
For precision the determinant acts on the principal submatrix. Write \(P=\operatorname{Im} H(z)=(H-H^*)/(2i)\), \(b=\operatorname{Im}g(z)\), and \(\mu_i\) for the eigenvalues of \(P\) in decreasing order. The exterior-power calculation in separable.md §1 gives
\[
       \log |F_k|\le S d_k,\qquad
       d_k=\sum_{i\le k}\mu_i-\operatorname{tr}P_J\ge0.          \tag{Q5}
\]
Indeed on the \(k\)-th exterior power the largest eigenvalue of the imaginary part after scalar subtraction is \(d_k\), by diagonalizing \(P\). Nonnegativity also follows from evaluating on the unit wedge \(e_J\). Integrate the bound on the derivative of the squared norm. In particular \(F_k\) is bounded on the upper half-plane for fixed data. To see this, the term \(2b V_0\) alone has zero excess since \(b\ge0\), and adding the rest changes the excess by at most \(2k\|P-2b V_0\|\), bounded by (Q3).

For \(b>0\) the weighted sum satisfies an exact identity,
\[
 \begin{split}
 \sum_{k<m}(v_k-v_{k+1})d_k
      &=\sum_i v_i(\mu_i-P_{ii})\\
      &=\frac{\|P-2bV_0\|_F^2-\sum_i(\mu_i-2bv_i)^2}{4b}\\
      &\le \frac{(|h/N|^2+|h/N|^4)B_*^2}{4b}.                    \tag{Q6}
 \end{split}
\]
The first equality telescopes using equality of the two total traces. The second follows by expansion and \(\operatorname{tr}P^2=\sum_i\mu_i^2\). The last is Cauchy–Schwarz. Thus the possible positive boundary logarithms on the two outer rays are integrable for every strict cut.

At imaginary infinity one has
\[
       \lim_{y\to\infty}-2y\log|F_k(iy)|
            =S\sum_{i\in J,j\notin J}
                      \frac{|(B_0)_{ij}|^2}{v_i-v_j}.            \tag{Q7}
\]
Here are details for the variation from (A2). In the exterior calculation the top left entry is exactly zero after the trace subtraction. The off-diagonal column and row tend to \(b_0\) and \(b_0^*\), the single replacement entries of \(B_0\) and their adjoints. The complementary block equals \(-2iyD_0+C_y\), with \(D_0\) diagonal of velocity losses, bounded below by \(\gamma=v_k-v_{k+1}>0\). The matrices \(C_y\) stay bounded for the fixed data because \(g(iy)-iy\) is bounded and \(h(iy)\to0\). Thus its evolution for \(u\ge0\) has norm at most \(\exp(-y\gamma u)\) once \(y\) is large. With row and column \(r_y,c_y\), the first coordinate of the system starting at \(e_J\) has
\[
 a_y'(s)=-\int_0^s r_y\exp((-2yD_0-i C_y)u)c_y\, a_y(s-u)\,du,\qquad a_y(0)=1 .
\]
The uniform bound on \(|a_y'|\) by \(O(1/y)\sup_{[0,S]}|a_y|\) first implies \(\sup|a_y|\le2\) for \(y\) sufficiently large and then \(a_y\to1\) uniformly. Rescaling \(u\) by \(y\) and using the exponential majorant gives \(ya_y'(s)\to-b_0^*D_0^{-1}b_0/2\) for \(s>0\). Integrating over time gives (Q7), since \(a_y(S)=F_k(iy)\).

Apply the half-plane inequality of separable.md §1 to \(F_k\) divided by a constant upper bound. Restore that constant using the unit mass of the kernel. The real logarithm is nonpositive on \([-1,1]\). Multiply by \(\pi y\) and use \(y^2/(z^2+y^2)\uparrow1\) on the real line. The positive part on the outer rays is integrable by (Q4)–(Q6), so (Q7) gives
\[
     -\int_{-1}^{1}\log |F_k(z)|\,dz\le
       \frac{\pi S}{2}\sum_{i\in J,j\notin J}
                          \frac{|(B_0)_{ij}|^2}{v_i-v_j}
              + S\int_{|z|>1}d_k(z)\,dz .                       \tag{Q8}
\]
For real \(|z|\le1\) the matrix \(U_0=\exp(-iS H(z))\) is unitary. Its sum of squared entries across the cut, counting both directions, is at most \(-4\log|F_k|\) by the singular-value argument in (A1). Weight by \(v_k-v_{k+1}\) and sum. The sum for a fixed pair yields \(|v_i-v_j|\), cancelling the denominator in the first term. For the second use (Q6), (Q4). We obtain
\[
   \int_{-1}^1\sum_{ij}|v_i-v_j|\, |(U_0)_{ij}|^2 dz
                         \le 2^{22} S B_*^2 .
\]
For the commutator square use \(|v_i-v_j|\le8\). Change variables to \(x=g(z)\) on the short interval of §1.1, at cost at most two. There, after dropping \(x^2 I\), replacing \(H(z)\) by the true local matrix costs at most \(16 S 2^{-2N} B_*\) in the Frobenius norm of the evolution, by differentiating a product of the two unitary evolutions. The commutator error costs at most eight times this, and \(S^2 2^{-4N}\le S\). Squaring and adding proves the local version.

To pass to (Q2), subdivide \([-1/2,1/2]\) into \(N\) equal intervals. On the one centered at \(c\), use \(x=c+u/N\). Apply the local version in \(u\) with time \(S/N\), unchanged \(V_0\), and
\[
 \widetilde D=N(D+2c V_0),\qquad
 (\widetilde B_0,\widetilde B_1,\widetilde B_2)
      = N(B_0+cB_1+c^2B_2,\ B_1+2cB_2,\ B_2).
\]
This reproduces the original evolution up to a scalar phase. The sum of the three new squared Frobenius norms is at most \(9 N^2 B_*^2\) by Cauchy–Schwarz. The time and the change of variable each give a factor \(1/N\). Thus each interval costs at most \(9\cdot 2^{34} S B_*^2\), proving (Q2) on summation.

## 3. Compressing on a fixed set of momentum labels

For \(\delta\ge2^{-30}\), (Q1) follows from the interval length, \(0\in Z\), and disjointness of the gaps, as in energy.md §1. Suppose \(0<\delta<2^{-30}\), and work in coordinates \(x'=\sqrt{a\lambda_*}\,x_{\rm physical}\), using \(a,M=1+eV\) of NOTES.md §1. In this section \(x\) denotes a real momentum shift in \([-1/2,1/2]\). At each \(k\) in a reciprocal cell fix the finite list \(|p|\le4\), \(p=k+n\) with \(n\) a reciprocal vector. The shifted momentum is \(\xi=p+x{\bf e}_1\). Write \(m\) for the length of the list in the scalar case and three times that length for Maxwell. If \(b_d\) denotes the volume of the unit ball, then \(\int m\,dk\le192 b_d\).

Let \(M_c\) be the compression of the mass to the list, \(D_x\) diagonal with entries \(|\xi|^2\), and, for Maxwell, \(C_x\) the Hermitian block matrix with blocks \(i\xi\times\). Take
\[
 A(x)=
 \begin{cases}
 M_c^{-1/2}D_x M_c^{-1/2}, &\text{scalar},\\
 D_x+C_x(M_c^{-1}-I) C_x, &\text{Maxwell}.
 \end{cases}                                                   \tag{Q9}
\]
In the vector case \(D_x\) has the threefold repetition. The physical part of this finite problem is the full scalar space or the transverse vector space at each \(\xi\ne0\). In Maxwell the other modes are free longitudinal modes with eigenvalues \(|\xi|^2\). The physical part has the same nonzero spectrum as \(M_c^{-1/2}C_x^2 M_c^{-1/2}\), by interchanging the factors \(C_x M_c^{-1/2}\) and its adjoint. A zero momentum can be ignored on a null set, or counted as two transverse and one longitudinal zero modes.

These are quadratic pencils of §1 with \(D=D_0,\ V_0=\operatorname{diag}(p_1)\) with the corresponding multiplicity. They have
\[
   \|B_j\|\le2^8\delta,\quad B_*^2\le 2^{18}m\delta^2,\qquad
   \|A-D_x\|,\ \|A'-D_x'\|,\ \|A''-2I\|\le2^9\delta.           \tag{Q10}
\]
Indeed \(\|M_c^{-1/2}-I\|,\|M_c^{-1}-I\|\le2\delta\), the three free coefficients have norms at most \(16,8,1\), and the two curl coefficients have norms at most \(4,1\).

For
\[
  2^{34}\delta^2\le t\le128\delta,\qquad
  G=\{E\in[1/2,4]:\operatorname{dist}(E,Z)>8t\},
\]
every physical eigenvalue in (Q9) has distance at least \(t\) from any \(E\in G\) for almost every \(k\) and every shift \(x\). In detail, the full electric or scalar operator \(A_{\rm free}-E M\) has lower norm bound \((1-e)8t\), by the inverse identity in NOTES.md §1. Any additional electric zero is harmless since \(8t<1/2\). Pass to almost every fibre, first for each fixed shift and energy by testing finite rational vectors on arbitrary measurable sets and using diagonal graph density. On the complementary labels \(|\xi|>3.5\) the free shifted kinetic operator minus \(E\) has inverse of norm at most two, also on longitudinal modes. Its compression after adding the perturbation has inverse of norm at most four. Cancelling the complementary output as in (S3) costs at most \(4(4e)^2\) in the lower bound. Congruence of the retained block by \(M_c^{-1/2}\) divides the resulting bound by at most \(1+e\). This proves the assertion by (Q9). Take countable dense sets of shifts and energies in \(G\) and use continuity of the retained self-adjoint matrices, using the electric matrix for Maxwell before identifying the nonzero eigenvalues.

## 4. The velocity cost in a gap

Use \(E\in G\) and let \(f\) be a real \(C^2\) pressure function with \(0\le f'\le1\), \(f'=1\) up through \(E-t\), \(f'=0\) from \(E+t\), and \(0\le-f''\le1/t\). One can take \(f'\) on the intervening interval to be \(1-3s^2+2s^3\) with \(s=(y-E+t)/(2t)\). Write
\[
      K(\lambda,\mu)=\frac{f'(\lambda)-f'(\mu)}{\mu-\lambda},
      \qquad K(\lambda,\lambda)=-f''(\lambda).
\]
Then \(0\le K\le1/t\). For an orthonormal eigenbasis \(u_j\) of \(A(x)\), eigenvalues \(\lambda_j\), the first and second \(x\)-derivatives of \(\operatorname{tr} f(A(x))\) are
\[
 \begin{split}
       &\operatorname{tr} f'(A) A',\\
       &\operatorname{tr} f'(A) A''-
        \sum_{j,l} K(\lambda_j,\lambda_l)
                        |\langle u_l,A'u_j\rangle|^2 .         \tag{Q11}
 \end{split}
\]
For a polynomial this follows by the product rule and cyclicity, using the finite geometric sum of monomials for a divided difference. Approximate \(f''\) uniformly on a compact interval containing the spectra and integrate the approximating polynomials twice with matched integration constants. For example the Bernstein polynomials on the rescaled interval converge uniformly by uniform continuity and the binomial variance bound \(1/(4n)\) at degree \(n\), splitting the average into distances below and above any fixed positive number. This yields uniform convergence of \(f,f',K\), hence of both derivative formulas. This proof includes repeated eigenvalues.

In Maxwell subtract the function \(\sum_p f(|\xi|^2)\) for the longitudinal part from the trace. Write \(\mathcal P(x)\) for the resulting pressure, with no subtraction in the scalar case. Choose the eigenbasis split into physical indices \(T\) and longitudinal indices when present. Between longitudinal vectors the derivative of \(C_x(M_c^{-1}-I)C_x\) vanishes by the product rule, since \(C_x\) kills those vectors. Thus the longitudinal-longitudinal double sum in (Q11) cancels exactly with the one for the subtracted function. Between longitudinal and transverse vectors \(D_x'\) vanishes. Terms with precisely one longitudinal index therefore cost at most \(\|A'-D_x'\|_F^2/t\) in total. In the first trace of the second formula all free longitudinal terms cancel, leaving at least \(2N_T-2^9\delta m\), with \(N_T\) the physical count below \(E\). For two physical indices \(K\) vanishes unless they straddle \(E\), in which case it equals \(1/|\lambda_j-\lambda_l|\).

Set
\[
        \mathcal F(k,x,E)=
             \sum_{j,l\in T} K(\lambda_j,\lambda_l)
                           |\langle u_l,V_0 u_j\rangle|^2.
\]
As \(D_x'=2(V_0+xI)\), (Q10) and (Q11) imply
\[
        \mathcal P''(x)\ \ge\
              2N_T-2^9\delta m-8\mathcal F
                         -2^{19}\delta^2 m/t .                  \tag{Q12}
\]
The last bound uses at most twice the sum of the squares of *all* entries of \(A'-D_x'\). All spectral sums used here are basis-independent on the specified subspaces and measurable. One can equivalently take traces with the measurable physical projection and approximate the divided difference as above.

We give the two integrated estimates needed in (Q12),
\[
        \int N_T\,dk\ge b_d/8,\qquad
        \left|\int \mathcal P'(x)\,dk\right|\le2^{21}\delta b_d .
                                                                   \tag{Q13}
\]
For the first take the free physical subspace with \(|\xi|^2<E-2^{10}\delta\), which for all its momenta belongs to the list, and use (Q10) and dimension comparison. Unfolding gives at least \(b_d(1/4)^{d/2}\). For the second, replace \(A'\) by \(D_x'\) at cost \(2^9\delta m\). In this trace compare each diagonal entry of \(f'(A)\) with \(f'(|\xi|^2)\). Their absolute difference is at most
\[
        \min\left(1,\frac{(2^{10}\delta)^2}{(|\xi|^2-E)^2}\right).
\]
Indeed when the bound is less than one, only spectral points a distance at least \(\big||\xi|^2-E\big|-t\ge\big||\xi|^2-E\big|/2\) from the free diagonal value can contribute. Expand the corresponding basis vector in the eigenbasis and use its residual \(2^9\delta\). After the comparison the free trace integrates to zero by oddness, including the longitudinal subtraction, since all contributing momenta lie in the list. To integrate the error use \(\|D_x'\|\le9\), multiplicity at most three and the radial density \((d/2)y^{d/2-1} b_d\le7b_d\) for \(0\le y=|\xi|^2\le4.5^2\). The integral of the displayed minimum on the whole \(y\) line is \(4\cdot2^{10}\delta\). This proves (Q13).

Integrating (Q12) in \(k,x\), the error terms after integration and division by \(b_d\) cost at most
\[
          2^{22}\delta +192(2^9\delta+2^{19}\delta^2/t)<1/8
\]
including the boundary derivative. Thus, with slack,
\[
              \int_{-1/2}^{1/2}\!\int \mathcal F(k,x,E)\,dk\,dx
                            \ge b_d/128 .                        \tag{Q14}
\]

## 5. Integrating the test

Integrate (Q14) over \(G\). At fixed \(k,x\), the integral over \(G\) of the physical kernel \(K(\lambda_j,\lambda_l)\) in \(\mathcal F\) is at most one and vanishes unless \(|\lambda_j-\lambda_l|\ge2t\). Indeed the admissible energies must lie between these two eigenvalues, with distance at least \(t\) to each. For all indices with this separation, the average of \(2(1-\cos(S(\lambda_j-\lambda_l)))\) on \(0\le S\le1/t\) is at least one. Therefore the resulting upper bound on the integrated right-hand cost is the average of
\[
       \int_{-1/2}^{1/2}\!\int
                   \|[V_0,\exp(-iS A(x))]\|_F^2\,dk\,dx .
\]
This follows by writing the commutator in the eigenbasis and including all longitudinal terms as nonnegative terms.

Take \(N=\lceil L\rceil\le2L\). The times satisfy \(S\le\delta^{-2}\le2^{2N}\). By (Q2) and (Q10) the integral is at most \(2^{64} S N\delta^2 b_d\), since \(2^{38+18}\cdot192\le2^{64}\). Consequently
\[
                      |G|\le2^{71} N\delta^2/t .
\]
Take \(t=\rho/8\). If \(t<2^{34}\delta^2\), the interval length alone suffices for (Q1). If \(t>128\delta\), there are no such energies by the inverse argument of (1) at the chosen probe, which gives distance at most \(4e/(1-e)\) in the coordinates of \(Z\), as in energy.md §3. This proves the first part of (Q1).

For the second, a gap of scaled length \(l\) contributes \(l^2/4\) to the integral of \(\operatorname{dist}(E,Z)\) over the gap. Those with the specified midpoints have \(w\le l\) and for \(\delta<2^{-30}\) are contained in the stated interval by (1). Integrate the first estimate from \(\rho=\delta^2\) to 4 and use the interval length below \(\delta^2\), as in energy.md §1. This gives the asserted constant.

## 6. Checks and limits

**Numerical.** The script check_quadratic.py and its recorded output test the map and approximation, the integrable boundary cost, the cut sum, imaginary limit and subdivision into short intervals, the harmonic estimate, scalar and vector pencils, longitudinal cancellation, and a second trace variation. In an initial test,
computing a minor of a growing matrix exponential numerically gave an apparent violation of (Q5). In complex arguments I now compute the normalized exterior-power entry directly. The exact trace identity in (Q6) is tested separately because the excess can be small compared with the terms being subtracted. The tests include rounding tolerances.

**Heuristic / failed approaches.** The argument at imaginary infinity in (A2) alone does not apply to a general quadratic pencil. Even when \(\operatorname{Im} z^2=0\), the large real off-diagonal part of \(z^2 B_2\) invalidates the damping estimate used there. The cutoff in (Q3) makes the added terms vanish at infinity. Without subdividing the real interval, the cost in this method would be a fourth power of the logarithm. The subdivision brings this down to a single logarithm in (Q2). I have not shown whether the remaining loss is necessary. The energy-average result does not give a pointwise improvement on (R1).

**Sources.** As in the proofs cited above, only the operator prerequisites listed in NOTES.md §6 are used from outside. The finite-dimensional arguments are given here and in separable.md §1.
