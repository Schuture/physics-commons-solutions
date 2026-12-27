# One disorder sample and a continuum of drives

**Proved.** In the original two-layer example of Theorem P one can make the all-time assertion simultaneously in the kick for a single sample, with an exceptional set of Hausdorff dimension zero. The same method allows joint variation of the strengths and the exponent in the disorder law. The exceptional set then has codimension at least one in Hausdorff dimension. On compact subsets covering the other parameter values, the limiting spin averages admit smooth extensions as operators, with localized derivatives of every fixed order. This is a statement about restrictions to sets. It does not imply differentiability on an open neighborhood of a typical parameter.

The main inputs from the other notes are the finite-dimensional estimate (Q3) of [RATES](RATES.md), simplicity and the trace estimate (W10)–(W11), (P10), and, for high density at small kick, the finite-box result of NOTES §2. The proof uses no multiscale diagram theorem.

## 1. Parameterization and theorem — **proved**

Draw independent \(h_j^0\) uniform on \([-\pi,\pi]\), and independently draw iid uniform \(v_e\) on \((0,1)\) on the bonds. The same sample is used throughout. Set
\[
 \zeta_e=-\log v_e,\quad
 A_e(s)=\exp(1-\exp(s\zeta_e)),\quad
 J_e=\lambda A_e(s),\qquad
 0<\lambda<1,\quad 1<s<\infty,\quad 0<g_j=g<1.                  \tag{Z1}
\]
Thus \(Y_e=\exp(s\zeta_e)\) has upper tail \(y^{-1/s}\) for \(y\ge1\). The transformation \(s\leftrightarrow\alpha=1/s\) is smooth and bi-Lipschitz on each compact subinterval of its domain. Take \(h_j=h_j^0\), or allow in addition
\[
       h_j=h_j^0+\sum_{\nu=1}^k c_{j\nu} u_\nu,\qquad
       |u_\nu|<1,\qquad \sum_\nu |c_{j\nu}|\le 1,                \tag{Z2}
\]
with any fixed finite \(k\) and deterministic real profiles. This includes a common field bias, or variations at any fixed finite set of sites.

Choose in advance any of \(g,\lambda,s,u_1,\ldots,u_k\) to be free, fixing the other parameters in their indicated ranges. Let \(d\ge1\) be the number of free variables and write \(p\) for their vector. All probabilities below are on the *one* draw of the primitive disorder. The thermodynamic system always has the exact gates of NOTES §1 with (Z1)–(Z2).

**Theorem Z.** Almost surely there is a set \(\mathcal N\) of parameters of Hausdorff dimension at most \(d-1\) such that for **every** \(p\notin\mathcal N\) in this parameter domain the following hold.

1. The conclusions (P2) hold simultaneously at every site, with mutually commuting exactly invariant norm limits \(T_j\). The memory is positive definite on the space of finite linear combinations of \(Z_j\), as in (M1). Each \(T_j\) has spatial tails \(C_j\exp(-c r^b)\) in operator norm for each \(1<b<s\). The scalar autocorrelation mean has error \(O_j(1/N)\) from \(\mathcal M_j\).
2. For sufficiently small \(g\), the **upper density** and simultaneous spin conclusions of (P3)–(P4) hold. In particular the exceptional sites have upper density at most \(C(1+\log(1/g))g^{1/8}\). At general \(0<g<1\), independent exactly conserved signs with \(\tau(Z_j\,{\rm sgn}\,T_j)\ge c_*>0\) exist on a set of positive lower density. Density here and below is on centered intervals. The assertions about independent signs include a common trace-preserving automorphism mapping the indicated original spins to their signs. Both actions have the spatial tails of CURVATURE §6, with a fixed initial radius in the general-kick case. Constants for these density and spin bounds can be chosen uniformly on compact \(s\)-intervals, also as \(g\downarrow0\), using any fixed \(1<b<\inf s\) there. The selected sites can depend on \(p\).
3. The remaining parameters are covered by countably many compact sets in the parameter domain on which all \(T_j\) and all \(\mathcal M_j\) admit \(C^\infty\) extensions. More precisely a compact set can include points removed for a different assertion, and the extensions agree with the physical quantities on the whole compact set for this assertion. All fixed-order partial derivatives of these extensions on the compact set have spatial tails as in part 1 for the operator quantities, with constants allowed to depend on the compact set, order and site. The exponent \(b\) can be prescribed locally as in part 2. In particular the memory of each fixed spin is bounded below by a positive number on each such compact set.

In dimension one the exceptional set has dimension zero. The theorem applies, for example, to any **prescribed** fixed \(\lambda,s\) and a variable kick. The conclusion for this slice uses a separate application of the theorem. Dimension at most two of a set in a three-dimensional parameter space would not alone suffice. The elementary definition of the dimension bound used here is that, for each \(z>d-1\), the set has covers of arbitrarily small mesh with arbitrarily small sum of the \(z\)-th powers of the diameters. Countable unions preserve this by allocating geometric fractions of the desired sums. For a fixed parameter, including any value specified in advance, Theorem P and (P3) also give the probability statements at that parameter. The dimension theorem is not a claim of an empty exceptional set.

## 2. A covering estimate — **proved**

Work on any fixed closed parameter rectangle \(D\) of positive side lengths, inside the parameter domain. Constants in this section may use \(D,d\). Let \(0<\delta<1\). Among the closed grid cubes of side \(\delta\) meeting \(D\), the number meeting the zero set of a nonzero real polynomial of degree at most \(m\), \(m\ge1\), is at most
\[
                         C_d (m+1)^d \delta^{1-d}.                 \tag{Z3}
\]
One may work throughout in a slightly larger fixed cube. In dimension one use the root count, allowing both cubes at a grid point. Induct on dimension. On the coordinate hyperplanes of the grid orthogonal to a given axis the restricted polynomial is identically zero for at most \(m\) positions, by testing a nonzero coefficient in the remaining variables. These facets cost \(O_d(m\delta^{1-d})\) cubes. On the other \(O_d(1/\delta)\) hyperplanes apply induction to the restricted polynomial, counting the at most two full cubes per facet. This accounts for all cubes where a zero meets the boundary.

For a remaining cube with an interior zero the boundary is connected (\(d\ge2\)) and has strictly one sign. There is a strict gap between the value at the zero and the boundary values. Perturb the polynomial \(P\) by \(\epsilon\sum_{i=1}^d x_i^{m+1}\) with nonzero real \(\epsilon\) so small that all these gaps persist. There are finitely many cubes for this grid. In each such cube the perturbed polynomial attains a minimum or maximum in the interior. There are at most \(m^d\) distinct critical points. Indeed the derivative equations express each \(x_i^m\) as a polynomial of lower total degree. On their common solutions every polynomial reduces by decreasing total degree to a linear combination of monomials with all exponents below \(m\). On any finite set of distinct solutions all functions can be interpolated by polynomials, since for each point one can multiply linear functions vanishing at the other points and nonzero at this point, and normalize. Thus every such set has size at most \(m^d\). This completes the induction.

If a measurable set \(F\) in \(D\) of \(d\)-volume \(v\) is given by Boolean operations on polynomial sign tests of total degree sum at most \(M\), it and its closed \(\delta\)-neighborhood can be covered by at most
\[
            C_d(1+M)^{d+1}\delta^{1-d}+C_d v\delta^{-d}           \tag{Z4}
\]
cubes of diameter \(C_d\delta\). Discard identically constant tests and include the faces of \(D\). A cube not meeting any of the zeros has constant truth values on it. Thus if it meets \(F\) it costs its full volume, and (Z3) bounds the rest. Enlarging the cubes by a fixed factor covers even the indicated neighborhood.

In particular suppose \(F_l\) have \(v_l\le e^{-L_l}\), \(\log(2+M_l)=o(L_l)\), and \(\sum_l e^{-c L_l}<\infty\) for every \(c>0\). Put \(\delta_l=e^{-L_l/2}\). Then even the limsup of the \(\delta_l\)-neighborhoods has dimension at most \(d-1\), by applying (Z4) at all \(l\) above an arbitrary cutoff and summing with the power \(z>d-1\). For random sets in this proof it suffices that every **fixed** \(p\) belongs to \(F_l\) with probability at most \(C e^{-2L_l}\). Indeed integrate over \(D\) and apply Markov's inequality. Almost surely \(v_l\le e^{-L_l}\) for all sufficiently large \(l\). All the test sets used below are jointly measurable by their finite constructions.

## 3. Rational approximants of the physical periods — **proved**

Fix a compact range \(s_0\le s\le s_1\) with \(s_0>1\), allowing a fixed \(s\) as well. Fix
\[
                         1<a<b<s_0,\qquad \theta=1-b/s_0>0 .
\]
Take dyadic \(R\), with cut edges chosen by
\[
                   A_e(s_0)\le\exp(-(2R)^b).                      \tag{Z5}
\]
All the partitions are independent of the free parameters. The marks at \(s_0\) satisfy (P1) with exponent \(1/s_0\), and \(A_e(s)\le A_e(s_0)\) throughout. Each component is finite almost surely. Its length at a prescribed site exceeds \(R\) with probability at most \(C e^{-c R^\theta}\), by the run bound of CURVATURE §4. For a successful length test the component and its inputs can be read within distance \(R+1\). Length tests hold eventually at every \(j\) with \(|j|\le R^5\) simultaneously, by summing the union bound over \(R\). We use only sufficiently large \(R\) in the following approximations.

At scale \(R\) use the two-layer period of each component with rational approximants to its gates. The approximants are exactly unitary for real parameters, with the same on-site axes and Ising bonds, and errors per gate at most
\[
                             \exp(-(3R)^b)                        \tag{Z6}
\]
in operator norm. The \(h_j^0\) phase factor is kept exactly at each site. Every matrix element of each remaining gate is rational in the parameters, with a common denominator per gate nonvanishing on the rectangle, and degrees bounded by a fixed power of \(R\), uniformly in the realization. All the approximants use only their own input data and deterministic bounds.

Here are details ensuring this degree bound even though the factors \(\lambda A_e(s)\) in the physical bonds can have unrelated frequencies.
* When \(\zeta_e>C_b\log R\) approximate the amplitude by zero. For \(C_b\) large enough the error is at most \(\exp(-(6R)^b)\) uniformly. Otherwise map \(x\in[-1,1]\) to \(s\) by the affine formula \(s=s_c+\ell x\) for the indicated compact interval. For \(x=(w+w^{-1})/2\) and \(\rho^{-1}\le |w|\le\rho\) with \(\rho=\exp(c/\log R)\) and \(c>0\) sufficiently small, \(|\zeta_e\operatorname{Im}s|<\pi/2\). Thus \(\operatorname{Re}\exp(s\zeta_e)\ge0\), and the modulus of \(A_e\) is at most \(e\). The Laurent coefficients at orders \(\pm j\) are bounded by \(e\rho^{-j}\), \(j\ge0\), by the contour formula. They are real and symmetric under sign reversal of the order. Truncation at degree \(m\) therefore gives a real polynomial in \(x\) of degree at most \(m\) with error at most \(2e\rho^{-m}/(\rho-1)\). Use \(w^j+w^{-j}=2x(w^{j-1}+w^{1-j})-(w^{j-2}+w^{2-j})\). A sufficiently large \(m=O(R^b\log R)\) gives error at most \(\exp(-(6R)^b)\). For fixed \(s\) its value can just be used exactly.
* All real input angles \(x\) other than \(h_j^0\) now have modulus at most \(1+o(1)\). Approximate \(\tan(x/2)\) by its real Taylor polynomial \(q(x)\) of degree \(O(R^b)\) with uniform error \(\le\exp(-(5R)^b)\). For example the function is holomorphic on \(|x|\le2\), since the nearest zeros of \(\cos(x/2)\) are at \(\pm\pi\), so the geometric remainder bound from the coefficient contour suffices. For an involution \(P\) replace \(e^{-ixP}\) by
\[
        (1-iqP)(1+iqP)^{-1}
           =[(1-q^2)1-2iqP]/(1+q^2).
\]
  This is the exact unitary at real angle \(2\arctan q\). The error in the angle is at most twice that in the tangent variable, in addition to any earlier angle error. These errors give (Z6) for large \(R\), also in effective real angles. The factor of \(h_j^0\) and the rotation of the bias in (Z2) commute.

In particular all approximated transverse kicks are below a fixed ceiling \(g_{\max}<\pi/2\) for \(0<g<1\). Denote the cut, approximated dynamics by \(\alpha_R\) in this appendix only. For fixed finite times it converges on each local observable to the true dynamics, since every fixed finite set eventually has no cuts and the finite light cone uses just finitely many gates. This convergence is even uniform on the rectangle for that time and observable.

On a new component of size at most \(R\) the new period differs from the product of the old component periods by at most
\[
                             C R e^{-R^b} .                       \tag{Z7}
\]
Indeed the restored bonds obey (Z5) at \(R/2\), and all other changes cost (Z6) at either \(R\) or \(R/2\); use \(3/2>1\) and telescope the gates. Only the **comparison** uses approximants. In particular none of the conclusions requires that the physical spectrum have a spacing comparable to (Z6).

## 4. Finite tests and passage to all times — **proved**

Write \(S_{j,N,R}\) for the spin means, \(T_{j,R}\) for their norm limits, under \(\alpha_R\). In a component of \(n\le R\) sites let \(U\) be the approximated period, \(D_*=2^n\), \(\mathcal A(O)=U^*O U\). Require simple spectrum of \(U\). At simple spectrum put
\[
 K_{j,R}=(1-\mathcal A)^{-1}(Z_j-T_{j,R})
\]
with zero diagonal in the eigenbasis. In addition to simplicity test
\[
 \|K_{j,R}\|_{\rm HS}\le e^{R^a},\qquad
                    |\tau(U Z_j)|\ge e^{-R^b/16}.                \tag{Z8}
\]
The norm is unnormalized. On the length test, at any **fixed** \(p\), conditional on the marks, simplicity holds almost surely by (W10)–(W11). The field of the probe remains a rightmost factor \(e^{-ih_j^0 Z_j}\). By (Q3) and the column formula following it,
\(\mathbb E_h\|K_{j,R}\|_{\rm HS}\le C 4^R\), since the Hilbert–Schmidt norm is at most the sum of the column norms. By (P10) the negative fourth-root moment for the trace is at most \(C^R\). Thus the probability of a failed field test at this site and scale, including simplicity, is at most
\[
                 C4^R e^{-R^a}+ C^R e^{-R^b/64}.                 \tag{Z9}
\]
No union over uncountably many parameters is used in this probability bound.

For clarity, the field tests here refer to the *actual values* of polynomial signs in parameter space for a given sample. Indeed \(\mathcal A\) has entries with common denominator and degrees at most \({\rm poly}(R)\) on any component passing the length test, by products of gates and their conjugates. Consider the rational pencil
\[
            y[1-(1-y)\mathcal A]^{-1} Z_j .                     \tag{Z10}
\]
Its determinant denominator vanishes to order equal to the dimension of the kernel of \(1-\mathcal A\) at \(y=0\). That dimension is the sum of the squared multiplicities in \(U\) by diagonalization. Thus simplicity is tested by nonvanishing of the coefficient of \(y^{D_*}\) in that denominator, using the determinant before any cancellations. At a simple point the constant and linear coefficients in (Z10) are \(T_{j,R},K_{j,R}\), by evaluating at the eigenvalue ratios. They are obtained by adjugate and division of the first two pertinent coefficients, of orders \(D_*,D_*+1\), in numerator and denominator. Clearing the entry denominators in the determinant of size \(D_*^2\) shows that all these entries are rational with common denominators and degree at most \(e^{C R}\). The tests (Z8) are polynomial sign tests by squaring moduli and clearing real denominators by squared moduli too. This also works for the real and imaginary parts of entries, for sums and differences between consecutive boxes with identity extensions, and for any of their partial derivatives of order at most \(R\). Repeated quotient differentiation at worst doubles the degrees at each step. The degree sum over the sites \(|j|\le R^5\), over all matrix entries and over these derivatives is still at most \(e^{C'R}\), because \(d\) is fixed.

Use §2 on the union over these sites of simplicity and (Z8) failures with lengths successful. The bound (Z9), after summing this polynomial number of terms, allows \(L_R=cR^a\). Since \(a>1\), almost surely, outside a set of parameters of dimension at most \(d-1\), all these tests and the length tests pass for all sufficiently large \(R\). We will enlarge the exceptional set in §§5–6.

At any such \(p\) and fixed \(j\), for every sufficiently large scale,
\[
      \|S_{j,N,R}-T_{j,R}\|\le 2 e^{R^a}/N                      \tag{Z11}
\]
by telescoping \(K_{j,R}\). At consecutive successful scales compare these means up to \(N_0=\lceil\exp(R^b/2)\rceil\) by (Z7) at cost \(N_0 C R e^{-R^b}\), as in (P9). For larger lengths compare each one with its own mean at \(N_0\) by (Z11), at extra cost at most \(8e^{R^a}/N_0\) in all. For large \(R\) this proves
\[
 \sup_{1\le N\le\infty}\|S_{j,N,R}-S_{j,N,R/2}\|
                               \le e^{-R^b/3}.                    \tag{Z12}
\]
Here the old spin means on a child component agree with those computed on the parent using the product of the old periods. Summing over scales gives uniform convergence over \(N\) to the physical means, using §3 at each finite \(N\). As in (P12) the limit at infinity is the norm Cesàro limit, and
\[
          \|T_j-T_{j,R}\|\le 2\exp(-(2R)^b/3).                   \tag{Z13}
\]
Invariance and commutation follow by telescoping and by simultaneous diagonalization at large scales. The length tests give the spatial bound. The tracial norm of \(T_{j,R}\) is at least the trace in (Z8) by (W16), so (Z13) proves strict positivity. All the assertions here apply simultaneously at every fixed site, since the site windows grow.

To see positive definiteness for arbitrary finite linear combinations, fix a finite site set \(I\). Eventually it is in one component at all larger scales by (Z5). On the length test add the test (M3) of [RANK](RANK.md) with lower bound \(e^{-R^b/16}\) on the ratio for the diagonal algebra on \(I\). The failure probability is at most \(C_I^R e^{-q_I R^b/16}\) with \(q_I>0\). For this finite test the same calculation (Z10) for all the sign indicators on \(I\) gives rational entries. Positive definiteness above the threshold can be tested by positive leading minors of the tracial Gram matrix in a normalized basis minus the squared threshold times identity. This criterion follows by scalar elimination with positive pivots, or successively completing squares. The dimension of this Gram matrix is fixed and the degrees have the same bound as before. Apply §2, take a countable union over \(I\) and use (Z13) on each of the finitely many spin means, as in RANK §3. This proves the assertion without assuming convergence in norm on that whole diagonal algebra.

For the scalar time rate, the first dyadic \(R\ge(6\log(2N))^{1/b}\) gives by (Z11)–(Z13)
\[
        N\|S_{j,N}-T_j\|\le C_j\exp\!\big(C(\log(2N))^{a/b}\big).
\]
Since \(a/b<1\), the summation by parts and square-root argument in RATES §2, from the definition of \(a_n\) through the scalar bound there, give \(O_j(1/N)\) for the scalar correlation mean. They use only subpower growth of these partial sums. All these results work for countably many compact ranges and choices of exponents at once, giving every \(1<b<s\) in part 1 by taking a countable dense set of \(b\)'s and decreasing the spatial exponent if needed.

## 5. Smoothness on compact pieces — **proved**

The following argument handles the possibility of many tiny spectral gaps. It uses the degree bound on rational functions, without estimating a derivative by a reciprocal physical spacing.

For a real rational function \(f\) of degree at most \(m\) on the rectangle, a parameter axis \(i\), and a threshold \(\tau_0>0\), the volume where it is defined and
\[
               |f|\le\tau_0,\qquad
                      |\partial_i f|>\tau_0 e^{R^a}               \tag{Z14}
\]
is at most \(C_d(m+1)e^{-R^a}\). On a line parallel to this axis discard the zeros of its denominator and the zeros of the numerator of its derivative. An identically zero denominator gives no test on the line, and an identically zero derivative gives no violations. There are \(O(m+1)\) monotone pieces. On each piece the integral of \(|\partial_i f|\) where \(|f|\le\tau_0\) is at most \(2\tau_0\). Integrate the resulting length bound on the other coordinates. This proves the assertion even if one takes the test only on a subset of the rational domain.

Use the differences \(D_{j,R}=T_{j,R}-T_{j,R/2}\) for \(|j|\le (R/2)^5\) at consecutive successful scales. For real and imaginary parts of each entry, apply (Z14) to derivatives of order \(l<k_R\) with
\[
       k_R=\left\lfloor\min(R,R^{(b-a)/2})\right\rfloor,\qquad
             \tau_l=\exp(-R^b/3+l R^a)
\]
as the threshold at order \(l\). Include all choices of the next differentiation axis. The step (Z12) supplies the order zero bound \(\tau_0\). Outside the union of the (Z14) violations all these derivatives of order up to \(k_R\) are bounded by the respective thresholds by induction. For large \(R\), \(k_R R^a=o(R^b)\). Thus all the corresponding operator derivatives have norm at most \(e^{-R^b/4}\), allowing an entry-to-operator factor \(2^{R+1}\).

The volumes of the new bad sets are at most \(e^{C R-R^a}\) by the degree and number bounds in §4. Their polynomial sign complexity, measured as degree sum after clearing denominators, is at most \(e^{C' R}\). Add to these sets the earlier simplicity and (Z8) failures at both scales. We can ignore any scales where the simultaneous length tests fail, since almost surely there are finitely many. We work inside a fixed rectangle and take compact pieces in a slightly smaller rectangle \(D'\) in its interior. By §2, for some \(c>0\) and
\[
                              \eta_R=e^{-cR^a},
\]
almost surely even the limsup of the closed \(\eta_R\)-neighborhoods of the combined bad sets \(F_R\) has dimension at most \(d-1\). Indeed the volume statement in §2 holds with \(L_R=2cR^a\) on decreasing \(c\). For all sufficiently large dyadic \(m\) form
\[
       K_m=\{p\in D':\operatorname{dist}(p,F_R)\ge\eta_R
                                      \ \text{for all dyadic }R\ge m\}.
\]
Use infinite distance for the empty set. These compact sets cover the claimed parameters in \(D'\), up to the exceptional set. All of (Z12)–(Z13) and positivity hold at every point of \(K_m\) for each fixed \(j\) after its deterministic site-window onset and this sample cutoff.

For a nonempty \(K_m\), on its \(\eta_R/2\)-neighborhood the stated derivative bounds for \(D_{j,R}\) hold at scales starting sufficiently late for \(j,m\). The denominators are nonzero there, since simplicity at both scales was required. Multiply this difference by a smooth scalar cutoff one on a neighborhood of \(K_m\) and supported within that \(\eta_R/2\)-neighborhood. One construction is convolution of the indicator of the open \(\eta_R/4\)-neighborhood with a smooth nonnegative function of integral one supported on the ball of radius \(\eta_R/8\), obtained by rescaling a fixed such function. For example normalize \(\exp(-1/(1-|x|^2))\) inside the unit ball and extend by zero. Differentiating the convolution gives bounds \(C_l\eta_R^{-l}\) on each derivative of order \(l\). Extend the product by zero. For each fixed \(l\), the product and all its derivatives through order \(l\) are bounded in norm by \(C_l e^{-R^b/5}\) for sufficiently large \(R\) since \(a<b\).

Start with one rational \(T_{j,R_0}\) where \(R_0\ge m\) is sufficiently large for \(j\), restricting to its open region of nonzero denominators about the compact set and using a cutoff there as above. Sum the cut-off differences on larger scales. All fixed-order derivative series converge uniformly in operator norm, by the last bounds. Termwise differentiation follows by integrating the derivative series on segments, successively in each coordinate. On \(K_m\) the sum equals \(T_j\) by (Z13). Each summand at scale \(R\) is still supported within distance \(R\) of \(j\) on the lattice. This gives the claimed localization of derivatives by summing the tails. The scalar maps extend by applying the smooth expression \(\tau(T^*T)\) to these extensions. A continuous strictly positive function on a nonempty compact set attains a positive minimum, proving also the last statement of part 3. Countably many choices of rectangles, \(D'\), and exponents suffice, as in §4. This proof does not rely on an extension theorem for infinite-dimensional targets.

## 6. Densities and conserved involutions — **proved**

Here we give the spatial argument needed for a common exceptional parameter set. A simple almost sure density statement for each fixed drive, with no control on its parameter dependence, would be insufficient.

First consider the bins \(u/2\le g\le u\), \(u=2^{-l}\) sufficiently small. Restrict the rectangle to such a bin when \(g\) varies, or use the containing bin for fixed \(g\). Endpoints can be included. Let \(R_0\) be the largest dyadic number at most \((2u)^{-1/8}\). For every site require successful length, simplicity and (Z8) tests at every \(R\ge R_0\). Require initially also
\[
       {\rm Tr}\big[(T_{j,R_0}-Z_j)^{2R_0}\big]
                           \le (C_0 u^{5/8})^{2R_0},               \tag{Z15}
\]
using the full unnormalized trace on the component. On an initial successful length test its \(2R_0\)-th root lies between the norm of the difference and \(\sqrt 2\) times that norm. Indeed the difference is Hermitian and its dimension is at most \(2^{R_0}\). The higher power gives a single polynomial sign test of degree at most \(e^{C R_0}\) after clearing denominators. At fixed \(p\), condition on the marks. The effective initial kick has size at most \(2u\) by (Z6) and the component fits in the short-chain box of NOTES §2.5 using \(2u\). As in (P13) the short-chain result therefore gives (Z15) for large enough fixed \(C_0\), except with probability at most \(C(1+\log(1/u))u^{1/8}\) apart from length failure. The failure bound for the length and field tests summed over \(R\ge R_0\) is at most \(C e^{-c R_0^\theta}\) by (Z9) and (Z5). Thus a fixed site fails any test with probability at most
\[
                       p_0=C(1+\log(1/u))u^{1/8}.                 \tag{Z16}
\]

Here is the concentration and parameter-space argument used to pass to densities. For dyadic \(N\) count sites in \([-N,N]\) failing any required test **through** \(R\le N^{1/4}\). For fixed \(p\) each indicator depends only on the independent inputs within distance \(\lfloor N^{1/4}\rfloor+2\) of that site. In particular tests at each scale are set to fail immediately on length failure. They never need information about the end of a longer component. Color sites by residues modulo \(4\lfloor N^{1/4}\rfloor+9\), so each color consists of independent indicators of cardinality at least \(c N^{3/4}\) for large \(N\). For each fixed \(0<\epsilon<1\) the probability of a fraction above \(p_0+\epsilon\) is at most
\[
                  C N^{1/4}\exp(-c\epsilon^2 N^{3/4}).            \tag{Z17}
\]
Indeed for a centered indicator \(X\) and \(|v|\le1\), \(\mathbb E e^{vX}\le e^{v^2}\) by summing the terms of order two and higher, using \(e-2<1\). Apply the exponential Markov bound at \(v=\epsilon/2\) to each color. A violation in the total fraction implies a violation for some color. The same argument works for deviations below a common lower bound on the individual expectations.

For a given sample the event in (Z17) is determined by a Boolean test on a family of polynomial signs of degree sum at most \(C N^2 e^{C N^{1/4}}\). A count comparison needs only the already counted signs. Conditions involving just the marks are constants in parameter space by (Z5). Hence §2 applies with \(L_N=c_\epsilon N^{3/4}\). For almost every sample, outside another set of parameters of dimension at most \(d-1\), the stated upper bound on the fraction holds eventually for each positive rational \(\epsilon<1\). All still larger scale tests already pass eventually on these windows by §4 since \(R>N^{1/4}\) implies \(R^5\ge N\). Take \(\epsilon\downarrow0\) and interpolate by monotonicity of the full failure count from dyadic \(N\) to all centered radii, losing at most a factor two. Take the countable union of the exceptional parameter sets over the bins. This proves the asserted upper density in part 2.

For each parameter keep the sites still passing all tests at each successive scale. On these sites the signs are within \(C u^{5/8}\) of \(Z_j\), by (Z15), (Z12) and the sign estimate of CURVATURE §6. At each scale they commute jointly. The same simultaneous polar alignment works on every new component with a retained site. Its initial cost is \(O(R_0 u^{5/8})<1\), and the later costs are at most \(16 R e^{-R^b/3}\) by (Z12). The supports, convergence of both conjugations, product trace identities and tails thus follow from CURVATURE §6. Invariance of the limiting signs follows from that of the \(T_j\)'s. This proves the small-kick sign and density claims.

For arbitrary \(g\) in the stated range, start at a large fixed \(R_*\) with sites isolated by two cuts, as in RANK §4. Use as the initial additional test \(|\tau(U Z_j)|\ge d_0\) in the one-site component, with \(0<d_0<1/2\) sufficiently small. This is another polynomial sign test. Its conditional probability given isolation is at least \(1/2\) uniformly, since the trace modulus is the absolute cosine of the approximated kick times the absolute sine of the uniform field with its bias. The isolated candidate probability is thus at least \(c R_*^{-2b/s_0}\), by independence and (Z5). Require the length, simplicity and (Z8) tests at \(R_*\) and all later scales, which cost in all at most \(C e^{-c R_*^\theta}\) at fixed \(p\). Take \(R_*\) so large that this is less than half the candidate lower bound and \(2\exp(-(2R_*)^b/3)\) is as small compared with \(d_0\) as required in RANK §4.

Apply the lower deviation version of (Z17) to the retained candidates through \(R\le N^{1/4}\), using the same tests and degree argument, then §4 and dyadic interpolation. The resulting lower density is strictly positive simultaneously outside a set of dimension at most \(d-1\). At an initial candidate the traceless one-spin mean has eigenvalues \(\pm t_j\) with \(t_j\ge d_0\), and the normalized trace of its sign times \(Z_j\) equals \(t_j\). Rotate on site initially, and use the same sign Lipschitz estimate away from zero and polar alignment as in RANK §4, with summable changes bounded by (Z12). This gives the claimed independent signs with overlap at least \(d_0/2\). This last construction can use a common \(R_*\) on the compact \(s\)-range and throughout the other allowed parameters.

## 7. Checks and limits

**Numerical.** verify_parameters.py tests the resolvent coefficients, the geometric and joining estimates, ellipse and polynomial approximations, the real-angle unitary formula, the trace power test, a grid example with entirely interior zero sets, the clipped derivative estimate and the concentration bounds. The estimates for the probability inputs use also verify_rates.py, verify_curvature.py, verify_hierarchy.py, verify_kam.py and verify_rank.py. No numerical approximation is used as a certificate for an infinite family.

**Unresolved.** Neither a common interval of kicks free of exceptional points nor continuity of the physical limit through the gaps between the compact pieces follows from this proof. The estimates control neighborhoods of the finite test failures, with no reverse implication from a failed test to lost memory. The procedure uses the original heavy tail and supplies no extension to an additive bond floor.
