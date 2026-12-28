# A microscopic check of the full local initial cost

**Status.** Proved for the initial **cell spectral probabilities**, given the standard finite-volume Bethe basis and exact overlap formulas cited below. This strengthens the number-marginal check but does not replace the physical assumption about subsequent dynamics. There is no insertion of an initial measurement in the derivation of (7).

## Statement and interpretation

Take the thermodynamic limit of the uniform number-fixed condensate first. Use the commuting spectral projectors of the periodic repulsive LL Bethe bases in any fixed finite collection of disjoint bounded cells. Each basis is for the particles inside that cell, with its own periodic boundary condition. The joint probabilities factorize. As a cell length \(L\) tends to infinity its positive-rapidity measure
\[
 \nu_L=L^{-1}\sum_{k_j>0}\delta_{k_j}
\]
has a good large-deviation principle at speed \(L\) in the weak topology of finite positive measures on \([0,\infty)\). Negative rapidities are its exact reflection, and there may be a single zero mode. If \(\nu\) has a density, set
\[
 h_\nu(k)=1+\int K^+(k,q)\,d\nu(q),\qquad m(k)=\frac{2\pi}{h_\nu(k)}\frac{d\nu}{dk}.
\]
The rate is infinite unless such a density exists with \(0\le m\le1\). Otherwise it is
\[
 {\cal I}(\nu)=\int_0^\infty \frac{h_\nu(k)}{2\pi}
                         {\cal D}(m(k)\Vert n(k))\,dk .                 \tag{I1}
\]
This is precisely (6). In particular a bounded continuous source on the rapidities has the Laplace principle obtained from (I1), including joint even sources unrelated to total particle number. A fixed finite partition dilated by a common factor has additive rate with the lengths as weights.

A spatial restriction of the condensate decomposes into constant orbitals on the cells and the complement, with multinomial number probabilities. The cell projectors preserve the cell numbers. Conditioned on them the constant orbitals are in a tensor product. As the outside box goes to infinity, the joint number probabilities tend to independent Poisson laws of means \(dL\) (with the appropriate lengths). This proves the factorization used here. It concerns the initial state only. The spectral bases artificially close each cell into a ring. Even if boundary effects on bulk charges are small, unitary time evolution on the whole line can probe off-diagonal matrix elements of the initial state. Replacing that evolution by transport of the initial fields remains a separate step.

## 1. Finite-volume weight and uniform determinant bound

Use the periodic repulsive Bethe basis theorem of [Dorlas](https://doi.org/10.1007/BF02097001), as described in [Emsiz, introduction](https://arxiv.org/pdf/1009.4487) and in its center-of-mass reduction in [van Diejen, Theorem 6.3](https://arxiv.org/pdf/math-ph/0604029). The inputs for the condensate are [Brockmann (41)–(42)](https://arxiv.org/pdf/1402.1471) and [Brockmann et al. §4.2, (46a)–(46e)](https://arxiv.org/pdf/1403.7469), including the vanishing of overlaps for non-paired sets. The even formula is also [De Nardis et al. (7)](https://arxiv.org/pdf/1308.4310). Write \(N_{\rm atoms}=2m_p+e\), \(e=0,1\). The positive Bethe numbers can be any finite subset of \(\{j-(1-e)/2:j=1,2,\ldots\}\), with the reflected numbers and, for \(e=1\), zero. Write \(u_j=I_j/L\) for the occupied positive numbers divided by length. The Bethe equations are
\[
 2\pi u_j=k_j+\int[\theta(k_j-q)+\theta(k_j+q)]\,d\nu_L(q)
             + e\theta(k_j)/L,\qquad \theta(k)=2\arctan(k/c).
 \tag{I2}
\]
The full equations have unique real solutions by minimizing the coercive function with quadratic single-particle part, linear Bethe-number forces and pair potential with derivative \(\theta\). The Hessian is \(L\) times the identity plus a positive graph Laplacian in the length-scaled equations. Ordering follows from the common increasing counting function and reflection from uniqueness.

Multiplying the squared overlaps by the Poisson weight cancels the number factorial exactly. The probability of the specified set is
\[
 e^{-Ld}\,(d/c)^e \prod_{j=1}^{m_p}e^{-\mu(k_j)}
               \frac{\det G_{\rm even}}{\det G_{\rm odd}} .             \tag{I3}
\]
In this equation use the dimensionless Gaudin matrix on the **full** signed set,
\(G=D-C,\ C_{ij}=c K(k_i,k_j),\ D_{ii}=cL+\sum_j C_{ij}\),
restricted to the even and odd eigenspaces of the reflection permutation. To check the odd-particle normalization, the reduced plus matrix in (46b) is the even block with the zero row and column each scaled by \(1/\sqrt2\) in the orthonormal pair basis. Thus twice its determinant is the even determinant. The extra power \(d/c\) comes from the unpaired atom. Even-particle blocks have equal sizes so a common factor \(c\) in their definition cancels.

For \(N_{\rm atoms}/L\le B_0\), the log determinant ratio is \(O_{B_0,c}(1+\log L)\) uniformly for \(L\ge1\). Indeed \(C\) is positive semidefinite by the positive Fourier transform of the Lorentzian, and \(D-C\ge cL\). Thus the eigenvalues of \(D^{-1/2}CD^{-1/2}\) lie between zero and \(1-c/(c+2B_0)\), with sum at most \(2B_0/c\). The log determinants after removing \(D\) are bounded in both parity sectors since \(-\log(1-x)\le x(c+2B_0)/c\) there. The diagonal factors cancel except possibly the zero-mode factor in \([cL,cL+2N_{\rm atoms}]\).

## 2. An independent lattice law for comparison

Fix either parity lattice, and first occupy its positive sites independently with probabilities
\[
 q(u)=\frac{1}{1+e^{\mu(2\pi u)}}.
\]
The random set is finite almost surely by the fourth-power tail. Its measure \(\gamma_L=L^{-1}\sum_{\rm occupied}\delta_{u_j}\) has rate
\[
 J(\gamma)=\int_0^\infty {\cal D}(b(u)\Vert q(u))\,du
 \qquad(d\gamma=b\,du,\ 0\le b\le1),
 \tag{I4}
\]
infinite otherwise. Here are details to fix topology and tail control. For bounded continuous \(\varphi\) the limiting log moment divided by length is the Riemann integral \(\int\log(1-q+qe^\varphi)du\), by the integrable uniform tail bound. Exponential tightness follows by testing \(1+\log(1+u)\), for which the same Riemann bound holds. The sublevel sets of its integral are weakly compact by tightness and lower semicontinuity. The exponential Markov bound and finite covers on compact sets give the closed-set upper bound with the dual rate: for any number below the infimum, choose at each point a separating test and retain a neighborhood by continuity. Outside the compact set use exponential tightness. The dual is (I4). A measure not dominated by Lebesgue measure is detected by scaling a nonnegative compactly supported continuous test. For dominated measures optimize pointwise on compact subintervals of \(0<u<\infty\) with a bound on the test, approximate bounded measurable optimizers in \(L^1\) by continuous tests there, then exhaust the line and remove the bound. The integrand in the log moment is 1-Lipschitz in the test.

For the open-set lower bound, first take \(b=N(\operatorname{logit}q+\varphi)\) for continuous compactly supported \(\varphi\) away from zero. Under the corresponding independent exponential tilt the empirical measure concentrates there by the variance bound \(O(L^{-1})\) on each bounded test. Changing measure on any small neighborhood controlling also the tilt test gives the lower bound. General \(b\) of finite rate are approximated by these profiles in \(L^1\) with convergence of rates: use \(q\) outside a compact subinterval, clamp the logit difference on it, then approximate the bounded shift in \(L^1\). Clamping toward \(q\) decreases the entropy, and on the compact subinterval the entropy is continuous in the bounded shift with bounded derivative. Dominated convergence and a diagonal choice suffice. This proves (I4), including goodness by the same moment bound or by the compact-level argument for the dual.

## 3. Passing from quantum numbers to rapidities

For a measure \(\nu\) write
\[
 Z_\nu(k)=\frac{1}{2\pi}\left(k+\int[\theta(k-q)+\theta(k+q)]\,d\nu(q)\right).
\]
It starts at zero and has derivative \(h_\nu/(2\pi)\). The map \(\nu\mapsto (Z_\nu)_\#\nu\) (image measure) is a homeomorphism onto the finite positive measures. The following proof includes measures with atoms.

* Weak convergence gives uniform convergence of the shifts \(2\pi Z_\nu(k)-k\) on compact sets by boundedness and equicontinuity of the kernels. This and tightness prove continuity of the image measures.
* For uniqueness, two inverse functions \(k_1(u),k_2(u)\) for the same image \(\gamma\) satisfy the integral analogue of (I2) with \(e/L=0\) and \(q=k_i(v)\), integration in \(d\gamma(v)\). Their difference \(D_*(u)\) is bounded since each shift has size at most \(2\pi\gamma([0,\infty))\). Multiply the difference equation by \(D_*(u)\) and integrate. Symmetrizing gives \(\int D_*^2\,d\gamma\) plus two nonnegative terms, each one half the integral of \((a-b)(\theta(a)-\theta(b))\) for \(a=k_1(u)\pm k_1(v),\ b=k_2(u)\pm k_2(v)\). Their sum is zero, proving equality almost everywhere.
* Existence for equal-weight finite atomic measures follows by the same convex minimization as (I2), allowing arbitrary real target numbers and common atomic weights. Repetitions give repeated roots in this auxiliary equation. Approximate an arbitrary finite \(\gamma\) weakly by these measures. Since \(0\le k_i(u)\le2\pi u\), their preimages are tight. Every subsequential limit maps to \(\gamma\), proving existence. The same argument proves continuity of the inverse. Adding \(e\theta(k)/(2\pi L)\) to \(Z_\nu\) gives the same conclusions and the inverses converge uniformly on weakly compact sets as \(L\to\infty\), by the subsequence argument.

Thus the image of the independent lattice law in the rapidities satisfies the usual upper and lower estimates with rate \(J((Z_\nu)_\#\nu)\). For example uniform convergence on compacts and exponential tightness make the varying inverses exponentially equivalent to the limiting inverse in a metric for weak convergence.

## 4. Changing measure

The independent probability of a particular subset is
\(\prod_{u\ {\rm sites}}(1-q(u))\prod_{\rm occupied}e^{-\mu(2\pi u)}\).
Its normalization contributes
\[
 C_0=\int_0^\infty\log(1+e^{-\mu(2\pi u)})\,du
\]
to the limiting log ratio per length with (I3). Riemann convergence at the origin follows by bounding the monotone logarithmic singularity by its integral and the first lattice term \(O((\log L)/L)\). Hence the log ratio per length on bounded mass sets is
\[
 -d+C_0+\int[\mu(2\pi Z_\nu(k))-\mu(k)]\,d\nu(k)+o(1).
 \tag{I5}
\]
The integral is bounded and weakly continuous there. In fact \((2\pi Z_\nu(k))/k\) extends to zero with value \(h_\nu(0)\) by writing the kernel difference quotient as an average of \(K^+\). The ratio is between one and \(1+4\nu([0,\infty))/c\). This controls both logarithmic differences uniformly, also giving an \(O(1/L)\) error from the extra term in the odd case. On compact \(k\) sets the quotient converges uniformly under weak convergence, and tails are controlled by tightness.

Tilting the upper and lower estimates by (I5) is now legitimate on bounded mass sets, by compact covers or slicing the range of the bounded continuous log ratio. For the lower bound take neighborhoods with a strict mass bound. Outside such sets the original law has the Poisson mass tail with arbitrarily large exponential rate as the bound increases. Together with exponential tightness on bounded mass sets this gives a good rate for the original law. Both parities have the same exponent and summing them leaves it unchanged.

To identify it, use \(du=h_\nu dk/(2\pi)\), \(b(Z_\nu(k))=m(k)\). Subtract the log ratio (I5) from (I4). This gives formally \(d+\int_0^\infty[\mu m-S(m)]h_\nu dk/(2\pi)\), which is (I1) by (6). To avoid any separate infinite integrals one can instead subtract the two relative entropy integrands directly. Their difference is
\[
 {\cal D}(m\Vert q(Z_\nu))-{\cal D}(m\Vert n)
 =m[\mu(2\pi Z_\nu)-\mu+K p(\ell)]
   +\log(1+e^{-\mu(2\pi Z_\nu)})-p(\ell).
\]
Its integral against \(du\) is exactly (I5) without the error, using
\(\int_0^\infty (Kp(\ell))\,d\nu=\langle(h_\nu-1)p(\ell)\rangle_+\)
and (3). All terms on this last right side are integrable. This finishes the proof. For bounded sources the exponential tails needed to take the Laplace principle follow again from the Poisson number law, by using any larger fixed exponential moment.
