# XLV. Strict convexity in magnetization

**Proved.** Fix *arbitrary positive* strengths on the bonds of an even ring, at any of the spins of the question. Let \(e(m)\) be the bottom eigenvalue at total magnetization \(m\). Then
\[
                e(m+1)+e(m-1)>2e(m)
               \qquad (-nS<m<nS).                           \tag{XLV.1}
\]
In particular \(e(m)-e(0)>|m|\gamma_n\) for \(|m|\ge2\), with the full gap for these strengths. Each magnetization is the unique minimizing magnetization on a nonempty open interval of uniform fields, and the interval for zero is \((-\gamma_n,\gamma_n)\). The theorem gives strict inequalities for finite size. It leaves open a lower bound on the width of the latter interval independent of size.

Here is a proof using stable polynomials and a differential inequality. The local argument at multiple zeros comes from XXXIII. Instead of trying to read off strict convexity from a power limit, we work with the three eigenvectors themselves.

## XLV.1 Neighboring polynomials

Use \(M=nb=2N\) strands. Index the minima by the number \(j\) of down strands, writing \(E_j=e(N-j)\). The weight-space arguments of XII.2, XIII.1 apply unchanged for positive bond strengths up to and including the full-gap equality, before the field estimate. In particular the first vector in each slice is simple and strictly positive after the Marshall sign. For \(j\ge N\) it is killed by the total lowering operator. Indeed take \(M-j\) singlets between opposite sublattices and put the remaining strands down. This vector is killed by the lowering and has a nonzero projection to the physical space, with coefficients of one weak sign in the signed basis. The lowest vector has nonzero overlap with this projection and definite total spin by simplicity. The ladder relations thus give spin \(j-N\). The case \(j<N\) follows by reversal.

Use real nonzero normalizations of the vectors, positive in the signed basis, and denote their amplitudes from XXXIII.1 by \(f_j(t)\), with independent real angles \(t_i\) for all strands. In signed down variables, writing \(P_j\) for their polynomials, we have
\[
                       P_{j+1}+s P_j\quad\text{stable}         \tag{XLV.2}
\]
including the variable \(s\). In fact start with a monomial on \(j\) strands times \(x_i+s\) on an unused strand \(i\). Evolve by the heat with end projections, rescaling the variable \(s\) by the positive exponential and positive overlap ratio that balance the two top components. After a common normalization, take the infinite-time limit as in XXI.1. All coefficient signs from the two initial words agree in this basis. The same proof gives stability of \(P_j\) alone. Thus every nonzero real combination in either adjacent pencil is admissible and remains so under the heat of either sign of time. Also \(P_{j+1}/P_j\) has nonnegative imaginary part on the upper product domain. The same property holds in the angle coordinates whenever all angles have positive imaginary part, by the signed substitutions of XXXIII.1. In particular on the real locus where the denominator is nonzero every individual angle derivative of \(f_{j+1}/f_j\) is nonnegative. Apply the same reasoning to \(-f_{j-1}/f_j\), using the negative reciprocal.

## XLV.2 Compactness in real coordinates

Take \(N<j<M,\ r=M-j\). For any of these three amplitudes use physical bras \((x_i,1)\), including the projective point \(\infty\) corresponding to the up spin. Finite \(x_i\)'s are \(-\cot t_i\) on even sites and \(-\tan t_i\) on odd sites. Returning to normalized spinors only changes a common factor. The polynomial of \(f_j\) in these coordinates is homogeneous of degree \(r\), and it is invariant under common translation of all \(x_i\), since such translation acts by an exponential of the total lowering operator on the ket. The same holds with degrees \(r-1,r+1\) for \(f_{j+1},f_{j-1}\). Thus
\[
                   Q=\frac{f_{j+1}f_{j-1}}{f_j^2}             \tag{XLV.3}
\]
is invariant under common affine changes \(x\mapsto ax+c,\ a\ne0\). This extends to projective inputs where defined, by continuity.

We record the following consequences of XXXIII.1.

* If at most \(j\) coordinates agree at any one finite value and at most \(r\) coordinates equal \(\infty\), then every zero of \(f_j\) is simple with all strands used. Neither neighbor vanishes there.
* On the open set where all three amplitudes are nonzero the derivatives of \(f_{j+1}/f_j\) and \(-f_{j-1}/f_j\) are **strictly** positive in each angle.

For the first assertion, at a point where all spinors are parallel the order of \(f_j\) is \(r\) if their common coordinate is finite and \(j\) if infinite. This follows from translation invariance, homogeneity and nonvanishing of the vector. In a nonzero adjacent combination with both coefficients nonzero the order is the smaller of the two respective orders. Thus for \(f_j\) a multiple zero or a simple zero with an unused strand would force at least \(j+1\) equal finite coordinates or \(r+1\) infinities. Indeed add unused strands as in XXXIII.1 until a full-support multiple zero is reached. The local rule applies since the heat orbit is admissible in both directions. All spinors must then be parallel, and each added strand increased the order by exactly one at the cost of changing just one spinor. The same argument excludes a multiple zero of either adjacent combination with both coefficients nonzero under the stated count bounds.

At a common zero of \(f_j\) and a neighbor, every real linear combination of their gradients has entries of one weak sign by stability. Thus the gradients are proportional, with the gradient of \(f_j\) nonzero. If the neighbor gradient is nonzero we obtain the forbidden multiple zero of the combination. If the neighbor alone has a multiple zero the same count excludes this too. In fact its order at a parallel configuration is at most \(r+1\) at a finite coordinate or \(j+1\) at infinity, and the starting order was already at least two.

For the second assertion, nonvanishing of all three requires at most \(j-1\) equal finite coordinates and \(r-1\) infinities. This follows by translation and the numbers of down and up strands, using \(f_{j-1}\) at finite coordinates and \(f_{j+1}\) at infinity. Varying one angle to a zero of \(f_j\) therefore yields the first assertion's count bounds. The two-function determinant with either neighbor is independent of that one angle by sinusoidal dependence, and nonzero at the new point. This proves strictness.

Now **\(Q\) attains a positive global maximum at a regular point**. It is positive for example on positive signed polynomial arguments. Take a maximizing sequence of positive values, possibly unbounded, perturbing to distinct finite \(x_i\)'s by continuity. Among intervals containing \(j+1\) of the \(x_i\)'s take a shortest one and rescale it to \([0,1]\). In a projective subsequential limit at most \(r-1\) coordinates are infinite. No \(j+1\) coordinates agree at a finite value by minimality. At a zero of \(f_j\) in the limit the two neighbors are nonzero and have opposite signs. Indeed the two derivative tests of XLV.1 near this simple zero give
\(-f_{j+1}\partial_i f_j\ge0,\ f_{j-1}\partial_i f_j\ge0\)
there. This is incompatible with positive values in the sequence. Thus the limit is regular, proving attainment and finiteness.

## XLV.3 Differential inequality

Near any point with \(Q>0\) and all amplitudes nonzero put
\[
 u=\log Q,\quad l_i=\partial_i\log|f_j|,\quad
 p_i=\partial_i\log|f_{j+1}/f_j|,\quad
 d_i=\partial_i\log|f_{j-1}/f_j|.
\]
Here \(p_i+d_i=u_i\). All \(p_i\) are nonzero and of the same sign by XLV.2. For distinct or equal \(i,k\) set
\[
 L_{ik}=u_{ik}+l_i u_k+l_k u_i+p_i p_k+d_i d_k.
\]
This is the second difference in the sector index of \(\partial_{ik}f/f\), so \(L_{ii}=0\). On a neighboring pair of strands put \(c=\cos(t_i+t_k),\,s=\sin(t_i+t_k)\), using the bond strength \(J_{ik}\). By (XXXIII.1)
\[
 2(E_{j+1}+E_{j-1}-2E_j)=
       \sum_{i\sim k} J_{ik}\big(c^2 L_{ik}+cs(u_i+u_k)\big) .  \tag{XLV.4}
\]
Count each strand pair once. Put \(a=\sqrt{p_k/p_i}\) and use the vector \(X_{ik}=a{\bf e}_i-a^{-1}{\bf e}_k\). Direct substitution of the two diagonal identities yields
\[
 L_{ik}= -\tfrac12 X_{ik}^T\nabla^2u\,X_{ik}
  -\tfrac12(a u_i-a^{-1}u_k)^2
  +l_i u_k+l_k u_i-a^2 l_i u_i-a^{-2} l_k u_k .
\]
Indeed \(a p_i=a^{-1}p_k\), so the square from the \(p\)'s vanishes, and the one from the \(d\)'s equals the displayed one. At the maximum (XLV.4) thus gives nonnegativity of the second difference. For equality it gives, throughout this open set,
\[
          {\cal L}u=0,\qquad
 {\cal L}w=\sum_{i\sim k}J_{ik}c^2 X_{ik}^T\nabla^2 w\,X_{ik}
                         +B\cdot\nabla w                       \tag{XLV.5}
\]
for a smooth drift \(B\), absorbing one factor of the square into its coefficients. This equation uses the Hessian matrix, with no differentiation of the \(X_{ik}\) in the second-order term.

## XLV.4 Excluding equality

Here is the needed elementary maximum principle. The closed set of points attaining a maximum of a smooth solution of (XLV.5), locally within its domain, is invariant under the local flows of every \(cX_{ik}\). To see this work in a small ball and consider an exterior point \(y\) and a nearest maximum point \(z\), both well in the ball. If some vector \(cX\) at \(z\) has nonzero component along \(z-y\), consider
\[
   h(x)=\exp(-A[|x-y|^2+|x-z|^2])-\exp(-A|z-y|^2).
\]
For large \(A\) and on a small closed neighborhood of \(z\), \({\cal L}h>0\). Indeed the positive term of degree two in \(A\) after the exponential is removed dominates, by the nonzero component and positive bond strength. On the boundary of a sufficiently small ball there, \(h<0\) on the maximum set by the nearest-point condition. Hence for small \(\epsilon>0\) the function \(u+\epsilon h\) is strictly below the maximum on this boundary by compactness. It equals the maximum at \(z\), but cannot have an interior maximum since its \({\cal L}\) is strictly positive. This proves the perpendicularity for all the vectors. Along the flow of any one vector the squared distance to the maximum set has upper derivative at most a constant times that squared distance, using a nearest point as comparison and local Lipschitz continuity of the vector field. This applies in a smaller ball where nearest points can be taken in the interior, and gives invariance in both directions as in XXXII.3.

At a maximum, every edge with \(c\ne0\) therefore allows moving the two participating angles by small nonzero amounts, keeping a maximum. At least one such edge exists by connectivity and the count bounds in XLV.2. This move preserves all previously active edges for small times, and activates every inactive edge sharing exactly one endpoint with the moving edge. Every strand pair appears at most once. Repetition yields a maximum with all edges active.

There the vectors \(cX_{ik}\) span the kernel of the nonzero covector \(p\). Indeed annihilating them forces the covector entries divided by \(p_i\) to agree along every edge, hence everywhere by connectivity. Common scaling of the \(x\)'s also preserves the maximum. It supplies a direction transverse to that kernel because \(f_{j+1}/f_j\) scales by \(a^{-1}\) under positive scaling by \(a\), including when some coordinates are infinite. Composing the local flows of \(M-1\) independent edge vectors and this scaling gives a neighborhood of maxima by the inverse function theorem. Thus \(f_{j+1}f_{j-1}\) equals a positive constant times \(f_j^2\) identically, by the polynomial identity on an open set. This is impossible by comparison of the squared monomial of any particular \(j\)-element down set in signed coordinates. It occurs only on the squared side. This rules out equality.

Reversal gives the other half of (XLV.1), and the middle second difference is twice the strictly positive gap. Summing the inequalities gives the consequences for energies and fields.

**Numerical.** `diagnostics/sector_curve.py` tests (XLV.1), (XLV.4), the decomposition of \(L\), the signs, coordinate normalization and Hessian tests at numerical extrema on several uniform and nonuniform rings. Direct optimization without normalization was poorly conditioned near a parallel configuration. The diagnostic rescales the shortest interval as above before checking stationarity. Global optimization is unnecessary for the proof.
