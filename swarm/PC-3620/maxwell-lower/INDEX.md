# Complete gaps at every sufficiently large band index

**Proved by hand.** The arithmetic construction can be made to give a Maxwell gap of relative width at least \(10^{-840}n^{-1/3}\) after **any** prescribed sufficiently large number \(n\) of bands, at contrast \(O(n^{-1/12}(\log\log n)^{1/4})\). First we independently prescribe integer axial winding numbers and count triples by convolution. For the last unit of the count, including odd indices, we create a single level in each of three axial gaps by a perturbation supported away from the boundary. A fourth-moment maximization separates one real eigenvector even if the available levels are nearly degenerate. The resulting three special levels give a single product with two transverse modes. A small constant tensor splits those modes. The proof includes preservation of the count at each comparison and in the scalar limit.

## 1. Claim [proved]

Let \(n\) be any integer with \(n\ge\exp(10^{14})\). For every
\[
           10^{26} n^{-1/12}(\log\log n)^{1/4}\le\delta\le1/2,
\]
there is a real scalar dielectric in \([1,1+\delta]\) with a cubic period cell and a complete gap satisfying
\[
 \boxed{\begin{gathered}
    \text{band index below the gap}=n,\qquad
    \text{relative width}\ \ge 10^{-840}\, n^{-1/3},\\
    \text{side of cell in midpoint wavelengths}\ \le10^3 n^{1/3}.
 \end{gathered}}                                                       \tag{I1}
\]
The cell can be required to generate the full period group. For the index we count magnetic eigenvalues below the gap, with multiplicities, in any nonzero reduced quasi-momentum. At zero quasi-momentum use two zero modes, discarding one of the three independent constants there. We justify this convention below. The width is in squared frequency as throughout [NOTES.md](NOTES.md). The power for the contrast versus index is weaker than the conjectural \(n^{-1/4}\) rate for small index contrast mentioned in the question.

This is a supplement. The bounds in the notes do not depend on it. All results through §8 have status **proved**. Use the same sources and spectral background as in §1 of the notes. Equation numbers without a prefix and with F refer to the notes and [FLATTEN.md](FLATTEN.md), respectively. The ability to remove extra periods by adding small coordinate harmonics is also described in the supplied `files/review_existence.md`. We include the argument needed here. We will use independent profiles on the three axes. Write
\[
 \begin{split}
   C_0&=10^{60},\qquad K=\lceil n/2\rceil,\qquad
      M=6\left\lfloor n^{1/3}/(6C_0)\right\rfloor,\qquad r=M/3,\\
   N&=2M,\qquad q=(M+1/2)^{-1},\quad B=\log N,\qquad
      \delta_0=10^{10}(q\log B)^{1/4}.
 \end{split}                                                         \tag{I2}
\]
Thus \(B\ge10^{12},\ B\le\log n\), \(n^{-1/3}\le q\le 2 C_0 n^{-1/3}\) and \(\delta_0\le\delta\). It suffices to use contrast \(\delta_0\). Some bounds used repeatedly are \(M>C_0^{1000}\), \(10^6\log B\le B/100\), and \(B^{10^5}q^{.001}\le10^{-100}\), using \(q\le2e^{-B}\).

## 2. Prescribing the counts of axial sectors [proved]

A sector with label \(j\) is the portion of allowed axial energies close to \(j q\), \(0\le j\le M\). Initially use the endpoints in (6) at the centers of their tolerances, **except** for \(a_{r+1}\), which is increased by \(.0007q\). We write \(a_i,b_i\) for endpoints, with axis dependence understood. Thus sector \(r\) has a slightly higher upper edge than the others relative to its grid position.

### 2.1 Winding number and eigenvalue count

For any endpoints satisfying (6) and \(L\omega_i=m_i\in\mathbb Z\), the count below the open gap \((a_i,b_i)\) is exactly \(m_i\) in every fiber. Indeed over \(L\) the angles in (7) advance by \(2\pi m_i\) by the linear coordinates of §2.1 of the notes. For \(z=a_i\) the function \(F(z,x)\) has zeros precisely where \(\mu_i=a_i\), each of order two with the same sign on both sides. The signed square root of \(|F(z,x)|\), changing sign at each zero, is a smooth real solution of the scalar equation at energy \(a_i\) by (8) and \(\mathscr R(a_i)=0\). Smoothness follows also by writing the vanishing factor using the half-angle. This solution has \(m_i\) simple zeros per period, with multiplier \(1\) or \(-1\).

Between successive zeros the lowest Dirichlet eigenvalue equals \(a_i\). In fact for the nonvanishing solution \(u\) there, the form at \(a_i\) on compactly supported functions \(f\) is \(\int u^2 |(f/u)'|^2\) by integration by parts. Use form density and then \(u\) as trial function. Cutting at all zeros, the subspace vanishing there has codimension at most \(m_i\), with nonnegative form at \(a_i\). Conversely the cut solutions extended by zero give an \(m_i\)-dimensional trial space of Rayleigh quotient \(a_i\) for any phase, taking the cell boundary at a zero. For a nonreal unit multiplier \(a_i\) is no eigenvalue, since the real monodromy has determinant one and one eigenvalue \(1\) or \(-1\). Hence the count is \(m_i\). Continuity of eigenvalues and the open exclusion extend this count through the open gap for all phases. The same signed square-root argument at \(b_i\) shows it is a spectral point as well.

Set \(m_0=0\). The number of levels in sector \(j\) is thus \(m_{j+1}-m_j\), including all the levels from zero for sector 0. For real, unrounded counts \(m_i=L\omega_i\), we will need bounds on the same differences. Uniformly for \(0\le j\le M\) we have
\[
  .01 L q\sqrt{M/(j+1)}\ \le m_{j+1}-m_j
                  \le 10^5 L q\sqrt{M/(j+1)} .                       \tag{I3}
\]
For \(j=0\) use (17). Otherwise the difference in \(\pi\omega\) is the integral of \(\operatorname{Re}p'\) over the band in momentum. The lower bound follows from the band length and the derivative lower bound in the proof of (17). For the upper bound let \(k=\sqrt{j q},\ b=q/k\). On \(|u-k|\le k/2\) the boundary height \(v(u)\le200 b\) by the estimate after (19). Off that interval use \(v\le5\sqrt q\). The differentiated Cauchy formula gives \(|p'(k+\mathrm i b)|\le250\), using \(\pi^{-1}\int_{|u-k|>k/2} (u-k)^{-2}du=4/(\pi k)\). The band is within \(3 b\) of \(k\), where the Poisson kernel for this point is at least \(1/(10\pi b)\). Use the Poisson identity for \(\operatorname{Re}p'\) as in (17), valid by the same contour proof at any interior point, and its nonnegative boundary values. This gives (I3).

### 2.2 Choosing the period

Use the initial frequencies \(\omega\) specified at the start of this section, and put \(\omega_0=0,\ f^0_j=\omega_{j+1}-\omega_j\). Choose \(L\) by
\[
             R_*=\sum_{i+j+k\le M} f^0_i f^0_j f^0_k,\qquad
                         L=(K/R_*)^{1/3}.
\]
Indices in sums are nonnegative. The bounds (17) on \(\omega_{r+1}\) and \(\omega_{M+1}\) give \(10^{-6}\le R_*\le10^3\), by keeping the cube of labels \(\le r\) or allowing the cube of labels \(\le M\). Thus
\[
  n^{1/3}/20\le L\le200 n^{1/3},\qquad
         C_0/100\le L q\le10^3 C_0 .                                 \tag{I4}
\]
We will choose on each axis an integer for **each** cumulative \(m_i\) within \(10^{30}+4\) of the real value \(L\omega_i\). All these choices are possible independently. The ODE of §4.2 of the notes with these prescribed changes has endpoint motion at most \(10^9(10^{30}+4)/L<10^{-15}q\) by (24), entirely within (6). This works also on the selected sector with the elevated edge. For \(i>M+1\) take nearest integers.

The part of (2) concerning \(L\) is replaced by (I4). To check the later profile estimates, \(N\le L\le N^{1.01}\) and \(qL\ge10^{13}\). In §5.2 of the notes the position mesh still has fewer than \(N^{12}\) members and the total is \(<N^{24}\). In the F proof the position mesh in §2 has that same bound, the test count in §3.1 is still \(<N^{65}\), \(LM'\le N^2\) in §3.3, and the number of main real rows in §4.3 is \(<NB^{20}\) since \(L/N\le10^3 C_0\) and \(B\ge10^{12}\). The number of reciprocal frequencies in \(\mathcal A\) is \(<N^2\) there. These and the lower bound on \(qL\) suffice for all the uses of period size in those arguments. The endpoints remain in (6). We can thus choose both the orbit in (3) and its version (F3) on each axis with the prescribed counts before the phase change.

## 3. The integer calculation [proved]

We prove that the three sets of sector counts can be chosen so that the number of triples with label sum at most \(M\) is precisely \(K\). The calculation uses only (I3)–(I4), and robustness to independent changes of cumulative counts.

Use sequences indexed by \(j=0,\ldots,M\), extended by zero at negative indices. Products of sequences in this section denote polynomial convolution truncated after degree \(M\), with indeterminate \(z\). Put \(\partial=1-z\), so \(\partial v\) is the first difference of \(v\). The triple count for count sequences \(f,g,h\) is
\[
                        [z^M]\,fgh/(1-z).
\]
Let \(m\) now be the **sequence indexed starting at zero** whose \(j\)-th entry is the nearest integer to \(L\omega_{j+1}\), and \(f=\partial m\). We will use, on the three axes respectively,
\[
        f+\partial(u+a),\qquad f+\partial(u-a),\qquad
              F=\partial(m+v).                                      \tag{I5}
\]
The letters \(a,u,v\) here denote sequences of integers. Require
\[
 \|u\|_\infty\le10^{30},\qquad u_j=0\quad(j\le M/2),\qquad
                \|a\|_\infty,\|v\|_\infty\le1 .
\]
All three count sequences, as well as \(f\) and \(L f^0\), have entries between
\(10^{-5}C_0\sqrt{M/(j+1)}\) and \(10^9 C_0\sqrt{M/(j+1)}\) by (I3)–(I4). In particular all are positive. The triple count becomes
\[
          [z^M]\big(f^2 F/(1-z)+2u f F-a^2 c\big),\qquad c=\partial F,
                                                                         \tag{I6}
\]
since \(u^2\) vanishes through degree \(M\).

### 3.1 Preparing the small integer adjustments

Set \(J_1=M/6,\ P=C_0^4\). Start with \(a\) supported on \([0,M/2]\). Set \(a_j=1\) for \(0\le j<T_1\) with \(T_1\) chosen below, \(a_j=(-1)^j\) for \(J_1\le j<J_1+P\), and \(a_{M/2}=0\) or 1 to be chosen for parity. All other entries start at zero. Write \(S_\ell=(a c)_\ell\) for \(\ell<M/2\).

* For integer \(\ell\in[M/20,M/10]\) we have \(S_\ell=F_\ell-F_{\ell-T_1}\) for \(1\le T_1\le M/20\). There are at least \(.04M\) such indices, and the integers \(f_\ell\) have at most \(10^{11} C_0\) possible values. By Cauchy–Schwarz on the occupancies, the number of pairs of distinct indices with equal values is at least \(M^2/(10^{15}C_0)\), counting each unordered pair once. Thus for some common distance \(T_1\) there are at least \(M/(10^{15}C_0)\) such pairs \((\ell-T_1,\ell)\). Retain at least \(M/(10^{18}C_0)\) pairs for which the sets \(\{\ell,\ell-1,\ell-T_1,\ell-T_1-1\}\) are disjoint. Indeed each selection removes at most 16 choices including itself. For every retained pair set \(v_\ell=1\), leaving its other indicated positions zero. This gives \(S_\ell=1\) simultaneously for the retained right endpoints.
* Put \(v_0=0\) or 1 so that \(F_0\) is odd. Also on the integer interval \([.14M,.24M]\) set \(v_j=\pm(-1)^j\) with one common sign. All other \(v\) entries are zero except for the choices in the previous bullet. For \(\ell\in[M/3,3M/8]\), the first block of \(a\) still contributes \(F_\ell-F_{\ell-T_1}\), independent of the common sign. On this range the second block adds a contribution depending on the sign through precisely \(\pm4P(-1)^\ell\). In fact \(c=\partial^2(m+v)\) and all three needed indices for \(c_{\ell-j}\) are in the alternating interval when \(J_1\le j<J_1+P\). Averaging the sums of absolute values for the two sign choices gives one sign with
\[
      \sum_{M/3\le\ell\le3M/8}|S_\ell|\ge .12 P M,\qquad
      \max_{M/3\le\ell\le3M/8}|S_\ell|\le 10^{12} C_0 P .              \tag{I7}
\]
For the upper bound use the individual count bounds above on indices \(\ge .14M-2\) and the telescoped first contribution.

Choose \(a_{M/2}=0\) or 1 to give (I6) the same parity as \(K\). The term at that index squared changes the count by \(-c_0=-F_0\), and its cross terms are even. The other future variations will change the count by even numbers only.

### 3.2 Filling the count

Before varying \(u\) or the remaining entries of \(a\), the count differs from \(K\) by at most \(10^{10} C_0^2 M^2\). Indeed the three cumulative sequences differ by at most 2 each from the initial real ones giving \(K\). Replace each sequence separately in the triple count. A cumulative error of at most 2 costs at most twice the product of the other two cumulative totals, which are each \(\le10^4 C_0 M\) by (17),(I4) and the permitted adjustments.

The total coefficient of the upper-half entries of \(u\) in (I6) is \(2\sum_{\ell<M/2}(fF)_\ell\), at least \(10^{-12}C_0^2 M^2\) by keeping both indices \(<M/5\). Each individual coefficient is at most \(2\cdot10^{20}C_0^2 M\), since
\(\sum_{j=0}^\ell((j+1)(\ell-j+1))^{-1/2}\le6\)
by splitting at the middle and summing the inverse square roots. Thus changing \(u\) by unit steps of the needed sign, with the available range, we can get an even residual of modulus at most \(2\cdot10^{20} C_0^2 M\).

Finally the entries \(a_{M-\ell}\) in the upper half have linear effect \(-2 S_\ell\) each and no mutual products in (I6). Use the two sets of positions in §3.1. After dividing the residual by 2 we can make every integer between the negatives and positives of the sum of the absolute coefficients \(S_\ell\) using signs or zeros. Indeed the unit coefficients alone fill an interval with radius at least \(M/(10^{18}C_0)>10^{12} C_0 P\). Each next absolute coefficient is at most that radius, so the three translates of the interval by its negative, zero and itself have no holes in their union. By (I7), \(.12 PM>10^{20} C_0^2 M\). This proves the desired count without exceeding the allowed changes in §2.2.


## 4. Counts and edges after changing Fourier phases [proved]

On each axis use the profile \(\widetilde w\) of (F3). We claim that for energies \(E\in[0,1.3]\) inside any prescribed gap at distance at least \(C_0^{-30}q\) from the ends, the transformed spectrum misses \(E\) with the same count below as before. Also for \(a_{r+1}\) there is a transformed eigenvalue within \(C_0^{-30}q\) of that energy in a real fiber (periodic or antiperiodic).

To verify these claims use (F19)–(F24) with \(k=\sqrt E\) and \(r(k)\) from the F proof. Here \(r(k)\) denotes a momentum scale, distinct from the sector index \(r\). The estimates on the multiplier difference in (F23)–(F24) hold for **every** such \(k\). Whenever the squared spectrum of either profile in the fiber has distance at least \(C_0^{-30}q\) from \(E\), its Dirac inverse at \(k\) has norm \(\le C_0^{31}/r(k)\) by the squaring estimate in (F21). A weighted inverse as in (F22) then has norm \(\le B^{1100}\) for that profile. In detail the off-diagonal block bound before division by the weights there can now use \(B^{202}\sqrt{r(k)M'}\) for either profile with larger dyadic label \(M'\), by (F19)–(F20) and (F3) for the last block. For the high labels \(\ge B^{500}r(k)\) this gives perturbation norm \(\le 10B\,B^{202-250}<1/4\), and the full weighted block bound from that argument is
\[
              4+(1+4 B^{205})^2 B^{500} C_0^{31}<B^{1100}.
\]
Here \(C_0^{31}\le B^{155}\). Since (F24) gives \(B^{-2700}\), invertibility holds all along the straight segment between the conjugated original and the new Dirac operator at \(k\), starting with whichever inverse was available. Thus an original eigenvalue at \(a_{r+1}\) in the real fiber from §2.1 forces the claimed closeness in that fiber.

For the count in an open gap, truncate both Dirac components to the same set of Fourier momenta \(|p|\le R'\). For fixed construction and fiber these truncations of the whole segment are invertible at \(k\) for all sufficiently large \(R'\). Otherwise take truncated unit eigenvectors along a sequence with \(R'\to\infty\) and segment parameters converging. They are bounded in \(H^1\) by the diagonal derivative and the bounded \(L^2\) perturbations, because the conjugation in (F23) is diagonal in momentum and commutes with the free part. Strong limits in \(L^2\) and the equation tested on finite Fourier vectors give a prohibited eigenvector. Thus finite negative inertia at the two endpoints, after subtracting \(k\), agrees. The conjugating unitary preserves each truncation. For each endpoint before conjugation, the finite eigenvalues are the positive and negative singular values of the truncated \(\partial_x-w\) by the same two-component identities as in §6.1 of the F proof. Zeros occur in pairs. For \(k>0\) the negative inertia after subtracting \(k\) is the scalar truncation dimension plus the number of squared singular values \(<E\).

Those squared singular values in increasing order converge to the scalar eigenvalues for each fixed label. The upper bounds follow by truncating a finite trial basis in \(H^1\). For the lower bounds, bounded singular values give uniform \(H^1\) bounds on normalized right singular vectors, using boundedness of \(w\). For the first finitely many take simultaneous strongly convergent \(L^2\) subsequences. The images under the compressed \(\partial_x-w\) converge weakly to the full images, by testing finite Fourier vectors. Apply weak lower semicontinuity on the limit span and min–max. This proves the count assertion. In particular all the levels up through sector \(M\) have the assigned counts and lie in the original sector intervals enlarged by \(C_0^{-30}q\), with nonnegativity at the bottom.

## 5. One narrow level in a selected gap [proved]

Work on a single axis and suppress its index. Write
\[
   H=-\partial^2+\widetilde w'+\widetilde w^2,\quad
   E=a_{r+1}+10^{-5}q,\qquad
   g_*=C_0^{-12},\qquad t_*=C_0^{-25}.
\]
We will add a real nonnegative twice continuously differentiable periodic potential \(b\le 3\cdot10^{-5}q\). In every fiber its effect is that the **highest single level** of sector \(r\) is in
\[
                  [E-2t_*q,E+2t_*q],
\]
and every other level of that sector is below \(E-g_* q/2\). All other sectors still have their counts and the general bounds of §4 allowing an upward motion of \(3\cdot10^{-5}q\). We prove this without assuming a lower bound on spacings within the old allowed sectors.

### 5.1 Compression of the resolvent

Choose the real fiber of §4 and a normalized real eigenfunction near \(a_{r+1}\). Take an interval \(I\) of length \(L/2\) on the circle carrying at least half its mass, by averaging, and center the coordinates there with cell \([-L/2,L/2]\). Use quasi-periodic functions, without changing to periodic gauge. For unit multiplier \(\theta\) write \(H_\theta\) for the axial operator and, on \(L^2(I)\), put
\[
          K_\theta(z)=q\,{\bf1}_I(z-H_\theta)^{-1}{\bf1}_I^*,
\]
where \({\bf1}_I\) denotes restriction. For \(|z-E|\le g_* q\) and real \(z\), §4 gives
\[
 \|K_\theta(z)\|\le 2\cdot10^5,\qquad
 \|\partial_z K_\theta(z)\|\le10^{12}/q,\qquad
 \|K_\theta(z)-K_{\theta'}(z)\|\le C_0^{-40}.                         \tag{I8}
\]
The first two follow from distance \(\ge .9\cdot10^{-5} q\) to the spectrum.

For the last bound the following elementary spatial estimate suffices. Write \(R_\theta=(z-H_\theta)^{-1}\). By the energy identity and \(\|\widetilde w'+\widetilde w^2\|_\infty<1/10,\ |z|\le2\), \(\|\partial_x R_\theta\|\le10^6/q\). Use a twice continuously differentiable cutoff \(a\) on the cell equal to zero on \(I\) and 1 for \(|x|\ge 3L/8\), with derivatives bounded by \(20/L,10^4/L^2\), and another cutoff \(\chi\) equal to one up to \(3L/8\) and zero from \(7L/16\) onwards, with bounds \(50/L,10^4/L^2\). For example on each transition rescale the integral from 0 to \(u\) of \(30v^2(1-v)^2\) on \([0,1]\), extended by the constant ends, reversing for \(\chi\). These \(C^2\) cutoffs suffice. Conjugate \(z-H_\theta\) by \(e^\psi\) with \(\psi=10^{-10} q L a\). The change is \(-2\psi'\partial_x+(\psi')^2-\psi''\). Its product on the right with \(R_\theta\) has norm \(<1/2\) by the displayed bounds and (I4). The conjugated resolvent thus has norm \(\le4\cdot10^5/q\) and its derivative in \(x\) has norm \(\le2\cdot10^6/q\), by factoring it as \(R_\theta\) times an inverse of norm \(\le2\).

For inputs supported on \(I\), it follows that the solution and its derivative on the transition of \(\chi\) have combined norm at most \(10^7 e^{-10^{-10}qL}/q\) times the input norm. Multiply the solution by \(\chi\), so it satisfies all boundary conditions. Its equation differs by the commutator \(2\chi'\partial_x+\chi''\) on the original solution. Applying \(R_{\theta'}\) and then restricting proves the last part of (I8), since \(10^{16}e^{-10^{-10}qL}<C_0^{-40}\).

Denote \(K_{\theta_0}(E)\) in the chosen real fiber by \(K_*\). It is real compact self-adjoint, with top eigenvalue \(>40000\). Indeed use the normalized restriction of the selected eigenfunction. Its contribution before any other positive terms is at least \(.5/(10^{-5}+C_0^{-30})\), and the negative spectral part costs at most 2 because the next sector is at distance \(>.6 q\). The real spectral subspace \(\mathcal V\) for eigenvalues at least \(10000\) has dimension \(1\le d_*\le C_0^2\). By compression its dimension is bounded by the number of full eigenvalues in \([E-10^{-4}q,E)\), hence by the sector count bound from (I5). This can also be seen by imposing orthogonality after zero extension to the eigenfunctions in that energy interval.

### 5.2 A simple top eigenvalue by a multiplication correction

For any real orthonormal basis \(u_i\) of \(\mathcal V\), write \(p(x)=\sum_i u_i(x)^2\), with quotients by \(p\) defined to be zero where \(p=0\). Put \(\sigma=C_0^{-5}\). Maximize over the real unit sphere of \(\mathcal V\) the continuous expression
\[
          \langle u,K_*u\rangle+\sigma\int_I u^4/p .
\]
Continuity follows from the finite dimension and \(u^2\le p\). For a maximizer \(u\) set \(f=u^2/p\) and \(D=K_*+2\sigma f\), where \(f\) is a multiplier of norm at most one. Stationarity gives \(u\) as an eigenvector of the compression of \(D\) to \(\mathcal V\), with eigenvalue \(\lambda_{\mathcal V}=\langle u,Du\rangle>40000\). For a real unit \(v\in\mathcal V\) orthogonal to \(u\), the difference \(\lambda_{\mathcal V}-\langle v,Dv\rangle\) is bounded below by **both**
\[
          \sigma\int_I (u^2-v^2)^2/p,\qquad
                         4\sigma\int_I u^2v^2/p .
\]
For the first compare the two values of the maximized expression. For the second take its second derivative along \(u\cos t+v\sin t\) at zero, using nonpositivity. The sum of the two lower bounds is \(\sigma\int_I(u^2+v^2)^2/p\ge4\sigma/d_*\) by Cauchy–Schwarz and \(\int p=d_*\). The same spectral gap of at least \(2\sigma/d_*\) on the orthogonal complement holds over the complex numbers by real symmetry. It is vacuous if \(d_*=1\).

On \(\mathcal V^\perp\), \(D\le10000+2\sigma\) and the cross term in the quadratic form costs at most \(4\sigma\|v_1\|\|v_2\|\) for the two components. Bound this by \(\sigma^2\|v_1\|^2+4\|v_2\|^2\), with \(v_1\in\mathcal V\). Thus the top spectral point \(\lambda_*\) of \(D\) is a simple eigenvalue, and
\[
 40000<\lambda_*\le 3\cdot10^5,\qquad
           \sup(\operatorname{spec}D\setminus\{\lambda_*\})
                              \le\lambda_* - C_0^{-8}.               \tag{I9}
\]
Indeed the spectral subspace above \(\lambda_{\mathcal V}- C_0^{-8}\) has dimension at most one by the bound on \(u^\perp\), and the Rayleigh quotient at \(u\) gives existence. This proof does not require compactness of the multiplication term.

### 5.3 Moving precisely one level and smoothing

First take the bounded positive bump on \(I\)
\[
             b_{\rm raw}=\frac{q}{\lambda_*-2\sigma f},
\]
extended by zero on the complement and periodically to the line. Its norm is at most \(3\cdot10^{-5}q\). For \(z=E-t_*q,E+t_*q,E-g_*q\) we count crossings of \(z\) as the bump is increased from zero to full strength. The number of eigenvalues moved from below \(z\) to above equals the number of eigenvalues of \(K_\theta(z)+2\sigma f\) strictly above \(\lambda_*\), provided equality does not occur.

Here are details. With multiplier \(0<t\le1\) on the bump, solving the old resolvent equation gives equivalence of the kernel at \(z\) with the eigenspace of
\[
  (\lambda_*-2\sigma f)^{-1/2} K_\theta(z)(\lambda_*-2\sigma f)^{-1/2}
\]
at \(1/t\). The equivalence uses restriction and reconstruction from the resolvent. This operator is compact. Count eigenvalues above 1 by the dimension of positive directions after subtracting the identity, and change variables by the invertible positive square root. This gives the count just stated. Since eigenvalues are continuous and nondecreasing in \(t\), and the possible crossing parameters are isolated with the indicated multiplicities, these are precisely the changes of count.

For \(z=E-t_*q,E-g_*q\), \(K_\theta(z)+2\sigma f\) has exactly one eigenvalue above \(\lambda_*\). For \(z=E+t_* q\) it has none. In all three cases equality is excluded. To see this, (I8)–(I9) keep all but the top below \(\lambda_*\) since \(10^{12}g_*+C_0^{-40}<C_0^{-8}/2\). For a fixed unit vector \(u\) supported on the interval, the quadratic form \(k(z)=\langle u,K_\theta(z)u\rangle\) satisfies
\[
                -k'(z)=q\|R_\theta{\bf1}_I^*u\|^2\ge k(z)^2/q.
\]
For a downward change of \(z\) test on the top eigenvector in (I9). Initially the expectation of \(K_\theta(E)+2\sigma f\) is at least \(\lambda_*-C_0^{-40}\). It increases by at least \(t_*\) on the indicated step since \(k>1\). For the upward change, if an expectation at the upper end were \(\ge\lambda_*\), it would be at least \(\lambda_*+t_*\) at \(E\), a contradiction. The same argument rules out the supremum equaling \(\lambda_*\) by taking approximating unit vectors with \(k>1\). This proves the assertion and establishes the claimed isolation before smoothing with widths \(t_*,g_*\).

Finally convolve the raw bump on the period with a nonnegative smoothing kernel of mass one supported within distance \(C_0^{-40}\) of zero. One may use the normalized rescaling of \((1-x^2)^4\) on \([-1,1]\), zero outside, which is \(C^3\), sufficient here. The first two derivatives in sup norm of the smoothed bump are at most \(10^5 q C_0^{80}\) by differentiating the kernel. For any quasi-periodic \(u\) the form change is bounded by
\(2\|b_{\rm raw}\|_\infty C_0^{-40}\|u\|_2\|u'\|_2\),
by integrating the derivative of \(|u|^2\) and applying Cauchy–Schwarz. Min–max, using \(\|u'\|_2^2\) bounded by the original perturbed form plus \(\|u\|_2^2\), gives eigenvalue errors at most \(10q C_0^{-40}\) below 2. This proves the stated bounds at the start of §5. The potential remains nonnegative as an added term, so min–max also gives the claimed upper shift and all sector counts.


## 6. Factoring the new axes and resolving parity [proved]

For each axis let \(e_i^0\) be the periodic ground energy of \(H+b\) from §5. We have \(0\le e_i^0\le3\cdot10^{-5}q\), since the unperturbed periodic ground was zero by (F3) and the zero mean. A positive real periodic eigenfunction exists. Take the modulus of a minimizer and use the weak equation, ordinary differential equation regularity, and uniqueness at a possible zero with zero derivative. Writing \(w_i^{\rm new}\) for its logarithmic derivative, we obtain
\[
    H+b-e_i^0=(\partial-w_i^{\rm new})^*(\partial-w_i^{\rm new})
\]
in every fiber, with mean-zero real \(w_i^{\rm new}\). The log derivative has sup norm at most \(4B^{200}\sqrt q\). Indeed \(v=w_i^{\rm new}-\widetilde w\) satisfies
\(v'=b-e_i^0-2\widetilde w v-v^2\), so at its extrema \(|v|\le2\|\widetilde w\|_\infty+\sqrt q\). Moreover
\[
    \|(w_i^{\rm new})'\|_\infty\le 2\cdot10^5\sqrt{q\log B},\qquad
    \max_{0\le j\le3}\|(w_i^{\rm new})^{(j)}\|_\infty
                          \le10 B^{200}\sqrt q .                     \tag{I10}
\]
For the first estimate use its Riccati equation and (F3). For the others differentiate
\((w_i^{\rm new})'=\widetilde w'+\widetilde w^2+b-e_i^0-(w_i^{\rm new})^2\)
twice. Each derivative of \(b\) needed is bounded by \(10^5 q C_0^{80}<\sqrt q\); the products cost at most \(10^3 B^{400} q<\sqrt q\) using the preceding bounds successively and (I2).

Let \(E_i\) be the value called \(E\) in §5 for axis \(i\). Set
\[
     \beta=g_*/100,\qquad \mathcal T=\sum_{i=1}^3(E_i-e_i^0)+\beta q .
\]
Before scaling, the three selected highest levels in the distinguished sectors have sum within \(6t_* q\) of \(\mathcal T-\beta q\). Every other triple of label sum \(\le M\) lies below \(\mathcal T-g_*q/3\). Every triple of larger label sum lies above \(\mathcal T+.05q\), also counting levels beyond sector \(M\). Indeed one can check these claims before subtracting the common sum of ground energies. For label sum \(M\) and all labels \(r\), use the single-level separation in §5. Otherwise at least two of the three labels differ from \(r\). Each such sector has upper offset at most \(.15005q\) from its grid position, while \(E_i\) has offset within \(10^{-15}q\) of \(.15071q\) at sector \(r\). For lower or higher label sums use the whole grid step and the individual offsets bounded in modulus by \(.151q\). The lowest energy past the gap after sector \(M\) is at least \((M+1-.151)q\) before subtraction. All such comparisons only need the spectral information below 1.3 and nonnegativity of the factored energies. In particular \(|\mathcal T-1|\le q\).

Change coordinates to \(x_{\rm new}=\sqrt{\mathcal T}\,x_{\rm old}\). Use
\[
   L'=\sqrt{\mathcal T}\,L,\qquad
   w_i(x)=\mathcal T^{-1/2}w_i^{\rm new}(x/\sqrt{\mathcal T}),\qquad
   a=B^{201}\sqrt q .
\]
The axial eigenvalues are now divided by \(\mathcal T\). All derivatives through three of the scalar profiles are bounded by \(a\), and the first by \(3\cdot10^5\sqrt{q\log B}\). Use the operator \(P_*\) in §6.1 of the notes with these three possibly different profiles and put
\[
             D_*=\begin{cases}0 & n\text{ even},\\
                       10\beta q\,{\bf e}_3{\bf e}_3^{\mathsf T}& n\text{ odd},
                 \end{cases}
              \qquad P^\#=P_*+D_* .
\]
The diagonal constant matrix \(D_*\) preserves the three-component blocks there. For a block with real vector \(v=(k_1,k_2,k_3)\) of nonnegative square roots of the new axial energies the matrix becomes
\[
             (|v|^2-1)I-vv^{\mathsf T}+D_* .                          \tag{I11}
\]
Count negative eigenvalues beyond the one always present (the smallest is \(\le-1+\|D_*\|\)). There are two such eigenvalues for every triple of label sum \(\le M\), except the unique top triple for odd \(n\), which gives one. There are none for higher label sums. The only calculation needed beyond the above margins is for the top triple. There \(-2\beta q\le |v|^2-1\le-\beta q/2\), and \(k_3^2/|v|^2<1/2\) by its sector. A unit vector in \(v^\perp\) with maximal third coordinate squared has that square greater than \(1/2\). For odd \(n\) its Rayleigh quotient is at least \(3\beta q\), whereas on the two-dimensional plane orthogonal to \({\bf e}_3\) the form is \(\le-\beta q/2\). This proves both the count and the uniform gap by finite-dimensional min–max. In total, by (I6),
\[
     \text{count beyond the first per block}=n,\qquad
                       \|(P^\#)^{-1}\|\le 3/(\beta q).               \tag{I12}
\]
The count will be related to a physical band index in §8.

## 7. Real electric tensor [proved]

We give the substitutions and error checks for §§7–8 of the notes. They only need the profile and first-derivative bounds just proved, the bound on higher derivatives by \(a\), mean zero and (I12). Choose
\[
       \alpha=q^{3/10},\qquad \tfrac12q^{1/6}\le t\le q^{1/6},
       \qquad y_*=\frac{5a^2}{\alpha^2 t},\qquad d=\delta_0/1024 .
\]
Take \(t\) in that range so \(L'\) is a multiple of \(2\pi t\), possible by rounding \(L'/(2\pi q^{1/6})\) up to an integer. Use \(a=B^{201}\sqrt q\) as above. The consequences we need are
\[
 \begin{gathered}
 a\le10^{-7}\alpha,\quad \alpha\le 10^{-20}\delta_0,\quad
 y_*\le .005,\quad\alpha y_*\le q^{.52},\quad t\le10^{-16},\\
 10^{18}\big(a^3+\alpha a^2+\alpha^2t^3+\alpha^2t^2 y_*^2+
       a\alpha t^2+\alpha^2 a+\alpha^4+\alpha^2 t^2 a\big)\le q^{1.01},
 \qquad q^{.01}<C_0^{-100}.                                         \tag{I13}
 \end{gathered}
\]
Indeed \(y_*\le10 B^{402}q^{7/30}\); the powers of \(q\) in the eight terms are respectively \(3/2,13/10,11/10,7/5,17/15,11/10,6/5,43/30\), or larger. Use \(B^{10^5}q^{.001}\le10^{-100}\).

In (36)–(38) replace \(P_*\) by \(P^\#\) and \(V_2\) by \(V_2+D_*\). Thus \(D_0^{\rm mult}\) gets the same \(D_*\) added, while \(V,K_m,A,B_1\) are unchanged for the chosen profiles. In fact \(\|D_*\|\le a^2\); its products with higher degrees are absorbed by (38), even allowing \(10^{16}a^3\) there. To check directly, the form bound \(b\le5a\) in that argument still holds as \(4a+4a^2\le5a\), and \(\|V_2+D_*\|\le4a^2\) leaves the same low degree-two bound \(3000a^2\). The polynomial calculation to that order is unchanged except for the added multiplication term. Use \(\|D_0^{\rm mult}+D_*\|_\infty\le101a^2\), \(|(K_m)_{im}|\le2a^2\) by (39). Then (41) still gives \(\|Y_\nu\|_\infty\le y_*\). Here \(A_Y=8/5\), so the filter bound (45) applies with \(24 t A_Y\le2\cdot10^{-7}\) by (I2). These formulas use only separation by coordinates, including the independence of the diagonal entries of \(Y_\nu\) from the corresponding coordinate.

Use (44)–(46) with the modified multiplication term and period \(L'\). Equation (47) holds because \(\|V\|_\infty\le10^6\sqrt{q\log B}\) by (I10) and scaling, while the remaining deviation from \(m I\) costs at most \(2\alpha^2+6\cdot27\alpha y_*\). These sum to less than \(d^2=10^{20}\sqrt{q\log B}/1024^2\) by (I13). The \(C^3\) bounds by \(a\) suffice for (48)–(49). In §8.3 of the notes use \(5a\) instead of \(400\sqrt{qB}\) for the cubic estimate. The pure fast cubic term still vanishes there. The constant scalar matrix in \(M_0\) still makes zero contribution to the quadratic term. Consequently by (I13) the resulting electric tensor \(\mathcal E\) satisfies
\[
 \left\| S(C^2-\mathcal E) -
       (B_1 Q)^* S(P^\#) (B_1 Q)\right\|\le q^{1.01} .                \tag{I14}
\]
Here \(C=\operatorname{curl}\); \(Q\) is the last congruence in §8.3 there. All the derivative and product identities are valid with the finite smoothness in §5 above. Alternatively, prove the identities for smooth periodic approximations converging in \(C^3\) for the \(w_i\), and pass to the limit on low projections by the same norm estimates and (35).

By (I12),(35) and \(\|(B_1Q)^{-1}\|\le2\), the congruent Schur complement in (I14) has inverse norm at most \(12/(\beta q)\). Since \(q^{.01}<C_0^{-100}\), (I14) proves equality of the two negative inertias, and the electric Schur complement has inverse norm \(\le 24/(\beta q)\). By the Lipschitz estimate of §8.3 of the notes the electric and magnetic equations for \(\mathcal E\) exclude all fibers throughout
\[
                    |\lambda-1|\le b_*,\qquad
                              b_*=\beta q/10^5 .                     \tag{I15}
\]


## 8. Physical count and scalar realization [proved]

### 8.1 Relative count from a finite Schur complement

We justify taking the negative eigenvalue count of the **low** Schur complement, without counting the infinite longitudinal space. Fix any nonzero reduced quasi-momentum. Put \(m_U=\#\{p:|p|\le2\}\) in its reciprocal translate, counting momenta once each. We claim
\[
 \begin{split}
   n_-\big(S(P^\#)\big)-m_U
       &=\text{count in (I12)},\\
   n_-\big(S(C^2-\mathcal E)\big)-m_U
       &=\text{number of magnetic levels for \(\mathcal E\) below 1}.
 \end{split}                                                         \tag{I16}
\]
Here \(n_-\) counts strictly negative eigenvalues. The proof uses continuous comparisons from the free operator, and applies even when the free operator has eigenvalues at the threshold.

For the first formula vary \(w_i\) to \(t' w_i\) and \(D_*\) to \(t'D_*\), \(0\le t'\le1\), and subtract \(zI\) from the operator. For the second vary \(\mathcal E\) to \(\mathcal E_{t'}=I+t'(\mathcal E-I)\) and use \(C^2-(1+z)\mathcal E_{t'}\). In both cases take \(|z|<.01\). Throughout, the high blocks have bounded inverses by (35) and the small form perturbations of \(T\), also with this \(z\). The low Schur complements are continuous in both parameters. For each fixed \(t'\), they decrease strictly in \(z\) with derivative bounded above by \(-I_U/2\). Indeed extend each low vector \(u\) to \(u+v\) by solving the high equation with zero high output. In the quadratic form on this extension the terms from differentiating \(v\) vanish, since \(v'\) is high and the high equation holds. The remaining derivative is \(-\|u+v\|^2\) or \(-\langle u+v,\mathcal E_{t'}(u+v)\rangle\). Differentiability follows by the inverse identity on the high space. The nullities equal those of the full equations by the same high elimination.

In the first case count the second and third ordered eigenvalues of each block (I11) below \(z\), using the current profiles and \(t'D_*\). The first stays below \(-.9\). For the second case count magnetic eigenvalues below \(1+z\). In each case these counts change with \(z\) through the very same kernel dimensions as the Schur complement. For the second, the kernel correspondence at positive squared frequency follows in both directions by \(E=\mathcal E_{t'}^{-1}CH_{\rm mag}\), \(H_{\rm mag}=CE/(1+z)\), using the weak equations. The counts on a compact neighborhood of the thresholds involve only finitely many levels uniformly in \(t'\) for the fixed cell. They are locally constant in \(t'\) at a value of \(z\) where there is no kernel. This follows by min–max for the axial squared operators and continuity of the \(3\times3\) matrices in the first case, and by form comparison in the second. Only finitely many labels are needed by comparison with free energies, using the triangle inequality for \(\|(\partial_i-t'w_i)u\|\) in the first case.

It follows that at each \(t'\) the difference between negative inertia and the corresponding count is constant in \(z\), including at crossings by strict counts on both sides. It is locally constant in \(t'\) by choosing a \(z\) with no kernel there. At \(t'=0\) the free count in either case consists of two modes for each \(|p|^2<1+z\), all in \(U\). The low Schur complement has also exactly one negative longitudinal mode per momentum in \(U\). This proves (I16) by connectedness. Hence by (I14) the magnetic count for \(\mathcal E\) below (I15) is exactly \(n\).

### 8.2 Scalar limit, count and primitive cell

Follow §9.2 of the notes using \(\delta_0,L',b_*\) here. The sampled tensor \(\mathcal E_c\) still has count \(n\) by the stated min–max comparison there and has no spectrum in \([1-b_*/2,1+b_*/2]\). With \(c_0=1+\delta_0/2\) and scalar products of layers (50), the exclusion (51) holds for all sufficiently fine layers by the same contradiction proof. It remains to verify the count for these scalar media.

Fix just one nonzero quasi-momentum in that cell. The magnetic resolvents shifted by \(+1\) for the scalar media converge in operator norm to the one for \(c_0\mathcal E_c\) on the fixed solenoidal space. In fact for unit right sides converging weakly along a subsequence use the same weak limits as in §9.2 there. The magnetic solutions are bounded in \(H^1\) by coercivity and solenoidality, and now \(C_k E_j=f_j-H_j\) is bounded with weak limit \(f-H\) in the notation of that argument. This is enough for the product convergence with the local correctors, which only uses a bound on curl. The weak equations hold for all tests by transverse projection of the solenoidal right sides. Thus every strongly converging solution subsequence has uniquely determined limit \((M(c_0\mathcal E_c)+1)^{-1}f\), writing \(M\) for the fixed-fiber magnetic operator here. Since the limiting resolvent is compact, norm convergence follows by contradiction using a sequence of unit right sides and extracting such subsequences. The nonzero eigenvalues of these compact positive resolvents in decreasing order converge by the variational formula, or directly by bounding every Rayleigh quotient change by the norm difference. This proves count \(n\) at squared frequency \(1/c_0\) for sufficiently fine layers. The count is the same for every nonzero quasi-momentum by uniform exclusion and continuity on the punctured reciprocal torus as in §9.1 of the notes. At zero one may approach along a ray, retaining the plane perpendicular to that ray at the constant mode. All other planes converge by the rotation argument there, so two zero modes give the same count.

We may ensure that the full period group is \(L'\mathbb Z^3\). Mix the resulting scalar dielectric with a proportion \(\epsilon\in(0,b_*/100)\) of
\[
     1+\delta_0/2+(\delta_0/12)
                            \sum_i\cos(2\pi x_i/L').
\]
This preserves the bounds and changes the coefficient by at most \(\epsilon\) in sup norm. By comparison the ordered eigenvalues thus change by factors between \(1-2\epsilon\) and \(1+2\epsilon\). The count persists and the interval with radii \(b_*/4\) in (51) remains excluded. Avoid at most three mixing values canceling any of the three displayed Fourier harmonics, so every period has each coordinate in \(L'\mathbb Z\) by translation of Fourier coefficients. In particular the index is measured with a primitive cubic cell.

By §9.1 there is an actual bounded gap with spectral endpoints, positive lower end and relative width at least \(b_*/2\). Since \(b_*/2=C_0^{-12}q/(2\cdot10^7)\ge10^{-840}n^{-1/3}\), and the side in wavelengths is bounded by \(L'\le10^3 n^{1/3}\) as in (I4) and (51), this proves (I1). \(\square\)

## 9. Tests and qualifications

**Numerical.** `scripts/test_indices.py` checks the two winding counts in a periodic example by scalar Fourier truncation, the convolution identities, parity, the two sizes of adjustable coefficients and arithmetic bounds. In its small artificial count sequences it uses a larger local adjustment to make the equalities of counts needed for the unit steps. The proof obtains those equalities by the pair count for very large \(M\). `scripts/test_defect.py` checks the fourth-moment inequality on random nearly degenerate real matrices and on the resolvent of a finite periodic chain. It tests phase dependence, the count across the added perturbation, the smoothing estimate, the block splitting, the signed Dirac count, Schur inertias and scale inequalities. The special level of the chain at .37 stayed within \(4\cdot10^{-15}\) at four boundary phases. The additional test `scripts/test_continuum_defect.py` takes (7) with a single gap from .5 to 1.5, repeats the resulting background 64 times, and applies the same perturbation test by Fourier collocation. It uses 12 and 18 mesh points per background period and four phases. At both resolutions the uncorrected background edges were within \(3\cdot10^{-10}\) of the two endpoints. After adding the perturbation, the level aimed at .575 varied by less than \(10^{-10}\) across the four phases, with spacing above .005 from the next lower level. Three-point smoothing changed the level by less than \(4\cdot10^{-7}\). Outputs are under `output/`. The F comparison, curl comparison and layer checks are listed in §10 of the notes. These tests do not instantiate the enormous period required for (I1).

**Failed approaches and limitations.** Simply choosing three axial winding sequences always counts products twice in the unperturbed curl separation. Moreover, cutting off one level near an axial edge without controlling its width does not by itself give a separated product level, since the other two edge levels also disperse across their phases. The supported perturbation and (I8) are used to make that dispersion sufficiently small. This result provides no bound on the finest scales of the layers and does not treat arbitrary specified shapes of the primitive cell. The index claim uses no unproved asymptotic band-index conjecture.

