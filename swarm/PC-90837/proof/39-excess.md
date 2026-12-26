# XXXIX. Bounding a boundary and a trace by exposing four strand ends

**Proved.** For the exact homogeneous even ring let \(D_t\) be the signed heat shifted to norm one and embedded on \(m=bn\) strands by the two symmetric projections as in XIII.1. Write \(v\) for the signed unit ground vector, \(a\) for the unnormalized all-ones vector, and
\[
 B(t)=\log\frac{\langle a,D_t a\rangle}{\langle a,v\rangle^2},
 \qquad R(t)=\operatorname{Tr}D_t.
\]
For either spin parity and \(t>0\),
\[
 \boxed{\quad
 0\le B(t)\le\frac{6n}{t}(1+\log(1+bt))^2,\qquad
 0\le\log R(2t)\le\frac{12n}{t}(1+\log(1+bt))^2 .
       \quad}                                                \tag{XXXIX.1}
\]
The second bound supplements (XXVIII.5), which can be much better when \(t\gg n\). The first controls a product boundary, whose overlap with the ground state may itself be exponentially small. Both bounds use a charge estimate **inside a slab** with variable fields at its two ends. The argument does not rely on a sign of any mixed energy derivative at an opposite Néel boundary.

## XXXIX.1 A general positive contraction

Consider a nonnegative occupation-preserving matrix \(D\) on \(l\) bits with stable symbol as in XXV, invariant under simultaneous bit complementation. Let \(g\) be a nonnegative real stable vector with the same complement symmetry, supported at half filling. Use the bit basis, \(X=\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)\), \(A(h)=(e^{hX})^{\otimes l}\), and put
\[
       Z(h,k)= g^T A(h) D A(k) g,\qquad L(h,k)=\log Z(h,k)
\]
assuming \(Z>0\) for \(h,k\ge0\). Weight each word configuration in this product by its nonnegative contribution divided by \(Z\). Write \(V(h,k)\) for the expectation of the square of the sum of the \(l\) signs \(+1,-1\) (bits 0,1) just inside the left end of \(D\). This sum agrees with the one at its right end by occupation preservation. Then
\[
 \begin{split}
 &0\le L_h,L_k\le l ,\\
 &|L_{hk}|\le
        16\,\frac{x y}{(1-x)(1-y)}\,V(h,k),
         \qquad x=e^{-2h},\quad y=e^{-2k},\quad h,k>0 .        \tag{XXXIX.2}
 \end{split}
\]

Here is the four-bit calculation. Remove a single gate at each end, at arbitrary positions \(i,j\). Label the exposed bits in order from left to right by their signs \(a_1,a_2,a_3,a_4\), the middle two touching \(D\). Normalize the remaining array to a probability before replacing the gates, with expectation denoted by \(E\). This array has stable generating polynomial with alternating bit complements. Indeed the two exposed bits of \(D\) use the output variable and complemented input variable. On the left \(g\) is used with complemented variables, on the right with ordinary variables. Complementation of all variables preserves real stability by inversion. Every included one-bit gate has stable symbol, by the positive-determinant fractional-linear change in XIX.1 (or the two-variable test). Contracted bits are eliminated by coefficient extraction as in XIII.1. Thus the signs in the stable orientation are, up to common negation, \((-a_1,a_2,-a_3,a_4)\). The open array is invariant under simultaneous negation, so odd moments vanish. The two-variable test at arguments 1 gives nonpositive covariances of any pair of the oriented signs. Consequently
\[
 p=Ea_1a_2,\quad q=Ea_3a_4,\quad
 r=Ea_2a_3,\quad s=Ea_1a_4,\quad
 u=-Ea_1a_3,\quad w=-Ea_2a_4
\]
are all nonnegative. Set \(v_4=Ea_1a_2a_3a_4\). Contracting the first two bits with the identity gives \(q+v_4\ge0\) by the same test for the remaining pair. This also holds for a zero contraction. Likewise \(p+v_4\ge0\).

We need
\[
                         |v_4-pq|\le 4(r+s+u+w).              \tag{XXXIX.3}
\]
In the oriented signs, reweight by the two factors \(1+\alpha\,\text{sign}_2,\ 1+\beta\,\text{sign}_4\), with \(|\alpha|,|\beta|<1\). This is positive variable rescaling up to a constant. The nonpositive covariance of signs 1 and 3 gives
\[
 (-u+v_4\alpha\beta)(1-w\alpha\beta)
              \le (p\alpha+s\beta)(r\alpha+q\beta).
\]
Take \(\alpha=1/2,\ \beta=\pm1/2\). The upper bound on \(v_4\) is \(4u+(p+s)(r+q)/(1-w/4)\), and the lower bound is \(-4u+(p-s)(q-r)/(1+w/4)\). Using that all six pair parameters lie in \([0,1]\) gives (XXXIX.3).

Replacing the gates multiplies the weights, up to \(e^{h+k}/4\), by \((1+x a_1a_2)(1+y a_3a_4)\). Its normalizer is
\[
                 Z_{ij}=1+px+qy+v_4xy\ge1 .
\]
In particular a logarithmic derivative with respect to that one \(h\) lies in \([0,1]\), by the nonnegative correlation \(p+yv_4\) and \(1+yq\ge p+yv_4\) (or by monotonicity of the original gate entries for the lower bound). The mixed log derivative with respect to the two individual gate parameters is \(4xy(v_4-pq)/Z_{ij}^2\). Summing over \(i,j\) gives the uniform mixed derivative.

It remains essential to bound the sum of the *absolute* pair parameters. Let \(R,S,U,W\) be the sums over \(i,j\) of \(r,s,u,w\) respectively divided termwise by \(Z_{ij}\). In the restored measure the four correlations across the two gates are
\[
 \begin{array}{ll}
     R-xU-yW+xyS=V,           & S-xW-yU+xyR=0,\\
     -U+xR+yS-xyW=0,          & -W+xS+yR-xyU=0 .
 \end{array}                                                  \tag{XXXIX.4}
\]
Indeed expand the restored factors in the \(a_2 a_3,a_1a_4,a_1a_3,a_2a_4\) moments and sum. Any sum containing an outer total sign vanishes identically by the support of \(g\). Thus \(U=xR,\ W=yR,\ S=xyR,\ R=V/((1-x^2)(1-y^2))\). It follows that
\[
                   R+S+U+W=\frac{V}{(1-x)(1-y)} .
\]
Using \(Z_{ij}\ge1\) and (XXXIX.3) proves (XXXIX.2).

## XXXIX.2 Uniform charge in the interior

We use the following two contractions.

1. Use \(D=D_t,\ g=v,\ l=bn\).
2. Use \(D=D_t\otimes D_t,\ l=2bn\), and \(g\) the product on corresponding bits of the two copies of \(01+10\). The normalization of \(g\) cancels. It has stable polynomial, is supported at half filling and is complement invariant.

All requirements above follow from XII.2 and XIII.1, with complement symmetry of the signed ground vector by positivity and the commuting bit reversal. In both cases the contraction is positive even at zero fields by direct projection on the ground state. With \(a_0=1\) or 2 denoting the number of copies, we have
\[
                            V(h,k)\le a_0 n/t .                \tag{XXXIX.5}
\]

In detail, insert a real field \(f\) for the total physical \(S^z\) in the slab of length \(t\), on all copies. The moment generating function of the inner sign sum at argument \(ft/2\) is exactly the resulting ratio, by conservation. It is bounded by \(\exp(a_0 n t f^2/8)\). Use the reflection proof of (XXXVIII.2) with a common list of bond fields on the copies, quadratic cost repeated on each copy, ending with constant bond field \(f/2\). We give the checks specific to these ends.

In the first case keep the two ground vectors in physical notation. At any spatial reflection through opposite bonds they are mirror matrices which are positive semidefinite up to phase by XXXVI.1. In the expansion in the crossing terms, decompose each of these matrices into positive sums of \(w w^\dagger\), so each summand is a vector times its time-reversed mirror across that cut. The phases cancel between the two ends. The gates \(A(h), A(k)\) are site products of exponentials of a staggered first-component spin in physical coordinates, since the sign change negates \(X\) on the even sites. Each is a product on a half and the time-reversed mirror on the other, since reflection interchanges sublattices and time reversal negates spin. They may thus be included in the two one-side expressions in Cauchy–Schwarz. The sum over the decompositions is included in that inequality.

In the second case \(g\) is a site product in the doubled system. In physical coordinates it is, up to phase, a product of the same real pairs on both sublattices, since the two simultaneous Marshall changes on an even site give a fixed sign per pair. Spin time reversal of both bits preserves \(01+10\) up to sign. Symmetric projections at the ends of each heat are also site products commuting with time reversal. Thus the same argument works, including the gates. Reflected field lists remain common to the two copies.

In each case the sign in the expansion of the cut interactions is the one in XXVIII.2, and the cost cancellation at the cuts is unchanged. The full products for all real fields are nonnegative in the signed basis, so maximization and selection by the fewest nonzero fields apply. The generating function bound gives (XXXIX.5) by its second derivative at zero, the mean being zero by bit reversal.

## XXXIX.3 Integration

Integrate the mixed derivative over \([0,H]^2\). For \(H\ge u=(1+bt)^{-1}\), the part outside \([u,H]^2\) costs at most \(2l u\) in absolute value, since the first derivatives belong to \([0,l]\). In the remaining square use (XXXIX.2), (XXXIX.5) and 
\(\int_u^\infty (e^{2h}-1)^{-1}dh=-\frac12\log(1-e^{-2u})\).
We get
\[
  \left|\log\frac{Z(H,H)Z(0,0)}{Z(0,H)Z(H,0)}\right|
    \le 2lu+\frac{4 a_0 n}t[-\log(1-e^{-2u})]^2
    \le \frac{6a_0 n}t(1+\log(1+bt))^2,
\]
using \(1-e^{-2u}\ge e^{-1}u\) for \(0\le u\le1\).

Send \(H\to\infty\). Up to a scalar, \(A(H)\) converges to the projection on the all-ones vector. In the first contraction \(D_tv=v\), giving exactly \(B(t)\) on the left without the absolute value. In the second use unnormalized \(g=\sum_z |z,z^c\rangle\), so \(g^TDg=\operatorname{Tr}D_{2t}\), and the contraction between \(g\) and the all-ones product through \(D\) is \(a^TD_{2t}a\), by complement symmetry. The resulting log ratio is
\[
                   2B(t)-2B(2t)+\log R(2t).
\]
The spectral expansion makes \(B(t)\) nonnegative and nonincreasing, proving (XXXIX.1).

**Numerical.** `diagnostics/four_ends.py` checks the cancellation (XXXIX.4), inequalities at the four open ends, both types of contraction, and the boundary excess against the direct estimate. The exploratory comparison of opposite product boundaries in `diagnostics/opposite_checks.py` is unnecessary for the proof.

