# LIV. Short circumferences with the leading coefficient

**Proved.** The methods giving XV and LIII determine the gap in a second large-spin regime. Use \(A_S=e^{\pi S}/S,\ T_S=A_S/(2S)\) as in LIII. Along any sequence of integer spins tending to infinity and even rings such that \(n/A_S\to0\) and \(\log n/\log S\to\infty\),
\[
        \boxed{\displaystyle
          \frac{n\gamma_n(S)}{4\pi S}\log\frac{A_S}{n}\longrightarrow 1.}
                                                               \tag{LIV.1}
\]
In particular if \((\log n)/S\to\alpha\in[0,\pi)\) and \(\log n/\log S\to\infty\), the limit of \(n\gamma_n\) is \(4\pi/(\pi-\alpha)\). For the scaling function in LIII this gives
\[
             x\log(1/x)\,g_1(x)\longrightarrow 2\pi
                                \quad(x\downarrow0).           \tag{LIV.2}
\]
We first establish two estimates on finite classical cylinders. Here and below a power sum is tested before taking any limit in a dimension or a period.

## LIV.1 Uniform contraction of the rotations

As in XIII.3 let \(l\) be the classical width, \(w\) the height, \(b\) the precision and \(a=bl\). Uniformly in either row in that section, take the density \(p\) proportional to \(\exp(b\sum v_i\cdot g v_i')\) on \(SO(3)\). For any finite-dimensional unitary rotation representation of spin \(j\) put \(U_p=\int p(g)U(g)\,dg\). Then
\[
                      \|U_p\|\le (1+j(j+1)/a)^{-1/2}.        \tag{LIV.3}
\]
To prove it let \(D_i\) differentiate along left multiplication by rotations about the \(i\)-th axis, at unit angular speed, and \(L_i\) denote the skew generators of \(U\). The real functions \(s_i=D_i\log p\) are centred and their covariance is bounded above as a matrix by \(a\,1_3\). Indeed in every unit direction this follows by integrating the second derivative as in XIII.3. For a unit vector \(v\) put \(m=U_p v\). We have
\[
        L_i m=-\int p(g)s_i(g)(U(g)v-m)\,dg .
\]
The map \(f\mapsto(\int p s_i f)_i\) has squared norm at most \(a\) from \(L^2(p)\) by the covariance bound on the adjoint. Apply it componentwise. The sum of the squared norms on the left is \(j(j+1)\|m\|^2\), and hence is bounded by \(a(1-\|m\|^2)\). This proves (LIV.3).

The convolution of \(w\) such densities, also allowing inverse densities, differs from one uniformly by at most
\[
       \sum_{j\ge1}(2j+1)^2 (1+j(j+1)/a)^{-w/2}
                   \le C(1+2/a)^{-w/2},\qquad w\ge8(a+2).    \tag{LIV.4}
\]
For the inequality divide by the \(j=1\) power and bound the remaining factor by \((1+j(j+1)-2)^{-4}\), using \((1+t/(a+2))^{a+2}\ge1+t\). For completeness, the expansion can be seen using only tensors of the defining representation. Their irreducible summands have integer weights for an axis by \(2\pi\) periodicity. The raising and lowering argument of XII, applied to the self-adjoint generators \(iL_i\), gives integer spin \(j\), dimension \(2j+1\), the stated quadratic Casimir and unitary equivalence for equal \(j\). The matrix elements at different \(j\)'s are orthogonal in Haar area, with squared norm \(1/(2j+1)\) and orthogonal entries at equal \(j\) in one fixed basis. Indeed averaging \(U_j(g) C U_k(g)^*\) over \(g\) gives an intertwiner, zero between inequivalent irreducibles by its kernel and range. An endomorphism intertwining an irreducible is scalar by an eigenspace, and the trace fixes the scalar. Use elementary matrices for \(C\). This proves the orthogonality assertion. Matrix coefficients of the convolution are matrix products of the individual integrals by change of variables. Its orthogonal expansion thus has each spin contribution bounded in supremum by \((2j+1)^2\) times the product of operator norms, by the trace bound against a unitary. This absolutely convergent expansion agrees with the continuous function since each density, and hence the convolution, is a uniform limit of polynomials in rotation entries, by Taylor expansion and integration. The complex conjugate basis can equally be used. This proves (LIV.4). Averaging rows as in XIII.3 gives
\[
          \left|1-Z_b^{\rm cl}(l,w;A)/Z_b^{\rm cl}(l,w;1)\right|
                  \le C(1+2/a)^{-w/2}                         \tag{LIV.5}
\]
for any proper rotation if \(w/a\to\infty,\ a\to\infty\). It matters here that the prefactor has no positive power of \(l\).

## LIV.2 A large eigenvalue on a thin classical cylinder

Let \(b\to\infty,\ l\ge4\) even and \(\log l=o(\sqrt b)\). We claim that for **any** even height \(w\ge4\)
\[
     p^{\rm cl}(l,w)\ge \tfrac12 \exp[-(1+o(1))w/(bl)].       \tag{LIV.6}
\]
The \(o(1)\) depends only on \(b,l\). We prove this by testing the average spin of a row. An estimate treating its three components separately would lose a factor \(3/2\) in the exponent.

First, on an even-by-even torus with this ferromagnetic interaction and any real vectors \(h_e\), the integral of \(\exp[-b\sum_e |d_e q-h_e|^2/2]\) is maximized by zero shifts. In fact a maximum exists by coercivity in the shifts. Choose a maximizer with the fewest nonzero edges. Cut through a nonzero shift and the opposite parallel seam. For every crossing edge write the exponential as the expectation of
\(\exp(i\sqrt b\,Z\cdot(d_e q-h_e))\) for an independent standard normal \(Z\). The two half integrals then pair in Gaussian \(L^2\) with a unit-modulus factor for the shifts. Cauchy–Schwarz bounds the answer by the geometric mean of the two integrals obtained by copying each half by reflection, with zero shifts on the cut and with internal shifts transported with the edge orientation. Their mean number of nonzero shifts is strictly smaller, contradicting minimality. Thus in the unshifted probability law
\[
         {\mathbb E}\exp\Big(\sum_e v_e\cdot d_e q\Big)
                    \le \exp\Big(\sum_e |v_e|^2/(2b)\Big).   \tag{LIV.7}
\]
In particular all moments of a single real linear form of this kind are bounded in absolute moment of order \(p\) by \(C_p(\sum |v_e|^2/b)^{p/2}\), using both exponential tails.

For this calculation take an auxiliary even height \(W\ge l\), arbitrarily large. Put \(M_t=l^{-1}\sum_{i=0}^{l-1} q_{i,t}\). On one row,
\[
 {\mathbb E}|q_{i,t}-q_{j,t}|^{2p}\le C_p((1+\log l)/b)^p,\qquad
 {\mathbb E}(1-|M_t|^2)^p\le C_p((1+\log l)/b)^p             \tag{LIV.8}
\]
for \(p\ge1\) fixed. To see the first use (LIV.7) with a flow of divergence the difference of the two point masses, obtained by applying \(d(d^*d)^{-1}\) to this difference on mean-zero fields. Its squared norm is bounded by
\[
 \frac4{lW}\sum_{k\ne0,j}
           \frac1{4\sin^2(\pi k/l)+4\sin^2(\pi j/W)}
                          \le C(1+\log l)
\]
using complete centered frequency grids. For a fixed \(k\ne0\), bound the \(j\) average by a constant times \(l^2/(W k^2)+l/|k|\) by integral comparison. The second assertion follows from
\(1-|M_t|^2=(2l^2)^{-1}\sum_{i,j}|q_{i,t}-q_{j,t}|^2\)
and convexity.

Put \(h=\lfloor b^{1/3}\rfloor\), take \(W>2hl\), and form the \(h\) vectors
\(U_j=\sqrt b(M_{(j+1)l}-M_{jl})\), \(0\le j<h\).
For any test vectors \(v_j\), (LIV.7) gives
\[
                  {\mathbb E}e^{\sum v_j\cdot U_j}
                           \le e^{\frac12\sum |v_j|^2}.
\]
Indeed the \(l^2\) vertical bonds for each difference are disjoint between intervals and have common coefficient \(\sqrt b\,v_j/l\). Thus for any fixed plane projection \(P\) in three dimensions, \(0<\alpha<1/2\),
\[
          {\mathbb E}\exp\Big(\alpha\sum_j |P U_j|^2\Big)
                                    \le(1-2\alpha)^{-h} .
\]
This follows by testing on independent standard normals in that plane times \(\sqrt{2\alpha}\), and integrating. Even the **supremum** over planes of \(\sum |P U_j|^2\) has expectation at most \((2+o(1))h\). Take a net of unit normals of mesh \(1/h\), cardinality \(O(h^3)\) by intersecting small cubes. The net error is at most \(C h^{-1}\sum |U_j|^2\), of expectation \(O(1)\) from the linear bound. Use the sum of the exponentials and Jensen to bound the expected maximum on the net by
\((\log(C h^3)-h\log(1-2\alpha))/\alpha\), with \(\alpha=h^{-1/3}\) for large \(h\).

Choose \(n_0=M_0/|M_0|\), arbitrary unit at zero. The omitted normal components have \({\mathbb E}|n_0\cdot U_j|^2=o(1)\) uniformly for \(j<h\). In fact with \(X=M_{jl},Y=M_{(j+1)l}\),
\[
         n_0\cdot U_j=\tfrac{\sqrt b}{2}(|Y|^2-|X|^2)
                         +(n_0-(X+Y)/2)\cdot U_j .
\]
The first squared expectation is \(O((1+\log l)^2/b)=o(1)\) by (LIV.8). For the second use the bounded fourth moment of \(U_j\) and Cauchy–Schwarz. We have \({\mathbb E}|n_0-M_0|^4\le C((1+\log l)/b)^4\) by (LIV.8), and \({\mathbb E}|M_{jl}-M_0|^4\le C(j/b)^2\) by summing the disjoint flow. These prove the assertion. Translation invariance and the supremum estimate now give
\[
 {\mathbb E}|M_l-M_0|^2\le (2+o(1))/b,\qquad
 \frac{{\mathbb E} M_l\cdot M_0}{{\mathbb E}|M_0|^2}
                       \ge 1-(1+o(1))/b .                    \tag{LIV.9}
\]

Use the row transfer quadratures of XVIIa, with largest eigenvalue normalized to one. For fixed \(b,l\) we may take \(W\) sufficiently large that the error in replacing the \(W-l\) return steps by the leading line is at most \(b^{-3}\) uniformly over quadratures, as in LIII.2, including the same estimate for the denominator observable. Then let the quadrature be sufficiently accurate for (LIV.9). For each component of \(M\) the row multiplication operator \(A_i\) has \(A_i e\perp e\) for the leading vector \(e\) by inversion. With \(\lambda\) the next modulus, the numerator on that line is bounded above by \(\lambda^l\sum_i\|A_i e\|^2\), where the sum is the denominator on the line. It is bounded away from zero by (LIV.8). Thus \(\lambda^l\ge 1-(1+o(1))/b\). Using \(p^{\rm cl}\ge\log(1+\lambda^w)\ge\lambda^w/2\) and taking the quadrature limit at the desired height proves (LIV.6).


## LIV.3 Starting the comparison with logarithmic cost

Use the parameters fixed in XI, with dyadic \(L\). Choose the least \(j\ge0\) for which
\[
              a=n/L^{N-j}\ge(\log H_j)^8,\qquad J=H_j .
\]
Such \(j\le N\) exists eventually since \(H_N\sim S/2\) and \(\log n/\log S\to\infty\). Since \(n/L^N\to0\), \(j\to\infty\). By minimality \(a\le L(\log J)^8\). Consequently
\[
  \log(A_S/n)=j\log L-\log a+O(1)\sim 2\pi J,\qquad
           h:=N-j=(\log n-\log a)/\log L\gg\log J             \tag{LIV.10}
\]
where \(\gg\) here means ratio tending to infinity. Take \(m=\lfloor 7a/10\rfloor,\ r=mL^h,\ t_0=r M\tau/S\). We need
\[
                            D(r,t_0)\le C_L\log J.             \tag{LIV.11}
\]
In contrast to (XV.2), the power of the logarithm matters. We detail the small-volume Laplace estimate.

At layer \(j\) use the two squares of sides \(m,2m\), which exceed all required \(C_L R_j\). Compare the long ordinary and quantum runs with their bulk scalars removed by (XIV.5). The difference of exponents per site is smaller than every inverse power of \(J\) since \(h/\log J\to\infty\). Everywhere the kinetic exponent is nonpositive and the other exponent terms are bounded in modulus by \(o(1)\) in total over either square, by (IV.4), the graph masks and (IV.8), since the volume is \(O_L((\log J)^{16})\). The covering factor is one when all edges are good and has modulus at most \(e^{V w_j}\) at volume \(V\). Where some edge is bad the direct energy costs at least \(c p_j^2\), with \(p_j=(\log J)^{P_0}\) from IV. We may fix \(P_0>30\) in addition to the previous requirements. Thus the *absolute* cost of the bad set is \(e^{-c' p_j^2}\), negligible relative to the unmasked ordinary lower bound \(e^{-C_L V\log J}\) on a cap. On the all-good domain the exponents of the two models differ by \(o(1)\) in total. Hence their log moduli after integration differ by \(o(1)\). No reflection estimate on a small square of this size is needed.

On the ordinary square of side \(m\) or \(2m\) let \(K\) denote the full free symbol after \(h\) steps, and \(V\) the volume. Write \(K_{\rm pin}\) for the matrix of that symbol on the square with one site row and column deleted. Its positive determinant is the product of the nonzero eigenvalues divided by \(V\), by the constant normalized null vector (equivalently evaluate the adjugate in an orthonormal eigenbasis). The integral on this square with the scalar removed has log
\[
               -(V-1)\log(2 b_j)-\log\det K_{\rm pin}+o(1).
                                                               \tag{LIV.12}
\]
Indeed on the good set rotate the pinned spin to the pole. The invariant area integral over it is one. Every spin is at distance \(O(m t_j)\) of it, by paths. Use coordinates \((y,\sqrt{1-|y|^2})\) there. The product of area corrections beyond the factors \(1/(4\pi)\) has log \(O(V m^2 t_j^2)\). The kinetic lift can be restored from its truncation by VI with error \(O_L(J V e^{-c_L r_j})\), with \(r_j=\lceil(\log J)^3\rceil\). The longitudinal contribution is \(O_L(J V m^4 t_j^4)\) by the constant kernel and the row bounds. These errors are \(o(1)\). The two pinned transverse Gaussian integrals therefore give (LIV.12) provided the discarded Gaussian probability is \(o(1)\). Every coordinate difference on a bond has Gaussian variance at most \(C_L/b_j\), by ellipticity and \(|d_e y|^2\le\sum|d y|^2\) in the pinned quadratic form. If all transverse edge chords are \(\le t_j/2\), the path bound ensures the square-root chart exists on the whole square and every spin chord is \(\le t_j\). The union bound gives discarded probability \(O_L(V e^{-c_L p_j^2})\), proving the formula.

For any of these symbols and side \(v=m,2m\),
\[
      \log\det K_{\rm pin}
            = v^2 \int_{[-\pi,\pi]^2}\log K(p)\frac{dp}{(2\pi)^2}
                       +O_L(1+\log v).
\]
Indeed use the real ellipticity, strip bound, and zero first jet of VI. Away from zero the Hessian of \(\log K\) has norm \(\le C_L/|p|^2\) by differentiation, and \(\log K=2\log|p|+O_L(1)\) near zero. Compare each nonzero grid value with the average over its centred frequency cell. The linear part integrates to zero and the errors sum to \(O_L(1+\log v)\) by radial summation. The omitted zero cell costs \(O_L(1+\log v)\), as does the division by \(v^2\) in the pinned determinant. Thus in the doubling defect the extensive integrals cancel, leaving \(3\log(2b_j)+O_L(1+\log m)\). The scalar cancellation and comparison above prove (LIV.11).

## LIV.4 Resolving a small temporal twist deficit

Choose integer \(k\) and real \(z\) by
\[
              k=\left\lfloor\min(\sqrt{h\log J},J^{1/4})\right\rfloor,
              \qquad z=\sqrt{k\log J},\qquad d=j+k .
\]
Then \(\log J=o(z),\ z=o(k),\ k=o(h),\ k=o(\sqrt J)\).
At layer \(d\) take \(l_0,w_0\) by rounding \(a L^k,\ z J a L^k\) respectively **up** to multiples of \(2B_T\) from XIV.2. Put
\[
         u=l_0 L^{N-d},\qquad t=w_0 M\tau L^{N-d}/S .
\]
Since \(H_d=J+O_L(k)\), \(B_T\) is at most a fixed power of \(1+\log J\) times a fixed constant. Both sides \(l_0,w_0\) exceed the length and divisibility thresholds of XIV, including that for \(1/t_d\). Also
\[
    0\le(u-n)/n\le e^{-c_L k},\qquad
    t=(1+o(1))z J n/(2S),\qquad t/t_0=O_L(zJ).
\]
The errors in rounding are negligible even after fixed powers of \(J\).

Compare the long ordinary run first with the quantum run and then with the short ordinary run of \(4k\) steps ending at \(d\), as in XIV.3. This is allowed since \(N-d=h-k\ge4k\). The bare precision \(b\) of the latter is \(J(1+o(1))\), because its offset in XIV.3 is at most \(\sqrt{H_d}\), \(H_{d+4k}=J+O_L(k)\) and the logarithmic correction is \(o(J)\). For both the ratio \(Z_\pi/Z\) and the temporal defect \(p\) at \(u,t\), the errors comparing quantum with the short ordinary system are at most
\[
 C_L(1+J)^C L^{2k}\big(\rho^{h-k}+L^{-4(2-\upsilon)k}\big)
                                                 \le e^{-c_L k}. \tag{LIV.13}
\]
Indeed \(l_0 w_0\le C_L(1+J)^C L^{2k}\) and \(h/k\to\infty\). Use (XIV.3), (XIV.5)–(XIV.6) for each comparison. For \(p\) use the identity seam also at twice the height, with unchanged parameter choices. The relative errors are taken against the corresponding untwisted long ordinary integral, so they give log-modulus errors of the same order. The volume constants cancel separately for each description. The short ordinary width and height are now \(l=l_0L^{4k},\ w=w_0L^{4k}\). They satisfy
\[
      \log l=O_L(k)=o(\sqrt b),\qquad w/(bl)=(1+o(1))z .
\]
Therefore (LIV.5) and (LIV.6), with \(k/z\to\infty\) absorbing the errors in (LIV.13), give
\[
  1-Z_\pi(u,t)/Z(u,t)\le e^{-(1-o(1))z},\qquad
                  p(u,t)\ge e^{-(1+o(1))z}.                  \tag{LIV.14}
\]

If \(u>n\), apply (XIII.2) at \(r,n,u,t_0,t\), using (LIV.11) with \(P=C_L\log J\). The length error there is bounded by \(C_L e^{-c_L k} z J\log J\). If \(u=n\) use (LIV.14) directly. For \(p\) apply the secant estimate in (LIII.5) with starting point \(r\), allowing a fixed extra constant because \(n-r\ge c r\) in place of \(n\ge 2r\). Precisely, the residual slope bounds use \(1/(n-r)\) in place of \(1/r\), while the linear coefficient still uses \(1/r\). By the interpolation bounds of LIII.1 and (LIV.11) the corresponding coefficients \(p(r,t),q(r,t),q(r,2t)\) are \(O_L(z J\log J)\). Thus (LIV.14) holds also at \(n\) with the same exponents up to \(o(1)\) inside the parentheses.

Finally \(p(n,t_0)\le4P=o(z)\) by XII.2. The temporal triplet at the gap and the damping of all deleted terms give
\[
 4 e^{-t\gamma_n-4P}\le 1-Z_\pi(n,t)/Z(n,t),\qquad
                 p(n,t)\le 2 e^{4P-(t-t_0)\gamma_n}.
\]
Together with (LIV.14) and \(t_0/t\to0\) they imply \(t\gamma_n=(1+o(1))z\). Use (LIV.10) to obtain (LIV.1). To deduce (LIV.2), for each sequence \(x_i\downarrow0\) choose integers \(S_i\to\infty\) and nearest even lengths to \(x_i A_{S_i}\), making their scaled widths relatively accurate to \(o(1)\) and their scaled gaps within \(o(1)\) of \(g_1(x_i)\) by (LIII.1) at each **fixed** \(x_i\). The spins can also be taken large enough that \(\log n_i/\log S_i\to\infty\). Substitution in (LIV.1) proves (LIV.2).

**Numerical.** `diagnostics/rotor.py` tests the rotation bounds on two representations using angle quadrature, domination on a discrete spherical quadrature of a small torus, the Green sum and plane projection estimates, the normal-component identity, determinant cancellation, and the two exponential scales. The smallest exponential terms are compared in logs to avoid underflow, and the last scalar computation uses 60 decimal digits for the logarithm. The covering comparison and the half-turn interpolation have the checks from XIV–XV.

