# An optional shorter period

**Proved, computer assisted through the original angular and chord estimates.** There is an absolute \(\beta>0\) such that for all sufficiently small \(\delta>0\), one can get
\[
    w\ \ge\ .032\,\delta^{4/3}
    \qquad\text{on a square of side}\qquad
    (N/\pi)^{2-\beta}\sqrt{\lambda_{\rm mid}}
                    \quad\text{in wavelengths}.                \tag{V11}
\]
Here \(N\) is the first integer congruent to 1 modulo 4 at least \((3.75/\delta)^{2/3}\), and the same bounds on \(\sqrt{\lambda_{\rm mid}}\) as in [the main theorem](NOTES.md) apply. Thus the side exponent can be made strictly smaller than \(4/3\). **This supplement has no explicit contrast threshold or numerical value for the exponent improvement.** The primary result with an explicit range does not use it. This does not attain the area lower bound in [complexity.md](complexity.md).

This proof modifies the construction in [polygon.md](polygon.md) and [bounded_product.md](bounded_product.md). An angular step \(h\) gives energy tolerance of order \(h^2\). Rounding on a square grid much coarser than \(h^2\) poses a problem near some rational directions. We use a variable angular step, larger there, and increase the local interaction proportionally to the square of the step. The hard case for the angular estimate is a very small offset where resonances can involve much of the circle. This is treated separately in [warp_angular.md](warp_angular.md).

## 1. Finding the lattice points (proved)

Keep the notation and assumptions of [warp_angular.md](warp_angular.md), in particular \(h=\pi/N,\ \nu=30\beta\), \(\beta\le10^{-7}\) fixed sufficiently small, \(B=h^{-2\beta},\ H=hB,\ d_0=h^{.08},\ \Delta=h^{.04}\). Write \(L=\log N\). Use the square reciprocal lattice
\[
                  \Gamma=\gamma\mathbb Z^2,\qquad
                  \gamma=h^{2-\beta}.
\]
Take as centers the directions of the nonzero integer vectors of lengths \(\le h^{-2\beta}\), once per direction. The number is \(O(h^{-4\beta})\), the set is invariant by \(\pi\)-translation and its angular spacing is at least \(h^{4\beta}\) by the integer determinant of two nonparallel representatives. Construct \(a,f,t_j,a_j,h_j\) as there.

We can satisfy (V2) with \(v_j\in\Gamma\). Target the point with radius \(\sqrt{1+\kappa h_j^2}\) and angle \(f(t_j)\). Within \(d_0\) in the parameter \(t_j\) of a center use simple nearest point rounding. Indeed \(a_j\gtrsim h^{-1.2\beta}\) there, so
\(\gamma/h_j^2\lesssim h^{1.4\beta}\).
Otherwise the target angle is at distance at least \((1-3\nu)d_0\) from every center. Take a rectangle centered at the target point, with radial and tangential half-widths \(4h^{2+\beta},h^{1.9}\). We show it contains a lattice point. After using the corresponding orthogonal axes and dividing by these half-widths, the new lattice has no nonzero dual vector of length \(\le2\), with the dual defined using integer scalar products. Otherwise for some nonzero integer vector \(m\), its two components on the axes satisfy
\[
  |m_{\rm rad}|\le2\gamma/(4h^{2+\beta}),\qquad
  |m_{\rm tan}|\le2\gamma/h^{1.9}.                              \tag{V12}
\]
Hence \(|m|\le h^{-2\beta}\) and \(|m_{\rm tan}|/|m|\le 2 h^{.1-\beta}=o(d_0)\), impossible by separation from the centers.

For the covering implication take a shortest nonzero vector \(u\) of the transformed lattice, complete it to a basis \(u,v\), and reduce the component of \(v\) along \(u\) to length at most \(|u|/2\). Such a completion follows by the Euclidean algorithm because \(u\) is primitive. Then \(|v|\ge |u|\), and the component of \(v\) perpendicular to \(u\) has length \(q\ge\sqrt3|v|/2\). The perpendicular dual vector with dot product 1 with \(v\) has length \(1/q>2\). Thus \(|v|<1/\sqrt3\). Rounding in this basis costs less than 1 in Euclidean distance, proving the assertion about the rectangle. Returning to ordinary lengths, the radial error in (V2) now follows since the transverse error enters the radius only quadratically. Make the choices on one semicircle and reflect for the other.

## 2. Row estimate (proved)

Form \(P\) as in (P3) of [polygon.md](polygon.md) with the new \(v_j\), multiplying the coefficient of every nonconstant pair by \(a_j a_k\). Keep the constant \(g_N\). Throughout this file
\[
 \bar d(p)=(|p|^2-1)/h^2,\qquad J(p)=1+|\bar d(p)|,\qquad R=h^{-200\beta}.
\]
The bar distinguishes this energy from a function in the angular estimate. For every \(p\in\mathbb R^2,\ T\ge1\),
\[
        \sum_{q:\,|\bar d(p-q)|\le T}
                  |\text{coefficient at }q|
                 \ \lesssim\ B^4 L^2\sqrt T                     \tag{V13}
\]
with multiplicities. Here are details since the equal-radius count for each separation in (P5) need not apply.

The vertex angles \(\theta_i\) have spacings between \(c h\) and \(C H\), including after rounding. On a dyadic group with shorter index separations \(m\le l<2m\), \(1\le m<N\), the coefficients are \(O(B^2/m)\). Put \(T'=T+B^2\). We may assume \(T'h^2\le .001\), since otherwise summing the full list gives the claim using \(O(B^2 N L)\). We can also take \(|p|\le4\). For fixed first endpoint \(i\) write \(r_i=|p-v_i|\). A second endpoint \(k\) satisfies
\[
      |r_i^2-2 r_i\cos(\theta_k-\arg(p-v_i))|\lesssim T'h^2.
\]
In fact the error in replacing \(v_k\) by the corresponding unit vector is \(O(H^2)\) by (V2). Consequently the count of \(k\)'s is \(O(1+\sqrt{T'/r_i})\) when \(r_i>0\), by the cosine interval argument of (P6). If \(0<r_i<.1\) it is also \(O(1+T'h/r_i)\), since the cosine must be close to \(r_i/2\), with bounded inverse derivative there. If the allowed cosine error is \(\ge .1\) the latter estimate holds by the full count. We always have the bound \(O(m)\). By separation of the vertices, after removing the nearest one we have
\[
               \sum_i r_i^{-1/2}=O(N),\qquad
               \sum_i r_i^{-1}=O(N L).
\]
Indeed in a disk of radius \(u<1/4\) all selected angles lie in an arc of length \(O(u)\), by projecting the vectors to the unit circle. The second nearest distance is at least \(c h\), and the count is \(O(1+u/h)\). Summing gives both bounds.

When \(m\ge c'/H\) with a small fixed \(c'>0\), we can sum the square-root count over all first endpoints. Including \(O(m)\) for the nearest one and multiplying by \(O(B^2/m)\) costs \(O(B^3\sqrt{T'})\). Otherwise \(q=v_i+v_k\) has length \(2+O(m^2H^2)\) and angle within \(O(mH)\) of \(\theta_i\). Choose \(c'\) small enough that \(|q|>1.9\), so a contributing \(p\) has \(|p|>1/2\). The test on \(p-q\) selects the cosine of \(\arg q-\arg p\) in an interval of length \(O(T'h^2+m^2H^2)\), by replacing the length of \(q\) by 2. Thus there are \(O(\sqrt{T'}+mB)\) first endpoints. For \(m\le\sqrt{T'}\) use \(O(m)\) second endpoints each. For \(m>\sqrt{T'}\), use the square-root count at \(r_i\ge .1\), and at smaller \(r_i\) sum \(O(1+T'h/r_i)\) with the reciprocal bound above, again using \(O(m)\) for the nearest. After multiplying by \(O(B^2/m)\) these bounds cost \(O(B^3 L\sqrt{T'})\) per group. Summing and using \(\sqrt{T'}\le2B\sqrt T\) proves (V13).

In particular as in (P7)–(P8), writing \(\mathcal T_P\) for convolution in a Fourier fiber, we have
\[
     \|J^{-1/2}\mathcal T_P J^{-1/2}\mathbf1_{\{|\bar d|>R\}}\|
             \lesssim B^4 L^2 R^{-1/4}=o(1).                   \tag{V14}
\]
The integration in (P7) and the weighted Cauchy–Schwarz argument are unchanged.

## 3. Variable spacing and additional chords (proved)

As in [polygon.md](polygon.md), take \(p,\xi\in k+\Gamma\) and lift to labels \((\xi,j)\) with \(p=v_j+\xi\), taking **every** \(j\) when \(x=x(\xi)\le .500001\). Here \(x\) is defined as in (V3), and
\[
             \operatorname{Lip}(x)\lesssim 1/(h d_0).            \tag{V15}
\]
Indeed \(1/a(f^{-1}(t))\) has Lipschitz constant \(O(1/d_0)\) by (V1). For two offsets compare their lengths first, then multiply their angular distance by the smaller radius, bounded by a constant times their Euclidean distance. Call a momentum low when \(|\bar d|\le R\).

For a low \(p=v_j+\xi\) with \(|\xi|\le H\),
\[
                    |\xi|/h_j=x+O(h^{.01}).                    \tag{V16}
\]
For \(|\xi|\le h^{1.01}\) this is immediate. Otherwise (V2) and \(\big||p|^2-1\big|\le Rh^2\) yield
\[
 |\sin(f(t_j)-f(t_*))|\lesssim (R h^2+H^2)/|\xi|+h^{1.9}
                        \lesssim h^{.98}.
\]
Hence \(t_j\) is within \(O(h^{.98})\) of \(t_*\) modulo \(\pi\) and \(a_j/a_*=1+O(h^{.9})\). This proves (V16) since \(|\xi|/h=O(B)\). The neighbor spacings at vertex \(j\) are \((1+o(1))h_j\) uniformly, by (V1)–(V2). The vertex nearest in angle to any low \(p\) thus gives a label with \(x\le .5000005\), by (V16) and the radial error \(O(R h^2)=o(h)\). Any qualifying label has angular distance to \(p\) at most \(.51h_j\). Its possible angular interval lies strictly between its two neighbors, so there are at most two labels of \(p\).

Consider any shift \(v_{j+i}+v_{j+l}\) with \(i,l\ne0\) in \((-N,N]\), taking \(p\) low to another low \(p'\). Then either
\[
          |i|,|l|\le C R,\qquad\text{or}\qquad
          \min(|i|,|l|)\le C R,\quad N-m\le C R,               \tag{V17}
\]
where \(m\) is the shorter index separation of the two endpoints. To verify this, replace both vertices by their unit directions and \(|p|\) by 1 at total cost \(O(Rh^2)\) in the difference of squared radii, using \(H^2\le R h^2\). As in §3 of [polygon.md](polygon.md), the trigonometric factorization bounds
\[
 \left|\cos\frac{\theta_{j+i}-\theta_{j+l}}2\right|
 \left|\sin\frac{\theta_{j+i}-\arg p}2\right|
 \left|\sin\frac{\theta_{j+l}-\arg p}2\right|
                         \lesssim R h^2 .
\]
The two sines are \(\gtrsim |i|h,|l|h\) in modulus. Indeed on either path starting from the angular position of \(p\), the gap to the first adjacent vertex of \(j\) on that side is \(\gtrsim h\) by the \(.51h_j\) bound, and further spacings are \(\gtrsim h\). If the cosine has modulus at least \(1/4\) the first alternative follows. Otherwise \(m\gtrsim N\) since the angles differ from the original \(t_j\)'s by \(o(1)\). Hence one index modulus is \(\gtrsim N\), and the cosine has modulus \(\gtrsim(N-m)h\) by spacing relative to the antipode. As \(m<N\), this proves the second alternative. It has total coefficient sum \(O(B^2R^2 h)=o(1)\) per row, by counting choices of the small index and the displacement from its antipode.

For the first alternative assign
\[
      j'=j+N+i+l,\qquad \xi'=\xi+v_j+v_{j+i+l}-v_{j+i}-v_{j+l}.
\]
Uniformly on these edges
\[
       |\xi'-\xi|=O(h^{1.8}),\qquad |x(\xi')-x(\xi)|=O(h^{.72}).
                                                               \tag{V18}
\]
We check also the normalized version of (A4) in [angle.md](angle.md). Use axes along and transverse to \(f(t_j)\), and write \(u=h_j\). For \(|n|\le 2CR\),
\[
 \begin{split}
   (v_{j+n})_\parallel&=1+(\kappa-n^2)u^2/2+o(u^2),\\
   (v_{j+n})_\perp&= n u+O(h^{1.8}).
 \end{split}                                                     \tag{V19}
\]
Indeed \(a_{j+n}/a_j=1+O(Rh/d_0)\). The angle difference from \(f(t_j)\) is \(nu+O(R^2 H h/d_0+h^{1.9})=nu+O(h^{1.8})\). Use (V2) and sine and cosine expansions, with \(R H h^{1.8}+(R H)^4=o(h^2)\). This gives (V19), whence (V18) by cancellation of the linear terms and (V15).

Put \(a=\xi_\perp/u\), a scalar here. The low condition implies \(\xi_\parallel=O(R h^2)\) by (V19) at \(n=0\), \(|\xi|\le H\), and the equation for \(|p|^2\). In \((|p|^2+|p'|^2-2)/u^2\), the terms linear in \(\xi_\parallel\) cancel. By (V19) the result is
\[
        2\kappa-i^2-l^2+a^2+(a-i-l)^2+o(1)
            =2\kappa+2(a-i)(a-l)+o(1).
\]
For example, the squared longitudinal remainders before division are \(O((R h^2+R^2H^2)^2)=o(h^2)\), and the error in the transverse squares is \(O(R H h^{1.8})=o(h^2)\). Changing the divisor for \(|p'|^2-1\) to \(h_{j'}^2\) costs \(O(R^2 h/d_0)=o(1)\). By (V16), \(||a|-x|\lesssim h^{.01}+Rh\), so the cost of replacing \(a\) by signed \(x\) is also \(o(1)\). This proves the energy inequality of (A4) for \(D_j,D_{j'}\) of (V3) with the respective offsets, reflecting the two indices simultaneously if needed. The coefficient after dividing by \(a_j a_{j'}\) has modulus
\[
     \frac{a_{j+i}a_{j+l}}{a_j a_{j'}} |g_{i-l}|
      \le (1+o(1))\frac{2A}{\pi |i-l|}
      \le \frac{.191}{|i-l|}.
\]
Thus the other inequality and the multiplicity requirement in (A4) hold as well.


## 4. Weighted spectral estimate (proved)

Here we detail the changes to §§4–5 of [polygon.md](polygon.md). On the labels let \(\mathcal G\) be the phase-conjugated direct sum of the original \(G\)'s, and \(\mathfrak a\) the diagonal \(a_j\). Use primary interaction \(\mathfrak a\mathcal G\mathfrak a\). In this variant keep the entire first alternative, with no additional index cutoff \(Q_0\) as in [polygon.md](polygon.md). Take \(\mathcal B\) consisting of the first alternative edges of (V17) with both physical momenta low and both labels present, with the coefficients from \(P\). It is Hermitian as before, since the reverse indices are \(-l,-i\). Write
\[
   \widetilde{\mathcal A}=
     J^{-1/2}\big(\bar d-E+\mathfrak a\mathcal G\mathfrak a+
                                      \mathcal B\big)J^{-1/2},\qquad
                 -.0029\le E\le .0167 .
\]
In a compression to the intersection of two intervals of the certificate, one for each sign, retaining all vertices for each retained offset, use
\[
  \mathfrak a^{-1}\big(\bar d-E+\mathfrak a\mathcal G\mathfrak a+
                              \mathcal B\big)\mathfrak a^{-1}
       = D+\mathcal G+\mathfrak a^{-1}\mathcal B\mathfrak a^{-1}
                      -E\mathfrak a^{-2}.
\]
The table applies by (V3), (A3) uses just the table and the square of \(G\), and (A4) holds by §3. The positive comparison (A3p) applies as well for \(x\in[.4699,.500001]\). Indeed the positive dimension of \(D+G\) is \(N+1\) by varying \(\xi\) from zero and using the table. At zero the diagonal differs from \(\kappa I\) by \(o(1)\). In the notation of §2 of [warp_angular.md](warp_angular.md), use the two lists from §B.1 of [angle.md](angle.md) for \(D^0\), with \(\arg\xi\) in that argument replaced by \(t_*+\pi/2\). For \(m\le h^{-.04}\) the diagonal entries have \(o(1)\) errors, small enough to preserve all the level bounds needed there. In particular use the actual mean \(T\) and half splitting \(t\) in the central pair, taking \(h\) small enough for the \(10^{-8}\) estimates. For the remaining indices on the lists the sine in §2 is positive (the sign agrees with the reference by monotonicity of \(f\)), and \(D_j\gg h^{-.02}\). Hence these entries exceed 6.6. The proof of (A6) now applies to the diagonal \(E\mathfrak a^{-2}\) since its entries lie in \([-.003,.017]\). Returning from the normalized matrix to the weighted compression costs a factor at worst \((1-3\nu)^2\) in the lower bound since
\[
                  a_j^2(1+|D_j|)=a_j^2+|\bar d|\ge(1-3\nu)^2 J .
\]
This gives a lower bound of \(4\cdot10^{-5}\).

The same cutoff products in \(x\) as in §4 of [polygon.md](polygon.md) have commutator norms \(O(h^{.72} B^4 L^2\sqrt R)=o(1)\) by (V18), (V13), and symmetry. The argument giving (P12) therefore yields a lower bound \(7\cdot10^{-7}\) for the full \(\widetilde{\mathcal A}\). Use the embedding (P13) with our \(x(\xi)\). The proof of (P14) gives an \(o(1)\) error, for the following reasons.

* On high output labels the primary norm before weighting is at most \(A B^2\), costing \(O(B^2/\sqrt R)\). On low labels the primary diagonal differs from the physical constant by \(O(B^2 h)\), and all other shared-endpoint terms agree exactly since \(\xi\) is preserved.
* The first alternative in (V17) costs \(O(h^{.72} B^4 L^2\sqrt R)\) in row and column sums, by (V18) and (V13) in both directions, using at most two output labels per low momentum. This includes omitted destinations by extending the cutoff by zero.
* The second alternative costs \(O(B^2R^2 h)\) for both sums. For a column fix any one label of the low input. Reverse shifts with \(N-m=O(R)\) either give the same second alternative or have a shared endpoint with this label. There are only \(O(R)\) such shared pairs of coefficient \(O(B^2h)\), and the count of output labels costs at most a factor two.

All errors tend to zero at fixed \(\beta\). Thus the physical low compression has lower bound \(4\cdot10^{-7}\) as there. By (V14) and the diagonal bound on the high block, the final Schur complement step gives
\[
    \big\|J^{-1/2}(\bar d-E+\mathcal T_P)J^{-1/2}u\big\|
                       \ge10^{-7}\|u\|                           \tag{V20}
\]
on every translate of the reciprocal lattice. This proves the analogue of (B2) with the indicated weaker constant for all phase lists.

## 5. The amplitude and errors from higher degrees (proved)

Use [bounded_product.md](bounded_product.md), with these changes. Set aside all terms having either endpoint within \(\Delta\) of a center in the parameter \(t\). They will stay unchanged throughout. Their sum has norm \(o(\sqrt N)\) in expectation of the physical maximum. Indeed there are \(O(N h^{.04-4\beta})\) such exceptional vertices, and at each the sum of the squares of its incident coefficients is \(O(B^4)\) by the reciprocal-index bound. Conditioning on the choices of \(r_j\) in the fourth-root phases, in (B6) the sign pairs are distinct, so the coefficient array of this part of the quadratic form has Frobenius norm \(O(B^2\sqrt{N h^{.04-4\beta}})\). The proof of (P3a) applies with this Frobenius bound also as a bound on the matrix norm. Taking the exponential parameter equal to the reciprocal of four times this positive bound gives an absolute exponential moment bound and thus an \(O(L)\) multiplier on the expected maximum over the mesh of (B7), with interpolation error \(O(B^2L/N^2)\) from the gradient bound \(O(B^2NL)\). This proves the assertion. On all remaining terms \(a_j=a_k=1\). Use the consecutive blocks and averaged product of that proof with \(T_0=64\). To avoid conflict with our \(B\), denote the block length by \(b=\lceil L^2\rceil\). Estimates (B7)–(B8) still hold, since deleting the indicated terms only reduces the counts and magnitude bounds in their proofs, frequencies have length \(\le3\), and the old grid point bound suffices for the shorter period. In particular the symmetry by flipping signs on even vertices still holds. Thus the amplitude bound \(\|Q\|_\infty\le .3798\sqrt N\) has probability at least .9 eventually. Indeed the contribution of the new exclusions is at most \(.0003\sqrt N\) except on an event of probability \(o(1)\).

We give the necessary variant of (T1) below. With \(M=N^{1/100}\) it is
\[
 \begin{split}
  \sum_j J(z+q_{j,l})^{-1}&\lesssim L^3,\\
  \sum_{i,j,k}J(z+q_{i,l_1}+q_{j,l_2}+q_{k,l_3})^{-1}
                         &\lesssim L^3 N^2/M .
 \end{split}                                      \tag{V21}
\]
Here \(q_{j,l}=v_j+v_{j+l}\), the four lags in the two estimates are any fixed odd lags from 1 to \(2L^3\), and only shifts whose two endpoints are outside the exclusions are summed. This is uniform in \(z\).

Granting (V21), (B10)–(B12) are unchanged, including the rank bound since the reciprocal spacing is larger. In (B13) the two upper bounds become \(O(L^3 b(\log b)^2)\) and \(O(L^3 b^3(\log b)^6 N^2/M)\) respectively by the very same weighted shift argument. Thus the right side of (B15) for each degree \(m\ge3\) becomes
\[
          O\left(L^3 b^{3/2}(\log b)^3 M^{-1/2}
                   Z(p,m)\left(\frac{64\cdot1.25\sqrt2 e}{\sqrt m}\right)^m\right)
\]
with the moment factor of §4.2 there. All fixed implicit constants can be put outside the power, since (B13) is used at most twice in (B14). By the summation there for \(T_0=64\), using the moment depending on degree, the sum over all degrees is
\(O(L^{9}N^{-.005}\exp(960\sqrt L))=o(N^{-.002})\).
Applying the conditional expectation argument of §5 there gives phases with the amplitude bound and
\[
       \|W\mathcal T_{Q-P} W\|\le N^{-.002},\qquad
                    W=\mathbf1_{\{|p|\le N\}}/\sqrt{J(p)},\quad p\in\Gamma .
\]
Here we set the error norm to zero on failure of (B8) before taking expectation. The joint conclusion follows by Markov and a union bound.

Removing the outside cutoffs costs \(O(B^2 L/N)\) since \(\|P\|_\infty\lesssim B^2 NL\) by absolute summation. For \(k\in[0,\gamma)^2\) the ratio \(J(p)/J(p+k)\) is now at most \(O(h^{-\beta})\), by
\[
       |J(p+k)-J(p)|\lesssim (1+|p+k|)h^{-\beta},
       \qquad 1+|p+k|\lesssim J(p+k).
\]
The weighted error is still \(o(1)\) in all fibers. Hence (V20) has a strictly positive uniform lower bound with \(Q\) in place of \(P\).

Taking \(V=-h^2 Q/\delta\) gives \(\|V\|_\infty\le 1\) since \(.3798\pi^2<3.75\). As at the end of [polygon.md](polygon.md), every \(-.0029\le E\le .0167\) is covered, giving a relative width of at least \(.0195h^2\) (use the center \(1+.0069h^2\) and the half width \(.0098h^2\) before converting). Since \(.0195\pi^2/(1.01^2\,3.75^{4/3})>.032\), this proves (V11) after the count below. The period is \(2\pi/\gamma\) in the original units, accounting for the factor \(\sqrt{\lambda_{\rm mid}}\) when converted to wavelengths.


## 6. Proof of (V21) (proved)

We use the polynomials \(P(X),Q(X)\), the graphs \(H(\phi)\), and angle grids of [triples.md](triples.md), local notation just in this section. On the retained shifts with the given lags, \(|q_{j,l}|=2+O(h^2 L^6)\), while its angle is \((j+l/2)h+O(h^{1.9})\) by (V2). Indeed the two endpoint angles differ by \(O(L^3h)\) and their lengths are \(1+O(h^2)\). Thus the angles are still separated by \(\gtrsim h\). For \(J(z+q_{j,l})\le T\), \(T\ge1\), the count at one lag is \(O(\sqrt T+L^3)\) by the cosine argument of (P6), allowing \(O(h^2L^6)\) radial error. As usual for \(Th^2\) sufficiently small any hit requires \(|z|>1/2\), and otherwise the full count suffices. Dyadic summation proves the first bound in (V21) and bounds the one-shift sum over \(J\ge M^2\) by \(O(1/M)\), since \(L^3=o(M)\).

In the triple sum, the terms with \(J\ge M^2\) thus cost \(O(N^2/M)\). Write \(u=z+q_{i,l_1},\ a=|u|\). There are \(O(N/M)\) choices with \(a<M^{-1}\) or \(|1-a^2|<M^{-2}\), by the angular separation in a disk and the one-shift count at \(T=1+M^{-2}/h^2\). Their sum costs \(O(L^3 N^2/M)\) using the first bound of (V21) for the last shift. For other \(i\) and \(J<M^2\) we may take \(a\le 6\), and (T3) holds with right side \(O(h^{1.9})\). Indeed the last two retained vectors can be replaced by length 2 with their ideal angles for a vector error \(O(h^{1.9}+h^2L^6)\), and \(M^2h^2=o(h^{1.9})\). As there, \(|X|=|\cos\phi|\gtrsim M^{-2}\) and
\[
         P(X)\ge -O(h^{1.9}),\qquad
     |\cos(\theta-\arg u)-F(X)|\lesssim h^{1.9}/(a|X|).
\]

The following split avoids using (T4) under the larger angular errors.

* On \(|P|\le h^{1.6}\), there are \(O(N h^{.2})\) values of \(\phi\), by (T3a) there, which even gives \(O(1+N h^{.8})\). For each, the number of \(\theta\)'s is \(O(1+h^{-.05}M^{3/2})\) by the cosine inequality above. Thus the count here is \(O(N/M)\).
* On the remaining points \(P>h^{1.6}\). As in §3 of [triples.md](triples.md), \(\theta\) must be within \(O(h^{1.9}/\sqrt P)=O(h^{1.1})\) of a graph. Indeed the squared error estimate for the sign of \(P\) gives an \(O(h^{1.9})\) change of \((8aX)^2(1-F^2)\) throughout the cosine displacement, so it stays \(\ge P/2\). This gives at most \(O(1)\) angles \(\theta\) per \(\phi\). Where \(P\le M^{-8}\) or \(|Q|\le M^{-12}\) there are \(O(N/M)\) values of \(\phi\) by (T3a) there.
* Elsewhere the tolerance on the graphs improves to \(\rho=O(h^{1.9}M^4)\). The curvature bounds \(M^{-13}\le |H''|\le M^{17}\) hold for sufficiently large \(N\) by (T5), using \(|X|\gtrsim M^{-2}\), \(P\le 48^2\) and \(|Q|\le10^6\). There are boundedly many intervals by the polynomial degrees and monotonicity cuts of the cosine. Use pieces of length \(b'=M^{-6}N^{-2/3}\) everywhere on these graphs. The area bound \(O(b'(M^{17}(b')^2+\rho))=o(h^2)\) gives collinearity by the integer triangle argument. Thus there are \(O(1+N\sqrt{\rho M^{13}})=O(1+N^{.05}M^{17/2})\) points per piece by the same midpoint test with lower curvature \(M^{-13}\). The total here too is \(O(N/M)\), since \(2/3+.06+.05+.085<.99\).

The grid in \((\theta,\phi)\) has step \(h/2\), using the ideal angles, and each pair still determines the indices uniquely. Weighting by at most 1, summing over \(i\) and including the exclusions proves (V21).

**Numerical.** [warp.py](scripts/warp.py) with [output](output/warp.txt) tests the reduced basis calculation, the weighted rows, high precision patches of the variable mesh with synthetic errors satisfying the required rounding bounds, the normalized energy and coefficient calculations, the changes to the angular count, the fiber weight ratio and exponent margins. It also tests the separate angular estimate as described there. The scripts for the unchanged steps are given in the corresponding proofs.
