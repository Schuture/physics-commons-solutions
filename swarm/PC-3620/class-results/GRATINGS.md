# Intersecting families of parallel layers

**Theorem 5 (proved).** Let \(\mathcal D\) be any finite set of \(m\ge1\) unoriented lines in \(\mathbb R^3\). For each line choose a unit vector \(v_j\) on it. Suppose each reflection \(p\mapsto p-2(p\cdot v_j)v_j\) permutes the lines of \(\mathcal D\). Consider any profile in the scalar or Maxwell problem whose nonzero Fourier vectors lie on the union of these lines. Allow arbitrarily many frequencies per line and arbitrary Fourier coefficients subject to the original pointwise bounds. Then
\[
         w\le K^{700}\delta^2\log^2(2/\delta),\qquad 0<\delta\le1/2,        \tag{G1}
\]
where \(K\) is specified by finite norms of fixed elementary functions in G.2. In particular \(K\) is independent of the profiles, cell, and spectral parameter. An example is arbitrary bounded periodic gratings in the nine directions \(e_i,e_i\pm e_j\) for \(i<j\) (all three axes included), with lengths of periods compatible with a common lattice. Reflections are signed permutations. In this example the theorem admits fast backscattering harmonics and slow harmonics in all nine directions simultaneously. This support condition is different from invariance of the material under a point group.

The proof uses two facts about reflection geometry. First a smooth, invariant cutoff in momentum can be corrected to commute with the operator up to order \(\delta^2\). This allows us to work on good directions only. Second a good piece of the sphere can neither graze any line's reflection plane nor be sent nearly to its antipode by a frequency on one of the lines. A change of plane-wave basis then absorbs the slow harmonics and leaves a regular two-sphere integral for the other harmonics.

All mathematical statements through G.7 are **proved**. We use only the background results listed in the main notes. The rank argument is a localized version of the relative perturbation idea from seed C. Its proof is included. The numerical tests are in G.8.

## G.1. Operators and frequencies

Use the scaling and notation of the main notes. Write \(V'=V-\langle V\rangle\), \(\mu=1+\delta\langle V\rangle\). Then
\[
      V'(x)=\sum_{j=1}^m V_j(v_j\cdot x),\qquad
      \|V_j\|_\infty\le 2,\qquad \langle V_j\rangle=0.
\]
Indeed on each occupied line the reciprocal frequencies form a cyclic group. The line part comes from conditional averaging in angular coordinates as in L.1 of the layered proof, and subtracting the mean. Empty lines contribute zero.

For a quasi-momentum \(k\) use cell Fourier coordinates \(p\in k+\Gamma^*\). Denote the free scalar multiplier by \(A(p)=|p|^2-\mu\), also acting componentwise. For scalar waves let \(\mathcal R=1\). For Maxwell let \(\mathcal R(p)\) be any real isometry from two components onto the plane perpendicular to \(p\), fixed measurably as a function of \(p\). Where \(p\times v_1\ne0\) take the columns \((p\times v_1)/|p\times v_1|\) and the cross product of \(p/|p|\) with that first column. At zero use any two columns of the identity. Use the self-adjoint operator
\[
       H=A-\delta\mathcal R^* V'\mathcal R,\qquad \operatorname{Dom} H=\operatorname{Dom} A .
\]
In every fibre and for every nonzero \(y\) in this domain we have
\[
          w\le 4\left(\|Hy\|/\|y\|+4\delta^2\right).                    \tag{G2}
\]
For scalar this is (4) of the notes. For Maxwell put \(P_\ell=I-\mathcal R\mathcal R^*\), \(u=\mathcal R y\), \(a=-\delta P_\ell V'u/\mu\). Then \(C^2a=0\), and
\[
       (C^2-\rho)(u+a)=\mathcal R H y-\delta V'a,\qquad
       \|\delta V'a\|\le 4\delta^2\|y\|.
\]
Use \(\|u+a\|\ge\|y\|\). These cell tests follow by cutoff for finite Fourier sums, then approximation by Fourier truncations in the free graph norm, including truncation of \(a\).

## G.2. Explicit cutoffs and a constant

Put
\[
 h=\frac{1}{100(m+1)},\qquad
 g(p)=\min_{1\le j\le m}\min(|p\cdot v_j|,\ |p\times v_j|).
\]
Use the increasing step \(b(t)=\int_0^{[t]_0^1}u^{12}(1-u)^{12}\,du/\int_0^1u^{12}(1-u)^{12}\,du\), with the upper limit clamped to \([0,1]\). Each transition from 0 to 1 over \([a,b_1]\) below means this step applied to \((t-a)/(b_1-a)\), with a decreasing step defined by subtraction from 1. Use a product for simultaneous constraints. For length conditions use squared length as variable and square the specified endpoints. This convention applies also to absolute values and the individual lengths in \(g\). In particular a cutoff for \(g\) is a product of the \(2m\) individual cutoffs.

* \(\chi(p)\) has radial support in \([.75,1.25]\), radial plateau \([.9,1.1]\), and an increasing transition for \(g\) from \(4h\) to \(8h\). It is invariant under every specified reflection.
* Let \(P\) be the projection onto \(.65\le|p|\le1.4,\ g(p)\ge3h\). Use \(\zeta(p)\) with radial support \([.5,1.5]\), radial plateau \([.65,1.4]\), and \(g\)-transition \(2h\) to \(3h\). Let \(\zeta_0\) have radial support \([.4,1.6]\), radial plateau \([.5,1.5]\), and \(g\)-transition \(h\) to \(2h\). Thus \(\chi=\chi P,\ \zeta P=P\), and \(\zeta_0=1\) on the support of \(\zeta\).
* In one dimension use \(\theta(s)\) equal to 1 for \(|s|\le h/2\) and 0 for \(|s|\ge h\). In three dimensions use \(\omega(q)\) equal to 1 for \(|q|\le h/40\) and 0 for \(|q|\ge h/20\).
* Use \(\gamma(q)\) with radial support \([h/4,2-3h^2]\) and plateau \([h/3,2-5h^2]\). For \(i=1,2,3\), let \(\gamma_i\) be \(\gamma\) times the decreasing cutoff for \(|\hat q\cdot e_i|\) with endpoints .7 and .9, where \(\hat q=q/|q|\). Then \(\gamma^2\le\sum_i\gamma_i^2\).

The following conventions give a large, computable constant without requiring optimal multiplier norms. Use normalized Euclidean inverse Fourier transform \(\check f(x)=(2\pi)^{-d}\int e^{ix\cdot p} f(p)\,dp\), and put
\[
   \mathcal A_j(f)=\int (1+|x|)^j|\check f(x)|\,dx,\qquad
   N_r(f)=\sum_{|\alpha|\le r}\frac{\|\partial_p^\alpha f\|_\infty}{\alpha!}.
\]
For \(f=f(p,s)\) also put \(B_r(f)=\sum_{|\alpha|\le r}\sup_p\mathcal A_0(\partial_p^\alpha f(p,\cdot))/\alpha!\), with transform in \(s\) only. Supremum norms can be restricted to the regions indicated. The \(N_r\) norms are submultiplicative by the product rule.

Define
\[
   a_j(p)=\frac{\zeta(p)}{2v_j\cdot p},\qquad
   l_j(p,s)=-\frac{\zeta(p)\theta(s)}
           {2(v_j\cdot p)(2v_j\cdot p+s)} .
\]
These are zero off the respective supports, so the displayed denominators only occur where they are separated from 0.

We specify also the charts used in G.6. For \(|X-1|,|Z-1|\le2h^4,\ 0\le\vartheta\le2\pi\), on the closed region
\[
       h/4\le Q=|q|\le2-3h^2,\quad |\hat q\cdot e_i|\le.9
\]
put
\[
\begin{split}
       c&=(Z-X-Q^2)/(2Q),\qquad b_1=(e_i\times\hat q)/|e_i\times\hat q|,
       \qquad b_2=\hat q\times b_1,\\
       p(q)&=c\hat q+\sqrt{X-c^2}\,(b_1\cos\vartheta+b_2\sin\vartheta),
       \qquad p'(q)=p(q)+q .
\end{split}                                                       \tag{G3}
\]
The root exceeds \(h\). Indeed \(c^2\le Q^2/4+2h^4+64h^6\), by expansion, and \(Q\le2-3h^2\).

Take \(K\) to be \(10^{20}+h^{-1}\) plus the maximum of the following quantities, over the indicated finite lists and parameter ranges, using individual entries for matrices.

1. \(\mathcal A_1\) of \(\chi,\zeta_0,\zeta_0\mathcal R,\omega,\gamma\), and of the functions \(t\mapsto\chi(r+\sqrt t\,v_j)\) for \(r\perp v_j\) extended by 0 for \(t<0\).
2. \(N_8\) of \(\gamma_i,\zeta,a_j\), \(\mathcal A_0(\theta)\), and \(B_8(s^\nu l_j)\) for \(0\le\nu\le2\).
3. \(N_8\) of \(a_j(p(q)),a_j(p'(q))\) and \(B_8\) of \(l_j(p(q),s),l_j(p'(q),s)\) on (G3), with derivatives in \(q\) instead of \(p\).

These are finite integrals and suprema of fixed functions. For item 1 at \(t=0\) there is a whole vanishing neighborhood. For items 2–3 the line symbols have compact \(s\)-support with at least two bounded \(s\) derivatives even after the indicated differentiations. Integration by parts in the inverse transforms gives convergence, uniformly on the compact parameter sets.

It is enough to treat \(\delta\le K^{-600}\), as \(w\le4\delta\) suffices otherwise. Write \(Y=\log(2/\delta)\).

## G.3. The angular cutoff as an approximate conserved operator

Use \(\chi\) also for its momentum multiplier. There is a bounded self-adjoint \(X_c\), preserving \(\operatorname{Dom} A\), with
\[
      \|X_c-\chi\|\le K^4\delta,\qquad \|[H,X_c]\|\le K^5\delta^2.     \tag{G4}
\]
To see this first work with one scalar copy. For each \(j\) multiply the entries of the matrix of \(V_j\) between \(p,p'\) by the divided difference
\[
      \frac{\chi(p)-\chi(p')}{|p|^2-|p'|^2}.
\]
Only momenta on a common line \(r+\mathbb R v_j,\ r\perp v_j\), are coupled. On this line the numerator is a difference of values of \(f_r(t)=\chi(r+\sqrt t\,v_j)\) at the squared axial coordinates, by reflection invariance. Take the derivative at equal arguments. To bound the norm of the resulting matrix \(L_j\) by \(2K\), Fourier-invert \(f_r\) and use
\[
   \frac{e^{i\tau t}-e^{i\tau t'}}{t-t'}
     =i\tau\int_0^1 e^{i\tau u t}e^{i\tau(1-u)t'}\,du.
\]
Each integrand acts by unitary diagonal factors on either side of a compression of \(V_j\), and item 1 bounds the integral of \(|\tau|\) times the absolute Fourier kernel. Take the direct sum over lines. The identity \([A,L_j]=[\chi,V_j]\) now holds even at degeneracies. A bounded matrix with this bounded commutator preserves \(\operatorname{Dom} A\), first on finite sequences by the coordinate identity and then by closedness. Thus \(X_c=\chi-\delta\mathcal R^*(\sum L_j)\mathcal R\) gives (G4), since the order-\(\delta\) commutator cancels and \(\|V'\|_\infty\le2\).

## G.4. A uniform bound on changes of Fourier basis

Here are details for phases whose value can grow with the cell. For a periodic scalar amplitude \(\sigma(x,p)\) and real periodic phase \(\phi(x,p)\), consider synthesis with columns
\[
         e^{ip\cdot x}\sigma(x,p)e^{i\delta\phi(x,p)},
         \qquad p\in k+\Gamma^*,
\]
using cell probability measure. Suppose \(\sigma\) has momentum support in \(|p|\le4\), \(N_8(\sigma(x,\cdot))\le K^{50}\), and
\[
      N_8\big(\phi(x,\cdot)-\phi(y,\cdot)\big)\le K^{20}|x-y| .       \tag{G5}
\]
It suffices to assume (G5) on a chart containing the support, with the amplitude and its first eight derivatives extending by zero. Then the synthesis norm is at most \(K^{100}\). We also use the following near-identity version. If \(\phi,b\) have compact momentum support in \(|p|\le4\), (G5) holds, and \(N_8(b(x,\cdot))\le K^{10}\), then synthesis \(T\) with all columns \(e^{ip\cdot x}\exp(i\delta\phi+\delta b)\) satisfies
\[
     \|TT^*-I\|,\ \|T^*T-I\|\le K^{40}\delta,\qquad
        \|T\|,\ \|T^{-1}\|\le2.                                   \tag{G6}
\]

For the proof consider the product with the adjoint. With Lebesgue measure in the kernel, the Fourier lattice sum has factor \(1/|\Omega|\), where \(\Omega\) is a cell. It is a periodization, up to unit phases from \(k\), of the Euclidean integral
\[
  (2\pi)^{-3}\int e^{ip\cdot(x-y)+i\lambda(\phi(x,p)-\phi(y,p))}
                    a(x,y,p)\,dp,\qquad 0\le\lambda\le\delta.        \tag{G7}
\]
Indeed the amplitude and phase difference are unchanged under translation of \(y\) by a period. With them fixed, periodizing the inverse Fourier transform in \(x-y\) with character \(k\) gives the lattice sum by computing Fourier coefficients. The decay proved next ensures absolute convergence. In the first case use \(a=\sigma(x,p)\overline{\sigma(y,p)}\), \(\lambda=\delta\). For the second case subtract the identity and integrate the derivative in \(\lambda\) from 0 to \(\delta\). Use
\[
     a=\big[i(\phi(x,p)-\phi(y,p))+b(x,p)+\overline{b(y,p)}\big]
                    e^{\lambda(b(x,p)+\overline{b(y,p)})}.
\]
In both cases the amplitude is compactly supported. Its \(N_8\) norm is bounded by \(K^{100}\) in the first case and by \(K^{22}(1+|x-y|)\) in the second, by submultiplicativity.

Let \(R=|x-y|>1\). Choose a coordinate with \(|x_j-y_j|\ge R/\sqrt3\). The reciprocal of the derivative of the total phase in (G7) in that coordinate, multiplied by \(R\), has \(N_6\) norm at most 4. This follows by geometric series, since the perturbing derivative divided by \(R\) has \(N_6\) norm at most \(8\delta K^{20}\). Integrate six times by parts. Each differentiation from \(N_r\) to \(N_{r-1}\) costs at most \(r\), giving the bound \(24^6R^{-6}\) times \(N_8(a)\) times the support volume divided by \((2\pi)^3\). For \(R\le1\) use the volume bound directly. Thus the integrals in (G7) are bounded by \(K^{103}(1+R)^{-6}\) and \(K^{25}(1+R)^{-5}\), respectively. The row and column integrals of the absolute periodized kernels are bounded by the integrals of these majorants on \(\mathbb R^3\). Cauchy–Schwarz in the kernel gives the asserted operator bounds for the first product and \(TT^*-I\). Since \(T-I\) has only finitely many nonzero columns for each fixed lattice, surjectivity of \(T\) implies injectivity (restrict to a finite-dimensional space containing the range of \(T-I\)). Unitary equivalence of \(TT^*\) and \(T^*T\) then gives (G6).

## G.5. Remove the slow harmonics on the good directions

For each line use the Fourier multiplier \(\theta\) on its axial frequency \(s\) to obtain \(U_j=\theta(D_{\rm line})V_j\). Put \(U=\sum U_j,\ W=V'-U\). Then \(\|U_j\|_\infty\le2K\) by convolution with the periodized kernel, \(\|W\|_\infty\le K^4\). All nonzero harmonics of \(W\) have length at least \(h/2\) and still lie on the specified lines. Let \(R_j\) be a real periodic primitive of the zero-mean trigonometric polynomial \(U_j\). In line notation define
\[
\begin{split}
  \phi(x,p)&=\sum_j a_j(p)R_j(v_j\cdot x),\\
  b(x,p)&=\sum_j [l_j(p,D_{\rm line})V_j](v_j\cdot x),\\
  F(x,p)&=\delta(i\phi(x,p)+b(x,p)).
\end{split}                                                       \tag{G8}
\]
Use \(T\) from (G6), acting componentwise as needed. By items 1–2 of G.2,
\[
\begin{split}
   N_8(\phi(x,\cdot)-\phi(y,\cdot))&\le 2m K^2|x-y|,\\
   N_8(\partial_x^\alpha b)&\le 2m K\quad (0\le|\alpha|\le2),\\
   N_8(\partial_x^\alpha\phi)&\le K^4\quad (1\le|\alpha|\le2).
\end{split}
\]
For the last estimate with two derivatives one can use the identity
\(s\theta(s)=-(2v_j\cdot p)(2v_j\cdot p+s)s l_j(p,s)\)
at a fixed \(p\) with \(\zeta(p)=1\) for each \(j\), and the \(B_8\) bounds. Such a \(p\) exists by the area estimate in G.7. Equivalently the derivative of the low cutoff has a bounded convolution norm. The bounds here are on derivatives in \(p\), uniformly in \(x\). In particular (G6) applies. On the range of \(P\) each nonconstant line coefficient of \(F\) is
\[
      \frac{\delta\,\theta(s)(V_j)_s}{s(2v_j\cdot p+s)} .
\]
In fact the primitive gives the term \(1/(2s\,v_j\cdot p)\) and \(l_j\) supplies the difference. This gives
\[
             (D_x^2+2p\cdot D_x)F(x,p)=\delta U(x)\qquad (p\in P).
\]
Thus on a column the residual in \((AT-TA-\delta UT)P\) is the column times \(D_xF\cdot D_xF\). Apply G.4 to the synthesis amplitudes, using the compact support of \(F\) in \(p\). More precisely the amplitudes after removing \(e^{i\delta\phi}\) for \([D_j,T]/\delta,\ [A,T]/\delta\), and this residual divided by \(\delta^2\) are
\[
 e^{\delta b} D_{x_j}F/\delta,\qquad
 e^{\delta b}\big[(D_x^2+2p\cdot D_x)F+D_xF\cdot D_xF\big]/\delta,\qquad
 e^{\delta b}(D_xF\cdot D_xF)/\delta^2 .
\]
The last amplitude can be used globally and followed by \(P\). Each \(N_8\) bound is less than \(K^{50}\). We get
\[
 \|[D_j,T]\|,\ \|[A,T]\|\le K^{100}\delta,\qquad
 \|(AT-TA-\delta UT)P\|\le K^{100}\delta^2 .                         \tag{G9}
\]
All commutators initially on finite Fourier sums extend by these estimates.

A smooth momentum multiplier \(f(D)\) satisfies
\[
    \|[f(D),T]\|\le 3\mathcal A_1(f) K^{100}\delta .                  \tag{G10}
\]
Indeed conjugate \(T\) by \(e^{i x\cdot D}\), integrate its derivative along the segment from 0 to \(x\), and Fourier-invert \(f\). This also applies to the frame since \(T-I=(T-I)\zeta_0\). Explicitly
\[
  [\mathcal R,T]=[\zeta_0\mathcal R,T]+\mathcal R[\,T,\zeta_0\,]
\]
with componentwise \(T\) of the appropriate multiplicity. Consequently \(\|[\mathcal R,T]\|\le K^{105}\delta\).

For scalar and Maxwell set \(\mathcal T=\mathcal R^*T\mathcal R\) on the one- or two-component coefficient space. It differs in norm from the corresponding componentwise \(T\) by at most \(K^{105}\delta\). Thus, with \(G=\mathcal T^*\mathcal T\),
\[
  \|\mathcal T\|,\ \|\mathcal T^{-1}\|\le 2,\qquad
  \|G-I\|\le K^{107}\delta,\qquad
  \|[\chi,\mathcal T]\|\le K^{104}\delta .
\]
The inverse bound uses (G6), in particular the lower singular bound \(\sqrt{1-K^{40}\delta}\) before the perturbation. By (G9), \(A\) commutes with \(\mathcal T\) up to an operator of norm at most \(K^{100}\delta\). Write
\[
     B=\mathcal T^*H\mathcal T,\qquad
     \|B-A\|\le K^{111}\delta .                                     \tag{G11}
\]
For this last norm bound the only unbounded factor to check is \((G-I)A\). Both sides of \(G-I\) cannot be outside \(|p|\le4\) simultaneously, since \(\mathcal T-I\) vanishes on those input columns. On input inside the ball, \(A\) costs at most 18. On input outside it, commute \(A\) to the output restricted to the ball, using \(\|[A,G]\|\le4K^{100}\delta\). This gives (G11) since \(\|V'\|_\infty\le2\).

On good directions (G9) gives the more precise estimate
\[
 P(B-A)P=P(G-I)AP
     -\delta P\mathcal R^* T^* W T\mathcal R P+E,\qquad
        \|E\|\le K^{110}\delta^2 .                                  \tag{G12}
\]
To verify this in Maxwell, first use
\[
   \|\mathcal R\mathcal T-T\mathcal R\|
          =\|(I-\mathcal R\mathcal R^*)T\mathcal R\|
          \le K^{105}\delta
\]
by the commutator estimate. Applying \(\mathcal R^*\) to (G9) on inputs \(\mathcal R P\) gives \(A\mathcal T P=\mathcal T AP+\delta\mathcal R^*U T\mathcal R P\) up to norm \(K^{100}\delta^2\). Replace \(\mathcal R\mathcal T\) by \(T\mathcal R\) in the perturbation, cancel \(U\), multiply by \(P\mathcal T^*\), then make the same replacement on the other side of \(W\). This gives (G12). This order of operations avoids commuting polarization with the medium.

## G.6. A small part in operator norm and a part controlled on average

Put \(t=K^{400}\delta^2 Y^2\), so \(0<t<h^4\), and write \(D_t=|A|+t\). On the finite space \(P\), define
\[
      L=D_t^{-1/2}P(B-A)P D_t^{-1/2}.
\]
We will decompose \(L=L_0+L_1\) into Hermitian parts with
\[
 \|L_0\|\le1/8,\qquad
 \int_{\mathcal B}\|L_1(k)\|_{\rm HS}^2\,dk\le K^{220}\delta^2Y^2 .  \tag{G13}
\]
Here \(\mathcal B\) is one reciprocal cell with ordinary Lebesgue measure. The \(G-I\) term and the error in (G12) together cost at most \(K^{112}(\delta/\sqrt t+\delta^2/t)\) in operator norm after weighting, using \(|A|\le4\) on \(P\). For the fast term we may restrict both ends to \(P_c=P\mathbf1_{|A|\le h^4}\), since the part with at least one end outside costs at most \(K^{10}\delta/\sqrt t\) because that end costs \(h^{-2}\) instead of \(t^{-1/2}\).

We can furthermore multiply the matrix entries of \(T^*WT\) on this restricted block by \(\gamma(p'-p)\), at a weighted cost at most \(K^{115}\delta^2/t\) including the fast prefactor. Here is the justification. Multiplication of entries of any operator by \(f(p'-p)\), denoted \(\mathcal M_f\), costs at most \(\mathcal A_0(f)\) in operator norm by averaging unitary conjugations. Moreover
\[
       T_0=\mathcal M_\omega(T),\qquad
       \|T_0-T\|\le3K^{101}\delta,
\]
by the same proof as (G10) and \(\omega(0)=1\). On the restricted block, a nonzero entry of \(T_0^*WT_0\) requires \(q=p'-p\) within \(h/10\) of a vector on some line \(\mathbb R v_j\) of length at least \(h/2\). In particular \(|q|\ge 2h/5\). Also
\[
    |p+p'|\ge2|p\times v_j|-|q\times v_j|\ge5h .
\]
Hence \(|q|^2=2(|p|^2+|p'|^2)-|p+p'|^2\le4+4(\delta+h^4)-25h^2\), giving \(|q|\le2-5h^2\). Thus \(\mathcal M_\gamma\) leaves the restricted matrix for \(T_0\) unchanged. Undoing the two substitutions costs at most \((1+K)(\|T\|+\|T_0\|)\|W\|_\infty 3K^{101}\delta\) before prefactor and weights, proving the claimed error.

Use as \(L_1\) the resulting weighted term
\[
    -\delta D_t^{-1/2}P_c\mathcal R^*
          \mathcal M_\gamma(T^*WT)\mathcal R P_c D_t^{-1/2}.
\]
The sum of all costs left in \(L_0\) is bounded by \(K^{120}(\delta/\sqrt t+\delta^2/t)<1/8\). We now prove the integral estimate. Each entry of the scalar matrix before the filter is the cell mean
\[
    \big\langle e^{-iq\cdot x} W(x)
                  e^{F(x,p)+\overline{F(x,p')}}\big\rangle,\qquad p'=p+q .
\]
Polarization contributes squared matrix norm at most 2. Sum over the input lattice and integrate in \(k\), unfolding to Lebesgue measure \(d^3p\) with \(q\in\Gamma^*\) still discrete. We can drop the good-direction restrictions while retaining the radial bounds on \(A\) and the filter. For each \(q\) in the support of \(\gamma_i\), use \(X=|p|^2,\ Z=|p+q|^2\) and the angle in (G3). In cylindrical coordinates about \(q\), \(Z-X=2Q(p\cdot\hat q)+Q^2\), giving
\[
       d^3p=\frac{1}{4Q}\,dX\,dZ\,d\vartheta .
\]
Both radial variables lie within \(2h^4\) of 1. For fixed \(X,Z,\vartheta,i\), the sum of squared moduli of these cell means with the filter \(\gamma_i(q)\) is at most \(K^{200}\|W\|_2^2\). Indeed, they are coefficients of the adjoint of the synthesis operator with columns
\[
    e^{iq\cdot x}\gamma_i(q)
       \exp\big(\overline{F(x,p(q))}+F(x,p'(q))\big).
\]
Use G.4 with phase \(\phi(x,p'(q))-\phi(x,p(q))\). Bound (G5) now follows from item 3 of G.2 and \(\|R_j'\|_\infty\le2K\). The \(N_8\) amplitude bound follows by the product rule and the same item 3 for the remainders \(b\) in (G8), which have \(N_8\le2mK\) after composition. The chart cutoff permits extension by zero. There is no dependence on the sizes of \(R_j\).

Finally \(1/(4Q)\le h^{-1}\), and the integral of each radial weight \(1/(|X-\mu|+t)\) over \(|X-\mu|\le h^4\) is at most \(6Y\). Using \(\gamma^2\le\sum_i\gamma_i^2\) and the angular length \(2\pi\) proves (G13), since \(2\cdot3\cdot2\pi h^{-1}(6Y)^2K^{200}\|W\|_2^2\le K^{220}Y^2\).

## G.7. A localized spectral test

The integrated dimension of the free subspace
\[
             P_*=\mathbf1_{\{\chi=1,\ |A|\le t\}}
\]
is at least \(t\). Indeed at radius \(r\ge.9\), each excluded band \(|p\cdot v_j|<8h\) occupies fraction at most \(8h/r\), and each pair of polar caps \(|p\times v_j|<8h\) occupies at most \((8h/r)^2\). Their sum over \(j\) is less than \(1/5\). The radii in question lie in \([.9,1.1]\) and the measure of the shell is \(2\pi\int_{\mu-t}^{\mu+t}\sqrt X\,dX\) before angular restrictions. Use the same unfolding in \(k\).

Remove the spectral part \(L_r\) of \(L_1\) of modulus above \(1/8\). Its integrated rank is at most \(64K^{220}\delta^2Y^2<t\). Thus in some fibre this rank is less than \(\dim P_*\). Set \(L_s=L-L_r\), so \(\|L_s\|\le1/4\). On \(P\) use the normalized matrix \(Q=A/D_t+L_s\). Its compression to \(P_f=P\mathbf1_{|A|>t}\) has inverse norm at most 4 by perturbation of the diagonal, whose modulus there exceeds \(1/2\).

For \(u\in P_*\) take the unique \(v\in P_f\) such that
\[
      P_f Q D_t^{1/2}(u+v)=0 .
\]
This is linear in \(u\), and \(\|D_t^{1/2}v\|\le4\|L_s\|\|D_t^{1/2}u\|\), so \(\|v\|\le\|u\|\). Choose \(u\) of norm 1 in the kernel of the map \(u\mapsto L_r D_t^{1/2}(u+v)\), possible by the dimension inequality. Write \(f=u+v\). Then \(\|f\|\le2,\ \|\chi f\|\ge1\), and
\[
   \|PB f\|=\|D_t^{1/2} Q D_t^{1/2} f\|\le 4t .
\]
Indeed the output of \(Q D_t^{1/2}\) lies in the near part where \(D_t\le2t\), \(\|Q\|\le5/4\), and \(\|D_t^{1/2}f\|\le2\sqrt t\). For \(b_{\rm out}=(I-P)B f\) we have \(\|b_{\rm out}\|\le2K^{111}\delta\) by (G11). This is where a direct use of \(f\) would lose an order.

Take \(y=X_c\mathcal T f\). By (G4), (G6) and the commutator bounds, \(\|y\|\ge1/2\) because the main term \(\mathcal T\chi f\) has norm at least \(\sqrt{1-K^{107}\delta}\) and the error is at most \(2(K^{104}+2K^4)\delta\). Furthermore
\[
     Hy=X_c(\mathcal T^*)^{-1} B f+[H,X_c]\mathcal T f .
\]
The contribution of \(PB f\) has norm at most \(16t\). Since \(\chi b_{\rm out}=0\),
\[
  \|X_c(\mathcal T^*)^{-1} b_{\rm out}\|
   \le (2K^4+4K^{104})\delta\,\|b_{\rm out}\|.
\]
Here the inverse commutator is bounded by commuting through the two inverses. Using (G4) for the last term gives \(\|Hy\|\le16t+K^{220}\delta^2\). The vector is in \(\operatorname{Dom} A\) by (G4), (G9). Applying (G2) proves (G1).

## G.8. Tests and scope

**Numerical.** The scripts with matching text outputs are in the scripts and output directories.

* The grating test (grating_test.py) uses the nine lines of the example. The reflection-invariant cutoff had maximum invariance error below \(2\cdot10^{-14}\), including separate tests at 2268 equal-energy entries. The corrected commutator identity held to \(2\cdot10^{-19}\) in the two finite matrices. The script checks the Fourier basis change by FFT, the sphere-chord Jacobian, the adjoint coefficient bound on small sets and the low-rank construction in G.7 on 250 random matrices. An initial grid with 26 points per coordinate underresolved a phase, giving an error \(8.5\cdot10^{-8}\). Refining for the larger phases gave errors below \(2\cdot10^{-12}\).
* The Maxwell companion (grating_maxwell.py) checks the transverse projection of the basis change, the momentum mask, a one-dimensional example of kernel decay, and the chord margins. In three tests the transverse leakage was below \(0.30\delta\) and the compressed residual below \(0.16\delta^2\). The tests use more convenient numerical cutoffs and contrasts than the conservative sufficient constants in the proof.

**Limitations.** The commutator construction uses invariance under every reflection on the listed lines. With arbitrary densely generated reflection orbits, a continuous invariant cutoff may be forced to be constant on a sphere. The argument also relies on a uniform margin to tangency in (G3). It does not prove the corresponding assertion for general sums of gratings without the reflection condition or for general point-group-invariant profiles off the lines.
