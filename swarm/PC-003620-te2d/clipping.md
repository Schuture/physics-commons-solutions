# A correction of the order of the gap, with phases fixed

**Proved, computer assisted via the common polygon estimate.** At every successful TM input satisfying (H1), including any deterministic choice among successful fourth-root lists, a change of the dielectric of order \(O(\delta^{4/3})\) gives a common gap of this same order. The period, rounded vertices and phases are retained. In examples of [raw.md](raw.md) this size of change is also necessary. The main step is to implement a rank-four angular correction with a bounded scalar polynomial. We clip the sums over short arcs separately and filter their products in Fourier space. The argument works uniformly in the phases and for arbitrary reciprocal lattices carrying the rounded polygon. Local Fourier windows remove the dependence on the density of the lattice.

## 1. Input and conclusion (proved)

Let \(c=10^{-6}\), \(N\equiv1\bmod4\), \(h=\pi/N\), \(L=\log N\ge10^8\), \(\kappa=.259\), \(r=\sqrt{1+\kappa h^2}\). Use any full-rank reciprocal lattice \(\Gamma\) and vertices
\[
                 v_j\in\Gamma,\quad v_{j+N}=-v_j,\quad
                         |v_j-r e_j|\le ch^2 .
\]
This includes the nearest rounding of variant 1 in raw.md with \(\Gamma=ch^2\mathbb Z^2\). Allow any phases \(|\eta_j|=1,\ \eta_{j+N}=\overline{\eta_j}\). Write \(P\) for its **original** polynomial with weights \(g_l\), \(P'\) for the polynomial with weights \(\widetilde g_l\) of [angles.md](angles.md) instead. As before \(W=J^{-1/2}\) with \(J(p)=1+|d(p)|\), \(d(p)=(|p|^2-1)/h^2\) on a translate \(k_0+\Gamma\). Use \(a=1+\delta/2,\ \epsilon=\delta/(2+\delta)\).

Suppose \(\varepsilon=a(1-h^2 Q)\) for any real bounded periodic \(Q\) on this cell, with
\[
 \begin{split}
    N^{-3/2}\le\delta\le10^9 N^{-3/2},\qquad h^2\|Q\|_\infty\le\epsilon,\\
       \sup_{k_0}\|W\mathcal T_{Q-P}W\|\le10^{-8}.                 \tag{H1}
 \end{split}
\]
Here \(\mathcal T\) denotes multiplication in the Fourier representation. These are the amplitude and weighted tests of the kind in (B3) of the supplied `wg3-lower2d/bounded_product.md`. Its TM contrast parameter is \(\epsilon\) in this notation. With the rule \(N\) least \(\ge(3.75/\epsilon)^{2/3}\) congruent to \(1\bmod4\), the range in (H1) holds at small contrast, and \(\|Q\|_\infty\le.3795\sqrt N\) implies the amplitude condition. We do not need to assume that a choice procedure in that attempt succeeds. Every success satisfying (H1) is covered. Examples exist independently by raw.md §2 with \(\delta=10^8 N^{-3/2}\), where (R2) also covers independent fourth roots on this grid.

**Theorem H.** There is an explicit real \(\varepsilon'\) on this cell with \(1\le\varepsilon'\le1+\delta\) and
\[
 \begin{split}
       \|\varepsilon'-\varepsilon\|_\infty&\le10^{20012} h^2
                                                 \le10^{20014}\delta^{4/3},\\
 (1-5\cdot10^{-7}h^2,1+5\cdot10^{-7}h^2)
               &\ \text{is excluded for both polarizations in }a\lambda .
 \end{split}                                                      \tag{H2}
\]
The output is trigonometric whenever the input is. Here \(h^2\ge\pi^2 10^{-12}\delta^{4/3}\), and any specified period \(p\) has length \(|p|\sqrt{\lambda_{\rm mid}}/(2\pi)\) in midgap wavelengths. In particular this is \(\sqrt{\lambda_{\rm mid}}/(ch^2)\) for one side on the original grid. The bounds for \(\sqrt{\lambda_{\rm mid}}\) are as in (2) of [NOTES.md](NOTES.md). The TM gap at the input already contains the interval of (H2) by the regular TM comparison of raw.md §2. The \(10^{-8}\) in (H1) fits within the \(3\cdot10^{-5}\) margin there.

**Sharpness for some inputs.** Take either variant of Theorem R, also allowing the extension of the first to sign-symmetric laws in [discrete.md](discrete.md). The same conclusion applies under Theorem V of [rotation.md](rotation.md) with \(U\to\infty\), using (V2) in place of (R1). With probability tending to one (H1) holds. For any fixed \(b>0\), with probability tending to one, any admissible change opening a hole of radius \(bh^2\) in TE about any point \(z\in1+h^2 I\) in the variable \(a\lambda\) must have supremum norm at least \(bh^2/3\). Indeed by the proof of (3) in NOTES.md, for either normalized mass \(\rho\) the least unit residual of \(A-z\rho\) lies between \(1-\epsilon\) and \(1+\epsilon\) times the spectral distance of \(z\) to the mass-conjugated operator. The added zero in TE is harmless since \(z\to1\). Use whole-space operators, or fibers when the period agrees. The initial residual is \(o(h^2)\) in probability uniformly by (R1), and its change is at most \(|z|\|\varepsilon'-\varepsilon\|_\infty/a\). This proves the assertion.

## 2. Reduction to a bounded approximation (proved)

Put \(\mathcal M=\{K-1,K+1,-K+1,-K-1\}\) with \(K=(N-1)/2\), and \(\Delta g_l=\widetilde g_l-g_l\). Define
\[
 \begin{split}
 S_m(X)&=(2N)^{-1/2}\sum_{j=0}^{2N-1}
            \eta_j e^{i(v_j\cdot X+mjh)},\\
 D(X)&=(1-N)\Delta g_N+
        \tfrac12\Delta g_0\sum_{j=0}^{2N-1}\eta_j^2 e^{2i v_j\cdot X}.
 \end{split}
\]
Then
\[
       P'-P=D-.15\sum_{m\in\mathcal M}|S_m|^2,
                  \qquad \|D\|_\infty\le1.2 .                    \tag{H3}
\]
Indeed in the sum over all ordered pairs change the second index by \(N\), using antipodal conjugacy. The sum becomes the quadratic expression for the circulant with eigenvalue differences \(-.3\,{\bf1}_{\mathcal M}\), yielding \(-.3\sum_m|S_m|^2\). Halve it to pass to unordered pairs. There are \(N\) antipodal pairs to replace by one constant, and repeated pairs need another half copy. This gives \(D\), real by conjugacy with the bound from (4) of angles.md.

**Bounded approximation lemma.** For
\(S=(2N)^{-1/2}\sum_j c_j e^{iv_j\cdot X}\), \(|c_j|\le1\), there is a real trigonometric polynomial \(R(S)\) on the same cell, of frequencies of length \(\le2\), with
\[
       \|R(S)\|_\infty\le10^{20008},\qquad
       \sup_{k_0}\|W\mathcal T_{|S|^2-R(S)}W\|\le10^{-9}.        \tag{H4}
\]
No probabilistic condition enters this statement.

Assuming the lemma, put
\[
 \begin{split}
   B&=D-.15\sum_{m\in\mathcal M}R(S_m),\quad H=10^{20010},\\
   \tau&=h^2 H/\epsilon,\qquad
          Q'=(1-\tau)Q+B,\qquad \varepsilon'=a(1-h^2 Q').
 \end{split}                                                      \tag{H5}
\]
Here \(\|B\|_\infty\le H,\ \tau\le 40H/\sqrt N<1\), so \(h^2\|Q'\|_\infty\le\epsilon\), \(\|Q'-Q\|_\infty\le2H\). This proves the range and the norm bound. Also \(\|W\mathcal T_Q W\|\le2000 L+10^{-8}\) by (H1) and (4)–(6) of [lower.md](lower.md) with the rounding allowance of raw.md §2. Thus \(\tau\|W\mathcal T_Q W\|\le10^{-9}\) by taking logs at \(L=10^8\) and increasing \(L\). By (H1),(H3)–(H5),
\[
              \sup_{k_0}\|W\mathcal T_{Q'-P'}W\|\le2\cdot10^{-8}.
\]
The vector compression gives the same bound with \(U_{\rm E}\).

For clarity, Lemma L in lower.md with \(P'\) holds at \(c=10^{-6}\) and the present phases. The rounding changes are those detailed in raw.md §2, in particular \(4c\) in (7) of lower.md and \(8rc+500Z^3 h+20ZRh<10^{-5}\) in the energy relation. Here \(R,Z\) have the values of lower.md. The proof there used the lattice only for the membership of the vertices, the rounding estimate and the finiteness of the lifted sets. All three conditions still hold. The shared matrix is conjugated by \(\operatorname{diag}(\eta)\) by antipodal conjugacy, and reverse edges have conjugate coefficients. All even-lag error estimates there still apply. Lemma A gives a margin \(10^{-4}\), hence \(>9\cdot10^{-5}\) after the change in weights by a factor at least \(1-4c\) and subtraction of \(4c+4h\). The patching and embedding estimates give \(10^{-5}\) on every physical fiber.

Finally \(\|Q'\|_\infty\le10^8\sqrt N\) by (H1) and the preserved range, so the TE Schur correction has norm at most \(10^{18}/N<10^{-8}\) in the \(h^2\) units of NOTES.md §3. With the weighted error \(2\cdot10^{-8}\), the same inverse estimates there prove (H2).

## 3. Removing almost parallel and almost opposite pairs (proved)

For periodic Fourier coefficients use normalized area on the cell, with reciprocal frequencies in \(\Gamma\). The localized estimates in §§4–6 will instead use Lebesgue measure on the plane. The very small constants in the next definition make all error choices explicit. Put
\[
    \rho_*=10^{-200},\qquad M=10^{10000},\qquad w=2\pi/M .
\]
Partition the angles into \(M\) equal half-open arcs of length \(w\). Let \(e_I\) denote the unit direction at the center of arc \(I\) and \(S_I\) the part of \(S\) on this arc, using the ideal angles \(jh\). Keep **ordered** pairs \(I,J'\) of arcs with
\[
                          |\det(e_I,e_{J'})|\ge\rho_* .
\]
We write \(J'\) for an arc to distinguish it from the weight \(J\). Set
\[
  D_S=\frac1{2N}\sum_j |c_j|^2,\qquad
  P_S=D_S+\sum_{\rm kept} S_I\overline{S_{J'}} .
\]
We show that \(|S|^2-P_S\) is negligible in the weighted norm.

For any selection of the differences \(v_i-v_j\), with magnitudes of coefficients bounded by \(1/(2N)\) per ordered pair, the corresponding operator \(W\mathcal T W\) with either input or output restricted to \(J\ge T\) has norm \(\le2000 T^{-1/4}\) for \(T\ge1\). Indeed
\[
 \frac1{2N}\#\{i,j:|d(p-v_i+v_j)|\le T\}\le1000\sqrt T             \tag{H6}
\]
for every \(p\). This follows by changing \(j\) to its antipode and using (4)–(5) of lower.md with \(1/N\) per unordered pair and total antipodal cost one. For \(|p|\ge1/2,\ Th^2<.01\), use \(N^{-1}\sum_{l<N}\rho_l^{-1/2}\le3\) there by \(\rho_l\ge2(N-l)/N\). For \(|p|<1/2\) use the same restricted lag sum there with \(1/N\) in place of \(6/N\). For \(Th^2\ge.01\) use the full \(2N\). Integration against \(T^{-2}dT\) and the two-sided weighted row argument for (6) of lower.md prove the restricted norm estimate.

Take \(T=10^{100}\) for the omitted terms. Their index pairs \(i,j\) are distinct and satisfy \(|\sin((i-j)h)|\le2\rho_*\). Thus after changing \(j\) to its antipode, the shorter separation \(l\) is within \(3\rho_* N\) of either 0 or \(N\), excluding \(N\) itself. On rows and columns with \(J\le T\), hence \(|p|\ge1/2\), (5) of lower.md now gives absolute row sums at most \(1000\sqrt{T\rho_*}\). For \(l\) close to zero use \(\rho_l\ge1\), and for \(N-l=j_0\) close to zero use \(\rho_l\ge2j_0/N\) and sum \(j_0^{-1/2}\) up to \(3\rho_* N\). This includes all low outputs from low inputs. Consequently
\[
       \sup_{k_0}\| W\mathcal T_{|S|^2-P_S} W\|
          \le 4000 T^{-1/4}+1000\sqrt{T\rho_*}<10^{-15}.          \tag{H7}
\]
It remains to approximate the kept products, whose frequencies stay away from the two degenerate cases for the two-circle Jacobian.


## 4. Clipping transverse products (proved)

Use the unitary planar Fourier transform with factor \(1/(2\pi)\) in each direction of the transform pair, and the real function \(\phi\) defined by
\[
     b=10^{-4} h^2,\qquad
      \widehat\phi=(2b)^{-1}{\bf1}_{[-b,b]^2},\qquad
                       \phi_y(x)=\phi(x-y).
\]
It has \(L^2\) norm one. For a bounded function \(f\) define
\[
            \|f\|_{p,y}=\left(\int_{\mathbb R^2}
                          |f(x)|^p|\phi_y(x)|^2 dx\right)^{1/p}.
\]
A list of exponentials of frequencies separated by at least \(.09 h^2\) is orthonormal in this weighted measure for every \(y\), by disjoint Fourier supports after multiplication by \(\phi_y\). The same orthogonality holds for the measure with density \(|\partial_e\phi_y|^2\) for any unit direction \(e\), with squared norms at most \(2b^2\).

For each arc let
\[
        Y_I=S_I/\max(1,|S_I|),\qquad
        f_I=|S_I-Y_I|^2=(|S_I|-1)_+^2 .
\]
Uniformly in \(y\),
\[
 \begin{split}
 \|S_I\|_{2,y}^2&\le w,\quad \|S_I\|_{4,y}^4\le 2w^2,\\
 \|f_I\|_{1,y}&\le 2w^2,\quad\|f_I\|_{2,y}\le2w,\quad
                 \|\partial_{e_I}(\phi_y f_I)\|_2\le5w^3 .         \tag{H8}
 \end{split}
\]
Here the last norm is ordinary planar \(L^2\). Indeed \(\# I\le 1+w/h\le 2Nw\), where \(\# I\) counts indices. Each nonzero difference \(v_i-v_j\) in one arc occurs only once. Moreover all these differences and zero are separated by at least \(.09 h^2\). To see this on the ideal vertices, for index separation \(l\in[0,N]\) the radii \(2r\sin(lh/2)\) have successive gaps at least \(2r(1-\cos(h/2))\ge h^2/\pi^2\). For fixed nonzero signed separation the directions are spaced by \(h\) and the minimum vector separation is at least \(4r\sin^2(h/2)\ge4h^2/\pi^2\). Opposite signed separations inside one arc have directions in opposite cones of angular width \(w\). Rounding changes each difference by at most \(2c h^2\). The individual vertices themselves are separated by \(\ge h/2\).

Apply the weighted orthogonality to \(S_I\) and then \(|S_I|^2\), treating the constant separately. This gives the second and fourth moment bounds. Also all frequencies of \(|S_I|^2\) have projections on \(e_I\) of modulus \(\le2w^2\) by the cosine bound and \(h\le w\). Hence
\[
 \|\partial_{e_I}|S_I|^2\|_{2,y}\le4 w^3,\qquad
            \|(\partial_{e_I}\phi_y)|S_I|^2\|_2\le 2 b w .
\]
The composition \(x\mapsto(\sqrt x-1)_+^2\) for \(x\ge0\) has derivative bounded by one and is bounded by both \(x\) and \(x^2\). Use the product rule and \(2b\le w^2\) to finish (H8).

For each kept pair and each \(y\) we have
\[
          \int |\phi_y|^2 f_I |S_{J'}|^2\le
                                 100 w^{5/2}\rho_*^{-1/2} .       \tag{H9}
\]
The constant in \(|S_{J'}|^2\) contributes at most \(2w^3\). For \(i,j\in J'\), \(i\ne j\), write \(q=v_i-v_j\). We have
\[
         |q\cdot e_I|\ge(\rho_*/3)h|i-j|
\]
using the linear order within the arc. In fact the derivative of the ideal projection has modulus at least \(\rho_*-w\) in angular coordinates, with fixed sign. The rounding error in the difference is at most \(2ch^2\). Here \(2ch\ll\rho_*\), for instance \(h<10^{-40000000}\). By the uniqueness just proved, the periodic coefficients \(a_q\) of \(|S_{J'}|^2\) obey
\[
 \sum_{q\ne0}\frac{|a_q|^2}{1+(q\cdot e_I/w^2)^2}
       \le \frac{2\# J'}{(2N)^2}\sum_{l\ge1}
                 \frac1{1+(\rho_* h l/(3w^2))^2}
       \le 10 w^3/\rho_* .
\]
Use the integral from zero to infinity of the decreasing summand. On the other hand, summing over these nonzero differences,
\[
 \sum_q(1+(q\cdot e_I/w^2)^2)
      |\langle \phi_y e^{iq\cdot x},\phi_y f_I\rangle|^2
             \le 3\big(\|\phi_y f_I\|_2^2+
                        w^{-4}\|\partial_{e_I}(\phi_y f_I)\|_2^2\big).
\]
Indeed the Fourier supports of the first arguments lie in disjoint squares of radius \(\sqrt2 b\) about \(q\). At any frequency \(u\) in such a square the weight is at most \(3(1+(u\cdot e_I/w^2)^2)\). Apply Cauchy–Schwarz on each square and use Parseval on the plane. Combining the last two estimates by Cauchy–Schwarz and using (H8) proves (H9). Since \(|Y_I|\le|S_I|\), changing the two factors successively gives
\[
       \|S_I\overline{S_{J'}}-Y_I\overline{Y_{J'}}\|_{2,y}^2
                        \le400 w^{5/2}\rho_*^{-1/2}.              \tag{H10}
\]

## 5. Filtering the products and summing the errors (proved)

Write \(q_*=e_I-e_{J'}\). For each kept pair take a Fourier multiplier \(\mathcal R_{I J'}\) centered at \(q_*\). At frequency \(q\in\Gamma\) use the product in the two coordinates of
\[
    m_D((q-q_*)_j),\qquad
    m_D(x)=2(1-|x|/(2D))_+-(1-|x|/D)_+,\quad D=4w .
\]
It is convolution on the plane with a kernel of \(L^1\) norm at most nine. Indeed the triangle in one dimension is the normalized autocorrelation of an interval indicator, hence its convolution kernel is the squared modulus of the unitary transform of the indicator divided by the interval length. This kernel is nonnegative with integral one, and centering just modulates it. Applying the planar convolution to a bounded periodic function gives the indicated periodic coefficients by Fubini. The filter has support \(|q-q_*|\le12w\) and equals one at every frequency of \(S_I\overline{S_{J'}}\), since the vertices there are within \(w\) of the respective centers, including radial and rounding errors. Define the real polynomial
\[
       R(S)=D_S+\sum_{\rm kept}\mathcal R_{I J'}
                                     (Y_I\overline{Y_{J'}}).
\]
The support contains only finitely many lattice points. Reversal gives conjugate terms, and \(\|R(S)\|_\infty\le1+9M^2\le10^{20008}\).

Any point \(q\) of the plane belongs to at most \(10^6/\rho_*\) of the enlarged supports \(|q-q_*|\le20w\). For a contributing pair the angle condition gives
\[
    |q_*|\ge\rho_*,\quad |q_*|\le 2-\rho_*^2/4,\quad
                \rho_*/2\le |q|\le2-\rho_*^2/8
\]
by \(|q_*|^2(1-|q_*|^2/4)=\det(e_I,e_{J'})^2\) and \(20w\le\rho_*^2/8\). Also
\[
      \big||e_I-q|^2-1\big|\le 50w,\qquad
                           |\det(e_I,q)|\ge\rho_*/2 .
\]
As a function of the center angle of \(I\), the squared distance has derivative of modulus \(2|\det(e_I,q)|\). The allowed angles on each monotone semicircle are thus in an interval of length at most \(100w/\rho_*\), using the subinterval where the derivative has modulus at least \(\rho_*\). For each such \(I\), \(e_{J'}\) lies within \(20w\) of \(e_I-q\), hence there are at most 200 choices by the chord formula. These counts prove the overlap bound.

Let \(Z=R(S)-P_S\). For each pair, convolution in (H10) increases the supremum over \(y\) of the norm by at most nine, by the triangle inequality and translation of the window. Multiplying each filtered error by \(\phi_y\) leaves its Fourier support in the enlarged support just considered, since \(12w+\sqrt2 b\le20w\). By Cauchy–Schwarz at each frequency and planar Parseval,
\[
 \begin{split}
       \sup_y\|\phi_y Z\|_2^2
       &\le (10^6/\rho_*) M^2\cdot81\cdot400 w^{5/2}\rho_*^{-1/2},\\
        \sup_y\|\phi_y Z\|_2&\le10^8 w^{1/4}\rho_*^{-3/4}.          \tag{H11}
 \end{split}
\]

## 6. From local estimates to all fibers (proved)

Here we first work on the plane and use \(W=J^{-1/2}\) as a Fourier multiplier. Set \(R_0=10^{50000}\). For \(q\) on the Fourier support of \(\phi_y Z\), uniformly in \(y\),
\[
  \int_{\{J(p),J(p-q)\le 2R_0\}}
                 \frac{dp}{J(p)J(p-q)}\le 10^{12} h^4/\rho_* .   \tag{H12}
\]
Indeed \(|\det(p,p-q)|\ge\rho_*/4\) on this set. Its square by the cosine identity is
\[
 |p|^2 |p-q|^2
       -\tfrac14\big(|p|^2+|p-q|^2-|q|^2\big)^2
                  \ \ge\ \rho_*^2-10^3(w+R_0h^2),
\]
by comparison with \(p=e_I,\ q=q_*\) for a contributing pair. The Jacobian of the two energies \(E(p)=|p|^2-1,\ E(p-q)\) has absolute value \(4|\det(p,p-q)|\) and multiplicity at most two by (15) of NOTES.md. Integrating \((1+|E|/h^2)^{-1}\) over \(|E|\le2R_0 h^2\) costs \(2h^2\log(1+2R_0)\le 3\cdot10^5 h^2\). This gives (H12).

The weighted multiplication by \(\phi_y Z\) on \(J\le2R_0\) has norm at most \(10^6 h^2\rho_*^{-1/2}\|\phi_y Z\|_2\) by integrating the squared kernel in both momenta with (H12). Its Fourier convolution kernel before weighting is \(\widehat{\phi_y Z}(p-p')/(2\pi)\). We use this estimate on the two localized inputs \(\phi_y f,\phi_y g\), where \(f,g\) have Fourier support in \(J\le R_0\). Their new Fourier supports lie in \(J\le 2R_0\) because \(|p|\le2\) on the original support and \(\sqrt2 b\) is the maximum frequency increment. Also, writing \(D=-\mathrm i\nabla\),
\[
      \int_{\mathbb R^2}\|J(D)^{1/2}\phi_y f\|_2^2\,dy
                        \le 2\|J(D)^{1/2} f\|_2^2 .
\]
In the product transform take Parseval in \(y\). The left side becomes
\(\int J(p+u)|\widehat f(p)|^2|\widehat\phi(u)|^2\,dp\,du\), and \(J(p+u)\le2J(p)\) on the integration support. The same holds for \(g\).

To recover the original pairing, note
\[
       C_b=\int\phi^3=\frac{9b}{16\pi}\ge10^{-5}h^2,\qquad
       \langle f,Zg\rangle=C_b^{-1}\int
           \langle\phi_y f,(\phi_y Z)\phi_y g\rangle\,dy .
\]
The value is obtained by integrating the convolution of two copies of \(\widehat\phi\) against the third, with factor \(1/(2\pi)\). In each coordinate the overlap function \(2b-|u|\) integrates to \(3b^2\) on \([-b,b]\). Fubini is justified by \(\phi\in L^2\cap L^\infty\), \(f,g\in L^2\) and boundedness of \(Z\) for fixed \(N\). Use (H12) as above and Cauchy–Schwarz in \(y\). This bounds the norm of the compression of \(W Z W\) to \(J\le R_0\) by
\[
              2\cdot10^{11}\rho_*^{-1/2}\sup_y\|\phi_y Z\|_2
                          <10^{-15}
\]
by (H11).

For either outside part \(J\ge R_0\), use \(10^{20008}/\sqrt{R_0}\) on \(R(S)\) and \(2000 R_0^{-1/4}\) on \(P_S\) by (H6), since even its constant consists of the original diagonal pairs. These bounds hold on all translates and thus also on the plane. Finally \(W Z W\) itself acts fiberwise. The fiber operators are continuous in \(k_0\) in operator norm, since the convolution is fixed and \(W(p)\) is uniformly continuous at fixed \(h\). Its whole-plane norm bounds every fiber norm, by taking a unit vector at one translate and using it on a neighborhood as in NOTES.md §2. These estimates more than suffice with (H7) to prove (H4) and hence Theorem H.

## 7. Diagnostics and scope

**Numerical.** [cap_filter.py](scripts/cap_filter.py) checks (H3), the rounded differences and row estimates, the transverse derivative comparison, clipping on finite tori with coherent and random phases, the filtered errors and overlap count, the two-energy weighted count and the parameter inequalities ([output](output/cap_filter.txt)). The finite Fourier transforms use coarser grids and reduced clipping height to exercise the inequalities in small tests. The difference counts also use the specified nearest grid. [clipping.py](scripts/clipping.py) contains the identity and amplitude checks and tests from earlier approaches using a sixth moment, a spatial cutoff and phase averaging ([output](output/clipping.txt)). The latter approaches gave weaker uniform estimates and are unnecessary for (H4).

[local_clipping.py](scripts/local_clipping.py) checks the uniform argument on skew lattices, the continuous kernel and cubic window formulas, discrete models of the local estimates and the two-energy integral ([output](output/local_clipping.txt)). Two initial diagnostics failed. Merely distinct differences in a four-point toy list did not give disjoint supports under modulation by the Fourier window. The corrected test separates all differences, as proved in §4. In the integral test \(h=.02,\ R_0=60,\ |q|=1.95\) left too little determinant margin. The successful small tests use \(h\le.013\), and the proof uses \(R_0h^2\ll\rho_*^2\). The earlier estimate by counting points on the reciprocal grid directly would lose the inverse mesh size in norm and would not give the uniform version of (H4).

**Scope.** Theorem H proves transfer with a correction for all phases. It does not decide the physical TE gap for an unaltered fourth-root list on the original grid. Its input test is part of the statement. The proof gives no sufficiency for arbitrary phases when the input fails that test.

