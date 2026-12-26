# Direct scalar realization by finitely many Fourier modes

**Proved by hand.** The improved small-contrast Maxwell bound (F1) can be attained by a real scalar trigonometric polynomial, with an explicit upper bound on its frequencies. This gives an alternative proof of the realization step without any limit of fine laminates. The matrix correction at second order in the scalar modulation comes from pairs of opposite frequencies. Three frequencies adding to zero produce the required skew first derivatives at third order. Varying two extra amplitudes on each of nine lines adjusts a matrix of multiplication operators while keeping the leading second derivatives isotropic. This supplement uses [NOTES.md](NOTES.md) through §7 and the fiber interpretation of §9.1, and [FLATTEN.md](FLATTEN.md) through §6.

## 1. Statement and scales [proved]

Let \(0<\delta\le\exp(-10^{12})\), \(h=400+\log(1/\delta)\),
\[
 M=\lceil10^{30}\delta^{-4}\log h\rceil,\quad N=2M,\quad
 q=2/(N+1),\quad B=\log N,\quad s=q^{1/8}B^{-100}.
\]
Take \(L=10^{13}N\) rounded upwards to a multiple of \(2\pi s\). There is a real \(L\)-periodic scalar dielectric in \([1,1+\delta]\), in each of the three coordinate directions, with
\[
 \begin{split}
  \text{relative width of a complete gap}
      &\ \ge 10^{-36}\delta^4/\log h,\\
 L\sqrt{\lambda_{\rm mid}}/(2\pi)&\ \le 10^{44}\delta^{-4}\log h,\\
       \widehat\varepsilon(g)&=0\quad (|g|>12/s).
 \end{split}                                                         \tag{T1}
\]
In particular each nonconstant Fourier harmonic has wavelength at least \(s/30\) in midpoint wavelengths. The frequency bound concerns this specific representation of the medium. No assertion about a minimum geometric distance between level surfaces is intended.

Numbered formulas without letters refer to the notes, and labels F refer to the phase supplement. Use the same background sources as in the notes. The other ingredients are elementary, including the short analytic extension and the Fourier estimates given here. All claims through §7 are **proved**.

Write
\[
 d=10^{-3}\delta,\quad H=B^{50},\qquad
 a=B^{201}\sqrt q,\qquad Y=B^{1000}q^{1/8}.
\]
Here \(d\) denotes a new scalar amplitude. For use in numerical estimates,
\[
 \begin{gathered}
 10^{12}\le B\le5h,\quad \log B\le2\log h,\quad
 q^{1/4}\le d\le B^3 q^{1/4},\quad
 B^{10^5} q^{.001}\le 10^{-100},\\
 sH=B^{-50} q^{1/8},\quad
 10^{40}\left(d^5+d^4sH+d^3s^2 H^2+d^2s^4H^4+d^3s H Y^3\right)
       <10^{-15} q .                                                \tag{T2}
 \end{gathered}
\]
Indeed \(q\) lies between \(\delta^4/(2\cdot10^{30}\log h)\) and \(\delta^4/(10^{30}\log h)\), \(h\le B\) and \(q\le 2e^{-B}\). The first line follows by substitution and monotonicity of \(B/\log B\). In the second line after division by \(q\), the second and fifth terms in parentheses have a positive power of \(q\), as does the first. The third and fourth terms are at most \(B^{-91}\) and \(B^{-194}\).

### 1.1 Axial truncation

Use (F3)–(F4) for this \(L\), which satisfies (2). Truncate \(\widetilde w\) to \(|g|\le B^4\), writing \(w_0^{\rm cut}\) for this trigonometric polynomial. The sup errors through three derivatives are at most \(q^5\).

Here are details to justify the truncation. The phases (F12) preserve absolute Fourier coefficients, so it suffices to treat the original \(w_0\) of (3). In §5.3 of the notes, for \(|z|=10\) use the system for \(\psi=\sqrt T,\ u=\psi'\), and \(w_0\),
\[
 \psi'=u,\quad u'=(W-z+z/\psi^4)\psi,\quad w_0'=W-w_0^2,\qquad
 W=\frac{1}{2\pi\mathrm i}\oint_{|z|=10} 2\psi^2\,dz .
\]
Use the circle with positive orientation. The last formula is coefficient extraction. At every real position all three entries are within \(10^{-3}\) of \(1,0,0\), respectively, in sup norm on the circle, by (29) and the derivative bounds there. On the closed ball of radius \(1/4\) about such data, the right side has size and Lipschitz constant at most \(10^5\) in the maximum of the sup norms, using \(|\psi|\ge1/2\), \(|z|=10\) and the circle length. Integrate along straight segments in a complex position disk of radius \(10^{-8}\) about each real point. Successive substitution starting with the constant initial data stays in this ball with contraction factor \(\le10^{-3}\). The limit is analytic by uniform convergence, agrees on the real line by uniqueness, and these disks give a periodic extension to the strip. In particular \(|w_0|\le1\) there. Shifting the Fourier integral by \(\pm 5\cdot10^{-9}\mathrm i\) bounds each coefficient by \(e^{-5\cdot10^{-9}|g|}\). Summing outside \(B^4\) with weights \(1+|g|^3\) costs at most \(10^{50} L e^{-2\cdot10^{-9}B^4}<q^5\), for example by factoring out this exponential and grouping the remaining terms into intervals of length 1.

Use \(w=(w_0^{\rm cut}(x_i))_{i=1}^3\) in the auxiliary \(P_*\) and (36)–(40). Its scalar profile has mean zero, is real and has sup norms through three derivatives bounded by \(a\). The change in each axial potential from (F4) is bounded by \(2q^5\) in sup norm. The triple-sum bound \(q/25\) still holds by min–max and the margin \(.041q\) after (F4), so (33),(38) hold here. In particular, in the notation of §7 of the notes,
\[
 \begin{split}
 S_*:= B_1^* S(P_*) B_1
  &=\big(T+V+D_0^{\rm mult}+\textstyle\sum_m K_m\partial_m - V G V\big)_0
        +E_1,\qquad \|E_1\|\le10^{15}a^3,\\
 \|V\|_\infty&\le10^6\sqrt{q\log B}<.002d^2,\quad
 \|D_0^{\rm mult}\|_\infty\le100a^2,\qquad |(K_m)_{im}|\le2a^2 .      \tag{T3}
 \end{split}
\]
Here the last bounds follow from (F3),(39) and \(\sqrt{q\log B}\le\sqrt2\,10^{-15}\delta^2\). We retain the important facts that \(K_m\) is skew, supported in row and column \(m\) and independent of \(x_m\). The supports in frequency of the coefficients in (39) have radius at most \(2 B^4\).

## 2. A scalar modulation [proved]

Use the nine representatives \(u\) consisting of
\[
            {\bf e}_i,\qquad {\bf e}_i+\sigma {\bf e}_j
                      \quad(i<j,\quad \sigma=\pm1).
\]
Call the second group the face diagonals. Use all signed labels \(\nu=\pm r u\), \(r=1,3,7\), in addition to 0. For \(v\ne0\) write \(P_v=vv^{\mathsf T}/|v|^2\). The mapping \((\lambda_u)_u\mapsto\sum_u\lambda_u P_u\) has a right inverse \(\mathcal J\) on real symmetric \(3\times3\) matrices given by
\[
       (\mathcal J X)_{{\bf e}_i}=X_{ii},\qquad
       (\mathcal J X)_{{\bf e}_i+\sigma{\bf e}_j}=\sigma X_{ij}.
\]
This follows directly by pairing the signs. Its norm from matrix operator norm to maximum norm is at most one.

Seek a scalar multiplier
\[
            F(x)=\sum_\nu e^{\mathrm i\nu\cdot x/s} f_\nu(x),\qquad
            f_0=-\tfrac{127}{16} d^2,\qquad f_{-\nu}=\overline{f_\nu}.
                                                                          \tag{T4}
\]
For \(r u\) use real profiles \(h_{u,r}\). Set \(f_{ru}=d h_{u,r}\) except at the six face diagonals with \(r=1\), where \(f_u=\mathrm i d h_{u,1}\). Write \(h_{{\bf e}_i,1}=A=1/16\) and \(h_{{\bf e}_i+\sigma{\bf e}_j,1}=y_{ij\sigma}\). We will have \(|y_{ij\sigma}|\le Y\), \(|h_{u,r}|\le2\), and all envelopes supported in \(|g|\le H\) in Fourier space. The field is then a real scalar with \(\|F\|_\infty\le 110d\).

We want two conditions on the other amplitudes on each line. Up to very small errors to be specified, they are
\[
   \sum_{r} h_{u,r}^2 =L_u+\xi_u,\qquad
   \sum_{r} h_{u,r}^2/r^2=C_u,\qquad
   \begin{array}{c|cc}
    & L_u & C_u\\ \hline
    \text{axis}&11/32 &1/64\\
    \text{face diagonal}&29/16&1/16
   \end{array}                                                        \tag{T5}
\]
with \(|\xi_u|\le .005\). Indeed \(2\sum L_u P_u= (127/16)I\) by sign symmetry, explaining the constant in (T4). The \(\xi_u\)'s will correct symmetric multiplication terms. The \(C_u\)'s enforce a constant second-order symbol.

## 3. Expansion on the low-frequency space [proved]

Use \(p=-\mathrm i\nabla\). As before \(S\) is the Schur complement onto \(|p|\le2\), and \(G\) is the free inverse on the high space extended by zero. This is the electric equation at parameter 1 before the final constant rescaling. Expand
\[
  S(T+F)=\big(T+F-F G F+F G F G F-F G F G F G F\big)_0+E,\qquad
                      \|E\|\le2(110d)^5 .                             \tag{T6}
\]
This follows from (35) before truncation, now using \(\|G\|_{2\to2}\le1\).

For clarity consider the terms in (T6) as sequences of labels \((\nu_1,\ldots,\nu_l)\) listed from **input to output**. Move the exponentials to the output side. At step \(j<l\) the multiplier between envelopes is \(G(p+v_j/s)\), with \(v_j=\sum_{i\le j}\nu_i\). The symbol argument \(p\) at this stage has modulus at most \(2+4H\) before the carrier shift. Thus only \(v_l=0\) contributes after compression. For \(v_j=0\) use the exact multiplier \(G\), including its cutoff. For \(v_j\ne0\) the shifted symbol equals
\[
 G_v(s,p)=\frac{s^2 I-(v+sp)(v+sp)^{\mathsf T}}{|v+sp|^2-s^2}
      =-P_v-s Q_v(p)+s^2 R_v(p)+\cdots ,
\]
where
\[
 \begin{split}
 Q_v(p)&=(vp^{\mathsf T}+pv^{\mathsf T}-2(v\cdot p)P_v)/|v|^2,\\
 R_v(p)&=(I-pp^{\mathsf T}+2(v\cdot p)Q_v(p)+(|p|^2-1)P_v)/|v|^2.
 \end{split}                                                        \tag{T7}
\]
This is (42) with extended labels. For the complex variable \(s'\) on \(|s'|\le(100H)^{-1}\), use the bilinear square in the formula. The denominator has modulus at least \(.8|v|^2\), the symbol norm is at most 3, and \(G_{-v}(s',p)=G_v(-s',p)\). The norm bounds follow by \(|p|\le2+4H\le6H\), \(|v|\ge1\). By Cauchy's formula, for any one sequence the error of expanding the nonzero-shift factors through combined degree \(j\) in \(s\), \(0\le j\le3\), has norm at most
\[
             100 (100sH)^{j+1}\prod_{i=1}^l \|f_{\nu_i}\|_\infty      \tag{T8}
\]
between low projections. Here one can retain projections onto the successive bounds on the unshifted frequencies. All products are finite dimensional and the estimate uses at most three multipliers.

Call a sequence a first return if \(v_l=0\) and \(v_j\ne0\) for \(0<j<l\). Include the singleton 0. Define a symmetric multiplication operator
\[
 B_2=f_0 I+2d^2\sum_{u,r}h_{u,r}^2 P_u .
\]
This is the sum through length two for first returns at Taylor degree zero. Also define
\[
 M_{34}
  =\sum_{\substack{\text{first returns}\\ l=3,4}}
          f_{\nu_l}\cdots f_{\nu_1}\,P_{v_{l-1}}\cdots P_{v_1}.        \tag{T9}
\]
All signs are positive here because the \(l-1\) negative projection symbols cancel the sign in (T6). These are real symmetric matrices. Simultaneous negation of the labels conjugates, and reversal transposes, using \(P_{-v}=P_v\).

The part with at least two returns in (T6) equals \(-(B_2 G B_2)_0\) up to an error bounded by \(10^{22}(d^5+d^4sH)\). In fact, count nonzero letters as degree 1 and zero letters as degree 2 in \(d\). Each return costs at least degree 2. Thus, up to degree four, there must be exactly two, each a singleton 0 or an opposite pair. Use (T8) through Taylor degree zero leaving the exact \(G\) at the return. The minus sign is the one extra inverse between the two first returns. For the bound there are at most \(2\cdot55^4\) sequences and each letter costs at most \(8d\) or \(8d^2\). Every sequence of higher degree here can be estimated by the operator norms of the three or fewer intermediate inverses. This argument respects the cutoff on \(G\) at the intermediate zero label.


## 4. Opposite pairs and the constant differential part [proved]

For a first return of length two use (T8) through degree 3. Odd degrees cancel by pairing opposite labels, since each amplitude has constant complex phase times a real function. The only addition to \(B_2\) is therefore
\[
                 -2d^2s^2 \sum_{u,r}
                         h_{u,r} R_u(p) h_{u,r}/r^2,                 \tag{T10}
\]
up to error \(\le10^{18}d^2 s^4H^4\). Use \(R_{ru}=R_u/r^2\). Products of functions with differential operators denote composition.

Let \(M_2\) denote the real symmetric matrix
\[
 M_2=-2d^2s^2\sum_{u,r}\frac{h_{u,r}}{r^2}
                       \left[(R_u(p)-R_u(0))h_{u,r}\right],           \tag{T11}
\]
where the derivatives in brackets act only on the indicated scalar. If (T5) holds exactly, (T10) equals
\[
                  M_2-2d^2s^2\sum_u C_u R_u(p).
\]
In fact, the terms with one derivative on the input and one on \(h_{u,r}\) involve \(\sum_r h_{u,r}\partial_m h_{u,r}/r^2\), zero by differentiation of the second condition in (T5). If each error in (T5) is a trigonometric polynomial with frequency support of radius \(\le 2H\) and sup norm \(\le q^5\), this calculation has error \(\le10^8 d^2s^2 H q^5\) after compression. Use the product rule and the bound \(100H\) on the sup norm cost of one derivative, by the one-coordinate argument in §4.3 of the phase supplement. For example all entries of each coefficient of each \(p_i p_j\) in (T7) for these \(u\) are bounded by 30, and on the input \(|p|\le2\).

Set
\[
 \gamma=6/64+6/16=15/32,\qquad
                    \ell(p)=(I+2pp^{\mathsf T})/15 .
\]
Then
\[
                 2\sum_u C_u R_u(p)
                    =\gamma\left(\frac{11}{15}I+T\ell(p)\right).      \tag{T12}
\]
To see it, average the directions \(n=\pm u/|u|\) with weights \(C_u/|u|^2\), of total \(\gamma\). After normalization, the mass on axes is \(1/5\), with \(4/5\) on the face diagonals. The normalized second coordinate moments are \(1/3\), fourth moments \((1/5)/3+(4/5)/6=1/5\), mixed fourth moments with two squares \(1/15\), and odd coordinate powers average to zero. Substitution in (T7), using \(\mathbb E[(n\cdot p)^2 nn^{\mathsf T}]=(|p|^2 I+2pp^{\mathsf T})/15\), gives the same identity as in §8.1 of the notes. This calculation is why it is useful to have the second constraint in (T5).

## 5. Three frequencies and the skew derivative [proved]

For first returns of length four keep only (T9). For length three use (T8) through degree one. Terms with a zero letter can be kept just at degree zero because of the additional factor \(d\). A closed triple with no zero letter must use one common \(r\). Indeed 7 exceeds \(3+3\) and 3 exceeds \(1+1\), and if the largest radius occurs twice its sum in every coordinate is a multiple of that radius. The two largest vectors cannot add to zero. At radii 3 or 7 the amplitudes are real, so the terms of degree one cancel under negating all labels. At radius 1, the parity of the sum of coordinates shows there are either one or three face diagonals. The terms of degree one with three of them cost an extra \(Y^3\) and we drop them.

The remaining triples have labels
\[
      a_1={\bf e}_i,\quad a_2=\sigma{\bf e}_j,\quad
      a_3=-{\bf e}_i-\sigma{\bf e}_j,\qquad i<j,\quad \sigma=\pm1,
\]
together with their permutations and common negatives. The amplitudes of the axial waves are constants. Before differentiation of the one varying amplitude, the coefficient of \(s\) for each ordered triple \(a',b',c'\) of these labels comes from \(G_{-c'}(s,p)G_{a'}(s,p)\) and is
\[
                         P_{c'}Q_{a'}(p)-Q_{c'}(p)P_{a'} .
\]
Summing this expression over all six permutations of \(a_1,a_2,a_3\) gives a skew matrix denoted by \(R_{ij\sigma}^*(p)\), where the star is a label here. For \(i=1,j=2\), direct substitution in (T7) gives its upper triangular entries
\[
          (12):\ \sigma p_1-p_2,\qquad
          (13):\ p_3/2,\qquad
          (23):\ \sigma p_3/2 .                                     \tag{T13}
\]
The others follow by permuting coordinates. For instance one can first sum \(\sum_{l\ne m}[P_{a_l},Q_{a_m}(p)]\), where \([P,Q]=PQ-QP\), using \(P_{a_3}=(a_1+a_2)(a_1+a_2)^{\mathsf T}/2\).

Including the coefficients and their common negatives gives the following derivative part, with the displayed derivatives now acting on the input alone.
\[
              -2 d^3 s A^2\sum_{i<j,\sigma}
                              y_{ij\sigma} R^*_{ij\sigma}(\nabla).   \tag{T14}
\]
Indeed the coefficient at \(a_3\) is \(-\mathrm i d y_{ij\sigma}\), and \(p=-\mathrm i\nabla\) contributes another \(-\mathrm i\). Both signs reverse in the needed way under common negation of the labels, yielding equal contributions.

To equate (T14) with \(\sum_m K_m\partial_m\), solve for numbers \(z_{ij}\), \(i\ne j\), at each spatial point. For each \(i\), with \(j,k\) the other two coordinates in either order, take
\[
 \begin{pmatrix}-1&1/2\\1/2&-1\end{pmatrix}
 \binom{z_{ij}}{z_{ik}}=
                 \binom{(K_j)_{ij}}{(K_k)_{ik}},\qquad
          y_{ij\sigma}=-\frac{z_{ij}+\sigma z_{ji}}{4d^3s A^2}
                              \quad(i<j).                            \tag{T15}
\]
In (T13) the terms in \((1,m)\partial_m,\ m\ne1\), are independent of \(\sigma\). Those in \((2,m)\partial_m,\ m\ne2\), carry the sign \(\sigma\). Thus the sum and difference of the amplitudes for the two signs give just the system (T15). The matrices \(K_m\) have no other entries apart from those forced by skew symmetry. The inverse of the numerical matrix has maximum absolute row sum 2, so
\[
               |y_{ij\sigma}|\le 10^4 a^2/(d^3 s)\le Y .
\]
Their Fourier supports lie in \(|g|\le 2 B^4\).

Denote the entire order-one term for these triples by \(\sum_m K_m\partial_m + M_{31}\). This defines the multiplication part \(M_{31}\) explicitly by applying that order-one term to the constant coordinate vectors. More precisely, for each ordered triple \(a',b',c'\), take the coefficient of \(s\) and multiply it by \(s\) in
\[
 f_{c'}(-P_{c'}+s Q_{c'}(p))\, f_{b'} (-P_{a'}-s Q_{a'}(p)) f_{a'} .
\]
In extracting the coefficient regard the amplitudes as fixed and sum the indicated permutations and their common negatives. This is an operator of order at most one. It is real by conjugation and common negation, and formally self-adjoint since taking the adjoint reverses and negates the labels (the intermediate labels are then the previous ones in reverse order). The separate derivative part is formally self-adjoint by skew symmetry and \(\partial_m K_m=0\). Consequently \(M_{31}\) is real symmetric. It has norm \(\le 10^{10}d^3s H Y\), by (T7), the bound on the \(y\)'s, and the derivative bound used after (T11).

Altogether, the error for length three and four first returns in (T6), after keeping (T9), (T14) and \(M_{31}\), is at most
\[
              10^{24}\big(d^4 sH +d^3s^2H^2+d^3sH Y^3\big).           \tag{T16}
\]
Use (T8) for the first two errors and the same Cauchy bound for the linear coefficient for three face diagonals. There are fewer than \(2\cdot55^4\) sequences and each amplitude costs at most \(8d\), \(8d^2\) for a zero, or \(dY\) for a first-radius face diagonal.


## 6. Fixing the multiplication terms [proved]

Only the 18 real amplitudes at radii 3 and 7 remain to be chosen. In (T5), let \(b_u=A^2\) on the axes and 0 on the face diagonals, and put \(v_u=h_{u,1}^2-b_u\). Define
\[
 T_{u,r}=r^2(C_u-b_u)/2\ \ (r=3,7),\quad
 c_{u,3}=\frac{-v_u-(\xi_u-v_u)/49}{1/9-1/49},\qquad
 c_{u,7}=\xi_u-v_u-c_{u,3}.
\]
The exact choice of squares would be \(T_{u,r}+c_{u,r}\), by solving the two equations. In fact \(b_u+T_{u,3}+T_{u,7}=L_u\). For \(|\xi_u|\le .005\) we have \(T_{u,r}\ge .05\), \(|c_{u,r}/T_{u,r}|\le .1\) and \(\sqrt{T_{u,r}}\le1.3\). These follow using \(0\le v_u\le Y^2\), \(c_{u,3}=-10.8v_u-.225\xi_u\), and \(c_{u,7}=9.8 v_u+1.225\xi_u\).

Put \(J=\lceil10B\rceil\) and use trigonometric polynomials
\[
       h_{u,r}(\xi)=\sqrt{T_{u,r}}\sum_{\ell=0}^J
                 {1/2\choose\ell}\left(\frac{c_{u,r}}{T_{u,r}}\right)^\ell
                                \qquad (r=3,7).                       \tag{T17}
\]
The omitted geometric majorant is \(\le2\cdot10^{-J}\) for the amplitude, since the binomial coefficients have absolute value at most one. The two equations (T5) hold with errors at most \(q^5\), and \(|h_{u,r}|\le2\). The amplitudes are Lipschitz in \(\xi\) with constant at most 100 in maximum norm, by summing the differentiated geometric majorant. Their frequency supports lie within radius \(J\max(4B^4,R)\) if \(\xi\) has frequency support within radius \(R\).

Using (T17) in (T9),(T11), define the map
\[
 \mathcal D(\xi)=\frac{1}{2d^2}\mathcal J
 \left( V+D_0^{\rm mult}+\tfrac{11}{15}\gamma d^2 s^2 I
                    -M_{31}-M_{34}(\xi)-M_2(\xi)\right).              \tag{T18}
\]
All matrices in parentheses are real symmetric. Start at \(\xi^{(0)}=0\), apply the map **eight** times and take \(\xi=\xi^{(8)}\). No infinite iteration or equation on a function space is needed. To check the residual we also consider \(\xi^{(9)}\).

Here are detailed bounds on these steps. If \(R\ge4B^4\) bounds the current support radius and also the fixed coefficients from (39) and (T15), \(4JR\le B^2 R\) suffices at the next step, by the number of factors in (T9),(T11) and the formula for \(M_{31}\). Thus through all the steps the envelope supports have radius at most \(H=B^{50}\). The following bounds apply to these candidate polynomials of sup norm \(\le .005\), with Lipschitz constants taken in maximum sup norm.
\[
 \begin{array}{c|cc}
 &\text{sup norm}&\text{Lipschitz constant}\\ \hline
 M_{34}&10^{16}d^3&10^{19}d^3\\
 M_2&10^{12}d^2 s^2 H^2&10^{15} d^2s^2 H^2 .
 \end{array}
\]
For the first line use \(2\cdot55^4\) products with norm of each letter bounded by \(8d\), replacing a single letter in each difference by its change bounded by \(100d\|\xi-\xi'\|_\infty\). Projections have norm one. For the second line use at most 27 products, (T7) with the entry bound 30 from §4, and \(\|\partial_i\partial_j h\|_\infty\le(100H)^2\|h\|_\infty\) also for differences. Equation (T2) then gives
\[
 \|\mathcal D(\xi)-\mathcal D(\xi')\|_\infty
                  \le q^{.2}\|\xi-\xi'\|_\infty,\qquad
 \|\mathcal D(\xi)-(2d^2)^{-1}\mathcal J V\|_\infty\le q^{.2}.
\]
For the second inequality use additionally \(100a^2\) for \(D_0^{\rm mult}\), \(10^{10}d^3sHY\) for \(M_{31}\) and \(s^2\le q^{1/4}\). All discarded scale ratios here are covered by \(10^{25} B^{3000}q^{1/4}\le q^{.2}\). By (T3) every iterate stays in \(|\xi_u|\le .005\), and the difference of the last two is \(\le q^{1.6}\).

Now (T4)–(T5) give
\[
 \|B_2-V\|_\infty\le100 d^2 q^{.2},
\]
since \(2 d^2\sum_u \xi_u P_u\) gives \(B_2\) to within \(18 d^2 q^5\) by (T5) and the constant cancellation. Also by (T18) and the last iterate difference,
\[
 \left\| B_2+M_2+M_{31}+M_{34}
                  -\tfrac{11}{15}\gamma d^2s^2 I
                  -V-D_0^{\rm mult}\right\|_\infty\le 100d^2 q^{1.6}.
                                                                         \tag{T19}
\]

## 7. Complete gap and frequency bound [proved]

Combining (T6)–(T16), (T19) and (T3) proves
\[
       \left\| S(T+F)-S_*+\gamma d^2s^2 (T\ell)_0\right\|<q/10^4.
\]
For detail, (T2) covers (T6), all Taylor errors, the errors of higher degree from multiple returns and (T16). Replacing \(B_2 G B_2\) by \(V G V\) costs at most \(10^5d^4 q^{.2}\) by §6 and \(\|G\|\le1\). The remaining costs are at most \(10^8d^2s^2 H q^5\) from (T10)–(T11), \(100d^2q^{1.6}\) from (T19) and \(10^{15}a^3\) from (T3). Each is less than \(10^{-10}q\).

As in §8.3 of the notes, let \(Q=I_U-\gamma d^2s^2\ell_0/2\). The last term in the display is handled by congruence. Since \(\|S_*-T_0\|\le100a,\ \|\ell_0\|\le1\) and \(\ell_0\) commutes with \(T_0\),
\[
   \|Q S_* Q-S_*+\gamma d^2s^2(T\ell)_0\|
                      \le 200d^2s^2(a+d^2s^2)<q/10^4 .
\]
By (33),(35),(38), \(Q S_* Q\) has inverse norm at most \(100/q\) as \(\|(B_1 Q)^{-1}\|\le2\). Thus \(S(T+F)\) has inverse norm at most \(200/q\).

We have proved exclusion at 1 for the scalar electric coefficient \(1-F\). The same perturbation argument as at the end of §8.3 in the notes, with \(\mathcal E=(1-F)I\) and \(\|F\|_\infty\le110d\), gives exclusion on the entire interval \(|\lambda-1|\le q/10^5\) for both magnetic polarizations in every fiber. Now take
\[
                 \varepsilon=(1+\delta/2)(1-F).
\]
It lies in \([1,1+\delta]\), is real and periodic, and the excluded interval scales by \(1/(1+\delta/2)\). By §9.1 of the notes this interval lies in a bounded gap with positive spectral endpoints, of relative width at least \(2q/10^5\). The gap ratio bound there gives \(1/2\le\lambda_{\rm mid}\le3\). The period and \(q\) thus give the first two bounds in (T1). The last follows from (T4) since \(7\sqrt2/s+H<12/s\). For a nonconstant Fourier harmonic the wavelength in midpoint units is \(\sqrt{\lambda_{\rm mid}}/|g|\), giving the stated lower bound. \(\square\)

## 8. Verification and limits

**Numerical.** `scripts/test_triad.py` and `scripts/test_returns.py` give tests with output under `output/`. They check both amplitude constraints, the fourth-order angular average, the Taylor formula, the cancellation with variable amplitudes in (T10), the signed triad identities and the symmetric multiplication remainder. They enumerate 54, 414 and 9900 first returns of lengths two, three and four. They test finite sums with momentum shifts from nonconstant amplitudes and separate estimates on the scales. The skew coefficient error in the tested case was below \(10^{-14}\). These small tests are independent of the asymptotic construction.

**Refuted shortcut.** Opposite pairs with scalar amplitudes of fixed phase cannot produce (T14) at Taylor degree one. Their two contributions cancel identically as in §4. The imaginary amplitudes and three-letter returns in §5 are important for this realization.

**Open.** I have no claim of optimality for the frequency cutoff. This result keeps the fourth power with the iterated logarithm of (F1). The profile selection and the second-order anisotropy requirement still enter the bound.

