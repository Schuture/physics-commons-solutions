# Changing the polarization with two short arcs

**Proved, computer assisted via the polygon estimates.** We strengthen Theorem S in three ways. Both changes of dielectric now cost only \(O(\delta^{4/3})\) in supremum norm. To remove the common gap at this order one can put all of the second change in a single conjugate pair of small Fourier patches, centered on \(\pm(1,1)\). The TE displacement in that step is \(O(\delta^2 n)\), where \(n\) may grow arbitrarily slowly to infinity. The argument uses a bounded product for **individual** vertices, a two-shift estimate and a rank-four coupling of short arcs. The comparison carries one extra positive level through the nonshared interactions. All statements through §5 are **proved**.

## 1. Statement and geometry

Take the grid, independent uniform circle phases, \(N,L,h,\delta_N\le\delta\le2\delta_N\), \(a\), spectra in \(a\lambda\), \(I,I_0\) and \(Q_0\) of [switch.md](switch.md) §1, with \(L\ge 10^{400}\). Thus \(h=\pi/N\), \(\delta_N=10^8 N^{-3/2}\), \(\Gamma=10^{-6}h^2\mathbb Z^2\), \(I=[-.003,.017]\), \(I_0=[-10^{-7},10^{-7}]\). Choose any integer \(n\) with
\[
                   10^{200}\le u=\log n\le L/2 .
\]
Here \(n\) is the number of vertices per arc. We use the same notation as Theorem S with new polynomials for media 1 and 2.

**Theorem J.** There are real trigonometric dielectrics \(\varepsilon_j=a(1-h^2 Q_j)\), \(j=0,1,2\), with the following properties, with probability tending to one as \(n\to\infty\). At each indicated pair of sizes \(n,N\) there is a positive probability of success.

| Medium | Excluded interval | Spectral distance on the whole of \(1+h^2 I\) |
|---|---|---|
| 0 | TM, \(1+h^2 I\) | to TE at most \(h^2 N^{-10^{-41}}\) |
| 1 | Both, \(1+h^2 I_0\) | |
| 2 | TE, \(1+h^2 I_0\) | to TM at most \(h^2 n^{-10^{-41}}\) |

All three are admissible with the same period, of side \(\sqrt{\lambda_{\rm mid}}/(10^{-6}h^2)\) in wavelengths. Moreover
\[
 \begin{split}
  \max_{0\le j<k\le2}\|\varepsilon_j-\varepsilon_k\|_\infty
      &\le10^7 h^2,\\
   \operatorname{supp}\widehat{\varepsilon_2-\varepsilon_1}
      &\subset\{q:\min_{\pm}|q\pm(1,1)|\le12nh\}.                \tag{J1}
 \end{split}
\]
For \(i,j\in\{1,2\}\), every point of the TE spectrum of medium \(i\) within \(\epsilon=\delta/(2+\delta)\) of 1 has distance at most \(10^{12}h^2 nh\) to the TE spectrum of medium \(j\).

For example, \(n=\lfloor N^\alpha\rfloor\), \(0<\alpha\le1/2\), gives a power saving on the coverage errors in the table. The TE distance in the second change is then \(O(\delta^{2-2\alpha/3})\). Or take \(n\) going to infinity as slowly as desired, with the two spectral distance bounds in the table still \(o(\delta^{4/3})\). As in (S4), these choices apply at all sufficiently small contrasts, with the smallest allowed \(N\) above \((10^8/\delta)^{2/3}\).

The exponent of the change in supremum norm is sharp in both steps. In fact all three pairwise differences are at least \(10^{-8}h^2\). Use the spectral point within \(10^{-9}h^2\) of 1 in the indicated polarization of medium 0 or 2 and the exclusion for the same polarization in the other medium. Apply the residual comparison from the proof of (3) of [NOTES.md](NOTES.md) at that point, as in the sharpness assertion for Theorem H. This costs at most \(2\|\varepsilon_j-\varepsilon_k\|_\infty\) in spectral distance.

### Two short arcs and a filter

Use \(K=(N-1)/2\) and the two vertex index lists
\[
        A=\{0,\ldots,n-1\},\qquad B=K+A,\qquad q_*=(1,1).
\]
Write \(D=4nh\) in this section. Take the filter \(\mathcal R\) with symbol
\[
         \sum_{s=\pm1}\prod_{j=1}^2 m_D(q_j-s),\qquad
 m_D(x)=2(1-|x|/(2D))_+-(1-|x|/D)_+ .
\]
Its two pieces have disjoint supports, each of Euclidean radius \(\le 2\sqrt2 D\) about \(s q_*\). The symbol is in \([0,1]\), equal to 1 at \(q=\pm(v_j+v_k)\) for \(j\in A,k\in B\) and zero at \(q=\pm(v_j-v_k)\), since the two vertices are within \(1.1nh\) of the respective unit coordinate vectors by rounding and their ideal angles.

For this filter the operator bounds from supremum norm to supremum norm are
\[
        \|\mathcal R\|\le18,\qquad
        \|\nabla\mathcal R\|\le100,\qquad
        \|(2+\Delta)\mathcal R\|\le300D .                        \tag{J2}
\]
Indeed, as in [clipping.md](clipping.md) §5, the one-dimensional inverse kernel of a triangle of radius \(D\) is the squared modulus of the unitary Fourier transform of the \(L^2\)-normalized indicator of \([-D/2,D/2]\). Its \(j\)-th derivative has integral of absolute value at most \(D^j\) by the product rule and Cauchy–Schwarz, since the \(k\)-th derivative of the transform has \(L^2\) norm at most \((D/2)^k\). Thus before modulation each planar piece has kernel \(L^1\) norm at most nine, and partial derivatives of order \(j\le2\) cost at most \(9(2D)^j\). Modulation by \(e^{\pm i q_*\cdot X}\) cancels the constant 2 against the Laplacian on that exponential. What remains is bounded by \(2(4\cdot9\cdot2D+2\cdot9\cdot4D^2)\le300D\). The gradient estimate follows the same way. These bounds hold on the torus by convolution with the planar kernels.

## 2. Bounded replacement for products of linear sums

Realize the phases as \(\eta_j=\sigma_j\eta_j^0\) for \(0\le j<N\), where the \(\sigma_j\) are independent uniform signs and \(\eta_j^0\) independent uniform circle phases, independent of the signs. Condition on all \(\eta_j^0\) for this section. Use the physical weights \(W=J^{-1/2}\) as in [lower.md](lower.md), and write
\[
                    \|F\|_*=\sup_{k_0}\|W\mathcal T_F W\| .
\]
Let \(\mathcal A,\mathcal B\) be disjoint lists of indices in the first semicircle, in one of two cases.

* Full case. Use \(m=N\), arbitrary disjoint lists, and filter \(\mathcal H\) equal to identity.
* Short case. Use \(m=n\), \(\mathcal A\subset A,\ \mathcal B\subset B\), and \(\mathcal H=\mathcal R\).

For fixed \(|z_j|\le1\) and \(t=.01\), put
\[
 \begin{split}
   f_j(X)&=\frac{z_j e^{i v_j\cdot X}+\overline{z_j} e^{-i v_j\cdot X}}{\sqrt{2m}},\\
   Y_{\mathcal A}&=\sum_{j\in\mathcal A}\sigma_j f_j,\qquad
   U_{\mathcal A}=\frac1t\Im\prod_{j\in\mathcal A}(1+i t\sigma_j f_j)
 \end{split}
\]
and similarly for \(\mathcal B\). Then
\[
 \|U_{\mathcal A}\|_\infty\le101,\qquad
 \mathbb E_\sigma
 \|\mathcal H(U_{\mathcal A}U_{\mathcal B}-Y_{\mathcal A}Y_{\mathcal B})\|_*
                              \le m^{-.009}.                    \tag{J3}
\]
The first bound uses \(\sum f_j^2\le2\), giving \(t^{-1} e^{t^2}\). We prove the second in detail.

### 2.1. The pair estimate and the high part

For the union \(\mathcal L=\mathcal A\cup\mathcal B\), uniformly in \(p\in\mathbb R^2\), the number of terms, including the signs, satisfying
\[
       i,j\in\mathcal L,\quad
              |d(p\pm v_i\pm v_j)|\le T,\qquad T\ge1
\]
is at most \(10^4 m\sqrt T\). In the full case this follows from (H6) of clipping.md since both signs are supplied by antipodes. In the short case, if \(T h^2\ge.01\) the bound covers the full \(16m^2\). Otherwise there are four signed arcs. If the two points lie on the same signed arc, fix their index difference. The \(O(m)\) such differences each give at most \(100\sqrt T\) choices, by (5) of lower.md applied at radius \(>1.9\), since the center \(p\) must have length at least \(1/2\) for a hit. More precisely use \(2m\) differences in each of four arcs. For points in two different signed arcs, denote the signed points by \(v,w\). They have distance \(>1\), so at least one of \(|p+v|,|p+w|\) is \(\ge1/2\). Fix that point. The other has at most \(100\sqrt T\) choices by the same cosine interval proof, now with shift radius \(r\) and one rounded vertex. Counting the two possible choices of fixed index and the twelve ordered arc pairs proves the bound.

Integration against \(T^{-2}\,dT\) from \(S\ge1\) gives, with the sum over the same signed indices,
\[
            \sum_{J(p+v+w)\ge S} J(p+v+w)^{-1}
                                      \le2\cdot10^4 m S^{-1/2}.  \tag{J4}
\]
By the two-sided row argument for (6) of lower.md, either outside part \(J\ge S\) of \(W\mathcal T_{\mathcal H(Y_{\mathcal A}Y_{\mathcal B})}W\) costs at most \(10^4 S^{-1/4}\), since coefficients before collection have modulus \(\le1/(2m)\). For the bounded replacement the cost on that part is at most \(18\cdot101^2 S^{-1/2}\).

We estimate the polynomial error first on the single lattice \(\Gamma\) with
\(W_0=W{\bf1}_{J\le R}\), \(R=m^{.04}\). Restoring both tails there costs at most \(2\cdot10^4 R^{-1/4}+4\cdot10^5 R^{-1/2}\). The full norm at any translate is at most twice the full norm at zero by \(J(p+k_0)\ge J(p)/2\) for a fundamental representative, as in raw.md §2. This will suffice for (J3).


### 2.2. Matrix norms at a fixed degree

The product error expands in two odd degrees \(a_1,a_2\ge1\) with \(d_*=a_1+a_2\ge4\). The coefficient of the product of the two elementary symmetric sums of the signed \(f_j\)'s is \(\pm t^{d_*-2}\). Within each of the two lists, use independent uniform assignment to \(a_i\) classes as in (12) of [product.md](product.md). The product of elementary sums is thus an average of products with one factor from each of the \(d_*\) classes, times at most \(e^{d_*}\). Indeed for each list the probability of a specified set of \(a_i\) indices landing in distinct classes is \(a_i!/a_i^{a_i}\). The sign families in the different classes are independent.

At fixed classes form the tensor of blocks
\[
     \mathsf A_{\mathbf j}=
       W_0\mathcal T_{\mathcal H(\prod_{\nu=1}^{d_*} f_{j_\nu})}W_0
\]
indexed by one vertex in each class. For every division of its index set into row indices \(I'\) and column indices \(K'\), the resulting block matrix \(\mathsf A_{I',K'}\) satisfies
\[
       \|\mathsf A_{I',K'}\|\le10^6\,4^{d_*} m^{-1/2},\qquad
       \|\mathsf A_{I',K'}\|_{\rm HS}\le10^{10}\,4^{d_*} m R .    \tag{J5}
\]

First omit \(\mathcal H\). Factor the block matrix as the column of blocks \(W_0\mathcal T_{\prod_{\nu\in I'} f_{j_\nu}}\) times the adjoint of the corresponding column for \(K'\). This uses reality and commutativity. Each index added to one column increases the upper bound for its norm by a factor at most \(\sqrt2\), since it acts first on the input by the multiplications \(\mathcal T_{f_j}\) with \(\sum f_j^2\le2\) in that class. One column has at least two indices. For just two indices in this column we get a squared norm bound \(2\cdot10^4/m\). Indeed each product of two \(f_j\)'s has four shifts with coefficients of modulus at most \(1/(2m)\). Use four times the sum of the squares of the four terms and sum over the choices of the two indices. The coefficient on each squared input entry is bounded by \(m^{-2}\) times (J4) at 1. This proves the first bound before applying the filter. Applying \(\mathcal R\) to every block costs at most 18 in operator norm. It is an integral against a kernel with this \(L^1\) bound of common translations of the products, which amount to the same diagonal unitary conjugation of the momentum indices in every block.

For the second bound sum the squared moduli of all entries before grouping the blocks, using the actual filter. At each allowed frequency \(q\) there are at most \(10^{18} m^2 R^2\) pairs \(p,p'\) with \(p-p'=q,\ J(p),J(p')\le R\) in \(\Gamma\). In the full case even the first annulus alone gives this bound. Tile by squares of side \(10^{-6}h^2\) at those \(p\), staying inside the annulus \(\big||p|^2-1\big|\le2Rh^2\), whose area is at most \(4\pi R h^2\). In the short case use both enlarged annuli. By (J1)'s support condition for the filter, \(\big||q|^2-2\big|\le40nh\), so \(|\det(p,p-q)|\ge1/2\) throughout their intersection by the cosine identity. The Jacobian and multiplicity from (15) of NOTES.md give area \(\le16R^2 h^4\). Dividing by the square area proves the pair bound. Each product of \(d_*\) functions before filtering has Fourier coefficient sum in absolute value at most \((2/m)^{d_*/2}\), and filtering can only decrease it. Sum the coefficient squares using this bound and at most \(m^{d_*}\) blocks. This proves (J5).

### 2.3. Summing

Apply (10) of product.md with \(p=8\) to the signs in the classes. Bound each trace \(\operatorname{tr}|\mathsf A_{I',K'}|^{16}\) by the fourteenth power of the operator norm times the squared Hilbert–Schmidt norm, by the singular values. Taking the sixteenth root, with \(2^{d_*}\) splits, the expected operator norm after the class prefactor is at most
\[
 \begin{split}
 &(4e\, 2^{1/16})^{d_*}
  (10^6\,4^{d_*}m^{-1/2})^{7/8}
  (10^{10}\,4^{d_*} m R)^{1/8}\\
 &\hspace{40mm}\le 10^{10}\,48^{d_*} m^{-.30}.
 \end{split}
\]
Here \(-7/16+1.04/8<-.30\). Sum with \(t^{d_*-2}\), using \(48t<1/2\) and at most \(d_*\) choices of \(a_1\) per \(d_*\). This bounds the mean norm with \(W_0\) by \(10^{15} m^{-.30}\). The tails and translate comparison in §2.1 give (J3), since \(\log m\ge10^{200}\). In particular, the norm estimates do not impose a lower bound on how quickly \(n\) grows in terms of \(N\).

## 3. The two changes of dielectric

Use the notation \(P=P(t),\ P_1=P(t^{\rm M})\) of switch.md, reverting to \(t\) for the angular list. To implement \(P_1-P\) use (H3) of clipping.md, with the same \(D(X)\), the four-element set \(\mathcal M\), and its \(S_l\) for \(l\in\mathcal M\). Each \(l\) is odd. Thus \(-i S_l\) is real and equals the sum \(Y\) of §2 on the full semicircle with \(m=N,\ z_j=-i\eta_j^0\exp(i l j h)\). For each such \(l\), use
\[
         B_l=\sum_j f_j^2+
                 4\mathbb E_{\rm split} U_{\mathcal A} U_{\mathcal B}
\]
where the two lists partition that semicircle by independent fair choices for each vertex. This expectation just denotes the finite average over all such choices at the **same** signs. Then
\[
 \|B_l\|_\infty\le5\cdot10^4,\qquad
         \mathbb E_\sigma\|B_l-|S_l|^2\|_*\le4 N^{-.009}.
\]
Indeed with the two linear sums \(Y_{\mathcal A},Y_{\mathcal B}\) the result of the formula is exactly \(Y^2\), by probability \(1/4\) for each ordered pair of distinct indices to occur in the product. Apply (J3) and the triangle inequality. Define
\[
                Q_1=Q_0+D(X)-.15\sum_{l\in\mathcal M} B_l .
\]

Now use the short case \(\mathcal A=A,\mathcal B=B,\ z_j=\eta_j^0\) and put
\[
 \begin{split}
       P_* &= .6\mathcal R(Y_A Y_B)
           =\frac{.3}{n}\sum_{j\in A,\ k\in B}
              \big(\eta_j\eta_k e^{i(v_j+v_k)\cdot X}
                    +\overline{\eta_j\eta_k}e^{-i(v_j+v_k)\cdot X}\big),\\
       B_* &= .6\mathcal R(U_A U_B),\qquad Q_2=Q_1+B_* .
 \end{split}                                                       \tag{J6}
\]
All these polynomials are determined by the actual phases, since \(\sigma_j f_j\) and \(f_j^2\) are. The norm and support bounds in (J1) follow from the supremum bounds just proved and (J2). Moreover
\[
   \|B_*\|_\infty+\|\nabla B_*\|_\infty\le10^6,\qquad
                     \|(2+\Delta)B_*\|_\infty\le10^7 n h .
\]
By (S9) of switch.md and the same amplitude allowance there, all three media are admissible with \(\|Q_j\|_\infty\le3\cdot10^6\sqrt N\), on an event of probability tending to one. By (S10), using \(2\epsilon\le nh\), this gives the TE distance bound stated after (J1).

On an event of probability tending to one we also have
\[
       \|Q_1-P_1\|_*\le 2 N^{-1/10000},\qquad
          \|Q_2-P_1-P_*\|_*\le 2N^{-1/10000}+n^{-.005}.            \tag{J7}
\]
Use (S9) again and Markov's inequality on the two replacement errors with thresholds \(N^{-.005}, n^{-.005}\), respectively. Together these two extra failure probabilities cost at most \(4 n^{-.004}\). The first row of the theorem follows from Theorem V′, and the second follows just as for medium 1 in switch.md §3 using (J7). In that step both spectra miss even \(1+h^2[-4\cdot10^{-7},4\cdot10^{-7}]\), so the TE distance bound gives exclusion in the third row as well. It remains to show that TM spectrum fills the window to the accuracy stated there.


## 4. One extra positive dimension

We use the TM argument of [switch.md](switch.md) §§4–5, giving details of the changes. In the vertex basis of one offset after removal of the phases, let \(V\) have the four normalized indicator columns of \(A,A+N,B,B+N\), in that order. Let \(\mathsf R\) be the four-by-four anti-identity matrix, ones on the reverse diagonal and zeros elsewhere. The shared contribution of \(P_*\) from (J6) is
\[
                       H=.3 V\mathsf R V^* .                    \tag{J8}
\]
Indeed a pair \(j\in A,k\in B\) couples \(j\) to \(k+N\) and \(k\) to \(j+N\), with the antipodal pair giving the reversals. Conversely all these shared entries are represented. Between two low physical sites there are **no nonshared entries** of \(P_*\) in the lift at \(R_N=N^{1/20},\ Z_N=10^4 R_N\). In (9) of lower.md the short index difference along the polygon for any pair of (J6) is within \(2n\) of \(N/2\), so both alternatives for a nonshared contribution are excluded.

Here is a positive subspace at the central offset zero. Write \(G=G(t)\), \(G_1=G(t^{\rm M})\), let \(\Pi\) be the positive projection of \(G\) and \(P_{\mathcal M}\) the projection on the four changed Fourier indices. Write \(a^-,b^-\) for the first minus second and third minus fourth columns of \(V\), each difference divided by \(\sqrt2\). Put
\[
             w=(a^--b^-)/\sqrt2,\qquad H w=.3 w .
\]
The identities
\[
  G_1=G-.3P_{\mathcal M},\quad G=.6\Pi-.3I,\qquad
  \|\Pi w\|\le 6/\sqrt n,\qquad \|P_{\mathcal M} V\|\le 8/\sqrt n \tag{J9}
\]
follow from the angular lists and geometric summation. In detail, the first \(n\) terms in a Fourier coefficient of a column of \(V\) sum to at most \(2/|1-e^{i m h}|\) in modulus, before the normalization \(1/\sqrt{2Nn}\), and translation preserves the modulus. For \(\cos(mh)\le0\) that bound is at most \(\sqrt2\), and at every modified index it is at most 2. Only odd \(m\) occur for \(w\), and when \(m\) is odd with \(t_m>0\), \(\cos(mh)<0\). Sum the squares over at most \(2N\) Fourier indices and use the sum of moduli of the four coefficients defining \(w\), which is two. For the last bound of (J9) use the sixteen entries on the four indices.

For \(z\in\operatorname{Ran}\Pi\), using \(H\ge-.3VV^*\),
\[
 \begin{split}
   \langle z,(G_1+H)z\rangle
   &\ge .3\big(\|(1-P_{\mathcal M})z\|^2-\|V^*z\|^2\big)
                      \ge -10 n^{-1/2}\|z\|^2,\\
     \|(G_1+H)w\|&\le 10 n^{-1/2}.
 \end{split}
\]
In the first line use \(\|V^*z\|\le\|(1-P_{\mathcal M})z\|+8n^{-1/2}\|z\|\). In the second, \(w\) belongs to the range of \(V\), and (J9) applies. On \(z+\alpha w\) we have squared norm at least \(.9(\|z\|^2+|\alpha|^2)\) by (J9). Expanding the quadratic form thus gives
\[
        \kappa I+G_1+H\ \ge\ (\kappa-100 n^{-1/2})I
       \quad\text{in form on }\operatorname{Ran}\Pi+\mathbb C w .
                                                                    \tag{J10}
\]
This subspace has dimension \(N+2\), one more than the original positive space. The lower bound is \(>.25\).

### 4.1. The crossing

Use
\[
          M=n^{.01},\quad Z_M=10^6(M+1),\quad
          Y=10^{12},\qquad \zeta=n^{-10^{-40}} .
\]
Form the TM reference matrix \(A_{\rm ref}\) of switch.md §4.2 with these parameters and offsets
\[
     \xi_\ell=h^2(s e+\ell),\quad e=(1,1)/\sqrt2,\quad 0\le s\le Y,\qquad
             \ell\in10^{-6}\mathbb Z^2,\quad|\ell|\le M .
\]
The ray avoids perpendicularity to either short arc. The size checks there hold since \(M\le N^{.01}\), \(Z_M\le n^{1/80}\), and \(M>10Y\). Recall that the reference uses \(G(t)\) on all offsets and the nonshared terms from the original \(P\), with no TE factor. Thus (V3) of rotation.md holds with \(D_*=2\cdot10^9,\ b_*=3\cdot10^{-5}\) and for each \(\omega\in I\) the positive dimension is \(N+1\) times the number of offsets.

At offset \(\ell\) concatenate the four normalized Fourier columns on \(\mathcal M\) and the four columns \(V\), all then multiplied by \(W\) as usual, to obtain \(F_\ell\). Use \(C=\operatorname{diag}(-.3 I_4,.3\mathsf R)\). Both the single maps and their concatenation across offsets have norm at most \(\sqrt2\), since their two groups before weighting are isometries. Put
\[
                    A_0=A_{\rm ref}+F_0 C F_0^* .
\]
At \(s=0\), (J10) suffices to give at least one additional positive eigenvalue of \(A_0\) compared with \(A_{\rm ref}\). As in switch.md §4.2, apply the regular plus diagonal cost \(C_+\) including \(.01705+.00205|D_{\rm ideal}|\) to all the offsets. On the central offset its entries are \(<.18\), so (J10) gives \(N+2\) positive dimensions there with this cost. All other offsets keep their original positive dimensions. This construction of \(C_+\) uses only the ideal diagonal energies and an absolute majorant for the reference nonshared terms. Subtracting the cost accounts also for the shift by \(\omega\) and the rounding. The positive dimensions are unchanged by congruence with \(W\).

At \(s=Y\) the four Fourier columns cost \(<10^{-7}\) in the norm of the update by (R7) of raw.md, valid for this ray by the same count of angles. On the four signed arcs \(|e\cdot e_j|\ge1/2\), so \(J(v_j+h^2Ye)\ge Y/2\). The other four columns therefore cost at most \(.6/Y\). Thus at \(Y\) the two matrices have equal inertia. By continuity, for each \(\omega\in I\) there is a point \(s\) of the segment where \(A_0 f=0\) for some unit \(f\). Hence
\[
         f=-A_{\rm ref}^{-1} F_0 C F_0^* f,\qquad
       \|F_0^* f\|\ge b_*/(.3\sqrt2)>6\cdot10^{-5}.             \tag{J11}
\]

### 4.2. Other offsets

Concatenate the \(F_\ell\) for \(\ell\ne0\) into \(F_*\). With probability tending to one,
\[
             \sup_{s,\omega}\|F_*^* A_{\rm ref}^{-1} F_0\|
                                                  \le\zeta^{10}. \tag{J12}
\]
To verify this use the argument for (S14) with \(U=u=\log n\) in the polynomial of rotation.md §3.4. Each unweighted column now has fourth powers of its entries summing to at most \(1/n\). Thus the \([4]\) norm of any weighted column in rotation.md §5 is \(\le n^{-1/4}\). The bound on \(A_{\rm ref}\) for this norm is unchanged since only \(G(t)\) and the original nonshared terms occur in it. All eight columns before weighting at a given offset are deterministic in the vertex gauge. The mean of each entry for the polynomial is zero by (R10) since every path ends at a different offset. In (V14) of rotation.md replace \((2N)^{-1/2}\) by \(n^{-1/2}\), using the two column bounds above in its proof. The variance for any entry of the resulting matrix polynomial between the maps is thus \(\le n^{-1+.05}\), since \(Z_M\le n^{1/80}\) and all degree and coefficient estimates there apply with \(U=u\).

There are at most \(n^{.025}\) offsets. Markov on the squared Hilbert–Schmidt norm and a mesh of step at most \(n^{-.01}\) in \(s,\omega\) show that the polynomial matrix has norm at most \(n^{-.01}\) on the mesh except on an event of probability at most
\[
             64\cdot10^{15} n^{-1+.05+.025+.04} .
\]
Here the mesh has \(\le10^{15} n^{.02}\) points. The polynomial-to-inverse error is at most \(2\zeta^{20}\) in operator norm since both outer maps have norm \(\le\sqrt2\). The Lipschitz constant for the exact matrix is \(\le10^{26}\) as in switch.md §4.3, multiplying the column bounds by \(\sqrt2\) in each map and using a unit ray. Together this proves (J12).

At any crossing (J11), \(\|F_*^* f\|\le .3\sqrt2\,\zeta^{10}\) by (J12). The simultaneous change thus gives
\[
 \left\|\left(A_{\rm ref}+\sum_\ell F_\ell C F_\ell^*\right)f\right\|
                                      \le\zeta^{10} ,             \tag{J13}
\]
using \(\|F_*\|\le\sqrt2\). This is the matrix with \(G_1+H\) on every offset.


## 5. Physical TM spectrum

Apply the return argument in [raw.md](raw.md) §6 and switch.md §5 with \(S=n^{.005}\). Here are the error bounds. For \(P_1\) alone (S11) holds, by the proof in switch.md §4.1 with just the four changes of magnitude \(.3\). In particular at low energies the nonshared changes can be omitted with error \(<N^{-1/500}\), and the comparisons of the compressed physical matrix to the original nonshared terms hold with this error. The same counting proof works with coefficient changes \(\le.6/N\). The physical weighted tail for \(P_*\) with input or output on \(J\ge S\) costs \(\le10^4 S^{-1/4}\) by (J4). Hence
\[
   \|W\mathcal T_{P_1+P_*}W{\bf1}_{\{J\ge S\}}\|
                   \le 10^9 S^{-1/8}+10^4 S^{-1/4}+N^{-1/500}
                                                                    \tag{J14}
\]
for every \(S\ge1\). On the lifted space \(G_1+H\) costs at most \(.9/\sqrt S\) with the high input. It preserves the offset, so the commutator for the offset cutoff only concerns the original nonshared terms, bounded using (R4) of raw.md. On the low energies every contribution of \(P_*\) is exactly included by (J8) and (9) of lower.md. In particular it changes no offset there. The original nonshared terms from a retained input go to labels within the cut by the argument of switch.md §5 with \(M>1000 S,\ Z_M>10 S\).

Thus cutting off the vector of (J13) at \(|\ell|\le M/2\) as in raw.md §6, retaining \(\ell=0\), and restoring the phases gives a physical \(z\) with
\[
 \begin{split}
  \|z\|&\le1,\qquad \|Wz\|\ge 4\cdot10^{-5},\\
   \|W(d-\omega+\mathcal T_{P_1+P_*})Wz\|
       &\le\zeta^{10}+10^{11}(S^{-1/8}+S/M)+10 N^{-1/500}.
 \end{split}
\]
For the norm lower bound use (J11) and the unweighted column norm \(\le\sqrt2\). Changing to \((1+h^2\omega)\mathcal T_{Q_2}\) in the last line costs at most \(2N^{-1/10000}+n^{-.005}+10^8 N^{-3/2}\) by (J7). The total is \(\le\zeta\). This works for every \(\omega\in I\) on the same successful event.

As in switch.md §5, (J14) at 1 and \(10^{96}\) gives total weighted operator norm at most \(2\cdot10^9\) and inverse norm on the high compression \(J\ge10^{96}\) at most two for the actual TM pencil. Correct the residual there, costing \(2\zeta\) in norm, and unweight. We obtain norm at least \(10^{-5}\) and unweighted residual at most \(10^{48}(1+4\cdot10^9)\zeta\) in the pencil divided by \(h^2\). By (3) of NOTES.md, applied at \(1+h^2\omega\) as in switch.md, the spectral distance is at most \(10^{70} h^2\zeta\le h^2 n^{-10^{-41}}\). This proves the last row. For positive probability at each size, use the failure bounds for medium 0 in switch.md §6 and add \(4n^{-.004}+64\cdot10^{15} n^{-1+.115}\) from (J7),(J12). They sum to less than one, as required.

## 6. Checks and limitations

**Numerical.** [packet.py](scripts/packet.py) tests the geometric sums and angular subspace, the two-arc coupling and cosine factor, the pair counts, finite sign products and splitting, tensor moments, derivative and filter bounds, and offset crossings for three polygon sizes and three spectral shifts ([output](output/packet.txt)). In these tests the number of negative eigenvalues at the start changes by one. The examples include extra edges between different offsets. The estimates on all the other offsets and the return to the physical spectra are analytic. No crossing is inferred from sampling.

**Scope.** This uses the independent circle phases for (J12). For prescribed phases, the different correction in Theorem H suffices to obtain the common gap. The construction here permits the size of the Fourier patches to be \(O(h)\) times any diverging factor, and gives no claim of such coverage with an exact single pair of frequencies. The distance bounds permit smaller spectral holes in the stated window. The two right-angle constructions have different symmetries. In Theorem S the changes depend only on the lag in the vertex gauge. In Theorem J two chosen arcs suffice.

