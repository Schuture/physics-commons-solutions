# Changing the angular mesh and correcting the tests

**Proved.** This part establishes (5) and (6) of [sharp.md](sharp.md) and the transfer estimates used in [interaction.md](interaction.md) for (7). Notation is from [sharp.md](sharp.md). We use \(D_x=-\mathrm i\nabla\), reserving \(D\) for a dyadic scale here. Subscripts \(m,n\) on a direction will usually correspond to the fine and the \(w\)-mesh respectively. For a periodic scalar or vector function write \(\|f\|_2\) for the cell root mean square. For functions indexed by \(n\) write
\[
          [f]_2^2=w\sum_n\|f_n\|_2^2,\qquad
          [f]_1=w\sum_n\langle |f_n|\rangle ,
\]
where brackets \(\langle\ \rangle\) alone denote the cell mean. For the fine directions the factor would be \(\sigma\).

## 1. Kernel and phase bounds (proved)

We will also use cutoffs \(C_n\) in place of \(P_n^w\), with support \(|p-n|\le Cw\), satisfying the same derivative estimates with \(w\) as scale, possibly followed by translation by at most \(Z/w,\ Z\ge1\). Constants in the estimates are then allowed polynomial growth in \(1+Z\). The kernel \(k_n(z)\) is bounded by \(C_k(1+Z)^k w^2(1+w|z|)^{-k}\), with any fixed \(k\), by (U3) in [universal.md](universal.md). We use cutoffs with uniformly bounded suprema. Synthesis by these cutoffs has bounded norm by the overlap of their supports.

Here are useful consequences of the kernel proof of (U5)–(U6). A cutoff of width \(d\) composed on the right with a direction projection \(\Pi_{n,R}^w\), \(R<U\), has kernel of squared row \(L^2\) norm at most \(C d\,sR\) pointwise in the output position. This allows a multiplication of modulus at most 1 and translations anywhere between the two operators. Indeed use a smooth majorant of the projection with squared \(L^2\) norm \(O(sR)\) and factor off a contraction on the right. The line kernel argument of (U5) gives the pointwise bound, since all phase factors have modulus at most 1. The last contraction acts on the input variable of the row. A slightly more general form we use is
\[
       K(x,y)=k(x-y) b(x,x-y),\qquad
       \|b(\cdot,z)\|_2\le c(1+d|z|)^j .
\]
With the same kernel decay of width \(d\), using sufficiently many powers, we have
\[
                 \|K\Pi_{n,R}^w\|_{2,\tau}^2\lesssim d\,sR\,c^2 .
                                                               \tag{G1}
\]
This follows by the identical line convolution estimate, taking the mean square in the base point as in (U6). In fact one may use for the constant \(c\) the weighted root mean square in \(z\) against \(d^2(1+d|z|)^{-k}dz\) of \(\|b(\cdot,z)\|_2\), with fixed \(k\) and enough extra kernel decay. To see this apply Cauchy–Schwarz in the parallel integration in that proof with weight \(d(1+d|z|)^{-2}\), then integrate the perpendicular component. The bounds hold also with a fixed translation of the base point, translation before the projection, or additional bounded phases. We use this observation when summing the squares over directions. By taking adjoints one can place the spectral restriction on the left.

We need a pointwise sum estimate over the fine directions. For scalar functions \(f,b\),
\[
 \begin{split}
 \sum_m|P_m f(x)|^2
      &\lesssim\int K_\sigma(z)|f(x-z)|^2\,dz,\\
 \sum_m|[P_m,b]f(x)|^2
      &\lesssim\int K_\sigma(z)|b(x-z)-b(x)|^2|f(x-z)|^2\,dz,
 \qquad K_\sigma(z)=\sigma^2(1+\sigma^2|z|^2)^{-5}.
 \end{split}                                                     \tag{G2}
\]
For fixed \(x\), these are the same inequality for the linear functionals with kernels \(k_m(z)/\sqrt{K_\sigma(z)}\), the \(k_m\) here being the kernels of \(P_m\). After changing variable to \(\sigma z\), these kernels with the square-root Jacobian are uniformly rapidly decreasing smooth functions modulated at \(m/\sigma\). This follows by Fourier inversion of the translated and rescaled smooth cutoffs. The Gram matrix entries are \(O((1+|m-m'|/\sigma)^{-4})\) by integrating by parts. The centers are separated at scale \(\sigma\), so the absolute row and column sums are bounded, by counting separated points in disks. Cauchy–Schwarz bounds the matrix norm, which is the squared norm of the map to the list of functionals. This proves (G2).

Write \(\phi_v^d(t,x)\) for the transport phase of (U4) at unit direction \(v\) for \(B_d\). For either choice of integration interval in (U4), the phase estimates below also hold for its exponential when applied to gradients and differences. Put \(t_*=|t|\). We record
\[
 \begin{split}
 w\sum_n\|\nabla\phi_n^\sigma(t)\|_2^2
       &\lesssim\delta^2(\sigma t_*+w\sigma^2 t_*^2),\\
 w\sum_n\|\phi_n^w(t)-\phi_n^\sigma(t)\|_2^2
       &\lesssim\delta^2(t_*/\sigma+w t_*^2),\\
 w\sum_n \left\|\sup_{|v-n|\le a}
             |\phi_v^\sigma(t)-\phi_n^\sigma(t)|\right\|_2^2
       &\lesssim a^2\delta^2\sigma t_*^3\qquad(w\le a\le2).
 \end{split}                                                     \tag{G3}
\]
The first is (U8) on the coarser mesh. The second uses its proof without differentiation and the absence of frequencies of length \(<\sigma\) in \(B_w-B\). In detail the per-frequency squared multiplier summed on this mesh times \(w\) is \(O(t_*/|q|+w t_*^2)\), from the bound \(\min(t_*,1/|n\cdot q|)\). The last line uses Cauchy–Schwarz on an arc of length \(O(a)\) and the continuous angular derivative estimate in (U8). The overlap of these arcs is \(O(a/w)\). The same estimates with \(m,\sigma\) in the mesh sum are valid. For \(a>2\) use the whole circle.

## 2. Change of mesh, estimate (5) (proved)

For a pair with \(P_m C_n\ne0\) we have \(|m-n|\lesssim w\). There are \(O(W)\) choices of \(m\) per \(n\) and \(O(1)\) choices of \(n\) per \(m\). For this section use \(C_n=P_n^w\). The product has kernel estimates as in (U3) with width \(\sigma\). We show (5) for either direction of the map. Call the low input label \(i\), the high output label \(j\), and write \(A_i,A_j\) here with the corresponding mesh convention. Let \(F\) be the product of the two momentum cutoffs. At \(V=0\) the spectral difference of the two free operators on this product is bounded by \(C_0 w^2\), since it is \(2(m-n)\cdot p\) up to sign, and \(p\) is within \(4\sigma\) of \(m\).

Choose a Schwartz time weight \(v\) with transform identically one near zero, supported on \((-1/2,1/2)\), as in (U16). Average \(e^{itA_j} F e^{-itA_i}\) with weight \(sL v(sLt)\). For \(L>C\max(K,W^2)\) the free average equals \(F\) by the free difference estimate. The actual average between the two indicated spectral bands vanishes by their separation. This follows on each fiber from the spectral representations, as for (U16). Thus we may use the free minus actual average there.

By (U4) the difference at a fixed time, after the exterior translations and constant phases have been factored out, replaces the kernel \(k(z)\) of \(F\) by that kernel times \(1-\beta_j(x)\overline{\beta_i(x-z)}\), with the appropriate real arguments from (U4). Use (G1) on the input side. The squared mean error of the phases, summed over contributing pairs with factor \(\sigma\) and averaged in \(z\) with the weight of (G1), is at most
\[
 C\delta^2\left(t_*/\sigma+w t_*^2+w^2\sigma t_*^3\right).
                                                               \tag{G4}
\]
Indeed shift the fine phase first, using its gradient at cost \(O(1/\sigma)\), and compare at the same point. Use the second and third lines of (G3) with \(a=Cw\) and the pair counts. The same estimate applies if the fine phase is evaluated at \(x-z\) instead of \(x\), by translation. At time \(t=t'/(sL)\) this is at most \(C\epsilon^2(1+|t'|)^3/L\) by \(L\ge W^2\). The squared Hilbert–Schmidt estimate costs a further \(sK\) by (G1). Integrating the norms against the absolute time weight proves (5).

## 3. Construction of the tests (proved)

Fix \(H\le R<U\), and retain \(w,W\) of [sharp.md](sharp.md). In the following definitions the frequency cutoff variables are physical Fourier vectors \(q\) in the reciprocal lattice, and \(n\) is on the \(w\)-mesh. Smooth cutoffs are fixed once for all. Split
\[
            V=B_w+\sum_Q C_Q +V_{\rm long}.
\]
Use a smooth radial cutoff \(\chi_1(q)\) equal to 1 on radius .9, zero at radius 1 and beyond. \(V_{\rm long}=(1-\chi_1(D_x))V\) has norm \(O(\delta)\) on \(L^\infty\) in the sense \(\|V_{\rm long}\|_\infty\lesssim\delta\), by integrable convolution. Split \((\chi_1(D_x)-\chi(D_x/w))V\) into dyadic annuli \(|q|\asymp\sigma Q\) using \(\rho(|q|/(\sigma Q))\) for a smooth nonnegative dyadic partition supported on \((1/2,2)\). Such a partition is obtained by taking differences of nested cutoffs. Thus \(Q\gtrsim W\) in this sum. Let \(\zeta\) be smooth even, 1 on \([-1,1]\) and 0 off \((-2,2)\), with \(0\le\zeta\le1\). Define the retained parts by Fourier multipliers
\[
  B_{r,n}=\zeta(n\cdot D_x/(sR)) B_w,\qquad
  C_{r,n}=\sum_Q\zeta(n\cdot D_x/(s\max(R,Q^2))) C_Q .
                                                               \tag{G5}
\]
Here the subscript \(r\) means retained. There are real periodic trigonometric polynomials \(\psi_n^0,\psi_n^1\) of zero mean solving
\[
 \begin{split}
       2n\cdot\nabla\psi_n^0&=-(B_w-B_{r,n}),\\
       2n\cdot\nabla\psi_n^1&=-\left(\sum_Q C_Q-C_{r,n}\right).
 \end{split}
\]
Divide the Fourier coefficients on the right by \(2\mathrm i n\cdot q\) on their support and take zero elsewhere. Write \(\psi_n=\psi_n^0+\psi_n^1,\ F_n=\nabla\psi_n\).

Decompose the phases and gradients into dyadic layers \(D\ge R\) by the smooth partition \(\rho(|n\cdot q|/(sD))\). They are supported where
\[
            |n\cdot q|\asymp sD,\qquad |q|\lesssim\sigma\sqrt D,
                       \qquad D\lesssim 1/s.
\]
For the first phase this uses \(W\le\sqrt R\), and for the second it follows from (G5). There are only finitely many nonempty layers at a fixed \(\sigma\). We have
\[
 \begin{split}
     [F_D]_2^2&\lesssim\epsilon^2\sigma^2 D^{-1/2},\\
     [\nabla\psi_D^0]_2^2&\lesssim\epsilon^2\sigma^2 W/D,\qquad
     [\psi_D^1]_2^2\lesssim\epsilon^2/(WD),\\
     w\sum_{n,q}|q|\,|\widehat{\psi_n}(q)|^2
                         &\lesssim\epsilon^2\sigma/R .
 \end{split}                                                     \tag{G6}
\]
Indeed for a fixed nonzero \(q\) the count of directions selected by a layer times \(w\) is \(O(\min(1,sD/|q|)+w)\), by counting arcs around the perpendiculars (or the full circle for a ratio bounded below). The \(w\) term is absorbed by \(sD/|q|\) since \(W\le\sqrt D\). The coefficients before division are bounded by \(C|\widehat V(q)|\). For a gradient the resulting squared estimate per coefficient, without its squared modulus, is \(O(|q|/(sD))\), and for the phase alone \(O(1/(sD |q|))\). Use \(|q|\lesssim w\) for the first phase, \(|q|\ge w\) for the second, and sum with Parseval and \(\delta^2=\epsilon^2\sigma^3\). The last estimate uses the bounded overlap and the sum of \(1/D\).

### 3.1 A spatial cutoff

We suppress \(n\) on functions. For each layer form a local average \(b_D\) of \(|F_D|^2\) by convolution with a positive kernel of integral one, at frequency scales \(sD,\sigma\sqrt D\) along \(n,n^\perp\) respectively. Concretely, use the normalized density proportional to
\[
        (1+(sD\,x_\parallel)^2+\sigma^2D x_\perp^2)^{-10}.
\]
Let \(a_D\) be a smooth function of \(b_D/(\sigma^2D)\) between 0 and 1, equal to 1 through 1 and 0 at 2 and above. Put \(a=\prod_D a_D\), and let \(E_D=\{b_D\ge\sigma^2D\}\). These functions and sets depend on \(n\). We have
\[
 \begin{split}
    [\mathbf1_{E_D}]_1 &\lesssim\epsilon^2 D^{-3/2},\\
    |1-a_D|&\le\mathbf1_{E_D},\\
    |\partial_\parallel^i\partial_\perp^j a_D|
      &\lesssim_{i,j} (sD)^i(\sigma\sqrt D)^j\mathbf1_{E_D}
                                                    \quad(i+j>0),\\
    |\partial_\parallel^i\partial_\perp^j F_D|
      &\lesssim_{i,j} (sD)^i(\sigma\sqrt D)^j\sigma\sqrt D
                            \quad\text{on } b_D\le2\sigma^2D .
 \end{split}                                                     \tag{G7}
\]
The first follows by (G6) since averaging preserves integrals. All derivatives of the averaging density are bounded by constants times that density after scaling, which gives the cutoff derivative estimates by the chain rule. To prove the last line reproduce \(F_D\) with a smooth Fourier cutoff on an enlarged rectangle of the indicated scales. The kernel with derivatives, after extracting the scale factors, is bounded in absolute value by a constant times the averaging kernel by integration by parts. Cauchy–Schwarz gives the claim. One may use \(\sigma\sqrt D\) in place of \(sD\) for an upper bound up to absolute constants since \(D\lesssim1/s\).

Define
\[
        u_n=a_n e^{\mathrm i\psi_n},\qquad u_n^0=e^{\mathrm i\psi_n^0},
             \qquad T'_n=M_{u_n} P_n^w M_{\overline{u_n^0}} .
                                                               \tag{G8}
\]
Here \(a_n\) denotes the entire product at direction \(n\). We write \(T'\) for synthesis with these components. In §§4–5 we allow a general cutoff \(C_n\) as at the beginning in place of \(P_n^w\), and the unmodified synthesis is then with \(C_n\). Its components are denoted just by \(C_n\) there, with no relation to \(C_Q\). All estimates in those sections have at most polynomial dependence on the translation parameter \(1+Z\).

Consequences of (G6)–(G7) are
\[
 \begin{split}
 [1-a]_2&\lesssim\epsilon R^{-3/4},\qquad
 [\nabla a]_2+[\nabla u]_2\lesssim\epsilon \sigma R^{-1/4},\\
 [u-u^0]_2&\lesssim\epsilon/\sqrt{WR},\qquad
 [\nabla u^0]_2\lesssim\epsilon\sigma\sqrt{W/R},\\
              w\sum_{n,q} |q|\,|\widehat u_n(q)|^2
                      &\lesssim\epsilon^2\sigma/R .
 \end{split}                                                     \tag{G9}
\]
For instance apply the triangle inequality to derivatives of \(a\) and sum the geometric series, and use \(|e^{it}-1|\le|t|\). For the last inequality the corresponding quadratic expression for \(a\) is at most \([1-a]_2[\nabla a]_2\) by Parseval. For \(e^{\mathrm i\psi}\) use the identity
\[
 \int_{\mathbb R^2}\frac{\|f(\cdot+z)-f\|_2^2}{|z|^3}\,dz
                   = c\sum_q |q|\,|\widehat f(q)|^2,\quad 0<c<\infty .
\]
It follows by Parseval, rotation and scaling, since the integral for one unit frequency converges at zero and infinity. The difference of exponentials is bounded by the phase difference. Use (G6) and the product difference inequality.


## 4. Deformation of the cutoff and angular localization (proved)

Set \(X_n=T'_n-C_n\) with \(T'_n=M_{u_n} C_n M_{\overline{u_n^0}}\), and write \(X\) for synthesis. Its kernel is
\[
         k_n(z)D_n(x,z),\qquad
         D_n(x,z)=u_n(x)\overline{u_n^0(x-z)}-1 ,
 \quad [D(\cdot,z)]_2\lesssim
             \frac{\epsilon}{\sqrt{WR}}(1+w|z|),                \tag{G10}
\]
by (G9). The symbol \(D_n(x,z)\) here is a kernel factor, not a dyadic index. For \(1\le L<U\) we claim
\[
 \begin{split}
   \|X\Pi_R^w\|_{2,\tau}/\sqrt s&\lesssim\epsilon/\sqrt W,\\
   \|\Pi_L T^* X\|_{2,\tau}/\sqrt s
                           &\lesssim\epsilon\sqrt{L/(WR)} .
 \end{split}                                                     \tag{G11}
\]
The first follows from (G1) and (G10), summing \(\|X_n\Pi_{n,R}^w\|_{2,\tau}^2\). For the second, retain first just \(m\)'s with \(|m-n|\le Cw\). Write the operator in a block as
\[
        \int k_n(z)\Pi_{m,L}P_m M_{D_n(\cdot,z)}
                                                \mathcal S_{-z}\,dz .
\]
By (U5), the squared norm of the integrand without \(k_n(z)\) is at most \(C\sigma sL\|D_n(\cdot,z)\|_2^2\). Use \(O(W)\) choices of \(m\) per \(n\), then sum and integrate with the common kernel bound. This gives the desired estimate.

For \(|m-n|\asymp d\sigma\) with \(d\) dyadic and \(d>CW\) for a sufficiently large constant, \(P_m C_n=0\) and only frequencies of \(u_n\) of length \(\ge c d\sigma\) can contribute to \(P_m M_{u_n} C_n\). Write \(u_{n,d}\) for that Fourier tail. With \(O(d)\) choices of \(m\) per \(n\), (U5) on the left gives an upper bound on the squared norm, summed over these \(m,n,d\), of
\[
       C sL \frac{\sigma}{w}\sum_d d [u_d]_2^2
           \lesssim sL \frac{\sigma}{w}\,
                 w\sum_{n,q} \frac{|q|}{\sigma}|\widehat u_n(q)|^2
           \lesssim sL \frac{\epsilon^2}{WR}.
\]
Different ranges of \(d\) here count disjoint matrix blocks, so the squared norms add. This proves (G11).

To get (6) of [sharp.md](sharp.md), in the first line for \(L\le R\) use the second of (G11) and for \(R<L<U\) the first. Thus the size per \(L\) is bounded by
\[
 C\epsilon (H/R)^{\theta_c} \frac{R^\lambda}{\sqrt W}
 \begin{cases}
   (L/R)^\eta,&L\le R,\\
   (R/L)^\theta,&L>R .
 \end{cases}
\]
For \(L=U\) use the first bound and \(U^{-1/2}\le U^{-\theta}\). Since \(W=H^\alpha\) and \(\lambda<\alpha/2\), these bounds satisfy (4) there. The second line of (6) follows immediately from (G11).

Here is also an estimate for \(T'\) reaching far from its input direction. We use \(\|\cdot\|_{\rm hs}=\|\cdot\|_{2,\tau}/\sqrt s\). For \(d>CW\),
\[
 \begin{split}
   \sum_n\|\mathbf1_{\{|D_x-n|\ge d\sigma\}} T'_n\Pi_{n,R}^w\|_{\rm hs}^2
          &\lesssim\epsilon^2 R/d^2,\\
   \sum_{m,n:\ |m-n|\ge d\sigma}
                 \|P_m T'_n \Pi_{n,R}^w\|_{\rm hs}^2
          &\lesssim\epsilon^2 R/d^2 .
 \end{split}                                                     \tag{G12}
\]
For the first again keep only \(u_{n,d}\) in \(u_n\). By (U5) with the inner phase allowed, the sum is at most \(C R [u_d]_2^2\), bounded as claimed by \([\nabla u]_2\) in (G9). The second follows from the first at \(d/2\) by the support and sum of squares of the \(P_m\). The estimates are unchanged for \(X_n\) in place of \(T'_n\). No condition on actual output energies is needed here.

## 5. Changing energies of corrected tests (proved)

The following two estimates control the intermediate projections in [interaction.md](interaction.md). In the second estimate use the convention on sizes in [sharp.md](sharp.md) §1.
\[
 \begin{array}{ll}
 \|\Pi_L T^* T'\Pi_R^w\|_{\rm hs}\lesssim\epsilon\sqrt{R/L}
       & (C R<L<U),\\
 \Pi_U T^* T'\Pi_R^w\text{ has size }O(\sqrt{R/U}) .
 \end{array}                                                     \tag{G13}
\]
For the first and for the directional part of the second when \(U>CR\), the unmodified part follows by the proof of (5), with a general \(C_n\). That proof also covers the high projection \(|A_m|\ge sU\) because the output spectral variable was used only for a lower bound on its modulus. For \(U\le CR\), the estimate of size \(O(1)\) for the whole follows from the unmodified operator norm and (G11).

### 5.1 Directional output

It remains to bound the part from \(X\) on directional components. For \(L>CR,\ L\le U\) use the time difference
\[
   (e^{itA_m} P_m X_n-P_m X_n e^{it A_n^w})\Pi_{n,R}^w,\qquad
                              0\le t\le1/(sL).                  \tag{G14}
\]
We will bound the summed squared \(\|\cdot\|_{\rm hs}\) norm by \(C\epsilon^2 R/L\). This suffices because the average over these times of \(|e^{itx}-e^{ity}|^2\) is bounded below by an absolute positive constant for \(|x-y|\ge sL/2\), as follows by integrating the cosine. Apply the spectral representations on both sides to the Hilbert–Schmidt kernels and integrate, as in (U16). All the kernels in this use have finite integrated squared norm by (G11) and the cutoffs.

For \(|m-n|>\sigma\sqrt L\) use (G12) on both terms directly, taking \(C\) in \(L>CR\) large enough for this purpose. Right multiplication by the unitary there preserves the low input band. For the closer pairs write (G14) as
\[
 \big(e^{itA_m}P_m-P_m e^{itA_n^\sigma}\big) X_n\Pi_{n,R}^w
       +P_m\big(e^{it A_n^\sigma} X_n-X_n e^{it A_n^w}\big)\Pi_{n,R}^w .
                                                               \tag{G15}
\]
We spell out the estimates to avoid a loss from counting \(m\)'s within \(\sigma\sqrt L\).

Write \(S_v=\mathcal S_{2tv}\) and \(b_v=e^{\mathrm i\phi_v^\sigma(t)}\), which here also denotes multiplication. Up to the scalar phase, the first parenthesis is
\[
     b_m(S_m-S_n)P_m+(b_m-b_n) S_nP_m+[b_n,P_m]S_n .
\]
For \(|m-n|\le C_1 w\), the free translation difference on \(P_m\) is bounded in modulus by \(C W^2/L\) times the modulus of \(P_m\), by the free difference estimate in §2. The summed squared norm for this term is at most \(C\epsilon^2 W^3/L^2\) by (G11) and \(\sum P_m^2\le I\). For dyadic distances \(d\sigma>C_1w\) use instead \(C d^2/L\) for that multiplier ratio and (G12). The resulting bound sums to at most
\[
           C\epsilon^2\sum_{d\lesssim\sqrt L} (d^2/L)^2 R/d^2
                            \lesssim \epsilon^2 R/L .
\]
The near estimate is sufficient too as \(W^3\le R^2\).

For the other two terms, apply (G2) in the output variable of the kernel of \(X_n\Pi_{n,R}^w\), allowing the common shift \(S_n\). Its squared row norm is bounded by \(C w sR\) by §1. In the second term take the pointwise supremum of \(|b_m-b_n|\) over the closer pairs **before** applying (G2). In the third term keep the phase difference inside the integral of (G2). By (G3) the summed squared \(\|\cdot\|_{\rm hs}\) norm of these two terms is bounded by
\[
    C R\delta^2\left( \sigma^3 L t^3+t/\sigma+w t^2\right)
                                     \lesssim\epsilon^2 R/L .
\]
Here \(a=\sigma\sqrt L\) in (G3), and the commutator uses the second moment \(O(\sigma^{-2})\) of \(K_\sigma\). This argument uses the row bound uniformly at the translated base points.

For the second term of (G15), sum over \(m\) by \(\sum P_m^2\le I\). Up to the common translation and scalar, the kernel factor multiplying \(k_n(z)\) in the parentheses is
\[
   b_n(x) D_n(x+2tn,z)
           -D_n(x,z)\exp(\mathrm i\phi_n^w(t,x-z)).
\]
Since \(|D_n|\le2\), the contribution due to the difference of the two transport phases is bounded in squared mean by
\(C\epsilon^2(1+w|z|)^2/L\) by (G3), shifting the fine phase first. We have also
\[
    [D_n(\cdot+2tn,z)-D_n(\cdot,z)]_2
                   \lesssim \epsilon (1+w|z|)/\sqrt L .          \tag{G16}
\]
Here and in expressions with \(n\) inside a bracket, the bracket includes the sum over \(n\). To prove this write the exponent in \(D_n+1\) as
\(\psi_n^1(x)+\psi_n^0(x)-\psi_n^0(x-z)\).
The time displacement of the layer at \(D\) has Fourier multiplier bounded by \(C\min(1,D/L)\). Use the middle line of (G6), costing at most
\[
   C\epsilon(1+w|z|)\sum_{D\ge R}(WD)^{-1/2}\min(1,D/L)
              \lesssim\epsilon(1+w|z|)/\sqrt L.
\]
For the product \(a\), change one factor at a time, always with the other factors bounded by 1. The mean square norm of the change at \(D\) is at most \(C\epsilon D^{-3/4}\min(1,D/L)\) by (G7) and integration of the parallel derivative. These sum to \(O(\epsilon L^{-3/4})\). This proves (G16). Now (G1) gives the required \(C\epsilon^2 R/L\) after summation. This completes the directional argument.

### 5.2 Far component

For \(U>CR\) use the same time separation with output \(|D_x|^2-1\) on the support of \(P_0\), at \(0\le t\le1/\sigma\), since that output has modulus \(\ge\sigma\). Compare \(e^{it(|D_x|^2-1)}T'_n\) first with \(e^{it(2n\cdot D_x-2)}T'_n\). The difference multiplier is bounded by
\(\min(2,t|p-n|^2)\).
On \(|p-n|\le C_1w\) this costs \(O(\sigma W^2)\). We have
\(\sum_n\|T'_n\Pi_{n,R}^w\|_{\rm hs}^2\lesssim R\)
by (G1). Outside this range (G12) gives a total squared estimate
\[
   C\epsilon^2 R\sum_{d>C_1 W}\min(1,\sigma d^2)^2/d^2
                       \lesssim\epsilon^2 R\sigma .
\]
The near bound is at most \(C R\sigma\) as well since \(\sigma W^4\le1\) eventually. Next compare with \(T'_n e^{itA_n^w}\). Use the last kernel calculation of §5.1 with \(D_n+1\) in place of \(D_n\), the fine phase replaced by zero, and \(L=1/\sigma\). The phase on the right is bounded by \(C\delta/\sigma\), and (G16) is unchanged by adding 1. This gives \(O(\epsilon^2 R\sigma)\) for the squared estimate. Thus the high component satisfies (G13).

**Restriction to groups of directions.** In uses of (G11)–(G13) we may put the inputs \(n\) into disjoint groups and take a separate copy of the output space for each group, restricting each output to a subset of directions or, for component 0, a momentum set. The squared estimates still add since the input labels are disjoint. For the unmodified operator norm estimate use the direct sum bound. These observations also allow bounded scalar coefficients on the inputs \(n\).

**Numerical checks.** The kernel sums, time separation, dyadic phase scalings, difference of phases, and powers in the changes of weight are sampled in [sharp.py](scripts/sharp.py), with [output](output/sharp.txt).

