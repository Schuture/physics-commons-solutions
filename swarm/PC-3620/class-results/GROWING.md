# A growing number of arbitrarily placed Fourier modes

**Theorem 35 (proved).** In the two 3D equations of [NOTES.md](NOTES.md), \(0<\delta\le1/2\), let \(M\ge2\) count the nonconstant modes of the normalized profile, counting both signs. Suppose this number is finite. Put \(A=\sum_{q\ne0}|v_q|,\ b=\delta A\). Then
\[
 \begin{split}
 w_{\rm sc}&\le 10^{25} b^3 M\log^4(100M),\\
 w_{\rm M}&\le 10^{200} b^{5/2}\log^{20}(100/\sqrt b)
                                  \qquad\text{if }M^2 b\le1 .
 \end{split}                                                       \tag{G40}
\]
In particular with \(Y=\log(2/\delta)\),
\[
   M\le\delta^{-2/5}\quad\Longrightarrow\quad
   w_{\rm sc}\le 10^{30}\delta^2 Y^4,\qquad
   w_{\rm M}\le 10^{220}\delta^2 Y^{20}.                            \tag{G41}
\]
There is no constraint on the distribution of lengths or directions, including slow modes. Indeed \(A\le\sqrt M\), so under this hypothesis \(M^2b\le1,\ b\le\delta^{4/5}\). For \(Y\ge20\) the Maxwell expression is increasing in \(b\) up to this upper bound, by differentiation. For smaller \(Y\) use \(w\le4\delta\). These comparisons and \(\log(100\delta^{-2/5})\le4Y\) give (G41). A constant medium is covered separately by Theorem 1.

**Idea.** One may have to avoid \(M^2\) resonant circles to take a second step in the scalar exponential. Using just the smallest allowed denominator at that step would cost \(M^2\). We show that the cost is \(M\) up to logs. The dot product of the two first-order gradients controls a degeneracy when the *sum* of the two transfers has a tangent resonance. For Maxwell a different issue arises when that sum is very small. We exploit the mass of clusters in frequency space to integrate by parts along the propagation direction in a matrix transport equation. All the arguments below through §5 are **proved**.

## 1. Selecting the direction

Use \(f=(V-v_0)/A,\ a_q=|f_q|\) with \(f_q\) its Fourier coefficients, so \(\sum a_q=1\). Only nonconstant occupied indices occur in sums over \(q,q'\). Write \(\mu=1+\delta v_0,\ r=\sqrt\mu\in[1/\sqrt2,\sqrt{3/2}],\ k=rn\), with unit vector \(n\). For nonzero vectors write
\[
  \widehat q=q/|q|,\quad d_q=|q|+2k\cdot\widehat q,\quad
                       \Delta_q=|q|d_q,\qquad \Delta_0=0.
\]
Take a real \(R\ge M\) and set
\[
   L=\log(100R),\qquad \epsilon=.01/R,\quad \eta=.01/R^2,\qquad
                       d=10^{-6}/R^2 .
\]
The angular measure \(\sigma\) is uniform probability on the unit sphere. For any fixed nonzero vector \(s\), \(\Pr(|d_s|<t)\le t\), as in (6) of NOTES.md. Integrating the tail shows that the mean of \(\min(J,|d_s|^{-1})\) is at most \(1+\log J\) for \(J\ge1\), hence at most \(2L\) for \(J\le1/\eta\).

Use absolute sums of coefficient lengths, denoted by \(\|\cdot\|_{\mathcal A}\), with the Euclidean norm for tensors (Hilbert–Schmidt for matrices). Products and contractions below obey the product bound by Cauchy–Schwarz on the contracted indices and the triangle inequality on convolution. Projections on either side of a matrix have norm at most one as operations on matrices.

We first restrict to a set \(G\) of directions. Impose
\[
 \begin{split}
 |d_q|\ge\epsilon,\qquad |d_s|\ge\eta
             &\quad (s=q+q'\ne0),\\
 H_1(n)&=\sum_q a_q/|d_q|\le20L.
 \end{split}                                                        \tag{G42}
\]
The first two exclusions cost .01 each, and the third costs at most .1 after clipping the reciprocal at \(1/\epsilon\) for taking expectations. For a further restriction, partition frequency space into half-open cubes of side \(d\). For each cube \(c\) let \(B_c\) be the sum of \(a_{q'}\) for which \(-q'\) belongs to \(c\) or one of its 26 neighbors. Then \(\sum_c B_c\le27\). From each cube containing occupied \(q\) of length at least \(1/R\), select one such representative \(q_c\), and require \(|d_{q_c}|\ge B_c/10^4\). The additional cost is at most .0027. In particular \(\sigma(G)>.87\).

For every occupied \(q\) in cube \(c\), on \(G\)
\[
                    |q|/|d_q|\le10^5/B_c .                          \tag{G43}
\]
Indeed \(B_c>0\) by reality. For \(|q|<1/R\) use (G42). For \(|q|\ge1/R\), the difference of the two \(d\)'s in the same cube is at most \(\sqrt3 d(1+4r R)\le 11\cdot10^{-6}/R\), using the triangle inequality on unit directions. This is smaller than \(\epsilon\). Thus \(|d_q|\ge B_c/(2\cdot10^4)\), by also using (G42). Now use \(|q|\le |d_q|+2r\).

Define a real-linear operation \(T\) on scalar coefficients supported on single modes and pair sums by
\[
       (Ta)_s=\widehat s\, a_s/d_s\quad(s\ne0),\qquad
                            (Ta)_0=n\operatorname{Re}a_0/(2r).
\]
Use bilinear dot products and put
\[
        g_1=Tf,\qquad g_2=-T(g_1\cdot g_1),\qquad
        N=\mu^{-1} f[(D+k)g_1^{\mathsf T}],\qquad P=I-nn^{\mathsf T}.
\]
Here \(D=-i\nabla\) and the brackets denote a matrix of functions, with differentiation applied just to \(g_1\). We will use a direction in \(G\) such that
\[
\begin{split}
 \|g_1\|_{\mathcal A}&\le20L,\quad
 \|Dg_1\|_{\mathcal A}\le100L,\qquad
 \|g_2\|_{\mathcal A}\le10^{10}R L^3,\quad
 \|Dg_2\|_{\mathcal A}\le10^{11}R L^3,\\
 \|N\|_{\mathcal A}&\le10^3 L,\qquad
 \sum_{s\ne0}\|N_s\|/|d_s|\le10^7 R L,\qquad
 \sum_{0<|s|\le d}\|P N_s P\|/|d_s|\le10^8 L .
\end{split}                                                        \tag{G44}
\]
Here and subsequently a sum over \(s\) is over distinct transfers.

The first two estimates follow from (G42) and \(|q|/|d_q|\le1+2r/|d_q|\). This also gives the first bound for \(N\). For the second bound on \(N\), each summand of \(N_s\), \(s=q+q'\), has norm at most
\[
   \frac{a_q a_{q'}(|q|+r)}{\mu|d_q|}\le10^3 R a_q a_{q'}.
\]
Integration over \(G\) of the full sum with the additional \(1/|d_s|\) thus costs at most \(2\cdot10^3 R L\). For \(P N_s P\), projection kills \(k\), leaving a bound \(2a_q a_{q'}|q|/|d_q|\) instead. If \(|q+q'|\le d\), the index \(q'\) occurs in \(B_c\) for the cube \(c=c(q)\) of \(q\). Use (G43) and
\[
                  \sum_{|q+q'|\le d}\frac{a_q a_{q'}}{B_{c(q)}}\le1 .
\]
Thus the integral over \(G\) of the last sum in (G44) costs at most \(4\cdot10^5 L\). These two restrictions cost probability less than .005 altogether.

## 2. The dot product at the second step

For \(s=q+q'\ne0\), write \(\theta_s=\sqrt{1-(n\cdot\widehat s)^2}\). Order a pair so that \(|q|\le|q'|\). Then
\[
          |\widehat q\cdot\widehat q'|
             \le10(\theta_s+|d_s|+|d_q|).                            \tag{G45}
\]
In fact \(|q'|\widehat q\cdot\widehat q'=(s+2k)\cdot\widehat q-d_q\) and
\(|s+2k|^2=d_s^2+4r^2\theta_s^2\). These prove (G45) when \(|q'|\ge1/4\). Otherwise \(|s|<1/2\), and either \(\theta_s\ge1/2\) or \(|d_s|\ge2r\sqrt{3}/2-1/2\).

For a chordal cap \(C\) of radius \(\ell=1/(1000R)\),
\[
         \int_C\theta_s\min(1/\eta,1/|d_s|)\,d\sigma\le 2\ell L .
                                                                    \tag{G46}
\]
To see this, take coordinates \(z=n\cdot\widehat s\) and azimuth \(\phi\), so \(4\pi\,d\sigma=dz\,d\phi\). At fixed height the azimuthal measure times \(\theta_s\) is arc length on a circle of radius \(\theta_s\). If the circle meets the cap, all points in the intersection have chordal distance at most \(2\ell\) from any one of them. This bounds arc length by \(2\pi\ell\), using \(\arcsin t\le\pi t/2\) for \(0\le t\le1\), and the full circle if \(\theta_s\le\ell\). Integrate in \(z\) with the earlier clipped mean bound.

The contribution to \(\|g_2\|_{\mathcal A}\) of nonzero sums is bounded by the sum over ordered pairs of
\[
          \frac{a_q a_{q'}|\widehat q\cdot\widehat q'|}
               {|d_q d_{q'} d_s|}.
\]
Use (G45), exchanging the two indices there as necessary. Before the factor 10, the \(|d_s|\) term costs at most \((20L)^2\) on \(G\). The \(|d_q|\) term costs at most \(200R L\) in integral over \(G\), using \(1/|d_{q'}|\le100R\) and the clipped mean for \(s\). For the \(\theta_s\) term, average also over a second point \(n'\) at distance at most \(\ell\) from \(n\). Every single-mode denominator changes by at most \(2r\ell<.3\epsilon\), so
\[
 H_1(n')\le40L,\qquad
 \frac1{|d_q d_{q'}|(n)}\le \frac2{|d_q d_{q'}|(n')}\quad(n\in G).
\]
The angular mass of this cap is \(\ell^2/4\). Integrate first over \(n\) within the cap about \(n'\), bound the remaining angular factor by (G46), and sum at \(n'\) using \(H_1(n')^2\). The result for this term in integral over \(G\) is at most
\[
                 (8/\ell^2)(2\ell L)(40 L)^2\le3\cdot10^7 R L^3 .
\]
Zero sums cost at most \(H_1^2/(2r)\). Thus the integral of \(\|g_2\|_{\mathcal A}\) on \(G\) is at most \(4\cdot10^8 R L^3\). The desired upper bound excludes probability at most .04. Also \(\|Dg_2\|_{\mathcal A}\le H_1^2+2r\|g_2\|_{\mathcal A}\), by \(|s|\le|d_s|+2r\) and summing the actual Fourier coefficients of \(g_1\cdot g_1\). This completes the simultaneous choice for (G44).

## 3. A scalar wave with no restriction on its amplitude

Let \(p=b g_1+b^2 g_2=\beta+D F\) with \(\beta\) its real mean. The primitive \(F\) exists as a finite Fourier series since each nonzero coefficient of \(p\) is parallel to its index. The mean of \(g_1\cdot g_1\) is real, since the paired terms are \(-a_q^2/(d_qd_{-q})\). Hence \((D+2k)\cdot g_2=-g_1\cdot g_1\) even at zero. With \(u=e^{i(k+\beta)\cdot x+F}\) and \(\rho=\mu+b f\), the identity
\[
  S_u=(D^2-\rho)u/u=2b^3g_1\cdot g_2+b^4g_2\cdot g_2
\]
gives \(\|S_u\|_\infty\le 10^{21} b^3 R L^4\) when \(b R L^2\le1\), by (G44). Taking \(R=M\) and applying (4) of NOTES.md on the cell proves the first bound in (G40) in this range. If \(b M L^2>1\), Theorem 1 gives it directly. No modulus estimate for \(u\) is needed.

## 4. Polarization and transfers of length at most \(d\)

For Maxwell choose \(R=1/\sqrt b\ge M\) and assume
\[
                            R\ge 10^{60} L^{10}.                     \tag{G47}
\]
Otherwise Theorem 1 proves (G40). Use (G44) and the scalar wave for this \(R\), so
\[
 \|p\|_{\mathcal A}+\|Dp\|_{\mathcal A}\le200 R^{-2}L,\qquad
                    \|S_u\|_\infty\le10^{21}R^{-5} L^4 .
\]
Write \(N_{\le d}\) for the partial series on \(|s|\le d\). Put
\[
                 H=\tfrac12 P(N_{\le d}+N_{\le d}^*)P .
\]
Then
\[
       \|P N_{\le d}P-H\|_{\mathcal A}\le10^6 d L^2,\qquad
                     \|H\|_{\mathcal A}\le10^3L.                    \tag{G48}
\]
For the first inequality, \(P N_s P\) has summands
\(f_q f_{q'} P m(q)P/\mu,\ m(q)=q q^{\mathsf T}/\Delta_q\).
In the adjoint exchange the indices and reverse signs, replacing \(m(q)\) by \(m(-q')\). As in (W36) of [WIENER.md](WIENER.md),
\[
  \|m(q)-m(-q')\|\le
          100|s|(1+1/|d_q|)(1+1/|d_{-q'}|)\qquad(|s|\le d).
\]
Indeed with \(u_1=\max(|q|,|q'|),\ u_2=\min(|q|,|q'|)\), subtract numerators over the denominator of the longer index, at cost \(2|s|\) times its reciprocal \(1/|d_{\cdot}|\). The denominator change costs at most
\((u_2/u_1)(2u_1+2r)|s|/|d_q d_{-q'}|\). For \(u_1>10\) both absolute \(d\)'s are at least \(u_1/2\). Summing proves (G48).

By (G42), \(0<|s|\le d\) implies
\[
            \frac{|s|}{|n\cdot s|}\le\frac{4}{|d_s|}.
\]
The same bound applies with \(-s\) in the denominator, using \(d_{-s}\). Consequently (G44) and the triangle inequality on the adjoint pair give
\[
                \sum_{s\ne0}\frac{|s|}{|n\cdot s|}\|H_s\|
                                  \le 4\cdot10^8L                   \tag{G49}
\]
where only occupied modes are summed.

Fix a centre \(x_0\) and \(T_*=R^5\). On \(|n\cdot(x-x_0)|\le T_*\), solve
\[
           2 k\cdot D z+b^2 H z=0,\qquad
           \partial_n z=A_0 z,\quad A_0=-i b^2 H/(2r)
\]
with constant initial data a unit vector in the range of \(P\) on the central plane. Since \(A_0\) is skew-Hermitian and \(P A_0 P=A_0\), the propagator \(U(t,s)\) along each line is unitary, and \(|z|=1,\ Pz=z\). All derivatives used here exist by differentiation of the iterated integral series for the ODE on the finite strip.

For a unit vector \(e\) the derivative \(\partial_e A_0\) has an antiderivative \(J_e\) in the \(n\) direction, obtained by multiplying the nonzero coefficients of \(A_0\) by \((e\cdot s)/(n\cdot s)\) and putting zero at zero. Put \(K_0=10^{12}R^{-4}L\). By (G49) both \(A_0\) and \(J_e\) have supremum norm at most \(K_0\), and their derivatives in any unit direction cost at most \(d K_0\). For a vector function \(v\), integration by parts using \(\partial_s U(t,s)=-U(t,s)A_0(s)\) yields
\[
 \left|\int_0^t U(t,s)(\partial_e A_0)(s)v(s)\,ds\right|
 \le K_0\big[2\|v\|_\infty+
              T_*(K_0\|v\|_\infty+\|\partial_n v\|_\infty)\big].
                                                                    \tag{G50}
\]
For \(\partial_{e'}\partial_e A_0\) the same bound has an additional factor \(d\), by differentiating the primitive.

In transverse directions the derivatives of the initial data vanish. Variation of constants and (G50) give
\[
 \|\partial_e z\|_\infty\le J_1:=K_0(2+2 T_*K_0),\qquad
 \|\partial_n\partial_e z\|_\infty\le K_0(J_1+d).
\]
For two transverse derivatives the sources are \((\partial_{e'}\partial_e A_0)z\) and two terms of type \((\partial_e A_0)\partial_{e'}z\). Thus the second derivative costs at most
\[
       d J_1+2 K_0[2 J_1+ T_* K_0(2 J_1+d)] .
\]
The pure longitudinal derivatives follow directly from the ODE. In particular \(J_1\le 4\cdot10^{24} R^{-3}L^2\). With the cutoff
\[
    Z=(1-|x-x_0|^2/T_*^2)_+^4 z
\]
extended by zero, these estimates give
\[
\begin{split}
 &PZ=Z,\quad \|Z\|_\infty\le1,\quad
            \|2k\cdot D Z+b^2 H Z\|_\infty\le 40R^{-5},\\
 &\|\nabla Z\|_\infty\le10^{27} R^{-3}L^2,\qquad
               \|\nabla^2 Z\|_\infty\le10^{53} R^{-5}L^4 .
\end{split}                                                        \tag{G51}
\]
Here \(\nabla^2\) includes all second derivatives. The cutoff costs at most \(8/T_*,100/T_*^2\) for the two orders. In particular the \(R^{-5}\) in the second derivative includes the term \(d J_1\).

Although \(u\) may have large oscillations in modulus we can choose \(x_0\) so that
\[
             \|u Z\|_{L^2(\mathcal B)}\ge .1\|u\|_{L^2(\mathcal B)},
                  \qquad\mathcal B=\{|x-x_0|\le T_*\}.              \tag{G52}
\]
Average the squares over \(x_0\) in a period cell. The periodic \(|u|^2\) gives the same factor on both sides since \(|Z|\) is just the translated cutoff. The mean square cutoff on the ball is at least \((3/4)^8/8>.01\) by its inner half.

## 5. The other transfers and the electric field

For \(|s|<1/4\) put \(v=k+s\) and define the matrix \(\Pi_s\) and the row \(C_s\) by
\[
        \Pi_s= vv^{\mathsf T}/|v|^2,\qquad
                      C_s=v^{\mathsf T}N_sP/(\mu |v|^2).
\]
Use zero for both when \(|s|\ge1/4\). Define
\[
       B_s=-(I-\Pi_s)N_s P/\Delta_s\quad (|s|>d),\qquad
       B_s=0\quad (|s|\le d).
\]
The functions \(B,C\) use these as Fourier coefficients. With \(\mathscr L=D^2+2 k\cdot D\),
\[
\begin{split}
 &\|\mathscr L B+N P-\mu[(D+k)C]-H\|_{\mathcal A}
                                                   \le10^7 d L^2,\\
 &\|C\|_{\mathcal A}+\|DC\|_{\mathcal A}\le10^4 L,\qquad
       b^2\|B\|_{\mathcal A}\le10^{14}R^{-1} L,\\
 &b^2\big(\|DB\|_{\mathcal A}+\|\nabla^2 B\|_{\mathcal A}
                 +\|k^{\mathsf T}B\|_{\mathcal A}\big)
                                                   \le10^{10} R^{-3} L .
\end{split}                                                        \tag{G53}
\]
Indeed the first expression vanishes on \(|s|>d\). On the remaining modes use (G48) and \(\|\Pi_s-(I-P)\|\le 10 |s|\), by subtracting normalized vectors. For \(C\) use \(|v|\ge r-1/4\). For \(DB\) the cost before \(b^2\) is at most \(\sum_{s\ne0}\|N_s\|/|d_s|\), bounded by \(10^7 R L\) in (G44). This also bounds the costs for \(B,\nabla^2 B\) with factors \(1/d,\ 2r\) respectively, adding \(\|N\|_{\mathcal A}\) for the second derivatives. For \(|s|<1/4\), \(k^{\mathsf T}B_s=-s^{\mathsf T}B_s\), and on larger modes \(|k|\le 5|s|\). This proves (G53).

Set \(Y_0=(I+b^2 B)Z\). From (G47), (G51) and (G53),
\[
\begin{split}
 &\|Y_0-Z\|_\infty\le10^{14} R^{-1}L,\qquad\|Y_0\|_\infty\le2,\\
 &\|\nabla Y_0\|_\infty+\|\nabla^2 Y_0\|_\infty+
              \|k^{\mathsf T}Y_0\|_\infty\le10^{29}R^{-3}L^2,\\
 &\|\mathscr L Y_0+b^2 N Z-b^2\mu[(D+k)C] Z\|_\infty
                                               \le10^{56} R^{-5} L^4 .
\end{split}                                                        \tag{G54}
\]
For the middle line use the product rule, \(k^{\mathsf T}Z=0\) and \(10^{53} R^{-5}L^4\le R^{-3}\) under (G47). For the last, expand
\[
       \mathscr L Y_0=(I+b^2 B)\mathscr L Z+
                  b^2(\mathscr L B)Z+2 b^2\sum_j(D_j B)D_j Z.
\]
The leading term \(-b^2 H Z\) in \(\mathscr L Z\) cancels the corresponding positive term from (G53). The second derivatives of \(Z\) and the transport cutoff together cost at most \(3\cdot10^{53}R^{-5}L^4\) before multiplication by \(I+b^2B\). The remaining products with \(H\) and with first derivatives cost at most \(10^{17} R^{-5}L^2\) and \(2\cdot10^{37}R^{-6}L^3\), respectively. The error from (G53) is \(10^7 b^2 d L^2\).

Use the electric test
\[
    E=uY_0-\mu^{-1} D(D\cdot(u Y_0))+b^2 D(u C Z),
                \qquad \mathcal D=u^{-1} D u=D+k+p .
\]
The conjugation is of differential operators. The gradient terms are in \(L^2\) with zero distributional curl. The other field is compactly supported and in \(H^2\). Thus (4) of NOTES.md applies. Write \(G_0=\mathcal D(\mathcal D\cdot Y_0)\). We have
\[
\begin{split}
 &\|G_0-b[(D+k)g_1^{\mathsf T}]Z\|_\infty\le10^{33} R^{-3} L^3,\\
 &\|\rho\mathcal D(C Z)-\mu[(D+k)C] Z\|_\infty
                                                   \le10^{35} R^{-2} L^3 .
\end{split}                                                        \tag{G55}
\]
For the first, \(Q=(D+k)\cdot Y_0\) satisfies
\(\|Q\|_\infty+\|\nabla Q\|_\infty\le10^{31} R^{-3}L^2\) by (G54).
Expand
\[
 G_0=\mathcal D Q+[(D+k)p^{\mathsf T}]Y_0+
         (p^{\mathsf T}D_i Y_0)_{i=1}^3+p(p^{\mathsf T}Y_0).
\]
The part with \(b^2g_2\) in the second term costs at most \(10^{12}R^{-3}L^3\) by (G44), and replacing \(Y_0\) by \(Z\) in the \(b g_1\) part costs at most \(2\cdot10^{16}R^{-3} L^2\). Use the bound on \(p\) in §4 for the rest. The second inequality follows by the product rule, (G51), (G53), and \(\|\rho-\mu\|_\infty\le b\).

By (G47), (G54) and (G55), \(\|E/u-Z\|_\infty<.05\). Indeed the change to \(Y_0\) costs \(10^{14} R^{-1}L\), and the gradient terms together cost at most
\[
  2(200 R^{-2} L+10^{33}R^{-3}L^3)
        + R^{-4}(10^5 L+10^{35}R^{-2}L^3).
\]
With (G52), \(\|E\|_{L^2}\ge .05\|u\|_{L^2(\mathcal B)}\). Finally the exact identity is
\[
 \frac{(\operatorname{curl}^2-\rho)E}{u}
      =\mathscr L Y_0+2p\cdot D Y_0+ S_u Y_0
             +b f G_0/\mu-b^2\rho\mathcal D(C Z).                    \tag{G56}
\]
It follows by \(\operatorname{curl}^2=D^2 I-DD^{\mathsf T}\), without differentiating \(f\). Replace the last two terms by \(b^2 N Z-b^2\mu[(D+k)C]Z\), at cost at most \(10^{36}R^{-5}L^3\) by (G55). Using (G54) and the estimates in §4 for \(p,S_u\), the right side of (G56) is bounded pointwise by \(10^{58}R^{-5} L^4\). All fields in (G56) vanish outside the ball. Multiplying by \(u\) and using (4) proves the Maxwell claim in (G40), including the case outside (G47) already covered by Theorem 1.

## 6. Checks and limitations

**Numerical.** [growing_angles.py](scripts/growing_angles.py) tests (G42)–(G46) with tiny frequencies, clusters and resonances at the diameter. In the tangency test the largest observed ratio in (G45) without the factor 10 was .990 to within .001. The tests of (G46) use quadrature, with relative rounding near the pole on the arc bound up to \(4\cdot10^{-8}\). See [output](output/growing_angles.txt). [growing_spin.py](scripts/growing_spin.py) tests the scalar phase, (G48)–(G51), (G53)–(G56), including numerical integration of the differentiated ODE, the inner ball estimate and a direct second derivative evaluation of the field before cutoff. For \(R=12,16,20,30\) with \(d\) enlarged to \(.1/R^2\), the divided residual times \(R^5\) was at most .12. For \(R=400,\ d=10^{-6}/R^2\) it was 7.82 or less. These examples test identities and powers outside the severe sufficient range (G47). An early test with the smaller \(d\) had phase roundoff in evaluating Fourier sums at labels of order \(10^9\). Evaluating phases by integer powers restored agreement to \(10^{-12}\) in the scalar and electric identities. See [output](output/growing_spin.txt).

**Limit.** When \(M\) is much larger than \(\delta^{-2/5}\), the estimates with \(A=\sqrt M\) cease to give (G41). At fixed \(M\) the sharper estimates of Theorems 2, 18, 29 and 34 may be used. Neither the number of modes nor its growth rate controls frequency placement.
