# Count histograms, including the vacuum event

**Status.** Proved for the variational problem (7)–(9). This section gives the cost for a specified final number per length, as distinct from specifying a tilt. For the vacuum event we can impose the zero-count constraint directly on both partner intervals. All these costs concern Euler profiles. Equating their predictions to individual bars of a microscopic quantum histogram is heuristic.

## 1. Prescribed density

Define \(I_\xi(\rho)\) as the infimum of the cost in (9) divided by \(X\), with \(\langle H(B)-H(A)\rangle=\rho X\), \(\xi=T/X\). By rescaling the straight coordinates this is a function of \(\xi\). For fixed \(\rho>0\) put \(l=\log(\rho/d)\). As \(\xi\downarrow0\),
\[
 \boxed{\quad I_\xi(\rho)=
 \rho l-\rho+d-2\xi g(l)
       +2\xi^2\frac{g'(l)^2}{\rho}+O_{c,d,\rho}(\xi^3).\quad}            \tag{H1}
\]
In particular the cost increases initially at every density other than the mean. The initial increase exceeds that obtained by Legendre transforming the stationary-current approximation locally. At \(\rho=3d,\ c/d=3\), the excess per \(2\xi d^2\) in the limit is greater than 0.0006285 by [the finite-field certificate](checks/finite.md). This is a statement about exponentially small probabilities, where measurement can still be difficult.

Indeed by [the differentiated separation estimate](cutoff.md), \(\partial_\lambda{\cal F}/X=d e^\lambda+2\xi g'(\lambda)+O(\xi^3)\) with the same accuracy for its derivative, uniformly near \(l\). Hence for sufficiently small \(\xi\) there is a local solution of
\[
 \partial_\lambda{\cal F}/X=\rho,\qquad
 \lambda=l-2\xi g'(l)/\rho+O(\xi^2).
\]
The supremum defining \({\cal F}\) is attained by (D1) and §4 of [interval.md](interval.md). Each maximizing profile has the specified count, because its affine contribution in \(\lambda\) touches the differentiable convex function \({\cal F}\) from below. Thus \(I_\xi(\rho)=\rho\lambda-{\cal F}/X\) exactly. Taylor expansion gives (H1). This proof avoids assuming convexity of the original constrained cost. For the local stationary benchmark one replaces \(g\) with \(f_{\rm dyn}\) in the branch near \(l\) at order \(\xi\). Continuity suffices for that comparison, by maximizing over a compact neighborhood with the unique unperturbed maximum at \(l\).

## 2. A positive response kernel

The coefficient in (H1) has an additional monotonicity. For two densities \(u,w>0\) at fixed \(c\), write
\[
 {\cal E}(u,w)=-g_{c,u}(\log(w/u)).
\]
It is symmetric and strictly increases as either density moves away from the other with the latter fixed. In fact for \(0<u<m<w\),
\[
 {\cal E}(u,w)>{\cal E}(u,m)+{\cal E}(m,w).                          \tag{H2}
\]
These assertions refer to the dimensional cost before division by any squared density.

To prove them use \(K^\times(k,q)=K(k,-q)\) on the positive axis and define a source \(b_j=-\mu_j+2K^\times p(\ell_j)\). Then the two reservoir equations are
\(\ell_j=b_j+K^-p(\ell_j)\). By (21), the auxiliary \(\ell_*=\ell_m-K^-Z\) satisfies the same equation with source \(b_*=(b_L+b_R)/2\). Write
\[
 {\cal P}(b)=\langle v p(\ell_b)\rangle_+,\qquad \ell_b=b+K^-p(\ell_b).
\]
It follows that \({\cal E}={\cal P}(b_L)+{\cal P}(b_R)-2{\cal P}(b_*)\). Bounded variations about any of these sources are legitimate by the same implicit function argument as for (21), since \(n_b=N(\ell_b)\) has the common integrable tail. With \(D_b=(1-K^- n_b)^{-1}\),
\[
 {\cal P}''(b)[a,e]=\left\langle
 (D_b v)n_b(1-n_b)(D_b a)(D_b e)\right\rangle_+ .
\]
Differentiate the equation twice and transpose the last dressing using symmetry of \(K^-\). Now \(\partial_{\log d_j}b_j=2u_j\), \(u_j=1+2K^\times(n_j h_j)>0\). This yields
\[
 -\partial_{\log u}\partial_{\log w}{\cal E}(u,w)
  =2\left\langle (D_{b_*} v)n_*(1-n_*)(D_{b_*} u_L)(D_{b_*} u_R)
         \right\rangle_+ >0,\qquad n_*=N(\ell_*).                      \tag{H3}
\]
Positivity follows by iteration. The diagonal first derivatives vanish by symmetry and \({\cal E}(u,u)=0\). Integration proves the strict monotonicity. The excess in (H2) is exactly the integral of the positive kernel (H3) over the rectangle \([u,m]\times[m,w]\) in logarithmic density variables.

## 3. An exact optimization with no atoms in the interval

In the rest of this section put \(p_L=p(\ell)\), \(P_L=\langle v p_L\rangle_+\), and let \(i_q(k)={\bf1}_{k>q}\) on \(k>0\). For any \(0\le q\le\infty\) solve
\[
 r_q=K^-\left[-p_L+i_q p(\ell+r_q)\right].
\]
The interval \(-K^-p_L\le r_q\le0\) is invariant, with contraction factor at most \(\|Kn\|_\infty<1\). Then at \(X,T>0\),
\[
 \boxed{\begin{split}
 -XI_\xi(0)&=\lim_{\lambda\to-\infty}{\cal F}(X,T;\lambda)\\
 &=-Xd-2TP_L+
  \max_q\left\langle (4kT-X)i_q p(\ell+r_q)\right\rangle_+ .
 \end{split}}                                                         \tag{H4}
\]
In particular the limit of the generating function gives the actual constrained Euler cost at this boundary where there is no finite tilt.

**Proof of the dual limit.** In (13) one has \(a_\pm\le\lambda<0\), so \(p(\ell+a_+)\) and \(p(\ell+s)\) tend to zero in \(L^1((1+k)dk)\), uniformly in the cutoff by domination by \(p_L\). In the equation for \(r=a_+-a_-\le0\), the two branches give respectively
\[
 b_+-b_-=-p_L+2p(\ell+a_+)-p(\ell+s),\qquad b_+-b_-=-p_L+p(\ell+r).
\]
It follows by contraction that \(r\to r_q\) uniformly in \(k,q\). Thus \(b_+\to-p_L\) and \(b_-\to-i_q p(\ell+r_q)\) in the weighted integral uniformly in \(q\), since shifts on the negative side have derivative bounded by \(n\). Substituting into (D1) gives the last line of (H4). Continuity and attainment on \([0,\infty]\) follow by uniform convergence. The dual limit bounds \(-XI_\xi(0)\) from above, by testing on any zero-count profile.

**Construction at zero count.** Fix any \(q\) and put \(m=N(\ell+r_q)\le n\). We will set \(f=0\) on the union of the two partner intervals, \(f=m\) in any gap between them and \(f=n\) outside the extreme ends. The two lengths in straight coordinates must be exactly \(X\) since both primitive increments vanish. To solve for their separation \(D=A_--A_+\) put \(U=D-X\) and solve
\[
 D=4kT+K^-[m U_+],\qquad U_+=\max(U,0)
\]
by contraction in the bounded correction to \(4kT\). Here and below these variables are functions on \(k>0\). Thus \(D\ge4kT\). For each \(k\), let \(f^{\rm rel}_k\) be the profile described above with the two intervals at \([0,X]\) and \([D,D+X]\), and put
\(J_k(a)=\int_{-a}^0 f^{\rm rel}_k(t)\,dt\). Solve
\[
 A_+=-vT+K^+ J(A_+)+K^\times(m U_+)
\]
by contraction, since \(J_k\) has Lipschitz constant at most \(n(k)\). Set \(A_-=A_++D,\ B_\pm=A_\pm+X\), and translate \(f^{\rm rel}_k\) by \(A_+\). Then \(H(A_+)=J(A_+)\), \(H(A_-)=J(A_+)+mU_+\). Addition and subtraction check both equations (9), with zero count. The costs are finite by the first moments of \(p_L,n\) and boundedness of \(r_q\).

The cost of this trial is
\[
 E=\left\langle (X+D-U_+)p_L+U_+{\cal D}(m\Vert n)\right\rangle_+ .
\]
Insert the equation for \(D\) and use
\(p_L-{\cal D}(m\Vert n)=p(\ell+r_q)-m r_q\).
Symmetry of the kernel gives
\[
 -E+Xd+2TP_L
 =\left\langle (4kT-X)i_q p(\ell+r_q)
      +(U_+-i_q U)p(\ell+r_q)\right\rangle_+ .
\]
The second term is nonnegative for every choice of branch. Taking \(q\) that attains the dual maximum proves the reverse bound in (H4).

As \(\xi\downarrow0\), (H4) gives
\[
 I_\xi(0)=d+2\xi P_L-\frac{16}{3\pi}(dc)^2\xi^3+O_{c,d}(\xi^5).
                                                                         \tag{H5}
\]
In fact \(r_q=O(k^{-2})\) uniformly at large \(k\) by splitting \(K^-p_L\) at \(k/2\), so \(p(\ell+r_q)=(dc)^2 k^{-4}+O(k^{-6})\). For the upper bound on the maximum discard the negative part, and for the lower use \(q=X/(4T)\), as in (19). Thus the first two corrections agree with continuing the finite-field coefficients to the empty event. The proof did not assume that the remainder of (19) was uniform down to \(-\infty\).

## 4. How the cost approaches its two extremes

The susceptibility at \(k=0\) has an effect even on the approach to emptiness. Define the operator \(K^\times\) as above and put
\[
 A(k)=\frac{d^2c^2}{k^2+c^2/4}\exp\big(K^\times p_L(k)\big),\qquad
 a=A(0)=4d^2\,{}_0F_1(;2;4d/c).
\]
In the exponential, \(K^\times p_L(k)\) means the convolution evaluated at \(k\). The expression for \(a\) uses (2) at zero and \(K^\times p_L(0)=K p_L(0)/2\). For any rapidity scale \(b>0\) let
\[
 C_0=1+\log(b^2/a)+\frac2a\int_0^\infty
              [A(k)-a{\bf1}_{k<b}]\,\frac{dk}{k}.
\]
This converges and is independent of \(b\) by subtraction. Write \(r=\rho/d=e^\lambda\). Then
\[
 \begin{split}
 g(\log r)&=-P_L+\frac{a r}{\pi}\left[\log(1/r)+C_0\right]
                 +O_{c,d}(r^{3/2}\log(1/r))\qquad (r\downarrow0),\\
 g(\log r)&\sim -\frac{32}{9\pi}\sqrt c\,(d r)^{3/2}
                                          \qquad (r\uparrow\infty).
 \end{split}                                                           \tag{H6}
\]
In particular the dependence of the initial increase in (H1) on the target density has a logarithmically divergent difference quotient at zero. These limits are taken **after** forming the slope. At the vacuum point itself (H5) also applies.

**Small \(r\).** Write \(p_*=p(\ell_*)\) and \(p_R=p(\ell_R)\) in this section. From §2,
\[
 e^{\ell_*}=\frac{r A(k)}{k^2}
   \exp\big(K^\times p_R+K^-p_*\big),\qquad
 g=-P_L-\langle v p_R\rangle_++2\langle v p_*\rangle_+ .
\]
Initially the exponential is bounded above by a constant since \(p_*\le\Pi\le p_L\) for \(r<1\). Thus \(\int_0^\infty p_*\,dk=O(\sqrt r)\) by comparison to \(\log(1+C r/k^2)\). Also \(\langle p_R\rangle=2dr\) by (3). Consequently the exponential is \(1+O(\sqrt r)\) uniformly. Its removal from the odds causes an error \(O(r^{3/2}\log(1/r))\) in the moment, by integrating \(k\min(1,Cr/[k^2(1+k^2)])\). The moment of \(p_R\) is \(O(r^2\log(1/r))\) by the same logarithmic comparison using (2), splitting at \(k=\sqrt{a}\, r\) and any fixed larger scale.

In \(\int_0^\infty k\log(1+r A(k)/k^2)\,dk\), subtract the model with \(A\) replaced by \(a{\bf1}_{k<b}\). The difference is
\[
 r\int_0^\infty[A(k)-a{\bf1}_{k<b}]\frac{dk}{k}+O(r^{3/2}).
\]
For \(k<b\), \(A\) is bounded below by a positive constant and \(|A-a|\le Ck\). After subtracting the first-order difference the integrand is bounded by \(Cr^2/(k^2+r)\), by the mean value formula in \(A\). The error above \(b\) integrates to \(O(r^2)\). The model integral is
\(ra[1+\log(b^2/(ra))]/2+O(r^2)\) by direct integration in \(k^2\). With the factor \(2/\pi\) this proves the first formula of (H6).

**Large \(r\).** This time use \(D=2\sqrt{dr/c},\ \epsilon=1/D,\ k=cDs\). As in (S3) of [scaling.md](scaling.md), put \(z_D=Z(cDs)/D,\ B_D=\Pi(cDs)/D,\ V_D=-\frac12\log(n_L(cDs)n_R(cDs))\). The large reservoir has its rescaled edge at \(s=1\) and the other stays at fixed density in physical units. For fixed \(s>0\),
\[
 B_D\ \longrightarrow\ B(s)=
 2[\sqrt{1-s^2}-s\arccos s]\,{\bf1}_{s<1},\qquad
 V_D\ \longrightarrow\ +\infty .
\]
The expression for \(B\) is evaluated inside its support only. The first convergence uses the single-reservoir calculation (S4) and the second follows from the tail of \(n_L\). Both are uniform on compact subintervals of \((0,1)\). For \(B_D\) use monotonicity of the pressures in \(s\) (see [the monotonicity argument](checks/finite.md)) and a finite mesh by continuity of \(B\). Also \(0\le z_D\le B_D\), with the integrable weighted majorant for \(s B_D\) given by (S5) for the larger density, since the smaller pressure is bounded by the larger one.

Take any nonnegative smooth \(\varphi\) compactly supported in \((0,1)\) with \(B-\varphi\) strictly positive on its support. Then \(L_\epsilon\varphi\) is uniformly bounded with the odd extension, by the symmetric second-difference estimate in §4 of [scaling.md](scaling.md). On the support, for large \(D\),
\[
 L_\epsilon\varphi\ \le\
 V_D+\log(1-e^{-(B_D-\varphi)/\epsilon}).
\]
Equivalently \(\varphi\) lies below its update by the scaled map of (21). This equivalence follows by exponentiating as in (S3), keeping the inequality since \(B_D-\varphi>0\). Outside the support the update is nonnegative. Iterating the monotone contraction now gives \(z_D\ge\varphi\). By choosing such test functions with values arbitrarily close to \(B(s)\) at any fixed \(0<s<1\), obtain \(z_D\to B\) there. Outside, use the upper bound. Thus
\(\int_0^\infty s z_D\,ds\to\int_0^1 s B(s)\,ds=2/9\). Applying (S2), i.e. \(g=-2c^2D^3\int s z_D\,ds/\pi\), proves (H6).
