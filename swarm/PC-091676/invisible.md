# Equal harmonic densities **and currents**, different intensity at fourth order in time

**Status. Proved.** This is an existence result beyond the finite two-height example in [hidden.md](hidden.md). The proof constructs a smooth path of different local states giving exactly the same exterior density and current potentials and exactly the same freely streaming intensity. A transport test that uses a second time derivative would miss this difference. Even a complete measurement of the initial harmonic moments and their kinetic currents misses it. The first change of intensity between the two evolutions is of order \(T^4\).

## 1. Statement

There are pairs of smooth, compactly supported, strictly subcritical areal profiles for the main preparation theorem with all the following properties.

* They have the same integrated spectral density \(m\), hence can be prepared with identical pole lists. Their local DOS differ.
* At every slow position their launch moments
\[
        \int H(z) f\,dA,\qquad \int H(z) f s\,dA
\]
agree for **all harmonic** \(H\) on the half-plane. Here \(s\) is the local effective velocity in (4) of [proof.md](proof.md). These include all harmonic polynomial tests of both density and current. The exterior Green potentials agree outside the part of the spectrum where we work. The initial pointwise mean intensity and fourth moment of (L5) of [local-law.md](local-law.md) also agree.
* Their freely propagated mean intensity profiles agree identically for every time. For actual kinetic propagation all their mean intensity derivatives through order three agree at \(T=0\). But for some open interval of positions,
\[
         I_A(X,T)-I_B(X,T)=c(X)T^4+o(T^4),\qquad c(X)\ne0.
\]
Thus the cut-field mean intensities differ in the preparation theorem at sufficiently small fixed nonzero times. Equality at launch refers to the stated limits and ensemble moments. It is not equality of instantaneous finite fields.
* The maximum local filling \(\max_z K f(z)\) at the background state about which the deformations are made can be taken in any prescribed open subinterval of \((0,1)\). The deformation may be small. No claim of a particular laboratory signal strength is made for this pair. The finite certificates and trials test the other pairs.

## 2. Two potentials and a sufficient tangent

In this proof write \(x=\Re z,\ y=\Im z\) in the **spectral plane**. Spatial variation of the gas uses \(X\). At one state put
\[
    u=y-Gf,\qquad V=2\pi f/u,\qquad w=y v-G(fs)=u s,\qquad
    v=-4x,\qquad t=-s/4 .
\]
The letter \(t\) here is a normalized effective velocity. Evolution time is \(T\). The main proof gives \(u>0\). The two equations
\[
       \Delta u=V u,\qquad \Delta w=V w
\]
are equivalent to the first and the conductivity equation
\[
                         \nabla\cdot(u^2\nabla t)=0 .                    \tag{I1}
\]
In using these equations we keep both potentials unchanged outside a compact set in \(\mathbb H\). This keeps the correct boundary and infinity normalizations. For example \(f=\Delta u/(2\pi)\) and \(G\Delta U=-2\pi U\) for any compactly supported smooth change \(U\) of \(u\). The same applies to \(fs=\Delta w/(2\pi)\). Thus a compact deformation satisfying (I1), with \(u>0,\Delta u\ge0\), gives an actual state and effective velocity. The differences of \(f,fs\) integrate to zero against every harmonic test. For the free motion also impose
\[
          \int y\,(u_{\rm new}-u)(x,y)\,dy=0\qquad\text{at every }x .     \tag{I2}
\]
Then \(\int y(f_{\rm new}-f)(x,y)\,dy=0\) pointwise in \(x\), by differentiating twice and integrating by parts in \(y\). This suffices for the free intensity null at every time.

We construct a smooth one-parameter family of such deformations of an even-in-\(x\) state, keeping \(u\) even and \(t\) odd. A dot means derivative of the family at zero. The required nondegeneracy will be
\[
          \int u^2 t^4\dot V\,dA
             =12\int u\,t^2|\nabla t|^2\dot u\,dA\ne0 .                  \tag{I3}
\]
Indeed \(u\dot V=(\Delta-V)\dot u\) and
\((\Delta-V)(u t^4)=12u\,t^2|\nabla t|^2\) by (I1), so the identity follows by parts. We first give a local condition for this construction and then exhibit its occurrence in actual gas states.

## 3. Local construction

Take a smooth even state with \(f>0\) on a rectangle about \(x=0\), with \(y\) in a closed interval \(J\Subset(0,\infty)\), and \(t_x>0\) there. Write
\[
 \begin{gathered}
  U(y)=u(0,y),\quad k(y)=t_x(0,y),\quad r(y)=k'(y)/k(y),\\
  A(x,y)=y u/t_x,\quad B(x,y)=y/(u t_x),\qquad A_0=A(0,\cdot),\quad B_0=B(0,\cdot),\\
  L_0=A_{xx}(0,\cdot)+(U^2 B'_0)'-2rU^2 B'_0,\qquad D_0=U^2 k^3 .
 \end{gathered}                                                         \tag{I4}
\]
Assume \(A_0,L_0,D_0\) are linearly independent as functions on \(J\).

Use an interval \(-a\le x\le0\) for small fixed \(a>0\). Choose smooth \(h_1,h_2,h_3\) supported inside \(J\) such that
\[
   \int A_0h_1=1,\qquad
   \begin{pmatrix}\int A_0h_j\\ \int L_0h_j\\ \int D_0h_j\end{pmatrix}
   =e_j\quad (j=2,3).
\]
These are ordinary one-dimensional integrals. Existence follows from linear independence, since a proper image of the test functions in three dimensions would give a vanishing linear combination as a distribution. Fix \(F\in C^\infty_c(-1,0)\) with \(J_F=\int_{-1}^0 z F(z)\,dz\ne0\). Prescribe the new velocity
\[
      \widetilde t=t+c(x)h_1(y)+F(x/a)(\alpha h_2(y)+\beta h_3(y)).
                                                                         \tag{I5}
\]
The unknown coefficient \(c\), with \(c(-a)=0\), will enforce (I2). Define
\[
       P=\widetilde u^2\widetilde t_x,\qquad b=\widetilde t_y/\widetilde t_x.
\]
Then (I1),(I2) are exactly
\[
 \begin{split}
       P_x+\partial_y(bP)&=0,\quad
       P(-a,\cdot)=(u^2 t_x)(-a,\cdot),\\
       0&=\int_J y(\sqrt{P/\widetilde t_x}-u)\,dy .                     \tag{I6}
 \end{split}
\]
The deformation stays away from the two horizontal edges for small \(a\). We justify solvability and smooth parameter dependence before the final scalar adjustment.

### Solving the transport and constraint

In (I6) the derivative of the integral with respect to \(c'\) at the unperturbed solution is \(-\frac12\int_J A(x,y)h_1(y)\,dy\), strictly negative and bounded away from zero for small \(a\). To make it an ordinary differential system, extend the background \(P^0=u^2t_x>0\) and \(b^0=t_y/t_x\) smoothly a little beyond the working region. Equivalently work on a large auxiliary periodic \(y\)-interval, extend \(b^0\) by a cutoff and the positive initial \(P^0(-a,\cdot)\) smoothly, and form \(P^0\) by its transport on this interval. On \(J\) these agree with the original background by finite characteristic speed for small \(a\). The change in \(b\) is supported inside \(J\) by (I5). For parameters and \(c,c'\) small (at fixed \(a\)), characteristic speed stays uniformly bounded. Thus the changed \(P\) equals \(P^0\) near and beyond the two horizontal edges by uniqueness along trajectories. The perturbations of the coefficients and of the initial data vanish there.

Use the increasing characteristic map \(Y(x,\zeta)\) starting at \(Y(-a,\zeta)=\zeta\). The density along it is \(P(x,Y)=P^0(-a,\zeta)/Y_\zeta\). In the integral constraint one can first insert a smooth cutoff supported inside \(J\), equal to one on a neighborhood of the possible support of the change. Indeed choose it using the support of the \(h_j\)'s enlarged by a fixed speed bound times \(a\). Then change variable \(y=Y(x,\zeta)\) in the integral, using the displayed density and Jacobian \(Y_\zeta\). It is a smooth functional of \(x,c,c',\alpha,\beta,Y\) near the background in \(C^1\) for \(Y\) (write \(Y-\mathrm{id}\) periodic). Positivity of \(Y_\zeta,\widetilde t_x\) persists. The implicit function theorem solves for \(c'\) there, smoothly. Substitute into \(Y_x=b(x,Y)\) and \(c'\). The right side is a smooth, locally Lipschitz map of \((Y,c)\) in \(C^1\times\mathbb R\), since it composes a smooth finite-dimensional function of \(y,c,c'\) with \(Y\), and \(c'\) is the smooth scalar functional just obtained. The usual contraction on short intervals, continued on the compact background path, gives a unique solution for all sufficiently small \(\alpha,\beta\), smooth in the parameters and in \(x\). Equivalently smooth dependence follows by successive differentiation of the integral equation and the linear variation equation. The scalar \(c(x)\) now being smooth, the ordinary characteristic equation with smooth coefficients gives all \(y\)-derivatives and their parameter dependence. This proves the claimed solvability of (I6). The solution is the background near \(-a\).

If \(c(0)=0\), reflect \(\widetilde t\) oddly, \(\widetilde u\) evenly and \(P\) evenly to the other side. The result is smooth. In fact near zero \(F(x/a)=0\), and the equations for \(P,c\) are invariant under \(x\mapsto -x,\ c\mapsto-c,\ P\mapsto P\), by the background parity. The reflected solution has identical data at zero and is the unique continuation by the same characteristic argument there, with \(P(0,\cdot)\) as initial density. In particular the new potentials extend smoothly by the original ones off the rectangle. For sufficiently small changes \(u>0\) persists and \(\Delta\widetilde u>0\) on the compact region of possible change because the original \(f\) is strictly positive there. Everywhere else \(f\) is unchanged. Strict subcriticality on the spectral compact follows by continuity.

### Closing the path and computing its tangent

We give details since linearized invisibility alone would not give matching launch data. Differentiate at \(\alpha=\beta=0\) in either coordinate before requiring \(c(0)=0\), writing \(h\) for \(h_2\) or \(h_3\),
\[
          \varphi=\dot c\, h_1+F_a h,\quad F_a(x)=F(x/a),\qquad p=\dot P .
\]
The variation of (I6) reads
\[
 \begin{split}
 p_x&=-\partial_y\{(t_y/t_x)p+u^2(\varphi_y-(t_y/t_x)\varphi_x)\},
                              \qquad p(-a)=0,\\
         \int A\,\varphi_x\,dy &=\int B\,p\,dy,\qquad
              2\dot u=p/(u t_x)-u\varphi_x/t_x .                          \tag{I7}
 \end{split}
\]
We have \(\sup |\dot c'|=O(a),\ \sup |\dot c|=O(a^2),\ \sup_x\|p\|_{C^j_y}=O_j(a)\) for every fixed \(j\). To verify this, the forcing in the first linear transport equation, with \(p\) put on the left, has \(C^j_y\) norm bounded by \(C_j(1+\sup|\dot c|+a\sup|\dot c'|)\), using \(t_y/t_x=O(a)\) with its \(y\)-derivatives and \(|F'_a|=O(1/a)\). Integration along the background characteristics bounds \(p\) by this times \(C_j a\), also after differentiating in \(y\). The second equation gives \(\sup|\dot c'|\le C(\sup|p|+a)\) since \(\int A_0 h=0\) and \(A=A_0+O(a^2)\) by parity. Use \(\sup|\dot c|\le a\sup|\dot c'|\) and absorb the small term.

Let \(H_a(x)=\int_{-a}^x F_a(l)\,dl\). In the first equation of (I7), \(t_y/t_x=xr+O(a^3)\), \(u=U+O(a^2)\), also for \(y\)-derivatives. The terms involving \(p,\dot c,\dot c'\) inside the braces are \(O(a^2)\). Integrating gives
\[
       p=-\partial_y\big\{U^2[(h'+r h)H_a-r h x F_a]\big\}+O(a^3).
\]
Now integrate the second equation in \(x\). Replacing \(A,B\) by \(A_0,B_0\) against \(\dot c'\) and \(p\) costs \(O(a^4)\). Use \(\int H_a\,dx=-\int xF_a\,dx=-a^2 J_F\) on this half interval, integrate by parts in \(y\) against \(B_0\), and integrate \(-\int A F'_a h\) by parts in \(x\), with \(A_x=x A_{xx}(0,\cdot)+O(a^3)\). This yields
\[
                 \dot c(0)=a^2 J_F\int L_0 h\,dy+O(a^4).
\]
Also, on the half rectangle, the last formula in (I7) and \(t=xk+O(a^3)\) give
\[
   \int_{-a}^0\int_J u t^2|\nabla t|^2\dot u\,dy\,dx
            =a^2 J_F\int D_0 h\,dy +O(a^4).
\]
Indeed the leading term is \(-U^2 k^3 h\, x^2 F'_a/2\). All constants here refer to the fixed background, vertical functions and \(F\).

Consequently the map from \((\alpha,\beta)\) to \(c(0)\) and the half-rectangle variation functional (the latter evaluated on changes of \(u\) with weight fixed at the background) has derivative \(a^2 J_F I+O(a^4)\). Fix \(a\) small enough that this is invertible with the first diagonal entry nonzero. The implicit function theorem gives an exact smooth curve \(\alpha=\alpha(\beta)\) through the origin with \(c(0)=0\) and nonzero tangent for the other functional. Reflecting as above doubles the latter variation. This gives (I3), and proves the compact invisible deformation whenever (I4)'s independence holds.


## 4. Backgrounds satisfying the local condition, including dense ones

Choose a smooth nonnegative even \(f_*\) of compact support in the upper half-plane, strictly positive on the working rectangle. We will specify it below. Use \(f=\lambda f_*\) for \(0<\lambda<\lambda_*=(\max_{S} Kf_*)^{-1}\) with \(S=\operatorname{supp}f_*\). As in §2 of the main proof this gives \(u>0\) throughout the upper half-plane. By evenness and uniqueness \(t\) is odd in \(x\). In fact \(t_x(0,y)>0\) for all \(y>0\). To see this, \(w_0=u t=xy-G(ft)\) satisfies \((-\Delta+V)w_0=0\), zero data on the axes in the positive quadrant, and \(w_0/(xy)\to1\) there at infinity. The latter holds uniformly by pairing \(x'\) with \(-x'\) in \(G(ft)\). Indeed at large \(|z|\) the difference of the two kernels is \(O(xy/|z|^4)\) since \(G=\frac12\log(1+4yy'/|z-z'|^2)\) and the two squared distances differ by \(4xx'\) in modulus. The weak and strong maximum principles give \(w_0>0\) in the open quadrant. The inward normal derivative is positive at \(x=0,y>0\) by the boundary point lemma. Dividing by \(u\) gives the claim. Thus for each such state there is a rectangle about the vertical interval where \(t_x>0\).

One can simplify (I4) as follows:
\[
 \frac{L_0}{A_0}=3V(0,y)-4U''/U+4r(U'/U+r-1/y),\qquad
 \frac{D_0}{A_0}=U k^4/y .                                               \tag{I8}
\]
For detail differentiate \(\Delta t+2\nabla\log u\cdot\nabla t=0\) in \(x\) at zero. Then \(t_{xxx}=-k''-2u_{xx}k/U-2(U'/U)k'\), so
\(A_{xx}/A_0=3u_{xx}/U+k''/k+2(U'/U)r\) there. Write \(U^2 B'_0=A_0(1/y-U'/U-r)\), differentiate it using \(A_0'/A_0=1/y+U'/U-r\), and insert \(u_{xx}=VU-U''\). This gives (I8).

These functions at fixed \(y\in J\) depend real analytically on \(\lambda\) throughout the stated interval and near zero. Indeed \(u=y-\lambda G f_*\) and \(V=2\pi\lambda f_*/u\). For \(w_0\) on the compact use \((I+G(V\cdot)/(2\pi))w_0=xy\), invertible by the positivity argument of the main proof. The inverse is locally analytic by the operator Neumann series about each parameter. The first derivatives of \(w_0\) have the same dependence by integrating the derivative of \(G\) against this bounded compact source, since the first derivative singularity is locally integrable in area. Higher derivatives follow by moving further derivatives onto the smooth source by parts in the direct logarithm and differentiating the image term, bootstrapping one derivative at a time on interior compacts. This also gives the spatial smoothness used above. All denominators on \(J\) stay positive locally in the parameter.

Write \(U_1(y)=-(G f_*)(iy)\), \(W_1(z)=-G(x f_*)(z)\) with \(x\) inside the integral denoting its integration variable. Then \(U=y+\lambda U_1\), \(w_0=xy+\lambda W_1+O(\lambda^2)\). By (I8), the coefficients of \(\lambda\) in \(L_0/A_0,\ D_0/A_0\), whose constant terms are 0 and 1, are respectively
\[
             \frac{6\pi f_*(0,y)-4U_1''}{y},\qquad
             \frac{4\partial_x W_1(iy)-3U_1}{y}.                        \tag{I9}
\]
Choose \(0<\min J<\max J<H\). To specify a smooth \(f_*\), first consider a unit mass at \(iH\) separated from \(J\), and put \(g(y)=\log((H+y)/(H-y))\). For the two coefficients in (I9) this formal choice gives \(4g''/y,\ 3g/y\). Together with 1 these are linearly independent on \(J\). In fact they are analytic on \((0,H)\), where \(g''/y=4H/(H^2-y^2)^2\) has a double pole and \(g/y\) diverges logarithmically at \(H\). Thus choose three points of the interior of \(J\) where the value matrix is nonsingular. Approximate the unit mass by a smooth even nonnegative bump of unit integral in a sufficiently small disk about \(iH\), and add a sufficiently small positive multiple of a fixed smooth even nonnegative bump strictly positive on the rectangle about \(J\). The two coefficients at the three points converge to those just computed, by separation of the concentrated bump and linearity of (I9). Fix such a **smooth** \(f_*\) with nonsingular coefficient matrix.

It follows that the determinant of evaluations of \(1,L_0/A_0,D_0/A_0\) at these points has a nonzero coefficient of order \(\lambda^2\) at zero, by subtracting 1 in the last column. It is analytic throughout \(0<\lambda<\lambda_*\), hence its zeros there are isolated. This proves the condition of §3 with \(\lambda/\lambda_*\) in any given open subinterval of \((0,1)\). The small-parameter expansion is only a nonidentity test. We may make the deformation in a dense background and keep strict subcriticality. No limiting singular spectrum is used for the actual pair.

## 5. Spatial profiles and the fourth time derivative

Call the path of §3 \(f^\theta\) with \(\theta=\beta\), base \(f^0\). Let \(E(X)\) be a smooth nonnegative compact envelope, at most 1 and equal to 1 on a large interval. Choose two different interior positions \(X_A,X_B\), and a smooth compact bump \(d\) supported in a sufficiently small neighborhood of zero, with \(d(0)=d'(0)=0\), \(d''(0)\ne0\). For instance use \(X^2\) times a smooth function equal to one near zero. Let its two translated supports be disjoint inside the plateau. For a sufficiently small nonzero constant \(\nu\), use as the two initial DOS
\[
       f_{j,0}(X,z)= E(X) f^0(z)+
                  \left[f^{\nu d(X-X_j)}(z)-f^0(z)\right],\quad j=A,B .
\]
On the changed region this is exactly a state of the path. Elsewhere the two launches are identical. All conditions of the main proof hold, and equality of the integrated spectrum is exact by translation of the change. There is a nontrivial local change by (I3) and uniqueness of \(u,V\) given \(f\). Draw the same \(z_i\) for both and use their own conditional quantiles in (1) of the main proof. Thus each finite pair is isospectral. Harmonic equality, current equality, and the all-distance free null follow from (I1),(I2) and the compactness of both potential changes. In particular \(Q=\int y v s f\,dA\) agrees at launch since \(yv\) is harmonic. Equation (L5) now gives agreement of fourth moments since \(\Im z^3\) is harmonic too.

For the kinetic flow \(V\) is a transported scalar. In fact
\[
             V=2\pi H_y(h-vT,z)/y,\qquad V_T+sV_X=0 ,
\]
where the subscript on the cumulative \(H\) denotes differentiation in its first argument. Use \(h_T+s h_X=v\) from the main proof. The smooth spatial inputs give smooth dependence on \(X,T\) to every fixed order by §2 of that proof. At a fixed point the first variation of \(Q\) as a functional of \(V\) is
\[
                       \delta Q=\frac1{2\pi}\int w^2\delta V\,dA.         \tag{I10}
\]
Indeed \(Q=(2\pi)^{-1}\int yv\,V w\,dA\), with \(w=yv-G(V w)/(2\pi)\). Write \(yv=w+G(Vw)/(2\pi)\) in the differentiated integral. By Green symmetry the second term equals \(-(2\pi)^{-1}\int V w\,\delta w\,dA\), canceling the corresponding first term contribution.

At \(X_A,T=0\) the two \(V\)'s agree, \(V_X=0\), and therefore \(V_T=0,\ V_{TT}=s^2 V_{XX}\), by differentiating the transport equation. The difference of \(V_{XX}\) is \(\nu d''(0)\dot V\). By (I10),
\[
     (Q_A-Q_B)_{TT}(X_A,0)
         =\frac{4^4\nu d''(0)}{2\pi}
                    \int u^2 t^4\dot V\,dA\ne0 .
\]
Here \(w=us,\ s=-4t\) and (I3) supplies the sign test. This difference as a function of \(X\) is smooth with compact support, so its second spatial derivative is nonzero on some interval. Equation (1) of [hidden.md](hidden.md) gives
\[
    (I_A-I_B)_{TTTT}(X,0)=4\partial_X^2(Q_A-Q_B)_{TT}(X,0).
\]
The intensity and second time derivative agree at zero, and odd time derivatives vanish there because the initial states are even in \(x\). Indeed reflecting \(x\) and reversing \(T\) preserves the kinetic flow with \(s\) changing sign, by (3) of the main proof. This proves §1 by Taylor expansion.

The obstruction concerns an exterior measurement even augmented with its currents. In a two-dimensional spectrum these data leave the internal conductivity in (I1) undetermined. Direct scattering measurements that resolve the occupied interior distinguish the two profiles already at launch.

