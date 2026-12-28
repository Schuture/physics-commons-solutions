# A microscopic control on the stationary current calculation

**Proved and refuted, scope.** This is a separate classical integrable gas. The exact hard-rod rate and its Maxwell fourth coefficient are available from [Mondal, Mukherjee & Kundu, (43), (50)–(52) and App. B](https://arxiv.org/pdf/2610.03180). We derive the needed formulas directly below. The point of the test is the **comparison with the flowing sign** of [Myers, Bhaseen, Harris & Doyon, (14), (17), (24) and App. D](https://scipost.org/10.21468/SciPostPhys.8.1.007/pdf), the stationary rule of the same type as (22). For a homogeneous equilibrium gas at occupied fraction \(1/3\) the two fourth derivatives of the limiting generators even have **opposite signs**. In particular a general identification of the flowing sign prescription with the microscopic stationary current generator fails in this example. This gives an independent reason to separate the stationary variational control [U](unpaired.md) from \(f_{\rm dyn}\) in the quench problem. The proof for the LL slope does not rely on the rod example.

## 1. Predictions

Use equal masses, rod length \(a>0\), and Poisson intensity \(R\) per free length. A rod's velocity has an even Gaussian density \(\phi\) of variance \(\sigma^2>0\), independently of positions. Define
\[
 f(v)=R\phi(v),\quad A=\int |v|f(v)\,dv,\quad
 r=aR,\quad h=(1+r)^{-1},\quad d=Rh.
\]
Here \(d\) is the number per physical length. Count net particles transferred from left to right at the fixed origin. Write \(G\) for the limiting microscopic log moment per time, \(F\) for the stationary BFT flow prediction, and \(F_0\) for fixing the sign to \(\operatorname{sgn}v\) throughout the tilt. The derivatives below are taken **after** the limit in \(G\). All three generators are even, with second derivative \(Ah^2\), and
\[
 \boxed{\begin{aligned}
 F_0^{(4)}(0)&=Ah^6(1-2r-3r^2),\\
 F^{(4)}(0)&=Ah^6(1-2r-3r^2+6r^2/\pi),\\
 G^{(4)}(0)&=Ah^6(1-2r-3r^2+12r^2/\pi).
 \end{aligned}}                                                       \tag{M1}
\]
At \(r=1/2\), i.e. \(ad=1/3\), the two last brackets are \(-3/4+3/(2\pi)<0\) and \(-3/4+3/\pi>0\). The value for \(G\) agrees with (51) of the first reference at \(\varphi_0=R,\ T_0=\sigma^2\). The middle line solves the BFT flow itself. In particular we never set the derivative of an integral of a sign step to zero. When the zero moves, the boundary terms of the two half-line integrals of a sign generally **add**.

## 2. The microscopic generator

Start with a marked Poisson gas in free coordinates with intensity \(dy\,f(v)dv\). Order its centers \(y_i\) with \(y_0<0<y_1\) and take the physical centers \(x_i=y_i+a i\). Evolve the point gas freely, continuously exchanging ranks at crossings. At each time the ordered \(x_i(t)=y_{(i)}(t)+ai\) have free motion between contacts and exchange velocities at contact. This is exactly the mechanics of equal rods. The signed rank at a moving observation point is well defined in infinite volume. Only finitely many straight trajectories cross any fixed bounded space-time rectangle almost surely, by the finite first velocity moment. The crossing count from the initial origin to a final point determines the final numbering. Simultaneous triple collisions have probability zero by absolute continuity and countability.

This choice of origin samples the free portion of a stationary renewal gas. To verify its use in equilibrium, consider gaps of law \(a+\operatorname{Exp}(R)\) between physical centers. The translation-invariant origin lies uniformly in a length-biased such gap, with independent ordinary gaps on both sides. This construction is stationary since averaging a bounded configuration test over an ordinary gap and dividing by the mean gap is invariant under translation. Indeed the two changes to the integral at its ends have equal expectations by the identical law seen from successive centers. Split the straddling gap into a free length and the last \(a\). Conditionally on being in the free length, the distances to its two ends are independent exponentials of rate \(R\), by size bias and uniform splitting. This is exactly the construction above. Conditionally on being in the last \(a\), the free length has its ordinary exponential law and the origin is uniform in the last \(a\). Obtain this second construction by inserting an independent marked point at free position 0 with index 1, increasing all old positive indices by 1, then translating all physical positions to the left by an independent uniform distance in \([0,a]\). Indeed the new right center is at distance \(a\) before translation and the left one has exponential distance. At each time the new ordered free positions satisfy
\[
 y_{(i-1)}(t)\le y'_{(i)}(t)\le y_{(i)}(t)
\]
by insertion, with numbering fixed by the unchanged far-left ranks, equivalently by the signed crossing counts. Therefore the new physical center of rank \(i\) lies between the old centers of ranks \(i-1\) and \(i\) after including the translation. The transfer counts differ by at most one. This proves that both choices give the same scaled generator. These are the infinite-volume equilibrium positions for rods (uniform allowed positions with a pressure weight on total length give independent exponential free gaps). The Maxwell velocity law is unchanged by collisions exchanging velocities.

For the first construction let \(Q_T(u)\) be the net point transfer from 0 to the ray \(uT\), counting left particles ending to its right minus right particles ending to its left. Its two contributions are independent Poisson variables by disjoint initial sets, with means \(T\int (v-u)_+ f(v)\,dv\) and \(T\int (u-v)_+ f(v)\,dv\). Thus its exact log moment per time is
\[
 L(u,z)=\int(v-u)b_{u,z}(v)\,dv,\qquad
 b_{u,z}=f(v)S_u(v)(e^{z S_u(v)}-1),\qquad S_u(v)=\operatorname{sgn}(v-u).
\]
For the rod count \(J_T\), at an integer threshold \(m\),
\[
 \{J_T\ge m\}=\{x_{1-m}(T)>0\}
             =\{Q_T(a(m-1)/T)\ge m\}.                                \tag{M2}
\]
Ties have zero probability. Hence the rate at current \(j\) is
\[
 I(j)=\max_z\{zj-L(aj,z)\}.
\]
For details, take \(m/T\to j>0\) in (M2). The Poisson means per time converge to the two strictly positive ray intensities, with mean difference \(-Raj<j\). Exponential Markov at the maximizing \(z>0\) gives the upper bound. The matching lower bound follows by exponential tilting to a mean \(j+\epsilon\), concentrating within \(\epsilon/2\) by the Poisson variance estimate and then taking \(\epsilon\downarrow0\). The negative tail follows from reflection of the Poisson differences and the complementary inequality in (M2). The rounding by one gives the same limiting rates. The maximizer is unique and analytic in \(j\) by \(L_{zz}>0\), analyticity of the Gaussian integrals and the two infinite limits of \(L_z\). Also
\[
 I'(j)=z-a L_u(aj,z)=z+a\int b_{aj,z}(v)\,dv ,
\]
so \(I\) increases strictly on the positive axis and is even. Subtracting the two tail probabilities at the ends of an interval gives the local lower bound at any \(j\ne0\) by this strict increase in \(|j|\). Concentration gives it at zero. Tails are exponentially negligible for any fixed moment by (M2), since large positive thresholds can be bounded by the positive point counts at \(u=0\), and similarly on the negative side. This proves
\(G(\lambda)=\sup_j\{\lambda j-I(j)\}\)
by taking finite partitions on compacts and then removing the tail. In fact \(I\) has superlinear growth by the same Poisson bound.

At zero \(I''=(1+aR)^2/A>0\) by differentiation of \(j=L_z(aj,z)\). Thus at small \(\lambda\) the unique optimizer is analytic and near zero by strictness and superlinear growth. With \(u=aj\), the stationary equations and value become
\[
 \begin{split}
 z&=\lambda-a\int b_{u,z}(v)\,dv,\qquad
 j=\frac{\int v f(v)e^{z S_u(v)}\,dv}{1+a\int f(v)e^{z S_u(v)}\,dv},\\
 G(\lambda)&=\int v b_{u,z}(v)\,dv,\qquad u=aG'(\lambda).
 \end{split}                                                          \tag{M3}
\]
In particular the sign in this microscopic solution is taken at the **final** velocity zero for the tilted state and applied to the whole integrated tilt.

## 3. The actual BFT path

In the conventions of the second reference, absorb \(1/(2\pi)\) into the occupation density \(f_s\) at field \(s\). Hard rods have Boltzmann statistics, constant scattering kernel \(-a\), and bare derivatives \(1,v\). The dressed versions are \(h_s=1/(1+a\int f_s)\) and \(v-a j_s\), with \(j_s=h_s\int v f_s\). The stationary prescription is
\[
 \partial_s f_s(v)=f_s(v)h_s S_{a j_s}(v),\quad f_0=f,\qquad
 F(\lambda)=\int_0^\lambda j_s\,ds .
\]
It follows by differentiating the quotient that
\[
 j'_s=h_s^2\int |v-a j_s| f_s(v)\,dv>0.
\]
The derivatives under the integrals follow by dominated convergence since \(f_s\le e^{|s|} f\). For local well-posedness use the log shift of \(f_s/f\), integrated in field from the indicated sign. On a bounded ball of shifts this update contracts for a short interval in the uniform-in-time weighted \(L^1(f(v)(1+|v|)dv)\) metric. Indeed \(h_s,j_s\) are Lipschitz therein and the changed sign costs the length between the two zeros times a local supremum of the weight. The ball with this metric is complete as in §1 of [global-sign.md](global-sign.md). This also gives continuity of \(j'_s\) and
\(a j_s=b s+O(s^2)\), \(b=aAh^2>0\).

For ordinary one-sided derivatives one can also see analyticity by using \(u=a j_s\) as independent variable at \(s\ge0\). Let \(z(u)=\int_0^{s(u)} h_t\,dt\). Then
\[
 f_s(v)=f(v)
 \begin{cases}
 e^{-z(u)},&v<0,\\
 e^{2z(v)-z(u)},&0<v<u,\\
 e^{z(u)},&v>u .
 \end{cases}
\]
The two functions \(B_i(u)=\int_0^u v^i f(v)e^{2z(v)}\,dv\), \(i=0,1\), along with \(z,s\), solve a regular analytic ODE starting at zero. Indeed \(s'=1/(a h_s^2\int |v-u| f_s)\), \(z'=h_s s'\), \(B_i'=u^i f(u)e^{2z(u)}\), and both denominators are analytic functions of these variables by the displayed split, nonzero at zero. Reflection supplies the other side. Thus matching through fourth degree below gives ordinary derivatives through order four.

Write \(z=\int_0^\lambda h_s ds\) and \(b_{\rm path}(v)=\int_0^\lambda h_s f_s(v)\,ds\). Then \(z=\lambda-a\int b_{\rm path}\), \(F=\int v b_{\rm path}\), as follows by direct integration. With no sign switch, the same relations hold with \(b_{\rm path}=b_{0,z}\). Consequently
\[
 z_0+a R\sinh z_0=\lambda,\qquad F_0(\lambda)=A(\cosh z_0-1).
\]
The first line of (M1) follows by series inversion.

## 4. A common subtraction

For either \(G\) or \(F\) put \(D=b_{\rm new}-b_{0,z}\), with the new pressure evaluated at its own \(z\), and let \(\bar f\) be the secant derivative of \(b_{0,\cdot}\) between \(z_0,z\). Subtracting the scalar equations for \(z\) and transposing gives exactly
\[
 G-F_0\quad\text{or}\quad F-F_0
     =\int \left(v-\frac{a\int y\bar f(y)dy}{1+a\int\bar f(y)dy}\right)
                 D(v)\,dv .                                           \tag{M4}
\]
For \(\lambda>0\) both paths have \(z=h\lambda+O(\lambda^2)\) and sign changes only on \(0<v<b\lambda+O(\lambda^2)\). For (M3), use \(G''(0)=Ah^2\) from §2. The fraction in (M4) is \(b\lambda+O(\lambda^2)\) by expanding \(f(v)e^{S_0 z}\) in the secant.

At \(v=b\lambda x,\ 0<x<1\), the leading \(D\) for (M3) is \(-f(0)h^2\lambda^2\) since the whole integrated tilt changes sign. For the BFT path it is \(-f(0)h^2\lambda^2(1-x)^2\). Indeed the switch occurs at \(s=\lambda x+O(\lambda^2)\), after which the log shift differs from the unswitched one by \(-2h(s-\lambda x)+O(\lambda^2)\). Integrating the difference against \(h_s ds\) gives the result. The errors in \(D\) are \(O(\lambda^3)\) except within \(O(\lambda^2)\) of the endpoint, where the bound \(O(\lambda^2)\) suffices. Hence the fourth-power coefficients over \(F_0\) are respectively
\[
 f(0) h^2 b^2\int_0^1(1-x)\,dx,\qquad
 f(0) h^2 b^2\int_0^1(1-x)^3\,dx .
\]
Multiplication by \(4!\), evenness and \(A f(0)=R^2/\pi\) give (M1). The current derivative enters twice, in the movement of the sign and in the response of the other velocities. The two different factors \(1/2,1/4\) provide a microscopic test of exactly the distinction used for the quench.

## 5. Two checks independent of the strip subtraction

**An ordinary derivative check.** For the flowing sign set \(u=a j_s\), \(B=\int|v-u|f_s\), \(M_s=\int S_u f_s\). Then \(j'_s=h_s^2 B\) and
\[
 h'_s=-a h_s^3 M_s,\qquad
 B'=h_s j_s-u'M_s,\qquad
 M'_s=h_s\int f_s-2u'f_s(u).
\]
The last identity uses the boundary contributions with the same sign. The explicit solution in §3 is continuous at \(v=u\), so these identities follow by splitting at the zero or differentiating an integral with moving endpoints. At \(s=0\), \(M_0=j_0=0,\ M'_0=hR-2a h^2 A f(0)\). Thus
\[
 F^{(4)}(0)=j'''_0
     =A h^5-3a A h^4 M'_0
     =A h^5(1-3r)+6a^2 h^6 A^2 f(0),
\]
the middle line of (M1).

**A global check.** In fact \(G(\lambda)>F(\lambda)\) for all nonzero real \(\lambda\). For \(\lambda>0\) the flow exists up to any finite field by the bound \(f_s\le e^{|s|} f\) and the local construction. Write \(z,b_{\rm path}\) as in §3. Then
\[
 f(v)(1-e^{-z})\le b_{\rm path}(v)\le f(v)(e^z-1).
\]
This follows by using accumulated tilt \(\int_0^s h_tdt\) as variable, in which the log shift has slope \(\pm1\). Both bounds are strict on \(0<v<a j_\lambda\) since a switch happens strictly within the tilt interval there.

Choose \(j\) solving \(j=L_z(aj,z)\) at this prescribed \(z\). This is possible and unique since \(L_z(u,z)=\int (v-u)f(v)e^{z S_u(v)}dv\) is continuous, strictly decreasing from positive to negative infinity as \(u\) increases. Then \(I(j)=zj-L(aj,z)\) and
\[
 G(\lambda)\ge (\lambda-z)j+L(aj,z)>
  aj\int b_{\rm path}(v)dv+\int(v-aj)b_{\rm path}(v)dv=F(\lambda).
\]
The strict inequality uses the maximizing endpoint of the displayed bounds for each sign of \(v-aj\), with a positive-measure strip of strict gain. Reflection gives negative fields. Thus the exact rate itself gives a global certificate of the discrepancy, while the derivative calculation localizes it to the fourth order.
