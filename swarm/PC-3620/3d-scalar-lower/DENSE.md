# Period close to the counting limit on a uniform energy grid

**Summary [proved].** One can arrange a cubic side \(s\) in actual midpoint wavelengths and a gap of relative width \(b\) with both \(s/n\) and \(bn\) arbitrarily close to 1. Here \(n\) is the number of steps of the one-dimensional energy grid up to 1. A winding count gives a matching lower bound on the period for this type of grid. The coefficient of \(\delta^2/\log(2/\delta)\) here is very small. The point of the construction is to reduce the period *for a prescribed grid*, even when its bands are exceptionally narrow. I give a continuation lemma for the coordinates of ACTION.md and use cancellation of rounding errors, with weights given by the areas of the slits. A localized energy estimate makes the cancellation effective at individual endpoints.

## 1. Parameters and conclusions [proved]

Fix an integer \(K\ge10^6\) and put
\[
 \eta=1/K,\quad J=K^{200},\quad R=\exp(J^2),\quad
 \ell=e^{-\pi R},\quad D=e^{20R},\quad B_0=e^{30R}.
\]
For this proof let
\[
 \begin{split}
  0<\delta\le e^{-R^2},\qquad L=\log(2/\delta),\qquad
  n=\left\lceil10^4 R L/\delta^2\right\rceil,\quad N=\lceil(1+\eta)n\rceil,\\
  P=2\pi(1+10\eta)n,\qquad \lambda_*=1-1/(2n).
 \end{split}                                                         \tag{G1}
\]
The constructed potential \(q\) will be smooth, real, \(P\)-periodic and bounded in modulus by \(\delta\lambda_*/3\). Below \(1-8\eta/n\), the spectrum of \(-\partial^2+q\) is contained in the intervals
\[
        [j/n-8\eta/n,j/n+8\eta/n],\qquad 0\le j<n .
\]
It meets every one of these intervals and the one for \(j=n\). With \(\rho=1-\sum_{i=1}^3 q(x_i)/\lambda_*\) the component gap containing \(\lambda_*\) has
\[
            |bn-1|\le100\eta,\qquad |s/n-1|\le100\eta,
                  \qquad s=P\sqrt{\lambda_{\rm mid}}/(2\pi).           \tag{G2}
\]

**A necessary period on this grid.** Suppose a real bounded measurable one-dimensional potential of period \(T\), norm at most \(\delta\), has spectrum meeting the indicated intervals and missing the \(n\) points \((j+1/2)/n\), \(0\le j<n\). Then
\[
                        T/(2\pi)\ge (1-10\eta)n .                       \tag{G3}
\]
Indeed take the top \(m=\lfloor n/K\rfloor\) forbidden points. Their energies lie in \([1-\eta,1]\). They are in different components of the resolvent, so there are \(m\) different integer indices of the real multiplier directions by the argument of SEPARABLE.md §3 and example/CERTIFICATE.md §2. At energy \(E\) use the angle of \((u,u'/\sqrt E)\) in the convention there. The change of scale acts by a lift commuting with shifts by \(\pi\), so it preserves the integer index. The angle has derivative \(\sqrt E-q(x)\sin^2\theta/\sqrt E\). Thus the indices lie in an interval of length at most
\[
            \frac T\pi\left(\frac m{2n\sqrt{1-\eta}}+3\delta\right).
\]
This must be at least \(m-1\), which implies (G3) since \(1/m,\delta/\eta<\eta^2\). This statement is specific to the one-dimensional spectral requirements.

Some elementary margins used below follow from
\[
    R^2\le L\le\log n\le 3L,\qquad
    B_0\le n^{.001},\qquad
    K^{1000} \le R^{.001},\qquad
    2^J \le R^{.01}.
\]
For instance take logarithms and use \(J=K^{200}\). Throughout, all gaps in the finite system are open, including ones which are very near one another.

## 2. Continuation at fixed slit areas [proved]

Use the notation \(k,v,I_i,H_i\) and the signed momentum gaps from [ACTION.md](ACTION.md). Use \(\mathcal D\) for their union to avoid collision with the parameter \(D\). Write
\[
 M=\int_{\mathbb R} v=2\sum_i I_i,\quad H(p)=\operatorname{Re} k(p+\mathrm i0).
\]
We will use the positive operator \(\mathcal A=\lim_{y\downarrow0}(1-\mathcal P_y)/y\), where \(\mathcal P_y\) is the Poisson extension from the line. On each open gap \(\mathcal A v=1\), and \(v=0\) on the complement. This determines \(v\) within continuous functions with these data by the maximum argument in ACTION.md §2. It also gives comparison for inequalities in the equation and exterior data. We use here only bounded functions for which an offending positive maximum would be attained. At such a maximum the Poisson difference quotient has strictly positive lower limit unless the function is constant.

**Continuation lemma.** From any system of finitely many gaps one can follow *any* piecewise linear path of the \(H_i\) in the strictly positive, strictly ordered region, keeping the \(I_i\) constant. Here a path has finitely many pieces on a compact time interval. Throughout each piece the absolute velocities of all endpoints are bounded by \(\max|\dot H_i|\).

Indeed the local result and velocity bound are (J3)–(J5). There is a finite uniform bound \(A\) on endpoint magnitudes by the velocity bound. By comparison with the single interval \((-A,A)\),
\[
                 v(p)\le\sqrt{(A^2-p^2)_+}\le A .
\]
The comparison function has equation 1 there, by taking \(\operatorname{Im}(\sqrt{z^2-A^2}-z)\) in the upper half-plane with the root asymptotic to \(z\). Thus the gap lengths have a positive lower bound by preservation of the \(I_i>0\).

The functions \(\operatorname{Im}(k-z)\) and \(\operatorname{Re}(k-z)\) each have Dirichlet integral \(M\) in the upper half-plane. This follows for the first by integration by parts, since the exterior normal derivative is 1 on the gaps. Circular boundaries shrinking about the endpoints contribute zero in the limit by the square-root expansions in (J4), and there is decay at infinity. The second has identical squared gradient. Take any two adjacent signed gaps of lengths at least \(l>0\), distance \(2d\), and with \(H\)-values differing by \(a>0\). Integrate the angular part of the latter Dirichlet integral about the middle of the intervening band. On semicircles of radii \(d<r<d+l\) the boundary difference for \(\operatorname{Re}(k-z)\) is \(a-2r\). Cauchy gives
\[
                       \int_d^{d+l} (a-2r)^2\,\frac{dr}{r}\le\pi M .
\]
The values \(a\) are bounded below on the path, including for the central reflected pair. Thus \(d\) cannot tend to zero. This proves continuation by the ordinary differential equation of ACTION.md §3, since the endpoints remain in a compact subset of their open region.

For endpoint magnitudes at most 2 we will also use
\[
                      \sup_p |H(p)-p|\le (16M)^{1/3}.                  \tag{G4}
\]
Indeed integration of \((k(z)-z)^2\) on the line, closing upwards, gives \(\int(H-p)^2=\int v^2\le 2M\). The function \(H\) is nondecreasing. It is constant on each gap, and on the open bands
\[
           H'(p)=1+\frac1\pi\int\frac{v(t)}{(p-t)^2}\,dt\ge1
\]
by the Cauchy representation in ACTION.md. If \(H(p)-p\) is \(h>0\) it is at least \(h/2\) for the next \(h/2\) units, with the reversed argument for negative signs. This proves (G4).

## 3. The initial slit data [proved]

Choose \(N\) nominal gaps in energy,
\[
          (a_i,b_i)=\left((i-1+\ell/2)/n,(i-\ell/2)/n\right).
\]
Write \(A_i=\sqrt{a_i},B_i=\sqrt{b_i}\), \(c_*=\sqrt{N/n}\le1+\eta\). All statements of this section are **before** moving the endpoints. Put \(i_0=N-\lceil 3D\rceil\). We need
\[
 \begin{split}
 M &\le n^{-.9},\\
 H_1&\ge 1/n,\qquad H_{i+1}-H_i\ge (1-3\eta)/(2n) &&(1\le i<i_0),\\
 H_{i+1}-H_i&\le K^{10}R^2/n &&(i_0\le i<N),\\
 R/(20n^2)&\le I_i\le K^{11}R/n^2 &&
       (A_i\ge 1/(4K),\ i\le i_0).                                  \tag{G5}
 \end{split}
\]
There are extra gaps above the ones needed in (G2). They let us use interior estimates near the energy 1.

### 3.1 Comparison in energy

In the coordinate \(x=np^2\) let \(u\) denote the reference solution from ENERGY.md §2 on the union of the nominal gaps in this coordinate. Thus \(u\) vanishes outside them, \(\mathcal A u=1\) inside, and \(u\) vanishes like a square root at the endpoints. Take
\[
    F(x)=\frac1\pi\operatorname{arcosh}
       \max(1,|\sin\pi x|/\sin(\pi\ell/2)),\qquad
    G=-\pi^{-1}\log\sin(\pi\ell/2)\in [R-1,R].
\]
This is the solution for the infinite array, by the proof of (Q6) of ASYMPTOTIC.md (first two identities with the translated cosine and positive denominator \(\sin(\pi\ell/2)\)). In particular \(\int_0^1 F=G\). We have
\[
  0\le u\le F\le 2R,\qquad |F(x)-F(t)|\le e^{2R}\sqrt{|x-t|},
  \qquad u\ge(1-\eta)F\quad\text{on }[D,N-D].                           \tag{G6}
\]
The first bounds follow by the comparison principle, the explicit formula and \(\operatorname{arcosh}(1+s)\le\sqrt{2s}\) with concavity. For the last choose a \(C^2\) cutoff \(\chi\) supported on \([0,N]\), equal to 1 on \([D,N-D]\), between 0 and 1, with derivative bounds \(100/D,100/D^2\). Use \(10t^3-15t^4+6t^5\) on the rescaled transition intervals. We have \(|\mathcal A\chi|\le100/D\) by symmetrizing the integral at distances below \(D\) and using the size bound farther away. On the gaps,
\[
   \mathcal A(\chi F)\ \le\ 1+
     1000\big(R+e^{2R}+R\log D\big)/D\ \le\ 1+\eta.
\]
Indeed the product error is bounded by the integral of \(|\chi(x)-\chi(t)||F(x)-F(t)|/(\pi(x-t)^2)\). Use the Hölder estimate for distances below 1, the derivative bound on \(\chi\) and \(2R\) up to \(D\), and size bounds beyond. Compare \((1-\eta)\chi F\) with \(u\).

For the mean \(m=2M/\pi\), the argument of (M7) in MOMENTUM.md §3 gives
\[
        0\le m\le\frac{2}{\pi n}\int_0^N\frac{u(x)}x\,dx
                   \le\frac{4R}{\pi n}\log(2N/\ell).
                                                                        \tag{G7}
\]
Indeed the reference solution in unscaled energy \(E\) is \(u(nE)/n\), and the comparison with individual weights \(1/E\) is valid for arbitrary strictly positive edges. Thus \(M\le n^{-.9}\), using \(\log(2N/\ell)\le2\log n\).

### 3.2 Comparison in momentum and slit separation

The function \(f(p)=\operatorname{sgn}(p)u(np^2)/(2n)\) satisfies \(\mathcal A f=p\) on the signed gaps, by (M2). In particular \(v\ge f/c_*\) on the entire line, since \(p\le c_*\) on the gaps. On any nominal gap with \(i-1\ge D,\ i\le N-D\), integration over \(p\) gives
\[
                 I_i\ge (1-\eta)G/(4n^2 c_*^2).
\]
For \(A_i\ge1/(4K)\) the first condition holds. On a positive open band, by integration against \(1/(\pi(p-t)^2)\) and the analytic formula of (M2),
\[
  H'(p)\ge 1+\frac p{c_*}(H_0(np^2)-1)
           \ge\frac p{c_*}H_0(np^2)\qquad (0<p\le c_*),
  \qquad H_0(x)=1+\int_{\mathbb R}\frac{u(t)}{\pi(x-t)^2}\,dt .
\]
Indeed integration by parts in the Cauchy integral of \(f'\) gives minus the integral of \(f\) against this kernel. In the \(x\)-coordinate, a band from \(i-\ell/2\) to \(i+\ell/2\) with \(2D+1\le i\le N-2D-1\) has
\[
             \int_{i-\ell/2}^{i+\ell/2} H_0(x)\,dx\ge 1-2\eta .
\]
With \(F\) replacing \(u\), the integral is exactly 1. The integrand becomes \(1-\mathcal A F\), zero on the open gaps and with mean 1 by periodicity of the Poisson extension. The boundary derivative is integrable by the square-root expansion of the explicit analytic expression in (Q6), justifying the limit of the means. Alternatively, on the band the integrand is \(|\cos\pi x|/\sqrt{\sin^2(\pi\ell/2)-\sin^2(\pi x)}\) and integrates directly. Now use (G6) and bound the lost integral from outside \([D,N-D]\) pointwise by \(4R/D\). Changing back gives the lower spacing in (G5) since \((1-2\eta)/c_*\ge1-3\eta\). For \(i<2D+1\), use \(H'\ge1\) and the band width in momentum at least \(\ell/(2\sqrt{(2D+2)n})>1/n\). Also \(H(0)=0\) and \(H_1\ge\sqrt{\ell/(2n)}>1/n\).

### 3.3 Local upper bound and the top edge

Set \(U(x)=\sqrt n\,v(\sqrt{x/n})\) at positive \(x\), extended by zero on \(x\le0\). On the scaled gaps, by the derivation of (Q5) for arbitrary positive disjoint cuts,
\[
   \mathcal A U(x)\le \frac1{2\sqrt x}+\frac{nm}{4x^{3/2}}
             \le K^2/\sqrt n\qquad(x\ge n/(32K^2)).
\]
We use \(U\le 2\sqrt n\) by §2. For \(x_0\ge n/(16K^2)\), compare with
\[
     \frac{K^8}{\sqrt n}F(x)+ K^6\sqrt n\,
          b((x-x_0)/n),\qquad b(t)=t^2/(1+t^2).
\]
The second term dominates \(2\sqrt n\) for \(|x-x_0|\ge n/(32K^2)\), and its \(\mathcal A\) has magnitude at most \(K^6/\sqrt n\), using the harmonic extension \(1-\operatorname{Re}(1-\mathrm i z)^{-1}\) of \(b\). Inside, the sum has \(\mathcal A\) greater than the upper bound for \(U\) on the gaps. Comparison at \(x_0\) therefore gives
\[
                      v(p)\le 2K^8R/n\qquad(p\ge1/(4K)).
\]
This proves the upper area bound by \(B_i-A_i\le 2K/n\).

For \(i\ge i_0,\ i<N\), let \(s=\sqrt{(i-1)/n}\), \(t=\sqrt{(i+1)/n}\). Both are in bands and \(0<t-s\le2/n\). We have \(H_{i+1}-H_i\le H(t)-H(s)\). In the difference of the Cauchy integrals for \(H(p)-p\), the region \(|y-s|\le 5/n\) costs at most
\[
             8K^8 R\log(60/\ell)/n
\]
by the bound on \(v\) and distances at least \(\ell/(6n)\) of \(s,t\) from its support. Outside this region the kernel difference before division by \(\pi\) has magnitude at most \(4/(n|y-s|^2)\). For \(y\ge1/(4K)\) this costs at most \(10K^8 R/n\) after integration, and the rest costs at most \(20M/n\). This proves the last needed spacing estimate in (G5).

## 4. Balanced rounding and the velocity equation [proved]

In units of \(\pi/P\) write \(t_i=PH_i/\pi\) for the nominal positions. Up to \(i_0\) we have \(t_1>1\) and consecutive spacings at least \(1+5\eta\) by (G5), since \((1+10\eta)(1-3\eta)>1+5\eta\). Partition these indices into consecutive blocks of length \(B=\lceil R^{1/10}\rceil\), with the last possibly shorter. We can choose strictly increasing positive integers \(m_i\) with
\[
        |m_i-t_i|\le1,\quad
        \left|\sum_{\text{block}} I_i (m_i-t_i)\right|
                      \le(2K+2)\max_{\text{block}} I_i                 \tag{G8}
\]
on every block. Within a block take \(c_i\) equal to the minimum of 1 and the index distance to the nearer end divided by \(K\). Vary \(\theta\) from 0 to 1 and round to \(\lfloor t_i+c_i\theta\rfloor\), resolving simultaneous unit jumps one at a time. The arguments of consecutive floors are separated by strictly more than 1, so the order holds even when resolving ties. Across blocks both end coefficients are zero. The sum in (G8) begins nonpositive, increases in steps at most \(\max I_i\), and ends at least \(-2K\max I_i\) since all but at most \(2K\) indices have \(c_i=1\). This proves (G8).

Use two paths, each linear in slit positions over unit time and with the areas fixed.

1. Move \(H_i\) up to \(i_0\) to \(\pi m_i/P\), translating all the later positions by the change at \(i_0\). All the displacements are bounded by \(1/n\).
2. Keep those first \(i_0\) positions fixed and move the others to \(\pi(m_{i_0}+i-i_0)/P\). All these displacements are at most \(B_0/n\) by the upper spacing in (G5) and \(N-i_0\le4D\).

Both paths are strictly ordered and positive. Thus §2 applies, all endpoints remain of magnitude at most 2 and the total change in any momentum endpoint is at most \((1+B_0)/n\). Now all frequencies are integer multiples of \(2\pi/P\) by (J2), so we have the desired period. Sections 5–6 will give much better bounds on the motion up to the \(n\)-th gap.

**Velocity equation.** At any time use the current \(v,H,\mathcal D\). Put \(f=n\dot H_i\) on a positive gap and extend by odd reflection to negative gaps, including limits at endpoints. Let \(w\) be the boundary imaginary part of the primitive of \(\dot k\) in ACTION.md §2. Define \(r=-n w/v\) on the gaps, extended by continuity to their closures. By (J4) and the zero area velocities, \(r\) is smooth up to the two ends on each closed gap and has value \(n\) times endpoint velocity there. By (J5)'s proof \(|r|\le\|f\|_\infty\). We have
\[
    r+\mathcal L r=f,\qquad
    \mathcal L r(p)=\frac1\pi\,\operatorname{pv}\!
                  \int_{\mathcal D}\frac{(r(p)-r(t))v(t)}{(p-t)^2}\,dt .
                                                                        \tag{G9}
\]
Indeed, \(\mathcal A(vr)=f\) and \(\mathcal A v=1\) on the open gaps by the normal derivatives of the two harmonic functions. Subtract \(r\) times the second equation from the first, using the Poisson kernel and its limit. The principal value of the linear part exists since
\[
        \frac1\pi\operatorname{pv}\int\frac{v(t)}{p-t}\,dt=p-H(p),
 \qquad \mathcal L\big((p-p_0)^2\big)=2(p-p_0)(p-H(p))-M/\pi .           \tag{G10}
\]
These follow from the Cauchy representation and expansion of the square. In the first integral, local subtraction of \(v(p)\) is justified by Hölder continuity of exponent \(1/2\) across the endpoints, giving the same limit with Poisson regularization. The quadratic Taylor remainder is integrable without a principal value. These arguments extend (G9) to the endpoints, with a continuous limit on each closed gap. They also allow integration against \(g(p)v(p)\,dp\) for a Lipschitz test \(g\), by deleting \(|p-t|<\epsilon\) then passing to the limit. For fixed data the truncated integrals are uniformly bounded by the same Taylor and Hölder estimates. Symmetrizing gives the kernel term with numerator \((g(p)-g(t))(r(p)-r(t))v(p)v(t)\) and factor \(1/(2\pi)\). Only \(\mathcal D\) is needed as integration domain in both variables.

## 5. Motion from the tail and local control in the first move [proved]

For the second move \(f\) vanishes within \(\eta/4\) of any current \(p_0\) in the first \(n\) positive closed gaps. This follows from the unused buffer, since the nominal start of gap \(i_0+1\) is above \(1+.4\eta\) in momentum and \((1+B_0)/n<\eta/100\). Compare each of \(r,-r\) with the barrier
\[
                100 K^2 B_0\big((p-p_0)^2+100 M^{1/3}\big).
\]
By (G4) and (G10) its image under \(1+\mathcal L\) is at least \(100K^2B_0(p-p_0)^2\), which dominates \(|f|\) everywhere. At a positive maximum of the difference on the closed gaps the image of the difference would be positive, including at an endpoint. Hence at \(p_0\), \(|r|\le10^4 K^2 B_0 M^{1/3}<\eta\).

In the first move \(|r|\le1\). We claim
\[
     |r(p_0)|\le\eta\qquad
       (p_0\in\overline{\mathcal D},\quad \eta\le p_0\le1+\eta/10).       \tag{G11}
\]
Suppose the positive bound fails and maximize
\(r(p)-K^4(p-p_0)^2\) over all the signed closed gaps, at \(x\). Then
\[
        |x-p_0|\le 1/K^2,\qquad r(x)>\eta .
\]
The deficit \(g(t)=r(x)-r(t)+K^4((t-p_0)^2-(x-p_0)^2)\) is nonnegative, with
\[
                    \frac1\pi\int\frac{g(t)v(t)}{(x-t)^2}\,dt\le3.        \tag{G12}
\]
This follows from (G9)–(G10) as \(|f|,|r|\le1\) and \(K^4(8(16M)^{1/3}+M/\pi)<1\). At an endpoint the one-sided integral is finite since \(v\) vanishes like a square root. At an interior maximum the linear term of \(g\) vanishes.

Use local coordinates and measure
\[
  y=n(p-x),\qquad d\nu(y)=\frac{n^2}{R}v(p)\,dp,\qquad
  Q=\frac{n}{10K},\qquad T=R/K^{10}.
\]
On \(|y|\le Q\) any meeting gap has nominal left endpoint \(A_i\ge1/(4K)\) and \(i\le i_0\), since the displacements in this move are at most \(1/n\) and the nominal positive gap lengths are at most \(1/\sqrt n\). The first of the last \(B\) indices before \(i_0\) also lies above this neighborhood, by the buffer. In these coordinates
\[
 \begin{array}{ll}
 \nu(\text{one such full gap})\in[1/20,K^{11}],&
                  \text{its length is at most }K^2,\\
 \nu(I)\le K^{13}|I| & (I\subset[-Q,Q],\ |I|\ge1),\\
 \nu([-T,T])\ge T/K^3,\qquad& \nu(\mathbb R)\le n^{1.1}.
 \end{array}                                                           \tag{G13}
\]
Indeed use (G5) and preservation of the individual areas. Any interval of length \(s\ge1\) meets at most \(4(s+2)+2\) gaps, by enlarging by 1 on either side in \(y\) and mapping nominal momentum back to \(np^2\). For the lower bound, shrink \([-T,T]\) by 1 at either end. The image under \(np^2\) has length at least \((2T-2)/K\) since \(p\ge\eta/2\), so at least \(T/K\) nominal unit cells map back entirely into the shrunk interval. The total bound follows from \(M\le n^{-.9}\).

By (G12) the \(\nu\)-mass in \([-T,T]\) with \(g>1/(4K)\) is at most \(12\pi K T^2/R\), hence a fraction at most \(12\pi/K^6\). The variation of \(K^4(p-p_0)^2\) from its value at \(x\) there is less than \(1/(4K)\) by \(T/n\le R/n\). Thus \(r\ge1/(2K)\) on at least half the mass of this interval. For any cutoff \(\chi=1\) on \([-T,T]\) we get
\[
                         \int(\chi r)^2\,d\nu\ge R/K^{17}.             \tag{G14}
\]
Here and below the functions of momentum in rescaled integrals are composed with \(p=x+y/n\).

## 6. Local energy and cancellation [proved]

For \(W_0=R\,2^J\le R^{1.01}\) use the cutoff
\[
 \chi(y)=\max\big(0,1-J^{-1}\log_2(\max(1,|y|/R))\big),\qquad z=\chi r .
\]
Test (G9) with \(\chi^2 r\) and use the symmetric form described there in the new coordinates. Write primes in the following display for evaluation at the other variable \(y'\). Since
\((\chi^2 r-\chi'^2 r')(r-r')=(z-z')^2-rr'(\chi-\chi')^2\),
\[
 \begin{split}
 A&=\int z^2 d\nu+\frac R{2\pi}\iint
                    \frac{(z-z')^2}{(y-y')^2}d\nu\,d\nu'\\
  &\le\int f\chi z\,d\nu+\frac R{2\pi}\iint
                    \frac{(\chi-\chi')^2}{(y-y')^2}d\nu\,d\nu'.          \tag{G15}
 \end{split}
\]

The **bare** double integral in the last line is at most \(K^{35}/J\). Here are details using only (G13). Partition \([-Q,Q]\) into \(|y|\le R\) and \(2^{i-1}R<|y|\le2^i R\), \(i\ge1\), intersected with this interval. With \(d_i=2^i R\) and the central part indexed 0, part \(i\) has mass at most \(2K^{13}d_i\). For \(j=i,i+1\), the quotient \(|\chi-\chi'|/|y-y'|\) is bounded by \(4/(Jd_i)\) on parts \(i,j\), by taking differences first in \(|y|\). If \(j\ge i+2\), it is at most \(4(j-i+1)/(Jd_j)\) by separation and the definition of \(\chi\). Only \(i\le J\) contribute for \(i\le j\). Thus the cost within the interval is bounded by
\[
    256 K^{26}(J+1)J^{-2}
                    \sum_{a\ge0}2^{-a}(a+1)^2 < K^{30}/J .
\]
If one point lies outside \([-Q,Q]\) the other must be in \([-W_0,W_0]\) for a nonzero contribution. Their distance is at least \(Q/2\). The cost here is at most \(16K^{13}W_0 n^{1.1}/Q^2<1/J\), proving the bound.

To estimate the first term on the right of (G15), take all full rounding blocks that meet the support of \(\chi\) in a gap. They are entirely within \([-2W_0,2W_0]\), since their diameter is at most \(K^3 B\). In detail, the \(np^2\)-length of the nominal block is at most \(B\), momentum throughout it is at least \(1/(4K)\) by the margins in §5, and the scaled endpoint motions are at most 1. No final short block can occur here. Their total mass is at most \(K^{15} W_0\) by (G13). For each such block \(C\) (the union of its current gaps), use \(\nu\)-averages denoted with a bar and subscript \(C\). By (G8) and (G13)
\[
            \nu(C)\ge B/20,\qquad |\bar f_C|\le K^{14}/B .
\]
In fact \(f_i=(n\pi/P)(m_i-t_i)\) on these gaps. Thus only the *original* weights are needed in the rounding.

Replace \(\chi\) in the linear term \(\int f\chi z\,d\nu\) by its value at one point of each block, with error at most \(2K^{18}W_0 B/R\) by its Lipschitz bound \(2/R\). Replace \(z\) on each block by \(\bar z_C\). The resulting term has magnitude at most \(K^{29}W_0/B\), since \(|z|\le1\). The squared error in the second replacement satisfies
\[
 \sum_C\int_C|z-\bar z_C|^2d\nu
 \le\sum_C \frac{K^6 B^2}{2\nu(C)}
      \iint_{C^2}\frac{(z-z')^2}{(y-y')^2}d\nu\,d\nu'
 \le K^8 (B/R)A .
\]
Consequently the error in the linear term from this replacement is at most
\((K^{23} W_0 BA/R)^{1/2}\le A/2+K^{23}W_0 B/R\) by Cauchy. It follows that
\[
           A\le A/2+K^{30}W_0(B/R+1/B)+R K^{35}/J
                    < A/2+R/K^{100}.
\]
For the last inequality use \(W_0\le R^{1.01}\), \(R^{.1}\le B\le2R^{.1}\), \(K^{1000}\le R^{.001}\), \(J=K^{200}\). This contradicts (G14). The same argument applies with \((-r,-f)\) since all block mean bounds are absolute. This completes the proof of (G11).

## 7. Size of the potential and the gap [proved]

For the first \(n\) gaps, at every time of the first move an endpoint \(p\) satisfies \(0<p\le1+\eta/10\). Thus \(|(p^2)^{\displaystyle\cdot}|\le3\eta/n\) by (G11) for \(p\ge\eta\) and \(|r|\le1\) below \(\eta\). For the second move we have the same estimate by §5. Each energy endpoint has therefore moved by at most \(6\eta/n\). The band endpoints originally within \(\ell/(2n)\) of \(j/n\) are now within \(8\eta/n\) for \(0\le j<n\), and the lower endpoint \(b_n\) is within \(8\eta/n\) of 1.

Choose uniform linear phase. The quantities in (M1) of MOMENTUM.md satisfy
\[
                      0\le m<.001\delta,\qquad V\le10 R/n .
\]
Indeed the mean stays fixed and (G7) gives the first bound by (G1) and \(\log n\le3L\). For the initial \(V\), \(4\int u/(\pi n^2)\le 4NG/(\pi n^2)\le2R/n\) by (G6). For the moment \(\int p^2 v(p)\,dp\) the changes over both moves are bounded in sum by \(4(1+B_0)M/n\) by the primitive estimate in (M7), with \(|p|\le2\). Thus (M3) gives the claimed bound on \(V\), since the extra cost is at most \(m^2+32(1+B_0)M/(\pi n)\).

Apply (M9) with the factor \(2\) **under** the square root increased to 3. Indeed \(b_N+\sum_i(b_i-a_i)\le2b_N\le3\) by disjointness and the endpoint motion. Thus \(6W\pm F\) can be used in place of \(4W\pm F\) in (M8), with the notation of that proof. For \(u_*=.32\delta,\ t=nu_*/(10R)\), the probability bound for \(\|q-m/2\|_\infty\ge u_*+m/2\) becomes at most
\[
   2\left(1+P\sqrt{3t(u_*+m)}\right)e^{-nu_*^2/(20R)}<1 .
\]
Indeed the prefactor is \(\le e^{6L}\) since \(P<7n,\ t<n\) and \(\log n\le3L\), while \(nu_*^2/(20R)\ge51.2 L\). This yields the required phase and \(\|q\|_\infty<.321\delta\).

By (4) of NOTES.md the spectrum is confined to the closed allowed bands. Each such band is filled. For an interior energy \(z>0\) use the polynomials in (6) of that file and the solution
\[
    |F(z,x)|^{1/2}
       \exp\left(\mathrm i\sqrt{R(z)}\int_0^x \frac{dt}{F(z,t)}\right).
\]
Here \(F\) has constant sign and is bounded away from zero, \(R(z)>0\), and direct differentiation uses (6). The solution has magnitude bounded above and below, with bounded derivative. A smooth cutoff on expanding scales gives approximate eigenvectors. Closure includes the endpoints.

In the tensor sum, a spectral triple has sum outside the open interval about \(\lambda_*\) of radius \((.5-24\eta)/n\). Indeed either one term is at least \(b_n\) and the others nonnegative, or all terms are within \(8\eta/n\) of grid points. Thus the pencil has a gap of radius at least \((.5-24\eta)/((1+\delta)n)\) about \(\lambda_*\), by NOTES.md §6. To see its extent, use \(E=b_{n-1}\) and \(E=b_n\), both spectral points of the tensor sum by adding two zeros. For the pencil operator \(T\), testing with \(\rho^{1/2}\) times unit approximate eigenvectors for this sum gives
\[
            \operatorname{dist}(E,\sigma(T))
                        \le\frac{\delta}{1-\delta}|E-\lambda_*|.
\]
Indeed the extra residual before conjugation is \((E-\lambda_*)(1-\rho)\) times the vector. Thus there are spectral points on opposite sides at distances at most \((.5+10\eta)/n\) from \(\lambda_*\). The lower endpoint is positive. Consequently \(1-2/n\le\lambda_{\rm mid}\le1+1/n\), and dividing the two-sided length bounds by the midpoint gives (G2) together with (G1).

## 8. Audit

**Numerical.** scripts/dense_period.py and its matching output test the area argument, arc estimate, velocity equation in weak form, completed square, spacing and mass comparisons, balanced rounding including simultaneous jumps, a discrete version of the averaging, the cutoff energy and the final power margins. In the weak equation I used test functions and quadrature over both signs of momentum. The scaled errors for 2, 4 and 9 gaps were below \(5\cdot 10^{-8}\). The small examples use much wider bands and modest scales to be computable. They test ingredients only.

**Dependencies [proved as used].** The cited numbered identities and their derivations in the other files suffice. The comparison and continuation arguments here use elementary calculus, the Poisson formula and finite-dimensional ordinary differential equations. No global inverse theorem about the slit map is assumed.

**Limitation [heuristic].** Pointwise nearest rounding alone gives order \(1/n\) errors in the energy endpoints. At period \(2\pi n\) that bound allows a substantial fraction of a step, enough to spoil a triple sum. In this proof forcing cancellation through large slit areas makes the variance estimate expensive. I have no near-counting-limit construction that also attains the better coefficients in NOTES.md.
