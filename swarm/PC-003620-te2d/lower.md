# From a polygon of directions to all in-plane momenta

**Proved, computer assisted via Lemma A.** Each of the two weighted Fourier matrices below has a gap about zero, for the same polynomial \(P\) and for *every* choice of the signs at the vertices. This part uses the lifting idea in the supplied `wg3-lower2d/polygon.md`. The angular operators for TE and TM are different. We allow even lags in the physical polynomial, including repeated vertices, but retain only odd lags among the additional chords in the angular comparison. All steps through §5 are **proved**. Section 6 describes numerical checks.

## 1. Construction and estimate

Use \(N,h,\kappa,r,e_j,t^{\rm M},t^{\rm E},\widetilde g_l\) of [angles.md](angles.md), in particular \(A=.3\) and \(L=\log N\ge10^8\). Set
\[
 \gamma=10^{-12}h^2,\qquad \Gamma=\gamma\mathbb Z^2,\qquad
             R=N^{1/20},\quad Z=10^4 R .
\]
For checking size comparisons, \(h\le4/N\) and
\[
                10^{80}L^{100}R^{-1/4}<10^{-50}                 \tag{1}
\]
by taking logs at \(L=10^8\) and then using monotonicity. Thus there is considerable room in errors involving \(R^j/N\) below. Round \(v_j^*=r e_j\) to the nearest \(v_j\in\Gamma\) for \(0\le j<N\), with \(v_{j+N}=-v_j\). Then \(|v_j-v_j^*|\le\gamma\). Choose signs \(\eta_j\in\{-1,1\}\) with \(\eta_{j+N}=\eta_j\). Define
\[
 P(X)=\widetilde g_N+
  \sum_{\{j,k\}}\widetilde g_{k-j}\eta_j\eta_k
                     \exp(\mathrm i(v_j+v_k)\cdot X).             \tag{2}
\]
The sum is over unordered pairs modulo \(2N\) other than antipodes. Include each repeated pair \(j=k\) once. The antipodal images of the pairs give complex conjugates, so \(P\) is real. Count contributions before combining coincident frequencies throughout the estimates.

For \(p\) in any translate \(\mathcal P=k_0+\Gamma\), set
\[
      d(p)=(|p|^2-1)/h^2,\qquad J(p)=1+|d(p)|,\qquad
      a(p)=p/|p| \quad(p\ne0)
\]
with \(a(0)\) any fixed real unit vector. For a periodic polynomial \(F\) use the two operators \(U_{\rm M}(F),U_{\rm E}(F)\) on \(\ell^2(\mathcal P)\) with respective entries
\[
                 F_{p-p'},\qquad (a(p)\cdot a(p'))F_{p-p'}.
\]
Here \(F_q\) denotes the Fourier coefficient at \(q\). Thus the second operator is a compression of the first acting on vectors, by the isometry \(z(p)\mapsto a(p)z(p)\).

**Lemma L.** For \(U=U_{\rm M}\) and \(U=U_{\rm E}\),
\[
        \|\mathcal A f\|\ge 10^{-5}\|f\|,\qquad
             \mathcal A=J^{-1/2}(d+U(P))J^{-1/2}.                \tag{3}
\]
No restriction on \(k_0\) or on the signs is required. In [product.md](product.md) the signs will be chosen along with a correction to (2) in order to meet the contrast constraint.

## 2. A uniform row count

For any planar \(p\), let the list of shifts \(q\) and coefficients \(c_q\) run over (2), including its constant. For \(T\ge1\),
\[
       \sum_{q:\ |d(p-q)|\le T}|c_q|\ \le\ 1000 L\sqrt T .       \tag{4}
\]
For each shorter separation \(0\le l<N\), the \(2N\) shifts have ideal radii \(\rho_l=2r\cos(lh/2)\), directions spaced by \(h\), and coefficients bounded by \(2/(l+1)\) by (2),(4) of angles.md. The constant has size \(\le1\). If \(Th^2\ge .01\), (4) follows from the full sum \(\le10NL\le 1000L\sqrt T\). Otherwise only \(|p|\le4\) matters. For the ideal shifts the squared-radius tolerance may be taken as \(2Th^2\) by rounding. At \(|p|>0\), the cosine of the angle to \(p\) must lie in an interval of length \(\le2Th^2/(|p|\rho_l)\). On a monotone semicircle two cosines at angular distance \(v\) differ by at least \(2\sin^2(v/2)\ge 2v^2/\pi^2\). Hence there are at most
\[
         \min(2N,\ 2+7\sqrt{T/(|p|\rho_l)})                     \tag{5}
\]
choices, using the first bound alone at \(p=0\).

For \(|p|\ge1/2\) sum (5) using \(\rho_l\ge1\) when \(l\le N/2\) and \(\rho_l\ge 2(N-l)/N\) thereafter. The weighted sum \(\sum_l ((l+1)\sqrt{\rho_l})^{-1}\le1+L+2\) follows by the harmonic sum and \(\sum_{j\le N/2}j^{-1/2}\le2\sqrt{N/2}\). For \(|p|<1/2\), contributing radii are between .4 and 1.6 and within \(|p|+2Th^2\) of 1. Here \(l\ge N/3\), the magnitude of the derivative of the radius is at least \(h/2\), and the coefficient is at most \(6/N\). There are at most \(1+8Th+4|p|/h\) possible lags. Use \(2N\) in (5) for \(1+8Th\), and the square-root count for \(4|p|/h\). This gives (4) since \(Th\le.1\sqrt T\).

By integrating (4) on \(T\ge S\) against \(T^{-2}dT\), for \(S\ge1\),
\[
   \sum_{J(p-q)\ge S}|c_q|/J(p-q)\le2000 L/\sqrt S .
\]
Let \(C\) be the matrix of weighted absolute values for \(J^{-1/2}U(P)J^{-1/2}\), taking absolute values before collecting terms. Then
\[
            \|C{\bf1}_{\{J\ge S\}}\|\le 2000 L/S^{1/4}.           \tag{6}
\]
In fact, on the positive vector with entries \(J^{-1/2}\), the indicated nonnegative matrix maps it to at most \(2000 L/\sqrt S\) times itself, and the transpose costs at most \(2000 L\). For a nonnegative matrix \(C'\) with \(C'v\le av,\ (C')^*v\le bv\), Cauchy–Schwarz gives
\(\sum_i|(C'f)_i|^2\le a\sum_{i,j}v_i C'_{ij}|f_j|^2/v_j\le ab\|f\|^2\), initially on finite vectors. This also proves (6) for symmetric selections using a subset of the terms once per row with the same magnitude bounds.

## 3. Labels and geometry

Call \(p\) low if \(|d(p)|\le R\). Work with the finite list
\[
 \mathcal L=\{(\xi,j):\xi\in\mathcal P,\ |\xi|\le X_*h,\ 
                       j\bmod 2N\},\qquad X_*=.500001 .
\]
Each label has physical momentum \(p=v_j+\xi\). Use \(x=|\xi|/h\), \(d,J\) from that momentum, and \(D_j\) from angles.md with this offset. Then
\[
             |D_j-d(p)|\le 4\cdot10^{-12}.                       \tag{7}
\]
Each low \(p\) has a label with \(x\le .5000005\) by choosing the nearest ideal angle, using \(\big||p|-r\big|\le(R+1)h^2\) and rounding. In every such label, including up to \(X_*\), the angle \(\theta\) from \(e_j\) to \(p\) satisfies \(|\theta|\le .50001 h\). Indeed \(|p-r e_j|\le X_* h+\gamma\) bounds the perpendicular component, \(|p|\ge1-Rh^2\), and the angle is acute or zero. Consequently there are at most two labels for each low momentum.

In a given row \((\xi,j)\), shifts of pairs with endpoint \(j\) are called shared. For the other endpoint \(k\),
\[
                   p-v_j-v_k=v_{k+N}+\xi .
\]
Together with the constant this is exactly the phase conjugate of \(G(t^{\rm M})\) at fixed offset for TM, including \(k=j\). For TE multiply each entry by the appropriate scalar product of the physical unit vectors. Denote the direct sum of these shared matrices on the lift by \(\mathcal G\). The phases in both cases agree with this convention because \(\eta_{k+N}=\eta_k\). Both have norm at most .60, by the isometric compression for TE. Also
\[
 \left\|\mathcal G_{\rm E}-
    \bigoplus_{\xi}\operatorname{diag}(\eta)G(t^{\rm E})
                             \operatorname{diag}(\eta)^*\right\|\le 4h . \tag{8}
\]
In fact \(|a(v_j+\xi)-e_j|\le2h\) on all labels. Changing the two isometries in the compression one at a time gives (8), since \(e_j\cdot e_{k+N}=-\cos((k-j)h)\).

### 3.1. Pairs without the row endpoint

Assume \(p,p'=p-q\) are low and \(q=v_{j+i}+v_{j+l}\) is not shared. Use representatives \(i,l\) in \((-N,N]\setminus\{0\}\). Let \(m<N\) be their shorter circular separation. We claim that either \(|i|,|l|\le Z\), or
\[
                N-m\le600R,\qquad \min(|i|,|l|)\le600R .         \tag{9}
\]
To verify this, put \(\alpha=(i+l)h/2,\ \beta=(i-l)h/2\). With \(q^*\) the ideal sum we have
\[
 |p-q^*|^2-|p|^2=
       4r\cos\beta\big[r\cos\beta-|p|\cos(\alpha-\theta)\big].
\]
The absolute value on the left is at most \((2R+1)h^2\), since rounding costs at most \(2\gamma\) in the shift. Replace \(|p|\) by \(r\) in the bracket at cost \((R+1)h^2\). The remaining cosine difference has modulus \(2|\sin((ih-\theta)/2)\sin((lh-\theta)/2)|\). By circular distance each sine is bounded below by \(.49h/\pi\) times the index modulus. This gives \(|\cos\beta|\,|il|\le200R\). If \(|\cos\beta|\ge1/4\) both indices have magnitude at most \(800R\). Otherwise \(m>2N/3\), the larger index has magnitude at least \(N/3\), and \(|\cos\beta|\ge(N-m)/N\). This gives \((N-m)\min(|i|,|l|)\le600R\), proving (9).

For indices of magnitude at most \(Z\), assign
\[
             j'=j+N+i+l,\qquad
       \xi'=\xi+v_j+v_{j+i+l}-v_{j+i}-v_{j+l}.                   \tag{10}
\]
Then \(p'=v_{j'}+\xi'\), and
\[
                    |\xi'-\xi|\le2 Z^2 h^2.                    \tag{11}
\]
In complex coordinates with \(e_j=1\), the ideal increment is \(r(1-\exp(\mathrm i ih))(1-\exp(\mathrm i lh))\), of modulus at most \(r|il|h^2\), and rounding costs \(4\gamma\).

Define \(B\) on the lift by including only such nonshared contributions with **odd** \(i-l\) and \((\xi',j')\in\mathcal L\). Both endpoints must be low and \(|i|,|l|\le Z\). Use the exact physical coefficient, including the unit-vector factor for TE. The reverse assignment has indices \(-l,-i\) and recovers the original label, so \(B=B^*\). Each pair indexes at most one contribution in its row. By (2),(4) of angles.md and \(|i-l|\le2Z\),
\[
     |\widetilde g_{i-l}|\le
       \frac{2A}{\pi |i-l|}(1-(i-l)^2h^2/24)^{-1}+.6/N
                  \le .191/|i-l|.
\]
The inequality uses \(2A/\pi<.19099\) and (1).

### 3.2. Energy relation on every retained edge

Write \(u=\xi/h,\ z=(\xi'-\xi)/h,\ a=\Im u,\ t=i+l\) in the same rotated coordinates. Then
\[
 |\Re u|\le2Rh,\qquad
          |z+r i l h|\le 10 Z^3 h^2+4\gamma/h .
\]
The first follows from \(D_j=\kappa+x^2+(2r/h)\Re u\) and (7), the second from the ideal increment in (11) by \(|1-\exp(\mathrm i w)+\mathrm i w|\le w^2/2\) for real \(w\). Take \(e=(\cos(th),\sin(th))\). The sum of the two ideal diagonal entries is
\[
 D_j(\xi)+D_{j'}(\xi')
   =2\kappa+|u|^2+|u+z|^2+
      (2r/h)\big[(e_j-e)\cdot u-e\cdot z\big].
\]
Here \(e_j=(1,0)\). It differs from \(2\kappa+2(a-i)(a-l)\) by at most
\[
                    500 Z^3 h+10^{-11} .
\]
Indeed replace the sum of the squares by \(2a^2\) at cost at most \(8R^2 h^2+6Z^2h\), using (11). Replacing \((e_j-e)\cdot u\) by \(-tha\) costs at most \(t^2h^2/2\) inside the bracket. Replacing \(e\cdot z\) by \(-r i l h\) costs at most \(10Z^3h^2+4\gamma/h+|th||z|\). Use \(r-1\le h^2\) in the two resulting leading terms. Since \(0\le x-|a|\le2Rh\), we may replace \(a\) by \(x\) after reflecting both indices when \(a<0\), with additional cost at most \(20 Z R h\). This reflection is common to the row. Hence the ideal energies satisfy (5) of angles.md with \(x\) itself and total error \(<10^{-5}\). This justifies use of Lemma A.

## 4. The lifted estimate

On \(\mathcal L\) use
\[
               \mathcal B=J^{-1/2}(d+\mathcal G+B)J^{-1/2}.
\]
Compress first to any of the localizations of Lemma A, including *all* angular indices at each retained offset. Cutting edges to other offsets is allowed in that lemma. With the ideal diagonal and weights, and ideal shared matrix as in (8), the weighted lower bound is \(10^{-4}\). Changing the outside weights to the actual ones costs a factor no worse than \(1-4\cdot10^{-12}\), since both diagonal multipliers \(((1+|D|)/J)^{1/2}\) are bounded below by its square root by (7). Changing the central diagonal and the shared matrix costs at most \(4\cdot10^{-12}+4h\) in norm. Thus any such compression has lower bound \(9\cdot10^{-5}\).

To patch these estimates, use the variable \(x\). For each sign take a unit vector of cutoffs on the regular boxes. Between overlaps the cutoff of the unique box is one. On an overlap take the two successive cutoffs to be \(\cos\theta,\sin\theta\) where \(\theta\) increases linearly from 0 to \(\pi/2\). All other components are zero. The derivative of each vector on the smooth pieces has Euclidean norm \(<10^6\) by the overlap lengths. Call their tensor product \(v(x)\). Use
\[
      (\chi_\alpha(x))_\alpha=(\cos\varphi,\ \sin\varphi\,v(x)),
\]
where \(\varphi\) increases linearly from 0 to \(\pi/2\) on \([2\cdot10^{-6},10^{-5}]\) and is constant on the other two pieces. This is a unit vector, \(10^7\)-Lipschitz by the product rule, and its components are supported in localizations of Lemma A.

The \(d,J,\mathcal G\) terms commute with every cutoff. For a vector \(z\) on the lift,
\[
 \left(\sum_\alpha\|[\mathcal B,\chi_\alpha]z\|^2\right)^{1/2}
       \le 10^7\cdot 2Z^2h\cdot1000L\sqrt R\,\|z\| .              \tag{12}
\]
Indeed for each row take the Euclidean norm in \(\alpha\), using the triangle inequality. The vector difference across any \(B\)-edge has length at most \(10^7\cdot2Z^2h\) by (11). The remaining nonnegative matrix has norm at most \(1000L\sqrt R\) by (4) in every row, since \(B\) has only low destinations, and by symmetry. Thus (12) is \(<10^{-7}\|z\|\) by (1). Apply the local lower bound to \(\chi_\alpha z\) and enlarge the output to all labels. Using the triangle inequality in the direct sum and \(\sum_\alpha\chi_\alpha^2=1\),
\[
       9\cdot10^{-5}\|z\|\le
       \left(\sum_\alpha\|\mathcal B\chi_\alpha z\|^2\right)^{1/2}
              \le \|\mathcal B z\|+10^{-7}\|z\|.                 \tag{13}
\]

## 5. The physical estimate

Let \(\mathcal A_R\) be the compression in (3) to the low physical momenta. For a vector \(f\) on these coordinates extend it by zero to the others. Embed it by
\[
 (\mathcal E f)(\xi,j)=w(|\xi|/h)f(v_j+\xi),
\]
where \(w=1\) on \([0,.5000005]\), decreases linearly to zero at \(X_*=.500001\), and is zero beyond. By §3,
\[
                  \|f\|\le\|\mathcal E f\|\le\sqrt2\|f\| .        \tag{14}
\]
We claim
\[
                  \|\mathcal B\mathcal E-\mathcal E\mathcal A_R\|
                       <10^{-6}.                                 \tag{15}
\]
There are three contributions.

1. At output labels above the low range, the only possible term is from \(\mathcal G\) on the lift. By (14), the output weight and the norm of \(\mathcal G\), the norm cost is at most \(.60\sqrt2/\sqrt R\).
2. For low output labels all diagonal and shared terms agree exactly, including the weight \(w\). For nonshared low-to-low terms with \(|i|,|l|\le Z\) and \(i-l\) odd, the difference is multiplication of each weighted coefficient by \(w(|\xi'|/h)-w(|\xi|/h)\). This also holds if the destination label is outside \(\mathcal L\), since then \(w(|\xi'|/h)=0\). By (11) the cost is at most \(2\cdot10^6\cdot2 Z^2 h\) times the absolute physical matrix restricted to low inputs and outputs with rows repeated at most twice. The latter has norm at most \(\sqrt2\cdot1000L\sqrt R\) by (4).
3. Other nonshared low-to-low terms appear only on the physical side. At \(|i|,|l|\le Z\) with even \(i-l\) there are at most \((2Z+1)^2\) possibilities, each of modulus at most \(.6/N\) by (1),(4) of angles.md. For larger indices use (9). There are at most \(4(600R+1)^2\) unordered choices, by choosing the signed smaller index and the signed displacement of the other from its antipode. Each coefficient costs at most \(2/N\) by (2) and (4) of angles.md, since \(m\ge N-600R\). Thus the absolute row sums for these omitted terms are at most \(1000 Z^2/N\). The column sums are at most \(2\cdot1000 L\sqrt R\), by domination by the physical list with each output repeated at most twice. Take the square root of the product for the norm bound.

These bounds prove (15) by (1). All use the individual summands in (2), so possible coincidences cause no loss. Equations (13)–(15) give
\[
 \sqrt2\|\mathcal A_R f\|\ge
       (9\cdot10^{-5}-10^{-7}-10^{-6})\|f\|.
\]
Finally compare \(\mathcal A\) to the direct sum of \(\mathcal A_R\) and the diagonal \(d/J\) on the complement. That diagonal has modulus \(>1/2\), and (6) on the two sides bounds the norm difference by \(4000 L/R^{1/4}\). This proves (3).

## 6. Checks

**Numerical.** [geometry_test.py](scripts/geometry_test.py) checks (4)–(11) on small polygons and in high precision on selected rows, with a separate check of the Schur and cutoff inequalities ([log](output/geometry_test.txt)). [lift_test.py](scripts/lift_test.py) constructs the two physical and lifted matrices and verifies the error decomposition of (15) on finite grids ([log](output/lift_test.txt)). These last tests deliberately use coarse rounding and different cutoffs, with no assertion of a gap. At \(N=9\) a low momentum even had zero weight in the embedding. Thus the algebraic identity can work on grids where the lower bound in (14) fails. The coverage proof uses \(Rh\ll1\), rounding on the specified finer grid, and the strictly positive slack in the flat part of \(w\).

