# Complete Maxwell gaps using one strong direction

**Proved by hand.** I obtain \(W_{\rm M}(\delta)\ge c_p\delta^p\) for **every \(p>9\)** at sufficiently small contrast, with explicit constants, thresholds and period bounds below. The new step is to use a modulation of order \(\delta\) in one direction. In the other two directions I use a pair of separated first-order systems with much weaker modulations. An auxiliary curl operator separates both polarizations. A change of the electric field by a gradient removes a first-order obstruction to realizing this operator with an electric dielectric. I match the remaining terms to finite order by varying the amplitudes of rapidly oscillating real symmetric tensors, then realize those tensors by scalar dielectrics. The construction has a very small explicit range. Two accompanying arguments with less extreme constants give powers above 10 and above 12. This earlier method does not establish the conjectured rate or reach exponent 5.

## 1. Statement and proof map

**Theorem [proved].** The definitions in the question need no change. For any integer \(R\ge100\) set
\[
 K=20R,\qquad U=(100K)^{1000},\qquad H=2^{\,2^{U}},\qquad
 d=\min\{\delta/1024,\exp(-RH)\},\quad
 t=d^{1/R},\quad h=\lceil\log(1/t)\rceil .
 \tag{1}
\]
For \(0<\delta\le1/2\) there is a measurable real scalar \(1\le\varepsilon\le1+\delta\) with a rectangular period cell and a complete spectral gap satisfying
\[
 W_{\rm M}(\delta)\ge
 \frac{2(\lambda_+-\lambda_-)}{\lambda_++\lambda_-}
 \ \ge\ t^{9R+10}.
 \tag{2}
\]
The cell sides in units of \(2\pi/\sqrt{\lambda_{\rm mid}}\) are bounded, in order, by
\[
 2h^{40}t^{-4R-4},\qquad 2h^{40}t^{-4R-4},\qquad 2h^{40}t^{-3R}.
 \tag{3}
\]
In particular, \(R=1000\) gives \(p=9.01,\ c=1024^{-9.01}\) for \(0<\delta\le1024\exp(-1000H)\) with that \(R\). Any \(p>9\) works with \(R=\max(100,\lceil10/(p-9)\rceil)\), \(c=1024^{-(9+10/R)}\), on \(0<\delta\le1024\exp(-RH)\). All widths refer to squared frequency.

**Other bounds [proved].** I include two alternative constructions. [SELECTIVE.md](SELECTIVE.md) gives \(10^{-11220}\delta^{10.01}\) on \(0<\delta\le e^{-500000}\) and more generally every exponent \(>10\). [BASE.md](BASE.md) gives \(10^{-254}\delta^{12}\lceil100+\log(2/\delta)\rceil^{-35}\) on the entire range \(0<\delta\le1/2\). Their letters and section numbers are local to those files. I cite individual arguments there as S and B, respectively. Neither of these lower bounds is a premise of (2).

**Inputs.** Section B1 gives the sources opened and the theorem numbers for the background on closed forms, compact resolvents and min–max. These are Theorems 1.61, 2.32, 2.33, 5.1 and 5.2 of K. Pankrashkin's [2022 lectures](https://uol.de/f/5/inst/mathe/personen/konstantin.pankrashkin/spec22/spectral-2022-lectures.pdf). I include the other arguments apart from elementary analysis, linear algebra and Fourier and Hilbert space facts. The supplied attempt B inspired the use of transfer growth, cutting and laminate correctors. Of the seed statements, the main proof reuses the scalar realization idea of its Lemma 1, rederived in B2.2 and extended below. The alternative proofs also rederive its Proposition 2 and parts of §§3.3 and 3.9, as detailed in B1. I do not use a finite-gap prescription, a quantitative claim of the seeds, or any claim of optimality. See §10 for the checks and limitations.

**Organization.** Sections 2–6 construct and estimate an auxiliary operator at the single target 1. All constructions at this stage are smooth. Sections 7–8 prove the finite-order synthesis by an electric tensor, including uniform error bounds when the cell is very large. Section 9 gives the scalar realization and the spectral conclusion. Assertions within a section marked **proved** have that status unless locally labeled otherwise.

Use the following parameters throughout,
\[
 a=t^{2R+2},\qquad g=t^{9R+8},\qquad
 \tau=e^{-15Rh},\quad k_0=d^{8/5}.
 \tag{4}
\]
Let \(M,N\) be \(h^{40} a^{-2},h^{40}d^{-3}\), respectively, rounded **up** to multiples of \(2\pi t\). Each rounding costs a factor at most 2. The period cell will have sides \(M,M,N\). We use natural logarithms. In particular
\[
 R\le K<h,\quad e^{-h}\le t< e^{1-h},\quad h\ge H,\quad
 h^{10^6}\le t^{-1/100}.
 \tag{5}
\]
The last inequality holds at \(H\) and then by comparing logarithmic derivatives. All large powers of \(h\) below have considerable slack.

## 2. An operator separating the polarizations [proved]

Write \(C=\operatorname{curl}\) and take
\[
 w=(w_1(x),w_2(y),0),\qquad
 {\cal M}=\operatorname{diag}(m,m,n),\qquad
 m=m(z),\quad n=m+\chi(z),\quad q=m'/m .
\]
We use real periodic smooth functions (finite smoothness through \(100K^3\) derivatives suffices), with
\[
 |w_i|\le a,\quad |m-1|\le 2d,\quad |\chi|\le d^2 .
\]
For clarity the constructions below may be made \(C^\infty\) by a final smooth convolution of the *step functions used for the tapers*, preserving constant portions and the indicated derivative bounds. The functions \(w_i/a,(m-1)/d,\chi/d^2\) have derivatives of orders \(0\) through \(100K^3\) bounded by \(2^{K^{10}}\). All derivatives of \(w_i\) of order 1 are bounded by \(10a\).

Use arbitrary quasi-periodic boundary conditions on the cell, with the same multipliers on all components. Put
\[
 C_\pm=C\pm w\times,\qquad P=C_+ C_- - {\cal M}.
\]
The form of \(P\) is \(\|C_-u\|^2-\langle u,{\cal M}u\rangle\) on fields with square-integrable curl. There is no divergence restriction here. Define \(D_i=\partial_i-w_i\) on the respective horizontal intervals, \(i=1,2\). Denote the eigenvalues of \(D_i^*D_i\) by \(k_i^2\), \(k_i\ge0\). Define two vertical scalar spectral problems, parameterized by \(s\),
\[
 \begin{array}{ll}
 {\rm TE}:& -v''=(s+m-1)v,\\[1mm]
 {\rm TM}:& -v''=(s B+m-B+q'/2-q^2/4)v,\qquad B=m/n.
 \end{array}
 \tag{6}
\]
TE and TM are the transverse electric and transverse magnetic reductions relative to the vertical direction. Both are ordinary self-adjoint eigenproblems with positive weight, \(1\) or \(B\). In particular their eigenvalues are real. I will arrange
\[
 \boxed{\quad |k_1^2+k_2^2+s-1|> g
 \quad\text{for all three multipliers and both lists in (6).}\quad}
 \tag{7}
\]

Here is why this suffices to control \(P\). On the \(z\) component use product eigenbases of \(D_i^*D_i\) in the two horizontal variables. On the \(x\) component use the partner basis of \(D_1D_1^*\) instead in variable 1, and similarly for \(y\) in variable 2. For \(k_i>0\) pair the bases by applying \(D_i/k_i\). This is an isometry onto the corresponding eigenspace with inverse \(D_i^*/k_i\), as follows by the eigen-equations. The kernels also pair. The equations \(D_i f=0\) and \(D_i^* f=0\) each have a one-dimensional solution space with the required multiplier exactly when that multiplier is 1 and \(\int w_i=0\), and zero kernel otherwise. These facts use \(D_i^*=-\partial_i-w_i\).

For each pair \(k_1,k_2\), write \((X,Y,Z)\) for its coefficient functions of \(z\). The three curl terms in the form now contribute
\[
 \|k_2 Z-Y'\|^2+\|X'-k_1 Z\|^2+\|k_1Y-k_2X\|^2 .
\]
Indeed the horizontal derivatives in \(C_-\) only act on the original bases in the differentiated variables. Parseval gives the splitting first on finite products. It holds on the form domain by density. Smooth fields are dense there by Fourier truncation and for smooth fields the horizontal expansions converge in \(H^1\) by the scalar form expansions including that of the vertical derivative. Conversely finite sums are dense for the direct sum form norm by truncating component pairs. Write \(\theta=k_1^2+k_2^2\), \(r=\sqrt{\theta}\). Rotate the horizontal components into directions perpendicular and parallel to \((k_1,k_2)\), using any such frame at zero. The perpendicular direction gives \(-\partial_z^2-m+\theta\), with spectrum at distance \(>g\) from zero by (6)–(7).

The parallel component \(V\) paired with \(Z\) gives \(W^*W-A\) where \(W(V,Z)=V'-r Z,\ A=\operatorname{diag}(m,n)\). To invert on \(f\), solve for \(b=W(V,Z)\) from
\[
 S b= W A^{-1} f,\qquad
 S=W A^{-1} W^*-1=-\partial_z m^{-1}\partial_z+\theta/n-1,
 \qquad
 (V,Z)=A^{-1}(W^*b-f).
 \tag{8}
\]
The first equation is in form sense. It ensures \(W(V,Z)=b\) distributionally, so the reconstruction is in the form domain and solves the equation. Multiplication of \(S\) on both sides by \(\sqrt m\) gives
\[
 -\partial_z^2-m-q'/2+q^2/4+\theta B .
\]
Thus the spectrum of \(n^{1/2} S n^{1/2}\) is \(\{s-1+\theta\}\) for the second list in (6). This follows by writing \(\sqrt n=\sqrt m\,B^{-1/2}\).

For details of a uniform inverse estimate, put \(T=W A^{-1/2}\), so \(S=TT^*-1\). By (7) and the bounded multipliers, \(\|S^{-1}\|_{2\to2}\le 2/g\). In the scalar eigenbasis of \(TT^*\), eigenvalues \(\lambda\ge0\) have \(|\lambda-1|\ge g/2\). The vectors \(T^*e_\lambda/\sqrt{\lambda}\) for an orthonormal eigenbasis with \(\lambda>0\) are orthonormal. Consequently \(\|T^*S^{-1}T\|\le1+2/g\), initially on the domain of \(T\), and the solution \(b\) in (8) belongs to the form domain of \(S\) by the same expansion. This proves
\[
 \|P^{-1}\|_{2\to2}\le 20/g
 \tag{9}
\]
uniformly. This single inverse estimate is important when using an approximate realization at a prescribed frequency.


## 3. Vertical design and spectral counts [proved]

We first give the vertical profiles and select a common constant in them. All grids below include the endpoints and use the fewest equal steps for the specified maximum mesh. A singleton suffices on a singleton interval. A stack consists of the stated core and two tapers multiplying the oscillatory or constant part by an envelope between 0 and 1, monotone on each taper, with flat ends. Use taper lengths \(1/d\) here. Use a smooth unit step on \([0,1]\) with derivatives of orders \(j\le 100K^3\) bounded by \((10^4 K^3)^j\), constant near the ends. This is obtained by convolving a step at \(1/2\) with \(100K^3+2\) normalized boxes of width \(1/(500K^3)\), then with a nonnegative smooth mollifier of radius \(1/100\). Differentiate distinct boxes, each costing at most \(1000K^3\) in total variation. The same construction with \(K^3\) replaced by \(h^2\) and derivative orders up to \(100h^2\) can be used where explicitly requested below.

### 3.1 Large transfers

Set
\[
 m=1+\rho+v_0,\qquad 0\le\rho\le d.
\]
In consecutive disjoint stacks use the following profiles, setting both \(v_0,\chi\) to zero elsewhere. Lengths stated here are **half** core lengths. The coordinate \(z\) in each cosine is measured from the midpoint.

1. Use \(v_0=-d/2,\ \chi=0\) with length \(h^4/d\).
2. For \(\kappa^2\) in a grid on \([d/4,1.1]\) of mesh at most \(10^{-18}d\), use \(v_0=10^{-9}d\cos(2\kappa z),\ \chi=0\) with length \(h^4/d\).
3. For \(D=10^{10}d\) and successive doublings while \(D\le1\), take grids on each interval of
\[
 [d/4,1.1]\cap\{y:D\le|y-1/2|\le2D\}
\]
of mesh at most \(10^{-18}dD\). Use the same cosine for \(v_0\), with \(\chi=0\), and length \(h^4/(dD)\).
4. On \([1/2-10^{10}d,1/2+10^{10}d]\) take mesh at most \(10^{-10}d^2\) and use \(\chi=d^2\cos(2\kappa z),\ v_0=0\), with length \(h^4/d^2\).

In 3 and 4 the grid variable is \(\kappa^2\). There are at most \(4Rh\) dyadic values. The stack count is at most \(h^6/d\), the combined length at most \(h^{12}/d^3\), by multiplying by the largest length (including tapers). Thus they fit in one period of length \(N\). These estimates and (5) also give the asserted derivative bounds by the product rule. In particular \(|q|+|q'|\le 10d\).

In (6) consider \(-4d\le s\le1.05\), and put \(y=s+\rho\). In each polarization a subinterval of one period has transfer norm at least \(\exp(Kh)\) in \((v,v')\), for every \(\rho\). For \(y\le d/4\) this follows from the negative constant core and exponential rate \(\ge\sqrt{d}/2\). For \(y\ge d/4\), use a nearest grid point in 2 for TE. For TM use 3 in a bin containing \(y\), or 4 in the central interval. In the TM cores of 3 the right coefficient of (6) is
\[
 y+10^{-9}d(1-2\kappa^2)\cos(2\kappa z)+E,\qquad
 |E|\le100\cdot10^{-9}d^2 .
 \tag{10}
\]
Indeed \(q'/2-q^2/4=v_0''/(2m)-3(v_0')^2/(4m^2)\). In 4 it is
\[
 y+\frac{1-s}{1+\rho}\,d^2\cos(2\kappa z)+E,\qquad |E|\le10d^4,
\]
since \(sB+m-B=m-1+s+(1-s)\chi/n\). The amplitude there is between \(0.4d^2\) and \(0.6d^2\).

Here is the elementary resonance estimate used with these grids. In \(u=\kappa z\) coordinates the equation has coefficient \(1+\eta\cos(2u)+e(u)\), with \(\pi\)-periodic \(e\), \(|e|\le10^{-5}|\eta|\), \(0<|\eta|\le10^{-7}\). These bounds follow after division by \(\kappa^2\), using the grid errors, (10), \(D\ge10^{10}d\), \(\kappa^2\ge d/4\) and the preceding amplitudes. A full period has spectral radius at least \(\exp(|\eta|/2)\). Indeed factor out the rotation \(\exp(uJ)\), \(J=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)\). For the period matrix \(P_0\), \((-P_0-I)/\eta\) is within \(0.01\) of
\(-(\pi/4)\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)\)
by integration of the first-order term, exactly as in S(11). The \(e\) term costs \(\pi10^{-5}\) and higher terms at most \(10|\eta|\) by the exponential series. Each real eigenvalue of the unperturbed symmetric matrix retains one eigenvalue in its radius \(0.01\) disk, by the inverse norm and continuity, so both remain real. This proves the estimate. The integer number of periods in a half core is at least its length times \(\kappa/(2\pi)\). Multiplying by \(|\eta|/2\) gives at least \(10^{-12}h^4>Kh\) in every case. Passing back to physical coordinates preserves the spectral radius.

### 3.2 Fixed labels for narrow bands

We record a consequence used on both the vertical and horizontal axes. For either equation (6), a quasi-periodic \(s\) in the range just covered is within \(\tau\) of a Dirichlet eigenvalue on the fixed interval \([0,2N]\). Use the same stack segment in each translate of the period. The four joined pieces in B7, equations (B22)–(B23), give the result. More explicitly, split on each large segment into the two solutions initialized on its contracting and expanding right singular vectors. Normalize the original solution to have maximum data norm one. The former component has data at most \(e^{-Kh}\) at the right end and the latter at most \(e^{-Kh}\) at the left. On the two consecutive segments flanking a bridge, keep the expanding and contracting pieces, respectively, with the original solution on the bridge. Use the four cubic joins of (B23), on strips of unit length, to go to zero on the outsides and match at the inside ends. The large segments have length greater than two by the generator bound \(2\). These functions on double periods sum to the solution, also in first derivatives, with at most two terms present. Each residual has \(L^2\) norm at most \(150e^{-Kh}\), by differentiating cutoffs only on the small components with local growth factor at most \(e^2\). One function has data norm at least \(1/2\) somewhere and hence \(L^2\) norm at least \(1/20\) by the integration by parts estimate in B7. Expanding in the weighted Dirichlet basis gives the claim, since \(1/2\le B\le2\) and \(10^4 e^{-Kh}<\tau\). The same argument holds for the horizontal Schrödinger equations, with weight 1 and period \(M\), when the generator and growth bounds hold. In particular the chosen Dirichlet interval does not depend on the position of the successful grating.

### 3.3 How many vertical labels can be close?

Use the ordered Dirichlet \(s\)-values of (6) on \([0,2N]\) as labels, counting multiplicities, including the two types. For any interval \(I\subset[-0.01,1.05]\) of length \(b\), their number in \(I\) obeys
\[
 \# I\ \le\ h^{30}N(\sqrt b+d),\qquad
 \# I\ \le\ h^{30}N(b+d^2)\quad\text{if } I\subset[0.9,1.05].
 \tag{11}
\]
All estimates are uniform in \(\rho\). We give the details because using the free comparison with a uniform perturbation \(O(d)\) in the second bound would lose a power.

Inserting Dirichlet cuts costs at most two in an interval count per cut, by min–max, including with the weight. Separate cores, tapers and unused space at a cost at most \(20h^6/d\). The total length in tapers, constant cores and cosine cores with \(\kappa^2\le0.35\) is at most \(h^{14}/d^2\). Indeed for the latter in 3, \(D\ge0.075\). The length includes the two copies. On all these pieces the count up to 1.05 is at most \(2\) plus twice the piece length, by free comparison. On the remaining cores the nonconstant part relative to \(y=s+\rho\) has a term with primitive bounded by \(10d\) and remainder bounded by \(100d^2\), by (10) and the other formulas. In the weighted case one can move the term \(s(B-1)\) to the right coefficient, with \(|B-1|\le 2d^2\). For unit Dirichlet data in the form domain, the oscillatory part of the form is bounded by \(20d\|u'\|_2\) by parts. Thus the square root of the free eigenvalue at the same index is within \(100d\) of \(\sqrt{\max(0,y)}\) whenever the level is in \(I\). To see this, the Rayleigh numerator after adding \(\rho\) times the weight lies between \(\|u'\|_2^2\pm(20d\|u'\|_2+110d^2)\). The quotient denominator is within \(2d^2\) of 1. Apply min–max on the corresponding free lower span and orthogonal complement, using that \(x^2-20dx\) is increasing for \(x\ge10d\), and the lower bound \(-100d^2\) for that quadratic otherwise. Equivalently one can complete the squares. The unused constant part obeys the same estimate. Counting the free momenta proves the first part of (11), since \(h^{14}d^{-2}\le Nd\).

For the second part, write \(k=\sqrt{s+\rho}\), so \(0.94<k<1.04\). Outside cores we can use the bound \(C(1+l(b+d))\) per piece of length \(l\), with \(C=100\), by free comparison, except that on unused space use \(100(1+lb)\). This suffices as the tapers and the nonzero constant cores have total length at most \(h^{14}/d^2\). On a core with \(\chi\) alone use \(100(1+l(b+d^2))\). On the remaining cosine cores the coefficient is \(k^2+A\cos(2\kappa z)+E\), with \(|A|\le d,\ |E|\le100d^2\). Write \((v,v'/k)\) in the direction \((\sin\psi,\cos\psi)\) with \(\psi=0\) at the left Dirichlet end. Then
\[
 \psi'=k+k^{-1}(A\cos(2\kappa z)+E)\sin^2\psi .
\]
For \(|k-\kappa|\ge d\) the angle change across the core differs from \(kl\) by at most
\[
 10^4\left(\frac d\kappa+d^2l+\frac{d+d^2l}{|k-\kappa|}\right).
 \tag{12}
\]
Indeed expand \(\sin^2\psi\) and integrate \(\exp(2i(\psi\pm\kappa z))\) against the constant frequency \(2(k\pm\kappa)\) by parts with remaining factor \(\exp(2i(\psi-kz))\), whose derivative is bounded by \(5d\). At smaller detuning use \(4dl\). Counts on a core are bounded by two plus the change in its right-end angle between energy endpoints divided by \(\pi\). Indeed Dirichlet eigenvalues are precisely crossings of integer multiples of \(\pi\), all with positive derivative in \(s\) by the Wronskian identity with integral of the positive weight times \(v^2\). The energy-dependent scaling of \(v'\) preserves that sign at each crossing.

For either endpoint, the sum of the errors is at most \(h^{22}d^{-1}\). Here are explicit majorizations. The \(d/\kappa\) terms sum to at most \(4h^6 d^{-1/2}\) before the factor \(10^4\). For \(|k-\kappa|\ge0.04\) use \(25(d+d^2l)\) for the last term, with total length at most \(2N\) (or \(2h^{12}/d^3\) on the stacks). Within 0.04 only grid 2 and bins \(D\ge0.1\) in 3 occur. These cores have length at most \(20h^4/d\). In every interval of \(\kappa\)-length \(d\) there are at most \(h^4\) such cores, using the indicated grids, their endpoint counts and (5). Thus the smaller-detuning terms cost at most \(200 h^8\), and grouping the others by \(\lfloor|k-\kappa|/d\rfloor\ge1\) costs at most \(10^8 h^8(1+\log(2/d))\). These bounds and the cuts give the second part of (11).

Finally fix \(\rho\) so that no label is within \(100d^{16/5}\) of 1. In the range of that window each level has derivative between \(-2\) and \(-1/2\) in \(\rho\). The derivative of the right coefficient of (6) in \(\rho\) is \(1+O(d)\) with error \(\le100d\), by differentiating the displayed formulas, and its derivative in \(s\) is the weight. The quotient of their integrals against \(v^2\), with a minus sign, gives the derivative. Dirichlet levels are simple and differentiable by the Wronskian identity, or by the argument after S(20). These bounds hold throughout \([0.9,1.05]\). All possible labels entering the window start within \(3d\) of 1 at \(\rho=0\), by continuity and the derivative bound. Their number is at most \(10h^{30}Nd\) by (11), each excluding length at most \(400d^{16/5}\) in \([0,d]\). The total is less than \(d\) by (5). This fixes both vertical profiles.


## 4. Horizontal profiles [proved]

For either horizontal direction suppress the index and put \(D=\partial_x-w\). The equation for \(D^*D\) at \(k^2>0\) can be written as
\[
 V'= (kJ+wZ)V,\qquad V=(v,u)^{\mathsf T},\quad
 u=Dv/k,\quad Z=\operatorname{diag}(1,-1).
 \tag{13}
\]
This use of \(V\) denotes a two-entry vector. Dirichlet conditions mean \(v=0\) at the endpoints. The ordered Dirichlet momenta \(k_j\) are strictly positive, since \(Dv=0\) has no nonzero Dirichlet solution. On an interval of length \(l\),
\[
 |k_j-j\pi/l|\le a
 \tag{14}
\]
by min–max applied to \(\|Dv\|/\|v\|\) and the triangle inequality. We work in momentum, which gives a uniform count even near zero.

### 4.1 The stacks and large transfers

Use one constant core \(w=a\) followed by cosine cores \(w=10^{-9}a\cos(2\kappa x+\phi)\). Each core has half-length \(h^4/a\). Each stack has two tapers of length \(1/a\), using the \(h^2\) version of the step in §3.1. The derivative bounds in §2 hold, since \(10^4 h^2 a<1\). Put the remaining profile equal to zero. First use an inactive grid of \(\kappa\) on \([a/2,0.90 k_0]\) and then two successive sweeps of an active grid on \([0.88 k_0,1.1]\). Both meshes are at most \(10^{-18}a\) by the convention of §3. Each sweep contains one copy of each active stack. Total stack count is at most \(h^4/a\), total length at most \(h^{10}/a^2<M\). The phase on inactive stacks is \(\pi/2\). On active stacks choose \(\phi\) independently in \([\pi/2-0.01,\pi/2+0.01]\), uniformly, with separate phases on the two sweeps and the two axes. Each assignment defines a periodic profile, so the phase of a given position is repeated every period.

For \(0\le k\le a/2\) the constant core gives exponential rate at least \(a/2\) in the equation for \(v\), namely \(-v''+(w^2+w')v=k^2v\). For \(a/2\le k\le1.05\), a nearest covered carrier in a suitable grid has \(|k-\kappa|\le10^{-18}a\). In fact any cosine core with \(|k-\kappa|\le10^{-15}a\) gives the following estimates. In the variable \(\kappa x\), put \(\eta=10^{-9}a/\kappa,\ \xi=k/\kappa-1\). Then \(\eta\le2\cdot10^{-9}\), \(|\xi|\le10^{-6}\eta\). The period transfer \(P_0\) starting from the core midpoint satisfies
\[
 -P_0=I+\pi\xi J+\frac{\pi\eta}{2}
 \begin{pmatrix}\cos\phi&-\sin\phi\\-\sin\phi&-\cos\phi\end{pmatrix}
 +E,\qquad \|E\|\le10\eta^2 .
 \tag{15}
\]
This follows by integrating the conjugate of \(Z\) by the free rotation and bounding higher terms by the exponential series. As in §3.1, \((-P_0-I)/\eta\) is within \(0.02\) of the symmetric matrix for \(\phi=\pi/2\) in the linear term. Projecting a unit eigenvector on the opposite unperturbed eigenspace gives a component at most \(0.02/(\pi-0.02)\). The two real eigenvectors thus have components of absolute value at least 0.6 and form a unit-column basis of condition number at most 3. The expanding multiplier has modulus \(\ge\exp(\eta)\), and the other is reciprocal.

A half core has at least \(h^4\kappa/(2\pi a)\) whole periods, so the growth exponent exceeds \(4Kh\). Over whole periods passage back to \((v,v')\) is a similarity since \(w\) agrees at both endpoints. This proves the requisite large transfer in physical coordinates even for small \(k\). Also at a resonant active midpoint a solution on the entire core satisfies
\[
 |V(0)|\le e^{-3Kh}\sup_{\rm core}|V| .
 \tag{16}
\]
For a solution on either half with \(v(0)=0\) the same estimate holds with the supremum on the half core. For the full assertion use the two integer multiples of the period on opposite sides, and for a half use the component of the Dirichlet unit vector in the expanding direction, which is at least \(0.6\) by the two-dimensional determinant formula. These are the same arguments as in S3.1.

By §3.2 every quasi-periodic \(k^2\) with \(0\le k\le1.04\) is within \(\tau\) of a Dirichlet squared level on \([0,2M]\). These labels satisfy (14). The generator of the equation on \((v,v')\) is bounded by 2 as required.

### 4.2 Dependence on distant phases

Define
\[
 n_0=50h^2,\qquad W=h^{40}a.
\]
Changing a phase of a whole active stack has a negligible effect at a momentum \(0<k\le1.05\) for which
\[
 |k-j\kappa|\ge W,\qquad 1\le j\le n_0 .
 \tag{17}
\]
For a normalized real Dirichlet eigenfunction of (13) the variation formulas, with \(I_V=\int |V|^2\), are
\[
 I_V\,\partial_\phi k=-2\int vu\,\partial_\phi w,\qquad
 (vu)'=k(u^2-v^2),\qquad (|V|^2)'=2w(v^2-u^2).
 \tag{18}
\]
The first follows by differentiating (13) and integrating \((V^{\mathsf T}J\partial_\phi V)'\), using \(J^2=-I\) and the Dirichlet conditions. At a Dirichlet root the same Wronskian with fixed incoming data and differentiation in \(k\) has final value \(-I_V\), so the root is simple. The dependence is analytic locally, by iteration of the integral equation and the implicit function theorem. The latter two identities follow by direct differentiation.

Here is the quantitative version of phase removal. On a whole stack set \(A_0=kJ\) and \(F=wZ\) with carrier angle \(\theta'=2\kappa x+\phi\), writing \(\theta'\) here as an angle variable. In the notation of S(16)–(19) use \(\Lambda=h^5a\), \(\Pi\) the constant Fourier mode, and \(n_0\) iterations. Explicitly, with the slow derivative holding the angle fixed, put
\[
 \begin{split}
 {\cal L}&=2\kappa\partial_{\theta'}-[A_0,\,\cdot\,],\quad U_0=0,\\
 D_j'&=\Pi(F+FU_j),\\
 U_{j+1}&={\cal L}^{-1}\big((1-\Pi)(F+FU_j)-U_jD_j'-\partial_xU_j\big).
 \end{split}
\]
The prime in \(D_j'\) is a label. The inverse on the needed nonzero modes divides by \(2i(l\kappa\pm k)\) or \(2il\kappa\) in a unitary eigenbasis of \(J\), and has norm \(\le10/W\) by (17) and \(\kappa\ge0.88k_0\). At step \(j+1\) only modes of order \(\le j+1\) are needed. In the sum norm S(16), \(|F|_{n_0+1}\le 10a\), and one slow derivative from norm \(m\) to \(m-1\) costs \(m\Lambda\). The iteration on the unit ball is therefore Lipschitz with factor at most \(10(100a+(n_0+1)\Lambda)/W\le h^{-20}\), spending one derivative at each step. The bound at zero is \(100a/W\). With \(G=I+U_{n_0}\) the transformed generator is \(A_0+D_{n_0}'+E\), with
\[
 \|G^{\pm1}\|\le2,\qquad
 \|E\|+\|\partial_{\theta'}E\|\le e^{-100Kh}.
\]
Indeed the defect is the last difference before inversion as in S(19), bounded by \((100a+(n_0+1)\Lambda)h^{-20(n_0-1)}\), and multiplication by \(G^{-1}\) and one angle derivative together cost at most \(20(n_0+1)\). The transformation is the identity near the ends. Thus for \(A=A_0+F,\ Z_0=\partial_\phi G\,G^{-1}\),
\(\partial_\phi A=Z_0'+[Z_0,A]+G(\partial_\phi E)G^{-1}\), where now the prime on \(Z_0\) is the total spatial derivative. The first two terms contribute only the boundary change of \(V^{\mathsf T}J Z_0 V\) in the Wronskian integral. Consequently
\[
 |\partial_\phi k|\le e^{-90Kh}
 \tag{19}
\]
if all occurrences are whole stacks satisfying (17), by summing the integrals over their disjoint supports and dividing by \(I_V\). This applies even to very small positive Dirichlet momenta. The range of harmonics in (17) is essential here.

### 4.3 Transmission between the primary resonances

Suppose \(0.98 k_0\le k\le1.04\). Mark as near those active stacks with \(|k-\kappa|<W\), at most \(h^{46}\) in two periods by the grid spacing. Between the marked stacks the product of the larger-to-smaller endpoint ratios of \(|V|^2\) over all intervening stretches is at most 2. Inside any such stretch \(|V|\) is at most 4 times its initial norm. Inside a marked stack or a half stack, \(|V|\) is at most \(h^7\) times the larger of its two endpoint norms.

To prove these facts use a unitary basis of the two conjugate traveling components diagonalizing \(J\). The matrix \(F=wZ\) is purely off-diagonal since \(JZ=-ZJ\). In an unmarked cosine stack put \(\Delta=|k-\kappa|\), and put \(\Delta=k\) for the constant core with its tapers, viewed as a zero harmonic. All have \(\Delta\ge W\). On the off-diagonal harmonics actually present in \(F\), \(\|{\cal L}^{-1}\|\le 2/\Delta\). Take
\[
 U_1={\cal L}^{-1}F,\quad U_2=U_1-{\cal L}^{-1}\partial_x U_1,\quad
 G=I+U_2,\qquad D'=F U_2.
\]
Here \(D'\) is diagonal. Only the initial harmonics are inverted, even if a higher harmonic is exactly resonant. The defect of conjugation before multiplication by \(G^{-1}\) is
\(-\partial_x(U_2-U_1)-U_2D'\). By the taper bounds or the sum norm with \(\Lambda=h^5a\),
\[
 \|U_2\|\le 100a/\Delta,\qquad
 \|\text{defect}\|\le h^{14}a^3/\Delta^2 .
\]
The unperturbed transformed generator plus \(D'\) has conjugate diagonal entries by reality. Its scalar growth cancels in the condition number, so the transfer condition number for the transformed equation is at most the exponential of twice the integrated transformed error, by the two differential norm bounds. Across a whole stack \(G=I\) at both ends and the original determinant is one. In at most two periods \(\sum\Delta^{-2}\le h^5/(aW)\) by the grid spacing, grouping by \(\lfloor\Delta/W\rfloor\ge1\) and using \(\sum j^{-2}\le2\). Thus the sum of integrated errors is at most \(8h^{23}a/W<h^{-5}\). The determinant and at most one extra endpoint change for an interior point give the two claimed bounds on the stretches.

For a marked core the real monodromy differs from a rotation by at most \(10a/\kappa\) by variation of constants. Its partial periods have norm and inverse norm at most 2. If the absolute half-trace is at most one, the bound on the \(j\)-th power is \(2+20ja/\kappa\), by the determinant and Cayley–Hamilton calculation at the end of S3.3. For larger half-trace, values at successive periods interpolate, up to alternating sign, between their first and last values with coefficients in \([0,1]\), by the hyperbolic sine interpolation there. There are at most \(2h^4\kappa/a\) periods. Each taper costs at most \(\exp(10^{-9})\). These estimates yield the claimed \(h^7\) bound.


## 5. Moving a horizontal level [proved]

Fix \(0.99 k_0\le k_*\le1.03\). In both active sweeps cut at the midpoint of a nearest carrier to \(k_*\). The choices are deterministic with a fixed tie rule. Every consecutive-cut interval has length at most \(2M\), and there are at most two profiles up to periodicity. A given phase occurs at most once on either interval. Throughout \(|k-k_*|\le a^2\) both cuts obey the detuning bound of (15). Define the nearby coordinates to include
\[
 |\kappa-k_*|\le 2W .
\]
For any fixed other coordinates and any \(0<\epsilon\le a^2/2\), the probability that one of the cut intervals has a Dirichlet momentum within \(\epsilon\) of \(k_*\) is at most
\[
 M h^{180}\epsilon .
 \tag{20}
\]

Indeed fix such a Dirichlet state and normalize \(I_V=1\). Count marked portions as in §4.3, including both end half stacks. The largest endpoint intensity \(U_*=\max |V|^2\) over the portions satisfies \(U_*\ge 1/(40 M h^{14})\). This follows from the interior bounds and the length. Both Dirichlet cut intensities are at most \(U_*/10\) by (16). Traversing from the left cut to a maximum endpoint shows that on some portion the intensity changes by at least \(U_*/(4h^{46})\) in absolute value. Otherwise, adding all such changes and allowing the total intervening inflation factor 2 would not reach the maximum.

On that portion \([b,c]\), write \(w=A f(x)\cos(2\kappa x+\phi)\). Integration of (18), with \(I_V=1\), gives
\[
 2\kappa\,\partial_\phi k
   =-k\big(|V(c)|^2-|V(b)|^2\big)
     +2A\int_b^c f'(x)\cos(2\kappa x+\phi)\,v u\,dx .
 \tag{21}
\]
The boundary product \(wvu\) vanishes also at the cuts since \(v=0\) there. The error term is bounded by \(2a h^{14}U_*\). Since \(k\ge0.98 k_0,\ k/\kappa\ge1/2\) there, (5) gives
\[
 |\partial_\phi k|\ge (M h^{80})^{-1}.
 \tag{22}
\]
This phase belongs to the nearby list.

For completeness, condition on every other phase and fix \(k\) in the energy window. Propagate Dirichlet data from the two ends to the portion and normalize the data there to real unit vectors \(U_L,U_R\), independent of this phase. With \(T_\phi\) transfer on the portion, roots are zeros of \(F(\phi)=\det(T_\phi U_L,U_R)\). On \(|\phi-\pi/2|\le2\), this analytic function has modulus at most \(\exp(h^5)\), by factoring out the real rotation and using the amplitude times the length in §4.1 and \(|\cos(2\kappa x+\phi)|\le \cosh 2\). At a root satisfying (22),
\[
 |F'(\phi)|=\frac{|\partial_\phi k|}{|V(b)|\,|V(c)|}
      \ge (M h^{81})^{-1}.
\]
The equality follows by integrating the Wronskian as in (18) with fixed incident data on the portion. The endpoint bound follows from \(I_V=1\) and growth factor \(\le e^2\) over length one to either side in the interval, which has length greater than two. As in S6.2, if \(n\) distinct real zeros in the phase interval include such a root, its derivative is at most \(0.02^{n-1}\exp(h^5)\). Subtract a multiple of the product of the \(n\) linear factors to make that zero double, apply Rolle's theorem \(n\) times, then use the complex power series bound on a radius-one circle. Thus there are at most \(h^7\) such roots, over all level indices, at each \(k\). An identically zero function has none with that derivative. By change of variable on the intervals of nonzero derivative, the sum over indices of phase lengths with (22) and momentum in the window is \(\le 2\epsilon M h^{87}\). Divide by \(0.02\), sum over the at most \(h^{47}\) possible positions and both profiles, and average the other phases. This proves (20).

Two details for applying this argument will be useful.

* Any quasi-periodic momentum in \(|k-k_*|\le a^2\) gives a Dirichlet momentum on one of these intervals within \(\tau\). Normalize \(\sup |(v,v')|=1\). Then \(\sup|V|\le 4/k_0\) by (13) and (16) bounds both physical cut data by \(10e^{-3Kh}/k_0\). Use the interval containing a maximum and cut the original solution to zero on the two unit strips beside the endpoints. The maximum is outside those strips by bounded local growth. As in §3.2 the residual in the Schrödinger equation is at most \(2000e^{-3Kh}/k_0\) and the norm at least \(1/20\). Divide the squared-level distance by at least \(k\) to obtain the assertion.
* If phases outside the larger set \(\{|j\kappa-k_*|\le 3W\text{ for some }1\le j\le n_0\}\) are replaced by zeros of their deviations from \(\pi/2\), any cut-interval Dirichlet momentum within \(a^2/2\) of \(k_*\) moves by at most \(\tau\). Indeed the changed stacks occur whole and (19) applies along the changes as long as the total motion is below \(a^2/2\). The bound \(h^4 a^{-1}e^{-90Kh}<\tau\) closes this by continuity. Both observations hold if the retained set is enlarged, and (20) can then be used by averaging the additional variables.

## 6. Simultaneous exclusion [proved]

If (7) fails then \(s\ge-4d\) by (6) and the profile bounds, and \(s\le1+g\). For the lower bound note that (10) holds up to the harmless taper errors in the oscillating stacks, or directly use \(|q'|\le d/10\) from their first two derivatives and the constant tapers. Replace \(s\) by a fixed Dirichlet label as in §3.2 and call the replacement \(s\) for the rest of this section. By the choice of \(\rho\), the larger horizontal momentum is at least \(k_0\). Call its axis \(i\), and the other axis \(j\). Replace only the latter squared level by its double-period Dirichlet label. We have the following necessary witness conditions, with \(k\) the omitted quasi-periodic momentum and \(l\) the labeled Dirichlet momentum,
\[
 k_0\le k\le1.02,\quad 0<l\le k+a,\qquad
 |k^2+l^2+s-1|\le 2g .
 \tag{23}
\]
Indeed the two squared errors are at most \(2\tau<g\) and \(\sqrt{\tau}<a\).

Index events by the choice of axes, one vertical label in \([-0.01,1.05]\) and one horizontal Dirichlet index for \(l\), using only indices admitting (23) at some phases. With \(l^0\) the free value from (14), put
\[
 k^0=\sqrt{1-s-(l^0)^2}.
\]
This is positive and \(|k-k^0|\le10a\): use (14), \(l\le k+a\), and \(g\ll k_0 a\), quantitatively \(g\le10^{-6} k_0 a\) by (5). The **event** is existence of any witness at any completion of the following retained coordinates,
\[
 \begin{array}{ll}
  \text{axis }j:& |b\kappa-l^0|\le 5W\text{ for some integer }1\le b\le n_0,\\
  \text{axis }i:& |b\kappa-k^0|\le 5W\text{ for some integer }1\le b\le n_0 .
 \end{array}
 \tag{24}
\]
There are at most \(h^{55}\) of these coordinates per event by the mesh. The events are compact projections as in S7.2. In particular for quasi-periodic membership at unspecified multiplier one can use the closed condition \(|\operatorname{tr}T|\le2\) for the real unit-determinant period transfer. The Dirichlet momenta depend continuously on the phases, are strictly positive on the compact phase space and have only finitely many relevant indices.

For a fixed event choose a dyadic \(D\) (a power of two) with \(D\le k^0<2D\), so \(k_0/3\le D\le 2\). The probability of the event is at most
\[
 p_D=M h^{200}g/D .
 \tag{25}
\]
To see this, fix the retained variables on \(j\). Setting its other phases to \(\pi/2\) changes \(l\) by at most \(\tau\), by (14), (17) and (19) throughout the variation. Thus over all witnesses the diameter of \(k\) is at most \(20g/D\), by (23). If there is any witness choose one such \(k_*\) before sampling any coordinates on \(i\), allowing all completions. Apply the two observations after (22) and then (20) with \(\epsilon=30g/D<a^2/2\). The support (24) includes all coordinates required for this \(k_*\). The probability bound on every section proves (25) by integration, with no measurable selection needed.

### 6.1 Number of neighboring events

Fix one phase coordinate. For each \(D\), the number of events involving it in (24) is at most
\[
 h^{200}MN D\,d\sqrt a .
 \tag{26}
\]
The number of dyadic \(D\)'s is at most \(h^3\). All counts below include multiplicities.

On axis \(j\), for each harmonic at most \(h^{45}M a\) indices are possible by (14) and (24). There are at most \(h^{32}N\) vertical indices in total, or \(h^{34} N(D^2+d^2)\) when \(D<1/16\), by (11) since then \(0\le1-s\le 12D^2\). Use \(a\le d\sqrt a\) and \(d^2\le D\) by (5). This proves (26) in this role.

On axis \(i\), fix a harmonic and put \(P_*=b\kappa\), \(L=h^{45}Da\). By (24),
\[
 |(l^0)^2-(1-s-P_*^2)|\le L,\qquad 0\le l^0\le 3D .
\]
Write \(y=1-s-P_*^2\). For \(|y|\le2L\), each vertical label allows at most \(10M\sqrt L\) horizontal indices. For \(y\in[Y,2Y]\), \(Y\ge 2L\), the count is at most \(10 M L/\sqrt Y\). These follow by counting the grid of spacing \(\pi/(2M)\) after taking square roots, with the extra one absorbed. Negative \(y<-2L\) cannot occur. Use dyadic windows starting at \(2L\) up to \(12D^2\), at most \(h^3\) in number.

* For \(D\ge1/16\), (11) bounds the first product by \(100 h^{30}MN(L+d\sqrt L)\), and each other product by \(100 h^{30}MN(L+d L/\sqrt Y)\). Both fit (26) after summation, since \(D\) is bounded above and below and \(a\le d^2\).
* For \(D<1/16\) all retained \(s\)'s are in \([0.9,1.05]\). Intersect the windows with this range. The second estimate of (11) now gives at most \(100 h^{30}MN(L^{3/2}+d^2\sqrt L)\) and \(100 h^{30}MN(L\sqrt Y+d^2L/\sqrt Y)\) respectively. Use \(Y\le 12D^2,\ L\le D^2\) and \(d^2\sqrt{Da}\le D d\sqrt a\) since \(D\ge d^2\).

The powers of \(h\) in (26) include both roles, the sum over harmonics and dyadic windows, the two vertical types and axis choices. This proves (26).

### 6.2 Choice of phases

Connect events with a shared coordinate. Every event is independent of the collection of all its nonneighbors. Give each weight \(2p_D\). By (24)–(26), the sum of neighbor weights for any event is at most
\[
 2h^{458}M^2 N\,g d\sqrt a
 \ \le\ 16 h^{578}t <1/2 .
 \tag{27}
\]
The power of \(t\) follows from \(M^2N\le8h^{120}a^{-4}d^{-3}\) and \(a=t^{2R+2}\). All individual weights are less than \(1/2\). The elementary conditional probability induction in S8 now applies: conditional on avoidance of any subset of other events, the probability of a given event is at most its weight. Induct on the conditioning set size, conditioning first on nonneighbors, and using the induction hypothesis and union bound to give conditional probability at least \(1/2\) of avoiding the remaining neighbors. The conditioning probabilities are positive by the same induction. Hence there is a choice avoiding the whole finite list. This proves (7).


## 7. Realizing the auxiliary operator to finite order [proved]

This is the main change from the earlier diagonal-tensor construction. We use real symmetric electric tensors as an intermediate step. They may oscillate on the small scale \(t\). There is no magnetic coefficient in the realizing medium. We need to approximate an inverse at frequency 1 on data of bounded Fourier support. The following algebra uses only finite expansions. Section 8 gives bounds for every truncation.

### 7.1 A change by gradients

For formal calculations use \(t\) as indeterminate, keeping fixed the already chosen functions \(w/a,(m-1)/d,\chi/d^2\) on the cell. Thus \(w\) starts in degree \(2R+2\), \(m-1\) in degree \(R\), and \(\chi\) in degree \(2R\). Use ordinary compositions of differential operators, with their formal adjoints in Lebesgue measure. Truncate nonnegative powers after \(K\). Multiplication is associative modulo higher powers. At evaluation the indeterminate returns to its value in (1). Write \(p=-i\nabla\) in polynomial symbols, with coefficients placed on the left after using the product rule. A term \(t^j p^\alpha\) has **weight** \(j-|\alpha|\). Weights add under composition except that each derivative falling on a coefficient raises the weight by one.

For the following matrix \(V\), \(\nabla w\) denotes the Jacobian of \(w\), which is diagonal. A row such as \(w^{\mathsf T}\) in an operator product is multiplication followed by contraction. Direct expansion gives
\[
 \begin{split}
 V&=(\operatorname{div}w+|w|^2)I-2\nabla w-ww^{\mathsf T},\\
 P&=C^2+\nabla w^{\mathsf T}-w\operatorname{div}+V-{\cal M},\\
 B_0&={\cal M}-V-q(e_3 w^{\mathsf T}+w e_3^{\mathsf T}),\qquad
 {\cal R}=I-\nabla(w^{\mathsf T}/m).
 \end{split}
 \tag{28}
\]
In the second line \(\nabla w^{\mathsf T}\) is the operator \(u\mapsto\nabla(w\cdot u)\). For example \(w\times Cu=\nabla(w\cdot u)-(\nabla w)u-(w\cdot\nabla)u\), so the transport derivative cancels in the commutator. Since \(C\nabla=0\),
\[
 ({\cal R}^{-1})^*P{\cal R}^{-1}=C^2-B_0+\Gamma ,
 \qquad\text{all terms of }\Gamma\text{ have weight }>4R .
 \tag{29}
\]
Indeed \({\cal R}^*=I+(w/m)\operatorname{div}\). Expanding \({\cal R}^*B_0{\cal R}\), the terms from \(mI\) linear in the change are
\[
 -\nabla w^{\mathsf T}+w\operatorname{div}
   +q(e_3 w^{\mathsf T}+w e_3^{\mathsf T}).
\]
The \(q\) terms cancel. All the terms with two changes have weight at least \(4R+2\). A single change applied to \(B_0-mI\) has weight at least \(4R+1\). This proves (29) on multiplying out the formal inverses by geometric series. In particular it was not necessary to approximate a perturbation of weight \(2R\) involving derivatives.

### 7.2 Formal elimination of the fast Fourier modes

Consider a tensor of the form
\[
 {\cal E}(x)=I+\sum_{\nu\in\mathbb Z^3} e^{i\nu\cdot x/t} V_\nu(x),
 \quad
 V_\nu=t^{2R}\left(A_\nu+\sum_{b=1}^{K-4R}t^b X_{\nu b}(x)\right)
 \quad(\nu\ne0).
 \tag{30}
\]
Here \(x\) now denotes the three coordinates. Only finitely many frequencies occur, and all coefficients are symmetric matrices with \(V_{-\nu}=\overline{V_\nu}\). The constant matrices \(A_\nu=A_{-\nu}\) are real. The slow term \(V_0\), specified below, starts at degree \(R\). Periodicity follows from the rounding of \(M,N\).

For \(\nu\ne0\), use the Taylor polynomial in \(t\) of
\[
 G_\nu(t,p)=
 \frac{t^2 I-(\nu+t p)(\nu+t p)^{\mathsf T}}
      {|\nu+t p|^2-t^2}.
 \tag{31}
\]
This is the free inverse of \(C^2-I\) on that fast mode. In a polynomial identity, \(|p|^2=\sum p_j^2\). The term in degree \(j\) is a matrix polynomial in \(p\) of degree at most \(j\). Its top homogeneous part, denoted \(G_{\nu j}^{\rm top}\), is the degree \(j\) Taylor term of
\[
 F(\nu+p)=-\frac{(\nu+p)(\nu+p)^{\mathsf T}}{|\nu+p|^2}.
\]
Thus \(G_\nu\) has nonnegative weights.

To extend slow data into fast modes define \(J_0=I\) and
\[
 J_\nu=G_\nu\sum_\mu V_{\nu-\mu}J_\mu\quad(\nu\ne0),\qquad
 P_{\rm eff}=C^2-I-V_0-\sum_{\nu\ne0} V_{-\nu}J_\nu .
 \tag{32}
\]
This is recursion in positive degree, so every coefficient is a finite sum, and each nonzero \(J_\nu\) for \(\nu\ne0\) starts in degree at least \(2R\). The last sum expands into paths leaving zero, passing only through nonzero modes and returning to zero. A path contributes the successive multiplication operators \(V\) with one \(G\) at each intermediate mode, in composition order. For example the two-step sum is \(\sum_{\nu\ne0} V_{-\nu}G_\nu V_\nu\). The effective operator is formally self-adjoint, by reversing paths, since the \(G_\nu\) are Hermitian polynomial multipliers and \(V_\nu^*=V_{-\nu}\). It is real in ordinary derivative coordinates by conjugating and negating the fast indices, using \(G_{-\nu}(t,p)=G_\nu(t,-p)\). These statements hold after truncation in \(t\).

### 7.3 A constant set of fast modes

We require two properties. First, the constant contribution
\[
 S(t,p)=\sum_{\nu\ne0} A_\nu G_\nu(t,p)A_\nu
   =A(|p|^2,t)I+H_1(|p|^2,t)pp^{\mathsf T}
 \tag{33}
\]
is isotropic to order \(K\), with scalar polynomials in the display. Second, simultaneous arbitrary top symbols can be achieved by a linear variation of the amplitudes. Precisely, the real-linear map from complex symmetric \(X_\nu\) with \(X_{-\nu}=\overline{X_\nu}\) to the list
\[
 \left(
 \sum_{\nu\ne0} X_{-\nu}G_{\nu j}^{\rm top} A_\nu+
                      A_\nu G_{\nu j}^{\rm top} X_\nu
 \right)_{0\le j\le K}
 \tag{34}
\]
is onto the following space. The entry in degree \(j\) is an arbitrary homogeneous matrix polynomial of degree \(j\) in \(p\), real symmetric for even \(j\) and purely imaginary skew-symmetric for odd \(j\). Both summands in (34) are inside the sum. We construct such a set and bound its size and a fixed right inverse.

Put \(D=10K\). Use a rational net of unoriented unit vectors \(u_\ell\), of size at most \(D^{45}\), sufficient to sample both antipodes at geodesic distance \(\le10D^{-20}\) on the sphere. For example, apply
\[
 (x,y)\mapsto(2x,2y,1-x^2-y^2)/(1+x^2+y^2)
\]
to a square mesh of step \(D^{-20}\) on \([-1,1]^2\), removing antipodal repetitions. The unit disk maps onto the upper hemisphere, and the length distortion is at most 2 by differentiation. Denominators are at most \(3D^{40}\).

There are weights \(c_\ell\ge D^{-8}/\#\{\ell\}\), summing to one, integrating exactly the restrictions of even polynomials of degree at most \(D\) against normalized surface area. Here is an elementary verification. Any such restriction \(f\) of mean zero and sup norm one has both signs with magnitude at least \(D^{-6}\) on the net. On each great circle its trigonometric polynomial has coefficients of modulus at most one, hence derivative at most \(D(D+1)\). At a point of modulus one the same sign with magnitude at least \(1/2\) persists on a cap of radius \(1/(4D^2)\), of normalized area at least \(1/(200D^4)\) by the cosine formula. The opposite extremum has magnitude at least \(1/(400D^4)\) by zero mean. The net preserves the asserted smaller bounds. It follows that the mean functional, after reserving mass \(D^{-8}\) spread uniformly over the net and renormalizing the remainder, still lies between the minimum and maximum evaluations on every restriction. By finite-dimensional convexity it is a convex combination of evaluations. Indeed if a point were outside their convex hull the direction from its nearest point in the compact hull would strictly separate it. This gives the claimed weights. In particular vanishing of an even polynomial of degree \(\le D/2\) on the net implies vanishing on the sphere, by its square. The same holds for an odd one.

Let \(F_0\) be the product of the denominators of the net points (one common denominator per point), \(L_0=2^{D^6}\), and \(S_b\), \(1\le b\le6\), the Frobenius orthonormal basis of real symmetric matrices consisting of the diagonal units and \((E_{ij}+E_{ji})/\sqrt2\) for \(i<j\). For each \(b\), find positive numbers \(v_{lb}\), \(1\le l\le K+1\), with
\[
 \sum_l v_{lb}(l+b/L_0)^{-j}
   =(K+1)^{-1}\sum_{l=1}^{K+1}l^{-j},\qquad 0\le j\le K .
 \tag{35}
\]
The unshifted Vandermonde inverse has row sums at most \(2^{D^4}\), by the product of differences (each at least \((K+1)^{-2}\)) and the cofactor bound \((K+1)!\). The shift costs at most \(6K(K+1)/L_0\) in matrix row-sum norm. The geometric series for the perturbed inverse gives \(v_{lb}\ge1/(2(K+1))\), starting from uniform weights.

Take the distinct integer modes
\[
 \nu=\pm F_0(L_0 l+b)u_\ell,\qquad
 A_\nu=D^{-60}\sqrt{c_\ell v_{lb}}\,S_b .
 \tag{36}
\]
There are at most \(D^{48}\) modes, \(|\nu|\le2^{D^{51}}\), and \(\sum\|A_\nu\|\le D^{-10}\). In degree \(j\) of (31) the radial factor is \(|\nu|^{-j}\) by scaling. On the unit sphere the angular degree is at most \(j+2\), by expansion of the denominator. The two signs and the quadrature thus give the spherical average, and (35) gives the same radial moment for each basis matrix. The sum \(\sum_b S_b X S_b\) is independent of the orthonormal basis. Hence the matrix polynomial (33) transforms under every rotation or reflection by simultaneous change of \(p\) and conjugation. Evaluating at \(p=(u,0,0)\) gives a diagonal matrix with equal last two entries, all even polynomials in \(u\), equal at zero. The difference of the first two is divisible by \(u^2\), proving (33), including polynomiality and the same bound \(j\) on the degree in \(p\).

To prove the surjectivity in (34), pair opposite modes. A real perturbation gives the symmetric sum in even degrees and an imaginary one the skew difference in odd degrees, with factor two. For each \(\ell,b\) the \(K+1\) radii allow arbitrary independent choices in each degree by the Vandermonde inverse, absorbing the nonzero factors in (36). Thus at a fixed direction and degree we may use any real symmetric matrix in the first factor in place of \(S_b\), and independently any real symmetric perturbation. Using \(u u^{\mathsf T},v v^{\mathsf T}\), we get
\[
 (u v^{\mathsf T}\pm v u^{\mathsf T})\,
       u^{\mathsf T}G_{u_\ell j}^{\rm top}(p)v ,
 \tag{37}
\]
with a factor \(i\) in the skew case. It suffices to take \(u,v\) coordinate unit vectors.

For each of these pairs the scalar polynomials in (37) span **all** homogeneous polynomials of degree \(j\). Otherwise some nonzero homogeneous constant-coefficient operator \(P_j(\partial)\) of order \(j\) would annihilate \(f(x)=(u\cdot x)(v\cdot x)/|x|^2\) at all net points. This is the Taylor coefficient pairing, with any factorials absorbed in the functional. The restriction of \(P_j(\partial) f\) to the sphere has parity \(j\) and degree at most \(j+2\), so it vanishes there and by homogeneity everywhere away from zero. This is impossible. To see it, let \(r=|x|^2\), \(H_2=(u\cdot x)(v\cdot x)-(u\cdot v)r/3\). Write \(P_j(x)=r^b T(x)\) with \(r\) not dividing \(T\). For \(j=0\) the assertion is immediate. Otherwise the constant part drops out. Since \(H_2\) is harmonic,
\[
 \Delta(H_2 r^{-m})=(-2m)(5-2m)H_2 r^{-m-1}
 \quad(m=1,2,\ldots).
\]
Thus after \(b\) Laplacians a nonzero multiple of \(H_2 r^{-b-1}\) remains. Applying \(T(\partial)\) of degree \(l=j-2b\) and multiplying by \(r^{b+1+l}\) leaves modulo \(r\) a nonzero constant times \(H_2 T(x)\). Indeed only derivatives all hitting the denominator can survive the reduction. The quadratic \(r\) is prime here: a real quadratic of rank three and positive definite cannot factor into linear forms, and real polynomial rings have unique factorization. Neither factor is divisible by \(r\). This proves the span and (34).

### 7.4 Matching the weight orders

Put \(r=|p|^2\) in the next formulas. Define self-adjoint constant-coefficient polynomials
\[
 L=\frac{A(r,t)-A(1,t)}{r-1}(I-pp^{\mathsf T})-H_1(r,t)pp^{\mathsf T},
 \quad Q=(I-t^{4R}L)^{1/2}
\]
with the square root expanded at the identity. Both have nonnegative weights since the quotient lowers the degree in \(p\) by two. The identity
\[
 (C^2-I)L=S-A(1,t)I
\]
follows by multiplying by \((r-1)I-pp^{\mathsf T}\), the symbol of \(C^2-I\). Set
\[
 V_0=B_0-I-t^{4R}A(1,t)I,\qquad {\cal U}={\cal R}^{-1}Q .
\]
We claim that the \(X_{\nu b}\) can be chosen so that
\[
 P_{\rm eff}={\cal U}^* P{\cal U}\pmod {t^{K+1}} .
 \tag{38}
\]
With zero corrections in (30), the left side equals \(C^2-B_0-t^{4R}(S-A(1,t)I)\) up to weights \(>4R\), since every additional multiplication in a path costs at least \(R\). The right side is \(Q(C^2-B_0+\Gamma)Q\) by (29). The term \(Q(C^2-I)Q\) gives exactly the stated subtraction, and \(B_0-I\) has weight at least \(R\). This proves matching through weight \(4R\).

Suppose all weights below \(4R+b\) match, \(1\le b\le K-4R\). At weight \(4R+b\), for each degree \(j\) in \(p\) there is just the power \(t^{4R+b+j}\), with \(0\le j\le K-4R-b\). Its coefficient in the difference is Hermitian and real for even \(j\), purely imaginary for odd \(j\). Indeed both operators are real and formally self-adjoint, and all derivatives of coefficients in taking adjoints would come from lower weights of the difference. Changing \(X_{\nu b}\) changes these symbols by the negative of (34), pointwise in the slow variable. Only the two-step path with one constant amplitude and the top term of \(G_\nu\) contributes: derivatives hitting amplitudes, lower polynomial degrees in \(G_\nu\), and additional positive degrees in the amplitudes all raise the weight. Use a fixed real right inverse in (34), with zeros for unneeded degrees, to match the list. Periodicity and smoothness to the orders required follow by these finite operations. This completes the induction and proves (38).


## 8. Error bounds and a gap for the electric tensor [proved]

### 8.1 Size of finite operations

Here and below \(D=10K\) in estimates of finite-dimensional constants. We supply generous bounds to make the threshold (1) explicit. The oscillations in (30) are kept **outside** all slow coefficient norms.

First, a right inverse in (34) can be taken with entries \(\le 2^{D^{80}}\) in modulus. Use ordinary monomial coordinates and real and imaginary symmetric matrix units, omitting redundant rows in the required output. Absorb the scalar multipliers of the integer symmetric units in (36) into the unknowns. These factors have inverse at most \(D^{100}\), by (35) and the quadrature lower bound. After dividing odd rows by \(i\) the matrix is rational. Each entry has numerator and denominator bounded by \(2^{D^{55}}\) in absolute value. Indeed the common denominator for a single frequency through degree \(K\) divides \((|\nu|^2)^{K+1}\), by expanding the inverse denominator in (31) in a geometric series. The numerators are bounded by \((100(1+|\nu|)^4)^{2K+4}\), using the sum of coefficient magnitudes in products. There are at most \(D^5\) rows. Select an invertible square minor and put all unused coordinates to zero. The product of all denominators of the minor bounds the reciprocal of its nonzero determinant, and the factorial bound on cofactors now gives the stated bound. This supplies a fixed inverse without any dependence on the slow position or period.

For specificity we detail the following size convention for the finite expansions. In (28)–(38), all slow coefficients of each truncated operator and their derivatives through order \(100K\) are bounded by \(h\). The same bound can be used after summing the absolute values over all mode, coefficient and matrix indices, and for the finite products below if expanded before discarding powers. One way to verify this is the following elementary majorant calculus.

1. Start at \(B_1=2^{D^{100}}\). This bounds the normalized inputs through \(100K^3\) derivatives, all entries just estimated, the Taylor multipliers (31) at all needed intermediate frequencies, and the constants and polynomials in (33). For (31) a path of order at most \(K\) visits only \(|\nu|\le K2^{D^{51}}\), and the nonzero integer squared lengths are at least 1. For (33) one may evaluate on the first axis as in its proof, using addition and division by the monomial \(u^2\) after subtraction. The divided difference in §7.4 is just summation of coefficients.
2. In a round one can form sums of products of at most \(10K\) previously bounded factors, including derivatives coming from composition. If the current bound is \(B\ge B_1\), replace it by \(B^{100K}\), allowing a loss of \(50K\) available coefficient derivatives. For the expansions here the total derivative order of factors acting as differential operators in any one such product is at most \(20K\). In a path this follows by summing the orders of the \(G\)'s, bounded by the total degree. In a single truncated inverse or square-root series the positive-degree factors also have order at most their degree. Direct products of the already truncated operators used below involve at most ten operators of order \(\le K+2\) each. For an explicit count, in a path or geometric or binomial expansion of length at most \(K\), at most \(D^{50}\) choices of a mode increment occur per factor. Each polynomial of degree \(\le K+2\) in \(t,p\) has at most \(D^6\) matrix and monomial positions. Intermediate frequencies are determined by the increments. For any fixed differentiated product each of at most \(100K^3+20K\) derivatives can be assigned to one of at most \(10K+1\) factors, including the final argument. Thus a bound for the number of summands, allowing matrix summations, the inverse matrix, all output indices and an additional factor for scalar binomial coefficients, is
\[
 (D^{100})^{20K}(20K+2)^{200K^3}\,2^{20K}<B_1.
\]
This deliberately counts different ways of distributing the derivatives separately. Coefficient norms times this bound fit in \(B^{100K}\).
3. Fewer than \(100K\) rounds suffice. For instance form \(m^{-1},B_0,{\cal R},{\cal R}^{-1},Q,Q^{-1},{\cal U},{\cal U}^{-1},V_0,{\cal U}^*P{\cal U}\) with at most 40 initial rounds, using the geometric or binomial formula for each series. At each of at most \(K\) induction steps use the expanded paths in (32), subtraction, and the fixed inverse (34), with at most five rounds. A further 40 rounds cover the final paths and the compositions used in §8.3. The loss \(5000K^2\) leaves more than \(100K\) derivatives. The bound \(B_1^{(100K)^{100K}}\) is less than \(H^{1/10}\) by (1), leaving room also for sums over orders and indices as above.

In particular, summing the actual truncated tensor (30) gives
\[
 \|{\cal E}-mI\|_\infty\le 5d^2 .
 \tag{39}
\]
In fact \(\chi\) costs at most \(d^2\) and the constant fast amplitudes at most \(D^{-10}d^2\). All other terms start at degree at least \(2R+1\) with total coefficients bounded by \(h\), so (5) applies. The tensor is real symmetric and uniformly positive.

### 8.2 Regularity at the same inverse cost

Write \(H^j\) for the cell Sobolev norm defined by Fourier weights \((1+|p|^2)^{j/2}\), with quasi-momenta included. We have, for \(0\le j\le30K\),
\[
 \|P^{-1}f\|_{H^j}\le h\,g^{-1}\|f\|_{H^j}.
 \tag{40}
\]
Here is a proof to make clear that iterating regularity does not raise the power of \(g^{-1}\). Put \(u=P^{-1}f,\ v=C_-u\). Both \(L^2\) norms together are \(\le100g^{-1}\|f\|\) by (9) and the form identity. We have distributionally
\[
 \begin{array}{ll}
 Cu=v+w\times u,& Cv=f+{\cal M}u-w\times v,\\
 \operatorname{div} v=w\cdot v,&
 \operatorname{div}({\cal M}u+f)=-w\cdot({\cal M}u+f).
 \end{array}
\]
Use \(\operatorname{curl}w=0\) in the last two identities. At step \(l+1\) the curls give the transverse \(H^{l+1}\) norms using \(H^l\) on the right, while the divergences control the longitudinal parts of \(v,{\cal M}u+f\) likewise. This follows frequency by frequency, using the \(H^l\) norms for \(|p|\le1\), hence no inverse smallest nonzero frequency occurs. With \(\Pi_L\) longitudinal projection, zero at \(p=0\), we have
\[
 [I+\Pi_L({\cal M}-I)]u
 =(I-\Pi_L)u+\Pi_L({\cal M}u+f)-\Pi_L f .
\]
The left multiplier perturbation has norm at most \(2^{K^{20}}d<1/2\) on \(H^{l+1}\) by the derivative bounds in §2, the product rule and \(\|\Pi_L\|\le1\). More explicitly, the Fourier weighted norm is equivalent to the sum of the \(L^2\) norms of derivatives through order \(l+1\) with factors at most \(10^{2(l+2)}\) by multinomial expansion. Thus inversion on \(H^{l+1}\) by the geometric series agrees with that on \(L^2\). The new norms of \(u,v\) together are bounded by \(2^{K^{25}}\) times their old norms plus the same factor times \(\|f\|_{H^{l+1}}\). Iterating through \(30K\) and using (1) gives (40).

### 8.3 From the polynomial identity to the actual equation

Use all truncated operators as evaluated polynomials. For any \(f\) supported in the cell Fourier modes \(|p|\le2\), set
\[
 B_1'=[{\cal U}^{-1}]_{\le K},\qquad
 y=P^{-1}(B_1')^* f,\qquad v=B_1' y,\qquad
 {\cal J}v=\sum_{\nu} e^{i\nu\cdot x/t} J_\nu v .
\]
The brackets mean truncation in \(t\). The inverse \(B_1'\) here is a finite differential operator. We never invert a high-order truncation as a differential equation. The estimates in §§8.1–8.2 give
\[
 \|y\|_{H^{30K}}\le h^4 g^{-1}\|f\|,\qquad
 \|v\|_{H^{20K}}+\|{\cal J}v\|\le h^{10}g^{-1}\|f\|.
 \tag{41}
\]
Indeed a truncated factor of order \(\le K+2\) costs at most \(h^2\) from \(H^{j+K+2}\) to \(H^j\) here, by the product rule and the preceding coefficient bounds. On the input use \(\|f\|_{H^{40K}}\le 5^{20K}\|f\|\). The last oscillatory sum uses only \(L^2\) after the slow differential operators and the triangle inequality.

We claim
\[
 \|(C^2-{\cal E}){\cal J}v-f\|\le h^{30}t^{K-1}g^{-1}\|f\| .
 \tag{42}
\]
For the zero mode of the formal expansion, (38) gives \(P_{\rm eff}B_1'={\cal U}^*P\) through degree \(K\). This polynomial identity acts on the actual function \(y\). The undiscarded product \({\cal U}^*P y={\cal U}^*(B_1')^* f\) equals \(f\) through degree \(K\), with all remaining coefficients bounded as in §8.1. Here \(P\) is already its exact polynomial in \(t\). These two truncation errors cost at most \(h^8t^{K+1}g^{-1}\|f\|\) by (41).

For each nonzero mode, conjugating \(C^2-I\) by its exponential amounts to replacing \(p\) by \(p+\nu/t\). The coefficient of that exponential in \((C^2-{\cal E}){\cal J}v\) is therefore
\[
 \left[\big((|p+\nu/t|^2-1)I-(p+\nu/t)(p+\nu/t)^{\mathsf T}\big)J_\nu
                 -\sum_\mu V_{\nu-\mu}J_\mu\right]v .
\]
By (31)–(32) all powers below \(K-1\) vanish, even with the two lost powers on differentiating the exponential. This includes modes that occur only in the product beyond the truncation. The actual zero-mode coefficient is the product in (32) before its final truncation, adding only powers \(>K\). The bounds of §8.1 apply to all these products including the factors \(\nu,\nu^2\), with at most \(2K+2\) slow derivatives on \(v\). By (41) their total remaining norm is at most \(h^{20}t^{K-1}g^{-1}\|f\|\). This proves (42). Neither independence nor orthogonality of the terms with different fast modes was used. In particular the argument allows overlapping Fourier supports of the slow functions.

Suppose now that a normalized electric eigenfield \(E\) of the actual tensor satisfies \(C^2 E=\lambda {\cal E}E\) with
\[
 |\lambda-1|\le b_*=t^{9R+9}.
\]
With \(f\) its orthogonal projection onto \(|p|\le2\), \(\|f\|\ge0.9\). Indeed on the other frequencies the free inverse of \(C^2-I\) has norm \(\le1\), while \(\|\lambda{\cal E}-I\|_\infty\le4d\) by (39). Pair (42) with \(E\) and move \(C^2-{\cal E}\) to \(E\); the test field in (41) has \(H^2\) regularity. We get
\[
 0.81\le\|f\|^2\le 2b_* h^{10}g^{-1}+h^{30}t^{K-1}g^{-1}<0.1 ,
\]
a contradiction by (4)–(5). Every positive magnetic fiber eigenvalue would give such an electric field by \(E={\cal E}^{-1} C H_{\rm mag}\), as in B2.3. This proves uniform exclusion on the closed interval \(1\pm b_*\) for the tensor in (30).

## 9. Scalar realization and actual gap [proved]

All scalar contrasts and period estimates in this section refer to the original physical coordinates. We give details because the tensor (30) has non-diagonal entries. Approximate it and \(m\) by their values at points in a fine partition of the cell into boxes, extending periodically. Call these piecewise constant functions \({\cal E}_c,m_c\). They obey (39), and the uniform errors can be made less than \(b_*/100\) by continuity for the chosen parameters. The magnetic fibers for \({\cal E}_c\) still miss \([1-b_*/2,1+b_*/2]\): the positive tensor lower bound is \(>1/2\), so their ordered form eigenvalues differ by factors between \(1-b_*/10\) and \(1+b_*/10\) by min–max.

Put \(c_0=1+\delta/2\). In each open box choose an orthonormal eigenbasis \(e_j'\) for \({\cal E}_c\) with eigenvalues \(a_j\), and put
\[
 F=m_c+10d^2,\quad \rho_j'=\sqrt{1-a_j/F},\qquad
 \varepsilon_l(x)=c_0 F\prod_{j=1}^3
   (1+\rho_j' S(l x\cdot e_j')),\qquad l=1,2,\ldots ,
 \tag{43}
\]
where \(S\) is the unit-period square wave of B2.2. Define on the cell and extend periodically. Values on the boundaries may be set to one. By (39), \(|F-1|\le3d,\ 0\le\rho_j'\le 5d\). The factors besides \(c_0\) give a product between \(1-30d\) and \(1+30d\), so \(1\le\varepsilon_l\le1+\delta\) by \(d\le\delta/1024\).

For sufficiently large \(l\) all scalar magnetic fibers miss the closed interval
\[
 \left[(1-b_*/2)/c_0,\ (1+b_*/2)/c_0\right].
 \tag{44}
\]
Use the compactness argument of B2.2 for a sequence of hypothetical eigenfields with convergent multipliers and levels, in the periodic gauge. It gives strong \(L^2\) convergence of norm-one magnetic fields, weak convergence of their curls and of the corresponding electric fields, and bounded ordinary divergence of the curls and ordinary curl of the electric fields. The identification of the weak limits is local to each open box. There use the correctors \((1-\rho_j' S(l x\cdot e_j'))e_j'\) and their products with \(\varepsilon_l\). They have zero curl and zero divergence, respectively, in the open box, and have weak limits \(e_j'\) and \(c_0 a_j e_j'\) there by periodic averaging in rotated coordinates. For a smooth test supported inside the box one can cut these fields off outside the support with a smooth cutoff before using the Fourier div–curl argument in B2.2; the new derivatives are bounded in \(L^2\). Hence the limiting constitutive equation holds almost everywhere in all boxes, which suffice up to null sets. The weak curl equations themselves were taken on the entire cell. This would yield a norm-one eigenfield of \(c_0{\cal E}_c\) in (44), impossible. This also explains why commensuration of the local rotations with the period lattice is unnecessary.

Section B2.1, unchanged for rectangular cells by using the three corresponding reciprocal steps, now supplies a genuine bounded open gap with positive spectral endpoints containing the interior of (44). The relative width of (44) is \(b_*\ge t^{9R+10}\); enlarging an interval only increases the endpoint ratio and the relative width. Its containing gap has midpoint at most 3 as in B2.1, so the side lengths in wavelengths are bounded by their physical lengths. This proves (2)–(3). \(\square\)


## 10. Costs, failed approaches and verification

**Proved, accounting in this argument.** The construction uses full order \(d\) for the common vertical modulation, but only \(a=d^{2+2/R}\) in the horizontal first-order systems. The variable horizontal part becomes electric anisotropy through (28). The order \(d^2\) allowance in (39)–(43) and the small extra powers for field and oscillatory corrections account for most of the loss relative to a scalar construction. There is a second polarization cost in (10). The TM primary reflection strength vanishes to first order at \(\kappa^2=1/2\), the Brewster obstruction. Covering a neighborhood of width \(O(d)\) with stacks working at strength \(d^2\) costs a vertical length of order \(d^{-3}\) up to logarithms. The corresponding TE list alone could use the first two groups of stacks with length of order \(d^{-2}\) up to logarithms. The product of label and probability bounds in (27) is where these lengths affect the final power. These are costs of the proof. They do not establish an intrinsic lower limit on the contrast exponent.

**Refuted shortcuts and unsuccessful approaches.** A large transfer alone does not supply a point of simultaneously small data, by the constant solution of the free shear in B9. A primary harmonic proportional to \(d\) in (10) cannot be estimated from below by a fixed multiple of \(d\) through the Brewster point, since its coefficient there is zero. In using a diagonal projection in the off-resonance calculation of S3.3, the full second correction can have a resonant third harmonic. Its cubic part is left in the error there. In §4.3 the off-diagonal structure gives a direct truncation. For (29), leaving out the change of electric field would leave first-order differential terms of weight below the synthetic corrections in (32). The gradient change and (33) are both used before solving the linear equations. I found no justification for ignoring a general leading anisotropic background in those equations.

**Heuristic and open.** The periods and constants in (1)–(3) are very conservative. The theorem gives no positive lower bound on the smallest layer thickness. This earlier method leaves the quadratic conjecture and the power 5 target open. I also explored a second scale of controls in the earlier diagonal approach. Very narrow frequency selection in long spacers would require estimates on nonlinear interactions and the density of levels near zero local wave number. No such extra gain is used.

**Numerical.** Run `bash submission/scripts/run_tests.sh` at the repository root. The corresponding text files are in `submission/output/`. The following tests concern the new proof. All are small checks of ingredients. They use enlarged amplitudes, smaller grids, lower-order expansions or discrete operators and play no part in the deduction of (2).

* `test_mixed.py` compares the separated TE and TM blocks with the unreduced curl matrix and checks (8), (28) and the order of the error after the gradient change. In the sampled Fourier matrix the sorted spectra differed by less than \(4\cdot 10^{-14}\).
* `test_dirac.py` tests the two vertical resonances, the angular and weighted-eigenvalue estimates, (15) and (18)–(21), including sensitivity at a higher harmonic. A sign in the numerical comparison of the momentum derivative was corrected using the Wronskian in (18).
* `test_mixed_counts.py` tests dyadic packing, the two different counts in (26) and the power budgets at reduced size.
* `test_synthesis.py` tests Taylor coefficients of (31), ranks of the top-symbol variation in orders zero through three, shifted moment equations, isotropy, division by the free matrix and a finite Fourier elimination. The observed ranks were \(6,9,36,30\), the full row dimensions.
* `test_extension.py` uses matrix amplitudes with slow Fourier shifts to check the truncated extension and its two-degree loss on differentiation. It also tests rotated local fluxes and the pointwise contrast bounds in (43).
* Sections S9 and B10 describe the other scripts, including tests of the cutoff construction, phase crossing counts and conditional probability induction used here.

