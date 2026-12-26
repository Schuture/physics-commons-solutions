# Clipping the high peaks of an exact orbit

**Summary [proved].** An energy-grid construction gives
\(W_3(\delta)\ge 1.19\cdot10^{-5}\delta^2/\log\log(2/\delta)\)
for \(d=\log(2/\delta)\ge29500\). The change from one logarithm to two comes from clipping rare excursions of the one-dimensional potential. I preserve very low frequencies and prove that the other Fourier coefficients of the change are uniformly tiny. The central estimate is an \(L^p\) bound on the operator taking a change in the initial phase to the corresponding change in the potential over a period, with \(p\) of order \(\log n\). Interpolation at the **midpoints** of the spectral gaps expresses this derivative through a family of oscillating functions. A bound for integrals of the potential against short pieces of plane waves closes an estimate for their oscillations. The proof gives a large explicit threshold. It does not establish a constant multiple of \(\delta^2\).

## 1. Statement and inputs [proved]

Take
\[
 d=\log(2/\delta),\qquad n=\left\lceil 15500\log d/\delta^2\right\rceil,
 \qquad P=640n,\qquad L=\log n.
\]
The cell will be cubic, of side in \([P/8,P/4]\) actual midpoint wavelengths, giving a gap of relative width at least \(.185/n\). In the intermediate estimates we only need
\[
 L\ge 59000,\qquad L^{1300}\le n^{1/4},\qquad 2d-2\le L\le 3d.       \tag{C1}
\]
The second inequality follows by taking logs and using monotonicity of \((\log L)/L\), and the last bounds for the chosen \(n\) follow directly. Powers of \(L\) below are generous. Only §6 uses the improved marginal estimate of [ENERGY.md](ENERGY.md) and [POLE.md](POLE.md). Without those two inputs an alternative choice gives \(9.2\cdot10^{-7}\delta^2/\log\log(2/\delta)\), as detailed at the end.

Use [NOTES.md](NOTES.md) §§2–3 through (8) and [ACTION.md](ACTION.md) §§1–3 to choose edges \(a_i,b_i\) in the box (P1) with exact period \(P\). For an alternative using the derivative in [PERIOD.md](PERIOD.md) §§1–3, one can take \(P=2\cdot10^7 n\) throughout. The estimates below allow the entire range \(640n\le P\le 2\cdot10^7 n\), using (J6)–(J7) for the shorter periods. In particular
\[
 |na_i-(i-.75)|,\ |nb_i-i|\le.005,\quad
 m_i=(a_i+b_i)/2,\quad g_i=b_i-a_i,\quad k_i=\sqrt{m_i}.
\]
The initial linear phase \(\alpha\) is uniform on the torus of side \(2\pi\). Write
\[
 q(x)=U(\alpha+x\omega)=\sum_i 2(m_i-\mu_i(x)),\quad
 B(x)=\tfrac12\sum_i\mu_i'(x)/\mu_i(x),\qquad q=B'+B^2.                 \tag{C2}
\]
The last identity is (4) with \(B=y'/y\). The probability law is invariant under translation in \(x\). We have
\[
 \sigma(-\partial^2+q)\subset S_*=[0,\infty)\setminus\bigcup_i(a_i,b_i).
\]
Throughout, a norm on a vector is Euclidean, a matrix norm is its operator norm unless specified, and spatial \(L^2\) uses ordinary Lebesgue measure. Probability norms use the uniform phase. The goal is a smooth real periodic change \(\Delta\) such that
\[
 \|q+\Delta\|_\infty\le .33\delta,\qquad
 E\in\sigma(-\partial^2+q+\Delta),\ E\le2
 \quad\Longrightarrow\quad \operatorname{dist}(E,S_*)\le .005/n.        \tag{C3}
\]

## 2. An event controlling all the moving-root products [proved]

For the unmodified exact orbit we have deterministically
\[
 |q|\le1,\quad |q'|\le 7n,\quad |\mu_i'|\le4,\quad
 |B|\le n^3,\quad |B'|\le n^7,\quad |\nabla_\alpha q|\le n^6 .
\]
Indeed the enclosing intervals of width \(.76/n\) give the bound \(8.4 n\) on \(\Psi_i\) in PERIOD.md §4. For the phase derivative use the inverse matrix estimate in NOTES.md §3 with both product factors bounded by \(5n\), \(\sqrt{\mu_i/t}\le3\sqrt n\), and the off-diagonal ratio bounded by 4. These estimates also justify passing derivatives through the relevant expectations.

There is an event \({\cal G}\) of probability at least \(1-\exp(-10^6 L^2)\) on which, simultaneously for all \(x\),
\[
 \begin{split}
 &\left|\sum_{i\in J} n(\mu_i(x)-m_i)\right|\le 10^4 L\sqrt{|J|}
       &&\text{for all consecutive index sets }J,\\
 &\|q\|_\infty\le 2L^2/\sqrt n,\qquad \|B\|_\infty\le L^{8}/\sqrt n,\\
 &L^{-5}\le \prod_{j\ne i}\frac{|t-\mu_j(x)|}{\sqrt{(t-a_j)(t-b_j)}}\le L^5
       &&(a_i\le t\le b_i).
 \end{split}                                                            \tag{C4}
\]
We give the details of the probability estimate to avoid any independence assumption on the moving roots.

### 2.1 Consecutive sums

At fixed \(x\), condition on the roots outside \(J\). By (8) and the change to \(t_i=\mu_i\), compare the conditional law with the reference probability on \(J\) of density proportional to
\[
 \prod_{i<j,\ i,j\in J}(t_j-t_i)
    \prod_{i\in J}|R_J(t_i)|^{-1/2},\qquad
 R_J(z)=\prod_{j\in J}(z-a_j)(z-b_j).
\]
This is the law of (E2) in [ENERGY.md](ENERGY.md) in unscaled coordinates. Its mean of \(\sum_{i\in J}(t_i-m_i)\) is exactly zero. Here is a short verification. The monic polynomial \(C(z)=\mathbb E\prod_{i\in J}(z-t_i)\) for this law has integral zero against \(dt/\sqrt{|R_J(t)|}\) on each gap in \(J\). In that integral the product with the Vandermonde is alternating under interchanging \(t\) with the variable in the same gap. Thus the integral of \(C/\sqrt{R_J}\) around each cut vanishes, using the branch asymptotic to \(z^{|J|}\) for the square root. Integrating around all cuts shows that the Laurent coefficient of \(1/z\) is zero, proving the mean assertion.

For the reference law the proof of (9) in NOTES.md §4 applies without change to the influence matrix, since the only two-variable factors are differences. In either angular or root variables the row and column sums are below \(2/3\) by PERIOD.md §4. The oscillation of \(n(t_i-m_i)\) is at most .76. Thus, for \(s>0\), the reference tail of the absolute sum of these variables is bounded by
\[
 2\exp(-2s^2/(2.28^2 |J|)).
\]
The change of law adds a factor \(\prod_{i\in J}t_i^{-1/2}\) and, for each \(i\in J, j\notin J\), a factor \(|t_i-t_j|/\sqrt{(t_i-a_j)(t_i-b_j)}\). The first factor has log oscillation at most \(\tfrac12\log(5n)\), by telescoping \(b_i/a_i\le i/(i-1)\) after using \(b_1/a_1<5\). For each crossing pair at distance \(d_0=|i-j|\), the log oscillation is at most
\[
 -\tfrac12\log(1-.76^2/d_0^2)\le 1/d_0^2.
\]
Indeed the absolute log derivative in \(t_i\) is bounded by half the difference of the endpoint reciprocals, as in (P5). There are at most \(2d_0\) such pairs. The normalized change of density is at most \(\exp(6(1+L))\). Taking \(s=5000 L\sqrt{|J|}\) and using a union bound over \(J\) and a mesh of spacing at most \(n^{-10}\) with at most \(n^{12}\) points on the period circle gives failure probability below \(e^{-2\cdot10^6 L^2}\). The speed bound extends this to the full first line of (C4), hence also the estimate on \(q\).

### 2.2 Products and the sign estimate

For \(d_0=|j-i|<D=\lceil L^4\rceil\), each factor and its reciprocal in (C4) are at most \(\sqrt{d_0/(d_0-.76)}\). The product over those neighbors is at most \(5D\) in either direction, by telescoping after the first factor on each side. For \(d_0\ge D\) the log of each factor is
\[
 -\frac{\mu_j-m_j}{t-m_j}+r_j,\qquad |r_j|\le 4/d_0^2.
\]
This follows by expanding the logarithms, since \(|t-m_j|\ge(d_0-.39)/n\). On each side sum the linear terms by parts. If the far indices run from distance \(D\) to \(b\), the partial sum of \(n(\mu_j-m_j)\) through distance \(d_0\) has size at most \(10^4 L\sqrt{d_0}\). The coefficient \(1/(n(t-m_j))\) has size at most \(2/d_0\) and successive differences at most \(4/d_0^2\). The resulting bound on each side is \(120000 L/\sqrt D\). This proves the product estimate since \(5D\exp(240000/L+20/L^4)\le L^5\).

Conditional on the cosines of the angles at a fixed point, the signs of their sines are independent fair signs by (8). The formula
\[
 B=-\sum_i g_i\sin\phi_i\,\Psi_i/(4\mu_i)
\]
has summands of size at most \(4 L^5/\sqrt{ni}\) when the first line of (C4) holds at that point, by the product bound and \(\mu_i\ge .245 i/n\). Their squared bounds sum to at most \(L^{12}/n\). The conditional probability of exceeding \(L^{8}/(2\sqrt n)\) in absolute value is then at most \(2e^{-L^4/8}\), by \(\cosh t\le e^{t^2/2}\). Use only the first line at the individual mesh point when conditioning. The union over the same mesh and the deterministic bound on \(B'\) give (C4).

In particular invariance and (C2) imply
\[
 0\le\mathbb E q=\mathbb E B^2\le L^{17}/n,\qquad
 \mathbb P(|q-\mathbb E q|>u)\le 2\exp(-n u^2/11).                      \tag{C5}
\]
For the mean use the bad-event bound and deterministic \(|B|\). The tail is the full-law martingale estimate of PERIOD.md §4, using \(4.56^2/2<11\).

## 3. Exact interpolation for the phase gradient [proved]

Retain \(F(z,x)=\prod_i(z-\mu_i(x))\) from (6) and define
\[
 h_i(z)=\prod_{l\ne i}(z-m_l),\qquad
 f_i(x)=n F(m_i,x)/h_i(m_i),\qquad H_{ij}=L_j(h_i).
\]
Here \(L_j\) is the arcsine functional of PERIOD.md §1. Then
\[
 \partial_{\alpha_j}q=\frac1n\sum_i H_{ij} f_i',\qquad
 \|\operatorname{diag}(k_i)H\|\le L^2.                                 \tag{C6}
\]
To prove the formula, use \(v(z),T_0,w_i,s_i\) of NOTES.md §3. The polynomial \(\nabla_\alpha q\cdot T_0^{-1}v(z)\) agrees with \(F_x(z,x)\) at each \(z=\mu_i\), because its value there is
\[
 s_i w_i(\mu_i)g_i\sin\phi_i=-\mu_i'\prod_{l\ne i}(\mu_i-\mu_l).
\]
Both polynomials have degree below \(n\). Apply \(L_j\), which takes \(v\) to column \(j\) of \(T_0\), and interpolate \(F_x\) at the midpoints.

For the bound, at \(t\in[a_j,b_j]\),
\[
 \frac{|h_j(t)|}{w_j(t)}
 =t^{-1/2}\prod_{l\ne j}\left(1-\frac{g_l^2}{4(t-m_l)^2}\right)^{-1/2}
 \le 10t^{-1/2}.
\]
Indeed \(g_l/(2|t-m_l|)\le .38/(|l-j|-.39)\le .624/|l-j|\), and
\(-\log(1-u)\le u/(1-u)\). For \(i\ne j\) multiply by \(|t-m_j|/|t-m_i|\le .624/|i-j|\). This gives
\[
 k_i|H_{ij}|\le 100\sqrt{i/j}/(1+|i-j|).
\]
For \(i\le2j\) both row and column sums are at most \(500(1+L)\), which bounds the operator norm by Cauchy-Schwarz. For \(i>2j\) bound by \(200/\sqrt{ij}\) and use the sum of squares. This proves (C6).

### 3.1 A first-order system

On \({\cal G}\), \(\sup |f_i|\le L^5\) by (C4), since \(|h_i(m_i)|\) dominates the product of the corresponding geometric means. In the rest of this section work on this event. Write \(k=k_i,f=f_i\) and introduce
\[
 g=(f'-2Bf)/(2k),\quad j=f+g'/k.
\]
Then
\[
 f'=2Bf+2kg,\qquad g'=k(j-f),\qquad j'=-2Bj-2kg .                     \tag{C7}
\]
The last equation follows by substitution using \(q=B'+B^2\) and
\(f'''+4(k^2-q)f'-2q'f=0\), the derivative identity following (6). No sign condition on \(f\) is needed.

Here are details for bounding the two new functions without taking expensive high derivatives. Put \(R=100(k+\|B\|_\infty)\), \(G=(k/R)g,\ J=(k/R)^2 j\). In variable \(s=Rx\), with \(b=B/R,r=k/R\), the equations are
\[
 f_s=2bf+2G,\quad G_s=J-r^2 f,\quad J_s=-2bJ-2r^2 G .
\]
Let \(D_*\) be the maximum of the three suprema in these variables, finite by periodicity. Over distance at most 1 from any origin, \(J\) differs from its initial value by at most \(.021D_*\), so \(G\) differs from \(G(0)+sJ(0)\) by at most \(.022D_*\), and \(f\) differs from \(f(0)+2sG(0)+s^2J(0)\) by at most \(.065D_*\). Evaluate at \(s=\pm1\) and add or subtract to obtain \(D_*\le3\sup |f|\). Since \(k_i\ge .7/\sqrt n\), \(R/k_i\le L^9\).

For each index use the real and complex functions
\[
 U_i=f_i+j_i,\qquad Z_i=(f_i-j_i+2\mathrm i g_i^{\rm sys})e^{2\mathrm i k_i x},
\]
where \(g_i^{\rm sys}\) denotes \(g\) in (C7), distinct from the gap length. Then
\[
 \begin{split}
 U_i'&=2B\operatorname{Re}(e^{-2\mathrm i k_i x}Z_i),&
 Z_i'&=2Be^{2\mathrm i k_i x}U_i,\\
 f_i'/k_i&=\operatorname{Im}(e^{-2\mathrm i k_i x}Z_i)+2Bf_i/k_i,\\
 |Z_i|+|U_i|&\le L^{24},& |Z_i'|+|U_i'|&\le L^{33}/\sqrt n .
 \end{split}                                                            \tag{C8}
\]
Only an estimate for the increments of the two slowly varying functions is still needed.

## 4. A closed estimate for short Fourier integrals [proved]

Define the random variable
\[
 A=\max\left\{L^{20},\
 \sup \sqrt{\frac n{kh}}\left|\int_I q(x)e^{2\mathrm i kx}\,dx\right|\right\},
 \quad 0<k\le 2,\quad 1/k\le h=|I|\le nk/L^{90}.                      \tag{C9}
\]
All real intervals are allowed. Their left endpoints need range only over one period. We will prove
\[
 \|A\|_{p}\le L^{45},\qquad p=1000L.                                   \tag{C10}
\]
There is no prior probabilistic assumption on \(A\). Deterministically \(A\le n^2\), from (C9) and \(|q|\le1\).

### 4.1 An elementary integration estimate

We use the following estimate twice. Let a matrix \(R\) have integrals over all intervals of length \(h\le h_0\) bounded in norm by \(K\sqrt{h/N}\). Suppose \(0<h_0\le P\), \(K\ge1\), \(1\le N\le2n\), \(\sup\|R\|\le n\). For a function \(z\) with supremum \(S\), let \(H\) bound its increments divided by \(\sqrt{h/N}\) at distances \(h\le h_0\). Then for such an interval
\[
 \left|\int_I R z\right|
 \le KS\sqrt{h/N}+100 L K H h/N.                                        \tag{C11}
\]
Start with the left endpoint value of \(z\). On bisecting every subinterval replace this value on each new right half by the value at its left end. For a parent of length \(a\) the cost is at most \(KH a/(2N)\). Use \(\lceil 50 L\rceil\) levels. The integral error from the final step function is at most
\(n h H\sqrt{h 2^{-\lceil50 L\rceil}/N}\le Hh/N\), by \(h\le P\). This proves (C11) for real or complex spaces, including real-linear systems.

For \(0<k\le2\) on \({\cal G}\), we have
\[
 \left|\int_I B(x)e^{2\mathrm i k x}dx\right|\le 20 A\sqrt{h/(nk)}
              \qquad (h\le 4nk/L^{90}).                                \tag{C12}
\]
For \(h<1/k\) this follows from (C4). When \(1/k\le h\le nk/L^{90}\) integrate (C2) by parts. After multiplying by \(2k\), the upper bound before simplification is
\[
 A\sqrt{kh/n}+2 L^8/\sqrt n+L^{16}h/n .
\]
This suffices by (C9). For larger lengths partition into at most four intervals each of length at most \(nk/L^{90}\), using the short case on any pieces of length below \(1/k\).

Apply (C11) to the system for \((U_i,Z_i)\) in (C8) with \(N=n k_i\), \(K=100 A\), \(h_0=4 n k_i/L^{90}\). The primitive bound follows from (C12). For this application first take the increment seminorm on the shorter range
\[
 h\le h_1=\min\{h_0,N/(200 L K)^2\}.
\]
It is finite by the derivative bound in (C8). On dividing (C11) by \(\sqrt{h/N}\) and taking a supremum, the last term contributes at most \(H/2\), so \(H\le2KS\). For \(h_1<h\le h_0\), if this range is nonempty, use \(2S\le 400 L KS\sqrt{h/N}\). In particular
\[
 |Z_i(x+h)-Z_i(x)|\le L^{26} A\sqrt{h/(nk_i)}
                   \quad(0<h\le4nk_i/L^{90}).                          \tag{C13}
\]
The shortening of the initial range permits use of this estimate even when \(A\) is large.

### 4.2 Phase derivatives of the tests

For a test in (C9), put \(X=\sqrt{n/(kh)}\int_I q(x)e^{2\mathrm i kx}dx\). We claim on \({\cal G}\) that
\[
 \|\nabla_\alpha X\|\le L^{40}\big(1+A\sqrt{h/(nk)}\big).                 \tag{C14}
\]
The gradient norm for a complex scalar here can be taken as the square root of the sum of squared complex partials. By (C6), it suffices to estimate the Euclidean norm over \(i\) of the integrals with \(q\) replaced by \(f_i'/k_i\). The multiplier after that estimate is at most \(L^2/\sqrt{nkh}\).

The last term \(2Bf_i/k_i\) in (C8) gives Euclidean norm at most \(L^{15} h\), since \(\sum_i k_i^{-2}\le 4n L\). For \(k_i\notin[k/2,2k]\), both \(|k\pm k_i|\ge k_i/2\). Integration by parts in the oscillatory terms of (C8) bounds each integral by
\[
 L^{34}(1+h/\sqrt n)/k_i.
\]
The resulting Euclidean norm is at most \(L^{35}(\sqrt n+h)\). Both \(h\) and \(\sqrt n\) are at most \(\sqrt{nkh}\), by the test range.

For \(k_i\in[k/2,2k]\), consider either detuning \(d_i=|k\pm k_i|\), with \(u_i=\min(h,1/d_i)\) and \(1/0=+\infty\). The integral with frequency of magnitude \(2d_i\) and amplitude \(Z_i\) or \(\overline Z_i\) is bounded by
\[
 L^{27}\left(u_i+A h\sqrt{u_i/(nk)}\right).
\]
If \(\pi/d_i>h\) use the supremum. Otherwise use full periods of length \(\pi/d_i\), subtracting the value of the amplitude at the start of each one, and a final piece estimated by the supremum. Equation (C13) applies throughout. Neighboring \(k_i\) in this range are spaced by at least \(.2/(nk)\), by rationalizing their difference. Consequently
\[
 \sum u_i\le 100nkL,\qquad \sum u_i^2\le 100nkh .
\]
For example, in order of increasing distance from \(\pm k\), the term of rank \(j\ge2\) is at most \(\min(h,10nk/(j-1))\). Sum the first powers harmonically, and the squares by comparison with the integral of \(\min(h,10nk/x)^2\) on the positive axis. This proves (C14) with room.

### 4.3 The probability inequality and closure

For any smooth scalar function \(X\) of the uniform initial phase, real or complex, and any \(r\ge2\),
\[
 \|X-\mathbb E X\|_r\le 20\sqrt r\,\big\|\,|\nabla X|\,\big\|_r.        \tag{C15}
\]
To verify it take independent standard Gaussian vectors \(G,H\) in \(\mathbb R^n\), and apply the coordinate map \(t\mapsto2\pi\Phi(t)\) with \(\Phi\) the standard normal distribution function. This gives independent uniform phases, and the derivative of this map has norm at most \(\sqrt{2\pi}\). Use Jensen to replace the centered difference by the difference of the two samples in the norm. Connect \(G\) to \(H\) by \(G\cos t+H\sin t\), \(0\le t\le\pi/2\). Its velocity is independent of the point and standard Gaussian at each fixed \(t\), by orthogonal invariance. The scalar product of a real vector with such a velocity has \(r\)-norm at most \(2\sqrt r\) times the length, by the next even Gaussian moment \((2j-1)!!\le(2j)^j\). Sum real and imaginary bounds by Cauchy-Schwarz and integrate over \(t\), obtaining (C15).

For the normalized test \(X\) in §4.2, \(|\mathbb E X|\le L^{17}\) by (C5) and \(h\le nk\). Off \({\cal G}\) use the deterministic gradient bound \(n^{10}\), which contributes at most \(n^{10}e^{-10^6 L^2/p}\le1\) to the \(p\)-norm. Thus
\[
 \|X\|_p\le L^{42}(1+L^{-45}\|A\|_p).
\]
To take the supremum use a net of at most \(n^{100}\) tests. For clarity, put the left endpoint in \([0,P]\), and divide each of that, the length and the frequency axes into cells of size \(n^{-12}\), taking one admissible point per nonempty box. The deterministic error in \(X\) is below 1. Indeed the normalization is at most \(\sqrt n\), \(k\ge n^{-1/2}\), \(h\ge1/2\), and the derivatives in the three parameters on a segment within such a box have sizes at most \(n^6\) by \(|q|\le1\) and \(|x|\le 2P\). The norm of the maximum over the net costs at most \(n^{100/p}=e^{.1}\). We obtain
\[
 \|A\|_p\le L^{20}+1+e^{.1}L^{42}(1+L^{-45}\|A\|_p).
\]
Absorption proves (C10).

## 5. The global derivative estimate [proved]

Let \(D_\alpha q:\ell^2_n\to L^2(0,P)\) take a vector of phase increments to the resulting directional derivative. We claim
\[
 \mathcal D=\|D_\alpha q\|,\qquad
                      \|\mathcal D\|_p\le L^{82}/\sqrt n.                \tag{C16}
\]
All interval norms here are unnormalized. We first work on \({\cal G}\), where (C13) holds. By (C6) we need the synthesis operator with columns \(f_i'/k_i\), followed by multiplication of the estimate by \(L^2/n\). The columns \(2B f_i/k_i\) of (C8) have sum of squared \(L^2\) norms at most \(L^{30}n\) by (C4), \(P\le 2\cdot10^7 n\) and \(\sum k_i^{-2}\le4nL\).

Group \(k_i\) into dyadic bands \(u\le k_i<2u\), using at most \(2L\) bands with \(.35/\sqrt n\le u\le 2\). In one band, on every interval of length at most \(nu\),
\[
 \left\|\sum_i c_i e^{-2\mathrm i k_i x}\right\|_2
                      \le L\sqrt{nu}\,\|c\|_2 .                          \tag{C17}
\]
In fact the Gram matrix has diagonal at most \(nu\) and off-diagonal magnitudes at most \(1/|k_i-k_j|\le 5nu/|i-j|\) in this band. Bound its norm by the maximum absolute row sum.

On an interval of length \(l\le nu/L^{90}\), include the amplitudes \(Z_i\). Their initial values cost at most \(L^{25}\sqrt{nu}\) in operator norm by (C17). Approximate by step functions as in (C11). On each of the \(2^a\) subintervals at level \(a\ge1\), the change in each amplitude is bounded by \(L^{26} A\sqrt{l/(2^a nu)}\) by (C13). Applying (C17) on each subinterval and adding the squares costs in norm at most
\[
 2^{a/2} L\sqrt{nu}\, L^{26} A\sqrt{l/(2^a nu)}
                  \le L^{27} (A/L^{45}) \sqrt{nu}.
\]
After \(\lceil 50L\rceil\) levels the remaining error costs below 1 in norm, by the derivative bound from (C8) times \(l2^{-\lceil50L\rceil}\sqrt{nl}\). The same argument works for the conjugate term in the imaginary part. Thus the oscillatory columns cost at most \(L^{29}(1+A/L^{45})\sqrt{nu}\) on the interval.

Cover a period by at most \(3\cdot10^7 L^{90}/u\) such intervals with disjoint interiors. Add squared norms over intervals, then sum the bounds over bands. We obtain at most \(L^{78}(1+A/L^{45})\sqrt n\) for the synthesis norm including the nonoscillatory columns. After applying (C6), use (C10) and on the exceptional set the crude deterministic bound \(\mathcal D\le n^8\) from §2. This proves (C16).

## 6. Cutting off excursions [proved]

Define the scales and level
\[
 M=L^{200},\quad M_*=L^{1020},\qquad S=\sqrt{(\log L)/n},\qquad b=38.
\]
Fix a smooth nondecreasing function \(\theta\) zero on \(( -\infty,1]\), one on \([2,\infty)\), with \(0\le\theta'\le2\). For instance smooth a linear ramp from \(9/8\) to \(15/8\) by a smooth nonnegative mollifier of mass one supported in \([-1/8,1/8]\). Set
\[
 F_0(s)=\int_0^s\theta(|t|/S-b+1)dt,\qquad Y=F_0(q),\qquad
 D(x)=\theta(|q(x)|/S-b+2)^2.
\]
We have \(|q-Y|\le (b+1)S\), \(|Y|\le D|q|\), and \(|F_0'(q)|^2\le D\).
We need
\[
                    \mathbb E D\le L^{-1600}.                            \tag{C18a}
\]
Here is the improved input for this one inequality. The argument of (E6) of ENERGY.md and §2 of POLE.md applies verbatim on the enclosing .76 grid, with \(v=.41\) since \(-4\log\cos(.76\pi/2)/\pi^2<.406\). The reference mean weight, energy lower bound .39, bound \(1/.126\) for the integral of the inverse square and bound \(H<3\) in that proof all apply, since we can center enclosing intervals of length .876 at the new centers for those cruder bounds. Specifically, for \(u=37S\), use (P10) at \(s=\pm 2u/v\) to get \(h_s^{-1}\le 1+200\sqrt{\log L}\). Applying (E6) and the change of law on both sides gives
\[
 \mathbb P(|q|>37S)\le 2\sqrt{3(1+200\sqrt{\log L})}
                            \, e^{-37^2\log L/(2v)}\le L^{-1600},
\]
since the prefactor is at most \(L\) and \(37^2/.82>1601\). This proves (C18a), as \(D\) vanishes up to this threshold.

For any interval \(I\) of length \(h\le P\) the operator norm in (C16) also bounds the derivative restricted to \(I\), by periodicity. Put \(D_I=h^{-1}\int_I D\). The phase gradient of \(\sqrt{D_I+\varepsilon}\), \(\varepsilon>0\), has length at most \((2/S)\mathcal D/\sqrt h\le\sqrt{n/h}\,\mathcal D\), by the derivative bound for the normalized \(L^2\) norm of the cutoff (or directly by Cauchy-Schwarz). Apply (C15), use Jensen on the mean and let \(\varepsilon\downarrow0\). This gives
\[
 \|\sqrt{D_I}\|_p\le L^{-800}+L^{84}/\sqrt h .                              \tag{C18}
\]
The facts we need about a single choice of phase are
\[
 \begin{array}{ll}
 D_I\le L^{-10}&(|I|=M),\\
 D_I\le L^{-842}&(|I|=M_*\ \text{or }P),\\
 |\widehat Y_j|\le L^{-700}/n &(j\ne0),\\
 \left|\displaystyle\int_I (q-\mathbb E q)e^{\mathrm i\xi x}dx\right|,
 \quad \left|\displaystyle\int_I (Y-\mathbb E Y)e^{\mathrm i\xi x}dx\right|
       \le L^{88}\sqrt{|I|/n}&(1\le |I|\le P,\ |\xi|\le4).
 \end{array}                                                             \tag{C19}
\]
Here hats denote coefficients on the period, \(\widehat Y_j=P^{-1}\int_0^P Y(x)e^{-2\pi\mathrm i jx/P}dx\).

We verify that (C19) holds on a nonempty subset of \({\cal G}\). For any fixed nonzero mode \(j\), stationarity gives \(\mathbb E\widehat Y_j=0\). By duality of the derivative operator, the length of its phase gradient is at most \(\mathcal D\sqrt{D_{[0,P]}/P}\). Here and below the real operator into functions can be complexified with the same norm, by adding the two real squared norms. Consequently (C15), Hölder, (C16) and (C18) give
\[
 \|\widehat Y_j\|_{p/2}
 \le 20\sqrt{p/P}\,\|\mathcal D\|_p\,\|\sqrt{D_{[0,P]}}\|_p
 \le L^{-710}/n .
\]
It suffices to take \(0<|j|\le n^{10}\), since integration by parts with \(|Y'|\le7n\) gives \(7n P/(2\pi |j|)\) for the larger modes. For either centered integral in (C19), (C15) and (C16) bound its \(p\)-norm by \(L^{84}\sqrt{h/n}\), since its gradient has length at most \(\sqrt h\,\mathcal D\). The expectation subtracted here is the ensemble expectation at one point, which is spatially constant.

For the first, second and fourth requirements use nets of spacing \(n^{-12}\) as in §4.3, with starting point in one period. Moving to a nearby parameter changes an average or an integral by at most \(n^{-6}\), using \(0\le D\le1, |Y|,|q|\le1, |x|\le2P\). The square root of the interval length changes by a factor below 2. By (C1) this net error is negligible even in the second requirement. In total there are at most \(n^{100}\) tests. For each take a threshold ten times the moment bound just proved (using the bound for the square root in (C18) for the first two), still giving (C19) after net extension. The union of failures has probability at most \(n^{100}10^{-p/2}\), leaving a choice inside \({\cal G}\).

### 6.1 Preserving low frequencies

Use the real-line kernel
\[
 K(x)=\frac M{\pi x^2}\big(\cos(x/M)-\cos(2x/M)\big)
\]
with its continuous value at zero. Its Fourier multiplier is 1 for \(|\xi|\le1/M\), zero for \(|\xi|\ge2/M\), and linear in between on either side. This follows by integrating the inverse Fourier transform of a triangle, using the multiplier \(2(1-M|\xi|/2)_+-(1-M|\xi|)_+\). Each unit-height triangle has nonnegative inverse transform of integral 1. Therefore
\[
 \|K\|_1\le3,\qquad |K(x)|\le 4 M^{-1}(1+|x|/M)^{-2}.
\]
For the second bound use \(|\cos t-\cos 2t|\le \min(1.5t^2,2)\).
Take convolution on the real line with the periodic function \(Y\), and set
\[
                    \Delta=K*Y-Y,\qquad Q=q+\Delta .
\]
This gives real smooth \(P\)-periodic functions. From (C4), (C19) and the kernel bounds,
\[
 \begin{split}
 &\|K*Y\|_\infty\le 100 L^{2-10}/\sqrt n,\qquad
   \|Q\|_\infty\le(b+1.01)S\le.33\delta,\\
 &\|q\|_\infty,\ \|Q\|_\infty,\ \|\Delta\|_\infty\le L^3/\sqrt n,\\
 &\widehat\Delta_j=0 \quad(|2\pi j/P|\le 1/M),\quad
                   \sup_j |\widehat\Delta_j|\le L^{-700}/n,\\
 &\sup_{|I|=M_*} \left(\frac1{M_*}\int_I |\Delta|^2\right)^{1/2}
                   \le L^{-418}/\sqrt n. 
 \end{split}                                                             \tag{C20}
\]
Indeed, partition the kernel integral on either side of zero into intervals of length \(M\), then sum the inverse squares, using \(|Y|\le 2L^2 D/\sqrt n\). The contrast estimate follows from \(\log L\le\log(3d)\), \(d\ge29500\) and the choice of \(n\). The last estimate follows first for \(Y\) by \(|Y|^2\le4L^4 D/n\) and (C19), and then by integrating the translated \(L^2\) norms against \(|K|\).

We also have for either \(V=q\) or \(Q\)
\[
 \left|\int_I V(x)e^{\mathrm i\xi x}dx\right|\le L^{90}\sqrt{h/n},
           \qquad |\xi|\le4,\quad h=|I|\le P .                            \tag{C21}
\]
Use the fourth estimate of (C19), translated under the convolution. The constant \(\mathbb E Y\) cancels in \(\Delta\), since \(\int K=1\). The term from \(\mathbb E q\) is at most \(L^{17}h/n\), sufficient since \(h\le P\). Below unit length use (C20). The letter \(V\) in §§6–8 denotes a one-dimensional potential only.

## 7. Comparing the spectra at low energies [proved]

Write \(H_V=-\partial^2+V\) on the line. If (C3) fails, there are \(E\le2\) in \(\sigma(H_Q)\) with \(\operatorname{dist}(E,S_*)>.005/n\), and vectors in \(H^2(\mathbb R)\) satisfying
\[
 \|u\|_2=1,\quad \|(H_Q-E)u\|_2\le .001/n,\qquad
 v=(H_q-E)^{-1}u/n,\quad \|v\|_2\le200.
\]
In particular
\[
                    |\langle v,\Delta u\rangle|\ge .8/n .               \tag{C22}
\]
Here and in the sequel either convention for the complex inner product gives the same absolute value. This follows by moving \(H_q-E\) to \(v\).

For \(E\le 1/(100M^2)\), take \(w=u\) or \(v\) with corresponding potential \(V\). We have
\[
 \|w\|_2\le200,\qquad
 \|(-\partial^2-E)w\|_2\le L^4/\sqrt n .
\]
Let \(w_b\) denote its part with real Fourier frequencies \(|\xi|>1/(4M)\). On this set \(|\xi^2-E|\ge1/(20M^2)\), hence
\[
                        \|w_b\|_2\le L^{405}/\sqrt n.                   \tag{C23}
\]
We claim in addition
\[
                        \|\Delta w\|_2\le L^{-414}/\sqrt n.           \tag{C24}
\]
To see this, first discard frequencies with \(|\xi^2-E|>L^{430}/\sqrt n\), costing at most \(L^{-426}\) in \(w\)-norm and at most \(L^{-423}/\sqrt n\) after multiplication by \(\Delta\). The remaining frequencies are in at most two intervals of radius \(L^{215}n^{-1/4}\) centered at \(\pm\sqrt{\max(0,E)}\), by taking the two signs. Demodulate each piece by its center to obtain \(z\) with \(\|z'\|_2\le L^{215}n^{-1/4}\|z\|_2\). On each interval of length \(M_*\),
\[
 \sup_I|z|^2\le 2M_*^{-1}\int_I|z|^2+2M_*\int_I |z'|^2 ,
\]
by integrating the derivative from a point of at most average squared magnitude. Multiply by the local integral of \(|\Delta|^2\) in (C20), and sum over a partition of the line. The result is at most \(2 L^{-836}(1+M_*^2 L^{430} n^{-1/2})\|z\|_2^2/n\). By (C1), this proves (C24).

The Fourier modes in (C20) ensure
\(\langle v-v_b,\Delta(u-u_b)\rangle=0\), by disjoint Fourier supports after each translation (the smooth periodic Fourier series is absolutely convergent). Thus
\[
 |\langle v,\Delta u\rangle|\le
 \|v_b\|_2\|\Delta u\|_2+\|u_b\|_2\|\Delta v\|_2+
 \|v_b\|_2\|u_b\|_2\|\Delta\|_\infty <.1/n .
\]
This uses (C20), (C23), (C24) and (C1). The last term accounts for subtracting one copy of the high-high pairing. This contradicts (C22).

## 8. Comparing the spectra at higher energies [proved]

Take \(1/(100M^2)\le E\le2\), \(k=\sqrt E\). We establish a local Fourier coefficient bound for solutions with a residual. Let \(w\in H^2(\mathbb R)\) be supported on a closed interval of length \(P\), and use the periodic extension from that interval for this estimate. The function and first derivative vanish at both ends, so the periodic extension has two weak derivatives locally in \(L^2\). Write \(r=(H_V-E)w\), \(V=q\) or \(Q\), and use norms on the interval to put
\[
 a=\|w\|_2+\|w'\|_2/k+n\|r\|_2.
\]
For the Fourier series on that interval with the same coefficient normalization as in (C19),
\[
                           \sum_j|\widehat w_j|\le L^{310}a/\sqrt n .    \tag{C25}
\]
We prove this estimate using only (C21), the size bound of (C20), and the elementary integration estimate (C11).

### 8.1 The envelopes

For signs \(s=\pm1\), put
\[
 z_s=e^{s\mathrm i kx}(w+s\mathrm i w'/k),\quad
 z_s'=\frac{s\mathrm i}{2k}V(z_s+e^{2s\mathrm i kx}z_{-s})
                           -\frac{s\mathrm i}{k}e^{s\mathrm i kx}r .
\]
Differentiation in the weak sense proves the formula. On every interval of length \(h\le P\) the matrix \(R\) multiplying \(z=(z_+,z_-)\) has integral bounded in norm by \(L^{291}\sqrt{h/n}\), using (C21) and \(1/k\le10M\). Its pointwise norm is at most \(n\). Write \(\|\cdot\|_2\) for the spatial norm over one period. We have \(\|z\|_2\le2a\), since \(|z|^2=2(|w|^2+|w'|^2/k^2)\), and \(\|z(\cdot+t)\|_2=\|z\|_2\).

Let \(H\) be the supremum of \(\|z(\cdot+h)-z\|_2/\sqrt{h/n}\) over \(0<h\le h_0=n/L^{600}\), finite by integrating the derivative. For the integral of \(R z\) from \(x\) to \(x+h\) use (C11) in the \(L^2\) norm over \(x\), with \(N=n, K=L^{291}\). In detail, the initial value at \(x\) costs at most \(2a K\sqrt{h/n}\). On a parent of length \(l\) the right-half matrix integral is uniformly bounded by \(K\sqrt{l/(2n)}\). The increment of \(z\) on the left half has \(L^2(dx)\) norm at most \(H\sqrt{l/(2n)}\), since the norm is unchanged by translation. The same argument for the final error uses the pointwise bound \(n\) on \(R\), as in (C11). The residual term integrated over length \(h\) has norm at most \(2h a/(kn)\), by integrating translated norms. Thus
\[
 H\le 2L^{291}a+100L^{292} H L^{-300}+20L^{200}a
        \quad\Longrightarrow\quad H\le L^{292}a .
\]
For \(h>h_0\) use \(2\|z\|_2\). This proves
\[
           \|z(\cdot+h)-z\|_2\le L^{301} a\sqrt{h/n}
                                  \qquad(0<h\le P).                    \tag{C26}
\]

### 8.2 Summing Fourier coefficients

Set \(\eta_j=2\pi j/P\). The quasi-periodic function \(z_s\) has frequencies \(\eta_j+sk\) and coefficients \(c_{js}=(1-s\eta_j/k)\widehat w_j\). Orthogonality over a period still holds because the frequency differences are unchanged. For a dyadic shell
\[
 N_0\le |j+skP/(2\pi)|<2N_0,\qquad N_0=1,2,4,\ldots ,
\]
use translation by \(h=P/(4N_0)\). On this shell \(|e^{\mathrm i(\eta_j+sk)h}-1|\ge\sqrt 2\). By Parseval applied to the difference and (C26),
\[
  \sum_{\rm shell}|c_{js}|^2\le
              L^{602}\frac{a^2}{P}\,\frac P{8N_0 n}.
\]
There are at most \(4N_0\) terms, hence their absolute sum is at most \(L^{302}a/\sqrt n\). For \(|j+skP/(2\pi)|<1\) use \(\|z\|_2/\sqrt P\) for each coefficient. To cover \(|j|\le n^5\) takes at most \(10L\) shells for each sign. Average the two expansions using \(\widehat w_j=(c_{j,+}+c_{j,-})/2\). The absolute tail for \(|j|> n^5\) is at most
\[
 \left(\sum_{|j|>n^5}\eta_j^{-2}\right)^{1/2}\frac{\|w'\|_2}{\sqrt P}
                 \le 2\sqrt P\, a n^{-5/2},
\]
by the derivative norm and \(k\le\sqrt2\). This proves (C25).

### 8.3 Summing over the line

For \(w=u,v\) of (C22) the corresponding derivative satisfies \(\|w'\|_2/k\le300\), by integration by parts and
\[
 \|w'\|_2^2\le (k^2+L^3/\sqrt n)\|w\|_2^2+\|w\|_2/n,\qquad k\ge1/(10M).
\]
Use the cutoffs \(\gamma_j(x)=\gamma((x-jP/2)/P)\) for integers \(j\), with
\[
 \gamma(t)=\cos\big((\pi/2)\sin^2(\pi t)\big)\quad (|t|\le1/2),
 \qquad \gamma(t)=0\quad (|t|>1/2).
\]
They obey \(\sum_j\gamma_j^2=1\), since the other overlapping cutoff uses the complementary angle. They are continuously differentiable with weak derivatives bounded by \(10/P,100/P^2\) in orders one and two. For \(w_j=\gamma_j w\), use
\[
 (H_V-E)w_j=\gamma_j(H_V-E)w-2\gamma_j' w'-\gamma_j''w
\]
and the product rule on the first derivative. With at most two nonzero terms at almost every point these inequalities give \(\sum_j a(w_j)^2\le10^{10}\) for each of \(u,v\). For example the three square-sum norms making up \(a\) are bounded by \(200\),
\(300+10\sqrt2\cdot200/(kP)\), and
\(1+20\sqrt2\cdot300kn/P+100\sqrt2\cdot200 n/P^2\), respectively.

Apply (C25) on the common supporting interval of each pair. A shift of the interval leaves all magnitudes of the Fourier coefficients of \(\Delta\) unchanged. By absolute convergence, (C20) and Cauchy-Schwarz,
\[
 |\langle v,\Delta u\rangle|\le
 P\,\frac{L^{-700}}n\,\frac{L^{620}}n
             \sum_j a(u_j)a(v_j)<.1/n .
\]
Together with §7 this contradicts (C22) over the full range of candidate energies. This proves (C3).

## 9. Gap and period [proved]

The adjusted set \(S_*\) is on the required side within \(.005/n\) of the original allowed set of NOTES.md §1. By (C3) every spectral point of \(H_Q\) below or equal to 2 is within \(.01/n\) of that original set. In particular the bottom is at least \(-.01/n\). Thus the distance of any sum of three spectral points from \(\Lambda=1-1/(8n)\) is at least \((.125-.03)/n=.095/n\), including sums with a point above 2.

Use the three-dimensional weight
\[
                \rho(x)=1-\frac{Q(x_1)+Q(x_2)+Q(x_3)}{\Lambda}.
\]
Then \(\|\rho-1\|_\infty\le.99\delta/\Lambda\le\delta\), so \(V=(\rho-1)/\delta\) is admissible. Apply NOTES.md §6 at \(\Lambda\) with this weight. The inverse bound gives a gap containing the interval of radius \(.095/(n(1+\delta))>.0925/n\). As in that section, \(\|\rho-1\|_\infty<1/3\) suffices for the positive lower endpoint, boundedness and the side in \([P/8,P/4]\) actual midpoint wavelengths. Finally
\[
           W_3(\delta)\ge .185/n\ge 1.19\cdot 10^{-5}\delta^2/\log\log(2/\delta),
\]
since \(n\le15501\log d/\delta^2\).

**Alternative without the comparison law [proved].** Use \(n=\lceil200000\log d/\delta^2\rceil\), \(b=136\) in §6 and keep all other choices. For (C18a) use just (C5). Now \(D\) vanishes unless \(|q|>135 S\), giving a deviation above \(134 S\) as \(L^{17}/n<S\). Since \(134^2/11>1601\), this suffices. Equation (C20) still gives the same contrast bound by \(137.01\sqrt{\log(3d)/(200000\log d)}<.33\). Thus we obtain \(W_3(\delta)\ge .185/n\ge9.2\cdot10^{-7}\delta^2/\log d\). This version of the argument uses just NOTES.md and PERIOD.md at the larger period, and ACTION.md for the shorter period.

## 10. Checks, dependencies and limitations

**Numerical.** Run the following scripts from submission with one BLAS thread. Their matching output files are in scripts/. The finite tests use shorter periods, cutoffs and interval lengths for nontrivial checks.

- scripts/frame.py tests conditional log oscillations, the reference mean, summation by parts, the estimate over conditional signs, midpoint interpolation, each first-order equation, local Fourier gradients, detunings, dyadic approximations, the derivative operator and Gaussian rotation. Maximum gradient identity error for 3, 7 and 15 gaps was below \(3\cdot10^{-16}\). The largest sampled equation residual, with numerical derivatives, was below \(1.2\cdot10^{-7}\).
- scripts/clip.py tests the cutoff, multiplier, kernel size, local averages, the restricted operator and moment bounds on centered Fourier coefficients. The computed \(n\sup_j|\widehat\Delta_j|\) was below .014 in the two sample runs.
- scripts/clip_stability.py checks the dyadic integration estimate, cutoff partition, low-frequency vanishing, narrow free windows, translated dyadic estimates, envelope translation multipliers, comparison pairings and final large-log inequalities. The 8-gap Galerkin test had maximum matched eigenvalue shift about \(.01166/n\) below 1.2, **above** the tolerance \(.005/n\). No claim of spectral stability with that tolerance is made for these test parameters.

**Dependencies [proved as used].** (4), (6), (8), the martingale argument and spectral inputs from NOTES.md and the period and edge estimates from PERIOD.md or ACTION.md together with (E6), (E5) and (P10) for (C18a) are the only preliminary results needed beyond elementary calculus, integration, probability, ODEs, complex and Fourier analysis. In particular (C15) and the dyadic estimate are derived here. The reference distribution is the same as in ENERGY.md. The proof in §2 only needs its centered mean, derived there directly.

**Failure modes [proved checks and heuristic limitations].** The spectral comparison at low frequencies uses the high-pass correction in an essential way. A constant shift of size \(n^{-1/2}\) would be tiny in potential norm but would shift the bottom by much more than \(1/n\). Bounds on individual nonzero Fourier coefficients alone would not detect it. The short-interval cutoff fraction required in §6 is much weaker than the fraction used on the larger scale in §7. A single peak can occupy a positive part of a small interval. In (C11) the initial control of the increment seminorm must be on an interval shortened depending on \(A\) to justify absorption. The proof pays powers of \(L\) in (C16), (C19) and (C25). The double logarithm makes the excursion probability smaller than all the particular powers required here. These arguments do not give the same conclusion for a fixed multiple of \(1/\sqrt n\) as the clipping level.
