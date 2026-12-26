# Complete Maxwell gaps from an arithmetic grid of allowed energies

**Proved by hand.** I obtain \(W_{\rm M}(\delta)\ge 10^{-69}\delta^4/(400+\log(1/\delta))\) throughout \(0<\delta\le1/2\), hence every power strictly above 4. For \(\delta\le\exp(-10^{12})\), [FLATTEN.md](FLATTEN.md) improves the bound to \(10^{-23}\delta^4/\log(400+\log(1/\delta))\) by a change of Fourier phases. At the same rate with a smaller constant [TRIAD.md](TRIAD.md) gives a direct scalar trigonometric polynomial realization, and [MOMENTS.md](MOMENTS.md) bounds its required frequencies by a polynomial in the logarithm of inverse contrast. I also obtain a gap after every sufficiently large prescribed band index, including odd indices, in [INDEX.md](INDEX.md). The one-dimensional ingredient is a periodic Schrödinger operator with most of the interval \([0,2]\) covered by prescribed gaps, a potential of size comparable to the square root of one gap length up to logarithms, and a similarly small real factor in its first-order factorization. I prove this by moving gap endpoints to impose periodicity and choosing a suitable orbit using concentration under the invariant distribution. The remaining spectral bands lie near an arithmetic grid which keeps all triple sums away from 1. An auxiliary curl operator has precisely this exclusion for both polarizations. After eliminating high frequencies, I reproduce its low-frequency operator to sufficient accuracy with real electric tensors using seven pairs of fast oscillations, then realize these tensors with a scalar dielectric. The same one-dimensional result gives scalar lower bounds in dimensions two and three with power two up to logarithms. The Maxwell bound also holds for binary media on a finite cubic grid. The Maxwell proof spends a factor of two in the exponent on the contrast needed for anisotropy.

## 1. Statement, parameters and sources

**Theorem [proved].** With the definitions in the question and natural logarithms, put \(h=400+\log(1/\delta)\). For every \(0<\delta\le1/2\) there is a real measurable scalar \(1\le\varepsilon\le1+\delta\), periodic for \(L\mathbb Z^3\), with a complete gap such that
\[
 \boxed{\quad
 \frac{2(\lambda_+-\lambda_-)}{\lambda_++\lambda_-}
 \ge 10^{-69}\delta^4 / h,\qquad
 \frac{L\sqrt{\lambda_{\rm mid}}}{2\pi}
 \le 10^{79}\delta^{-4}h .\quad}                   \tag{1}
\]
The cell need not be primitive. Widths are in squared frequency. In particular, one answer in pure powers is
\[
 p=4.01,\qquad c=10^{-72},\qquad 0<\delta\le1/2.
\]
For any \(\xi>0\) use \(p=4+\xi\) and \(c=10^{-69}/\max(400,1/\xi)\), by maximizing \(e^{-\xi x}(400+x)\) on \(x\ge0\). The definitions need no correction.

**Small-contrast refinement [proved].** When \(0<\delta\le\exp(-10^{12})\), [FLATTEN.md](FLATTEN.md) gives
\[
 \boxed{\qquad
 W_{\rm M}(\delta)\ge 10^{-23}\frac{\delta^4}{\log h},\qquad
 \frac{L\sqrt{\lambda_{\rm mid}}}{2\pi}\le10^{33}\delta^{-4}\log h .
 \qquad}
\]
The supplement uses a further selection of the orbit and changes the phases of its first-order factor on short Fourier intervals. It also gives \(W_d(\delta)\ge10^{-17}\delta^2/\log h\) for \(d=2,3\) in this range. The proof of (1) below is independent of the refinement. Combining (1) and (F26) gives a single estimate over the full range,
\[
  W_{\rm M}(\delta)\ge10^{-80}\delta^4/\log h,\qquad
           L\sqrt{\lambda_{\rm mid}}/(2\pi)\le10^{90}\delta^{-4}\log h ,
\]
since \(h/\log h\le10^{11}\) when \(h\le10^{12}+400\).

**Binary version [proved].** In both (1) and the refinement (F26) one may require \(\varepsilon\in\{1,1+\delta\}\), constant on each piece of a finite regular cubic grid with the indicated cell primitive. More generally, [BINARY.md](BINARY.md) proves that on any specified lattice any gap can be approximated in both endpoints by such binary media on regular subdivisions of a basis cell, preserving the band count. The grid size is not quantified. This proof uses §9 and is independent of the following alternative realization.

**Finite Fourier version [proved].** For \(\delta\le\exp(-10^{12})\) the bounds \(10^{-36}\delta^4/\log h\) for width and \(10^{44}\delta^{-4}\log h\) for side can be attained by a scalar trigonometric polynomial. [TRIAD.md](TRIAD.md) realizes the required skew derivatives through triples of Fourier modes summing to zero. Put \(M=\lceil10^{30}\delta^{-4}\log h\rceil,\ q=(M+1/2)^{-1},\ B=\log(2M)\). The realization there gives each nonconstant Fourier harmonic wavelength at least \(q^{1/8}B^{-100}/30\) in midpoint wavelengths. The extended construction in [MOMENTS.md](MOMENTS.md) gives the stronger lower bound \(1/(30 B^{900})\) on those wavelengths, with the same width and period estimates. It uses extra harmonics and matches higher moments of their frequencies. This route uses §§2–7 below, the fiber argument of §9.1 and the axial refinement, and is independent of the limit in §9.2.

**Prescribed index [proved].** In [INDEX.md](INDEX.md) I give a second extension. For every integer \(n\ge\exp(10^{14})\) and
\[
     10^{26} n^{-1/12}(\log\log n)^{1/4}\le\delta\le 1/2
\]
there is a complete gap after precisely \(n\) bands of a scalar Maxwell dielectric with primitive cubic cell. Its relative width is at least \(10^{-840}n^{-1/3}\) and the cell side is at most \(10^3 n^{1/3}\) in midpoint wavelengths. The construction prescribes axial winding numbers to control a triple count, then isolates a single product of levels to split for odd indices. The proof uses the Fourier phase comparison and the scalar limit in §9.2. No claim that the index exponent is optimal is made.

**Any prescribed lattice [proved].** [LATTICE.md](LATTICE.md), §6, transfers (1) or (F26) with one eighth of its width bound and an explicit estimate on the basis lengths. Its §§1–5 give a further result when both lattice and band index are prescribed. For each fixed lattice, every sufficiently large integer \(n\) admits a gap after \(n\) bands of relative width at least \(n^{-1/6}\) with contrast allowance \(O_{\Lambda}(n^{-1/24}(\log\log n)^{1/4})\), with explicit constants in (L1).

**Proof map.** Sections 2–5 prove the one-dimensional result. Section 6 gives the separation argument and the scalar corollary. Sections 7–8 pass from the auxiliary curl equation to an electric tensor. Section 9 realizes the tensor locally by a scalar medium and justifies the actual spectral gap. The large constants leave room for checking estimates without sharp optimization. Statements in sections marked **proved** have that status unless individually marked otherwise. Section 10 separates numerical checks, rejected shortcuts and open questions.

**Short route to (1) [proved below].** Only this document through §9 is needed for the full-range estimate. One can first take the grid lemma as an input to §§6–9, then check its proof in §§2–5. In particular the phase choice, the binary approximation, the prescribed-index argument and the obstructions are separate results.

| Step in the proof of (1) | Bound to check | Where it enters |
|---|---|---|
| Move the prescribed endpoints | (24) bounds the maximum endpoint velocity by \(10^9\) times the maximum frequency velocity | Rounding \(L\omega_i\) to integers costs less than \(.001q\) in (6) |
| Choose one small orbit | (16) bounds both matrix sums by \(.95\), even with the tilts used in (25) | The column bound controls all covariance row sums in §5.1. The position mesh then gives (3) |
| Exclude the target on products | The axial error \(.151q\) in (4) sums to at most \(.453q\), below the half spacing \(.5q\) | (33) bounds the auxiliary inverse by \(25/q\) on the full vector space |
| Match the vector equation | (38) removes the linear gradient terms. (41)–(44) cancel the skew derivatives. (48)–(49) bound the return errors | In §8.3 the remaining comparison error is \(<.0026q\), below \(q/250\). The inverse norm bound is then \(30/q\) |
| Transfer to the physical spectrum | A change of \(q/1000\) in squared frequency costs at most \(.02q\) in the low matrix | The exclusion survives sampling and scalar realization with relative width at least \(q/1000\) in (51) |


**Sources.** From the supplied unrefereed `files/seed/attempt-B/NOTES.md` I use the finite-gap ODE and trace identity at the start of Lemma F in §5, and the scalar realization idea of Lemma 1. I give the derivations needed here. I do not use its recurrence argument, quantitative bounds or gap theorem. Sections 2–5 include the arguments for exact periodicity, the spectral exclusion, the probability law and the required smallness estimates. No theorem of inverse spectral theory or probabilistic concentration is assumed.

For spectral background I use K. Pankrashkin, [*Spectral theory of differential operators*, 2022 lectures](https://uol.de/f/5/inst/mathe/personen/konstantin.pankrashkin/spec22/spectral-2022-lectures.pdf), opened at Theorem 1.61 for operators of densely defined closed lower semibounded symmetric forms, Theorems 2.25, 2.32 and 2.33 for compact self-adjoint operators, compact resolvents and discrete eigenbases, Theorem 3.11 for the self-adjoint functional calculus (in particular the norm of a continuous spectral cutoff in §9.1), and Theorems 5.1 and 5.2 for the operator and form min–max principles. Apart from these I use elementary analysis (including contour integration, change of variables and smooth ODEs), linear algebra, Hilbert space and Fourier facts. In particular the uses of periodic fibers and weak limits are detailed in §9.

### 1.1 The grid lemma [proved in §§2–5]

Take an even \(N=2M\ge10^{30}\), and set
\[
 q=(M+1/2)^{-1},\qquad B=\log N,\qquad
 10^{13}N\le L\le 2\cdot10^{13}N.                          \tag{2}
\]
For **any** such \(L\) there is a real smooth \(L\)-periodic \(w_0\) of mean zero with
\[
 \begin{gathered}
 W=w_0'+w_0^2,\qquad
 \|W\|_\infty\le100\sqrt{qB},\qquad \|w_0'\|_\infty\le110\sqrt{qB},\\
 \|w_0\|_\infty\le10^3\sqrt q\, B^{3/2},\qquad
 \max_{0\le r\le3}\|w_0^{(r)}\|_\infty\le10^4\sqrt q\, B^{3/2}.
 \end{gathered}                                                       \tag{3}
\]
Every eigenvalue \(e\) of \(-\partial_x^2+W\) on the period with any unit quasi-periodic multiplier is nonnegative. If \(e\le3/2\) then
\[
                       \operatorname{dist}(e,q\mathbb Z)\le .151q.   \tag{4}
\]
Thus for three such eigenvalues with arbitrary multipliers
\[
                       |e_1+e_2+e_3-1|\ge q/25 .                     \tag{5}
\]
Indeed \(1/q\) is a half-integer and \(1/2-3(.151)=.047>1/25\). Any summand above \(3/2\) makes the conclusion automatic.

## 2. Finite-gap equations and the period torus [proved]

For \(1\le j\le N\) take intervals \(J_j=[a_j,b_j]\) with
\[
 |a_j-(j-1+.15)q|\le .001q,\qquad |b_j-(j-.15)q|\le .001q.      \tag{6}
\]
They are ordered in \((0,2)\), of length between \(.698q\) and \(.702q\), with intervening distances at least \(.298q\). Initially all endpoints are at the centers of the prescribed tolerances. Sections 3–4 will allow us to choose them within those tolerances.

Put
\[
 \mathscr R(z)=z\prod_j(z-a_j)(z-b_j),\quad
 \mu_j=\tfrac12(a_j+b_j)+\tfrac12(b_j-a_j)\cos\phi_j .
\]
On the \(N\)-torus of angles modulo \(2\pi\) use the positive smooth flow
\[
 \phi_i'=2\sqrt{\mu_i}
       \prod_{j\ne i}\frac{\sqrt{(\mu_i-a_j)(\mu_i-b_j)}}{|\mu_i-\mu_j|}.
                                                               \tag{7}
\]
Here and below prime on a trajectory denotes \(x\) differentiation. Define
\[
 F(z,x)=\prod_j(z-\mu_j(x)),\qquad
 W(x)=\sum_j(a_j+b_j-2\mu_j(x)).
\]
The basic identity is
\[
 \mathscr R=\tfrac12 FF_{xx}-\tfrac14 F_x^2+(z-W)F^2.             \tag{8}
\]
In fact, at each \(\mu_j\), (7) gives \(F_x^2/4=-\mathscr R\). Hence \(\mathscr R+F_x^2/4=FQ\) for a monic polynomial \(Q\) of degree \(N+1\). Differentiating gives \(F_x(F_{xx}/2-Q)=FQ_x\). Except when some angle is a multiple of \(\pi\), \(F_x,F\) have no common zero. This exception is discrete by (7). Division therefore gives \(F_{xx}/2-Q=-(z-\widetilde W)F\), and by continuity the resulting identity holds everywhere. The coefficient of \(z^{2N}\) gives \(\widetilde W=W\).

### 2.1 Periods and invariant distribution

For polynomials \(f\), define
\[
 L_i(f)=(-1)^{N-i}\int_{J_i}\frac{f(y)}{\sqrt{|\mathscr R(y)|}}\,dy,\quad
 A_{ji}=L_i(y^j)\ (0\le j<N),\quad \omega=A^{-1}{\bf e}_{\rm last}.   \tag{9}
\]
A real polynomial of degree below \(N\) killed by all \(L_i\) has a root inside each interval or vanishes identically. This proves invertibility. There is also a unique monic degree \(N\) polynomial
\[
 P(z)=\prod_i(z-c_i),\qquad L_i(P)=0,\qquad a_i<c_i<b_i .
\]
It is real and all the roots are simple by the same argument.

Map the angle torus to \(\mathbb R^N/A\mathbb Z^N\) by summing over \(i\) the primitives, from angle 0 to \(\phi_i\), of the columns with entries
\[
 \frac{(-1)^{N-i}}{2}
 \frac{\mu_i^j\,|d\mu_i/d\phi_i|}{\sqrt{|\mathscr R(\mu_i)|}} .
\]
The absolute derivative cancels the two square-root factors of \(J_i\), so the entries extend smoothly. The change over one full revolution is column \(i\) of \(A\). The Jacobian is nonsingular with constant sign by the Vandermonde determinant. This local diffeomorphism is onto since its image is open and compact. Each point has finitely many preimages by compactness, and their number is locally constant by using disjoint inverse neighborhoods and compactness of the remaining set. The integral of the absolute Jacobian over the entire angle cube equals \(|\det A|\), by multilinearity and the separate variables in its columns. Change of variables on the inverse neighborhoods shows the number of sheets is one.

Along (7) the map has derivative with entries \(\sum_i\mu_i^j/\prod_{k\ne i}(\mu_i-\mu_k)\), the last unit vector by interpolation of \(y^j\). Consequently
\[
 L\omega\in\mathbb Z^N\quad\Longrightarrow\quad
             \text{every trajectory is \(L\)-periodic}.               \tag{10}
\]
Normalized Lebesgue measure in these linear coordinates is invariant. Its pullback, projected to the \(\mu_i\), has probability density proportional to
\[
  \prod_{i<j}(\mu_j-\mu_i)\prod_i\frac{d\mu_i}{\sqrt{|\mathscr R(\mu_i)|}},
                  \qquad \mu_i\in J_i.                               \tag{11}
\]
This follows by the same Jacobian, adding both branches of each angle. In particular
\[
                           \mathbb E F(z,x)=P(z).                     \tag{12}
\]
For a direct proof the left side is monic. Applying \(L_i\) in \(z\) adds a variable integrated in the same interval as \(\mu_i\), with the same weight. The Vandermonde times \(\prod_j(z-\mu_j)\) is alternating in these two variables, so the integral vanishes.

### 2.2 Spectral consequence of periodicity

Assume (10). Put \(w_0=F_x(0,x)/(2F(0,x))\), smooth since all \(\mu_j>0\). It has mean zero, and (8) gives \(w_0'+w_0^2=W\). Thus the scalar operator is \((\partial_x-w_0)^*(\partial_x-w_0)\) for each multiplier.

For fixed real \(z\) define matrices
\[
 D=\begin{pmatrix}0&1\\W-z&0\end{pmatrix},\qquad
 U=\begin{pmatrix}-F_x/2&F\\(W-z)F-F_{xx}/2&F_x/2\end{pmatrix}.
\]
Then \(\det U=\mathscr R(z)\), and \(U'=DU-UD\) by (8) and its derivative (polynomially, including zeros of \(F\)). The monodromy of \(Y'=DY\) commutes with \(U(0)\) by periodicity. In the interior of any \(J_j\), \(\mathscr R(z)<0\). The real traceless \(U(0)\) has distinct real eigenvalues. The monodromy therefore preserves two real lines and has only real eigenvalues, so any unit multiplier would have to be \(1\) or \(-1\).

Even these two multipliers cannot give an eigenvalue in that open interval. The ordered eigenvalues depend continuously on the angle of the multiplier, by replacing the derivative on periodic functions by \(\partial_x+i\theta/L\) and using min–max. Indeed on any bounded angle range the form change between nearby angles is bounded by a constant times their distance times the original form plus a fixed multiple of the squared norm, by Cauchy–Schwarz. A nearby nonreal multiplier would still have an eigenvalue inside. This proves exclusion in every open \(J_j\), hence (4) by (6) and \(b_N>3/2\).


## 3. The roots, their interaction and the frequencies [proved]

The following estimates work before imposing periodicity. One feature of the choice (6) is that the interaction of the \(N\) roots can be estimated in both row and column sums with a constant strictly below one. This will also be useful for the probability estimate.

### 3.1 Root estimates including real exponential weights

For now insert arbitrary real continuous weights \(e^{g_i(y)}\) inside the integrals \(L_i\), obtaining \(L_i^g\). Assume
\(\operatorname{osc}_{J_i}g_i\le .05\) for each \(i\).
Let \(P^g=\prod_j(y-c_j^g)\) be the corresponding monic polynomial, uniquely determined by \(L_i^g(P^g)=0\) as in §2.1. Multilinearity, or the same alternating integral, gives (12) with \(P^g\) when (11) is reweighted by \(\exp(\sum g_i(\mu_i))\) and normalized. In this subsection suppress the superscripts on the \(c_i\). Put \(m_i=(a_i+b_i)/2\), \(r_i=(b_i-a_i)/2\), and
\[
 H_i(y)=\frac{e^{g_i(y)}\prod_{j\ne i}|y-c_j|}{\sqrt{|\mathscr R(y)|}}
       =\frac{h_i(y)}{\sqrt{(y-a_i)(b_i-y)}},\qquad
 D_i=\int_{J_i}H_i(y)\,dy .                                          \tag{13}
\]
Write \(\mathbb E_i\) for expectation under \(H_i/D_i\). Then \(c_i=\mathbb E_i y\). We claim
\[
 |c_i-m_i|\le .15q,\quad
 \frac{\max_{J_i}h_i}{\min_{J_i}h_i}\le4,\quad
 |e-c_i|\ge .199q\qquad(e=a_i,b_i).                                  \tag{14}
\]

Consider the map taking trial centers \(c_j\) to the \(N\) means on the right, with (13) formed from the trial centers. It maps the closed box \(|c_j-m_j|\le .15q\) into itself. Here are details with constants. Use units of \(q\), write \(R=.351,\ r=.15\), so \(r_i/q\le R\). A center \(n\) places away has midpoint distance at least \(d_n=n-.002\). Its contribution to \(\log h_i\), apart from a constant, has the form
\[
 \log(1+\sigma/u)-\tfrac12\log(1-\beta^2/u^2),\qquad
 |\sigma|\le r,\quad 0<\beta\le R ,
\]
where \(u\) is distance to that midpoint. At midpoint separation \(d\ge d_n\) it ranges over \(d\!-\!R\le u\le d\!+\!R\). The oscillation is at most
\[
 A_n+B_n,\qquad
 A_n=\frac{2Rr}{(d_n-r)^2-R^2},\quad
 B_n=\frac12\log\frac{1-R^2/(d_n+R)^2}{1-R^2/(d_n-R)^2}.
\]
For the first term use the derivative bound \(r/(u-r)^2\), and for the second use the decreasing absolute derivative \(\beta^2/(u(u^2-\beta^2))\). The sum for \(1\le n\le4\) is \(<.386\). For example use the displayed rational values for \(A_n\), and \(B_1<.140,\ B_2<.012,\ B_3<.0034,\ B_4<.0014\), or sum before rounding. For \(n\ge5\),
\(B_n\le2R^3/((d_n-R)((d_n-R)^2-R^2))\), giving \(A_n+B_n\le .14/n^2\) by substitution and \(1/n\le1/5\). Thus the sum on either side is at most \(.386+.14/4<.43\). For clarity, strict decimal bounds involving logs here and below can be checked, for \(z\ge1\), by summing \(2\sum_{k=0}^{19} t^{2k+1}/(2k+1)\) with \(t=(z-1)/(z+1)\) and adding at most \(2t^{41}/(41(1-t^2))\).

The factor \(1/\sqrt y\) in \(h_i\) contributes at most \(\tfrac12\log((.499+R)/(.499-R))<.875\) for \(i=1\), and \(<.24\) otherwise, using \(1.499\) in place of \(.499\). Including \(g_i\), the log oscillation is at most \(\max(.875+.43,.24+2\cdot.43)+.05<\log 4\).

For the normalized arcsine law in \(t=(y-m_i)/q\), the integral of \((t-r)_+\) is at most
\[
 \frac{\sqrt{R^2-r^2}-r\arccos(r/R)}{\pi}<.048 .
\]
This follows by writing \(t=(r_i/q)\cos\theta\) for uniform \(\theta\in[0,\pi]\) and increasing the radius to \(R\) (use, for example, \(\arccos(r/R)>1.12\) from the cosine series). After scaling \(h_i\) to be between 1 and 4, the integral of \((t-r)h_i\) is at most \(-r+3\cdot.048<0\). Applying the same bound to \(-t\) proves the box assertion.

The map is coordinatewise nondecreasing. In row \(i\), varying \(c_j\) for \(j\ne i\) gives the covariance of \(y\) with \(-1/(y-c_j)\) under the trial distribution, which is nonnegative since the latter function is increasing on \(J_i\). The covariance of increasing functions of one variable is nonnegative by taking half the expectation of the product of their differences on two independent copies. Row \(i\) is independent of trial \(c_i\). Iterating from the componentwise lower corner now gives an increasing sequence with a limit in the box. By continuity the limit is fixed, so the polynomial with these roots has all the required zero integrals. Uniqueness proves (14), including the last estimate from \(r_i\ge .349q\).

At this fixed point define the Jacobian \(K\) of the mean map, with \(K_{ii}=0\). For \(j\ne i\) the covariance above gives
\[
 K_{ij}=\mathbb E_i\frac{(y-c_i)^2}{(y-c_j)(c_i-c_j)}
       \le \frac{R^2}{(d_n-r-R)(d_n-2r)},\qquad n=|i-j|.               \tag{15}
\]
Indeed \(\mathbb E_i(y-c_i)^2\le r_i^2\). In particular
\[
 0\le K_{ij}\le \frac{.36}{(i-j)^2}\ (i\ne j),\qquad
         \max(\|K\|_1,\|K\|_\infty)\le .95 .                         \tag{16}
\]
Here the matrix norms are maximum absolute column and row sums. Twice the sum of the right sides of (15) for \(1\le n\le4\) is \(<.863\), and for \(n\ge5\) twice each bound is at most \(.30/n^2\). Thus either sum is \(\le.863+.30/4<.95\).

### 3.2 Momentum and frequency bounds

Use **unweighted** \(L_i,P,c_i,H_i,D_i\) from now on unless specified. We prove
\[
 .03\sqrt{iq}\ \le\ \omega_i=\pi^{-1}\operatorname{Re}p(\sqrt{c_i}+i0)
                       \ \le\ 6\sqrt{iq},                            \tag{17}
\]
where \(p\) is defined in the upper half of the complex \(k\)-plane by
\[
 p'(k)=\frac{P(k^2)}{\prod_j\sqrt{(k^2-a_j)(k^2-b_j)}},
 \qquad p(k)=k+O(1/k)\quad(k\to\infty).
\]
In formulas involving the same letter for an index, the imaginary unit is also written \(\mathrm i\). Each root as a function of \(z=k^2\) has cut \(J_j\) and is asymptotic to \(z\), hence negative on the real axis to the left of its cut. The derivative has expansion \(1+O(k^{-2})\), so the normalization determines its primitive. The primitive extends continuously to the boundary, with integrable inverse square-root singularities of its derivative.

Write \(I_i=[\sqrt{a_i},\sqrt{b_i}]\) and \(v(u)=\operatorname{Im}p(u+\mathrm i0)\), which is even by reflection and normalization. On each positive \(I_i\), with \(y=u^2\),
\[
               dv=-\tfrac12(y-c_i)H_i(y)\,dy .
\]
This follows from the upper-side value \(+\mathrm i\sqrt{(y-a_i)(b_i-y)}\) of the cut factor. The change across \(I_i\) is zero by \(L_i(P)=0\). Elsewhere off the reflected and positive cuts the derivative is real. Hence \(v=0\) off the cuts, \(v\ge0\) throughout and
\[
 v_i:=\max_{I_i}v=v(\sqrt{c_i})=\tfrac14\int_{J_i}|y-c_i|H_i(y)\,dy,
                   \qquad \sup v\le5\sqrt q .                        \tag{18}
\]
To prove the bound, the Cauchy formula gives
\[
 p(k)=k+\frac1\pi\int_{\mathbb R}\frac{v(u)}{u-k}\,du .
\]
Continue \(p-k\) into the lower half-plane by conjugate reflection. The jump is \(2\mathrm i v\), the large-circle contribution vanishes, and the small endpoint arcs contribute zero by continuity. At a positive point \(x=\sqrt{c_j}\) of global maximum, \(p'(x+\mathrm i0)=0\) gives
\[
                  \pi=\int_{\mathbb R}\frac{v(x)-v(u)}{(x-u)^2}\,du .
\]
Indeed take imaginary parts at \(x+\mathrm i\epsilon\), subtract the Poisson integral of the constant \(v(x)\) and divide by \(\epsilon\). Near \(x\) the numerator is \(O((x-u)^2)\), so dominated convergence applies.

With \(\ell_j=\sqrt{q/j}\), \(I_j\) has length at most \(\ell_j\), while both adjacent bands have length at least \(.1\ell_j\), counting the interval from 0 on the left at \(j=1\) and the infinite last band on the right at \(j=N\). These follow by dividing the energy lengths by the sum of square roots of endpoints, using length at most \(.702q\) for the cut and at least \(.298q\) between cuts. For example \(\sqrt{b_j}\ge.9\sqrt{jq}\) and \(\sqrt{b_j}+\sqrt{a_{j+1}}\le2.1\sqrt{jq}\). If \(d_1,d_2\) are the distances of \(x\) from its endpoints in units of \(\ell_j\), keeping the two bands in the integral gives the lower bound
\[
 \frac{v_j}{\ell_j}\sum_{\ell=1}^2\frac{.1}{d_\ell(d_\ell+.1)}
 \ \ge\ \frac{v_j}{\ell_j}\frac{.2}{.5\cdot .6}
\]
by convexity and \(d_1+d_2\le1\). This proves (18).

For the identity in (17), take a real polynomial \(f\) of degree \(<N\) and integrate
\[
               \frac{p(k) f(k^2)}{\prod_j\sqrt{(k^2-a_j)(k^2-b_j)}}
\]
around an upper half-disk, with the diameter traversed left to right. At infinity the coefficient of \(1/k\) is the coefficient of \(y^{N-1}\) in \(f\). The imaginary part of the integral on the real line comes only from the cuts. On a positive cut the real part of \(p\) is constant there, and the contribution is \(-\tfrac12\operatorname{Re}p(\sqrt{c_i}+\mathrm i0)L_i(f)\). Its negative reflection gives the same by \(p(-\overline k)=-\overline{p(k)}\). Endpoint arcs again vanish. Comparing with (9) gives the identity.

The real part of \(p'\) on the real axis is zero inside the cuts and at least one inside every band by differentiating the Cauchy formula. As \(p(0)=0\) by symmetry and \(v(0)=0\), the lower bound follows by summing \(.1\ell_j\) for \(j\le i\). For the upper bound put \(a=\sqrt{iq}\). The Poisson integral of \(\operatorname{Re}p'\) at \(\mathrm i a\) equals \(p'(\mathrm i a)\). Indeed integrate \(p'-1\) against \(((u-\mathrm i a)^{-1}-(u+\mathrm i a)^{-1})/(2\pi\mathrm i)\), closing the contour upwards and using integrability at the endpoints. The kernel is at least \(1/(2\pi a)\) on \([-a,a]\). It follows that
\[
 \omega_i\le a p'(\mathrm i a)
 \le a+\frac{a\sup v}{\pi}\int_{\mathbb R}\frac{du}{u^2+a^2}
 \le a+5\sqrt q .
\]
This proves (17).

### 3.3 Period matrix estimates

Put \(f_j=P/(y-c_j)\), a basis of polynomials of degree \(<N\) by evaluation at the roots, and \(C_{ij}=L_i(f_j)\). Then
\[
 C=\operatorname{diag}(D_i)(I-K),\qquad
            \frac{.16}{\sqrt{iq}}\le D_i\le\frac{700}{\sqrt{iq}} .     \tag{19}
\]
Indeed \(C_{ii}=D_i\). For \(i\ne j\), the integral is \(D_i\mathbb E_i[(y-c_i)/(y-c_j)]=-D_i K_{ij}\) by subtracting \(1/(c_i-c_j)\) from \(1/(y-c_j)\) in this expression. By monicity of the \(f_j\), \(C^{\mathsf T}\omega=\mathbf1\), so \((D_i\omega_i)_i=(I-K^{\mathsf T})^{-1}\mathbf1\). The entries are between 1 and 20 by the geometric series and (16). Use (17).

Now \(v_i\le100\ell_i\) by (14),(18),(19). Summing areas and differentiating the Cauchy formula gives
\[
 \int v\le 10^3 q B,\quad
 |p'(\mathrm i s)-1|\le 10^3 q B/s^2\quad(s>0),\qquad
 \sup_{|k|=\sqrt{10}}|p'(k)-1|\le10^3 q B .                          \tag{20}
\]
For the last bound use distance to the support of \(v\) and reflection for the lower half-plane. The expansion at infinity also shows
\(\mathbb E W=\sum_j(a_j+b_j-2c_j)=2\pi^{-1}\int v\), by (12) and comparison of the \(k^{-2}\) terms in \(p'\).


## 4. Obtaining exact periodicity [proved]

It remains to make (10) hold without losing (6). This section gives a smooth right inverse for the differential of the frequency map, uniformly in \(N\) in maximum norm.

### 4.1 Endpoint differentiation

Let \(\mathcal L=\sum_i\omega_i L_i\). For a polynomial of degree below \(N\) it extracts the coefficient of \(y^{N-1}\), by (9). For any endpoint \(e\) and any fixed such polynomial \(f\) we claim
\[
         \sum_i \frac{\partial\omega_i}{\partial e}L_i(f)
             =\frac{P(e)}{2\mathscr R'(e)} f(e).                      \tag{21}
\]
Represent each \(L_i\) by a fixed constant times a positively oriented small contour integral of \(f(y)/\sqrt{\mathscr R(y)}\) around its cut \(J_i\), using the energy cut factors from §3.2 and the principal root of the factor \(y\) on the complement of the cuts and the negative axis. This representation follows by the opposite values on the two sides of the cut and holds with moving endpoints in a small neighborhood. It also defines the integrals below for rational functions having poles on that cut. All entries in (9) are smooth in the endpoints. Differentiation of \(\mathcal L(f)\) gives the left side of (21) as \(-\mathcal L(f(y)/(y-e))/2\). The quotient involving \(f(y)-f(e)\) contributes zero, being polynomial of degree at most \(N-2\).

To evaluate the remaining contour integral form the polynomial
\[
 T(z)=\mathcal L_y\left(
   2\frac{\mathscr R(y)-\mathscr R(z)}{(y-z)^2}
     -\frac{\mathscr R'(y)+\mathscr R'(z)}{y-z}\right).                \tag{22}
\]
The parenthesis is polynomial by cancellation at \(y=z\). For a monomial of degree \(m\ge2\) of \(\mathscr R\) with coefficient 1, it contributes
\(\sum_{k=0}^{m-2}(2k+2-m)y^{m-2-k}z^k\), by division, with contributions zero for lower degrees. Thus \(T\) is monic of degree \(N\), since at \(k=N\) the coefficient from \(m=2N+1\) is \(y^{N-1}\) and \(\mathcal L\) kills lower degrees.

All \(L_i(T)\) vanish. In fact after division by \(\sqrt{\mathscr R(y)}\sqrt{\mathscr R(z)}\) the parenthesis is
\[
 -2\partial_y\frac{\sqrt{\mathscr R(y)}}{(y-z)\sqrt{\mathscr R(z)}}
 -2\partial_z\frac{\sqrt{\mathscr R(z)}}{(y-z)\sqrt{\mathscr R(y)}} .
\]
Use disjoint contours (nested when both encircle the same cut) to integrate the two total derivatives. Hence \(T=P\). At \(z=e\), the terms involving \(\mathscr R(y),\mathscr R'(y)\), after division by \(\sqrt{\mathscr R(y)}\), are again a total derivative in \(y\). This leaves
\(P(e)=-\mathscr R'(e)\mathcal L(1/(y-e))\), which proves (21).

### 4.2 A right inverse using both endpoints

For an endpoint \(e\in J_i\) put
\[
 \lambda_e^*=\frac{P(e)^2}{2\mathscr R'(e)},\qquad
 |\lambda_e^*|=\frac{h_i(e)^2(e-c_i)^2}{2(b_i-a_i)}\ge 3\cdot10^{-6}/i .
\]
Here \(h_i(e)\ge D_i/(4\pi)\ge .012/\sqrt{iq}\) by (13),(14),(19). For a desired frequency differential \(d\omega\), prescribe \(\lambda^*_{b_i} db_i=y_i,\ \lambda^*_{a_i} da_i=-y_i\). Testing (21) with the basis \(f_j\) at the given parameters requires
\[
 T_0^{\mathsf T}y=C^{\mathsf T}d\omega,\qquad
 (T_0)_{ij}=\frac1{b_i-c_j}-\frac1{a_i-c_j}.                          \tag{23}
\]
The diagonal of \(q T_0\) is at least \(4/.702\). For \(n=|i-j|\ge1\), the off-diagonal entries in modulus are at most
\[
       \frac{.702}{(n-.503)(n+.197)}\le \frac{1.2}{n^2}
\]
by (6),(14), keeping both distances in the denominator. The weighted sum
\[
 \sum_{i\ne j}\frac{\sqrt{j/i}}{(i-j)^2}
 \le 2\sum_{n\ge1}\frac1{n^2}+\frac12\sum_{i<j}\frac1{i(j-i)}
 \le 2\cdot1.7+.5
\]
uses \(\sqrt{j/i}\le1+(j-i)/(2i)\) for \(i<j\), the first four square terms and an integral tail for the first sum, and \(\sum_{i<j}1/i\le j/2\) for the second. Hence in each column the diagonal exceeds the sum of absolute off-diagonal entries weighted by \(\sqrt{j/i}\) by at least 1. Also \(\sum_i |C_{ij}|\le 2000/\sqrt{jq}\) by (16),(19) and the same sum.

At a maximizing index for \(\sqrt j |y_j|\) this gives
\[
 \max_j\sqrt j |y_j| \le q\max_j \sqrt j |(C^{\mathsf T}d\omega)_j|
                   \le 2000\sqrt q\,\|d\omega\|_\infty .
\]
It proves invertibility as well, by applying the first estimate to a null vector. Since \(i q<2\), we obtain the smooth right inverse
\[
                    \max_e|de|\le 10^9\|d\omega\|_\infty .             \tag{24}
\]
Smoothness uses simplicity of the roots \(c_i\). Equation (23) verifies the required differential on a basis.

Starting from the central endpoints in (6), set \(\Delta\omega\) to be the vector from the current \(\omega\) to its componentwise nearest multiple of \(1/L\). Keep this vector fixed. Run the smooth ODE in endpoint space obtained by applying the right inverse (23) to \(\Delta\omega\) at each point, for time 1. By (24) the movement of any endpoint is at most \(10^9/(2L)<.001q\), so the solution stays in the interior and exists up to time 1. Its frequencies change linearly at velocity \(\Delta\omega\). This proves (10) for the prescribed period.

## 5. A small potential on the entire period [proved]

We now use the distribution (11) for the chosen endpoints. The estimates concern a single randomly chosen initial point. Values at different times need no independence.

### 5.1 Concentration of linear statistics

Let \(f\) be real and Lipschitz on the separate intervals, with Lipschitz constants \(l_i\). Put \(S=\sum_i f(\mu_i)\), \(\tau^2=q^2\sum l_i^2\), \(l_*=\max l_i\). For real \(\lambda\) such that \(|\lambda|q l_*\le .05\), we have
\[
                 0\le\log\mathbb E e^{\lambda(S-\mathbb E S)}
                      \le 1.25\lambda^2\tau^2 .                      \tag{25}
\]
To prove it we will bound the variance of \(S\) under (11) tilted by \(\exp(\lambda S)\) for every such \(\lambda\). The variance is the second derivative of the log on the left. Since the log and its first derivative vanish at zero, the variance bound below will imply (25).

First, under the general product tilts in §3.1 any two bounded continuous coordinatewise nondecreasing functions of the \(\mu_i\) have nonnegative covariance. The one-variable case was noted there. Proceed by induction conditioning on the last variable. The conditional density has the same Vandermonde form times individual weights (no oscillation condition is needed here). Increasing the last variable from \(u\) to \(v\) changes the conditional law on the remaining variables by a factor proportional to \(\prod_{j<N}(v-\mu_j)/(u-\mu_j)\), a coordinatewise increasing function. Hence conditional expectations of increasing functions increase by the induction hypothesis, also accounting for their explicit dependence on the last variable. Decomposing the covariance into mean conditional covariance and covariance of the two conditional means proves the assertion.

Use \(\operatorname{Cov}_g\) for covariance under a tilt. Write \(U_{ij}=\operatorname{Cov}_g(\mu_i,\mu_j)\ge0\). As \(l_i y\pm f(y)\) are nondecreasing on \(J_i\), adding the covariance inequalities with signs \((+,-)\) and \((-,+)\) yields
\[
 \operatorname{Var}_g S\le\sum_{i,j} l_i l_j U_{ij}
                    \le\sum_i l_i^2\sum_j U_{ij}.
\]
To bound the row sum, vary the weight in just interval \(i\) by a further factor \(e^{t y}\). The derivative of the tilted expectation of \(\sum_j\mu_j\) at \(t=0\) is \(\sum_j U_{ij}\). By the tilted version of (12) this expectation is the sum of the roots \(c_j^g(t)\) of the tilted monic polynomial. Its roots depend smoothly on \(t\) by the invertible moment matrix and simplicity, even if \(g\) is at the oscillation limit. Differentiating their fixed point equations in §3.1 gives
\[
 (I-K)c'(0)={\bf e}_i\operatorname{Var}_i y .
\]
Here \(K\) and the one-variable variance use the weights at \(t=0\), and the right side differentiates the changed weight with the trial centers held fixed. Equation (16) implies
\(\sum_j U_{ij}\le20(.351q)^2\le2.5q^2\).
Now take \(g_i=\lambda f\), which satisfies the oscillation condition. We get \(\operatorname{Var}_g S\le 2.5\tau^2\), proving (25).

For real or complex \(f\) with the same definitions of \(S,l_i,\tau\), (25) gives
\[
 \Pr\{|S-\mathbb E S|>x\}
 \le4\exp(-\lambda x/2+1.25\lambda^2\tau^2)
                      \qquad(0<\lambda q l_*\le .05).                 \tag{26}
\]
Use the bound for real and imaginary parts separately at \(\pm\lambda\), with threshold \(x/2\). For real \(f\) we can use \(2\exp(-\lambda x+1.25\lambda^2\tau^2)\). A statistic with \(l_*=0\) is deterministic.

### 5.2 Choosing one orbit

Write \(\sigma=\sqrt{qB}\) and use dyadic scales \(s=2,1,1/2,\ldots,s_0\), where the last one is chosen so that
\[
                   10^4\sigma\le s_0<2\cdot10^4\sigma .
\]
There are at most \(B\) of them since \(s_0\ge N^{-1/2}\) and \(2+B/(2\log 2)\le B\). Here and below smallness estimates use \(q<2e^{-B},\ B\ge30\log 10\), for example \(\sigma<1.2\cdot10^{-14}\). Apply (25)–(26) to the following functions.

1. For \(f(y)=\log(s^2+y)\) take \(l_i=1/(s^2+.149 i q)\). Then \(\tau^2\le7 q/s^2\) by the integral from index zero to infinity.
2. For \(f(y)=\log(1-y/z),\ |z|=10\), take the branch given by the series at \(y=0\). The derivative bound \(1/8\) gives \(\tau^2\le q\) since \(Nq<2\).
3. For \(f(y)=y\) take \(l_i=1\), giving \(\tau^2\le2q\).

In the first two cases use \(\lambda=3s\sqrt{B/q}\) and threshold \(100\sigma/s\), setting \(s=1\) in case 2. Then \(\lambda q l_*\le.05\) and the failure probabilities are at most \(4e^{-70 B}\). In the last case use \(\lambda=\sqrt{B/q}\) and threshold \(40\sigma\), with failure probability at most \(2e^{-37B}\).

Take positions \(x\in[0,L]\) and arguments of \(z\) on the circle on meshes of step at most \(N^{-10}\), using the least number of equal steps and including the endpoints. Invariance gives the bounds at every mesh point, with the same expectations at all positions. There are fewer than \(N^{24}\) tests by (2). The union bound gives an initial point where none fail. To pass to all positions and arguments, (7) gives
\[
 |\phi_i'|\le2\sqrt{2}
       \prod_{j\ne i}\left(1+\frac1{.298 |i-j|}\right)^{1/2}
 < N^4.
\]
Each factor uses the nearer endpoint for the denominator and the geometric mean for the numerator, and the product is bounded by \(\exp((1+B)/.298)\) by harmonic sums. Thus \(|\mu_i'|\le q N^4,\ |\partial_x S|\le N^6\) since \(l_i\le1/(.149q)\), and the angular derivatives of \(S,\mathbb E S\) are bounded by \(2N\) on the circle. The mesh errors are less than \(\sigma/2\), since \(N^{-4}+4N^{-9}<\sigma/2\). By case 3 and the mean bound after (20), \(\|W\|_\infty\le100\sigma\).

For the two logarithms put \(S_c=\sum_i f(c_i)\), and \(z=-s^2\) in case 1. By (12),
\[
 e^{S-S_c}=F(z,x)/P(z),\qquad \mathbb E e^{S-S_c}=1,\qquad
 \frac{F(z,x)}{P(z)}=\frac{e^{S-\mathbb E S}}{\mathbb E e^{S-\mathbb E S}} .
                                                                      \tag{27}
\]
In case 1 the log of the denominator is between 0 and \(9 q/s^2\) by (25) with argument 1. In case 2, for a fixed \(z\), \(|S-\mathbb E S|\le Nq/8\le1/4\) deterministically. Expanding the exponential through degree one, the denominator differs from 1 by at most \(\mathbb E|S-\mathbb E S|^2\le5q\), using the variance bound on each part. Therefore, on the chosen orbit we have uniformly
\[
 \left|\frac{F(-s^2,x)}{P(-s^2)}-1\right|\le 104\sigma/s,\qquad
 \sup_{|z|=10}\left|\frac{F(z,x)}{P(z)}-1\right|\le250\sigma .         \tag{28}
\]
Indeed the numerator in (27) is the exponential of a number of modulus at most \(101\sigma/s\) with the convention \(s=1\) in case 2. For case 1 use \(u=\sigma/s\le10^{-4}\), so that \(\exp(101u+9u^2/B)-1\le104u\) by the series.


### 5.3 Bounds for the trace potential and the first-order factor

Put
\[
 T(z,x)=\frac{F(z,x)}{\prod_i\sqrt{(z-a_i)(z-b_i)}},\quad
 \rho_s(x)=\frac{\sqrt{-\mathscr R(-s^2)}}{|F(-s^2,x)|}.
\]
From (20),(27)–(28),
\[
 \sup_{|z|=10}|T-1|\le300\sigma,\qquad
 |\rho_s-s|\le110\sigma,\qquad
 \operatorname{osc}_x\log |F(-s^2,x)|\le 202\sigma/s .               \tag{29}
\]
Indeed \(T=(F/P)p'(\sqrt z)\) and \(\rho_s=s/T(-s^2,x)\), with \(T(-s^2,x)>0\). For \(u=\sigma/s\le10^{-4}\), \(|T(-s^2,x)-1|\le104u+(1+104u)10^3u^2\le105u\). The oscillation follows from case 1 above.

At infinity \(T=1+W/(2z)+O(z^{-2})\). To estimate derivatives on the circle put \(\psi=\sqrt{T}\), with the branch near 1. Equation (8) gives
\[
                      \psi''=(W-z+z/T^2)\psi .
\]
Use \(\|W\|_\infty\le100\sigma\) and (29). Then \(|\psi-1|\le300\sigma,\ |\psi''|\le6300\sigma\), using \(|T^{-2}-1|\le2.01|T-1|\) here. Thus \(|\psi'|\le4000\sigma\) by Taylor's formula over a unit interval. Differentiating \(T=\psi^2\) twice and extracting the coefficient of \(1/z\) gives \(\|W'\|_\infty,\|W''\|_\infty\le3\cdot10^5\sigma\), since each coefficient costs at most 10 times the maximum modulus on the circle.

Write \(w_s=F_x(-s^2,x)/(2F(-s^2,x))\), consistently with \(w_0\) from §2.2. For positive scales
\[
                    w_s'=W+s^2-\rho_s^2-w_s^2 .                      \tag{30}
\]
In particular \(|s^2-\rho_s^2|\le222s\sigma\). At \(s=2\) use \(\psi=\sqrt{T(-4,x)}\), with \(|\psi-1|\le60\sigma\), \(|\psi''|\le560\sigma\) and \(w_2=\psi'/\psi\). The same unit-interval argument gives \(\|w_2\|_\infty\le500\sigma\). For adjacent scales let \(u=w_s-w_{2s}\). A primitive of \(u\) has oscillation at most \(152\sigma/s\) by (29), while
\[
                  |u'+(w_s+w_{2s})u|\le666s\sigma .
\]
The positive integrating factor \(\sqrt{|F(-s^2,x)F(-4s^2,x)|}\) has maximum divided by minimum at most \(\exp(152\sigma/s)<1.02\) by (29). In an interval of length \(1/s\) **centered** at any \(x\), the mean value theorem for the primitive gives some point with \(|u|\le152\sigma\). Integrating from that point over distance at most \(1/(2s)\) gives \(\|u\|_\infty\le1.02(152+333)\sigma<500\sigma\). Periodicity permits any such interval. Summation yields \(\|w_{s_0}\|_\infty\le 500 B\sigma\).

Finally \(w_s\pm\rho_s\) solve \(m'=W+s^2-m^2\) since \(\rho_s'=-2w_s\rho_s\). Each difference \(m-w_0\) has derivative \(s^2>0\) at every zero. A periodic differentiable function cannot have only strictly upward crossings and have any zeros, by continuity and isolation of such crossings. The means of both \(w_s\) and \(w_0\) are zero, so
\[
                         w_s-\rho_s<w_0<w_s+\rho_s .
\]
Taking \(s=s_0\) gives \(\|w_0\|_\infty\le(500B+20110)\sigma\le10^3 B\sigma\). Since \(10^6 B^2\sigma\le10\) at \(30\log10\) using \(q<2e^{-B}\), with a decreasing upper bound thereafter, \(w_0'=W-w_0^2\) gives \(\|w_0'\|_\infty\le110\sigma\). Differentiating it twice more gives both higher derivatives bounded by \(4\cdot10^5\sigma\le10^4 B\sigma\), by the bounds on \(W',W''\). This proves (3) and completes the grid lemma. \(\square\)

## 6. Separation of the three axes [proved]

### 6.1 Parameters and an auxiliary curl operator

For (1) choose
\[
 \begin{split}
 M&=\lceil 10^{65}\delta^{-4}h\rceil,\qquad
 N=2M,\quad q=(M+1/2)^{-1},\quad B=\log N,\\
 a&=10^4\sqrt q\, B^{3/2},\qquad
 t=.005\, q^{1/6},\qquad
 \alpha=10^{-4} (q/B)^{1/4},\qquad y_*=\frac{5\cdot10^5 q B^2}{\alpha^2 t}.
 \end{split}                                                        \tag{31}
\]
Take \(L=10^{13}N\) rounded **up** to a multiple of \(2\pi t\), preserving (2). We record the following inequalities, also used with alternative scales in the phase supplement. Define \(A_Y=8a^2/(\alpha^2 t y_*)\).
\[
 \begin{gathered}
 B\le5h,\quad a\le10^{-5}\alpha,\quad
 \alpha\le 10^{-20}\delta,\quad \alpha y_*\le10^{-20}\delta^2,\quad
 y_*\le.04,\quad t\le10^{-13},\quad 24 t A_Y\le2\cdot10^{-7},\\
 10^{8}a^3\le5\cdot10^{-5}q,\quad
 10^6\alpha^2t^3\le10^{-8}q,\quad
 100\alpha^2t^2 y_*^2\le10^{-3}q,\quad
 3000 a\alpha t^2\le10^{-4}q,\\
 2100\alpha a^2\le2\cdot10^{-4}q,\quad
 \alpha^2\sqrt{q B}\le10^{-8}q,\quad
 \alpha^4\le10^{-16}q,\quad 200\alpha^2 t^2 a\le10^{-6}q .
 \end{gathered}                                                     \tag{32}
\]
For detail, \(x=\log(1/\delta)\) gives \(B\le65\log 10+\log4+4x+\log h\le200+5x\). Write \(q\le Q=10^{-65}\delta^4/h\) and \(B\le B_+=\log(2/Q)+1\), by the rounding of \(M\). The quantities \(\alpha/\delta,\ \alpha^2\sqrt{qB}/q,\ \alpha^4/q,\ 10^6\alpha^2 t^3/q\) are bounded respectively by \(10^{-20},10^{-8},10^{-16}, 2\cdot10^{-9}\) by substitution. For the others substitute \(y_*=10^{16}q^{1/3}B^{5/2},\ A_Y=1600B\) and use \(q\le Q,\ B\le B_+\). Each resulting ratio of left to right sides, apart from \(B/(5h)\), is a constant times \(Q^\beta B_+^\nu \delta^{-m}\) with \(4\beta-m\ge1/3\) and \(0\le\nu\le 9/2\). They decrease in \(x\) since \(B_+\ge159,\ B_+'\le5\). At \(x=\log 2\) use \(Q\le10^{-65}/6400,\ B_+\le161\). For example
\[
 100\alpha^2t^2 y_*^2/q=2.5\cdot10^{21}\sqrt q B^{9/2}< 8.5\cdot10^{-4},
 \qquad 10^{8}a^3/q=10^{20}\sqrt q B^{9/2}<3.4\cdot 10^{-5}.
\]
The bounds on the remaining ratios by direct substitution, ordered as \(a/(10^{-5}\alpha),\,\alpha y_* /(10^{-20}\delta^2),\,y_*/.04,\,t/10^{-13},\,24tA_Y/(2\cdot10^{-7})\) then the ratios for \(3000a\alpha t^2,2100\alpha a^2,200\alpha^2t^2a\), are \(.46,.003,.96,.18,.53,.80,.78,.01\). The scale \(\alpha\) allows a stronger scalar part in a fast modulation. Only the anisotropic part will require contrast on the scale of \(\delta^2\).

Use arbitrary unit quasi-periodic multipliers on the three faces of the \(L\)-cube. We use quasi-periodic fields in physical coordinates, with Fourier frequencies including the quasi-momentum. Set
\[
 w=(w_0(x_1),w_0(x_2),w_0(x_3)),\quad C=\operatorname{curl},\qquad
 P_*=(C+w\times)(C-w\times)-I .
\]
Take its closed form \(\|(C-w\times)u\|^2-\|u\|^2\) on the space \(H_{\rm curl}\) with norm \((\|u\|^2+\|Cu\|^2)^{1/2}\), where \(\|\cdot\|\) on fields is the \(L^2\) norm. This domain has no divergence constraint.

For variable \(i\) write \(D_i=\partial_i-w_i\). Use an orthonormal eigenbasis of \(D_i^*D_i\) with eigenvalues \(k_i^2\ge0\) and a paired basis of \(D_iD_i^*\). Here \(D_i^*=-\partial_i-w_i\). For positive eigenvalues the pairing by \(D_i/k_i\) is an isometry with inverse \(D_i^*/k_i\) by the equations. The kernels also pair. Each is one-dimensional precisely for multiplier 1, by solving the first-order equations and using mean zero, and otherwise zero-dimensional.

For vector component \(j\) use the product basis with the partner in coordinate \(j\) and the original bases in the other variables. For any given triple of labels the three components of \(C-w\times\) act on the coefficient vector \(v\) by \((k_1,k_2,k_3)\times v\). For instance the first output is \(k_2v_3-k_3v_2\), with the same product basis in both terms, namely the partners in coordinates 2 and 3. Thus the form splits into three-dimensional blocks with eigenvalues
\[
                       -1,\quad \sum_i k_i^2-1,\quad\sum_i k_i^2-1.
\]
This splitting on finite products gives the full form. Smooth fields are dense in \(H_{\rm curl}\) by Fourier truncation. Their product expansions converge in \(H^1\), since the sum of the three scalar nonnegative forms plus the squared norm gives an equivalent \(H^1\) norm for each component and is diagonal in those products. Equivalently, apply the one-dimensional form expansions in each variable and Parseval in the others. Finite product sums are also dense in the direct sum form by truncation. In view of (5) we have, uniformly in the three multipliers,
\[
                         \|P_*^{-1}\|_{2\to2}\le25/q .                 \tag{33}
\]

### 6.2 Scalar corollary

The grid lemma by itself also gives, for \(d=2,3\),
\[
 W_d(\delta)\ge10^{-33}\delta^2 / h
 \quad\text{with a cell side in midpoint wavelengths at most }
                   10^{44}\delta^{-2}h .                           \tag{34}
\]
For this claim alone take \(M=\lceil10^{30}\delta^{-2}h\rceil\) in (2), with \(L=10^{13}N\). Then \(B\le5h\) and (3) gives \(3\|W\|_\infty<\delta\). Use the density \(1-\sum_{i=1}^d W(x_i)\) on the square or cube. In dimension two the distance from 1 to each sum of two axial energies is at least \(.19q\) by (4), since \(1/2-2(.151)>.19\). At \(\lambda=1\) the left side minus the weighted right side is the sum of \(d\) scalar operators minus 1, of inverse norm at most \(25/q\) by this observation and (5). A change of \(\lambda\) by at most \(q/100\) changes that operator by norm at most \(1.5q/100\). Thus all fibers miss the indicated neighborhood. For the link to a full gap use the argument of §9.1, now with the scalar gradient form in the density-weighted space. The ordered fiber eigenvalues are between free values divided by \(1+\delta\) and by \(1-\delta\), so any gap containing 1 has endpoint ratio at most \((1+\delta)/(1-\delta)\le3\). This proves the side and width estimates in (34).

## 7. Matching the low frequencies through second order [proved]

We will realize (33) at the target squared frequency 1. All error estimates below are operator norm estimates, independent of the quasi-momentum and of \(L\). In particular there is no cost proportional to the number of modes in a Fourier ball.

### 7.1 Elimination of the high frequencies

Use \(p=-i\nabla,\ T=C^2-I\), with symbol \((|p|^2-1)I-pp^{\mathsf T}\). Let \(U\) be Fourier projection onto \(|p|\le2\), \(Z=I-U\), and \(G\) the inverse of \(T\) on \(Z\), extended by zero on \(U\). Subscript 0 denotes compression to \(U\), with the subspace and its projection identified. The high inverse has \(L^2\) norm at most one. It has norm at most 2 from the form dual \(H_{\rm curl}^*\) to \(H_{\rm curl}\), since on longitudinal vectors the form norm weight is 1 and the symbol is \(-1\), and on transverse vectors \((1+|p|^2)/(|p|^2-1)\le5/3\). The low subspace embeds in the form domain with norm \(\le\sqrt5\).

For a self-adjoint form perturbation \(F\) of norm \(b\le1/10\) from \(H_{\rm curl}\) to its dual, the high block \(Z(T+F)Z\) therefore has an inverse \(G_F\) on \(Z\), extended by zero, of norm at most 3 in these spaces, with \(\|G_F-G\|\le6b\) by the geometric series. The Schur complement on \(U\) is
\[
 S(T+F)=T_0+F_0-(F G_F F)_0
       =T_0+F_0-(F G F)_0+E,\qquad \|E\|\le30 b^3.                   \tag{35}
\]
These are form products, and the error includes the two embeddings. A kernel vector produces a low kernel vector, nonzero unless the whole vector vanishes, by solving the high equation first. If \(T+F\) has a bounded \(L^2\) inverse then \(S^{-1}\) is its compression, by solving with arbitrary low right side. This argument only solves a high equation with a uniformly bounded inverse.

### 7.2 The gradient change and cancellation of the second derivatives

Let \(H_w=(\partial_i w_j)_{i,j}\), the diagonal Jacobian of the vector \(w\). Define
\[
 \begin{split}
 A u&=\nabla(w\cdot u),\qquad A^*u=-w\operatorname{div}u,\\
 V&=(\operatorname{div}w) I-2H_w,\qquad V_2=|w|^2I-ww^{\mathsf T},\\
 P_*&=T+F_1+V_2,\qquad F_1=V+A+A^* .                               \tag{36}
 \end{split}
\]
The last identity follows by expanding the curls. In particular \(w\times Cu=\nabla(w\cdot u)-H_wu-(w\cdot\nabla)u\) and the transport derivative cancels. Although \(A\) separately differentiates, \(F_1\) has form norm at most \(2\|w\|_\infty\le4a\) from the original curl expression. On \(L^2\) the operators \(AU,A^*U,UA,UA^*\) have bounded extensions with norms at most \(20a\), by the product rule on the low subspace and adjoints. We have \(\|V\|_\infty\le 5a,\ \|V_2\|_\infty\le3a^2\). In operator formulas involving uncompressed derivatives one may first work on smooth fields. The low subspace consists of smooth fields and \(G,Z\) preserve smoothness.

Put
\[
 \begin{split}
 R_2&=(A Z A-A G V-\tfrac12 A G A^*)_0,\qquad
 J=-\tfrac12(I+\nabla\operatorname{div}) ww^{\mathsf T},\\
 B_1&= I_U+A_0+A_0^2+R_2+J_0,\qquad H=-\Delta-1,\\
 D&=V_2+A^* V+V A+A^* A
          -\tfrac12\big(H ww^{\mathsf T}+ww^{\mathsf T}H\big).
 \end{split}                                                        \tag{37}
\]
Each product here denotes composition, so \(H ww^{\mathsf T}\) acts on the entire product to its right. We claim
\[
 B_1^* S(P_*) B_1=(T+V+D-V G V)_0+E_1,\qquad
 \|E_1\|\le10^8a^3,\quad \|B_1-I_U\|\le 30a.                     \tag{38}
\]
For the calculation, \(TA=-A,\ GA U=-ZA U\) since \(A\) takes values in gradients. Equation (35) gives \(S(P_*)=(T+F_1+V_2-F_1 G F_1)_0\) through degree two in \(w\). Congruence by \(I_U+A_0+A_0^2\) cancels \((A+A^*)_0\) and adds the following quadratic terms,
\[
                    V_0 A_0+A_0^* V_0+A_0^* A_0 .
\]
In \(-(F_1 G F_1)_0\) the terms with \(G A U\) or \(UA^*G\) supply the complementary parts \((V Z A+A^* Z V+A^* Z A)_0\), plus \((A Z A+A^* Z A^*)_0\). The remaining terms are \(-((V+A)G(V+A^*))_0\). In total the excess beyond \((V A+A^* V+A^* A-V G V)_0\) is \(R_2+R_2^*\). It is canceled by the \(R_2\) in \(B_1\), since \(T_0R_2=-R_2\). Finally \(TJ=-H ww^{\mathsf T}/2\) by the symbol of \(T\), giving (38).

For an explicit error check, replacing \(G_F\) by \(G\) and discarding products with \(V_2\) in the quadratic term costs at most \(10^5 a^3\) by (35) with \(b\le5a\). The degree-zero, one and two terms of the resulting compression are bounded by \(3, 50a, 3000a^2\), using \(\|G\|_{2\to2}\le1\). In \(B_1\), the linear and quadratic parts are bounded by \(20a,2000a^2\), respectively, since \(\|U(I+\nabla\operatorname{div})\|\le5\). For terms of degrees at least three, take the part of those degrees in
\((1+20a+2000a^2)^2(3+50a+3000a^2)\).
After division by \(a^3\) it is below \(10^6\) by substitution at \(a=10^{-8}\) and positivity, and the preceding \(10^5 a^3\) error is multiplied by a factor less than two. This gives (38).

The operator \(D\) in (37) has order at most one. The second derivatives from \(A^* A=-w\Delta w^{\mathsf T}\) cancel those from the two \(H\) terms. Write \(D=D_0^{\rm mult}+\sum_m K_m\partial_m\). Direct differentiation gives
\[
 \begin{split}
 D_0^{\rm mult}&=|w|^2I+V H_w+\tfrac12\Delta(ww^{\mathsf T}),\\
 K_m&=\big((V+H_w){\bf e}_m\big)w^{\mathsf T}
             - w\big((V+H_w){\bf e}_m\big)^{\mathsf T}.               \tag{39}
 \end{split}
\]
Here the Laplacian in the first line acts only on the entries. Indeed the first derivatives from the cancellation of second derivatives give
\((\partial_m w)w^{\mathsf T}-w(\partial_m w)^{\mathsf T}\).
In degree zero in derivatives, the term \(-w(\Delta w)^{\mathsf T}\) from \(A^*A\) cancels the corresponding term from \(A^* V\) since the divergence of the columns of \(V\) gives \(-\Delta w\). The \(ww^{\mathsf T}\) part in \(V_2\) cancels with the contribution of the constant in \(H\).

In particular \(K_m\) is skew and supported in row and column \(m\). It is independent of \(x_m\), since \((V+H_w){\bf e}_m=(\sum_{j\ne m}\partial_j w_j){\bf e}_m\) and the \(w_m\) part cancels. From (3) and the product rule,
\[
 \|D_0^{\rm mult}\|_\infty\le100a^2,\qquad
              |(K_m)_{im}|\le 2.2\cdot10^5 q B^2 .                  \tag{40}
\]
In the last bound we used \(\|w_0\|_\infty\le10^3\sqrt q\, B^{3/2}\) and \(\|w_0'\|_\infty\le110\sqrt{qB}\). We will synthesize these first derivatives and retain the multiplication term as part of an electric tensor.


## 8. A real electric tensor with a complete exclusion interval [proved]

### 8.1 Seven pairs of modes

The Fourier amplitudes will consist of a constant scalar matrix and a much smaller, spatially varying imaginary diagonal matrix. Use the three coordinate vectors \(\nu={\bf e}_i\) and the four diagonals \(\nu=(1,\pm1,\pm1)\) as representatives, together with their negatives. Set
\[
 s_\nu=1/\sqrt{15}\quad\text{on the axes},\qquad
 s_\nu=\sqrt{9/40}\quad\text{on the diagonals}.
\]
For \(\nu={\bf e}_i\) let \(Y_\nu(x)\) be real diagonal with \(i\)-th entry zero and
\[
               (Y_\nu)_{mm}=\frac{(K_m)_{im}}{2s_\nu\alpha^2 t}
                         \quad(m\ne i).                              \tag{41}
\]
Use \(Y_\nu=0\) at the four diagonal directions and \(Y_{-\nu}=-Y_\nu\). Write \(X_\nu=s_\nu I+\mathrm iY_\nu\). By (31),(40) the \(Y_\nu\) have sup norm bounded by \(y_*\), since \(2s_\nu\ge 1/2\) and \(5\cdot10^5 q B^2/(\alpha^2 t)=y_*\).

The inverse of \(T\) at frequency \(\nu/t+p\) has symbol
\[
 G_\nu(t,p)=\frac{t^2 I-(\nu+t p)(\nu+t p)^{\mathsf T}}{|\nu+t p|^2-t^2}.
\]
Its Taylor coefficients through order two are
\[
 \begin{split}
 G_{\nu0}&=-\nu\nu^{\mathsf T}/|\nu|^2,\\
 G_{\nu1}(p)&=-(\nu p^{\mathsf T}+p\nu^{\mathsf T}
                   +2(\nu\cdot p)G_{\nu0})/|\nu|^2,\\
 G_{\nu2}(p)&=\big(I-pp^{\mathsf T}-2(\nu\cdot p)G_{\nu1}(p)
                               -(|p|^2-1)G_{\nu0}\big)/|\nu|^2 .
 \end{split}
\]
For \(|tp|\le .2,\ t\le.01\),
\[
 \left\|G_\nu-\sum_{j=0}^k t^j G_{\nu j}\right\|
          \le 10^3 t^{k+1}(1+|p|^{k+1}),\qquad k=1,2 .                \tag{42}
\]
Indeed \(\|G_{\nu1}\|\le4|p|/|\nu|\), \(\|G_{\nu2}\|\le 10(1+|p|^2)/|\nu|^2\). Multiply each approximation by the denominator, of modulus at least \(.63|\nu|^2\). At order two the uncanceled terms are \(t^3(2(\nu\cdot p)G_{\nu2}+(|p|^2-1)G_{\nu1})+t^4(|p|^2-1)G_{\nu2}\) up to sign. This gives (42), and the order-one estimate follows also by adding back \(t^2 G_{\nu2}\).

Form the operators
\[
 \mathcal W_0=\alpha^2\sum_\nu X_\nu^* G_{\nu0} X_\nu,\qquad
 \mathcal W_1=\alpha^2 t\sum_\nu X_\nu^* G_{\nu1}(p) X_\nu ,
                                                                    \tag{43}
\]
summing over all 14 vectors and using operator composition. The constant term \(\mathcal W_0=-(11/15)\alpha^2 I\), since \(Y_\nu\nu=0\) and \(\sum_\nu s_\nu^2\nu\nu^{\mathsf T}/|\nu|^2=(11/15)I\) by sign and permutation symmetry. In \(\mathcal W_1\) the derivatives act on everything to the right. Opposite modes together give
\[
             2\mathrm i\alpha^2 t s_\nu
                       \big(G_{\nu1}(p)Y_\nu-Y_\nu G_{\nu1}(p)\big).
\]
For \(\nu={\bf e}_i\), \(G_{\nu1}\) has entries \(-p_m\) in positions \((i,m),(m,i)\) for \(m\ne i\), and zeros elsewhere. The nonzero entries of \(Y_\nu\) in position \((m,m)\) are independent of \(x_m\). The pair therefore gives
\(-2\alpha^2 t s_\nu (Y_\nu)_{mm}\partial_m\)
in position \((i,m)\) and its negative in \((m,i)\), with no multiplication term. By (39)–(41), summing proves \(\mathcal W_1=-\sum_m K_m\partial_m\).


We have to keep one more order for the **scalar** amplitudes. Define
\[
       \mathcal W_2=\alpha^2 t^2\sum_\nu s_\nu^2 G_{\nu2}(p)
        =\alpha^2 t^2\left[\left(\frac23+\frac{|p|^2}{15}\right)I
                                                    -\frac{pp^{\mathsf T}}5\right].
\]
For the equality let \(n=\nu/|\nu|\) and average with weights \(s_\nu^2/|\nu|^2\). These have total \(2/5\) on the axes and \(3/5\) on the body diagonals. Sign symmetry kills odd coordinate powers. Each \(n_i^2\) has average \(1/3\), each \(n_i^4\) average \(1/5\), and \(n_i^2n_j^2\) for \(i\ne j\) average \(1/15\). Thus the average of \((n\cdot p)^2nn^{\mathsf T}\) is \((|p|^2 I+2pp^{\mathsf T})/15\). Substitution into \(G_{\nu2}\) proves the equality. The crucial identity is
\[
        \mathcal W_2=\alpha^2 t^2\left(\frac{11}{15}I+T\,\ell(p)\right),
           \qquad \ell(p)=\frac{I+2pp^{\mathsf T}}{15}. 
\]
This follows by multiplying the symbol of \(T\) in §7.1. Define
\[
                M_0=D+\mathcal W_0+\mathcal W_1
                              +\frac{11}{15}\alpha^2 t^2 I .          \tag{44}
\]
Thus \(M_0=D_0^{\rm mult}+(11/15)\alpha^2(t^2-1)I\) is multiplication by a real symmetric matrix, of norm at most \(100a^2+\alpha^2\). The part \(T\ell(p)\) will be handled by congruence.

### 8.2 Filtering the envelopes and estimating the return through the high modes

We need the rapid oscillations to have exactly zero low-to-low part. Filter \(Y_\nu\) on the periodic extension, with Fourier multiplier
\[
     \prod_{j=1}^3 [2b(12t\xi_j)-b(24t\xi_j)],\qquad
                  b(u)=\max(1-|u|,0).
\]
This is convolution in each variable with a difference of two scaled kernels. Indeed the inverse Fourier transform of \(b\) is \((\sin(x/2)/(x/2))^2/(2\pi)\), of mass one, by convolving two intervals in frequency. The filter has sup norm cost at most 3 per variable. A more precise estimate for these particular envelopes gives
\[
 \|\widetilde Y_\nu\|_\infty\le1.01 y_*,\qquad
 \operatorname{supp}\widehat{\widetilde Y_\nu}\subset
                 \{|\xi|\le\sqrt3/(12t)\},\qquad
 \widehat{\widetilde Y_\nu}(\xi)=\widehat Y_\nu(\xi)\quad(|\xi|\le4).
                                                                      \tag{45}
\]
For the first inequality, each first partial derivative of \(Y_\nu\) has norm at most \(A_Y y_*\) by (39),(41) and the bounds by \(a\) through two derivatives. Indeed \((K_m)_{im}\) is a sum of two products of components of \(w\) and first derivatives, so a partial derivative has modulus at most \(4a^2\). For \(v=12t,24t\) estimate the cost of convolving the unfiltered \(Y_\nu\) in one variable with the kernel of \(b(v\xi)\) and subtracting \(Y_\nu\). Divided by \(y_*\) it is at most
\[
 \int_{\mathbb R}\min(2,A_Y|x|)
        \frac{1}{2\pi v}\left(\frac{\sin(x/(2v))}{x/(2v)}\right)^2 dx
 \le 10 A_Y v(1+\log(1/(A_Y v)))\le 10^{-4}.
\]
Split the integral at \(v\) and \(1/A_Y\) in \(|x|\), using \(|\sin u|\le\min(1,|u|)\), and apply (32). Thus the difference for the three-variable filter is at most \((1+3+9)3\cdot10^{-4}y_*\) by telescoping. The support claim follows from the multiplier, and the last assertion uses \(4\le1/(24t)\). Filtering preserves the diagonal form, the vanishing in direction \(\nu\), and independence of \(x_m\) in entry \((m,m)\). Put \(\widetilde X_\nu=s_\nu I+\mathrm i\widetilde Y_\nu\).

Define multiplication operators
\[
 F_{\rm fast}=\alpha\sum_\nu e^{\mathrm i\nu\cdot x/t}\widetilde X_\nu(x),
 \qquad \mathcal E= I-V-M_0-F_{\rm fast},\qquad
 m=1-\alpha\sum_\nu s_\nu e^{\mathrm i\nu\cdot x/t}.                  \tag{46}
\]
They are periodic by the choice of \(L\) and real symmetric by pairing. Set \(d=\delta/1024\). We have
\[
 \|F_{\rm fast}\|_\infty\le8\alpha,\quad
 \|\mathcal E-I\|_\infty\le10\alpha,\qquad |m-1|\le d,\qquad
                   \|\mathcal E-mI\|_\infty\le d^2 .                 \tag{47}
\]
Indeed \(14/2+6\cdot1.01\cdot .04<8\), \(\|M_0\|_\infty\le100a^2+\alpha^2\le2\alpha^2\) and \(\|V\|_\infty\le5a\). For the last bound use \(\|V\|_\infty\le400\sqrt{qB}\) by (3),(36), since the entries are signed sums of three derivatives. The rest costs at most \(2\alpha^2+6\cdot1.01\alpha y_*\). Use (32) and \(\sqrt q\le10^{-32}\delta^2/\sqrt h\).

Each shifted output on \(U\) lies within radius \(.2/t\) of \(\nu/t\) and outside \(|p|\le1/(2t)\). The 14 supports are disjoint from one another and from \(U\). Consequently
\[
 \begin{split}
 (F_{\rm fast})_0&=0,\\
 \left\|(F_{\rm fast}G F_{\rm fast})_0
          -(\mathcal W_0+\mathcal W_1+\mathcal W_2)_0\right\|
             &\le \alpha^2(10^6 t^3+100 t^2 y_*^2).                        \tag{48}
 \end{split}
\]
To verify the approximation in the second line take a pairing on low inputs of norm one. Different shifts give zero cross terms since \(G\) is a Fourier multiplier. For the same shift, remove the exponentials and use \(G_\nu(t,p)\) between the two inputs multiplied by \(\widetilde X_\nu\).

* For every term with a scalar amplitude on at least one side the multiplier can be applied on that side, where \(|p|\le2\). The error in using (42) through order two costs at most \(9\cdot10^3 t^3\) per term before the factor \(\alpha^2\), since \(s_\nu,\|\widetilde Y_\nu\|_\infty\le1\). In mixed terms \(\widetilde Y_\nu\) may be replaced by \(Y_\nu\) in the expansion, because the two low inputs differ by momentum at most 4. Contributions linear in \(Y_\nu\) cancel in even Taylor orders by the opposite modes. The scalar contributions to odd order cancel the same way.
* With \(\widetilde Y_\nu\) on both sides only axial modes occur. The terms of order zero and one vanish between these factors because \(\widetilde Y_\nu\nu=0\). In fact the exact symbol in the pairing reduces to \(t^2(I-pp^{\mathsf T})/(|\nu+tp|^2-t^2)\) there. The denominator is at least \(.63\) on the support, and on a low field \(u\) of norm one
\[
   \|p^{\mathsf T}(\widetilde Y_\nu u)\|
       =\left\|\sum_m(\widetilde Y_\nu)_{mm}p_m u_m\right\|
       \le 2\sqrt2\cdot1.01 y_* .
\]
For the last inequality, at most two entries occur. Use Cauchy–Schwarz and \(\sum_m\|p_m u_m\|^2\le4\).
The cost per term is thus bounded by \(9\cdot1.01^2 t^2 y_*^2/.63\).

Summing the two bounds gives (48). Also
\[
                  \|(V G F_{\rm fast})_0\|\le1500 a\alpha t^2 .       \tag{49}
\]
Indeed \(V u\) has \(H^2\) norm at most \(40a\|u\|\) on \(U\), using the Fourier weight \(1+|p|^2\) and the product rule with (3),(36). In \((1-\Delta)(Vu)\) the undifferentiated \(V\) costs at most \(25a\), the first derivatives \(12a\) and the Laplacian \(3a\), since \(\|\partial_j V\|_\infty,\|\partial_j^2 V\|_\infty\le a\). Only its part at \(|p|>1/(2t)\) pairs with \(G F_{\rm fast}u'\). This costs an extra factor \(4t^2\).

### 8.3 Comparison and exclusion

Put \(F=V+M_0+F_{\rm fast}\), so \(C^2-\mathcal E=T+F\). We keep one additional term in (35). By the geometric series on \(L^2\) with \(\|G\|\le1,\ \|F\|\le10\alpha\),
\[
 S(C^2-\mathcal E)=(T+F-FGF+FGFGF)_0+E,\qquad
                     \|E\|\le2(10\alpha)^4 .
\]
The pure fast cubic term vanishes,
\[
                  (F_{\rm fast}G F_{\rm fast}G F_{\rm fast})_0=0 .
\]
In fact the sum of coordinates of any of the 14 integer shifts \(\nu\) is odd, so the sum of any three shifts has length at least 1. Even with the support enlargement by the three envelopes in (45), the net frequency change is at least \((1-3\sqrt3/12)/t>4\). Each \(G\) is a Fourier multiplier. By replacing the three factors one at a time, the remaining cubic terms together have norm at most
\(3(10\alpha)^2(400\sqrt{qB}+2\alpha^2)\).
In the quadratic term any occurrence of the constant scalar part of \(M_0\) gives zero because \(GU=UG=0\). Its other part has norm at most \(100a^2\), so removing \(M_0\) there costs at most \(2100\alpha a^2\).

Set \(S_*=B_1^*S(P_*)B_1\). Combining these estimates with (38),(44),(48),(49) gives
\[
 \begin{split}
 \left\| S(C^2-\mathcal E) - S_*+\alpha^2 t^2 (T\ell)_0\right\|
 \le\ &10^8 a^3+2100\alpha a^2+\alpha^2(10^6 t^3+100 t^2 y_*^2)\\
      &{}+3000a\alpha t^2+300\alpha^2(400\sqrt{qB}+2\alpha^2)
            +2\cdot10^4\alpha^4 .
 \end{split}
\]
To absorb the remaining constant-coefficient term set \(Q=I_U-\alpha^2t^2\ell_0/2\), which is self-adjoint, with \(\|\ell_0\|\le1\). For clarity, (37) gives
\[
 \|(D)_0\|\le(3+2\cdot20\cdot5+20^2+3\cdot3)a^2=612a^2 .
\]
Here \(A\) in the product \(A^*A\) acts on low inputs in both slots, and \(H\) on a low input has norm at most 3. Thus \(\|S_*-T_0\|\le5a+(612+25)a^2+10^8a^3\le100a\) by (38). Since \(\ell_0\) commutes with \(T_0\), the difference
\[
       Q S_* Q - S_*+\alpha^2 t^2(T\ell)_0
\]
has norm at most \(200\alpha^2 t^2 a+2\alpha^4\). Equation (32) now shows that \(S(C^2-\mathcal E)\) is within \(q/250\) of \(Q S_* Q\). Indeed the sum of all the upper bounds divided by \(q\) is \(<.0026\). By (33),(35),(38) and the geometric series, \(\|(B_1Q)^{-1}\|\le1.01\), so \(Q S_* Q\) has inverse norm at most \(26/q\). Hence \(S(C^2-\mathcal E)\) has inverse norm at most \(30/q\) since \(1/26-1/250>1/30\).


For \(|\lambda-1|\le b_*=q/1000\), replacing \(\mathcal E\) by \(\lambda\mathcal E\) in this Schur complement changes it by norm at most \(20 b_*\). In fact both perturbations of \(T\) are multipliers of norm below \(1/10\), with difference at most \(2 b_*\). In (35) before the expansion, the high inverses have norm at most 3 and their difference at most \(18 b_*\) by the resolvent identity. These bounds apply also on \(L^2\) and the displayed Lipschitz bound follows by subtraction. Thus all these Schur complements are invertible. The electric equation \(C^2 E=\lambda\mathcal E E\) has no nonzero fiber solution on the whole closed interval. If a positive magnetic fiber eigenvalue for \(\mathcal E\) occurred, the field \(E=\mathcal E^{-1} C H_{\rm mag}\) would be nonzero and solve this electric equation by the weak curl equation. This excludes both magnetic polarizations for all multipliers.


## 9. Scalar dielectric and the actual gap [proved]

### 9.1 Fiber interpretation

For a uniformly positive bounded periodic tensor \(E_c\) use the form \(\int\overline{C H}\cdot E_c^{-1} C H\) on solenoidal \(H^1\) fields. On solenoidal fields the curl and gradient have equal squared \(L^2\) norms by Fourier transformation. The form is densely defined and closed on solenoidal \(L^2\), and the same holds for its quasi-periodic cell versions with compact form embedding by Fourier tails. Each eigenfield satisfies the magnetic weak equation for all test fields, since the omitted longitudinal components pair to zero on both sides. We include all three constant fields at zero quasi-momentum, which affects only zero.

For detail on the full spectrum, split real Fourier space into frequencies \(k+2\pi m/L\), \(k\) in a reciprocal cube and \(m\in\mathbb Z^3\). This is a unitary reindexing using Lebesgue and counting measure. Solenoidality is frequencywise orthogonality to the frequency. Periodic multipliers act fiberwise, first for trigonometric polynomials and then by bounded a.e. approximation, e.g. by product Fejér kernels. Thus the forms split. The resolvent at \(-1\) acts by the fiber resolvents by solving the shifted form equations on each cell and integrating. Measurability follows, for example, from finite Fourier truncations with the transverse projections, converging by form density and orthogonal projection for the shifted form. A real point \(z\) uniformly separated from all fiber spectra belongs to the full resolvent. Indeed for the fiber operators \(M(k)\) invert \(I-(z+1)(M(k)+1)^{-1}\) with uniform bounds by the eigenbasis expansions and integrate. These inverses are measurable by polynomial approximation on their common compact spectral enclosure away from zero.

For \(k\ne0\) modulo the reciprocal lattice, the ordered eigenvalues vary continuously. Near such \(k_0\) rotate each transverse plane at \(k_0\) to the corresponding one at \(k\) by the smaller rotation. These unitaries are within \(O_{k_0,L}(|k-k_0|)\) of the identity uniformly in the Fourier indices, and the transported curls converge in norm as maps from the fixed form domain to \(L^2\). Min–max proves the assertion. Each such eigenvalue is in the full spectrum, since a continuous spectral cutoff supported near it acts nontrivially for a positive-measure set of \(k\). This last assertion follows by approximating the cutoff as a continuous function of the bounded resolvents by polynomials. In the scalar problem of §6.2 the same reasoning applies without the plane rotations, with the gradient form and the weighted inner product.

For the final scalar dielectric in the Maxwell problem the ordered positive fiber eigenvalues at \(k\ne0\) lie between the free eigenvalues divided by \(1+\delta\) and the free eigenvalues, by min–max. Those free eigenvalues are dense among positive numbers as the fibers vary. This gives positive spectrum below, and spectrum above, the exclusion near 1 used below. Also an actual gap satisfies \(\lambda_+/\lambda_-\le1+\delta\), since otherwise a free value strictly between \((1+\delta)\lambda_-\) and \(\lambda_+\) contradicts exclusion. In the scalar problem with density between \(1-\delta\) and \(1+\delta\) one uses the free interval between \((1+\delta)\lambda_-\) and \((1-\delta)\lambda_+\) instead.

### 9.2 Realization by scalar products of layers

Approximate the smooth tensor \(\mathcal E\) by its values at points of a fine box partition of the cell, periodically extended. Call the resulting tensor \(\mathcal E_c\) and use \(m_c\) sampled from \(m\) at the very same points. They satisfy the last three bounds in (47), and the uniform error away from partition boundaries can be taken below \(b_*/100\). Thus every ordered magnetic eigenvalue changes by a factor between \(1-b_*/10\) and \(1+b_*/10\) by form comparison and min–max, using the tensor lower bound \(>1/2\). No fiber of \(\mathcal E_c\) meets \([1-b_*/2,1+b_*/2]\).

Write \(d=\delta/1024,\ c_0=1+\delta/2,\ F_c=m_c+10d^2\). In each open box choose an orthonormal real eigenbasis \(e'_j\) of the constant tensor with eigenvalues \(a'_j\). With \(S\) the unit-period function equal to \(+1,-1\) on successive half intervals, use
\[
 \rho_j'=\sqrt{1-a'_j/F_c},\qquad
 \varepsilon_n(x)=c_0 F_c
      \prod_{j=1}^3\big(1+\rho_j' S(n x\cdot e'_j)\big),
        \qquad n=1,2,\ldots .                                       \tag{50}
\]
Define this on one cell, assign value 1 to box boundaries and extend periodically. By (47), \(0\le\rho_j'\le 5d\). The product including \(F_c\) and excluding \(c_0\) is between \(1-30d\) and \(1+30d\), hence \(1\le\varepsilon_n\le1+\delta\).

For all sufficiently large \(n\) the scalar magnetic fibers miss
\[
              \left[\frac{1-b_*/2}{c_0},\frac{1+b_*/2}{c_0}\right].     \tag{51}
\]
Suppose otherwise. Pass to a sequence of such eigenfields of norm one with \(n\to\infty\), quasi-momenta \(k_n\to k\) and squared frequencies \(z_n\to z\) in (51). Use periodic gauge with \(C_k=(\nabla+ik)\times\). By the form bound and solenoidality the magnetic fields \(H_n\) are bounded in \(H^1\). Passing to subsequences by Fourier tails and weak compactness gives
\[
 H_n\to H\text{ strongly in }L^2,\qquad
 D_n=C_{k_n} H_n\rightharpoonup C_kH=D,\quad
 E_n=\varepsilon_n^{-1}D_n\rightharpoonup E,\qquad
 C_{k_n}E_n=z_n H_n\to zH.
\]
The ordinary divergences of \(D_n\) and ordinary curls of \(E_n\) are bounded in \(L^2\). The limiting field \(H\) is solenoidal in gauge \(k\).

In one open box the correctors \(u_n=(1-\rho'_j S(n x\cdot e'_j))e'_j\) have zero curl. Their products \(\varepsilon_n u_n\) have zero divergence there, because the factor in direction \(j\) becomes the constant \(1-(\rho'_j)^2\). The weak limits are \(e'_j\) and \(c_0 a'_j e'_j\) locally by averaging in the rotated coordinates (integrate on whole small cubes of side \(1/n\) against continuous tests, then use density). They may be cut off smoothly inside the box away from any fixed compactly supported test, leaving the needed derivatives bounded.

For two weakly converging \(L^2\) sequences on the torus with bounded divergence of the first and bounded curl of the second, the dot products converge distributionally to the product of the limits. To check it, multiply the first by the smooth test. Its longitudinal projection is precompact by the divergence bound and Fourier tails. The transverse projection of the second is likewise precompact by the curl bound. The zero modes are finite dimensional. Use orthogonality and strong-weak pairing, with conjugation if needed for bilinear products. Applying this fact on the two sides of \(D_n\cdot u_n=(\varepsilon_n u_n)\cdot E_n\) gives \(D=c_0\mathcal E_c E\) in each box and hence almost everywhere. The weak curl equations hold on the entire cell. This yields a norm-one eigenfield of \(c_0\mathcal E_c\) at \(z\), impossible by the exclusion for \(\mathcal E_c\). The argument requires no alignment of the box eigenbases with the period lattice.

By §9.1 the interior of (51) is contained in a genuine bounded spectral gap with positive spectral endpoints. Its relative width is at least \(b_*=q/1000\), since relative width increases with the endpoint ratio. Also \(\lambda_{\rm mid}\le3\) by the gap ratio bound, so \(L\sqrt{\lambda_{\rm mid}}/(2\pi)\le L\). Writing \(X=10^{65}\delta^{-4}h\), we have \(M+1/2\le 2X\), so \(b_*=q/1000\ge 1/(2000X)\) and \(L\le 8\cdot10^{13} X\) by (2). These imply (1). \(\square\)


## 10. Verification, polarization cost and limitations

**Proved in this construction.** The scalar argument uses a potential of size \(\sqrt q\) up to logarithms. The auxiliary curl operator has both transverse eigenvalues governed by the same sum, including when one or more axial momenta vanish. The price appears in realizing the auxiliary equation. The linear electric perturbation in (36) includes anisotropy \(-2H_w\). The scalar product of layers in (50) yields eigenvalue differences of order at most \(\delta^2\) from the factor \(1-(\rho'_j)^2\). This is why we use \(\sqrt q\) of order \(\delta^2\) up to logarithms in (31). The concentration step costs a logarithm. The refinement in [FLATTEN.md](FLATTEN.md) reduces this to one iterated logarithm by balancing Fourier phases and proving that the axial spectra remain close to the arithmetic grid. Allowing the stronger scalar part \(m\) in (46) avoids a further logarithmic loss in the construction of the skew derivatives. There is a quantitative obstruction for this strategy. In [POLARIZATION.md](POLARIZATION.md) I prove that even just matching the leading reflection amplitudes of \(V\) at oblique transfers \(.4\le g\le.8\) along one axis, to the specified accuracy, forces a local tensor's distance to the scalar matrices to be at least \(10^{-5}\sqrt q\) in sup norm. The two amplitudes for the grid have ratio \(-1\) when nonzero while those for a scalar have positive ratio at every such pair of momenta. A trace estimate shows that at least \(10^{-8}q\) of Fourier power occurs in the needed range. With a quadratic allowance for anisotropy this requires \(q\le C\delta^4\). The additional proof includes a variant for returns through a bounded smooth inverse. These statements do not give a universal obstruction for other designs.

**Further result [proved, conditional on the comparison hypotheses].** In [OBSTRUCTION.md](OBSTRUCTION.md) I prove a bound independent of the arithmetic grid. For arbitrary separated profiles \(\|w_j\|_\infty\le\eta\), let \(d\) be the distance from 1 to the sum of the spectra of the three \(D_j^*D_j\). An electric perturbation of size at most \(\eta\) and distance at most \(\eta^2\) from the scalar matrices is allowed. Suppose in every fiber the two low-frequency Schur complements at 1 match to within \(d\) in norm, after any congruence of the auxiliary one by a matrix within \(\eta\) of a unitary preserving each momentum and commuting with the free operator. Then \(d\le10^{60}\eta^4\) for \(0<\eta\le10^{-150}\). This covers the comparison used here, with \(\eta=\delta\) at small contrast, and allows arbitrary dependence of the matrices on the fiber. The same supplement gives the scalar estimate \(d\le10^4\eta^2\) for sums of three Schrödinger spectra with axial potentials bounded by \(\eta\le10^{-4}\). Thus in the separated strategies the power bounds are sharp up to logarithms. These are restrictions on the separated exclusion and the specified comparison, with no general upper-bound claim for either problem.


**Refuted shortcuts and failed approaches.** An estimate based on \(\sum_j |J_j|\) in the trace formula gives no small potential for (6). In fact taking all angles zero gives \(|W(0)|=\sum_j|J_j|\ge .698Nq\), ruling out a uniform small bound for every initial point. Periodicity by recurrence alone would also leave the number of positions in the union bound uncontrolled. The exact frequency adjustment is used first. In the curl calculation, dropping all products of two small coefficients would leave errors on the scale allowed by \(a^2\), which exceeds \(q\). The skew first derivatives (39) are in general nonzero. For example \(w=(\sin x_1,\sin x_2,0)\) times a small constant gives a nonzero \(K_3\). The change (37) and the correction (41) address separate parts of this problem. With the Fourier cutoff the low-to-low leakage is exactly zero. Also the correction proportional to \(T\ell\) cannot simply be bounded by a small multiple of \(q\) in this comparison, since \(\alpha^2 t^2/q=2.5\cdot10^{-13}q^{-1/6}B^{-1/2}\) is unbounded. It is treated by congruence.

**Heuristic and open.** I have no proof that arbitrary designs incur the same polarization cost, or that the logarithm is necessary. A route using a perturbation of size \(\delta\) directly in the electric scalar coefficient would have to control the dependence of reflection on polarization and direction. The conjectured quadratic Maxwell width remains open in this work. The laminate limit in §9.2 proves existence without providing a lower bound on the smallest feature size. The additional Fourier cutoff in [TRIAD.md](TRIAD.md) concerns a different realization.

**Numerical.** From the original directory run `bash submission/scripts/run_tests.sh`. Each test has a text output in `submission/output/`. The following small experiments test ingredients, with enlarged scales and low-dimensional cases. They have no role in proving (1).

* `test_tilt.py` tests the root estimates (13)–(16), the integral identity (17), heights, period matrix, (23)–(24), and (25) under several exponential tilts. Direct three-variable quadrature reproduced the row covariance sums obtained by differentiation to within \(5\cdot10^{-12}\).
* `test_scales.py` checks period adjustment for (6) and (23), the two- and three-axis exclusions, earlier scales for §§5–6, the Fourier filter in (45), and factors in the final error and inverse estimates. A two-gap example required maximum endpoint motion \(<.000534q\) and separated all sums of three allowed energies from 1 by at least \(.0503q\).
* `test_budget65.py` checks the updated scales (31)–(32), the filter and errors in §§7–8 and the four-pole window in the polarization supplement. `test_budget80.py` checks (28)–(30), earlier parameters and the exact cancellation for all 2744 triples of shifts. It also checks a small finite matrix with scalar amplitudes and sidebands.
* `test_joined.py` compares both Schur complements in §§7–8 on finite Fourier sets containing all modes reached in one step from the low set. It checks the explicit symmetric multiplication formula, three-axis dependence and all 14 frequency shifts together. At the two quasi-momenta used, one with a free mode on the target sphere, the largest combined error was below \(3.5\cdot10^{-10}\) for the amplitudes tested.
* `test_finite_grid.py` tests (7)–(12), (21)–(22), monodromy, the Riccati identities and a Fourier approximation of scalar bands. This earlier test uses longer gaps occupying 90% of a grid step before adjustment.
* `test_grid_schur.py` tests the three-axis product spectrum, the Schur expansion (35)–(38), and an earlier eight-pair variant of the shifted inverse estimate. In the sampled matrices the discrepancy after the change (37) divided by \(a^3\) was between 1.79 and 1.80.
* `test_grid_refined.py` checks (41)–(44), (48), the congruence with \(Q\), the contrast estimates of (50), and earlier parameter choices. The angular averaging and free-symbol identity errors were below \(4\cdot10^{-15}\).
* `test_grid_estimates.py`, `test_grid_budget.py`, `test_tighter.py` and parts of `test_grid_refined.py` are additional tests of the estimates for longer gaps, a different concentration argument and earlier scales. The longer-gap argument is given separately in [DETERMINANT.md](DETERMINANT.md). It is independent of the improvements by exponential tilting in this proof.
* `test_polarization.py` and `test_window.py` test the individual-orbit sum rules and the obstruction in [POLARIZATION.md](POLARIZATION.md). Scalar realization, including rotated correctors, is also tested in `test_extension.py` and `test_laminate.py`.
* `test_obstruction.py`, `test_congruence.py` and `test_rotations.py` check the more general estimates in [OBSTRUCTION.md](OBSTRUCTION.md), as described there.
* `test_abel.py` checks exact period adjustment in a product basis up to 128 gaps, and independently compares the inverse angle map, its derivatives, and the trajectory of (7). The largest endpoint movement in its tests was less than \(.00051q\).
* `test_triad.py` and `test_returns.py` check the scalar modulation on nine lines, as detailed in §8 of [TRIAD.md](TRIAD.md).
* `test_binary.py` checks the effective cell matrix, both magnetic polarizations in small Fourier matrices, the marker harmonics and the scalar averaging step of [BINARY.md](BINARY.md).
* `test_lattice.py` checks the extension to integer supercells, localization, separate choices in the copies and a linear change of lattice. See [LATTICE.md](LATTICE.md).
* `test_indices.py`, `test_defect.py` and `test_continuum_defect.py` check winding numbers, integer tuning, a perturbation producing a single isolated level, and the count of eigenvalues after splitting. See [INDEX.md](INDEX.md).
* `test_moments.py` tests the higher moments, a quadratic form estimate for their right inverse, and the shifted frequency formula. See §9 of [MOMENTS.md](MOMENTS.md).
* `test_local.py`, `test_phase.py` and `test_flat_scales.py` test the local power estimate, Fourier phase selection and spectral comparison for the refinement in [FLATTEN.md](FLATTEN.md). See §8 there.
* [MIXED.md](MIXED.md), [SELECTIVE.md](SELECTIVE.md) and [BASE.md](BASE.md) preserve earlier independent approaches and explain the other scripts. Their local labels are separate. None of those longer proofs is a premise of (1).

