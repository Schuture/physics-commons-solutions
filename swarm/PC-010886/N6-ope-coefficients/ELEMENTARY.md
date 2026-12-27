# A second verification of the four small functionals

**Computer-assisted (certified).** On the entire closed rectangle
\[
 [0.5095,0.526]\times[1.26,1.48]
\]
under N1 and the orientation \(t=\lambda_{\sigma\sigma\epsilon}>0\), the four functionals of `coarse.json` imply
\[
 0.97<t<1.19,\qquad 0.5<u_0=\lambda_{\epsilon\epsilon\epsilon}<2.4.
\]
This already improves both ends of [Physics Commons #4312, Theorem 3](https://github.com/xiaohuang-6/pc-10886-3d-ising-bootstrap-lambda-sse/blob/5da13683f99632b9cb051e06a761bdc562a4d6ac/proof.md). The input rectangle and existence of the appearing scalar can be taken from [#6652, Theorem 1](https://github.com/bochencs/pc10886-3d-ising-bootstrap-wider-window-n2/blob/05927cfa4ac309f3e62061de8c3c47c4a863c18a/PROOF.md), or checked within this submission with `python3 -B -S verify.py --part short`. The latter starts from the closed window \([1/2,1.1]\). See `NOTES.md` for the input hypotheses, definitions of the four equations, their signs, the stress tensor direction, convergence of the differentiated sums and the bounds on state energies.

**Computer-assisted (certified).** Run `python3 -B -S elementary.py`. This alternative replay imports only the Python standard library and reads only `coarse.json`. It shares no code with `verify.py`. In particular the scalar block computation below uses only the conformal two- and three-point functions. The spin-two term uses the quadratic Casimir, directly evaluated at the conserved point. An auxiliary cross-check in `test_elementary.py` uses both programs.

## Higher energies and all spins

**Proved.** Let \(a=2z-1,\ b=2\bar z-1\), \(r_*=3-2\sqrt2\) and \(R(a)=\rho((1+a)/2)/r_*\). For each state the spin polynomial in the wavefunction gives
\[
 (1-a)^h(1-b)^h\sum_{j=0}^J
 \frac{\binom{2j}{j}\binom{2J-2j}{J-j}}{4^J}
 R(a)^{(E+2j-J)/2}R(b)^{(E-2j+J)/2}.
\]
The Fourier identity and moment bound are proved in `NOTES.md`. By the logarithmic derivative there, the coefficient sequence \(p_n\) of \(R(a)^{s/2}\) satisfies
\[
 (n+1)p_{n+1}=\frac{s\sqrt2}{2}\sum_{i=0}^n
 \binom{2i}{i}4^{-i}p_{n-i}-np_n,\qquad p_0=1.
\]
Thus terms through total order seven have polynomial dependence on \(E,J,h\) of total degree at most seven. The code uses all integer triples in \(\{0,\ldots,7\}^3\) to recover **the polynomial**, in \(\mathbb Q[\sqrt2]\), by tensor Lagrange interpolation. These are interpolation identities and impose no discretization of the spectrum. Each interpolation axis has scale \(7!\), the same for every term. The resulting polynomials represent \(A,C,B,C'+F,C'-F\) with the conventions in `NOTES.md`.

**Proved.** For a degree-\(n\) test in \(p\), the controls of \(p^j\) on \([c,d]\) are
\[
 \sum_{s=0}^{\min(i,j)}
 \binom{j}{s}c^{j-s}(d-c)^s\frac{\binom{i}{s}}{\binom{n}{s}}
 \quad (0\le i\le n).
\]
Indeed, the Bernstein representation of the \(s\)-th power of the unit parameter has coefficients \(\binom{i}{s}/\binom{n}{s}\) by the binomial theorem. On \([c,\infty)\) substitute \(p=c+6v/(1-v)\) and multiply by \((1-v)^n\). The controls are \(\binom{j}{i}c^{j-i}6^i/\binom ni\) for \(i\le j\), and zero otherwise. `control` clears \(n!\) and a common denominator to the \(n\)-th power.

**Computer-assisted (certified).** `states` takes controls in \(x,h=(x+y)/2,y\), with common scale and independently varying indices. For each power in \(E,J\) it brackets \(\sqrt2\) by consecutive dyadics of denominator \(2^{420}\). All substitutions into these powers have nonnegative coefficients on the control arrays. For spins \(0\le J<18\), test the energy ray above 3 at spin zero, above 5 at spin two in the even sector and above \(J+1\) otherwise, including the endpoints. Test only even \(J\) in the even sector. For \(J\ge18\) substitute \(E=37/2+R,\ J=18+sR\) and check each coefficient of \(R^k\) by degree-\(k\) controls in \(s\in[0,1]\). This covers \(E\ge J+1/2\). Check the corresponding odd parity or both parities on the common tail. Midpoint subdivision of the Bernstein controls uses sums of adjacent entries at each step with scales restored to the same power of two. A scalar test uses nonnegativity throughout. For a matrix take lower bounds \(a,c\) on both diagonals, and the largest absolute cross coefficient \(b\). Require \(a,c\ge0,\ 4ac\ge b^2\).

**Proved.** These signs suffice for all states other than the identity and the finite portions of \(T,\epsilon,\sigma\) in the equations in question, by the energy argument in `NOTES.md`. For example the first omitted \(\sigma\) level has \(n=18\), so for \(J<18\) its energy exceeds \(J+1\) and for \(J\ge18\) it is at least \(J+1/2\). There is no finite upper spin in the test.

## Scalar blocks by projection

**Proved.** Consider an exchanged scalar of dimension \(D>1/2\), and a pair of external fields with dimension difference \(\delta\). Let \([n,j]\) denote extraction of \(r^nP_j(\eta)\), and put
\[
 A_\mp=1\mp2r\eta+r^2,\qquad
 N_{nj}=[n,j]A_-^{-D},\qquad
 f_{nj}=[n,j]A_-^{-(D+\delta)/2} A_+^{-(D-\delta)/2}.
\]
In radial quantization a translate of this scalar is the exponential of translations acting on its primary. The inner product of two such translates, with one radially reflected, is \((1-2rs\eta+r^2s^2)^{-D}\) by the unit two-point function. The overlap of a translate with the pair is obtained from the scalar three-point function by placing the reflected scalar at \(m/s\), with \(m\) a unit vector, and the two fields at \(\pm r n\). After removing the OPE coefficient and the leading primary powers of the distances, the answer is the generating function of \(f\) at \(rs\) with \(\eta=m\cdot n\). Choosing the opposite axis changes the sign of the odd-spin overlaps only.

At level \(n\) the derivatives of a scalar are a symmetric tensor with at most one copy of each spin \(j=n,n-2,\ldots\ge0\). This is the harmonic decomposition by removing traces. A tensor produced from a direction is proportional in each copy to the traceless axis tensor. Its angular inner product when unit normalized is \(P_j\) by the spherical harmonic addition identity (or rotational invariance and the Legendre equation with value one at alignment). Thus \(N_{nj}\) is the squared norm of the translated-state projection, \(f_{nj}\) its inner product with the pair projection. At a nonzero norm the squared pair projection is exactly \(f_{nj}^2/N_{nj}\). For two identical-pair sources of different dimensions one still uses this quotient with \(\delta=0\), since the divided overlaps then agree. This proves the formula for the radial coefficient \(B_{nj}\) in the normalization of `NOTES.md`. In the reversed ordering insert the factor \((-1)^j\) at this particular state.

**Proved.** For \(i=(n+j)/2,\ k=(n-j)/2\), the norm formula needed here is
\[
 N_{nj}=\frac{(2j+1)(D)_i(D-1/2)_k}{k!(3/2)_i}
\]
with rising factorials. The following finite polynomial check proves it through level 17, which suffices. Both sides are polynomials of degree at most \(n\) in \(D\). Check equality at \(D=1,\ldots,18\). The displayed formula also gives positivity throughout the intervals used.

**Computer-assisted (certified).** In `overlap` put \(p_n(\eta)=n![r^n]A_-^{-(D+\delta)/2}A_+^{-(D-\delta)/2}\). Logarithmic differentiation and multiplication by \(A_-A_+\) give, taking \(p_0=1\) and omitting negative indices,
\[
\begin{aligned}
 p_n={}&2\eta\delta p_{n-1}+(4\eta^2-2)(D+n-2)(n-1)p_{n-2}\\
       &-2\eta\delta(n-1)(n-2)p_{n-3}\\
       &-(2D+n-4)(n-1)(n-2)(n-3)p_{n-4}.
\end{aligned}
\]
For \(m\ge j\) and \(m-j\) even, the projection of \(\eta^m\) is \((2j+1)m!/[(m-j)!!(m+j+1)!!]\) by integrating Rodrigues' formula by parts. Otherwise it vanishes. The multiplier `C` in the script clears simultaneously these denominators and the factorials from \(p_n\). Setting \(\delta=D\) computes the norm. `audit_norm` checks the stated polynomial identity using this evaluation.

## Finite terms and their signs

**Proved.** Clear the scalar denominators for levels through \(s\) by
\[
 Q_s(D)=\prod_{i=0}^{s-1}(2D+2i)\prod_{k=0}^{\lfloor s/2\rfloor-1}(2D-1+2k).
\]
It is positive. The function `inverse_norm` uses the formula above to compute \(Q_s(D)/N_{nj}\) times the least common multiple of the odd integers through 35. Thus the resulting multiplier on all channels, apart from the displayed \(Q_s\), is this least common multiple times `C` squared. The three terms are constructed as follows.

* For \(\epsilon\), use \(s=14,\ D=y,\ \delta=0\), tested with \(A,C,B\).
* For \(\sigma\), use \(s=17,\ D=x,\ \delta=y-x\), tested with \(C'+(-1)^j F\).
* For \(T\), `tensor` uses the recurrence of `NOTES.md` at \(D=3,\ell=2,\delta=0\) with ordinary polynomials in \(\eta\) through level 14. Only the sign of the result contracted with \((x,y)\) is tested. The leading radial factor is positive and need not be restored here.

**Proved.** Every state test in these finite sums includes \(r_*^n\) and a common extra multiplier \(2^7\) to specialize the leg variable at \(x,(x+y)/2,y\). The degree of \(f_{nj}\) in \(D,\delta\) together is at most \(n\) by the recurrence for \(p_n\). The polynomial \(Q_s/N_{nj}\) has degree \(s+\lfloor s/2\rfloor-n\). Including the state energy \(D+n\) and the leg factor therefore gives total degree at most \(s+\lfloor s/2\rfloor+n+7\). For the identity the degree is at most 7, for the stress test at most 9. Tensor interpolation on \(1,\ldots,50\) in both variables thus recovers every polynomial exactly. For single-channel tests \(1,\ldots,43\) suffice. The common interpolation scale is the square of the corresponding degree factorial.

**Computer-assisted (certified).** In `lift` multiply the identity by both \(Q_{17}(x),Q_{14}(y)\), and multiply each cleared scalar term by the **other** denominator polynomial. Restore \((4r_*)^D\) to each of the scalar terms. `exps` brackets \(w=-\log(4r_*)\) by dyadics using \(z=(1-4r_*)/(1+4r_*)\) and the sum \(2\sum_{j=1,3,\ldots,39}z^j/j\), with upper error \(2z^{41}/(41(1-z^2))\). The lower polynomial for \(\exp(-wD)\) uses the upper \(w\) and order 17. The upper polynomial uses the lower \(w\) and order 16. The remainder signs follow from Taylor's theorem for \(D\ge0\). Both use the same positive scale. Bound both polynomials by control arrays at degree 66 per variable. In particular the \(\sigma\) numerator has degree at most 49 in \(x\) and \(2n+7\le41\) in \(y\) before these multiplications. The code checks that every polynomial fits the selected degree. The exponential enclosure is used separately for each coefficient by combining the two endpoint controls, which suffices by affine dependence at fixed \(x,y\). The stress test uses degree 9.

**Computer-assisted (certified).** The final tests in `isolated` are precisely the lower and upper single-correlator sign tests and the mixed convex quadratic and slope tests proved in `NOTES.md`. They operate on \(100t,100u_0\), hence the integer endpoints \(97,119,50,240\) and the factor \(10^4\) on the identity. The test log is `elementary.log`.

**Computer-assisted (certified) checks and numerical check.** `test_elementary.py` compares all 20,480 entries of the projected state polynomials for these functionals with `radial.py` and `positive.py`, including both radical components. It checks 441 finite scalar or tensor coefficients at five pairs of scalar inputs and at the conserved tensor point, and 981 rational control evaluations. The additional 31 high-precision exponential evaluations in that script are numerical checks alone.
