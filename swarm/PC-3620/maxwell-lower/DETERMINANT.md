# Alternative grid lemma for longer prescribed gaps

**Proved by hand.** This supplement gives the earlier one-dimensional argument for gaps of about \(90\%\) of the grid step. It allows wider gaps on the axes and uses a longer period and larger constants. All notation and numbers in this supplement are local, with §§2 and 4.1 repeated for clarity. This proof is independent of the exponential tilt estimates of the main notes. The mathematical sources and the status of the seed ideas are as stated in §1 of [NOTES.md](NOTES.md).

### 1.1 The grid lemma [proved in §§2–5]

Take an even \(N=2M\ge10^{100}\), and set
\[
 q=(M+1/2)^{-1},\qquad B=\log N,\qquad
 10^{32}N\le L\le 2\cdot10^{32}N.                          \tag{2}
\]
For **any** such \(L\) there is a real smooth \(L\)-periodic \(w_0\) of mean zero with
\[
 \max_{0\le r\le3}\|w_0^{(r)}\|_\infty\le 10^{17}\sqrt q\, B^{3/2},
 \qquad W=w_0'+w_0^2,\qquad
 \|W\|_\infty\le 10^{16}\sqrt{q B}.                      \tag{3}
\]
Every eigenvalue \(e\) of \(-\partial_x^2+W\) on the period with any unit quasi-periodic multiplier is nonnegative. If \(e\le3/2\) then
\[
                       \operatorname{dist}(e,q\mathbb Z)\le .051q.   \tag{4}
\]
Thus for three such eigenvalues with arbitrary multipliers
\[
                       |e_1+e_2+e_3-1|\ge q/4 .                     \tag{5}
\]
Indeed \(1/q\) is a half-integer and \(3(.051)<1/4\). Any summand above \(3/2\) makes the conclusion automatic.

## 2. Finite-gap equations and the period torus [proved]

For \(1\le j\le N\) take intervals \(J_j=[a_j,b_j]\) with
\[
 |a_j-(j-1+.05)q|\le .001q,\qquad |b_j-(j-.05)q|\le .001q.      \tag{6}
\]
They are ordered in \((0,2)\), of length between \(.89q\) and \(.91q\), with intervening distances at least \(.09q\). Initially all endpoints are at the centers of the prescribed tolerances. Sections 3–4 will allow us to choose them within those tolerances.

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


## 3. Estimates for the normalized period integrals [proved]

These estimates hold throughout (6), before imposing periodicity. We need to control the same integrals for two purposes, moving the endpoints and choosing an orbit. Write
\[
 H_i(y)=\frac{|P(y)/(y-c_i)|}{\sqrt{|\mathscr R(y)|}}
       =\frac{h_i(y)}{\sqrt{(y-a_i)(b_i-y)}},\qquad
 D_i=\int_{J_i}H_i(y)\,dy .                                      \tag{13}
\]
The smooth positive factor \(h_i\) has supremum divided by infimum at most 60. In fact the logarithmic derivative has absolute value at most
\[
 \frac1{2y}+\frac12\sum_{k\ne i}\int_{J_k}\frac{du}{(y-u)^2}
 \le\frac1{2y}+\frac1{2(y-a_i+.09q)}+\frac1{2(b_i+.09q-y)} .
\]
For each summand \(1/(y-c_k)\) is between the endpoint values and differs from their average by at most half their difference. Integrating the bound gives ratio at most
\(\sqrt{1/.049}\,(1+.91/.09)<60\).
The mean under \(H_i/D_i\) is \(c_i\) by \(L_i(P)=0\). Comparison with the normalized arcsine density gives
\[
 |e-c_i|\ge .005q\quad(e=a_i,b_i),\qquad
 \int_{J_i}|y-c_i|H_i(y)\,dy\ge D_i(b_i-a_i)/(60\pi).               \tag{14}
\]
Indeed the normalized arcsine law has mean and median at the midpoint, and its mean absolute distance there is the length divided by \(\pi\).

### 3.1 A bound for the imaginary part in the momentum variable

Define \(p\) in the upper half of the complex \(k\)-plane by
\[
 p'(k)=\frac{P(k^2)}{\prod_j\sqrt{(k^2-a_j)(k^2-b_j)}},
 \qquad p(k)=k+O(1/k)\quad(k\to\infty).
\]
Here each root as a function of \(z=k^2\) has cut \(J_j\) and is asymptotic to \(z\). The branch has value negative real on the real axis to the left of that cut. The derivative has expansion \(1+O(k^{-2})\), so the normalization determines its primitive. It extends continuously to the boundary, with integrable square-root singularities of the derivative.

Write \(I_i=[\sqrt{a_i},\sqrt{b_i}]\) and \(v(u)=\operatorname{Im}p(u+i0)\), which is even by reflection and normalization. On each positive \(I_i\), with \(y=u^2\),
\[
               dv=-\tfrac12(y-c_i)H_i(y)\,dy .
\]
This follows from the upper-side value \(+i\sqrt{(y-a_i)(b_i-y)}\) of the cut factor. The change across \(I_i\) is zero by (9) and the definition of \(P\). Elsewhere off the reflected and positive cuts the derivative is real. Hence \(v=0\) off the cuts, \(v\ge0\) throughout and
\[
 v_i:=\max_{I_i}v=v(\sqrt{c_i})=\tfrac14\int_{J_i}|y-c_i|H_i(y)\,dy.
                                                                    \tag{15}
\]
The Cauchy formula gives
\[
 p(k)=k+\frac1\pi\int_{\mathbb R}\frac{v(u)}{u-k}\,du .
\]
To see this, continue \(p-k\) into the lower half-plane by conjugate reflection. The jump is \(2iv\), the large-circle contribution vanishes, and the small endpoint arcs contribute zero by continuity. At \(x=\sqrt{c_i}\) the vanishing of \(p'(x+i0)\) gives
\[
                  \pi=\int_{\mathbb R}\frac{v(x)-v(u)}{(x-u)^2}\,du. \tag{16}
\]
Indeed take imaginary parts at \(x+i\epsilon\), subtract the Poisson integral of the constant \(v(x)\) and divide by \(\epsilon\). Near \(x\) the numerator is \(O((x-u)^2)\), so dominated convergence applies.

We prove
\[
                 v_i\le 400\ell_i,\qquad \ell_i=\sqrt{q/i}.           \tag{17}
\]
The interval \(I_i\) has length at most \(\ell_i\), improved to \(.55\ell_i\) for \(i\ge2\). Both adjacent bands have length at least \(.04\ell_i\), counting the interval from 0 on the left at \(i=1\) and the infinite final band on the right at \(i=N\). For example for \(i\ge2\) the upper bound follows by dividing \(.91q\) by \(\sqrt{b_i}+\sqrt{a_i}\ge1.7\sqrt{iq}\). For the right band with \(i<N\), divide \(.09q\) by \(\sqrt{b_i}+\sqrt{a_{i+1}}\le 2.1\sqrt{iq}\), and similarly for the left band.

If \(x\in I_i\) is its peak, write \(d_1,d_2\) for its distances from the endpoints in units of \(\ell_i\). In (16) just the two adjacent bands contribute at least
\[
 \frac{v_i}{\ell_i}\sum_{j=1}^2\frac{.04}{d_j(d_j+.04)}
 \ \ge\ \frac{v_i}{\ell_i}\frac{.08}{.5\cdot .54}
\]
by convexity. At a global maximum all contributions are nonnegative, so \(\sup v\le 11\sqrt q\).

Now take a maximizing index \(i\) for \(A_0=\max_i v_i/\ell_i\). If \(i<600\) the global bound suffices. Otherwise use (16) at this index. The two bands contribute at least \((.08/(.275\cdot .315)) A_0\), by the improved length bound. Negative contributions are possible only from the two signs of \(I_j\) for \(j<i\).

* For \(j=i-1\), each interval is at distance at least \(.04\ell_i\), so the integral of \((x-u)^{-2}\) on it is at most \(25/\ell_i\). The total loss from these intervals is at most \(26 A_0/i\), using \(\sqrt{i/(i-1)}-1\le1/(2(i-1))\).
* For \(j\le i-2\) the distance is at least \(.27(i-j)\ell_i\), since \(a_i-b_j\ge(i-j-.902)q\). The total loss here is at most
\[
 28 A_0\sum_{j\le i-2}
    \frac{\sqrt{i/j}(\sqrt{i/j}-1)}{(i-j)^2}
 \le 28 A_0\sum_{j<i}\frac1{j(i-j)}
 \le 56 A_0(1+\log i)/i .
\]

The net lower bound exceeds \(.1 A_0\) at \(600\) and increases with \(i\). Equation (16) proves (17). By summing the areas using \(400\ell_i^2\) per interval and differentiating the Cauchy formula, we obtain
\[
 \int v\le 10^5 q B,\quad
 |p'(\mathrm i\sqrt s)-1|\le 10^5 q B/s,\qquad
                  p'(\mathrm i\sqrt s)\ge1/26\qquad(s>0).             \tag{18}
\]
For the last inequality, on the real axis \(\operatorname{Re}p'\) is zero on the open cuts, and at least 1 on the bands by differentiating the Cauchy formula there. Its Poisson integral equals \(\operatorname{Re}p'\) in the upper half-plane. This follows by directly integrating \(p'-1\) against the Poisson kernel on the real line. Indeed the kernel at \(\mathrm i a\), \(a>0\), is \(\frac1{2\pi\mathrm i}((u-\mathrm i a)^{-1}-(u+\mathrm i a)^{-1})\), and the small arcs around endpoints give zero in the limit. On the positive real half-line this kernel is decreasing. In each pair consisting of a left band and its following cut at least \(1/26\) of the kernel mass lies in the band, by the length comparison \(.04/(1+.04)\). Reflecting and including the outside bands proves (18), since \(p'(\mathrm i a)\) is real by the product formula. Also \(|p'(k)-1|\le10^5q B\) on \(|k|=\sqrt{10}\), by distance to the support of \(v\) and reflection for the lower half-plane.

### 3.2 A matrix with controlled column sums

Use polynomials \(f_j(y)=P(y)/(y-c_j)\) as a basis in degrees below \(N\), by evaluation at the \(c_i\). Set
\[
 C_{ij}=L_i(f_j).
\]
Then \(C_{ii}=D_i>0\) and \(C_{ij}<0\) for \(i\ne j\). Indeed the latter integral is that of \(H_i(y)(y-c_i)/(y-c_j)\). Subtract \(1/(c_i-c_j)\) from \(1/(y-c_j)\) in this expression by \(L_i(P)=0\), obtaining a negative integral.

For every column we have
\[
 \frac{.1}{\sqrt{jq}}\le
 \sum_i C_{ij}
   =\int_0^\infty\frac{p'(i\sqrt s)}{\sqrt s(s+c_j)}\,ds
 \le D_j\le\frac{4\cdot10^5}{\sqrt{jq}} .                                 \tag{19}
\]
For the equality integrate \(f_j(z)/\sqrt{\mathscr R(z)}\) over the boundary of an upper half-disk, with \(\sqrt{\mathscr R}=\sqrt z\prod_i\sqrt{(z-a_i)(z-b_i)}\) as in §3.1. The integrand is \(O(|z|^{-3/2})\) at infinity and integrable at the branch points. Its imaginary part on the positive axis has integral \(-\sum_i C_{ij}\), while on the negative axis it gives the displayed integral. For the lower bound use (18) and \(\int_0^\infty ds/(\sqrt s(s+c_j))=\pi/\sqrt{c_j}\) with \(c_j\le jq\). The upper bound for \(D_j\) follows from (14), (15) and (17), since \(v_j\ge q D_j/1000\).

Normalize the columns by writing \(\mathcal B=C\,\operatorname{diag}(\sqrt{jq})\). Its inverse has maximum absolute column sum at most 10. In fact the off-diagonal entries of \(\mathcal B\) are negative and each diagonal exceeds their absolute column sum by at least .1. Thus \(\|\mathcal B u\|_1\ge .1\|u\|_1\) by the triangle inequality. We will use
\[
 \sqrt{jq}\int_{J_i}\frac{|f_j(y)|}{\sqrt{|\mathscr R(y)|}}\,dy
 \le 4\cdot10^5\mathcal K_{ij},\qquad
 \mathcal K_{ij}=\frac{\sqrt{j/i}}{1+|i-j|}.                          \tag{20}
\]
For \(i=j\) this follows from (19). Otherwise use \(|y-c_j|\ge.09q|i-j|\) and \(\int |y-c_i|H_i=4v_i\le1600\ell_i\) from (15),(17).

## 4. Obtaining exact periodicity [proved]

It remains to make (10) hold without losing (6). This section gives a smooth right inverse for the differential of the frequency map, uniformly in \(N\) in maximum norm.

### 4.1 Endpoint differentiation

Let \(\mathcal L=\sum_i\omega_i L_i\). For a polynomial of degree below \(N\) it extracts the coefficient of \(y^{N-1}\), by (9). For any endpoint \(e\) and any fixed such polynomial \(f\) we claim
\[
         \sum_i \frac{\partial\omega_i}{\partial e}L_i(f)
             =\frac{P(e)}{2\mathscr R'(e)} f(e).                      \tag{21}
\]
Represent each \(L_i\) by a fixed constant times a positively oriented small contour integral of \(f(y)/\sqrt{\mathscr R(y)}\) around its cut \(J_i\), using the branch in (19) on the complement of the cuts and the negative axis. This representation follows by the opposite values on the two sides of the cut and holds with moving endpoints in a small neighborhood. It also defines the integrals below for rational functions having poles on that cut. All entries in (9) are smooth in the endpoints. Differentiation of \(\mathcal L(f)\) gives the left side of (21) as \(-\mathcal L(f(y)/(y-e))/2\). The quotient involving \(f(y)-f(e)\) contributes zero, being polynomial of degree at most \(N-2\).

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

Use \(f_j\) from §3.2 as test polynomials at the given parameters. For an endpoint \(e\in J_i\) put
\[
 \lambda_e^*=\frac{P(e)^2}{2\mathscr R'(e)},\qquad
 |\lambda_e^*|=\frac{h_i(e)^2(e-c_i)^2}{2(b_i-a_i)}\ge 10^{-12}/i .
\]
Here \(h_i(e)\ge D_i/(60\pi)\ge 5\cdot10^{-4}/\sqrt{iq}\), and we used (14). For a desired frequency differential \(d\omega\), prescribe \(\lambda^*_{b_i} db_i=y_i,\ \lambda^*_{a_i} da_i=-y_i\). Equation (21) then requires
\[
 T_0^{\mathsf T}y=C^{\mathsf T}d\omega,\qquad
 (T_0)_{ij}=\frac1{b_i-c_j}-\frac1{a_i-c_j}.                          \tag{23}
\]
The diagonal is positive. Off-diagonal entries are negative, with absolute values equal to the integrals of \(1/(x-c_j)^2\) over \(J_i\). The diagonal is the integral over the exterior of \(J_j\). Hence the diagonal exceeds the absolute off-diagonal column sum by at least \(.05/q\), keeping just \([b_j,b_j+.05q]\) in that exterior, which is free of other intervals and lies within \(q\) of \(c_j\).

For weights \(r_i=(10^{12}+i)^{-1/2}\), the excess is still at least \(.04/q\) if the off-diagonal terms are multiplied by \(r_i/r_j\). Indeed only \(i<j\) can increase the sum, with \(r_i/r_j-1\le 10^{-6}\sqrt{j-i}\), while \(|(T_0)_{ij}|\le 125/(q(i-j)^2)\). At a maximizing index for \(|y_j|/r_j\), this proves invertibility and
\[
 \max_j |y_j|/r_j
 \le (q/.04)\max_j 2D_j\|d\omega\|_\infty/r_j
 \le 10^{14}\sqrt q\,\|d\omega\|_\infty .
\]
We used (19) to bound the absolute column sums of \(C\) by \(2D_j\). Thus
\[
 \max_e |de|\le 10^{27}\|d\omega\|_\infty                            \tag{24}
\]
by \(i r_i\sqrt q\le\sqrt{iq}<2\). The inverse just constructed varies smoothly, since the roots \(c_i\) are simple. Equations (21) and (23) verify the differential on a basis.

Starting from the central endpoints in (6), set \(\Delta\omega\) to be the difference from the current \(\omega\) to its componentwise nearest multiple of \(1/L\), in the direction of that multiple. Keep this vector fixed. Run the smooth ODE in endpoint space obtained by applying the right inverse (23) to \(\Delta\omega\) at each point, for time 1. By (24) the movement of any endpoint is at most \(10^{27}/(2L)<.001q\), so the solution stays in the interior and exists up to time 1. Its frequencies change linearly at velocity \(\Delta\omega\). This proves (10) for the prescribed period.


## 5. A small potential on the entire period [proved]

We now use the distribution (11) for the chosen endpoints. The estimates concern a single randomly chosen initial point. Values at different times need no independence.

### 5.1 Concentration of linear statistics

Let \(f\) be continuous, real or complex, on the separate intervals. Put
\[
 S=\sum_i f(\mu_i),\quad S_c=\sum_i f(c_i),\quad
 l_i=\sup_{J_i}|f(y)-f(c_i)|,\quad \tau=(\sum_i l_i^2)^{1/2},
 \quad l_*=\max_i l_i .
\]
If \(\tau=0\) the statistic is deterministic. For complex \(\lambda\) with \(|\lambda|B l_*\le10^{-9}\), we have
\[
 \mathbb E e^{\lambda(S-S_c)}
   =\exp\left(\lambda(\mathbb E S-S_c)+\mathcal D(\lambda)\right),
 \qquad |\mathcal D(\lambda)|\le 2\cdot10^{16}|\lambda|^2\tau^2.            \tag{25}
\]
To prove this, integrate the Vandermonde determinant in (11) row by row. We may replace the columns of the monomial determinant by the basis \(\sqrt{jq}f_j\) from §3.2 and include the signs in (9). The constant change in the determinant cancels in the ratio. Thus
\[
 \mathbb E e^{\lambda(S-S_c)}
  =\frac{\det(\mathcal B+\Delta)}{\det\mathcal B}=\det(I+Y),\qquad
 Y=\mathcal B^{-1}\Delta,\quad
 \Delta_{ij}=\sqrt{jq}\,L_i\!\left((e^{\lambda(f-f(c_i))}-1) f_j\right) .
\]
Here \(L_i\) denotes the same integral for continuous integrands on its interval. Let \(\Delta_1\) denote the linear part in \(\lambda\). By (20) and \(|\lambda|l_i\le1\),
\[
 |\Delta_{ij}|\le12\cdot10^5|\lambda|l_i\mathcal K_{ij},\qquad
 |(\Delta-\Delta_1)_{ij}|\le12\cdot10^5|\lambda|^2 l_i^2\mathcal K_{ij}.
\]
Since \(\mathcal K_{ij}\le1\), the column sum bound of \(10\) for \(\mathcal B^{-1}\) gives
\[
 |\operatorname{tr}(\mathcal B^{-1}(\Delta-\Delta_1))|
                      \le 12\cdot10^6|\lambda|^2\tau^2 .
\]

Each column of \(\mathcal K\) has sum at most \(6B\) and Euclidean norm at most 5. Indeed \(\sqrt{j/i}\le1+\sqrt{|i-j|/i}\), so a column is bounded by the sum of \(1/(1+|i-j|)\) and \(1/\sqrt{i(1+|i-j|)}\). Use harmonic sums and Cauchy–Schwarz, including \(\sum_i1/[i(1+|i-j|)]\le(\sum_i i^{-2}\sum_i (1+|i-j|)^{-2})^{1/2}\). In particular a nonnegative majorant for \(|Y|\), entrywise, is
\(12\cdot10^5|\lambda|\,|\mathcal B^{-1}|\operatorname{diag}(l_i)\mathcal K\)
and has maximum column sum at most \(10^8|\lambda|B l_*\le.1\). In bounding traces of its powers we may cyclically permute the factors to use instead
\[
 Z=12\cdot10^5|\lambda|\,\mathcal K|\mathcal B^{-1}|
                             \operatorname{diag}(l_i) .
\]
It has the same column sum **bound** and its Frobenius norm is at most \(10^8|\lambda|\tau\), by the Euclidean column bound. For \(m\ge2\),
\[
            |\operatorname{tr}Y^m|\le\operatorname{tr} Z^m
                        \le .1^{m-2}\|Z\|_{\rm F}^2 .
\]
Indeed every eigenvalue has modulus at most .1, and the sum of squared moduli is at most the squared Frobenius norm, by triangularizing in an orthonormal basis (successively take a unit eigenvector in each remaining diagonal block). This avoids a logarithm in the quadratic error.

Use the logarithm series for the determinant, obtained by summing the scalar series on the eigenvalues of \(Y\). The terms starting with the second trace power have total absolute value at most \(\|Z\|_{\rm F}^2\). The linear term in \(\lambda\) is \(\lambda(\mathbb E S-S_c)\) by differentiation at zero, proving (25). It follows that for every positive \(\lambda\) within this range
\[
 \Pr\{|S-\mathbb E S|>x\}\le
           4\exp(-\lambda x/2+2\cdot10^{16}\lambda^2\tau^2).               \tag{26}
\]
Use the exponential bound for real and imaginary parts of \(S\) separately at \(\pm\lambda\), with threshold \(x/2\). For each part the same \(l_i\) and \(\tau\) serve as upper bounds.

### 5.2 Choosing one orbit

Use the dyadic scales \(s=2,1,1/2,\ldots,s_0\), where the last one is chosen so that
\[
             10^{16}\sqrt q\, B^{3/2}\le s_0< 2\cdot10^{16}\sqrt q\,B^{3/2} .
\]
They number at most \(2B\). Here and below bounds using small \(\sqrt q\) follow from \(q<2e^{-B}, B\ge100\log 10\), for instance \(10^{20}\sqrt q\, B^6<10^{-14}\). Use (26) in the following two cases.

1. For \(f(y)=\log(s^2+y)\) we have \(l_*\le q/s^2,\ \tau\le 5\sqrt q/s\), by summing \(q^2/(s^2+.049 i q)^2\) using the integral from index 0 to infinity.
2. For \(f(y)=\log(1-y/z),\ |z|=10\), use the branch given by the series at \(y=0\). The derivative bound \(1/8\) gives \(l_*\le q,\ \tau\le\sqrt q\) since \(Nq<2\).

Use \(\lambda=10^{-9}s\sqrt{B/q}\) and \(x=10^{12}\sqrt{q B}/s\), with \(s=1\) in case 2. Then \(\lambda B l_*\le10^{-9}\) by the choice of \(s_0\), and \(2\cdot10^{16}\lambda^2\tau^2\le B\). Thus the failure probabilities are at most \(4e^{-499B}\). In both cases (25) also applies at argument 1. By (12),
\[
 e^{S-S_c}=F(z,x)/P(z),\qquad \mathbb E e^{S-S_c}=1,                 \tag{27}
\]
where \(z=-s^2\) for the first case and \(x\) again denotes position. Thus \(e^{\mathbb E S-S_c}=\exp(-\mathcal D(1))\). In particular this centering does not require choosing a logarithm of a determinant at a distant point.

Take \(x\) on a mesh of \([0,L]\) of step at most \(N^{-100}\) and the argument of the circle variable on a mesh of the same step, with the least number of equal steps. Include both endpoints. Invariance permits the stated probability bounds at every mesh point, with the same expectation at all times. There are fewer than \(N^{210}\) tests by (2). The union bound gives an initial point where none fail. To extend to every \(x\) and angle, (7) gives
\[
 |\phi_i'|\le 2\sqrt{2}
       \prod_{j\ne i}\!\left(1+\frac1{.09|i-j|}\right)^{1/2}
 <N^{25}.
\]
Here each factor is bounded using the nearer endpoint for the denominator and the geometric mean for the numerator. Thus \(|\mu_i'|\le q N^{25}\), \(|\partial_x S|\le N^{28}\) since \(|f'|\le 1/(.049q)\), and the angular derivatives of \(S,\mathbb E S\) are bounded by \(2N\) on the circle. The mesh errors are at most \(N^{-70}\). Equations (25)–(27), with \(|e^u-1|\le 2|u|\) for \(|u|\le1/2\), give
\[
 \left|\frac{F(-s^2,x)}{P(-s^2)}-1\right|\le
       10^{13}\sqrt{q B}/s,\qquad
 \sup_{|z|=10}\left|\frac{F(z,x)}{P(z)}-1\right|\le 10^{13}\sqrt{q B}.
                                                                      \tag{28}
\]
For instance the dyadic logarithmic remainder is at most \(5\cdot10^{17}q/s^2\), much smaller than the deviation threshold by the choice of \(s_0\).


### 5.3 Bounds for the trace potential and the first-order factor

Put \(\eta=10^{14}\sqrt{qB}\) and
\[
 T(z,x)=\frac{F(z,x)}{\prod_i\sqrt{(z-a_i)(z-b_i)}},\quad
 \rho_s(x)=\frac{\sqrt{-\mathscr R(-s^2)}}{|F(-s^2,x)|}.
\]
From (18) and (28),
\[
 \sup_{|z|=10}|T-1|\le\eta,\qquad
 |\rho_s-s|\le\eta,\qquad
 \operatorname{osc}_x\log |F(-s^2,x)|\le \eta/s .                    \tag{29}
\]
Indeed \(T=(F/P)p'(\sqrt z)\), \(\rho_s=s/T(-s^2,x)\), and \(T(-s^2,x)>0\). The estimates are valid at every chosen scale, with \(\eta/s_0\le .01/B\).

At infinity \(T=1+W/(2z)+O(z^{-2})\), so \(\|W\|_\infty\le20\eta\) by coefficient extraction on the circle. To estimate derivatives on that circle put \(\psi=\sqrt{T}\), with the branch near 1. Equation (8) gives
\[
                      \psi''=(W-z+z/T^2)\psi.
\]
Thus \(|\psi-1|\le2\eta,\ |\psi''|\le200\eta\), and \(|\psi'|\le200\eta\) by Taylor's formula over a unit interval. Differentiating \(T=\psi^2\) twice and extracting the same coefficient gives \(\|W'\|_\infty,\|W''\|_\infty\le10^5\eta\).

Write \(w_s=F_x(-s^2,x)/(2F(-s^2,x))\), consistently with \(w_0\) from §2.2. For the positive scales
\[
                    w_s'=W+s^2-\rho_s^2-w_s^2 .                      \tag{30}
\]
At \(s=2\), \(\sqrt{|F(-4,x)/F(-4,0)|}\) differs from 1 by at most \(2\eta\). Its second derivative is bounded by \(100\eta\) by (30), so \(\|w_2\|_\infty\le200\eta\) by the same unit-interval argument. For adjacent scales let \(u=w_s-w_{2s}\). A primitive of \(u\) has oscillation at most \(\eta/s\), while
\[
                  |u'+(w_s+w_{2s})u|\le8s\eta .
\]
The positive integrating factor \(\sqrt{|F(-s^2,x)F(-4s^2,x)|}\) has maximum divided by minimum at most 2 by (29). In an interval of length \(1/s\) starting at any \(x\), the mean value theorem for the primitive gives some point with \(|u|\le\eta\). Integrate back with this factor to get \(\|u\|_\infty\le20\eta\). Periodicity permits any such interval. Summation yields \(\|w_{s_0}\|_\infty\le 50 B\eta\).

Finally \(w_s\pm\rho_s\) solve \(m'=W+s^2-m^2\) since \(\rho_s'=-2w_s\rho_s\). Each difference \(m-w_0\) has derivative \(s^2>0\) at every zero. A periodic differentiable function cannot have only strictly upward crossings and have any zeros, by continuity and isolation of such crossings. The means of both \(w_s\) and \(w_0\) are zero, so
\[
                         w_s-\rho_s<w_0<w_s+\rho_s .
\]
Taking \(s=s_0\) gives \(\|w_0\|_\infty\le3\cdot10^{16}\sqrt q\,B^{3/2}\). Differentiating \(w_0'=W-w_0^2\) through two more derivatives gives (3), using the bounds just proved and \(10^5\eta\le(10^{17}/2)\sqrt q\,B^{3/2}\) for \(B\ge100\log10\). This completes the grid lemma. \(\square\)



**Numerical.** The relevant checks are `test_finite_grid.py`, `test_grid_estimates.py`, `test_grid_refined.py`, `test_grid_budget.py` and `test_tighter.py` under `scripts/`. The associated text outputs are under `output/`. These cover the derivative formula and the periodic two-gap example, the concentration calculation, the peak identity, the imaginary-axis estimate and the integral matrices with both normalizations. Some scripts also check the more conservative parameter choices used before the constants above were obtained.
