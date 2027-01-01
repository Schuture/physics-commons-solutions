# A uniform sharp cost inside the intermediate phases

**Theorem 9. Proved.** The large-noise evaluations in [SHARP](SHARP.md) and [SKY](SKY.md) extend exponentially far down in the noise level. In both results the constants below can depend on the fixed $0<\gamma<1$. Write $L=m\log(m/\Delta)$, $S=(\Delta/2)^m/m!$. Then
$$
 \boxed{\begin{aligned}
 T_m(z)^2 &\asymp_\gamma z/(m S^2)
            &&\text{for } z\ge e^{-\gamma L},\\
 n_Q^{\rm sky} &\asymp_\gamma \epsilon b_m/S^2
            &&\text{for } q=\epsilon m^2 b_m\ge e^{-\gamma L}
                  \text{ under (Y1)}.
 \end{aligned}}                                                   \tag{U1}
$$
For example the first line gives the sharp count scale for the three models of Theorem 5 at **any fixed normalized exponent strictly between 1 and 2**. A shrinking neighborhood of the clean boundary for the first line is evaluated separately in [CUTOFF](CUTOFF.md). The construction below also implies an exponential count gap for a common Laplace sky or Laplace motion, even though the two leading log exponents are both 2.

The issue is that polynomial suppression of the signal variance is insufficient when $z$ or $q$ is exponentially small. Projecting out low pupil modes helps, but even a small residual response at lower order can be fatal to the bias. We give a finite identity that repairs *all* relevant polynomial responses while keeping the projection.

## 1. Exact recovery of a coefficient in the difference variable

Use $x=(s-t)/2$ and regard a polynomial $Q(x)$ as a pupil kernel with normalized measures, as in [SHARP_TOOLS](SHARP_TOOLS.md) §5. We need real Hermitian duals to the positive indices
$$
 B_n(x)=i_{\rm imag}^n(C_n(x)-C_n(0)).
$$
They are denoted $b_n$ in that section. For every $1\le r\le D$ there is a Hermitian operator $\Lambda_{r,D}$ such that
$$
 \begin{split}
 &\operatorname{tr}\Lambda_{r,D} B_n=\delta_{rn}\quad(1\le n\le D),\\
 &\|\Lambda_{r,D}\|_{\rm HS}\le C(D+1)^5,\qquad
 \Lambda_{r,D}\text{ uses only pupil degrees }\lfloor r/2\rfloor
                        \text{ through }\lceil D/2\rceil .
 \end{split}                                                       \tag{U2}
$$
Its parity under pupil reflection is $r$. The polynomial dependence on $D$ and the lower support limit are important.

### Proof of (U2)

Write $P_j$ for ordinary Legendre polynomials, $|j\rangle=(-i_{\rm imag})^j L_j$ for phased normalized pupil modes. For real $z$ put
$$
 i_{\rm imag}^j g_j(z)=\int P_j(t)e^{i_{\rm imag}zt}d\lambda(t),\qquad
 u_j(z)=\langle j,e_z\rangle=\sqrt{2j+1}g_j(z).
$$
The functions $g_j$ are real, of Taylor order at least $j$. The elementary spherical addition identity gives
$$
 \operatorname{sinc}(2zx)=\sum_{j\ge0} P_j(1-2x^2)u_j(z)^2 .
$$
Indeed average $\exp(i_{\rm imag} z (a-b)\cdot n)$ over the unit sphere in three dimensions, where $a,b$ are unit vectors with $a\cdot b=1-2x^2$. Projections of uniform $n$ onto any axis are uniform on $[-1,1]$ by the area element. The conditional expectation of $P_j(a\cdot n)$ given $b\cdot n=t$ is $P_j(a\cdot b)P_j(t)$. It is a polynomial of degree at most $j$ by averaging the two transverse coordinates on a circle, where odd powers vanish. It is orthogonal to every lower power of $t$ by conditioning in reverse, and has the displayed value at $t=1$ by continuity. Expanding both plane waves proves the identity. All these identities may be used coefficientwise in $z$, since through each order only finitely many terms enter, as follows also by expanding the two exponentials first.

Set $c_j(x)=(xP_j(1-2x^2))'$. Differentiating $x\operatorname{sinc}(2zx)$ gives
$$
 \cos(2zx)=\sum_{j\ge0}c_j(x)u_j(z)^2 .
$$
Next the Legendre three-term recurrence gives
$$
 (2j+1)g'_j=j g_{j-1}-(j+1)g_{j+1},
$$
omitting the first term at zero. This recurrence for $P_j$ follows by expanding $tP_j$ in orthogonal polynomials, comparing the leading term and evaluating at one. Thus differentiating the cosine identity in $z$ gives
$$
 \sin(2zx)=\sum_{j\ge0}
 \frac{j+1}{\sqrt{(2j+1)(2j+3)}}\frac{c_j(x)-c_{j+1}(x)}{x}
                           u_j(z)u_{j+1}(z).
$$
The quotients are polynomials because all $c_j(0)=1$. Denote the polynomial multipliers of the odd products by $d_j(x)$. They have degree at most $2j+1$, and $c_j$ has degree at most $2j$. By the interval derivative bound in REGISTRATION, $\|c_j\|_\infty\le C(j+1)^2$ and $\|d_j\|_\infty\le C(j+1)^4$, using the derivative of the numerator for division by $x$. Here $|P_j|\le1$ by the nonnegative cosine expansion used there.

The kernel of $|e_z\rangle\langle e_z|$ is $e^{2i_{\rm imag}zx}$. Put $A_j=|j\rangle\langle j|$, $B'_j=(|j\rangle\langle j+1|+|j+1\rangle\langle j|)/2$. The traces against this kernel are $u_j(z)^2$ and $u_j(z)u_{j+1}(z)$ respectively. By extracting Taylor terms in $z$, for every polynomial of degree at most $D$ we have the identity
$$
 Q(x)=\sum_{2j\le D} c_j(x)\operatorname{tr} A_j Q
       +i_{\rm imag}\sum_{2j+1\le D} d_j(x)\operatorname{tr} B'_j Q .
$$
Apply $i_{\rm imag}^{-r}[C_r]$ to the right side, where $[C_r]$ takes the coefficient in the orthonormal arcsine basis. The resulting real combination of $A_j,B'_j$ is $\Lambda_{r,D}$. Parity selects only one of the sums, and only indices with $2j\ge r$ or $2j+1\ge r$ respectively. The coefficient bounds and summation give (U2), including its support and parity.

## 2. Oscillatory observables without low modes

Fix $\gamma<\alpha<1$ and $h_j=\lfloor \alpha j/2\rfloor$. There are Hermitian observables $M_j$ of parity $j$, $j\ge1$, with
$$
 \begin{split}
 &M_j=P_{\ge h_j}M_j P_{\ge h_j},\qquad
  \|M_j\|_{\rm HS}\le C_\alpha,\quad
  \|M_j\|_{\rm op}\le C_\alpha j^{-1/2},\\
 &\operatorname{tr} M_j B_n=0\ (1\le n<j),\quad
  \operatorname{tr} M_j B_j=1,\qquad
  |\operatorname{tr}M_j B_n|\le C_\alpha\quad(n>j).
 \end{split}                                                       \tag{U3}
$$
Here $P_{\ge h}$ projects onto pupil Legendre degrees at least $h$. The constants do not depend on $\Delta$.

Start with the oscillatory kernel (S5.6) in SHARP §5 with $P=160$ and a real even smooth bump of integral one supported in $(-\kappa,\kappa)$ for sufficiently small $\kappa<1/4$. Normalize it to give the diagonal pairing in (U3) by a scalar of bounded modulus. Indeed the integral in $v=(s+t)/2$ and the cosine multiplication there give zero at each positive lower frequency and a nonzero fixed highest-weight coefficient at $j$, with a possible sign depending on parity. The subtracted constant in $B_n$ does not contribute, since $j>0$. Write $K_j$ for that kernel. Its two norm bounds follow from (S5.7). We claim
$$
 \|K_j-P_{\ge h_j}K_j P_{\ge h_j}\|_{\rm HS}\le C_\alpha j^{-27}.  \tag{U4}
$$

To prove this it suffices by Hermiticity to bound the projection of each column onto degrees $i<h_j$. Write $t=\cos\theta$ at fixed $s$, $H=1-x^2$. On the bump support $|v|\le\kappa H$, so
$$
 \sin^2\theta=1-(v-x)^2\ge(1-2\kappa-\kappa^2)H .
$$
Consequently $\Phi=\arccos x$ satisfies $|\Phi'(\theta)|\ge\sqrt{1-2\kappa-\kappa^2}/2>\alpha/2$ by fixing $\kappa$ small. Expand $L_i(\cos\theta)$ in complex exponentials, with sum of absolute coefficients at most $\sqrt{2i+1}$. Each phase in the projection integral is
$$
 \pm(j+d_w)\Phi(\theta)+k'\theta,\qquad |k'|\le i .
$$
Its derivative is bounded away from zero by $c_\alpha j$ on the support.

Here are bounds to justify 30 integrations by parts uniformly in $s$. Through any fixed order $r\ge1$, $|\Phi^{(r)}|\le C_r H^{-r}$ by the chain rule. For the reciprocal of the full phase derivative the order-$r$ derivative is at most $C_{r,\alpha}j^{-1} H^{-2r}$ for $0\le r\le30$, by differentiating the reciprocal and using the lower bound. The amplitude, apart from the exponential coefficient, is a constant times $\sin\theta\,x^8 H^{P-3/2}\varphi(v/H)$. Its derivatives of order $r$ are at most $C_{r,\alpha}H^{P-3/2-2r}$ by the product rule on the support. Repeated integration costs at most $C_\alpha j^{-30}$ after using these bounds, since the total derivative order distributed among amplitude and reciprocals is 30. The integrands extend by zero beyond the bump. Inside $(0,\pi)$ the nonvanishing derivative estimate holds on a neighborhood of that support for $H>0$, and boundary terms vanish as $H\to0$ by these same powers. At $\theta=0,\pi$ the support condition forces $H=0$ if approached. Summing the exponential coefficients and squaring and summing over the at most $j$ modes proves (U4).

Project $K_j$ as in (U4). For $n<2h_j$ its new pairing with $B_n$ is zero since a kernel polynomial of degree $n$ has no terms of degree $\ge h_j$ in both variables. Restore each pairing for $\max(1,2h_j)\le n\le j$ by adding its error with opposite sign times $\Lambda_{n,j}$. Each error is at most $C j^{-27}$ since $B_n$ has bounded Hilbert–Schmidt norm. The total correction has Hilbert–Schmidt norm at most $C_\alpha j^{-21}$ and preserves the projection support. The remaining pairings are bounded by Hilbert–Schmidt Cauchy–Schwarz. This proves (U3).

## 3. Mean inversion and noise costs

Use the positive-index matrix $B=D E D$ in SHARP_TOOLS §5, with $D_{jj}=\sqrt{S_j}$, and set $Q_{jn}=\operatorname{tr}M_j B_n$. The observables give mean map $Q B$ on the positive input coefficients after subtraction of the known mass term. All entries of $Q$ are bounded and it is upper unit triangular, with no opposite-parity entries. The diagonal conjugate $V=D^{-1}QD$ and all its finite leading sections have bounded norms and bounded inverses. In detail, its entry at $j,j+2r$ is bounded by
$$
 C_\alpha ( \Delta/2)^r \sqrt{j!/(j+2r)!}.
$$
Thus the strict upper row and column sums on the tail $j\ge J$ are $O_\alpha(1/J)$. Take $J$ fixed large, invert the tail by a Neumann series and the fixed initial block by unit triangularity, then use triangular block inversion. The part crossing a cut after index $m$ has norm $O_\alpha(1/m)$ by row and column sums, splitting rows at $m/2$ and using factorial decay for earlier rows. Just as in SHARP §5, the scaled matrix $V E$ has uniformly bounded leading inverses for large $m$, since the leading block differs from the product of leading blocks by $O_\alpha(1/m)$. Denote the unscaled leading inverse by $U$. Its entries satisfy
$$
 |U_{ij}|\le C_\alpha/\sqrt{S_i S_j}.
$$
So $K=\sum_{j\le m} U_{mj}M_j$ has parity $m$ and satisfies all constraints of (S5.1) except the compression. Its operator norm is $O_\alpha(1/(\sqrt m S))$ as in SHARP. For point inputs,
$$
 \|M_j e_{\Delta u}\|\le C_\alpha\Delta^{h_j}/h_j!,\qquad
 \sum_{j\le m}\sqrt{S_m/S_j}\,\Delta^{h_j}/h_j!
       \le \exp[-\alpha L/2+O_\alpha(m+\log(m/\Delta))].           \tag{U5}
$$
The first estimate is Taylor orthogonality. For the second use $j!/m!\le e^m m^{j-m}$ and $1/h!\le e^m m^{-h}$, then $h_j\ge\alpha j/2-1$. With $\gamma<\alpha$ the last bound is $o(e^{-\gamma L/2}/\sqrt m)$ uniformly. Thus the first upper bound of (U1) follows by the compression and repair after (S5.8). Specifically the norm error in the constraints is at most $C\Delta^{6m+1}/[(6m+1)!\sqrt m S]$ per row. Restoring them by (L5) is negligible also here since $\sqrt z\ge e^{-\gamma L/2}$. The lower bound was (S5.3).

For the sky use the full inverse on the $M_j$ without compression, interpreted by spectral measurement. The point cost uses (U5), and the vector conversion and bias proof of SKY §3 apply unchanged. For $j\ge m/2$ we claim
$$
 \int \|M_j e_x\|^2 b(x)\,dx
       \le C_\alpha\{(\Delta^{h_j}/h_j!)^2+b_m\}.                \tag{U6}
$$
On $|x|\le\Delta$ use the same Taylor bound. On $\Delta<|x|<c_\alpha m$ integrate $C_\alpha(e|x|/h_j)^{2h_j}$ against the upper envelope $C b_m(m/|x|)^p$ in (Y1). Take $c_\alpha$ small enough that $e c_\alpha m/h_j\le1/2$ throughout these indices for large $m$. This integral is at most $C_\alpha b_m$. Outside, use Plancherel and the Hilbert–Schmidt bound as in SKY §3. For $j<m/2$ the trivial bound by a constant in the integral could be too large if $\gamma>1/2$. Use instead the same proof for all $j\ge j_0(\alpha,p)$, cutting at $c_\alpha j$ and replacing the last term of (U6) by $C_\alpha b_m(m/j)^p$. This works once $2h_j>p+1$. For the finitely many remaining indices use the trivial bound and $\sqrt{S_m/S_j}\le\exp[-L/2+O_\alpha(m+\log(m/\Delta))]$. The sum of weighted root second moments in SKY §3 is thus at most
$$
 \frac{C_\alpha}{S}\{\sqrt{\epsilon b_m}+
            \exp[-\alpha L/2+O_\alpha(m+\log(m/\Delta))]\}.
$$
This proves (U1) using the lower bound of (Y2). All small orders in the proof have fixed cutoffs independent of the widths.


## 4. Identical leading exponents, different answers to the count question

**Camera versus a device-specific broad floor.** For clean 1D imaging at fixed positive width, (Y2) at $\epsilon=0$ gives $n_D\asymp_\Delta 1/(m^2 S^2)$. Against this ideal camera, at equal fixed efficiency, each optimal or worst-case count of Theorem 5 satisfies
$$
 \frac{n_D}{n_{\rm noisy}}\asymp_\Delta\frac1{m z}
                    \qquad (z\ge m^{-2}).
$$
For $z<m^{-2}$ this ratio diverges at least linearly by monotonicity of $T_m$ and (S5.2). Thus $m z\to0$ gives a diverging advantage, $m z\asymp1$ gives comparable costs, and $m z\to\infty$ gives a diverging **disadvantage**. The last case concerns an obligatory noisy arm. If the experimenter can bypass that device and use the clean camera, that option has its own cost. The common-sky comparison in SKY is necessarily different because any camera measurement is then available within the quantum class.

**Exponential tails.** In the two following 1D experiments uniformly over the stated $\Delta$ range, with fixed scales and ideal efficiency,
$$
             \log(n_D/n_Q)=\Theta(m),\qquad
             \log n_Q,\ \log n_D=2m\log(m/\Delta)+O(m).           \tag{U7}
$$
The experiments are
* a common sky, fixed positive replacement fraction at most $1/4$, with $c e^{-C|x|}\le b(x)\le C e^{-c|x|}$, and no motion, or
* no sky and fresh signal motion with density $e^{-|x|/r}/(2r)$, $0<r\le1/4$ fixed.

For both, $n_Q\ge e^{-Cm}a^{-2m}$ by THEORY or MOTION, and the camera upper bound is $e^{Cm}a^{-2m}$. To prove a positive gap at order $m$ we retain the factorial base. Each camera reference law in the proof of (Y2) dominates $c/(1+y^2)$ by a fixed positive density of shifts on a fixed interval. This follows by integrating $\sin^2(y-x)$ there, whose integral has strictly positive minimum over the period. The unblurred hard contrast of SKY §1 has weighted squared integral with weight $1+y^2$ at most $C m^2 S^2$ by Plancherel. Convolution with the Laplace law preserves that bound up to constants by the triangle inequality, since translations cost at most $C(1+|x|)$ in the weighted norm and the first absolute moment is bounded. Thus $n_D\gtrsim1/(m^2 S^2)$ by the same testing proof, without any factor depending on $\Delta$.

Use (U3) with fixed $\alpha=1/2$. In the sky experiment the rms response of each $M_j$ on the mixture is at most $C e^{-c j}$. Indeed for $|x|\le c' j$ the Taylor bound gives this with $c'$ sufficiently small. Beyond that cutoff the tail has exponentially small probability. In the motion experiment use instead the kernel
$$
             \widetilde M_j(t,s)=[1+r^2(t-s)^2]M_j(t,s).
$$
This inverts the Laplace characteristic function in the mean by direct integration. Multiplications by $t$ or $s$ lower the support degree on that side by at most one by polynomial orthogonality. The new kernel thus still uses only degrees at least $h_j-2$ on both sides, with bounded Hilbert–Schmidt norm. The same exponential estimate holds for the motion-averaged input since $|x-\Delta u|$ has Laplace tails. In both experiments the mean map after known calibration is exactly the one above. Summing $\sqrt{S_m/S_j}\, e^{-c j}$ from the full inverse gives $O(e^{-c'm})$ by splitting at $m/2$ and the geometric decrease of the scale ratios. The same bias and variance proof therefore gives $n_Q\lesssim e^{-c''m}/S^2$. These bounds prove (U7). In particular loss of the $m\log m$ advantage for Laplace jitter or sky does **not** make the photon budgets comparable.
