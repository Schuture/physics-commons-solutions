# Sharpness of the pressure comparison and a screening consequence

**Proved (written corollaries).** These results are independent checks on the strength of the two physical bounds. They are not used to obtain the logarithmic coefficient. First, the pressure estimate has at most \(O(g^3)\) slack per unit volume at every stage between the physical pressure in (L3) and (T22), and the entropy of the actual positive determinant law relative to the screened Gaussian is \(O({\cal V}g^3)\). Second, a variation of the lower bound gives a formula for the angularly averaged structure factor of the **physical** Dirichlet gas at the screening scale. The latter has an \(O(\sqrt g)\) error in an integrated norm after rescaling, with radial smoothing allowed to tend to zero. It refers to ground states without any restriction on the form of their correlations. The determinant law in the first result is an auxiliary field law and contains an absolute square.

For a stronger bound that resolves all directions and includes arbitrary spin fractions see [DIRECTIONAL.md](DIRECTIONAL.md). Its proof uses translation of the cell partition and a bound on physical pair counts to treat signed interactions.

## Q1. Pressure, phase and entropy

Use the variables and finite parameters of [L1–L4](LOWER.md). Let
\[
 p_\pm={\cal V}^{-1}\log\operatorname{Tr}B_\pm(0)^{n_t},
 \quad
 p_*=-\langle F,{\cal H}F\rangle/V-\mathcal B,\quad
 Z=\log\mathbb E_{\gamma_w}e^R,\qquad
 Z_*=2\operatorname{Tr}Gc-{\cal V}{\cal L}_4(w_h,w_h)/2 .
\]
The upper estimate in (L15) before adding the time error is \(p_-\). Then
\[
 \begin{split}
 |p_\beta-p_*|+|p_+-p_*|+|p_--p_*|&\le C g^3,\\
 |Z-Z_*|+{\rm Ent}(\nu\mid\gamma_w)&\le C{\cal V}g^3 .
 \end{split}\tag{Q1}
\]
In particular, with \(D\) the one-spin determinant of the evolution,
\[
 e^{-C{\cal V}g^3}
 \ \le\ \mathbb E_\nu\frac{D^2}{|D|^2}\ =\
 \frac{\mathbb E_{\gamma_v}D^2}{\mathbb E_{\gamma_v}|D|^2}\ \le\ 1 .
 \tag{Q2}
\]
The estimate is logarithmic in the phase average, which could be very small on this cell. The integrand needs to be defined only off the zero set.

**Proof.** From (L14), (T2), (T16)–(T18) and (T22),
\[
 p_\beta=p_++O(g^{10}),\qquad p_+\le p_-=p_*+(Z-Z_*)/{\cal V}+O(g^3)
       \le p_*+O(g^3).
\]
To obtain the other side let \(s=(p_*-p_\beta)_+\). We already know \(s\lesssim1\), since the sea as a test vector gives \(p_\beta\ge-\langle{\cal H}\rangle_F/V\) and \(|\mathcal B|\lesssim g^2 z\). For \(s>0\), keep the additional gain \(Vs\) throughout (L10)–(L11). This is legitimate in the large particle and large momentum sectors in L3 by increasing \(C_0\) there, since the additional term is \(O(V)\). The trial at the sea uses the compressed interaction on distinct particles, so its expectation is the same at the finite cutoff. The IMS argument of L3 retains a gain per physical electron in scaled units of
\[
 \frac{V}{(1+\epsilon)D_{\rm cell}^3}\frac{s}{\rho_*}
 \ \ge\ \frac{s}{2\rho_*}
\]
in the thermodynamic limit, where \(D_{\rm cell}=L-6g^{-20},\ \epsilon=g^{50}\). This follows by counting all the cells, including those whose vacuum component is nonzero. Comparing with the scaled upper estimate (U46) gives \(s\lesssim g^3\). This proves the first line and the absolute bound on \(Z-Z_*\). Both traces are positive and the ratio in (Q2) is \(\exp({\cal V}(p_+-p_-))\), which proves the phase estimate.

Now in [P1](PRESSURE.md) keep the unused part of the entropy, writing \(H={\rm Ent}(\nu\mid\gamma_w)\). That proof gives
\[
 Z+H=\mathbb E_\nu R
 \le Z_*+C{\cal V}g^3+\tfrac14\mathbb E\|\psi\|^2_{w_h^{-1}}
 \le Z_*+C{\cal V}g^3+H/2 .
\]
Use the lower estimate for \(Z\). This proves (Q1), with the full entropy including that of the soft marginal. In particular (P2) gives \(\mathbb E\|\psi\|^2_{w_h^{-1}}\le C{\cal V}g^3\).

**Proved (quantitative covariance).** For any set of \(k\) orthogonal real coordinates after whitening by \(w^{-1/2}\) on its range, let \(x_i\) be their second moments under \(\nu\), using unit coordinate vectors. Then
\[
 \sum_{i=1}^k |x_i-1|\ \le\ C({\cal V}g^3+\sqrt{k{\cal V}g^3}).
 \tag{Q3}
\]
In particular, in the real Fourier basis in an annulus \(a\sqrt g\le |q|\le b\sqrt g,\ |s|\le b\sqrt g\), \(0<a<b\) fixed, the average error in these normalized second moments is \(O_{a,b}(\sqrt g)\). Indeed there are \(\asymp_{a,b}{\cal V}g^2\) real components by lattice counting in (L1), counting a sine and cosine for each conjugate pair.

For the proof use as comparison a Gaussian with variances \(x_i\) in those coordinates, one in the rest. These numbers are strictly positive by absolute continuity. Nonnegativity of the entropy relative to this new Gaussian gives
\(\sum_i d(x_i)\le2H\), \(d(x)=x-1-\log x\), by subtracting the two Gaussian log densities. For \(x\ge1\), \(d(x)\ge(\log x)^2/2\) by the exponential series, hence \(x-1\le d(x)+\sqrt{2d(x)}\). For \(x<1\), \(d(x)\ge(1-x)^2/2\) by integrating \(1/x-1\). Thus the sum is at most \(2H+2\sqrt{kH}\) by Cauchy–Schwarz, which proves (Q3).

## Q2. Ground-state structure factor

Use scaled positions \(x_i\), scaled cube \(\Lambda\) of volume \(N/\rho_*\), and any ground state of the spin-balanced Hamiltonian in the question. The same statement holds for states whose energy excess per particle at fixed \(g\) tends to zero as \(N\to\infty\). Put
\[
 S_N(q)=\frac1N\left\langle
 \left|\sum_i e^{iq\cdot x_i}-\rho_*\int_\Lambda e^{iq\cdot x}\,dx\right|^2
 \right\rangle,\qquad
 \overline S_N(r)=\frac1{4\pi}\int_{\mathbb S^2} S_N(r\omega)\,d\omega .
\]
This uses the actual neutralizing background, with the point self term retained. Define
\[
 {\sf S}(t)=\frac{3t}{\pi}\int_0^\infty
    \frac{f(u)}{1+4f(u)/(\pi t^2)}\,du,\qquad
 f(u)=1-u\arctan(1/u).
\]
Let \(\varphi\) be any fixed smooth nonnegative function supported on \([-1,1]\) with integral one, and put \(\varphi_\delta(t)=\delta^{-1}\varphi(t/\delta)\). Extend the functions on the positive axis by zero at negative arguments. For any \(0<a<b<\infty\), as \(g=\alpha r_s\downarrow0\), I obtain
\[
 \limsup_{N\to\infty}
 \int_a^b\left|
  \left[\varphi_{g^2}*
        \frac{\overline S_N(\sqrt g\,\cdot)}{\sqrt g}\right](t)
        -{\sf S}(t)\right|dt
 \ \le\ C_{a,b,\varphi}\sqrt g .
 \tag{Q4}
\]
There is also an interval version without smoothing,
\[
 \limsup_{N\to\infty}\ \sup_{a\le c\le d\le b}
 \left|\int_c^d \left(\frac{\overline S_N(\sqrt g\,t)}{\sqrt g}
                    -{\sf S}(t)\right)dt\right|\le C_{a,b}\sqrt g .
 \tag{Q5}
\]
No convergence of the structure factor at individual wave numbers is assumed or claimed. In the proof below only the **lower** energy argument must be varied. The upper trial at the original Coulomb potential suffices.


## Q3. A uniform signed perturbation

Use radial tests \(\eta(t)\) with support in a fixed \([a_0,b_0]\subset(0,\infty)\), smooth with
\[
 |\eta|\le1,\qquad |\eta^{(j)}|\le C_j g^{-2j},\quad 1\le j\le64 .
 \tag{Q6}
\]
All constants below may depend on the interval and the \(C_j\). Write \(d\bar q=d^3q/(2\pi)^3\),
\[
 U_g(q)=\frac{4\pi g}{|q|^2}\eta(|q|/\sqrt g),\qquad
 U_g^\vee(x)=\int e^{iq\cdot x}U_g(q)\,d\bar q,
 \qquad \tau=\pm\sqrt g .
\]
In scaled energy per electron the change in a fixed state on adding the full signed quadratic of its neutral density with multiplier \(\tau U_g\) is
\[
 \frac{\tau}{2}\int U_g(q) S_N(q)\,d\bar q
  =\frac{\tau g^2}{\pi}
     \int \eta(t)\frac{\overline S_N(\sqrt g\,t)}{\sqrt g}\,dt .
 \tag{Q7}
\]
Thus the added interaction in position space includes \(\tau U_g^\vee(0)/2\) per electron besides the usual terms for distinct particles and background.

**Proved.** The perturbed Hamiltonian has a lower bound per particle in scaled units, uniformly in (Q6),
\[
 g^2 e_{\rm FS}+g^2\mathcal E_1+
   \frac{\tau g^2}{\pi}\int \eta(t){\sf S}(t)\,dt
   -O(g^3)-o_{N\to\infty}(1).
 \tag{Q8}
\]
Here \(\mathcal E_1=e_{\rm ring}+X+\mathcal I_g(P)\) as in the main notes, and \(g\) is fixed in the little-oh. We establish this claim next, including the uniformity in the last term so that the tests may depend on \(N\).

### Q3.1 Maintaining positivity for localization

Because the perturbation has both signs, modify the scale \(m=g^5\) split in L3 by averaging the retained potential,
\[
 j(x)=\frac g{|x|}\int_0^1 64t^{63}{\rm erfc}(tm|x|)\,dt.
\]
The discarded part is still positive definite, and its point-diagonal cost is at most \(Cgm\), by averaging the original estimate. The retained mass is now \(J_0=(64/62)\pi g/m^2\). For \(R=|x|>0\),
\[
 j(x)\asymp\frac gR\min(1,(mR)^{-64}),\qquad
 |U_g^\vee(x)|\lesssim\frac gR\min(1,(mR)^{-64}).
 \tag{Q9}
\]
For \(j\) restrict \(t\le\min(1,1/(mR))\) for a lower bound. The upper bound uses the finite \(63\)-rd moment of erfc when \(mR\ge1\). For the other inequality use the radial formula
\[
 U_g^\vee(x)=\frac{2g}{\pi R}\int_{a_0}^{b_0}\eta(t)
              \frac{\sin(\sqrt g\, Rt)}t\,dt.
\]
Take the absolute integral and also integrate by parts 64 times, gaining the factor \(C(g^{-2}/(\sqrt g R))^{64}\), at most \(C(mR)^{-64}\). Near the origin one can also use the uniform \(O(g^{3/2})\) bound by the integral of \(|U_g|\).

Consequently \(j+\tau U_g^\vee\) is between \(j/2\) and \(2j\) for sufficiently small \(g\). Its integral is \(J_0\), since \(U_g\) vanishes near zero. These facts allow the same deletion of intercell interactions and the same estimates with background as in L3. For the images at distances \(\ge5g^{-20}\), the uniform pointwise sum per pair from (Q9) is \(O(g^{981})\). Indeed \(g g^{20}(g^{15})^{64}=g^{981}\), and shifts of size at least two in maximum lattice norm are summable with inverse power 65. The unperiodized retained interaction on subcubes of side at most one still bounds the sum of cell number squares as in L3. Multiplying that inequality by the image cost and \(O(V/g)\) gives a loss \(O(g^{680})\) times the retained interaction, plus \(O(g^{681})N\). These are within the allowances used in L3. For fixed \(g\) the convergence of the background integral in the physical volume is uniform over the tests, by domination by \(2j\). The same geometric cell counts and kinetic errors apply.

Use the interaction \(v^\tau=v+\tau U_g\) in (L2). On the test annulus \(v\) is bounded above and below by positive constants, and \(v^\tau\asymp v\). Elsewhere \(v^\tau=v\). The difference between the averaged split and the old split for \(|q|\ge g\) is nonnegative, bounded there by \(4\pi g e^{-|q|^2/(4m^2)}/|q|^2\). Put it in \(l\) in L3. The \(0<|q|<g\) multipliers left in \(l\) are still nonnegative and bounded by \(4\pi g/|q|^2\). Hence the estimates for discarding their squares, their tangent, the new \(J_0\), and the box count in (L11)–(L13) hold with the same powers. In (L12) the averaged unperturbed split has the same exchange error by averaging, and the zero-mode Hartree term uses the new \(J_0\).

The additional **sea** term per electron from distinct particles is
\(-\tau\rho_*^{-1}\int n_p n_{p+q} U_g(q)\,d\bar p\,d\bar q\), up to negligible quadrature error. Indeed on the support (Q6), \(\|\nabla_q U_g\|_\infty\lesssim g^{-5/2}\), well within the mesh tolerance in (L12). The ratio \(2\int n_p n_{p+q}\,d\bar p/\rho_*\) is the relative intersection volume of two unit balls, \(1-3r/4+r^3/16\) at \(r=|q|\le2\), by adding two caps of height \(1-r/2\). After adding the point self term, the total sea change is
\[
 \frac{\tau}{2}\int U_g(q)\big(3r/4-r^3/16\big)\,d\bar q
   =\frac{3\tau g^2}{4\pi}\int\eta(t)t\,dt+O(g^3).
 \tag{Q10}
\]
The factor \(1/(1+\epsilon)\) in L3 can be replaced by one here with negligible error. There is no residual perturbation in the limiting background terms.

### Q3.2 Uniformity of the pressure estimates

We keep \(E,c,\mu\) exactly as in L4. In particular \(\chi\) remains unchanged. For \(w^\tau=v^\tau/(1+v^\tau\chi)\), write \(\delta w=w^\tau-w\). The support of the change is in the hard transfers for sufficiently small \(g\), since \(g^{.51}/\sqrt g\to0\). We have
\[
 \delta w=\frac{\tau U_g}{(1+v^\tau\chi)(1+v\chi)},\qquad
 \int_q\sup_s|\delta w|\lesssim g^2 .
 \tag{Q11}
\]
The latter estimate is \(O(\sqrt g)\) times the volume \(O(g^{3/2})\) of the spatial shell, using the lower bounds on both denominators in T1. The corresponding absolute bound on \(\int_q|\tau U_g|\) holds as well. We detail the use of this smallness because a fixed relative change in the interaction over a wider band could change (T12).

* L2 is unchanged, and \(v^\tau\) is even, nonnegative with the same bounds on its mass, maximum, spatial support and tail. Thus (L14)–(L16) and L4.1 hold for this law. On the shell the change of the multiplier has derivative \(O(g^{-2})\), so the quadrature bounds of T2 apply. The estimate (T16) changes only by the new sea value for \({\cal H}\), since the difference in the convolution against \(n_j\) in its proof is \(O(g^2)\) by (Q11).
* For \(|p|\le4\), the change in \(d(P)\) in (T11) is at most \(C_zg^2\) by the time \(L^1\) bound on \(G\), so its product with \(G(P)\) has supremum \(O_z(g^{1/2})\) and squared integral \(O_z(g^4)\). For the integral use (T6) and \(\int_{|p|\le4,t}|G|^2\lesssim z\), by the shell count. For \(|p|>4\), split \(\delta w=\tau U_g+(\delta w-\tau U_g)\). The first term gives an exponentially small convolution by (T3). The second is bounded on the shell by \(C\sqrt g\,r^2/(r^2+s^2)\) by (Q11) and (T8), up to the time error of L4.1. This uses bounded \(v^\tau,v,\chi\) there. Its integral in space and time frequency is \(O(g^{5/2})\), so the change here costs \(O(g^{5/2}/|p|^2)\) by (T6), with negligible mesh error. These bounds also apply at the smaller cutoff in D1. They preserve (T12) and the extra high-momentum bounds following it.
* In D1–D6 and P1–P7 the convolutions, variance estimates and groupings use the upper bounds by constant multiples of \(v\), (T12), and \(\int_q\sup_s |v^\tau-w_h^\tau|\lesssim g^{3/2}\), the last by (Q11) and T5.1. In the sums over all high frequencies in D3 and P3.1 the time-independent multiplier is now \(v^\tau\). The same high-only cancellations apply. In the use of (T10) in D5, \(v^\tau\le C v\) suffices for the positive majorant. Thus (T22) holds with the new \(w_h^\tau\), with a uniform error.
* The retained crossed term in (T22) changes by \(o(g^3)\). To see this, expand the difference using \(w_h^\tau=w_h+\delta w\) and \(w_h=v-u\) with \(u\) as in (T11). The term \({\cal L}_4(v,\delta w)\) equals \(\int_Q\delta w\,V_1(Q)\) up to the negligible errors as in (T19), because the first multiplier remains independent of frequency. By (T10) it costs at most \(C_z g^2 g\sqrt g\). For \({\cal L}_4(u,\delta w)\) and \({\cal L}_4(\delta w,\delta w)\), discard the all-high part by T5.1 and use the \(Cz^4\) bound there with one spatial label bounded. The spatial masses of the frequency suprema cost at most \(C g^{3/2}g^2\). This proves (T18) with the same right side.


### Q3.3 Ring variation and conclusion

The change left to evaluate is in (T17), with a plus sign in the energy. Both the perturbed and unperturbed subtracted logarithms admit the frequency quadrature and replacement of \(N\) by \(n\) with cost \(O(g^3)\) as in T4, using \(v^\tau\asymp v\). Write \(r=\sqrt g\,t,\ s=ru\) on the shell and use
\[
 Y(t,u)=\frac{4f(u)}{\pi t^2}.
\]
Indeed, at zero temperature the bubble with the dispersion \(E\) differs from the free bubble by \(O_z(g)\) in \(L^1(du)\) by the gap estimate in T4. The latter bubble equals \(L(r,u)/\pi^2\) by Section 2 and U9.2, hence differs from \(f(u)/\pi^2\) in that norm by \(O(g)\). Replacing the outer multiplier \(v\) by \(4\pi g/r^2\) on this shell costs \(O(g/B^2)\) in supremum up to exponential error. The bubbles have uniformly bounded suprema and integrals in \(du\). In the **difference** of the subtracted logarithms, these replacements cost \(O_z(g^2|\tau|g)=o(g^3)\) per volume. In detail the derivative in the shell multiplier \(v\) of \(\log(1+v\chi)-v\chi\) is \(-v\chi^2/(1+v\chi)\), Lipschitz in the bounded nonnegative \(\chi\) and with \(v\)-derivative bounded by \(\chi^2\). Integrate in \(v\) over the interval of change before making the replacements. The measure on the shell has factor \(g^2 t^3\,dt\,du\).

It follows that the change per electron, dividing by \(\rho_*\) in scaled units, is
\[
 \begin{aligned}
 &\frac{3g^2}{4\pi}\int_0^\infty\!\int_0^\infty
 t^3\left[\log\left(1+\frac{\tau\eta(t)Y(t,u)}{1+Y(t,u)}\right)
             -\tau\eta(t)Y(t,u)\right]du\,dt+O(g^3)\\
 &\qquad =-\frac{3g^2\tau}{4\pi}
      \int_0^\infty\!\int_0^\infty t^3\eta(t)\frac{Y(t,u)^2}{1+Y(t,u)}\,du\,dt+O(g^3).
 \end{aligned}
\]
The first prefactor is \(1/(2\rho_*)\) times \(4\pi/(2\pi)^3\) times \(1/\pi\), counting both signs of frequency. The Taylor remainder costs \(C g^2\tau^2\), since \(\int f^2<\infty\). Finally \(\int_0^\infty f(u)\,du=\pi/4\) by integrating \(\int_0^1 x^2/(x^2+u^2)\,dx\) first in \(u\). Thus (Q10) provides exactly the same positive prefactor times the integral with \(Y\) in place of \(Y^2/(1+Y)\) and opposite sign. The sum gives \(Y/(1+Y)\), proving (Q8) by the reduction L3 with Q3.1 and the uniform estimates of Q3.2.

**Proved (Q4)–(Q5).** Apply the two bounds (Q8) to the same state at the original interaction, using (Q7) and the original upper bound (U46) after the thermodynamic limit. For the little-oh include the convergence of the unperturbed energy at fixed \(g\). With \(D_N(t)=\overline S_N(\sqrt g\,t)/\sqrt g-{\sf S}(t)\) this yields
\[
 \limsup_{N\to\infty}\sup_{\eta\ {\rm as\ in}\ (Q6)}
       \left|\int\eta(t)D_N(t)\,dt\right|\lesssim\sqrt g ,
 \tag{Q12}
\]
since \(g^3/(|\tau|g^2)=\sqrt g\). Take a slightly wider positive support interval in (Q6). Convolving any measurable function of modulus at most one supported in \([a,b]\) with the reflected smoothing kernel at width \(g^2\) satisfies (Q6) with constants \(\|\varphi^{(j)}\|_1\). In particular take the sign of \((\varphi_{g^2}*D_N)(t)\) on \([a,b]\). Integrating in the other order proves (Q4), since \({\sf S}\) is Lipschitz on compact positive intervals by differentiation under the integral against \(C f(u)\). For (Q5) use positivity of \(\overline S_N\). Bound the indicator of the interval above and below by smoothing the indicators of its enlargement and contraction by \(g^2\) at that same width, with the empty set allowed for the contraction. Endpoints are immaterial. Both tests satisfy (Q6), and both changes cost \(O(g^2)\) against the bounded profile \({\sf S}\). This proves (Q5).

**Numerical.** [screening.py](audit/screening.py) checks the entropy inequalities on polynomial tilts, the averaged erfc kernel and its mass, the Fourier normalization on signed point configurations, the sea intersection polynomial, the screened multiplier variation and both signs in the ring derivative. See the [output](audit/screening.out). These calculations do not estimate the physical structure factor by simulation.

