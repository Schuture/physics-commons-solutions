**Summary — proved.** We give a third proof of the spectral and operator inputs (5),(30),(55) of [NOTES.md](NOTES.md). This one uses the published planar random-cluster theorem [DST] and the lattice estimates proved in these files. [SEAM.md](SEAM.md) gives a variant replacing [DST] as well. In particular it needs no scaling-limit theorem on the height, in the plane or on a torus. Rotation symmetry of the square lattice and a bound on momentum give almost monotonicity of a function of the plane two-point spectrum. This forces a wave equation. We obtain its normalization on the circle from the winding of a spin rotation, the lower bound on the energy in each spin sector and the ability to rotate just one direction of propagation.

# From the lattice two-point spectrum to waves on a circle

## N.1. Inputs and the small-momentum bound — proved

We specify how to read this proof to avoid using any recent preprint theorem as a premise. We build on ideas of [T], [P] and [B] as credited in the earlier files. Use the following results with their appended proofs.

* Use Appendix A of [NOTES.md](NOTES.md) for the row facts of §2.1 other than the torus limit. Use Appendix C.1 and [DST] for (C2). This gives (7),(8),(11) by §§2.2–2.3 with (C2) in place of (4) in (12). Use (14),(16), the reflection argument through the middle inequality in (18), and the thermal comparison (C4),(C5). Use [BETHE.md](BETHE.md) for (E1).
* Use [CURRENTS.md](CURRENTS.md) F.1–F.4, omitting the **last paragraph of F.2** identifying the plane measure with the one in [DKLM]. Instead throughout this proof the plane measure means the oriented loop law constructed in F.2 from the critical planar random-cluster law with parameter four, giving the loops independent fair orientations. The proof of (F4) before that paragraph establishes the local comparison we need. For the stationary cylinder take height to infinity on an even torus, using (F1) to project onto the vacuum. In particular the plane measure is translation invariant and has the rotation symmetry of the square tori, by sending both periods to infinity through equal even integers.
* We use the comparison and normal extension arguments of F.6, the analyticity argument of F.7, and parts of the algebraic arguments of F.8–F.11 as specified below. The roles of (F9),(F10) will be supplied here. Neither the plane field theorem nor Appendix D.2 on convergence to its oscillator representation is used.

In particular $K_N=N(G H_N G^{-1}-E_0(N))/v$ with $v=\pi/2$, the normalized row $U_N$ and the translation have the simultaneous spectral limits on subsequences of F.3, for now with unknown multiplicities. As there, $K$ and $P$ on $\mathcal E$ denote the limiting generators of time and of spatial translations by even steps in scaled coordinates, with $|P|\le K$. The kernel of $K$ is the line of the vacuum $\Omega$. On $K$ we have the heat trace (F5). Local observables can be kept in the physical or conjugated basis with consistent unitary conjugation, and $S^z$ is the same in both. Fourier momenta $p$ on the lattice in the next three sections are angles modulo $2\pi$, represented in $[-\pi,\pi)$.

If a joint level has $U_N$ eigenvalue $\lambda$ with $d=-\log|\lambda|$ small and positive, physical excitation energy $\epsilon$, and eigenphase $p$ of $T(0)$, then uniformly
\[
 |\epsilon/v-d|\le C d^2,\qquad
 \operatorname{dist}_{2\pi}(p,p_\lambda)\le d+C d^2,\qquad
 p_\lambda=\begin{cases}0&\lambda>0,\\\pi&\lambda<0.\end{cases}             \tag{N1}
\]
Here $T(0)$ is the ordinary shift of the conjugated basis. To verify (N1) apply the proof of (E17) to $g_N$ with height $Y=(2\pi)^{-1}\log(1/d)$. The inversion error in the fixed-width side neighborhoods is $O(\exp(-c N\sqrt d))$ by (3), smaller than any fixed power of $d$ since $Nd\ge b$ by (F3). In the middle half the bound $1-|\phi(z)|\ge c\sqrt d$ in that argument excludes zeros for sufficiently small $d$. As in E.6 there is an error smaller than any fixed power of $d$ in replacing $g_N$ and its first derivatives along the real segment by the sine series with the same horizontal data and zero vertical data. Write it as
\[
 \sum_{j\ {\rm odd}\ge1}\sin(j\pi x)
                     (A_j\cosh(j\pi y)+B_j\sinh(j\pi y)).
\]
We have $A_1=d+O(d^2)$, $|B_1|\le\coth(\pi Y) A_1\le d+O(d^2)$, and the terms with $j\ge3$ cost $O(d^2)$ even in first derivatives on that segment. Indeed the boundary coefficients satisfy $|a_j^\pm|\le j a_1^\pm$ as in E.6, and $e^{-2\pi Y}=d$. Now use (2) and integrate $\partial_y g_N$ from $x=0$ to $1/2$. The latter is the change of argument of $r_N$ by Cauchy–Riemann. The main term gives $B_1$, and the ending argument is $p_\lambda$ modulo $2\pi$. This proves (N1).

## N.2. The plane two-point measure — proved

Write $\widehat p=2\sin(p/2)$ in this section, and similarly for $q$. On a ring define
\[
 Z_p=N^{-1/2}\sum_{j=1}^N e^{ipj}S_j^z,\qquad
         p\in (2\pi/N)\mathbb Z\pmod {2\pi}.
\]
Use the joint spectral measure $\mu_{N,p}(d\lambda,d\epsilon)$ of $Z_p\Omega_N$ for $U_N$ and physical excitation energy. There is no atom at the vacuum, since expectation of each spin vanishes. Also $Z_0\Omega_N=0$. The phase of the shift on this vector is $p$ up to sign, immaterial in (N1). We have
\[
 \frac1N\sum_p\int d\mu_{N,p}=\frac14,\qquad
       \int\epsilon\,d\mu_{N,p}=-\frac{e_N}{3}\widehat p^{\,2},
       \qquad e_N=E_0(N)/N .                                      \tag{N2}
\]
The first identity is Fourier orthogonality. For the second, reflection interchanges $p,-p$, so the integral equals half the vacuum expectation of $[Z_{-p},[H_N,Z_p]]$ in the physical basis. On each bond the double commutator is $-\widehat p^{\,2}/N$ times $S_j^xS_{j+1}^x+S_j^yS_{j+1}^y$. Use spin invariance.

For sufficiently small $p_0,d_0>0$, if $0<|p|<p_0$ and $d<d_0$ on this measure, (N1) requires $\lambda>0$ and
\[
              d\ge |p|-C p^2,\qquad |\epsilon/v-d|\le C d^2.       \tag{N3}
\]
If $d\ge d_0$, including $\lambda=0$, the energy is at least $v\tanh(d_0/2)$ by (7). Thus for $|p|<p_0$ the total mass is $\le C|p|$ by (N2), and the mass on $d\ge d_0$ is $\le C p^2$.

Extract any subsequential weak limit $\mu$ of
\[
                  \frac1N\sum_p\delta_p\otimes\mu_{N,p}.
\]
This is possible by the mass and first moment bounds of (N2), which give tightness even in the energy variable. On $|p|<p_0$ write the limit as $\mu_p(d\lambda,d\epsilon)dp/(2\pi)$. For detail, testing the finite-size mass bounds on continuous $p$ functions gives domination by $C|p|\,dp/(2\pi)$ there. Take the densities of the measures obtained by integration against a countable dense rational linear family of continuous functions of the other variables, compactifying $[0,\infty)$ at infinity. Off one null set the resulting functionals are positive, linear and norm bounded by $C|p|$, hence give measures by extension. First moments, using continuous truncations, are bounded by $C\widehat p^{\,2}$ almost everywhere. Thus no mass escapes to infinite energy. The closed support constraints in (N1),(7) pass to these measures, with constants as in (N3), reducing $d_0$ if necessary. The high-$d$ estimate holds directly by the energy bound, and for the low-$d$ part we have $\int_{d<d_0} d\, d\mu_p\le C p^2$.

Let $C_V(x,t)$ be the plane covariance of two vertical arrows, encoded as $\pm1/2$, with separation $(x,t)\in\mathbb Z^2$. It is determined by (F4) from the stationary cylinder. Thus
\[
                  C_V(x,t)=\int e^{ipx}\lambda^{|t|}\,d\mu .        \tag{N4}
\]
Indeed the cylinder expectation is the matrix element of $U_N^{|t|}$ between the two spin insertions on the vacuum. Fourier transformation in space gives the displayed formula, with either spatial sign by reflection. In particular $C_V$ is even in each coordinate. The unique Fourier measure of this covariance has a density $c_V(p,q)$ against $dp\,dq/(2\pi)^2$ for $|p|<p_0$. For almost every such $p$ different from zero it is
\[
             c_V(p,q)=\int\frac{1-\lambda^2}{1-2\lambda\cos q+\lambda^2}
                                                        \,d\mu_p. \tag{N5}
\]
For fixed nonzero $p$ the support stays away from both $1,-1$ by (N3). The formula follows by summing the geometric series, or representing $\lambda^{|t|}$ by the indicated nonnegative density, with point masses at angles $0,\pi$ if $|\lambda|=1$ elsewhere. Uniqueness follows from trigonometric polynomial approximation. Thus the density at these momenta does not depend on the subsequence.

A key lattice constraint holds for almost all $p,q$ in the small square,
\[
                   \widehat q^{\,2} c_V(p,q)=\widehat p^{\,2} c_V(q,p).           \tag{N6}
\]
Indeed the difference of the two vertical arrow variables at each vertex equals, up to sign, the difference of the two horizontal ones, by the local conservation law in Appendix A. Taking their covariances multiplies the respective spectral measures by $\widehat q^{\,2}$ and $\widehat p^{\,2}$. The covariance of horizontal arrows is the rotated vertical covariance, since $a=b$ on the square torus. This proves (N6) including the spatial and temporal interchange. It uses only conservation and quarter turns.

## N.3. Concentration at the wave speed — proved

For $0<p,q<p_0$ set
\[
           H(p,q)=\frac{\widehat p^{\,2}+\widehat q^{\,2}}
                         {\widehat p^{\,2}}c_V(p,q).
\]
It is symmetric almost everywhere by (N6). For almost every $p$ use (N5) to make it continuous in $q$ including at zero. Put $a(d)=2\sinh(d/2)$, and on $0<d<d_0$ set
\[
       d\nu_p=\frac{2\sinh d}{\widehat p^{\,2}}\,d\mu_p .
\]
The masses of $\nu_p$ are bounded. The geometric kernel gives
\[
 H(p,q)=\int\frac{\widehat p^{\,2}+\widehat q^{\,2}}
                       {a(d)^2+\widehat q^{\,2}}\,d\nu_p+O(p^2+q^2).             \tag{N7}
\]
Indeed for $d\ge d_0$ the integrand in (N5) is bounded, and that part of $\mu_p$ has mass at most $C p^2$.

In (N7) the ratio is increasing in $q\ge0$ near zero for $a(d)\ge\widehat p$. In the other case it is bounded by $1+C p$ by (N3), and its entire decrease is at most $C p$. Consequently $H$ is bounded and
\[
           H(p,q)\le H(p,Q)+C\delta
          \quad(0<p\le\delta,\ \ 0\le q\le Q\le\delta<p_0).       \tag{N8}
\]
This statement is for almost every $p$, and all the displayed $q,Q$ there. By symmetry the interchanged inequality holds almost everywhere as well.

There is a single essential limit $H_*$ as $p,q\downarrow0$, with no restriction on the ratio. Indeed for any $\delta$ choose $p_*,q_*<\delta$ with $H(p_*,q_*)$ within $\delta$ of the essential infimum over the positive square at $\delta$. We may take the pair regular for the symmetry and the uses of (N8) by Fubini. Then almost everywhere on $(0,p_*)\times(0,q_*)$,
\[
              H(p,q)\le H(p,q_*)+C\delta\le H(p_*,q_*)+2C\delta .
\]
This bounds the limiting essential supremum by the limiting essential infimum as $\delta$ decreases to zero. By continuity in $q$ off a single null set of $p$ (take countably many square sizes), the convergence is uniform there also for $q=p$ and $q=0$.

Taking the difference $H(p,p)-H(p,0)\to0$ in (N7) shows that for every fixed $\eta>0$, $M>1+\eta$,
\[
                   \mu_p\{(1+\eta)p\le d\le Mp\}=o(p).
\]
In fact the gain of the ratio between $0$ and $p$ is bounded below by a positive constant depending on $\eta,M$ there. Its negative part elsewhere costs $O(p)$ in the $\nu_p$ integral, and on the indicated set the density factor of $\nu_p$ is at least $c/p$. Also $\mu_p\{d>Mp\}\le C p/M$ for $p$ sufficiently small at fixed $M$, by (7) and (N2). Therefore (N3) gives, for every $\eta>0$,
\[
           \mu_p\{|\epsilon/v-|p||>\eta |p|\}=o(|p|)
                       \qquad (p\to0,\ p\ne0).                    \tag{N9}
\]
We used the same argument for negative $p$, or reflection. These are essential bounds, uniform over the possible weak limits. Indeed one may choose a single version of $H$ continuous in its second argument for almost every $p$, by uniqueness in (N5). Every other choice agrees for almost every $p$ and then for all small $q$ there, again by continuity. All other estimates used to prove (N9) are uniform. We will not need the value of $H_*$.


## N.4. A wave identity on vectors — proved

For even $m$ and a smooth, compactly supported, real test $f$ on the line, write
\[
 Q_{m,N}(f)=-\sum_j f(j/m) S_j^z,\qquad
 W_{m,N}(f)=e^{iQ_{m,N}(f)}
\]
on the larger $N$-ring in a lifted chart of mesh $1/m$, using enough sites for the test. We use units of time $m/v$ and write $Q_{m,N;t},W_{m,N;t}$ for conjugates by $e^{it(m/N)K_N}$. Write $C_t f(x)=(f(x+t)+f(x-t))/2$. We have
\[
 \begin{split}
 \limsup_{N\to\infty}\|Q_{m,N}(f)\Omega_N\|&\le C_f,\\
 \lim_{m\to\infty}\limsup_{N\to\infty}
  \|(Q_{m,N;t}(f)+Q_{m,N;-t}(f)-2Q_{m,N}(C_t f))\Omega_N\|&=0.
 \end{split}                                                       \tag{N10}
\]
The first bound is uniform in $m$. To see these facts set
\[
          f_m(p)=\sum_{j\in\mathbb Z} f(j/m)e^{-ipj}.
\]
It is bounded by $C_l m(1+m|p|)^{-l}$ for every integer $l\ge1$. Replacing $f$ by $C_t f$ replaces $f_m$ by $\cos(mpt)f_m$ up to $O_{l,t}(m^{-l})$ uniformly. For example, periodize $m\int f(x)e^{-impx}\,dx$ at step $2\pi$ in $p$. Its Fourier coefficients are the sampled values by Fourier inversion, and all terms except the nearest copy have the stated small bound by integration by parts on $[-\pi,\pi]$ in the momentum coordinate (the integration by parts is in $x$). This proves both assertions.

For fixed $m$ the vacuum squared norms are computed by the measures of N.2, since different spatial momenta are orthogonal. In a limit $\mu$ the first squared norm is $\int |f_m(p)|^2d\mu$, bounded by the small-$p$ mass bound and the total mass bound. The second is, up to $o(1)$ as $m\to\infty$,
\[
          4\int |f_m(p)|^2
                       |\cos(mt\epsilon/v)-\cos(mpt)|^2\,d\mu .
\]
The integrand at fixed $m$ is bounded continuous, and the first moment controls the tail in $\epsilon$. Restrict to $|p|\le M/m$ at cost tending uniformly to zero as $M\to\infty$, by the same bounds. There the cosine difference is at most $|t|M\eta$ except on a set whose weighted measure tends to zero by (N9). First send $m$ to infinity at fixed $M,\eta$, then $\eta$ to zero and $M$ to infinity. Uniformity in the possible measures gives (N10). This establishes the wave identity in the indicated order of limits.

We need a version with *bounded* functions of the fields for the passage to a circle. First record a comparison of two-point functions for the rotations. Let $\chi_N$ be the vacuum or a purification of the thermal state $Q_N$ of C.2 (the notation $Q_N$ without a test denotes this state), with the operators acting only on the physical copy. For any two compact smooth tests, at fixed real times $t,s$, the inner products
\[
    \langle W_{m,N;t}(f)\chi_N,W_{m,N;s}(g)\chi_N\rangle              \tag{N11}
\]
for $m\to\infty$, $N/m\to\infty$ differ by $o(1)$ from those for **any other** such size $N'$ and either state at the **same** scale $m$. This does not assert a limit as $m$ varies.

Indeed by F.5 up to its paragraph on heat moments, $\langle(m/N)K_N\rangle_{\chi_N}=O(m/N)$. This estimate just uses (C5), and $Q_N$ is invariant under physical spin rotations by the row factorization proved in F.5. Thus in (N11) moving the initial time evolution off $\chi_N$ costs $o(1)$ in norm. On the vectors $W_{m,N}(f)\chi_N$ the expectation of the generator in units $m$ is bounded by (F8), since the sum of squared changes of the angles is $O_f(1/m)$. For every nonnegative integer $l$ the inner product with the multiplier $U_N^{ml}$ between the unevolved vectors is given by the cylinder, or by the torus with $2AN+ml$ rows times the normalization ratio
\[
                 \operatorname{Tr}U_N^{2AN+ml}/\operatorname{Tr}U_N^{2AN}
                            =1+o(1)
\]
as proved in F.5. These expressions for different sizes and states differ by $o(1)$ by (F4), since the tests are bounded functions of the arrows in a patch of diameter $O_{l,f,g}(m)$. This uses only the local comparison, before any scaling limit for these functions.

On $(m/N)K_N\le R$ for fixed $R$, (7) gives $md=O_R(1)$, and (N1) gives $m(\epsilon/v-d)=o(1)$ uniformly. The vacuum itself causes no error. Hence $e^{i(s-t)m\epsilon/v}$ on this window can be approximated with arbitrarily small uniform error for all sufficiently large $m$ by a polynomial in $e^{-md}$, bounded by two on $[0,1]$. Extend the required continuous function from $[e^{-C_R},1]$ to the left by a constant and use uniform polynomial approximation. The tail outside the window costs $O(R^{-1/2})$ in vector norm by the energy bound, and $m$ is even so $e^{-md}$ is the eigenvalue of $U_N^m$. This proves (N11), including any choices of the fixed amplitudes in the tests. All statements hold with a common arbitrary spin axis by the symmetry just noted.

## N.5. Passing the linear identity to a small circle — proved

Let $m\to\infty$ now be a subsequence of circumferences matched as in F.3–F.4. We use $\alpha_t$ for conjugation by $e^{itK}$. For a real smooth periodic test let
\[
 W^a(sf)=e^{isQ^a(f)}
\]
be the group in F.4, where $a$ is a real unit vector in spin space. We use the usual selfadjoint generator of a strongly continuous unitary group. We recall the domain test that we use throughout. If $\|(e^{isQ}-1)u\|\le C |s|$ for all sufficiently small $s$, the scalar spectral measure of $Q$ on $u$ has second moment $\le C^2$ by Fatou's lemma applied to $|e^{isx}-1|^2/s^2$. Thus $u$ belongs to the domain, and the difference quotients converge there by dominated convergence.

For these generators we have
\[
 \|Q^a(f)u\|\le C\|f\|_{C^1}\|(1+K)^{1/2}u\| .                     \tag{N12}
\]
Indeed $K\ge\pi k^2$ by (E1) for each fixed magnetization and the spectral convergence in F.3–F.4. The same is true with any axis by the rotation symmetry. This bounds the generators of the global rotations. Also the limiting version of (F8) holds on vectors in the domain of $(1+K)^{1/2}$. First take finite-energy vectors, approximate them on the matched windows and use lower semicontinuity of the energy (take successive spectral truncations). Then use approximation in the energy norm and the same lower semicontinuity. In particular products of a bounded number of rotations with uniformly bounded $C^1$ angles and their inverses have bounded norms on this domain with its graph norm. The two-rotation factorization in F.4 for $\|f\|_{C^1}\le1$ expresses $W^a(sf)$ as the product of two conjugates of global rotations of angle $|s|$, with these bounds on the conjugating operators. Apply the global generator bound to their actions on $u$ and use $\|(U_1U_2-1)u\|\le\|(U_1-1)u\|+\|(U_2-1)u\|$. This proves (N12) by the domain test. The generators are real linear in $f$ there by the group law at a fixed axis, and we extend by complex linearity in test functions. We omit the axis when fixed.

Take an arc $I$ shorter than half the circle. As in F.6 use the algebra $\mathcal M$ of limits local in $I$, containing all the limiting rotations and their short time translates with support margins as in F.4. In notation such as $W_t(f)=\alpha_t(W(f))$ in this argument, $f$ is a line test supported in a short lift, periodized on the circumference-one circle. Cut evolutions give the required common local representatives by (14). The algebra may include additional bounded sequences converging strongly with adjoints as in F.6. The following states on this algebra will be used.

1. Use the normal state $\psi$ of F.6 from vacua on $N=Rm$ with the iterated limit $m\to\infty$ then integer $R\to\infty$. It has property (F11).
2. Also allow any normal state $\nu$ obtained there from $N/m\to\infty$ using either the vacua or the thermal states. We include $\psi$ in the notation $\nu$ below.

These states exist with the stated continuity by F.6 through (F11), using no field correlations. The positive extensions of limits in that proof are allowed. An estimate tending uniformly to zero for all joint sequences $m,N/m\to\infty$ holds also for the indicated iterated limits. By (N11), for pair expectations of rotations on the same axis we can compare any of these limits to those of vacuum vectors on arbitrarily large rings at each fixed $m$. More precisely, for each fixed pair the limsup and liminf bounds on real and imaginary parts obtained by first sending the larger size to infinity on the selected $m$ and then sending $m$ to infinity hold for $\nu$ as well. This holds also for each fixed finite linear combination, since one can choose the same large comparison size for all terms. No comparison of products of three or more rotations at different times is being assumed.

For a small patch with margins in $I$ define the symmetric operator
\[
  B=Q_t(f)+Q_{-t}(f)-2Q(C_tf),\qquad Q_t(f)=\alpha_t(Q(f)),          \tag{N13}
\]
on the intersection of the three domains. The time is small compared to the available spatial margin, also for the translated tests in $C_t f$. Replace each generator $Q_j$ in this definition by $\sin(uQ_j)/u$, giving $B_u\in\mathcal M$ for real $u\ne0$. We prove
\[
                          \lim_{u\to0}\nu(B_u^2)=0.               \tag{N14}
\]

For this step $A$ as a probe below always denotes a single rotation. We will keep the larger size separate from the small-ring subsequence. The comparison (N11) permits testing any fixed linear combination of pair expectations for each fixed $u\ne0$. Its error need not be uniform as $u\to0$.

We give details because an interchange of limits on second moments of the unbounded variables would be unjustified by (F4). In the Hilbert space of bounded operators with squared seminorm $\nu(X^*X)$, after taking the quotient and completion, the three vectors $\sin(uQ_j)/u$ have norm limits as $u\to0$. In fact (N10), the pair comparison and $|e^{iux}-1|\le |u x|$ give
\[
                \nu(|e^{iuQ_j}-1|^2)\le C u^2.
\]
Use the domain test with the spectral measure of $Q_j$ integrated in the normal state $\nu$, or apply dominated convergence directly to the squared differences of the sine quotients.

The limit of $B_u$ as a vector thus lies in the closed linear span of the rotations $e^{ia Q_j}$, $a\in\mathbb R$. It suffices to prove that its inner product with each such $A=e^{ia Q_j}$ vanishes. For fixed $u$ this is a linear combination of pair expectations. Compare them to those on very large vacuum rings, with the notation $A_{m,N}$ and $Q_{j,m,N}$ for the corresponding operators there (use full evolution). We claim the following tightness:
\[
 \lim_{M\to\infty}\limsup_{m\to\infty}\limsup_{N\to\infty}
      \|1_{\{|Q_{j,m,N}|>M\}} A_{m,N}\Omega_N\|=0                  \tag{N15}
\]
for any of the three operators, also when it differs from the one in $A$. The $m$ limits here use the selected subsequence. To see this, bound the projection by a fixed multiple of the average of $|e^{isQ_{j,m,N}}-1|^2$ over $|s|\le 2/M$, since the scalar average is $2-2\sin(2x/M)/(2x/M)$. For each fixed $s$ use the cut representatives in the same arc $I$ with norm errors tending to zero uniformly in $N\ge m$. Apply (C4) on the $m$-ring to $A^*|e^{isQ_j}-1|^2 A$ with these representatives divided by four. The upper bound after the two limsups is a constant times
\[
   \vartheta(A^* |e^{isQ_j}-1|^2 A)^{1/2},
 \qquad \vartheta(X)=\frac{\operatorname{Tr} e^{-2AK}X}
                               {\operatorname{Tr} e^{-2AK}} ,
\]
where in the exponential the $A$ is the fixed integer from C.2. This follows from the strong convergence and trace-norm convergence of the thermal density. The expression tends to zero as $s\to0$ by strong continuity. One may take limsups under the angle averages by the uniform constant bound. This proves (N15).

Now in $\langle A_{m,N}\Omega_N,(\sin(uQ_{j,m,N})/u-Q_{j,m,N})\Omega_N\rangle$ the part with $|Q_{j,m,N}|\le M$ costs at most $C u^2 M^3$. On the other part, by Cauchy–Schwarz the cost is at most twice the norm in (N15) times $\|Q_{j,m,N}\Omega_N\|$, bounded in the iterated limsup by (N10) and stationarity. Use (N10) for the linear combination itself. Taking first $u\to0$ at fixed $M$, then $M\to\infty$, proves the required orthogonality in the limit. More explicitly the result of the comparison for the **bounded** $B_u$ is
\[
 |\nu(A^* B_u)|\le C u^2 M^3+
       C\max_j\limsup_{m\to\infty}\limsup_{N\to\infty}
           \|1_{\{|Q_{j,m,N}|>M\}} A_{m,N}\Omega_N\| .
\]
Here (N10) absorbs the limsup of the linear residual, and only a bounded second moment on the vacuum itself was used. No transfer of a spectral projection or unbounded moment from one circumference to the other is needed. This proves (N14). The identical conclusion holds for all sufficiently small spacetime translates of the three operators inside $I$, since the large-ring states are invariant, physical times agree under the cut, and translations by even site increments approximate the continuous translations.


## N.6. Bounded local tests of the wave equation — proved

Here and below a residual is an operator testing an identity, so the target value on the vectors in question is zero. We explain how to use (N14) without asserting that the sum of generators in (N13) is selfadjoint.

Give the intersection of the three domains the norm with square $\|u\|^2+\sum_j\|Q_j u\|^2$. This is a Hilbert space by closedness, dense in $\mathcal E$ by (N12). Let $T$ be its inclusion in $\mathcal E$ and $F=TT^*$. Thus $F$ is a positive contraction, its range is dense in the intersection for the graph norm by injectivity of $T$, and $\|Q_j F\|\le1$. All unitaries of $\mathcal M'$ preserve this graph space and its norm because they commute with the three groups. Thus $F,BF\in\mathcal M$, also by intertwining with the inclusion. The same holds in the algebra of just the three groups. The bounded test we use is
\[
                            R_B=(BF)^* .                           \tag{N16}
\]
From the generator definition, $B_u F\to BF$ strongly with a uniform norm bound, so $F B_u\to R_B$ weakly. For any of the states $\nu$ of N.5, (N14) implies
\[
                            R_B P_\nu=0,                           \tag{N17}
\]
where $P_\nu$ is the support projection in $\mathcal M$. In fact $\nu(X F B_u)\to0$ for every $X\in\mathcal M$ by Cauchy–Schwarz, and $\nu(X R_B)=0$ by normality. One may also use bounded convex combinations of a tail of the weakly converging family to get simultaneous strong convergence with adjoints, by the separation argument on vector tuples of §7.1. The continuity proved in F.6 then suffices. Take $X=R_B^*$ and use the support observation after (F11). On the common domain $R_B u=F B u$, so $R_B u=0$ there implies $B u=0$ by density of the range of $F$.

The construction in (N16) is covariant under unitaries transforming the three groups. Thus (N17) applies also to sufficiently small time and spatial translates while the patch has room inside $I$. In the case of $\psi$ we have $\langle\Omega,P_\psi\Omega\rangle>0$ by (F11). Apply the final analyticity argument of F.6, now to $R_B$. Namely $R_B e^{-itK}P_\psi=0$ on a time interval about zero, hence for all $t$ by positive energy. Projection to the vacuum gives $R_B\Omega=0$. We have this for all choices of sufficiently short patch, times with margins and axis.

Let $\mathcal E_0$ be generated from $\Omega$ by the rotations and spacetime translations as in F.7. The same bounded residuals annihilate $\mathcal E_0$. More generally, if $\xi$ is killed by every such residual in one open arc for all sufficiently small patches with their small spacetime translates, let $\mathcal D$ denote the subspace generated by $\Omega,\xi$ under those same *global* operations, allowing the entire family $V^a(h)$ of F.4. Then these residuals annihilate $\mathcal D$ for all sufficiently small patches anywhere on the circle. Indeed the proof of F.7 applies word for word to the bounded operators $R_B$ up to the paragraph on extending to all lifted tests. The needed commutation with distant operators holds because (N16) belongs to the algebra of its local groups. One can first shift all the other short rotation factors in a word outside the chosen patch, commute the residual to the right, then apply the uniqueness principle of F.3 in the relative positions. We also use $\mathcal D=\mathcal E_0$. All these subspaces reduce the rotations and spacetime translations and thus their generators. We work on one such $\mathcal D$ at a time.

On vectors in $\operatorname{Dom}(1+K)^{1/2}$ of $\mathcal D$, the conclusion for (N16) gives the exact operator identity
\[
                 Q_t^a(f)+Q_{-t}^a(f)=2Q^a(C_tf)                 \tag{N18}
\]
for every smooth real periodic $f$ and all sufficiently small $|t|$. Indeed it first holds for functions in short arcs with room for these times. Partition the circle smoothly into such arcs and use linearity on the given domain. The size of the time neighborhood may depend on $\mathcal D$, and one fixed partition suffices for all $f$. We will use (N18) only on these subspaces.

## N.7. One axis and the commutator — proved

In this section use a fixed axis with the sign $W(f)=e^{iQ(f)}$ of F.4. Put
\[
                          S_n=Q(e^{2\pi i n x}).
\]
We use finite energy to mean bounded spectral support in $K$. On finite-energy vectors (N18) implies
\[
     S_n=A_n+B_n\quad(n\ne0),\qquad S_0=k ,
\]
where $A_n$ changes energy by $-2\pi n$, $B_n$ by $2\pi n$, and both change momentum by $-2\pi n$. For the energy assertion take matrix elements on energy eigenvectors. Equality of $\cos(t(E-E'))$ and $\cos(2\pi n t)$ on a neighborhood of zero forces $|E-E'|=2\pi |n|$ whenever the matrix entry is nonzero. The momentum assertion is ordinary translation of the test, valid by F.4. Also $A_n^*=A_{-n},\ B_n^*=B_{-n}$ as pairings on this domain. For each fixed $n$ the norms on energies up to $E$ are at most $C(1+|n|)\sqrt{1+E}$ by (N12), since for each prescribed energy change the outputs for distinct input energies are orthogonal.

The $S_n$ commute on this domain. For real tests the one-parameter groups commute by their lattice identities, so their generators commute as a form on common domain vectors, by taking difference quotients on the two sides of a pairing. Use complex linearity for Fourier modes, whose images of finite-energy vectors have finite energy. In particular $k$ commutes with all $A_n,B_n$. For $n,m\ne0$ with $m\ne n,-n$, all four energy changes in the commutator of $S_n,S_m$ are distinct, so each of the four brackets vanishes. For $m=-n$ we obtain that the two cross brackets vanish, and
\[
           D_n=[A_n,A_{-n}]=-[B_n,B_{-n}].
\]
For $m=n$ the needed conclusion $[A_n,B_n]=0$ follows from locality. Take a matrix element with equal energies and momentum change $-4\pi n$ in $[Q_t(f),Q(g)]$ for real tests supported on disjoint arcs at positive distance. This commutator vanishes as a form for sufficiently small $|t|$ by commutation of the groups, by (14). Only modes $n,n$ contribute to this matrix element by the preceding vanishing and the two spectral changes. Their coefficient multiplying $[A_n,B_n]$ is
$-2i\sin(2\pi nt) f_n g_n$, where $f_n=\int_0^1 f(x)e^{-2\pi inx}\,dx$. Choose both coefficients nonzero and $t$ small with nonzero sine. This proves the remaining cross commutation. The Fourier summations in this argument are justified already in form pairings on finite energies by (N12) and rapid decay of the Fourier coefficients.

Thus $D_n$ is selfadjoint on each energy space, commutes with momentum, and commutes with all $A_m,B_m$ on finite energies by its two representations. We claim there is a bounded nonnegative $\kappa$ on $\mathcal D$, commuting with $K,P$, such that
\[
                            D_n=\tfrac n2\kappa .                \tag{N19}
\]
Indeed the derivative at $t=0$ of the same commutator form on disjoint tests gives
\[
                         \sum_{n\ne0} n D_n f_n g_{-n}=0.
\]
The suppressed factor is $-4\pi i$. The series is differentiable on finite-energy pairings by rapid Fourier decrease and the preceding bounds. On two fixed finite-energy vectors the coefficients $nD_n$ have growth $O((1+|n|)^3)$ and are even in $n$. They are Fourier coefficients of a distribution supported at zero. For instance take one test to approximate a delta function at zero and the other to have support away from it. A distribution with this support is a finite sum of delta derivatives. To check, the polynomial bound gives finite distribution order by Fourier summation against smooth tests. Subtract the Taylor jet of that order near zero and multiply the remainder by a cutoff shrinking to zero. All derivatives through that order tend uniformly to zero by Taylor's formula, so only the jet matters. Hence the coefficients form an even polynomial of degree at most three vanishing at zero. This proves (N19) on finite energies with $\kappa=2D_1$ there.

For the uniform bound take any joint normalized eigenvector $u$ of $K,P$, of energy $E$. For $f(x)=\cos(2\pi n x)$, $n>E/(2\pi)$ positive, the limiting (F8) gives
\[
             \langle Q(f)u,(K-E)Q(f)u\rangle\le C n^2.
\]
In detail, use the two angles $\pm s f$, subtract the two copies of $E$ and divide by $s^2$. Since $(K-E)u=0$ one can subtract $u$ from both rotated vectors in these quadratic forms. The difference quotients converge in norm by (N12), and the form is bounded below, so lower semicontinuity gives the bound. Now $Q(f)u=(A_{-n}+B_n)u/2$ has energy $E+2\pi n$, with the two terms orthogonal by momentum. Their squared norms individually equal $\langle u,D_n u\rangle$ by the annihilation of the lowering terms on $u$. Consequently $0\le\langle u,\kappa u\rangle\le C'$ uniformly, taking $n$ sufficiently large for each $E$. This holds throughout every joint eigenspace. It proves boundedness and positivity on $\mathcal D$.

For real smooth periodic tests the groups of this axis obey
\[
 \begin{split}
 W_t(f)W(g)W_t(f)^* W(g)^*
    &=\exp\!\left(i\kappa\,(-f',S_t(-g'))/(2\pi)\right),\\
 W_t(f)W_{-t}(f)&=\exp\!\left(i\kappa\,(-f',S_{2t}(-f'))/(4\pi)\right)
                                              W(2 C_tf),           \tag{N20}
 \end{split}
\]
where now $S_t h(x)=\tfrac12\int_{x-t}^{x+t}h(y)\,dy$ is the integral operator of F.5 (not a spin mode). The pairing is over the circle. Indeed for trigonometric polynomials the commutator of $Q_t(f),Q(g)$ is
\[
            -i\kappa\sum_n n\sin(2\pi n t) f_n g_{-n}
                =-i\kappa\,(-f',S_t(-g'))/(2\pi).
\]
Also (N18) holds for these modes for every $t$ by the spectral changes just proved.

Here exponentiation is justified on finite-energy vectors directly. A fixed finite list of polynomial fields and their time translates shifts the maximum energy by at most a constant per factor, with norms bounded by $C\sqrt{1+E}$ up to energy $E$. A word of length $l$ on a given such vector therefore has norm at most $C^l\prod_{j=1}^l(1+E+Cj)^{1/2}$ times the initial norm. The exponential series and the finite products of those series converge absolutely there, and they give the unitary actions by the scalar Taylor remainder bound in spectral calculus. The commutator coefficient $\kappa$ commutes with the fields on this domain, hence with the groups. For two exponents $X,Y$ with this central commutator the power series give $e^{sX}e^{sY}=e^{s^2[X,Y]/2} e^{s(X+Y)}$ by comparing derivatives as formal series, since $e^{sX}Ye^{-sX}=Y+s[X,Y]$. The convergence just verified makes this an identity on vectors, using the series for the sum as well. This proves (N20) there, then for all smooth tests by F.4. In particular $\kappa$ commutes with all these groups.

In fact $\kappa$ commutes with **all** the rotations $V^a(h)$ and their time translates, and is the same for every axis. To see this, (N20) realizes $\kappa$ in the algebra of the fixed axis in any short arc with room for small times. Take a nonconstant real test of compact support there for both $f,g$. The scalar pairing in the first identity divided by $t$ tends to $\int (f')^2/(2\pi)>0$ as $t\to0$. Varying the amplitude or taking the norm derivative of the resulting bounded exponential realizes $\kappa$ there. These assertions are on the reducing space $\mathcal D$. Realize it in an arc away from a given localized rotation on any other axis, so that the groups commute by (14). Use the fragmentation in F.4 and commutation with $K$ to obtain the full assertion. Since global rotations conjugate the above construction for different axes, the operators $\kappa$ are identical.


## N.8. The winding and the value of the commutator — proved

First (N20) implies, for $V^a(h)$ of F.4 with possibly nonzero integral $2\pi d$,
\[
 V_t(h)V(g)V_t(h)^*V(g)^*
       =\exp\big(i\kappa (h^\circ,S_t g^\circ)/(2\pi)\big)          \tag{N21}
\]
at sufficiently small $|t|$, using a common axis. Here $h^\circ,g^\circ$ are the periodizations. For two tests in a common short lifted arc, subtract from each a smooth compensator of the same mass in its own distant short arc, the two compensator arcs also separated from one another. By (F7) the resulting operators have zero-mass tests and are of the type in (N20). The compensators commute across the two sides of the commutator by (14) for small $|t|$, and can be cancelled. The pairing is unchanged since the kernel $S_t$ has propagation distance at most $|t|$. For distant original tests the commutator is trivial by locality. Partition into sufficiently short pieces as in F.4 to prove (N21) for arbitrary tests at small times, using the centrality just proved. More explicitly, pairs within a fixed sufficiently small distance use the common-arc argument, and all farther pairs the separated one. Thus the time range can be chosen once for the circle. Crossing a period in the choice of lift changes no operator since $e^{2\pi i k d}=1$.

For $L=V(h_0)$ of periodized test $2\pi$ and zero first moment in F.4 let $L_t=\alpha_t(L)$, $Z(t)=L_t L^*$. Then
\[
               L_t L_s=e^{2\pi i\kappa(t-s)} L_s L_t
\]
when $|t-s|$ is small, by (N21). In particular $Z(t)$ commutes with $\alpha_s(Z(t))$ and its adjoint for small $|s|,|t|$, since the four central angles cancel.

We use a trace argument to show that $Z(t)$ commutes with $K$ for every sufficiently small $t$. Let $U=Z(t)$ on $\mathcal D$. Both $U$ and its adjoint map a unit energy eigenvector at $E$ to a vector with energy expectation $\le C(1+E)$ by (F8) and F.4, including the allowed winding. Differentiate $\operatorname{Tr}_{\mathcal D}(e^{-K}[\alpha_s(U),U^*])=0$ at $s=0$. In an energy basis this gives
\[
          \sum_{l,j}(e^{-E_l}-e^{-E_j})(E_j-E_l)|U_{lj}|^2=0.
\]
The derivative is justified by the stated energy bounds for the rows and columns and finiteness of $\operatorname{Tr}(1+K)e^{-K}$ by (11). All summands are nonnegative, proving commutation. The cocycle rule $Z(s+t)=\alpha_s(Z(t))Z(s)$ now gives a one-parameter group commuting with $K$ for all times by subdividing time into short intervals. Also $Z(t)$ commutes with all $W(f)$ of this axis. Indeed (N21) gives this first for small times since a derivative test has zero integral, and the group law extends it. It commutes also with their time translates. The analogous commutation for $L$ follows from $L_t=Z(t)L$.

Since $\kappa$ commutes with $K$, it has pure point decomposition on the finite-dimensional energy spaces, reducing all the groups. Work on an eigenspace $\kappa=\lambda_0\ge0$. On this space write
\[
               Z(t)=e^{2\pi i t(j-\lambda_0/2)},\qquad
                        L^* j L=j+\lambda_0 .                     \tag{N22}
\]
Here $j$ is selfadjoint and diagonalizable on the energy spaces. The second identity follows by conjugating the first by $L$, using $L^* Z(t)L=e^{2\pi i\lambda_0 t} Z(t)$ near zero. It commutes with $k$ and the neutral rotation groups of its axis. As in (F15), $L$ changes joint eigenvalues
\[
                    (E,j_0)\longmapsto
                 (E+\pi(2j_0+\lambda_0),\ j_0+\lambda_0).         \tag{N23}
\]
The global half-turn reversing this axis sends $L$ to $L^*$ and $j$ to $-j$. In fact it takes $Z(t)$ to $e^{-2\pi i\lambda_0 t}Z(t)^*$ by the commutation of the $L_t$'s. In particular the vacuum has $j=0$.

On $\mathcal E_0$ the number $\lambda_0$ is constant since the vacuum is nondegenerate and $\kappa$ commutes with all generating operators. It is positive. Otherwise (N23) puts $L\Omega$ at energy zero, whereas $\langle\Omega,L\Omega\rangle=0$. To see the orthogonality use the original one-step shift on the ring in the conjugated basis. On the zero sector the lift $q_N$ has no slope. After a shift by one, recentering it to zero in the reference cell adds a half-integer constant. The integral against $h_0$ has exponential multiplied by $-1$ from this constant, and the untranslated and translated periodized tests are both constant $2\pi$. Hence the shift conjugates $L_N$ to $-L_N$ on that sector, while fixing $\Omega_N$. Take the strong limit.

We now determine this positive number. For any $\lambda_0>0$, (N20) gives the entire oscillator argument of F.8 on the nonconstant modes with position and momentum multiplied by $\sqrt{\lambda_0}$. To check the convention, for a real unit Fourier mode $e$ of frequency $w$ use $-f'=e$ with zero mean $f$. In F.8 take $X_t(a)=W_t(af)$, whose commutation angle against $X_s(b)$ is now $\lambda_0 ab\sin(w(t-s))/(2\pi w)$. Replacing $a$ by $a/\sqrt{\lambda_0}$ gives exactly both relations used for the oscillators there, including their second relation by (N20). The proof by the Gaussian projection in F.8 gives (F17) on this space with unchanged frequencies. With the original arguments for $X_t$, write the two operators as $q_e,\Pi_e$. They have commutator $i\lambda_0$ and the time evolution of (F16). For constants use $k$ and $\Pi(1)=2\pi j$. The charge operators $k,j,L$ preserve the simultaneous oscillator vacuum space as before.

The local construction in F.9 gives the groups of $\Pi(g)$ now too. For clarity, for $h=2\pi g/s$ with $d=\int g/s$ integral, the factor for $L^d$ in $V_s(h)V(h)^*$ is
\[
                        e^{i\pi s(2d j-\lambda_0 d^2)}.
\]
This follows by iterating (N23). Its scalar can be removed, leaving the desired constant momentum contribution. The coefficients of the two oscillator fields are those in F.9, and multiplying their vacuum variances by $\lambda_0$ does not affect convergence. Other axes work on the same eigenspace since $\kappa$ is invariant. Therefore the two fields
\[
                    R_\pm^a(f)=\tfrac12\big(Q^a(f)\pm\Pi^a(f)/(2\pi)\big)
\]
still translate at velocities $\pm1$ in scaled units. Their groups for opposite velocities and arbitrary axes commute by moving short tests to disjoint intervals and using (14) on the local approximants as in F.9. The product of the two half-turns about $x$ generated by $R_\pm^x(1)$ is the ordinary spin half-turn, since their sum is $Q^x(1)$. The positive-velocity half-turn thus reverses $R_+^z(1)$ and fixes $R_-^z(1)$, and commutes with $K$. This is the proof of (F18), with no change of the transformation of the charges:
\[
                              (k,j)\mapsto(-j,-k).
\]

Apply this to $L\Omega$ on $\mathcal E_0$. The vector has $k=0,\ j=\lambda_0$ and energy $\pi\lambda_0$. The transformed vector has $k=-\lambda_0$, so $\lambda_0$ is an integer. Its energy is at least $\pi\lambda_0^2$ by (E1). This proves
\[
                             \kappa|_{\mathcal E_0}=1.            \tag{N24}
\]
This determination used no input value for a height stiffness.

## N.9. Exhaustion — proved

On $\mathcal E_0$, we now have all the hypotheses used for filling the charges at the end of F.9. For every integer $d$, $L^d\Omega$ has $(k,j)=(0,d)$ and energy $\pi d^2$. The half-turn above gives a vector at $(-d,0)$ of the same energy. These are at minimal sector energy by (E1), hence in the oscillator vacuum by (F17). Acting by powers of $L$ supplies oscillator vacua in all integer pairs at $\pi(k^2+j^2)$. By (F5),(F6) and (F17), the resulting orthogonal oscillator towers exhaust $\mathcal E_0$. In fact they exhaust the **positive** $\kappa$ part of any $\mathcal D$ as in N.6. One additional oscillator vacuum in any positive eigenspace, of any fixed energy $E$, would add $e^{-Et}O(t)$ to $\mathcal Z(t)$ as a lower bound on the heat trace, which is excluded in F.3. The orthogonal complement of $\mathcal E_0$ in $\mathcal D$ reduces all the operators used here, including $\kappa$ by its local construction. Thus the trace argument applies to that complement even for an additional vector of the same charges.

On the $\kappa=0$ part every $A_n,B_n$ of N.7 is zero. Indeed the lowering and raising partners commute and are adjoints. For a fixed pair, induction on successive energy intervals of length $2\pi|n|$ shows both vanish. On the lowest interval the lowering term vanishes and the two norms on each eigenvector are equal, then the adjoint gives zero for lowering on the next interval. It follows that every $W(f)$ for a mean-zero test is the identity on this part.

Use a fixed nonzero mean-zero smooth real $f$ supported in a short arc inside $I$ and set
\[
                         Z_f=1_{\{0\}}(Q^z(f))\in\mathcal M(I).
\]
Here $\mathcal M(I)$ is the local algebra of F.10. This projection vanishes on $\mathcal E_0$. Indeed the group of the oscillator field for $f$ has no invariant vector, since a Weyl unitary of the conjugate oscillator shifts its generator by any desired real scalar. One can take just one mode with nonzero coefficient. An eigenvector would give uncountably many orthogonal eigenvectors in a separable space. On the $\kappa=0$ part of any such $\mathcal D$ the projection is the identity. In this argument $\kappa$ is constructed on $\mathcal D$ and need not be defined in advance on the full spectral limit. For each additional vector $\xi$ killed by the local residuals we use the generated space of N.6. Its restriction to $\mathcal E_0$ agrees with the earlier construction, since $\mathcal E_0$ reduces the same groups and their generators. The projection $Z_f$ is defined on the full space before choosing $\xi$, and restricts to the spectral projection on each such reducing subspace. Consequently any vector killed by all the bounded wave residuals of N.6 in the short patch and also killed by $Z_f$ belongs to $\mathcal E_0$. This is the replacement for the maximality assertion in (F19).

In particular (F20) holds. Every operator in $\mathcal M(I)'$ sends $\mathcal E_0$ to vectors annihilated by all those tests, since both (N16) and $Z_f$ belong to $\mathcal M(I)$ and annihilate $\mathcal E_0$. The same holds for the adjoint, giving (F20) by the double commutant. The point compression (F21) is unchanged, since it only uses the oscillator and charge representation on $\mathcal E_0$ and the locality of its generators.

For the final step, we need the range of the support of each of the larger-ring states $\nu$ of N.5 to be in $\mathcal E_0$, also when the local algebra contains the additional time average used in F.11. The residuals (N16) kill this range by (N17). Also
\[
                                  \nu(Z_f)=0.                      \tag{N25}
\]
For $\psi$ this follows from (F11) since $Z_f\Omega=0$. For another $\nu$ take the iterated vacuum limit defining $\psi$ using the same choice of limits on the sequence of smaller widths. At each fixed integer $R$ the vacuum on $Rm$ and the larger state defining $\nu$ have expectations of $W(sf)$ differing in limsup by at most $C_f R^{-b'}$ for large $R$, by (F4), since $W(sf)$ probes only the diagonal arrow configuration in a local patch. This comparison uses the same $m$ and works also for the thermal state. Taking the iterated limit gives $\nu(W(sf))=\psi(W(sf))$ for each real $s$. Integrating against the uniform probability on $[-T,T]$ and letting $T\to\infty$ yields (N25) by spectral calculus and normality. Thus the support is in $\mathcal E_0$ by the preceding maximality argument.

Now use F.11 in full, with (N17),(N25) in place of (F10) on the intermediate circumferences. To summarize, a nonzero complementary space would give effects (F22) on $o(N)$ sites by (F20). Pass to intermediate circumferences $m$ large compared to these supports and small compared to $N$. Time averaging the effects at scale $m$ on a common arc makes their limits strong with adjoints while preserving both larger-ring expectations up to $o(1)$. Their compression to the intermediate $\mathcal E_0$ is scalar by (F21). Both states on this enlarged local algebra have support there by the argument just given, and assign the same value to the average, contradicting (F22). Consequently $\mathcal E=\mathcal E_0$. We have proved (5) with the identified energies (8), the multiplicities, and the realization (30),(55) by the identification at the end of F.9. These apply along every initial sequence by the same subsequence argument as in F.11.

**Numerical.** `tests/plane_spectrum.py` tests (N1)–(N2) in small systems, the square rotation identity analogous to (N6), the signed spectral kernel, the near-monotonicity estimate and the separated gain in (N7), the graph regularization, heat-trace derivative and the sign of a winding under a one-step shift. See `output/plane_spectrum.txt` and also the tests and outputs for `wave.py` and `long_torus.py`. The numerical checks are not convergence proofs.

