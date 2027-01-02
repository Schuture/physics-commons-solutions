# A quantitative gap-localization criterion

**Proved.** This appendix gives the proof used in NOTES. It treats both signs of frequency, both polarizations and all three spatial dimensions. The constants are sufficient. They are deliberately loose.

## 1. Fields, lengths and boxes

Length is in conventional cubic cells of side $a_{\rm cell}$, also for a medium having smaller primitive periods. Frequencies and energies here are
$$
 f=\frac{a_{\rm cell}\omega}{2\pi c_0}=\frac{a_{\rm cell}}{\lambda_0},
 \qquad \lambda=f^2 .
$$
In formulas involving an operator, $f$ is signed. Write $C=(2\pi)^{-1}\operatorname{curl}$ and put
$$
 D=\begin{pmatrix}0&iC\\-iC&0\end{pmatrix},\quad
 \Psi=(H,E),\quad W=\operatorname{diag}(Q,\varepsilon Q),\qquad T=W^{-1}D.
 \tag{1}
$$
Use the norm $\|\Psi\|_W^2=\int \Psi^*W\Psi$, proportional to field energy. We use the positive time exponential convention. In physical coordinates $Q=I$. Section 2 also allows pulled back coordinates, where $Q$ expresses geometry, with no magnetic material required.

On all space or a torus, $D$ is self-adjoint on two copies of $H(\operatorname{curl})$ by Fourier transformation. Its symbol is Hermitian. The domain comprises $L^2$ fields with distributional curls in $L^2$. For positive bounded weights with bounded inverse, the same domain makes $T$ self-adjoint in the weighted space. Indeed testing the adjoint amounts to testing the unweighted adjoint of $D$, as $W$ cancels. We keep the entire kernel. The nonzero spectral subspace is orthogonal to gradients with respect to $W$, so both weighted divergences vanish. For $Q=I$ this gives $\operatorname{div} H=\operatorname{div}(\varepsilon E)=0$. Eliminating $E$ gives $C\varepsilon^{-1}CH=f^2 H$ there. In particular the local electric field need not be transverse in the ordinary Fourier sense.

Our only background spectral tools here are the spectral theorem and compact-form min–max. See [Pankrashkin, Thms 3.8, 2.33 and 5.2, (5.1)](https://uol.de/f/5/inst/mathe/personen/konstantin.pankrashkin/spec22/spectral-2022-lectures.pdf). The following details specify their application. The spaces are separable. On a finite torus let $K=\ker C$ including the constants at zero twist. Use the quotient of $H(\operatorname{curl})$ by $K$ for the magnetic form, with norm
$\|[H]\|_Q^2=\inf_{h\in K}\|H+h\|_Q^2$. This is the norm in $K^{\perp_Q}$, equivalent on the quotient to the ordinary transverse mass norm with zero modes removed. Positive squared frequencies are given by form min–max of
$$
 \frac{\int (CH)^*(\varepsilon Q)^{-1}CH}{\|[H]\|_Q^2}. \tag{2}
$$
In fact the two off-diagonal blocks of $T$ are mutual adjoints in their weighted spaces. The product on $H$ has the displayed closed form on the quotient. In the unweighted transverse representatives, form plus mass is equivalent to squared $H^1$ norm, giving closedness and compact embedding by the Fourier tail bound. The positive singular values yield both signs in (1) by the two equations. Completeness off the kernel also follows directly. The images of a magnetic form eigenbasis by the lower left block span the closure of its range since the eigenbasis is form dense. The orthogonal complement of that range is the other kernel. These arguments apply to quasiperiodic boundary conditions with $C$ replaced by its corresponding shifted symbol. Thus the infinitely many static modes do not enter positive level counts.

Write $P_x$ for the indicator of the unit cube $x+[-1/2,1/2)^3$, $x\in\mathbb Z^3$. Distances of indices are in maximum norm. $B_R(x)$ is the union of cells at distance at most the positive integer $R$, and $S_R(x)$ is its outermost layer, distance exactly $R$. Indicators will also be denoted by the sets. $T_{R,x}$ on the box is made by identifying opposite faces (no twist unless stated). Use the given coefficients restricted there, extended periodically, including any seams. This choice produces a local test. No magnetic projection is made when a field is multiplied by a cutoff.

## 2. Criterion and parameters

**Theorem L (proved).** Let $\sigma$ be a measurable, $\mathbb Z^3$-periodic scalar with $1\le\sigma\le16$. Write $W_*=\operatorname{diag}(I,\sigma I)$. Assume a closed interval $J=[a,b]$, $0<d\le1/16$, $4d<a<b$, $F\ge\max(1,b+4d)$. Write $J_r=[a-r,b+r]$. Require the reference gap
$$
 \sigma(T_*)\cap J_{4d}=\varnothing
 \quad\text{also on every integer-side untwisted torus},\qquad T_*=W_*^{-1}D .
 \tag{3}
$$
Here and below $\sigma(\cdot)$ with an operator argument denotes spectrum. A complete Bloch gap gives both assertions by Bloch decomposition and finite Fourier transform over the cells, respectively.

In each cell use at most $M\ge1$ independent coordinates $t_i\in[0,1]$ with densities bounded by $\rho\ge1$. Take
$$
 \varepsilon=\sigma+\sum_i(t_i-s_i)v_i,\qquad
 0\le s_i\le1,\quad v_i\ge0,\quad
 V=\sum_i v_i\le16,\quad 1\le\varepsilon\le16 .
 \tag{4}
$$
Each $v_i$ is measurable and supported in its own cell, with the bounds valid for the full parameter cube. All variables in different cells are independent. Periodic single-site data suffice, though unneeded if the tests below are uniform. There is **no** positive pointwise lower bound on $V$ required. The background geometry $Q$ may be conditioned on. It is a measurable symmetric matrix with $\|Q-I\|\le d/(4F)$ pointwise almost everywhere. The law in (4) and all probability estimates must hold after conditioning. It is sufficient throughout to take $Q=I$.

Set
$$
 B=10^{24} M\rho(F/d)^8,\qquad
 L_0=\left(4096(\lceil1/d\rceil+\lceil\log_2 B\rceil)\right)^2,
 \qquad L_{k+1}=\lceil L_k^{3/2}\rceil.
 \tag{5}
$$
The one required probability test is
$$
 \Pr\{\sigma(T_{L_0,x}\ \text{with } Q=I)\cap J_{3d}\ne\varnothing\}
 \ \le L_0^{-100}\quad\text{for every }x.
 \tag{6}
$$
In particular this test does not involve an unknown multiscale constant.

Then almost surely the spectral subspace on $J^\circ$ is pure point. All corresponding eigenfunctions decay exponentially in local joint field norm with rate at least $d/16$ in index distance. For $x$ fixed, with expectation over the medium,
$$
 \mathbb E\sum_y (1+|x-y|_\infty)^{60}
 \sup_{|g|\le1}\|P_y g(T)1_{J^\circ}(T)P_x\|^2<\infty ,  \tag{7}
$$
with Borel functions $g$. This controls all times, including the spectral filter needed to prepare an allowed state. Both conclusions hold also on $-J^\circ$ by changing the sign of one field. The criterion alone permits a void interval. We prove spectral occupation separately.

**An explicit input for (6) (proved).** Take $s_i=1$, with $V=\sigma-1$ apportioned among the variables in each cell. Put
$$
 h=\frac{d}{4F},\qquad \rho=\frac2h,\qquad
 p=\frac{1}{100 M L_0^{103}},\qquad
 t_i\sim(1-p)\operatorname{Unif}[1-h,1]+p\operatorname{Unif}[0,1].
 \tag{8}
$$
The parameters are noncircular since $\rho$ is chosen first. All variables in a starting box are in the narrow component except with probability at most $27ML_0^3p$. In that component the weight change relative to $W_*$ has norm at most $h$. For any $f\in J_{3d}$ the corresponding change to $D-f W_*$ after sandwiching with $W_*^{-1/2}$ is at most $Fh=d/4$. Its unperturbed inverse has norm at most $1/d$ by (3). This proves (6). This example uses a tiny broad component. A different verification for i.i.d. uniform variables is in [the packing proof](packing.md).

## 3. Concentration in two independent boxes

**Proved.** All estimates below are uniform in the allowed conditioned geometry. In particular independence of box tests is only invoked for disjoint sets of scalar variables.

In a radius $R$ torus with $\tfrac12 I\le W\le32 I$ and $Q\le2 I$, the number of positive eigenfrequencies $\le F$ is at most
$$
 N_R=10^6 F^3 R^3 . \tag{9}
$$
By (2) each ordered frequency dominates the corresponding vacuum frequency divided by 8. The count is at most $2(1+16(2R+1)F)^3$. The same count bound works with a twist by counting the shifted lattice in a cube.

Let an eigenfrequency be in $J_{2d}$. From (3), in the starred norm,
$$
 2d\|\Psi\|_* \le f \|W_*^{-1/2}(W-W_*)\Psi\|
 \le F\big(\kappa\|\Psi\|_*+(1+\kappa)\|V\sigma^{-1/2}E\|\big),
 \quad\kappa=d/(4F).
$$
Here $|\varepsilon-\sigma|\le V$. Consequently
$$
 \|V\sigma^{-1/2}E\|\ge (d/F)\|\Psi\|_*,
 \qquad
 f\frac{\langle E,VQ E\rangle}{\|\Psi\|_W^2}
 \ \ge\ \frac{d^3}{1024 F^2}=v . \tag{10}
$$
Indeed $V^2/\sigma\le16 V$, $Q\ge I/2$, $\|\Psi\|_W^2\le32\|\Psi\|_*^2$ and $f\ge2d$. This argument gives a uniform response even in a medium with large holes in the support of the perturbation.

Here are details at multiple eigenvalues. Each ordered positive frequency is nonincreasing in each variable by (2), and locally Lipschitz in all the variables by relative form comparison. Shift all variables up by $r$. A normalized eigenvector $\Psi_r$ for a level tending to $f$ has a subsequence converging in weighted norm to an eigenvector $\Psi$ of $f$. Indeed its residual for $T-f$ is $O(r)$ by the eigen-equation and the Lipschitz bound. The $f$-eigenspace is isolated and finite dimensional. Testing the perturbed equation against this limit gives
$$
 (f-f_r)\langle\Psi,W\Psi_r\rangle
  =r f_r\langle E,VQ E_r\rangle .
$$
Thus the lower right rate of decrease is at least $v$, by applying this argument along any subsequence. There is no simple-band assumption.

For any interval $I$ in the interior of $J_{2d}$ clip an ordered frequency to the endpoints of $I$. Where the value is strictly inside, the simultaneous decrease divided by $r$ has liminf at least $v$. Integrate on the subset where all $t_i\le1-r$. A telescoping sum shifts each coordinate in turn. Its integral is at most $r\rho |I|$ per coordinate by monotonicity along the slice, integrating against its unshifted density and bounding by the two end strips of length $r$. The remaining densities integrate to at most one. Fatou's inequality and then slight enlargements of $I$ handle endpoints. Summing over (9) gives
$$
 \Pr\{\sigma(T_{R,x})\cap I\ne\varnothing\}
 \le 10^{11} M\rho F^5 d^{-3} R^6 |I|.  \tag{11}
$$
Indeed there are at most $27MR^3$ variables. The volume squared loss is harmless.

In a big box of radius $L=\lceil\ell^{3/2}\rceil$, $\ell=L_k$, test the box itself and all contained boxes of radii $5\ell,10\ell,15\ell,20\ell$ with integer centers. Call a tested box resonant at $f$ if its spectral distance to $f$ is less than $\eta=e^{-\sqrt\ell}$. For disjoint big boxes the probability that some test in each is resonant at a common $f\in J$ is bounded by
$$
 B L^{15} e^{-\sqrt\ell}.   \tag{12}
$$
Condition on one list with at most $109 L^3$ boxes, each with at most $N_L$ levels in $J_\eta$. For each such level and each test in the other list apply (11) to a length $4\eta$ interval. Here $3\eta<2d$. This proves (12).

## 4. Multiscale estimate

**Proved.** Write $R_B(f)=(T_B-f)^{-1}$. A box of radius $r$ centered at $z$ is regular at $(m,f)$ if this inverse exists and
$$
 \|P_z R_B(f) S_r(z)\| \le e^{-mr}.  \tag{13}
$$
Norms are in the restricted weighted spaces throughout. Use $m_0=d/2$ and
$m_{k+1}=m_k-100/\sqrt{L_k}$. We will prove
$$
 \Pr\{\exists f\in J:\text{ two specified disjoint radius-}L_k
 \text{ boxes are both irregular at }(m_k,f)\}
 \ \le L_k^{-100} . \tag{14}
$$
The existential events are measurable. For instance irregularity at fixed box as a subset in frequency is the union of a closed spectrum and an open superlevel set on its complement. Simultaneous open conditions can use a countable dense subset of $J$ including its ends. Spectrum cases use the measurable ordered levels. The latter follow from (2) using a countable dense set of finite Fourier trials and the quotient norm (approximate the infimum over the kernel in a countable dense set). Resolvent tests are measurable by the graph-core approximations described in Section 5.

On the good event in (6), introducing $Q$ costs at most $F\kappa$ in the pencil relative to the undistorted weight. Thus $J_{2d}$ remains free of spectrum, by the same inverse argument as for (8). At $f\in J$ the resolvent has norm $\le1/(2d)$. Conjugating $T$ by $e^{d\phi}$ for a real 1-Lipschitz periodic $\phi$ adds a multiplication operator of norm at most $d/\pi\le d$, by the curl product rule and $W\ge I/2$. Take $\phi$ to be distance from the outer shell on the torus. It is at least $L_0-1$ on the central cell. Hence (13) follows from
$d^{-1}\exp(-d(L_0-1))\le e^{-m_0 L_0}$. Lipschitz functions preserve the curl domain by the weak product rule. This proves (14) initially.

For any solution of $(T-f)u=0$ in the interior of a box, multiply by the cutoff
$$
 \phi(z')=\max(0,\min(1,r+1/2-|z'-z|_\infty)).
$$
It equals one on the central cell. Its gradient has norm at most one and is supported on $S_r(z)$. Extension of the product by zero across faces is in the torus curl domain when $u$ is defined through the faces, as it will be here. One can also shrink the cutoff within the faces and take the limit using bounded gradients and absolute continuity of the $L^2$ integral. Since $C=(2\pi)^{-1}\operatorname{curl}$ and $W\ge I/2$, the commutator obeys $\|[T,\phi]\|_W\le 1/\pi\le 1$ (as in the conjugation bound above). Applying $R_B(f)$ to the commutator gives
$$
 \|P_z u\|_W \le \|P_z R_B(f) S_r(z)\|\ \|S_r(z)u\|_W . \tag{15}
$$
The bound also applies to $u=R_{B_L}(f)S_L v$ in boxes contained in $B_{L-1}$, and with $P_z u$ replaced by the corresponding operator on arbitrary unit inputs $v$ after bounding the shell norm by its cell norms. It is crucial here that the first-order operator has its full domain, including the static subspace.

Fix $f\in J$ and abbreviate $\ell=L_k$, $L=L_{k+1}$, $m=m_k$. Suppose the large box has no resonant test in the list of (12) and contains no four disjoint irregular $\ell$ boxes at this $f$. Use center index zero by translation. Define
$$
 u_z=\|P_z R_{B_L}(f) S_L\|,\qquad H(r)=\max_{|z|_\infty\le r}u_z.
$$
Then $u_z\le e^{\sqrt\ell}$. Bad centers of contained small boxes lie within $2\ell$ of one of at most three selected centers, by taking a maximal disjoint subfamily. At a good center with its $\ell$ box in $B_{L-1}$,
$$
 u_z\le A\max_{|w-z|_\infty=\ell} u_w,\qquad
 A=(3\ell)^2 e^{-m\ell}.
$$
This follows from (15) since the square root of the number of cells is at most $(3\ell)^2$. If $|z|_\infty\le r-21\ell$, $r\le L-1$, then at least one of the four radii in the list has no bad center on its shell about $z$. Indeed each covering ball forbids an interval of radii of length at most $4\ell$. Use (15) first at this nonresonant radius, then at the good centers of its shell, to obtain
$$
 u_z\le (41\ell)^2 e^{\sqrt\ell} A H(r)<H(r)
$$
whenever $H(r)>0$.

For $r=0,\ell,\ldots,(\lfloor(L-1)/\ell\rfloor-1)\ell$, this proves
$H(r)\le A H(r+\ell)$ unless a bad center lies in $r-21\ell<|z|_\infty\le r$. For those exceptional radii use monotonicity alone. Each covering ball spoils at most 26 radii. The argument handles $H(r)=0$ directly. At least $L/\ell-82$ factors $A$ therefore accrue, giving
$$
 -\log u_0 \ge (m\ell-2\log(3\ell))(L/\ell-82)-\sqrt\ell
 \ \ge (m-100/\sqrt\ell)L. \tag{16}
$$
In particular the large box is regular at the new rate.

If two disjoint big boxes are irregular at a common $f$, either (12) occurs or one big box has four disjoint irregular small boxes. In the latter case form two independent pairs and use the inductive estimate even allowing a different common frequency in each pair. Union bounding the center choices gives
$$
 2(3L)^{12}\ell^{-200}+B L^{15}e^{-\sqrt\ell} \le L^{-100}. \tag{17}
$$
This closes the induction. No independent sampling of frequencies is used.

Here are elementary checks on the margins in (13)–(17). We have $\sqrt\ell\ge4096/d$, $\ell^{3/2}\le L\le2\ell^{3/2}$ and $\sum_k L_k^{-1/2}\le2/\sqrt{L_0}$ by ratio comparison. Thus $d/3\le m_k\le1$. The initial distance loss is bounded by $d+\log(1/d)\le d L_0/2$. In the two-step estimate $m\ell\ge(4096/3)\sqrt\ell$ and $4\log(41\ell)<\sqrt\ell$. The rate losses in (16) divided by $L$ are at most $82/\sqrt\ell+2\log(3\ell)/\ell+1/\ell$. For the first term of (17) use $4\cdot 3^{12}2^{112}\ell^{-32}<1$. For the second use
$\log(2B)\le 2\sqrt\ell/4096$ and
$115\log L\le115\log(2\ell^{3/2})<\sqrt\ell/2$
for $\sqrt\ell\ge65536$. The logarithmic comparisons follow by monotonicity on this range. See [numerical stress tests](../code/scales.py).

## 5. From finite volumes to time evolution

**Proved.** We include the local trace estimate to avoid any need for a generalized-eigenfunction expansion, regular interfaces, or spatial ergodicity of the conditioned medium.

On a large integer-side torus let $\Psi_j$ be an orthonormal family of eigenfields with $f_j\in J$. Put $D_x=\sum_j\|P_x\Psi_j\|_W^2$. There is a bound
$$
 \sup_x D_x\le C_F=100(6K+1)^3,\qquad K=\lceil10^5 F\rceil . \tag{18}
$$
To see it, use the preceding cutoff of radius one about $x$ and view $u=\phi\Psi_j$, $v=\phi W\Psi_j$ on the side-three torus. Write $b_j=\|B_1(x)\Psi_j\|_W$. Then
$$
 \|u\|\le\sqrt2 b_j,\quad \|v\|\le\sqrt{32}\, b_j,
 \quad \|C u\|\le 7 F b_j,\quad
 \|(2\pi)^{-1}\operatorname{div}v\|\le b_j .
$$
The last two operators act on both triples. The estimates use (1) and $\operatorname{div}W\Psi_j=0$ on both triples. In Fourier modes of length greater than $K$ in cycles per unit length, the transverse part of $u$ has norm $\le 7F b_j/K$ and the longitudinal part of $v$ norm $\le b_j/K$. Thus the high-mode contribution to $\langle u,v\rangle$ is bounded above by $100F b_j^2/K$. For a unit Fourier basis vector in the remaining modes, the summed squared coefficients of $u$ are at most 2 by Bessel applied to the weighted family, and those of $v$ at most 32. There are at most $6(6K+1)^3$ such vectors. Since $\langle u,v\rangle\ge\|P_x\Psi_j\|_W^2$, summing gives
$$
 D_x\le48(6K+1)^3+(100F/K)\,27\max_z D_z,
$$
which proves (18). In particular we have not estimated the trace of a resolvent containing an infinite dimensional static part without a positive-frequency filter.

For $r=|x-y|_\infty\ge 3L_0$ choose $\ell=L_k$ with $3\ell\le r<3L_{k+1}$. In a torus large enough to contain both boxes in its interior, except on the event in (14), at least one of their two centers obeys (15) with factor $e^{-m_k\ell}$ for every eigenfield in $J$. Split the eigenbasis according to which one does. The norm of a filtered propagator between these cells is at most the sum of products of the two cell norms. By Cauchy–Schwarz and (18) this sum is at most
$$
 2 C_F(3\ell)^{3/2} e^{-m_k\ell}.
 \tag{19}
$$
On the bad event use operator norm one. This bounds the expectation of the squared norm, uniformly over all filters bounded by one supported in $J^\circ$, by the square of (19) plus $\ell^{-100}$. The bound is for the expectation of the **supremum**.

Take expanding tori cut out of the same infinite realization. Extend their spectral operators by zero after restricting inputs. For continuous compactly supported functions of $T$ the resulting operators converge strongly. Here are the details. For $\operatorname{Im}z\ne0$, $(T-z)\psi$ with $\psi$ smooth and compactly supported is dense because the curl graph norm is equivalent to the $T$ graph norm and cutoff and convolution give a core. On such data the torus resolvent agrees exactly for sufficiently large tori. The uniform norm bound gives convergence everywhere. Products of these extended resolvents agree with extensions of the products and converge strongly. Uniform approximation gives the assertion for $C_0(\mathbb R)$, since polynomials without constant term in the two resolvents at $\pm i$ are dense there (equivalently use trigonometric approximation on the Cayley circle and subtract the value at infinity).

For clarity on measurability, the same core argument on a fixed box or on space approximates a resolvent on any fixed input by choosing from a countable graph core the first test whose residual is below $1/n$. The norm bounds convert this into convergence. Such residuals are measurable for jointly measurable coefficients. Operator norms are tested on countable dense sets using equivalent weighted norms. Continuous filters in the unit ball of $C_0(J^\circ)$ likewise admit a countable dense family.

For a fixed pair of cells a supremum over these continuous filters gives the full bounded Borel supremum. Indeed test on unit vectors and use approximation in $L^1$ of the total variation of their finite complex spectral measure by continuous compactly supported functions on the open interval with the same bound. Norm lower semicontinuity and Fatou thus pass the expectation bound to the limit. Since $r<6\ell^{3/2}$, even after multiplication by $(1+r)^{60}$ the bound is summable over the three-dimensional lattice. This proves (7). Likewise (18) gives
$$
 \|P_x 1_{J^\circ}(T)\|_{\rm HS}^2\le C_F.
$$
For example test the trace against finite orthonormal systems and increasing continuous filters between zero and one converging to the interval indicator. All these arguments use spectral calculus on separable Hilbert spaces.

For completeness, (7) gives almost surely uniform spatial tightness at all times for the filtered evolution of data supported in any one cell, simultaneously for all cells. On each bounded union of cells the orbit is precompact by the Hilbert–Schmidt bound. Tightness therefore makes the full orbit precompact. A precompact orbit has only atomic spectral measure. Otherwise project it onto the continuous subspace. For that vector, time averages of squared matrix coefficients against any fixed vector tend to zero. Integrate the exponential kernel against the product of the scalar spectral measure and its conjugate and apply dominated convergence off the diagonal, which has zero measure. This contradicts uniform approximation of a nonzero precompact orbit by a finite-dimensional subspace. Filtered one-cell inputs span a dense subspace of the filtered range, proving pure point spectrum there.

## 6. Uniform rate for each eigenfunction

**Proved.** Fix a center $x$. By (14) and summability, almost surely for every sufficiently large $k$ and every $y$ with $2\ell<|x-y|_\infty\le10L_{k+1}$, at every $f\in J$ one of the two boxes is regular. The number of tests is at most $(21 L_{k+1})^3$. Intersect over $x$. For any normalized eigenfield pick an $x$ with positive cell norm. Its box is irregular at its eigenfrequency for all large $k$ by (15). For $6\ell\le r=|y-x|_\infty<6L_{k+1}$ iterate (15) from $y$ for $\lfloor r/(2\ell)\rfloor\ge r/(3\ell)$ steps. Every center used lies at distance between $r/2$ and $3r/2$ from $x$, hence is regular. The maximum-cell factor per step is at most
$(3\ell)^2 e^{-m_k\ell}\le e^{-d\ell/4}$. The last cell norm is at most one. This gives $e^{-dr/12}$ at sufficiently large $r$, in particular the claimed rate with an eigenfield-dependent prefactor. This is a tail length bound. It does not bound the diameter of every eigenfield core.

For a change of coordinates $y=\Phi(x)$ with $\operatorname{Lip}(\Phi-I)\le1/10$, field energy is carried by the map as in the packing proof. A physical unit cell maps into a bounded number of reference cells, their index distances from the center at least $0.9$ times Euclidean distance divided by $\sqrt 3$ minus a constant. Thus a conservative common amplitude length in physical units is $64 a_{\rm cell}/d$. The same bounded distortion carries the moment assertion to physical space. Conditional estimates are uniform and one can center the cell indexing near the input point.

## 7. Spectral occupation

**Proved.** Suppose arbitrarily large boxes occur almost surely with physical permittivity uniformly as close to one as desired. Precisely, for every integer $s$ there is a physical ball of radius $s$ with $\|\varepsilon-1\|_\infty<1/s$ there. Then the entire positive axis belongs to the spectrum. For each $f>0$ take a vacuum transverse plane wave at that frequency, multiply by a smooth compact cutoff scaled to the ball and normalize in the energy norm. Its residual for $T-f$ is $O((1+f)/s)$ by (1), including the weight error. A bounded inverse would contradict these residuals. This argument works on a single event for all $f$. Projecting away from zero would change the trial by at most the residual divided by $f$.

In (8), and for the uniform sphere model, all coordinates of any given finite patch can simultaneously approach zero with positive probability, giving the ball condition by independent disjoint trials, also after uniformly bi-Lipschitz changes of position. We use identical laws over cells here. Hence every open subinterval of $J^\circ$ has nonzero spectral projection, and there are infinitely many distinct eigenfrequencies in it. This is localization **in spectrum**, including when disorder removes every reference gap. It is not a claim of a lower bound of practical size on the density of states.

**Numerical checks.** In addition to [scales.py](../code/scales.py), [local.py](../code/local.py) and [its output](../data/local.log) test multiplicities, (9)–(10), the monotone integral bound, weighted Fourier products, the cutoff equation of (15), exceptional radii in (16), the trace and two-center bounds (18)–(19) and the expectation formula for the twist. They use a small vector Fourier matrix, a homogeneous continuous carrier with a separable cutoff on a side-three cube, and synthetic shell and norm examples. The finite Fourier gap in the matrix test is only on that finite torus at the chosen twist.
