# Exact omnigenity forces axisymmetry on nested magnetic tori

## 1. Result

**No smooth nonaxisymmetric equilibrium in the specified class can be exactly omnigenous.** This is proved by reducing the drift condition to surfacewise quasisymmetry and applying [Rudolph's Theorem 1](https://arxiv.org/pdf/2612.38852v1). In fact every such nonaxisymmetric field has ordinary trapped orbits with strictly positive and strictly negative mean first-order radial drift. Both signs persist over a common open range of surface labels and energy-to-moment ratios. The obstruction is already visible on an irrational surface at finite bounce period. Section 7 gives a lower bound from two field-line segments and a necessary and sufficient condition for all orbits, including passing and marginal orbits.

**Theorem 1 (proved by reduction).** Let $U\subset\mathbb R^3$ be a smoothly embedded open solid torus. Let $B,p$ be smooth on $U$, with $B$ nowhere zero, and write $\mathcal P=\mu_0 p$. Suppose
$$
\operatorname{div} B=0,\qquad (\operatorname{curl}B)\times B=\nabla \mathcal P .
$$
Let $\Gamma$ be a simple closed field line. On $U\setminus\Gamma$ let $s$ be smooth, positive, bounded, with nonvanishing gradient, $B\cdot\nabla s=0$ and $p$ constant on its levels. The levels are compact connected nested tori enclosing $\Gamma$. For every attained $t$, the union of $\Gamma$ and $0<s\le t$ is a compact neighborhood of $\Gamma$. Arbitrarily small labels occur and the tori shrink to $\Gamma$ as $s\downarrow0$.

Suppose that on a dense set of labels with irrational rotational transform, every periodic zeroth-order bounce between two simple turning points has zero time-average of the radial component of [Burby, MacKay & Naik (BMN), Eq. (9)](https://doi.org/10.1088/1361-6544/acf26a). Then $\Gamma$ is a round circle. Every rotation about its normal through its center preserves $U$, $B$ as a vector field, $p$ and each level of $s$.

The hypothesis in the question implies this one. An ordinary bounce below means a periodic orbit of the indicated type. We allow any number of different bounce families, unequal extremal values and degenerate turning points. Only the tests used in the proof have simple endpoints. We prescribe nothing about the orbits at changes of family.

**The new implication (proved here).** On just one irrational torus, these bounce tests force the strength in Boozer angles to have the form
$$
f(\vartheta,\varphi)=b(M\vartheta-N\varphi),\qquad
\gcd(|M|,|N|)=1 .
$$
Here $b$ is $2\pi$-periodic and real analytic. This single-surface result needs no axis. We prove it for an abstract smooth strength analytic along each straight field line. We also prove that the needed one-dimensional analyticity follows from smooth force balance. The extension of the one-phase conclusion to intervening rational surfaces only asserts a smooth profile there.

**Method and checkable endpoint.** The initial strategy was to recover widths by Abel inversion and use recurrence on the set of maxima. The key change was to sum the drift integrals *before* inversion on a fixed segment, with a cutoff below its endpoint values. This gives the entire distribution of strengths below the cutoff. It avoids following any lower well through a transition. Counting high crossings makes the global maxima a section. Inverse branches on opposite sides of successive maxima give a sum of two positive distances. This rules out changes of contact order within each component. After two circuits of a cycle of components, every Taylor coefficient returns to its original value. A period on one dense line then restricts the Fourier support on the torus. The endpoint is actual Euclidean rotation symmetry of the entire equilibrium.

**Status relative to earlier work.** [Cary & Shasharina (1997)](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.78.674) exhibited a nonanalytic construction at the level of the strength. BMN pp. 5889–90 and Appendix C discuss the orbit criterion and Abel inversion. [Parra et al., §2, §4 and Fig. 5](https://arxiv.org/pdf/1410.5618v2) emphasize the freedom in distinct wells. [Plunk, Landreman & Helander, §4.1](https://arxiv.org/pdf/1909.08919v1) discuss analyticity of an auxiliary mapping at a maximum. [Landreman, §4](https://arxiv.org/pdf/2609.26742v3) asks about exact omnigenity in three-dimensional equilibria. Chiba's [first](https://api.datacite.org/dois/10.5281/zenodo.25574479) and [second](https://api.datacite.org/dois/10.5281/zenodo.25586361) December 24 preprint abstracts report rigidity results for omnigenity with real-analytic data, including results for shells. I could verify those abstracts through DataCite. Zenodo denied access to the full texts. No step uses those preprints. Here the equilibrium and label can both be spatially nonanalytic. In particular the proof does not require a jointly analytic critical set in a field-line label and a longitudinal variable. We require an axis for the final geometric conclusion.

**Verification of the new implication (proved, also checked in Lean).** See [the verification record](replay/README.md) for the Lean sources. The package includes the complete proof of the surface theorem in Lean with Mathlib. A second formal statement, `Drift.filling`, starts in Euclidean space with the nested equilibrium, the pressure hypothesis and the normalized ordinary bounce means on a dense set of surfaces without closed lines. It concludes precisely `QS.IsQuasisymmetricFilling`. It checks the chart construction, magnetic time change, radial projection and integrals, including positive finite duration. It uses lemmas from the [December 25 Lean sources](https://github.com/finn-rudolph/quasisymmetry-lean/tree/0cf8fd578b51f12e71214f2035cbcd991de359fc) but has no geometric rigidity hypothesis. The translation of the guiding-centre equations to this time-average convention is in §2.

**External theorem for the last implication (computer-assisted).** [Rudolph, Theorem 1 and Definitions 1–2](https://arxiv.org/pdf/2612.38852v1) start with quasisymmetry on every surface. The preprint gives an overview and reports an AI-generated Lean proof. The author says he has not personally checked the whole proof. I checked the definitions, statements and proof entry points and recompiled the 1,190 upstream modules used in this submission. I did not repeat the full build of the external theorem. The local check of `Drift.axisymmetry` has `QS.Rigidity` as an explicit input. With the reduced replay only two external results about the shape of the axis remain as inputs. The claimed rotation conclusion relies on the cited theorem.

**Cross-check of the endpoint (proved by a second reduction).** [The alternative proof](geometry.md) uses a split by Hessian rank to reach [Zhang's Theorem A](https://arxiv.org/pdf/2612.23286v1) on a small inner solid torus. This avoids the two large axis calculations. I replayed all 38 of Zhang's exact algebra certificates. The analytical part of that theorem remains an external input. The two geometric routes share some lemmas. The alternative reduction and the further results of §7 are written proofs.

**Quantitative predictions (proved and computer-assisted).** Equation (11) gives a lower bound on the magnitude of at least one drift from two field-line profiles. [The application](application.md) proves a local drift law for deep bounces and applies it to Landreman's [sheared equilibrium](https://arxiv.org/pdf/2609.26742v3). For that example the interval certificate gives $1/10< |(e/\mu)\langle D_k\rangle|<1/2$ for two oppositely drifting families on every surface $0<k=\sqrt{2\psi}\le 1/50$ over one fixed range of energies. This application is independent of the geometric rigidity results.

## 2. Straight time and the radial drift

Fix a regular torus $S$. Denote $|B|$ by $f$, $B/f$ by $b_0$, and the Euclidean volume form by $\Omega$. On $S$ consider the coframe
$$
\beta=B\cdot dx,\qquad
\gamma=\frac{\nabla s\times B}{|\nabla s|^2}\cdot dx .
$$
Both forms are closed on $S$. Indeed $\operatorname{curl} B$ is tangent to $S$ since its cross product with the nonzero tangent $B$ is normal. Thus $d\beta$ restricts to zero. In a regular neighborhood $ds\wedge\gamma=-\iota_B\Omega$ with the same formula for $\gamma$. Differentiating gives $ds\wedge d\gamma=0$ by solenoidality. Independence is immediate from the dual vector fields
$$
X=\frac{B}{f^2},\qquad Y=\frac{\nabla s\times B}{f^2}.
\tag{1}
$$

For clarity, integrate the two closed forms from a base point, modulo their joint period lattice. The period vectors on a homology basis are independent. In fact their determinant, with consistent orientation, is $\int_S\beta\wedge\gamma\ne0$ by the torus cohomology pairing. Equivalently, a linear combination with zero periods would be exact and vanish at an extremum of its primitive. The integration map is a local diffeomorphism onto the period torus, hence a covering by compactness, and it maps the fundamental group onto the lattice, hence has one sheet. Normalize the basis of periods to $2\pi$ times the standard basis. These are smooth Boozer angles in Rudolph's Definition 1. In them $X,Y$ are independent constant vectors. Write $T_u z=z+uX$ in $\mathbb T^2=\mathbb R^2/(2\pi\mathbb Z)^2$. Along the field in this parameter, $d\ell=du/f$ for oriented arclength $\ell$.

On an irrational surface each forward and backward $X$-semiorbit is dense, since straightening and positive time change preserve irrational winding. Along any such line
$$
u\longmapsto f(T_u z)\quad\text{is real analytic}.
\tag{2}
$$
Indeed if $x'(t)=B(x(t))$, then $x(t)$ is analytic in magnetic time by the local argument in §8, also [Rudolph, §3.1, Lemma 1](https://arxiv.org/pdf/2612.38852v1). Hence $f(x(t))=|x'(t)|$ is analytic, and $du/dt=f(x(t))^2>0$ gives a local analytic inverse. The flows are complete on the compact surface. This reasoning does not differentiate a Boozer chart analytically.

Take magnetic moment $\mu>0$, mass $m>0$, charge $e\ne0$, and $h=E/\mu$. With $v=v_\parallel$ one has $mv^2=2\mu(h-f)$. Write $c=\operatorname{curl} b_0$. The two identities
$$
c_\perp\cdot\nabla s=c\cdot\nabla s=Yf,
\qquad
(b_0\times\nabla f)\cdot\nabla s=fYf
$$
follow by expanding $\operatorname{curl}(B/f)$ and using tangency of the current. The first-order radial velocity from BMN (9) therefore is
$$
D_s=\frac{mv^2}{ef}c_\perp\cdot\nabla s+
       \frac{\mu}{ef}(b_0\times\nabla f)\cdot\nabla s
    =\frac{\mu}{e}\Big(\frac{2h}{f}-1\Big)Yf .
\tag{3}
$$
Here the radial coordinate is $s$. Along a zeroth-order leg the positive elapsed time is $|du|/(f|v|)$. Both legs have the same drift integrand. On each bounded component $I$ of $\{u:f(T_u z)<h\}$ with simple endpoints, the bounce period is finite and positive. The zero-mean condition is precisely
$$
\int_I \frac{2h-f}{f^2\sqrt{h-f}}\,Yf\,du=0,
\tag{4}
$$
where coefficients are evaluated at $T_u z$. To recover the time average, divide the integral on the left of (4) by the positive number $\int_I du/(f\sqrt{h-f})$ and multiply by $\mu/e$. This equals the physical mean. The common factor $2\sqrt{m/(2\mu)}$ from the two legs cancels. The denominator and numerator converge since $f$ stays positive and $h-f$ vanishes linearly at each end.

On a simple bounce family $J=2\sqrt{2\mu/m}\int_I\sqrt{h-f}\,du/f$. Under translation along $Y$ its derivative equals $-\sqrt{2\mu/m}$ times (4)'s left side. Indeed $-2\partial_f(\sqrt{h-f}/f)$ is the kernel multiplying $Yf$. The endpoints contribute zero and differentiation is justified by simple-root factorization as in §7, or by truncating a distance $\delta$ from both ends with boundary and derivative-tail errors $O(\sqrt\delta)$. Thus the test fixes $J$ within each connected ordinary family separately.

For the precise correspondence with orbit tests, a leg on the field line with $\dot u=f v$ and $v=\pm\sqrt{2\mu(h-f)/m}$ solves the zeroth-order equations in the open interval. At a simple endpoint, $m\dot v=-\mu f Xf\ne0$. Smooth uniqueness of the equations in position and signed velocity joins it to the reversed leg. This gives a periodic orbit for every such interval. The normalized mean in the verification record uses the first expression in (3) times $e/\mu$, before reducing it to (4).

## 3. Distribution of field strengths on a segment

**Surface theorem (proved in §§3–5).** Let $X,Y$ be independent constant vectors on the two-torus with $X$ of irrational slope. Let $f>0$ be smooth, satisfy (2) on each line and satisfy (4) for each ordinary bounce. Then $f$ is a real-analytic function of one primitive integer phase.

For constant $f$ take $(M,N)=(1,0)$ and a constant profile. Henceforth assume $f$ nonconstant. Then no line profile is constant by density. On every compact interval the zeros of its derivative are finite by (2). Put $F=\max f$.

**Segment lemma.** Take $[a,b]$ and $H$ with $f(T_a z),f(T_b z)>H$. Under small translations $z\mapsto z+yY$ the pushforward of $du$ on $[a,b]$ by $u\mapsto f(T_u(z+yY))$, restricted to $(0,H)$, is unchanged.

To prove this, fix the translated line, writing $f$ for the profile in the formulas. For all but finitely many $h\in(0,H)$, its level crossings in $[a,b]$ are simple. Each sublevel component there is a complete bounce. Sum (4) over these components. For any $0<r<H$, integrate this zero sum against $dh/\sqrt{r-h}$ from $0$ to $r$. The inner integral for $v=f(u)<r$ is
$$
\int_v^r\frac{2h-v}{v^2\sqrt{h-v}\sqrt{r-h}}\,dh
 =\frac{\pi r}{v^2}.
\tag{5}
$$
Indeed the arcsine weight has mass $\pi$ and mean $(v+r)/2$. The same calculation with $|Yf|$ gives absolute integrability by compactness and $\min f>0$. Thus
$$
\int_{[a,b]\cap\{f<r\}}\frac{Yf}{f^2}\,du=0\qquad (0<r<H).
\tag{6}
$$
Here is a direct recovery of the distribution, even at critical cutoffs. Write $f_y(u)=f(T_u(z+yY))$ and
$$
 L(y,r)=\int_a^b (r/f_y(u)-1)_+\,du .
$$
The set $f_y=r$ is finite on the segment, including at a critical height. Smoothness and positivity on the compact torus bound the difference quotients locally in $y,r$, since positive part is Lipschitz. Differentiating under the integral therefore gives
$$
 \partial_y L=-r\int_{f_y<r}\frac{\partial_y f_y}{f_y^2}\,du=0,
 \qquad
 \partial_r L=\int_{f_y<r}\frac{du}{f_y}.
$$
Equation (6) gives the vanishing derivative at each nearby $y$. Hence $L$ is independent of $y$ for each $r\in(0,H)$. So is the sublevel length
$$
 \big|\{u\in[a,b]: f_y(u)<r\}\big|=r\partial_r L-L.
$$
These masses determine the restricted distribution. This proves the lemma.

The integration takes place on one line at a time. At a lower height the region of integration can consist of several disjoint wells. Their number may change as $h$ varies, and the argument never compares the actions of distinct wells.

**Consequence 1.** The $u$-length of an ordinary bounce at fixed height is locally constant under transverse translation of the initial point. Enlarge the bounce slightly at both ends into the region $f>h$ and choose $H$ strictly between $h$ and the smaller enlarged endpoint value. For small translations the sublevel at $h$ still has just one component in the enlarged segment, by simplicity at the ends and strict inequalities on the remaining compact pieces. Its length is the mass below $h$ in the lemma.

**Consequence 2.** The set
$$
\mathcal E=\{f(z):Xf(z)=0\}
$$
is finite below any fixed cutoff $c<F$, meaning $\mathcal E\cap(0,c]$ is finite. To see this, fix $H\in(c,F)$. Around any point with $f\le c$ take a line segment with the point in its interior and both ends above $H$, possible by density in both directions. In a small parallel family of such segments the distribution below $H$ is fixed. The critical values there can be read off from this measure $\sigma$. For $0<v<H$ they are exactly the values for which
$$
\limsup_{\delta\downarrow0}\frac{\sigma((v-\delta,v+\delta))}{\delta}=\infty .
\tag{7}
$$
At a critical point of order $d\ge2$ the numerator is at least a positive multiple of $\delta^{1/d}$ by Taylor's formula. At a regular value all preimages are simple and finite in number. Local inversion at each and compactness of the complement give $O(\delta)$, including the case of no preimage. The ends cannot contribute at $v$. Thus all nearby segments have the same finite set of critical values below $H$ as the central one. The interiors of the families cover $\{f\le c\}$ by open sets because $X,Y$ are independent. A finite subcover proves the assertion.

In particular there exist $h_n\uparrow F$ with $h_n\notin\mathcal E$, since $\mathcal E\setminus\{F\}$ is a countable union of finite sets. Every crossing of each such level on every line is simple. This conclusion did not assume any transverse structure for the critical points.

## 4. The global maxima and their return times

Let $K=\{f=F\}$. At $P\in K$, the function $u\mapsto f(T_uP)$ has an isolated maximum of finite even order at zero. Choose a small embedded rectangle with coordinates $T_u(P+yY)$, $|u|\le a$, $|y|<\eta$. At $y=0$ the profile increases up to zero and decreases after it, by (2) and a small choice of $a$. For all $y$ in the rectangle the two ends are uniformly below $F$ after reducing $\eta$.

For every sufficiently large $n$ the $h_n$-level has exactly two crossings at $y=0$. The count is locally constant in $y$ by simplicity of every crossing, compactness in $u$ and the endpoint inequalities. Hence it is two throughout the rectangle. For each $y$ the closed superlevels $\{f\ge h_n\}$ in this interval are nested nonempty compact intervals. Their intersection is a single point, since the profile has no constant interval. Its position is continuous in $y$ by compactness and uniqueness. Thus $K$ is locally a continuous graph transverse to the flow, in the sense that each nearby parallel segment in the rectangle meets it exactly once. No derivative of this graph has been used.

It follows that $K$ is a compact one-manifold without boundary, hence a finite disjoint union of circles. Every line meets $K$ in both time directions, indeed at arbitrarily late and early times. It visits the interior of such a rectangle at arbitrarily late and early times by irrational winding, and a bounded time shift inside the corresponding line segment reaches the graph. Hits along a line are isolated and finite on compact time intervals. Thus there is a next hit
$$
RP=T_{\tau(P)}P,\qquad P\in K,\qquad \tau(P)>0 .
$$
The previous hit defines the inverse.

**Gap lemma.** On each component of $K$ both the return time $\tau(P)$ and the distribution of $f$ over the gap between $P$ and $RP$, with measure $du$, are independent of $P$.

Indeed, in a strip of parallel segments through $P$ and $Q=RP$, use small disjoint time intervals about $0$ and $\tau(P)$ of the kind just constructed. On the closed middle segment $f$ is strictly below $F$, uniformly for nearby lines after shrinking the strip. Denote the times of the two maxima by $p(y),q(y)$. These maxima are consecutive, and both times are continuous.

For fixed $0<r<F$ consider the length
$$
 w(y,r)=\big|\{p(y)\le u\le q(y):f(T_u(P+yY))<r\}\big| .
$$
It is locally constant in $y$. In fact at any $y_0$ freeze the endpoints at $p(y_0),q(y_0)$ and take $r<H<F$. On nearby lines the short segments between the frozen and moving endpoints lie entirely above $H$ by continuity. Hence the length is the same with frozen endpoints, so the segment lemma applies. This proves local constancy on $K$ for each fixed $r$, and thus constancy on each component. Letting $r\uparrow F$ gives the entire length $q(y)-p(y)$ by monotone convergence since only the endpoints have strength $F$. This proves the lemma.

Now $R$ acts on each component by translation through a fixed vector. It is a continuous bijection of $K$ and hence a homeomorphism, permuting the finitely many components. Fix a component $C$ in a cycle of length $k$. There is a number $L>0$, the sum of the $k$ successive return times, such that $R^k P=T_LP$ on $C$. We will prove that $2L$ is a period of the strength along a line. We do not need to identify the shapes or windings of the components.

## 5. Contact orders and the two inverse branches

For each $P\in K$ denote the order of $F-f(T_uP)$ at $0$ by $d(P)$. At this point write
$$
F-f(T_uP)=u^{d(P)}a_P(u),\qquad a_P(0)>0 .
$$
Here $d(P)$ is finite and even, and $a_P$ is real analytic near zero. The analytic map $u\mapsto u a_P(u)^{1/d(P)}$ has a positive derivative at zero. Denote its analytic inverse by
$$
g_P(z)=\sum_{j\ge1} c_j(P)z^j,\qquad c_1(P)>0 .
$$
For fixed $d$ and $j$ the coefficient $c_j(P)$ is continuous on the set $d(P)=d$. In fact expansion of the positive root and series inversion express it by finitely many $X$-derivatives of $f$ and division by nonzero leading factors.

At height $F-\epsilon$ the two signed time offsets from $P$ are $g_P(\pm\epsilon^{1/d(P)})$. Put $Q=RP$. For sufficiently small positive $\epsilon$ the sublevel in the gap is a single interval. Indeed $f<F$ on the compact middle piece, and on either side near the ends we have the inverse branches just described. The deficit of this sublevel length from $\tau(P)$ consequently has the germ
$$
D_P(\epsilon)=g_P(\epsilon^{1/d(P)})
             -g_Q(-\epsilon^{1/d(Q)}).
\tag{8}
$$
Each of the two distances being added has positive leading coefficient. The gap lemma gives identical values of (8) for any two points $P,P'$ on the same component at every sufficiently small $\epsilon>0$. The smallness required can depend on the four inverse branches.

The order $d$ is upper semicontinuous on $K$. Near $P$ the $d(P)$-th longitudinal derivative remains nonzero, so $d(P')\le d(P)$. Thus $d$ is bounded by compactness. Choose a common positive multiple $D_0$ of all orders and write $m(P)=D_0/d(P)$. Substitute $\epsilon=t^{D_0}$ for $t>0$. The deficit now has the analytic germ
$$
 g_P(t^{m(P)})-g_{RP}(-t^{m(RP)}) .
$$
By the identity theorem every coefficient of this germ is constant on each component. This uses no uniform radius of convergence in $P$.

**The possible changes of order.** Consider the two sides at $P$ and $Q=RP$. On each side the first exponent $m$ can only increase nearby. The coefficient at every fixed power is continuous on a stratum of constant $m$. To see that both exponents must be locally constant, work within the component of $P$, which is open in $K$.

Start with a side of smaller or equal first exponent, say $m(P)\le m(Q)$. At power $t^{m(P)}$ the first side contributes a strictly positive coefficient. The second side contributes either zero or a positive leading coefficient, and this contribution is upper semicontinuous at $P$. Indeed if the second exponent is larger it stays larger. In case of equality the second contribution varies continuously while its exponent stays fixed, and is zero if the exponent increases. Thus the second contribution stays strictly below the prescribed sum in a neighborhood. The first contribution cannot vanish there. Hence $m(P)$ stays fixed. Now the first side's coefficient at power $t^{m(Q)}$ is continuous. By the same sum argument the second side's positive leading term cannot disappear either. This proves local constancy of both orders, hence constancy on each component. Neighboring components may still have different orders.

**After two circuits every coefficient returns.** Write $C_i=R^i C$, $i$ modulo $k$, and denote the first exponents there by $m_i$. For positive integer $j$ define on $C_i$
$$
 A_j(P)=
 \begin{cases}
 c_{j/m_i}(P)& m_i\mid j,\\
 0&\text{otherwise}.
 \end{cases}
$$
This is continuous. The coefficient at power $t^j$ gives
$$
 A_j(P)-\sigma_{i+1} A_j(RP)=K_i(j),\qquad P\in C_i,
 \tag{9}
$$
where $K_i(j)$ is constant and $\sigma_i=(-1)^{\lfloor j/m_i\rfloor}$. When $m_i\nmid j$ the sign is immaterial. Each step is an affine isometry of the real coefficient line. After two full circuits the slope is $+1$, so $A_j(R^{2k}P)=A_j(P)+c$ on $C$ for a constant $c$. Boundedness on the compact circle under iteration gives $c=0$. This works for every coefficient, with the same return map $R^{2k}$.

**One exact period is enough.** Take just one $P\in C$. We have $d(P)=d(T_{2L}P)$ and $g_P=g_{T_{2L}P}$ as analytic germs. Inverting, the two profiles $f(T_uP)$ and $f(T_{u+2L}P)$ agree for small $u$. By (2) they agree on all of $\mathbb R$. Since the line through $P$ is dense and $f$ continuous, $f(T_{2L}z)=f(z)$ on the whole torus.

Each angular Fourier mode $m\in\mathbb Z^2$ with $\widehat f(m)\ne0$ therefore satisfies
$$
 2L\,m\cdot X\in 2\pi\mathbb Z .
$$
Two linearly independent such modes would put $(L/\pi)X$ in $\mathbb Q^2$, impossible by irrationality. Since $f$ is nonconstant there is a nonzero mode. All modes lie on its line, hence are integer multiples of a primitive covector $(M,-N)$. Absolute convergence gives $f=b(M\vartheta-N\varphi)$ with a smooth periodic $b$. Along any one line the phase travels with nonzero constant speed $M X_1-N X_2$, so $b$ is real analytic by (2). This proves the surface theorem.

**A direct alternative to Fourier analysis (proved, used in Lean).** In angles measured in turns, lift $f$ to $\mathbb R^2$. The positive period along $X$ gives infinitely many distinct period vectors modulo $\mathbb Z^2$ by irrationality. Choose a converging subsequence of representatives in $[0,1]^2$. Successive differences $p_j$ are nonzero periods tending to zero. Pass to a subsequence with $p_j/\|p_j\|\to w$. For every real $t$, the periods $\lfloor t/\|p_j\|\rfloor p_j$ converge to $tw$, so the entire line $\mathbb R w$ consists of periods. Thus $f(z)=g(a z_1+b z_2)$ for a nonzero linear form annihilating $w$. Take $g$ by restricting $f$ to a linear right inverse. Both $a,b$ are periods of $g$. Their additive span cannot be dense since $g$ is continuous and nonconstant. It has a generator $c\ne0$, so $(a,b)=c(m,n)$ for a coprime integer pair. Then $g(c\,\cdot)$ is the desired profile of period one. Its analyticity follows along $X$ as before.

## 6. Rational limits and the rotation theorem

Around any attained label $t_0$, flow $S_{t_0}$ by $\nabla s/|\nabla s|^2$ to identify nearby tori smoothly. The flow exists for a common small interval by compactness. Its image in each nearby level is open and compact, hence the full level by connectedness. Transport the homology basis and base point by this flow. The coframe in §2, its periods and the normalized integral coordinates now vary smoothly. For the last assertion integrate locally along paths varying smoothly in the fixed reference torus, with the constant lattice ambiguity removed modulo $2\pi$. Smoothness of the inverses follows from the inverse function theorem. This construction is local in label and makes no division by a rotational transform or a pressure derivative.

Let $\widehat f_t(m)$ denote angular Fourier coefficients in this family, $m\in\mathbb Z^2$. For each two noncollinear vectors $m,n$,
$$
\widehat f_t(m)\widehat f_t(n)=0
$$
on the dense set of tested irrational surfaces by the surface theorem, so also at $t_0$ by continuity. If the limit is nonconstant, choose a nonzero Fourier mode there. All other nonzero modes lie on its line and are integer multiples of a primitive vector. This gives the desired smooth periodic profile by Fourier expansion, or by completing the primitive vector to a unimodular matrix and using the first angular variable. If the limit is constant choose $(M,N)=(1,0)$. No common helicity or nonzero lower bound on an amplitude was assumed.

Equivalently, in the preceding direct proof the property of having a line of periods is closed under these limits. Take a converging subsequence of unit directions and pass to the limit in the invariance identity at each point and each translation time. A constant profile admits any direction. This proves the same conclusion without selecting any modes. The proof up to here works also in a regular band without a core.

We now have surfacewise quasisymmetry on **every** regular torus. Here is the precise application of [Rudolph, Theorem 1](https://arxiv.org/pdf/2612.38852v1).

* The given embedding lifted in the circle coordinate provides the smooth open solid torus parametrization. The closed axis admits a parametrization by $B$ with its minimal positive period because $B$ is smooth and nonzero on that circle.
* The equilibrium pressure in that theorem is $\mathcal P$. The stipulated small-label, enclosing, compactness and shrinking hypotheses give the corresponding flux label conditions on $U\setminus\Gamma$. No extension of the label across $\Gamma$ is needed.
* The inverse angles from §2, lifted to $\mathbb R^2$, give the required immersion with exactly the $2\pi\mathbb Z^2$ identifications. Both required one-forms have constant coefficients. In particular the second evaluates on $w$ as $\nabla s\cdot(B\times w)/|\nabla s|^2$. The phase and smooth profile just obtained are allowed to depend on the individual torus.

These are the fields of [IsQuasisymmetricFilling](https://github.com/finn-rudolph/quasisymmetry-lean/blob/0cf8fd578b51f12e71214f2035cbcd991de359fc/QS/Defs/QuasisymmetricFilling.lean), with [IsJointChart](https://github.com/finn-rudolph/quasisymmetry-lean/blob/0cf8fd578b51f12e71214f2035cbcd991de359fc/QS/Defs/LeafAngles.lean). The first two conclusions of [QS.Rigidity](https://github.com/finn-rudolph/quasisymmetry-lean/blob/0cf8fd578b51f12e71214f2035cbcd991de359fc/QS/Statements/Rigidity.lean) give the circle and a common spatial rotation group preserving $U$, $B$ and every level. The pressure is therefore invariant too, by continuity at the axis. This finishes Theorem 1.

## 7. Which orbits detect a failure of omnigenity?

**Exact all-orbit criterion (proved).** Under the hypotheses on geometry, equilibrium and winding, the all-orbit zero-drift condition is equivalent to the following two requirements together.

1. There is a common spatial rotation group preserving $U,B$ and all the tori.
2. On every regular torus, the component of the field in the meridional plane is nowhere zero.

For necessity of the first use Theorem 1. Given the first requirement, let $K$ generate the rotations at unit angular speed. No regular torus meets the rotation axis. At a fixed point the invariant tangent plane would be perpendicular to the axis, while the invariant nonzero vector $B$ would be parallel to the axis, contradicting tangency. On each torus the two closed forms of §2 are rotation invariant, so Cartan's formula gives constants $A=\beta(K)$ and $a=\gamma(K)$ there. Thus
$$
 K=A X + a Y,\qquad B\times K=a\nabla s,\qquad Kf=0 .
$$
The second requirement is exactly $a\ne0$ on each level. In this case $Yf=-(A/a)Xf$. The zeroth-order equations $\dot x=vB/f$, $m\dot v=-\mu f Xf$ give the bounded primitive
$$
 D_s=\frac{m A}{e a}\frac{d}{dt}\left(\frac{v}{f}\right),
 \qquad
 \frac{d}{dt}\left(\frac{v}{f}\right)
 =-\left(\frac{\mu}{m}+\frac{v^2}{f}\right)Xf .
$$
This uses the first expression in (3) and also covers $\mu=0$. Energy conservation and the positive minimum of $f$ bound $v/f$ on the entire orbit. Thus even for a nonperiodic or marginal orbit the time average exists and vanishes.

If $a=0$ on a level, then $B$ is purely toroidal there and $f=|A|/|K|$ is nonconstant. Indeed a compact embedded torus cannot be contained in the cylinder $|K|=\mathrm{const}>0$, since it would be open and closed in that cylinder. Now $Xf=0$ and $Yf\ne0$ somewhere. Since $[X,Y]=0$, $Yf$ too is constant along each field line. A passing orbit through such a point with $\mu>0$ and $h>\max f$ has constant nonzero drift by (3). This proves the criterion. It does not require deciding whether a purely toroidal level can occur in this class.

**Exact example on the allowed side (proved).** To check nonvacuity, use cylindrical coordinates $(R,\phi,Z)$, $R>0$, with unit azimuthal vector $e_\phi$. Set
$$
 s=(R^2-1)^2+Z^2,\quad U=\{s<1/8\},\quad I(s)=\sqrt{1-4s},
 \qquad
 B=\frac{\nabla s\times e_\phi + I e_\phi}{R},\quad
 \mathcal P=2-8s .
$$
The coordinates $(R^2-1,Z,\phi)$ identify $U$ with a disk times a circle with core $s=0$ and all the required sublevel properties. The field is nonzero, tangent to the levels and toroidal on the core. In cylindrical components $B=(-s_Z,I,s_R)/R$. Direct differentiation gives zero divergence and
$$
 (\operatorname{curl}B)\times B
 =-\frac{s_{RR}-s_R/R+s_{ZZ}+I I'}{R^2}\nabla s
 =-8\nabla s,
$$
since $s_{RR}-s_R/R+s_{ZZ}=8R^2+2$ and $I I'=-2$. Here $a=-1$. On any positive level set $R^2-1=\sqrt{s}\cos\theta$, $Z=\sqrt{s}\sin\theta$. In magnetic time,
$$
 \dot\theta=4,\qquad \dot\phi=I/(1+\sqrt{s}\cos\theta).
$$
The toroidal turns per poloidal turn equal $\sqrt{1-4s}/(4\sqrt{1-s})$, by the elementary integral obtained with $\tan(\theta/2)$. This is strictly decreasing, so irrational winding is dense. The criterion proves zero drift on every orbit. This example is only an illustration of the criterion.

**Opposite signs in the absence of symmetry (proved).** Under the geometric and equilibrium assumptions of the question, including dense irrational transform, if $B$ lacks every continuous rotation symmetry, then some open interval of labels and some open interval of ratios $h=E/\mu$ have the following property. For each label and ratio in their product there are open families of ordinary bounces with strictly positive and with strictly negative mean radial drift, at fixed $e\ne0$, $m,\mu>0$.

By Theorem 1 some irrational torus has an ordinary bounce with nonzero mean. This persists with its sign under small changes of $h$, surface and transverse starting point. Indeed the two simple endpoints $a,b$ vary smoothly and strict interior inequality persists. Factoring
$$
h-f(T_u z)=(u-a)(b-u)W(u)
$$
on the segment gives a smoothly parameter-dependent positive $W$, up to the ends by simple division. The substitution $u=a+(b-a)\sin^2 t$, $0\le t\le\pi/2$, removes both integrable singularities from period and drift integrals.

On that same irrational surface choose such a nearby $h$ a regular value of $f$ on the torus by Sard's theorem. Here $\min f<h<\max f$ by simplicity. Use flat angular area $dz$ and set
$$
G(z)=\mathbf 1_{f<h}\,\frac{2h-f}{f^2\sqrt{h-f}}Yf,
$$
taking the expression to be zero outside $f<h$. This is integrable because $h$ is regular. Its area integral is zero since it is the weak derivative $-2Y(\sqrt{(h-f)_+}/f)$. Equivalently integrate that derivative over $f<h-\delta$ and let $\delta$ decrease to zero. The boundary term is $O(\sqrt\delta)$ since nearby level lengths are bounded by regularity.

Decompose $f<h$ into line segments starting at the entering crossings $\Sigma=\{f=h,\ Xf<0\}$. Almost every point belongs to an ordinary such segment. Indeed every line reaches $f>h$ in both directions. The saturation of the tangency set is null by Sard applied to $(z,u)\mapsto T_u z$ on $\{f=h\}\times\mathbb R$, whose differential has rank less than two whenever $Xf(z)=0$. For entering points with simple next exit let $l(z)$ be its time. The map $(z,u)\mapsto T_u z$, $0<u<l(z)$, is injective by the unique last entry and has area Jacobian $|X\cdot\nu(z)|$ with respect to arclength $d\sigma$ on the level and $du$, where $\nu$ is the angular unit normal. Hence
$$
0=\int G\,dz=
\int_{\Sigma_{\rm reg}}|X\cdot\nu(z)|
\left(\int_0^{l(z)} G(T_u z)\,du\right)d\sigma(z).
\tag{10}
$$
Here $\Sigma_{\rm reg}$ denotes the indicated entries with simple exit. The weight is positive. One open set of entries has strictly signed inner integral, so there must be an entry of opposite sign. Equation (3) converts these to opposite bounce drifts with the same fixed charge. The two continuations persist on a common open rectangle by the smooth dependence above. This proves the corollary. It gives no uniform magnitude bound or long-time loss rate.

**A lower bound from two field-line segments (proved).** Here is a way to certify a nonzero bounce drift using strengths and the straight parameter $u$, without differentiating the measured profiles or identifying wells. Work on an irrational torus in the coordinates of §2. Take $a<b$, $y_0<y_1$ and $r>0$ with
$$
f_y(a), f_y(b)>r\qquad (y_0\le y\le y_1),\qquad
f_y(u)=f(T_u(z+yY)).
$$
Compute from the two outer profiles
$$
S(y)=\int_a^b \max\{1,r/f_y(u)\}\,du,\qquad
\Delta=\log\frac{S(y_1)}{S(y_0)} .
$$
If $\Delta\ne0$, some ordinary bounce $I\subset(a,b)$ on an intermediate line at some $0<h<r$ satisfies
$$
-\operatorname{sgn}(\Delta)\,\frac e\mu\langle D_s\rangle_I
\ \ge\ \frac{r\,|\Delta|}{y_1-y_0}.
\tag{11}
$$
In particular the physical magnitude has the lower bound on the right multiplied by $\mu/|e|$. Every nonaxisymmetric equilibrium in Theorem 1's geometric class with dense irrational winding has a choice of these data giving a strictly positive bound.

To prove the estimate, the strength must be nonconstant if $\Delta\ne0$. At fixed $y$ let $W_I=\int_I du/(f_y\sqrt{h-f_y})$ and $d_I=(e/\mu)\langle D_s\rangle_I$. Sum over the complete components at each regular height $h$ in the segment. By §2 and (5), now keeping the drift terms, we have
$$
\begin{aligned}
-S'(y)&=\frac1\pi\int_0^r \frac{\sum_I W_I d_I}{\sqrt{r-h}}\,dh,\\
\int_{[a,b]\cap\{f_y<r\}}\frac{du}{f_y}
&=\frac1\pi\int_0^r \frac{\sum_I W_I}{\sqrt{r-h}}\,dh
\ \le\ S(y)/r .
\end{aligned}
$$
The first identity uses $S=(b-a)+L(y,r)$ with exactly the differentiation and absolute integrability justifications of §3. The second uses the mass $\pi$ of the same arcsine kernel. Apply the mean value theorem to $\log S$. At the resulting intermediate line the total weight is positive since the first integral is nonzero. The weighted average of $-\operatorname{sgn}(\Delta)d_I$ is at least the right side of (11), so some ordinary bounce attains at least that bound.

Finally, if all such differences vanish on a given irrational torus, $L(y,r)$ is locally independent of $y$ for every segment and admissible cutoff. Differentiating in $r$ as in §3 gives the full segment lemma. The rest of §§3–5 forces one phase. Conversely, for a nonconstant single phase, $Yf$ is a constant multiple of $Xf$ by irrationality. Thus (4) holds by integrating the derivative of $\sqrt{h-f}/f$ between the endpoints. This forces all differences to vanish by §3, also immediate for constant strength. Hence the test detects every failure of the one-phase property on an irrational surface. If there were no such failure on any irrational surface, §6 would give rotation symmetry. This proves the existence assertion.

## 8. Local analyticity in magnetic time

**Known lemma, proof included.** This is the trajectory part of Rudolph's Lemma 1. The following local proof uses the same Taylor recurrences as [MagneticTimeRecurrence](https://github.com/finn-rudolph/quasisymmetry-lean/blob/0cf8fd578b51f12e71214f2035cbcd991de359fc/QS/Proofs/MagneticTimeRecurrence.lean). It uses no boundary condition.

Let $\Phi_t$ be the smooth local flow of $B$ and put
$$
a_0(x)=x,\qquad a_n=\frac{(B\cdot\nabla)^{n-1}B}{n!}\quad(n\ge1),
\qquad U_n=Da_n .
$$
These are Taylor coefficients at time zero of $\Phi_t$ and $D\Phi_t$, with $U_0=I$, and $n a_n=U_{n-1}B$. We use jets of finite order until convergence has been proved.

The identities controlling divergence and curl are
$$
\det D\Phi_t=1,\qquad
\operatorname{skew}\big((D\Phi_t)^T\partial_t D\Phi_t\big)
=\operatorname{skew}(DB).
\tag{12}
$$
The first follows from zero divergence. For the second, writing $\alpha=B\cdot dx$ in space, $\iota_B d\alpha=((\operatorname{curl}B)\times B)\cdot dx=d\mathcal P$. Thus $\mathcal L_B d\alpha=0$. Pullback by $\Phi_t$ preserves $d\alpha$, giving the matrix identity since $\partial_tD\Phi_t=DB(\Phi_t)D\Phi_t$. Here $\operatorname{skew} A=(A-A^T)/2$.

On concentric balls $B_r$ with $R/2\le r<R$ and $\overline{B_R}\subset U$, use $\|\cdot\|_r=\|\cdot\|_{H^2(B_r)}$. This is a multiplication algebra and controls the supremum in dimension three, with uniform constants by rescaling. Set $A_n(r)=\|U_n\|_r$. Throughout, $C$ can change but is independent of $n,r$. For $n\ge2$, (12) gives
$$
 \|\operatorname{div} a_n\|_r+\|\operatorname{curl} a_n\|_r
 \le C\left(\sum_{i+j=n}A_i(r)A_j(r)
           +\sum_{i+j+l=n}A_i(r)A_j(r)A_l(r)\right),
\tag{13}
$$
with only positive summation indices. Indeed the degree $n$ determinant coefficient is $\operatorname{tr}U_n$ plus quadratic and cubic products with fixed numerical coefficients. The degree $n-1$ skew identity is
$$
 n\operatorname{skew} U_n
 =-\sum_{i+j=n} j\operatorname{skew}(U_i^T U_j),
$$
and $j/n\le1$.

For $r<r'<R$ the interior estimate
$$
 \|Da\|_r\le C\big(\|\operatorname{div}a\|_{r'}+
 \|\operatorname{curl}a\|_{r'}+(r'-r)^{-1}\|a\|_{r'}\big)
\tag{14}
$$
follows by applying $\|Dw\|_2^2=\|\operatorname{div} w\|_2^2+\|\operatorname{curl} w\|_2^2$ in whole-space $L^2$ to each derivative of $a$ of order zero through two multiplied **after** differentiation by a cutoff. The cutoff equals one on $B_r$, vanishes outside $B_{r'}$ and has gradient bounded by $C/(r'-r)$. The identity follows by integration by parts.

Let $b_n=\sup_{R/2\le r<R}(R-r)^n A_n(r)$ for $n\ge1$. Each is finite by smoothness. Use (14) with $r'=r+(R-r)/n$ for $a_n$ and bound $\|a_n\|_{r'}$ by $C A_{n-1}(r')/n$ using the recurrence and the fixed $H^2$ norm of $B$. Multiplying by $(R-r)^n$ cancels the cutoff loss. Since $(1-1/n)^{-n}\le4$, (13) gives
$$
 b_n\le C\left(b_{n-1}+\sum_{i+j=n} b_i b_j+
                       \sum_{i+j+l=n} b_i b_j b_l\right).
$$
The Taylor coefficients of the solution near zero to
$$
 w=b_1 z+C(zw+w^2+w^3),\qquad w(0)=0
$$
are nonnegative and dominate $b_n$ by induction. That solution is analytic by the implicit function theorem. Thus $b_n$ grows at most exponentially. Taking $r=R/2$, the recurrence for $a_n$ and Sobolev embedding give $\sup_{B_{R/2}}|a_n|\le C_0 C_1^n$ with fixed constants. Along a trajectory $x(t)$ one has $x^{(n)}(t)=n!a_n(x(t))$. Taylor's remainder estimate now gives local real analyticity at every interior time by centering the ball at that point. This proves (2).

## 9. Scope and what remains open

**Proved within the stated assumptions.** No equilibrium of the requested nonaxisymmetric kind passes the orbit tests. The main proof uses one specialized external theorem for the final geometric step. Its full machine verification on a sufficiently large system would be the most useful independent check of the endpoint. The alternative proof handles the same step, using another theorem for the shape of the axis in the case of positive Hessian rank.

**Open beyond this result.** Equation (11) uses the observed profiles. A bound in terms of the distance of the full spatial field from rotation symmetry remains open. Finite regularity, shells without an axis for smooth data, intervals with only rational winding, and non-scalar pressure are outside the conclusion. A natural next question is whether small, uniformly controlled errors in (4) give stability of the high-level widths in (8). A first target would fix a lower bound on the leading coefficient at each maximum and a uniform radius of analyticity along the lines. The exact proof uses qualitative analytic continuation and irrational recurrence, so any such estimate would require additional work.
