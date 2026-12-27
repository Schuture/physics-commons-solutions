# PC-011433 · A physical-time obstruction to exponential mixing in drive-belt stadia and related circular-arc billiards

**Partial result.** For the flow in a drive-belt stadium, some fixed smooth pairs have correlations that fail every exponential and stretched-exponential bound. Section 2 gives a direct proof for drive-belts and related tables with a circular focusing arc longer than a semicircle and its disk inside the table. This answers the question negatively for these focusing examples in [Demers and Liverani, §8.7, Problem 8.11](https://arxiv.org/pdf/2606.10155#page=41). The straight-stadium obstruction is known. Section 3 gives an alternative elementary proof. We leave exponential mixing for dispersing corners, cusps and Bunimovich flowers open.

Let $Q$ be a bounded planar table including its boundary. Write $\Omega^\circ=\operatorname{int}Q\times S^1$, $p=(\cos\theta,\sin\theta)$ and $\Phi^t$ for the unit-speed specular flow. We assume the flow is defined almost everywhere and preserves normalized Liouville measure. The correlation at physical time $t$ is computed using

$$
 d\mu=\frac{dq\,d\theta}{2\pi |Q|},\qquad
 C_{f,g}(t)=\int f\,(g\circ\Phi^t)\,d\mu-\int f\,d\mu\int g\,d\mu .
$$

The negative result already holds for real $f,g\in C_c^\infty(\Omega^\circ)$. Such functions vanish near collisions and satisfy the reflection identification. Subtracting means leaves correlations unchanged.

## 1. What was known

### 1.1. Straight Bunimovich stadia — a fixed-observable result

[Bálint, Butterley and Melbourne (BBM), arXiv:1710.02671, §§9.3–9.4](https://arxiv.org/pdf/1710.02671#page=51) treat straight stadia as well as Lorentz flows. Their stadium has two equal semicircles joined by parallel segments. There are two separate conclusions.

* [Theorem 9.13](https://arxiv.org/pdf/1710.02671#page=55) gives $C_{v,w}(t)=O(1/t)$. In their notation, for $0<\eta\le1$ some $m\ge1$ suffices for $v\in C^\eta\cap C^{0,\eta}$ and $w\in C^{\eta,m}$. This asks for Hölder regularity of $v$ also along the flow and of the flow derivatives of $w$ through order $m$. See also [Bálint and Melbourne (BM), §3.3, Theorem 3.4](https://arxiv.org/pdf/0805.3048#page=11).
* [Proposition 9.14 and its application in §9.4](https://arxiv.org/pdf/1710.02671#page=56) exclude $C_{v,v}(t)=o(1/t)$ for **typical fixed Hölder observables**. This is an autocorrelation statement. It gives neither a positive lower bound at every large time nor an asymptotic for every pair.

The input to the fixed-observable obstruction is the flow limit theorem of [Bálint and Gouëzel (BG), arXiv:math/0502453, Corollary 1.4(1)](https://arxiv.org/pdf/math/0502453#page=5). Let $v$ be centered. In the rectangle $[0,\ell]\times[-R,R]$ between the semicircles, average $v$ along vertical trajectories traveling in both directions. With the normalization in the arXiv version, rescaled from $R=1$, this average is

$$
 J_v=\frac{1}{4R\ell}\int_0^\ell\int_{-R}^R
 \big[v((x,y),(0,1))+v((x,y),(0,-1))\big]\,dy\,dx .
$$

BBM cite [Corollary 1.6(1) in the later text](https://math.bme.hu/~pet/pub/stadium11.pdf#page=5), where the integral is scaled by an extra factor of two for $R=1$. Only its nonvanishing matters here. For $J_v\ne0$, BG give convergence in distribution of
$V_T/\sqrt{T\log T}$, where $V_T=\int_0^T v\circ\Phi^u\,du$, to a nondegenerate normal law. Here “typical” means $J_v\ne0$. Since $J$ is continuous in the sup norm and nontrivial, its kernel is a proper closed hyperplane among centered Hölder observables. For example, center a nonnegative, nonzero smooth interior bump supported away from vertical velocities. Its average on the bouncing-ball family becomes the negative of its original space mean.

By invariance and Fubini,

$$
 \|V_T\|_2^2=2\int_0^T(T-u)\,C_{v,v}(u)\,du .
$$

If $C_{v,v}(u)=o(1/u)$, split at a fixed $U$ beyond which $|C_{v,v}(u)|\le\varepsilon/u$. The two parts are bounded in absolute value by $O_U(T)$ and $2\varepsilon T\log(T/U)$. Thus $\|V_T\|_2^2=o(T\log T)$, forcing the normalized integral to converge to zero in probability, contrary to BG. In particular, the known obstruction already applies to fixed smooth examples. The elementary comparison in §3 only recovers the obstruction to fast mixing.

### 1.2. Drive-belt collision maps and the elapsed-time question

[Mohr and Zhang, arXiv:1709.00528, §6.2.2, Theorem 21, equation (85)](https://arxiv.org/pdf/1709.00528#page=30) already give a nonstandard central limit theorem for the skewed (drive-belt) **collision map** $T$. For a centered map observable $f$ satisfying their regularity assumptions, including Hölder continuity near the two-periodic diameter family, the sums $\sum_{k=0}^{n-1} f\circ T^k$ have a nondegenerate Gaussian limit after scaling by $\sqrt{n\log n}$ when $I_f\ne0$. In [their unit-radius coordinates](https://arxiv.org/pdf/1709.00528#page=29), $\theta_0$ is the major arc angle, $r'$ measures arclength from its endpoint, and this condition reads

$$
 A=[0,\theta_0-\pi]\cup[\pi,\theta_0],\qquad
 I_f=\frac{1}{2(\theta_0-\pi)}\int_A f(r',0)\,dr'\ne0 .
$$

Here zero denotes normal incidence. For earlier correlation bounds for the maps of both types of stadia see [Chernov and Zhang, Theorem 3](https://arxiv.org/pdf/math-ph/0409022#page=6). See also [Bruin, Melbourne and Terhesiu, Example 8.1 and Proposition 8.2](https://arxiv.org/pdf/1811.07775#page=37) for the straight-stadium map.

[Mohr and Zhang's §6.2.2](https://arxiv.org/pdf/1709.00528#page=28) uses the name “drivebelt”, specifies $\theta_0\in(\pi,3\pi/2)$ and prints unit radii for both arcs. For the outer-tangent geometry of §2.1, projecting the center separation $d$ onto the common normal gives $d\cos(\pi-\phi)=R-r$. Equal radii and distinct centers would thus force $\phi=\pi/2$. We cite the map theorem under its own hypotheses. The proof below works directly for unequal radii over the full range $\pi<2\phi<2\pi$.

A map sum stops at a prescribed number of collisions. To use it for the flow one would need a suspension argument. For a flight time $h(x)$ the observable associated to a complete flight is $\int_0^{h(x)} v(\Phi^u x)\,du$. By time $t$ the number of such terms depends on the initial point, and the first or last flight may be partial. Section 2 follows a set of positive volume up to a prescribed time, including the displacement along the final chord. The periodic families themselves are familiar from [Dettmann and Georgiou, §II](https://arxiv.org/pdf/1111.7124#page=3). The question here concerns centered correlations in the closed table.

## 2. The flow in drive-belt stadia and related circular-arc tables

**Theorem 1.** Take a drive-belt stadium with $0<r<R$, common outer tangents and major-arc half-angle $\pi/2<\phi<\pi$. More generally suppose a regular circular focusing boundary arc of radius $R$ and angle $2\phi>\pi$ is part of $\partial Q$, with its closed disk contained in $Q$ and the open disk in $\operatorname{int}Q$. For a full circle one can choose a proper subarc. This includes the condition $2\phi>2\pi(1-1/s)$ for some integer $s\ge2$, since $s=2$ already suffices.

There are smooth $0\le f_m\le1$ supported in one compact subset of $\Omega^\circ$ such that, writing $\alpha=\phi-\pi/2$ and $t_m=2mR$,

$$
 C_{f_m,f_m}(t_m)\ \ge\ \frac{c_2}{2t_m},\qquad
 c_2=\frac{\alpha^2 R^3}{48\pi |Q|},\qquad
 \|f_m\|_{C^k}\le A_k t_m^k\quad(k=0,1,\ldots).
$$

The drive-belt estimate holds for every integer $m\ge1$. In the stated extension we only need the estimate for sufficiently large $m$. It precludes a uniform estimate in any fixed $C^k$ norm with rate $e^{-ct^\gamma}$, $c,\gamma>0$. There are also **fixed smooth pairs** violating all such rates, including the pair-dependent version in the problem. On the ordinary collision suspension the rapid-mixing estimate of BM Theorem 2.1 fails. These conclusions concern the indicated classes of observables. The lower bound above uses $f_m$ varying with $m$.

### 2.1. Geometry and free flight

Put the center at the origin and orient the arc $\Gamma_R$ to cover polar angles $[\pi-\phi,\pi+\phi]$. The endpoints of the vertical diameter have angular clearance at least $\alpha$ from the ends of $\Gamma_R$. The drive-belt is the convex hull of two disks, so the disk condition holds. With the small center at $(d,0)$, a common outer normal makes angle $\pi-\phi$ with the horizontal. Projection onto this normal and its tangent gives

$$
 d=\frac{R-r}{\cos(\pi-\phi)},\qquad
 L_{\rm tan}=(R-r)\tan(\pi-\phi).
$$

The two sectors and two trapezoids have total area
$|Q|=R^2\phi+r^2(\pi-\phi)+(R+r)L_{\rm tan}$.

Use coordinates $a=q\cdot p$, $L=q_1p_2-q_2p_1$, and $\theta$. Then

$$
 q=a p+L(\sin\theta,-\cos\theta),\qquad dq\,d\theta=da\,dL\,d\theta
$$

in absolute Jacobian. Write $\beta$ for the representative of $\theta-\pi/2$ modulo $\pi$ in $[-\pi/2,\pi/2)$. This folds the two near-vertical orientations together.

First evolve in the **full disk**. Free flight preserves $L$, and reflection adds a radial impulse, preserving $L$ again. Set

$$
 h_L=\sqrt{R^2-L^2},\qquad D(L)=2h_L,\qquad \psi(L)=\arcsin(L/R).
$$

The coordinate $a$ travels at unit speed from $-h_L$ to $h_L$ and jumps back to $-h_L$ at reflection. Thus, starting at $a_0$ and away from a terminal collision,

$$
 k(t)=\left\lfloor\frac{a_0+h_L+t}{D(L)}\right\rfloor,\qquad
 a(t)=a_0+t-k(t)D(L).
$$

At the forward impact $q=h_Lp+L(\sin\theta,-\cos\theta)$ has polar angle $\theta-\psi$. Reflection changes $\theta$ by $\pi-2\psi$ modulo $2\pi$. Consequently the $k$th impact has polar angle

$$
 \theta_0+(k-1)(\pi-2\psi)-\psi,\qquad k=1,2,\ldots .
$$

Whenever all these impacts are in the relative interior of $\Gamma_R$, all intervening open chords lie in $\operatorname{int}Q$ by the disk condition. Induction at the impacts then identifies the disk trajectory with the actual trajectory up to the prescribed time.

### 2.2. A returning set and its centered correlation

Take smooth cutoffs $0\le\chi_i\le1$, equal to one on $[-1/2,1/2]$, with $\chi_1,\chi_2$ supported in $[-3/4,3/4]$ and $\chi_3$ supported in $[-1,1]$. One explicit choice used in the code, for outer radius $b$, is the ratio
$E(1-z)/(E(z)+E(1-z))$, where $z=(|x|-1/2)/(b-1/2)$ and $E(z)=e^{-1/z}$ for $z>0$, zero otherwise. Define

$$
 c_1=\frac{\alpha R}{16},\qquad
 f_m(q,p)=\chi_1(a/R)\,\chi_2(\beta/\alpha)\,
              \chi_3\left(\frac{t_m L}{c_1R}\right).
$$

The angular cutoff vanishes near the cut of $\beta$. On the support,

$$
 |a|\le 3R/4,\qquad |\beta|\le3\alpha/4,\qquad
 |L|\le c_1R/t_m=\alpha R/(32m).
$$

Thus $|q|^2=a^2+L^2<(4R/5)^2$. This gives a common compact interior support and smoothness across the angular cut.

**Count the reflections.** On the entire support $h_L>7R/8$ and

$$
 0\le\delta_m:=t_m-mD(L)=\frac{2mL^2}{R+h_L}
 \le\frac{t_m L^2}{R^2}\le\frac{\alpha^2 R}{512m}<\frac R8 .
$$

Hence $-h_L<a_0+\delta_m<h_L$, so the disk count is exactly $m$. Since $|\psi|\le 2|L|/R\le\alpha/(16m)$, the $k$th impact for $1\le k\le m$ deviates from one of the vertical endpoints by at most

$$
 |\beta_0|+(2k-1)|\psi|\ \le\ 3\alpha/4+\alpha/8<\alpha.
$$

The disk calculation therefore applies throughout the support in the given table.

**Return of the core.** Define

$$
 K_m=\left\{|a|\le R/3,\quad |\beta|\le\alpha/4,\quad
                    |L|\le c_1 R/(2t_m)\right\}.
$$

On this set $f_m=1$, and at $t_m$ we have $|a(t_m)|\le R/3+R/8<R/2$, $|\beta(t_m)|\le\alpha/4+2m|\psi|<\alpha/2$, and unchanged $L$. Thus $f_m\circ\Phi^{t_m}=1$ on $K_m$.

**Subtract the means.** The two orientations give total angular width $\alpha$ on $K_m$ and $3\alpha$ on the support box. Hence

$$
 \mu(K_m)=\frac{(2R/3)\,\alpha\,(c_1R/t_m)}{2\pi|Q|}
           =\frac{c_2}{t_m},\qquad
 \int f_m\,d\mu\le
 \frac{(3R/2)(3\alpha)(2c_1R/t_m)}{2\pi|Q|}
           =\frac{C_1}{t_m},
 \quad C_1=\frac{9\alpha^2R^3}{32\pi|Q|}.
$$

Nonnegativity bounds the product integral below by $\mu(K_m)$. The mean correction is small even at $m=1$, since $|Q|\ge\pi R^2$ gives

$$
 \frac{2C_1^2}{c_2}=\frac{243\,\alpha^2 R^3}{32\pi |Q|}
 \ \le\ \frac{243}{128}R<2R\le t_m .
$$

Consequently

$$
 C_{f_m,f_m}(t_m)\ge \frac{c_2}{t_m}-\frac{C_1^2}{t_m^2}
                      \ge\frac{c_2}{2t_m}.
$$

### 2.3. Norms and the meaning of rapid mixing

For each fixed $k$ the chain rule gives $\|f_m\|_{C^k}\le A_k t_m^k$. Only the factor involving $L$ is rescaled with $m$. Interpolating the bounded sup norm with the Lipschitz bound gives $\|f_m\|_{C^\eta}\le A_\eta t_m^\eta$ for $0<\eta<1$. Constants throughout may depend on the fixed table and the cutoffs. A uniform correlation estimate with factor $\|f\|_{C^k}\|g\|_{C^k}e^{-ct^\gamma}$ would give $O(t_m^{2k}e^{-ct_m^\gamma})=o(1/t_m)$, a contradiction. The same argument works for Hölder norms.

For rapid mixing one must control **all fixed orders of differentiation in time with the same power of $t_m$**. Use the suspension $M^h$ over successive collisions, with $x$ a regular outgoing collision, $h(x)$ the free-flight length, and $u$ time since the collision. The base distance $d$ is from the usual arclength and angle coordinates on smooth boundary pieces. With $X$ the flow derivative, write $v_j(x,u)=(X^jf)(\Phi^u x)$. The norm in [BM §2, Theorem 2.1](https://arxiv.org/pdf/0805.3048#page=5) is

$$
 \|f\|_{m_0,\eta}=\sum_{j=0}^{m_0}\left(
 \|v_j\|_\infty+
 \sup_{\substack{x\ne y\\0\le u\le\max\{h(x),h(y)\}}}
 \frac{|v_j(x,u)-v_j(y,u)|}{d(x,y)^\eta}\right).
$$

We test the estimate itself, without assuming a particular tower construction.

In free flight $Xa=1$, $X\theta=XL=0$, so

$$
 X^j f_m=R^{-j}\chi_1^{(j)}(a/R)\chi_2(\beta/\alpha)
                       \chi_3(t_m L/(c_1R)).
$$

These formulas extend through collisions by zero near the boundary. Each derivative is uniformly bounded and has spatial and angular Lipschitz constant $O_j(t_m)$. At a common height within both flights the position and direction are $(q(x)+up(x),p(x))$. Whenever one evaluation is nonzero its preceding and following collision points are strictly inside the chosen arc, with uniform clearance from the joins and from grazing. Indeed, the adjacent endpoint angles are $\theta-\psi$ and $\theta+\pi+\psi$, and $h_L-|a|>R/8$. On this compact regular part of the base both the flight parametrization at bounded height and $h=2h_L$ are uniformly Lipschitz. For $f=f_m$ and nearby bases this gives

$$
 |v_j(x,u)-v_j(y,u)|
 \le B_j\min\{1,t_m d(x,y)\}\le B_j t_m^\eta d(x,y)^\eta .
$$

For bases separated by a fixed distance the sup bound suffices.

For clarity, BM print the height range up to $\max(h(x),h(y))$. The same estimate holds there for all sufficiently large $m$, even using suspension continuation on the shorter flight. To see this, take $H$ bounding all single flights (the diameter of $Q$ suffices). From any point in the support, the preceding $\lceil H/R\rceil+2$ disk impacts stay on the arc for large $m$. This follows from the same angular calculation backwards, since the initial margin is at least $\alpha/4$ and each angular correction is $O(1/m)$ over this fixed number of impacts. Their full chords have length $>R$. Thus any base point leading to a nonzero evaluation within time $H$ is in a compact region of regular arc collisions with a smooth next flight. If the bases are close enough, their heights differ by less than $R/8$. Between their roofs both evaluations then vanish by the distance to collisions. This argument also permits zero extension at the shorter roof.

It follows for each $m_0$ and $0<\eta<1$ that

$$
 \|f_m\|_{m_0,\eta}\le B(m_0,\eta)t_m^\eta .
$$

A bound $C\|f\|_{m_0,\eta}\|g\|_{m_0,\eta} t^{-b}$ with $b>1+2\eta$ would contradict §2.2. BM rapid mixing requires some $\eta\in(0,1)$ for which **every** integer power is available by taking a sufficiently high finite $m_0$. Already $b=3$ is impossible for each such $\eta$.

### 2.4. From the family to fixed smooth pairs

Fix a compact $K\subset\Omega^\circ$ containing all the supports, for instance $\{|q|\le4R/5\}\times S^1$. Use the Fréchet space

$$
 E_K=\{f\in C^\infty(\Omega^\circ):\operatorname{supp}f\subset K\},
 \qquad p_k(f)=\|f\|_{C^k}.
$$

It is a closed subspace of $C^\infty(\Omega^\circ)$ in the topology of smooth convergence on compact sets, with the indicated increasing seminorms. The fixed support matters for the Baire argument.

For fixed $c,\gamma>0$ put $B_m(f,g)=e^{ct_m^\gamma}C_{f,g}(t_m)$. These are continuous bilinear forms, since $|C_{f,g}(t_m)|\le 2p_0(f)p_0(g)$. For any positive integer $N$ the set

$$
 F_N=\{(f,g)\in E_K^2:\ |B_m(f,g)|\le N\ \text{for all }m\}
$$

is closed. If it contained a nonempty open set, then for some $(f_0,g_0)$, $k$ and $\epsilon>0$, all four pairs $(f_0\pm u,g_0\pm v)$ would be in $F_N$ whenever $p_k(u),p_k(v)<\epsilon$. Alternating the four evaluations gives $4B_m(u,v)$, so $|B_m(u,v)|\le N$ there. Scaling both arguments would give $|B_m(f,g)|\le 4N\epsilon^{-2}p_k(f)p_k(g)$ uniformly in $m$, contradicting §2.3. Thus each $F_N$ has empty interior.

Take the intersection of the open dense complements over $N$ and all positive rational $c,\gamma$. By Baire it is dense in $E_K^2$ and in particular nonempty. A bound for any positive real $c,\gamma$ implies one for smaller positive rationals at $t\ge1$, with a change of constant for any omitted initial times. Thus **the same fixed pair** can violate all exponential and stretched-exponential estimates, even allowing $C,c,\gamma$ to depend on that pair. The residual-set statement is in $E_K^2$ only. This argument gives no $1/t$ lower bound for a fixed drive-belt pair.

### 2.5. Other circular periodic families

The diameter already suffices for Theorem 1. For comparison with the period-three numerical check, here are the details for the other circular families in [Dettmann and Georgiou, §II](https://arxiv.org/pdf/1111.7124#page=3). Let $s\ge3$, $1\le j<s/2$, $\gcd(s,j)=1$, and $\alpha_s=\phi-\pi(1-1/s)>0$. Put

$$
 \psi_*=\pi/2-j\pi/s,\quad L_*=R\sin\psi_*,\quad
 D_*=2R\cos\psi_*,\quad N=ms,\quad T_m=ND_* .
$$

For $\theta_*=\pi/s+\psi_*$ the first ideal impact angle is $\pi/s$. Successive angles increase by $2\pi j/s$, visiting the $s$ vertices at angles $(2i+1)\pi/s$ in some order. Each has clearance at least $\alpha_s$. Use the signed angular difference $\zeta=\theta-\theta_*$ modulo $2\pi$ near zero, with just one directional window. Set

$$
 c_*=\min\left\{\frac{\alpha_s R^2\cos^2\psi_*}{16},
                   \frac{R^2\cos^2\psi_*}{12\tan\psi_*}\right\},\qquad
 f_m^{(s,j)}=\chi_1(2a/D_*)\chi_2(\zeta/\alpha_s)
                    \chi_3\big(T_m(L-L_*)/c_*\big).
$$

The support stays in a compact interior set for large $m$, since $|a|\le3D_*/8<D_*/2$ and $L\to L_*$ uniformly there. Taylor's formula at $L_*$, with $D'(L_*)=-2\tan\psi_*$ and $\psi'(L_*)=1/(R\cos\psi_*)$, gives on the support

$$
 \begin{aligned}
 |T_m-ND(L)|&\le\frac{\tan\psi_*}{R\cos\psi_*}\,c_*+O(T_m^{-1})
                \le D_*/24+O(T_m^{-1}),\\
 2N|\psi(L)-\psi_*|&\le\frac{c_*}{R^2\cos^2\psi_*}+O(T_m^{-1})
                \le\alpha_s/16+O(T_m^{-1}).
 \end{aligned}
$$

For large $m$ these are less than $D_*/12$ and $\alpha_s/8$, respectively. Since $3D_*/8+D_*/12=11D_*/24<D(L)/2$ eventually, there are exactly $N$ disk impacts. Their displacement in angle from the ideal vertices is at most $3\alpha_s/4+\alpha_s/8<\alpha_s$. After $N$ impacts the ideal direction has returned modulo $2\pi$.

On $|a|\le D_*/6$, $|\zeta|\le\alpha_s/4$, $|L-L_*|\le c_*/(2T_m)$, the cutoff equals one initially and at $T_m$. This core has measure $\alpha_sD_*c_*/(12\pi|Q|T_m)$, and the support has measure $O(T_m^{-1})$. The same mean subtraction thus gives at least half the core measure for large $m$. The arguments of §§2.3–2.4 apply since $L$ is conserved, the flight lengths tend to $D_*>0$ and a fixed number of preceding impacts also stays uniformly inside the arc. In this variant one uses more than $2H/D_*+1$ preceding impacts in the height comparison.

## 3. Straight stadium — known result, alternative elementary proof

This comparison recovers the obstruction to exponential, stretched-exponential and rapid mixing. The stronger **fixed-observable** conclusion $C_{v,v}(t)\ne o(1/t)$ for typical $v$ is the prior result in §1.1.

Use the straight stadium of §1.1 with $\ell>0$. Between the horizontal walls, reflections conserve the horizontal velocity $v=p_x$. Take $T_m=4mR$, $d_*=\ell/12$ and

$$
 F_m(q,p)=\chi_1\!\left(\frac{x-\ell/2}{\ell/2}\right)
           \chi_2(y/R)\,\chi_3(T_m v/d_*).
$$

The support is a fixed positive distance from the boundary. It starts with $|x-\ell/2|\le3\ell/8$, and the horizontal travel through time $T_m$ is at most $d_*<\ell/8$. Thus no semicircle intervenes. Unfold the vertical motion into translation at speed $\sqrt{1-v^2}$ on a circle of length $4R$. The folding map to $[-R,R]$ is 1-Lipschitz. On the core

$$
 |x-\ell/2|\le\ell/6,\qquad |y|\le R/3,\qquad |v|\le d_*/(2T_m)
$$

the horizontal shift is at most $\ell/24$. The vertical displacement after refolding is bounded by

$$
 T_m(1-\sqrt{1-v^2})=\frac{T_m v^2}{1+\sqrt{1-v^2}}
                   \le\frac{d_*^2}{4T_m}<R/6
$$

for large $m$. Hence $F_m=F_m\circ\Phi^{T_m}=1$ there. In the two angular windows the combined density in $v$ is $2/\sqrt{1-v^2}$. The core measure is at least $2\ell R d_* /(9\pi|Q|T_m)$ and the support measure is $O(1/T_m)$. Nonnegativity and mean subtraction again give a positive constant times $1/T_m$.

The chain rule gives $\|F_m\|_{C^k}=O(T_m^k)$. In free flight $X=v\partial_x+p_y\partial_y$ does not differentiate the velocity cutoff. All $X^jF_m$ vanish in a collar of the boundary and have sup norm $O_j(1)$ and Lipschitz constant $O_j(T_m)$. The preceding and following flat hits stay away from the joins for large $m$ because the horizontal velocity is $O(1/T_m)$, even for any fixed number of preceding hits. Each full flight between the flats lasts at least $2R$. The equal-height argument of §2.3 and the fixed-support argument of §2.4 now apply. This construction uses the bouncing-ball family, including $p_x=0$.

## 4. Limits of the result

### 4.1. Dispersing corners

For the finite-horizon Sinai flow on the flat two-torus with disjoint $C^3$ scatterers of strictly positive curvature, [Baladi, Demers and Liverani, Corollary 1.3 and erratum](https://arxiv.org/pdf/1506.02836#page=5) give exponential mixing for Hölder observables. In the dispersing setting with simple positive-angle corners, [De Simoi and Tóth, assumptions (A0)–(A2), Corollary 2.14](https://arxiv.org/pdf/1212.6897#page=8) give exponential correlation decay for the **collision map** under bounded horizon. The flow question with corners is left open.

A local geometric check helps explain the difference. For consecutive alternating hits near a simple corner of angle $0<\lambda<\pi$, let $\sigma_i$ be the outgoing angle from the wall tangent towards the corner, measured into the table. Let $s_i$ be the arclength from the corner and $\kappa_i$ the positive dispersing curvature of that wall. The two tangents directed away from the vertex open out from their initial angle $\lambda$ by the integrals of the curvatures. Measuring the chord against these tangents and applying reflection at its second end gives

$$
 \sigma_{i+1}-\sigma_i=\lambda+\int_0^{s_i}\kappa_i(r)\,dr
                                  +\int_0^{s_{i+1}}\kappa_{i+1}(r)\,dr .
$$

Here the neighborhood is small enough for the angles to stay on the same branch. Since $0<\sigma_i<\pi$, a sequence has at most $\lceil\pi/\lambda\rceil$ hits. There can also be at most one nearly grazing hit in a sufficiently small neighborhood. Indeed, $\sigma_{i+j}-\sigma_i$ differs from $j\lambda$ by an amount tending uniformly to zero with the neighborhood size. The finitely many possibilities $1\le j<\pi/\lambda$ have $j\lambda$ separated from both $0$ and $\pi$. If two angles were both arbitrarily close to $\{0,\pi\}$, their difference would approach one of those endpoints. Neither constraint gives a positive lower bound on the individual flight lengths, which may shrink to zero at the corner.

**Why no spectral conclusion is drawn.** For wavefronts let $d\xi$ be displacement along the velocity rotated by $\pi/2$, $d\omega$ the angular variation and $B=d\omega/d\xi$. Use arclength $r$ increasing with the table on the left. The tangent angle satisfies $d\theta_{\rm tan}=-\kappa\,dr$ on a dispersing wall. At a reflection with angle $\varphi$ to the normal, projection of the impact displacement onto the two transverse directions gives $d\xi^-=\cos\varphi\,dr$ and $d\xi^+=-\cos\varphi\,dr$. Differentiating the reflection rule gives $d\omega^+=-2\kappa\,dr-d\omega^-$. Hence $B^+-B^-=2\kappa/\cos\varphi$. For a converging wavefront with $\rho^\pm=-1/B^\pm>0$ this implies

$$
 \frac{|d\omega^+|}{|d\omega^-|}
 =\frac{\rho^-}{\rho^+}
 =\left(1+\frac{2\kappa\rho^+}{\cos\varphi}\right)^{-1}.
$$

The factor larger than one in the forward numerical test applies to a diverging wavefront with $B^->0$. Using the expanding factor in a forward stable Jacobian reverses the estimate. Local reflection identities or a parameter choice for an interpolation inequality do not establish uniform distortion and growth bounds for all cut curves. The necessary transfer-operator estimates and cancellation across mixed corner and grazing singularities are not supplied. No quasi-compactness, resonance or exponential-decay claim for corner flows is retained.

### 4.2. Cusps and short focusing arcs

BM prove rapid mixing for the [Bunimovich flowers in Theorem 3.1](https://arxiv.org/pdf/0805.3048#page=8) and [dispersing cusps in Theorem 3.2](https://arxiv.org/pdf/0805.3048#page=9). They use adapted cross-sections and require sufficiently smooth observables for the rapid-mixing estimate. In the cusp example an excursion can have many hits in bounded elapsed time. The number of hits alone cannot supply the long time interval used in §2. The flat-point and exponential profiles in the numerical checks are examples for ray tracing only. We make no extension of BM's hypotheses based on those runs.

In BM's flower geometry the focusing arcs have angle less than $\pi$, so the required pair of opposite impacts cannot fit on a single such arc. These observations give no decision on exponential or stretched-exponential decay for either class. Theorem 1 also leaves the sharp decay for fixed smooth drive-belt pairs undetermined.

## 5. Numerical checks

The analytic argument uses no fitted rate. The script [verify_billiards.py](verify_billiards.py) writes [verification_data.json](verification_data.json). Run the one-thread command in [README.md](README.md) from this folder. The checks below concern finite trajectories and the explicitly varying observables. The separate [geometry tests](test_geometry.py) include support-box vertices near both angle limits, almost equal radii and launches aimed at each wall piece.

### 5.1. Drive-belt correlation at prescribed times

Take $R=1$, $r=0.3$ and $\phi=2.5$ radians. Here $|Q|=3.2375336293$, $c_1=0.0580752296$ and the analytic lower bound on $t_m C_{f_m,f_m}(t_m)$ is $c_2/2=0.0008842732$.

**Centering and sampling.** For the specified smooth bump the two sides of each transition add to one under reversal of its parameter. Thus $\int\chi_1=\int\chi_2=5/4$ and $\int\chi_3=3/2$. With $A=\alpha c_1R^2/(\pi|Q|)$, write

$$
 M=t_m\int f_m\,d\mu=A(5/4)^2(3/2).
$$

Sample uniformly in the support box of §2.2, choosing either orientation with probability $1/2$. For $P=f_m(f_m\circ\Phi^{t_m})$ the estimate of the scaled correlation is $C_1\overline P-M^2/t_m$. Its reported standard error (SE) is $C_1$ times the sample standard deviation of $P$ divided by $\sqrt{N}$. Using the exact mean avoids having to estimate the covariance of two sample averages. The code also records the sampled mean as a check.

**Deterministic check.** With $\chi=\chi_1=\chi_2$, put $J(v)=\int_{\mathbb R}\chi(x)\chi(x+v)\,dx$. Set $z=t_m L/(c_1R)$ and $\lambda_z=c_1z/t_m=L/R$. Integrating in $a/R$ and $\beta/\alpha$ using the two displacements from §2.2 gives

$$
 t_m C_{f_m,f_m}(t_m)
 = A\int_{-1}^{1}\chi_3(z)^2
      J\!\left(\frac{2m\lambda_z^2}{1+\sqrt{1-\lambda_z^2}}\right)
      J\!\left(-\frac{2m}{\alpha}\arcsin\lambda_z\right)\,dz
      -\frac{M^2}{t_m}.
$$

The quadrature splits at the cutoff transitions, including their translates in $J$, and uses Gauss–Legendre orders 16, 32 and 64 per interval. The integrand in $z$ is even. The last column is the order-64 value. The largest change from order 32 to 64 is below $3.1\times10^{-14}$ on these rows. The difference between quadrature orders is only a convergence diagnostic.

As a separate check, `test_direct_integral` in `test_geometry.py` integrates over $(a,\beta,L)$ using order 16 on each initial cutoff interval. It computes each impact point and specular reflection in Cartesian coordinates, then evaluates both the product and the mean numerically. At $m=1,3$ the resulting scaled correlations differ from the last column by less than $3\times10^{-9}$.

| $m$ | $t_m$ | $N$ | Monte Carlo $t_m C$ | SE | Quadrature $t_m C$ |
|---:|---:|---:|---:|---:|---:|
| 1 | 2 | 200,000 | 0.01069124 | 0.00002364 | 0.0106757361 |
| 3 | 6 | 200,000 | 0.01072024 | 0.00002365 | 0.0107272848 |
| 10 | 20 | 200,000 | 0.01078543 | 0.00002366 | 0.0107453257 |
| 20 | 40 | 200,000 | 0.01073993 | 0.00002364 | 0.0107491915 |
| 40 | 80 | 200,000 | 0.01075584 | 0.00002365 | 0.0107511244 |
| 80 | 160 | 200,000 | 0.01079206 | 0.00002367 | 0.0107520908 |
| 160 | 320 | 200,000 | 0.01073971 | 0.00002363 | 0.0107525741 |
| 320 | 640 | 400,000 | 0.01074381 | 0.00001673 | 0.0107528157 |
| 640 | 1280 | 200,000 | 0.01074557 | 0.00002363 | 0.0107529365 |

All sampled starting points passed the angular test and every sampled core point had both cutoff values equal to one. The maximum absolute deviation from quadrature was $1.70$ SE after rounding. For $m=80$, fresh samples at four sizes give the following check on statistical precision.

| $N$ | Monte Carlo $t_m C$ | SE |
|---:|---:|---:|
| 10,000 | 0.01081738 | 0.00010568 |
| 40,000 | 0.01079421 | 0.00005286 |
| 160,000 | 0.01073969 | 0.00002644 |
| 640,000 | 0.01074850 | 0.00001322 |

### 5.2. Trajectories and derivatives

* The four-piece simulator traced 200 initial states from the support box at $m=40$. All made 40 hits on the large arc. The maximum position and velocity discrepancies from disk propagation were $8.31\times10^{-14}$ and $5.57\times10^{-14}$. A horizontal launch from the center, outside the support, hit the smaller cap as a control.
* In the $(s,j)=(3,1)$ test of §2.5, $c_*=0.01901273$ and $m=50$. All 500 trajectories made 150 large-arc hits and ended in the unit plateau. The largest angular-momentum error was $4.80\times10^{-14}$ and the largest shift in $a$ was $0.006337$.
* At $m=20,80,320$ the finite differences on the $200\times200$ grid at $\beta=0$ gave maxima of approximately $7.995$ and $157.402$ for the first two flow derivatives in absolute value. For $|\partial_L f_m|/t_m$ the respective grid maxima were $68.8745$, $68.8748$ and $68.8755$. These are sampled values. The estimates for every derivative order come from §2.3.

### 5.3. Local checks for the unresolved cases

**Corners.** In the dispersing triangle formed between three disks of radius 2, the script makes 5,000 launches per angle. The maximum observed lengths of alternating corner sequences for $\pi/6,\pi/5,\pi/4,0.27\pi$ were $6,5,4,4$, respectively. The angular identity in §4.1 had maximum residual below $10^{-14}$.

A separate centered finite difference with angular step $10^{-7}$ tests one regular itinerary per angle in both time directions. For the forward diverging wavefront the radius $\sigma=1/B$ increases by the flight time, then divides by $\chi=1+2\kappa\sigma^-/\cos\varphi$ at each hit. The angular expansion is $\chi$, so the length ratio in position and angle is

$$
 J=\frac{\sqrt{1+\sigma_{\rm end}^2}}{\sqrt{1+\sigma_{\rm start}^2}}
       \prod_{\text{hits}}\chi .
$$

Reversing the final velocity gives a converging wavefront with length ratio $1/J$. For instance at $\pi/6$ the finite differences gave $6.922458$ and $0.144457$. The maximum relative error against the two formulas across the four itineraries was below $7\times10^{-8}$. These finite tests do not address uniform estimates across singularities.

**Cusps.** For walls $y=\pm F(x)$ the script starts at $(x_{\min},0)$ pointing vertically up. By time reversal and reflection in $y=0$, doubling the time from this **midpoint** to the mouth counts the central vertical chord exactly once. Intersections are bracketed before bisection, checking for an interior maximum of the signed wall gap to avoid skipping a crossing. A few values from the full data are shown here.

| $F(x)$ | Mouth $x$ | $x_{\min}$ | Hits | Elapsed time |
|---|---:|---:|---:|---:|
| $x^2$ | 0.25 | 0.08 | 8 | 0.406883 |
| $x^2$ | 0.25 | 0.01 | 60 | 0.488065 |
| $x^3$ | 0.25 | 0.01 | 3,734 | 0.485068 |
| $x^4$ | 0.25 | 0.02 | 33,948 | 0.467411 |
| $e^{-1/x}$ | 0.60 | 0.35 | 2 | 0.765308 |
| $e^{-1/x}$ | 0.60 | 0.18 | 10 | 0.890563 |

## 6. References

* P. Bálint, O. Butterley and I. Melbourne, [*Polynomial decay of correlations for flows, including Lorentz gas examples*](https://arxiv.org/abs/1710.02671), Comm. Math. Phys. **368** (2019), 55–111, §§9.3–9.4.
* P. Bálint and S. Gouëzel, [*Limit theorems in the stadium billiard*](https://arxiv.org/abs/math/0502453), Comm. Math. Phys. **263** (2006), 461–512. See the flow statement on p. 5 of the preprint.
* L. Mohr and H.-K. Zhang, [*Supperdiffusions for certain nonuniformly hyperbolic systems*](https://arxiv.org/abs/1709.00528), arXiv:1709.00528 (2017), §6.2.2, Theorem 21. The title follows the arXiv record.
* P. Bálint and I. Melbourne, [*Decay of correlations and invariance principles for dispersing billiards with cusps, and related planar billiard flows*](https://arxiv.org/abs/0805.3048), J. Stat. Phys. **133** (2008), 435–447, §§2–3.
* C. P. Dettmann and O. Georgiou, [*Quantifying intermittency in the open drivebelt billiard*](https://arxiv.org/abs/1111.7124), Chaos **22** (2012), 026113, §II.
* N. Chernov and H.-K. Zhang, [*Billiards with polynomial mixing rates*](https://arxiv.org/abs/math-ph/0409022), Nonlinearity **18** (2005), 1527–1553, Theorem 3 on stadium maps.
* H. Bruin, I. Melbourne and D. Terhesiu, [*Sharp polynomial bounds on decay of correlations for multidimensional nonuniformly hyperbolic systems and billiards*](https://arxiv.org/abs/1811.07775), Ann. Henri Lebesgue **4** (2021), 407–451, §8 on map examples.
* V. Baladi, M. F. Demers and C. Liverani, [*Exponential decay of correlations for finite horizon Sinai billiard flows*](https://arxiv.org/abs/1506.02836), Invent. Math. **211** (2018), 39–177, with the correction in arXiv v3 (2020).
* J. De Simoi and I. P. Tóth, [*An expansion estimate for dispersing planar billiards with corner points*](https://arxiv.org/abs/1212.6897), Ann. Henri Poincaré **15** (2014), 1223–1243.
* M. F. Demers and C. Liverani, [*Recent progress in the application of transfer operators to dispersing billiards*](https://arxiv.org/abs/2606.10155), arXiv:2606.10155 (2026), §8.7, Problem 8.11.
