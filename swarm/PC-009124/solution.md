# PC-009124 · A power-law coupling for the radial percolation exploration

**Scope.** This is a partial answer to the stated question. The stopped-curve estimate below is for an inverse uniformizing map that is Hölder on the closed disk, an inner lattice approximation with controlled boundary error, and a target ball strictly inside the domain. The proof uses critical site percolation on the triangular lattice. It gives no rate for $\mathrm{CLE}_6$ and no sharp planar one-arm asymptotic.

## Main statement

Write $h=1/n=2\eta/\sqrt3$ for the diameter of a hexagon dual to the triangular lattice of mesh $\eta$. Let $\Omega$ be bounded and simply connected, $a$ an accessible boundary prime end and $b\in\Omega$. Normalize $\psi:\mathbb D\to\Omega$ by $\psi(0)=b,\ \psi(-1)=a$. Write $\gamma=\psi(\widetilde\gamma)$, where $\widetilde\gamma$ is radial $\mathrm{SLE}_6$ from $-1$ to $0$ with driving point $-e^{i\sqrt6 B(t)}$ in radial capacity. Let $\gamma^n$ be the fair-turn, target-preserving radial percolation exploration in §1. Use a Binder–Richards inner hexagonal approximation as specified there.

> **Main theorem.** Suppose $|\psi'(0)|>R>0$ and $\operatorname{diam}\Omega\le R_1<\infty$.
>
> 1. For fixed $T\ge1$ there is a coupling with a standard Brownian motion $B$ such that, for some absolute $u_{\mathbb D}>0$ and all sufficiently large $n$,
> \[
> \mathbb P\{\|\widetilde\gamma^n-\widetilde\gamma\|_{[0,T]}> n^{-u_{\mathbb D}}\}< n^{-u_{\mathbb D}} .
> \]
> Here the norm is the supremum in disk coordinates and the precise capacity convention, including a boundary collar for lattice edges on the perimeter, is given in §1. No antipode cutoff is used.
> 2. If $\psi$ is $\alpha$-Hölder on $\overline{\mathbb D}$, $0<\alpha\le1$, the same coupling in the physical domain gives
> \[
> \mathbb P\{\|\gamma^n-\gamma\|_{[0,T]}> n^{-\lambda}\}< n^{-\lambda},
> \qquad \lambda=\tfrac12\min\{\alpha^2/100,\alpha u_{\mathbb D}\}.
> \]
> 3. Under (2), fix $0<\varepsilon<\operatorname{dist}(b,\partial\Omega)$. Put
> \[
> \tau_s=\inf\{t:|\gamma(t)-b|\le s\},\qquad
> \tau_s^n=\inf\{t:|\gamma^n(t)-b^n|\le s\}.
> \]
> There is a choice of fixed $T$ for which, with $u=\lambda/10$ and $C=C(\Omega,a,b,\varepsilon)$, for all sufficiently small meshes,
> \[
> \mathbb P\!\left\{d_{\mathcal S}\!\left(
> \gamma^n|_{[0,\tau_\varepsilon^n]},\gamma|_{[0,\tau_\varepsilon]}\right)>\eta^u\right\}
> \le C\eta^u.
> \]
> The distance $d_{\mathcal S}$ is the infimum of the uniform distance over increasing homeomorphisms between the two parameter intervals. The estimate also holds with the lattice stopping circle centered at $b$, and for the one-step restart exploration $\gamma_{\rm res}^n$ specified in §3.1 in place of $\gamma^n$, stopped at its own first entrance.

The Hölder hypothesis includes, for example, smooth Jordan domains and polygons with positive angles. We retain the explicit hypothesis in (2) and (3) to avoid imposing an interpretation on “piecewise smooth” at a cusp. No stopped-curve estimate is asserted here when the circle meets $\partial\Omega$.

### Relation to prior results and organization

[Du, Gao, Li and Zhuang](https://arxiv.org/abs/2205.15901v1), Remark 1.6(1), discuss the radial question. [Binder and Richards](https://arxiv.org/abs/2407.10243v3) (BR), Theorem 6.17, treat chordal percolation. Their Theorem 7.2 gives a radial framework with a stopping rule involving the antipode and requires radial admissibility. Applying that theorem as stated would leave both the percolation hypotheses and the cutoff to address.

We use their comparison framework. §§1–4 give the inputs for the local martingale calculation, including a direct argument for the boundary observable on the varying domains. **§§5.2–5.4 contain the revised coupling.** Lemma 5.2 states the probabilistic step separately so the clock argument can be checked directly from its conditional moment hypotheses. Theorem 5.4 verifies those hypotheses and uses a single Brownian motion on one cumulative clock. The proof controls only a prefix until the reset estimate justifies removing the cutoff. §6 treats the radial derivative without stopping at the antipode. §7 uses a tip estimate and §8 addresses first entrance. [The arm estimates](arm_estimates.md) used in §§7–8 are included separately. The same two ingredients, a uniform subgraph representation and bounds in conformal boundary coordinates, are used for both estimates.

## 1. Exploration and conventions

### 1.1 Approximation and parameter

Let $U^n\subset\Omega$ be the interior of a finite simply connected edge-connected union of closed hexagons, containing $b$. Use BR, Definition 1.4(2)–(4) and Appendix 7, with mesh constants allowed to be fixed multiples of $h$. In particular each point of $\partial U^n$ is joined to $\partial\Omega$ outside $U^n$ by an arc of diameter at most $C h$ (a constant arc is allowed). Take the initial boundary incidence $a^n$ within $C h$ of $a$ in Carathéodory distance based at $b$, meaning a crosscut of diameter at most $C h$ cuts them off together from $b$ with the indicated sides. Choose a terminal mid-edge $b^n$ within $C h$ of $b$. The center of the target hexagon may also be used for the stopping circle. All estimates below concern the exploration while it is macroscopically far from the last lattice step.

Use the boundary entrance with a single incident interior hexagon and an incoming exterior half-edge. One may move to a neighboring such corner on the specified boundary walk at cost $O(h)$ in this approximation. Indeed the turns of a hexagon perimeter are $\pm\pi/3$, so six consecutive reentrant turns are impossible on a simple perimeter. The short boundary segment can be added to a marked cap, using the exterior connections above. Equivalently choose this entrance when making the approximation.

To keep the lattice path a simple slit even on perimeter edges, enlarge $U^n$ by an exterior collar of width $c h$, with $c>0$ a sufficiently small fixed lattice constant, and call the resulting Jordan domain $D^n$. Translate each boundary side outwards and join consecutive offsets at their intersections. Nonincident edges of the hexagonal lattice are separated by a fixed multiple of $h$, and there are just two corner types, so for small $c$ this gives an embedded collar. Start the slit with the short exterior segment from $\partial D^n$ to $a^n$ along the incoming edge. **No hexagon is added to the random configuration.** Write $p_D$ and $p_U$ for the maps of $D^n,U^n$ to $\mathbb D$ sending $b^n$ to $0$ and their respective starting points to $-1$.

The curve is parametrized in the collar domain by
\[
t=\log\frac{\operatorname{crad}_{b^n}(D^n)}
                 {\operatorname{crad}_{b^n}(D_t^n)},\qquad
D_t^n=D^n\setminus\gamma^n[0,t],\qquad \widetilde\gamma^n=p_D(\gamma^n).
\]
We include the entrance segment when using this parameter. For the original lattice curve it may be replaced by a wait at $a^n$ with uniform error $O(h)$ in the plane and $O_R(h^{1/2})$ in the disk (§2). Removing the wait has zero cost in $d_{\mathcal S}$ by approximation of the time change by strictly increasing ones. The slit maps $\varphi_t^n=g_t^n\circ p_D$ send the tip prime end to $W^n(t)=-e^{i\xi^n(t)}$, with the continuous lift $\xi^n(0)=0$. In particular the angle used in the Brownian comparison starts at zero. BR, Lemma 7.1, and monotonicity give, for $0\le t\le T+2$ and large $n$,
\[
\operatorname{crad}_{b^n}(D_t^n)\ge r:=e^{-(T+2)}R/6 .
\]
Thus no end effects at $b^n$ occur on this interval. The lower bound also follows from $\operatorname{dist}(b^n,\partial U^n)\ge R/4-O(h)$.

### 1.2 Local turns, conditional law and fresh domains

We use the boundary-to-interior **mid-edge** version of radial exploration in [Jiang](https://arxiv.org/abs/1409.6834v2), Definition 1 and the coloring algorithm in §3, with the marks specified in §1.1. It implements the target-side rule of [Werner](https://arxiv.org/abs/0710.0856v3), §4.3, as follows. When the hexagon ahead is fresh, reveal its independent fair color and turn left for blue and right for yellow. At a previously met hexagon or the exterior, take the continuation toward the target. In particular when contact cuts off the last of the old boundary, follow the allowed edges into the target component, where the next fresh faces again have independent colors. There is no jump across unexplored portions of the graph. Jiang distinguishes his version from Werner's description by concatenation. We use the exact law of the mid-edge walk for the driving and tip estimates. For the stopped question we transfer the result to the one-step restart in §3.1 without assuming the two walks have identical laws.

Here are details of the graph law used below. Split edges at midpoints and think of the initial incoming segment as a leaf. Follow a simple path. At a vertex an outgoing choice is possible if the target can still be reached by unused edges without visiting any vertex of the past again. There is one forced choice or two equiprobable choices. To see the color rule, two choices are possible exactly when the two forward edges are on a cycle of the graph remaining after the incoming part has been deleted, with the vertex itself retained. Indeed the two forward neighbors must be connected off the vertex if both can reach the terminal, and conversely a cycle lets one use either direction to reach the component of the terminal. The unused face ahead supplies this cycle when it is fresh. If there is such a cycle, the entering path is outside its interior, by simplicity and its connection to the exterior, so the hexagon between the two forward edges is inside the cycle and has not been visited. At a used or exterior face the continuation is forced. This also explains the target-side rule at a closing contact. The random choices amount to exposing independent colors only on fresh faces.

For the stopped path the choice of a target mid-edge on the target hexagon is immaterial. While the prefix remains outside a fixed ball about $b$, the whole cluster of lattice faces within $O(h)$ of $b$ can be joined inside a slightly larger such neighborhood disjoint from the prefix. This follows by taking the cells meeting short segments there. Thus the tests for a continuation to any of these mid-edges, or to the intact target face, agree. Choosing a mid-edge permits us to extend the full simple path to a degree-two terminal when we need its continuation for an estimate.

We use an equivalent sampling device from the loop representation of [Khristoforov and Smirnov](https://arxiv.org/abs/2111.15612v1) (KhS), §§1–2. For the source leaf and target mid-edge choose uniformly an edge subset with odd degree at the terminals and even degree elsewhere. The degrees are at most three. This gives one simple terminal-to-terminal path and disjoint loops. For any fixed path $P$ between the terminals the subset can be sampled by taking symmetric difference with $P$ of the boundaries, modulo two, of independent fair faces. This follows either by filling the loops or by the cycle-space basis of bounded faces. Here the faces are precisely the hexagons. In particular **away from $P$ the interfaces separate independent face colors**, taking the exterior color to be constant. On a stretch of $P$ along the perimeter this just flips that exterior color. This is an alternative coupling of the path with colors for estimating events of its law.

Conditionally on a path prefix the remaining subset is uniform with the new tip and the target as odd terminals, with the past vertices deleted. To formalize the cut, stop at a mid-edge and keep its outgoing half as a leaf. Edges incident to deleted vertices and not used by the path are absent because the path has already used degree two there. At two possible turns toggling a cycle through the two forward edges is a bijection of the completions, and at a forced turn parity prescribes the choice. Thus the path law is exactly the fair-turn law. The same conditional description holds at stopping indices. Extra revealed turn colors are functions of the path. One can equally stop at a vertex just before the turn, keeping the incoming stub as a leaf.

### 1.3 The component used for the observable

At a vertex cut let $U_t$ be the open union (interior of the closed union) of the connected block of intact hexagons containing $b^n$. A hexagon is intact if its cycle is still available in the remaining graph. At the current vertex the two forward edges can still belong to one intact hexagon. For a cut just before a turn the incoming edge is excluded from cycles. Every cycle in the remaining graph surrounds only intact hexagons, since the original domain has no holes and the deleted path is attached to the exterior. Conversely every intact face is a cycle. Thus the components of non-bridge edges are simply connected hexagon blocks. Two cycles meeting at a vertex of this trivalent graph share an edge there. The other edges are graph bridges, meaning that deletion disconnects their endpoints. Contracting the blocks gives a forest.

The chain to the target block has a unique last entrance $e_t$ on $\partial U_t$. It may be the tip itself. All path portions preceding this entrance are outside the target block. Given the prefix, the path inside the block has the law with terminals $e_t,b^n$ there, independent of those preceding portions. Indeed the joining edges of the forest are fixed by parity and the cycle choices in distinct blocks are independent. At $e_t$ an incoming half-edge can be used to place the source at a leaf. The hexagons of $U_t$ have unexamined independent colors in the chronological coloring construction. This statement concerns the turn colors. The colors of the symmetric-difference sampling device are used in a separate representation of the same path law. Block domains are nested as the path grows. The word “bridge” in §5 will refer to an interval of exploration time.

## 2. Geometric and lattice domains

We record how marked points in a geometric slit domain are read on the remaining lattice. This matters when a forced stretch of path separates the current tip from the next fresh hexagon. Constants below may depend on a lower bound for the conformal radius and on the fixed mesh constants.

**Lemma 2.1 (small sets and a boundary comparison).** Let $p:(D,w)\to(\mathbb D,0)$ be conformal, with $\operatorname{crad}_w(D)\ge r$. A crosscut of diameter $l\ll r$ and the part it cuts off from $w$ have $p$-image of diameter $O(\sqrt{l/r})$. The same order holds for a connected set of diameter $l$ attached to one boundary incidence, with accesses taken on their indicated sides. The image of any one closed hexagon of diameter $h$ lying in the closed domain, with interior in the domain, has diameter $O((h/r)^{1/4})$.

For the comparison suppose $D$ is Jordan or a polygonal domain with a simple slit, and $U\subset D$ is a Jordan domain containing $w$ with each contact on the slit approached from a specified side. If every point of $\partial U$ connects to the appropriate side of $\partial D$ outside $U$ by an arc of diameter at most $C h$, then for the disk map $p_U$ normalized at $w$ and with derivative argument matching $p$,
\[
\sup_{z\in\overline U}|p_U(z)-p(z)|\le C_r h^{1/8}.
\tag{2.1}
\]
Values at a slit are taken by limits on the specified side. In the application to $U_t$ the only possible contact with the slit is the current tip since all earlier vertices were deleted. At that tip there is a unique prime end.

**Proof.** We recall the boundary estimate used also in BR, proof of Lemma 5.12. For a boundary-attached continuum of diameter $l$ the probability of reaching it from $w$ before exiting $D$ is at most $C\sqrt{l/r}$ by Beurling's estimate and $\operatorname{dist}(w,\partial D)\ge r/4$. In the disk this probability bounds a constant times the diameter of the attached image from below. For clarity, if its maximal inward depth is $d$, radial projection and the Beurling projection theorem give a lower bound $c d$. Indeed the radial slit $[1-d,1]$ maps under $z\mapsto i(1-z)/(1+z)$ to $[0,i\rho]$ with $\rho=d/(2-d)$. The map $\sqrt{z^2+\rho^2}$ sends the slit half-plane to $\mathbb H$, with the slit sides going to $[-\rho,\rho]$ and $i$ going to $i\sqrt{1-\rho^2}$. Its harmonic measure is comparable to $d$ for small $d$. If the attached image has angular span much larger than $d$, Brownian motion first hitting $|z|=1-2d$ opposite the middle half of this span has a probability bounded below of exiting across the span while remaining within angular distance $O(d)$ of its first hit. This follows by scaling in a disk of radius $O(d)$, or in logarithmic coordinates. The attached set crosses this strip in the transverse direction and must be hit. This gives the lower bound also for large angular span. One can thicken the set by a vanishing amount for boundary contacts. The part behind a small crosscut in the disk is contained in the small cap bounded by it and the short circle arc. For a hexagon whose center has boundary distance at most $\sqrt{hr}$, adjoin a shortest segment to the boundary and apply this estimate. Farther in, the Schwarz bound for the derivative on interior balls gives $O(\sqrt{h/r})$ directly.

To prove (2.1), let $V=p(U)$ and $F=p\circ p_U^{-1}$. In the disk the exterior connections have diameter at most $\rho=C_r\sqrt h$. Thus $(1-\rho)\mathbb D\subset V\subset\mathbb D$, and $1-\rho\le F'(0)\le1$. For a crosscut of $V$ of diameter $d\ll1$, the component not containing $0$ has diameter $O(d+\rho)$. Indeed, prolong both ends by the exterior connections. If these meet, truncate at a meeting to make a small Jordan loop. Otherwise the prolonged cut closes against the short arc of the unit circle. The side away from $0$ in $V$ lies in the resulting small region, by the crosscut separation theorem. This argument also works for a cut with coinciding geometric ends on distinct sides, by approximation.

Set $s=\sqrt\rho$. Schwarz–Pick for $F(z)/z$ gives $|F(z)-z|\le C\rho/s$ on $|z|\le1-s$. The image of the remaining annulus has area $O(s)$, since $F((1-s)\mathbb D)$ contains $(1-Cs)\mathbb D$ by the same bound. At any $u\in\partial\mathbb D$, apply Cauchy–Schwarz to lengths of the images of the arcs $|z-u|=v$ in the disk for $s\le v\le2s$. The images of the union are in an annulus of area $O(s)$, using the interior estimate at depth $2s$. Hence some such arc has image length $O(\sqrt s)$, since the integral of squared length against $dv/v$ is $O(s)$. Its radial midpoint has image within $O(s)$ of $u$. The crosscut estimate for $V$ now puts $F(u)$ within $O(\sqrt s)$ of $u$. The maximum principle yields (2.1). $\square$

**Application to the exploration.** Every boundary edge of $U_t$ abuts a face touching the past, or the original exterior. A segment through that face to the past, or across the collar, gives the exterior connection in Lemma 2.1. There is an intact disk about the target by the lower radius bound and the mesh size. Thus $U_t$ has conformal radius bounded below uniformly for $t\le T+2$ and $p_{U_t}$ can be aligned with $\varphi_t^n$ as in (2.1). In particular an individual boundary edge has angular span $O_r(h^{1/2})$ in its own uniformization. The same comparison for $U^n\subset D^n$ holds with the two starting points normalized at $-1$, since the entrance segment has image diameter $O_r(h^{1/2})$ and switching to the marked normalization costs $O_r(h^{1/8})$.

If the last edge into the target block is a graph bridge, pass a transverse arc through its midpoint, continuing through each adjacent nonintact face to the past or through the exterior collar to $\partial D^n$. For a nonintact incident hexagon choose a deleted vertex of its boundary as the endpoint. Such a vertex exists since otherwise the hexagon would supply a cycle through the bridge. The two vertices of the bridge are still present. The incident faces share only those vertices, so the two continuations through face interiors reach distinct incidences away from the current tip, with diameter $O(h)$ in total. In the exterior one uses short normals to the collar. The resulting crosscut meets the remaining graph just once, at that bridge. It separates the current tip from $b^n$, since the continuation uses the edge once. All of the path up to this crossing lies on the tip side. The last half-edge to $e_t$ adds an attached set of diameter $O(h)$. Thus in $\varphi_t^n$ coordinates the whole approach to $e_t$ is within $O_r(h^{1/2})$ of the driving point. The conclusion is immediate for an entrance at the tip. The same argument handles the initial stub. This explains why the conditional law in §1.3 can be used even when the next entrance is not the current geometric tip.

**One step.** In the normalized slit disk a further single edge, including every partial edge, has image in a ball of radius $O_r(h^{1/2})$ at the driving point by the attached-set estimate. A hull in $\overline B(1,\rho)$ in centered coordinates, $\rho\le1/20$, has radial time at most $4\rho^2$ and angular oscillation at most $14\rho$ (the deterministic calculation in §5.1). Thus each edge costs $O_r(h)$ in time and $O_r(h^{1/2})$ in angle. We always allow the first deterministic entrance stub in the first block.

## 3. The two local observables

### 3.1 Marks at a block start

At each renewal time $\tau_m$ keep track of the boundary edges of $U_{\tau_m}$ still incident to the intact target block $U_t$ at later vertex times $t$. Call their midpoints $I_t$ until this list is empty, when we renew it with the entire current boundary. We start at $\tau_0=0$, with $U_0=U^n$. This implements the loss of the old free boundary on intact faces. For $\gamma^n$ this list records events of the path and never changes a turn. In particular we can use it without a topological assumption that the surviving midpoints are exactly one open arc. We use the pre-renewal list when testing emptiness. In the centered coordinates $\varphi_t^n/W^n(t)$ let $\theta_0(t)$ be the maximum angular distance of an element of this list from $1$, setting it to $0$ on the empty list. Just after renewal it is $\pi-o(1)$ by §2.

**The one-step restart.** Here is the precise concatenation convention for Part (3). In a cycle use the fresh colors and target-side turns of §1.2 until the first vertex cut with empty old list. While a midpoint $c$ survives, these are chordal turns toward $c$ on the very same face colors, as shown in §5.1. This includes the direction selected just before loss of the last midpoint, using a midpoint still present before that turn. At loss, move from the new vertex $w$ to the entrance of the new unexamined target block in one mesh step, then forget the old boundary colors and start there. Use the entrance on the side selected by the turn, specified next. Call this curve $\gamma_{\rm res}^n$.

In detail, the previous vertex $v$ must have been in the then-current target block. Otherwise deleting it does not affect that block or its old list. Only one intact hexagon $F$ is incident to $v$ since the incoming edge is excluded. The step to $w$ follows a side of $F$. The removal of $v$ destroys $F$ and leaves the new target block among the components of the old block with $F$ removed. This description is used away from the terminal neighborhood, where the target has an intact neighborhood and is outside $F$. The new target block shares at least one side with $F$ by connectedness of the previous block. Follow the perimeter of $F$ from $w$ away from $v$ to the first vertex of this new block. All vertices on this route are still available since $F$ was intact and the route avoids $v$. This vertex is precisely $e_t$ of §1.3 at the new cut $t$, by uniqueness of the last entrance. In particular $|w-e_t|\le h$. The connector can be the straight segment or the indicated lattice sides of $F$, all of diameter at most $h$.

Consequently $\gamma_{\rm res}^n$ can be coupled with $\gamma^n$ by replacing only its approaches from $w$ to $e_t$ at these resets. Indeed a fair-turn path before entering the block may first visit other components. It cannot alter the new block en route and by §1.3 its path in the block has exactly the fresh conditional law from $e_t$. The new boundary list is unchanged until then. Induction gives the stated concatenation law. We will control the erased excursions in §8, since closeness of the two ends of an approach alone would give no bound on its diameter.

**Choice of the marks.** Take $\theta_*=n^{-\gamma_{\rm arc}}$, $q=n^{-v}$, with the small positive exponents of §5. At a normal block start $t_k<T$ take a maximizer $c_2^n\in I_{t_k}$ and put $s=\theta_0(t_k)\ge\theta_*$. Ties use a fixed enumeration. Reflect the angular coordinates if necessary, so the selected angle is $\theta_2=2\pi-s$. The desired locations of the other marks in the two rows $\ell=1,2$ are
\[
\theta_1=\begin{cases}\pi& s\le\pi/2,\\ \pi/2&s>\pi/2,\end{cases}
\qquad \theta_3^{(\ell)}=2\pi-c_\ell s,\qquad c_1=1/2,\quad c_2=1/4 .
\]
Here $c_\ell$ without a superscript denotes a number. Choose boundary midpoints on $U_{t_k}$ to within $O_r(h^{1/8})=o(s)$ of those angles using (2.1), keeping the first two marks identical in the two rows. Reflection, when used, means applying the argument to the reflected domain and lattice with the marks in positive order. The law of fair turns is unchanged under reflection with color exchange. The ideal gaps are at least $s/4$. For a mark slightly inside the geometric slit domain its geometric angle means its radial projection on the circle. Its modulus is $1-O_r(\sqrt h)$ by the exterior connection. Alternatively represent it by the endpoint of that connection on the boundary of the slit domain. We fix the latter boundary representative throughout a block.

For the continuum function use the conformal map onto the equilateral triangle $\mathcal T$ with vertices $1,\omega,\omega^2$, $\omega=e^{2\pi i/3}$, sending the three marks in that order to the vertices. Its value at the tip $1$ in centered coordinates is
\[
\mathfrak h(\theta_1,\theta_2,\theta_3)=A_0+B_0 G(u),\qquad
u=\frac{\sin(\theta_1/2)\sin((\theta_2-\theta_3)/2)}
         {\sin((\theta_1-\theta_2)/2)\sin(-\theta_3/2)}<0,\qquad
G'(u)=(-u)^{-2/3}(1-u)^{-2/3}.
\]
This follows from Schwarz–Christoffel after sending the three marks to $0,1,\infty$. The additive and nonzero multiplicative constants are fixed by the vertices. The discrete function $S$ at the effective entrance $e_t$ is the corresponding boundary value in the four-terminal loop model on $U_t$. It is the mean of the triangle vertex assigned to the mark paired with $e_t$. By KhS, Lemma 2 and (4), this is an affine function of the usual percolation crossing probability. For a vertex entrance we put the incoming leaf there and use its attachment point as the continuum boundary argument. The relation between leaf and boundary mid-edge conventions is detailed in §4.

### 3.2 Localization and the martingale

Use $\delta_k=s q/\pi$. Stop at the first subsequent vertex $t_{k+1}$ satisfying $|\xi^n(t_{k+1})-\xi^n(t_k)|\ge\delta_k$ or $t_{k+1}-t_k\ge\delta_k^2$.

> **Lemma 3.1.** Uniformly for large $n$, a normal block has duration at most $2\delta_k^2$ and driving displacement from its start at most $2\delta_k$ throughout. The selected marks persist on the target block. Their centered angles stay within $s/16$ of the ideal locations and the conditional mean of the terminal $S$ equals its initial value. For $F=(\mathfrak h-A_0)/B_0$, put
> \[
> \Theta=\sum_i\partial_{\theta_i},\qquad B_{\rm rad}=\Theta,\qquad
> C_{\rm rad}=\tfrac12\Theta^2,\qquad A_{\rm rad}=\sum_i\cot(\theta_i/2)\partial_{\theta_i}.
> \]
> On these boxes $A_{\rm rad} F+6C_{\rm rad} F=0$ and $|\partial^\nu F|\le C s^{-|\nu|}$ for $1\le|\nu|\le3$. The matrix $M$ with rows $(B_{\rm rad}F_\ell,C_{\rm rad}F_\ell)$ has $|\det M|\ge c s^{-3}$ for common first and second marks.

**Proof of the block assertions.** The one-edge bounds in §2 give the overshoot bounds since $v+\gamma_{\rm arc}<1/2$. In the centered starting disk the block hull stays in $B(1,s/100)$ for all sufficiently large $n$. Indeed, while $|g_u(z)-1|\ge s/200$ the radial ODE bounds $|\partial_u g_u(z)|$ by $800/s$ for large $n$, using the displacement bound $2\delta_k=o(s)$. In time $2\delta_k^2$ this moves points by $o(s)$, so every $|z-1|\ge s/100$ stays outside $B(1,s/200)$. This also applies to boundary values by continuation.

In the disk map of $U_{t_k}$, join $0$ to each selected midpoint by a radius. The distance of each such radius from the tip direction $1$ in the centered disk is at least $s/10$ for large $n$, by the angular gaps and (2.1). All the faces meeting these radii remain away from the hull, by the hexagon bound and (2.1). The radii can be perturbed slightly to follow edge-connected chains of faces. Thus all three marks remain on $U_t$ with their incident faces intact throughout the block. In particular the tracked boundary cannot disappear inside the block. The short exterior connections at these marks are also untouched. The centered boundary angles obey the integral equation
\[
\theta_i(t)-\theta_i(t_k)=\int_{t_k}^t\cot(\theta_i(u)/2)\,du-(\xi^n(t)-\xi^n(t_k))
\]
with the opposite sign of the increment after reflection. Up to a first departure from the stated boxes the integrand is $O(1/s)$, so the variation is $O(\delta_k+\delta_k^2/s)=o(s)$, precluding departure.

Here is a direct verification of the martingale assertion. Starting at the cut, put odd terminals at the tip and the three marked mid-edges instead of the tip and $b^n$. At every subsequent vertex before the endpoint all three marks are still in the same intact block as $b^n$. Until that endpoint the tip never encounters one of the marks. The four-terminal exploration and the radial path have the same conditional next turn. With two available turns toggling the cycle through them pairs the completions. With a forced turn the three marks lie on the same side of the split as the radial target, so the parity on that side is odd and the other side is even. These statements apply inductively to every reachable prefix since localization holds for every radial continuation. No change of the turn law follows from adding these auxiliary terminals. The matching partner of the tip in the four-terminal sample is unchanged on following its path. At each cut, marginalizing the other graph components gives the four-terminal law in $U_t$ with source $e_t$ by the forest argument of §1.3. Taking conditional expectations of the vertex label of the partner gives exactly $S$. Optional sampling for this bounded martingale proves the claimed equality.

**Proof of the analytic assertions.** Normalize the scalar coordinate by subtracting $A_0$ and dividing by $B_0$, so it is $F=G(u)$. Write $x_j=\cot(\theta_j/2)$, so $x_1>x_2>x_3$ and $\partial_{\theta_j}x_j=-(1+x_j^2)/2$. Direct differentiation gives
\[
u=\frac{x_3-x_2}{x_1-x_2},\quad
\Theta u=\frac{u(x_1-x_3)}2,\quad
\frac{\Theta^2u}{\Theta u}=-x_3,\quad
A_{\rm rad}(u)=(x_1+x_2+x_3)\Theta u .
\]
Together with $G''/G'=-(2/3)(1-2u)/(u(1-u))$ these identities yield
\[
B_{\rm rad}(F)=-\tfrac12\big[(x_1-x_2)(x_1-x_3)(x_2-x_3)\big]^{1/3},\qquad
\frac{C_{\rm rad}(F)}{B_{\rm rad}(F)}=-\frac{x_1+x_2+x_3}{6}.
\]
In particular $A_{\rm rad}(F)+6C_{\rm rad}(F)=0$, which is the radial BPZ identity in these coordinates.

Throughout the boxes, $\sin(\theta_1/2)\asymp1$, $\sin(\theta_2/2)\asymp\sin(\theta_3/2)\asymp s$, $\sin((\theta_j-\theta_1)/2)\asymp1$ for $j=2,3$, and $\sin((\theta_3-\theta_2)/2)\asymp s$. These bounds follow from the displayed choices in §3.1 and the perturbation size $s/16$ (with absolute comparison constants also for $s\in[\pi/2,\pi]$). Thus each $x_i-x_j$ for $i<j$ is comparable to $s^{-1}$ by the cotangent subtraction formula. In particular $-u\asymp1$. The sine formula for $u$ and the chain rule give $|\partial^\alpha F|\le C s^{-|\alpha|}$ for $1\le|\alpha|\le3$, since each differentiation costs at most a factor $C/s$ and $G$ has bounded derivatives on this compact range.

Use the **same** first and second marks in both rows. Then
\[
|\det M|=\tfrac16 |B_{\rm rad}(F_1) B_{\rm rad}(F_2)|
\big|x_3^{(1)}-x_3^{(2)}\big|.
\]
The third angles differ by at least $s/4-2(s/16)=s/8$ and are within $9s/16$ of $2\pi$. On the interval between them $|\partial_\theta\cot(\theta/2)|\ge 2/(9s/16)^2$, hence $|x_3^{(1)}-x_3^{(2)}|\ge64/(81s)$. Since each $|B_{\rm rad}|\asymp s^{-1}$, this proves the required lower bound with an absolute $c_{\rm nd}>0$. The argument allows independent perturbations of the third marks. The small-angle limits $s C_{\rm rad}/B_{\rm rad}\to(1+c_\ell)/(3c_\ell)$ and $s^3\det M\to4\sqrt[3]{3}/3$ at the exact centers are also checked by [verify_radial_sle.py](verify_radial_sle.py). No sampling bound is used in the proof. $\square$

---

## 4. Uniform control of the boundary observable

The local calculation needs a power estimate even for drifting marks. A threshold depending arbitrarily on the separation of the marks would not suffice. Here we give a direct verification for independent hexagon colors, using the exact contour identity of KhS. In particular we do not assume polynomial dependence of unspecified constants in a fixed-configuration convergence theorem.

### 4.1 A crossing bound above the conformal mesh size

Use a conformal map $P$ from a hexagon domain $U$ onto a disk or an equilateral triangle, and let $m$ be the maximum diameter of an image of a face. By a boundary band we mean a region between two circles of radii $l,L$ centered at a boundary point in these coordinates. In a triangle use a vertex, or a side point with $L$ less than its distance to the other sides. In the disk take $L\le 1/4$. The same arguments work in a half-plane boundary chart. All cells referred to are the actual hexagons carried along by the map. A crossing by a color uses a chain of cells of that color. End contacts may be made within these cells.

> **Lemma 4.1.** For $l$ larger than a sufficiently large absolute multiple of $m$, the probability that a given color crosses the boundary band from radius $l$ to $L$ in $U$ is at most $C(l/L)^\chi$ for some absolute $\chi>0$. This also bounds the probability of a chordal interface reaching radius $l$ when its two terminals are outside radius $L$ and the exterior color along the cap is constant.

**Proof.** We give the geometric argument to make the use of physical RSW in a rough domain precise. Divide the band into subbands of a large fixed ratio $A$, leaving gaps of ratio $2$. The sets of cells intersecting the chosen subbands are disjoint. For one subband, with radii $l',A l'$, let $Q$ be its physical preimage. Its longitudinal extremal length $M$ is at least $(2\pi)^{-1}\log A$ by the metric $1/|z-z_0|$ in the image coordinates. Let $d$ be the infimum of lengths of transverse curves joining the two boundary walls in $Q$. We have $d\ge h$ after increasing the absolute mesh multiple. Indeed a physical curve of length at most $h$ meets at most an absolute number of faces by area comparison, whereas its image has to join wall points separated by at least $c l'$.

Choose a fixed transverse curve of length $\le 2d$. Every longitudinal crossing $P_0$ meets it and has physical diameter at least $(\sqrt{M/\pi}-2)d$. To verify this last bound use the indicator of the $d$-neighborhood of $P_0$ as a test metric for the transverse family. Each transverse curve intersects $P_0$ and spends at least length $d$ there, and the area is at most $\pi(\operatorname{diam}P_0+2d)^2$. The transverse extremal length is $1/M$. Curves on a wall can be approximated on the inside, or one can slightly trim the end radii. This is the extremal-length argument of [Kemppainen–Smirnov](https://arxiv.org/abs/1212.6215v3), proof of Proposition 2.6.

Consequently a crossing by cells meeting the subband, traced continuously in that band, forces a monochromatic arm in the plane from a disk of radius $3d$ about the midpoint of the transverse curve to distance at least $(\sqrt{M/\pi}-4)d/2$. Extend the colors independently outside if necessary. The plane one-arm RSW bound (KhS, Proposition 8) is at most $1/2$ for fixed $A$ sufficiently large. We test only the restricted crossing in each subband, so independence holds even when the physical disks just used overlap. There are at least $\log(L/l)/\log(2A)-O(1)$ subbands, giving the stated power. For the interface assertion take the adjacent chain on the side of the color opposite to the constant exterior color. Its faces are internal and successive ones coincide or share an edge, by trivalence. Shrinking the band by a factor two at each end absorbs face diameters. $\square$

### 4.2 Uniform boundary continuity in triangle coordinates

Put three boundary midpoints $u_1,u_2,u_3$ at the vertices of $\mathcal T$ by a conformal map $P$. Write $F_h(x)$ for the KhS observable at a fourth midpoint $x$, with the vertex labels rotated to $1,\omega,\omega^2$. Thus $|F_h|\le1$, and at a boundary point its value is on the corresponding triangle side. One may include a source leaf at a boundary corner with one interior face. The leaf carries the prescribed incoming edge and is used only when the fourth terminal is there.

> **Lemma 4.2.** Fix a sufficiently small $l>0$ with $m=o(l)$ as above. If the images of two possible fourth terminals are within $C_0 l$ of the same boundary point, their observables differ by at most $C l^{\chi_1}$ for some absolute $\chi_1>0$. Within $C_0 l$ of a vertex the observable is within this error of that vertex label. Constants may depend on fixed $C_0$.

**Proof.** Short paths in triangle coordinates lift to paths in the half-edge graph staying in an $O(m)$ enlargement of their image neighborhoods. Indeed take the boundaries of the faces met by the lift, then a simple path in that connected union. A leaf may be included as a final half-edge. Toggling the edges of any fixed such path by symmetric difference is a bijection between the corresponding parity classes.

If the fourth terminal is a marked point itself, assign its vertex label by convention. For a distinct fourth terminal, if the boundary point is within $\sqrt l$ of a vertex, join the fourth terminal to that marked terminal inside the cap of radius $O(\sqrt l)$ and toggle. The result is the uniform two-terminal ensemble between the other two vertices. If the original two nearby terminals were not paired together, the resulting chordal path must visit the cap, because their previous partners were on different paths before the toggle. Its probability is at most $C l^{\chi/2}$ by Lemma 4.1, using a constant outer radius. This proves the corner estimate and the comparison there.

Otherwise join the two possible fourth terminals inside a cap of radius $O(l)$ and toggle. If the partner changes, the old path joining the other two marked terminals must have met the cap. For each possible old partner, the probability of this event is bounded by the probability that the chordal path between those other two marks visits the cap. For the counting argument, retain that marked-to-marked path and toggle a path from the old fourth terminal to its old partner disjoint from the retained path. Such a path exists, by the old matching. Select it from a fixed enumeration using **only** the retained path and the two endpoints. This map is injective for the given partner since the chordal path in the image is the retained one and determines the toggle. All parity classes have the same size, by symmetric difference. This is the switching argument underlying KhS, Lemma 9. Lemma 4.1 applies with outer radius $c\sqrt l$ and there are only three choices of partner. This proves the estimate. The same counting works with a leaf since if it is not a terminal its edge must be absent. $\square$

We also use the following interior estimate. For two fourth midpoints near a point at physical boundary distance $d$, within a physical ball of radius $a\le d/10$ there,
\[
|F_h(x)-F_h(y)|\le C((a+h)/d)^\beta
\tag{4.1}
\]
for an absolute $0<\beta\le1$. Indeed use the same toggle and injection inside a ball of radius $O(a+h)$. A chordal path coming this close in the interior entails a plane one-arm crossing up to distance $d/2$. The ordinary plane RSW bound suffices. Increase the constant in the trivial range.

### 4.3 A quantitative Cardy estimate

**Lemma 4.3 (normalization).** Suppose $\operatorname{diam}U\le R_1$, $\operatorname{crad}_{w}(U)\ge r$ and the three vertices in disk coordinates based at $w$ have pairwise angular separations at least $\sigma\le1$. Put $f=P^{-1}$. Then
\[
\operatorname{crad}_{f(0)}(U)\ge c r\sigma^2,\qquad
m\le C\left(\frac{h}{r\sigma^2}\right)^{1/12},\qquad
\operatorname{dist}(f(z),\partial U)\ge c r\sigma^2\operatorname{dist}(z,\partial\mathcal T)^6.
\]

**Proof.** Write $f$ as the composition of a fixed map $\mathcal T\to\mathbb D$ taking the center to $0$, a disk automorphism $A$ taking the three fixed points to the marked triple, and the inverse uniformization at $w$. At least two of the three fixed points stay an absolute distance from the direction of the pole of $A$, so the formula for their image distance gives $1-|A(0)|^2\ge c\sigma$. Koebe distortion gives the first bound. The fixed disk-to-triangle map is $1/3$-Hölder on the closed disk by Schwarz–Christoffel (integrate the singularity of order $2/3$ near each corner). Apply Lemma 2.1 at $f(0)$ followed by this Hölder bound for the second assertion. Conversely a point at triangle depth $d$ has disk depth at least $c d^3$. Koebe distortion and the quarter theorem in that disk give the last assertion. $\square$

> **Theorem 4.4.** There exist absolute $s_1,\gamma_0>0$ such that for a hexagon domain of diameter $\le R_1$ and conformal radius $\ge r$ at its basepoint, if the three marked boundary midpoints have pairwise angular separation $\ge n^{-\gamma_0}$ there, the fourth boundary value satisfies
> \[
> |S(x)-P(x)|\le C(r,R_1)n^{-s_1}.
> \]
> The estimate includes the entrance-leaf convention. It also applies in §3 comparing the discrete value on $U_t$ with the continuum value in the geometric slit coordinates, provided the four angular gaps there are bounded below by a fixed multiple of $\theta_*$, with $\gamma_{\rm arc}\le\gamma_0/2$.

**Proof.** Choose $\gamma_0=\beta/200$, $l=h^{\beta/100}$ and $a=h^{\beta/4}$ with $\beta$ from (4.1). By Lemma 4.3, $m=o(l)$. Above triangle depth $l$ the physical distance to the boundary is $\ge c_r h^{2\gamma_0+6\beta/100}\ge h^{\beta/8}\gg a$ for small $h$.

*An analytic approximant in the interior.* On the triangular graph of face centers the complex increment
\[
F_h(e)(z'-z)
\]
on a dual step from $z$ to $z'$ across the midpoint $e$ has sum zero on every elementary triangular face by KhS, Lemma 4 and Corollary 5. For clarity, at an interior vertex enumerate the three incident midpoints counterclockwise as $e_j$, $j=1,2,3$. Conditional on all half-edges outside the three half-edges from that vertex, the three ensembles with fourth mark $e_j$ correspond by toggling pairs of these half-edges. In each triple the number of occupied outside half-edges at the three midpoints is one or three, by parity. If only one is occupied, all three choices lead to the same partner. If all three are occupied and two are paired outside the star, the partner is again constant. Otherwise the three outside paths go to the three boundary marks in cyclic order by planarity. Thus the three partner labels are constant or proportional to $\omega^j$, so their sum weighted by $\omega^j$ vanishes in either case. Averaging proves $\sum_j\omega^j F_h(e_j)=0$. The dual edge vectors in the oriented elementary triangle are proportional to these same weights. Summation gives a primitive on each interior disk (use the surrounding triangles inside $U$), defined up to a constant. Interpolate the primitive $J$ affinely on the elementary triangles. On each triangle at physical depth comparable to $d\ge h^{\beta/8}/2$,
\[
|\overline\partial J|\le C(h/d)^\beta,\qquad
|\partial J-F_h(e)|\le C(h/d)^\beta
\]
for any of its three edge midpoints. Indeed two edge directions make a fixed nonzero angle and the corresponding two complex difference quotients differ by $O((h/d)^\beta)$ by (4.1). These bounds hold also for the weak derivatives, since the interpolant is continuous. No choice of an additive constant influences the derivatives.

Convolve $\partial J$ locally with a fixed smooth probability kernel supported in a ball of radius $a$, obtaining $G_h$. The local derivatives agree on overlaps. Commuting the weak derivatives and differentiating the kernel once gives
\[
 |\overline\partial G_h|\le C a^{-1}(h/d)^\beta,\qquad
 |G_h-F_h(e_{\rm near})|\le C(a/d)^\beta
\]
where $e_{\rm near}$ is any midpoint of a face containing the evaluation point. The second estimate uses (4.1). On the triangle $\mathcal T_l$ of points of depth $>l$, $|f'|\le C R_1/l$ by Cauchy's estimate. Thus $G_h\circ f$ has $\overline\partial$ bounded by $C_{R_1} h^{\beta/2}$, since $\beta(1-\beta/8)-\beta/4-\beta/100>\beta/2$. Subtract its Cauchy–Green transform of this derivative over $\mathcal T_l$. The kernel $1/(\pi z)$ has bounded absolute integral on translates of a bounded triangle. The result $H$ is holomorphic on $\mathcal T_l$, continuous on its closure, bounded by an absolute constant for small $h$, and
\[
 |H(z)-F_h(e_{\rm near}(f(z)))|\le C_{R_1}(h^{\beta/2}+h^{\beta^2/8}).
\tag{4.2}
\]

*Recovering the normalization.* On each edge of $\partial\mathcal T_l$, $H$ lies within $E=C(h^{\beta^2/8}+h^{\beta/2}+l^{\chi_1}+l)$ of the line containing the corresponding original side. In fact choose a boundary midpoint close to the perpendicular projection, using the face image bound $m=o(l)$, and apply Lemma 4.2 and (4.2). At corners use the vertex estimate of the lemma. The same estimates hold when the depth is $2l$. The directions of the three unoriented tangent lines differ by multiples of $\pi/3$. Choose $|\zeta|=1$ making the cube of a unit tangent real after multiplication by $\zeta$. It follows that
\[
\left|\Im\{\zeta(H(z)-z)^3\}\right|\le C E\qquad(z\in\partial\mathcal T_l)
\]
and hence on the whole triangle by the maximum principle. The analytic function $J_0(z)=\zeta(H(z)-z)^3$ therefore has $|J_0'(z)|\le C E/\operatorname{dist}(z,\partial\mathcal T_l)$ by the harmonic gradient estimate. At a corner of $\mathcal T_{2l}$, $|J_0|\le C E^3$. Integrate the derivative to the center and from there to any point of $\overline{\mathcal T}_{2l}$. The depth on each segment grows at least linearly toward the center by convexity, giving
\[
\sup_{\overline{\mathcal T}_{2l}}|H(z)-z|\le C(E\log(1/l))^{1/3}.
\]
For any fourth boundary point $P(x)$ move a distance $O(l)$ toward the center to reach $\overline{\mathcal T}_{2l}$, then use Lemma 4.2 and (4.2) once more. This is a power bound, uniform over the stated domains. We may take $s_1$ smaller than
\[
\tfrac16\min\{\beta^2/8,\ \beta\chi_1/100,\ \beta/100,\ 1/16\}.
\]

For the application to §3, (2.1) and the entrance comparison give errors $O_r(h^{1/8})$ in the four disk angles. The gaps are $\gtrsim\theta_*\gg h^{\gamma_0}$ so the estimate applies, and the resulting change of the continuum function is $O_r(h^{1/8}/\theta_*)=O_r(h^{s_1})$ by the derivative bound of Lemma 3.1 (the formulas hold on slightly enlarged boxes). This proves the last assertion. $\square$

---

## 5. Bridges and the coupling of driving functions

Fix $T\ge1$ and the bounds $R,R_1$ of the main statement. Use the lower radius $r$ in §1, and take
\[
v=s_1/4,\quad \gamma_{\rm arc}=\min\{\gamma_0/2,v/4,1/16\},\quad
u_b=\gamma_{\rm arc}/4,\quad q=n^{-v},\quad
\theta_*=n^{-\gamma_{\rm arc}},\quad r_2=n^{-u_b}.
\]
Then $v<1/4$ and $v+\gamma_{\rm arc}<1/2$. Within the cycle starting at $\tau_m$, run normal blocks while $\theta_0(t_i)\ge\theta_*$. Let $\sigma_m^-$ be the first block endpoint with separation below $\theta_*$ (including an empty pre-renewal list). The bridge goes from there to the next renewal $\tau_{m+1}$, i.e. loss of the last old boundary midpoint as in §3.1. It is stopped at $T$ if the horizon comes first. We count only bridges started before $T$. There is no bridge if a normal block already reaches the horizon. The times $\tau_m$ here index renewals, distinct from the radius-indexed first entrance times in §8.

### 5.1 Bridge estimate

> **Lemma 5.1.** At a bridge start $\sigma=\sigma_m^-$, except with conditional probability at most $C_{\rm br} n^{-(\gamma_{\rm arc}-u_b)\Delta_0}$, the bridge ending at $\tau_{m+1}\wedge T$ has duration at most $4r_2^2$ and driving displacement from its start at most $14r_2$ throughout. Here $\Delta_0>0$ is absolute and $C_{\rm br}$ is uniform at the fixed radius and diameter bounds.

**Proof.** An empty bridge is immediate. Otherwise use $\varphi_\sigma^n/W^n(\sigma)$, with tip at $1$. The still active midpoints are within distance $\theta_*$ of $1$. By §2, the whole approach to the entrance $e_\sigma$ is within $O_r(\sqrt h)$ of $1$. In the aligned disk map of $U_\sigma$ all those midpoints and the entrance are within $2\theta_*$ of $1$ for large $n$. The cells have image diameter $o(\theta_*)$.

For each surviving midpoint $c$ consider the chordal exploration inside $U_\sigma$ from $e_\sigma$ to $c$ with the exterior arcs colored to keep blue on the right. Couple **all** these explorations and the radial continuation using the same independent face colors. Up to any vertex cut at which $c$ is still incident to the intact target block, the radial path inside $U_\sigma$ is the initial part of that chordal path. Indeed turns at fresh faces use the same color, while at a forced turn both targets are in the same remaining block, so the forced direction agrees. The terminal edge cannot already have been used while its incident hexagon is intact. This is the two-terminal version of the argument of Lemma 3.1. It applies also with $\sigma$ replaced by a cycle start and includes the turn at the last cut where $c$ survives. If a chordal path ends at $c$ on this step, it still specifies the outgoing direction. This gives the chordal description used in §3.1.

If the path reaches distance $r_2$ in the starting slit coordinates by the end of the bridge, go back to a vertex just before the first such exit. Allow the last edge even if it loses the last old midpoint or straddles $T$. Its image has diameter $o(\theta_*)$ by the face bound in §2 applied in the starting domain (and similarly on the collar). Thus the path inside $U_\sigma$ has already reached distance $r_2/2$ in that block's disk map, and at least one old midpoint $c$ still survives there. For this $c$ the shorter exterior arc from $e_\sigma$ to $c$ lies within $3\theta_*$ of $1$. Over the band with radii $4\theta_*$ and $r_2/3$ the exterior color is constant. Following the opposite-color side of the chordal path therefore gives an internal monochromatic crossing between radii $8\theta_*$ and $r_2/4$. Whichever $c$ survived, this is a crossing in the **same** face configuration, of one of two colors. Lemma 4.1 gives failure probability at most $C_{\rm br}(\theta_*/r_2)^\chi$. We take $\Delta_0=\chi$. This avoids any factor equal to the number of possible chordal destinations.

**Deterministic disk calculation.** More generally suppose that a Loewner trace from $1$ stays in $\overline B(1,\rho)$, $\rho\le1/20$, for the interval in question. The incremental hull is there too. Write $g_s$ for the incremental map, $\theta_s$ for the driving angle with $\theta_0=0$. The Cayley map $C(z)=i(1-z)/(1+z)$ sends the ball portion into $\overline B(0,\rho)$ and $0$ to $i$. The map
\[
H(w)=\frac{w+\rho^2/w}{1-\rho^2}
\]
sends $\mathbb H\setminus\overline B(0,\rho)$ onto $\mathbb H$ fixing $i$, with derivative $(1+\rho^2)/(1-\rho^2)$ there. Monotonicity of conformal radius gives $s=\log g_s'(0)\le\log((1+\rho^2)/(1-\rho^2))\le4\rho^2$.

The circle arcs from $e^{2i\rho}$ to $-1$ and from $-1$ to $e^{-2i\rho}$ away from $1$ survive. Their harmonic measures from $0$ are each at least
\[
\tfrac12-\tfrac1\pi\arctan H(\tan\rho)\ge\tfrac12-2\rho
\]
by comparison with the deleted half-disk, since $H(\tan\rho)\le3\rho$. Each is also at most $1/2+2\rho$. The driving point lies in the complementary interval between their images. Thus with $\psi_s=\arg g_s(-1)$, $\psi_0=\pi$, continuity of the lifts gives $|\theta_s-(\psi_s-\pi)|\le4\pi\rho$. Up to a first displacement of either angle by $\pi/4$, $|\dot\psi_s|=|\cot((\psi_s-\theta_s)/2)|\le1$. Hence $|\psi_s-\pi|\le4\rho^2$ and $|\theta_s|\le4\pi\rho+4\rho^2\le14\rho<\pi/4$. Neither displacement threshold can be reached. Taking $\rho=r_2$ proves the lemma. $\square$

### 5.2 One Brownian motion and a cumulative clock

**Why the choice of clock matters.** Even a single centered step satisfying the moment bounds below illustrates the problem. Let $\nu$ be the first exit of a standard Brownian motion $Y$ from $(-q,q)$ and set $X=Y_\nu$. Choose $6d=s=q^2/2$ for $X=q$ and $6d=t=3q^2/2$ for $X=-q$. Then $\mathbb E X^2=6\mathbb E d=q^2$, yet the path obtained by switching at $6d$ to a fresh motion has mean at deterministic time $t$ equal to
\[
\mathbb E Y_{6d}
=\frac{\mathbb E(s\wedge\nu)-\mathbb E(t\wedge\nu)}{2q}\le -q/32 .
\]
Indeed $\mathbb E(Y_v X)=\mathbb E(Y_{v\wedge\nu}^2)=\mathbb E(v\wedge\nu)$ by conditioning the bounded stopped martingale and using the Brownian square martingale. For $v=3q^2/4$, $q^2\mathbb P(\nu\le v)\le\mathbb E(Y_{v\wedge\nu}^2)\le v$. Thus the expected difference of the truncated times in reverse order is at least $(v-s)\mathbb P(\nu>v)\ge q^2/16$. The construction below retains the clock used to sample the block even if it runs ahead of the capacity clock.

We construct the coupling in chronological order of **exploration** steps. A step is either one normal block or a whole bridge (possibly truncated at $T$). A normal block starting before $T$ is run to its prescribed vertex even if it straddles $T$. Stop taking steps on reaching $T$ or a prescribed number $K$ of resets, whichever comes first. One can sample any unused tail by the original conditional law. There is no conditioning on the success of any estimate.

> **Lemma 5.2 (Adaptive embedding including bridges).** Write $t_0=0$, $t_{j+1}=t_j+d_j$ and $X_j=\xi^n(t_{j+1})-\xi^n(t_j)$. Suppose that at each step the type and, for a normal block, the scale $\delta_j\in[\delta_{\min},q]$ are determined by the exploration history, with $0<\delta_{\min}\le q<1/4$. Use $E_j$ for expectation under the prescribed conditional law of the next step, $a_j=E_j d_j$ and $\mu_j=E_j X_j$ on normal steps. Assume on these steps
> \[
> \begin{split}
> &0\le d_j\le 2\delta_j^2,\quad |X_j|\le 2\delta_j,\quad
> d_j+X_j^2\ge\delta_j^2,\\
> &|\mu_j|\le C_*q^{1/2}a_j,\qquad
> |E_j X_j^2-6a_j|\le C_* q\delta_j^2 .
> \end{split}
> \]
> Bridges have their original conditional laws, with durations stopped at the remaining horizon if needed. Let $T\ge1$ be fixed. For $q$ sufficiently small depending on $C_*,T$, there is a coupling with **one** standard Brownian motion $\widehat B$ and nondecreasing stopping times $\Lambda_0=0,\Lambda_1,\ldots$ for its independently enlarged filtration. Put $L_j=\Lambda_{j+1}-\Lambda_j$. At a normal step,
> \[
> \widehat B(\Lambda_{j+1})-\widehat B(\Lambda_j)=X_j-\mu_j ,
> \]
> and at a bridge $L_j=6d_j$. Except on an event of probability at most $396q$, simultaneously over every step endpoint up to termination $J$,
> \[
> \max_{i\le J}|\Lambda_i-6t_i|\le 3\sqrt{Tq},\qquad
> \sum_{\substack{j<J\\j\ \mathrm{normal}}}|\mu_j|\le 3C_*T q^{1/2}.
> \]
> This is for the finite lattice process, so a whole block, including the path and all revelations, has a finite conditional distribution. The bounds are independent of the number of segments and of $\delta_{\min}$.

**Proof.** Start with a Brownian motion on $[0,\infty)$ and a sequence of independent uniform random variables independent of it, with fresh variables reserved for each step. Let $\mathcal L_s$ be the usual Brownian filtration enlarged at time zero by all these variables. For the conditional estimates use the **smaller** discrete history $\mathcal H_j$ generated by the exploration to $t_j$, the clocks so far, the Brownian path stopped at $\Lambda_j$ and only the randomizers already used. Inductively $\mathcal H_j\subset\mathcal L_{\Lambda_j}$, and the unused variables are independent of $\mathcal H_j$. By the strong Markov property in $\mathcal L$, $Z_s=\widehat B(\Lambda_j+s)-\widehat B(\Lambda_j)$ is Brownian and independent of $\mathcal L_{\Lambda_j}$, in particular independent of the past and the fresh randomizers jointly.

*Normal step.* Here is an explicit conditional Skorokhod embedding. Under the prescribed law of the block let $p_x$ be the mass of $X_j-\mu_j$ at $x$, and set $m=\sum_{b>0}b p_b=\sum_{a>0}a p_{-a}$. With probability $p_0$ take $L_j=0$. Assign the remaining probability to pairs $(-a,b)$, $a,b>0$, using a fresh uniform, with the following weights given the history
\[
w_{ab}=\frac{(a+b)p_{-a}p_b}{m}.
\]
If $m=0$ only the zero case occurs. The weights sum to $1-p_0$. For a selected pair take $L_j$ to be the first exit time of $Z$ from $(-a,b)$. Exiting at $-a$ has probability $b/(a+b)$ and exiting at $b$ has probability $a/(a+b)$. Summing with the weights recovers every $p_x$. Using another fresh uniform, draw the **entire** block according to its original conditional law given $X_j-\mu_j=Z_{L_j}$, including $d_j$, any ties in the driving increment, and the new exploration state. This preserves the joint conditional law even if duration and driving increment are dependent.

*Bridge.* First sample the entire required bridge using its conditional exploration law and a fresh uniform, independently of the future motion $Z$. Then use the interval of $\widehat B$ of length $6d_j$ starting at $\Lambda_j$. Its length is known in $\mathcal L_{\Lambda_j}$ before any of this interval is read. Thus, given the history and the bridge, the increment has the law of a Brownian increment of that length.

In both cases $\Lambda_{j+1}=\Lambda_j+L_j$ is an $\mathcal L$-stopping time, by the exit-time construction or addition of a nonnegative $\mathcal L_{\Lambda_j}$-measurable duration. This proves the induction and the exploration marginal. In particular $E_j$ gives the conditional law of the simulated exploration step given $\mathcal H_j$. We never require $6t_j$ to be a stopping time. It will be used only in a pathwise comparison.

*Clock estimates.* Set $a_j,\mu_j$ to zero on bridges, and pad by zero increments after termination. Write $\mathcal N$ for the random set of normal step indices. The normal time satisfies $\sum_{j<J,\,j\in\mathcal N} d_j\le T+2q^2\le 2T$ deterministically, so
\[
\mathbb E\sum_{j<J,\,j\in\mathcal N}a_j=\mathbb E\sum_{j<J,\,j\in\mathcal N}d_j\le2T.
\]
The type and decision to continue are $\mathcal H_j$-measurable, so the expectation identity follows by summing conditional expectations of nonnegative variables. Also $\delta_j^2\le 7a_j+C_*q\delta_j^2$ gives $\delta_j^2\le14a_j$ for small $q$, so the expected number of normal steps is finite. There are at most $K$ bridges.

On each normal step $|\mu_j|\le 2C_*q^{1/2}\delta_j^2\le\delta_j$, so $L_j$ is dominated by the first exit of $Z$ from $(-3\delta_j,3\delta_j)$. By optional stopping for $Z_s^2-s$ (first truncate, then use boundedness of the stopped path and integrability of the exit time),
\[
b_j:=\mathbb E[L_j\mid\mathcal H_j]=E_j X_j^2-\mu_j^2,\qquad
|b_j-6a_j|\le 14 C_*q a_j+2C_*^2 q^3 a_j\le 15 C_*q a_j.
\]
In particular $b_j\le7a_j$. Given the selected interval and the Brownian path through elapsed time $s$ on $\{s<L_j\}$, the expected residual time is at most $9\delta_j^2$, by comparison with the remaining exit time from $(-3\delta_j,3\delta_j)$, whose mean starting at $z$ is $9\delta_j^2-z^2$. Integrating $L_j^2=2\int_0^{L_j}(L_j-s)\,ds$ gives
\[
\mathbb E[L_j^2\mid\mathcal H_j]\le18q^2 b_j,\qquad
E_j d_j^2\le 2q^2a_j .
\]

For the $\mathcal H_i$-martingales
\[
U_i=\sum_{j<i,\,j\in\mathcal N}(L_j-b_j),\qquad
V_i=6\sum_{j<i,\,j\in\mathcal N}(a_j-d_j)
\]
the expected sums of conditional variances are bounded respectively by
\[
18q^2\cdot7\cdot2T=252Tq^2,\qquad
6^2\cdot 2q^2\cdot2T=144Tq^2.
\]
Applying the maximal inequality to their squares at level $x^2=Tq$ (first at any finite index, then taking the limit), we have $\max_i |U_i|\le x$ and $\max_i |V_i|\le x$ outside probability $(252+144)q$. Independence of the two martingales is unnecessary. There $\sum_{j<J,\,j\in\mathcal N}a_j\le 2T+x/6\le 3T$, giving the stated drift bound. At **every** endpoint the bridges cancel exactly in
\[
\Lambda_i-6t_i=U_i+V_i+\sum_{j<i,\,j\in\mathcal N}(b_j-6a_j).
\]
The last sum is bounded in absolute value by $45 C_*Tq\le x$ for sufficiently small $q$. This proves the lemma. $\square$

### 5.3 Counting resets using only the coupled prefix

> **Lemma 5.3.** Let $\tau_K$ denote the time of the $K$-th reset, taken as $+\infty$ if there are fewer. Consider the exploration above, with $n$ sufficiently large for the block localization on $[0,T]$. For **any coupling** of its driving angle with a standard Brownian motion $B$, and any integer $K\ge512T$,
> \[
> \mathbb P\left(\tau_K<T,\quad
> \sup_{0\le t\le T\wedge\tau_K}|\xi^n(t)-\sqrt6 B(t)|\le 1/64\right)
> \le \exp\left(-c_{\rm disc}K^2/T+K\log 5\right),
> \qquad c_{\rm disc}=\frac{1}{786432}.
> \]
> In particular for $K_0=\lceil C_{\rm disc}\sqrt{T\log n}\rceil$ with $C_{\rm disc}=\sqrt{20/c_{\rm disc}}$ this is at most $n^{-10}$ for large $n$ at fixed $T$.

**Proof.** Each completed cycle $[\tau_m,\tau_{m+1}]$ before $T$ satisfies at least one of
\[
\tau_{m+1}-\tau_m\ge 1/256,\qquad
\sup_{\tau_m\le t\le\tau_{m+1}}|\xi^n(t)-\xi^n(\tau_m)|\ge 1/16 .
\]
To see this, normalize the domain at $\tau_m$ to the disk with tip $1$. If both inequalities fail, the driving point $\zeta_u=e^{i(\xi^n(\tau_m+u)-\xi^n(\tau_m))}$ stays within $1/16$ of $1$. For $|z-1|\ge1/4$, while $|g_u(z)-1|\ge1/8$ we have $|g_u(z)-\zeta_u|\ge1/16$, so the radial Loewner equation gives $|\partial_u g_u(z)|\le32$. Thus $|g_u(z)-z|<1/8$ throughout by continuation. The entire incremental hull is contained in $B(1,1/4)$.

Choose a midpoint near the antipode on $\partial U_{\tau_m}$ and the intact face chain from $b^n$ to it along a disk radius as in Lemma 3.1. By (2.1) and the mesh bound, the chain stays a distance greater than $1/2$ from $1$ in the cycle's starting coordinates. It is untouched by the hull just localized and remains attached to the target. The midpoint therefore cannot have been lost. This contradicts the renewal test. The argument uses just one old mark and also covers a cycle ending in a single vertex step.

On the event in the lemma the short cycles thus have Brownian displacement from their initial point at least
\[
\frac{1/16-2/64}{\sqrt6}=\frac{1}{32\sqrt6}=2c_B,\qquad c_B=\frac{1}{64\sqrt6}.
\]
Use Brownian stopping times $S_0=0$ and $S_{j+1}=\inf\{t>S_j:|B(t)-B(S_j)|=c_B\}$ for the **Brownian filtration alone**. Every short cycle contains an $S_j$ in $(\tau_m,\tau_{m+1}]$, since otherwise the Brownian path would be within $c_B$ of the same last exit value throughout, with displacement strictly less than $2c_B$. These half-open intervals are disjoint. At most $\lfloor256T\rfloor$ cycles are long, so the event forces $S_N\le T$ for $N=K-\lfloor256T\rfloor\ge K/2$. This implication is pathwise, even for non-stopping $\tau_m$ in Brownian time.

The differences $S_{j+1}-S_j$ are i.i.d. and by reflection $\mathbb P(S_1\le s)\le4e^{-c_B^2/(2s)}$. Using $\lambda=c_B^2N^2/(8T^2)$ and $s=2T/N$ gives
\[
\mathbb P(S_N\le T)
\le e^{\lambda T}\big(e^{-\lambda s}+4e^{-c_B^2/(2s)}\big)^N
=\exp\left(-\frac{c_B^2N^2}{8T}+N\log5\right).
\]
Now $c_B^2/32=c_{\rm disc}$. For $K_0$ as stated the negative term in the resulting exponent is at most $-20\log n$, while $K_0\log5=o_T(\log n)$. $\square$

### 5.4 Unstopped radial driving convergence on $[0,T]$

> **Theorem 5.4.** Fix $T\ge1$ and $R,R_1>0$. Let
> \[
> a_{\rm br}=(\gamma_{\rm arc}-u_b)\Delta_0,\qquad
> r_0=\tfrac14\min\{v/5,u_b,a_{\rm br}\}>0 .
> \]
> For all $n\ge N_{\rm dr}(T,R,R_1)$ there is a coupling of $\gamma^n$ with a standard Brownian motion $B$ for which
> \[
> \mathbb P\left(\sup_{0\le t\le T}|\xi^n(t)-\sqrt6 B(t)|>n^{-r_0}\right)\le n^{-r_0}.
> \]
> We use the continuous lift $W^n(t)=-\exp(i\xi^n(t))$ with $\xi^n(0)=0$.

**Proof.** Use the alternating segments of §5.1, with **one** index $j$ for successive normal blocks and bridges. Take $K=K_0$ from Lemma 5.3, $q=n^{-v}$ and $r_2=n^{-u_b}$. Stop the construction after $K_0$ resets or on reaching the horizon as in Lemma 5.2. On a normal step the angular scale $s$ used in §3 satisfies $\theta_*\le s\le\pi$, so $\delta_j=s q/\pi$ lies between $\theta_*q/(2\pi)$ and $q$. In particular the one-edge overshoot estimates hold, including on the last block straddling $T$. Lemma 3.1 keeps the designated free mark connected throughout a normal block. Hence we do not truncate such a block at an unanticipated reset or at a drop of the separation inside it. The separation is tested again at the next endpoint.

**Conditional moments of a normal block.** Work under the prescribed exploration law at $t_j<T$, with notation $E_j,X_j,d_j$ from Lemma 5.2. Condition on the choice of marks, made from the prefix with deterministic tie breaking. For each normalized real observable $F_\ell$ of §3 the exact discrete martingale and Theorem 4.4 at both endpoints give
\[
|E_j[F_\ell(\theta(t_{j+1}))-F_\ell(\theta(t_j))]|\le C(r,R_1)n^{-s_1}.
\]
The angular separations stay bounded below by a fixed multiple of $\theta_*$, which is sufficient since $\gamma_{\rm arc}<\gamma_0$. The integral equation for the centered angles gives
\[
\Delta\theta_i=-X_j+\cot(\theta_i(t_j)/2)d_j+O(s^{-2}\delta_j d_j).
\]
If the auxiliary configuration was reflected, use $-X_j$ in place of $X_j$ in both rows. By the derivative bounds in Lemma 3.1, the drift error, cubic terms and mixed terms in Taylor expansion cost $O(s^{-3}\delta_j^3+s^{-4}\delta_j^4)=O(q^3)$. Since $s_1=4v$ and $(A_{\rm rad}+6C_{\rm rad})F_\ell=0$, the two rows, in the unreflected convention, are
\[
-B_{\rm rad}(F_\ell)E_j X_j+C_{\rm rad}(F_\ell)E_j(X_j^2-6d_j)=O(q^3).
\]
Cramer's rule with $|B_{\rm rad}|\le C/s$, $|C_{\rm rad}|\le C/s^2$ and $|\det M|\ge c/s^3$ gives
\[
|E_j(X_j^2-6d_j)|\le C s^2q^3\le C' q\delta_j^2,\qquad
|E_j X_j|\le C sq^3\le C'(q/s)\delta_j^2 .
\]
By the block exit criterion $d_j+X_j^2\ge\delta_j^2$, so the first bound implies $\delta_j^2\le14E_j d_j$ for small $q$. Also $q/s\le n^{\gamma_{\rm arc}-v}\le q^{1/2}$. This verifies all the normal-step assumptions of Lemma 5.2, with the constants allowed to depend on the fixed radius and diameter bounds.

**One joint construction.** Apply Lemma 5.2 **once**, across all resets. Keep $\widehat B$ on its cumulative time $\Lambda_j$. At a bridge of duration $d_j$ the time advances by $6d_j$ from $\Lambda_j$, even when $\Lambda_j\ne 6t_j$. All sampling and stopping decisions use the histories of Lemma 5.2. In particular we never discard a piece of Brownian path used to determine a block. By Lemma 5.1, except with probability at most $K_0 C_{\rm br} n^{-a_{\rm br}}$, all bridges started before termination satisfy
\[
d_j\le4r_2^2,\qquad \sup_{t_j\le t\le t_{j+1}}|\xi^n(t)-\xi^n(t_j)|\le14r_2.
\]
This union bound uses the conditional exploration law at each bridge start and also covers a bridge ending at $T$. Together with the clock and drift bounds of Lemma 5.2 the total failure probability so far is at most $396q+K_0 C_{\rm br} n^{-a_{\rm br}}$.

**Comparison at deterministic Brownian times.** Use a single modulus bound on $[0,6T+2]$. Set
\[
H=3\sqrt{Tq}+12q^2+24r_2^2,\qquad w=8\sqrt{H\log n}.
\]
For large $n$, $H<1$. The probability that some two values of $\widehat B$ on this interval at distance at most $H$ in time differ by more than $w$ is bounded by
\[
4\big(1+(6T+2)/H\big)e^{-w^2/(16H)}
\le C_T n^{-3}.
\]
Indeed, both times lie in a window $[kH,(k+2)H]$ and one displacement from its left endpoint exceeds $w/2$. Apply reflection and a Gaussian tail estimate on each deterministic window, using $H\ge n^{-v/2}$ and $v<1/4$. No conditioning on the random endpoints or on a good event is used.

Let $\mathcal G$ be the intersection of the good events. Every $\Lambda_i$ then lies in $[0,6T+2]$ since $t_i\le T+2q^2$. With $\mathcal N$ and $\mathcal A$ the normal and bridge step indices respectively, at each endpoint
\[
\xi^n(t_i)-\widehat B(\Lambda_i)=
\sum_{j<i,\,j\in\mathcal N}\mu_j+
\sum_{j<i,\,j\in\mathcal A}
\big[X_j-(\widehat B(\Lambda_{j+1})-\widehat B(\Lambda_j))\big].
\]
Each bridge summand costs at most $14r_2+w$ because $L_j=6d_j\le24r_2^2$. For any $t\in[t_i,t_{i+1}]\cap[0,T]$ we have
\[
|6t-\Lambda_i|\le 6d_i+3\sqrt{Tq}\le H.
\]
The driving oscillation from $t_i$ is at most $2q$ on a normal block by §3 (including within an edge) and $14r_2$ on a bridge. Thus simultaneously over the **entire prefix**, with $B(t)=\widehat B(6t)/\sqrt6$,
\[
\begin{split}
\sup_{0\le t\le T\wedge\tau_{K_0}}|\xi^n(t)-\sqrt6 B(t)|
&\le 3C_* T q^{1/2}+K_0(14r_2+w)+2q+14r_2+w\\
&\le C_{T,R,R_1}\,(n^{-v/4}+n^{-u_b})\log n
\le n^{-r_0}.
\end{split}
\]
Here $B$ is standard by deterministic Brownian scaling. This construction is a coupling, with no requirement that $\xi^n(t)$ be adapted to $B$ at capacity time $t$. The cumulative error of the time change enters the modulus only through $H$, with no restart at $6\tau_m$.

**Removing the reset cutoff.** Take $n$ large enough that $n^{-r_0}\le1/64$. Lemma 5.3 applies to exactly the prefix just controlled and yields $\mathbb P(\mathcal G,\tau_{K_0}<T)\le n^{-10}$. On $\mathcal G\cap\{\tau_{K_0}\ge T\}$ we already have the desired estimate through $T$. Consequently the full failure probability is at most
\[
396n^{-v}+K_0 C_{\rm br}n^{-a_{\rm br}}+C_T n^{-3}+n^{-10}\le n^{-r_0}
\]
for all sufficiently large $n$. This proves Theorem 5.4. $\square$

**Check on the subdivision.** For the particular fair-turn law in §1 one can also check the same conclusion with a simpler use of Lemma 5.2. At each normal block start choose $c_2^n$ from the *entire current* boundary of $U_{t_j}$, discarding the previous list every time. Now $s=\pi-o(1)$ by Lemma 2.1. The four-terminal argument in Lemma 3.1 requires only that all three marks stay in the intact target block for this one step. It does not require any of them to be on a boundary from a previous step. The forced-turn rule is unchanged even if an older list becomes empty inside the block. Thus the conditional moment proof applies throughout, with no bridges and no reset cutoff in this subdivision. Lemma 5.2 through $T$ and the same modulus bound then give the displayed rate with the bridge and cutoff terms omitted. The preceding proof treats the original subdivision explicitly, including its bridges.

---

## 6. Radial SLE derivative estimate on the whole interval

Write $f_t$ for the inverse of the mapping-out function of radial $\mathrm{SLE}_6$ in the disk. We need the following estimate without stopping at an antipodal cutoff.

> **Theorem 6.1 (Unstopped radial $\mathrm{SLE}_6$ derivative bound).**  
> Let $(f_t,W_t)$ be the radial $\mathrm{SLE}_6$ inverse maps and driving points in $(\mathbb{D}, -1, 0)$ driven by $W_t = -e^{i\sqrt{6} B_t}$. For every $T \ge 1$, there exists a constant $C_{\mathrm{der}}(T) < \infty$ such that for every $d_* \in (0, 1/8]$,
> \[
> \mathbb{P}\!\left(\forall\, d \in (0, d_*],\; \sup_{t \in [0, T]} d\,\big|f_t'\big((1 - d) W_t\big)\big| \;\le\; 50\, d^{1/100}\right) \;\ge\; 1 - C_{\mathrm{der}}(T)\, d_*^{1/60}.
> \]

**Proof.** To use Theorem 5.4 on all of $[0,T]$ in §7 we need the derivative bound on that same interval. The exponents $\lambda$ and $r$ in this calculation are local to §6. Some algebraic identities are also checked in [verify_radial_sle.py](verify_radial_sle.py).

**Step 1. A backward radial martingale.** Start with general driving variance $\kappa>0$. Fix $t > 0$ and $d \in (0, 1/4]$. For a continuous driving path the inverse map at time $t$ is obtained by solving the negative of the forward vector field with the driver in reverse order. Rotate the terminal driving point to $1$. The reversed driver is $W_{t-s}/W_t$, whose law for $0\le s\le t$ is that of $e^{i\sqrt{\kappa}\widetilde B_s}$ by reversal of Brownian increments. Thus, letting $\tilde{f}_s$ solve the backward radial Loewner ODE
\[
\partial_s \tilde{f}_s(z) = \tilde{f}_s(z)\,\frac{\tilde{f}_s(z) + \widetilde{W}_s}{\tilde{f}_s(z) - \widetilde{W}_s}, \qquad \tilde{f}_0(z) = z, \qquad \widetilde{W}_s = e^{i\sqrt{\kappa}\widetilde{B}_s},
\]
we have $|f_t'((1-d)W_t)| \overset{d}{=} |\tilde{f}_t'(z_0)|$ at $z_0 := 1 - d$. Put $Z_s := \tilde{f}_s(z_0)/\widetilde{W}_s =: e^{-a_s + i y_s}$ ($a_0 = -\log(1-d) \in [d, 2d]$, $y_0 = 0$) and $D_s := \cosh a_s - \cos y_s =: A_s + \mathsf B_s$, where $A_s := \cosh a_s - 1 \ge 0$ and $\mathsf B_s := 1 - \cos y_s \in [0, 2]$. Then
\[
da_s = \frac{\sinh a_s}{D_s}\,ds, \qquad dy_s = -\frac{\sin y_s}{D_s}\,ds - \sqrt{\kappa}\,d\widetilde{B}_s, \qquad
\partial_s \log\frac{|\tilde{f}_s'(z_0)|}{|Z_s|} = -\frac{\cosh a_s \cos y_s - 1}{D_s^2}.
\]
In particular, $a_s$ is strictly increasing, so $a_s \ge a_0 > d$ and $D_s \ge \frac{1}{2} d^2$ **deterministically** for all $s \in [0, t]$. For any $\nu \in \mathbb{R}$, set
\[
\lambda := \nu\!\left(2 + \frac{\kappa}{2} - \frac{\kappa}{2}\nu\right), \qquad \mu := -\frac{\kappa}{2}\nu^2, \qquad c_0 := \frac{\kappa}{2}\nu^2 - \nu,
\]
and define
\[
M_s := e^{c_0 s}\left(\frac{|\tilde{f}_s'(z_0)|}{|Z_s|}\right)^\lambda (\sinh a_s)^\mu D_s^\nu.
\]
Itô's formula gives, with $V_s=-\sqrt\kappa\,\nu\sin(y_s)/D_s$,
\[
d\log M_s= V_s\,d\widetilde B_s-\tfrac12 V_s^2\,ds,\qquad
\frac{d M_s}{M_s}=V_s\,d\widetilde B_s .
\]
Indeed the drift of the logarithm is
\[
c_0-\lambda\frac{\cosh a_s\cos y_s-1}{D_s^2}
+\mu\frac{\cosh a_s}{D_s}
+\nu\left[\frac{\sinh^2a_s-\sin^2y_s}{D_s^2}
+\frac{\kappa}2\left(\frac{\cos y_s}{D_s}-\frac{\sin^2y_s}{D_s^2}\right)\right],
\]
which reduces to $-V_s^2/2$. The deterministic bound $|V_s|\le 2\sqrt{\kappa}|\nu|/d^2$ gives Novikov's condition on each fixed interval. Hence $M_s/M_0$ is a true martingale defining $d\mathbb Q=(M_t/M_0)\,d\mathbb P$ up to time $t$.

**Step 2. The tilted moment.** Substituting $\kappa = 6$ and $\nu = 5/9$ yields
\[
\lambda = \frac{50}{27}, \qquad \mu = -\frac{25}{27}, \qquad c_0 = \frac{10}{27}, \qquad r := -\frac{\mu + 2\nu}{2} = -\frac{5}{54}.
\]
By Girsanov's theorem, under $\mathbb{Q}$ we have $d\widetilde{B}_s = dB_s^{\mathbb{Q}} - \frac{5\sqrt{6}}{9}\frac{\sin y_s}{D_s}\,ds$, so $dy_s = \frac{7}{3}\frac{\sin y_s}{D_s}\,ds - \sqrt{6}\,dB_s^{\mathbb{Q}}$. Applying Itô's formula to $D_s^r$ (using $\sinh^2 a_s = A_s(A_s + 2)$ and $\sin^2 y_s = \mathsf B_s(2 - \mathsf B_s)$) gives
\[
\mathrm{drift}_{\mathbb{Q}}(D_s^r) = r D_s^{r-2} P(A_s, \mathsf B_s), \qquad
P(A, B) = A^2 - 3AB + 5A - \frac{37}{18} B^2 + \frac{10}{9} B.
\]
With $D=A+B$, since
\[
P(A, B) - \left(\frac{10}{9} D - 4 D^2\right) = 5 A^2 + 5 AB + \frac{35}{9} A + \frac{35}{18} B^2 \;\ge\; 0 \qquad \forall\, A, B \ge 0
\]
and $r = -5/54 < 0$, we obtain
\[
\mathrm{drift}_{\mathbb{Q}}(D_s^r) \;\le\; -\frac{25}{243}\, D_s^{r-1} + \frac{10}{27}\, D_s^r.
\]
Because $D_s \ge d^2/2$ and $\dot a_s\le\coth(a_0/2)$, all coefficients here are bounded for fixed $d$ and bounded time and the martingale part of $D_s^r$ has mean zero. Setting $g(t) := e^{-(10/27)t}\,\mathbb{E}_{\mathbb{Q}}[D_t^r] > 0$, Jensen's inequality (since $(r-1)/r = 59/5 > 1$) yields
\[
g'(t) \;\le\; -\frac{25}{243}\, e^{-(10/27)t}\,\mathbb{E}_{\mathbb{Q}}[D_t^{r-1}] \;\le\; -\frac{25}{243}\, e^{4t}\, g(t)^{59/5} \;\le\; -\frac{25}{243}\, g(t)^{59/5}.
\]
Dividing by $g(t)^{59/5}$ and integrating over $[0, t]$ (using $\frac{54}{5}\cdot\frac{25}{243} = \frac{10}{9}$) gives the uniform coming-down-from-infinity bound
\[
g(t) \;\le\; \left(\frac{9}{10}\right)^{5/54} t^{-5/54} \qquad \forall\, t > 0.
\]

**Step 3. Moment bound on $|f_t'((1-d)W_t)|^{50/27}$.** Since $|Z_t| = e^{-a_t}$,
\[
|\tilde{f}_t'(z_0)|^{50/27} = e^{-(10/27)t}\, M_t\, e^{-(50/27)a_t}\, (\sinh a_t)^{25/27}\, D_t^{-5/9}.
\]
For $a>0$ and $D=\cosh a-\cos y$, the elementary estimate
\[
\frac{e^{-(50/27)a}(\sinh a)^{25/27}D^{-5/9}}{D^{-5/54}}
=\left(\frac{e^{-4a}\sinh^2 a}{D}\right)^{25/54}
\le \left(e^{-4a}(\cosh a+1)\right)^{25/54}\le 2^{25/54}
\]
uses $D\ge\cosh a-1$. At time zero, $D_0=d^2/(2(1-d))$ and
\[
M_0=(1-d)^{-50/27}(\sinh a_0)^{-25/27}D_0^{5/9}\le C d^{5/27}.
\]
Changing measure and using Step 2, for $t>d^2$ we obtain
\[
\mathbb E_{\mathbb P}|f_t'((1-d)W_t)|^{50/27}
\le 2^{25/54} M_0\,e^{-(10/27)t}\mathbb E_{\mathbb Q}D_t^{-5/54}
=2^{25/54}M_0\,g(t)\le C_1(d^2/t)^{5/54}.
\]
For $t \in [0, d^2]$, $|\partial_s \log|\tilde{f}_s'(z_0)|| \le \frac{2}{d} + \frac{2}{d^2} \le \frac{4}{d^2}$ deterministically, so $|f_t'((1-d)W_t)| \le e^4$. Hence for all $t \ge 0$ and $d \in (0, 1/4]$,
\[
\mathbb{E}_{\mathbb{P}}\!\left[|f_t'((1-d)W_t)|^{50/27}\right] \;\le\; C_2 \left(\frac{d^2}{t + d^2}\right)^{5/54}.
\]

**Step 4. Uniformity in time and depth.** For $d\in(0,1/4]$ set $h_d=d^2/(15360\log(1/d))$ and $t_k=k h_d$ for $k=0,\dots,K_d=\lceil T/h_d\rceil$. By Markov's inequality at the threshold $d^{-99/100}$,
\[
\sum_{k=1}^{K_d} \mathbb{P}\!\left(d\,|f_{t_k}'((1-d)W_{t_k})| > d^{1/100}\right) \;\le\; C_2\, d^{(50/27)(99/100) + 5/27} \sum_{k=1}^{K_d} (k h_d + d^2)^{-5/54} \;\le\; C_3 T^{49/54} \log(1/d)\, d^{1/54},
\]
since $\frac{50}{27}\cdot\frac{99}{100} + \frac{5}{27} - 2 = \frac{1}{54} > 0$. Let $\mathcal M_d$ be the event that at all grid times $t_k$, $0\le k<K_d$, one has
\[
\sup_{0\le u\le h_d}|\sqrt6(B_{t_k+u}-B_{t_k})|\le d/16.
\]
By reflection each failure probability is at most $4\exp(-d^2/(2\cdot6\cdot256h_d))=4d^5$, so $\mathbb P(\mathcal M_d^c)\le C T\log(1/d)d^3$.

On $\mathcal{M}_d$, for any $t \in [0, T]$ choose $t_k \in \{0, h_d, \dots, (K_d-1)h_d\}$ with $u := t - t_k \in [0, h_d]$. Factor $f_t = f_{t_k} \circ \tilde{h}_u$, where $\tilde{h}_s$ solves the backward radial Loewner ODE driven by $W(t - s)$. Put $z_0 := (1-d)W_t$, $z_s := \tilde{h}_s(z_0)$. Because $|z_s| \le 1 - d$ for all $s \in [0, u]$, we have $|z_s - W(t-s)| \ge d$, so $|\partial_s z_s| \le 2/d$ and $|\partial_s\log|\tilde{h}_s'(z_0)|| \le 4/d^2$. Hence $|z_u - z_0| \le 2 h_d/d \le d/16$, $|\tilde{h}_u'(z_0)| \le e^{4 h_d/d^2} \le 2$, and $|z_u - (1-d)W_{t_k}| \le d/16 + d/16 = d/8$. By Koebe's distortion theorem on $B((1-d)W_{t_k}, d) \subset \mathbb{D}$, $|f_{t_k}'(z_u)| \le \frac{1 + 1/8}{(1 - 1/8)^3} |f_{t_k}'((1-d)W_{t_k})| < 2 |f_{t_k}'((1-d)W_{t_k})|$. The chain rule gives $d|f_t'((1-d)W_t)| \le 4 d|f_{t_k}'((1-d)W_{t_k})| \le 4 d^{1/100}$ (and for $t_k = 0$, $d|\tilde{h}_u'(z_0)| \le 2d \le 4 d^{1/100}$).

Finally, apply this to $d_m := 2^{-m}$ for all $m \ge m_*$ (where $d_* \le d_{m_*} < 2d_*$). For any $d \in [d_{m+1}, d_m]$, Koebe's distortion theorem on $B((1-d_m)W_t, d_m) \subset \mathbb{D}$ gives $|f_t'((1-d)W_t)| \le \frac{1+1/2}{(1-1/2)^3} |f_t'((1-d_m)W_t)| = 12 |f_t'((1-d_m)W_t)|$, so
\[
d\,|f_t'((1-d)W_t)| \;\le\; 12 d_m\,|f_t'((1-d_m)W_t)| \;\le\; 48 d_m^{1/100} \;\le\; 48 \cdot 2^{1/100} d^{1/100} \;<\; 50\, d^{1/100}.
\]
Summing the exceptional probabilities over $m \ge m_*$ gives $\le C_5(T) \log(1/d_*)\, d_*^{1/54} \le C_{\mathrm{der}}(T)\, d_*^{1/60}$. $\square$

---

## 7. From driving functions to curves

**Part (1).** Fix $T\ge1$. Use the disk comparison of [Johansson Viklund](https://arxiv.org/abs/1205.5734v2), Lemma 3.4, in the form in [BR](https://arxiv.org/abs/2407.10243v3), Lemma 5.2, Remark 5.3 and the radial application in Appendix 7. We spell out the scale at which the tip estimate is needed. Use the lattice slit for the first Loewner pair and radial $\mathrm{SLE}_6$ for the second. In that lemma take derivative parameter $99/100$, $L=2>1+99/100$, $p=1/4<1/L$ and tip exponent $1/32$.

* By Theorem 5.4, with probability at least $1-n^{-r_0}$ the driver error is at most $\epsilon_n=n^{-r_0}$ in angle, hence also in chord length.
* Theorem 6.1 gives $d|f_t'((1-d)W_t)|\le 50d^{1/100}$ simultaneously for $t\le T$ and $0<d\le\epsilon_n^{1/4}$, except with probability at most $C_T n^{-r_0/240}$.
* The comparison scale is $\bar\delta_n=C_0\max\{\epsilon_n^{1/400},\epsilon_n^{1/2}\}=C_0 n^{-r_0/400}$ with $C_0$ as in BR. Since $r_0\le s_1/80$ and $s_1<\beta^2/48$ for the interior exponent $\beta$ of (4.1), we have $\bar\delta_n\ge h^{\beta/1000}$ for large $n$. By [Proposition C.1](arm_estimates.md) the tip structure modulus of $\widetilde\gamma^n$ at $\bar\delta_n$ is at most $\bar\delta_n^{1/32}$ except with probability at most $C_T n^{-r_0/51200}$. In applying this marginal bound, any continuation after the last coupled step is drawn from the original conditional law.

On the intersection, the comparison gives
\[
\sup_{t\le T}|\widetilde\gamma^n(t)-\widetilde\gamma(t)|
\le C_T\max\{\epsilon_n^{1/12800},\epsilon_n^{1/64}\}
=C_T n^{-r_0/12800}.
\]
All constants here may also depend on the fixed geometric bounds. The union of the three exceptional events has probability $O_T(n^{-r_0/51200})$. Thus we may take $u_{\mathbb D}=r_0/102400$ for large $n$. The same exponent is valid for $p_U(\gamma^n)$ using the same time parameter and waiting at the start for the duration of the stub. Indeed the extra $O_R(h^{1/8})$ in (2.1) is absorbed in the strict loss of exponent.

**Part (2).** Write $\psi_U=p_U^{-1}$. BR, Lemma 5.12, Remark 5.13 and the radial normalization following Lemma 7.1, give
\[
\|\psi_U-\psi\|_{\overline{\mathbb D}}\le C_\Omega h^{\alpha^2/100}.
\]
The approximation here is the inner domain $U^n$ of §1.1. A constant multiple of the mesh in its definition only changes the prefactor and threshold. For $z=\gamma^n(t)$ on the lattice path, (2.1) gives $|p_U(z)-p_D(z)|\le C_R h^{1/8}$. Therefore on the event of Part (1),
\[
|\gamma^n(t)-\gamma(t)|\le
 C_\Omega h^{\alpha^2/100}+\|\psi\|_\alpha
 (C_R h^{1/8}+n^{-u_{\mathbb D}})^\alpha .
\]
Here $\|\psi\|_\alpha$ denotes the Hölder seminorm. On the initial stub we can use $z=a^n$ in this calculation, increasing the disk error by $O_R(h^{1/2})$ and the plane error by $O(h)$. The strict loss in $\lambda=\tfrac12\min\{\alpha^2/100,\alpha u_{\mathbb D}\}$ absorbs the constants and gives Part (2). $\square$

## 8. First entrance into the target ball

Uniform approximation at equal capacities does not by itself control first entrance. We estimate how far the **discrete** curve can travel between first hitting two close circles. This argument uses only its unconditional law.

Fix $0<\varepsilon<\operatorname{dist}(b,\partial\Omega)$ and take
\[
T=\max\{1,\log(8(R_1+1)/\varepsilon)\}.
\]
Both $\gamma$ and $\gamma^n$ have hit their respective balls of radius $\varepsilon/2$ by $T$ for large $n$. Indeed the initial conformal radii are at most $R_1+1$ by the diameter bound and Schwarz's lemma. At $T$ the radii have decreased by the factor $e^{-T}$. The distance from the target to the new boundary is at most that conformal radius. The initial boundaries are farther away, by §1.1, and every other boundary point belongs to the trace up to $T$. This uses the boundary of the target component also when the continuum trace is nonsimple. The conclusion concerns a visit by time $T$ and places no restriction on the tip at time $T$.

> **Lemma 8.1.** Put $\delta=n^{-\lambda}$ and $\ell=\delta^{1/8}$. For $t_+=\tau^n_{\varepsilon+4\delta}$ and $t_-=\tau^n_{\varepsilon-2\delta}$,
> \[
> \mathbb P\{\operatorname{diam}\gamma^n[t_+,t_-]>\ell\}
> \le C_{\Omega,b,\varepsilon}\delta^{11/80}.
> \]
> The same bound holds with both stopping circles centered at $b$.

**Proof.** The path approaches $z=\gamma^n(t_+)$ from macroscopic distance. On the indicated event it goes out again from $z$ to distance $\ell/2$ before $t_-$. Up to that time the two passages and all their adjacent faces have distance at least $\varepsilon-3\delta$ from $b$ because $|b^n-b|=O(h)$ and $h=o(\delta)$. They are in the interior of the original percolation domain near $z$. In fact a fixed slightly larger closed ball about $b$ than the stopping ball is contained in $U^n$ for large $n$, by the exterior connection condition and $b\in U^n$. Use the circle of radius $\varepsilon-4\delta$ about $b$ as an artificial inner wall. We have $\operatorname{dist}(z,\text{wall})\le9\delta$. We detail the application of the boundary sum (A.4) so it does not assume rotational invariance of a lattice estimate at a tilted line.

Cover the wall by a fixed number of overlapping compact subarcs in the inner sides of annular sectors
\[
 b+(\varepsilon-4\delta)e^{i\theta}
 \{w:1<|w|<1+\kappa,\ |\arg w|<\pi/4\}.
\]
Here $\kappa>0$ is fixed small enough that the sectors lie in a compact subset of $\Omega$, and the chosen subarcs stay a fixed positive distance from the corners. Use the disk map of each sector at a fixed interior pole in template coordinates, then a half-plane chart as in Appendix A. Near each subarc it and its inverse are uniformly Lipschitz by reflection across the smooth circular arc, since these are scaled copies of finitely many fixed patches. We can subdivide so that all charts are bounded on the enlarged patches.

In each sector take the component of the inner hexagon approximation containing its pole, filling holes. Explicitly, take closed cells contained in the open sector and keep their edge-connected component at the pole. The core at distance $>2h$ from the sides is connected for small $h$ (in polar coordinates the radial interval is trimmed at both ends and the allowed angle at each radius is an interval containing the bisector). All its points belong to this component by following paths in the core. An omitted neighboring cell at any boundary edge must meet the complement of the sector and gives an exterior connection of diameter $O(h)$ through that cell. Since the sector is simply connected, filling any enclosed holes stays in it. Hence (2.1) gives $O(h^{1/8})=o(\delta)$ error between the true and discrete charts there, with the maps aligned at the pole. In particular the two passages, restricted to the patch within distance $O(\ell)$ of $z$, have all their adjacent faces in this lattice sector, by the buffer of width $\delta$ at the inner wall.

Take a deterministic real net at spacing $\delta$ on each chart interval. In the lattice chart, for some net point $x$ near the projection of $z$ the path makes two disjoint crossings from radius $C\delta$ to $c\ell$ about $x$, with fixed constants. Indeed the approach and departure both leave a physical ball of radius $\ell/3$ about $z$ and meet at $z$ inside the small chart disk. Trimming to the band separates the two passages. For each candidate $x$ choose the representation of Appendix B with reference path avoiding the corresponding deterministic physical neighborhood of radius $O(\ell)$, which is separated from both terminals. On these passages all interface edges have two internal colors. By B.1 there must be three disjoint arms using both colors, between radii $C'\delta$ and $c'\ell$ in the lattice chart, with constants allowing for the trimming. Independent colors can be extended to the entire sector for this test. The probability for this $x$ is thus bounded by $\pi_3(x;C'\delta,c'\ell)$ of Appendix A. The representation can be chosen separately for each fixed center, since we only sum marginal bounds.

We have $\delta\gg h^{\beta/1000}$ by §7. Splitting the net into $O(\ell^{-1})$ intervals of length $c'\ell$ and using (A.4) in each gives
\[
 C\ell^{-1}(\delta/\ell)^{3/10}
 = C\delta^{-1/8+(7/8)(3/10)}
 = C\delta^{11/80}.
\]
All buffers allow $O(h)$ changes of the center. $\square$

**Transfer to the one-step restart.** Give the connectors of §3.1 the time intervals of the approaches they replace, using any increasing continuous traversal. An entrance already at $w$ requires no replacement. This is only a time change for comparing stopped curves. We do not identify the two capacity parameters.

Consider a replacement starting at $t\le T$ with $w\ne e_t$. Take the transverse crosscut $Q$ constructed in §2 at the last graph bridge into the intact block. In the **initial** disk chart $p_D$ it has diameter $O_R(h^{1/4})$, hence less than $\bar\delta_n$ for large $n$. Indeed any connected arc of diameter $O(h)$ has this bound in that chart by the same near-boundary versus interior argument as for a hexagon in Lemma 2.1. The continuation from $w$ must cross $Q$ and does so just at the midpoint of the bridge. Until then $Q$ remains a crosscut of each further slit domain separating its tip from $b^n$. Its endpoints are on the past up to time $t$ or on the original boundary, so the terminal portion in the tip modulus contains the whole approach from $w$ up to the current tip. This conclusion holds also when there is no earlier path contact with the crosscut.

On the tip event of §7, the approach up to that crossing or $T$, whichever comes first, therefore has diameter at most $\bar\delta_n^{1/32}$ in the initial disk, by continuity. The last half-edge to $e_t$, if needed, adds at most $O_R(h^{1/4})$. This holds simultaneously for every replacement because the tip modulus is uniform in time and in the crosscut. By (2.1) and the physical map comparison of §7,
\[
 \sup_{s\le T}|\gamma_{\rm res}^n(s)-\gamma^n(s)|
 \le h+C_\Omega h^{\alpha^2/100}
       +C_\Omega(\bar\delta_n^{1/32}+h^{1/8})^\alpha
 =o(n^{-\lambda}).
\]
Here each connector stays within $h$ of its starting vertex even if its interval straddles $T$. Only replacements made while the target has its intact neighborhood are needed, as guaranteed on this horizon by §1.1. The same argument works if the lattice entrance stub is omitted.

**Part (3).** Work on the joint good event of §7 and Lemma 8.1. Write $\gamma_{\mathrm{lat}}$ for either $\gamma^n$ or $\gamma_{\rm res}^n$ in the indicated parametrization. For all $t\le T$ each of $\gamma_{\mathrm{lat}}(t)$ and $\gamma(t)$ differs from $\gamma^n(t)$ by at most $\delta$ for large $n$. The two distances to the respective targets thus each differ from $|\gamma^n(t)-b^n|$ by at most $2\delta$. Both stopping times lie in $(t_+,t_-]$, since before and at $t_+$ the distances are at least $\varepsilon+2\delta$, while at $t_-$ they are at most $\varepsilon$.

Use the identity time change until $t_+$ and map the remaining intervals linearly onto one another. Any two locations of $\gamma^n$ in that last interval are within $\ell$ of one another. The triangle inequality through these two locations gives uniform error at most $2\delta+\ell$, plus $O(h)$ if the entrance stub is removed as in §1.1.

With $u=\lambda/10$ this bound is less than $\eta^u$ for small $\eta$. The failure probability is at most
\[
 n^{-\lambda}+C n^{-11\lambda/80}\le C'\eta^u,
 \qquad h=1/n=2\eta/\sqrt3 .
\]
This gives the stated stopped-curve estimate. $\square$

## 9. Checks and limitations

[verify_radial_sle.py](verify_radial_sle.py) uses NumPy and SymPy. Run it with Python 3. It checks identities in §§3, 5 and 6 and the exponent arithmetic in §§7–8. It also enumerates three finite centered laws, including a law with an atom at zero and different durations at the same increment. Their respective mean exit times are $9/5,0,2$. The variance coefficients are $252$ and $144$. The derivative moment conversion uses $2^{25/54}\simeq1.378370$ and the grid power is $1/54$. In the two ranges of §3 the sampled minima of $s^3|\det M|$ are $0.694670$ and $1.359063$, each over $16{,}200$ cases. The grid and the fixed-seed Euler–Maruyama calculation are diagnostics only. The bounds used in the argument are analytic.

[verify_exploration.py](verify_exploration.py) checks the finite graph identities in §§1, 3–5 and 8 by enumerating all colorings of two small domains. It compares the whole radial path distribution from the chronological color rule with the odd-terminal graph law. For two choices of marked triples it checks the prefix probabilities and conditional matching counts on the intact target block. It also compares the chordal path in the same colors through the last vertex cut where each destination survives.

| Cells | Colorings | Distinct radial paths | Four-terminal prefix tests | Of these, delayed entrance | Chordal comparisons |
|---:|---:|---:|---:|---:|---:|
| 7 | 128 | 88 | 67 | 31 | 2,304 |
| 10 | 1,024 | 520 | 148 | 64 | 22,528 |

For one cyclic triple the discrete contour identity in §4 holds by exact integer counts at the $6$ and $10$ interior vertices, respectively. The same enumeration tests every first loss of the old list for which the target block survives and the target lies off the removed face. It checks that following the indicated side of that face reaches the graph entrance and that the continuation from it has the fresh block law. There are $4$ such prefixes on the first domain and $32$ on the second, including $2$ and $16$ with a nontrivial connector. These finite checks do not establish any uniform-in-mesh estimate.

The stopped estimate depends on the specified lattice law and approximation, the Hölder assumption and strict containment of the target ball. In particular no quantitative stopped estimate for arbitrary outward cusps or for circles meeting the original boundary follows here. The positive exponent uses RSW constants and is not evaluated numerically. This submission concerns the single radial path. It leaves the loop ensemble and the sharp planar one-arm asymptotic open.
