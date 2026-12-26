# A conditional bound on the regular part of marginality

The main argument in [the solution](solution.md) takes $\Lambda>0$ as an explicit assumption. This note gives an alternative sufficient condition for this step. It quantifies how much of a double-well contribution could be offset by a deficit in the regular part at finite $y$. The exponents in this bound and the formal double-well contribution coincide at $b=5/2$.

## Statement and inputs

Use the equations in §2.1, including $\Delta(y)=1$ for all sufficiently large $y$, and suppose $D_P(y)\sim Cy^{-b}$, $C>0$, $5/2<b<3$. Define $\Lambda=1-\Delta_{\rm bulk}$ as in §2.2. We do **not** take its strict positivity or the exhaustion of the remainder as inputs to this estimate.

Assume a regular realization of the forward equation with the following properties.

* Draw $m$ with density $P_m$. At some finite $y_0$ in the active band, start $U_{y_0}$ with conditional density $P(y_0,\cdot\,;m)$ and finite second moment. The nonexplosive forward diffusion
$$
 dU_t=2tD_P(t)\mu(t,U_t;m)\,dt+\sqrt{2D_P(t)}\,dW_t
$$
has conditional densities $P(t,\cdot\,;m)$ uniformly bounded in $t,m$, and limiting law $P_\infty(\cdot\,;m)$.
* On finite intervals the solution has the derivatives needed for Itô's formula for $\mu$ and $\mu_u$, with $\mu_u\ge0$ and $Q(y_0)<\infty$. For almost every fixed $m$, $\mu$ and $\mu_u$ tend locally uniformly off $u=0$ to $x^*(u,m)$ and $g(m,u)=1/a(m,u)$ respectively.

For the scaled boxes in Step 2a, we will obtain, for each fixed $R>1$,
$$
\boxed{\quad \Delta_R(y)\le \Lambda+K_R y^{(1-b)/6} .\quad} \tag{1}
$$
Here and below the bounds are for sufficiently large $y$, and constants may depend on the solution. If, in addition, **one** such box has $\Delta_R(y)\ge c_R y^{(5b-13)/2}$ with $c_R>0$, then $\Lambda>0$. This lower bound follows from the local matching in Step 2a with $P_0>0$ and $\mathcal I_R>0$. It is an extra hypothesis about the solution in parts 1–3. Part 4 gives sufficient conditions for this lower bound using finite-time positivity and regularity.

## 1. Comparison along the forward diffusion

Write $\mathbb E_y$ for conditional expectation given the history through $y$, including $m$. Set $M_t=\mu(t,U_t;m)$ and $G_t=\mu_u(t,U_t;m)$. The backward PDE and its derivative give
$$
dM_t=\sqrt{2D_P(t)}G_t\,dW_t,\qquad
dG_t=-2tD_P(t)G_t^2\,dt+\sqrt{2D_P(t)}\mu_{uu}(t,U_t;m)\,dW_t .
$$
Since $\mathbb E G_t^2=1/J^2$ and $\int_{y_0}^\infty D_P(t)\,dt<\infty$, $M_t$ is a square-integrable martingale bounded in $L^2$. The field converges almost surely and in $L^2$ to $U_\infty$. Indeed, its noise has finite total variance and its drift has integrable $L^2$ norm since $\int_{y_0}^\infty tD_P(t)\,dt<\infty$. The joint density of $(m,U_\infty)$ inherits the uniform bound on the finite-time densities, so $U_\infty\ne0$ almost surely. The terminal hypotheses therefore identify the limits
$$
 X=x^*(U_\infty,m)=\lim_t M_t,\qquad g_\infty=g(m,U_\infty)=\lim_t G_t .
$$
In particular $M_y=\mathbb E_y X$. The nonnegative local supermartingale $G_t$ is a supermartingale by localization and conditional Fatou. Thus $G_y\ge H_y:=\mathbb E_y g_\infty\ge0$, and $g_\infty$ is in $L^2$ by Fatou. Orthogonality of conditional expectation gives
$$
\frac{\Lambda}{J^2}
=\mathbb E(G_y^2-H_y^2)-\mathbb E\big[(g_\infty-H_y)^2\big] . \tag{2}
$$
The first integrand is nonnegative everywhere. A quantitative bound on the subtracted variance is needed when the contribution of a fixed box decays.

## 2. Bounding the variance

Use the scales
$$
\sigma^2=2\int_y^\infty D_P(t)\,dt,\quad
\delta=\sigma^{2/3}\asymp y^{(1-b)/3},\quad
L=2\int_y^\infty tD_P(t)\,dt=O(y^{2-b})=O(\delta) .
$$
Put $r(m,u)=|m|+|u|^{2/3}$ and $r_y=r(m,U_y)$. The cubic and the global branch give
$$
|x^*|\lesssim\sqrt r,\qquad g\lesssim r^{-1},\qquad
|\partial_u g|=|x^*|/a^3\lesssim r^{-5/2}\quad(u\ne0).
$$
Indeed $|x^*|\le\sqrt{6\max(-m,0)}+(6|u|)^{1/3}$, while $a\ge|m|$, $|x^*|^2\le3a$ and $|u|\lesssim a^{3/2}$. At $u=0$, $m<0$, the two one-sided values of $g$ coincide. These derivative bounds therefore apply to differences across the cusp by splitting the interval at zero.

For $\Delta U=U_\infty-U_y$, let $A=\mathbb E_y|\Delta U|^4$. This is finite since $U_\infty\in L^2$ gives $X\in L^4$, so $M_t=\mathbb E_t X$ is bounded in $L^4$. Jensen's inequality on the drift integral with weights $2tD_P(t)/L$, together with the Gaussian fourth moment of the future noise, gives
$$
 A\lesssim \sigma^4+L^4\mathbb E_y|X|^4
 \lesssim \sigma^4+L^4(r_y^2+A^{1/3}).
$$
The second inequality uses $|X|^4\lesssim r_y^2+|\Delta U|^{4/3}$. Absorbing the last term by Young's inequality costs $O(L^6)$, hence
$$
 A\lesssim \sigma^4+L^4r_y^2+L^6\lesssim\delta^6+\delta^4r_y^2 . \tag{3}
$$

Approximate $g_\infty$ by $g_\delta(m,U_y)$, where $g_\delta=\min(g,\delta^{-1})$. The volume of $\{r(m,u)\le v\}$ in $dm\,du$ scales as $v^{5/2}$, so integration against either bounded joint density is bounded for nonnegative radial functions by a constant times integration against $v^{3/2}dv$.

* Clipping $g_\infty$ has mean square cost $O(\int_0^{O(\delta)}v^{-2}v^{3/2}\,dv)=O(\delta^{1/2})$.
* For $r_y\le\delta$ the squared difference of the two clipped values is at most $\delta^{-2}$ on an event of probability $O(\delta^{5/2})$.
* For $r_y>\delta$ and $|\Delta U|\le c r_y^{3/2}$ with small fixed $c$, $r$ stays comparable to $r_y$ along the segment. The contribution from this event to the conditional mean square difference is at most a constant times $r_y^{-5} A^{1/2}\lesssim\delta^2 r_y^{-4}$. On the complementary displacement event use the clip and the fourth-moment probability bound to get $\delta^{-2}A/(c^4r_y^6)\lesssim\delta^2r_y^{-4}$. Integrating either estimate costs $O(\delta^2\int_\delta^\infty v^{-4}v^{3/2}\,dv)=O(\delta^{1/2})$.

Since $H_y$ minimizes the mean square error among estimators measurable at $y$, we obtain
$$
\mathbb E[(g_\infty-H_y)^2]\le
\mathbb E[(g_\infty-g_\delta(m,U_y))^2]=O(\delta^{1/2}). \tag{4}
$$

## 3. Restriction to the double-well box

Let $E_R$ be the event defining $\Delta_R(y)$ in Step 2a and $w=y^{b-3}$. On $E_R$, $-m\asymp_R w$ and $|U_y|\lesssim_R\sigma$, so $\Pr(E_R)\lesssim_R w\sigma$ by bounded density. For this $m<0$ the terminal curvature always satisfies $a\ge2|m|$, giving $H_y\le1/(2|m|)$. Consequently
$$
\mathbb E[\mathbf 1_{E_R}H_y^2]\lesssim_R\sigma/w=O_R(\delta^{1/2})
$$
because $w/\delta\asymp y^{(4b-10)/3}\to\infty$. Restrict the nonnegative first integrand in (2) to $E_R$ and use (4). Since $J^2\mathbb E[\mathbf 1_{E_R}G_y^2]=\Delta_R(y)$, this gives (1).

With the stated box lower bound we have
$$
\Lambda\ge c_R y^{(5b-13)/2}-K_R y^{(1-b)/6},\qquad
\frac{5b-13}{2}-\frac{1-b}{6}=\frac{4(2b-5)}{3}>0.
$$
Even when both terms tend to zero the right side is strictly positive at a sufficiently large **finite** $y$, and $\Lambda$ is independent of $y$. Under these additional hypotheses this provides strict positivity. Excluding $5/2<b<13/5$ by Step 2b still requires the separate exhaustion assumption. At $5/2$ both powers equal $-1/4$ and the box reduction itself is unjustified. This estimate gives no exclusion there.

## 4. A sufficient condition for the box lower bound

For clarity, one can also check the local lower bound used above **without** assuming convergence to a particular pair of scaled profiles. In addition to the forward hypotheses assume that at finite times $P$ solves its equation classically, is strictly positive and jointly continuous in $(t,u,m)$ near $m=0$ for all fields, and that $\mu$ is continuous there. We continue to assume the power law, the derivative regularity and the terminal convergence. This calculation gives a lower bound only. It does not establish the scaling limit or control its tails.

### The size of the rounded jump

Keep $w=y^{b-3}$ and take $w\le -m\le2w$. Retaining the separate terms before the last simplification in (3) gives
$$
 \mathbb E_y|\Delta U|^4\lesssim \sigma^4+L^4 r_y^2+L^6 .
$$
On $|U_y|\le 2k\sigma$ for any fixed $k>1$, $r_y\le 3w$ eventually since $\delta=o(w)$. As $L^2w\asymp\sigma^2$ and $L=O(\delta)$, the right side is $O(\sigma^4)$ with a constant independent of $k$ once $y$ is sufficiently large depending on $k$. Also $\mathbb E_y X^2\lesssim w$ by the cubic bound. On $k\sigma\le U_y\le2k\sigma$ the conditional probability of $U_\infty<0$ is at most $K/k^4$. On its complement $X\ge\sqrt{6w}$ almost surely, and the negative contribution to $\mathbb E_y X$ is bounded in magnitude by $K'\sqrt w/k^2$ by Cauchy–Schwarz. Thus for a sufficiently large fixed $k$,
$$
 \mu(y,u;m)\ge c\sqrt w\quad(k\sigma\le u\le2k\sigma),\qquad
 \mu(y,u;m)\le-c\sqrt w\quad(-2k\sigma\le u\le-k\sigma).
$$
The second bound uses the opposite sign event. These bounds for the conditional mean extend from almost every $(m,u)$ to the indicated intervals by positivity of the joint density and continuity. Hence
$$
 \int_{-2k\sigma}^{2k\sigma}\mu_u(y,u;m)^2\,du\gtrsim w/\sigma . \tag{5}
$$

### The density across this interval

First note that (3), applied at any sufficiently large $t$, and $M_t=\mathbb E_t X$ imply
$$
 |\mu(t,v;m)|\lesssim \sqrt{|m|}+|v|^{1/3}+\sigma(t)^{1/3} .
$$
Indeed $\mathbb E_t |U_\infty-U_t|^{1/3}\le A_t^{1/12}\lesssim\sqrt{\delta(t)}+\sqrt{r_t}$, with the notation of part 2. Again use positivity and continuity to pass to field values near $m=0$.

Use the reverse time $\tau_t=\int_t^\infty D_P(s)\,ds$ with inverse $Y(\tau)\asymp \tau^{-\ell}$, $\ell=1/(b-1)\in(1/2,2/3)$. Fix $y_0$ sufficiently large and use an auxiliary Brownian motion with $V_{\tau_y}=u$, $dV_\tau=\sqrt2\,dW_\tau$ up to $\tau_{y_0}$. Below, write $\mu,\mu_u,P$ at $(Y(\tau),V_\tau;m)$. By Itô's formula the process below is a nonnegative local martingale starting at $P(y,u;m)$.
$$
 P\,\exp\left(
 -\sqrt2\int_{\tau_y}^{\tau}Y\mu\,dW
 -\int_{\tau_y}^{\tau}(Y^2\mu^2+2Y\mu_u)\,dq
 \right),
$$
where the integrands are evaluated at the integration time $q$. In fact the drift of $P$ is $2Y(\mu P_u+\mu_uP)$, canceled by the product rule. The expectation of the product at $\tau_{y_0}$ is therefore a lower bound for $P(y,u;m)$.

For $|u|\le2k\sigma$ the Gaussian law of $V_\tau$ and the growth estimate give
$$
 \mathbb E\mu^2\lesssim_k w+\tau^{1/3},\qquad
 0\le\mathbb E\mu_u\le
 \frac{(\mathbb E\mu^2)^{1/2}}{\sqrt{2(\tau-\tau_y)}} .
$$
The second bound follows by Gaussian integration by parts. Since $w\asymp\tau_y^{2\ell-1}$, the two terms in the cost satisfy
$$
\begin{aligned}
 \int_{\tau_y}^{\tau_{y_0}} q^{-2\ell}(w+q^{1/3})\,dq
 &\lesssim 1+w\tau_y^{1-2\ell}=O(1),\\
 \int_{\tau_y}^{\tau_{y_0}}\frac{q^{-\ell}(\sqrt w+q^{1/6})}{\sqrt{q-\tau_y}}\,dq
 &\lesssim 1+\sqrt w\,\tau_y^{1/2-\ell}=O(1).
\end{aligned}
$$
For the second integral split at $2\tau_y$ and use $\ell<2/3$ for the term with $q^{1/6}$. Thus the expected nonnegative cost in the exponential is bounded uniformly in $y$, as is the second moment of its stochastic integral. The terminal Brownian field has bounded second moment too. By Markov's inequality, with probability at least $1/2$ the cost, the absolute stochastic integral and the terminal field magnitude are all below a fixed constant. On this compact field interval $P(y_0,\cdot\,;m)$ has a positive lower bound for all these $m$ by joint continuity and positivity through zero. The product expectation yields $P(y,u;m)\ge c_k>0$ uniformly on the region of (5).

Finally the region $w\le -m\le2w$, $|u|\le2k\sigma$ lies in a fixed scaled box for large enough $R$, since $s\in[6C,12C]$ and $y\sqrt w\,\sigma\asymp1$. Integrating (5) with the lower density bound and $P_m(0)>0$ gives
$$
 \Delta_R(y)\gtrsim w^2/\sigma\asymp y^{(5b-13)/2}.
$$
Together with (1) this implies $\Lambda>0$ for any solution in the stated open range satisfying the additional hypotheses. It gives no reason for this box or the union of scaled boxes to carry the entire excess. That question is separate in Step 2a.
