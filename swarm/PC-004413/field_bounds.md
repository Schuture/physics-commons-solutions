# Field estimates for Steps 2b and 2c

This note gives one **sufficient, conditional** way to check the slope and curvature-path hypotheses in [§4 of the solution](solution.md). In particular it identifies where the restriction $b>5/2$ is used. The argument concerns the field near $m=0$. It does not establish a positive $\Lambda$, the scaled double-well profiles at fixed $s>0$, or their exhaustion of marginality.

## Inputs

Retain the single-power tail $D_P(y)\sim C y^{-b}$, $5/2<b<3$, and the regularity, finite-time positivity and boundedness assumptions of Step 2b, now on **both** sides of $m=0$. Use the following additional shape and growth hypotheses for small $|m|$.

* At sufficiently large finite $y$, the classical $\mu$ is odd and nondecreasing in $u$, concave for $u>0$ and of at most linear growth, uniformly in $y,m$. It has the local terminal trace $x^*(u,m)$ away from $u=0$.
* On finite $y$ intervals the solution has the regularity for the heat-kernel and Feynman–Kac formulas below, with $\mu,\mu_u$ continuous in $m$ through zero. At some large fixed $y_0$ the density is jointly continuous, positive and uniformly bounded.

The positive-field terminal branch itself has decreasing slope $1/a$ because $a=m+(x^*)^2/2$ increases with $u>0$. We do **not** infer the finite-$y$ hypotheses simply from this observation. They have to hold for the same coupled solution as in §2.

## 1. A field envelope

Write $r=r_y=\int_y^\infty D_P(t)\,dt=\sigma(y)^2/2$, let $Y(r)$ be the inverse, and set $U(r,u)=\mu(Y(r),u;m)$. Then
$$
U_r=U_{uu}+2Y U U_u,\qquad
Y(r)\asymp r^{-\ell},\quad \ell=\frac{1}{b-1}\in(1/2,2/3).
$$
Set $d=\sqrt{6\max(-m,0)}$ and $L(r)=2\int_0^r Y(v)\,dv$. For $u>0$, $x^*(u,m)\le d+(6u)^{1/3}$. For $m<0$ this follows by substituting $x=d+t$ into the cubic, which gives $6u=t(d+t)(2d+t)\ge t^3$.

For $\delta>0$ define $H>d$ by
$$
(H-d)^3/6=u+\delta+L(r)H,\qquad u\ge0 .
$$
The positive root for $H-d$ is unique, with $(H-d)^2/6>L$. Hence
$$
0<H_u=\frac{1}{(H-d)^2/2-L}\le\frac{3}{(6\delta)^{2/3}},
\qquad H_{uu}<0,\qquad H_r=2Y H H_u .
$$
Thus $H$ is a supersolution on the half-line, above the terminal trace at $r=0$ and above $U(r,0)=0$. Even at the discontinuous corner the upper limit of $U$ is at most $d$ by monotonicity and the terminal limit at each fixed $u>0$.

For clarity, $V=U-H$ satisfies
$$
(\partial_r-\partial_{uu}-2YU\partial_u-2YH_u)V=H_{uu}\le0 .
$$
The coefficient $2YH_u$ has an integrable time bound for fixed $\delta$. To apply comparison on the unbounded interval one may subtract $\eta e^{K_\delta(r+L(r))}(1+u^2)$ from $V$. The subtracted function is a strict supersolution for large $K_\delta$ by the linear growth bound and the displayed estimate on $H_u$. The initial and boundary inequalities and the first-contact test give $V\le0$ as $\eta\downarrow0$. Letting $\delta\downarrow0$ and absorbing the term proportional to $(L H)^{1/3}$ in the cubic estimate gives
$$
|U(r,u)|\le c\big(d+|u|^{1/3}+\sqrt{L(r)}\big)
\le c'\big(d+|u|^{1/3}+r^{1/6}\big)
$$
for small $r$, since $(1-\ell)/2>1/6$. Constants here and below can depend on the power-law tail and the regularity bounds.

## 2. Slope near the diffusive width

Put $V_1(t)=\sup_u U_u(t,u)=U_u(t,0)$ by oddness, monotonicity and positive-side concavity. On $r/2\le t\le r$ let $A=d+r^{1/6}$. For the heat kernel $G_\theta$ of $\partial_{uu}$, the preceding envelope and Gaussian scaling give
$$
\int |G'_\theta(v)|\,|U(t,v)|\,dv\le c A\theta^{-1/2},\qquad 0<\theta\le r .
$$
Apply Duhamel's formula to $U$ starting at $r/2$, differentiate the heat kernels at $u=0$, and bound $U_u$ in the source by $V_1$. For $r/2<t\le r$ this yields
$$
V_1(t)\le \frac{c A}{\sqrt{t-r/2}}
+c A r^{-\ell}\int_{r/2}^t \frac{V_1(q)}{\sqrt{t-q}}\,dq .
$$
Taking the supremum of $\sqrt{t-r/2}\,V_1(t)$ gives a coefficient at most $c\pi A r^{1/2-\ell}$ multiplying this same supremum on the right, using $\int_{r/2}^t[(t-q)(q-r/2)]^{-1/2}dq=\pi$. When that coefficient is below $1/2$ we obtain
$$
\sup_u U_u(r,u)\le c\big(d\,r^{-1/2}+r^{-1/3}\big).
$$
For $m\ge0$ the smallness parameter is proportional to $r^{2/3-\ell}\to0$. At $|u|\ge\sqrt r$ concavity gives $U_u(r,u)\le U(r,|u|)/|u|\le c|u|^{-2/3}$. Together these estimates give the slope bound used in Step 2b near $m=0^+$. At $b=5/2$ the smallness parameter no longer tends to zero.

## 3. Approaching along a negative-stiffness curvature path

Take $b=13/5$ and $m=-\varepsilon$. For fixed $\xi\in(-1/2,0)$ the field in §3.1 is $u=\pm c_\xi\varepsilon^{3/2}$ with $c_\xi=\widehat u(\xi)/|\xi|^{3/2}>0$. Split the evolution at $y_*=\varepsilon^{-2}$, before $y_{\rm DW}\asymp\varepsilon^{-5/2}$.

**Up to $y_*$.** Here $\ell=5/8$ and $r_{y_*}\asymp\varepsilon^{16/5}$. For $y_0\le y\le y_*$ the quantity $A r_y^{1/2-\ell}$ is bounded by a constant times $\varepsilon^{1/10}+r_{y_0}^{1/24}$. Hence the slope estimate in part 2 applies by choosing $y_0$ large and then $\varepsilon$ small. For $y_0\le S\le y_*$ it yields
$$
2\int_S^{y_*} tD_P(t)\|\mu_u(t,\cdot;-\varepsilon)\|_\infty\,dt
\le c\big(S^{-1/15}+\sqrt\varepsilon\, y_*^{1/5}\big)
=c\big(S^{-1/15}+\varepsilon^{1/10}\big).
$$
This controls both the potential and the integrated drift Lipschitz constant in Step 2b. In particular,
$$
P(y_*,v;-\varepsilon)\longrightarrow P_0
\quad\text{whenever }\varepsilon\downarrow0,\quad v\to0.
$$
To see the joint limit, couple the reverse diffusions for $m=-\varepsilon$ and $m=0$ by the same Brownian motion starting at $r_{y_*}$ and $0$, respectively. For the first process extend the drift and the potential by zero before $r_{y_*}$ and start its Brownian increments there. These increments converge uniformly on the finite time interval. The difference of the drifts along the limiting path tends to zero in time integral by continuity on $[y_0,S]$ and the displayed tail bound times the path supremum, using oddness. Grönwall's inequality then gives path convergence. The potential integrals converge by the same split, first at fixed $S$ and then as $S\to\infty$. Bounded convergence in the representation gives the assertion.

**After $y_*$.** For $y\ge y_*$ use the same representation down to $y_*$ and consider the field interval $|v-u|\le |u|/2$. Throughout it the envelope and concavity give $|\mu|=O_\xi(\sqrt\varepsilon)$ and $0\le\mu_u=O_\xi(\varepsilon^{-1})$. Up to first exit, the drift displacement is at most of order
$\sqrt\varepsilon\,y_*^{-3/5}=\varepsilon^{17/10}$ and the integrated potential is $O_\xi(\varepsilon^{-1} y_*^{-3/5})=O_\xi(\varepsilon^{1/5})$. The noise has variance at most $2r_{y_*}=O(\varepsilon^{16/5})$, so the probability of exit is $O_\xi(\varepsilon^{1/5})$ by the Brownian maximal inequality with threshold $|u|/4$.

The density is bounded by its $y_0$ supremum and the exponential weight is at most one. Exiting paths therefore have vanishing contribution. On the other paths the weight tends to one and the field reaching $y_*$ tends to zero, so the preceding joint limit applies. All these estimates are uniform in the starting $y\ge y_*$. Taking $y\to\infty$ gives the negative-side field limit of §3.1 for each fixed interior $\xi$. The uniform density bound supplies domination even though the exit estimates depend on $\xi$.

These sufficient conditions concern the paths in the curvature integral. They give no estimate of the full marginality weight at $s=O(1)$ in Step 2a. The positive-share and matching assumptions used in the exponent balance remain essential inputs to that argument.

