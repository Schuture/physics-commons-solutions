# A lower bound for the constrained linearized PDE on one plane wave

This is the proof for Section 7.1 of [solution.md](solution.md). It treats a particular plane background with first contact on an interval of mass labels. The polynomial bumps in Section 8 have different contact geometry.

## Estimate under test

Use $b=1$, $w=(1+|B|^2+|D|^2+|D\times B|^2)^{1/2}$, $U=(\tau,v,\tilde B,\tilde D)=(1,D\times B,B,D)/w$. Here $\tau=\tilde\tau$ in the notation of (3.1). In the coordinates $x_1=X(t,m,y,z)$ of (5.1) set

$$
\rho=wX_m,\qquad \beta_1=B_1-B_\perp\cdot\nabla_\perp X,\qquad
\delta_1=D_1-D_\perp\cdot\nabla_\perp X.
$$

Here $\perp$ denotes the two transverse coordinates $y,z$. Let

$$
V=(\delta U,\delta X,\delta\rho,\delta\beta_1,\delta\delta_1)
$$

be a constrained perturbation in these coordinates. In the following estimate each of the 14 components, including the magnetic flux $\delta\beta_1$, carries the same ordinary spatial $H^4$ norm, with the component norms summed in squares. Fix the initial label map, so $\delta X(0)=0$ and $\delta\rho(0)=X_m(0)\delta w(0)$ by (5.2). Consider the estimate with a constant $C$ allowed to depend on the fixed background only.

$$
\sup_{0\le t<2}\|V(t)\|_{H^4_{m,y,z}}\le C\|V(0)\|_{H^4_{m,y,z}} .
\tag{A}
$$

**Claim.** For the fixed plane background below (whose first contact at $t^*=2$ occupies an interval of mass labels, $|m|\le1/2$), there is a family of nonzero smooth constrained solutions for which $\sup_{t<2}\|V(t)\|_{H^4}/\|V(0)\|_{H^4}$ is at least $cK^{1/4}$ for arbitrarily large positive integers $K$, with $c>0$ independent of $K$. First we prove this for single modes $e^{iKz}$ on $\mathbb R_m\times\mathbb T^2_{y,z}$ with periods $2\pi$. We then localize the initial perturbations to obtain the same lower bound on $\mathbb R^3_{m,y,z}$. The cutoff there introduces other transverse frequencies. Thus (A) fails on this background. The background is this one special plane wave itself; only the perturbations are localized in the last step. The result uses an equal-order spatial $H^4$ norm on all 14 components including $\delta\beta_1$ and gives a **lower bound only**: it yields neither an upper bound for this PDE nor any conclusion for $\delta U$ alone, for the distinct isolated-contact profiles in Section 8 of [solution.md](solution.md), or for the nonlinear constrained $H^4_1$ stability question in PC-001618.

## 1. An exact region with time-dependent coefficient

Fix $\chi\in C^\infty_c((-1,1))$, $0\le\chi\le1$, equal to one on $[-1/2,1/2]$. Define

$$
p(r)=\chi(r)(\pi/2+r),\qquad
\theta_+(\xi)=p(\xi-2),\qquad \theta_-(\eta)=p(-\eta-2).
$$

Use (3.10) with $\Phi=(\theta_+(m+t)+\theta_-(m-t))/2$ and $\Psi=(\theta_+(m+t)-\theta_-(m-t))/2$. In particular

$$
\tau=X_m=\cos\Phi\cos\Psi,\quad v_1=X_t=-\sin\Phi\sin\Psi,\quad
\tilde B_2=\sin\Phi\cos\Psi,\quad \tilde D_3=\cos\Phi\sin\Psi,
$$

and the other vector components vanish. The angles are initially disjoint and lie in $[0,\pi/2+1]$. Thus $\cos\Psi$ is bounded below by a positive constant. Put $s=2-t$. Where both angles are nonzero their sum is at most $(\pi/2+m-s)+(\pi/2-m-s)=\pi-2s$. A single angle is strictly below $\pi$. Hence $\tau>0$ for $0\le t<2$, uniformly on every closed subinterval. On $s\ge0$, $|m|+s\le1/2$ one has exactly

$$
\Phi=\pi/2-s,\qquad \Psi=m,\qquad \cos^2\Phi=\sin^2s.
\tag{B}
$$

Thus $X_m$ first vanishes at $t^*=2$, on a set containing $|m|\le1/2$. In (B) for $s>0$, $B_2=\cot s$ and $w=(\sin s\cos m)^{-1}$ diverge as $s\downarrow0$ at every fixed $|m|<1/2$. This uses (3.10) without a nondegenerate spatial maximum assumption.

## 2. Scalar solutions lift to constrained perturbations

Suppress the factor $e^{iKz}$. For any smooth scalar solution

$$
q_{tt}-q_{mm}+K^2\cos^2\Phi(t,m)\,q=0
\tag{C}
$$

take the following amplitudes and set every unlisted entry of $V$ to zero.

$$
\delta\beta_1=q,\qquad
\delta \tilde B_1=\tau q,\qquad \delta \tilde B_3=-q_m/(iK),\qquad
\delta \tilde D_2=q_t/(iK),\qquad \delta v_2=\tilde D_3q.
\tag{D}
$$

The magnetic divergence is $q_m+iK\delta \tilde B_3=0$, the electric divergence vanishes, and (5.4) holds to first order. In the unit-sphere constraint the perturbation has disjoint components from the background. In $\tau v=\tilde D\times \tilde B$ the only nontrivial perturbed component is the second, $\tau\,\delta v_2=\tilde D_3\delta \tilde B_1$. For the evolution, (5.5)–(5.7) linearize on these components to

$$
\begin{aligned}
(\delta \tilde B_1)_t&=(v_1)_m q+iK\tau\,\delta \tilde D_2,
&(\delta \tilde B_3)_t&=-(\delta \tilde D_2)_m,\\
(\delta \tilde D_2)_t&=-(\delta \tilde B_3)_m+iK(\tilde D_3\delta v_2+\tau\,\delta \tilde B_1),
&(\delta v_2)_t&=(\tilde B_2)_m q+iK \tilde D_3\delta \tilde D_2,\\
(\delta\beta_1)_t&=iK\delta \tilde D_2 .
\end{aligned}
$$

All unlisted right-hand sides vanish. These identities follow from (D), $\tau_t=(v_1)_m$, $(\tilde D_3)_t=(\tilde B_2)_m$ and (C), since $\tau^2+(\tilde D_3)^2=\cos^2\Phi$. This verifies the direction from the scalar equation to the full system.

One can also check (D) directly in physical coordinates for $\tau>0$. With $e^{iKz}$ still suppressed, $\delta X=\delta\tau=0$ gives the following Eulerian variations at $x_1=X(t,m)$.

$$
\begin{aligned}
\delta B^E&=\left(q,0,-\frac{q_m}{iK\tau}\right),&
\delta D^E&=\left(0,\frac{q_t}{iK\tau},0\right),\\
\delta E^E&=\left(0,\frac{q_t-v_1q_m/\tau}{iK},0\right),&
\delta H^E&=\left(\frac{\tau^2+\tilde D_3^2}{\tau}q,0,
                       \frac{-q_m+v_1q_t/\tau}{iK}\right).
\end{aligned}
$$

The second line follows by differentiating (1.4). Write $\partial_t^E=\partial_t-(v_1/\tau)\partial_m$ and $\partial_1=\tau^{-1}\partial_m$. They commute because $\tau_t=(v_1)_m$. The first line is divergence-free and $\delta B^E=(q,0,-\partial_1q/(iK))$ satisfies Faraday's law since $\delta E^E_2=\partial_t^E q/(iK)$. For the other curl equation only the second component needs checking. By substitution,

$$
iK\tau\,(\partial_t^E\delta D^E-\nabla_x\times\delta H^E)_2
=q_{tt}-q_{mm}+K^2(\tau^2+\tilde D_3^2)q=0.
$$

The function `physical_mode` in [verify_identities.py](verify_identities.py) checks these cancellations symbolically.

## 3. The exact sine coefficient

Take $s_0=1/8$ and solve

$$
u''+K^2\sin^2s\,u=0,\qquad u(0)=1,\quad u'(0)=0.
$$

We need the estimate

$$
|u(s_0)|+K^{-1}|u'(s_0)|\le C K^{-1/4}.
\tag{E}
$$

For large $K$ take $s_1=2/\sqrt K\le s_0$. On $[0,s_1]$ set $Y(x)=u(x/\sqrt K)$. Then $Y''+K\sin^2(x/\sqrt K)Y=0$ and the coefficient lies in $[0,4]$ on $[0,2]$. Thus $(Y^2+(Y')^2)'=2(1-K\sin^2(x/\sqrt K))YY'$ is bounded in absolute value by $3(Y^2+(Y')^2)$. Grönwall gives $|u|+|u'|/\sqrt K\le C$ on $[0,s_1]$.

On $[s_1,s_0]$ set

$$
\omega=K\sin s,\qquad b_0=\frac{\omega'}{\omega^2},\qquad
E_0=\frac{(u')^2}{\omega}+\omega u^2,\qquad F=E_0+b_0uu'.
$$

Here $b_0=\cos s/(K\sin^2s)$ is positive and decreasing. Since $\sin s\ge 2s/\pi$, $b_0\le\pi^2/16<1$. Thus $E_0/2\le F\le 3E_0/2$. Direct differentiation gives $F'=b_0'uu'$, so $|F'|\le |b_0'|F$ and $\int_{s_1}^{s_0}|b_0'|<1$. At $s_1$ the frequency is comparable to $\sqrt K$, giving $E_0(s_1)\le C\sqrt K$. Consequently $E_0(s_0)\le C\sqrt K$. Since $\omega(s_0)=K\sin(1/8)$, this proves (E) with the exact coefficient. No approximation to $\sin s$ by $s$ in the equation was used. (The $K^{-1/4}$ decay in $s$ / reciprocal $K^{1/4}$ growth toward $s=0$ matches the classical Bessel / generalized Tricomi $m=2$ exponent $m/(2(m+2))=1/4$ for the quadratic model $u''+K^2s^2u=0$ in [Ruan, Witt, and Yin, arXiv:1608.01826v1](https://arxiv.org/abs/1608.01826v1), eqs. (2.5) and (2.13) with $m=2$.)

## 4. Localization in the mass label and transport of the initial norm

Let $t_0=2-s_0$ and choose $\lambda\in C^\infty_c((-3/8,3/8))$ equal to one on $[-1/4,1/4]$. Specify data for (C) by

$$
q(t_0,m)=\lambda(m)u(s_0),\qquad q_t(t_0,m)=-\lambda(m)u'(s_0).
$$

For each fixed $K$, (C) is an ordinary wave equation in $(t,m)$ with a smooth bounded potential. It has a smooth solution forwards and backwards to both ends of $[0,2]$, with propagation speed one in $m$. These assertions follow, for example, by iterating the one-dimensional wave formula with source $-K^2\cos^2\Phi\,q$ on short time intervals for each $K$. The integral only uses points in the past or future cone, as appropriate. In particular, $q$ is supported in a fixed bounded $m$ interval independent of $K$.

For $t_0\le t\le2$ and $|m|\le1/8$, the backward triangle to $t_0$ lies in (B) and its base lies where $\lambda=1$. Uniqueness on this triangle gives $q(t,m)=u(2-t)$. In particular $q(2,m)=1$ there. No approximation or pointwise-to-$L^2$ inference at an isolated contact is needed.

To estimate the data at time zero, write $a=\cos^2\Phi$ and $q_j=\partial_m^j q$. On $0\le t\le t_0$, $a$ has a positive lower bound independent of $K$. Define

$$
\mathcal E(t)=\sum_{j=0}^{4}K^{-2j-2}
\left(\|\partial_t q_j\|_2^2+\|\partial_m q_j\|_2^2+
K^2\int_{\mathbb R}a|q_j|^2\,dm\right)
$$

with norms in $m$. Integration by parts cancels the principal wave terms. Differentiating $a$ in time costs at most $C\mathcal E$ since $|a_t|/a$ is bounded. Each commutator forcing in the $j$-th equation, after multiplying by $K^{-j-1}$, is bounded in $L^2$ by

$$
C K^{1-j}\|q_{j-\ell}\|_2\le C K^{1-\ell}\mathcal E^{1/2}
\quad(1\le\ell\le j),
$$

since the coefficient derivatives are bounded. Pairing with $K^{-j-1}\partial_t q_j$ gives $|\mathcal E'|\le C\mathcal E$. From (E) and the fixed cutoff,

$$
\mathcal E(0)\le C\mathcal E(t_0)\le C K^{-1/2}.
\tag{F}
$$

For example $\|q_j(0)\|_2\le C K^j\mathcal E(0)^{1/2}$ and
$\|q_{j+1}(0)\|_2+\|\partial_t q_j(0)\|_2\le C K^{j+1}\mathcal E(0)^{1/2}$ for $0\le j\le4$. In (D) the extra derivatives are divided by $K$, and each $z$ derivative costs $K$. The smooth coefficients have bounded derivatives. We conclude

$$
\|V(0)\|_{H^4(\mathbb R\times\mathbb T^2)}
  \le C K^4\mathcal E(0)^{1/2}\le C K^{15/4}.
$$

At $t=2$ in the continued mass coordinates, the $L^2$ norm of $\partial_z^4\delta\beta_1$ on $[-1/8,1/8]\times\mathbb T^2$ is at least $cK^4$. The same lower bound with a smaller $c$ holds at $t_K=2-1/K$ for all sufficiently large $K$. Indeed the inner estimate gives $|u(1/K)-1|\le C/\sqrt K$. This proves the single-mode assertion, including times strictly before contact.

## 5. Compactly supported perturbations on three-dimensional space

A nonzero single mode constant in $y$ and periodic in $z$ lies outside $H^4(\mathbb R^3)$. To realize its central part in that space we work in Eulerian coordinates while $X_m>0$. Write $m=m(0,x_1)$ for the inverse initial plane map and write $q^0=q(0,m)$, $q^1=q_t(0,m)$, $\tau^0=\tau(0,m)$. Choose $\zeta\in C_c^\infty(\mathbb R^2)$ equal to one for $|(y,z)|\le4$. Set

$$
\begin{aligned}
\delta B^E(0)&=\nabla_x\times
  \left(0,-\frac{\zeta q^0}{iK}e^{iKz},0\right),\\
\delta D^E(0)&=\nabla_x\times
  \left(\frac{\zeta q^1}{(iK)^2\tau^0}e^{iKz},0,0\right).
\end{aligned}
\tag{G}
$$

These are smooth, compactly supported and divergence-free. Since the divergence constraints are linear, (G) is tangent to constrained initial data with the label map fixed. On the inner cylinder the components are

$$
\delta B^E(0)=\left(q^0,0,-\frac{q_m(0,m)}{iK\tau^0}\right)e^{iKz},
\qquad
\delta D^E(0)=\left(0,\frac{q^1}{iK\tau^0},0\right)e^{iKz}.
$$

There $\delta w=0$ since the background has $H$ parallel to $e_2$ and $E$ parallel to $e_3$. Differentiating $(1,D\times B,B,D)/w$ and (5.2) at fixed initial $X$ now gives exactly (D), including $\delta\rho=0$. Globally the initial linearized variables are obtained by the same differentiations, with $\delta X(0)=0$. Derivatives of $\zeta$ can introduce other components in the cutoff region. In particular we allow the resulting variation of $\rho(0)$ there. The change of variable between $x_1$ and $m$ and its inverse have bounded derivatives of positive order at time zero. Derivatives falling on $\zeta$ or $(\tau^0)^{-1}$ cost a fixed constant. In the second curl, the only derivatives acting in the curl are transverse, so at most four $m$ derivatives of $q^1$ are needed. Thus (F) again gives $\|V(0)\|_{H^4(\mathbb R^3)}\le C K^{15/4}$.

For any $0<T<2$, on $[0,T]$ solve the **Eulerian** linearization of (3.3). This is a linear symmetric hyperbolic system with smooth bounded coefficients and bounded derivatives of every order on the slab. The linear symmetric hyperbolic Cauchy theorem gives a unique smooth solution for (G) converted to $\delta U^E$. One direct construction projects the equation and data onto spatial frequencies $|\xi|\le n$. For each $n$ this gives a bounded linear evolution on that subspace. Testing the spatially differentiated equation against the differentiated solution removes the orthogonal projection and, by symmetry and integration by parts, gives $\frac{d}{dt}\|u_n\|_{H^j}^2\le C_{T,j}\|u_n\|_{H^j}^2$ for each integer $j\ge0$, with constants independent of $n$. The equation bounds the time derivative one order lower. Local compactness and a diagonal subsequence then give a smooth solution, unique by the $j=0$ estimate. Its speeds are bounded by one by (3.4). The following constraint calculation applies on each such regular slab.

Define the algebraic residuals

$$
R=\tfrac12(\tau^2+|v|^2+|\tilde B|^2+|\tilde D|^2-1),\qquad
J=\tau v-\tilde D\times \tilde B.
$$

For (3.3), before imposing algebraic constraints, the product rule yields

$$
\begin{aligned}
D_tJ &= (\nabla\cdot v)J-(\nabla v)^T J+\tau\nabla R,\\
D_tR &= \tau\nabla\cdot J
       +\tilde B\cdot\nabla(\tilde B\cdot J/\tau)+\tilde D\cdot\nabla(\tilde D\cdot J/\tau),
\qquad D_t=\partial_t+v\cdot\nabla ,
\end{aligned}
\tag{H}
$$

with $(\nabla v)_{ij}=\partial_jv_i$. In the first line use
$(A\tilde D)\times \tilde B+\tilde D\times(A\tilde B)=(\operatorname{tr}A\,I-A^T)(\tilde D\times \tilde B)$
and $(\nabla\times \tilde B)\times \tilde B=(\tilde B\cdot\nabla)\tilde B-\nabla|\tilde B|^2/2$, likewise for $\tilde D$. In the second, the curl terms give $-\tau\nabla\cdot(\tilde D\times \tilde B)$ and $\tilde B\cdot J/\tau=\tilde B\cdot v$, $\tilde D\cdot J/\tau=\tilde D\cdot v$. Since $R=J=0$ on the background, (H) linearizes to a homogeneous system for $(\delta R,\delta J)$. Write $Q=\tau^2 I+\tilde B\tilde B^T+\tilde D\tilde D^T$. The principal couplings in its two equations in the order $(\delta R,\delta J)$ are $Q/\tau$ contracted with $\nabla\delta J$ and $\tau\nabla\delta R$. The symmetrizer $\operatorname{diag}(1,Q/\tau^2)$ is uniformly positive and bounded on the slab. Indeed for spatial direction $\xi$ the two off-diagonal blocks become $(Q\xi)^T/\tau$ and $Q\xi/\tau$. Zero initial residuals therefore stay zero by the energy inequality. Also (3.3) gives

$$
\partial_t B=\nabla\times(v\times B-\tilde D)-v\,\nabla\cdot B,\qquad
\partial_t D=\nabla\times(v\times D+\tilde B)-v\,\nabla\cdot D,
\quad B=\tilde B/\tau,\quad D=\tilde D/\tau.
$$

The linearized divergences satisfy homogeneous continuity equations and stay zero. Hence this is the constrained Eulerian linearization.

Recover the perturbation of the advected map from

$$
\partial_t\delta X=(\delta v_1^E)\circ X+
(\partial_1 v_1^E)\circ X\,\delta X,\qquad\delta X(0)=0,
$$

where $\circ X$ denotes evaluation at $x_1=X(t,m)$ with $y,z$ unchanged. Here $v_\perp=0$ and $\nabla_\perp X=0$ on the background. On each $[0,T]$ with $T<2$, $X_m$ is bounded away from zero. The smooth compactly supported Eulerian perturbation and this ODE therefore give smooth pulled-back perturbations with finite norms of every spatial order there. No uniform upper bound as $T\uparrow2$ is needed. Differentiating the definitions of all the pulled-back fields gives a solution of the constrained linearization of (5.1), (5.5), (5.7), by the same chain rule as in Section 5. The single mode (D) with $\delta X=0$ satisfies the Eulerian linearization after composition with the inverse background map, as checked in part 2 above. The localized Eulerian solution agrees with it on $|(y,z)|<4-t$ by finite propagation, since their initial fields agree for $|(y,z)|<4$ and every $x_1$. The estimate on shrinking balls at the end of Section 3 applies to the difference, including its bounded zeroth-order terms. In that cylinder $\delta v_1^E=0$ for (D), so $\delta X=0$ there as well.

Consequently on $|m|\le1/8$, $|(y,z)|<1$ at $t_K$, the magnetic flux is exactly $e^{iKz}u(1/K)$. Its fourth $z$ derivative gives $\|V(t_K)\|_{H^4(\mathbb R^3)}\ge cK^4$. The initial norm is nonzero by uniqueness. Dividing by the upper bound for the data (G) gives $c'K^{1/4}$. For each $K$, one can take the real or imaginary part with at least $1/\sqrt2$ of the complex output norm of $\partial_z^4\delta\beta_1$ on the indicated set, with initial norm no larger than the complex norm. This gives real perturbations as well. A uniform constant in (A) would have to exceed $c'K^{1/4}$ for arbitrarily large $K$. $\square$
