# Equilibrium proofs and supporting calculations for PC-003452

These arguments apply to the model in [§§2–3](solution.md). The domain is $E_b\geq 0$, with $K=\exp(E_b/(RT))\geq1$ at $T>0$. A deep-binding endpoint means an infimum as $E_b\to\infty$. A finite sweep to 100 kJ/mol is a separate calculation.

## 1. Storage and open steady state

Write $u=C_L$, $N=N_L$ and $M=N_T>0$. Balancing the two exchange terms at a fixed site gives $C_T=q(u,K)$, where

$$
q=\frac{MKu}{N+(K-1)u},\qquad
q_u=\frac{MKN}{[N+(K-1)u]^2},\qquad
q_K=\frac{Mu(N-u)}{[N+(K-1)u]^2}.
$$

Both partial derivatives are positive for $0<u<N$. At fixed $\theta=u/N$, the identity

$$
\frac{M/N}{4\theta(1-\theta)}-q_u
=\frac{(M/N)(1-\theta-K\theta)^2}{4\theta(1-\theta)(1-\theta+K\theta)^2}
$$

certifies the maximum of $1+q_u=D_L/D_{\rm eff}$ from [Díaz et al., Part II, Eq. (49)](https://arxiv.org/html/2503.01765v1#S4.SS2.SSS3). For $0<\theta<1/2$ equality occurs only at $K=(1-\theta)/\theta>1$. If $\theta\geq 1/2$ and $\theta<1$, the derivative of $q_u$ in $K$ is nonpositive for $K\geq1$ and strictly negative for $K>1$. For $\theta=0$ the excess is simply $(M/N)K$.

In the open slab the steady flux is constant by conservation. The sealed back face sets it to zero, so $u_x-u\phi_x=0$ for positive $D_L$. The entry condition then fixes $u=C_{\rm env}\exp(\phi)$ independently of $K$. If $0<u<N$ and $M>0$ at the observation point, the derivative of $u+w_T q$ with respect to $K$ is $w_T q_K$. Thus it is strictly positive for $w_T>0$ and zero for $w_T=0$. At a point with $M=0$ it vanishes regardless of $w_T$. This is a steady-state argument for finite positive rates. It does not exchange the infinite-time and irreversible-trapping limits.

## 2. Fixed inventory, one trap family

Assume a uniform closed equilibrium, uniform site densities, no stress gradient and $0<H=C_{\rm tot}<N$. For each finite $K$, $u+q(u,K)-H$ is continuous and strictly increasing on $[0,H]$. It is negative at 0 and positive at $H$. At its unique root,

$$
\frac{du}{dK}=-\frac{q_K}{1+q_u}<0,\qquad
\frac{d}{dK}(u+w_T q)=(1-w_T)\frac{du}{dK}.
$$

The derivative has fixed sign unless $w_T=1$, when the objective equals $H$. This rules out a **strict** interior minimum for every constant $w_T$ under these assumptions. At $K=1$, $u=HN/(N+M)$. In the deep limit $u$ decreases to $\max(0,H-M)$, since any positive limiting $u$ would imply $q\to M$, and $u\ge H-M$. Thus $q$ ranges from $HM/(N+M)$ up to a limit of $\min(M,H)$.

## 3. Adding a fixed trap family

Let $v(u)=N_V K_Vu/[N+(K_V-1)u]$, with $N_V>0$, $K_V>1$ fixed. Now $u+v(u)+q(u,K)=H$ still has a unique root and $u'(K)=-q_K/(1+v'+q_u)<0$. Denote the lattice concentrations at $K=1$ and $K\to\infty$ by $u_0,u_\infty$. Define $F=u+w_Vv+w_Tq$. Eliminating $q$ gives

$$
F=w_TH+(1-w_T)u+(w_V-w_T)v(u),\quad
F_u=1-w_T+(w_V-w_T)v'(u).
$$

Here $v'=N_VK_VN/[N+(K_V-1)u]^2>0$ and $v''<0$. For $w_V=w_T$, $F$ is affine in $u$. Otherwise a stationary point is interior precisely when

$$
v'(u_0)<\frac{1-w_T}{w_T-w_V}<v'(u_\infty).
$$

There can be only one such point by strict monotonicity of $v'$. It is a strict minimum when $w_V<w_T<1$ and a strict maximum when $w_V>w_T>1$. These orderings follow from the positive ratio and the curvature $(w_V-w_T)v''$. With $s=(1-w_T)/(w_T-w_V)$, compute

$$
u_* = \frac{\sqrt{N_V K_V N/s}-N}{K_V-1},\quad
q_* = H-u_*-v(u_*),\quad
E_* = RT\ln\!\left(\frac{N-u_*}{u_*}\frac{q_*}{M-q_*}\right).
$$

If $K_V=1$, $v$ is linear and the objective is again affine in $u$. The range test excludes a stationary point at either endpoint.

## 4. Two competing thresholds with one family

For positive $a=C_{L,c}$ and $b=C_{T,c}$, consider $\max(u/a,q/b)$. The first term decreases with binding and the second increases. Their crossing requires $q_*=Hb/(a+b)$ and $u_*=Ha/(a+b)$. By §2 the crossing gives a strict interior minimum exactly when

$$
\frac{HM}{N+M}<q_*<\min(M,H).
$$

The energy is given by the inversion in §3 with $v=0$. If $q_*$ is at or below the lower endpoint, the trap term dominates and $E_b=0$ minimizes the maximum. If $q_*$ is at or above the upper endpoint, the lattice term dominates and the minimum is approached in the deep limit. The upper capacity test alone would miss the zero-binding case.

## 5. Independent sharp-front reference after wall arrival

To check the timing comparison, let $y=x/L$ and $s=t/\tau_D$. In the instantaneous irreversible limit only, all traps are filled just after the front reaches the back wall at $s_w=1/(4\xi^2)$. The Stefan solution in §3.2 of the solution gives the normalized lattice deficit $g(y)=1-C_L/C_{\rm env}=\operatorname{erf}(\xi y)/\operatorname{erf}\xi$ at that instant. With the trap source exhausted, the deficit obeys the heat equation with zero value at the entry face and zero gradient at the back face.

The separated eigenfunctions are $\sin(k_j y)$, $k_j=(j+1/2)\pi$, each with squared norm $1/2$ on $[0,1]$. Hence for $s>s_w$ the mid-plane lattice ratio is

$$
1-2\sum_{j=0}^\infty
\sin(k_j/2)e^{-k_j^2(s-s_w)}
\int_0^1 g(y)\sin(k_j y)\,dy.
$$

The function `limiting_solution` in [the arithmetic audit](audit_results.py) uses composite Simpson quadrature. It compares 16 modes and 512 subintervals with 32 modes and 1024 subintervals at the reported times. This is a limiting-model reference for comparison with a deep, finite-rate trap. Their difference includes both model and discretization effects.

## 6. A weight check at fixed sampled energies

At $s=10$ write $d_j=a_j+b_jw_T$ using the saved lattice and trap concentrations divided by $C_{\rm env}$ for each sampled energy $j$. Let $i$ be either endpoint (0 or 100 kJ/mol) and let $\delta$ be the required improvement. A candidate $j$ beats endpoint $i$ exactly when

$$
(b_i-b_j)w_T>\delta-(a_i-a_j).
$$

Each inequality gives a lower or upper bound according to the sign of the slope difference. If the slopes agree, only the intercepts matter. Intersect the two constraints for each interior sample, then take the union over all such samples. This tests every weight for the **given energy grid** without approximating the variation in weight. The function `affine_check` in `audit_results.py` sorts the intervals, merges overlaps and checks that the original weight grid selects the same samples as direct enumeration. The interval edges inherit the transport and energy discretization errors.
