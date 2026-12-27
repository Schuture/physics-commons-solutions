# Uniformity below the critical point and a strict gap between two lengths

**Proved.** This part is independent of the Lean inputs. It combines the spin estimates with the plane estimate. Use [the length conventions](layers.md), let $\xi=\xi(\beta)$ and extend $g_\beta(r)=G_\beta(\lfloor r\rfloor e_1)$ to real radii. Put $p_-=1+10^{-11}$ and $p_+=3/2-10^{-9}$. For both distances up to any fixed multiple $M$ of $\xi$, uniformly as $\beta\uparrow\beta_c$,
\[
 c_M(R/r)^{-p_+}\ \le\ \frac{g_\beta(R)}{g_\beta(r)}
        \ \le\ C_M(R/r)^{-p_-},\qquad 1\le r\le R\le M\xi . \tag{M1}
\]
In particular $\chi\asymp \xi^3g_\beta(\xi)$. Moreover, with $\omega=\exp(-120031000)$,
\[
 \boxed{\quad \frac34+\omega \ \le\ \liminf_{\beta\uparrow\beta_c}\frac{\xi_2^2}{\xi^2}
 \ \le\ \limsup_{\beta\uparrow\beta_c}\frac{\xi_2^2}{\xi^2}\ \le\ 1-\omega . \quad}\tag{M2}
\]
The size of this explicit gap is very small. The point of (M2) is that an asymptotically single exponential for the plane sum is excluded. The proof uses no fitted amplitude or exponent.

**Literature comparison.** [Goel, Theorem 1.1](https://hexagonmath.org/pdf/2612.07009v1) claims convergence of the ratio and of the full disordered scaling field. [Theorem 1.1(c) of the subsequent scattering paper](https://hexagonmath.org/pdf/2612.07015v1) claims a one-particle asymptotic with an exponential improvement in the error. We use neither continuum construction here. We bound the ratio explicitly for every subsequential limit. Uniqueness is proved separately, with additional inputs, in [the scaling supplement](scaling/README.md).

## M1. Bringing the scale estimates up to the correlation length

Throughout we may take $\beta\ge\beta_c/2$. We have $\xi\to\infty$. Indeed $g_\beta(n)\uparrow g_{\beta_c}(n)$ for fixed $n$ by finite free exhaustion and monotonicity. Hence $\exp(-1/\xi)\ge g_\beta(n)^{1/n}$ and the classical critical lower bound in (P1) suffices. Write $\chi_R,A_R,P_R$ as in [profiles.md](profiles.md) now for $\beta$. The axial and sliding comparisons of (P1) hold uniformly by the same references, in particular [Aizenman and Duminil-Copin, Theorem 5.6 (5.24)](https://arxiv.org/pdf/1912.07973v4) for $\beta\le\beta_c$. The critical absolute lower bound is not needed for $g_\beta$.

From (W2)–(W3), $\chi\asymp \xi H(0)$, and by summing over the three directions,
\[
                \chi-\chi_{L\xi}\le C e^{-L}\chi \qquad (L\ge1).
\]
Taking $L$ a large constant and using the sliding comparison shows $\chi_{\xi/2}\ge c\chi$. For every fixed $M>0$, a slab between $(M+1)\xi$ and $(M+2)\xi$ contributes at least $c_M\chi$, by (W2). Choosing a larger constant $L(M)$ so the tails beyond $Q_{L(M)\xi}$ cost at most half this contribution gives $g_\beta(M\xi)\ge c'_M\chi/\xi^3$ by the axial comparison.

For dyadic $r\le\xi$ choose a dyadic $R$ minimizing $\chi_R/R$ over $[r,\xi]$. If $R>\xi/2$, then $P_R\le C H(0)\le C'\chi_R/R$, by the plane comparison of P1 and the preceding bounds. If $2R\le\xi$, then $\chi_{2R}\ge2\chi_R$ and $g_\beta(R)\ge c A_R$. The separator argument of P1 applies unchanged, including its tail sum for all dyadic $l\ge R$ since $\chi_l/\chi_R\le C(l/R)^2$ even for $l>\xi$. Thus in either case $P_r\le P_R\le C\chi_R/R\le C\chi_r/r$. We obtain (P2) for $1\le r\le L\le\xi$ by the same iteration. For comparability of $g_\beta(r)$ to $A_r$ near the right endpoint use the slab lower bound. This also extends (P2) to any fixed multiple of $\xi$ with constants depending on the multiple. The upper bound $g_\beta(L)\le C A_L\le C(r/L) A_r$ is valid for all $L\ge r\ge1$.

Now perform the profile proofs at any sequence of temperatures and radii with $R\to\infty$ and $R/\xi\to0$. At each fixed positive rescaled distance, (P2) applies in the limit with its uniform constants for distances below $\xi$. The upper bounds used for tails and for the normal families hold also beyond $\xi$, by the last inequality. In (F7) and (F8) one can replace the reference $\beta_c$ everywhere by $\beta$ and use $g_\beta$ instead of $g$ there. Indeed the enlargement and reflection in (F7) require only that the reference strengths dominate all edges and be homogeneous, and the minimizing graphs in (F8) inherit that upper bound. Thus (P3)–(P6), (U3)–(U5) and the four-position tests all apply along these sequences.

For clarity, take the limsup in (U1) through the sets $R\ge n$, $R/\xi\le1/n$ as $n\to\infty$. If infinite, use the running maximum up to $R$ at the **same** temperature for each violating example. Its radius still tends to infinity since $g_\beta(l)\ge g_{\beta_c/2}(l)>0$ at bounded radii. If finite, each fixed multiple of a realizing sequence is still in the limiting regime. This justifies both record arguments of [faster.md](faster.md) and the stronger one-sided prediction estimates in [onesided.md](onesided.md), giving a limsup strictly below $5\cdot10^8$. The diagonal mirrors in (O7) also apply at each temperature. Consequently the bubble iteration there holds up to a sufficiently small fixed fraction of $\xi$ with an absolute starting scale. Otherwise a sequence tending to infinity with vanishing $R/\xi$ would violate one of its strict estimates. The same reasoning gives the one-step contraction of [sharper.md](sharper.md) for the same regime, with its fixed, possibly enormous, ratio of radii. Iterate in both arguments, using (P2) and the slab estimate over the remaining bounded ratio up to $M\xi$. This proves (M1).

## M2. The limiting spectral measure

On any sequence $\xi\to\infty$ extract a subsequence with
\[
   \frac{\xi^2}{H(0)}G_\beta(\lfloor \xi x\rfloor)\longrightarrow K(|x|),
          \qquad F(s)=sK(s).
\]
Use P2 of [profiles.md](profiles.md) with scale $\xi$, since $g_\beta(\xi)\asymp H(0)/\xi^2$. Its compactness and rotation proof only needs the uniform upper bound at each separation, with at most the indicated power at zero and bounded at infinity. Positivity on compact intervals follows by the slab lower bound. By (M1) the singularity at zero is bounded by $C|x|^{-p_+}$, which also gives uniform integrability of the square in dimension three. For $|x|\ge2$ the scaled kernel is bounded by $C|x|^{-3}$ using $g_\beta(l)\le C\chi/l^3$.

Let $\rho$ be a simultaneous weak limit of the spectral probabilities from (W1) under the map $q\mapsto -\xi\log q$ into the compactified interval $[1,\infty]$. By (W2) there is mass at least $1/2$ at 1. For $s>0$, with $n=\lfloor s\xi\rfloor$, the Riemann sum on the plane gives
\[
 \lim\frac{H(n)}{H(0)}
       =2\pi\int_s^\infty F(t)\,dt
       =\int e^{-ms}\,d\rho(m) . \tag{M3}
\]
Indeed the plane tails are uniformly integrable by the power $-3$, and $\exp(-m n/\xi)$ converges uniformly on the compactification. The spatial identity holds at zero as $p_+<2$ (at a coincident mesh point use the bound with radius $1/\xi$). Continuity from the right shows $\rho(\{\infty\})=0$. Differentiating at positive $s$ yields
\[
                2\pi F(s)=\int m e^{-ms}\,d\rho(m) . \tag{M4}
\]
In particular $F$ is completely monotone and log convex. Already its divergence at zero by $p_->1$ excludes any finite number of exponentials. We give a quantitative version below.

For $s>0$ put $k_s(u)=K(su)/K(s)$, $F_s(u)=F(su)/F(s)$ and $H_s(u)=\int_0^u F_s(v)\,dv$. Use $C_s(a,b)$ as in P3 for this normalized kernel and $c_s=C_s(1,1)$. Also define
\[
 D_s=\int_0^1 F_s(t)^2\,dt,\qquad
 I_\tau(s)=\int_\tau^1 F_s(t)^2\,dt .
\]
$D_s$ is the limit of the lattice bubble ratio at $\lfloor s\xi\rfloor$, by the square integrability just proved. Thus $\limsup_{s\downarrow0}D_s\le10^{18}$ by M1, choosing a diagonal subsequence of lattice temperatures. The function $D_s$ is continuous at each positive $s$.

## M3. A shell calculation at a fixed fraction of the length

The shell proof in P4 at radius $s$ gives
\[
       1\le c_s\le 2\frac{\sinh s}{s},\qquad
 1\le C_s(a,t)/k_s(t)\le 1+(c_{st}-1)(a/t)^2
                  \quad(0<a\le t). \tag{M5}
\]
To justify the change in the first bound, $C_s(1,b)/k_s(b)$ is the average of $F(s(b+u))/F(sb)$ for $-1\le u\le1$. By (M4) and the atom at 1, $e^v F(v)\to \rho(\{1\})/(2\pi)$ as $v\to\infty$, by dominated convergence for $v\ge1$. Hence the average tends to $\sinh(s)/s$. All positivity and mollification in P4 apply since near zero (M1) gives the same integrable relative growth and away from zero the kernel is positive and continuous. The second bound follows from the even Taylor coefficients exactly as there, or by the positive series for $\sinh(u)/u$ under (M4).

We show
\[
                   D_s<10^{48}\qquad(0<s\le10^{-4}). \tag{M6}
\]
Otherwise by continuity and the bound at zero choose a record $s\le10^{-4}$ with $D_s\ge10^{48}$ and $D_{st}\le D_s$ for $0<t\le1$. We use (U5) for $k_s$ with $L=D_s$. Here are the needed checks. At the fixed lattice scale $\lfloor s\xi\rfloor$ there is integrable convergence including the square, the same $O(1/r)$ bound on distant rows and the uniform estimates for all smooth compact tests. Hence the proof of (U5) applies up to its last lower estimates on $H_Z(1)$ and the cross energy, which use only the lower half of (M5). The new constants below use no critical estimate for $c_s$.

For $0<u\le .01$, $c_u\le2.001$. As in P4 this gives $-u F'(u)/F(u)<11/5$. Thus for $0<t\le1$,
\[
 k_s(t)\le t^{-16/5},\qquad
 H_s(t)\le 2c_s(t/2)^{.24},\qquad
 k_s(t)\le4t^{-1.76}.
\]
Indeed $H_s(t)\le H_s(2t)=2c_{st}tF_s(t)\le4.002t F_s(t)$ up to $t=2$, so integrate the logarithmic derivative. Set
\[
 \tau=h=10^{-8},\quad a=1/16,\quad b=16 .
\]
Then $I_\tau(s)<10^6$. For $t\in[\tau,1]$ the record bound gives $tF_s(t)^2\ge 1-I_\tau(s)/D_s$, so $F_s(t)\ge .999/\sqrt t$. To the right of 1 use log convexity, $F_s(t)\ge\exp(-2.2(t-1))$. Consequently
\[
       c_s\ge .999(1-\sqrt\tau)+(1-e^{-2.2})/4.4>1.19 .
\]
In the notation of (U4)–(U5), the band row $M$ is bounded by
\[
 (1-h)^{-16/5}\big[1+1.02(a/(1-h))^2\big]+1+1.02((1+h)/b)^2
      \ \le\ 2.009 .
\]
The band energy bound $e$ is at least $(c_s-h-c_s h^{.24})/(1+h)^2\ge.987c_s$ by the formula for $C_s$. For the row envelopes use
\[
 H_f(r)\le 3k_s(a)\min(1,a/r),\quad
 H_l(r)\le 3\min(1,b/r),\quad H_P(r)\le 3\min(1,1/r).
\]
Indeed for any of the three sphere radii $w$ use (M5) up to $r=2w$ and thereafter monotonicity of $F_s$ throughout $[r-w,r+w]$. Since $k_s(a)<10^4$, both $H_Y(r)$ and its supremum over displacements up to $\tau$ are at most $5\cdot10^4\min(1,b/r)$. Integrating $r^2\min(1,b/r)^4$ gives $4b^3/3$. Thus
\[
 W_Z\le 2\cdot10^{19}/D_s,\qquad E_Z<.01,
\]
using $12k_s(h)<10^{16}$ and $H_Z(1)+1\le3$. The right side of (U5) is at most
\[
              \frac{2.009^2/(2\cdot.987)-1}{1.19}+.01
                      =\frac{744847}{838950}<1 .
\]
This proves (M6).

## M4. Excluding the two extremal spectral shapes

Take $T=60\,000\,000$, $q=.000612$, $a_0=e^{-15000}$, $b_0=e^{T+6}$ as in (S2). For $s b_0\le10^{-4}$ we have
\[
                     F_s(a_0)>(1+q)F_s(b_0). \tag{M7}
\]
Use the sequence of lattice scales $\lfloor s\xi\rfloor$ and profile $k_s$ in [sharper.md](sharper.md), S1–S6. The derivative estimates follow by (M4) and Taylor's formula under the contrary assumption. The bubble near the diagonal in S2 is controlled with $\epsilon=10^{-60}$ since
\[
 \int_0^\epsilon F_s(e^t r)^2\,dr
       =\epsilon F_s(e^t\epsilon)^2 D_{s e^t\epsilon}
       \le 10^{-12}(1+q)^2
\]
by (M6) for $0\le t\le T$. This supplies the stated substitute for (U1) there, including convergence by square integrability. The reflection estimate uses only the zero-field inequalities, (S3) and the window bounds at the tested separations. The contact argument now gives the same contradiction, proving (M7).

Set $t_2=10^{-6}$, $s=t_2/b_0$ and $t_1=a_0s$. Then
\[
 2\pi[F(t_1)-F(t_2)]>q\, 2\pi F(t_2) \ge (q/2)e^{-t_2}.
\]
In (M4) the contribution from $m<4$ to the difference on the left costs at most $16t_2$. Since $u^2 e^{-u}\le1$ for $u>0$, we obtain
\[
          I:=\int_{[4,\infty)}m^{-1}d\rho(m)
              \ \ge\ t_1^2 q/4 . \tag{M8}
\]

Finally (W4) gives along this subsequence
\[
            \lim \frac{\xi_2^2}{\xi^2}
                       =\frac{\int z^3\,d\rho}{\int z\,d\rho},\qquad z=1/m.
\]
Indeed $h(e^{-1/\xi})/(2\xi)\to1$ and $h(e^{-m/\xi})/h(e^{-1/\xi})\to1/m$ uniformly, by $1/u\le\coth u\le1+1/u$ for $u>0$. The denominator is between $1/2$ and 1. For $z\le1/4$ one has $4z^3-3z+1\ge1/4$. Using nonnegativity elsewhere and the atom at one gives a lower bound on the ratio of $3/4+I/16$. Using $z-z^3\ge(15/16)z$ there gives an upper bound of $1-15I/16$. Since $I/16\ge10^{-18}\exp(-2(T+15006))>\omega$ and the starting sequence was arbitrary, this proves (M2).

**Computer-assisted (certified arithmetic) and numerical examples.** The [tests](tests/massive.py) and [output](tests/massive.txt) check the rational and exponential estimates by exact inequalities and evaluate the spectral formulas on illustrative finite mixtures. The latter are numerical only.
