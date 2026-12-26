**Summary — proved.** We estimate the first variation of the interval entropy under the total energy current applied on just one side of the ring. The response at one end of an interval of length $n$, times $n$, approaches a constant with an error summable over dyadic scales. We use a sine on the whole ring, the two conservation equations (H2), the matrix element estimate (I1), and the entropy derivatives of [RESPONSES.md](RESPONSES.md). The constant is identified in [TRANSLATION.md](TRANSLATION.md).

# A current with linearly varying weight

## K.1. Statement and notation — proved

We use [NOTES.md](NOTES.md), [STRESS.md](STRESS.md), [FIELDS.md](FIELDS.md) and [RESPONSES.md](RESPONSES.md). Work in the physical basis, and denote physical Heisenberg evolution by $Y(\tau)=e^{i\tau H_N}Ye^{-i\tau H_N}$. Write $\widetilde Y_i$ for the centered five-term average with weights $(1,4,6,4,1)/16$, i.e. $\bar Y_{i-2}$ of (I1). This average respects the two conservation identities. Put
\[
 R_I(Y)=i\omega_N([Y,Z_I])=2\Re\langle-iY\Omega_N,z_I(\Omega_N)\rangle
\]
for selfadjoint $Y$. This is the derivative of $S(I)$ for the unitary $e^{-iuY}$ at $u=0$. It vanishes on each operator supported on one side of the bipartition $I,I^c$. In particular, for $I=[1,n]$ and $n,N-n$ sufficiently large define
\[
 a_{n,N}=\sum_{|i-n|\le 5}R_I(\widetilde j_i),\qquad
 b_{n,N}=\sum_{|i-n|\le 5}(i-n-1/2)R_I(\widetilde j_i).
\]
The choice 5 just covers all possible crossings at the right end. These expressions are unchanged on replacing $\widetilde j$ by $j$ since the average has unit mass and zero first moment. Reflection about the center of $I$ reverses $j$, so the analogous quantities at the left end are $-a_{n,N}$ and $b_{n,N}$, with the moment measured from the left cut $1/2$.

Write
\[
 L_0(n)=\log(2+n),\qquad
 \delta(n)=\frac{(1+\log L_0(n))^2}{L_0(n)^2}.
\]
We prove that for any fixed $B>2$ there is a constant $a_*$, independent of $B$, such that
\[
       n a_{n,N}=a_*+O_B(\delta(n)),\qquad
       L_0(n)^2\le N/n\le L_0(n)^B .                              \tag{K1}
\]
All asymptotic estimates here are uniform in this range and $N$ is even.

We first have $b_{n,N}=b_*+O_B(n^{-\gamma})$ for some $\gamma>0$. Apply (J13) to its fixed finite sum. The hypotheses at $r=1$ hold since each iterated commutator of a fixed local operator with $H_N$ has bounded norm uniformly in $N$ by locality. The right hand commutator in (J13) is then also local on a fixed number of sites. It converges to a bulk value with a power rate by (66), and the error of (J13) has a power rate too.

Use
\[
 f_i=\frac{N}{2\pi}\sin\big(2\pi(i-(n+1)/2)/N\big),\quad
 g_i=f_{i+1}-f_i,\qquad F=\sum_i f_i\widetilde j_i,\quad
 Q_g=\sum_i g_i\widetilde X_i,\qquad \theta=\pi n/N .
\]
Taylor expansion at the two ends, with second derivative $O(1/N)$, gives by (J11)
\[
 R_I(F)=\frac N\pi\sin\theta\,a_{n,N}+2\cos\theta\,b_{n,N}
                                    +O(L_0(n)/N).                 \tag{K2}
\]
We show that $R_I(F)$ itself tends to a constant with error $O_B(\delta(n))$.

## K.2. Time averages and the last scale — proved

Put $\omega=2v\sin(\pi/N)$. Directly from (H2) and $X$ of I.1,
\[
              F''(\tau)+\omega^2 F(\tau)=Q_g'(\tau).             \tag{K3}
\]
Indeed the derivative of $F$ uses the difference $f_{i+1}-f_i$ on $\widetilde t_i$. Differentiating the part $v^2\widetilde h_i$ gives the discrete second difference on $f$.

Choose a fixed real, smooth, even weight $w$ of compact support in a sufficiently small neighborhood of zero, with integral one and second moment zero. For example take a combination of two dilates of a smooth even bump. Make the support small enough that $\phi(u)=\int w(t)\cos(ut)\,dt\ge1/2$ on $[0,2\pi v]$. For $1\le r\le N$ set
\[
 W_r(\tau)=w(\tau/r)/(r\phi(\omega r)),\qquad
 A_r=\int W_r(\tau) F(\tau)\,d\tau .
\]

We will use a consequence of (I1) repeatedly. For $1\le r\le N$, $H\ge1$, the compression to $r(H_N-E_0)/v\le H$ of $\widetilde X_i$ has norm at most
\[
             C(1+H)^4 r^{-2}L_0(r)^{-2}.                         \tag{K4}
\]
This follows by using $r/H$ for the length and bounding the ratio of logarithms by $C(1+\log(1+H))$, or using the operator norm for $r/H<2$. Consequently, for $p$ in any bounded set of smooth functions supported in a fixed compact interval,
\[
 Y=\int p(\tau/r)\sum_{i\in D}u_i\widetilde X_i(\tau)\,d\tau
\]
satisfies, with $U=\sum_{i\in D}|u_i|$,
\[
 \|1_{[H,\infty)}(r(H_N-E_0)/v)Y\Omega_N\|
       \le C_m(1+H)^{-m}\frac{U}{r L_0(r)^2}\qquad (H\ge0).       \tag{K5}
\]
Indeed use (K4) on successive unit bins and the Fourier multiplier $r\widehat p(\pm r\epsilon)$ with excitation energy $\epsilon$. All derivative bounds on the test are understood to be uniform. By the same bin decomposition (J11) gives, for such selfadjoint operators,
\[
              |R_I(Y)|\le C\frac{U}{r L_0(r)^2}(1+\log_+(n/r)).    \tag{K6}
\]
Here and below the vacuum part gives a real inner product before multiplication by $i$, hence contributes zero. To see the sum explicitly, on bin $[j,j+1)$ the norm bound for the orthogonal part of $z_I$ is $C(1+\log_+(n/r)+\log(1+j))$ by (J11) with $r/(j+1)$, or the full norm for $j+1>r$.

At the largest scale,
\[
                             |R_I(A_N)|\le C L_0(N)^{-2}.          \tag{K7}
\]
The point here is that the coefficient of $F$ in the spectral version of (K3) has no resonance on the vectors involved. Both $F\Omega_N$ and $Q_g\Omega_N$ are total spin singlets with physical translation phase relative to the vacuum $e^{\pm2\pi i/N}$, permitting a sum of the two eigenspaces. For the limiting energy $2\pi$ in units $K_N$, (I6) and the momentum identification of I.2 give, in these two momenta, just the three vectors $J_{\pm,-1}^a\Omega$ for each sign. Indeed the chiral weights are $(1,0)$ or $(0,1)$ in (I6), of multiplicity three, and (I8) gives three orthogonal nonzero vectors. These transform as spin one. This excludes any sequence of normalized singlets in these energy and momentum clusters, by subsequential convergence of the finite clusters and the rotations of §10 and I.3. Therefore $|N\epsilon/v-N\omega/v|$ is bounded below by a positive constant on the indicated singlets for large $N$. In a component of energy $\epsilon$ the equation is
\[
               (\omega^2-\epsilon^2) F\Omega_N=i\epsilon Q_g\Omega_N
\]
with projections understood. The multiplier $\epsilon/|\omega^2-\epsilon^2|$ is at most $C N$. Use (K4) with $r=N$ and $\sum |g_i|\le N$, and the rapidly decreasing multiplier for $A_N$. The norm of the vector in bin $j$ of $K_N$ is at most $C_m(1+j)^{-m}L_0(N)^{-2}$. Summing with (J11) proves (K7).


## K.3. Differences of consecutive time averages — proved

Telescope $F$ to $A_1$, then through $A_2,A_4,\ldots$ up to $A_N$, using $N$ as the last scale if it is not a power of two. In $A_r-A_{\lambda r}$ we thus use $1<\lambda\le2$. For this difference let $D=W_r-W_{\lambda r}$ and for $F-A_1$ let $D=\delta_0-W_1$ and $r=1$. The solution of
\[
 G''+\omega^2 G=D,\quad
 G(\tau)=\int_{-\infty}^\tau \frac{\sin(\omega(\tau-t))}{\omega}D(t)\,dt
\]
has compact support in $[-C r,C r]$, by the vanishing sine and cosine moments. It is even by uniqueness among compactly supported solutions. The expression at zero frequency is defined by continuity. By (K3) the corresponding difference is exactly
\[
             \int k_{\omega,r}(\tau) Q_g(\tau)\,d\tau,\qquad
             k_{\omega,r}=-G'.                                   \tag{K8}
\]
These kernels are odd. Except for the initial difference, in the variable $\tau/r$ they are uniformly smooth with fixed compact support. Also $k_{\omega,r}-k_{0,r}$ is $O((r/N)^2)$ in every such norm. This follows by scaling and smooth dependence on $(\omega r)^2$ on a compact set. For the initial difference the kernels have just a bounded jump at zero and the analogous supremum estimate holds on the two open half-lines. For $k_{0,r}$, the vanishing second moments in the choice of $w$ give
\[
              \int \tau k_{0,r}(\tau)\,d\tau
                   =\int G_{\omega=0}(\tau)\,d\tau=0.
\]
The first equality is integration by parts and the last follows from $2\int G_{\omega=0}=\int t^2 D_{\omega=0}(t)\,dt$. Thus $k_{0,r}=p_r''$ for a compactly supported function $p_r$ with $r^{-2}p_r(r t)$ uniformly smooth and supported in $[-C,C]$, except that for the initial difference we only need the bounded kernel $k_{0,1}$ itself.

Here are localization details for (K8). Fix $D_r=\lceil C_1(r+\log N)\rceil$ with sufficiently large $C_1$. Retain terms on bonds $i$ at distance at most $D_r$ from one of the two boundary bonds, using their union, and cut their evolutions to radius $D_r$ about $i$ when useful. Each omitted term has zero response after a cut to slightly less than its distance from the nearer boundary (allowing for the fixed support radius). Thus (14) and (J11) give an $O(N^{-10})$ error in the response, by choosing $C_1$ large and summing. We can cut inside the retained terms with the same precision in operator norm. In fact the norm errors for the retained terms, including all sums and time factors, are bounded by $C N^2 e^{-cD_r}$, with $c C_1$ as large as needed. Such errors preserve (J6) at scale $r$ with uniform constants. To see this, for the cut observable use nested commutators with the full Hamiltonian. In a commutator of fixed order $p$, the error obeys the same exponential bound with at most a polynomial factor in $D_r$, independently of $N$. Indeed telescope each evolved local term from radius $D_r$ to the full ring in unit enlargements. At radius $l\ge D_r$ the norm difference is $O(e^{-c l})$ by (14), and commutation $p$ times costs at most $C_p(1+l)^p$ by the number of intersecting Hamiltonian terms. Applying to the vacuum converts commutators to energy powers. This proves the stated uniformity.

Fix a large exponent $A$ to be chosen below. For $r\ge n/L_0(n)^A$ the retained set has at most $C r$ sites, with the constant independent of $n$. At these scales there are $O_{A,B}(1+\log L_0(n))$ differences. Applying (K6) directly to the retained indices, with the full evolution, bounds their summed responses by
\[
                         O_{A,B}(\delta(n)).                       \tag{K9}
\]

At the smaller scales $\lambda=2$ except for the initial difference. The retained sets are disjoint for large $n$, and we can replace $k_{\omega,r}$ by $k_{0,r}$ and $g$ by $\cos\theta$ on both, at a total cost $O_B(\delta(n))$ in response. In fact the difference in the weights is $O((D_r+1)/N)$ by their explicit formula. For $r\ge\log N$ use (K6) with $U\le C r$ times the small factor $C(r/N+(r/N)^2)$, using the scaled test bound for the kernel replacement. The sum is $O(n/N)$ by geometric summation of $r(1+\log(n/r))$ up to $n$. For $r<\log N$ use the ordinary operator norm in (K8) and (J11), giving $O(N^{-1}(1+\log N)^C)$, including the initial difference. Here $n/N\le L_0(n)^{-2}$.

Translate the right endpoint to bond zero. By reflection, $\widetilde X$ is even and the two local responses with the new weights agree. Define
\[
 c_N(q,\tau)=i\omega_N([\widetilde X_0(\tau),h_q]),\qquad
 M_N(\tau)=\frac12\sum_{q\ {\rm mod}\ N}d(q,0)^2 c_N(q,\tau),
\]
where $d$ is periodic bond distance. We have
\[
 \begin{split}
 R_I(F) &=8\cos\theta\sum_{\rm small}\int k_{0,r}(\tau)M_N(\tau)\,d\tau
                           +O_B(\delta(n)),                         \tag{K10}
 \end{split}
\]
where the sum includes the initial difference. We next justify both the error and the coefficient in this identity.

## K.4. The boundary sum — proved

For the right end take the selfadjoint
\[
 Y_r=\int k_{0,r}(\tau)\sum_{|x|\le D_r}\widetilde X_x(\tau)\,d\tau
\]
with cut evolutions as above. It is supported within $2D_r+O(1)$ of the cut. For full evolutions (K5) gives the bound in (J6) on dividing by $C(1+D_r/r)$, including a bounded vacuum norm after this division. The cut errors preserve these bounds as just shown. The initial kernel at scale one is also admissible after this division by direct commutation any fixed number of times with the Hamiltonian on each uncut term. All ordinary operator norms are polynomial in $N$. Use the extension of (J13) with $d=D_r$ and $m$ sufficiently larger than $D_r$, for example $m\ge 5D_r$. We obtain
\[
       R_I(Y_r)=4i\omega_N([Y_r,K_{\rm tent}])
                             +O((1+\log N)^C(D_r/n)^\kappa).
\]
Here $C,\kappa>0$ can be chosen independently of $A$. The sum of the errors is $O(L_0(n)^{-3})$ on taking $A$ large enough. Indeed there are at most $O(\log N)$ terms, $D_r/n\le C'L_0(n)^{-A}$ for large $n$, and $\log N\le 2\log n$. This fixes $A$.

Restore full evolution in the commutator, with error $O(N^{-8})$ using $\|K_{\rm tent}\|\le C N^2$. The summands are $c_N(k-x,\tau)$ with $k$ the bond index in the tent. At the relevant times the sum of terms with $d(k-x,0)>D_r$ is negligible by (14), even with polynomial weights as above. For $|q|\le D_r$, the sum of the tent weights on $k=x+q$ for $-D_r\le x\le D_r$ equals
\[
               \sum_{x=-D_r}^{D_r} (x+q)_+
                    =\tfrac12(D_r+q)(D_r+q+1).
\]
All these bonds are on the linear portion or outside the tent. The constant and linear parts in $q$ contribute only $O(N^{-8})$ after summation and integration. Indeed $c_N(-q,\tau)=c_N(q,\tau)$ by reflection about bond zero, and $\sum_q c_N(q,\tau)=0$ by stationarity. The tail beyond $D_r$ is exponentially small in $D_r$ as above. This leaves exactly the integral against $M_N$ to the indicated precision. The factor 4 and the equal response from the other end give (K10), in view of (K7)–(K9).


## K.5. Summing the moments — proved

For $r$ a power of two let $m_N(r)$ be the integral against $M_N$ in (K10) for the difference with $\lambda=2$. Reserve the index $r=0$ for the initial difference and use $1$ in place of its scale. We claim
\[
 \begin{split}
 |m_N(r)|&\le C L_0(r)^{-4}\qquad (1\le r\le c_2 N),\\
 |m_N(r)-m_\infty(r)|&\le C(1+r)^C N^{-\gamma_1}
                    \qquad(0\le r\le c_2 N) ,                     \tag{K11}
 \end{split}
\]
for a sufficiently small fixed $c_2>0$ and some $\gamma_1>0$. Here $m_\infty(r)$ denotes the limit through even sizes for fixed $r$.

For the first inequality use stationarity to move two time derivatives to $h_q$ in $c_N$. By (H2), $h_q''=t_{q-1}-2t_q+t_{q+1}$. The second difference of $d(q,0)^2/2$ is $1-N1_{q=N/2}$. Consequently,
\[
 M_N''(\tau)
    =\sum_q i\omega_N([\widetilde X_0(\tau),\widetilde X_q])
       -N i\omega_N([\widetilde X_0(\tau),t_{N/2}]).
\]
In the sum we used that the difference between the totals of $t$ and $\widetilde X$ is $v^2 H_N$ plus a constant. Integrate this identity against $p_r$ of K.3. The left side gives $m_N(r)$ by two integrations by parts. The last term on the right is exponentially small in $N$ with polynomial prefactors for $r\le c_2N$, by taking $c_2$ small. In the sum retain $d(q,0)\le C_2 r$, with the remainder bounded by $C(1+r)^C e^{-c r}$ by (14) and geometric summation, taking $C_2$ large. Each integrated commutator remaining costs at most
\[
                C r^3 r^{-4} L_0(r)^{-4}.
\]
Indeed its two terms are matrix elements of the multiplier $\widehat p_r(\pm\epsilon)$ between the two local $\widetilde X$ vectors on the vacuum. On bin $j$ in $r(H_N-E_0)/v$ both projected norms are $\le C(1+j)^4 r^{-2}L_0(r)^{-2}$ by (K4), and the multiplier is bounded by $C_m r^3(1+j)^{-m}$ for every $m$. The $O(r)$ sites thus give the first line of (K11). This use of both factors of the flux defect is why the summation gives a fourth power of the inverse logarithm.

For the second line compare with any larger even ring $N'$. Use the original definition with $k_{0,r}$ and $M_N$, retaining $|q|\le C_3(1+r+\log N)$ and cutting evolution at that radius. The cost on either ring is $O(N^{-5})$ by (14), summing the polynomially weighted exponential tail in $q$. Increase $C_3$ and reduce $c_2$ if necessary. The two retained expressions are the same local observable on a common interval of length $O(1+r+\log N)$, with norm bounded by a fixed polynomial in that length by direct summation. By (66) their expectations differ by $C(1+r)^C N^{-\gamma_1}$ for some positive $\gamma_1$, absorbing powers of $\log N$ in the exponent. This proves existence of the fixed-scale limit and the second line, also for the bounded initial kernel.

It follows that
\[
              M_*=m_\infty(0)+\sum_{q=0}^\infty m_\infty(2^q)
\]
converges absolutely. In (K10) replace the terms up to $n^\sigma$ by these limiting terms, with total error $O(n^{-\gamma_1/2})$ by (K11) for sufficiently small fixed $\sigma>0$. The remaining finite-size terms and the infinite tail above $n^\sigma$ are both $O_\sigma(L_0(n)^{-3})$ by the first line of (K11). Therefore
\[
               R_I(F)=8\cos\theta\, M_*+O_B(\delta(n)).
\]
Insert this and the power limit of $b_{n,N}$ in (K2). Since $\theta\le\pi L_0(n)^{-2}$, multiplication by $\theta/\sin\theta$ gives (K1) with
\[
                              a_*=8M_*-2b_* .
\]

**Numerical.** `tests/dilation.py` checks the discrete moment identity including the opposite bond, the half-line sum, the wave equation, the compact kernels, the reflection signs and current responses on small rings. See `output/dilation.txt`. These tests do not establish any decay rate.

