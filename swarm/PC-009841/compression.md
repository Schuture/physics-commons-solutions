# Matching modes under a photon-number constraint

**Proved analytically.** This is the input estimate for [recursive.md](recursive.md). A number projection of a Gaussian need not be Gaussian. We keep an upper bound in positive operator order and use a new Gaussian at every match. Its normalization is controlled by integrating the probability of the observed count over the uniform sphere before any worst-case estimate.

Use $m^{-0.18}\le\eta\le m^{-a_0}$ and $a_0,b,L$ as in [symbol.md](symbol.md). We allow a fixed number of steps, with fixed numbers of modes matched at each step. Use the good-plane data of (2) of [thirdstep.md](thirdstep.md), including (5) of window.md. In particular for the centered pure squeezed state $G_0$ on the $h-1$ modes other than the top one use pair amplitudes $\sqrt{\lambda_i/\lambda_1}$, $i\ge2$. Its total mean $d$ is $n-O(m\eta)$, and
\[
       H\asymp m/\eta,\quad \sum_{i\ge2}b_i(1+b_i)=H,\qquad
                \max_{i\ge2}b_i\le C\eta^{-2},\qquad
                        b_i=\lambda_i/(\lambda_1-\lambda_i).
\]

## 1. Gaussian facts and tails

Write $C$ for real quadrature covariance with vacuum $I$ and $G(C)$ for a normalized centered Gaussian density operator. The Husimi law in real coordinates $\sqrt2(\operatorname{Re}z,\operatorname{Im}z)$ for coherent amplitude $z$ has covariance $Q=(I+C)/2$. Indeed integrating the diagonal coherent density against a Fourier exponential gives the displacement characteristic function times the vacuum factor, by Gaussian integration of coherent kernels. The diagonal determines the operator by the coherent power series. For $G_0$ the quadrature eigenvalues at pair amplitude $s_i$ are $(1\pm s_i)/(1\mp s_i)$ by the Husimi density proportional to $\exp[-|z|^2+\operatorname{Re}\sum_i s_i z_i^2]$. Thus
\[
               \|C_0\|\le C_1\eta^{-2},\qquad
                         \operatorname{tr}C_0^2\le C_1m/\eta .    \tag{1}
\]
Passive coordinate changes use realification. Partial trace is compression onto the remaining complex modes, both quadratures. The number transform and the covariance after normalized tilt by $e^{\theta N/2}$ on both sides, $N$ total number, are
\[
   \mathbb E z^N=\det[I+(1-z)(C-I)/2]^{-1/2},\qquad
        Q_\theta=[e^\theta Q^{-1}+(1-e^\theta)I]^{-1}.            \tag{2}
\]
Indeed on a normalized coherent vector the tilt scales amplitude by $e^{\theta/2}$ with factor $\exp[(e^\theta-1)|z_{\rm coh}|^2/2]$. Integrate to obtain both identities, including trace convergence for positive tilts when the quadratic is positive definite by nonnegative number-diagonal terms. A tilt on just a subspace with quadrature projector $P$ uses
\[
        Q_\theta=D^{-1}[Q^{-1}+(e^{-\theta}-1)P]^{-1}D^{-1},
                                  \qquad D=e^{\theta P/2}.
\]
For $\theta=c\eta^2>0$ with small $c$ and $\|C\|\le C_2\eta^{-2}$, the change on a disjoint unit mode $x$ is thus at most $C_3\theta\|P C P_x\|^2$ by the inverse update formula, with $P_x$ selecting both quadratures. Normalization is bounded by a constant on a fixed number of tilted modes by (2) on their marginal.

Consider Gaussians obtained from $G_0$ by a fixed number of operations of common nonpositive number tilt, tracing away modes, or enlarging the covariance by a factor $1+m^{-5}$. The enlargement is physical by adding independent classical Gaussian displacements. Also allow a passive rotation of a product of two such states and tracing out modes. The ordered eigenvalues of the resulting covariance are at most a fixed multiple of one plus the corresponding ordered eigenvalues of $C_0$, using two copies in the product case. Indeed the fractional map (2) increases with the eigenvalue and brings it towards one, and compression obeys interlacing. Hence (1) still holds up to constants.

For any such Gaussian with photon total $X$ and mean $\bar X$,
\[
 \begin{split}
       \log\mathbb E e^{u(X-\bar X)}
             &\le C(m/\eta)u^2 &&(|u|\le c\eta^2),\\
       \log\mathbb E e^{-u(X-\bar X)}
             &\le C m u^{3/2} &&(\eta^2\le u\le c_0).
 \end{split}                                                       \tag{3}
\]
The first bound follows from (2) and (1). For the second first take $G_0$. The proof of (9) in Section 4 of thirdstep.md bounds its mass at $v\le n-Km\eta$ by $m^{C_4}\exp[-c(n-v)^3/m^2]$ for sufficiently large fixed $K$. That proof uses the coefficient bound (5) and curvature bound (3) of window.md and the product normalization (3) of residual.md. For larger $v$ one may use $d-v\le O(m\eta)$ directly. Maximizing $u(n-v)-c(n-v)^3/m^2$ gives $O(mu^{3/2})$, and $m\eta^3\gg\log m$.

For transfer let $d_i$ denote the eigenvalues of $(C-I)/2$ and $v=1-e^{-u}$. The centered log in (2) is
\[
          \tfrac12\sum_i [v d_i-\log(1+v d_i)+(u-v)d_i].
\]
The last sum costs $O(mu^2)$ in absolute value by eigenvalue comparison and $\operatorname{tr}C_0=O(m)$. Negative $d_i$ are at least $-1/2$ and cost $O(mu^2)$. On the positive half-line $x-\log(1+x)$ is comparable to $\min(x^2,x)$. The eigenvalue comparison therefore bounds the sum of the first two terms by a fixed multiple of the corresponding sum for one or two copies of $C_0$ plus $O(mu^2)$. This proves (3). The proof of the second estimate works down to any fixed positive multiple of $\eta^2$ with changed constants. For $0\le j\le C_5m$ it gives
\[
            \Pr(X\le\bar X-j)
                       \le\exp[-c_6(\eta j^2/m+j^3/m^2)].          \tag{4}
\]
For $j\le K_1m\eta$ use a small multiple of $\eta j/m$ in the first bound. Beyond use a small multiple of $j^2/m^2$ in the second bound, taking $K_1$ large enough.

Suppose a normalized state $\sigma$ with $R$ photons in $B$ modes satisfies
\[
                \sigma\preceq m^C\Pi_R G(C_{\rm in})\Pi_R         \tag{5}
\]
with $\Pi_R$ the number projection and $G$ having the preceding history. Here $C$ in an exponent is any fixed constant. Then the Gaussian mean is $R+O(\sqrt{m/\eta}\log m)$ by (3) and inverse polynomial mass at $R$. For a product of two such states with counts $r,s$, set $N=(r+s)/2,\ k=(r-s)/2$. For $J\gg\sqrt{m/\eta}\log m$ and $|k|\le J/2$ the color spin probabilities satisfy
\[
           \omega_J\le m^{C'}\exp[-c(\eta J^2/m+J^3/m^2)] .       \tag{6}
\]
Indeed the total spin projector commutes with both number projections. Drop the separate number projections in the Gaussian upper bound on spin mass at joint total $2N$. Rotate the two Gaussian colors by Haar $SU(2)$ and count the photons in one color. At this total spin $J$ contributes probability $1/(2J+1)$ of the magnetic line of count $N-J$. At each rotation the marginal mean is a convex combination of the two means since the Gaussian product is centered. It exceeds $N-J$ by at least $J/3$ for large sizes. Apply (4) to the rotated compression. The two covariances in this argument need not be equal.

## 2. A Gaussian product upper bound

For any centered Gaussian on one mode and some remaining modes with covariance $V$, $\|V\|\le C_1\eta^{-2}$ and off-diagonal block of norm at most $m^{-20}$, let $V_d$ be its block diagonal part. We have
\[
                    G(V)\preceq 2G((1+m^{-5})V_d)               \tag{7}
\]
for sufficiently large sizes, with a product on the right.

For detail, write $V=SDS^t$ with $S$ symplectic and $D$ diagonal with entries in equal pairs $d_j\ge1$. Orthogonally reduce $V^{1/2}\Omega V^{1/2}$ to two-dimensional skew blocks $d_j\Omega_2$ for the standard symplectic form $\Omega$, and take $S=V^{1/2}O D^{-1/2}$ with that orthogonal $O$. The uncertainty relation $V+i\Omega\succeq0$ follows by positivity of the second moment of complex linear combinations of quadratures, giving strict positive definiteness of $V$ and $d_j\ge1$. The linear canonical change acts unitarily. Indeed in the polar decomposition of $S$ the orthogonal symplectic part is passive and the positive symplectic part has reciprocal eigenvalue pairs with paired eigenvectors under $\Omega$. Choosing those vectors gives a passive conjugate of coordinate scalings, implemented on wave functions by normalized dilations. We have $\|S^{-1}\|=\|S\|\le\sqrt{\|V\|}$.

In these coordinates the change of covariance in (7) adds displacement noise of covariance
\[
                      R=m^{-5}D+O(m^{-20}\eta^{-2})
\]
in operator norm. Thus $R\succeq R_-=(1-m^{-3})m^{-5}D$ with $\det(R_-)/\det R=1-o(1)$ since dimension is $O(m)$. The Gaussian displacement density with covariance $R$ is pointwise at least $(1-o(1))$ times that with covariance $R_-$, by comparing densities in the same vacuum units. The state with covariance $D$ is a mixture of displacements of vacuum with noise covariance $D-I$. Adding $R_-$ to vacuum first produces a product of thermal states with vacuum mass $\prod_j(1+(R_-)_{jj}/2)^{-1}=1-o(1)$ using one factor per pair and $\operatorname{tr}D=O(m\eta^{-2})$. It dominates that multiple of vacuum by diagonality. Averaging the original displacements preserves the order, proving (7).


## 3. The price of conditioning on one count

Suppose (5) holds, $R,B\asymp m$, and an integer $0\le v\le m\eta^W m^\nu$ is given, with $3\le W\le L$ and $0<\nu<b/10$. A new input mode $x$ is drawn from uniform sphere measure with density
\[
      \frac{p_\sigma(v,x)}{p_F^R(v)},\qquad
      p_F^R(v)=\frac{D_{R-v}(B-1)}{D_R(B)},                      \tag{8}
\]
where $p_\sigma(v,x)$ is its probability of $v$ photons. The density integrates to one by the one-copy twirl. We then condition on $v$ in this mode. The choice of $v$ on the opposite side of the isometry is discussed in recursive.md.

For a real variable $u\ge v$, the flat probability is
\[
        p_F^u(v)=\frac{B-1}{u+B-1}
                      \prod_{j=0}^{v-1}\frac{u-j}{u+B-2-j}.
\]
The log of the product is increasing and concave since each difference of logarithms is. Choose $\theta\le0$ equal to **minus** its derivative at $R$, so $|\theta|\le C v/m$. Then
\[
               e^{\theta(u-R)}p_F^u(v)\le C p_F^R(v)             \tag{9}
\]
for every nonnegative integer $u$, defining the left side as zero below $v$. The prefactor outside the product costs at most a constant in this comparison.

Tilt the Gaussian in (5) by this $\theta$ as in (2), giving $\widetilde G=G(\widetilde C)$ and $A_\theta=e^{-\theta R}\operatorname{tr}G(C_{\rm in}) e^{\theta N}$. The right hand side of (5) is unchanged if the Gaussian there is replaced by $A_\theta\widetilde G$. Even if $A_\theta$ is large, the uniform sphere integral satisfies
\[
          \int \frac{A_\theta p_{\widetilde G}(v,x)}{p_F^R(v)}
                                         \,dx\le C.             \tag{10}
\]
Indeed the number measurement commutes with total number, so twirling $x$ gives the average of (9) over the original Gaussian number law. Therefore under (8), for any desired fixed $A>0$, except with probability $O(m^{-A})$,
\[
               A_\theta p_{\widetilde G}(v,x)
                                      \le m^{A+1}p_\sigma(v,x)  \tag{11}
\]
by Markov. This step is what permits repeated matches even when $v$ grows as a power of $m$.

We also have, except with probability smaller than any inverse polynomial under (8),
\[
  c_1 I\preceq P_x\widetilde C P_x-I_x\preceq C_1 I,\qquad
                   \|\widetilde C P_x\|^2\le m^{2\nu}/\eta.       \tag{12}
\]
The first comparison is on the two real directions of $x$. To see it, the covariance trace per quadrature is $1+2R/B+o(1)$ before tilting by (3),(5), and the tilt changes it by $O(|\theta|\operatorname{tr}(I+C_{\rm in})^2/B)=o(1)$ by (2). Uniform $x$ is uniform on the real sphere in $2B$ dimensions and so is each fixed quadrature phase. For a real positive form $M$ applied to a standard real Gaussian, the centered log moment generating function is at most $C s^2\operatorname{tr}M^2$ for $|s|\le c/\|M\|$, by diagonalizing and expanding the normal integral. Use this on $M=I,\widetilde C$ and divide by the squared Gaussian norm, using also phases $0,\pi/2,\pi/4$ for polarization. The first bound fails with uniform probability at most $C e^{-c m\eta^2}$. For $M=\widetilde C^2$ use $\operatorname{tr}M=O(m/\eta),\|M\|=O(\eta^{-4})$, taking $s=c\eta^4$. This gives failure at most $C\exp(-c m^{1+2\nu}\eta^3)$ for the second bound. Both absorb $(p_F^R(v))^{-1}\le e^{C(1+v)}$ from (8).

## 4. Additional input modes and the residual bound

After $x$ is revealed let $Y$ be a complex subspace of fixed bounded dimension orthogonal to $x$, allowed to depend on $x$. Suppose its span captures both covariance directions to error $m^{-20}$, that is,
\[
             \|P_{(x,Y)^\perp}\widetilde C P_x\|\le m^{-20}.      \tag{13}
\]
Measure all occupations on an orthonormal basis of $Y$ in the conditional input state after $v$. Denote the resulting label by $a$. We show that except with probability $O(m^{-A})$ for any fixed $A$,
\[
                 |a|\le m\eta^{W-1}m^{5\nu},                    \tag{14}
\]
and the normalized remaining state with $R'=R-v-|a|$ photons is bounded as in (5), with a new fixed polynomial factor and Gaussian covariance
\[
             C_{\rm new}=(1+m^{-5})\left.\widetilde C
                                      \right|_{(x,Y)^\perp}.     \tag{15}
\]
Restriction denotes compression. No choice of $Y$ in (14) requires knowing $a$.

Here is a useful scalar probability comparison. For a one-mode centered Gaussian whose quadrature eigenvalues lie in $[1+c_1,1+C_1]$, changing the covariance by norm $\delta=o(1)$ increases its probability of count $v$ by at most a factor $C e^{C\delta v}$. The state is a positive Gaussian mixture of coherent states since the covariance exceeds vacuum. In polar coordinates the coherent Poisson weight $e^{-|z|^2}|z|^{2v}/v!$ against this mixture integrates radially to a constant times $(1+q(\phi))^{-v-1}$ in each direction, where the positive quadratic density coefficient $q(\phi)$ varies by $O(\delta)$ uniformly. The determinant factor is bounded. This proves the comparison also at zero count.

On (12), tilt $\widetilde G$ on $Y$ by $s=c\eta^2>0$. The normalization is bounded, and by the subspace version of (2) this changes the covariance on $x$ by at most $C s m^{2\nu}/\eta=o(1)$. Consequently
\[
      \mathbb E_{\widetilde G}\mathbf1_{\{N_x=v\}}e^{sN_Y}
                      \le C e^{C s m^{2\nu}v/\eta}
                                         p_{\widetilde G}(v,x).
\]
The same left side for $\sigma$ is bounded by $m^C A_\theta$ times this expression by (5), since the number tests commute with total number. Integrate over $x$ as in (8), so the probability of conditioning on $v$ cancels, and apply (10) and exponential Markov. Since $m\eta^{W+1}\ge m^{0.1}$, the exponent from (14) dominates all costs. This proves (14), including the cases of small $v$.

For (15) discard labels of conditional probability less than $m^{-A-2}(1+R)^{-\dim Y}$ given $x,v$. Their combined probability is at most $m^{-A-2}$. Apply (5) with the tilt and take the block at $v,a$. The two total projections then become $\Pi_{R'}$ on the remaining modes. For the Gaussian between them, taking the $a$ block is bounded above by tracing out $Y$. After that trace (13) permits (7). Taking the $v$ block on $x$ now costs at most $C p_{\widetilde G}(v,x)$ by the scalar comparison and (12). Dividing by $p_\sigma(v,x)$ and the conditional probability of $a$ costs at most a fixed polynomial after incorporating $A_\theta$, by (11). This proves (15) and (5) for the next step. It also works when $Y$ is empty.

## 5. Choosing one subspace for all number labels

The subspace in (13) can be chosen without knowing any of the hidden populations. The projections onto previously removed modes, $\eta$, and the initial covariance are available in the input coordinates. At each step use $u=1-e^\theta$. Formula (2) is
\[
                Q_\theta=Q[I+u(Q-I)]^{-1}.
\]
In every allowed history $|u|\le C\eta^3 m^\nu$ (we may use a common upper power $\nu<b/10$ for all histories). Hence $\|u(Q-I)\|\le C\eta m^\nu\le m^{-a_0/2}$. Replace the inverse by its geometric series through $D_0=\lceil100/a_0\rceil$ powers. The one-step norm error is at most $C\eta^{-2}m^{-a_0(D_0+1)/2}$. The exact update is uniformly Lipschitz in the old $Q$ on the corresponding norm balls, by the inverse identity and $|u|\|Q\|=o(1)$. Compressions and the tiny enlargements have bounded norm as maps on differences. Thus over any fixed number of steps the total error is $o(m^{-30})$.

Use these finite polynomial expressions in all successive formal variables $u$ including the current one. Project the resulting columns of $\widetilde C P_x$ off $x$ and keep the complex span of their coefficient vectors. There are boundedly many, since the degree and number of variables are bounded recursively at each fixed step, independently of the number of modes. We use two real input quadratures as columns and allow their complex span after identifying the real output with complex mode coordinates. Orthogonalize in any fixed order, omitting a vector if its distance to the preceding span is less than a threshold between $m^{-26}$ and $2m^{-26}$. The resulting $Y$ satisfies (13): omitted coefficients have distance at most $2m^{-26}$ each and the monomials have magnitude at most one. Including extra directions makes no difference to the proof, provided there are boundedly many and they are chosen on this side of the match. Polynomial coefficients before orthogonalization have at most polynomial norm, with an arbitrarily large fixed exponent allowed, by the finite recursion and (1). The threshold convention permits stable computation as detailed in recursive.md.

