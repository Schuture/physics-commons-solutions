# Finite-size scaling of the ordered-phase nonlinear susceptibility in spin glasses above six dimensions (PC-006101)

## Summary and Verdict

**Partial result.** Consider the nearest-neighbour Ising spin glass with symmetric bonds in integer dimension $d>6$ at fixed $0 < T < T_c$. Assume full replica symmetry breaking (RSB) with the Parisi overlap distribution in a selected Gibbs state, supported on $q\ge 0$. This assumption specifies the overlap weights more closely than just requiring nonzero local means. In scaling statements $\sim$ denotes a leading power up to a nonzero constant, and $a\ll b$ means $a/b\to0$.

1. **Window and periodic box.** The tree-level answer $|\chi_3^{\rm win}|\sim L$ with $\chi_3^{\rm win}<0$ is for a **side-$L$ window in an infinite system**. Take the system size to infinity, then $h\to0^+$, then grow the window. The small-momentum kernel $\widetilde G(p)\sim(\sqrt u/w)/p$ gives $G(r)\sim r^{-(d-1)}$.

   In a **whole periodic box**, summing over all separations selects **$p=0$ exactly**. For $L^{-d/4}\ll h\ll L^{-3/2}$, assuming the field dominates finite-size rounding, the tree-level prediction is $|\chi_3^{\rm per}(L,h)|\sim h^{-2/3}$, so $L\ll |\chi_3^{\rm per}|\ll L^{d/6}$. The response is of order $L$ only at the upper edge $h\sim L^{-3/2}$. For $h\propto L^{-a}$ in the interior the exponent is $2a/3$, with $3/2 < a < d/4$. The lower edge uses a heuristic finite-size estimate (§2.2).

2. **Origin of the $L^4$ estimate.** Read's exponent $d-4$ concerns the squared correlation of a metastate-averaged state. The response in the question forms the combination $C_{ij}^2-4m_i m_j C_{ij}+3m_i^2m_j^2$ within a Gibbs state before any metastate average. Its plateau cancels in the assumed sector. The equilibrium field dependence also differs from the coarsening ansatz (§4).

3. **Scope.** The Fourier projection is exact. The kernel and field response are predictions of a truncated, tree-level replica theory. Applying the infinite-volume field response to the periodic zero mode requires an additional assumption. This analysis leaves open the selected zero-field periodic power, the effect of other selection protocols and fluctuation corrections beyond tree level.

## 1. What is being summed?

### 1.1 Relation to the uniform-field derivative

Write $m_i=\langle S_i\rangle$, $C_{ij}=\langle S_i S_j\rangle$ and

$$
G_B(i,j)=C_{ij}^2-4m_i m_j C_{ij}+3m_i^2m_j^2,\qquad
G(i-j)=\overline{G_B(i,j)}.
$$

The overbar averages the bonds and, when relevant, the choice of Gibbs state **after** forming $G_B$. For a field conjugate to $\sum_{i\in V}S_i$, the third derivative of the magnetization per spin in $V$ is

$$
\chi_3=\frac{\beta^3}{|V|}\sum_{i,j,k,l\in V}
\overline{\kappa(S_i,S_j,S_k,S_l)} ,
$$

where $\kappa$ is the joint cumulant. The Ising identity $S_i^2=1$ gives
$\kappa(S_i,S_i,S_j,S_j)=-2G_B(i,j)$, including $i=j$.
Three pairings count the all-equal case three times, so the part with all site multiplicities even is

$$
\chi_{3,\rm even}=-6\beta^3\,\mathcal S_V+
\frac{4\beta^3}{|V|}\sum_{i\in V}\overline{1-4m_i^2+3m_i^4},
\qquad
\mathcal S_V=\frac1{|V|}\sum_{i,j\in V}G(i-j).
$$

The second term is bounded. At zero field, if the bond law and state selection are covariant under local spin and bond sign changes, cumulants with an odd multiplicity at some site average to zero. A fixed nonzero uniform field breaks this gauge symmetry. We use the problem's identification of the growing part with the $G$ sum in the selected zero-field sector. At $h>0$ we also check the exponent directly from the tree-level equation of state (§2.2), since the paired terms alone need not give the full prefactor.

### 1.2 Two spatial sums

For the entire periodic torus $\Lambda_L$, $N=L^d$, use

$$
G_L(r)=\frac1N\sum_p e^{ip\cdot r}\widetilde G_L(p),
\qquad p_\mu=\frac{2\pi n_\mu}{L},\quad n_\mu=0,\ldots,L-1 .
$$

The disorder average is translation invariant for this geometry and a uniform field. Each displacement occurs $N$ times in the double sum. In each coordinate the Fourier sum is a geometric series equal to $L$ for $n_\mu=0$ and zero otherwise. Thus

$$
\mathcal S_{\rm per}
=\sum_{r\in\Lambda_L} G_L(r)
=\frac1N\sum_p\widetilde G_L(p)
 \underbrace{\sum_{r\in\Lambda_L} e^{ip\cdot r}}_{N\delta_{p,0}}
=\widetilde G_L(0).
$$

In particular the first nonzero mode $p_{\min}=2\pi/L$ has **zero weight**. This identity by itself gives no estimate of $\widetilde G_L(0)$.

To compare with a window, put $W_L=\{0,\ldots,L-1\}^d$ inside a periodic system of side $L_{\rm sys}\ge L$. Restrict both sites to $W_L$. Inserting the Fourier series gives

$$
\mathcal S_{W_L,L_{\rm sys}}=\sum_p K(p)\,\widetilde G_{L_{\rm sys}}(p),\qquad
K(p)=\frac{\left|\sum_{j\in W_L}e^{ip\cdot j}\right|^2}{L^d L_{\rm sys}^d},
\qquad K(0)=\left(\frac{L}{L_{\rm sys}}\right)^d .
$$

The weights sum to one by orthogonality. At $L_{\rm sys}=L$ the zero mode has all the weight. Taking $L_{\rm sys}\to\infty$ first at fixed $L$ and positive $h$ makes its individual contribution vanish, since the field-regulated zero-momentum kernel in §2.2 is finite. The remaining modes form a continuum. We then take $h\to0^+$ in the selected state.

To measure this window response, keep the selected state and couple a probe $g$ to $\sum_{i\in W_L} S_i$. Differentiate the magnetization per spin of $W_L$ three times at $g=0$. The probe is uniform inside the window. Applying it everywhere and restricting only the measured magnetization would still sum over sites outside the window. Counting pairs without periodic wrapping gives

$$
\mathcal S_{\rm win}=
\sum_{r\in\mathbb Z^d}G_\infty(r)
 \prod_{\mu=1}^d\left(1-\frac{|r_\mu|}{L}\right)_+
=\int_{\rm BZ}\frac{d^d p}{(2\pi)^d}\,
\widetilde G_\infty(p)\frac{1}{L^d}
\left|\sum_{j\in W_L}e^{ip\cdot j}\right|^2 ,
$$

where $(z)_+=\max(z,0)$ and BZ is the Brillouin zone. Here $p\sim 1/L$ describes the width of a continuum weight. For $G_\infty(r)\sim A |r|^{-(d-1)}$ with $A>0$, rescaling $r=L y$ gives

$$
\mathcal S_{\rm win}\sim
A L\int_{[-1,1]^d}\!d^d y\,
\frac{\prod_\mu(1-|y_\mu|)}{|y|^{d-1}} .
$$

The integral is positive and finite. The radial measure cancels the singularity at the origin. Equivalently, lattice shells of unit thickness have $O(|r|^{d-1})$ sites each, so the region $|r|<\epsilon L$ contributes at most $O(\epsilon L)+O(1)$. Away from that region the rescaled sum converges as a Riemann sum. Thus the growing term $-6\beta^3\mathcal S_{\rm win}$ in §1.1 is negative and linear in $L$.

## 2. Tree-level calculation of the response kernel

### 2.1 Replica projection and the reduced matrix

We use the truncated Landau theory of [De Dominicis, Giardina, Marinari, Martin and Zuliani (DGMMZ)](https://arxiv.org/pdf/cond-mat/0408088), with a gradient term normalized to give $p^2$ in the Hessian and positive couplings $w,u$. Treating this expansion as an effective description at the temperature of interest is a modeling assumption. Write $p=|\mathbf p|$ for the magnitude of a wavevector and $H=\beta h$ for the dimensionless field. In the source convention used here the potential for a symmetric, zero-diagonal overlap matrix $Q=(q_{ab})$ is

$$
\mathcal F(Q)=-\tau\sum_{a < b}q_{ab}^2
-\frac w6\operatorname{Tr} Q^3
-\frac u6\sum_{a < b}q_{ab}^4-H^2\sum_{a < b}q_{ab}.
$$

The stationary equation in the independent variables $a < b$ is

$$
-2\tau q_{ab}-w(Q^2)_{ab}-\frac{2u}{3}q_{ab}^3=H^2 .
$$

The fluctuation matrix $M$ has entries

$$
 M^{ab;ab}=p^2-2\tau-2u q_{ab}^2,\quad M^{ab;ac}=-wq_{bc}
 \quad(b\ne c),\quad M^{ab;cd}=0\quad\text{(all distinct)}.
$$

Let $\mathcal G=M^{-1}$ for $p>0$. Two overlap pairs with two, one or zero common indices give, respectively, the replica realizations of $C_{ij}^2$, $m_i m_j C_{ij}$ and $m_i^2m_j^2$. Write $T_1,T_2,T_3$ for the corresponding averages of fluctuation entries, all in the same Gibbs state. For each of the $D=n(n-1)/2$ unordered pairs, the numbers of pairs of these three types are $1,2(n-2),(n-2)(n-3)/2$. Thus for the vector $\mathbf 1$ on the pair space,

$$
\frac{\mathbf 1^T\mathcal G\mathbf 1}{D}
=T_1+2(n-2)T_2+\frac{(n-2)(n-3)}{2}T_3
\ \xrightarrow{n\to0}\ T_1-4T_2+3T_3
=:X(p)=\chi_{\rm fl}^{\alpha=2}(p).
$$

Here $\alpha=2$ labels the combination in [DGMMZ Eq. (7)](https://arxiv.org/pdf/cond-mat/0408088). The $\alpha$ in the coarsening argument in §4 is a decay exponent. The counting identity at integer $n$ is exact. The $n\to0$ continuation and the Parisi saddle are assumptions of replica theory. Applying the same projection to the disconnected matrix $q_{ab}q_{cd}$ gives
$D\,(\sum_{a < b}q_{ab}/D)^2\to0$ for a finite continued mean overlap. Thus the constant plateau cancels. The fluctuation term $X$ remains, including its zero mode. In this convention $X$ gives the singular part of $\widetilde G$ at tree level. Factors converting the kernel to a field derivative are kept separate.

For an $R$-step Parisi matrix with nested block sizes $p_0=n,p_1,\ldots,p_R,p_{R+1}=1$ and overlaps $q_r$, a pair belongs to class $r$ if it shares a block of size $p_r$ but splits at $p_{r+1}$. Vectors constant on these pair classes form an invariant subspace of $M$. Write $\Delta_r=p_r-p_{r+1}$. On this subspace, counting the third index in $M^{ab;ac}$ gives

$$
A_{rs}=\delta_{rs}\left[p^2-2\tau-2u q_r^2
+2w\left(p_{r+1}q_r-\sum_{v>r}\Delta_v q_v\right)\right]
-2w\,\Delta_s\,q_{\min(r,s)} .
$$

For a pair in class $r$, the third replica can lie outside its common block ($s < r$), or closer to one member of the pair ($s>r$). The two choices of shared index give the factor of two. At $s=r$ the coefficient of $-2w$ is $(p_r-2p_{r+1})q_r+\sum_{v>r}\Delta_v q_v$ after the diagonal terms are combined. Each replica has $\Delta_r$ partners in class $r$, so

$$
X(p)=\lim_{n\to0}
\frac{\sum_r\Delta_r(A^{-1}\mathbf 1)_r}{\sum_r\Delta_r}.
$$

This inversion uses only $R+1$ components. For a replica-symmetric matrix with diagonal $M_1$, shared-index entry $M_2$ and vanishing disjoint entry, it gives $1/(M_1-4M_2)$ at $n=0$.

### 2.2 Continuum solution and limiting cases

In the continued hierarchy $p_0=0 < p_1<\cdots < p_{R+1}=1$, the weights $\Delta_r/\sum_s\Delta_s=p_{r+1}-p_r$ tend to $dx$ on $[0,1]$ in the full RSB limit. The truncated saddle with $0\le x_0\le x_1<1$ is

$$
q(x)=\frac{w}{2u}
\begin{cases}
x_0 & 0\le x\le x_0,\\
x   & x_0\le x\le x_1,\\
x_1 & x_1\le x\le1,
\end{cases}
\qquad
q_i=\frac{w}{2u}x_i\ (i=0,1),\quad
\tau=wq_1-u q_1^2,\qquad H^2=\frac{4u}{3}q_0^3.
$$

The upper breakpoint $x_1>0$ is fixed by temperature. At fixed $T$, $H$ and $h$ differ by a constant and have the same scaling with $L$. To check the saddle, the continued Parisi product is

$$
(Q^2)(x)=-2\bar q\,q(x)-\int_0^x [q(x)-q(t)]^2\,dt,\qquad
\bar q=\int_0^1 q(t)\,dt .
$$

Differentiating the stationary equation on the sloped interval and dividing by $q'(x)$ gives

$$
-2\tau-2u q(x)^2+2w\left[xq(x)+\int_x^1 q(t)\,dt\right]=0 .
$$

One more derivative gives $2u q(x)=wx$. The preceding identity extends to the plateaux by continuity since its left side is constant on each. At $x_1$ it fixes $\tau$, and at $x=0$ it gives $-2\tau+2w\bar q=2u q_0^2$. The original stationary equation there reduces to $H^2=4u q_0^3/3$.

Put $\phi=A^{-1}\mathbf 1$, $\Phi(x)=\int_x^1\phi(t)\,dt$, so $X(p;x_0,x_1)=\Phi(0)$. The continuum equation reads

$$
\left[p^2-2\tau-2u q(x)^2+
  2w\left(xq(x)+\int_x^1 q(t)\,dt\right)\right]\phi(x)
+2w\left[\int_0^x q(t)\phi(t)\,dt+q(x)\Phi(x)\right]=1 .
$$

By the saddle identity the first square bracket is $p^2$ throughout. For $p>0$ the solution is constant on both plateaux. On the sloped interval,

$$
p^2\phi'(x)+\frac{w^2}{u}\Phi(x)=0,\qquad
\phi''(x)=\frac{\phi(x)}{\hat p^2},\qquad \hat p=\frac{\sqrt u}{w}p .
$$

Writing $\lambda=(1-x_1)/\hat p$, the upper boundary $\Phi(x_1)=(1-x_1)\phi(x_1)$ gives

$$
\phi(x)=\phi(x_1)\left[\cosh\frac{x_1-x}{\hat p}
                   +\lambda\sinh\frac{x_1-x}{\hat p}\right]
\quad (x_0\le x\le x_1).
$$

At the lower boundary,

$$
p^2\phi(0)+\frac{w^2}{u}x_0\Phi(0)=1.
$$

With $\Delta=(x_1-x_0)/\hat p$ set
$B=x_0(1+\lambda\tanh\Delta)+\hat p(\tanh\Delta+\lambda)$.
Integrating $\phi$ gives $\Phi(0)=\phi(x_1)\cosh(\Delta) B$. Substitution gives the closed form for $p>0$ in this model,

$$
X(p;x_0,x_1)=\frac{u}{w^2}
\frac{B}{\hat p^2(1+\lambda\tanh\Delta)+x_0 B}.
$$

#### Limiting case 1. Zero field at $p>0$

With $x_0=0$ this reproduces [DGMMZ Eq. (28)](https://arxiv.org/pdf/cond-mat/0408088),

$$
X(p;0,x_1)=\frac{\hat p}{p^2}
\frac{\tanh(x_1/\hat p)+(1-x_1)/\hat p}
     {1+[(1-x_1)/\hat p]\tanh(x_1/\hat p)}
\ \sim\ \frac{\sqrt u}{w p}
\qquad(\hat p\ll x_1).
$$

To see the real-space power, introduce the ultraviolet regulator $e^{-bp}$ with $b>0$. Represent $e^{-bp}/p$ by the Gaussian integral $\pi^{-1/2}\int_0^\infty t^{-1/2}e^{-tp^2-b^2/(4t)}\,dt$. Performing the Fourier integral gives

$$
\int_{\mathbb R^d}\frac{d^dp}{(2\pi)^d}\,
 e^{i\mathbf p\cdot r}\frac{e^{-bp}}{p}
=\frac{\Gamma((d-1)/2)}{2\pi^{(d+1)/2}}
 \bigl(b^2+|r|^2\bigr)^{-(d-1)/2}.
$$

Thus the singularity gives a positive tail proportional to $|r|^{-(d-1)}$, leading to the window result of §1.2. The asymptote requires a window large compared with $\sqrt u/(w x_1)$ in these units.

#### Limiting case 2. Small field and small momentum

For $x_0,\hat p\ll x_1$ the hyperbolic tangent tends to one and the tree kernel becomes

$$
X(p;x_0)\simeq \frac{u}{w^2}
\frac{\hat p+x_0}{\hat p^2+\hat p x_0+x_0^2}.
$$

**At nonzero momentum** with $x_0\ll\hat p$, this is $(\sqrt u/w)/p$. In particular $X(2\pi/L;x_0)$ can grow linearly with $L$. This mode has zero weight in the periodic sum of §1.2.

For a **side-$L$ window in an infinite system**, take $h\to0^+$ under the integral of §1.2 at fixed $L$. For sufficiently small $x_0,\hat p$ one has $\tanh\Delta\ge1/2$, so $(\tanh\Delta+\lambda)/(1+\lambda\tanh\Delta)\le2$. In the closed form this bounds $X$ by a constant times $1/p$, locally integrable for $d>1$. Thus the zero-field kernel of limiting case 1 enters the window sum. Growing the window then gives $|\chi_3^{\rm win}|\sim L$.

**At zero momentum** and $x_0>0$, the lower-plateau equation gives, without a small-$\hat p$ approximation,

$$
X(0;x_0)=\frac{u}{w^2 x_0}
=\frac{1}{2w q_0}=\frac{d\bar q}{d(H^2)}
\propto h^{-2/3}.
$$

Here $\bar q=q_1(1-x_1/2)+w x_0^2/(4u)$ and $H^2=w^3x_0^3/(6u^2)$, so $x_0\propto h^{2/3}$ at fixed temperature. The projection is well defined even without an inverse for the entire Hessian at $p=0$. Differentiating the saddle with respect to $H^2$ gives a solution of the integral equation,

$$
\phi(x)=\partial_{H^2}q(x)
       =\frac{u}{w^2x_0^2}\,\mathbf 1_{x < x_0}
\quad (0 < x_0 < x_1).
$$

Since $q(x)$ joins continuously at $x_0$, there is no boundary delta term. Every solution has the same integral $\Phi(0)$ by the lower-plateau equation. At $p=x_0=0$ the continuum response is singular.

**Application to a periodic box.** To estimate $\widetilde G_L(0)$ by $X(0;x_0)$ we assume that finite-size rounding is small compared with the field effect. Aspelmeier, Billoire, Marinari and Moore (ABMM, [Eqs. (4)–(6)](https://arxiv.org/pdf/0711.3445)) estimate a replicon self-energy of order $N^{-1/3}$ and a hierarchy depth of order $N^{1/6}$ at fixed reduced temperature in the Sherrington–Kirkpatrick (SK) model. Taking a corresponding rounding scale $x_{\rm fs}\sim N^{-1/6}=L^{-d/6}$ for the present longitudinal response is **heuristic**. Under this assumption,

$$
x_{\rm fs}\ll x_0\ll \hat p_{\min}
\quad\Longleftrightarrow\quad
L^{-d/4}\ll h\ll L^{-3/2},
\qquad \hat p_{\min}=\frac{\sqrt u}{w}\frac{2\pi}{L}.
$$

This interval exists because $d/4>3/2$. The lower inequality puts the field above the assumed rounding scale. For example, if rounding enters as a self-energy $\Sigma$ of order $N^{-1/3}$ added to $p^2$, the external momentum stays zero. Substituting $\hat p^2=u\Sigma/w^2$ in the small-field, small-momentum formula above gives a factor $(1+s)/(1+s+s^2)$ relative to $X(0;x_0)$, with $s=\sqrt{u\Sigma}/(w x_0)\ll1$. This factor tends to one. The upper inequality compares the field scale with the first nonzero momentum.

Throughout the interval the periodic prediction is

$$
|\chi_3^{\rm per}|\sim h^{-2/3},
\qquad \frac{h^{-2/3}}{L}=(hL^{3/2})^{-2/3}\gg1,\qquad
\frac{h^{-2/3}}{L^{d/6}}=(hL^{d/4})^{-2/3}\ll1 .
$$

For example, $h\propto L^{-a}$ with $3/2 < a < d/4$ gives $|\chi_3^{\rm per}|\sim L^{2a/3}$. Only at the upper edge $h\sim L^{-3/2}$ does the response become of order $L$. For $h\gg L^{-3/2}$ still in the small-field regime, $h^{-2/3}\ll L$. The projection is $p=0$ in all three cases. Near or below $L^{-d/4}$ the use of the unrounded field law is uncontrolled.

**Check using the magnetization.** Restore the regular term $-nH^2/2$ in the dimensionless potential of §2.1. At a stationary point the derivative with respect to $H$ acts only on explicit source terms. With $\sum_{a < b}q_{ab}/n\to -\bar q/2$, the negative derivative per replica gives $m=H(1-\bar q(H))$ to the order kept, up to regular terms of order $H^3$. The nonanalytic term is $-H[\bar q(H)-\bar q(0)]\propto -H^{7/3}$. The susceptibility is a derivative at fixed $L$, evaluated afterwards at $h=h(L)$. In the field-controlled approximation its singular part is

$$
\chi_{3,\rm sing}=\frac{d^3}{dh^3}\big[-H(\bar q(H)-\bar q(0))\big]
 =-\frac{14}{9}\beta^3\frac{d\bar q}{d(H^2)}
 \propto -h^{-2/3}.
$$

This checks the power and sign at positive field. The coefficient differs from $-6\beta^3$ for the paired part in §1.1. The equation of state, like the field-dependent kernel, is used here only when the field controls the zero mode.

#### Limiting case 3. Replica-symmetric limit

When $x_0=x_1$, $X(p;x_1,x_1)=[p^2+(w^2/u)x_1]^{-1}=[p^2+2wq_1]^{-1}$.

### 2.3 Numerical verification and convergence

All values below come from [verify_pc006101.py](verify_pc006101.py) and [verification_data.json](verification_data.json). In the truncated model $w=u=1$, $x_1=0.4$, $q_1=0.2$ and $\tau=0.16$.

**Periodic sum and field paths.** The new checks are under `periodic_projection` in [verification_data.json](verification_data.json). On a $5^7$ test torus we set the zero Fourier coefficient to $50$, the $14$ first-shell coefficients to a common amplitude and the rest to zero. After an inverse discrete Fourier transform, changing the amplitude from $1$ to $100$ leaves the full separation sum equal to $50$ in both cases (absolute error below $3\times10^{-14}$). For a $3^7$ subwindow of this same test torus the zero-mode weight is $(3/5)^7=0.0279936$. Its normalized sum changes from $1.513684$ to $12.800066$, using either real-space pair counts or the Fourier weights of §1.2. This tests the spatial projection alone.

For $d=10$ compare $H=L^{-2}$, strictly between $L^{-5/2}$ and $L^{-3/2}$ asymptotically, with $H=L^{-3/2}$. At $u=w=1$ the formula gives $X(0)=6^{-1/3}H^{-2/3}$. The table evaluates the continuum formula on these two paths.

| $L$ | $X(0)/L$, $H=L^{-2}$ | $X(2\pi/L)/L$, $H=L^{-2}$ | $X(0)/L$, $H=L^{-3/2}$ |
|---:|---:|---:|---:|
| 64 | 2.201285 | 0.158449 | 0.550321 |
| 512 | 4.402570 | 0.158954 | 0.550321 |
| 4096 | 8.805139 | 0.159104 | 0.550321 |

On the interior path an eightfold increase in $L$ multiplies $X(0)$ by $16$ (power $4/3$). The nonzero-mode column tends to $1/(2\pi)$. The last column checks the upper edge.

Independent solves of the reduced system $A(0)\phi=\mathbf 1$ at $R=100$ agree with the six $X(0)$ values to within $4.9\times10^{-8}$ relative error. The lower plateau occupies a full grid cell, and the first column of $A(0)$ equals $(w^2/u)x_0^2\mathbf 1$ in exact arithmetic for this midpoint grid. The residuals here reflect floating-point cancellation for small $x_0^2$.

For the nonzero mode we also solve the continuum integral equation directly by midpoint quadrature on the sloped interval, treating each plateau as one cell. After the saddle cancellation the integral kernel is $(w^2/u)\min(z(x),z(t))$, where $z(x)=2u q(x)/w$. For increasing nodes $z_i$ starting at $i=1$, set $z_0=0$ and $D_{ij}=\mathbf 1_{j\le i}$. The matrix with entries $\min(z_i,z_j)$ factors as $D\,\mathrm{diag}(z_i-z_{i-1})D^T$. Since $D^{-1}$ takes first differences, multiplying by the inverse kernel gives a tridiagonal system. Over the six field and size pairs, the largest relative error in $X(2\pi/L)$ falls from $3.05\times10^{-5}$ with $4L$ cells on the slope to $1.91\times10^{-6}$ with $16L$ cells. These are quadrature errors in the Parisi coordinate. The nonzero mode remains absent from the periodic sum.

The symbolic check in `field_identities()` substitutes the two plateaux and the sloped segment into the saddle equation. It also evaluates the stationary potential per replica, using $\operatorname{Tr}Q^3/n\to-\int_0^1 q(x)(Q^2)(x)\,dx$, then differentiates with respect to $H$. This gives $(d^3m/dH^3)/X(0)=-14/9$ for the terms retained.

**Window check.** In $d=7$ the continuum test kernel $e^{-b p}/p$, $b=0.2$, has transform $1/[\pi^4(b^2+|r|^2)^3]$. We sampled this at lattice displacements in the exact window sum of §1.2, dropping only the $L$-independent term at $r=0$. The identity $z^{-3}=\frac12\int_0^\infty t^2e^{-zt}\,dt$ reduces the calculation to

$$
\mathcal S_{\rm win}^{\rm off}
=\frac{1}{2\pi^4}\int_0^\infty t^2e^{-b^2 t}
\left[\left(1+2\sum_{k=1}^{L-1}(1-k/L)e^{-t k^2}\right)^7-1\right]dt .
$$

At $L=3$ the integral and a direct sum over all displacements give $0.21606998$. At $L=64,256,1024,4096$, $\mathcal S_{\rm win}^{\rm off}/L$ is $0.121758$, $0.125186$, $0.126107$, $0.126343$. The continuum coefficient from §1.2 is $0.126422$. These checks of the spatial weights are in `d7_window_and_hankel.lattice_offsite`. They use a specified long-distance kernel.

**Matrix and cumulant checks.** At positive integer $n$, comparing the full and reduced inversions yielded absolute differences below $2\times10^{-16}$ for block sizes $(6,2,1)$, $(12,3,1)$ and $(8,4,2,1)$. The symbolic replica-symmetric check and these three tests are in `exact_finite_n_replica`. For the two-spin cumulant check in `chalupa_check`, the absolute residuals of the paired identities and the gauge-averaged $\kappa_{1112}$ were below $2\times10^{-16}$.

**Zero-field convergence.** Discretized $n=0$ matrix and the continuum expression of DGMMZ at $x_0=0$, $R=600$. The sloped region uses midpoint values of $q$.

| $p$ | $X_{\rm grid}$ | $X_{\rm DGMMZ}$ | $\sqrt{u}/(wp)$ | Rel. err. vs DGMMZ | $p X_{\rm grid}$ |
|---:|---:|---:|---:|---:|---:|
| 0.50 | 2.074789 | 2.074790 | 2.0 | $9.10\times 10^{-8}$ | 1.037395 |
| 0.20 | 5.092421 | 5.092425 | 5.0 | $7.02\times 10^{-7}$ | 1.018484 |
| 0.10 | 10.004766 | 10.004793 | 10.0 | $2.78\times 10^{-6}$ | 1.000477 |
| 0.05 | 19.999782 | 20.000004 | 20.0 | $1.11\times 10^{-5}$ | 0.999989 |
| 0.02 | 49.996528 | 50.000000 | 50.0 | $6.94\times 10^{-5}$ | 0.999931 |
| 0.01 | 99.972234 | 100.000000 | 100.0 | $2.78\times 10^{-4}$ | 0.999722 |

**Grid refinement.** Relative error at $p=0.01$, $x_0=0$, as the number of steps grows. Doubling $R$ reduces the error by about four.

| $R$ | 100 | 200 | 400 | 800 | 1200 |
|---:|---:|---:|---:|---:|---:|
| Rel. err. vs DGMMZ | $9.852\times 10^{-3}$ | $2.491\times 10^{-3}$ | $6.244\times 10^{-4}$ | $1.562\times 10^{-4}$ | $6.944\times 10^{-5}$ |

**Field-dependent matrix check.** For $x_0=0.02,0.05$ we use $R=300$ and include both plateaux. For $x_0=x_1=0.4$ the matrix is scalar. The maximum relative difference from the closed form over all 15 points is about $4.80\times10^{-5}$. The following slice at $x_0=0.02$ distinguishes the continuum value from the small-momentum approximation with $\tanh\Delta=1$.

| $\hat p/x_0$ | Matrix | Closed form | Small-momentum approximation |
|---:|---:|---:|---:|
| 0 | 50.0000 | 50.0000 | 50.0000 |
| 0.5 | 42.8551 | 42.8571 | 42.8571 |
| 1 | 33.3319 | 33.3333 | 33.3333 |
| 2 | 21.4281 | 21.4286 | 21.4286 |
| 4 | 11.9055 | 11.9056 | 11.9048 |

As a separate zero-mode check, infer $H^2$ from the discretized saddle at the lower plateau and use central differences in $x_0$ with step $10^{-5}$ for $d\bar q/d(H^2)$. At $x_0=0.02,0.04,0.08$ the ratios $X(0)/(d\bar q/d(H^2))$ are $1.00000008$, $1.00000002$, $1.00000001$.

### 2.4 Checks with additional Landau terms

The following tests of the **nonzero-momentum**, zero-field response use modified saddle and Hessian equations. They give evidence about the range sampled, without determining the finite-volume zero mode.

**Sixth-order term.** Adding $(v/15)\sum_{a < b}q_{ab}^6$ to $-\mathcal F$ gives $wx=2u q+4v q^3$ on the sloped interval. For $v=4$, $w=u=1$, $x_1=0.4$ and $R=400$, the saddle has $q_1=0.16443$, $\tau=0.13447$. The computed $pX$ is $1.11325,1.01435,1.00124,0.99932$ at $p=0.3,0.1,0.03,0.01$.

**SK quartic terms.** The code uses the quartic potential

$$
\mathcal F_4=\beta^8\left[\frac{1}{6}\sum_{a\ne b}Q_{ab}^4
+\frac14\sum_{a,b,c\ {\rm distinct}} Q_{ab}^2 Q_{ac}^2
-\frac18\operatorname{Tr} Q^4\right].
$$

At $\beta=1.05$, fitting $q(x)=x(c_0+c_1x+c_2x^2)$ up to $x_1$ on a grid with $R=100$ gives $x_1=0.14019$ and $(c_0,c_1,c_2)=(0.38023,-0.00098,-0.27401)$. The maximum saddle residual with unrounded parameters is $7.33\times10^{-11}$. At $p=0.05,0.025,0.01,0.005$ one finds $pX=1.1622,1.1163,1.0941,1.0826$. At $p=0.005$ with the profile fixed, $R=50,100,200$ give $1.0687,1.0826,1.0862$. Both tests are consistent with a $1/p$ regime.

## 3. Comparison of observables and geometries

Here $X$ is the longitudinal fluctuation kernel of §2.2. Each spatial sum is normalized per spin.

| Observable or protocol | What enters the sum | Leading behavior | Scope |
|---|---|---|---|
| **Side-$L$ window in an infinite system**, $q\ge0$, $h\to0^+$ after the thermodynamic limit | Continuum window weight, $X(p;0)\sim(\sqrt u/w)/p$ | $\lvert\chi_3^{\rm win}\rvert\sim L$, $\chi_3^{\rm win}<0$ | Tree level |
| **Whole periodic box**, $q\ge0$, $L^{-d/4}\ll h\ll L^{-3/2}$ | Exactly $p=0$, $X(0;x_0)=u/(w^2 x_0)$ | $\lvert\chi_3^{\rm per}\rvert\sim h^{-2/3}\gg L$, of order $L$ only at $h\sim L^{-3/2}$ | Field-controlled tree estimate with heuristic lower scale |
| Selected periodic box with field below the assumed rounding scale | $p=0$, with a possible finite-size scale $L^{-d/6}$ | $L^{d/6}$ if the SK cutoff prescription applies | Heuristic only |
| Fixed finite periodic box at zero field without selection | Spin-flip symmetric, $m_i=0$, $G=C_4$ | $q^{(2)}L^d$ in the sum if the overlap second moment tends to $q^{(2)}>0$ | Outside the selected sector |
| Square within a Gibbs state $C_4=\overline{C_{ij}^2}$ in a window | Parisi second moment $q^{(2)}$ at long distances | $q^{(2)}L^d$ in the sum | Omits the local-mean terms |
| Metastate-averaged-state correlation $C_{\rm MAS}$ in a window | Different metastate groups, $p^{-4}$ | $L^4$ in its own sum | Read's tree-level RSB estimate |

**Unselected limit.** With no symmetry-breaking boundary condition, taking $h\to0$ at fixed finite $L$ leaves $m_i=0$. In that case
$\mathcal S_{\rm per}=N\overline{\langle q_{12}^2\rangle}$, as follows by expanding $q_{12}=N^{-1}\sum_i S_i^{(1)}S_i^{(2)}$ for two independent replicas in that state. This limit falls outside the premise that the sector has been selected.

**Zero-mode illustration.** To see where the separate $L^{d/6}$ conjecture enters, emulate the proposed self-energy by replacing $p^2$ in the response by $N^{-1/3}$ at external momentum zero, and set an effective lower breakpoint $0.4N^{-1/6}$. For the same $u=w=1$, $x_1=0.4$ as in §2.3, the formula of §2.2 gives $X/N^{1/6}=0.9438,0.9187,0.9022,0.8979$ for $N=10^3,10^4,10^5,10^6$. This illustrates the imposed cutoffs. It does not test their validity for a short-range spin glass. A self-energy in a propagator leaves the external momentum at zero.

### Dependence on state selection and replica weights

**State orientation.** Orienting states after sampling according to the sign of their total magnetization $M_\gamma$ can change the overlap moments. For centered Gaussian magnetizations with correlation $q_{23}/q_{\rm EA}$, the conditional mean of $\operatorname{sgn}(M_2)\operatorname{sgn}(M_3)$ is $(2/\pi)\arcsin(q_{23}/q_{\rm EA})$. In the three-replica example in `contrasts.sheppard_M_pos` ($R=80$, $q(x)=\min(x,0.4)$), the mean of $q_{12}q_{13}$ decreases from $0.109866$ to $0.096662$. Determining the plateau of the full combination would also require the four-replica term, which this check omits. We assign no power of $L$ to this procedure.

**Fixed block.** Restricting the indices to the same innermost replica block also changes the result. For the marginal one-step example in `contrasts.single_valley_1RSB`, with $q_0=0$, the combination of entries with coefficients $1,-4,3$ is

$$
G_\parallel=\frac{p^2-wq_1 x_1}{p^2(p^2+2wq_1-wq_1 x_1)}.
$$

It gives $p^2G_\parallel\to -x_1/(2-x_1)$, whereas the normalized block row sum is $[p^2+2wq_1(1-x_1)]^{-1}$. A separate discretization of the full RSB integral equation of [De Dominicis, Kondor and Temesvári (DKT), Eq. (89)](https://arxiv.org/pdf/cond-mat/9705215) at $x_1=0.4$ gives $p^2G_\parallel=-0.24778$ at $p=0.01$ with $300$ grid cells. These fixed-block quantities have different replica weights from the projection in §2.1.

## 4. Why the two estimates differ and what is open

[Moore, §III, item 3](https://arxiv.org/pdf/2103.02973) poses the comparison between a coarsening estimate $L^{d-\alpha}$ with $\alpha=d-4$ and the tree-level $1/p$ singularity. Three distinctions matter.

**1. Order of averages.** Let $\Gamma$ be a Gibbs state drawn from a metastate $\kappa_J$ for fixed bonds $J$. The two relevant averages are

$$
C_{\rm MAS}(r)=\mathbb E_J\left[
\left(\int\kappa_J(d\Gamma)\,\langle S_i S_j\rangle_\Gamma\right)^2
\right],
\qquad
G(r)=\mathbb E_J\left[\int\kappa_J(d\Gamma)\,G_B^{(\Gamma)}(i,j)\right].
$$

In $C_{\rm MAS}$ the square uses independent draws from the metastate. [Read](https://arxiv.org/pdf/1407.4136) obtains $\zeta=4$ in high-dimensional RSB theory for this observable at zero field. The zero-overlap propagator between different replica groups behaves as $p^{-4}$, giving $r^{-(d-4)}$ and hence $L^4$ in a window. In $G$ the products use a common $\Gamma$ before any average over $\Gamma$. The numerical evaluation of the different-group kernel ([DKT, Eq. (110)](https://arxiv.org/pdf/cond-mat/9705215) at $x=0$) in `contrasts.MAS_G11_00` gives ratios to $\pi u/(4w^2\hat p^4)$ of $0.986104,0.999835,0.999998$ for $p=0.1,0.03,0.01$.

**2. Local means.** Even the square within one Gibbs state, $C_4$, leaves out the two other terms of $G$. For an unselected spin-flip symmetric state the terms containing $m_i$ vanish. In the selected sector those terms are essential. In particular the plateau $q^{(2)}=\int_0^1q(x)^2dx$ of the square cancels in the projection of §2.1. The resulting $1/p$ kernel is special to this combination. [DGMMZ, Eq. (34)](https://arxiv.org/pdf/cond-mat/0408088) discuss stronger singularities for other combinations. See also the discussion of disconnected correlations by [Jensen, Read and Young, §II.H](https://arxiv.org/pdf/2106.13191).

**3. Dynamics and field dependence.** In the coarsening ansatz of the [Janus Collaboration, Eqs. (2)–(4) and (10)](https://arxiv.org/pdf/1704.07777), $m_{\rm sc}=\xi^{y_h-d}\mathcal F_{\rm sc}(h\xi^{y_h})$ gives a cubic response of order $\xi^{4y_h-d}=\xi^{d-\alpha}$ for $2y_h=d-\alpha/2$. Replacing the growing length $\xi$ with an equilibrium box side and assigning Read's exponent to this response both require extra hypotheses. At the saddle of §2.2 the equilibrium magnetization instead contains a regular linear term and a singular correction $-c h^{7/3}$ for $h>0$. Matching $x_0(h)$ to $\hat p_{\min}$ locates the upper edge of the interval. It does not determine the periodic response throughout the interval.

**Limits of the perturbative argument.** In the large-interaction-range calculation of [DKT, §11, Eqs. (152)–(153)](https://arxiv.org/pdf/cond-mat/9705215), a one-loop shift of $u$ for $6 < d<8$ is proportional to $t^{(d-8)/2}$, where $t>0$ measures the distance below the transition. At fixed $t$ this particular shift is finite. Replacing $u$ by that constant in the tree kernel leaves its $1/p$ power unchanged. This observation does not control other infrared corrections in the nearest-neighbour system. Relevant issues include the [Ward–Takahashi identities](https://arxiv.org/pdf/cond-mat/9802166) and [infrared divergences in the ordered phase](https://arxiv.org/pdf/cond-mat/9812034).

**Open questions.** The true finite-size rounding of the selected $p=0$ response, including coupling to nonzero modes and the role of boundary conditions, remains undetermined. The calculations also give no all-orders control of infrared effects in the ordered phase, especially for $6 < d\le8$, and take the existence of RSB in finite dimension as an assumption. Thus the window and finite-field results leave the general finite-box question open.

## Reproducing the numbers

Run in this directory with Python 3, NumPy, SciPy and SymPy.

```sh
python3 verify_pc006101.py
```

This regenerates [verification_data.json](verification_data.json). For the periodic Fourier test, symbolic derivatives and field-path table alone, use `python3 verify_pc006101.py --projection-only`. This shorter command writes to standard output and leaves the data file intact.

## References

- M. A. Moore, *Phys. Rev. E* **103**, 062111 (2021), [`arXiv:2103.02973`](https://arxiv.org/abs/2103.02973).
- S. Jensen, N. Read, and A. P. Young, *Phys. Rev. E* **104**, 034105 (2021), [`arXiv:2106.13191`](https://arxiv.org/abs/2106.13191).
- C. De Dominicis, I. Giardina, E. Marinari, O. C. Martin, and F. Zuliani, *Phys. Rev. B* **72**, 014443 (2005), [`cond-mat/0408088`](https://arxiv.org/abs/cond-mat/0408088).
- C. De Dominicis, I. Kondor, and T. Temesvári, *Beyond the Sherrington–Kirkpatrick Model* (1997), [`cond-mat/9705215`](https://arxiv.org/abs/cond-mat/9705215).
- C. De Dominicis, T. Temesvári, and I. Kondor, *J. Phys. IV* **8**, Pr6-13 (1998), [`cond-mat/9802166`](https://arxiv.org/abs/cond-mat/9802166).
- T. Temesvári, C. De Dominicis, and I. Kondor, [`cond-mat/9812034`](https://arxiv.org/abs/cond-mat/9812034).
- T. Aspelmeier, A. Billoire, E. Marinari, and M. A. Moore, *J. Phys. A* **41**, 324008 (2008), [`arXiv:0711.3445`](https://arxiv.org/abs/0711.3445).
- N. Read, *Phys. Rev. E* **90**, 032142 (2014), [`arXiv:1407.4136`](https://arxiv.org/abs/1407.4136).
- M. Baity-Jesi et al. (Janus Collaboration), *Phys. Rev. Lett.* **118**, 157202 (2017), [`arXiv:1704.07777`](https://arxiv.org/abs/1704.07777).
