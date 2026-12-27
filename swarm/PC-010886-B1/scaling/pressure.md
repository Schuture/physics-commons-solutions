# Removing the box and taking the field to zero

**Proved.** We obtain a joint scaling limit for the magnetization and local spin moments including the ordered side at zero field. This argument uses the estimates proved above, in particular [J8](grid.md) and [L1](gains.md). At positive field it uses a surface-order bound on the logarithm of a normalized partition function. It does not require exponential mixing on the ordered side.

For comparison, see [D. Goel, Theorem 1.1 on the ordered phase with field](https://github.com/david44hello/paper_3d-ising-below-critical-field-particles/blob/v1/paper/3d_ising_below_critical_field_particles_v1.tex) and [Theorems 1.1–1.2 on the ordered phase at zero field](https://github.com/david44hello/paper_3d-ising-ordered-phase-mass-gap/blob/v3/paper/3d_ising_ordered_phase_mass_gap_v3.tex). These preprints claim further properties including a mass gap in the respective limits. See also [Goel's disordered result, Theorem 1.1](https://hexagonmath.org/pdf/2612.07009v1).

## M1. A surface cost

Write $\beta=\beta_c+s/v_R,\ h=x/W_R$ with $|s|\le S$, $0\le x\le X$, for fixed finite $S,X$. In this proof $R\to\infty$ through integers. Take an integer $L\ge2$, $B=[-LR,LR)^3$ on the lattice, and let $P$ be the immediately surrounding layer (all exterior sites at max distance one). Use three laws.
* The localized law has the change of coupling just in the closed cube of radius $(L+2)R$ and field $h$ on $B$.
* The second law has homogeneous couplings, field $h$ on $B$ only and plus limit in infinite volume.
* The third has the same homogeneous couplings, field $h$ everywhere and plus limit.

Pinning $P$ to plus gives one and the same law on $B$ in all three cases. Write $m_i^P$ for that pinned mean and $m_i^{(j)}$ for the prior means in the three laws. All three are stochastically dominated on $B$ by the pinned one, by conditioning on $P$. Also $m_i^{(2)}\le m_i^{(3)}$. We claim that
\[
  \frac{x}{W_R} \sum_{i\in B}(m_i^P-m_i^{(j)})\le C_{S,X} L^2
                       \qquad (j=1,2,3).                      \tag{M1}
\]

First consider laws 1 and 2 at zero $x$. For a subset $A\subset B$ let $\Psi(A)=\log\mathbb E\exp(h\sum_{i\in A}\sigma_i)$, and $\Psi^P(A)$ the analogue after pinning. All fields in the base law are nonnegative, first using large finite boxes, free for the first law and plus for the second. The difference is nonnegative and its derivative in $h$ is nonnegative and nonincreasing by (I2), as pinning amounts to increasing fields to infinity. Consequently it suffices to bound $\Psi^P(B)-\Psi(B)$, which dominates the left side of (M1).

Take first $A$ to be the sites of $B$ at distance at least $R$ from $P$. Divide $P$ into $O_S(L^2)$ patches $P_j$ of small fixed diameter in units of $R$. Then
\[
   0\le\Psi^P(A)-\Psi(A)
       \le\sum_j [\Psi^{P_j}(A)-\Psi(A)]
       =\sum_j\log\frac{\mathbb P_{h1_A}(P_j+)}
                            {\mathbb P_0(P_j+)}.              \tag{M2}
\]
For the upper bound differentiate in the field on $A$ and add the pins one patch at a time. The increase in any mean when adding one pinning field is the integral of a nonnegative covariance. It decreases if any other fields have already been increased, by (I2). The last identity follows by conditioning.

For each patch, a cube of radius $j_0\asymp_S R$ around one of its sites has no applied field, admits (A7) and contains the patch well inside a concentric shell of radius $a$ with $Ba\le j_0$ in the notation of (A7), taking the patches small enough. Under any exterior, the probability of $P_j+$ is at most a constant times its free-cube probability. Indeed first bound by the probability of $P_j+$ **or** $P_j-$, apply the inner orbit comparison of R1, and use reversal in the free cube. For the denominator its probability is at least the free-cube probability of $P_j+$ by expansion of the indicator in nonnegative spin monomials and Griffiths. This proves a constant bound per patch, uniformly in $L$.

To add the rest of the field it suffices to pay $\Psi^P(B)-\Psi^P(A)$. At distance $d\le R$ from $P$ the pinned mean under the entire field is at most $C_{S,X}\sqrt{g_d}$. For large $d$ take a smaller surrounding plus cube of radius a fixed small fraction of $d$ and use (A2) and the field estimate in I1. The field contribution is at most $C h U_d\le C_X\sqrt{g_d}$. For bounded $d$ use the trivial bound. At most $C L^2 R^2$ sites have a given distance. Since $\sum_{d\le R}\sqrt{g_d}\le C R\sqrt{g_R}$ by (A1), the additional cost is at most $C_{S,X} L^2$. This proves (M1), passing to infinite volume at fixed $R,L$.

Two consequences are useful. The first is
\[
 \left|M_R(s,x) -\frac{1}{(2L)^3}\partial_x
        \log\mu_{R,s,D}
          \left(\exp\left(\frac{x}{W_R}\sum_{i\in B}\sigma_i\right)\right)
 \right|\le\frac{C_{S,X}}{Lx},                               \tag{M3}
\]
where $D$ is the cube of radius $L+2$ in scaled coordinates and $M_R=m(\beta,h)/\sqrt{g_R}$. Indeed the derivative divided by $(2L)^3$ is the normalized average magnetization in the first law. Compare both to the pinned one.

The second is a bound on the tail of the homogeneous truncated pair at positive field,
\[
  \sum_{\|z\|_\infty\ge2LR} K_{\beta,h}(z)
               \le C_{S,X}\, U_R/(L x^2) .                   \tag{M4}
\]
Increasing just the outside field from zero to $h$ gives $m_i^{(3)}-m_i^{(2)}\ge h\sum_{j\notin B}K_{\beta,h}(i-j)$ by (I2), first for finite sums by exhaustion. For every $i\in B$ this includes the stated tail. Sum in $i$ and apply (M1), using $W_R^2=R^3 U_R$.

## M2. Joint limit for magnetization

By (J8) the derivative in (M3) converges for each fixed $L$ uniformly on compact real parameters. The denominator is at least one by symmetry, and the numerator is obtained by the entire spin series. First take $R\to\infty$, then $L\to\infty$ in (M3). Thus $M_R\to M$ locally uniformly for $s\in\mathbb R,\ x>0$ with $M$ continuous there. Use (V5) and (V1) with $R'=\lfloor\lambda R\rfloor$ to obtain
\[
 M(\lambda^Y s,\lambda^{3-\Delta} x)=\lambda^\Delta M(s,x).
                                                            \tag{M5}
\]
Indeed the lattice parameters in the $R'$ units for the same $\beta,h$ are $s v_{R'}/v_R,\ x W_{R'}/W_R$ and the normalizations differ by $\sqrt{g_R/g_{R'}}$.

By (I1) the $M_R$ are bounded on every fixed rectangle including $x=0$. Alternatively use a smaller plus cube on the $R$ scale as in M1. The limit $M(s,0+)$ exists by monotonicity. By (M5), for $s>0$ it equals $M(1,0+)s^{\Delta/Y}$, with $M(1,0+)>0$ by the spontaneous lower bound in (X3). Indeed a first dyadic crossing at $T=1/v_R$ is comparable to $R$ by (A1). At $s=0$, (M5) gives $M(0,x)=M(0,1)x^{\Delta/(3-\Delta)}$. For $s\le0$ use monotonicity to get zero as the limit at zero field. Write $M(s,0)$ for these right limits. They are continuous in $s$ and $M$ is jointly continuous by monotonicity in both arguments, using fixed upper and lower $s$ brackets at $x=0$.

By (L1), for every $S>0$ the functions $M_R(s,0)^2$ converge in $L^1([0,S])$ to $M(s,0)^2$. Indeed approximate both by their positive-field functions, use (L1) and bounded convergence as $x\downarrow0$. Since they are increasing in $s$ and the limit is continuous, averaging on short intervals to the left and right gives convergence at every $s>0$, choosing $S>s$. At $s\le0$ the lattice values are zero. Hence
\[
       M_R(s,x)\longrightarrow M(s,x)
       \quad\text{locally uniformly for }s\in\mathbb R,\ x\ge0. \tag{M6}
\]
For uniformity use brackets on a finite rectangular grid, monotonicity and continuity. In particular
\[
  R^3\big(P(\beta_c+s/v_R,x/W_R)-P(\beta_c+s/v_R,0)\big)
                 \longrightarrow \mathcal P(s,x)
                       =\int_0^x M(s,y)\,dy .                 \tag{M7}
\]
The identity before the limit follows by integrating the plus-box pressure derivative as in (L3). Free and plus pressures agree since the boundary changes the log partition function by surface order.


## M3. Further field derivatives

For $x>0$ all $\partial_x^j M_R$ converge locally uniformly to the derivatives of $M$ in this variable, which is real analytic there. Here are details of the elementary Lee–Yang argument. In a finite graph put $z_i=e^{-2h_i}$ as variables for down spins. The polynomial of the model is nonvanishing for all $|z_i|<1$. Indeed start with separate incidence variables and take the product of edge polynomials $1+a(z+w)+zw$ with $a=e^{-2K}\in[0,1]$ at coupling $K$ (isolated sites use $1+z$). They do not vanish since $|1+az|\ge |a+z|$ on the disk. To identify two incidences at a site, replace $A+Bz+Cw+Dzw$ by $A+Dv$. With other variables fixed in their disks, the diagonal polynomial has no roots in the open disk, hence $|D|\le |A|$ by the product of its roots, also when $D=0$. This preserves nonvanishing and keeps exactly the terms where the two incidences agree. Contract all incidences successively.

For a finite plus box, include the boundary fields by fixed factors $\le1$ multiplying the common $z=e^{-2h}$. If the resulting polynomial has roots $z_j$, the derivative of the log partition function per site in $h$ is the average of $(1+z/z_j)/(1-z/z_j)$, with positive real part for $\operatorname{Re} h>0$. The same is true with free boundary. For positive real $h$ the plus-box averages converge to $m$ by the local exhaustion argument of L1. Convergence extends to compact subsets of the right half-plane by boundedness there at fixed distance from the imaginary axis and uniqueness of analytic limits. The rescaled functions $M_R$ also have positive real part there. They are uniformly bounded at $x=1$ for $s$ bounded. This bounds them on compact subsets of the half-plane by the Schwarz lemma, applying the disk transformations based at $1,M_R(s,1)$. Thus (M6) implies convergence of the analytic functions and derivatives locally uniformly, also for converging sequences of real $s$.

Moreover $\partial_h m=\sum_z K_{\beta,h}(z)$ at positive $h$. To verify this without interchanging a volume limit with an uncontrolled sum, note that the truncated covariances in a finite plus box are bounded above by the infinite plus covariances there. Pin a layer in a larger plus box and use (I2). The infinite row is summable by I1, and is dominated for $h$ in a compact positive interval by the row at the left endpoint. For each fixed separation the volume-averaged truncated pair tends to its infinite value, so dominated convergence of the finite pressure second derivatives, which converge analytically as just proved, gives the identity. Consequently
\[
              \chi_{\rm tr}(\beta,h)/U_R \to \partial_x M(s,x)>0
                    \qquad (x>0) .                            \tag{M8}
\]
Positivity uses I1 with the two first-crossing scales each at least a fixed fraction of $R$ for bounded $s,x$.

For $s$ in a compact subset of $(-\infty,0)$, convergence in (M7) extends with all field derivatives to a disk about zero by [Z4](../edge.md). Indeed its coefficient bound gives a common disk and uniform bounds since the first dyadic thermal radius is comparable with $R$. The nonzero leading orders in (Z2) give nonzero limits at every fixed even order. At the second derivative, the identity with $\chi(\beta)$ follows at $h=0$ by free exhaustion and summability there.

## M4. Local smears of the full field

For the homogeneous plus law at $\beta,h$ as in M1, any fixed finite list $X_R(f_j)$ on compactly supported continuous tests converges jointly in law and in all moments, locally uniformly in the two real parameters $s,x$ with $x\ge0$. The limits are continuous in those parameters. Here and below this means convergence along every sequence of parameters tending to such a pair, with weak convergence for the laws.

First fix $x>0$. Compare to the localized law in M1 with the test centre shifted to a uniformly chosen site $z\in[-LR/2,LR/2)^3$. Take $L$ sufficiently large compared with the test supports. Each law can be monotonically coupled to the same pinned law on $B$ by the boundary comparison. A triangle inequality and (M1) bound the difference of expectations of any bounded Lipschitz test of the list by $C_f/(xL)$ times the Lipschitz constant. Indeed for a single smear, sum the mean differences times $|f((i-z)/R)|/W_R$ over $i$, then average over $z$. For each $i$ at most $C_f R^3$ shifts contribute with bounded weight, out of $(LR)^3$. The homogeneous law is translation invariant. For fixed $L$ the shifted localized expectation has a limit by (J8), dividing by the spin transform with the field on $B$ and using boundedness of exponential moments for the tilted law at fixed $L$. This works also for shifts with $z/R$ converging, by uniform continuity of the tests and the moment bounds, so the average over shifts converges. Let $L$ tend to infinity.

To include $x=0$ use the monotone coupling between the homogeneous states at field $x/W_R$ and zero. For one smear the bound on the mean absolute discrepancy is
$C_f(M_R(s,x)-M_R(s,0))$, uniformly small in the double limit by (M6). Tightness and convergence of moments follow from uniform exponential integrability on each compact parameter range. Indeed absolute spin-product moments **as expectations of monomials** are nonnegative by Griffiths in the plus state. Thus for the exponential moment bound it suffices to take nonnegative test majorants, bounding both signs of a linear combination term by term. For a nonnegative test, integrate the mean bound $C\sqrt{g_R}$ at fields increased by a bounded multiple of $1/W_R$ throughout its support, by comparison with a homogeneous field and M1. This gives a bounded log transform. The same argument at any fixed multiple gives uniform integrability. Bounded Riemann-integrable tests, including box indicators, follow by approximation using the covariance row bound on fixed windows and the bound on the means. In detail, by (I2) the truncated pairs in a fixed scaled window are bounded by their zero-field values. Disjoint conditioning at a small multiple of the separation capped at a small multiple of $R$ bounds the latter by $C g_{\min(l,R)}$ as in J6. This controls the second-moment error by a constant times the discrete mean square of the test difference.

**Computer-assisted (certified) on finite cases, with numerical log and complex checks.** [pressure.py](../tests/pressure.py) and [output](../tests/pressure.txt) check the pin cost in multiplicative form, diminishing increments and outside covariance estimate on a path and ladder. They also test the integrated inequalities with real logarithms and the disk argument using numerical roots.

