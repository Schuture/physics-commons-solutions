# Exponential dynamics and twist scaling for individually displaced spheres

**Theorem I (proved).** Take the identical dielectric balls in vacuum of [J](pairs.md) or [N](nonperiodic.md), with exactly the same laws, sizes, parameters, and $J,d,U$ as in [O](collars.md). One can remove the logarithm from (O1). In physical coordinates with the notation there,
$$
 \mathbb E\sum_{y\in\mathbb Z^3}
        \exp\big(2^{-25}d|x-y|_\infty\big) Z_{xy}^2
                   \le \exp(-U^{1/4}).                            \tag{I1}
$$
In particular in this dynamical test the length in wavelengths is also $O(\delta^{-200m})$ for fixed $m$ at sufficiently small contrast. The statement concerns the unnormalized spectral transfer. The two-sided count bounds (O2) continue to hold. Section 7 gives an explicit size test with twisted boundary conditions, including a lower count. As usual the latter tori are in **reference** coordinates. No surface matching assumption is made on a physical sample in (I1).

The issue here is the correlation between two small resolvents and a large one in (O8). We do not change the fractional power with scale. We replace the displacements in the two small boxes, using new randomness in bins that become exponentially **finer** as one moves inward. This requires three estimates.

* The joint energy of a mode with a slowly varying weight is controlled by individual displacement responses with the **same weight**, including at almost every degeneracy.
* A linear estimate using absolute first derivatives is needed in place of (J10) with squared derivatives. We bound the number of crossings *integrated over the target frequency*, by a finite determinant. The infinite static kernel remains in the complementary block.
* The difference induced by resampling is small in proportion to the bin width **after transport of fields**. A change of a sharp particle indicator need not be small in operator norm.

The [tests](../code/weighted.py) and [log](../data/weighted.log) are numerical. The proof below is independent of them.

## 1. A weighted positional response

Work on **any** test torus in O, Section 1, of radius $R$. Use its rule that the interior parents must have distance greater than $h/2$ even from the faces of their **own unit cell**. The interior $+$ components are the independent uniform coordinates of J, Section 5, now indexed by $\alpha=(i,k)$, $1\le k\le3$. Condition on all earlier geometry, orientations, visibility decisions, $-$ coordinates and noninterior coordinates. The scalar profile still moves, but the geometric $Q$ is fixed, and is the identity around every moving pair. The torus is untwisted at this step. Throughout, $U\ge2^{10000}$,
$$
 F=16 U^{97/200}\le \sqrt U,\quad U^{-1}\le d\le D<10^{-32},\quad hF\le D^6,\quad
 \kappa\le D^3,\quad h^{-1}\le U^{331}
$$
by (C2), (Q9) and (J2). We use natural logarithms.

Take a positive Lipschitz function $q\le1$ on the torus with
$$
               |\nabla q|\le a_0 q,\qquad a_0=d/16,
$$
and put $q_i=q(c_i)$ at each reference parent. Write $f_j$ for the ordered positive frequencies and $\Psi_j$ for normalized eigenfields. Almost everywhere in the displacement parameters, for all $f_j\in J_{2d}$,
$$
      \sum_{\alpha=(i,k)} q_i^2 |\partial_\alpha f_j|
          \ge 10^{-15}dD^2\,m_j,\qquad
                   m_j=\|q\Psi_j\|_W^2 .                          \tag{I2}
$$
For the estimates of sums of $m_j$ one can take a real magnetic basis at each eigenvalue. The sum over a whole eigenspace is basis independent.

Here are details. As in J take $H,E_0=iE$ real on one such mode at frequency $f_j$. Divide by $\sqrt{m_j}$, so the pair $H'=qH,E'=qE_0$ after this normalization has unit energy norm. Its unweighted joint norm is at most $1.1$. The difference between its two separate weighted energies is at most
$a_0\|H'\|\|E'\|/(\pi f_j)$.
Indeed test one curl equation against the other field with weight $q^2$, integrate by parts and use the second curl equation. The only difference is the derivative of $q^2$. Since $f_j\ge2d$ and the metric bounds are within $.01$ of one, $\|E'\|\ge1/2$.

Let $\Pi$ be the gradient projection as in (J4). Use the following $H^1$ parts
$$
     H_s=H'+\Pi[(Q-I)H'],\qquad
     E_s=E'+\Pi[(\varepsilon Q-I)E'].
$$
They have the curls of $H',E'$ and the divergences of $QH',\varepsilon Q E'$. The latter are $L^2$ functions of norms at most $2a_0$ by the weighted divergence equations before multiplication by $q$. The curls have norms at most $2\pi\cdot 1.2F+2a_0$ by (1). Therefore the full gradients have norms $\le20 F$ by the torus Fourier identity. This step permits the microscopic coefficients and the metric to be discontinuous across the seams. We have
$$
 \|H_s-H'\|\le 2\kappa,\qquad
 \|E_s-E'\|\le 1.2D,\qquad \|E_s\|\ge .41.
$$
Take $p_i,k_i$ to be the averages of $E_s,H_s$ on the same disjoint cubes $B_i$ as in J. Both inequalities of (T8) follow with unchanged constants. For the upper bound use the volume ratio eight times the sum of the two squared norms, which is below 16. For the lower bound use one $B_i$ in each $32h$ tile, with approximation cost at most $32\cdot513\cdot20 hF$ as in T. The strip proof in O, Section 1 works with $E_s$ in place of the transverse projection, with the bound $\sqrt{600 hF}$ in norm since $\|E_s\|\le 1.11$. Thus, with $B,U_b=\Pi B$ as in (J4) for the new $p_i$,
$$
 \|B\|\le1,\quad
 \|E'-E_s+D U_b\|
   \le 2\kappa+D(1.2D+10hF+\sqrt{600hF})\le10D^2.                    \tag{I3}
$$

Use the vector fields $X_i,M_{X_i}$ of Section 3 of J with arbitrary directions of length at most one. In the integration by parts preceding (J5) use $H'$ or $E'$. The term with the divergence now need not vanish. Because the **gradient of the scalar test** is still in the vacuum region with $Q=I$, this term can be computed with the divergence of $QH'$ or $\varepsilon Q E'$. After summation its absolute value is at most $8h a_0$ per field by Cauchy–Schwarz, $\|X_i\|\le h^{5/2}$ and (T8). The curl term costs at most $100hF$ per field by the same estimates. Replacing the continuous multiplier $q^2$ by $q_i^2$ on the supports costs at most $100 a_0 h$ in the **sum** of shape integrals since $|\log q(x)-\log q_i|\le a_0 h$, $\|M_{X_i}\|\le10$ and the weighted joint norm is one. Write $\mathcal R_i$ for the individual integral (J3) on the fields before multiplication by $q$ but after division by $\sqrt{m_j}$. It follows that
$$
 \left|\sum_i q_i^2\mathcal R_i
        -D^2\int U_b^T M_X U_b\right|\le10^6 D^3.                   \tag{I4}
$$
In fact subtract $k_i,p_i$ on the respective supports by the just proved cancellation. The magnetic differences cost $\le 2\kappa+10hF$ in norm and the electric differences are within $e=10D^2+10hF$ of $-D U_b$ by (I3). The total error is bounded by
$10^4hF+10((2\kappa+10hF)^2+e(2D+e))$.

The expression with $U_b$ in (I4) is an **unweighted** static expression on these new averages. Equations (J6)–(J8) through the lower bound $10^{-14}$ for the integral apply verbatim. In particular there is no exponential weight on the periodic image sum. Use the directions from there, restore the normalization and use the derivative formula and scalar compression at multiplicities of J, Section 6. We get the absolute derivative bound (I2) since $f_j\ge2d$. The full-measure set in that argument is defined by the partial derivatives of the ordered levels, independent of $q$.

## 2. Crossing counts integrated in frequency

For one of the remaining coordinates take any subinterval $B_t$ of $[0,1]$ of length at most $.001$, with every other variable held fixed. We claim that for $I\subset J_d$ of positive length $\ell\le1$, and each relevant rank $j$,
$$
 \int_{B_t}1_{\{f_j\in I\}}|\partial_t f_j|\,dt
 \le N\ell\big[\log(3F/d)+N\log(2e/\ell)\big],\qquad
                      N=10^7 F^3 R^3 .                           \tag{I5}
$$
This is a length integral, with no division by $|B_t|$. The use of a small bin will enter explicitly in Section 3.

At the midpoint use the exact one-coordinate transport $x\mapsto x+sX(x)$ from J to cover real displacements $s$ through half the length of $B_t$. In the midpoint weighted space with operator $T_0$, the pencil at positive target frequency $u\in I$ becomes
$$
                      T_0-u I_{\rm op}-u A_s .
$$
Here $A_s=W_0^{-1}(W_s-W_0)$ for the transported metric. It extends holomorphically to a neighborhood of $|s|\le .005$ with $\|A_s\|\le 20|s|$. Indeed use the determinant and two inverses in Section 5 of J, extending the **transpose**, with no complex conjugation in the extension. The norm bounds on the expansions there use absolute values and the Neumann series and hold also on this disk. The operator domain is fixed. The coordinate map is needed only for the real parameters.

Divide by $u$, split off the spectral subspace of $T_0$ on $[u/2,2u]$ and take the Schur complement there. The dimension is at most $N$ by (9) at $2F$, and on its complement the inverse of $T_0/u-I_{\rm op}$ has norm at most two, even on the static part. With $A_s$ included, the complementary block has holomorphic inverse of norm at most three on the disk. The finite Schur matrix has norm $\le 1+.1+3(.1)^2<3$ there. Its determinant $p$ is bounded by $3^N$. For real parameters it vanishes exactly at occurrences of $u$ as an eigenfrequency, by block elimination. At the midpoint
$$
 |p(0)|\ge(\Delta(u)/F)^N,\qquad
 \Delta(u)=\min\big(d,\min_{0<f_l(0)\le2F}|u-f_l(0)|\big),
$$
using $f_l(0)$ for midpoint frequencies here. Ignore a finite set of targets with $\Delta=0$. In the empty-block case take $p=1$.

The number of distinct crossing parameters in $B_t$ is at most $N\log(3F/\Delta(u))$. To check this, for a zero $z$ of modulus $\le.001$ divide out the factor
$.005(s-z)/(.005^2-\bar z s)$, of unit modulus on the outer circle and modulus $\le1/5$ at zero. After any finite set of such divisions the absolute value at zero is bounded by $3^N$, by averaging the power series on the circle. This gives the claimed bound since $\log5>1$.

To convert crossings to variation, clip the continuous Lipschitz function $f_j$ to $I$. The sum of absolute increments on any finite partition of $B_t$ is the integral over $I$ of the number of partition intervals whose endpoint values straddle $u$. Except at the finitely many partition endpoint heights those intervals give distinct solutions. This bounds the variation and hence the integral on the left of (I5), as the derivative vanishes almost everywhere on each endpoint level. Equivalently take uniform partitions, express their variations as integrals of absolute difference quotients and use Fatou at points of differentiability. The bound follows from
$$
 \log(3F/\Delta(u))\le\log(3F/d)+
       \sum_{0<f_l(0)\le2F} \log^+(1/|u-f_l(0)|).
$$
Each extra term has integral at most $\ell\log(2e/\ell)$, by integrating its superlevel lengths $\min(\ell,2e^{-t})$. No lower bound on separation from other levels at a fixed target was used.

## 3. Conditional inverse bound

For $q$ as in Section 1 assume also $\min q\ge e^{-R}$, with $q$ fixed independently of the remaining coordinates. Partition the allowed range of each coordinate at parent $i$ into $\lceil1000/q_i^2\rceil$ bins of equal length $\theta_i$. Further condition on the bin indices of **all** the remaining coordinates. Within these bins the variables are independent uniforms, and
$$
        q_i^2/2000\le\theta_i\le q_i^2/1000 .
$$
Denote this conditional expectation by $\mathbb E_b$. For $I$ as in (I5), (I2) and (I5) give
$$
   \mathbb E_b\sum_{f_j\in I} m_j
          \le U^{1100}R^{12}\ell(1+\log(1/\ell)).                  \tag{I6}
$$
In fact first integrate a single absolute derivative along its bin. The factor $q_i^2/\theta_i$ is at most 2000. There are at most $U^{1000}R^3$ coordinates by (Q9) and J, Section 5, and at most $N$ ranks with $N\le U^4 R^3$. Thus even
$$
 \frac{10^{15}}{dD^2}\cdot2000 U^{1000}R^3\cdot N^2
                  \big(\log(3F/d)+N\log(2e/\ell)\big)
$$
fits in the stated factor. The partial derivative and multiplicity argument is valid on every product of the bins by absolute continuity. Sums involving the eigenvectors here are measurable, for example by using cell tests of the spectral projection and taking a trace. The location-dependent energy $m_j$ always occurs with a sum over a whole cluster.

For $f\in J$ put $G=(D_{\rm op}-fW)^{-1}$ on the full finite torus, with $D_{\rm op}$ the block curl of (1) and $D$ without subscript the material increment. Inverses and operator norms below are in unweighted space. At each fixed $f$ the inverse exists almost surely by (I6) and $m_j\ge e^{-2R}$. We claim the conditional bound
$$
             \mathbb E_b\|qGq\|^{1/2}\le U^{1300} R^{14}.            \tag{I7}
$$
The contribution at distance $>d$ from $f$ costs at most $2/d$ before the half power, since $G=(T-f)^{-1}W^{-1}$. The remaining contribution comes from finitely many modes. Each contributes norm at most $2m_j/|f_j-f|$ by weighted normalization. Group them by
$t_k/2<|f_j-f|\le t_k=d2^{-k}$ for $k\ge0$.
For each group the expected square root of its norm is bounded in two ways. By Cauchy–Schwarz and (I6) on the interval of length $2t_k$, it is at most
$$
 \left((4/t_k)\mathbb E_b \sum_{|f_j-f|\le t_k}m_j\right)^{1/2}
                      \le U^{600}R^6\sqrt{1+k}.
$$
By subadditivity of the square root, $\sqrt{m_j}\le e^R m_j$ and (I6), it is also at most
$$
               e^R U^{1200}R^{12}(1+k)2^{-k/2}.
$$
Use the first bound for $k<8R$, and the second from there, using $e^R2^{-k/2}\le e^{-.2 k}$ in the latter range. This proves (I7). In particular shrinking bins have not introduced an exponential cost. The earlier estimate (J10) with squared velocity alone would lose a power of the bin width at this step.

## 4. Resampling inside the two smaller boxes

For a test of radius $R$ centered at the origin take $|z|_\infty$ in its cyclic coordinates and set
$$
     w_R(z)=\exp[-a_0 (R-|z|_\infty)_+],\qquad
     X_R=\|P_0 G w_R\|.
$$
This $X_R$ is different from the unweighted shell statistic in O. We condition now on the environment and the axis labels as in O, without yet fixing the other geometry and bins. For endpoint cells centered at $x=0,y$ at torus index distance $n$, choose an integer $r$ with $2r+4\le n$. Consider the two disjoint smaller tori of radius $r$ centered at $x,y$, copied as in O. On the **large** torus let $d_i(z)$ denote cyclic maximum distance to $i=x,y$, and set
$$
     q(z)=\max_{i=x,y}\exp[-a_0|d_i(z)-r|].
$$
It meets the hypotheses for (I7) since $a_0\le1/256$ and distances are at most $R+1/2$. In each smaller cube $i$ we have $q\le w_r$ there using that cube's centered weight, and both are at least $1/2$ on its outer unit layer. Indeed the nearest shell there belongs to that very cube by the triangle inequality.

Use the bins of Section 3 based on this $q$ for every interior parent of the large torus. In each small torus resample all interior $+$ coordinates **within their bins**, independently of the originals given the earlier data and bins. Let the small pencil inverses and the corresponding center statistics with $w_r$ be $\widehat G_i,\widehat X_i$. After removal of the bin conditioning, each has the correct marginal law for that test, because a fresh uniform inside the bin of a uniform coordinate is uniform. The interior rule is exactly the same on passing from the large torus to the small one since it uses individual unit cells. Leave every other ball or ball fragment fixed.

We verify the deterministic inequality
$$
       \|P_x G P_y\|\le U^2\widehat X_x\widehat X_y\|q G q\|.         \tag{I8}
$$
On a smaller cube use the map $\phi$ from original to resampled geometry obtained by translating each moving ball and cutting off its translation as in J, Section 3. The translation is by $\tau\ell_{\rm pair}$ times the rotated difference vector of coordinates, with $\ell_{\rm pair}=h/8$ and $\tau=.04$. The difference has length at most $\sqrt3\,\theta_p$ at parent $p$. The derivatives satisfy $\|D\phi-I\|\le 2\sqrt3\,\theta_p$ on each such support. These supports are disjoint, within their own unit cells in $Q=I$. The map is invertible by contraction, equals the identity at cell faces and maps every ball to the prescribed ball. The $-$ ball stays outside the support because the original center separation is at least $.96\ell_{\rm pair}$. Pull the auxiliary weights back by (T6) to $W'_i$ in the original cube. Then
$$
                    \|W'_i(z)-W(z)\|\le q(z)^2 .                    \tag{I9}
$$
Indeed the scalar coefficient is restored exactly. The metric changes by at most $50\theta_p$ by the determinant and inverse estimates of J, Section 5 with step at most $\sqrt3\,\theta_p$. Even multiplying by two for the scalar and using $q_p\le2q(z)$ costs at most $400\theta_p$. This proves (I9), including outside the supports where the change is zero.

Let $\widetilde G_i=(D_{\rm op}-fW'_i)^{-1}$ and let $A$ be the pullback of both covectors by $\phi$, i.e. the transpose derivative times composition with $\phi$. The curl rule in (28) gives
$A^*(D_{\rm op}-fW'_i)A=D_{\rm op}-f\widehat W_i$, hence
$\widetilde G_i=A\widehat G_i A^*$. The identity holds on the curl domains by testing smooth fields and density. We have $\|A\|\le2$ by the bounds on Jacobian and derivative. Also $\|w_r^{-1}A^*w_r\|\le4$ since the weight ratio across the displacement is at most two, and $P_i$ commutes with $A$. Thus
$$
                   \|P_i\widetilde G_i w_r\|\le8\widehat X_i .
$$

Use the cutoff $\chi$ of (15) on each small torus. If $v$ is supported outside that cube, applying its pulled-back pencil to $\chi Gv$ gives
$$
  P_i Gv=P_i\widetilde G_i L_i Gv,\qquad
  L_i=[D_{\rm op},\chi]+f\chi (W-W'_i).
$$
The multiplication $L_i$ is understood with restriction to the cube. Its commutator has norm at most one and is supported on the outer layer. By (I9) and $q\le w_r$,
$\|w_r^{-1} L_i q^{-1}\|\le 4+F$.
Apply the identity at $x$ and then its adjoint at $y$ to sources in the first cube. The cubes are disjoint so the latter use is legitimate, even though $L_x$ can reach the entire first cube. The result is (I8) because $64(4+F)^2\le U^2$. This is the reason for the particular power $q_i^2$ in the bin sizes. It supplies one factor for the small inverse and one for the conditional estimate on the large inverse.

## 5. An induction on all large radii

Set
$$
         R_*=\lceil10^{12}(\log U)/d\rceil,\qquad
         Z(R)=\sup\mathbb E X_R^{1/2}
$$
with the supremum over all tests of O, Section 1, all $f\in J$ and the environmental conditioning there. We prove
$$
                Z(R)\le e^{-dR/2048},\qquad R\ge R_* .              \tag{I10}
$$
All estimates are for fixed $f$ until Section 6. As in O, $R_*\le U$. In a radius-$R$ test, (O3) and $\|W^{-1}\|\le 2$ give for **any** event $E$
$$
 \mathbb E[1_E\|G\|^{1/2}]
       \le 2(2U^{4000}R^{12}\Pr(E))^{1/2}                         \tag{I11}
$$
by integrating the minimum of the two tail bounds. For $R_*\le R<4R_*$, (O4) applies. On its exclusion event conjugate by $w_R^{-1}$. This adds a term of norm $\le a_0/\pi$ in the energy metric as in (13). On the center $w_R\le e^{-a_0(R-1)}$, so $X_R\le(2/d)e^{-a_0(R-1)}$. On failure use (I11) with probability $\le\exp(-U^{2/5})$. These give $Z(R)\le e^{-dR/1024}$ on this base range.

For $j\ge2$ take $2^j R_*\le R<2^{j+1}R_*$. Use rates
$$
 m_1=d/1024,\qquad
 m_j=m_{j-1}\big(1-(j+1)^{-2}\big)
                          -\frac{10^4(\log U+j)}{2^j R_*}.
$$
They decrease and are $\ge d/2048$ since $\prod_{j=2}^{\infty}(1-(j+1)^{-2})=2/3$ and the summed subtractions are at most $10^{-7}d$. We show $Z(R)\le e^{-m_j R}$ assuming all preceding ranges.

Sum the half powers of the contributions to $P_0G w_R$ from the cells $y$, using
$$
      \sup_{P_y} w_R^{1/2}\le
                      e^{a_0/4}e^{-d(R-n)/32},\qquad n=|y|_\infty .
$$
For $n<.9R$ use (I11) with probability one. This gives the exponential factor $e^{-dR/320}$ per cell in addition to the prefactor $4U^{2000}R^6$. Otherwise put
$$
      g=\lceil n/(j+1)^2\rceil,\qquad r=\lfloor(n-g)/2\rfloor .
$$
Then $.39R\le r\le R/2$ and $r\ge R_*$. In fact $r<2^j R_*$, so this radius is in a preceding range.

Use the independent local determinations of O, Section 3 with separation allowance $g$, $T'=g/h$. The proof there applies since $r\le g(j+1)^2$, $(j+1)^2\le T'$, and
$$
         T'\ \ge\ .9 U^{324}2^j R_* /(j+1)^2 .
$$
In particular $(T')^{5/4}\ge100 R$ by the geometric comparison after (O9). The preimages are separated as there by the noncontracting injections and the near-identity derivative of $\Phi_0$. Joint failure probability is at most $\exp(-(T')^{5/4}/2)$. The tests of success use only raw parent proposals, before any continuous displacements. Add independent uniforms for resampling to these raw inputs. On success in a given smaller box the original bin indices needed there, and all resampled coordinates, are determined locally. This uses $q$ fixed by the endpoint cells and radii. In particular it does not use random data from the other small box.

On joint success take (I8) to the half power and condition on all the data in Section 3, and also on the new copies. The expectation of the large-inverse factor is bounded by (I7), since the original interior $+$ coordinates are still independent uniforms in the designated bins. Remove this conditioning. Each success-restricted $\widehat X_i^{1/2}$, taken as zero on failure of its own box, is determined by its local raw inputs. Thus the expectation of their product is at most $Z(r)^2$ by independence and the correct unconditional marginals after the fixed environmental conditioning. On failure use (I11) directly for the original inverse. The far-cell bound including the weight is consequently at most
$$
  e^{a_0/4} e^{-d(R-n)/32}
   \left(U^{1301}R^{14}e^{-2m_{j-1}r}
               + 4 U^{2000}R^6 e^{-25R}\right) .
$$
The exponents combine since $2r\ge n(1-(j+1)^{-2})-2$ and $m_{j-1}< d/320$. Summing over at most $(3R)^3$ cells gives
$$
 Z(R)\le U^{3100}R^{21}
               \exp[-m_{j-1}R(1-(j+1)^{-2})].
$$
The prefactor has logarithm below $10^4(\log U+j)$ by $R<2^{j+1}U$, which proves the induction. This use of all radii is important because of the contribution of cells at intermediate distances to the weighted statistic.

## 6. Uniformity in frequency and the physical dynamics

For any two ordinary radius-$R$ tests with center separation at least $3R$, $R\ge R_*$, put
$$
     t=dR/2^{16},\qquad \tau=e^{-t}.
$$
Call a box regular at a frequency if the weighted-space resolvent in (13) exists and has center to outermost layer norm at most $\tau$. We have
$$
 \Pr\{\exists f\in J\text{ irregular in both boxes}\}\le e^{-t/2}. \tag{I12}
$$
This also holds for disjoint tests with that separation inside a larger test torus of Section 1, using its cyclic center distances. Indeed the lifted interior parent lists in the two boxes are disjoint. When using (O3) near the levels of the other test one can fix the geometric data and all but the selected box's interior $+$ coordinates, as in O. This assertion concerns the **original** law, without conditioning on bins.

To verify (I12), a simultaneous distance less than $\tau$ to both spectra costs at most $10^6 F^3 R^3\cdot 4U^{4000}R^{12}\tau$ by (9) and the interval estimate behind (O3), since $3\tau<d$. Otherwise one irregularity occurs with distance $\ge\tau$, hence is detected at threshold $\tau/2$ on a mesh of pitch $\tau^3/4$ as in O, Section 5. On the outermost layer $w_R\ge1/2$. The statistic of (13) is at most $8X_R$ by conversion from the unweighted inverse. With at most $2+4U e^{3t}$ mesh points, (I10) and Markov cost at most
$$
          8(2+4Ue^{3t})e^{t/2}e^{-32t}
$$
for the two boxes. These bounds sum to at most the right side of (I12). Here and below $t>10^6(\log U+\log R)$ follows from $dR_*\ge10^{12}\log U$, $R_*\le U$ and the monotonicity of $(\log R)/R$.

Section 5 of [L](localization.md), especially (19), now gives an expectation of the squared supremum in reference coordinates at these centers at most
$$
              e^{-t/2}+4 C_F^2(3R)^3e^{-2t}\le e^{-t/4}
$$
by $C_F\le U^4$. In physical coordinates let $s=|x-y|_\infty\ge20 R_*$. Take $R=\lfloor s/10\rfloor\ge s/11$ and cover the two cubes as in O, Section 5 by reference cells of pairwise separation at least $.4s$. Even with the factor $125^4$, the resulting bound is $\mathbb E Z_{xy}^2\le e^{-ds/2^{23}}$. At all distances (O2) gives the bound $e^{-U^{1/3}}$. Taking geometric means at large distances and using $20dR_*\le U^{1/3}/2$ at smaller distances gives
$$
         \mathbb E Z_{xy}^2\le e^{-U^{1/3}/2}e^{-ds/2^{24}} .
$$
The remaining sum of $e^{-ds/2^{25}}$ is at most $U^{10}$ by counting cubic shells or using $|x-y|_\infty\ge |x-y|_1/3$ and three geometric series. This proves (I1).

## 7. A phase test on finite tori

Use the restriction to a centered **reference** cube of odd integer side $P\ge100 R_*$, with phases in cycles as in [the twist lemma](twist.md). With probability at least $1-\exp(-dP/2^{23})$, simultaneously on all straight phase segments in the unit cube, every ordered level has absolute speed at most
$$
                      \Delta_P'=\exp(-dP/2^{21})                   \tag{I13}
$$
while in $J$. This includes the one-sided absolute difference quotient bound at crossings. In particular every positive level starting in $I\subset J^\circ$ with $\operatorname{dist}(I,J^c)>\Delta_P'$ moves by at most $\Delta_P'$. When there is at least one such level, the statistic in (20) is bounded by $10^6 F^3 P^3\Delta_P'/|I|$.

Take $R=\lfloor P/32\rfloor\ge P/33$ and use (I12) over at most $P^6$ pairs of tests on the torus. The resulting failure probability is at most $P^6e^{-t/2}\le\exp(-dP/2^{23})$. A twist can be gauged out locally on each test. For any normalized eigenfield in $J$ the cell of maximum norm has norm at least $P^{-3/2}>\tau$ so is irregular by (15). Thus every cell at distance at least $3R$ has norm at most $\tau$. Use the phase cut opposite the maximum cell in each direction and the continuation argument of (20). The speed is at most $6P^2e^{-2t}\le\Delta_P'$, proving (I13).

**Proved, simultaneous occupation test.** Let the interval $I$ be open with radius $\Delta$ inside $J^\circ$, put
$$
 L=\lceil10^4/\Delta\rceil,\quad
 p=\exp[-U^{998}\Delta^{-3}(1+\log(1/\Delta))],
 \qquad K=\lfloor P/(2(L+2))\rfloor^3 .
$$
In addition, if $P\ge 8L$, except with probability at most $e^{-pK/10}$ there are at least $pK/2$ levels in $I$ **at every twist**. One can union bound the two failures. The sizes needed for this last estimate to be informative are immense.

To see this, fix $\Phi_0$ and the labels and place the $K$ trial cubes from O, Section 6 with spacing $L+2$ in the physical cube of side $P/2$ centered at the inverse image of the reference center under $\Phi_0$. All their images under $\Phi$ are in the reference cube by the uniform distortion bounds and $|\Phi-\Phi_0|\le12hU^{-400}$. The first-layer events in the enlarged trial cubes are independent. Given all geometry and grouping, the extra visibilities at the prescribed parents can be coupled to dominate independent keep flags of probability $1/4$. Indeed expose the bits of each group in sequence. All but the last have probability $1/2$ and the last has conditional probability at least $1/4$ by (T1). Use independent uniforms for this coupling, also at ungrouped parents, and independent orientations and jitters as in J. The required number of prescribed parents is identical per trial, using translated arrays. The events using the dominated flags, the stage-zero prescription and these extra marks are independent across trials. The lower bound in O, Section 6 uses only the $4^{-1}$ cost per visible parent, so their probabilities are at least $p$. If $S$ counts successes then
$\mathbb E e^{-S}\le e^{-(1-e^{-1})pK}$, proving the stated failure bound by Markov. On each success the compact trial in that proof transports to reference space with its residual estimate intact. A local scalar gauge gives the same trial bound for any twist. The supports, including those of the residuals, are disjoint for distinct successes. Thus spectral projection to $I$ is injective on the span, by the spectral theorem. This proves the occupation test.
