# Separated perturbations. Exponential dynamical localization and a lower density of states

**Proved.** This second criterion uses averaging of fractional powers of Green matrix elements. Unlike (6) of [Theorem L](localization.md), it permits an order-one probability of a gap mode at a site, even with the **uniform** mark law. It also improves the sufficient density for the example used in the simulation. All inverses in finite boxes below are for the full Maxwell pencil. In particular the electric blocks include longitudinal fields.

The method is related to the continuum fractional moment method for Schrödinger operators. See Aizenman, Elgart, Naboko, Schenker and Stolz, [§3, (3.3), and §4, Theorems 1–2](https://arxiv.org/pdf/math-ph/0309018). We prove the required averaging, passage between sites and localization implications directly. An important simplification is positive separation of distinct random supports. No uniform rank bound on the perturbation of a single site is used.

## 1. Statement and constants

Use (1)–(3) of Theorem L with $Q=I$. $J=[a,b]$ is in a complete gap of the comparison medium, with clearance $4d$ and $F\ge1$. Tile by cubes of **odd integer** side $A$, centered at $Ai$, $i\in\mathbb Z^3$. The random dielectric is
$$
 \varepsilon=\sigma+\sum_i e_i t_i v_i,\qquad
 e_i\sim{\rm Bernoulli}(p),\quad t_i\sim{\rm Unif}[0,1].             \tag{F1}
$$
All these variables are independent. Each $0\le v_i\le V$, $0<V\le16$, is supported in the concentric cube of side $w<A$. Assume $1\le\varepsilon\le16$ throughout and identical translated site profiles. We will use the following constants.
$$
 s=3/4,\quad C_s=4/(1-s)=16,\quad
 \gamma=4\pi d,\quad \alpha=s\gamma/4,\quad
 q=(A-w)/4,\quad k=6,
$$
$$
 H_*=16F+\frac{4k}{\pi q},\qquad
 D_*=6k\frac{s}{s-3/k}(1+2AH_*)^3,\qquad
 B_*=\frac{FV}{2d},\qquad
 x=\exp(-3s\gamma A/4).
$$
The sufficient test is
$$
 \Lambda=p C_s D_* B_*^s
  \exp\{-s\gamma(A-w-q-A/4)\}
 \left(\frac{24(1+x)}{(1-x)^3}+\frac{2}{1-x}\right)
 \le\tfrac12 .                                                    \tag{F2}
$$

**Theorem S.** Under these hypotheses there is almost surely pure point spectrum on $J^\circ$ in the sense of spectral subspaces. Every eigenfield there decays with amplitude tail length at most $6/\alpha$ in maximum distance, measured in original conventional cells. A safe Euclidean bound is $6\sqrt3/\alpha$. In (7) one can replace the weight by $\exp(\alpha |x-y|_\infty/24)$. These conclusions also hold in the reflected negative interval.

**Theorem D.** There is a specific choice with $p=1$ satisfying (F2) at every positive allowed contrast $\delta$. Here $D_0$ is the largest dyadic power $\le\min(1,\delta)$. Use any certified unit-period background $1\le\sigma\le1+D_0/4$ with (3), for instance the terminating construction below. Put
$$
 n_*=\lceil\log_2(F/d)\rceil,\quad A=2\lceil8 n_*/d\rceil+1,\quad w=A/2,\quad V=D_0,
$$
$$
 v_i(r)=\tfrac43(1+D_0/2-\sigma(r))\,\chi((r-Ai)/A).               \tag{F3}
$$
Here $\chi$ is one on the centered cube of side $1/4$, zero outside the centered cube of side $1/2$, between zero and one elsewhere. One explicit continuous choice uses $h=\min(1,\max(0,2-8|r|_\infty))$ and $\chi(r)=h^3(10-15h+6h^2)$. Permittivity stays in $[1,1+D_0]$. At a point in the inner cube the standard deviation is between $D_0/(3\sqrt{12})$ and $2D_0/(3\sqrt{12})$. For every open interval $I\subset J^\circ$ the mean spectral count per unit volume obeys
$$
 \mathcal N(I):= A^{-3}\,\mathbb E\,\operatorname{tr}
  \mathbf 1_{\rm cell}\,1_I(T)\,\mathbf 1_{\rm cell}
 \ \ge\ \frac{|I|}{2 F V A^3}.                                      \tag{F4}
$$
The indicators of the cell refer here to a cube of side $A$. The same bound holds for the expected count divided by volume on every torus of an integer number of these cubes per side. Almost surely every frequency in $J^\circ$ is in the spectrum. Thus even a thin interior subinterval receives states. This is a lower bound on the density-of-states **measure**, allowing additional components.

The remaining sections give the proof. For numerical stress tests see [fractional.py](../code/fractional.py) and [its output](../data/fractional.log).

## 2. Finite-torus reduction and single-variable averaging

Take any torus of side $P=AN$, with ordinary periodic boundary conditions. Fix $f\in J$. Use ordinary, unweighted $L^2$ for all pencil matrices,
$$
 G_0=(D-fW_*)^{-1},\qquad G_{\mathcal A}=(D-f W_{\mathcal A})^{-1},
$$
where $\mathcal A$ denotes an arbitrary set of active sites. On the rest the dielectric is the background. In a finite test all these inverses exist almost surely at this fixed $f$. Indeed (9)–(11) hold conditionally on the choice of active sites, with $V$ in (10) there replaced by the sum of the **active** profiles. The reference argument still applies since the change is bounded by this sum. There are at most $P^3$ variables, and the count bound uses side $P$. In particular the probability of a spectral distance below $u<d$ about $f$ is $\le C_0 P^6 u$, where $C_0$ depends only on the fixed data. Empty sets of sites are covered by (3). This reasoning works for even $P$ also, by counting the corresponding Fourier labels. Consequently
$$
 \mathbb E\|G_{\mathcal A}\|^s \le C_1 P^6                             \tag{F5}
$$
uniformly, by integration of the tail and $W_{\mathcal A}\ge I$. Constants denoted $C_j$ below can depend on the fixed data but never on $P$, positions or $f\in J$.

Let $U_i(H,E)=\sqrt{v_i}E$ restricted to the site cube of side $w$, and $U$ be the column of those maps on $\mathcal A$. With $\eta_i=1/t_i$ (ignore probability-zero endpoints), put
$$
 K_{ij}=fU_i G_0 U_j^*,\qquad
 Z_{\mathcal A}=(\operatorname{diag}\eta_i-K_{\mathcal A})^{-1},
 \qquad
 G_{\mathcal A}=G_0+fG_0U^* Z_{\mathcal A} U G_0 .                   \tag{F6}
$$
All are bounded at regular parameters. These identities and equivalence of invertibility follow by eliminating one row or the other in the block system with diagonal $D-fW_*$ and $\operatorname{diag}\eta$ and off-diagonals $\sqrt f\,U^*,\sqrt f\,U$. Only the first diagonal has a domain condition and its inverse maps into that domain. For $i\in\mathcal A$ and $B=\mathcal A\setminus\{i\}$ the row formula is
$$
 L_i=K_{ii}+K_{iB}Z_B K_{Bi},\quad Z_{ii}=(\eta_i-L_i)^{-1},
 \qquad Z_{ij}=Z_{ii}\sum_{\ell\in B} K_{i\ell}(Z_B)_{\ell j}\quad(j\ne i).    \tag{F7}
$$
In particular $L_i$ is bounded self-adjoint and independent of $\eta_i$. For almost all remaining marks its spectrum has Lebesgue measure zero on $[1,\infty)$. Indeed invertibility there is equivalent, away from null exceptional parameters for the other variables, to invertibility of the full pencil. Use the preceding concentration estimate, Fubini, and the density $\eta^{-2}1_{\eta\ge1}$, positive on the entire half-line. The reasoning allows infinite-dimensional single-site spaces.

For every such $L=L_i$ and any fixed vectors $u,v$ in its space,
$$
 \int_1^\infty |\langle u,(\eta-L)^{-1} v\rangle|^s
           \eta^{-2}\,d\eta \ \le C_s\|u\|^s\|v\|^s.                 \tag{F8}
$$
Here is a proof. First take a finite spectral sum in a diagonal element with distinct poles $\lambda_j$ and positive masses $a_j$. For $t>0$ the length on the whole line where $\sum a_j/(\eta-\lambda_j)>t$ is $\sum a_j/t$. Indeed each interval starts just after a pole and ends at the next solution of equality by strict decrease. These solutions are the eigenvalues of $\operatorname{diag}(\lambda_j)+zz^*/t$ with $z_j=\sqrt{a_j}$ by the rank-one determinant identity, or multiplication through by the denominators. Their shifts sum to the trace difference. The analogous negative tail has the same length. Integrating $\min(1,2\|u\|^2/t)$ against $s t^{s-1}\,dt$ gives $2^s\|u\|^{2s}/(1-s)$ for the diagonal element under our probability density. Approximate a general finite spectral measure of $u$ on the bounded spectrum of $L$ by collapsing small bins to points of the spectrum. Off that spectrum the integrals against the resolvent function converge pointwise. Fatou proves the diagonal result. For unit $u,v$ polarize using the four vectors $u+i^j v$. Use subadditivity of the $s$-power on absolute values and concavity on their squared norms whose average is two. This gives $4/(1-s)$ as claimed. In particular one may condition first and use (F8) even for vectors determined by all the other marks.

## 3. Communication between disjoint sites

We need a summable singular-value estimate on $K_{ij}$ only for $i\ne j$. Let $\rho(i,j)$ denote the periodic maximum-norm distance of the site **indices**. The physical maximum distance of their centers is $A\rho(i,j)$. The following bound holds for singular values $\sigma_\ell$:
$$
 W_{ij}:=\sum_\ell\sigma_\ell(K_{ij})^s
 \ \le D_* B_*^s
  \exp\{-s\gamma(A\rho(i,j)-w-q)\}.                                  \tag{F9}
$$
Set $W_{ii}=0$ in this notation for scalar weights.

First, (3) and exponential conjugation by $e^{\gamma\phi}$ in the weighted norm, with $\phi$ a distance function, give
$$
 \|1_X G_0 1_Y\|\le(2d)^{-1}\exp(-\gamma\,\operatorname{dist}(X,Y)).
$$
Indeed the added first-order operator has norm at most $\gamma/(2\pi)=2d$ and the original spectral clearance is $4d$. Conversion to the unweighted pencil uses factors $W_*^{-1/2}$ of norm at most one. At the receiving end we may bound the **weighted field norm** by the same right side. Enlarge site $i$ by $q$ on all sides. Its distance from site $j$ is at least $A\rho-w-q$. In this enlarged cube the field from $G_0 U_j^*$ is a homogeneous solution.

Here is a local estimate valid with **any** $W=\operatorname{diag}(I,\varepsilon I)$ in the theorem. Suppose $u$ satisfies $(D-fW)u=0$ on an outer cube and $\phi$ is a Lipschitz cutoff to an inner cube at inset $b_0>0$, with $0\le\phi\le1$, one on the inner cube and zero on the outer boundary, $|\nabla\phi|\le1/b_0$. Extend $\phi u$ and $\phi W u$ to a torus the size of the outer cube. Let $L_R u$ be the Fourier coefficients of $\phi u$ with wavevector length at most $R$ in cycles per conventional length, using orthonormal modes on this torus. Then
$$
 \|u\|_{W,{\rm inner}}
 \le4\|L_Ru\|+\frac{16F+4/(\pi b_0)}{R}\|u\|_{W,{\rm outer}}.            \tag{F10}
$$
In fact split $\|\phi u\|_W^2=\langle\phi u,\phi W u\rangle$ into low and high modes. The low contribution is at most $4\|L_Ru\|\|\phi u\|_W$. For the high contribution use the transverse norm of $\phi u$ and longitudinal norm of $\phi W u$ on those modes. They are bounded respectively by
$(4F+1/(2\pi b_0))\|u\|_{W,{\rm outer}}/R$ and
$4\|u\|_{W,{\rm outer}}/(2\pi b_0 R)$,
by the curl and divergence product rules as in (18). Pair with the full norms, bounded by $4\|\phi u\|_W$ and $\|\phi u\|_W$ respectively. Divide out $\|\phi u\|_W$ unless zero. This proves (F10) without differentiating the material. Extension at a cube boundary is justified by shrinking the cutoff or the zero trace product rule.

Use $k$ nested insets of thickness $q/k$ to get from the enlarged receiver to its support cube. At each step impose the vanishing of $L_Ru$ for the corresponding cutoff. These are at most $6k(1+2AR)^3$ linear constraints altogether on the **original input** to $K_{ij}$. On the remaining space the norm of the map is at most
$$
 M_{ij}(H_*/R)^k,\qquad M_{ij}=B_* e^{-\gamma(A\rho-w-q)} .
$$
Without constraints it is at most $M_{ij}$. In particular there are approximants of finite rank converging in norm by projecting the input to the orthogonal complements of those kernels, so the map is compact. At level $y M_{ij}$, $0<y<1$, choose $R=H_* y^{-1/k}$. At most $6k(1+2AH_*)^3 y^{-3/k}$ singular values exceed this level by the dimension bound. Integrating against $s y^{s-1}\,dy$ proves (F9). The price for treating a continuum site is the factor $D_*$.

There are at most $24r^2+2$ sites at index distance $r\ge1$. The shell series $\sum_{r\ge1}(24r^2+2)x^{r-1}$ gives precisely the bracket in (F2). Hence
$$
 p C_s\sup_i\sum_j W_{ij}e^{\alpha A\rho(i,j)}\le\Lambda.             \tag{F11}
$$

## 4. Site paths and the pencil resolvent

For fixed active set $\mathcal A$ let $M_{ij}^{\mathcal A}$ denote the supremum over deterministic unit vectors $u,v$ of $\mathbb E_t|\langle u,(Z_{\mathcal A})_{ij} v\rangle|^s$. The supremum is **outside** the expectation. For diagonal entries (F7)–(F8) give $M_{ii}^{\mathcal A}\le C_s$. For $i\ne j$,
$$
 M_{ij}^{\mathcal A}\le C_s\sum_{\ell\in\mathcal A\setminus\{i\}}
     W_{i\ell} M_{\ell j}^{\mathcal A\setminus\{i\}} .                \tag{F12}
$$
Indeed insert a singular-vector expansion of each deterministic $K_{i\ell}$, apply the $s$-power inequality to each term, then average first in $\eta_i$ using (F8). The factors involving the smaller inverse are independent of $\eta_i$. Finite sums followed by Fatou suffice. This is why (F9) was needed. There is no estimate here of the norm of the inverse of a general random on-site block by scalar spectral averaging.

Removing a vertex each time gives a sum over paths of distinct vertices from $i$ to $j$, weighted by $C_s$ per vertex and $W$ per edge. With $M_{ij}^{\mathcal A}=0$ for missing endpoints the expectation over activation multiplies each such path by $p$ per vertex. Discarding the restriction to distinct vertices **after** this multiplication only increases the sum. From the triangle inequality, (F11) and the geometric series,
$$
 \sup_i\sum_j e^{\alpha A\rho(i,j)}
        \mathbb E_e M_{ij}^{\mathcal A}\le\frac{p C_s}{1-\Lambda}.    \tag{F13}
$$
For an arbitrary fixed subset when $p=1$ the same bound holds using $\Lambda$ at one.

Let $P_i$ now denote restriction to the whole cube of side $A$ at $i$, $B_h(i)$ the union of such cubes through index distance $h$. For deterministic unit vectors $u,v$ supported on $B_1(i),B_1(j)$ respectively,
$$
 \mathbb E|\langle u,G_{\mathcal A}v\rangle|^s
 \le C_2 e^{-\alpha A\rho(i,j)}.                                     \tag{F14}
$$
To verify, the first term in (F6) has even faster decay up to the fixed endpoint enlargement. For the second term use (F13) with endpoint vectors $U_\ell G_0u$ and $U_m G_0v$. Their norms are at most
$\sqrt V(2d)^{-1}\exp[-\gamma(A\rho(i,\ell)-2A)]$
and the corresponding expression for $j,m$. After using the triangle inequality in the exponent, the remaining endpoint factor is summable by $s\gamma>\alpha$, with shell counts as before. This gives (F14) uniformly in the torus.

To upgrade to a block norm, let $L_i'$ extract the low modes in (F10) for outer cube $B_1(i)$, inner cell $P_i$, with a fixed finite cutoff $R$. It is a contraction independent of the realization. For $\rho(i,j)>3$, apply (F10) first on the left to $G=G_{\mathcal A}$ with inputs on $P_j$ and then on the right by self-adjointness to $L_i' G$ (adjoint sources are now supported in $B_1(i)$). In ordinary norms, for $\epsilon=4(16F+4/(\pi A))/R$,
$$
 \|P_i G P_j\|
 \le16\|L_i' G (L_j')^*\|+5\epsilon\|1_{B_1(i)} G 1_{B_1(j)}\| .
$$
The first term is finite rank at both ends, so (F14) bounds its expected $s$-power by $C_3(R)e^{-\alpha A\rho(i,j)}$, by summing over all entries. Put $Y=\max_{ij} e^{\alpha A\rho(i,j)}\mathbb E\|P_iGP_j\|^s$, finite by (F5). After raising to the $s$ power and weighting, the second term costs at most $(5\epsilon)^s 27^2 e^{2\alpha A}Y$. Fix $R$ large enough to make this coefficient below $1/2$. Pairs at distance $\le3$ are covered by (F5), so absorption gives
$$
 \mathbb E\|P_i G P_j\|^s\le C_4 P^6 e^{-\alpha A\rho(i,j)}.           \tag{F15}
$$
This proof only needs a finite constant $C_4$. The rate and threshold (F2) are independent of its size.

## 5. Localization at all frequencies in the interval

Test disjoint radius-$r$ boxes of the side-$A$ cells as in (13), with tori of side $P=A(2r+1)$. Replace the exponential in (13) by $e^{-mAr}$, where $m=\alpha/3$. Put $\beta=\alpha/8$ and $\tau=e^{-\beta Ar}$. For all sufficiently large $r$ the probability of some $f\in J$ with spectral distance below $\tau$ in **both** boxes is at most $C_5 P^9 \tau$. This follows by conditioning on one list of at most $C P^3$ levels, using (11) for each window of length $4\tau$ in the other box. Condition on the activation pattern if necessary. The two boxes have independent site sets.

If a box is irregular at $f$ but has spectral distance at least $\tau$, some point of a deterministic mesh in $J$ of pitch at most $\tau^2 e^{-mAr}/4$ has center-to-shell resolvent norm at least $e^{-mAr}/2$. Indeed the change in the weighted resolvent is bounded by twice the frequency change divided by $\tau^2$. Take equally spaced points including the ends, at most $C_6 e^{(2\beta+m)Ar}$ in number. At a fixed mesh point the resolvent between these sets in the weighted norm is bounded by 16 times the corresponding unweighted pencil norm by sandwiching with $W^{1/2}$. Use (F15) summed over at most $P^3$ shell cells, then Markov's inequality. The union probability is at most
$$
 C_7 P^9 e^{-(\alpha-(1+s)m-2\beta)Ar}
 = C_7 P^9 e^{-\alpha Ar/6}.
$$
Thus the probability of simultaneous irregularity at **any common** $f\in J$ is at most $C_8P^9 e^{-\beta Ar}$, adjusting the constant for bounded $r$.

Now apply the proof of (15)–(19) of Theorem L, specifically the cutoff argument (15) and the local trace and infinite-volume arguments of Section 5. In (15) take the cutoff through the outermost layer of cells of side $A$, with slope at most $1/A\le1$, equal to one on the entire central cell. The local trace bound is at most $A^3 C_F$ per such cell by addition. For centers at index distance $l$ use $r=\lfloor(l-1)/2\rfloor$ for large $l$. The expectation of the squared supremum in (7) is bounded by a polynomial in $l$ times $\exp(-\beta A l/2)$. Indeed the good term uses $e^{-2mAr}$ and the bad term uses the just proved pair estimate. The passage to the infinite operator and the precompactness proof are unchanged. Converting back to unit cubes loses only bounded shifts and multiplicities, giving the stated exponential moment since $\alpha/24<\beta/2$.

For any fixed central index $i$, the failure probabilities over all distant $j$ with this choice of $r$ are summable. Intersect the almost sure events over $i$. For an eigenfunction with positive norm in cell $i$, its box is irregular at its eigenfrequency for every sufficiently large radius by (15). Thus all distant $j$ have cell norms bounded by $e^{-mAr}$ times the total norm, giving precisely rate $\alpha/6$ after a change of prefactor. This completes Theorem S.

## 6. Each large region forces spectral flow

We prove Theorem D. First check the explicit numbers. Write $n=n_*\ge4$. Then $16n\le dA\le17n$ and $AF\le17n\,2^n$. For (F3), $q=A/8$ and $A-w-q-A/4=A/8$. Thus $H_*\le17F$, $D_*\le5\cdot10^6(AF)^3$, $B_*\le8\cdot2^n$. The bracket in (F2) is below 27 since $x<1/1000$. Its exponential prefactor from separation is $e^{-(3\pi/8)dA}\le2^{-25n}$. Consequently
$$
 \Lambda\le 2^{47} n^3 2^{(3+s-25)n}<1/2
$$
using $n\le2^n$. The extremal permittivity is at most $1+2D_0/3$ since adding the full $v_i$ gives a decreasing affine function of $\sigma$ in the flat inner part. All other values are interpolates. This proves the material and localization assertions.

On any one of the tori, put just one site $i$ at $t_i=3/4$ and all others at zero. The dielectric has the constant value $1+D_0/2$ in a cube of side $A/4$. At frequency $f_*=a-2d$ take a transverse plane wave for this constant medium and multiply by the product of three first Dirichlet sines on the cube, zero elsewhere. The $L^2$ gradient-to-function ratio of the cutoff is $4\pi\sqrt3/A$, so after energy normalization the residual for (1) is at most $2\sqrt3/A<d$. There is a positive torus frequency in $(a-3d,a-d)$. At $t_i=0$ the same ordered positive frequency must be above $b+4d$, since frequencies are nonincreasing with $t_i$ and the entire reference interval $J_{4d}$ was empty. Relative form bounds give continuity. Thus for **every fixed** $f\in J$ the one-site $K_{ii}(f)$ has an eigenvalue at least $4/3$ by (F6).

Let $v$ be a unit vector in that eigenspace, chosen for this fixed site, torus and $f$. Allow all the other sites to fluctuate. In (F7) the correction satisfies
$$
 \mathbb E_t|\langle v,K_{iB} Z_B K_{Bi}v\rangle|^s
 \le \frac{C_s}{1-\Lambda}\left(\sum_{j\ne i}W_{ij}\right)^2
 \le \frac{\Lambda^2}{C_s(1-\Lambda)}\le\frac1{32}.
$$
Indeed (F13) gives the stated uniform bound for individual matrix elements of $Z_B$ at $p=1$. Each endpoint vector has norm to the power $s$ at most $W_{ij}$ by (F9). Markov's inequality now implies $\sup\sigma(L_i)>1$ with probability at least $1-3^s/32>1/2$. At that supremum the bounded self-adjoint site operator has spectrum. By the Schur complement equivalences of (F6)–(F7), varying $t_i$ in $(0,1)$ therefore puts $f$ into the spectrum of the torus for those other marks. There the positive spectrum is discrete. Also at fixed $f$, almost surely the other sites alone do not put $f$ in the spectrum by (11). We have proved a probability bound on crossing for each $f$, without requiring a measurable choice of the vector $v$ as $f$ varies. The crossing event is itself measurable using the ordered levels at the two endpoints.

Write $f_j(t)$ for the ordered positive frequencies. At fixed other variables each is Lipschitz and nonincreasing on $[0,1]$. In any bounded frequency interval only finitely many indices can enter, uniformly by (9). For fixed $i$, integration of $-\partial_i f_j$ on the part of the line where $f_j\in I$ gives the length of $I\cap[f_j(1),f_j(0)]$, by absolute continuity and monotonicity. Sum these identities and integrate over the other marks. The crossing estimate gives
$$
 \mathbb E\sum_{j:f_j(t)\in I}(-\partial_i f_j)\ge |I|/2 .
$$
At almost every parameter all these partial derivatives exist. For a cluster their sum over its multiplicity equals the trace of the response form in (10) with the single $v_i$. Indeed along a sequence of increments the perturbed eigenbases for that cluster have a subsequence converging to a full orthonormal basis of the original cluster by the residual argument there. The tested equations give the individual derivative identities in that basis. The sum is independent of the basis, which allows summation over $i$. Since the supports are disjoint,
$$
 \sum_i\sum_{j:f_j\in I}(-\partial_i f_j)
 =\sum_{j:f_j\in I} f_j \int \sum_i v_i |E_j|^2
 \le FV\, \#\{j:f_j\in I\}.
$$
Here the joint eigenfields are energy normalized. This proves the finite-volume lower bound in (F4).

## 7. The infinite-volume lower bound and spectrum

For continuous $g$ with $0\le g\le1$ compactly supported in $J^\circ$, the finite-volume counts with weight $g$ have the corresponding lower bound with $\int g$ in place of $|I|$, by lower step approximations. Translation by the cell spacing $A$ preserves the law on each torus. Thus the expected local trace in one cell, divided by $A^3$, has the same lower bound.

We justify **convergence** of this local trace, since lower semicontinuity alone works in the wrong direction. Couple the tori to the infinite medium by restriction, with both the central cell and its neighbors fixed for all sufficiently large sides. The proof of (18) bounds the local trace of the spectral projection on $J$ on these tori, uniformly. For any eigenfield in that interval apply (F10) with fixed cutoff about the central cell and inset $A$. We give a common finite-dimensional approximation on this larger cube.

In the larger periodic cube use the Fourier projection $\Pi_L$ onto longitudinal modes at nonzero momentum, with zero action on constants, and $\Pi_T=I-\Pi_L$. Define, on the pair of vector triples, the bounded map
$$
 \mathcal B z=\Pi_T z+\Pi_L W z .
$$
It has bounded inverse. Given the transverse projection, solve the remaining equation on the longitudinal space by inverting $\Pi_L W \Pi_L\ge I$ there. Its inverse has norm at most one, so $\|\mathcal B^{-1}\|\le18$. In this paragraph all local unweighted operators refer to the **same** fixed material on the larger cube. For $z=\phi u$ and a normalized torus eigenfield $u$ at frequency in $J$, both high-frequency tails of $\mathcal B z$ are bounded by the product-rule estimates preceding (F10). Consequently in the central cell the distance in weighted norm from $u$ to the finite-dimensional space obtained by restricting $\mathcal B^{-1}$ of the Fourier modes of length $\le R$ is at most
$$
 C_9 R^{-1}\|u\|_{W,{\rm larger\ cube}} .
$$
The sum of squared errors over the eigenbasis on $J$ tends uniformly to zero by (18) on the larger cube. The finite-dimensional space is fixed for the coupled realization. Trace against its projection converges by strong convergence of continuous functional calculus as in Section 5 of Theorem L. For the infinite operator the complementary trace has the same upper bound by testing finite orthonormal families and taking a supremum. This proves local trace convergence. The deterministic trace bound allows averaging. Approximation from below on open intervals now proves (F4).

Finally the i.i.d. array is ergodic under translations by $A\mathbb Z^3$. An invariant event can be approximated in probability by events on finite sets of coordinates, independent of their far translates. Invariance then makes its probability equal to its square. The event of nonzero spectral projection in an open interval is translation invariant, measurable by the functional calculus argument in Theorem L and has positive probability by (F4). Intersect the resulting probability-one events over rational subintervals. This proves the claimed spectral occupation. The bound does not depend on finding an increasingly rare arrangement as the test interval shrinks.
