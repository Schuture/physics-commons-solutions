# Explicit bounds on the response to a full twist

**Proved**, with **computer-assisted (certified)** inputs and arithmetic for the tables. We give an explicit version of the mean estimate (D8), a bound over a whole cycle instead of an infinitesimal velocity, and a finite-volume test that rules out an empty window even with high probability. No truncation of Maxwell's equations is used here. The scales in the tables are large. Compare with the separate **numerical** lattice calculations on smaller tori.

## 1. Winding around the torus

Use [Theorem S](fractional.md), in particular (F1)–(F2), and the notation of [the density and velocity proof](spectral-average.md). Thus $s=3/4$, $\gamma=4\pi d$, $\alpha=s\gamma/4$, $P=AN\ge3$, and $\nu$ and $\overline g$ are defined in (D7). Assume $p>0$. Define
$$
 \begin{gathered}
  n_1=2(1+8PF)^3,\qquad n_2=2(1+14PF)^3,\quad
  H_1=1+n_2+\frac{2\Lambda}{p C_s(1-\Lambda)},\\
  \beta=\frac{\alpha}{2(1+s)}=\frac{3\gamma}{56},\qquad
  y=e^{-(\gamma-\beta) A},\quad
  S(y)=\frac{52 y(1+4y+y^2)}{(1-y)^4},\\
  G(P)=p N^6 n_1 A_{\max} F B_* e^{\gamma w} H_1 S(y)\, e^{-\beta P}.
 \end{gathered}                                                       \tag{W1}
$$
Here $A_{\max}$ is the bound after (D10). For every fixed twist, $\overline g(P,I)\le G(P)$ for every open $I\subset J^\circ$, and $Z_P(f)/(2\pi\sqrt3)\le G(P)$ for the tagged convention (D12) at every $f\in J^\circ$.

Fix a site $i$ as tag, taken as origin. Make the localized source gauge by working with actual twisted fields on the torus in a fundamental region centered as nearly as possible on this tag. Use centered representatives $j$ of the indices, $-N/2\le j_l<N/2$ for each coordinate. The matrix $K$ of (F6) in this representation is the sum of translated infinite-volume blocks. In block $(j,m)$ a translation $u\in\mathbb Z^3$ has phase $\exp(2\pi i u\cdot\theta)$ and norm bound
$$
                B_*\,e^{-\gamma(A|m+Nu-j|_\infty-w)}.                 \tag{W2}
$$
Indeed, periodize the clean response to a source with the indicated phases. The exponential resolvent bound before (F10) gives absolute convergence on every bounded set, also after twist differentiation, and the distributional equation and the gap guarantee equality. Changes of local gauge conjugate $K$ by pointwise unitary factors commuting with $\operatorname{diag}\eta$, so the extra commutator terms in (D10) vanish on the kernel as explained there. In this gauge only $u\ne0$ contributes to a twist derivative.

Fix $f$ and sample all sites **except** $i$. Almost surely the deleted pencil is invertible at $f$. Denote the remaining active sites by $B$. For any crossing through this frequency as the tag varies, normalize the entire kernel vector $a$ of (D10) to one in site space. Extend by zeros on inactive sites. Then
$$
 a_B=Z_B K_{Bi}a_i,\qquad
 (\eta_j-K_{jj})a_j=Q_j a_i,\qquad
 Q_j=K_{ji}+\sum_{k\in B\setminus\{j\},\ l\in B}
                      K_{jk}(Z_B)_{kl} K_{li} \quad(j\in B).
                                                                         \tag{W3}
$$
The second identity follows by isolating the diagonal term in the $j$th equation. Put $Q_j=0$ for missing $j\ne i$. Write $r_j=|j|_\infty$. We claim
$$
 \mathbb E\|Q_j\|^s\le
         \frac{\Lambda}{p C_s(1-\Lambda)}e^{-\alpha A r_j}.          \tag{W4}
$$
Let $W_{jk}$ denote the actual singular-power sum in (F9), with $W_{jj}=0$. Let $D_1$ be the supremum of the row sums weighted by $e^{\alpha A\rho(j,k)}$ as in (F11), so $D_1\le\Lambda/(p C_s)$. Expand the two outer links in (W3) by singular vectors. Bound the $s$th power of a sum of rank-one operators by the sum of their norm powers, as in (D4). The middle scalar elements are bounded in expectation by (F13), with missing vertices allowed. Dropping the restriction that $j$ be present in the estimate of the sum only increases the bound for the sum of nonnegative terms. By the triangle inequality for the index distance, the weighted bound costs
$D_1+D_1^2 p C_s/(1-\Lambda)\le D_1/(1-\Lambda)$.
This proves (W4).

For the remaining inverse $R_j=(\eta_j-K_{jj})^{-1}$ use $R_j=0$ when the site is absent. We have
$$
              \Pr(\|R_j\|>b)\le 2 n_2/b \quad (b\ge 2).              \tag{W5}
$$
Only eigenvalues of $K_{jj}$ above $1/2$ can contribute, by the support of $\eta_j$ and (D3). Each costs length $2/b$ under a density at most one. Their number is bounded by the number of ordered levels crossing $f$ when varying the one isolated-site mark from zero up to two. This is the elimination and monotonicity argument following (D5), now up to two. The count is at most $n_2$ by the vacuum comparison since $\sigma+2v_j\le48<7^2$. The corresponding number of tag crossings when the other sites are present and the mark varies only up to one is bounded by $n_1$, since the dielectric is at most 16. These are deterministic upper bounds with multiplicity.

Uniformly over all normalized vectors and all tag crossings at this $f$, $\|a_j\|\le \chi_j=\min(1,\|R_j\|\|Q_j\|)$ for $j\ne i$, and take $\chi_i=1$. Set $b=2\exp(\alpha A r_j/(1+s))$ in (W5). Using (W4),
$$
 \mathbb E\chi_j\le b^s\mathbb E\|Q_j\|^s+\Pr(\|R_j\|>b)
                 \le H_1 e^{-2\beta A r_j}.                         \tag{W6}
$$
The final bound also holds at $i$. Independence of these two norms was not used.

For one nonzero image put $r=|m+Nu-j|_\infty$. Then $r\ge1$, $|u_l|\le r+1$ and $r+2\max(r_j,r_m)\ge N$. Thus the product $\|a_j\|\|a_m\|$ is bounded by $\chi$ at the farther site, whose expectation is $\le H_1 \exp(-\beta A(N-r))$. Let $D$ be the sum of the norms in (W2) times $2\pi(r+1)$ and this **random** farther-site bound $\chi$, over all $j,m,u\ne0$ (only the image index is required to be nonzero). It bounds every $|b_l(a)|$ in (D10). For fixed $j$, as $m,u$ vary the difference vectors are distinct. There are at most $24r^2+2$ at each distance. Therefore
$$
      \mathbb E D \le 2\pi B_* e^{\gamma w}N^3 H_1
                        e^{-\beta P} S(y),                           \tag{W7}
$$
since $(24r^2+2)(r+1)\le52r^3$ and the series for $S$ follows by differentiating the geometric series.

Now $A(a)=\|\Psi\|_W^2/f\ge1/f$ from (D10), since $\sum \eta_j\|a_j\|^2\ge1$. On every cluster at a crossing, the norm of the compression of each twist derivative is at most $F D$ by (D10) and the supremum of absolute expectations in unit eigenvectors. Thus $\nu(f)\le\sqrt3 F D$. In (D12) bound $t_i^2\le1$, $A(a)\le A_{\max}$ and the sum of the crossing multiplicities by $n_1$. Apply (W7), sum the $pN^3$ tag factor and divide by $2\pi\sqrt3$. This proves (W1) for the fixed-frequency statistic. Equation (D13) proves the interval estimate.

**Full cycle.** Take any prescribed straight segment of twists of Euclidean length at most one, for example one complete phase turn in one coordinate. Write
$$
 X(I)=|I|^{-1}\sum_j \operatorname{Var}_{\rm path}
                   (\operatorname{clip}_{\overline I} f_j).
$$
Here Var is total variation and clip replaces values below or above the interval by the respective endpoint. Use ordered levels including the two zeros when appropriate. These are continuous by the phase proof in the packing argument, and the sum has finitely many varying terms by the vacuum count. The continuation estimate in [(20)](twist.md) gives local Lipschitz bounds by the operator speed near every positive cluster. Thus the clipped levels are Lipschitz on the compact segment, with derivative bounded a.e. by $\nu(f_j)$ times path speed when $f_j\in I$ and zero a.e. elsewhere (on a level set use two-sided derivatives at accumulation points). The projection bounds apply at crossings as well. Integrate and use (W1) at each point of the segment, by nonnegativity, to obtain
$$
                        \mathbb E X(I)\le2\pi\sqrt3\,G(P).             \tag{W8}
$$
The total variation in (W8) detects motion even when the endpoints have identical spectra.


## 2. Evaluating the bound in an occupied continuum interval

Use the translated host of [Example 3](examples.md), $V=8$, $w=.64$, $d=.002$, $F=1$. Use the original Bernoulli activation on every conventional cell, or the very same centered profiles at $A\mathbb Z^3$ with $A=7001$ and all sites active. In the latter case $e_i=1$ and only the amplitude is random. Both have $\Lambda<1/8$ by the calculations below, so the localization theorem applies. For $P\ge352$ and for open subintervals of $(.6119999,.618)$ we have
$$
                 \mathbb E n_P(I)\ge pN^3 |I|/16.                    \tag{W9}
$$
Indeed [the single-impurity result (S1)](../cert/single.md) is unchanged. Its Section 6 applies verbatim to a larger spacing upon inserting $A$ into the distances in $Y_{ij}$, since $Y_{ij}\le300$ and $D_*>10^8$. The sum over available sites has $N^3$ terms, and $FV=8$ is unchanged. The infinite-volume lower density bound is $p/(16 A^3)$ as a bound on the measure per unit volume and frequency.

**Computer-assisted (certified).** Here are upper bounds for $\overline g$ from (W1), uniform in the window $I\subset J^\circ$ and the twist. Each entry is an upper bound, including in regions where its size makes it uninformative. No fitted slopes are used.

| $A=7001$, $p=1$, sites per side $N$ | $G(P)$ at most | $A=1$, $p=10^{-21}$, cells per side $P$ | $G(P)$ at most |
|---:|---:|---:|---:|
| 1 | $10^{-35}$ | 50000 | $10^{33}$ |
| 2 | $10^{-36}$ | 100000 | $10^6$ |
| 4 | $10^{-40}$ | 125000 | $10^{-8}$ |
| 8 | $10^{-52}$ | 150000 | $10^{-21}$ |
| 16 | $10^{-82}$ | 200000 | $10^{-48}$ |
| 32 | $10^{-143}$ | 300000 | $10^{-105}$ |
| 64 | $10^{-271}$ | 500000 | $10^{-220}$ |

[Arithmetic and independent numerical tests](../code/winding.py) with [output](../data/winding.log). The functions checks, enclosure and occupied use rational inequalities. Use $3.14<\pi<22/7$, $e^{\gamma w}<2$, $B_*^s<300$, $e^{-u}\le\min(1/(1+u),10^{-\lfloor u/2.303\rfloor})$ for $u\ge0$, using the degree-12 Taylor lower bound at 2.303. Use the lower value of $\pi$ in both $\beta$ and $\gamma-\beta$ (each is a positive multiple of $\pi$) and to increase $H_*$. The two activation probabilities use exactly the entries of the table. Displayed decimal values of the intermediate $\Lambda$ bound in the log are for orientation. The tests of (F2) and the upper powers of ten are rational. For $A=1$, $p=10^{-21}$ and $P\ge500000$, the bound extends as
$$
 G(P)\le10^{-220-.00057(P-500000)}.
$$
Indeed the prefactor in (W1) increases at most as $(P/500000)^{12}$. Its log increase is $\le12(P-500000)/500000$ and $\beta-12/500000>.00057\cdot2.303$.

## 3. Simultaneously many levels and very little motion

Here is a stronger sample statement. Use $I=(.612,.618)$ and any one prescribed path as in (W8).

* At $A=7001$, $p=1$, $N=64$, except with probability below $2\cdot10^{-10}$, **at least 98 levels** lie in $I$ at every twist and $X(I)\le10^{-260}$.
* At $A=1$, $p=10^{-21}$, $P=10^9$, except with probability below $3\cdot10^{-7}$, **at least 367 levels** lie in $I$ at every twist and $X(I)\le10^{-569925}$.

This is a bound for very sparse defects and very large systems. It tests whether small twist sensitivity is merely an empty-window effect. It is impractical as a proposed sample size.

**Proof.** Call an active site isolated if all other active sites have periodic maximum distance at least $m=7001$ in conventional units. For this paragraph take $P\ge m$. Replace the clean site matrix of (F6) by the direct sum of individual infinite-medium diagonal blocks at isolated sites and the exact torus matrix restricted to the remaining sites. Here the infinite-medium blocks still use the **periodic host**. In the local gauge of (W2) the operator norm error is at most $\tau=10^{-55}$ uniformly for all twists and $f$ in the chosen range. Indeed its absolute row and column sums of block norms are bounded by
$$
   B_* e^{\gamma w}\sum_{r\ge m}(24r^2+2)e^{-\gamma r}
 \le 4000\cdot26 m^2 e^{-\gamma m}\frac{1+e^{-\gamma}}{(1-e^{-\gamma})^3}<\tau .
$$
Use distinct difference vectors as in (W7), also for the nontrivial images of a site itself, with $r=m+j\le m(1+j)$. The row and column bounds give the norm bound by Cauchy–Schwarz. The inequalities are checked in the same rational script.

Write $K^0$ for the direct sum and $E_\eta=\operatorname{diag}\eta$. Let $f_1,f_2$ be the endpoints of $I$. The index argument in (D14) counts levels strictly inside $I$ as the positive index at $f_2$ minus the nonnegative index at $f_1$, using the corresponding full matrix $K-E_\eta$. This convention removes endpoint crossings also at exceptional twists. Indeed the argument there is deterministic at every twist for finite $\eta$, with isolated kernels and strict crossing derivative. Thus $n_P(I)$ is bounded below by
$$
     n_{>0}(K^0(f_2)-E_\eta-\tau)-
     n_{\ge0}(K^0(f_1)-E_\eta+\tau).
$$
The high indices are finite also for the infinite individual blocks, by (D3) and norm convergence as proved after (D14). For any block $K'$ in $K^0$ the fixed-source derivative satisfies
$$
        \partial_f K'\ \ge\ K'/f+(K')^2/(f V) .                     \tag{W10}
$$
In fact $K'=fU'G_0(U')^*$, the added derivative after subtracting $K'/f$ is $fU'G_0 W_* G_0(U')^*$, and $(U')^*U'\le V W_*$. This works for either torus or infinite host. Thus $K'(f_2)\ge(f_2/f_1)K'(f_1)$. Each block contributes nonnegatively to the difference since $E_\eta\ge1$ and $(f_2-f_1)>(f_2+f_1)\tau$.

For an isolated block consider $\lambda(f)=\sup\sigma(K'(f))>1.03$ from (S1). Fix a unit maximizing vector at $f_1$. Its expectation $l(f)$ of $K'(f)$ stays positive and has derivative at least $l^2/(FV)$ by (W10). Hence $1/\lambda(f_1)-1/\lambda(f_2)\ge |I|/(FV)$. If
$$
          \lambda(f_1)+\tau <\eta_i< \lambda(f_2)-\tau
$$
the block contributes at least one. This is an event **independent of twist**, conditionally independent from site to site given the activations, of probability at least $|I|/8-2\tau$ by uniformity of $t_i=1/\eta_i$.

In the first model every site is isolated. The number of successes has mean $>196.6$ and the chance of less than half the mean is $\le e^{-196.6/8}<4\cdot10^{-11}$. We use the elementary bound for a sum of independent indicators of mean $\mu$, $\Pr(S\le(1-t)\mu)\le e^{-\mu t^2/2}$ for $0\le t\le1$. Indeed $\mathbb E e^{-tS}\le\exp(\mu(e^{-t}-1))$, and $e^{-t}\le1-t+t^2/2$. The other failure probability is at most $11\cdot10^{-11}$ by (W8) and Markov.

In the second model the mean total active count is $10^6$, so it falls below $990000$ with probability at most $e^{-50}$. The expected number of nonisolated active sites is at most $10^6(2m-1)^3p$, by a union bound. The chance of more than $10000$ of those is below $2.8\cdot10^{-7}$ by Markov. On the remaining event use the amplitude test at $980000$ isolated sites. Its conditional mean count exceeds 734.99 and the same half-mean estimate suffices. At this side (W1) is bounded by $10^{-569935}$ as above. Thus (W8) costs at most another $11\cdot10^{-10}$ failure probability. The two assertions follow by union bounds.

**Numerical checks only.** The last two functions in the script test algebra on unrelated small dense matrices. These checks include the winding geometry, a moving-gauge derivative, the deleted-site equation, the use of dependent factors in (W6), the reciprocal rate and the two-endpoint inertia inequality. None of the numerical matrix examples enters the tables.

