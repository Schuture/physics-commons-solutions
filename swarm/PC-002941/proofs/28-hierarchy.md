# 28. A bulk example at exactly real frequencies

**Proved.** Sections 28–33 are another route to bulk attenuation in dimensions two and three. They include a **pointwise outgoing limit**. They use Sections 5.1, 8.2 and 14 for conventions and construction, with the modifications below. The argument is independent of the graph estimates in Sections 16–27. The example has long-range higher correlations, introduced to give a smooth average on the real frequency axis. We do not attribute this property to all stealthy ensembles.

## 28.1 Result

Use the scalar wave equation (5.3) or the full vector Maxwell system (5.2). The former includes the longitudinal elastic realization in both dimensions. Write
$$
 z=E+i\eta,\qquad E=k^2,\qquad
 \mu=2\ \text{(scalar)},\quad\mu=1\ \text{(Maxwell)}.
$$
Thus $\mu$ in Sections 28–33 is an exponent. Fix any $\lambda>-1$, $\lambda\ne0$. We construct stationary translation-ergodic point processes with no sample periods, an exact stealth gap $0<|q|<K$, absolutely continuous centered diffraction, and equal nonoverlapping balls. They have random inputs in every cube. The statistics, sizes and contrast are fixed once and for all. They have the symmetries of the cube. In this result all incidence directions and transverse polarizations are allowed.

Write $G_p(z)$ for the infinite-volume averaged Green matrix of Section 8.2, the response to a plane source at momentum $p$. Precisely, with $P_0$ compression to constants in unweighted stationary space, $A(q)$ as in (8.3), and $w=1+\lambda I$,
$$
     G_p(z)=P_0(A(D+p)-z w)^{-1}P_0 .
$$
Write $T_n$ for the orthogonal projection onto $n^\perp$ for unit $n$, the identity in the scalar case. Use $G^\perp_{pn}=T_n G_{pn} T_n$ on this subspace, with signed scalar argument $p$. We call $\operatorname{Im}[-(G^\perp)^{-1}]$ the coherent loss in the inverse propagator, with $\operatorname{Im}B=(B-B^*)/(2i)$. It is nonnegative at positive imaginary energy by the resolvent identity. It measures the dissipative part in the linear relation between mean field and source. In this lossless problem no microscopic heat is generated. We also give a spatial response, so the result does not hinge on this choice of loss diagnostic.

Let $\phi$ be the occupied volume fraction. The constants $C$ and $D_*\ne 0$ below are given by static operator formulas in Section 31, with $D_*$ the derivative of $C$ in the direction of a common change of dimensionless half-separations. Define the real on-shell momentum $P=P(E)>0$ by
$$
 P^2=\begin{cases}
       (1+\lambda\phi)E+C E^2,&\text{scalar},\\
       (1+C)E,&\text{Maxwell}.
      \end{cases}                                             \tag{28.1}
$$
Use a decreasing sequence $T_l\downarrow0$ fixed in the construction (Section 31.3), $L=L(E)$ if $T_{L+1}\le E<T_L$, and
$$
 a_l=\frac1{16l^2},\qquad
 H_L=\left(\frac1{163}\sum_{l\ge L+2}a_l^2\right)^{1/2},
 \qquad W_E=E^\mu H_L .
                                                               \tag{28.2}
$$
In particular $H_L\asymp L^{-3/2}$ and $E^b/H_L\to0$ for every $b>0$. The radii of dependence of the random inputs at the various levels will be very widely separated. The scale $H_L$ in (28.2) need not be a power of frequency.

For all sufficiently small $E>0$ the mean field has continuous outgoing boundary values in $p$ and $E$. For $x$ in any fixed compact set of the real line, $p>0$ with $p^2=P^2+W_E x$, and $Z$ a standard real Gaussian,
$$
 \boxed{\displaystyle
 W_E G^\perp_{pn}(E+i0)
   = \left(\mathbb E\frac{1}{x-D_*Z-i0}\right)\mathbf1+o(1),
                 \qquad E\downarrow0.}                          \tag{28.3}
$$
Here and in the spatial result the errors are uniform in $n$. The expectation on the right is the usual integral from the lower half of the denominator plane, with imaginary part $\sqrt{\pi/2}\,|D_*|^{-1}\exp(-x^2/(2 D_*^2))$. The loss in the inverse propagator is of strictly positive order $W_E$ throughout such a window. In particular
$$
 \boxed{\displaystyle
 \operatorname{Im}[-G^\perp_{P n}(E+i0)^{-1}]
      = W_E\big(\sqrt{2/\pi}\, |D_*|\,\mathbf1+o(1)\big).}        \tag{28.4}
$$
The corresponding ratio to $2P$ is an inverse-length scale of order $k^{2\mu-1}H_L$. There is no assumption that the averaged response has a simple complex pole. At **any** fixed small real frequency the transverse outgoing response to an infinite plane sheet at normal distance $y$ satisfies
$$
 B_{E,n}(y)=\int_{\mathbb R} e^{ipy}G^\perp_{pn}(E+i0)\,\frac{dp}{2\pi}
                  =o_{E,n}(|y|^{-1})\qquad (|y|\to\infty).
                                                               \tag{28.5}
$$
In addition, uniformly on compact subintervals of $0<u<\infty$,
$$
 \boxed{\displaystyle
  2P e^{-iP y} B_{E,n}(y)
        = i e^{-D_*^2 u^2/2}\,\mathbf1+o(1),
                  \qquad y=\frac{2P}{W_E}u,\quad E\downarrow0.} \tag{28.6}
$$
This is a Gaussian attenuation profile on the scale shown. Equations (28.3)–(28.6) use the boundary value **before** the low-frequency limit, with no energy or momentum averaging imposed on the experiment. In (28.5)–(28.6) the indicated momentum integral is the Fourier representation of the plane sheet, with no cutoff. The statements give neither a fixed-$k$ exponential spatial asymptotic nor physical-space spectral localization for this ensemble. Part of the coherent decay is phase variation due to the very long scales of the disorder. It should not be interpreted as a mean-power estimate.

## 28.2 Geometry and random inputs

Use $d=2,3$. Fix $a>0$ small. The $4d$ raw offsets in cell $j\in\mathbb Z^d$, all using the **same** scalar $b_j$, are
$$
                 z_{j,i,\pm,\pm}=(\pm\sqrt a\ \pm a b_j)e_i,
             \quad 1\le i\le d .                              \tag{28.7}
$$
The two signs are independent choices in the list. Thus we have two pairs along each axis. For all deterministic estimates allow any $1\le b_j\le 2$. Use the placement (14.3), including the uniformly randomized origin, with (14.4) and the final intensity adjustment (14.11). Below, $c_j$ is the center correction and $h$ the deformation. For the version with possible Bragg peaks one may simply set $X_j=h=0$ and use (14.4). The two versions have the same conclusions except about absolute continuity of centered diffraction. The ball radius is $r=\rho a$ where $\rho$ is a small **fixed** positive number. Set $f=|B_r|$ and $\phi=4d f$.

Here is the random sequence $b$. At each site use a fresh independent uniform $\xi_j$ on $[-1,1]$. At each level $l\ge1$ use two more variables per site, a uniform priority $V_{l,i}$ on $[0,1]$ and a real variable $U_{l,i}$ with density
$$
 g(u)=\mathrm{const}\,(1-u^2)^{80}\quad (-1<u<1),\qquad
 g=0\ \text{outside},\quad \operatorname{var}(U)=1/163.
$$
The variance follows by integrating the derivative of $u(1-u^2)^{81}$. All these inputs are independent of one another and of Section 14.1's auxiliary inputs. At level $l$ choose $i_l(j)$ to be the index of largest priority in the cube $\|i-j\|_\infty\le R_l$. Use any shift-equivariant rule on ties, a null event. The $R_l$ are fixed large integers chosen together with $T_l$ in Section 31.3. Put
$$
        b_j=\tfrac32+\xi_j/10+\sum_{l\ge1}a_l U_{l,i_l(j)} .     \tag{28.8}
$$
The series converges uniformly, with slack in $[1,2]$. The finite-level law through $l=m$, with or without an added common shift $s$, will often be used on the **same** input space. Take $|s|\le1/8$ when needed. Throughout the proofs $h$ is held fixed under changes of $b$.

A useful observation on (28.8) is that the number $m_l$ of different selected indices in a box of diameter $D\le R_l/2$ has moments of every fixed order bounded independently of the level and box. With probability $1-O(D/R_l)$ it is one. Indeed all the search cubes have a common intersection of cardinality $A\ge(2R_l+1-D)^d$ and their union has at most $B\le C D R_l^{d-1}$ more sites than the intersection. Possible winners consist of the maximum on the intersection and sites outside beating that maximum. For $q$ distinct outside sites the probability of all beating it is $q! A!/(A+q)!$, by ordering all the priorities. Thus the number of such sites has factorial moments bounded by $q!(B/A)^q$, proving the assertions.

## 28.3 Intensity adjustment in the presence of long correlations

For this law take $\alpha=1/2$, and in the construction take $h$ in a small mean-zero $C^{20,\alpha}$ ball. We explain why Section 14 still works, with bounds independent of all $R_l$. The parameters $\delta_0,M,\tau$ in Section 14.1 are fixed first for the required geometry. The deformation bound and $K$ will be sufficiently small. The geometry only requires a uniformly bounded list with zero average raw offset and the stated separations. In particular (14.5) and the deterministic contraction hold for all $b$. Equation (14.4) gives the distributional gap for all $b$, including every subsequent uniform parameter variation with $h$ fixed.

Let $f_h$ refer to the density in (14.6). The bounds we need are
$$
 \|f_h-1\|_{C^{19,\alpha}}\le C K,\qquad
 \|f_h-f_{\tilde h}\|_{C^{0,\alpha}}
                  \le CK\|h-\tilde h\|_{C^{1,\alpha}}.          \tag{28.9}
$$
Condition on the entire $b$ sequence. Without the correction in the argument, $X_j+[h(X_j+z_{j,\cdot})]_{\rm offsets}$ has mean zero at every site, with fixed finite dependence range and bounded entries. This follows from uniformity of $X_j$ modulo one and $\mathbb E X_j=0$. Consequently its $\mathcal P_K$ convolution at each site has conditional expected absolute value $O(K^{d/2})$ by the squared kernel sum and finite range. The same argument for $h-\tilde h$ gives the bound times $\delta=\|h-\tilde h\|_{C^{1,\alpha}}$. With $\mathbb E_X$ denoting conditional expectation over the auxiliary inputs, we obtain
$$
 \sup_j\mathbb E_X|c_j^h|\le CK,\qquad
 \sup_j\mathbb E_X|c_j^h-c_j^{\tilde h}|\le CK\delta .
                                                               \tag{28.10}
$$
Indeed the remaining terms of order $m\ge2$ in (14.4) have total norm $O(K)$ and difference at common argument $O(K\delta)$. Use the common absolute convolution majorant of mass below $1/2$ for the dependence on $c$. In the second estimate the difference $h-\tilde h$ at the corrected argument costs at most a further $C\delta\sup_j\mathbb E_X|c_j^{\tilde h}|$ beyond the centered term. Taking suprema after conditional expectations proves (28.10).

Now the calculation in (14.8) applies to $t=\zeta_0$, with the first estimate extended to
$\|D_t c^h_0\|_{C^{19,\alpha}}\le C K^d$.
Indeed at each differentiation the term involving the highest derivative of $c$ has the same contracting linear coefficient. Every remaining term has either an explicit site-zero derivative variable and hence kernel supremum $O(K^d)$, or a lower positive-order derivative of $c$ already of that size. In the top Hölder seminorm take differences and use the same coefficient on the highest difference. The product and composition differences obey the usual estimate obtained by changing one factor at a time, with at most a fixed polynomial in the degree $m$ times an exponential before the factorial in (14.4). The difference estimate of (14.8) is unchanged. Use $a_h(t)=c^h_0(t)$ in the conditional jitter calculation there, without subtracting any mean, by (28.10). The inverse Jacobian differs from identity by $O(K^d)$ in $C^{19,\alpha}$ by differentiating the inverse identity, so the conditional density differs from the original jitter density in that norm by $C(|a_h(0)|+K^d)$. For the argument change in the smooth jitter density use its bounded derivatives through order 21 and integrate the derivative along the straight segment. For the weaker difference bound use (14.8) and (28.10) as in Section 14.3. Periodization and averaging give (28.9) since $X_0^0$ is uniform and independent of $b$.

Estimate (14.10) holds up through $l=19$ by differentiating the data first. Thus (14.11) maps the small $C^{20,\alpha}$ ball to itself and contracts in $C^{1,\alpha}$, with $\mathcal N$ bounded in $C^{19,\alpha}$ by a constant times the squared ball radius. The same completeness argument gives a fixed point with $\|h\|_{C^{20,\alpha}}\le CK$. Its construction commutes with signed permutations, by the argument in Section 19.1, including the max-norm search cubes. In particular this result holds for **any** radii, and all later uniform estimates can use a fixed compact parameter set of symmetric deformations in $C^{19}$. This avoids any circular choice of scales and deformation.

Stationarity and ergodicity follow from the product inputs and random origin. The cell input space now includes countably many pairs of marks, still a separable $L^2$ product as in (8.2)–(8.3). The constant modulo-one intensity and regular shift representation prove absolute continuity of centered diffraction as in Section 14.5. Clusters, pairs and balls remain separated as there since $r=\rho a$ with $\rho$ small. The independent $\xi_j$ ensure absence of periods. In fact the within-pair distances at site $j$ have derivatives in $\xi_j$ equal to $a/5+O(a(K+\|h\|_{C^1}))$, whereas for a pair at any other site the derivative is $O(a(K+\|h\|_{C^1}))$ by (14.13). Thus no pair lengths agree across distinct clusters almost surely, by conditioning and countability. A period must send recognizable short pairs to pairs, and repeated translations of one pair would leave its finite cluster.

**Numerical.** [The hierarchy tests](../data/check_hierarchy.txt) include the winner bound, the distributional inputs and both signs of the Maxwell contrast. The proof does not estimate the sizes of admissible $R_l$ by simulation.
