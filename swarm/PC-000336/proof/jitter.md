# Only the correlations of small displacements are changed

**Theorem C′ (proved).** There is a version of [C](cores.md) with no keep or delete decisions at all. Keep *every single pair* of an isotropic random parent packing in vacuum. Compare to precisely this packing with **independent uniform displacements of all the individual spheres**. The comparison has no bias pattern. In the localized law the displacements can be independent uniform up to any prescribed finite order, even conditional on the parent locations and orientations. This is finite-order independence. Independence of all orders would instead give the comparison law.

More precisely fix integers $m\ge3,\ q\ge0$ and an allowance $\delta>0$. Below are effective choices with $D\in[\delta/12,\delta/6]$ for sufficiently small $\delta$ and $0<D\le\delta$ always. We obtain:

1. The same conclusions as parts 1–5 of Theorem C with powers in $\delta$ using **$j=m+q$** in place of $m$, and the qualifications about statistical tests below. In particular the width relative to frequency is $\Theta_{m,q}(\delta^{200j})$, the asymptotic tail length bound in wavelengths is $O_{m,q}(\delta^{-200j})$, and (CA2)–(CA4), (CB8)–(CB10) hold. The spectral measure and localized transfer satisfy (DA1), and for sufficiently small allowance also (DB1). There is an occupied interval with mean mode count asymptotic to $(1-2^{-10})^3$ times the vacuum count. The same compact pulse propagates to the remote receiver in the independent law with high probability and has norm below $10^{-6}$ outside the smaller prescribed cube for all time with probability at least $.99$ in the correlated law. As before there is a quantitative period of initial propagation in both.
2. Conditional on the original parent locations, grouping and orientations, the joint law of **any $2m-1$ individual sphere displacements** is the same as for the independent law. The match of dielectric evaluations and factorial moments through order $2m-1$ follows too. The joint statistics first differ at order $2m$ for sufficiently small allowance. For each set of $n$ balls chosen using those original data, even if $n$ is much larger, the total variation distance of their displacements from independent uniforms is at most
$$
        \min(1,n\zeta^2/4),\qquad \zeta=2^{-m-10}D_0^q,
                  \qquad D_0=6D.                                    \tag{DC1}
$$
There is also a stationary coupling translating each ball by at most $\zeta h/50$, simultaneously on all space. The change of the entire configuration can be made by one $C^1$ map with $\|D\phi-I\|_\infty\le5\zeta$. In particular, for $q>0$ the required relative displacements and the finite-sample statistical difference can tend to zero as powers at weak contrast, at the stated cost in the spectral estimates. The nonlinear comparison concerns transfer over a growing distance.
3. All nonoverlap, conditional density and no-period assertions for the physical centers hold. Conditional on geometry and some auxiliary bits all individual displacements are independent with densities between $1/2$ and $3/2$ in their normalized cubes. Their *unconditional one-site* standard deviations are exactly as in J, and so are those conditional only on the parent data and orientations. The law is stationary mixing with (M1). For fixed $m,q$ at sufficiently small allowance it also has (M8). It retains the obstruction to a strained periodic scalar approximation in C. The conditional density assertions of J with every displacement independent given just the earlier data are replaced here by part 2 and the assertions about auxiliary bits. The independent comparison here has a specific unmodulated, isotropic geometry, and the theorem makes no assertion about its infinite-time spectral type.

## 1. The placement rule

Use [P, Section 2](packing-poisson.md), scaled by $h$ as in [J](pairs.md), without deletions. At every parent use (J1), with independent uniform orthogonal $O_i$ and independent uniform $t_{i,+}$, with all spheres of radius $h/20$ and permittivity $1+D$. Use P's oriented anchor process and groups of nearest parents with
$$
                    S=2^{100m^2},\qquad R=4m S.
$$
We work in microscopic units for anchor distances. Let $e$ denote an anchor's direction. For its member $i$ write $u_i=O_i(t_{i,-}-\tfrac12\mathbf 1)$ and put
$$
     H_i=\tfrac12\big(1_{|u_i-e/4|<1/32}
              +1_{|u_i+e/4|<1/32}-2\,1_{|u_i|<1/32}\big).
$$
Each is a function on the uniform unit cube of $t_{i,-}$ of mean zero and absolute value at most one, also for fixed $O_i$. All three balls fit in every rotated cube. Conditional on the geometry, orientations and bias $s$ at the anchor take the following density on its $m$ minus vectors:
$$
                       1+\frac{\zeta s}{2}\prod_{i=1}^m H_i.        \tag{DC2}
$$
Use conditional independence between groups. All other marks are independent as before, with minus vectors of unassigned parents uniform. For the unmodulated law take $s=0$ everywhere, so the grouping can be omitted entirely. This comparison is an ordinary packing of uniformly jittered random pairs with no dependence on $\delta$ in its geometry when measured in microscopic units. Its mean volume fraction equals that in the designed law.

For a conditional-product realization choose in a group signs $\xi_i=\pm1$ with probabilities
$$
         2^{-m}\left(1+2^{m-1}\zeta s\prod_i\xi_i\right).
$$
These are positive and sum to one by (DC1). Then independently use densities $1+\xi_i H_i/2$ for the minus vectors. Expand and sum over signs to get (DC2). This implementation leaves the $+$ marks completely independent of all the others, as needed for the proof of (I2).

## 2. The effective scalar has a controlled derivative

Stop the homogeneous model for the static calculation at any stage $n\ge0$ as in [Q, Part I](power-static.md). Use a group only when all its targets have a parent within distance two. In (DC2) temporarily use $x\in[-1,1]$ instead of $\zeta s$, directly as a density without the auxiliary bits. This law is stationary isotropic in the absence of bias variation, including invariance under simultaneous rotation of the anchor directions and orientations. Write its effective scalar at contrast $D$ as $c(x)$. Use (P4), with the sign included in the coefficients $b_l(x)$, so $c(x)=1+\sum_{l\ge1}D^l b_l(x)$. We claim, uniformly in the stopping stage,
$$
 b_l\ \text{constant for }l<m,\qquad
 b_m\ \text{affine with slope at least } b_*=
 \frac{2^{-16m-1-5m^2-50m}}{20 R^3 S^{5m-3}} .                   \tag{DC3}
$$
Each $b_l$ has absolute value at most one by projection contraction. It is a polynomial of degree at most $\lfloor l/m\rfloor$. Indeed in the heat regularization in P only groups with all $m$ distinct minus balls visited can contribute factors of $x$. There are at most that many, and integration preserves the polynomial property, as does pointwise convergence by interpolation on a finite set. At order $m$ the coefficient of $x$ is an integral of the kernels (P5) away from the diagonal. This uses the same compact-annulus and translation argument as in (P6) and (DB4) of [D″](implant.md). The group members are far apart and all are visited exactly once. The only $x$ term then integrates the product of the signed factors in (DC2), including its $1/2$. We give the quantitative sign argument next.

For points $X_i$ on the $m$ balls use the normalized function
$$
   \mathcal H_m(X_1,\ldots,X_m)=\frac{(-1)^{m-1}}3
      \sum_{\pi\in S_m}
       \operatorname{tr}\left(\prod_{j=1}^{m-1}
                   K(X_{\pi_j}-X_{\pi_{j+1}})\right),              \tag{DC4}
$$
with the product in the specified order and $K$ as in (P5). Measure positions temporarily by subtracting the anchor and dividing by $S$. At $X_i=(i-1)e$, the derivative $\prod_i\partial_{i,e}^2$ of (DC4) is at least $2^{-4m^2}$.

To see this, on the line the constant trace factor multiplying every product of inverse cubes of distances is
$$
      \frac{(-1)^{m-1}(2+(-2)^{m-1})}{3(4\pi)^{m-1}}>0 .
$$
Use $|y|^{-3}=\int_0^\infty t^2 e^{-t|y|}dt/2$ on every edge in the order. In the chamber of distinct positions, derivatives of the exponent are constant in the positions. The two derivatives at each position therefore give the **square** of a signed sum of edge variables. Differentiation under these integrals is justified by the exponential decay for distances bounded away from zero. All orders give nonnegative integrals after differentiation. In the natural order restrict $2j\le t_j\le2j+1/2$. Each square is at least one, the integrated volume factors $t_j^2/2$ each contribute at least one on those intervals, and the exponential is at least $e^{-m^2}$. This single term and the trace factor give the claimed bound.

The derivative stays above $2^{-5m^2}$ when all $X_i$ are within $4/S$ of their ideal positions. Indeed align the axis with $e$ as in (DB4). In the complex coordinate polydisk of radii $1/64$, each squared length has real part at least $.8$ times the ideal square. Each $K$ has norm at most 20 by the analytic formula. Thus $|\mathcal H_m|\le m!\,20^{m-1}\le2^{10m^2}$. The next partial derivatives on the small deviations cost at most $(2m+1)!\,128^{2m+1}$ times this bound as in D″. Multiplying by $12m/S$ costs in total less than $2^{-5m^2}$ using $12m(2m+1)!\,128^{2m+1}<2^{60m^2}$ for $m\ge3$ (bound the factorial by the corresponding power). In microscopic coordinates the derivative therefore has lower bound $2^{-5m^2} S^{-(5m-3)}$. The deviations include the distance of the parent to the target, the offset within the pair, the displacement and every point in the physical ball.

At every visit, translating the three small integration regions to the same centered ball now gives **half a second difference** with step $1/800$ along $e$, because the displacement scale in (J1) is $1/200$. Each difference contributes the integral against a triangular kernel of mass $1/(2\cdot800^2)$. Including the displacement volume $(4\pi/3)32^{-3}$ and physical particle volume $(4\pi/3)20^{-3}$ gives a factor greater than $2^{-50}$ per visit. Use the intensity bound $2^{-16m}/(20R^3)$ of Q, Part I, for usable anchors, and the factor $1/2$ already noted. This proves (DC3) for the **true** projection coefficient. In particular the static longitudinal fields distinguish two laws with many independent marginals, even though every sphere remains present.

## 3. Choosing the scales and centering the comparison exactly

Set $D_0$ to the largest power of two at most
$\min(\delta,2^{-120},b_*12^{-m-3})$ and use $D=D_0/6$. For all $x\in[-1,1]$,
$$
            \tfrac12 b_* D^m\le c'(x)\le 2D^m .                    \tag{DC5}
$$
Indeed for any $l\ge1$ interpolate $b_l$ at $l+1$ equally spaced nodes including the endpoints. In the derivative of the $i$th Lagrange term the numerator costs at most $l\,2^{l-1}$ and the denominator is $(2/l)^l i!(l-i)!$. Thus $\|b_l'\|_\infty\le l\, l^l 2^{l-1}/l!\le12^l$, using $\log(l!)\ge\int_1^l\log t\,dt$. The absolute derivative tail past $m$ is at most $2\cdot12^{m+1}D^{m+1}$, and the affine slope through order $m$ is between $b_*$ and one. This proves (DC5).

Take $z$ the largest power of two at most $b_*\zeta D^m/8$. In [N](nonperiodic.md), Sections 1–4, use this $z$ to choose $\rho$, the eight arrays $\sigma$, the frequency $f_c$, $d_0,F$ and $M_c$. Use $U=\rho^{-200}$ and the stopping stage of Q, Section 2, now for the law (DC2), for $c(x)$ in the following steps. In particular $U\ge 2^{10000}$, $R<U$, $h,l,\eta$ are given by Q, and $F,d=d_0/4$ have the expressions in C. These follow from $z\le D^m$, $D_0\le2^{-120}$ and (DC3). The stopped dependence radius in microscopic units is at most $U^2$ by (P2), since $R$ accounts for the whole group neighborhood just as in Q.

For every distinct voxel value $v$ of all the arrays choose a rational bias $s_v\in[-1,1]$, and choose a common rational multiplier $\lambda\in[1,1+D]$, such that
$$
     |c(\zeta s_v)-\lambda v|<\eta,\quad
     1\le\lambda v\le1+D,\qquad
       \sum_v p_v s_v=0.                                           \tag{DC6}
$$
Here $p_v$ are the frequencies of these values, counting all voxels in the eight arrays equally. For existence vary $\lambda$ first from $c(0)/(1+20\rho)$ to $c(0)$. Throughout this range every $\lambda v$ lies strictly between $c(-\zeta)$ and $c(\zeta)$ by (DC5), since $|\lambda v-c(0)|\le40\rho$ and $\rho\le z/1024$. In particular these values are strictly between one and $1+D$, as is $\lambda$ by the same estimate at $v=1$. Solve exactly $c(\zeta s_v)=\lambda v$ with $|s_v|<1$. These solutions vary continuously and their weighted sum changes from nonpositive to nonnegative. At a root of this sum take close rational approximations respecting the **rational linear** equation (solve for the last bias). All strict tests hold for sufficiently close approximations. For an effective rule enumerate these rational lists by bounded numerators, denominators and test-precision index, as in Q, imposing strict interior inequalities on $\lambda v,\lambda$ and exact zero mean. Computability of the stopped scalar is as in Q, Part I. For instance one can integrate the finite-support formulas with the bounded group densities directly instead of sampling by rejection. The additional spheres in displacement space have null boundaries by the independent cube variables, and the rotations are sampled as in T. The convergence of the primal and dual tests applies unchanged.

Use $\lambda\sigma$ in place of $c_-\sigma$ in Q and C and choose $f'$ within $d_0/100$ of $f_c/\sqrt{\lambda}$ by the same rational rule. All frequency and clearance inequalities still hold because $1\le\lambda\le1+D$. Use exactly (CA1), the replicated strings and block offsets, the phase map and the homogeneous core rule of C, Section 1, with the wall biases given by (DC6). **The core bias is now zero.** Thus the comparison used in the two physical pulses is literally the law of independent displacements. The core scalar is $c(0)$. The mean bias at each physical point before conditioning on the phase and strings is exactly zero, by the Haar average, the fair marginals of the strings, and the replacement of a fixed number of whole arrays by their grand average. The bias at an anchor uses no input from its group draws. As before flatten $\Phi_0$ at every potential parent for analysis, independently of all the displacements. The scale powers now use $z=\Theta_{m,q}(\delta^{m+q})$ and the first attempt $\rho=z/1024$ for sufficiently small allowance.

## 4. Transfer of the localization proof

We check the changes to the arguments used by C. In particular the coordinate law is different from the one originally used to derive (J12).

* All separations and the per-pair geometry are identical to (J1). The kept cover has improved to $2h$ before the distortion. The entire pair lies in the region where $Q=I$ by construction. The $+$ coordinates, including for interior movements in unit-cell tests, are independent uniform even conditionally on all the $-$ coordinates, orientations, grouping and bias data. The stationary laws are realized on the same types of Poisson and independent mark inputs. Thus (J2)–(J12), (O3) and (I2)–(I9) use exactly the same bounds. The $-$ correlations do not alter any of those deterministic field calculations or conditional averaging steps.
* In the homogeneous stopped law both tests (Q5) hold with $c(\zeta s)$ by Q, Part I, Sections 2 and 4, since the coefficient is a stationary isotropic indicator times $D$ plus one, with the stated determination radius. At a fixed bias the extra laws at separated sets of raw inputs are independent. In the recentered tile proof (Q11), the agreement away from the mesoscopic boundary uses the same anchor and complete group in a common bias voxel. Use identical uniforms for the conditional group sampling in these comparisons. The unassigned particles have their common independent law. The truncation bound and concentration in O, Section 2, are unchanged. These facts give the wall-only test and (CA6). In the coupling to the wall-only law only the minus jitters in groups anchored at the changed biases can differ. Their supports are still within one of the core, which is the support condition used for (CA7). The metric remains fixed.
* In O, Section 3, the additional marks for the chosen group distribution are attached to the anchors or parent proposals. All required positions are within the old $10R$ enlargement. The successful local determinations are independent on the two separated sets conditional on the environment. In the resampling argument for (CA8) only the $+$ coordinates are resampled. All following recurrence, spectral, occupation and multiplier arguments of C, including (CB1)–(CB10), are now unchanged. For (CB8) use the stopped tests with bias zero. For (CB9)–(CB10), the two media on the forward path can indeed be coupled to coincide on the prescribed event, since (DC2) is the independent law in each complete group at zero bias.
* The two-density obstruction and the occupation of $(0,F]$ follow from the first-stage patches in J, Section 2, using all parents. The displacement laws are absolutely continuous with uniform conditional lower bounds on every prescribed finite assignment to small open sets (the group density is at least $1/2$). Orientations can still be prescribed independently. The patch events on disjoint first-stage regions occur as before, and conditional positive probabilities for their extra marks give the required successes on disjoint enlarged regions. The same absolute continuity excludes three-term arithmetic progressions of physical centers. For the analogue of (N2) use Section 2 of C with $\lambda$ and $c(\zeta s)$, since the separation of responses in (N1) after lookup is still at least $\rho/9$. For the bias version (DC5) gives a lower obstruction $\rho/(2\cdot10^5\zeta D^m)$ by composing any candidate with $s\mapsto c(\zeta s)$ after clipping it to $[-1,1]$. This is bounded below at small allowance, for fixed $m,q$.
* Equation (DA1) uses just the conditional $+$ estimates and the test bounds proved here. For (DB1), in place of the forced visibility decisions in D″, Section 2, give every minus vector of any original group meeting the selection an independent uniform law. The density cost per group is at most two by (DC2), the support change outside the selection is less than one, and the selected $+$ endpoints still have exactly (DB2). This restores both endpoint laws in the homogeneous comparison region of (DB9). The rest of the proof holds including $bD^3\ge U^{-1/32}$ for sufficiently small allowance since $j\ge3$. The lower-bound construction is for averaging, with no change to the physical law in (DC1)–(DC2).

## 5. Conditional independence up to finite order and a uniform coupling

Condition on the original geometry, anchor data, grouping and orientations, **without** the environment or the auxiliary bits. On a finite selection of displacement vectors only groups whose $m$ minus members are all included give factors in the density relative to independence. This follows by integrating at least one unused signed factor in every other group. Let $k$ be their number and write $Z_i$ for the product of the $m$ signed functions in group $i$. Thus $|Z_i|\le1$, and the $Z_i$ are independent with mean zero under the unmodulated law. The density after environment averaging is
$$
              \mathbb E_{\rm env}\prod_{i=1}^k
                       (1+\zeta s_i Z_i/2).
$$
Here $s_i$ is the bias at the $i$th anchor. If $k\le1$ this is exactly one by (DC6) and stationarity. This proves the claimed conditional match even if the selection depends on the conditioned data. In general the different square-free products of the $Z_i$ are orthogonal in the independent law. The squared $L^2$ norm of the density minus one is therefore bounded by
$$
        (1+\zeta^2/4)^k-1-k\zeta^2/4
                         \le e^x-1-x,\qquad x=k\zeta^2/4 .
$$
Use half the $L^1$ distance and Cauchy–Schwarz, with $e^x-1-x\le x^2$ for $0\le x\le1$, then $k\le n$ and the trivial bound one. This proves (DC1). Factorial measures follow by summing over tuples. A point measurement of dielectric depends on at most one displacement conditional on the original geometry and orientations: the possible regions around the unshifted ball centers have radii at most $(.4+\sqrt3/50)\ell$ in (J1), strictly less than half the separation. Hence the same joint-law statement holds for up to $2m-1$ such readings.

For the stationary coupling keep all $+$ and all but the last $-$ vectors per group the same as in the independent law. Conditional on the latter and on the environment the remaining unit-cube density lies between $1-\zeta/2$ and $1+\zeta/2$. Sample it by three successive conditional inverse distribution functions using the three original independent uniforms. Each conditional scalar density lies between $(1-\zeta/2)/(1+\zeta/2)$ and its reciprocal, by integrating the given bounds in the remaining coordinates. Thus each cumulative function and its inverse differ from identity by at most $2\zeta$ on $[0,1]$. The resulting translation length is at most $2\sqrt3\,\zeta h/200<\zeta h/50$. The ordering by increasing target number commutes with translations. Use the cutoff in J, Section 3, centered at the old minus ball. Its maximum slope is $30/\ell$, and the supports are disjoint and avoid all other balls. The simultaneous map has derivative error at most $4.8\zeta$, hence is invertible by contraction. In particular the two configurations can be uniformly close even in this geometric sense.

## 6. A distinction at order $2m$ and the spatial dependence

The proof of stationarity and (M1) in [M](rate.md) and C applies to this conditional density. To verify the coupling step in Section 1 of M, conditional on agreement of the biases at the finitely many relevant anchor proposals use identical uniforms in the sampling of (DC2) and all other randomness. The uniform bound on the probability of disagreement comes from voxel faces exactly as there. The two-window raw-input approximation, independent averaging of disjoint block offsets, and separation of phase shifts therefore work unchanged. The underlying base process has no other dependence on the environment.

We give details for the **lower** test, since the perturbation in (DC2) now has both signs. In the coordinates of microscopic pitch one there exist fixed $m$ point readings within a fixed distance $C_m$ of the origin whose joint occupancy indicator $F$ has, in the actual units, conditional mean given the environment
$$
                c_*+\zeta\int B(hv)\,\mu(dv),
        \qquad \mu(\mathbb R^3)\ne0.                                \tag{DC7}
$$
Here $B$ is the physical bias, $\mu$ a fixed finite signed measure in microscopic units, and $c_*$ the independent-law mean. Both and the point locations in microscopic units can depend on $m$, independently of the allowance. To see this, condition first on geometry, grouping and orientations. Only when all points use distinct minus members of one group is there a coefficient for the bias. That coefficient is a real number of modulus at most one by (DC2). Average its mass at the corresponding anchor to obtain $\mu$. Its support is bounded by the group response range after translating the first observation to zero. There is a choice with nonzero total mass because (DC3) holds also for the infinite parent process. Indeed its order-$m$ proof uses only the intensity from the first layer, actual separation, local grouping, and the strong heat approximation in P. The homogeneous difference in this coefficient is the integral against (P5) of exactly the order-$m$ occupancy difference, supported in the bounded annulus configuration of those groups. If the signed mass were zero for all such tuples the derivative would vanish. This proves (DC7).

Use $F_y$ and $F_{y+a}$ where $a=(1,1,1)/(8M_c)$ exactly as in M, Section 7, taking all translated microscopic offsets scaled by $h$. For small allowance these two windows have disjoint contributing groups. Conditional on the geometry their means multiply, and the only term beyond a constant and linear terms in the biases is represented by a joint signed measure $\mu_2$ on the two *local* anchor offsets. It is obtained by multiplying the two random signed coefficients times their anchor point masses and then averaging. The constant term averaged over the geometry is the two-probe mean for the comparison law. The linear terms vanish on averaging the environment. We have
$$
              \|\mu_2-\mu\otimes\mu\|_{\rm TV}=o(1)                 \tag{DC8}
$$
as $U\to\infty$, using total variation norm of signed measures. Indeed each random signed measure has norm at most one and uses a fixed microscopic neighborhood of the raw geometry after truncation, with an enlargement $5\cdot2^{6n}$ and error tending to zero by (P2). The two origins have microscopic distance at least $1/(8 M_c h)=U^{324}/8$. Use for example the stopping stage of Q, which makes these enlarged raw inputs disjoint. The same proof compares each marginal at that stage to the infinite process. This argument does not presume independence in the final packing.

Keep the phase increment layers fixed, averaging the Haar phase and the word and block-offset data. The quadratic term is exactly
$$
     \zeta^2\int C(z(v,v'))\,d\mu_2(v,v'),\quad
       z(v,v')=M_c[\Phi_0(y+a+hv')-\Phi_0(y+hv)] .                 \tag{DC9}
$$
Here $C$ is the voxel autocorrelation in (M9), now for the block array. Its mean-bias term is zero. The components of $z$ are in $[.10,.15]$ and differ from $1/8$ by $O_m(U^{-324}+U^{-400})$ uniformly by the derivative bound. Put $V=C_0>0$, since the response is nonconstant. We have $C(z)\ge(2\cdot.85^3-1)V$ there and its gradient is bounded by a constant times $V$ by the trilinear formula. Therefore (DC8) shows the integral is at least a fixed positive multiple of $V\,\mu(\mathbb R^3)^2$ for small allowance, even allowing the signed measure. This proves distinguishability by $2m$ readings.

For completeness verify the sensitivity needed in (M10)–(M11), which is a derivative statement, so small **absolute** errors in (DC9) alone would not suffice at very large distances. Put $D_*=\sum_{d'\ne0}(C_0-C_{d'})$ over the seven other vertices in (M9). This is positive by the same neighbor argument as in M. Both first and second derivatives of $C$ on the indicated cube are bounded by a numerical constant times $D_*$ by (M9). The derivative of $C_0-C$ along a vector of positive components of ratio at most two is at least $.001D_*$ times its minimum component.

For a layer of physical radius $L=A L_j$ on the event of (M10), interpolate the three selected marks between any low and high choices of M. The variation of $z$ per unit interpolation parameter is
$$
      M_c\big(\chi(y+a+hv')-\chi(y+hv)\big)\,A\,\Delta ,
$$
where $\Delta$ is the triple of high minus low integer summands, with each component between $3N_j/4$ and $N_j$, and $\chi$ is the layer cutoff. At $v=v'=0$ the scalar factor before $A\Delta$ is at least $.1/L$ by (M10). Elsewhere on the supports it differs by $O_m(U^{-324}/L)$ by the Lipschitz bound $6/L$. Also $z(v,v')-z(0,0)=O_m(U^{-324})$. Hence the integrand derivative of $C_0-C(z)$ differs from its value at $v=v'=0$ by $O_m(D_* U^{-324} A N_j/L)$, uniformly in the other layers, the interpolation and all $y$ in the averaging cube. The value at zero is at least $.000075D_* A N_j/L$. Combining with (DC8), the signed integral of the derivative is bounded below by a positive constant times $D_*\mu(\mathbb R^3)^2 A N_j/L$ for all sufficiently small allowance. The error threshold here is independent of the later choice of $j$. Integrate in the interpolation parameter, restoring $\zeta^2$. The step to (M11) and the variance integral argument there now apply with constants depending on the fixed design. This proves (M8). No access to hidden centers or group bits is used in the lower test.

**Numerical.** The [tests](../code/jitter.py) and [log](../data/jitter.log) include exact mixed Taylor coefficients on all paths through six sites, a finite conditional-density and coupling check, and a signed-measure perturbation of the correlation derivative. Those tests illustrate the estimates independently of the proof.
