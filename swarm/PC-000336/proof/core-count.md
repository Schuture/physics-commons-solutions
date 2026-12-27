# Mode count and a physical pulse for the populated packing

**Proved.** This appendix completes parts 3 and 5 of [Theorem C](cores.md). Its notation is that of C. In particular $I$ is an open frequency interval in $J^\circ$, $a=|I|$ and $z=D+1/n$. We prove the finite-volume inequalities even for $a\ge d/(2n)$, which leaves slack when taking the infinite-volume limit. Write $f_*$ for the midpoint of $I$. Since $F/300\le f\le F$ on $J$ by the parameters of Q, $d/F=2^{-30}/U$ and $n\ge10000$, we have
$$
 \frac{\sup_{J}f^2}{\inf_{J}f^2}\le 1+n^{-3},
 \qquad L a\ge 2^{98} n^9,\qquad  D+1/n <.000101 .
$$
We use energy norms, except for ordinary $L^2$ norms of pencil residuals when specified. All estimates work at each twist, with a common probability event. Numerical checks are in [cores.py](../code/cores.py) and [its output](../data/cores.log).

On the reference torus of side $P=AN$ let $\mathcal B$ be the union of blocks which are not good for counting as defined before (CA6). By (CA6), expectation and Markov, except with probability at most $e^{-U^{1/3}}$ we have
$$
                     |\mathcal B|\le U^{-100}P^3.                  \tag{CB1}
$$
We work deterministically on this event through Section 4. Independence of the block successes is unnecessary.

## 1. Two polarizations and a lower bound

On a good core of side $L$ use the constant comparison $c$. Set $r=A/n$ and take all centers $x$ in the concentric cube of side $L-3r$. For $k\in\mathbb R^3$, $f=|k|/\sqrt c\in I$ of distance at least $a/n$ to the endpoints, choose two transverse positive plane-wave amplitudes $p_1(k),p_2(k)$ orthonormal in $W_c=\operatorname{diag}(I,cI)$ as in (1). Measurable choices suffice, e.g. using cross products with an axis not parallel to $k$. Use
$$
 u=(H,E)=\zeta(y-x)e^{2\pi i k\cdot y}p_j(k),
 \qquad \zeta(y)= r^{-3/2}\prod_{i=1}^3
        \cos(\pi y_i/(2r))\,1_{\{|y_i|\le r\}} .
$$
Thus $\|\zeta\|_2=1$, $\|\nabla\zeta\|=\sqrt3\pi/(2r)$. These trials vanish near the core boundaries and have constant-energy norm one. The ordinary constant pencil residual at $f$ is at most $\sqrt3/(4r)$ by the product rule.

Write $e$ for the actual scalar in reference coordinates. Use the correction of (Y3) on all the mesoscopic cubes in the core, zero outside it. In the twisted torus use the inverse curl as in (Q7) to obtain $W[E]$. Then
$$
 \|g[E]\|\le D,\qquad C W[E]=s[E],\qquad
 \|W[E]\|\le 8\pi l,\qquad
 \|e(E+g[E])-cE-s[E]\|\le 15 U^{-6}+4l\|\nabla E\| .
$$
Here $C$ in a field equation is the curl divided by $2\pi$. This uses (Q6) with $c$ exactly, and $\|\nabla E\|\le20F$. The corrected field $(H+i f W[E],E+g[E])$ has actual operator residual at most $10/r$ at $f$. Indeed the added curl in the lower pencil component cancels $f s[E]$, the upper mass correction costs at most $8\pi F^2l$, the metric change costs at most $10F\kappa$, and conversion to the energy operator costs at most two. Each of $10^4 U^{-5},10^4 F^2 l,100 F\kappa$ is below $1/r$ by (CA1), (Q9). In weighted norm this field is within $2D+100 F l$ of $u$.

Thus the projection of the **original** $u$ on $I$ has squared norm at least $1-10z$. In fact $\|u\|_W\ge 1-D-2\kappa$ and
$$
         \|1_{I^c}(T)u\|_W\le 2D+100Fl+10n/(ar)<3z.               \tag{CB2}
$$
The same reasoning allows any more accurate residual test used below.

Here is the frame estimate to convert this assertion into a dimension bound. Sum over polarizations and integrate over all these allowed $x,k$, in ordinary Lebesgue measure, on all good cores. For any field $q$ the squared coefficients $|\langle u,q\rangle_W|^2$ integrate to at most $(1+2D)\|q\|_W^2$. Indeed at fixed $x$ take the Fourier transform of $\zeta(y-x)W(y)q(y)$ extended by zero, in a fundamental region including the support. The sum of projections onto the amplitudes is bounded by the squared norm after multiplication by $W_c^{-1/2}$. Enlarge the $k$ integral to all space and apply Plancherel. Then use $\int\zeta(y-x)^2dx\le1$ over the allowed centers and $W W_c^{-1} W\le(1+2D)W$. All cores are inside their respective blocks and one aligned fundamental region works. This estimate counts each polarization once and uses the Fourier convention of cycles per unit length.

Apply the bound to an orthonormal basis of the spectral subspace on $I$ and use (CB2). If $I_-$ is the interval trimmed by $a/n$ at each end, the multiplicity count $n_P(I)$ satisfies
$$
 \frac{n_P(I)}{P^3 V(I)}\ge
 \frac{1-10z}{1+2D}(1-U^{-100})\left(\frac{L-3r}{A}\right)^3
      c^{3/2}\,\frac{\int_{I_-} f^2\,df}{\int_I f^2\,df}
                  \ge \varphi-30z .                               \tag{CB3}
$$
The last step uses $L/A\ge1-2^{-10}$, the loss of at most $9/n$ from shrinking the cube, and at most $3/n$ from trimming the shell. This is a lower count for the occupied window, independent of any suppression of level motion.

## 2. Cutting along the boundaries at small cost in rank

An upper bound on **this thin interval** requires controlling modes that could be concentrated near the interfaces. Cutting and imposing all trace conditions there would have infinite cost. Instead we use a space of low Fourier constraints, in layers of thickness comparable with the wavelength.

Write $\mathcal H=1_I(T)L^2_W$. On its unit sphere one has
$$
             \|(T-f_*)\Psi\|_W\le a/2,\qquad \operatorname{div}(W\Psi)=0
$$
on the two components. We first impose linear constraints so that
$\|1_{\mathcal B}\Psi\|_W\le U^{-4}$.
The necessary codimension in $\mathcal H$ is at most
$U^8 C_F|\mathcal B|\le U^{-88}P^3$
by (18), (CB1) and $C_F\le U^4$. Indeed take the spectral subspace at most $U^{-8}$ of the positive compression of that indicator, and bound the complementary dimension by its trace divided by $U^{-8}$.

Use an aligned grid of mesh $1/F$, a reciprocal integer. Denote by $\mathcal S_j$ the union of its closed cubes meeting the maximum-norm neighborhood of radius $(j+2)/F$ of the union of all core faces, $0\le j\le n$. Face conventions here are immaterial. For each small cube of $\mathcal S_{n-1}$ multiply the field by the cutoff $\chi$ to the concentric triple cube with slope at most $F$, one on the small cube and zero on the outer boundary. Impose vanishing of the Fourier coefficients of $\chi\Psi$ through momentum length
$$
                           K=10^5 n^2 F
$$
in cycles, on the triple cube as an ordinary torus. Use local lifts at twisted faces. At most $10^3 N^3 (AF)^2 n$ small cubes are tested. Indeed the thickened faces lie in six slabs per core of thickness at most $2(n+4)/F$ and transverse sides at most $2A$ after including grid cubes. The number of scalar constraints per cube is at most $6(1+6K/F)^3$. The resulting total codimension divided by $P^3 V(I)$ is at most
$$
 \frac{10^3\cdot6(1+6\cdot10^5 n^2)^3 n\,300^2\,2n}{A d}
             < 1/n^2 .                                             \tag{CB4}
$$
Here we used $V(I)\ge a(F/300)^2$ and $A d\ge2^{100} n^{10}$. The first codimension for $\mathcal B$ costs less than another $1/n^2$ in these units.

We need small boundary *mass* on the resulting subspace, including for arbitrary linear combinations of frequencies. For a triple cube $B$ write $b_B=\|1_B\Psi\|_W$ and $e_B=\|1_B(T-f_*)\Psi\|_W$. We have
$$
    \| \chi\Psi\|_W\le \frac{100}{K}(F b_B+e_B).
$$
To verify, write $u=\chi\Psi$ and $v'=W u$. The curls of $u$, divided by $2\pi$, have joint norm at most $7(F b_B+e_B)$ by (1), $I/2\le W\le32 I$ and the cutoff derivative. The divergences of $v'$ divided by $2\pi$ have norm at most $F b_B$. In the pairing $\langle u,v'\rangle$ only the high modes contribute. As for (18), use the transverse part of $u$ and the longitudinal part of $v'$ on these modes, with inverse momentum cost $1/K$, and $\|u\|\le\sqrt2\|u\|_W$, $\|v'\|\le\sqrt{32}\|u\|_W$. Divide by $\|u\|_W$ unless zero. This proves the stated bound without any derivative of $W$.

Triple cubes of tested small cubes in $\mathcal S_j$ lie inside $\mathcal S_{j+1}$, since neighboring grid cubes are translates by vectors with maximum norm at most $1/F$. The overlap is at most 27 almost everywhere. Sum in squared norm and take the triangle inequality in the lists. With $\alpha=600/(10^5 n^2)$ and $B_j=\|1_{\mathcal S_j}\Psi\|_W$ we obtain
$$
            B_j\le\alpha(B_{j+1}+a/(2F)),\qquad
            B_0\le\alpha^n+\frac{\alpha}{1-\alpha}\frac a{2F}
                                      \le a/(F n^2).                \tag{CB5}
$$
Use $B_n\le1$ and $a/F\ge 2^{-31-n}/n$. In particular the error does not involve a factor of the square root of the number of frequencies.

## 3. An approximate-field comparison

We record the needed extension of (Q7) explicitly. On any aligned torus in [Q, Section 1](power-packing.md), let $1\le e\le1+D$, $1\le\sigma_0\le1+2D$ with the same voxel scale and satisfying (Q6), with $Q=I$ for this paragraph. Put $W_e=\operatorname{diag}(I,eI)$, and similarly $W_{\sigma_0}$. Allow any twist. Suppose
$$
 \|(H,E)\|_{W_e}\le2,\qquad r_e=(D_{\rm op}-f_* W_e)(H,E),
       \qquad \|W_e^{-1/2}r_e\|\le a .
$$
On a direct sum of such tori we use the same bounds on the entire vectors. There is a **linear** map of the field to $(\widetilde H,E^*)$ in the comparison material satisfying
$$
 \begin{split}
 \|(\widetilde H,E^*)\|_{W_{\sigma_0}}&\ge
        \|(H,E)\|_{W_e}-12D-10 a/f_*-10^4 F l,\\
 \| W_{\sigma_0}^{-1/2}(D_{\rm op}-f_*W_{\sigma_0})(\widetilde H,E^*)\|
 &\le \sqrt{1+D}\|W_e^{-1/2}r_e\|+10^7 U^{-5}.                    \tag{CB6}
 \end{split}
$$
Here and below a norm inequality with tori in direct sum uses the individual construction on each component. The estimates use overall norms, so no factor counting components is needed.

Let $\Pi$ denote projection onto twisted gradients excluding momentum zero. Subtract the $e$-orthogonal gradient component of $E$ to give $E_0$ with $\Pi(e E_0)=0$. The change in ordinary norm is at most $\|\Pi(e E)\|\le 2a/f_*$ since $\Pi$ kills the lower curl. This step removes the gradient component by orthogonal projection also in the residual in the energy norm of the operator residual, hence does not increase that norm. In detail, the lower residual in the field space is $-i e^{-1}CH-f_* E$ and its first term is $e$-orthogonal to gradients. The upper component does not change. This prevents a loss of order $a$ from a new divergence error.

Let $E_T=(I-\Pi)E_0$ and $E^*=E_T-\Pi(\sigma_0-1)E^*$. These and all subsequent operations are linear. We have $\|\nabla E_T\|\le 40F$ by the curl equation with residual. The bound of Q for $\mathcal Y$ gives $\|E^*\|_{\mathcal Y}\le 84U$ and $\|E^*\|\le3$. Also $\|E^*-E_0\|\le 8D$ by the two divergence equations and equality of transverse projections. With $p,g,s$ as in (Q8), the same square expansion and cube mean estimate give
$$
       \|e(E^*+g)-(\sigma_0 E^*+s)\|\le 2\cdot10^3 U^{-6}.
$$
The projection argument works with $E_0$ since it is $e$-transverse and $E_0-(E^*+g)$ is a gradient. Hence $\|eE_0-(\sigma_0 E^*+s)\|\le6\cdot10^3 U^{-6}$. Take $CW'=s$, $\|W'\|\le 2\pi l\|s\|\le100l$ by Q, and $\widetilde H=H-i f_* W'$. The ordinary pencil residual changes from that for $(H,E_0)$ by at most $100 F^2l+6\cdot10^3 F U^{-6}$ since $CE^*=CE_0$ and the $s$ term cancels. The change of norm convention costs at most $\sqrt{1+D}$. The norm lower bound follows from the preceding field changes and $\|E\|\le2$. All estimates apply to the entire direct sum by using its $L^2$ and translation norms in the proof of (Q8), including the high momentum estimate for the inverse curl on each component. This proves (CB6).

## 4. Upper count at every twist

Cut the constrained unit fields of Section 2 along the core boundaries. On each core use a multiplier equal to one except within distance $1/F$ of its boundary, tapering linearly to zero. Regard the result as a field on the torus of that core with no twist. On the exterior use the corresponding multiplier, retaining the whole original torus and its twist with zero fields inside the cores. All cut fields have the required curl domain by the zero trace product rule. Use their direct sum. The supports are disjoint up to null sets in the original torus. The norm lost by deletion is at most $B_0$ and the total additional ordinary residual norm from the commutators is at most $F B_0$ by (CB5) and $W\ge I/2$.

On the direct sum take the target comparison profiles $\sigma_0=c$ in each core torus, $\sigma_0=c_-\sigma$ in the **whole** exterior torus, using the wall-only words there. The bounds $1\le\sigma_0\le1+2D$ follow from Q. The intermediate scalar $e$ in (CB6) is the actual one on the good pieces, replaced by $\sigma_0$ throughout the bad blocks and on the empty core pieces of the exterior torus. Thus (Q6) holds everywhere, since the constant scalar on a mesoscopic cube satisfies both tests with zero corrections. In fact $\sigma_0\le1+D$ by the range $[c_-,c_+]$ in Q, Section 2, step 2, and $c_+\le1+D$ by the constant trial in the primal problem.

Dropping the metric costs at most $5\kappa$ in norm and $5F\kappa$ in ordinary pencil residual. Replacing the scalar on the illuminated bad pieces costs at most $4 U^{-4}$ in norm and $4F U^{-4}$ in ordinary residual. These bounds follow by the first constraint of Section 2. The unweighted initial pencil residual is at most $\sqrt{(1+D)(1+\kappa)} a/2$. Thus the cut fields in intermediate norm have joint norm at least $1-B_0-5\kappa-4U^{-4}$, at most two, and joint residual in operator norm at most
$$
               \sqrt{(1+D)(1+\kappa)}\, a/2+
                            a/n^2+5F\kappa+4FU^{-4} .
$$
Apply (CB6) to their sum in the indicated Hilbert direct sum. The result has norm at least $1-13z$ and residual at most $(1+3z)a/2$. Indeed $a/f_*<1/n^3$, $B_0<1/n^2$, $10^7 U^{-5}<a/n^2$ and $F U^{-4}<a/n^2$. Thus the relative residual is strictly less than $(1+20z)a/2$ since $z<.000101$.

Projection to the interval about $f_*$ of that enlarged radius is injective on the image of the constrained subspace, and the map itself is injective by the norm bound. The exterior torus contributes no levels there by the common wall gap $J_{6d}$ in Q and N. Only the separate constant core tori remain. Their positive frequencies are $|k|/\sqrt c$ with two polarizations each for $k\in L^{-1}\mathbb Z^3$ nonzero. Enlarge the shell in frequency by $1/L$ at each end to bound this count by volume times $2L^3$ per core, using the disjoint cubes of side $1/L$ about each label. Let $I_+$ be that final interval. Then
$$
 \frac{n_P(I)}{P^3 V(I)}
     \le \frac2{n^2}+
      (L/A)^3 c^{3/2} \frac{\int_{I_+} f^2\,df}{\int_I f^2\,df}
     \le \varphi+30z.                                             \tag{CB7}
$$
Here $(L/A)^3\le\varphi+1/n^2$, $|I_+|/a\le1+20z+1/n^2$, the extreme squared frequencies differ by ratio at most $1+2/n^3$ and $c^{3/2}\le1+2D$. The first term in (CB7) is the two rank allowances of Section 2. Together with (CB3) this proves more than the stated finite-size count bound.
## 5. From an aligned torus to the physical mean measure

For a continuous $0\le g\le1$ compactly supported in $J^\circ$, the expected normalized trace of $g(T)$ on these reference tori tends, as odd $N\to\infty$, to $\int g\,d\nu$. We justify this without assuming that the block containing a given **physical** point has the distribution of a block sampled at a fixed reference index.

First, in reference space couple by restriction. For a unit cell at distance at least $s$ from the outer faces, the compressed operators of $g$ on the full space and on the torus differ in norm by $o_{s\to\infty}(1)$ uniformly over such materials. Indeed take a cutoff one in that cell, vanishing near the identified boundary, gradient bounded by $4/s$. For the two weighted resolvents at $i$ or $-i$ the difference with this cutoff inserted as intertwining map equals, up to sign, one resolvent times the commutator times the other. Its norm is at most $4/s$ by the curl product rule and $W\ge I/2$. Telescope for products and add for polynomials. Uniform approximation follows, for example, by the Fourier polynomials of the continuous function on the circle obtained by $x\mapsto(x-i)/(x+i)$ with value zero at infinity. The two conjugate circle coordinates are affine in the resolvents. One may use Fejér averages since their nonnegative kernels have mass one and mass away from each neighborhood of zero tending to zero by the geometric sum. Restriction to the cell removes the cutoff.

The same local trace difference goes uniformly to zero. Here are details of the finite-rank approximation, since uniformity in the location of the cell matters. Use Section 7 of [S](fractional.md) on the neighboring side-three cube with the actual local $W$. The map $\mathcal B=\Pi_T+\Pi_L W$ there has bounded inverse with norm at most 70, solving first for the transverse component then using $\Pi_L W\Pi_L\ge I/2$ on the other space. For each normalized torus eigenfield at $f\in J$, multiply by the cutoff of (18) and use the curl of the cut field and the divergence of its weighted counterpart. Thus the high Fourier coefficients of $\mathcal B$ applied to the cut field, above length $K$, have joint norm at most $10F/K$ times the field norm on the side-three cube. The restricted inverse images of the remaining modes span a common space in the cell of dimension at most $6(1+6K)^3$. By (18), the trace against the orthogonal complement of this space is at most $C(F)/K^2$, with the projection taken in the local energy norm. The argument uses just the fixed local coefficients, independent of the side or location. For the infinite operator use restrictions to still larger tori and the operator-norm comparison just proved on each finite orthonormal family in the complementary space. Taking the supremum gives the same upper bound. First fixing $K$, bounding the finite-dimensional trace difference by rank times the norm error and then increasing $K$ proves the assertion. The full local traces are uniformly bounded by (18) and its infinite-volume consequence.

On a reference cube of side $P$ centered at zero the fraction of conventional cells within $\sqrt P$ of the outer boundary tends to zero. Thus the normalized trace of the coupled torus differs by $o(1)$ from the normalized trace on the same cube for the infinite reference operator. The latter equals the normalized trace of the physical operator on the **preimage** of this cube by energy unitarity. These preimages are between the concentric physical cubes of sides $(1-o(1))P$ and $(1+o(1))P$. In fact $\sup_{|x|_\infty\le 2P}|\Phi(x)-x|=o(P)$ with a deterministic bound. The finitely many initial phase layers have bounded amplitudes, including the factor $A$ which is fixed here. The remaining layers have arbitrarily small summed derivative bound by (M7). The initial shift and flattening difference are bounded, and the uniform distortion already puts the preimage within this larger region. The same conclusion follows for boundary cubes with half-open conventions since the boundaries have measure zero. By positivity we may bracket these traces by the deterministic-cube traces. Their expectations after division by $P^3$ tend to the asserted mean by physical stationarity, tiling by unit cubes and the uniform local bound.

On the exceptional event of (CB1) use (9), bounded by $10^6 F^3 P^3$ for the relevant window. Its normalized cost divided by $V(I)$ is less than $1/n^2$ whenever $a\ge d/(2n)$ since $e^{-U^{1/3}}$ beats the factor $10^7 n F^3/d$. To get the upper bound on an open $I$ with $a\ge d/n$, use continuous filters supported inside $I$ tending up to its indicator. For the lower bound use such filters equal to one on increasing trimmed subintervals of length at least $d/(2n)$ and use (CB3) there. This proves (CA3). In particular the estimate concerns an averaged spectral measurement in the infinite medium. Neither an individual pure point measure nor the derivative of the averaged measure on an arbitrary tiny scale is equated to the vacuum law.

## 6. A compact preparation for the two media

Here is a more explicit comparison than a difference of moment bounds. It concerns propagation of **unfiltered** physical data. Work in physical coordinates in (1), with $T=W_e^{-1}D_{\rm op}$, $f=f'$, and $I=(f-d/2,f+d/2)$. Write
$$
       R=U^{5/4},\qquad w=A/n,\qquad n_c=\sqrt c .
$$
Thus $A\le U^{.56}\ll R$ and $w\ge U^{103/200}$. We use the electric displacement $\mathcal D$ and magnetic field $H$ as data. Take the plane-wave pulse $\Psi_0(0)=(H_0,E_0)$ in [(Y4)](packet.md), using $w$ above for its width and $n_c$ for the index. Explicitly at time zero
$$
       (H_0,E_0)=\frac{(e_3,e_2/n_c)}{\sqrt2}
                w^{-3/2}\phi(x/w)e^{-2\pi i n_c f x_1},
 \quad \phi(y)=\prod_{j=1}^3 (2/\sqrt3)\cos^2(\pi y_j/2)
                                             1_{\{|y_j|\le1\}} .
$$
Prepare
$$
   H_{\rm in}= i C E_0/f,\qquad
   \mathcal D_{\rm in}=-i C H_0/f,\qquad
   u_e=(H_{\rm in},\mathcal D_{\rm in}/e).
$$
This pair of initial fluxes is the same formula in **both** packings with no knowledge of particle positions. Both are compactly supported in the cube $X$ of radius $w$ at zero and divergence free. We use complex pulses, equivalently combined energies of their two real quadratures. The actual prepared energy norm differs from one by less than $10^{-12}$ since
$$
    \|u_e-\Psi_0(0)\|_e\le 2/(fw)+3D ,\qquad
            |\|\Psi_0(0)\|_e-1|\le2D .
$$
Indeed the constant coefficient plane-wave relations are exact except for an envelope derivative costing at most $1/(fw)$ per component by (Y4).

Let $Y$ be the radius-$w$ cube at $R e_1$. With the time convention of Y and the norm of the actual field we have:

* In the constant-bias comparison, except with probability at most $U^{-400}$,
$$
        \|Y e^{2\pi i n_c R T}u_e\|_e\ge 1-10^{-6}.                \tag{CB8}
$$
* In the designed law, with probability at least $.99$,
$$
   \sup_{t\in\mathbb R}
      \|1_{\{|x|_\infty>1000A\}}e^{2\pi i tT}u_e\|_e\le 10^{-6}.    \tag{CB9}
$$
Also, on the **same success events** for (CB8) and (CB9), respectively, in either law
$$
 \big\|e^{2\pi i tT}u_e-\Psi_0(t)\big\|_e\le10^{-6}
                           \quad(0\le t\le n_c A/500),             \tag{CB10}
$$
where $\Psi_0(t)$ translates the envelope of the pulse at speed $1/n_c$ along $e_1$ and multiplies its original carrier by $e^{2\pi i f t}$. Thus the measurement in the designed medium can include initial directed propagation through $n/500$ pulse radii and subsequent failure to escape beyond $1000 A$. In particular (CB9) applies to the remote receiver at all times. The ratio $R/A$ diverges with decreasing allowance. The guaranteed confinement radius in (CB9) is larger than the exponential tail length bound in (CA2) in the small-contrast limit.

For (CB8) use the simultaneous homogeneous event of Y, Section 1, at $c_{s_c}$, since that argument works for every constant bias. Repeat its translated-pulse calculation with this $w$. The first estimate in (Y6) is now $200/(f w^2)+10^6 U^{-5}$ by (Y5), since $1/w^2$ had been replaced there by $1/R$. The second estimate is unchanged. All supports lie within the tested cube for the full path. In the integrated error we have
$$
               R/(f w^2)\le U^{5/4-2/5-206/200}
                              =U^{-.18}.
$$
Thus $2\pi n_c R$ times the residual is below $10^{-12}$. No filter step is needed. The initial and final corrections in (Y6) and the norm estimates above prove (CB8).

For (CB9) require the uniform initial phase $\Phi_0(0)$ to lie in a core with clearance $3w$ from its faces, and an additional clearance $A/400$ from its forward face perpendicular to $e_1$. The probability is $(L-6w)^2(L-6w-A/400)/A^3>.992$ by (CA1) and $n\ge10000$. The core lies in the reference block containing its center, and the phase images of all points in $X$ and its translates through distance $A/500$, enlarged by one in physical length, still lie in this core. Indeed the increment distortion is at most $12 U^{-400}$ times the Euclidean distance, which is less than $w/2$ in absolute error over these sets. Use the same raw inputs as for a homogeneous packing with constant $s_c$. The actual and homogeneous materials coincide on this path of cubes enlarged by $1/2$, since visibility at any contributing parent uses anchors at distance $<1/2$. The homogeneous event just used for (CB8) fails with probability at most $U^{-400}$. This proves (CB10) as well by exactly the same residual argument up through the indicated time, using the mesoscopic corrections on every cube meeting the path. The argument uses only local material agreement on these cubes. In the first equation the potential of (Y3) may extend beyond them but sees the same unit magnetic permeability everywhere. In the second equation only its curl enters, supported on the mesoscopic cubes. On its intersection with the phase event the two local tests required for the corrections of Section 1 hold in physical coordinates on every mesoscopic cube meeting the initial support. Use the **whole-space** potential of (Y3) and frequency $f$. The envelope in this section also satisfies $\|\nabla(w^{-3/2}\phi(\cdot/w))\|\le4/w$. Exactly as in (CB2), the corrected field has operator residual $\le 10/w$ and is within $2D+100Fl$ of $\Psi_0(0)$. The potential can extend outside the initial support. Only its curl and its norm enter the argument, and it is the magnetic correction in a medium with unit permeability. Consequently
$$
           \|1_{I^c}(T)u_e\|_e\le
           2/(fw)+5D+100Fl+20/(dw)<10^{-10}.
$$
The inequality uses $d w\ge 2^{100} n^9$. Finally sum (CA2) over all unit cells meeting $X$ and all unit cells meeting the exterior in (CB9). This bounds the expected squared supremum of the filtered transfer norm by Cauchy–Schwarz on the blocks. It is at most
$$
     (3A)^3\sum_{j\ge 900A} (24j^2+2)e^{-dj/2^{50}}<U^{-100},
$$
by keeping half the exponent and summing the other half as a geometric series with quadratic weights, using $d\ge U^{-1}$. Markov bounds the probability of filtered transfer norm exceeding $10^{-9}$ by $10^{18}U^{-100}$. On the remaining event add the conserved complementary norm and take the union bound to obtain (CB9).

This comparison uses no temporal decay of total energy. It tests the difference of two laws that have the same lower-order structural observations, not a claim about the asymptotic spectral type in the homogeneous law. The explicit earlier [Y](packet.md) comparison also remains available in its original setting.
