# Inputs to the thermal comparison

The proof is divided into a lattice implication and an audit of the hypotheses of that implication. This file specifies exactly what information is passed between the two. The citations below name declarations in the [NERV-WMY source archive, release beta-v1](https://github.com/NERV-WMY/ising-cubic-critical-lean/releases/tag/beta-v1) of December 19, 2026. They include work of Chang, Liu, Ma and Xu. See [audit](cert/README.md) for the reconstruction and translation. Unless indicated, the notation here is mathematical notation for the specified parts of the declarations, with constants enlarged.

In this file and [the cooling argument](cooling.md), distance on the lattice is in max norm. The critical axial pair is $g_r=G_{\beta_c}(r e_1)$. Fix a central unit bond $b$ with initial endpoint zero, and write $B_b$ for the product of its spins. For $r\ge2$ put
\[
 d_r=\langle B_b\mid \sigma_{\partial Q_r}=+\rangle_{\beta_c}
             -\langle B_b\rangle_{\beta_c},\qquad v_r=r^3d_r,\qquad U_r=r^3g_r.
\]
Here $\partial Q_r$ is the layer at integer radius $r$, and $d_1=1$ by convention. The first term uses the critical interactions of the cube with its shell fixed plus. The second is the free exhaustion value. Translation and coordinate permutation or reflection may be used for the bond and its initial endpoint. Write $m_+(\beta)$ for the infinite-volume plus spontaneous magnetization.

## The lattice statements

**Computer-assisted (certified) inputs, with mathematical interpretation proved in the audit.** Only the following parts of the results are required.

**A1. Rates of change at criticality.** The sequence $d_r$ is positive, nonincreasing for $r\ge1$, and for some $\ell>1$,
\[
             v_s\le C(s/r)^\ell v_r\qquad (1\le s\le r).
\]
For the spin the cooling argument requires only
\[
 c(s/r)^{q_+}\le g_r/g_s\le C(s/r)^{q_-},\qquad
 q_-=1,\quad 1<q_+<2 . \tag{A1}
\]
This follows from (P2) of [profiles.md](profiles.md), using only section P1 there. Alternatively item 88 of [the certificate](cert/README.md) gives the lower ratio bound, by squaring the comparison for $m$ with an exponent less than one. Increase the resulting exponent to some $q_+\in(1,2)$ if necessary. This gives $\chi_r\asymp r^3g_r$ by summing shells with axial comparison. The sliding bound in (P1) now gives the other ratio bound. In particular each of $d,g,v,U$ is comparable at any two radii with ratio in a fixed compact subset of $(0,\infty)$. For $d$ use its monotonicity in one direction and the growth of $v$ in the other.

**Stronger form used for the quantitative results.** The independent proofs in [onesided.md](onesided.md) and [sharper.md](sharper.md) give (A1) with
\[
   q_-=p_-=1+10^{-11},\qquad q_+=p_+=3/2-10^{-9}.\tag{A1+}
\]
Section C of the proof and the existence of the three exponents do not require these stronger values.

**A2. Small changes of interactions.** For constants $\eta_0>0,C<\infty$, let all couplings differ in absolute value from $\beta_c$ by at most $\eta_0/v_R$. For every $1\le j\le R$ in a cube $Q_j(z)$ and every boundary assignment on its shell, let $\langle\,\cdot\,\rangle^\sigma$ denote expectation over the strict interior. Only couplings in this cube matter. At the centre and a unit bond $b$ based there,
\[
 \begin{split}
 |\langle \sigma_z\rangle^\sigma|&\le C\sqrt{g_j},\\
 |\langle B_b\rangle^\sigma-\langle B_b\rangle^\tau|&\le C d_j,\\
 \sum_{e\subset Q_{\lfloor j/2\rfloor}(z)}
 \left|\operatorname{Cov}^\sigma(B_b,B_e)
       -\operatorname{Cov}^\tau(B_b,B_e)\right|
          &\le C d_j v_j
 \end{split} \tag{A2}
\]
for any two assignments $\sigma,\tau$. The sum runs over unoriented nearest-neighbour bonds. This is a consequence of the inhomogeneous window theorem, including its oscillation estimate. Even the homogeneous zero-field change will be estimated by using nonuniform couplings in (A2).

**A3. Transmission in a critical annulus.** Let a finite zero-field ferromagnetic graph contain an open annulus of the cubic lattice with critical interactions between its sites, of inner radius $l=2^k$ and outer radius $2^f l$, about $z$. No edge skips a layer of the open annulus. More precisely, a height function on the graph takes the value $\|x-z\|_\infty$ at the sites of the annulus, which are exactly the sites of intermediate heights. For every intermediate integer $s$ no edge joins a height below $s$ to a height above $s$. The graph and the couplings on either end are arbitrary. There are fixed integers $e\ge1$, $f\ge 2e+5$ and $k_0$ for which, for all $k\ge k_0$, the following holds. Take $b$ a pair at heights $\le l$, $p,q$ at heights $\ge2^f l$. Put
\[
 \begin{split}
 D_b&=T_F(b;\partial Q_{2^e l}(z)),\\
 T&=T_F(p,q;\partial Q_{2^{f-e}l}(z)),\\
 b_*&=\{z-(w,w,w),z+(w,w,w)\},\qquad w=2^{f-e-2}l.
 \end{split}
\]
Use $T_F$ from [fk.md](fk.md) with the two entries of a pair as its first two site arguments. The two comparisons needed are
\[
 \begin{split}
 \operatorname{Cov}_F(B_b,\sigma_p\sigma_q)&\asymp D_b T,\\
 \operatorname{Cov}_F(B_{b_*},\sigma_p\sigma_q)&\asymp g_{2^f l}\, T.
 \end{split} \tag{A3}
\]
Bounds in both directions have uniform multiplicative constants and include the zero case.

**A4. Local comparisons.** For a fixed $K\ge1$, suppose $Q_{Ks}(z)$ is present with all its ordinary critical internal bonds in the graph, and exterior attachments only at its boundary. Let $p,q,y$ be exterior sites and $u\in Q_s(z)$, $s\ge1$. The following hold with uniform constants,
\[
 \begin{split}
 G_F(p,u)&\asymp G_F(p,z),\\
 m_F(p\mid Q_s(z))&\le C G_F(p,z)/\sqrt{g_s},\\
 \operatorname{Cov}_F(\sigma_p\sigma_q,\sigma_z\sigma_y)
    &\le C\operatorname{Cov}_F(\sigma_p\sigma_q,\sigma_u\sigma_y).
 \end{split} \tag{A4}
\]
We can use a common integer $K$ by requiring the larger intact cube. We will only use cubes strictly inside ordinary lattice charts with space to spare.

**A5. Ordered window.** For some $\eta_1>0$ and each fixed $0<\epsilon\le\eta_1$,
\[
          m_+(\beta_c+\epsilon/v_{2^k})^2\asymp_\epsilon g_{2^k}
           \qquad(k\to\infty). \tag{A5}
\]
In particular constants need not be uniform as $\epsilon\downarrow0$.

**A6. Critical limits and annulus comparison.** The ratio $g_{2r}/g_r$ tends to a positive limit. Put $Y_a=\sigma_{(a,a,a)}$. For $r=2^k,b=2^j$ define the dimensionless covariance
\[
 L_{k,j}=\frac{\operatorname{Cov}_{\beta_c}(Y_0Y_{2br},Y_{(b-1)r}Y_{(b+1)r})}
                    {g_r g_{br}}.
\]
For every fixed sufficiently large integer $j$, $L_{k,j}$ has a finite limit as $k\to\infty$. There is a constant $C\ge1$ independent of $j$ such that for each such $j$ and all $k\ge k_0(j)$,
\[
 C^{-1}8^j L_{k,j}\le \frac{v_{2^{k+j}}}{v_{2^k}}\le C8^j L_{k,j}. \tag{A6}
\]
The quantifiers, including the dependence of the minimum $k$ on $j$, are essential. One only needs the diagonal second and fourth moments in the separated-lattice limits, since $g_{br}/g_r$ has a positive limit for fixed $j$ by multiplying $j$ successive ratios.

## Where these statements enter

**Proved as an implication.** The disordered-side comparison in [cooling.md](cooling.md) requires A1–A4 and the Ising inequalities detailed separately. It uses neither A5 nor A6. It is meaningful if the critical profiles oscillate. A5 compares the magnetic observable on the opposite side of the transition. A6 will make the logarithmic exponents exist. Thus a weaker version of the limit input, compared with convergence of all moments to a conformal field, is sufficient. No assumption about finite-volume conformal invariance, isolated even eigenvalues, or amplitudes tending to nonzero constants at criticality is needed here.


## A7. Extra input for [response.md](response.md)

**Computer-assisted (certified).** In the setting of (A2), take the free Gibbs measure on the **closed** $Q_j(z)$ with the allowed internal couplings and no external field. For $1\le a<j$ with $j\ge B a$, let $F,H$ be indicators of prescribed spin assignments up to global reversal on $\partial Q_a(z)$, $\partial Q_j(z)$ respectively. Then
\[
   |\operatorname{Cov}(F,H)|\le B(a/j)^k \langle F\rangle\langle H\rangle
                         \quad\text{for some }k>1. \tag{A7}
\]
The proof of logarithmic existence does not use this extra mixing estimate. Later applications include bounds on thermal derivatives and the regular variation supplement. The shell assignments need not be constant.

