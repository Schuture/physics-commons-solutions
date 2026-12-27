# 19. Coherent peak and attenuation time for full Maxwell waves

**Proved.** We extend the scaling result of Sections 16–18 to the vector equation. In this part we use a cubically symmetric choice of the clusters, to make the static effective tensor scalar. There are two transverse polarizations in three dimensions and one in the planar vector problem. The result is for every direction in both dimensions. The proximity of the two dispersion branches in three dimensions is allowed to vary relative to the linewidth.

## 19.1 Law and statement

Let $d=2,3$, let $G$ be the finite group of signed permutations of the $d$ axes, and use the families
$$
 (u,v)=(R u_i,R v_i),\quad R\in G,\quad
 u_1=(1,2,\ldots,d),\quad u_2=(d+1,d+2,\ldots,2d),
 \quad v_1=e_1,\quad v_2=e_1+e_2 .
 \tag{19.1}
$$
Each has an independent label $A_{u,v,j}$ in each cell, uniform on $[a,2a]$. Take either of the following laws.

* In the simpler version use (8.1) with the offsets $\sqrt a\,u+(c_{u,v,j}\pm A_{u,v,j})v$ relative to the cube midpoint. Compute the centers along the separate $v$-lines by (1.2).
* For absolutely continuous centered diffraction, take exactly Sections 14–15 with raw cluster offsets $\sqrt a\,u\pm A_{u,v,j}v$ in (14.3). Use the same common correction (14.4) and final map (14.11).

Use the independent uniform origin as before and the same radius $r=a^{1+1/(2d)}$. Each offset vector $u$ occurs only once, the sum of the $u$'s is zero, distinct family centers are separated by order $\sqrt a$, and all family directions in Section 8 are still present. Thus the gap proofs, the no-period property, and the bounds and conclusions of Sections 8–13 and 15.2 apply after changing constants for the fixed finite number of families. For the first law one can recognize pairs by their short distances and equal pair lengths almost surely never occur, by the continuous independent labels. Use $K=1/\sqrt 2$ there. For the second law use a sufficiently small fixed $K$ as in Section 15.2. Take $a$ sufficiently small in either case. The conclusions below hold at **any** fixed $\lambda>-1$, $\lambda\ne0$, with smallness thresholds allowed to depend on the contrast.

Both laws, even anchored relative to the cube midpoint, are invariant in distribution under $G$. In the first law the map permutes all the directed line constructions. In the second law each coordinate in (14.2) transforms under a sign change by reflecting its site indices and sending $\phi$ to $\pi-\phi$ in that coordinate. The joint phase law and the product jitter law have the required symmetries. Equations (14.4) and (14.11) are equivariant since the cutoff is a product of identical even functions, the indices in (14.4) sum to vector contractions, and the torus gradient and Laplacian transform accordingly. Use uniqueness or the iterations from zero. In particular the static tensor $H=\mathbf1+C_0$ of Section 11 is
$$
             H=m^2\mathbf1,\qquad m^2=1+O(f)>0,\qquad f=|B_r|.
$$
Indeed it commutes with all sign changes and permutations. Its norm difference from identity is $O(f)$ by (11.3) and (9.8) for constant input. Here $m^2$ is the static permittivity, which differs in general from the phase average in Section 16.

For the matrices $M_l$ in (12.5), using all individual input types $l$ at a site, set
$$
    \alpha_*=\frac1d\sum_l\mathbb E\operatorname{tr}(M_l^*M_l)>0,\qquad
    c_{\rm M}=\frac{\pi s_d}{2(2\pi)^d}\,\frac{d-1}{d}\,m^{-4}\alpha_* .
 \tag{19.2}
$$
They are real symmetric, since (12.9) gives $d(i,j)=-d(j,i)=d(i,j)^*$ at zero and all static data are real. The same argument for (12.9) applies to resampling any of the auxiliary inputs, which obey the same summable change bounds. Positivity in (19.2) follows from (12.13) or its Section 15.2 version. We will derive the angular and mass factors.

Use $p=\kappa n$, $|n|=1$, $T(n)=\mathbf1-nn^T$, and the compressed matrix $G_p(z)$ in (11.1). Put now
$$
             t=\kappa^2,\qquad \Gamma=t^2\kappa^{d-2}=\kappa^{d+2}.
$$
Write $\mathcal A_p(s)$ for the matrix on $n^\perp$ of the transmitted-in-time coherent field, more explicitly
$$
       b^*\mathcal A_p(s)e=\langle w^{-1}b,e^{-is\sqrt{H_p}}e\rangle_w,
                          \qquad b,e\perp n ,
 \tag{19.3}
$$
with $H_p$ from (8.3). There is a divergence-free physical interpretation. One may project the initial electric field $e$ off the kernel of $H_p$ in the weighted space, imposing the displacement constraint $(D+p)\cdot w F=0$. Indeed for $0<\kappa<1$ the zero subspace consists of the longitudinal fields by the translation representation, and $w^{-1}b=H_p b/\kappa^2$ is orthogonal to the kernel. The projection changes neither the initial transverse mean nor (19.3). One may use the cosine evolution for zero initial velocity. The positive-frequency convention in (19.3) separates the two signs of the wave frequency.

There exist real centers $E_{*,j}=\kappa^2/m^2+o(\kappa^2)$ and an orthonormal basis $e_j=e_j(\kappa,n)$ of $n^\perp$, $1\le j\le d-1$, specified in Sections 19.4 and 23, such that
$$
 \begin{split}
 \Gamma G_p(E_{*,j}+\Gamma\zeta)e_j
       &= -\frac{e_j}{m^2\zeta+i c_{\rm M}}+o(1),
                                   \quad \operatorname{Im}\zeta>0
                       \quad\text{after transverse projection},\\
 \mathcal A_p(s)e_j
       &=e^{-is\sqrt{E_{*,j}}}
                 \left[e^{-(c_{\rm M}/m^2)|T|}e_j+o(1)\right],
                    \quad s=\frac{2\kappa}{m\Gamma}\, T .
 \end{split}
 \tag{19.4}
$$
Thus in operator norm, uniformly for bounded $T$,
$$
     \boxed{\displaystyle
      \lim_{\kappa\to0}\left\|\mathcal A_{\kappa n}
                     \left(\frac{2\kappa T}{m\Gamma}\right)\right\|
                   = e^{-(c_{\rm M}/m^2)|T|}.}
 \tag{19.5}
$$
The amplitude attenuation scale in inverse physical time is the strictly positive coefficient $c_{\rm M}/(2m)$ times $\kappa^{d+1}$. As in (16.3) this is a kinetic limit. For example at the fixed scaled time $(m^2/c_{\rm M})\log 3$, for every sufficiently small nonzero $\kappa$ the infinite-volume coherent amplitude has fallen below half for **every** transverse input of unit amplitude.

The rest of the proof treats the nonperturbative longitudinal response, the correlations of the resulting operator, then the branch and radial estimates in the graph argument. We use the base-law notation $I$, $w$, $Z_0$, $F_0$ and $C_0$ from Sections 11–12.

## 19.2 Exact high inverse

Now set $z=\kappa^2\rho$, $|\rho-1|<1/3$. Choose the cutoff $\chi(u)$ in Section 16.2 with larger fixed radii $L,2L$ instead of $2,3$, with $L$ sufficiently large depending only on $\lambda$, and $X=\chi((D+p)/\kappa)$. Put
$$
 \begin{split}
 A_z(q)&=|q|^2 T(\hat q)-z\mathbf1,\qquad \hat q=q/|q|,\\
 K_\rho(u)&=(1-\chi(u)^2)
       \left[\Pi(u)-\frac{\rho}{|u|^2-\rho}\,T(\hat u)\right],
                 \qquad K(q)=K_\rho(q/\kappa),
 \end{split}
 \tag{19.6}
$$
with zero for $K_\rho$ in the removed region and the polynomial convention for $A_z$ at zero. Thus $K=-z(1-X^2)A_z^{-1}$ at physical frequencies. This multiplier is even and symmetric, analytic on the disk in $\rho$. It differs from the nonnegative contraction $(1-\chi^2)\Pi$ by at most $C L^{-2}$. By compression to the occupied subspace as in (11.3), the inverse of $\mathbf1+\lambda K I$ is bounded uniformly for large enough $L$, both for the physical multiplier and the stationary multiplier at any real momentum. Only a fixed perturbation smaller than $\min(1,1+\lambda)$ on the compressed space is needed.

In stationary expressions use $D+p$ as the argument of the physical multipliers. The exact elimination (16.5) with $B=\lambda z I$ becomes
$$
 \begin{split}
  G_p(z)&=P_0(A_z-U)^{-1} P_0,\qquad U=t X \mathcal L X,\\
  \mathcal L&=\rho\lambda I(\mathbf1+\lambda K I)^{-1}
       =\rho\lambda I(\mathbf1+\lambda I K I)^{-1} I .
 \end{split}
 \tag{19.7}
$$
There is no high expansion truncated at a finite number of interactions in this formula. Since $\|I X\|\le C\sqrt f$ by Section 9.1 for $2L\kappa\le1$, $\|U\|\le C t f$. On a smaller disk $\|\partial_z U\|\le C f$ by analyticity. The operator has adjoint symmetry, using the second expression in (19.7). Hence for small $a$ the exact inverse is bounded by $2/\operatorname{Im}z$ upstairs. All definitions with derivatives below can use $|\rho-1|<1/4$, restricting further when necessary.

## 19.3 Mean response

For an input plane at momentum $q=\kappa u$ use the stationary matrix field
$$
        F^\kappa_u=(\mathbf1+\lambda K(D+\kappa u) I)^{-1}\mathbf1,
        \qquad C^\kappa_u=P_0\lambda I F^\kappa_u,
        \qquad D_\rho(u)=(\mathbf1+K_\rho(u) C_0)^{-1}.
 \tag{19.8}
$$
The final identity on the right of the first formula denotes constant columns. We suppress $\rho$ on $F^\kappa,C^\kappa$. As in Section 16.3 the mean part of $U$ acts between the cutoffs by
$$
       \mu(q,z)=z\chi(u)^2 C^\kappa_u .
 \tag{19.9}
$$
The physical-kernel justification for this assertion is given in Section 20. The coefficient $C^\kappa_u$ has norm $\le C f$ by compression, and has adjoint symmetry under complex conjugation of $\rho$ by (19.7). We will use, for $|u|\le 2L$,
$$
       F^\kappa_u= F_0 D_\rho(u)+O(\sqrt\kappa)
                  \quad\text{in stationary }L^2,\qquad
       C^\kappa_u= C_0 D_\rho(u)+O(\sqrt\kappa).
 \tag{19.10}
$$
This includes each fixed number of derivatives in $u$ and on smaller disks in $\rho$.

To verify insert the approximation in (19.8). Use $F_0=\mathbf1-\Pi(D) Z_0$, $P_0 Z_0=C_0$, $\Pi(0)=0$. The constant contribution of $K(D+\kappa u)$ on $Z_0$ is $K_\rho(u)C_0$. It cancels exactly in the residual by the formula for $D_\rho$. The only remaining discrepancy is the difference of $K(D+\kappa u)$ and $\Pi(D)$ applied to the centered $Z_0$, times $D_\rho$. For $|D|\ge\sqrt\kappa$ this multiplier difference and its scaled $u$ derivatives are $O(\sqrt\kappa)$, by (19.6). For $0<|D|<\sqrt\kappa$ it and the derivatives are bounded, and the norm of the source in this ball is $O(\kappa^{d/4})$ by (12.6), which bounds the spectral density of the full centered $Z_0$ near zero. The residual is therefore $O(\sqrt\kappa)$. Apply the bounded inverse and its uniformly bounded $u$ derivatives (differentiate the inverse using the bounded derivatives of the symbol). The complex disk bounds give the stated $\rho$ derivatives. This proves (19.10). In the whole inner region $\chi=1$, $D_\rho=\mathbf1$. In particular the limit of the mean there is independent of $\rho$ after division by $z$.

## 19.4 Real reference frequencies

At the incoming $p=\kappa n$ the Hermitian matrix for real $\rho$ is
$$
       \kappa^{-2}(A_z(p)-\mu(p,z))
            = T(n)-\rho m^2\mathbf1+O(\sqrt\kappa)
 \tag{19.11}
$$
in $C^1$ of $\rho$ by (19.10). Since $m^2=1+O(f)$, the relevant $\rho$ are within the chosen disk for sufficiently small $a$. Each of the $d-1$ transverse ordered eigenvalues has a unique zero $\rho_{0,j}=m^{-2}+O(\sqrt\kappa)$, counting coincident zeros with multiplicity. This follows by the Rayleigh quotient characterization for finite Hermitian matrices and the derivative bound $-m^2\mathbf1+O(\sqrt\kappa)$. The remaining eigenvalue is separated from zero. Choose unit kernel vectors at the roots, orthonormal at coincident roots. Their longitudinal components are $O(\sqrt\kappa)$. At distinct roots they are orthogonal up to $O(\sqrt\kappa)$, even with very small splitting, by pairing the difference quotient of (19.11) between the two vectors. Project them to $n^\perp$ and orthonormalize, changing them by $O(\sqrt\kappa)$, to get $e_j$. Write $E_{0,j}=\kappa^2\rho_{0,j}$. Section 23 specifies the final real shift of order $\Gamma$.

**Numerical.** [The vector checks](../data/check_linewidth.txt) include symmetry orbits, direct high elimination on a finite Maxwell symbol and the positive weights for the cross spectral measure.
