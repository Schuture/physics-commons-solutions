# Even–odd harmonic phase relations can reverse without a band inversion (PC-008436)

**Partial result.** A relative sign reversal of the even and odd harmonics can occur *within* either topological sector of the two-dimensional models below. The band gap stays open and the crystal lacks inversion symmetry throughout the deformation. Consequently no classifier can both detect this reversal on the illustrated pairs and remain unchanged under every such deformation. Relations insensitive to the reversal remain open.

There are two distinct comparisons here. Sections 2 and 3.1 connect **spatial inversion partners in the same phase**. Section 3.3 compares **different topological phases**. Refining the Brillouin-zone integral removes the apparent exceptions at harmonics 10 and 12 in the second comparison. The exact sign rule follows from the first comparison.

## 1. Statement and scope

Use the same drive, detection polarization $\hat{\mathbf e}$ and time origin at both endpoints. Write $T=2\pi/\omega$, $\mathbf E=-\partial_t\mathbf A$, $j=\hat{\mathbf e}\cdot\mathbf j$ and
$$
 J_n=T^{-1}\int_0^T j(t)e^{in\omega t}\,dt,\qquad
 E_n=-in\omega J_n,\qquad \varphi_n=\arg E_n\pmod{2\pi}.
$$
A phase requires $E_n\ne0$. For the sinusoidal drives we set $t=0$ at the positive maximum of the driving electric field along its major axis, so its fundamental has zero phase. For numerical differences $W(x)=[(x+\pi)\bmod 2\pi]-\pi$ takes values in $[-\pi,\pi)$. Any change of the phase reference common to the two runs at a given order cancels in their difference.

A candidate discrete relation assigns a label $F(\{\varphi_n\}_{n\in S})$ to a finite set of orders $S$. The problem requires the label to be unchanged under every gap-preserving material deformation and every allowed change of drive strength or ellipticity, and to change at the band inversion. A false positive at fixed drive already violates that requirement.

Consider clean, noninteracting tight-binding models with uniform Peierls coupling in the physical orbital-position basis and the instantaneous-band relaxation of Sec. 2.2. The result applies to classes containing the following paths, including both signs of the sublattice potential.

- **Haldane, class A.** The honeycomb model of Sec. 2.1 allows a staggered potential $\Delta$, sublattice-dependent real second-neighbor hopping $\gamma$, and nearest-neighbor hoppings $(t_a,t_1,t_1)$. We construct one path in $C=-1$ and one in $C=0$.
- **Kane–Mele, class AII with conserved $s_z$.** The two time-reversed spin blocks have $\Delta=\lambda_v$, opposite intrinsic spin-orbit hoppings and no Rashba term. We construct one path in $\mathbb Z_2=1$ and one in $\mathbb Z_2=0$. Both 2D paths in the topological sectors preserve $C_3$. The trivial paths allow anisotropy.
- **Rice–Mele.** This 1D illustration allows inversion-symmetric intermediate points. It has no protected distinction here between the two signs of the staggered potential.

### Main Result

1. **Theorem 1 (spatial inversion partners).** Each path has a positive lower bound on its direct and indirect gaps, and connects $H_0$ to $H_1(\mathbf k)=U_{\mathcal I}H_0(-\mathbf k)U_{\mathcal I}^\dagger$, with $U_{\mathcal I}=\sigma_x$ in each block. The two-dimensional paths preserve the indicated invariant and break spatial inversion everywhere. For any half-cycle-antisymmetric drive $\mathbf A(t+T/2)=-\mathbf A(t)$ with a unique $T$-periodic response,
   $$
   E_n(H_1)=(-1)^{n+1}E_n(H_0),\qquad n\ge1 .
   $$
   Thus the even orders shift by $\pi$ and the odd ones retain their phases wherever defined. This holds at arbitrary strength, ellipticity and fixed detection polarization under the stated hypotheses. The finite-pulse identity with the field reversed is given separately in Sec. 2.2.
2. **Corollary for inter-order relations.** A half-cycle delay adds $n\pi$ to each phase. The theorem adds $(n+1)\pi$. Their difference is a common $\pi$. Hence both operations have the same effect on any relation $F$ invariant under $\varphi_n\mapsto\varphi_n+\alpha$ for all selected $n$. In particular, every even–odd difference shifts by $\pi$. For integer $c_n$ with $\sum_n c_n=0$, $\sum_n c_n\varphi_n$ shifts by $\pi$ modulo $2\pi$ when $\sum_n nc_n$ is odd. A classifier required to give different labels under this flip on a measurable endpoint pair would contradict constancy along the gapped path. This includes distinguishing in-phase from antiphase when that distinction flips on the pair. If a harmonic vanishes along the path, a rule undefined there already fails the requirement to work for every member. We make no inference about a rule required to work only on a restricted domain that excludes such paths.
3. **Changing the drive at fixed Hamiltonian.** In the topological Kane–Mele example of Sec. 3.4, changing the field scale from 1.50 to 7.18 MV/cm at zero ellipticity changes $\varphi_2-\varphi_1$ by about $+1.54$ rad and $\varphi_4-\varphi_3$ by $-0.40$ rad. Changing the ellipticity from 0 to 0.6 at 7.18 MV/cm gives $+1.94$ and $-1.32$ rad, respectively, on the $96^2$ mesh. These are numerical examples of drive dependence.
4. **Kane–Mele band inversion (numerical).** In both cuts of Sec. 3.3 the shifts of orders $1$–$12$ lie closer, modulo $2\pi$, to $(n+1)\pi$ than to $n\pi$. Orders 10 and 12 shift by $+3.095$ and $+3.033$ rad when varying $\lambda_v$, and by $+2.297$ and $+2.161$ rad when varying $\lambda_{SO}$ at fixed $\lambda_v$. The apparent return toward zero on the $54^2$ mesh was a quadrature artifact. The residuals depend on order and on how the transition is crossed. The continuous-wave (CW) phases do not determine the first-principles emission times of finite pulses.

[Qian et al., Fig. 5](https://arxiv.org/pdf/2106.14263#page=11) already found a reversal in the preference for emission during one half-cycle, their “tropism”, at $\lambda_v=0$ inside the topological phase. Their cut goes through an inversion-symmetric crystal. The paths below avoid that symmetry in 2D, including in the trivial sector, and give an identity for complex harmonic fields. This addresses one of the ambiguities in identifying topology from optical signatures discussed by [Neufeld et al.](https://arxiv.org/abs/2303.17300).

## 2. Models and proof of Theorem 1

### 2.1 Bloch convention and Hamiltonians

The basis includes the phase $e^{i\mathbf k\cdot(\mathbf R+\mathbf r_\alpha)}$ for an orbital at $\mathbf R+\mathbf r_\alpha$. With $\hbar=|e|=1$ the driven momentum is $\mathbf k_c=\mathbf k+\mathbf A(t)$ and we use $\mathbf v=\nabla_{\mathbf k}H$ for the current operator, up to a common charge factor. For reciprocal $\mathbf G$,
$$
 H(\mathbf k+\mathbf G)=D_{\mathbf G}H(\mathbf k)D_{\mathbf G}^\dagger,\qquad
 (D_{\mathbf G})_{\alpha\alpha}=e^{-i\mathbf G\cdot\mathbf r_\alpha}.
$$
This follows from the bond phases in $H_{AB}=d_x-i d_y$. Each block is $\mathbf d\cdot\boldsymbol\sigma$ with no scalar term. Its energies are $\pm|\mathbf d|$ at each momentum, so the minimum direct and indirect gaps coincide, including for the combined spin blocks at half filling.

**Chain.** Set the lattice constant to 1 and $r_A=-1/4$, $r_B=1/4$. The Rice–Mele Hamiltonian has
$$
 H_{AB}(k)=t_1 e^{ik/2}+t_2 e^{-ik/2},\qquad d_z=m .
$$
Inversion is broken when both $m\ne0$ and $t_1\ne t_2$.

**Honeycomb.** Take $\mathbf a_{1,2}=a_0(\pm1/2,\sqrt3/2)$,
$\boldsymbol\delta_1=(0,a_0/\sqrt3)$, $\mathbf r_{A,B}=\mp\boldsymbol\delta_1/2$,
$\boldsymbol\delta_{2,3}=\boldsymbol\delta_1-\mathbf a_{1,2}$ and $(\mathbf b_1,\mathbf b_2,\mathbf b_3)=(\mathbf a_1-\mathbf a_2,-\mathbf a_1,\mathbf a_2)$. Write $c+is=\sum_j e^{i\mathbf k\cdot\mathbf b_j}$. For Haldane hopping phase $\pi/2$,
$$
 H_{AB}=t_a e^{i\mathbf k\cdot\boldsymbol\delta_1}
       +t_1\left(e^{i\mathbf k\cdot\boldsymbol\delta_2}+e^{i\mathbf k\cdot\boldsymbol\delta_3}\right),
 \qquad d_z=\Delta+\gamma c-2t_2s .
$$
Thus the real second-neighbor hoppings on the two sublattices differ by $\gamma$ (values $\pm\gamma/2$).

For **Kane–Mele**, take the direct sum of two such blocks with $t_2=+\lambda_{SO}$ (called up here) and $-\lambda_{SO}$ (down) and $\Delta=\lambda_v$. Time reversal $i s_y\mathcal K$ interchanges them since $c$ is even and $s$ odd. With $u=a_0 k_x/2$ and $v=\sqrt3 a_0 k_y/2$, $s=\sin(2u)-2\sin u\cos v$. Removing the basis phase $e^{i\mathbf k\cdot\boldsymbol\delta_1}$ gives $H_{AB}=t_a+2t_1\cos u\,e^{-iv}$. At $t_a=t_1$ and $\gamma=0$ this is the block pair of [Qian et al., Eqs. (5)–(6)](https://arxiv.org/pdf/2106.14263#page=6), up to the ordering of the two spins. The dynamics below retains the orbital positions.

### 2.2 From spatial inversion to a relative sign

Let $\lambda=(\Delta,\gamma)$ in 2D or $\lambda=m$ in 1D. The off-diagonal entry obeys $H_{AB}(-\mathbf k)^*=H_{AB}(\mathbf k)$, and $d_z(-\mathbf k;+\lambda)=-d_z(\mathbf k;-\lambda)$. Thus $\sigma_x H(-\mathbf k;+\lambda)\sigma_x=H(\mathbf k;-\lambda)$. For $R_x=\operatorname{diag}(1,-1,-1)$ and $\mathbf g_\mu=\partial_{k_\mu}\mathbf d$ this says
$$
 \mathbf d(\mathbf k;-\lambda)=R_x\mathbf d(-\mathbf k;+\lambda),\qquad
 \mathbf g_\mu(\mathbf k;-\lambda)=-R_x\mathbf g_\mu(-\mathbf k;+\lambda).
$$
Use $\rho=(I+\mathbf s\cdot\boldsymbol\sigma)/2$. The optical Bloch equation with instantaneous-band relaxation is
$$
 \dot{\mathbf s}=2\mathbf d\times\mathbf s
 -(\mathbf s_\parallel+\hat{\mathbf d})/T_1-\mathbf s_\perp/T_2,\qquad
 \mathbf s_\parallel=(\mathbf s\cdot\hat{\mathbf d})\hat{\mathbf d},\quad
 \mathbf s_\perp=\mathbf s-\mathbf s_\parallel ,
$$
where $\hat{\mathbf d}=\mathbf d/|\mathbf d|$ at $\mathbf k_c$. An infinite time means zero rate. Because $R_x$ is a proper rotation, it preserves the cross product and takes both projections and the filled-valence state $-\hat{\mathbf d}$ into their partners. Since $-\mathbf k-\mathbf A=-\mathbf k_c$, uniqueness for the initial-value problem gives
$$
 \mathbf s(\mathbf k,t;-\lambda,\mathbf A)
 =R_x\mathbf s(-\mathbf k,t;+\lambda,-\mathbf A).
$$
The integrand $\mathbf s\cdot\mathbf g_\mu=\operatorname{tr}(\rho v_\mu)$ is reciprocal-periodic by cancellation of the constant boundary twists $D_{\mathbf G}$. Average over the Brillouin zone (BZ), changing $\mathbf k$ to $-\mathbf k$, to get
$$
 \mathbf j(t;-\lambda,\mathbf A)=-\mathbf j(t;+\lambda,-\mathbf A). \tag{1}
$$
This also holds on an inversion-paired grid, block by block, and therefore for the summed current. It explains how a coarse grid can pass a symmetry test even when individual fields and comparisons between unrelated Hamiltonians have yet to converge.

**CW drive.** Differences between two solutions at fixed parameters satisfy
$$
 \partial_t |\delta\mathbf s|^2
 =-2|\delta\mathbf s_\parallel|^2/T_1-2|\delta\mathbf s_\perp|^2/T_2
 \le -2\min(T_1^{-1},T_2^{-1})|\delta\mathbf s|^2 .
$$
For positive finite $T_1,T_2$ the one-period affine map is a contraction, so there is a unique attracting periodic state. The CW runs use $T_2\le2T_1$. In a unique periodic response, changing the sign of a half-cycle-antisymmetric drive is equivalent to translating time by $T/2$. Equation (1) then gives $j_1(t)=-j_0(t+T/2)$ and
$$
 E_n(H_1)=-e^{-in\pi} E_n(H_0)=(-1)^{n+1}E_n(H_0).
 \tag{2}
$$
A zero coefficient stays zero.

**Finite pulses.** With the same envelope and a carrier-envelope phase (CEP) differing by $\pi$, $\mathbf A_{\mathrm{CEP}+\pi}=-\mathbf A_{\mathrm{CEP}}$. Equation (1) gives exactly opposite currents at equal times, even for unitary evolution. The raw Fourier coefficients therefore differ by a common minus sign for such a pair with identical time windows. If phases in each run are referred to $n$ times its own drive fundamental phase, the change of reference adds $-n\pi$, giving $(1-n)\pi\equiv(n+1)\pi$ for that **two-CEP** comparison. At fixed CEP a half-cycle time translation also translates the envelope and the turn-on history. Equation (2) need not hold for that pulse. Section 3.2 checks both issues separately.

**Shift vector.** In a local gauge choose $|u_a(\mathbf k;-\lambda)\rangle=\sigma_x|u_a(-\mathbf k;+\lambda)\rangle$. The band connections $\mathcal A_{aa}^\mu$ and interband dipole $d_{cv}^\mu$ each acquire a minus sign and the reversed argument. The extra $\pi$ in $\arg d_{cv}^\mu$ differentiates to zero. Hence $R_{cv}^\mu=\mathcal A_{cc}^\mu-\mathcal A_{vv}^\mu-\partial_{k_\mu}\arg d_{cv}^\mu$ obeys $R_{cv}^\mu(\mathbf k;-\lambda)=-R_{cv}^\mu(-\mathbf k;+\lambda)$ wherever the dipole is nonzero, separately in each spin block.

### 2.3 Gap bounds and independent topology checks

The paths below are continuous. At a join one can smooth the parametrization without changing the image by replacing a segment parameter $u\in[0,1]$ by $e^{-1/u}/(e^{-1/u}+e^{-1/(1-u)})$ with the endpoint limits.

**Chain.** For $0<R<t_0$ set
$$
 (t_1,t_2,m)=(t_0+R\sin\theta,t_0,R\cos\theta),\qquad
 -\pi/4\le\theta\le5\pi/4.
$$
Then $|H_{AB}|^2=(t_1-t_2)^2+4t_1t_2\cos^2(k/2)$, so $E_g\ge2R$ throughout. At both ends $t_1=t_0-R/\sqrt2$ and $m=\pm R/\sqrt2$. The intermediate chain admits inversion about a site at $\theta=0,\pi$ and about a bond center at $\theta=\pi/2$.

**Spatial symmetry in 2D.** An inversion preserving each sublattice would require $2(\mathbf r_B-\mathbf r_A)$ to be a Bravais vector, whereas it is $2(\mathbf a_1+\mathbf a_2)/3$. Thus any spatial inversion of the honeycomb sites must exchange the sublattices. This would require equal on-site potentials and equal real second-neighbor hoppings. Equivalently the even-in-$\mathbf k$ part $\Delta+\gamma c$ of $d_z$ would have to vanish identically. A spin rotation cannot eliminate this spin-independent term. On both 2D paths $(\Delta,\gamma)\ne(0,0)$ everywhere.

**Equilibrium index.** At $t_a=t_1>0$ the off-diagonal element vanishes only at the two inequivalent valleys $K_\eta$ where $c=-3/2$ and $s=\eta\,3\sqrt3/2$ for $\eta=\pm1$. The masses are
$$
 m_\eta=\Delta-3\gamma/2-\eta\,3\sqrt3\,t_2.
$$
With the oriented overlap convention in the code the occupied-band index is
$$
 C=\tfrac12(\operatorname{sgn}m_+-\operatorname{sgn}m_-).
$$
Indeed, the zeros of $H_{AB}$ have opposite orientations. At $k_x=-\eta\,4\pi/(3a_0)$, $k_y=0$ the Jacobian of $(d_x,d_y)$ has sign $-\eta$. In a periodic basis the occupied projector $(I-\hat{\mathbf d}\cdot\boldsymbol\sigma)/2$ gives minus the degree of $\hat{\mathbf d}$ with this Chern convention. Counting preimages of the north pole sums $-\eta$ over the positive masses for the degree. Removing the orbital phase rotates the two in-plane components and leaves these Jacobian signs unchanged. In the spin-conserving model $C_\downarrow=-C_\uparrow$ and $\mathbb Z_2=C_\uparrow\bmod 2$.

For the numerical check we use [Fukui–Hatsugai–Suzuki (FHS) links](https://arxiv.org/abs/cond-mat/0503172) $U_j(\mathbf k)$ equal to the normalized overlap of a valence eigenstate with its forward neighbor along reciprocal direction $j$. Boundary crossings apply $D_{\mathbf G}$ to the wrapped neighbor. We sum the arguments of $U_1(\mathbf k)U_2(\mathbf k+\mathbf h_1)U_1^*(\mathbf k+\mathbf h_2)U_2^*(\mathbf k)$ and divide by $2\pi$, with $\mathbf h_j=\mathbf G_j/N_k$. This uses the undriven Hamiltonian only.

**Topological paths.** Fix $t_a=t_1$ and take
$$
 (\Delta,\gamma)=(R\cos\theta,R'\sin\theta),\quad 0\le\theta\le\pi,\qquad
 D=\sqrt{R^2+(3R'/2)^2}<3\sqrt3\,|t_2|,\quad R,R'>0.
$$
Both endpoints have $\gamma=0$, with opposite $\Delta$. The opposite signs of the masses persist throughout. The hoppings within each neighbor shell are isotropic, and Kane–Mele time reversal is preserved.

For an explicit global gap bound let $z_j=e^{i\mathbf k\cdot\mathbf b_j}$, $Z=c+is=\sum_j z_j$, and $x=c+3/2$. Then $z_1z_2z_3=1$ and $|H_{AB}|^2=2t_1^2x$, so $x\ge0$. The cubic with these roots is $P(w)=w^3-Zw^2+\bar Z w-1$. Its discriminant is
$$
 |Z|^4-8\operatorname{Re}(Z^3)+18|Z|^2-27
 =-64\prod_{i<j}\sin^2[\mathbf k\cdot(\mathbf b_i-\mathbf b_j)/2]\le0.
$$
Substituting $c=x-3/2$, $s^2=27/4-\delta$ turns the left side into $(\delta-9x-x^2)^2-32x^3$. Choose $0<q\le1$ sufficiently small that
$$
 s_q=\sqrt{27/4-9q-4\sqrt2\,q^{3/2}-q^2},\qquad 2|t_2|s_q>D .
$$
Such a $q$ exists by the strict inequality on $D$. If $x\ge q$, the off-diagonal element gives $|\mathbf d|\ge t_1\sqrt{2q}$. Otherwise $|s|\ge s_q$ and $|c|\le3/2$, so Cauchy–Schwarz gives $|\Delta+\gamma c|\le D$. Thus for all momenta, both spin signs and the whole path,
$$
 E_g\ge 2\min\{t_1\sqrt{2q},\,2|t_2|s_q-D\}>0. \tag{3}
$$

| Model | $t_1$ | $\lvert t_2\rvert$ | $R$ | $R'$ | $q$ | Bound (3), rounded down | Sampled minimum |
|---|---:|---:|---:|---:|---:|---:|---:|
| Haldane | 1 | 0.15 | 0.30 | 0.20 | 0.08 | 0.60832 | 0.71032 |
| Kane–Mele (a.u.) | 0.08 | 0.0048 | $0.8M$ | $0.25M$ | 0.01 | 0.0054547 | 0.005834 |

Here $M=3\sqrt3(0.0048)$ in atomic units. The last column uses $48^2$ momenta and 13 and 21 angles, respectively, including the endpoints. It gives sampled values only. Equation (3) is the bound on the continuum. The Haldane and up-spin Chern numbers are $-1$ all along these paths.

**Trivial paths.** Choose $\Delta_0>3\sqrt3|t_2|$ and $R_{\rm tr}>0$. Start at $(t_a,\Delta,\gamma)=(t_1,\Delta_0,0)$.

1. Increase $t_a$ to $4t_1$ at fixed $\Delta,\gamma$.
2. Hold $t_a=4t_1$ while $(\Delta,\gamma)=(\Delta_0\cos\theta,R_{\rm tr}\sin\theta)$ goes from $\theta=0$ to $\pi$.
3. Decrease $t_a$ to $t_1$ at $(-\Delta_0,0)$.

On the outer segments $|d_z|\ge\Delta_0-3\sqrt3|t_2|$. Indeed $s$ has the form $\sin a+\sin b-\sin(a+b)$, whose extrema satisfy $\cos a=\cos b=\cos(a+b)$ and have $|s|\le3\sqrt3/2$. In the middle $|H_{AB}|\ge4t_1-2t_1=2t_1$. Therefore $E_g\ge2\min\{\Delta_0-3\sqrt3|t_2|,2t_1\}$. With the same $t_1,|t_2|$ as above the lower bounds are $0.84115$ for Haldane at $(\Delta_0,R_{\rm tr})=(1.2,0.25)$ and $0.0099766$ a.u. for Kane–Mele at $(1.2M,0.5M)$, rounded down. The initial masses have the same sign. The gap and, in Kane–Mele, time reversal persist, hence the indices remain trivial. Together with (2) these paths give the claimed counterexamples.

## 3. Numerical results

Sections 3.1–3.2 check the symmetry relations for the gapped paths. Section 3.3 requires a separate convergence study because its two endpoints have different $\mathbb Z_2$ indices. The BZ grid is $\mathbf k=(i\mathbf G_1+j\mathbf G_2)/N_k$ for $0\le i,j<N_k$. All shifts and angular distances below are in radians.

### 3.1 Spatial inversion partners on gapped paths

For each pair of endpoint spectra define $r_n=|W(\varphi_n(H_1)-\varphi_n(H_0)-(n+1)\pi)|$. The table gives the largest $r_n$ among orders with $|E_n(H_0)|>10^{-8}\max_m|E_m(H_0)|$, through 12 for the chain and Haldane and through 15 for Kane–Mele. The last column measures agreement with (2) **on that mesh**. The grid preserves the $\mathbf k\leftrightarrow-\mathbf k$ pairing exactly, so these residuals do not estimate BZ integration errors.

| Model and phase | CW drive, detection | $N_k$, steps per cycle, warm-up cycles | $\max r_n$ |
|---|---|---|---:|
| Rice–Mele | linear along chain | 400, 400, 24 | $2.81\times10^{-10}$ |
| Haldane $C=-1$ | linear $y$, detect $y$ / $x$ | 64, 320, 22 | $9.68\times10^{-11}$ / $4.97\times10^{-10}$ |
| Haldane $C=-1$ | ellipticity 0.3, detect $y$ | 64, 320, 22 | $8.98\times10^{-11}$ |
| Haldane $C=0$ | linear $y$, detect $y$ / $x$ | 64, 320, 22 | $1.67\times10^{-10}$ / $3.04\times10^{-11}$ |
| Kane–Mele $\mathbb Z_2=1$ | linear $y$, detect $y$ | 54, 280, 22 | $1.41\times10^{-9}$ |
| Kane–Mele $\mathbb Z_2=1$ | ellipticity 0.25, detect $y$ | 54, 280, 22 | $1.54\times10^{-10}$ |
| Kane–Mele $\mathbb Z_2=0$ | linear $y$, detect $y$ | 54, 280, 22 | $8.34\times10^{-10}$ |

For Rice–Mele, $t_0=1$, $R=0.4$, $\omega=0.35$, $E_0=0.45$. For Haldane, $a_0=1$, $\omega=0.35$, $E_0=0.40$. Both use $T_1=T,\ T_2=T/2$. Kane–Mele uses the settings in Sec. 3.3 with $\lambda_v$ reversed at fixed spin-orbit coupling within each phase. The shift-vector reversal residuals for dipoles larger than $10^{-2}$ are below $10^{-8}$ in the chain and in the Haldane $C=-1$ check along $y$.

For a concrete inter-order example, the Haldane $C=-1$ path with linear $y$ drive and detection gives the following samples from `results_data.json`, `exp2_haldane.top_C.loop_trace`.

| $\theta$ | $\lvert E_2\rvert$ | $W(\varphi_2-\varphi_1)$ | $W(\varphi_4-\varphi_3)$ |
|---|---:|---:|---:|
| $0$ | $1.36\times10^{-4}$ | $+3.0831$ | $-1.5601$ |
| $\pi/2$ | $1.25\times10^{-4}$ | $+0.8539$ | $+1.7927$ |
| $\pi$ | $1.36\times10^{-4}$ | $-0.0585$ | $+1.5815$ |

The first difference goes from nearly antiphase to nearly in phase. In the middle $\Delta=0$ but $\gamma\ne0$. The interior samples use $N_k=48$ and 240 steps per period. These samples do not establish nonvanishing along the entire continuous path. The endpoint difference of $\pi$ modulo $2\pi$ follows from (2).

### 3.2 Finite pulses and the phase reference

For a Gaussian envelope on $\mathbf A$ with full width at half maximum $N_{\rm cyc}T$, use $T_1=\infty$ and $T_2$ as in Sec. 3.1. With CEP $0$ at one endpoint and $\pi$ at the other, the maximum of $|j_1(t)+j_0(t)|$ is below $10^{-13}$ for both the six-cycle chain and the 160 fs Kane–Mele test. This checks (1) in the time domain.

For the **same** CEP at both endpoints the following are the observed deviations from (2) at integer harmonic bins with a Hann window. The chain and Haldane use orders through 10 with relative amplitude cutoff $10^{-6}$, respectively 300 and $48^2$ momenta, and 200 steps per period. Kane–Mele uses all orders through 15, $36^2$ momenta and about 180 steps per period. The $2\pi/N_{\rm cyc}$ column gives a heuristic scale for comparison. It does not bound the phase error. Pulse shape, windowing and harmonic amplitude also matter.

| Model | $N_{\rm cyc}$ | $2\pi/N_{\rm cyc}$ | $\max r_n$ |
|---|---:|---:|---:|
| Rice–Mele | 6 | 1.047 | 1.799 |
| Rice–Mele | 12 | 0.524 | 0.0435 |
| Rice–Mele | 24 | 0.262 | 0.000339 |
| Haldane $C=-1$ | 6 | 1.047 | 0.0282 |
| Haldane $C=-1$ | 12 | 0.524 | 0.000829 |
| Kane–Mele $\mathbb Z_2=1$, 160 fs | 7.16 | 0.878 | 0.197 odd, 2.969 even |
| Kane–Mele $\mathbb Z_2=1$, 320 fs | 14.32 | 0.439 | 0.0229 odd, 1.527 even |

These are finite-grid diagnostics. Even orders can be especially sensitive to leakage from nearby strong odd orders. For example the CW endpoint ratios $|E_2|/|E_1|$ on the grids of Sec. 3.1 are about $0.092$ for topological Haldane and $0.0036$ for topological Kane–Mele. We have not separated leakage from changes in the driven state during the pulse or from discretization errors in these pulse runs.

### 3.3 Band inversion in the Kane–Mele model

**Two cuts with an independent check of the transition.** Set $t_a=t_1=t=0.08$, $a_0=5.16$ in atomic units and $\gamma=\lambda_R=0$. Keep $M=3\sqrt3(0.06t)$ as the reference even when $\lambda_{SO}$ changes. NP denotes the normal phase. In the first cut we lower $\lambda_v$ to reach TP at fixed spin-orbit coupling. In the second we hold $\lambda_v$ fixed and increase $\lambda_{SO}$ to reach TP2.

| Endpoint | $\lambda_v/M$ | $\lambda_{SO}/t$ | Smaller valley gap (eV) | FHS $(C_\uparrow,C_\downarrow)$ | $\mathbb Z_2$ |
|---|---:|---:|---:|---:|---:|
| NP | 1.2 | 0.06 | 0.2715 | $(0,0)$ | 0 |
| TP | 0.8 | 0.06 | 0.2715 | $(-1,+1)$ | 1 |
| TP2 | 1.2 | 0.10 | 0.6334 | $(-1,+1)$ | 1 |

The up-block mass $\lambda_v-3\sqrt3\lambda_{SO}$ changes sign at $\lambda_v=M$ in the first cut and at $\lambda_{SO}=0.072t$ in the second. The other valley mass stays positive. The time-reversed block closes at the opposite valley. The gaps in the table are $2|\lambda_v-3\sqrt3\lambda_{SO}|$, converted to eV. The undriven $66^2$ FHS mesh includes both valleys and gives the same gaps. Both comparisons are between gapped endpoints on opposite sides of the transition. No time evolution at the gap closing enters the table.

**Observable.** We drive and detect along $y$, with linear polarization, wavelength $6.7\,\mu\mathrm m$ ($\omega=0.00680050$ a.u., $T=22.349$ fs), peak field $7.18$ MV/cm ($0.00139629$ a.u.), $T_1=T$, $T_2=T/4$. The NP and TP band and laser scales follow [Qian et al., Sec. III](https://arxiv.org/pdf/2106.14263#page=8). We use a CW steady state with population relaxation. Their pulse-train and tropism calculations use a Gaussian pulse. We sum the spin **currents** before taking phases and use the same NP spectrum for both cuts. For $X=\mathrm{TP}$ or $\mathrm{TP2}$ we compute
$$
 \Delta\varphi^X_n=W\left(\arg[E_n(X) E_n(\mathrm{NP})^*]\right),\qquad
 d_j^X(n)=|W(\Delta\varphi^X_n-j\pi)|,\quad j=n,n+1 .
$$
Distances are circular, so a value such as $-3.11$ rad is near $\pi$. The two templates are distinct for drive-referenced phases and equivalent for inter-order relations insensitive to a common sign.

**Recomputed shifts.** The following values in radians use a $336^2$ grid with 1120 RK4 steps per cycle. The smallest field magnitude across all 36 coefficients is $5.60\times10^{-8}$ a.u. No order through 12 was filtered out.

| $n$ | NP → TP | $d_n$ | $d_{n+1}$ | NP → TP2, fixed $\lambda_v$ | $d_n$ | $d_{n+1}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | -0.005 | 3.136 | 0.005 | -0.032 | 3.110 | 0.032 |
| 2 | +2.699 | 2.699 | 0.442 | +2.255 | 2.255 | 0.886 |
| 3 | +0.006 | 3.135 | 0.006 | +0.003 | 3.139 | 0.003 |
| 4 | -3.110 | 3.110 | 0.032 | +2.927 | 2.927 | 0.214 |
| 5 | +0.026 | 3.116 | 0.026 | -0.197 | 2.945 | 0.197 |
| 6 | +3.114 | 3.114 | 0.028 | +2.601 | 2.601 | 0.541 |
| 7 | +0.096 | 3.046 | 0.096 | -0.301 | 2.841 | 0.301 |
| 8 | +3.073 | 3.073 | 0.069 | +2.390 | 2.390 | 0.752 |
| 9 | +0.227 | 2.915 | 0.227 | -0.285 | 2.856 | 0.285 |
| 10 | +3.095 | 3.095 | 0.046 | +2.297 | 2.297 | 0.845 |
| 11 | +0.278 | 2.864 | 0.278 | -0.354 | 2.787 | 0.354 |
| 12 | +3.033 | 3.033 | 0.109 | +2.161 | 2.161 | 0.980 |

All 24 shifts are closer to $(n+1)\pi$ than to $n\pi$. The agreement is approximate and depends on the cut. The largest $d_{n+1}$ is 0.442 rad at $n=2$ for TP and 0.980 rad at $n=12$ for TP2. In particular, orders 10 and 12 give residuals of 0.046 and 0.109 rad for TP, compared with 0.845 and 0.980 rad for TP2. The near-zero shifts at high even orders on the original mesh do not survive refinement. These endpoint data do not establish a discrete change pinned to the transition.

**Grid and time checks.** The original calculation used $N_k=54$ and 280 steps per period. We vary one resolution at a time. The table shows the two disputed orders and, in the last two columns, the maximum circular change $\max_{1\le n\le12}|W(\Delta\varphi_n^{\rm new}-\Delta\varphi_n^{\rm old})|$ from the preceding mesh at the *same* number of steps, separately for each cut. The first row of each group has no predecessor. The 200-step rows reproduce the rounded shifts in the review, including $+2.30$ and $+2.18$ rad for TP2 at $N_k=144$. The 280-step rows isolate the grid effect at the original time step.

| Steps | $N_k$ | TP 10 | TP 12 | TP2 10 | TP2 12 | Max change TP | Max change TP2 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 200 | 96 | +2.9933 | +2.9788 | +2.3081 | +2.1814 | — | — |
| 200 | 120 | +3.1101 | +3.0600 | +2.3007 | +2.1594 | 0.171 | 0.193 |
| 200 | 144 | +3.1001 | +3.0663 | +2.2979 | +2.1824 | 0.0183 | 0.023 |
| 280 | 54 | -0.1840 | +0.6176 | -0.1428 | +0.1919 | — | — |
| 280 | 96 | +2.9413 | +2.9898 | +2.2778 | +2.2677 | 3.13 | 2.42 |
| 280 | 120 | +3.1233 | +3.0643 | +2.3039 | +2.1476 | 0.216 | 0.274 |
| 280 | 144 | +3.1024 | +3.0678 | +2.2933 | +2.1709 | 0.0305 | 0.0233 |
| 280 | 168 | +3.0989 | +3.0449 | +2.2997 | +2.1705 | 0.0229 | 0.00917 |
| 280 | 192 | +3.0974 | +3.0352 | +2.2997 | +2.1637 | 0.00972 | 0.00678 |
| 280 | 240 | +3.0956 | +3.0363 | +2.2977 | +2.1645 | 0.00387 | 0.00346 |
| 280 | 288 | +3.0959 | +3.0355 | +2.2979 | +2.1643 | $7.32\times10^{-4}$ | $3.54\times10^{-4}$ |
| 280 | 336 | +3.0960 | +3.0356 | +2.2979 | +2.1643 | $8.59\times10^{-5}$ | $4.32\times10^{-5}$ |
| 560 | 192 | +3.0969 | +3.0330 | +2.2994 | +2.1615 | — | — |
| 560 | 240 | +3.0945 | +3.0333 | +2.2967 | +2.1616 | 0.00438 | 0.00444 |
| 560 | 288 | +3.0951 | +3.0327 | +2.2969 | +2.1615 | $6.77\times10^{-4}$ | $4.69\times10^{-4}$ |
| 560 | 336 | +3.0952 | +3.0328 | +2.2970 | +2.1616 | $1.16\times10^{-4}$ | $5.60\times10^{-5}$ |
| 1120 | 288 | +3.0951 | +3.0325 | +2.2969 | +2.1614 | — | — |
| 1120 | 336 | +3.0952 | +3.0326 | +2.2969 | +2.1614 | $1.17\times10^{-4}$ | $5.61\times10^{-5}$ |

The coarse-grid discrepancy is mainly in the topological endpoints. At 280 steps per cycle, comparing $54^2$ with $336^2$ gives absolute circular phase changes for orders 10 and 12 of 0.091 and 0.130 rad at NP, 3.094 and 2.548 rad at TP, and 2.350 and 2.102 rad at TP2. Thus a change of branch at $\pm\pi$ cannot explain the original shifts. At the same time step the $288^2$ to $336^2$ changes in the *shifts* are below $0.0001$ rad over all orders and both cuts.

At 1120 steps per period the maximum changes from $N_k=288$ to 336 are $1.17\times10^{-4}$ and $5.61\times10^{-5}$ rad for TP and TP2, respectively. The maximum relative change $|E_n^{\rm old}/E_n^{\rm new}-1|$ over all 36 complex fields is $7.84\times10^{-5}$. At fixed $N_k=336$ the corresponding phase changes are 0.00279 and 0.00274 rad for 280 to 560 steps, then $1.58\times10^{-4}$ and $1.44\times10^{-4}$ rad for 560 to 1120 steps. These empirical changes quantify sensitivity to the discretization. They give neither a rigorous error bound nor the phase resolution of a finite pulse.

For efficient refinement we solve the periodic boundary condition for the **same** Bloch equation and RK4 scheme. At each $\mathbf k$ the one-period update is affine, $\mathbf s(T)=L\mathbf s(0)+\mathbf b$. Applying it to zero and the three Cartesian unit vectors determines $\mathbf b$ and the columns of $L$ by subtraction. Solve $(I-L)\mathbf s(0)=\mathbf b$ and apply the same affine interpolation to the current samples. `periodic_check.py` uses both spin blocks and the full BZ. We also ran the original `hhg_solver.py` procedure, starting in the valence band and discarding 22 periods. We used 280 steps per period at $N_k=54,96$ and 200 at $N_k=144$. Across these three checks, both cuts and orders 1–12, the largest circular difference from the periodic solve is $7.29\times10^{-10}$ rad. The complex fields for each run and the grid, time-step and warm-up comparisons are in `km_convergence.json`. The two recomputed tables in `results_data.json` are `true_inversion_NP_to_TP_cw` and `true_inversion_fixed_lam_v` under `exp3_kanemele_qian`.

**Comparison with first principles.** [Neufeld et al., Sec. III E and Fig. 6](https://arxiv.org/pdf/2303.17300#page=14) compare time–frequency emission profiles for finite pulses in BiH and Na$_3$Bi. They find order-dependent temporal displacements smaller than half a drive period, with little displacement in the first plateau. Here the quantities are CW Fourier phases modulo $2\pi$ at integer orders of a two-block model. Even for a rigid time delay, a single phase shift $n\omega\tau\bmod 2\pi$ would determine $\tau$ only modulo $T/n$. These phases do not measure spectrogram peak times. The apparent near-zero shifts of orders 10 and 12 were numerical artifacts. They provide no evidence of agreement with that first-principles high-order behavior.

### 3.4 Varying the drive in a fixed topological insulator

Use TP from Sec. 3.3 throughout. The detected component is $y$, $T_1=T$ and $T_2=T/4$. The CW vector potential at ellipticity $\varepsilon$ is $-E_0(\varepsilon\cos\omega t,\sin\omega t)/(\omega\sqrt{1+\varepsilon^2})$. Thus $E_0$ is the field scale, equal to the peak for linear polarization. We use 240 steps per cycle and discard 18 periods. The entries are pairs for $N_k=64$ and 96 from `convergence_spotcheck.json`.

| $E_0$ (MV/cm) | $\varepsilon$ | $W(\varphi_2-\varphi_1)$ | $W(\varphi_4-\varphi_3)$ | $\lvert E_4\rvert$ at 96 |
|---:|---:|---:|---:|---:|
| 1.50 | 0 | $+2.586$ / $+2.560$ | $-1.030$ / $-1.129$ | $1.63\times10^{-8}$ |
| 7.18 | 0 | $-2.160$ / $-2.182$ | $-1.481$ / $-1.526$ | $8.01\times10^{-8}$ |
| 16.0 | 0 | $-2.724$ / $-2.710$ | $-1.542$ / $-1.525$ | $1.92\times10^{-7}$ |
| 7.18 | 0.3 | $-1.933$ / $-1.923$ | $-2.390$ / $-2.302$ | $2.09\times10^{-7}$ |
| 7.18 | 0.6 | $-0.233$ / $-0.243$ | $-2.890$ / $-2.841$ | $5.05\times10^{-7}$ |

The two phase differences change by up to 0.099 rad between meshes. The shifts quoted in Main Result 3 use the finer of these two, wrapping the *change* as well. For example $W(-2.182-2.560)\simeq1.54$. A classifier giving different labels to these settings would already depend on the drive. The higher-order pairs in this drive scan are poorly resolved. We use neither those pairs nor the exploratory $36^2$ sweeps as evidence for a discrete relation.

### 3.5 Other numerical checks

- **Time evolution.** In unitary Haldane dynamics over one cycle on $16^2$ momenta, the maximum componentwise difference between RK4 and a midpoint Rodrigues rotation is $2.64\times10^{-4}$, $6.59\times10^{-5}$ and $1.65\times10^{-5}$ for 200, 400 and 800 steps, respectively. The decrease is consistent with the second-order midpoint method. The chain gives $1.50\times10^{-5}$ over two cycles with 200 momenta and 400 steps per cycle.
- **Haldane phases.** For the initial $C=-1$ endpoint in Sec. 3.1, compare orders through 9 with reference amplitude above $10^{-6}$. At 240 steps per period, the maximum circular phase changes relative to $96^2$ are $0.237,0.0730,0.0182$ rad for $N_k=36,48,64$. At $48^2$ momenta the corresponding changes from 640 steps are $0.00817,0.00145,0.000417$ rad for 160, 240 and 320 steps. These checks concern a different Hamiltonian from Sec. 3.3.
- **Relaxation.** With $N_k=36$, 240 steps per period and 22 warm-up periods, the Haldane endpoint residuals of (2) are below $10^{-8}$ for $T_1=T$ and $T_2=T/4,T/2,T$. With both rates zero, the opposite-CEP pulse current check of (1) is below $10^{-13}$.
- **Centrosymmetric control.** At $\Delta=\gamma=0$, Haldane with $t_a=3$ and 1 has $C=0$ and $-1$, respectively. Even harmonics through 12 are below $1.2\times10^{-14}$ in both CW runs, as expected from (2) for a self-partner. Even–odd differences there are undefined.

## 4. Limitations and what remains open

The obstruction concerns a gap-stable classifier whose value changes under a relative even–odd sign reversal on the pairs constructed here. It leaves open relations within a single parity, other relations insensitive to the flip, and observables sensitive to a common phase offset. A rule for a class with fixed sign of $\Delta$ need not encounter both partners. The argument does not address Rashba spin mixing, material-specific many-band models or interactions.

The periodic steady-state hypothesis matters. With $T_1=\infty$ the contraction estimate in Sec. 2.2 no longer ensures a unique attracting CW state. Equation (1) still applies to matched initial conditions. We do not assert an exact periodic phase pattern for generic fixed-CEP pulses, or an experimental phase resolution based on duration alone.

## 5. Reproduction

Use Python 3 with NumPy and Numba. The computations here use double precision. From this folder set

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PC008436_WORKERS=1
```

- `python3 run_pc008436.py --show` prints the grid comparison and the two phase columns from the saved complex fields without solving the dynamics.
- `python3 verify_results.py` checks the reported shifts, distances, convergence and static indices against the data.
- `python3 run_pc008436.py --case 144 200` reruns both cuts at $144^2$ momenta and 200 steps per period. `--direct 144 200` uses the original 22-cycle warm-up at that resolution. Both commands print a table without writing data files.
- `python3 run_pc008436.py --inversion` recomputes Sec. 3.3, writes `km_convergence.json` and updates the corresponding tables in `results_data.json`.
- `python3 run_pc008436.py --spotcheck` regenerates `convergence_spotcheck.json`. The argument `--baseline` regenerates the other experiments using the saved Sec. 3.3 study.
- `python3 run_pc008436.py` regenerates all three numerical data files from the source. Small residuals near machine precision can vary across numerical libraries.

## 6. References

- C. Qian et al., [Phys. Rev. X **12**, 021030 (2022)](https://doi.org/10.1103/PhysRevX.12.021030), [preprint](https://arxiv.org/abs/2106.14263), Sec. III and Figs. 2, 4–5.
- O. Neufeld et al., [Phys. Rev. X **13**, 031011 (2023)](https://doi.org/10.1103/PhysRevX.13.031011), [preprint](https://arxiv.org/abs/2303.17300), Sec. III E and Fig. 6.
- T. Fukui, Y. Hatsugai and H. Suzuki, [Chern Numbers in Discretized Brillouin Zone](https://arxiv.org/abs/cond-mat/0503172) (2005).
- M. S. Riaz et al., [High-harmonic generation in topological materials: a comprehensive review](https://doi.org/10.1088/1361-648X/aea1b4), J. Phys. Condens. Matter **38**, 373002 (2026), for background.
