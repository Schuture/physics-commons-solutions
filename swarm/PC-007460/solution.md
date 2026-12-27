# Winding Tachyon Condensation on Compact Flat Three-Manifolds $(T^2\times S^1)/\mathbb{Z}_N$

## Summary of results

This is a partial answer to the worldsheet RG question. We use the covering radius $R$, so that a single quotient winding has circle length $2\pi R/N$. We distinguish the algebra of the three-dimensional internal CFT, the dynamics of a specific perturbation and the extra assumptions of a supersymmetric lift.

1. **Where extended worldsheet supersymmetry enters.** The covering circle has winding supercurrents at $R=\sqrt{\alpha'}$. The quotient projects out the pure circle currents $\psi^3 e^{\pm i\sqrt{2}\phi_L}$, but a mixed $c_u=1$ $\mathcal N=(2,2)$ subalgebra survives for $N=2,3,4,6$. This subalgebra uses only part of the $c=9/2$ stress tensor. Pairing the circle with a transverse flat line gives a Kähler cylinder and an invariant $\mathcal N=(2,2)$ theory on $(T^2\times S^1\times\mathbb R)/\mathbb Z_N$ at all radii (§2).

2. **Untwisted winding.** For $s_3=1$ at $R=\sqrt{\alpha'}$, adding the untwisted winding mode and its conjugate with the $\mathcal N=(1,1)$ auxiliary-field term gives supersymmetric sine-Gordon at $\beta^2=1/2$. The circle sector is massive, $c_{\rm IR}(S^1)=0$. The local torus dynamics is unchanged. At $R=\sqrt{2\alpha'}$ the one-loop flow is marginally relevant for either sign of the real coupling (§3).

3. **Twisted winding in specified Class I GLSMs.** We study the lift with a linear dilaton and its mirror Landau–Ginzburg (LG) description. The leading thresholds agree with the spectrum. The infrared statements below concern the transverse LG fields at fixed $\mu=e^{-Y_P/N}\ne0$ for generic nonsingular $a\ne0$. The counts are on the LG cover before the finite quotient.
   - **Family A** ($s_g=1$ for $N=3,4,6$, or either lift for $N=2$). With $W=W_0+\mu u_{\rm tw}$ the transverse critical points are massive. Their numbers for $N=2,3,4,6$ are $9,8,9,10$. The effective potential in the lifted description produces a Liouville wall (§§4.1–4.3).
   - **Family B** ($s_g=0$, $s_3=1$, $N=3,4,6$). In $\sqrt N<R/\sqrt{\alpha'}<\sqrt{2N}$ we find a minimal-model branch **for the tuned GLSM with mirror $W_{\rm tun}=W_0+\mu u_{\rm tw}^{N-1}$**. There are also $4,3,2$ massive points, respectively. The branch has a free discrete identification involving $S^1$. Its minimal-model sector has
     $$\hat c_{\rm IR}=c_{\rm IR}/3=1-\frac{2}{N(N-1)},\qquad c_{\rm IR}=2,\ 5/2,\ 14/5\quad(N=3,4,6).$$
     **The leading tachyon alone does not fix this branch.** At $a\ne0$ the other leading monomials in §4.3 are proportional to $u_{\rm tw}^{N-1}$ in the UV Jacobian ring. Finite deformations with the same normalized first-order class can have different critical loci. For $N=3$ and $a=1,2$, $W_0+\mu(u_3^2/2-a u_1u_2/6)$ has eight massive points and no minimal-model branch. We have no physical prescription selecting the tuned higher-order contact terms. The subleading staircase also requires a choice of finite potential.

The Class II fixed-point grading is discussed separately in §5. Neither the lift nor these local LG results determine the full metric and dilaton or the real-time fate of the compactification.

---

## 1. Conventions and spectrum

We follow the product lattice conventions of [Acharya et al., §§2.1–2.4](https://arxiv.org/pdf/2010.02933), restoring $\alpha'$ in the radii. The generator rotates $Z=X^1+iX^2$ and its complex worldsheet fermions by $2\pi/N$ and translates $X^3$ by $2\pi R/N$. Write $\phi_L(z)\phi_L(0)\sim-\ln z$, with the same normalization for $\phi_R$ and the fermion bosons $H_L,H_R$. Thus
$$\tilde\phi=\phi_L-\phi_R,\qquad \Psi_L=\psi_L^1+i\psi_L^2=\sqrt2 e^{iH_L},\qquad \tilde\Psi_R=\psi_R^1+i\psi_R^2=\sqrt2 e^{iH_R}.$$
Real fermions have OPE $\psi^a(z)\psi^b(0)\sim\delta^{ab}/z$.

The spin lift on spacetime fermions contributes $(-1)^{s_g}e^{i\pi s_3/N}e^{i\pi\sigma_3/N}$ in addition to the translation phase for integer momentum. Its $N$-th power must be one, so $(-1)^{Ns_g+s_3}=-1$. Class I means $s_1=s_2=0$. The remaining allowed choices on the torus give Class II.

| Model | $N$ | $(s_1,s_2)$ | $(s_g,s_3)$ |
|---|---|---|---|
| $G2$ | 2 | Any pair of bits | $(0,1),(1,1)$ |
| $G3$ | 3 | $(0,0)$ | $(0,1),(1,0)$ |
| $G4$ | 4 | $(0,0),(1,1)$ | $(0,1),(1,1)$ |
| $G5$ | 6 | $(0,0)$ | $(0,1),(1,1)$ |

Let $r=0,\ldots,N-1$ denote the twist, $w_3\in\mathbb Z$ the covering winding label, and $k_3\in\mathbb Z$ the momentum label. Set $\delta=1$ in (R,NS) and (NS,R), and $\delta=0$ in (NS,NS) and (R,R). The circle momenta and weights are
$$
 q_{L,R}=\sqrt{\frac{\alpha'}2}\frac{k_3+s_3\delta/2}{R}
 \ \pm\ \frac{R}{\sqrt{2\alpha'}}(w_3+r/N),\qquad
 (h_{S^1},\bar h_{S^1})=(q_L^2/2,q_R^2/2).
$$
Here the plus sign is for the left mover. The right-moving bosonized fermion carries momentum $-(p_{R4}+r/N)$, while the left carries $p_{L4}+r/N$. This choice labels the right sector by the conjugate character as in the rotation phase $p_{L4}-p_{R4}$ of eq. (2.40) of Acharya et al. The physical monodromy is the same for both fermions because $\bar z$ winds oppositely to $z$. We take the corresponding torus R-currents to be $i\partial H_L$ and $-i\bar\partial H_R$.

For Class I consider level-matched NS-NS states with $k_3=0$, no oscillators and vanishing other fermion momenta. The complex boson contributes the twist energy $E_0=r(1-r/N)/(2N)$. Including the fermion weight gives the following candidates, subject also to the orbifold projection.

* In the scalar class (Sc,Sc), $p_{L4}=p_{R4}=0$, $h_{\rm tw+ferm}=r/(2N)$ and both torus charges are $r/N$. The GSO condition is $s_3 w_3+s_g r$ odd.
* In the vector class (V,V) for $r\ne0$, $p_{L4}=p_{R4}=-1$, $h_{\rm tw+ferm}=(N-r)/(2N)$ and both torus charges are $-(N-r)/N$. The GSO condition is $s_3 w_3+s_g r$ even.

For the perturbations at issue the two weights agree. In the $(-1,-1)$ picture the matter weight $h$ gives a $(0,0)$-picture perturbation of dimension $2h+1$. Thus the tachyon condition is precisely relevance,
$$h=h_{\rm tw+ferm}+\frac{R^2}{4\alpha'}(w_3+r/N)^2<\frac12.$$
For $r\ne0$ the (Sc,Sc) state $(r,-1)$ and the (V,V) state $(N-r,0)$ in $(r,w_3)$ notation are conjugate. Class II changes the fixed-point grading (§5).

---

## 2. Worldsheet supercurrents and the supersymmetric lift

### 2.1 Covering theory at $R=\sqrt{\alpha'}$

We first discuss the matter chiral algebra before imposing the spacetime GSO conditions. For a holomorphic NS field on the covering product lattice, $P_R=q_R=0$ and there are no right-moving oscillators. Evenness of the torus and circle lattices makes $P_L^2/2=k_T\cdot w_T$ and $q_L^2/2=k_3w_3$ nonnegative integers. A weight-$3/2$ current with nonzero circle lattice charge must have $k_3w_3=1$. The only integer pairs are $(1,1)$ and $(-1,-1)$, and $q_R=0$ then gives $R=\sqrt{\alpha'}$. The remaining weight $1/2$ can come from a real fermion.

At this radius $J^3=i\partial\phi_L/\sqrt2$, $J^\pm=e^{\pm i\sqrt2\phi_L}$ generate $SU(2)_1$, where $J^\pm=J^1\pm iJ^2$. Combining them with $\psi^3$ gives $G^a=\sqrt2\,\psi^3 J^a$, including $G^3=i\psi^3\partial\phi_L$. The operator products are
$$
\begin{aligned}
 J^a(z)G^b(0)&\sim\frac{\delta^{ab}\psi^3}{\sqrt2 z^2}+\frac{i\epsilon^{abc}G^c}{z},\\
 G^a(z)G^b(0)&\sim\frac{\delta^{ab}}{z^3}+\frac{2i\epsilon^{abc}J^c}{z^2}
  +\frac{2T_{S^1}\delta^{ab}+i\epsilon^{abc}\partial J^c}{z}.
\end{aligned}
$$
This is the $c=3/2$ linear $\mathcal N=3$ circle algebra with its singlet fermion. It contains $\mathcal N=2$ subalgebras. For $J^3$ as R-current, $G^\pm=(G^1\pm iG^2)/\sqrt2=\psi^3 e^{\pm i\sqrt2\phi_L}$. Choosing $J^1$ instead embeds $G^3$ in the corresponding pair of supercurrents. The right-moving construction is identical. For three independent self-dual circles the diagonal currents give a level-three covering algebra. The subsequent quotient matters.

**Character comparison.** Use $A_j$ for the $\mathcal N=2$ minimal model of level $j$ with LG power $j+2$. To locate the winding operator inside the $A_2$ characters, use
$$
 K_m(q)=\frac1{\eta(q)}\sum_{l\in\mathbb Z}q^{(m+8l)^2/16},\qquad
 Q=\frac{m+8l}{4},\qquad m\in\mathbb Z_8 .
$$
The circle has $Q_L=(k_3+w_3)/2$ and $Q_R=(k_3-w_3)/2$ for equal signs of the two circle currents. With Ising characters $I_0,I_\epsilon,I_\sigma$ define
$$
\begin{aligned}
 c_{0,0}&=I_0K_0+I_\epsilon K_4,& c_{0,4}&=I_\epsilon K_0+I_0K_4,\\
 c_{0,2}&=I_0K_2+I_\epsilon K_6,& c_{0,6}&=I_\epsilon K_2+I_0K_6,\\
 c_{1,1}&=I_\sigma(K_1+K_5),& c_{1,7}&=I_\sigma(K_7+K_3).
\end{aligned}
$$
For the standalone circle and Majorana fermion, project the NS-NS spectrum onto even $F_L+F_R+w_3$. Pairing residues $m_L-m_R=4w_3$ and $m_L+m_R=4k_3$ modulo eight gives the even-$l$ diagonal expression
$$
 Z_{w}=|c_{0,0}|^2+|c_{0,4}|^2+|c_{0,2}|^2+|c_{0,6}|^2.
$$
Exchanging momentum and winding projects onto even $F_L+F_R+k_3$, giving the charge-conjugate expression
$$
 Z_{k}=|c_{0,0}|^2+|c_{0,4}|^2+c_{0,2}\bar c_{0,6}+c_{0,6}\bar c_{0,2}.
$$
At weights $(1/4,1/4)$ the first expression has momentum modes $(k_3,w_3)=(\pm1,0)$. The second has the winding modes $(0,\pm1)$ with charges $(\pm1/2,\mp1/2)$. Reversing the right circle R-current gives the charges of $\Phi^2,\bar\Phi^2$. The odd-$l$ diagonal expression $|c_{1,1}|^2+|c_{1,7}|^2$ is the sum over integer $w_3$ and half-integer $k_3$ with $I_\sigma\bar I_\sigma$.

[verify_pc007460.py](verify_pc007460.py) compares the coefficients including $(h,\bar h,Q_L,Q_R)$ for cutoffs $h,\bar h\le2,3,4$. The two even-$l$ checks each match $93,273,601$ terms and the odd-$l$ check matches $50,128,288$. These auxiliary character identities locate an operator. The Type II projection uses separate left and right parities, transverse fermions and the spin-dependent momentum shift of §1. One cannot infer an identity of the full projected theories or their finite deformations.

### 2.2 Quotient at the covering self-dual radius

For any $R$, a twisted sector has $\bar h\ge E_0>0$, so a holomorphic current comes from the untwisted sector. At $R=\sqrt{\alpha'}$ the exponential in $G^\pm$ has $k_3=\pm1$ and receives the phase $e^{\pm 2\pi i/N}$. Thus the pure circle $G^\pm$ are projected out.

At generic torus moduli the invariant weight-one currents in the NS matter algebra are spanned by $J_T=-i\psi^1\psi^2$ and $J^3$. The rotating torus derivatives and mixed fermion bilinears have no invariant component, and there are no additional torus lattice currents at generic moduli. An R-current $J=\alpha J_T+\beta J^3$ for an $\mathcal N=2$ extension of the physical supercurrent with the full internal stress tensor would have $\alpha^2+\beta^2/2=c/3=3/2$. The two terms in the torus supercurrent have charges $\pm\alpha$, forcing $\alpha^2=1$, hence $\beta^2=1$. But $J(z)G^3(0)$ then has a nonzero double pole $\beta\psi^3/(\sqrt2 z^2)$, incompatible with that extension. This argument applies for all $R$ at generic torus moduli. It does not classify nongeneric torus enhancements.

At $R=\sqrt{\alpha'}$ a **subalgebra** survives because the phases of $\Psi_L$ and $e^{-i\sqrt2\phi_L}$ cancel. Use orthonormal fields
$$
 u_L=\frac{H_L-\sqrt2\phi_L}{\sqrt3},\qquad
 v_L=\frac{\sqrt2 H_L+\phi_L}{\sqrt3},\qquad
 \tilde u_R=\frac{-H_R+\sqrt2\phi_R}{\sqrt3},\qquad
 \tilde v_R=\frac{\sqrt2 H_R+\phi_R}{\sqrt3}.
$$
With $G_u^\pm=\sqrt{2/3}\,e^{\pm i\sqrt3 u_L}$, $J_u=i\partial u_L/\sqrt3$ and $T_u=-(\partial u_L)^2/2$, one obtains
$$G_u^+(z)G_u^-(0)\sim\frac{2/3}{z^3}+\frac{2J_u}{z^2}+\frac{2T_u+\partial J_u}{z},\qquad J_u(z)J_u(0)\sim\frac{1/3}{z^2}.$$
The same formulas with $\tilde u_R$ give the right algebra. This is the $c_u=1$ $\mathcal N=(2,2)$ subalgebra. For $N=2$, $\psi^1 e^{\pm i\sqrt2\phi_L}$ and $\psi^2 e^{\pm i\sqrt2\phi_L}$ also give invariant $c=3/2$ subalgebras, with their right counterparts.

For a state with the fermion momenta of §1 the OPE exponents for the two positive supercurrents reduce to
$$
 p_{L4}-k_3-w_3-s_3\delta/2,\qquad p_{R4}+k_3-w_3+s_3\delta/2.
$$
The twist cancels on both sides. This gives NS moding in (NS,NS) and R moding in (R,R). In the mixed sectors the moding follows the left and right spin labels for $s_3=0$ and is interchanged for $s_3=1$. Indeed the left supercurrent has parity $(-1)^{F_L+s_3 w_3}=(-1)^{1+s_3}$.

For example, take the $N=3$ scalar with $r=1,w_3=-1,k_3=0$. The momenta along $(H_L,\phi_L)$ are $(1/3,-\sqrt2/3)$ and those along $(H_R,\phi_R)$ are $(-1/3,\sqrt2/3)$. Both $u$ charges equal $1/3$, both $u$ weights are $1/6$, and both $v$ weights vanish. The bosonic twist still contributes $1/9$ per side outside the $u$ algebra. Chirality of the $u$ factor does not by itself protect the full physical picture-changed perturbation.

### 2.3 Quotient-circle radius and the Kähler lift

At $R=N\sqrt{\alpha'}$ the elementary winding has $R_q=\sqrt{\alpha'}$. In the $s_g=1$ Class I model, $r=1,w_3=k_3=0$ gives $q_L=-q_R=1/\sqrt2$. Its circle weights formally saturate the self-dual bound $h_{S^1}=|Q_{S^1}|/2=1/4$. The total $h=1/4+1/(2N)$ is $1/2,5/12,3/8,1/3$ for $N=2,3,4,6$. However the would-be holomorphic circle currents require $k_3=\pm N$ and winding $\pm1/N$, excluded as untwisted operators. The twist obstruction of §2.2 still applies.

A different construction pairs the circle with a transverse flat coordinate $X^4$ to make a complex cylinder $P=p_1+ip_2$ with $p_2\sim p_2+2\pi$. The transformation $(Z,P)\mapsto(e^{2\pi i/N}Z,P+2\pi i/N)$ preserves the complex structure and Kähler metric. Thus the lifted matter theory has invariant $\mathcal N=(2,2)$ currents at every $R$, with $c=6$ before any linear dilaton. The lift in §4 further dresses the winding vertex along the noncompact direction, following [David et al., §3](https://arxiv.org/pdf/hep-th/0111212). This is extra input when interpreting the original compact worldsheet flow.

---

## 3. The untwisted winding perturbation

For $s_3=1$ the invariant NS-NS modes $r=k_3=0$, $w_3=\pm1$ survive the projection. Set $\beta=R/\sqrt{2\alpha'}$. The matter vertices $V_{0,\pm1}=e^{\pm i\beta\tilde\phi}$ have $h=\bar h=\beta^2/2$, so the relevant range is $R<\sqrt{2\alpha'}$. Acting on their real sum with the left and right $\mathcal N=1$ supercurrents gives the $(0,0)$-picture interaction, up to a normalization of $\lambda$,
$$
 \delta S_0=2\lambda\int d^2x\, M_3\cos(\beta\tilde\phi),
 \qquad M_3=i\psi^3\tilde\psi^3,\qquad \Delta=1+\beta^2 .
$$
Here $d^2z=2d^2x$ and
$$S_0=\frac{1}{8\pi}\int d^2x\,(\nabla\tilde\phi)^2+
 \frac{1}{2\pi}\int d^2x\,(\psi^3\bar\partial\psi^3+\tilde\psi^3\partial\tilde\psi^3).$$
No torus field occurs in this local interaction. We switch on just this perturbation with its supersymmetric completion, even if other tachyons are present.

### 3.1 Relevant case at $R=\sqrt{\alpha'}$

Here $\beta^2=1/2$ and $\Delta=3/2$. In the $\mathcal N=(1,1)$ completion take a real superpotential proportional to $-\cos(\beta\tilde\Phi)/\beta^2$. Its second derivative gives the displayed Yukawa coupling. Eliminating the auxiliary field gives a potential proportional to $\lambda^2\sin^2(\beta\tilde\phi)$, whose coefficient is fixed as part of the supersymmetric completion. This is supersymmetric sine-Gordon. The dual covering period is $2\pi\sqrt2$, so classically there are two minima in one period, with opposite signs of the fermion mass.

For the quantum mass gap we use the massive supersymmetric sine-Gordon theory, including its mass-coupling relation, as in [Bajnok et al.](https://arxiv.org/abs/hep-th/0309120) and [Hegedűs, §2.1](https://arxiv.org/pdf/0710.2417). With canonical scalar $\varphi=\tilde\phi/\sqrt{4\pi}$, the latter's Yukawa cosine has argument $\beta_{\rm H}\varphi/2$ with $\beta_{\rm H}^2=16\pi\beta^2=8\pi$. Its coupling is proportional to a positive power $1-\beta_{\rm H}^2/(16\pi)=1/2$ of the kink mass. The circle multiplet is therefore massive for nonzero coupling and contributes $c_{\rm IR}(S^1)=0$. The torus supplies the surviving local $c=3$ matter degrees of freedom. The finite quotient and GSO conditions still govern global sectors.

The separate $A_2$ model illustrates the importance of the completion. The same weights and charges of the winding vertices occur in §2.1. Its deformation $W=\Phi^4/4-\lambda\Phi^2/2$ has three simple critical points $0,\pm\sqrt\lambda$ for $\lambda\ne0$. The massive local behavior agrees, but counting these three points would give no justification for a Type II vacuum count.

### 3.2 Untwisted threshold at $R=\sqrt{2\alpha'}$

For comparison consider $\beta$ near one. Set $\chi=\beta\tilde\phi$ and fermionize the unit-radius local operator algebra using two new Majorana species, distinct from the torus fermions. Write $M_a=i\psi_f^a\tilde\psi_f^a$ for $a=1,2$. With $e^{i\chi}=\tfrac i2(\psi_f^1+i\psi_f^2)(\tilde\psi_f^1-i\tilde\psi_f^2)$ at the fermionization point, we have
$$2\cos\chi=M_1+M_2,\qquad \partial\chi\bar\partial\chi=-M_1M_2.$$
The kinetic term of $\chi$ is $(2\pi\beta^2)^{-1}\int d^2x\,\partial\chi\bar\partial\chi$. The deviation from $\beta=1$ and the Yukawa perturbation therefore give an anisotropic Gross–Neveu interaction with $O_{ab}=M_aM_b$,
$$
 \int d^2x\,(g_1 O_{23}+g_2 O_{31}+g_3 O_{12}),\quad
 g_1=g_2=\lambda,\quad x\equiv-g_3=\frac{1-\beta^2}{2\pi\beta^2}.
$$
Since $O_{23}(z,\bar z)O_{31}(0)\sim |z|^{-2}O_{12}(0)$ and cyclically, the second-order cumulant over a short-distance shell gives $dg_3/d\ln\ell=-2\pi g_1g_2$ and cyclic permutations. Thus the **one-loop** system is
$$
 \frac{dx}{d\ln\ell}=2\pi\lambda^2,\qquad
 \frac{d\lambda}{d\ln\ell}=2\pi x\lambda .
$$
It conserves $x^2-\lambda^2$. Starting at $x(0)=0$, $\lambda(0)=\lambda_0$, the solution is $x(t)=\lambda_0\tan(2\pi\lambda_0 t)$ and $\lambda(t)=\lambda_0/\cos(2\pi\lambda_0 t)$ with $t=\ln(\ell/\ell_0)$. The flow is marginally relevant for both signs of $\lambda_0$ and moves toward $x>0$ ($\beta<1$), consistent with the massive regime. The pole at $1/(4|\lambda_0|)$ marks a breakdown of the one-loop approximation. The RK4 comparison in [verify_pc007460.py](verify_pc007460.py) tests that solution at finite $t$ and gives no strong-coupling error bound.

The same local reasoning applies to untwisted torus windings in Class II when the direction has antiperiodic spin structure and its covering radius is self-dual. In $G2$ an invariant cosine can perturb one such coordinate. In $G4$ with $s_1=s_2=1$ the invariant sum perturbs both square-torus coordinates. Each decoupled sine-Gordon factor has the local massive behavior described above.

---

## 4. Twisted winding in the lifted $\mathcal N=(2,2)$ models

### 4.1 Two-parameter $U(1)_1\times U(1)_2$ GLSM and Hori–Vafa mirror

We combine the cylinder of [David et al., §3](https://arxiv.org/pdf/hep-th/0111212) with a weighted-projective realization of the torus. Write $P=p_1+ip_2$, $P\sim P+2\pi i$, $R=\sqrt{\alpha' k}$ and $R_q=R/N$. In the charge rows $Q_1,Q_2$ the five chiral fields are ordered as $(X_1,X_2,X_3,P_0,\Phi_{-N})$. Let $d=-Q_{1,P_0}$, $d_j=d/Q_{1,X_j}$ and $q_j=1/d_j$. The unique positively charged $X_j$ under $Q_2$ is $X_{\rm tw}$, with $m=m_{\rm ch}=Q_{2,X_{\rm tw}}$ and $d_{\rm tw}=N$.

The GLSM superpotential and the proposed mirror polynomial are
$$
\begin{aligned}
 W_{\rm GLSM}&=P_0\left(\sum_{j\ne {\rm tw}} X_j^{d_j}+\Phi_{-N}^{m}X_{\rm tw}^{N}
             +\delta_{N,2}\psi X_1^2X_2^2\right),\\
 W&=W_0+\mu u_{\rm tw}^m,\qquad
 W_0=\sum_{j=1}^3 u_j^{d_j}+a u_1u_2u_3 .
\end{aligned}
$$
Here $a=e^{t_1/d}$ and $\mu=e^{-Y_P/N}$ as derived below. The complex-structure parameter $\psi$ in $G2$ does not enter the mirror polynomial. **The Family B rows specify tuned finite deformations.** A first-order identification in the chiral ring does not select them (§4.3).

| Model | $(s_g,s_3)$ | $Q_1$ | $Q_2$ | $(d_1,d_2,d_3)$ | $W-W_0$ |
|---|---|---|---|---|---|
| $G2$ ($N=2$) | $(0,1),(1,1)$ | $(1,1,2,-4,0)$ | $(0,0,1,0,-2)$ | $(4,4,2)$ | $\mu u_3$ |
| $G3$ ($N=3$) | $(1,0)$ | $(1,1,1,-3,0)$ | $(0,0,1,0,-3)$ | $(3,3,3)$ | $\mu u_3$ |
| $G3$ ($N=3$) | $(0,1)$ | $(1,1,1,-3,0)$ | $(0,0,2,0,-3)$ | $(3,3,3)$ | **Tuned** $\mu u_3^2$ |
| $G4$ ($N=4$) | $(1,1)$ | $(1,1,2,-4,0)$ | $(0,1,0,0,-4)$ | $(4,4,2)$ | $\mu u_2$ |
| $G4$ ($N=4$) | $(0,1)$ | $(1,1,2,-4,0)$ | $(0,3,0,0,-4)$ | $(4,4,2)$ | **Tuned** $\mu u_2^3$ |
| $G5$ ($N=6$) | $(1,1)$ | $(1,2,3,-6,0)$ | $(1,0,0,0,-6)$ | $(6,3,2)$ | $\mu u_1$ |
| $G5$ ($N=6$) | $(0,1)$ | $(1,2,3,-6,0)$ | $(5,0,0,0,-6)$ | $(6,3,2)$ | **Tuned** $\mu u_1^5$ |

Define $m_{\rm sum}=N-m$. The charge sums are $\sum_i Q_{1,i}=0$ and $\sum_i Q_{2,i}=-m_{\rm sum}$. In $G2$, $d=4$ even though $N=2$.

**The lift.** The cylinder shifts as $P\mapsto P+i\alpha_2$ under $U(1)_2$ and is neutral under $U(1)_1$. The D-term equations are
$$
 \sum_i Q_{1,i}|\phi_i|^2=\xi_1=\Re t_1,\qquad
 \sum_i Q_{2,i}|\phi_i|^2+kp_1=0.
$$
In the normalization of [David et al., eq. (3.6)](https://arxiv.org/pdf/hep-th/0111212), the one-loop FI shift is $p_1(\Lambda)=p_1(\Lambda_0)+(m_{\rm sum}/k)\log(\Lambda/\Lambda_0)$. We use increasing $p_1$ for the UV and decreasing $p_1$ for the IR in the Liouville interpretation of a relevant perturbation.

At $p_1\gg0$ and bounded $X_{\rm tw}$, $|\Phi_{-N}|\sim\sqrt{kp_1/N}$. Fixing its phase leaves the identification
$$X_{\rm tw}\mapsto e^{2\pi i m/N}X_{\rm tw},\qquad p_2\mapsto p_2+2\pi/N.$$
In the geometric phase $\xi_1>0$, the nonzero $\Phi_{-N}$ can be absorbed into $X_{\rm tw}$ in the hypersurface equation. On a smooth elliptic curve the residue one-form picks up the same phase as $X_{\rm tw}$, since the polynomial is invariant and the ambient volume form has that phase. The number of fixed points of the rotation on the torus is $|1-e^{2\pi i m/N}|^2=4,3,2,1$ for $N=2,3,4,6$ respectively. The shift makes the combined action free. For $m=N-1$ the rotation has the opposite orientation. Taking the inverse generator gives the positive rotation and negative shift, consistent with the leading winding $w_3+r/N=-1/N$. The circle **before** the quotient has radius $R=\sqrt{\alpha'k}$. The elementary shift has length $2\pi R_q=2\pi R/N$.

This gives the desired quotient action. To identify it with the UV CFT we assume the torus metric flows to the flat representative of its Kähler class. The hypersurface equation alone does not control the rate of this flow relative to the winding coupling. The lift also uses a linear dilaton, absent in the original flat compactification.

**Mirror prescription.** We use the hypersurface construction of [Hori and Vafa, §7](https://arxiv.org/pdf/hep-th/0002222), the compact LG polynomials of [Vafa, §4.1](https://arxiv.org/pdf/hep-th/0111051) for $N=3,4,6$, and the dual cylinder of [David et al., §3.2](https://arxiv.org/pdf/hep-th/0111212). Denote the dual variable by $Y_P$. Asymptotically $\Re Y_P\sim kp_1$, while $\Im Y_P$ is the dual angle. With $y_i=e^{-Y_i}$, take
$$
 \prod_i y_i^{Q_{1,i}}=e^{-t_1},\qquad
 \prod_i y_i^{Q_{2,i}}=e^{Y_P},\qquad
 y_j=u_j^{d_j}\quad(j=1,2,3).
$$
Solving the constraints gives $y_0=a u_1u_2u_3$ with $a=e^{t_1/d}$ and $y_\Phi=\mu u_{\rm tw}^{m}$ with $\mu=e^{-Y_P/N}$. Thus $\sum_i y_i$ gives the polynomial $W$ in the table. Here $a$ is the mirror parameter associated to the torus Kähler modulus. We use the polynomial extension in the compact variables, including the loci $u_i=0$. The toric constraints on nonzero $y_i$ alone do not determine the physics at those loci. Section 4.3 also analyzes the corresponding classical GLSM equations.

**Phase group.** The quotient is by $H$ acting on the $N$-fold cover of the dual angle. With $k_j\in\mathbb Z_{d_j}$ and $n\in\mathbb Z_N$, let $u_j\mapsto e^{2\pi i k_j/d_j}u_j$ and $Y_P\mapsto Y_P+2\pi i n$. The five $y_i$ are preserved precisely when
$$\sum_j k_j/d_j\in\mathbb Z,\qquad n\equiv m k_{\rm tw}\pmod N.$$
Let $G_1$ be the subgroup $n=0$ and $\omega=e^{2\pi i/3}$. Below each generator lists the three phases followed by **$n$**.

| Model | Generator of $G_1$ | Additional generator | $H$ |
|---|---|---|---|
| $G2$ | $(i,-i,1,0)$ | $(1,-1,-1,1)$ | $\mathbb Z_4\times\mathbb Z_2$ |
| $G3$ | $(\omega,\omega^{-1},1,0)$ | $(\omega,\omega,\omega,m)$ | $\mathbb Z_3\times\mathbb Z_3$ |
| $G4$ | $(-1,1,-1,0)$ | $(i,i,-1,m)$ | $\mathbb Z_2\times\mathbb Z_4$ |
| $G5$ | Identity | $(e^{2\pi i/6},e^{2\pi i/3},-1,m)$ | $\mathbb Z_6$ |

**Chiral GSO parity.** Set $\eta=+1$ for $s_g=1$ and $\eta=-1$ for $s_g=0$. Then $m\equiv\eta\pmod N$ in all eight Class I choices. On the mirror variables use
$$
 (-1)^{F_L}:\quad u_j\mapsto e^{i\pi (Ns_g-s_3)q_j}u_j,\qquad
 Y_P\mapsto Y_P-i\pi\eta s_3.
$$
The square has $k_j=Ns_g-s_3\pmod{d_j}$ and $n=-\eta s_3\pmod N$, hence belongs to $H$. Each term of $W_0$ has weight one, so $W_0$ is odd by the spin condition. For a minimal monomial $\mathcal O_r$ of weight $r/N$ with the $H$-phase of $u_{\rm tw}^r$, the invariant $e^{-\eta(Nw_3+r)Y_P/N}\mathcal O_r$ acquires the phase
$$e^{i\pi s_3(Nw_3+r)/N}e^{i\pi r(s_g-s_3/N)}=(-1)^{s_3w_3+s_gr}.$$
This matches the (Sc,Sc) selection rule of [Acharya et al., §2.2](https://arxiv.org/pdf/2010.02933). In particular $y_\Phi$ is odd. The script checks the phases for $0\le r<N$ and $-3\le w_3\le3$ in the eight models (210 cases). This tests the grading of these operators. It does not identify their finite couplings.

**Relevance threshold.** The leading mode has $|w_3+r/N|=1/N$. Its undressed holomorphic weight is
$$h=\frac{m}{2N}+\frac{k}{4N^2},\qquad h<\tfrac12\quad\Longleftrightarrow\quad k<2N(N-m)=2Nm_{\rm sum}.$$
This is also the threshold obtained from the Liouville dressing. Take $X^4=\sqrt{k\alpha'}\,p_1$ and $V_{\rm UV}=-m_{\rm sum}/\sqrt{k\alpha'}$, so that $\hat c_{\rm UV}=2+2m_{\rm sum}^2/k$ in the convention $\hat c=c/3$. The factor $e^{-\alpha X^4}$ with $s=\alpha\sqrt{\alpha'}$ contributes $s m_{\rm sum}/(2\sqrt{k})-s^2/4$ to $h$. The equation for total weight $1/2$ has roots $s=\sqrt{k}/N$ and $s=2m_{\rm sum}/\sqrt{k}-\sqrt{k}/N$. The first gives the displayed $\mu$ dependence and the second vanishes at $k_{\rm crit}$. We compare the **leading twisted** bounds to [Acharya et al., Table 2](https://arxiv.org/pdf/2010.02933), which also contains other sectors.

The radius columns are spectral thresholds. The IR columns depend on the **specified finite superpotential** at fixed $\mu\ne0$. We take generic $a\ne0$ away from the discriminants $a^3=-27$ ($G3$), $a^4=64$ ($G2,G4$) and $a^6=432$ ($G5$). B0 denotes a degenerate point at the origin. Its entry lists the local minimal-model sector, central charge $c$ and multiplicity $\nu_0$. The last column counts simple critical points. All counts are before the finite mirror quotient.

| $N$ | $(s_g,s_3)$ | $(m,m_{\rm sum})$ | $k_{\rm crit}$ | $R_{\rm crit}/\sqrt{\alpha'}$ | Specified $W$ | B0 sector $(c,\nu_0)$ | Massive |
|---|---|---|---|---|---|---|---|
| 2 | $(0,1),(1,1)$ | $(1,1)$ | $4$ | $2$ | $W_0+\mu u_3$ | — | 9 |
| 3 | $(1,0)$ | $(1,2)$ | $12$ | $2\sqrt{3}$ | $W_0+\mu u_3$ | — | 8 |
| 3 | $(0,1)$ | $(2,1)$ | $6$ | $\sqrt{6}$ | **Tuned** $W_0+\mu u_3^2$ | $A_1^2$ $(2,4)$ | 4 |
| 4 | $(1,1)$ | $(1,3)$ | $24$ | $2\sqrt{6}$ | $W_0+\mu u_2$ | — | 9 |
| 4 | $(0,1)$ | $(3,1)$ | $8$ | $2\sqrt{2}$ | **Tuned** $W_0+\mu u_2^3$ | $A_2\times A_1$ $(5/2,6)$ | 3 |
| 6 | $(1,1)$ | $(1,5)$ | $60$ | $2\sqrt{15}$ | $W_0+\mu u_1$ | — | 10 |
| 6 | $(0,1)$ | $(5,1)$ | $12$ | $2\sqrt{3}$ | **Tuned** $W_0+\mu u_1^5$ | $A_3\times A_1$ $(14/5,8)$ | 2 |

For the three tuned rows ($s_g=0$, $s_3=1$, $N=3,4,6$) the leading window is $\sqrt N<R/\sqrt{\alpha'}<\sqrt{2N}$. The upper bound is the onset of relevance for the leading mode, and the lower bound is the next twist threshold. Even in this window the leading tachyon does not determine the branch with $\hat c=1-2/[N(N-1)]$. Section 4.3 compares finite representatives of that same class.

To relate the table to §2, at $R=N\sqrt{\alpha'}$ the $s_g=1$ mode has $k=N^2<2N(N-1)$ for $N=3,4,6$, so it is relevant and the linear models apply under the lift assumptions. For $N=2$ this is the threshold itself. At the covering self-dual radius $R=\sqrt{\alpha'}$ we have $k=1$, below the leading window of every tuned row. Several modes are then relevant. Section 3 isolates the untwisted one for $s_3=1$, and §4.3 treats only the specified twisted potentials.

### 4.2 Critical points and the GLSM saddle check for the specified polynomials

Here $W=W_0+\mu t^m$ with $t=u_{\rm tw}$, including **only the tuned representative for Family B**. Hold $Y_P$ fixed and write
$$
 W=t^N+v^p+w^q+a t v w+\mu t^m,\qquad
 \frac1p+\frac1q=1-\frac1N .
$$
The variables $v,w$ are the other two $u_j$ in their original order. For $t=0$ the only candidate is the origin. It is critical precisely for $m>1$ (B0, §4.3). For $t\ne0$ the $v,w$ equations are $p v^{p-1}=-atw$, $q w^{q-1}=-atv$. Either $v=w=0$ (B1), or both are nonzero (B2). In both cases eliminating $v,w$ gives
$$F(t)=B t^N+\mu t^m,\qquad B=1+\frac{a v w}{N t^{N-1}} .$$
On B1, $B=1$. For B2 the solutions at fixed $t\ne0$ are as follows.

| $N$ | $(p,q)$ | B2 coordinates | $B$ on B2 | Number per $B$ |
|---|---|---|---|---|
| 2 | $(4,4)$ | $w=\rho v$, $\rho^4=1$, $v^2=-a\rho t/4$ | $1-\rho^2 a^2/8$ | 4 for each $\rho^2=\pm1$ |
| 3 | $(3,3)$ | $w=\rho v$, $\rho^3=1$, $v=-a\rho t/3$ | $1+a^3/27$ | 3 |
| 4 | $(4,2)$ | $v=\pm a t/\sqrt8$, $w=-atv/2$ | $1-a^4/64$ | 2 |
| 6 | $(3,2)$ | $v=a^2 t^2/6$, $w=-atv/2$ | $1-a^6/432$ | 1 |

For $B\ne0$, $F'(t)=0$ at $t\ne0$ gives exactly $N-m$ distinct solutions per choice, with
$$
 t^{N-m}=-\frac{m\mu}{NB},\qquad W_* = \frac{N-m}{N}\mu t^m,\qquad
 W_*^{N-m}=\left(\frac{N-m}{N}\right)^{N-m}\left(-\frac{m}{NB}\right)^m e^{-Y_P}.
$$
These points are simple. The determinant of the $v,w$ Hessian block is $-a^2t^2$ on B1 and $[(p-1)(q-1)-1]a^2t^2$ on B2. Both are nonzero under the assumptions in §4.1. The remaining Schur complement is $F''(t)=N(N-m)B t^{N-2}\ne0$. This yields $9,8,9,10$ simple points for the linear models and $4,3,2$ away from the origin for the tuned $N=3,4,6$ models. For instance, at $N=3$, $m=2$, B1 has $W_*=4e^{-Y_P}/27$ and B2 has $W_*=108e^{-Y_P}/(27+a^3)^2$. Including the B0 multiplicities from §4.3, the total in each model equals the UV Jacobian-ring dimension $\nu(W_0)=\prod_j(d_j-1)$.

**What is checked by the Coulomb equations.** At fixed dual parameter $Y_P$ the one-loop twisted superpotential for nonzero $z_i=Q_{1,i}\sigma_1+Q_{2,i}\sigma_2$ is
$$\widetilde W_{\rm eff}=-\sum_i z_i(\log z_i-1)-t_1\sigma_1+Y_P\sigma_2.$$
The exponentiated saddle equations are $\prod_i z_i^{Q_{1,i}}=e^{-t_1}$ and $\prod_i z_i^{Q_{2,i}}=e^{Y_P}$. On B2 set $\sigma_1=-y_0/d$, $\sigma_2=-y_\Phi/N$. Then $u_j\partial_{u_j}W=d_j y_j+y_0+m\delta_{j,\rm tw} y_\Phi=0$ gives $z_i=y_i$ for all five fields. This solves the two equations by construction. On consistent logarithm branches the saddle value is $\sum_i z_i=-m_{\rm sum}\sigma_2=W_*$.

On B1, $\sigma_1=0$ and some $z_i$ vanish. Only the reduced $\sigma_2$ equation involving $Q_{2,i}\ne0$ is used, with the same value $-m_{\rm sum}\sigma_2$. Substitution of $\log 0$ into the full two-variable potential would be invalid. B0 requires the local polynomial or the Higgs analysis and is outside this logarithmic check.

[verify_pc007460.py](verify_pc007460.py) solves the mirror gradients and the applicable GLSM equations by Newton iteration at sample complex parameters. For 15 B1/B2 comparisons across the seven polynomials, it tests the complex ratio $\widetilde W_{\rm eff}/W_*$ after matching the $m_{\rm sum}$-th root, and tests its $m_{\rm sum}$-th power directly. The largest deviation from one in the recorded run is $4.10\times10^{-15}$. These checks test the chosen models, without selecting a representative for a physical tachyon.

### 4.3 Infrared phases and the choice of finite deformation

We first describe the models in §4.1, then vary the representative of the **same** leading Family B operator. We count critical points of $W$ in the three $u_j$ at fixed $\mu\ne0$. For a regular kinetic term a nonsingular Hessian makes these fields massive. This criterion concerns the transverse sector. It neither counts orbifold ground states nor implies a mass gap for the Liouville field.

#### Family A with $W=W_0+\mu u_{\rm tw}$

For $p_1<0$, the second D-term requires $|X_{\rm tw}|^2=N|\Phi_{-N}|^2+k|p_1|$. Denote the degree of the hypersurface by $d=-Q_{1,P_0}$, the first gauge charge of $X_{\rm tw}$ by $b=d/N$ and the real FI parameter by $\xi_1=\Re t_1$. The first D-term gives
$$d|P_0|^2\ \ge\ b k|p_1|-\xi_1.$$
At sufficiently negative $p_1$, $P_0$ and $X_{\rm tw}$ are both nonzero. The F-term $\partial_{\Phi_{-N}}W_{\rm GLSM}=P_0 X_{\rm tw}^{N}$ then excludes a classical supersymmetric Higgs solution. This is where the compact model differs from the noncompact twisted circle of [David et al.](https://arxiv.org/pdf/hep-th/0111212).

For generic nonzero $a$ the transverse points in §4.2 are massive. Their nonzero critical values have the form $C_\alpha(t_1)e^{-Y_P/m_{\rm sum}}$. In the effective description with asymptotically constant inverse metric this gives a wall proportional to $e^{-2kp_1/m_{\rm sum}}$. For $G3$ and large $\xi_1$, the approximation $a u_1u_2\simeq-\mu$ to $\partial_{u_3}W=0$ near $u_3=0$ suggests a local, approximately flat region for $|\mu/a|\ll1$. This estimate fails around $k|p_1|\sim\xi_1$. It does not determine an interpolating metric.

At $a=0$ the displayed polynomial factorizes. The two untouched powers give $A_1^2,A_2,A_1$ for $N=3,4,6$ respectively, using $A_j$ for the LG model with power $j+2$ (yielding $2,3,5$ degenerate critical points of multiplicities $4,3,2$ and $c=2,3/2,1$, respectively). For $N=2$ the linear term translates the quadratic field, $u_3^2+\mu u_3=(u_3+\mu/2)^2-\mu^2/4$, leaving $u_1^4+u_2^4$ ($A_2^2$, a single degenerate critical point at $(0,0,-\mu/2)$ of multiplicity $9$, Hessian rank $1$ and $c=3$). Thus the massive count for $N=2$ also requires generic nonsingular $a\ne0$ (away from $a=0$ and $a^4=64$). Exact symbolic elimination over $\mathbb Q[u_1,u_2,u_3,a]$ in [verify_pc007460.py](verify_pc007460.py) yields $(a^4)$ for all four linear models ($N=2,3,4,6$), certifying that $a=0$ is the unique finite degeneracy locus alongside the UV discriminants $a^4=64$ ($N=2,4$), $a^3=-27$ ($N=3$) and $a^6=432$ ($N=6$). At special moduli a polynomial can represent a vanishing UV class, so this factorization alone does not identify a normalized physical tachyon there. Indeed, [verify_pc007460.py](verify_pc007460.py) confirms that for $N=3,4,6$ ($m=1$), $u_{\rm tw}$ is the unique $H$-invariant, GSO-odd monomial of UV weight at most one and remains nonzero in $\mathrm{Jac}(W_0|_{a=0})$. For $N=2$, the two allowed weight-$1/2$ monomials are $u_3$ and $u_1u_2$, related by $\partial_{u_3}W_0=2u_3+au_1u_2$; at $a\ne0$ the shift $u_3\mapsto u_3-c\mu/2$ maps $W_0+\mu u_3$ to $W_0+\mu((1-c)u_3-\tfrac{ac}{2}u_1u_2)$ up to the fixed-$\mu$ constant $\tfrac{c(c-2)}{4}\mu^2$ (so all normalized first-order combinations retain the $9$ simple points), whereas at $a=0$, $[u_3]$ vanishes in $\mathrm{Jac}(W_0|_{a=0})$ while $[u_1u_2]$ remains nonzero and $W_0|_{a=0}+\tilde\mu u_1u_2$ has $9$ simple points.

#### Family B with the tuned $W_{\rm tun}=W_0+\mu u_{\rm tw}^{N-1}$

Here $(s_g,s_3)=(0,1)$, $N=3,4,6$, $r=N-1$, $w_3=-1$ and $m_{\rm sum}=1$. In **this GLSM** the factor $\Phi_{-N}^{N-1}$ makes $\partial_{\Phi_{-N}}W_{\rm GLSM}$ vanish at $\Phi_{-N}=0$. Since $Q_{1,\rm tw}=1$ and $d=N$, the classical D- and F-equations admit
$$
 |X_{\rm tw}|^2=\frac{k|p_1|}{N-1},\qquad
 |P_0|^2=\frac{k|p_1|/(N-1)-\xi_1}{N},
 \qquad \Phi_{-N}=X_{i\ne\mathrm{tw}}=0
$$
for $p_1<0$ and $k|p_1|>(N-1)\xi_1$. The remaining identification is generated by $(\alpha_1,\alpha_2)=(2\pi/N,-2\pi/[N(N-1)])$. It has order $N(N-1)$ and acts freely through the shift $p_2\mapsto p_2+\alpha_2$. The nonzero background fields multiply the superpotential of the other fields by nonzero coefficients, leaving their powers $d_{i\ne\rm tw}$ and the power $N-1$ of $\Phi_{-N}$.

In the mirror let $t=u_{\rm tw}$ and write the other variables as $v,w$ with powers $p,q$. Then
$$W_0=t^N+v^p+w^q+a t v w,\qquad
(t,v,w)=(u_3,u_1,u_2),\ (u_2,u_1,u_3),\ (u_1,u_2,u_3)$$
in order of increasing $N$. Thus $1/p+1/q=1-1/N$. Near the tuned origin (B0), the principal polynomial is $\mu t^{N-1}+v^p+w^q$. The weights of $t^N$ and $tvw$ there are $N/(N-1)$ and $1+1/[N(N-1)]$, both greater than one. The principal polynomial has an isolated critical point. The higher-weight terms are irrelevant under the local LG scaling. Using the LG/minimal-model correspondence and [the quasihomogeneous central-charge formula](https://arxiv.org/pdf/hep-th/9304026), we obtain the local Jacobian multiplicity and charge
$$
 \nu_0=(N-2)(p-1)(q-1),\qquad
 \hat c_{\rm B0}=\sum_{d'\in(N-1,p,q)}\left(1-\frac{2}{d'}\right)
 =1-\frac{2}{N(N-1)} .
$$
The sum counts all three fields, including repeated exponents. This gives the tuned B0 entries of §4.1. The next winding threshold at $R/\sqrt{\alpha'}=\sqrt N$ bounds the leading window from below. It does **not** ensure that this choice of finite potential is selected.

#### What the leading chiral class fixes

At first order, a holomorphic change of fields changes the perturbing polynomial by an element of the ideal $(\partial W_0)$. Put $M=t^{N-1}$ and work in the UV ring
$$\mathrm{Jac}(W_0)=\mathbb C[t,v,w]/(\partial_t W_0,\partial_v W_0,\partial_w W_0).$$
All the other listed leading monomials represent multiples of $[M]$ when $a\ne0$. The last two columns give, in order, their coefficients in the **UV ring** and their scaling weights at the **tuned IR origin**.

| $N$ and $M$ | Other monomials $B$ at $r=N-1$ | $\kappa$ in $[B]=\kappa [M]$ | B0 weights of $B$ |
|---|---|---|---|
| $3$, $u_3^2$ | $u_1u_2$ | $-3/a$ | $2/3$ |
| $4$, $u_2^3$ | $u_1u_3$, $u_1^2u_2$ | $-4/a$, $8/a^2$ | $3/4$, $5/6$ |
| $6$, $u_1^5$ | $u_2u_3$, $u_1u_2^2$, $u_1^2u_3$, $u_1^3u_2$ | $-6/a$, $12/a^2$, $-36/a^3$, $72/a^4$ | $5/6$, $13/15$, $9/10$, $14/15$ |

In particular $a v w\equiv-N M$ by $\partial_t W_0$. To see all relations in this subspace, assign integer degrees $N/d_i$ to $u_i$. The monomials have degree $N-1$ and the same $H$ character as $M$. A multiplier of $\partial_{u_i} W_0$ must therefore have degree $N/d_i-1$ and give that character. With $W_i=\partial_{u_i}W_0$, the allowed products are

* $N=3$ gives $W_3$.
* $N=4$ gives $W_2,\ u_1W_3$.
* $N=6$ gives $W_1,\ u_2W_3,\ u_1W_2,\ u_1^2W_3$.

In each row, order the monomials starting with $M$ followed by the displayed $B$'s. Each product relates a successive pair with coefficients $(d_i,a)$. This gives the listed ratios and leaves one nonzero class for $a\ne0$. At $a=0$, $M=\partial_t W_0/N$, so the normalization by $[M]$ breaks down.

Compare the tuned polynomial with the finite deformation
$$
 W_{\rm alt}=W_0+\mu\left(\frac{M}{2}-\frac{a}{2N}v w\right)
 =W_{\rm tun}-\frac{\mu}{2N}\partial_t W_0.
$$
This preserves the **normalization** of the first-order class. In Family B, $\mu$ transforms as $t$ under $H$ and under the proposed GSO action. Both dressed terms are $H$-invariant and GSO-odd, since $tvw$ and $t^N$ have these properties. The equivariant translation of $t$ gives
$$
 W_{\rm tun}\left(t-\frac{\mu}{2N},v,w\right)
 =W_{\rm alt}(t,v,w)-\frac{3(N-1)}{8N}\mu^2 t^{N-2}+O(\mu^3).
$$
For $N=3$ the difference is exactly $-\mu^2 u_3/4+5\mu^3/216$. The last term is constant only at fixed $Y_P$. With the induced terms retained this is just a change of coordinates, moving the tuned degenerate point to $(t,v,w)=(\mu/(2N),0,0)$. Dropping them defines a different path in coupling space. In particular $\mu^2 t^{N-2}$ is allowed by the same symmetries. Its polynomial factor has nonzero UV class since $[t][t^{N-2}]=[M]\ne0$.

This distinction matters even in the leading window $N<k<2N$. The **undressed** mode with $r=N-2,w_3=-1$ has
$$h=\frac{N-2}{2N}+\frac{k}{N^2}=\frac12+\frac{k-N}{N^2}>\frac12 .$$
Thus there is no need to turn on a second relevant bare tachyon to obtain the ambiguity in the lifted polynomials. In that description, the real exponential in $\mu^2$ contributes $1/N-k/N^2$ by the dressing formula in §4.1, bringing the weight to $1/2$. The UV class specifies the first derivative of the deformation. We do not compute the physical contact terms at second order or otherwise select the tuned path.

#### Explicit comparison of critical points

For $N=3$ write $(x,y,z)=(u_1,u_2,u_3)$ and set $\mu=1$ by $u_j\mapsto\mu^{N/d_j}u_j$. This multiplies each potential by $\mu^N$ and is invertible for $\mu\ne0$, also for $N=4,6$. The alternative potential at $N=3$ has gradient
$$
 (3x^2+a y s,\ 3y^2+a x s,\ 3z^2+z+a xy),\qquad s=z-1/6 .
$$
Multiplying the first equation by $x$ and the second by $y$ and subtracting gives $x^3=y^3$. On the axis $x=y=0$, $z=0,-1/3$ and the Hessian determinant is $-a^2 s^2(6z+1)\ne0$. Otherwise $y=\rho x$, $\rho^3=1$, $x=-a\rho s/3$ and
$$
 P(z)=3z^2+z+\frac{a^3}{9}(z-1/6)^2=0,\qquad
 \operatorname{disc} P=1-\frac{a^3}{9}.
$$
Here $P(1/6)=1/4$ and the full Hessian determinant at these solutions is $3a^2s^2P'(z)$. For $a\ne0$ and $a^3\notin\{-27,9\}$ there are two distinct roots, each giving three distinct points (symbolic elimination of $(u_1,u_2,u_3)$ from $(\partial W_{\rm alt},\det\mathrm{Hess}\,W_{\rm alt})$ in [verify_family_b.py](verify_family_b.py) independently yields $a^4(a^3-9)$). In particular the discriminants at $a=1,2$ are $8/9,1/9$. Thus **all $2+3\cdot 2=8$ points are massive**. For example, at $a=2$ the off-axis triples are $(\rho/5,\rho^2/5,-2/15)$ and $(\rho/7,\rho^2/7,-1/21)$ for $\rho^3=1$. Their respective Hessian determinants are $-9/25$ and $9/49$. Checking the whole critical locus rules out a displaced degenerate point as well.

The change at $N=4,6$ can already be seen locally. In $W_{\rm alt}$ the Hessian block for $v,w$ has determinant $-(a\mu/(2N))^2$ at the origin. The unique local solution of their stationary equations is $v=w=0$, leaving $t^N+\mu t^{N-1}/2$ with multiplicity $N-2$. Only the power $N-1$ of $t$ remains in the local scaling limit. Thus the alternative origin has $\hat c=1-2/(N-1)$, giving $1/3$ and $3/5$ in place of the tuned $5/6$ and $14/15$.

The table records exact checks on the full LG cover at **each** of $a=1$ and $a=2$. The columns count the origin separately so that a simple origin is counted just once.

| $N$ | Tuned origin multiplicity | Other simple points | Alternative origin multiplicity | Other simple points | Total multiplicity in either model |
|---|---|---|---|---|---|
| 3 | 4 | 4 | 1 | 7 | 8 |
| 4 | 6 | 3 | 2 | 7 | 9 |
| 6 | 8 | 2 | 4 | 6 | 10 |

[verify_family_b.py](verify_family_b.py) computes the dimension $D$ of the gradient quotient over the rationals using standard monomials. Adjoining $t^D$ retains just the factors supported on $t=0$ because $t$ is invertible on the other factors and nilpotent of index at most $D$ on these. The script checks that all $u_i^D$ vanish in the restricted quotient, proving that its support is the origin. Adding the Hessian determinant to the original gradient ideal separately gives the unit ideal for the $N=3$ alternative and support only at the origin in the other cases. The [independent elimination in the report](report.md) gives the same counts using one polynomial in one variable. Neither check assumes that both paths are realized by the same microscopic RG prescription.

#### Conditional staircase at smaller radii

As a further restriction, take only
$$W=W_0+\sum_{r=r_{\min}}^{N-1}c_r\mu^{N-r}t^r,\qquad c_{r_{\min}}\ne0 .$$
The $w_3=-1$ state with twist $r$ has $h=r/(2N)+k(N-r)^2/(4N^2)$ and becomes relevant for $k<2N/(N-r)$. The windows below **assume** that $r_{\min}$ is the smallest relevant $r$ and that all other representatives and additional contact terms are absent in these coordinates. Crossing a threshold does not force a coupling to be present. Rescaling $t=\mu^{-(N-r_{\min})/r_{\min}}\tilde t$ suppresses each higher power by $\mu^{N(1-r/r_{\min})}$ as $|\mu|\to\infty$, as well as suppressing $atvw$. For $r_{\min}\ge2$ the resulting principal powers are $(r_{\min},p,q)$. For $r_{\min}=1$ the origin is no longer critical. For generic coefficients and nonsingular $a\ne0$ the remaining transverse critical points are simple, as for the linear deformation. These are conditional results for this polynomial family.

| $N$ | $R/\sqrt{\alpha'}$ window | $r_{\min}$ | Local sector in this family | $\hat c$ |
|---|---|---|---|---|
| 3 | $(\sqrt{3},\sqrt{6})$ | 2 | $A_1^2$ | $2/3$ |
| 3 | $(0,\sqrt{3})$ | 1 | Massive | $0$ |
| 4 | $(2,2\sqrt{2})$ | 3 | $A_2\times A_1$ | $5/6$ |
| 4 | $(\sqrt{8/3},2)$ | 2 | $A_2$ | $1/2$ |
| 4 | $(0,\sqrt{8/3})$ | 1 | Massive | $0$ |
| 6 | $(\sqrt{6},2\sqrt{3})$ | 5 | $A_3\times A_1$ | $14/15$ |
| 6 | $(2,\sqrt{6})$ | 4 | $A_2\times A_1$ | $5/6$ |
| 6 | $(\sqrt{3},2)$ | 3 | $A_1^2$ | $2/3$ |
| 6 | $(\sqrt{12/5},\sqrt{3})$ | 2 | $A_1$ | $1/3$ |
| 6 | $(0,\sqrt{12/5})$ | 1 | Massive | $0$ |

In addition to the leading representatives above, the monomial enumeration in [verify_pc007460.py](verify_pc007460.py) gives the following further $H$-invariant, GSO-odd terms after dressing by $\mu^{N-r}$, of weight at most one in the respective scaling. This lists polynomials before reduction modulo $\partial W_0$.

* For $N=4$ and $r=2$ one also has $u_1^2$.
* For $N=6$ the extra monomials are $u_2^2,u_1u_3,u_1^2u_2$ at $r=4$, $u_3,u_1u_2$ at $r=3$ and $u_2$ at $r=2$.

Below $R/\sqrt{\alpha'}=\sqrt2$ an untwisted perturbation is also relevant (§3) and is omitted here. With dynamical $Y_P$ the minimal-model charge is only one contribution. If the asymptotic theory is a product with a linear-dilaton cylinder in the conventions of §4.1, charge balance would require $1+2\alpha' V_{\rm IR}^2+\hat c_{\rm B0}=2+2/k$ for Family B. We have not derived an interpolating metric or dilaton.

### 4.4 Fixed-point coordinates and mirror-map checks

For $G3$ ($N=3$), set $\omega=e^{2\pi i/3}$ and
$$x=u_3+u_1+u_2,\quad y=u_3+\omega u_1+\omega^2u_2,\quad z=u_3+\omega^2u_1+\omega u_2.$$
The generator $(\omega,\omega^{-1},1)$ of $G_1$ permutes $(x,y,z)$ cyclically. The Fourier change of coordinates gives
$$
 x^3+y^3+z^3+a_2xyz+\mu_2(x+y+z)
 =(3+a_2)\left[\sum_{j=1}^3u_j^3+\frac{18-3a_2}{3+a_2}u_1u_2u_3+
 \frac{3\mu_2}{3+a_2}u_3\right].
$$
Thus the linear $\mu u_3$ is the symmetric combination in the fixed-point polynomial of [Vafa, §4.1](https://arxiv.org/pdf/hep-th/0111051), up to normalization. With $a=(18-3a_2)/(3+a_2)$, $a_2=6,6\omega,6\omega^2$ gives $a=0,6\omega^2,6\omega$ respectively. This illustrates why specifying the deformation as well as the modulus matters.

For Family B, $9u_3^2=(x+y+z)^2$, while $9u_1u_2=x^2+y^2+z^2-xy-yz-zx$. These are different quadratic polynomials. At $a\ne0$ their UV classes are proportional as in §4.3. The change of coordinates does not select between finite deformations or justify reading off independent tachyon couplings from the cross terms.

**Modular consistency checks.** We compare the $j$-invariants of the three elliptic families to a modular series. These tests concern the undeformed curves. They do not fix a physical contact term or distinguish branches of the inverse mirror map that share a $j$-invariant. Put $Q=e^{2\pi i\rho}$ with fractional powers defined using $\rho$.

* For the cubic use $a_2=-3A(Q)/C(Q)$ with $A(Q)=\sum_{m,n\in\mathbb Z}Q^{m^2+mn+n^2}$ and $C(Q)$ given by the same sum with $m,n$ replaced by $m+1/3,n+1/3$. Then compare $j_3=-[a_2(a_2^3-216)/(a_2^3+27)]^3$.
* For the quartic $x^4+y^4+z^2+a_2xyz=0$, completing the square gives a double cover with quartic $x^4+\mu_4x^2+1$ at $y=1$, where $\mu_4=-a_2^2/4$. Use $\mu_4=2(\vartheta_3^4+\vartheta_4^4)/\vartheta_2^4$ with nome $e^{i\pi\rho}$ and $j_4=16(\mu_4^2+12)^3/(\mu_4^2-4)^2$.
* For $x^6+y^3+z^2+a_2xyz=0$, completing the square and depressing the cubic gives $j_6=a_2^{12}/(a_2^6-432)$. We test $a_2^6/432=2E_4^{3/2}/(E_4^{3/2}+E_6)$.

At $\rho=0.25+0.55i$, [verify_pc007460.py](verify_pc007460.py) uses $j_{\rm ref}=E_4^3/\eta^{24}$ truncated at $M=50$, with $|j_{\rm ref}|\simeq1.26\times10^4$. The table gives absolute errors $|j_N-j_{\rm ref}|$, with relative errors in parentheses. The cubic sums run over $-M\le m,n\le M$. The theta and Eisenstein series use $M$ terms in their positive-index sums. The plateaus include double-precision roundoff.

| Truncation $M$ | Cubic ($N=3$) | Quartic ($N=4$) | Sextic ($N=6$) |
|---:|---:|---:|---:|
| $1$ | $1.41\times 10^{2}$ ($1.12\times 10^{-2}$) | $2.11\times 10^{4}$ ($1.67$) | $1.23\times 10^{4}$ ($9.72\times 10^{-1}$) |
| $2$ | $2.27\times 10^{-3}$ ($1.79\times 10^{-7}$) | $1.09\times 10^{1}$ ($8.63\times 10^{-4}$) | $8.94\times 10^{3}$ ($7.07\times 10^{-1}$) |
| $3$ | $1.16\times 10^{-10}$ ($9.19\times 10^{-15}$) | $3.41\times 10^{-4}$ ($2.70\times 10^{-8}$) | $4.36\times 10^{3}$ ($3.44\times 10^{-1}$) |
| $6$ | $2.33\times 10^{-11}$ ($1.84\times 10^{-15}$) | $4.76\times 10^{-11}$ ($3.76\times 10^{-15}$) | $2.40$ ($1.90\times 10^{-4}$) |
| $10$ | $2.33\times 10^{-11}$ ($1.84\times 10^{-15}$) | $4.76\times 10^{-11}$ ($3.76\times 10^{-15}$) | $2.32\times 10^{-5}$ ($1.84\times 10^{-9}$) |
| $15$ | $2.33\times 10^{-11}$ ($1.84\times 10^{-15}$) | $4.76\times 10^{-11}$ ($3.76\times 10^{-15}$) | $8.03\times 10^{-11}$ ($6.35\times 10^{-15}$) |
| $25$ | $2.33\times 10^{-11}$ ($1.84\times 10^{-15}$) | $4.76\times 10^{-11}$ ($3.76\times 10^{-15}$) | $8.03\times 10^{-11}$ ($6.35\times 10^{-15}$) |

---

## 5. Class II models ($G2$ and $G4$)

For $(s_1,s_2)\ne(0,0)$ the twisted spectrum depends on the fixed point. Use the convention of [Acharya et al., §§2.3–2.4](https://arxiv.org/pdf/2010.02933). Write $(1-g^r)f_a=n_1^{(a)}e_1+n_2^{(a)}e_2$ and $d_a=(-1)^{n_1^{(a)}s_1+n_2^{(a)}s_2}$. In the NS-NS sector the (Sc,Sc) ground state uses $d_a(-1)^{w_3}=-1$ and the (V,V) state uses $+1$.

* For $G2$ with $(s_1,s_2)=(1,0)$, $f_1,f_3$ have grading $+1$ and $f_2,f_4$ have grading $-1$. The leading (Sc,Sc) windings are $-1/2$ and $+1/2$ respectively. Both bounds are $R/\sqrt{\alpha'}<2$.
* For $G4$ with $s_1=s_2=1$, in the $r=1$ sector $(1-g)f_1=0$ and $(1-g)f_4=e_1$. At $f_1$ the (Sc,Sc) mode with $w_3=-1$ has bound $R/\sqrt{\alpha'}<\sqrt{8/3}$ and the (V,V) mode with $w_3=0$ has bound $R/\sqrt{\alpha'}<2\sqrt2$. At $f_4$ the (Sc,Sc) mode with $w_3=0$ has bound $R/\sqrt{\alpha'}<2\sqrt6$. Thus in $2\sqrt2<R/\sqrt{\alpha'}<2\sqrt6$ the leading twisted instability is at $f_4$, including its conjugate in $r=3$. The $r=2$ threshold is lower.

These are spectrum statements. Agreement of a winding and a threshold with Class I is insufficient to import its finite superpotential or its infrared phase. A model implementing the Class II grading would be needed for that identification.

---

## 6. Scope and open questions

1. **Choice of deformation.** In Family B the minimal-model branch is a result for the tuned GLSM with mirror $W_0+\mu u_{\rm tw}^{N-1}$. The first-order chiral class, the projection and the threshold do not select the finite potential. Section 4.3 exhibits different outcomes at the same first order. A worldsheet prescription for the contact terms or other physical input would be needed to identify the path taken by a particular string perturbation.
2. **Lift and backreaction.** We study worldsheet RG and the Liouville interpretation used in the twisted-circle construction. Fixed-$\mu$ transverse critical points do not determine a CFT with dynamical $Y_P$. The UV metric matching, the interpolation to a possible new dilaton slope, stability of the resulting quotient and real-time evolution with gravity remain unresolved.
3. **Fixed points and spin structures.** The $N=3$ Fourier transform relates the displayed polynomials to a symmetric combination in a fixed-point basis. For $N=4,6$ the calculations concern the indicated $G_1$-invariant polynomials. We have no general map for independently perturbing individual fixed points and no separate GLSM enforcing the Class II grading $(-1)^{s_1 w_1+s_2 w_2}$.
4. **Critical radii.** The one-loop calculation for the untwisted mode at $R=\sqrt{2\alpha'}$ does not settle the marginal twisted operators at their respective thresholds. We do not compute their compact four-point contact amplitudes.

## Reproduction

Run these commands in the folder containing this file with Python 3, NumPy and SymPy.

```bash
python3 -B verify_family_b.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -B verify_pc007460.py
```

The first command prints the exact comparison in §4.3. The second includes it under `family_b_representatives` in [verify_results.json](verify_results.json), written beside the script, and also runs the spectrum, phase, critical-value, modular and one-loop checks. The critical-point counts use exact arithmetic and require no cutoff. Floating-point residuals can depend on the numerical libraries.

## References

- B. S. Acharya, G. Aldazabal, E. Andrés, A. Font, K. Narain and I. G. Zadeh, [*Stringy Tachyonic Instabilities of Non-Supersymmetric Ricci Flat Backgrounds*](https://arxiv.org/abs/2010.02933), JHEP 04 (2021) 026, §§2.2–2.4 and 5.
- J. R. David, M. Gutperle, M. Headrick and S. Minwalla, [*Closed String Tachyon Condensation on Twisted Circles*](https://arxiv.org/abs/hep-th/0111212), JHEP 02 (2002) 041, §3.
- C. Vafa, [*Mirror Symmetry and Closed String Tachyon Condensation*](https://arxiv.org/abs/hep-th/0111051), §4.1.
- K. Hori and C. Vafa, [*Mirror Symmetry*](https://arxiv.org/abs/hep-th/0002222), §7.
- E. Witten, [*On the Landau–Ginzburg Description of $N=2$ Minimal Models*](https://arxiv.org/abs/hep-th/9304026), especially the central-charge calculation for several superfields.
- Z. Bajnok, C. Dunning, L. Palla, G. Takács and F. Wágner, [*SUSY sine-Gordon theory as a perturbed conformal field theory and finite size effects*](https://arxiv.org/abs/hep-th/0309120).
- Á. Hegedűs, [*Finite volume spectrum of $N=1$ superminimal models perturbed by $\Phi_{13}$*](https://arxiv.org/abs/0710.2417), §2.1.
