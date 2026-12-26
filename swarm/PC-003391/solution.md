# PC-003391 · What chiral dispersion fixes in CP-odd wall transport

**Partial result.** The first-order shell shift used in the submission, **including both terms containing chiral differences**, follows from [Endo, Mura and Tsuji (EMT), Eq. (112)](https://arxiv.org/html/2607.28321v1#S5.SS3.SSS2). Consequently the split of this shift does not exhibit a source in addition to the thermally corrected semiclassical force.

I derive a constraint on second-order propagation, expand the local current equation for a prescribed bath and test the proposed density comparison. Reversal of the mass phase leaves the **diagonal** second-order retarded and advanced coefficients invariant under the assumptions below. This constraint allows off-diagonal response and does not fix the statistical correlator. **Whether there is an independent transport source in the electroweak plasma and how much it changes the left-handed density ahead of the wall remain open.** I withdraw the density estimate and the extrapolation to vanishing regulator.

## 1. Origin of the shell shift

I use the HTML equation numbers of [arXiv:2607.28321](https://arxiv.org/html/2607.28321v1). The corresponding [PDF](https://arxiv.org/pdf/2607.28321) numbers for (80)–(83) and (112) are (5.11)–(5.14) and (5.43). Section 3.4, Eq. (49), defines the flavor-universal part by its factor $\delta_{ij}$ in **flavor space**. With one Dirac flavor this is automatic. Equations (80)–(83) still allow a general chiral matrix $\bar a_{0s}\mathbf{1}+\sum_{j=1}^3\bar a_{js}\sigma^j$ in each spin block. Equality of the left and right self-energies is a further specialization.

Consider steady planar propagation in the frame with $\tilde{\mathbf k}_{\parallel}=0$. Assume the spin projection along the wall normal is preserved, as in [EMT, §§3.2–3.3](https://arxiv.org/html/2607.28321v1#S3.SS2). Write $p=k_z$, $s=\pm1$, and use the upper-right mass entry $-m_D e^{-i\theta}=-m_R+i m_I$ with $m_R=m_D\cos\theta$, $m_I=m_D\sin\theta$. A prime denotes $\partial_z$. Reversing the phase convention in this entry reverses the displayed phase-odd terms. Here “odd” means the half difference under $\theta(x)\to-\theta(x)$ at fixed kinematics and fixed CP-symmetric bath, isolating the wall phase as the CP-violating parameter. This operation alone is not a full CP transformation of the spin, momentum and medium.

Set $\bar a_{1s}=\bar a_{2s}=0$ and take the dispersive part. Use $A_{\pm,\mu}=(A_{L,\mu}\pm A_{R,\mu})/2$, with $A_{I,s}$ denoting the spatial coefficient. The spin label multiplying it is explicit. In the notation of the submission the block and determinant are
$$
\begin{aligned}
Q_s&=\begin{pmatrix}
 A_{L,0}-s A_{L,s}&-m_D e^{-i\theta}\\
 -m_D e^{i\theta}& A_{R,0}+s A_{R,s}
\end{pmatrix}
=K^0\mathbf{1}-m_R\sigma^1-m_I\sigma^2-K_z\sigma^3,\\
K^0&=A_{+,0}-sA_{-,s},\qquad K_z=sA_{+,s}-A_{-,0},\\
D_s&\equiv \Omega_s^2=\det Q_s=(K^0)^2-K_z^2-m_D^2 .
\end{aligned}
$$
Thus the two diagonal entries are $K^0-K_z$ and $K^0+K_z$. In EMT's notation $K^0=\tilde{\mathcal K}^0$ and $K_z=\mathcal K_z$. The half-sum and half-difference of the diagonal entries already allow unequal chiral dispersions. The subscripts $L,R$ here label the two slots in the submitted block. Section 3 specifies how the slots transform if one moves the factor $\gamma^0$ in the propagator.

### 1.1 Substitution in Eq. (112)

With the off-diagonal self-energies set to zero, $\mathcal M_R=m_R$ and $\mathcal M_I=m_I$ do not depend on $p$. In Eq. (112) their momentum derivatives vanish. The remaining numerator is $(m_R m_I'-m_I m_R')\partial_p K_z=m_D^2\theta'\partial_p K_z$. In the convention $D_{s,\mathrm{eff}}=D_s+\delta\Omega_s^2$ this gives
$$
\boxed{\displaystyle
\delta\Omega_s^2
 = m_D^2\theta'\,\frac{\partial_p K_z}{K^0}
 = m_D^2\theta'\,
   \frac{s\,\partial_p A_{+,s}-\partial_p A_{-,0}}{A_{+,0}-sA_{-,s}} .}
\tag{1}
$$
The derivative is at fixed boosted energy and wall position. Equation (1) uses the dispersive, isolated-shell approximation of EMT, including a nonsingular $K^0$. The discussion of absorptive terms in their §3.3 places further conditions on the simple narrow-width spectral projection. The substitution does not extend that projection to arbitrary spin-dependent widths.

For clarity put $a=A_{+,0}$, $b=A_{-,s}$, $P=\partial_p A_{+,s}$ and $B=\partial_p A_{-,0}$. Where the denominators exist, $s^2=1$ gives
$$
\frac{sP-B}{a-sb}
 =\underbrace{\frac{sP}{a}}_{\text{equal-chirality reference}}
 +\underbrace{\frac{bP-aB}{a^2-b^2}}_{\text{spin-even remainder}}
 +\underbrace{s\,\frac{b^2P/a-bB}{a^2-b^2}}_{\text{spin-odd remainder}} .
\tag{2}
$$
The parity labels assume the $A$ coefficients are held fixed under $s\to-s$. All three pieces belong to Eq. (112). If $A_L=A_R$, $b=B=0$ and only the reference remains. For $K^0=\tilde k^0$, $K_z=sp$, one gets $s m_D^2\theta'/\tilde k^0$. The equal-chirality check removes the difference terms while retaining the ordinary phase force. It is distinct from cancellation of the conventional vev-insertion source discussed in [Postma, van de Vis and White](https://arxiv.org/abs/2206.01120) and EMT Appendix A.

### 1.2 Order in the kinetic equation

On a simple branch $D_s(E_s,p,z)=0$ with $\partial_E D_s\ne0$, set
$$
\delta E_s=-\left.\frac{\delta\Omega_s^2}{\partial_E D_s}\right|_{E_s}.
$$
The term from the change of the Hamiltonian in the streaming operator of EMT Eq. (113), acting on a phase-even distribution $f_0$, is
$$
(\partial_p\delta E_s)\partial_z f_0
 -(\partial_z\delta E_s)\partial_p f_0 .
\tag{3}
$$
Both terms count as second order for a slowly varying $f_0$. Derivatives here act **along the unperturbed shell**, including on the energy slope. EMT §3.1 drops spacetime derivatives of the self-energies. If prescribed self-energies vary with $z$, their derivatives must also be taken in this Hamiltonian expression. Section 2 allows that dependence in the inverse. In particular, a bare derivative of the numerator of (1) would miss terms. Linearizing a distribution evaluated on the shifted shell also changes the distribution itself. Neither the reference subtraction in (2) nor (3) evaluates the collision term in EMT Eq. (114).

## 2. A second-order constraint on the inverse

Take the diagonal entries of $Q_s$ to be smooth prescribed functions of $(E,p,z)$, possibly complex for retarded or advanced boundary conditions. Assume they are independent of the mass phase, with no additional gradient corrections to the inverse kernel. The mass has the two entries in §1. A formal parameter $\epsilon$ counts gradients. With signature $(+---)$ the steady-wall product is
$$
U\star_\epsilon V
 = U\exp\left[\frac{i\epsilon}{2}
 \left(\overleftarrow\partial_z\overrightarrow\partial_p-
       \overleftarrow\partial_p\overrightarrow\partial_z\right)\right]V
 \equiv \sum_{j\ge0}\epsilon^j B_j(U,V).
$$
Here $B_0(U,V)=UV$. For either boundary condition let $G=\sum_n\epsilon^n G_n$ be the two-sided star inverse of $Q$. Off its poles $G_0=Q^{-1}$ and
$$
G_1=-G_0 B_1(Q,G_0),\qquad
G_2=-G_0\left[B_1(Q,G_1)+B_2(Q,G_0)\right].
\tag{4}
$$
For example, writing $c_j(X)=\mathrm{tr}(\sigma^j X)/2$ with $\sigma^0=\mathbf{1}$, differentiation of $Q^{-1}$ gives
$$
D_s^2 c_0(G_1)=-m_D^2\theta'\partial_p K_z,\qquad
D_s^2 c_3(G_1)=-m_D^2\theta'\partial_p K^0 .
$$
Terms in $\partial_z K^0,\partial_z K_z$ cancel in these projections. The first equality is a cross-check on the sign of (1).

### 2.1 Transpose argument

Transposing a product reverses matrix order. Interchanging its arguments changes the sign of the derivative bracket, so
$$
(U\star_\epsilon V)^T=V^T\star_{-\epsilon}U^T .
$$
This transpose does not conjugate $i$ or interchange retarded and advanced prescriptions. Since $Q(\theta)^T=Q(-\theta)$, transposing $G\star_\epsilon Q=\mathbf{1}$ yields
$Q(-\theta)\star_{-\epsilon}G(\theta)^T=\mathbf{1}$.
The formal inverse is unique by recursion from $G_0$. Comparing coefficients gives
$$
G_n(\theta)^T=(-1)^n G_n(-\theta).
\tag{5}
$$
This argument applies before taking a pole limit. At order two the phase-odd part is antisymmetric, so $c_0,c_1,c_3$ have zero odd part. An odd $c_2$ is allowed. In particular the diagonal retarded and advanced propagators have no second-order term odd in the wall phase under these hypotheses. Equation (5) by itself says nothing about the odd part of a lesser correlator. In a medium that mixes spin projections the assumed pair of independent blocks also needs justification.

### 2.2 The allowed component

For an explicit coefficient choose a point with $\theta=0$, keeping $\theta'$ and $\theta''$ arbitrary. This can be arranged by measuring both profiles relative to their local phases using **constant** rotations. The formula below refers to that basis. Put $\ell=Q_{11}$, $r=Q_{22}$, $m=m_D$, $D=\ell r-m^2$. Subscripts $p,z$ here denote partial derivatives. Define
$$
\begin{aligned}
\mathcal U&=D(r\ell_{pp}+\ell r_{pp}+6\ell_p r_p)-2(r\ell_p+\ell r_p)^2,\\
\mathcal V&=D\big[\partial_z(\ell_p r_p)-\ell_{pp}r_z-\ell_z r_{pp}\big]
   +2(r\ell_p-\ell r_p)(\ell_p r_z-\ell_z r_p).
\end{aligned}
$$
The odd part in this basis is
$$
[G_2]_{\rm o}
=\frac{\sigma^2}{8D^3}
 \left[(m\theta''+2m'\theta')\mathcal U+
 16m^2m'\theta'\ell_p r_p+2m\theta'\mathcal V\right].
\tag{5a}
$$
To obtain it, write $G=G_0$ temporarily and substitute $G_u=-GQ_uG$ and
$G_{uv}=G(Q_uGQ_v+Q_vGQ_u-Q_{uv})G$ into (4). In the off-diagonal entries of $Q_z$ and $Q_{zz}$ the odd terms are $-m\theta'\sigma^2$ and $-(2m'\theta'+m\theta'')\sigma^2$. Keep one such insertion and take the $\sigma^2$ projection. The function `inverse_polynomials` checks (5a) after clearing $D^5$, with the values and derivatives of both diagonal functions left symbolic.

**An off-diagonal check.** Use dimensionless local data $Q_{11}=3-p$, $Q_{22}=4+2p$, $m_D=1$, $\theta=z^2/2$ at $p=z=0$. There $D_s=11$, $Q_z=0$, $Q_{zz}=-\sigma^2$, and $Q_{pp}=Q_{zp}=0$. Put $U=G_0 Q_p$. Differentiating (4) at this point, including $\partial_z G_1$ even though $G_1=0$, gives
$$
4D_s G_2=U^2 Q_{zz}+Q_{zz}(U^T)^2-U Q_{zz} U^T
 =\big[(\operatorname{tr}U)^2-3\det U\big]Q_{zz}.
$$
The last step uses $X\sigma^2 X^T=(\det X)\sigma^2$ for two-by-two $X$. Since $\operatorname{tr}U=2/11$ and $\det U=-2/11$, the odd part is $-35\,\sigma^2/2662$. This example tests the matrix algebra only.

## 3. Local current and the mass and bath terms

For **specified bath kernels**, I use the current convention of [Ning, §4](https://arxiv.org/html/2611.38991v1#S4), whose $\alpha$ is the phase in $m_D e^{-i\alpha}$. I order columns by $(\psi_L^\dagger,\psi_R^\dagger)$ and remove the overall $i$ from the retarded and advanced propagators. This gives a Hamiltonian inverse kernel
$$
Q^{r,a}=K-M-\Pi^{r,a},\quad
K=k^0\mathbf{1}-\mathbf V\cdot\mathbf k,\quad
M=\begin{pmatrix}0&m_D e^{-i\alpha}\\m_D e^{i\alpha}&0\end{pmatrix}.
$$
For the unprojected Weyl basis $\mathbf V=\operatorname{diag}(-\boldsymbol\sigma,+\boldsymbol\sigma)$, with Pauli matrices now acting on spin. Spin identities on mass entries are implicit.

**Basis check.** [EMT Eq. (41)](https://arxiv.org/html/2607.28321v1#S3.SS2) decomposes $\gamma^0 S$. The Hamiltonian ordering here corresponds to $S\gamma^0$. At the same spin, conversion of a given block conjugates it by the chiral $\sigma^1$. This swaps the diagonal slots, e.g. the free pair $(E-sp,E+sp)$ becomes $(E+sp,E-sp)$, and exchanges the two mass phases. Thus for that conversion $\alpha=-\theta$ and $K_z\to-K_z$. Both signs reverse in the product $\theta'\partial_p K_z$ in (1). Below $L,R$ refer to the Weyl fields in the displayed Hamiltonian order.

Retain time derivatives by adding
$-(\overleftarrow\partial_t\overrightarrow\partial_E-
\overleftarrow\partial_E\overrightarrow\partial_t)$
to the spatial bracket in §2, with $E=k^0$.

### 3.1 Prescribed-bath expansion

Let $R,A$ be the star inverses of $Q^r,Q^a$, with $A=R^\dagger$ in this convention. Write $F$ for the sum of lesser and greater correlators in the above column order, $\Xi=i(\Pi^<+\Pi^>)$ for the statistical kernel, and $\int_k=\int d^4 k/(2\pi)^4$. Assume $\Pi^a=(\Pi^r)^\dagger$ and $\Xi=\Xi^\dagger$. I take the particular solution
$$
F=R\star\Xi\star A,\qquad
j_L^\mu=-\tfrac12\int_k \operatorname{tr}\big[P_L V^\mu F\big],
\qquad V^0=\mathbf{1},\qquad P_L=\operatorname{diag}(\mathbf{1},0).
\tag{6}
$$
This assumes damping of initial correlations. The chiral-diagonal kernels can depend on momentum and position but are prescribed, phase independent, and have no explicit higher-gradient pieces. A response of the bath to an induced chemical potential would require additional equations. All integrals here require a common regulator and subtraction respecting integrations by parts.

The two relations $Q^r\star F=\Xi\star A$ and $F\star Q^a=R\star\Xi$ imply the local equation. To see the cancellation at zeroth gradient directly, set $F_0=R_0\Xi A_0$. Then $Q^r F_0-\Xi A_0=F_0 Q^a-R_0\Xi=0$. This holds separately with each Wightman kernel. Subtracting the two equations with star products gives
$$
[K,F]_\star=[M,F]_\star+
 \Pi^r\star F-F\star\Pi^a+\Xi\star A-R\star\Xi .
\tag{7}
$$
After the left projection and spin trace the left side is $i\,\partial_\mu\operatorname{tr}(P_L V^\mu F)$ since $K$ is linear in momentum. Momentum derivatives from $M\star F$ integrate to boundary terms. Using Hermiticity, multiplication by $i/2$ and integration gives
$$
\partial_\mu j_L^\mu=S_L^m+S_L^d,\quad
S_L^m=-\operatorname{Im}\int_k\operatorname{tr}(P_L M F),\quad
S_L^d=-\operatorname{Im}\int_k\operatorname{tr}\big[P_L(\Pi^r\star F+\Xi\star A)\big].
\tag{8}
$$

For explicit second-order kernels let $[U]_{\rm o}=(U(\alpha)-U(-\alpha))/2$. Obtain $R_n,A_n$ by (4). The left equation determines
$$
F_n=R_0\left[\sum_{j=0}^n B_j(\Xi,A_{n-j})-
                  \sum_{j=1}^n B_j(Q^r,F_{n-j})\right],\quad n=0,1,2 .
\tag{9}
$$
Equivalently $B_1=(i/2)\Lambda$ and $B_2=-\Lambda^2/8$, where the arrows in the bracket $\Lambda$ act on the two factors before multiplication. For example in a steady wall,
$B_2(U,V)=-(U_{zz}V_{pp}-2U_{zp}V_{pz}+U_{pp}V_{zz})/8$.
Define $\mathcal I(X)=-\operatorname{Im}\int_k\operatorname{tr}(P_L[X]_{\rm o})$. The order-two phase-odd terms of (8) in this model are
$$
\begin{aligned}
[S_{L,2}^m]_{\rm o}&=\mathcal I(M F_2),\\
[S_{L,2}^d]_{\rm o}&=\mathcal I\big(
 \Pi^r F_2 + B_1(\Pi^r,F_1)+B_2(\Pi^r,F_0)
 +\Xi A_2+B_1(\Xi,A_1)+B_2(\Xi,A_0)\big).
\end{aligned}
\tag{10}
$$
In particular the derivative terms cannot generally be replaced by a constant relaxation rate. For phase-independent diagonal kernels the explicitly displayed $B_2$ terms in the bath projection are phase even, since they sample the diagonal of $F_0,A_0$. The $B_2$ terms *inside* (9) need not drop out of $M F_2$. For the check $\Pi_L^r=a_L K_L+b_L-2i\Gamma_L$ with real constants, the loss and dispersive part of (8) is $a_L\partial_\mu j_L^\mu-4\Gamma_L n_L$. The gain term remains a convolution, as in Ning Eqs. (4.22)–(4.24).

The diagonal of $F_0$ is invariant under a constant phase rotation at the point of evaluation. Thus $[j_{L,0}]_{\rm o}=0$, the **sum** of the integrated order-one sources is phase even, and
$$
[S_{L,2}^m+S_{L,2}^d]_{\rm o}=\partial_\mu[j_{L,1}^\mu]_{\rm o}.
\tag{11}
$$
The continuity relation itself is familiar from [Ning, Eq. (4.29)](https://arxiv.org/html/2611.38991v1#S4.SS5). Equations (9)–(10) specify how the derivatives of the prescribed momentum-dependent kernels enter its two source terms here. Transposing (6) reverses the order of $R$ and $A$. Even for a diagonal statistical kernel, $A\star\Xi\star R$ and $R\star\Xi\star A$ generally differ. One cannot replace $F_2$ by the off-diagonal part of $R_2$.

### 3.2 Momentum derivatives in the local current

Take a stationary, homogeneous, isotropic bath at zero chemical potentials. Write $H(E)=\tanh(E/2T)$ and impose the bath equilibrium relation $\Xi=iH(Q^a-Q^r)$. For each helicity $h=\pm1$ use
$$
X_L^r=E+hk-\Pi_L^r,\quad X_R^r=E-hk-\Pi_R^r,\quad
D_h=X_L^r X_R^r-m_D^2,\qquad
\operatorname{Im}X_I^r=2\Gamma_I ,
$$
where $k=|\mathbf k|$ and the $X_I,\Gamma_I$ can depend on $h,E,k$. In this notation $\Gamma_I$ includes **all** absorptive contributions in the given channel. For time dependence let $Q_t=\partial_t Q^{r,a}=-\partial_t M$ and $H'=\partial_E H$. Expanding $i(H\star Q^a-Q^r\star H)$ gives $\Xi-\epsilon H' Q_t+O(\epsilon^3)$, since the two second derivatives of $M$ cancel. Inserting in (6) gives
$$
F=i(R\star H-H\star A)+\epsilon R\star (H'Q_t)\star A+O(\epsilon^3).
$$
Hence the phase-odd diagonal of $F_1$ receives contributions from $iH(R_1-A_1)$ and $H'R_0 Q_t A_0$. The diagonal of $\partial_t(R_0+A_0)$ is phase even. Setting the phase to zero by a constant rotation at the evaluation point gives
$$
[R_{1,LL}]_{\rm o,time}=m_D^2\dot\alpha\,\frac{\partial_E X_R^r}{D_h^2},\qquad
[R_0(\partial_t Q) A_0]_{LL,\rm o}
=-4m_D^2\dot\alpha\,\frac{\Gamma_R}{|D_h|^2}.
$$
This yields the formal density kernel
$$
\frac{[n_{L,1}]_{\rm o}}{\dot\alpha}
=m_D^2\sum_h\int_k
\left[ H\operatorname{Im}\frac{\partial_E X_R^r}{D_h^2}
       +2H'\frac{\Gamma_R}{|D_h|^2}\right].
\tag{12}
$$
The derivative acts on the full energy-dependent function. For a spatial gradient alone $H$ commutes with the star product. In spin space put $P_h=(1+h\,\boldsymbol\sigma\cdot\hat{\mathbf k})/2$, $W=\sum_h P_h/D_h$ and $X_R^r=\sum_h P_h X_{R,h}^r$. The corresponding $LL$ block of $R_1$ is $-m_D^2\alpha' W(\partial_{k_z} X_R^r)W$ in the odd projection. Consequently
$$
\frac{[j^z_{L,1}]_{\rm o}}{\alpha'}
=m_D^2\int_k H\,\operatorname{Im}
 \operatorname{tr}_{\rm spin}\big[\sigma^3 W(\partial_{k_z} X_R^r)W\big].
\tag{13}
$$
The derivative includes the helicity projectors. For instance $W$ is a scalar in the free limit and $\partial_{k_z}X_R^r=-\sigma^3$, giving the spin factor $-2$. The spatial and temporal coefficients in (12)–(13) describe local polarization. Their derivatives in (11) include derivatives of the coefficients as well as of the phase gradients.

**Why the diagonal constraint on $G_2$ does not transfer to $F_2$.** Consider a spatially homogeneous test at zero momentum in one spin sector. The Pauli matrices in this example act on the two chiral components. In dimensionless units set $m_D=T=1$, $X_L^r=X_R^r=E+i$ and $\alpha=t^2/2$. At $E=t=0$ we have $H=H''=Q_t=0$, $H'=1/2$, $Q_{tt}=-\sigma^2$, $R_0=-(i\mathbf{1}+\sigma^1)/2$ and $\partial_E R_0=-R_0^2$. The time projection above gives $\partial_t R_{1,LL}=1/4$. Expanding the two terms of $F$ at that point gives
$$
[F_{2,LL}]_{\rm o}
=\frac{H'}2\left[
\partial_t(R_1+A_1)
+i\big((\partial_E R_0)Q_{tt}A_0-R_0 Q_{tt}\partial_E A_0\big)
\right]_{LL}
=\frac18+\frac18=\frac14 .
$$
The function `statistical_example` checks the two phase signs directly with (6). This is a local test before energy and momentum integration. It does not imply a nonzero transported charge.

As an equal-interaction check in this isotropic case, suppose $X_{L,h}^r=X_{R,-h}^r$. Then $D_+=D_-$ and $W$ is proportional to the spin identity. Interchanging $L,R$ reverses the phase. In (12) relabeling $h\to-h$ therefore gives the opposite density for $R$. In (13) the right velocity also changes sign, so the sum of the two currents contains $\partial_{k_z}(X_L^r+X_R^r)$ between the two $W$ factors. Its trace with $\sigma^3$ vanishes since $X_L^r+X_R^r$ is scalar in spin. Thus the phase-odd first-order vector current cancels in this check, even though an axial polarization is allowed.

**Simple-pole check.** At a regular real root of $x_L x_R=m_D^2$ outside a cut, put $x_I=\operatorname{Re}X_I^r$, $Z_I=\partial_E x_I$, $P=x_R Z_L+x_L Z_R$ and $B=\Gamma_L x_R+\Gamma_R x_L$. Scale the smooth widths to zero together with $P,B\ne0$ before the limit. The retarded denominator is $D_h\simeq x_Lx_R-m_D^2+2i B$. In (12) the simple Lorentzian and the imaginary part of the double pole give, respectively, the two terms below multiplying $m_D^2 H'(E)\operatorname{sgn}(B)/(2|P|)$ after the $dE/(2\pi)$ integral,
$$
\frac{\Gamma_R}{B}-\frac{Z_R}{P}
=\frac{x_R(\Gamma_R Z_L-\Gamma_L Z_R)}{B P}.
\tag{14}
$$
This follows from $\operatorname{Im}(x+i0\,\operatorname{sgn}B)^{-2}=\pi\operatorname{sgn}(B)\delta'(x)$ applied locally, retaining just the derivative of $H$. Equal input widths need not cancel this **individual residue** when the slopes differ. $Z_I$ are slopes at a mixed pole. The leading displacement of that pole is $-2i B/P$, so $2\Gamma_I/Z_I$ should not be interpreted as two separately measured widths of the mixed excitation. Equation (14) omits the terms proportional to $H$ and contributions from cuts. It gives neither the integrated local current nor a density ahead of the wall.

With $x_{L,R}=E\pm hk$, positive constant widths scaled down together, $\omega^2=k^2+m_D^2$ and $G=\Gamma_L+\Gamma_R$, summing (14) over $E=\pm\omega$ and both helicities gives the factor multiplying $m_D^2 H'(\omega)$,
$$
\frac{(\Gamma_R-\Gamma_L)(2\Gamma_R k^2+G m_D^2)}
{2\omega^2(4\Gamma_L\Gamma_R k^2+G^2 m_D^2)} .
$$
The derivative of the Jacobian $1/(2|E|)$ in the double pole adds $m_D^2 H(\omega)/(2\omega^3)$. These are the two parts of [Ning, Eq. (4.14)](https://arxiv.org/html/2611.38991v1#S4.SS3). In this check equal widths do cancel the $H'$ coefficient.

### 3.3 Fixed-bath numerical check

Here I compute a local **occupation difference** per color at $T=100$ GeV, $m_D=70$ GeV, with the thermal masses and functions in §4.2 continued from $\operatorname{Im} E>0$. Add $2i g_I$ to $A_{I,0}$ with $(g_L,g_R)=(11,12)$ GeV. These are prescribed inputs. Keep these kernels fixed and subtract the response with weight $\operatorname{sgn}E$ from that with weight $H(E)$. Denote the resulting coefficients in (12) and (13) by $K_n$ and $K_j$. This definition does not prescribe a vacuum renormalization or change the bath to zero temperature.

Two details matter for this comparison. The retarded logarithm in $Q_0$ has imaginary part $-\pi/2$ on $|E|<k$. The numerator in the statistical term of (12) must include this cut. Also the subtraction must be differentiated in that term. Explicitly,
$$
\begin{aligned}
2\Gamma_{R,h}&=2g_R+\frac{\pi m_R^2}{2k}(1-hE/k)\,\mathbf{1}_{|E|<k},\\
H_{\rm occ}'&=\frac{\operatorname{sech}^2(E/2T)}{2T}-2\delta(E).
\end{aligned}
$$
Here $m_R$ denotes the right thermal mass. The earlier local numbers did not implement these two choices consistently and are superseded. I make no weak-coupling extrapolation.

The spin trace in (13), averaged over angles, is
$$
\frac13\sum_{h=\pm1}\frac{h\,\partial_k X_{R,h}^r}{D_h^2}
-\frac{4 A_{R,s}}{3k D_+ D_-}.
$$
The second term comes from differentiating the projectors. After the helicity sum, mirror the positive-energy integral to account for both signs of $E$. For the $H_{\rm occ}$ terms integrate $-2n_F(E)$ on the path $0\to i\eta\to E_{\max}+i\eta\to E_{\max}$ with $0<\eta<\pi T$. The HTL self-energies before adding $g_I$ have the representation
$\Pi^{r,\mathrm{HTL}}_{I,h}=(m_I^2/2)\int_{-1}^{1}(1+\chi_I h u)\,du/(E-ku)$, $\chi_L=1$, $\chi_R=-1$. The nonnegative angular weights make $\operatorname{Im} Q^r$ positive definite above the real axis, excluding propagator poles on the deformation. For $H_{\rm occ}'$ use the real axis, subtracting the value of the multiplying kernel at zero once per half-line.

| $k_{\max}/T$ | $E_{\max}/T$ | Nodes per panel $(k,E)$ | $\eta/T$ | $K_n$ (GeV$^2$) | $K_j$ (GeV$^2$) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | 32 | 20, 20 | 0.5 | 16.55891 | 59.94189 |
| 64 | 32 | 20, 20 | 0.5 | 16.55914 | 59.94404 |
| 128 | 32 | 20, 20 | 0.5 | 16.55916 | 59.94431 |
| 128 | 48 | 28, 28 | 1.0 | 16.55916 | 59.94431 |

On the last grid, $K_n=(-48.55116+65.11032)$ GeV$^2$ from $H_{\rm occ}$ and $H_{\rm occ}'$, respectively. As a normalization check, with thermal masses and widths set to zero the spatial contour and the subtracted radial integral of Ning Eq. (4.15) both give $120.96889$ GeV$^2$. These tests concern local coefficients only. Neither coefficient is added to the diffusion model below.

## 4. What the grid test measures

### 4.1 Observable and comparison

The numerical question here is whether the submitted **model comparison** is stable under changes of sampling. The program retains its two inputs, using the old mode names solely to make the test reproducible.

- `full_mix` uses unequal left and right thermal masses in the pole equation, weights, shift and transport coefficients.
- `sc_htl` with the **same regulator** (previously called `sc_htl_g`) sets both thermal masses to $\sqrt{(m_L^2+m_R^2)/2}$. This is an equal-chirality reference, a restriction beyond flavor universality.

Here $m_L,m_R$ denote **thermal masses**, distinct from the real and imaginary mass components of §1. The integrated quantity is $N=\int_{z_{\min}}^0 n_L\,dz$ in a finite numerical domain. For each regulator $g$ I compare
$$
R_g=100\,\frac{N_{\rm unequal,g}-N_{\rm equal,g}}{N_{\rm equal,g}} .
\tag{15}
$$
This percentage changes several dispersive ingredients at once. Even a well-resolved $R_g$ would not isolate an independent collision or coherence source at fixed chiral dispersion. It also differs from a local change of $n_L(z)$ at a specified point.

### 4.2 Scalar prescription retained for the check

Use natural units and momenta in GeV. The original benchmark has $T=100$ GeV, $v_w=0.1$, $L_wT=5$, $D_{\rm diff}T=6$ and
$$
f_w(z)=(1+\tanh(z/L_w))/2,\qquad
m_D(z)=0.70\,T f_w(z),\qquad \theta(z)=0.15 f_w(z).
$$
The input couplings $(g_s,g,g',y_t)=(1.22,0.652,0.357,0.99)$ give
$$
\begin{aligned}
m_L^2/T^2&=g_s^2/6+3g^2/32+g'^2/288+y_t^2/16,\\
m_R^2/T^2&=g_s^2/6+g'^2/18+y_t^2/8 .
\end{aligned}
$$
These are fixed inputs, giving $m_L\simeq59.13$, $m_R\simeq61.45$ GeV. Only the timelike hard-thermal-loop (HTL) functions enter this diagnostic. With plasma-frame energy $E>k=|\mathbf k|$ and $x=E/k$, set
$$
Q_0(x)=\tfrac12\log[(x+1)/(x-1)],\qquad
A_{I,0}=E-\frac{m_I^2}{k}Q_0,\qquad
A_{I,s}=k+\frac{m_I^2}{k}(1-xQ_0).
$$
For $h=\pm1$ the code samples positive roots of
$\mathcal D_h=X_L X_R-m_D^2$ with $X_L=A_{L,0}+hA_{L,s}$, $X_R=A_{R,0}-hA_{R,s}$.
The original sign-change search in $\log(E-k)$ and light-cone guards are retained. This finite search may miss close roots. Here $A_{I,s}$ is the radial coefficient before transforming the momentum.

Define $c=k_z^{\rm plasma}/k$, $\gamma_w=(1-v_w^2)^{-1/2}$,
$k^0_w=\gamma_w(E-v_w k c)$ and $p_w=\gamma_w(k c-v_w E)$. The vector components are obtained from $A_I^\mu=(A_{I,s}/k)k^\mu-b_I u^\mu$ with $b_I=(A_{I,s}/k)E-A_{I,0}$ and $u_w^\mu=\gamma_w(1,0,0,-v_w)$. The scalar model uses
$$
Q=A_{+,0}^2-A_{+,s}^2+(A^w_{+,z})^2 .
$$
This is a prescription for the **average** vector. The boost that sets $\tilde{\mathbf k}_{\parallel}=0$ in [EMT, Eqs. (116)–(117)](https://arxiv.org/html/2607.28321v1#S5.SS3.SSS2) need not set the transverse components of either dressed vector to zero. For example a common transverse boost eliminating the two collinear transverse components would require equal ratios $A_{L,\parallel}^w/A_{L,0}^w=A_{R,\parallel}^w/A_{R,0}^w$ when both denominators are nonzero. A nonpositive $Q$ in this model signals trouble with this scalar projection. It does not diagnose a divergence of Eq. (112) or of the matrix propagator.

At fixed $\gamma=11.5$ GeV the four choices for the replacement of $1/\sqrt Q$ are

| Code name | $r_g(Q)$ |
| --- | --- |
| `soft_gam` | $(Q^2+\gamma^4)^{-1/4}$ |
| `abs_gam` | $[\max(Q,0)+\gamma^2]^{-1/2}$ |
| `sqrt_abs_gam` | $[\lvert Q\rvert+\gamma^2]^{-1/2}$ |
| `complex_re` | $\sqrt Q/(Q+\gamma^2)$ for $Q>0$, zero otherwise |

This $\gamma$ is a smoothing parameter. None of these prescriptions implements a finite-width closed-time-path (CTP) collision kernel. For `complex_re` the derivative on the positive side is $(\gamma^2-Q)/[2\sqrt Q\,(Q+\gamma^2)^2]$, unbounded at zero. The middle two functions have kinks there. Even if the wall profile is analytic, a spline across that region can poorly represent the differentiated shift.

For reproducibility, let $v_r=-\mathcal D_{h,k}/\mathcal D_{h,E}$, $v_z=(v_r c-v_w)/(1-v_w v_r c)$ and
$J=\gamma_w\mathcal D_{h,E}(1-v_w v_r c)$. The model assigns $\hat s=h\,\operatorname{sign}p_w$, sets $\rho=\operatorname{clip}(A^w_{-,z}r_g,-1/2,1/2)$ and uses the energy perturbation
$$
\delta\omega=m_D^2\theta'\,\mathcal F,\qquad
\mathcal F=-\frac{r_g}{J}\,
 \frac{\hat s\,\partial_{p_w} A^w_{+,z}-\partial_{p_w} A^w_{-,0}}
 {1-\hat s\rho}.
\tag{16}
$$
The $\partial_{p_w}$ derivatives are at fixed wall-frame energy and parallel momentum. The spin assignment, clipping and use of the wall-frame derivatives are features of the submitted ansatz. They do not follow from the substitution (1). For $\partial_z\delta\omega$ the code differentiates the prefactor analytically and takes a forward mass difference of $\mathcal F$ with step $10^{-3}\max(m_D,1\ {\rm GeV})$ at fixed wall momenta. It predicts the changed energy with $J$ and makes one residual correction using the same slope. If a moved pole fails the light-cone guard, its angular row keeps only the prefactor derivative.

With $\langle\cdot\rangle$ denoting the sum over helicities and retained roots with measure $k^2dk\,dc/(4\pi^2)$, put $w_L=(X_R/(X_L+X_R))\lvert (X_L+X_R)/\mathcal D_{h,E}\rvert$ and $n_F(E)=1/(e^{E/T}+1)$. The moments and diffusion equation used for this test are
$$
\begin{aligned}
S_j&=v_w\gamma_w\langle v_z^j w_L\,n_F'(E)\,\partial_z\delta\omega\rangle,\qquad j=0,1,\\
(K_1,K_5)&=\langle -2 w_L\,n_F'(E)(1,v_z^2)\rangle,\\
D_{\rm diff} n_L''-v_w n_L'-\lambda(z)n_L
 &=-S_0+\partial_z(D_{\rm diff} K_1 S_1/K_5).
\end{aligned}
\tag{17}
$$
The numerical normalization is unchanged, $\lambda=2 c_M m_D^2/(T K_1)$. Because $K_1$ carries units of energy squared, the coefficient $c_M=0.015$ in this GeV-based code carries units of GeV$^2$ for dimensional consistency. This is a stipulated sink, with no rate prediction attached to it. The boundary conditions are $n_L'=v_w n_L/D_{\rm diff}$ at $z_{\min}$ and $n_L'=-\kappa n_L$ at $z_{\max}$, where $\kappa=(\sqrt{v_w^2+4D_{\rm diff}\lambda(z_{\max})}-v_w)/(2D_{\rm diff})$.

### 4.3 Direct wall and momentum sampling

The former refinement of the finite-difference mesh at fixed spline knots did not test the source resolution. A second code path reduced the active wall to 81 evaluations above 250 active sites. The revised calculation uses centered differences with Robin boundary conditions on $N_z$ equally spaced points of $zT\in[-400,120]$. It evaluates all active points directly, even above 250. A site is active if $|m_D'|$ or $|\theta'|$ exceeds $10^{-9}$ of its respective maximum. Sources are set to zero outside, and only the inactive tails of $K_1,K_5$ are interpolated to their endpoint values. The original trapezoid stops at the last point with $z\le0$ and the data also include an integral completed to zero by a linear final segment.

The quadrature labels $(N_k,N_c)$ are the **input arguments**. There are four Gauss–Legendre radial panels with boundaries $0,0.45\max(m_L,m_R),1.6\max(m_L,m_R),3T,10T$, fixed across each pair. Each uses $\max(8,\lfloor N_k/4\rfloor)$ nodes. Thus inputs 28 and 48 give **32 and 48** radial nodes. The angular integration uses $N_c$ nodes, split equally about $c=v_w E/k$ if it lies inside $[-1,1]$.

### 4.4 Results of the resolution test

**The original interval is withdrawn.** As a direct test, hold the wall fixed at $N_z=1161$ (246 active sites) and use `complex_re` throughout. The individual integrals from the submitted trapezoid convention give

| Momentum inputs | $N_{\rm equal}$ (GeV$^2$) | $N_{\rm unequal}$ (GeV$^2$) | $R_g$ (%) |
| --- | ---: | ---: | ---: |
| $(28,16)$ | 0.524165 | 0.599214 | +14.32 |
| $(48,24)$ | 0.524178 | 0.489400 | −6.63 |

The reference barely changes but the difference **changes sign**. The two rows are incompatible as an estimate of a single resolved correction. The calculation samples both sides of the kink or cusp in the unequal case. For $(28,16)$ the code records $Q\le0$ at 33,506 of 393,888 angular nodes in the unequal case and 0 of 398,784 in the reference. These are unweighted counts over the active sites and the two endpoints. They do not determine the size of the integration error.

**Separating the diffusion solve from sampling.** Completing the last cell to zero gives $+14.3805\%$ and $-6.6962\%$. I also solve (17) at these same sampled inputs by collocation. Put $C=D_{\rm diff} K_1 S_1/K_5$ and $J_n=D_{\rm diff} n_L'-v_w n_L-C$. Then $J_n'=\lambda n_L-S_0$. The Robin conditions become $J_n=-C$ on the left and $J_n=-(D_{\rm diff}\kappa+v_w)n_L-C$ on the right. This check interpolates $C,\lambda,S_0$ linearly between the direct samples and avoids differentiating $C$. Integrating the collocation polynomial to zero gives $+14.3772\%$ and $-6.6938\%$. With the same endpoint the solver changes each result by less than $0.004$ percentage points. Both solvers use the same samples, so their agreement leaves unresolved any variation inside a grid cell.

To separate the tests, the following entries are **changes in $R_g$ in percentage points**, final grid minus initial grid. They are discretization diagnostics. None is an estimate of a physical source. The wall grids with 601, 901, 1161 and 2401 points have 128, 191, 246 and 510 active sites, respectively.

| Grid change | `soft_gam` | `abs_gam` | `sqrt_abs_gam` | `complex_re` |
| --- | ---: | ---: | ---: | ---: |
| $601\to901$, $(28,16)$ fixed | −0.211 | +2.371 | +4.170 | +3.736 |
| $901\to1161$, $(28,16)$ fixed | −0.013 | +2.809 | +6.390 | +2.881 |
| $1161\to2401$, $(28,16)$ fixed | −0.003 | −1.345 | −3.379 | −8.718 |
| $1161$ fixed, $(28,16)\to(48,16)$ | −0.0003 | −1.775 | −3.624 | +42.314 |
| $1161$ fixed, $(28,16)\to(28,24)$ | −0.010 | −1.426 | −3.729 | −10.817 |
| $1161$ fixed, $(28,16)\to(48,24)$ | −0.011 | −0.471 | −1.818 | −20.953 |
| $2401$ fixed, $(28,16)\to(48,24)$ | −0.010 | −0.837 | −1.783 | +0.984 |
| $1161\to2401$, $(48,24)$ fixed | −0.003 | −1.711 | −3.343 | +13.219 |

The smooth prescription is less sensitive on these grids. This does not select it on physical grounds. There is no joint convergence claim, error bar from the regulator spread, or inference of a divergent zero-regulator limit. The earlier interpolated scans and their density conclusions are superseded by this test.

The largest residual of the banded linear equations divided by the maximum absolute effective source is below $3\times10^{-13}$ on the recorded grids. That tests the linear solve only. The checks in [`verify_revision.py`](verify_revision.py) include a quadratic density profile with known Robin data, HTL derivative checks, equal thermal masses, reversal of $\Delta\theta$, and vanishing model sources at $v_w=0$. The last follows from the explicit $v_w$ in (17) and does not require an equilibrium polarization current to vanish.

## 5. What remains open

Equations (1)–(3) concern the diagonal dispersive force. Equations (6)–(14) describe a local current in a specified bath. In particular (11) accounts for the divergence of an induced current. Treating that same divergence as a second driving term in a force-based diffusion equation would need a matching calculation to exclude double counting. In a static equilibrium bath, $H(E)$ commutes through all the spatial star products, so $F=iH(R-A)$ in (6). For a moving bath the statistical weight depends on longitudinal momentum in the wall frame, and this simplification generally fails.

A determination of an independent source would require tracing the statistical response, including collisions and any spin or chiral coherence, through the **same** projection used to define the transported charge. One route is a finite-width matrix CTP calculation retaining the spin components when they do not decouple. The momentum-dependent gain and loss kernels and their deviations from equilibrium need to be specified consistently. Measuring the effect would then require a matched comparison at identical dispersions, widths and reaction network with the candidate contribution isolated. Neither (5) nor the grid test carries out those steps. The single-species sink in (17) cannot predict the redistribution of charge by electroweak plasma reactions.

## 6. Reproduction

From this folder use Python 3 with NumPy, SciPy and SymPy. The recorded runs used Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 and SymPy 1.14.0.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B derive_cpv_sympy.py
python3 -B local_current.py
python3 -B htl_transport_bvp.py
python3 -B verify_revision.py
```

- [`derive_cpv_sympy.py`](derive_cpv_sympy.py) writes [`sympy_verification.json`](sympy_verification.json). It checks the Eq. (112) substitution and both spin signs, differentiates the inverse with symbolic Taylor coefficients and tests the current kernels. A separate Taylor-polynomial calculation tests the two inverse equations and the projected kinetic identity on rational examples through order two.
- [`local_current.py`](local_current.py) writes [`local_current.json`](local_current.json). It records the panel, cutoff and contour changes in §3.3. It also compares two energy contours and checks the statistical integral by changing variable to $\tanh(E/2T)$ at eleven fixed momenta.
- [`htl_transport_bvp.py`](htl_transport_bvp.py) writes [`numerical_results.json`](numerical_results.json). `rows` records the grids, actual sampling, two matched integrals per prescription and residuals. `changes` contains the differences in §4.4. For the sign check alone run `python3 -B htl_transport_bvp.py --case 1161 28 16 --case 1161 48 24`. A custom selection prints results without overwriting the record unless an output path is given.
- [`verify_revision.py`](verify_revision.py) checks the saved identities and comparisons. It also tests the angular reduction by differentiating the spin matrix directly, the free current by adaptive radial quadrature, the boosted HTL derivatives by finite differences and the diffusion solver against a prescribed quadratic solution.
