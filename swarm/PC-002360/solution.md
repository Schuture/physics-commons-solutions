# PC-002360 · An orbifold Nelson–Barr model with a conditional bare-angle result

**Partial result.** A five-dimensional effective theory gives a candidate gauge origin of CP and a spin-bundle argument for a vanishing **bare** QCD angle modulo $2\pi$. The leading triangular quark fit has an order-one weak phase and zero determinant phase on a chosen sign branch. Allowed higher-dimensional operators can spoil that result already at tree level. The benchmark needs finely adjusted scalar masses. The revised calculation does **not** establish protection of $|\bar\theta|<10^{-10}$ against generic ultraviolet corrections.

## 1. Scope and reproduction

The construction combines the higher-dimensional symmetry idea of [Benabou et al.](https://arxiv.org/abs/2510.18951), the global gauge group of [Vecchi](https://arxiv.org/abs/2507.10680) and chiral selection rules in the spirit of [Asadi et al.](https://arxiv.org/abs/2212.03882). Sections 2–4 specify which assumptions about CP and the gauge group are doing the work. Section 5 gives the matching, including the mass cancellations. Section 6 tests the phase and Section 7 derives the scales used in the test.

We separate the breaking, compactification and Wilson scales. We take $M_G=10^{16}$ GeV for the large bidoublet entries and common high-scale matching, and $M_c=1/R=3\times10^{16}$ GeV for compactification. We **choose** $\Lambda=8.7729\times10^{16}$ GeV for the Wilson expansion. This is the lower of the two strong-coupling estimates obtained by adding the missing thresholds to the old running. A separate correction to the old Dirac count changes the physical running substantially (§7). The chosen $\Lambda$ lies below both the revised color estimate and the circle gravity scale $M_{\rm grav}=3.04775\times10^{17}$ GeV. The five-dimensional theory does not predict this choice.

At this $\Lambda$ a single unit Wilson coefficient gives $3.48\times10^{-10}$ in the determinant. With a specified coefficient distribution and fixed matched scalar potential, 4,617 of 100,000 draws satisfy the bound for the **terms computed**. These fractions characterize the specified coefficient draws only.

From this folder, run the following with Python 3, NumPy and SciPy. The second command also uses mpmath. The optional third command repeats just the rational determinant bounds with the standard library.

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_nb_uv.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 audit.py
python3 determinant_bound.py
```

[The input matrices](fit_input.json) are the real matrices from the submitted fit. Holding them fixed avoids selecting another solution of an underdetermined fit on a different numerical library. The program evaluates the fit, checks the algebra, and regenerates [the numerical tables](results_data.json). The calculations are split between [the driver](verify_nb_uv.py), [the spectrum, vacuum and running](benchmark.py), [the phase tests](quality.py) and [the loop integrals](thresholds.py). The [independent audit](audit.py) generates [a second data file](audit_data.json). The [numerical certificate](CERTIFICATE.md) describes its checks. All masses and field values below are in GeV unless indicated otherwise.

## 2. Candidate gauge origin of CP

On $M_4\times S^1/\mathbb Z_2$, take the bulk group
$$
 G_5=G_4\rtimes\mathbb Z_2^J,\qquad
 G_4=\frac{SU(6)\times USp(4)_L\times USp(4)_R}
              {\langle(-I_6,-I_4,-I_4)\rangle}\times U(1)_X .
$$
The order-two transformation $J$ acts on Hermitian gauge fields by
$(A_6,A_L,A_R,A_X)\mapsto(-A_6^T,A_L,A_R,-A_X)$.
This specifies the disconnected gauge factor as an **input**. We assume the gravitational theory gauges the requisite spacetime transformations, that the orbifold allows their stated combination with $J$, and that the measure respects it. The following checks concern the fields and action. A global anomaly test on general twisted backgrounds remains open.

### 2.1 Spinors and projection

Use signature $(+----)$, $\Gamma^\mu=\gamma^\mu$ and
$\Gamma^5=-i\gamma^5$, where $\gamma^5=\mathrm{diag}(-1,-1,1,1)$.
With $C_5=i\gamma^2\gamma^0\gamma^5$ and $B_5=C_5(\gamma^0)^T$,
$$
 C_5^{-1}\Gamma^A C_5=(\Gamma^A)^T,\quad
 B_5^{-1}(\Gamma^A)^*B_5=\Gamma^A,\qquad B_5^*B_5=-I_4 .
$$
For each fermion in §4 take a doubled representation $r\oplus\bar r$ with opposite $X$ charges and one symplectic fundamental. Suppressing the six-dimensional color identity, put
$$
 \Omega=I_2\otimes i\sigma_2,\quad
 \Psi^*=\mathcal R\Psi,\quad \mathcal R=B_5\otimes\sigma_1\otimes\Omega,\qquad
 P_{\rm orb}=(-\gamma^5)\otimes\sigma_3\otimes I_4 .
$$
This is a five-dimensional symplectic reality condition. Chirality comes from the four-dimensional projection. The two minus signs from $B_5^*B_5$ and $\Omega^*\Omega$ give $\mathcal R^*\mathcal R=1$. Gauge covariance follows from the conjugate pair of $SU(6)$ generators, $q\sigma_3$ for $X$, and $\Omega(-t^*)\Omega^{-1}=t$ for symplectic generators. The even modes are one left-handed Weyl field and its conjugate. Take $A_\mu$ even and $A_5$ odd.

The rotation $\Lambda_5=\mathrm{diag}(1,-1,-1,-1,-1)$ lies in $SO^+(4,1)$. Its lift in this convention is $\Gamma^1\Gamma^2\Gamma^3\Gamma^5=-\gamma^0$. On the doubled fermions set
$$
 {\cal CP}=\Lambda_5\circ J=(-\gamma^0)\otimes\sigma_1\otimes I_4 .
$$
Both factors separately anticommute with $P_{\rm orb}$. Their product commutes with it, preserves the reality condition and squares to $+1$. On a left-handed zero mode it sends
$\psi_L(x)\mapsto(i\sigma_2\otimes\Omega)\psi_L^*(x_P)$
with $x_P=(x^0,-\mathbf x)$. Thus the action of charge conjugation on this mode follows from the representation of $J$ and the reality constraint. `verify_5d_cp_algebra` checks these matrix identities and the kinetic term. The bilinear $\bar\Psi\sigma_3\Psi$ is odd under the two transformations $P_{\rm orb}$ and ${\cal CP}$. A kink profile odd in $y$ compensates this sign.

To make the phase convention explicit, contract two left-handed spinors with the antisymmetric matrix $A=\sigma_2$. For $S=i\sigma_2$ one has $S^T A S=-A^*$, where the minus sign implements reversal of the two Grassmann fields in the Hermitian conjugate. With the real symplectic tensors and scalar rules in Section 4, the mass operators thus map to their conjugates for real couplings. Using $i\sigma_2$ instead as the contraction changes the common mass convention by a factor of $i$ or $-i$. The product over the 20 colored Dirac species is unchanged since $i^{20}=1$.

### 2.2 Topological terms

$\mathrm{Tr}(F\wedge F)$ is a four-form. A bulk Lorentz scalar action in five dimensions would need an additional one-form. For constant coefficients the ordinary $SU(6)$ Chern–Simons polynomial is odd under $J$ because its exterior derivative contains $\mathrm{Tr}F_6^3$. The symplectic factors lack the cubic invariant. Terms $A_X F_X^2$, $A_X\mathrm{Tr}F_i^2$ and $A_X\mathrm{Tr}{\cal R}_{\rm curv}^2$ are odd in $A_X$. The rotation preserves bulk orientation. These parities exclude the listed constant terms. They do not analyze possible localized inflow, additional background fields or global anomalies.

## 3. The bare angle and the determinant branch

Assume all spin $G_4$ bundles allowed by the quotient are summed over, without an extra CP-transforming topological sector. Let $w$ be the common obstruction to lifting to the covering non-Abelian group. On an oriented spin four-manifold $m=\tfrac12\int {\cal P}(w)$ is defined modulo two. Using the charge normalization of [Vecchi, §II](https://arxiv.org/html/2507.10680v1#S2), the fractional parts for $SU(N)/\mathbb Z_k$ and $USp(2r)/\mathbb Z_2$ are $-N(N-1)m/k^2$ and $rm/2$ modulo one. Here
$$
 (Q_6,Q_L,Q_R,Q_X)=(n_6+m/2,n_L,n_R,n_X).
$$
The $X$ factor is outside the quotient. Integer instantons and a sector with half-integral $Q_6$ give period $4\pi$ for its angle, with no compensating $2\pi$ shift in the other angles.

For smooth bundles on the interval the two restrictions have the same characteristic numbers. Write the boundary coefficients in a common four-dimensional orientation and set $\Theta_6=\theta_6^{(0)}+\theta_6^{(\pi R)}$. CP reverses the four-dimensional orientation. Invariance of the path-integral weight requires $2\Theta_6\in4\pi\mathbb Z$. Since $SU(3)_c\subset SU(4)_C\subset SU(6)$ has index one,
$$
 \theta_{\rm QCD}^{\rm bare}=\Theta_6=0\pmod{2\pi}.
$$
This argument constrains the sum. Separately quantizing each boundary coupling would require a separate locality or bundle assumption.

### 3.1 Explicit flux check

On $T^2_{12}\times T^2_{34}$, give the two symplectic factors identical Cartan fluxes. In units of $1/2$, take
$$
 c_{12}=(1,1,1,-1,-1,-1),\quad
 p_{12}=(1,-1,1,-1),\quad p_{34}=(1,-1,-1,1).
$$
For $c_{34}$ choose first $c_{12}$, then $(-1,1,1,1,-1,-1)$ in the same units. The weights $\pm c^i+p^a$ have integer flux. Restoring the factors of $1/2$, the dot products give $Q_6=3/2,1/2$ and $Q_L=Q_R=0$. For each symplectic component $a$, summing $(c_{12}^i+p_{12}^a)(c_{34}^i+p_{34}^a)$ over $i$ gives respectively $(3,3,0,0)$ and $(2,2,-1,-1)$. `verify_global_theta_structure` uses rational arithmetic.

### 3.2 What survives mass splitting

Applying the matching idea of [Vecchi, Eq. (9)](https://arxiv.org/html/2507.10680v1#S2) to split fermion masses requires following their determinant. For example, take a complex bidoublet with real diagonal entries $(2,1,M,M)$, $M>0$, coupled with $Y_0=I_3$ and $\widetilde Y_0=\mathrm{diag}(0,0,-3/2)$ to the bidoublet and its symplectic conjugate. The mass matrices are
$$
 \mathrm{diag}(2,2,1/2),\quad \mathrm{diag}(1,1,-2),\quad
 M\,\mathrm{diag}(1,1,-1/2),\quad M\,\mathrm{diag}(1,1,-1/2).
$$
Their determinant product is $-M^6$. The index-weighted signs on the two flux examples are $-1,+1$, both real. The index calculation gives only signs. It does not give the functional determinant magnitudes. This illustrates the distinction between invariance under CP and choosing the low-energy sign. It does not establish a general matching theorem. In the model below a real bidoublet removes one possible complex scalar coupling, but the real up–down splitting still permits a choice of sign.

## 4. Fields and leading operators

### 4.1 Matter and breaking pattern

All fermions below are left-handed Weyl zero modes. A bar denotes the conjugate $SU(6)$ representation. The scalar and Yukawa couplings below refer to canonically normalized four-dimensional fields. For example, the interactions can be localized on an orbifold boundary and their zero-mode overlaps included in the matched couplings. We use four-dimensional operator dimensions throughout. The construction does not determine these overlaps or the sizes of the Wilson coefficients.

| Field | $SU(6)$ | $USp(4)_L$ | $USp(4)_R$ | $X$ | Copies |
|---|---:|---:|---:|---:|---:|
| $\psi_L$ | $6$ | 4 | 1 | $-1$ | 3 |
| $\psi_R^c$ | $\bar6$ | 1 | 4 | $1$ | 3 |
| ${\cal D},{\cal D}^c$ | $6,\bar6$ | 1 | 4 | $11,-14$ | one pair |
| ${\cal E},{\cal E}^c$ | $6,\bar6$ | 4 | 1 | $-11,14$ | one pair |
| $\eta_a$ | 1 | 1 | 1 | $-12$ | 2 complex |
| $\rho$ | 1 | 1 | 1 | $3$ | 1 complex |
| $\Phi_R$ | 1 | 4 | 4 | 0 | 1 real |
| $\Sigma_{15}$ | $\overline{15}$ | 1 | 1 | 2 | 1 complex |
| $\Delta_R$ | $21$ | 1 | 10 | $-2$ | 1 complex |
| $\Sigma_{35}$ | $35$ | 1 | 1 | 0 | 1 real |
| $S_L,S_R$ | 1 | $5,1$ | $1,5$ | 0 | 1 each, real |
| $T_L,T_R$ | 1 | $10,1$ | $1,10$ | 0 | 2 and 3, real |

The $21$ in $\psi_R^c\psi_R^c\Delta_R$ contracts the symmetric product of two $\bar6$'s. The center acts trivially on each row. With $T(\mathbf{fund})=1/2$, the $SU(6)^3,SU(6)^2X,\mathrm{grav}^2 X,X^3$ sums vanish by conjugate representations and opposite charges in the spectrum. The two $USp(4)^2 X$ sums are $3[-3-11+14]$ and $3[3+11-14]$. Each symplectic factor sees 30 Weyl fundamentals, even for the usual Witten test. These are zero-mode tests.

Choose the scalar CP action to be complex conjugation with $\Omega$ on each symplectic fundamental index and the dual action on a dual index. Thus the singlets and $\Sigma_{15}$ are conjugated, while the two-index tensors $S$ and $\Delta_R$ transform on their symplectic indices as $A\mapsto\Omega A^*\Omega^T$. For the bidoublet use $\Phi_R\mapsto\Omega\Phi_R^*\Omega^\dagger$.

Assume real high-scale expectation values. A $56$ entry of $\Sigma_{15}$ pairs the extra colorless $5,6$ components of $\psi$ through the antisymmetric contraction. The adjoint $\Sigma_{35}$ points along $\mathrm{diag}(1,1,1,-3,0,0)$ and transforms as $+\Sigma_{35}^T$ under CP. Take $\Delta_R$ along $44$ with $T_{3R}=+1$. For
$$
 H_6=\mathrm{diag}(1,1,1,1,-2,-2),\quad
 B-L=\mathrm{diag}(1/3,1/3,1/3,-1,0,0)
$$
the combinations $Y_{\rm hyp}=T_{3R}+(B-L)/2$ and
$X'=X-H_6/2-3(B-L)/2$ annihilate these large VEVs. In particular the two charged VEVs have $(X,H_6,B-L)=(2,4,0),(-2,2,-2)$. The surviving Abelian symmetry acting on the singlets therefore has their original $X$ charges. The shifts in $X'$ cancel in a same-color $6\,\bar6$ mass.

The real bidoublet obeys $\Phi_R=\Omega\Phi_R^*\Omega^T$. Its symplectic conjugate supplies no independent Yukawa matrix and the quadratic norm is $\mathrm{Tr}\Phi_R^\dagger\Phi_R$. Complex eigenvalues occur in conjugate pairs and real eigenvalues have even algebraic multiplicity by the commuting anti-linear map squaring to $-1$. The ordinary complex determinant is nonnegative. This fact alone gives no sign guarantee for the split quark masses.

For the matching choose
$$
 \langle\Phi_R\rangle=\mathrm{diag}(v_\phi,v_\phi,M_G,M_G),\quad
 v_\phi=174.10/\sqrt{2},\qquad
 \langle T_{R1}\rangle=v_T\,\mathrm{diag}(1,-1,0,0).
$$
The last two entries of $T_{R1}$ vanish. One can use $S_{L,R}$ along $\mathrm{diag}(i\sigma_2,-i\sigma_2)$ and two lower-block adjoints per side along $\sigma_1,\sigma_3$ to break the extra continuous symplectic generators. For the adjoint CP rule $T\mapsto+\Omega T^*\Omega^{-1}$, compose CP with $\Omega$ on each symplectic factor. The net intertwiner is $-I_4$ and the indicated real VEVs are invariant. This gauge-equivalent CP squares on the Weyl fields to the common symplectic center, a gauge transformation. The high-scale potential selecting the alignments is assumed. The colorless $SU(2)'$ acting on indices $5,6$ of $SU(6)$ remains a spectator here.

The calculation keeps only the common real colored Yukawa $Y$ and the real splitting $-C_T\psi_L\Phi_R T_{R1}\psi_R^c/\Lambda$. The sign defines $C_T$ so its contribution adds in the up sector, where the right conjugate has $T_{3R}=-1/2$. Other allowed real insertions are set to zero or absorbed in matched parameters when they have the same action. An independent splitting of the lower block is not fitted.

### 4.2 Selection rules relevant to the determinant

The charged-singlet couplings at dimension four are $\eta_a{\cal D}\psi_R^c$, $\rho{\cal D}{\cal D}^c$ and $\rho^*{\cal E}{\cal E}^c$, in addition to $\psi_L\Phi_R\psi_R^c$. The following charge check is restricted to colored masses in the specified vacuum. For the nine pairs of a $6$ and a $\bar6$ the charges are
$$
\begin{array}{c|rrr}
 &\psi_R^c &{\cal D}^c&{\cal E}^c\\ \hline
 \psi_L &0&-15&13\\
 {\cal D}&12&-3&25\\
 {\cal E}&-10&-25&3
\end{array}
$$
Opposite symplectic factors need a bidoublet. All singlet insertions have charges in $3\mathbb Z$. `enumerate_operators` adds up to dimension seven using the minimal bidoublet and the four letters $\eta,\eta^*,\rho,\rho^*$. In this list no dimension-five charged-singlet dressing fills a forbidden block or gives a diagonal phase. For example the upper-right charge $-15$ needs both $\eta^*\rho$ and $\Phi_R$. The statement excludes extra neutral spurions. The one-tensor terms involving $\Sigma_{15}$ or $\Delta_R$ on the specified VEVs select noncolored indices.

At dimension six the following terms give first-order sensitivities. The operators below use left-handed fields. In the mass convention $-\bar q_L{\cal M}q_R+\mathrm{h.c.}$ their Hermitian conjugates supply the entries of ${\cal M}$, so we use $e_a=\langle\eta_a^*\rangle$, $r=\langle\rho^*\rangle>0$. This fixes which of two CP-conjugate solutions gives positive $J$. All the $c$'s are real, with independent ordered $a,b$ for a fermion operator plus its Hermitian conjugate.
$$
\begin{array}{ll}
 (a)&c^{ij}_{ab}(\eta_a^*\eta_b)\psi_{L,i}\Phi_R\psi^c_{R,j}/\Lambda^2,\\
 (b)&c^{\prime i}_a(\eta_a^*\rho)\psi_{L,i}\Phi_R{\cal D}^c/\Lambda^2,\\
 (c)&c^D_{ab}(\eta_a^*\eta_b)\rho{\cal D}{\cal D}^c/\Lambda^2,\\
 (d)&c^E_{ab}(\eta_a^*\eta_b)\rho^*{\cal E}{\cal E}^c/\Lambda^2,\\
 (e)&c_F i(\eta_2^*\eta_1-\eta_1^*\eta_2)\mathrm{Tr}(F_6\widetilde F_6)/\Lambda^2 .
\end{array}
$$
The last line multiplies two CP-odd factors. Insertions of $|\rho|^2$ in real diagonal couplings have zero imaginary trace at this order. Corrections solely to the lower-left mixing row leave a triangular determinant unchanged. The dimension-five $\eta_a\rho^4/\Lambda+\mathrm{h.c.}$ fixes the common singlet phase. The enumeration is not a basis of all five-dimensional or symmetry-breaking operators.

Neutral insertions matter even for the determinant sign. For instance $c_{DT}\rho{\cal D}^T\Omega T_{R1}{\cal D}^c/\Lambda$ changes the two upper vector-like Yukawas by $\pm c_{DT}v_T/\Lambda$. Holding the rest of the fit fixed, the full determinant is multiplied by
$$
 1-\left(\frac{c_{DT}v_T}{y_D\Lambda}\right)^2.
$$
At the working point $v_T/\Lambda=0.171$ and $y_D=10^{-4}$. The determinant vanishes at $|c_{DT}|=5.85\times10^{-4}$ to the displayed precision and reverses sign above that value. `real_splitting_test` in `benchmark.py` checks this deformation by direct determinants. It changes the spectrum and would require a refit. The small real couplings and flavor hierarchies are held fixed in the phase samples.

## 5. Scalar tuning, spontaneous CP breaking and quark matching

### 5.1 The tuned mass parameters

Write the potential portal as
$$
 V_{\rm portal}=(\eta^\dagger\gamma\eta+\gamma_r|\rho|^2)
                          \mathrm{Tr}(\Phi_R^\dagger\Phi_R),
 \qquad \gamma=\gamma^T\in\mathbb R^{2\times2}.
$$
The trace at the VEV is $S_\Phi=2M_G^2+2v_\phi^2\simeq 2.00\times10^{32}\ {\rm GeV}^2$.
If $V$ contains $-\eta^\dagger m^2_{\rm in}\eta$, the retained parameter is
$m^2_{\rm eff}=m^2_{\rm in}-S_\Phi\gamma$, and likewise for $\rho$.
For a unit entry, the shift is $2.22\times10^{13}$ times $v_0^2$ with $v_0=3.0\times10^9$, or $1.17\times10^{13}$ and $1.41\times10^{13}$ times the two actual squared singlet VEVs. The off-diagonal convention includes both conjugate terms.

| Entry | Retained mass parameter in ${\rm GeV}^2$ | Retained fraction of a unit shift |
|---|---:|---:|
| $11$ | $1.296\times10^{19}$ | $6.48\times10^{-14}$ |
| $22$ | $9.00\times10^{18}$ | $4.50\times10^{-14}$ |
| $12$ | $1.35\times10^{18}$ | $6.75\times10^{-15}$ |
| $\rho$ | $9.36\times10^{16}$ | $4.68\times10^{-16}$ |

These fractions also give the portal magnitudes at which each direct shift equals the retained entry. No symmetry enforcing such small portals is supplied. **Every portal draw in Section 6 holds the matched potential fixed** by adjusting input parameters. Even a draw that passes the phase test can require this cancellation. Matching of quartics, stability of the full scalar potential and loop corrections to its mass parameters are additional issues. The ensemble does not weight the cost of these adjustments.

### 5.2 A local CP-breaking minimum of the matched singlet potential

Use $p=(x,y,z,t)=(|\eta_1|^2,|\eta_2|^2,|\rho|^2,\mathrm{Re}(\eta_1^*\eta_2))/v_0^2$,
$D=\sqrt{x+0.49y-1.4t}$ and $\varphi=\arg[(\eta_1-0.7\eta_2)\rho^4]$. The actual real potential used is
$$
 \frac{V}{v_0^4}=\tfrac12 p^T Kp-b^Tp+2\frac{v_0}{\Lambda}z^2 D\cos\varphi,\qquad
 b=(1.44,1,0.0104,0.30)^T,
$$
$$
 K=\begin{pmatrix}
  1&-0.3&0.002&0.1\\
  -0.3&1&0.002&-0.1\\
  0.002&0.002&0.8&0\\
  0.1&-0.1&0&2.8
 \end{pmatrix}.
$$
The last term is precisely $(\eta_1-0.7\eta_2)\rho^4/\Lambda+\mathrm{h.c.}$ in $V$. With $r>0$ choose $\varphi=\pi$, solve for $p$ starting at $K^{-1}b$, and take the solution with positive relative phase. At the working scale,
$$
 p=(1.90472,1.58097,0.00428578,0.0955801),\quad
 e_1=4.14035\times10^9 e^{-2.55825 i},\quad e_2=3.77209\times10^9 e^{-1.04256 i},
 \quad r=1.96398\times10^8 .
$$
The relative phase $\arg(e_1^*e_2)$ is $1.51569$ rad in the mass convention. Complex conjugation gives the other sign. Since $xy>t^2$, $z>0$, and the reduced Hessian has smallest eigenvalue $0.69992$, this is an interior minimum in the four invariants. The phase curvature is positive. This tests a local minimum within the matched singlet EFT.

For $q=\sqrt2(\mathrm{Re}\,\eta_1^*,\mathrm{Im}\,\eta_1^*,\mathrm{Re}\,\eta_2^*,\mathrm{Im}\,\eta_2^*,\mathrm{Re}\,\rho^*,\mathrm{Im}\,\rho^*)/v_0$ and $J_p=\partial p/\partial q$, the canonical Hessian divided by $v_0^2$ is
$$
 J_p^T H_p J_p + 2(v_0/\Lambda)z^2D\,(\nabla_q\varphi)(\nabla_q\varphi)^T .
$$
Here $H_p$ is the Hessian at $\varphi=\pi$. Projecting out the $X'$ direction leaves five squared masses
$(3.3674\times10^{10},6.1714\times10^{16},2.1460\times10^{19},3.8961\times10^{19},4.6241\times10^{19})\ {\rm GeV}^2$.
The lightest is the pseudo-Goldstone of the common phase. The curvature along the normalized phase direction perpendicular to the gauge orbit gives
$$
 m_{a,\mathrm{axis}}^2=\frac{|e_1-0.7e_2|r^2}{\Lambda}
          \left(16+\frac{r^2}{|e_1|^2+|e_2|^2}\right).
$$
It agrees at the quoted precision with the projected eigenvalue. Using the same $\Lambda$ as the quark operators gives $m_a=183.5$ TeV, compared with $98.45$ TeV for the gravity-scale comparison.

### 5.3 Four colored sectors

With $y_D=10^{-4}$, $y_E=1$, let $M_D=y_D r=1.96398\times10^4$, $M_E=y_E r=1.96398\times10^8$.
The common row $B=f_1e_1+f_2e_2$ uses
$f_1=10^{-5}(1.2,1.8,0.4)$ and $f_2=10^{-5}(0.3,0.9,1.9)$.
Its norm is $1.23230\times10^5$, giving $\|B\|/M_D=6.2745$.
Define
$$
 {\cal M}_s=\begin{pmatrix}m_s&0\\ \sigma_s B&M_D\end{pmatrix},
 \qquad s=u,d,3,4,\qquad \sigma_s=(+,-,+,-)_s .
$$
The signs are a convention for the vector-like pair. We use $\Phi_R\to g_L\Phi_R g_R^\dagger$. Both right fields couple to $\psi_L^T\Omega\Phi_R$ and to ${\cal D}^T\Omega$. Multiplying each right quartet by $\Omega^T$ pairs the components, since $\Omega\langle\Phi_R\rangle\Omega^T=\langle\Phi_R\rangle$. Rephasing both vector-like fields by $\sigma_s$ then flips both off-diagonal entries together. In this convention operator (b) has the same sign factor as $B$. The Schur complement is invariant. `contraction_check` in `quality.py` builds the $20\times20$ colored matrix with explicit $\Omega$ tensors, including ${\cal E}$, and checks the determinant phases before and after the basis change for (a)–(d) separately and together.

The unperturbed real matrices obey
$$
 Y=\frac{m_u+m_d}{2v_\phi},\qquad
 T=\frac{m_u-m_d}{2v_\phi}=\frac{v_T}{\Lambda}C_T,\qquad
 m_3=m_4=M_GY .
$$
A direct SVD of the two light-sector $4\times4$ matrices gives light masses
$(0.00110,0.520,138.0)$ and $(0.00240,0.0470,2.38)$, and two heavy masses near $1.24785\times10^5$. These use the original approximate targets near $M_D$, without running the flavor matrices between that scale and $M_G$. For left singular vectors $U_u,U_d$ ordered by ascending mass, project onto the weak doublets before retaining the three light columns,
$$
 V=[U_u^\dagger\,\mathrm{diag}(1,1,1,0)\,U_d]_{1:3,1:3},\qquad
 |V|=\begin{pmatrix}
 .97435&.22500&.00373\\
 .22487&.97349&.04180\\
 .00849&.04110&.99912
 \end{pmatrix}.
$$
This gives $J=\mathrm{Im}(V_{us}V_{cb}V_{ub}^*V_{cs}^*)=3.0800\times10^{-5}$,
$\arg[-V_{ud}V_{ub}^*/(V_{cd}V_{cb}^*)]=1.12347$ rad and
$\max|V^\dagger V-I|=6.71\times10^{-7}$.
The original fit used the unprojected overlap $U_u^\dagger U_d$. The projector here removes the weak singlet $\mathcal D$ from the left-handed charged current. With the fitted real matrices held fixed, all ten relative residuals are below $4\times10^{-6}$. The targets are the six masses above, $(|V_{us}|,|V_{cb}|,|V_{ub}|)=(0.225,0.0418,0.00373)$ and $J=3.08\times10^{-5}$. The angle is an output of the fit.

The original least-squares search (seed 42) varied six positive singular values and three real rotations in $m_u=D_u O_u$ and $m_d=O_L D_d O_R^T$. Thus 15 real parameters were used for ten targets. The singular values of $Y$ and the inverse matrices in the phase calculation refer to this particular fit. We do not average over possible fits.

Each color fundamental contributes once to the QCD determinant phase. Including all four ${\cal E}$ copies gives
$$
 \det_{\mathrm{colored}}=
 M_D^4 M_E^4\,\det m_u\,\det m_d\, (M_G^3\det Y)^2 .
$$
The fit has $\det m_u,\det m_d>0$ and $\det Y=4.75458\times10^{-8}$. The analytic product is positive, with a numerical phase below $10^{-14}$ rad. With the bare-angle assumption of Section 3 this yields $\bar\theta_{\rm tree}=0$ in the leading texture, before the perturbations in Section 6. Selecting this real sign branch is necessary. The construction does not explain that selection.

### 5.4 Coefficient size and the missing triplets

The physical top and bottom masses are singular values **after** mixing. Replacing the fitted $33$ entries by them gives $T_{33}\simeq0.551$, the source of the earlier $5.60$–$11.19$ estimate. In the supplied fit $Y_{33}=0.686930$, $T_{33}=0.705143$, and $|(Y-T)_{33}/(Y+T)_{33}|=0.01308$. The largest entry of $C_T$ is its $33$ entry.

| Suppression scale | $v_T$ | Top/bottom shortcut | Fitted $\max_{ij}\lvert C_T^{ij}\rvert$ |
|---|---:|---:|---:|
| $M_{\rm grav}$ | $3.0\times10^{16}$ | 5.596 | 7.164 |
| $M_{\rm grav}$ | $1.5\times10^{16}$ | 11.192 | 14.327 |
| $\Lambda$ | $3.0\times10^{16}$ | 1.611 | 2.062 |
| $\Lambda$ | $1.5\times10^{16}$ | 3.222 | 4.124 |

We use the last row. The range $[-5.6,5.6]$ for unknown dimension-six coefficients accommodates this fitted dimension-five size. No symmetry relating coefficients of different dimensions is assumed. In each cutoff comparison the real matrices $Y,T$ stay fixed and $C_T=\Lambda T/v_T$ adjusts to keep the fit. In particular, at $M_{\rm grav}$ with the smaller $v_T$, the fitted coefficient exceeds $4\pi$. That row is a sensitivity test without a claim of weak coupling.

The lower two components of $\psi_L,\psi_R^c$ contain **two Dirac triplets per singular value**. Before the tiny mixing with ${\cal D}$, the three masses are
$$
 M_G\,s_i(Y)=(1.49604\times10^{11},\ 4.61193\times10^{13},\ 6.89109\times10^{15}).
$$
Diagonalizing either lower $4\times4$ block also gives one state at $1.96398\times10^4$ and leaves the three displayed masses unchanged to the precision shown. The large VEV is not their common mass. Both their determinant phases and their running matter even though all three exceed the CP-breaking scale.

## 6. Phase budget and its limits

### 6.1 Correlated mass perturbations

Work in the convention $\bar\theta=\theta_{\rm bare}+\arg\det_{\rm colored}$.
Let $z_{ab}=e_a^* e_b/\Lambda^2$ and define
$$
 \delta Y_{ij}=\sum_{ab}c^{ij}_{ab}z_{ab},\quad
 A_i=\sum_a c^{\prime i}_a e_a^*r/\Lambda^2,\quad
 \delta D=r\sum_{ab}c^D_{ab}z_{ab},\quad
 \delta E=r\sum_{ab}c^E_{ab}z_{ab}.
$$
For $V_s=(v_\phi,v_\phi,M_G,M_G)_s$,
$$
 \delta{\cal M}_s=\begin{pmatrix}
 V_s\delta Y&\sigma_s V_s A\\0&\delta D
 \end{pmatrix},\qquad
 K_m=v_\phi(m_u^{-1}+m_d^{-1})+2Y^{-1}.
$$
Summing $\mathrm{Im\,Tr}({\cal M}_s^{-1}\delta{\cal M}_s)$, including ${\cal E}$, gives
$$
 \delta\bar\theta^{(6)}=\mathrm{Im}\left[
 \mathrm{Tr}(K_m\delta Y)-B K_m A/M_D
       +4\delta D/M_D+4\delta E/M_E\right]
 -\frac{32\pi^2}{g_6^2}\,c_F\,\mathrm{Im}\,z_{12}.
$$
The last term uses $g_6^2\theta\,\mathrm{Tr}(F\widetilde F)/(16\pi^2)$, with $g_6^2(M_c)=0.59203$ from the recounted spectrum. The same Wilson matrix acts in all four sectors. For the two extra triplets in each family the $M_G$ cancels, leaving $2\,\mathrm{Im\,Tr}(Y^{-1}\delta Y)$. The largest singular value of $Y^{-1}$ is $6.6843\times10^4$.

One can check the gauge choice $r>0$ by restoring complex $r$. Under $X'$ the charges of $e_a,r$ are $12,-3$, so $B,A,M_D$ have charges $12,-15,-3$. The product $B K_m A/M_D$ is invariant. For $M_E$ and $\delta E$ the prefactor is then $r^*$, so both fractional mass shifts are invariant and the four unperturbed $D$ phases cancel the four $E$ phases.

The inverse-Yukawa term is present even when the extra triplets are integrated out **before** CP breaking. With the singlets treated as backgrounds, the exact Schur factorization for either lower sector is
$$
 \det({\cal M}_s+\delta{\cal M}_s)=
 M_G^3\det(Y+\delta Y)
 \big[M_D+\delta D-B(Y+\delta Y)^{-1}A\big] .
$$
The first determinant supplies a field-dependent anomalous phase on decoupling. The bracket is the remaining vector-like mass. Substituting the singlet VEVs and expanding reproduces the lower-sector terms in the trace formula. This is an accounting identity for the mass contribution and omits running between thresholds.

**One-coefficient check.** Take just $c^{11}_{12}=1$, all other coefficients in (a)–(e) zero. The rank-one determinant identity gives the phase
$$
 \arg\left[(1+z_{12}v_\phi(m_u^{-1})_{11})
           (1+z_{12}v_\phi(m_d^{-1})_{11})
           (1+z_{12}(Y^{-1})_{11})^2\right].
$$
At the working cutoff this is $3.48149\times10^{-10}$. The lower blocks alone give $2.70070\times10^{-10}$ at first order. Recomputing the quark fit observables with this perturbation at 60-digit precision gives a maximum relative change of $1.28\times10^{-11}$ in the ten observables, leaving all relative residuals below $4\times10^{-6}$. Thus a violation in the computed mass terms does not require a large coefficient or a loop. Even at $M_{\rm grav}$, changing this one coefficient from 1 to 5.6 raises the phase from $2.88464\times10^{-11}$ to $1.61540\times10^{-10}$.

### 6.2 Radiative terms retained

We distinguish the submitted loop estimate, used for comparing the changes one by one, from a neutral-scalar calculation using the split mass matrices. Both use the **matched** vacuum. They do not bound other matching corrections.

For the comparison, use the log-plus-one prescription in the original code. In canonical singlet coordinates let $u=v_0q$, $\Gamma=\mathrm{diag}(\gamma\otimes I_2,\gamma_r I_2)$, and $F_i=(f_1,if_1,f_2,if_2,0,0)_i/\sqrt2$. If $U_a$ are the four modes projected perpendicular to the two common phase directions and $s_a$ their squared masses, this estimate is
$$
 \theta_{\rm ref}=\frac{2}{16\pi^2}\sum_a
 \frac{U_a^T(2\Gamma u)}{s_a}\bigg[1+\log\frac{s_a}{M_D^2}\bigg]\,
 \mathrm{Im}[(U_a^T F)B^\dagger].
$$
It retains the old portal normalization. The leading log of [Alves and Nishi, Eqs. (113)–(114)](https://arxiv.org/html/2506.03257v1#S7) motivates the comparison. The added constant and use of the bare $M_D$ are choices in the original estimate, not a derivation of all finite terms. At $(\gamma_{11},\gamma_{22},\gamma_{12},\gamma_r)=(1,0.8,0.5,0)$, this gives $1.4424\times10^{-11}$, or $1.2232\times10^{-11}$ using the physical heavy $U$ mass inside the log.

**Neutral scalar calculation.** Use a canonical light doublet with upper bidoublet $(\widetilde H,H)/\sqrt2$, consistent with $v_\phi=174.10/\sqrt2$ and kinetic term $\mathrm{Tr}|D_\mu\Phi_R|^2$. The upper trace is $H^\dagger H$. A canonically normalized real radial fluctuation takes $V_s\to V_s+h/2$. To first order in the portal mixing, the radial Yukawa is $m_s/(2V_s)$ in the upper $3\times3$ block and the mixing mass squared is $2V_s U_a^T\Gamma u$. Their product fixes the normalization without the extra factor two in the reference portal. Use $h_s=(125,125,M_G,M_G)_s^2$ for the radial **squared** masses, taking one unmixed radial direction per bidoublet block. The large radial mass is an assumption independent of the triplet masses.

Now $U_a,s_a$ refer to **all five** physical singlet modes. Write
$$
 \widehat F_a=U_a^TF,\quad d_a=y_D(U_{5a}+iU_{6a})/\sqrt2,\quad
 d^E_a=y_E(U_{5a}-iU_{6a})/\sqrt2,\quad
 {\cal M}_s=L_s\,\mathrm{diag}(\sqrt{t_j})\,R_s^\dagger .
$$
For a function of the squared fermion mass put
$K_s[f]=R_s\,\mathrm{diag}(f(t_j))\,R_s^\dagger{\cal M}_s^\dagger e_4$,
where $e_4$ is the fourth unit vector. At zero external momentum use the kernels
$$
 W(a,b,t)=\int_0^\infty\frac{x\,dx}{(x+a)(x+b)(x+t)},\qquad
 B_0(a,t)=1-\frac{a\log(a/v_0^2)-t\log(t/v_0^2)}{a-t}
$$
with continuous limits at equal arguments. For example $W(a,0,t)=\log(a/t)/(a-t)$, which reduces to the leading log divided by $a$ when $a\gg t$.

In the mass convention of Section 4, a real scalar of squared mass $a$ with vertex $-iY_s$ contributes the chirality-changing self-energy
$$
 16\pi^2\delta{\cal M}_s=-Y_s{\cal M}_s^\dagger
           B_0(a,{\cal M}_s{\cal M}_s^\dagger)Y_s
$$
up to the common subtraction. This follows by taking the mass numerator of the internal fermion propagator in its mass basis and rotating back. Hermitian kinetic renormalizations have real traces. For an off-diagonal squared mass insertion, the scalar divided difference is
$(B_0(a,t)-B_0(b,t))/(a-b)=-W(a,b,t)$. The mixed term therefore has the opposite sign and a sum of the two vertex orderings.

Put $P=\mathrm{diag}(1,1,1,0)$ and $H_s=P{\cal M}_s/(2V_s)$. Two radial vertices give a real trace, since cycling the inverse mass to the end leaves the trace of $P[{\cal M}_s{\cal M}_s^\dagger f({\cal M}_s{\cal M}_s^\dagger)]P/(4V_s^2)$ for a real kernel $f$. With a singlet vertex $G_{sa}=e_4(\sigma_s \widehat F_a,d_a)$ one has
$H_s{\cal M}_s^{-1}G_{sa}=0$ and
$G_{sa}{\cal M}_s^{-1}H_s=e_4(\sigma_s(\widehat F_a-d_a B/M_D),0)/(2V_s)$.
Consequently the mixed exchange contributes
$$
 16\pi^2\theta_{\rm mix}
 = \sum_{s,a} (U_a^T\Gamma u)\,
  \mathrm{Im}\left\{\sigma_s(\widehat F_a-d_a B/M_D)
     \big[K_s[W(s_a,h_s,\cdot)]\big]_{1:3}\right\}.
$$
For two singlet vertices $G_{sa}{\cal M}_s^{-1}G_{sa}=(d_a/M_D)G_{sa}$, giving
$$
 16\pi^2\theta_{\rm sing}=-\mathrm{Im}\left[
 \sum_{s,a}\frac{d_a}{M_D}(\sigma_s\widehat F_a,d_a)K_s[B_0(s_a,\cdot)]
 +4\sum_a(d_a^E)^2 B_0(s_a,M_E^2)\right].
$$
A real constant in $B_0$ cancels in the imaginary sum, checked in `neutral_thresholds`. The gauge direction has imaginary couplings proportional to the corresponding mass rows with real charge factors and makes no imaginary trace. The mixed integral is evaluated by divided differences and checked against direct quadrature at light and heavy masses, with relative differences below $10^{-11}$.

For the same portal example, $\theta_{\rm mix}=5.892\times10^{-12}$, including $4.06\times10^{-24}$ from the two lower sectors. Taking their radial mass from $M_G/2$ to $2M_G$ changes that part from $1.57\times10^{-23}$ to $1.02\times10^{-24}$. The pure singlet sum is approximately $1.4\times10^{-15}$. These estimates distinguish suppression by a heavy **scalar propagator** from the inverse-Yukawa enhancement of a local mass correction.

Even the scalar curvatures need matching. As a check, [Section 2.1 of the certificate](CERTIFICATE.md) diagonalizes both radials together with the five singlet modes. Merely switching on the example mixing between unchanged diagonal blocks gives a negative curvature. Adjusting the diagonal blocks to preserve the matched singlet Hessian and light radial mass at zero momentum gives a positive matrix. For this choice the unexpanded neutral loop gives $5.893\times10^{-12}$, agreeing with $\theta_{\rm mix}+\theta_{\rm sing}$. This checks the mixing expansion in one tuned example.

For orientation only, retaining the previous dimensional estimates with the revised $g_6$ gives
$4g_6^2\langle f_1^2+f_2^2\rangle/(16\pi^2)^2\simeq3.0\times10^{-14}$ for a unit scalar quartic and
$0.06\,y_b^2y_t^2 J/(4\pi)^3\simeq1.1\times10^{-13}$ with $y_{b,t}=m_{b,t}/174.10$. These are not two- and three-loop calculations for this spectrum. See [Dine and Draper](https://arxiv.org/abs/1506.05433) and [Valenti and Vecchi](https://arxiv.org/abs/2105.09122) for the underlying radiative issues. They are excluded from the draw totals, as are unknown GUT and Kaluza–Klein thresholds, running of the effective operators, and feedback of the varied portals on the matched potential.

### 6.3 Distributions and cutoff checks

For each draw, take the real entries of (a)–(e) independently uniform in $[-C,C]$ in the supplied flavor basis and the four independent portal entries uniformly in $[-G,G]$. The two half-widths describe different interactions. We use $C=5.6$ to cover the fitted higher-dimensional couplings at the working scale, and $G=1$ for the renormalizable portals unless indicated. We also test $G=C$, $G=0$ and values of $C$ equal to the fitted size. The singlet dimension-five term is recomputed at each cutoff. We form the **signed** sum before taking an absolute value. The distribution is conditional on the fit, the singlet tuning and the omitted operators. No naturalness or vacuum-stability weights enter.

The following controlled comparisons keep $\theta_{\rm ref}$ fixed in form. The first column of fractions uses the old mass prescription, including its original signs for (b) and no sampled gauge term. The second adds only the missing (a) term with the same Wilson draw. The third uses all the terms of §6.1. Each fraction is for an absolute phase below $10^{-10}$.

| Scale | $C$ | Old prescription | Add (a) on 3,4 | All selected terms |
|---|---:|---:|---:|---:|
| $M_{\rm grav}$ | 1 | 0.90403 | 0.87745 | 0.87647 |
| $M_{\rm grav}$ | 5.6 | 0.84767 | 0.48565 | 0.47991 |
| $\Lambda$ | 1 | 0.69578 | 0.25588 | 0.25044 |
| $\Lambda$ | 5.6 | 0.17853 | 0.04886 | 0.04571 |

The samples have 100,000 rows each. The first 30,000 draws of the first historical comparison give a median of $4.381\times10^{-11}$ and a fraction of 0.9024. We use NumPy `default_rng` with seed 777, drawing the 36, 6, 4, 4, 4 entries of $c,c',c^D,c^E,\gamma$ in row-major order, and seed 778 for $c_F$. All comparisons reuse these draws.

For the revised loop treatment the working sum is $\delta\bar\theta^{(6)}+\theta_{\rm mix}+\theta_{\rm sing}$. Each cell below gives the median and 95th percentile of an absolute contribution, both in units of $10^{-11}$ rad. Correlated terms cannot be combined by adding these medians.

| Term | $M_{\rm grav},\, C=1$ | $\Lambda,\, C=5.6$ |
|---|---:|---:|
| (a) $u,d$ | 0.394, 1.053 | 26.60, 71.16 |
| (a) $3,4$ | 1.311, 3.485 | 88.62, 235.56 |
| (b) $u,d$ | 0.0252, 0.0555 | 1.70, 3.75 |
| (b) $3,4$ | 0.132, 0.256 | 8.93, 17.30 |
| (c) each of the two pairs | 0.197, 0.521 | 13.31, 35.21 |
| (d) four ${\cal E}$ | 0.0000394, 0.000104 | 0.00266, 0.00705 |
| (e) gauge | 0.00447, 0.00851 | 0.302, 0.575 |
| Dimension six combined | 1.742, 4.651 | 117.75, 314.33 |
| Neutral scalar loops | 1.751, 4.551 | 1.731, 4.499 |
| **Signed sum, then absolute value** | **2.380, 6.644** | **117.71, 314.41** |

There is a direct distribution check on the missing (a) term. Its leading entry is proportional to $c^{11}_{12}-c^{11}_{21}$, a difference of two uniforms. Integrating this triangular density with the other eight pairs included gives a population median of $1.314\times10^{-11}$ at $M_{\rm grav},C=1$ and $8.881\times10^{-10}$ at the working point. [Section 3.1 of the certificate](CERTIFICATE.md) gives the derivation. The small differences from the table reflect finite sampling.

To separate coefficient and cutoff effects, the next table gives pass fractions with the corrected mass terms throughout. The intermediate cutoff $2\Lambda$ is the other review comparison in Section 7. Values of $C$ shown to three decimals are the fitted maxima before rounding. The smaller and larger fitted values correspond to $v_T=3.0\times10^{16}$ and $1.5\times10^{16}$ respectively. Rows with $C$ below the relevant fitted size are diagnostics only.

| Cutoff | $C$ | $G$ | Dimension six | With reference loop | With neutral loops |
|---|---:|---:|---:|---:|---:|
| $M_{\rm grav}$ | 1 | 1 | 1.00000 | 0.87647 | 0.99873 |
| $M_{\rm grav}$ | 5.6 | 1 | 0.51028 | 0.47991 | 0.50593 |
| $M_{\rm grav}$ | 7.164 | 1 | 0.41306 | 0.39587 | 0.40968 |
| $M_{\rm grav}$ | 11.2 | 1 | 0.27250 | 0.26711 | 0.27206 |
| $M_{\rm grav}$ | 14.327 | 1 | 0.21572 | 0.21388 | 0.21465 |
| $2\Lambda$ | 4.124 | 1 | 0.24703 | 0.24375 | 0.24619 |
| $2\Lambda$ | 5.6 | 1 | 0.18313 | 0.18225 | 0.18314 |
| $2\Lambda$ | 8.248 | 1 | 0.12641 | 0.12505 | 0.12609 |
| $\Lambda$ | 1 | 1 | 0.25399 | 0.25044 | 0.25360 |
| $\Lambda$ | 2.062 | 1 | 0.12641 | 0.12505 | 0.12606 |
| $\Lambda$ | 4.124 | 1 | 0.06262 | 0.06259 | 0.06330 |
| **$\Lambda$** | **5.6** | **1** | **0.04613** | **0.04571** | **0.04617** |
| $\Lambda$ | 5.6 | 5.6 | 0.04613 | 0.04442 | 0.04606 |
| $\Lambda$ | 5.6 | 0 | 0.04613 | 0.04613 | 0.04612 |
| $\Lambda$ | 11.2 | 1 | 0.02383 | 0.02301 | 0.02340 |

The unit-coefficient gravity comparison is sensitive to the loop prescription. Even at that higher scale, using half-widths equal to the actual fitted maxima gives neutral-loop pass fractions of 0.40968 and 0.21465. At the working scale, setting $C$ to the fitted dimension-five size of 4.124 gives 0.06330, compared with 0.04617 for the main test.

The mass operators dominate at the working point. For example, cap each $|\gamma_j|$ at its own retained mass fraction $g_j$ from Section 5.1 to keep each direct shift at or below the retained entry. Writing $\theta_{\rm mix}=\ell\cdot\gamma$, this gives $|\theta_{\rm mix}|\le\sum_j|\ell_j|g_j=3.09\times10^{-24}$ at the benchmark. This limit has effectively the $G=0$ phase budget. The pure singlet loop and the dimension-six problem persist.

### 6.4 Numerical checks and the former stability window

| Prefix size | Median absolute sum | 95th percentile | Fraction below $10^{-10}$ |
|---:|---:|---:|---:|
| 1,000 | $1.1855\times10^{-9}$ | $2.9960\times10^{-9}$ | 0.04200 |
| 3,000 | $1.1692\times10^{-9}$ | $3.1606\times10^{-9}$ | 0.04200 |
| 10,000 | $1.1643\times10^{-9}$ | $3.1711\times10^{-9}$ | 0.04690 |
| 30,000 | $1.1773\times10^{-9}$ | $3.1555\times10^{-9}$ | 0.04577 |
| 100,000 | $1.1771\times10^{-9}$ | $3.1441\times10^{-9}$ | 0.04617 |

These are nested prefixes at the working point. The binomial standard error at 100,000 is 0.00066. This quantifies sampling alone. As an independent check, [Fourier inversion of the uniform distributions](CERTIFICATE.md) gives $P=0.04666$ for the same affine test, within one sampling standard error.

For every working draw we also use the arguments of $\det(I+{\cal M}_s^{-1}\delta{\cal M}_s)$ and $4\arg(1+\delta E/M_E)$. The largest difference from the linear result was below $6\times10^{-18}$ rad, with zero pass/fail changes. A separate [rational bound](determinant_bound.py) on the log-determinant remainder gives less than $1.84\times10^{-17}$ rad throughout the working coefficient box, conditional on the loose input intervals in [Section 2.2 of the certificate](CERTIFICATE.md). The nearest draw to the pass boundary is $4.80\times10^{-15}$ rad away. This checks the selected mass perturbations only. It supplies no error bar on higher-dimensional physics.

The low pass fraction has a simple cause. For independent $c^{11}_{12},c^{11}_{21}$, their linear phase is a scaled difference of uniforms. Its triangular density puts the most probability in an interval centered on zero. Even the best shift from the other terms puts **less than 5.11%** within the phase bound at $C=5.6$, allowing for the nonlinear remainder. This [conditional bound](CERTIFICATE.md) assumes the remaining contributions are independent of those two draws apart from the bounded determinant remainder.

**Worst cases at fixed parameters.** The diagnostic is affine in the coefficients, $\theta_{\rm sing}+w\cdot c+\ell\cdot\gamma$. The maximum absolute value over the box is
$$
 |\theta_{\rm sing}|+C\sum_i|w_i|+G\sum_j|\ell_j|.
$$
The triangle inequality gives the upper bound and choosing each sign to align with the constant attains it. `corner` evaluates the corresponding nonlinear mass determinants too. At $M_{\rm grav}$ with $C=G=1$ the linear maximum is $1.495\times10^{-10}$ despite the high sample pass fraction. At the working benchmark $\sum_i|w_i|=1.02078\times10^{-9}$ and $\sum_j|\ell_j|=6.43577\times10^{-11}$. Requiring this **linear test alone** to pass everywhere gives a strict upper limit on $C$ of about 0.0349 for $G=1$ or 0.0980 for $G=0$. These numbers are far below the common coefficient range used for the fit.

**Check at the original scale pairs.** The old window used the maximum of three estimates. `former_window` in `quality.py` reproduces its five selected pairs out of 30. First keep $r=0.1v_\eta$ as in that test, interpret $v_\eta$ as $\sqrt{|e_1|^2+|e_2|^2}$ and use the fitted complex direction $e/\|e\|$. Take just $c^{11}_{12}=-c^{11}_{21}=5.6$ at the working cutoff. In the determinant of Section 6.1 replace $z_{12}$ by $11.2i\,\mathrm{Im}\,z_{12}$. The resulting phases at $v_\eta=10^9,3\times10^9,10^{10}$ are $1.243\times10^{-10},1.119\times10^{-9},1.243\times10^{-8}$ rad. They are independent of the positive $M_D$ and $r$ and cover all five pairs. Reversing both coefficients reverses these phases. This tests the original scale assignments without solving a new potential.

**Scale scan with a matched vacuum.** We now scan $v_0=(10^8,3\times10^8,10^9,3\times10^9,10^{10},3\times10^{10})$ and $M_D=(10^4,3\times10^4,10^5,3\times10^5,10^6)$ at the working cutoff and half-widths. At each $v_0$ solve the potential, so $r\simeq0.06547v_0$ and $\|e\|\simeq1.867v_0$. Set $y_D=M_D/r$ and rescale both $f_a$ by $(M_D/M_{D,\rm bench})(3\times10^9/v_0)$ to keep $\|B\|/M_D$ approximately fixed. Use the resulting physical masses in the color running and loops. The table uses the same five numerical labels with the first coordinate now denoting $v_0$.

| $v_0$ | $M_D$ | Median | 95th percentile | Pass fraction | Largest linear absolute sum |
|---:|---:|---:|---:|---:|---:|
| $10^9$ | $10^4$ | $1.34\times10^{-10}$ | $3.60\times10^{-10}$ | 0.38738 | $7.46\times10^{-10}$ |
| $3\times10^9$ | $10^4$ | $1.25\times10^{-9}$ | $3.39\times10^{-9}$ | 0.04326 | $6.61\times10^{-9}$ |
| $3\times10^9$ | $3\times10^4$ | $1.16\times10^{-9}$ | $3.10\times10^{-9}$ | 0.04838 | $5.55\times10^{-9}$ |
| $10^{10}$ | $3\times10^4$ | $1.41\times10^{-8}$ | $3.85\times10^{-8}$ | 0.00387 | $7.55\times10^{-8}$ |
| $10^{10}$ | $10^5$ | $1.29\times10^{-8}$ | $3.44\times10^{-8}$ | 0.00414 | $6.02\times10^{-8}$ |

The smallest linear maximum over all 30 grid points is $7.46\times10^{-10}$. The minimum over the nonlinear evaluations at these same corners agrees to the displayed precision. Thus each tested cell has an allowed violating choice. An [independent two-point check](CERTIFICATE.md) uses just $c^{11}_{12}=\pm5.6$ at the 20 larger-$v_0$ points or $\gamma_{22}=\pm1$ at the other ten. In each case the two answers differ by more than $2\times10^{-10}$. The conclusion is limited to this grid and the specified contributions. We withdraw the earlier generic stability window.

## 7. Colored thresholds, running and the cutoff

### 7.1 Counting check

Use $a_i=1/\alpha_i$, $a_3(M_Z)=1/0.1180$, $M_Z=91.1876$, and $d a_i/d\log\mu=b_i/(2\pi)$. As in the original estimate we start with six active SM flavors and match $a_6(M_G)=a_3(M_G)$. For $T(\mathbf3)=1/2$ each Dirac triplet contributes $-4T/3=-2/3$, equivalently two Weyl fields times $-2T/3$. This is the same convention in which $b_3=11-2n_f/3=7$ for six flavors. Equivalently, [the Particle Data Group, Eq. (9.3)](https://pdg.lbl.gov/2024/reviews/rpp2024-rev-qcd.pdf#page=2) gives $d\alpha_3^{-1}/d\log\mu^2=(33-2n_f)/(12\pi)$ at one loop. Multiplying by two converts to $d/d\log\mu$. For scale sensitivity, delaying the sixth SM flavor to $2M_Z$ would add $\log(2)/(3\pi)=0.07355$ to all tabulated inverse couplings. This optional change is excluded from the comparisons.

Just adding the two triplets at each of the three $M_i=M_Gs_i(Y)$ shifts the inverse coupling above those thresholds by
$$
 \Delta a_6=-\frac{4/3}{2\pi}\sum_i\log(M_G/M_i)
 = -2.35764-1.14148-0.07902=-3.57814 .
$$
Applied to the old 5.43980, this gives **1.86167**, as in the review. There is a second error in that baseline. The old code used $7-16/3$ above $M_D$ and $7-32/3$ above $M_E$, before the additional triplets. This corresponds to **eight** Dirac triplets per vector-like pair. In fact $6\to3+1+1+1$ under color. Each of ${\cal D},{\cal D}^c$ supplies four Weyl triplets or antitriplets. The five-dimensional reality constraint relates each Weyl zero mode to its conjugate. Together the two multiplets make four Dirac triplets. The same count applies to ${\cal E},{\cal E}^c$. Each pair shifts $b_3$ by $-8/3$.

At common thresholds $M_D=1.964\times10^4,\ M_E=1.964\times10^8$, undoing this double count adds
$$
 \frac{8/3}{2\pi}\left[\log(M_G/M_D)+\log(M_G/M_E)\right]=18.97201
$$
to $a_6$. Keeping the three new thresholds gives $a_6(M_c)=20.83367$. Resolving the two mixed heavy eigenvalues near $1.248\times10^5$ raises this to **21.22604**. The table shows the actual multiplicities. Nearby masses are grouped for display.

| Threshold | Added Dirac triplets | $b_3$ above threshold |
|---|---:|---:|
| $M_Z$ baseline | 6 | 7 |
| $1.9640\times10^4$ from ${\cal D}_{3,4}$ | 2 | $17/3$ |
| $1.24785\times10^5$ from $U,D$ | 2 | $13/3$ |
| $1.96398\times10^8$ from ${\cal E}$ | 4 | $5/3$ |
| $1.49604\times10^{11}$ | 2 | $1/3$ |
| $4.61193\times10^{13}$ | 2 | $-1$ |
| $6.89109\times10^{15}$ | 2 | $-7/3$ |

The cross-check above the last threshold is $6+4+4+6=20$ Dirac triplets. Their summed Weyl index equals the full $SU(6)$ fermion index $(3\cdot4+3\cdot4+4+4+4+4)/2=20$. Above $M_G$, the complex and real scalar index sums are $2+10\cdot4=42$ and $6$. Thus
$$
 b_6=22-\tfrac23(20)-\tfrac13(42)-\tfrac16(6)=-19/3.
$$
The code checks stepwise running against the sum of the threshold logs plus $b_6\log(M_c/M_G)/(2\pi)$. No additional triplets are counted above $M_G$.

### 7.2 Naive dimensional analysis

For length $L=2\pi/M_c$ or $\pi/M_c$ take $g_5^2=g_6^2(M_c)L$, $g_6^2=4\pi/a_6$, $M_{\rm grav}(L)=(M_{\rm Pl}^2/L)^{1/3}$, $M_{\rm Pl}=2.435\times10^{18}$. The respective gravity scales are $3.04775\times10^{17}$ and $3.83993\times10^{17}$. For comparison with the original calculation we use the collective color estimate of [Serone, Eq. (3.1)](https://arxiv.org/pdf/1205.6207#page=6), with $C_2(SU(6))=6$,
$$
 \epsilon_6(E)=\frac{6g_5^2 E}{24\pi^3},\qquad
 E_1=\frac{24\pi^3}{6g_6^2(M_c)L}.
$$
This is naive dimensional analysis (NDA). The two factors in the table are evaluated at their respective gravity scales. $E_1$ is the extrapolated unit-factor crossing with the four-dimensional coupling held fixed.

| Calculation | $a_6(M_G)$ | $a_6(M_c)$ | $\epsilon_6$, $2\pi R$ | $\epsilon_6$, $\pi R$ | $E_1(2\pi R)$ | $E_1(\pi R)$ |
|---|---:|---:|---:|---:|---:|---:|
| Old counting, no split thresholds | 6.5472 | 5.4398 | 1.189 | 0.749 | $2.563\times10^{17}$ | $5.127\times10^{17}$ |
| Old counting plus split thresholds | 2.9690 | 1.8617 | 3.474 | 2.189 | $8.773\times10^{16}$ | $1.755\times10^{17}$ |
| Four per pair, common $D,E$ thresholds | 21.9411 | 20.8337 | 0.310 | 0.196 | $9.818\times10^{17}$ | $1.964\times10^{18}$ |
| Four per pair, physical thresholds | 22.3334 | 21.2260 | 0.305 | 0.192 | $1.000\times10^{18}$ | $2.001\times10^{18}$ |

Both last rows include all six split triplets. The two smaller crossings in the review use the original multiplicity. We retain the lower review value as an **imposed working cutoff** for Sections 4–6, $\Lambda/M_c=2.924$. At this energy the physical circle estimate is $0.0877$. The extrapolated crossings above $M_{\rm grav}$ do not extend the validity of the gravitational EFT. Even for a pure gauge tower the NDA prefactor can differ substantially from the propagator correction, as illustrated by [Serone, Eq. (3.8)](https://arxiv.org/pdf/1205.6207#page=7). The color calculation omits two-loop running, nondegenerate high-scale matching, brane kinetic terms and a calculation of tower thresholds. We make no all-coupling perturbativity claim. In particular a full electroweak and Abelian calculation would have to match the surviving $X'$, its mixing and the colorless thresholds as well.

## 8. Relation to the open problem

The orbifold specifies how a gauge transformation and a spacetime rotation can supply the CP action on chiral quarks. The center quotient restricts the sum of bare angles on the stated spin bundles. The charge assignments explain the absence of some low-dimension terms that would fill the triangular zero. These steps address UV inputs often imposed separately in Nelson–Barr effective theories, including [chiral models](https://arxiv.org/abs/2212.03882). They leave the existence of the disconnected gauge symmetry and its nonperturbative consistency as hypotheses.

The [super-soft CP analysis](https://arxiv.org/abs/2106.09108) and the [gauged-CP argument](https://arxiv.org/abs/2510.18951) motivate distinct parts of the problem, radiative regeneration and the CP symmetry of the ultraviolet theory. The other mechanisms in the platform record include [chiral protection in a relaxion sector](https://arxiv.org/abs/2610.30773) and [control of condensate and supersymmetry-breaking phases](https://arxiv.org/abs/2610.08002). Neither of those sectors is used here. Our numerical test concerns the specified orbifold field content.

The leading fit illustrates spontaneous CP breaking, weak mixing and a vanishing tree-level phase conditional on the sign choice. The inverse Yukawa of the lighter extra triplets increases sensitivity to ultraviolet operators. The portal tuning in Section 5.1, the electroweak hierarchy, small $f_a,y_D$, flavor splittings and the other real spurions remain unexplained. In particular there is no control here of generic changes of the matched scalar potential, of the full radiative matching to low-energy QCD or of the sign branch. A microscopic theory establishing the required symmetry and its global consistency, radius stabilization and a robust low-energy bound remain open. No conclusion about other realizations follows from this finite test.
