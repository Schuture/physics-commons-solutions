# When do global power constraints alone give near-tight photonic bounds?

**PC-003605 · Partial result**

The inverse-square loss law is a result for a decoupled spectral model. Its extension to real-space near fields and persistence of a large gap at large size remain conjectural for 2D TE and 3D dipoles.

## 1. Criterion and scope

A useful first question is whether a polarization can correct a global **reactive** power imbalance by adding current that barely radiates. Such a current still dissipates power. Theorem 1 gives a test of both the sign of the correction and its cost. Under the kernel, orthogonality and real-power-slack conditions of Theorem 1(b), the two global balances give the same bound as real power alone; without slack, Theorem 1(b)'s guarantee for approaching the real-power envelope uses the vanishing of its reactive-residual ratio, not merely low loss. A separate comparison with a local bound or a realizable structure is needed to decide tightness.

The distinction matters already in one dimension. For plane-wave absorption by a slab with $\chi=4+10^{-4}i$, the global relaxation allows unit absorptance near $L=0.752\lambda$, where a pixel dual gives only about $0.000609$ on the same grid. At the **same loss**, an explicit layered structure fits in $8\lambda$ and absorbs $0.9754$. Vacuum padding preserves its performance at larger allowed lengths. Low loss at fixed size and increasing size at fixed loss answer different questions.

### How to use the test

1. **Geometry and objective.** Form $W=\operatorname{Asym}G_0$ and $H=aI-\operatorname{Sym}G_0$, with $a+ib=1/\chi^*$ and $b=1/\zeta>0$. On a weakly radiating subspace $\mathcal K$ compatible with the objective, compute $\mu_+=\lambda_{\max}(H|_{\mathcal K})$ and $\mu_-=-\lambda_{\min}(H|_{\mathcal K})$ (compressions). Both positive restricts the global reactive multiplier ratio $\alpha/\beta$ via Theorem 1(a). The exact witness construction in Theorem 1(b), however, uses the kernel subspace $\mathcal V=\ker W\cap\ker O\cap\operatorname{span}\{s,o,p_0\}^{\perp}$ (inside $\ker W$ and $\ker O$, not merely weakly radiating): check the kernel, orthogonality, real-power slack and, in the zero-slack case, the ratio $|\Delta|/(\nu P_0/b-\sigma H_0)$ before inferring equality or asymptotic agreement with $B_{\rm rp}$. A numerical zero crossing $L_{\rm dark}$ is a diagnostic for the specified geometry, basis and cutoff.
2. **Loss and achievable absorption.** Compare the global value to a local upper bound and to a design. At fixed size, a strict positivity test below the crossing gives a finite low-loss ratio, with a size-dependent constant. Above the crossing, global cancellation can coexist with small local absorption. At fixed loss, substantial optical depth or a resonant cavity may help a design approach the global value. The 1D design itself supplies a bound on the ratio. Optical depth or a quality factor alone does not guarantee coupling or matching.
3. **Dipoles.** For dielectric vector problems, test whether a strongly driven, high-spatial-frequency sector has positive reactive form while another, weakly driven sector has negative form. The inverse-square loss law in Theorem 3 requires **decoupled spectral sectors** and separate balances. Extending it or a persistent large gap to nonperiodic real-space 2D TE or 3D dipoles at large $L$ is conjectural. Check whether the objective includes vacuum power. For the total Purcell factor at fixed finite size, the vacuum contribution limits ratio growth to at most inverse first power in loss.
4. **Multiple angular orders.** In the disk use the Ohmic cost of the entire target (Theorem 4). $N_{\rm rad}=\lfloor k_0R\rfloor$ is a geometric reference order. Excess target order flags weak radiation, but does not predict a lower bound on the local error. Compare the two error relaxations explicitly.

### Summary of what the tests establish

Here $B_g$ is the global upper bound for a maximization. $B_{\rm pix},B_{\rm sh}$ and $B_{\rm blk}$ use pixels, shells and blocks respectively. $E_g,E_{\rm sh}$ are **lower** bounds on a minimized squared error. Numerical ratios below compare the indicated computed bounds.

| Objective and regime | Conclusion and evidence | Scope |
|---|---|---|
| Dielectric absorption below $L_{\rm dark}$ with strict positivity | $B_g/B_{\rm loc}$ stays finite at **fixed $L$ as $\chi''\downarrow0$**. At $0.96L_{\rm dark}$ the checked slab ratios are 27.59, 26.74 and 161.44. The $0.6\lambda$ TM square gives 17.59. | Fixed discretization, Theorem 1(c), §§4.1, 4.5. The constant need not be small. |
| Low-loss absorption with cancellation | At $1.04L_{\rm dark}$ the three global slab witnesses divided by the new pixel duals give 768.76, 1,642.73 and 3,986.35. The TM disk gives $B_g/B_{\rm sh}\simeq304$ at $R=0.5\lambda$. | Finite examples at $\chi''=10^{-4}$, §§4.1–4.2. |
| Broadside TM strip, $t=0.08\lambda$, $\chi=4+10^{-4}i$ | At the three short lengths through $1.5\lambda$, $B_g/B_{\rm blk}=1.00$–$1.71$ (rounded). At $6\lambda$, $B_g\simeq0.540$. $\mu_-$ becomes positive by $7$–$9\lambda$ in the sampled extensions. | Grid and cutoff dependent. No long-strip local ratio inferred (§4.5). |
| 1D absorption, fixed loss, increasing allowed length | $1\le B_g/P\le 1/P_{\rm design}$ for any positive design that fits. For $\chi=4+10^{-4}i$, $B_g/P<1.026$ for $L\ge8\lambda$ using the Bragg design. | One-sided illumination, vacuum padding, Theorem 2 and §4.1. |
| Propagating channels, disks and spheres | Angle-integrated absorption benchmarks approach geometric scaling in the ray-optics regime. Compare with uniform cylinders and spheres. | Prior per-channel result and numerical baselines, §§2, 4.2, 4.4. |
| Scalar TM dipole, $d=0.2\lambda$, $\chi=4+10^{-4}i$ | $B_g/B_{\rm sh}=4.86$ at $R=0.5\lambda$ and $1.08,1.27$ at $R=2,3\lambda$. | Sampled radii and radial partitions (§4.2). |
| Dielectric dipole, decoupled spectral model | $B_g/B_{\rm sep}=\Theta((\chi'')^{-2})$ for a fixed evanescent block and auxiliary mode under Theorem 3. | Model of a large region, tested for one 2D TE spatial frequency (§4.3A). |
| Real-space 2D TE and 3D dipoles | Inverse-square scaling of the near-field contribution and large-$L$ persistence are **conjectures**. At fixed size the total Purcell ratio is at most $O(1/\chi'')$. Over two decades of loss the $6\times6$ TE ratios rise from 20.37 to 1,679.29 in the posted search and from 26.71 to 1,741.27 with matching primal and dual values. | Theorem 3 and finite TE grids (§4.3B). No 3D near-field local calculation. |
| TM splitter, $M_t>N_{\rm rad}$ | At $R=0.25\lambda$, $\chi=11+10^{-3}i$, $E_{\rm sh}/E_g\simeq1.10$ for $M_t=3$ and $\simeq482$ for **$M_t=4$** on the original grid. | Individual squared-error bounds, no general error floor or divergence (§4.2). |

## 2. Formulation and relation to the open problem

### 2.1 What is being compared

Use $e^{-i\omega t}$, $k_0=2\pi/\lambda$ and a binary vacuum/material design with one passive isotropic susceptibility $\chi=\chi'+i\chi''$, $\chi''>0$. Let $p$ be polarization and $s$ the incident field in a volume-weighted basis. The outgoing vacuum Green operator $G_0$ includes the $k_0^2$ source factor. Write
$$
a=\frac{\chi'}{|\chi|^2},\qquad b=\frac{\chi''}{|\chi|^2},\qquad
U=(a+ib)I-G_0^\dagger=H+iA,\quad A=bI+W,\quad W\succeq0.
$$
$\operatorname{Sym}G=(G+G^\dagger)/2$ and $\operatorname{Asym}G=(G-G^\dagger)/(2i)$. For each spatial projector $P_j$, the material equation $(\chi^{-1}I-G_0)p=s$ on the support of $p$ implies
$$
C_j=s^\dagger P_jp-p^\dagger U P_jp=0.
$$
Its imaginary and real parts impose real and reactive power balance, respectively. With $P_j=I$ these are the two global equations.

For $f=c_0+\operatorname{Re}(o^\dagger p)-p^\dagger O p$, $O=O^\dagger$, lift $pp^\dagger$ to $X\succeq pp^\dagger$ and replace each quadratic term $p^\dagger Fp$ by $\operatorname{tr}(FX)$. The resulting convex maxima satisfy
$$
P\le B_{\rm loc}\le B_{\rm partition}\le B_g\le B_{\rm rp}.
$$
$P$ is the best material design in the same model, $B_{\rm loc}$ uses every subregion, and $B_{\rm rp}$ drops global reactive balance. We allow real-power slack $\operatorname{Im}(s^\dagger p)\ge\operatorname{tr}(AX)$ when using an upper envelope for $B_{\rm rp}$, as specified in Theorem 1. A global witness attaining that envelope also attains the real-power equality bound. In a pixel model, constraints on individual pixels imply the balances on all unions of pixels. A shell or block is usually coarser.

For $D=\sum_j\psi_jP_j$, adding $\sum_j\operatorname{Re}(\psi_jC_j)$ gives
$$
Z=O+\operatorname{Sym}(UD),\qquad z=o+D^\dagger s,\qquad
\mathcal D=c_0+\tfrac14 z^\dagger Z^{-1}z\quad (Z\succ0).
$$
Completing the square gives the maximizing current $Z^{-1}z/2$ and the upper bound $\mathcal D$. At a singular boundary one needs $Z\succeq0$ **and** $z\in\operatorname{range}Z$, with a pseudoinverse. A feasible dual value bounds the relaxation but may exceed its optimum. A large ratio of two numerical dual values alone is not an optimality certificate. A global feasible current divided by a local dual value gives a lower estimate of the maximization gap. A known design gives an upper estimate of $B_g/P$.

### 2.2 Earlier results and scope of this contribution

[Chao et al.](https://arxiv.org/abs/2504.10469) compare inverse designs to limits for Purcell enhancement. [Miller and Monticone](https://arxiv.org/abs/2605.24738) discuss the distinction between global and hierarchical bounds. Examples where local constraints matter include [near-field Purcell enhancement](https://arxiv.org/abs/2008.08168) and [multi-channel transformations](https://arxiv.org/abs/2008.13325). The [angle-integrated absorption bound](https://arxiv.org/abs/1907.04418) and [synthesis with optimized excitation and material freedom](https://doi.org/10.1088/1367-2630/ad73fb) address different questions from tightness for a fixed source and binary material.

Here the added test concerns the cost of satisfying a *single global* reactive equation. The examples compare what this permits with separate balances or an explicit design. They leave open a classification across sources, objectives, losses and growing geometries.

## 3. Analytical results

### Lemma 0. What a global equation averages

Let $E=s+G_0p$. For a nonzero current put $q_j=E_j^\dagger p_j/\|p_j\|^2$ wherever $p_j\ne0$, grouping vector components within a cell. Global balance is equivalent to
$$
\sum_{j:p_j\ne0} q_j\|p_j\|^2=(a+ib)\|p\|^2.
$$
Indeed, the left side is $E^\dagger p$. The average permits cancellations between different cells. In a scalar model $q_j$ is the conjugate inverse of the locally inferred susceptibility. A vector projection need not define a scalar material.

### Theorem 1. Reactive cancellation and a test below the crossing

**(a) Multiplier restriction.** Take a subspace $\mathcal K$ on which $W$ has compression at most $\epsilon b I$ and the compression of $O$ vanishes. Let the extreme eigenvalues of the compression of $H$ be $-\mu_-$ and $\mu_+$, with both $\mu_\pm>0$. For a feasible global multiplier $\psi=\alpha-i\beta$ with $\beta>0$,
$$
-\frac{(1+\epsilon)b}{\mu_+}\le\frac{\alpha}{\beta}
\le\frac{(1+\epsilon)b}{\mu_-}.
$$
Test $Z=O+\alpha H+\beta A\succeq0$ on the two extremal unit vectors. If $|v^\dagger Ov|\le\delta$ on the tested vectors, add $\delta/\beta$ to each numerator before applying the signs. A small allowed reactive multiplier does not by itself quantify the optimal value.

**(b) Exact witnesses with nonradiating modes.** Let $O\succeq0$ and let $p_0$ attain the real-power **inequality** envelope
$$
B_{\rm rp}=\max f(p)\quad\text{subject to}\quad
\operatorname{Im}(s^\dagger p)\ge p^\dagger A p .
$$
Dropping any lift slack $X-pp^\dagger\succeq0$ only helps the objective and this inequality. Define
$$
P_0=\operatorname{Im}(s^\dagger p_0),\quad
S=(P_0-p_0^\dagger A p_0)/b,\quad
H_0=p_0^\dagger H p_0,\quad
\Delta=\operatorname{Re}(s^\dagger p_0)-H_0 .
$$
Use the reduced space
$$
\mathcal V=\ker W\cap\ker O\cap
\operatorname{span}\{s,o,p_0\}^{\perp}.
$$
Suppose its compression of $H$ has orthonormal eigenvectors $v_+,v_-$ of eigenvalues $\nu_+,-\nu_-$ with $\nu_\pm>0$. These extrema can differ from those on $\mathcal K$.

*With slack*, if $-\nu_- S\le\Delta\le\nu_+ S$, set $p_w=p_0+t_+v_++t_-v_-$ with
$$
|t_+|^2=\frac{\Delta+\nu_- S}{\nu_++\nu_-},
\qquad |t_-|^2=\frac{\nu_+ S-\Delta}{\nu_++\nu_-}.
$$
Choose each phase so that $\operatorname{Re}(t_\pm^*v_\pm^\dagger Hp_0)=0$. The mixed $H$ term between modes vanishes by compression, and $Av_\pm=bv_\pm$. Thus the added real-power cost is $bS$ and the added reactive form is $\Delta$. The objective is unchanged. Both equations hold, giving $B_g=B_{\rm rp}$ by the witness and the upper envelope. A real-power **equality** optimizer has no positive slack to spend.

*Without slack ($S=0$, so $p_0^\dagger A p_0=P_0$)*, if $\Delta=0$ take $p_0$. Otherwise choose a unit eigenvector $v$ of eigenvalue $\sigma\nu$, $\nu>0$, $\sigma=\operatorname{sgn}\Delta$, in the reduced space $\mathcal V$. When $P_0>0$ and $\nu P_0/b-\sigma H_0>|\Delta|$, put
$$
1-\eta=\frac{|\Delta|}{\nu P_0/b-\sigma H_0},
\qquad |t|^2=\frac{\eta(1-\eta)P_0}{b}.
$$
With the same phase choice $p_w=\eta p_0+tv$ obeys both equations by substitution. Concavity gives $B_g\ge\eta B_{\rm rp}+(1-\eta)c_0$. This approaches the envelope relative to $B_{\rm rp}-c_0$ if the displayed fraction tends to zero. Vanishing loss ($b\downarrow 0$) alone does not ensure that condition, because $|\Delta|$ and $\nu P_0/b-\sigma H_0$ can scale at the same rate. For example, with $W=0$, $H=\operatorname{diag}(1,-1,1)$, $s=e_1$, $o=ie_1$, $O=0$ and $c_0=0$, the real-power maximizer is $p_0=(i/b)e_1$ ($S=0$, $B_{\rm rp}=1/b$, $P_0=1/b$, $H_0=1/b^2$, $\Delta=-1/b^2$), and $H$ has eigenvalues $\pm 1$ on $\mathcal V=\operatorname{span}\{e_2,e_3\}=\ker W\cap\ker O\cap\operatorname{span}\{s,o,p_0\}^{\perp}$. Here $|\Delta|/(\nu P_0/b-\sigma H_0)=1/2$ for every $b>0$, and solving the two-balance relaxation directly (primal and dual, checked in `verify_revision.py`) gives $B_g=(1+\sqrt{1+b^2})/(4b)$ for $0<b\le\sqrt{3}$ (and $b/(1+b^2)$ for $b>\sqrt{3}$), so $B_g/B_{\rm rp}=(1+\sqrt{1+b^2})/4\to 1/2$ as $b\downarrow 0$. Likewise, in the decoupled spectral model of §4.3A ($W=0$, zero slack), $B_g/B_{\rm rp}\to 0.2228$ as $\chi''\downarrow 0$. By contrast, taking $W=\operatorname{diag}(1,0,0)$ with the same $H,s,o,O,c_0$ makes $p_0=(i/(1+b))e_1$ radiation-limited ($P_0=\Theta(1)$, $H_0,|\Delta|=O(1)$), giving $|\Delta|/(\nu P_0/b-\sigma H_0)=b/(1+2b)\to 0$ and exact $B_g/B_{\rm rp}=(1+b)(1+\sqrt{1+b^2})/(2(1+2b))$ for $0<b\le 1$ (up to the positive root $b_*\approx 1.170$ of $b^3+2b^2-2b-2=0$), which tends to $1$ as $b\downarrow 0$. Both exact constructions use the kernel subspace $\mathcal V\subset\ker W\cap\ker O$, not merely a weakly radiating space; replacing $\ker W\cap\ker O$ by a weakly radiating or approximate subspace requires controlling radiation and objective cross terms or directly checking the witness.

**(c) Fixed-size low-loss result for absorption.** Use $f=C b\|p\|^2$, $C>0$, or equivalently $C(\operatorname{Im}(s^\dagger p)-p^\dagger Wp)$ on the balances. In a fixed finite model with $s\ne0$ and fixed $\chi'>0$, suppose
$$
H_*+uW\succeq\gamma I,\qquad
H_*=(1/\chi')I-\operatorname{Sym}G_0,\quad u\ge0,\quad \gamma>0 .
$$
This holds if $H_*$ is strictly positive on $\ker W$. To see sufficiency, if no large $u$ worked, a sequence of unit vectors with nonpositive quadratic form as $u\to\infty$ would have a convergent subsequence with limit in $\ker W$ and nonpositive $H_*$ form. This contradicts strict positivity. In particular, testing a subspace containing the kernel with a strict negative $\mu_-$ margin in the lossless limit suffices.

For small enough loss $H+uA\succeq(\gamma/2)I$. Combining the two global equations in the lifted relaxation gives
$$
(\gamma/2)\operatorname{tr}X
\le \operatorname{Re}(s^\dagger p)+u\operatorname{Im}(s^\dagger p)
\le \sqrt{1+u^2}\,\|s\|\sqrt{\operatorname{tr}X}.
$$
Consequently $B_g=O(b)$. The uniform fill $p_u=(\chi^{-1}I-G_0)^{-1}s$ exists for $b>0$ and obeys $\|p_u\|\ge\|s\|/\|\chi^{-1}I-G_0\|$, bounded below by a positive constant. Hence $C b\|p_u\|^2\le P\le B_{\rm loc}\le B_g$ and **the ratios stay finite as $\chi''\downarrow0$ at fixed size and discretization**. The constant can be large or deteriorate under refinement or increasing $L$. A filtered crossing need not coincide with the rise in a finite-loss global value.

### Theorem 2. Propagating power and a fixed-loss comparison in 1D

For a normally incident unit wave and the slab normalization in `build_1d_G0`, let $s$ be the cell-averaged forward wave and $S_r=[s,\bar s]$. Then $W=(k_0/4)S_r S_r^\dagger$ and
$$
A_{\rm abs}=k_0\left(\operatorname{Im}x-\tfrac{k_0}{4}(|x|^2+|y|^2)\right)
\le 1,\qquad (x,y)^T=S_r^\dagger p .
$$
This follows by completing the square, with equality at $(2i/k_0,0)$. Lift slack can only reduce the expression. Nonnegative absorption also implies $k_0\operatorname{Im}x\le4$ for extinction. The same two outgoing waves give these limits for a continuous slab. When the columns are independent the minimum-norm saturating radiative current is
$$
p_0=S_r(S_r^\dagger S_r)^{-1}(2i/k_0,0)^T .
$$
In §4.1 the remaining real-power slack and reactive imbalance satisfy Theorem 1(b) for **this** current, including when the waves are nonorthogonal.

For a fixed passive material, an allowed slab of length $L$ can contain any shorter stack plus vacuum. Thus any positive absorptance $A_*$ achieved at length $L_*$ gives $B_g/P\le 1/A_*$ for every $L\ge L_*$ at fixed wavelength in this geometry. A large radiative quality factor can help resonant matching to a weakly absorbing material, but the quantitative comparison here uses a scattering-matrix evaluation of the stack. It does not assume a particular catch-up length or a matching layer for arbitrary geometries.

For disks and spheres, the per-channel angle-integrated benchmarks in §4 use the function $F(z)=z-z^2$ for $0\le z<1/2$ and $F(z)=1/4$ for $z\ge1/2$, $z=\zeta\rho$. This is the passivity construction of [Molesky et al.](https://arxiv.org/abs/1907.04418), with $\rho$ a radiation eigenvalue. A sum of such contributions differs in general from the optimization with one aggregate real-power constraint for a prescribed plane wave. We keep those benchmarks separate from the fixed-source two-balance calculations.

### Theorem 3. Dielectric dipoles in a decoupled spectral model only

**Model result.** A high-$k_\parallel$ evanescent field in vector electromagnetism motivates a positive reactive form for a dielectric. In the electrostatic approximation the longitudinal Green symbol is $-\hat k\hat k^T$, so the restricted form $aI-\operatorname{Sym}G_0^{\rm qs}$ is positive for $a>0$. To model cancellation, consider exactly two uncoupled sectors
$$
U=\begin{pmatrix}H_e+ibI&0\\0&-g+ib\end{pmatrix},\qquad
s_{\rm full}=(s_e,0),\qquad p=(x,y),\qquad
f=\operatorname{Im}(s_e^\dagger x).
$$
Assume $s_e\ne0$ is fixed, $0<h_0 I\preceq H_e\preceq h_1 I$, and $g$ is bounded above and away from zero as loss vanishes. There is no radiation term in either block. $B_{\rm sep}$ enforces a complex balance on each **spectral sector**. It is the quantity called `B_loc_hs` in the original two-block calculation. This model idealizes a large region with an auxiliary bulk mode. It has no size variable once the blocks are specified.

Then at fixed $\chi'>0$,
$$
B_g=\Theta(b^{-1}),\qquad B_{\rm sep}=\Theta(b),\qquad
B_g/B_{\rm sep}=\Theta((\chi'')^{-2}).
$$

**Derivation.** Global real power and Cauchy–Schwarz give $f=b\operatorname{tr}X\le\|s_e\|\sqrt{\operatorname{tr}X}$, hence $B_g\le\|s_e\|^2/b$. Take
$$
x=i t s_e,\qquad |y|^2=t^2 s_e^\dagger H_e s_e/g,\qquad
t=\frac{\|s_e\|^2}{b(\|s_e\|^2+s_e^\dagger H_e s_e/g)} .
$$
These currents satisfy both global equations with $f=t\|s_e\|^2$. With separate balances the unforced sector instead has $b X_{yy}=0$, and
$$
h_0\operatorname{tr}X_{ee}\le\operatorname{Re}(s_e^\dagger x)
\le\|s_e\|\sqrt{\operatorname{tr}X_{ee}} .
$$
Thus $f=b\operatorname{tr}X_{ee}\le b\|s_e\|^2/h_0^2$. The current $x=(H_e-ibI)^{-1}s_e$, $y=0$, gives at least $b\|s_e\|^2/(h_1^2+b^2)$. This proves the stated scaling under the block assumptions, including in the lifted relaxation. If one considers a family of such models indexed by size, the ratio estimates persist as long as the bounds on $H_e$ and $g$ stay uniform and the sectors stay decoupled. The common source norm squared cancels in the ratio.

**Real-space conjecture and missing step.** A nonperiodic spatial partition does not generally separate tangential wavenumbers. Guided or propagating fields can enter the region near the dipole. The spatial projectors mix the sectors, and the separate equations and estimate on $X_{ee}$ no longer follow. For real-space 2D TE and 3D dielectric dipoles, an inverse-square law for the near-field contribution and persistence of a large gap as $L/\lambda$ grows are conjectural. We obtain neither an exponent nor a lower bound proportional to $(k_0 d)^{-D}$ for the real-space ratio.

**Why the normalization matters.** For the *total* Purcell objective $1+\operatorname{Re}(o^\dagger p)$ of §4.3B, fix a bounded region, dipole distance $d>0$ and loss-independent $s,o$ of finite norm. The vacuum choice $p=X=0$ gives $B_{\rm loc}\ge1$. Global real power implies
$$
b\|p\|^2\le b\operatorname{tr}X\le\operatorname{Im}(s^\dagger p)\le\|s\|\,\|p\|.
$$
Thus $B_g/B_{\rm loc}\le 1+\|o\|\|s\|/b$. This rules out an inverse-square asymptote for this **fixed-size total** as $\chi''\downarrow0$ at fixed $\chi'>0$. It supplies no matching lower rate. The norm product need not be uniform as $L$ grows, and the separated spectral objective has no vacuum term.

### Theorem 4. Disk splitter, real-power obstruction and scope of angular order

Use $M_t\ge1$, $K_t=2M_t+1$, input $m=0$ and target column $t_m=1/\sqrt{K_t}$ for $|m|\le M_t$, zero otherwise. Write $e_m=\delta_{m0}$. The error is $\|S-t\|_2^2$ with $\|t\|_2=1$. In the scalar 2D TM radial quadrature $u_m=\sqrt{r\Delta r}\,J_m(k_0 r)$ is a real vector, $W_m=(\pi k_0^2/2)u_m u_m^T$, $\rho_m=(\pi k_0^2/2)\|u_m\|^2$, $s_m=e_m u_m$ and
$$
S_m=e_m+i\pi k_0^2 u_m^T p_m .
$$
Both signs of $m$ are included. For this minimization the order is
$$
E_{\rm rp}\le E_g\le E_{\rm sh}\le E_{\rm loc}\le E_{\rm design}
$$
for nested constraints in the same representation. These are lower bounds on squared error, so the ratio of interest is $E_{\rm sh}/E_g$.

1. **Ohmic inequality.** Real-power balance gives $1-\sum_m |S_m|^2=2\pi k_0^2 b\sum_m\|p_m\|^2$. Cauchy–Schwarz gives $\|p_m\|^2\ge |S_m-e_m|^2/(2\pi k_0^2\rho_m)$. Hence
   $$
   L_{\rm ohm}(S)=\sum_m\frac{|S_m-e_m|^2}{\zeta\rho_m}
   \le 1-\sum_m |S_m|^2 .
   $$
   For a lift, replacing quadratic moments by squared means only weakens this inequality. The lifted error likewise dominates the squared error of the means.

2. **Nontrivial unit-norm targets.** At $S=t$, the right side vanishes and the left side is positive at finite $\zeta$ because $t\ne e$. This excludes zero error, including in the lifted relaxation. It gives no loss-independent floor.

3. **Quantitative real-power test.** With $c=1-1/\sqrt{K_t}$ and $S=e+(1-\delta)(t-e)$, $0\le\delta\le1$, the inequality reads $(1-\delta)^2 L_{\rm ohm}(t)\le2\delta(1-\delta)c$. The smallest allowed $\delta$ is $L_{\rm ohm}(t)/(2c+L_{\rm ohm}(t))$, giving squared error $2c\delta^2$. More generally the projection onto this ellipsoid uses $q_m=1/(\zeta\rho_m)$ and
   $$
   S_m(\ell)=\frac{t_m+\ell q_m e_m}{1+\ell(1+q_m)},\qquad
   \sum_m |S_m(\ell)|^2+L_{\rm ohm}(S(\ell))=1,\quad\ell>0.
   $$
   This is the stationarity equation with one nonnegative multiplier. At the boundary, choosing $p_m$ parallel to $u_m$ attains equality in Cauchy–Schwarz and real power. Thus the projection gives $E_{\rm rp}$ for these blocks. Meeting a tolerance this way tests **real power alone**. Full global feasibility also requires reactive balance.

4. **Geometric indicator and its limit.** In a disk define $N_{\rm rad}=\max\{m\in\mathbb Z_{\ge0}:m\le k_0R\}=\lfloor k_0R\rfloor$, the highest nonnegative order whose geometric radial turning point $m/k_0$ lies within the radius. The corresponding count with both signs is $2N_{\rm rad}+1$. This convention refers to orders about the disk center. It is not the rank of $W$. Higher orders still have nonzero $\rho_m$ and their costs depend on loss and target weights. On a shell $j$ the constraint is
   $$
   \sum_m\left(s_m^\dagger P_j p_m-p_m^\dagger U_m P_jp_m\right)=0 .
   $$
   Only the **sum** must vanish. The shell relaxation permits cancellation across angular orders. The real-power inequality alone provides no loss-independent local error floor or divergence test based on $N_{\rm rad}<M_t$. Section 4.2 shows how differently three targets exceeding the reference order behave. Small shell errors leave open what finer angular constraints would do.

## 4. Numerical tests

Lengths below are in wavelengths. The matrices, quadratures and partitions are finite. Unless a matching feasible current is given, entries are numerical dual estimates. A positive computed minimum eigenvalue is a feasibility check in floating point. Small margins, solver initialization and discretization introduce separate uncertainties.

### 4.1 Slab absorption on both sides of the crossing

For $\chi=\chi'+10^{-4}i$ the reported reference $L_d=L_{\rm dark}$ uses 64 cells. The new check also finds the crossing on 24 cells by nulling the two radiation vectors directly. The **bounds** in both columns use 24 cells at $0.96$ and $1.04$ times the original **64-cell** reference. This convention preserves the posted comparison.

| $\chi'$ | $L_d$ (64) | Crossing (24) | $B_g$, below | $B_{\rm pix}$, below | Ratio below | $B_g$, above | $B_{\rm pix}$, above | Ratio above |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 1.25485 | 1.27418 | 0.028569 | 0.00103624 | 27.57 | 1 | 0.00130623 | 765.6 |
| 4 | 0.72260 | 0.72757 | 0.012822 | 0.00048048 | 26.69 | 1 | 0.00060979 | 1,639.9 |
| 9 | 0.38797 | 0.39018 | 0.034531 | 0.00021844 | 158.08 | 1 | 0.00025146 | 3,976.8 |

This table retains the **posted** pixel values, the better of the Newton and feasible shifted CLARABEL duals in `data/suite1_1d.json`, `dark_thresholds`. In particular, the below-threshold $\chi'=9$ pixel matrix has a very small numerical eigenvalue margin (about $7\times10^{-21}$). The ratios describe the tabulated estimates to aid comparison, without claiming this many digits of solver or continuum accuracy.

**Recomputed values.** The revised ratios below use a global current divided by a pixel dual. For each relaxation, a primal and a dual value agree to the precision needed to show these ratios. The checks use the same material, lengths and cell count as the preceding table.

| $\chi'$ | Pixel dual below | Ratio below | Pixel dual above | Ratio above |
|---:|---:|---:|---:|---:|
| 2 | 0.00103547 | 27.59 | 0.00130080 | 768.76 |
| 4 | 0.00047950 | 26.74 | 0.00060874 | 1,642.73 |
| 9 | 0.00021390 | 161.44 | 0.00025086 | 3,986.35 |

**Pixel check.** We first re-solved the six dual problems (`data/review_slab_duals.json`). CLARABEL reported possible inaccuracy, so we used its multipliers as starting values. To check optimality numerically we also solved for a lifted primal. Divide the objective by $C b$, so that it is $\operatorname{tr}X$. With the notation of §2.1 and $O=-I$, $o=0$, the augmented matrices are
$$
K(\theta,\psi)=\begin{pmatrix}\theta&-z^\dagger/2\\-z/2&Z\end{pmatrix},
\qquad
M=\begin{pmatrix}1&p^\dagger\\p&X\end{pmatrix}.
$$
For feasible $K,M\succeq0$, $\operatorname{tr}(KM)=\theta-\operatorname{tr}X$ because the pixel balances cancel the multiplier terms. `absorption_lifts.py` selects the two smallest eigenvectors of the initial $K$ (three for the TM square in §4.5). It uses a Schur complement to refine the kernel of $K$, solving $KM=0$ together with the balances and $M_{00}=1$. These dimension choices are numerical aids. The check only requires primal and dual feasibility and agreement of the values.

`data/review_absorption_lifts.json` gives $p$, a factor $Y$ with $X=pp^\dagger+YY^\dagger$, and the final normalized multipliers. We move $Z$ into the interior by adding $10^{-6}A$ and evaluate the resulting dual by §2.1. Independent replay across the six slabs and the square gives minimum eigenvalue above $5\times10^{-10}$ for normalized $Z$, maximum absolute pixel residual below $2\times10^{-13}$ and relative primal–dual difference below $2\times10^{-8}$. The lift solves the pixel relaxation to numerical accuracy. Whether a binary design can attain the bound is a separate question.

* **Below.** For the three fixed lengths, $u=4,4,16$ in Theorem 1(c) gives minimum eigenvalues $0.00393,0.00415,0.00104$. The global loss sweep uses the absorption objective divided by $C b$, restoring this factor after optimization. The independent replay checks both a rescaled current and a dual at each loss. For $\chi'=4$ the global value decreases from $0.012822$ at $\chi''=10^{-4}$ to $0.00012913$ at $10^{-6}$. The ratio to the **uniform design** changes from 51.70 to 52.06. Finiteness permits sizable factors.
* **Above.** Using Theorems 1(b) and 2 on the actual 24-cell grids gives $\nu_-=\mu_-=0.01422,0.01311,0.00349$ and nonnegative squared amplitudes for both modes. The three unit-absorptance witnesses have $|C_I|<3\times10^{-11}$, where $C_I$ denotes the complex balance with the identity projector. `data/review_threshold.json` stores the currents, margins, reference crossings and loss sweeps. They are witnesses for the global relaxation, not material designs.

**Increasing size at fixed loss.** For $\chi=4+10^{-4}i$, the separate design calculation in `data/suite_polish.json`, `1d_catchup_bragg_exact`, uses front and back stacks of quarter-wave material and air, separated by a tuned defect. The last column uses only the one-sided limit 1.

| Allowed $L$ | Front, back pair counts | Absorptance $A_*$ | $1/A_*$ (rounded) |
|---:|---:|---:|---:|
| 3 | 3, 4 | 0.05310 | 18.83 |
| 4 | 4, 5 | 0.23424 | 4.27 |
| 5 | 5, 7 | 0.83968 | 1.19 |
| 6 | 6, 9 | 0.96886 | 1.032 |
| 7 | 6, 12 | 0.97535 | 1.025 |
| 8 | 6, 15 | 0.97540 | 1.025 |

For $L=8$ the stack occupies $7.82148$ with material defect thickness $0.223606798$. Its transfer calculation concerns continuous layer thicknesses. We compare it to the analytic one-sided limit, independently of the 24-cell relaxation. The general coarse search in `abs_sweep` and the dedicated stack search use different design families. We use the latter here.

### 4.2 TM disk and splitter

**Single-source checks.** The disk quadrature uses the cylindrical blocks in Theorem 4. For $\chi=4+10^{-4}i$, the following are $B_g/B_{\rm sh}$ for plane-wave absorption and a scalar dipole at $d=0.2$ outside the disk (`data/suite2_2d_disk.json`).

| $R$ | 0.25 | 0.50 | 1 | 2 | 3 |
|---|---:|---:|---:|---:|---:|
| Plane wave | 1.110 | 303.6 | 1.078 | 1.002 | 1.006 |
| Dipole | 1.009 | 4.864 | 1.787 | 1.082 | 1.269 |

At $R=0.5$ the dipole ratio changes from 4.707 to 5.095 on increasing the radial count from 8 to 32 at fixed angular cutoff 18. Small shell gaps do not establish small pixel or design gaps. For a different comparison, the per-channel absorption sum $(4/k_0)\sum_m F(\zeta\rho_m)$ divided by $2R$ gives 1.123 at $R=8$ for $\chi=4+i$, versus about 0.775 for a uniform disk. This is the `angle_int` benchmark of Theorem 2.

**Splitter loss sweep.** At $R=0.25$, $k_0R=\pi/2$ and $N_{\rm rad}=1$. Use $\chi=11+i\chi''$, 12 midpoint radial nodes/shells, $|m|\le M_{\max}=M_t+3$ and zeros in the target outside $|m|\le M_t$. For $M_t=2,3,4$ all three targets exceed the geometric reference. The solver maximizes *negative* squared error. To resolve small errors the check isolates the single radiating direction $u_m$ from its orthogonal complement in each block, refines the multipliers by Newton iteration, and evaluates the squared error directly on the resulting currents. The table uses these checked values.

| $\chi''$ | $M_t$ | Real power $E_{\rm rp}$ | $E_g$ | $E_{\rm sh}$ | $E_{\rm sh}/E_g$ |
|---:|---:|---:|---:|---:|---:|
| $10^{-2}$ | 2 | $1.793\times10^{-7}$ | $5.970\times10^{-7}$ | $6.042\times10^{-7}$ | 1.012 |
| $10^{-3}$ | 2 | $1.795\times10^{-9}$ | $5.985\times10^{-9}$ | $6.058\times10^{-9}$ | 1.012 |
| $10^{-4}$ | 2 | $1.795\times10^{-11}$ | $5.987\times10^{-11}$ | $6.059\times10^{-11}$ | 1.012 |
| $10^{-2}$ | 3 | $2.631\times10^{-5}$ | $2.989\times10^{-5}$ | $3.292\times10^{-5}$ | 1.101 |
| $10^{-3}$ | 3 | $2.668\times10^{-7}$ | $3.035\times10^{-7}$ | $3.346\times10^{-7}$ | 1.102 |
| $10^{-4}$ | 3 | $2.671\times10^{-9}$ | $3.040\times10^{-9}$ | $3.351\times10^{-9}$ | 1.102 |
| $10^{-2}$ | 4 | $9.738\times10^{-3}$ | $1.495\times10^{-2}$ | 0.12296 | 8.22 |
| $10^{-3}$ | **4** | $1.449\times10^{-4}$ | **$2.60630\times10^{-4}$** | **0.125514** | **481.58** |
| $10^{-4}$ | 4 | $1.500\times10^{-6}$ | $2.737\times10^{-6}$ | 0.12582 | $4.60\times10^4$ |

For $M_t=2,3$ the two errors fall together. Over the five sampled losses the ratios are about 1.012 and 1.101–1.102 respectively. For $M_t=2$, $\chi''=10^{-3}$, the original shell iteration defaulted to the global value. Refinement resolves its ratio of 1.00 to 1.012.

For $M_t=4$ there is a substantial gap over this range. The posted **482** is the rounded ratio only for $R=0.25$, $M_t=4$, $\chi=11+10^{-3}i$ on the stated grid. Here $L_{\rm ohm}(t)=0.02454$. Increasing $M_{\max}$ from 7 to 11 gives 481.58 again. At 18 and 24 radial nodes with cutoff 7 the ratios are 489.13 and 491.56. For $M_t=3$, taking 24 nodes and increasing the cutoff from 6 to 10 gives 1.119 at both cutoffs. These changes gauge discretization sensitivity. They provide no asymptotic law for this target or for the full local relaxation.

`data/review_splitter.json` includes the original solver outputs, intermediate losses, cutoff checks, currents and multipliers. `verify_revision.py` independently reconstructs the blocks and evaluates the Lagrangian by completing the square about each stored current. Across the 15 sweep points and 8 cutoff checks, both global and shell solutions have maximum absolute balance residual below $4\times10^{-11}$, relative objective mismatch below $4\times10^{-11}$ and minimum dual eigenvalue above $10^{-10}$ in that replay. This checks optimization at the specified truncations. It does not bound the continuum discretization error.

### 4.3 Vector dipole tests

#### A. Decoupled spectral model

The evanescent block of `run_all_experiments.evanescent_block` uses 28 depth cells over $0\le x\le0.5$, $k_\parallel=10k_0$ and $d=0.05$. The auxiliary Green eigenvalue is $2/\chi'=0.4$ for $\chi'=5$. With $H_e=aI-G_e$ and $g=0.4-a$ this is exactly the finite model of Theorem 3. For the three losses below, $\lambda_{\min}(H_e)>0.199$ and $g\ge0.2$.

| $\chi''$ | $B_g$ | $B_{\rm sep}$ | $B_g/B_{\rm sep}$ | $(\chi'')^2 B_g/B_{\rm sep}$ |
|---:|---:|---:|---:|---:|
| $10^{-2}$ | 16.9632 | $3.09296\times10^{-5}$ | $5.48447\times10^5$ | 54.8447 |
| $10^{-3}$ | 169.631 | $3.09296\times10^{-6}$ | $5.48442\times10^7$ | 54.8442 |
| $10^{-4}$ | 1,696.31 | $3.09296\times10^{-7}$ | $5.48442\times10^9$ | 54.8442 |

**Independent check.** The original barrier calculation at $10^{-4}$ returned a loose separated value $5.02080\times10^{-7}$ and ratio $3.38\times10^9$ (`data/suite3_2d_te.json`). The corrected table uses matching primal and dual values in `data/review_spectral.json`. For clarity, take a reactive multiplier $\alpha>0$, real-power multiplier $\beta$, and $r=\beta b/\alpha$. Minimizing over $\alpha$ at fixed $r$ gives $\alpha=b/\sqrt{b^2+r^2}$ and
$$
q=\frac{\sqrt{b^2+r^2}+r}{b},\quad
D(r)=\tfrac12 q\,s_e^\dagger(H_e+rI)^{-1}s_e,\quad
x=\tfrac12(1+iq)(H_e+rI)^{-1}s_e .
$$
Indeed $Z_e=\alpha(H_e+rI)$ and $z_e=(\alpha+i(1+\beta))s_e$. Globally $r\ge g$ is required. Use $r=g$ and set $|y|^2=(x^\dagger H_e x-\operatorname{Re}(s_e^\dagger x))/g$. The singular auxiliary block is undriven. With separate multipliers use $y=0$ and solve $D'(r)=0$ on $(-\lambda_{\min}(H_e),0)$, taking an independent positive power multiplier on the auxiliary block. The code checks nonnegative $|y|^2$, both balances and agreement of the achieved objective and $D$ to relative error below $4\times10^{-13}$ for these rows. This comparison is entirely within the two-block model.

#### B. Real-space 2D TE square

The nonperiodic square is driven by an $x$-oriented dipole outside the center of the left face. Here $L=0.8$, $d=0.03$, $\chi'=5$, $6\times6$ pixels, and the two vector components share each pixel multiplier. The objective is the *total* normalized Purcell factor $1+(8/k_0^2)\operatorname{Im}(s^T p)$. The radiation matrix is built from a transverse plane-wave Gram sum. The coarse real part, source sampling and optimization remain sources of error. `data/review_square.json` reports both local starts from the original procedure. The endpoints reproduce the posted sweep. The middle loss is an added check.

| $\chi''$ | Global | Pixel from global start | Pixel from default start | Global / best pixel |
|---:|---:|---:|---:|---:|
| $10^{-2}$ | 349.816 | 17.169 | 22.949 | 20.37 |
| $10^{-3}$ | 2,886.66 | 18.598 | 16.365 | 176.39 |
| $10^{-4}$ | 23,904.19 | 14.235 | 75.211 | 1,679.29 |

The endpoint factor is $82.4$ for a 100-fold loss reduction, giving a descriptive log slope of $0.958$. This is much closer to a factor of 100 than to 10,000. However, these pixel duals depend on the initialization and can have minimum eigenvalues of order $10^{-17}$.

**Solver correction.** We found a transpose error in one mixed term of the original log-determinant barrier Hessian. With $T=Z^{-1}$ and $M=U^\dagger T U$, the elementwise product in the mixed term should be $M^T\odot T$ in the code's ordering of the masks. The posted search used $M\odot T^T$. This affects the search for multipliers. The dual value at a given multiplier still follows from §2.1. For a nonuniform test multiplier on the $6\times6$ grid, `te_checks.py` compares both formulas with the matrix of traces $\operatorname{tr}(T Z_i T Z_j)$ for the real optimization variables. The relative Frobenius error falls from $0.0278$ to $1.2\times10^{-14}$.

**Primal and dual check.** Reflection across the dipole axis separates a driven even sector from an undriven odd one. Globally, we solve for the even current and add an odd null direction of the dual matrix to meet the power budget. For pixel balance we use reflection-symmetric multipliers, refine the two nearly null odd directions by a Schur complement, and solve for a positive covariance on them along with the pixel balances. Thus $X=pp^\dagger+YY^\dagger$ is a candidate for the **lifted relaxation**. It need not represent a material design.

The following ratios divide the achieved global objective by the pixel dual. The last column is $\log(R_{10^{-4}}/R_{10^{-2}})/\log(100)$, where $R$ denotes this ratio.

| Pixels | $R_{10^{-2}}$ | $R_{10^{-3}}$ | $R_{10^{-4}}$ | Endpoint slope |
|---|---:|---:|---:|---:|
| $6\times6$ | 26.71 | 211.28 | 1,741.27 | 0.907 |
| $8\times8$ | 31.14 | 262.13 | 2,278.41 | 0.932 |
| $10\times10$ | 32.48 | 280.02 | 2,499.48 | 0.943 |
| $12\times12$ | 33.15 | 289.01 | 2,619.35 | 0.949 |

For example, the checked $6\times6$ pixel values are 13.099, 13.662 and 13.728. On the $10\times10$ and $12\times12$ grids we initialize the search at $10^{-2}$ by interpolating the $8\times8$ multipliers, then continue the solution to smaller losses. `data/review_te_lifts.json` stores the currents, lift factors and dual multipliers. `verify_revision.py` rebuilds the full matrices directly from Hankel functions, with no symmetry reduction. The largest relative difference between primal and dual objectives is below $1.1\times10^{-7}$, after a small uniform real-power shift to the dual. The largest balance residual is below $4\times10^{-11}$, absolute per pixel and divided by $\max(1,|s^\dagger p|)$ globally. These are floating-point checks on finite matrices.

The ratios are mesh sensitive. At $10^{-4}$, doubling the grid from 6 to 12 points per side increases the ratio by about 50%. Even the finest cell width $0.0667$ exceeds $d$. At $L=1.2$ on $6\times6$ pixels, $d=0.03$, the original search reported a ratio of 22.65 at $10^{-4}$. Changing $L$ at fixed pixel count also changes resolution. We infer no asymptotic exponent or large-size persistence from these examples.

For $\chi=-2+0.1i$ on the $0.8$ square, the posted search retained the global value as its best pixel upper bound (reported ratio 1.00). The absence of an improvement in that search does not show equality of the optima or attainability by a design.

### 4.4 3D sphere baseline

The supplied sphere data concern propagating channels only. For $\chi=4+i$, $R=4$, the vector spherical harmonic (VSH) absorption benchmark is 1.420, compared with 0.950 for a uniform sphere by Mie theory, both normalized to $\pi R^2$. As a normalization check, the radiation eigenvalue sum $\sum_{\ell=1}^{19}(2\ell+1)(\rho_\ell^{(1)}+\rho_\ell^{(2)})$ at $R=1$ agrees with the full trace $2(k_0R)^3/3$ to within $10^{-12}$ relative error (`data/suite4_3d_sphere.json`). There is **no 3D near-field local bound** in these calculations.

### 4.5 Shape test and long-strip extension

For TM plane-wave absorption use $C=k_0/L$, a normal incident wave $s_j=h e^{ik_0 x_j}$ and the area-weighted point-cell Green matrix of `build_2d_tm_dda`. The square of side $0.6$, $\chi=4+10^{-4}i$, $6\times6$ pixels has $\mu_-=-0.04109$ at radiation cutoff $10^{-3}b$, $B_g=0.018943$, $B_{\rm pix}=0.0011541$ and posted ratio **16.41** (`data/suite_polish.json`, `2d_tm_square_exact_gram`). The matched calculation in §4.1 tightens the pixel upper value to $0.00107664$, giving a ratio of **17.59** at the same global value. For this matrix $u=8$ gives $\lambda_{\min}(H_*+uW)=0.01166$ in Theorem 1(c). At side $0.8$ the sign is positive ($+0.01822$) and the posted ratio is 2.05. The sign alone does not determine the size of the gap.

**Broadside strip.** Hold $t=0.08$ along $x$, vary $L$ along $y$, and keep the same $\chi$. In the original `data/suite5_shapes.json` the lengths $0.4,0.8,1.5$ had $10,13,24$ cells, respectively. Their global/block ratios were $1.001,1.307,1.715$ (10, 13 and 16 partitions). The end-fire and disconnected-pair samples also stop at 1.5.

To extend the one-layer strip keep $\Delta y=1/16$, $h=\sqrt{t\Delta y}$, removing the old 28-cell cap. This reproduces the $L=1.5$ row. The original filter keeps radiation eigenvectors with $\rho\le10^{-2}b$ and eigenvalues of $O=(k_0/L)W$ at most $10^{-2}b$. Thus its effective cutoff in these units is $\rho\le10^{-2}b\min(1,L/k_0)$. We also apply the stricter, fixed $\rho\le10^{-3}b$ test. The bounds use the full matrices, independent of these diagnostic cutoffs.

| $L$ | Cells | $\mu_-$, Suite 5 | $\mu_-$, stricter | $B_g$ | $B_{\rm rp}$ |
|---:|---:|---:|---:|---:|---:|
| 1.5 | 24 | −0.17454 | −0.17454 | 0.00013619 | 0.86336 |
| 2 | 32 | −0.14933 | −0.14933 | 0.00021922 | 0.80559 |
| 3 | 48 | −0.10569 | −0.12013 | 0.004033 | 0.70809 |
| 4 | 64 | −0.08488 | −0.08488 | 0.02927 | 0.66742 |
| 5 | 80 | −0.05354 | −0.06900 | 0.33650 | 0.64233 |
| 6 | 96 | −0.02510 | −0.04193 | **0.54006** | 0.62024 |
| 7 | 112 | **+0.00112** | −0.01694 | 0.59495 | 0.60284 |
| 8 | 128 | +0.00636 | −0.01015 | 0.58211 | 0.59023 |
| 9 | 144 | +0.02828 | **+0.01085** | 0.57473 | 0.58085 |
| 10 | 160 | +0.04903 | +0.03074 | 0.57061 | 0.57365 |

**Check of the global rise.** `strip_witness.py` uses reflection about $y=0$. It takes the driven even current from the dual calculation and tests additions in nearly null directions, including an undriven odd mode. For a nonzero trial direction $v$ with source overlap, $p=v\,\overline{(s^\dagger v)/(v^\dagger Uv)}$ enforces both global equations. We compare with a dual shifted slightly into the positive definite region. At $L=6$ the current achieves $0.54005981$. Across all ten lengths, the independent replay gives maximum absolute complex residual below $4\times10^{-11}$ and maximum relative difference below $10^{-4}$. The column $B_{\rm rp}$ uses the single real-power inequality.

The global value rises substantially **before** the filtered sign change and comes close to the real-power bound. Growth along the strip can admit weakly radiating longitudinal variations even at fixed thickness. On a two-layer mesh with spacing $0.04$ in both directions the Suite 5 sign at $L=8,9$ changes from $-0.00077$ to $+0.02093$. A grid with 24 longitudinal cells per wavelength and one layer already gives $+0.00674$ at $L=7$. These checks demonstrate a delayed, filter-sensitive onset, without assigning a unique continuum threshold. The extension in `data/review_strip.json` tests the sign and global bounds only. Neither a long-strip local bound nor equality with $B_{\rm rp}$ follows.

## 5. Limitations and remaining question

* Theorem 1(b)'s reactive-cancellation guarantee holds under its kernel, orthogonality, slack and (when $S=0$) residual-ratio hypotheses; vanishing loss alone does not make $B_g$ approach $B_{\rm rp}$ in the zero-slack case, and the criterion cannot on its own distinguish a spurious optimum from an attainable one. The fixed-size positivity argument is not uniform in the mesh or length.
* Shell constraints leave angular variation unresolved. No universal local error asymptotic or multi-channel optimal design is inferred. The loss sweeps keep radius and truncation fixed.
* The decoupled spectral model is the only setting here with a demonstrated inverse-square loss law. Its extension to a near-field contribution and the persistence of a large gap at large $L$ are conjectures for real-space 2D TE and 3D vector dipoles. The fixed-size total has the vacuum floor in Theorem 3. Control of coupling between a near-field region and the rest of a growing body is missing. No 3D dipole local bound was computed.
* The slab construction answers a fixed-loss size question for a family that can contain a known design. How tight the two global constraints remain for general growing shapes, sources and objectives, including coupled real-space near fields, remains open.

## 6. Reproduction and figures

Run from the folder containing this file. For a fast numerical replay of the Theorem 1(b) checks and stored candidates only NumPy and SciPy are needed. The verifier does not call the original optimization code.

```bash
python3 verify_revision.py
```

To regenerate the targeted computations and plots using the supplied base data, install NumPy, SciPy and Matplotlib. The slab pixel calculation also needs CVXPY and CLARABEL. Tested package versions are listed in `requirements.txt`.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 review_checks.py
python3 slab_duals.py
python3 absorption_lifts.py
python3 te_checks.py
python3 verify_revision.py
python3 make_figures.py
```

To run just one test, append `splitter`, `strip`, `threshold`, `spectral` or `square` to `python3 review_checks.py`. To rebuild the older suites as well, install CVXPY and CLARABEL and run `python3 run_all_experiments.py`, `python3 polish_verify.py`, then `python3 rerun_v2_fixes.py` before the review calculations in a separate copy to preserve the posted comparison. A JSON `null` in those older suites marks an unavailable diagnostic or a failed solver candidate. The last step reconstructs the historical pixel comparison in the first table of §4.1. Near-singular barrier iterates can differ between linear algebra libraries. The material and geometry inputs, raw results and solver comparisons are included to make these differences visible.

* [Figure 1. Absorption and the geometric test](fig1_dark_mode_and_asymptotics.png) compares the posted 24-cell slab ratios, the separate Bragg design, and two strip filters and mesh choices.
* [Figure 2. Dipoles and angular channels](fig2_te_splitter_and_3d.png) normalizes $B_g/B_{\rm sep}$ and $B_g/B_{\rm pix}$ separately at $10^{-2}$ in panel A. Panel B shows the initialization dependence on the same TE grid. Panels C and D show the shell/global error comparison and the 3D propagating benchmark, respectively.
