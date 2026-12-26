# Second-order corrections to the $s$-wave plasmon pairing kernel of a three-dimensional electron gas

**PC-001896 · Partial model result.** I evaluate the two triangle insertions, the crossed box and the crossed normal self-energy at fixed random-phase approximation (RPA) screening. The reference uses bare propagators. The main observable is the largest eigenvalue of the even-frequency linearized gap equation at $T=0.01 E_F$.

**Result.** At all eight sampled $r_s^*$ values the triangle and box projections are both negative. The reduction of the leading eigenvalue after rediagonalization ranges from 9.49% to 70.38%. At $r_s^*=0.25$, the reduction is 32.48% and $R_V=0.3929$. The projected correction exceeds the one-loop eigenvalue in magnitude at $r_s^*=2,4,6$. Section 5 gives the revised sweep. This truncation does not yield a reliable quantitative $T_c$.

## 1. Scope and closest prior results

M. Grabowski and L. J. Sham, [*Superconductivity from nonphonon interactions*, Phys. Rev. B **29**, 6132–6142 (1984)](https://doi.org/10.1103/PhysRevB.29.6132), already reported that self-energy, vertex and spin-fluctuation corrections together drastically lower the high $T_c$ of RPA boson exchange in an Eliashberg calculation. Their [erratum, Phys. Rev. B **37**, 3726 (1988)](https://doi.org/10.1103/PhysRevB.37.3726) reduced the estimated non-Migdal effect near a boson energy of $0.1 E_F$ and retained an important effect near $E_F$. Here the screening is held fixed and there is no separate spin-fluctuation interaction. The comparison separates the three projections on **the same one-loop eigenvector** and contrasts their sum with a second diagonalization.

Yasutami Takada, [*Insignificance of Vertex Corrections in the Plasmon Mechanism of Superconductivity at Low Electron Concentration: Migdal’s Theorem in the Antiadiabatic Region*, J. Phys. Soc. Jpn. **61**(11), 3849–3852 (1992)](https://doi.org/10.1143/JPSJ.61.3849), studied vertex effects for low-density plasmon pairing in the antiadiabatic regime $\omega_0\gg E_F$. Takada argued that the corrections can be insignificant there. The present single-valley sweep samples finite $\omega_p/E_F$ from 0.163 to 2.304 and gives momentum- and frequency-resolved kernel diagnostics at fixed temperature. It does not test that asymptotic limit or Takada's material comparisons.

These two papers are the closest physical precedents for this calculation. Y. in 't Veld, M. I. Katsnelson, M. Rösner and A. J. Millis, [arXiv:2612.13500](https://arxiv.org/abs/2612.13500), provide a methodological precedent for projecting individual corrections on a leading eigenmode, for local interactions in two dimensions. The contribution here is a reproducible diagram-resolved comparison for a particular nonlocal 3D $W$, including an angular refinement test. I make no priority claim for suppression of pairing or for treating plasmon vertices.

## 2. Model and observables

### 2.1 Fixed interaction

Take one isotropic parabolic valley, two spin states, $k_F=E_F=\hbar=k_B=1$ and $r=r_s^*=r_s(m^*/m_e)/\epsilon_\infty$. In these units
$$
G_0(\mathbf k,i\omega)=(i\omega+\mu-k^2)^{-1},\quad
\alpha=\bigl(4/(9\pi)\bigr)^{1/3},\quad q_{\rm TF}^2=4\alpha r/\pi,\quad
\omega_p^2=4q_{\rm TF}^2/3 .
$$
The code solves the free number equation $2\int d^3k\, f(k^2-\mu)/(2\pi)^3=1/(3\pi^2)$. Screening uses the zero-temperature Lindhard function, also at nonzero pairing temperature. With $x=q/2$ and $u=|\nu|/(2q)$,
$$
W(q,i\nu)=\frac{8\pi\alpha r}{q^2+q_{\rm TF}^2\,\widetilde\chi(q,i\nu)},\qquad
\widetilde\chi=\frac12+
\frac{1-x^2+u^2}{8x}\ln\frac{(1+x)^2+u^2}{(1-x)^2+u^2}
-\frac u2\left[\arctan\frac{1+x}{u}+\arctan\frac{1-x}{u}\right].
$$
The static value is obtained by continuity. The unscreened potential is $v(q)=8\pi\alpha r/q^2$. This $W$ contains the electronic continuum and the Coulomb tail as well as plasmon screening. No separate instantaneous pseudopotential is subtracted.

### 2.2 Selected diagrams and signs

Let $K=(\mathbf k,i\omega)$ and $\int_P=T\sum_m\int d^3p/(2\pi)^3$ for $\omega_m=(2m+1)\pi T$. In the Nambu convention $\hat G_{22}(P)=-G(-P)$ and $F(P)=-|G(P)|^2\Delta(P)$ to linear order. The one-line term is $-\int_P W(K-P)\tau_3\hat G(P)\tau_3$. The crossed term retained here is
$$
\int_P\int_Q W(K-P)W(K-Q)\,
\tau_3\hat G(P)\tau_3\hat G(P+Q-K)\tau_3\hat G(Q)\tau_3 .
$$
Putting $F$ on either outside line gives the conjugate triangle pair. Putting it on the middle line gives the box. The normal entry gives $\Sigma_2$. With bare internal lines,
$$
\begin{aligned}
\Lambda(K,K')&=-\int_P W(K-P)G_0(P)G_0(P+K'-K),\\
V_{\rm tri}(K,K')&=2 W(K-K')\operatorname{Re}\Lambda(K,K'),\\
V_{\rm cr}(K,K')&=-\operatorname{Re}\int_P W(K-P)W(P-K')G_0(P)G_0(P-K-K'),\\
\Sigma_2(K)&=-\int_{K'} W(K-K')G_{\rm ref}(K')\Lambda(K,K').
\end{aligned}
$$
For a constant $U$, the box has the sign of $+U^2\chi_0(K+K')$ with $\chi_0=-\int GG$ per spin. No screening bubble is added to $W$ a second time. Here $G_{\rm ref}=G_0$ except in Section 5.3. The propagators and polarization are held fixed during the diagram evaluation.

### 2.3 Two different measures of the effect

A bar denotes the $s$-wave angular mean and the half-sum over $+\omega'$ and $-\omega'$ at positive $\omega,\omega'$. Write $V_1=\overline W$, $V_t=\overline V_{\rm tri}$, $V_c=\overline V_{\rm cr}$. The subscript $c$ corresponds to `cr` in the data. Let $b_i$ denote the product of the radial weight $k_i^2\,dk_i/(2\pi^2)$ and the positive-frequency weight including both signs. With $s_i=\sqrt{b_i}|G_{{\rm ref},i}|$, the one-loop matrix is $M_{ij}=-s_i V_{1,ij}s_j$. Let $\lambda_0,\phi_0$ be its largest algebraic eigenvalue and unit eigenvector, $f_i=s_i\phi_{0i}$, and $S_i=\Sigma_{2,i}-\operatorname{Re}\Sigma_2(k_\star,i\pi T)$, pinned at the grid point nearest $\sqrt{\mu}$. Then
$$
\begin{aligned}
\delta\lambda_t&=-f^\top V_t f,\qquad
\delta\lambda_c=-f^\top V_c f,\\
\delta\lambda_\Sigma&=2\lambda_0\sum_i\phi_{0i}^2\operatorname{Re}(G_{{\rm ref},i}S_i),\qquad
R_V=\frac{|\delta\lambda_t+\delta\lambda_c+\delta\lambda_\Sigma|}{\lambda_0}.
\end{aligned}
$$
These are first variations, obtained by multiplying the three corrections by a common parameter and differentiating at zero. For a second diagnostic I diagonalize the matrix with $V_1+V_t+V_c$ and $s_i/|1-G_{{\rm ref},i}S_i|$. I call its largest eigenvalue $\lambda_{\rm tr}$ (`lam_vc_full` in the data) and report the **reduction** $D=100(1-\lambda_{\rm tr}/\lambda_0)$ in percent. The mode can rotate. $D$ need not equal $100 R_V$, and diagonalization of this truncated kernel supplies no missing higher-order diagrams.

## 3. Resolving the crossed box

### 3.1 Why more ordinary nodes alone are insufficient

For nonzero transfer, the small-$q$ expansion gives $\widetilde\chi\sim 4q^2/(3\nu^2)$ and
$$
A(\nu)=\lim_{q\to0}q^2 W(q,i\nu)=8\pi\alpha r\frac{\nu^2}{\nu^2+\omega_p^2},\qquad A(0)=0 .
$$
Set $c=\hat{\mathbf k}\cdot\hat{\mathbf p}$, $q^2=(k-p)^2+2kp(1-c)$. Integrating the singular factor gives
$$
L(k,p)=\frac12\int_{-1}^1\frac{dc}{q^2}
=\frac{1}{2kp}\log\frac{k+p}{|k-p|}.
$$
On the old compact grid the $k$ and $p$ nodes coincided. At $p=k$ the integral of $1/(1-c)$ diverges. For example, at that radius an $n$-point ordinary Gauss–Legendre rule for $1/q^2$ returns $H_n/(2k^2)$ with $H_n=\sum_{j=1}^n1/j$, which grows with $n$. To see this, replace $1/(1-c)$ at the nodes by the polynomial $(1-P_n(c))/(1-c)$ of degree $n-1$. The difference from the preceding order is $(P_n'+P_{n-1}')/n$, with integral $2/n$ on $[-1,1]$. The radial integral is finite even when two forward peaks coincide, since $\int_0^\epsilon dx\,\ln^2 x=\epsilon(\ln^2\epsilon-2\ln\epsilon+2)$. Thus the radial treatment matters to the angular limit.

The old $r=0.25$ calculation is reproduced in `legacy_test.dat`. All settings except the original shared `n_c` were held fixed. It affected both the box and the triangle (hence also $\Sigma_2$). These two rows diagnose the previous bias and are excluded from the revised estimate.

| Original `n_c` | $\lambda_0$ | $\delta\lambda_t$ | $\delta\lambda_c$ | $\delta\lambda_\Sigma$ | $\lambda_{\rm tr}$ | $D$ (%) | $R_V$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 0.02812 | −0.00743 | −0.00296 | +0.00003 | 0.01917 | 31.8 | 0.36855 |
| 12 | 0.02812 | −0.00765 | −0.00541 | +0.00002 | 0.01716 | 39.0 | 0.46383 |

As a second check, `legacy_slices.dat` reproduces $V_c=38.92357$ at $r=6$, $k_\star=0.977419$, with four old nodes. At 12, 48, 96 and 192 nodes it gives 55.04, 65.07, 68.40 and 72.11. The drift continues because the old radial rule still includes $p=k_\star$. At $r=2$ the previous file reported 8.68858. Running the published five-angle recipe gives **8.50165**, with $k_\star=0.983054$ and the same $V_1=10.06012$. That recipe actually creates 12 internal box radii, 25 triangle radii and 96 zero-shift internal frequencies, while the former caption listed 15, 30 and 108. I replace both files and give their new grid settings explicitly.

### 3.2 Quadrature used for the sweep

Align $\mathbf p$ with the polar axis, and use independent $c_1,c_2$ for $\mathbf k,\mathbf k'$ relative to $\mathbf p$. Set $s_a=\sqrt{1-c_a^2}$. In the second propagator define
$$
X=\mu-p^2-k^2-k'^2+2p(kc_1+k'c_2)-2kk'c_1c_2+i(\omega_m-\omega-\omega'),\qquad B=-2kk's_1s_2 .
$$
The azimuthal mean of $(X+B\cos\varphi)^{-1}$ is $1/\sqrt{X^2-B^2}$, choosing the root that tends to $X$ at $B=0$.

With $\eta=\pm1$ and $\omega'$ now positive, let $X_\eta$ use $\eta\omega'$ in place of $\omega'$, and $q_a$ be the transfer from $\mathbf p$ to external leg $a$. Before quadrature the expression is
$$
V_c=-\frac{T}{2}\sum_{\eta=\pm1}\sum_m\int_0^\infty\frac{p^2dp}{2\pi^2}
\int_{-1}^1\frac{dc_1}{2}\int_{-1}^1\frac{dc_2}{2}\,
W(q_1,i(\omega-\omega_m))W(q_2,i(\omega_m-\eta\omega'))
\operatorname{Re}\!\left[\frac{G_0(p,i\omega_m)}{\sqrt{X_\eta^2-B^2}}\right].
$$

* Split $[0,4.5]$ at every external $k_i$ and at $\sqrt\mu$. On each panel $[a,b]$ set $p=a+(b-a)u^2(3-2u)$ and apply $n_r$ Gauss–Legendre nodes on $0<u<1$ with the Jacobian. The production box has 14 panels. No node lies on a singular radius.
* Use $n_c$ Gauss–Legendre nodes on $0<\theta<\pi$ with $c=\cos\theta$ and weights $w_i$ including $\sin\theta/2$. On **each** leg, for a remaining factor $h(c)$, evaluate
$$
\sum_i w_i W(q_i,i\nu)h(c_i)+
A(\nu) h(1)\left[L(k,p)-\sum_i\frac{w_i}{q_i^2}\right].
$$
This integrates the singular part analytically. The smooth remainder still requires a convergence test (see the two-leg example in `NUMERICS.md`). The product of the two rules includes the corner with both angles forward. The extra endpoint term is a subtraction weight, with no evaluation of $W(0,i\nu)$. In the box, `crossed.hpp` evaluates the Lindhard formula at the actual $q_i$ and linearly interpolates the resulting weights, including the endpoint weight, on the original frequency table (zero and 159 logarithmic knots).
* Exchanging $(k,\omega)$ with $(k',\omega')$ transposes the kernel. The old box loop also copied entries with only $k,k'$ exchanged, which can attach the wrong transfers to the two $W$ factors. The new code contracts both assignments. `angular_convergence.dat` includes a `copy` diagnostic using the old indexing.

### 3.3 External Coulomb factors and other fixed settings

The same forward singularity occurs in the external angular averages for $V_1$, $V_t$ and $\Sigma_2$. The `raw` control leaves their angular cutoffs fixed at 24 ordinary cosine nodes for $V_1$ and 12 for the triangle and self-energy. The `reg` calculation adds the subtraction above with $p=k'$, $h=1$ or $h=\Lambda$, using the appropriate propagator for $\Sigma_2$. For coincident **external** radii set the diagonal $L_{ii}$ by product integration. With radial weights $d_j$ for $dk'$ and $K=4.5$, impose
$$
\sum_j d_j k_j^2 L_{ij}=\int_0^K dp\,p^2 L(k_i,p)
=\frac K2+\frac{K^2-k_i^2}{4k_i}\log\frac{K+k_i}{K-k_i}.
$$
Off diagonal use the logarithm above. This rule integrates a constant multiplying the logarithm exactly. A diagonal kernel entry with dynamic external $W$ therefore represents a quadrature weight and depends on the radial grid.

The common compact grid has three nodes in each panel bounded by $0,0.8\sqrt\mu,\sqrt\mu,1.3\sqrt\mu,4.5$. There are four exact positive fermionic frequencies with weights $2T$ and eight log-Gauss nodes between $8\pi T$ and 30 with measure $d\omega/\pi$. The base internal frequency rule sums one exact fermionic cell on either side of zero, also resolving the shifted pole when commensurate, then uses three-node panels with growth factor 5.5. The refined rule uses three cells on either side, four-node panels and growth factor 3.5. The cutoff is $\max(60,|\omega_{\rm pole,2}|+20)$. See `build_internal_m_grid` in `plasmon_vc_v3.cpp`. This is a compressed Matsubara sum.

For $\Lambda$ shift $\mathbf l=\mathbf k-\mathbf p$ and integrate $l$ with four nodes per panel on the base grid and five on the refined grid at boundaries $0,0.25,1,2,4,8$. The direction integral of the two free propagators is analytic. The one-loop and triangle calculations retain the original interpolation of $q^2W$ on a $240\times160$ table. `revised.cpp` shares the angular integral across the eight densities. `probe.cpp` and `point_check.py` test the box without this triangle calculation.

## 4. Numerical checks

### 4.1 A point check independent of the production quadrature

The original kernel files labeled the nearest node $k_F$ and already included both signs of $\omega'$. To test the quoted point literally, `point_check.py` sets $k=k'=1$, $\omega=\pi T$ and reports both $\omega'=\pi T$ (“plus”) and $\omega'=-\pi T$ (“minus”). It uses direct $W$ and independent radial panels split at 1. It integrates each leg in $\log q$ with $dc/2$ in absolute value equal to $q^2 d\log q/(2kp)$, so the Coulomb pole cancels the Jacobian. The azimuthal average uses a complex square root. No production angular weights, propagator interpolation or matrices enter this test.

| Nodes per angle | $V_c(2)$ | $V_c(6)$ |
|---:|---:|---:|
| 8 | 14.28041 | 70.54620 |
| 12 | 14.28041 | 70.54582 |
| 24 | 14.27809 | 70.53923 |
| 48 | 14.27782 | 70.53774 |
| 64 | 14.27829 | 70.53935 |

Only angular order changes in this table. The internal cutoff is $60$, $p_{\max}=4.5$, with six nodes per radial panel, the first 12 frequencies of each sign exact and six nodes per geometric tail panel. Summing the uniform Matsubara grid through the same nominal cutoff at angular order 24 gives **14.27810, 70.54019**. The old 8.69 and 38.92 entries were evaluations on coarser grids at different radii. Section 5.2 reports the revised slices at $k_\star$.

At angular order 48, ten nodes per radial panel, 24 exact frequencies per sign and eight nodes per tail panel, the following test varies the cutoffs at $k=1$.

| $\max\lvert\omega_m\rvert$ | $p_{\max}$ | plus, $r=2$ | plus, $r=6$ | even, $r=2$ | even, $r=6$ |
|---:|---:|---:|---:|---:|---:|
| 60 | 4.5 | 14.190 | 70.372 | 14.278 | 70.538 |
| 90 | 4.5 | 14.327 | 71.602 | 14.415 | 71.768 |
| 240 | 4.5 | 14.499 | 73.148 | 14.587 | 73.314 |
| 1920 | 12 | 14.589 | 73.957 | 14.677 | 74.123 |
| 15360 | 20 | 14.601 | 74.065 | 14.689 | 74.231 |

The nominal cutoffs 60 and 90 are those of the former main and extended-frequency runs. The approximately 14.3 and 72 point estimates are consistent with a resolved forward peak. The value also depends on the cutoff and the frequency convention. Only the first three rows isolate the internal frequency cutoff. The last two extend both cutoffs. The eigenvalue tables use finite cutoffs throughout.

### 4.2 Independent changes of the integration grids

`probe.dat` uses direct sums with the production transfer weights at $k_\star=0.97741949$. There is no compression of the angular vectors or interpolation of the azimuthal propagator in this check. All rows below use $\omega=\pi T$ and average the two signs of $\omega'$.

| $n_c$ | Internal radii | Frequency rule | $V_c(2)$ | $V_c(6)$ |
|---:|---:|:---|---:|---:|
| 12 | 56 | base | 14.51859 | 71.05679 |
| 24 | 56 | base | 14.51919 | 71.06450 |
| 48 | 56 | base | 14.52096 | 71.06862 |
| 96 | 56 | base | 14.52127 | 71.06977 |
| 48 | 84 | base | 14.50829 | 71.00416 |
| 48 | 168 | base | 14.50276 | 70.97667 |
| 48 | 168 | refined | 14.72930 | 72.63838 |

At 168 radii the change from refining the internal frequency rule exceeds the residual angular change at 56 radii. The independent log-transfer evaluation near this radius gives 14.74222 and 72.71997 at cutoff 60. It changes the radial panels, bypasses frequency interpolation of $W$ and solves the density equation separately, shifting $k_\star$ only in its last digits.

At exactly $k=k'=1$ the production polar rule with 48 angles, 12 nodes per split radial panel and refined internal frequencies gives 14.26547 and 70.45722. These differ from the independent uniform-frequency check at cutoff 60 by 0.09% and 0.12%. The primary eigenvalues use the stated finite cutoffs.

### 4.3 Angular convergence of the matrix and its projection

The next test changes only the number of polar nodes **per leg of the box**. The external angular orders, radial nodes, transfer table, internal frequency rule, reference, $V_t$ and $\Sigma_2$ are fixed within each sequence. The base run uses 12, 24 and 48 nodes. The refined run repeats 24 and 48. Both use 56 internal radii. This table gives the signed crossed projection. Its last two columns give absolute changes on the **refined** run, in percentage points (pp) for $D$.

| $r$ | base 12 | base 24 | base 48 | fine 24 | fine 48 | $\lvert\Delta D\rvert$ (pp) | $\lvert\Delta R_V\rvert$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.03 | −0.0001589195 | −0.0001589749 | −0.0001589468 | −0.0001595556 | −0.0001595286 | 0.0007706 | 8.112e-06 |
| 0.10 | −0.001489138 | −0.001488602 | −0.0014885 | −0.001495963 | −0.001495862 | 0.0006264 | 7.386e-06 |
| 0.25 | −0.007695345 | −0.007693511 | −0.007693338 | −0.007745077 | −0.007744898 | 0.0002423 | 4.644e-06 |
| 0.50 | −0.02588999 | −0.02588673 | −0.0258866 | −0.02609479 | −0.02609465 | 0.0002585 | 1.689e-06 |
| 1 | −0.08513874 | −0.08513834 | −0.08513793 | −0.08592519 | −0.08592483 | 0.0005561 | 2.072e-06 |
| 2 | −0.2734857 | −0.2735084 | −0.2735043 | −0.2768296 | −0.2768257 | 0.0002738 | 1.061e-05 |
| 4 | −0.8633726 | −0.8634546 | −0.8634317 | −0.8790325 | −0.8790101 | 0.00273 | 2.936e-05 |
| 6 | −1.684032 | −1.68415 | −1.684098 | −1.719989 | −1.719937 | 0.003588 | 4.446e-05 |

Over the eight densities, the base 12 to 24 change is at most 0.0361% in $\delta\lambda_c$, 0.00921 pp in $D$ and 0.000108 in $R_V$. From 24 to 48 the corresponding maxima are 0.0178%, 0.00371 pp and 0.0000453. On the refined grid, the same 24 to 48 comparison gives 0.01698%, 0.003588 pp and 0.00004446, respectively. Relative changes here and below use the second value as denominator. See `angular_convergence.dat` for all eigenvalues at each order.

As a check beyond one projection, let $S_b=\operatorname{diag}(s_i)$ for the bare reference. The largest relative Frobenius changes of $S_b V_c S_b$ on the two base doublings are 0.191% and 0.0296% (`matrix_changes.dat`). The corresponding 24 to 48 change on the refined grid is 0.02884%. To check individual entries I selected the six index pairs containing the largest weighted or unweighted absolute changes between 24 and 48 on the base grid, across all densities. For example, the largest absolute unweighted change, 0.866 at $r=6$, occurs for a high-frequency pair, $\omega=\omega^\prime=27.28$. This entry goes from 421.607 to 420.742, then to 420.746 in a direct 96-node sum. Over these six pairs and eight densities the largest relative 48 to 96 change is 0.2104%. At 96 nodes replacing the transfer table by direct $W$ changes these entries by at most 0.056% relative to direct evaluation (`stress.dat`).

### 4.4 Separating the change in the reference

The corrected box can also be inserted into the old external angular convention. The table compares `raw` and `reg` on the same 12-momentum base grid at $n_c=24$. Each uses both momentum assignments. The box matrix is **identical** between the columns. Its projection changes with the reference mode.

| $r$ | $\lambda_0$ raw | $\delta\lambda_c$ raw | $D$ raw (%) | $R_V$ raw | $\lambda_0$ reg | $\delta\lambda_c$ reg | $D$ reg (%) | $R_V$ reg |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.03 | 0.001620945 | −0.0001570811 | 19.70 | 0.2053 | 0.003339563 | −0.0001589749 | 9.46 | 0.0983 |
| 0.10 | 0.008778807 | −0.001470153 | 31.57 | 0.3477 | 0.01368506 | −0.001488602 | 20.05 | 0.2206 |
| 0.25 | 0.02812002 | −0.007584392 | 44.88 | 0.5411 | 0.03853588 | −0.007693511 | 32.44 | 0.3917 |
| 0.50 | 0.06474735 | −0.02547502 | 55.92 | 0.7581 | 0.08283273 | −0.02588673 | 43.47 | 0.5895 |
| 1 | 0.1449731 | −0.0837445 | 64.96 | 1.0498 | 0.1760912 | −0.08513834 | 53.99 | 0.8620 |
| 2 | 0.3165154 | −0.2696987 | 68.96 | 1.4319 | 0.3696028 | −0.2735084 | 62.10 | 1.2236 |
| 4 | 0.6725797 | −0.8560151 | 69.71 | 1.9650 | 0.7618103 | −0.8634546 | 67.65 | 1.7295 |
| 6 | 1.030864 | −1.675846 | 69.90 | 2.4075 | 1.150834 | −1.68415 | 70.57 | 2.1480 |

At $r=0.25$, retaining the old momentum copy on the resolved box with `raw` gives $\delta\lambda_c=-0.0075790$, $D=44.80\%$, $R_V=0.54090$. Computing both assignments gives $-0.0075844$, $44.88\%$ and $0.54109$. With product integration, $\lambda_0$ increases from 0.028120 to 0.038536 and $D$ becomes 32.44%. Thus the closeness of this percentage to the original 31.8% conceals substantial changes in both the box and the reference. Section 5 also refines the internal integration.

### 4.5 Other numerical sensitivities

The next table gives the largest differences across $r$ between the base calculation and each listed variation, with $n_c=24$ and product integration throughout. The relative box change uses the varied value as denominator. Each row changes the indicated settings while retaining the same box angular order. The columns can attain their maxima at different densities.

| Change | Relative $\delta\lambda_c$ change (%) | $\lvert\Delta D\rvert$ (pp) | $\lvert\Delta R_V\rvert$ |
|---:|---:|---:|---:|
| Box radial order 4 to 6 | 0.1508 | 0.04004 | 0.0007549 |
| Internal frequency panels and triangle radii | 2.084 | 0.2128 | 0.02715 |
| External momenta 12 to 15 | 11.74 | 1.34 | 0.09177 |
| Triangle angular order 12 to 24 | 0 | 0.1796 | 0.001857 |
| Internal frequency cutoff extended to 240 | 1.835 | 6.043 | 0.09908 |

The largest change in the crossed projection comes from changing the external momenta. At $r=0.03$ the projection goes from $-0.000158975$ to $-0.000180122$ while the reference eigenvalue also increases. At $r=2$ the projection goes from $-0.27351$ to $-0.29759$, $D$ from 62.10% to 62.64% and $R_V$ from 1.2236 to 1.2568. The 15-momentum grid uses the earlier external panels for $r=0.5,1,2$. It also moves the breaks in the internal box integral. Section 5 uses one common 12-momentum grid at all densities. The label `fine` refers only to the internal integration.

The largest change in $D$ comes from extending the internal frequency cutoff. At $r=6$ it changes $D$ from 70.57% to 64.53% and $R_V$ from 2.148 to 2.049. This control appends log-Gauss panels from the base internal cutoff to 240 for both signs, keeping the external frequency and momentum cutoffs fixed. All these comparisons measure sensitivity to the finite grids. They supply no error bound for a continuum limit.

The one-loop calculation using direct $W$ (`one_loop.dat`) illustrates the radial sensitivity independently. With 12, 15, 21 and 42 momentum points at $T=0.01 E_F$, $\lambda_0$ at $r=0.25$ is 0.03854, 0.04128, 0.04143 and 0.04128. At $r=6$ it is 1.15133, 1.21588, 1.22068 and 1.22105. On the 12-point grid, changing the one-loop angular order from 24 to 64 gives 0.03853 and 1.15131 at those densities. At 20 external frequencies instead of 12, with 24 angles, these two values are 0.03813 and 1.14574. Extending the external cutoff from 30 to 60 at that order gives 0.03842 and 1.18331. These direct tests concern $\lambda_0$ alone.

The largest absolute difference between accelerated and uncompressed box entries in `direct_checks.dat` is $1.94\times10^{-6}$. The largest eigenpair residual is $6.7\times10^{-15}$. `validate.py` checks all three projections against independent symmetric differences of eigenvalues at correction strengths $\pm10^{-4}$. The largest discrepancies divided by $\lambda_0$ are $2.65\times10^{-9}$, $7.44\times10^{-9}$ and $1.54\times10^{-10}$ for the triangle, box and self-energy. The independent sign and angular tests in `verify_signs_and_limits.py` include a two-leg corner moment and a static-interaction check.

## 5. Revised eigenvalues and interpretation

### 5.1 Bare lines at $T=0.01 E_F$

These are the `fine`, `reg`, `g0` results with 48 polar nodes per box leg, $n_r=4$, $n_k=n_\omega=12$. The additional digits in the data allow direct numerical comparisons. $O$ denotes the absolute overlap of the two normalized symmetrized eigenvectors.

| $r$ | $\omega_p/E_F$ | $\lambda_0$ | $\delta\lambda_t$ | $\delta\lambda_c$ | $\delta\lambda_\Sigma$ | $\lambda_{\rm tr}$ | $D$ (%) | $R_V$ | $O$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.03 | 0.163 | 0.003339563 | −0.0001702311 | −0.0001595286 | +6.2134e−08 | 0.003022515 | 9.49 | 0.0987 | 0.998 |
| 0.10 | 0.297 | 0.01368506 | −0.001533585 | −0.001495862 | +1.4923e−06 | 0.01093508 | 20.09 | 0.2213 | 0.993 |
| 0.25 | 0.470 | 0.03853588 | −0.007409255 | −0.007744898 | +1.3076e−05 | 0.02602055 | 32.48 | 0.3929 | 0.975 |
| 0.50 | 0.665 | 0.08283273 | −0.02294087 | −0.02609465 | +3.5919e−05 | 0.04683131 | 43.46 | 0.5915 | 0.941 |
| 1 | 0.941 | 0.1760912 | −0.06623727 | −0.08592483 | −0.00020642 | 0.08119697 | 53.89 | 0.8653 | 0.880 |
| 2 | 1.330 | 0.3696028 | −0.1731944 | −0.2768257 | −0.0046454 | 0.1407944 | 61.91 | 1.2301 | 0.808 |
| 4 | 1.881 | 0.7618103 | −0.403213 | −0.8790101 | −0.04809 | 0.2481152 | 67.43 | 1.7463 | 0.763 |
| 6 | 2.304 | 1.150834 | −0.6215537 | −1.719937 | −0.16169 | 0.3408314 | 70.38 | 2.1751 | 0.727 |

At $r=2$ the projected sum is $-0.4547$, larger in magnitude than $\lambda_0=0.3696$. Adding it linearly would give $-0.0851$. Diagonalizing the truncated kernel gives 0.1408, with overlap 0.808. The two procedures already differ substantially here. At $r=2,4,6$ I treat the changes as diagnostics of sensitivity to the order of truncation. No control threshold is inferred between samples.

![One-loop and truncated eigenvalues, projected shifts, box convergence and a frequency slice](fig_plasmon_vc.png)

### 5.2 What changes in the kernel

The files `rpa2_test_vc.dat` and `rpa6_vc.dat` now show the same grid used above. Set $k=k'=k_\star=0.97741949$ and $\omega'=\pi T$ with the even projection. The table shows the first and last sampled frequencies.

| $r$ | $\omega/E_F$ | $V_1$ | $V_t$ | $V_c$ | $V_1+V_t+V_c$ |
|---:|---:|---:|---:|---:|---:|
| 2 | 0.03142 | 10.1380 | 10.1807 | 14.7480 | 35.0667 |
| 2 | 27.28253 | 76.5925 | −7.3636 | −0.3320 | 68.8969 |
| 6 | 0.03142 | 15.9776 | 32.4128 | 72.7339 | 121.1242 |
| 6 | 27.28253 | 228.6928 | −62.8641 | −2.2280 | 163.6006 |

The two vertex contributions increase the low-frequency repulsion at these entries. The high-frequency entries change in the opposite direction. This reduces the contrast between low and high frequencies on the sampled grid. Because $V_1$ and $V_t$ on this diagonal contain the product-integration weight, their ratio at two sampled frequencies is a grid diagnostic. It does not determine a continuum retardation parameter.

### 5.3 One-shot normal-state dressing

For comparison, `gw0` takes $G_{\rm ref}^{-1}=G_0^{-1}-\Sigma_1$ with zero-temperature exchange and the dynamic $G_0(W-v)$ contribution, subtracting $\operatorname{Re}\Sigma_1(\sqrt\mu,i\pi T)$ (`compute_sigma1`). This changes the reference eigenvector and the outer line in $\Sigma_2$. Internal lines in $\Lambda$ and the box remain bare. Here $Z_1=1-\operatorname{Im}\Sigma_1(\sqrt\mu,i\pi T)/(\pi T)$. The table uses the same `fine` grids.

| $r$ | $Z_1$ | $\lambda_0$ | $\delta\lambda_t$ | $\delta\lambda_c$ | $\delta\lambda_\Sigma$ | $\lambda_{\rm tr}$ | $D$ (%) | $R_V$ | $O$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 1.309 | 0.2686429 | −0.1263647 | −0.1898652 | −0.0015315 | 0.09997915 | 62.78 | 1.1828 | 0.796 |
| 4 | 1.571 | 0.449267 | −0.246845 | −0.4646261 | −0.0089806 | 0.14257 | 68.27 | 1.6036 | 0.720 |

The reductions in this table are measured against each dressed $\lambda_0$. They are a sensitivity test of the normal reference. No iteration to self-consistency was performed.

### 5.4 Temperature

The transition criterion for this linearized equation is $\lambda(T_c)=1$. At $r=6$, a direct one-loop test on the 12-momentum grid gives 1.0173 at $T/E_F=0.03$ and 0.9482 at 0.04 (`one_loop.dat`). For the matched base and warm runs ($n_c=24$), the pairs $(\lambda_0,\lambda_{\rm tr})$ at $0.01$ and $0.02$ are (1.1508, 0.3387) and (1.0937, 0.3186), with $R_V$ of 2.148 and 2.167. These fixed-temperature calculations do not bracket a crossing of the corrected eigenvalue. Extrapolating over many orders of magnitude from these points would have no controlled accuracy.

## 6. Limits and relevance to PC-001896

This addresses the requested leading vertex **kernel** calculation for one model channel. RPA screening, the parabolic band, fixed density in the free number equation and the bare-line reference are assumptions. Within this reference, $R_V\ll1$ is a useful small-shift check. Even a small sum need not bound the higher orders. A correction comparable to the leading eigenvalue warns against using the truncated result to predict a transition. The finite grid and cutoff tests above assess numerical sensitivity separately from that physical limitation.

I withdraw the previous quantitative $T_c$ extrapolation, proposed density threshold and frequency scaling. The additional single-pole, phonon, local-field and higher-angular-momentum examples have been removed from the results because the new vertex convergence tests cover only the RPA $s$ wave. No material parameters have been fitted or tested. Higher orders, corrections to the polarization, self-consistent normal and anomalous propagators, other gap symmetries, multiband first-principles matrix elements and comparisons to measured gaps or transition temperatures remain open. Cooperative exciton–phonon pairing and spin- and orbital-fluctuation kernels are outside this calculation.

## 7. Reproduction

Use a C++17 compiler (tested with `g++`), Bash, Python 3, NumPy, SciPy and Matplotlib. From the directory containing this file, run

```bash
bash run_suite.sh --quick
```

This replays the eigensystems in `kernels.npz`, recomputes independent on-shell points and compares the generated tables with the posted values. For the full calculation from the interaction, including the historical test and figure, run

```bash
bash run_suite.sh --full
```

`NUMERICS.md` gives the quadratures, archive layout and data columns. `revised.cpp` and `crossed.hpp` build the matrices. `analyze.py` assembles the archive and produces the tables, and `validate.py` checks the reported shifts against finite differences of eigenvalues. The standalone `plasmon_vc_v3.cpp` driver is retained for the old-grid comparison only. No downloaded data are required.
