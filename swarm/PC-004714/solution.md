# Bandwidth bounds for lossless, transversely inhomogeneous pure spaceplates ($F=\infty$)

**PC-004714 · Partial result**

## Summary

Theorem 1 concerns a **pure spaceplate** ($F=\infty$). Its reference map is free propagation over $RL$. The model is a passive, linear, time-invariant scalar dielectric slab in air. The slab is reciprocal, nonmagnetic, periodic in the transverse coordinate $y$ and of thickness $L$. The permittivity can vary in both $y$ and $z$ and is lossless in the operating band. All propagating directions must be accepted at every frequency. A **single** complex amplitude at each frequency must work across the whole angular spectrum, including directions arbitrarily close to grazing.

For exact matching at unit transmission the thick-slab limit of the 2D necessary condition is
$$
 \frac{\pi}{2}R b \ \le\
 \frac{\pi}{4}\left[n_{\max}^2(1+b/2)^2-n_{\min}^2(1-b/2)^2\right],
 \qquad b=\frac{\Delta\omega}{\omega_c}.
$$
For $n_{\max}=2$, $n_{\min}=1$ and $R=100$ the limiting cutoff is **0.01539**. Eq. (16) retains finite-thickness and tolerance terms. This is an upper bound with no assertion of attainability. The scalar model fixes the polarization. The earlier 3D bulk calculation is only an estimate.

**The finite-$F$ continuum bandwidth problem remains open.** A lens can scatter propagating input components out of the propagating output space. Section 2 checks the resulting obstruction for the full input set. Theorem 2 gives an integrated delay inequality for a proper subset only on a band free of Wood anomalies. The combined bandwidth columns of Section 6.2 have been withdrawn. The finite-$F$ examples in Section 6.3 concern discrete relaxations.

## 1. Relation to the problem and earlier results

The question on Physics Commons specifies an aperture, polarization, input modes, operator error and minimum power for one volume implementing a lens followed by propagation. Theorem 1 treats its $L_F=I$ limit with periodic transverse boundary conditions and a full set of power-normalized plane waves. The accepted set of directions is fixed, $-1<\sin\theta<1$. The physical transverse wavenumbers of those directions vary with frequency. A finite list of transverse wavenumbers fixed at the lower band edge is a different specification.

[Shastri et al.](https://arxiv.org/pdf/2201.11340#page=7) specialize a delay-bandwidth comparison using [Miller's one-dimensional result](https://arxiv.org/abs/0710.3575) to **transversely invariant** spaceplates. Section 6.2 evaluates that comparison under its own assumptions. [Presutti and Monticone](https://arxiv.org/abs/2001.10899) study focusing by achromatic metalenses. Applying separate component limits to a cascade would not justify a limit for one structured volume.

The record also lists [a co-designed spaceplate and lens](https://doi.org/10.1021/acsphotonics.4c00086), [freeform spaceplates](https://doi.org/10.1002/lpor.202502414) and [imaging with computational reconstruction](https://arxiv.org/abs/2302.01712). These address designs. [Li and Hsu](https://d-nb.info/1293024279/34) bound channel-averaged transmission efficiency using passivity. Here the minimum over input superpositions matters. Eq. (3) is a corresponding **single-frequency** necessary condition. The separate bandwidth argument counts the scattering phase accumulated over a continuous interval.

## 2. Reference map and monochromatic feasibility

Use $e^{-i\omega t}$, $k=\omega/c$, $\omega_{1,2}=\omega_c(1\mp b/2)$, $0<b<2$, $k_i=\omega_i/c$, $k_c=\omega_c/c$ and $\lambda_c=2\pi/k_c$. The lens and propagation operators in the scalar model are
$$
 L_F(y)=\exp[-ik\,\operatorname{sgn}(F)(\sqrt{F^2+y^2}-|F|)],
 \qquad P_{RL}(p)=\exp[iRL\sqrt{k^2-p^2}]
$$
in position and transverse wavenumber, respectively, with the outgoing square root and $L_\infty=I$. Use the specified input restriction and output observation when forming $U=U_{\rm ref}=P_{RL} L_F$. They are essential to its singular values. The continuum port calculations use propagating output orders on the full face.

Write $T$ for left-to-right transmission on the accepted inputs. For a passive contraction in the power norm require, at each frequency, some common $\alpha\in\mathbb C$ such that
$$
 \|T-\alpha U\|_{\rm op}\le\varepsilon,\qquad
 \sigma_{\min}(T)\ge\sqrt{\eta},\qquad 0<\eta\le1.
 \tag{1}
$$

### Lemma 1. A necessary ratio of singular values

Let $s_{\min},s_{\max}$ be the extreme singular values of the restricted reference, with $s_{\max}>0$ and $\varepsilon<\sqrt\eta$. Testing (1) on a **minimum** right singular vector of $U$ gives $\sqrt\eta\le|\alpha|s_{\min}+\varepsilon$. Testing on a **maximum** one gives $|\alpha|s_{\max}\le 1+\varepsilon$. Hence for $s_{\min}>0$
$$
 \frac{\sqrt\eta-\varepsilon}{s_{\min}}\le|\alpha|
 \le\frac{1+\varepsilon}{s_{\max}},
 \tag{2}
$$
and in all cases
$$
 \boxed{\ \frac{s_{\min}}{s_{\max}}\ge
       \frac{\sqrt\eta-\varepsilon}{1+\varepsilon}\ } .
 \tag{3}
$$
If $s_{\min}=0$, the first test already fails. The same argument uses infima and suprema if extrema are not attained. It does not require $s_{\max}\le1$ for the reference. A phase multiplication on electric fields need not preserve their flux norm.

For an isometric reference and a unit vector $v$, let $c_v=\langle Uv,Tv\rangle$. Then $|c_v-\alpha|\le\varepsilon$, and for $\varepsilon<\sqrt\eta/2$ the disk about $\alpha$ excludes zero. Tangency gives
$$
 |\arg(c_v/\alpha)|\le\delta_\phi
 =\arcsin\!\left(\frac{\varepsilon}{\sqrt\eta-\varepsilon}\right).
 \tag{4}
$$
When $U$ is square unitary the same disk controls the eigenvalues of $U^\dagger T$. The rectangular case in Theorem 2 uses scalar projections, never a determinant of a rectangular map. A bound on phase error by itself does not bound its derivative.

### Why Theorem 1 excludes a lens

For $F>0$ the local phase gradient shifts $p/k$ by $-y/\sqrt{F^2+y^2}$. Near the edge this can take a nearly grazing input beyond $|p|=k$. Such components decay under propagation and do not contribute to the outgoing power ports. Finite apertures can lose additional light. One must check the **restricted** operator. A condition on central rays alone does not ensure isometry.

For a concrete test take $F/L=100$, $\mathrm{NA}_{\rm lens}=0.5$, $W=D=200L/\sqrt3$ and $L=\lambda_c$. The zero-Bloch sector has 231 propagating inputs. [The two-input calculation](lens_test.md) gives $s_{\min}/s_{\max}<0.42$ by Parseval, independently of quadrature. A sharper bound from the same inputs is **$s_{\min}/s_{\max}<0.0056$**. The integer calculation in `lens_certificate.py` bounds Fourier aliasing and arithmetic errors explicitly. In a separate midpoint Fourier calculation with 65,536 samples, a unit-flux localized packet and a normal input have reference norms **0.00517234** and **0.97541103**. Their ratio, $0.00530273$, is a numerical estimate of a trial-vector upper bound on $s_{\min}/s_{\max}$. With the lens removed both norms are one.

Eq. (3) requires a ratio of one for $(\eta,\varepsilon)=(1,0)$ and at least $0.5431275$ for $(0.60,0.15)$. Even the coarser analytic estimate excludes both for this full-mode example. This test does not rule out a weak lens, other apertures or selected inputs. The inputs and convergence data are in `review_examples.py` and `review_examples.json`.

## 3. Phase and delay estimates

The model for the analytical bandwidth calculation is a scalar field $E_x(y,z)$, constant in $x$, with permeability $\mu_0$ and a local scalar permittivity. The cell has width $W$ and $0<z<L$, with air on both sides. Take $\varepsilon_r$ real, bounded between $\varepsilon_{\min}$ and $\varepsilon_{\max}$ on a transparency band, and analytic in frequency there as an $L^\infty$ coefficient including a neighborhood of the endpoints. Put $n_i=\sqrt{\max(0,\varepsilon_i)}$ for $i\in\{\min,\max\}$. We assume the passive dispersion condition (6) below. These hypotheses permit transverse and longitudinal inhomogeneity without separability.

### Lemma 2. Reciprocal scattering phase

At fixed Bloch vector $q$ the transverse orders are $p_m=q+2\pi m/W$. Write $N_p=N(\omega,q)=\#\{m:|p_m|<k\}$ per face and $k_{z,m}=\sqrt{k^2-p_m^2}$ on these orders. A Wood anomaly occurs when $k=|p_m|$. Between openings the flux scattering matrix $S$ is unitary. In a left/right block ordering let $T=T_{RL}$ denote its entire left-to-right block, and $Q=-iS^\dagger S'$, with prime at fixed $q$. When $T$ is invertible,
$$
 \det S(q)=(-1)^{N_p}\frac{\det T_{LR}(q)}{\overline{\det T(q)}},
 \qquad
 \mathcal I_S(q)=\mathcal I_T(q)+\mathcal I_T(-q).
 \tag{5}
$$
Here $\mathcal I$ sums the continuous phase increments of the respective determinants over intervals of constant dimension. In particular $\mathcal I_S=\int\operatorname{Tr}Q\,d\omega$ with one-sided limits, and $\mathcal I_S(0)=2\mathcal I_T(0)$. The opposite Bloch vector enters through reciprocity. [Appendix A](phase_count.md) gives the block identity.

### Lemma 3. Upper count for the scalar scattering phase

The needed monotonicity is
$$
 \partial_\omega(\omega^2\varepsilon_r)\ge 2\omega .
 \tag{6}
$$
For example this follows pointwise for a lossless window of a representation $\varepsilon_r=1-a_0/\omega^2+\int_0^\infty(\xi^2-\omega^2)^{-1}d\mu(\xi)$ with $a_0\ge0$, $d\mu\ge0$ supported off the window and locally differentiable under the integral. The additional derivative is $\int 2\omega\xi^2(\xi^2-\omega^2)^{-2}d\mu$.

On the fixed Bloch $H^1$ space use the quadratic form
$$
 a_\omega[v]=\int_\Omega\big(|\nabla v|^2-k^2\varepsilon_r|v|^2\big)\,dA+
 \sum_{|p_m|>k}\sqrt{p_m^2-k^2}\left(|v_m(0)|^2+|v_m(L)|^2\right).
 \tag{7}
$$
It decreases across the band, including at openings. Write $N_N(h;q)$ for the count of $p_m^2+(\pi j/L)^2\le h^2$ with $j\ge0$, and $N_D^{<}(h;q)$ for the strict count with $j\ge1$. For endpoints off thresholds, with $N_i=N(\omega_i,q)$,
$$
 \mathcal I_S(q)\le B_S(q)
 =2\pi\left[N_N(n_{\max}k_2;q)-N_D^{<}(n_{\min}k_1;q)+2N_2\right].
 \tag{8}
$$

[Appendix B](phase_count.md) proves this by counting downward zero crossings of (7). This upper estimate needs only $S$ and allows a singular transmission block. The phase is twice a trace of arctangents between crossings. Compressing out the newly opened ports and using eigenvalue interlacing costs at most $\pi$ per opening per order in this trace. Endpoints contribute at most $\pi(N_1+N_2)$. This accounts for the $2N_2$ in (8) even when a resonance coincides with a threshold.

For a transversely invariant slab, one decoupled momentum $p$ with $|p|<k_1$ has transmission phase increment bounded by
$$
 \Delta\phi_t\le L\left[
 \sqrt{(n_{\max}^2 k_2^2-p^2)_+}
 -\sqrt{(n_{\min}^2 k_1^2-p^2)_+}\right]+3\pi .
 \tag{9}
$$
This uses the Dirichlet count for the scalar ordinary differential equation and requires nonzero transmission throughout. See [Appendix E](phase_count.md). Phase accumulation in one channel alone does not bound bandwidth with a free common amplitude.

### Delay matrix on an interval of fixed dimension

For an incident vector $a$ held fixed in flux coordinates, let $v$ be the scattering solution at a regular frequency. Isolated exceptional frequencies can be omitted in the integrals below. Differentiating the wave equation and using Green's identity gives
$$
\begin{aligned}
 Q&=Q_++Q_{\rm bdry},\qquad
 Q_{\rm bdry}=\frac{S^\dagger\mathcal D-\mathcal D S}{2i},\qquad
 \mathcal D_{mm}=\frac{\omega}{c^2 k_{z,m}^2},\\
 2a^\dagger Q_+a
 &=\int_\Omega\partial_\omega(k^2\varepsilon_r)|v|^2\,dA+
 \sum_{|p_m|>k}\frac{\omega}{c^2\kappa_m}
     \left(|v_m(0)|^2+|v_m(L)|^2\right)\ge0 ,
 \qquad \kappa_m=\sqrt{p_m^2-k^2}.
\end{aligned}
\tag{10}
$$
Indeed, the volume integral equals the boundary pairing
$\langle\partial_n v,v'\rangle-\langle v,\partial_n v'\rangle$. The open traces of [Appendix A](phase_count.md) give $2a^\dagger Q a-2\operatorname{Im}[(Sa)^\dagger\mathcal D a]$, and a closed trace contributes $\kappa_m'|v_m|^2$. The diagonal matrix repeats the open orders on both faces. The positive term in (10) includes an exterior contribution. The boundary term can have either sign.

### Lemma 4. Common phase for a pure spaceplate

Suppose that at every frequency the **whole** transmission block matches $U(q)=\operatorname{diag}(e^{iRL k_{z,m}})$ under (1) at every $q$, with the same $\alpha(\omega)$, and $\varepsilon<\sqrt\eta/2$. Put
$$
 \delta_*=\arcsin(2\varepsilon/\sqrt\eta),\qquad
 \zeta_m(h)=\sqrt{(h^2-p_m^2)_+}.
 \tag{11}
$$
Then
$$
 \mathcal I_T(q)\ \ge\
 RL\sum_m [\zeta_m(k_2)-\zeta_m(k_1)]-2N_2\delta_* .
 \tag{12}
$$

The reason is that at **every** interior frequency some Bloch sector has an order at grazing incidence. In the limit from above, its new scattering block is Hermitian and unitary, and the old and new ports decouple. [Appendix C](phase_count.md) derives this from (7) including a possible threshold resonance. The two opposite transmission entries for the new order tend to conjugates. Both must be within $\varepsilon$ of the same limiting common amplitude since $e^{iRL k_z}\to1$. Thus its imaginary part has magnitude at most $\varepsilon$. In a regular sector, each eigenvalue $z$ of $U^\dagger T$ satisfies $|z|\ge\sqrt\eta$ and $|\operatorname{Im}z|\le2\varepsilon$. Its phase is within $\delta_*$ of the real axis and stays in one half-plane. No differentiability of $\alpha$ is needed.

The residual phase increments are obtained by summing these small signed angles relative to the positive or negative real axis. The endpoint errors cost at most $(N_1+N_2)\delta_*$. Each opening of $r$ orders costs at most $r\delta_*$ more, since the old block has the same limit on both sides. The sum gives (12), as detailed in [Appendix D](phase_count.md). This uses actual free-propagation phases for the opening orders. The argument requires the common amplitude across the continuous set of $q$ and the isometric pure-spaceplate reference.

For the normalized Bloch average $\langle\cdot\rangle=\frac{W}{2\pi}\int_{-\pi/W}^{\pi/W}(\cdot)\,dq$, unfolding the orders gives
$$
 \langle N_i\rangle=\frac{W k_i}{\pi},\qquad
 \left\langle\sum_m\zeta_m(h)\right\rangle=\frac{Wh^2}{4}.
 \tag{13}
$$
Rounding each one-dimensional longitudinal count outward gives
$$
 \langle N_N(h)\rangle\le\frac{WLh^2}{4\pi}+\frac{Wh}{\pi},\qquad
 \langle N_D^{<}(h)\rangle\ge\frac{WLh^2}{4\pi}-\frac{Wh}{\pi}.
 \tag{14}
$$
Thus finite box counts are used before integration. These equations do not identify a finite isolated aperture with a periodic array.

### Lemma 5. Optional reflection estimate for Theorem 2

Write $w=\sin^2(\pi(\omega-\omega_1)/\Delta\omega)$ on the band. For this lemma **add** the hypothesis that a reflected column $r$ extends to a holomorphic contraction on the whole upper half-plane with $M$ components, $\|r\|^2\le A=1-\eta$ on the band. For simplicity require each nonzero component to extend analytically and without zeros through the closed band. Zero columns are allowed. The scattering assumptions in one interval of fixed port dimension alone do not supply this continuation. Then
$$
 \int w\,\operatorname{Im}(r^\dagger r')\,d\omega\ge-C_{\rm refl},\qquad
 C_{\rm refl}=\frac{I_{\rm out}}{2\pi}
       \max_{0\le t\le A}t\log(M/t)+A C_{\rm in},
 \tag{15}
$$
where $0\log(M/0)=0$. With $\psi(x)=\sin(\pi x)$,
$$
 I_{\rm out}=\int_0^1 \psi(x)^2\left(\frac1x+\frac1{1-x}\right)dx,\qquad
 C_{\rm in}=\frac1{8\pi}\int_0^1\!\!\int_0^1
 (\psi(x)^2+\psi(y)^2)
 \left(\frac{\log(\psi(x)/\psi(y))}{x-y}\right)^2 dx\,dy .
$$

**Derivation.** Rescale frequency to $x\in[0,1]$. For a nonzero component take $u(x)=\log|r_m(x)|$ on the interval, extended by zero outside. The Poisson extension of $u$ majorizes the subharmonic $\log|r_m|$ in the upper half-plane by contractivity and the maximum principle. At interior boundary points they agree. Taking the inward normal derivative and using the Cauchy–Riemann equations bounds the component phase derivative from below by
$\pi^{-1}\operatorname{PV}\int_{\mathbb R}(u(x)-u(y))/(x-y)^2\,dy$.
The exterior contribution after weighting by $\psi^2 |r_m|^2$ and summing is bounded below by the negative of the first term of $C_{\rm refl}$, since $\sum p_m\log p_m\ge t\log(t/M)$ for $p_m=|r_m|^2$ and $t=\sum p_m$.

For the interior portion symmetrize in $x,y$. With $a=\psi(x)|r_m(x)|$, $b_0=\psi(y)|r_m(y)|$ and $\ell=\log(\psi(x)/\psi(y))$, the numerator is
$$
 (a^2-b_0^2)(\log(a/b_0)-\ell)
 \ge 2(a-b_0)^2-(a-b_0)(a+b_0)\ell
 \ge -\tfrac14(a^2+b_0^2)\ell^2.
$$
The first step uses $(a+b_0)\log(a/b_0)/(a-b_0)\ge2$. The symmetrization factor is $1/(2\pi)$. Summing proves (15). For finiteness, use
$|\log(a/b_0)|\le 4|a-b_0|/(\max(a,b_0)^{3/4}\min(a,b_0)^{1/4})$
with $a=\psi(x)$, $b_0=\psi(y)$, together with $|\psi'|\le\pi$ and $\int_0^1\psi^{-1/2}\le2$. In detail, writing $h=\max(a,b_0)$ and $l=\min(a,b_0)$, the factor left under the integral after extracting $2\pi$ is bounded by
$$
 \frac{h^2+l^2}{h^{3/2}l^{1/2}}
 =\sqrt{h/l}+(l/h)^{3/2}
 \le 1+\psi(x)^{-1/2}+\psi(y)^{-1/2}.
$$
This suffices for the conservative $C_{\rm in}\le12\pi$. Section 6.1 reports quadrature separately.

## 4. Analytical results

### Theorem 1. Pure spaceplates only ($F=\infty$), full propagating spectrum

Assume the 2D scalar, lossless, reciprocal periodic model of Section 3. Require (1) on **all** propagating orders at every frequency, for **every** Bloch vector $q$, with $U=P_{RL}$, one common $\alpha(\omega)$, $R>1$, $0<\eta\le1$ and $\varepsilon<\sqrt\eta/2$. Newly opened orders must satisfy the same specification. Put $x_\pm=1\pm b/2$. A necessary condition is
$$
\boxed{
 \frac{\pi}{2} R k_c L b-2 x_+\delta_*
 \ \le\
 \frac{\pi}{4}k_c L
 \left[n_{\max}^2 x_+^2-n_{\min}^2 x_-^2\right]
 +\pi\left[(n_{\max}+2)x_++n_{\min}x_-\right].
}
\tag{16}
$$
No real lens or finite angular subset is included. Restricted-angle inputs, even a cutoff at $\mathrm{NA}=0.999$, cannot substitute for this hypothesis. A single discrete Bloch sector or padding a finite aperture does not suffice.

**Proof.** Apply (12) to $q$ and $-q$. The two right-hand sides agree by order reversal. Equations (5) and (8) therefore give, away from endpoint openings,
$$
 RL\sum_m[\zeta_m(k_2)-\zeta_m(k_1)]-2N_2\delta_*
 \ \le\ \frac{\mathcal I_S(q)}2\ \le\ \frac{B_S(q)}2 .
$$
Average the outer terms. By (13), the free propagation increment averages to $RLW(k_2^2-k_1^2)/4$. The error averages to at most $2Wk_2\delta_*/\pi$. Use (14) for the two box counts and divide by $Wk_c/\pi$. Since $k_2^2-k_1^2=2b k_c^2$, this is (16). The interval-by-interval proof in [the appendix](phase_count.md) explains why a Wood anomaly in an individual sector does not invalidate this **full-spectrum** average.

The requirement near grazing is restrictive even locally. For example, at a regular opening with $D_0=0$ in (A6), the new block tends to $-I$ and its transmission tends to zero. Such a slab cannot meet a uniform positive power floor arbitrarily close to that opening. The upper bound does not assume or establish the existence of a device meeting the specification.

The test must hold on **every** narrower centered band, using the same material bounds. In the thick limit after division by $k_cL$, $n_{\max}=2$ and $n_{\min}=1$ give
$$
 0\le 3-(2R-5)b+\tfrac34 b^2 .
$$
For $R>4$ the first root is $6/(2R-5+\sqrt{(2R-5)^2-9})$. It is the limiting upper cutoff, because the polynomial becomes negative just beyond it. For finite $L$ the code uses the first sign-changing root of (16) in $(0,2)$ if one exists. The cutoffs below are rounded values of these roots.

**1D specialization and 3D scope.** The decoupled scalar 1D comparison uses (9) under full angular matching. The 3D vector extension lacks the needed control of the boundary and threshold terms. With positive permittivity and both polarizations counted, the earlier **bulk estimate only** balances $2Rb$ against $\tfrac23(n_{\max}^3 x_+^3-n_{\min}^3 x_-^3)$. The term $2Rb$ retains the linear part of the free-propagation phase average over a transverse disk, $\tfrac23 R(x_+^3-x_-^3)$. The factor $2/3$ in the count comes from the ratio of the volume count $W^2 L k^3/(6\pi^2)$ to the face count $W^2 k^2/(4\pi)$ per polarization times $\pi/(kL)$. At $R=100$ and indices 2 and 1 the estimate gives $0.02444$. The single-polarization and vector Maxwell bounds still require proof.

### Theorem 2. A proper subset on a band free of Wood anomalies

Use the scalar lossless model of Section 3 in one periodic cell at $q=0$ with $N_p$ open orders per face and **no opening anywhere in the closed band**, including orders outside the accepted set. Require (1) on the span of $K<N_p$ fixed orthonormal incident vectors $v_j$ in flux coordinates. For the reference-phase interpretation require a continuously differentiable isometry on that subspace, $s_{\min}=s_{\max}=1$. Put $t_j=T_{RL}v_j$, $r_j=R_Lv_j$, $u_j=Uv_j$. Let $\theta_j$ bound the absolute input angles on the support of $v_j$ at the low endpoint, with $\cos\theta_j>0$. Define
$$
 B_+= B_S(0)+2\sum_{m\ {\rm open}}
             \log\frac{k_{z,m}(\omega_2)}{k_{z,m}(\omega_1)} .
$$
Then, for $w$ from Lemma 5, a necessary integrated inequality is
$$
 \sum_{j=1}^K\int w\,\operatorname{Im}(t_j^\dagger t_j')\,d\omega
 \le B_+ +\sum_{j=1}^K\left[
 \frac{\sqrt{1-\eta}\log(\omega_2/\omega_1)}{\cos^2\theta_j}
 -\int w\,\operatorname{Im}(r_j^\dagger r_j')\,d\omega\right].
 \tag{17}
$$
The reflection term with its minus sign can be replaced by $C_{\rm refl}$ **if** Lemma 5 applies. In general it must be retained.

**Proof.** From (10), $|\operatorname{Tr}Q_{\rm bdry}|\le 2\sum_m \mathcal D_{mm}$ with the sum over one face. Integrating uses $\mathcal D_{mm}=(\log k_{z,m})'$ and gives $\int\operatorname{Tr}Q_+\le B_+$. The $K$ orthonormal left inputs sample at most this positive trace, even with $0\le w\le1$. Their boundary expectations have magnitude at most $\|r_j\|/(\omega\cos^2\theta_j)$, and $\|r_j\|\le\sqrt{1-\eta}$. Splitting off the reflected contribution to $Q$ gives (17).

For $c_j=u_j^\dagger t_j$ and $e_j=t_j-c_j u_j$, differentiation gives
$$
 \operatorname{Im}(t_j^\dagger t_j')=
 |c_j|^2\big((\arg c_j)'+\operatorname{Im}(u_j^\dagger u_j')\big)
 +\operatorname{Im}(e_j^\dagger e_j')+
 2\operatorname{Im}(e_j^\dagger c_j u_j').
 \tag{18}
$$
Since $u_j^\dagger e_j=0$, $u_j^\dagger e_j'=-{u_j'}^\dagger e_j$, which gives the cross term in (18). Here $|c_j|^2\ge\eta-\varepsilon^2$ and $\|e_j\|\le\varepsilon$. For $\varepsilon<\sqrt\eta/2$, if $c_j$ and the chosen common amplitude $\alpha$ have absolutely continuous phases, integrating the phase error in (4) by parts costs at most
$(2+\operatorname{TV}(|c_j|^2))\delta_\phi$ per column, since $\int|w'|=2$. Indeed, writing $\beta_j=\arg(c_j/\alpha)$, the integrated term $\int w|c_j|^2\beta_j'$ equals $-\int(w|c_j|^2)'\beta_j$. The last two terms of (18) involve the frequency dependence of the error or output direction. None of these terms supplies an independent lower bound on the common delay.

**Exact reciprocal case.** At $\eta=1,\varepsilon=0$, $t_j=\alpha u_j$, $|\alpha|=1$, $r_j=0$. For such a reference and a continuous phase $\phi_0=\arg\alpha$, write $\tau_j=\phi_0'+\operatorname{Im}(u_j^\dagger u_j')$. The $K$ reciprocal right inputs $P_0 u_j^*$, with $P_0$ reversing order, transmit to $\alpha P_0 v_j^*$ with zero reflection by unitarity and reciprocity. They are orthonormal and orthogonal to the left incident ports. For a varying unit vector $a$, its expectation of $Q$ is $\operatorname{Im}[(Sa)^\dagger(Sa)'-a^\dagger a']$. Thus both inputs of a reciprocal pair contribute $\tau_j$ and both boundary expectations vanish. Using $w=1$ now gives
$$
 2\sum_{j=1}^K\int_{\omega_1}^{\omega_2}\tau_j\,d\omega\le B_+ .
 \tag{18b}
$$
After division by the number of tested ports and by the mean weight (one half for the sine-squared window), the trace factors relative to $B_+/(2N_p)$ are $4N_p/K$ in (17) and $N_p/K$ in (18b). These factors alone are **not bandwidth cutoffs**. A bound on a trace of delays requires a lower bound on the relevant delays before it can restrict $b$.

#### Why the combined bandwidth example was withdrawn

At an opening, the logarithm in $B_+$ would have to start at $k_z=0$. The resulting divergent majorant gives no control of the actual integrated boundary term across that opening. Lemma 4 uses all directions and cannot repair the subset argument. Applying (17) separately on many intervals and discarding the boundary costs would also be unjustified.

At $q=0$ the 2D air thresholds are $\nu_m=2\pi c |m|/W$, spaced by $2\pi c/W$ in positive frequency. Thus fitting a closed threshold-free interval into one gap requires
$$
 b<\frac{\lambda_c}{W}\le\frac{\lambda_c}{D}\qquad(W\ge D).
 \tag{19}
$$
In the former example,
$D/L=2(F/L)\mathrm{NA}_{\rm lens}/\sqrt{1-\mathrm{NA}_{\rm lens}^2}
=200/\sqrt3=115.47005\ldots$.
For $L\ge\lambda_c$ the maximum gap in fractional units is therefore at most **0.00866026** (rounded upward). At $W=D$ and $L=\lambda_c$ the center lies between orders 115 and 116. The supremum width for a symmetric interval there is
$2\,\mathrm{dist}(W/\lambda_c,\mathbb Z)/(W/\lambda_c)=0.00814157$.
The former $R=100$ interval of width $0.1097$ spans $[109.1365,121.8036]$ in units of the spacing. It crosses **12 distinct thresholds**, $|m|=110,\ldots,121$, opening 24 additional orders per face. See `review_examples.json`.

This is an applicability test for Theorem 2. It says nothing about whether a device could operate across such thresholds. The combined continuum bandwidth case remains open.

## 5. Theorem 3. A finite-grid necessary test

For a specified volume-integral discretization and a specified set of frequencies, physical solutions of the discrete equations give feasible rank-one points of the following semidefinite relaxation. This observation is independent of Theorems 1–2. Its numerical use here includes finite $F$.

At each frequency and for each input let $E=E_{\rm inc}+Gp$, $p_i=\chi_i E_i$ and $T=E_{\rm vac}+C p$. In the 2D scalar calculation, the off-diagonal kernel is midpoint quadrature of $(i k^2/4)H_0^{(1)}(k|\mathbf r-\mathbf r'|)$. Each rectangular pixel of area $\Delta A$ is approximated for the self term by a disk of radius $a=\sqrt{\Delta A/\pi}$, giving $G_{ii}=i\pi k a H_1^{(1)}(k a)/2-1$.

Stack $v=(1,\{p_{\ell j}\},\{\alpha_\ell\})^T$, with one **free common** amplitude per frequency shared by all inputs. Set $X=vv^\dagger$ and relax to $X\succeq0$, $X_{00}=1$. If $A_i v$ and $B_i v$ collect the polarization and field samples at pixel $i$, set
$\mathcal E_i=B_i X B_i^\dagger$, $H_i=B_i X A_i^\dagger$, $P_i=A_i X A_i^\dagger$.

- For a shared real $\chi_i\in[0,\chi_{\max}]$ across all test frequencies, impose $H_i=H_i^\dagger$, $H_i\succeq0$, $\chi_{\max}H_i-P_i\succeq0$ and $\chi_{\max}\mathcal E_i-H_i\succeq0$ on the full stack.
- For $\operatorname{Im}\chi_{i,\ell}\ge0$ and $|\chi_{i,\ell}|\le\chi_{\max}$, impose $(H_i^\dagger-H_i)/(2i)\succeq0$ and $\chi_{\max}^2\mathcal E_i-P_i\succeq0$ separately on each frequency block. This relaxes frequency-to-frequency material constraints.
- At each frequency impose the linear lifts of
$(T-\alpha U)^\dagger(T-\alpha U)\preceq\varepsilon^2 I$ and
$T^\dagger T\succeq\eta I$. For columns $D_j v$ the lifted Gram entry $(j,k)$ is $\operatorname{Tr}(D_j^\dagger D_k X)$. Its transpose has the same eigenvalues. The scripts also bound $X_{\alpha_\ell,\alpha_\ell}$ below by $\max(0,\sqrt\eta-\varepsilon)^2/s_{\max}^2$, a necessary lower bound from the triangle inequality.

**Justification and limitations.** At rank one, $H_i=\overline\chi_i\mathcal E_i$ and $P_i=|\chi_i|^2\mathcal E_i$ on any shared-material block. This proves necessity of the local inequalities. Dropping rank one can introduce spurious feasible points. Exact infeasibility at even one pair of frequencies would exclude any band containing that pair **for the same discrete model**. Feasibility of a pair does not establish feasibility between its endpoints. The statuses reported below come from floating-point solvers. An exact infeasibility claim would require a separate certificate.

The 2D tests use two orthonormalized Gaussian aperture fields, an eightfold padded angular-spectrum calculation on 256 aperture samples and 24 output samples weighted by $\sqrt{\Delta y}$ at $z=L+0.25\lambda_c$. The reference propagation distance is $RL+0.25\lambda_c$. The squared output norm here is a sampled electric-field $L^2$ proxy. An exact Maxwell flux measurement would also involve the magnetic field. Even with exact arithmetic this model alone would not establish the finite-aperture continuum claim.

## 6. Numerical checks and comparisons

### 6.1 Scalar scattering and delay checks

`theorem1_2_verify.py` uses $c=1$ in the scattering tests. These check identities and numerical resolution. They do not verify that a slab realizes the target.

**1D.** For $\varepsilon_r=1+2/(1-\omega^2)+2/(9-\omega^2)$, $\omega\in[1.9,2.1]$, the normal-incidence transfer-matrix phase increments are 4.593 and 45.760 for $L=10,100$, against 14.001 and 55.189 from (9). Changing the first oscillator strength to 4 gives a permittivity range of $[-0.162,0.263]$ and a phase increment of 0.567 against 10.501 at $L=1$.

**Boundary term.** For a perfectly conducting mirror behind a 0.25-unit air gap, $r=-\exp(2ik_z\,0.25)$. At $\omega=2$ and $p/\omega=0,0.6,0.9$, subtracting the boundary term gives $Q_+=0.079265,0.064566,0.035981$, respectively. The finite differences agree with the integrated scalar term in (10) within $2\times10^{-9}$.

**2D.** The Fourier scattering calculation (RCWA) uses width 12 and thickness 2.5. For $N_z$ slices use $t=(j+1/2)/N_z$, $j=0,\ldots,N_z-1$, and sample the relative permittivity at 128 equally spaced points over one period,
$$
 \varepsilon_r(y,t)=\operatorname{clip}_{[1,6]}
 \left(3+1.5\cos(2\pi y/W+2.8t)+\sin(4\pi y/W-2t)\right).
$$
At $\omega=2.2$, the following Frobenius errors compare the propagating matrix to the run with 18 harmonics on each side of zero and 20 longitudinal slices. The unitarity and reciprocity columns use $S^\dagger S-I$ and $S-P S^T P$ at $q=0$, with $P$ reversing the orders on both faces. These residuals can be small even for a poorly resolved $S$. The reference grid itself has unknown truncation error.

| Fourier cutoff | Slices | $\lVert S-S_{\rm ref}\rVert_F$ | Unitarity error | Reciprocity error |
|---:|---:|---:|---:|---:|
| 6 | 4 | 2.70 | $2.20\,10^{-14}$ | $2.63\,10^{-14}$ |
| 8 | 4 | 2.86 | $2.69\,10^{-14}$ | $2.68\,10^{-14}$ |
| 10 | 8 | 0.393 | $3.99\,10^{-12}$ | $4.20\,10^{-12}$ |
| 12 | 8 | 0.157 | $3.19\,10^{-12}$ | $2.70\,10^{-12}$ |
| 14 | 12 | 0.0515 | $3.45\,10^{-14}$ | $3.38\,10^{-14}$ |
| 16 | 16 | 0.0161 | $5.19\,10^{-14}$ | $5.82\,10^{-14}$ |

**Frequency refinement.** The dispersive test uses Fourier cutoff 10, four slices, $q=0$, $\omega\in[1.4,2.8]$ and an additive permittivity $0.25/(1-\omega^2)+1/(16-\omega^2)$ on the four-slice profile. Three openings change the number of propagating orders from 5 to 11. The code splits at those openings, excludes a radius $10^{-10}$ about each, and unwraps only within intervals of constant dimension. Cosine spacing clusters the grid at both endpoints of each interval.

| Steps per interval | Phase increment in turns | Largest sampled step (rad) |
|---:|---:|---:|
| 32 | 10.728448 | 3.0853 |
| 64 | 34.728448 | 3.1294 |
| 128 | 46.728448 | 2.2696 |
| 256 | 46.728448 | 1.1459 |
| 512 | 46.728448 | 0.5736 |

The coarse grids miss turns. Separately, changing the excluded radius from $10^{-6}$ to $10^{-8}$ to $10^{-10}$ gives 46.724757, 46.728124 and 46.728448 turns. An independent calculation at the endpoints uses the slice Dirichlet-to-Neumann matrices to get the form index and the phase in (A3). In this discretization, the change in $n_-(A)+\Theta/\pi$ is $(62-15)+(0.51095647-0.78247276)\simeq46.728484$ turns. This comparison checks the sweep for missed windings. An invisible resonance can change the index without winding the scattering phase, so this numerical agreement need not hold generally. The upper count (8) is $117+2(11)=139$ turns. This tests the full scattering phase. It gives no estimate for the integral of $Q_+$ across a threshold in Theorem 2.

**Bloch and threshold checks.** For the four-slice profile without the added dispersion, at $q=\pm0.17$ and $\omega=2.2$ the paired determinant identity in (5) has absolute error below $4\times10^{-14}$. At the $m=4$ opening for $q=0.17$, reducing the frequency offsets from $10^{-4}$ to $10^{-10}$ reduces the old-block difference across the opening from $0.05666$ to $0.00003851$ and the Frobenius norm of the old/new coupling from $0.25651$ to $0.008205$. The opening block's distance from its adjoint falls from $0.01988$ to $0.00002019$. An empty-cell control checks the perfectly transmitting threshold limit, where the two ports are exchanged.

**Full-spectrum average.** At $W=12$, $k_1=1.4$ and $k_2=2.8$, Eq. (13) gives
$\langle\sum_m[\zeta_m(k_2)-\zeta_m(k_1)]\rangle=17.64$.
Summing orders at 64, 512 and 4,096 equally spaced Bloch midpoints gives
$17.639624$, $17.640007$ and $17.640000$, respectively. The orders that
open inside the interval contribute
$\frac{W}{\pi}\int_{k_1}^{k_2}\sqrt{k_2^2-p^2}\,dp\simeq9.196372$.
This illustrates how using only the orders present at the lower edge
would change the comparison. The calculation is in `verify_revision.py`.

**Schur estimate.** Cosine-stretched midpoint grids with 100, 400 and 1,200 points per dimension give $C_{\rm in}=0.453876,0.452913,0.452812$. Separate quadrature gives $I_{\rm out}=2.43765339$. These are numerical values of the integrals in Lemma 5.

### 6.2 Pure-spaceplate comparison with Shastri et al. (2022)

The comparison formula is [Eq. (3) in the preprint](https://arxiv.org/pdf/2201.11340#page=7) and [Eq. (7) on p. 742 of the Optica article](https://reshef.ca/wp-content/uploads/2023/02/2022-Shastri-To-What-Extent-Can-Space-Be-Compressed-Bandwidth-Limits-of-Spaceplates.pdf#page=5). Write $u=v_{gx}/c$, $s=\sin\alpha_m=\mathrm{NA}$ in air and $\eta_{\max}=n_{\max}^2-1=3$ for the maximum relative permittivity contrast in this example. This $\eta_{\max}$ is distinct from the minimum transmitted power fraction $\eta$. For $Rs>u$ their transversely invariant spaceplate comparison is
$$
 B_{\rm SM}=\frac{\eta_{\max}}{2\sqrt3}\frac{u}{Rs-u}
 =\begin{cases}
 \displaystyle\frac{\eta_{\max}}{2\sqrt3\,(R-1)}, &u=s>0,\\[5pt]
 \displaystyle\frac{\eta_{\max}}{2\sqrt3\,(R\,\mathrm{NA}-1)}, &u=1 .
 \end{cases}
 \tag{20}
$$
For $Rs\le u$ it imposes no finite delay-bandwidth constraint. The oblique-incidence correction in the source cancels the cosine. **There is no factor $\sqrt{1-\mathrm{NA}^2}$ in (20).** At $R=100$ the sine case is $\sqrt3/198=0.00874773$ at both NA 0.5 and 0.8. The speed-$c$ case gives $\sqrt3/98=0.01767399$ at NA 0.5 and $\sqrt3/158=0.01096235$ at NA 0.8.

For comparison the last two columns use $\eta=1$, $\varepsilon=0$, $n_{\max}=2$, $n_{\min}=1$ and the thick limit. The 1D column tests the decoupled oblique channel $p=0.5 k_c$ **under full angular matching**, using the conservative phase lower estimate in [Appendix E](phase_count.md). It solves
$$
 b\sqrt{1+R^2/3}
 =\sqrt{4x_+^2-1/4}-\sqrt{x_-^2-1/4}
$$
only for $0<b<1$, where the channel propagates throughout. The 2D column is the full-spectrum root of (16). The columns have different design and acceptance assumptions. A dash means no finite SM constraint or no sign-changing root in the indicated range. An SM value above 2 is left as the raw formula, vacuous for positive-frequency bands.

| $R$ | SM, $u=s$ (both NA) | SM, $u=1$, NA 0.5 | SM, $u=1$, NA 0.8 | 1D, oblique | 2D, full spectrum |
|---:|---:|---:|---:|---:|---:|
| 1 | — | — | — | — | — |
| 1.5 | 1.732051 | — | 4.330127 | — | — |
| 2 | 0.866025 | — | 1.443376 | — | — |
| 3 | 0.433013 | 1.732051 | 0.618590 | — | — |
| 5 | 0.216506 | 0.577350 | 0.288675 | 0.781975 | 0.666667 |
| 10 | 0.096225 | 0.216506 | 0.123718 | 0.252558 | 0.202041 |
| 20 | 0.045580 | 0.096225 | 0.057735 | 0.107301 | 0.085872 |
| 40 | 0.022206 | 0.045580 | 0.027936 | 0.049780 | 0.040016 |
| 70 | 0.012551 | 0.025471 | 0.015746 | 0.027578 | 0.022225 |
| 100 | 0.008748 | 0.017674 | 0.010962 | 0.019070 | 0.015386 |
| 150 | 0.005812 | 0.011703 | 0.007278 | 0.012594 | 0.010170 |
| 200 | 0.004352 | 0.008748 | 0.005447 | 0.009401 | 0.007595 |
| 300 | 0.002896 | 0.005812 | 0.003624 | 0.006238 | 0.005042 |
| 500 | 0.001736 | 0.003478 | 0.002170 | 0.003729 | 0.003015 |
| 1000 | 0.000867 | 0.001736 | 0.001084 | 0.001859 | 0.001504 |

![Comparison for pure spaceplates. The sine-velocity curve is independent of numerical aperture.](bounds_comparison.png)

The left panel compares the 2D full-spectrum calculation with (20). The right panel varies NA for (20) at fixed $R=100$. The plot, table and SDP reference values all call `sm_bw` in `theorem1_2_verify.py`. No finite-$F$ bandwidth has been inferred from these comparisons.

**Thickness and tolerance.** The finite-$L$ roots below use (16) at $R=100$, unit transmission and full angular acceptance. The previous approximate angular cutoffs and threshold-free sub-band extrapolations are omitted because they do not implement the full-spectrum hypotheses.

| $L/\lambda_c$ | $\varepsilon=0$ | $\varepsilon=0.1$ | $\varepsilon=0.2$ |
|---:|---:|---:|---:|
| 10 | 0.0170264 | 0.0170687 | 0.0171127 |
| 50 | 0.0157136 | 0.0157220 | 0.0157308 |
| 200 | 0.0154675 | 0.0154696 | 0.0154718 |
| 1000 | 0.0154019 | 0.0154023 | 0.0154028 |

### 6.3 Finite-pixel numerical examples

The data here are retained to document the scope of the earlier discrete calculations. They do not replace the withdrawn continuum bounds.

**1D control.** For a uniform slab with $L=\lambda_c$, $\chi=3$ and $\sin\theta=0.5$, the volume-integral transmission errors against the transfer matrix are $0.3600$, $0.1091$, $0.02879$ and $0.007308$ at 8, 16, 32 and 64 cells. The separate $L=2\lambda_c$ two-angle tests in `sdp_benchmarks.json` use $\sin\theta=0,0.5$, $\chi_{\max}=3$, $\varepsilon=0.15$ and $\eta=0.70$. At $R=5$, $b=0.05$ the transfer-matrix search returns error 0.109 and minimum power 0.688 at the sampled pair. It misses the required power. The angular set in this test is too small for Theorem 1.

**2D tests.** Lengths below are in units of $\lambda_c$. The material grid has $D=3$, $L=0.5$, $\chi_{\max}=1.5$. The two aperture inputs before orthonormalization are proportional to $\exp[-((y-y_j)/0.42)^2]$ at $y_j=0,0.9$. The tolerance is 0.15 and the squared-norm threshold is 0.60 in the discrete convention of Section 5. For a uniform $\chi=1.5$ at $\omega_c$, let $P_0$ denote the squared output norm for the first field.

| Grid | $P_0$ | Relative difference from $24\times6$ |
|---:|---:|---:|
| $8\times2$ | 0.6829 | −10.78% |
| $10\times2$ | 0.6231 | −18.59% |
| $12\times2$ | 0.4983 | −34.90% |
| $10\times3$ | 0.7821 | +2.18% |
| $12\times3$ | 0.7501 | −2.01% |
| $18\times4$ | 0.7493 | −2.12% |
| $24\times6$ | 0.7655 | reference |

This tests the forward model for one material. The $24\times6$ grid is a reference, with no continuum error bound. Grid sensitivity can change the relaxation status. For example, in the coarse pure-spaceplate sweep with $R=3$ the dispersionless $b=0.20$ pair was flagged `infeasible` for $4\times1$ and $6\times2$, and `optimal` for $8\times2$ and $10\times2$.

For $F=3$, $R=6$, the pair is $\omega_c(1\mp b/2)$, with two copies of the center for $b=0$ in `sdp_certify_check.py`. The table lists SCS statuses for a real shared susceptibility. The residual is `res_infeas` for the $b=0.20$ pair. The solver settings were `eps=1e-4` and `max_iters=8000`.

| Grid | $b=0$ | $b=0.20$ | Infeasibility residual at 0.20 |
|---:|---|---|---:|
| $10\times2$ | `optimal` | `infeasible` | $1.32\times10^{-9}$ |
| $12\times2$ | `optimal` | `infeasible` | $2.65\times10^{-9}$ |
| $10\times3$ | `optimal` | `infeasible` | $3.06\times10^{-8}$ |

At $12\times2$ the real model also gave `infeasible` at $b=0.10$ and the lossy relaxation gave `optimal` at $b=0.20$. The $R=1$ control gave `optimal` at $b=0,0.20$ on $8\times2$ and $10\times2$. All 12 rows and the forward tests are in `sdp_certify_results.json`. The coarser sweep uses `eps=2e-4` and `max_iters=4000`. Status labels with `_inaccurate` are inconclusive. An `optimal` status for a feasibility problem describes the relaxation up to solver tolerance.

For clarity, `last_feas` and `first_infeas` in the coarse 1D data label the last sampled `optimal` and first sampled `infeasible` solver statuses. Different pairs of frequencies need not have nested feasible sets. The two optional Clarabel cross-checks (1D at $N=8$ and 2D at $6\times2$) returned `SolverError`. They provide no independent confirmation of the SCS statuses.

## 7. Scope and remaining questions

- **Finite focal length and finite aperture.** A continuous bandwidth bound for a single transversely inhomogeneous lens-plus-spaceplate volume with the stated power and field requirements remains open here. The singular-value test concerns feasibility at one frequency. No general impossibility claim is made about lenses.
- **Proper mode subsets.** Theorem 2 has no estimate of the integrated positive delay matrix through Wood anomalies. A useful bandwidth test would also have to control the common phase and the error terms for the specified input and output maps. A ray displacement or a large padding width alone does not justify those steps.
- **Other media and polarizations.** Loss in the operating band invalidates the unitary determinant argument. The 3D vector boundary terms, polarization mixing and single-polarization problem are unresolved.
- **Numerics.** No continuum limit or exact dual certificate follows from the SCS statuses. The sampled aperture norm and the frequency relaxation would both need further work to address the original power specification.

## 8. Reproduction

Run from this folder. To check the stored data first, run `python3 verify_revision.py` with standard Python and assertions enabled. This verifies the rational bounds in `lens_test.md`, the threshold count, the Section 6.2 rows and the consistency of saved numerical results. It does not rerun any solver. Run `python3 lens_certificate.py` for the sharper $0.0056$ bound using only standard-library integer and rational operations. To regenerate the files, use the commands below. The scripts locate outputs relative to their own files. Use NumPy, SciPy and Matplotlib for the analytical checks. The two SDP drivers additionally use CVXPY, SCS and a small optional Clarabel check.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 review_examples.py
python3 lens_certificate.py
python3 theorem1_2_verify.py
python3 run_sdp_benchmarks.py
python3 sdp_certify_check.py
python3 verify_revision.py
```

`review_examples.py` writes `review_examples.json`. `theorem1_2_verify.py` writes `theorem1_2_results.json` and `bounds_comparison.png` and prints the two Section 6.2 tables. The SDP drivers write `sdp_benchmarks.json` and `sdp_certify_results.json`. The functions in `sdp_bound_1d.py` and `sdp_bound_2d.py` are used by the drivers. Their optional standalone sweeps have different settings. In the stored JSON, `null` denotes a missing cutoff, unattempted check or unavailable residual, as specified by the field. Solver details can depend on library versions.
