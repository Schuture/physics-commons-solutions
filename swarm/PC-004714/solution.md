# Bandwidth bounds for lossless, non-diffracting 2D periodic pure spaceplates at $\mathrm{NA}<1$ ($F=\infty$)

**PC-004714 · Partial result**

## Summary

Theorem 1 concerns a **pure spaceplate** ($F=\infty$, $R>1$) operating at a strictly sub-grazing numerical aperture $0<\mathrm{NA}<1$. The model is a passive, linear, time-invariant scalar ($E_x$) dielectric slab in air, reciprocal, nonmagnetic, of thickness $L$, and periodic in the transverse coordinate $y$ with non-diffracting period $W\le\lambda_2/(1+\mathrm{NA})$ (including arbitrary $y$-independent 1D slabs as $W\to0$). The permittivity $\varepsilon_r(y,z,\omega)$ may vary arbitrarily in both $y$ and $z$ inside each unit cell and is real, bounded, and lossless on the operating band $[\omega_1,\omega_2]$, satisfying the passive dispersion conditions (6). The target $U=P_{RL}$ is required only on the accepted cone $|\sin\theta|\le\mathrm{NA}<1$, with a common complex amplitude $\alpha(\omega)$, minimum transmitted power fraction $\eta\in(0,1]$, and operator-norm tolerance $\varepsilon<\sqrt\eta/2$.

Unlike the earlier all-angle specification up to grazing ($\mathrm{NA}=1$), which Proposition 1 below proves is **empty** for every passive causal slab whenever its bound is nontrivial, the revised Theorem 1 is **non-vacuous**: Section 6.2.1 exhibits explicit lossless passive 1D multilayer and genuinely 2D $(y,z)$-inhomogeneous subwavelength periodic dielectric slabs ($\varepsilon_r\in[1,4]$) meeting all hypotheses on nonempty continuous bands, including cases where the finite-$L$ bound itself yields a finite nontrivial cutoff ($b_{\max}\approx0.20$).

For 1D slabs and deeply subwavelength 2D periodic slabs ($W\le\lambda_2/(n_{\max}+\mathrm{NA})$), the thick-slab limit ($L/\lambda_c\to\infty$, any $\eta\in(0,1]$ and $\varepsilon<\sqrt\eta/2$) of Theorem 1 is the closed-form necessary condition
$$
 R\,\mathrm{NA}\,x_-\log\!\left(\frac{x_++\sqrt{x_+^2-\mathrm{NA}^2 x_-^2}}{x_-(1+\sqrt{1-\mathrm{NA}^2})}\right)
 \ \le\
 \sqrt{n_{\max}^2 x_+^2-\mathrm{NA}^2 x_-^2}
 -\sqrt{(n_{\min}^2-\mathrm{NA}^2)_+}\,x_-,
 \qquad x_\pm=1\pm\frac{b}{2}.
$$
At $n_{\max}=2$, $n_{\min}=1$ and $R=100$, this gives **$b\le0.019298$** at $\mathrm{NA}=0.5$ ($b\le0.050601$ at $W=0.60\lambda_c$) and **$b\le0.009482$** at $\mathrm{NA}=0.8$ (tighter than Shastri et al.'s speed-$c$ comparison $0.010962$). Eq. (16) retains all finite-thickness, period, and tolerance terms.

**What remains open.** The continuum bandwidth problem for a combined finite-$F$ lens and spaceplate remains open (Section 2 checks the monochromatic full-mode obstruction; Section 4 notes the Wood-anomaly spacing obstruction for Theorem 2). Diffracting multi-order periodic pure spaceplates ($W>\lambda_2/(1+\mathrm{NA})$) across Wood anomalies, proper mode subsets across Wood anomalies, finite isolated apertures, lossy materials in the operating band, and 3D vector Maxwell / single-polarization bounds all remain open. The earlier 3D bulk number ($0.02444$) has been dropped because the 3D boundary and threshold terms are unproved.

## 1. Relation to the problem and earlier results

The Physics Commons problem specifies an aperture, polarization, accepted input modes, operator-norm error, and minimum transmitted power for one volumetric slab implementing a lens of focal length $F$ followed by free propagation over $RL$ ($R>1$). Theorem 1 treats the pure-spaceplate limit ($L_F=I$, $F=\infty$) in a scalar 2D periodic non-diffracting model ($W\le\lambda_2/(1+\mathrm{NA})$) on the fixed angular cone $|\sin\theta|\le\mathrm{NA}<1$, without requiring grazing incidence.

[Shastri et al.](https://arxiv.org/pdf/2201.11340#page=7) derive a delay-bandwidth comparison for **transversely invariant** (1D) spaceplates using [Miller's one-dimensional result](https://arxiv.org/abs/0710.3575). Section 6.2 evaluates their published equation (20) alongside our revised Theorem 1, which permits arbitrary transverse and longitudinal inhomogeneity inside the subwavelength unit cell and requires no heuristic slot-count assumptions. [Presutti and Monticone](https://arxiv.org/abs/2001.10899) study focusing by achromatic metalenses; separate component limits do not bound a single volumetric device.

The platform record also notes [a co-designed spaceplate and lens](https://doi.org/10.1021/acsphotonics.4c00086), [freeform spaceplates](https://doi.org/10.1002/lpor.202502414), and [nanophotonic computational imaging](https://arxiv.org/abs/2302.01712), which address designs, and [Li and Hsu](https://d-nb.info/1293024279/34), who bound single-frequency channel-averaged efficiency from passivity. Here Eq. (3) is a monochromatic necessary condition on the minimum over input superpositions, while Theorem 1 bounds continuous fractional bandwidth via a 2D space-time delay-shift divergence identity coupled with the spectral phase count.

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

### Why full-mode matching excludes a strong lens

For $F>0$ the local phase gradient shifts $p/k$ by $-y/\sqrt{F^2+y^2}$. Near the edge this can take a nearly grazing input beyond $|p|=k$. Such components decay under propagation and do not contribute to the outgoing power ports. Finite apertures can lose additional light. One must check the **restricted** operator. A condition on central rays alone does not ensure isometry.

For a concrete test take $F/L=100$, $\mathrm{NA}_{\rm lens}=0.5$, $W=D=200L/\sqrt3$ and $L=\lambda_c$. The zero-Bloch sector has 231 propagating inputs. [The two-input calculation](lens_test.md) gives $s_{\min}/s_{\max}<0.42$ by Parseval, independently of quadrature. A sharper bound from the same inputs is **$s_{\min}/s_{\max}<0.0056$**. The integer calculation in `lens_certificate.py` bounds Fourier aliasing and arithmetic errors explicitly. In a separate midpoint Fourier calculation with 65,536 samples, a unit-flux localized packet and a normal input have reference norms **0.00517234** and **0.97541103**. Their ratio, $0.00530273$, is a numerical estimate of a trial-vector upper bound on $s_{\min}/s_{\max}$. With the lens removed both norms are one.

Eq. (3) requires a ratio of one for $(\eta,\varepsilon)=(1,0)$ and at least $0.5431275$ for $(0.60,0.15)$. Even the coarser analytic estimate excludes both for this full-mode example. This test does not rule out a weak lens, other apertures or selected inputs. The inputs and convergence data are in `review_examples.py` and `review_examples.json`.

## 3. Phase, delay, and lateral-shift estimates

The model for the analytical bandwidth calculation is a scalar field $E_x(y,z)$, constant in $x$, with permeability $\mu_0$ and a local scalar permittivity. The cell $\Omega=(0,W)\times(0,L)$ has width $W$ and thickness $L$, with air on both sides. Take $\varepsilon_r$ real, bounded between $\varepsilon_{\min}$ and $\varepsilon_{\max}$ on a transparency band $[\omega_1,\omega_2]$, and analytic in frequency there as an $L^\infty$ coefficient including a neighborhood of the endpoints. Put $n_i=\sqrt{\max(0,\varepsilon_i)}$ for $i\in\{\min,\max\}$. We assume the passive lossless dispersion conditions (6) below. These hypotheses permit arbitrary transverse and longitudinal inhomogeneity without separability.

### Lemma 2. Reciprocal scattering phase

At fixed Bloch vector $q$ the transverse orders are $p_m=q+2\pi m/W$. Write $N_p=N(\omega,q)=\#\{m:|p_m|<k\}$ per face and $k_{z,m}=\sqrt{k^2-p_m^2}$ on these orders. A Wood anomaly occurs when $k=|p_m|$. Between openings the flux scattering matrix $S$ is unitary. In a left/right block ordering let $T=T_{RL}$ denote its entire left-to-right block, and $Q=-iS^\dagger \partial_\omega S$, with derivative at fixed $q$. When $T$ is invertible,
$$
 \det S(q)=(-1)^{N_p}\frac{\det T_{LR}(q)}{\overline{\det T(q)}},
 \qquad
 \mathcal I_S(q)=\mathcal I_T(q)+\mathcal I_T(-q).
 \tag{5}
$$
Here $\mathcal I$ sums the continuous phase increments of the respective determinants over intervals of constant dimension. In particular $\mathcal I_S=\int\operatorname{Tr}Q\,d\omega$ with one-sided limits, and $\mathcal I_S(0)=2\mathcal I_T(0)$. The opposite Bloch vector enters through reciprocity. [Appendix A](phase_count.md) gives the block identity.

### Lemma 3. Upper count for the scalar scattering phase

The needed passive lossless dispersion inequalities on $[\omega_1,\omega_2]$ are
$$
 \partial_\omega\big[\omega^2(\varepsilon_r-1)\big]\ge 0
 \quad\text{(i.e. }\partial_\omega(\omega^2\varepsilon_r)\ge 2\omega\text{)},
 \qquad
 \partial_\omega\big[\omega(\varepsilon_r-1)\big]
 =(\varepsilon_r-1)+\omega\,\partial_\omega\varepsilon_r\ge 0.
 \tag{6}
$$
Both hold pointwise on every lossless transparency window of a causal Herglotz/Kramers–Kronig permittivity $\varepsilon_r=1-a_0/\omega^2+\int_0^\infty(\xi^2-\omega^2)^{-1}d\mu(\xi)$ with $a_0\ge0$, $d\mu\ge0$ supported off the window (locally differentiable under the integral): the two derivatives are $\int 2\omega\xi^2(\xi^2-\omega^2)^{-2}d\mu\ge0$ and $a_0/\omega^2+\int(\xi^2+\omega^2)(\xi^2-\omega^2)^{-2}d\mu\ge0$, respectively. Both also hold for any nondispersive dielectric with $\varepsilon_r\ge 1$.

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
[Appendix B](phase_count.md) proves (8) by counting downward zero crossings of (7). This upper estimate needs only $S$ and allows a singular transmission block. When $N_1=N_2=1$ with no openings in $[\omega_1,\omega_2]$, $\mathcal I_S(q)\le 2\pi[N_N(n_{\max}k_2;q)-N_D^{<}(n_{\min}k_1;q)+2]$.

For a transversely invariant (1D) slab, one decoupled momentum $q$ with $|q|<k_1$ has transmission phase increment bounded by
$$
 \Delta\phi_t(q)\le L\left[
 \sqrt{(n_{\max}^2 k_2^2-q^2)_+}
 -\sqrt{(n_{\min}^2 k_1^2-q^2)_+}\right]+3\pi .
 \tag{9}
$$
This uses the Dirichlet count for the scalar ordinary differential equation and requires nonzero transmission throughout. See [Appendix E](phase_count.md).

### Delay matrix on an interval of fixed dimension

For an incident vector $a$ held fixed in flux coordinates, let $v$ be the scattering solution at a regular frequency. Differentiating the wave equation with respect to $\omega$ and using Green's identity gives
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
The diagonal matrix repeats the open orders on both faces. The positive term in (10) includes an exterior evanescent contribution, while $Q_{\rm bdry}$ can have either sign.

### Lemma 4. Exact 2D space-time delay-shift identity

At a regular $(\omega,q)$, define the Hermitian lateral-shift matrix $Y(q,\omega)=+i S(q,\omega)^\dagger\partial_q S(q,\omega)$ (the spatial counterpart of $Q=-i S^\dagger\partial_\omega S$). Differentiating the Bloch wave equation with respect to $q$, pairing with the solution, and combining $2c\,a^\dagger Q a-2a^\dagger Y a$ with $1/k$ times the energy-balance identity yields ([Appendix D](phase_count.md), Eq. (A12)):
$$
\begin{aligned}
 2c\,a^\dagger Q a-2a^\dagger Y a
 &=\frac1k\int_\Omega\big(|\partial_y v-ikv|^2+|\partial_z v|^2\big)\,dA
  +\int_\Omega k\,\partial_\omega\big[\omega(\varepsilon_r-1)\big]|v|^2\,dA \\
 &\quad+\sum_{|p_m|>k}\frac{p_m(p_m-k)}{k\kappa_m}\big(|v_m(0)|^2+|v_m(L)|^2\big)
  +\sum_{|p_m|<k}\frac{2p_m(p_m-k)}{k k_{z,m}^2}\operatorname{Im}(b_m^*a_m).
\end{aligned}
 \tag{11}
$$
Under (6), the first three terms on the right-hand side are all nonnegative (since $p_m(p_m-k)>0$ for every $|p_m|>k>0$).

Now suppose the slab is non-diffracting on the accepted cone ($N_p(\omega,q)=1$, which holds for all $|q|\le k\,\mathrm{NA}$ on $[\omega_1,\omega_2]$ whenever $W\le\lambda_2/(1+\mathrm{NA})$), and satisfies $|t_{RL}(q,\omega)|\ge\sqrt\eta>0$ there (hence $|t_{LR}(q,\omega)|=|t_{RL}(-q,\omega)|\ge\sqrt\eta$ and $|r_L|,|r_R|\le\sqrt{1-\eta}$). Let $\Phi(q,k)=\arg\det S(q,ck)=\phi_{t_{RL}}(q,k)+\phi_{t_{LR}}(q,k)+\pi$ be a continuous branch. Summing (11) over the two incident ports $a=e_L,e_R$ and dividing by $2$ cancels the reflection phases identically and yields, for $0\le q<k$,
$$
 c\operatorname{Tr} Q-\operatorname{Tr} Y
 =\frac{\partial\Phi}{\partial k}+\frac{\partial\Phi}{\partial q}
 \ \ge\ \frac{q(q-k)}{k k_z^2}\big(\operatorname{Im}(r_L^*)+\operatorname{Im}(r_R^*)\big)
 \ \ge\ -\frac{2q}{k(k+q)}\sqrt{1-\eta}.
 \tag{12}
$$
Notice that the factor $k-q$ cancels between numerator and denominator, leaving a bounded boundary coefficient $\frac{2q}{k(k+q)}\le\frac{1}{k}$ with no singularity even as $q\to k$.

### Lemma 5. Optional reflection estimate for Theorem 2

Write $w=\sin^2(\pi(\omega-\omega_1)/\Delta\omega)$ on the band. For this lemma **add** the hypothesis that a reflected column $r$ extends to a holomorphic contraction on the whole upper half-plane with $M$ components, $\|r\|^2\le A=1-\eta$ on the band. Require each nonzero component to extend analytically and without zeros through the closed band. Zero columns are allowed. The scattering assumptions in one interval of fixed port dimension alone do not supply this continuation. Then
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
The Poisson-kernel and symmetrization derivation gives $C_{\rm in}\le 12\pi$; Section 6.1 reports quadrature separately. (Equations (13)–(14) of the earlier draft belonged to the withdrawn full-spectrum Bloch average and are omitted.)

## 4. Analytical results

### Proposition 1. Vacuousness of the all-angle grazing specification

Before stating the revised Theorem 1, we record why the earlier full-spectrum condition up to grazing ($\mathrm{NA}=1$) is empty whenever it produces a nontrivial bound:

1. **Every non-air passive slab ($\varepsilon_r\not\equiv 1$).** Assume (6). Along the light line $q(k)=k-2\pi m/W$ (so $p_m=k$), [Appendix C](phase_count.md) proves (Eq. (A8)) that the derivative of the threshold quadratic form $a^0(ck,q(k))$ on $\ker A^0(ck,q(k))$ is strictly negative definite whenever $\varepsilon_r(\cdot,ck)\not\equiv 1$. Hence $\ker H\subset\ker A^0$ is trivial except at isolated frequencies. At every regular frequency, $D_0=0$ in (A6), so $S_{gg}\to -I$ and the grazing transmission column tends to zero. No non-air 1D or 2D periodic slab satisfying (6) can therefore meet a uniform positive power floor $\sigma_{\min}(T(q))\ge\sqrt\eta>0$ up to grazing on any nonempty band.
2. **Empty air ($\varepsilon_r\equiv 1$).** For empty air, $T=P_L$, so $\|T-\alpha P_{RL}\|_{\rm op}=\sup_{k_z\in[0,k]}|1-\alpha e^{i(R-1)Lk_z}|\ge 1>\frac12\ge\sqrt\eta/2>\varepsilon$ whenever $(R-1)kL\ge\pi$ (the arc covers antipodal points $\pm z_0$). Every parameter set where the previous grazing-angle inequality gave any nontrivial bound $b<2$ satisfied $(R-1)k_c L>6>\pi$, excluding empty air as well.

Consequently, the previous grazing-angle Theorem 1 and the full-angle 1D oblique comparison are withdrawn.

### Theorem 1. Non-diffracting 2D periodic and 1D pure spaceplates at $\mathrm{NA}<1$ ($F=\infty$)

Assume the 2D scalar, lossless, reciprocal periodic model of Section 3 with passive dispersion (6) and $n_i=\sqrt{\max(0,\varepsilon_i)}$. Fix $R>1$, $0<\mathrm{NA}<1$, $0<\eta\le 1$, and $0\le\varepsilon<\sqrt\eta/2$, and put $\delta_\phi=\arcsin(\varepsilon/(\sqrt\eta-\varepsilon))$. Assume the slab is either:
- **2D periodic non-diffracting:** $W\le\lambda_2/(1+\mathrm{NA})$ (with arbitrary transverse and longitudinal permittivity variation $\varepsilon_r(y,z,\omega)\in[\varepsilon_{\min},\varepsilon_{\max}]$ inside each unit cell), or
- **1D ($y$-independent):** $\varepsilon_r(z,\omega)\in[\varepsilon_{\min},\varepsilon_{\max}]$, formally $W\to 0$.

Require (1) with $U=P_{RL}$ and a single common amplitude $\alpha(\omega)$ (no differentiability assumed) on the accepted cone $|q|\le k\,\mathrm{NA}$ for every $\omega\in[\omega_1,\omega_2]$. Put $k_{1,2}=k_c(1\mp b/2)=k_c x_\mp$ and $q_b=k_1\mathrm{NA}$. Then for every $q_a\in[0,q_b)$ (and on every centered subband $0<b'\le b$),
$$
\boxed{
\begin{aligned}
 &2RL\int_{k_1}^{k_2}\left(\sqrt{k^2-q_a^2}-\sqrt{k^2-q_b^2}\right)dk
 -4\delta_\phi(k_2-k_1) \\
 &\quad\le 2\pi\int_{q_a}^{q_b}\big[N_N(n_{\max}k_2;q)-N_D^{<}(n_{\min}k_1;q)+2\big]\,dq
 +2\sqrt{1-\eta}\,(q_b-q_a)\log\frac{k_2(k_1+q_b)}{k_1(k_2+q_b)}.
\end{aligned}
}
\tag{16}
$$
For a 1D slab, Eq. (9) replaces the spectral integral on the right-hand side by $2L\int_{q_a}^{q_b}[\sqrt{(n_{\max}^2 k_2^2-q^2)_+}-\sqrt{(n_{\min}^2 k_1^2-q^2)_+}]\,dq+6\pi(q_b-q_a)$ ([Appendix E](phase_count.md)).

**Proof.** On $[q_a,q_b]\times[k_1,k_2]\subset\{|q|\le k\,\mathrm{NA}\}$, the period bound $W\le\lambda_2/(1+\mathrm{NA})$ guarantees $N_p(\omega,q)=1$ everywhere with no Wood anomalies. Integrating (12) over the rectangle $[q_a,q_b]\times[k_1,k_2]$ yields (A14):
$$
 \int_{k_1}^{k_2}\big[\Phi(q_a,k)-\Phi(q_b,k)\big]\,dk
 \le \int_{q_a}^{q_b}\mathcal I_S(q)\,dq
 +\sqrt{1-\eta}\int_{k_1}^{k_2}\!\int_{q_a}^{q_b}\frac{2q}{k(k+q)}\,dq\,dk.
$$
By continuity of $t_{RL}(q,k)$ and $t_{LR}(q,k)=t_{RL}(-q,k)$ on $[-q_b,q_b]$ and the simply-connected right-half-plane disk $|e^{-iRLk_z}t_{RL}/\alpha-1|\le\varepsilon/(\sqrt\eta-\varepsilon)<1$, the phase errors stay in $[-\delta_\phi,\delta_\phi]$ without $2\pi$ wrapping, and subtracting at $q_a$ and $q_b$ cancels $2\arg\alpha(k)$ identically, giving the left-hand side of (16). Applying (8) with $N_1=N_2=1$ to $\mathcal I_S(q)$ and (A16) to the reflection double integral gives the right-hand side. See [Appendix D](phase_count.md). $\square$

**Band-containment monotonicity.** Because any slab meeting the hypotheses of Theorem 1 on $[\omega_c(1-b/2),\omega_c(1+b/2)]$ also meets them on every centered sub-band $[\omega_c(1-b'/2),\omega_c(1+b'/2)]$ ($0<b'\le b$) with the same parameters (since $\omega_2'\le\omega_2$ preserves $W\le\lambda_2/(1+\mathrm{NA})$), violating (16) at a single $b^*\in(0,2)$ excludes every fractional bandwidth $b\in[b^*,2)$ centered at $\omega_c$. In particular, the smallest root $b_{\max}$ of (16) is a rigorous upper bound on all achievable $b$.

**Thick-slab closed form.** Outward rounding of the longitudinal counts in $N_N$ and $N_D^{<}$, dividing (16) by $2L(q_b-q_a)$, taking $L/\lambda_c\to\infty$ (for any fixed $\eta\in(0,1]$ and $\varepsilon<\sqrt\eta/2$), and letting $q_a\to q_b^-$ yields
$$
 R\,\mathrm{NA}\,x_-\log\!\left(\frac{x_++\sqrt{x_+^2-\mathrm{NA}^2 x_-^2}}{x_-(1+\sqrt{1-\mathrm{NA}^2})}\right)
 \ \le\
 \sum_{m\in\mathbb Z}\left[
 \sqrt{\left(n_{\max}^2 x_+^2-\left(\mathrm{NA}\,x_-+\frac{m\lambda_c}{W}\right)^2\right)_+}
 -\sqrt{\left(n_{\min}^2 x_-^2-\left(\mathrm{NA}\,x_-+\frac{m\lambda_c}{W}\right)^2\right)_+}
 \right].
 \tag{16b}
$$
Whenever $W\le\lambda_2/(n_{\max}+\mathrm{NA})$ (deeply subwavelength 2D, or 1D), only $m=0$ is nonzero in the sum, reducing (16b) to
$$
 R\,\mathrm{NA}\,x_-\log\!\left(\frac{x_++\sqrt{x_+^2-\mathrm{NA}^2 x_-^2}}{x_-(1+\sqrt{1-\mathrm{NA}^2})}\right)
 \ \le\
 \sqrt{n_{\max}^2 x_+^2-\mathrm{NA}^2 x_-^2}
 -\sqrt{(n_{\min}^2-\mathrm{NA}^2)_+}\,x_-.
 \tag{16c}
$$
At small $b$, the left-hand side grows as $R\tan(\arcsin\mathrm{NA})\,b+O(b^2)$, giving an asymptotic scaling $b\lesssim(\sqrt{n_{\max}^2-\mathrm{NA}^2}-\sqrt{(n_{\min}^2-\mathrm{NA}^2)_+})/(R\tan\theta_{\max})$. For moderately subwavelength periods $\lambda_2/(n_{\max}+\mathrm{NA})<W\le\lambda_2/(1+\mathrm{NA})$, finitely many nonzero $m$ orders propagate inside the high-index volume even though they remain evanescent in air; optimizing over $q_a\in[0,q_b)$ in (16) automatically accounts for these internal modes.

**Non-vacuousness and scope.** Unlike the withdrawn grazing-angle theorem, Theorem 1 requires no grazing incidence and allows $\eta<1$, $\varepsilon>0$. Section 6.2.1 exhibits six explicit passive lossless dielectric spaceplates ($\varepsilon_r\in[1,4]$)—three 1D multilayer stacks (including wide-NA $\mathrm{NA}=0.16$, $b=0.005$ and $R=103$) and three genuinely 2D asymmetric $(y,z)$-inhomogeneous subwavelength stacks (`2D-0` at $\mathrm{NA}=0.190$, $b=0.0075$, $W=0.605\lambda_c$, `2D-A` at $W=0.599\lambda_c$ with internal $m=\pm1$ modes, and `2D-B` at $W=0.400\lambda_c$)—that meet every hypothesis of Theorem 1 on nonempty continuous bands, including devices where (16) gives a finite nontrivial cutoff ($b_{\max}\approx0.20$) at the exact finite-$L$, finite-tolerance device parameters. Diffracting multi-order periods $W>\lambda_2/(1+\mathrm{NA})$, finite-$F$ lenses, lossy media, and 3D vector Maxwell slabs remain outside Theorem 1.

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
At $\eta=1,\varepsilon=0$ with reciprocal right-incident modes $P_0 u_j^*$ and $w=1$, $2\sum_{j=1}^K\int\tau_j\,d\omega\le B_+$, where $\tau_j=\phi_0'+\operatorname{Im}(u_j^\dagger u_j')$. Theorem 2 is an integrated delay inequality only, **not a bandwidth bound**: it requires a separate lower bound on the common delay and does not cross Wood anomalies.

#### Why no combined lens-plus-spaceplate bandwidth bound follows from Theorem 2

At an opening, the logarithm in $B_+$ starts at $k_z=0$ and diverges. At $q=0$ the 2D air thresholds are $\nu_m=2\pi c|m|/W$, so a threshold-free interval requires
$$
 b<\frac{\lambda_c}{W}\le\frac{\lambda_c}{D}\qquad(W\ge D).
 \tag{19}
$$
For $F/L=100$, $\mathrm{NA}_{\rm lens}=0.5$, $D/L=200/\sqrt3=115.47005\ldots$, so for $L\ge\lambda_c$ the spacing is at most **0.00866026** (and at $W=D$, $L=\lambda_c$, the centered threshold-free width has supremum $0.00814157$). An interval of width $0.1097$ crosses **12 distinct thresholds** ($|m|=110,\ldots,121$, opening 24 new orders per face; see `review_examples.json`). Thus the combined lens-plus-spaceplate continuum bandwidth problem remains open.

## 5. Theorem 3. A finite-grid necessary test

For a specified volume-integral discretization and a specified set of frequencies, physical solutions of the discrete equations give feasible rank-one points of the following semidefinite relaxation. This observation is independent of Theorems 1–2. Its numerical use here includes finite $F$.

At each frequency and for each input let $E=E_{\rm inc}+Gp$, $p_i=\chi_i E_i$ and $T=E_{\rm vac}+C p$. In the 2D scalar calculation, the off-diagonal kernel is midpoint quadrature of $(i k^2/4)H_0^{(1)}(k|\mathbf r-\mathbf r'|)$. Each rectangular pixel of area $\Delta A$ is approximated for the self term by a disk of radius $a=\sqrt{\Delta A/\pi}$, giving $G_{ii}=i\pi k a H_1^{(1)}(k a)/2-1$.

Stack $v=(1,\{p_{\ell j}\},\{\alpha_\ell\})^T$, with one **free common** amplitude per frequency shared by all inputs. Set $X=vv^\dagger$ and relax to $X\succeq0$, $X_{00}=1$. If $A_i v$ and $B_i v$ collect the polarization and field samples at pixel $i$, set
$\mathcal E_i=B_i X B_i^\dagger$, $H_i=B_i X A_i^\dagger$, $P_i=A_i X A_i^\dagger$.

- For a shared real $\chi_i\in[0,\chi_{\max}]$ across all test frequencies, impose $H_i=H_i^\dagger$, $H_i\succeq0$, $\chi_{\max}H_i-P_i\succeq0$ and $\chi_{\max}\mathcal E_i-H_i\succeq0$ on the full stack.
- For $\operatorname{Im}\chi_{i,\ell}\ge0$ and $|\chi_{i,\ell}|\le\chi_{\max}$, impose $(H_i^\dagger-H_i)/(2i)\succeq0$ and $\chi_{\max}^2\mathcal E_i-P_i\succeq0$ separately on each frequency block.
- At each frequency impose the linear lifts of $(T-\alpha U)^\dagger(T-\alpha U)\preceq\varepsilon^2 I$ and $T^\dagger T\succeq\eta I$, together with the necessary lower bound $X_{\alpha_\ell,\alpha_\ell}\ge\max(0,\sqrt\eta-\varepsilon)^2/s_{\max}^2$.

**Limitations.** Dropping rank one can introduce spurious feasible points, and floating-point solver statuses provide no exact dual certificate or continuum error bound. The 2D tests use two orthonormalized Gaussian aperture fields, an eightfold padded angular-spectrum calculation on 256 aperture samples, and 24 output samples weighted by $\sqrt{\Delta y}$ at $z=L+0.25\lambda_c$ (a sampled electric-field $L^2$ proxy rather than an exact Maxwell flux norm).

## 6. Numerical checks and comparisons

### 6.1 Scalar scattering, space-time identity, and grazing checks

`theorem1_2_verify.py` uses $c=1$ in the scattering tests.

**1D.** For $\varepsilon_r=1+2/(1-\omega^2)+2/(9-\omega^2)$, $\omega\in[1.9,2.1]$, the normal-incidence transfer-matrix phase increments are 4.593 and 45.760 for $L=10,100$, against 14.001 and 55.189 from (9). Changing the first oscillator strength to 4 gives $\varepsilon_r\in[-0.162,0.263]$ and phase increment 0.567 against 10.501 at $L=1$.

**Boundary term.** For a perfectly conducting mirror behind a 0.25-unit air gap, $r=-\exp(2ik_z\,0.25)$. At $\omega=2$ and $p/\omega=0,0.6,0.9$, subtracting the boundary term gives $Q_+=0.079265,0.064566,0.035981$, agreeing with the integrated scalar term in (10) within $2\times10^{-9}$.

**2D space-time delay-shift identity (Lemma 4).** On an asymmetric, dispersive, 2D $(y,z)$-inhomogeneous subwavelength slab ($W=1.2$, $L=3.0$, $\omega=2.0$, 6 slices, $M_f=12$, $N_p=1$), finite differences in $\omega$ and $q$ ($\delta\omega=\delta q=10^{-6}$) confirm $c\operatorname{Tr} Q-\operatorname{Tr} Y-\text{bdry}\ge 0$ and (12) across $q\in[0,1.95]$: for a positive-permittivity Lorentz slab the minimum margin is **4.864584**, and for a negative-permittivity Drude–Lorentz slab ($\varepsilon_r\in[-0.55,0.65]$) the minimum margin is **1.076879**. In addition, `theorem1_2_verify.py` verifies the exact **equality** of Eqs. (10), (11)/(A12), (A10), (A11), and the $\beta=0.5$ chord-delay identity by evaluating every interior volume integral, dispersion term, evanescent surface sum, and open-port boundary sum directly from an $O(h^4)$ P2-FEM Bloch Helmholtz field across three asymmetric dispersive 2D cases (positive-$\varepsilon$ $N_p=1$, negative-$\varepsilon$ Drude–Lorentz $N_p=1$, and multi-order diffracting $N_p=4$ with arbitrary two-sided complex incidence), obtaining $\max|\mathrm{LHS}-\mathrm{RHS}|\le 3.4\times10^{-7}$ on every identity (and $\le 7.2\times10^{-13}$ on energy balance (A11)).

**2D grazing transmission vanishing (Proposition 1).** On the 4-slice inhomogeneous periodic slab below ($W=12$, $L=2.5$), approaching grazing $q_{\rm graz}-\delta$ at five frequencies $\omega\in\{1.7,2.0,2.2,2.5,2.7\}$ reduces the transmitted flux norm $\|Te_{m^*}\|$ by more than an order of magnitude from $\delta=10^{-2}$ to $\delta=10^{-8}$ at every tested frequency (scaling as $O(\delta^{1/4})=O(k_z^{1/2})$, with maximum norm $2.63\times10^{-2}$ at $\delta=10^{-8}$). Moreover, on an asymmetric Lorentz-dispersive 2D periodic slab ($W=L=2$), `theorem1_2_verify.py` locates an isolated threshold kernel vector $v\in\ker A^0(ck^*,k^*)$ along the light line $q=k$ at $k^*=1.180924$ ($|a^0[v]|<4\times10^{-13}$) and verifies exact equality of Eq. (A8): the finite-difference directional slope $-4.74391131$ agrees with the negative-definite right-hand side of (A8) ($-2.428379-2.209880-0.105652=-4.74391130$) to $1.72\times10^{-8}$.

**2D RCWA convergence.** For $W=12$, $L=2.5$, $N_z$ slices at $t=(j+1/2)/N_z$, and 128 transverse samples of $\varepsilon_r(y,t)=\operatorname{clip}_{[1,6]}(3+1.5\cos(2\pi y/W+2.8t)+\sin(4\pi y/W-2t))$ at $\omega=2.2$, Frobenius errors against $M_f=18$, $N_z=20$ are:

| Fourier cutoff | Slices | $\lVert S-S_{\rm ref}\rVert_F$ | Unitarity error | Reciprocity error |
|---:|---:|---:|---:|---:|
| 6 | 4 | 2.70 | $2.20\,10^{-14}$ | $2.63\,10^{-14}$ |
| 8 | 4 | 2.86 | $2.69\,10^{-14}$ | $2.68\,10^{-14}$ |
| 10 | 8 | 0.393 | $3.99\,10^{-12}$ | $4.20\,10^{-12}$ |
| 12 | 8 | 0.157 | $3.19\,10^{-12}$ | $2.70\,10^{-12}$ |
| 14 | 12 | 0.0515 | $3.45\,10^{-14}$ | $3.38\,10^{-14}$ |
| 16 | 16 | 0.0161 | $5.19\,10^{-14}$ | $5.82\,10^{-14}$ |

**Frequency refinement and Wood-anomaly phase budget.** Adding $0.25/(1-\omega^2)+1/(16-\omega^2)$ on the 4-slice profile ($M_f=10$, $q=0$, $\omega\in[1.4,2.8]$, three openings from $N_p=5$ to $11$, excluded radius $10^{-10}$):

| Steps per interval | Phase increment in turns | Largest sampled step (rad) |
|---:|---:|---:|
| 32 | 10.728448 | 3.0853 |
| 64 | 34.728448 | 3.1294 |
| 128 | 46.728448 | 2.2696 |
| 256 | 46.728448 | 1.1459 |
| 512 | 46.728448 | 0.5736 |

Changing the excluded radius from $10^{-6}$ to $10^{-8}$ to $10^{-10}$ gives 46.724757, 46.728124, and 46.728448 turns. The independent endpoint DtN form count gives $n_-(A)+\Theta/\pi$ change $(62-15)+(0.51095647-0.78247276)\simeq 46.728484$ turns, well within the upper budget $117+2(11)=139$ turns from (8). Paired Bloch reciprocity ($q=\pm0.17$, $\omega=2.2$) holds to $<4\times10^{-14}$, and threshold decoupling at $m=4$ shrinks monotonically as the frequency offset drops from $10^{-4}$ to $10^{-10}$.

**Schur constants (Lemma 5).** Cosine-stretched midpoint grids with 100, 400, and 1,200 points give $C_{\rm in}=0.453876,0.452913,0.452812$, and quadrature gives $I_{\rm out}=2.43765339$.

### 6.2 Pure-spaceplate comparison with Shastri et al. (2022) at $\mathrm{NA}<1$

The comparison formula is [Eq. (3) in the preprint](https://arxiv.org/pdf/2201.11340#page=7) and [Eq. (7) on p. 742 of Optica](https://reshef.ca/wp-content/uploads/2023/02/2022-Shastri-To-What-Extent-Can-Space-Be-Compressed-Bandwidth-Limits-of-Spaceplates.pdf#page=5). With $u=v_{gx}/c$, $s=\sin\alpha_m=\mathrm{NA}$ in air, and maximum relative permittivity contrast $\eta_{\max}=n_{\max}^2-1=3$ (distinct from minimum transmitted power $\eta$), their transversely invariant comparison for $Rs>u$ is
$$
 B_{\rm SM}=\frac{\eta_{\max}}{2\sqrt3}\frac{u}{Rs-u}
 =\begin{cases}
 \displaystyle\frac{\eta_{\max}}{2\sqrt3\,(R-1)}, &u=s>0,\\[5pt]
 \displaystyle\frac{\eta_{\max}}{2\sqrt3\,(R\,\mathrm{NA}-1)}, &u=1 .
 \end{cases}
 \tag{20}
$$
At $R=100$ this gives $0.008748$ for $u=s$ (both NAs), $0.017674$ for $u=1$ at $\mathrm{NA}=0.5$, and $0.010962$ for $u=1$ at $\mathrm{NA}=0.8$.

The Theorem 1 columns below evaluate the thick-slab limit (16b)–(16c) for $n_{\max}=2$, $n_{\min}=1$ (valid for any fixed $\eta\in(0,1]$ and $\varepsilon<\sqrt\eta/2$ as $L/\lambda_c\to\infty$): (i) **1D / deep sub-$\lambda$** ($W\le\lambda_2/(n_{\max}+\mathrm{NA})$, e.g. $W\le0.40\lambda_c$ at $\mathrm{NA}=0.5$ or $W\le0.35\lambda_c$ at $\mathrm{NA}=0.8$), where only $m=0$ enters the dielectric box; and (ii) **moderately subwavelength 2D** ($W=0.60\lambda_c$ at $\mathrm{NA}=0.5$, satisfying $W\le\lambda_2/(1+\mathrm{NA})$ while $m=\pm1$ enter the high-index box). A dash means no finite SM constraint or no nontrivial Theorem 1 cutoff on the non-diffracting range.

| $R$ | SM, $u=s$ (both NA) | SM, $u=1$, NA 0.5 | Thm 1, NA 0.5 (1D / deep sub-$\lambda$) | Thm 1, NA 0.5 ($W=0.60\lambda_c$) | SM, $u=1$, NA 0.8 | Thm 1, NA 0.8 (1D / deep sub-$\lambda$) |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | — | — | — | — | — | — |
| 1.5 | 1.732051 | — | — | — | 4.330127 | — |
| 2 | 0.866025 | — | — | — | 1.443376 | — |
| 3 | 0.433013 | 1.732051 | — | — | 0.618590 | — |
| 5 | 0.216506 | 0.577350 | — | — | 0.288675 | 0.463813 |
| 10 | 0.096225 | 0.216506 | 0.344103 | — | 0.123718 | 0.124483 |
| 20 | 0.045580 | 0.096225 | 0.116696 | — | 0.057735 | 0.052852 |
| 40 | 0.022206 | 0.045580 | 0.051480 | 0.176112 | 0.027936 | 0.024646 |
| 70 | 0.012551 | 0.025471 | 0.028067 | 0.075091 | 0.015746 | 0.013694 |
| 100 | 0.008748 | 0.017674 | 0.019298 | 0.050601 | 0.010962 | 0.009482 |
| 150 | 0.005812 | 0.011703 | 0.012692 | 0.032801 | 0.007278 | 0.006268 |
| 200 | 0.004352 | 0.008748 | 0.009455 | 0.024269 | 0.005447 | 0.004681 |
| 300 | 0.002896 | 0.005812 | 0.006262 | 0.015966 | 0.003624 | 0.003108 |
| 500 | 0.001736 | 0.003478 | 0.003737 | 0.009480 | 0.002170 | 0.001859 |
| 1000 | 0.000867 | 0.001736 | 0.001861 | 0.004704 | 0.001084 | 0.000927 |

![Comparison for pure spaceplates at NA < 1.](bounds_comparison.png)

Panel A compares Theorem 1 against (20) versus $R$. Panel B sweeps $\mathrm{NA}\in[0.3,0.95]$ at $R=100$; for $\mathrm{NA}\gtrsim0.64$, the rigorous Theorem 1 bound (16c) falls below Shastri et al.'s speed-$c$ curve ($0.009482$ vs $0.010962$ at $\mathrm{NA}=0.8$) while permitting arbitrary 2D $(y,z)$ structuring within the subwavelength cell.

**Finite thickness and finite tolerance.** Evaluating (16) (using the 2D box count and optimizing over $q_a\in[0,q_b)$) at $R=100$, $n_{\max}=2$, $n_{\min}=1$ for deeply subwavelength 2D ($W\le\lambda_2/(n_{\max}+\mathrm{NA})$) or 1D gives:

| $L/\lambda_c$ | NA 0.5, $(\eta,\varepsilon)=(1,0)$ | NA 0.5, $(0.70,0.15)$ | NA 0.8, $(1,0)$ | NA 0.8, $(0.70,0.15)$ |
|---:|---:|---:|---:|---:|
| 10 | 0.022961 | 0.023563 | 0.011043 | 0.011242 |
| 50 | 0.020029 | 0.020258 | 0.009793 | 0.009871 |
| 200 | 0.019481 | 0.019591 | 0.009559 | 0.009597 |
| 1000 | 0.019335 | 0.019383 | 0.009497 | 0.009514 |

Using the 1D Dirichlet refinement (Appendix E) tightens these slightly (e.g. $0.022043$ / $0.022620$ at $L=10\lambda_c$, $\mathrm{NA}=0.5$).

#### 6.2.1 Exhibited passive lossless devices proving non-vacuousness

To show directly that the hypotheses of Theorem 1 are met by concrete passive structures across all regimes—wide NA and substantial bandwidth in both 1D and 2D, $R\approx100$, moderately subwavelength 2D with internal $m=\pm1$ Bloch harmonics, and regimes where (16) yields finite nontrivial cutoffs at the achieved parameters—`exhibited_devices.py` constructs and verifies six nondispersive lossless dielectric spaceplates in air with $\varepsilon_r(y,z)\in[1,4]$ ($n_{\min}=1$, $n_{\max}=2$):

- **1D-0, 1D-A, and 1D-B (1D coupled-cavity Bragg stacks).** Three half-wave air cavities ($\varepsilon_r=1$, $d_{\rm cav}=0.5\lambda_0$) separated by quarter-wave Bragg mirrors ($n_H=2$, $n_L=1$, $2k_{\rm end}+1$ outer layers and $2k_{\rm mid}+1$ inner layers): `(k_end, k_mid)=(1, 3)` (23 layers, wide $\mathrm{NA}=0.16$ and $b=0.5\%$), `(4, 9)` (59 layers, $R=103$, matching the $R\sim100$ regime), and `(7, 15)` (95 layers, $R=4185$). Evaluated by exact 1D transfer matrices on $201\times201$ grids over $[\omega_1,\omega_2]\times[-\mathrm{NA},\mathrm{NA}]$ (unitarity error $<3\times10^{-14}$).
- **2D-0, 2D-A, and 2D-B (genuinely 2D asymmetric subwavelength periodic stacks).** Replacing the homogeneous $H$ and cavity layers by asymmetric harmonic profiles $\varepsilon_{Ha}(y)=3.55+0.30\cos(2\pi y/W)+0.15\sin(4\pi y/W)$, $\varepsilon_{Hb}(y)=3.55+0.30\sin(2\pi y/W)-0.15\cos(4\pi y/W)$, and $\varepsilon_{\rm cav}(y)=1.15+0.10\cos(2\pi y/W+0.5)+0.05\sin(4\pi y/W)$ (all within $[1,4]$, breaking $y$-inversion symmetry): `2D-0` (23 layers, wide $\mathrm{NA}=0.190$ and $b=0.75\%$) and `2D-A` (59 layers, $R=53.3$) at moderately subwavelength periods $W=0.605\lambda_c$ and $0.599\lambda_c$ ($\lambda_2/(n_{\max}+\mathrm{NA})<W\le\lambda_2/(1+\mathrm{NA})$, where $m=\pm1$ propagate inside the high-index layers while remaining evanescent in air), and `2D-B` (107 layers) at deeply subwavelength period $W=0.400\lambda_c\le\lambda_2/(n_{\max}+\mathrm{NA})$. Evaluated by 2D RCWA ($M_f=8$, $21\times25$ grids over $[\omega_1,\omega_2]\times[-\mathrm{NA},\mathrm{NA}]$, cross-checked against $M_f=1,2,3,4,6,10,12$ and across all four band corners plus center, and compared against the $y$-averaged 1D profile).

| Device | Layers | $W/\lambda_c$ | $L/\lambda_c$ | $R$ | $\mathrm{NA}$ | $b_{\rm achieved}$ | $\eta$ | $\varepsilon$ | Thm 1 $b_{\max}$ (finite $L$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1D-0 | 23 | — | 5.042 | 3.8 | 0.16000 | $5.00\times10^{-3}$ | 0.97023 | 0.04665 | — |
| 1D-A | 59 | — | 11.751 | 103.0 | 0.02000 | $9.00\times10^{-5}$ | 0.96439 | 0.05021 | — |
| 1D-B | 95 | — | 18.500 | 4185.0 | 0.00260 | $1.40\times10^{-6}$ | 0.96429 | 0.05620 | 0.201962 (1D) / 0.208278 (2D) |
| 2D-0 | 23 | 0.605 | 5.034 | 2.74 | 0.18974 | $7.50\times10^{-3}$ | 0.97054 | 0.03879 | — |
| 2D-A | 59 | 0.599 | 11.868 | 53.29 | 0.02631 | $1.44\times10^{-4}$ | 0.96396 | 0.03792 | — |
| 2D-B | 107 | 0.400 | 21.054 | 4715.7 | 0.00211 | $9.27\times10^{-7}$ | 0.96420 | 0.03023 | 0.205622 (2D) |

Every device satisfies $\varepsilon\ll\sqrt\eta/2\approx0.491$ and obeys (16) on its achieved band. To guard against inter-grid variation on the continuous rectangle $[\omega_1,\omega_2]\times[-\mathrm{NA},\mathrm{NA}]$, `exhibited_devices.py` also evaluates the explicit continuous amplitude $\alpha(\omega)=\tfrac12(g(\omega,0)+g(\omega,\mathrm{NA}))$ together with half-cell variation margins: even adding the full half-cell margin leaves $\varepsilon_{\rm mid}+\delta_{\rm lip}\le0.085$ (1D) and $\le0.077$ (2D), well below $\sqrt{\eta-\delta_\eta}/2>0.488$. For 2D-0, 2D-A, and 2D-B, RCWA converges exponentially from $M_f=1$ through $M_f=4$ to worst-case 5-point (4 corners + center) $M_f=8$ vs $M_f=12$ errors of $7.83\times10^{-13}$, $6.73\times10^{-11}$, and $1.01\times10^{-8}$, while the transmission differs from the $y$-averaged 1D slab by $|t_{\rm 2D}-t_{\rm 1D,avg}|=0.164$, $0.962$, and $0.985$, confirming genuine 2D transverse structuring. Moreover, `exhibited_devices.py` independently solves the **entire** full-stack 23-layer `2D-0` and 59-layer `2D-A` structures at the band corner using a weak-form $O(h^4)$ P2 (quadratic) finite-element Bloch Helmholtz PDE solver sharing no RCWA code, confirming exact fourth-order convergence to RCWA ($|t_{\rm FEM}-t_{\rm RCWA}|=4.97\times10^{-2}\to3.24\times10^{-3}\to2.05\times10^{-4}$ for `2D-0` at 3, 6, 12 elements/layer, and $1.43\times10^{-1}\to8.98\times10^{-3}\to5.62\times10^{-4}$ for `2D-A` at 6, 12, 24 elements/layer). For 1D-B and 2D-B, Theorem 1 yields finite nontrivial upper bounds ($0.202$ and $0.206$, with thick limits $0.114$ and $0.128$) at the exact achieved device parameters. All details are stored in `exhibited_devices.json`.

**Exact continuum certificate (zero sampling gaps, zero floating-point trust).** To eliminate discrete-grid and floating-point assumptions altogether for the 1D stacks, `device_certificate.py` implements exact 128-bit fixed-point integer ($S=2^{128}$) first-order Taylor-model arithmetic in $(\omega,\sigma=(p/\omega)^2)$ using only the Python standard library (exact directed rounding, machine-checked Taylor remainders, and Chebyshev mirror powers). Partitioning $[\omega_1,\omega_2]\times[0,\mathrm{NA}^2]$ into exact sub-boxes and using an explicit globally continuous piecewise-linear $\alpha(\omega)$, it certifies over the **entire continuum** $[\omega_1,\omega_2]\times[-k\,\mathrm{NA},k\,\mathrm{NA}]$:
- `1D-0` ($24\times18$ boxes): $\eta\ge0.962674$, $\varepsilon\le0.066214<\sqrt\eta/2$;
- `1D-A` ($36\times24$ boxes): $\eta\ge0.958640$, $\varepsilon\le0.065591<\sqrt\eta/2$;
- `1D-B` ($64\times40$ boxes): $\eta\ge0.957079$, $\varepsilon\le0.072994<\sqrt\eta/2$.

Evaluating Theorem 1 Eq. (16) in exact 128-bit integer interval arithmetic at `1D-B`'s certified continuum parameters ($\eta=957079/10^6$, $\varepsilon=72994/10^6$, $q_a=\frac{13}{20}q_b$) proves strict violation at $b=0.23$ (1D Dirichlet: $\mathrm{LHS}-\mathrm{RHS}\ge+2.36\times10^{-3}$) and $b=0.235$ (2D periodic box for $W\le\lambda_2/(2+\mathrm{NA})$: $\mathrm{LHS}-\mathrm{RHS}\ge+6.19\times10^{-4}$), and confirms non-violation at `1D-B`'s achieved $b=1.4\times10^{-6}$ ($\mathrm{LHS}-\mathrm{RHS}\le-0.228$). In the same exact integer arithmetic, `device_certificate.py` also certifies every headline Section 6.2 bound at $R=100$, $n\in[1,2]$: the thick-slab brackets $0.019298<b_{\max}<0.019299$ ($\mathrm{NA}=0.5$), $0.050601<b_{\max}<0.050602$ ($\mathrm{NA}=0.5$, $W=0.60\lambda_c$), and $0.009481<b_{\max}<0.009482<B_{\rm SM}(u=1)=\sqrt3/158$ ($\mathrm{NA}=0.8$), as well as the finite-thickness, finite-tolerance cutoffs at $L=10\lambda_c$, $(\eta,\varepsilon)=(0.70,0.15)$ ($b<0.023564$ at $\mathrm{NA}=0.5$ and $b<0.011243$ at $\mathrm{NA}=0.8$). By band-containment monotonicity, this gives a computer-assisted proof with no floating-point or sampling gaps that Theorem 1 is simultaneously non-empty and nontrivial ($b<0.23$ in 1D, $b<0.235$ in 2D) on the exact same parameter tuple (`device_certificate.json`).

### 6.3 Finite-pixel numerical examples

The data here document the scope of the discrete volume-integral relaxations of Section 5 and do not establish continuum bounds.

**1D control.** For a uniform slab with $L=\lambda_c$, $\chi=3$ and $\sin\theta=0.5$, the volume-integral transmission errors against the transfer matrix are $0.3600$, $0.1091$, $0.02879$ and $0.007308$ at 8, 16, 32 and 64 cells. The $L=2\lambda_c$ two-angle tests in `sdp_benchmarks.json` use $\sin\theta=0,0.5$, $\chi_{\max}=3$, $\varepsilon=0.15$ and $\eta=0.70$. At $R=5$, $b=0.05$ the transfer-matrix search returns error 0.109 and minimum power 0.688 at the sampled pair.

**2D tests.** Lengths below are in units of $\lambda_c$. The material grid has $D=3$, $L=0.5$, $\chi_{\max}=1.5$. The two aperture inputs before orthonormalization are proportional to $\exp[-((y-y_j)/0.42)^2]$ at $y_j=0,0.9$. Tolerance is 0.15 and squared-norm threshold is 0.60 in the discrete convention of Section 5. For a uniform $\chi=1.5$ at $\omega_c$, let $P_0$ denote the squared output norm for the first field:

| Grid | $P_0$ | Relative difference from $24\times6$ |
|---:|---:|---:|
| $8\times2$ | 0.6829 | −10.78% |
| $10\times2$ | 0.6231 | −18.59% |
| $12\times2$ | 0.4983 | −34.90% |
| $10\times3$ | 0.7821 | +2.18% |
| $12\times3$ | 0.7501 | −2.01% |
| $18\times4$ | 0.7493 | −2.12% |
| $24\times6$ | 0.7655 | reference |

Grid sensitivity can change the relaxation status: in the coarse pure-spaceplate sweep with $R=3$, the dispersionless $b=0.20$ pair was flagged `infeasible` for $4\times1$ and $6\times2$, and `optimal` for $8\times2$ and $10\times2$.

For $F=3$, $R=6$, the pair is $\omega_c(1\mp b/2)$, with two copies of the center for $b=0$ in `sdp_certify_check.py` (SCS, `eps=1e-4`, `max_iters=8000`):

| Grid | $b=0$ | $b=0.20$ | Infeasibility residual at 0.20 |
|---:|---|---|---:|
| $10\times2$ | `optimal` | `infeasible` | $1.32\times10^{-9}$ |
| $12\times2$ | `optimal` | `infeasible` | $2.65\times10^{-9}$ |
| $10\times3$ | `optimal` | `infeasible` | $3.06\times10^{-8}$ |

At $12\times2$ the real model also gave `infeasible` at $b=0.10$ and the lossy relaxation gave `optimal` at $b=0.20$. The $R=1$ control gave `optimal` at $b=0,0.20$ on $8\times2$ and $10\times2$. All 12 rows and forward tests are in `sdp_certify_results.json`. Both optional Clarabel probes returned `SolverError`, providing no independent confirmation of the SCS statuses.

## 7. Scope and remaining questions

- **Finite focal length and finite aperture.** A continuous bandwidth bound for a single transversely inhomogeneous lens-plus-spaceplate volume with the stated power and field requirements remains open.
- **Diffracting periodic slabs and proper mode subsets.** Extending Theorem 1 beyond the non-diffracting period $W\le\lambda_2/(1+\mathrm{NA})$ to multi-order periodic slabs ($N_p>1$) across Wood anomalies at finite $\eta<1$, $\varepsilon>0$ remains open, as does converting Theorem 2 into a bandwidth bound for proper mode subsets across Wood anomalies.
- **Other media and polarizations.** Material loss in the operating band invalidates the unitary determinant count. Full 3D vector Maxwell boundary/threshold terms, polarization mixing, and single-polarization bounds remain open.
- **Numerics.** No continuum limit or exact dual certificate follows from the SCS statuses in Section 6.3.

## 8. Reproduction

Run from this folder. To verify all saved data and exact integer continuum certificates using only the Python standard library (with assertions enabled), run `python3 verify_revision.py`, `python3 device_certificate.py`, and `python3 lens_certificate.py`. To regenerate all analytical tables, exhibited devices, certificates, and figures on one thread:

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 review_examples.py
python3 lens_certificate.py
python3 exhibited_devices.py
python3 device_certificate.py
python3 theorem1_2_verify.py
python3 run_sdp_benchmarks.py
python3 sdp_certify_check.py
python3 verify_revision.py
```

`exhibited_devices.py` writes `exhibited_devices.json`. `device_certificate.py` writes `device_certificate.json` using only the Python standard library. `theorem1_2_verify.py` writes `theorem1_2_results.json` and `bounds_comparison.png` and prints the Section 6.2 tables. `review_examples.py` writes `review_examples.json`. The SDP drivers write `sdp_benchmarks.json` and `sdp_certify_results.json`.
