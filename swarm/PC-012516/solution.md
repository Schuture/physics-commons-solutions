# PC-012516 • Bulk diagnostics of a dispersive photonic time crystal with loss and imperfect modulation

## 1. Summary

This is a **partial result** for a spatially uniform one-dimensional medium with a single Lorentz resonance. We modulate the resonance frequency between $1.5$ and $2.5$ for equal times, in plasma-frequency units.

1. **Which Zak phase?** For band 1 at $T=4$, the real biorthogonal phase computed from the **electric** operator $D(D\varepsilon_{\rm eff})$ departs from $0$ or $\pi$ by $0.006419\pi$ to $0.096841\pi$ over the tested losses $g=0.02$ to $0.25$ on $\operatorname{Im}\Omega=-g/4$. The **magnetic** operator $D\varepsilon_{\rm eff}D$ has the same spectrum. For an even cycle about the chosen origin it is complex symmetric, and its phase is quantized for a simple isolated band that returns to itself. The largest magnetic deviation across 24 positive loss samples is $7.32\times10^{-9}\pi$. The electric drift is a property of the chosen field and connection.

2. **Which loss threshold?** At $T=4$ the lossless matter-like interval is approximately $0.614164<w<0.830238$. At **$w=0.622$ only**, the original loss grid first registers loss of dominance at $0.040$ and disappearance of the real pair at $0.1025$. Refined values are $0.039841$ and $0.100203$. At $w=0.749$ they are $0.268330$ and $0.349390$. At $g=0.1025$ the real pair still exists for $0.622369<w<0.833333$. Net growth, dominance over the conjugate pair and coalescence of the real multipliers answer different questions.

3. **Scattering and imperfections.** Loss can improve a finite interface signal. At $T=6$, $20$ cycles per side and input proportional to $(1,1,1,1)^T$, taking $g$ from $0$ to $0.05$ raises the contrast from $2.32$ to $5.33$ near the overlap minimum $w_c\simeq0.5984$ and from $2.14$ to $5.54$ at fixed $w=0.599$. With $16$ cycles per side, $g=0.08$ and independent frequency and duration errors up to $5\%$, all $200$ trials retain the reference exit-phase sign, while $69.5\%$ give a contrast above $2$. These observations leave open a bulk–boundary relation between a specified band phase and a physical scattering experiment.

## 2. Model, units and origin

Take $\tau=\omega_p t$, $w=ck/\omega_p$, $w_0=\omega_0/\omega_p$, $g=\gamma/\omega_p$ and $\sigma=\sigma_c/(\varepsilon_0\omega_p)$. With spatial dependence $e^{-ikz}$ set $h=\eta_0H$, $\widetilde H=ih$, $p=P/\varepsilon_0$ and $\Pi=\partial_\tau p$. For $\Psi=(E,\widetilde H,p,\Pi)^T$ the equations are

$$
\partial_\tau\Psi=\Gamma\Psi,\qquad
\Gamma(w,w_0,g,\sigma)=
\begin{pmatrix}
-\sigma&w&0&-1\\
-w&0&0&0\\
0&0&0&1\\
1&0&-w_0^2&-g
\end{pmatrix}. \tag{2.1}
$$

This is the resonance-modulation model of [Dixon et al., Eqs. 24–26](https://arxiv.org/pdf/2612.01973), with an optional Ohmic term. We use $\sigma=0$ in all the Lorentz tables. A step in $w_0$ preserves the four components. Write $U_j(t)=\exp(\Gamma_j t)$ with $T_1=T_2=T/2$. The time-domain calculations start with

$$
M_1=U_2(T_2/2)U_1(T_1)U_2(T_2/2),\qquad
M_2=U_1(T_1/2)U_2(T_2)U_1(T_1/2). \tag{2.2}
$$

For equal parameters these are the same cycle started at opposite symmetry centres. Thus the transfer code's `shift=0` ($M_1$) starts in material 2. The Fourier code retains the original convention of **material 1 centred at zero** for `shift=0`, corresponding to $M_2$. Its `shift=0.5` corresponds to $M_1$. The spectra agree, while the origin matters for phases and terminations.

The real generator gives real or conjugate-paired multipliers. From its trace,
$\det M=\exp[-\int_0^T(g+\sigma)\,d\tau]$.
For $\sigma=0$, $\Sigma=\operatorname{diag}(1,-1,1,-1)$ obeys $\Sigma\Gamma(g)\Sigma=-\Gamma(-g)$. For a palindromic cell this implies $\Sigma M(g)\Sigma=M(-g)^{-1}$. Loss changes this time-reversal relation at fixed $g$. The transpose symmetry used below is a separate property.

## 3. Band phases and temporal diagnostics

### 3.1. Theorem 1 (biorthogonal phases of specified operators)

Use harmonics $e^{-i(\Omega+nG)\tau}$, $G=2\pi/T$, $D=D_\Omega=\operatorname{diag}(\Omega+nG)$, and a hat for Fourier multiplication by a periodic coefficient. On $\Omega=x-i\alpha$, $-\pi/T\le x\le\pi/T$, consider a simple isolated eigenline that returns to itself under the harmonic relabelling $(S r)_n=r_{n+1}$. Write $R$ for a right column, $L$ for an algebraic left row with $LR=1$. We report the **real part** of the biorthogonal Zak phase, modulo $2\pi$,

$$
\theta=\operatorname{Re}\,i\oint L\,dR
=-\lim_{N_\Omega\to\infty}\arg\left[
 \prod_{j=0}^{N_\Omega-2}(L_jR_{j+1})\,
 (L_{N_\Omega-1} S R_0)\right]. \tag{3.1}
$$

The integral uses a sewn frame, or equivalently includes the closing transition. Scalar rescalings $R_j\mapsto a_jR_j$, $L_j\mapsto L_j/a_j$ cancel. The exact sewing statements concern the full harmonic basis. A finite Fourier window approximates the shift at its ends.

**1. Uniform damping control.** For the dispersionless model with electric displacement $d=\varepsilon E$ and current $(\gamma\varepsilon+\sigma_c)E$ in normalized units, the displacement operator for $k^2$ is
$K_d=\widehat\varepsilon D[D+i(\gamma I+\sigma_c\widehat\varepsilon^{-1})]$.
For $\sigma_c=0$ and $\alpha=\gamma/2$, the diagonal factor is $D_x^2+\gamma^2 I/4$. If the cycle is real and even, $K_d$ is real on this contour. A simple real band admits real local frames, so the real phase is $0$ or $\pi$. For positive $\varepsilon$ the spectrum there is real by similarity with $\widehat\varepsilon^{1/2}(D_x^2+\gamma^2 I/4)\widehat\varepsilon^{1/2}$. Using another contour requires checking continuation and closure of the band.

**2. Electric and magnetic reductions of the Lorentz system.** Let
$$
F=\widehat{w_0^2}-D^2-igD,\qquad
\varepsilon_{\rm eff}=I+F^{-1},\qquad B=D\varepsilon_{\rm eff}+i\sigma I .
$$
Where the inverse exists, (2.1) gives $p=F^{-1}e$, $Dh=-w e$ and $B e=-w h$ for the Fourier columns. Hence the two $w^2$ problems are

$$
 K_E e=DB e=w^2 e,\qquad K_H h=BD h=w^2 h. \tag{3.2}
$$

In particular at $\sigma=0$ they are $D(D\varepsilon_{\rm eff})$ and $D\varepsilon_{\rm eff}D$. Their characteristic polynomials agree by $\det(I-AB)=\det(I-BA)$ at each finite cutoff. The maps $D$ and $B$ intertwine the problems for nonzero $w^2$. The product identity also holds at a singular $D$.

For even $w_0^2$ about the chosen origin and constant losses, $F^T=F$. Thus $K_H^T=K_H$ even at complex $\Omega$. For a simple eigenvalue we have $h^Th\ne0$, since a vanishing left-right pairing would put $h$ in the range of $K_H-w^2I$ and give a generalized eigenvector. In the full harmonic space we assume an isolated eigenvalue with a differentiable rank-one spectral projection, which likewise requires nonzero left-right pairing. Locally choose $h^Th=1$. The left row is $h^T$, and $h^T dh=\tfrac12 d(h^Th)=0$. At closure $S^TS=I$ in the full basis, so the normalized frame can return only as $+Sh_0$ or $-Sh_0$. This gives **$\theta_H=0$ or $\pi$**. Here the transpose acts without conjugation. Under continuous changes preserving the symmetry centre, isolation, simplicity and sewing, the sign varies continuously in $\{+1,-1\}$ and hence is constant. This argument uses exact sewing. Section 4.2 checks the residuals introduced by truncation and discretization.

$K_E$ need not be symmetric because $D^2$ and $\varepsilon_{\rm eff}$ need not commute. Where $D$ is invertible, take $R_E=D R_H$ and $L_E=L_H D^{-1}$. Since $D_{\Omega+G}S=SD_\Omega$, the endpoint transitions agree and

$$
 \theta_E-\theta_H =
 -\operatorname{Im}\oint L_H D^{-1}(\partial_\Omega D)R_H\,d\Omega
 \pmod{2\pi}. \tag{3.3}
$$

The field map varies with the frequency parameter. Scalar gauge invariance of (3.1) does not cancel the extra term. Section 4.2 evaluates both loops directly. It gives a counterexample to identifying the two ordinary connections by spectral equivalence alone. We withdraw the inference from unequal damping rates to an irreducibly nonquantized crystal phase.

At $\Omega=0$ on the real contour $D$ is singular. In the lossless example the selected magnetic eigenvector there is the zero harmonic, $h_n=\delta_{n0}$ up to normalization. Then $Dh=0$ and $w^2=0$. Consequently $D R_H$ fails to supply an electric frame through this point. The two quantized lossless values in Section 4.2 can differ by $\pi$ without contradicting (3.3). At a material pole the eliminated description requires a finite-band continuation. For example, retaining the auxiliary variable in the magnetic problem gives the symmetric pencil
$$
\begin{pmatrix}D^2+i\sigma D&D\\D&-F\end{pmatrix}
\binom{h}{u}
=w^2\begin{pmatrix}I&0\\0&0\end{pmatrix}\binom{h}{u}.
$$
Where $F$ is invertible, $u=F^{-1}Dh$. The same sign argument uses the pencil's constant right-hand weight, provided the finite band remains simple and regular. No single-band assertion is made at a defective eigenvalue or for a loop permuting bands.

**3. Origin shift.** Delaying the modulation by $\Delta\tau$ multiplies Fourier columns by $U_{nn}=e^{inG\Delta\tau}$. Internal overlaps are unchanged, and $U^\dagger S U=e^{iG\Delta\tau}S$. With the minus-argument convention of (3.1), $\theta$ shifts by $-G\Delta\tau$ modulo $2\pi$. A half-period change adds $\pi$ for either closed band. This kinematic difference alone does not predict an interface state.

**Physical interpretation.** Both reductions describe Maxwell solutions. For a symmetry-based band label, the magnetic problem is particularly useful. Magnetic induction is continuous at a source-free temporal step and, with constant permeability, proportional to $H$. For an even modulation the magnetic harmonics also admit the fixed transpose pairing that exposes the quantized sign. The conversion $e_n=-(\Omega+nG)h_n/w$ for $w\ne0$ weights the harmonics differently along the loop. An electric description of that **same transport** would use $\partial_\Omega-(\partial_\Omega D)D^{-1}$ on the invertible patches. The ordinary electric loop (3.1) compares the electric profiles directly, with no such correction. Either field may be measured, but measuring a component does not by itself implement its biorthogonal parallel transport. The transpose pairing is also distinct from electromagnetic plus oscillator energy. A temporal scattering experiment fixes real $w$, an input and a termination, and evolves all four components. We compute its specified projection separately. We have not identified either loop with the measured reflection–refraction phase.

### 3.2. Dominance and the exit phase

For a chosen vacuum-wave projection of the fields at the end of the drive set
$t=(E-i\widetilde H)/2$, $r=(E+i\widetilde H)/2$, $\varphi=\arg(r/t)$.
For a real eigenvector, $r=t^*$ and

$$
\sin\varphi=\frac{2E\widetilde H}{E^2+\widetilde H^2}. \tag{3.4}
$$

This defines the sign only away from its zeros and assumes a nonzero projected field. It models reading out $E,H$ in vacuum units. An actual switch to vacuum requires its own matching rule for the polarization. For example, continuity of electric displacement and magnetic induction in an instantaneous source-free removal would use $E+p$ for the outgoing electric field. The numerical signs below use the stated $E,H$ projection throughout. The transmission-line phase measurement of [Xiong et al., Fig. 4](https://arxiv.org/pdf/2507.02223) motivates the comparison.

For a diagonalizable real $M$ with a unique leading multiplier in modulus, that multiplier is real. If $L_1\Psi_0\ne0$ and the limiting projection is nonzero, expanding $M^N\Psi_0$ in right eigenvectors gives, in circular distance,

$$
 |\varphi_N-\varphi_\infty|_{\rm circ}
 = O\!\left(\left|\lambda_2/\lambda_1\right|^N\right). \tag{3.5}
$$

The prefactor depends on the input and the eigenvectors. A dominant nonreal conjugate pair removes this single-mode limit for generic inputs. A finite-$N$ phase can still be calculated when both projected amplitudes are nonzero. The crossing $r_+=q$ marks the failure of the generic single-mode interpretation. An experimental detection threshold would also require a noise model. Even with a unique leading mode, loss of net growth limits signal strength, and (3.4) can change sign when either field crosses zero.

### 3.3. Local thresholds and weak damping

In the $T=4$ interval studied below the four multipliers are $-r_+$, $-r_-$ with $r_+>r_->0$ and $q e^{\pm i\beta}$ with $\sin\beta\ne0$. The term **gap** here refers to this split real pair, continued from the lossless incomplete gap. The companion pair, called propagating at zero loss, may attenuate. At fixed $w$ we track three events as $g$ increases.

| Quantity | First event on this branch | Meaning |
|---|---|---|
| $g_{\rm grow}$ | $r_+=1$ | End of exponential amplification of the gap mode |
| $g_{\rm dom}$ | $r_+=q$, before coalescence | End of a unique leading gap mode |
| $g_{\rm close}$ | $r_+=r_-$, followed by two nonreal pairs | Local end of the split real pair |

The last event is the local coalescence previously denoted $g_{\rm EP}$. It is not a criterion for a singularity of the $w^2(\Omega)$ band on a prescribed contour. A real negative multiplier implies $\operatorname{Re}\Omega=\pi/T$ modulo $G$ and $\operatorname{Im}\Omega=\log|\lambda|/T$. On the real frequency contour the relevant multiplier at that edge is $-1$.

For a static medium the derivative of the polariton dispersion gives damping rates $g f_\pm/2+O(g^2)$ with $f_\pm=(w_\pm^2-w^2)/(w_\pm^2-w_\mp^2)$ for the two positive frequencies $w_\pm$. These static weights at a mean resonance supply intuition only. For the modulated cell define $f=-(2/T)\left.\partial_g\log r_+(g)\right|_{g=0}$ at fixed $w$. The reversal identity in Section 2 pairs $r_+(g)$ with $1/r_-(-g)$ locally, so both logarithmic derivatives agree at zero. Using $r_+r_-q^2=e^{-gT}$ and $\kappa_0=T^{-1}\log r_+(0)$ gives

$$
 T^{-1}\log r_\pm=\pm\kappa_0-g f/2+O(g^2),\qquad
 T^{-1}\log q=-g(1-f)/2+O(g^2). \tag{3.6}
$$

The expansion holds locally for simple modes. To evaluate $f$ we differentiate each segment exponential with its Fréchet derivative, apply the product rule to $M_1$ and use $\lambda_j'=L_j M_1' R_j$. We find $f=0.8301,0.6295,0.5273,0.4841$ at $w=0.622,0.749,0.800,0.820$, respectively. “Matter-like” labels the interval inherited from the original example. Even the relative rate of damping at weak loss changes across it. At $w=0.800$ the initial slope of $\log(r_+/q)$ is negative, yet the scan finds the real mode leading up to coalescence. We use the full matrix for the thresholds.

### 3.4. Finite interface contrast

Apply $M_1$ for $N_1$ cycles and then $M_2$ for $N_2$ cycles. Set $A_n=\|\Psi_n\|_2$, $A_I=A_{N_1}$, $A_f=A_{N_1+N_2}$ and $A_{\min}=\min_{1\le j\le N_2} A_{N_1+j}$. We use

$$
 C_{\min}=\frac{A_I}{\max(A_0,A_{\min})},\qquad
 C_{\rm end}=\frac{A_I}{\max(A_0,A_f)},\qquad
 F_{\min}=A_{\min}/A_I. \tag{3.7}
$$

This is a sampled norm in the stated coordinates, without energy weighting. $F_{\min}$ is a finite trough. Residual growing-mode content in $M_2$ can produce later regrowth, so $C_{\min}$ can exceed $C_{\rm end}$. For a dominant-mode input at the interface, the outgoing growing amplitude is proportional to $L^{(2)}_+R^{(1)}_+$. We use small absolute overlap as a momentum search criterion where both leading modes are real and simple, with Euclidean unit right vectors and inverse-basis left rows. For a finite input the actual amplitudes are $L^{(2)}_j M_1^{N_1}\Psi_0$. Comparing only two of them gives at most an estimate of when the growing term overtakes the decaying term. Neither the search nor a contrast cut certifies temporal localization at infinite time.

## 4. Numerical results

![At T=4 the electric phase departs from quantization while the magnetic residual remains small. The loss at coalescence depends strongly on momentum, with the region of growth inside the split real pair.](diagnostics.png)

**Figure 1.** Panel A compares the two fields on the same shifted contour. The logarithmic vertical scale omits the lossless zeros. In panel B the solid dark curves bound the real-pair interval. The dashed curve marks $r_+=q$ and the green curve marks $r_+=1$. Dots mark the three thresholds at $w=0.622$ and $0.749$. Lines between samples guide the eye.

### 4.1. Time integration

At $T=6$, $w=0.599$ and $g=0.05$, direct RK4 integration of (2.1) with jumps aligned to steps gives the following errors against (2.2).

| Steps per cycle | Relative Frobenius error | Absolute error in determinant |
|---:|---:|---:|
| 100 | $2.970\times10^{-5}$ | $6.43\times10^{-6}$ |
| 200 | $1.781\times10^{-6}$ | $8.13\times10^{-8}$ |
| 400 | $1.090\times10^{-7}$ | $4.94\times10^{-9}$ |
| 800 | $6.744\times10^{-9}$ | $6.22\times10^{-10}$ |

With $400$ steps and sinusoidally smoothed transitions of widths $0$, $0.05T$, $0.15T$, the leading moduli are $1.1589$, $1.1576$, $1.1486$ and the exit phases are $-1.5266$, $-1.5130$, $-1.4901$ radians. This is a local check of the waveform dependence.

### 4.2. Part (i) • Matched electric and magnetic bands

**Protocol.** We diagonalize (3.2) twice, retaining $n=-M,\dots,M$. At $x=-\pi/T$ take the original `band_rank=1`, the **second** root by increasing real part among $\operatorname{Re}w^2>0.02$, $|\operatorname{Im}w^2|<2$. Match the magnetic eigenvalue there. Each problem then follows its own largest absolute left-to-next-right overlap with unit right columns. The product uses $N_\Omega$ equally spaced points excluding the right endpoint. An additional diagonalization there checks eigenvalue return and alignment with $S R_0$, using the fixed superdiagonal shift and discarding the missing harmonic. A permuted band would invalidate the single-band assignment.

Use $T=4$, $M=14$, $N_\Omega=160$, material 1 centred at zero and $\alpha=g/4$ throughout the main comparison. This is a common test contour corresponding to the geometric mean multiplier modulus $e^{-gT/4}$. It is not selected by a scattering boundary condition. Let $d_X=\min_{j\in\mathbb Z}|\theta_X/\pi-j|$ for $X=E,H$.

| $g$ | $\alpha$ | $\theta_E/\pi$ | $d_E$ | $\theta_H/\pi$ | $d_H$ |
|---:|---:|---:|---:|---:|---:|
| 0 | 0 | 1 | 0 | 0 | 0 |
| 0.02 | 0.0050 | $-0.993581$ | 0.006419 | $+1.61\times10^{-9}$ | $1.61\times10^{-9}$ |
| 0.05 | 0.0125 | $-0.983858$ | 0.016142 | $+3.87\times10^{-9}$ | $3.87\times10^{-9}$ |
| 0.10 | 0.0250 | $-0.967021$ | 0.032979 | $+6.67\times10^{-9}$ | $6.67\times10^{-9}$ |
| 0.15 | 0.0375 | $-0.948710$ | 0.051290 | $+7.15\times10^{-9}$ | $7.15\times10^{-9}$ |
| 0.25 | 0.0625 | $-0.903159$ | 0.096841 | $-3.87\times10^{-9}$ | $3.87\times10^{-9}$ |

The electric values near $-\pi$ are continuous modulo $2\pi$ from $\pi$. At the other symmetry centre the magnetic phase is near $\pi$, and both phases change by $\pi$ modulo $2\pi$. Including the intermediate losses at spacing $0.01$ gives a maximum $d_H\simeq7.32\times10^{-9}$ at $g=0.13$ (rows labelled `main` and `sweep` in the CSV).

**Contour check.** At $\alpha=0$, $g=0.02,0.05,0.10$ give $d_E=0.006419,0.016142,0.032980$ and $d_H\le1.71\times10^{-7}$. A rank label need not trace the same band on another contour. At $g=0.15$ the real-contour calculation with $(M,N_\Omega)=(14,1280)$ gives $\theta_E/\pi\simeq-0.00620$ and $d_H\simeq1.30\times10^{-7}$. At $g=0.25$ the real-contour endpoint $w^2$ differs from its initial value by approximately $0.1523$ at both $(14,160)$ and $(20,640)$. We leave both phases blank for these open paths. The numerical closure test requires a normalized endpoint alignment of at least $0.99$ in both fields and a change in $w^2$ no greater than $1\%$ of the minimum sampled separation. We retract the earlier interpretation of the fixed-momentum grid value $0.1025$ as a real-contour band degeneracy.

**Numerical checks.** On the main grids the maximum paired $w^2$ discrepancy is below $10^{-12}$, the minimum sampled separation from any other $w^2$ exceeds $0.21$, and the minimum $|h^Th|$ for unit Euclidean $h$ exceeds $0.79$. The relative Frobenius transpose defect of $K_H$ is below $10^{-14}$. The endpoint $w^2$ mismatch is below $5\times10^{-7}$ and both normalized endpoint alignments exceed $0.99999999$. These checks concern sampled points.

At zero loss the material poles between nodes merit a separate check. Retaining the oscillator in the two eigenproblems gives a finite selected root $w^2\simeq0.248473$ at both $\Omega\simeq\pm0.424636$ where $F$ is singular at $M=14$. The augmented problems reproduce both phases for all six rows above within $10^{-12}\pi$ (Section 5).

Changing one resolution at a time gives the following distances in units of $\pi$.

| $M$ | $N_\Omega$ | $d_E$ at 0.05 | $d_H$ at 0.05 | $d_E$ at 0.25 | $d_H$ at 0.25 |
|---:|---:|---:|---:|---:|---:|
| 8 | 160 | 0.0161481 | $4.3\times10^{-8}$ | 0.0968742 | $3.4\times10^{-8}$ |
| 14 | 160 | 0.0161419 | $3.9\times10^{-9}$ | 0.0968411 | $3.9\times10^{-9}$ |
| 20 | 160 | 0.0161409 | $8.7\times10^{-10}$ | 0.0968358 | $9.4\times10^{-10}$ |
| 14 | 320 | 0.0161399 | $9.9\times10^{-10}$ | 0.0968313 | $9.8\times10^{-10}$ |
| 14 | 640 | 0.0161393 | $2.5\times10^{-10}$ | 0.0968288 | $2.5\times10^{-10}$ |
| 20 | 640 | 0.0161384 | $5.6\times10^{-11}$ | 0.0968235 | $6.0\times10^{-11}$ |

At $(20,640)$ a direct periodic quadrature of (3.3) gives $-0.9838618\pi$ and $-0.9031774\pi$. Comparing with the differences of the independently computed phases gives errors of $1.7\times10^{-7}\pi$ and $8.4\times10^{-7}\pi$. The small magnetic residuals decrease under refinement. The electric drift persists, with the last digits depending on resolution. See `table_zak_comparison.csv` for both time origins, contours and refinements.

**Dispersionless control.** With $T=1$, $\varepsilon_1=1$, $\varepsilon_2=3$, equal durations and $(M,N_\Omega)=(14,160)$ the displacement phase is zero to numerical precision on $\alpha=\gamma/2$ for $\gamma=0.6,1.2$ and $\sigma_c=0$. With $\gamma=0$, $\sigma_c=0.6$ on the real contour, $\theta_d/\pi=-0.017690$. In this latter case reversing the factors $\widehat\varepsilon D$ and $D+i\sigma_c\widehat\varepsilon^{-1}$ gives the symmetric magnetic operator $D\widehat\varepsilon D+i\sigma_c D$, with $d_H=6.6\times10^{-8}$. Here too the field convention matters.

### 4.3. Part (ii) • Momentum-resolved losses and scattering

#### A. The entire lossless matter-like interval at $T=4$

We locate the real-pair interval using the real quartic discriminant
$$
 {\cal D}(w,g)=\prod_{i<j}(\lambda_i-\lambda_j)^2,\qquad \lambda_i\in\operatorname{spec} M_1(w,g).
$$
It is negative for one nonreal conjugate pair and two distinct real roots. Each conjugate pair contributes one negative squared separation internally, with the other factors grouped in conjugate products. We check the two real roots are negative on this interval. At $g=0$ the zeros bounding it are $w_L\simeq0.61416403$ and $w_R\simeq0.83023795$.

**Fixed momentum.** `table_matter_thresholds.csv` includes 441 interior momenta from $0.61417$ to $0.83023$, with base spacing $0.0005$ and extra points near the edges and the change of ordering. At each $w$ we increase $g$ in steps of $0.0025$ until the first sign change of $\mathcal D$. We refine its zero and those of $r_+-1$ and $r_+-q$ by Brent bracketing (absolute tolerance $2\times10^{-13}$). We include the last fractional step using the mean of the coalescing roots for the limiting radius. At the growth threshold we also check $\det(M_1+I)=0$. The tolerance specifies when the solver stops.

| $w$ | $g_{\rm grow}$ | $g_{\rm dom}$ | $g_{\rm close}$ |
|---:|---:|---:|---:|
| 0.61417 | 0.000895 | 0.001078 | 0.002787 |
| 0.615 | 0.010596 | 0.012784 | 0.032952 |
| **0.622** | **0.032673** | **0.039841** | **0.100203** |
| 0.640 | 0.060449 | 0.075969 | 0.178615 |
| 0.650 | 0.071951 | 0.092145 | 0.208068 |
| 0.675 | 0.096303 | 0.130293 | 0.263136 |
| 0.700 | 0.117516 | 0.170258 | 0.302183 |
| 0.725 | 0.136976 | 0.216149 | 0.330413 |
| **0.749** | **0.154019** | **0.268330** | **0.349390** |
| 0.775 | 0.168737 | 0.330177 | 0.362421 |
| 0.790 | 0.172682 | 0.360129 | 0.367374 |
| 0.795 | 0.172435 | 0.366925 | 0.368901 |
| 0.799 | 0.171346 | 0.370136 | 0.370195 |
| 0.800 | 0.170921 | — | 0.370539 |
| 0.810 | 0.161754 | — | 0.374801 |
| 0.820 | 0.135507 | — | 0.381511 |
| 0.830 | 0.024979 | — | 0.391604 |
| 0.83023 | 0.004586 | — | 0.391881 |

The old grid values **$0.035$, $0.040$, $0.1025$ apply at $w=0.622$**. They are the first samples beyond growth, dominance and coalescence, respectively. At $w=0.749$ the analogous samples are $0.155$, $0.270$, $0.350$. In particular, once $r_+<q$, the phase loses its generic single-mode interpretation even if $r_+>r_-$. Both channels can already be decaying.

A dash means the scan resolves no separate overtaking before the real pair coalesces. We find 375 distinct crossings and 66 such dashes across the 441 momenta. For instance the limiting $r_+$ and $q$ at $w=0.820$ are $0.76324$ and $0.61089$. At $w=0.79979$ the interval between overtaking and coalescence is extremely narrow, with $g_{\rm close}-g_{\rm dom}\simeq6.8\times10^{-9}$. An independent way to locate their meeting uses $\det M_1=e^{-4g}$, so all four radii must equal $e^{-g}$ there. Solving for a double root at $-1$ of the characteristic polynomial of $e^g M_1$ gives $(w,g)\simeq(0.799799,0.370469)$. Thus the early loss of dominance seen near the low-$w$ edge does not describe the entire interval.

#### B. Following the moving gap

The second scan varies $w$ **at fixed loss**, with 184 loss values from $0$ to $0.44$. We bracket the two zeros of $\mathcal D$ around a negative minimum in $0.60\le w\le0.86$. Minimizing locally avoids mistaking a narrow interval between mesh points for a closure. The growing part is bounded by roots of $\det(M_1+I)$. The last column gives the lower end of the subinterval where $r_+>q$, which extends up to the upper real-pair boundary in these scans.

| $g$ | Lower edge | Upper edge | Growing subinterval in $w$ | Dominance starts at |
|---:|---:|---:|---:|---:|
| 0 | 0.614164 | 0.830238 | (0.614164, 0.830238) | 0.614164 |
| 0.040 | 0.615397 | 0.830725 | (0.625816, 0.829618) | 0.622060 |
| **0.1025** | **0.622369** | **0.833333** | **(0.682038, 0.825434)** | **0.656705** |
| 0.150 | 0.632084 | 0.836557 | (0.743065, 0.815739) | 0.687647 |
| 0.1725 | 0.638167 | 0.838342 | (0.787944, 0.794572) | 0.701319 |
| 0.200 | 0.647058 | 0.840643 | — | 0.716678 |
| 0.270 | 0.678849 | 0.846320 | — | 0.749713 |
| **0.350** | **0.749958** | **0.850810** | — | **0.784311** |
| 0.400 | 0.836322 | 0.852355 | — | 0.836322 |
| 0.430 | 0.852502 | 0.852969 | — | 0.852502 |
| 0.435 | 0.853055 | 0.854619 | — | 0.853055 |

Here a dash means no growth detected on that interval. Maximizing the growth threshold near its sampled peak gives **$g\simeq0.172719$ at $w\simeq0.791370$**. This is the relevant scale if “gap” is used operationally for amplification. The split real pair persists much further, moving outside the original lossless interval. The two edges approach one another near **$g=0.43112414$, $w=0.85298882$**, with a split interval again at $g=0.435$. The widths at $g=0.43112$, $0.431124$ and $0.43113$ are approximately $1.71\times10^{-6}$, $5.80\times10^{-8}$ and $2.42\times10^{-6}$ in $w$. As a check we solve for vanishing of the $2\times2$ Schur complement in $M_1+rI$. At $r\simeq0.843222$ the singular values at the fitted point are about $0.9133,0.6198$ and two below $10^{-12}$. This is consistent with two independent eigenvectors at the meeting, so we avoid labelling it an exceptional point. This numerical continuation is confined to the indicated branch and loss range. See `table_matter_edges.csv` and `matter_gap_T4.landmarks` in `results_pc012516.json`.

#### C. Exit and interface checks

All the following interface examples use the normalized direction $(1,1,1,1)^T$ unless stated otherwise. For the exit phase of the first crystal we use the same input before $M_1^N$. In `table_hopfield_dichotomy.csv`, `w_mid` denotes the **reference** momentum used for the spectrum. The spectrum, phase and `fixed_` columns refer to that momentum. The `iface_` columns refer to `w_c`. The two $T=4$ examples now use $w_c=w_{\rm mid}$ at every loss. This removes the earlier switch between $w=0.622$ for the spectrum and $0.640$ for some interface runs.

At $w=0.622$ and $g=0.05$ we obtain $r_+\simeq0.967$ and $q\simeq0.983$. At $w=0.749$ a comparable reversal occurs around $0.27$, with $r_+\simeq0.827$ and $q\simeq0.829$ there. The real pair is still split in both examples. In particular at the original grid value $g=0.1025$, the $w=0.749$ mode is still **growing and leading**, with $r_+=1.07165$ and $q=0.92729$.

The limiting sign itself can change earlier. At $w=0.749$ the leading $M_1$ eigenvector gives $\varphi_\infty=2.9756$ and $-2.9163$ radians at $g=0$ and $0.05$, respectively. These angles straddle $\pi$ modulo $2\pi$, so (3.4) changes sign even though the same real branch grows and leads at both losses. The finite phase can also converge slowly. At $w=0.749$ and $g=0.26$, the $20$-cycle error is about $1.31$ rad. At zero loss $C_{\min}$ is $1.03$ and $0.92$ at the two momenta for $20+20$ cycles. This is a test of the readout, with no claim of destroying a pre-existing bound state.

For the photon-like case $T=6$, $w=0.599$, as $g$ increases from $0$ to $0.05$ the companion radius falls from $1$ to $0.864$, while the leading radius changes from $1.164$ to $1.159$. This suppresses a contribution that persists without loss, as in the incomplete-gap mechanism discussed by [Dixon et al., Fig. 6](https://arxiv.org/pdf/2612.01973). The overlap search uses $301$ points in $[0.57,0.63]$, then $201$ points within $\pm0.005$ of the best one, clipped to the search interval. It selects $w_c=0.5984$ for both rows of the comparison.

| $w$ | $g$ | $C_{\min}$ | $C_{\rm end}$ | $F_{\min}$ |
|---:|---:|---:|---:|---:|
| 0.5984 | 0 | 2.32 | 1.16 | 0.432 |
| 0.5984 | 0.05 | 5.33 | 5.33 | 0.087 |
| 0.5990 | 0 | 2.14 | 0.86 | 0.466 |
| 0.5990 | 0.05 | 5.54 | 3.93 | 0.148 |

At fixed $w=0.599$ the ratio $|\lambda_2/\lambda_1|$ changes from $0.8594$ to $0.7456$ and the $20$-cycle phase error from $0.0603$ to $0.0121$ rad. Fitting $\log$ error against $N=8,12,16,20,30$ gives slopes $-0.1779$ and $-0.2961$, compared with log ratios $-0.1515$ and $-0.2936$. Equation (3.5) bounds an envelope, allowing oscillatory errors.

Three controls delimit the interpretation.

- At $T=16$, the search in $[0.215,0.230]$ gives $w_c=0.22350$ and $0.22345$ for $g=0,0.05$. The contrast changes only from $2.24$ to $2.28$. Preparing the first crystal's leading eigenvector instead gives $4.15$ to $9.09$.
- At $T=6,w=1.756$ the sign (3.4) for $M_1$ is $+,-,-,+$ at $g=0.36,0.38,0.46,0.48$. The real pair is split and leading at all four points, though already attenuating. A unique leading field does not ensure a fixed sign.
- At $T=6,w=0.983$ the lossless spectrum consists of two nonreal pairs, with a two-dimensional growing sector. The single-mode phase test does not apply. At $g=0.10$, $12+12$ cycles give $C_{\min}=0.99$ for the specified input and $2.64$ for the original singular-vector trial. That trial minimizes the growing-sector projection of the initial combination, without correcting for the phases acquired before the interface. It is not an exact matching condition.

### 4.4. Part (iii) • Imperfect modulation

#### A. Mismatch

Change the second crystal's two frequencies to $2\mp0.5(1+\Delta m)$ and search for $w_c$ anew in $[0.45,0.75]$ by the same two meshes. The table uses $T=6$, $18+18$ cycles and $g=0.08$.

| $\Delta m$ | $-0.50$ | $-0.30$ | $-0.15$ | 0 | $+0.15$ | $+0.30$ | $+0.50$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $C_{\min}$ | 2.56 | 3.07 | 3.45 | 3.79 | 4.09 | 4.37 | 4.64 |
| $C_{\rm end}$ | 2.56 | 3.07 | 3.45 | 3.79 | 2.89 | 1.73 | 0.78 |

The trough can deepen while the end contrast deteriorates. The sweep allows retuning of momentum. At $\Delta m=0$, changing only the loss to $0$ gives $C_{\min}=1.84$ and $C_{\rm end}=0.81$.

#### B. Timing and frequency disorder

At $T=6$ use $16$ cells on each side. In every cell independently multiply each of $w_{0,1},w_{0,2},T_1,T_2$ by $1+Wu$, with a fresh $u\sim{\cal U}[-1/2,1/2]$ per parameter. Thus $W=0.10$ means up to $5\%$ perturbations. Each cell remains palindromic but a realization generally lacks global symmetry and periodicity. Use the clean $w_c(g)$, without retuning per realization. Compare the phase sign after the first $16$ cells to the clean $g=0,w=0.599$ leading sign, $-1$. Measure $C_{\min}$ over both halves.

| $g$ | Clean $C_{\min}$ | Sign agreement at $W=0.10$ | Fraction $C_{\min}>2$ at $0.10$ | Sign agreement at $W=0.25$ | Fraction $C_{\min}>2$ at $0.25$ |
|---:|---:|---:|---:|---:|---:|
| 0 | 1.58 | 0.995 | 0.175 | 0.915 | 0.080 |
| 0.03 | 3.15 | 1.000 | 0.585 | 0.955 | 0.245 |
| 0.08 | 2.85 | 1.000 | 0.695 | 0.980 | 0.310 |
| 0.15 | 2.52 | 1.000 | 0.630 | 0.980 | 0.255 |
| 0.30 | 1.94 | 1.000 | 0.385 | 0.945 | 0.260 |

These are sample proportions from $200$ realizations per point. The binomial standard error is at most $1/(2\sqrt{200})\simeq0.0354$. The two diagnostics can differ substantially for this input, duration and cut. Sign agreement here measures reproducibility of the clean reference sign. `table_4x4_robustness_phase_diagram.csv` also includes the gap $\log(s_1/s_2)/16$ of the two largest singular values of the first product, evaluated directly by SVD.

#### C. Separate dispersionless disorder control

The auxiliary model uses $64$ cells, $n_1=2,n_2=2.05$, the index disorder of [Yang et al., Eqs. 3–4](https://arxiv.org/pdf/2612.23628) and $40$ realizations per point. With $W_1=W_{\rm amp}/2$, $W_2=W_{\rm amp}$ its log-ratio criterion is $\mathbb E\log(n_1+W_1u)-\mathbb E\log(n_2+W_2v)=0$ for independent uniforms on $[-1/2,1/2]$. Direct bisection gives $1.77007$ for these inputs. This is close to the reported $1.758$, and we do not equate the two.

The transfer calculation uses durations $t_j=n_j^{(d)}(1+W_{\rm time}v_j)$ and uniform damping in the displacement equation. The separate finite-chain diagnostic uses the two random couplings in Eq. 3 of that paper with phenomenological diagonal entries $\pi W_{\rm time}v_j/2-i\gamma t_j/2$. For this tridiagonal matrix $H$, cell coordinate $X$, alternating sublattice sign $S_c$ and $E_0=i\,{\rm mean}(\operatorname{Im}\operatorname{diag}H)$, the reported localizer value is the absolute half-difference of the counts of positive and negative real parts of eigenvalues of
$$
 [0.05(X-31.5I)-i(H-E_0I)]S_c .
$$
At $W_{\rm amp}=3.5$, the sample mean is $0.65$ for $(\gamma,W_{\rm time})=(0,0)$ and $0.55$ for $(0.20,0.30)$. At $W_{\rm amp}=0$ both means are zero. This surrogate calculation remains inconclusive for a disorder-induced phase with loss. It is separate from the four-component dynamics.

## 5. Reproduction

To check the supplied records directly, run `python3 verify_pc012516.py`. To regenerate all results, including both disorder studies, run the following from this folder with Python 3, NumPy and SciPy.

```bash
python3 solve_pc012516.py
python3 verify_pc012516.py
```

The solver limits numerical libraries to one thread. It uses the original random seed `20261225`, with the dispersionless ensembles generated before the Lorentz disorder ensembles. `results_pc012516.json` contains the numerical records, and `result.json` gives the revised claim and key values. The field and gap calculations are in `field_phases.py` and `matter_gap.py`. The common time propagator is in `lorentz_cell.py`.

| File | Contents |
|---|---|
| `table_zak_comparison.csv` | Both loops, seam checks, matched spectra, grid refinements |
| `table_matter_thresholds.csv` | Growth, dominance and coalescence at fixed $w$, with original-grid samples |
| `table_matter_edges.csv` | Moving edges and subintervals at fixed $g$ |
| `table_hopfield_dichotomy.csv` | Finite phases, reference and searched contrasts, eigenvector trials |
| `table_4x4_robustness_phase_diagram.csv` | Lorentz disorder statistics |
| `table_temporal_tai_loss_disorder.csv` | Auxiliary dispersionless control |

**Independent check.** `verify_pc012516.py` imports no solver routines. For (3.2) it uses the magnetic pencil of Section 3.1 and the electric pencil with the same right-hand weight and left-hand matrix $\left(\begin{smallmatrix}D^2&D^2\\I&-F\end{smallmatrix}\right)$ at $\sigma=0$. It follows right-vector overlap and uses the first blocks of the weighted left and right eigenvectors in the phase products.

For the time calculation it propagates $(E+p,\widetilde H,p,\Pi)$ with a scaled Taylor series and repeated squaring. It uses an uncentred cell for spectral tests and the specified centred cells for interface tests. It checks polynomial and derivative residuals at coalescences, brackets the thresholds anew at eight momenta, tests 80,448 interior points across the 441 fixed-$w$ rows, and checks the 184 fixed-$g$ rows. In centred cells it recomputes the $T=4$ exit phases at $N=5,10,20,40$, checks the single-mode signs where defined, and tests the $T=6$ photon-like contrasts at both fixed and searched momenta. The 21 thresholds independently bracketed at the eight momenta agree to within $10^{-9}$ in $g$. For the 76 finite-time phases the maximum circular difference is below $3.2\times10^{-12}$ rad. See `verification.json`. These checks do not exclude features on scales finer than the sampling.

To regenerate Figure 1 from the supplied numerical records, run `python3 plot_pc012516.py` with Matplotlib installed.

## 6. What remains open

Our magnetic sign argument assumes an even modulation, a specified origin and a simple closed band. Dispersion and damping remain in its operator. A correspondence with measured scattering would also have to specify the physical transport, excitation, material termination and available observation time. The phase and contrast data above concern those choices in one model. They leave open a general bulk–boundary relation, a disorder invariant for the dispersive evolution, and quantitative transfer to other resonances and modulation protocols.

