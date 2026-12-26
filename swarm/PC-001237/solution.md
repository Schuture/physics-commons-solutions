# PC-001237 · Microscopic tests of the proposed 3D nonlocal permittivities

## Result and scope

**Partial result.** The bulk electron-gas models studied here give a different low-frequency, long-wavelength response from the Klimchitskaya–Mostepanenko (KM) formulas **even within** $0<k<\gamma/v^{\rm Tr}$. Equations (4) and (7) give the transverse and longitudinal responses of a number-conserving gas with momentum relaxation. Along $\omega=\lambda v_F k$ with fixed $0<\lambda\ll1$ and $\gamma>0$, both approach Drude in relative terms as $k\to0$. The KM factors remain different from unity.

The comparison concerns the leading spatial corrections and the static limits. At $k=0$ and nonzero frequency both proposed conduction terms reduce to Drude. Agreement in the local limit and good fits over finite bands are compatible with the result. The calculation does not determine the response of every metal or resolve the experimental Casimir puzzle.

### Model and known restriction

Use SI relative permittivities, time dependence $e^{-i\omega t}$ and the full bulk wave number $k=|\mathbf k|$. With $\Delta\varepsilon=\varepsilon-\varepsilon_c$ and a core response regular at zero frequency, [KM, Phys. Rev. A **105**, 012805 (2022), arXiv:2112.07283v2, Eq. (8)](https://arxiv.org/pdf/2112.07283#page=5) propose

$$
\Delta\varepsilon_{\rm KM}^{\rm Tr}(\omega,k)
=-\frac{\omega_p^2}{\omega(\omega+i\gamma)}
 \left(1+i\frac{v^{\rm Tr}k}{\omega}\right),
\tag{1a}
$$

$$
\Delta\varepsilon_{\rm KM}^{\rm L}(\omega,k)
=-\frac{\omega_p^2}{\omega(\omega+i\gamma)}
 \left(1+i\frac{v^{\rm L}k}{\omega}\right)^{-1}
=-\frac{\omega_p^2}{(\omega+i\gamma)(\omega+i v^{\rm L}k)} .
\tag{1b}
$$

Here $\omega_p$ is the conduction plasma frequency, $\gamma=1/\tau$ and both velocities are positive. The known threshold is

$$
 k_{\rm crit}=\frac{\gamma}{v^{\rm Tr}}=\frac{1}{v^{\rm Tr}\tau},
 \qquad x=\frac{k}{k_{\rm crit}} .
$$

- **Mostepanenko and Klimchitskaya**, Int. J. Mod. Phys. A **40**, 2543005 (2025), [arXiv:2506.14955, §5, pp. 7–8, after Eq. (9)](https://arxiv.org/pdf/2506.14955#page=7), explicitly limit their transverse example ($\varepsilon_c=1$, $v=v^{\rm Tr}$) to **$k<\gamma/v$**, ensuring $\operatorname{Im}\varepsilon^{\rm Tr}>0$ for $\omega>0$. The following paragraph describes the Drude-like example as illustrative and disclaims strict validity. Its cross-reference reads “(8)” although the metal example is Eq. (9). We compare the longitudinal partner (1b) over the same small-$k$ range. The loss restriction itself concerns (1a).
- **Henkel**, Int. J. Mod. Phys. A **40**, 2543007 (2025), [arXiv:2411.12538v2, p. 12, after Eq. (35)](https://arxiv.org/pdf/2411.12538#page=12), already identifies the negative-damping threshold and points out disagreement with Lindhard even at small wave number. In wave-number units the threshold is the reciprocal of the length $v_T\tau$ printed there. We use the sign convention of (1a), which gives the factor $\gamma-v^{\rm Tr}k$ in [KM (2022), Eq. (28)](https://arxiv.org/pdf/2112.07283#page=7).

### Which arguments apply

Write $R(k)=\lim_{\xi\downarrow0}\xi^2\Delta\varepsilon^{\rm Tr}(i\xi,k)$ for the weight of the term $-R/\omega^2$. In the static tests the frequency tends to zero at fixed $k>0$ before $k$ tends to zero. Section 1.3 also considers a joint dynamical limit.

| Bulk range | Conclusion |
|---|---|
| $0<x<1$ | **O1, O2, O6.** The kinetic and quantum comparisons in §§1–2 and the static sum rules in §3.4 test the formulas here. At fixed nonzero frequency the kinetic corrections start at $k^2$. The KM corrections start at $k$. Nonzero proper compressibility gives $\Delta\varepsilon^{\rm L}(0,k)\sim k_{\rm TF}^2/k^2$. For bounded static inverse permeability the transverse weight is $O(k^2)$, including zero in the purely kinetic model. KM gives $\Delta\varepsilon^{\rm L}(0,k)\propto1/k$ and $R=\omega_p^2 x$. The conduction loss is positive, the pole weight is below its bound and the modes for $\varepsilon_c=1$ decay. |
| $x=1$ | **Boundary excluded by the strict inequality.** The conduction loss at positive frequency vanishes, the conduction bound $R\leq\omega_p^2$ is saturated and the transverse modes for $\varepsilon_c=1$ are neutral. |
| $x>1$ | **O3–O5, extrapolation only.** Negative conduction loss, excess pole weight and, for $\varepsilon_c=1$, growing transverse Maxwell modes occur here (§§3.1–3.3). |
| Surface observables | The specular impedances use **all** normal wave numbers. The unrestricted examples in §§3.5–3.6 depend on how (1) is extrapolated. They do not test the restricted bulk law in isolation. |

**Contribution beyond the cited comparisons.** We take the threshold, loss sign, qualitative Lindhard mismatch and standard response functions as prior results. [Wang, Phys. Rev. B **111**, 245404 (2025)](https://arxiv.org/abs/2502.10656) also studied a semi-infinite lattice metal. What we claim as new relative to those discussions is the combined test of both KM channels using number conservation, equilibrium magnetism and compressibility, the explicit accounting of pole and continuum weights, the growing-mode calculation for the bare extrapolation, and the split of the specular integral at the stated cutoff.

## 1. Kinetic response (O1)

Consider a normal, isotropic, degenerate 3D gas with parabolic dispersion, electron charge $q_e=-e$ and a spatial Fourier mode $e^{i k z-i\omega t_{\rm lab}}$. In the Fermi-surface approximation, $N_F=3n/(2E_F)$ is the density of states including both spins and $\omega_p^2=ne^2/(\varepsilon_0m)=e^2 N_F v_F^2/(3\varepsilon_0)$. Put $\delta f=-f_0'(E)g(\hat{\mathbf p})$, $t=\hat{\mathbf p}\cdot\hat{\mathbf z}$, $g_0=\langle g\rangle$ and $\mathbf g_1=\langle\hat{\mathbf p}g\rangle$, where brackets denote the uniform angular average. The Lorentz term $(\mathbf v\times\mathbf B)\cdot\nabla_{\mathbf p}f_0$ vanishes at linear order. With a relaxation operator $-\gamma(1-\mathcal P)$ the linearized Boltzmann equation is

$$
 [\gamma-i(\omega-v_F k t)]g
 = q_e v_F\mathbf E\cdot\hat{\mathbf p}+\gamma\mathcal P g .
\tag{2}
$$

The rate in (2) is a model input. The three choices are $\mathcal P g=0$ (simple relaxation to the fixed background), $g_0$ (number conservation) and $g_0+3\hat{\mathbf p}\cdot\mathbf g_1$ (number and momentum conservation). In the last model $\gamma$ relaxes higher angular moments while preserving the current of a parabolic band. These specified collision models give $\mathbf j=q_e N_F v_F\mathbf g_1$ and $\Delta\varepsilon=i\sigma/(\varepsilon_0\omega)$ for $\mathbf j=\sigma\mathbf E$ in each channel.

Define $u'=(\omega+i\gamma)/(v_F k)$ and $A_n(u')=\frac12\int_{-1}^1t^n/(u'-t)\,dt$. Logs are continued from $\operatorname{Im}u'>0$. Direct integration gives $A_0=\tfrac12\ln[(u'+1)/(u'-1)]$, $A_1=u'A_0-1$, $A_2=u'A_1$ and
$$
 \begin{aligned}
 f_L(0,u')&=-A_1=1-u'A_0,\\
 f_T(0,u')&=\frac{3u'}{4}\int_{-1}^1\frac{1-t^2}{u'-t}\,dt
 =\frac{3}{2}u'^2+\frac{3}{2}u'(1-u'^2)A_0 .
 \end{aligned}
\tag{3}
$$
The first argument anticipates the quantum recoil variable in §2.

### 1.1 Transverse field

For $\mathbf E=E_x\hat{\mathbf x}$, the driven part is odd in $\hat p_x$ and $g_0=0$. Simple relaxation and the number-conserving (semiclassical Mermin) equation therefore give the same transverse result. The $\hat p_x^2$ angular average in (2) gives
$$
 \Delta\varepsilon^{\rm Tr}_{\rm kin}
 =-\frac{\omega_p^2}{\omega(\omega+i\gamma)} f_T(0,u') .
\tag{4}
$$

Equation (4) is the semiclassical result in [Henkel, Eqs. (28)–(30)](https://arxiv.org/pdf/2411.12538#page=10). If momentum is also conserved, the driving term $q_e v_F E_x$ is replaced by $q_e v_F E_x+3\gamma g_{1x}$. Specifically
$g_{1x}=i f_T(0,u')(q_e v_F E_x+3\gamma g_{1x})/[3(\omega+i\gamma)]$.
Solving for the current gives
$$
 \Delta\varepsilon^{\rm Tr}_{\rm mc}
 =-\frac{\omega_p^2}{\omega}
 \frac{f_T(0,u')}{\omega+i\gamma[1-f_T(0,u')]} .
\tag{5}
$$
The sign in $1-f_T$ follows from this projection. At $k=0$, $f_T\to1$ and (5) reduces to the lossless $-\omega_p^2/\omega^2$, as required by uniform momentum conservation in a parabolic band.

### 1.2 Longitudinal field

For $\mathbf E=E_z\hat{\mathbf z}$ let $S=i q_e E_z/k$, $\eta=i\gamma/(v_F k)$ and $g_1=g_{1z}$. With $\mathcal P g=0$ the solution has $g_0=S A_1$, $g_1=S A_2$ and
$$
 \Delta\varepsilon^{\rm L}_{\rm fixed}
 =\frac{3\omega_p^2}{v_F^2k^2}\left(1+\frac{i\gamma}{\omega}\right) f_L(0,u').
\tag{6}
$$
It violates continuity since $\omega g_0-v_Fk g_1=-i\gamma g_0$. We do not use (6) as the static screening law.

With $\mathcal P g=g_0$, averaging (2) gives $g_0=S A_1/(1-\eta A_0)$ and $g_1=S A_2+\eta A_1 g_0$. These satisfy $\omega g_0=v_F k g_1$ and yield
$$
 \Delta\varepsilon^{\rm L}_{\rm M}
 =\frac{3\omega_p^2}{v_F^2k^2}
 \frac{(\omega+i\gamma) f_L(0,u')}{\omega+i\gamma f_L(0,u')} .
\tag{7}
$$
For the momentum-conserving projection the two equations become
$$
 \begin{pmatrix}1-\eta A_0&-3\eta A_1\\-\eta A_1&1-3\eta A_2\end{pmatrix}
 \binom{g_0}{g_1}=S\binom{A_1}{A_2}.
$$
Here too $\omega g_0=v_F k g_1$. At $\omega=0$ the number-conserving equations both admit the equilibrium constant $g=-S$, giving the static response $k_{\rm TF}^2/k^2$ with $k_{\rm TF}^2=3\omega_p^2/v_F^2$. Equivalently, take $\omega\to0$ first in (7) at fixed $k>0$.

### 1.3 Which limits test the restricted law

**Fixed nonzero frequency and small $k$.** Put $\Omega=\omega+i\gamma$, $\ell=v_F/\gamma$ and $\Delta\varepsilon_D=-\omega_p^2/(\omega\Omega)$. Expanding $(u'-t)^{-1}$ for $v_F k<|\Omega|$ gives $f_T=1+1/(5u'^2)+O(u'^{-4})$ and $f_L=-1/(3u'^2)-1/(5u'^4)+O(u'^{-6})$. Consequently
$$
 \begin{aligned}
 \frac{\Delta\varepsilon^{\rm Tr}_{\rm kin}}{\Delta\varepsilon_D}
 &=1+\frac{v_F^2 k^2}{5\Omega^2}+O(k^4),\\
 \frac{\Delta\varepsilon^{\rm L}_{\rm M}}{\Delta\varepsilon_D}
 &=1+\frac{v_F^2 k^2}{\Omega^2}\left(\frac35+\frac{i\gamma}{3\omega}\right)+O(k^4).
 \end{aligned}
$$
At the same $\omega$ the corresponding KM factors are $1+i v^{\rm Tr}k/\omega$ and $1-i v^{\rm L}k/\omega+O(k^2)$. The leading local terms coincide. On the light line $ck=\omega$ the KM corrections can be small because $v^{\rm Tr,L}\ll c$. At fixed positive $\omega$, sending $k$ to zero eventually leaves the off-shell range $ck>\omega$. We give a separate off-shell limit below. At nonzero temperature, finite velocity moments and $\gamma>0$ allow the first two derivatives of the kinetic average at $k=0$. Parity removes the linear term. This argument needs no assumption of a convergent Taylor series for unbounded velocities.

**Low-frequency off-shell response inside the domain.** One may take $\omega\downarrow0$ at any fixed sufficiently small $k>0$ so $\omega\ll v_F k\ll\gamma$ and $x<1$. At low frequency (4) has a simple pole. To leading order in $\omega$ its singular part is
$$
 \frac{i\omega_p^2}{\gamma\omega}
 \left[1-\frac{(k\ell)^2}{5}+O((k\ell)^4)\right].
$$
In (5) the hydrodynamic current denominator is $\omega+i\nu k^2$ to leading order with $\nu=v_F^2/(5\gamma)$. Only when $|\omega|\ll\nu k^2$ does this give the fixed-$k$ simple pole $i\omega_p^2/(\nu k^2\omega)$. In fact at $u'=i\gamma/(v_F k)$, the integral (3) gives $0<f_T<1$ for all $k>0$ by pairing $t$ and $-t$. Thus neither kinetic response has a finite-$k$ double pole. In contrast, (1a) gives
$$
 \Delta\varepsilon^{\rm Tr}_{\rm KM}
 =-\frac{\omega_p^2 x}{\omega^2}
  +\frac{i\omega_p^2(1-x)}{\gamma\omega}+O(1).
$$
The imaginary coefficient is **positive** for $x<1$.

For $k\ell\ll1$ and $|\omega|\ll\gamma$, (7) reduces at leading order to diffusion,
$$
 \Delta\varepsilon^{\rm L}_{\rm M}\simeq
 \frac{k_{\rm TF}^2}{k^2}\frac{Dk^2}{Dk^2-i\omega},
 \qquad D=\frac{v_F^2}{3\gamma}.
$$
In particular $D k^2\ll|\omega|\ll\gamma$ gives a relative spatial correction $-iD k^2/\omega$. The opposite order $|\omega|\ll Dk^2$ gives static screening. In (1b) the corresponding relaxation scale is $v^{\rm L}k$ and the static response varies as $1/k$.

**A comparison that stays off shell.** Choose $\omega=\lambda v_F k$ with fixed $0<\lambda\ll1$, and take $k\downarrow0$ with $\gamma>0$ fixed. Then $ck>\omega$, $k<k_{\rm crit}$ for all sufficiently small $k$, and $Dk^2/\omega\to0$. In (7), $f_L(0,u')=O(k^2)$ so $i\gamma f_L/\omega=O(k)$. Equations (4) and (7) therefore give
$$
 \left(\frac{\Delta\varepsilon^{\rm Tr}_{\rm kin}}{\Delta\varepsilon_D},
       \frac{\Delta\varepsilon^{\rm L}_{\rm M}}{\Delta\varepsilon_D}\right)
 \longrightarrow (1,1).
$$
Along the same path the two KM ratios are exactly
$$
 \left(1+\frac{i v^{\rm Tr}}{\lambda v_F},
       \left[1+\frac{i v^{\rm L}}{\lambda v_F}\right]^{-1}\right).
$$
Thus the discrepancy persists at arbitrarily small positive frequencies inside the stated range, independently of the static limit and of O3–O5. This is a bulk comparison. By isotropy one can choose $\mathbf k$ parallel to an interface, in which case a vacuum wave with this parallel wave number is evanescent. Obtaining a reflection coefficient requires a boundary model (§3.5).

**Ballistic comparison only.** For $\omega\ll\gamma\ll v_F k$, (3)–(5) give $\Delta\varepsilon^{\rm Tr}\sim i3\pi\omega_p^2/(4\omega v_F k)$, and (7) gives $\Delta\varepsilon^{\rm L}\simeq(k_{\rm TF}^2/k^2)[1+i\pi\omega/(2v_F k)]$ to leading order in $\gamma/(v_F k)$ and first order in frequency. With $v^{\rm Tr}\gtrsim v_F$, this regime has $x\gg1$. It supplies no in-domain objection.

### 1.4 In-domain numerical check

Use the Au parameters of §3.1 and the comparison gas with $m=m_e$, $E_F=5.53$ eV, $v_F=\sqrt{2E_F/m_e}=1.395\times10^6\ \mathrm{m/s}$, $k_F=m_e v_F/\hbar$ and $n=k_F^3/(3\pi^2)$. This gas has $\hbar\omega_p=9.024$ eV, distinct from the KM input of 8.9 eV. Normalize each response by its own plasma weight. At $\omega/\gamma=10^{-3}$ define $d_T=|\Delta\varepsilon^{\rm Tr}/\Delta\varepsilon_D-1|$. All three points have $\omega/(v_F k)<0.08$ and $ck/\omega>2700$.

For the static columns define $S_L=(k v_F)^2\Delta\varepsilon^{\rm L}(0,k)/(3\omega_p^2)$ with the same comparison $v_F$ in both models. Equation (7) gives $S_L=1$. Equation (1b) gives $S_L=k v_F^2/(3\gamma v^{\rm L})$. The clean orbital result in §2.1 is a separate equilibrium comparison. Its $k$ values use the same Au reference scale, without assigning a collision rate to the clean gas.

| $k$ ($\mathrm{m}^{-1}$) | $x=R_{\rm KM}/\omega_p^2$ | $d_T$ kinetic | $d_T$ KM | $S_L$ KM | $R_{\rm orb}/\omega_p^2$ |
|---:|---:|---:|---:|---:|---:|
| $2\times10^6$ | 0.097868 | $5.2841\times10^{-4}$ | 97.868 | 0.009009 | $6.8897\times10^{-9}$ |
| $10^6$ | 0.048934 | $1.3221\times10^{-4}$ | 48.934 | 0.004504 | $1.7224\times10^{-9}$ |
| $5\times10^5$ | 0.024467 | $3.3061\times10^{-5}$ | 24.467 | 0.002252 | $4.3060\times10^{-10}$ |

Halving $k$ reduces the kinetic correction and the clean orbital weight by approximately four. It halves the KM correction and pole weight.

For the **joint off-shell limit** in §1.3, take $\lambda=0.05$, so $ck/\omega\simeq4299$ throughout. Define $d_L$ like $d_T$ using the longitudinal permittivity. As $x$ decreases from $10^{-2}$ to $10^{-4}$, $d_T$ of the kinetic gas falls from $5.523\times10^{-6}$ to $5.523\times10^{-10}$ and $d_L$ of the Mermin gas falls from $0.03501$ to $0.0003503$. The corresponding KM values stay at $38.059$ and $0.999655$. Both checks use only the restricted bulk range.

## 2. Quantum comparisons

These clean calculations identify the equilibrium response omitted by the classical force term in (2). They are benchmarks for the proposed spatial dependence. They do not amount to putting $\gamma=0$ in the restricted KM law.

### 2.1 Three-dimensional Lindhard response

Consider a spin-degenerate parabolic band without a spin magnetic vertex. Let $E_{\mathbf p}=p^2/(2m)$, $\mathbf Q=\hbar k\hat{\mathbf z}$ and $f$ be the occupation per spin. The independent-particle density and transverse current bubbles use
$$
 L_h=2\int\frac{d^3p}{(2\pi\hbar)^3}\,h(\mathbf p)
 \frac{f(E_{\mathbf p})-f(E_{\mathbf p+Q})}
 {\hbar(\omega+i0^+)+E_{\mathbf p}-E_{\mathbf p+Q}} .
$$
For the response to the total field, $\Delta\varepsilon^{\rm L}=-e^2L_1/(\varepsilon_0 k^2)$ and $\Pi_T=ne^2/m+e^2 L_{v_x^2}$, including the diamagnetic contact term. At $T=0$, shift the second occupied sphere to the origin. Set $u=(\omega+i0^+)/(v_F k)$, $z=k/(2k_F)$ and $t=p_z/p_F$. The two denominators give the difference $H(t)=1/(u-z-t)-1/(u+z-t)$ in units of $1/(\hbar k v_F)$. The normalized slice area is $3(1-t^2)/4$ and the slice average of $v_x^2$ is $v_F^2(1-t^2)/4$. This gives the Lindhard/RPA functions

$$
 \Delta\varepsilon^{\rm L}=\frac{3\omega_p^2}{v_F^2k^2} f_L(z,u),
 \qquad
 \Delta\varepsilon^{\rm Tr}=-\frac{\omega_p^2}{\omega^2} f_T(z,u),
\tag{8}
$$

$$
 \begin{aligned}
 f_L(z,u)&=-\frac{1}{8z}\int_{-1}^{1}(1-t^2)H(t)\,dt
 =\frac12+\sum_{a=z\pm u}\frac{1-a^2}{8z}\ln\frac{a+1}{a-1},\\
 f_T(z,u)&=1+\frac{3}{32z}\int_{-1}^{1}(1-t^2)^2H(t)\,dt
 =\frac38(1+3u^2+z^2)-\sum_{a=z\pm u}\frac{3(1-a^2)^2}{32z}\ln\frac{a+1}{a-1}.
 \end{aligned}
\tag{9}
$$

Both terms in each sum are taken, with the retarded prescription above. These are [Henkel, Eqs. (6)–(10)](https://arxiv.org/pdf/2411.12538#page=5) in relative-permittivity notation. For real $u>0$ put $h_\pm=\max(0,1-(z\pm u)^2)$. The cuts give
$$
 \operatorname{Im} f_L=\frac{\pi}{8z}(h_--h_+),
 \qquad
 \operatorname{Im} f_T=-\frac{3\pi}{32z}(h_-^2-h_+^2).
\tag{10}
$$
The square in the second formula comes directly from the current vertex. At fixed $0<z<1$ the low-frequency expansions are
$$
 \Delta\varepsilon^{\rm L}
 =\frac{3\omega_p^2}{v_F^2 k^2}
 \left[f_L(z,0)+\frac{i\pi\omega}{2v_F k}+O(u^2)\right],
\tag{11a}
$$
$$
 \Delta\varepsilon^{\rm Tr}
 =-\frac{\omega_p^2}{\omega^2} f_T(z,0)
  +\frac{3\pi i\omega_p^2(1-z^2)}{4\omega v_F k}+O(1).
\tag{11b}
$$

Now $f_L(z,0)=1-z^2/3+O(z^4)$, while $f_T(z,0)=z^2-z^4/5+O(z^6)$. There **is** an orbital double pole. Its weight and the leading weak magnetic susceptibility are
$$
 R_{\rm orb}=\omega_p^2 f_T(z,0)=\frac{\omega_p^2 k^2}{4k_F^2}+O(k^4),
 \qquad \chi_L\simeq-\frac{\omega_p^2}{4c^2 k_F^2}
 =-\frac{\alpha}{3\pi}\frac{v_F}{c}.
\tag{12}
$$
Here $\alpha=e^2/(4\pi\varepsilon_0\hbar c)$ and $\chi_L\simeq-3.602\times10^{-6}$ in the example gas. This is Landau diamagnetism. The coefficient of $-1/\omega^2$ is **positive**. The continuum accounts for the remaining transverse weight,
$$
 \frac{2}{\pi}\int_{0^+}^\infty\omega\operatorname{Im}\Delta\varepsilon^{\rm L}\,d\omega
 =\omega_p^2,\qquad
 \frac{2}{\pi}\int_{0^+}^\infty\omega\operatorname{Im}\Delta\varepsilon^{\rm Tr}\,d\omega
 =\omega_p^2[1-f_T(z,0)].
\tag{13}
$$
For example at $z=0.8$ the normalized transverse weights are 0.4517407 in the continuum and 0.5482593 in the pole.

For this free gas at $T>0$ the occupations and contact term enter the response linearly. Decomposing the Fermi function into steps gives, for $j={\rm L},{\rm Tr}$,
$$
 \Delta\varepsilon^j(T,\mu)=\int_0^\infty
 \frac{\Delta\varepsilon^j(0,\mu')\,d\mu'}
 {4k_B T\cosh^2[(\mu'-\mu)/(2k_B T)]},
\tag{14}
$$
at the same $\omega,k$. Here $\mu$ is measured from the band edge. The zero-temperature screening coefficient and the coefficient of $k^2$ in $R_{\rm orb}$ scale as $k_F\propto\sqrt{\mu'}$. Both $f_L(z,0)$ and $f_T(z,0)/z^2$ are bounded from (9), so this scaling gives an integrable bound when taking the small-$k$ limit inside (14). At fixed $\mu>0$ the Sommerfeld factor is $1-\pi^2(k_BT/\mu)^2/24+O((k_BT/\mu)^4)$. At $k_BT/\mu=0.05$ it is 0.9989719 compared with 0.9989603 from integration.

### 2.2 One-loop comparison in 3+1 dimensions

For a continuum Dirac gas, use $\hbar=c=k_B=\varepsilon_0=1$, metric $(+---)$, $q=(q_0,0,0,k)$ with $\operatorname{Im}q_0>0$, and $p=(E_p,\mathbf p)$ with $E_p=\sqrt{p^2+m^2}$. Here $\mu$ includes the rest energy and $p_F=\sqrt{\mu^2-m^2}$ at $T=0$ for $\mu>m$. Separate the medium part from the zero-density vacuum polarization, as in the bulk treatment of [Bordag et al.](https://arxiv.org/abs/2107.10369). Define $F(E)=n_F(E-\mu)+n_F(E+\mu)$ with $n_F(y)=(e^{y/T}+1)^{-1}$.

Cutting either fermion line in the thermal part of the retarded bubble puts $p$ on shell. The Dirac trace divided by four is $2p^\mu p^\nu+p^\mu q^\nu+q^\mu p^\nu-g^{\mu\nu}p\cdot q$. Combining the two placements of the on-shell line and the particle and antiparticle weights, the phase-space factor is $4\,d^3p/[(2\pi)^3\,2E_p]$. After azimuthal averaging, with $t=\hat{\mathbf p}\cdot\hat{\mathbf z}$, this gives
$$
 \Pi^{\mu\nu}_{\rm mat}(q)=\frac{e^2}{2\pi^2}
 \int_0^\infty\frac{p^2\,dp}{E_p}F(E_p)
 \int_{-1}^1 dt\,\sum_{s=\pm1}
 \frac{2p^\mu p^\nu+s(p^\mu q^\nu+q^\mu p^\nu-g^{\mu\nu}p\cdot q)}
 {q^2+2s p\cdot q}.
\tag{15}
$$
The two terms contract with $q_\mu$ to $s p^\nu$ and cancel (Ward identity). Our signs give $\Delta\varepsilon^{\rm L}=-\Pi^{00}_{\rm mat}/k^2$ and $\Delta\varepsilon^{\rm Tr}=-\Pi^{11}_{\rm mat}/q_0^2$ for the medium part.

For the transverse angular integral $K_{11}$, put $A_s=q^2+2sE_pq_0$, $B_s=-2spk$, $a_s=-A_s/B_s$ and $L_s=\ln[(a_s-1)/(a_s+1)]$ with the retarded branch. Since $2\langle p_x^2\rangle_\phi=p^2(1-t^2)$, division by $B_s(t-a_s)$ yields
$$
 K_{11}=\sum_{s=\pm1}\left[
 1-\frac{q^2 L_s}{2B_s}
 +\frac{p^2}{B_s}\left(-2a_s+(1-a_s^2)L_s\right)\right].
\tag{16}
$$

**Massive gas.** In the static limit, with $a=k/(2p)$, this is
$$
 K_{11}(0,k)=1-\frac{1+a^2}{2a}\ln\left|\frac{1+a}{1-a}\right|
 =-\frac{k^2}{3p^2}+O((k/p)^4)\qquad(p\gg k).
$$
For $m>0$, the interval $p<k$ of (15) contributes $O(k^3/m)$ after $p=k t$ since the singularity at $t=1/2$ is logarithmic. For $p\ge k$ one can bound $|p^2 K_{11}/k^2|$ uniformly. Thus
$$
 -\lim_{k\to0}\frac{\Pi_{\rm mat}^{11}(0,k)}{k^2}
 =\frac{2\alpha}{3\pi}\int_0^\infty \frac{F(E_p)}{E_p}\,dp
 \xrightarrow{\ T=0,\,\mu>m\ }
 \frac{2\alpha}{3\pi}\operatorname{arsinh}(p_F/m).
\tag{17}
$$
In SI the argument is $p_F/(mc)$. The left side is $1-\mu_r^{-1}$ for this contribution and equals the susceptibility to first order in the small magnetic response. For $p_F\ll mc$, (17) gives the Pauli plus Landau value $2\alpha v_F/(3\pi c)\simeq+7.20\times10^{-6}$ for the comparison gas. Thus the corresponding $R\simeq-c^2 k^2(\chi_P+\chi_L)$ has the opposite sign to the orbital-only weight (12). The wave-number power is unchanged.

**Electric screening.** For the temporal component the static angular integral in (15) is
$$
 K_{00}(0,k)=-2-\frac{2E_p^2-k^2/2}{pk}\ln\left|\frac{2p+k}{2p-k}\right|
 \longrightarrow -2(1+E_p^2/p^2) .
$$
The limit is at fixed $p>0$. The integral over $p<k$ is $O(k(m+k))$ by the same rescaling as above. For $p\ge k$, $p^2|K_{00}|/E_p$ is bounded by a constant times $E_p$. Thus
$$
 -\lim_{k\downarrow0}\Pi^{00}_{\rm mat}(0,k)
 =\frac{e^2}{\pi^2}\int_0^\infty F(E_p)\left(\frac{p^2}{E_p}+E_p\right)dp
 =e^2\frac{\partial n_{\rm net}}{\partial\mu}.
$$
Indeed $n_{\rm net}=\int_0^\infty p^2[n_F(E_p-\mu)-n_F(E_p+\mu)]\,dp/\pi^2$. Differentiating gives $-p E_p\,dF/dp$ in the integrand, and integration by parts gives the stated result. This is the 3D screening coefficient used in §3.4.

For $m=0$ the coefficient is the Debye mass squared $m_D^2=e^2(\mu^2/\pi^2+T^2/3)$. To leading hard thermal or dense loop order for the massless gas, $|q_0|,k\ll\max(T,|\mu|)$ at fixed $q_0/k$ away from the light cone, the angular functions reduce to (3) with $u'=q_0/k$ and $\omega_p^2=m_D^2/3$. This approximation has $f_T(0,0)=0$. It omits the static magnetic term of higher order in $k$.

**Point nodes.** For $m=T=0$, $\mu>0$ and $k\ll\mu$, (16) gives $3\int_0^\mu p K_{11}(0,k)\,dp/k^2=-\ln(2\mu/k)-5/6+O(k^2/\mu^2)$. The logarithm comes from $p\gg k$ where the integrand scales as $1/p$. In a linear three-dimensional Dirac band one must also include the filled bands. To logarithmic accuracy the vacuum term cuts off the matter logarithm at the band scale $\Lambda$, giving a diagonal static orbital kernel proportional to
$k^2\ln[\Lambda/\max(|\mu|, k_BT,\hbar v_F k)]$
with $\Lambda$ an energy. The infrared log can remain at a neutral, zero-temperature point node. At nonzero doping or temperature its growth stops. At exact neutrality and zero temperature the assumptions of finite metallic compressibility and bounded magnetic response in §3.4 need not hold. This comparison refers to isotropic Dirac or Weyl point nodes and does not include gyrotropic terms or line nodes. See [Koshino and Hizbullah](https://arxiv.org/abs/1510.02191) for the orbital susceptibility.

### 2.3 What the graphene analogy establishes

The sheet convention in [KM (2023), Eqs. (14) and (16)](https://arxiv.org/pdf/2305.16762#page=4) uses a two-dimensional wave number $K$ and sheet conductivity $\sigma_T$. If $P(K)=\lim_{\xi\downarrow0}\xi\sigma_T(i\xi,K)$, then
$$
 \varepsilon_{\rm 2D}^{\rm Tr}-1=\frac{iK\sigma_T}{2\varepsilon_0\omega},
 \qquad R_{\rm 2D}=\frac{K P(K)}{2\varepsilon_0},
 \qquad r_{\rm TE}(0,K)=-\frac{\mu_0 P(K)}{2K+\mu_0 P(K)} .
$$
At $T=\mu=0$, $\sigma_T(i\xi,K)=\pi\alpha\varepsilon_0 c\sqrt{v_F^2K^2+\xi^2}/\xi$ for ideal gapless graphene. Hence $P_0=\pi\alpha\varepsilon_0 c v_F K$ and $R_{\rm 2D}=\pi\alpha c v_F K^2/2$. Taking $v_F=c/300$ gives $r_{\rm TE}=-\pi\alpha v_F/(2c+\pi\alpha v_F)=-3.821\times10^{-5}$.

At zero temperature with doping, [Koshino, Arimura and Ando, Eq. (7)](https://arxiv.org/pdf/0903.1690#page=2) give the static multiplier $P/P_0=F(y)$ with $y=2|\mu|/(\hbar v_F K)$,
$$
 F(y)=
 \begin{cases}
 1-\dfrac{2}{\pi}\big(\arcsin y-y\sqrt{1-y^2}\big),&0\le y<1,\\
 0,& y\ge1 .
 \end{cases}
$$
A thermal average over both signs of chemical potential as in (14) gives for $\hbar v_F K\ll k_B T$, using $\int_0^1 F(y)\,dy=8/(3\pi)$,
$$
 \frac{P}{P_0}\simeq
 \frac{2\hbar v_F K}{3\pi k_B T}\operatorname{sech}^2\!\frac{\mu}{2k_B T}.
$$
Thus $R_{\rm 2D}$ scales as $K^3/T$ in this limit at neutrality. At 300 K and $K=2\times10^6\ \mathrm{m}^{-1}$ the leading TE amplitude is $-4.13\times10^{-7}$. The weak static TE contribution is consistent with the dominance of TM in the thermal limit discussed by [Fialkovsky, Marachevsky and Vassilevich](https://arxiv.org/abs/1102.1757). In a 3D bulk medium $R=\Pi_T/\varepsilon_0$. The sheet factor $K/2$ is absent. A double pole in the sheet convention therefore supplies no derivation of (1a).

## 3. The cutoff, static tests and surface integrals

### 3.1 The known loss threshold (O3)

At each $k$, (1a) has the useful decomposition

$$
\Delta\varepsilon^{\rm Tr}_{\rm KM}
=-\omega_p^2\left[\frac{x}{\omega^2}
           +\frac{1-x}{\omega(\omega+i\gamma)}\right].
\qquad
\operatorname{Im}\Delta\varepsilon^{\rm Tr}_{\rm KM}
=\frac{\omega_p^2(\gamma-v^{\rm Tr}k)}
       {\omega(\omega^2+\gamma^2)}\quad(\omega>0).
\tag{18}
$$

This reproduces the **known** sign criterion after Eq. (9) of [Mostepanenko and Klimchitskaya (2025)](https://arxiv.org/pdf/2506.14955#page=7) and the negative damping discussed after Eq. (35) of [Henkel (2025)](https://arxiv.org/pdf/2411.12538#page=12). With $e^{-i\omega t}$, $\operatorname{Re}\sigma_T=\varepsilon_0\omega\operatorname{Im}\Delta\varepsilon^{\rm Tr}$. It is positive for $x<1$, zero at $x=1$, and **only the extrapolation** $x>1$ has negative loss at every positive frequency. By contrast, the imaginary part of (1b) is $\omega_p^2\omega(\gamma+v^{\rm L}k)/[(\omega^2-\gamma v^{\rm L}k)^2+\omega^2(\gamma+v^{\rm L}k)^2]>0$.

For reproducibility we use the Au parameters $\hbar\omega_p=8.9$ eV and $\hbar\gamma=35.7$ meV from [KM (2022), §IV](https://arxiv.org/pdf/2112.07283#page=8), and the Cu parameters $\omega_p=1.12\times10^{16}\ \mathrm{s}^{-1}$ and $\gamma=1.93\times10^{13}\ \mathrm{s}^{-1}$ from [Dhital et al. (2026), §VI](https://arxiv.org/pdf/2611.25856). We set $v^{\rm Tr}=v^{\rm L}=1.5\sqrt{2\hbar\omega_p/m_e}$, using the scale in KM Eq. (33) for Au and extending that convention to Cu as an illustration. This velocity prescription differs from using the Fermi energy of the comparison gas in §1. The resulting values are

$$
 k_{\rm crit}=\gamma/v^{\rm Tr}=
 \begin{cases}
 2.0436\times10^7\ \mathrm{m}^{-1}\simeq(48.93\ \mathrm{nm})^{-1}
 &\text{Au},\\
 7.9900\times10^6\ \mathrm{m}^{-1}\simeq(125.16\ \mathrm{nm})^{-1}
 &\text{Cu}.
 \end{cases}
\tag{19}
$$

The two rational functions are analytic in the open upper half $\omega$-plane even at $x>1$. In particular, the dispersion relation for (1a) on the imaginary axis includes $R/\xi^2$ in addition to the integral of $2\omega\operatorname{Im}\Delta\varepsilon^{\rm Tr}/[\pi(\omega^2+\xi^2)]$. The subtracted Kramers–Kronig checks in §5 agree on both sides of the threshold. Analyticity of the constitutive function alone guarantees neither positive dissipation nor stability of solutions of Maxwell's equations coupled to it.

For fixed $x>1$ the negative term in (18) grows in magnitude as $1/\omega$ at low frequency. A regular passive interband core with $\operatorname{Im}\varepsilon_c=O(\omega)$ cannot compensate it in this limit. The all-positive-frequency sign statement in (18) concerns **the conduction term**. Interband absorption can change the total sign at finite frequencies, as illustrated in §3.3.

### 3.2 Pole and continuum weights (O4)

Consider an equilibrium parabolic band with minimal coupling and diamagnetic weight $D_0=ne^2/m=\varepsilon_0\omega_p^2$. Define the transverse response by $j_T=-\Pi_T A_T$ and $\Pi_T=D_0-\chi_{jj}$. Thus $\Delta\varepsilon^{\rm Tr}=-\Pi_T/(\varepsilon_0\omega^2)$. For the paramagnetic current $J_T$ in volume $V$, let $p_n$ be the thermal probabilities. With this sign convention the static Lehmann sum is

$$
 \chi_{jj}(0,k)=\frac{1}{V}\sum_{n,m\, :\, E_m\ne E_n}
 \frac{p_n-p_m}{E_m-E_n}
 |\langle n|J_T(\mathbf k)|m\rangle|^2\ \ge 0 .
\tag{20}
$$

The probabilities decrease with energy within each number sector. The retarded sum omits exactly degenerate transitions. In an isothermal susceptibility the corresponding limiting quotient is also nonnegative. In particular $R=\Pi_T(0,k)/\varepsilon_0\le\omega_p^2$. Equivalently, comparing the large-imaginary-frequency coefficient $\omega_p^2/\xi^2$ with the subtracted dispersion relation gives

$$
 W(k)+R(k)=\omega_p^2,\qquad
 W(k)=\frac{2}{\pi}\int_{0^+}^\infty
    \omega\operatorname{Im}\Delta\varepsilon^{\rm Tr}(\omega,k)\,d\omega .
\tag{21}
$$

Here $W$ excludes the zero-frequency weight and includes any finite-frequency lines. The bound uses the oscillator strength of the specified sector. For a total multiband response one must use its corresponding total weight.

Equation (18) gives $R/\omega_p^2=x$ from the low-frequency limit. Integrating the proposed law over positive frequencies gives $W/\omega_p^2=1-x$. Thus KM satisfies the **identity** (21) algebraically even where it violates **positivity**. For $x=0.5,1,2$ the pairs $(R,W)/\omega_p^2$ are $(0.5,0.5)$, $(1,0)$ and $(2,-1)$, respectively. Only $x>1$ violates the upper bound. O3 and O4 reflect the same sign problem. Neither supplies an objection at $x<1$.

### 3.3 Bulk Maxwell modes of the extrapolation (O5)

Take $\varepsilon_c=1$, no separate magnetic permeability, a real $k>0$ and $s=-i\omega$. Growth means $\operatorname{Re}s=\operatorname{Im}\omega>0$. We count the temporal roots for one transverse polarization. The other polarization has the same dispersion. On clearing $s+\gamma$ in the transverse dispersion equation $\omega^2\varepsilon^{\rm Tr}-c^2 k^2=0$, one obtains

$$
 P(s)=(s+\gamma)(s^2+\omega_p^2+c^2 k^2)+\omega_p^2\gamma(x-1)
 =s^3+\gamma s^2+(\omega_p^2+c^2 k^2)s+\gamma c^2 k^2+\omega_p^2 v^{\rm Tr}k .
\tag{22}
$$

For $x\ne1$ all coefficients are positive, and the first column of the Routh array is

$$
 1,\qquad\gamma,\qquad
 \frac{\gamma(\omega_p^2+c^2 k^2)-(\gamma c^2 k^2+\omega_p^2 v^{\rm Tr}k)}{\gamma}
 =\omega_p^2(1-x),\qquad
 \gamma c^2 k^2+\omega_p^2 v^{\rm Tr}k .
\tag{23}
$$

- **$0<x<1$.** All three roots have negative real part.
- **$x=1$.** The conduction term simplifies to $-\omega_p^2/\omega^2$. The factor $s+\gamma$ cancels. The physical frequencies are $\omega=\pm\sqrt{\omega_p^2+c^2k^2}$, with no growth.
- **$x>1$.** Two sign changes give two roots in the open right half-plane. No positive real $s$ can solve a polynomial with these coefficients, so the two roots form a growing conjugate pair in $s$. These are poles of the coupled electromagnetic response. The permittivity itself remains analytic in the open upper half-plane.

For the Au parameters in (19), direct roots give the following rates. Negative values indicate decay. This test requires the constitutive law at the mode frequencies as well as the stated $k$. For instance, at $x=2$ the extrapolated mode has $\hbar|\operatorname{Re}\omega|=12.01$ eV. A low-frequency fit alone cannot predict such a mode.

| $x$ | $\max\operatorname{Im}\omega/\omega_p$ | $\max\operatorname{Im}\omega$ ($\mathrm{s}^{-1}$) | Growing roots |
|---:|---:|---:|---:|
| 0.50 | $-9.5385\times10^{-4}$ | $-1.290\times10^{13}$ | 0 |
| 0.99 | $-1.6696\times10^{-5}$ | $-2.258\times10^{11}$ | 0 |
| 1.00 | 0 | 0 | 0 |
| 1.01 | $+1.6583\times10^{-5}$ | $+2.242\times10^{11}$ | 2 |
| 2.00 | $+1.1013\times10^{-3}$ | $+1.489\times10^{13}$ | 2 |

**Peak of the bare extrapolation.** To distinguish the numerical maximum from a first-order estimate, put $g=\gamma/\omega_p$ and $a=(c k_{\rm crit}/\omega_p)^2$. If the growing roots in units of $\omega_p$ are $y\pm i b$, the third root is $-g-2y$. Substitution into (22) gives

$$
 2y\big[(g+2y)^2+1+a x^2\big]=g(x-1).
$$

For $x>1$ the left side increases strictly with $y>0$, and $y$ tends to zero at both endpoints $1$ and $\infty$. Setting $dy/dx=0$ gives $y=g/(4ax)$ and
$$
 a x(x-2)-1-g^2\left(1+\frac{1}{2ax}\right)^2=0 .
$$
The left side increases strictly from a negative value to positive infinity on $x>1$. The maximum lies at $x=3.42308046$ for Au, with $\operatorname{Im}\omega=1.930\times10^{13}\ \mathrm{s}^{-1}$. Dropping the $g^2$ term gives the nearby estimate $1+\sqrt{1+1/a}=3.42303308$.

**Core dependence.** With a single illustrative oscillator
$\varepsilon_c=1+4\omega_1^2/(\omega_1^2-\omega^2-i\gamma_1\omega)$,
$\hbar\omega_1=3.5$ eV and $\hbar\gamma_1=1.0$ eV, the dispersion polynomial becomes
$$
 (s^2+\gamma_1 s+\omega_1^2)P(s)+4\omega_1^2 s^2(s+\gamma).
$$
At $x=1$ the same common factor must be removed. **Inside the domain** one can also check this core without root finding. Divide the original equation $s^2\varepsilon^{\rm Tr}(is,k)+c^2k^2=0$ by $s$ to obtain
$$
 s+\frac{c^2k^2+\omega_p^2 x}{s}
 +\frac{\omega_p^2(1-x)}{s+\gamma}
 +\frac{4\omega_1^2}{s+\gamma_1+\omega_1^2/s}=0 .
$$
If $\operatorname{Re}s>0$, then $\operatorname{Re}(1/s)>0$. For $0\le x\le1$ the real part of the left side is strictly positive, excluding growing modes.

**Outside the domain**, the oscillator example gives $\max\operatorname{Im}\omega/\omega_p=-1.441\times10^{-4}$ at $x=15$ and $+3.857\times10^{-5}$ at $x=20$. It illustrates a change of stability between those points. At $x=2$ the total loss is already negative at $\hbar\omega=10$ meV by (18) with this core. A negative loss interval and the frequency of a growing Maxwell mode are distinct tests. The bare cubic does not locate the onset for a measured interband response.

### 3.4 Small wave number and static sum rules inside the domain (O2, O6)

These tests need only an arbitrarily small interval $0<k<k_{\rm crit}$ at **fixed** $\gamma>0$. They apply independently of any choice for $k\ge k_{\rm crit}$.

**O2. Dependence on the vector $\mathbf k$.** At fixed $\omega\ne0$ the normalized KM conduction factors have opposite linear corrections $\pm i v^{\rm Tr,L}|\mathbf k|/\omega$. Along a signed Cartesian component the first derivative jumps at the origin. Section 1 obtains a zero derivative in the kinetic models by angular averaging. Isotropy alone allows $|\mathbf k|$. The regularity assertion is model dependent. For the *unrestricted* scalar multiplier, a radial Fourier integral with regulator $a>0$ gives

$$
 \int\frac{d^3k}{(2\pi)^3}\, k\,e^{-ak+i\mathbf k\cdot\mathbf r}
 =\frac{3a^2-r^2}{\pi^2(r^2+a^2)^3}
 \longrightarrow -\frac{1}{\pi^2 r^4}\quad(r>0,\ a\downarrow0).
\tag{24}
$$

The cusp itself is an in-domain statement. Equation (24) illustrates it and does not specify the entire real-space kernel of a cutoff theory.

**O6. Longitudinal screening.** Take a 3D metal with finite positive $\partial n/\partial\mu$ at fixed temperature and a neutralizing background. Its proper static number response to a shift of local chemical potential approaches this derivative. For electrostatic potential $\phi_{\rm tot}$ this gives $\rho_{\rm ind}/\phi_{\rm tot}\to-e^2(\partial n/\partial\mu)$ in the long-wavelength limit. Using $\rho_{\rm ind}=-\varepsilon_0 k^2\Delta\varepsilon^{\rm L}\phi_{\rm tot}$ gives the compressibility sum rule

$$
 \lim_{k\downarrow0}k^2\Delta\varepsilon^{\rm L}(0,k)
 =\frac{e^2}{\varepsilon_0}\frac{\partial n}{\partial\mu}
 =k_{\rm TF}^2>0.
$$

This uses the response to the **total** potential, before the Coulomb screening denominator relating it to the external potential. See [Shastry and Arciniaga, Eqs. (D.10)–(D.11), (E.1)–(E.3)](https://arxiv.org/pdf/2111.04891#page=34) for this distinction and the order of limits. They include the background dielectric constant in the Coulomb interaction. Here the relative permittivities are referred to vacuum and $\varepsilon_c$ is added separately. Equations (7) and (8) give the required limit. For (1b) at fixed $k>0$,

$$
 \Delta\varepsilon^{\rm L}_{\rm KM}(0,k)=\frac{\omega_p^2}{\gamma v^{\rm L} k},
 \qquad k^2\Delta\varepsilon^{\rm L}_{\rm KM}(0,k)
 =\frac{\omega_p^2 k}{\gamma v^{\rm L}}\longrightarrow0.
$$

Thus this formula cannot give the static response of a system with nonzero proper compressibility all the way down to $k=0$.

**O6. Equilibrium magnetism.** Include the transverse magnetization current in the nonlocal electric response and use no separate magnetic factor for it. In an isotropic normal state with a static constitutive limit, write $\mathbf M=(1-\mu_r^{-1})\mathbf B/\mu_0$. For $\mathbf k\cdot\mathbf A_T=0$ one has $\mathbf B=i\mathbf k\times\mathbf A_T$ and
$\mathbf j_M=i\mathbf k\times\mathbf M=(1-\mu_r^{-1})k^2\mathbf A_T/\mu_0$. Comparison with $\mathbf j_T=-\varepsilon_0 R\mathbf A_T$ gives

$$
 R(k)=c^2k^2[\mu_r^{-1}(0,k)-1].
$$

The same relation follows from [Henkel, Appendix A, Eq. (40)](https://arxiv.org/pdf/2411.12538#page=13) in relative units, since $\omega^2\varepsilon^{\rm L}\to0$ at fixed $k>0$ here. Bounded **inverse** static permeability, for example $\mu_r\to\mu_*\in(0,\infty)$, implies $R=O(k^2)$. By (18), KM requires
$$
 R_{\rm KM}=\omega_p^2 x,\qquad
 \mu_{r,\rm KM}^{-1}(0,k)=1+\frac{B}{k},\qquad
 B=\frac{\omega_p^2}{c^2 k_{\rm crit}}.
$$
Here $B$ denotes a wave number, distinct from the magnetic field $\mathbf B$. With (19), $B=9.954\times10^7\ \mathrm{m}^{-1}$ for Au and $1.747\times10^8\ \mathrm{m}^{-1}$ for Cu. At the bulk wave number $k=2\times10^6\ \mathrm{m}^{-1}$, the Au example has $x=0.09787$ and $\mu_{r,\rm KM}=0.01970$. As $k\downarrow0$ the inverse permeability diverges and $\mu_{r,\rm KM}\to0$. Merely assuming that $\mu_r$ is finite would not exclude this limit.

The static contradiction uses an ordinary normal state, a regular core, and the equilibrium order of limits. It does not require a sign assumption on orbital or spin susceptibility. Sending $\gamma\to0$ first at fixed $k>0$ would leave the specified domain.

### 3.5 What the Casimir impedances sample

**The cutoff applies to the full three-dimensional wave number.** Let $K=k_\perp>0$ be the wave number parallel to a planar interface. For a vacuum evanescent component $K>\omega/c$ at positive real frequency. The real integration variable $k_z$ labels the bulk Fourier components in the specular construction and differs from the vacuum decay constant. The [2022 KM calculation, Eqs. (2), (5), (7), (8) and (10)](https://arxiv.org/pdf/2112.07283#page=4) integrates over $K$ in the Lifshitz formula and over $-\infty<k_z<\infty$ in **each** specular surface impedance. For example, in the nonmagnetic case, with $q=\sqrt{K^2+\xi^2/c^2}$ and $k=\sqrt{K^2+k_z^2}$, the dimensionless TE impedance and reflection amplitude are

$$
 Z_{\rm TE}(i\xi,K)=\frac{\xi}{\pi c}\int_{-\infty}^{\infty}
 \frac{dk_z}{k^2+\xi^2\varepsilon^{\rm Tr}(i\xi,k)/c^2},
 \qquad
 r_{\rm TE}=\frac{cq Z_{\rm TE}-\xi}{cq Z_{\rm TE}+\xi}.
$$

For $0<K<k_{\rm crit}$, the exact in-domain segment is
$|k_z|<\sqrt{k_{\rm crit}^2-K^2}$.
Both tails use $k>k_{\rm crit}$. For $K\ge k_{\rm crit}$ the entire integral except possibly one point lies above the cutoff. The gap factor $e^{-2aq}$ at separation $a$ suppresses large $K$ but does not truncate $k_z$.

In [§IV, p. 8, discussion of Fig. 1](https://arxiv.org/pdf/2112.07283#page=8), KM identify Eqs. (2), (5), (7) and (10) as the basis for their Au pressure calculation. Their [static TE expressions (17)–(21)](https://arxiv.org/pdf/2112.07283#page=6) integrate over the full range, and the nonzero-frequency [TM and TE integrals (23), (25)](https://arxiv.org/pdf/2112.07283#page=7) also extend to infinity. O3–O5 concern the transverse input, which enters TE directly and also contributes to TM at nonzero frequency. The static TM limit uses the longitudinal response. Restricting the transverse law as in the 2025 discussion leaves the TE integral undetermined.

**Quantifying the extrapolation.** In the unrestricted model, $\xi^2\varepsilon^{\rm Tr}(i\xi,k)/c^2\to Bk$ with $B$ from §3.4. For a regular passive core the integrand without its prefactor is bounded by $1/k^2$, integrable in $k_z$ at fixed $K>0$. The impedance itself vanishes linearly with $\xi$. Set $k_z=K\tan\theta$ and use evenness to obtain the finite combination entering the static reflection amplitude,

$$
 \zeta(K)=\lim_{\xi\downarrow0}\frac{cq Z_{\rm TE}}{\xi}
 =\frac{K}{\pi}\int_{-\infty}^{\infty}\frac{dk_z}{k^2+Bk}
 =\frac{2}{\pi}\int_0^{\pi/2}\frac{K\,d\theta}{K+B\cos\theta},
 \qquad r_{\rm TE}(0,K)=\frac{\zeta-1}{\zeta+1}.
$$

Split at $\theta_c=\arccos(K/k_{\rm crit})$ for $K<k_{\rm crit}$ and at zero otherwise. Let $\zeta_{<}$ and $\zeta_{>}$ denote the integrals below and above $\theta_c$. There is a simple check on the outside fraction for the tabulated $B>K$. Put $u=\tan(\theta/2)$ and $\rho=\sqrt{(B-K)/(B+K)}$. Then $d\zeta=4K\,du/[\pi(K+B)(1-\rho^2 u^2)]$. For $0<K<k_{\rm crit}$,

$$
 \frac{\zeta_{>}}{\zeta}
 =1-\frac{\operatorname{artanh}\!\left(\rho\sqrt{\frac{k_{\rm crit}-K}{k_{\rm crit}+K}}\right)}
          {\operatorname{artanh}\rho}.
$$

For $K\ge k_{\rm crit}$ the fraction is one. The following numbers are for Au. The last column uses the sum of the two pieces.

| $K$ ($\mathrm{m}^{-1}$) | $K/k_{\rm crit}$ | $\zeta_{<}$ | $\zeta_{>}$ | $\zeta_{>}/\zeta$ | $r_{\rm TE}(0,K)$ |
|---:|---:|---:|---:|---:|---:|
| $2\times10^6$ | 0.09787 | 0.036193 | 0.022663 | 38.51% | $-0.888832$ |
| $2\times10^7$ | 0.97868 | 0.022166 | 0.276547 | 92.58% | $-0.539987$ |
| $k_{\rm crit}$ | 1 | 0 | 0.302564 | 100% | $-0.535433$ |

These are **fractions of the static impedance integral**. They do not measure a force contribution or error. The integrand on the imaginary axis is positive on both sides. O3–O5 diagnose the real-frequency bulk law used to supply the tails. They do not imply a singular Matsubara integral, an instability of a specific plate geometry, or a sharp plate separation at $k_{\rm crit}^{-1}$. A large-$k$ completion would need a new evaluation. For example, imposing the same sharp cutoff on the vacuum integral ($B=0$) would replace $\zeta=1$ by $2\theta_c/\pi$ and introduce artificial reflection.

**Real-frequency check.** Substitute $\xi=-i(\omega+i0^+)$ in the impedance expression as a formal test of the unrestricted law. The real part of the resulting integrand is proportional to $\operatorname{Im}\varepsilon^{\rm Tr}/|k^2-\omega^2\varepsilon^{\rm Tr}/c^2|^2$ with positive prefactor at $\omega>0$. For the illustrative core in §3.3 and $\hbar\omega=10$ meV, the Au split gives

| $K/k_{\rm crit}$ | $\operatorname{Re} Z_{<}$ | $\operatorname{Re} Z_{>}$ | $\operatorname{Re} Z_{\rm TE}$ |
|---:|---:|---:|---:|
| 0.5 | $+4.602\times10^{-5}$ | $-4.448\times10^{-5}$ | $+1.541\times10^{-6}$ |
| 0.7 | $+1.449\times10^{-5}$ | $-4.551\times10^{-5}$ | $-3.102\times10^{-5}$ |

The negative total at $K=0.7k_{\rm crit}$ comes from the **outside** contribution. Neither row gives a negative in-domain resistance. The calculation makes no assumption that a medium with growing modes admits a stable steady state.

**Microscopic comparison.** In the collisional kinetic model (4) with no separate magnetic response, $\xi^2\Delta\varepsilon^{\rm Tr}(i\xi,k)\to0$ and $\zeta=1$, so $r_{\rm TE}(0,K)=0$. For clean orbital Lindhard response replace $Bk$ by $\omega_p^2 f_T(k/(2k_F),0)/c^2$ in the static formula. With the gas parameters in §1, $K/(2k_F)=10^{-4}$ gives $r_{\rm TE}=-1.8010\times10^{-6}$, close to $\chi_L/2=-1.8011\times10^{-6}$. Neither bulk calculation determines a general microscopic surface kernel.

[Wang, Fig. 2 and discussion around Eq. (44)](https://arxiv.org/pdf/2502.10656#page=5) tested a term linear in the in-plane wave number in a semi-infinite lattice model. The bulk calculation at $k_z=0$ and the first-layer response summed over source layers gave no numerical support for that term. Section 4 describes why simply truncating a bulk kernel can introduce a surface artifact.

### 3.6 Cu dipole example with the same extrapolation (O7)

This is a conditional illustration, separate from the in-domain tests. The oscillating-dipole geometry appears in [Dhital et al. (2025)](https://arxiv.org/abs/2508.10534). At emitter height $h$ and lateral displacement $d$, [Dhital et al. (2026), Eq. (5)](https://arxiv.org/pdf/2611.25856#page=4) give, with $\omega_d=2\pi f_d$ and $k_d=\omega_d/c$,

$$
 B_x^{(r)}=-\frac{\mu_0 m_0^e}{4\pi}
 \int_{k_d}^\infty dK\, K^2 J_1(Kd) R_s(\omega_d,K)
 e^{-2h\sqrt{K^2-k_d^2}} .
\tag{25}
$$

Use the Cu parameters from §3.1 and $m_0^e=2.98\times10^{-3}\ \mathrm{A\,m^2}$. For local Drude and plasma we use the 2.5 cm plate and the finite-slab coefficient in [Dhital et al., Eq. (26)](https://arxiv.org/pdf/2611.25856#page=12). For KM we evaluate the unrestricted **specular half-space** expression at the drive frequency, with $\varepsilon_c=1$. The different boundary assumptions limit the comparison.

For the frequency-dependent check, factor the denominator from §3.5 at $\xi=-i\omega_d$ as
$$
 k^2-\varepsilon^{\rm Tr}k_d^2
 = k^2+\frac{\omega_p^2}{c^2}
 \frac{\omega_d+i v^{\rm Tr}k}{\omega_d+i\gamma}-k_d^2
 =(k+\lambda_+)(k+\lambda_-).
$$
With $k_z=K\sinh t$, the positive half of the $k_z$ integral is the integral of $k/[(k+\lambda_+)(k+\lambda_-)]$ over $t>0$, where $k=K\cosh t$. Partial fractions reduce it to integrals of $1/(K\cosh t+\lambda_\pm)$ evaluated by $y=\tanh(t/2)$. Section 5 compares this with direct quadrature.

| $f_d$ (Hz) | $h$ (mm) | $d$ (mm) | Drude amplitude (nT) | Drude phase | Plasma amplitude (nT) | KM amplitude (nT) |
|---:|---:|---:|---:|---:|---:|---:|
| 50 | 42 | 42 | 307.14 | $-17.82^\circ$ | 431.71 | 431.71 |
| 50 | 62 | 42 | 92.69 | $-14.08^\circ$ | 121.05 | 121.05 |
| 12 | 42 | 42 | 223.36 | $-33.63^\circ$ | 431.71 | 431.71 |

The KM field differs from plasma by at most $2.26\times10^{-6}$ relative in these cases. Using $r_s(0,K)$ sets the KM phase to zero by construction. Keeping the frequency dependence gives $-8.53\times10^{-11}$ degrees at 50 Hz and $-2.05\times10^{-11}$ degrees at 12 Hz. The relative change of the complex field from the static approximation is below $1.5\times10^{-12}$. For comparison, direct evaluation of the unrestricted frequency-dependent half-space integral at 50 Hz and $K=20\ \mathrm{m}^{-1}$ gives $r_s\simeq-0.999997569+1.49\times10^{-12}i$. Even at this small $K$, 18.77% of the **static** $\zeta$ integral comes from $k>k_{\rm crit}$ for Cu. The example therefore cannot be attributed to the restricted formula alone. The reported differences from the local models [in the experiment](https://arxiv.org/pdf/2611.25856#page=15) are not explained by this comparison.

## 4. Interpretation and limits

A zero-frequency double pole at finite $k$ can describe equilibrium magnetism. In the conventions of §3.4 its weight is $-c^2k^2\chi/(1+\chi)$ for $\chi=\mu_r-1$. The sign can differ between orbital diamagnetism and spin paramagnetism. An infinite conductivity of a clean system at precisely $k=0$ probes a different order of limits. Neither the existence of a pole nor its absence in a classical transport approximation decides the proposed $k/\gamma$ coefficient.

**Boundary caveat.** A half-space kernel $\Pi_T(z,z')$ must satisfy $\int_0^\infty\Pi_T(z,z')\,dz'=0$ at $\omega=K=0$ for a constant tangential vector potential that is pure gauge. Restricting a translationally invariant bulk convolution to the half-space need not preserve this property. For example, take the clean orbital kernel $\Pi_b(k_z)=\varepsilon_0\omega_p^2 f_T(|k_z|/(2k_F),0)$. Weight both spatial arguments by $e^{-\delta z}$ on $z>0$. By the Fourier transform of a one-sided exponential, the resulting quadratic form for the truncated kernel is
$$
 \int_{-\infty}^{\infty}\frac{dk_z}{2\pi}
 \frac{\Pi_b(k_z)}{k_z^2+\delta^2}
 \xrightarrow{\delta\downarrow0}
 \frac{\varepsilon_0\omega_p^2}{2k_F}I,
 \qquad I=\frac1\pi\int_0^\infty\frac{f_T(t,0)}{t^2}\,dt .
$$
Equation (9) gives $f_T(1/t,0)=f_T(t,0)/t^2$ and, for $0<t<1$,
$$
 f_T(t,0)=t^2-3\sum_{j=2}^\infty
 \frac{t^{2j}}{(2j-3)(2j-1)(2j+1)} .
$$
Hence
$$
 I=\frac{2}{\pi}\left(1-3\sum_{j=2}^\infty
 \frac{1}{(2j-3)(2j-1)^2(2j+1)}\right)
 =\frac{3\pi}{16}.
$$
The sum is $1/3-\pi^2/32$, by writing its summand as $[(2j-3)^{-1}-(2j+1)^{-1}]/16-1/[4(2j-1)^2]$. A nonzero boundary term obtained this way is not evidence for physical surface screening. The microscopic boundary conditions must be specified separately.

**What remains open.** The result tests the proposed functional dependence in the models and limits above. It does not exclude useful interpolation over a finite band or address a singular magnetic response, strongly correlated surfaces or a general multiband interface. Establishing the actual evanescent response of a given metal and reconciling Casimir and dipole measurements with microscopic theory remain open. In particular, a fixed-$k$ ideal-lattice limit $\gamma(T)\to0$ exits $k<\gamma(T)/v^{\rm Tr}$. No Nernst-theorem conclusion for the restricted model follows here.

## 5. Reproducing the checks

The exclusions under the stated assumptions follow from the formulas above. For independent checks, run the following commands in this folder. [requirements.txt](requirements.txt) lists the package versions tested with Python 3.10.19.

[domain_certificate.py](domain_certificate.py) uses SymPy to verify the angular moments and small-$k$ coefficients, the two static one-loop angular integrals in §2.2, the static tests in §3.4, the signs in §§3.1–3.3, the condition for the bare growth maximum, and the impedance split and primitive in §3.5. It needs no data file. The physical assumptions are stated at the top of the file.

```bash
python3 domain_certificate.py
```

For just the domain checks, run the following command from the folder containing [verify_nonlocal.py](verify_nonlocal.py). It requires Python 3 and mpmath, compares `inside_domain`, `specular_domain` and `km_obstructions` with the saved data, and prints the main comparisons.

```bash
python3 verify_nonlocal.py --check-domain
```

The full numerical tests also require NumPy. The first command below compares all results with [verification_data.json](verification_data.json) without editing it. The second regenerates the file.

```bash
python3 verify_nonlocal.py --check
python3 verify_nonlocal.py
```

The input constants and unit conversions are at the start of the script. The default working precision is 40 decimal digits except for the NumPy sheet quadrature, which uses double precision. Residuals are computed before conversion to JSON numbers. A zero numerical residual denotes cancellation at the working precision. The number of digits in the computation does not describe uncertainty in material parameters.

For $|u'|>8$ the logarithms in (3) involve cancellation. In this region the code uses the convergent angular series with $h=1/u'$,
$$
 f_T(0,u')=\sum_{j=0}^\infty\frac{3h^{2j}}{(2j+1)(2j+3)},
 \qquad f_L(0,u')=-\sum_{j=1}^\infty\frac{h^{2j}}{2j+1}.
$$
The ratio of successive term magnitudes is less than $1/64$. The angular quadratures below use the original integrands.

- **Restricted bulk tests** (`inside_domain`). At the three fixed-frequency points in §1.4 the angular integral and (4) agree to better than $10^{-35}$ in the normalized factor. On the path $\omega=0.05 v_F k$ at $x=10^{-2},10^{-3},10^{-4}$, angular integration agrees with both complex kinetic ratios to within $10^{-35}$. A separate solution of (2) discretizes the polar cosine with Gauss–Legendre nodes and solves the number-conserving collision equation for the distribution. At $x=10^{-2}$ the maximum absolute differences from (4) and (7) in the two normalized ratios are $3.66\times10^{-16}$, $1.78\times10^{-26}$ and below $10^{-35}$ at 4, 6 and 10 nodes, respectively.
- **Static limits** (`inside_domain`). Taking $\xi/\gamma=10^{-16}$ at each fixed $k$ in the table of §1.4 gives $S_L$ within $2\times10^{-12}$ of 1 for Mermin and within $5\times10^{-15}$ relative of the static KM expression. The pole weights in units of $\omega_p^2$ from $\xi^2\Delta\varepsilon^{\rm Tr}(i\xi,k)$ differ from the kinetic and KM limits by less than $2\times10^{-16}$.
- **Extrapolated tails** (`specular_domain`). For $B>K$, each integral in §3.5 was also evaluated using the primitive
  $4K\operatorname{artanh}[\sqrt{(B-K)/(B+K)}\tan(\theta/2)]/(\pi\sqrt{B^2-K^2})$.
  The absolute differences from quadrature are below $10^{-30}$. Direct integration in $|k_z|/K$ with $\xi/\gamma=10^{-16}$ and $\varepsilon_c=1$ gives each piece within $2\times10^{-17}$ of its static limit and each outside fraction within $10^{-12}$ in absolute value. For the real-frequency core example (`km_obstructions`), use $k_z=K\sinh t$ and split at $t=\operatorname{arcosh}(k_{\rm crit}/K)$ for $K<k_{\rm crit}$. The split and unsplit complex impedances agree to $10^{-32}$ in absolute value.
- **Causality, weights and modes** (`km_obstructions`). The real-axis subtracted dispersion checks for both channels and the transverse imaginary-axis check at $x=0.5,1,2$ have absolute residuals below $10^{-38}$ in test units $\omega_p=\gamma=v^{\rm Tr}=v^{\rm L}=1$, $\omega=0.7$, $\xi=0.8$. Each root is substituted back into the rational Maxwell equation after removing any spurious common factor. The absolute residual divided by $\omega_p^2+c^2k^2$ is below $10^{-30}$ for both the bare and illustrative core samples.
- **Quantum tests** (`lindhard`, `qed_3p1`, `graphene_2p1`). Equation (13) is integrated on intervals separated by the particle-hole edges for $z=0.1,0.2,0.5,0.8,1,1.5,5$. The normalized residuals are below $10^{-38}$. The two Fermi-sphere integrals in (9) agree with the logarithms within $10^{-38}$ at $(z,u)=(0.2,0.25+0.1i)$ and $(1.3,1.7+0.2i)$. Equation (16) agrees with angular integration at $p=1.7$, $m=1$, $q_0=0.3+0.1i$, $k=0.5$ within $10^{-38}$. For $k/p_F=10^{-5}$ and $p_F/m=0.005,0.1,1,10$ the integral agrees with the limiting coefficient (17) within $3.4\times10^{-10}$ relative. This last difference includes the finite $k$. The graphene bubble per two-component species, in units $\hbar=v_F=e=k_B=1$, has $P/K^2=0.01326283$ at $T=1,\mu=0,K=0.02$ compared to $1/(24\pi)=0.01326291$ in the small-$K$ limit.
- **Refinements** (`convergence`, `graphene_2p1`). The transverse sum rule at $z=0.8$ is repeated at 15, 25, 40 and 60 decimal digits. At $K=0.5,\mu=1,T=0.05$ the finite-temperature contribution to the sheet bubble changes by $1.3\times10^{-12}$ from the $160\times96$ to the $240\times144$ Gauss–Legendre mesh. At $K=2.5,\mu=1,T=0.01$ the absolute difference from the separate thermal average of §2.3 falls from $1.74\times10^{-6}$ to $8.88\times10^{-10}$ on changing the mesh from $256\times160$ to $400\times480$.
- **Cu calculations** (`dhital_2026`, `convergence`). For (25) with $f_d=50$ Hz and $h=d=42$ mm, increasing $2hK_{\max}$ from 40 to 60 changes the complex Drude field by less than $4\times10^{-17}$ relative and the KM field by $9.89\times10^{-16}$ relative. The partial fractions and direct integration to $t=85$ agree on $r_s$ within $10^{-29}$ at 50 Hz and $K=10^{-5},20,200\ \mathrm{m}^{-1}$. At $K=20\ \mathrm{m}^{-1}$ increasing the upper limit of $t$ from 30 to 45 in the Cu impedance changes $r_s$ by $2.4\times10^{-13}$ in absolute value.

## References

1. G. L. Klimchitskaya and V. M. Mostepanenko, [Theory-experiment comparison for the Casimir force between metallic test bodies: A spatially nonlocal dielectric response](https://arxiv.org/abs/2112.07283), Phys. Rev. A **105**, 012805 (2022). Equation numbers here refer to arXiv:2112.07283v2.
2. V. M. Mostepanenko and G. L. Klimchitskaya, [Recent solution to the Casimir puzzle awaits its experimental confirmation](https://arxiv.org/abs/2506.14955), Int. J. Mod. Phys. A **40**, 2543005 (2025). See the text following Eq. (9) in arXiv:2506.14955.
3. C. Henkel, [Electromagnetic Response of the Electron Gas and the Thermal Casimir Pressure Anomaly](https://arxiv.org/abs/2411.12538), Int. J. Mod. Phys. A **40**, 2543007 (2025). See the text following Eq. (35) in arXiv:2411.12538v2.
4. J.-S. Wang, [Beyond the Drude model: surface and non-local effects in near-field radiative heat transfer and the Casimir puzzle](https://arxiv.org/abs/2502.10656), Phys. Rev. B **111**, 245404 (2025).
5. M. Bordag, I. Fialkovsky, N. Khusnutdinov and D. Vassilevich, [Bulk contributions to the Casimir interaction of Dirac materials](https://arxiv.org/abs/2107.10369), Phys. Rev. B **104**, 195431 (2021).
6. M. Koshino and I. F. Hizbullah, [Magnetic susceptibility in three-dimensional nodal semimetals](https://arxiv.org/abs/1510.02191), Phys. Rev. B **93**, 045201 (2016).
7. G. L. Klimchitskaya and V. M. Mostepanenko, [Quantum field theoretical framework for the electromagnetic response of graphene and dispersion relations with implications to the Casimir effect](https://arxiv.org/abs/2305.16762), Phys. Rev. D **107**, 105007 (2023).
8. M. Koshino, Y. Arimura and T. Ando, [Magnetic field screening and mirroring in graphene](https://arxiv.org/abs/0903.1690), Phys. Rev. Lett. **102**, 177203 (2009).
9. I. V. Fialkovsky, V. N. Marachevsky and D. V. Vassilevich, [Finite temperature Casimir effect for graphene](https://arxiv.org/abs/1102.1757), Phys. Rev. B **84**, 035446 (2011).
10. M. Dhital, G. L. Klimchitskaya, V. M. Mostepanenko and U. Mohideen, [Measurement of the Unusual Dielectric Response to Low-Frequency s-Polarized Evanescent Waves in Metals with Implications for the Casimir Effect](https://arxiv.org/abs/2508.10534), EPL **151**, 26002 (2025).
11. M. Dhital, G. L. Klimchitskaya, V. M. Mostepanenko and U. Mohideen, [Precise experimental investigation of the reflection properties caused by s-polarized evanescent waves and the Casimir puzzle](https://arxiv.org/abs/2611.25856), Phys. Rev. A **114**, 062805 (2026).
12. B. S. Shastry and M. Arciniaga, [Dielectric response of electrons with strong local correlations and long-ranged Coulomb interactions](https://arxiv.org/abs/2111.04891), Ann. Phys. **442**, 168924 (2022), Appendix E.1.
