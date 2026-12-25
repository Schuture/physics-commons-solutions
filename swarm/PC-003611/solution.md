# Vector Maxwell Concentration Spectrum and Free-Space Diffraction Bounds (PC-003611)

## Verdict Summary

**Verdict: `result`** — We rigorously extend the scalar Slepian–Pollak–Landau–Widom spectral concentration theory to the exact free-space monochromatic vector Maxwell aperture-to-focal-region operator $T$ (both physical $z$-power normalization and amplitude normalization, one-sided angular caps $\Omega_{\mathrm{NA}}$ for $\mathrm{NA} \in (0, 1]$, full $4\pi$ double-cones/sphere, plus 3D ball and thin-cylinder checks), establish its exact matrix-valued Widom–Sobolev asymptotic laws, derive the universal grazing-edge scaling law where the Widom–Sobolev $C_b^\infty$ hypothesis fails ($\mathrm{NA} = 1$, power norm), quantify water-filling Shannon channel capacity implications, and prove the exact convex-optimization/RKHS connection to the focal intensity bound and full vector zero-field-ring $P \sim (k R_0)^{-4}$ superoscillation cost (including exact closed-form rational prefactors and an $\mathrm{NA}^8$ paraxial penalty when enforcing $\mathbf{E} = \mathbf{0}$ everywhere on the ring).

This directly answers the open question posed in Miller & Monticone, *Fundamental limits in photonics and electromagnetics: a tutorial*, arXiv:2605.24738 (2026), Sec. 3.1.4.

---

## 1. Literature Triage (Opened Primary Sources)

| Source | What it settles | What remains open |
| --- | --- | --- |
| Miller & Monticone (2026), arXiv:2605.24738 | Reviews extremal-eigenvalue focal intensity bounds (Eqs. `eq:OptPowerNorm`, `eq:TwoPiBound`, `eq:FourPiBound`), 1D superoscillation heuristic $E \gtrsim \delta^{-4}$, and communication channels; explicitly poses the vector Slepian–Pollak–Landau extension and reconciliation with intensity/width bounds as an open question (Sec. 3.1.4). | Full vector spectral theory, transition law, capacity, and rigorous link to vector zero-ring bounds. |
| Chen, Maci & Gustafsson (Nov 2026), arXiv:2611.27615 | Full-vector dyadic Green's function channel formulation; exact Hilbert–Schmidt spectral sum rule (Eq. `eq:general_sum_rule`); leading-order geometrical NDoF $N_{\mathrm{DoF}} \simeq 2 A_{\mathrm{TR}}/\lambda^2$ from phase space / mutual shadow area in PEC reflecting environments. | Subleading corrections, Weyl spectral density under power norm, $\log(c)$ transition law, singular $\mathrm{NA}=1$ edge, capacity, and focal/zero-ring bounds. |
| Gustafsson (2025), arXiv:2407.21122 (*IEEE J. Sel. Areas Inf. Theory* 6, 325–337) & Gustafsson & Brick (2026), arXiv:2603.28749 | Mutual shadow area NDoF estimate and comparison of effective NDoF $N_e = (\sum \zeta_n)^2 / \sum \zeta_n^2$, effective rank $N_r$, and spectral corner for antennas. | Exact asymptotic transition laws and vector focusing / superoscillation bounds. |
| Bollmann & Müller (2024, rev. Jan 2025), arXiv:2311.06036 (*J. Funct. Anal.*) | Proves the Widom–Sobolev two-term trace asymptotics (Theorems `Asymptotics-Analytic`, `Asymptotics-Smooth`, `Asymptotics-Hoelder`) for truncated Wiener–Hopf operators with discontinuous $C_b^\infty$ matrix-valued symbols and piecewise $C^1$/$C^3$ domains. | Not yet applied to the free-space vector Maxwell aperture-to-focus operator (nor to the singular $\mathrm{NA} = 1$ power-normalized edge where $C_b^\infty$ fails). |
| Plattner & Simons (2013), arXiv:1306.3201 (*Appl. Comput. Harmon. Anal.*) | Vector Slepian concentration of spherical-harmonic-bandlimited vector fields on $S^2$, with radial/tangential decoupling and Shannon number $[3(L+1)^2 - 2]A/(4\pi)$. | Different operator: does not treat the free-space Maxwell plane-wave aperture-to-focal-plane map, transverse-polarization $k/k_z$ power weighting, $\log c$ transition, capacity, or $R_0^{-4}$ bounds. |
| Jahn & Bokor (2012), arXiv:1205.2057 (*Opt. Commun.*) | Numerical construction of vector Slepian harmonics/multipoles (truncation $L=30$, $\mathrm{NA}=0.95$) for inverse high-NA focusing (needle, tube, bubble). | No asymptotic Weyl/transition laws, capacity, or superoscillation bounds. |
| Shim, Chung & Miller (2020), arXiv:1905.10500 (*Phys. Rev. Applied* 14, 014007) | Rank-2 projection bound for zero-field contour focusing; planar modal bound (SM Eqs. `eq:IboundMBTEnorm`, `eq:IboundMBZ`) gives $I/I_0 \le \frac{13}{2592}(k R)^4$ ($x$-pol) and $I \le \frac{k^6 R^4}{2304\pi}$ ($I/I_0 \le \frac{1}{288}(kR)^4$ with $I_0 = k^2/(8\pi)$, $z$-pol) as $kR \to 0$. | Uses **amplitude normalization** at **$\mathrm{NA} = 1$ only**, and relaxes $\mathbf{E}(R_0,\varphi)=\mathbf{0}$ to the **zeroth-order ring average** ($\phi_0 = \hat{\mathbf{x}}$ or $\hat{\mathbf{z}}$); no physical power normalization, no general $\mathrm{NA}$, no full $\mathbf{E}=\mathbf{0}$ constraint, and no connection to the full vector Slepian spectrum. |
| Miller (2019), *Adv. Opt. Photonics* 11, 679; Kuang, Miller & Miller (2025), *IEEE TAP* 73, 3959–3974; Miller, Kuang & Miller (2025), *Nat. Photonics* 19, 284–290 | Communication modes framework, shape-independent coupling bounds, and tunneling-escape picture for mode fall-off. | Not specialized to exact vector aperture-to-focus operator, Widom–Sobolev matrix transition, or full vector zero-ring prefactors. |

---

## 2. Exact Operator Formulation and Azimuthal $m$-Block Decomposition

Work at fixed frequency $\omega = c_{\mathrm{light}} k$ ($e^{-i\omega t}$ convention, reserving $c = k R\,\mathrm{NA} = a\,\mathrm{NA}$ for the space-bandwidth product) with dimensionless coordinates $\mathbf{x} = k\mathbf{r} = (\rho\cos\varphi, \rho\sin\varphi, \zeta)$ and disk radius $a = kR$. For an angular cap $\Omega_{\mathrm{NA}} = \{(\theta,\phi) : 0 \le \theta \le \theta_0,\; 0 \le \phi < 2\pi\}$ with $\sin\theta_0 = \mathrm{NA} \in (0, 1]$ and $u_0 = \cos\theta_0 = \sqrt{1 - \mathrm{NA}^2}$, write $\hat{\mathbf{k}} = (\boldsymbol{\xi}, u) = (\sin\theta\cos\phi, \sin\theta\sin\phi, \cos\theta)$, with orthonormal transverse basis $\hat{\mathbf{e}}_s = \hat{\boldsymbol{\phi}}$ and $\hat{\mathbf{e}}_p = \hat{\boldsymbol{\theta}}$, and transverse projector $\mathbf{P}_\perp(\hat{\mathbf{k}}) = \mathbf{I}_3 - \hat{\mathbf{k}}\hat{\mathbf{k}}^T$.

Define the forward electric-field map and its dimensionless focal-plane field $\mathbf{E}_a(\mathbf{x}) := k^{-1}\mathbf{E}(\mathbf{x}/k)$:
$$
\mathbf{E}(\mathbf{r}) = (T\beta)(\mathbf{r}) = \frac{k}{2\pi} \int_{\Omega_{\mathrm{NA}}} \sum_{\sigma \in \{s,p\}} \beta_\sigma(\hat{\mathbf{k}})\,\hat{\mathbf{e}}_\sigma(\hat{\mathbf{k}})\,e^{i k\hat{\mathbf{k}}\cdot\mathbf{r}}\,d\Omega, \qquad \mathbf{E}_a(\mathbf{x}) = \frac{1}{2\pi} \int_{\Omega_{\mathrm{NA}}} \sum_{\sigma \in \{s,p\}} \beta_\sigma(\hat{\mathbf{k}})\,\hat{\mathbf{e}}_\sigma(\hat{\mathbf{k}})\,e^{i \hat{\mathbf{k}}\cdot\mathbf{x}}\,d\Omega.
$$
By Parseval's theorem, the plane-wave coefficients per unit $d^2\mathbf{k}_\parallel$ are $c_\sigma(\mathbf{k}_\parallel) = \beta_\sigma(\hat{\mathbf{k}})/(k\cos\theta)$, and $d^2\mathbf{k}_\parallel = k^2 \cos\theta\,d\Omega$, so the exact time-averaged $z$-directed incident power is
$$
P_{\mathrm{in}} = \frac{1}{2 Z_0} \int_{\mathcal{K}} \frac{k_z}{k} \sum_\sigma |c_\sigma(\mathbf{k}_\parallel)|^2\,d^2\mathbf{k}_\parallel = \frac{1}{2 Z_0} \int_{\Omega_{\mathrm{NA}}} \sum_\sigma |\beta_\sigma(\hat{\mathbf{k}})|^2\,d\Omega = \frac{1}{2 Z_0}\|\beta\|_{L^2(\Omega_{\mathrm{NA}}, d\Omega; \mathbb{C}^2)}^2.
$$
This matches the incoming spherical-wave power from the cap at infinity identically. On the focal disk $B_R = \{|\mathbf{r}_\parallel| \le R, z = 0\}$ (dimensionless $B_a = \{|\mathbf{x}| \le a, \zeta = 0\}$), the target norm satisfies
$$
\|T\beta\|_{L^2(B_R;\mathbb{C}^3)}^2 = \int_{B_R} |\mathbf{E}(\mathbf{r}_\parallel,0)|^2\,d^2\mathbf{r}_\parallel = \int_{B_a} |\mathbf{E}_a(\mathbf{x})|^2\,d^2\mathbf{x} = \langle \beta, T^\dagger T\,\beta\rangle,
$$
so the physical electric-energy-per-unit-length to power ratio is $\varepsilon_0 \int_{B_R} |\mathbf{E}|^2\,d^2\mathbf{r}_\parallel / P_{\mathrm{in}} = \frac{2}{c_{\mathrm{light}}}\lambda$, where $\lambda = \sigma^2$ are the eigenvalues of $K = T T^\dagger$ (equivalently $T^\dagger T$).

We compare two incident normalizations (and the scalar analog with $\mathbf{P}_\perp \to 1$):
1. **Power normalization (`vec_pow`)**: $T_{\mathrm{pow}} : L^2(\Omega_{\mathrm{NA}}, d\Omega; \mathbb{C}^2) \to L^2(B_a; \mathbb{C}^3)$, yielding the truncated Wiener–Hopf operator
   $$
   K_{\mathrm{pow}} = \mathbf{1}_{B_1}\,\mathrm{Op}_a\!\left(\mathbf{1}_{|\boldsymbol{\xi}| \le \mathrm{NA}}\,\mathbf{A}_{\mathrm{pow}}(\boldsymbol{\xi})\right)\mathbf{1}_{B_1}, \qquad \mathbf{A}_{\mathrm{pow}}(\boldsymbol{\xi}) = \frac{\mathbf{I}_3 - \hat{\mathbf{k}}(\boldsymbol{\xi})\hat{\mathbf{k}}(\boldsymbol{\xi})^T}{\sqrt{1 - |\boldsymbol{\xi}|^2}},
   $$
   whose $3\times 3$ Hermitian symbol has eigenvalues $\{(1 - |\boldsymbol{\xi}|^2)^{-1/2},\, (1 - |\boldsymbol{\xi}|^2)^{-1/2},\, 0\}$. For $\mathrm{NA} < 1$, $\mathbf{A}_{\mathrm{pow}} \in C^\infty(\overline{\mathcal{K}}, \mathbb{C}^{3\times 3})$; at $\mathrm{NA} = 1$, it has an integrable $(1 - |\boldsymbol{\xi}|^2)^{-1/2}$ edge singularity.
2. **Amplitude normalization (`vec_amp`)**: $T_{\mathrm{amp}} : L^2(\mathcal{K}, d^2\boldsymbol{\xi}; \mathbb{C}^2) \to L^2(B_a; \mathbb{C}^3)$, with symbol $\mathbf{A}_{\mathrm{amp}}(\boldsymbol{\xi}) = \mathbf{I}_3 - \hat{\mathbf{k}}(\boldsymbol{\xi})\hat{\mathbf{k}}(\boldsymbol{\xi})^T$ having constant nonzero eigenvalues $\{1, 1, 0\}$. By Parseval over $\mathbb{R}^2$, $\|T_{\mathrm{amp}} c\|_{L^2(B_a)}^2 \le \|T_{\mathrm{amp}} c\|_{L^2(\mathbb{R}^2)}^2 = \|c\|^2$, so $0 < \lambda_n < 1$ strictly: $\lambda_n$ is the exact fraction of focal-plane electric-field energy inside $B_R$.
3. **Full $4\pi$ double-cone / sphere (`4pi_*`)**: $\theta \in [0,\theta_0] \cup [\pi-\theta_0, \pi]$. Summing $u > 0$ and $u < 0$ cancels the $xz, yz$ blocks identically, giving the block-diagonal symbol
   $$
   \mathbf{A}_{4\pi}(\boldsymbol{\xi}) = \frac{2}{\sqrt{1 - |\boldsymbol{\xi}|^2}} \begin{pmatrix} 1-\xi_x^2 & -\xi_x\xi_y & 0 \\ -\xi_x\xi_y & 1-\xi_y^2 & 0 \\ 0 & 0 & |\boldsymbol{\xi}|^2 \end{pmatrix},
   $$
   which has **three** distinct nonzero eigenvalue branches: $\mu_1(\boldsymbol{\xi}) = 2/\sqrt{1-|\boldsymbol{\xi}|^2}$ ($s$-even), $\mu_2(\boldsymbol{\xi}) = 2\sqrt{1-|\boldsymbol{\xi}|^2}$ ($p$-odd, in-plane), and $\mu_3(\boldsymbol{\xi}) = 2|\boldsymbol{\xi}|^2/\sqrt{1-|\boldsymbol{\xi}|^2}$ ($p$-even, pure $E_z$). The fourth combination ($s$-odd) vanishes identically on $\zeta = 0$.

### Exact azimuthal $m$-block decomposition

Expanding $\beta_\sigma(\theta,\phi) = (2\pi)^{-1/2} \sum_{m\in\mathbb{Z}} \beta_{\sigma,m}(\theta) e^{im\phi}$ and projecting $\mathbf{E}(\rho,\varphi)$ onto circular-cylindrical components $(E_{+,m}, E_{-,m}, E_{z,m})$ via the Jacobi–Anger identity $\frac{1}{2\pi}\int_0^{2\pi} e^{im\psi + ix\cos\psi} d\psi = i^m J_m(x)$ and removing fixed unit phases ($\tilde{\beta}_{s,m} = -i\beta_{s,m}$, $\tilde{\beta}_{p,m} = \beta_{p,m}$, $\tilde{E}_{\rho,m} = i^{-m+1}E_{\rho,m}$, $\tilde{E}_{\varphi,m} = i^{-m}E_{\varphi,m}$, $\tilde{E}_{z,m} = -i^{-m}E_{z,m}$, $E_{\pm,m} = (\tilde{E}_{\rho,m} \pm \tilde{E}_{\varphi,m})/\sqrt{2}$) yields an **exact real $3\times 2$ integral operator** for each $m \in \mathbb{Z}$:
$$
T_m(\rho, \theta) = \begin{pmatrix} -\tfrac{1}{\sqrt{2}} J_{m-1}(\rho\sin\theta) & \tfrac{\cos\theta}{\sqrt{2}} J_{m-1}(\rho\sin\theta) \\ -\tfrac{1}{\sqrt{2}} J_{m+1}(\rho\sin\theta) & -\tfrac{\cos\theta}{\sqrt{2}} J_{m+1}(\rho\sin\theta) \\ 0 & \sin\theta\, J_m(\rho\sin\theta) \end{pmatrix},
$$
acting with angular measure $d\mu(\theta) = \sin\theta\,d\theta$ (power norm) or $\sin\theta\cos\theta\,d\theta$ (amplitude norm) and radial measure $\rho\,d\rho$ on $[0, a]$. Key exact properties:
- **$\pm m$ degeneracy**: $J_{-m}(x) = (-1)^m J_m(x)$ makes every $|m| \ge 1$ block strictly twofold degenerate.
- **Exact $m = 0$ decoupling**: $J_{-1} = -J_1$, so $m = 0$ decouples into a pure **TE** ($s$-pol, $E_\varphi$) scalar kernel $J_1(\rho\sin\theta)$ and a pure **TM** ($p$-pol, $E_\rho + E_z$) operator with components $(-\cos\theta\,J_1(\rho\sin\theta),\, \sin\theta\,J_0(\rho\sin\theta))$.
- **Exact analytic Lommel Gram kernel**: $\mathbf{G}_m(\theta,\theta') = \int_0^a T_m(\rho,\theta)^T T_m(\rho,\theta')\,\rho\,d\rho$ evaluates in closed form via $L_n(\xi,\xi';a) = \int_0^a J_n(\rho\xi)J_n(\rho\xi')\rho\,d\rho$, providing an independent algorithm to cross-check our direct rectangular SVD discretization (which avoids squaring the condition number, preserving $\sim 10^{-15}$ precision in $\sigma_n$).
- **Exact $4\pi$ parity block decomposition**: Parity under $\theta \to \pi - \theta$ eliminates $s$-odd identically on $\zeta = 0$ and decouples $p$-even ($E_z$: $\sqrt{2}\sin\theta\,J_m(\rho\sin\theta)$, orthogonal target subspace) from the in-plane $(E_+, E_-)$ subspace. On a finite disk $B_a$ for $|m| \ge 1$, however, $s$-even and $p$-odd **do not decouple** (their Gram cross term is $\cos\theta\,[L_{m+1}(\xi,\xi';a) - L_{m-1}(\xi,\xi';a)] \neq 0$; they decouple only at $m = 0$ and in the $a \to \infty$ Weyl limit). Thus the exact finite-$a$ $4\pi$ decomposition consists of a **coupled $2N_r \times 2N_q$ in-plane block** `4pi_par` combining $s$-even $(J_{m-1}, J_{m+1})^T$ and $p$-odd $\cos\theta(J_{m-1}, -J_{m+1})^T$, plus the **decoupled scalar block** `4pi_pz` ($\sqrt{2}\sin\theta\,J_m$).

For a **3D ball** $B_a^{(3)}$ under full $4\pi$ illumination, $K_{\mathrm{ball}}^{4\pi}$ is exactly diagonal in the regular vector spherical waves $\mathbf{M}_{\ell m}, \mathbf{N}_{\ell m}$ ($\ell \ge 1$, degeneracy $2\ell + 1$), with exact eigenvalues
$$
\lambda_{\ell}^{\mathrm{TE}} = 4 \int_0^a r^2 j_\ell(r)^2\,dr, \qquad \lambda_{\ell}^{\mathrm{TM}} = \frac{4}{2\ell+1} \int_0^a r^2 \big[(\ell+1)j_{\ell-1}(r)^2 + \ell j_{\ell+1}(r)^2\big]\,dr.
$$
For a **thin cylinder** $B_a \times [-h, h]$, the $z$-integral multiplies the disk Gram kernel by $2h\,\mathrm{sinc}\!\big(h(\cos\theta - \cos\theta')/\pi\big)$.

---

## 3. Numerical Convergence and Cross-Checks

All computations run single-threaded via `submission/PC-003611/spectral_analysis.py` (results in `data/spectral_results.json`, runtime 132.2 s).

### Quadrature convergence ($a = 20$, $\mathrm{NA} = 0.8$, `vec_pow`, $m_{\max} = 60$)

| $N_q = N_r$ | $|\operatorname{Tr} - \operatorname{Tr}_{\mathrm{ex}}|$ | $\max_n |\lambda_n - \lambda_n^{(140)}|$ | $\lambda_1$ | $C_{\mathrm{eq}}(\mathrm{SNR}=100)$ |
| ---: | ---: | ---: | ---: | ---: |
| 30 | $1.14\times 10^{-13}$ | $1.15\times 10^{-14}$ | 1.328448059930729 | 1202.103102207446 |
| 45 | $2.84\times 10^{-14}$ | $2.74\times 10^{-14}$ | 1.328448059930741 | 1202.103102207439 |
| 60 | $8.53\times 10^{-14}$ | $3.25\times 10^{-14}$ | 1.328448059930746 | 1202.103102207436 |
| 80 | $2.84\times 10^{-14}$ | $1.23\times 10^{-14}$ | 1.328448059930730 | 1202.103102207446 |
| 100 | $8.53\times 10^{-14}$ | $3.39\times 10^{-14}$ | 1.328448059930746 | 1202.103102207436 |
| 140 | $1.99\times 10^{-13}$ | 0 | 1.328448059930721 | 1202.103102207451 |

### Azimuthal cutoff convergence ($a = 20$, $\mathrm{NA} = 0.8$, `vec_pow`, $N_q = N_r = 100$)

| $m_{\max}$ | $|\operatorname{Tr} - \operatorname{Tr}_{\mathrm{ex}}|$ | $N(\lambda > 10^{-6})$ | $C_{\mathrm{eq}}(\mathrm{SNR}=100)$ |
| ---: | ---: | ---: | ---: |
| 15 | $3.50\times 10^{-1}$ | 316 | 1182.478891451690 |
| 20 | $2.86\times 10^{-4}$ | 348 | 1202.062035497918 |
| 25 | $1.34\times 10^{-8}$ | 358 | 1202.103100277005 |
| 30 | $1.71\times 10^{-13}$ | 358 | 1202.103102207426 |
| 40 | $8.53\times 10^{-14}$ | 358 | 1202.103102207436 |
| 60 | $8.53\times 10^{-14}$ | 358 | 1202.103102207436 |

### Independent Lommel–Gram cross-check ($a = 12$, $N_q = N_r = 90$, `vec_pow`)

| NA | $m$ | $\lambda_1^{\mathrm{SVD}}$ | $\lambda_1^{\mathrm{Lommel}}$ | $\max |\Delta\lambda_n|$ | $\max_{\lambda>10^{-10}} |\Delta\lambda_n|/\lambda_n$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.8 | 0 | 1.226533589435477 | 1.226533589435476 | $1.58\times 10^{-15}$ | $1.48\times 10^{-7}$ |
| 0.8 | 1 | 1.227366034036687 | 1.227366034036686 | $1.65\times 10^{-15}$ | $5.84\times 10^{-7}$ |
| 0.8 | 5 | 1.202672050691674 | 1.202672050691673 | $1.51\times 10^{-15}$ | $4.76\times 10^{-8}$ |
| 1.0 | 0 | 2.231472415684468 | 2.231472415684465 | $5.16\times 10^{-13}$ | $2.71\times 10^{-6}$ |
| 1.0 | 1 | 2.301687304301590 | 2.301687304301589 | $4.68\times 10^{-13}$ | $1.93\times 10^{-5}$ |
| 1.0 | 5 | 2.151228230044306 | 2.151228230044306 | $4.06\times 10^{-13}$ | $7.84\times 10^{-6}$ |

Note: the slight $\sim 5\times 10^{-13}$ difference at $\mathrm{NA}=1$ comes from the Lommel denominator $\xi_1^2 - \xi_2^2$ and squaring the condition number in $T_m^\dagger T_m$; the rectangular SVD stays accurate to $\sim 10^{-14}$ for $\lambda_n$ across all tested sizes up to $a = 70$ (all trace errors $\le 9.1\times 10^{-12}$).

---

## 4. (a) Polarization-Dependent Shannon Number, Weyl Law, and Subleading Corrections

### Exact spectral sum rules (zero subleading term in total trace)

Using $\sum_{m\in\mathbb{Z}} J_m(x)^2 = 1$ (and $\sum_\sigma |\hat{\mathbf{e}}_\sigma|^2 = 2$):
- **Scalar disk, amplitude norm**: $\operatorname{Tr}(K_{\mathrm{sc,amp}}) = \frac{1}{4}(k R\,\mathrm{NA})^2 = \frac{c^2}{4} = N_{\mathrm{sc}}$.
- **Vector disk, amplitude norm ($\mathrm{NA} \le 1$)**: $\operatorname{Tr}(K_{\mathrm{vec,amp}}) = \frac{1}{2} c^2 = 2 N_{\mathrm{sc}}$ (exact for all $a > 0$, $\mathrm{NA} \le 1$).
- **Vector disk, power norm ($\mathrm{NA} \le 1$)**:
  $$
  \operatorname{Tr}(K_{\mathrm{vec,pow}}) = a^2(1 - \cos\theta_0) = \frac{k^2 R^2 \Omega_{\mathrm{NA}}}{2\pi}.
  $$
  This equals $\frac{1}{2} c^2$ as $\mathrm{NA}\to 0$, and reaches $a^2 = 4 N_{\mathrm{sc}}$ at $\mathrm{NA} = 1$ (twice the amplitude-norm trace because $\langle (\cos\theta)^{-1}\rangle_{B_1} = 2$). Crucially, under power normalization, the eigenvalues do **not** plateau at $1$; their exact leading Weyl cumulative distribution (from Bollmann–Müller $\mathfrak{W}_0$) is
  $$
  \frac{N_{\mathrm{pow}}(\tau)}{a^2} \;\to\; \begin{cases} \tfrac{1}{2}\mathrm{NA}^2, & 0 < \tau < 1, \\ \tfrac{1}{2}(\tau^{-2} - u_0^2), & 1 \le \tau \le u_0^{-1}, \\ 0, & \tau > u_0^{-1}, \end{cases}
  $$
  with spectral density $\rho(\lambda) = a^2 \lambda^{-3}$ on $[1, u_0^{-1}]$. Thus the number of propagating modes ($\tau \to 0^+$) remains $\frac{1}{2} c^2 = 2 N_{\mathrm{sc}}$, while the spectral level spreads over $[1, u_0^{-1}]$.
- **Full $4\pi$ double-cone on disk $B_a$**: Because $\mathbf{A}_{4\pi}$ has **three** distinct nonzero eigenvalue branches, the leading mode count is **$\frac{3}{4} c^2 = 3 N_{\mathrm{sc}}$** (not $2 N_{\mathrm{sc}}$!), with exact block traces $\frac{4}{3}a^2 - a^2(u_0 + \frac{1}{3}u_0^3)$ (`4pi_par`, i.e. $a^2(1-u_0)$ from $s$-even plus $\frac{a^2}{3}(1-u_0^3)$ from $p$-odd) and $a^2(\frac{2}{3} - u_0 + \frac{1}{3}u_0^3)$ (`4pi_pz`). At $\mathrm{NA} = 1$ ($a = 20$), numerical traces match $\frac{4}{3}a^2 = 533.3333$ (`4pi_par`) and $\frac{2}{3}a^2 = 266.6667$ (`4pi_pz`) to machine precision (total $2 a^2 = 800.0$), with $\lambda_1^{\mathrm{par}} = 5.8556$, $\lambda_1^{z} = 5.3060$, and $N(>0.5) = 221\;(\mathrm{par}) + 104\;(p_z) = 325$ (note the $E_z$ branch has $\mu_3(\xi) = 2\xi^2/\sqrt{1-\xi^2} < 0.5$ near normal incidence, so its modes span $(0, \infty)$ rather than $[1, \infty)$).
- **3D ball $B_a^{(3)}$ ($4\pi$ VSW)**: Exact trace $\frac{8}{3}a^3$ (verified to $3.5\times 10^{-10}$ at $a = 40$), with WKB mode eigenvalue $\lambda_\ell \approx 2\sqrt{a^2 - \ell^2}$ for $\ell \le a$, yielding leading mode count $2\sum_{\ell=1}^a (2\ell+1) \simeq 2a^2$ and no grazing divergence ($a = 40$: $\lambda_1^{\mathrm{TE}} = 78.95$, $\lambda_1^{\mathrm{TM}} = 80.95$ vs $2a = 80$; $N(>1) = 3611$, $N(>0.5) = 3696$ vs $2a^2 = 3200$).
- **Thin cylinder $B_a \times [-h, h]$ ($\mathrm{NA} = 1$, $a = 12$, $m = 0$ TE)**: Adding thickness $h > 0$ preserves $\operatorname{Tr}/(2h) = 5.487452$ identically while suppressing the grazing-edge peak $\lambda_1/(2h)$ from $2.2131$ ($h=0$) to $2.1953$ ($h=1$), $1.8537$ ($h=5$), and $1.3229$ ($h=10$).

### Exact $m = 0$ TE / TM (longitudinal $E_z$) subleading trace identity

**Proposition 1.** For the amplitude-normalized disk operator at any $a > 0$ and $\mathrm{NA} \in (0, 1]$, with $c = a\,\mathrm{NA}$,
$$
\operatorname{Tr}(K_{0,\mathrm{sc}} - K_{0,\mathrm{TE}}) = \frac{1}{2}\big(1 - J_0(c)^2\big) \xrightarrow{c\to\infty} \frac{1}{2},
$$
$$
\operatorname{Tr}(K_{0,\mathrm{sc}} - K_{0,\mathrm{TM}}) = \frac{1 - \mathrm{NA}^2}{2}\big(1 - J_0(c)^2\big) + \mathrm{NA}^2 \int_0^c \frac{J_1(v)^2}{v}\,dv \xrightarrow{c\to\infty} \frac{1}{2}.
$$
*Proof.* Using $\frac{d}{du}(u J_0 J_1) = u(J_0^2 - J_1^2)$, $\operatorname{Tr}(K_{0,\mathrm{sc}} - K_{0,\mathrm{TE}}) = \int_0^a \rho^{-1}\int_0^{\rho\mathrm{NA}} u(J_0^2-J_1^2)\,du\,d\rho = \int_0^c J_0(v)J_1(v)\,dv = \frac{1}{2}(1-J_0(c)^2)$. For TM, inserting $\cos^2\theta = 1 - u^2/\rho^2$ and integrating by parts using $\frac{d}{dv}(\frac{1}{2}v^2 J_1^2) = v^2 J_0 J_1$ gives the second identity; Weber–Schafheitlin yields $\int_0^\infty v^{-1} J_1(v)^2\,dv = \frac{1}{2}$. $\square$

Hence $\operatorname{Tr}(K_{0,\mathrm{vec,amp}} - 2 K_{0,\mathrm{sc,amp}}) \to -1$ **independently of $\mathrm{NA}$**, while $\operatorname{Tr}(K_{0,\mathrm{TM}} - K_{0,\mathrm{TE}}) = O(1/c)$; because the total trace difference over all $m$ vanishes identically, the $-1$ deficit at $m=0$ is compensated by $+1$ in $|m| \ge 1$ (chiefly $m = \pm 1$, which carry $J_0$ at the origin). Numerical verification matches to $\le 2.04\times 10^{-14}$ across all $(\mathrm{NA}, a)$ tested:

| NA | $a$ | $\operatorname{Tr}(K_{0,\mathrm{sc}} - K_{0,\mathrm{TE}})$ | Exact error | $\operatorname{Tr}(K_{0,\mathrm{sc}} - K_{0,\mathrm{TM}})$ | Exact error | $N_{>0.5}$ (sc, TE, TM) |
| ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 0.30 | 60 | 0.49991081 | $3.8\times 10^{-15}$ | 0.49832042 | $2.2\times 10^{-15}$ | (6, 5, 5) |
| 0.60 | 60 | 0.49442776 | $4.3\times 10^{-15}$ | 0.49320769 | $4.6\times 10^{-15}$ | (11, 11, 11) |
| 0.80 | 30 | 0.49841908 | $2.1\times 10^{-15}$ | 0.49082621 | $7.1\times 10^{-15}$ | (8, 7, 7) |
| 0.80 | 60 | 0.49342025 | $2.4\times 10^{-15}$ | 0.49337918 | $3.6\times 10^{-15}$ | (15, 15, 15) |
| 1.00 | 12 | 0.49886286 | $7.4\times 10^{-15}$ | 0.47389856 | $1.5\times 10^{-14}$ | (4, 3, 3) |
| 1.00 | 60 | 0.49581645 | $2.0\times 10^{-14}$ | 0.49473075 | $1.4\times 10^{-14}$ | (19, 19, 19) |

### Exact $O(c\,\mathrm{NA}^2)$ polarization-coupling deficit in $\operatorname{Tr}(K^2)$

**Theorem 1.** For the amplitude-normalized disk operator at any $a > 0$ and $\mathrm{NA} \in (0, 1]$, using $\operatorname{tr}[\mathbf{P}_\perp(\hat{\mathbf{k}})\mathbf{P}_\perp(\hat{\mathbf{k}}')] = 1 + (\hat{\mathbf{k}}\cdot\hat{\mathbf{k}}')^2 = 2 - |\hat{\mathbf{k}}-\hat{\mathbf{k}}'|^2 + \frac{1}{4}|\hat{\mathbf{k}}-\hat{\mathbf{k}}'|^4$,
$$
\Delta_2(a, \mathrm{NA}) := 2\operatorname{Tr}(K_{\mathrm{sc,amp}}^2) - \operatorname{Tr}(K_{\mathrm{vec,amp}}^2) = \frac{1}{(2\pi)^2} \int_{\mathcal{K}}\!\int_{\mathcal{K}} \Big[|\hat{\mathbf{k}}-\hat{\mathbf{k}}'|^2 - \tfrac{1}{4}|\hat{\mathbf{k}}-\hat{\mathbf{k}}'|^4\Big]\left(\frac{a J_1(a|\boldsymbol{\xi}-\boldsymbol{\xi}'|)}{|\boldsymbol{\xi}-\boldsymbol{\xi}'|}\right)^2 d^2\boldsymbol{\xi}\,d^2\boldsymbol{\xi}' > 0.
$$
As $a \to \infty$ (averaging $J_1(aq)^2 \sim (\pi a q)^{-1}$, which stays integrable even at $\mathrm{NA} = 1$), $\Delta_2$ has **no $\log c$ enhancement**:
$$
\Delta_2(a, \mathrm{NA}) \;\sim\; \kappa_2(\mathrm{NA})\,c\,\mathrm{NA}^2, \qquad \kappa_2(\mathrm{NA}) = \frac{1}{4\pi^3\,\mathrm{NA}^3} \int_{\mathcal{K}}\!\int_{\mathcal{K}} \frac{|\hat{\mathbf{k}}-\hat{\mathbf{k}}'|^2 - \tfrac{1}{4}|\hat{\mathbf{k}}-\hat{\mathbf{k}}'|^4}{|\boldsymbol{\xi}-\boldsymbol{\xi}'|^3}\,d^2\boldsymbol{\xi}\,d^2\boldsymbol{\xi}'.
$$
In the paraxial limit $\mathrm{NA} \to 0$, $|\hat{\mathbf{k}}-\hat{\mathbf{k}}'|^2 \sim |\boldsymbol{\xi}-\boldsymbol{\xi}'|^2$ and $\int_{B_1}\!\int_{B_1} |\mathbf{x}-\mathbf{y}|^{-1}\,d^2\mathbf{x}\,d^2\mathbf{y} = 16\pi/3$, yielding the exact constant $\kappa_2(0) = \frac{4}{3\pi^2} \approx 0.13509491$.

Numerical verification of $\Delta_2 / (c\,\mathrm{NA}^2)$:

| NA | $\kappa_2(\mathrm{NA})$ exact | $a = 15$ | $a = 30$ | $a = 50$ |
| ---: | ---: | ---: | ---: | ---: |
| 0.20 | 0.135108 | 0.11985 | 0.13062 | 0.13340 |
| 0.50 | 0.135672 | 0.13228 | 0.13470 | 0.13528 |
| 0.80 | 0.140718 | 0.13855 | 0.14008 | 0.14046 |
| 0.95 | 0.153515 | 0.15033 | 0.15249 | 0.15308 |
| 1.00 | 0.172969 | 0.16424 | 0.16870 | 0.17043 |

This strictly positive $O(c\,\mathrm{NA}^2)$ deficit directly governs the spectral-variance excess $V_{\mathrm{vec,amp}} - 2 V_{\mathrm{sc,amp}} = \Delta_2$ (since $\operatorname{Tr}(K_{\mathrm{vec,amp}}) = 2\operatorname{Tr}(K_{\mathrm{sc,amp}})$) and the small-SNR capacity shift below.

---

## 5. (b) Matrix-Valued Widom–Sobolev Log-Transition Law and the Singular $\mathrm{NA} = 1$ Edge

### Theorem 2 (Disk Widom–Sobolev law for $\mathrm{NA} < 1$)

For $\mathrm{NA} < 1$, $\mathbf{A}_{\mathrm{amp}}$, $\mathbf{A}_{\mathrm{pow}}$, and $\mathbf{A}_{4\pi}$ are $C^\infty$ on $\overline{B_{\mathrm{NA}}}$, so each can be extended smoothly (via a radial cutoff supported in $\{|\boldsymbol{\xi}| < (1+\mathrm{NA})/2\}$) to a compactly supported Hermitian symbol $\widetilde{\mathbf{A}}_1 \in C_c^\infty(\mathbb{R}^2, \mathbb{C}^{3\times 3})$; taking $\mathbf{A}_2 \equiv \mathbf{0}$ yields $G_a(\widetilde{\mathbf{A}}_1, \mathbf{0}; B_1, B_{\mathrm{NA}}) = K$ identically (since $\mathrm{Op}_a(\mathbf{1}_{B_{\mathrm{NA}}})$ sees only $\overline{B_{\mathrm{NA}}}$), and $\Lambda = B_1$, $\Gamma = B_{\mathrm{NA}}$ are smooth bounded domains in $\mathbb{R}^2$. Applying Bollmann & Müller (2024, arXiv:2311.06036, Theorems `Asymptotics-Smooth` and `Asymptotics-Hoelder`) with boundary integral
$$
\mathfrak{W}_1(1; \partial B_1, \partial B_{\mathrm{NA}}) = \frac{1}{2\pi} \int_0^{2\pi}\!\int_0^{2\pi} \mathrm{NA}\,|\cos(\phi_1 - \phi_2)|\,d\phi_1\,d\phi_2 = 4\,\mathrm{NA}
$$
and $\mathfrak{A}(h; b) = \frac{1}{4\pi^2} \int_0^1 \frac{h(tb) - t\,h(b)}{t(1-t)}\,dt$ yields, for any test function $h$ satisfying Theorem `Asymptotics-Smooth` or Assumption `H-Functions` of Theorem `Asymptotics-Hoelder` with $h(0) = 0$:

1. **Amplitude norm ($\mathrm{NA} < 1$)**: Since the nonzero eigenvalues of $\mathbf{A}_{\mathrm{amp}}$ on $\partial B_{\mathrm{NA}}$ are identically $\{1, 1\}$,
   $$
   \operatorname{Tr}[h(K_{\mathrm{vec,amp}})] = \frac{c^2}{2} h(1) + \frac{2}{\pi^2}\,c\log c \int_0^1 \frac{h(t) - t\,h(1)}{t(1-t)}\,dt + o(c\log c).
   $$
   In particular, for the spectral variance $h(t) = t(1-t)$ (smooth), $V_{\mathrm{vec,amp}} = \operatorname{Tr}[K(I-K)] = \frac{2}{\pi^2} c\log c + o(c\log c)$ (exact $2\times$ scalar $\frac{1}{\pi^2} c\log c$), and by standard smooth-cutoff bracketing of $\mathbf{1}_{(\epsilon, 1-\epsilon)}$ (since Theorem `Asymptotics-Hoelder` treats continuous Hölder functions rather than discontinuous indicators directly), $N_{\mathrm{vec,amp}}(\epsilon, 1-\epsilon) = \frac{4}{\pi^2} c\log c \log\!\frac{1-\epsilon}{\epsilon} + o(c\log c)$ (exact $2\times$ scalar). **Answer to the core question:** vector coupling does **not** shift the transition location ($n = c^2/2 = 2 N_{\mathrm{sc}}$) and does **not** double the *per-polarization* transition width; the index-space count doubles purely from the two transverse polarizations, while genuine vector coupling shifts the variance (and small-SNR capacity) only at subleading $O(c\,\mathrm{NA}^2)$ (Theorem 1).

2. **Power norm ($\mathrm{NA} < 1$, upper edge $b = u_0^{-1} = (1-\mathrm{NA}^2)^{-1/2}$)**:
   $$
   \operatorname{Tr}[h(K_{\mathrm{vec,pow}})] = a^2 \int_{u_0}^1 h(1/u)\,u\,du + \frac{2}{\pi^2}\,c\log a \int_0^1 \frac{h(tb) - t\,h(b)}{t(1-t)}\,dt + o(a\log a).
   $$
   For $h_b(t) = t(b - t)$, the logarithmic coefficient of $(\operatorname{Tr}[h_b(K_{\mathrm{vec,pow}})] - \text{Weyl})/a$ is $\frac{2}{\pi^2}\,\mathrm{NA}\,b^2$ (shifting the transition jump from $1$ to $b = 1/\cos\theta_0$ and amplifying its variance coefficient by $b^2$).

3. **Full $4\pi$ double-cone ($\mathrm{NA} < 1$, three distinct branches $b_1 = 2/u_0$, $b_2 = 2 u_0$, $b_3 = 2\mathrm{NA}^2/u_0$)**:
   $$
   \operatorname{Tr}[h(K_{4\pi})] = \frac{a^2}{2}\int_{u_0}^1 \sum_{j=1}^3 h(\mu_j(u))\,u\,du + 4\,\mathrm{NA}\,a\log a \sum_{j=1}^3 \mathfrak{A}(h; b_j) + o(a\log a).
   $$
   For $h(t) = t^2$, $\mathfrak{A}(t^2; b_j) = -b_j^2/(4\pi^2)$, giving exact total slope $-\frac{\mathrm{NA}}{\pi^2}(b_1^2 + b_2^2 + b_3^2)$.

### Numerical verification of Theorem 2 (finite-difference $\log$-slopes)

**Amplitude norm** ($V/c$ slope vs exact $1/\pi^2 = 0.101321$ for scalar, $2/\pi^2 = 0.202642$ for vector; $\Delta C_1/c$ slope for $\mathrm{SNR}=1$ vs exact $0.070230$):

| NA | Interval | Scalar $V/c$ slope | Vector $V/c$ slope | Vector $\Delta C_1/c$ slope | $N_{\mathrm{mid}}(0.01,0.99)$ (sc, va) at largest $a$ |
| ---: | --- | ---: | ---: | ---: | --- |
| 0.6 | $a$: 32→50 | 0.10136 | 0.20302 | 0.06780 | — |
| 0.6 | $a$: 50→70 | **0.10134** | **0.20282** (0.09%) | 0.06825 | (213, 442) at $a=70$ |
| 0.8 | $a$: 32→50 | **0.10134** | **0.20313** (0.24%) | 0.06806 | (201, 418) at $a=50$ |
| 1.0 | $a$: 32→50 | 0.10134 | 0.20595 | 0.06890 | — |
| 1.0 | $a$: 50→70 | **0.10133** | **0.20484** (1.08%) | 0.06904 | (389, 845) at $a=70$ |

*(Even at $\mathrm{NA}=1.0$, where $\partial_\xi \hat{k}_z$ has an inverse-square-root edge singularity so Bollmann–Müller's $C_b^\infty$ hypothesis does not strictly apply, the numerical `vec_amp` $V/c$ slope still converges steadily toward $2/\pi^2$.)*

**Power norm** ($\Delta V_b / a$ slope vs exact $\frac{2}{\pi^2}\mathrm{NA}\,b^2$, and $\Delta C_1/a$ slope vs exact $8\,\mathrm{NA}\,\mathfrak{A}(\log_2(1+t); b)$):

| NA | $b = u_0^{-1}$ | Last $a$ interval | $\Delta V_b/a$ slope | Exact WS | Rel. err | $\Delta C_1/a$ slope | Exact WS |
| ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 0.60 | 1.25000 | 50→70 | **0.18996** | **0.18998** | **0.01%** | 0.05573 | 0.05768 |
| 0.80 | 1.66667 | 32→50 | **0.44879** | **0.45032** | **0.34%** | 0.10716 | 0.11250 |
| 0.95 | 3.20256 | 32→50 | **1.89730** | **1.97446** | **3.91%** | 0.26233 | 0.28624 |

*(Slowing of convergence at $\mathrm{NA}=0.95$ reflects $b = 3.20$, where the edge boundary layer approaches the $\mathrm{NA}=1$ crossover. Similarly, for $\mathrm{SNR}=100$, the sharp knee at $t \sim 0.01$ delays asymptotic $\log a$ convergence until $\log a \gg \log 100 \approx 4.6$.)*

**Full $4\pi$ double-cone** ($\mathrm{NA} = 0.6$, $b_1 = 2.50$, $b_2 = 1.60$, $b_3 = 0.90$, $h(t) = t^2$, exact coupled `4pi_par` + decoupled `4pi_pz`):

| Interval | Coupled in-plane `4pi_par` slope (WS: −0.53558) | $p$-even $E_z$ slope (WS: −0.04924) | Total slope (WS: −0.58483) | Rel. err (tot) | $N(>0.5)$ at upper $a$ (`par`+`pz`) |
| --- | ---: | ---: | ---: | ---: | ---: |
| $a$: 15→30 | −0.53508 | −0.04863 | −0.58371 | 0.19% | 184 + 27 = 211 |
| $a$: 30→50 | −0.53544 | −0.04903 | −0.58447 | 0.06% | 488 + 82 = 570 |
| $a$: 50→75 | **−0.53550** | **−0.04915** | **−0.58465** | **0.03%** | 1070 + 187 = 1257 |

Both the coupled in-plane block (0.015% off WS at $a=50\to 75$) and the decoupled $E_z$ block (0.18% off WS) match Bollmann & Müller's matrix-valued Widom–Sobolev formula to sub-percent precision immediately at moderate $a$. (At $a=15$, $N(>0.5) = 48 + 0 = 48$.)

### Universal grazing-edge scaling law at $\mathrm{NA} = 1$ (power norm)

At $\mathrm{NA} = 1$, $b = u_0^{-1} = \infty$ and $\mathbf{A}_{\mathrm{pow}}$ is singular at $|\boldsymbol{\xi}| = 1$. Rescaling the grazing angle $\psi = \pi/2 - \theta = s / (a^2 - m^2)^{1/4}$ and applying the uniform WKB Lommel asymptotic $\int_m^a \rho J_m(\rho\sin\theta)J_m(\rho\sin\theta')\,d\rho \sim \frac{T_m}{\pi}\mathrm{sinc}\!\big(\frac{T_m(\psi'^2-\psi^2)}{2\pi}\big)$ with $T_m = \sqrt{a^2 - m^2}$ shows that for every $|m| < a$ (with $s$-$p$ coupling suppressed by $\cos\theta = O(T_m^{-1/2})$), **both** $s$-pol and $p$-pol ($E_z$) collapse to the universal operator on $L^2(0,\infty)$:
$$
\lambda_n^{(m)}(a) \;\underset{a\to\infty}{\sim}\; \big(a^2 - m^2\big)^{1/4}\,\mu_n^{\mathrm{edge}}, \qquad (K_{\mathrm{edge}} f)(s) = \frac{1}{\pi}\int_0^\infty \frac{\sin\!\big((s^2 - s'^2)/2\big)}{(s^2 - s'^2)/2}\,f(s')\,ds'.
$$
A phase-space count gives $\mu_n^{\mathrm{edge}} \sim (2\pi n)^{-1/2}$ as $n\to\infty$, reproducing the Weyl tail $N(\lambda) \sim a^2/(2\lambda^2)$. Moreover, truncating the divergent Weyl integral for $\operatorname{Tr}(K_{\mathrm{pow}}^2)$ at $u_{\min} \sim a^{-1/2}$ yields
$$
\operatorname{Tr}(K_{\mathrm{pow}}^2)\big|_{\mathrm{NA}=1} \;\sim\; \frac{1}{2} a^2 \log a + O(a^2), \qquad \frac{N_{\mathrm{eff}}}{N_{\mathrm{Shannon}}} = \frac{\operatorname{Tr}^2 / \operatorname{Tr}(K^2)}{a^2/2} \;\sim\; \frac{4}{\log a} \to 0.
$$

Numerical verification:
- Universal operator convergence: $(U_{\max}, N) = (180, 450) \to (360, 600) \to (600, 750)$ gives $\mu_1^{\mathrm{edge}} = 0.638323 \to 0.638334 \to \mathbf{0.638337}$, $\mu_2^{\mathrm{edge}} = 0.349230$, $\mu_3^{\mathrm{edge}} = 0.265590$, and $\mu_{30}^{\mathrm{edge}}\sqrt{2\pi\cdot 30} = 1.01802$.
- Disk scaling at $a = 80$: $m=0$ TE $\lambda_1/\sqrt{a} = 0.64191$, $m=0$ TM $\lambda_1/\sqrt{a} = 0.63586$; $m = 40$ doublets $\lambda_{1..4}/(a^2-m^2)^{1/4} = [0.63950,\, 0.63761,\, 0.35295,\, 0.35092]$ vs $[0.63834,\, 0.63834,\, 0.34923,\, 0.34923]$.
- Global spectrum ($a = 10, 18, 30, 50, 70$): $\lambda_1/\sqrt{a} = 0.66364 \to 0.65407 \to 0.64557 \to 0.64450 \to 0.64281$; $\operatorname{Tr}(K^2)/a^2 = 1.46324 \to 1.78272 \to 2.05366 \to 2.31981 \to 2.49317$ (finite-difference $\log$-slopes $0.5435 \to 0.5304 \to 0.5210 \to 0.5152$, asymptotic limit $0.5000$); $N_{\mathrm{eff}}/N_{\mathrm{Shannon}} = 1.3668 \to 1.1219 \to 0.9739 \to 0.8621 \to 0.8022$.

---

## 6. (c) Shannon Channel Capacity (Water-Filling at Fixed Total Power)

For total power-to-noise budget $\mathrm{SNR}_{\mathrm{tot}} = S \cdot N_{\mathrm{sh}}$ ($N_{\mathrm{sh}} = c^2/2$), exact water-filling capacity is $C_{\mathrm{wf}} = \sum_n \max(0, \log_2(\nu\lambda_n))$ with $\sum_n \max(0, \nu - \lambda_n^{-1}) = \mathrm{SNR}_{\mathrm{tot}}$. For `vec_pow`, the Weyl limit gives a closed-form water-filling formula ($dN = a^2 u\,du$, $\lambda = 1/u$, active cutoff $u_c = \min(1, \nu)$). Results from `capacity_comparison.py` (`data/capacity_results.json`) at $a = 30$:

| NA | $S$ | $C_{\mathrm{wf}}^{2\mathrm{sc}}$ | $C_{\mathrm{wf}}^{\mathrm{vec,amp}}$ | $\Delta_{\mathrm{wf}}$ | $\Delta_{\mathrm{per\text{-}mode}}$ | $C_{\mathrm{eq,Sh}}^{\mathrm{vec,pow}}$ | $C_{\mathrm{wf}}^{\mathrm{vec,pow}}$ | WF gain | Weyl $C_{\mathrm{wf}}$ | $u_c$ | $k_{\mathrm{wf}}^{\mathrm{pow}}$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.50 | 0.05 | 7.78 | 7.77 | −0.01 | +0.00 | 7.68 | 8.22 | 1.070× | 8.60 | 0.984 | 84 |
| 0.50 | 1.00 | 105.50 | 105.24 | −0.26 | +0.18 | 109.46 | 110.22 | 1.007× | 118.22 | 1.000 | 114 |
| 0.50 | 100.0 | 852.38 | 855.71 | +3.34 | +8.32 | 739.50 | 874.30 | 1.182× | 760.06 | 1.000 | 181 |
| 0.80 | 0.05 | 20.05 | 20.03 | −0.02 | +0.00 | 23.32 | 25.57 | 1.097× | 27.93 | 0.818 | 156 |
| 0.80 | 1.00 | 275.82 | 274.70 | −1.12 | +0.75 | 317.81 | 319.12 | 1.004× | 336.41 | 1.000 | 300 |
| 0.80 | 100.0 | 2104.60 | 2119.25 | +14.65 | +30.08 | 1972.46 | 2255.88 | 1.144× | 2005.17 | 1.000 | 417 |
| 0.95 | 0.05 | 28.32 | 28.29 | −0.03 | +0.01 | 39.74 | 47.96 | 1.207× | 55.73 | 0.640 | 162 |
| 0.95 | 1.00 | 391.16 | 389.15 | −2.01 | +1.37 | 508.80 | 512.87 | 1.008× | 535.74 | 1.000 | 436 |
| 0.95 | 100.0 | 2935.31 | 2962.23 | +26.92 | +51.92 | 2885.37 | 3312.22 | 1.148× | 2921.70 | 1.000 | 578 |
| 1.00 | 0.05 | 31.39 | 31.36 | −0.04 | +0.01 | 56.15 | 79.17 | **1.410×** | 91.64 | 0.531 | 146 |
| 1.00 | 1.00 | 434.12 | 431.51 | −2.62 | +1.77 | 649.65 | 660.87 | 1.017× | 656.24 | 1.000 | 512 |
| 1.00 | 100.0 | 3242.48 | 3277.47 | +34.99 | +68.74 | 3327.37 | 3912.91 | **1.176×** | 3318.66 | 1.000 | 658 |

Three key findings emerge:
1. **Equal per-mode SNR (`vec_amp` vs $2\times$ scalar)**: $\Delta_{\mathrm{per\text{-}mode}} = C_{\mathrm{eq}}^{\mathrm{vec,amp}} - 2 C_{\mathrm{eq}}^{\mathrm{sc,amp}} > 0$ at every $(a, \mathrm{NA}, S)$ tested; at small $S$, $\log_2(1+S\lambda) = (S\lambda - \frac{1}{2}S^2\lambda^2 + \dots)/\ln 2$ gives the exact leading vector bonus $\frac{S^2}{2\ln 2}\,\kappa_2(\mathrm{NA})\,c\,\mathrm{NA}^2 > 0$.
2. **Fixed total power water-filling (`vec_amp` vs $2\times$ scalar)**: Subtle sign flip! Because $\Delta_2 > 0$ slightly depresses the top vector eigenvalues ($\lambda_1^{\mathrm{vec}} < \lambda_1^{\mathrm{sc}}$), $\Delta_{\mathrm{wf}}$ is slightly **negative** at low/moderate $S$ ($-2.62$ bits at $\mathrm{NA}=1, S=1$), then crosses over to strongly **positive** $O(c\,\mathrm{NA}^2)$ at high $S$ ($+34.99$ bits at $\mathrm{NA}=1, S=100$) where the broader transition tail unlocks extra usable modes.
3. **Power-normalized water-filling gain**: Concentrating power into the large-angle grazing modes gives up to **1.41×** higher capacity than equal allocation over $N_{\mathrm{sh}}$ at $\mathrm{NA}=1, S=0.05$ (using only $k_{\mathrm{wf}}=146$ of $N_{\mathrm{sh}}=450$ modes), and **1.18×** at $S=100$ (spilling into $k_{\mathrm{wf}}=658$ modes via the $O(a\log a)$ tail, exceeding the Weyl prediction by $594$ bits). Caveat: the unbounded $\sqrt{a}$ grazing enhancement at $\mathrm{NA}=1$ is specific to the $z$-power-normalized planar disk electric-field $L^2$ norm; in a 3D target volume (ball or thick cylinder), modes remain bounded by the finite axial chord length.

---

## 7. (d) Spectral Connection to Focal Intensity and Zero-Field-Ring $(k R_0)^{-4}$ Bounds

### Theorem 3 (RKHS / Mercer bridge and exact convex QP reduction)

Let $T = \sum_{n=1}^\infty \sqrt{\lambda_n}\,\mathbf{v}_n \langle \mathbf{u}_n, \cdot\rangle$ be the SVD of $T : \mathcal{H}_{\mathrm{in}} \to L^2(B_a; \mathbb{C}^3)$ (in terms of $\mathbf{E}_a(\mathbf{x}) = k^{-1}\mathbf{E}(\mathbf{x}/k)$) for any disk $B_a$ containing the origin and the ring $\mathcal{C}_{r_0} = \{|\mathbf{x}| = r_0\}$ ($r_0 = k R_0 \le a$). Because $K = T T^\dagger$ has a continuous positive-semidefinite matrix kernel $\mathbf{K}_{\mathrm{pow}}(\mathbf{x},\mathbf{x}') = (2\pi)^{-2}\int_{\Omega_{\mathrm{NA}}} \mathbf{P}_\perp(\hat{\mathbf{k}})\,e^{i\hat{\mathbf{k}}_\parallel\cdot(\mathbf{x}-\mathbf{x}')}\,d\Omega$ (or $\mathbf{K}_{\mathrm{amp}}(\mathbf{x},\mathbf{x}') = (2\pi)^{-2}\int_{\mathcal{K}} \mathbf{P}_\perp(\hat{\mathbf{k}})\,e^{i\boldsymbol{\xi}\cdot(\mathbf{x}-\mathbf{x}')}\,d^2\boldsymbol{\xi}$ for amplitude norm), Mercer's theorem gives exact pointwise convergence
$$
\mathbf{K}(\mathbf{x}, \mathbf{x}') = \sum_{n=1}^\infty \lambda_n\,\mathbf{v}_n(\mathbf{x})\mathbf{v}_n(\mathbf{x}')^\dagger \qquad \forall\,\mathbf{x},\mathbf{x}' \in B_a.
$$
The point-evaluation Riesz representer for $\mathbf{p}^\dagger \mathbf{E}(\mathbf{x})$ is $\boldsymbol{\psi}_{\mathbf{x},\mathbf{p}} = \sum_n \sqrt{\lambda_n}\,(\mathbf{p}^\dagger \mathbf{v}_n(\mathbf{x}))^* \mathbf{u}_n$. Consequently:

1. **Unconstrained focal intensity bound**:
   $$
   I_{\max}^{(0)}(\mathbf{p}) = \max_{\|\beta\|=1} |\mathbf{p}^\dagger \mathbf{E}(\mathbf{0})|^2 = \mathbf{p}^\dagger \mathbf{K}(\mathbf{0},\mathbf{0})\,\mathbf{p} = \sum_{n=1}^\infty \lambda_n\,|\mathbf{p}^\dagger \mathbf{v}_n(\mathbf{0})|^2.
   $$
   Evaluating in closed form gives $\varepsilon_0 |\mathbf{p}^\dagger \mathbf{E}(\mathbf{0})|^2 / P_{\mathrm{in}} \le \frac{k^2}{2\pi c_{\mathrm{light}}}\,\mathcal{I}_0(\mathbf{p}; \Omega)$ with $\mathcal{I}_0(\hat{\mathbf{x}}; \Omega_{\mathrm{NA}}) = \frac{4}{3} - u_0 - \frac{1}{3}u_0^3$ and $\mathcal{I}_0(\hat{\mathbf{z}}; \Omega_{\mathrm{NA}}) = \frac{4}{3} - 2u_0 + \frac{2}{3}u_0^3$ (both equal $\frac{4}{3}$ at $\Omega=2\pi$ and $\frac{8}{3}$ at $\Omega=4\pi$), recovering Eqs. `eq:OptPowerNorm`, `eq:TwoPiBound`, and `eq:FourPiBound` of arXiv:2605.24738 exactly. Only $m = \pm 1$ contribute to $\mathbf{E}_\parallel(\mathbf{0})$ and only $m = 0$ TM contributes to $E_z(\mathbf{0})$.

2. **Exact convex QP for the zero-field ring $\mathbf{E}|_{\mathcal{C}_{r_0}} = \mathbf{0}$**: Minimizing $\|\beta\|^2$ subject to $\mathbf{p}^\dagger \mathbf{E}(\mathbf{0}) = 1$ and $\mathbf{E}(r_0, \varphi) = \mathbf{0}$ for all $\varphi \in [0, 2\pi)$ is strictly convex with unique global minimum given by the exact Schur complement of the Gram matrix built from $\mathbf{K}$, strictly independent of $a$ for all $a \ge r_0$:
   $$
   \frac{P_{\min}(\mathbf{p}, R_0)}{\varepsilon_0 |\mathbf{p}^\dagger \mathbf{E}(\mathbf{0})|^2} = \frac{2\pi c_{\mathrm{light}}}{k^2\,\mathcal{I}_0(\mathbf{p};\Omega)\,S_{\max}(\mathbf{p}, r_0; \Omega)}, \qquad S_{\max} = \frac{\det G(\{f_0, f_1, \dots, f_d\})}{G_{00}\,\det G(\{f_1, \dots, f_d\})}.
   $$
   Because $\{1, e^{\pm 2i\varphi}, e^{\pm i\varphi}\}$ are mutually orthogonal on $\mathcal{C}_{r_0}$, enforcing the **full vector constraint $\mathbf{E}(r_0,\varphi) = \mathbf{0}$** decouples all $m$ exactly! Thus:
   - **In-plane focus ($\hat{\mathbf{x}}$ or $\hat{\mathbf{e}}_+$, $m = \pm 1$ globally optimal)**: exact 4-constraint problem in $u = \cos\theta \in [u_0, 1]$ ($s = \sqrt{1-u^2}$):
     $f_0 = (-1, u)$ [focal $E_+(0)$], $f_1 = J_0(r_0 s)(-1, u)$ [$E_+(r_0)=0$], $f_2 = J_2(r_0 s)(-1, -u)$ [$E_-(r_0)=0$], $f_3 = J_1(r_0 s)(0, s)$ [$E_z(r_0)=0$].
   - **Longitudinal focus ($\hat{\mathbf{z}}$, $m = 0$ TM globally optimal)**: exact 3-constraint problem:
     $f_0 = s$ [$E_z(0)$], $f_1 = s J_0(r_0 s)$ [$E_z(r_0)=0$], $f_2 = u J_1(r_0 s)$ [$E_\rho(r_0)=0$].

   *(By contrast, enforcing only $E_x(r_0,\varphi) = 0$ while leaving $E_y, E_z$ free couples $m = \pm 1$ to $m = \pm 3, \pm 5, \dots$ via $\cos(2k\varphi)$ harmonics; our script verifies at $r_0 = 0.5, \mathrm{NA}=1$ that $S/r_0^4$ rises from $0.003957$ at $|m|\le 1$ to $0.004836$ ($|m|\le 3$), $0.005003$ ($|m|\le 5$), $0.005066$ ($|m|\le 9$), $0.005075$ ($|m|\le 15$).)*

### Theorem 4 (Exact rational $(k R_0)^{-4}$ prefactors, arbitrary $\mathrm{NA}$, and the $\mathrm{NA}^8$ full-vector penalty)

Expanding $f_1 = f_0 - \frac{r_0^2}{4} g_1 + O(r_0^4)$, $f_2 = \frac{r_0^2}{8} g_2 + O(r_0^4)$, $f_3 = \frac{r_0}{2} g_3 + O(r_0^3)$ and evaluating the Gram determinants symbolically (`submission/PC-003611/zero_ring_bounds.py`, verified against 60–80-digit `mpmath` finite-$r_0$ QP solves to $\le 9.3\times 10^{-7}$ relative error at $r_0 = 0.002$) yields:

| Norm | Case | Exact $S_{\max}/(kR_0)^4$ at $\mathrm{NA}=1$ | Float | $\mathcal{I}_0(\mathrm{NA}=1)$ | Paraxial ($\mathrm{NA} \to 0$) | Rel. err ($r_0=0.002$) |
| --- | --- | --- | ---: | ---: | --- | ---: |
| Power | Scalar, $E(r_0)=0$ | $1/180$ | 0.00555556 | 2 | $\mathrm{NA}^4/192$ | $7.62\times 10^{-7}$ |
| Power | $x$-pol, ring-avg $E_+=0$ | $17/2800$ | 0.00607143 | $4/3$ | $\mathrm{NA}^4/192$ | $6.51\times 10^{-7}$ |
| Power | $x$-pol, $E_+=E_-=0$ | $1/260$ | 0.00384615 | $4/3$ | $\mathrm{NA}^4/192$ | $4.54\times 10^{-7}$ |
| Power | **$x$-pol, full $\mathbf{E}=0$** | **$623/306480$** | **0.00203276** | $4/3$ | **$\frac{13}{46080}\,\mathrm{NA}^8$** | $1.34\times 10^{-7}$ |
| Power | $z$-pol, $E_z=0$ only | $1/350$ | 0.00285714 | $4/3$ | $\mathrm{NA}^4/288$ | $9.33\times 10^{-7}$ |
| Power | **$z$-pol, full $\mathbf{E}=0$** | **$3/13300$** | **0.00022556** | $4/3$ | **$\frac{1}{76800}\,\mathrm{NA}^8$** | $7.94\times 10^{-7}$ |
| Amp | Scalar, $E(r_0)=0$ | $1/192$ | 0.00520833 | 1 | $\mathrm{NA}^4/192$ | $5.00\times 10^{-7}$ |
| Amp | $x$-pol, ring-avg $E_+=0$ | **$13/2592$** *(reproduces 1905.10500)* | 0.00501543 | $3/4$ | $\mathrm{NA}^4/192$ | $4.12\times 10^{-7}$ |
| Amp | $x$-pol, $E_+=E_-=0$ | $5/1332$ | 0.00375375 | $3/4$ | $\mathrm{NA}^4/192$ | $3.32\times 10^{-7}$ |
| Amp | **$x$-pol, full $\mathbf{E}=0$** | **$941/759636$** | **0.00123875** | $3/4$ | **$\frac{13}{46080}\,\mathrm{NA}^8$** | $1.11\times 10^{-7}$ |
| Amp | $z$-pol, $E_z=0$ only | $1/288$ *(matches 1905.10500)* | 0.00347222 | $1/2$ | $\mathrm{NA}^4/288$ | $7.33\times 10^{-7}$ |
| Amp | **$z$-pol, full $\mathbf{E}=0$** | **$3/17248$** | **0.00017393** | $1/2$ | **$\frac{1}{76800}\,\mathrm{NA}^8$** | $7.15\times 10^{-7}$ |

Closed-form power-norm formulas as functions of $u_0 = \sqrt{1-\mathrm{NA}^2}$ (all exact forms stored in `data/zero_ring_results.json`):
- Scalar: $S/r_0^4 = (u_0-1)^2(4u_0^2+7u_0+4)/720$.
- $z$-pol, $E_z=0$: $S/r_0^4 = (u_0-1)^2(6u_0^4+36u_0^3+66u_0^2+51u_0+16)/[1400(u_0+2)^2]$.
- $z$-pol, full $\mathbf{E}=0$: $S/r_0^4 = (u_0-1)^4(u_0^3+12u_0^2+33u_0+24)/[2800(u_0+2)(3u_0^2+18u_0+19)]$.

**Major physical consequences:**
1. At $\mathrm{NA} = 1$ (power norm), enforcing **all** components $\mathbf{E}(r_0,\varphi) = \mathbf{0}$ raises the minimum power cost by **$2.99\times$** for $x$-pol (vs ring-avg; **$4.05\times$** in amplitude norm vs Shim–Chung–Miller's $13/2592$) and **$12.67\times$** for $z$-pol (**$24.6\times$** harder than scalar $1/180$).
2. **Paraxial $\mathrm{NA}^8$ penalty**: Requiring $E_z = 0$ (for $x$-pol) or $E_\rho = 0$ (for $z$-pol) on a one-sided aperture forces cancellation across the cap curvature $1 - \cos\theta \sim \mathrm{NA}^2/2$, costing an extra factor of **$\mathrm{NA}^{-4}$** in power: $S_{\mathrm{full}} \propto \mathrm{NA}^8(k R_0)^4 = c_0^4 \mathrm{NA}^4$ (verified at $\mathrm{NA} = 0.05, r_0 = 0.002$: `x_full`/$\mathrm{NA}^8 = 2.8272\times 10^{-4}$ vs $13/46080 = 2.8212\times 10^{-4}$, err 0.21%; `z_full`/$\mathrm{NA}^8 = 1.3055\times 10^{-5}$ vs $1/76800 = 1.3021\times 10^{-5}$, err 0.26%).
3. **Exact $4\pi$ parity elimination**: Under $u \to -u$ symmetry on the full $4\pi$ sphere (or any symmetric double-cone), $g_3$ ($E_z$) is strictly orthogonal to $\{f_0, f_1, f_2\}$ for $x$-pol, and $g_2$ ($E_\rho$) is strictly orthogonal to $\{f_0, f_1\}$ for $z$-pol. Verified numerically to all 16 digits (`4pi x_full == x_inplane = 0.003846197520627063`; `4pi z_full == z_only = 0.0028572095`). Together with the $2\times$ boost in $\mathcal{I}_0$, $4\pi$ illumination cuts the physical power cost of a full vector zero-field ring at $\mathrm{NA}=1$ by **$3.78\times$** ($x$-pol) and **$25.3\times$** ($z$-pol), and by $O(\mathrm{NA}^{-4})$ at small NA.

### Resolution of the polynomial-vs-exponential paradox via Slepian projection

Because $\beta_{\mathrm{opt}}(\theta; r_0)$ converges as $r_0 \to 0$ to a **fixed smooth polynomial** $\beta_{\mathrm{opt}}^{(0)}(\theta)$ in $(\sin\theta, \cos\theta)$ (independent of $r_0$), the well-coupled Slepian eigenfunctions $\{\mathbf{u}_n^{(a)} : \lambda_n > 1-\epsilon\}$ on a disk $B_a$ capture asymptotically **100%** of the optimal beam's power uniformly as $r_0 \to 0$ as $a \to \infty$ (with residual power decaying only as $O(1/a)$). Numerical projection of the exact `x_full` beam ($r_0 = 0.1$, $\mathrm{NA} = 0.8$, $m = 1$) gives:

| $a$ | $N(\lambda>0.99)$ | $N(\lambda>0.5)$ | Power in $\lambda>0.99$ | Power in $\lambda>0.5$ | $a \times$ residual below 0.5 | Power in $\lambda>10^{-6}$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 6 | 1 | 3 | 0.00471 | 0.18164 | 4.910 | 0.9982507 |
| 12 | 5 | 5 | 0.55493 | 0.55493 | 5.341 | 0.9999185 |
| 20 | 9 | 9 | 0.77262 | 0.77262 | 4.548 | 0.9999993 |
| 35 | 16 | 17 | 0.84221 | 0.91181 | 3.087 | 0.9999997 |
| 50 | 23 | 25 | 0.88641 | 0.95648 | 2.176 | 0.9999999 |

And scanning $r_0$ from $0.05$ to $3.0$ at fixed $a = 20, \mathrm{NA} = 0.8$: `pow(lam > 0.5)` stays essentially invariant (`0.77264 -> 0.77262 -> 0.77190 -> 0.76968 -> 0.76033`), while the cancellation factor $E_{\mathrm{trunc}}(0)/E(0)$ grows as $r_0^{-2}$ (`610.7` at $r_0=0.05$, `153.5` at $r_0=0.1$, `18.0` at $r_0=0.3$, `7.18` at $r_0=0.5$). Thus the quartic $(k R_0)^{-4}$ cost comes from **delicate interference of high-eigenvalue Slepian modes**, completely avoiding the exponential penalty of sub-diffraction modes far below the knee.

Also note `mpmath` precision convergence for the hardest case (`x_full`, `NA = 1.0`, `pow`, `r0 = 0.002`): `dps = 40`, `60`, and `80` all give `0.0020327593436264505` identically to machine double precision.

---

## 8. Scope Limitations and Weakest Steps

1. **Rigorous proof status of the $\mathrm{NA} = 1$ edge**: Theorem 2 applies Bollmann & Müller (2024) rigorously for **all $\mathrm{NA} < 1$** (where the matrix symbol is $C_b^\infty$ on $\overline{\mathcal{K}}$). At **$\mathrm{NA} = 1$**, $\mathbf{A}_{\mathrm{amp}}$ is only $C^{1/2}$-Hölder at $|\boldsymbol{\xi}| = 1$ (so our verification of $2/\pi^2$ there is numerical, to 1.08% at $a=50\to 70$), and $\mathbf{A}_{\mathrm{pow}}$ is unbounded — where our universal grazing-edge law $\lambda_n^{(m)}(a) \sim (a^2 - m^2)^{1/4}\mu_n^{\mathrm{edge}}$ is derived by uniform WKB/stationary-phase asymptotics rather than a formal functional-analytic error-term theorem (and verified numerically to ~0.5% at $a = 80$).
2. **High-SNR capacity convergence**: High-SNR capacity ($\mathrm{SNR} = 100$) converges slowly toward its asymptotic Widom–Sobolev $\log a$ slope because $\log a \lesssim \log(\mathrm{SNR})$ for $a \le 70$. Similarly, at $\mathrm{NA} = 0.95$ power norm ($b = 3.20$), $\Delta V_b/a$ is still 3.91% below its asymptotic WS coefficient at $a = 32\to 50$ as the boundary layer approaches the $\mathrm{NA}=1$ crossover.
3. **Target geometries**: Main theorems and high-precision Widom–Sobolev verifications cover the 2D focal disk $B_R$ (with exact $4\pi$ VSW solution for the 3D ball $B_R^{(3)}$ and grazing-edge check for the thin cylinder $B_R \times [-h, h]$). Arbitrary non-axisymmetric apertures, near-field/evanescent components, and non-circular zero-field contours (or FWHM / $k_{\mathrm{loc}}$ constraints) are outside our closed-form theorems.
4. **Weakest numerical step**: For the $E_x(r_0,\varphi) = 0$-only multi-mode check (`ex_only_multimode`), we only solved up to $|m| \le 15$ using float64 normal equations $G = F F^T$ at moderate $r_0 = 0.5, 1.0$; the exact $|m|\to\infty$ asymptotic limit of $E_x = 0$ alone (without constraining $E_y, E_z$) is not determined in closed form.

---

## 9. Exact Reproduction Command

From the repository root (single-threaded, <500 MB RAM, ~2.8 min total):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 submission/PC-003611/spectral_analysis.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 submission/PC-003611/capacity_comparison.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 submission/PC-003611/zero_ring_bounds.py
```

Outputs generated:
- `submission/PC-003611/data/spectral_results.json` (50 KB)
- `submission/PC-003611/data/capacity_results.json` (15 KB)
- `submission/PC-003611/data/zero_ring_results.json` (27 KB)
