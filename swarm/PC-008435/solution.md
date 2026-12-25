# Quantized Circular Dichroism of Strong-Field Harmonic Yields in Chern Insulators

**Problem ID:** PC-008435  
**Verdict:** `result` (negative answer to quantization via rigorous no-go theorems + explicit counterexamples, with exact nonperturbative separation theorem and nonlinear breakdown law marking the sharp boundary between quantized and non-quantized observables)  
**Scope:** Bulk two-dimensional gapped crystalline Chern insulators (periodic boundary conditions) driven by a spatially uniform, monochromatic, circularly polarized classical laser field $\mathbf{E}_\pm(t) = E_0\,f_{\mathrm{env}}(t)\,(\cos\omega_0 t,\,\pm\sin\omega_0 t)$ in the independent-particle Bloch/SBE description (both strictly unitary $T_2 = \infty$ and phenomenological interband dephasing $T_2 < \infty$, with optional population relaxation $T_1$).

---

## Executive Summary

**Answer:** **No** — within the bulk independent-particle setting defined above, **no** standard circular-dichroism contrast $\mathrm{CD}_n$, **no** unweighted or frequency-weighted sum over emitted high harmonics ($n \ge 2$), **no** homogeneous-degree-0 yield ratio, **no** perturbative single-frequency integral $\int_0^\infty w(\omega)(S_n^{(+)} - S_n^{(-)})\,d\omega$, and **no** scale-invariant linear functional of emitted power fluxes $S_n^{(\pm,\sigma)}(E_0,\omega_0)$ ($n \ge 2$) — even integrated over *all* drive frequencies $\omega_0 \in (0,\infty)$ and *all* field strengths $E_0 \in (0,\infty)$ — can take a nonzero discrete value determined solely by the occupied-band Chern number $C$ and remaining stable under continuous, gap- and symmetry-preserving deformations of band parameters (prior to any sign-binning post-processing).

We establish this together with the **exact boundary** separating quantized from non-quantized responses through four analytical theorems and converged numerical verification on the Haldane ($C = 0, \pm 1$), Haldane+$t_3$ ($C = -1, +2$), and Qi–Wu–Zhang (QWZ, $C_4$, $C = -1, 0, +1$) models:

1. **Theorem 1 (Exact nonperturbative multi-band current decomposition):** For any $N$-band gapped insulator evolving unitarily from a filled subspace $P_0(\mathbf{k})$ with Chern number $C$, the exact sheet current splits identically at *all* field strengths and waveforms as
   $$\mathbf{J}(t) = \frac{e^2}{h} C\,(\hat{\mathbf{z}}\times\mathbf{E}(t)) + \mathbf{J}_{\mathrm{dyn}}(t), \qquad \mathbf{J}_{\mathrm{dyn}}(t) = -iq \int_{\mathrm{BZ}} \frac{d^2K}{(2\pi)^2}\,\mathrm{Tr}\!\left(\tilde{P}[\nabla_{\mathbf{K}}\tilde{P},\,\partial_t\tilde{P}]\right).$$
   Under a monochromatic circular drive, the topologically quantized piece contributes **exclusively** to the linear fundamental harmonic $n = 1$ (with equal amplitude for both helicities, yielding zero CD by itself), while **all** emitted high harmonics $n \ge 2$ originate strictly from the non-topological comoving dynamical current $\mathbf{J}_{\mathrm{dyn}}(t)$. Verified to relative error $1.04\times 10^{-6}$ at $N_k=144$ (with $|C(t)-C_0| \le 2.72\times 10^{-6}$) in strong-field Haldane dynamics ($E_0 = 0.015$ a.u.).

2. **Theorem 2 (No-go theorems for emitted nonlinear harmonic yields $n \ge 2$):**
   - **(a) Exact $(\lambda, \alpha)$ scaling no-go:** $H_{\lambda,\alpha}(\mathbf{k}) = \lambda H(\alpha\mathbf{k})$ preserves $C$, opens gap $\lambda\Delta > 0$, preserves all point-group symmetries, and transforms emitted power flux as $S_n[\lambda,\alpha; E,\omega] = \lambda^2 \alpha^{-2} S_n[1,1; \alpha E/\lambda, \omega/\lambda]$ (verified numerically to $3.17\times 10^{-14}$). This rules out fixed-$(E,\omega)$ homogeneous-degree-0 contrasts, proves every perturbative $O(E^{2m})$ ($m \ge 2$) single-variable $\omega$-integral scales as $a^{2m-2}$ under isotropic strain $a \to \alpha a$ (unlike $m=1$ weak-drive absorption where $2m-2=0$), and pins down the *unique* scale-invariant linear functional $\mathcal{I}[w] = \sum_{n,\sigma} \int_0^\infty \frac{d\omega}{\omega}\int_0^\infty \frac{dE}{E}\,E^{-2}\,[w_{n,\sigma}^+ S_n^{(+,\sigma)} + w_{n,\sigma}^- S_n^{(-,\sigma)}]$.
   - **(b) Direct-sum / spectator-band no-go:** Forming $H_\mu(\mathbf{k}) = H_C(\mathbf{k}) \oplus \mu H_C(\mathbf{k})$ (constant $C_{\mathrm{tot}} = 2C$) yields $\mathcal{I}[w][H_1] = 4\,\mathcal{I}[w][H_C]$ (coherent doubling) versus $\lim_{\mu\to\infty}\mathcal{I}[w][H_\mu] = 2\,\mathcal{I}[w][H_C]$ (vanishing cross term for all $n \ge 2$), forcing $\mathcal{I}[w][H_C] = 0$ identically; adding decoupled TRS-symmetric trivial bands $H_0$ ($C_0=0$) similarly suppresses any ratio $\mathcal{N}[S]/\mathcal{D}[S]$ continuously toward $0$.
   - **(c) Strictly two-band fixed-rank counterexamples (eigenstate-preserving warping):** Rescaling $\mathbf{d}(\mathbf{k}) \mapsto \lambda(\mathbf{k})\mathbf{d}(\mathbf{k})$ with smooth strictly positive symmetric $\lambda(\mathbf{k}) = 1 + \eta g(\mathbf{k})$ keeps *every* Bloch eigenstate $|u_\pm(\mathbf{k})\rangle$, Berry curvature $\Omega_v(\mathbf{k})$, quantum metric $g_{ij}(\mathbf{k})$, Chern number $C$, point-group symmetry ($C_6$ + $\mathcal{I}$ in Haldane; $C_4$ + $\mathcal{I}$ in QWZ), and exact bulk gap $\Delta$ **identical** (and also preserves exact bandwidth $W$ for $\eta \le 0.25$ in Haldane and $\eta \le 0.20$ in QWZ). Yet inside fixed $C=-1$:
     - Haldane ($M_0=0, \phi_0=\pi/2, T_2=220$ a.u., Conv. II): $\mathrm{CD}_7$ drops $-0.8910 \to -0.4233$ and $\mathrm{CD}_{11}$ flips $-0.1200 \to +0.1457$ already within the exact gap-and-bandwidth-preserving interval $\eta \in [0, 0.25]$ ($\mathrm{CD}_{11}$ reaches $+0.5704$ at $\eta=1.0$ and $-0.9948$ at $\eta=2.0$; sum $n\ge 2$ moves $-0.2551 \to -0.3551$ for $\eta \in [0,4]$). An overdetermined SVD test ($9\times 6$) across $n \in \{5,7,11,13,17,19\}$ yields full rank 6 and irreducible best constant-fit residual `12.34%`. The same non-quantization occurs at $T_2 = \infty$ ($\mathrm{CD}_5$: $-0.9716 \to +0.2765 \to -0.5133$) and in Convention I (sum $n\ge 2$ flips $-0.2268 \to +0.2515$).
     - QWZ ($m=1, C=-1$): $\mathrm{CD}_3$ flips $+0.8971 \to -0.9218$ and sum $n\ge 3$ flips $+0.4670 \to -0.9213$ across $\eta \in [0, 4]$ (already $+0.4670 \to +0.5754$ within exact gap+bw $\eta \in [0, 0.20]$).
     - Even the **scale-invariant $(\omega, E)$-double integral** $\mathcal{I}_3$ on QWZ ($C=-1$) **flips sign** under warping: $\mathcal{I}_3 = +5.30\times 10^{-4} \to -5.46\times 10^{-4}$ and $\mathcal{I}_3/\mathcal{D}_3 = +0.260 \to -0.210$ ($\eta = 0 \to 2$, reproduced across all four grids/domains tested).
   - **(d) Phase-diagram & higher-$C$ counterexamples:** In the Haldane model ($E_0=0.0045, \omega_0=0.014, T_2=220$ a.u.), inside $C=-1$ ($\phi_0=\pi/2, M_0/t_2 \in [0, 5.1]$), $\mathrm{CD}_5$ flips sign ($-0.233 \to +0.252$), sum $n\ge 2$ flips sign ($-0.255 \to +0.192$), and sum $n\ge 3$ flips $+0.159 \to -0.775$. Inside the **trivial** phase $C=0$ ($M_0 = 6t_2$, gap $\ge 0.0414$ a.u.), breaking TRS ($\phi_0: 0 \to \pi/2$) smoothly drives sum $n\ge 2$ from $0.000$ to $+0.928$ ($\phi_0=0.20$), while at $M_0/t_2 = 8.0$ sum $n\ge 2$ hits $-0.986$. With $t_3$ ($C=+2$ vs $C=-1$), $\mathrm{CD}_5$ jumps $+0.183 \to +0.883$ and sum $n\ge 2$ jumps $+0.199 \to +0.640$ *within* $C=+2$.

3. **Theorem 3 (Continuous $SO(2)$ Dirac vanishing for $n \ge 2$):** An isolated massive 2D Dirac cone has continuous $SO(2)$ symmetry forcing $Y_n^{(\pm)} \equiv 0$ for all $n \ge 2$ to all orders in $E$. Thus near a Dirac Chern transition, emitted high harmonics arise strictly from non-universal lattice/warping terms (ruling out even a universal critical jump for $n \ge 2$). In QWZ, $Y_3/Y_1$ scales as $(m/t)^4$ across $m \in \{0.5, 0.25, 0.125\}$ ($Y_3/Y_1 = 2.46\times 10^{-5} \to 1.13\times 10^{-6} \to 1.05\times 10^{-7}$, with $(Y_3/Y_1)/m^4 = (3.94, 2.89, 4.30)\times 10^{-4}$).

4. **Sharp boundary with linear/absorption sum rules & asymptotic regimes:**
   - **Fundamental $n=1$ Rayleigh emission** fails quantization ($Y_1^{(\pm)} \propto |\sigma_\pm|^2$, $Y_1^+ - Y_1^- = -4\,\mathrm{Im}(\sigma_{xx}^*\sigma_{xy})$): under Haldane warping $\eta = 0 \to 4$, the weak-drive TDG absorption integral stays locked at $-0.49948$ to $-0.49955$ ($C/2 = -0.5$), whereas $\int (Y_1^+ - Y_1^-)/\omega\,d\omega$ drops $34\%$ ($-0.7477 \to -0.4941$).
   - **$\mathcal{O}(E^4)$ nonlinear breakdown of the Tran–Dauphin–Goldman (TDG) absorption sum rule:** Including steady-state saturation ($T_1, T_2$),
     $$\frac{1}{E_0^2}\int_0^\infty \frac{P_{\mathrm{abs}}^{(+)}(\omega,E_0)-P_{\mathrm{abs}}^{(-)}(\omega,E_0)}{\omega}\,d\omega = \frac{e^2}{2\hbar}C - \frac{\pi e^4 T_1 T_2}{\hbar^3} E_0^2 \int_{\mathrm{BZ}}\frac{d^2k}{(2\pi)^2}\,\Omega_v(\mathbf{k})\,\mathrm{Tr}\,g(\mathbf{k}) + \mathcal{O}(E_0^4),$$
     confirmed numerically in RWA ($T_1=T_2=1000$ a.u.) and cross-checked in full non-RWA time-domain Bloch dynamics at $\omega=0.30$ a.u. ($0.04\%$ match to linear Kubo at $E_0=10^{-4}$; $36.6\%$ drop by $E_0=6\times 10^{-3}$).
   - **Adiabatic strong-$A_0$ limit** ($\omega_0=0.002, E_0=0.002 \Rightarrow eA_0 a_0/\hbar = 1.89$): recovers $|J_1/E_1| = 0.1574$ / $0.1609$ (exact $|C|/(2\pi)=0.1592$, $\pm 1.1\%$ $O(\omega_0)$ polarization shift) while $Y_{n\ge 2}/Y_1 = 1.13\times 10^{-11}$ (no high harmonics).
   - **High-frequency frozen limit** ($\omega_0 \gg W$, fixed $A_0$): exact Haldane symmetry $H(k_x,-k_y)=H^*(k_x,k_y)$ forces $F(A_x,-A_y)=F(A_x,A_y)$ and $\mathrm{CD}_{n,\mathrm{frozen}} \equiv 0$ for all $(M_0,\phi_0,\eta,n)$ (verified to $\le 2.3\times 10^{-16}$); the residual $\mathcal{O}(W/\omega_0)$ micromotion CD varies continuously with $\eta$ ($+0.0199 \to +0.0489$ at $\omega_0=10, A_0=1.5$).

---

## 1. Prior Literature Context

We checked all cited sources (opening full texts where available, Crossref metadata otherwise) and searched arXiv/journals/GitHub/Zenodo through late 2026:

- **Chacón et al., *Phys. Rev. B* 102, 134115 (2020) [`arXiv:1807.01616`]** (full PDF read): defines $\mathrm{CD}_k = (I_{k,\mathrm{RCP}}^{(+)} - I_{k,\mathrm{LCP}}^{(-)})/(I_{k,\mathrm{RCP}}^{(+)} + I_{k,\mathrm{LCP}}^{(-)})$ [Eq. (46)] for co-rotating harmonics $k=3n+1$ in the Haldane model ($t_1=0.075, t_2=t_1/3, M_0=0.0635, a_0=1\,\text{\AA}, E_0=0.0045, \omega_0=0.014, N_c=14, T_2=220$ a.u.). Reports sharp changes across topological boundaries, not quantization.
- **Sufyan & Neufeld, `arXiv:2604.21121v2` (11 Oct 2026)** (full HTML read): introduces double circular dichroism (DCD) pump–probe HHG in Haldane nanoflakes. Sec. 3 explicitly concludes that the sign of $C$ is accessible while its magnitude is not directly connected.
- **Granados et al., `arXiv:2610.28046v1` (Oct 2026)** (full HTML read): proposes a helicity-resolved equal-time intensity correlation $\Delta g^{(2)}(0)$ for quantum-light-driven HHG; reverses sign with $C$ in Haldane, not a quantized yield.
- **Tornow et al., `arXiv:2604.13729v1` / *Nature Photonics* (13 Oct 2026, `doi:10.1038/s41566-026-02025-8`)** (full HTML read): proves $m\text{H-CD} = \Omega(\mathbf{k}_{\mathrm{res}})/\|\mathbf{d}_{vc}(\mathbf{k}_{\mathrm{res}})\|^2$ [Eq. (1)] for a *single isolated* momentum resonance under two-band assumptions (local Berry curvature weighted by inverse dipole norm squared, not a BZ-integrated Chern number).
- **Tran, Dauphin, Grushin, Zoller & Goldman, *Sci. Adv.* 3, e1701207 (2017) [`arXiv:1704.01990v2`]** (full PDF read): establishes the weak-drive differential integrated *depletion/absorption* rate $\Delta\Gamma_{\mathrm{int}}/A_{\mathrm{syst}} = (\nu/\hbar^2) E^2$ [Eq. (1)] via Fermi's golden rule ($O(E^2)$).
- **Souza & Vanderbilt, *Phys. Rev. B* 77, 054438 (2008) [`arXiv:0709.2389`]** (abstract & Crossref metadata verified): establishes the linear-response dichroic $f$-sum rule for antisymmetric optical conductivity (local Wannier circulation).
- **Neufeld, Tancogne-Dejean, Hübener, De Giovannini & Rubio, *Phys. Rev. X* 13, 031011 (2023)** (Crossref metadata verified; paywalled): questions universal HHG signatures of topology in ab initio Kane–Mele/anomalous-Hall models.
- **Sticlet, Piéchon, Fuchs, Kalugin & Simon, *Phys. Rev. B* 85, 165456 (2012)** (Crossref metadata verified): geometric engineering of higher-Chern-number two-band models (including Haldane+$t_3$).
- **Liang et al., *Phys. Rev. B* 111, 085107 (2025)** (`doi:10.1103/physrevb.111.085107`) and **Riaz et al., *J. Phys.: Condens. Matter* (2026)** (`doi:10.1088/1361-648X/aea1b4`): paywalled; cited only by bibliographic record from `files/problems.json` and Crossref (not quoted from full text).

None of these works establishes either a quantized strong-field emitted-harmonic yield observable or the formal no-go theorems and exact decomposition derived here.

---

## 2. Formal Definitions and Models

We work in atomic units ($\hbar = e = m_e = 1$, electron charge $q = -1$). A spatially uniform circularly polarized drive has the form
$$\mathbf{E}_\pm(t) = E_0\,f_{\mathrm{env}}(t)\,\big(\cos\omega_0 t,\;\pm\sin\omega_0 t\big), \qquad \partial_t\mathbf{A}_\pm(t) = -\mathbf{E}_\pm(t), \qquad \mathbf{k}(t) = \mathbf{k}_0 + \mathbf{A}_\pm(t).$$
With Fourier convention $\mathbf{J}(\omega) = \int \mathbf{J}(t) e^{+i\omega t}\,dt$ and circular polarization basis $\hat{\mathbf{e}}_\pm = (\hat{\mathbf{x}} \pm i\hat{\mathbf{y}})/\sqrt{2}$, the projected positive-frequency circular harmonic amplitudes are
$$J_{\sigma}^{(\nu)}(n\omega_0) = \hat{\mathbf{e}}_\sigma^*\cdot\mathbf{J}^{(\nu)}(n\omega_0) = \frac{J_x^{(\nu)}(n\omega_0) - i\sigma J_y^{(\nu)}(n\omega_0)}{\sqrt{2}}, \qquad \nu, \sigma \in \{+1,-1\}.$$
For a thin 2D sheet in vacuum (impedance $Z_0 = \mu_0 c$), the radiated field is $\mathbf{E}_{\mathrm{rad}} = -(Z_0/2)\mathbf{J}$ and the physical harmonic power flux per unit area in channel $(n, \sigma)$ is $S_n^{(\nu,\sigma)} = (Z_0/4)|J_\sigma^{(\nu)}(n\omega_0)|^2$ (for a pulse of duration $T$, emitted energy per unit area scales as $Y_n^{(\nu,\sigma)} \propto T S_n^{(\nu,\sigma)}$; in Chacón et al., dipole-acceleration spectral yield is $I_n = (n\omega_0)^2 |\mathbf{J}_n|^2$). All normalized CD contrasts are invariant under the common prefactor $Z_0/4$ (we store $|J_\sigma^{(\nu)}(n\omega_0)|^2$ directly).

**Topological convention:** For a two-band Hamiltonian $H(\mathbf{k}) = d_0(\mathbf{k}) I + \mathbf{d}(\mathbf{k})\cdot\boldsymbol{\sigma}$ with lower occupied band $|u_-(\mathbf{k})\rangle$ ($\mathbf{s}_0 = -\hat{\mathbf{d}}$, $\hat{\mathbf{d}} = \mathbf{d}/|\mathbf{d}|$),
$$\Omega_v(\mathbf{k}) = i\big(\langle\partial_{k_x} u_-|\partial_{k_y} u_-\rangle - \langle\partial_{k_y} u_-|\partial_{k_x} u_-\rangle\big) = +\frac{1}{2}\hat{\mathbf{d}}\cdot(\partial_{k_x}\hat{\mathbf{d}}\times\partial_{k_y}\hat{\mathbf{d}}), \qquad C = \frac{1}{2\pi}\int_{\mathrm{BZ}}\Omega_v(\mathbf{k})\,d^2k.$$
In this convention, with $q = -1$, the exact DC Hall conductivity is $\sigma_{xy}(0) = -C/(2\pi)$ (equivalently $-2\pi\sigma_{xy}(0) = C$). The quantum metric is $g_{\mu\nu}(\mathbf{k}) = \mathrm{Re}[\xi_{vc}^\mu\xi_{cv}^\nu]$, giving $\mathrm{Tr}\,g = \frac{1}{4}(|\partial_{k_x}\hat{\mathbf{d}}|^2 + |\partial_{k_y}\hat{\mathbf{d}}|^2) \ge |\Omega_v|$.

**Gauge-invariant Bloch-vector SBE:** Writing $\rho(\mathbf{k}_0,t) = \frac{1}{2}(I + \mathbf{s}(\mathbf{k}_0,t)\cdot\boldsymbol{\sigma})$, the velocity-gauge Liouville–von Neumann equation with instantaneous-eigenbasis interband dephasing $T_2$ (and optional population relaxation $T_1$) is
$$\frac{d\mathbf{s}}{dt} = 2\,\mathbf{d}(\mathbf{k}(t))\times\mathbf{s} - \frac{1}{T_2}\big(\mathbf{s} - (\hat{\mathbf{d}}\cdot\mathbf{s})\hat{\mathbf{d}}\big) - \frac{1}{T_1}\big((\hat{\mathbf{d}}\cdot\mathbf{s})+1\big)\hat{\mathbf{d}}, \qquad \mathbf{J}(t) = -\frac{1}{A_{\mathrm{cell}}}\int_{\mathrm{BZ}}\frac{d^2k_0}{\Omega_{\mathrm{BZ}}}\,(\nabla_{\mathbf{k}}\mathbf{d}(\mathbf{k}(t)))\cdot\mathbf{s}(\mathbf{k}_0,t).$$
This equation makes zero reference to a $U(1)$ phase choice of $|u_\pm(\mathbf{k})\rangle$ and is globally smooth on the BZ torus even for $C \neq 0$, completely avoiding the dipole-phase singularities of a single-patch length-gauge basis. Note $d_0(\mathbf{k})I$ drops out identically because $\mathrm{Tr}\,\rho = 1$ and $\int_{\mathrm{BZ}}\nabla_{\mathbf{k}} d_0\,d^2k = 0$.

**Models studied:**
1. **Haldane (+ optional $t_3$) on honeycomb lattice** (Convention II physical atomic positions $\boldsymbol{\delta}_1 = a_0(0,1)$, $\boldsymbol{\delta}_{2,3} = a_0(\mp\frac{\sqrt{3}}{2}, -\frac{1}{2})$; NNN vectors $\mathbf{b}_1 = a_0(-\sqrt{3},0)$, $\mathbf{b}_{2,3} = a_0(\frac{\sqrt{3}}{2}, \mp\frac{3}{2})$; $A_{\mathrm{cell}} = \frac{3\sqrt{3}}{2}a_0^2$):
   $$d_x - id_y = -t_1\sum_{j=1}^3 e^{i\mathbf{k}\cdot\boldsymbol{\delta}_j} - t_3\sum_{j=1}^3 e^{-2i\mathbf{k}\cdot\boldsymbol{\delta}_j}, \qquad d_z = M_0 - 2t_2\sin\phi_0\sum_{j=1}^3 \sin(\mathbf{k}\cdot\mathbf{b}_j).$$
   Default Chacón et al. parameters: $a_0 = 1\,\text{\AA} = 1.889726\,a_{\mathrm{Bohr}}$, $t_1 = 0.075$ a.u., $t_2 = t_1/3 = 0.025$ a.u., $E_0 = 0.0045$ a.u., $\omega_0 = 0.014$ a.u., Gaussian FWHM $N_c = 14$ cycles ($t_{\mathrm{total}} = 32\,T_{\mathrm{cyc}}$), $T_2 = 220$ a.u. Topological phase boundary for $t_3=0$: $|M_0| = 3\sqrt{3}|t_2\sin\phi_0|$ ($M_0/t_2 = 3\sqrt{3} \approx 5.196$ at $\phi_0 = \pi/2$), giving $C = -\mathrm{sgn}(\sin\phi_0)$ for $|M_0| < 3\sqrt{3}|t_2\sin\phi_0|$ and $C=0$ outside. For $t_3 = 0.7\,t_1, M_0 = 0, \phi_0 = \pi/2$, $C = +2$. We also test Convention I (co-located sublattices).
   - **Exact $C_6$-symmetric eigenstate-preserving warp:** Multiply $\mathbf{d}(\mathbf{k}) \mapsto \lambda(\mathbf{k})\mathbf{d}(\mathbf{k})$ with
     $$\lambda(\mathbf{k}) = 1 + \eta\,g(\mathbf{k}), \qquad g(f) = 9\,(1-f)^3\,(f + \tfrac{1}{2})\,(f + \tfrac{1}{3})^2 \ge 0, \qquad f(\mathbf{k}) = \tfrac{1}{3}\sum_{j=1}^3 \cos(\mathbf{k}\cdot\mathbf{b}_j) \in [-\tfrac{1}{2}, 1].$$
     Because $g$ vanishes at $\Gamma$ ($f=1$), $\mathbf{K},\mathbf{K}'$ ($f=-\frac{1}{2}$), and $\mathbf{M}$ ($f=-\frac{1}{3}$), this strictly positive smooth deformation preserves **every** $|u_\pm(\mathbf{k})\rangle$, $\Omega_v(\mathbf{k})$, $g_{ij}(\mathbf{k})$, $C$, $C_6$, inversion $\mathcal{I}$ (at $M_0=0$), and the exact minimum gap $\Delta = 0.150000$ a.u. for all $\eta \ge 0$; for $\eta \in [0, 0.25]$ it also leaves the exact bandwidth $W = 0.450000$ a.u. unchanged.
2. **Qi–Wu–Zhang (QWZ) model on square lattice** ($C_4$ symmetry, $a=1, t=1$):
   $$\mathbf{d}(\mathbf{k}) = \big(t\sin k_x a,\; t\sin k_y a,\; m - t\cos k_x a - t\cos k_y a\big),$$
   with $C = -1$ for $0 < m < 2t$, $C = +1$ for $-2t < m < 0$, and $C = 0$ for $|m| > 2t$.
   - **Exact $C_4$-symmetric eigenstate-preserving warp:** $\lambda(\mathbf{k}) = 1 + \eta\,\frac{1}{2}(\sin^2 k_x a + \sin^2 k_y a)$, which vanishes at $\Gamma, X, M$ and preserves every $|u_\pm(\mathbf{k})\rangle$, $\Omega_v(\mathbf{k})$, $g_{ij}(\mathbf{k})$, $C = -1$, $C_4$, $\mathcal{I}$, and exact gap $\Delta = 2.000$ for all $\eta \ge 0$ (and exact bandwidth $W = 6.000$ for $\eta \in [0, 0.20]$).

By $C_3$ symmetry in Haldane, harmonic $n = 3m+1$ is purely co-rotating ($\sigma = \nu$), $n = 3m+2$ is purely counter-rotating ($\sigma = -\nu$), and $n = 3m$ vanishes. At $M_0 = 0$, inversion symmetry additionally forbids all even $n$, leaving $n \in \{1, 5, 7, 11, 13, 17, 19, \dots\}$. By $C_4$ + $\mathcal{I}$ symmetry in QWZ, $n = 4m+1$ is co-rotating, $n = 4m+3$ is counter-rotating, and all even $n$ vanish.

---

## 3. Analytical Theorems and Proofs

### Theorem 1: Exact Nonperturbative Multi-Band Current Decomposition

*Let $H(\mathbf{k})$ be any smooth $N$-band gapped tight-binding Hamiltonian on $T^2$ evolving unitarily ($i\hbar\partial_t P = [H(\mathbf{k}_0 - \frac{q}{\hbar}\mathbf{A}(t)), P]$) from a filled occupied band projector $P(\mathbf{k}_0, 0)$ with Chern number $C = \frac{i}{2\pi}\int_{\mathrm{BZ}}\mathrm{Tr}(P_0[\partial_{k_x}P_0, \partial_{k_y}P_0])\,d^2k$, under any smooth spatially uniform field $\mathbf{E}(t) = -\partial_t\mathbf{A}(t)$. Then at all times $t$:*
$$\mathbf{J}(t) = \frac{e^2}{h} C\,\big(\hat{\mathbf{z}}\times\mathbf{E}(t)\big) + \mathbf{J}_{\mathrm{dyn}}(t), \qquad J_{\mathrm{dyn},\mu}(t) = -iq \int_{\mathrm{BZ}}\frac{d^2K}{(2\pi)^2}\,\mathrm{Tr}\!\left(\tilde{P}[\partial_{K_\mu}\tilde{P}, \partial_t\tilde{P}]\right),$$
*where $\tilde{P}(\mathbf{K}, t) \equiv P(\mathbf{K} + \frac{q}{\hbar}\mathbf{A}(t), t)$ is the projector in the comoving crystal-momentum frame.*

**Proof.** Integrating $\nabla_{\mathbf{k}}(PH)$ by parts over the periodic BZ (noting $U(\mathbf{G})$ is $\mathbf{k}$-independent in Convention II, so $\mathrm{Tr}(PH)$ is strictly $\mathbf{G}$-periodic),
$$J_\mu(t) = \frac{q}{\hbar}\int_{\mathrm{BZ}}\frac{d^2k_0}{(2\pi)^2}\,\mathrm{Tr}\!\left(P\,\partial_{k_\mu}H\right) = -\frac{q}{\hbar}\int_{\mathrm{BZ}}\frac{d^2k_0}{(2\pi)^2}\,\mathrm{Tr}\!\left((\partial_{k_\mu}P)\,H\right).$$
Since $P^2 = P$, $\partial_{k_\mu} P = P(\partial_{k_\mu} P)Q + Q(\partial_{k_\mu} P)P$ with $Q = I - P$. From $i\hbar\partial_t P = [H, P] = QHP - PHQ$, we obtain $PHQ = -i\hbar P(\partial_t P)Q$ and $QHP = +i\hbar Q(\partial_t P)P$. Inserting both into the trace yields
$$\mathrm{Tr}\big((\partial_{k_\mu}P)\,H\big) = i\hbar\,\mathrm{Tr}\big(P[\partial_{k_\mu}P,\,\partial_t P]\big) \implies J_\mu(t) = -iq\int_{\mathrm{BZ}}\frac{d^2k_0}{(2\pi)^2}\,\mathrm{Tr}\big(P[\partial_{k_\mu}P,\,\partial_t P]\big).$$
(Symbolically/numerically verified for random Hermitian $N\times N$ matrices with $(N,\mathrm{rank}\,P) \in \{(2,1),(3,1),(3,2),(4,2)\}$ to $\le 1.02\times 10^{-15}$.) Changing variables to $\mathbf{K} = \mathbf{k}_0 - \frac{q}{\hbar}\mathbf{A}(t)$ gives $\partial_{k_\mu} P = \partial_{K_\mu}\tilde{P}$ and $\partial_t P = \partial_t\tilde{P} + \frac{q}{\hbar}E_\nu(t)\partial_{K_\nu}\tilde{P}$. By unitary evolution on the closed torus $T^2$, the Chern number $C(t) = \frac{i}{2\pi}\int_{\mathrm{BZ}}\mathrm{Tr}(\tilde{P}[\partial_{K_x}\tilde{P},\partial_{K_y}\tilde{P}])\,d^2K = C$ is strictly conserved for all $t$, and the convective term evaluates to $J_{\mathrm{top},x} = -\frac{q^2}{h}CE_y$, $J_{\mathrm{top},y} = +\frac{q^2}{h}CE_x$, i.e. $\mathbf{J}_{\mathrm{top}}(t) = \frac{e^2}{h}C(\hat{\mathbf{z}}\times\mathbf{E}(t))$. For two bands ($P = \frac{1}{2}(I + \mathbf{s}\cdot\boldsymbol{\sigma})$), $i\,\mathrm{Tr}(P[\partial_x P, \partial_y P]) = -\frac{1}{2}\mathbf{s}\cdot(\partial_x\mathbf{s}\times\partial_y\mathbf{s}) = \Omega_v$ (verified to $0.0$ in SymPy). $\square$

**Consequence:** Under a monochromatic circular drive $\mathbf{E}_\pm(t)$, $\mathbf{J}_{\mathrm{top}}(t)$ is strictly monochromatic at $n = 1$ with identical magnitude $\frac{e^2}{h}|C|E_0$ for both helicities (zero CD by itself). Every high harmonic $n \ge 2$ comes exclusively from $\mathbf{J}_{\mathrm{dyn}}(t)$ (and at $n=1$, $\mathbf{J}_{\mathrm{dyn},1}$ mixes with $\mathbf{J}_{\mathrm{top},1}$). Note that in the high-frequency limit $\omega_0 \gg W$, $\mathbf{J}_{\mathrm{dyn},1}$ cancels $\mathbf{J}_{\mathrm{top},1}$ (the Bloch state stays frozen while micromotion generates $\partial_t\mathbf{s} = 2\mathbf{d}(\mathbf{k}(t))\times\mathbf{s}$).

---

### Theorem 2: No-Go Theorems for Emitted Nonlinear Harmonic Yields ($n \ge 2$)

Consider any emitted-yield functional $\Phi[\{S_n^{(\pm,\sigma)}(E,\omega)\}_{n\ge 2}]$ built from harmonic yields of a 2D gapped crystalline Chern insulator with symmetry group $G$ and Chern number $C$, without post-processing sign-binning.

- **(a) Exact $(\lambda, \alpha)$ scaling law:** Under the two-parameter deformation $H_{\lambda,\alpha}(\mathbf{k}) = \lambda H(\alpha\mathbf{k})$ ($\lambda, \alpha > 0$) — which preserves $C$, gap $\lambda\Delta > 0$, point-group symmetry $G$, and all Bloch eigenstates — $\mathbf{v}_{\lambda,\alpha}(\mathbf{k}) = \lambda\alpha\mathbf{v}(\alpha\mathbf{k})$, $d^2k \to \alpha^{-2}d^2k$, and rescaling $\tau = \lambda t$ gives the exact identity
  $$\mathbf{J}[\lambda,\alpha; E, \omega](t) = \lambda\alpha^{-1}\,\mathbf{J}[1,1; \alpha E/\lambda, \omega/\lambda](\lambda t), \qquad S_n^{(\pm,\sigma)}[\lambda,\alpha; E, \omega] = \lambda^2\alpha^{-2}\,S_n^{(\pm,\sigma)}[1,1; \alpha E/\lambda, \omega/\lambda]$$
  (and with finite $T_2 \mapsto T_2/\lambda$; for fixed-cycle pulse energy $Y_n \propto \omega^{-1} S_n$, $Y_n[\lambda,\alpha; E,\omega] = \lambda\alpha^{-2} Y_n[1,1; \alpha E/\lambda, \omega/\lambda]$; for $(n\omega)^2|\mathbf{J}_n|^2$, prefactor $\lambda^4\alpha^{-2}$).
  1. *Fixed $(E,\omega)$ ratios:* Any homogeneous-degree-0 contrast $R(\{S_n^{(\pm,\sigma)}(E,\omega)\})$ obeys $R[\lambda,\alpha; E,\omega] = R[1,1; \alpha E/\lambda, \omega/\lambda]$. Since $(\lambda,\alpha) \mapsto (\alpha E/\lambda, \omega/\lambda)$ acts transitively on $\mathbb{R}_+^2$, $R$ can depend only on $C$ if and only if $R$ is identically independent of both $E$ and $\omega$.
  2. *Perturbative single-variable frequency integrals:* At any fixed nonlinear order $J_n \propto E^m$ ($S_n \propto E^{2m}$), SymPy confirms
     $$\int_0^\infty \omega^p S_n^{(\pm,\sigma)}[\lambda,\alpha; E, \omega]\,d\omega = \lambda^{p+3-2m}\,\alpha^{2m-2}\int_0^\infty (\omega')^p S_n^{(\pm,\sigma)}[1,1; E, \omega']\,d\omega'.$$
     For weak-drive absorption ($m=1$, $P_{\mathrm{abs}} = \mathbf{E}\cdot\mathbf{J} \propto E^2$), the strain exponent is $2m-2=0$ (and $p=-1$ removes $\lambda$, giving the TDG sum rule). For **every** nonlinear harmonic $n \ge 2$ ($m \ge n \ge 2$), the lattice-constant exponent is $2m - 2 \ge 2 > 0$: no unnormalized perturbative frequency-integrated sum rule is invariant under isotropic strain $a \to \alpha a$.
  3. *Uniqueness of the scale-invariant linear functional:* Transitivity of $(\lambda,\alpha)$ on $\mathbb{R}_+^2$ forces any $(\lambda,\alpha)$-invariant linear functional of emitted power flux $S_n^{(\pm,\sigma)}(E,\omega)$ to have the exact form
     $$\mathcal{I}[w] = \sum_{n\ge 2,\sigma}\int_0^\infty\frac{d\omega}{\omega}\int_0^\infty\frac{dE}{E}\,\frac{w_{n,\sigma}^+ S_n^{(+,\sigma)}(E,\omega) + w_{n,\sigma}^- S_n^{(-,\sigma)}(E,\omega)}{E^2}$$
     with constant weights $w_{n,\sigma}^\pm$ (for odd functions of $C$, mirror $M_x$ forces $w_{n,\sigma}^- = -w_{n,-\sigma}^+$). Note the integrand $S_n / E^2$ is scale-invariant (dimensionless $\alpha_{\mathrm{fs}}^2$ up to $Z_0/4$) and converges at $E \to 0$ as $E^{2n-2}$, at $E \to \infty$ as $E^{-2}$, at $\omega \to \infty$ as $\omega^{-2}$ (bounded frozen current), and at $\omega \to 0$ at fixed $A_0=E/\omega$ as $\omega^{2n}$ (insulator polarization current $\mathbf{J}^{(n)} = \partial_t\mathbf{P}^{(n)} \propto \omega^{n+1} A_0^n$).

- **(b) Direct-sum / spectator-band no-go (multi-band insulators):** Consider the decoupled direct sum $H_\mu(\mathbf{k}) = H_C(\mathbf{k}) \oplus \mu H_C(\mathbf{k})$ ($\mu > 0$, gap $\min(1,\mu)\Delta > 0$, exact symmetry $G$, constant total Chern number $C_{\mathrm{tot}} = 2C$; with $T_2$ scaled as $T_2/\mu$ in the second copy to keep the copy strictly scale-covariant). Because $\mathbf{J}_{\mathrm{tot}} = \mathbf{J}_C + \mathbf{J}_{\mu C}$:
  - At $\mu = 1$: $\mathbf{J}_{\mathrm{tot}} = 2\mathbf{J}_C \implies S_{\mathrm{tot},n} = 4 S_{C,n} \implies \mathcal{I}[w][H_1] = 4\,\mathcal{I}[w][H_C]$.
  - As $\mu \to \infty$: Changing to $(\omega, A_0 = E/\omega)$, the cross term is $K_n(\omega, A_0;\mu) = \frac{2\mu}{A_0^2\omega^2}\mathrm{Re}[\mathbf{J}_{C,n}^*(A_0\omega,\omega)\cdot\mathbf{J}_{C,n}(A_0\omega/\mu,\omega/\mu)]$. In the crossover window $1 \ll \omega \ll \mu$ at fixed $A_0$, $|\mathbf{J}_{C,n}| = \mathcal{O}(1)$ and $|\mathbf{J}_{C,n}(A_0\omega/\mu,\omega/\mu)| = \mathcal{O}(A_0^n(\omega/\mu)^{n+1})$ (or $(\omega/\mu)^n$ if non-polarization), so $\int_1^\mu \frac{d\omega}{\omega} K_n = \mathcal{O}(\mu^{-1})$ (at worst $\mathcal{O}(\mu^{-1}\ln\mu)$ at $n=2$). At $\omega \sim \mu$ (fixed $A_0$), $K_n = \mathcal{O}(\mu^{-1})$; at $E \sim \mu, \omega \sim 1$, $|\mathbf{J}_{C,n}|$ is bounded and $E^{-2} \sim \mu^{-2}$. Hence the cross term vanishes as $\mu \to \infty$, giving $\lim_{\mu\to\infty}\mathcal{I}[w][H_\mu] = 2\,\mathcal{I}[w][H_C]$.
  - Since $C_{\mathrm{tot}} = 2C$ is constant for all $\mu > 0$, $4\,\mathcal{I}[w][H_C] = 2\,\mathcal{I}[w][H_C] \implies \mathcal{I}[w][H_C] = 0$ identically! (Any nonzero $\mathcal{I}[w]$ fails topological invariance.) *Stronger 1-line $L^2$ argument:* Setting $x = \ln\omega$, $y = \ln E$, and $f(x,y) = e^{-y}\mathbf{J}_{C,n}(e^y, e^x)$, exact scaling gives $e^{-y}\mathbf{J}_{\mu C, n}(e^y, e^x) = f(x - \ln\mu, y - \ln\mu)$; hence whenever $\mathcal{I}[w]$ converges absolutely (i.e., $f \in L^2(\mathbb{R}^2, dx\,dy)$, as verified in every asymptotic regime above with $T_2$ scaled as $T_2/\mu$), the cross term $\langle f, T_{(\ln\mu,\ln\mu)} f\rangle_{L^2(\mathbb{R}^2)} \to 0$ as $\mu \to \infty$ by strong continuity/decay of translations in $L^2(\mathbb{R}^2)$, with zero region-splitting gaps!
  - For a **ratio** $\mathcal{R} = \mathcal{N}[S]/\mathcal{D}[S]$ ($\mathcal{D} > 0$) of scale-invariant linear functionals (which cancels $4/4 = 2/2$), adding $N$ decoupled copies of a TRS-symmetric trivial insulator $H_0$ ($C_0 = 0$) at large scale $\mu \to \infty$ gives $\mathcal{N} \to \mathcal{N}[H_C]$ while $\mathcal{D} \to \mathcal{D}[H_C] + N\,\mathcal{D}[H_0] \to \infty$, suppressing $\mathcal{R} \to 0$ at fixed $C_{\mathrm{tot}} = C$. (And even within a *fixed two-band rank*, eigenstate-preserving warping refutes $\mathcal{I}_n$ and $\mathcal{I}_n/\mathcal{D}_n$ numerically; see Sec. 5.5.) $\square$

---

### Theorem 3: Continuous $SO(2)$ Dirac Vanishing of $n \ge 2$ Harmonics

*For an isolated isotropic 2D massive Dirac cone $H_D(\mathbf{q}) = v_F(q_x\sigma_x + q_y\sigma_y) + m\sigma_z$ driven by a monochromatic circular field $\mathbf{E}_\pm(t) = E_0(\cos\omega_0 t, \pm\sin\omega_0 t)$, all emitted high harmonics $n \ge 2$ vanish identically to all orders in $E_0$.*

**Proof.** For every $\theta \in \mathbb{R}$, $U(\theta) H_D(R_z(-\theta)\mathbf{q}) U^\dagger(\theta) = H_D(\mathbf{q})$ with $U(\theta) = e^{-i\theta\sigma_z/2}$. Shifting time $t \to t + \theta/\omega_0$ rotates $\mathbf{E}_\pm(t+\theta/\omega_0) = R_z(\pm\theta)\mathbf{E}_\pm(t)$ and hence $\mathbf{J}_\pm(t+\theta/\omega_0) = R_z(\pm\theta)\mathbf{J}_\pm(t)$ for all $\theta \in \mathbb{R}$. Matching Fourier modes $e^{-in\omega_0(t+\theta/\omega_0)} = e^{\pm i\theta} e^{-in\omega_0 t}$ enforces $n = \mp 1$ (so only $n=1$ survives at positive frequency). $\square$

**Consequence:** Near a Dirac topological phase transition ($m \to 0$), in the Dirac scaling window ($\omega_0 \sim |m|, E_0 \sim m^2$), every $n \ge 2$ harmonic originates exclusively from discrete-lattice symmetry-breaking terms: in QWZ ($C_4$ cubic term $-\frac{1}{6}ta^3(q_x^3\sigma_x + q_y^3\sigma_y) \sim m^3$ vs $m$), $J_3/J_1 \propto (m/t)^2 \implies Y_3/Y_1 \propto (m/t)^4$ (confirmed in Sec. 5.6); in Haldane (trigonal warping $\sim m^2$), $Y_n/Y_1 \to 0$ as $m \to 0$. Thus not even a universal critical *jump* exists for $n \ge 2$ emitted yields (unlike $\Delta\sigma_{xy} = \pm e^2/h$ and the TDG absorption jump).

---

### Theorem 4: Exact Nonlinear Breakdown of the TDG Absorption Sum Rule & Haldane Frozen-Limit Symmetry

1. **Exact $\mathcal{O}(E_0^4)$ saturation correction to TDG:** In the steady-state RWA optical Bloch equations with dephasing $\gamma_\perp = 1/T_2$ and population relaxation $\gamma_\parallel = 1/T_1$, the interband Rabi frequency satisfies $|\Omega_R^{(\pm)}(\mathbf{k})|^2 = E_0^2(\mathrm{Tr}\,g(\mathbf{k}) \pm \Omega_v(\mathbf{k}))$ (length-gauge on-shell form $\omega_{cv} = \omega$). Integrating $\Gamma_\pm(\mathbf{k},\delta) = \frac{1}{2}\frac{\gamma_\perp |\Omega_R^{(\pm)}|^2}{\delta^2 + \gamma_\perp^2 + (\gamma_\perp/\gamma_\parallel)|\Omega_R^{(\pm)}|^2}$ over detuning $\delta$ gives $\frac{\pi}{2}|\Omega_R^{(\pm)}|^2 / \sqrt{1 + |\Omega_R^{(\pm)}|^2/(\gamma_\perp\gamma_\parallel)}$. Expanding in $E_0^2$ (SymPy verified):
   $$\frac{1}{E_0^2}\int_0^\infty \frac{P_{\mathrm{abs}}^{(+)}(\omega,E_0) - P_{\mathrm{abs}}^{(-)}(\omega,E_0)}{\omega}\,d\omega = \frac{e^2}{2\hbar} C - \frac{\pi e^4 T_1 T_2}{\hbar^3} E_0^2 \int_{\mathrm{BZ}}\frac{d^2k}{(2\pi)^2}\,\Omega_v(\mathbf{k})\,\mathrm{Tr}\,g(\mathbf{k}) + \mathcal{O}(E_0^4).$$
   Thus even the *absorption* sum rule loses quantization at the very first nonlinear order $\mathcal{O}(E_0^4)$, picking up $T_1 T_2$ and the non-topological quantum metric $\mathrm{Tr}\,g(\mathbf{k})$.

2. **Exact $n=1$ Rayleigh non-quantization:** For a $C_3$/$C_4$-symmetric sheet with $\sigma_\pm = \sigma_{xx} \pm i\sigma_{xy}$, absorption is linear in $\sigma_{xy}$ ($\mathrm{Re}\,\sigma_+ - \mathrm{Re}\,\sigma_- = -2\,\mathrm{Im}\,\sigma_{xy}$), while coherent Rayleigh emission is quadratic ($|\sigma_+|^2 - |\sigma_-|^2 = -4\,\mathrm{Im}(\sigma_{xx}^*\sigma_{xy})$, SymPy verified) and fails quantization even at $E_0 \to 0$.

3. **Exact vanishing of Haldane frozen-limit CD ($\omega_0 \to \infty$, fixed $A_0$):** At leading order $\omega_0 \to \infty$ with fixed $A_0 = E_0/\omega_0$, the Bloch vector remains frozen at $\mathbf{s}_0(\mathbf{k}) = -\hat{\mathbf{d}}(\mathbf{k})$ and $\mathbf{J}_{\mathrm{frozen}}(t) = -\nabla_{\mathbf{A}} F(\mathbf{A}(t))$, where $F(\mathbf{A}) = \frac{1}{A_{\mathrm{cell}}}\int_{\mathrm{BZ}}\frac{d^2k}{\Omega_{\mathrm{BZ}}}\,\mathbf{d}(\mathbf{k}+\mathbf{A})\cdot\hat{\mathbf{d}}(\mathbf{k})$. Because Haldane (for **all** $M_0, \phi_0, t_3, \eta$) obeys $H(k_x, -k_y) = H^*(k_x, k_y)$ — verified numerically to $5.6\times 10^{-17}$ — we have $F(A_x, -A_y) = F(A_x, A_y)$. Since $(A_x,-A_y)$ maps $\mathbf{A}_+(t) = A_0(-\sin\omega t, \cos\omega t) \mapsto \mathbf{A}_-(t)$, it follows that $\mathbf{J}_{\mathrm{frozen}}^{(-)}(t) = M_y\mathbf{J}_{\mathrm{frozen}}^{(+)}(t)$ pointwise, forcing $\mathrm{CD}_{n,\mathrm{frozen}} \equiv 0$ for all $n \ge 1$. Any nonzero high-frequency CD therefore comes strictly from non-quantized $\mathcal{O}(W/\omega_0)$ micromotion.

---

## 4. Solver Verification, Gauge Invariance, and Benchmarks

All simulations ran single-threaded (`OMP_NUM_THREADS=1`, etc., `< 4 GB` RAM) using Numba-accelerated code in `physics_core.py`:

| Check | Result | Reference / Error |
|---|---|---|
| Chern number sign unification ($C_{\mathrm{FHS}}$, $C_{\mathrm{geom}}$, $-2\pi\sigma_{xy}(0)$, $C_{\mathrm{KK}}$) | $0, -1, +1, -1, -1, +2$ across 6 Haldane/$t_3$/warp points | $|C_{\mathrm{FHS}}-C_{\mathrm{geom}}|\le 2\times 10^{-14}$; $|-2\pi\sigma_{xy}(0)-C|\le 2\times 10^{-14}$; $|C_{\mathrm{KK}}-C|\le 2.3\times 10^{-3}$ ($\gamma=0.004$) |
| Fast trig-precomputed vs general Bloch RK4 ($T_2=\infty / 220$) | Identical current waveform | rel. err $2.46\times 10^{-14}$ / $1.49\times 10^{-14}$ (equilibrium $E_0=0$: $\le 3.1\times 10^{-18}$) |
| Independent two-patch Houston-basis SBE (explicit $\boldsymbol{\xi}_{mn}$, $N_k=6, \Delta t=2.0$) | Matches Bloch RK4 ($T_2=\infty / 220$) | rel. err $6.60\times 10^{-5}$ / $4.44\times 10^{-5}$ |
| Smooth $U(1)$ gauge twist (`phase_amp=1.7` on $|u_\pm\rangle$ in Houston SBE) | Gauge invariant ($T_2=\infty / 220$) | rel. err $2.68\times 10^{-4}$ / $2.96\times 10^{-5}$ (discrete patch-crossing $O(\Delta t)$) |
| Exact $(\lambda,\alpha)$ scaling law ($\lambda=1.5, \alpha=1.3$) | Rescaled $\mathbf{J}_2(t/\lambda) = (\lambda/\alpha)\mathbf{J}_1(t)$ | rel. err $3.17\times 10^{-14}$ |
| QWZ Strang-splitting vs RK4 (`m=1, E0=0.35, w0=0.25, T2=20, npc=240`) | Identical waveform | rel. err $9.04\times 10^{-4}$ (2nd-order splitting) |

### Exact Nonperturbative Decomposition Check (`exp1_verify_and_sumrules.py`, `exp3_convergence.py`)

Using coupled unitary Bloch + exact variational $\partial_{k_\mu}\mathbf{s}$ ODEs (zero finite-difference error!) at strong field $E_0 = 0.015$ a.u., $\omega_0 = 0.014$ a.u., $M_0 = 0, \phi_0 = \pi/2$ ($C = -1$, 6-cycle $\sin^2$ pulse, $\Delta t = 0.25$ a.u.):

| $N_k$ | $C(0)$ | $\max_t |C(t)-C(0)|$ | $\max_t ||\mathbf{s}|-1|$ | rel. err $|\mathbf{J}_{\mathrm{ex}}-(\mathbf{J}_{\mathrm{top}}+\mathbf{J}_{\mathrm{dyn}})|$ |
|---:|---:|---:|---:|---:|
| 24 | $-1.0000000445$ | $1.273$ | $3.82\times 10^{-5}$ | $7.38\times 10^{-1}$ |
| 48 | $-1.0000000000$ | $4.732\times 10^{-1}$ | $4.14\times 10^{-5}$ | $7.96\times 10^{-3}$ |
| 96 | $-1.0000000000$ | $5.507\times 10^{-5}$ | $4.14\times 10^{-5}$ | $1.43\times 10^{-6}$ |
| 144 | $-1.0000000000$ | $2.720\times 10^{-6}$ | $4.15\times 10^{-5}$ | $1.04\times 10^{-6}$ |

Harmonic separation at $N_k=48$ (`exp1_results.json`): $n=1$ has $|\mathbf{J}_{\mathrm{ex}}|=1.197\times 10^{-3}$, $|\mathbf{J}_{\mathrm{top}}|=1.347\times 10^{-3}$, $|\mathbf{J}_{\mathrm{dyn}}|=1.512\times 10^{-4}$; all high harmonics $n = 3,5,7,9,11,13$ have $|\mathbf{J}_{\mathrm{top}}| \le 6.0\times 10^{-12}$ (Blackman window floor) while $|\mathbf{J}_{\mathrm{dyn}}|$ matches $|\mathbf{J}_{\mathrm{ex}}|$ (e.g., $n=5$: $1.507\times 10^{-5}$ vs $1.500\times 10^{-5}$; $n=13$: $1.544\times 10^{-5}$ vs $1.545\times 10^{-5}$).

### Weak-Drive Absorption vs $n=1$ Rayleigh, $\mathcal{O}(E^4)$ Saturation, and Asymptotic Limits

- **TDG vs Rayleigh under Haldane warp** ($M_0=0, \phi_0=\pi/2, C=-1, \gamma=0.004, \omega\in[0.005, 3.0]$):

| $\eta$ | TDG $-2\int \mathrm{Im}\,\sigma_{xy}/\omega\,d\omega$ (exact $-0.5$) | Rayleigh $\int (Y_1^+ - Y_1^-)/\omega\,d\omega$ | Integrated $\mathrm{CD}_1$ | $\mathrm{CD}_1(\omega=0.30)$ |
|---:|---:|---:|---:|---:|
| 0.0 | $-0.499482$ | $-0.747677$ | $-0.923146$ | $-0.911064$ |
| 0.5 | $-0.499500$ | $-0.652154$ | $-0.912441$ | $-0.911864$ |
| 1.0 | $-0.499511$ | $-0.607795$ | $-0.905174$ | $-0.906746$ |
| 2.0 | $-0.499527$ | $-0.555376$ | $-0.894048$ | $-0.902816$ |
| 4.0 | $-0.499547$ | $-0.494060$ | $-0.877324$ | $-0.907289$ |

- **$\mathcal{O}(E_0^4)$ saturation breakdown of TDG** ($T_1=T_2=1000$ a.u., $\omega\in[0.10, 0.55]$, $\int\Omega_v\mathrm{Tr}\,g/(2\pi)^2 = -0.549317$): At $E_0 = 10^{-6}$, $\mathrm{DIR}/E_0^2 = -0.497873$ (offset $+2.127\times 10^{-3}$ from finite $\gamma=10^{-3}$ and domain edge). Subtracting that baseline, the nonlinear shift at $E_0 = 3\times 10^{-5}$ is $+1.542\times 10^{-3}$ vs analytic $-\pi E_0^2 T_1 T_2 \int \Omega_v\mathrm{Tr}\,g/(2\pi)^2 = +1.553\times 10^{-3}$ ($0.7\%$ match); at $E_0 = 10^{-4}$ it is $+1.616\times 10^{-2}$ vs $+1.726\times 10^{-2}$, and by $E_0 = 2\times 10^{-3}$ saturation collapses $\mathrm{DIR}/E_0^2$ to $-0.0975$ (80% loss of quantization). Full non-RWA time-domain Bloch cross-check at $\omega=0.30, T_1=T_2=200$ a.u. confirms $d\Gamma/E_0^2 = -0.456941$ vs linear Kubo $-0.457124$ ($0.04\%$ match) at $E_0=10^{-4}$, dropping $36.6\%$ to $-0.289882$ at $E_0=6\times 10^{-3}$.
- **Adiabatic strong-$A_0$ limit** ($\omega_0=0.002, E_0=0.002 \Rightarrow A_0 a_0 = 1.89$): $|J_1/E_1| = 0.157443$ ($\nu=+1$) and $0.160899$ ($\nu=-1$), straddling $|C|/(2\pi) = 0.159155$ by $\pm 1.1\%$ (from the $O(\omega_0)$ longitudinal polarization term), while $Y_{n\ge 2}/Y_1 = 1.128\times 10^{-11}$.
- **High-frequency frozen limit** ($\omega_0=10.0 \gg W=0.45, A_0=1.5$): $Y_5^+$ matches the Jacobi–Anger frozen integral ($2.092\times 10^{-6}$ vs $2.000\times 10^{-6}$ at $M_0=0, \eta=0$; $2.911\times 10^{-6}$ vs $2.718\times 10^{-6}$ at $\eta=1$; $1.679\times 10^{-6}$ vs $1.268\times 10^{-6}$ at $M_0=2.54t_2, \eta=0$). As proved in Theorem 4.3, $\mathrm{CD}_{5,\mathrm{JA}} = 0$ to $\le 2.3\times 10^{-16}$ in all four cases (and likewise $n=2,4,7$ to $\le 5.1\times 10^{-14}$), while the dynamical micromotion $\mathrm{CD}_5$ varies continuously with $\eta$ ($+0.0199 \to +0.0489$ at $M_0=0$; $+0.0184 \to +0.0450$ at $M_0=2.54t_2$).

---

## 5. Strong-Field Counterexamples

![Haldane phase-diagram and higher-Chern counterexamples](figures/fig1_haldane_counterexamples.png)

### 5.1 Haldane Vertical Cut ($M_0/t_2 \in [0, 8.0]$, $\phi_0 = \pi/2$, $N_k=64, \Delta t=0.5, T_2=220$ a.u.)

| $M_0/t_2$ | $C$ | Gap (a.u.) | $\mathrm{CD}_1$ | $\mathrm{CD}_5$ (ctr) | $\mathrm{CD}_7$ (co) | sum $n\ge 2$ | sum $n\ge 3$ | sum $n\ge 5$ | $n^2$-wt $n\ge 2$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.00 | $-1$ | 0.1500 | $+0.169$ | $-0.233$ | $-0.891$ | $-0.255$ | $-0.255$ | $-0.255$ | $-0.385$ |
| 2.54 | $-1$ | 0.1252 | $+0.522$ | $-0.188$ | $-0.915$ | $-0.243$ | $+0.159$ | $-0.305$ | $-0.245$ |
| 4.90 | $-1$ | 0.0169 | $+0.029$ | $+0.199$ | $-0.914$ | $+0.177$ | $-0.775$ | $+0.146$ | $+0.161$ |
| 5.10 | $-1$ | 0.0097 | $+0.040$ | $+0.252$ | $-0.781$ | $+0.192$ | $-0.564$ | $+0.207$ | $+0.184$ |
| 5.30 | $0$ | 0.0102 | $+0.045$ | $+0.226$ | $-0.087$ | $+0.171$ | $-0.287$ | $+0.197$ | $+0.167$ |
| 6.50 | $0$ | 0.0660 | $+0.603$ | $+0.916$ | $-0.035$ | $+0.744$ | $+0.962$ | $+0.538$ | $+0.791$ |
| 8.00 | $0$ | 0.1407 | $+0.363$ | $+0.292$ | $+0.580$ | $-0.986$ | $+0.337$ | $+0.288$ | $-0.967$ |

Inside $C = -1$, **even the sign** reverses for $\mathrm{CD}_5$ ($-0.233 \to +0.252$), sum $n\ge 2$ ($-0.255 \to +0.192$), sum $n\ge 3$ ($-0.255 \to +0.159 \to -0.775$), sum $n\ge 5$ ($-0.255 \to +0.207$), and $n^2$-weighted sum ($-0.385 \to +0.184$). Inside the **trivial** phase $C = 0$, sum $n\ge 2$ swings from $+0.744$ to $-0.986$ (and sum $n\ge 3$ reaches $+0.962$). Note $M_0 = 0$ even harmonics are symmetry-forbidden ($Y_2^+ = 1.4\times 10^{-23}$ vs $Y_5^+ = 1.5\times 10^{-14}$), while for $M_0 \neq 0$, $n=2$ dominates sum $n\ge 2$ ($Y_2^+ = 2.4\times 10^{-9}$ at $M_0/t_2=5.1$).

### 5.2 Haldane Horizontal Cut & Trivial-Phase TRS-Breaking Sweep

Along $M_0 = 2.54\,t_2$, exact $C\to -C$ antisymmetry holds to $\sim 10^{-3}$ ($\phi_0 = \pm 1.571$: sum $n\ge 2 = \mp 0.243$), while inside $C=+1$ sum $n\ge 2$ varies from $+0.243$ ($\phi_0=-1.571$) to $+0.464$ ($\phi_0=-0.750$), and inside $C=0$ it sweeps $-0.524 \to 0.000 \to +0.524$. Along the **gapped trivial line** $M_0 = 6\,t_2$ ($C = 0$ everywhere, $\Delta \ge 0.0414$ a.u. $\approx 1.13$ eV), varying $\phi_0 = 0 \to 0.1 \to 0.2 \to 0.5 \to 1.0 \to \pi/2$ drives sum $n\ge 2$ continuously through $0.000 \to +0.651 \to +0.928 \to +0.897 \to +0.811 \to +0.814$ (and sum $n\ge 5$: $0.000 \to +0.560 \to +0.434$).

### 5.3 Exact Eigenstate-Preserving Warp (Haldane & QWZ) and SVD Linear-Combination Test

![Eigenstate-preserving warp and sum-rule breakdown](figures/fig2_warp_and_sumrule.png)

In Haldane ($M_0 = 0, \phi_0 = \pi/2, C = -1$ fixed; identical $|u_\pm\rangle, \Omega_v, g_{ij}, C_6, \mathcal{I}$, and $\Delta = 0.15000$ a.u. for all $\eta$; identical $W = 0.45000$ a.u. for $\eta \in [0, 0.25]$):

| $\eta$ | $W$ (a.u.) | $\mathrm{CD}_1$ | $\mathrm{CD}_5$ | $\mathrm{CD}_7$ | $\mathrm{CD}_{11}$ | $\mathrm{CD}_{13}$ | sum $n\ge 2$ | $n^2$-wt | $\mathrm{CD}_5$ ($T_2=\infty$) | sum ($T_2=\infty$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.00 | 0.4500 | $+0.1694$ | $-0.2326$ | $-0.8910$ | $-0.1200$ | $-0.9961$ | $-0.2551$ | $-0.3849$ | $-0.9716$ | $-0.8571$ |
| 0.10 | 0.4500 | — | $-0.2689$ | $-0.4895$ | $-0.0787$ | $-0.9975$ | $-0.2801$ | $-0.3562$ | — | — |
| 0.25 | 0.4500 | $+0.2687$ | $-0.2914$ | $-0.4233$ | $+0.1457$ | $-0.9985$ | $-0.2956$ | $-0.3244$ | — | — |
| 0.50 | 0.5185 | — | $-0.3100$ | $-0.4609$ | $+0.3590$ | $-0.9994$ | $-0.3115$ | $-0.3179$ | $-0.4483$ | $-0.9802$ |
| 1.00 | 0.6824 | — | $-0.3284$ | $-0.4839$ | $+0.5704$ | $-0.9994$ | $-0.3293$ | $-0.3304$ | $+0.2765$ | $-0.7341$ |
| 2.00 | 1.0188 | $+0.8288$ | $-0.3444$ | $-0.4656$ | $-0.9948$ | $-0.9222$ | $-0.3451$ | $-0.3458$ | $-0.0325$ | $-0.7540$ |
| 4.00 | 1.6927 | $+0.9982$ | $-0.3544$ | $-0.4504$ | $-0.0793$ | $-0.9427$ | $-0.3551$ | $-0.3558$ | $-0.5133$ | $-0.6207$ |

(Em-dash = not printed in summary; full values in `data/exp2_results.json`.) **Overdetermined SVD test ($9\times 6$, $T_2=220$ a.u.):** Across the 9 $\eta$ values and 6 allowed harmonics $n\in\{5,7,11,13,17,19\}$, the column-normalized matrix $\Delta Y_{p,n} = Y_n^{(+)} - Y_n^{(-)}$ has full rank 6 with singular values `[1.6917, 1.4152, 1.0273, 0.2726, 0.0741, 0.0171]` and best constant-fit residual $\|\mathbf{M}\mathbf{w}-\mathbf{1}\|/\|\mathbf{1}\| = 0.1234$ (`12.34%`), ruling out *any* constant linear combination $\sum_n w_n(Y_n^+ - Y_n^-) = c(C)$. (The $T_2=\infty$ table has only 5 rows for 6 harmonics, so its $5\times 6$ constant fit is underdetermined and is not used as an SVD certificate; its individual contrasts and sums directly refute quantization.) In **Convention I** ($T_2=220$ a.u.), warping $\eta = 0 \to 2$ flips sum $n\ge 2$ from $-0.2268$ to $+0.2515$.

In **QWZ** ($m=1, t=1, C=-1, E_0=0.35, \omega_0=0.25, T_2=20$, Strang splitting, $N_k=64$, `npc=480`, `Nc_ramp=6, Nc_meas=4`, rect window), $\mathrm{CD}_3$ shifts $+0.8971 \to +0.9510$ and sum $n\ge 3$ shifts $+0.4670 \to +0.5754$ already at exact gap+bandwidth-preserving $\eta = 0.20$ ($\Delta=2.000, W=6.000$); over $\eta = 0 \to 2.0$, $\mathrm{CD}_3$ flips $+0.8971 \to -0.9218$ and sum $n\ge 3$ flips $+0.4670 \to -0.9213$. *(Transparency note: because $T_1 = \infty$ in QWZ CW runs, excited population continues accumulating, so the QWZ CW numbers represent a fixed-ramp finite-duration protocol: e.g. `Nc_ramp=10, Nc_meas=6` raises $Y_3^+$ from $1.90\times 10^{-7}$ to $5.38\times 10^{-7}$ and $\mathrm{CD}_3$ from $+0.8971$ to $+0.9817$, which further confirms non-quantization with respect to pulse duration. Also, Blackman windowing over 4 CW cycles leaks $n=1$ into $n=3$, shifting $\mathrm{CD}_3$ from $+0.9055$ (`rect`) to $+0.6811$ (`blackman`); `exp2b` uses `rect` over exact integer cycles to eliminate leakage.)*

### 5.4 Higher Chern Number ($C = +2$, Haldane+$t_3$) & Fixed-$(E,\omega)$ Scaling Check

At $M_0 = 0, \phi_0 = \pi/2$ ($N_k=48, \Delta t=0.5, T_2=220$ a.u.):
- $t_3/t_1 = 0.00$ ($C=-1, \Delta=0.150$): $\mathrm{CD}_5=-0.2325, \mathrm{CD}_7=-0.8908, \mathrm{CD}_{11}=-0.1288$, sum $n\ge 2 = -0.2551$.
- $t_3/t_1 = 0.25$ ($C=-1, \Delta=0.038$): $\mathrm{CD}_5=-0.3558, \mathrm{CD}_7=-0.7836, \mathrm{CD}_{11}=-0.3806$, sum $n\ge 2 = -0.3146$.
- $t_3/t_1 = 0.70$ ($C=+2, \Delta=0.162$): $\mathrm{CD}_5=+0.1833, \mathrm{CD}_7=+0.0545, \mathrm{CD}_{11}=+0.3209$, sum $n\ge 2 = +0.1992$.
- $t_3/t_1 = 1.00$ ($C=+2, \Delta=0.178$): $\mathrm{CD}_5=+0.8831, \mathrm{CD}_7=-0.3483, \mathrm{CD}_{11}=-0.8198$, sum $n\ge 2 = +0.6398$.

No discrete plateau tracks $|C| = 2$ vs $|C| = 1$. Under uniform energy scaling ($\lambda=1.5$) or lattice scaling ($\alpha=1.3$) at fixed $(E_0,\omega_0)$, $\mathrm{CD}_5$ shifts $-0.2358 \to -0.1586$ ($\lambda$) and $-0.1002$ ($\alpha$); $\mathrm{CD}_7$ shifts $-0.9134 \to -0.7050$ ($\lambda$) and $-0.7007$ ($\alpha$).

### 5.5 Scale-Invariant $(\omega, E)$-Double Integral $\mathcal{I}_n$ and Direct-Sum $H_C \oplus \mu H_C$

![Double integral, direct sum, Dirac vanishing, and convergence](figures/fig3_double_int_and_convergence.png)

Using unconditionally stable Strang splitting (`exp2b_double_int_and_dirac.py`, fixed-protocol QWZ $m=1, C=-1, T_2=10, \text{Nc}=4+2$, rect window, adaptive $\Delta t$ ensuring $2r_{\max}\Delta t \le 0.6$):
- **Warping sign flip ($\omega\in[0.2,20], E\in[0.08,20], 12\times 12, N_k=16$):**
  - $\eta = 0.0$: $\mathcal{I}_3 = +5.301\times 10^{-4}$, $\mathcal{I}_3/\mathcal{D}_3 = +0.2598$; $\mathcal{I}_5 = -2.903\times 10^{-5}$, $\mathcal{I}_5/\mathcal{D}_5 = -0.1114$.
  - $\eta = 1.0$: $\mathcal{I}_3 = -2.978\times 10^{-4}$, $\mathcal{I}_3/\mathcal{D}_3 = -0.1355$; $\mathcal{I}_5 = -4.435\times 10^{-4}$, $\mathcal{I}_5/\mathcal{D}_5 = -0.5887$.
  - $\eta = 2.0$: $\mathcal{I}_3 = -5.461\times 10^{-4}$, $\mathcal{I}_3/\mathcal{D}_3 = -0.2096$; $\mathcal{I}_5 = -7.661\times 10^{-4}$, $\mathcal{I}_5/\mathcal{D}_5 = -0.4880$.
- **Grid/domain stability of the sign flip** ($\mathcal{I}_3/\mathcal{D}_3$ at $\eta=0$ vs $\eta=2$): $+0.2563 / -0.3535$ ($12\times 12, N_k=12$), $+0.2598 / -0.2096$ ($12\times 12, N_k=16$), $+0.1687 / -0.2038$ ($16\times 16, N_k=16$), $+0.3314 / -0.2456$ ($12\times 12, [0.1,40]\times[0.04,40], N_k=16$). *(Because the coarse $12\times 12$–$16\times 16$ log-grid under-samples sharp nonlinear resonances, quantitative values shift between grids while the sign reversal $\eta=0 \to 2$ persists across every grid and domain.)*
- **Direct-sum $H_C \oplus \mu H_C$ ($C_{\mathrm{tot}} = -2$ fixed, $16\times 16$ on $[0.2,120]\times[0.08,120], N_k=12$):**
  $\mu = 1, 2, 4, 8, 16 \implies \mathcal{I}_3^{\mathrm{tot}}/\mathcal{I}_3^{(1)} = 4.0000, 3.2202, 2.8211, 1.6656, 2.1350$, with cross term $/ \mathcal{I}_3^{(1)} = +2.0000, +1.2631, +0.4353, +0.0193, +0.1858$, demonstrating the predicted $4 \to 2$ collapse and cross-term suppression as $\mu$ grows (oscillations reflect the $16\times 16$ log-grid sampling).

### 5.6 Near-Critical QWZ Dirac $SO(2)$ Vanishing

With $\omega_0 = 0.8m$, $E_0 = 0.5m^2$, $T_2 = 10/m$ (rect CW, `Nc_ramp=12, Nc_meas=4`):
- $m = 0.500$ ($N_k=96$): $Y_1 = 1.135\times 10^{-4}$, $Y_3 = 2.798\times 10^{-9}$, $Y_3/Y_1 = 2.464\times 10^{-5}$, $(Y_3/Y_1)/m^4 = 3.942\times 10^{-4}$.
- $m = 0.250$ ($N_k=192$): $Y_1 = 7.927\times 10^{-6}$, $Y_3 = 8.950\times 10^{-12}$, $Y_3/Y_1 = 1.129\times 10^{-6}$, $(Y_3/Y_1)/m^4 = 2.890\times 10^{-4}$.
- $m = 0.125$ ($N_k=320$): $Y_1 = 5.254\times 10^{-7}$, $Y_3 = 5.515\times 10^{-14}$, $Y_3/Y_1 = 1.050\times 10^{-7}$, $(Y_3/Y_1)/m^4 = 4.300\times 10^{-4}$.
- *(At $m = 0.0625$, capping $N_k=320$ under-resolves the cone of width $\sim m$ and produces a spurious rise to $Y_3/Y_1 = 6.24\times 10^{-5}$; that point is excluded from the scaling fit in Fig. 3c.)*

---

## 6. Convergence Tables (Relied-On Values + One Size Beyond)

### Haldane $N_k$ Convergence ($M_0=0, \phi_0=\pi/2, \eta=0, \Delta t=0.5, T_2=220$ a.u.; relied on $N_k=64$)

*Note: `exp2_counterexamples.py` sums `sum_ge2` over $n = 2\text{--}19$ (including $Y_{19}^- = 3.01\times 10^{-16}$, giving $-0.2551$ at $M_0=0, \eta=0, N_k=64$), whereas `exp3_convergence.py` sums over $n = 2\text{--}15$ (giving $-0.249976$).*

| $N_k$ | $\mathrm{CD}_1$ | $\mathrm{CD}_5$ | $\mathrm{CD}_7$ | $\mathrm{CD}_{11}$ | sum $n\ge 2$ | $Y_5^+$ |
|---:|---:|---:|---:|---:|---:|---:|
| 24 | $+0.169360$ | $-0.230390$ | $-0.857649$ | $+0.801219$ | $-0.278169$ | $1.495807\times 10^{-14}$ |
| 36 | $+0.169361$ | $-0.232582$ | $-0.895326$ | $-0.233254$ | $-0.257135$ | $1.491898\times 10^{-14}$ |
| 48 | $+0.169361$ | $-0.232545$ | $-0.890784$ | $-0.128753$ | $-0.250288$ | $1.491988\times 10^{-14}$ |
| **64** | $+0.169361$ | $-0.232552$ | $-0.891005$ | $-0.120039$ | $-0.249976$ | $1.491969\times 10^{-14}$ |
| 96 | $+0.169361$ | $-0.232551$ | $-0.890951$ | $-0.119577$ | $-0.249997$ | $1.491974\times 10^{-14}$ |
| 128 | $+0.169361$ | $-0.232551$ | $-0.890950$ | $-0.119735$ | $-0.249997$ | $1.491974\times 10^{-14}$ |
| 160 | $+0.169361$ | $-0.232551$ | $-0.890950$ | $-0.119713$ | $-0.249996$ | $1.491974\times 10^{-14}$ |

### Haldane $\Delta t$ Convergence ($N_k=48, M_0=0, \phi_0=\pi/2, T_2=220$ a.u.; relied on $\Delta t=0.5$)

| $\Delta t$ (a.u.) | $\mathrm{CD}_1$ | $\mathrm{CD}_5$ | $\mathrm{CD}_7$ | $\mathrm{CD}_{11}$ | sum $n\ge 2$ | $Y_5^+$ |
|---:|---:|---:|---:|---:|---:|---:|
| 2.000 | $+0.169270$ | $-0.232701$ | $-0.895015$ | $-0.126331$ | $-0.249783$ | $1.491703\times 10^{-14}$ |
| 1.000 | $+0.169357$ | $-0.232555$ | $-0.891083$ | $-0.128635$ | $-0.250281$ | $1.491936\times 10^{-14}$ |
| **0.500** | $+0.169361$ | $-0.232545$ | $-0.890784$ | $-0.128753$ | $-0.250288$ | $1.491988\times 10^{-14}$ |
| 0.250 | $+0.169369$ | $-0.232544$ | $-0.890765$ | $-0.128759$ | $-0.250288$ | $1.491974\times 10^{-14}$ |
| 0.125 | $+0.169376$ | $-0.232544$ | $-0.890764$ | $-0.128759$ | $-0.250288$ | $1.491952\times 10^{-14}$ |

### Haldane $T_2$ and Pulse-Duration Sensitivity ($N_k=48, \Delta t=0.5$)

- **$T_2$ sensitivity ($\eta=0$ vs $\eta=2$):** $T_2 = 110, 220, 440, 880, \infty$ gives sum $n\ge 2 = -0.2237, -0.2503, -0.5634, -0.9116, -0.8599$ ($\eta=0$) vs $-0.3349, -0.3451, -0.3502, -0.3555, -0.5524$ ($\eta=2$). At $T_2=\infty$, undamped $\mathbf{k}$-space phase fringes make $\eta=2$ still sensitive to $N_k$ ($-0.5524$ at $N_k=48$ vs $-0.7540$ at $N_k=64$), while $\eta=0$ agrees closely ($-0.8599$ vs $-0.8571$).
- **Pulse duration ($T_2=220$ a.u., $\eta=0$):** Gaussian $N_c = 10, 14, 20$ gives sum $n\ge 2 = -0.2662, -0.2503, -0.2382$; 16-cycle CW gives $-0.2402$.

### QWZ Convergence ($m=1, E_0=0.35, \omega_0=0.25, T_2=20$, RK4, Blackman, `Nc=6+4`)

- $N_k = 32, 48, \mathbf{64}, 96, 128$: $\mathrm{CD}_3 = +0.711707, +0.676337, +0.677962, +0.677680, +0.677681$; $\mathrm{CD}_5 = -0.965546, -0.951900, -0.952278, -0.952501, -0.952501$; $Y_3^+ = (1.9848, 1.9950, 1.9958, 1.9956, 1.9956)\times 10^{-7}$.
- Steps/cycle `npc` $= 120, \mathbf{240}, 480, 960$: $\mathrm{CD}_3 = +0.684464, +0.677962, +0.677361, +0.677366$; $\mathrm{CD}_5 = -0.943998, -0.952278, -0.952744, -0.952804$.

---

## 7. Scope, Limitations, and What Remains Open

- **Strictly proved & numerically established:** Bulk 2D gapped crystalline Chern insulators driven by uniform monochromatic circularly polarized classical light, in the independent-particle Bloch/SBE description (with and without $T_2$ dephasing, including exact unitary evolution), for all fixed-harmonic CDs, unweighted/weighted harmonic sums, homogeneous-degree-0 yield ratios, perturbative single-frequency integrals ($n \ge 2$), and scale-invariant linear functionals of emitted power flux $S_n^{(\pm,\sigma)}(E,\omega)$ ($n \ge 2$) over all $(E,\omega) \in \mathbb{R}_+^2$ (before sign-binning).
- **Explicitly outside scope (`still_open`):**
  1. Strongly nonlinear, non-additive inverse-problem/tomographic reconstructions that infer the full Hamiltonian $H(\mathbf{k})$ from the complete $(E, \omega, n, \sigma)$ dataset and then integrate Berry curvature numerically (not a direct yield-combination quantization).
  2. Finite-size chiral edge-state emission (beyond bulk PBC; note `arXiv:2604.21121` found no quantized magnitude for Haldane nanoflake DCD).
  3. Interacting / strongly correlated fractional Chern insulators.
  4. Non-classical quantum-light driving and photon-correlation observables (e.g., $\Delta g^{(2)}(0)$ in `arXiv:2610.28046`).
  5. Bichromatic / multi-color Floquet drives (the problem specifies monochromatic circular light).
  6. Note that our numerical check of $\mathcal{I}_3$ on QWZ used a coarse log grid ($12\times 12$–$16\times 16$) with fixed finite-duration CW protocol ($T_1=\infty$) and finite $T_2$; the exact analytical proof of Theorem 2(b) does not rely on that grid resolution.

---

## 8. Files and Exact Reproduction Command

Directory: `submission/PC-008435/`
- `physics_core.py`: Haldane (+ $t_3$, Conv. I/II, $C_6$ warp), QWZ ($C_4$ warp), FHS & geometric Chern integrals, gauge-invariant Bloch RK4, exact unitary variational decomposition, two-patch Houston-basis SBE, unconditionally stable QWZ Strang-splitting solver.
- `exp1_verify_and_sumrules.py` $\to$ `data/exp1_results.json` (~4.8 min)
- `exp2_counterexamples.py` $\to$ `data/exp2_results.json` (~25 min)
- `exp2b_double_int_and_dirac.py` $\to$ `data/exp2b_results.json` (~6 min)
- `exp3_convergence.py` $\to$ `data/exp3_convergence.json` (~13 min)
- `make_figures.py` $\to$ `figures/fig1_haldane_counterexamples.png`, `figures/fig2_warp_and_sumrule.png`, `figures/fig3_double_int_and_convergence.png` (<2 s)

Exact reproduction command (single-threaded, `< 4 GB` RAM):
```bash
cd submission/PC-008435 && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
python3 -u exp1_verify_and_sumrules.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
python3 -u exp2_counterexamples.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
python3 -u exp2b_double_int_and_dirac.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
python3 -u exp3_convergence.py && \
python3 make_figures.py
```
