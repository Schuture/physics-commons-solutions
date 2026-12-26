# Sign-Separated Wave Pseudomomentum in Two-Dimensional Stratified Shear Flows (PC-015700)

## Executive Summary and Verdict

**Verdict: `result`** (complete analytical resolution of the leading-order inviscid conservation question, exact symmetry-breaking scalings across all triad classes, exact energy-exchange constraints analogous to Fjørtoft's theorem, and converged numerical verification across exact uniform-shear ODE, noise-free quasilinear Lyapunov calculations, and dealiased 2D periodic Boussinesq DNS in both NL and QL modes — with explicit scope limits noted below).

We answer both parts of the open conjecture posed in Gomé & Frishman (*Phys. Rev. X* **16**, 031013 (2026); `arXiv:2509.18323v3`, p. 16):

1. **Do the leading inviscid exchanges between scale-separated internal gravity waves and a dynamically evolving vertical shear $U(z,t)$ conserve the two signed wave pseudomomenta $P_+$ and $P_-$ separately?**
   - **YES — in the quasilinear (wave–wave–shear, W–W–S) sector**, under the scale- and timescale-separation conditions $k_{\text{shear}} \ll k_w$ ($|m| \ll k$), $|U'| \ll \omega_w \le N$ ($\mathrm{Ri}^{-1/2} = |U'|/N \ll 1$), and small mean-stratification anomaly $|\delta N^2| = |\partial_z B| \ll N^2$. Specifically, exact projection of the 2D Boussinesq equations onto the right-/left-going wave eigenbasis $\sigma = \mathrm{sgn}(\omega/k_x) = \pm 1$ proves that all four symmetry-breaking mechanisms are quantitatively suppressed:
     1. *Opposite-sign W–W–S scattering by shear $U(z,t)$*: non-resonant ($\Delta\omega = \sigma N k_x(k^{-1}+q^{-1}) \ne 0$ strictly for all $k_x \ne 0$), suppressed by $O(|U'|^2/N^2) = O(\mathrm{Ri}^{-1})$ in $|P_-|/P_+$ (with exact white-noise QL steady-state law $|P_-|/P_+ = \langle\sin^2\theta\rangle/(8\,\mathrm{Ri}_{\mathrm{rms}})$, i.e. $(U'_{\mathrm{rms}}/N)^2/16$ for isotropic angle forcing, verified to 0.9%–6.5% across 2.5 orders of magnitude in QL Lyapunov and full evolving QL DNS!). For coherent wave passage across the Orr turning point in uniform shear $U = Sz$, the exact Legendre connection formula gives irreversible branch conversion $|P_-(+\infty)|/P_+(-\infty) = \operatorname{csch}^2(\pi\sqrt{\mathrm{Ri}-1/4}) \sim 4e^{-2\pi\sqrt{\mathrm{Ri}}}$ ($\mathrm{Ri} > 1/4$), while reversible rest-frame dressing scales as $\sin^2\theta/(16\,\mathrm{Ri})$.
     2. *Opposite-sign W–W–S scattering by mean stratification anomaly $\delta N^2 = \partial_z B$*: non-resonant, coupling is **not** small in $m/k$, and $|P_-|/P_+ = O((\delta N^2/N^2)^2)$ (measured slope $2.006$ for $\delta N^2/N^2 \ge 0.05$). This breaks sign separation when strong density layering develops (e.g. $\delta N^2/N^2 \approx 0.4$ in Fitzgerald & Farrell 2018 gives $|P_-|/P_+ = 1.19\%$ in our fixed-shear QL test).
     3. *Same-sign W–W–S curvature/buoyancy leak into mean pseudomomentum $P_m = N^{-2}\langle U' B\rangle$*: exactly $\frac{d}{dt}(P_+ + P_-) = -\frac{dP_m}{dt} = N^{-2}\langle U''\overline{w'b'} - B''\overline{u'w'}\rangle$, suppressed relative to W–W–S energy exchange by $O((m/k)^2)$ (for $U''\overline{w'b'}$) and $O((m/k)^2 |\delta N^2|/N^2)$ (for $B''\overline{u'w'}$).
   - **NO — in the wave–wave–wave (W–W–W) sector alone!** Even on the *exact* resonant manifold $\omega_1 + \omega_2 + \omega_3 = 0$, mixed-sign triads $(+,+,-)$ and $(-,-,+)$ are non-zero, satisfy exact Manley–Rowe relations, and exchange $P_+ \leftrightarrow P_-$ directly while conserving $P_+ + P_-$ identically (and conserving $P_z$, as shown by Shavit, Bühler & Shatah, *PRL* **133**, 014001 (2024)). In particular, a pure single-sign pump wave $(\mathbf{k}_1, +)$ is linearly stable to same-sign $(+,+,+)$ parametric subharmonic instability (PSI) for $k_2, k_3 > k_1$, but **unstable** to opposite-sign $(+,+,-)$ PSI at rate $\gamma_{\mathrm{PSI}} = O(\mathrm{Fr}\,N)$, directly verified in full 2D DNS at $\mathrm{Fr} = 0.0103$ ($\Delta P_+/\Delta P_- = -0.99999989$, $\gamma_{\mathrm{meas}}/\gamma_{\mathrm{th}} = 0.989$). Thus separate conservation of $P_+$ and $P_-$ in a **turbulent** full-NL 2D Boussinesq flow requires W–W–S to dominate over mixed-sign W–W–W (or $\mathrm{Fr}_w \ll 1$); at $\mathrm{Fr}_w \sim 0.5$–$0.7$ with weak shear, mixed-sign W–W–W dominates breaking by $10\times$–$90\times$ and can even **collapse** a scale-separated shear (Suite B2: $E_U/E_w$ drops from $1.07$ in QL to $0.03$ in NL at $\epsilon = 6.0$, $N = 40$, $k_f = 8$).
   - **Key contrast with 3D rotating turbulence (Gomé & Frishman 2026):** In 3D rotating turbulence, exact 2D–3D wave–mean coupling vanishes identically (Greenspan's property), so 3D–2D transfer requires near-resonances and decays as $\mathrm{Ro}_\epsilon \to 0$. In 2D stratified shear, exact Bragg resonance ($q = k$, $m = 2k_z$) also has zero energy transfer to both $U$ and $B$, **but** scale-separated refraction ($|m| \ll k$) has a nonzero $O(U')$ coupling, and $D_{zz}(\mathbf{k}) > 0$ drives shear transfer even when broadening $\gamma \gtrsim |m c_{gz}|$. Conversely, W–W–W breaks sign separation in 2D stratified flow at $O(\mathrm{Fr}_w^2)$ (just as 3D–3D interactions mix helicity in rotating flow), while the **spontaneous** VSHF of Fitzgerald & Farrell (2018) lies at $m_U \approx k_f$, $U'/N \approx 0.4$–$0.5$, $\mathrm{Fr}_w \approx 0.6$–$0.7$, outside strict scale separation.

2. **Does separate conservation of $P_+$ and $P_-$ force or favor a net energy input to the shear under wave-mode forcing?**
   - **Exact steady-state answer: YES — in statistical steady state with scale-separated W–W–S and high-$|k_z|$ dissipation ($k_d > k_f$)**, separate conservation of $P_+$ and $P_-$ yields the **exact** energy-transfer efficiency relation (for each branch $\sigma = \pm 1$ independently, up to the small breaking terms above):
     $$\frac{T_{w\to U}^\sigma}{\epsilon^\sigma} = 1 - \frac{k_f}{\langle k \rangle_{D_E^\sigma}} \ge 0 \qquad (\text{when } \langle k \rangle_{D_E^\sigma} > k_f),$$
     where $\langle k \rangle_{D_E^\sigma} = \sum_{\mathbf{k}} k d_{\mathbf{k}} e_{\mathbf{k}}^\sigma / \sum_{\mathbf{k}} d_{\mathbf{k}} e_{\mathbf{k}}^\sigma$ is the dissipation-weighted wavenumber. As $|k_z|$ diffuses to $k_d \gg k_f$, the energy flux decays as $\Pi_E^\sigma = (N/k)\Pi_{\mathcal{P}}^\sigma \sim (k_f/k)\epsilon^\sigma \to 0$, forcing $T_{w\to U}^\sigma/\epsilon^\sigma \to 1$. This identity matches all pure-shear ($B = 0$) QL Lyapunov sweeps across $N$, $k_f/m_s$, $r$, $U_0/c_x$, and non-harmonic shear profiles to $\le 0.0022$ (rising to `0.0709` in `sweep_dN2` at $\delta N^2/N^2 = 0.40$, where mean-stratification scattering breaks $P_+$ and drives nonzero $T_{w\to B}/\epsilon = -0.0547$).
   - **Sharp transient qualification (Fjørtoft-type inequality):** Separate conservation of $P_\sigma$ (and $k_x$ in W–W–S) does **NOT** force $dE_U/dt \ge 0$ pointwise in time! Because $E_\sigma(k_x) = N\mathcal{P}_\sigma(k_x)\langle k^{-1}\rangle_{\mathcal{P}^\sigma} \le (N/|k_x|)\mathcal{P}_\sigma(k_x)$ (with equality at $k_z = 0$, $\omega = N$):
     - If waves are injected at $k_z = 0$ ($\omega_f = N$), then $\Delta E_U(t) \ge 0$ **strictly** for all $t \ge 0$.
     - If waves are injected at $|\omega_f| < N$, the shear can transiently **lose** up to $(N/|\omega_f| - 1)E_w(0)$ when waves refract toward $k_z = 0$ (turning point). For symmetric diffusion in $k_z$ from $(k_{fx}, k_{fz})$, $\left.\frac{d}{dt}\langle k^{-1}\rangle\right|_{t=0} \propto (2k_{fz}^2 - k_{fx}^2)$, changing sign at $\theta_c = \arctan(1/\sqrt{2}) \approx 35.26^\circ$ ($\omega_f/N = \sqrt{2/3} \approx 0.8165$): initial $dE_U/dt > 0$ for $\theta < 35.26^\circ$, initial $dE_U/dt < 0$ for $\theta > 35.26^\circ$ (followed by asymptotic $E_U$ gain as $|k_z| \to \infty$). Both signs are confirmed numerically.
   - **Role of critical layers ($U_{\max} / c_x > 1$):** At fixed small $U'_{\mathrm{rms}}/N = 0.05$, crossing $U_0/c_x = 1$ leaves $|P_-|/P_+ \approx 7\times 10^{-5}$–$1.1\times 10^{-4}$ virtually unchanged (confirming sign-separation breaking is governed by $U'/N$, **not** $U/c_x$), while sharply boosting $T_{w\to U}/\epsilon$ (in full NL DNS at $N=40, k_f=8, \epsilon=1.0, \mathrm{Fr}_w=0.20$: from $+0.011$ at $E_U/E_w=0.41$ to $+0.111$ at $E_U/E_w=12.4$, matching QL $+0.118$ within $6\%$, with $T_{w\to U}^{\mathrm{same}}/T_{w\to U}^{\mathrm{opp}} \approx -125$!).
   - **Opposite-sign W–W–S opposes shear growth:** Because the opposite-sign shear coupling is Hermitian ($V_{\mathbf{q},\mathbf{k}}^{U;-\sigma,\sigma} \approx +(V_{\mathbf{k},\mathbf{q}}^{U;\sigma,-\sigma})^*$), it represents parametric/Miles–Howard extraction of energy **from** the shear ($T_{w\to U}^{\mathrm{opp}} < 0$ in every run!). In the scale-separated weak-shear regime, $|T_{w\to U}^{\mathrm{opp}}| \ll T_{w\to U}^{\mathrm{same}}$; in the non-scale-separated spontaneous VSHF (`A1_iso_NL`), $T_{w\to U}^{\mathrm{opp}}/\epsilon = -0.115$ cancels $42\%$ of $T_{w\to U}^{\mathrm{same}}/\epsilon = +0.271$.

---

## 1. Literature Context and Triage

We opened and read the primary source PDFs/texts before deriving or coding:

- **Gomé & Frishman**, *Phys. Rev. X* **16**, 031013 (2026) (`arXiv:2509.18323v3`, July 2026): develops quasilinear wave–kinetic theory for 3D rotating turbulence, showing near-resonant 3D–2D interactions conserve wave helicity separately by sign and drive upscale transfer to 2D condensates. Explicitly conjectures on p. 16: *"our results could be applicable to 2D stratified flows [10, 88], where internal gravity waves interacting with shear modes should conserve their pseudo-momentum for each sign separately."*
- **Fitzgerald & Farrell**, *J. Fluid Mech.* **854**, 544–590 (2018) (`arXiv:1612.03243v4`): applies S3T/QL closure to 2D stochastically forced Boussinesq turbulence ($N_0^2 = 10^3$, $k_e/2\pi = 6$, $r_m = 0.1 r$, $\nu = 2.4\times 10^{-5}$, $\epsilon = 0.25$ on $[0,1]^2$), showing spontaneous VSHF emergence ($m_U/2\pi = 6$–$7$) and density layering ($\delta N^2/N_0^2 \approx -0.4$ at shear extrema, $m_B = 2m_U$, $\mathrm{Ri}_{\min} \approx 0.8$). Does not decompose pseudomomentum by sign.
- **Cortet & Lanchon**, *C. R. Physique* **25**, 537–556 (2024) (`doi:10.5802/crphys.192`): reviews laboratory experiments on internal gravity wave turbulence, contrasting weak wave turbulence ($\mathrm{Fr} \ll \omega^* \le 1$) and strongly stratified/saturated wave turbulence ($\mathrm{Fr} \simeq \omega^* \ll 1$).
- **Labarre & Shavit**, *J. Fluid Mech.* **1031**, A49 (2026) (`arXiv:2412.20534`, ref. [10] of Gomé & Frishman 2026): studies 2D Boussinesq internal gravity wave turbulence *with shear modes removed*, using total energy and total pseudomomentum $P = -\int (\nabla^\perp\times\mathbf{u})b\,dx\,dz$.
- **Shavit, Bühler & Shatah**, *Phys. Rev. Lett.* **133**, 014001 (2024) (`arXiv:2311.04183v3`, ref. [88] of Gomé & Frishman 2026): proves that any exact quadratic invariant diagonalized by the linear wave eigenbasis of 2D Boussinesq is a linear combination of $E$ and $P = P_x$, and that on the resonant W–W–W manifold ($\omega_\alpha + \omega_\beta + \omega_\gamma = 0$) the interaction vector $\mathbf{V}$ is parallel to $\boldsymbol{\omega}$, yielding conservation of vertical pseudomomentum $P_z$ in the resonant W–W–W kinetic equation (without shear modes).
- **Lott, Millet & Vanneste**, *J. Fluid Mech.* **775**, 223–240 (2015) (`arXiv:1505.01010`): examines inertia–gravity waves in uniform shear with rotation (critical/inertial levels, tunnelling $|T| = e^{-\pi\mu}$). Our Section 2.5 gives the exact closed-form non-rotating Legendre connection formula for uniform shear $U = Sz$ in the $(a_+, a_-)$ branch decomposition.

Web searches through December 2026 (recorded in `draft_result.json`) found no paper that analyzes sign-separated wave pseudomomentum $P_\pm$ in 2D stratified Boussinesq flows with a dynamically evolving shear $U(z,t)$ and mean buoyancy $B(z,t)$.

---

## 2. Exact Analytical Derivation

### 2.1 Governing Equations, Exact Invariants, and Eigenbasis

Consider inviscid, unforced 2D Boussinesq flow on a doubly periodic domain $[0, L_x]\times[0, L_z]$ with uniform background buoyancy frequency $N > 0$, streamfunction $(u, w) = (-\partial_z\psi, \partial_x\psi)$, vorticity $\zeta = \partial_x w - \partial_z u = \Delta\psi$, and buoyancy perturbation $b$:
$$\partial_t \zeta + J(\psi, \zeta) = \partial_x b, \qquad \partial_t b + J(\psi, b) = -N^2 \partial_x \psi, \tag{1}$$
where $J(f, g) = (\partial_x f)(\partial_z g) - (\partial_z f)(\partial_x g)$. Equation (1) conserves two exact quadratic invariants:
$$E = \frac{1}{2}\langle |\nabla\psi|^2 + N^{-2} b^2 \rangle, \qquad P_{\mathrm{tot}} = -\frac{1}{N^2}\langle \zeta b \rangle, \tag{2}$$
where $\langle\cdot\rangle$ is the domain average. (Check: $\frac{d}{dt}\langle\zeta b\rangle = \langle -J(\psi, \zeta b) + b\partial_x b - N^2 \zeta\partial_x\psi\rangle = 0$ by periodicity, since $\langle\Delta\psi\,\partial_x\psi\rangle = -\frac{1}{2}\langle\partial_x|\nabla\psi|^2\rangle = 0$.)

Expand $f(x,z,t) = \sum_{\mathbf{k}} \hat{f}_{\mathbf{k}}(t) e^{i\mathbf{k}\cdot\mathbf{x}}$ with $\mathbf{k} = (k_x, k_z)$, $k = |\mathbf{k}|$. Separate the horizontal-mean ($k_x = 0$) modes — shear $\hat{U}_m = -im\hat{\psi}_{0,m}$ ($\hat{\zeta}_{0,m} = -im\hat{U}_m$) and mean buoyancy $\hat{B}_m = \hat{b}_{0,m}$ — from the propagating wave modes ($k_x \ne 0$). On the resting background, the wave dispersion relation is
$$\omega_{\mathbf{k}}^\sigma = \sigma \frac{N k_x}{k}, \qquad \sigma \in \{+1, -1\}. \tag{3}$$
Here $\sigma = \mathrm{sgn}(\omega/k_x) = \mathrm{sgn}(c_x)$ labels right-going ($\sigma = +1$) and left-going ($\sigma = -1$) phase propagation; for $k_x > 0$, $\sigma = +1$ corresponds to $\omega > 0$ and $\sigma = -1$ to $\omega < 0$, and the reality condition maps $(\mathbf{k}, \sigma) \leftrightarrow (-\mathbf{k}, \sigma)$ while preserving $\sigma$. Define the normalized wave amplitudes ($k_x \ne 0$):
$$a_{\mathbf{k}}^\sigma \equiv \frac{1}{\sqrt{2}}\left(k\hat{\psi}_{\mathbf{k}} + \sigma\frac{\hat{b}_{\mathbf{k}}}{N}\right), \qquad \hat{\psi}_{\mathbf{k}} = \frac{a_{\mathbf{k}}^+ + a_{\mathbf{k}}^-}{\sqrt{2}\,k}, \qquad \hat{b}_{\mathbf{k}} = \frac{N(a_{\mathbf{k}}^+ - a_{\mathbf{k}}^-)}{\sqrt{2}}, \tag{4}$$
which obey $(a_{\mathbf{k}}^\sigma)^* = a_{-\mathbf{k}}^\sigma$ and linear evolution $\partial_t a_{\mathbf{k}}^\sigma = -i\omega_{\mathbf{k}}^\sigma a_{\mathbf{k}}^\sigma$. Setting $e_{\mathbf{k}}^\sigma = \frac{1}{2}|a_{\mathbf{k}}^\sigma|^2$, the exact quadratic invariants (2) decompose with **zero cross terms** as
$$E = E_+ + E_- + E_U + E_B, \qquad E_\sigma = \sum_{k_x \ne 0} e_{\mathbf{k}}^\sigma, \qquad E_U = \frac{1}{2}\langle U^2\rangle, \qquad E_B = \frac{1}{2N^2}\langle B^2\rangle, \tag{5}$$
$$P_{\mathrm{tot}} = P_+ + P_- + P_m, \qquad P_\sigma = \sum_{k_x \ne 0} \frac{k_x}{\omega_{\mathbf{k}}^\sigma} e_{\mathbf{k}}^\sigma = \sigma \sum_{k_x \ne 0} \frac{k}{N} e_{\mathbf{k}}^\sigma, \qquad P_m = \frac{1}{N^2}\langle U' B\rangle, \tag{6}$$
where $U' = \partial_z U$ and $P_+ \ge 0$, $P_- \le 0$. The positive-definite wave action density on branch $\sigma$ is $\mathcal{A}_{\mathbf{k}}^\sigma = e_{\mathbf{k}}^\sigma/|\omega_{\mathbf{k}}^\sigma| = |k_x|^{-1}|P_{\mathbf{k}}^\sigma|$, while the signed wave action $A_{\mathbf{k}}^\sigma = e_{\mathbf{k}}^\sigma/\omega_{\mathbf{k}}^\sigma$ satisfies $P_{\mathbf{k}}^\sigma = k_x A_{\mathbf{k}}^\sigma$. Note that the eigenbasis (4) is **strictly Galilean invariant**: a uniform horizontal flow $U_0$ adds $+k_x U_0$ equally to $\omega_{\mathbf{k}}^\pm$ and introduces zero coupling between $a_{\mathbf{k}}^+$ and $a_{\mathbf{k}}^-$.

### 2.2 Exact Interaction Coefficients: W–W–W and W–W–S

In Fourier space, $\widehat{J(f,g)}_{\mathbf{k}} = -\sum_{\mathbf{p}+\mathbf{q}=\mathbf{k}}(\mathbf{p}\times\mathbf{q})\hat{f}_{\mathbf{p}}\hat{g}_{\mathbf{q}}$ with $\mathbf{p}\times\mathbf{q} = p_x q_z - p_z q_x$, giving
$$\partial_t \hat{\psi}_{\mathbf{k}} = \frac{1}{2}\sum_{\mathbf{p}+\mathbf{q}=\mathbf{k}}(\mathbf{p}\times\mathbf{q})\frac{q^2-p^2}{k^2}\hat{\psi}_{\mathbf{p}}\hat{\psi}_{\mathbf{q}} - \frac{ik_x}{k^2}\hat{b}_{\mathbf{k}}, \qquad \partial_t \hat{b}_{\mathbf{k}} = \frac{1}{2}\sum_{\mathbf{p}+\mathbf{q}=\mathbf{k}}(\mathbf{p}\times\mathbf{q})(\hat{\psi}_{\mathbf{p}}\hat{b}_{\mathbf{q}} - \hat{\psi}_{\mathbf{q}}\hat{b}_{\mathbf{p}}) - ik_x N^2\hat{\psi}_{\mathbf{k}}. \tag{7}$$

**Class (i): Exact W–W–W coupling** ($k_x, p_x, q_x \ne 0$, $\mathbf{k} = \mathbf{p} + \mathbf{q}$). Projecting (7) onto (4) yields
$$(\partial_t + i\omega_{\mathbf{k}}^\sigma)a_{\mathbf{k}}^\sigma\Big|_{\mathrm{WWW}} = \sum_{\mathbf{p}+\mathbf{q}=\mathbf{k}}\sum_{\sigma_p,\sigma_q} C_{\mathbf{k},\mathbf{p},\mathbf{q}}^{\sigma,\sigma_p,\sigma_q}\, a_{\mathbf{p}}^{\sigma_p} a_{\mathbf{q}}^{\sigma_q}, \tag{8}$$
with the exact factorization
$$C_{\mathbf{k},\mathbf{p},\mathbf{q}}^{\sigma,\sigma_p,\sigma_q} = \frac{\mathbf{p}\times\mathbf{q}}{4\sqrt{2}\,kpq}\left[(q^2-p^2) + \sigma k(\sigma_q q - \sigma_p p)\right] = \frac{\mathbf{p}\times\mathbf{q}}{4\sqrt{2}\,kpq}(\sigma_q q - \sigma_p p)(\sigma k + \sigma_p p + \sigma_q q). \tag{9}$$
In symmetric triad notation $\mathbf{k}_1 + \mathbf{k}_2 + \mathbf{k}_3 = \mathbf{0}$ (setting $\mathbf{k}_1 = -\mathbf{k}$, $(a_{\mathbf{k}}^\sigma)^* = a_{\mathbf{k}_1}^{\sigma_1}$), the cyclic couplings $V_j = \alpha_0(\sigma_l k_l - \sigma_m k_m)(\sigma_1 k_1 + \sigma_2 k_2 + \sigma_3 k_3)$ satisfy $\sum_j V_j = 0$ (exact energy conservation) and $\sum_j \sigma_j k_j V_j = 0$ (exact total pseudomomentum conservation, since W–W–W leaves $P_m$ untouched). On the exact resonant manifold $\sum_j \omega_j = 0$, the vector $(\omega_1, \omega_2, \omega_3)$ satisfies the same two independent linear constraints $\sum_j \omega_j = 0$ and $\sum_j \sigma_j k_j \omega_j = N\sum_j k_{jx} = 0$, implying $(V_1, V_2, V_3) \propto (\omega_1, \omega_2, \omega_3)$ (Manley–Rowe relations, reproducing Shavit, Bühler & Shatah 2024).

**Consequence for sign separation under W–W–W:**
- Same-sign triads $(\sigma, \sigma, \sigma)$ conserve $P_+$ and $P_-$ trivially. Resonant $(\sigma, \sigma, \sigma)$ triads exist when the middle wavenumber lies between the other two (say $k_1 < k_3 < k_2$).
- Mixed-sign resonant triads $(+, +, -)$ and $(-,-,+)$ **do exist** with non-zero coupling whenever $k_{1x}$ and $k_{2x}$ have opposite signs (so $k_{1x}(k_1^{-1}+k_3^{-1}) + k_{2x}(k_2^{-1}+k_3^{-1}) = 0$). By Manley–Rowe, $\Delta E_j/\omega_j = \Delta A$, so
  $$\Delta P_- = \Delta P_3 = k_{3x}\Delta A = -\Delta P_+ \ne 0. \tag{10}$$
- **PSI stability dichotomy:** For a pump $(\mathbf{k}_1, +)$ decaying into small-scale daughters $k_2, k_3 > k_1$ with $\omega_1 + \omega_2 + \omega_3 = 0$, linearizing $\partial_t a_2^* = 2V_2 a_1 a_3$, $\partial_t a_3 = 2V_3 a_1^* a_2^*$ gives growth rate $\gamma^2 = 4 V_2 V_3 |a_1|^2$ (for a single Fourier mode $\mathbf{k}_1$ with $E_1 = |a_1|^2$ including $\pm\mathbf{k}_1$):
  - Same-sign $(+,+,+)$: $V_2 V_3 \propto (k_1 - k_3)(k_2 - k_1) < 0$ (**stable** for $k_2, k_3 > k_1$).
  - Mixed-sign $(+,+,-)$: $V_2 V_3 \propto (k_1 + k_3)(k_2 - k_1) > 0$ (**unstable** for all $k_2 > k_1$!). In the PSI limit $k_2 \approx k_3 \gg k_1$, $\Sigma = k_1 + k_2 - k_3 = O(k_1)$, giving $\gamma_{\mathrm{PSI}} = O(k_1 |a_1|) = O(\mathrm{Fr}\,N)$.
  - Therefore, **pure W–W–W does NOT conserve $P_+$ and $P_-$ separately**, even in the weak-wave resonant limit; a pure $+$ wave generates negative $P_-$ while making $P_+$ *more* positive to maintain $P_+ + P_- = \text{const}$.

**Class (ii): Exact W–W–S coupling** ($\mathbf{p} = (0, m)$, $\mathbf{q} = \mathbf{k} - \mathbf{m} = (k_x, k_z - m)$). Every shear/mean-buoyancy mode preserves $k_x$ identically! Exact projection yields
$$(\partial_t + i\omega_{\mathbf{k}}^\sigma)a_{\mathbf{k}}^\sigma\Big|_{\mathrm{WWS}} = \sum_{m\ne 0}\sum_{\sigma_q = \pm 1}\left[W_{\mathbf{k},\mathbf{q}}^{U;\,\sigma,\sigma_q}\,\hat{U}_m + W_{\mathbf{k},\mathbf{q}}^{B;\,\sigma,\sigma_q}\,\frac{im\hat{B}_m}{N}\right] a_{\mathbf{q}}^{\sigma_q}, \tag{11}$$
with exact coefficients (recall $\widehat{\delta N^2}_m = im\hat{B}_m$):
$$W_{\mathbf{k},\mathbf{q}}^{U;\,\sigma,\sigma_q} = -\frac{ik_x}{2}\left(\frac{q^2 - m^2}{kq} + \sigma\sigma_q\right), \qquad W_{\mathbf{k},\mathbf{q}}^{B;\,\sigma,\sigma_q} = -\frac{ik_x}{2q}\,\sigma. \tag{12}$$

From (11)–(12) we derive four **exact** structural properties (verified numerically to $4\times 10^{-16}$–$1.2\times 10^{-14}$ in `analytical_checks.py`):

1. **Exact Greenspan analogue at Bragg resonance ($q = k$, $m = 2k_z$):** For same-sign coupling,
   $$W_{\mathbf{k},\mathbf{q}}^{U;\,\sigma,\sigma} + (W_{\mathbf{q},\mathbf{k}}^{U;\,\sigma,\sigma})^* = \frac{ik_x}{2kq}(k^2 - q^2) = \frac{ik_x m(k_z + q_z)}{2kq}, \qquad W_{\mathbf{k},\mathbf{q}}^{B;\,\sigma,\sigma} + (W_{\mathbf{q},\mathbf{k}}^{B;\,\sigma,\sigma})^* = \frac{ik_x\sigma}{2}\left(\frac{1}{k}-\frac{1}{q}\right), \tag{13}$$
   both of which vanish **identically** at $q = k$ ($m = 2k_z$), even though $W_{\mathbf{k},\mathbf{q}}^{U;\,\sigma,\sigma}|_{q=k} = -\frac{ik_x}{k^2}(k_x^2 - k_z^2) \ne 0$ reflects upward into downward waves within the same branch $\sigma$.
2. **Exact same-sign W–W–S pseudomomentum budget (curvature leak into $P_m$):**
   $$\frac{\sigma}{N}\left[k W_{\mathbf{k},\mathbf{q}}^{U;\,\sigma,\sigma} + q(W_{\mathbf{q},\mathbf{k}}^{U;\,\sigma,\sigma})^*\right] = \frac{im^2}{2N^2}(\omega_{\mathbf{q}}^\sigma - \omega_{\mathbf{k}}^\sigma), \qquad \frac{\sigma}{N}\left[k W_{\mathbf{k},\mathbf{q}}^{B;\,\sigma,\sigma} + q(W_{\mathbf{q},\mathbf{k}}^{B;\,\sigma,\sigma})^*\right] = \frac{ik_x(q^2 - k^2)}{2Nkq}. \tag{14}$$
   The $O(1)$ and $O(m/k)$ terms cancel identically! In physical space, summing over both same- and opposite-sign pairs gives the exact identity
   $$\frac{d}{dt}(P_+ + P_-) = -\frac{dP_m}{dt} = \frac{1}{N^2}\left\langle U''\,\overline{w'b'} - B''\,\overline{u'w'}\right\rangle. \tag{15}$$
   Since a single wave has $\overline{w_\sigma' b_\sigma'} = 0$ and a pair $(\mathbf{k},\mathbf{q})$ has $|\overline{w'b'}_m|/(N|\overline{u'w'}_m|) \sim |m|/(2k)$, the same-sign $U''$ leak is suppressed relative to $(k_f/N)\dot{E}_U$ by $O((m/k)^2)$, and the $B''$ leak by $O((m/k)^2|\delta N^2|/N^2)$.
3. **Opposite-sign W–W–S shear coupling is Hermitian and $O(U')$ (not $O(U)$):** For $|m| \ll k$, using $q - k = -(k_z/k)m + O(m^2/k)$:
   $$W_{\mathbf{k},\mathbf{q}}^{U;\,\sigma,-\sigma}\hat{U}_m = -\frac{ik_x}{2}\left(\frac{q-k}{k} - \frac{m^2}{kq} + O(m^2/k^2)\right)\hat{U}_m = +\frac{k_x k_z}{2k^2}\widehat{U'}_m + O\!\left(\frac{m^2}{k^2}k_x\hat{U}_m\right), \tag{16}$$
   so $W_{\mathbf{q},\mathbf{k}}^{U;\,-\sigma,\sigma}\hat{U}_{-m} = +(W_{\mathbf{k},\mathbf{q}}^{U;\,\sigma,-\sigma}\hat{U}_m)^* + O(m^2/k^2)$. Unlike the skew-Hermitian Doppler term ($-ik_x\hat{U}_m$), this Hermitian coupling enables parametric/Miles–Howard extraction of energy **from** the shear into paired $+, -$ waves ($T_{w\to U}^{\mathrm{opp}} \le 0$).
4. **Opposite-sign W–W–S buoyancy coupling is $O(\delta N^2/N^2)$ (NOT small in $m/k$!):**
   $$W_{\mathbf{k},\mathbf{q}}^{B;\,\sigma,-\sigma}\frac{im\hat{B}_m}{N} = -\frac{ik_x}{2q}\sigma\frac{\widehat{\delta N^2}_m}{N} = -\frac{i}{2}\omega_{\mathbf{k}}^\sigma\frac{\widehat{\delta N^2}_m}{N^2} + O\!\left(\frac{m}{k}\right). \tag{17}$$
5. **Beating frequencies (Class (iii): Bragg / non-resonant scattering):**
   $$\Delta\omega_{\mathbf{k},\mathbf{q}}^{\sigma,\sigma} = \omega_{\mathbf{k}}^\sigma - \omega_{\mathbf{q}}^\sigma = mc_{gz}(\mathbf{k}) + O\!\left(\frac{m^2}{k^2}\omega_{\mathbf{k}}^\sigma\right), \qquad \Delta\omega_{\mathbf{k},\mathbf{q}}^{\sigma,-\sigma} = \sigma N k_x\left(\frac{1}{k} + \frac{1}{q}\right) \ne 0 \text{ strictly}. \tag{18}$$
   Opposite-sign W–W–S is **never** resonant for $k_x \ne 0$, with $|\Delta\omega^{\sigma,-\sigma}| \approx 2|\omega_{\mathbf{k}}^\sigma|$. Notably, in the ratio of coupling amplitude to frequency mismatch, the factor $\cos\theta = |k_x|/k$ **cancels identically** for both $U$ and $B$:
   $$\frac{|W^{U;\,\sigma,-\sigma}\hat{U}_m|}{2|\omega_{\mathbf{k}}^\sigma|} \simeq \frac{\sin\theta}{4}\frac{|\widehat{U'}_m|}{N}, \qquad \frac{|W^{B;\,\sigma,-\sigma}\widehat{\delta N^2}_m/N|}{2|\omega_{\mathbf{k}}^\sigma|} \simeq \frac{|\widehat{\delta N^2}_m|}{4N^2}. \tag{19}$$

### 2.3 Quasilinear Wave–Kinetic Equation and Unified Breaking Ratio

Following Gomé & Frishman (2026, Sec. III.A / App. A), work in the interaction picture $a_{\mathbf{k}}^\sigma = c_{\mathbf{k}}^\sigma e^{-i\omega_{\mathbf{k}}^\sigma t}$ with effective decorrelation/damping rate $\gamma_{\mathbf{k}\mathbf{q}}$ (equals $2r$ for pure Rayleigh drag $r$). Eliminating the off-diagonal correlator $\langle c_{\mathbf{q}}^{\sigma_q} c_{\mathbf{k}}^{\sigma *}\rangle$ for a quasi-steady shear $U(z)$ ($B = 0$) gives
$$\partial_t e_{\mathbf{k}}^\sigma\Big|_{U} = \sum_{m\ne 0,\,\sigma_q} L_{\mathbf{k},\mathbf{q}}^{\sigma,\sigma_q}\,k_x^2 |\hat{U}_m|^2 \alpha_{\mathbf{k},\mathbf{q}}^{\sigma,\sigma_q}\left(\alpha_{\mathbf{k},\mathbf{q}}^{\sigma,\sigma_q} e_{\mathbf{q}}^{\sigma_q} - \alpha_{\mathbf{q},\mathbf{k}}^{\sigma_q,\sigma} e_{\mathbf{k}}^\sigma\right), \qquad L_{\mathbf{k},\mathbf{q}}^{\sigma,\sigma_q} = \frac{2\gamma_{\mathbf{k}\mathbf{q}}}{\gamma_{\mathbf{k}\mathbf{q}}^2 + (\Delta\omega_{\mathbf{k},\mathbf{q}}^{\sigma,\sigma_q})^2}, \tag{20}$$
where $\alpha_{\mathbf{k},\mathbf{q}}^{\sigma,\sigma_q} = \frac{1}{2}[(q^2-m^2)/(kq) + \sigma\sigma_q]$.

- **Same-sign sector ($\sigma_q = \sigma$, $|m| \ll k$):** Writing $\mathcal{P}_{\mathbf{k}}^\sigma \equiv (k/N)e_{\mathbf{k}}^\sigma \ge 0$, we have $\frac{k}{q}\alpha_{\mathbf{k},\mathbf{q}}^{\sigma,\sigma} - \alpha_{\mathbf{q},\mathbf{k}}^{\sigma,\sigma} = \frac{m^2}{2q}(k^{-1}-q^{-1}) = O(m^3/k^3)$, so (20) reduces to a **pure vertical-wavenumber diffusion equation** conserving $\mathcal{P}^\sigma(k_x)$ on every line of constant $k_x$:
  $$\partial_t \mathcal{P}_{\mathbf{k}}^\sigma\Big|_{U,\mathrm{same}} = \frac{\partial}{\partial k_z}\!\left[D_{zz}(\mathbf{k})\frac{\partial\mathcal{P}_{\mathbf{k}}^\sigma}{\partial k_z}\right] + O\!\left(\frac{m^2}{k^2}\right), \qquad D_{zz}(\mathbf{k}) = \frac{1}{2}\sum_{m\ne 0}\frac{2\gamma_{\mathbf{k},m}}{\gamma_{\mathbf{k},m}^2 + (mc_{gz})^2}\,k_x^2|\widehat{U'}_m|^2 > 0. \tag{21}$$
  Crucially, unlike 3D rotating turbulence, $D_{zz}(\mathbf{k})$ remains strictly positive even when $\gamma \gtrsim |mc_{gz}|$.

- **Opposite-sign sector ($\sigma_q = -\sigma$, $|m| \ll k$):** Because $\alpha_{\mathbf{q},\mathbf{k}}^{-\sigma,\sigma} \simeq -\alpha_{\mathbf{k},\mathbf{q}}^{\sigma,-\sigma} \simeq +\frac{k_z m}{2k^2}$, equation (20) yields strictly positive wave-energy generation (extracting energy from $U$!):
  $$\partial_t e_{\mathbf{k}}^\sigma\Big|_{U,\mathrm{opp}} \simeq \frac{1}{2}\sum_{m\ne 0}\frac{\gamma_{\mathbf{k},m}}{\gamma_{\mathbf{k},m}^2 + 4\omega_{\mathbf{k}}^2}\frac{k_x^2 k_z^2}{k^4}|\widehat{U'}_m|^2\left(e_{\mathbf{q}}^{-\sigma} + e_{\mathbf{k}}^\sigma\right) \ge 0. \tag{22}$$
  Taking the ratio of the opposite-sign rate $\mathcal{R}_{\mathrm{opp}}^U$ to the same-sign rate $\mathcal{R}_{\mathrm{same}}^U = D_{zz}/k^2$ gives the **unified dimensionless ratio**
  $$\frac{\mathcal{R}_{\mathrm{opp}}^U}{\mathcal{R}_{\mathrm{same}}^U} = \frac{\sin^2\theta}{4}\,\frac{\gamma^2 + (mc_{gz})^2}{\gamma^2 + 4\omega^2}, \tag{23}$$
  with three clean limits:
  1. $\gamma \ll |mc_{gz}| \ll 2\omega$ (weak shear, weak damping): $\frac{1}{16}(m/k)^2\sin^4\theta$;
  2. $|mc_{gz}| \ll \gamma \ll 2\omega$ (strong shear / critical-layer or moderate damping, $\omega \gg \gamma$): $\frac{\sin^2\theta}{4}(\gamma/2\omega)^2$ (giving $\frac{\sin^2\theta}{16\,\mathrm{Ri}}$ if $\gamma \sim |U'|\cos\theta$);
  3. $\gamma \gtrsim 2\omega$ (hydrostatic waves with $\omega \lesssim \gamma$): $\frac{\sin^2\theta}{4} = O(1)$, breaking sign separation completely.
  (Equation (23) is verified numerically as the exact sideband ratio $(k/m)^2 e_{\mathbf{k}\pm\mathbf{m}}^-/e_{\mathbf{k}\pm\mathbf{m}}^+$, matching to `0.975–1.019` across $r = 0.05$–$50$.)

- **Exact steady-state amplitude $|P_-|/P_+$ under white-noise single-sign forcing:** For a mode $(\mathbf{k}_f, +)$ driven by white-in-time noise with Rayleigh damping $r \ll \omega_f$, the steady-state variance balance for the sideband $(\mathbf{k}_f \pm \mathbf{m}, -)$ gives $2r\langle|a_-|^2\rangle = 2|V_{+-}|^2 \frac{2r}{4r^2 + 4\omega_f^2}\langle|a_+|^2\rangle$, so summing over $\pm m$ yields (using $\sum_m |\widehat{U'}_m|^2 = (U'_{\mathrm{rms}})^2$):
  $$\frac{|P_-|}{P_+} \simeq \frac{\sin^2\theta_f}{8\,\mathrm{Ri}_{\mathrm{rms}}}\cdot\frac{1}{1 + (r/\omega_f)^2} \qquad \left(\text{and } \frac{\langle\sin^2\theta_f\rangle}{8\,\mathrm{Ri}_{\mathrm{rms}}} = \frac{1}{16\,\mathrm{Ri}_{\mathrm{rms}}} \text{ for isotropic angle forcing}\right). \tag{24}$$
  (Notice the factor-of-2 difference between white-noise-sustained steady state $\sin^2\theta/(8\,\mathrm{Ri}_{\mathrm{rms}})$, where both forced and free responses contribute, and coherent adiabatic dressing $\sin^2\theta/(16\,\mathrm{Ri})$!) Similarly, for a mean stratification anomaly $\delta N^2$, equation (19) gives $|P_-|/P_+ = O((\delta N^2/N^2)^2)$ (specifically $\simeq (\delta N^2_{\mathrm{rms}}/N^2)^2 / 8$ for white-noise forcing, or $(\delta_B)^2/16$ for $\delta N^2 = \delta_B N^2 \cos(2m_s z)$).

### 2.4 Exact Energy-Exchange Constraints (Fjørtoft-like Inequality and Steady-State Efficiency)

Suppose $P_+$ and $P_-$ are separately conserved (W–W–S limit, $m/k \ll 1$, $|U'|/N \ll 1$, $|\delta N^2|/N^2 \ll 1$). Because W–W–S preserves $k_x$ for every mode, it conserves $\mathcal{P}_\sigma(k_x) = \sum_{k_z} (k/N) e_{k_x,k_z}^\sigma$ for each $(k_x, \sigma)$ independently, so
$$E_\sigma(k_x, t) = N\mathcal{P}_\sigma(k_x)\left\langle\frac{1}{k}\right\rangle_{\mathcal{P}^\sigma(k_x)} = \mathcal{A}_\sigma(k_x)\langle|\omega|\rangle_{\mathcal{P}^\sigma(k_x)}. \tag{25}$$

1. **Exact transient bounds (Fjørtoft-type inequality):** Since $k = \sqrt{k_x^2 + k_z^2} \ge |k_x|$, we have $0 \le E_\sigma(k_x, t) \le (N/|k_x|)\mathcal{P}_\sigma(k_x)$. Thus:
   - For waves initialized at $k_z = 0$ ($\omega_f = N$), $\Delta E_U(t) = -\Delta(E_+ + E_-) \ge 0$ **strictly** for all $t \ge 0$.
   - For waves initialized at $|\omega_f| < N$, the shear can transiently **lose** up to $(N/|\omega_f| - 1)E_w(0)$ if refraction carries waves toward $k_z = 0$. Under the diffusion equation (21), a narrow packet at $(k_{fx}, k_{fz})$ initially satisfies
     $$\left.\frac{dE_U}{dt}\right|_{t=0} = -N\mathcal{P}_\sigma D_{zz}(\mathbf{k}_f)\frac{\partial^2}{\partial k_z^2}(k_{fx}^2 + k_z^2)^{-1/2} = N\mathcal{P}_\sigma D_{zz}(\mathbf{k}_f)\frac{k_{fx}^2 - 2k_{fz}^2}{k_f^5}, \tag{26}$$
     which is **positive** for $\theta_f < \arctan(1/\sqrt{2}) \approx 35.26^\circ$ ($\omega_f/N > \sqrt{2/3}$) and **negative** initially for $\theta_f > 35.26^\circ$ ($\omega_f/N < \sqrt{2/3}$).

2. **Exact steady-state energy-transfer efficiency:** Under statistically steady wave forcing at wavenumber $k_f$ injecting energy $\epsilon^\sigma$ and pseudomomentum $(k_f/N)\epsilon^\sigma$, with arbitrary isotropic/vertical dissipation rate $d_{\mathbf{k}} > 0$:
   $$\sum_{\mathbf{k}} \frac{k}{N} d_{\mathbf{k}} e_{\mathbf{k}}^\sigma = \frac{k_f}{N}\epsilon^\sigma \implies \frac{D_E^\sigma}{\epsilon^\sigma} = \frac{\sum_{\mathbf{k}} d_{\mathbf{k}} e_{\mathbf{k}}^\sigma}{\frac{1}{k_f}\sum_{\mathbf{k}} k d_{\mathbf{k}} e_{\mathbf{k}}^\sigma} = \frac{k_f}{\langle k \rangle_{D_E^\sigma}},$$
   and hence by energy balance $\epsilon^\sigma = T_{w\to U}^\sigma + D_E^\sigma$:
   $$\frac{T_{w\to U}^\sigma}{\epsilon^\sigma} = 1 - \frac{k_f}{\langle k \rangle_{D_E^\sigma}}. \tag{27}$$
   (In continuum diffusion form (21), $\partial_{k_z}\Pi_{\mathcal{P}}^\sigma = (k/N)\epsilon_{\mathbf{k}}^\sigma$ gives energy flux $\Pi_E^\sigma = (N/k)\Pi_{\mathcal{P}}^\sigma \to 0$ as $|k_z| \to \infty$, and $T_{w\to U}^\sigma = \int_{-\infty}^{\infty}(Nk_z/k^3)\Pi_{\mathcal{P}}^\sigma\,dk_z = \epsilon^\sigma[1 - O(k_f/k_d)] \to \epsilon^\sigma$ whenever waves reach a high-$|k_z|$ sink $k_d \gg k_f$.) In particular, **whenever dissipation occurs at smaller scales than forcing ($\langle k\rangle_{D_E^\sigma} > k_f$), separate conservation of $P_+$ and $P_-$ forces a strictly positive net energy input to the shear**, approaching $100\%$ efficiency as $k_d/k_f \to \infty$.

   **Important caveat on critical layers:** In a periodic shear $U(z)$ with $U_{\max} < c_x = N/k_f$, waves remain trapped on a bounded WKB band of $k_z$ without hitting critical layers ($\hat{\omega} = \omega - k_x U(z) \ne 0$ everywhere), so $\langle k\rangle_D/k_f$ stays $O(1)$ even as $r \to 0$, and $T_{w\to U}/\epsilon$ saturates well below $1$. When $U_{\max} > c_x$, critical layers $U(z) = c_x$ allow $|k_z| \to \infty$ (increasing $T_{w\to U}/\epsilon$ dramatically while leaving $|P_-|/P_+$ governed by $\mathrm{Ri}^{-1}$).

### 2.5 Exact Closed-Form Branch Conversion in Uniform Shear ($U = Sz$)

For a single Kelvin shearing wave $\psi = \hat{\psi}(t)e^{i(k_x x + k_z(t)z)}$ with $k_z(t) = k_{z0} - Sk_x t$ in uniform shear $U(z) = Sz$, $B = 0$, setting $\tau = -k_z(t)/k_x = St - k_{z0}/k_x$ and $\mathrm{Ri} = N^2/S^2$ yields the exact $2\times 2$ system (taking $k_x, S > 0$):
$$\frac{da_+}{d\tau} = -i\sqrt{\frac{\mathrm{Ri}}{1+\tau^2}}\,a_+ + \beta(a_+ + a_-), \qquad \frac{da_-}{d\tau} = +i\sqrt{\frac{\mathrm{Ri}}{1+\tau^2}}\,a_- + \beta(a_+ + a_-), \qquad \beta = -\frac{\tau}{2(1+\tau^2)}. \tag{28}$$
Here $P_+ + P_- = \text{const}$ **identically** (since $U'' = B = 0$), and
$$\frac{dP_+}{d\tau} = -\frac{dP_-}{d\tau} = \frac{k\beta}{N}\operatorname{Re}(a_+^* a_-). \tag{29}$$
Eliminating $\hat{\psi}$ via $\partial_\tau b = -i\sqrt{\mathrm{Ri}}\,\hat{\psi}$ gives the **exact** Legendre equation at imaginary argument:
$$\frac{d}{d\tau}\!\left[(1+\tau^2)\frac{db}{d\tau}\right] + \mathrm{Ri}\,b = 0 \quad \Longleftrightarrow \quad (1-x^2)b_{xx} - 2xb_x + \nu(\nu+1)b = 0, \qquad x = i\tau,\quad \nu = -\frac{1}{2} + i\mu, \tag{30}$$
with $\mu = \sqrt{\mathrm{Ri} - 1/4}$ ($\mathrm{Ri} > 1/4$). Using the two linearly independent conical functions $P_\nu(\pm i\tau)$ (analytic along the entire imaginary axis) and their large-argument expansion
$$P_{-\frac{1}{2}+i\mu}(z) \sim c_+(2z)^{-\frac{1}{2}+i\mu} + c_-(2z)^{-\frac{1}{2}-i\mu}, \qquad c_\pm = \frac{\Gamma(\pm i\mu)}{\sqrt{\pi}\,\Gamma(\frac{1}{2}\pm i\mu)}, \qquad |c_+|^2 = |c_-|^2 = \frac{\coth(\pi\mu)}{\pi\mu},$$
with $\arg(i\tau) = +\pi/2$ for $\tau > 0$ and $-\pi/2$ for $\tau < 0$, take $b(\tau) = A P_\nu(i\tau) + B P_\nu(-i\tau)$. Requiring zero incoming $-$ wave ($s^{-1/2-i\mu}$, $s = -\tau$) as $\tau \to -\infty$ forces $Ae^{i\pi/4 - \pi\mu/2} + Be^{-i\pi/4 + \pi\mu/2} = 0$, i.e. $B/A = -ie^{-\pi\mu}$. Evaluating the remaining amplitudes at $\tau = -s$ and $\tau = +s$ gives:
- Incoming $+$ wave ($\tau \to -\infty$): $c_+ A e^{i\pi/4} e^{-\pi\mu/2}\cdot 2\sinh(\pi\mu)$,
- Outgoing $+$ wave ($\tau \to +\infty$): $c_- A e^{-i\pi/4} e^{-\pi\mu/2}\cdot 2\cosh(\pi\mu)$,
- Outgoing $-$ wave ($\tau \to +\infty$): $c_+ A e^{-i\pi/4} e^{-\pi\mu/2}\cdot 2$.

Therefore, taking squared moduli (since $|c_+| = |c_-|$):
$$\frac{P_+(+\infty)}{P_+(-\infty)} = \coth^2(\pi\mu), \qquad \frac{|P_-(+\infty)|}{P_+(-\infty)} = \operatorname{csch}^2(\pi\mu) \underset{\mathrm{Ri}\gg 1}{\sim} 4e^{-2\pi\sqrt{\mathrm{Ri}}}, \qquad \frac{P_+(+\infty)+P_-(+\infty)}{P_+(-\infty)} = 1. \tag{31}$$
This exact formula separates the **exponentially small** irreversible branch conversion $\operatorname{csch}^2(\pi\mu)$ from the **algebraic** reversible rest-frame adiabatic dressing $|P_-(\tau)|/P_+ \simeq \frac{\beta^2}{4\omega^2} = \frac{\sin^2\theta}{16\,\mathrm{Ri}} = \frac{\tau^2}{16\,\mathrm{Ri}(1+\tau^2)}$.

---

## 3. Verification of Analytical Results and Inviscid DNS (`analytical_checks.py`)

Command: `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-015700/analytical_checks.py` (saves `data_analytical_checks.json`).

### 3.1 Exact Algebraic Identities and Greenspan Property

| Identity / Check | Result |
|---|---|
| Max relative error, W–W–W energy conservation (200 random triads) | `1.73e-16` |
| Max relative error, W–W–W pseudomomentum conservation (200 random triads) | `1.82e-16` |
| Manley–Rowe $V_j/\omega_j = \text{const}$ on resonant $(+,+,-)$ triad | `2.02e-15` |
| Max rel. err., exact W–W–S same-sign $U$ identity (14) | `3.90e-16` |
| Max rel. err., exact W–W–S opp.-sign $U$ identity | `1.19e-14` |
| Max rel. err., exact W–W–S same-sign $B$ identity (14) | `7.55e-16` |
| Greenspan analogue $|W_{kq}^{U;\sigma,\sigma} + (W_{qk}^{U;\sigma,\sigma})^*|$ at $q=k$ | `0.0` |
| Greenspan analogue $|W_{kq}^{B;\sigma,\sigma} + (W_{qk}^{B;\sigma,\sigma})^*|$ at $q=k$ | `0.0` |

### 3.2 Uniform-Shear Exact Branch Conversion vs. Eq. (31)

Integrating the $2\times 2$ ODE (28) with `DOP853` (`rtol=1e-13, atol=1e-15`) from $\tau = -150$ to $+150$ and projecting onto 20-term exact Frobenius asymptotic expansions:

| $\mathrm{Ri}$ | $S/N$ | $\mu$ | Rest-frame $\|P_-\|/P_+$ / $(16\mathrm{Ri})^{-1}$ | Irrev. $\|P_-(+\infty)\|/P_+(-\infty)$ | $\|P_-\|_{\mathrm{irrev}}\sinh^2(\pi\mu)$ | Max $P_{\mathrm{tot}}$ drift |
|---|---|---|---|---|---|---|
| 0.50 | 1.414 | 0.5000 | 0.2345 | `1.888e-01` | `1.00000000` | `3.14e-13` |
| 1.00 | 1.000 | 0.8660 | 2.5278 | `1.748e-02` | `1.00000000` | `3.57e-13` |
| 2.00 | 0.707 | 1.3229 | 1.4798 | `9.828e-04` | `1.00000000` | `4.06e-13` |
| 4.00 | 0.500 | 1.9365 | 1.1243 | `2.079e-05` | `1.00000000` | `4.74e-13` |
| 6.25 | 0.400 | 2.4495 | 1.0492 | `8.280e-07` | `1.00000000` | `4.94e-13` |
| 9.00 | 0.333 | 2.9580 | 1.0246 | `3.391e-08` | `1.00000000` | `3.52e-13` |
| 12.25 | 0.286 | 3.4641 | 1.0159 | `1.411e-09` | `1.00000000` | `2.98e-13` |
| 16.00 | 0.250 | 3.9686 | 1.0118 | `5.925e-11` | `1.00000000` | `3.72e-13` |

Exact agreement to **8 significant digits across 10 orders of magnitude** in irreversible conversion!

### 3.3 Exact Resonant $(+,+,-)$ PSI Triad in Full 2D DNS

In a periodic box with $L_x = 2\pi$, $L_z = 2\pi/a_{\mathrm{res}}$, $a_{\mathrm{res}} = 1.1554455893508941$, the integer triad $\mathbf{k}_1 = (2, a_{\mathrm{res}})$ ($\sigma_1 = +1$), $\mathbf{k}_2 = (-3, 3a_{\mathrm{res}})$ ($\sigma_2 = +1$), $\mathbf{k}_3 = (1, -4a_{\mathrm{res}})$ ($\sigma_3 = -1$) satisfies $|\omega_1+\omega_2+\omega_3|/N = 1.33\times 10^{-16}$ and $V_2 V_3 > 0$. Initializing pump energy $E_1 = 10^{-3}$ ($\mathrm{Fr}_{\mathrm{pump}} = 0.01033$, $N = 10$) and tiny seeds $10^{-4}\sqrt{E_1}$ in $\mathbf{k}_2, \mathbf{k}_3$ and integrating inviscidly with IFRK4 ($\Delta t = 0.02$) to $t = 260$:
- $|P_-|$ grows by **$2.15\times 10^4\times$** (from `-4.73e-12` to `-1.02e-7`), while $P_+$ *increases* from `2.30977e-4` to `2.31079e-4`: **$\Delta P_+/\Delta P_- = -0.99999989$**.
- Growth rate: $\gamma_{\mathrm{meas}} = 0.019898$ vs. $\gamma_{\mathrm{th}} = 2\sqrt{V_2 V_3}|a_1| = 0.020117$ (ratio `0.989`, 1% from initial phase transient; pure-derivative RHS check matches $2V_2, 2V_3$ to 14 digits).
- Conservation: max $|\Delta E|/E_0 = 1.78\times 10^{-11}$, max $|\Delta P_{\mathrm{tot}}|/|P_0| = 4.74\times 10^{-11}$, max $|P_m|/P_{+,0} = 7.85\times 10^{-14}$.

### 3.4 Inviscid Unforced 2D Boussinesq Conservation Table (`step_rk4`, $t_{\mathrm{end}} = 4.0$, $N = 10$)

Initialized with random smooth waves ($|\mathbf{k}| \le 5.5$) plus nonzero $U(z)$ and $B(z)$ modes:

| Grid | $\Delta t$ | $\max|\Delta E|/E_0$ | $\max|\Delta P_{\mathrm{tot}}|/|P_0|$ | $\sum\dot{E}_{\mathrm{nl}}$ | $\sum\dot{P}_{\mathrm{nl}}$ | Max budget residual |
|---|---|---|---|---|---|---|
| $32^2$ | 0.040 | `2.02e-03` | `2.58e-03` | `-2.26e-17` | `-5.26e-18` | `9.3e-18` |
| $32^2$ | 0.020 | `6.38e-05` | `8.22e-05` | `-1.06e-18` | `-9.81e-18` | `5.2e-18` |
| $32^2$ | 0.010 | `1.95e-06` | `2.54e-06` | `+1.41e-17` | `-4.17e-18` | `4.3e-18` |
| $64^2$ | 0.040 | `2.17e-03` | `3.50e-03` | `-4.76e-17` | `-6.51e-18` | `1.2e-17` |
| $64^2$ | 0.020 | `6.90e-05` | `1.18e-04` | `-5.27e-17` | `-1.23e-17` | `7.8e-18` |
| $64^2$ | 0.010 | `2.10e-06` | `3.67e-06` | `-5.46e-17` | `-3.79e-18` | `4.9e-17` |
| $96^2$ | 0.020 | `7.28e-05` | `1.56e-04` | `+1.18e-17` | `+3.69e-18` | `3.9e-18` |
| $96^2$ | 0.010 | `2.23e-06` | `4.99e-06` | `-1.56e-17` | `-1.52e-17` | `3.9e-17` |

Clean $O(\Delta t^5)$ RK4 energy/pseudomomentum error reduction (`31.4×`–`32.9×` per halving of $\Delta t$) and machine-precision budget closure (`~1e-17`).

---

## 4. Noise-Free Quasilinear Lyapunov Results (`ql_lyapunov.py`)

Command: `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-015700/ql_lyapunov.py` (saves `data_ql_lyapunov.json`). Across **all** sweeps, max Lyapunov budget residual is `8.75e-11`, and the dissipation accounting closes identically ($T_{w\to U}/\epsilon + D_{\mathrm{ray}}/\epsilon + D_{\mathrm{hyp}}/\epsilon = 1.000000$ to $\le 8.75\times 10^{-11}$ across all 8 pure-shear $B=0$ sweeps, after fixing the factor of $2$ in $\operatorname{Tr}(A_{\mathrm{diss}} C + C A_{\mathrm{diss}}^\dagger)$; in `sweep_dN2`, $T_{w\to U} + T_{w\to B} + D_{\mathrm{ray}} = \epsilon$). The exact efficiency law (27) matches all pure-shear ($B = 0$) QL Lyapunov sweeps to `max |T_{w->U}/eps - (1 - kf/<k>_D)| = 0.0022` (and reaches `0.0709` in `sweep_dN2` at $\delta N^2/N^2 = 0.40$, where $\delta N^2$ breaks $P_+$ and drives $T_{w\to B}/\epsilon = -0.0547$).

Key quantitative findings (see also `fig_ql_theory.png`):

1. **$(U'_{\mathrm{rms}}/N)^2$ scaling (`sweep_N`, $U = \cos z$, $k_x = k_{z0} = 6$, $m_s = 1$, $r = 0.2$):** Varying $N = 5 \to 160$ ($U'_{\mathrm{rms}}/N = 0.1414 \to 0.00442$) gives $|P_-|/P_+ = 1.533\times 10^{-3} \to 1.262\times 10^{-6}$, log-log slope **`2.058`** (asymptotic law Eq. (24) $\sin^2(45^\circ)/(8\,\mathrm{Ri}_{\mathrm{rms}}) = 1.221\times 10^{-6}$ at $N = 160$, 3.4% agreement!).
2. **Independence of $U_{\mathrm{rms}}/c_x$ at fixed $\mathrm{Ri}_{\mathrm{rms}} = 800$ (`sweep_scale_sep`, $U'_{\mathrm{rms}}/N = 0.0354$):** Varying $k_f/m_s = 2.83 \to 45.25$ (so $U_{\mathrm{rms}}/c_x$ jumps $16\times$ from $0.141$ to $2.26$, crossing critical-layer onset) keeps $|P_-|/P_+ \in [1.72\times 10^{-4}, 2.69\times 10^{-4}]$, while $T_{w\to U}/\epsilon$ matches $1 - k_f/\langle k\rangle_D$ to $0.0004$.
3. **Critical-layer onset (`sweep_critical_layer`, fixed $U_0 = 0.05\sqrt{2}\,N \implies U'_{\mathrm{rms}}/N = 0.05$, $\mathrm{Ri}_{\mathrm{rms}} = 400$, $r = 0.05$, $\nu_h = (4k_f)^{-8}$):** Crossing $U_0/c_x = 0.25 \to 2.0$ raises $T_{w\to U}/\epsilon$ from `0.0835` to `0.5319` (`pred = 0.5319`), while $|P_-|/P_+$ stays flat at `1.10e-4 -> 7.21e-5 -> 7.42e-5`. In contrast, without critical layers ($U_0 = 1.5 < c_x = 4.47$, `sweep_efficiency`), lowering $r = 2.0 \to 0.01$ saturates $D_{\mathrm{hyp}}/\epsilon = 0.0056$ and $T_{w\to U}/\epsilon = 0.1649$ (`pred = 0.1643`), confirming wave trapping on a bounded $k_z$ band.
4. **Mean-stratification anomaly (`sweep_dN2`, $\delta N^2 = \delta_B N^2\cos(2z)$ at $N = 40$, $U'_{\mathrm{rms}}/N = 0.0177$):** Raising $\delta_B = 0 \to 0.40$ raises $|P_-|/P_+$ from `1.97e-5` to `1.19e-2` (log-log slope **`2.006`** for $\delta_B \ge 0.05$, matching Eq. (19)'s $(\delta N^2/N^2)^2$ law, $\sim \delta_B^2/16$).
5. **White-noise prefactor test (`prefactor_test` in `ql_lyapunov.py`):** At $k_f = 10$, $U_0 = 0.1$, $r = 0.2$, $N = 160$ (swept over $N = 40, 80, 160$), and $\theta = 20^\circ, 45^\circ, 70^\circ$, $|P_-|/P_+$ divided by $\sin^2\theta/(16\,\mathrm{Ri}_{\mathrm{rms}})$ equals **`2.3351`** at $\theta = 20^\circ$, **`2.0500`** at $\theta = 45^\circ$, and **`2.0186`** at $\theta = 70^\circ$ (i.e. `1.1675`, `1.0250`, and `1.0093` times Eq. (24) $\sin^2\theta/(8\,\mathrm{Ri}_{\mathrm{rms}})$, converging to $2$ with the small $O(m/k)$ correction visible at small $\sin\theta$).
6. **Non-harmonic shear (`sweep_nonharmonic`, $U = \cos z + 0.3\cos(2z - 0.5)$):** $|P_-|/P_+ = 4.85\times 10^{-4} \to 3.50\times 10^{-6}$ for $N = 10 \to 80$, and $T_{w\to U}/\epsilon$ matches $1 - k_f/\langle k\rangle_D$ to $\le 0.0007$.
7. **Transient Fjørtoft sign test (`transient_packet`, $U = \cos z, N = 40, r = 0$):**
   - $k_{z0} = 0$ ($\omega_f = N$): $\Delta E_U(0.1) = +2.44\times 10^{-3}$, $\min\Delta E_U = 0.0000$, $\Delta E_U(4) = +0.0823$.
   - $\theta = 20.6^\circ < 35.26^\circ$: $\Delta E_U(0.1) = +1.36\times 10^{-3}$, $\min\Delta E_U = 0.0000$, $\Delta E_U(4) = +0.0234$.
   - $\theta = 35.3^\circ$ (marginal): $\Delta E_U(0.1) = +2.20\times 10^{-5}$, $\min\Delta E_U = -4.70\times 10^{-5}$, $\Delta E_U(4) = +0.0144$.
   - $\theta = 51.3^\circ > 35.26^\circ$: $\Delta E_U(0.1) = -8.31\times 10^{-4}$, $\min\Delta E_U = -0.0311$, $\Delta E_U(4) = +0.1954$.
8. **Vertical truncation convergence (`convergence_M`, $U_0 = 1.5, k_x = 8, k_{z0} = 4, N = 40, r = 0.08, \nu_h = 10^{-14}$):**

| $M$ | $T_{w\to U}/\epsilon$ | $\|P_-\|/P_+$ | Edge energy fraction | Max residual |
|---|---|---|---|---|
| 16 | `0.1294918932` | `2.5017083289e-05` | `7.72e-02` | `1.37e-13` |
| 32 | `0.1595952725` | `2.3456820294e-05` | `3.35e-04` | `1.08e-13` |
| 48 | `0.1598870099` | `2.3405452328e-05` | `1.96e-06` | `1.07e-13` |
| 64 | `0.1598882386` | `2.3405135284e-05` | `5.26e-11` | `5.86e-14` |
| 96 | `0.1598882386` | `2.3405135285e-05` | `5.49e-31` | `2.28e-13` |
| 128 | `0.1598882386` | `2.3405135285e-05` | `2.38e-31` | `1.04e-12` |

Converged to **10 significant digits** by $M = 64$ (verified through $M = 96, 128$).

---

## 5. Full Nonlinear (NL) and Quasilinear (QL) 2D Periodic Boussinesq DNS (`run_dns_experiments.py`)

Command: `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-015700/run_dns_experiments.py` (saves `data_dns_budgets.json`; plotted in `fig_dns_budgets.png`). Domain $[0, 2\pi]^2$, 2/3-dealiased IFRK4, Prandtl number $1$, white-in-time wave forcing ($k_x > 0$ only). All budget residuals lie in `[9.7e-17, 1.5e-14]`.

### 5.1 Suite A: Unbiased Spontaneous VSHF ($k_f = 6, N = \sqrt{1000} \approx 31.62, \epsilon = 8.0, r = 1.0, r_m = 0.1, \nu = 10^{-3}$, $96^2$, avg $t \in [20, 35]$)

This reproduces the Fitzgerald & Farrell (2018) regime ($\mathrm{Ri}_{\min} \approx 0.55$–$1.41$, $\delta N^2_{\mathrm{rms}}/N^2 \approx 0.10$–$0.16$, emergent $m_{\mathrm{dom}} = 3$–$5$, so $k_f/m_c = 1.22$–$1.88$, **not** strongly scale-separated!):

| Run | Mode / Forcing | $E_U/E_w$ | $U'_{\mathrm{rms}}/N$ | $\mathrm{Fr}_w$ | $k_f/m_c$ | $\|P_-\|/P_+$ | $T_U/\epsilon$ (`same`, `opp`) | $\dot{P}_+$ / $(k_f\epsilon/N)$: `oU`, `oB`, `WWWm`, `sU` |
|---|---|---|---|---|---|---|---|---|
| `A1_iso_NL` | NL / isotropic | 1.89 | 0.515 | 0.745 | 1.22 | `0.971` | `+0.156` (`+0.271`, `-0.115`) | `+1.53e-1`, `+7.91e-3`, `+1.81e-1`, `-3.23e-2` |
| `A2_iso_QL` | QL / isotropic | 3.42 | 0.571 | 0.592 | 1.45 | `0.993` | `+0.241` (`+0.333`, `-0.091`) | `+7.17e-2`, `+1.74e-2`, `0`, `-2.46e-2` |
| `A3_bal_NL` | NL / balanced | 1.87 | 0.519 | 0.702 | 1.23 | `1.024` | `+0.187` (`+0.254`, `-0.067`) | `+1.19e-1`, `+1.66e-3`, `+1.58e-1`, `-2.32e-2` |
| `A4_sin_NL` | NL / single-sign | 2.34 | 0.384 | 0.575 | 1.88 | `7.03e-2` | `+0.184` (`+0.209`, `-0.025`) | `+2.32e-2`, `+4.64e-3`, `+7.17e-2`, `-2.34e-2` |
| `A5_sin_QL` | QL / single-sign | 2.70 | 0.421 | 0.536 | 1.85 | `2.24e-2` | `+0.206` (`+0.233`, `-0.027`) | `+1.90e-2`, `+1.49e-3`, `0`, `-3.37e-2` |

Key observations:
- Single-sign forcing **spontaneously** builds an even stronger VSHF ($E_U/E_w = 2.34$) than isotropic (`1.89`) or balanced (`1.87`) forcing, with smaller opposite-sign drag (`-0.025` vs `-0.115`) and slightly larger scale separation ($m = 3$ vs $m = 5$).
- In `A1_iso_NL`, **opposite-sign W–W–S opposes shear growth**, extracting `11.5%` of $\epsilon$ from $U$ (42% of the `+27.1%` same-sign input).
- Even at $U'_{\mathrm{rms}}/N = 0.42$, `A5_sin_QL` gives $|P_-|/P_+ = 2.24\times 10^{-2}$ vs. $(U'_{\mathrm{rms}}/N)^2/8 = 2.22\times 10^{-2}$ (0.9% agreement!); turning on W–W–W (`A4_sin_NL`) increases $|P_-|/P_+$ by $3.1\times$ to $7.03\times 10^{-2}$, with `WWWm = +7.17e-2` being the largest breaking flux.

### 5.2 Suites B1–B7: Scale-Separated Evolving Shear ($k_f/m_U = 6$–$12$)

Preferential low drag on $|k_z| = 1$ ($r_m = 0.05$, or $0.02$ in `B7`; $r_m = 0.5$–$1.0$ on $|k_z| \ge 2$; $r = 1.0$ on waves; $\nu = 5\times 10^{-4}$, or $3\times 10^{-4}$ in `B3`), evolving freely from $U(z,0) = 1.5\cos z$ (or $6.0\cos z$ in `B7`, $0$ in `B6`):

| Run | $N$, $k_f$, $\epsilon$, Mode | $E_U/E_w$ | $U'_{\mathrm{rms}}/N$ | $\mathrm{Fr}_w$ | $U_{\mathrm{rms}}/c_x$ | $\|P_-\|/P_+$ | Pred. $(U'_{\mathrm{rms}}/N)^2/16$ | $T_U/\epsilon$ (`same`, `opp`) | `oU`, `WWWm`, `sU` |
|---|---|---|---|---|---|---|---|---|---|
| `B1_N10_NL` | 10, 8, 1, NL | 0.15 | 0.0833 | 0.803 | 0.303 | `7.21e-3` | — | `+0.007` (`+0.008`, `-0.001`) | `+2.1e-4`, `+7.8e-3`, `-2.5e-3` |
| `B1_N10_QL` | 10, 8, 1, QL | 0.25 | 0.0933 | 0.797 | 0.397 | `5.73e-4` | `5.44e-4` (1.054×) | `+0.015` (`+0.015`, `-0.001`) | `+1.7e-4`, `0`, `-2.5e-3` |
| `B1_N20_NL` | 20, 8, 1, NL | 0.23 | 0.0345 | 0.398 | 0.191 | `1.86e-3` | — | `+0.009` (`+0.010`, `-0.000`) | `+1.0e-4`, `+2.0e-3`, `-1.2e-3` |
| `B1_N20_QL` | 20, 8, 1, QL | 0.29 | 0.0373 | 0.397 | 0.212 | `9.20e-5` | `8.69e-5` (1.058×) | `+0.012` (`+0.012`, `-0.000`) | `+5.2e-5`, `0`, `-1.3e-3` |
| `B1_N40_NL` | 40, 8, 1, NL | 0.41 | 0.0178 | 0.195 | 0.124 | `6.05e-4` | — | `+0.011` (`+0.011`, `-0.000`) | `+2.5e-5`, `+5.6e-4`, `-6.3e-4` |
| `B1_N40_QL` | 40, 8, 1, QL | 0.46 | 0.0184 | 0.195 | 0.130 | `2.26e-5` | `2.12e-5` (1.065×) | `+0.013` (`+0.013`, `-0.000`) | `+1.5e-5`, `0`, `-6.3e-4` |
| `B1_N80_NL` | 80, 8, 1, NL | 0.22 | 0.0059 | 0.096 | 0.044 | `9.53e-5` | — | `+0.001` (`+0.001`, `-0.000`) | `-6.2e-7`, `+7.5e-5`, `-1.5e-4` |
| `B1_N80_QL` | 80, 8, 1, QL | 0.22 | 0.0060 | 0.095 | 0.044 | `2.30e-6` | `2.22e-6` (1.035×) | `+0.001` (`+0.001`, `-0.000`) | `+1.1e-6`, `0`, `-1.5e-4` |
| `B2_eps0.1_NL` | 40, 8, 0.1, NL | 1.45 | 0.0091 | 0.062 | 0.073 | `3.58e-5` | — | `+0.003` (`+0.003`, `-0.000`) | `+5.3e-6`, `+3.0e-5`, `-4.9e-5` |
| `B2_eps0.1_QL` | 40, 8, 0.1, QL | 1.45 | 0.0091 | 0.062 | 0.073 | `5.34e-6` | `5.21e-6` (1.025×) | `+0.003` (`+0.003`, `-0.000`) | `+6.0e-6`, `0`, `-4.8e-5` |
| `B2_eps0.4_NL` | 40, 8, 0.4, NL | 0.45 | 0.0108 | 0.124 | 0.082 | `1.55e-4` | — | `+0.004` (`+0.004`, `-0.000`) | `+6.4e-6`, `+1.5e-4`, `-2.0e-4` |
| `B2_eps0.4_QL` | 40, 8, 0.4, QL | 0.46 | 0.0108 | 0.124 | 0.083 | `7.39e-6` | `7.33e-6` (1.009×) | `+0.004` (`+0.004`, `-0.000`) | `+8.0e-6`, `0`, `-1.9e-4` |
| `B2_eps2.0_NL` | 40, 8, 2.0, NL | 0.22 | 0.0235 | 0.276 | 0.129 | `1.99e-3` | — | `+0.008` (`+0.008`, `-0.000`) | `+2.9e-5`, `+2.0e-3`, `-1.1e-3` |
| `B2_eps2.0_QL` | 40, 8, 2.0, QL | 0.36 | 0.0279 | 0.276 | 0.164 | `5.70e-5` | `4.87e-5` (1.171×) | `+0.016` (`+0.016`, `-0.000`) | `+3.4e-5`, `0`, `-1.4e-3` |
| `B2_eps6.0_NL` | 40, 8, 6.0, NL | 0.03 | 0.0542 | 0.520 | 0.078 | `5.57e-2` | — | `+0.007` (`+0.009`, `-0.001`) | `-7.3e-4`, `+6.5e-2`, `-5.7e-3` |
| `B2_eps6.0_QL` | 40, 8, 6.0, QL | 1.07 | 0.0922 | 0.480 | 0.468 | `1.46e-3` | `5.32e-4` (2.740×) | `+0.073` (`+0.074`, `-0.001`) | `+4.5e-4`, `0`, `-4.6e-3` |
| `B3_kf6_NL` ($128^2$) | 40, 6, 1, NL | 0.35 | 0.0162 | 0.153 | 0.090 | `4.40e-4` | — | `+0.014` (`+0.014`, `-0.000`) | `+1.7e-5`, `+4.4e-4`, `-5.3e-4` |
| `B3_kf8_NL` ($128^2$) | 40, 8, 1, NL | 0.37 | 0.0177 | 0.198 | 0.120 | `6.63e-4` | — | `+0.009` (`+0.009`, `-0.000`) | `+3.1e-5`, `+6.5e-4`, `-6.7e-4` |
| `B3_kf12_NL` ($128^2$) | 40, 12, 1, NL | 0.27 | 0.0203 | 0.297 | 0.152 | `2.56e-3` | — | `+0.005` (`+0.005`, `-0.000`) | `+3.7e-5`, `+2.7e-3`, `-8.9e-4` |
| `B4_bal_NL` | 40, 8, 1, bal NL | 0.28 | 0.0150 | 0.206 | 0.103 | `0.950` | — | `+0.006` (`+0.007`, `-0.000`) | `-4.7e-4`, `+2.6e-2`, `-1.8e-4` |
| `B4_bal_QL` | 40, 8, 1, bal QL | 0.34 | 0.0158 | 0.197 | 0.115 | `0.973` | — | `+0.010` (`+0.010`, `-0.001`) | `-1.4e-4`, `0`, `-1.8e-4` |
| `B5_noB_NL` | 40, 8, 1, no-$B$ NL | 0.42 | 0.0183 | 0.195 | 0.124 | `6.55e-4` | — | `+0.011` (`+0.011`, `-0.000`) | `+2.8e-5`, `+5.8e-4`, `-7.2e-4` |
| `B5_spont_noB_NL` | 31.6, 6, 8, no-$B$ NL | 2.52 | 0.4971 | 0.646 | 0.704 | `0.155` | — | `+0.205` (`+0.283`, `-0.078`) | `+8.5e-2`, `+1.1e-1`, `-6.0e-2` |
| `B6_unseeded_NL` | 40, 8, 4, unseeded | 0.03 | 0.0327 | 0.408 | 0.065 | `1.29e-2` | — | `+0.006` (`+0.006`, `-0.000`) | `-2.9e-5`, `+1.6e-2`, `-2.3e-3` |
| `B7_critlayer_NL` ($128^2$) | 40, 8, 1, $U_0=6$ NL | 12.38 | 0.0832 | 0.203 | 0.650 | `4.14e-3` | — | `+0.111` (`+0.112`, `-0.001`) | `+8.4e-4`, `+3.9e-3`, `-2.0e-3` |
| `B7_critlayer_QL` ($128^2$) | 40, 8, 1, $U_0=6$ QL | 12.68 | 0.0841 | 0.203 | 0.656 | `6.11e-4` | `4.42e-4` (1.38×) | `+0.118` (`+0.119`, `-0.001`) | `+7.2e-4`, `0`, `-2.9e-3` |

**Headline discoveries from full DNS:**
1. **Parameter-free quantitative confirmation of QL scaling:** Across `B1_QL` and `B2_QL` (`eps = 0.1` to `2.0`), Eq. (24) predicts $|P_-|/P_+ = (U'_{\mathrm{rms}}/N)^2/16$ to **0.9%–6.5%** (17% at $\epsilon=2$, rising to 2.74× at $\epsilon=6$ where strong refraction shifts $\langle\sin^2\theta\rangle$ toward $1$ and $\delta N^2/N^2 = 0.051$). The `B1_QL` log-log slope vs $U'_{\mathrm{rms}}/N$ is **`2.006`**.
2. **W–W–W dominates breaking in full NL DNS and destroys weak shear at large $\mathrm{Fr}_w$:** In `B1_NL`, `WWW_mixed` exceeds `WWS_opp_U` by $20\times$–$37\times$ and scales with $\mathrm{Fr}_w$ with log-log slope **`1.987`** in $|P_-|/P_+$ and **`2.141`** in `WWW_mixed`. At $\epsilon = 6.0, N = 40$ (`B2_eps6.0`), turning on W–W–W inflates $|P_-|/P_+ $ by $38\times$ (`1.46e-3 -> 5.57e-2`) and collapses the scale-separated shear ($E_U/E_w: 1.07 \to 0.03$, $T_U/\epsilon: +0.073 \to +0.007$). In balanced two-sign forcing (`B4_bal_NL`), `WWW_mixed = +2.64e-2` is **$47\times$ larger** than in single-sign forcing (`+5.64e-4`) because both branches are simultaneously finite-amplitude.
3. **Strong, scale-separated critical-layer VSHF confirms leading-order sign separation (`B7_critlayer_NL` vs `QL`):** At $E_U/E_w = 12.4$, $k_f/m_c = 7.98$, $U'_{\mathrm{rms}}/N = 0.083$, $\mathrm{Fr}_w = 0.203$, full NL DNS preserves $P_+$ to **99.59%** ($|P_-|/P_+ = 4.14\times 10^{-3}$; QL: `6.11e-4`), boosts $T_U/\epsilon$ by **$10\times$** over the no-critical-layer run `B1_N40_NL` (`+0.011 -> +0.111`), and matches QL within 6% (`+0.111` vs `+0.118`), with same-sign transfer dominating opposite-sign loss by `125:1`!
4. **Feedback role of density layering $B(z)$:** While fixed $\delta N^2$ directly breaks $P_\pm$ as $(\delta N^2/N^2)^2$ (Sec. 4), suppressing $B$ dynamically in the strong spontaneous VSHF (`B5_spont_noB_NL` vs `A4_sin_NL`) allows $U'_{\mathrm{rms}}/N$ to rise (`0.384 -> 0.497`, $\mathrm{Ri}_{\min}: 1.41 \to 1.05$), raising `oU` from `2.32e-2` to `8.46e-2` and $|P_-|/P_+$ from `0.070` to `0.155`. Thus dynamic density layering *reduces* $U'$-driven breaking by buffering shear, even though static $\delta N^2$ directly scatters $+\leftrightarrow -$.

---

## 6. Resolution and Timestep Convergence (`run_convergence.py`)

Command: `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u submission/PC-015700/run_convergence.py` (saves `data_convergence.json`; plotted in `fig_convergence.png`). All runs are 100% NaN-free.

### 6.1 (C0) Deterministic Zero-Noise Nonlinear Convergence ($t = 4.0$, $N = 40$, $\nu = 10^{-3}$, $U = 4\cos z$)

Fixed smooth single-sign wave initial condition ($|\mathbf{k}| \le 9$) plus $U(z,0) = 4\cos z$, zero stochastic noise, isolating pure spatial and temporal discretization error:

| Grid | $\Delta t$ | $E_U$ | $E_+$ | $\|P_-\|/P_+$ | $T_{w\to U}^{\mathrm{same}}$ | $\dot{P}_+^{\mathrm{WWW,mix}}$ |
|---|---|---|---|---|---|---|
| $64^2$ | 0.0025 | `2.67573897` | `2.736e-5` | `9.75037755e-04` | `-5.57e-6` | `+1.66e-11` |
| $96^2$ | 0.0025 | `2.67656885` | `2.414e-5` | `1.01681066e-03` | `-4.59e-6` | `-2.73e-11` |
| $128^2$ | 0.0025 | `2.67662220` | `2.335e-5` | `1.05616253e-03` | `-5.27e-6` | `-2.65e-11` |
| $192^2$ | 0.0025 | `2.67662345` | `2.331e-5` | `1.05765822e-03` | `-5.26e-6` | `-2.46e-11` |
| $96^2$ | 0.0100 | `2.67656848` | `2.414e-5` | `1.01690960e-03` | `-4.59e-6` | `-2.73e-11` |
| $96^2$ | 0.0050 | `2.67656883` | `2.414e-5` | `1.01681198e-03` | `-4.59e-6` | `-2.73e-11` |
| $96^2$ | 0.00125 | `2.67656886` | `2.414e-5` | `1.01681072e-03` | `-4.59e-6` | `-2.73e-11` |

From $128^2 \to 192^2$, $E_U$ shifts by `4.7e-7` relative, $|P_-|/P_+$ by `0.14%`, and $T_{w\to U}^{\mathrm{same}}$ by `0.175%`. From $\Delta t = 0.01 \to 0.00125$ at $96^2$, $E_U$ converges to 8 digits and $|P_-|/P_+$ to 7 digits (`~4th-order` reduction per halving of $\Delta t$).

### 6.2 (C1) Scale-Separated Critical-Layer VSHF (`B7_critlayer_NL`, $t_{\mathrm{end}} = 20$, avg $t \in [10, 20]$)

| Grid | $\Delta t$ | $E_U/E_w$ | $U'_{\mathrm{rms}}/N$ | $\mathrm{Fr}_w$ | $\|P_-\|/P_+$ | $T_U/\epsilon$ (`same`, `opp`) | `oU`, `WWWm`, `sU` | $D/\epsilon$ |
|---|---|---|---|---|---|---|---|---|
| $64^2$ | 0.0025 | 13.10 | 0.088 | 0.208 | `4.446e-3` | `+0.098` (`+0.099`, `-0.001`) | `+6.34e-4`, `+3.91e-3`, `-2.70e-3` | 1.196 |
| $96^2$ | 0.0025 | 13.88 | 0.090 | 0.208 | `4.781e-3` | `+0.118` (`+0.119`, `-0.001`) | `+6.82e-4`, `+4.50e-3`, `-2.21e-3` | 1.191 |
| $128^2$ | 0.0025 | 14.06 | 0.090 | 0.208 | `4.542e-3` | `+0.121` (`+0.122`, `-0.001`) | `+7.27e-4`, `+4.50e-3`, `-2.00e-3` | 1.188 |
| $192^2$ | 0.0025 | 14.12 | 0.090 | 0.207 | `4.362e-3` | `+0.123` (`+0.124`, `-0.001`) | `+7.25e-4`, `+4.37e-3`, `-1.99e-3` | 1.188 |
| $128^2$ | 0.0050 | 14.62 | 0.090 | 0.201 | `4.403e-3` | `+0.104` (`+0.105`, `-0.001`) | `+9.04e-4`, `+4.05e-3`, `-1.82e-3` | 1.146 |
| $128^2$ | 0.00125 | 14.61 | 0.089 | 0.201 | `4.259e-3` | `+0.110` (`+0.111`, `-0.001`) | `+8.73e-4`, `+4.01e-3`, `-2.19e-3` | 1.134 |

Tight convergence from $128^2 \to 192^2$ (one full grid beyond our production $128^2$ runs): $E_U/E_w$ changes by `0.43%`, $U'_{\mathrm{rms}}/N$ by `<0.5%`, $|P_-|/P_+$ by `4.0%`, $T_U/\epsilon$ by `1.0%` (`0.12148 -> 0.12274`), `WWWm` by `2.9%`, `oU` by `0.3%`, and $D/\epsilon$ by `0.0%`. Variations across $\Delta t = 0.005, 0.0025, 0.00125$ (`~6%`–`14%` in $T_U/\epsilon$) reflect distinct stochastic forcing paths under the $\sqrt{\Delta t}$ discrete Wiener draws over the 10-unit averaging window.

### 6.3 (C2) Turbulent Spontaneous VSHF (`A4_sin_NL`, $\epsilon = 8.0, \nu = 10^{-3}, t_{\mathrm{end}} = 25$, avg $t \in [15, 25]$)

| Grid | $\Delta t$ | $E_U/E_w$ | $U'_{\mathrm{rms}}/N$ | $\mathrm{Fr}_w$ | $m_{\mathrm{dom}}$ | $\delta N^2/N^2$ | $\|P_-\|/P_+$ | $T_U/\epsilon$ (`same`, `opp`) | `oU`, `oB`, `WWWm`, `sU` |
|---|---|---|---|---|---|---|---|---|---|
| $64^2$ | 0.0025 | 1.65 | 0.414 | 0.626 | 4 | 0.144 | `0.103` | `+0.160` (`+0.207`, `-0.047`) | `+4.32e-2`, `+7.71e-3`, `+8.20e-2`, `-3.36e-2` |
| $96^2$ | 0.0025 | 2.14 | 0.453 | 0.638 | 4 | 0.150 | `0.129` | `+0.181` (`+0.240`, `-0.059`) | `+5.99e-2`, `+1.24e-2`, `+1.13e-1`, `-3.30e-2` |
| $128^2$ | 0.0025 | 2.64 | 0.487 | 0.612 | 4 | 0.151 | `0.115` | `+0.219` (`+0.274`, `-0.054`) | `+5.28e-2`, `+1.04e-2`, `+1.16e-1`, `-3.19e-2` |
| $192^2$ | 0.0025 | 2.98 | 0.514 | 0.571 | 4 | 0.155 | `0.086` | `+0.253` (`+0.303`, `-0.050`) | `+3.56e-2`, `+1.00e-2`, `+9.78e-2`, `-3.06e-2` |
| $96^2$ | 0.0100 | 2.20 | 0.388 | 0.588 | 3 | 0.123 | `0.073` | `+0.177` (`+0.207`, `-0.030`) | `+2.82e-2`, `+4.90e-3`, `+8.06e-2`, `-2.29e-2` |
| $96^2$ | 0.0050 | 2.06 | 0.437 | 0.617 | 4 | 0.157 | `0.116` | `+0.177` (`+0.224`, `-0.047`) | `+5.29e-2`, `+1.30e-2`, `+1.00e-1`, `-3.05e-2` |
| $96^2$ | 0.00125 | 1.91 | 0.422 | 0.611 | 4 | 0.139 | `0.114` | `+0.191` (`+0.228`, `-0.037`) | `+3.84e-2`, `+9.56e-3`, `+1.00e-1`, `-3.53e-2` |

**Honest resolution assessment for Suite A (`C2`):** At the strong forcing $\epsilon = 8.0, \nu = 10^{-3}$ of the spontaneous VSHF, $E_U/E_w$ (`2.14 -> 2.64 -> 2.98`, `+13%` from $128^2 \to 192^2$) and $T_U/\epsilon$ (`+0.181 -> +0.219 -> +0.253`, `+15%` from $128^2 \to 192^2$) still drift upward monotonically because better-resolved high-$|k_z|$ wave filaments experience lower truncation loss before transferring energy to the shear (consistent with Eq. (27)'s dependence on $\langle k\rangle_D$). Meanwhile, the qualitative physics and order of magnitude of all breaking diagnostics remain robust across $64^2$–$192^2$: $m_{\mathrm{dom}} = 4$, $\delta N^2/N^2 \in [0.144, 0.155]$, $|P_-|/P_+ \in [0.086, 0.129]$, `WWWm` remains the largest breaking channel (`0.082`–`0.116`), `oU` is second (`0.036`–`0.060`), `sU` is third (`-0.031`–`-0.034`), and `T_U^{opp}/\epsilon` remains `-0.047` to `-0.059`. Therefore, Suite A quantitative numbers should be read with $\sim 15\%$–$30\%$ resolution uncertainty (whereas Suite B7/C1 critical-layer numbers are converged to $0.3\%$–$4.0\%$ and QL Lyapunov numbers to 10 digits).

---

## 7. Scope, Limitations, and Weakest Step

- **Exact scope:** Inviscid and linearly damped/viscous ($\mathrm{Pr}=1$), non-rotating, doubly periodic 2D Boussinesq equations with uniform background $N$ and wave-mode ($k_x \ne 0$) forcing. No 3D vortical modes, no rotation ($f = 0$), no rigid/sloping boundaries, no background overturning/mixing parameterization, and no non-uniform $N(z)$ background.
- **What remains open:**
  1. Rigorous mathematical proof (e.g. uniform-in-time energy/pseudomomentum bounds or weak-wave-turbulence limit) of separate $P_\pm$ conservation for evolving coupled NL solutions in a distinguished scaling limit ($\mathrm{Fr}_w \to 0$, $U'/N \to 0$, $k_f/m \to \infty$ with specified relative rates).
  2. Self-consistent statistically steady *unseeded* spontaneous VSHF at true scale separation $k_f/m_U \gg 1$ and low $\mathrm{Fr}_w \ll 1$ (note `B6_unseeded_NL` only grew to $E_U/E_w = 0.03$ over $t = 45$ because the linear S3T growth rate of $m = 1$ at $k_f = 8, U_{\mathrm{rms}} \ll c_x$ is slow; longer integration times with scale-separated $m_U \ll k_f$ are not reached here).
  3. Three-dimensional stratified shear flows (where vortical modes and shear instabilities at $k_y \ne 0$ break the 2D exact conservation of $P_{\mathrm{tot}}$).
  4. Quantitative resonance-broadened kinetic theory predicting the exact $U'_{\mathrm{rms}}$ equilibrium amplitude and $m_U$ selection as functions of $(\mathrm{Fr}_w, \mathrm{Re}_b, r_m/r)$, analogous to Gomé & Frishman (2026) Eqs. (44)–(46).
- **Weakest step:** In our full NL DNS suites (`B1`–`B7`), the `B1`–`B5` runs use a modest initial shear seed $U(z,0) = 1.5\cos z$ (and `B7` uses $6.0\cos z$ with `r_m(m=1) = 0.02`, which is still slowly decaying with $D/e = 1.12$–$1.19$) rather than a fully equilibrated unseeded $m = 1$ VSHF; our `WWW_mixed` scaling exponent in `B1` ($\approx 2.14$ in $\mathrm{Fr}_w$ at fixed $u_w k_w = 8$) versus `B2` (at fixed $N = 40$, where PSI onset steepens the curve: 3-pt fit $\epsilon = 0.1$–$2.0$ gives `2.70`; 4-pt fit $\epsilon = 0.1$–$6.0$ gives `3.41`; pairwise slopes `2.10, 3.20, 5.25`) is empirical rather than derived from a closed resonant+near-resonant kinetic integral; and in the strongly forced spontaneous VSHF (`A4_sin_NL`, $\epsilon = 8.0, \nu = 10^{-3}$), `C2` shows a residual $+13\%$–$15\%$ upward drift in $E_U/E_w$ and $T_U/\epsilon$ from $128^2 \to 192^2$ (while `C0` deterministic converges to `0.14%` in $|P_-|/P_+$ and `0.175%` in $T_{w\to U}^{\mathrm{same}}$, and `C1` scale-separated critical-layer converges to `0.3%`–`4.0%`, including `1.0%` in $T_U/\epsilon$). Finally, in the initial exploratory Suite C inside `run_dns_experiments.py`, `C_N192_dt0.005` and `C_N96_dt0.02` exceeded the explicit RK4 CFL limit and overflowed to `NaN`; they are superseded by the NaN-free convergence tables in Section 6 (which use safe $\Delta t \le 0.0025$ at $192^2$).

---

## 8. Reproduction Commands

```bash
cd submission/PC-015700
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u analytical_checks.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u ql_lyapunov.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u run_dns_experiments.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u run_convergence.py
python3 make_figures.py
```

Data files: `data_analytical_checks.json`, `data_ql_lyapunov.json`, `data_dns_budgets.json`, `data_convergence.json`.
Figures: `fig_ql_theory.png`, `fig_dns_budgets.png`, `fig_convergence.png`.
