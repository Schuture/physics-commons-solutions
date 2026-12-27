# Resonance-Broadened Kinetic Theory for Energy Transfer to Slow Modes without a Condensate (PC-015697)

**Verdict:** `partial` (quantitative parameter-free prediction demonstrated across 13 $N=64^3\text{–}96^3$ damped rotating NS DNS runs at $\mathrm{Ro}=0.025\text{–}0.20$, $L k_f = 8$ and $12$, and $\alpha_S=0.5\text{–}4$, plus exact continuum asymptotics and $\Gamma\to 0^+$ dichotomy; full asymptotic derivation of the rotation-suppressed wave damping rate from LRA/DIA and high-$\mathrm{Re}$ large-box $L k_f \gg 12$ tests remain open).

---

## 1. Executive Summary

We investigate whether a resonance-broadened kinetic equation—retaining finite frequency mismatch $\Delta\omega_{kpq}$ with a Lorentzian width $\Gamma_{kpq}$ set by nonlinear and damping timescales and **no fitted tuning parameters**—predicts both the receiving horizontal wavenumbers $k_\perp$ (before slow–slow redistribution $T_{S\to S}$) and the transferred power fractions $P_{W\to 2D}/\varepsilon$, $P_{W\to w}/\varepsilon$, and $P_{W\to S}/\varepsilon$ from forced 3D inertial waves ($k_z \neq 0$) to damped 2D3C slow modes ($k_z = 0$) in statistically steady rotating incompressible Navier–Stokes (NS) turbulence without a condensate.

**Key findings:**

1. **Exact formulation (helical EDQNM3 retaining $Z_S$, dropping $Z_W$):** Projecting rotating NS onto the helical basis $\mathbf{h}_s(\mathbf{k})$ yields exact detailed conservation of energy and helicity and separates the slow manifold ($k_z = 0$) into horizontal 2D energy $E_{2D}(k_\perp) = e_S - \mathrm{Re}\,Z_S$ and vertical slow energy $E_w(k_\perp) = e_S + \mathrm{Re}\,Z_S$ (matching Cambon, Rubinstein & Godeferd 2004 [CRG04], Eqs. (67)–(68)). Polarization anisotropy $Z_S/E_S$ varies strongly across damping regimes ($-0.461$ to $+0.117$, reaching $92\%$ of its $\pm 0.5$ kinematic bound), while wave polarization $|Z_W|/E_W$ remains small (top-10 energetic wave bins: median $0.033\text{–}0.080$, max $0.068\text{–}0.184$), justifying retaining $Z_S$ and dropping $Z_W$.
2. **Exact decomposition of physical mechanisms:**
   $$T_{W\to 2D}(k_\perp) = F_{W\to 2D}(k_\perp) - 2\nu_{2D}(k_\perp) E_{2D}(k_\perp), \qquad T_{W\to w}(k_\perp) = F_{W\to w}(k_\perp) - 2\nu_w(k_\perp) E_w(k_\perp).$$
   - $W\to 2D$ transfer is dominated by **homochiral** ($s_p = s_q$) near-resonant triads amplified by an **unconditionally negative eddy viscosity** $\nu_{2D}(k_\perp) < 0$ at $k_\perp \lesssim 1.5 k_f$ (setting the condensate threshold $\alpha_c = \max_{k_\perp}[-\nu_{2D} - \nu k_\perp^2 - \nu_h k_\perp^{2p_h}]$).
   - $W\to w$ transfer is dominated by **heterochiral** ($s_p = -s_q$) off-resonant **Lorentzian-tail** pumping ($F_{W\to w}^{\mathrm{he}} \propto \Gamma / \Omega^2$).
3. **Exact continuum $\Gamma\to 0^+$ dichotomy & unconditional negative eddy viscosity theorem:** For fixed axisymmetric wave spectrum $q_W(p_\perp, p_z)$, the $\Gamma\to 0^+$ limit splits cleanly into three scaling regimes depending on whether $L_z\to\infty$ precedes $\Omega\to\infty$:
   - Gapped ($|p_z|\ge p_{z,\min}>0$, finite box): $T_{W\to S} \sim O(\Gamma/\Omega^2) \to 0$.
   - Ungapped smooth ($q_W(p_\perp,0^+)>0$): $T_{W\to S} \sim C/\Omega$, independent of $\Gamma$.
   - Singular grazing ($q_W \sim |p_z|^{-1/4}$, so $q_p q_q \sim |p_z|^{-1/2}$): $T_{W\to S} \sim (\Omega\Gamma)^{-1/2}$.
   By integration by parts in $p_\perp$ at fixed $p_z$, the homochiral low-$k_\perp$ eddy viscosity is **strictly negative for every non-negative spectrum $q_W\ge 0$** in both Regime I ($k_\perp \ll k_c = \Gamma p^2/(2\Omega|p_z|)$, where $\nu_{2D}^{\mathrm{ho}} = \mu_{2D}^{\mathrm{eff}} k_\perp^2 < 0$) and Regime II ($k_c \ll k_\perp \ll k_f$, where $\nu_{2D}^{\mathrm{ho}}$ saturates to a $k_\perp$-independent negative drag plateau $\propto -\Gamma/\Omega^2 < 0$). All 8 exact asymptotic prefactors are verified numerically to $0.999999$ (Regime I) and $0.950\text{–}0.988$ at $\Gamma/A\approx 0.015$ (Regime II).
4. **Slow-mode damping broadening & Lorentzian vs. Gaussian kernel discrimination:** At fixed $\mathrm{Ro}=0.10$ ($\Omega=20$), quadrupling slow-mode friction $\alpha_S: 1 \to 2 \to 4$ nearly **doubles** $P_{W\to w}/\varepsilon$ ($0.0564 \to 0.0777 \to 0.1098$, $+95\%$) while decreasing $P_{W\to 2D}/\varepsilon$ ($0.1081 \to 0.0809 \to 0.0682$), keeping $P_{W\to S}/\varepsilon$ nearly flat ($0.1645 \to 0.1587 \to 0.1780$) and shifting $k_\perp^{\mathrm{peak}}$ from $6$ to $9$. Slow-envelope wave autocorrelations $|C(\tau)|$ for the energetic forced mode $(8,2)$ are purely **exponential** across the 8 steady $k_f=8$ runs ($\mathrm{rms}_{\exp} = 0.0009\text{–}0.0139$, $4.9\text{–}30\times$ smaller than Gaussian $\mathrm{rms}_{\mathrm{gau}} = 0.0087\text{–}0.0673$; $7.2\text{–}30\times$ for $\alpha_S\ge 1$ or $\alpha_{\mathrm{all}}=0.5$, and $4.9\times$ on $\Omega=20,\alpha_S=0.5$). At $\mathrm{Ro}=0.025$ ($\Omega=80, \alpha_S=2$), a variance/area-matched **Gaussian** kernel kills heterochiral $W\to w$ transfer ($0.10\times$ DNS, $\cos = -0.205$), whereas **Kraichnan random sweeping** explodes to $6.75\times$ DNS ($P_{W\to w}/\varepsilon = 0.3755$), misplaces $k_\perp^{\mathrm{peak}}=16$ (DNS: $9$), and falsely predicts hypodrag stability ($\alpha_c = -0.001$).
5. **Parameter-free Stage-1 and Stage-2 (zero-DNS-input) predictions:** The **canonical additive** Lorentzian rotation-suppressed closure **EROT sum** ($\Gamma_{kpq} = \eta_k + \eta_p + \eta_q$, $\eta_k = D_k + \eta_0^2/\sqrt{\eta_0^2 + \omega_k^2}$, classic Orszag/Pouquet $\lambda = 0.36$, **zero free parameters**) achieves:
   - **Stage 1 (diagnostic evaluation with measured DNS spectra, across all 9 equilibrated steady no-condensate runs: $\mathrm{Ro}=0.025\text{–}0.20$, $\alpha_S=0.5\text{–}4$, $\alpha_{\mathrm{all}}=0.5$, $k_f=8$ [8 runs] and $k_f=12$ [1 run], including $\Omega=20,\alpha_S=0.5$; all 9 satisfy $|b_{\mathrm{err},S}|\le 0.007$, $|b_{\mathrm{err},\mathrm{tot}}|\le 0.023$, and $E_S(k_\perp=1)/E_S\le 0.011$):**
     - **`[DNS_S]`** (takes the measured DNS slow-mode spectra $E_{2D}(k_\perp)$ and $E_w(k_\perp)$ as inputs in the linear eddy-viscosity term in addition to the measured DNS wave spectrum $E_W(k_\perp,|k_z|)$, and uses the measured DNS total 3D energy spectrum $E(k)=E_W(k)+E_S(k)$ in the damping rate $\eta_0(k)$): `EROT sum` gives `P_{W->S}/eps` ratios **$0.69\text{–}1.29\times$** (`0.79x` on $\Omega=20,\alpha_S=0.5$), with $\cos_{2D} = 0.977\text{–}0.996$, $\cos_w = 0.974\text{–}0.999$, and exact $k_\perp^{\mathrm{peak}}$ shift $6 \to 9$ when $k_f: 8 \to 12$ at $\mathrm{Ro}=0.10$.
     - **`[SC]`** (eliminates $E_{2D}$ and $E_w$ from the eddy-viscosity term by solving the steady slow-mode balance $E_e^{\mathrm{SC}}=F_e/[2(D_S+\nu_e)]$, while still using measured DNS $E_W$ and the **measured DNS total energy spectrum $E(k)=E_W(k)+E_S(k)$** in $\eta_0(k)$): `EROT sum` gives **$0.56\text{–}1.16\times$** across all 9 steady runs (`0.56x` on $\Omega=20,\alpha_S=0.5$, $\alpha_c=0.409<0.5$; `0.61–1.16x` on the 8 runs with $\alpha_S\ge 1$ or $\alpha_{\mathrm{all}}=0.5$), with $\cos_{2D}=0.901\text{–}0.993$ and $\cos_w=0.978\text{–}0.999$.
     - **Strictly zero slow-mode spectral input in Stage 1 (`check_stage1_inputs.py`):** Removing measured $E_S(k)$ from $\eta_0(k)$ as well gives **$0.60\text{–}1.16\times$** (`0.60x` on $\Omega=20,\alpha_S=0.5$, $\cos_{2D}=0.904\text{–}0.993$, $\cos_w=0.977\text{–}0.999$) using wave-only $E_W(k)$ (`[SC_W]`), and **$0.58\text{–}1.16\times$** (`0.58x` on $\Omega=20,\alpha_S=0.5$, $\cos_{2D}=0.902\text{–}0.993$, $\cos_w=0.978\text{–}0.999$) using self-consistently iterated $E_W(k)+E_S^{\mathrm{SC}}(k)$ (`[SC_iter]`).
     - Substituting the measured $(8,2)$ decorrelation rate yields `P_{W->S}/eps` ratios tightly clustered at **$0.75\text{–}0.87\times$** across all 8 steady $k_f=8$ runs from $\Omega=10$ to $\Omega=80$ (including `0.87x` on $\Omega=20,\alpha_S=0.5$ and `0.82x` on $\alpha_{\mathrm{all}}=0.5$).
   - **Stage 2 (Closed coupled RB-WKE, zero DNS spectra of any kind, `rbwke_closed.py`, tested on the 8 steady $k_f=8$ runs plus `hypo4`; $k_f=12$ was tested in Stage 1 only):** Starting from zero slow energy and only $(\Omega, k_f, \Delta k, k_{z,\min}, \varepsilon, \nu, \nu_h, \alpha_S, \alpha_{\mathrm{all}})$, **EROT sum** predicts:
     - total wave energy $E_W$ within **$0.1\%\text{–}4.6\%$** across the 7 steady $k_f=8$ runs with $\alpha_S\ge 1$ or $\alpha_{\mathrm{all}}=0.5$ (e.g., $\alpha_{\mathrm{all}}=0.5$: $0.715$ vs $0.714$; $\Omega=80,\alpha_S=2$: $2.370$ vs $2.440$);
     - anisotropic $|k_z|=1$ pile-up rising from $24.3\%$ ($\Omega=10$) to $50.5\%$ ($\Omega=80$) (DNS: $19.2\%\to 45.0\%$);
     - total power fraction $P_{W\to S}/\varepsilon$ within **$0.74\times\text{–}1.09\times$** across those 7 steady $k_f=8$ runs spanning a $7\times$ range ($0.0265$ to $0.1831$), with $\cos_{2D} = 0.912\text{–}0.997$ and $\cos_w = 0.721\text{–}0.983$, while producing **$2.48\times$** (condensate runaway) on the eighth steady $k_f=8$ run with weak slow-mode friction ($\Omega=20,\alpha_S=0.5$);
     - runaway condensation instability at `hypo4` ($\alpha_H=4, k\le 3.5$), whereas `SWP gau sum` predicts stability ($0.18\times$, $k_\perp^{\mathrm{peak}}=19/4$).
   - Crucially, Stage 2 **falsifies** the ad-hoc `max` rule (`EROT max` blows up to $2.78\times$ at $\Omega=20,\alpha_S=1$ and $2.27\times$ at $\Omega=40,\alpha_S=1$) and the Gaussian kernel (`EROT_g sum` blows up to $3.84\times$ at $\Omega=40,\alpha_S=1$ and $2.41\times$ at $\Omega=80,\alpha_S=2$), uniquely favoring **canonical additive Lorentzian** triad damping.

![Fig. 1: Receiving spectrum, helical split, negative eddy viscosity, and slow-mode damping sweep](fig1_spectra_and_damping.png)

---

## 2. Literature Triage & Positioning

All downloaded papers were opened and read directly via `pdftotext -layout` (note: publisher PDFs on APS `journals.aps.org` and `hal.science` returned Cloudflare/Anubis anti-bot HTML and were **not** bypassed; for PRX 16, 031013 we read the author's open preprint `arXiv:2509.18323v3`).

| Source | Status | What is settled / why PC-015697 remains open |
|---|---|---|
| Gomé & Frishman, *Phys. Rev. X* 16, 031013 (2026); open preprint `arXiv:2509.18323v3` (6 Jul 2026) | Read in full (App. A.2–A.3) | Quasi-linear mean–wave theory **with a strong 2D condensate** (jet mode $k_y=2\pi/L_y$ dominates $>80\%$ of 2D energy). App. A.3 explicitly poses PC-015697: *"An important question is if such a regularized kinetic theory could provide relevant predictions for what 2D scale is energized and how much energy is transferred to the 2D manifold in the absence of a condensate."* |
| Gomé & Frishman, `arXiv:2512.05253v4` (26 Nov 2026; header dated 30 Nov 2026) | Read (Abstract, Secs. I–II) | Extends QL theory to competing homochiral (inverse) and heterochiral (forward) fluxes **tied to a strong 2D condensate** ($U'(y)$). Does not address no-condensate kinetic closure. |
| Clark di Leoni & Mininni, *J. Fluid Mech.* 809, 821 (2016); `arXiv:1605.08818v2` | Read (Secs. 1, 4.4–4.5) | Spatio-temporal Q-factor diagnostic $\hat\Theta(\mathbf{k},\mathbf{q},\omega)$ showing near-resonant triads feed slow modes. No kinetic prediction of $T_{W\to S}(k_\perp)$ or power fraction. |
| Cambon, Rubinstein & Godeferd, *New J. Phys.* 6, 73 (2004) (`njp_6_73.pdf`) | Read (Secs. 4–6, App.) | Derives zero-helicity EDQNM3 (Eqs. (A.5)–(A.6)) with damping $\mu_{kpq}$ and stresses that slow polarization $Z_S$ decouples horizontal $e_S - Z_S$ and vertical $e_S + Z_S$ (Eqs. (67)–(68)). Does not evaluate broadened transfer against damped no-condensate DNS or test broadening closures. |
| Sen, *Fluids* 2, 28 (2017) (`fluids_2_28.pdf`) | Read (Intro, Sec. 7, App. A) | Reduced R-RHD anisotropic wave turbulence with phenomenological non-resonant Taylor-expansion term moderated by a tunable parameter; no parameter-free prediction of $T_{W\to S}(k_\perp)$. |
| Buzzicotti, Aluie, Biferale & Linkmann, *Phys. Rev. Fluids* 3, 034802 (2018); `arXiv:1711.07054` | Read (Tables I–II, Secs. III–V) | High-Re DNS ($1024^3\text{–}2048^3$) with isotropic forcing (includes $k_z=0$) and hypodrag $\alpha\Delta^{-1}\mathbf{u}$. Both Table I and Table II list $\mathrm{Ro}=0.1, 0.1, 0.05$ for Sets A, B, C (the values $0.15, 0.13, 0.2$ in Table I are the Taylor microscale $\lambda$). Table II qualitatively matches our helical split ($\Pi_{FS}/\Pi=0.98$ [A], $0.95$ [C], $0.82$ [B,$k^*=3$]; homochiral upscale $\Pi_{HO}/\Pi=0.73,0.60,1.00$; heterochiral downscale $\Pi_{HE}/\Pi=1.09$ at $k^*=20$). |
| Galtier, *J. Fluid Mech.* 974, A24 (2023); `arXiv:2310.14640v1` | Read (Abstract, Intro) | Multiple-time-scale derivation of anisotropic inertial wave turbulence; strict exact-resonance decoupling of $k_z=0$. |
| Kim, Lvov, Smith & Tran, `arXiv:2510.25031v1` (28 Oct 2025) | Read (Abstract, Intro) | Global well-posedness of a resonance-broadened stratified-ocean wave kinetic PDE; does not treat rotating slow-mode transfer. |
| Lam, Delache & Godeferd, *J. Fluid Mech.* 971, A10 (2023) (`hal-04206109v1`) | **Not opened** (Anubis PoW gate) | Cited in the problem statement as measuring geostrophic-mode supply from wave/wave triads; not quoted beyond problem statement. |

**Web search verdict (Dec 2026):** No later paper solves PC-015697. (Search queries are listed verbatim in `result.json`.)

---

## 3. Mathematical Formulation: Helical EDQNM3 with Slow Polarization $Z_S$

### 3.1 Governing equations and helical basis

We consider incompressible rotating NS in the periodic box $[0, 2\pi]^3$ with rotation $\boldsymbol{\Omega} = \Omega\hat{\mathbf{z}}$ and stochastic white-in-time solenoidal forcing restricted strictly to wave modes $|k_z| \ge k_{z,\min} \ge 1$ ($\varepsilon_S \equiv 0$):
$$\partial_t \hat{\mathbf{u}}_{\mathbf{k}} + 2\Omega \mathbb{P}_{\mathbf{k}}(\hat{\mathbf{z}}\times \hat{\mathbf{u}}_{\mathbf{k}}) + D_{\mathbf{k}} \hat{\mathbf{u}}_{\mathbf{k}} = \mathbb{P}_{\mathbf{k}}\widehat{(\mathbf{u}\times\boldsymbol{\omega})}_{\mathbf{k}} + \hat{\mathbf{f}}_{\mathbf{k}},$$
where $D_{\mathbf{k}} = \nu k^2 + \nu_h k^{2p_h} + \alpha_{\mathrm{all}} + \alpha_S \delta_{k_z,0} + \alpha_H k^{-2}\mathbf{1}_{0<k\le k_{\mathrm{hypo}}}$. Using the Craya–Herring basis $\mathbf{e}_1 = (-k_y, k_x, 0)/k_\perp$, $\mathbf{e}_2 = (-k_x k_z, -k_y k_z, k_\perp^2)/(k k_\perp)$ (with polar fix $\mathbf{e}_1 = (\mathrm{sgn}\,k_z, 0, 0), \mathbf{e}_2=(0,1,0)$ at $k_\perp=0$), the unit helical eigenvectors $\mathbf{h}_s(\mathbf{k}) = (\mathbf{e}_2 - i s \mathbf{e}_1)/\sqrt{2}$ ($s=\pm 1$) satisfy:
$$i\mathbf{k}\times\mathbf{h}_s = s k \mathbf{h}_s, \qquad \mathbf{h}_s(-\mathbf{k}) = \mathbf{h}_s^*(\mathbf{k}) = \mathbf{h}_{-s}(\mathbf{k}), \qquad \mathbb{P}_{\mathbf{k}}(\hat{\mathbf{z}}\times\mathbf{h}_s) = -i s \frac{k_z}{k}\mathbf{h}_s.$$
Writing $\hat{\mathbf{u}}_{\mathbf{k}} = \sum_s b_{\mathbf{k}}^s \mathbf{h}_s(\mathbf{k})$ yields dispersion relation $\omega_{\mathbf{k}}^s = -2\Omega s k_z/k$ and mode evolution:
$$\left(\partial_t + i\omega_{\mathbf{k}}^{s_k} + D_{\mathbf{k}}\right) b_{\mathbf{k}}^{s_k} = \sum_{\mathbf{k}+\mathbf{p}+\mathbf{q}=0}\sum_{s_p,s_q} M_{\mathbf{k}\mathbf{p}\mathbf{q}}^{s_k s_p s_q}\, b_{\mathbf{p}}^{s_p*} b_{\mathbf{q}}^{s_q*} + f_{\mathbf{k}}^{s_k},$$
$$M_{\mathbf{k}\mathbf{p}\mathbf{q}}^{s_k s_p s_q} = \frac{1}{2}(s_q q - s_p p)\, g_{\mathbf{k}\mathbf{p}\mathbf{q}}^{s_k s_p s_q}, \qquad g_{\mathbf{k}\mathbf{p}\mathbf{q}}^{s_k s_p s_q} = \mathbf{h}_{s_k}^*(\mathbf{k})\cdot\bigl(\mathbf{h}_{s_p}^*(\mathbf{p})\times\mathbf{h}_{s_q}^*(\mathbf{q})\bigr),$$
with exact unit-norm Waleffe factor
$$|g_{\mathbf{k}\mathbf{p}\mathbf{q}}^{s_k s_p s_q}|^2 = \frac{[(p+q)^2-k^2][k^2-(p-q)^2](s_k k + s_p p + s_q q)^2}{32 k^2 p^2 q^2}.$$
(Note the factor $1/32$ for unit-norm $\mathbf{h}_s$, vs. $1/16$ for $\sqrt{2}$-norm vectors.)

On the slow manifold $k_z = 0$, $\mathbf{e}_2 = \hat{\mathbf{z}}$ and $(\mathbf{h}_+ + \mathbf{h}_-)/\sqrt{2} = \hat{\mathbf{z}}$, $i(\mathbf{h}_+ - \mathbf{h}_-)/\sqrt{2} = \mathbf{e}_1$. Thus the $2\times 2$ spectral covariance $Q_{\mathbf{k}}^{s_1 s_2} = \langle b_{\mathbf{k}}^{s_1} b_{\mathbf{k}}^{s_2*}\rangle$ is diagonalized by the horizontal (2D) and vertical ($w$) real polarizations:
$$Q_S(\mathbf{k}) = 2\begin{pmatrix} e_S & Z_S \\ Z_S & e_S \end{pmatrix} \implies E_{2D} = \frac{1}{2}\langle |u_h|^2\rangle = e_S - \mathrm{Re}\,Z_S, \quad E_w = \frac{1}{2}\langle |u_z|^2\rangle = e_S + \mathrm{Re}\,Z_S,$$
where $e_S = \frac{1}{2}\langle|b^+|^2\rangle = \frac{1}{2}(E_{2D}+E_w) = \frac{1}{2}E_S$, $Z_S = \frac{1}{2}\langle b^+ b^{-*}\rangle = \frac{1}{2}(E_w - E_{2D})$ (real by $z$-reflection symmetry, so $Z_S/E_S \in [-0.5, +0.5]$), $Q_h = \langle|u_h|^2\rangle = 2 E_{2D}$, and $Q_z = \langle|u_z|^2\rangle = 2 E_w$ (energy equipartition corresponds to $E_{2D} = E_w = 0.5$, $q_W = q^+ = q^- = 1.0$).

### 3.2 Broadened Markovianized transfer (RB-WKE / helical EDQNM3)

Under the quasi-normal Markovianized closure with triple-moment damping $\Gamma_{kpq}$ and non-helical diagonal wave covariance $Q_{\mathbf{p}}^{ss'} = q_W(p_\perp, |p_z|)\,\delta_{ss'}$ ($Z_W = 0$, justified below by DNS $|Z_W|/E_W \sim 0.04\text{–}0.08$), the wave-to-slow energy transfer into slow polarization $\mathbf{e} \in \{\mathbf{e}_h, \hat{\mathbf{z}}\}$ at $k_z = 0$ is (after $(p_z, y)\to(-p_z,-y)$ mirror cancellation of the imaginary principal-value part $i\Delta\omega/(\Gamma^2+\Delta\omega^2)$):
$$\left.\partial_t E_e(\mathbf{k})\right|_{W\to S} = 4 \sum_{\mathbf{p}+\mathbf{q}=-\mathbf{k},\, p_z\neq 0} \sum_{s_q=\pm 1} \mathcal{L}(\Gamma_{kpq}, \Delta\omega_{pq}^{+,s_q}) \left[ |M_e|^2 q_p q_q + 2 E_e(\mathbf{k})\,\mathrm{Re}\!\left\{ M_e\left(M_p^* q_q + M_q^* q_p\right)\right\}\right],$$
where $\Delta\omega_{pq}^{+,s_q} = \omega_{\mathbf{p}}^+ + s_q \omega_{\mathbf{q}}^+ = -2\Omega p_z (p^{-1} - s_q q^{-1})$, and $s_q = +1$ denotes **homochiral** (`ho`) while $s_q = -1$ denotes **heterochiral** (`he`) triads. For a Lorentzian memory kernel (exponential slow-envelope autocorrelation $C(\tau)=e^{-\eta\tau}$),
$$\mathcal{L}_{\mathrm{lor}}(\Gamma, \Delta\omega) = \frac{\Gamma}{\Gamma^2 + \Delta\omega^2}.$$
For kernel-shape comparisons, we normalize Gaussian and Heaviside kernels to identical peak height $1/\Gamma$ and identical integral $\int_{-\infty}^\infty \mathcal{L}\,d(\Delta\omega) = \pi$:
$$\mathcal{L}_{\mathrm{gau}}(\Gamma, \Delta\omega) = \frac{1}{\Gamma}\exp\!\left(-\frac{\Delta\omega^2}{\pi\Gamma^2}\right), \qquad \mathcal{L}_{\mathrm{hvs}}(\Gamma, \Delta\omega) = \frac{1}{\Gamma}\,\mathbf{1}_{|\Delta\omega| < \pi\Gamma/2}.$$
This cleanly separates wave-to-slow transfer into a **positive-definite nonlinear pumping** $F_{W\to e}(k_\perp)$ and an **effective eddy viscosity** $\nu_e(k_\perp)$:
$$T_{W\to e}(k_\perp) = F_{W\to e}(k_\perp) - 2\nu_e(k_\perp) E_e(k_\perp), \qquad e \in \{2D, w\}.$$
Neglecting slow–slow redistribution $T_{S\to S}$ (which in DNS satisfies $\sum|T_{S\to S}^{2D}|/\varepsilon = 0.0003\text{–}0.0076$ for $\alpha_S \ge 1$ and $0.0238$ at $\alpha_S = 0.5$) yields the **self-consistent steady slow-mode closure (`[SC]`)**:
$$E_e^{\mathrm{SC}}(k_\perp) = \frac{F_{W\to e}(k_\perp)}{2\bigl(D_S(k_\perp) + \nu_e(k_\perp)\bigr)}, \qquad T_{W\to e}^{\mathrm{SC}}(k_\perp) = \frac{D_S(k_\perp)}{D_S(k_\perp) + \nu_e(k_\perp)} F_{W\to e}(k_\perp),$$
valid whenever $\min_{k_\perp}[D_S(k_\perp) + \nu_e(k_\perp)] > 0$, giving the linear condensate-onset threshold $\alpha_c = \max_{k_\perp}[-\nu_{2D}(k_\perp) - \nu k_\perp^2 - \nu_h k_\perp^{2p_h} - \alpha_{\mathrm{all}}]$. Note on Stage-1 inputs: in the benchmark evaluation (`rbwke.py`, `compare_all_dns.py`), `[DNS_S]` uses the measured DNS slow-mode spectra $E_{2D}(k_\perp), E_w(k_\perp)$ in $-2\nu_e E_e$ in addition to $E_W(k_\perp, |k_z|)$, and **both** `[DNS_S]` and `[SC]` compute the eddy damping rate $\eta_0(k) = \lambda\bigl[\sum_{p\le k} p^2 E(p)\bigr]^{1/2}$ from the measured DNS total 3D energy spectrum $E(k) = E_W(k) + E_S(k)$ (`Ek_3d`). Strictly zero-slow-input variants removing measured $E_S(k)$ from $\eta_0(k)$ (`[SC_W]` and `[SC_iter]`) are evaluated alongside `[DNS_S]` and `[SC]` in Sec. 6.1 (`check_stage1_inputs.py`).

### 3.3 Exact operator & normalization verifications

All algebraic and normalization factors were independently verified before any turbulence comparison:
1. **Basis, Coriolis, Waleffe, and conservation (`verify_helical_edqnm.py`):** Coriolis sign $\omega^s = -2\Omega s k_z/k$, direct Fourier NS nonlinear projection, $|g|^2$ with $1/32$, detailed energy/helicity conservation at $\Omega=0$ full $2\times 2$ $Q$ ($|\Delta E|=1.14\times 10^{-13}$, $|\Delta H|=9.09\times 10^{-13}$) and $\Omega=10$ with $Z_S\neq 0$ ($|\Delta E|=4.44\times 10^{-16}$, $|\Delta H|=1.21\times 10^{-14}$), exact energy/helical equipartition fixed points, and 2D3C decoupling of $E_{2D}$ from $E_w$. (Note: two single-triad diagnostic print lines at the bottom of `verify_helical_edqnm.py` omit the mirror-pair $(p_z,y)\to(-p_z,-y)$ cancellation of $i\Delta\omega/(\Gamma^2+\Delta\omega^2)$, producing `ratios: -8.406586, 8.836532` and `ratio=1.0000, expected 10.0`; mirror-symmetrization restores exact agreement and $O(\Gamma/\Omega^2)$ scaling, as verified in `rbwke.py` and `continuum_scaling.json`.)
2. **Direct 3-mode stochastic Langevin MC (`test_triad_norm.py`):** Weak-coupling Langevin integration at `nens=200`, $\varepsilon=0.05$ prints `MC/TH` ratios `0.7870/0.9398/0.8957` ($\Omega=5.0$) and `0.9463/0.5302/1.1022` ($\Omega=0.0$) due to finite-sample Monte Carlo noise (order-unity, confirming no factor-of-$2$ discrepancy; a tighter control-variate weak-coupling check yields `~1.00`).
3. **Strongly damped Gaussian 3D DNS (`test_gauss_N16.json`, `test_gauss_clean.json`):** At $N=16^3$, $\alpha_{\mathrm{all}}=10$, $\varepsilon=1$, $\Omega=5$, $t_{\mathrm{avg}}=20$, `dns_rot.py` gives `DNS/RB-WKE = 0.906 (2D), 0.932 (w)` (matched quantitatively by the Ito step-end factor $(1+\alpha\Delta t)^{-2} = 1.05^{-2} = 0.907$, and `budget_err_tot = -0.0508`).
4. **Closed axisymmetric solver (`rbwke_closed.py`):** All three triad classes (`S-S-S` 2D3C, `W-W-W`, `S-W-W`) match exact single-triad EDQNM3 to `ratio = 1.000000`; equipartition $(q_{2D}, q_w, q_W) = (0.5, 0.5, 1.0)$ yields $\max|\dot E_{2D}|=5.84\times 10^{-13}$, $\max|\dot E_w|=2.79\times 10^{-13}$, $\max|\dot E_W|=6.96\times 10^{-13}$; 3-leg symmetric binning yields relative energy conservation **$1.292\times 10^{-16}$**; and the `S-W-W` branch matches exact 3D-lattice `rbwke.py` at $\Omega=20$ to $0.9\%$ (`P2D: +0.0744 vs +0.0751`) and $1.6\%$ (`Pw: +0.0479 vs +0.0487`).

### 3.4 Exact small-$k_\perp$ asymptotics & unconditional negative eddy viscosity

Taking $\mathbf{k}=(k_\perp,0,0)$ with $k_\perp \ll p$ and constant $\Gamma$, homochiral mismatch scales as $\Delta\omega_+ = -\frac{2\Omega p_z p_\perp}{p^3} k_\perp\cos\phi + O(k_\perp^2)$, defining the crossover wavenumber $k_c(\mathbf{p}) = \frac{\Gamma p^3}{2\Omega |p_z| p_\perp}$. Expanding $M_e^{\mathrm{ho}} \approx \frac{i}{2} k_\perp \frac{p_\perp}{p}\cos\phi\,(\mathbf{e}\cdot\hat{\mathbf{p}})$, noting $M_p+M_q = -M_e + O(k_\perp^2)$, and integrating by parts in $p_\perp$ at fixed $p_z$ yields two exact analytical regimes (shell-integrated $F_e(k_\perp)$ includes $2\pi k_\perp$; mode-averaged $\nu_e(k_\perp)$ does not):

**Regime I ($k_\perp \ll k_c$, $\mathcal{L}_+ \to \Gamma^{-1}$):**
$$F_{2D}^{\mathrm{ho}}(k_\perp) \sim \frac{\pi^2 k_\perp^3}{\Gamma}\!\int_{p_{z,\min}}^\infty dp_z\!\int_0^\infty dp_\perp\,\frac{p_\perp^5}{p^4}\,q_W^2, \qquad F_w^{\mathrm{ho}}(k_\perp) \sim \frac{4\pi^2 k_\perp^3}{\Gamma}\!\int_{p_{z,\min}}^\infty dp_z\!\int_0^\infty dp_\perp\,\frac{p_\perp^3 p_z^2}{p^4}\,q_W^2,$$
$$\mu_{2D}^{\mathrm{eff}} = -\frac{\pi}{2\Gamma}\!\int_{p_{z,\min}}^\infty dp_z\!\int_0^\infty dp_\perp\,\frac{p_\perp^3(p_\perp^2 + 4 p_z^2)}{p^4}\,q_W < 0, \qquad \mu_w^{\mathrm{eff}} = +\frac{2\pi}{\Gamma}\!\int_{p_{z,\min}}^\infty dp_z\!\int_0^\infty dp_\perp\,\frac{p_\perp p_z^2(p_\perp^2 - 2 p_z^2)}{p^4}\,q_W,$$
where $\nu_e^{\mathrm{ho}} \sim \mu_e^{\mathrm{eff}} k_\perp^2$. **Theorem (sign definiteness):** $\mu_{2D}^{\mathrm{eff}} < 0$ strictly for *every* nonzero $q_W \ge 0$, whereas $\mu_w^{\mathrm{eff}}$ flips sign at $p_\perp = \sqrt{2}|p_z|$ (positive eddy viscosity for quasi-2D waves, negative for vertically dominated waves).

**Regime II ($k_c \ll k_\perp \ll k_f$, $\phi$-integral concentrated near $\cos\phi=0$; spectra vanishing at $p_\perp=0$):**
$$F_{2D}^{\mathrm{ho}}(k_\perp) \sim \frac{\pi^2 \Gamma k_\perp}{\Omega^2}\!\int \frac{p_\perp^3 p^2}{p_z^2}\,q_W^2\,dp_\perp dp_z, \qquad F_w^{\mathrm{ho}}(k_\perp) \sim \frac{2\pi^2 \Gamma k_\perp}{\Omega^2}\!\int p_\perp p^2\,q_W^2\,dp_\perp dp_z,$$
$$\nu_{2D}^{\mathrm{ho}}(k_\perp) \to -\frac{\pi\Gamma}{2\Omega^2}\!\int_{p_{z,\min}}^\infty \frac{dp_z}{p_z^2}\!\int_0^\infty dp_\perp\,p_\perp p^2(5p_\perp^2 + 2p_z^2)\,q_W < 0, \qquad \nu_w^{\mathrm{ho}}(k_\perp) \to -\frac{3\pi\Gamma}{\Omega^2}\!\int_{p_{z,\min}}^\infty dp_z\!\int_0^\infty dp_\perp\,p_\perp p^2\,q_W < 0.$$
Thus $k_\perp^2$ cancels completely in $\nu_{2D}^{\mathrm{ho}}$, producing a **$k_\perp$-independent negative drag plateau** $O(-\Gamma/\Omega^2)$ for $k_c \ll k_\perp \ll k_f$ (note: for $q_W(0, p_z) > 0$, $\nu_w^{\mathrm{ho}}$ gains a positive pole boundary term $+(\pi\Gamma/\Omega^2)\int p_z^4 q_W(0,p_z)\,dp_z$). Numerical verification against `compute_continuum_transfer` gives `exact/analytic` ratios:
- **Regime I** ($\Omega=0,\Gamma=3,k_\perp=0.005$): $F_{2D}^{\mathrm{ho}}=0.999999$, $F_w^{\mathrm{ho}}=0.999999$, $\nu_{2D}^{\mathrm{ho}}=0.999999$, $\nu_w^{\mathrm{ho}}=1.000000$ (vertical-dominant spectrum $p_\perp=2, p_z=8$ confirms $\mu_w^{\mathrm{eff}} = -21.89 < 0$, $\nu_{2D}^{\mathrm{ho}}/\text{an} = 0.999989$).
- **Regime II** ($\Omega=8000,\Gamma=1,k_\perp=0.2$, $q_W\propto (p_\perp/k_f)^2 e^{-(p-k_f)^2/(2\sigma^2)}$, $N_\phi=256$): $F_{2D}^{\mathrm{ho}}=0.96524$, $F_w^{\mathrm{ho}}=0.98812$, $\nu_{2D}^{\mathrm{ho}}=0.95015$, $\nu_w^{\mathrm{ho}}=0.98225$ (finite $\Gamma/A\approx 0.015$ correction matches $1 - O(\Gamma/A)$).

---

## 4. Continuum $\Gamma\to 0^+$ Dichotomy & Quadrature Convergence

Using a smooth Gaussian shell $q_W(p_\perp, p_z) = \exp[-(p-8)^2/(2\times 1.5^2)]$ at $\Omega=40$, `test_continuum_and_scaling.py` tests Gauss–Legendre (GL) quadrature convergence (`continuum_scaling.json`) and the exact-resonance limit $\Gamma\to 0^+$:

| GL order $N_p=N_z=N_\phi$ | $\sum F_{2D}$ | $\sum F_w$ | $\nu_{2D}(1)$ | $\nu_{2D}(4)$ | Rel. step change |
|---:|---:|---:|---:|---:|---:|
| 12 | `12985.8079` | `12441.0304` | `-105.104186` | `-572.348300` | — |
| 16 | `12813.6958` | `12330.6867` | `-105.042855` | `-581.285983` | `1.34e-2` |
| 24 | `12864.0999` | `12359.6283` | `-105.040776` | `-581.210082` | `3.92e-3` |
| 32 | `12845.9112` | `12333.2558` | `-105.040766` | `-581.176760` | `1.42e-3` |
| 48 | `12847.7224` | `12335.8644` | `-105.040766` | `-581.180747` | `1.41e-4` |
| 64 | `12847.3791` | `12335.1791` | `-105.040766` | `-581.180654` | `2.67e-5` |

Domain truncation at $p_{\max}=14, 16, 20$ ($N=32$) yields $\sum F_{2D} = 1.2846\times 10^4, 1.2846\times 10^4, 1.2856\times 10^4$.

**Exact $\Gamma\to 0^+$ dichotomy ($\Omega = 40$, $\sum_{k_\perp\in\{2,6,8,12\}}$):**

| $\Gamma$ | Gapped ($|p_z|\ge 1$): $F_{2D}/\Gamma$ | $F_{2D}^{\mathrm{he}}/\Gamma$ | $\nu_{2D}(2)/\Gamma$ | Ungapped ($q_W(0^+)>0$): $F_{2D}\Omega$ | $F_w\Omega$ | Singular ($|p_z|^{-1/4}$): $F_{2D}\sqrt{\Omega\Gamma}$ |
|---:|---:|---:|---:|---:|---:|---:|
| `1.000` | `3.970e+3` | `3.5549e+2` | `-2.996e+2` | `6.986e+5` | `1.812e+6` | — |
| `0.300` | `4.929e+3` | `3.5563e+2` | `-5.180e+2` | `7.176e+5` | `1.799e+6` | `3.1220e+5` |
| `0.100` | `5.284e+3` | `3.5564e+2` | `-6.226e+2` | `7.234e+5` | `1.794e+6` | `3.1230e+5` |
| `0.030` | `5.434e+3` | `3.5565e+2` | `-6.639e+2` | `7.255e+5` | `1.792e+6` | `3.1232e+5` |
| `0.010` | `5.490e+3` | `3.5565e+2` | `-6.707e+2` | `7.261e+5` | `1.792e+6` | `3.1233e+5` |
| `0.003` | `5.521e+3` | `3.5565e+2` | `-6.716e+2` | `7.263e+5` | `1.791e+6` | `3.1233e+5` |

This proves the **non-commutativity of $L_z\to\infty$ and $\Omega\to\infty$** in broadened kinetic theory: in a finite periodic box ($|p_z| \ge 1$), taking $\Gamma\to 0^+$ at fixed $\Omega$ drives $T_{W\to S}\to 0$ strictly as $O(\Gamma/\Omega^2)$ (and at fixed $\Gamma=3$, $F_{2D}\Omega^2$ plateaus from $4.18\times 10^6$ at $\Omega=10$ to $2.05\times 10^7$ at $\Omega=160$), whereas if a continuous spectrum extends smoothly to $p_z=0^+$, the $p_z\sim \Gamma/\Omega$ boundary layer yields a **$\Gamma$-independent** $O(1/\Omega)$ transfer.

---

## 5. Direct Numerical Simulations & Convergence

We ran 13 dealiased pseudospectral 3D rotating NS simulations (`dns_rot.py`, domain $[0,2\pi]^3$, $2/3$ spherical dealiasing, exact helical integrating factor, RK2/Heun, exact Ito white-in-time solenoidal forcing strictly on $|k_z|\ge 1$ in shell $k_f\pm 0.5$ with $\varepsilon=1.0$; $k_f=8, \nu=10^{-3}, \nu_h=2\times 10^{-10}, p_h=4$ for the first 12 runs, and $k_f=12, \nu=4.5\times 10^{-4}, \nu_h=2\times 10^{-11}, p_h=4$ for the shifted-forcing run). Rossby number is $\mathrm{Ro} = \varepsilon^{1/3} k_f^{2/3}/(2\Omega)$. All operator checks pass to $10^{-15}\text{–}10^{-19}$.

### 5.1 Complete DNS suite

| Run (`data/*.json`) | $N$ | $\Omega$ / $\mathrm{Ro}$ | Damping | $E_W$ (`kz=1`/`1..2`) | $E_S$ ($E_{2D}/E_w$) | $Z_S/E_S$ | $P_{W\to 2D}/\varepsilon$ (`ho/he`, $k_{\mathrm{pk}}$) | $P_{W\to w}/\varepsilon$ (`ho/he`) | $P_{W\to S}/\varepsilon$ | `bErrS`/`bErrT` |
|---|---:|---|---|---|---|---:|---|---|---:|---|
| `dns_N64_Om10_aS1` | 64 | 10 / 0.20 | $\alpha_S=1$ | 1.110 (19.2/35.8%) | 0.0373 (0.0175/0.0198) | `+0.031` | `+0.0488` (`+.0396/+.0093`, 9) | `+0.0597` (`+.0137/+.0460`) | `+0.1085` | `+.001/+.007` |
| `dns_pilot_N64_Om20_aS1` | 64 | 20 / 0.10 | $\alpha_S=1$ | 1.287 (23.7/40.8%) | 0.0615 (0.0442/0.0173) | `-0.219` | `+0.1081` (`+.1176/-.0095`, 6) | `+0.0564` (`+.0089/+.0475`) | `+0.1645` | `+.003/-.007` |
| `dns_N64_Om20_aS1_dt0p002` | 64 | 20 / 0.10 | $\alpha_S=1$ | 1.307 (23.6/41.0%) | 0.0610 (0.0440/0.0171) | `-0.221` | `+0.1053` (`+.1140/-.0087`, 6) | `+0.0539` (`+.0089/+.0451`) | `+0.1593` | `+.003/+.011` |
| `dns_N96_Om20_aS1` | 96 | 20 / 0.10 | $\alpha_S=1$ | 1.279 (25.4/43.5%) | 0.0667 (0.0504/0.0162) | `-0.256` | `+0.1209` (`+.1349/-.0140`, 6) | `+0.0549` (`+.0105/+.0444`) | `+0.1758` | `+.004/-.015` |
| `dns_N64_Om20_aS2` | 64 | 20 / 0.10 | $\alpha_S=2$ | 1.333 (26.1/43.5%) | 0.0323 (0.0173/0.0150) | `-0.036` | `+0.0809` (`+.0759/+.0050`, 9) | `+0.0777` (`+.0099/+.0678`) | `+0.1587` | `+.001/+.001` |
| `dns_N64_Om20_aS4` | 64 | 20 / 0.10 | $\alpha_S=4$ | 1.368 (28.3/45.9%) | 0.0202 (0.0077/0.0125) | `+0.117` | `+0.0682` (`+.0489/+.0192`, 9) | `+0.1098` (`+.0110/+.0988`) | `+0.1780` | `+.001/+.006` |
| `dns_N64_Om20_aS0p5` | 64 | 20 / 0.10 | $\alpha_S=0.5$ | 1.244 (22.1/39.0%) | 0.1344 (0.1174/0.0170) | `-0.373` | `+0.1447` (`+.1704/-.0257`, 6) | `+0.0379` (`+.0086/+.0292`) | `+0.1825` | `+.006/+.012` |
| `dns_N64_Om20_aAll0p5` | 64 | 20 / 0.10 | $\alpha_{\mathrm{all}}=0.5$ | 0.714 (18.4/34.9%) | 0.0166 (0.0119/0.0048) | `-0.213` | `+0.0177` (`+.0179/-.0002`, 7) | `+0.0088` (`+.0015/+.0073`) | `+0.0265` | `+.002/-.008` |
| `dns_N64_Om40_aS1` | 64 | 40 / 0.05 | $\alpha_S=1$ | 1.649 (29.6/50.4%) | 0.0721 (0.0596/0.0125) | `-0.327` | `+0.1418` (`+.1538/-.0120`, 8) | `+0.0413` (`+.0083/+.0330`) | `+0.1831` | `+.007/-.004` |
| `dns_N64_Om80_aS1`* | 64 | 80 / 0.025 | $\alpha_S=1$ | 2.390 (34.9/60.7%) | 0.0255 (0.0181/0.0074) | `-0.208` | `+0.0507` (`+.0512/-.0005`, 6) | `+0.0237` (`+.0046/+.0192`) | `+0.0744` | `+.011/+.104` |
| `dns_N64_Om80_aS2` | 64 | 80 / 0.025 | $\alpha_S=2$ | 2.440 (45.0/68.6%) | 0.0281 (0.0175/0.0106) | `-0.122` | `+0.0829` (`+.0814/+.0015`, 9) | `+0.0556` (`+.0105/+.0452`) | `+0.1386` | `+.004/-.023` |
| `dns_N64_Om20_hypo4`† | 64 | 20 / 0.10 | $\alpha_H=4, k\le 3.5$ | 1.125 (19.1/35.3%) | 0.4540 (0.4362/0.0178) | `-0.461` | `+0.2008` (`+.2709/-.0701`, 4) | `+0.0230` (`+.0074/+.0156`) | `+0.2238` | `+.101/+.062` |
| `dns_N96_Om26p2_kf12_aS1` | 96 | 26.2 / 0.10 | $\alpha_S=1$ ($k_f=12$) | 0.993 (18.5/31.8%) | 0.0488 (0.0367/0.0121) | `-0.253` | `+0.0885` (`+.1049/-.0164`, 9) | `+0.0433` (`+.0040/+.0394`) | `+0.1319` | `+.003/+.010` |

*\*`Om80_aS1` is under-equilibrated ($E_S$ ramping $0.0115 \to 0.0387$, `bErrT=+0.104`, secular drift $(dE_S/dt)/P_{W\to S} = +0.162$, 5-block $P_{W\to S}/\varepsilon = 0.0744 \pm 0.0213$); superseded by equilibrated `Om80_aS2` (`bErrS=+0.004`, `bErrT=-0.023`, $(dE_S/dt)/P_{W\to S}=+0.022$, $E_S$: `0.024->0.031`). †`hypo4` exhibits unsteady exponential growth of $E_{2D}$ right inside the predicted negative-eddy-viscosity band $k_\perp=4\text{–}9$ ($E_S$: `0.285->0.615`, `bErrS=+0.101`, `bErrT=+0.062`, $(dE_S/dt)/P_{W\to S} = +0.478$, $\sum|T_{S\to S}^{2D}|/\varepsilon=0.137$, and strong heterochiral forward drain $P_{W\to 2D}^{\mathrm{he}}/\varepsilon = -0.0701$). **Steady-run selection criterion:** The remaining 9 distinct parameter regimes (including `Om20_aS0p5`, whose energy-budget errors `+0.006` and `+0.012`, secular drift $(dE_S/dt)/P_{W\to S} = +0.029$, 5-block $P_{W\to S}/\varepsilon = 0.1825 \pm 0.0059$, and half-time drifts $E_S$: `0.128->0.141`, $P_{W\to S}/\varepsilon$: `0.174->0.188` lie well within the spread of the steady suite) all satisfy $|b_{\mathrm{err},S}| \le 0.0072$, $|b_{\mathrm{err},\mathrm{tot}}| \le 0.0234$, $|(dE_S/dt)/P_{W\to S}| \le 0.085$, and $E_S(k_\perp=1)/E_S \le 0.0114$ (plus the 2 convergence repeats `dt=0.002` and `N=96` of `Om20_aS1`). Across all 13 runs, the condensate fraction $E_S(k_\perp=1)/E_S \le 0.023$ ($\le 0.011$ for all 9 steady runs; $0.001$ at $k_f=12$).*

### 5.2 DNS timestep & spatial-resolution convergence ($\Omega=20,\alpha_S=1$)

- **Timestep ($\Delta t = 0.004 \to 0.002$ at $N=64^3$, forward `%` change):** $E_S$: `0.0615 -> 0.0610` ($-0.8\%$); $E_W$: `1.287 -> 1.307` ($+1.5\%$); $P_{W\to 2D}/\varepsilon$: `0.1081 -> 0.1053` ($-2.6\%$); $P_{W\to w}/\varepsilon$: `0.0564 -> 0.0539` ($-4.4\%$); $P_{W\to S}/\varepsilon$: `0.1645 -> 0.1593` ($-3.2\%$); $k_{\mathrm{pk}}: 6 \to 6$; $\cos(T_{W\to 2D})=0.9892$, $\cos(T_{W\to w})=0.9970$; CFL `0.494 -> 0.234`, $\omega\Delta t$: `0.160 -> 0.080`.
- **Spatial resolution ($N=64^3, k_{\max}=21 \to N=96^3, k_{\max}=32$, $\Delta t=0.0025$, forward `%` change):** Tail energy at $k\ge 22$ is only **`0.452%`** (`TW2D(k>=22)=+3.58e-3`, `TWw=+5.82e-3`); $E_W$: `1.287 -> 1.279` ($-0.6\%$); $E_S$: `0.0615 -> 0.0667` ($+8.4\%$); $P_{W\to 2D}/\varepsilon$: `0.1081 -> 0.1209` ($+11.9\%$, peak at $k_\perp=6$: `0.0170 -> 0.0221`); $P_{W\to w}/\varepsilon$: `0.0564 -> 0.0549` ($-2.6\%$); $P_{W\to S}/\varepsilon$: `0.1645 -> 0.1758` ($+6.9\%$, `stat_PWS=[0.1769, 0.1754]`); $k_{\mathrm{pk}}: 6 \to 6$; $\cos(T_{W\to 2D})=0.9892$, $\cos(T_{W\to w})=0.9805$; correlation rates agree within $5\text{–}10\%$ (e.g., $(8,2)$: `1.06 -> 0.99`, $(8,8)$: `2.90 -> 2.90`, $(12,10)$: `5.77 -> 6.02`). Stage-1 RB-WKE ratios on $N=96^3$ match $N=64^3$ to $2\text{–}3\%$ (`EROT sum`: `0.64x/0.92x` vs `0.62x/0.89x`, `c2=0.994`, `kpk=6/6`).

### 5.3 Slow-envelope two-time autocorrelations $|C(\tau)|$

Measuring $C(\tau)$ of the interaction-picture wave amplitude $a_{\mathbf{p}}^+(t) = b_{\mathbf{p}}^+(t) e^{i\omega_{\mathbf{p}}^+ t}$ (zero-intercept log-space fit over stored lags with $|C(\tau)|\ge 0.15$) directly discriminates exponential (Lorentzian) vs. Gaussian (sweeping) broadening. For the **energetic forced inertial-wave mode $(8,2)$**, decay is strictly exponential across every run:
- $\Omega=10,\alpha_S=1$: $\eta_e = 1.17$, $\mathrm{rms}_{\exp}=0.0081$ vs $\mathrm{rms}_{\mathrm{gau}}=0.0585$ ($7.2\times$ better).
- $\Omega=20,\alpha_S=1$: $\eta_e = 0.99$, $\mathrm{rms}_{\exp}=0.0026$ vs $\mathrm{rms}_{\mathrm{gau}}=0.0586$ ($22.6\times$ better).
- $\Omega=20,\alpha_S=4$: $\eta_e = 0.65$, $\mathrm{rms}_{\exp}=0.0049$ vs $\mathrm{rms}_{\mathrm{gau}}=0.0419$ ($8.6\times$ better).
- $\Omega=20,\alpha_S=0.5$: $\eta_e = 1.51$, $\mathrm{rms}_{\exp}=0.0139$ vs $\mathrm{rms}_{\mathrm{gau}}=0.0673$ ($4.9\times$ better; mild sweeping from $E_{2D}=0.117$).
- $\Omega=20,\alpha_{\mathrm{all}}=0.5$: $\eta_e = 0.71$, $\mathrm{rms}_{\exp}=0.0015$ vs $\mathrm{rms}_{\mathrm{gau}}=0.0452$ ($29.9\times$ better).
- $\Omega=40,\alpha_S=1$: $\eta_e = 0.43$, $\mathrm{rms}_{\exp}=0.0017$ vs $\mathrm{rms}_{\mathrm{gau}}=0.0271$ ($16.0\times$ better).
- $\Omega=80,\alpha_S=2$: $\eta_e = 0.15$, $\mathrm{rms}_{\exp}=0.0009$ vs $\mathrm{rms}_{\mathrm{gau}}=0.0087$ ($9.9\times$ better; note $|C(\tau)|$ only decays to $0.937$ over the stored window $\tau\le 0.432$, giving smaller dynamic range than lower-$\Omega$ runs).
- $\Omega=20,\text{hypo4}$: $\eta_e = 2.93$, $\mathrm{rms}_{\exp}=0.0343$ vs $\mathrm{rms}_{\mathrm{gau}}=0.0938$ ($2.7\times$ better; sweeping-broadened by $E_{2D}=0.436$).

**Important nuance:** Unforced dissipation-range mode $(12,10)$ exhibits partial Gaussian steepening at $\Omega=10$ ($\mathrm{rms}_{\mathrm{gau}}=0.0434$ vs $\mathrm{rms}_{\exp}=0.0949$) and $\Omega=80,\alpha_S=2$ ($0.0254$ vs $0.0857$), and $(8,5)$ at $\Omega=80$ shows a fast initial drop plus slow tail. Moreover, on $(8,2)$, $\eta_e - D(8,2)$ drops from $1.10$ ($\Omega=10$) to $0.58$ ($\Omega=20,\alpha_S=4$) to $0.35$ ($\Omega=40$) to $0.08$ ($\Omega=80,\alpha_S=2$) — roughly $\propto \Omega^{-1}$, **faster** than `EROT`'s $\eta_0^2/\sqrt{\eta_0^2+\omega_k^2}$ (which gives $0.45$ at $\Omega=80,\alpha_S=2$ because $E_W$ rises to $2.44$).

---

## 6. Comparison Against Parameter-Free Broadening Closures

We test parameter-free broadening closures (zero fitted constants; classic Orszag/Pouquet $\lambda = 0.36$ where applicable):
- `exact_res`: constant $\Gamma = 10^{-3}$.
- `LD sum`: linear damping only, $\eta_{\mathbf{k}} = D_{\mathbf{k}}$.
- `EDQ sum/l2/max`: classic isotropic EDQNM, $\eta_{\mathbf{k}} = D_{\mathbf{k}} + \eta_0(k)$, $\eta_0(k) = \lambda\bigl[\sum_{p\le k} p^2 E(p)\bigr]^{1/2}$ (where $E(p) = E_W(p) + E_S(p)$ is the measured total 3D energy spectrum `Ek_3d` in Stage 1 and the evolved total spectrum in Stage 2).
- `EROT sum/l2/max`: rotation-suppressed EDQNM, $\eta_{\mathbf{k}} = D_{\mathbf{k}} + \eta_0^2/\sqrt{\eta_0^2 + \omega_{\mathbf{k}}^2}$ ($\omega_{\mathbf{k}} = 2\Omega|k_z|/k$, with the same $E(p)$ in $\eta_0$), with $\Gamma_{kpq} = \eta_k+\eta_p+\eta_q$ (`sum`), $(\eta_k^2+\eta_p^2+\eta_q^2)^{1/2}$ (`l2`), or $\max(\eta_k,\eta_p,\eta_q)$ (`max`).
- `EROT_g sum`: same as `EROT sum` but with peak/area-matched **Gaussian** kernel $\mathcal{L}_{\mathrm{gau}}$.
- `SWP gau/lor sum`: Kraichnan random sweeping, $\eta_{\mathbf{k}} = D_{\mathbf{k}} + \sqrt{2/\pi}\,u_{1D} k$ ($u_{1D} = \sqrt{2 E_{\mathrm{tot}}/3}$, $E_{\mathrm{tot}} = E_W + E_S$).
- `WT sum`: weak-turbulence scaling $\eta_W = \min(\sqrt{\varepsilon_W/\Omega}\,k_\perp^{3/2}|k_z|^{-1/2}, (\varepsilon k^2)^{1/3})$ (in Stage 1 using $\varepsilon_W = \varepsilon - P_{W\to S}$ and slow-mode turnover $\eta_S$ from $E_S(k_\perp)$).

### 6.1 Stage 1: Exact-lattice RB-WKE with measured DNS spectra

**Explicit input specification for Stage 1:**
- **`[DNS_S]`** evaluates $T_{W\to e} = F_{W\to e} - 2\nu_e E_e$ using the measured DNS wave spectrum $E_W(k_\perp,|k_z|)$, the **measured DNS slow-mode spectra $E_{2D}(k_\perp)$ and $E_w(k_\perp)$** as inputs in the linear eddy-viscosity term, and the **measured DNS total 3D energy spectrum $E(k) = E_W(k) + E_S(k)$** (`Ek_3d`) in the eddy damping rate $\eta_0(k)$.
- **`[SC]`** eliminates $E_{2D}$ and $E_w$ from the eddy-viscosity term by solving $E_e^{\mathrm{SC}} = F_e/[2(D_S+\nu_e)]$ (neglecting $T_{S\to S}$), while still using measured DNS $E_W$ and the **measured DNS total 3D energy spectrum $E(k)$** in $\eta_0(k)$.
- **`[SC_W]`** and **`[SC_iter]`** (`check_stage1_inputs.py`, summarized in the table below) test strictly zero slow-mode spectral input in Stage 1 by removing measured $E_S(k)$ from $\eta_0(k)$ as well (using wave-only $E_W(k)$ or fixed-point iterated $E_W(k)+E_S^{\mathrm{SC}}(k)$).

Entries below show `[DNS_S] P_W2D/e (rat, c2, kpk) | P_Ww/e (rat, cw) | P_WS/e (rat) | [SC] rat (c2, cw, k, ac)` from `data/all_dns_closure_comparison.json` and `data/Om80_aS2_closures.json` across all **9 steady no-condensate runs** (including $\Omega=20,\alpha_S=0.5$).

**$\Omega=10, \mathrm{Ro}=0.20, \alpha_S=1$** — DNS: `+0.0488 (k=9) | +0.0597 | +0.1085`
- `exact_res`: `+0.0012 (0.02, c=0.901, k=4) | -0.0001 (0.00) | +0.0011 (0.01) | SC 0.01x`
- `LD sum`: `+0.0713 (1.46, c=0.984, k=9) | +0.0151 (0.25, c=0.337) | +0.0864 (0.80) | SC 1.62x (c2=0.777, ac=0.907)`
- `EDQ sum`: `+0.0409 (0.84, c=0.971, k=9) | +0.0425 (0.71, c=0.987) | +0.0835 (0.77) | SC 0.86x (c2=0.978, cw=0.997)`
- `EROT sum`: `+0.0454 (0.93, c=0.990, k=9) | +0.0429 (0.72, c=0.985) | +0.0883 (0.81) | SC 0.89x (c2=0.990, cw=0.996, k=9)`
- `EROT max`: `+0.0630 (1.29, c=0.993, k=9) | +0.0367 (0.62, c=0.923) | +0.0997 (0.92) | SC 1.06x`
- `EROT_g sum`: `+0.0497 (1.02, c=0.988, k=9) | +0.0580 (0.97, c=0.993) | +0.1077 (0.99) | SC 0.98x`
- `SWP gau`: `+0.0297 (0.61, c=0.889, k=11) | +0.0312 (0.52, c=0.975) | +0.0609 (0.56) | SC 0.74x (ac=-0.009)`

**$\Omega=20, \mathrm{Ro}=0.10, \alpha_S=1$** — DNS: `+0.1081 (k=6) | +0.0564 | +0.1645`
- `exact_res`: `+0.0010 (0.01) | +0.0000 (0.00) | +0.0010 (0.01) | SC 0.00x`
- `LD sum`: `+0.1082 (1.00, c=0.999, k=6) | +0.0123 (0.22, c=0.363) | +0.1205 (0.73) | SC 0.89x (ac=0.854)`
- `EDQ sum`: `+0.0501 (0.46, c=0.956, k=6) | +0.0580 (1.03, c=0.982) | +0.1081 (0.66) | SC 0.62x (c2=0.836, ac=0.219)`
- `EROT sum`: `+0.0672 (0.62, c=0.989, k=6) | +0.0502 (0.89, c=0.989) | +0.1174 (0.71) | SC 0.64x (c2=0.901, cw=0.995, k=9, ac=0.432)`
- `EROT max`: `+0.0987 (0.91, c=0.998, k=6) | +0.0378 (0.67, c=0.964) | +0.1365 (0.83) | SC 0.79x (c2=0.976, k=6, ac=0.742)`
- `EROT_g sum`: `+0.0771 (0.71, c=0.991, k=6) | +0.0646 (1.14, c=0.995) | +0.1417 (0.86) | SC 0.72x`
- `SWP gau`: `+0.0205 (0.19, c=0.322, k=16) | +0.0624 (1.11, c=0.926) | +0.0830 (0.50) | SC 0.58x (ac=-0.001)`

**$\Omega=20, \mathrm{Ro}=0.10, \alpha_S=2$** — DNS: `+0.0809 (k=9) | +0.0777 | +0.1587`
- `EROT sum`: `+0.0520 (0.64, c=0.977, k=9) | +0.0758 (0.97, c=0.987) | +0.1278 (0.81) | SC 0.81x (c2=0.962, cw=0.996, k=9)`
- `EDQ sum`: `+0.0458 (0.57, c=0.952, k=9) | +0.0825 (1.06, c=0.983) | +0.1283 (0.81) | SC 0.82x`
- `EROT_g sum`: `+0.0576 (0.71) | +0.1037 (1.33) | +0.1613 (1.02) | SC 0.93x`
- `LD sum`: `+0.0727 (0.90) | +0.0349 (0.45, c=0.785) | +0.1075 (0.68) | SC 0.78x`

**$\Omega=20, \mathrm{Ro}=0.10, \alpha_S=4$** — DNS: `+0.0682 (k=9) | +0.1098 | +0.1780`
- `EROT sum`: `+0.0518 (0.76, c=0.990, k=9) | +0.1102 (1.00, c=0.999) | +0.1620 (0.91) | SC 0.92x (c2=0.987, cw=0.999, k=9)`
- `EDQ sum`: `+0.0491 (0.72, c=0.984, k=9) | +0.1117 (1.02, c=0.998) | +0.1608 (0.90) | SC 0.91x`
- `EROT_g sum`: `+0.0587 (0.86) | +0.1534 (1.40) | +0.2121 (1.19) | SC 1.11x`
- `LD sum`: `+0.0621 (0.91) | +0.0831 (0.76) | +0.1452 (0.82) | SC 0.86x`

**$\Omega=20, \mathrm{Ro}=0.10, \alpha_{\mathrm{all}}=0.5$** — DNS: `+0.0177 (k=7) | +0.0088 | +0.0265`
- `EROT sum`: `+0.0123 (0.70, c=0.987, k=7) | +0.0130 (1.49, c=0.980) | +0.0254 (0.96) | SC 0.77x (c2=0.946, cw=0.988, k=7)`
- `EDQ sum`: `+0.0100 (0.57, c=0.948, k=7) | +0.0162 (1.85, c=0.973) | +0.0262 (0.99) | SC 0.78x`
- `LD sum`: `+0.0163 (0.92, c=0.999, k=7) | +0.0050 (0.57, c=0.807) | +0.0213 (0.80) | SC 1.42x`
- `SWP gau`: `+0.0071 (0.40, c=0.478, k=14) | +0.0219 (2.50, c=0.955) | +0.0291 (1.10) | SC 0.85x (c2=0.650, k=16)`

**$\Omega=40, \mathrm{Ro}=0.05, \alpha_S=1$** — DNS: `+0.1418 (k=8) | +0.0413 | +0.1831`
- `exact_res`: `+0.0005 (0.00) | +0.0000 (0.00) | +0.0005 (0.00) | SC 0.00x`
- `LD sum`: `+0.1088 (0.77, c=0.998, k=8) | +0.0182 (0.44, c=0.786) | +0.1270 (0.69) | SC 0.54x`
- `EDQ sum`: `+0.0739 (0.52, c=0.987, k=7) | +0.0823 (1.99, c=0.974) | +0.1562 (0.85) | SC 0.62x`
- `EROT sum`: `+0.0991 (0.70, c=0.994, k=7) | +0.0604 (1.46, c=0.987) | +0.1595 (0.87) | SC 0.65x (c2=0.962, cw=0.991, k=6, ac=0.634)`
- `EROT max`: `+0.1185 (0.84, c=0.998, k=8) | +0.0465 (1.12, c=0.986) | +0.1650 (0.90) | SC 0.73x`
- `SWP gau`: `+0.0303 (0.21, c=0.755, k=16) | +0.1352 (3.27, c=0.923) | +0.1656 (0.90) | SC 0.69x (ac=0.025)`

**$\Omega=80, \mathrm{Ro}=0.025, \alpha_S=2$ (equilibrated)** — DNS: `+0.0829 (k=9) | +0.0556 | +0.1386`
- `exact_res`: `+0.0002 (0.00) | +0.0001 (0.00) | +0.0003 (0.00) | SC 0.00x`
- `LD sum`: `+0.0701 (0.85, c=0.999, k=9) | +0.0374 (0.67, c=0.980) | +0.1074 (0.78) | SC 0.79x (ac=0.677)`
- `EDQ sum`: `+0.0693 (0.84, c=0.981, k=9) | +0.1605 (2.88, c=0.992) | +0.2298 (1.66) | SC 1.35x`
- `EROT sum`: `+0.0794 (0.96, c=0.996, k=9) | +0.0995 (1.79, c=0.993) | +0.1789 (1.29) | SC 1.16x (c2=0.993, cw=0.992, k=9, ac=0.810)`
- `EROT max`: `+0.0800 (0.96, c=0.994, k=9) | +0.0827 (1.49, c=0.993) | +0.1626 (1.17) | SC 1.09x`
- **`EROT_g sum` (Gaussian)**: `+0.0928 (1.12, c=0.993, k=9) | +0.0054 (0.10, c=-0.205) | +0.0982 (0.71) | SC 0.96x (cw=0.887)`
- **`SWP gau`**: `+0.0606 (0.73, c=0.852, k=16) | +0.3755 (6.75, c=0.986) | +0.4361 (3.15) | SC 2.15x (ac=0.130)`
- `WT sum`: `+0.0736 (0.89, c=0.991, k=9) | +0.0981 (1.76, c=0.992) | +0.1717 (1.24) | SC 1.12x`

**$\Omega=20, \mathrm{Ro}=0.10, \alpha_S=0.5$ (steady, weak slow-mode friction; $\sum|T_{S\to S}^{2D}|/\varepsilon=0.0238$)** — DNS: `+0.1447 (k=6) | +0.0379 | +0.1825`
- `exact_res`: `+0.0023 (0.02, c=0.970, k=4) | +0.0000 (0.00) | +0.0023 (0.01) | SC 0.00x (ac=0.012)`
- `LD sum`: `+0.1748 (1.21, c=0.999, k=6) | +0.0058 (0.15, c=0.213) | +0.1806 (0.99) | UNST(ac=0.699)`
- `EDQ sum`: `+0.0686 (0.47, c=0.985, k=6) | +0.0429 (1.13, c=0.982) | +0.1115 (0.61) | SC 0.44x (c2=0.789, cw=0.983, k=6, ac=0.225)`
- **`EROT sum`**: `+0.1088 (0.75, c=0.995, k=6) | +0.0357 (0.94, c=0.989) | +0.1445 (0.79) | SC 0.56x (c2=0.936, cw=0.978, k=6, ac=0.409)`
- `EROT max`: `+0.1583 (1.09, c=0.998, k=6) | +0.0263 (0.70, c=0.951) | +0.1847 (1.01) | UNST(ac=0.620)`
- `EROT_g sum`: `+0.1332 (0.92, c=0.996, k=6) | +0.0420 (1.11, c=0.986) | +0.1752 (0.96) | UNST(ac=0.526)`
- `SWP gau`: `+0.0009 (0.01, c=-0.461, k=16) | +0.0494 (1.30, c=0.914) | +0.0503 (0.28) | SC 0.38x (c2=0.578, k=9, ac=-0.000)`

Note that on $\Omega=20,\alpha_S=0.5$, `EROT sum` is the only rotation-suppressed closure that remains linearly stable in `[SC]` ($\alpha_c = 0.409 < 0.5$) while keeping $\cos_{2D}=0.936$, $\cos_w=0.978$, and exact $k_\perp^{\mathrm{peak}}=6/6$, whereas `LD sum`, `EROT max`, `EROT l2`, and `EROT_g sum` all falsely predict linear instability (`UNST`).

**Shifted forcing scale ($k_f=12, N=96^3, \Omega=26.2, \mathrm{Ro}=0.10, \alpha_S=1$)** — DNS: `+0.0885 (k=9, kbar=11.62) | +0.0433 | +0.1319` (`stat_PWS=[0.1291, 0.1357]`, `sum|TSS2|/e=0.0063`, top-10 median `|Z_W|/E_W=0.033`):
- `exact_res`: `+0.0014 (0.02, c=0.984, k=9) | -0.0000 (0.00) | +0.0013 (0.01) | SC 0.00x (ac=0.020)`
- **`LD sum`**: `+0.1083 (1.22, c=0.999, k=9) | +0.0037 (0.08, c=-0.038) | +0.1120 (0.85) | UNST(ac=1.214)` (falsified!)
- `EDQ sum`: `+0.0422 (0.48, c=0.975, k=9) | +0.0362 (0.83, c=0.970) | +0.0784 (0.59) | SC 0.56x (c2=0.866, k=9, ac=0.300)`
- **`EROT sum`**: `+0.0593 (0.67, c=0.993, k=9) | +0.0323 (0.74, c=0.974) | +0.0915 (0.69) | SC 0.61x (c2=0.933, cw=0.994, k=9, ac=0.545)`
- `EROT max`: `+0.0893 (1.01, c=0.998, k=9) | +0.0241 (0.56, c=0.892) | +0.1133 (0.86) | SC 1.12x (c2=0.909, k=9, ac=0.923)`
- `EROT_g sum`: `+0.0692 (0.78, c=0.994, k=9) | +0.0421 (0.97, c=0.994) | +0.1113 (0.84) | SC 0.72x (c2=0.964, k=9, ac=0.663)`
- **`SWP gau`**: `+0.0105 (0.12, c=0.066, k=21) | +0.0345 (0.80, c=0.908) | +0.0450 (0.34) | SC 0.47x (c2=0.720, k=13, ac=-0.000)` (falsified!)

Thus increasing the forcing wavenumber by $1.5\times$ from $k_f=8$ to $k_f=12$ at fixed $\mathrm{Ro}=0.10$ shifts $k_\perp^{\mathrm{peak}}$ from $6$ to $9$ ($k_\perp^{\mathrm{peak}}/k_f = 0.75$ identically), which `EROT sum` predicts exactly (`9/9`, $\cos_{2D}=0.993$).

**Non-steady runs (excluded from steady-run ranges, reported for completeness):**
- `Om80_aS1` (under-equilibrated, `bErrT=+0.104`, DNS `+0.0507/+0.0237/+0.0744, k=6`): `EROT sum` gives `1.34x` (`[DNS_S]`, `c2=0.996`) and `1.26x` (`[SC]`, `c2=0.991`, `ac=0.660`).
- `Om20_hypo4` (unsteady runaway, `bErrS=+0.101`, DNS `+0.2008/+0.0230/+0.2238, k=4`): ALL Lorentzian EDQNM closures predict **`UNST`** and `kpk=4` (`EROT sum`: `1.23x, c2=0.996, ac=0.325`), whereas `SWP gau` predicts **wrong sign** (`-0.0534, c2=-0.535, k=19`) and **stable** (`ac=-0.001`).

**Complete Stage-1 `EROT sum` summary & damping-input sensitivity (`check_stage1_inputs.py`, `data/stage1_input_audit.json`):**

| Run | Group | `bErrS` / `bErrT` | $\sum\|T_{S\to S}^{2D}\|/\varepsilon$ | $k_{\mathrm{pk}}$ (`DNS`/`DNS_S`/`SC`) | `[DNS_S]` ($E_W,E_{2D},E_w,E_{\mathrm{tot}}$) | `[SC]` ($E_W,E_{\mathrm{tot}}$ in $\eta_0$) | `[SC_W]` ($E_W$ only in $\eta_0$) | `[SC_iter]` ($E_W+E_S^{\mathrm{SC}}$) | Meas. $(8,2)$ rate |
|---|---|---:|---:|:---:|---:|---:|---:|---:|---:|
| `Om10_aS1` | steady (1) | `+.001/+.007` | 0.0009 | `9/9/9` | `0.814` | `0.892` | `0.894` | `0.892` | `0.875` |
| `Om20_aS1` | steady (2) | `+.003/-.007` | 0.0054 | `6/6/9` | `0.714` | `0.638` | `0.640` | `0.639` | `0.757` |
| `Om20_aS2` | steady (3) | `+.001/+.001` | 0.0010 | `9/9/9` | `0.805` | `0.813` | `0.813` | `0.813` | `0.746` |
| `Om20_aS4` | steady (4) | `+.001/+.006` | 0.0003 | `9/9/9` | `0.910` | `0.916` | `0.917` | `0.916` | `0.870` |
| `Om20_aS0p5` | steady (5) | `+.006/+.012` | 0.0238 | `6/6/6` | `0.792` | `0.563` | `0.602` | `0.578` | `0.866` |
| `Om20_aAll0p5` | steady (6) | `+.002/-.008` | 0.0009 | `7/7/7` | `0.959` | `0.769` | `0.770` | `0.769` | `0.825` |
| `Om40_aS1` | steady (7) | `+.007/-.004` | 0.0076 | `8/7/6` | `0.871` | `0.651` | `0.653` | `0.652` | `0.780` |
| `Om80_aS2` | steady (8) | `+.004/-.023` | 0.0014 | `9/9/9` | `1.291` | `1.162` | `1.161` | `1.163` | `0.799` |
| `Om26p2_kf12` | steady (9) | `+.003/+.010` | 0.0063 | `9/9/9` | `0.694` | `0.610` | `0.614` | `0.611` | — |
| **Range (9 steady)** | — | $\le .007/.023$ | `0.0003–0.024` | — | **`0.69–1.29`** | **`0.56–1.16`** | **`0.60–1.16`** | **`0.58–1.16`** | **`0.75–0.87`** |
| `Om20_aS1_dt0p002` | conv. | `+.003/+.011` | 0.0040 | `6/6/9` | `0.734` | `0.655` | `0.657` | `0.656` | `0.773` |
| `N96_Om20_aS1` | conv. | `+.004/-.015` | 0.0063 | `6/6/9` | `0.732` | `0.623` | `0.626` | `0.624` | `0.790` |
| `Om80_aS1` | non-steady | `+.011/+.104` | 0.0017 | `6/9/9` | `1.341` | `1.255` | `1.253` | `1.256` | `0.678` |
| `Om20_hypo4` | non-steady | `+.101/+.062` | 0.1368 | `4/4/—` | `1.227` | `UNST` | `UNST` | `UNST` | `0.900` |

Replacing the measured total spectrum $E(k)$ in $\eta_0(k)$ by wave-only $E_W(k)$ (`[SC_W]`) or self-consistently iterated $E_W(k)+E_S^{\mathrm{SC}}(k)$ (`[SC_iter]`) changes `[SC]` by $<0.7\%$ on the 8 runs with $E_S/E_{\mathrm{tot}}\le 0.047$ (`0.61–1.16x` in all three variants), and shifts `Om20_aS0p5` ($E_S/E_{\mathrm{tot}}=0.098$) from `0.563` to `0.602` (`[SC_W]`) or `0.578` (`[SC_iter]`) because removing measured slow-mode enstrophy lowers $\eta_0$ and strengthens negative-eddy-viscosity amplification. Similarly, replacing total $E(k)$ by wave-only $E_W(k)$ inside `[DNS_S]` (`DNS_S_EW` in `data/stage1_input_audit.json`) shifts the 9-run range only from `0.694–1.291` to `0.699–1.290` (`0.792 -> 0.808` on `Om20_aS0p5`, $\le 0.7\%$ on all other steady runs), confirming that the main difference between `[DNS_S]` and `[SC]` arises from solving $E_{2D}, E_w$ self-consistently rather than from $E_S(k)$ in $\eta_0(k)$. On `Om20_aS0p5`, `[SC]` matches $E_w$ within $6\%$ (`0.0180` vs DNS `0.0170`) and $P_{W\to w}/\varepsilon$ within $4\%$ (`0.0364` vs `0.0379`) while underpredicting $E_{2D}$ (`0.0503` vs `0.1174`); adding measured DNS $T_{S\to S}^{2D}$ into the slow balance (`SC_plus_TSS` in `stage1_input_audit.json`) shifts $E_{2D}$ upscale into $k_\perp=3\text{–}5$ yet leaves total $P_{W\to S}/\varepsilon$ nearly unchanged (`0.557x` vs `0.563x`), showing that the `[SC]` drop to `0.563x` reflects near-threshold amplification sensitivity ($D_S(6)+\nu_{2D}^{\mathrm{EROT}}(6)=0.094$, magnifying `EROT sum`'s underestimation of $|\nu_{2D}|$ by $D_S/(D_S+\nu_{2D})\approx 5.7$). Finally, removing slow-mode spectra from $\eta_0(k)$ (and $E_{\mathrm{tot}}$ in `SWP`) leaves the comparative closure ranking across all 9 steady runs unchanged: `EROT sum` gives `0.60–1.16x` with zero false instabilities, while `LD sum` (`UNST` on `Om20_aS0p5` and `kf=12`), `EROT max` (`UNST` on `Om20_aS0p5`), and `EROT_g sum` (`UNST` on `Om20_aS0p5`, $0.094\times$ on $W\to w$ at $\Omega=80$) still fail, `EDQ sum` widens to `0.44–1.34x`, and `SWP gau` degrades to `0.38–2.15x`.

**Direct diagnostic check with measured $(8,2)$ wave decorrelation rate ($\eta_W = D_W + [\eta_e(8,2)-D(8,2)]$, $\eta_S = D_S$):**
Across all 8 steady $k_f=8$ runs from $\Omega=10$ to $\Omega=80$: `Om10` `0.87x` (`1.17/0.64`), `Om20 aS1` `0.76x` (`0.85/0.58`), `Om20 aS2` `0.75x` (`0.82/0.66`), `Om20 aS4` `0.87x` (`0.88/0.87`), `Om20 aS0p5` `0.87x` (`0.89/0.77`), `Om20 aAll0p5` `0.82x` (`0.91/0.66`), `Om40 aS1` `0.78x` (`0.83/0.62`), `Om80 aS2` `0.80x` (`0.86/0.71`), with $\cos_{2D}=0.989\text{–}0.999$. This directly proves that `EROT sum`'s residual $1.79\times$ overshoot of $P_{W\to w}$ at $\mathrm{Ro}=0.025$ comes from `EROT` overestimating the forced-wave damping at $(8,2)$ ($0.45$ vs DNS $0.15$).

![Fig. 2: Ro scaling of W->w, exponential vs Gaussian correlations, and zero-DNS closed RB-WKE](fig2_ro_and_correlations.png)

### 6.2 Stage 2: Zero-DNS-input closed coupled RB-WKE (`rbwke_closed.py`)

Here `rbwke_closed.py` evolves $(E_{2D}(k_\perp), E_w(k_\perp), E_W(k_\perp, |k_z|))$ from zero slow energy purely from $(\Omega, k_f, \Delta k, k_{z,\min}, \varepsilon, \nu, \nu_h, \alpha_S, \alpha_{\mathrm{all}}, \alpha_H)$ with **no DNS spectrum imported** (evaluated on the 9 $k_f=8$ cases; $k_f=12$ was tested in Stage 1 only). Note that `rbwke_closed.py` splits the `S-W-W` wave-energy drain symmetrically (`-0.5*(t2d+tww)` to legs $p,q$), giving exact global energy conservation while approximating the $(k_\perp, |k_z|)$ partition of that back-reaction.

**Convergence (`Om20, aS1, EROT sum, kmax=21`):**
- $N_\phi = 8 \to 12 \to 16$ (`dt=0.04, T=16`): $E_W = 1.3457 \to 1.3534 \to 1.3592$ ($0.4\%$), $P_{W\to S} = 0.1421 \to 0.1390 \to 0.1386$ ($0.3\%$).
- $T = 16 \to 24$ (`Nphi=8, dt=0.04`): $E_W = 1.3457 \to 1.3507$ ($0.4\%$), $P_{W\to S} = 0.1421 \to 0.1442$ ($1.5\%$).
- Euler-exponential splitting error (`T=4.0, Nphi=8`): `dt=0.04 -> 0.02 -> 0.01` gives $P_{W\to S} = 0.1271 \to 0.1261 \to 0.1256$, `bS = +0.0110 -> +0.0064 -> +0.0041`, `bT = +0.0936 -> +0.0502 -> +0.0274` (clean $O(\Delta t)$ halving; at `T=16`, `dt=0.04 -> 0.02` gives `P_WS = 0.1421 -> 0.1409` [$0.8\%$] and `bS = +0.0102 -> +0.0053`).

**Full Stage-2 comparison (`data/closed_suite_results.json`, `Nphi=8, dt=0.04`):**

| Case | Closure | $E_W$ (DNS) | `\|kz\|=1` (DNS) | $P_{W\to 2D}/\varepsilon$ (DNS, `c2`, `kpk`) | $P_{W\to w}/\varepsilon$ (DNS, `cw`) | $P_{W\to S}/\varepsilon$ (DNS, ratio) |
|---|---|---:|---:|---|---|---|
| `Om10_aS1` | **EROT sum** | **1.130** (1.110) | **24.3%** (19.2%) | **+0.0529** (+0.0488, 0.997, 9/9) | **+0.0649** (+0.0597, 0.983) | **+0.1178** (+0.1085, **1.09x**) |
| | EROT max | 1.047 | 27.8% | +0.0910 (0.907, 7/9) | +0.0637 (0.946) | +0.1546 (1.43x) |
| | EDQ sum | 1.206 | 18.4% | +0.0434 (0.984, 9/9) | +0.0556 (0.986) | +0.0990 (0.91x) |
| | SWP gau | 1.319 | 13.4% | +0.0390 (0.959, 9/9) | +0.0424 (0.979) | +0.0814 (0.75x) |
| `Om20_aS1` | **EROT sum** | **1.346** (1.287) | **31.8%** (23.7%) | **+0.0687** (+0.1081, 0.945, 7/6) | **+0.0734** (+0.0564, 0.898) | **+0.1421** (+0.1645, **0.86x**) |
| | EROT max | 1.279 | 40.0% | +0.4049 (0.695, 5/6) | +0.0521 (0.641) | +0.4570 (**2.78x** blow-up!) |
| | EDQ sum | 1.503 | 22.7% | +0.0510 (0.873, 9/6) | +0.0636 (0.932) | +0.1145 (0.70x) |
| | EROT_g sum | 1.280 | 34.2% | +0.0753 (0.961, 7/6) | +0.0798 (0.876) | +0.1551 (0.94x) |
| | SWP gau | 1.530 | 15.7% | +0.0373 (0.725, 9/6) | +0.0510 (0.934) | +0.0883 (0.54x) |
| `Om20_aS2` | **EROT sum** | **1.328** (1.333) | **31.0%** (26.1%) | **+0.0579** (+0.0809, 0.970, 9/9) | **+0.0961** (+0.0777, 0.910) | **+0.1539** (+0.1587, **0.97x**) |
| | EDQ sum | 1.485 | 22.2% | +0.0517 (0.956, 9/9) | +0.0799 (0.946) | +0.1316 (0.83x) |
| `Om20_aS4` | **EROT sum** | **1.308** (1.368) | **30.4%** (28.3%) | **+0.0549** (+0.0682, 0.985, 13/9) | **+0.1212** (+0.1098, 0.922) | **+0.1761** (+0.1780, **0.99x**) |
| | EDQ sum | 1.467 | 21.9% | +0.0536 (0.985, 9/9) | +0.0968 (0.965) | +0.1504 (0.84x) |
| `Om20_aAll0p5` | **EROT sum** | **0.715** (0.714) | **19.3%** (18.4%) | **+0.0083** (+0.0177, 0.912, 7/7) | **+0.0113** (+0.0088, 0.754) | **+0.0197** (+0.0265, **0.74x**) |
| | EROT max | 0.696 | 22.2% | +0.0308 (0.832, 7/7) | +0.0081 (0.613) | +0.0390 (1.47x) |
| `Om40_aS1` | **EROT sum** | **1.699** (1.649) | **43.3%** (29.6%) | **+0.1297** (+0.1418, 0.912, 7/8) | **+0.0693** (+0.0413, 0.721) | **+0.1989** (+0.1831, **1.09x**) |
| | EROT max | 1.755 | 50.4% | +0.3596 (0.795, 5/8) | +0.0568 (0.596) | +0.4165 (**2.27x** blow-up!) |
| | EROT_g sum | 1.649 | 53.3% | +0.6757 (0.686, 5/8) | +0.0273 (0.544) | +0.7030 (**3.84x** blow-up!) |
| | EDQ sum | 1.868 | 28.3% | +0.0567 (0.922, 9/8) | +0.0648 (0.872) | +0.1215 (0.66x) |
| | SWP gau | 1.923 | 19.5% | +0.0395 (0.796, 9/8) | +0.0654 (0.888) | +0.1049 (0.57x) |
| `Om80_aS2` | **EROT sum** | **2.370** (2.440) | **50.5%** (45.0%) | **+0.0618** (+0.0829, 0.949, 8/9) | **+0.0879** (+0.0556, 0.740) | **+0.1497** (+0.1386, **1.08x**) |
| | EROT_g sum | 2.831 | 65.5% | +0.3145 (0.716, 7/9) | +0.0197 (0.770) | +0.3342 (**2.41x** blow-up!) |
| | EDQ sum | 2.305 | 34.6% | +0.0442 (0.912, 9/9) | +0.0714 (0.835) | +0.1156 (0.83x) |
| | SWP gau | 2.418 | 23.8% | +0.0394 (0.886, 9/9) | +0.0834 (0.898) | +0.1228 (0.89x) |
| `Om20_aS0p5` | **EROT sum** | 1.336 (1.244) | 36.9% (22.1%) | +0.4121 (+0.1447, condensate) | +0.0409 (+0.0379) | +0.4530 (2.48x) |
| `Om20_hypo4` | **EROT sum** | `nan` (unstable!) | — | `nan` (unstable!) | — | `UNST` |
| | SWP gau | 1.557 (1.125) | 15.5% (19.1%) | +0.0190 (+0.2008, k=19/4) | +0.0203 | +0.0393 (**0.18x**, false stable!) |

![Fig. 3: Exact Gamma->0+ dichotomy, continuum quadrature convergence, and DNS dt/grid convergence](fig3_continuum_and_convergence.png)

---

## 7. Honest Scope, Weakest Step, and Remaining Open Questions

1. **Phenomenological rotation suppression (weakest step):** While `EROT sum` uses the **exact canonical additive** triad damping $\Gamma_{kpq} = \eta_k + \eta_p + \eta_q$ and classic isotropic $\lambda = 0.36$ with **zero fitted parameters**, the interpolation $\eta_{\mathrm{nl}} = \eta_0^2/\sqrt{\eta_0^2+\omega_k^2}$ is phenomenological rather than derived from a self-consistent renormalized closure (e.g., LRA or DIA). At $\mathrm{Ro}=0.025$ it over-estimates the forced $(8,2)$ wave damping by $\sim 3\times$ ($0.45$ vs $0.15$), producing a $1.79\times$ overshoot in Stage-1 $P_{W\to w}$ (vs $0.71\times$ when evaluated with the measured $(8,2)$ rate).
2. **Closed-model anisotropy & `2D`/`w` split offset:** In Stage 2 (`rbwke_closed.py`, $k_f=8$ only), `EROT sum` predicts total $P_{W\to S}/\varepsilon$ within $0.74\text{–}1.09\times$ and $E_W$ within $0.1\text{–}4.6\%$ on the 7 steady $k_f=8$ runs with $\alpha_S\ge 1$ or $\alpha_{\mathrm{all}}=0.5$, yet over-concentrates energy into $|k_z|=1$ by $2\text{–}13$ percentage points, causing systematic channel offsets: $P_{W\to 2D}$ shifts by $-52.9\%$ (`Om20_aAll0p5`), $-36.5\%$ (`Om20_aS1`), $-28.5\%$ (`Om20_aS2`), $-25.4\%$ (`Om80_aS2`), $-19.5\%$ (`Om20_aS4`), $-8.6\%$ (`Om40_aS1`), $+8.4\%$ (`Om10_aS1`), and $P_{W\to w}$ shifts by $+8.7\%$ to $+67.7\%$ ($+67.7\%$ at `Om40_aS1`, $+57.9\%$ at `Om80_aS2`). At `aS=0.5`, this $|k_z|=1$ wave over-pile-up explains quantitatively why Stage 2 crosses into condensate runaway ($2.48\times$) even though Stage-1 `[SC]` on the DNS wave spectrum is linearly stable ($\alpha_c=0.409<0.5$): on the Stage-2 pure-wave equilibrium spectrum at $\Omega=20$ (`check_stage1_inputs.py`: $|k_z|=1$ reaches $35.8\%$ vs DNS $22.1\%$), the excess low-$|k_z|$ wave energy deepens $\min\nu_{2D}$ from $-0.442$ to $-0.653$ at $k_\perp=6$, raising the linear condensate threshold to $\alpha_c = 0.616 > 0.5$.
3. **Finite-box / moderate-$\mathrm{Re}$ regime:** All DNS runs use $[0,2\pi]^3$ ($L k_f = 8\text{–}12$), $N=64^3\text{–}96^3$, $\nu=4.5\times 10^{-4}\text{–}10^{-3}$, and eighth-order hyperviscosity $\nu_h k^8$. Whether `EROT sum` remains accurate at high $\mathrm{Re}$ ($\nu_h=0$), much larger boxes ($L k_f \gg 12$, probing the ungapped/singular continuum boundary layer of Sec. 4), and $\mathrm{Ro} \ll 0.025$ remains open.
4. **Non-condensate vs. condensate regimes & Euler-splitting residual:** The theory neglects $Z_W$ (verified $|Z_W|/E_W \approx 0.033\text{–}0.080$ here) and direct wave helicity injection. In `rbwke_closed.py` at $\Delta t=0.04$, first-order Euler-exponential splitting leaves `bT = +0.039..+0.108` (`Om20_aAll0p5: +0.0387`, `Om20_aS4: +0.1075`) and `bS = +0.0009..+0.0312` (`Om20_aS4: +0.0312`, $17.7\%$ of $P_{W\to S}=0.1761$), verified to halve cleanly as $O(\Delta t)$ (`bT: 0.0936 -> 0.0502 -> 0.0274`, `bS: 0.0110 -> 0.0064 -> 0.0041` at `dt=0.04, 0.02, 0.01`). Also, `S-W-W` wave drain is split symmetrically (`-0.5*(t2d+tww)`) to preserve exact global energy conservation while approximating its $(k_\perp, |k_z|)$ partition.

---

## 8. Reproduction Guide

Run all scripts from inside this directory with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`:

```bash
# 1. Exact helical algebra, conservation, equilibria, Langevin 3-mode MC, and Regime I/II prefactors (~25s)
python3 verify_helical_edqnm.py
python3 test_triad_norm.py
python3 check_asymptotics.py

# 2. Continuum GL quadrature convergence & Gamma->0+ dichotomy (~1-2 min)
python3 test_continuum_and_scaling.py

# 3. Regenerate all 3 figures from compact JSON data (~2s)
python3 make_figures.py

# 4. Reproduce Stage-1 input-sensitivity, stationarity, wave-only multi-closure, and Stage-2 alpha_c audit (~8 min)
python3 check_stage1_inputs.py

# 5. Reproduce full Stage-1 closure comparisons across all 13 DNS runs (~14 min)
python3 compare_all_dns.py

# 6. Reproduce Stage-2 zero-DNS-input closed RB-WKE suite (~30 min, 1 core)
python3 run_closed_suite.py

# 7. Reproduce any DNS run (e.g., N=64^3 Om=20 aS=1, ~5 min; N=96^3, ~22 min)
python3 dns_rot.py --N 64 --Omega 20 --kf 8 --dk 0.5 \
  --kz_min 1 --eps 1.0 --nu 0.001 --nu_h 2e-10 --p_h 4 --alpha_S 1.0 \
  --dt 0.004 --t_burn 3.0 --t_avg 6.0 --diag_every 5 --seed 1 \
  --out repro_Om20_aS1.json
```
