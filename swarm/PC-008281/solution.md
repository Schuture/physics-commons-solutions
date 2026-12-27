# Energy Supply to Slow Modes in Rotating Turbulence Without a Condensate (PC-008281)

## 1. Executive Summary

We resolve what nonlinear triadic interactions supply horizontal kinetic energy $E_{2D,h}(k_\perp)$ to the vertically invariant ($k_z = 0$) slow manifold in strictly 3D-forced ($k_z \neq 0$ only), triply periodic incompressible rotating turbulence when a box-scale 2D condensate ($k_\perp = 1$) is absent—either suppressed by large-scale damping (uniform linear Ekman drag, low-$k_\perp$ Ekman drag, or $k_\perp^{-4}$ hypoviscosity) or during undamped pre-condensate transient growth from pure 3D wave turbulence—across a decade of forcing Rossby numbers $Ro_\epsilon = (\epsilon k_f^2)^{1/3}/(2\Omega) \in [0.0363, 0.2904]$ ($\Omega \in \{5, 10, 20, 40\}$) and resolutions $64^3 \to 96^3 \to 128^3$.

Combining **19 direct numerical simulations** (compiled C + FFTW3 + OpenMP pseudospectral solver with exact Coriolis/dissipation integrating-factor RK3 and exact helical triadic diagnostics verified to $<10^{-14}$) with an **exact analytical broadened wave-kinetic (EDQNM) closure** derived from Navier–Stokes for a distributed (non-condensate) 2D spectrum $E_h(\mathbf{k}_\perp)$, we establish four quantitative findings:

1. **Two-stage physical mechanism (spontaneous 3D–3D wave beating $\to$ induced homochiral negative eddy viscosity + opposing heterochiral extraction):**
   - Exact helical projection of the triadic transfer $T_{3D\to 2D,h}(\mathbf{k}_\perp)$ into a distributed slow spectrum yields a closed-form broadened wave-kinetic equation (Section 2) with exact Gibbs detailed balance ($<3\times 10^{-16}$) and exact Greenspan/Waleffe vanishing at $\Delta\omega = 0$ ($0.000$ to machine precision).
   - It separates into two competing processes:
     - **Spontaneous 3D–3D wave beating** ($\propto E_{3D}^2$, strictly positive for *both* homochiral and heterochiral triads), which requires no pre-existing 2D flow; and
     - **Induced 2D–3D wave scattering** ($\propto E_h(\mathbf{k}_\perp) E_{3D}$), which acts as a **helicity-conserving negative eddy viscosity** ($>0$, proportional to $-\partial_p [p E_{3D}(p)]$) in the **homochiral** channel ($s_p = s_q$) and as a **positive eddy drag** ($<0$) in the **heterochiral** channel ($s_p = -s_q$).
   - **Exact heterochiral sign-flip crossover verified directly in undamped pre-condensate transients:** In our 4-run undamped pre-condensate transient ensemble (`trans_om10_s1/s2`, `trans_om20_s1/s2`, $E_{k1}/E_{2D,h} \le 0.020$), early growth ($E_{2D,h} = 0.005\text{–}0.011 \ll E_{3D}$) exhibits **positive transfer in both channels** ($f_{\text{hom}} = +0.724\pm 0.112$, $f_{\text{het}} = +0.276$ at $\Omega=10$; $f_{\text{hom}} = +0.771\pm 0.073$, $f_{\text{het}} = +0.229$ at $\Omega=20$), proving spontaneous 3D–3D beating initiates the slow spectrum. Once modal $E_h(\mathbf{k}_\perp)$ exceeds $E_{3D}(\mathbf{p})$ (mid-to-late transient, still pre-condensate with $E_{k1}/E_{2D,h} = 0.007\text{–}0.019$), heterochiral transfer **flips sign to negative** ($f_{\text{het}} = -0.250 \to -0.325$ at $\Omega=10$; $-0.157 \to -0.259$ at $\Omega=20$) while induced homochiral transfer carries $>100\%$ of the net supply ($f_{\text{hom}} = 1.250 \to 1.325$ and $1.157 \to 1.259$).
   - In all steady/quasi-steady damped condensate-free states (uniform Ekman drag, low-$k$ Ekman drag, $k_\perp^{-4}$ hypoviscosity, pure Laplacian viscosity, $k_f = 9$), **homochiral 3D–3D–2D triads supply $104\%\text{–}197\%$ of the net $3D\to 2D$ horizontal input**, partially offset by heterochiral forward extraction ($-4\%\text{ to }-97\%$), which is progressively quenched by rapid rotation ($|f_{\text{het}}|$ drops monotonically from $0.287 \to 0.198 \to 0.146 \to 0.098$ under Ekman drag and $0.966 \to 0.520 \to 0.195 \to 0.042$ under hypoviscosity as $Ro_\epsilon$ decreases from $0.290 \to 0.036$).

2. **Near-resonant triads quantitatively account for the net slow-mode supply—with a crucial analytical distinction between kinematic near-resonance ($|\Delta\omega|/(2\Omega) \ll 1$) and dynamical broadening ($|\Delta\omega| \lesssim \Gamma_{\text{DNS}}$):**
   - Across the entire Rossby-number sweep ($Ro_\epsilon = 0.290 \to 0.036$) and all damping types (uniform Ekman, hypoviscosity, low-$k$ Ekman, pure Laplacian viscosity, $k_f=9$, and mid/late undamped transients), **triads in the frequency-ratio near-resonant band $|\Delta\omega| \le 0.10\,(2\Omega)$ account for $83.4\%\text{–}101.1\%$ of net $T_{3D\to 2D,h}$ under Ekman drag** ($0.834 \pm 0.032$ at $\Omega=5$, $0.924 \pm 0.006$ at $\Omega=10$ [$64^3$], $0.914 \pm 0.032$ [$96^3$], $1.011 \pm 0.068$ [$128^3$], $0.905 \pm 0.020$ at $\Omega=20$, $0.966 \pm 0.022$ at $\Omega=40$), **$75.1\%\text{–}155.0\%$ under hypoviscosity**, and **$92.8\%\text{–}102.5\%$ in mid/late undamped pre-condensate transients** (values $>100\%$ occur because off-resonant $|\Delta\omega| > 0.10\,(2\Omega)$ heterochiral triads are net negative).
   - **Key bandwidth scaling discovery (Greenspan–Waleffe–Lorentzian cancellation):** Because exact resonance $\Delta\omega = 0$ vanishes via $(p - q)^2$ while homochiral detuning is $\Delta\omega_{\text{hom}} = 2\Omega (|p_z|/(pq)) |p - q|$, the coupling zero cancels the $1/\Delta\omega^2$ Lorentzian tail:
     $$
     (p - q)^2 \frac{\Gamma}{\Gamma^2 + \Delta\omega_{\text{hom}}^2} = \left(\frac{p q}{2\Omega |p_z|}\right)^2 \frac{\Gamma\,\Delta\omega_{\text{hom}}^2}{\Gamma^2 + \Delta\omega_{\text{hom}}^2}.
     $$
     Consequently, transfer is suppressed at $|\Delta\omega| \ll \Gamma$ and builds flatly out to the **kinematic scale-separation detuning ceiling** $\Delta\omega_{\text{geom}} \sim 2\Omega (|p_z|/p)(k_\perp/q) \ll 2\Omega$. In direct confirmation, the median transfer detuning $\Delta\omega_{50}$ scales **nearly linearly with $2\Omega$** rather than with the measured wave decorrelation rate $\Gamma_{\text{DNS}}$:
     - Under uniform Ekman drag: $\Delta\omega_{50}/(2\Omega) = 0.0556, 0.0445, 0.0466, 0.0434$ (mean $0.0475 \pm 0.0056$; power law $\Delta\omega_{50} \propto \Omega^{0.90}$), while $\Gamma_{\text{DNS}}$ *decreases* ($2.25 \to 2.61 \to 1.89 \to 0.87$).
     - Hence the fraction strictly within $|\Delta\omega| \le \Gamma_{\text{DNS}}$ drops sharply from **$1.235$ ($\Omega=5$) $\to 1.021$ ($\Omega=10$) $\to 0.492$ ($\Omega=20$) $\to 0.038$ ($\Omega=40$)** even while **$96.6\%$ of net transfer at $\Omega=40$ remains inside $|\Delta\omega| \le 0.10\,(2\Omega)$**! Thus near-resonant triads in the asymptotic sense $|\Delta\omega|/(2\Omega) \ll 1$ quantitatively account for the net supply, whereas a narrow dynamical-linewidth cutoff $|\Delta\omega| \le \Gamma_{\text{DNS}}$ misses the kinematic plateau $\Gamma_{\text{DNS}} < |\Delta\omega| \lesssim 2\Omega k_\perp/p$ at small $Ro$.

3. **Nonlocal injection directly into inverse-cascade scales coexisting with 2D–2D inverse transfer:**
   - Rather than injecting exclusively locally at $k_\perp \approx k_f$, **$73.5\%\text{–}96.9\%$** of $T_{3D\to 2D,h}$ at $Ro_\epsilon \le 0.145$ enters directly at $k_\perp < k_f$ (with **$57\%\text{–}87\%$** from strictly scale-nonlocal triads $k_\perp < \frac{1}{2}\min(p,q)$ in damped $\Omega = 10\text{–}20$ runs), while 2D–2D horizontal interactions simultaneously carry a negative inverse-cascade flux $\Pi_{2D\to 2D,h}(k_\perp)$ peaking at $10\%\text{–}34\%$ of $T_{3D\to 2D,h}$ and supplying $58.2\%\text{–}71.8\%$ of $k_\perp = 1$ energy in steady $\Omega = 10\text{–}20$ Ekman runs ($65.9\%$ $64^3$, $58.2\%$ $96^3$, $71.8\%$ $128^3$, $69.8\%$ `om20_ekman`; $30.9\%$ `om40_ekman`; $-2.4\%$ `om5_ekman`) and $86.0\%\text{–}98.7\%$ under hypoviscosity/low-$k$ Ekman ($86.0\%$ `om5_hypo`, $96.0\%\text{–}98.7\%$ `om10..40_hypo`, $95.1\%$ `om10_eklow`).

4. **Zero-free-parameter analytical closure accuracy improves systematically at small $Ro$:**
   - Evaluating the broadened wave-kinetic (EDQNM) formula with the standard textbook Galilean-invariant eddy-damping constant $\lambda = 0.36$ on the exact DNS discrete lattice and spectra predicts $T_{3D\to 2D,h}^{\text{th}}/T_{3D\to 2D,h}^{\text{DNS}} = 0.61\text{–}0.71$ at moderate rotation ($Ro_\epsilon = 0.145\text{–}0.290$), tightening systematically to **$0.916$** (Ekman; homochiral ratio **$0.935$**, $\Delta\omega_{50}^{\text{th}} = 3.437$ vs DNS $3.474$, $1.1\%$ error; see §4.1 & §5 for the ongoing-growth time-averaging caveat on `om40_ekman`) and **$0.928$** (hypoviscosity; homochiral ratio **$1.062$**) at our most rapid rotation $Ro_\epsilon = 0.0363$ ($\Omega = 40$), and **$0.985$** in the condensate control run (`om10_cond_N64`). For comparison, using the raw Eulerian autocorrelation rate $\Gamma_{\text{DNS}}$ directly (`GDNS_ratio`) yields $0.92\text{–}1.02$ in weak-$E_{2D,h}$ undamped transients and $0.40\text{–}1.18$ under Ekman drag, but degrades to $-0.07/-0.36$ in high-$E_{2D,h}$ `om5/10_hypo` runs because Eulerian sweeping by strong 2D eddies inflates $\Gamma_{\text{DNS}}$ and over-broadens heterochiral extraction—confirming the physical necessity of Galilean-invariant strain-based eddy damping (§4.1).

---

## 2. Analytical Derivation: Broadened Wave-Kinetic Theory for a Distributed 2D Slow Spectrum

### 2.1 Exact Helical Basis and Triadic Transfer into $E_{2D,h}(\mathbf{k}_\perp)$

Consider incompressible Navier–Stokes in a triply periodic cube $[0, 2\pi]^3$ rotating at $\mathbf{\Omega} = \Omega\hat{\mathbf{e}}_z$:
$$
\partial_t \mathbf{u} + \boldsymbol{\omega} \times \mathbf{u} + 2\mathbf{\Omega} \times \mathbf{u} = -\nabla P + \mathbf{f}_{3D} + \mathbf{D}[\mathbf{u}], \qquad \nabla\cdot\mathbf{u} = 0,
$$
where $\boldsymbol{\omega} = \nabla\times\mathbf{u}$ and $\hat{\mathbf{f}}_{3D}(\mathbf{k}) \equiv 0$ whenever $k_z = 0$. For each nonzero wavevector $\mathbf{k} = (k_x, k_y, k_z)$ with $k = |\mathbf{k}|$ and $k_\perp = \sqrt{k_x^2 + k_y^2}$, define the right-handed Craya–Herring frame:
$$
\mathbf{e}_1(\mathbf{k}) = \frac{(-k_y, k_x, 0)}{k_\perp}, \qquad \mathbf{e}_2(\mathbf{k}) = \frac{(-k_x k_z, -k_y k_z, k_\perp^2)}{k k_\perp} \quad (k_\perp > 0),
$$
with $\mathbf{e}_1(0,0,k_z) = \mathrm{sgn}(k_z)\hat{\mathbf{e}}_x$, $\mathbf{e}_2(0,0,k_z) = \hat{\mathbf{e}}_y$. Defining the helical basis ($s \in \{+1, -1\}$)
$$
\mathbf{h}^s(\mathbf{k}) = \frac{\mathbf{e}_2(\mathbf{k}) - i s\,\mathbf{e}_1(\mathbf{k})}{\sqrt{2}},
$$
gives exact curl eigenvalues $i\mathbf{k}\times\mathbf{h}^s(\mathbf{k}) = s k\,\mathbf{h}^s(\mathbf{k})$, parity $\mathbf{h}^s(-\mathbf{k}) = \mathbf{h}^{s*}(\mathbf{k}) = \mathbf{h}^{-s}(\mathbf{k})$, reality $a_{-\mathbf{k}}^s = (a_{\mathbf{k}}^s)^*$ for $\hat{\mathbf{u}}(\mathbf{k}) = \sum_{s=\pm} a_{\mathbf{k}}^s \mathbf{h}^s(\mathbf{k})$, and exact Coriolis eigenfrequencies
$$
\mathcal{P}_{\mathbf{k}}\!\left(2\mathbf{\Omega}\times\mathbf{h}^s(\mathbf{k})\right) = -i\omega_{\mathbf{k}}^s\,\mathbf{h}^s(\mathbf{k}), \qquad \omega_{\mathbf{k}}^s = 2 s \Omega \frac{k_z}{k}.
$$

On the $k_z = 0$ slow manifold ($\omega_{\mathbf{k}}^s = 0$), $\mathbf{e}_1(\mathbf{k}_\perp,0)$ is purely horizontal and solenoidal while $\mathbf{e}_2(\mathbf{k}_\perp,0) = \hat{\mathbf{e}}_z$ is purely vertical:
$$
\hat{\mathbf{u}}(\mathbf{k}_\perp, 0) = u_h(\mathbf{k}_\perp)\mathbf{e}_1(\mathbf{k}_\perp,0) + u_z(\mathbf{k}_\perp)\hat{\mathbf{e}}_z, \qquad E_{2D,h} = \frac{1}{2}\sum_{\mathbf{k}_\perp \neq 0} |u_h(\mathbf{k}_\perp)|^2.
$$
Because 2D–2D coupling involving $u_z$ cannot force $u_h$ (for $k_z = p_z = q_z = 0$, $u_z \partial_z \mathbf{u} = 0$ and $(\mathbf{u}_{2D,h}\cdot\nabla)(u_z\hat{\mathbf{e}}_z) \parallel \hat{\mathbf{e}}_z \perp \mathbf{e}_1$), the exact nonlinear energy transfer into $E_{2D,h}(\mathbf{k}_\perp)$ splits cleanly into $T_{\text{tot},2D,h}(\mathbf{k}_\perp) = T_{2D\to 2D,h}(\mathbf{k}_\perp) + T_{3D\to 2D,h}(\mathbf{k}_\perp)$. Using the symmetrized Lamb vector, the exact 3D–3D–2D triadic transfer into $u_h(\mathbf{k}_\perp)$ is:
$$
T_{3D\to 2D,h}(\mathbf{k}_\perp) = \sum_{\substack{\mathbf{p}+\mathbf{q}=\mathbf{k}\\ p_z = -q_z \neq 0}} \sum_{s_p, s_q} \mathcal{T}_h(\mathbf{k}; \mathbf{p}, s_p; \mathbf{q}, s_q),
$$
$$
\mathcal{T}_h(\mathbf{k}; \mathbf{p}, s_p; \mathbf{q}, s_q) = -\frac{1}{2}(s_p p - s_q q)\,\mathrm{Re}\!\left[ u_h^*(\mathbf{k}_\perp)\,a_{\mathbf{p}}^{s_p} a_{\mathbf{q}}^{s_q}\, C_h(\mathbf{k}; \mathbf{p}, s_p; \mathbf{q}, s_q) \right],
$$
where $C_h \equiv \mathbf{e}_1(\mathbf{k})\cdot(\mathbf{h}^{s_p}(\mathbf{p})\times\mathbf{h}^{s_q}(\mathbf{q}))$ and $C_z \equiv \hat{\mathbf{e}}_z\cdot(\mathbf{h}^{s_p}(\mathbf{p})\times\mathbf{h}^{s_q}(\mathbf{q}))$.

**Exact resonant vanishing (Greenspan/Waleffe theorem):** The triad frequency detuning is
$$
\Delta\omega(\mathbf{p}, s_p; \mathbf{q}, s_q) = |\omega_{\mathbf{p}}^{s_p} + \omega_{\mathbf{q}}^{s_q}| = 2\Omega |p_z| \left|\frac{s_p}{p} - \frac{s_q}{q}\right|.
$$
Since $p_z \neq 0$, exact resonance $\Delta\omega = 0$ occurs if and only if $s_p = s_q$ and $p = q$, on which $(s_p p - s_q q) = s_p(p-q) \equiv 0$, so $\mathcal{T}_h \equiv 0$ identically for every exactly resonant triad.

### 2.2 Exact Triad Vertices and Broadened Wave-Kinetic (EDQNM) Closure

For an isolated unordered triad $\{\mathbf{k}=(\mathbf{k}_\perp,0), \mathbf{p}, \mathbf{q}=\mathbf{k}-\mathbf{p}\}$ with $u_z(\mathbf{k})=0$, the exact Navier–Stokes amplitude equations are:
$$
\partial_t u_h(\mathbf{k}) = A\,a_{\mathbf{p}}^{s_p} a_{\mathbf{q}}^{s_q} - \gamma_{\mathbf{k}} u_h(\mathbf{k}), \qquad
\partial_t a_{\mathbf{p}}^{s_p} = (i\omega_{\mathbf{p}}^{s_p} - \gamma_{\mathbf{p}}) a_{\mathbf{p}}^{s_p} + B\,u_h(\mathbf{k}) a_{\mathbf{q}}^{s_q*}, \qquad
\partial_t a_{\mathbf{q}}^{s_q} = (i\omega_{\mathbf{q}}^{s_q} - \gamma_{\mathbf{q}}) a_{\mathbf{q}}^{s_q} + C\,u_h(\mathbf{k}) a_{\mathbf{p}}^{s_p*},
$$
with exact vertices
$$
A = -(s_p p - s_q q) C_h, \qquad B = i k_\perp C_z^* - s_q q C_h^*, \qquad C = -i k_\perp C_z^* + s_p p C_h^*,
$$
satisfying exact detailed energy conservation $A + B^* + C^* \equiv 0$. Crucially, the horizontal 2D vorticity $i k_\perp u_h \hat{\mathbf{e}}_z$ enters $B$ and $C$ through $\pm i k_\perp C_z^*$. Using $g_\pm \equiv \mathbf{h}^{\pm*}(\mathbf{k})\cdot(\mathbf{h}^{s_p}(\mathbf{p})\times\mathbf{h}^{s_q}(\mathbf{q})) = (C_z \pm i C_h)/\sqrt{2}$ and the triangle identity $|g_{s_k}|^2 = \frac{Q^2}{8 k_\perp^2 p^2 q^2}(s_k k_\perp + s_p p + s_q q)^2$ (with $Q = |\mathbf{p}\times\mathbf{q}| = |\mathbf{k}\times\mathbf{p}|$), we obtain the exact geometric identity:
$$
\mathrm{Re}\!\left(i k_\perp C_z^* C_h\right) = \frac{1}{2}k_\perp\!\left(|g_+|^2 - |g_-|^2\right) = \frac{Q^2}{4 p^2 q^2}(s_p p + s_q q) \equiv R_{\mathbf{k}\mathbf{p}\mathbf{q}}^{s_p s_q}.
$$
Meanwhile, $\mathrm{Im}(i k_\perp C_z^* C_h) = k_\perp \mathrm{Re}(C_z^* C_h)$ is strictly **odd** under horizontal reflection of $\mathbf{p}_\perp$ across $\mathbf{k}_\perp$ (which leaves $p_\perp, |p_z|, q_\perp, |q_z|, \Delta\omega, |C_h|^2$, and $R$ invariant). Hence in any statistically axisymmetric, reflection-symmetric rotating turbulent flow ($E_{3D}^+(\mathbf{p}) = E_{3D}^-(\mathbf{p}) = E_{3D}(p_\perp, |p_z|)$, $\langle u_h^* u_z \rangle = 0$), the dispersive $\frac{\Delta\omega}{\Gamma^2 + \Delta\omega^2}$ term **cancels identically**, leaving a purely Lorentzian broadened wave-kinetic equation for the modal energy $E_h(\mathbf{k}_\perp) = \frac{1}{2}\langle |u_h(\mathbf{k}_\perp)|^2\rangle$:
$$
T_{3D\to 2D,h}^{\text{kin}}(\mathbf{k}_\perp) = \sum_{\substack{\mathbf{p}+\mathbf{q}=\mathbf{k}\\ p_z = -q_z \neq 0}} \sum_{s_p, s_q} \frac{2\Gamma_{\mathbf{k}\mathbf{p}\mathbf{q}}}{\Gamma_{\mathbf{k}\mathbf{p}\mathbf{q}}^2 + \Delta\omega^2} \Big[
\underbrace{(s_p p - s_q q)^2 |C_h|^2 E_{3D}(\mathbf{p}) E_{3D}(\mathbf{q})}_{\text{Spontaneous 3D--3D beating } (\ge 0)}
+ \underbrace{E_h(\mathbf{k})(s_p p - s_q q)\Big\{ (s_q q |C_h|^2 - R) E_{3D}(\mathbf{q}) - (s_p p |C_h|^2 - R) E_{3D}(\mathbf{p}) \Big\}}_{\text{Induced 2D--3D scattering}} \Big],
$$
where $\Gamma_{\mathbf{k}\mathbf{p}\mathbf{q}} = \eta_{\mathbf{k}} + \eta_{\mathbf{p}} + \eta_{\mathbf{q}}$ is the triad decorrelation rate. We verified every sign and factor of 2 independently by: (i) Monte Carlo stochastic Langevin integration of the 3-mode triad ODE ($0.2\%$ match), and (ii) exact Gibbs thermal-equilibrium detailed balance ($E_h = E_{3D} = T = \text{const} \implies T^{\text{kin}} = 0$ to $2.8\times 10^{-16}$ in `edqnm_theory.py`).

### 2.3 Three Analytical Predictions Tested Against DNS

In the scale-separated regime $k_\perp \ll p \approx q$:
1. **Homochiral channel ($s_p = s_q = s$):** $|C_h|^2 \to (\mathbf{e}_1(\mathbf{k})\cdot\hat{\mathbf{p}})^2 = O(1)$ while $R = O(k_\perp^2/p) \ll p|C_h|^2$, giving:
   $$
   T_{\text{hom}}^{\text{kin}}(\mathbf{k}; \mathbf{p}, \mathbf{q}) \approx \frac{2\Gamma}{\Gamma^2 + \Delta\omega_{\text{hom}}^2} (p - q)^2 (\mathbf{e}_1(\mathbf{k})\cdot\hat{\mathbf{p}})^2 \left[ E_{3D}(\mathbf{p})^2 + E_h(\mathbf{k}) \left(-\frac{\partial}{\partial p}\big[p E_{3D}(\mathbf{p})\big]\right) \right].
   $$
   Both spontaneous beating ($E_{3D}^2 > 0$) and induced scattering ($-\partial_p[p E_{3D}] > 0$ for any 3D spectrum steeper than $E_{3D}(p) \propto p^{-1}$) **reinforce positively**, generalizing Gomé & Frishman's (`arXiv:2509.18323`, `arXiv:2512.05253`) single-sign-helicity inverse mechanism from a monochromatic condensate to every wavenumber $\mathbf{k}_\perp$ of a broadband slow spectrum.
2. **Heterochiral channel ($s_p = -s_q = s$):** $(s_p p - s_q q) = s(p+q) \approx 2sp$, $\Delta\omega_{\text{het}} \approx 2|\omega_{\mathbf{p}}| = 4\Omega|p_z|/p$, and $|C_h|^2 = O(k_\perp^2/p^2)$, giving:
   $$
   T_{\text{het}}^{\text{kin}}(\mathbf{k}; \mathbf{p}, \mathbf{q}) \approx \frac{2\Gamma}{\Gamma^2 + (2\omega_{\mathbf{p}})^2} \, 4 p^2 |C_h|^2 E_{3D}(\mathbf{p}) \Big[ E_{3D}(\mathbf{p}) - E_h(\mathbf{k}) \Big].
   $$
   This predicts an **exact sign-flip threshold**: $T_{\text{het}} > 0$ when $E_h(\mathbf{k}_\perp) < E_{3D}(\mathbf{p})$ (early pre-condensate transient and high $k_\perp > k_f$), flipping to $T_{\text{het}} < 0$ (forward extraction) once $E_h(\mathbf{k}_\perp) > E_{3D}(\mathbf{p})$ (distributed inverse-cascade scales $k_\perp < k_f$), with $|T_{\text{het}}|$ progressively quenched as $\Omega$ increases because $\Delta\omega_{\text{het}} \approx 2|\omega_{\mathbf{p}}| \gg \Gamma$ outside the quasi-2D slow-wave layer $2|\omega_{\mathbf{p}}| \lesssim \Gamma$.
3. **Greenspan–Waleffe–Lorentzian bandwidth law:** Because $\Delta\omega_{\text{hom}} = 2\Omega |p_z| |p-q|/(pq)$ is strictly proportional to $|p-q|$, substituting $(p-q)^2$ yields:
   $$
   (p - q)^2 \frac{\Gamma}{\Gamma^2 + \Delta\omega_{\text{hom}}^2} = \left(\frac{p q}{2\Omega |p_z|}\right)^2 \frac{\Gamma\,\Delta\omega_{\text{hom}}^2}{\Gamma^2 + \Delta\omega_{\text{hom}}^2}.
   $$
   The exact-resonance zero suppresses $|\Delta\omega| \ll \Gamma$ as $(\Delta\omega/\Gamma)^2$ and cancels the Lorentzian $1/\Delta\omega^2$ decay for $\Gamma \ll |\Delta\omega| \le \Delta\omega_{\text{geom}}$, where $\Delta\omega_{\text{geom}} = 2\Omega(|p_z|/p)(k_\perp/q)$ is the kinematic triangle cutoff. At small $Ro$, the median transfer detuning $\Delta\omega_{50}$ therefore scales as $\Delta\omega_{50}/(2\Omega) \sim \langle |p_z|/p \rangle (k_\perp/k_f) = O(0.04\text{–}0.06)$ (linearly with $\Omega$), rather than pinning to $\Gamma_{\text{DNS}}$.

---

## 3. Numerical Method, Validation, and Convergence

### 3.1 Pseudospectral Solver and Exact Triadic Diagnostics (`rot_dns.c`)

We implemented a self-contained C + FFTW3 + OpenMP 3D rotating incompressible Navier–Stokes solver (`rot_dns.c`) in $[0, 2\pi]^3$ with:
- Strict spherical 2/3-dealiasing ($k \le k_{\max} = \lfloor (N-1)/3 \rfloor$: $k_{\max} = 21, 31, 42$ for $N = 64, 96, 128$).
- Exact linear propagator $E(\tau)\hat{\mathbf{u}}(\mathbf{k}) = e^{-d_{\mathbf{k}}\tau}[\cos(\omega_k\tau)\hat{\mathbf{u}}(\mathbf{k}) - \sin(\omega_k\tau)(\hat{\mathbf{k}}\times\hat{\mathbf{u}}(\mathbf{k}))]$ ($\omega_k = 2\Omega k_z/k$) combined with 3rd-order Kutta integrating-factor RK3 (IF-RK3), maintaining $4\Omega\Delta t \le 0.24\text{ rad}$ across all $\Omega$ to prevent wave phase aliasing.
- Strictly 3D stochastic white-in-time zero-helicity Gaussian forcing on $k_z \neq 0$, $|k - k_f| \le 0.5$ ($\epsilon = 0.5$, $k_f = 7.0$ [562 modes] and $k_f = 9.0$ [1074 modes]; zero forcing on $k_z = 0$).
- Baseline hyperviscosity $\nu_4 = 1.5\times 10^{-9}$ ($\nu_4 k^8 \le 2.5\times 10^{-3}$ for $k \le 6$, leaving the 2D inverse-cascade range nearly inviscid while decaying $E_{3D}(k_{\max})/E_{3D,\max}$ to $10^{-4}$ [$64^3$], $2.6\times 10^{-9}$ [$96^3$], and $2.1\times 10^{-13}$ [$128^3$]), plus a pure Laplacian viscosity control ($\nu = 5\times 10^{-3}, \nu_4 = 0$).
- Four large-scale damping configurations acting strictly on $k_z = 0$: uniform linear Ekman drag $d_{\text{LS}} = \gamma = 0.15$; hypoviscosity $d_{\text{LS}} = 4.0 k_\perp^{-4}$; low-$k$ Ekman drag $d_{\text{LS}} = 2.0$ for $k_\perp \le 2.5$; and zero large-scale damping (`none`) for both the 4-seed undamped pre-condensate transient ensemble and the condensate control.
- Exact snapshot-by-snapshot helical triadic transfer decomposition binning $\mathcal{T}_h(\mathbf{k}; \mathbf{p}, s_p; \mathbf{q}, s_q)$ across 64 detuning bins (bin 0: exact $\Delta\omega = 0$; bins 1–63: logarithmic in $\Delta\omega/(2\Omega) \in [10^{-4.5}, 10^{0.4}]$), chirality ($s_p = s_q$ vs $s_p = -s_q$), and scale locality ($k_\perp < 0.5\min(p,q)$ nonlocal, $0.5 \le k_\perp/\min(p,q) < 1$ mid, $k_\perp \ge \min(p,q)$ local), alongside exact 2D–2D horizontal flux $\Pi_{2D\to 2D,h}(k_\perp)$, box-scale energy fraction $E_{k1}/E_{2D,h}$ (where $E_{k1}$ denotes the unit-width $k_\perp = 1$ shell $|\mathbf{k}_\perp| < 1.5$, comprising $|\mathbf{k}_\perp| \in \{1, \sqrt{2}\}$), and interaction-picture 3D wave autocorrelation measuring $\Gamma_{\text{DNS}}$.

### 3.2 Built-in Exact Verification Tests (`./rot_dns --selftest`)

| Test | Quantity Checked | Measured Error | Pass Criterion |
|---|---|---:|---|
| 1. Linear inertial-wave dispersion | Exact Beltrami wave ($s=+1$, $\Omega=17.3$, 100 steps) | $6.058 \times 10^{-15}$ | $< 10^{-12}$ PASS |
| 2. Inviscid conservation ($\nu=\alpha=\epsilon=0$) | $\Delta E/E_0$ ($\Delta t=2\times 10^{-4} \to 10^{-4}$), $\Delta H/H_0$ | $1.441 \times 10^{-12}$ (order $2.94$); $3.579 \times 10^{-13}$ | $< 10^{-11}$ PASS |
| 3a. Greenspan/Waleffe exact resonance | $\sum_{\Delta\omega = 0} |\mathcal{T}_h|$ (all 19 DNS runs + selftest) | $0.000 \times 10^{0}$ | $< 10^{-14}$ PASS |
| 3b. Triad sum vs pseudospectral transfer | $\max_{k_\perp} |T_{\text{hom}} + T_{\text{het}} - T_{3D\to 2D,\text{dir}}|$ | $3.47 \times 10^{-18}$ (selftest); $\le 1.01 \times 10^{-14}$ (all 19 runs) | $< 10^{-12}$ PASS |
| 4. Exact 2D–2D invariants | $|\sum T_{2D\to 2D,h}|$, $|\sum k_\perp^2 T_{2D\to 2D,h}|$ | $8.30 \times 10^{-20}$, $8.88 \times 10^{-19}$ | $< 10^{-12}$ PASS |
| 5. EDQNM Gibbs detailed balance | $\max |T_{\text{spont}} + T_{\text{ind}}|/\max|T_{\text{spont}}|$ | $2.84 \times 10^{-16}$ (hom), $2.37 \times 10^{-16}$ (het) | $< 10^{-13}$ PASS |

### 3.3 Resolution ($64^3 \to 96^3 \to 128^3$) and Timestep ($\Delta t \to \Delta t/2$) Convergence Table

Reference steady-state condensate-free case: $\Omega = 10$ ($Ro_\epsilon = 0.1452$), $k_f = 7$, $\epsilon = 0.5$, $\nu_4 = 1.5\times 10^{-9}$, uniform Ekman drag $\gamma = 0.15$. Higher resolutions ($96^3$, $128^3$) are initialized by exact spectral zero-padding of the converged steady-state velocity field and equilibrated before averaging. Uncertainties are 5-block / jackknife standard errors.

| Run | $N^3$ ($k_{\max}$) | $\Delta t$ | $E_{3D}(k_{\max})/E_{3D,\max}$ | $E_{3D}$ | $E_{2D,h}$ | $T_{3D\to 2D,h}$ | $D_{2D,h}$ | Steady Res. | $f_{\text{hom}}$ | $f_{\text{nonloc}}$ | $\Delta\omega_{50}/(2\Omega)$ | $f(\Delta\omega \le 0.1\cdot 2\Omega)$ | EDQNM $T^{\text{th}}/T^{\text{DNS}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `om10_ekman_N64_ss` | $64^3$ (21) | 0.004 | $1.78\times 10^{-4}$ | 0.7399 | 0.2932 | $0.1000 \pm 0.0019$ | 0.0967 | 3.4% | $1.198 \pm 0.005$ | $0.646 \pm 0.015$ | 0.0445 | $0.924 \pm 0.006$ | 0.616 |
| `om10_ekman_N64_dt2` | $64^3$ (21) | 0.002 | $1.73\times 10^{-4}$ | 0.7439 | 0.2839 | $0.0932 \pm 0.0034$ | 0.0939 | 0.8% | $1.218 \pm 0.030$ | $0.676 \pm 0.021$ | 0.0439 | $0.949 \pm 0.027$ | 0.652 |
| `om10_ekman_N96` | $96^3$ (31) | 0.004 | $2.60\times 10^{-9}$ | 0.7424 | 0.2842 | $0.0972 \pm 0.0026$ | 0.0941 | 3.3% | $1.185 \pm 0.028$ | $0.653 \pm 0.028$ | 0.0444 | $0.914 \pm 0.032$ | 0.610 |
| `om10_ekman_N128` | $128^3$ (42) | 0.004 | $2.10\times 10^{-13}$ | 0.7438 | 0.2832 | $0.0872 \pm 0.0063$ | 0.0936 | 6.8% | $1.283 \pm 0.080$ | $0.682 \pm 0.045$ | 0.0420 | $1.011 \pm 0.068$ | 0.659 |

All primary observables ($E_{3D}, E_{2D,h}, f_{\text{hom}}, f_{\text{nonloc}}, \Delta\omega_{50}/(2\Omega), f(\Delta\omega \le 0.1\cdot 2\Omega)$, and EDQNM ratios) agree within $1\text{–}1.5\sigma$ across $64^3 \to 96^3 \to 128^3$ and $\Delta t = 0.004 \to 0.002$, with the high-$k$ spectrum dropping by 13 decades at $128^3$ and the steady-state 2D horizontal energy balance $T_{3D\to 2D,h} = D_\nu + D_{\text{LS}}$ closing to $0.8\%\text{–}3.4\%$ (and $6.8\%$ on the shorter 21-snapshot $128^3$ window, within $1.0\sigma$ of zero).

---

## 4. Main Quantitative Results Across Rossby Number, Damping Laws, and Transients

### 4.1 Rossby-Number Sweep ($Ro_\epsilon = 0.290 \to 0.036$) Under Ekman Drag and Hypoviscosity

| Run | $\Omega$ | $Ro_\epsilon$ | $E_{2D,h}$ | $E_{k1}/E_{2D,h}$ | $T_{3D\to 2D}/\epsilon$ | Win. Budg. Res. | $-\Pi_{2D\to 2D}^{\text{peak}}/T$ | $T(k_\perp<k_f)/T$ | $f_{\text{hom}}$ | $f_{\text{het}}$ | $f_{\text{nonloc}}$ | $\Gamma_{\text{DNS}}$ | $\Delta\omega_{50}$ | $\frac{\Delta\omega_{50}}{2\Omega}$ | $f(\le 0.1\cdot 2\Omega)$ | $f(\le \Gamma_{\text{DNS}})$ | EDQNM $T^{\text{th}}/T^{\text{DNS}}$ | EDQNM $T_{\text{hom}}^{\text{th}}/T_{\text{hom}}^{\text{DNS}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `om5_ekman_N64` | 5 | 0.2904 | 0.045 | 0.012 | 5.0% | 1.2% | 4.4% | 45.1% | $1.287\pm 0.028$ | $-0.287$ | $0.263\pm 0.012$ | 2.251 | 0.556 | 0.0556 | $0.834\pm 0.032$ | 1.235 | 0.697 | 0.815 |
| `om10_ekman_N64_ss` | 10 | 0.1452 | 0.293 | 0.065 | 19.8% | 1.8% | 10.1% | 85.6% | $1.198\pm 0.005$ | $-0.198$ | $0.646\pm 0.015$ | 2.605 | 0.889 | 0.0445 | $0.924\pm 0.006$ | 1.021 | 0.616 | 0.749 |
| `om20_ekman_N64` | 20 | 0.0726 | 0.321 | 0.045 | 26.9% | 2.5% | 15.3% | 86.4% | $1.146\pm 0.021$ | $-0.146$ | $0.571\pm 0.059$ | 1.887 | 1.863 | 0.0466 | $0.905\pm 0.020$ | 0.492 | 0.708 | 0.752 |
| `om40_ekman_N64` | 40 | 0.0363 | 0.199 | 0.008 | 24.9% | 0.9% | 14.9% | 73.5% | $1.098\pm 0.017$ | $-0.098$ | $0.361\pm 0.072$ | 0.870 | 3.474 | 0.0434 | $0.966\pm 0.022$ | 0.038 | **0.916** | **0.935** |
| `om5_hypo_N64_ss` | 5 | 0.2904 | 0.201 | 0.003 | 7.4% | 0.4% | 19.6% | 70.1% | $1.966\pm 0.036$ | $-0.966$ | $0.833\pm 0.016$ | 3.035 | 0.312 | 0.0312 | $1.550\pm 0.019$ | 1.824 | 0.620 | 0.900 |
| `om10_hypo_N64_ss` | 10 | 0.1452 | 1.443 | 0.002 | 26.7% | 3.0% | 14.5% | 93.6% | $1.520\pm 0.017$ | $-0.520$ | $0.762\pm 0.020$ | 4.621 | 0.702 | 0.0351 | $1.210\pm 0.011$ | 1.466 | 0.804 | 1.417 |
| `om20_hypo_N64_ss` | 20 | 0.0726 | 1.684 | 0.002 | 37.8% | 3.1% | 18.4% | 96.9% | $1.195\pm 0.025$ | $-0.195$ | $0.739\pm 0.018$ | 4.105 | 1.766 | 0.0441 | $0.934\pm 0.022$ | 0.934 | **1.060** | 1.208 |
| `om40_hypo_N64_ss` | 40 | 0.0363 | 1.966 | 0.001 | 46.8% | 4.9% | 8.1% | 89.5% | $1.042\pm 0.026$ | $-0.042$ | $0.532\pm 0.014$ | 3.593 | 4.505 | 0.0563 | $0.751\pm 0.020$ | 0.348 | **0.928** | **1.062** |

*Note on steady-state stationarity & half-window stability:* Exact finite-window 2D horizontal energy balance $|dE_{2D,h}/dt - (\overline{T}_{3D\to 2D,h} - \overline{D}_{2D,h})|/\overline{T}_{3D\to 2D,h}$ closes to $0.4\%\text{–}4.9\%$ across all 8 runs. Under uniform Ekman drag at $\Omega = 5, 10$, $E_{2D,h}$ reaches flat statistical steady state (`ss_res = 0.8%–8.0%` across $64^3, \Delta t/2, 96^3, 128^3$). By contrast, several higher-$\Omega$ and lower-damping runs remain in active mid-scale growth over the averaging window while keeping $k_\perp = 1$ suppressed ($E_{k1}/E_{2D,h} \le 0.045$): `om20_ekman_N64` grows $E_{2D,h}: 0.117 \to 0.432$ (`ss_res = 24.3%`, second-half `T/D = 1.10`), `om40_ekman_N64` ramps 50-fold $E_{2D,h}: 0.0075 \to 0.3722$ (`ss_res = 68.0%`, `T3D2D_se = 19.6%`, second-half `T/D = 1.41`), `om10..40_hypo_N64_ss` retain `ss_res = 28.0%–105.9%`, `om10_eklow_N64` grows $0.255 \to 1.366$ (`ss_res = 133.9%`), and `om10_kf9_N64` grows $0.016 \to 0.084$ (`ss_res = 42.2%`). Crucially, splitting the averaging windows into first vs. second halves (H1 vs. H2) confirms the dimensionless transfer mechanisms remain stable across growth stages (`om40_ekman` H1/H2: $f_{\text{hom}} = 1.125/1.084$, $f(\le 0.1\cdot 2\Omega) = 1.005/0.944$; `om20_ekman`: $1.166/1.129$, $0.923/0.890$; `om10..40_hypo`: within $1\text{–}6\%$). Because `om40_ekman_N64` is non-stationary, its time-averaged EDQNM evaluation uses $\langle E_h\rangle \langle E_{3D}\rangle$ rather than $\langle E_h E_{3D}\rangle$, so its `0.916` ratio should be read alongside that non-stationarity caveat.

*Galilean-invariant EDQNM ($\lambda = 0.36$) vs. raw Eulerian $\Gamma_{\text{DNS}}$ (`GDNS_ratio` in `summary_table.csv`):* We also evaluated the broadened kinetic integral using the directly measured Eulerian interaction-picture decorrelation rate $\Gamma_{\text{DNS}}$ (`theory_GammaDNS`). In low-$E_{2D,h}$ regimes where 2D sweeping is weak, `GDNS_ratio` is remarkably accurate: $0.918\text{–}1.017$ across the 4 undamped pre-condensate transients, $0.707$ for pure Laplacian viscosity, $0.667$ for $k_f=9$, and $0.40\text{–}1.18$ across the uniform Ekman sweep ($0.573, 0.403, 0.729, 1.185$ for $\Omega = 5, 10, 20, 40$). However, in high-$E_{2D,h}$ hypoviscosity runs (`om5_hypo`, `om10_hypo`), `GDNS_ratio` turns negative ($-0.072, -0.359$) because Eulerian sweeping $\mathbf{u}_{2D}\cdot\nabla\mathbf{u}_{3D}$ inflates $\Gamma_{\text{DNS}}$ ($\sim p u_{2D,\text{rms}} = 3.0\text{–}4.6$), over-broadening the heterochiral Lorentzian $\Gamma/(\Gamma^2 + 4\omega_{\mathbf{p}}^2)$ into Sector H and overpredicting heterochiral extraction. Because uniform sweeping shifts $\omega_{\mathbf{p}}+\omega_{\mathbf{q}}$ only by $\mathbf{k}\cdot\mathbf{U}$ (not $p U$), the Galilean-invariant strain-based EDQNM damping rate ($\lambda = 0.36$) avoids this Eulerian sweeping artifact across all 19 runs.

**Quantitative scaling laws extracted from the Rossby sweeps:**
- **Median detuning bandwidth:** $\Delta\omega_{50} \propto \Omega^{0.90}$ ($\Delta\omega_{80} \propto \Omega^{0.86}$) under uniform Ekman drag with nearly constant $\Delta\omega_{50}/(2\Omega) = 0.0475 \pm 0.0056$ ($\Delta\omega_{80}/(2\Omega) = 0.065\text{–}0.090$), and $\Delta\omega_{50} \propto \Omega^{1.29}$ ($\Delta\omega_{50}/(2\Omega) = 0.0417 \pm 0.0111$) under hypoviscosity.
- **Rotational quenching of heterochiral extraction:** $|f_{\text{het}}| \propto Ro_\epsilon^{0.51}$ (Ekman) and $|f_{\text{het}}| \propto Ro_\epsilon^{1.50}$ (hypoviscosity), shrinking to just $-9.8\%$ and $-4.2\%$ at $Ro_\epsilon = 0.0363$.
- **Rapid-rotation EDQNM accuracy:** At $\Omega = 40$ ($Ro_\epsilon = 0.0363$, `om40_ekman_N64`), EDQNM ($\lambda=0.36$) decomposes $T^{\text{th}} = 0.1087$ (DNS $0.1187$, ratio $0.916$) into spontaneous homochiral $+0.0149$, induced homochiral $+0.1069$ (total homochiral $+0.1218$ vs DNS $+0.1303$, ratio $0.935$), spontaneous heterochiral $+0.0070$, and induced heterochiral $-0.0202$ (total heterochiral $-0.0131$ vs DNS $-0.0117$), with $\Delta\omega_{50}^{\text{th}} = 3.437$ vs DNS $3.474$ ($1.1\%$ discrepancy).

### 4.2 Controls: Low-$k$ Ekman Drag, Pure Laplacian Viscosity, $k_f = 9$, and Condensate Control

| Control Run | Configuration ($\Omega=10$) | $E_{2D,h}$ | $E_{k1}/E_{2D,h}$ | $-\Pi_{2D\to 2D}^{\text{peak}}/T$ | $f_{\text{hom}}$ | $f_{\text{nonloc}}$ | $\Delta\omega_{50}/(2\Omega)$ | $f(\le 0.1\cdot 2\Omega)$ | EDQNM $T^{\text{th}}/T^{\text{DNS}}$ | EDQNM $f_{\text{spont}}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `om10_eklow_N64` | Low-$k$ Ekman ($\gamma=2.0, k_\perp\le 2.5$) | 0.870 | 0.003 | **34.0%** | $1.459\pm 0.071$ | $0.872\pm 0.045$ | 0.0361 | $1.181\pm 0.071$ | 0.973 | 0.182 |
| `om10_lapl_N64` | Pure Laplacian ($\nu=0.005, \nu_4=0$) + Ekman | 0.049 | 0.036 | 5.4% | $1.126\pm 0.017$ | $0.344\pm 0.047$ | 0.0549 | $0.816\pm 0.014$ | 0.518 | 1.146 |
| `om10_kf9_N64` | Higher forcing scale ($k_f=9$, $Ro_\epsilon=0.172$) | 0.047 | 0.010 | 8.0% | $1.207\pm 0.027$ | $0.343\pm 0.042$ | 0.0524 | $0.861\pm 0.020$ | 0.579 | 1.129 |
| `om10_cond_N64` | Undamped condensate control (`damp=none`) | 1.223 | **0.230** | 30.1% | $1.334\pm 0.058$ | $0.884\pm 0.027$ | 0.0286 | $1.187\pm 0.047$ | **0.985** | 0.193 |

All four controls confirm the same near-resonant homochiral supply mechanism: pure Laplacian viscosity ($\nu=5\times 10^{-3}$) and $k_f=9$ yield $f_{\text{hom}} = 1.126, 1.207$ and $f(\le 0.1\cdot 2\Omega) = 0.816, 0.861$, with smaller $E_{2D,h}$ increasing the spontaneous 3D–3D beating share ($f_{\text{spont}} > 1$); low-$k$ Ekman drag exhibits a strong 2D–2D inverse cascade ($-\Pi_{2D\to 2D}^{\text{peak}}/T = 34.0\%$) with $E_{k1}/E_{2D,h} = 0.003$; and removing large-scale damping (`om10_cond_N64`) concentrates energy into $k_\perp = 1, 2$ ($E_{k\le 2}/E_{2D,h} = 72\%$), tightening $\Delta\omega_{50}/(2\Omega)$ to $0.0286$ and recovering the condensate regime of Gomé & Frishman (`arXiv:2509.18323`, `arXiv:2512.05253`) with EDQNM $T^{\text{th}}/T^{\text{DNS}} = 0.985$.

### 4.3 Undamped Pre-Condensate Transient Ensemble (4 Independent Runs, Zero Large-Scale Damping)

Initialized from statistically steady pure-3D wave turbulence ($u(k_z=0)\equiv 0$ during spin-up), then releasing $k_z = 0$ with zero large-scale damping (`damp=none`), pooled across 2 independent seeds each at $\Omega=10$ (`trans_om10_s1/s2`) and $\Omega=20$ (`trans_om20_s1/s2`):

| Ensemble & Stage | Snapshots | $E_{2D,h}$ | $E_{k1}/E_{2D,h}$ | $T_{3D\to 2D,h}$ | $f_{\text{hom}}$ | $f_{\text{het}}$ | $f_{\text{nonloc}}$ | $f(\le 0.05\cdot 2\Omega)$ | $f(\le 0.10\cdot 2\Omega)$ | $f(\le 0.20\cdot 2\Omega)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $\Omega=10$ Early | 22 | 0.0106 | 0.0050 | $0.0292\pm 0.0021$ | $0.724\pm 0.112$ | **$+0.276$** | 0.075 | 0.179 | $0.475\pm 0.101$ | 0.693 |
| $\Omega=10$ Mid | 24 | 0.0281 | 0.0080 | $0.0350\pm 0.0029$ | $1.250\pm 0.074$ | **$-0.250$** | 0.173 | 0.432 | $0.928\pm 0.066$ | 1.187 |
| $\Omega=10$ Late | 24 | 0.0578 | 0.0078 | $0.0486\pm 0.0028$ | $1.325\pm 0.066$ | **$-0.325$** | 0.258 | 0.492 | $0.978\pm 0.044$ | 1.235 |
| $\Omega=20$ Early | 26 | 0.0050 | 0.0196 | $0.0180\pm 0.0029$ | $0.771\pm 0.073$ | **$+0.229$** | 0.085 | 0.281 | $0.592\pm 0.065$ | 0.735 |
| $\Omega=20$ Mid | 26 | 0.0337 | 0.0185 | $0.0677\pm 0.0087$ | $1.157\pm 0.011$ | **$-0.157$** | 0.116 | 0.465 | $0.958\pm 0.019$ | 1.108 |
| $\Omega=20$ Late | 28 | 0.1245 | 0.0066 | $0.1251\pm 0.0041$ | $1.259\pm 0.026$ | **$-0.259$** | 0.184 | 0.494 | $1.025\pm 0.022$ | 1.181 |

This directly confirms the analytical spontaneous-to-induced crossover without any large-scale damping artifact: (i) during early seeding ($E_{2D,h} \lesssim 0.01$), spontaneous 3D–3D beating supplies both homochiral ($+72\%\text{–}77\%$) and heterochiral ($+23\%\text{–}28\%$) energy, with broader detuning ($48\%\text{–}59\%$ inside $0.10\cdot 2\Omega$); (ii) as $E_{2D,h}$ grows above $0.03$—long before any box-scale condensate forms ($E_{k1}/E_{2D,h} < 0.02$)—heterochiral transfer flips negative while near-resonant homochiral scattering ($|\Delta\omega| \le 0.10\cdot 2\Omega$) accounts for $93\%\text{–}102\%$ of the net energy supply.

### 4.4 Shell-by-Shell 2D Horizontal Budget and Inverse Cascade (`om10_ekman_N128`)

At $128^3$ (`om10_ekman_N128`, $k_f = 7$, uniform Ekman $\gamma=0.15$, $E_{k1}/E_{2D,h} = 0.153$):
- $k_\perp = 1$: $T_{3D\to 2D} = +4.86\times 10^{-3}$, **$T_{2D\to 2D} = +1.24\times 10^{-2}$** ($72\%$ of $k_\perp=1$ supply comes via the 2D–2D inverse cascade!), balanced by $D_{\text{LS}} = 1.30\times 10^{-2}$.
- $k_\perp = 2\text{–}4$ (peak distributed slow band): $T_{3D\to 2D} = +2.15, +1.80, +1.77 \times 10^{-2}$ (predominantly homochiral $+2.49, +2.45, +2.31 \times 10^{-2}$ minus heterochiral $-0.34, -0.65, -0.54 \times 10^{-2}$), driving negative 2D–2D flux $\Pi_{2D\to 2D,h}(k_\perp) = -1.24, -1.15, -0.55, -0.60 \times 10^{-2}$ for $k_\perp = 1..4$.
- $k_\perp = 7$ ($= k_f$): $T_{3D\to 2D} = +1.79\times 10^{-3}$ (only $2.0\%$ of total $T_{3D\to 2D}$), while $T_{\text{het}}(k_\perp)$ flips from negative ($k_\perp \le 10$) to **positive** ($k_\perp \ge 11$, where $E_h(k_\perp) < E_{3D}$), confirming the shell-by-shell heterochiral sign-flip criterion of Section 2.3.

---

## 5. Scope, Limitations, and What Remains Open

- **Exact scope:** Triply periodic cube $[0, 2\pi]^3$, $N \in \{64, 96, 128\}$, $k_f \in \{7, 9\}$, $\epsilon = 0.5$, $Ro_\epsilon \in [0.0363, 0.2904]$, baseline hyperviscosity $\nu_4 = 1.5\times 10^{-9}$ plus Laplacian viscosity control $\nu = 5\times 10^{-3}$ ($Re_f \approx 22$), and strictly 3D white-in-time non-helical forcing.
- **Limitations & weakest steps:**
  1. Our rapid-rotation runs reach $Ro_\epsilon = 0.0363$ ($\Omega = 40$), well inside the rotation-dominated regime ($Ro_\epsilon \ll 1$) where heterochiral extraction is quenched by $>90\%$, but still above the extreme discrete-box decoupling threshold $Ro_\epsilon \lesssim (l_f/L)^2(l_f/L_z)^{1/2} \approx 5\times 10^{-3}$ identified by Gomé & Frishman (`arXiv:2509.18323`) for condensates; whether resonant quartets overtake near-resonant triads in condensate-free periodic flows at $Ro_\epsilon < 10^{-2}$ remains open.
  2. The $128^3$ convergence run uses $21$ snapshots over $4.0$ time units (giving larger statistical SE $\pm 6.3\times 10^{-3}$ on $T_{3D\to 2D}$ than $96^3$'s 41 snapshots $\pm 2.6\times 10^{-3}$). While uniform Ekman runs at $\Omega = 5, 10$ reach flat steady state (`ss_res = 0.8%–8.0%`), `om20_ekman_N64` (`ss_res = 24.3%`, $E_{2D,h}: 0.117\to 0.432$), `om40_ekman_N64` (`ss_res = 68.0%`, 50-fold growth $0.0075\to 0.3722$, `T3D2D_se = 19.6%`), `om10..40_hypo_N64_ss` (`ss_res = 28.0%–105.9%`), `om10_eklow_N64` (`ss_res = 133.9%`), and `om10_kf9_N64` (`ss_res = 42.2%`) remain in active mid-scale growth (exact finite-window balance holds to $\le 4.9\%$, and H1-vs-H2 splits confirm $f_{\text{hom}}$ and $f(\le 0.1\cdot 2\Omega)$ remain invariant within $1\text{–}6\%$, though time-averaged EDQNM on non-stationary runs approximates $\langle E_h E_{3D}\rangle$ by $\langle E_h\rangle\langle E_{3D}\rangle$).
  3. The broadened wave-kinetic (EDQNM) closure uses the standard isotropic Galilean-invariant eddy-damping rate ($\lambda = 0.36$) without accounting for wave-induced reduction of eddy damping or non-Markovian phase coherence, explaining the $25\%\text{–}38\%$ amplitude underprediction at moderate $Ro_\epsilon = 0.145\text{–}0.290$ (which narrows to $7\%\text{–}8\%$ at $Ro_\epsilon = 0.0363$), whereas substituting the raw Eulerian decorrelation rate $\Gamma_{\text{DNS}}$ suffers Eulerian sweeping bias in high-$E_{2D,h}$ hypoviscosity runs (§4.1).
  4. Achieving a multi-decade inertial 2D $k_\perp^{-5/3}$ range with pure Laplacian viscosity ($N \ge 512^3$) lies beyond the 4-core/1-hour compute budget and remains open.

---

## 6. Exact Build and Reproduction Commands

All code and compact datasets (~2.0 MB in `data/`) live in `submission/PC-008281/`.

```bash
# 1. Compile C + FFTW3 + OpenMP solver and run all built-in exact self-tests (~12s on 4 cores)
cd submission/PC-008281
gcc -O3 -march=native -Wall -Wextra -fopenmp -o rot_dns rot_dns.c \
    /usr/lib/x86_64-linux-gnu/libfftw3_omp.so.3 \
    /usr/lib/x86_64-linux-gnu/libfftw3.so.3 -lm
OMP_NUM_THREADS=4 ./rot_dns --selftest --threads 4

# 2. Verify EDQNM Gibbs detailed-balance self-test (~2s)
OMP_NUM_THREADS=4 NUMBA_NUM_THREADS=4 python3 edqnm_theory.py

# 3. Reproduce summary_table.csv and results_summary.json offline from packaged DNS data/ (~55s on 4 cores)
OMP_NUM_THREADS=4 NUMBA_NUM_THREADS=4 python3 build_results.py

# 4. Example single-run DNS reproduction (reference Ekman steady-state case, ~4 min on 1 core)
OMP_NUM_THREADS=1 ./rot_dns --N 64 --Omega 10.0 --nu 0.0 --nu4 1.5e-9 \
    --damp ekman --alpha 0.15 --eps 0.5 --kf 7.0 --dkf 0.5 --dt 0.004 \
    --nsteps 5500 --stat_step 1500 --snap_every 50 --ts_every 50 \
    --threads 1 --seed 301 --outdir test_repro
```

---

## 7. References

### Directly Opened Full Papers (HTML Read)
1. **M. Buzzicotti, P. Clark Di Leoni, and L. Biferale** (2018), *"On the inverse energy transfer in rotating turbulence"*, *Eur. Phys. J. E* **41**:131, [arXiv:1804.07687v2](https://arxiv.org/abs/1804.07687).
2. **S. Gomé and A. Frishman** (2026), *"Waves maintain large-scale 2D flows in rotating turbulence and cause their demise"*, [arXiv:2509.18323v3](https://arxiv.org/abs/2509.18323) (Sec. VI, App. A).
3. **S. Gomé and A. Frishman** (2026), *"Helicity controls the direction of fluxes in rotating turbulence"*, [arXiv:2512.05253v4](https://arxiv.org/abs/2512.05253) (Sec. II Eqs. 4–6, Conclusion).

### Directly Opened Abstracts Only (arXiv Abstract Pages Read)
4. **M. Buzzicotti, H. Aluie, L. Biferale, and M. Linkmann** (2018), *"Energy transfer in turbulence under rotation"*, [arXiv:1711.07054](https://arxiv.org/abs/1711.07054).
5. **T. Le Reun, B. Gallet, B. Favier, and M. Le Bars** (2020), *"Near-resonant instability of geostrophic modes: beyond Greenspan's theorem"*, [arXiv:2002.12425](https://arxiv.org/abs/2002.12425).
6. **M. Brunet, B. Gallet, and P.-P. Cortet** (2020), *"Shortcut to geostrophy in wave-driven rotating turbulence: the quartetic instability"*, [arXiv:2003.01177](https://arxiv.org/abs/2003.01177).

### Classical Theorem & Method Attribution (Not Directly Opened; Referenced via Opened Papers Above)
- Exact resonant decoupling of $k_z = 0$ geostrophic modes from 3D inertial waves (Greenspan 1969), helical triadic decomposition (Waleffe 1993), and the Eddy-Damped Quasi-Normal Markovian (EDQNM) closure framework (Orszag 1970, standard isotropic constant $\lambda = 0.36$) are classical results cited for attribution via the directly opened papers above (`arXiv:1804.07687v2`, `arXiv:2509.18323v3`, `arXiv:2002.12425`); those original pre-2000 articles were not directly opened.
