# Minimum Physical Volume Scaling and Global Quality-Factor Bounds for Lossy Quasi-Static Resonant Circuits (PC-003616)

## 1. Problem Formulation and Summary of Results

Consider a passive, linear, time-invariant, non-magnetic ($\mu = \mu_0$) three-dimensional resonant circuit confined inside a ball $B_R = \{\mathbf{r} \in \mathbb{R}^3 : |\mathbf{r}| \le R\}$ of volume $V = \frac{4}{3}\pi R^3$, surrounded by vacuum ($\varepsilon_0, \mu_0$). Fix a target real angular resonance frequency $\omega_0 > 0$ in the electrically small regime $k_0 R \equiv \omega_0 R / c \ll 1$. Inside $B_R$, arbitrary measurable spatial distributions of:

- passive conductor $\Omega_c \subseteq B_R$ with Ohmic conductivity $0 < \sigma_c(\mathbf{r}) \le \sigma_{\max}$ (extended in Section 4 to causal Drude dispersion $\sigma(\omega) = \sigma_0 / (1 - i\omega\tau)$), and
- passive dielectric $\Omega_d = B_R \setminus \Omega_c$ with $\varepsilon_0 \le \varepsilon'(\mathbf{r}) \le \varepsilon_{\max}$ and loss tangent $0 \le \tan\delta(\mathbf{r}) = \sigma_d(\mathbf{r})/(\omega_0 \varepsilon'(\mathbf{r})) \le \tan\delta_{\max}$

are permitted (with $k_{\max} R \equiv \omega_0 \sqrt{\mu_0 \varepsilon_{\max}}\, R \ll 1$). We distinguish explicitly between the two insulator assumptions: (i) vacuum ($\varepsilon_0, \tan\delta = 0$) allowed inside $B_R$ for capacitor gaps, and (ii) all of $B_R \setminus \Omega_c$ filled with lossy dielectric $(\varepsilon_r, \tan\delta)$.

For a complex quasistatic eigenmode (pole) $\tilde{\omega} = \omega_0 - i\gamma$ ($\omega_0, \gamma > 0$, time dependence $e^{-i\tilde{\omega}t}$), the quality factor is defined by $Q = \omega_0 / (2\gamma)$. Define the conductor skin depth $\delta = \sqrt{2 / (\mu_0 \sigma_{\max} \omega_0)}$ and surface resistance $R_s = 1 / (\sigma_{\max} \delta) = \sqrt{\mu_0 \omega_0 / (2\sigma_{\max})}$.

### Headline Results

1. **Exact pole–energy identity (Lemma 1).** Within the Darwin (quasistatic Maxwell, neglecting transverse vacuum displacement current $\tilde{\omega}^2 \varepsilon_0 \mathbf{A}$ and radiation) equations with frequency-independent $\sigma(\mathbf{r}) \ge 0$ and $\varepsilon'(\mathbf{r}) \ge \varepsilon_0$, *every* ringing pole $\tilde{\omega} = \omega_0 - i\gamma$ ($\omega_0 > 0$) satisfies exact energy equipartition $W_m = W_e$ and exact equality $Q = \omega_0/(2\gamma) = \omega_0(W_m + W_e)/(P_c + P_d) = 2\omega_0 W_m/(P_c + P_d)$ (exact even at low $Q$, verified symbolically on series RLC). For a causal Drude conductor, $W_m + W_k = W_e$ and $Q = 2\omega_0(W_m + W_k)/(P_c + P_d)$.
2. **Global volumetric upper bound — unrestricted microstructure (Theorem 1).** Without imposing $\nabla \cdot \mathbf{J}_c = 0$ or $\mathbf{J}_c \cdot \hat{\mathbf{n}} = 0$ (allowing arbitrary internal capacitors, open wires, and surface charges on $\partial B_R$), the exterior electric-energy constraint $W_{e,\text{out}} \le W_e = W_m$ suppresses the harmonic-gradient currents $\mathbf{J}_h$ via an exact multipole inequality $W_{e,\text{out}} \ge \frac{1}{18\varepsilon_0 |\tilde{\omega}|^2}\|\mathbf{J}_h\|_{L^2(B_R)}^2$. This yields the sharp global bound, valid for **all** $R/\delta$ (including $R \gg \delta$):
   $$Q \le \frac{\mu_0 \sigma_{\max} \omega_0 R^2}{\pi^2}\bigl[1 + O(k_{\max} R)\bigr] = \frac{2}{\pi^2}\left(\frac{R}{\delta}\right)^2\bigl[1 + O(k_{\max} R)\bigr] \approx 0.202642\left(\frac{R}{\delta}\right)^2.$$
   For vacuum insulation ($\varepsilon' = \varepsilon_0, \sigma_d = 0$), the finite-size correction is explicitly $O((k_0 R)^2)$:
   $$Q \le \frac{\mu_0 \sigma_{\max} \omega_0 R^2}{\pi^2 \left(1 - c_k |\tilde{k}_0 R|^2\right)}, \qquad c_k = \frac{18 x_{1,1}^2}{\pi^2 (x_{1,1}^2 - \pi^2)} \approx 3.56778, \quad |\tilde{k}_0 R| < 0.5294,$$
   where $x_{1,1} \approx 4.493409$ is the first positive zero of $j_1(x)$. Crucially, dropping $W_{e,\text{out}} \le W_m$ would falsely allow open currents $\mathbf{J} = f(r)\hat{\mathbf{z}}$ reaching $0.27226\,\mu_0\sigma_{\max}\omega_0 R^2$ ($2.687\times$ too high!). Inverting for the minimum bounding ball volume gives:
   $$V_{\min}^{\mathrm{vol}} \ge \frac{4\pi^4}{3}\left(\frac{Q_{\min}}{\mu_0 \sigma_{\max}\omega_0}\right)^{3/2} = \frac{\sqrt{2}\pi^4}{3}\,\delta^3 Q_{\min}^{3/2} \approx 45.919\,\delta^3 Q_{\min}^{3/2} \propto \omega_0^{-3/2} \sigma_{\max}^{-3/2} Q_{\min}^{3/2}.$$
   This bound is **tight** (achievable to $99.99\%$ at $f_{\mathrm{fill}} = 1$ in exact finite-$\delta$ multilayer Dowell calculations using $M \gg (R/\delta)^2$ thin shells of thickness $t \ll \delta^2/R$ carrying $J_\phi \propto j_1(\pi r/R)\sin\theta$, and $98.70\%$ with uniform $J_\phi = J_0\sin\theta$, up to fill factor $f_{\mathrm{fill}}$ and mean-free-path feasibility $\delta^2/R \gtrsim \ell_{\text{mfp}}$). *Note on priority:* the divergence-free eigenvalue $\lambda_{T1} = \mu_0 R^2/\pi^2$ matches the classical slowest eddy-current decay rate $\tau_1^{-1} = \pi^2/(\mu_0\sigma R^2)$ of a uniform conducting sphere (Landau & Lifshitz, Vol. 8, §59, derived directly here) and the abstract divergence-free inductor bound $Q_{\mathrm{ub},L} = k\max\mathrm{eig}_{\nabla\cdot}(\mathbf{L}, \mathbf{R}_\Omega)$ formulated by Gustafsson, Čapek & Schab (2019) [4]; the new contributions here are the exact low-$Q$/Drude pole–energy identity (Lemma 1), removal of the $\nabla\cdot\mathbf{J}_c = 0$ and $\mathbf{J}_c\cdot\hat{\mathbf{n}} = 0$ restrictions via exterior electric-energy multipole suppression (Theorem 1), inclusion of lossy/high-$\varepsilon'$ dielectrics and Drude dispersion (Theorem 2), the $V_{\min}$ scaling taxonomy, the exact finite-$\delta$ Dowell crossover, and the 12-geometry benchmark.
3. **Shielded (poloidal / toroidal-field) bound (Corollary 1).** For currents confined to poloidal flow generating purely toroidal $\mathbf{B}$ vanishing outside $B_R$ (e.g. multilayer toroidal coils with $B_\perp \equiv 0$, requiring no Litz transposition), the exact optimal eigenvalue is $\lambda_{P1} = \mu_0 R^2 / x_{1,1}^2 \approx 0.049528\,\mu_0 R^2$, giving $Q_c \le \frac{2}{x_{1,1}^2}(R/\delta)^2 \approx 0.099055\,(R/\delta)^2$ ($48.88\%$ of Theorem 1).
4. **Skin-effect (single-layer) vs. minimum-feature-size ($d_{\min}$) regimes (Section 3).**
   - For a **single spherical conducting shell** on $\partial B_R$ with one-sided surface resistance $R_s = 1/(\sigma_{\max}\delta)$, $Q_c \le \frac{2}{3}(R/\delta)$ ($V_{\min} \ge \frac{9\pi}{2}\delta^3 Q_{\min}^3 \approx 14.137\,\delta^3 Q_{\min}^3$). For a **two-sided thick spherical shell** carrying field on both inner and outer faces, $Q_c = \frac{6}{5}(R/\delta)$ ($V_{\min} = \frac{125\pi}{162}\delta^3 Q_{\min}^3 \approx 2.424\,\delta^3 Q_{\min}^3$). Optimizing shell thickness $t$ via the exact 1D Dowell formula yields $t^* = \pi\delta$ and $Q_c^{\text{shell,opt}} = \frac{12}{9\tanh(\pi/2) + \coth(\pi/2)}(R/\delta) \approx 1.28415\,(R/\delta)$ (slab limit; exact spherical Chebyshev optimum at $R/\delta = 100$ is $1.26839\,(R/\delta)$ at $t/\delta = 3.1769$).
   - Notice the **same** frequency and conductivity scaling $V_{\min} \propto \omega_0^{-3/2} \sigma_{\max}^{-3/2}$ in *both* volumetric and single-layer skin-effect regimes, but dramatically different $Q_{\min}$ scaling: **$Q_{\min}^{3/2}$** (volumetric/Litz/laminated) vs. **$Q_{\min}^3$** (single-layer skin-effect).
   - With a **fixed minimum conductor thickness** $d_{\min} \ll \delta$ and $M$ series-connected thin foil layers, optimizing $M$ balances transport and proximity eddy losses at $M^* \sim \sqrt{3}\,(\delta/d_{\min})^2$ (when $R d_{\min} \gtrsim \delta^2$), yielding an intermediate scaling $Q_c \sim c\,R/d_{\min}$ ($c \approx 1.68$–$1.78$ for spherical shells), **independent of $\omega_0$ and $\sigma$**, and $V_{\min} \propto d_{\min}^3 Q_{\min}^3$.
5. **Combined Drude metal + dielectric loss (Theorem 2).** For a causal Drude conductor ($\sigma(\omega) = \sigma_0/(1-i\omega\tau)$, London depth $\lambda_L = c/\omega_p = (\mu_0\sigma_0/\tau)^{-1/2}$) and lossy dielectric ($\tan\delta$ absorbing fraction $\eta_e = W_{e,d}/W_e$ of the electric energy):
   $$\frac{1}{Q} \ge \frac{1}{\bigl(\omega_0\tau + \frac{\mu_0\sigma_0\omega_0 R^2}{\pi^2}\bigr)\bigl[1 + O(|\tilde{k}_{\max} R|)\bigr]} + \eta_e \tan\delta.$$
   Thus: (i) if $Q_{\min} \le \omega_0\tau$ (and $\eta_e \tan\delta$ permits), $V_{\min} = 0$ in quasistatics (plasmonic kinetic-inductance regime, recovering Section 5.5 of Ref. [1]); (ii) if $\eta_e Q_{\min}\tan\delta \ge 1$, **no finite volume suffices** ($V_{\min} = \infty$); (iii) by Kelvin spherical inversion, if all of $B_R \setminus \Omega_c$ is filled with dielectric $(\varepsilon_r \ge 1, \tan\delta)$ (no interior air voids) **and** the conductor satisfies $\sigma_c \gg \omega_0\varepsilon'$ so internal electric energy is negligible ($W_{e,c} \ll W_e$, up to $O(|\tilde{k}_0 R|)$ inductive fields), $\eta_e \ge \frac{\varepsilon_r}{\varepsilon_r + 2}$ for *every* geometry (even putting capacitor electrodes on $\partial B_R$); and (iv) otherwise (as $|\tilde{k}_{\max} R| \to 0$),
   $$V_{\min}^{\mathrm{Drude+diel}} \ge \frac{4\pi^4}{3}\left[\frac{1}{\mu_0\sigma_0\omega_0}\left(\frac{Q_{\min}}{1 - \eta_e Q_{\min}\tan\delta} - \omega_0\tau\right)\right]^{3/2}.$$
6. **Comparison across 3D circuit geometries (Section 5).** Exact analytical, elliptic-integral, Chebyshev, and BEM evaluations inside the *same* ball $B_R$ show:
   - *Uniform-current regime ($t \ll \delta$)*: spherical $J_\phi = J_0\sin\theta$ reaches $98.70\%$ of $\lambda_{T1} = 1/\pi^2$; uniform $J_\phi = J_0$ in $B_R$ reaches $92.97\%$; optimal rectangular multilayer solenoid reaches $72.13\%$; inscribed Brooks coil reaches $49.98\%$; optimal multilayer toroidal foil coil (zero $B_\perp$, no transposition, shielded) reaches $60.08\%$ ($63.22\%$ weighted) of the poloidal bound $\lambda_{P1}$.
   - *Single-layer skin-effect regime ($t \gtrsim \delta$)*: optimal single spherical shell reaches $1.284\,(R/\delta)$ ($1.200$ thick limit); single-layer cylindrical solenoid ($l/D = 0.60$) reaches $0.812\,(R/\delta)$ ($H_z$-only sheet) or $0.671\,(R/\delta)$ (conservative $H_z + H_\rho$); exact axisymmetric BEM fat solid circular torus ($a/R = 0.1881$) reaches $0.5051\,(R/\delta)$ (14.7% below thin-wire $0.5924\,(R/\delta)$ due to inner-equator crowding); 100%-shielded spherical re-entrant LC cavity ($a_p/R = 0.2441$) reaches $0.3690\,(R/\delta)$ (exact closed form); 100%-shielded cylindrical re-entrant cavity reaches $0.3269\,(R/\delta)$; optimal 1-layer circular toroid ($a/b = 1/\sqrt{2}$) reaches $(6 - 4\sqrt{2})(R/\delta) = 0.3431\,(R/\delta)$; and the 2D planar inductor bound of Abdelrahman–Ciabattoni–Monticone (2026) [2] gives $0.2934\,(R/\delta)$ (exact optimization of Eq. 3, rounded to $0.15\,k_0 R/(R_s/\eta_0) = 0.30\,R/\delta$ in Eq. 4) or $0.60\,(R/\delta)$ (Eq. 6, two-sided $2\delta$ assumption) for a square of half-diagonal $R$.
   - *Radiation ceiling*: exact evaluation gives $Q_{\text{rad}} = \frac{\pi^2}{2}(k_0 R)^{-3} \approx 4.9348\,(k_0 R)^{-3}$ for the optimal volumetric mode $J_{T1}$ (versus $3(k_0 R)^{-3}$ for the spherical shell).

### Scope and Explicit Caveats

- All bounds are strictly proven within the **quasistatic Darwin Maxwell system** (neglecting radiation and the $O((k_0 R)^2)$ transverse vacuum displacement current $\tilde{\omega}^2 \varepsilon_0 \mathbf{A}$). Full-Maxwell radiation $Q_{\text{rad}}$ is evaluated separately in Section 4.3 to locate the validity crossover $R_{\text{rad}}$.
- Non-magnetic media ($\mu = \mu_0$) are assumed throughout; ferromagnetic/ferrite cores ($\mu_r > 1$, magnetic loss tangent $\tan\delta_\mu$) are discussed briefly in Section 4.4 (giving $\frac{1}{Q} \ge \frac{1}{Q_c(\mu_r)} + \eta_m\tan\delta_\mu + \eta_e\tan\delta_e$).
- The volumetric bound assumes a spatially local conductivity $\sigma_c(\mathbf{r}) \le \sigma_{\max}$ with no minimum feature size. Reaching $Q_c \sim (R/\delta)^2$ when $R \gg \delta$ requires insulated filaments/foils of thickness $t \ll \delta^2/R$, which in Cu at 300 K becomes smaller than the electron mean free path ($\ell_{\text{mfp}} \approx 39$ nm) once $f_0 R \gtrsim 10^5$ Hz·m (e.g., $f_0 \gtrsim 10$ MHz at $R = 1$ cm).
- For the single-layer spherical shell and solenoid sheet models, radial-field ($H_\rho$ / $H_r$) eddy currents across finite ribbon width are neglected unless noted (we report both $H_z$-only and conservative $H_{\text{tot}}$ for the solenoid); the solid fat torus (BEM), re-entrant cavities, and toroidal foil coils have strictly zero normal magnetic field on the conductor faces ($B_\perp \equiv 0$).

---

## 2. Exact Pole–Energy Identity (Lemma 1)

Write the electric field in Coulomb gauge ($\nabla \cdot \mathbf{A} = 0$) as $\mathbf{E} = -\nabla\Phi + i\tilde{\omega}\mathbf{A}$ at a complex pole $\tilde{\omega} = \omega_0 - i\gamma$ ($\omega_0, \gamma > 0$), with $\mathbf{B} = \nabla \times \mathbf{A} = \mu_0 \mathbf{H}$. In the Darwin approximation (dropping the inductive vacuum displacement current $\tilde{\omega}^2 \varepsilon_0 \mathbf{A}$, which is smaller than $-\Delta\mathbf{A}$ by $O(|\tilde{k}_0 R|^2)$), Ampère's law reads:
$$\nabla \times \mathbf{H} = \mathbf{J}_c + \mathbf{J}_d + i\tilde{\omega}\varepsilon_0 \nabla\Phi, \qquad \mathbf{J}_c = \sigma_c(\mathbf{r})\mathbf{E}\ \text{in }\Omega_c, \qquad \mathbf{J}_d = \bigl[\sigma_d(\mathbf{r}) - i\tilde{\omega}(\varepsilon'(\mathbf{r}) - \varepsilon_0)\bigr]\mathbf{E}\ \text{in }\Omega_d,$$
where $\mathbf{J}_c, \mathbf{J}_d$ vanish outside $B_R$. Notice $\nabla \cdot (\nabla \times \mathbf{H}) = 0$ implies the exact distributional Poisson equation (capturing all surface charges on $\partial\Omega_c, \partial\Omega_d, \partial B_R$):
$$-\varepsilon_0 \Delta \Phi = \frac{\nabla \cdot (\mathbf{J}_c + \mathbf{J}_d)}{i\tilde{\omega}}. \tag{1}$$
Also, taking the transverse Helmholtz projection $\mathcal{P}_\perp$ on $L^2(\mathbb{R}^3)$ removes $i\tilde{\omega}\varepsilon_0\nabla\Phi$ identically, yielding:
$$-\Delta \mathbf{A} = \mu_0 \mathcal{P}_\perp (\mathbf{J}_c + \mathbf{J}_d) \implies \mathbf{A}\big|_{B_R} = \mathcal{M}_0(\mathbf{J}_c + \mathbf{J}_d), \qquad \mathcal{M}_0 \equiv \mathbf{1}_{B_R}\,\mu_0(-\Delta)^{-1}\mathcal{P}_\perp\,\mathbf{1}_{B_R}. \tag{2}$$

Take the $L^2(\mathbb{R}^3)$ inner product of Ampère's law with $\mathbf{E}^* = -\nabla\Phi^* - i\tilde{\omega}^*\mathbf{A}^*$. Since fields decay as $r^{-2}$–$r^{-3}$ at infinity, integration by parts gives no boundary term:
- LHS: $\int_{\mathbb{R}^3} \mathbf{E}^* \cdot (\nabla \times \mathbf{H})\,dV = \int_{\mathbb{R}^3} \mathbf{H} \cdot (\nabla \times \mathbf{E})^*\,dV = -i\tilde{\omega}^* \int_{\mathbb{R}^3} \mu_0 |\mathbf{H}|^2\,dV = (-i\omega_0 + \gamma)(4 W_m)$, where $W_m = \frac{1}{4}\int_{\mathbb{R}^3}\mu_0|\mathbf{H}|^2\,dV = \frac{1}{4}\langle \mathbf{J}_c+\mathbf{J}_d, \mathcal{M}_0(\mathbf{J}_c+\mathbf{J}_d)\rangle_{L^2(B_R)}$.
- RHS: Since $\int_{\mathbb{R}^3} \nabla\Phi \cdot \mathbf{A}^*\,dV = 0$ (because $\nabla\cdot\mathbf{A} = 0$),
  $$\mathrm{RHS} = 2 P_c + 2 P_d - i\tilde{\omega}\left(\int_{\mathbb{R}^3}\varepsilon_0|\nabla\Phi|^2\,dV + \int_{\Omega_d}(\varepsilon' - \varepsilon_0)|\mathbf{E}|^2\,dV\right) = 2(P_c + P_d) - (\gamma + i\omega_0)(4 W_e),$$
  with $P_c = \frac{1}{2}\int_{\Omega_c}\sigma_c|\mathbf{E}|^2\,dV = \frac{1}{2}\int_{\Omega_c}|\mathbf{J}_c|^2/\sigma_c\,dV$, $P_d = \frac{1}{2}\int_{\Omega_d}\sigma_d|\mathbf{E}|^2\,dV$, and $W_e \equiv \frac{1}{4}\int_{\mathbb{R}^3}\varepsilon_0|\nabla\Phi|^2\,dV + \frac{1}{4}\int_{\Omega_d}(\varepsilon' - \varepsilon_0)|\mathbf{E}|^2\,dV$. (Note $W_e \ge \frac{1}{4}\int_{r > R}\varepsilon_0|\nabla\Phi|^2\,dV \equiv W_{e,\text{out}}$ since $\varepsilon' \ge \varepsilon_0$.)

Equating imaginary and real parts for any $\omega_0 > 0$ gives **exact** equipartition and **exact** pole $Q$:
$$W_m = W_e, \qquad \gamma = \frac{P_c + P_d}{2(W_m + W_e)}, \qquad Q \equiv \frac{\omega_0}{2\gamma} = \frac{\omega_0(W_m + W_e)}{P_c + P_d} = \frac{2\omega_0 W_m}{P_c + P_d} = \frac{2\omega_0 W_e}{P_c + P_d}. \tag{3}$$

*Remark (Low-$Q$ exactness).* Eq. (3) requires no $Q \gg 1$ approximation. For a series RLC circuit ($Ls^2 + Rs + 1/C = 0$ with $s = -i(\omega_0 - i\gamma)$, $\gamma = R/(2L)$, $\omega_0 = \sqrt{(LC)^{-1} - \gamma^2}$), $|\tilde{\omega}|^2 = (LC)^{-1}$, so $W_e = |I|^2/(4C|\tilde{\omega}|^2) = L|I|^2/4 = W_m$ and $\omega_0(W_m+W_e)/P = \omega_0 L/R = \omega_0/(2\gamma)$ identically (verified in `verify_proof_algebra.py`).

*Remark (Drude metal).* For $\sigma_c(\tilde{\omega}) = \sigma_0/(1 - i\tilde{\omega}\tau) = \varepsilon_0\omega_p^2/(\gamma_m - i\tilde{\omega})$ ($\gamma_m = 1/\tau$, $\sigma_0 = \varepsilon_0\omega_p^2\tau$), we write $\mathbf{E}\cdot\mathbf{J}_c^* = (\gamma_m - \gamma - i\omega_0)|\mathbf{J}_c|^2/(\varepsilon_0\omega_p^2)$ (taking conjugate in $\mathbf{J}_c\cdot\mathbf{E}^*$ gives $(\gamma_m - \gamma + i\omega_0)|\mathbf{J}_c|^2/(\varepsilon_0\omega_p^2)$). Defining the carrier kinetic energy $W_k = \frac{1}{4\varepsilon_0\omega_p^2}\int_{\Omega_c}|\mathbf{J}_c|^2\,dV = \frac{\tau}{2} P_c$, where $P_c = \frac{1}{2\sigma_0}\int_{\Omega_c}|\mathbf{J}_c|^2\,dV$, real and imaginary parts yield:
$$W_m + W_k = W_e, \qquad \gamma = \frac{P_c + P_d}{2(W_m + W_k + W_e)}, \qquad Q = \frac{\omega_0}{2\gamma} = \frac{2\omega_0(W_m + W_k)}{P_c + P_d}. \tag{4}$$

---

## 3. Global Volumetric Bound and Minimum Volume Scaling (Theorem 1)

### 3.1 Hodge Decomposition and Exact Spectra of $\mathcal{M}_0$

The Hilbert space $L^2(B_R; \mathbb{C}^3)$ admits the orthogonal Hodge–Helmholtz decomposition:
$$L^2(B_R; \mathbb{C}^3) = \mathcal{H}_T \oplus \mathcal{H}_P \oplus \mathcal{H}_h \oplus \mathcal{H}_0, \tag{5}$$
where:
- $\mathcal{H}_T$ consists of toroidal solenoidal fields $\mathbf{J}_T = \sum_{l\ge 1, m} f_{lm}(r)\mathbf{X}_{lm}$ ($\nabla\cdot\mathbf{J}_T = 0$, $\mathbf{J}_T\cdot\hat{\mathbf{r}} = 0$ on $\partial B_R$, $\mathbf{X}_{lm} = \frac{1}{\sqrt{l(l+1)}}\mathbf{L}Y_{lm}$),
- $\mathcal{H}_P$ consists of poloidal solenoidal fields $\mathbf{J}_P = \nabla\times\nabla\times(g\,\mathbf{r})$ with $\mathbf{J}_P\cdot\hat{\mathbf{r}} = 0$ on $\partial B_R$,
- $\mathcal{H}_h = \mathrm{span}\{\nabla(r^l Y_{lm}) : l \ge 1, -l \le m \le l\}$ consists of harmonic gradients ($\Delta h = 0$ in $B_R$),
- $\mathcal{H}_0 = \{\nabla\phi : \phi \in H_0^1(B_R)\}$ consists of interior gradients vanishing on $\partial B_R$.

The operator $\mathcal{M}_0 = \mathbf{1}_{B_R}\mu_0(-\Delta)^{-1}\mathcal{P}_\perp\mathbf{1}_{B_R}$ is compact, self-adjoint, positive semidefinite, and respects the decomposition as follows:
1. **$\mathcal{M}_0\mathbf{J}_0 = 0$**: extending $\phi$ by $0$ outside $B_R$ gives $\phi \in H^1(\mathbb{R}^3)$, so $\mathbf{J}_0 = \nabla\phi$ on all of $\mathbb{R}^3$ and $\mathcal{P}_\perp\mathbf{J}_0 = 0$.
2. **$\mathcal{H}_T$ is an invariant block orthogonal to $\mathcal{H}_P \oplus \mathcal{H}_h$**: for $\mathbf{J}_T \in \mathcal{H}_T$, $\mathcal{P}_\perp\mathbf{J}_T = \mathbf{J}_T$, so $\mathbf{A}_T = \mu_0(-\Delta)^{-1}\mathbf{J}_T = \sum \alpha_{lm}(r)\mathbf{X}_{lm}$ is purely toroidal everywhere. For any $\mathbf{J}_P \in \mathcal{H}_P$, $\mathbf{J}_P \perp \mathbf{X}_{lm}$ pointwise on spheres; for any $\nabla h \in \mathcal{H}_h$, $\int_{B_R}(\nabla h)^*\cdot(\alpha_{lm}\mathbf{X}_{lm})\,dV = \oint_{\partial B_R} h^*\alpha_{lm}(\hat{\mathbf{r}}\cdot\mathbf{X}_{lm})\,dS - \int_{B_R} h^*\nabla\cdot(\alpha_{lm}\mathbf{X}_{lm})\,dV = 0$.
3. **Exact spectrum on $\mathcal{H}_T$**: inside $B_R$, $-\Delta\mathbf{A}_T = k^2 \mathbf{A}_T$ ($k^2 = \mu_0/\lambda$); outside $B_R$, $\Delta\mathbf{A}_T = 0$. Thus $\alpha_{lm}(r) = j_l(kr)$ for $r \le R$ and $C r^{-(l+1)}$ for $r > R$. Continuity of $\alpha_{lm}$ and $\alpha_{lm}'$ at $r = R$ gives:
   $$kR\,j_l'(kR) + (l+1)j_l(kR) = kR\,j_{l-1}(kR) = 0 \implies j_{l-1}(kR) = 0. \tag{6}$$
   The smallest positive root over all $l \ge 1$ is at **$l = 1$** (3-fold degenerate, $m = -1,0,1$), $j_0(kR) = 0 \implies kR = \pi$, giving:
   $$\lambda_{T1} = \frac{\mu_0 R^2}{\pi^2} \approx 0.101321183642338\,\mu_0 R^2, \qquad \mathbf{J}^*_{T1}(\mathbf{r}) \propto j_1\!\left(\frac{\pi r}{R}\right)\sin\theta\,\hat{\boldsymbol{\phi}}. \tag{7}$$
4. **Exact spectrum on $\mathcal{H}_P$**: for $\mathbf{J}_P \in \mathcal{H}_P$, $\mathbf{B} = \nabla\times\mathbf{A} = h(r)\mathbf{X}_{lm}$ is purely toroidal. Outside $B_R$, $\nabla\times\mathbf{B} = 0$ forces $h \equiv 0$, so $h(R) = 0$. Inside $B_R$, $\nabla\times\nabla\times\mathbf{B} = k^2\mathbf{B}$ gives $h(r) = j_l(kr)$ with $j_l(kR) = 0$ (which automatically enforces $\mathbf{J}_P\cdot\hat{\mathbf{r}} = \mu_0^{-1}\hat{\mathbf{r}}\cdot\nabla\times\mathbf{B} = 0$ on $\partial B_R$). The smallest positive root is at $l = 1$, $x_{1,1} \approx 4.493409457909064$ ($\tan x = x$):
   $$\lambda_{P1} = \frac{\mu_0 R^2}{x_{1,1}^2} \approx 0.049527682827557\,\mu_0 R^2 \approx 0.488819\,\lambda_{T1}. \tag{8}$$
5. **Exact analytical upper bound on $\|\mathcal{M}_0\|$ (for $\mathcal{H}_P \oplus \mathcal{H}_h$)**: since $0 \le \mathcal{P}_\perp \le I$, $\|\mathcal{M}_0\| \le \|\mathbf{1}_{B_R}\mu_0(-\Delta)^{-1}\mathbf{1}_{B_R}\|$. The scalar Newtonian potential on $B_R$ satisfies the same matching condition (6), plus $l = 0$: $(x j_0(x))' = \cos x = 0 \implies x = \pi/2$, giving:
   $$\|\mathcal{M}_0\| \le \lambda_{\mathrm{all}} = \frac{4\mu_0 R^2}{\pi^2}. \tag{9}$$

*Why the naive unconstrained bound fails.* On $\mathcal{H}_P \oplus \mathcal{H}_h$ for $l = 1$, allowing arbitrary $\mathbf{J}_h$ (e.g., $\mathbf{J} = f(r)\hat{\mathbf{z}}$, a rod ending on surface charge at the north/south poles of $\partial B_R$) yields $\lambda = 0.272256\,\mu_0 R^2 = 2.6871\,\lambda_{T1}$ (for uniform $f(r) = 1$, $\lambda = 4/15 = 0.266667\,\mu_0 R^2$). Such a current cannot self-resonate in quasistatics because its pole charges create $W_{e,\text{out}} = \frac{5}{4(k_0 R)^2} W_m \gg W_m$.

### 3.2 Exterior Electric-Energy Suppression of $\mathbf{J}_h$

Let $\mathbf{J}_{\mathrm{eff}} = \mathbf{J}_c + \mathbf{J}_d$. Outside $B_R$, $\Delta\Phi = 0$ with multipole expansion $\Phi(\mathbf{r}) = \sum_{l\ge 1, m} \frac{Q_{lm}}{(2l+1)\varepsilon_0 r^{l+1}} Y_{lm}(\theta,\phi)$ ($l=0$ vanishes by net charge neutrality). Integrating (1) against the harmonic function $h_{lm}^* = r^l Y_{lm}^*$ over a slightly larger ball $B_{R+\eta}$ (where $\mathbf{J}_{\mathrm{eff}} = 0$ on $\partial B_{R+\eta}$) gives:
$$Q_{lm} = -\varepsilon_0 \oint_{\partial B_{R+\eta}} (h_{lm}^*\partial_r\Phi - \Phi\partial_r h_{lm}^*)\,dS = -\frac{1}{i\tilde{\omega}}\int_{B_R} \nabla(r^l Y_{lm}^*) \cdot \mathbf{J}_{\mathrm{eff}}\,dV.$$
Using the orthonormal basis $\mathbf{e}_{lm} = \nabla(r^l Y_{lm}) / \sqrt{l R^{2l+1}}$ of $\mathcal{H}_h$ (since $\|\nabla(r^l Y_{lm})\|_{L^2(B_R)}^2 = l R^{2l+1}$), write $a_{lm} = \langle \mathbf{e}_{lm}, \mathbf{J}_{\mathrm{eff}}\rangle_{L^2(B_R)}$. The exterior electric energy is exactly:
$$W_{e,\mathrm{out}} = \frac{\varepsilon_0}{4}\int_{r > R}|\nabla\Phi|^2\,dV = \frac{1}{4\varepsilon_0|\tilde{\omega}|^2}\sum_{l=1}^\infty\sum_{m=-l}^l \frac{l(l+1)}{(2l+1)^2}|a_{lm}|^2.$$
Because $\frac{d}{dl}\frac{l(l+1)}{(2l+1)^2} = \frac{1}{(2l+1)^3} > 0$, the minimum over all $l \ge 1$ is $\frac{2}{9}$ (achieved at $l=1$, rising monotonically to $\frac{1}{4}$ as $l \to \infty$). Combining with $W_{e,\mathrm{out}} \le W_e = W_m$ gives the exact inequality:
$$\|\mathbf{u}\|_{L^2(B_R)}^2 \equiv \|\mathcal{P}_h(\mathbf{J}_c + \mathbf{J}_d)\|_{L^2(B_R)}^2 \le 18\varepsilon_0|\tilde{\omega}|^2 W_m. \tag{10}$$

### 3.3 Proof of Theorem 1

Decompose $\mathbf{J}_c = \mathbf{J}_{c,T} + \mathbf{J}_{c,P} + \mathbf{J}_{c,h} + \mathbf{J}_{c,0}$ and $\mathbf{J}_d = \mathbf{J}_{d,T} + \mathbf{J}_{d,P} + \mathbf{J}_{d,h} + \mathbf{J}_{d,0}$, and set $\mathbf{u} = \mathbf{J}_{c,h} + \mathbf{J}_{d,h}$. By orthogonality of $\mathcal{H}_T$ and $\mathcal{H}_P \oplus \mathcal{H}_h$ in both $L^2(B_R)$ and $\mathcal{M}_0$, and $\mathcal{M}_0\mathcal{H}_0 = 0$:
$$4 W_m = \langle \mathbf{J}_{c,T} + \mathbf{J}_{d,T}, \mathcal{M}_0(\mathbf{J}_{c,T} + \mathbf{J}_{d,T})\rangle + \langle \mathbf{J}_{c,P} + \mathbf{J}_{d,P} + \mathbf{u}, \mathcal{M}_0(\mathbf{J}_{c,P} + \mathbf{J}_{d,P} + \mathbf{u})\rangle.$$
Applying Cauchy–Schwarz / Young's inequality $(a + b)^2 \le (1+\eta)a^2 + (1+\eta^{-1})b^2$ to each block (for any $\eta_1 \ge 0$, $\eta_2 > 0$, using $0^2 \cdot \eta_1^{-1} = 0$ if $\mathbf{J}_d = 0$) together with (7)–(9) and $\|\mathbf{J}_{d,P} + \mathbf{u}\|^2 = \|\mathbf{J}_{d,P}\|^2 + \|\mathbf{u}\|^2$:
$$4 W_m \le \lambda_{T1}(1+\eta_1)\|\mathbf{J}_{c,T}\|^2 + \lambda_{P1}(1+\eta_2)\|\mathbf{J}_{c,P}\|^2 + \lambda_{\mathrm{all}}\Bigl[(1+\eta_1^{-1})\|\mathbf{J}_{d,T}\|^2 + (1+\eta_2^{-1})(\|\mathbf{J}_{d,P}\|^2 + \|\mathbf{u}\|^2)\Bigr].$$
Choose $\eta_2 = \frac{\lambda_{T1}}{\lambda_{P1}}(1+\eta_1) - 1 = \frac{x_{1,1}^2}{\pi^2}(1+\eta_1) - 1 > 1.0457$, so that $\lambda_{P1}(1+\eta_2) = \lambda_{T1}(1+\eta_1)$. Since $\|\mathbf{J}_{c,T}\|^2 + \|\mathbf{J}_{c,P}\|^2 \le \|\mathbf{J}_c\|^2$ and $\|\mathbf{J}_{d,T}\|^2 + \|\mathbf{J}_{d,P}\|^2 \le \|\mathbf{J}_d\|^2$:
$$4 W_m \le \lambda_{T1}(1+\eta_1)\|\mathbf{J}_c\|^2 + \lambda_{\mathrm{all}}(1+\eta_2^{-1})\|\mathbf{u}\|^2 + \lambda_{\mathrm{all}}\max(1+\eta_1^{-1}, 1+\eta_2^{-1})\|\mathbf{J}_d\|^2. \tag{11}$$

- **Case A: Vacuum insulation ($\varepsilon' = \varepsilon_0, \sigma_d = 0 \implies \mathbf{J}_d \equiv 0$).** Set $\eta_1 = 0$, giving $1 + \eta_2^{-1} = \frac{x_{1,1}^2}{x_{1,1}^2 - \pi^2} \approx 1.95628$. Substituting (9) and (10) yields:
  $$4 W_m \left[1 - \frac{18 x_{1,1}^2}{\pi^2(x_{1,1}^2 - \pi^2)}|\tilde{k}_0 R|^2\right] \le \frac{\mu_0 R^2}{\pi^2}\|\mathbf{J}_c\|_{L^2(B_R)}^2 \le \frac{2\mu_0\sigma_{\max} R^2}{\pi^2} P_c.$$
  Whenever $|\tilde{k}_0 R| < \pi\sqrt{(x_{1,1}^2 - \pi^2)/(18 x_{1,1}^2)} \approx 0.52941$ (recall for any ringing mode $Q \ge \frac{1}{2}$, $|\tilde{k}_0 R| \le \sqrt{2} k_0 R$), dividing by $2 P_c / \omega_0$ yields the exact bound:
  $$Q = \frac{2\omega_0 W_m}{P_c} \le \frac{\mu_0\sigma_{\max}\omega_0 R^2}{\pi^2\bigl(1 - c_k |\tilde{k}_0 R|^2\bigr)}, \qquad c_k = \frac{18 x_{1,1}^2}{\pi^2(x_{1,1}^2 - \pi^2)} \approx 3.56778. \tag{12}$$

- **Case B: Lossy/high-$\varepsilon'$ dielectric inside $B_R$ ($\varepsilon_0 \le \varepsilon' \le \varepsilon_{\max}$, $\tan\delta \le \tan\delta_{\max}$).** Using $|\sigma_d - i\tilde{\omega}(\varepsilon' - \varepsilon_0)|^2 = \sigma_d^2 - 2\gamma\sigma_d(\varepsilon'-\varepsilon_0) + |\tilde{\omega}|^2(\varepsilon'-\varepsilon_0)^2 \le (\omega_0^2\tan^2\delta_{\max} + |\tilde{\omega}|^2)\varepsilon'^2 \le |\tilde{\omega}|^2(1+\tan^2\delta_{\max})\varepsilon_{\max}\varepsilon'$, and bounding $\frac{1}{4}\int_{\Omega_d}\varepsilon'|\mathbf{E}|^2\,dV \le (1 + O(|\tilde{k}_0 R|))W_e = (1 + O(|\tilde{k}_0 R|))W_m$ (via $\mathbf{E} = -\nabla\Phi + i\tilde{\omega}\mathbf{A}$, $\|\mathbf{A}\|_{L^2(B_R)}^2 = \langle\mathbf{J}_{\mathrm{eff}}, \mathcal{M}_0^2\mathbf{J}_{\mathrm{eff}}\rangle \le \|\mathcal{M}_0\|(4 W_m) \le \frac{16\mu_0 R^2}{\pi^2} W_m$, and Young's inequality with parameter $|\tilde{k}_0 R|$), we obtain:
  $$\|\mathbf{J}_d\|_{L^2(B_R)}^2 \le 4|\tilde{\omega}|^2 \varepsilon_{\max}(1+\tan^2\delta_{\max})\bigl(1 + O(|\tilde{k}_0 R|)\bigr) W_m.$$
  Substituting into (11) with $\eta_1 = \frac{2}{\pi}\sqrt{1+\tan^2\delta_{\max}}\,|\tilde{k}_{\max} R|$ (where $|\tilde{k}_{\max}| = |\tilde{\omega}|\sqrt{\mu_0\varepsilon_{\max}}$) gives:
  $$Q_c = \frac{2\omega_0 W_m}{P_c} \le \frac{\mu_0\sigma_{\max}\omega_0 R^2}{\pi^2}\bigl[1 + O(|\tilde{k}_{\max} R|\sqrt{1+\tan^2\delta_{\max}})\bigr]. \tag{13}$$
  (Notice the dielectric-cavity crossover occurs when $|\tilde{k}_{\max} R| \sim O(1)$, i.e., when the resonator approaches half a wavelength *inside the dielectric* — at which point Mie displacement currents can sustain resonance without conductors, capped instead by $Q \le 1/\tan\delta$.) $\blacksquare$

### 3.4 Numerical Verification and Exact S-Lemma Check for $(\mathcal{H}_P, \mathcal{H}_h)$

Table 1 verifies the spectral discretization of $\mathcal{M}_0$ on $\mathcal{H}_T$ ($l=1$, Gauss–Legendre radial quadrature of $G_1(r,r') = \frac{1}{3} r_< / r_>^2$, algebraic $O(N^{-2})$ convergence from the derivative kink at $r = r'$) and on $\mathcal{H}_P$ ($l=1$, spectral basis $(1-r)r^l P_n(2r-1)$, exponential convergence to machine precision by $N = 12$).

| Toroidal $\mathcal{H}_T$ ($l=1$) $N$ | $\lambda_1/(\mu_0 R^2)$ | Rel. err. vs. $1/\pi^2$ | Poloidal $\mathcal{H}_P$ ($l=1$) $N$ | $\lambda_1/(\mu_0 R^2)$ | Rel. err. vs. $1/x_{1,1}^2$ |
|---:|---:|---:|---:|---:|---:|
| 10 | 0.10252460609066 | $1.19 \times 10^{-2}$ | 4 | 0.04952696317369 | $1.45 \times 10^{-5}$ |
| 20 | 0.10163548670072 | $3.10 \times 10^{-3}$ | 6 | 0.04952768245536 | $7.52 \times 10^{-9}$ |
| 40 | 0.10140161897278 | $7.94 \times 10^{-4}$ | 8 | 0.04952768282748 | $1.49 \times 10^{-12}$ |
| 80 | 0.10134153707936 | $2.01 \times 10^{-4}$ | 12 | 0.04952768282756 | $3.22 \times 10^{-15}$ |
| 160 | 0.10132630337427 | $5.05 \times 10^{-5}$ | 16 | 0.04952768282756 | $2.38 \times 10^{-15}$ |
| 320 | 0.10132246754802 | $1.27 \times 10^{-5}$ | 20 | 0.04952768282756 | $2.66 \times 10^{-15}$ |
| 640 | 0.10132150511858 | $3.17 \times 10^{-6}$ | 24 | 0.04952768282756 | $2.94 \times 10^{-15}$ |

Exact values (50-digit `mpmath`): $\lambda_{T1}/(\mu_0 R^2) = 1/\pi^2 = 0.10132118364233778$, $\lambda_{P1}/(\mu_0 R^2) = 1/x_{1,1}^2 = 0.04952768282755748$. Higher multipoles (at $N = 320$): $\mathcal{H}_T$ $l=2$ gives $0.049528$, $l=3$ gives $0.030105$.

Table 2 reports the exact S-lemma maximization of $\lambda$ on the coupled $(\mathcal{H}_P, \mathcal{H}_h)$ block ($l = 1$, $N = 16$; converged to $<10^{-10}$ across $N = 8, 12, 16, 20$) subject to $W_{e,\text{out}}[\mathbf{J}_h] \le W_m[\mathbf{J}_P + \mathbf{J}_h]$, verifying Eq. (12) directly (also plotted in Fig. 2b).

| $k_0 R$ | $\lambda_{Ph,\max}/(\mu_0 R^2)$ | $\lambda_{Ph,\max}/\lambda_{T1}$ | Theorem 1 bound $\lambda_{T1}/(1 - c_k (k_0 R)^2)$ |
|---:|---:|---:|---:|
| 0.001 | 0.04955892 | 0.4891 | 0.10132155 |
| 0.010 | 0.04984542 | 0.4920 | 0.10135735 |
| 0.050 | 0.05124078 | 0.5057 | 0.10223305 |
| 0.100 | 0.05328998 | 0.5260 | 0.10506984 |
| 0.200 | 0.05861468 | 0.5785 | 0.11818791 |
| 0.300 | 0.06612087 | 0.6526 | 0.14924316 |
| 0.400 | 0.07687547 | 0.7587 | 0.23609427 |
| 0.500 | 0.09278576 | 0.9158 | 0.93767590 |
| $\infty$ (unconstr.) | 0.27225617 | 2.6871 | — |

Even at $k_0 R = 0.5$, open harmonic currents cannot beat the pure closed toroidal mode $J_{T1}$.

---

## 4. Extensions: Skin-Depth Crossover, Drude Dispersion, Dielectric Loss, and Radiation

### 4.1 Single-Layer Skin-Effect vs. Multi-Layer Crossover ($M$ Concentric Shells)

Theorem 1 holds for *all* $R/\delta$, including $R \gg \delta$. Why does a solid coil scale only as $Q_c \sim R/\delta$ while Theorem 1 allows $(R/\delta)^2$? Because Faraday's law forces current into a skin layer $\delta$ inside a single thick solid conductor, whereas insulated thin filaments (transposed Litz wire with strand radius $a_f \ll \delta^2/R$) or $M$ series-connected concentric thin shells ($t \ll \delta^2/R$) force current uniformly across $B_R$.

To verify this transition with exact finite-$\delta$ physics, consider $M$ concentric spherical conducting shells spanning $[r_{\text{in}}, R]$ with equal shell thickness $t = f(R - r_{\text{in}})/M$, carrying azimuthal sheet currents $K_\phi = K_j \sin\theta$. Using the exact 1D Helmholtz (Dowell) dissipation per unit area in a slab of thickness $t$ with tangential fields $H_{\text{in},j}$ and $H_{\text{out},j}$ ($u = t/\delta$, $K_j = H_{\text{out},j} - H_{\text{in},j}$, $\bar{H}_j = \frac{1}{2}(H_{\text{in},j}+H_{\text{out},j})$):
$$p_j = \frac{1}{2\sigma\delta}\left[\frac{1}{2}|K_j|^2 F_1(u) + 2|\bar{H}_j|^2 F_2(u)\right], \qquad F_1(u) = \frac{\sinh u + \sin u}{\cosh u - \cos u}, \quad F_2(u) = \frac{\sinh u - \sin u}{\cosh u + \cos u}. \tag{14}$$
(Checked symbolically: $F_1(u) = \frac{2}{u} + \frac{u^3}{90} + \cdots$, $F_2(u) = \frac{u^3}{6} + \cdots$ as $u \to 0$; $F_1, F_2 \to 1$ as $u \to \infty$.)

- **Single spherical shell ($M = 1$).** $H_{\text{in}} = -\frac{2}{3}K_0\sin\theta$, $H_{\text{out}} = \frac{1}{3}K_0\sin\theta$, $\bar{H} = -\frac{1}{6}K_0\sin\theta$.
  - *One-sided Leontovich ($P_c = \frac{1}{2}R_s\int |\mathbf{K}|^2 dS$)*: $Q_c = \frac{2}{3}(R/\delta)$ (multipole general: $\frac{2}{2l+1} R/\delta$).
  - *Two-sided thick shell ($u \to \infty$)*: $|\mathbf{H}_{\text{in}}|^2 + |\mathbf{H}_{\text{out}}|^2 = \frac{5}{9}|\mathbf{K}|^2$, giving $Q_c = \frac{6}{5}(R/\delta) = 1.2000\,(R/\delta)$ (multipole general: $\frac{2(2l+1)}{2l^2+2l+1} R/\delta$).
  - *Optimal thickness ($u^* = \pi$)*: both $F_1'(u)$ and $F_2'(u)$ vanish identically at $u = \pi$ ($F_1(\pi) = \tanh(\pi/2)$, $F_2(\pi) = \coth(\pi/2)$), giving:
    $$Q_c^{\text{shell,opt}} = \frac{12}{9\tanh(\pi/2) + \coth(\pi/2)}\frac{R}{\delta} \approx 1.284150\,\frac{R}{\delta}.$$
  - *Exact spherical complex-$\sigma$ verification (Chebyshev collocation, $N_c = 16, 24, 32, 48, 64$)*: solving $y'' - (2/r^2 - 2i/\delta^2)y = -r$ for $y = r A_\phi$ at $R/\delta = 50, t/R = 0.1$ yields $Q_c/(R/\delta) = 1.1974373393$ identically at all $N_c \ge 16$ (with internal $\mathbf{B}$-vs-$\mathbf{J}$ energy consistency $|W_B - W_J|/W_B = 5.6 \times 10^{-13}$ at $N_c = 16$). At $R/\delta = 100$, the exact optimum is $t^*/\delta = 3.1769$, $Q_c/(R/\delta) = 1.268388$ (vs. slab $1.26398$ at $t/\delta = \pi$).

- **Multi-layer crossover ($M \to \infty$, Table 3 and Fig. 1b).** At $R/\delta = 20$ ($Q_{\max}^{\text{vol}} = 81.06$), $R/\delta = 100$ ($Q_{\max}^{\text{vol}} = 2026.4$), and $R/\delta = 500$ ($Q_{\max}^{\text{vol}} = 50660.6$), increasing $M$ first *degrades* $Q_c$ due to proximity loss ($t \sim \delta$), then rebounds and converges monotonically to $100\%$ of Theorem 1 as $t \ll \delta^2/R$ ($r_{\text{in}} = 0.02 R$, $f_{\mathrm{fill}} = 1$, $K_j = j_1(\pi r_j/R)$; note that at $M = 1$ the single thick shell spans $[0.02R, R]$ with midpoint $r_1 = 0.51R$, giving $Q_c \approx 0.612\,R/\delta$ rather than $1.20\,R/\delta$ for a thin shell at $r_1 \approx R$):

| $M$ | $R/\delta = 20$: $Q_c$ (% bound) | $R/\delta = 100$: $Q_c$ (% bound) | $R/\delta = 500$: $Q_c$ (% bound) |
|---:|---:|---:|---:|
| 1 | 12.24 (15.10%) | 61.20 (3.02%) | 306.00 (0.60%) |
| 10 | 7.02 (8.66%) | 28.40 (1.40%) | 142.02 (0.28%) |
| 100 | 69.20 (85.37%) | 19.42 (0.96%) | 14.65 (0.03%) |
| 1000 | 80.92 (99.83%) | 977.93 (48.26%) | 75.66 (0.15%) |
| 5000 | 81.05 (99.99%) | 1943.09 (95.89%) | 1822.05 (3.60%) |

- **Fixed minimum foil thickness $d_{\min} \ll \delta$.** Packing $M$ layers of fixed thickness $t = d_{\min}$ balances transport ($\propto 1/(Mt)$) and proximity eddy loss ($\propto M t^3 / \delta^4$) at $M^* \approx \sqrt{3}(\delta/d_{\min})^2$ (when $R d_{\min} \gtrsim \delta^2$). At $R/\delta = 1000$ (`bounds_data.json`): for $t/R = 10^{-3}$ ($t/\delta = 1$), $M^* = 5$, $Q_c = 1778.0 = 1.778\,(R/t)$; for $t/R = 3\times 10^{-4}$ ($t/\delta = 0.3$), $M^* = 54$, $Q_c = 5701.2 = 1.710\,(R/t)$; for $t/R = 10^{-4}$ ($t/\delta = 0.1$), $M^* = 510$, $Q_c = 16753.5 = 1.675\,(R/t)$. Thus a fixed minimum feature size $d_{\min} \ll \delta$ replaces the $(R/\delta)^2$ bound by a frequency- and conductivity-independent cap $Q_c \sim c\,R/d_{\min}$, i.e., $V_{\min} \propto d_{\min}^3 Q_{\min}^3$. (Analogously, for Litz wire of strand radius $a_f$, eddy/transport ratio scales as $f^2(R a_f / \delta^2)^2$, giving the same crossover at $a_f \sim \delta^2/R$.)

- **Practical caveat (transposition & series self-resonance).** In a spherical coil, radial $B_r$ penetrates wide ribbons, so reaching $J_{T1}$ requires Litz transposition (which keeps inter-strand voltage tiny, $W_{e,\text{self}}/W_m \sim (k_d \ell_{\text{tr}})^2 \ll 1$ for transposition pitch $\ell_{\text{tr}} \ll \lambda_d$). In contrast, a **nested multilayer toroidal foil coil** has $B_\perp \equiv 0$ identically (no wire transposition needed!), and at $R/\delta = 50$ ($u = a/b = 0.90$, exact Dowell formula) achieves $Q_c = 148.09 = 2.96\,(R/\delta)$ at $M = 2000$ — **$60.1\%$** of the poloidal bound $\lambda_{P1}$ (Table 4); note however that *series*-connected $M$-layer foils hit self-resonance when $M \gtrsim (k_d R)^{-1}$ since $W_{e,\text{self}}/W_m \sim M^2 (R/h)(k_d R)^2$.

### 4.2 Drude Metals and Lossy Dielectrics (Theorem 2)

For a Drude metal, Eq. (4) gives $Q = \frac{2\omega_0(W_m + W_k)}{P_c + P_d}$, with $W_k = \frac{\tau}{2} P_c$ and exact energy balance $W_m + W_k = W_e$. In the Theorem 1 proof, replacing $W_{e,\mathrm{out}} \le W_m$ by $W_{e,\mathrm{out}} \le W_e = W_m + W_k$ yields $4 W_m \le \lambda_{T1}(1+\eta_1)\|\mathbf{J}_c\|^2 + C(W_m + W_k)$ with $C = O(|\tilde{k}_{\max} R|\sqrt{1+\tan^2\delta_{\max}})$ (and $C = O(|\tilde{k}_0 R|^2)$ when $\mathbf{J}_d = 0$). Adding $4 W_k = 2\tau P_c = \frac{\tau}{\sigma_0}\|\mathbf{J}_c\|^2$ to both sides gives:
$$4(W_m + W_k)\bigl(1 - C/4\bigr) \le \left(2\tau + \frac{2\mu_0\sigma_0 R^2}{\pi^2}(1+\eta_1)\right) P_c \implies \frac{2\omega_0(W_m + W_k)}{P_c} \le \left(\omega_0\tau + \frac{\mu_0\sigma_0\omega_0 R^2}{\pi^2}\right)\bigl[1 + O(|\tilde{k}_{\max} R|\sqrt{1+\tan^2\delta_{\max}})\bigr].$$
For the dielectric, $P_d = \frac{1}{2}\int_{\Omega_d}\omega_0\varepsilon'(\tan\delta)|\mathbf{E}|^2\,dV \le 2\omega_0(\tan\delta)_{\max} W_{e,d} = 2\omega_0\eta_e(\tan\delta)_{\max} W_e$ (with equality if $\tan\delta$ is uniform across $\Omega_d$). Therefore:
$$\frac{1}{Q} = \frac{P_c}{2\omega_0(W_m + W_k)} + \frac{P_d}{2\omega_0 W_e} \ge \frac{1}{\bigl(\omega_0\tau + \frac{\mu_0\sigma_0\omega_0 R^2}{\pi^2}\bigr)\bigl[1 + O(|\tilde{k}_{\max} R|\sqrt{1+\tan^2\delta_{\max}})\bigr]} + \eta_e \tan\delta. \tag{15}$$
In terms of the London/plasma skin depth $\lambda_L = c/\omega_p = (\mu_0\sigma_0/\tau)^{-1/2}$ ($\approx 18.5$ nm for Cu), the crossover from kinetic-inductance (plasmonic) to magnetic-inductance (circuit) dominance occurs at $R = \pi\lambda_L \approx 58$ nm.

*Kelvin spherical inversion lower bound on $\eta_e$.* Suppose all of $B_R \setminus \Omega_c$ is filled with a dielectric $(\varepsilon_r \ge 1, \tan\delta)$ (no interior air voids), with vacuum outside $B_R$, **and** the conductor is in the good-conductor regime ($\sigma_c \gg \omega_0\varepsilon'$, so internal electric energy is negligible, $W_{e,c} \ll W_e$; inductive fields contribute only $O(|\tilde{k}_0 R|)$). Expanding the harmonic potential on $\partial B_R$ as $\Phi(R,\theta,\phi) = \sum_{l\ge 1, m} c_{lm} Y_{lm}$ gives $W_{e,\text{out}} = \frac{\varepsilon_0 R}{4}\sum_{l,m}(l+1)|c_{lm}|^2$. By Dirichlet's principle (comparing $\Phi$ on $B_R$ against the vacuum harmonic extension $\tilde{\Phi} = \sum c_{lm}(r/R)^l Y_{lm}$ with the same boundary values; internal equipotential conductors only increase Dirichlet energy):
$$W_{e,d} = \frac{\varepsilon_r\varepsilon_0}{4}\int_{B_R}|\nabla\Phi|^2\,dV \ge \frac{\varepsilon_r\varepsilon_0 R}{4}\sum_{l=1}^\infty\sum_m l|c_{lm}|^2 \ge \frac{\varepsilon_r}{2} W_{e,\text{out}},$$
since $l/(l+1) \ge \frac{1}{2}$ for all $l \ge 1$. Hence $\eta_e = W_{e,d}/(W_{e,d} + W_{e,\text{out}}) \ge \frac{\varepsilon_r}{\varepsilon_r + 2}$ (approaching $\frac{\varepsilon_r}{\varepsilon_r + 1}$ for fine gaps $l \gg 1$). Consequently, in the good-conductor regime when the dielectric fills $B_R\setminus\Omega_c$, $Q \le \frac{\varepsilon_r + 2}{\varepsilon_r \tan\delta}$ regardless of geometry. *(Counterexample if $W_{e,c}$ is not negligible: a Drude sphere $r < 0.999 R$ coated with $\varepsilon_r = 10$ dielectric on $[0.999 R, R]$ with no air void at its localized surface-plasmon resonance $\varepsilon_m = -2.0216$ stores nearly all electric energy inside the metal, yielding $\eta_e = W_{e,d}/W_e = 0.00676 \ll 10/12 = 0.8333$.)* If instead vacuum gaps are allowed inside $B_R$, a vacuum parallel-plate capacitor achieves $\eta_e \to 0$.

### 4.3 Full-Maxwell Radiation Ceiling

For the optimal toroidal current $\mathbf{J}^*_{T1} = j_1(\pi r/R)\sin\theta\,\hat{\boldsymbol{\phi}}$, the magnetic dipole moment integral is $I_m = \int_0^1 r^3 j_1(\pi r)\,dr = 3/\pi^3$ and the norm integral is $I_2 = \int_0^1 r^2 j_1(\pi r)^2\,dr = 1/(2\pi^2)$ (both verified symbolically). Hence $Q_{\text{rad}} = \frac{9 I_2}{\pi^2 I_m^2}(k_0 R)^{-3}$ equals:
$$Q_{\text{rad}}^{(T1)} = \frac{\pi^2}{2}(k_0 R)^{-3} \approx 4.934802\,(k_0 R)^{-3}, \qquad \text{vs.}\quad Q_{\text{rad}}^{(\text{shell})} = 3\,(k_0 R)^{-3}$$
(the spherical shell factor 3 matches Thal's classic TE$_{10}$ bound including interior energy). Equating $Q_{\max}^{\text{vol}} = Q_{\text{rad}}^{(T1)}$ gives the radiation crossover for unshielded dipolar modes:
$$(k_0 R)_{\text{rad}} = \left(\frac{\pi^4}{2}\frac{\omega_0\varepsilon_0}{\sigma_{\max}}\right)^{1/5} \approx 2.1753\left(\frac{\omega_0\varepsilon_0}{\sigma_{\max}}\right)^{1/5}.$$
For Cu at 100 MHz ($\omega_0\varepsilon_0/\sigma = 9.59\times 10^{-11}$), $(k_0 R)_{\text{rad}} \approx 0.02157$ ($R_{\text{rad}} \approx 10.29$ mm, $Q \approx 4.92\times 10^5$); beyond $R_{\text{rad}}$, optimal unshielded currents cancel their dipole moment and shift to higher multipoles (just as in Ref. [2], Fig. 2c iv–v), while shielded toroidal/re-entrant designs eliminate radiation altogether ($Q_{\text{rad}} = \infty$).

### 4.4 Magnetic Cores ($\mu_r > 1$)

If a linear isotropic magnetic material ($\mu_r > 1$, magnetic loss tangent $\tan\delta_\mu$) occupies a region $\Omega_m \subseteq B_R$ storing magnetic energy fraction $\eta_m = W_{m,\mu}/W_m$, then $\lambda_{T1}$ scales at most by $\mu_r$ (when filling all $\mathbb{R}^3$, strictly less when confined to $B_R$), while magnetic hysteresis/eddy loss adds $\eta_m \tan\delta_\mu$ to $Q^{-1}$: $Q^{-1} \ge [\mu_r Q_{\max}^{\text{vol}}(\mu_0)]^{-1} + \eta_m\tan\delta_\mu + \eta_e\tan\delta_e$.

---

## 5. Tightness Across 3D Circuit Geometries Inscribed in $B_R$

All geometries below fit strictly inside $B_R$. Table 4 compares **uniform-current** ($t \ll \delta$) and **skin-effect** ($t \gtrsim \delta$) performance against the corresponding global bounds.

### Table 4A: Uniform-Current Regime ($t \ll \delta$), Normalized to $\mu_0\sigma\omega_0 R^2$ (or $\mu_0\sigma\omega_0 R t$ for Thin Shells)

| Geometry inside $B_R$ | Optimal parameters | $Q_c / (\mu_0\sigma\omega_0 R^2)$ | % of $\lambda_{T1} = 1/\pi^2$ | Notes |
|---|---|---:|---:|---|
| **Global bound (Thm. 1)** | $J_\phi = j_1(\pi r/R)\sin\theta$ | **0.101321** | **100.00%** | Exact, all $\mathbf{J} \in L^2(B_R)$ (up to $O(k_{\max}R)$) |
| Ball-filling $J_\phi = J_0\sin\theta$ | full ball | 0.100000 | 98.70% | Exact ($1/10$); matches $M \to \infty$ shell |
| Ball-filling $J_\phi = J_0 r\sin\theta$ | full ball | 0.095238 | 94.00% | Exact ($2/21$) |
| Ball-filling $J_\phi = J_0$ (const.) | full ball | 0.094204 | 92.97% | Multipole sum (weight 0.99996) |
| Solid circular torus, opt. $J_\phi$ | $a/b = 0.95$ ($a/R = 0.487$) | 0.082390 | 81.32% | Axisym. generalized eig., $N_r=16$ |
| Solid circular torus, unif. $J_\phi$ | $a/b = 0.95$ ($a/R = 0.487$) | 0.078087 | 77.07% | Smooth polar GL ($N_r=12, N_\theta=24$) |
| Multilayer rect. solenoid, unif. $J_\phi$ | $r_1/R=0.170,\,r_2/R=0.876,\,h/R=0.482$ | 0.073087 | 72.13% | $N_r=20, N_z=24$ ($Q_{\text{opt }J}=0.075396$) |
| Inscribed Brooks coil | $r_2=2r_1,\,h=0.5r_1$ | 0.050641 | 49.98% | Max $L$ for fixed wire length, not max $Q$ |
| **Poloidal shielded bound (Cor. 1)** | $B_\phi = j_1(x_{1,1}r/R)\sin\theta$ | **0.049528** | **48.88%** | Exact ($1/x_{1,1}^2$), $B_{\text{out}} = 0$ |
| Multilayer toroidal foil, opt. $j(r_m)$ | $a/b = 0.9454$ | 0.031309 | 30.90% | **63.22%** of $\lambda_{P1}$; $B_\perp \equiv 0$, no Litz! |
| Multilayer toroidal foil, unif. $j$ | $a/b = 0.9034$ | 0.029755 | 29.37% | **60.08%** of $\lambda_{P1}$; $B_\perp \equiv 0$ |
| *Thin-shell family ($Q_c/(\mu_0\sigma\omega_0 R t)$)* | | | | |
| Spherical thin-wall coil | $K_\phi = K_0\sin\theta$ on $\partial B_R$ | 0.333333 | — | Exact ($1/3$) |
| Single-layer cyl. solenoid (thin) | $l/D = 0.75$ | 0.249204 | — | $74.76\%$ of spherical thin-wall |
| Single-layer circ. toroid (thin) | $a/b = 1/\sqrt{2}$ | 0.171573 | — | Exact ($3 - 2\sqrt{2}$), shielded |

### Table 4B: Single-Layer Skin-Effect Regime ($t \gtrsim \delta$), Normalized to $R/\delta$

| Geometry inside $B_R$ | Optimal parameters | $Q_c / (R/\delta)$ | Ratio to 2s-shell ($6/5$) | Method / Shielding |
|---|---|---:|---:|---|
| Optimal single spherical shell | $t^* = \pi\delta$ (slab limit) | **1.284150** | 107.0% | Exact 1D Dowell (1.26839 at $R/\delta=100$) |
| Thick 2-sided spherical shell | $t \gg \delta$, $K_\phi \propto \sin\theta$ | **1.200000** | 100.0% | Exact ($6/5$), unshielded |
| Single-layer cyl. solenoid ($H_z$ only) | $l/D = 0.60$ | 0.812214 | 67.7% | Exact elliptic sheet, $N=200$ |
| Single-layer cyl. solenoid ($H_z + H_\rho$) | $l/D = 0.60$ | 0.670500 | 55.9% | Conservative incl. $2H_\rho^2$ |
| 1-sided spherical shell ($R_s|\mathbf{K}|^2$) | $K_\phi \propto \sin\theta$ on $\partial B_R$ | 0.666667 | 55.6% | Exact ($2/3$) |
| 2D planar square bound (ACM [2], Eq. 6) | square half-diag. $a = R$, $2\delta$ | 0.600 | 50.0% | Quoted from arXiv:2604.20497 Eq. (6) |
| Thin-wire single-turn loop (approx.) | $a/R = 0.2285$ | 0.592383 | 49.4% | $2(a/R)[\ln(8(R-a)/a)-2]$ |
| **Fat solid circular torus (exact BEM)** | $a/b = 0.2318$ ($a/R = 0.1881$) | **0.505137** | 42.1% | Exact $\mathbf{H}\cdot\hat{\mathbf{n}}=0$, $N=384$ |
| **Spherical re-entrant LC cavity** | $a_p/R = 0.24411$, gap $g \ll R$ | **0.369036** | 30.8% | Exact closed form, **100% shielded** |
| Single-layer circular toroid | $a/b = 1/\sqrt{2}$ | 0.343146 | 28.6% | Exact ($6-4\sqrt{2}$), **100% shielded** |
| Cylindrical re-entrant LC cavity | $a_p/r_0 = 0.27845,\,h/r_0 = 0.65304$ | 0.326907 | 27.2% | Exact ($r_0/a_p=3.591$), **100% shielded** |
| 2D planar square bound (ACM [2], Eq. 4) | square half-diag. $a = R$, $1\delta$ | 0.2934 | 24.5% | Exact opt. of Eq. (3): $0.1467\,k_0 R/(R_s/\eta_0)$ (Eq. 4 rounds to $0.15$) |

*(Note: for the spherical re-entrant cavity at $a_p/R = 0.24411$, $L = 0.3560\,\mu_0 R$, and resonance in vacuum ($\varepsilon_r = 1$) occurs at gap $g/R = 6.66\times 10^{-6}$ for $k_0 R = 0.01$ and $6.66\times 10^{-4}$ for $k_0 R = 0.1$; with $\varepsilon_r = 10$, $g/R = 6.66\times 10^{-5}$ and $6.66\times 10^{-3}$, directly confirming an explicit, 100%-shielded quasistatic LC resonator inside $B_R$!)*

### Table 4C: Numerical Convergence and Analytical Cross-Checks for Geometry Solvers

| Solver / Check | Parameter sequence & values | Reference / Error |
|---|---|---|
| Solid torus BEM ($a/b = 0.4$, skin) | $N = 16, 32, 64, 128, 256, 512$: `0.439614, 0.439754, 0.439930, 0.440067, 0.440147, 0.440189` | Thin-wire $u=0.01$: rel. diff $1.48\times 10^{-3}$ |
| Uniform torus polar GL ($a/b = 0.6$) | $(N_r,N_\theta) = (6,12), (8,16), (12,24), (16,32)$: `0.067965, 0.068138, 0.068257, 0.068297` | Thin-wire $u=0.05$: rel. diff $1.27\times 10^{-4}$ |
| Solenoid sheet ($l/D = 0.5$) | $N = 40, 80, 160, 320, 640$: `Q_thin = 0.23501520..23`, `Q_skin_Hz = 0.80726435..50`, `Q_skin_Htot = 0.655699..061` | Nagaoka $l/D=1.0$: `0.688423` vs. `0.688423` |
| Finite-$M$ toroidal foil ($R/\delta=50, u=0.90$) | $M = 1, 5, 20, 100, 500, 2000$: `Q_c = 11.17, 3.04, 4.04, 60.92, 140.33, 148.09` | Continuum limit: `148.78` (0.46% gap at $M=2000$; $M=1$ fills $[0.5a,a]$ vs. hollow $14.38$) |

---

## 6. Minimum Bounding Volume Scaling and Physical Benchmarks (Copper, 300 K)

Table 5 summarizes the exact scaling laws for minimum bounding ball volume $V_{\min}$ required to achieve $Q \ge Q_{\min}$ at frequency $\omega_0$ (all non-magnetic, $\mu = \mu_0$):

| Regime | $Q_{\max}(R)$ | $V_{\min}(Q_{\min}, \omega_0, \sigma)$ | Scaling |
|---|---|---|---|
| **Volumetric / unrestricted** (Litz/laminated, $t \ll \delta^2/R$) | $\frac{2}{\pi^2}(R/\delta)^2 = \frac{1}{\pi^2}\mu_0\sigma\omega_0 R^2$ | $\frac{\sqrt{2}\pi^4}{3}\delta^3 Q_{\min}^{3/2} = \frac{4\pi^4}{3}\!\left(\frac{Q_{\min}}{\mu_0\sigma\omega_0}\right)^{3/2}$ | $\omega_0^{-3/2}\,\sigma^{-3/2}\,Q_{\min}^{3/2}$ |
| **Shielded volumetric** (multilayer toroid, $B_\perp = 0$) | $\frac{2}{x_{1,1}^2}(R/\delta)^2$ | $\frac{\sqrt{2}\pi x_{1,1}^3}{3}\delta^3 Q_{\min}^{3/2} \approx 134.36\,\delta^3 Q_{\min}^{3/2}$ | $\omega_0^{-3/2}\,\sigma^{-3/2}\,Q_{\min}^{3/2}$ |
| **Single-layer skin, 2-sided** (thick shell) | $\frac{6}{5}(R/\delta)$ | $\frac{125\pi}{162}\delta^3 Q_{\min}^3 \approx 2.424\,\delta^3 Q_{\min}^3$ | $\omega_0^{-3/2}\,\sigma^{-3/2}\,Q_{\min}^3$ |
| **Single-layer skin, 1-sided** ($R_s|\mathbf{K}|^2$) | $\frac{2}{3}(R/\delta)$ | $\frac{9\pi}{2}\delta^3 Q_{\min}^3 \approx 14.137\,\delta^3 Q_{\min}^3$ | $\omega_0^{-3/2}\,\sigma^{-3/2}\,Q_{\min}^3$ |
| **Shielded re-entrant cavity** | $0.3690\,(R/\delta)$ | $83.35\,\delta^3 Q_{\min}^3$ | $\omega_0^{-3/2}\,\sigma^{-3/2}\,Q_{\min}^3$ |
| **Fixed min. thickness $d_{\min} \ll \delta$** ($R d_{\min} \gtrsim \delta^2$) | $\sim 1.7\,R/d_{\min}$ | $\sim 0.85\,d_{\min}^3 Q_{\min}^3$ | $\omega_0^0\,\sigma^0\,d_{\min}^3\,Q_{\min}^3$ |
| **Drude kinetic** ($Q_{\min} \le \omega_0\tau$, no diel. loss) | $\omega_0\tau(1 + R^2/(\pi^2\lambda_L^2))$ | $0$ (plasmonic limit) | — |
| **Dielectric-limited** ($\eta_e Q_{\min}\tan\delta \ge 1$) | $\le 1/(\eta_e\tan\delta)$ | $\infty$ (impossible) | — |

### Concrete Copper Benchmarks ($\sigma = 5.80 \times 10^7$ S/m, $\tau = 2.46\times 10^{-14}$ s, $\ell_{\text{mfp}} \approx 39$ nm)

| $f_0$ | $R$ (mm) | $\delta$ ($\mu$m) | $R/\delta$ | $k_0 R$ | $\delta^2/R$ (nm) | $Q_{\max}^{\text{vol}}$ | $Q_{\text{2s}}$ | $Q_{\text{reent}}$ | $Q_{\text{rad}}^{(T1)}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 MHz | 10 | 66.1 | 151.3 | 0.0002 | 436.7 | $4.64\times 10^3$ | 181.6 | 55.8 | $5.36\times 10^{11}$ |
| 10 MHz | 10 | 20.9 | 478.5 | 0.0021 | 43.7 | $4.64\times 10^4$ | 574.2 | 176.6 | $5.36\times 10^8$ |
| 100 MHz | 1 | 6.61 | 151.3 | 0.0021 | 43.7 | $4.64\times 10^3$ | 181.6 | 55.8 | $5.36\times 10^8$ |
| 100 MHz | 10 | 6.61 | 1513.2 | 0.0210 | 4.4* | $4.64\times 10^5$ | 1815.8 | 558.4 | $5.36\times 10^5$ |
| 1 GHz | 1 | 2.09 | 478.5 | 0.0210 | 4.4* | $4.64\times 10^4$ | 574.2 | 176.6 | $5.36\times 10^5$ |

(*Values $\delta^2/R < 39$ nm fall below the room-temperature electron mean free path in Cu, so classical bulk-$\sigma$ Litz/laminated realization is obstructed by surface scattering.)

Minimum ball volume $V_{\min}$ (mm$^3$) for Copper at $Q_{\min} = 100$:
- $f_0 = 1$ MHz ($\delta = 66.1\,\mu$m): $V_{\min}^{\text{vol}} = 13.25$ mm$^3$ ($R = 1.468$ mm) vs. $V_{\min}^{\text{2s}} = 699.6$ mm$^3$ ($R = 5.507$ mm) — a $52.8\times$ gap!
- $f_0 = 10$ MHz ($\delta = 20.9\,\mu$m): $V_{\min}^{\text{vol}} = 0.419$ mm$^3$ ($R = 0.464$ mm) vs. $V_{\min}^{\text{2s}} = 22.12$ mm$^3$ ($R = 1.742$ mm).
- $f_0 = 100$ MHz ($\delta = 6.61\,\mu$m): $V_{\min}^{\text{vol}} = 1.325\times 10^{-2}$ mm$^3$ ($R = 0.147$ mm) vs. $V_{\min}^{\text{2s}} = 0.700$ mm$^3$ ($R = 0.551$ mm).
- $f_0 = 1$ GHz ($\delta = 2.09\,\mu$m): $V_{\min}^{\text{vol}} = 4.191\times 10^{-4}$ mm$^3$ ($R = 0.046$ mm) vs. $V_{\min}^{\text{2s}} = 2.212\times 10^{-2}$ mm$^3$ ($R = 0.174$ mm).

*(At $Q_{\min} = 1000$, the volumetric-vs-2-sided gap widens by $10^{3/2}$ to $1669\times$!)*

---

## 7. Open Remaining Directions

1. **Rigorous skin-effect upper bound for bounded-feature-size / solid simply connected 3D geometries** at $R \gg \delta$: here we proved Theorem 1 for unrestricted $\sigma(\mathbf{r}) \in [0, \sigma_{\max}]$, exact bounds for spherical shells ($2/3$, $6/5$, $1.284$ in units of $R/\delta$), and exact numerical benchmarks across real geometries, plus the $M$-layer foil scaling $Q_c \sim c\,R/d_{\min}$. A general shape-independent upper bound on $\sup_{\Omega_c \subseteq B_R,\,\mathrm{curv}\ge\kappa_0} \int_{\mathbb{R}^3\setminus\Omega_c}|\mathbf{H}|^2 dV / \int_{\partial\Omega_c}|\mathbf{H}_t|^2 dS$ (ruling out crumpled/folded solid conductors beyond $O(R/\delta)$ without imposing a fixed topology) remains open.
2. **Full-Maxwell (non-Darwin) global bounds at intermediate $k_0 R \sim 0.05$–$1$**, combining radiation, dielectric displacement, and Ohmic dissipation via 3D volumetric convex SDP (extending Ref. [2] from 2D planar sheets to 3D balls).
3. **Breakdown-voltage and Fuchs–Sondheimer surface-scattering constraints**: incorporating finite dielectric breakdown $E_{\max}$ (limiting minimum gap $g_{\min}$ and thus $W_e$ inside $B_R$) and nonlocal conductivity $\sigma(t)$ for $t \lesssim \ell_{\text{mfp}}$.

---

## 8. Citations (All Opened and Read Directly)

1. O. D. Miller and F. Monticone, *"Fundamental limits in photonics and electromagnetics: a tutorial,"* arXiv:2605.24738v2 (submitted 23 May 2026; revised 7 Nov 2026), Sections 5.5 and 5.6 (OQ 13). URL: `https://arxiv.org/html/2605.24738v2`
2. M. I. Abdelrahman, M. Ciabattoni, and F. Monticone, *"Maximum Q-factor of planar inductors,"* arXiv:2604.20497v1 (submitted 22 Apr 2026), Section II Eqs. (1)–(4), (6), Table I, Section III Eq. (9), Appendices A–C. URL: `https://arxiv.org/html/2604.20497v1`
3. A. Rikhter and M. M. Fogler, *"Inductor coil of the highest possible Q,"* arXiv:2001.10044v2 (submitted 27 Nov 2019; revised 21 Sep 2020), Introduction Eq. (1)–(4), High Frequencies Eq. (29)–(34). URL: `https://arxiv.org/pdf/2001.10044`
4. M. Gustafsson, M. Čapek, and K. Schab, *"Trade-off Between Antenna Efficiency and Q-Factor,"* IEEE Trans. Antennas Propag. **67**(4), 2482–2493 (2019); arXiv:1802.01476v2 (revised 7 Aug 2018), Eqs. (34)–(35), (44)–(45), Fig. 6. URL: `https://arxiv.org/pdf/1802.01476`
5. V. Losenický, L. Jelínek, M. Čapek, and M. Gustafsson, *"Dissipation Factors of Spherical Current Modes on Multiple Spherical Layers,"* IEEE Trans. Antennas Propag. (2018); arXiv:1711.00849v4 (revised 23 May 2018). URL: `https://arxiv.org/pdf/1711.00849`

*(Classical results verified analytically/numerically rather than quoted from paywalled books: the slowest eddy-current decay mode $j_1(\pi r/R)\sin\theta$ with $\tau_1 = \mu_0\sigma R^2/\pi^2$ of a uniform conducting sphere [cf. L. D. Landau & E. M. Lifshitz, Electrodynamics of Continuous Media, Vol. 8, §59], Nagaoka's factor $K_N(l/D = 1) = 0.688423$, Wheeler/Medhurst solenoid optimum $l/D \approx 0.45$–$0.60$, Dowell 1D slab dissipation factors $F_1, F_2$, and Thal's empty-interior TE$_{10}$ radiation factor $3(k_0 R)^{-3}$.)*

---

## 9. Files and Reproduction Commands

All artifacts reside in `submission/PC-003616/`:
- `compute_bounds_and_modes.py` $\to$ `bounds_data.json` (spectral bounds, convergence tables, S-lemma verification, radiation $Q$, exact Chebyshev single shell, multi-layer Dowell crossover, fixed-$d_{\min}$ sweep)
- `compare_geometries.py` $\to$ `geometries_data.json` (BEM solid torus, uniform torus, rectangular multilayer & Brooks coils, single-layer solenoid, single- & multi-layer toroidal coils, re-entrant cavities, Cu benchmarks & $V_{\min}$)
- `verify_proof_algebra.py` $\to$ `algebra_checks.json` (11 exact SymPy / 50-digit `mpmath` proof checks)
- `make_figures.py` $\to$ `fig1_q_bounds_and_crossover.png`, `fig2_vmin_and_slemma.png`

Reproduce everything single-threaded:
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
PY=<path>
$PY submission/PC-003616/compute_bounds_and_modes.py
$PY submission/PC-003616/compare_geometries.py
$PY submission/PC-003616/verify_proof_algebra.py
$PY submission/PC-003616/make_figures.py
```

Figures:
![Q bounds and multi-layer Dowell crossover](file://fig1_q_bounds_and_crossover.png)
![Minimum volume scaling and S-lemma verification](file://fig2_vmin_and_slemma.png)
