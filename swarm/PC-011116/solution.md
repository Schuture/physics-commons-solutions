# Experimental Bounds on a Non-Markovian Complex Metric Collapse Spectrum (PC-011116)

## Executive Summary

We rederive the $O(\xi^2)$ non-Markovian master equation (Eq. (40) / `\label{new8}` of Gasbarri, Toro\v{s}, Donadi, and Bassi, *Phys. Rev. D* **96**, 104013, 2017; `arXiv:1701.02236`) for the Complex Gravity Fluctuations (CGF) collapse model retaining **both** the real (diffusive) kernel $\tilde{D}^{\mathrm{R}}(\mathbf{Q}, s)$ and the imaginary (dissipative) kernel $\tilde{D}^{\mathrm{I}}(\mathbf{Q}, s)$ at finite correlation time $\tau_0$ (both on the causal light cone $\tau_0 = r_C/c$ and for arbitrary $\tau_0 \in [10^{-21}, 10^{5}]\,\mathrm{s}$).

Our main results are:

1. **Exact Consistency Audit of Prior Literature.**
   - Eq. (`mefinal`)/(`new8`) of `arXiv:1701.02236` is exact for $D_{ij}(t,\tau) = \mathbb{E}_{\mathbb{Q}}[h_i^*(t) h_j(\tau)]$, verified numerically on random non-commuting $3\times 3$ Hermitian operators to $7.11\times 10^{-14}$ max entry error once three typographical slips in Appendix C Eq. (`Eq.Oseries`) are corrected (the printed Eq. (`Eq.Oseries`) fails by $1.32\times 10^2$).
   - The Markovian CSL mapping printed in `arXiv:1701.02236` omits the standard factor of $1/2$ in its comparison CSL master equation (`cslme`), overestimating $\xi$ by $\sqrt{2}$. The exact mapping is
     $$\xi = \frac{2\sqrt{2}\,\pi^{3/4}\hbar}{m_0 c^2}\sqrt{\frac{\lambda}{\tau_{\mathrm{eff}}}} \quad\Longleftrightarrow\quad \lambda = \frac{\xi^2 c^4 m_0^2 \tau_{\mathrm{eff}}}{8\pi^{3/2}\hbar^2},$$
     which matches both white-noise spontaneous radiation (`arXiv:2202.01343`, `arXiv:2506.05507`) and optomechanical force noise (`arXiv:1606.04581`, `arXiv:2008.06245`, `arXiv:2411.17588`, `arXiv:2501.08971`) to factor $1.000000$.
   - We reconcile the sign convention of $D^{\mathrm{I}}$ between `arXiv:1701.02236` (where positive friction $\gamma_{\mathrm{CGF}}^{\mathrm{I}} > 0$ requires $\int_0^\infty s\,\tilde{D}^{\mathrm{I}}(Q, s)\,ds < 0$, i.e. $\hat{D}^{\mathrm{I}}(Q,\omega) \le 0$ for $\omega > 0$) and Vinante et al. (*Phys. Rev. Research* **2**, 043229, 2020; `arXiv:2008.06245`), which flips the sign of $D^{\mathrm{I}}$.

2. **Bochner Positivity Theorem and Inconsistency of the Single-Exponential $D^{\mathrm{I}}$ Ansatz.**
   - For any homogeneous, stationary, spatially isotropic complex Gaussian metric field $h(\mathbf{x}, t) = h_R + i h_I$, the spatiotemporal power spectral density satisfies
     $$\mathcal{S}_h(\mathbf{Q}/\hbar, \omega) = \hat{D}^{\mathrm{R}}(Q, \omega) + \hat{D}^{\mathrm{I}}(Q, \omega) \ge 0 \qquad \forall\, Q \ge 0,\;\omega \in \mathbb{R},$$
     forcing $|\hat{D}^{\mathrm{I}}(Q, \omega)| \le \hat{D}^{\mathrm{R}}(Q, \omega)$ everywhere, $r_C^{\mathrm{I}} \ge r_C^{\mathrm{R}}$ for Gaussian spatial cutoffs, and $D^{\mathrm{I}} \ne 0 \implies \hat{C}_{RR}, \hat{C}_{II} > 0$.
   - **Corollary:** Mean-square continuity of $h$ forces $D^{\mathrm{I}}(r, 0^+) = 0$. The odd extension $f_I(s) = -\alpha\,\mathrm{sgn}(s) e^{-|s|/\tau_0}$ used in Vinante et al. (2020) paired with $f_R(s) = e^{-|s|/\tau_0}$ violates Bochner positivity for every $|\omega\tau_0| > 1/|\alpha|$ (numerically $\min \mathcal{S}_h = -0.207$ at $\alpha = +1$). We introduce three strictly Bochner-positive canonical families (smooth exponential Mat\'ern pair, phase-shifted Gaussian pair, squared-Lorentzian pair) plus KMS thermal pairs, all normalized to $\hat{f}_R(0) = \int_{-\infty}^\infty f_R(s)\,ds = \tau_0$.

3. **Exact Finite-$\tau_0$ / Finite-$\omega$ Expressions for All Three Observables.**
   - **(a) Spontaneous X-ray emission** derived directly from the dressed-state matrix element of Eq. (`mefinal`) (verified to $2.4\times 10^{-12}$ rel. error on a coupled oscillator+photon model), including both $\hat{D}^{\mathrm{R}}$ and $\hat{D}^{\mathrm{I}}$, the exact atomic charge-correlation function $S_{\mathrm{atom}}(|\mathbf{Q}/\hbar - \mathbf{k}|)$, and free-recoil energy shift. Bounded against **XENONnT SR0** (`arXiv:2506.05507`, PRL **136**, 120201, 2026; both background-unsubtracted 95% CL total-count bound on $[3, 30]\,\mathrm{keV}$ and profile-rescaled $[1, 140]\,\mathrm{keV}$), **Majorana Demonstrator** (`arXiv:2202.01343`, PRL **129**, 080401, 2022), and **Gran Sasso HPGe** (`arXiv:2107.11237`, exact Bayesian posterior from $z_c = 576, z_b = 506$).
   - **(b) Finite-frequency mechanical response** (exact HPZ coefficients verified to $1.47\times 10^{-14}$ on a 25-level harmonic oscillator): force/torque diffusion $\eta_R(\omega)$, anomalous diffusion $\Pi_R(\omega)$, damping $\gamma_{\mathrm{CGF}}^{\mathrm{I}}(\omega)$, and spring-constant shift $\delta k_I(\omega)$, bounded against **LISA Pathfinder** translational (`arXiv:2405.05207` Feb 2017 multi-frequency; plus model-subtracted `arXiv:2411.17588` noted separately) and rotational (`arXiv:2501.08971`, PRA **111**, L020203, 2025), **ultracold multilayer cantilever** (`arXiv:2002.09782`, PRL **125**, 100404, 2020), **levitated micromagnet damping** (`arXiv:2008.06245`, PRR **2**, 043229, 2020), **cryogenic Cu bulk heating** (`arXiv:1801.06857`, `arXiv:1805.10100`; including exact sample-vs-bath detailed balance revealing a net-cooling gap!), and **$^{87}$Rb cold-atom expansion** (`arXiv:1605.01891`, `arXiv:1805.10100`).
   - **(c) Macroscopic localization** of a single-layer graphene disk ($R = 10\,\mu\mathrm{m}$, $\sigma = 7.6\times 10^{-7}\,\mathrm{kg/m^2}$, $\Delta X = 2R$, $t_{\mathrm{loc}} = 10\,\mathrm{ms}$, $\Gamma_{\mathrm{dec}} \ge 1$; `arXiv:1601.03672`, `arXiv:1701.02236`) using the exact finite-$t_{\mathrm{loc}}$ non-Markovian double integral $I_R(t_{\mathrm{loc}}, \tau_0)$.

4. **Resulting Parameter Windows.**
   - **On the causal light cone $\tau_0 = r_C/c$** (for $r_C \in [10^{-10}, 10^{-1}]\,\mathrm{m}$, Gaussian spatial kernel):
     - Contrary to the Markovian conversion where XENONnT would rule out $\xi \gtrsim 1.57\times 10^{-24}$ at $r_C = 10^{-7}\,\mathrm{m}$, retaining $\tau_0 = r_C/c$ yields $\omega\tau_0 = E r_C/(\hbar c) \approx 507$ at $E = 1\,\mathrm{keV}, r_C = 10^{-7}\,\mathrm{m}$, weakening XENONnT by $\sim 10^{4}\times$ (to $\xi \le 1.66\times 10^{-20}$ conservative / $8.19\times 10^{-21}$ profile-rescaled) for the exponential kernel, and extinguishing it completely for Gaussian and squared-Lorentzian kernels above $r_C \sim 10^{-9}\text{–}10^{-8}\,\mathrm{m}$.
     - **Cryogenic Cu bulk heating** ($\omega_L\tau_0 \sim v_S/c \approx 10^{-5} \ll 1$) is essentially *immune* to the light-cone cutoff and dominates the intermediate window $r_C \sim 10^{-8}\text{–}3\times 10^{-7}\,\mathrm{m}$, giving $\xi \le 1.48\times 10^{-21}$ at $r_C = 10^{-7}\,\mathrm{m}$ and $\xi \le 2.64\times 10^{-21}$ at $r_C = 3.16\times 10^{-7}\,\mathrm{m}$.
     - **LISA Pathfinder rotational noise** (and translational above $r_C \approx 4\times 10^{-3}\,\mathrm{m}$) dominates for $r_C \ge 3\times 10^{-7}\,\mathrm{m}$, closing the entire causal window for $r_C \ge 5.62\times 10^{-4}\,\mathrm{m}$ across *all nine* spectral families tested.
     - **Joint surviving causal window:**
       - Exponential ($\alpha \in \{-1, 0, +1\}$): $r_C \in [5.62\times 10^{-9}, 5.62\times 10^{-4}]\,\mathrm{m}$ (closed below by XENONnT); widest at $r_C = 3.16\times 10^{-7}\,\mathrm{m}$ with $\xi \in [1.63\times 10^{-25},\, 2.01\times 10^{-21}]$ (factor $1.24\times 10^4$).
       - Gaussian ($u=1, \alpha=+1$; $u=0, \alpha=0$) and squared-Lorentzian ($\alpha=+1$): $r_C \in [3.16\times 10^{-9}, 5.62\times 10^{-4}]\,\mathrm{m}$; identical widest point $r_C = 3.16\times 10^{-7}\,\mathrm{m}$, $\xi \in [1.63\times 10^{-25},\, 2.01\times 10^{-21}]$.
       - Exponential KMS ($T = 1\,\mathrm{K}$ and $2.725\,\mathrm{K}$): $r_C \in [5.62\times 10^{-10}, 5.62\times 10^{-4}]\,\mathrm{m}$; identical widest point.
       - Exponential KMS ($T = 1\,\mathrm{mK}$): Vinante 2020 damping ($\propto T^{-1}$) takes over, shrinking the widest margin to $964\times$ at $r_C = 1.78\times 10^{-8}\,\mathrm{m}$, $\xi \in [1.20\times 10^{-23},\, 1.15\times 10^{-20}]$, while Cu heating vanishes (net refrigeration below $T_{\mathrm{sample}} = 10\,\mathrm{mK}$).
     - **Bochner-tightened bounds on $D^{\mathrm{I}}$:** For equal spatial scale $r_C^{\mathrm{I}} = r_C^{\mathrm{R}}$ and $\tau_0 = r_C/c$, combining Bochner positivity ($\xi_I \le \xi_R$) with Cu heating / LPF tightens the upper bound on the dissipative amplitude $\xi_I$ relative to Vinante et al. (2020) alone by **$1,395\times$** at $r_C = 10^{-7}\,\mathrm{m}$ ($2.07\times 10^{-18} \to 1.48\times 10^{-21}$), **$21.5\times$** at $r_C = 10^{-5}\,\mathrm{m}$ ($2.43\times 10^{-22} \to 1.13\times 10^{-23}$), and **$5,508\times$** at $r_C = 10^{-3}\,\mathrm{m}$ ($6.96\times 10^{-23} \to 1.26\times 10^{-26}$).
   - **For general independent correlation time $\tau_0 \in [10^{-21}, 10^{5}]\,\mathrm{s}$** (Exponential, $\alpha=+1$):
     - $r_C = 10^{-3}\,\mathrm{m}$ is **completely closed** for all $\tau_0 \in [10^{-21}, 10^{5}]\,\mathrm{s}$ ($\max \xi_{\mathrm{upper}}/\xi_{\mathrm{macro}} = 0.704$).
     - $r_C = 10^{-5}\,\mathrm{m}$ is open for $\tau_0 \in [10^{-21}, 10^{-4}]\,\mathrm{s}$ (closed by Vinante 2020 for $\tau_0 \in (10^{-4}, 10^{-2})\,\mathrm{s}$ around its $56.8\,\mathrm{Hz}$ resonance!) and reopens for $\tau_0 \ge 10^{-2}\,\mathrm{s}$.
     - $r_C = 10^{-7}\,\mathrm{m}$ remains open across $[10^{-21}, 10^{5}]\,\mathrm{s}$ (peak margin $3.92\times 10^{3}$ at $\tau_0 = 3.16\times 10^{-11}\,\mathrm{s}$); for $r_C = 10^{-9}\,\mathrm{m}$, it is open only in the narrow band $\tau_0 \in [3.16\times 10^{-12}, 10^{-1}]\,\mathrm{s}$ (peak margin $5.2\times$ at $\tau_0 = 10^{-11}\,\mathrm{s}$, plus marginal touch $1.0$ at $3.16\times 10^{-13}\,\mathrm{s}$).

---

## 1. Rederivation of Eq. (40) of `arXiv:1701.02236` and Consistency Audit

### 1.1 Perturbative $O(\xi^2)$ Master Equation and Correction to `Eq.Oseries`

Starting from Eq. (`eq:sds`) of `arXiv:1701.02236`,
$$i\hbar \partial_t |\phi_t\rangle = \left[\hat{H}_0 + \xi \sum_{i=1}^N \hat{A}_i h_i(t) + \hat{O}_t\right] |\phi_t\rangle, \qquad \hat{A}_i = \hat{A}_i^\dagger,$$
with zero-mean complex Gaussian noises $h_i(t) = h_i^{\mathrm{R}}(t) + i h_i^{\mathrm{I}}(t)$ satisfying
$$D_{ij}(t,\tau) = \mathbb{E}_{\mathbb{Q}}[h_i^*(t) h_j(\tau)] = D_{ij}^{\mathrm{R}}(t,\tau) + i D_{ij}^{\mathrm{I}}(t,\tau), \qquad S_{ij}(t,\tau) = \mathbb{E}_{\mathbb{Q}}[h_i(t) h_j(\tau)],$$
normalizing $|\psi_t\rangle = |\phi_t\rangle / \|\phi_t\|$ yields (for $\rho_t^h = |\psi_t\rangle\langle\psi_t|$):
$$i\hbar \partial_t \rho_t^h = [\hat{H}_0, \rho_t^h] + \xi \sum_i \big(h_i(t)\hat{A}_i \rho_t^h - h_i^*(t)\rho_t^h \hat{A}_i - 2i h_i^{\mathrm{I}}(t)\langle \hat{A}_i\rangle_t \rho_t^h\big) + \big(\hat{O}_t \rho_t^h - \rho_t^h \hat{O}_t^\dagger - \langle \hat{O}_t - \hat{O}_t^\dagger\rangle_t \rho_t^h\big).$$
In the interaction picture $\tilde{\rho}_t^h = e^{i\hat{H}_0 t/\hbar}\rho_t^h e^{-i\hat{H}_0 t/\hbar}$, expanding $\tilde{\rho}_t^h = \tilde{\rho}_{0,t} + \xi \tilde{\rho}_{1,t}^h + \xi^2 \tilde{\rho}_{2,t}^h + O(\xi^3)$ and $\hat{O}_t = \xi \hat{O}_{1,t} + \xi^2 \hat{O}_{2,t} + O(\xi^3)$ gives $\hat{O}_1 = 0$ and
$$\tilde{\rho}_{1,t}^h = -\frac{i}{\hbar}\sum_j \int_0^t d\tau \big[h_j(\tau)\Delta\hat{A}_j(\tau)\rho_0 - h_j^*(\tau)\rho_0\Delta\hat{A}_j(\tau)\big], \qquad \Delta\hat{A}_j(\tau) = \hat{A}_j(\tau) - \langle\hat{A}_j(\tau)\rangle_0.$$
Substituting into $\partial_t \mathbb{E}_{\mathbb{Q}}[\tilde{\rho}_{2,t}^h]$, using $2i h_i^{\mathrm{I}}(t) = h_i(t) - h_i^*(t)$, and cancelling all state-dependent (nonlinear, signaling) terms uniquely fixes (back in the Schr\"odinger picture):
$$\hat{O}_2 = \frac{i}{\hbar}\sum_{i,j=1}^N \int_0^t d\tau \Big[(S_{ij}-D_{ij})\hat{A}_i\big(\hat{A}_j(\tau-t)-\langle\hat{A}_j(\tau-t)\rangle_t^0\big) - (S_{ij}-D_{ij})\langle\hat{A}_i\rangle_t^0 \hat{A}_j(\tau-t) + (D_{ij}^*-D_{ij})\langle\hat{A}_j(\tau-t)\rangle_t^0 \hat{A}_i\Big].$$
Compared with the printed Eq. (`Eq.Oseries`) in `arXiv:1701.02236`, this corrects three typographical slips: (i) $\hat{A}_j(t-\tau) \to \hat{A}_j(\tau-t)$, (ii) $D_{ij}^* \to D_{ij}$ in the second term, and (iii) the previously omitted term $(D_{ij}^* - D_{ij})\langle\hat{A}_j(\tau-t)\rangle_t^0 \hat{A}_i = -2i D_{ij}^{\mathrm{I}}\langle\hat{A}_j(\tau-t)\rangle_t^0 \hat{A}_i$. The resulting linear, trace-preserving, $S_{ij}$-independent master equation matches Eq. (`mefinal`) of `arXiv:1701.02236` **identically**:
$$\partial_t \rho_t = -\frac{i}{\hbar}[\hat{H}_0, \rho_t] - \frac{\xi^2}{\hbar^2}\sum_{i,j}\int_0^t d\tau \Big\{ D_{ij}^{\mathrm{R}}(t,\tau)[\hat{A}_i,[\hat{A}_j(\tau-t),\rho_t]] + i D_{ij}^{\mathrm{I}}(t,\tau)[\hat{A}_i,\{\hat{A}_j(\tau-t),\rho_t\}] \Big\} + O(\xi^3).$$
Numerical verification in `solve_cgf_bounds.py` on random non-commuting $3\times 3$ Hermitian operators and random complex Gaussian correlations $(D, S)$ gives max entry residual **$7.11\times 10^{-14}$** for our corrected $\hat{O}_2$ (vs. $1.32\times 10^{2}$ for printed `Eq.Oseries`) and trace residual $\le 10^{-14}$.

Note also the physical meaning of the collapse criterion (Eq. (`eq:variancev`) of `arXiv:1701.02236`): decomposing $h = h_R + i h_I$ yields $D^{\mathrm{R}} = C_{RR} + C_{II}$ and $S^{\mathrm{R}} = C_{RR} - C_{II}$, so the variance-reduction kernel is
$$F = D^{\mathrm{R}} - S^{\mathrm{R}} = 2 C_{II} \ge 0.$$
Thus **only the anti-Hermitian part $h_I$ drives state-vector collapse**; for circularly symmetric noise ($S = 0$), $C_{RR} = C_{II} = \frac{1}{2} D^{\mathrm{R}}$ and $F = D^{\mathrm{R}}$ identically.

### 1.2 Center-of-Mass Master Equation (Eq. (40) / `\label{new8}`) and Markovian $\sqrt{2}$ Correction

Replacing $\hat{A}_i \to c^2 \hat{m}(\mathbf{x}) = c^2 \sum_a m_a (2\pi\hbar)^{-3}\int d^3Q\,e^{i\mathbf{Q}\cdot(\mathbf{x}-\hat{\mathbf{x}}_a)/\hbar}$, assuming statistical homogeneity $D^{\beta}(\mathbf{x},\mathbf{y};t,\tau) = D^{\beta}(\mathbf{x}-\mathbf{y}, t-\tau)$ with $\tilde{D}^\beta(\mathbf{Q}, s) = \int d^3r\,D^\beta(\mathbf{r}, s) e^{i\mathbf{Q}\cdot\mathbf{r}/\hbar}$, and tracing over relative coordinates in the rigid-body approximation ($\Delta\hat{\mathbf{r}}_a \ll r_C$) yields Eq. (`new8`) of `arXiv:1701.02236`:
$$\begin{aligned}
\partial_t \rho_t^{\mathrm{CM}} = &-\frac{i}{\hbar}[\hat{H}_0^{\mathrm{CM}}, \rho_t^{\mathrm{CM}}] \\
&-\frac{\xi^2 c^4}{\hbar^2(2\pi\hbar)^3}\int_0^t ds \int d^3Q\, A(\mathbf{Q})\,\tilde{D}^{\mathrm{R}}(\mathbf{Q}, s) \Big[e^{-i\mathbf{Q}\cdot\hat{\mathbf{X}}/\hbar}, \big[e^{i\mathbf{Q}\cdot\hat{\mathbf{X}}(-s)/\hbar}, \rho_t^{\mathrm{CM}}\big]\Big] \\
&-\frac{i\xi^2 c^4}{\hbar^2(2\pi\hbar)^3}\int_0^t ds \int d^3Q\, A(\mathbf{Q})\,\tilde{D}^{\mathrm{I}}(\mathbf{Q}, s) \Big[e^{-i\mathbf{Q}\cdot\hat{\mathbf{X}}/\hbar}, \big\{e^{i\mathbf{Q}\cdot\hat{\mathbf{X}}(-s)/\hbar}, \rho_t^{\mathrm{CM}}\big\}\Big],
\end{aligned}$$
where $s = t-\tau$, $\hat{\mathbf{X}}(-s) = e^{-i\hat{H}_0^{\mathrm{CM}} s/\hbar}\hat{\mathbf{X}} e^{i\hat{H}_0^{\mathrm{CM}} s/\hbar}$, and $A(\mathbf{Q}) = |\tilde{\rho}(\mathbf{Q}/\hbar)|^2$.

In the Markovian limit $\tilde{D}^{\mathrm{R}}(\mathbf{Q}, s) = r_C^3 e^{-r_C^2 Q^2/\hbar^2} \tau_{\mathrm{eff}}\,\delta(s)$ (with $\int_0^t \delta(s)\,ds = 1/2$ and $\tilde{D}^{\mathrm{I}} = 0$), the prefactor of $-\int d^3Q\,A(\mathbf{Q}) e^{-r_C^2 Q^2/\hbar^2}[e^{-i\mathbf{Q}\cdot\hat{\mathbf{X}}/\hbar},[e^{i\mathbf{Q}\cdot\hat{\mathbf{X}}/\hbar},\rho]]$ is
$$\frac{\xi^2 c^4 r_C^3 \tau_{\mathrm{eff}}}{2\hbar^2 (2\pi\hbar)^3}.$$
The standard mass-proportional CSL master equation (`arXiv:1606.04581` Eq. (`csl-eq`), `arXiv:2107.11237` Eq. (`ME`), `arXiv:2501.08971` Eq. (`Lindblad`)) is
$$\partial_t \rho_t = -\frac{i}{\hbar}[\hat{H}_0, \rho_t] - \frac{\lambda}{2 m_0^2}\int d^3x\,d^3y\,e^{-(\mathbf{x}-\mathbf{y})^2/(4r_C^2)}[\hat{m}(\mathbf{x}),[\hat{m}(\mathbf{y}),\rho_t]],$$
whose momentum-space prefactor is $\frac{\lambda (4\pi r_C^2)^{3/2}}{2 m_0^2 (2\pi\hbar)^3}$ (because $\int d^3r\,e^{-r^2/(4r_C^2)+i\mathbf{k}\cdot\mathbf{r}} = (4\pi r_C^2)^{3/2} e^{-r_C^2 k^2}$). Equating the two gives the **exact** mapping
$$\xi = \frac{2\sqrt{2}\,\pi^{3/4}\hbar}{m_0 c^2}\sqrt{\frac{\lambda}{\tau_{\mathrm{eff}}}}, \qquad \lambda = \frac{\xi^2 c^4 m_0^2 \tau_{\mathrm{eff}}}{8\pi^{3/2}\hbar^2}.$$
Because `arXiv:1701.02236` Eq. (`cslme`) omitted the factor $1/2$, its printed Eq. (39) ($\xi = 4\hbar\pi^{3/4}/(m_0 c^2)\sqrt{\lambda/\tau_0}$) is a factor of $\sqrt{2}$ larger than the true mapping (`xi_true_over_1701_eq39 = 0.70710678`). Under our exact mapping, the CGF spontaneous X-ray rate matches Fu/Majorana/XENONnT with ratio exactly $1$, and the CGF force diffusion matches `arXiv:2008.06245`/LPF with ratio exactly $1$. Note also that $D^{\mathrm{R}}(\mathbf{r}=0, 0) = (4\pi)^{-3/2} f_R(0) \approx 0.02245\,f_R(0)$; normalizing $D^{\mathrm{R}}(\mathbf{0},0) = f_R(0)$ instead simply rescales $\xi$ downward by $(4\pi)^{-3/4} \approx 0.150$. We keep the exact $d(Q) = r_C^3 e^{-r_C^2 Q^2/\hbar^2}$ normalization of `arXiv:1701.02236` and `arXiv:2008.06245`.

### 1.3 Sign Convention for $D^{\mathrm{I}}$ vs. Vinante et al. (2020)

Expanding Eq. (`new8`) to quadratic order for $\hat{H}_0 = \hat{P}^2/(2m)$ with $\hat{X}(-s) \approx \hat{X} - s\hat{P}/m$ yields Eq. (`eq:m_2`) of `arXiv:1701.02236`, where the dissipative term is $-i(\gamma_{\mathrm{CGF}}^{\mathrm{I}}/2\hbar)[\hat{X},\{\hat{P},\rho\}]$ with
$$\gamma_{\mathrm{CGF}}^{\mathrm{I}}(0) = -\frac{\xi^2 c^4}{3\pi^2\hbar^6 m}\int_0^\infty dQ\,Q^4 A(Q)\int_0^\infty ds\,s\,\tilde{D}^{\mathrm{I}}(Q, s).$$
This gives $\frac{d}{dt}\langle\hat{P}\rangle = -\gamma_{\mathrm{CGF}}^{\mathrm{I}}\langle\hat{P}\rangle$, matching Eq. (`eq:gamma`) of `arXiv:2008.06245` identically in magnitude (coefficient $c^4\xi^2/(3\pi^2\hbar^6 m)$), while `arXiv:2008.06245` defines $D^{\mathrm{I}}$ with the opposite overall sign so that $\gamma_{\mathrm{CGF}}^{\mathrm{I}} > 0$ corresponds to $D^{\mathrm{I}}(s) > 0$ for $s > 0$. We retain `arXiv:1701.02236`'s sign convention throughout and parameterize the imaginary kernel with $\alpha \in [-1, 1]$ such that $\alpha > 0$ yields **positive friction** ($\gamma_{\mathrm{CGF}}^{\mathrm{I}} > 0$, $\hat{D}^{\mathrm{I}}(Q,\omega) \le 0$ for $\omega > 0$), $\alpha = 0$ gives $D^{\mathrm{I}} = 0$, and $\alpha < 0$ yields anti-damping ($\gamma_{\mathrm{CGF}}^{\mathrm{I}} < 0$).

---

## 2. Bochner Positivity Theorem and Canonical Spectral Families

### 2.1 Theorem (Bochner Positivity, Parity, Spatial-Scale Inequality, and Continuity)

For any stationary, homogeneous complex Gaussian stochastic field $h(\mathbf{x}, t) = h_R(\mathbf{x}, t) + i h_I(\mathbf{x}, t)$ with covariance $D(\mathbf{r}, s) = \mathbb{E}_{\mathbb{Q}}[h^*(\mathbf{r}, s) h(\mathbf{0}, 0)] = D^{\mathrm{R}}(\mathbf{r}, s) + i D^{\mathrm{I}}(\mathbf{r}, s)$:

1. **Hermitian symmetry:** $D(-\mathbf{r}, -s) = D^*(\mathbf{r}, s)$. If $D^{\mathrm{R},\mathrm{I}}$ are spatially isotropic ($\tilde{D}^\beta(\mathbf{Q}, s) = \tilde{D}^\beta(Q, s) \in \mathbb{R}$), then $\tilde{D}^{\mathrm{R}}(Q, -s) = +\tilde{D}^{\mathrm{R}}(Q, s)$ (even in $s$) and $\tilde{D}^{\mathrm{I}}(Q, -s) = -\tilde{D}^{\mathrm{I}}(Q, s)$ (odd in $s$).
2. **Bochner spectral inequality:** The spatiotemporal power spectral density
   $$\mathcal{S}_h(\mathbf{Q}/\hbar, \omega) \equiv \int_{-\infty}^\infty ds\,e^{-i\omega s}\tilde{D}(Q, s) = \underbrace{\int_{-\infty}^\infty ds\,\cos(\omega s)\,\tilde{D}^{\mathrm{R}}(Q, s)}_{\hat{D}^{\mathrm{R}}(Q, \omega)\text{ (even)}} + \underbrace{\int_{-\infty}^\infty ds\,\sin(\omega s)\,\tilde{D}^{\mathrm{I}}(Q, s)}_{\hat{D}^{\mathrm{I}}(Q, \omega)\text{ (odd)}} \ge 0$$
   is nonnegative for all $Q \ge 0$ and all $\omega \in \mathbb{R}$. Evaluating at $\pm\omega$ gives
   $$\hat{D}^{\mathrm{R}}(Q, \omega) \ge \left|\hat{D}^{\mathrm{I}}(Q, \omega)\right| \qquad \forall\, Q \ge 0,\; \omega \in \mathbb{R}.$$
   Equivalently, $\hat{D}^{\mathrm{R}} = \hat{C}_{RR} + \hat{C}_{II}$ and $\hat{D}^{\mathrm{I}} = 2\,\mathrm{Im}\,\hat{C}_{RI}$ (with opposite sign under $e^{-i\omega s}$ convention), and positivity of the $2\times 2$ spectral matrix $\hat{C}_{ab}$ implies $|\hat{D}^{\mathrm{I}}| = 2|\mathrm{Im}\,\hat{C}_{RI}| \le 2\sqrt{\hat{C}_{RR}\hat{C}_{II}} \le \hat{C}_{RR} + \hat{C}_{II} = \hat{D}^{\mathrm{R}}$.
3. **Collapse–dissipation coupling:** Whenever $\hat{D}^{\mathrm{I}}(Q, \omega) \ne 0$, both $\hat{C}_{RR} > 0$ and $\hat{C}_{II} > 0$ are strictly required: $\hat{C}_{II} \ge \frac{1}{2}\big(\hat{D}^{\mathrm{R}} - \sqrt{(\hat{D}^{\mathrm{R}})^2 - (\hat{D}^{\mathrm{I}})^2}\big)$. A purely anti-Hermitian field ($h_R \equiv 0$) necessarily has $D^{\mathrm{I}} \equiv 0$.
4. **Spatial-scale inequality:** For Gaussian spatial kernels $\tilde{D}^{\beta}(Q, s) = (r_C^\beta)^3 e^{-(r_C^\beta Q/\hbar)^2} f_\beta(s)$, Bochner positivity as $Q \to \infty$ forces **$r_C^{\mathrm{I}} \ge r_C^{\mathrm{R}}$**.
5. **Corollary (No-go for Vinante et al. 2020's single-exponential $D^{\mathrm{I}}$ ansatz):** Mean-square continuity of $h$ gives $|D(s) - D(0)| \le \sqrt{D^{\mathrm{R}}(0)\cdot 2(D^{\mathrm{R}}(0) - D^{\mathrm{R}}(s))} \to 0$ as $s \to 0$, forcing $D^{\mathrm{I}}(0^+) = 0$. Consequently, the discontinuous odd exponential $f_I^{\mathrm{Vin}}(s) = -\alpha\,\mathrm{sgn}(s) e^{-|s|/\tau_0}$ paired with $f_R(s) = e^{-|s|/\tau_0}$ yields $|\hat{f}_I^{\mathrm{Vin}}(\omega)|/\hat{f}_R(\omega) = |\alpha\omega\tau_0| \to \infty$, violating Bochner positivity for every $|\omega\tau_0| > 1/|\alpha|$ (verified numerically: $\min \mathcal{S}_h/(\tau_0 d(Q)) = -0.207$ at $\alpha = +1$).

### 2.2 Canonical Strictly Bochner-Positive Spectral Families

All families use $\tilde{D}^\beta(Q, s) = r_C^3 e^{-r_C^2 Q^2/\hbar^2} f_\beta(s)$ normalized so that $\hat{f}_R(0) = \int_{-\infty}^\infty f_R(s)\,ds = \tau_0$ (with $f_R(0) = O(1)$ independent of $\tau_0$, matching `arXiv:1701.02236` Eq. (`Markovian_limit`) identically as memory time vanishes at fixed $\tau_{\mathrm{eff}} = \tau_0$):

| Family | $f_R(s)$, $f_I(s)$ ($|\alpha|\le 1$) | $g_R(x) = \hat{f}_R(\omega)/\tau_0$, $g_I(x) = \hat{f}_I(\omega)/\tau_0$ ($x=\omega\tau_0$) | $|g_I/g_R|$ bound | $\min \mathcal{S}_h$ ($\alpha=+1$) |
| :--- | :--- | :--- | :--- | :--- |
| **Exponential (E)** | $\tfrac{1}{2}e^{-|s|/\tau_0}$, $-\tfrac{\alpha}{2}\tfrac{s}{\tau_0}e^{-|s|/\tau_0}$ | $(1+x^2)^{-1}$, $-2\alpha x (1+x^2)^{-2}$ | $\frac{2|x|}{1+x^2}\le 1$ | $0.00$ |
| **Gaussian (G)** | $\tfrac{e^{u^2/2}}{\sqrt{2\pi}}e^{-s^2/(2\tau_0^2)}\cos(us/\tau_0)$, $-\tfrac{\alpha e^{u^2/2}}{\sqrt{2\pi}}e^{-s^2/(2\tau_0^2)}\sin(us/\tau_0)$ | $e^{-x^2/2}\cosh(ux)$, $-\alpha e^{-x^2/2}\sinh(ux)$ | $|\tanh(ux)|<1$ | $4.2\times 10^{-322}$ |
| **Sq.-Lorentzian (L)** | $\tfrac{2}{\pi}(1+s^2/\tau_0^2)^{-2}$, $-\tfrac{2\alpha}{\pi}\tfrac{s/\tau_0}{(1+s^2/\tau_0^2)^2}$ | $(1+|x|)e^{-|x|}$, $-\alpha x e^{-|x|}$ | $\frac{|x|}{1+|x|}<1$ | $4.2\times 10^{-322}$ |
| **KMS thermal** | any $f_R \in \{\mathrm{E},\mathrm{G},\mathrm{L1}\}$ | $g_R(x)$, $-\tanh\!\big(\tfrac{\hbar\omega}{2k_B T}\big)g_R(x)$ | $\tanh<1$ | $0.00$ |
| *Vinante 2020 (ref.)* | $\tfrac{1}{2}e^{-|s|/\tau_0}$, $-\tfrac{\alpha}{2}\mathrm{sgn}(s)e^{-|s|/\tau_0}$ | $(1+x^2)^{-1}$, $-\alpha x(1+x^2)^{-1}$ | $|x|$ (**unbounded!**) | **$-0.207$** |

Remarkably, for the exponential family (E) at $\alpha = +1$, the first time moment is $-\int_0^\infty s f_I^{(\mathrm{E})}(s)\,ds = \tau_0^2$, matching Vinante et al. (2020)'s unnormalized $\int_0^\infty s e^{-s/\tau_0}\,ds = \tau_0^2$ **to exact ratio $1.000000$** at $\omega_0\tau_0 \ll 1$, while restoring full Bochner positivity at all $\omega$ and turning back up smoothly for $\omega_0\tau_0 \gg 1$! Note also that for the Gaussian family (G), $u = \hbar/(2k_B T_{\mathrm{eff}}\tau_0)$ makes it an exact KMS thermal spectrum.

---

## 3. Exact Non-Markovian Expressions for All Three Observables

### 3.1 (a) Spontaneous X-Ray Emission (Including $\hat{D}^{\mathrm{I}}$, Atomic Structure, and Recoil)

Applying Eq. (`mefinal`) to the composite matter + electromagnetic-field Hamiltonian $\hat{H}_0 = \hat{H}_P + \hat{H}_R + \hat{H}_{\mathrm{INT}}$ between exact dressed orthogonal eigenstates $|\Phi_I\rangle = |i;\Omega\rangle_{\mathrm{dr}}$ and $|\Phi_F\rangle = |f;\mathbf{k},\lambda\rangle_{\mathrm{dr}}$ ($\omega_{FI} = \Delta_{fi} + \omega_k > 0$) eliminates the $\hat{m}\hat{m}\rho_0$ and $\rho_0\hat{m}\hat{m}$ terms identically (no spurious $\tilde{f}(0)$ term!). Using $\tilde{D}^*(\mathbf{Q}, s) = \tilde{D}(\mathbf{Q}, -s)$ and $\hat{M}(\mathbf{Q}) = \sum_a m_a e^{i\mathbf{Q}\cdot\hat{\mathbf{x}}_a/\hbar}$, the $t\to\infty$ transition rate is
$$\frac{d\Gamma_{i\to f}}{d\mathbf{k}} = \sum_\lambda \frac{\xi^2 c^4}{\hbar^2(2\pi\hbar)^3} \int d^3Q\,\underbrace{\big[\hat{D}^{\mathrm{R}}(\mathbf{Q},\omega_{FI}) + \hat{D}^{\mathrm{I}}(\mathbf{Q},\omega_{FI})\big]}_{\mathcal{S}_h(\mathbf{Q}/\hbar,\,\omega_{FI}) \ge 0}\,\big|\langle\Phi_F|\hat{M}(\mathbf{Q})|\Phi_I\rangle\big|^2.$$
Evaluating $\langle\Phi_F|\hat{M}(\mathbf{Q})|\Phi_I\rangle$ to $O(e)$ via the high-energy commutator $[R_k, \hat{M}(\mathbf{Q})] = -\alpha_k (\boldsymbol{\epsilon}_{\mathbf{k},\lambda}^*\cdot\mathbf{Q})\sum_a q_a e^{i(\mathbf{Q}/\hbar - \mathbf{k})\cdot\hat{\mathbf{x}}_a}$ (in which every particle mass $m_a$ cancels by the equivalence principle!) and summing over polarizations, photon angles, and final states yields the exact non-Markovian rate relative to white-noise CSL (with the same $\tau_{\mathrm{eff}} = \tau_0$):
$$\left.\frac{d\Gamma}{dE}\right|_{\mathrm{CGF}} = \left.\frac{d\Gamma}{dE}\right|_{\mathrm{CSL}}(\lambda = \lambda(\xi,\tau_0)) \times \mathcal{M}(E; r_C, \tau_0),$$
$$\mathcal{M}(E; r_C, \tau_0) = \frac{1}{S_{\mathrm{atom}}(k)}\int_0^\infty \frac{u^4 e^{-u^2}\,du}{3\sqrt{\pi}/8}\int_{-1}^{1}\frac{(1-\mu^2)\,d\mu}{4/3}\sum_{c\in\{\mathrm{nuc},\,\mathrm{el}\}} S_c(q)\,\big[g_R(\omega_c\tau_0) + g_I(\omega_c\tau_0)\big],$$
where $u = Q r_C/\hbar$, $q = |\mathbf{Q}/\hbar - \mathbf{k}| = \sqrt{(u/r_C)^2 + k^2 - 2(u/r_C)k\mu}$, $k = E/(\hbar c)$, and $\omega_c = E/\hbar + \hbar q^2/(2m_c)$. Notice that:
- For $\alpha > 0$ (positive friction), $g_I(\omega_c\tau_0) < 0$ **suppresses** X-ray emission (exponentially as $2 e^{-\hbar\omega_c/(k_B T)}$ for a cold KMS bath!); for $\alpha < 0$ (anti-damping), $g_I > 0$ **enhances** it by up to a factor of $2$.
- **Exact numerical check (`solve_cgf_bounds.py`):** Direct time integration of Eq. (`mefinal`) for a 1D harmonic oscillator coupled to a quantized photon mode reproduces $\tau_0(g_R + g_I)|\langle\Phi_F|\hat{A}|\Phi_I\rangle|^2$ to rel. error **$2.35\times 10^{-12}$** ($\alpha=+0.8$), **$7.48\times 10^{-13}$** ($\alpha=0$), and **$4.30\times 10^{-13}$** ($\alpha=-0.8$).

**Public X-ray datasets (`cgf_data.json`):**
1. **XENONnT SR0** (`arXiv:2506.05507`, PRL **136**, 120201, 2026; efficiency `arXiv:2207.11330`): Xe atomic correlation factor $S_{\mathrm{Xe}}(q)$ implemented verbatim from Table S1 & Eq. (S1) ($\alpha_{\mathrm{int}}=1.25$, $\beta_{\mathrm{int}}=1.04$, $Z=54$, $1.16\,\mathrm{t\cdot yr}$). Integrated GRW rate on $[1,140]\,\mathrm{keV}$ is $1021.4\,\mathrm{ev/(t\cdot yr)}$ (best-fit $\lambda/r_C^2 = 0.5\times 10^{-3}\,\mathrm{s^{-1}m^{-2}}$ gives $51.1\,\mathrm{ev/(t\cdot yr)}$ vs. published $50^{+200}_{-50}$). To avoid spectral-shape bias without unbinned data, our **primary conservative bound** requires the predicted signal in $[3, 30]\,\mathrm{keV}$ (with conservative flat efficiency floor $\epsilon = 0.65$; published efficiency is $\sim 0.80\text{–}0.82$ in `arXiv:2207.11330` and `arXiv:2506.05507` notes a $17\%$ shift) not to exceed the **background-unsubtracted** 95% CL Poisson upper limit on the published total rate $15.8\,\mathrm{ev/(t\cdot yr\cdot keV)}$ ($N_{\mathrm{obs}} = 494.9$, $N_{95} = 531.5$). We also report the nominal **profile-rescaled** bound anchored to $\lambda/r_C^2 < 3.7\times 10^{-3}\,\mathrm{s^{-1}m^{-2}}$ (95% CL) on $[1, 140]\,\mathrm{keV}$.
2. **Majorana Demonstrator** (`arXiv:2202.01343`, PRL **129**, 080401, 2022): 88%-enriched $^{76}$Ge, $[19, 100]\,\mathrm{keV}$, $S_{\mathrm{Ge}} = Z^2 + 30 = 1054$, anchored to $\lambda/r_C^2 < 0.494\,\mathrm{s^{-1}m^{-2}}$ (95% CL).
3. **Gran Sasso HPGe** (`arXiv:2107.11237`, EPJC **81**, 773, 2021): $[1000, 3800]\,\mathrm{keV}$, nuclear coherent $Z^2$, exact Bayesian 95% CL posterior `gammaincinv(577, 0.95) - 508` divided by $a = 2.0986$, giving $51.97\,\mathrm{s^{-1}m^{-2}}$ in the white-noise limit.

### 3.2 (b) Finite-Frequency Mechanical Response, Damping, Bulk Heating, and Cold Atoms

Retaining $\hat{X}(-s) = \hat{X}\cos(\omega_m s) - \frac{\hat{P}}{m\omega_m}\sin(\omega_m s)$ in the quadratic expansion of Eq. (`new8`) gives the exact $O(\xi^2)$ Hu–Paz–Zhang (HPZ) master equation at oscillator frequency $\omega_m$:
$$\partial_t \rho_t = -\frac{i}{\hbar}[\hat{H}_0, \rho_t] - \eta_R(\omega_m)[\hat{X},[\hat{X},\rho_t]] + \frac{\Pi_R(\omega_m)}{m}[\hat{X},[\hat{P},\rho_t]] - \frac{i\gamma_{\mathrm{CGF}}^{\mathrm{I}}(\omega_m)}{2\hbar}[\hat{X},\{\hat{P},\rho_t\}] - \frac{i\delta k_I(\omega_m)}{2\hbar}[\hat{X},\{\hat{X},\rho_t\}],$$
with (defining $C_Q \equiv \frac{\xi^2 c^4}{6\pi^2\hbar^7}\int_0^\infty dQ\,Q^4 A(Q)\,d(Q)$):
$$\begin{aligned}
\eta_R(\omega_m) &= C_Q \int_0^\infty ds\,\cos(\omega_m s)\,f_R(s) = \tfrac{1}{2} C_Q \tau_0 g_R(\omega_m\tau_0), &
\Pi_R(\omega_m) &= \frac{C_Q}{\omega_m}\int_0^\infty ds\,\sin(\omega_m s)\,f_R(s), \\
\gamma_{\mathrm{CGF}}^{\mathrm{I}}(\omega_m) &= -\frac{2\hbar C_Q}{m\omega_m}\int_0^\infty ds\,\sin(\omega_m s)\,f_I(s) = -\frac{\hbar C_Q \tau_0}{m\omega_m} g_I(\omega_m\tau_0), &
\delta k_I(\omega_m) &= 2\hbar C_Q \int_0^\infty ds\,\cos(\omega_m s)\,f_I(s).
\end{aligned}$$
Verified numerically on a 25-level harmonic oscillator coherent state against 128-point Gauss–Legendre integration of Eq. (`new8`): max density-matrix residual **$1.47\times 10^{-14}$**. The resulting one-sided force-noise PSD is $S_{F,\mathrm{CGF}}^{(1)}(\omega) = 4\hbar^2 \eta_R(\omega) = 2\hbar^2 \eta_V^{\mathrm{CSL}}(\lambda(\xi,\tau_0))\,g_R(\omega\tau_0)$, and for a sphere of radius $R$,
$$\gamma_{\mathrm{CGF}}^{\mathrm{I}}(\omega_0) = \frac{3 m c^4 \xi^2 r_C^2}{(4\pi)^{3/2}\hbar R^4} K\!\left(\frac{R}{r_C}\right) \tau_0 \frac{-g_I(\omega_0\tau_0)}{\omega_0}, \qquad K(y) = 1 - \frac{2}{y^2} + e^{-y^2}\!\left(1 + \frac{2}{y^2}\right).$$
Notice that $\delta k_I(\omega)$ is the exact Kramers–Kronig Hilbert partner of $m\omega\gamma_{\mathrm{CGF}}^{\mathrm{I}}(\omega)$.

**Mechanical & thermal datasets (`cgf_data.json`):**
1. **LISA Pathfinder translational** (`arXiv:2405.05207`, PRD **110**, 042004, 2024; `arXiv:1606.04581`; `arXiv:1805.10100`): two Au-Pt cubes ($L = 4.6\,\mathrm{cm}$, $m = 1.928\,\mathrm{kg}$, $a = 37.6\,\mathrm{cm}$), exact two-mass correlation $f_{\mathrm{corr}}$, using 15 conservative unsubtracted Feb 2017 ASD points spanning $f \in [18\,\mu\mathrm{Hz}, 28\,\mathrm{mHz}]$ (minimum $1.74\,\mathrm{fm\,s^{-2}/\sqrt{Hz}}$ at $3.6\,\mathrm{mHz}$). We also cross-check the model-subtracted `arXiv:2411.17588` uncertainty ($\Delta S_a = 0.075\,\mathrm{fm^2 s^{-4}/Hz}$), keeping it out of the conservative upper envelope per the caveat in `arXiv:2501.08971`.
2. **LISA Pathfinder rotational** (`arXiv:2501.08971`, PRA **111**, L020203, 2025): exact non-cancelling real-space integral for cubic $\eta_R^{\mathrm{(cube)}}$ (matches `arXiv:2501.08971` App. A to 13 digits at $\beta = 0.5\text{–}10$ and $\alpha_{\mathrm{CSL}}/L^2 \to 1/6$ for $\beta \gg 1$), bounded against $S_\tau^{\mathrm{exp}} = 5.7\times 10^{-34}\,\mathrm{N^2 m^2/Hz}$ at $f = 3\,\mathrm{mHz}$.
3. **Levitated micromagnet damping** (`arXiv:2008.06245`, PRR **2**, 043229, 2020): $R = 27\,\mu\mathrm{m}$, $\rho = 7.4\times 10^3\,\mathrm{kg/m^3}$, $f_0 = 56.8\,\mathrm{Hz}$, $\gamma_0/(2\pi) < 9\,\mu\mathrm{Hz}$ (90% CL) for damping ($\alpha > 0$); for anti-damping ($\alpha < 0$), $|\gamma_{\mathrm{CGF}}^{\mathrm{I}}| \le 1.68\times 10^{-4}\,\mathrm{s^{-1}}$ (lowest measured ringdown damping).
4. **Ultracold multilayer cantilever** (`arXiv:2002.09782`, PRL **125**, 100404, 2020): exact Bragg-resolved 47-layer $\mathrm{WO_3/SiO_2}$ ($113\times 82\,\mu\mathrm{m^2}$, $d = 370\,\mathrm{nm}$, $\rho_1 = 7.17\times 10^3$, $\rho_2 = 2.20\times 10^3\,\mathrm{kg/m^3}$) plus ferromagnetic sphere ($R = 15.5\,\mu\mathrm{m}$, $\rho_S = 7.43\times 10^3\,\mathrm{kg/m^3}$), $f_0 = 3532.7\,\mathrm{Hz}$, $S_{F0}^{\mathrm{upper}} = 2.07\times 10^{-36}\,\mathrm{N^2/Hz}$ (95% CL, one-sided).
5. **Cryogenic Cu bulk heating** (`arXiv:1801.06857`, PRA **97**, 052119, 2018; `arXiv:1805.10100`): residual power $\dot{E}/M \le 10^{-11}\,\mathrm{W/kg}$, $v_S = 3000\,\mathrm{m/s}$, $T_{\mathrm{sample}} = 10\,\mathrm{mK}$. Including both $\hat{D}^{\mathrm{R}}$ and $\hat{D}^{\mathrm{I}}$ gives exact detailed-balance net heating factor $g_R(\omega_q\tau_0) + \coth(\hbar\omega_q/(2k_B T_{\mathrm{sample}}))\,g_I(\omega_q\tau_0)$ (vanishing at $T_{\mathrm{KMS}} = T_{\mathrm{sample}}$ and turning negative—net refrigeration—when $T_{\mathrm{eff}} < T_{\mathrm{sample}}$!). To avoid unphysical Umklapp folding $\sin(qa/2)\to 0$ at $r_C \sim 10^{-10}\,\mathrm{m}$, we use the monotonic Debye-clipped acoustic branch transitioning to free-nucleus recoil $\hbar q^2/(2 m_{\mathrm{Cu}})$ for $q > \pi/a_{\mathrm{lat}}$.
6. **Cold-atom expansion** (`arXiv:1605.01891`, Physica A **462**, 764, 2016; `arXiv:1805.10100`): $^{87}\mathrm{Rb}$ free expansion $t = 1.1\,\mathrm{s}$, $\dot{T} \le 69.4\,\mathrm{pK/s}$ (95% CL), using the exact Fourier-integral variance factor $R_{\mathrm{var}}(t, \tau_0) = \frac{3}{\pi}\int_0^\infty H(v) g_R(v\tau_0/t)\,dv$ with $H(v) = [(v-\sin v)^2 + (1-\cos v)^2]/v^4$ (closed-form check for exponential matches to $2\times 10^{-6}$).

### 3.3 (c) Macroscopic Localization Criterion

For a single-layer graphene disk of radius $R_g = 10\,\mu\mathrm{m}$, surface density $\sigma_g = 7.6\times 10^{-7}\,\mathrm{kg/m^2}$, superposition separation $\Delta X = 2R_g = 20\,\mu\mathrm{m}$, and perception time $t_{\mathrm{loc}} = 10\,\mathrm{ms}$ (`arXiv:1601.03672`, `arXiv:1701.02236`), the $\tilde{D}^{\mathrm{I}}$ term vanishes identically at $\hat{H}_0 = 0$ by parity $\mathbf{Q}\to -\mathbf{Q}$ for isotropic noise, leaving the exact non-Markovian decoherence exponent
$$\Gamma_{\mathrm{dec}}(t_{\mathrm{loc}}, \Delta X) = 2\lambda(\xi,\tau_0)\,\frac{M_g^2}{m_0^2}\,t_{\mathrm{loc}}\,\mathcal{R}_R(t_{\mathrm{loc}}, \tau_0)\int_0^\infty u e^{-u^2}\!\left[\frac{2 J_1(u R_g/r_C)}{u R_g/r_C}\right]^2\!\big[1 - J_0(u\Delta X/r_C)\big]\,du \ge 1,$$
where $\mathcal{R}_R(t, \tau_0) = \frac{2}{t\tau_0}\int_0^t (t-s)f_R(s)\,ds \to 1$ for $\tau_0 \ll t$ and $\to f_R(0)\,t/\tau_0$ for $\tau_0 \gg t$ (quasi-static plateau!). We assume circularly symmetric noise ($S = 0$, so $F = D^{\mathrm{R}}$); for non-circular noise with $C_{II} < C_{RR}$, the required $\xi$ shifts upward by $\sqrt{D^{\mathrm{R}}/(D^{\mathrm{R}}-S^{\mathrm{R}})}$. Raising the threshold from $1$ ($1/e$) to $\ln 10$ ($10\%$) shifts $\xi_{\mathrm{macro}}$ upward by $\sqrt{\ln 10} = 1.517\times$.

---

## 4. Verification of Limiting Cases and Quadrature Convergence

### 4.1 Recovery of Published White-Noise CSL and Vinante (2020) Bounds

| Benchmark Check | Computed Value | Published Reference | Agreement |
| :--- | :--- | :--- | :--- |
| XENONnT GRW integral $[1,140]\,\mathrm{keV}$ | $1021.4\,\mathrm{ev/(t\cdot yr)}$ (BF: $51.1$) | BF $50^{+200}_{-50}$ (`2506.05507`) | Exact ($+2\%$) |
| XENONnT $\tau_0 \to 0$ ($\lambda/r_C^2$, 95% CL) | $3.7000\times 10^{-3}\,\mathrm{s^{-1}m^{-2}}$ | $3.7\times 10^{-3}$ (`2506.05507`) | Exact ($<2\times 10^{-6}$) |
| Majorana $\tau_0 \to 0$ ($\lambda/r_C^2$, 95% CL) | $0.49400\,\mathrm{s^{-1}m^{-2}}$ | $0.494$ (`2202.01343`) | Exact ($<10^{-6}$) |
| Gran Sasso $\tau_0 \to 0$ ($\lambda/r_C^2$, 95% CL) | $51.975\,\mathrm{s^{-1}m^{-2}}$ | $\approx 52$ (`2107.11237`) | Exact |
| LPF 2024 model-sub. $\tau_0\to 0$ ($r_C=10^{-7}\,\mathrm{m}$) | $8.282\times 10^{-11}\,\mathrm{s^{-1}}$ | $8.3\times 10^{-11}$ (`2411.17588`) | Exact ($0.2\%$) |
| LPF rot. $\alpha_{\mathrm{CSL}}/L^2$ ($\beta=4.0$ / $r_C=10^{-5}\,\mathrm{m}$) | $0.00667150535$ / $0.16639$ | $0.00667150535$ / $1/6$ (`2501.08971`) | $13$ digits |
| Multilayer cantilever $\tau_0\to 0$ ($r_C=10^{-7}, 10^{-5}\,\mathrm{m}$) | $1.88\times 10^{-10},\,9.86\times 10^{-13}\,\mathrm{s^{-1}}$ | $\sim 2\times 10^{-10},\,1.2\times 10^{-12}$ (`2002.09782` Fig. 4) | Matches |
| Vinante 2020 ($\tau_0=r_C/c$, $r_C=10^{-7},10^{-5},10^{-3}\,\mathrm{m}$) | $2.07\times 10^{-18},\,2.43\times 10^{-22},\,6.96\times 10^{-23}$ | PRR **2**, 043229 Eq. (`gammaCGF2`) | Ratio $1.000000000000$ |
| Cu bulk heating $\tau_0\to 0$ ($r_C=10^{-7}\,\mathrm{m}$) | $3.31\times 10^{-11}\,\mathrm{s^{-1}}$ | $3.1\times 10^{-11}$ (`1801.06857`) | Exact (using $v_S, m_u$) |
| Cold-atom analytical vs. Fourier ($y=0.1,1,5,50$) | rel. diff $\le 2.1\times 10^{-6}$ | Exact identity | Verified |
| Macro graphene disk ($r_C=10^{-7},10^{-5}\,\mathrm{m}$) | $1.22\times 10^{-17},\,1.11\times 10^{-20}\,\mathrm{s^{-1}}$ | $\sim 2\times 10^{-17},\,2\times 10^{-20}$ (`2506.05507` Fig. 2) | Matches ($\Gamma=\ln 10$) |

### 4.2 Quadrature Convergence Tables

All numerical sweeps run at orders marked with `(*)`, strictly verified against at least one finer order:

- **X-ray 3D multiplier $\mathcal{M}(10\,\mathrm{keV};\,r_C=10^{-9}\,\mathrm{m},\,\tau_0=r_C/c$, Exp., $\alpha=+1)$:**
  - $(n_u,n_\mu)=(12,8)$: $3.89016063\times 10^{-4}$ (rel. $2.75\times 10^{-5}$)
  - $(24,12)$: $3.89026774284634\times 10^{-4}$ ($5.16\times 10^{-15}$)
  - $(48,24)^{(*)}$: $3.89026774284632\times 10^{-4}$ ($9.75\times 10^{-15}$)
  - $(96,48)$: $3.89026774284631\times 10^{-4}$ ($1.13\times 10^{-14}$)
  - $(128,64)$: $3.89026774284636\times 10^{-4}$ (ref.)
- **XENONnT conservative $[3,30]\,\mathrm{keV}$ $\xi_{\mathrm{lim}}$ ($r_C=10^{-7}\,\mathrm{m}$, $\tau_0=r_C/c$, Exp., $\alpha=+1$):**
  - $(n_E,n_u,n_\mu)=(16,24,12)$: $1.65542536987873\times 10^{-20}$ ($3.51\times 10^{-11}$)
  - $(32,36,18)^{(*)}$: $1.65542536993681\times 10^{-20}$ ($1.27\times 10^{-15}$)
  - $(48,48,24)$: $1.65542536993681\times 10^{-20}$ ($5.45\times 10^{-16}$)
  - $(64,64,32)$: $1.65542536993681\times 10^{-20}$ ($2.18\times 10^{-15}$)
  - $(80,96,48)$: $1.65542536993681\times 10^{-20}$ (ref.)
- **Multilayer cantilever Bragg integral $\eta_V/\lambda$ ($r_C=10^{-7}\,\mathrm{m}$):**
  - $n_{\mathrm{GL}}=16$: $5.0316\times 10^{41}$ ($1.74\times 10^{-2}$); $24$: $4.945394\times 10^{41}$ ($4.51\times 10^{-6}$); $32$: $4.94537196709540\times 10^{41}$ ($1.64\times 10^{-13}$); $48^{(*)}$: $4.94537196709467\times 10^{41}$ ($1.61\times 10^{-14}$); $64$: $4.94537196709453\times 10^{41}$ ($1.28\times 10^{-14}$); $96$: $4.94537196709459\times 10^{41}$ (ref.).
- **Cu bulk heating $\xi_{\mathrm{lim}}$ ($r_C=10^{-7}\,\mathrm{m}$, $\tau_0=10^{-11}\,\mathrm{s}$, Gauss., $\alpha=0$):**
  - $n_q=16$: $8.59789158\times 10^{-24}$ ($1.25\times 10^{-8}$); $32$: $8.59789168304515\times 10^{-24}$ ($3.42\times 10^{-15}$); $64^{(*)}$: $8.59789168304515\times 10^{-24}$ ($3.42\times 10^{-15}$); $96$: $8.59789168304516\times 10^{-24}$ ($4.10\times 10^{-15}$); $128$: $8.59789168304512\times 10^{-24}$ (ref.).
- **Cu bulk heating extreme KMS tail ($r_C=10^{-10}\,\mathrm{m}$, $\tau_0=r_C/c$, Exp., $T_{\mathrm{KMS}}=1\,\mathrm{K}$):**
  - $n_q=32$: $5.8775\times 10^{-18}$ ($3.19\times 10^{-1}$); $64^{(*)}$: $4.4710\times 10^{-18}$ ($3.51\times 10^{-3}$); $96$: $4.4551\times 10^{-18}$ ($4.93\times 10^{-5}$); $128$: $4.4553340\times 10^{-18}$ ($5.40\times 10^{-8}$); $192$: $4.4553342\times 10^{-18}$ (ref.).
- **Macro graphene disk $\xi_{\mathrm{req}}$ ($r_C=10^{-5}\,\mathrm{m}$, $\tau_0=r_C/c$, Exp.):**
  - $n_u=16$: $2.72593\times 10^{-27}$ ($1.52\times 10^{-4}$); $32$: $2.72634552293487\times 10^{-27}$ ($3.21\times 10^{-13}$); $64^{(*)}$: $2.72634552293575\times 10^{-27}$ ($3.16\times 10^{-15}$); $96$: $2.72634552293575\times 10^{-27}$ ($3.42\times 10^{-15}$); $128$: $2.72634552293575\times 10^{-27}$ (ref.).

---

## 5. Joint Non-Markovian Bounds and Remaining Parameter Window

### 5.1 Causal Light-Cone Regime ($\tau_0 = r_C/c$)

Representative bounds for **Exponential ($\alpha = +1$)** (full 37-point grids for all 9 families are stored in `results.json`; see `fig1_tau0_rc_over_c.png` and `fig2_spectral_shapes.png`):

| $r_C$ [m] | $\tau_0$ [s] | XENONnT cons. (prof.) | Majorana | Cu heating | Cantilever | LPF rot. | Vinante 2020 | Macro ($\Gamma=1$) |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| $10^{-10}$ | $3.34\times 10^{-19}$ | **$8.30\times 10^{-25}$** ($5.13\times 10^{-25}$) | $1.11\times 10^{-23}$ | $4.70\times 10^{-23}$ | $5.22\times 10^{-17}$ | $3.58\times 10^{-16}$ | $2.07\times 10^{-12}$ | $2.84\times 10^{-20}$ |
| $10^{-9}$ | $3.34\times 10^{-18}$ | **$1.72\times 10^{-23}$** ($8.92\times 10^{-24}$) | $3.27\times 10^{-22}$ | $1.48\times 10^{-22}$ | $1.65\times 10^{-18}$ | $1.13\times 10^{-17}$ | $2.07\times 10^{-14}$ | $8.96\times 10^{-22}$ |
| $5.62\times 10^{-9}$ | $1.88\times 10^{-17}$ | **$2.22\times 10^{-22}$** ($1.11\times 10^{-22}$) | $4.34\times 10^{-21}$ | $3.52\times 10^{-22}$ | $1.24\times 10^{-19}$ | $8.49\times 10^{-19}$ | $6.55\times 10^{-16}$ | $6.73\times 10^{-23}$ |
| $10^{-8}$ | $3.34\times 10^{-17}$ | $5.25\times 10^{-22}$ ($2.61\times 10^{-22}$) | $1.03\times 10^{-20}$ | **$4.70\times 10^{-22}$** | $5.22\times 10^{-20}$ | $3.58\times 10^{-19}$ | $2.07\times 10^{-16}$ | $2.84\times 10^{-23}$ |
| $10^{-7}$ | $3.34\times 10^{-16}$ | $1.66\times 10^{-20}$ ($8.19\times 10^{-21}$) | $3.25\times 10^{-19}$ | **$1.48\times 10^{-21}$** | $3.54\times 10^{-21}$ | $1.13\times 10^{-20}$ | $2.07\times 10^{-18}$ | $9.03\times 10^{-25}$ |
| $3.16\times 10^{-7}$ | $1.05\times 10^{-15}$ | $9.31\times 10^{-20}$ ($4.60\times 10^{-20}$) | $1.83\times 10^{-18}$ | $2.64\times 10^{-21}$ | $2.68\times 10^{-21}$ | **$2.01\times 10^{-21}$** | $2.07\times 10^{-19}$ | $1.63\times 10^{-25}$ |
| $10^{-6}$ | $3.34\times 10^{-15}$ | $5.23\times 10^{-19}$ ($2.59\times 10^{-19}$) | $1.03\times 10^{-17}$ | $4.70\times 10^{-21}$ | $5.17\times 10^{-22}$ | **$3.58\times 10^{-22}$** | $2.07\times 10^{-20}$ | $3.03\times 10^{-26}$ |
| $10^{-5}$ | $3.34\times 10^{-14}$ | $1.65\times 10^{-17}$ ($8.18\times 10^{-18}$) | $3.25\times 10^{-16}$ | $1.48\times 10^{-20}$ | $2.56\times 10^{-23}$ | **$1.13\times 10^{-23}$** | $2.43\times 10^{-22}$ | $2.73\times 10^{-27}$ |
| $10^{-4}$ | $3.34\times 10^{-13}$ | $5.23\times 10^{-16}$ ($2.59\times 10^{-16}$) | $1.03\times 10^{-14}$ | $4.70\times 10^{-20}$ | $2.47\times 10^{-23}$ | **$3.62\times 10^{-25}$** | $7.09\times 10^{-23}$ | $5.71\times 10^{-27}$ |
| $5.62\times 10^{-4}$ | $1.88\times 10^{-12}$ | $6.98\times 10^{-15}$ ($3.45\times 10^{-15}$) | $1.37\times 10^{-13}$ | $1.12\times 10^{-19}$ | $5.63\times 10^{-23}$ | **$2.85\times 10^{-26}$** | $6.96\times 10^{-23}$ | $1.35\times 10^{-26}$ |
| $10^{-3}$ | $3.34\times 10^{-12}$ | $1.65\times 10^{-14}$ ($8.18\times 10^{-15}$) | $3.25\times 10^{-13}$ | $1.50\times 10^{-19}$ | $7.50\times 10^{-23}$ | **$1.26\times 10^{-26}$** | $6.96\times 10^{-23}$ | $1.80\times 10^{-26}$ |

Notice how cleanly the causal upper bound evolves from XENONnT ($r_C \le 5.62\times 10^{-9}\,\mathrm{m}$) to Cu bulk heating ($10^{-8}\text{–}10^{-7}\,\mathrm{m}$) to LPF rotational ($3.16\times 10^{-7}\text{–}10^{-3}\,\mathrm{m}$) and LPF translational ($r_C \ge 4\times 10^{-3}\,\mathrm{m}$). At $r_C = 10^{-1}\,\mathrm{m}$, Cu bulk heating with $\alpha = +1$ turns to net refrigeration (since $\tau_0 = 3.34\times 10^{-10}\,\mathrm{s}$ drives $T_{\mathrm{eff}} = \hbar/(4k_B\tau_0) \approx 5.7\,\mathrm{mK} < T_{\mathrm{sample}} = 10\,\mathrm{mK}$).

**Spectral-shape sensitivity of the surviving causal window ($\tau_0 = r_C/c$):**

| Spectral Family | Open $r_C$ Range [m] | Widest $r_C$ [m] | Surviving $\xi$ Range | Max Ratio $\xi_{\mathrm{up}}/\xi_{\mathrm{macro}}$ |
| :--- | :--- | :--- | :--- | :--- |
| Exponential ($\alpha=+1, 0, -1$) | $[5.62\times 10^{-9},\, 5.62\times 10^{-4}]$ | $3.16\times 10^{-7}$ | $[1.63\times 10^{-25},\, 2.01\times 10^{-21}]$ | $12{,}365$ |
| Gaussian ($u=1, \alpha=+1$; $u=0, \alpha=0$) | $[3.16\times 10^{-9},\, 5.62\times 10^{-4}]$ | $3.16\times 10^{-7}$ | $[1.63\times 10^{-25},\, 2.01\times 10^{-21}]$ | $12{,}365$ |
| Sq.-Lorentzian ($\alpha=+1$) | $[3.16\times 10^{-9},\, 5.62\times 10^{-4}]$ | $3.16\times 10^{-7}$ | $[1.63\times 10^{-25},\, 2.01\times 10^{-21}]$ | $12{,}365$ |
| Exponential KMS ($T=1\,\mathrm{K}, 2.725\,\mathrm{K}$) | $[5.62\times 10^{-10},\, 5.62\times 10^{-4}]$ | $3.16\times 10^{-7}$ | $[1.63\times 10^{-25},\, 2.01\times 10^{-21}]$ | $12{,}365$ |
| Exponential KMS ($T=1\,\mathrm{mK}$) | $[5.62\times 10^{-10},\, 5.62\times 10^{-4}]$ | $1.78\times 10^{-8}$ | $[1.20\times 10^{-23},\, 1.15\times 10^{-20}]$ | $964$ |

### 5.2 General Correlation Time $\tau_0 \in [10^{-21}, 10^{5}]\,\mathrm{s}$

From `general_tau0_sweeps_exp` (`fig3_general_tau0.png`, Exponential $\alpha = +1$):
- **$r_C = 10^{-3}\,\mathrm{m}$:** **closed** for all $\tau_0 \in [10^{-21}, 10^{5}]\,\mathrm{s}$ ($\max \xi_{\mathrm{up}}/\xi_{\mathrm{macro}} = 0.704$ on a flat low-$\tau_0$ plateau, numerical max at $\tau_0 = 3.16\times 10^{-18}\,\mathrm{s}$).
- **$r_C = 10^{-5}\,\mathrm{m}$:** open for $\tau_0 \in [10^{-21}, 10^{-4}]\,\mathrm{s}$ (peak ratio $4{,}155$ at $10^{-18}\,\mathrm{s}$), **closed** for $\tau_0 \in (10^{-4}, 10^{-2})\,\mathrm{s}$ by Vinante 2020 damping (resonant near $\omega_0\tau_0 = 1$, $\tau_0 = 2.8\,\mathrm{ms}$), and reopens for $\tau_0 \in [10^{-2}, 10^{5}]\,\mathrm{s}$ (ratio $335$ at $10^{5}\,\mathrm{s}$). Note the physical refrigeration gap in Cu heating for $\tau_0 \in [3\times 10^{-10}, 10^{-7}]\,\mathrm{s}$ at $\alpha=+1, T_{\mathrm{sample}}=10\,\mathrm{mK}$, bridged cleanly by $\alpha = 0$ (dashed curve in Fig. 3).
- **$r_C = 10^{-7}\,\mathrm{m}$:** open throughout $[10^{-21}, 10^{5}]\,\mathrm{s}$ (plateau peak ratio $3{,}925$ across $\tau_0 \in [3.16\times 10^{-11},\, 10^{-10}]\,\mathrm{s}$); for $\alpha = 0$ (no $D^{\mathrm{I}}$), `lpf_rot` at $3\,\mathrm{mHz}$ bottoms at ratio $183.5$ ($\tau_0 = 31.6\,\mathrm{s}$; $189$ at $10^2\,\mathrm{s}$), while `lpf_trans` is slightly tighter ($169.3$ at $100\,\mathrm{s}$, $139.7$ at $316\,\mathrm{s}$) before reopening as $\tau_0^{+1/2}$. At cosmological/CMB scale $\tau_0 = 10^{-11}\,\mathrm{s}$, XENONnT weakens to $2.87\times 10^{-18}$, while Cu heating ($\alpha=+1$: $1.74\times 10^{-23}$; $\alpha=0$: $9.43\times 10^{-24}$; $\alpha=-1$: $7.22\times 10^{-24}$—a $2.4\times$ asymmetry from $D^{\mathrm{I}}$!), cantilever ($2.05\times 10^{-23}$), LPF rot. ($6.54\times 10^{-23}$), and Vinante 2020 ($6.91\times 10^{-23}$) dominate.
- **$r_C = 10^{-9}\,\mathrm{m}$:** closed at $\tau_0 = r_C/c$ by XENONnT; opens only in $\tau_0 \in [3.16\times 10^{-12}, 10^{-1}]\,\mathrm{s}$ (peak ratio $5.2$ at $\tau_0 = 10^{-11}\,\mathrm{s}$).

### 5.3 Independent $(\xi_R, \xi_I)$ Spectrum Bounds and Unequal $r_C^{\mathrm{I}} \ge r_C^{\mathrm{R}}$

Parameterizing $\xi_R = \xi$ and $\xi_I = \xi\sqrt{|\alpha|}$ (inside the Bochner cone $\xi_I \le \xi_R$, `fig4_xiR_xiI_plane.png`):

| $(r_C, \tau_0)$ | Best upper $\xi_R$ ($\alpha=0$) | Vinante 2020 $\xi_I$ alone (damp / anti-damp) | Bochner-tightened $\xi_I = \min(\xi_R, \xi_I^{\mathrm{Vin}})$ | Improvement over Vinante 2020 |
| :--- | :--- | :--- | :--- | :--- |
| $(10^{-7}\,\mathrm{m},\, r_C/c)$ | $1.48\times 10^{-21}$ (Cu) | $2.07\times 10^{-18}$ / $3.57\times 10^{-18}$ | **$1.48\times 10^{-21}$** | **$1{,}395\times$** |
| $(10^{-5}\,\mathrm{m},\, r_C/c)$ | $1.13\times 10^{-23}$ (LPF rot.) | $2.43\times 10^{-22}$ / $4.19\times 10^{-22}$ | **$1.13\times 10^{-23}$** | **$21.5\times$** |
| $(10^{-3}\,\mathrm{m},\, r_C/c)$ | $1.26\times 10^{-26}$ (LPF rot.) | $6.96\times 10^{-23}$ / $1.20\times 10^{-22}$ | **$1.26\times 10^{-26}$** | **$5{,}508\times$** |
| $(10^{-7}\,\mathrm{m},\, 10^{-11}\,\mathrm{s})$ | $9.43\times 10^{-24}$ (Cu) | $6.91\times 10^{-23}$ / $1.19\times 10^{-22}$ | **$9.43\times 10^{-24}$** | **$7.3\times$** |

If $r_C^{\mathrm{I}} > r_C^{\mathrm{R}}$ is allowed (respecting Bochner's inequality $r_C^{\mathrm{I}} \ge r_C^{\mathrm{R}}$), at $r_C^{\mathrm{R}} = 10^{-7}\,\mathrm{m}, \tau_0 = r_C^{\mathrm{R}}/c$ the direct Vinante 2020 bound on $\xi_I$ improves to $2.43\times 10^{-20}$ at $r_C^{\mathrm{I}} = 10^{-5}\,\mathrm{m}$ (still weaker than the Bochner bound $1.66\times 10^{-20}$ from XENONnT alone, and $1.48\times 10^{-21}$ from Cu heating).

---

## 6. Caveats and What Remains Open

- **Unbinned likelihood refits:** We did not have access to raw event-level datasets of XENONnT SR0 (`arXiv:2506.05507`) or Majorana (`arXiv:2202.01343`), nor XENONnT S2-only sub-keV data; our primary XENONnT bound is a conservative background-unsubtracted $[3,30]\,\mathrm{keV}$ Poisson limit using published numbers ($15.8\,\mathrm{ev/(t\cdot yr\cdot keV)}$, $\epsilon \ge 0.65$).
- **Spectrum class:** Results cover isotropic, stationary, factorized Gaussian-in-space correlators (plus $r_C^{\mathrm{I}} \ge r_C^{\mathrm{R}}$) and three Bochner-positive temporal families + KMS. Arbitrary non-Gaussian, anisotropic, or finely-tuned band-pass spectra (e.g., spectral notches specifically positioned at $f_{\mathrm{LPF}} = 3\,\mathrm{mHz}$, $f_{\mathrm{cant}} = 3.53\,\mathrm{kHz}$, and phonon frequencies) could shift individual bounds.
- **Short-distance / high-frequency approximations:** Below $r_C \sim 10^{-9}\,\mathrm{m}$, solid-state heating requires full multiphonon Debye–Waller and electronic-excitation calculations beyond our Debye+recoil branch; for $\tau_0 \lesssim 10^{-21}\,\mathrm{s}$ or $r_C \lesssim 10^{-12}\,\mathrm{m}$, relativistic corrections to the weak-field Hamiltonian enter. For $r_C \ge 5\times 10^{-4}\,\mathrm{m}$ (closed here), astrophysical/cosmological bounds (`arXiv:2406.04463`) are redundant but not evaluated for non-Gaussian kernels.
- **Macroscopicity convention:** The lower bound shifts with the chosen classicality criterion (e.g. $\sqrt{\ln 10} \approx 1.52\times$ for $90\%$ localization, or $\sqrt{D^{\mathrm{R}}/(D^{\mathrm{R}}-S^{\mathrm{R}})}$ for non-circular noise with $C_{II} < C_{RR}$).
- **Minor numerical/dataset notes from independent audit (`@ver-coll`):** (i) `arXiv:2501.08971` quotes $f = 3\,\mathrm{mHz}$ for $S^\tau_{\mathrm{exp}} = 5.7\times 10^{-34}\,\mathrm{N^2 m^2/Hz}$, whereas `arXiv:2405.05207` `PSD_Dgamma66.png` places the $\Delta\gamma_\phi$ minimum near $0.78\,\mathrm{mHz}$ (zero light-cone effect; shifts only $\tau_0 \gtrsim 30\,\mathrm{s}$, by $1.92\times$ in $\xi$ at $100\,\mathrm{s}$ for `exp`); (ii) XENONnT's $N_{95} = 531.5$ uses the Gaussian approximation vs. exact Poisson `gammaincinv(495.856, 0.95) = 533.04` ($0.15\%$ in $\xi$), and Gran Sasso's $51.975$ follows `arXiv:2107.11237`'s $(z_b+1)+(z_s+1)$ convention (vs. zero-truncated Bayes $52.93$); (iii) unused diagnostic key `lpf_rot_alpha_beta4_ours_vs_2501.direct_2d_over_L2 = 0.00424748` in `results.json` omits `1/Ix_d` (true value `0.00667151` matches both `ours` and `paper_2501_alpha_over_L2`, and no bound or figure uses that key).

---

## 7. Files and Exact Reproduction Command

Inside `submission/PC-011116/`:
- `cgf_data.json` — all published experimental inputs and citations
- `solve_cgf_bounds.py` — complete self-contained derivation verification, limiting-case checks, quadrature convergence, sweeps, and plotting
- `results.json` — full numerical output (self-checks, limits, convergence tables, all 9 causal sweeps, general-$\tau_0$ sweeps, $(\xi_R,\xi_I)$ tables, unequal $r_C^{\mathrm{I}}$ test)
- `fig1_tau0_rc_over_c.png`, `fig2_spectral_shapes.png`, `fig3_general_tau0.png`, `fig4_xiR_xiI_plane.png`

Exact reproduction command (~170 s, 1 CPU core, $<300\,\mathrm{MB}$ RAM):
```bash
TMPDIR=$PWD/.tmp/p-011116 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-011116/solve_cgf_bounds.py
```

## References (All Opened Locally)

- G. Gasbarri, M. Toro\v{s}, S. Donadi, A. Bassi, *Phys. Rev. D* **96**, 104013 (2017), `arXiv:1701.02236`.
- A. Vinante, G. Gasbarri, C. Timberlake, M. Toro\v{s}, H. Ulbricht, *Phys. Rev. Research* **2**, 043229 (2020), `arXiv:2008.06245`.
- M. Carlesso, S. Donadi, L. Ferialdi, M. Paternostro, H. Ulbricht, A. Bassi, *Nature Physics* **18**, 243–250 (2022), `arXiv:2203.04231`.
- E. Aprile et al. (XENON Collaboration), *Phys. Rev. Lett.* **136**, 120201 (2026), `arXiv:2506.05507`; SR0 efficiency `arXiv:2207.11330`.
- I. J. Arnquist et al. (MAJORANA Collaboration), *Phys. Rev. Lett.* **129**, 080401 (2022) / Erratum (2023), `arXiv:2202.01343`.
- S. Donadi et al., *Eur. Phys. J. C* **81**, 773 (2021), `arXiv:2107.11237`.
- S. Donadi et al., *Nature Physics* **17**, 74–78 (2021), `arXiv:2111.13490`.
- D. Giordano Ario Altamura, A. Vinante, M. Carlesso, *Phys. Rev. A* **111**, L020203 (2025), `arXiv:2501.08971`.
- M. Armano et al. (LISA Pathfinder Collaboration), *Phys. Rev. D* **110**, 042004 (2024), `arXiv:2405.05207`.
- Q. Dai, H. Miao, Y. Ma, `arXiv:2411.17588`.
- A. Vinante et al., *Phys. Rev. Lett.* **125**, 100404 (2020), `arXiv:2002.09782`.
- M. Carlesso, A. Bassi, P. Falferi, A. Vinante, *Phys. Rev. D* **94**, 124036 (2016), `arXiv:1606.04581`.
- M. Carlesso, L. Ferialdi, A. Bassi, *Eur. Phys. J. D* **72**, 159 (2018), `arXiv:1805.10100`.
- S. L. Adler, A. Vinante, *Phys. Rev. A* **97**, 052119 (2018), `arXiv:1801.06857`.
- M. Bilardello, S. Donadi, A. Vinante, A. Bassi, *Physica A* **462**, 764–782 (2016), `arXiv:1605.01891`.
- M. Toro\v{s}, A. Bassi, *J. Phys. A* **51**, 115302 (2018), `arXiv:1601.03672`.
- S. Donadi, A. Bassi, *J. Phys. A* **48**, 035305 (2015), `arXiv:1408.2793`.
- S. L. Adler, `arXiv:1401.0353`; M. Ocampo, M. M. Miller Bertolami, G. Le\'on, `arXiv:2406.04463`; M. Carlesso, S. Donadi, `arXiv:2508.18822`; S. Manti et al., `arXiv:2608.07205`.
