# Magnetic helicity conservation and inverse-cascade baryon heating across cosmological recombination (`PC-002776`)

## 1. Exact Result & Scope

We quantify via 41 direct numerical simulations (DNS) of three-dimensional incompressible super-comoving magnetohydrodynamics (MHD) across cosmological recombination ($3000 \ge z \ge 100$, plus a $z_{\rm start}=4500$ check) how nonzero initial magnetic helicity fraction $h \in \{0, 0.25, 0.50, 0.75, 1.00\}$ alters baryon turbulence buildup, Compton-drag energy loss, magnetic energy survival, correlation-length growth, and the net baryon heating history relative to the non-helical baseline ($h=0$).

**Scope (explicit assumptions & exclusions):**
- **Simulated regime:** Peaked causal Batchelor ($E_B \propto k^4$) and Saffman ($k^2$) initial spectra (Gaussian UV cutoff and one power-law $k^{-5/3}$ UV Batchelor check), zero initial velocity, zero mean field, **subsonic** comoving field strength $B_0(z_{\rm ini}=3000) = 0.04\text{ nG}$ ($\max v_{\rm rms}/c_{s,\rm neut} = 0.13\text{--}0.41$), **magnetic Prandtl number $\mathrm{Pm} = \nu/\eta = 1$** with explicit ordinary Laplacian viscosity and resistivity across an $8\times$ span ($\nu=\eta = 4\times 10^{-3}, 2\times 10^{-3}, 1\times 10^{-3}$ at $128^3$ and $5\times 10^{-4}$ at $192^3$) plus a 2-point 6th-order hyperdiffusion check ($\nu_3=\eta_3=1\times 10^{-8}$ cleanly resolved and $2\times 10^{-9}$, $k^6$, $\mathrm{Pm}_3=1$, $128^3$), and spatially uniform volume-averaged coupling to a Recfast-calibrated effective 3-level-atom hydrogen recombination + He I Saha + baryon-temperature ODE (standard flat $\Lambda$CDM: $h=0.67$, $\Omega_b h^2=0.0224$, $\Omega_c h^2=0.120$, $Y_p=0.24$, $T_0=2.7255\text{ K}$, $N_{\rm eff}=3.046$).
- **Excluded (remains open):** Scale-invariant spectra ($n_B \approx -2.9$, which require $N \gtrsim 1536^3$ dynamic range as in `arXiv:1805.05315`), supersonic compressible shocks ($B_0 \gtrsim 0.1\text{--}1\text{ nG}$), local ionization/clumping feedback on drag with Monte Carlo Ly-$\alpha$ mixing (`arXiv:2312.11448`), ambipolar diffusion at $z \lesssim 200$, $\mathrm{Pm} \gg 1$ plasma regimes (`PC-010911`), and fully converged high-Lundquist-number Laplacian predictions for post-recombination and late-time ($z \lesssim 200$) dissipative heating rates and final baryon-temperature shifts.

### Headline Quantitative Findings

1. **Compton drag loss is suppressed nearly $4\times$ by maximal helicity, robustly across an $8\times$ Laplacian $\nu$-sweep, 6th-order hyperdiffusion, grid, box size, and random seeds:**
   - Fiducial Batchelor suite (`main`, $N=128^3$, $L=32\text{ kpc}$, $B_0=0.04\text{ nG}$, $k_p=8$, $\nu=\eta=2\times 10^{-3}$, 3 seeds):
     - $f_{\rm drag} = Q_{\rm drag}/E_B(3000)$ drops from **$0.0910 \pm 0.0017$** ($h=0$) to **$0.0234 \pm 0.0007$** ($h=1$), ratio **$0.258$** ($3.88\times$ reduction).
     - Across the $8\times$ ordinary-Laplacian sweep ($\nu=\eta = 4\times 10^{-3}, 2\times 10^{-3}, 1\times 10^{-3}$ at $128^3$ and $5\times 10^{-4}$ at $192^3$) and 6th-order hyperdiffusion (`hyp3_res`, `hyp3`, $H_M$ ret. $= 0.956, 0.983$), the ratio $f_{\rm drag}(1)/f_{\rm drag}(0)$ is **invariant**: **$0.255, 0.257, 0.257, 0.252$** and **$0.255, 0.258$**, respectively.
     - In the stronger-drag run (`sdrag`: $L=16\text{ kpc}$, $k_p=10$, $\nu=10^{-3}$, $\mathrm{Lu}(z=1000)\approx 10^3$), $f_{\rm drag}$ drops from **$0.276$** to **$0.076$** (ratio $0.277$, $3.6\times$ reduction).
     - For Saffman $k^2$ (`saff`) and power-law UV Batchelor (`batch`), $f_{\rm drag}(1)/f_{\rm drag}(0) = 0.348$ and $0.362$, respectively.
2. **Surviving magnetic energy at $z=100$ rises $\approx 2.7\text{--}3.0\times$ (up to $4.3\times$ under stronger drag) and correlation length grows monotonically with $h$:**
   - Fiducial 3-seed means: $E_B(100)/E_B(3000) = \mathbf{0.1228 \pm 0.0024}$ ($h=0$) vs $\mathbf{0.3626 \pm 0.0066}$ ($h=1$, **$2.95\times$** boost; across the $8\times$ $\nu$-sweep: $2.77\times, 2.93\times, 2.83\times, 2.67\times$; `hyp3`: $0.227 \to 0.628$, **$2.76\times$**; `sdrag`: **$4.29\times$**).
   - Integral scale growth $\xi_M(100)/\xi_M(3000) = k_{I,0}/k_I(100)$: **$1.361 \pm 0.015$** ($h=0$) vs **$1.724 \pm 0.035$** ($h=1$); `nu5e4_N192`: $1.10 \to 1.60$; `hyp3`: $1.14 \to 1.64$; `sdrag`: $1.53 \to 2.33$.
   - The transition is nonlinear in $h$ (quadratic helicity weighting): going from $h=0 \to 0.25$ raises $E_B(100)/E_B(3000)$ by only $+0.020$ ($0.122 \to 0.142$), while $h=0.50 \to 1.00$ adds $+0.156$ ($0.200 \to 0.356$).
3. **Baryon velocity turbulence is strongly suppressed and its saturation redshift is delayed by $\Delta z_{\rm EK} \approx 52\text{--}136$ ($\Delta t \approx 0.16\text{--}0.48\text{ Myr}$, up to $+193$ in `sdrag`), plateauing near $\Delta z_{\rm EK} \approx 131$ at high $H_M$ retention:**
   - Peak kinetic-to-magnetic ratio $(E_K/E_B)_{\max}$ drops **$4.5\times$** in fiducial runs: $0.366 \to 0.082$ (`main`; $0.382 \to 0.119$ in `sdrag`).
   - Fiducial saturation redshift $z_{\rm EK}$ (peak of $E_K$, 3-seed means) is delayed from **$611.8 \pm 13.0$** ($t = 0.966 \pm 0.033\text{ Myr}$) at $h=0$ to **$529.7 \pm 7.0$** ($t = 1.220 \pm 0.026\text{ Myr}$) at $h=1$, a delay of **$\Delta z_{\rm EK} = 82 \pm 15$ ($\Delta t = +0.254 \pm 0.042\text{ Myr}$)**.
   - Across the $8\times$ diffusivity sweep and hyperdiffusion check:
     - $\nu=4\times 10^{-3}$ ($128^3$, $\mathrm{HM}_{\rm ret}=0.390$): $\Delta z_{\rm EK} = 52$ ($+0.156\text{ Myr}$),
     - $\nu=2\times 10^{-3}$ ($128^3$, $\mathrm{HM}_{\rm ret}=0.601$): $\Delta z_{\rm EK} = 80$ ($+0.249\text{ Myr}$),
     - $\nu=1\times 10^{-3}$ ($128^3$, $\mathrm{HM}_{\rm ret}=0.765$): $\Delta z_{\rm EK} = 136$ ($+0.478\text{ Myr}$),
     - $\nu=5\times 10^{-4}$ ($192^3$, $\mathrm{HM}_{\rm ret}=0.869$): $\Delta z_{\rm EK} = 131$ ($615 \to 484$, $+0.452\text{ Myr}$),
     - `hyp3_res` ($\nu_3=1\times 10^{-8}\,k^6$, $128^3$, cleanly resolved, $\mathrm{HM}_{\rm ret}=0.956$): $\Delta z_{\rm EK} = 141$ ($644 \to 503$, $+0.453\text{ Myr}$),
     - `hyp3` ($\nu_3=2\times 10^{-9}\,k^6$, $128^3$, $\mathrm{HM}_{\rm ret}=0.983$): $\Delta z_{\rm EK} = 131$ ($623 \to 492$, $+0.436\text{ Myr}$),
     - `sdrag` ($\nu=1\times 10^{-3}$, $128^3$, $\mathrm{HM}_{\rm ret}=0.721$): $\Delta z_{\rm EK} = 193$ ($+0.446\text{ Myr}$).
4. **Post-recombination ($z \approx 400\text{--}600$) dissipative heating is suppressed by helicity across all tested diffusivities, whereas the quantitative suppression, the late-time ($z=100$) heating-rate shift, and the final gas-temperature shift $T_b(h=1)-T_b(h=0)$ at $z=100$ have NOT converged across $\nu=\eta = 4\times 10^{-3} \to 5\times 10^{-4}$ and are strongly affected by pre-recombination resistive energy loss:**
   - **Pre-recombination resistive-loss caveat:** In the ordinary-Laplacian runs, finite resistivity removes **$28.0\%$** ($\nu=\eta=4\times 10^{-3}$), **$15.6\%$** (fiducial $2\times 10^{-3}$; 3-seed mean $15.4\% \pm 0.2\%$, total $E_B$ loss $16.6\%/15.8\%$ for $h=0/1$), **$8.3\%$** ($1\times 10^{-3}$), and **$4.2\%$** ($5\times 10^{-4}$ at $192^3$) of initial magnetic energy by $z=1500$, whereas Trivedi et al. (`arXiv:1805.05315`) report no real baryon heating for $z \gtrsim 1500$. In our 6th-order hyperdiffusion checks, resistive loss by $z=1500$ drops to **$1.38\%$** in cleanly resolved `hyp3_res` ($\nu_3=10^{-8}$, `tail/pk` $\le 0.09$ at all $z$) and **$0.29\%$** in `hyp3` ($\nu_3=2\times 10^{-9}$).
   - **Post-recombination ($z=600$) heating-rate suppression ($h=0 \to 1$):** Across $\nu=\eta = 4, 2, 1, 0.5 \times 10^{-3}$ (seed 42), $10^{11}\,d(Q_{\rm heat}/\rho_\gamma)/d(-\ln(1+z))$ at $z=600$ falls by **$-20\%$** ($3.61 \to 2.90$), **$-31\%$** ($3.59 \to 2.49$; 3-seed mean $-31.3\% \pm 1.0\%$), **$-38\%$** ($2.84 \to 1.75$), and **$-45\%$** ($2.04 \to 1.11$), and by **$-62\%$** ($4.28 \to 1.62$, bump peak $-60\%$) in `hyp3_res` and **$-67\%$** ($3.05 \to 1.02$, bump peak $-63\%$) in `hyp3` (`sdrag`: $-35\%$). The apparent monotonicity (absence of a bump) for $h \ge 0.75$ in `main` ($\nu=2\times 10^{-3}$) is caused by the steep pre-recombination Ohmic baseline masking the weaker helical bump: once $\nu=\eta \le 10^{-3}$ (and in both `hyp3_res` and `hyp3`), a distinct post-recombination heating bump reappears in $h=1$ (`nu1e3`: peak $1.82$ at $z=452$; `nu5e4_N192`: peak $1.42$ at $z=318$ vs $2.99$ at $z=387$ for $h=0$; `hyp3_res`: peak $1.80$ at $z=478$ vs $4.55$ at $z=535$; `hyp3`: peak $1.43$ at $z=384$ vs $3.87$ at $z=468$).
   - **Late-time ($z=100$) heating rate and $T_b(z=100)$ shift do not converge and reverse sign as $\nu=\eta$ is lowered:** Going from $h=0$ to $h=1$ changes the $z=100$ heating rate by **$+39\%$** ($0.60 \to 0.84$), **$+23\%$** ($0.82 \to 1.00$; 3-seed mean $+24.1\% \pm 3.5\%$), **$+3\%$** ($1.02 \to 1.04$), and **$-9\%$** ($1.14 \to 1.04$) across $\nu=\eta = 4, 2, 1, 0.5\times 10^{-3}$ (and **$+4\%$** in `hyp3_res`, crossover $z=108.2$; **$-5\%$** in `hyp3`, crossover $<100$), with the Laplacian crossover redshift dropping monotonically from **$z = 222.1 \to 158.0 \to 105.8 \to <100$**. Correspondingly, the gas-temperature difference $T_b(h=1) - T_b(h=0)$ at $z=100$ reverses sign from **$+0.68\text{ K}$** ($\nu=4\times 10^{-3}$) and **$+0.22\text{ K}$** ($\nu=2\times 10^{-3}$; 3-seed mean $+0.24 \pm 0.08\text{ K}$, non-monotonic $\Delta T_b = 4.48, 4.42, 4.37, 4.47, 4.70\text{ K}$ across $h=0\text{--}1$) to **$-0.69\text{ K}$** ($\nu=1\times 10^{-3}$) and **$-1.39\text{ K}$** ($\nu=5\times 10^{-4}$ at $192^3$; $5.95 \to 4.57\text{ K}$), confirmed as net cooling in both hyperdiffusion runs (**$-0.59\text{ K}$** in `hyp3_res`, **$-1.03\text{ K}$** in `hyp3`). At intermediate redshift $z=400$, $T_b(h=1)-T_b(h=0)$ is consistently negative in every run ($-0.60, -1.25, -1.55, -1.73\text{ K}$ across $\nu=4, 2, 1, 0.5\times 10^{-3}$; $-2.39\text{ K}$ in `hyp3_res`, $-2.51\text{ K}$ in `hyp3`). Turning off heating–recombination coupling (`nocpl`) leaves MHD energies and drag unchanged to $< 0.1\%$ ($\Delta x_e / x_e \approx +4.4\times 10^{-3}$ at $z=100$ for $h=0$, $+3.8\times 10^{-3}$ for $h=1$).
5. **3D constant-drag FSR benchmark check of the known maximally helical $(1/3, 1/3)$ and non-helical $(5/9, 2/9)$ scaling laws:**
   - In the overdamped free-streaming/drag regime ($\gamma \gg k v_A$, $\mathrm{Re}_\alpha \ll 1$), terminal-velocity balance $u \approx v_A^2/(\gamma \xi_M)$ gives $d(v_A^2/2)/dt \approx -v_A^4/(\gamma \epsilon_T^2 \xi_M^2)$.
   - For **maximally helical** fields ($I_M \sim v_A^2 \xi_M = \text{const}$), **Banerjee & Jedamzik (2004, *Phys. Rev. D* 70, 123003, `arXiv:astro-ph/0410032`, Sec. III.2, Eqs. 18–19; Figs. 10–11)** derived the decay law
     $$v_A(t) \propto (t_0 + t)^{-1/6}, \qquad \xi_M(t) \propto (t_0 + t)^{1/3}, \qquad E_B(t) \propto (t_0 + t)^{-1/3}$$
     and compared it with 3D MHD simulations; for **non-helical** fields with Hosking conservation ($I_H \sim v_A^4 \xi_M^5 = \text{const}$), Schiff & Brandenburg (`arXiv:2612.39678`, Eq. 23 & App. A.2) give $v_A \propto (t_0+t)^{-5/18}$, $\xi_M \propto (t_0+t)^{2/9}$, $E_B \propto (t_0+t)^{-5/9}$.
   - Both regimes share $v_A/\xi_M \propto (t_0+t)^{-1/2}$, so $\tau_\alpha(t) = \gamma \xi_M^2 / v_A^2$ grows linearly with $t$ and determines the proper-time offset $t_0$ directly without fitting the energy exponent.
   - As a verification check of these known scaling laws in our solver, dedicated $128^3$ constant-drag runs (`tva2_h000`, `tva2_h100`; $\gamma=60$, $b_{\rm rms0}=2.0$, $k_p=10$, $\nu=\eta=5\times 10^{-5}$, $\mathrm{Re}_\alpha \le 0.04$, $t_{\rm end}=6.0$) yield:
     - `tva2_h100` ($h=1$, $t/\tau_\alpha = 10.4$, $H_M$ retention **$0.964$**): using the zero-free-parameter $\tau_\alpha$-offset ($t_{0,\tau_\alpha}=3.79$), $p_E = \mathbf{0.348}$ (within $+4.4\%$ of the known Banerjee & Jedamzik 2004 value $1/3 = 0.333$) and $q = \mathbf{0.324}$ (within $-2.8\%$ of $1/3$).
     - `tva2_h000` ($h=0$, $t/\tau_\alpha = 7.0$, $I_H$ retention $0.832$): separate offset fits give $p_E = \mathbf{0.530}$ (known $5/9 = 0.556$, $-4.7\%$) and $q = \mathbf{0.213}$ (known $2/9 = 0.222$, $-4.1\%$), with single-offset departure attributable to $I_H$ drift (see Sec. 3.5).

---

## 2. Equations, Units, and Numerical Method

### 2.1 Super-comoving MHD System
Following `arXiv:2312.11448` Eqs. (9)–(13) (matching `arXiv:1805.05315` Sec. 4.1.2–4.1.3), define $d\tilde{t} = a^{-3/2} dt$, $\tilde{\mathbf{v}} = a^{1/2}\mathbf{v}$, $\tilde{\mathbf{B}} = a^2\mathbf{B}$, $\tilde{\rho}_b = a^3\rho_b = \rho_{b0}$, $\tilde{\alpha} = a^{3/2}\alpha$, $\tilde{H} = a^{3/2}H$, and dimensionless super-comoving time $d\tau = H_m\,d\tilde{t}$ with $H_m = H_0\sqrt{\Omega_m} = 1.2229\times 10^{-18}\text{ s}^{-1}$. In a periodic box of comoving side $L_{\rm com} = 2\pi L_0$ and velocity unit $u_0 = L_0 H_m$, the incompressible equations in Alfvén units ($\mathbf{b} = \tilde{\mathbf{B}}/(u_0\sqrt{4\pi\rho_{b0}})$) are:
$$\frac{\partial \mathbf{u}}{\partial \tau} + \mathbf{P}\big[(\mathbf{u}\cdot\nabla)\mathbf{u} - (\mathbf{b}\cdot\nabla)\mathbf{b}\big] + \gamma(\tau)\mathbf{u} = -\nu_p (-\nabla^2)^p\mathbf{u}, \qquad \frac{\partial \mathbf{b}}{\partial \tau} = \nabla\times(\mathbf{u}\times\mathbf{b}) - \eta_p (-\nabla^2)^p\mathbf{b},$$
with $p=1$ (ordinary Laplacian $\nu\nabla^2$, $\eta\nabla^2$) for all production runs and $p=3$ (6th-order hyperdiffusion $\nu_3 k^6$, $\eta_3 k^6$, analogous to the hyperdiffusive dissipation operator in `arXiv:1805.05315`) for the diagnostic check `hyp3`. Here $\nabla\cdot\mathbf{u} = \nabla\cdot\mathbf{b} = 0$, $\hat{P}_{ij} = \delta_{ij} - k_i k_j/k^2$, and the dimensionless total drag is
$$\gamma(\tau) = \tilde{\alpha}_{\rm dim}(z) + \frac{1}{2}\frac{H(z)}{H_m a^{-3/2}}, \qquad \tilde{\alpha}_{\rm dim}(z) = \frac{4(1-Y_p)\sigma_T \rho_{\gamma 0}}{3 m_p c H_m}\,x_e(z)(1+z)^{5/2} = 4.5893\times 10^{-6}\,x_e(z)(1+z)^{5/2},$$
agreeing with `1805.05315` Eq. (33) ($4.6\times 10^{-6}$) to $0.2\%$. Across $z = 3000 \to 100$, $\tau_{\rm tot} = 3.0653$ ($\Delta\tilde{t} = 2.5065\times 10^{18}\text{ s}$).

### 2.2 Exact Energy, Helicity, and Heating Ledgers
With $\tilde{E}_K = \frac{1}{2}\langle|\mathbf{u}|^2\rangle$, $\tilde{E}_B = \frac{1}{2}\langle|\mathbf{b}|^2\rangle$, $\tilde{\epsilon}_\nu = \nu_p\sum_{\mathbf{k}} w_{\mathbf{k}} k^{2p}|\hat{\mathbf{u}}|^2$ ($\nu\langle|\nabla\times\mathbf{u}|^2\rangle$ for $p=1$), $\tilde{\epsilon}_\eta = \eta_p\sum_{\mathbf{k}} w_{\mathbf{k}} k^{2p}|\hat{\mathbf{b}}|^2$ ($\eta\langle|\nabla\times\mathbf{b}|^2\rangle$ for $p=1$), and Coulomb-gauge helicity $\tilde{H}_M = \langle\mathbf{a}\cdot\mathbf{b}\rangle$:
$$\frac{d(\tilde{E}_K + \tilde{E}_B)}{d\tau} = -\underbrace{\tilde{H}_{\rm ratio}\tilde{E}_K}_{\text{Hubble redshift}} - \underbrace{2\tilde{\alpha}_{\rm dim}\tilde{E}_K}_{\text{Compton drag}} - \underbrace{(\tilde{\epsilon}_\nu + \tilde{\epsilon}_\eta)}_{\text{baryon heat}}, \qquad \frac{d\tilde{H}_M}{d\tau} = -2\eta_p\sum_{\mathbf{k}} w_{\mathbf{k}} k^{2p-2}\operatorname{Re}(\hat{\mathbf{j}}\cdot\hat{\mathbf{b}}^*).$$
Converting to physical volumetric heating rate ($\Gamma_{\rm phys} = a^{-11/2}\rho_{b0} u_0^2 H_m (\tilde{\epsilon}_\nu + \tilde{\epsilon}_\eta)$) gives the photon-normalized heating rate (matching `1805.05315` Eqs. 38–39):
$$\frac{d(Q_{\rm heat}/\rho_\gamma)}{d(-\ln(1+z))} = \frac{\rho_{b0}}{\rho_{\gamma 0}}\,u_0^2\,\frac{\tilde{\epsilon}_\nu + \tilde{\epsilon}_\eta}{\tilde{H}_{\rm ratio}(z)}.$$
The coupled recombination ODE (`recomb.py`) uses the Pequignot et al. (1991) Case B rate with Recfast fudge factor $F=1.14$, Peebles $C$-factor, He I Saha ionization, and an exact linear-$T_\gamma(t)$ semi-implicit Compton-cooling update (`Tb/Tg = 1.000000` at $z=3000$, `0.999989` at $z=1100$, `0.606993` at $z=100$; $x_e(1100)=0.1476$, $x_e(100)=2.676\times 10^{-4}$).

### 2.3 Solver Implementation & Unit Tests (`test_mhd.py`)
`mhd_core.c` solves the 2/3-dealiased ($|k|<N/3$) rotational form in IEEE 754 `float64` using OpenMP and runtime-loaded `libfftw3_omp.so.3` (no `fftw3.h` required), with **ETD-RK2** time integration using exact $\phi_1, \phi_2$ functions (stable and TVA-exact even for $\gamma\Delta\tau \gg 1$). Initial fields (`mhd_solver.py`) use exact helical eigenmodes $i\hat{\mathbf{k}}\times\mathbf{h}_\pm = \pm \mathbf{h}_\pm$ with shared random phases across $h \in [0, 1]$ and exact Hermitian projection. For `gauss` runs, $E(k) \propto (k/k_p)^\alpha \exp[-\frac{\alpha}{2}((k/k_p)^2-1)]$ peaks exactly at $k=k_p$; for `batch`, $E(k) \propto (k/k_p)^4/[1+(k/k_p)^{4+5/3}]$.

Verification tests (all passing):
- **Beltrami ABC decay** ($p=1$, $\mathbf{j}\times\mathbf{b}=0$, $\eta=0.05$, $\gamma=2$, $t=2$): $E_K=1.68\times 10^{-34}$, $|\Delta E_B|/E_B = 6.96\times 10^{-15}$, $|\Delta H_M|/|H_M| = 6.96\times 10^{-15}$, $|\nabla\cdot\mathbf{b}|_{\max} = 6.69\times 10^{-33}$.
- **6th-order hyperdiffusion Beltrami & ledger** ($p=3$, $k_0=2$, $\eta_3=10^{-3}$, $t=1$): $E_K = 3.63\times 10^{-33}$, $|\Delta E_B|/E_B = 8.88\times 10^{-15}$, $|\Delta H_M|/|H_M| = 8.88\times 10^{-15}$; 3D turbulent ledger ($\nu_3=\eta_3=10^{-6}$, $\gamma=1$): `res_E` $= 6.40\times 10^{-8}$, `res_H` $= 1.17\times 10^{-9}$.
- **Stiff drag decay** ($\gamma=50$, $\nu=0.02$, $t=0.1$): $|\Delta E_K|/E_K = 3.55\times 10^{-16}$.
- **Stiff TVA limit** ($\gamma\Delta\tau = 20$, $u_0=0$): $|E_K - E_{K,\rm TVA}|/E_{K,\rm TVA} = 4.12\times 10^{-9}$.
- **Ideal conservation** ($\nu=\eta=\gamma=0$, $t=0.5$): $\Delta E/E_0 = 5.64\times 10^{-8}$ ($\Delta t=0.005$) $\to 7.05\times 10^{-9}$ ($\Delta t=0.0025$, **ratio 8.0**); $\Delta H_M/H_0 = 1.40\times 10^{-8} \to 1.75\times 10^{-9}$ (ratio 8.0).
- **Viscous+resistive+drag ledger** ($\nu=\eta=0.01, \gamma=1$): energy residual $8.37\times 10^{-8}$, helicity residual $1.64\times 10^{-9}$.
- **Divergence-free across all `main` runs:** $\max|\nabla\cdot\mathbf{u}| = 5.96\times 10^{-17}$, $\max|\nabla\cdot\mathbf{b}| = 2.76\times 10^{-16}$.

---

## 3. Production Results Tables

### 3.1 Helicity Sweep (`main`, $N=128^3$, $L=32\text{ kpc}$, $B_0=0.04\text{ nG}$, $k_p=8$, $\nu=\eta=2\times 10^{-3}$, seed 42)

| Run | $h$ | $E_{Bf}/E_{B0}$ | $k_{I0}\!\to\!k_{If}$ | $\xi_M/\xi_{M0}$ | $f_{\rm heat}$ | $f_{\rm drag}$ | $f_{\rm hub}$ | $H_M$ ret. | $z_{\rm pk,turb}$ | $z_{\rm EK}$ ($t_{\rm EK}$ Myr) | $(E_K/E_B)_{\max}$ | $10^{11}dQ/\rho_\gamma$ ($z$=600/100) | $\Delta T_b$ (K) | `dk600` (pk/tail) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `main_h000` | 0.00 | 0.122 | 7.55$\to$5.48 | 1.38 | 0.597 | 0.093 | 0.165 | 0.000 | 516 | 610 (0.97) | 0.366 | 3.59 / 0.82 | 4.48 | 9 / 0.12 |
| `main_h025` | 0.25 | 0.142 | 7.56$\to$5.25 | 1.44 | 0.590 | 0.088 | 0.156 | 0.552 | 531 | 622 (0.94) | — | 3.51 / 0.81 | 4.42 | 9 / 0.11 |
| `main_h050` | 0.50 | 0.200 | 7.57$\to$4.86 | 1.56 | 0.571 | 0.075 | 0.133 | 0.570 | 543 | 640 (0.90) | — | 3.27 / 0.84 | 4.37 | 9 / 0.08 |
| `main_h075` | 0.75 | 0.275 | 7.59$\to$4.55 | 1.67 | 0.548 | 0.053 | 0.103 | 0.586 | mono* | 632 (0.92) | — | 2.91 / 0.90 | 4.47 | 9 / 0.06 |
| `main_h100` | 1.00 | 0.356 | 7.60$\to$4.34 | 1.75 | 0.526 | 0.024 | 0.074 | 0.601 | mono* | 529 (1.22) | 0.082 | 2.49 / 1.00 | 4.70 | 7 / 0.03 |

*(All `main` runs: `resE` $= 2.8\times 10^{-4}\text{--}1.1\times 10^{-3}$, $\max v_{\rm rms}/c_{s,\rm neut} = 0.19\text{--}0.33$, $\mathrm{Lu}(z=1000) = 338\text{--}349$, $\mathrm{Re}_{\max} = 107\text{--}156$, pre-recombination resistive loss $Q_\eta(1500)/E_{B0} = 0.156\text{--}0.157$. \*Note: "mono" at $\nu=2\times 10^{-3}$ reflects the steep pre-recombination Ohmic baseline masking the weaker helical bump; see Sec. 3.2.)*

**3-seed sample variance (`seed = 42, 101, 202`, mean $\pm$ sample std, $\nu=\eta=2\times 10^{-3}$):**
- $h=0$: $E_{Bf}/E_{B0} = 0.1228 \pm 0.0024$, $f_{\rm heat} = 0.5961 \pm 0.0023$, $Q_\eta(1500)/E_{B0} = 0.1541 \pm 0.0016$, $f_{\rm drag} = 0.0910 \pm 0.0017$, $f_{\rm hub} = 0.1662 \pm 0.0016$, $z_{\rm EK} = 611.8 \pm 13.0$ ($0.966 \pm 0.033\text{ Myr}$), $\Delta T_b = 4.55 \pm 0.06\text{ K}$, $10^{11}dQ_{600} = 3.58 \pm 0.02$, $10^{11}dQ_{100} = 0.83 \pm 0.01$.
- $h=1$: $E_{Bf}/E_{B0} = 0.3626 \pm 0.0066$, $f_{\rm heat} = 0.5216 \pm 0.0036$, $Q_\eta(1500)/E_{B0} = 0.1546 \pm 0.0022$, $f_{\rm drag} = 0.0234 \pm 0.0007$, $f_{\rm hub} = 0.0719 \pm 0.0024$, $H_M$ ret. $= 0.6014 \pm 0.0040$, $z_{\rm EK} = 529.7 \pm 7.0$ ($1.220 \pm 0.026\text{ Myr}$), $\Delta T_b = 4.79 \pm 0.12\text{ K}$, $10^{11}dQ_{600} = 2.46 \pm 0.03$, $10^{11}dQ_{100} = 1.03 \pm 0.04$.

### 3.2 Diffusivity Sensitivity ($8\times$ Laplacian Sweep), Pre-Recombination Resistive Loss, and Hyperdiffusion Check ($L=32\text{ kpc}$, $B_0=0.04\text{ nG}$, $k_p=8$, seed 42)

| Pair | Operator & $\nu=\eta$ | $N$ | $Q_\eta(1500)/E_{B0}$ ($h$=0/1) | $H_M$ ret. | $f_{\rm drag}$ ratio | $E_{Bf}$ ratio | $\Delta z_{\rm EK}$ | $\Delta dQ_{600}$ | $\Delta dQ_{100}$ | $z_{\rm cross}$ | $T_b(h=1)-T_b(h=0)$ ($z$=400 / 100) | $h=1$ bump? |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `nu4e3` | $\nabla^2$, $4\times 10^{-3}$ | 128 | 0.280 / 0.282 | 0.390 | **0.255** | **2.77$\times$** | +52 | **$-19.7\%$** | **$+38.8\%$** | 222.1 | $-0.60\text{ K}$ / **$+0.68\text{ K}$** | masked |
| `main` | $\nabla^2$, $2\times 10^{-3}$ | 128 | 0.156 / 0.157 | 0.601 | **0.257** | **2.93$\times$** | +80 | **$-30.6\%$** | **$+22.8\%$** | 158.0 | $-1.25\text{ K}$ / **$+0.22\text{ K}$** | masked |
| `conv_N192` | $\nabla^2$, $2\times 10^{-3}$ | 192 | 0.155 / 0.155 | 0.597 | **0.250** | **2.98$\times$** | +81 | **$-31.1\%$** | **$+25.2\%$** | 166.5 | $-1.31\text{ K}$ / **$+0.34\text{ K}$** | masked |
| `nu1e3` | $\nabla^2$, $1\times 10^{-3}$ | 128 | 0.083 / 0.083 | 0.765 | **0.257** | **2.83$\times$** | +136 | **$-38.3\%$** | **$+2.6\%$** | 105.8 | $-1.55\text{ K}$ / **$-0.69\text{ K}$** | yes ($z=452$) |
| `nu5e4_N192` | $\nabla^2$, $5\times 10^{-4}$ | 192 | **0.042 / 0.042** | **0.869** | **0.252** | **2.67$\times$** | +131 | **$-45.4\%$** | **$-8.8\%$** | $<100$ | $-1.73\text{ K}$ / **$-1.39\text{ K}$** | yes ($z=318$) |
| `hyp3_res` | $(-\nabla^2)^3$, $1\times 10^{-8}$ | 128 | **0.014 / 0.014** | **0.956** | **0.255** | **2.98$\times$** | +141 | **$-62.2\%$** | **$+3.7\%$** | 108.2 | $-2.39\text{ K}$ / **$-0.59\text{ K}$** | yes ($z=478$) |
| `hyp3` | $(-\nabla^2)^3$, $2\times 10^{-9}$ | 128 | **0.0029 / 0.0029** | **0.983** | **0.258** | **2.76$\times$** | +131 | **$-66.7\%$** | **$-5.0\%$** | $<100$ | $-2.51\text{ K}$ / **$-1.03\text{ K}$** | yes ($z=384$) |

This table cleanly separates **diffusivity-invariant** from **diffusivity-sensitive** outcomes:
- **Invariant:** Across an $8\times$ ordinary-Laplacian diffusivity span ($\mathrm{Lu}(z=1000) \approx 160 \to 1485$) and into 6th-order hyperdiffusion (`hyp3`), $f_{\rm drag}(1)/f_{\rm drag}(0) = 0.250\text{--}0.258$ and $E_B(100)/E_B(3000)$ boost $= 2.67\text{--}2.98\times$ are practically unchanged, while $\Delta z_{\rm EK}$ grows from $+52$ to $+136$ and plateaus at $+131$ for $\nu = 5\times 10^{-4}$ ($H_M$ ret. $= 0.869$) and `hyp3` ($H_M$ ret. $= 0.983$).
- **Not converged with $\nu=\eta$:** Decomposing $dQ_{\rm heat} = dQ_\nu + dQ_\eta$ at $z=600$ shows that viscous heating is suppressed consistently by $-73.9\%, -73.5\%, -73.1\%, -74.5\%$ across $\nu=4, 2, 1, 0.5\times 10^{-3}$ ($-73.3\%$ in `hyp3`), whereas resistive heating shifts monotonically from $+8.1\% \to -6.4\% \to -17.5\% \to -28.1\%$ ($-62.0\%$ in `hyp3`) because higher $\eta$ produces a large laminar Ohmic baseline $\propto \eta k_I^2 E_B$ that disproportionately boosts the higher-$E_B$ helical field. The same finite-$\eta$ baseline artificially elevates $h=1$ heating at $z=100$ and raises the crossover redshift from $<100$ (`nu5e4_N192`, `hyp3`) and $105.8$ (`nu1e3`) up to $158.0$ (`main`) and $222.1$ (`nu4e3`), flipping $T_b(h=1) - T_b(h=0)$ at $z=100$ from net cooling ($-1.39\text{ K}$ in `nu5e4_N192`, $-1.03\text{ K}$ in `hyp3`, $-0.69\text{ K}$ in `nu1e3`) to net warming ($+0.22\text{ K}$ in `main`, $+0.68\text{ K}$ in `nu4e3`). *(Resolution caveats: at $z=600$, `nu5e4_N192` has `dk600` pk/tail $= 9/0.28$ for $h=0$ and $8/0.06$ for $h=1$, whereas at $z=400$ `nu5e4_N192_h000` hits `63/1.00` — similar to `nu1e3_h000` hitting `42/0.93` at $z=400$. In the hyperdiffusion pair, `hyp3_res` ($\nu_3=10^{-8}$) is cleanly rolled off at every redshift ($k_{\rm pk}=25\text{--}26$, `tail/pk` $= 0.08\text{--}0.09$ at $z=600$, $\le 0.07$ for $z \le 400$), confirming that the deep $z=600$ suppression ($-62\%$ vs $-67\%$), near-zero $z=100$ shift ($+4\%$ vs $-5\%$), delayed $h=1$ bump, and net cooling at $z=100$ ($-0.59$ vs $-1.03\text{ K}$) are not artifacts of `hyp3`'s UV pile-up (`tail/pk` $=0.98$ at $z=600$). Fully resolved $\nu \le 5\times 10^{-4}$ Laplacian DNS across all $z$ will require $N \ge 256^3\text{--}384^3$.)*

### 3.3 Robustness Across Spectra, Coupling, and Drag Strength ($N=128^3$)

| Pair | Spec / Params | $h=0 \to 1$: $E_{Bf}/E_{B0}$ (ratio) | $f_{\rm drag}$ (ratio) | $f_{\rm heat}$ ($f_{\rm pre1k}$) | $H_M$ ret. | $\Delta z_{\rm EK}$ ($\Delta t$ Myr) | $\Delta dQ_{600}$ / $\Delta dQ_{100}$ | $\Delta T_b$ (K) | `dk600` pk/tail ($h$=0,1) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `saff` | $k^2$ Gauss | 0.132$\to$0.328 (2.49$\times$) | 0.095$\to$0.033 (0.348) | 0.588$\to$0.533 | 0.639 | +66 (+0.192) | $-26\%$ / $+14\%$ | 3.99$\to$4.00 | 9/0.16, 9/0.06 |
| `batch` | $k^4/(1+(k/k_p)^{17/3})$ | 0.053$\to$0.165 (3.12$\times$) | 0.077$\to$0.028 (0.362) | 0.779$\to$0.763 | 0.373 | +32 (+0.081) | $-22\%$ / $+48\%$ | 2.29$\to$2.89 | 9/0.18, 9/0.05 |
| `nocpl` | unheated $x_e, T_b$ | 0.121$\to$0.356 (2.93$\times$) | 0.093$\to$0.024 (0.257) | 0.597$\to$0.525 | 0.601 | +80 (+0.249) | $-31\%$ / $+23\%$ | 0.00$\to$0.00 | 9/0.12, 7/0.04 |
| `sdrag` | $L=16,k_p=10,\nu=10^{-3}$ | 0.075$\to$0.323 (4.29$\times$) | 0.276$\to$0.076 (0.277) | 0.499$\to$0.468 (0.178) | 0.721 | +193 (+0.446) | $-35\%$ / $+76\%$ | 2.95$\to$4.44 | 42/0.94, 7/0.54 |

*(Caution on `sdrag`: `sdrag_h000` hits `dk600 = 42/0.94` so it is mildly underresolved, and $Q_\eta(1500)/E_{B0} = 0.121/0.123$; it is included to probe the stronger-drag regime where $\approx 2.2\text{--}2.4$ Alfvén turnover times elapse over $z=1000\to 100$ vs $1.0\text{--}1.3$ in `main`, allowing $h=1$ heating to overtake $h=0$ earlier at $z=298.7$.)*

### 3.4 Convergence Table (Grid, Time Step, Start Redshift, Box Size at Fixed $\nu=\eta=2\times 10^{-3}$)

| Axis | Run | $N$ | $h$ | $E_{Bf}/E_{B0}$ | $f_{\rm heat}$ | $f_{\rm drag}$ | $f_{\rm hub}$ | $H_M$ ret. | $z_{\rm EK}$ | `resE` | `dk600` pk/tail |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Grid | `conv_N64_h000` | 64 | 0 | 0.127 | 0.564 | 0.091 | 0.188 | 0.000 | 600 | 1.1e-3 | 9 / 0.80 |
| Grid | `main_h000` | 128 | 0 | **0.122** | **0.597** | **0.093** | **0.165** | 0.000 | **610** | 1.1e-3 | 9 / 0.12 |
| Grid | `conv_N192_h000` | **192** | 0 | **0.120** | **0.601** | **0.092** | **0.164** | 0.000 | **615** | 1.1e-3 | **8 / 0.02** |
| Grid | `conv_N64_h100` | 64 | 1 | 0.359 | 0.505 | 0.024 | 0.085 | 0.605 | 468 | 2.9e-4 | 7 / 0.21 |
| Grid | `main_h100` | 128 | 1 | **0.356** | **0.526** | **0.024** | **0.074** | **0.601** | **529** | 2.8e-4 | 7 / 0.03 |
| Grid | `conv_N192_h100` | **192** | 1 | **0.358** | **0.528** | **0.023** | **0.070** | **0.597** | **534** | 2.6e-4 | **7 / 0.01** |
| $\Delta t$ | `cfl_h000` ($\times 0.5$) | 128 | 0 | 0.121 | 0.597 | 0.094 | 0.164 | 0.000 | 624 | **3.5e-4** | 9 / 0.12 |
| $\Delta t$ | `cfl_h100` ($\times 0.5$) | 128 | 1 | 0.356 | 0.525 | 0.024 | 0.074 | 0.601 | 526 | **8.6e-5** | 7 / 0.03 |
| $z_{\rm ini}$ | `z4500_h000` | 128 | 0 | 0.118 | 0.624 | 0.080 | 0.155 | 0.000 | 600 | 9.9e-4 | 9 / 0.09 |
| $z_{\rm ini}$ | `z4500_h100` | 128 | 1 | 0.335 | 0.558 | 0.021 | 0.067 | 0.565 | 527 | 2.4e-4 | 7 / 0.03 |
| Box | `box12m_h000` ($1.5L$) | 128 | 0 | **0.120** | **0.588** | **0.093** | **0.174** | 0.000 | **600** | 1.1e-3 | 12 / 0.46 |
| Box | `box12m_h100` ($1.5L$) | 128 | 1 | **0.358** | **0.520** | **0.023** | **0.076** | **0.599** | **522** | 2.6e-4 | 11 / 0.11 |

- **Grid convergence ($128^3 \to 192^3$, fixed $\nu=\eta=2\times 10^{-3}$):** all global energy fractions agree to $\le 0.004$ ($0.6\%$); $z_{\rm pk,turb}$ ($h=0$) moves $516 \to 513$; $z_{\rm EK}$ moves $610 \to 615$ ($h=0$) and $529 \to 534$ ($h=1$); dissipation tail drops to **0.02× and 0.01× of peak** at $N=192^3$.
- **Box-size convergence (`box12m`: $L=48\text{ kpc}, k_p=12, \nu_{\rm code}=2\times 10^{-3}/1.5^2 = 8.89\times 10^{-4}$ matching physical $\ell_B=4\text{ kpc}$ and $\tilde{\nu}_{\rm phys}$):** $E_{Bf}/E_{B0}$, $f_{\rm drag}$, $H_M$ ret., and $k_I(100)\times(32/48)$ ($5.61$ vs $5.48$; $4.36$ vs $4.34$) all agree to $\le 0.009$.
- **Time-step convergence:** halving CFL ($0.30\to 0.15$) and $\Delta\tau_{\max}$ ($0.015\to 0.0075$) changes all energy fractions by $\le 0.001$ and lowers `resE` by $3.1\text{--}3.3\times$.
- **Starting redshift ($z_{\rm start}=3000\to 4500$):** ratios stay invariant ($E_{Bf}(1)/E_{Bf}(0): 2.93\to 2.84$, $f_{\rm drag}(1)/f_{\rm drag}(0): 0.257\to 0.256$), while extra pre-recombination Ohmic decay raises $f_{\rm heat}$ by $+0.027\text{--}0.032$.

### 3.5 Dedicated 3D FSR Constant-Drag TVA Check (`tva2`, $N=128^3$, $\gamma=60$, $k_p=10$, $b_{\rm rms0}=2.0$, $\nu=\eta=5\times 10^{-5}$, $t_{\rm end}=6.0$)

| Run | $t/\tau_\alpha$ | $\mathrm{Re}_{\alpha,\max}$ | $E_B/E_{B0}$ | $H_M$ ret. | $I_H$ ret. | $f_{\rm drag}$ | $f_{\rm heat}$ | $p_E$ (off / raw / $t_{0,\tau_\alpha}$) | $q$ (off / raw / $t_{0,\tau_\alpha}$) | Known law $(p_E, q)$ | `resE` / `resH` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `tva2_h000` | 7.0 | 0.04 | 0.266 | 0.000 | 0.832 | 0.691 | 0.042 | **0.530** / 0.381 / 0.752 | **0.213** / 0.062 / 0.124 | (5/9, 2/9) [SB26] | 5.8e-4 / 4.5e-8 |
| `tva2_h100` | 10.4 | 0.02 | 0.658 | **0.964** | 0.921 | 0.294 | 0.048 | 0.505 / 0.167 / **0.348** | 0.389 / 0.155 / **0.324** | (1/3, 1/3) [BJ04] | 7.5e-5 / 1.4e-6 |

*(Benchmark attribution & note: `tva2_h100` provides a clean single-offset solver check of the known Banerjee & Jedamzik (2004, `arXiv:astro-ph/0410032`, Sec. III.2, Eqs. 18–19; Figs. 10–11) maximally helical drag-regime law $(p_E, q) = (1/3, 1/3)$, recovering $(0.348, 0.324)$ at the zero-free-parameter $\tau_\alpha$-offset $t_{0,\tau_\alpha}=3.79$ with $H_M$ retention $0.964$, stable across fit windows. For `tva2_h000`, `pE_off=0.530` and `q_off=0.213` use two separate fitted offsets $t_{0,E}=1.32$ and $t_{0,\xi}=8.34$ ($6.3\times$ apart); using a single common $t_0$ yields $(0.517, 0.081)$ at $t_0=1.19$ or $(0.752, 0.124)$ at $t_{0,\tau_\alpha}=3.35$ because $I_H$ drifts down to $0.832$ over $t\in[0,6]$, consistent with the $t^{-0.3}$ $I_H$ drift reported in Schiff & Brandenburg `2612.39678` App. A.2 Run E.)*

---

## 4. Comparison to Closest Prior Literature & Weakest Step

Key prior works:
- **Banerjee & Jedamzik (2004)**, *Phys. Rev. D* **70**, 123003, [`arXiv:astro-ph/0410032`](https://arxiv.org/abs/astro-ph/0410032) (Sec. III.2, Eqs. 18–19; Figs. 10–11): derived the maximally helical $\mathrm{Re} \ll 1$ drag-regime decay laws $E \propto t^{-1/3}$ and $L \propto t^{1/3}$ and compared them against 3D MHD simulations; did not compute the cosmological recombination drag-to-turbulence transition or baryon heating history $d(Q_{\rm heat}/\rho_\gamma)/d(-\ln(1+z))$ and $T_b(z)$ across $3000 \ge z \ge 100$. Our `tva2_h100` run serves as a numerical check of their Eqs. (18)–(19) in our solver.
- **Trivedi, Reppin, Chluba & Banerjee (2018)**, [`arXiv:1805.05315`](https://arxiv.org/html/1805.05315) (Sec. 4.1, 6, 7, App. B): 3D Pencil Code MHD ($1536^3$, 6th-order hyperviscous/hyperresistive, subsonic $B_0\le 0.04\text{ nG}$) across $z=3000\to 100$; reported no real baryon heating at $z \gtrsim 1500$ and explicitly left magnetic helicity for future work (Sec. 6).
- **Jagannathan, Sharma & Seshadri (2020)**, [`arXiv:2010.08836`](https://arxiv.org/html/2010.08836): 1D semi-analytic post-recombination ambipolar + turbulent decay formula for helical PMFs; no 3D MHD or drag-to-turbulence delay.
- **Jedamzik, Abel & Ali-Haïmoud (2023/2025)**, [`arXiv:2312.11448`](https://arxiv.org/html/2312.11448) & **Jedamzik, Pogosian & Abel (2025)**, [`arXiv:2503.09599`](https://arxiv.org/html/2503.09599): 3D compressible ENZO MHD + local recombination + MC Ly-$\alpha$ mixing restricted to non-helical Batchelor PMFs.
- **Schiff & Brandenburg (2026)**, [`arXiv:2612.39678`](https://arxiv.org/html/2612.39678) (Table 1 & App. A.2): low-$\mathrm{Re}$/FSR inverse cascading with 12 runs in 2D and one 3D non-helical constant-drag run (Run E, $512^3$, $\alpha=10^3$, $\mathrm{Pm}=1$); no 3D helical vs non-helical simulation with cosmological recombination drag $\alpha(z)$ or baryon heating history.

**Weakest step:** Finite ordinary Laplacian diffusivity ($\nu=\eta=5\times 10^{-4}\text{--}4\times 10^{-3}$, $\mathrm{Pm}=1$, $\mathrm{Lu}(z=1000)\approx 160\text{--}1485$) produces unphysical pre-recombination resistive energy loss ($28.0\%, 15.6\%, 8.3\%, 4.2\%$ of $E_B(3000)$ removed by $z=1500$, and $40\%, 23\%, 13\%, 6.6\%$ by $z=1000$, whereas `arXiv:1805.05315` finds no real heating for $z \gtrsim 1500$) and limits helicity retention in `main` to $0.601$ ($0.765$ in `nu1e3`, $0.869$ in `nu5e4_N192`, vs $\approx 1$ in the real primordial plasma). While the drag-loss ratio $f_{\rm drag}(1)/f_{\rm drag}(0) \approx 0.250\text{--}0.258$ and surviving-energy boost $E_{Bf}(1)/E_{Bf}(0) \approx 2.67\text{--}2.98\times$ are invariant across the $8\times$ $\nu$-sweep and into 6th-order hyperdiffusion (`hyp3`), **the dissipative heating-rate shifts and final gas-temperature shift $T_b(h=1)-T_b(h=0)$ at $z=100$ have not converged with $\nu=\eta$**: across $\nu=\eta = 4, 2, 1, 0.5\times 10^{-3}$ (and `hyp3`), the $z=600$ suppression deepens ($-20\%, -31\%, -38\%, -45\%$; $-67\%$ in `hyp3`), the $z=100$ heating shift decreases and reverses sign ($+39\%, +23\%, +3\%, -9\%$; $-5\%$ in `hyp3`), and $T_b(h=1)-T_b(h=0)$ at $z=100$ reverses sign from warming to net cooling ($+0.68, +0.22, -0.69, -1.39\text{ K}$; $-1.03\text{ K}$ in `hyp3`). We therefore report these observed ranges directly rather than claiming converged heating values or a proved bound on the asymptotic $\mathrm{Lu} \to \infty$ limit. In addition, we assume incompressibility ($B_0 \le 0.04\text{ nG}$, $\max M_A \le 0.41$), $\mathrm{Pm}=1$, spatially uniform $T_b/x_e$, no ambipolar diffusion, and peaked initial spectra (not scale-invariant $n_B \approx -2.9$).

## 5. Figures & Reproduction

- [fig1_helicity_sweep.png](fig1_helicity_sweep.png): $E_B(z)$, $E_K(z)$, $\xi_M(z)$, and baryon-heat vs Compton-drag rates across $h=0\to 1$ (fiducial $\nu=\eta=2\times 10^{-3}$).
- [fig2_spectra_and_dissipation.png](fig2_spectra_and_dissipation.png): Time-evolving $E_B(k)$ ($h=0$ vs $h=1$) and $z=600$ dissipation spectrum $k^2 E_B(k)$ showing $64^3\to 128^3\to 192^3$ roll-off.
- [fig3_convergence_and_tva.png](fig3_convergence_and_tva.png): $64^3\to 128^3\to 192^3$ grid convergence (fixed $\nu=\eta=2\times 10^{-3}$) and 3D FSR constant-drag benchmark checking Banerjee & Jedamzik (2004, Eqs. 18–19) and Schiff & Brandenburg (2026, App. A.2).
- [fig4_diffusivity_convergence.png](fig4_diffusivity_convergence.png): Diffusivity-sweep heating histories ($\nu=\eta=4, 2, 1, 0.5\times 10^{-3}$ plus $k^6$ hyperdiffusion `hyp3`) contrasting invariant Compton-drag suppression with non-converged heating-rate and $T_b(z=100)$ shifts.

Exact reproduction commands (from the submission directory):
```bash
gcc -O3 -march=native -fopenmp -shared -fPIC mhd_core.c -ldl -lm -o libmhd_core.so
OMP_NUM_THREADS=2 python3 -u test_mhd.py
OMP_NUM_THREADS=2 python3 -u run_suite.py --stage 1 --threads 2
OMP_NUM_THREADS=2 python3 -u run_suite.py --stage 2 --threads 2
OMP_NUM_THREADS=2 python3 -u run_suite.py --stage 3 --threads 2
python3 -u make_analysis.py
```
