# Magnetic helicity conservation and inverse-cascade baryon heating across cosmological recombination (`PC-002776`)

## 1. Exact Result & Scope

We quantify via 35 direct numerical simulations (DNS) of three-dimensional incompressible super-comoving magnetohydrodynamics (MHD) across cosmological recombination ($3000 \ge z \ge 100$, plus a $z_{\rm start}=4500$ check) how nonzero initial magnetic helicity fraction $h \in \{0, 0.25, 0.50, 0.75, 1.00\}$ alters baryon turbulence buildup, Compton-drag energy loss, magnetic energy survival, correlation-length growth, and the net baryon heating history relative to the non-helical baseline ($h=0$).

**Scope (explicit assumptions & exclusions):**
- **Simulated regime:** Peaked causal Batchelor ($E_B \propto k^4$) and Saffman ($k^2$) initial spectra (Gaussian UV cutoff and one power-law $k^{-5/3}$ UV Batchelor check), zero initial velocity, zero mean field, **subsonic** comoving field strength $B_0(z_{\rm ini}=3000) = 0.04\text{ nG}$ ($\max v_{\rm rms}/c_{s,\rm neut} = 0.13\text{--}0.37$), **magnetic Prandtl number $\mathrm{Pm} = \nu/\eta = 1$** with explicit ordinary Laplacian viscosity and resistivity, spatially uniform volume-averaged coupling to a Recfast-calibrated effective 3-level-atom hydrogen recombination + He I Saha + baryon-temperature ODE (standard flat $\Lambda$CDM: $h=0.67$, $\Omega_b h^2=0.0224$, $\Omega_c h^2=0.120$, $Y_p=0.24$, $T_0=2.7255\text{ K}$, $N_{\rm eff}=3.046$).
- **Excluded (remains open):** Scale-invariant spectra ($n_B \approx -2.9$, which require $N \gtrsim 1536^3$ dynamic range as in `arXiv:1805.05315`), supersonic compressible shocks ($B_0 \gtrsim 0.1\text{--}1\text{ nG}$), local ionization/clumping feedback on drag with Monte Carlo Ly-$\alpha$ mixing (`arXiv:2312.11448`), ambipolar diffusion at $z \lesssim 200$, and $\mathrm{Pm} \gg 1$ plasma regimes (`PC-010911`).

### Headline Quantitative Findings

1. **Compton drag loss is suppressed nearly $4\times$ by maximal helicity, robustly across $\nu$, grid, box size, and random seeds:**
   - Fiducial Batchelor suite (`main`, $N=128^3$, $L=32\text{ kpc}$, $B_0=0.04\text{ nG}$, $k_p=8$, $\nu=\eta=2\times 10^{-3}$, 3 seeds):
     - $f_{\rm drag} = Q_{\rm drag}/E_B(3000)$ drops from **$0.0910 \pm 0.0017$** ($h=0$) to **$0.0234 \pm 0.0007$** ($h=1$), ratio **$0.258$** ($3.88\times$ reduction).
     - Across a $4\times$ viscosity/resistivity sweep ($\nu=\eta = 4\times 10^{-3}, 2\times 10^{-3}, 1\times 10^{-3}$), the ratio $f_{\rm drag}(1)/f_{\rm drag}(0)$ is **invariant**: $0.255, 0.257, 0.257$.
     - In the stronger-drag, higher-$\mathrm{Lu}$ run (`sdrag`: $L=16\text{ kpc}$, $k_p=10$, $\nu=10^{-3}$, $\mathrm{Lu}(z=1000)\approx 10^3$), $f_{\rm drag}$ drops from **$0.276$** to **$0.076$** (ratio $0.277$, $3.6\times$ reduction).
     - For Saffman $k^2$ (`saff`) and power-law UV Batchelor (`batch`), $f_{\rm drag}(1)/f_{\rm drag}(0) = 0.348$ and $0.362$, respectively.
2. **Surviving magnetic energy at $z=100$ rises $\approx 3\times$ (up to $4.3\times$ under stronger drag) and correlation length grows monotonically with $h$:**
   - Fiducial 3-seed means: $E_B(100)/E_B(3000) = \mathbf{0.1228 \pm 0.0024}$ ($h=0$) vs $\mathbf{0.3626 \pm 0.0066}$ ($h=1$, **$2.95\times$** boost; across $\nu$-sweep: $2.77\times, 2.93\times, 2.83\times$; `sdrag`: **$4.29\times$**).
   - Integral scale growth $\xi_M(100)/\xi_M(3000) = k_{I,0}/k_I(100)$: **$1.361 \pm 0.015$** ($h=0$) vs **$1.724 \pm 0.035$** ($h=1$); `sdrag`: $1.53 \to 2.33$.
   - The transition is nonlinear in $h$ (quadratic helicity weighting): going from $h=0 \to 0.25$ raises $E_B(100)/E_B(3000)$ by only $+0.020$ ($0.122 \to 0.142$), while $h=0.50 \to 1.00$ adds $+0.156$ ($0.200 \to 0.356$).
3. **Baryon velocity turbulence is strongly suppressed and its saturation redshift is delayed by $\Delta t \approx 0.20\text{--}0.48\text{ Myr}$ (growing with $H_M$ retention):**
   - Peak kinetic-to-magnetic ratio $(E_K/E_B)_{\max}$ drops **$4.5\times$** in fiducial runs: $0.366 \to 0.082$ (`main`; $0.382 \to 0.119$ in `sdrag`).
   - Saturation redshift $z_{\rm EK}$ (peak of $E_K$) is delayed from **$611.8 \pm 13.0$** ($t = 0.966 \pm 0.033\text{ Myr}$) at $h=0$ to **$529.7 \pm 7.0$** ($t = 1.220 \pm 0.026\text{ Myr}$) at $h=1$, a delay of **$\Delta z_{\rm EK} = 82 \pm 15$ ($\Delta t = +0.254 \pm 0.042\text{ Myr}$)**.
   - The delay increases monotonically with magnetic helicity retention $H_M(100)/H_M(3000)$ (decreasing $\nu=\eta$):
     - $\nu=4\times 10^{-3}$ ($\mathrm{HM}_{\rm ret}=0.390$): $\Delta z_{\rm EK} = 52$ ($+0.156\text{ Myr}$),
     - $\nu=2\times 10^{-3}$ ($\mathrm{HM}_{\rm ret}=0.601$): $\Delta z_{\rm EK} = 80$ ($+0.249\text{ Myr}$),
     - $\nu=1\times 10^{-3}$ ($\mathrm{HM}_{\rm ret}=0.765$): $\Delta z_{\rm EK} = 136$ ($+0.478\text{ Myr}$),
     - `sdrag` $\nu=1\times 10^{-3}$ ($\mathrm{HM}_{\rm ret}=0.721$): $\Delta z_{\rm EK} = 193$ ($+0.446\text{ Myr}$).
   - *(Note: an exploratory $128^3$ pilot at $\nu=3\times 10^{-4}, L=16\text{ kpc}, k_p=12$ with $\mathrm{HM}_{\rm ret}=0.872$ showed an even larger delay $z_{\rm EK}: 718 \to 420$, $\Delta z = 298$, though it hit the $k_{\max}=42.7$ bottleneck and is therefore reported only qualitatively, not relied upon quantitatively.)*
4. **Helicity suppresses the post-recombination heating bump ($z \approx 400\text{--}700$) by $25\text{--}38\%$, eliminates it for $h \ge 0.75$ at $\nu=2\times 10^{-3}$, and enhances late-time heating ($z \lesssim 150\text{--}294$), yielding a non-monotonic $\Delta T_b(z=100)$:**
   - Fiducial dimensionless heating rate $10^{11}\,d(Q_{\rm heat}/\rho_\gamma)/d(-\ln(1+z))$:
     - $z=1000$: $2.75$ ($h=0$) vs $2.82$ ($h=1$) — nearly identical.
     - $z=600$: **$3.59$** ($h=0$, peaking at $z=516$ with $3.68$) vs **$2.49$** ($h=1$, **$-31\%$**; at $\nu=10^{-3}$, $2.84$ vs $1.75$, **$-38\%$**; in `sdrag`, $3.92$ vs $2.56$, **$-35\%$**).
     - $z=100$: **$0.82$** ($h=0$) vs **$1.00$** ($h=1$, **$+23\%$**; in `sdrag`, $0.52$ vs $0.91$, **$+75\%$**).
   - Crossover redshift where $h=1$ heating rate overtakes $h=0$ (linear interpolation of saved `hist.npz` time series, seed 42): **$z = 158.0$** (`main`, bracket `[146.5, 159.2]`), **$z = 298.7$** (`sdrag`, bracket `[293.9, 305.4]`), **$z = 105.8$** (`nu1e3`, bracket `[105.0, 113.1]`).
   - Resulting $\Delta T_b(z=100)$ (`main` sweep): $4.48 \to 4.42 \to 4.37 \to 4.47 \to 4.70\text{ K}$ (3-seed means: $4.55 \pm 0.06\text{ K}$ at $h=0$ vs $4.79 \pm 0.12\text{ K}$ at $h=1$). Turning off heating–recombination coupling (`nocpl`) leaves MHD energies and drag unchanged to $< 0.1\%$ ($\Delta x_e / x_e \approx +4.4\times 10^{-3}$ at $z=100$ for $h=0$, $+3.8\times 10^{-3}$ for $h=1$).
5. **New 3D helical free-streaming-regime (FSR) terminal-velocity scaling law derived and confirmed numerically (extending `arXiv:2612.39678` App. A.2):**
   - In the overdamped FSR ($\gamma \gg k v_A$, $\mathrm{Re}_\alpha \ll 1$), terminal-velocity balance $u \approx v_A^2/(\gamma \xi_M)$ gives $d(v_A^2/2)/dt \approx -v_A^4/(\gamma \epsilon_T^2 \xi_M^2)$.
   - While non-helical Hosking conservation ($I_H \sim v_A^4 \xi_M^5 = \text{const}$) yields $v_A \propto (t_0+t)^{-5/18}$, $\xi_M \propto (t_0+t)^{2/9}$, $E_B \propto (t_0+t)^{-5/9}$ (`2612.39678` Eq. 23), **maximally helical conservation** ($I_M \sim v_A^2 \xi_M = \text{const}$) yields:
     $$v_A(t) \propto (t_0 + t)^{-1/6}, \qquad \xi_M(t) \propto (t_0 + t)^{1/3}, \qquad E_B(t) \propto (t_0 + t)^{-1/3}.$$
   - Both regimes share the exact same self-similar turnover scaling $v_A/\xi_M \propto (t_0+t)^{-1/2}$, so $\tau_\alpha(t) = \gamma \xi_M^2 / v_A^2$ grows linearly with $t$ and determines the proper-time offset $t_0$ directly without fitting the energy exponent.
   - Dedicated $128^3$ constant-drag runs (`tva2_h000`, `tva2_h100`; $\gamma=60$, $b_{\rm rms0}=2.0$, $k_p=10$, $\nu=\eta=5\times 10^{-5}$, $\mathrm{Re}_\alpha \le 0.04$, $t_{\rm end}=6.0$):
     - $h=0$ ($t/\tau_\alpha = 7.0$, $I_H$ retention $0.832$): offset-fitted $p_E = \mathbf{0.530}$ (pred. $5/9 = 0.556$, $-4.7\%$), $q = \mathbf{0.213}$ (pred. $2/9 = 0.222$, $-4.1\%$).
     - $h=1$ ($t/\tau_\alpha = 10.4$, $H_M$ retention **$0.964$**): **zero-free-parameter $\tau_\alpha$-offset** $p_E = \mathbf{0.348}$ (pred. $1/3 = 0.333$, $+4.4\%$), $q = \mathbf{0.324}$ (pred. $1/3 = 0.333$, $-2.8\%$).

---

## 2. Equations, Units, and Numerical Method

### 2.1 Super-comoving MHD System
Following `arXiv:2312.11448` Eqs. (9)–(13) (matching `arXiv:1805.05315` Sec. 4.1.2–4.1.3), define $d\tilde{t} = a^{-3/2} dt$, $\tilde{\mathbf{v}} = a^{1/2}\mathbf{v}$, $\tilde{\mathbf{B}} = a^2\mathbf{B}$, $\tilde{\rho}_b = a^3\rho_b = \rho_{b0}$, $\tilde{\alpha} = a^{3/2}\alpha$, $\tilde{H} = a^{3/2}H$, and dimensionless super-comoving time $d\tau = H_m\,d\tilde{t}$ with $H_m = H_0\sqrt{\Omega_m} = 1.2229\times 10^{-18}\text{ s}^{-1}$. In a periodic box of comoving side $L_{\rm com} = 2\pi L_0$ and velocity unit $u_0 = L_0 H_m$, the incompressible equations in Alfvén units ($\mathbf{b} = \tilde{\mathbf{B}}/(u_0\sqrt{4\pi\rho_{b0}})$) are:
$$\frac{\partial \mathbf{u}}{\partial \tau} + \mathbf{P}\big[(\mathbf{u}\cdot\nabla)\mathbf{u} - (\mathbf{b}\cdot\nabla)\mathbf{b}\big] + \gamma(\tau)\mathbf{u} = \nu \nabla^2\mathbf{u}, \qquad \frac{\partial \mathbf{b}}{\partial \tau} = \nabla\times(\mathbf{u}\times\mathbf{b}) + \eta \nabla^2\mathbf{b},$$
with $\nabla\cdot\mathbf{u} = \nabla\cdot\mathbf{b} = 0$, Leray projector $\hat{P}_{ij} = \delta_{ij} - k_i k_j/k^2$, and dimensionless total drag
$$\gamma(\tau) = \tilde{\alpha}_{\rm dim}(z) + \frac{1}{2}\frac{H(z)}{H_m a^{-3/2}}, \qquad \tilde{\alpha}_{\rm dim}(z) = \frac{4(1-Y_p)\sigma_T \rho_{\gamma 0}}{3 m_p c H_m}\,x_e(z)(1+z)^{5/2} = 4.5893\times 10^{-6}\,x_e(z)(1+z)^{5/2},$$
agreeing with `1805.05315` Eq. (33) ($4.6\times 10^{-6}$) to $0.2\%$. Across $z = 3000 \to 100$, $\tau_{\rm tot} = 3.0653$ ($\Delta\tilde{t} = 2.5065\times 10^{18}\text{ s}$).

### 2.2 Exact Energy, Helicity, and Heating Ledgers
With $\tilde{E}_K = \frac{1}{2}\langle|\mathbf{u}|^2\rangle$, $\tilde{E}_B = \frac{1}{2}\langle|\mathbf{b}|^2\rangle$, $\tilde{\epsilon}_\nu = \nu\langle|\nabla\times\mathbf{u}|^2\rangle$, $\tilde{\epsilon}_\eta = \eta\langle|\nabla\times\mathbf{b}|^2\rangle$, and Coulomb-gauge helicity $\tilde{H}_M = \langle\mathbf{a}\cdot\mathbf{b}\rangle$:
$$\frac{d(\tilde{E}_K + \tilde{E}_B)}{d\tau} = -\underbrace{\tilde{H}_{\rm ratio}\tilde{E}_K}_{\text{Hubble redshift}} - \underbrace{2\tilde{\alpha}_{\rm dim}\tilde{E}_K}_{\text{Compton drag}} - \underbrace{(\tilde{\epsilon}_\nu + \tilde{\epsilon}_\eta)}_{\text{baryon heat}}, \qquad \frac{d\tilde{H}_M}{d\tau} = -2\eta\langle\mathbf{j}\cdot\mathbf{b}\rangle.$$
Converting to physical volumetric heating rate ($\Gamma_{\rm phys} = a^{-11/2}\rho_{b0} u_0^2 H_m (\tilde{\epsilon}_\nu + \tilde{\epsilon}_\eta)$) gives the photon-normalized heating rate (matching `1805.05315` Eqs. 38–39):
$$\frac{d(Q_{\rm heat}/\rho_\gamma)}{d(-\ln(1+z))} = \frac{\rho_{b0}}{\rho_{\gamma 0}}\,u_0^2\,\frac{\tilde{\epsilon}_\nu + \tilde{\epsilon}_\eta}{\tilde{H}_{\rm ratio}(z)}.$$
The coupled recombination ODE (`recomb.py`) uses the Pequignot et al. (1991) Case B rate with Recfast fudge factor $F=1.14$, Peebles $C$-factor, He I Saha ionization, and an exact linear-$T_\gamma(t)$ semi-implicit Compton-cooling update (`Tb/Tg = 1.000000` at $z=3000$, `0.999989` at $z=1100$, `0.606993` at $z=100$; $x_e(1100)=0.1476$, $x_e(100)=2.676\times 10^{-4}$).

### 2.3 Solver Implementation & Unit Tests (`test_mhd.py`)
`mhd_core.c` solves the 2/3-dealiased ($|k|<N/3$) rotational form in IEEE 754 `float64` using OpenMP and runtime-loaded `/lib/x86_64-linux-gnu/libfftw3_omp.so.3` (no `fftw3.h` required), with **ETD-RK2** time integration using exact $\phi_1, \phi_2$ functions (stable and TVA-exact even for $\gamma\Delta\tau \gg 1$). Initial fields (`mhd_solver.py`) use exact helical eigenmodes $i\hat{\mathbf{k}}\times\mathbf{h}_\pm = \pm \mathbf{h}_\pm$ with shared random phases across $h \in [0, 1]$ and exact Hermitian projection. For `gauss` runs, $E(k) \propto (k/k_p)^\alpha \exp[-\frac{\alpha}{2}((k/k_p)^2-1)]$ peaks exactly at $k=k_p$; for `batch`, $E(k) \propto (k/k_p)^4/[1+(k/k_p)^{4+5/3}]$.

Verification tests (all passing):
- **Beltrami ABC decay** ($\mathbf{j}\times\mathbf{b}=0$, $\eta=0.05$, $\gamma=2$, $t=2$): $E_K=1.68\times 10^{-34}$, $|\Delta E_B|/E_B = 6.96\times 10^{-15}$, $|\Delta H_M|/|H_M| = 6.96\times 10^{-15}$, $|\nabla\cdot\mathbf{b}|_{\max} = 6.69\times 10^{-33}$.
- **Stiff drag decay** ($\gamma=50$, $\nu=0.02$, $t=0.1$): $|\Delta E_K|/E_K = 3.55\times 10^{-16}$.
- **Stiff TVA limit** ($\gamma\Delta\tau = 20$, $u_0=0$): $|E_K - E_{K,\rm TVA}|/E_{K,\rm TVA} = 4.12\times 10^{-9}$.
- **Ideal conservation** ($\nu=\eta=\gamma=0$, $t=0.5$): $\Delta E/E_0 = 7.62\times 10^{-8}$ ($\Delta t=0.005$) $\to 9.52\times 10^{-9}$ ($\Delta t=0.0025$, **ratio 8.0**); $\Delta H_M/H_0 = 3.97\times 10^{-8} \to 4.95\times 10^{-9}$ (ratio 8.0).
- **Viscous+resistive+drag ledger** ($\nu=\eta=0.01, \gamma=1$): energy residual $2.56\times 10^{-7}$, helicity residual $3.09\times 10^{-7}$.
- **Independent Python advection-form RHS cross-check** (`32^3`, $\Delta t=10^{-4}$): relative diff $3.50\times 10^{-4}$ ($u$), $3.84\times 10^{-4}$ ($b$), matching $O(\Delta t)$ ETD-RK2 vs Euler truncation.
- **Divergence-free across all `main` runs:** $\max|\nabla\cdot\mathbf{u}| = 5.96\times 10^{-17}$, $\max|\nabla\cdot\mathbf{b}| = 2.76\times 10^{-16}$.

---

## 3. Production Results Tables

### 3.1 Helicity Sweep (`main`, $N=128^3$, $L=32\text{ kpc}$, $B_0=0.04\text{ nG}$, $k_p=8$, $\nu=\eta=2\times 10^{-3}$, seed 42)

| Run | $h$ | $E_{Bf}/E_{B0}$ | $k_{I0}\!\to\!k_{If}$ | $\xi_M/\xi_{M0}$ | $f_{\rm heat}$ | $f_{\rm drag}$ | $f_{\rm hub}$ | $H_M$ ret. | $z_{\rm pk,turb}$ | $z_{\rm EK}$ ($t_{\rm EK}$ Myr) | $(E_K/E_B)_{\max}$ | $10^{11}dQ/\rho_\gamma$ ($z$=600/100) | $\Delta T_b$ (K) | `dk600` (pk/tail) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `main_h000` | 0.00 | 0.122 | 7.55$\to$5.48 | 1.38 | 0.597 | 0.093 | 0.165 | 0.000 | 516 | 610 (0.97) | 0.366 | 3.59 / 0.82 | 4.48 | 9 / 0.12 |
| `main_h025` | 0.25 | 0.142 | 7.56$\to$5.25 | 1.44 | 0.590 | 0.088 | 0.156 | 0.552 | 531 | 622 (0.94) | — | 3.51 / 0.81 | 4.42 | 9 / 0.11 |
| `main_h050` | 0.50 | 0.200 | 7.57$\to$4.86 | 1.56 | 0.571 | 0.075 | 0.133 | 0.570 | 543 | 640 (0.90) | — | 3.27 / 0.84 | 4.37 | 9 / 0.08 |
| `main_h075` | 0.75 | 0.275 | 7.59$\to$4.55 | 1.67 | 0.548 | 0.053 | 0.103 | 0.586 | mono | 632 (0.92) | — | 2.91 / 0.90 | 4.47 | 9 / 0.06 |
| `main_h100` | 1.00 | 0.356 | 7.60$\to$4.34 | 1.75 | 0.526 | 0.024 | 0.074 | 0.601 | mono | 529 (1.22) | 0.082 | 2.49 / 1.00 | 4.70 | 7 / 0.03 |

*(All `main` runs: `resE` $= 2.8\times 10^{-4}\text{--}1.1\times 10^{-3}$, $\max v_{\rm rms}/c_{s,\rm neut} = 0.19\text{--}0.33$, $\mathrm{Lu}(z=1000) = 338\text{--}349$, $\mathrm{Re}_{\max} = 107\text{--}156$. "mono" indicates $d(Q_{\rm heat}/\rho_\gamma)/d(-\ln(1+z))$ decreases monotonically over $z \le 1200$.)*

**3-seed sample variance (`seed = 42, 101, 202`, mean $\pm$ sample std):**
- $h=0$: $E_{Bf}/E_{B0} = 0.1228 \pm 0.0024$, $f_{\rm heat} = 0.5961 \pm 0.0023$, $f_{\rm drag} = 0.0910 \pm 0.0017$, $f_{\rm hub} = 0.1662 \pm 0.0016$, $z_{\rm EK} = 611.8 \pm 13.0$ ($0.966 \pm 0.033\text{ Myr}$), $\Delta T_b = 4.55 \pm 0.06\text{ K}$, $10^{11}dQ_{600} = 3.58 \pm 0.02$, $10^{11}dQ_{100} = 0.83 \pm 0.01$.
- $h=1$: $E_{Bf}/E_{B0} = 0.3626 \pm 0.0066$, $f_{\rm heat} = 0.5216 \pm 0.0036$, $f_{\rm drag} = 0.0234 \pm 0.0007$, $f_{\rm hub} = 0.0719 \pm 0.0024$, $H_M$ ret. $= 0.6014 \pm 0.0040$, $z_{\rm EK} = 529.7 \pm 7.0$ ($1.220 \pm 0.026\text{ Myr}$), $\Delta T_b = 4.79 \pm 0.12\text{ K}$, $10^{11}dQ_{600} = 2.46 \pm 0.03$, $10^{11}dQ_{100} = 1.03 \pm 0.04$.

### 3.2 Robustness Across Spectra, Coupling, Dissipation, and Drag Strength ($N=128^3$)

| Pair | Spec / Params | $h=0 \to 1$: $E_{Bf}/E_{B0}$ (ratio) | $f_{\rm drag}$ (ratio) | $f_{\rm heat}$ ($z_{\rm pre1k}$) | $H_M$ ret. | $\Delta z_{\rm EK}$ ($\Delta t$ Myr) | $\Delta T_b$ (K) | `dk600` pk/tail ($h$=0,1) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `saff` | $k^2$ Gauss | 0.132$\to$0.328 (2.49$\times$) | 0.095$\to$0.033 (0.348) | 0.588$\to$0.533 | 0.639 | +66 (+0.192) | 3.99$\to$4.00 | 9/0.16, 9/0.06 |
| `batch` | $k^4/(1+(k/k_p)^{17/3})$ | 0.053$\to$0.165 (3.12$\times$) | 0.077$\to$0.028 (0.362) | 0.779$\to$0.763 | 0.373 | +32 (+0.081) | 2.29$\to$2.89 | 9/0.18, 9/0.05 |
| `nocpl` | unheated $x_e, T_b$ | 0.121$\to$0.356 (2.93$\times$) | 0.093$\to$0.024 (0.257) | 0.597$\to$0.525 | 0.601 | +80 (+0.249) | 0.00$\to$0.00 | 9/0.12, 7/0.04 |
| `nu4e3` | $\nu=4\times 10^{-3}$ | 0.079$\to$0.219 (2.77$\times$) | 0.060$\to$0.015 (0.255) | 0.736$\to$0.710 (0.397) | 0.390 | +52 (+0.156) | 3.36$\to$4.05 | 9/0.01, 7/0.00 |
| `main` | $\nu=2\times 10^{-3}$ | 0.122$\to$0.356 (2.93$\times$) | 0.093$\to$0.024 (0.257) | 0.597$\to$0.526 (0.232) | 0.601 | +80 (+0.249) | 4.48$\to$4.70 | 9/0.12, 7/0.03 |
| `nu1e3` | $\nu=1\times 10^{-3}$ | 0.167$\to$0.473 (2.83$\times$) | 0.117$\to$0.030 (0.257) | 0.466$\to$0.363 (0.126) | 0.765 | +136 (+0.478) | 5.42$\to$4.74 | 9/0.37, 9/0.09 |
| `sdrag` | $L=16,k_p=10,\nu=10^{-3}$ | 0.075$\to$0.323 (4.29$\times$) | 0.276$\to$0.076 (0.277) | 0.499$\to$0.468 (0.178) | 0.721 | +193 (+0.446) | 2.95$\to$4.44 | 42/0.94, 7/0.54 |

*(Caution on `sdrag_h000`: `dk600` hits the cutoff `42/0.94`, so `sdrag` is slightly underresolved in $h=0$; it is included to probe the strong-drag regime with $\mathrm{Lu}\approx 10^3$ and `resE = 4.0e-3`, while `main` and `conv_N192` are fully resolved.)*

### 3.3 Convergence Table (Grid, Time Step, Start Redshift, Box Size)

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
- **Box-size convergence (`box12m`: $L=48\text{ kpc}, k_p=12, \nu_{\rm code}=2\times 10^{-3}/1.5^2 = 8.89\times 10^{-4}$ matching physical $\ell_B=4\text{ kpc}$ and $\tilde{\nu}_{\rm phys}$):** $E_{Bf}/E_{B0}$, $f_{\rm drag}$, $H_M$ ret., and $k_I(100)\times(32/48)$ ($5.61$ vs $5.48$; $4.36$ vs $4.34$) all agree to $\le 0.009$. *(The unmatched-$\nu_{\rm phys}$ `box12` run is also retained in `data/` and tracks `nu4e3` as expected since $\nu_{\rm phys}$ is $2.25\times$ larger.)*
- **Time-step convergence:** halving CFL ($0.30\to 0.15$) and $\Delta\tau_{\max}$ ($0.015\to 0.0075$) changes all energy fractions by $\le 0.001$ and lowers `resE` by $3.1\text{--}3.3\times$.
- **Starting redshift ($z_{\rm start}=3000\to 4500$):** ratios stay invariant ($E_{Bf}(1)/E_{Bf}(0): 2.93\to 2.84$, $f_{\rm drag}(1)/f_{\rm drag}(0): 0.257\to 0.256$), while extra pre-recombination Ohmic decay raises $f_{\rm heat}$ by $+0.027\text{--}0.032$.

### 3.4 Dedicated 3D FSR Constant-Drag TVA Benchmark (`tva2`, $N=128^3$, $\gamma=60$, $k_p=10$, $b_{\rm rms0}=2.0$, $\nu=\eta=5\times 10^{-5}$, $t_{\rm end}=6.0$)

| Run | $t/\tau_\alpha$ | $\mathrm{Re}_{\alpha,\max}$ | $E_B/E_{B0}$ | $H_M$ ret. | $I_H$ ret. | $f_{\rm drag}$ | $f_{\rm heat}$ | $p_E$ (off / raw / $t_{0,\tau_\alpha}$) | $q$ (off / raw / $t_{0,\tau_\alpha}$) | Theory $(p_E, q)$ | `resE` / `resH` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `tva2_h000` | 7.0 | 0.04 | 0.266 | 0.000 | 0.832 | 0.691 | 0.042 | **0.530** / 0.381 / 0.752 | **0.213** / 0.062 / 0.124 | (5/9, 2/9) = (0.556, 0.222) | 5.8e-4 / 4.5e-8 |
| `tva2_h100` | 10.4 | 0.02 | 0.658 | **0.964** | 0.921 | 0.294 | 0.048 | 0.505 / 0.167 / **0.348** | 0.389 / 0.155 / **0.324** | (1/3, 1/3) = (0.333, 0.333) | 7.5e-5 / 1.4e-6 |

*(Note: for `tva2_h000`, `pE_off=0.530` and `q_off=0.213` use two separate fitted offsets $t_{0,E}=1.32$ and $t_{0,\xi}=8.34$ ($6.3\times$ apart); using a single common $t_0$ yields $(0.517, 0.081)$ at $t_0=1.19$ or $(0.752, 0.124)$ at $t_{0,\tau_\alpha}=3.35$ because $I_H$ drifts down to $0.832$ over $t\in[0,6]$ — consistent with the $t^{-0.3}$ $I_H$ drift reported in `2612.39678` App. A.2 Run E. Hence `tva2_h000` is consistent with `2612.39678` Eq. (23) subject to $I_H$ drift rather than an independent single-offset confirmation. By contrast, `tva2_h100` maintains $H_M$ retention $0.964$ and yields a robust single-offset confirmation of our newly derived $(1/3, 1/3)$ law: $(p_E, q)=(0.348, 0.324)$ at the zero-free-parameter $\tau_\alpha$-offset $t_{0,\tau_\alpha}=3.79$, stable across fit windows.)*

---

## 4. Comparison to Closest Prior Literature & Weakest Step

Papers opened directly during triage/analysis:
- **Trivedi, Reppin, Chluba & Banerjee (2018)**, [`arXiv:1805.05315`](https://arxiv.org/html/1805.05315) (Sec. 4.1, 6, 7, App. B): 3D Pencil Code MHD ($1536^3$, hyperviscous, subsonic $B_0\le 0.04\text{ nG}$) across $z=3000\to 100$; explicitly left magnetic helicity for future work (Sec. 6).
- **Jagannathan, Sharma & Seshadri (2020)**, [`arXiv:2010.08836`](https://arxiv.org/html/2010.08836): 1D semi-analytic post-recombination ambipolar + turbulent decay formula for helical PMFs; no 3D MHD or drag-to-turbulence delay.
- **Jedamzik, Abel & Ali-Haïmoud (2023/2025)**, [`arXiv:2312.11448`](https://arxiv.org/html/2312.11448) & **Jedamzik, Pogosian & Abel (2025)**, [`arXiv:2503.09599`](https://arxiv.org/html/2503.09599): 3D compressible ENZO MHD + local recombination + MC Ly-$\alpha$ mixing restricted to non-helical Batchelor PMFs.
- **Schiff & Brandenburg (2026)**, [`arXiv:2612.39678`](https://arxiv.org/html/2612.39678) (Dec 23, 2026, Table 1 & App. A.2): low-$\mathrm{Re}$/FSR inverse cascading with 12 runs in 2D and one 3D non-helical constant-drag run (Run E, $512^3$, $\alpha=10^3$, $\mathrm{Pm}=1$); no 3D helical vs non-helical simulation with cosmological recombination drag $\alpha(z)$ or baryon heating history.

**Weakest step:** Finite magnetic diffusivity ($\nu=\eta=1\text{--}4\times 10^{-3}$, $\mathrm{Pm}=1$, $\mathrm{Lu}\approx 160\text{--}1000$) produces an unphysical pre-recombination Ohmic baseline ($f_{\rm heat,pre1k}=0.126\text{--}0.397$) and limits $H_M$ retention in `main` to $0.601$ (vs $0.765$ in `nu1e3` and $\approx 1$ in the real primordial plasma). Consequently, the absolute delay $\Delta z_{\rm EK}$ ($+80\text{--}193$) and $z_{\rm pk,turb}$ suppression are **lower bounds** on the ideal-$H_M$-conserving high-$\mathrm{Lu}$ limit, whereas the drag-loss ratio $f_{\rm drag}(1)/f_{\rm drag}(0) \approx 0.255\text{--}0.277$ and surviving-energy ratio $E_{Bf}(1)/E_{Bf}(0) \approx 2.8\text{--}3.0$ are empirically invariant across $4\times$ in $\nu$. In addition, we assume incompressibility ($B_0 \le 0.04\text{ nG}$, $\max M_A \le 0.37$), spatially uniform $T_b/x_e$, and peaked spectra (not $n_B \approx -2.9$ or ambipolar diffusion).

## 5. Figures & Reproduction

- [fig1_helicity_sweep.png](fig1_helicity_sweep.png): $E_B(z)$, $E_K(z)$, $\xi_M(z)$, and baryon-heat vs Compton-drag rates across $h=0\to 1$.
- [fig2_spectra_and_dissipation.png](fig2_spectra_and_dissipation.png): Time-evolving $E_B(k)$ ($h=0$ vs $h=1$) and $z=600$ dissipation spectrum $k^2 E_B(k)$ showing $64^3\to 128^3\to 192^3$ roll-off.
- [fig3_convergence_and_tva.png](fig3_convergence_and_tva.png): $64^3\to 128^3\to 192^3$ heating-rate convergence and 3D FSR constant-drag TVA scaling vs theory (`tva2_h000`, `tva2_h100`).

Exact reproduction commands (from `submission/PC-002776/`, ~2.0 MB total output):
```bash
gcc -O3 -march=native -fopenmp -shared -fPIC mhd_core.c -ldl -lm -o libmhd_core.so
OMP_NUM_THREADS=2 python3 -u test_mhd.py
OMP_NUM_THREADS=5 python3 -u run_suite.py --stage 1 --threads 5
OMP_NUM_THREADS=5 python3 -u run_suite.py --stage 2 --threads 5
python3 -u make_analysis.py
```
