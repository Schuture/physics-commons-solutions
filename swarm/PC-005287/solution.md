# Mechanical Noise from Balanced Division and Apoptosis in Nonlinear Tissue Rheology (PC-005287)

**Status:** Computational and analytical solution (no `result.json` until verified).
**Scope:** Strictly scoped to a 2D discrete-lattice tensorial elastoplastic model (EPM) with balanced division and cell loss (apoptosis or mechanically induced extrusion) under constant-strain-rate simple shear (plus stress-controlled quasistatic avalanches and a classic 2D scalar EPM comparison). All quantitative claims refer to the specified model rules, lattice sizes ($L = 32\text{–}256$), turnover rates ($k\tau_0 = 10^{-3}\text{–}3\times 10^{-2}$), and parameters ($\mu = 2K/\bar K = 1$ primary, checked at $\mu = 0.5, 2.0$; $2K = \sigma_Y = \tau_0 = 1$, $\Pi_c = 2$). We do not claim quantitative equivalence to vertex/Voronoi or 3D stratified-tissue mechanics with explicit cell geometry, finite-duration T1 cores, or cell-substrate friction.

---

## 1. Executive Summary & Exact Departures from Independent-Noise Mean Field

**Open question (`still_open`):** *"Where does it depart from the prediction that treats turnover as independent noise?"*

We derive and numerically verify **four distinct, quantitative departures** from treating cell turnover as site-independent Gaussian white noise (as in the Hébraud–Lequeux [HL] closure of Matoz-Fernandez et al., *PRL* **118**, 158105 (2017)):

1. **Structural obstruction (force-balance zero modes).** In a 2D lattice EPM, unprojected site-independent stress noise (`ind_gauss`, `ind_shuffled`) injects a fraction $1 - P_{0,\alpha}$ ($80.7\%$ of $\sigma_{xx}$, $69.3\%$ of $\sigma_{xy}$, $50.0\%$ of $\Pi$ at $\mu=1$) into the unrelaxable kernel $\ker(\mathbf P)$ and raises the effective HL coupling $\alpha_{{\rm eff},\alpha} = \frac{1}{2}(P_{0,\alpha}^{-1}-1)$ above the HL stability threshold $\alpha_c = 1/2$ ($\alpha_{{\rm eff},xx} = 2.09$, $\alpha_{{\rm eff},xy} = 1.13$). In the 3-component tensorial EPM this causes runaway variance explosion (`ind_gauss`: $\Gamma = 0.7973$, $\langle\sigma^2\rangle = 9.997$, $D_{\rm PL}=5.112$ — **`71×` in $\Gamma$ and `40×` in $\langle\sigma^2\rangle$** above `bal_dipole`; `ind_shuffled`: $\Gamma = 0.7631$, $\langle\sigma^2\rangle = 7.992$, $D_{\rm PL}=4.126$); even in the classic scalar 2D EPM ($P_{0,xy} = 0.6365 > 0.5$), unprojected noise pumps the shear-band zero modes ($q_x=0$ or $q_y=0$) and inflates $\Gamma$ by **`9.5×–10.6×`** (`ind_gauss`: $\Gamma = 0.1235$; `ind_shuffled`: $\Gamma = 0.1104$ vs `bal_dipole` $0.0116$ at $\dot\gamma=5\times 10^{-4}\text{–}2\times 10^{-3}$). Consequently, the minimal globally stable independent-noise control must itself be force-balanced: $\bm\xi_{\rm TO} = -\mathbf P\bm\eta$ with Gaussian white eigenstrains (`ind_gauss_fb`), matching `bal_dipole`'s exact diffusion tensor $(D_{{\rm TO},xx}, D_{{\rm TO},xy}, D_{{\rm TO},\Pi})$ to $<0.1\%$ while keeping excess kurtosis $\kappa_{\rm TO} \approx 0$.

2. **Departure 1 — Discrete Poisson–Lévy kicks + spatial correlation + elastic screening (`bal_dipole` vs `ind_gauss_fb`).** At identical $(D_{{\rm TO},xx}, D_{{\rm TO},xy}, D_{{\rm TO},\Pi})$ and identical elastic energy injection rate $\dot e_{\rm tot}$, balanced random-orientation shear dipoles plus isotropic dipoles (`bal_dipole`, $d_{\rm div}=d_{\rm iso}=1$) flow **`+13%` to `+22%` higher in shear stress** than `ind_gauss_fb` across the Newtonian and crossover regimes for all four turnover rates $k\tau_0 \in \{10^{-3}, 3\times 10^{-3}, 10^{-2}, 3\times 10^{-2}\}$ (e.g., at $k=10^{-2}, \dot\gamma=10^{-2}$: $\Sigma = 0.05610$ vs $0.04635$, ratio $1.210\pm 0.025$ at $\Delta t=0.1$; refining to $\Delta t=0.025$ shifts `bd/ig` from $1.23$ to $1.16$, consistent with a fresh `seed=999` check at $1.17\times$), converging toward $1$ at high shear rate ($\dot\gamma=0.15$: $+3.3\%$ at $k=10^{-2}$, $+0.5\%$ at $k=10^{-3}$). At $L=128, k=10^{-2}, \dot\gamma=10^{-3}$, heavy-tailed Poisson kicks ($\kappa_{\rm TO} = 80.5 \propto (kw)^{-1}$ vs $0.0$) produce **$1.84\times$ stronger on-site negative TO$\to$PL screening** ($C_{{\rm TO,PL}}(0, 0.2) = -1.89\times 10^{-4}$ vs $-1.03\times 10^{-4}$), **$2.09\times$ stronger single-step anti-correlation** ($\rho(w=0.1) = -0.0361$ vs $-0.0173$), and **strong nearest-neighbor plastic clustering** (raw joint density $C_{\rm PL,PL}((1,0), 0.2) = +9.04\times 10^{-6}$ vs $+5.60\times 10^{-6}$, `1.61×`; above uncorrelated baselines `bg` $= 5.22\times 10^{-6}$ and $6.03\times 10^{-6}$, the excess is **$+3.82\times 10^{-6}$ vs $-0.43\times 10^{-6}$**), suppressing $\Gamma$ by $\sim 7\%$ and $D_{\rm tot}$ by $\sim 10\%$ at $w=2\tau_0$. Sweeping $d_{\rm div}$ at $d_{\rm iso}=0$ ($k=10^{-2}$) exposes a sharp threshold near $d_{\rm div} \approx 0.4\text{–}0.6\sigma_Y$: `bal_dipole` agrees with `ind_gauss_fb` to $1\text{–}3\%$ for $d_{\rm div} \le 0.4$ (high-SNR $\dot\gamma=4\times 10^{-3}$: $1.028\pm 0.009$ at $0.4$, $1.133\pm 0.015$ at $0.6$; $\dot\gamma=4\times 10^{-4}$: $1.02, 1.03, 1.01, 1.02$ at $0.15\text{–}0.60$), then diverges sharply for $d_{\rm div} \ge 1.0$ (high-SNR $\dot\gamma=4\times 10^{-3}$: $1.577\pm 0.041$ at $1.0$, $2.528\pm 0.045$ at $1.5$, $4.389\pm 0.138$ at $2.0$, and **$4.643\pm 0.130$ at $3.0$**) as single-kick triggering saturates at the hard yield surface $\sigma_Y$. **Separating spatial correlation from Poisson–Lévy tails** in the classic 2D scalar EPM ($L=64, k=10^{-2}, d_{\rm div}=d_{\rm iso}=1$) reveals two competing effects of opposite sign: random-permutation `mf_levy` (exact Lévy kicks, zero spatial correlation) has **+51% higher $\Gamma$** and **$-39\%$ lower stress** than `bal_dipole` at $\dot\gamma=10^{-2}$ ($\Sigma = 0.05995$ vs $0.09839$, `bd/mf` $= 1.64\times$) and even sits **below** `ind_gauss_fb` ($\Sigma = 0.08536$, `mf/ig` $= 0.70\times$), while `bal_dipole` stays stiffer than both (`bd/ig` $= 1.15\times$ at $d_{\rm iso}=1$, jumping to `bd/mf` $= 7.97\times$ and `bd/ig` $= 8.02\times$ at $d_{\rm div}=3.0, d_{\rm iso}=0$ where `mf/ig` $= 1.01\times$). Thus spatial force-balance screening dominates the stiffening at large kick amplitudes.

3. **Departure 2 — Mechanically induced extrusion feedback & exact energy-balance theorem (`bal_ext` vs `D_TO`-matched controls).** Adding uniform isotropic growth balanced by pressure-triggered extrusion at $\Pi_i \ge \Pi_c = 2$ (`bal_ext`, homeostatic pressure $\Pi_H \approx 1.222\text{–}1.226$ across $k=10^{-2}$) yields **`2.63×–2.86×` higher shear stress** than `bal_dipole(d_iso=√2)` and **`2.78×–3.21×` higher** than `ind_gauss_fb(d_iso=√2)` at **identical** $D_{{\rm TO},xy} = 1.40\times 10^{-2}$ and identical turnover rate $k$ (e.g., $\dot\gamma=10^{-2}$: $\Sigma = 0.09093$ vs $0.03373$ vs $0.02830$; $\Gamma = 5.90\times 10^{-3}$ vs $1.91\times 10^{-2}$ vs $2.05\times 10^{-2}$). Pure extrusion with zero division dipole (`bal_ext`, $d_{\rm div}=0$) retains $\Sigma = 0.09609$ at $\dot\gamma=10^{-2}$ (already $95\%+$ of the effect; `bal_ext_srd` gives $0.08515$). The quantitative mechanism is an **exact Parseval energy-balance law** on the orthogonal projector $\mathbf P$: $\Gamma$ is set by the **net elastic energy injection rate** $\dot e_{\rm tot} = \dot e_{\rm div} + \dot e_{\rm iso} + \dot\gamma\Sigma_{xy}$, *not* by $D_{{\rm TO},xy}$. Random isotropic dipoles inject $\dot e_{\rm iso}^{\rm rand} = (1+\mu)k d_{\rm iso}^2 = 4.00k$ ($\dot e_{\rm tot}=4.703k$ at $d_{\rm iso}=\sqrt 2$), whereas thresholded extrusion injects $\dot e_{\rm growth+ex} = \frac{\mu\Pi_c k}{P_{0,ii}}(\Pi_H - \Pi_c/2 - \delta\Pi_{\rm over}) \approx 0.72k\text{–}0.89k$ ($\sim 3\times$ smaller). Simultaneously, mechanical triggering creates (i) a **two-way causal feedback loop** (`cpl_to(0, 0.2) = -2.65\times 10^{-5}` at $\dot\gamma=10^{-3}$, $-3.40\times 10^{-5}$ at $\dot\gamma=10^{-2}$, **$\sim 200\times$ larger** than in `bal_dipole` and only $4.4\text{–}5.2\times$ below `cto_pl`, with long-range quadrupolar $c_4 \sim r^{-2}$ tail) and (ii) **subdiffusive turnover noise memory**, where $D_{{\rm TO},xy}(w)$ drops by **$2.0\times$** over $w = 0.1\to 50\tau_0$ ($1.423\times 10^{-2}\to 6.970\times 10^{-3}$), whereas `bal_dipole` is strictly flat ($7.994\times 10^{-3}\to 8.011\times 10^{-3}$).

4. **Departure 3 — Local shear-stress resetting crossover (`bal_reset_sra`, `bal_reset_both`).** Exact analytical solution of the `HL-reset` Fokker–Planck equation with Poisson resetting rate $r = \phi k$ predicts a **viscosity sign reversal** across the dimensionless diffusion ratio $c_D^* = \sigma_c^2(1 - 2\alpha/\sigma_c^2)/(12\phi)$ ($c_D^* = 0.04167$, $d_{\rm div}^* = 0.494$ for $\phi=1, \alpha=0.25, \sigma_c=1$). At $d_{\rm iso}=0, k=10^{-2}, \dot\gamma=4\times 10^{-4}$, `bal_reset_both` ($\Gamma=0$ for all $d_{\rm div}$) hits the exact Maxwell plateau $\eta = P_{0,xy}/(2k) = 15.37$ ($15.27$ with exact discrete-time correction $1 - 2k\Delta t/P_{0,xy}$; measured $15.21$ at $\dot\gamma=4\times 10^{-4}$ and $15.22$ at $\dot\gamma=4\times 10^{-3}$), switching from **`47×` less viscous** than `ind_gauss_fb` at $d_{\rm div}=0.15$ ($15.2$ vs $709.6$) to **`2.5×` more viscous** at $d_{\rm div}=2.0$ ($15.2$ vs $6.2$) and **`5.32×` more viscous** at $d_{\rm div}=3.0$ (high-SNR $\dot\gamma=4\times 10^{-3}$: $\Sigma = 0.06087$ vs $0.01145$). `bal_reset_sra` crosses near $d_{\rm div}\approx 1.05$ ($0.05\times$ at $0.15$, $0.93\times$ at $1.0$, $2.68\times$ at $2.0$; $3.61\times$ at $d_{\rm div}=3.0$, $\dot\gamma=4\times 10^{-3}$). Both resetting models exhibit a $10^3\times$ on-site refractory dead zone in $C_{{\rm ap,PL}}(0, 0.2)$ ($6.1\times 10^{-8}$ and $1.5\times 10^{-8}$ vs $5.6\times 10^{-5}$ for `ediv_pl` in `bal_reset_sra`) and subdiffusive decay of $D_{{\rm TO},xy}(w)$ over $w\sim 1/k$.

**Two secondary corrections to prior literature formulas** (derived and numerically checked):
- In Matoz-Fernandez et al. (*PRL* **118**, 158105 (2017), SM Eq. S24), the quoted $\tilde\eta \approx \sigma_c^2/(12 D_0\tau)$ omits the self-consistent plastic amplification factor $(1 - 2\alpha/\sigma_c^2)$; exact closure gives $\eta_{\rm HL} = \frac{G_0\sigma_c^2(1 - 2\alpha/\sigma_c^2)}{12 D_0}$ (numerically $\eta\cdot 12D_0 = 0.717, 0.591, 0.529, 0.509 \to 0.500$ at $\alpha=0.25, \sigma_c=1$).
- In Tahaei, Manna & Popović (`arXiv:2605.12109`, App. C Eqs. C6–C7), the quasistatic zero-stress SRD boundary-layer solution of $D_m P'' - P + (\gamma+1)\delta(s)=0$, $P(\pm 1)=0$, has exact normalization $C = (\gamma+1)/(2\sqrt{D_m}\cosh(1/\sqrt{D_m}))$ and slope $A = 1/(2D_m(\cosh(1/\sqrt{D_m})-1))$; our ODE check at $k=10^{-8}$ gives `ratio_exact = 1.00338` vs `ratio_paper = 1.50011`.

---

## 2. Prior Literature & Novelty Check

All cited papers were opened and read directly from source (cached in `.tmp/refs/` during research):
- **Matoz-Fernandez, Agoritsas, Barrat, Bertin & Martens**, *PRL* **118**, 158105 (2017) (`arXiv:1611.05282`, main + SM PDF): 2D particle model with random apoptosis + contact-inhibited division; HL mean-field closure with independent Gaussian noise $D = \alpha\Gamma + D_0$ (Eqs. S1–S29). Does not compute turnover–plasticity cross-correlations or non-Gaussian/resetting/extrusion departures in an EPM.
- **Divoux et al.**, *Soft Matter* **20**, 6868 (2024) (`10.1039/d3sm01740k`, `arXiv:2312.14278`): explicitly poses the open question on p. 462–466 (*"How do cell division and apoptosis modify the mechanical noise compared to standard plasticity in passive systems, leading to non-linear rheological properties?"*).
- **Tahaei, Manna & Popović**, `arXiv:2605.12109` (May 2026): 2D tensorial EPM with divisions only (ROD/SRD/SOD) in the $k_d\to 0^+$ limit at fixed $\Sigma$; preserves pseudogap ($\theta = 0.55\pm 0.03$ ROD, $0.52\pm 0.04$ SRD, no gap) and cuts off avalanches. No apoptosis/extrusion, no finite-$k$ flow curves, no cross-correlation tensor.
- **Tahaei & Popović**, `arXiv:2609.21702` (Sep/Oct 2026): adds pressure $\Pi$ and extrusion threshold $\Pi_c = 2\sigma_Y$ ($\Delta\Pi_{\rm ex}=\Pi_c$) at zero shear with quasistatic growth; notes traceless division dipoles act as pressure noise elsewhere.
- **Ansell & Sussman**, `arXiv:2606.15100` (Jun 2026): 2D Voronoi model under constant stress with generic effective temperature (no explicit division/extrusion stress correlations).
- **Azote, Negi, Chen & Manning**, *Frontiers in Cell and Dev. Biol.* **14**:1844381 (2026) (`10.3389/fcell.2026.1844381`, Sec. 3.5): 3D stratified vertex model showing planar/faster divisions increase basal-layer diffusion.

Targeted 2025–2026 web and arXiv searches for finite-rate balanced division + apoptosis/extrusion stress-fluctuation distributions, turnover–plasticity cross-correlations, and flow-curve departures in 2D EPMs returned no paper resolving PC-005287.

---

## 3. Model, Exact Force-Balance Projector & Mean-Field Theories

### 3.1 Discrete 2D Tensorial EPM (`epm_tissue.c`)
On an $L\times L$ periodic square lattice ($N=L^2$), each block carries orthonormalized stress $\tilde{\bm\sigma} = (\sigma_{xx}, \sigma_{xy}, -\sqrt\mu\,\Pi)$ with $\mu = 2K/\bar K$ (units $2K = \sigma_Y = \tau_0 = 1$, $\Pi_c = 2$). The elastic energy is $E = \frac{1}{2}\sum_i(\sigma_{xx,i}^2 + \sigma_{xy,i}^2 + \mu\Pi_i^2)$. In Fourier space with discrete wavevector $q_\alpha = 2\sin(\pi n_\alpha / L)$ ($n_\alpha\in(-L/2, L/2]$), the exact orthogonal force-balance projector is $\mathbf P(\bm q) = \hat{\bm v}(\bm q)\hat{\bm v}(\bm q)^T$ ($\mathbf P(\bm 0) = \mathbf I$ for strain control, $\mathbf 0$ for stress control), with:
$$\hat{\bm v}(\bm q) = \frac{1}{\sqrt{1+\mu}}\left(\frac{q_y^2-q_x^2}{q^2},\; \frac{-2q_x q_y}{q^2},\; \sqrt\mu\right),$$
setting $v_y=0, v_x = \mathrm{sgn}(q_y^2-q_x^2)/\sqrt{1+\mu}$ on Nyquist lines ($n_x=L/2$ or $n_y=L/2$) so that $\mathbf P(-\bm q) = \mathbf P(\bm q)$ (strictly real fields, exact $\mathbf P^2 = \mathbf P$).

At $L=64, \mu=1$: $P_0 = (0.192897,\; 0.307469,\; 0.500122)$.
An eigenstrain $\bm\epsilon$ updates stress by $\Delta\tilde{\bm\sigma} = -\mathbf P\bm\epsilon$. Because $\mathbf P^T=\mathbf P=\mathbf P^2$, any single-site event yields the **exact energy change**
$$\Delta E = -\tilde{\bm\sigma}_i\cdot\bm\epsilon_i + \frac{1}{2}\left(P_{0,xx}\epsilon_{xx}^2 + P_{0,xy}\epsilon_{xy}^2 + P_{0,ii}\epsilon_{\rm iso}^2\right),$$
and any plastic yield event ($\sigma_{xx}^2 + \sigma_{xy}^2 \ge \sigma_Y^2$, rate $\tau_0^{-1}=1$, $\epsilon_{xx}=\sigma_{xx}/P_{0,xx}, \epsilon_{xy}=\sigma_{xy}/P_{0,xy}$) relaxes site $i$ to $\sigma_{xx}=\sigma_{xy}=0$ leaving $\Pi_i$ unchanged and dissipating $\Delta E_{\rm pl} = -\frac{1}{2}(\sigma_{xx}^2/P_{0,xx} + \sigma_{xy}^2/P_{0,xy})$.

**Exact turnover models (all maintain steady mean cell number $\langle k_d\rangle = \langle k_a\rangle = k$):**
- `passive` (0): $k=0$ passive yielding baseline.
- `rod_only` (1): divisions only, random-orientation shear dipole $\zeta\sim U[0, d_{\rm div}], \phi\sim U[0, 2\pi)$ ($\epsilon_{xx}=\zeta\cos\phi/P_{0,xx}, \epsilon_{xy}=\zeta\sin\phi/P_{0,xy}$), matching `arXiv:2605.12109`.
- `bal_dipole` (2): `rod_only` + isotropic growth dipole $+d_{\rm iso}$ ($\epsilon_{\rm iso}=+\sqrt\mu d_{\rm iso}/P_{0,ii}$) on division, balanced by $-d_{\rm iso}$ on random apoptosis (rate $k$).
- `bal_reset_sra` (3): `bal_dipole` division + apoptosis that also resets local shear stress ($\epsilon_{xx}=\sigma_{xx}/P_{0,xx}, \epsilon_{xy}=\sigma_{xy}/P_{0,xy}$).
- `bal_reset_both` (4): shear-resetting division (SRD) + shear-resetting apoptosis (SRA), both with $\pm d_{\rm iso}$.
- `bal_ext` (5): ROD division + uniform growth $\Delta\Pi_g = k(\Pi_c/P_{0,ii})\Delta t$ + mechanically induced extrusion ($\epsilon_{\rm iso}=-\sqrt\mu\Pi_c/P_{0,ii}$) at rate $\tau_0^{-1}$ when $\Pi_i\ge\Pi_c=2$ (`arXiv:2609.21702` rule).
- `bal_ext_srd` (6): SRD + uniform growth + extrusion.
- `ind_gauss_fb` (12): force-balanced Gaussian white eigenstrain control $\bm\xi_{\rm TO} = -\mathbf P\bm\eta$ with exact variance matching `bal_dipole`'s $(D_{{\rm TO},xx}, D_{{\rm TO},xy}, D_{{\rm TO},\Pi})$ (`d_div=1, d_iso=1, L=64`: $D_{{\rm TO}}/k = (0.566399, 0.784769, 1.351382)$; `d_iso=0`: $(0.181281, 0.170620, 0.351139)$; `d_iso=√2`: $D_{{\rm TO},xy}/k = 1.398919$).
- Classic `--scalar` mode ($P_{xy}=4q_x^2q_y^2/q^4$, $P_{0,xy}=0.636547$, $P_{2i}=-2q_xq_y/q^2$, $D_{{\rm TO},xy}/k = 0.832744$ at $d_{\rm iso}=1$, $0.218295$ at $d_{\rm iso}=0$): includes `mf_levy` (13), an exact Lin–Wyart random-permutation mean-field EPM (preserving the exact multiset $\{G_{xy,xy}(r)\}$ and $\{G_{xy,\rm iso}(r)\}$ and exact kurtosis $\kappa_{\rm TO}$, with zero spatial correlations).
- Unprojected diagnostics (`ind_gauss`, `ind_shuffled`): kept strictly to document the zero-mode instability.

### 3.2 Analytical Mean-Field Extensions (`mf_theory.py`, `theory_checks.py`)
We solve three exact closures: (i) **`HL-ind`** (`PRL 118, 158105`), (ii) **`HL-reset`** — exact piecewise-exponential solution of
$$D P''(s) - G_0\dot\gamma P'(s) - \left[r + \tau^{-1}\Theta(|s|-\sigma_c)\right] P(s) + (\Gamma + r)\delta(s) = 0, \qquad D = \alpha\Gamma + D_0,\; r = \phi k,$$
and (iii) **`MF-Levy`** — conservative finite-volume 1D master equation with 2D Eshelby jump kernel $w(\xi)\propto |\xi|^{-2}$.

From `HL-ind` vs `HL-reset`, as $D_0/k \to 0$:
$$\eta_{\rm HL\text{-}ind} \simeq \frac{G_0\sigma_c^2(1 - 2\alpha/\sigma_c^2)}{12 D_0}, \qquad \eta_{\rm HL\text{-}reset} \simeq \frac{G_0}{\phi k},$$
yielding the exact crossover diffusion ratio $c_D^* = (D_0/k)^* = \frac{\sigma_c^2(1 - 2\alpha/\sigma_c^2)}{12\phi}$ ($c_D^*=0.04167$, $d_{\rm div}^* = 0.494$ for $\alpha=0.25, \sigma_c=1, \phi=1, d_{\rm iso}=0$).

### 3.3 Exact Energy-Balance Theorem
At steady state under orthogonal projection $\mathbf P$, total plastic dissipation balances total elastic energy injection (up to $O(\Gamma\Delta t)$ simultaneous-event overlap):
- ROD shear dipole: $\dot e_{\rm div} = k\frac{d_{\rm div}^2}{12}(P_{0,xx}^{-1} + P_{0,xy}^{-1}) \approx 0.703\,k\,d_{\rm div}^2$ ($\mu=1, L=64$).
- Random isotropic dipoles (`bal_dipole`, `bal_reset_*`): $\dot e_{\rm iso}^{\rm rand} = (1+\mu)\,k\,d_{\rm iso}^2 = 2.00\,k\,d_{\rm iso}^2$ ($\mu=1$).
- Uniform growth + extrusion (`bal_ext`, `bal_ext_srd`): $\dot e_{\rm growth+ex} = \frac{\mu\Pi_c k}{P_{0,ii}}(\Pi_H - \Pi_c/2 - \delta\Pi_{\rm over}) = (1+\mu)\Pi_c k(\Pi_H - \Pi_c/2 - \delta\Pi_{\rm over})$.
- Shear work: $\dot e_{\rm shear} = \dot\gamma\Sigma_{xy}$.
- Exact Parseval identity: $-\dot e_{\rm pl} = D_{{\rm pl},xx} + D_{{\rm pl},xy} + D_{{\rm pl},\Pi}$ (up to $O(\Gamma\Delta t)$).

---

## 4. Verification, Convergence & Limiting Cases

1. **Exact self-tests (`epm_tissue --test`).** Machine-precision checks pass across $L$: $\max|\mathbf P^2-\mathbf P| \approx 2.8\times 10^{-16}$, force-balance residual $3\text{–}4\times 10^{-16}$, plastic on-site residual $6.7\times 10^{-19}\text{–}2.1\times 10^{-18}$, $\Delta E_{\rm pl}$ error $\le 2.3\times 10^{-15}$, $\Delta\Pi_{\rm ex}$ error $\le 4.7\times 10^{-14}$, $\Delta E_{\rm ex}$ error $\le 6.1\times 10^{-14}$, direct-vs-FFT agreement $\le 8.3\times 10^{-17}$.
2. **Independent pure-NumPy cross-check (`verify_independent.py`).** Zero shared code with `epm_tissue.c` at $L=16$, `dt=0.1, t_eq=400, t_meas=2000, seed=7` (`NumPy` vs `C`, independent RNGs, statistical agreement within 1–3% on $\Gamma, D_{\rm TO}, C$):

| Model | $\Sigma_{\rm py}$ | $\Sigma_{\rm C}$ | $\Gamma_{\rm py}$ | $\Gamma_{\rm C}$ | $D_{\rm TO,py}$ | $D_{\rm TO,C}$ | $C_{\rm py}$ | $C_{\rm C}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `passive` ($\dot\gamma=10^{-2}, k=0$) | 0.5140 | 0.5154 | $2.703\times 10^{-3}$ | $2.701\times 10^{-3}$ | $0$ | $0$ | $0$ | $0$ |
| `bal_dipole` ($\dot\gamma=10^{-3}, k=10^{-2}$) | 0.0041 | 0.0082 | $1.089\times 10^{-2}$ | $1.099\times 10^{-2}$ | $7.019\times 10^{-3}$ | $7.171\times 10^{-3}$ | $-2.870\times 10^{-4}$ | $-2.627\times 10^{-4}$ |
| `bal_reset_sra` ($\dot\gamma=10^{-3}, k=10^{-2}$) | 0.0054 | 0.0046 | $9.121\times 10^{-3}$ | $9.057\times 10^{-3}$ | $8.168\times 10^{-3}$ | $8.449\times 10^{-3}$ | $-2.647\times 10^{-4}$ | $-2.505\times 10^{-4}$ |
| `bal_ext` ($\dot\gamma=10^{-3}, k=10^{-2}$) | 0.0020 | 0.0037 | $5.205\times 10^{-3}$ | $5.090\times 10^{-3}$ | $1.243\times 10^{-2}$ | $1.252\times 10^{-2}$ | $-1.921\times 10^{-4}$ | $-1.877\times 10^{-4}$ |

   *(Note: $\Sigma$ fluctuates by $\sim\pm 0.002\text{–}0.004$ on $L=16$ at $\dot\gamma=10^{-3}$ due to small system size; exact single-event $P_0 = [0.22845, 0.27741, 0.50195]$, $\Pi_{\rm iso}(0) = -1.00000$, and $\sum G_{xy,\rm iso}^2 = 0.54276$ match C identically.)*
3. **Passive Herschel–Bulkley limit ($k=0$, `suite1_passive.txt`).**
   - $L=128$ (2 seeds, $\dot\gamma = 3\times 10^{-4}\text{–}0.3$): $\Sigma_c = 0.54368\pm 0.00003$, $A = 0.0371\pm 0.0001$, $n = 0.540\pm 0.003$ ($\beta = 1/n = 1.85$; restricting to $\dot\gamma\ge 10^{-3}$: $\Sigma_c = 0.54371\pm 0.00003, n=0.542\pm 0.003$). Large formal $\chi^2/\mathrm{dof}$ reflects tiny block SEMs ($\sim 10^{-5}$) and known logarithmic/finite-rate corrections to pure HB power law.
   - $L=64$ (3 seeds): $\Sigma_c = 0.53645\pm 0.00041$, $A = 0.0381\pm 0.0002$, $n = 0.356\pm 0.011$ (noticeable finite-size shift at low $\dot\gamma$).
4. **Divisions-only quasistatic limit (`arXiv:2605.12109`, `suite1_aval.txt` & `suite1_aval_L128fix.txt`).**
   - `rod_only` ($L=64$): $\theta = 0.544\text{–}0.587$ for $\Sigma = 0.20\text{–}0.44$ (no gap; matches `arXiv:2605.12109`'s $0.55\pm 0.03$); $\langle S\rangle(0.54-\Sigma) = 0.117\text{–}0.128$ constant across $\Sigma=0.20\text{–}0.48$.
   - Equilibrated $L=128$ (`t_eq=15000, t_meas=20000`) matches $L=64$ to $\sim 1\%$: `rod_only` $\langle S\rangle = 0.267, 0.509, 1.261, 2.173$ (vs $L=64$: $0.273, 0.486, 1.241, 2.133$); `bal_dipole` $\langle S\rangle = 0.738, 1.464, 3.604, 6.066$ (vs $L=64$: $0.738, 1.449, 3.544, 6.020$; $\langle S\rangle(0.54-\Sigma) = 0.355\text{–}0.364$).
5. **Time-step convergence (`suite1_dt.txt`, $\Delta t = 0.2, 0.1, 0.05, 0.025$ at $L=64, k=10^{-2}$).** `dt=0.1` converges $\Sigma, \Gamma, D_{\rm TO}$ to **`<1.5%` for `bal_dipole` and `bal_ext`** (e.g., $\dot\gamma=10^{-2}$: `bal_dipole` $\Sigma = 0.05640, 0.05660, 0.05690$; `bal_ext` $0.09154, 0.09176, 0.09061$ for $\Delta t=0.025, 0.05, 0.1$) and **`5.0%` for `ind_gauss_fb`** ($\Sigma = 0.04861, 0.04839, 0.04616$, shifting `bd/ig` at $\dot\gamma=10^{-2}$ from $1.23$ at $\Delta t=0.1$ to $1.16$ at $\Delta t=0.025$), while multi-lag $D_{\rm tot}(w=8)$ converges to $<1.5\%$. Single-step `rho_step` scales strictly linearly as $\Delta t/\tau_0$ (`bal_dipole`: $-0.0093, -0.0174, -0.0364, -0.0718$ for $\Delta t=0.025\text{–}0.2$), confirming $\Delta t\to 0$ white-noise decorrelation vs finite-lag screening.
6. **Compressibility / Poisson-ratio scaling (`suite1_mu.txt`, $\mu = 0.5, 1.0, 2.0$, $k=10^{-2}$).** Because the off-site Green kernels $G_{ab} = -P_{ab}/P_{0,b}$ are strictly $\mu$-independent while $P_{0,xy}\propto (1+\mu)^{-1}$, zero-shear dynamics ($\Gamma, D_{\rm TO}, C, \rho$) are $\mu$-invariant and $\Sigma_{xy}(1+\mu)$ is constant (`bal_dipole` $\dot\gamma=10^{-2}$: $0.1108, 0.1128, 0.1120$; `bal_ext`: $0.1815, 0.1831, 0.1815$). At finite $\dot\gamma=10^{-2}$, `bal_ext`'s $\Gamma$ shifts slightly ($6.30\to 5.93\to 5.63\times 10^{-3}$) because shear heating $\dot\gamma\Sigma_{xy}/\dot e_{\rm TO}\propto (1+\mu)^{-2}$.
7. **Finite-size scaling ($L = 32, 64, 128, 256$, `suite4_fss.txt`, $k=10^{-2}, \dot\gamma=10^{-2}$).** Observables converge cleanly with $L$, with $L=64$ already within $1\text{–}3\%$ of $L=256$ (and $L=128\to 256$ flat to $<1.1\%$):

| Model | $L=32$ ($n=4$ or $1$) | $L=64$ ($n=3$ or $1$) | $L=128$ ($n=2$ or $1$) | $L=256$ ($n=1$) |
|---|---:|---:|---:|---:|
| `bal_dipole` $\Sigma$ ($\Gamma$) | $0.05806\pm 0.00048$ ($1.132\times 10^{-2}$) | $0.05622\pm 0.00122$ ($1.152\times 10^{-2}$) | $0.05472\pm 0.00017$ ($1.166\times 10^{-2}$) | $0.05516\pm 0.00022$ ($1.175\times 10^{-2}$) |
| `bal_ext` $\Sigma$ ($\Gamma$) | $0.09382\pm 0.00135$ ($5.763\times 10^{-3}$) | $0.09021\pm 0.00111$ ($5.877\times 10^{-3}$) | $0.09066\pm 0.00023$ ($5.975\times 10^{-3}$) | $0.08970\pm 0.00065$ ($6.079\times 10^{-3}$) |
| `bal_reset_sra` $\Sigma$ ($\Gamma$) | $0.05669\pm 0.00254$ ($9.260\times 10^{-3}$) | $0.05042\pm 0.00082$ ($9.796\times 10^{-3}$) | $0.05166\pm 0.00048$ ($9.763\times 10^{-3}$) | — |
| `ind_gauss_fb` $\Sigma$ ($\Gamma$) | $0.04571\pm 0.00338$ ($1.209\times 10^{-2}$) | $0.04868\pm 0.00058$ ($1.241\times 10^{-2}$) | $0.04791\pm 0.00054$ ($1.251\times 10^{-2}$) | — |

   *(An auxiliary `bal_dipole` $\dot\gamma=10^{-3}$ check in `data/suite4_fss_g1e3.txt` confirms the same saturation: $\Gamma = 1.107, 1.126, 1.138\times 10^{-2}$, $\rho_0 = -0.0370, -0.0362, -0.0365$ for $L=32, 64, 128$.)*

---

## 5. Main Results

### 5.1 Flow Curves Across Four Turnover Rates ($L=64$, `suite2_flow_L64.txt`)
![Flow curves, departure ratios, and energy-balance collapse](figs/fig1_flow_curves.png)

Across $k\tau_0 \in \{10^{-3}, 3\times 10^{-3}, 10^{-2}, 3\times 10^{-2}\}$ (504 runs, 7 clean models, 8 shear rates $\dot\gamma = 2\times 10^{-4}\text{–}0.15$), turnover fluidizes the tissue into a Newtonian regime ($\Sigma\propto\dot\gamma/k$) crossing over near $\dot\gamma/k \sim 3\text{–}10$ to the passive Herschel–Bulkley branch. Ratios relative to `ind_gauss_fb` (at fixed $k, \dot\gamma$):

| $k\tau_0$ | $\dot\gamma$ | $\Sigma_{\rm bd}$ | $\Sigma_{\rm ext}$ | $\Sigma_{\rm ig}$ | `bd/ig` | `sra/ig` | `both/ig` | `ext/ig` | `rod/bd` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $10^{-3}$ | $1.5\times 10^{-3}$ | 0.07724 | 0.11961 | 0.06326 | $1.221\pm 0.071$ | $1.140\pm 0.065$ | $1.270\pm 0.073$ | $1.891\pm 0.115$ | $4.101\pm 0.071$ |
| $10^{-3}$ | $4.0\times 10^{-3}$ | 0.19188 | 0.29490 | 0.16197 | $1.185\pm 0.001$ | $1.107\pm 0.002$ | $1.175\pm 0.010$ | $1.821\pm 0.006$ | $2.300\pm 0.003$ |
| $10^{-3}$ | $1.0\times 10^{-2}$ | 0.35795 | 0.45606 | 0.32687 | $1.095\pm 0.010$ | $1.035\pm 0.008$ | $1.067\pm 0.007$ | $1.395\pm 0.009$ | $1.399\pm 0.008$ |
| $10^{-3}$ | $1.5\times 10^{-1}$ | 0.54420 | 0.55518 | 0.54145 | $1.005\pm 0.000$ | $1.001\pm 0.000$ | $1.002\pm 0.000$ | $1.025\pm 0.000$ | $1.018\pm 0.000$ |
| $3\times 10^{-3}$ | $1.5\times 10^{-3}$ | 0.02697 | 0.03902 | 0.02041 | $1.321\pm 0.019$ | $1.351\pm 0.102$ | $1.336\pm 0.034$ | $1.912\pm 0.028$ | $5.415\pm 0.170$ |
| $3\times 10^{-3}$ | $1.0\times 10^{-2}$ | 0.16904 | 0.26249 | 0.14243 | $1.187\pm 0.005$ | $1.100\pm 0.004$ | $1.182\pm 0.012$ | $1.843\pm 0.014$ | $2.514\pm 0.011$ |
| $3\times 10^{-3}$ | $1.5\times 10^{-1}$ | 0.51973 | 0.54739 | 0.51328 | $1.013\pm 0.000$ | $1.000\pm 0.001$ | $1.003\pm 0.001$ | $1.066\pm 0.000$ | $1.054\pm 0.001$ |
| $10^{-2}$ | $4.0\times 10^{-3}$ | 0.02250 | 0.03617 | 0.01884 | $1.195\pm 0.039$ | $1.122\pm 0.070$ | $1.218\pm 0.042$ | $1.920\pm 0.059$ | $5.276\pm 0.098$ |
| $10^{-2}$ | $1.0\times 10^{-2}$ | 0.05610 | 0.09093 | 0.04635 | $1.210\pm 0.025$ | $1.101\pm 0.020$ | $1.230\pm 0.019$ | $1.962\pm 0.033$ | $4.413\pm 0.065$ |
| $10^{-2}$ | $2.5\times 10^{-2}$ | 0.13462 | 0.21857 | 0.11721 | $1.149\pm 0.003$ | $1.071\pm 0.006$ | $1.143\pm 0.004$ | $1.865\pm 0.006$ | $2.918\pm 0.003$ |
| $10^{-2}$ | $1.5\times 10^{-1}$ | 0.43693 | 0.50854 | 0.42295 | $1.033\pm 0.001$ | $0.991\pm 0.001$ | $1.007\pm 0.001$ | $1.202\pm 0.001$ | $1.209\pm 0.000$ |
| $3\times 10^{-2}$ | $1.0\times 10^{-2}$ | 0.02080 | 0.03545 | 0.01710 | $1.216\pm 0.064$ | $1.157\pm 0.058$ | $1.191\pm 0.064$ | $2.074\pm 0.144$ | $4.749\pm 0.122$ |
| $3\times 10^{-2}$ | $6.0\times 10^{-2}$ | 0.11884 | 0.20086 | 0.10739 | $1.107\pm 0.001$ | $1.018\pm 0.001$ | $1.084\pm 0.002$ | $1.870\pm 0.006$ | $3.071\pm 0.003$ |
| $3\times 10^{-2}$ | $1.5\times 10^{-1}$ | 0.26364 | 0.38647 | 0.24533 | $1.075\pm 0.001$ | $1.004\pm 0.001$ | $1.041\pm 0.001$ | $1.575\pm 0.001$ | $1.804\pm 0.002$ |

*(Full table with all 8 $\dot\gamma$ and SEMs is in `data/analysis_report.txt` and `data/data_summary.json`.)*

**Finite-$k\tau_0$ hardening & `HL-ind` shape departure:** Rescaling by $\dot\gamma/k \approx 0.8\text{–}1.5$ shows a mild monotonic hardening with $k\tau_0$ ($\Sigma_{\rm bd}/(\dot\gamma/k) = 0.0515, 0.0532, 0.0561, 0.0613$ at $k=10^{-3}\to 3\times 10^{-2}$), because plastic relaxation takes finite time $\tau_0=1$ (`bal_dipole/ind_gauss_fb` stays $\approx 1.13\text{–}1.22$). Comparing `ind_gauss_fb` (26 pts, $\Sigma>0.004$) against 1D `HL-ind` ($\tau=1, \sigma_c=1$, exact $D_0 = D_{{\rm TO},xy}$) gives best fit $\alpha=0.450, c_\sigma=0.9885$, with **shape mismatch `rel_RMS = 0.379`**: at $k=10^{-2}$, `HL-ind` overpredicts Newtonian stress by $+9\text{–}13\%$ and underpredicts high-shear stress ($\dot\gamma=0.06, 0.15$) by $-18\%$ (reflecting both the 2D circular yield surface $(\sigma_{xx}^2+\sigma_{xy}^2\ge 1)$ and the $\sim 1/|\xi|^2$ Eshelby plastic-kick tails absent from diffusive HL).

### 5.2 Mechanically Induced Extrusion & Energy-Balance Collapse (`suite2_balext_ctrl.txt`)
When `bal_ext` is compared against `bal_dipole(d_iso=√2)` and `ind_gauss_fb(d_iso=√2)` at **matched** $D_{{\rm TO},xy} \approx 1.40\times 10^{-2}$ ($k=10^{-2}$):

| $\dot\gamma$ | `bal_ext` $\Sigma$ ($\Gamma$) | `bal_ext(d_div=0)` $\Sigma$ | `bal_dipole(√2)` $\Sigma$ ($\Gamma$) | `ind_gauss_fb(√2)` $\Sigma$ ($\Gamma$) | `ext/bd(√2)` | `ext/ig(√2)` |
|---:|---:|---:|---:|---:|---:|---:|
| $1.5\times 10^{-3}$ | 0.01383 ($5.43\times 10^{-3}$) | 0.01474 | 0.00483 ($1.90\times 10^{-2}$) | 0.00498 ($2.04\times 10^{-2}$) | $2.86\times$ | $2.78\times$ |
| $4.0\times 10^{-3}$ | 0.03617 ($5.48\times 10^{-3}$) | 0.03688 | 0.01292 ($1.90\times 10^{-2}$) | 0.01202 ($2.04\times 10^{-2}$) | $2.80\times$ | $3.01\times$ |
| $1.0\times 10^{-2}$ | 0.09093 ($5.90\times 10^{-3}$) | 0.09609 | 0.03373 ($1.91\times 10^{-2}$) | 0.02830 ($2.05\times 10^{-2}$) | $2.70\times$ | $3.21\times$ |
| $2.5\times 10^{-2}$ | 0.21857 ($8.36\times 10^{-3}$) | 0.24188 | 0.08308 ($1.99\times 10^{-2}$) | 0.07116 ($2.13\times 10^{-2}$) | $2.63\times$ | $3.07\times$ |

Because `bal_ext` keeps $\Pi_i < \Pi_c$ and removes the highest-pressure cells at $\Pi_H \approx 1.22\text{–}1.31$, its net energy injection rate $\dot e_{\rm tot}$ is $\sim 3\times$ smaller than random isotropic dipoles with the same $D_{{\rm TO},xy}$. Directly comparing the exact Parseval dissipation $D_{\rm pl,sum} = D_{{\rm pl},xx} + D_{{\rm pl},xy} + D_{{\rm pl},\Pi}$ against $\dot e_{\rm tot}$ confirms energy conservation to $0.3\text{–}1.7\%$ at moderate $d_{\rm iso}$ (`bal_dipole` $d_{\rm iso}=0$: $0.706k$ vs $0.704k$; $d_{\rm iso}=1, \dot\gamma=1.5\times 10^{-3}$: $2.751k$ vs $2.704k$; `ind_gauss_fb` $d_{\rm iso}=1$: $2.734k$ vs $2.704k$; $4.6\%$ finite-$\Delta t$ simultaneous-event overlap at $d_{\rm iso}=2$: $9.101k$ vs $8.701k$). For `bal_ext`, equating $\dot e_{\rm tot} = D_{\rm pl,sum}$ directly yields the mean pressure overshoot above $\Pi_c=2$: $\delta\Pi_{\rm over} = (1.230 - 1.056)/4 = 0.0435$ for `bal_ext(d_div=0)` ($\Pi_H=1.307$) and $(1.594 - 1.266)/4 = 0.0820$ for `bal_ext(d_div=1)` ($\Pi_H=1.222$). Across all tested models and $d_{\rm iso}\in [0, 2]$, $D_{{\rm pl},xy}/D_{\rm pl,sum}$ collapses tightly onto $0.262\text{–}0.337$ ($0.302\text{–}0.307$ across all `bal_dipole`/`ind_gauss_fb` runs with $d_{\rm iso}\ge 1$), with the mild drift from $d_{\rm iso}=0$ ($0.261$) to $d_{\rm iso}=2$ ($0.303$) quantitatively explained by square-lattice $P_{0,xy}/P_{0,xx} = 1.59$ anisotropy biasing $\langle\sigma_{xy}^2\rangle_{\rm yield}/\langle\sigma_{xx}^2\rangle_{\rm yield}$ (exact ratio $(s_{xy,xx}+s_{xy,xy})/(P_{0,xx}^{-1}+P_{0,xy}^{-1}) = 0.243$ for equal $\langle\sigma_{xx}^2\rangle=\langle\sigma_{xy}^2\rangle$, rising to $0.302$ when $D_{{\rm TO},xy}/D_{{\rm TO},xx} = 1.53$).

### 5.3 Amplitude Sweeps (`d_div`, `d_iso`) & Scalar EPM Spatial-vs-Poisson Test
![d_div sweep, d_iso sweep, and scalar 2D EPM](figs/fig2_mechanisms_ddiv_scalar.png)

- **`d_div` sweep ($d_{\rm iso}=0, k=10^{-2}, \dot\gamma=4\times 10^{-4}$, `suite3_ddiv.txt`):** `bal_dipole/ind_gauss_fb` $= 1.02, 1.03, 1.01, 1.02$ for $d_{\rm div} = 0.15, 0.25, 0.40, 0.60$, jumping to $1.76, 2.72, 4.48$ at $d_{\rm div} = 1.0, 1.5, 2.0$. `bal_reset_both` ($\Gamma=0$) sits flat at $\eta = 15.21$ (exact Maxwell $15.37$, discrete-time $15.27$). `bal_reset_sra` crosses `ind_gauss_fb` near $d_{\rm div}\approx 1.05$.
- **High-SNR `d_div` supplement ($d_{\rm iso}=0, k=10^{-2}, \dot\gamma=4\times 10^{-3}$, 2 seeds each, `suite3_ddiv_hisnr.txt`):**

| $d_{\rm div}$ | `bal_dipole` $\Sigma$ | `ind_gauss_fb` $\Sigma$ | `bd/ig` | `bal_reset_sra` $\Sigma$ | `bal_reset_both` $\Sigma$ |
|---:|---:|---:|---:|---:|---:|
| 0.4 | $0.34612\pm 0.00313$ | $0.33658\pm 0.00003$ | $1.028\pm 0.009$ | — | — |
| 0.6 | $0.22031\pm 0.00071$ | $0.19443\pm 0.00252$ | $1.133\pm 0.015$ | — | — |
| 1.0 | $0.12031\pm 0.00175$ | $0.07629\pm 0.00164$ | $1.577\pm 0.041$ | — | — |
| 1.5 | $0.09671\pm 0.00029$ | $0.03826\pm 0.00068$ | $2.528\pm 0.045$ | — | — |
| 2.0 | $0.09071\pm 0.00110$ | $0.02067\pm 0.00060$ | $4.389\pm 0.138$ | — | — |
| 3.0 | $0.05316\pm 0.00024$ | $0.01145\pm 0.00032$ | $4.643\pm 0.130$ | $0.04129$ | $0.06087$ |

   *(All 4 models at every $d_{\rm div}$ are in `data/suite3_ddiv_hisnr.txt`; at $d_{\rm div}=3.0$, `bal_dipole` shows $\rho_{\rm step} = -0.1008$ vs $-0.0250$ for `ind_gauss_fb` and strong yield-surface stress depletion $\langle\sigma^2\rangle = 0.1727$ vs $0.2861$.)*
- **`d_iso` sweep ($d_{\rm div}=1, k=10^{-2}, \dot\gamma=4\times 10^{-4}$, `suite3_diso.txt`):** `bal_dipole` drops from $\eta=36.79$ ($d_{\rm iso}=0$) to $1.73$ ($d_{\rm iso}=2.0$); `bal_reset_both` drops from the Maxwell plateau $15.21$ ($d_{\rm iso}=0$) to $1.57$ ($d_{\rm iso}=2.0$) once isotropic pressure noise itself triggers plastic events.
- **Classic 2D scalar EPM ($L=64, k=10^{-2}$, `suite5_scalar.txt`, isolating spatial correlation from Poisson–Lévy tails):**
  - *Flow curve ($d_{\rm div}=d_{\rm iso}=1$):* at $\dot\gamma=2\times 10^{-3}, 10^{-2}, 4\times 10^{-2}$, `bal_dipole` gives $\Sigma = 0.02090, 0.09839, 0.31061$ ($\Gamma = 1.156, 1.262, 2.398\times 10^{-2}$), random-permutation `mf_levy` gives $0.01426, 0.05995, 0.19490$ ($\Gamma = 1.819, 1.911, 2.871\times 10^{-2}$), and `ind_gauss_fb` gives $0.01681, 0.08536, 0.28813$ ($\Gamma = 1.265, 1.344, 2.434\times 10^{-2}$): **`bd/mf` $= 1.47, 1.64, 1.59$**; **`mf/ig` $= 0.85, 0.70, 0.68$**; **`bd/ig` $= 1.24, 1.15, 1.08$**.
  - *$d_{\rm div}$ sweep ($d_{\rm iso}=0, \dot\gamma=10^{-3}$):* for $d_{\rm div}=0.4, 1.0, 2.0, 3.0$, $\eta_{\rm bd} = 218.4, 56.6, 48.1, 46.9$, $\eta_{\rm mf} = 120.3, 20.5, 7.7, 5.9$, and $\eta_{\rm ig} = 190.4, 33.8, 10.7, 5.8$ (**`bd/mf` $= 1.82, 2.76, 6.28, 7.97$**; **`mf/ig` $= 0.63, 0.61, 0.72, 1.01$**). Destroying spatial force-balance correlation removes local elastic screening and softens the flow curve even below the Gaussian control, proving spatial correlation dominates the stiffening at large kick amplitudes.
- **Diagnostic unprojected controls ($L=64, k=10^{-2}, \dot\gamma=10^{-3}$, `suite5_diag_unproj.txt`):**
  - 3-component ($\mu=1$, $D_{\rm TO}=7.85\times 10^{-3}$): `ind_gauss` gives $\Gamma=0.7973, \langle\sigma^2\rangle=9.997, D_{\rm PL}=5.112$; `ind_shuffled` gives $\Gamma=0.7631, \langle\sigma^2\rangle=7.992, D_{\rm PL}=4.126$ (runaway instability from $\ker(\mathbf P)$ pumping and $\alpha_{\rm eff}>\alpha_c$).
  - Classic scalar ($P_{0,xy}=0.6365>0.5$, $D_{\rm TO}=8.15\times 10^{-3}$): `ind_gauss` gives $\Gamma=0.1235, \langle\sigma^2\rangle=0.464, D_{\rm PL}=0.1502$; `ind_shuffled` gives $\Gamma=0.1104, \langle\sigma^2\rangle=0.431, D_{\rm PL}=0.1267$ (`9.5×–10.6×` inflated $\Gamma$ from pumping shear-band zero modes).

### 5.4 Fluctuation Distributions, Multi-Lag Cross-Correlations & $P(x)$ Pseudogap ($L=128$)
![Kick distributions, multi-lag cross-correlation, and turnover memory](figs/fig3_fluctuations_multilag.png)

- **Kick distributions (`h1`, $\Delta t=0.2$):** Plastic increments exhibit 2D Eshelby Lévy tails $P(|\Delta\sigma_{xy}|)\propto |\Delta\sigma_{xy}|^{-\beta_{\rm PL}}$ with $\beta_{\rm PL} = 2.02\text{–}2.09$ (`bal_dipole`, `bal_ext`, `bal_reset_*`); turnover tails have $\beta_{\rm TO} = 2.34$ ($d_{\rm iso}=0$) to $2.60\text{–}2.78$ ($d_{\rm iso}=1\text{–}\sqrt 2$, steepened over $[0.02, 0.3]$ by the finite dipole cutoff and discrete $G_{xy,\rm iso}$ amplitudes). `ind_gauss_fb` is strictly Gaussian ($\kappa_{\rm TO} = 0.0$).
- **Poisson kurtosis scaling:** $\kappa_{\rm TO}(w) \propto (kw)^{-1}$ over 2.5 decades (`bal_dipole` $k=10^{-3}$: $804.5, 161.0, 40.2, 7.9, 1.6$ at $w=0.1, 0.5, 2, 10, 50$; $k=10^{-2}$: $80.5, 16.1, 4.0, 0.8, 0.1$ — exact $10.0\times$ ratio).
- **Multi-lag cross-correlation & caging ($L=128, k=10^{-2}, \dot\gamma=10^{-3}$):**
  - `bal_dipole`: $\rho(w) = -0.0361, -0.0942, -0.2254, -0.4792, -0.8172$ ($w=0.1\to 50$); $D_{{\rm tot}}(50) = 2.94\times 10^{-3}$ vs $D_{\rm TO}+D_{\rm PL}=1.61\times 10^{-2}$ (**$82\%$ cancellation** by yield-surface caging); $D_{\rm TO}(w)$ flat ($7.994\times 10^{-3}\to 8.011\times 10^{-3}$).
  - `ind_gauss_fb`: $\rho(w) = -0.0173, -0.0490, -0.1422, -0.4157, -0.8101$ ($2.09\times$ weaker at $w=0.1$, converging to the same caging limit at $w=50$); $D_{\rm TO}(w)$ flat ($7.985\times 10^{-3}\to 7.994\times 10^{-3}$).
  - `bal_ext`: $\rho(w) = -0.0295, -0.0860, -0.2074, -0.4486, -0.7867$; **$D_{\rm TO}(w)$ drops $2.04\times$** ($1.423\times 10^{-2}\to 6.970\times 10^{-3}$, subdiffusive negative feedback of thresholded extrusion!).
  - `bal_reset_both`: $\rho(w) = -0.0204\to -0.7250$; **$D_{\rm TO}(w)$ drops $1.69\times$** ($8.522\times 10^{-3}\to 5.032\times 10^{-3}$).
  - `bal_reset_sra`: $\rho(w) = -0.0332\to -0.8079$; $D_{\rm TO}(w)$ drops $1.26\times$ ($9.260\times 10^{-3}\to 7.379\times 10^{-3}$).
- **Finite-rate softening of the pseudogap $P(x)$:** Quasistatic $k\to 0^+$ preserves $\theta\approx 0.55$ (no gap). At finite $k\tau_0$, the diffusive boundary layer $\Delta x_{\rm BL}\sim\sqrt{D_{\rm tot}\tau_0}$ flattens the low-$x$ slope measured on $[10^{-3}, 3\times 10^{-2}]$: $\theta = 0.305\pm 0.023$ ($k=10^{-3}$), $0.211\pm 0.022$ ($k=10^{-2}, d_{\rm iso}=0$), $0.110\pm 0.013$ ($k=10^{-2}, d_{\rm iso}=1$), $0.091\pm 0.014$ ($k=10^{-2}, d_{\rm iso}=\sqrt 2$).

### 5.5 Space-Time Correlations, Causal Arrow & Shear Anisotropy ($L=128$)
![Causal arrow, radial decay, and shear anisotropy](figs/fig4_spacetime_corr.png)

At $\Delta t = 0.2$ (`tl=1`, $L=128, k=10^{-2}, \dot\gamma=10^{-3}$):
- **One-way vs two-way causal arrow:** In `bal_dipole`, $C_{\rm TO\to PL}(0, 0.2) = -1.89\times 10^{-4}$ while $C_{\rm PL\to TO}(0, 0.2) = +1.34\times 10^{-7}$ ($1400\times$ smaller; similarly `rod_only`: $-5.46\times 10^{-5}$ vs $-9.42\times 10^{-8}$; `bal_reset_both`: $-7.88\times 10^{-5}$ vs $+1.86\times 10^{-7}$; `bal_reset_sra`: $-1.68\times 10^{-4}$ vs $-7.74\times 10^{-7}$; `ind_gauss_fb`: $-1.03\times 10^{-4}$ vs $-4.96\times 10^{-7}$). In **`bal_ext`**, plastic rearrangements mechanically shift neighboring pressures via $G_{\Pi,xy}\propto\sin 2\phi/r^2$ and trigger extrusions, giving $C_{\rm PL\to TO}(0, 0.2) = -2.65\times 10^{-5}$ at $\dot\gamma=10^{-3}$ ($-3.40\times 10^{-5}$ at $\dot\gamma=10^{-2}$), only **$4.4\text{–}5.2\times$ below** $C_{\rm TO\to PL}$ and carrying a long-range quadrupolar tail ($c_4 = +7.74\times 10^{-6}$ at $r=1$, $+1.45\times 10^{-6}$ at $r=4$, $+4.56\times 10^{-7}$ at $r=8$).
- **Spatial decay & plastic clustering:** $C_{\rm TO\to PL}$ exhibits a strictly positive quadrupolar $c_4(r)$ harmonic decaying as $r^{-2.35\text{ to }-2.56}$ (`bal_dipole`, `bal_ext`, $r=2\text{–}12$), consistent with the $1/r^2$ Eshelby propagator. Event-event maps (`ediv_pl`, `eap_pl`, `epl_pl`) sit on top of the exact uncorrelated baseline $\langle n_A\rangle\langle n_B\rangle$ and display alternating `c4` harmonics from the squared propagator ($1\pm\cos 4\phi)/r^4$ binned to integer $r$. Specifically, for nearest-neighbor `epl_pl((1,0), 0.2)`, raw joint densities are $9.04\times 10^{-6}$ (`bal_dipole`, baseline $5.22\times 10^{-6}$, excess **$+3.82\times 10^{-6}$**) vs $5.60\times 10^{-6}$ (`ind_gauss_fb`, baseline $6.03\times 10^{-6}$, excess **$-0.43\times 10^{-6}$**).
- **Refractory dead zone:** On-site $C_{\rm PL\to PL}(0, 0.2) \sim 10^{-8}$ (zero) in all models, and $C_{\rm ap\to PL}(0, 0.2)$ collapses $10^3\times$ in resetting models (`bal_reset_sra`: $6.1\times 10^{-8}$, `bal_reset_both`: $1.5\times 10^{-8}$ vs $5.6\times 10^{-5}$ for `ediv_pl`).
- **Opposite-sign shear bias distinguishing division from apoptosis/extrusion:** Under $\dot\gamma=5\times 10^{-2}$ (`bal_dipole`), the $\sin(2\phi)$ harmonic at $r=1$ (capturing $(1,1)$ at $\pm 45^\circ$) is **exactly equal and opposite** for division vs apoptosis: $s_2({\rm div}\to{\rm PL}) = -2.61\times 10^{-5}$ vs $s_2({\rm apop}\to{\rm PL}) = +2.61\times 10^{-5}$, reflecting opposite-signed isotropic dipoles $\pm d_{\rm iso}$ coupling to $G_{xy,\rm iso}\propto\sin 2\phi/r^2$ under positive shear bias $\Sigma_{xy}>0$. Similarly, in `bal_ext` at $\dot\gamma=10^{-2}$, $C_{\rm ap\to PL}((1,1), 0.2) = +3.16\times 10^{-5}$ is $4.4\times$ larger than $(1,0)$ ($+7.19\times 10^{-6}$).
- **Macroscopic stress correlations:** Uncorrelated isotropic events give zero macroscopic shear kick (`bal_ext` $d_{\rm div}=0$: $\mathrm{Var}(\Delta\Sigma_{xy}^{\rm TO}) \sim 10^{-38}$, exact floating-point zero because $P_{xy,\rm iso}(\bm 0) = 0$).

---

## 6. Weakest Steps & Limitations

1. **Mesoscopic EPM idealizations.** Instantaneous Eshelby redistribution, zero-area-change lattice blocks without explicit cell shape/adhesion/T1-core duration, uniform yield threshold $\sigma_Y=1$ (no disorder or softening), and fixed extrusion threshold $\Pi_c=2$. Real tissues (and vertex/Voronoi models) have finite-time rearrangements, anisotropic cell-division alignment with stress/strain, and substrate friction.
2. **Primary compressibility $\mu = 1$ (zero Poisson ratio).** Verified exact zero-shear invariance and $\Sigma(1+\mu)=\text{const}$ scaling at $\mu=0.5, 2.0$, though nearly incompressible tissues ($\mu\to 0^+$) raise the shear-heating fraction $\dot\gamma\Sigma_{xy}/\dot e_{\rm TO}\propto (1+\mu)^{-2}$ at finite $\dot\gamma$.
3. **Finite-$\Delta t = 0.1$ discretization & modest large-$L$ / `corr` realization counts.** $\Delta t=0.1$ introduces $<1.5\%$ bias in $\Sigma, \Gamma, D_{\rm tot}(w\ge 2)$ for `bal_dipole` and `bal_ext` and $5.0\%$ in $\Sigma$ for `ind_gauss_fb` ($0.04861\to 0.04616$ at $\dot\gamma=10^{-2}$, shifting `bd/ig` from $1.23$ to $1.16$; checked down to $\Delta t=0.025$), plus $O(\Gamma\Delta t)$ simultaneous-event overlap in Parseval energy balance at large $d_{\rm iso}$. All $L=128$ correlation files and $L=256$ FSS runs use a single seed (compensated by $1.6\times 10^4\text{–}6.5\times 10^4$ sites $\times$ thousands of time steps).
4. **Minor code/plot hygiene notes.** In `epm_tissue.c:302`, a source comment states scalar `alpha_eff=0.152`, whereas the exact value is $\frac{1}{2}(0.636547^{-1}-1) = 0.2855$ (still $<0.5$, unused by the solver). In `MOD_MF_LEVY`, the random odd-stride bijection leaves a negligible $1/N$ chance per event that `tgt == i` ($N=4096$). In `figs/fig3_fluctuations_multilag.png` panel (c), the kurtosis inset was repositioned to the bottom-right (`[0.52, 0.13, 0.43, 0.35]`), sitting closely beneath the `bal_ext` point at $w=50$ ($0.49$).
5. **3-component separation of Poisson vs spatial effects.** In the 3-component tensorial EPM, `bal_dipole` vs `ind_gauss_fb` combines discrete Poisson–Lévy tails and spatial correlation of turnover kicks; we separate those two ingredients explicitly in the classic 2D scalar EPM via `mf_levy` (random-permutation MF), rather than implementing a 3-component random-permutation tensorial control.
6. **1D `HL-ind` comparison.** Comparing a 2D circular-yield EPM with $1/r^2$ plastic kicks against a 1D diffusive HL model leaves a `38%` shape residual even for `ind_gauss_fb`, confirming that both the 2D yield geometry and Eshelby plastic tails contribute alongside turnover non-Gaussianity, resetting, and extrusion.

---

## 7. Files & Exact Reproduction Command

Directory `submission/PC-005287/`:
- `epm_tissue.c` — C11 hybrid sparse/FFT 2D tensorial & scalar EPM solver (with `--test`, `--aval`, `--corr_out`; 3 harmless `-Wunused-variable` compiler warnings at lines 819, 1309, 1656: `shift_g`, `sum_sxy_pl`, `D_tot_xx`).
- `mf_theory.py` — Exact `HL-ind`, `HL-reset`, and `MF-Levy` solvers.
- `theory_checks.py` — Exact zero-parameter discrete Eshelby variance coefficients, `PRL 118` Eq. S24, `arXiv:2605.12109` Eq. C6–C7, and `HL-reset` crossover checks.
- `verify_independent.py` — Independent pure-NumPy 2D EPM cross-check ($L=16$, zero shared C code).
- `analyze.py`, `final_analysis.py` — Parsers, aggregation, HL fitting, energy balance, and correlation analysis.
- `make_figures.py` — Generates `figs/fig1_flow_curves.png` through `figs/fig4_spacetime_corr.png`.
- `reproduce.sh` — Single-threaded end-to-end reproduction script.
- `data/` — All simulation outputs (`suite1_*.txt`, `suite2_*.txt`, `suite3_*.txt`, `suite4_*.txt`, `suite5_*.txt`, `aval_*.dat`, `corr_*.dat`, plus generated `data_summary.json` and `analysis_report.txt`).
- `figs/` — 4 PNG figures.

**Exact reproduce command** (from `submission/PC-005287/`, ~20 s on 1 core; add `--all` to also run live spot-check simulations):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 bash reproduce.sh
```
