# PC-005927: Influence of Pre-Magnetized Electrons on Ion Weibel Saturation Scalings in Shear-Driven Electron–Ion Magnetogenesis

**Recommended verdict:** `partial` (complete analytical screening theorem + validated 1D3V/2D3V electromagnetic PIC suite, controlled pre-magnetized electron ablations, slippage separation, and finite-$L/d_i$ scaling tests; deep asymptotic weak-shear 3D $m_i/m_e = 1836$, $L/d_i \gtrsim 10^4$ regime remains open).

---

## 1. Summary of Findings

Using exact kinetic linear dispersion theory and a custom, charge-conserving C++/OpenMP 2D3V (and 1D3V) relativistic electromagnetic Particle-in-Cell (PIC) code (`pic2d_fast.cpp`: Yee FDTD, relativistic Boris pusher, Esirkepov 2001 quadratic B-spline/TSC current deposition; Gauss error $\le 3.8\times 10^{-15}$, force-free energy drift $\le 3.2\times 10^{-3}$ in 2D and $\le 6.5\times 10^{-4}$ in 1D, linear pair-Weibel growth error $1.48\%$), we address both parts of PC-005927:

1. **Analytical electron-screening theorem (exact weak-anisotropy limit, $\Delta_i \ll 1$):**
   Unmagnetized kinetic electrons suppress the ion Weibel growth rate by return-current Landau damping by a factor $[1 + \sqrt{m_i T_i / (m_e T_e)}]^{-1}$ relative to the magnetically frozen electron limit ($f_e = 0$), approaching $\sqrt{m_e T_e / (m_i T_i)}$ for $\mu T_i/T_e \gg 1$. Numerically solving the exact Fried–Conte dispersion relation at $\Delta_i = 0.05$, $T_i = T_e$ confirms $\gamma_{\max}^{\rm mag\,e} / \gamma_{\max}^{\rm unmag\,e} = 5.87, 10.74, 20.46, 42.68$ for $\mu \equiv m_i/m_e = 25, 100, 400, 1836$ (vs. $1 + \sqrt{\mu} = 6.00, 11.00, 21.00, 43.85$). Substituting the asymptotic screening factor into the Zhou et al. (2022) scaling framework predicts that **unmagnetized** electrons *boost* $\beta_{w,i}^{-1}$ by $\mu^{+1/4}(T_i/T_e)^{1/4}$ and $k_w d_i$ by $\mu^{+1/8}(T_i/T_e)^{1/8}$ (relative to naive $e \to i$ substitution), whereas **pre-magnetizing** electrons ($f_e \to 0$) removes that Landau damping and pulls the scaling back toward $(L/d_i)^{-1/2} M_i^{1/4}$ and $(L/d_i)^{-1/4} M_i^{1/8}$.

2. **Scale-selective causal effect of pre-magnetized electron-stage fields $B_e$ (controlled ablations):**
   - **Beam-driven ion filamentation ($m_i/m_e=25$, $T_i=T_e$, $M_i = u_i/v_{{\rm th},i} = 3.0$, $k_{\rm crit} d_i = 3.0$, zero $m=1$ slippage):**
     - Imposed **ion-overlapping** $B_e$ ($k_{\rm seed} d_e = 0.30 \Rightarrow k_{\rm seed} d_i = 1.50$, mimicking coalesced electron-Weibel filaments) accelerates onset up to $6\times$ and amplifies the saturated ion-band magnetic energy ($k d_i < 2.8$ in 1D, $k d_i < 3.0$ in 2D):
       - In 1D3V ($t_{\rm end}=2000\,\omega_{pe}^{-1}$): $\beta_{i,\rm pk}^{-1}$ rises from $4.20\times 10^{-3}$ ($\beta_{e,0}^{-1}=0$) to $9.05\times 10^{-3}$ ($2.15\times$ at $\beta_{e,0}^{-1}=3\times 10^{-3}$) and $1.89\times 10^{-2}$ ($4.51\times$ at $\beta_{e,0}^{-1}=10^{-2}$, with peak downshifting from $k_w d_i = 1.47 \to 0.98$ and $\Delta_i$ dropping to $7.37$ vs. $8.52$).
       - In 2D3V TSC ($t_{\rm end}=600\,\omega_{pe}^{-1}$, isotropic 2D tangled $B_z$): $\beta_{i,\rm pk}^{-1}$ rises from $3.03\times 10^{-3}$ ($\beta_{e,0}^{-1}=0$) to $1.45\times 10^{-2}$ ($4.78\times$ at $\beta_{e,0}^{-1}=3\times 10^{-3}$) and $1.65\times 10^{-2}$ ($5.46\times$ at $\beta_{e,0}^{-1}=10^{-2}$); at $\beta_{e,0}^{-1}=3\times 10^{-2}$ the seed starts above bounce-trapping saturation and decays to $2.45\times 10^{-2}$ while strongly isotropizing ions ($\Delta_i: 9.23 \to 6.22$).
     - Imposed **purely electron-scale** $B_e$ ($k_{\rm seed} d_e = 1.20 \Rightarrow k_{\rm seed} d_i = 6.0 > k_{\rm crit} d_i$, outside the ion-Weibel band) first decays by $5\times$–$6\times$ and leaves subsequent ion-band saturation essentially unchanged: $\beta_{i,\rm pk}^{-1} = 3.02\times 10^{-3}, 4.83\times 10^{-3}, 3.88\times 10^{-3}$ for $\beta_{e,0}^{-1} = 3\times 10^{-3}, 10^{-2}, 3\times 10^{-2}$ (vs. $4.20\times 10^{-3}$ at $\beta_{e,0}^{-1}=0$; $\Delta_{i,\rm end} = 8.41$–$8.51$ vs. $8.52$).
   - **Shear-driven ablation ($m_i/m_e=25$, $S_0=0.5$):** When box-scale $m=1$ slippage is subdominant (1D3V, $L/d_i=16$, $m=1$ = $4.29\times 10^{-2}$), imposing $\beta_{e,0}^{-1}=0.02$ at $k_{\rm seed} d_e=0.30$ (starting $\sim 2.9\times$ above unseeded $m\ge 2=6.87\times 10^{-3}$, then amplifying $8.9\times$ to $0.178$) suppresses $m=1$ by $3.4\times$ ($1.27\times 10^{-2}$) and boosts the $m\ge 2$ ion-filamentation band by **$26\times$** ($6.87\times 10^{-3} \to 1.78\times 10^{-1}$, $k_{\rm pk} d_i = 1.18$ matching the unscreened dispersion peak $1.16$). Suppressing EM fields during the electron stage (`damp_B_until=180` in 2D at $L/d_i=8$, `260` in 1D at $L/d_i=16$ — note this zeroes all of $E_y$ as well as $\mathbf{B}, E_z$ while $t < t_{\rm damp}$, temporarily removing inductive Lenz drag and relaxing 2D $\nabla\cdot\mathbf{E}=\rho$) leaves more ion anisotropy unrelaxed ($\Delta_{i,\rm end} = 9.43$ vs. $7.01$ in 2D; $14.08$ vs. $12.37$ in 1D). Adding mild electron pitch-angle scattering (`nu_e_iso=0.03–0.05`) dramatically enhances slippage current and amplifies $m=1$ by $12\times$–$272\times$.

3. **Two-channel shear-driven scaling test — electron slippage ($m=1$) vs. ion filamentation ($m\ge 2$):**
   Under continuous sinusoidal shear driving $\mathbf{a}(x) = a_0 \sin(2\pi x/L)\hat{\mathbf{y}}$ (matching Zhou et al. 2022 and Liu, Wu & Zhang 2026), differential phase mixing creates a coherent box-scale ($m=1$, $k=2\pi/L$) electron-slippage field (cf. Pusztai, Hanebring & Juno 2026, `arXiv:2606.27833`). Separating $m=1$ from the $m\ge 2$ ion-filamentation band (all $\beta_i^{-1}$ normalized to **upstream ion thermal pressure** $P_{i,0} = n_0 m_i v_{{\rm th},i,0}^2$, unlike `ae81a5`'s electron-pressure normalization!) reveals:
   - **$m=1$ slippage scaling:** $\beta_{m=1}^{-1} \sim \mu^{-2} (L/d_i)^{-2} M_i^2$. Measured exponents: $(L/d_i)^{-1.83\pm 0.03}$ ($R^2=0.9996$) and $\mu^{-2.13\pm 0.03}$ ($R^2=0.9997$) in 1D3V; $(L/d_i)^{-2.07\pm 0.17}$ ($\tau=0.25$, $R^2=0.986$), $(L/d_i)^{-2.04\pm 0.31}$ ($\tau=0.50$, $R^2=0.956$), and $(L/d_i)^{-1.79\pm 0.56}$ ($\tau=1.00$) in 2D3V.
   - **Test of Zhou et al. (2022) ion-substituted scalings $\beta_{w,i}^{-1} \sim (L/d_i)^{-1/2} M_i^{1/4}$ and $k_w d_i \sim (L/d_i)^{-1/4} M_i^{1/8}$ — *NOT* obeyed in the simulated regime ($m_i/m_e=25$, $M_i \in [2.6, 16.2]$, $t v_{{\rm th},i}/L = 1.0$):**
     - **1D3V** ($L/d_i \in [8,64]$, $k_y=0$ only): $m\ge 2$ ($kd_i<5$) yields $(L/d_i)^{-0.46\pm 0.03}$ ($R^2=0.989$, close to $-1/2$), **but** $S_0$-scaling is $+2.87\pm 0.42$ ($M_{i,\max}^{+3.10\pm 0.95}$, decisively rejecting $+1/4$), and $\langle k\rangle_{m\ge 2} d_i$ gives $(L/d_i)^{+0.07\pm 0.08} S_0^{-0.14\pm 0.10}$ (flat, rejecting $(-1/4,+1/8)$).
     - **2D3V** ($L/d_i \in [8,20]$, $x$–$y$ shear plane): As $m=1$ slippage drops like $(L/d_i)^{-2}$, it **crosses below** the $m\ge 2$ ion-filamentation band between $L/d_i=16$ and $L/d_i=20$ (at $L/d_i=20$, pure even mode $(2,0)=0.1163$ at $k_w d_i=0.63$ dominates $(1,0)=0.0742$ by $1.57\times$, and $m\ge 2$ exceeds $m=1$ by $2.12\times$, flipping $\Delta_{e,\rm end}$ from $-0.45$ to $+0.11$; strictly excluding only $(1,0)$ gives $m\ge 2 = 0.231$, with $(3,0)=0.0159$ only $6.9\%$ of it). Consequently, $\beta_{m\ge 2}^{-1}$ at $\tau=1$ **increases** as $(L/d_i)^{+2.67\pm 0.24}$ ($R^2=0.984$; constant-$\Delta x$ $L/d_i=8$–$16$: $+2.44\pm 0.34$) — opposite in sign to $-1/2$ — while $k_w d_i$ drops steeply as $(L/d_i)^{-0.89\pm 0.23}$ (mean) / $-0.92\pm 0.41$ (peak). In the 2D $S_0$ scan at $L/d_i=8$, raw $m\ge 2$ gives $S_0^{+2.55\pm 0.93}$, **but** direct 2D FFT shows third-harmonic $(3,0)$ slippage contamination (`95%` at relativistic $S_0=2.0$, $49$–$51\%$ at $S_0=0.25, 1.0$); dropping $S_0=2.0$ yields $+1.12\pm 0.93$ (`m2_pk`: $+0.95\pm 0.26$), excluding $(3,0)$ yields $+1.46\pm 0.28$ ($R^2=0.93$; $S_0\le 1.0$: $+1.16\pm 0.50$), and 1D non-relativistic $S_0\in[0.15,0.75]$ gives $+1.93\pm 0.46$ — all still well above $+0.25$ (with $k_w d_i \sim S_0^{+0.004\pm 0.08}$).

---

## 2. Equations, Units, and Definitions

Normalized Heaviside–Lorentz units: $c = \varepsilon_0 = \mu_0 = m_e = |q_e| = q_i = n_0 = 1$, so $\omega_{pe}=1$, $d_e=1$, $m_i=\mu\equiv m_i/m_e$, $\omega_{pi}=\mu^{-1/2}$, $d_i=\mu^{1/2}$. Thermal speeds are $v_{{\rm th},s} = \sqrt{T_s/m_s}$ (matching Zhou et al. 2022 and `ae81a5`). Shear driving uses a species-independent body acceleration:
$$\mathbf{a}_{\rm ext}(x) = a_0 \sin\!\left(\frac{2\pi x}{L}\right)\hat{\mathbf{y}}, \qquad a_0 = S_0 \pi^2 \frac{v_{{\rm th},e} v_{{\rm th},i}}{L}.$$
Note that in `ae81a5` / `arXiv:2602.10447` (Liu, Wu & Zhang 2026), the driving amplitude is written $a_0 = S_0 v_{{\rm th},i} v_{{\rm th},e} / L$ with $S_0 = 0.5\pi^2 \approx 4.93$, matching our $S_0 = 0.5$ directly. Furthermore, in `ae81a5`, their reported $\beta_{w,i}^{-1}$ is normalized to **electron** thermal pressure $P_{e,0} = m_e n_e v_{{\rm th},e}^2$, whereas PC-005927 explicitly defines $\beta_{w,i}^{-1}$ using **upstream ion thermal pressure**:
$$\beta_{w,i}^{-1} \equiv \frac{\langle B^2/2 \rangle}{n_0 m_i v_{{\rm th},i,0}^2} = \frac{\langle B^2/2 \rangle}{P_{i,0}}.$$
All values reported here use $P_{i,0}$ (equal to $P_{e,0}$ when $T_i=T_e$; factor $1/25$ smaller when $T_i/T_e=25$). Global pressure anisotropy is $\Delta_{s,\rm glob} = \langle P_{s,yy}\rangle / [\tfrac{1}{2}(\langle P_{s,xx}\rangle+\langle P_{s,zz}\rangle)] - 1$.

### 2.1 Analytical Electron-Screening Scaling & Slippage Scaling

**Exact transverse filamentation dispersion ($\mathbf{k}=k\hat{\mathbf{x}}$, symmetric beams $\pm u_i\hat{\mathbf{y}}$, static isotropic electrons):**
$$g^2 + k^2 c^2 + \omega_{pi}^2\!\left[1 - \left(1+\frac{u_i^2}{v_{{\rm th},i}^2}\right)\!\left(1-\sqrt{\pi}\,y_i\,\mathrm{erfcx}(y_i)\right)\right] + f_e\,\omega_{pe}^2 \sqrt{\pi}\,y_e\,\mathrm{erfcx}(y_e) = 0,$$
where $g=\gamma$ ($\omega=ig$), $y_s = g/(\sqrt{2}\,k v_{{\rm th},s})$, and $f_e \in [0,1]$ parameterizes electron cross-field screening ($f_e=1$: unmagnetized kinetic electrons; $f_e\to 0$: magnetically frozen electrons with $k\rho_e \ll 1$, $g\ll\Omega_{ce}$). Note that because $\mathbf{k}\perp\hat{\mathbf{y}}$, the symmetric counter-streaming distribution $\tfrac{1}{2}[M(v_y-u_i)+M(v_y+u_i)]$ reduces identically to the bi-Maxwellian expression with $T_{i,y}^{\rm eff}/T_{i,x} = 1 + \Delta_i$, $\Delta_i = u_i^2/v_{{\rm th},i}^2$.

For weak anisotropy ($\Delta_i \ll 1$, $y_e \ll y_i \ll 1$), unmagnetized electron Landau damping adds to ion damping with relative weight $(\omega_{pe}^2/v_{{\rm th},e})/(\omega_{pi}^2/v_{{\rm th},i}) = \sqrt{\mu T_i/T_e}$, giving total damping factor $1 + \sqrt{\mu T_i/T_e}$ (approaching $\sqrt{\mu T_i/T_e}$ for $\mu T_i/T_e \gg 1$):
$$g(k) \approx \sqrt{\frac{2}{\pi}}\,\frac{v_{{\rm th},i}}{c}\,\frac{1}{1 + \sqrt{\mu T_i/T_e}}\,(k d_i)\left(\Delta_i - k^2 d_i^2\right)\omega_{pi},$$
maximized at $k_w d_i = \Delta_i^{1/2}/\sqrt{3}$ with
$$\frac{\gamma_{\max}^{\rm unmag\,e}}{\omega_{pi}} \approx \frac{2}{3\sqrt{3}}\sqrt{\frac{2}{\pi}}\,\Delta_i^{3/2}\,\frac{v_{{\rm th},i}}{c}\,\frac{1}{1 + \sqrt{\mu T_i/T_e}} = \frac{1}{1 + \sqrt{\mu T_i/T_e}}\,\frac{\gamma_{\max}^{\rm mag\,e}}{\omega_{pi}}.$$
Exact numerical verification from `theory_check.py` / `data/validation.json` ($\Delta_i=0.05$, $T_i=T_e$, $v_{{\rm th},e}=0.25c$):

| $\mu = m_i/m_e$ | $\gamma_{\max}^{\rm unmag\,e}/\omega_{pi}$ | $\gamma_{\max}^{\rm mag\,e}/\omega_{pi}$ | Ratio | $1 + \sqrt{\mu}$ |
|---:|---:|---:|---:|---:|
| 25 | $2.841\times 10^{-5}$ | $1.669\times 10^{-4}$ | 5.87 | 6.00 |
| 100 | $7.771\times 10^{-6}$ | $8.345\times 10^{-5}$ | 10.74 | 11.00 |
| 400 | $2.039\times 10^{-6}$ | $4.173\times 10^{-5}$ | 20.46 | 21.00 |
| 1836 | $4.563\times 10^{-7}$ | $1.948\times 10^{-5}$ | 42.68 | 43.85 |

Inserting $f_{\rm scr} = \mu^{-1/2}\sqrt{T_e/T_i}$ into Eqs. (14)–(27) of Zhou et al. (2022) ($\alpha=3/2, \kappa=2, \nu=1/2$) gives, for **unmagnetized** electrons in the asymptotic weak-shear pre-plateau regime:
$$\beta_{w,i}^{-1} \sim \mu^{1/4}\!\left(\frac{T_i}{T_e}\right)^{1/4}\!\left(\frac{L}{d_i}\right)^{-1/2} \hat{a}_{0,i}^{1/4}, \qquad k_w d_i \sim \mu^{1/8}\!\left(\frac{T_i}{T_e}\right)^{1/8}\!\left(\frac{L}{d_i}\right)^{-1/4} \hat{a}_{0,i}^{1/8}.$$
For strong drift ($M_i=3$, $T_i=T_e$), reducing $f_e: 1 \to 0$ raises $\gamma_{\max}/\omega_{pi}$ from $0.0342 \to 0.0841$ ($\mu=25$) and $0.0116 \to 0.0421$ ($\mu=100$), while shifting $k_{\max} d_i$ down from $1.60 \to 1.16$ ($\mu=25$) and $1.67 \to 1.16$ ($\mu=100$).

**$m=1$ electron-slippage field scaling:** When electrons phase-mix faster than ions under sinusoidal forcing, the net differential flow $J_y = e n (U_{i,y}-U_{e,y})$ generates $B_z(x)$ via $\partial_x B_z = -J_y$ while Lenz's-law inductive $E_y \sim (\gamma/k_1) B_z \sim (m_e/e)\partial_t U_e$ keeps electrons dragged near $U_i$, yielding $B_{\rm slip} \sim m_e U_i / [e(L/2\pi)]$ and hence
$$\beta_{\rm slip}^{-1} = \frac{B_{\rm slip}^2/2}{n_0 m_i v_{{\rm th},i}^2} \sim \left(\frac{m_e}{m_i}\right)^2 \left(\frac{L}{d_i}\right)^{-2} M_i^2.$$
*(In 1D3V at fixed $\tau=1$, both exponents match within ~0.15: $L/d_i$ slope $-1.835$, $\mu$ slope $-2.135$.)*

---

## 3. Code Validation (`data/validation.json`)

- **Exact discrete charge conservation** (`--dump_gauss 1`, smooth=0):
  - 1D3V TSC (`Nx=64, ppc=256`): $\max|\nabla\cdot\mathbf{E}-\rho| = 3.64\times 10^{-15}$, $\Delta E/E_0 = 8.38\times 10^{-5}$.
  - 2D3V TSC (`32x32, ppc=64`): $\max|\nabla\cdot\mathbf{E}-\rho| = 3.79\times 10^{-15}$, $\Delta E/E_0 = 2.45\times 10^{-4}$.
  - 2D3V CIC (`32x32, ppc=64`): $\max|\nabla\cdot\mathbf{E}-\rho| = 2.43\times 10^{-15}$, $\Delta E/E_0 = 1.28\times 10^{-3}$.
  - *(Note: in shear-driven runs `shear_mode=1`, `dE_rel` in CSVs reflects continuous work injected by $\mathbf{a}_{\rm ext}$, not numerical drift; all force-free `shear_mode=0` runs conserve energy to $6.5\times 10^{-5}$–$3.2\times 10^{-3}$.)*
- **Linear pair-plasma bi-Maxwellian Weibel dispersion** (`vthe=0.10, T_y/T_x=4, k d_e = 0.7854`, eigenmode initialized with `seed_ey_ratio = g/k = 0.07465`): $\gamma_{\rm PIC} = 0.05950\,\omega_{pe}$ vs. exact Fried–Conte $\gamma_{\rm th} = 0.05863\,\omega_{pe}$ (**$1.48\%$ error**).
- **Linear ion filamentation dispersion** (`mi/me=25, vthe=0.15, vthi=0.03, u_i=0.09, k d_i = 1.963`, unseeded eigenmode fit on $t \in [450, 700]\,\omega_{pe}^{-1}$): $\gamma_{\rm PIC}/\omega_{pi} = 0.01620$ vs. unmagnetized-electron theory $0.01918$ (vs. magnetically frozen $f_e=0$: $0.03773$).
- **Pair-plasma Zhou et al. (2022) benchmark** (`data/exp2_pair_L_scan.csv`, $m_i/m_e=1, S_0=0.2, \Delta x=0.5\,d_e, \mathrm{ppc}=512, \mathrm{TSC}$):
  Over $L/d_e \in \{32, 64, 128, 256\}$, $\beta_{\rm sat}^{-1}(\tau=1.0)$ decreases as $1.85\times 10^{-2}, 5.38\times 10^{-3}, 5.01\times 10^{-3}, 3.23\times 10^{-3}$, giving log–log slope **$-0.77 \pm 0.24$** ($R^2 = 0.84$), consistent with Zhou et al. (2022)'s pre-plateau scaling $-0.75$. (2D pair check at $L/d_e=64, S_0=0.2$: $\Delta_{e,\max} = 0.137$ vs. $0.163$ in 1D; late-time $\beta_e^{-1} = 4.95\times 10^{-2}$.)

---

## 4. Results

![Controlled pre-magnetized electron ablation and kinetic dispersion](figures/fig1_ablation_and_dispersion.png)

### 4.1 Controlled Pre-Magnetized Electron Ablations (`data/exp1_1d_ablation.csv`, `exp3_2d_beam_ablation.csv`, `exp2_1d_shear_ablation.csv`, `exp3_2d_shear_ablation.csv`)

**Table 1A — 1D3V beam-driven ablation ($m_i/m_e=25, M_i=3.0, L=64\,d_e=12.8\,d_i, \mathrm{ppc}=512, \mathrm{TSC}, t_{\rm end}=2000\,\omega_{pe}^{-1}$, ion band $k d_i < 2.8$):**

| Case | $\beta_{e,0}^{-1}$ | $k_{\rm seed} d_i$ | $\rho_{e,0} k_{\rm seed}$ | $\beta_{i,\rm min}^{-1}$ | $\beta_{i,\rm pk}^{-1}$ | $t_{\rm pk}\,\omega_{pe}$ | $k_{\rm pk} d_i$ | $\Delta_{i,\rm end}$ | $\Delta E/E_0$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `b0` | 0 | — | $\infty$ | $5.20\times 10^{-5}$ | $4.20\times 10^{-3}$ | 1900 | 1.47 | 8.52 | $9.2\times 10^{-5}$ |
| `b1e-4` | $10^{-4}$ | 1.50 | 21.1 | $1.24\times 10^{-4}$ | $3.61\times 10^{-3}$ | 2000 | 0.98 | 8.27 | $1.2\times 10^{-4}$ |
| `b3e-4` | $3\times 10^{-4}$ | 1.50 | 12.2 | $2.53\times 10^{-4}$ | $3.63\times 10^{-3}$ | 500 | 1.47 | 8.37 | $6.5\times 10^{-5}$ |
| `b1e-3` | $10^{-3}$ | 1.50 | 6.69 | $7.95\times 10^{-4}$ | $4.52\times 10^{-3}$ | 300 | 1.47 | 8.27 | $1.2\times 10^{-4}$ |
| `b3e-3` | $3\times 10^{-3}$ | 1.50 | 3.86 | $2.59\times 10^{-3}$ | $9.05\times 10^{-3}$ | 260 | 1.47 | 7.96 | $8.3\times 10^{-5}$ |
| `b1e-2` | $10^{-2}$ | 1.50 | 2.11 | $9.00\times 10^{-3}$ | $1.89\times 10^{-2}$ | 260 | 0.98 | 7.37 | $1.1\times 10^{-4}$ |
| `ks0.6_b1e-2` | $10^{-2}$ | 3.00 | 4.23 | $2.44\times 10^{-4}$ | $7.29\times 10^{-3}$ | 1800 | 1.47 | 8.37 | $1.6\times 10^{-4}$ |
| `ks1.2_b3e-3` | $3\times 10^{-3}$ | 6.00 | 15.4 | $5.96\times 10^{-5}$ | $3.02\times 10^{-3}$ | 1760 | 1.96 | 8.49 | $1.2\times 10^{-4}$ |
| `ks1.2_b1e-2` | $10^{-2}$ | 6.00 | 8.46 | $5.16\times 10^{-5}$ | $4.83\times 10^{-3}$ | 2000 | 1.47 | 8.51 | $2.5\times 10^{-4}$ |
| `ks1.2_b3e-2` | $3\times 10^{-2}$ | 6.00 | 4.88 | $6.60\times 10^{-5}$ | $3.87\times 10^{-3}$ | 1000 | 1.96 | 8.41 | $6.5\times 10^{-4}$ |

*(Note: in `ks1.2_*` cases, the Gaussian seed tail inside $k d_i < 2.8$ is $1.8\times 10^{-7}$–$1.8\times 10^{-6}$, while total $\beta_i^{-1}$ first drops from $10^{-2} \to 2.09\times 10^{-3}$ before ion modes regrow.)*

**Table 1B — 2D3V TSC beam-driven ablation ($m_i/m_e=25, M_i=3.0, L=40\,d_e=8\,d_i, 48^2, \mathrm{ppc}=48, t_{\rm end}=600\,\omega_{pe}^{-1}$, isotropic 2D tangled $B_z$, ion band $k d_i < 3.0$):**

| $\beta_{e,0}^{-1}$ | $\beta_{i,\rm init}^{-1}$ | $\beta_{i,\rm pk}^{-1}$ | $k_{\rm pk} d_i$ | $\beta_{i,\rm end}^{-1}$ | $\Delta_{i,\rm end}$ | $\Delta E/E_0$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0 | $3.03\times 10^{-3}$ | 0.79 | $3.03\times 10^{-3}$ | 7.98 | $2.87\times 10^{-3}$ |
| $3\times 10^{-3}$ | $3.00\times 10^{-3}$ | $1.45\times 10^{-2}$ | 1.57 | $1.45\times 10^{-2}$ | 7.34 | $3.18\times 10^{-3}$ |
| $10^{-2}$ | $1.00\times 10^{-2}$ | $1.65\times 10^{-2}$ | 1.57 | $1.65\times 10^{-2}$ | 7.14 | $3.09\times 10^{-3}$ |
| $3\times 10^{-2}$ | $3.00\times 10^{-2}$ | $3.00\times 10^{-2}$ | 1.57 | $2.45\times 10^{-2}$ | 6.22 | $3.15\times 10^{-3}$ |

*(Shear-driven ablations confirm the same physics: in 1D3V at $L/d_i=16, S_0=0.5$, `beta_e_seed=0.02` starts $\sim 2.9\times$ above unseeded $m\ge 2$ and amplifies $8.9\times$ to $0.178$ while dropping $m=1$ from $4.29\times 10^{-2}\to 1.27\times 10^{-2}$; at `nu_e_iso=0.03`, $m=1$ surges to $11.66$. In 2D3V at $L/d_i=8, S_0=0.5$, `damp_B_until=180` — zeroing $\mathbf{B}, E_y, E_z$ while $t<180$, so inductive Lenz drag is suppressed during that window — raises $\Delta_{i,\rm end}$ from $7.01 \to 9.43$ and $m\ge 2$ from $1.82\times 10^{-2} \to 3.90\times 10^{-2}$, while `S0.5_seed0.02` leaves $m\ge 2$ unchanged at $0.0181$ vs. $0.0182$, just as at $S_0=1.0$ where the huge $m=1$ field $3.54$ overwhelms `beta_e_seed=0.02`.)*

---

### 4.2 Scaling Tests Against $(L/d_i)^{-1/2} M_i^{1/4}$ and $k_w d_i \sim (L/d_i)^{-1/4} M_i^{1/8}$

![Scaling tests separating m=1 slippage from m>=2 ion filamentation](figures/fig2_scaling_tests.png)

**Table 2A — 2D3V TSC scale-separation scan ($m_i/m_e=25, S_0=0.5, T_i=T_e, \tau=t v_{{\rm th},i}/L=1.0$; $k_{\rm cut} d_i = 6.0$):**

| $L/d_i$ | Grid, $\Delta x/d_e$, ppc | $\beta_{m=1}^{-1}$ ($\tau=0.25$) | $\beta_{m=1}^{-1}$ ($\tau=1$) | $\beta_{m\ge 2}^{-1}$ ($\tau=0.5$) | $\beta_{m\ge 2}^{-1}$ ($\tau=1$) | $k_{\rm pk,pk} d_i$ | $\langle k\rangle_{m\ge 2} d_i$ | $M_{i,\max}$ | $\Delta_{e,\rm end}$ |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | $48^2$, 0.833, 48 | $1.75\times 10^{-2}$ | $5.62\times 10^{-1}$ | $4.56\times 10^{-2}$ | $1.82\times 10^{-2}$ | 1.57 | 2.80 | 10.75 | $-0.449$ |
| 12 | $72^2$, 0.833, 32 | $9.27\times 10^{-3}$ | $4.45\times 10^{-1}$ | $4.12\times 10^{-2}$ | $4.04\times 10^{-2}$ | 1.57 | 2.57 | 10.66 | $-0.352$ |
| 16 | $96^2$, 0.833, 32 | $4.58\times 10^{-3}$ | $2.62\times 10^{-1}$ | $4.63\times 10^{-2}$ | $1.01\times 10^{-1}$ | 1.18 | 1.72 | 9.57 | $-0.150$ |
| 20 | $100^2$, 1.000, 24 | $2.64\times 10^{-3}$ | $9.82\times 10^{-2}$ | $7.42\times 10^{-2}$ | **$2.08\times 10^{-1}$** | **0.63** | **1.24** | 7.03 | **$+0.109$** |

*(Top Fourier modes of $B_z(x,y)$ at $L/d_i=20, \tau=1$: $(m_x,m_y)=(2,0)\to 0.1163$, $(1,0)\to 0.0742$, $(4,0)\to 0.0222$, $(3,0)\to 0.0159$ (`6.9%` of $m\ge 2$), $(0,1)\to 0.0098$, $(1,-1)\to 0.0077$ — proving pure transverse even $m=2$ ion filamentation overtakes $m=1$ slippage! Note that `spectra.csv` bin `b=0` uses `llround(km/dk_bin)-1`, which bundles $(0,\pm 1)$ and $(\pm 1,\pm 1)$ into `m1_end`: negligible `<0.1%` at $L/d_i=8$, but `24%` of `m1_end` at $L/d_i=20$, where pure $(1,0)=0.0742$ vs. `b=0`=0.0982 and strict $m\ne(1,0), kd_i<6$ gives `0.231` vs. `0.208`.)*

**Table 2B — Fitted power-law exponents vs. Zhou et al. (2022) ion-substituted predictions (`data/summary.json`):**

| Scan (regime) | Quantity | Measured exponent ($\pm$ SE, $R^2$) | Naive Zhou22 | Slippage theory |
|---|---|---:|---:|---:|
| 1D $L/d_i\in[8,64]$ ($\mu=25, S_0=0.5$) | $\beta_{m=1}^{-1}$ | $-1.83 \pm 0.03$ ($0.9996$) | — | $-2.0$ |
| 1D $L/d_i\in[8,64]$ ($\mu=25, S_0=0.5$) | $\beta_{m\ge 2,kd_i<5}^{-1}$ | $-0.46 \pm 0.03$ ($0.989$) | $-0.50$ | — |
| 1D $L/d_i\in[8,64]$ ($\mu=25, S_0=0.5$) | $\langle k\rangle_{m\ge 2} d_i$ | $+0.07 \pm 0.08$ ($0.23$) | $-0.25$ | — |
| 1D $S_0\in[0.15,1.5]$ ($L/d_i=16$) | $\beta_{m\ge 2}^{-1}$ vs $S_0$ ($M_{i,\max}$) | $+2.87 \pm 0.42$ ($0.90$) / $+3.10\pm 0.95$ | $+0.25$ | $+2.0$ |
| 1D $\mu\in[16,100]$ ($L/d_i=16, \hat{a}_{0,i}=24.7$) | $\beta_{m=1}^{-1}$ | $-2.13 \pm 0.03$ ($0.9997$) | — | $-2.0$ |
| 1D $\mu\in[16,100]$ ($L/d_i=16, \hat{a}_{0,i}=24.7$) | $\beta_{m\ge 2}^{-1}$ | $-1.41 \pm 0.04$ ($0.998$) | — | — |
| 2D $L/d_i\in[8,20]$ ($\mu=25, S_0=0.5$) | $\beta_{m=1}^{-1}$ ($\tau=0.25$ / $0.5$ / $1$) | $-2.07\pm 0.17$ / $-2.04\pm 0.31$ / $-1.79\pm 0.56$ | — | $-2.0$ |
| 2D $L/d_i\in[8,20]$ ($\mu=25, S_0=0.5$) | $\beta_{m\ge 2}^{-1}$ ($\tau=1$) | **$+2.67 \pm 0.24$ ($0.984$)** | $-0.50$ | — |
| 2D $L/d_i\in[8,20]$ ($\mu=25, S_0=0.5$) | $\langle k\rangle_{m\ge 2} d_i$ / $k_{\rm pk,pk} d_i$ | $-0.89\pm 0.23$ / $-0.92\pm 0.41$ | $-0.25$ | — |
| 2D $S_0\in[0.25,2.0]$ ($L/d_i=8$, raw / ex-`(3,0)`) | $\beta_{m\ge 2}^{-1}$ vs $S_0$ | $+2.55\pm 0.93$ / $+1.46\pm 0.28$ ($0.93$) | $+0.25$ | $+2.0$ |
| 2D $S_0\in[0.25,1.0]$ ($L/d_i=8$, raw / ex-`(3,0)`) | $\beta_{m\ge 2}^{-1}$ vs $S_0$ | $+1.12\pm 0.93$ / $+1.16\pm 0.50$ ($0.85$) | $+0.25$ | $+2.0$ |
| 2D $S_0\in[0.25,2.0]$ ($L/d_i=8$) | $\langle k\rangle_{m\ge 2} d_i$ vs $S_0$ | $+0.004 \pm 0.08$ ($0.001$) | $+0.125$ | — |

*(**Important third-harmonic diagnostic for 2D $S_0$ scan:** Direct 2D FFT of `Bz_final.csv` at $L/d_i=8$ shows that the odd third-harmonic $(3,0)$ slippage mode carries `51.0%` ($S_0=0.25$), `17.4%` ($S_0=0.5$), `49.0%` ($S_0=1.0$), and **`95.4%`** ($S_0=2.0$, where `m30=4.741` vs. `m20=0.0018`, relativistic $M_{i,\max}=16.25, dE_{\rm rel}=283\times$) of the $m\ge 2$ band! Removing $(3,0)$ lowers the 2D $S_0$ slope from $+2.55\pm 0.93$ to $+1.46\pm 0.28$ ($S_0\le 1.0$: $+1.16\pm 0.50$; raw `m2_pk` for $S_0\le 1.0$: $+0.95\pm 0.26$), and non-relativistic 1D $S_0\in[0.15,0.75]$ gives $+1.93\pm 0.46$ ($R^2=0.85$) — still firmly above $+0.25$. By contrast, at $L/d_i=20$ (`S0=0.5`), $(3,0)$ is only `6.9%` of $m\ge 2$ while even $(2,0)=0.1163$ genuinely overtakes $(1,0)=0.0742$.)*

*(2D mass-ratio check at $L/d_i=8, \hat{a}_{0,i}=24.67$: raising $\mu: 25\to 64$ cuts $\beta_{m=1}^{-1}$ from $0.562\to 0.180$ ($\mu^{-1.21}$) and raises $\beta_{m\ge 2,\rm end}^{-1}$ from $0.0182\to 0.0294$ ($\mu^{+0.51}$), exhibiting the same slippage–filamentation anti-correlation seen vs. $L/d_i$. A 1D realistic-mass-ratio check at $\mu=1836, T_i/T_e=25, L/d_i=12$ (`--order 1` CIC, `ppc=128`) up to $\tau=0.77$ shows $m=1$ suppressed to $1.40\times 10^{-6}$ while $m\ge 2$ peaks at $k_{\rm pk} d_i = 9.42$, qualitatively echoing `ae81a5`'s $k d_i \sim 8$, though still in early growth because of the $1 + \sqrt{\mu T_i/T_e}$ screening slowdown.)*

*(Note on `exp2_1d_L_scan.csv` $L/d_i=64$: that run used `ppc=128` vs. `256` at $8,16,32$, which raised the $k d_i > 10$ noise floor to $1.74\times 10^{-2}$ — which is why we filtered to $k d_i < 5.0$ for the 1D $L/d_i$ fit.)*

---

## 5. Convergence & Sensitivity (`data/exp4_convergence.csv`)

![2D Bz spatial structure, band evolution, and convergence](figures/fig3_2d_structure_and_convergence.png)

All runs below are 2D3V at $m_i/m_e=25, L/d_i=8, L=40\,d_e, S_0=1.0, \tau=1.0$ (baseline: $48^2$, $\Delta x=0.833\,d_e$, $\mathrm{ppc}=48$, `dt_fac=0.45`, TSC `order=2`, `smooth=0`):

| Run | $\beta_{m=1}^{-1}$ | $\beta_{m\ge 2}^{-1}$ ($kd_i<6$) | $k_{\rm pk} d_i$ | $\langle k\rangle_{m\ge 2} d_i$ | $M_{i,\max}$ | $\Delta_{i,\rm end}$ | $\Delta_{e,\rm end}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Baseline (`48^2, ppc=48, dt=0.45, TSC`) | 3.543 | 0.121 | 2.36 | 2.88 | 14.84 | 4.83 | $-0.610$ |
| `ppc=24` | 3.797 | 0.171 | 2.36 | 3.03 | 14.68 | 5.88 | $-0.585$ |
| `ppc=96` (finer) | 3.837 | 0.235 | 2.36 | 2.35 | 14.92 | 4.69 | $-0.588$ |
| `Nx=64` ($\Delta x=0.625$, finer) | 3.838 | 0.156 | 2.36 | 2.51 | 14.90 | 4.48 | $-0.588$ |
| `dt_fac=0.225` ($\Delta t/2$, finer) | 3.694 | 0.157 | 2.36 | 2.63 | 14.83 | 4.90 | $-0.600$ |
| `order=1` (CIC) | 3.749 | 0.098 | 2.36 | 2.99 | 14.76 | 4.24 | $-0.596$ |
| `smooth=1` (binomial $J$) | 3.273 | 0.111 | 2.36 | 2.85 | 14.89 | 5.13 | $-0.628$ |
| `seed=2` (`99991`) | 4.201 | 0.187 | 2.36 | 2.58 | 14.80 | 4.48 | $-0.575$ |
| `seed=3` (`424242`) | 3.263 | 0.100 | 2.36 | 2.90 | 14.86 | 5.01 | $-0.620$ |
| `vthe=0.15` (fixed $S_0$, $P_{i,0}=0.0225$) | 2.770 | 0.073 | 1.57 | 2.98 | 20.51 | 8.34 | $-0.464$ |
| **Thermal noise floor (`S0=0`)** | **$3.4\times 10^{-5}$** | **$8.1\times 10^{-4}$** | 4.71 | 3.82 | 0.26 | $-0.007$ | $-0.005$ |

- Across the 3 independent seeds: $\beta_{m=1}^{-1} = 3.67 \pm 0.48$ ($\pm 13\%$), $\beta_{m\ge 2}^{-1} = 0.136 \pm 0.045$ ($\pm 33\%$). `Nx=64`, `dt/2`, `CIC`, and `smooth=1` all fall within this seed-variance band; `ppc=96` sits $\sim 2\sigma$ above baseline on $m\ge 2$ (`0.235`), indicating finite residual stochasticity in the $m\ge 2$ amplitude while $M_{i,\max} = 14.84 \pm 0.03$. **Important harmonic caveat:** at $L/d_i=8, S_0=1.0$, the invariant $k_{\rm pk} d_i = 2.36 = 3\times 2\pi/8$ across all 9 runs is the **odd $(3,0)$ slippage harmonic** (49.0% of $m\ge 2$ in the baseline `Bz_final.csv` FFT), not a free ion-Weibel wavenumber peak.
- Signal-to-noise vs. `S0=0`: $>10^5\times$ on $m=1$ and $150\times$–$290\times$ on $m\ge 2$.
- Fixed-$S_0$ thermal-speed check (`vthe=0.15` vs. `0.25`): $\beta_{\rm tot}^{-1}$ agrees to $11\%, 4.2\%, 2.4\%$ at $\tau = 0.25, 0.50, 0.75$ (and $19\%$ at $\tau=1.0$ due to mild relativistic factor $\gamma \approx 1.49$ at $U_i=0.74c$ for `vthe=0.25`).
- Early-run CIC pitfall documented: an initial unsmoothed 2D CIC (`order=1, ppc=32`) beam-ablation test suffered $3.6\%$ grid heating ($dE/E_0=0.036$) that inflated total `EB` via Nyquist modes ($k d_i \sim 20$); switching all 2D production runs to TSC (`order=2`) eliminated this completely ($dE/E_0 \le 3.2\times 10^{-3}$, $>100\times$ polarization purity $M_{B_z}/M_{B_{xy}}$).

---

## 6. Scope, Limitations, and Reproduction

- **Scope / what remains open:** All simulations are 1D3V (up to $m_i/m_e=1836$) or 2D3V in the $x$–$y$ shear plane ($m_i/m_e \in \{25, 64\}$, $L/d_i \le 20$, $T_i=T_e$, $M_i \in [2.6, 16.2]$, $t v_{{\rm th},i}/L \le 1.0$). We do **not** capture 3D out-of-plane drift-kink modes (estimated $\sim 10\times$ slower than ion filamentation onset in `ae81a5`), nor the deep asymptotic weak-shear, large-scale-separation limit ($M_i \ll 1$, $L/d_i \gtrsim 10^4$, $m_i/m_e=1836$ in 3D) where Zhou et al. (2022) Eq. (27) was formally derived. In addition, the $L/d_i=20$ 2D3V run used slightly coarser $\Delta x=1.0\,d_e, \mathrm{ppc}=24$ (though its high-$k$ noise median $3.84\times 10^{-4}$ matches $L/d_i=8$ and $16$).
- **Reproduction:**
  - Regenerate all analysis CSVs, `data/summary.json`, and figures from cached simulation outputs in `.tmp/pc005927/` (~10 s):
    ```bash
    bash submission/PC-005927/reproduce.sh
    ```
  - Re-compile `pic2d_fast.cpp` and re-run the entire simulation suite from scratch (~65 min on 4 CPU cores):
    ```bash
    bash submission/PC-005927/reproduce.sh --full
    ```

## 7. References (all opened and read directly)

1. Zhou, M., Zhdankin, V., Kunz, M. W., Loureiro, N. F., & Uzdensky, D. A. (2022), *Proc. Natl. Acad. Sci.* **119**, e2119831119 ([arXiv:2110.01134](https://arxiv.org/abs/2110.01134)).
2. Zhou, M., Zhdankin, V., Kunz, M. W., Loureiro, N. F., & Uzdensky, D. A. (2024), *Astrophys. J.* **960**, 12 ([arXiv:2308.01924](https://arxiv.org/abs/2308.01924)).
3. Hanebring, L., Juno, J., Hakim, A., TenBarge, J. M., & Pusztai, I. (2026), *J. Plasma Phys.* **92**(3), E79 ([arXiv:2601.10472](https://arxiv.org/abs/2601.10472)).
4. Liu, X., Wu, D., & Zhang, J. (2026), *Astrophys. J. Lett.* **1005**, L59 ([doi:10.3847/2041-8213/ae81a5](https://doi.org/10.3847/2041-8213/ae81a5); preprint [arXiv:2602.10447](https://arxiv.org/abs/2602.10447)).
5. Pusztai, I., Hanebring, L., & Juno, J. (2026), *Collisionless dynamo seeds from phase mixing-induced electron slippage* ([arXiv:2606.27833](https://arxiv.org/abs/2606.27833), abstract).
6. Bacchini, F., Pucci, F., Servidio, S., Valentini, F., & Matthaeus, W. H. (2026), *Turbulent Magnetogenesis and Large-scale Magnetic Dynamo Amplification in Ion–electron Plasmas* ([arXiv:2607.04437](https://arxiv.org/abs/2607.04437)).
