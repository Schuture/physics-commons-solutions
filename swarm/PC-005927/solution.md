# PC-005927: Influence of Pre-Magnetized Electrons on Ion Weibel Saturation Scalings in Shear-Driven Electron–Ion Magnetogenesis

**Recommended verdict:** `partial` (exact weak-anisotropy analytical screening theorem + validated 1D3V/2D3V electromagnetic PIC suite with control-separated pre-magnetized electron beam ablations, extended-time saturation diagnostics, and fixed-time finite-$L/d_i$ driven-shear diagnostics; testing whether the Zhou et al. 2022 ion-substituted saturation scalings hold in the true asymptotic ion-Weibel saturation regime remains open).

---

## 1. Summary of Findings

Using exact kinetic linear dispersion theory and a custom, charge-conserving C++/OpenMP 2D3V (and 1D3V) relativistic electromagnetic Particle-in-Cell (PIC) code (`pic2d_fast.cpp`: Yee FDTD, relativistic Boris pusher, Esirkepov 2001 quadratic B-spline/TSC current deposition; Gauss error $\le 3.8\times 10^{-15}$, force-free energy drift $\le 1.3\times 10^{-4}$ in 1D up to $t=4000\,\omega_{pe}^{-1}$ and $\le 3.2\times 10^{-3}$ in 2D at $t=600\,\omega_{pe}^{-1}$ rising to $1.6\times 10^{-2}$ at $t=4000\,\omega_{pe}^{-1}$, linear pair-Weibel growth error $1.48\%$), we address PC-005927 as follows:

1. **Analytical electron-screening theorem (exact weak-anisotropy limit, $\Delta_i \ll 1$):**
   Unmagnetized kinetic electrons suppress the ion Weibel growth rate by return-current Landau damping by a factor $[1 + \sqrt{m_i T_i / (m_e T_e)}]^{-1}$ relative to the magnetically frozen electron limit ($f_e = 0$), approaching $\sqrt{m_e T_e / (m_i T_i)}$ for $\mu T_i/T_e \gg 1$. Numerically solving the exact Fried–Conte dispersion relation at $\Delta_i = 0.05$, $T_i = T_e$ confirms $\gamma_{\max}^{\rm mag\,e} / \gamma_{\max}^{\rm unmag\,e} = 5.87, 10.74, 20.46, 42.68$ for $\mu \equiv m_i/m_e = 25, 100, 400, 1836$ (vs. $1 + \sqrt{\mu} = 6.00, 11.00, 21.00, 43.85$). Substituting the asymptotic screening factor into the Zhou et al. (2022) scaling framework predicts that **unmagnetized** electrons *boost* $\beta_{w,i}^{-1}$ by $\mu^{+1/4}(T_i/T_e)^{1/4}$ and $k_w d_i$ by $\mu^{+1/8}(T_i/T_e)^{1/8}$ (relative to naive $e \to i$ substitution), whereas **pre-magnetizing** electrons ($f_e \to 0$) removes that Landau damping and pulls the scaling back toward $(L/d_i)^{-1/2} M_i^{1/4}$ and $(L/d_i)^{-1/4} M_i^{1/8}$.

2. **Scale-selective causal effect of pre-magnetized electron-stage fields $B_e$ (control-separated and extended-time beam ablations):**
   In collisionless beam-driven ion filamentation ($m_i/m_e=25$, $T_i=T_e$, $M_i = u_i/v_{{\rm th},i} = 3.0$, $k_{\rm crit} d_i = 3.0$, zero $m=1$ slippage), separating the persisting imposed seed via matched **no-beam (`u_beam_i=0`) controls** and extending unseeded baselines to $t_{\rm end}=4000\,\omega_{pe}^{-1}$ shows that an imposed **ion-overlapping** $B_e$ ($k_{\rm seed} d_e = 0.30 \Rightarrow k_{\rm seed} d_i = 1.50$) primarily produces strong **onset acceleration**, with only a modest newly grown amplitude gain in 1D and no demonstrated saturated gain in 2D:
   - **1D3V beam ablation (`data/rev_1d_beam_controls.csv`, ion band $k d_i < 2.8$):**
     - Extending the unseeded `b0` baseline from $t=2000$ to $t=4000\,\omega_{pe}^{-1}$ shows it was still slowly rising at $t=2000$ ($4.30\times 10^{-3}$, vs. $4.20\times 10^{-3}$ in the original 4-thread run) and genuinely plateaus at a peak of **$6.18\times 10^{-3}$** at $t=3850$ ($6.08\times 10^{-3}$ at $t=4000$, $t\in[3500,4000]$ mean $5.98\times 10^{-3}$, $\Delta E/E_0=1.25\times 10^{-4}$).
     - Matched no-beam (`u_beam_i=0`) controls reveal that 1D magnetostatic seed modes persist strongly without ion beams: for $\beta_{e,0}^{-1}=10^{-2}$ ($k_{\rm seed} d_i=1.5$), the control still holds **$7.92\times 10^{-3}$** at $t=260$ and $6.93\times 10^{-3}$ at $t=300$ ($6.22\times 10^{-3}$ mean over $t\in[1500,2000]$), compared with the raw beam peak $1.89\times 10^{-2}$ at $t=260$. Subtracting the matched control $\Delta\beta_i^{-1}(t) \equiv \beta_{i,\rm beam}^{-1}(t)-\beta_{i,\rm ctrl}^{-1}(t)$ yields newly grown ion-driven peaks of:
       - $\beta_{e,0}^{-1}=10^{-3}$: $\Delta\beta_i^{-1}=3.89\times 10^{-3}$ ($0.91\times$ vs. `b0` at $t\le 2000$, $0.63\times$ vs. saturated `b0` at $t\le 4000$ — faster onset only, no added amplitude);
       - $\beta_{e,0}^{-1}=3\times 10^{-3}$: control $2.23\times 10^{-3}$ at $t=260$ $\Rightarrow$ newly grown peak **$6.81\times 10^{-3}$** ($1.59\times$ vs. `b0` at $t\le 2000$, **$1.10\times$** vs. saturated `b0` at $t\le 4000$; late-time $t\in[1500,2000]$ excess $5.06\times 10^{-3}$, $0.85\times$ of `b0` plateau);
       - $\beta_{e,0}^{-1}=10^{-2}$: newly grown excess **$1.10\times 10^{-2}$** at $t=260$ (peak excess **$1.14\times 10^{-2}$** at $t=200$; late-time plateau excess **$8.35\times 10^{-3}$**), i.e., **$2.56\times$** ($2.65\times$ peak excess) vs. `b0` at $t\le 2000$ and **$1.78\times$** ($1.84\times$ peak excess; **$1.40\times$** late plateau) vs. saturated `b0` at $t\le 4000$ — substantially below the raw $4.51\times$ peak ratio. Genuine added ion free-energy extraction is independently confirmed by ion anisotropy relaxation ($\Delta_i$ drops by $1.60$ at $\beta_{e,0}^{-1}=10^{-2}$ and $1.00$ at $3\times 10^{-3}$, vs. $0.69$ in saturated `b0` at $t=4000$), together with $\sim 15\times$ faster onset to peak ($t=260$ vs. $3850$).
     - Imposed **purely electron-scale** $B_e$ ($k_{\rm seed} d_e = 1.20 \Rightarrow k_{\rm seed} d_i = 6.0 > k_{\rm crit} d_i$) produces a no-beam control indistinguishable from thermal noise ($\le 2.2\times 10^{-4}$ vs. $1.9\times 10^{-4}$ for `ctrl_b0`), decays by $5\times$–$6\times$, and leaves ion-band growth essentially unchanged ($3.02\times 10^{-3}$–$4.83\times 10^{-3}$ at $t\le 2000$, vs. $4.20\times 10^{-3}$–$4.30\times 10^{-3}$ unseeded).
   - **2D3V TSC beam ablation (`data/rev_2d_beam_extended.csv`, isotropic 2D tangled $B_z$, ion band $k d_i < 3.0$):**
     - Unlike 1D, the isotropic 2D seed decays rapidly without ion beams (`ctrl2d_b1e-2` drops from $1.0\times 10^{-2} \to 5.35\times 10^{-4}$ at $t=600 \to 3.07\times 10^{-4}$ at $t=2400$), so nearly all ion-band energy at $t\ge 600$ is newly grown.
     - However, extending the 2D beam runs past the original $t=600$ endpoint (where all runs were still growing, giving the transient $4.78\times$–$5.46\times$ raw ratios) shows that those early ratios were **onset acceleration**, not a saturated enhancement: by $t=2400$, $\beta_{e,0}^{-1}=3\times 10^{-3}$ reaches $3.79\times 10^{-2}$ (peaking at $3.84\times 10^{-2}$ at $t=2280$) and $10^{-2}$ reaches $4.04\times 10^{-2}$ ($4.01\times 10^{-2}$ control-subtracted), while unseeded `b0` grows $8.5\times$ from $2.75\times 10^{-3}$ ($t=600$) to $2.35\times 10^{-2}$ ($t=2400$, cutting the ratio to $1.61$–$1.72\times$) and continues to **$3.88\times 10^{-2}$ at $t=4000$** ($14.1\times$ its $t=600$ value, $\Delta_i=3.39$ vs. $5.08$–$5.18$ in the $t=2400$ seeded runs), catching up to the $t=2400$ seeded levels ($0.98$–$1.04\times$; $1.03\times$ control-subtracted). Because `b0` is still slowly rising at $t=4000$ (with $\Delta E/E_0 = 1.60\%$ numerical heating), we do **not** label the 2D final-step values as converged saturation levels and retract the earlier $4.78$–$5.46\times$ saturated-enhancement claim.
   - **Shear-driven ablations ($m_i/m_e=25$, $S_0=0.5$, fixed $\tau=1.0$):** In 1D3V ($L/d_i=16$), imposing $\beta_{e,0}^{-1}=0.02$ at $k_{\rm seed} d_e=0.30$ yields $m\ge 2 = 0.178$ at $\tau=1.0$ ($t=1600$) vs. $6.87\times 10^{-3}$ unseeded; a matched no-shear control retains $1.21\times 10^{-2}$ at $t=1600$, leaving $0.166$ newly grown ($24.2\times$ at fixed $\tau=1.0$) while suppressing $m=1$ by $3.4\times$. Suppressing EM fields during the electron stage (`damp_B_until`, which zeroes $\mathbf{B}, E_y, E_z$ while $t<t_{\rm damp}$) leaves more ion anisotropy unrelaxed at $\tau=1.0$ ($\Delta_{i,\rm end} = 9.43$ vs. $7.01$ in 2D; $14.08$ vs. $12.37$ in 1D), and mild electron pitch-angle scattering (`nu_e_iso=0.03–0.05`) amplifies $m=1$ slippage by $12\times$–$272\times$.

3. **Two-channel driven-shear diagnostics — fixed-time $\tau=1$ scaling vs. non-saturation under continuous forcing:**
   Under continuous sinusoidal shear driving $\mathbf{a}(x) = a_0 \sin(2\pi x/L)\hat{\mathbf{y}}$ (matching Zhou et al. 2022 and Liu, Wu & Zhang 2026), differential phase mixing generates a box-scale ($m=1$, $k=2\pi/L$) electron-slippage field (cf. Pusztai, Hanebring & Juno 2026, `arXiv:2606.27833`). Separating $m=1$ from the $m\ge 2$ band (all $\beta_i^{-1}$ normalized to **upstream ion thermal pressure** $P_{i,0} = n_0 m_i v_{{\rm th},i,0}^2$) shows:
   - **$m=1$ slippage scaling (fixed-drive $L/d_i$ and $\mu$ scaling vs. time-evolving drive-strength dependence):** At fixed drive strength, box-scale $m=1$ slippage scales approximately as $(L/d_i)^{-2}$ across $\tau\le 1$ and as $\mu^{-2}$ once electrons magnetize ($\tau\in[0.50,1.00]$): 1D3V fits give $(L/d_i)^{-1.83\pm 0.03}$ ($R^2=0.9996$, $L/d_i\in[8,64]$ at $\tau=1$; time-resolved $L/d_i\in[8,32]$ stays between $-2.15\pm 0.14$ and $-1.75\pm 0.04$ across $\tau=0.10\text{–}1.00$) and $\mu^{-2.13\pm 0.03}$ ($R^2=0.9997$ at $\tau=1$; time-resolved $\mu\in[16,100]$ transitions from early unmagnetized phase-mixing $\mu^{-1.12\pm 0.15}$ at $\tau=0.10$ and $\mu^{-1.45\pm 0.10}$ at $\tau=0.25$ to $\mu^{-1.93\pm 0.06}, \mu^{-2.05\pm 0.02}, \mu^{-2.15\pm 0.02}$ at $\tau=0.50, 0.75, 1.00$); 2D3V fits give $(L/d_i)^{-2.07\pm 0.17}$ ($\tau=0.25$), $(L/d_i)^{-2.04\pm 0.31}$ ($\tau=0.50$), and $(L/d_i)^{-1.79\pm 0.56}$ ($\tau=1.00$). By contrast, we **withdraw** the $M_i^2$ drive-strength scaling: across our driven scans, $\beta_{m=1}^{-1}$ does not follow $M_i^2$ (or $S_0^2$), instead displaying time-dependent, super-quadratic drive-strength exponents by $\tau=1$ ($S_0^{+2.95\pm 0.10}$ in 1D and $S_0^{+2.59\pm 0.13}$ in 2D in `data/summary.json`; against $M_{i,\max}$, $+3.45\pm 0.58$ and $+4.35\pm 1.37$). Time-resolved checks (`data/rev2_m1_slippage_scan.csv`, Section 4.4, Fig. 5) show the 1D $S_0\in[0.15,0.75]$ exponent drifting from $+1.87\pm 0.03$ ($\tau=0.10$) $\to +1.45\pm 0.09$ ($\tau=0.25$) $\to +2.29\pm 0.15$ ($\tau=0.50$) $\to +2.67\pm 0.03$ ($\tau=0.75$) $\to +2.75\pm 0.04$ ($\tau=1.00$; $+3.17\pm 0.16$ at $\tau=2.0$), and 2D $S_0\in[0.25,2.0]$ drifting from $+1.96\pm 0.04$ ($\tau=0.10$) $\to +2.32\pm 0.13$ ($\tau=0.25$) $\to +2.60\pm 0.12$ ($\tau=0.50$) $\to +2.61\pm 0.17$ ($\tau=1.00$), owing to electron cyclotron braking ($\Omega_{ce} t \gtrsim 1$, confirmed against the exact 1D linearized relativistic Vlasov–Maxwell solution), nonlinear suppression of ion phase mixing, relativistic electron inductive heating ($\langle\gamma_e\rangle$), and 2D micro-instability scattering.
   - **Fixed-time ($\tau = t v_{{\rm th},i}/L = 1.0$) $m\ge 2$ measurements — *NOT* saturated and *cannot* reject Zhou et al. (2022) saturation scalings:**
     - At fixed $\tau=1.0$ ($m_i/m_e=25$, $M_i \in [2.6, 16.2]$): 1D3V ($L/d_i\in[8,64]$) gives $\beta_{m\ge 2,kd_i<5}^{-1} \propto (L/d_i)^{-0.46\pm 0.03}$ and $S_0^{+2.87\pm 0.42}$ (moderate-drive $S_0\le 0.75$: $+1.93\pm 0.46$) with flat $\langle k\rangle_{m\ge 2} d_i \propto (L/d_i)^{+0.07\pm 0.08} S_0^{-0.14\pm 0.10}$; 2D3V ($L/d_i\in[8,20]$) shows $m\ge 2$ overtaking $m=1$ between $L/d_i=16$ and $20$ (at $L/d_i=20$, even mode $(2,0)=0.1163$ at $k_w d_i=0.63$ exceeds $(1,0)=0.0742$ by $1.57\times$, flipping $\Delta_{e,\rm end}$ from $-0.45$ to $+0.11$), yielding fixed-time $\tau=1$ trends $\beta_{m\ge 2}^{-1} \propto (L/d_i)^{+2.67\pm 0.24}$ and $\langle k\rangle_{m\ge 2} d_i \propto (L/d_i)^{-0.89\pm 0.23}$ (and in the 2D $L/d_i=8$ $S_0$ scan, excluding third-harmonic $(3,0)$ slippage contamination gives $S_0^{+1.46\pm 0.28}$, or $+1.16\pm 0.50$ for $S_0\le 1.0$).
     - **Extended-time non-saturation check (`data/rev_shear_extended.csv`, Fig. 4):** Extending the 1D3V runs to $\tau=2.5$–$3.0$ and 2D3V $L/d_i=8$ ($S_0=0.5, 1.0$) runs to $\tau=2.0$ demonstrates that under continuous body forcing in this supersonic, finite-$L/d_i$ regime, neither $m=1$ nor $m\ge 2$ has saturated by $\tau=1.0$: between $\tau=1$ and $\tau=2$, $\beta_{m\ge 2}^{-1}$ grows $3.6\times$–$25\times$ in 1D (up to $126\times$ by $\tau=2.7$) and $8.5\times$–$55.6\times$ in 2D (where at $S_0=1.0, \tau=2.0$, odd harmonic $(3,0)=5.30$ accounts for $95.3\%$ of $m\ge 2 = 5.56$), while the fixed-time 1D $S_0$ exponent drifts steadily from $+2.78\pm 0.39$ ($\tau=1.0$) to $+3.69\pm 0.37$ ($\tau=2.5$). **Consequently, these fixed-time driven-shear exponents characterize transient driven finite-size evolution and cannot by themselves reject the Zhou et al. (2022) ion-Weibel saturation scalings**, which remain open.

---

## 2. Equations, Units, and Definitions

Normalized Heaviside–Lorentz units: $c = \varepsilon_0 = \mu_0 = m_e = |q_e| = q_i = n_0 = 1$, so $\omega_{pe}=1$, $d_e=1$, $m_i=\mu\equiv m_i/m_e$, $\omega_{pi}=\mu^{-1/2}$, $d_i=\mu^{1/2}$. Thermal speeds are $v_{{\rm th},s} = \sqrt{T_s/m_s}$ (matching Zhou et al. 2022 and `ae81a5`). Shear driving uses a species-independent body acceleration:
$$\mathbf{a}_{\rm ext}(x) = a_0 \sin\!\left(\frac{2\pi x}{L}\right)\hat{\mathbf{y}}, \qquad a_0 = S_0 \pi^2 \frac{v_{{\rm th},e} v_{{\rm th},i}}{L}.$$
In Liu, Wu & Zhang (2026) (`arXiv:2602.10447` / `ae81a5`), the driving amplitude is written $a_0 = S_0 v_{{\rm th},i} v_{{\rm th},e} / L$ with $S_0 = 0.5\pi^2 \approx 4.93$, matching our $S_0 = 0.5$ directly, while their reported $\beta_{w,i}^{-1}$ is normalized to electron thermal pressure $P_{e,0}$. Here, following PC-005927, all $\beta_{w,i}^{-1}$ values are normalized to **upstream ion thermal pressure**:
$$\beta_{w,i}^{-1} \equiv \frac{\langle B^2/2 \rangle}{n_0 m_i v_{{\rm th},i,0}^2} = \frac{\langle B^2/2 \rangle}{P_{i,0}}.$$
Global pressure anisotropy is $\Delta_{s,\rm glob} = \langle P_{s,yy}\rangle / [\tfrac{1}{2}(\langle P_{s,xx}\rangle+\langle P_{s,zz}\rangle)] - 1$.

### 2.1 Analytical Electron-Screening Scaling & Slippage Scaling

**Exact transverse filamentation dispersion ($\mathbf{k}=k\hat{\mathbf{x}}$, symmetric beams $\pm u_i\hat{\mathbf{y}}$, static isotropic electrons):**
$$g^2 + k^2 c^2 + \omega_{pi}^2\!\left[1 - \left(1+\frac{u_i^2}{v_{{\rm th},i}^2}\right)\!\left(1-\sqrt{\pi}\,y_i\,\mathrm{erfcx}(y_i)\right)\right] + f_e\,\omega_{pe}^2 \sqrt{\pi}\,y_e\,\mathrm{erfcx}(y_e) = 0,$$
where $g=\gamma$ ($\omega=ig$), $y_s = g/(\sqrt{2}\,k v_{{\rm th},s})$, and $f_e \in [0,1]$ parameterizes electron cross-field screening ($f_e=1$: unmagnetized kinetic electrons; $f_e\to 0$: magnetically frozen electrons with $k\rho_e \ll 1$, $g\ll\Omega_{ce}$). Because $\mathbf{k}\perp\hat{\mathbf{y}}$, the symmetric counter-streaming distribution reduces identically to the bi-Maxwellian expression with $\Delta_i = u_i^2/v_{{\rm th},i}^2$.

For weak anisotropy ($\Delta_i \ll 1$, $y_e \ll y_i \ll 1$), unmagnetized electron Landau damping adds to ion damping with relative weight $(\omega_{pe}^2/v_{{\rm th},e})/(\omega_{pi}^2/v_{{\rm th},i}) = \sqrt{\mu T_i/T_e}$, giving total damping factor $1 + \sqrt{\mu T_i/T_e}$:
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

**$m=1$ electron-slippage reference and why drive-strength scaling departs from $M_i^2$:** When electrons phase-mix faster than ions under sinusoidal forcing, differential flow $J_y = e n (U_{i,y}-U_{e,y})$ generates $B_z(x) = \partial_x A_y$ while inductive $E_y = -\partial_t A_y$ drags electrons near $U_{i,y}$ whenever $k_1 d_e = 2\pi d_e/L \ll 1$. In 1D, if non-relativistic electron canonical momentum $p_{e,y} - e A_y$ phase-mixes to near zero so $e A_y \sim m_e U_{i,y}$, then $B_{\rm slip,in} \sim k_1 m_e U_i / e$ ($k_1 = 2\pi/L$), defining the non-relativistic inertial baseline
$$\beta_{\rm slip,in}^{-1} \equiv \frac{B_{\rm slip,in}^2/2}{n_0 m_i v_{{\rm th},i}^2} = 2\pi^2 \left(\frac{m_e}{m_i}\right)^2 \left(\frac{L}{d_i}\right)^{-2} M_i^2.$$
At fixed drive strength, this magnetized canonical-momentum baseline captures the observed $(L/d_i)^{-2}$ scaling across $\tau\le 1$ and the $\mu^{-2}$ scaling once electrons magnetize ($\tau\in[0.5, 1.0]$). At earlier unmagnetized times ($\Omega_{ce} t \lesssim 1$), solving the exact 1D linearized quasi-magnetostatic Vlasov–Maxwell 2nd-kind Volterra equation (`theory_check.py: solve_linear_vlasov_m1`, incorporating the exact relativistic initial-distribution kernel $\langle[(1-v_y^2)/\gamma]\cos(k_1 v_x t)\rangle$) yields strictly $\beta_{m=1,\rm lin}^{-1} \propto S_0^2$ with shallow mass-ratio scaling ($\mu^{-0.75}$ at fixed $\hat{a}_{0,i}$). However, in our driven PIC runs the drive-strength dependence does **not** follow a universal $M_i^2$ (or $S_0^2$) law (Section 4.4), because: (i) electron cyclotron deflection ($\Omega_{ce} t \gtrsim 1$) brakes free-streaming phase mixing earlier at larger $S_0$, pushing PIC $2\times\text{–}20\times$ below the linear Vlasov curve and transiently depressing the $S_0$ exponent near $\tau \approx 0.25$; (ii) nonlinear magnetic deflection suppresses ion phase mixing so $M_i(\tau)$ grows super-linearly with $S_0$ at small-to-moderate drive; (iii) in our `vthe=0.25` production runs, inductive $E_y$ heating raises the mean electron Lorentz factor $\langle\gamma_e\rangle = 1 + E_{K,e}$ well above unity (up to $6.96$ in 1D and $11.58$ in 2D at $\tau=1$), replacing $m_e \to \langle\gamma_e\rangle m_e$ in 1D canonical momentum balance ($\beta_{m=1}^{-1} \sim \langle\gamma_e\rangle^2 \beta_{\rm slip,in}^{-1}$); and (iv) in 2D, micro-instability scattering breaks 1D canonical-momentum conservation and further amplifies $m=1$ slippage even in non-relativistic runs.

---

## 3. Code Validation (`data/validation.json`)

- **Exact discrete charge conservation** (`--dump_gauss 1`, smooth=0):
  - 1D3V TSC (`Nx=64, ppc=256`): $\max|\nabla\cdot\mathbf{E}-\rho| = 3.64\times 10^{-15}$, $\Delta E/E_0 = 8.38\times 10^{-5}$.
  - 2D3V TSC (`32x32, ppc=64`): $\max|\nabla\cdot\mathbf{E}-\rho| = 3.79\times 10^{-15}$, $\Delta E/E_0 = 2.45\times 10^{-4}$.
  - 2D3V CIC (`32x32, ppc=64`): $\max|\nabla\cdot\mathbf{E}-\rho| = 2.43\times 10^{-15}$, $\Delta E/E_0 = 1.28\times 10^{-3}$.
  - *(In shear-driven runs `shear_mode=1`, `dE_rel` reflects continuous external work injected by $\mathbf{a}_{\rm ext}$, not numerical drift. In force-free `shear_mode=0` runs, 1D energy conservation holds to $\le 1.3\times 10^{-4}$ even at $t=4000$, while 2D TSC at `48^2, ppc=48` drifts from $2.9\times 10^{-3}$ at $t=600$ to $9.9\times 10^{-3}$ at $t=2400$ and $1.60\times 10^{-2}$ at $t=4000$.)*
- **Linear pair-plasma bi-Maxwellian Weibel dispersion** (`vthe=0.10, T_y/T_x=4, k d_e = 0.7854`): $\gamma_{\rm PIC} = 0.05950\,\omega_{pe}$ vs. exact Fried–Conte $\gamma_{\rm th} = 0.05863\,\omega_{pe}$ (**$1.48\%$ error**).
- **Linear ion filamentation dispersion** (`mi/me=25, vthe=0.15, vthi=0.03, u_i=0.09, k d_i = 1.963`): $\gamma_{\rm PIC}/\omega_{pi} = 0.01620$ vs. unmagnetized-electron theory $0.01918$ (vs. magnetically frozen $f_e=0$: $0.03773$).
- **Pair-plasma Zhou et al. (2022) benchmark** (`data/exp2_pair_L_scan.csv`, $m_i/m_e=1, S_0=0.2, \Delta x=0.5\,d_e, \mathrm{ppc}=512, \mathrm{TSC}$):
  Over $L/d_e \in \{32, 64, 128, 256\}$, $\Delta_e$ peaks at $\tau_{\rm lin} = 0.63$–$0.81$ (after which the pair Weibel saturates), and $\beta_e^{-1}(\tau=1.0)$ decreases as $1.85\times 10^{-2}, 5.38\times 10^{-3}, 5.01\times 10^{-3}, 3.23\times 10^{-3}$, giving log–log slope **$-0.77 \pm 0.24$** ($R^2 = 0.84$), consistent with Zhou et al. (2022)'s pre-plateau scaling $-0.75$. (2D pair check at $L/d_e=64, S_0=0.2$: $\Delta_{e,\max} = 0.137$ vs. $0.163$ in 1D; $\beta_e^{-1}$ at $\tau=1.37$ is $4.95\times 10^{-2}$.)

---

## 4. Results

![Controlled pre-magnetized electron ablation with no-beam controls, extended 2D trajectories, and kinetic dispersion](figures/fig1_ablation_and_dispersion.png)

### 4.1 Controlled Pre-Magnetized Electron Ablations with Control Separation & Extended Saturation Runs (`data/rev_1d_beam_controls.csv`, `data/rev_2d_beam_extended.csv`, `data/exp1_1d_ablation.csv`)

**Table 1A — 1D3V beam-driven ablation separated from matched no-beam (`u_beam_i=0`) controls ($m_i/m_e=25, M_i=3.0, L=64\,d_e=12.8\,d_i, \mathrm{ppc}=512, \mathrm{TSC}$, ion band $k d_i < 2.8$):**

| Case | $\beta_{e,0}^{-1}$ | $k_{\rm seed} d_i$ | $\beta_{i,\rm pk}^{-1}$ (raw) | $t_{\rm pk}\,\omega_{pe}$ | $\beta_{\rm ctrl}^{-1}(t_{\rm pk})$ | $\Delta\beta_{i}^{-1}(t_{\rm pk})$ (new) | $\Delta\beta_{i,\rm late}^{-1}$ (plateau) | Ratio vs `b0` ($t\le 2000$ / sat $t\le 4000$) | $\Delta_i$ drop |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `b0` ($t\le 2000$) | 0 | — | $4.30\times 10^{-3}$ | 2000 | $1.9\times 10^{-4}$ | $4.10\times 10^{-3}$ | $3.74\times 10^{-3}$ | $1.00\times$ / $0.66\times$ | 0.47 |
| `b0` ($t\le 4000$, sat.) | 0 | — | **$6.18\times 10^{-3}$** | **3850** | $1.9\times 10^{-4}$ | $5.99\times 10^{-3}$ | **$5.87\times 10^{-3}$** | $1.39\times$ / **$1.00\times$** | **0.69** |
| `b1e-4` | $10^{-4}$ | 1.50 | $3.61\times 10^{-3}$ | 2000 | $3.3\times 10^{-5}$ | $3.58\times 10^{-3}$ | $3.55\times 10^{-3}$ | $0.83\times$ / $0.58\times$ | 0.70 |
| `b3e-4` | $3\times 10^{-4}$ | 1.50 | $3.63\times 10^{-3}$ | 500 | $8.3\times 10^{-5}$ | $3.55\times 10^{-3}$ | $3.31\times 10^{-3}$ | $0.83\times$ / $0.57\times$ | 0.60 |
| `b1e-3` | $10^{-3}$ | 1.50 | $4.59\times 10^{-3}$ | 1860 | $6.99\times 10^{-4}$ | $3.89\times 10^{-3}$ | $3.64\times 10^{-3}$ | $0.91\times$ / $0.63\times$ | 0.73 |
| `b3e-3` | $3\times 10^{-3}$ | 1.50 | $9.05\times 10^{-3}$ | 260 | $2.23\times 10^{-3}$ | **$6.81\times 10^{-3}$** | $5.06\times 10^{-3}$ | $1.59\times$ / **$1.10\times$** | 1.00 |
| `b1e-2` | $10^{-2}$ | 1.50 | $1.89\times 10^{-2}$ | 260 | **$7.92\times 10^{-3}$** | **$1.10\times 10^{-2}$** | **$8.35\times 10^{-3}$** | $2.56\times$ / **$1.78\times$** | **1.60** |
| `ks0.6_b1e-2` | $10^{-2}$ | 3.00 | $7.29\times 10^{-3}$ | 1800 | $6.13\times 10^{-4}$ | $6.67\times 10^{-3}$ | $5.92\times 10^{-3}$ | $1.55\times$ / $1.08\times$ | 0.60 |
| `ks1.2_b1e-2` | $10^{-2}$ | 6.00 | $4.83\times 10^{-3}$ | 2000 | $8.9\times 10^{-5}$ | $4.74\times 10^{-3}$ | $4.68\times 10^{-3}$ | $1.10\times$ / $0.77\times$ | 0.46 |

*(Notes for Table 1A: $\Delta\beta_i^{-1}(t) \equiv \beta_{i,\rm beam}^{-1}(t) - \beta_{i,\rm ctrl}^{-1}(t)$ is the control-subtracted newly grown ion-band magnetic energy; $\Delta\beta_{i,\rm late}^{-1}$ is the late-time mean over $t\in[1500,2000]$ (or $t\in[3500,4000]$ for saturated `b0_t4000`, where raw mean is $5.98\times 10^{-3}$). For `b1e-2`, the maximum excess over all $t$ is $1.14\times 10^{-2}$ at $t=200$ ($2.65\times$ vs. `b0` at $t\le 2000$, $1.84\times$ vs. saturated `b0` at $t\le 4000$), and the late-time plateau ratio against saturated `b0` is $1.40\times$ ($0.85\times$ for `b3e-3`). An independent seed realization (`--seed 99991`, `data/rev_extra_checks.json`) confirms robustness of the control separation: `b3e-3` peaks at $8.94\times 10^{-3}$ vs. control $1.95\times 10^{-3}$ (newly grown $6.98\times 10^{-3}$, $1.13\times$ saturated `b0`), and `b1e-2` peaks at $1.91\times 10^{-2}$ vs. control $6.63\times 10^{-3}$ (newly grown $1.24\times 10^{-2}$, $2.01\times$ saturated `b0`). Mode-by-mode spectra show that in `ctrl_1d_m25_b1e-2`, $k d_i=1.47$ decays ($5.58\times 10^{-3} \to 3.25\times 10^{-3}$ at $t=260 \to 1.02\times 10^{-3}$ at $t=2000$) while $k d_i=0.98$ persists ($4.13\times 10^{-3} \to 4.51\times 10^{-3} \to 5.42\times 10^{-3}$), explaining why raw 1D peaks overstated newly grown ion-driven growth. All `ks1.2_*` cases ($k_{\rm seed} d_i=6.0$, `exp1_1d_ablation.csv`: $3.02\times 10^{-3}, 4.83\times 10^{-3}, 3.87\times 10^{-3}$ for $\beta_{e,0}^{-1}=3\times 10^{-3}, 10^{-2}, 3\times 10^{-2}$) remain unchanged relative to unseeded growth. Original 4-thread `b0` gave $4.20\times 10^{-3}$ at $t=1900$; 1-thread rerun gives $4.30\times 10^{-3}$ at $t=2000$ and saturates cleanly at $6.18\times 10^{-3}$ at $t=3850$ with $\Delta E/E_0=1.25\times 10^{-4}$.)*

**Table 1B — Extended 2D3V TSC beam-driven ablation ($m_i/m_e=25, M_i=3.0, L=40\,d_e=8\,d_i, 48^2, \mathrm{ppc}=48$, isotropic 2D tangled $B_z$, ion band $k d_i < 3.0$; values are time-indexed, NOT converged saturation ceilings):**

| Case | $\beta_{e,0}^{-1}$ | $\beta_i^{-1}(t=600)$ | $\beta_i^{-1}(t=1200)$ | $\beta_i^{-1}(t=2400)$ | $\beta_i^{-1}(t=4000)$ | $k_{\rm pk,end} d_i$ | $\Delta_i(t=600 \to t_{\rm end})$ | $\Delta E/E_0$ | Ratio at $t=600$ / $t=2400$ / vs `b0(4000)` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `b0` ($t\le 4000$) | 0 | $2.75\times 10^{-3}$ | $1.00\times 10^{-2}$ | $2.35\times 10^{-2}$ | **$3.88\times 10^{-2}$** | 0.79 | $8.01 \to 3.39$ | $1.60\times 10^{-2}$ | $1.00\times$ / $1.00\times$ / $1.00\times$ |
| `b3e-3` ($t\le 2400$) | $3\times 10^{-3}$ | $1.48\times 10^{-2}$ | $2.49\times 10^{-2}$ | $3.79\times 10^{-2}$ | — | 1.57 | $7.31 \to 5.18$ | $9.93\times 10^{-3}$ | $5.37\times$ / $1.61\times$ / **$0.98\times$** |
| `b1e-2` ($t\le 2400$) | $10^{-2}$ | $1.68\times 10^{-2}$ | $2.79\times 10^{-2}$ | $4.04\times 10^{-2}$ | — | 1.57 | $7.15 \to 5.08$ | $9.86\times 10^{-3}$ | $6.12\times$ / $1.72\times$ / **$1.04\times$** |
| `ctrl_b1e-2` (`u_beam_i=0`) | $10^{-2}$ | $5.35\times 10^{-4}$ | $2.37\times 10^{-4}$ | $3.07\times 10^{-4}$ | — | 0.79 | $0.00 \to 0.01$ | $1.80\times 10^{-2}$ | — |

*(Table 1B shows why the original $t=600$ 2D ratios of $4.78\times$–$5.46\times$ [4-thread] / $5.37\times$–$6.12\times$ [1-thread] cannot be called saturated enhancements: at $t=600$ all runs were still actively growing. In 2D, the no-beam control `ctrl_b1e-2` decays rapidly to $3.07\times 10^{-4}$, so $4.01\times 10^{-2}$ of `b1e-2` at $t=2400$ is genuinely newly grown; however, unseeded `b0` continues growing $14.1\times$ after $t=600$ to reach $3.88\times 10^{-2}$ at $t=4000$, catching up to the flattening $t=2400$ seeded values (`b3e-3` peaks at $3.84\times 10^{-2}$ at $t=2280$; control-subtracted `b1e-2` at $t=2400$ is $1.03\times$ `b0` at $t=4000$). Thus the primary causal effect of an ion-overlapping 2D seed is strong onset acceleration and mode locking into $k d_i = 1.57$ rather than a persistent multi-fold increase in saturated amplitude. Note also that the original $t=600$ `b3e-2` run in `exp3_2d_beam_ablation.csv` started at $3.0\times 10^{-2}$, dipped to $\sim 1.1\times 10^{-2}$, and was still rising at $2.45\times 10^{-2}$ at $t=600$.)*

*(Shear-driven ablations at fixed $\tau=1.0$: in 1D3V at $L/d_i=16, S_0=0.5$, `beta_e_seed=0.02` reaches $m\ge 2 = 0.178$ vs. $6.87\times 10^{-3}$ unseeded; subtracting the matched no-shear control `ctrl_1d_shear_seed0.02`, which retains $1.21\times 10^{-2}$ at $t=1600$, leaves $0.166$ newly grown [$24.2\times$ at $\tau=1.0$] while suppressing $m=1$ from $4.29\times 10^{-2} \to 1.27\times 10^{-2}$. At `nu_e_iso=0.03`, $m=1$ surges to $11.66$. In 2D3V at $L/d_i=8, S_0=0.5$, `damp_B_until=180` raises $\Delta_{i,\rm end}$ from $7.01 \to 9.43$ and $m\ge 2$ at $\tau=1$ from $1.82\times 10^{-2} \to 3.90\times 10^{-2}$, while `S0.5_seed0.02` leaves $m\ge 2$ at $0.0181$ vs. $0.0182$, just as at $S_0=1.0$ where the large $m=1$ field $3.54$ overwhelms `beta_e_seed=0.02`.)*

---

### 4.2 Fixed-Time ($\tau = t v_{{\rm th},i}/L = 1.0$) Driven-Shear Diagnostics (`data/summary.json`, `data/exp2_*.csv`, `data/exp3_*.csv`)

![Fixed-time driven-shear scaling diagnostics at tau=1 separating m=1 slippage from m>=2 band](figures/fig2_scaling_tests.png)

All quantities in Tables 2A–2B are measured at **fixed normalized time $\tau = t v_{{\rm th},i}/L = 1.0$** (or earlier $\tau$ as labeled) under continuous sinusoidal body forcing. As shown in Section 4.3, these driven runs are **not saturated** at $\tau=1.0$, so the fitted exponents characterize finite-time driven evolution rather than asymptotic ion-Weibel saturation.

**Table 2A — 2D3V TSC scale-separation scan at fixed $\tau=1.0$ ($m_i/m_e=25, S_0=0.5, T_i=T_e$; $k_{\rm cut} d_i = 6.0$):**

| $L/d_i$ | Grid, $\Delta x/d_e$, ppc | $\beta_{m=1}^{-1}$ ($\tau=0.25$) | $\beta_{m=1}^{-1}$ ($\tau=1$) | $\beta_{m\ge 2}^{-1}$ ($\tau=0.5$) | $\beta_{m\ge 2}^{-1}$ ($\tau=1$) | $k_{\rm pk,pk} d_i$ | $\langle k\rangle_{m\ge 2} d_i$ | $M_{i,\max}$ | $\Delta_{e,\rm end}$ |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | $48^2$, 0.833, 48 | $1.75\times 10^{-2}$ | $5.62\times 10^{-1}$ | $4.56\times 10^{-2}$ | $1.82\times 10^{-2}$ | 1.57 | 2.80 | 10.75 | $-0.449$ |
| 12 | $72^2$, 0.833, 32 | $9.27\times 10^{-3}$ | $4.45\times 10^{-1}$ | $4.12\times 10^{-2}$ | $4.04\times 10^{-2}$ | 1.57 | 2.57 | 10.66 | $-0.352$ |
| 16 | $96^2$, 0.833, 32 | $4.58\times 10^{-3}$ | $2.62\times 10^{-1}$ | $4.63\times 10^{-2}$ | $1.01\times 10^{-1}$ | 1.18 | 1.72 | 9.57 | $-0.150$ |
| 20 | $100^2$, 1.000, 24 | $2.64\times 10^{-3}$ | $9.82\times 10^{-2}$ | $7.42\times 10^{-2}$ | **$2.08\times 10^{-1}$** | **0.63** | **1.24** | 7.03 | **$+0.109$** |

*(Top Fourier modes of $B_z(x,y)$ at $L/d_i=20, \tau=1$: $(m_x,m_y)=(2,0)\to 0.1163$, $(1,0)\to 0.0742$, $(4,0)\to 0.0222$, $(3,0)\to 0.0159$ (`6.9%` of $m\ge 2$), $(0,1)\to 0.0098$, $(1,-1)\to 0.0077$ — showing transverse even $m=2$ ion filamentation overtaking $m=1$ slippage at $\tau=1$. Because `spectra.csv` bin `b=0` uses radial rounding, $(0,\pm 1)$ and $(\pm 1,\pm 1)$ contribute `24%` of `m1_end` at $L/d_i=20$ vs. `<0.1%` at $L/d_i=8$; strictly excluding only $(1,0)$ gives $m\ge 2 = 0.231$ vs. `0.208`.)*

**Table 2B — Fixed-time ($\tau=1.0$) power-law exponents vs. Zhou et al. (2022) reference slopes (`data/summary.json`; driven non-saturated values, shown for reference only):**

| Scan (fixed $\tau=1.0$ unless noted) | Quantity | Measured fixed-time exponent ($\pm$ SE, $R^2$) | Zhou22 ref. | Fixed-drive slip ($L,\mu$) ref. |
|---|---|---:|---:|---:|
| 1D $L/d_i\in[8,64]$ ($\mu=25, S_0=0.5$) | $\beta_{m=1}^{-1}$ | $-1.83 \pm 0.03$ ($0.9996$) | — | $-2.0$ |
| 1D $L/d_i\in[8,64]$ ($\mu=25, S_0=0.5$) | $\beta_{m\ge 2,kd_i<5}^{-1}$ | $-0.46 \pm 0.03$ ($0.989$) | $-0.50$ | — |
| 1D $L/d_i\in[8,64]$ ($\mu=25, S_0=0.5$) | $\langle k\rangle_{m\ge 2} d_i$ | $+0.07 \pm 0.08$ ($0.23$) | $-0.25$ | — |
| 1D $S_0\in[0.15,1.5]$ ($L/d_i=16$) | $\beta_{m=1}^{-1}$ vs $S_0$ ($M_{i,\max}$) | $+2.95 \pm 0.10$ ($0.995$) / $+3.45\pm 0.58$ | — | *(non-$M_i^2$; Sec. 4.4)* |
| 1D $S_0\in[0.15,1.5]$ ($L/d_i=16$) | $\beta_{m\ge 2}^{-1}$ vs $S_0$ ($M_{i,\max}$) | $+2.87 \pm 0.42$ ($0.90$) / $+3.10\pm 0.95$ | $+0.25$ | — |
| 1D $\mu\in[16,100]$ ($L/d_i=16, \hat{a}_{0,i}=24.7$) | $\beta_{m=1}^{-1}$ | $-2.13 \pm 0.03$ ($0.9997$) | — | $-2.0$ |
| 1D $\mu\in[16,100]$ ($L/d_i=16, \hat{a}_{0,i}=24.7$) | $\beta_{m\ge 2}^{-1}$ | $-1.41 \pm 0.04$ ($0.998$) | — | — |
| 2D $L/d_i\in[8,20]$ ($\mu=25, S_0=0.5$) | $\beta_{m=1}^{-1}$ ($\tau=0.25$ / $0.5$ / $1$) | $-2.07\pm 0.17$ / $-2.04\pm 0.31$ / $-1.79\pm 0.56$ | — | $-2.0$ |
| 2D $L/d_i\in[8,20]$ ($\mu=25, S_0=0.5$) | $\beta_{m\ge 2}^{-1}$ ($\tau=1$) | $+2.67 \pm 0.24$ ($0.984$) | $-0.50$ | — |
| 2D $L/d_i\in[8,20]$ ($\mu=25, S_0=0.5$) | $\langle k\rangle_{m\ge 2} d_i$ / $k_{\rm pk,pk} d_i$ | $-0.89\pm 0.23$ / $-0.92\pm 0.41$ | $-0.25$ | — |
| 2D $S_0\in[0.25,2.0]$ ($L/d_i=8$) | $\beta_{m=1}^{-1}$ vs $S_0$ ($M_{i,\max}$) | $+2.59\pm 0.13$ ($0.995$) / $+4.35\pm 1.37$ | — | *(non-$M_i^2$; Sec. 4.4)* |
| 2D $S_0\in[0.25,2.0]$ ($L/d_i=8$, raw / ex-`(3,0)`) | $\beta_{m\ge 2}^{-1}$ vs $S_0$ | $+2.55\pm 0.93$ / $+1.46\pm 0.28$ ($0.93$) | $+0.25$ | — |
| 2D $S_0\in[0.25,1.0]$ ($L/d_i=8$, raw / ex-`(3,0)`) | $\beta_{m\ge 2}^{-1}$ vs $S_0$ | $+1.12\pm 0.93$ / $+1.16\pm 0.50$ ($0.85$) | $+0.25$ | — |
| 2D $S_0\in[0.25,2.0]$ ($L/d_i=8$) | $\langle k\rangle_{m\ge 2} d_i$ vs $S_0$ | $+0.004 \pm 0.08$ ($0.001$) | $+0.125$ | — |

*(Third-harmonic diagnostic at $L/d_i=8, \tau=1$: direct 2D FFT of `Bz_final.csv` shows the odd third-harmonic $(3,0)$ slippage mode carries `51.0%` ($S_0=0.25$), `17.4%` ($S_0=0.5$), `49.0%` ($S_0=1.0$), and `95.4%` ($S_0=2.0$, relativistic $M_{i,\max}=16.25$) of the $m\ge 2$ band; moderate-drive 1D $S_0\in[0.15,0.75]$ gives $\beta_{m\ge 2}^{-1} \propto S_0^{+1.93\pm 0.46}$ and $\beta_{m=1}^{-1} \propto S_0^{+2.71\pm 0.03}$ at $\tau=1$ in `exp2_1d_S0_scan.csv`. Also at $\mu=64, L/d_i=8, \tau=1$, $\beta_{m=1}^{-1}$ drops from $0.562\to 0.180$ while $\beta_{m\ge 2}^{-1}$ rises from $0.0182\to 0.0294$; a 1D $\mu=1836, T_i/T_e=25, L/d_i=12$ CIC check up to $\tau=0.77$ suppresses $m=1$ to $1.40\times 10^{-6}$ while $m\ge 2$ remains in early growth peaking near $k d_i=9.4$. In `exp2_1d_L_scan.csv`, $L/d_i=64$ used `ppc=128` vs. `256`, which is why the 1D $L/d_i$ fit filters to $k d_i<5$.)*

---

### 4.3 Extended-Time Shear Non-Saturation Check (`data/rev_shear_extended.csv`, Fig. 4)

![Extended 1D and 2D driven shear evolution past tau=1 demonstrating non-saturation](figures/fig4_shear_nonsaturation.png)

To test directly whether the fixed-time $\tau=1.0$ shear values represent saturation, we extended representative 1D3V runs (`L/d_i=8, 16` to $\tau=3.0$; the full $S_0\in[0.15,1.5]$ scan to $\tau=2.5$) and 2D3V runs (`L/d_i=8`, $S_0=0.5, 1.0$ to $\tau=2.0$):

**Table 2C — Driven shear evolution past $\tau=1.0$ ($m_i/m_e=25$, $k d_i < 6.0$):**

| Dim, $L/d_i$, $S_0$ | $\tau_{\rm end}$ | $\tau(\Delta_{i,\max})$ | $\beta_{m\ge 2}^{-1}(\tau=1)$ | $\beta_{m\ge 2}^{-1}(\tau=2)$ | $\beta_{m\ge 2,\max}^{-1}$ ($\tau_{\rm pk}$) | $\frac{\beta_{m\ge 2}^{-1}(\tau=2)}{\beta_{m\ge 2}^{-1}(\tau=1)}$ | $\frac{\beta_{m=1}^{-1}(\tau=2)}{\beta_{m=1}^{-1}(\tau=1)}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1D, $8$, $0.50$ | 3.0 | 1.64 | $8.78\times 10^{-3}$ | $2.20\times 10^{-1}$ | $1.11$ (2.70) | $25.1\times$ | $6.6\times$ |
| 1D, $16$, $0.15$ | 2.5 | 2.48 | $1.23\times 10^{-3}$ | $4.45\times 10^{-3}$ | $7.65\times 10^{-3}$ (2.36) | $3.6\times$ | $5.7\times$ |
| 1D, $16$, $0.25$ | 2.5 | 2.42 | $1.04\times 10^{-3}$ | $6.96\times 10^{-3}$ | $1.58\times 10^{-2}$ (2.46) | $6.7\times$ | $5.8\times$ |
| 1D, $16$, $0.35$ | 2.5 | 2.42 | $2.51\times 10^{-3}$ | $2.45\times 10^{-2}$ | $6.53\times 10^{-2}$ (2.46) | $9.8\times$ | $6.3\times$ |
| 1D, $16$, $0.50$ | 3.0 | 1.66 | $5.25\times 10^{-3}$ | $8.00\times 10^{-2}$ | $4.05\times 10^{-1}$ (2.96) | $15.2\times$ | $7.3\times$ |
| 1D, $16$, $0.75$ | 2.5 | 0.30 | $3.74\times 10^{-2}$ | $3.64\times 10^{-1}$ | $1.15$ (2.50) | $9.7\times$ | $11.4\times$ |
| 1D, $16$, $1.00$ | 2.5 | 0.26 | $7.46\times 10^{-2}$ | $1.25$ | $3.82$ (2.40) | $16.8\times$ | $14.9\times$ |
| 1D, $16$, $1.50$ | 2.5 | 0.22 | $5.32\times 10^{-1}$ | $11.76$ | $22.50$ (2.50) | $22.1\times$ | $13.4\times$ |
| 2D, $8$, $0.50$ | 2.0 | 0.34 | $1.55\times 10^{-2}$ | $1.31\times 10^{-1}$ | $1.31\times 10^{-1}$ (2.00) | $8.5\times$ | $7.2\times$ |
| 2D, $8$, $1.00$ | 2.0 | 0.24 | $1.00\times 10^{-1}$ | $5.56$ | $5.56$ (2.00) | $55.6\times$ | $9.4\times$ |

- Under continuous body forcing in this supersonic, finite-$L/d_i$ regime, **no shear run is saturated at $\tau=1.0$**: $\beta_{m\ge 2}^{-1}$ grows $3.6\times$–$55.6\times$ between $\tau=1$ and $\tau=2$ (and up to $126\times$ by $\tau=2.7$ in 1D $L/d_i=8$), while in 2D $L/d_i=8$ at $\tau=2.0$, direct 2D FFT confirms that $(3,0)$ odd-harmonic slippage carries $58\%$ ($S_0=0.5$: $0.0755$ of $0.131$) and $95.3\%$ ($S_0=1.0$: $5.30$ of $5.56$) of the $m\ge 2$ band alongside huge $(1,0)$ slippage ($3.78$ and $31.8$).
- Consequently, the fixed-time 1D $S_0$-scaling exponent drifts systematically with evaluation time: $+2.78\pm 0.39$ ($\tau=1.0$) $\to +3.37\pm 0.32$ ($\tau=1.5$) $\to +3.48\pm 0.32$ ($\tau=2.0$) $\to +3.69\pm 0.37$ ($\tau=2.5$) (moderate-drive $S_0\le 0.75$: $+2.11\pm 0.59 \to +3.11\pm 0.61$). Confirming that this post-$\tau=1$ growth is driven by ongoing external forcing, a complementary finite-pulse 1D test switching off body forcing at $\tau_{\rm drive}=0.5$ (`--zero_force_after_t`, evolved force-free to $\tau=2.0$, `data/rev_extra_checks.json`) reaches true saturation peaks at $\tau_{\rm pk}=0.40$–$0.90$ ($\beta_{m\ge 2,\rm pk}^{-1} = 2.54\times 10^{-3}, 6.54\times 10^{-3}, 5.91\times 10^{-3}$ for $L/d_i=8, 16, 32$ at $S_0=0.5$, and $3.21\times 10^{-3}, 6.54\times 10^{-3}, 6.46\times 10^{-3}$ for $S_0=0.25, 0.5, 1.0$ at $L/d_i=16$, with modest effective slopes $+0.61$ in $L/d_i$ and $+0.51$ in $S_0$) before decaying. Therefore, fixed-time continuously driven shear runs at $\tau=1$ **cannot** reject the asymptotic Zhou et al. (2022) ion-Weibel saturation scalings.

---

### 4.4 Time-Resolved $m=1$ Electron-Slippage Drive-Strength Diagnostics (`data/rev2_m1_slippage_scan.csv`, `data/rev2_m1_slippage_summary.json`, Fig. 5)

![Time-resolved m=1 slippage drive-strength exponents and relativistic inertial collapse](figures/fig5_m1_slippage_drive.png)

To resolve why the measured $\beta_{m=1}^{-1}$ drive-strength exponents (`+2.95 +/- 0.10` in 1D and `+2.59 +/- 0.13` in 2D at $\tau=1$ in `data/summary.json`) depart from $M_i^2$, we benchmarked dedicated time-resolved PIC scans (`scripts/run_slippage_check.sh`, `analyze_slippage_check.py`) at exact $\tau \in \{0.10, 0.25, 0.50, 0.75, 1.00\}$ against the exact 1D linearized relativistic Vlasov–Maxwell Volterra solution (`theory_check.py: solve_linear_vlasov_m1`): (a) 1D3V $v_{{\rm th},e}=0.25$ ($L/d_i=16$, $S_0\in[0.05,1.5]$), (b) 1D3V time-resolved $L/d_i\in\{8,16,32\}$ ($S_0=0.5$), (c) 1D3V time-resolved $\mu\in\{16,25,64,100\}$ ($L/d_i=16, \hat{a}_{0,i}=24.674$), (d) non-relativistic 1D3V at $v_{{\rm th},e}=0.08$ ($L/d_i=8$, $S_0\in[0.15,0.75]$, $\langle\gamma_e\rangle \le 1.13$), (e) 2D3V $v_{{\rm th},e}=0.25$ ($L/d_i=8$, $S_0\in[0.25,2.0]$), and (f) non-relativistic 2D3V at $v_{{\rm th},e}=0.125$ ($L/d_i=8$, $40^2, \mathrm{ppc}=32$, $S_0\in[0.25,1.0]$).

**Table 2D — Time-resolved $\beta_{m=1}^{-1}$ power-law exponents across $\tau \in [0.10, 1.00]$ ($\mu=25, T_i=T_e$ unless varied):**

| Scan (predictor) | $\tau=0.10$ | $\tau=0.25$ | $\tau=0.50$ | $\tau=0.75$ | $\tau=1.00$ |
|---|---:|---:|---:|---:|---:|
| 1D $v_{{\rm th},e}=0.25$, $S_0\in[0.15,0.75]$ (vs $S_0$) | $+1.87\pm 0.03$ | $+1.45\pm 0.09$ | $+2.29\pm 0.15$ | $+2.67\pm 0.03$ | $+2.75\pm 0.04$ |
| 1D $v_{{\rm th},e}=0.25$, $S_0\in[0.15,0.75]$ (vs $M_i(\tau)$) | $+1.87\pm 0.03$ | $+1.39\pm 0.09$ | $+1.78\pm 0.15$ | $+2.18\pm 0.22$ | $+2.63\pm 0.32$ |
| 1D $v_{{\rm th},e}=0.25$, $S_0\in[0.15,1.50]$ (vs $S_0$) | $+1.93\pm 0.03$ | $+1.74\pm 0.12$ | $+2.55\pm 0.13$ | $+2.83\pm 0.09$ | $+2.98\pm 0.10$ |
| 1D $v_{{\rm th},e}=0.25$, $S_0\in[0.15,1.50]$ (vs $M_i(\tau)$) | $+1.95\pm 0.04$ | $+1.68\pm 0.12$ | $+2.23\pm 0.26$ | $+2.79\pm 0.41$ | $+3.48\pm 0.59$ |
| 1D non-rel $v_{{\rm th},e}=0.08$, $S_0\in[0.15,0.75]$ (vs $S_0$) | $+2.19\pm 0.01$ | $+1.45\pm 0.06$ | $+2.19\pm 0.19$ | $+2.50\pm 0.04$ | $+2.48\pm 0.03$ |
| 1D non-rel $v_{{\rm th},e}=0.08$, $S_0\in[0.15,0.75]$ (vs $M_i(\tau)$) | $+2.21\pm 0.01$ | $+1.37\pm 0.05$ | $+1.57\pm 0.12$ | $+1.76\pm 0.10$ | $+1.89\pm 0.09$ |
| 2D $v_{{\rm th},e}=0.25$, $S_0\in[0.25,2.00]$ (vs $S_0$) | $+1.96\pm 0.04$ | $+2.32\pm 0.13$ | $+2.60\pm 0.12$ | $+2.55\pm 0.15$ | $+2.61\pm 0.17$ |
| 2D $v_{{\rm th},e}=0.25$, $S_0\in[0.25,2.00]$ (vs $M_i(\tau)$) | $+2.07\pm 0.05$ | $+2.39\pm 0.23$ | $+2.80\pm 0.33$ | $+3.44\pm 0.91$ | $+4.35\pm 1.46$ |
| 2D non-rel $v_{{\rm th},e}=0.125$, $S_0\in[0.25,1.00]$ (vs $S_0$) | $+1.96\pm 0.07$ | $+1.92\pm 0.08$ | $+2.53\pm 0.02$ | $+2.40\pm 0.02$ | $+2.33\pm 0.03$ |
| 2D non-rel $v_{{\rm th},e}=0.125$, $S_0\in[0.25,1.00]$ (vs $M_i(\tau)$) | $+2.07\pm 0.04$ | $+1.79\pm 0.03$ | $+2.09\pm 0.17$ | $+2.24\pm 0.15$ | $+2.42\pm 0.21$ |
| 1D $v_{{\rm th},e}=0.25$, $L/d_i\in\{8,16,32\}$ (vs $L/d_i$, $S_0=0.5$) | $-2.15\pm 0.14$ | $-1.75\pm 0.04$ | $-1.86\pm 0.03$ | $-1.85\pm 0.02$ | $-1.80\pm 0.04$ |
| 1D $v_{{\rm th},e}=0.25$, $\mu\in\{16,25,64,100\}$ (vs $\mu$, $\hat{a}_{0,i}=24.7$) | $-1.12\pm 0.15$ | $-1.45\pm 0.10$ | $-1.93\pm 0.06$ | $-2.05\pm 0.02$ | $-2.15\pm 0.02$ |

*(Note: Extending 1D $L/d_i=16$ to $\tau=2.0$ in `rev_shear_extended.csv` shows the $m=1$ drive-strength exponent steepening further to $+3.17\pm 0.16$ over $S_0\in[0.15,0.75]$ and $+3.46\pm 0.13$ over $[0.15,1.50]$. Even at very weak drive $S_0\in[0.05,0.15]$, the 1D exponent varies across $+1.63, +1.44, +1.07, +1.39, +1.82$ from $\tau=0.10$ to $1.00$.)*

Key findings from Table 2D and Fig. 5:
- **Exact linear Vlasov–Maxwell benchmark and onset of magnetic braking ($\Omega_{ce} t \gtrsim 1$):** At $\tau=0.10$ before electron cyclotron deflection completes a radian ($\Omega_{ce} t = 0.5\text{–}0.8$ at $S_0=0.15\text{–}0.25$), 1D PIC agrees closely with the exact relativistic linear Vlasov–Maxwell solution (`pic/lin = 1.04` at $S_0=0.15$, `0.95` at $0.25$, `0.86` at $0.50\text{–}1.00$; Fig. 5a, dotted curves). Once $\Omega_{ce} t$ exceeds unity ($\Omega_{ce} t = 4.2\text{–}19.2$ at $\tau=0.25$), cyclotron deflection brakes free-streaming phase mixing by $2\times\text{–}20\times$ below the linear Vlasov curve (`pic/lin` drops from `0.43` at $S_0=0.15$ to `0.19` at $S_0=0.50$ at $\tau=0.25$, and to `0.05–0.11` at $\tau=1.00$). Because larger $S_0$ crosses $\Omega_{ce} t \sim 1$ earlier, the stronger-drive runs are braked first, producing the characteristic $\tau=0.25$ slope dip to $+1.45\pm 0.09$ — reproduced identically in the non-relativistic `vthe=0.08` check ($+1.45\pm 0.06$).
- **Fixed-drive $(L/d_i)^{-2}$ (all $\tau\le 1$) and $\mu^{-2}$ ($\tau\in[0.5,1.0]$) vs. non-$M_i^2$ drive-strength drift:** Across $\tau\in[0.10,1.00]$, the 1D $L/d_i$ exponent stays within $[-2.15, -1.75]$ (matching 2D's $-2.07$ to $-1.79$). In the fixed-$\hat{a}_{0,i}$ mass-ratio scan, linear unmagnetized Vlasov theory predicts $\mu^{-0.75}$, while $\Omega_{ce} t \propto \mu^{+0.62}$ magnetizes higher $\mu$ earlier in $\tau$, driving the PIC exponent from $-1.12\pm 0.15$ ($\tau=0.10$) and $-1.45\pm 0.10$ ($\tau=0.25$) to the magnetized canonical-momentum scaling $\mu^{-2}$ ($\mu^{-1.93\pm 0.06}, -2.05\pm 0.02, -2.15\pm 0.02$ at $\tau=0.50, 0.75, 1.00$, where $\beta_{m=1}^{-1}/(\langle\gamma_e\rangle^2\beta_{\rm slip,in}^{-1}) \in [1.12, 1.33]$ at $\tau=1.0$).
- **Super-quadratic steepening past $\tau=0.5$ — nonlinear ion phase-mixing suppression, relativistic heating, and 2D scattering:**
  1. *Nonlinear suppression of ion phase mixing:* Magnetic deflection by growing $B_1$ reduces ion phase mixing at higher $S_0$, making $M_i(\tau)$ grow super-linearly with $S_0$ ($M_i \propto S_0^{1.28}$ at $\tau=0.50$ in `vthe=0.25`; $M_i \propto S_0^{1.30\text{–}1.41}$ at $\tau=0.50\text{–}1.00$ in non-relativistic `vthe=0.08`). Even at non-relativistic `vthe=0.08`, this lifts the $\tau=1$ $S_0$ slope to $+2.48\pm 0.03$ while $\beta_{m=1}^{-1} \propto M_i(\tau)^{1.89\pm 0.09}$ and $\beta_{m=1}^{-1}/\beta_{\rm slip,in}^{-1} \in [1.06, 1.27]$ for $S_0\in[0.25,0.75]$.
  2. *Relativistic electron inductive heating:* In the `vthe=0.25` production runs, inductive $E_y$ heating raises $\langle\gamma_e\rangle = 1 + E_{K,e}$ at $\tau=1$ from $1.17$ ($S_0=0.15$) to $6.96$ ($S_0=1.5$) in 1D and from $1.33$ ($S_0=0.25$) to $11.58$ ($S_0=2.0$) in 2D, while ion bulk speeds approach $0.8c$. Raw $\beta_{m=1}^{-1}/\beta_{\rm slip,in}^{-1}$ diverges from $1.75$ to $56.7$ in 1D and from $8.47$ to $221$ in 2D (Fig. 5c, open markers). Incorporating effective relativistic electron mass $m_e \to \langle\gamma_e\rangle m_e$ collapses 1D $\beta_{m=1}^{-1}/(\langle\gamma_e\rangle^2 \beta_{\rm slip,in}^{-1})$ tightly to $1.09\text{–}1.17$ across $S_0\in[0.25,1.5]$ at $\tau=1$ (and $0.97\text{–}1.10$ in non-relativistic `vthe=0.08`, $S_0\ge 0.25$).
  3. *2D micro-instability scattering (confirmed non-relativistically):* In 2D, micro-instability pitch-angle scattering breaks 1D canonical-momentum conservation and adds a $1.65\text{–}4.80\times$ enhancement above $\langle\gamma_e\rangle^2 \beta_{\rm slip,in}^{-1}$ at `vthe=0.25`, and a **$3.30\text{–}6.24\times$** enhancement even in the non-relativistic 2D `vthe=0.125` check ($\langle\gamma_e\rangle = 1.08\text{–}1.98$, where the drive-strength exponent still climbs to $+2.53\pm 0.02$ at $\tau=0.50$ and $+2.33\pm 0.03$ at $\tau=1.00$, or $+2.42\pm 0.21$ vs. $M_i(\tau)$). Accordingly, we withdraw the $M_i^2$ part of the $m=1$ slippage scaling.

---

## 5. Convergence & Sensitivity (`data/exp4_convergence.csv`)

![2D Bz spatial structure, band evolution, and convergence](figures/fig3_2d_structure_and_convergence.png)

All runs below are 2D3V at $m_i/m_e=25, L/d_i=8, L=40\,d_e, S_0=1.0$, evaluated at fixed $\tau=1.0$ (baseline: $48^2$, $\Delta x=0.833\,d_e$, $\mathrm{ppc}=48$, `dt_fac=0.45`, TSC `order=2`, `smooth=0`):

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

- Across the 3 independent seeds: $\beta_{m=1}^{-1} = 3.67 \pm 0.48$ ($\pm 13\%$), $\beta_{m\ge 2}^{-1} = 0.136 \pm 0.045$ ($\pm 33\%$). `Nx=64`, `dt/2`, `CIC`, and `smooth=1` all fall within this seed-variance band; `ppc=96` sits $\sim 2\sigma$ above baseline on $m\ge 2$ (`0.235`). At $L/d_i=8, S_0=1.0$, the invariant $k_{\rm pk} d_i = 2.36 = 3\times 2\pi/8$ is the odd $(3,0)$ slippage harmonic (49.0% of $m\ge 2$ at $\tau=1$).
- Signal-to-noise vs. `S0=0`: $>10^5\times$ on $m=1$ and $150\times$–$290\times$ on $m\ge 2$.
- Fixed-$S_0$ thermal-speed check (`vthe=0.15` vs. `0.25`): $\beta_{\rm tot}^{-1}$ agrees to $11\%, 4.2\%, 2.4\%$ at $\tau = 0.25, 0.50, 0.75$ ($19\%$ at $\tau=1.0$ due to mild relativistic $\gamma \approx 1.49$ at $U_i=0.74c$).

---

## 6. Scope, Limitations, and Reproduction

- **Scope / what remains open:** All simulations are 1D3V (up to $m_i/m_e=1836$) or 2D3V in the $x$–$y$ shear plane ($m_i/m_e \in \{25, 64\}$, $L/d_i \le 20$, $T_i=T_e$, $M_i \in [2.6, 16.2]$). Critically, our continuously forced shear runs do not reach a clean, stationary ion-Weibel saturation plateau by $\tau=1$ (nor by $\tau=2$–$3$), and in 2D beam ablations unseeded `b0` is still slowly growing at $t=4000$ (with $1.6\%$ numerical energy drift). Testing whether the naive Zhou et al. (2022) scalings $\beta_{w,i}^{-1} \sim (L/d_i)^{-1/2} M_i^{1/4}$, $k_w d_i \sim (L/d_i)^{-1/4} M_i^{1/8}$ or the screening-modified predictions hold at true ion-Weibel saturation in the asymptotic weak-shear ($M_i \ll 1$), large-$L/d_i$, realistic-mass-ratio ($m_i/m_e=1836$) 3D regime remains open, as does self-consistent regulation of electron screening $f_e$ during the electron-to-ion transition.
- **Reproduction (from inside the submission directory):**
  - Run analytical verification and re-analyze cached outputs:
    ```bash
    bash reproduce.sh
    ```
  - Re-run only the time-resolved $m=1$ slippage drive-strength, $L/d_i$, $\mu$, and non-relativistic checks (~24 min on 2 CPU cores) and regenerate `data/rev2_m1_slippage_scan.csv`, `data/rev2_m1_slippage_summary.json`, and `figures/fig5_m1_slippage_drive.png`:
    ```bash
    bash reproduce.sh --slippage
    ```
  - Re-run all revision control-separation, extended 2D beam, extended shear, and $m=1$ slippage simulations and regenerate all revision CSVs, JSONs, and figures (`fig1`, `fig4`, `fig5`):
    ```bash
    bash reproduce.sh --revision
    ```
  - Re-run both the original and revision simulation suites from scratch:
    ```bash
    bash reproduce.sh --full
    ```

## 7. References

1. Zhou, M., Zhdankin, V., Kunz, M. W., Loureiro, N. F., & Uzdensky, D. A. (2022), *Proc. Natl. Acad. Sci.* **119**, e2119831119 ([arXiv:2110.01134](https://arxiv.org/abs/2110.01134)).
2. Zhou, M., Zhdankin, V., Kunz, M. W., Loureiro, N. F., & Uzdensky, D. A. (2024), *Astrophys. J.* **960**, 12 ([arXiv:2308.01924](https://arxiv.org/abs/2308.01924)).
3. Hanebring, L., Juno, J., Hakim, A., TenBarge, J. M., & Pusztai, I. (2026), *J. Plasma Phys.* **92**(3), E79 ([arXiv:2601.10472](https://arxiv.org/abs/2601.10472)).
4. Liu, X., Wu, D., & Zhang, J. (2026), *Astrophys. J. Lett.* **1005**, L59 ([doi:10.3847/2041-8213/ae81a5](https://doi.org/10.3847/2041-8213/ae81a5); preprint [arXiv:2602.10447](https://arxiv.org/abs/2602.10447)).
5. Pusztai, I., Hanebring, L., & Juno, J. (2026), *Collisionless dynamo seeds from phase mixing-induced electron slippage* ([arXiv:2606.27833](https://arxiv.org/abs/2606.27833)).
6. Bacchini, F., Pucci, F., Servidio, S., Valentini, F., & Matthaeus, W. H. (2026), *Turbulent Magnetogenesis and Large-scale Magnetic Dynamo Amplification in Ion–electron Plasmas* ([arXiv:2607.04437](https://arxiv.org/abs/2607.04437)).
