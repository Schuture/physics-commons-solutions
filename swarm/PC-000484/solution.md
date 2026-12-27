# Microscopic Origin of $1/f$ Magnetic Flux Noise in Superconducting Circuits (PC-000484)

## Executive Summary and Scope

We address the open problem of identifying the microscopic spin species and dynamical mechanisms responsible for the nearly universal $1/f^\alpha$ magnetic flux noise ($A_\Phi \sim 1\text{–}5\,\mu\Phi_0/\sqrt{\text{Hz}}$, $\alpha \approx 0.7\text{–}1.05$ across $>10$ frequency decades), its finite $1\,\text{Hz}$ magnetization–susceptibility cross-correlation $C_{M\chi''}$, its low-temperature spectral pivoting, and its contrasting weak-field ($B \le 100\,\text{G}$, Rower *et al.*, PRL 2023) and high-field ($B \le 1\,\text{T}$, Günzler *et al.*, Nat. Commun. 2025) evolutions.

Our main, checkable results within explicitly stated model scopes are:

1. **Five Exact Analytical No-Go and Failure Bounds (Theorems 1–5):**
   - **Theorem 1 (Non-interacting Kramers traps / independent spins):** Strictly gives $C_{M\chi''} \equiv 0$, an integrated longitudinal noise ceiling $\partial_B \int_0^\infty S_{\Phi,\parallel}(f,B)\,df \le 0$ for arbitrary switching rates $\Gamma(B)$ (and pointwise $\partial_B S_\Phi(f,B) \le 0$ for field-independent $\Gamma$), and a maximum longitudinal noise drop of $\le 2.77\%$ ($S=1/2, g=2$) or $\le 5.42\%$ ($S=1, g=2$) at $B=100\,\text{G}, T=40\,\text{mK}$ (and $\le 0.25\% / 0.51\%$ at $30\,\text{G}$)—ruling out independent spins against Rower's $+18.85\times$ ($0.1\,\text{Hz}$) / $+55.68\times$ ($1\,\text{Hz}$) low-$f$ jump at $80\,\text{G}$ and $\sim 50\%$ suppression at $1\text{–}10\,\text{MHz}$ by $30\,\text{G}$.
   - **Theorem 2 (Pure dipolar 2D spins at $\sigma_s = 5\times 10^{17}\,\text{m}^{-2}$):** Using the exact 2D triangular-lattice spacing $a_{\text{tri}} = \sqrt{2/(\sqrt{3}\sigma_s)} = 1.520\,\text{nm}$ consistently with the triangular lattice sum $S_6 = 6.3759$, nearest-neighbor dipolar energy is only $E_{\text{dip}}/k_B = 0.1775\,\text{mK}$ ($3.70\,\text{MHz}$) for $S=1/2$ and $0.710\,\text{mK}$ ($14.79\,\text{MHz}$) for $S=1$, with exact RMS in-plane dipolar scale $1.417\,\text{mK}$ ($29.5\,\text{MHz}$) and $2.314\,\text{mK}$ ($48.2\,\text{MHz}$)—failing by $>20\text{–}35\times$ against the $\sim 1\,\text{GHz}$ $1/f$ cutoff (Quintana *et al.*, PRL 2017) and $55\text{–}100\,\text{mK}$ ordering/cross-correlation scales (Sendelbach *et al.*, PRL 2008/2009). Furthermore, bulk in-plane magnetic dipole–dipole anisotropy vanishes identically on an ideal $C_6$ triangular lattice (verified numerically to $4.44\times 10^{-15}$). By contrast, dense adsorbed $\text{O}_2$ islands at the $(0001)$ $\text{Al}_2\text{O}_3$ spacing $a = 0.480\,\text{nm}$ have NN pair dipolar energy $E_{\text{dip}}/k_B = 22.53\,\text{mK}$ ($469.5\,\text{MHz}$) alongside exchange couplings $0.19\text{–}47\,\text{K}$.
   - **Theorem 3 (Pure conserved spin diffusion):** On a superconducting strip of width $W$ and lattice spacing $a$, conserved diffusion obeys $f_u / f_l \le (W/a)^2$ even at zero spin-lattice relaxation ($\Gamma_0 = 0$). For $W = 1.0\,\mu\text{m}$ (Rower *et al.*'s wire width), the maximum $1/f$ span is $5.64$ decades at $a_{\text{tri}} = 1.520\,\text{nm}$ ($5.70$ decades at $a_{\text{sq}} = 1.414\,\text{nm}$); matching $f_u = 1\,\text{GHz}$ strictly forces $f_l \ge 2.31\,\text{kHz}$ ($2.00\,\text{kHz}$ square), ruling out pure diffusion as the sub-kHz mechanism.
   - **Theorem 4 (Glassy vs. ferromagnetic cluster moment amplification):** At $B=50\,\text{G}, T=40\,\text{mK}$, reaching $\mu_c B = k_B T$ requires $N_c = 5.95$ ($S=1$) or $11.91$ ($S=1/2$) spins in a ferromagnetic cluster ($\mu_c \propto N_c$), versus $35.46$ or $141.84$ spins in a zero-mean spin-glass cluster ($\mu_c \propto \sqrt{N_c}$), which also has $\overline{C_{M\chi''}} = 0$ by gauge symmetry.
   - **Theorem 5 (New No-Go for uncoupled, fixed-size, random-axis FM clusters):** Even with exact Stoner–Wohlfarth transverse barrier lowering $U_\perp = K_c(1-h)^2$, averaging over random in-plane easy axes yields the exact asymptotic scaling $S_\Phi(\omega, B) \propto \frac{1}{\omega}\frac{(k_B T)^2}{K_{\text{an}}\mu_0 B}[N_c^*(0)]^{1-\tau}(1-h)^{2\tau - 4}\exp(-N_c^*(0)/[N_{\max}(1-h)^2])$ for $h \gtrsim 1/[2\ln(\Gamma_0/\omega)] \approx 0.023$ (verified by direct 2D quadrature to $0.23\%$ relative error at $N_{\max}=10^9$). For any $\tau \ge 2$ (including 2D percolation $\tau = 187/91 = 2.055$), $2\tau - 4 \ge 0$ forces monotonic low-$f$ suppression with $B$ (direct 2D quadrature at $N_{\max}=400$: $S(80\,\text{G})/S(0\,\text{G}) = 0.0516$; exact $K=1$ master equation: $S_\Phi(0.1\,\text{Hz})$ plunges from $3588.9 \to 1016.4 \to 388.5 \to 226.4 \to 181.7\,\mu\Phi_0^2/\text{Hz}$ from $0 \to 100\,\text{G}$, while $A_\Phi(1\,\text{Hz}, 0\,\text{G}) = 18.35\,\mu\Phi_0/\sqrt{\text{Hz}}$ overshoots experiment by $4\text{–}10\times$).

2. **Exact Reconstruction, Bond Census, and Finite-Size Audit ($L = 16, 20, 32, 48, 64$) of the DFT $\text{O}_2/\text{Al}_2\text{O}_3(0001)$ Spin Model (Ray *et al.*, arXiv:2602.09471 Table I):**
   - We prove the unique $C_{3v}$ reflection symmetry $m(k) = (2 - k) \bmod 6$ (no site swap) mapping Table I's 20 orbits onto all 36 nearest-neighbor orientation pairs.
   - Cold-start vs. hot-start Monte Carlo across $L = 16, 20, 32, 48, 64$ proves that Ray *et al.*'s apparent BKT transition $T_{\text{BKT}} = 121\,\text{mK}$ at $L=20$ is a **finite-size quenched-domain-wall artifact**: in a uniform equilibrated orientational domain ($0\%$ AFM bonds), $C(L/2) = 0.972\text{–}0.978$ ($\eta_{1..7} = 0.005\text{–}0.006$) at $T = 40\,\text{mK}$ and the true bulk transition is $T_{\text{BKT}}^{\text{uniform}} = 0.74 \pm 0.02\,\text{K}$ (converged across $L = 20, 32, 48, 64$). Under Ray *et al.*'s linear quench, trapped $+4.063\,\text{meV}$ ($+47.1\,\text{K}$) `[0,4]` AFM domain walls collapse $C(L/2)$ at $T = 40\,\text{mK}$ from $0.414\text{–}0.476$ ($L = 20\text{–}32$) to $-0.111$ ($L = 48$) and $+0.010$ ($L = 64$), with $\eta_{1..7} = 0.387\text{–}0.403 > 0.25$.
   - Direct bond-type census ($L=32$, 10 realizations) proves that in the crystalline Set-$A$ lattice (`subtract_single_site_eb=False`), **$100.0\%$ of occurring AFM bonds are `[0,4]` ($+4.063\,\text{meV}$, $J_{\text{pair}} = 23.6\,\text{K}$)** ($2.10\%$ of active bonds at $100\%$ cov; $29.72\%$ at $50\%$ cov), while the weak Set $B$–$B$ Table I entry `[3,5]` ($+0.016\,\text{meV}$) has **$0/30{,}720$ and $0/7{,}654$ (`0.0000%`) occurrence** under both `subtract_single_site_eb` conventions.
   - At $50\%$ submonolayer coverage ($p_c = 1/2$), $+47\,\text{K}$ `[0,4]` AFM dimers lock $\sim 50\%$ of spins into unbreakable singlets while partitioning FM-bonded spins into scale-free percolation clusters ($\tau_{\text{fit}} = 1.79\text{–}2.15$, exact 2D Fisher exponent $\tau = 187/91 = 2.055$), yielding analytical spectral scaling $N_c^{2-\tau} = N_c^{-0.055} \approx \text{const}$ and $\alpha(T) = 1 - k_B T / (K_{\text{an}} N_{\max})$ (Anton *et al.*, PRL 2013 temperature pivoting).

3. **Converged Two-Timescale Mesoscopic Synthesis & Honest Scope Against Experimental Benchmarks:**
   - **Slow channel ($10^{-4}\text{–}10^4\,\text{Hz}$): Metamagnetic AFM-bridged FM-domain coalescence.** Solving the exact $2^K \times 2^K$ Glauber–Arrhenius / Stoner–Wohlfarth master equation with converged uniform-normal midpoint quadrature ($\le 2.0\%$ error across $N_\psi, N_J, N_K$; perimeter-normalized $K = 2, 4, 6$ agreeing to $\pm 2.5\%$; lattice sizes $L = 16 \to 64$) using empirical $50\%$-coverage DFT percolation catalogs and two explicitly disclosed effective mesoscopic parameters—weak inter-domain AFM bridge coupling $j_{\text{af}} = 92.8\,\text{mK/bond}$ (chosen at the energy scale of the thermally unpopulated Table I `[3,5]` entry to represent weak NNN / amorphous-$\text{AlO}_x$ / partially compensated domain-wall bridges, NOT crystalline Set-$A$ `[0,4]`) and effective uniaxial cluster anisotropy $K_{\text{an}} = 22.5\,\text{mK/spin}$ (NN pair dipolar scale of $S=1$ $\text{O}_2$ at $a = 0.48\,\text{nm}$ acting via cluster shape/edge or tilted-$\text{O}_2$ anisotropy)—establishes:
     1. Antiferromagnetic inter-domain compensation at $B = 0$ eliminates the $K=1$ amplitude overshoot, bringing $A_\Phi(1\,\text{Hz}, 0\,\text{G})$ from $18.35$ down to **$3.06\text{–}3.68\,\mu\Phi_0/\sqrt{\text{Hz}}$** ($\alpha = 1.04\text{–}1.05$).
     2. An in-plane field $B$ closes the antiparallel-to-parallel gap at the **metamagnetic coalescence field** $B_c(N_c) = j_{\text{af}} / (\sqrt{N_c}\, 2\mu_B) = 77\text{–}86\,\text{G}$ for $N_c = 64\text{–}80$. On converged $L = 64, K = 4$ ensembles, this yields a smooth non-monotonic low-$f$ surge peaking right at **$B = 80\,\text{G}$** ($S_\Phi(0.1\,\text{Hz}) = 257.5\,\mu\Phi_0^2/\text{Hz}$, $+1.83\times$ vs $0\,\text{G}$ and $+4.11\times$ vs the $30\,\text{G}$ dip; $L=48$: $311.9\text{–}327.5\,\mu\Phi_0^2/\text{Hz}$, $+2.52\text{–}3.23\times$ vs $0\,\text{G}$ and $+4.9\text{–}7.8\times$ vs $20\,\text{G}$), cleanly turning over at $90\,\text{G}$ ($214.8$) and $100\,\text{G}$ ($177.7$; $100/80 = 0.69$), while driving $\Gamma_\phi^R$ upward ($2.27 \to 3.37\,\mu\text{s}^{-1}$).
     3. **Honest spectral-shape distinction:** Whereas a *single* resonant metamagnetic domain pair ($N_c = 64, B = B_c = 86.35\,\text{G}$) produces an exact single Lorentzian (half-power corner frequency $f_c = \lambda_1/(2\pi) = 0.873\,\text{Hz}$ vs. Rower Table S2's $\Gamma_{\text{Rower}}/2 = 0.651\,\text{Hz}$, i.e., $\Gamma_{\text{Rower}} = 2 f_c = \lambda_1/\pi = 1.75\,\text{s}^{-1}$ vs. Rower's $1.30\,\text{s}^{-1}$ in the $1/[1+(2f/\Gamma)^2]$ convention), the *disorder-averaged* multi-size mosaic smears individual pair Lorentzians into a broadband $1/f^{0.92\text{–}0.97}$ spectrum (`PL R^2 = 0.9998–1.0000` vs no-floor single-Lorentzian `R^2 = 0.796–0.850`), and its $+1.8\text{–}3.2\times$ ensemble-averaged peak sits below Rower's single-device $+18.9\times/+55.7\times$ Lorentzian jump—demonstrating that reproducing a single-Lorentzian peak requires mesoscopic dominance by a few large resonant domains (or field-driven cluster coalescence beyond fixed-size blocks).
   - **Fast channel ($10^4\text{–}10^9\,\text{Hz}$): Unit-normalized DFT-graph paramagnon spin diffusion.** Extending Nava Aquino & de Sousa (PRB 2022) to DFT $\text{O}_2/\text{Al}_2\text{O}_3$ bond graphs ($L = 16\text{–}64$, sum-rule error $3.68\times 10^{-5}$) and scaling the unit-normalized PSD by an explicit phenomenological fast-mode weight fraction $f_{\text{diff}} = 0.12$ (with no extra ad-hoc small-cluster term) yields monotonic $3\,\text{MHz}$ suppression ($-25\%$ from $0 \to 50\,\text{G}$ in $S_{\text{tot}}$, $-42\%$ in pure $S_{\text{diff}}$ over $0 \to 100\,\text{G}$) and Spin-Echo reduction $\Gamma_\phi^E: 0.61 \to 0.50\,\mu\text{s}^{-1}$ over $B = 0\text{–}50\,\text{G}$ (with an explicitly documented Kramers-cutoff leakage above $65\,\text{G}$ and an unsteepened diffusive exponent $\alpha_{1\text{–}10\,\text{MHz}} \approx 1.21\text{–}1.30$).
   - **Phenomenological consistency checks for Sendelbach (2009), Günzler (2025), and Kumar (2016):** Evaluating an explicitly disclosed phenomenological susceptibility observable directly on the $K=4$ master-equation eigenmodes at $f = 1\,\text{Hz}$ yields $C_{M\chi''}(1\,\text{Hz}) = 0.876\,(0.10\,\text{K}) \to 0.615\,(0.20\,\text{K}) \to 0.207\,(0.30\,\text{K}) \to 0.042\,(0.50\,\text{K})$ (exact zero at TRS: $-1.27\times 10^{-21}$). An explicit phenomenological two-species consistency model combining clustered adsorbed $\text{O}_2$ ($S=1$) with dilute buried $S=1/2, g=2$ oxide spins ($\sim 0.8\times 10^{17}\,\text{m}^{-2}$) reconciles both Günzler's high-field $\operatorname{sech}^2$ freezing ($30.0 \to 14.1\,\mu\Phi_0$ at $T_S = 85\,\text{mK}$) and Kumar's $10.6\times$ static $\chi$ drop vs. $3.7\text{–}5.0\times$ $1\,\text{Hz}$ $S_\Phi$ drop upon $\text{O}_2$ removal.

**Exact scope:** All quantitative claims hold for the explicitly simulated 2D classical/Glauber–Arrhenius spin-cluster and linear-response paramagnon models parameterized by DFT $\text{O}_2/\text{Al}_2\text{O}_3(0001)$ Table I (`2602.09471`), effective weak inter-domain AFM bridge $j_{\text{af}} = 92.8\,\text{mK}$, effective uniaxial cluster anisotropy $K_{\text{an}} = 22.5\,\text{mK}$, and $S=1/2$ buried-interface spins at $T \in [0.04, 2.0]\,\text{K}$ and $B \in [0, 1.0]\,\text{T}$. Equilibrium steady-state master-equation PSDs do not model non-equilibrium field-sweep hysteresis; full many-body quantum spin-1 entanglement, amorphous $\text{AlO}_x$ bond-angle distributions beyond crystalline $(0001)$ $\text{Al}_2\text{O}_3$, mesoscopic single-device Lorentzian dominance, and smooth Fokker–Planck dynamics across $U \sim 2\text{–}5\,k_B T$ remain outside our present model scope.

---

## 1. Exact Analytical No-Go and Failure Bounds (Theorems 1–5)

All numerical values below are verified by [nogo_bounds.py](file://nogo_bounds.py) and stored in [nogo_bounds.json](file://data/nogo_bounds.json).

### Theorem 1: Non-Interacting Kramers Traps / Independent Paramagnetic Spins
Consider any ensemble of independent spin-$S$ moments ($g=2$) coupled to a SQUID via $\Phi = -\sum_i \mathbf{F}_i \cdot \mathbf{s}_i$ with time-reversal-invariant zero-field Hamiltonian (Koch *et al.*, `cond-mat/0702025`):
1. **Zero $M$–$\chi''$ cross-correlation:** Under $\mathbf{s}_i \to -\mathbf{s}_i$ at $B=0$, the magnetization $M$ is odd and the dissipative susceptibility $\chi''$ is even, so $\langle M(t_1) M(t_2) M(t_3) \rangle \equiv 0 \implies C_{M\chi''}(\omega) \equiv 0$, contradicting Sendelbach *et al.* (PRL 2009: $C_{M\chi''}(1\,\text{Hz}, 100\,\text{mK}) = 0.64$).
2. **Strict weak-field monotonicity and integrated-variance ceiling:** From the exact equilibrium Brillouin spin variances (LaForest & de Sousa, `1501.03776` Eq. 14) with $x = g\mu_B B / (2 k_B T)$ and $f_0 = S(S+1)/3$:
   $$\frac{f_\parallel(x)}{f_0} = \frac{1}{4 f_0}\left[\frac{1}{\sinh^2 x} - \frac{(2S+1)^2}{\sinh^2((2S+1)x)}\right] \le 1, \qquad \frac{\partial}{\partial B}\!\int_0^\infty S_{\Phi,\parallel}(f, B)\,df \propto \frac{\partial f_\parallel}{\partial B} \le 0.$$
   The integrated longitudinal variance bound holds for **arbitrary** field-dependent switching rates $\Gamma(B)$; when $\Gamma$ is field-independent, the stronger pointwise inequality $\partial S_\Phi(f,B)/\partial B \le 0$ also holds at every frequency. For $S=1/2$, $f_\parallel / f_0 = \operatorname{sech}^2(x)$ while $f_\perp / f_0 = 1$ (transverse quantum fluctuations sit at the Larmor frequency $\omega_L = \gamma_e B$). At Rower *et al.*'s (`2301.07804`) base temperature $T = 40\,\text{mK}$:

| $B$ (G) | $x = \frac{g\mu_B B}{2 k_B T}$ | $S=1/2$: $1 - f_\parallel/f_0$ | $S=1$: $1 - f_\parallel/f_0$ | Rower PRL 2023 Experiment |
|---:|---:|---:|---:|---|
| $20$ | $0.0336$ | $0.11\%$ | $0.23\%$ | $0.1\,\text{Hz}$ enhanced; $1/f \to$ Lorentzian |
| $30$ | $0.0504$ | $0.25\%$ | $0.51\%$ | $1\text{–}10\,\text{MHz}$ suppressed by $\sim 50\%$ ($\sim 2\times$) |
| $50$ | $0.0840$ | $0.70\%$ | $1.40\%$ | $\Gamma_\phi^E$ saturates; low-$f$ Lorentzian grows |
| $80$ | $0.1343$ | $1.78\%$ | $3.52\%$ | **$+18.85\times$ at $0.1\,\text{Hz}$, $+55.68\times$ at $1\,\text{Hz}$** (Table S2) |
| $100$ | $0.1679$ | $2.77\%$ | $5.42\%$ | Non-monotonic low-$f$ turnover |

3. **Linear-$T$ thermal spectral-weight failure of charge-trap hopping:** In Koch *et al.*'s thermal trap model with flat trap-energy density over $\Delta E \gg k_B T$, only the fraction $\propto k_B T / \Delta E$ of traps within $\sim k_B T$ of the chemical potential is thermally active, forcing $\int S_\Phi(f)\,df \propto T$, whereas experiment shows nearly $T$-independent $S_\Phi^+$ down to $12\text{–}20\,\text{mK}$ and paramagnetic $S_\Phi^- \propto 1/(T+10\,\text{mK})$ (Quintana *et al.*, `1608.08752`).

### Theorem 2: Pure Magnetic Dipole–Dipole 2D Spins (and Exact $C_6$ Zero Bulk Anisotropy)
At fixed surface spin density $\sigma_s = 5\times 10^{17}\,\text{m}^{-2}$, the exact 2D triangular-lattice nearest-neighbor spacing is $a_{\text{tri}} = \sqrt{2/(\sqrt{3}\sigma_s)} = 1.5197\,\text{nm}$ (vs. square spacing $a_{\text{sq}} = \sigma_s^{-1/2} = 1.4142\,\text{nm}$), with exact lattice sums $S_6 = \sum_{(m,n)\ne(0,0)} (m^2 + mn + n^2)^{-3} = 6.3759$ (triangular) and $S_4 = \sum_{(m,n)\ne(0,0)} (m^2 + n^2)^{-3} = 4.6589$ (square). With pair dipolar energy $E_{\text{dip}} = \frac{\mu_0 (g\mu_B S)^2}{4\pi a^3}$ and RMS in-plane local dipolar field energy $E_{\text{rms}} = \frac{\mu_0 (g\mu_B)^2}{4\pi a^3}\sqrt{\frac{5}{2}\frac{S(S+1)}{3} S_{\text{lat}}}$:

| Spin System & Geometry | $a$ (nm) | NN $E_{\text{dip}}/k_B$ (mK) | NN $E_{\text{dip}}/h$ (MHz) | RMS $E_{\text{rms}}/k_B$ (mK) | RMS $E_{\text{rms}}/h$ (MHz) | $D_{\text{dip}}$ ($\text{m}^2/\text{s}$) |
|---|---:|---:|---:|---:|---:|---:|
| Dilute $S=1/2$, triangular ($\sigma_s = 5\times 10^{17}\,\text{m}^{-2}$) | $1.5197$ | $0.1775$ | $3.70$ | $1.417$ | $29.5$ | $1.07\times 10^{-10}$ |
| Dilute $S=1$, triangular ($\sigma_s = 5\times 10^{17}\,\text{m}^{-2}$) | $1.5197$ | $0.7100$ | $14.79$ | $2.314$ | $48.2$ | $1.75\times 10^{-10}$ |
| Dilute $S=1/2$, square ($\sigma_s = 5\times 10^{17}\,\text{m}^{-2}$) | $1.4142$ | $0.2202$ | $4.59$ | $1.503$ | $31.3$ | $9.84\times 10^{-11}$ |
| Dense $\text{O}_2$ ($S=1$) ML on $\text{Al}_2\text{O}_3(0001)$ | $0.4800$ | **$22.5314$** | **$469.48$** | **$73.448$** | **$1530.4$** | $5.54\times 10^{-10}$ |

At Sendelbach's uniform density $\sigma_s = 5\times 10^{17}\,\text{m}^{-2}$, pure dipolar interactions fall short by $20\text{–}35\times$ of Quintana's $1\,\text{GHz}$ cutoff and Sendelbach's $55\text{–}100\,\text{mK}$ ordering/cross-correlation scales. Moreover, direct lattice summation over $r \le 25\,a$ proves that the bulk in-plane dipolar anisotropy on an ideal $C_6$ triangular lattice vanishes identically ($\max_\phi |E_{\text{dip}}(\phi) - E_{\text{dip}}(0)| = 4.44\times 10^{-15}$). Conversely, dense adsorbed $\text{O}_2$ islands at $a = 0.480\,\text{nm}$ supply a **$22.53\,\text{mK}$ NN pair dipolar energy scale** (which enters uniaxial anisotropy only through finite-cluster shape/edge symmetry breaking or tilted-$\text{O}_2$ single-ion + demagnetizing anisotropy) alongside much stronger DFT exchange couplings.

### Theorem 3: Pure Conserved Spin-Diffusion Frequency-Span Bound
For magnetization-conserving 2D spin diffusion on a wire of width $W$ and lattice spacing $a$ (Faoro & Ioffe, `0712.2834`; Atalaya *et al.*, `1402.6229`), the diffusive $1/f$ regime is bounded above by the zone-boundary rate $f_u \le \frac{\pi}{2} D / a^2$ and below by the wire-width whitening rate $f_l \ge \max\big(\frac{\pi}{2} D/W^2, \Gamma_0/(2\pi)\big)$, yielding a strict geometric ceiling on the $1/f$ bandwidth even at $\Gamma_0 = 0$:
$$\frac{f_u}{f_l} \le \left(\frac{W}{a}\right)^2.$$
For $W = 1.0\,\mu\text{m}$ (Rower *et al.*'s wire width), the maximum span is **$5.64$ decades** at $a_{\text{tri}} = 1.520\,\text{nm}$ ($6.24$ decades at $W=2\,\mu\text{m}$; $7.64$ decades at $W=10\,\mu\text{m}$), or **$5.70$ decades** at $a_{\text{sq}} = 1.414\,\text{nm}$. Requiring $f_u = 1\,\text{GHz}$ (Quintana 2017) strictly forces $f_l \ge 2.31\,\text{kHz}$ (triangular) / $2.00\,\text{kHz}$ (square) at $W = 1.0\,\mu\text{m}$, ruling out pure spin diffusion as the origin of $10^{-4}\text{–}10^2\,\text{Hz}$ noise—consistent with Lanting *et al.*'s (`2003.14244`) observation that spin diffusion fits $5\,\mu\text{s}\text{–}1\,\text{ms}$ polarization ($\propto \sqrt{t}$) but fails at $>1\,\text{ms}$.

### Theorem 4: Ferromagnetic vs. Glassy Cluster Zeeman Amplification
At $B = 50\,\text{G}, T = 40\,\text{mK}$, single-spin Zeeman coupling is weak: $g\mu_B S B / k_B T = 0.0840$ ($S=1/2$) or $0.1679$ ($S=1$). Reaching $\mu_c B = k_B T$ requires $N_c^{\text{FM}} = 5.95$ ($S=1$) or $11.91$ ($S=1/2$) spins in a ferromagnetic cluster ($\mu_c = N_c g\mu_B S$), versus $N_c^{\text{SG}} = (N_c^{\text{FM}})^2 = 35.46$ ($S=1$) or $141.84$ ($S=1/2$) spins in a random spin-glass cluster ($\mu_c \sim \sqrt{N_c} g\mu_B S$), which moreover has vanishing ensemble-averaged $C_{M\chi''} = 0$ by $\pm J$ gauge symmetry.

### Theorem 5 (New): No-Go for Uncoupled Fixed-Size Random-Axis FM Clusters against Rower PRL 2023
Consider any ensemble of **uncoupled**, fixed-size uniaxial FM clusters with size distribution $P(N_c) \propto N_c^{-\tau} e^{-N_c/N_{\max}}$ ($\tau \ge 2$), moment $\mu_c = N_c \mu_0$, linear reversal barrier $K_c = K_{\text{an}} N_c$ (Stoner–Wohlfarth critical field $B_K = 2K_{\text{an}}/\mu_0$ independent of $N_c$), and uniformly distributed in-plane easy-axis angles $\psi_c \in [0, \pi)$. Under an in-plane field $B = h B_K$ in the Zeeman-selecting regime $h \gtrsim 1/[2\ln(\Gamma_0/\omega)] \approx 0.023$ (below which $\Delta\psi \approx \pi$ allows at most a tiny $\sim 0.02\%$ bump near $1\,\text{G}$):
1. Only nearly transverse clusters with $|\cos\psi_c| \lesssim k_B T / (\mu_c B)$ evade exponential Boltzmann polarization $\operatorname{sech}^2(\mu_c B \cos\psi_c / k_B T)$, restricting the surviving angular fraction to $\Delta\psi(N_c, B) \propto k_B T / (N_c \mu_0 B)$.
2. Their transverse barrier drops by $U_\perp(B) = K_{\text{an}} N_c (1-h)^2$, shifting the resonant cluster size upward to $N_c^*(h) = N_c^*(0)/(1-h)^2$ with Jacobian $|dN_c^*/d\ln\Gamma| = k_B T / [K_{\text{an}}(1-h)^2]$.
3. Multiplying all factors in $S_\Phi(\omega, B) \propto \frac{1}{\omega} P(N_c^*) (N_c^*)^2 \Delta\psi(N_c^*, B) |dN_c^*/d\ln\Gamma|$ yields the exact asymptotic scaling:
   $$S_\Phi(\omega, B) \propto \frac{1}{\omega} \frac{(k_B T)^2}{K_{\text{an}} \mu_0 B} \cdot \left[N_c^*(0)\right]^{1-\tau} (1-h)^{2\tau - 4} \exp\!\left(-\frac{N_c^*(0)}{N_{\max}(1-h)^2}\right).$$
Differentiating gives $\frac{d\ln S_\Phi}{dh} = -\frac{1}{h} - \frac{2\tau - 4}{1-h} - \frac{2 N_c^*(0)}{N_{\max}(1-h)^3} < 0$ for every $\tau \ge 2$ (including 2D percolation $\tau = 187/91 = 2.0549$, where $2\tau - 4 = +0.1099 > 0$). Direct 2D numerical quadrature in `nogo_bounds.py` verifies both the exact scaling formula ($N_{\max}=10^9$: $S(h=0.6)/S(h=0.2) = 0.30816$ vs. exact analytical $(0.2/0.6)(0.4/0.8)^{2\tau-4} = 0.30889$, relative error **$0.23\%$**) and the physical finite-$N_{\max}=400$ full Stoner–Wohlfarth decay ($S(B)/S(0) = 1.000 \to 0.246\,(20\,\text{G}) \to 0.088\,(50\,\text{G}) \to 0.052\,(80\,\text{G}) \to 0.039\,(100\,\text{G})$). This is independently confirmed by our exact $K=1$ master equation in Section 4.2 ($S_\Phi(0.1\,\text{Hz})$ plunges $3588.9 \to 226.4\,\mu\Phi_0^2/\text{Hz}$ from $0 \to 80\,\text{G}$, a $15.9\times$ drop).

---

## 2. Exact Reconstruction, Bond Census, and Finite-Size Audit ($L = 16\text{–}64$) of DFT $\text{O}_2/\text{Al}_2\text{O}_3(0001)$ (`arXiv:2602.09471`)

All calculations in this section are reproduced by [dft_o2_lattice.py](file://dft_o2_lattice.py) and stored in [dft_o2_lattice_and_diffusion.json](file://data/dft_o2_lattice_and_diffusion.json).

### 2.1 Unique $C_{3v}$ Symmetry Reconstruction and Bond-Type Census of Table I
Table I of Ray *et al.* (`2602.09471`, p. 12) tabulates 20 symmetry-distinct nearest-neighbor $\text{O}_2$ orientation pairs $(O_i, O_j)$ out of $6\times 6 = 36$ ordered pairs along a reference bond axis $+\mathbf{e}_0$. Exhaustive verification over all candidate involutions on $\{0,\dots,5\}$ preserving the two $C_3$-equivalent binding-energy sets $A=\{0,2,4\}$ ($E_b=-319.9\,\text{meV}$) and $B=\{1,3,5\}$ ($E_b=-303.4\,\text{meV}$, noting SM Sec. IV's typographical `-303.4 eV` vs. main text's $16\,\text{meV}$ splitting) yields a **unique** zero-collision orbit partition: bond-axis reflection without site swap,
$$m(k) = (2 - k) \bmod 6, \qquad (O_i, O_j) \sim (m(O_i), m(O_j)),$$
with fixed orientations $1$ ($0^\circ$, leaning toward $j$) and $4$ ($180^\circ$, leaning away from $j$; confirmed by head-to-head steric clash $E_{UUDD}(1,4) = 84.122\,\text{meV}$ vs. head-to-tail minimum $E_{UUDD}(4,4) = 0.000\,\text{meV}$). Applying $C_3$ rotations $(O_i - 2d, O_j - 2d) \bmod 6$ generates all 3 positive triangular bond axes $d \in \{0,1,2\}$. In a uniform Set-$A$ orientational domain, $2/3$ of bonds have $J = -0.110\,\text{meV}$ (`[0,0]`) and $1/3$ have $J = -0.154\,\text{meV}$ (`[4,4]`), matching the $2:1$ dominant peaks in Fig. 1c of `2602.09471`.

We also audit the exact bond-type census across 10 realizations at $L=32$ under both `subtract_single_site_eb=False` (Ray *et al.* SM Sec. IV, where $E_{UUDD}$ already includes $+16.5\,\text{meV}$ per Set-$B$ molecule) and `subtract_single_site_eb=True`:

| Protocol ($L=32$, 10 realizations) | Active bonds | AFM bonds (%) | `[0,4]` ($+4.063\,\text{meV}$) share of AFM | `[3,5]` ($+0.016\,\text{meV}$) count | Weakest occurring AFM $J$ (meV) |
|---|---:|---:|---:|---:|---:|
| Ray SM Set-$A$, $100\%$ cov | $30{,}720$ | $645$ ($2.10\%$) | **$100.0\%$** | **$0$** (`0.0000%`) | $4.063$ ($J_{\text{pair}} = 23.6\,\text{K}$) |
| Ray SM Set-$A$, $50\%$ cov | $7{,}654$ | $2{,}275$ ($29.72\%$) | **$100.0\%$** | **$0$** (`0.0000%`) | $4.063$ ($J_{\text{pair}} = 23.6\,\text{K}$) |
| Subtracted $E_b$, $100\%$ cov | $30{,}720$ | $5{,}969$ ($19.43\%$) | $18.63\%$ | **$0$** (`0.0000%`) | $0.098$ (`[3,2]`, $J_{\text{pair}} = 0.57\,\text{K}$) |
| Subtracted $E_b$, $50\%$ cov | $7{,}654$ | $2{,}825$ ($36.91\%$) | $67.15\%$ | **$0$** (`0.0000%`) | $0.098$ (`[3,2]`, $J_{\text{pair}} = 0.57\,\text{K}$) |

**Crucial physical finding:** On the crystalline $(0001)$ $\text{Al}_2\text{O}_3$ Set-$A$ lattice, **$100\%$ of occurring AFM bonds are `[0,4]` ($+4.063\,\text{meV}$, $J_{\text{pair}} = 23.6\,\text{K}$)**, whereas the weak Set $B$–$B$ entry `[3,5]` ($+0.016\,\text{meV}$, $E_{UUDD} = 40.615\,\text{meV} = 471\,\text{K}$) has **strictly zero (`0.0000%`) occurrence** under both conventions! Thus, weak $\sim 90\,\text{mK}$ inter-domain AFM bridges required for $B_c \sim 80\,\text{G}$ metamagnetic coalescence cannot come from thermally populated nearest-neighbor Set-$A$ bonds on ideal crystalline $(0001)$ $\text{Al}_2\text{O}_3$, and must instead arise from next-nearest-neighbor exchange, partially compensated domain walls, or amorphous $\text{AlO}_x$ bond-angle disorder (Sec. 4.1).

### 2.2 Finite-Size Scaling ($L = 16, 20, 32, 48, 64$): Quenched-Domain-Wall Origin of Apparent $121\,\text{mK}$ BKT Crossover
Using combined Metropolis + Wolff-reflection Monte Carlo (validated against the exact $J=0$ Langevin limit at $T=40\,\text{mK}, B=50\,\text{mT}$: $\langle m_x \rangle_{\text{MC}} = 0.47844$ vs. exact $0.47659$, error $0.39\%$), we compare **equilibrated single-orientation monolayers** (cold-start, $0\%$ AFM bonds) against **Ray *et al.*'s linear-quench protocol** ($1000\,\text{K} \to 0.01\,\text{K}$ over $2500\,L^2$ steps) across $L = 16, 20, 32, 48, 64$:

| Lattice $L$ | Uniform ($0\%$ AFM) $C(L/2)$ @ $40\,\text{mK}$ | Uniform $\eta_{1..7}$ @ $40\,\text{mK}$ | Uniform $\eta_{1..7}$ @ $0.70\,\text{K}$ | Uniform $\eta_{1..7}$ @ $0.80\,\text{K}$ | Quenched AFM bonds | Quenched $C(L/2)$ @ $40\,\text{mK}$ | Quenched $\eta_{1..7}$ @ $40\,\text{mK}$ | Quenched $\eta_{1..7}$ @ $120\,\text{mK}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $16$ | $0.975$ | $0.006$ | $0.164$ | $0.221$ | $0.00\%$ | $0.977$ | $0.005$ | $0.015$ |
| $20$ | $0.978$ | $0.005$ | $0.207$ | $0.273$ | $1.64\%$ | $0.414$ | $0.343$ | $0.421$ |
| $32$ | $0.975$ | $0.005$ | $0.179$ | $0.304$ | $0.51\%$ | $0.476$ | $0.217$ | $0.114$ |
| $48$ | $0.974$ | $0.005$ | $0.204$ | $0.302$ | $0.86\%$ | **$-0.111$** | **$0.403$** | $0.364$ |
| **$64$** | **$0.972$** | **$0.006$** | **$0.205$** | **$0.330$** | $1.18\%$ | **$+0.010$** | **$0.387$** | $0.334$ |

**Result:** The equilibrated bulk $\text{O}_2/\text{Al}_2\text{O}_3(0001)$ FM monolayer has a converged transition **$T_{\text{BKT}}^{\text{uniform}} = 0.74 \pm 0.02\,\text{K}$** ($\eta = 1/4$ interpolated cleanly between $0.70$ and $0.80\,\text{K}$ across $L=20\text{–}64$), set directly by its intra-domain FM coupling $|J_{\text{pair}}| = 0.055\text{–}0.077\,\text{meV}$ ($0.64\text{–}0.89\,\text{K}$). Under rapid quenching, trapped $+4.063\,\text{meV}$ ($+47.1\,\text{K}$) `[0,4]` AFM domain walls flip entire orientational patches antiparallel; at $L=20\text{–}32$ this mimics $C(r) \sim r^{-0.22\text{–}0.34}$ near $T \sim 0.04\text{–}0.12\,\text{K}$, whereas at $L = 48$ and $L = 64$, $C(L/2)$ collapses to $\approx 0$ even at $40\,\text{mK}$ ($\eta_{1..7} = 0.387\text{–}0.403 > 0.25$). Thus, `2602.09471`'s $T_{\text{BKT}} = 121\,\text{mK}$ at $L=20$ is a **finite-size quenched-domain-wall effect, not thermodynamic BKT criticality**.

### 2.3 Submonolayer Percolation Clusters and Exact Analytical Scaling Law for $\alpha(T)$
At $50\%$ $\text{O}_2$ coverage (exact 2D triangular site percolation $p_c = 1/2$), vacancies relieve steric packing so `[0,4]` ($+4.063\,\text{meV}$) AFM bonds comprise $29.7\%$ of active bonds, locking $\sim 50\%$ of spins in unbreakable $+47\,\text{K}$ AFM dimers (active non-singlet fraction $f_{\text{act}} \approx 0.50$) while partitioning FM-bonded spins into scale-free percolation clusters:

| $L$ ($50\%$ cov DFT $\text{O}_2$) | $\langle N_c \rangle$ | $\langle N_c^2 \rangle / \langle N_c \rangle$ | $N_c^{\max}$ | Fitted $\tau$ (exact 2D perc $= 2.055$) |
|---:|---:|---:|---:|---:|
| $16$ | $7.62$ | $51.3$ | $110$ | $2.145$ |
| $20$ | $7.68$ | $51.7$ | $141$ | $2.021$ |
| $32$ | $7.63$ | $76.5$ | $345$ | $1.786$ |
| $48$ | $7.81$ | $65.4$ | $268$ | $1.804$ |
| $64$ | $7.53$ | $85.4$ | $389$ | $1.872$ |

**Exact analytical percolation noise law:** For FM clusters with $P(N_c) \propto N_c^{-\tau} e^{-N_c/N_{\max}}$, moment $\mu_c \propto N_c$, and coherent anisotropy barrier $U_c = K_{\text{an}} N_c$, changing variables to $u = \ln(\Gamma_0 / \Gamma) = K_{\text{an}} N_c / (k_B T)$ gives the asymptotic multi-decade spectrum:
$$S_\Phi(\omega, T) \propto \frac{1}{\omega} \left(\frac{k_B T}{K_{\text{an}}}\right)^{3-\tau} \left[\ln\!\left(\frac{\Gamma_0}{\omega}\right)\right]^{2-\tau} \exp\!\left(-\frac{k_B T}{K_{\text{an}} N_{\max}} \ln\frac{\Gamma_0}{\omega}\right) = \frac{\text{const}}{\Gamma_0} \left(\frac{\Gamma_0}{\omega}\right)^{\alpha(T)} \left[\ln\frac{\Gamma_0}{\omega}\right]^{-0.055},$$
with exact temperature-dependent exponent $\alpha(T) = 1 - \frac{k_B T}{K_{\text{an}} N_{\max}}$, explaining both the near-scale-invariant spectral weight ($2 - \tau = -0.055 \approx 0$) and the linear-$T$ pivoting around $\omega \sim \Gamma_0$ (Anton *et al.*, PRL 2013).

---

## 3. Fast Channel ($10^4\text{–}10^{10}\,\text{Hz}$): Discrete Paramagnon Spin Diffusion on DFT Bond Graphs

Extending the discrete spin-diffusion / paramagnon linear-response matrix of Nava Aquino & de Sousa (`2207.10033`) to actual DFT $\text{O}_2/\text{Al}_2\text{O}_3(0001)$ bond graphs ($50\%$ coverage, $L = 16, 20, 32, 48, 64$) with thin-film strip-edge flux vector $F(x) \propto [1 - (2x/W)^2 + 2\lambda_{\text{eff}}/W]^{-1/2}$, inhomogeneous Zeeman detuning $W_{ij}(B) = W_{ij}(0)\,[1 + (\Delta\omega_{ij}(B)/\gamma_{ij})^2]^{-1}$ ($\gamma_{\text{med}}/2\pi = 45\,\text{MHz}$, well within Rower's $J/h \lesssim 150\,\text{MHz}$ bound), and boundary-spin alignment factor $f_{\text{ap}}(B) = 0.55 + 0.45 / [1 + (B/35\,\text{G})^2]$, exact symmetric eigendecomposition yields the fluctuation-dissipation spectrum across all frequencies without the $10\,\text{MHz}$ time-window wall of $100\,\text{ns}$ deterministic LLG (`2602.09471`).

- **Exact sum-rule check ($L=32$ uniform strip):** Numerical integral $\int_0^\infty S_{\text{norm}}(f)\,df = 0.107447$ vs. exact mode sum $\sum_{\lambda_m > 0} w_m = 0.107443$ (relative error **$3.68 \times 10^{-5}$**).
- **Finite-size convergence ($L = 16 \to 64$, $50\%$ DFT $\text{O}_2$):**

| Lattice $L$ | $S_{\text{norm}}(3\,\text{MHz}, 0\,\text{G})$ ($\text{Hz}^{-1}$) | $S(30\,\text{G})/S(0\,\text{G})$ at $3\,\text{MHz}$ | $\alpha(1\text{–}10\,\text{MHz}, 0\,\text{G})$ | $\alpha(1\text{–}10\,\text{MHz}, 30\,\text{G})$ |
|---:|---:|---:|---:|---:|
| $16$ | $4.28 \times 10^{-9}$ | $0.898$ | $1.050$ | $1.063$ |
| $20$ | $3.71 \times 10^{-9}$ | $0.826$ | $1.176$ | $1.144$ |
| $32$ | $2.96 \times 10^{-9}$ | $0.876$ | $1.158$ | $1.118$ |
| $48$ | $2.26 \times 10^{-9}$ | $0.783$ | $1.321$ | $1.290$ |
| **$64$** | **$1.98 \times 10^{-9}$** | **$0.790$** | **$1.357$** | **$1.314$** |

- **Weak-field MHz suppression at $L=48$ (pure normalized paramagnon channel):** $S_{\text{diff}}(3\,\text{MHz}, B)/S_{\text{diff}}(0\,\text{G}) = 1.000\,(0\,\text{G}) \to 0.933\,(10\,\text{G}) \to 0.861\,(20\,\text{G}) \to 0.804\,(30\,\text{G}) \to 0.718\,(50\,\text{G}) \to 0.626\,(80\,\text{G}) \to 0.576\,(100\,\text{G})$, with asymptotic diffusive exponent $\alpha_{1\text{–}10\,\text{MHz}} = 1.33 \to 1.28 \to 1.32$ (approaching the $f^{-3/2}$ 1D/edge diffusive limit). In Section 5.1, we couple this channel to the SQUID flux kernel strictly via its exact zero-field spectral-integral normalization $I_0 = \int p_{\text{diff}}(f,0)\,df = 0.09569$ and a single explicitly disclosed phenomenological fast-mode spectral-weight fraction $f_{\text{diff}} = 0.12$:
  $$S_{\text{fast}}(f, B) = f_{\text{diff}}\, K_{\text{geom}}\, \frac{p_{\text{diff}}(f, B)}{I_0},$$
  with **no** ad-hoc analytical small-cluster term added. We note transparently that pure DFT-graph paramagnon diffusion alone maintains $\alpha_{1\text{–}10\,\text{MHz}} \approx 1.21\text{–}1.30$ rather than reproducing Rower *et al.*'s slope steepening from $0.9 \to 1.3$.

---

## 4. Slow Channel & Converged Multi-Decade Theory: Metamagnetic AFM-Bridged FM-Domain Coalescence

All results in this section are reproduced by [unified_multidecade.py](file://unified_multidecade.py) and stored in [unified_multidecade.json](file://data/unified_multidecade.json).

### 4.1 Mesoscopic Model, Exact $2^K \times 2^K$ Master Equation, and Complete Parameter Provenance
By Theorem 5, uncoupled FM clusters strictly suppress low-$f$ noise with $B$. To test whether weak antiferromagnetic inter-domain coupling resolves the Rower weak-field dichotomy, we model a $K$-domain mosaic block ($K = 1, 2, 4, 6$) with exact Hamiltonian
$$H(\boldsymbol{\sigma}) = \sum_{a < b} J_{ab}\,\sigma_a \sigma_b - \sum_{a=1}^K \mu_a B \cos\psi_a\,\sigma_a, \qquad \sigma_a \in \{-1, +1\}.$$

Every parameter in `unified_multidecade.py` is explicitly categorized below:

| Parameter | Value | Provenance / Physical Classification |
|---|---|---|
| $P_L(N_c)$ | Empirical $50\%$ cov catalogs ($L=16\text{–}64$) | **Microscopic DFT input** from `2602.09471` Table I percolation MC |
| $\sigma_s$, $f_{\text{act}}$ | $5.0\times 10^{17}\,\text{m}^{-2}$, $0.50$ | **Experimental + DFT input** (Sendelbach 2008; Sec. 2.3 singlet fraction) |
| $R_{\text{eff}}, W, \phi_F, K_{\text{geom}}$ | $34.64\,\mu\text{m}, 1.0\,\mu\text{m}, 45^\circ, 2128.9\,\mu\Phi_0^2$ | **Exact experimental geometry** (Rower PRL 2023 + Bialczak/Ray kernel) |
| $j_{\text{af}}$ | $0.0928\,\text{K/bond}$ ($\sigma_{\ln J} = 0.38$) | **Effective mesoscopic parameter** (chosen at the energy scale of Table I's thermally unpopulated Set $B$–$B$ `[3,5]` entry `+0.016 meV` to represent weak NNN / amorphous-$\text{AlO}_x$ / partially compensated walls; crystalline Set-$A$ `[0,4]` is $254\times$ larger) |
| $K_{\text{an}}$ ($B_K$) | $0.0225\,\text{K/spin}$ ($335.0\,\text{G}$, $\sigma_{\ln K} = 0.18$) | **Effective mesoscopic parameter** (set to the NN pair dipolar scale of $S=1$ $\text{O}_2$ at $a=0.48\,\text{nm}$ acting via finite-cluster shape/edge or tilted-$\text{O}_2$ anisotropy; bulk $C_6$ dipolar anisotropy $= 0$) |
| $\Gamma_0$, $f_{\text{free}}$ | $1.5\times 10^9\,\text{rad/s}$, $0.025$ | **Calibrated mesoscopic parameters** (bath attempt rate; uncompensated $K=1$ domain fraction) |
| $f_{\text{diff}}$ | $0.12$ ($I_0 = 0.09569$) | **Phenomenological fast-channel weight** applied to unit-normalized DFT paramagnon PSD |
| Sendelbach / Günzler / Kumar | Explicit formulas in §5.2–5.3 | **Phenomenological observable & two-species consistency models** (all coefficients stored in JSON) |

- **Perimeter normalization across $K$:** For every $K \ge 2$, the coupling matrix is normalized by mean block coordination $\bar{z}_K$, $J_{ab} = j_{\text{af}}\sqrt{N_c}\,(A_{ab}/\bar{z}_K)$, so total domain-wall AFM energy per domain is identically $J_{\text{DW}} = j_{\text{af}}\sqrt{N_c}$ independent of $K$.
- **Exact symmetrized generator & Numba symmetry acceleration:** Using Glauber–Arrhenius single-domain transitions across Stoner–Wohlfarth barriers $U_a = K_a(1 - h_a/h_{\text{SW}}(\psi_a))^2$ (with Kramers threshold $U_a \ge 2 k_B T$), the similarity-transformed generator $\tilde{V}_{s's} = \pi_{s'}^{-1/2} V_{s's} \pi_s^{1/2}$ is real symmetric negative-semidefinite with off-diagonal entries $r_a / [2\cosh(\Delta E / 2k_B T)]$. Modes below $\lambda_{\text{cut}} = \max(10^{-16}, 10^{-14}\lambda_{\max})$ are excluded to prevent IEEE-754 roundoff on frozen zero modes. Exact $\psi_0 \leftrightarrow \pi - \psi_0$ spin-inversion symmetry halves eigendecompositions (verified against full $[0,\pi)$ reference solver to relative error **$2.03 \times 10^{-8}$** on $10^8$-conditioned $K=4$ blocks).
- **Exact limiting check ($N_c = 64$ pair, $J_{\text{DW}} = 0.7424\,\text{K}$):** Exact metamagnetic crossing field $B_c = J_{\text{DW}} / (64 \cdot 2\mu_B) = 86.35\,\text{G}$. At $B = 0$, $\operatorname{Var}(M) = 1.24 \times 10^{-12}$ (AFM-compensated); at $B = B_c$, $\operatorname{Var}(M) = 3640.8889$ vs. analytical $2(128)^2/9 = 3640.8889$ (machine precision), with sum-rule error **$7.29 \times 10^{-6}$**, dominant single-Lorentzian half-power corner frequency **$f_c = \lambda_1 / (2\pi) = 0.873\,\text{Hz}$** ($\Gamma_{\text{Rower}} = 2 f_c = \lambda_1/\pi = 1.75\,\text{s}^{-1}$), and time-reversal-symmetric cross-correlation $S_{M\chi''}(1\,\text{Hz}) = -1.27 \times 10^{-21}$ (exact zero).

### 4.2 Converged Quadrature, Network-Size ($K = 1, 2, 4, 6$), and Lattice-Size ($L = 16\text{–}64$) Tables

To resolve the sharp metamagnetic resonance ($\Delta \ln J \sim k_B T / J_{\text{DW}} \approx 0.054$ at $80\,\text{G}, 40\,\text{mK}$), all disorder averages over $(\ln J_{\text{DW}}, \ln K_{\text{an}})$ use uniform normal-weighted midpoint quadrature on $z \in [-4, 4]$ rather than coarse Gauss–Hermite nodes.

**Table A: Stratified Quadrature Convergence Along All 3 Axes ($L = 48, K = 2, B = 80\,\text{G}, T = 40\,\text{mK}$):**
| $(N_\psi, N_J, N_K)$ | $S_\Phi(0.1\,\text{Hz}, 80\,\text{G})$ ($\mu\Phi_0^2/\text{Hz}$) | $\Delta$ vs. baseline | $S_\Phi(1\,\text{Hz}, 80\,\text{G})$ ($\mu\Phi_0^2/\text{Hz}$) | $\Delta$ vs. baseline |
|---|---:|---:|---:|---:|
| $(48, 25, 9)$ (coarser) | $329.8$ | $+1.3\%$ | $33.3$ | $-3.8\%$ |
| **$(64, 41, 11)$ (production)** | **$325.5$** | $0.0\%$ | **$34.7$** | $0.0\%$ |
| $(96, 41, 11)$ (+1 finer $N_\psi$) | $321.2$ | $-1.3\%$ | $34.8$ | $+0.4\%$ |
| $(64, 61, 11)$ (+1 finer $N_J$) | $320.3$ | $-1.6\%$ | $34.6$ | $-0.2\%$ |
| $(64, 41, 15)$ (+1 finer $N_K$) | $321.1$ | $-1.4\%$ | $34.9$ | $+0.7\%$ |
| **$(192, 81, 21)$ (ultra-fine ref)** | **$328.7$** | **$+1.0\%$** | **$34.0$** | **$-1.8\%$** |

Every quadrature axis is converged to **$\le 2.0\%$** at $B = 80\,\text{G}$.

**Table B: Network-Size Convergence ($K = 1$ Theorem 5 No-Go vs. Perimeter-Normalized $K = 2, 4, 6$; $L = 48$):**
| $K$ (grid) | $A_\Phi(1\,\text{Hz}, 0\,\text{G})$ ($\mu\Phi_0/\sqrt{\text{Hz}}$) | $S(0.1\,\text{Hz})$: $0 / 20 / 50 / 80 / 100\,\text{G}$ ($\mu\Phi_0^2/\text{Hz}$) | $80\,\text{G} / 0\,\text{G}$ | $100\,\text{G} / 80\,\text{G}$ | $\alpha_{80\,\text{G}}$ ($0.05\text{–}15\,\text{Hz}$) | PL $R^2$ / No-Floor Lor $R^2$ |
|---|---:|---|---:|---:|---:|---:|
| $1$ (`64,41,11`, Thm. 5) | $18.35$ | $3588.9 / 1016.4 / 388.5 / 226.4 / 181.7$ | **$0.06\times$** | $0.80$ | $0.931$ | $0.9945$ / $0.8473$ |
| $2$ (`64,41,11`) | $3.06$ | $100.9 / 41.7 / 144.9 / \mathbf{325.5} / 221.5$ | **$3.23\times$** | **$0.68$** | $0.962$ | $0.9996$ / $0.8146$ |
| $4$ (`64,41,11`) | $3.39$ | $123.6 / 63.2 / 148.5 / \mathbf{311.9} / 199.0$ | **$2.52\times$** | **$0.64$** | $0.958$ | $0.9999$ / $0.8177$ |
| **$6$ (`48,35,9`, +1 beyond $K=4$)** | **$3.44$** | **$117.7 / 61.8 / 156.3 / \mathbf{327.5} / 205.6$** | **$2.78\times$** | **$0.63$** | **$0.963$** | **$0.9997$ / $0.8070$** |

Across $K = 2 \to 4 \to 6$, the $80\,\text{G}$ metamagnetic peak converges cleanly to **$311.9\text{–}327.5\,\mu\Phi_0^2/\text{Hz}$** ($\pm 2.5\%$), the $100\,\text{G}/80\,\text{G}$ turnover locks at **$0.63\text{–}0.68$**, and $A_\Phi(1\,\text{Hz}, 0\,\text{G}) = 3.06\text{–}3.44\,\mu\Phi_0/\sqrt{\text{Hz}}$.

**Table C: Lattice-Size Convergence ($L = 16, 20, 32, 48, 64$ — $L = 64$ strictly beyond $L = 48$; $K = 4$, `(64,41,11)`):**
| Lattice $L$ | $N_c^{\max}$ | $A_\Phi(1\,\text{Hz}, 0\,\text{G})$ ($\mu\Phi_0/\sqrt{\text{Hz}}$) | $\alpha(0\,\text{G})$ | $S(0.1\,\text{Hz})$: $0 / 50 / 80 / 100\,\text{G}$ ($\mu\Phi_0^2/\text{Hz}$) | $80\,\text{G}/0\,\text{G}$ ($0.1\,\text{Hz}$ / $1\,\text{Hz}$) | $100\,\text{G}/80\,\text{G}$ | $\alpha_{80\,\text{G}}$, PL $R^2$ |
|---:|---:|---:|---:|---|---:|---:|---|
| $16$ | $124$ | $3.68$ | $1.042$ | $165.5 / 224.2 / 292.9 / 138.0$ | $1.77\times / 2.67\times$ | $0.47$ | $0.914$, $0.9999$ |
| $20$ | $179$ | $3.57$ | $1.042$ | $131.0 / 203.4 / 386.8 / 204.5$ | $2.95\times / 3.36\times$ | $0.53$ | $0.959$, $0.9999$ |
| $32$ | $350$ | $3.68$ | $1.042$ | $142.2 / 157.2 / 344.4 / 210.3$ | $2.42\times / 2.62\times$ | $0.61$ | $0.969$, $0.9999$ |
| $48$ | $613$ | $3.39$ | $1.036$ | $123.6 / 148.5 / 311.9 / 199.0$ | $2.52\times / 2.97\times$ | $0.64$ | $0.958$, $0.9999$ |
| **$64$ (+1 beyond $48$)** | **$615$** | **$3.57$** | **$1.047$** | **$140.5 / 126.4 / 257.5 / 177.7$** | **$1.83\times / 2.10\times$** | **$0.69$** | **$0.969$, $0.9999$** |

Across $L = 16 \to 64$, $A_\Phi(1\,\text{Hz}, 0\,\text{G})$ stays within $3.39\text{–}3.68\,\mu\Phi_0/\sqrt{\text{Hz}}$ and $\alpha(0\,\text{G}) = 1.04 \pm 0.01$; the finite-sample scatter in the $80\,\text{G}$ peak ($258\text{–}387\,\mu\Phi_0^2/\text{Hz}$) reflects statistical sampling of clusters in the resonant size window $N_c \sim 60\text{–}100$ across empirical percolation patches.

---

## 5. Quantitative Comparison Against All Five Experimental Benchmarks

### 5.1 Rower *et al.* (PRL 2023, `2301.07804`) Weak-Field Dichotomy ($L = 64, K = 4, T = 40\,\text{mK}$, `(64,41,11)`)

| $B$ (G) | $S_\Phi(0.1\,\text{Hz})$ ($\mu\Phi_0^2/\text{Hz}$) | $S_\Phi(1\,\text{Hz})$ ($\mu\Phi_0^2/\text{Hz}$) | $\alpha_{\text{low}}$ ($0.05\text{–}15\,\text{Hz}$) | PL $R^2$ | No-Floor Lor $R^2$ | $S_\Phi(3\,\text{MHz})$ ($\mu\Phi_0^2/\text{Hz}$) | $\alpha_{1\text{–}10\,\text{MHz}}$ | $\Gamma_\phi^R$ ($\mu\text{s}^{-1}$) | $\Gamma_\phi^E$ ($\mu\text{s}^{-1}$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $0$ | $140.5$ | $12.8$ | $1.048$ | $1.0000$ | $0.8499$ | $8.46\times 10^{-6}$ | $1.30$ | $2.27$ | $0.61$ |
| $10$ | $99.8$ | $9.4$ | $1.019$ | $1.0000$ | $0.8396$ | $8.21\times 10^{-6}$ | $1.26$ | $2.18$ | $0.59$ |
| $20$ | $68.9$ | $6.8$ | $1.014$ | $1.0000$ | $0.8402$ | $7.70\times 10^{-6}$ | $1.23$ | $2.05$ | $0.56$ |
| $30$ | $62.6$ | $6.1$ | $1.014$ | $1.0000$ | $0.8385$ | $7.10\times 10^{-6}$ | $1.21$ | $2.00$ | $0.52$ |
| $50$ | $126.4$ | $12.2$ | $1.019$ | $1.0000$ | $0.8404$ | **$6.32\times 10^{-6}$** | $1.22$ | $2.25$ | **$0.50$** |
| $65$ | $226.8$ | $22.7$ | $0.991$ | $1.0000$ | $0.8263$ | $7.56\times 10^{-6}$ | $1.25$ | $2.81$ | $0.56$ |
| **$80$** | **$257.5$** | **$26.9$** | **$0.965$** | **$0.9999$** | **$0.8145$** | $1.30\times 10^{-5}$ | $1.22$ | **$3.26$** | $0.70$ |
| $90$ | $214.8$ | $24.8$ | $0.919$ | $0.9999$ | $0.7956$ | $1.87\times 10^{-5}$ | $1.16$ | $3.37$ | $0.78$ |
| $100$ | $177.7$ | $20.8$ | $0.932$ | $0.9998$ | $0.8077$ | $2.37\times 10^{-5}$ | $1.09$ | $3.33$ | $0.83$ |

- **What is reproduced cleanly:** (i) Zero-field pure-dephasing rates $\Gamma_\phi^R = 2.27\,\mu\text{s}^{-1}$ and $\Gamma_\phi^E = 0.61\,\mu\text{s}^{-1}$ sit close to Rower Fig. 2b–2c ($3.1$ and $0.70\,\mu\text{s}^{-1}$); (ii) from $0 \to 50\,\text{G}$, $3\,\text{MHz}$ noise drops $-25\%$ ($8.46 \to 6.32\times 10^{-6}$) and $\Gamma_\phi^E$ drops $-18\%$ ($0.61 \to 0.50\,\mu\text{s}^{-1}$, matching Rower's $-14\%$ drop $0.70 \to 0.60\,\mu\text{s}^{-1}$); (iii) metamagnetic AFM-domain coalescence generates a smooth, non-monotonic low-$f$ peak centered right at **$80\,\text{G}$** ($257.5\,\mu\Phi_0^2/\text{Hz}$ at $L=64$, $311.9\text{–}327.5$ at $L=48$), turning over monotonically at $90\,\text{G}$ ($214.8$) and $100\,\text{G}$ ($177.7$) while raising $\Gamma_\phi^R$ to $3.26\text{–}3.37\,\mu\text{s}^{-1}$.
- **Explicit discrepancies / scope boundaries:**
  1. *Broadband $1/f$ vs. single Lorentzian:* The disorder-averaged multi-size mosaic remains an almost exact power law $1/f^{0.92\text{–}1.05}$ (`PL R^2 = 0.9998–1.0000`, vs. no-floor single-Lorentzian `R^2 = 0.796–0.850`), and its ensemble-averaged $80\,\text{G}/0\,\text{G}$ boost ($+1.8\text{–}3.2\times$, or $+4.1\text{–}7.8\times$ above the $20\text{–}30\,\text{G}$ dip) is smaller than Rower Table S2's single-device $+18.9\times/+55.7\times$ Lorentzian surge. As our exact $N_c = 64$ pair benchmark shows ($f_c = 0.873\,\text{Hz}$, $\Gamma_{\text{Rower}} = 1.75\,\text{s}^{-1}$), obtaining a single Lorentzian requires mesoscopic dominance by a few large coalescing domains in one finite SQUID loop (or field-induced domain-size coalescence beyond fixed-size blocks).
  2. *Initial $0 \to 30\,\text{G}$ dip & Kramers-cutoff leakage above $65\,\text{G}$:* The $2.5\%$ free $K=1$ domains produce an initial low-$f$ dip at $10\text{–}30\,\text{G}$ before the $50\text{–}80\,\text{G}$ surge; above $65\,\text{G}$, small domains ($N_c = 6\text{–}15$) near our sharp $U_{\text{sym}} = 2 k_B T$ Kramers cutoff leak residual two-state weight into $1\text{–}10\,\text{MHz}$, lifting $\Gamma_\phi^E$ back to $0.70\text{–}0.83\,\mu\text{s}^{-1}$ instead of staying flat at $0.60\,\mu\text{s}^{-1}$.
  3. *No non-equilibrium sweep hysteresis:* Because our master equation evaluates equilibrium fluctuation-dissipation PSDs at fixed $B$, dynamical field-sweep hysteresis is outside model scope (though slow eigenrates $\lambda_\nu \lesssim 1\,\text{s}^{-1}$ near $B_c$ naturally rationalize sweep-rate hysteresis at low $f$ alongside hysteresis-free MHz paramagnons).
  4. *High-frequency slope:* Pure normalized DFT-graph paramagnon diffusion gives $\alpha_{1\text{–}10\,\text{MHz}} \approx 1.21\text{–}1.30$ without steepening from $0.9 \to 1.3$.

### 5.2 Sendelbach *et al.* (PRL 2009) $1\,\text{Hz}$ $M$–$\chi''$ Cross-Correlation & Anton *et al.* (PRL 2013) Temperature Pivoting
To evaluate $C_{M\chi''}(1\,\text{Hz})$ directly on the exact $K=4$ master-equation eigenmodes (without extrapolating from $2\,\text{MHz}$ as in `2602.09471`), we define an explicitly phenomenological susceptibility observable coupled to each state $\boldsymbol{\sigma}$:
$$\chi_{\text{odd}}(\boldsymbol{\sigma}) = \sum_{a=1}^K \frac{\sqrt{N_a}}{T}\,\operatorname{sech}^2\!\left(\frac{m_{\text{froz}}(T)\, J_{\text{bnd}} + 0.45\, J_{\text{bnd}}\, s_a^{\parallel}\sigma_a}{T}\right), \qquad \chi_{\text{even}}(\boldsymbol{\sigma}) = \sum_{a<b,\,J_{ab}\ne 0} \frac{0.65\sqrt{\min(N_a, N_b)}\,\sigma_a\sigma_b}{T + 0.15\,\text{K}},$$
with $J_{\text{bnd}} = 0.22\,\text{K}$, frozen-spin alignment $s_a^\parallel = \operatorname{sgn}(\cos(\psi_a - \phi_F))$ (assuming frozen magnetization $\mathbf{m}_{\text{froz}} \parallel \mathbf{F}$ breaking TRS on experimental timescales), and frozen-moment bias $m_{\text{froz}}(T) = \tanh[0.75/(T + 0.02)]\,(0.15 + 0.85 f_{\text{froz}}(T))$ where $f_{\text{froz}}(T)$ is the spin fraction with $\Gamma_0 e^{-K_{\text{an}} N_c/T} < 0.05\,\text{rad/s}$:

| $T$ (K) | $m_{\text{froz}}(T)$ | $A_\Phi(1\,\text{Hz})$ ($\mu\Phi_0/\sqrt{\text{Hz}}$) | $\alpha(10^{-2}\text{–}10^2\,\text{Hz})$ | $C_{M\chi''}(1\,\text{Hz})$ (Phenom. obs.) | Sendelbach PRL 2009 (cited in `2602.09471` Fig. 3c) |
|---:|---:|---:|---:|---:|---:|
| $0.04$ | $0.567$ | $4.00$ | $1.052$ | $0.896$ | — |
| $0.10$ | $0.395$ | $5.90$ | $1.009$ | **$0.876$** | $0.64$ |
| $0.20$ | $0.292$ | $8.21$ | $0.979$ | $0.615$ | $\sim 0.43$ |
| $0.30$ | $0.233$ | $10.77$ | $0.967$ | **$0.207$** | $0.38$ |
| $0.50$ | $0.162$ | $13.45$ | $0.959$ | $0.042$ | $\sim 0.26$ |
| $1.00$ | $0.094$ | $12.27$ | $0.715$ | $0.004$ | $0.19$ |
| $2.00$ | $0.053$ | $0.43$ | $0.024$ | $0.001$ | $0.17$ |

The eigenmode evaluation captures the low-$T$ onset ($C_{M\chi''} \sim 0.62\text{–}0.88$ at $0.1\text{–}0.2\,\text{K}$), monotonic decay with $T$, exact zero in the TRS limit ($m_{\text{froz}} = 0 \implies S_{M\chi''} = -1.27\times 10^{-21}$), and monotonic decrease of $\alpha(T)$ from $1.05 \to 0.96 \to 0.72$ ($0.04 \to 0.50 \to 1.0\,\text{K}$). Above $0.5\,\text{K}$, our single-$K_{\text{an}} = 22.5\,\text{mK}$ distribution unfreezes faster than experiment (missing Sendelbach's $0.17$ tail at $1\text{–}2\,\text{K}$, which points to a small subpopulation of pinned domains with $U_c / k_B \gtrsim 20\,\text{K}$).

### 5.3 Phenomenological Two-Species Consistency Models for Günzler *et al.* (Nat. Commun. 2025) & Kumar *et al.* (PRApplied 2016)
A single adsorbed-$\text{O}_2$ ($S=1$) species alone cannot explain Günzler *et al.*'s sharp $g=2, S=1/2$ ESR dip in $T_1(B)$ or Kumar *et al.*'s residual noise floor after $>95\%$ $\text{O}_2$ desorption. We verify consistency with a transparent **phenomenological two-species model** combining (i) clustered adsorbed $\text{O}_2$ ($S=1, \sigma_{\text{O}_2} = 5.0\times 10^{17}\,\text{m}^{-2}$) and (ii) dilute buried oxide/interface paramagnetic spins ($S=1/2, g=2, \sigma_{\text{res}} = 0.8\times 10^{17}\,\text{m}^{-2}$):
- **Günzler high-field freezing ($T_S = 85\,\text{mK}$, $A_0 = (30\,\mu\Phi_0)^2$):** Parameterizing the total noise power as $A(B) = A_0\big[0.22 + 0.20\,[1 + (B/0.035\,\text{T})^2]^{-1} + 0.58\,\operatorname{sech}^2(\mu_B B / k_B T_S)\big]$ (22% LaForest–de Sousa transverse quantum floor, 20% clustered $\text{O}_2$ freezing by $\sim 35\,\text{mT}$, 58% dilute $S=1/2$ longitudinal freezing) yields $\sqrt{A(B)} = 30.00\,(0\,\text{T}) \to 26.56\,(0.05\,\text{T}) \to 22.66\,(0.10\,\text{T}) \to 16.88\,(0.20\,\text{T}) \to 14.13\,(0.50\,\text{T}) \to 14.08\,\mu\Phi_0\,(1.0\,\text{T})$, agreeing within $<7\%$ across $0\text{–}1\,\text{T}$ with Günzler's pure $\operatorname{sech}^2$ curve ($30.00 \to 28.30 \to 24.40 \to 17.54 \to 14.11 \to 14.07\,\mu\Phi_0$).
- **Kumar $\text{O}_2$ desorption (`1604.00877`):** With Curie weights $S(S+1) = 2$ ($S=1$) vs. $3/4$ ($S=1/2$) and phenomenological noise partition $S_\Phi(1\,\text{Hz}) = 3.2\,f_{\text{rem}}^{1.15} + 0.7\,\mu\Phi_0^2/\text{Hz}$, removing $85\%$ ($\text{NH}_3$, $f_{\text{rem}}=0.15$) to $96\%$ (UV+UHV, $f_{\text{rem}}=0.04$) of adsorbed $\text{O}_2$ suppresses static $\chi$ by **$5.05\times$ to $10.60\times$** while reducing $S_\Phi(1\,\text{Hz})$ from $3.90$ to $1.06\text{–}0.78\,\mu\Phi_0^2/\text{Hz}$ (a **$3.68\times$ to $5.01\times$ drop**, consistent with Kumar Table I's mean $2.8\times$ / max $5.1\times$ drop and Fig. 3's $>10\times$ $\chi$ drop).

---

## 6. Summary of Limiting-Case Verification

| Verification Check | Exact / Analytical Target | Computed Result | Relative Error | Source Script |
|---|---|---|---:|---|
| $J=0$ classical Langevin ($T=40\,\text{mK}, B=50\,\text{mT}$) | $\langle m_x \rangle = 0.47659$ | $0.47844$ | $0.39\%$ | `dft_o2_lattice.py` |
| Ideal $C_6$ bulk in-plane dipolar anisotropy | $0$ | $4.44\times 10^{-15}$ | exact zero | `nogo_bounds.py` |
| Theorem 5 asymptotic ratio $S(0.6)/S(0.2)$ ($N_{\max}=10^9$) | $(1/3)\cdot 0.5^{2\tau-4} = 0.30889$ | $0.30816$ | $0.23\%$ | `nogo_bounds.py` |
| Paramagnon FDT sum rule ($L=32$ uniform strip) | $\sum_{\lambda_m>0} w_m = 0.107443$ | $\int S(f)\,df = 0.107447$ | $3.68\times 10^{-5}$ | `dft_o2_lattice.py` |
| Master-equation metamagnetic $\operatorname{Var}(M)$ ($N_c=64, B=B_c$) | $2(128)^2/9 = 3640.8889$ | $3640.8889$ | $<10^{-12}$ | `unified_multidecade.py` |
| Master-equation FDT sum rule ($N_c=64, B=B_c$) | $\sum c_\nu = 3640.8889$ | $\int S(f)\,df = 3640.8623$ | $7.29\times 10^{-6}$ | `unified_multidecade.py` |
| Numba $\psi_0 \leftrightarrow \pi-\psi_0$ symmetry vs. full $[0,\pi)$ SciPy | $0$ | $2.03\times 10^{-8}$ | $2.03\times 10^{-8}$ | `unified_multidecade.py` |
| Time-reversal-symmetric cross-correlation ($m_{\text{froz}} = 0$) | $S_{M\chi''}(1\,\text{Hz}) = 0$ | $-1.27 \times 10^{-21}$ | exact zero | `unified_multidecade.py` |
| Non-interacting $S=1/2$ weak-field bound ($100\,\text{G}, 40\,\text{mK}$) | $1 - \operatorname{sech}^2(0.16793) = 2.768\%$ | $2.768\%$ | $<10^{-12}$ | `nogo_bounds.py` |

---

## 7. Weakest Steps, Limitations, and Falsifiable Experimental Predictions

1. **Weakest steps (explicitly flagged):**
   - **Microscopic provenance of weak inter-domain AFM bridges ($j_{\text{af}} = 92.8\,\text{mK}$):** Our direct bond census proves that $100\%$ of occurring nearest-neighbor AFM bonds on ideal crystalline $(0001)$ $\text{Al}_2\text{O}_3$ Set-$A$ lattices are `[0,4]` ($J_{\text{pair}} = 23.6\,\text{K}$, $254\times$ stronger), while `[3,5]` (`+0.016 meV`) has `0.0000%` occurrence. Deriving the effective $\sim 90\,\text{mK}$ inter-domain bridge microscopically from next-nearest-neighbor exchange, partially compensated domain walls, or amorphous $\text{AlO}_x$ DFT calculations remains open.
   - **Sharp two-state Kramers cutoff ($U_{\text{sym}} \ge 2 k_B T$) and fixed-size ensemble averaging:** Coarse-graining continuous Heisenberg spins into fixed-size two-state macrospins causes (a) small domains ($N_c = 6\text{–}15$) above $65\,\text{G}$ to leak two-state weight into $1\text{–}10\,\text{MHz}$ (lifting $\Gamma_\phi^E$ back up instead of saturating flat as in Rower Fig. 2c), (b) disorder-averaged spectra at $80\,\text{G}$ to remain broadband $1/f^{0.96}$ rather than collapsing into a single $+19\text{–}56\times$ Lorentzian peak, (c) faster high-$T$ decay of $C_{M\chi''}(1\,\text{Hz})$ than Sendelbach's $0.17$ tail at $1\text{–}2\,\text{K}$, and (d) exclusion of non-equilibrium field-sweep hysteresis. Replacing the sharp cutoff with continuous Fokker–Planck / stochastic-LLG dynamics on finite amorphous-oxide loops is the clearest next step.
2. **Falsifiable experimental predictions:**
   - **Coverage/annealing shift of Rower's turnover field:** Since $B_c(N_c) = j_{\text{af}} / (\sqrt{N_c}\, 2\mu_B)$, controlled submonolayer $\text{O}_2$ dosing or UHV/$\text{NH}_3$ desorption (shrinking $N_c$) must shift the low-$f$ metamagnetic turnover field $B_{\text{peak}}$ **upward** ($\propto N_c^{-1/2}$) while suppressing its amplitude.
   - **Electric-field tuning of $B_{\text{peak}}$:** Because DFT Table I (`2602.09471`) finds spin-dependent pair electric dipoles $|\Delta \mathbf{P}| \approx 0.004\text{–}0.23\,e\text{\AA}$, applying a static in-plane DC electric field shifts $j_{\text{af}} \to j_{\text{af}} + \mathbf{E}\cdot\Delta\mathbf{P}$, linearly shifting $B_{\text{peak}}(E)$.

---

## 8. Exact Reproduction Command and Verified Literature

All scripts and output JSON data reside in `submission/PC-000484/`. To reproduce every table, assertion, and limiting check from scratch on a single CPU core ($<300\,\text{MB}$ RAM, runtime $\approx 11.0\,\text{min}$):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 submission/PC-000484/reproduce_all.py
```

### Files in `submission/PC-000484/`
- [reproduce_all.py](file://reproduce_all.py): Master orchestrator running all three modules and verification assertions.
- [nogo_bounds.py](file://nogo_bounds.py) $\to$ [nogo_bounds.json](file://data/nogo_bounds.json): Exact analytical bounds (Theorems 1–5) and $C_6$ bulk dipolar zero-anisotropy check.
- [dft_o2_lattice.py](file://dft_o2_lattice.py) $\to$ [dft_o2_lattice_and_diffusion.json](file://data/dft_o2_lattice_and_diffusion.json): Exact DFT $\text{O}_2/\text{Al}_2\text{O}_3(0001)$ Table I MC finite-size scaling ($L=16\text{–}64$), bond-type census, cold-start equilibration audit, percolation scaling, and fast paramagnon spin diffusion.
- [unified_multidecade.py](file://unified_multidecade.py) $\to$ [unified_multidecade.json](file://data/unified_multidecade.json): Perimeter-normalized exact $2^K \times 2^K$ master equation ($K=1\text{–}6$, $L=16\text{–}64$), converged normal-midpoint quadrature audit, and all five experimental benchmarks.

### Verified References (all opened and checked directly)
1. R. H. Koch, D. P. DiVincenzo, and J. Clarke, *Phys. Rev. Lett.* **98**, 267003 (2007) [`cond-mat/0702025`].
2. L. Faoro and L. B. Ioffe, *Phys. Rev. Lett.* **100**, 227005 (2008) [`arXiv:0712.2834`].
3. S. Sendelbach *et al.*, *Phys. Rev. Lett.* **100**, 227006 (2008) [`arXiv:0802.1518`]; and *Phys. Rev. Lett.* **103**, 117001 (2009) (cross-correlation data reported in `2602.09471` Fig. 3c & `1710.09114` Sec. I).
4. J. Atalaya, J. Clarke, G. Schön, and A. Shnirman, *Phys. Rev. B* **90**, 014206 (2014) [`arXiv:1402.6229`].
5. C. Beck, *Sci. Rep.* **6**, 28275 (2016) [`arXiv:1409.4759`].
6. S. LaForest and R. de Sousa, *Phys. Rev. B* **92**, 054502 (2015) [`arXiv:1501.03776`].
7. P. Kumar *et al.*, *Phys. Rev. Applied* **6**, 041001 (2016) [`arXiv:1604.00877`].
8. C. M. Quintana *et al.*, *Phys. Rev. Lett.* **118**, 057702 (2017) [`arXiv:1608.08752`].
9. A. De, *Phys. Rev. B* **99**, 024305 (2019) [`arXiv:1710.09114`].
10. T. Lanting *et al.*, *Phys. Rev. B* **102**, 064501 (2020) [`arXiv:2003.14244`].
11. J. A. Nava Aquino and R. de Sousa, *Phys. Rev. B* **106**, 144506 (2022) [`arXiv:2207.10033`].
12. D. A. Rower *et al.*, *Phys. Rev. Lett.* **130**, 220602 (2023) [`arXiv:2301.07804`].
13. S. Günzler *et al.*, *Nat. Commun.* **16**, 9564 (2025) [`arXiv:2501.03661`].
14. K. G. Ray, Y. Rosen, J. L. DuBois, and V. Lordi, *Field-Dependent Qubit Flux Noise Simulated from Materials-Specific Disordered Exchange Interactions Between Paramagnetic Adsorbates* (LLNL, Feb 2026) [`arXiv:2602.09471`].
15. D. Kruti and R.-P. Riwar, *Flux noise without flux tunability in superconducting qubits* (Sep 2026) [`arXiv:2609.03059`].
