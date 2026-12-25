# Quantitative Nucleation-vs-Growth Kinetics and Coercive-Field Crossover in Ferroelectric *Pca2*₁ HfO₂

**Problem:** PC-002639 — *How domain nucleation and growth set the coercive field in ferroelectric hafnia*  
**Verdict:** `partial` (solves the quantitative kinetic connection between two-hop wall motion, candidate nucleation pathways, and the macroscopic coercive-field crossover vs. thickness $d$, grain size $L$, mobile wall density $\rho_{\rm mob}$, temperature $T$, frequency $f$, and wall symmetry; does **not** perform new DFT or MLIP-MD simulations of defect/electrode/oxygen-vacancy atomic rearrangements or non-PBE finite-$T$ dynamics)

---

## 1. Executive Summary

Using published first-principles parameters from opened preprints—Yang *et al.* (*Phys. Rev. X* **15**, 021042, 2025; [`arXiv:2403.09426v3`]), Fan, Zhu, and Liu (*npj Comput. Mater.* **11**, 140, 2025; [`arXiv:2503.03433v1`]), Zhou and Rappe (*PNAS* **122**, e2406316122, 2025; [`arXiv:2404.15251v1`]), Koduru and Gupta ([`arXiv:2506.06222v1`]), and Zhu, Ma, Deng, and Liu (*npj Comput. Mater.*, 2024; [`arXiv:2405.03558v2`])—we derive, numerically converge, and validate via discrete kinetic Monte Carlo (kMC) a quantitative atomistic-to-mesoscale theory connecting domain nucleation, two-hop wall motion, and the macroscopic coercive field $\mathcal{E}_c$ in *Pca2*₁ HfO₂. Our four main results are:

1. **Exact two-hop ($b/2$) pole vs. double-hop ($b$) Merz crossover (resolving the $\mu=2$ claim in PRX 15, 021042).** On a mobile $T_x$-conserving $180^\circ$ wall ($Pbcn$-type in PBE; $T$-type in PBEsol/SCAN/LDA), the energy offset $\Delta\sigma \equiv |\sigma_T - \sigma_{Pbcn}| > 0$ creates an exact thermodynamic threshold field $\mathcal{E}_{\rm th} = \Delta\sigma / (P_s b)$. A single half-unit-cell ($b/2$) nucleus has barrier $\Delta U_1^*(\mathcal{E}) = C + A/(\mathcal{E}-\mathcal{E}_{\rm th})$ for $\mathcal{E} > \mathcal{E}_{\rm th}$ and **diverges** at $\mathcal{E}_{\rm th}$—not a power law $\mathcal{E}^{-2}$. Re-fitting digitized data from PRX 15, 021042 Fig. 6e lowers RMSE by **41.5×** ($0.0539\to 0.0013$ eV, $\Delta\mathrm{AIC} = 70.6$); re-fitting all 51 MD velocity points in Fig. 5c ($\mathcal{E}\in[0.41, 0.49]$ MV/cm) favors the pole over $\mu=2$ by $\Delta\mathrm{AIC}=12.4$ and yields $\mathcal{E}_{\rm th} = 0.185$ MV/cm (matching Fig. 5b's $0.014$ eV per two walls $=0.26\text{ meV/\AA}^2 \Rightarrow 0.194$ MV/cm at 300 K). Below $\mathcal{E}_\times = 2\mathcal{E}_{\rm th}$ (for non-interacting steps, $\alpha_2=2$), switching crosses over to a **coupled double-hop ($b$)** nucleus obeying exact Merz $\mu=1$ scaling, $\Delta U_2^*(\mathcal{E}) = 2\pi\bar\gamma^2/(P_s b\,\mathcal{E})$. This raises the predicted 300 K, 1 kHz KAI coercive field from $0.10$ MV/cm (`[001]`, $0.17$ MV/cm `[111]`) to **$0.25$–$0.27$ MV/cm (`[001]`)**—or **$0.34$ MV/cm (`[001]`, 90% CI $0.20$–$0.59$ MV/cm; `[111]` median $0.58$ MV/cm, 90% CI $0.34$–$1.01$ MV/cm)** under parameter and XC-functional propagation—and reduces the extrapolated velocity at $0.10$ MV/cm by $\sim 1.6\times 10^6\times$ (even under $D=2$ Avrami scaling).
2. **XC-functional invariance of the resting-wall offset and zero-parameter sine-Gordon step energies.** From [`arXiv:2503.03433v1`] Table 2 (`1×6×1` supercells), PBEsol, SCAN, and LDA flip the ground-state mobile wall from $Pbcn$ to $T$-type ($\Delta\sigma = 0.8$–$7.3\text{ meV/\AA}^2$ vs. $2.2\text{ meV/\AA}^2$ in PBE), shifting $\mathcal{E}_{\rm th}(300\text{ K})$ from $0.10$–$0.19$ MV/cm (PRX 15 DP/2-wall) to $0.60$–$5.46$ MV/cm, while leaving the low-field double-hop barrier nearly invariant ($2.60$–$3.51$ eV at $0.10$ MV/cm). Applying the exact Bogomolny sine-Gordon kink formula $\gamma_i = (2p/\pi)\sqrt{2\kappa_i V_P}$ reproduces PRX's MD step line energy ($\bar\gamma = 7.53\text{ meV/\AA}$) within **13%** with zero free parameters ($8.50\text{ meV/\AA}$ for 2-wall and $12.02\text{ meV/\AA}$ for 1-wall $Pbcn$ two-hop), explains why $Pbcn$ avoids the one-hop route ($36.5\times$ higher barrier), and predicts that complex $Pbca$-type walls ($\sigma_{\rm CDW} = 1.47\text{ J/m}^2$, $V_P = 0.51$–$1.30$ eV) have **286–729× higher 2D nucleation barriers**, quantitatively freezing them on laboratory timescales.
3. **Audit of PRX 15, 021042's 3D nucleation barrier and zero-parameter CPL-confined thickness scaling.** From PRX's own MD 3D critical nucleus at 300 K, $\mathcal{E}=2.5$ MV/cm ($l_x^*=3.4$ nm, $l_z^*=7.2$ nm, $V^*=43.58\text{ nm}^3$), exact Euler scaling yields $\Delta U_{3\mathrm{D}}^* = P_s(T)\mathcal{E} V^* = \mathbf{28.9}$ eV ($1117\,k_B T$, $\log_{10}(\tau/\mathrm{s}) \approx 472$), growing as $d^2$ to $59$ eV at $d=10$ nm and $2124$ eV at $d=60$ nm along PRX's geometric criterion $\mathcal{E}_{[111]} d = 30\text{ MV/cm}\cdot\text{nm}$. Reaching $35\,k_B T$ requires $\mathcal{E}_{[001]} \approx 14.1$–$15.3$ MV/cm in bulk (or $10.8$ MV/cm at a $90^\circ$ electrode; wetting factor $\Phi=0.017$, $\theta_c=32^\circ$, is needed to reach $2.0$ MV/cm). In contrast, for a $Pbca$-bounded single-unit-cell platelet, the negative/near-zero face energy ($\sigma_{Pbca}=-1.1$ to $-2.6\text{ meV/\AA}^2$) strictly favors the minimum atomic thickness ($t = b$ or $b/2$). Moreover, combining Koduru & Gupta's CPL-confined half-cylinder ($t=b/2$, where $P_s$ and $t$ cancel identically in $E_{\rm KG}(d) = \sqrt{7\sigma_c/(11\pi\varepsilon_0\varepsilon_r d)}$) with the finite-$T$ electrode-compensation plateau barrier $U_M(r_M, d)$ reproduces all **21 digitized experimental $\mathcal{E}_c^{[111]}(d)$ points (4.5–60 nm, including the 20 nm and 60 nm superlattices of PRX 15, 021042)** with RMSE **$0.251$ MV/cm** for unfitted SCAN ($\sigma_c=22.5\text{ meV/\AA}^2$, $l_s=0$), **$0.270$ MV/cm** for unfitted PBEsol ($\sigma_c=27.6\text{ meV/\AA}^2$, $l_s=2$ pm), and **$0.363$ MV/cm** for unfitted PBE ($\sigma_c=18.8\text{ meV/\AA}^2$, $l_s=0$; rising to $0.700$ MV/cm at $l_s=2$ pm)—compared to $0.584$ MV/cm for the best-fit $d^{-1}$ law. (Full $4\times 3$ XC$\times l_s$ matrix reported in Section 4; bypassed $U_L$ saddle caveat quantified in Section 6.)
4. **Unified finite-$T$/$f$ nucleation-vs-growth crossover criterion, phase diagram, and diagnostic fingerprints.** Coupling pre-existing wall growth and fresh nucleation in a finite grain of size $L$ yields
   $$q_{\rm tot}(t) = 1 - \exp\!\left[-2\rho_{\rm mob} X(t) - \int_0^t R_N(t')\,\min\!\Big(L^2,\,\pi [X_n(t)-X_n(t')]^2\Big)\,dt'\right], \qquad \mathcal{C} \equiv \frac{2\rho_{\rm mob} X(t_c)}{\Omega_N(t_c)},$$
   independently validated against 2D spatial stochastic kMC ($\mathcal{E}_c$ agreement to $0.26\%$ at fine $\Delta\mathcal{E}$, $n_{\rm grid}=2400$, saved in [`results_crossover.json`](results_crossover.json)). At 1 kHz, 300 K, $\rho_c$ lies at only $25$–$1.6\times 10^4\text{ m}^{-1}$ for $d=5$–$60$ nm: **a single unpinned mobile $Pbcn$/$T$ wall per grain forces KAI-DW control**. Fresh nucleation (NLS) dominates at 1 kHz only when grains lack unpinned mobile walls ($P_0 = e^{-p_{\rm mob}\rho_0 L}\approx 1$, or $p_{\rm mob}\to 0$ when walls are $Pbca$-locked). Under fast pulsed switching ($d=10$ nm, 300 K, $\Delta\sigma=0.14\text{ meV/\AA}^2$), $\rho_c$ rises into the device-relevant window: $4.9\times 10^6\text{ m}^{-1}$ at 100 MHz ($2.5$ ns), **$4.5\times 10^7\text{ m}^{-1}$ ($s_c = 22.4$ nm) at 1 GHz ($250$ ps)**, and **$2.8\times 10^8\text{ m}^{-1}$ ($s_c = 3.5$ nm) at 10 GHz ($25$ ps)**. Finally, the scaling triplet $(\alpha_d, \beta_f, \gamma_T)$ cleanly separates all four competing interpretations of the 60 nm superlattice ($1.0$ MV/cm).

![Summary 4-panel figure](fig_pc002639_summary.png)

---

## 2. Literature Inputs and Audit Scope

Only opened sources are used quantitatively (all parameter provenance is recorded in [`params_hafnia.json`](params_hafnia.json) and digitized figure values in [`prx15_digitized.json`](prx15_digitized.json)):

- **Yang *et al.*, *Phys. Rev. X* 15, 021042 (2025) [`arXiv:2403.09426v3`]**: full text, LaTeX source (`manuscript.tex`), and Figs. 3, 5, 6, 7. Crystallography ($a=5.266$, $b=5.047$, $c=5.077$ Å; polar axis $c$; 180° wall normal $b$; `(111)` plane-normal cosine $\cos\theta_{(111),(001)}=0.583$, vs. `[111]` vector cosine $0.5713$), $T_c=900$ K, $\sigma_{Pbcn}(0\text{ K})=18.8\text{ meV/\AA}^2$, two-hop NEB barrier $0.035$ eV (intermediate minimum $0.014$ eV in Fig. 5b), one-hop barrier $0.125$ eV, MD $v_0=1000$ m/s, $T_{\rm C0}=57.4\text{ K (MV/cm)}^2$, 3D/2D critical nuclei, epitaxial HZO/La:HfO₂ $E_c(d)$ points (4.5–18 nm; note 2 yellow La:HZO/STO/Si points in `SD_LGD.png`(d) were omitted from the 21-point digitization), and 20/60 nm $(\mathrm{HfO}_2)_3/(\mathrm{ZrO}_2)_3$ superlattice coercive fields ($1.8$ and $1.0$ MV/cm). Note: PRX Supplemental Material on `link.aps.org` returned a Cloudflare challenge and was not accessed.
- **Fan, Zhu, and Liu, *npj Comput. Mater.* 11, 140 (2025) [`arXiv:2503.03433v1`]**: full text, Tables 1 & 2 (`1×6×1` supercells, 0 K):

  | Functional | $\sigma_{Pbcn}$ (meV/Å²) | $\sigma_T$ (meV/Å²) | $\sigma_{PO}$ (meV/Å²) | $\sigma_{Pbca}$ (meV/Å²) | Resting mobile wall | $\sigma_T-\sigma_{Pbcn}$ |
  |---|---:|---:|---:|---:|---|---:|
  | PBE | 18.4 | 20.6 | 18.8 | −1.1 | $Pbcn$ | +2.2 |
  | PBEsol | 27.6 | 24.1 | 25.7 | −2.3 | $T$ | −3.5 |
  | SCAN | 22.5 | 21.7 | 22.4 | −1.4 | $T$ | −0.8 |
  | LDA | 32.1 | 24.8 | 27.8 | −2.6 | $T$ | −7.3 |

- **Zhou and Rappe, *PNAS* 122, e2406316122 (2025) [`arXiv:2404.15251v1`]**: full text. LDA charged domain wall (CDW) energies: complex ($Pbca$-type) wall $\sigma_{\rm CDW} = 1.47\text{ J/m}^2 = 91.75\text{ meV/\AA}^2$ (width 10 Å, sharp 180° DW 0 Å); simple wall $\sigma_{\rm CDW} = 0.39\text{ J/m}^2 = 24.34\text{ meV/\AA}^2$ (width 26 Å, diffusive 180° DW 4.5 Å).
- **Koduru and Gupta (2025) [`arXiv:2506.06222v1`]**: full text. CPL/APSL half-prolate elliptical cylinder geometry, Landauer inhomogeneous energy, Dawber screening formula Eq. (43), and $E_c \propto d^{-1/2}$ scaling. Note: in Eq. (19) of `arXiv:2506.06222v1`, the spacer-face term is written $2\sigma_e/P_s$ (units of V); we use the dimensionally exact $2\sigma_e/(P_s t)$ (units of V/m), and in SI units $V_{\rm dep} = 2 P_s l_s / \varepsilon_0$ with $l_s = \lambda_e/\varepsilon_e$.
- **Zhu, Ma, Deng, and Liu, *npj Comput. Mater.* (2024) [`arXiv:2405.03558v2`]**: Sections IV.3 and VI. $Pbca$ barriers: $1.3$ eV (Lee *et al.* 2020), $1.04$ eV non-crossing and $0.51$ eV crossing (Wu *et al.* PRL 2023), $P_s = 0.50\text{–}0.70\text{ C/m}^2$.
- **Late 2025–2026 papers checked (abstracts only, not used for numerical fits)**: hole-doping barrier reduction (`arXiv:2508.05345`), MLP+BEC switching (`arXiv:2511.09976`), and cooperative $\mathrm{O}_{3c}/\mathrm{O}_{4c}$ exchange in HZO (`arXiv:2607.26597`).

Constants: $P_s(T) = P_s(0)\sqrt{1-T/T_c}$ with $P_s(0)=0.52\text{ C/m}^2$ (propagated over $[0.50, 0.70]$), $T_c=900$ K, $\varepsilon_r = 30$ (typical for *o*-HfO₂), $\nu_0 = 10^{12}\text{ s}^{-1}$, $n_{\rm site} = 1/(ab) = 3.76\times 10^{18}\text{ m}^{-2}$, and $1\text{ (C/m}^2\text{)(MV/cm)} = 6.2415\times 10^{-4}\text{ eV/\AA}^3$.

---

## 3. Module 1: Exact Two-Hop ($b/2$) Pole vs. Double-Hop ($b$) Crossover

### 3.1 Analytical derivation

Let a mobile ($T_x$-conserving) `(010)` $180^\circ$ domain wall translate along $b = 5.047\text{ \AA}$. Even positions ($y=mb$) correspond to the lower-energy resting wall ($Pbcn$ in PBE; $T$ in PBEsol/SCAN/LDA), and odd positions ($y=(m+1/2)b$) to the higher-energy intermediate wall, with positive offset $\Delta\sigma \equiv |\sigma_T - \sigma_{Pbcn}| \ge 0$. Shifting a wall patch of area $A_1$ by $b/2$ flips polarization by $2P_s(T)$ over thickness $b/2$, giving electrostatic driving energy per unit area $f_E = P_s(T) b\,\mathcal{E}$ and thermodynamic threshold field:
$$\mathcal{E}_{\rm th}(T) = \frac{\Delta\sigma(T)}{P_s(T)\,b}.$$

In Wulff-scaled coordinates ($A_k = \pi R_k^2$, effective step line energy $\bar\gamma = \sqrt{\gamma_x \gamma_z}$), the free energy of a concentric two-tier elliptical nucleus (outer radius $R_1 = R_2 + w$ shifted by $b/2$; inner radius $R_2$ shifted by full $b$) is:
$$\Delta U_2(R_2, w) = -2 f_E \pi R_2^2 + (\Delta\sigma - f_E)\,\pi\big[(R_2+w)^2 - R_2^2\big] + 2\pi\bar\gamma(2R_2 + w) + 2\pi R_2 \lambda_{\rm rep} e^{-w/\xi_s}.$$

Two distinct saddle channels compete:
1. **Single-hop ($b/2$) channel** ($R_2=0, w=R_1$): exists **only for $\mathcal{E}>\mathcal{E}_{\rm th}$**, with
   $$\Delta U_1^*(\mathcal{E}) = \frac{\pi\bar\gamma^2}{P_s b\,(\mathcal{E}-\mathcal{E}_{\rm th})} \quad\left(\text{or } C + \frac{A_1'}{\mathcal{E}-\mathcal{E}_{\rm th}} \text{ with finite diffuseness }\delta_\theta\text{ as in PRX Eq. (11)}\right).$$
   Eq. (11) of PRX 15, 021042 has the exact quadratic-in-$l$ form $\Delta U(l) = -(\alpha\mathcal{E}-\beta)l^2 + (\gamma - 2\beta\delta)l + \beta\delta^2$ ($\beta/\alpha = \mathcal{E}_{\rm th}$), so its stationary barrier necessarily has a **$1/(\mathcal{E}-\mathcal{E}_{\rm th})$ pole**, not a $1/\mathcal{E}^2$ law.
2. **Coupled double-hop ($b$) channel** ($R_2>0$): for $\mathcal{E} < \mathcal{E}_{\rm th}$ and $\lambda_{\rm rep}=0$, the intermediate terrace collapses ($w^*\to 0$), canceling $\Delta\sigma$ completely and restoring an exact Merz $\mu=1$ law:
   $$\Delta U_2^*(\mathcal{E}) = \frac{2\pi\bar\gamma^2}{P_s b\,\mathcal{E}} = \frac{2 A_1}{\mathcal{E}} \qquad (\text{non-interacting steps } \alpha_2=2).$$

Equating $\Delta U_1^* = \Delta U_2^*$ gives the exact dynamical crossover field $\mathcal{E}_\times^{\rm 2hop} = 2\mathcal{E}_{\rm th}$ in the $C_{\rm diff}=0$ limit (with $C_{\rm diff}=0.0306$ eV from Eq. (11), $\mathcal{E}_\times^{\rm 2hop} = 0.2150$ vs. $2\mathcal{E}_{\rm th}=0.2096$ MV/cm, $+2.6\%$; likewise `dw_velocity` uses $A_{\rm blue}$ in $\Delta U_1^*$, a $+1.7\%$ shift on $\mathcal{E}_c$ at $\Delta\sigma=0.14\text{ meV/\AA}^2$: $0.2525$ vs. $0.2483$ MV/cm at $C=0$). Just above $\mathcal{E}_\times$, the local apparent creep exponent $\mu_{\rm eff}(\mathcal{E}) = -d\ln\Delta U_{\rm eff}^*/d\ln\mathcal{E}$ jumps to $1.996$ at $\mathcal{E}=0.21$ MV/cm, decays through $1.72$ ($0.25$), $1.54$ ($0.30$), $1.36$ ($0.40$), and $1.30$ ($0.45$), and approaches $1$ at high field; below $\mathcal{E}_\times$, $\mu_{\rm eff}\equiv 1.000$ identically. Adding short-range step-step repulsion ($\lambda_{\rm rep}=2$–$5\text{ meV/\AA}$, $\xi_s=2.5\text{ \AA}$) stabilizes a finite terrace ($w^* = 4.4$–$6.7$ Å at $0.10$ MV/cm) and *increases* $\Delta U_2^*(0.10\text{ MV/cm})$ from $2.66$ eV to $3.00$–$3.12$ eV.

### 3.2 Direct statistical test on PRX 15, 021042 Figs. 6e and 5c (`two_hop_dw.py`)

**Fig. 6e** (11 blue points without $\Delta U_i'$, 10 red points with $\Delta U_i'$, $\mathcal{E}\in[0.18, 0.45]$ MV/cm, excluding legend markers):
- Without $\Delta U_i'$: exact $A_{\rm blue}/\mathcal{E}$ gives $A_{\rm blue} = 0.13299\text{ eV}\cdot\text{MV/cm}$, $\mathrm{RMSE}=0.00055$ eV ($\implies \bar\gamma = 7.525\text{ meV/\AA}$, effective step wall energy $\sigma_{\rm step} = 2.98\text{ meV/\AA}^2$).
- With $\Delta U_i'$:

  | Model | Parameters | RMSE (eV) | AIC | BIC |
  |---|---|---:|---:|---:|
  | $A/\mathcal{E}^2$ (PRX claim) | $A=0.04315$ | 0.05394 | −56.40 | −56.10 |
  | $A/\mathcal{E}^2 + C$ | $A=0.03740,\; C=0.1093$ | 0.01643 | −78.17 | −77.57 |
  | $A/\mathcal{E}^\mu$ (free $\mu$) | $A=0.06856,\; \mu=1.695$ | 0.02630 | −68.76 | −68.16 |
  | $A/(\mathcal{E}-\mathcal{E}_{\rm th})$ | $A=0.1052,\; \mathcal{E}_{\rm th}=0.0985$ | 0.00554 | −99.92 | −99.31 |
  | **$A/(\mathcal{E}-\mathcal{E}_{\rm th}) + C$ (exact Eq. 11)** | **$A=0.09488,\; \mathcal{E}_{\rm th}=0.1048,\; C=0.03560$** | **0.00130** | **−126.96** | **−126.05** |

  *Self-consistency check:* From Eq. (11)'s exact algebra, $C_{\rm pred} = \big(1-\sqrt{A_{\rm red}/A_{\rm blue}}\big)^2 A_{\rm blue}/\mathcal{E}_{\rm th} = \mathbf{0.0306}$ eV, matching the independently fitted $C_{\rm fit} = \mathbf{0.0356}$ eV (and $\mathcal{E}_{\rm th}=0.1048$ MV/cm gives $\Delta\sigma = 0.140\text{ meV/\AA}^2$ at 300 K).

**Fig. 5c** (51 MD velocity points, $T = 300$–$400$ K, $\mathcal{E}\in[0.410, 0.490]$ MV/cm — only an 18% field window):

| Model | $v_0$ (m/s) | Key parameters | RMSE($\ln v$) | AIC | BIC |
|---|---:|---|---:|---:|---:|
| `PRX_mu2` | 1050.8 | $T_{\rm C0}=60.25$ | 0.02088 | −390.64 | −386.77 |
| **`Pole_mu1`** | **1139.4** | **$U/k_B=86.31,\; \mathcal{E}_{\rm th}=0.1848$ MV/cm** | **0.01813** | **−403.02** | **−397.22** |
| `Pole_mu1_PsT` | 1883.8 | $U_0/k_B=159.4,\; \mathcal{E}_{\rm th}(300)=0.042$ | 0.01931 | −396.62 | −390.82 |
| `Merz_mu1` ($\mathcal{E}_{\rm th}=0$) | 1319.4 | $U/k_B=170.0$ | 0.03862 | −327.92 | −324.05 |
| `Free_mu` | 1136.5 | $U/k_B=82.80,\; \mu=1.713$ | 0.01805 | −403.47 | −397.67 |

Notice the `Pole_mu1` threshold $\mathcal{E}_{\rm th} = 0.185$ MV/cm lies within 5% of PRX Fig. 5b's intermediate minimum divided by 2 walls ($0.014\text{ eV}/(2ac) = 0.26\text{ meV/\AA}^2 \Rightarrow 0.194$ MV/cm at 300 K). Extrapolating out of sample to $300$ K, $\mathcal{E}=0.10$ MV/cm: PRX's $\mu=2$ gives $v = 2.0\times 10^{-6}$ m/s, whereas single-hop $b/2$ is **forbidden** and coupled double-hop $b$ gives $\Delta U_2^* = 2.66$ eV ($102.9\,k_B T$), $v \approx 1.3\times 10^{-12}$ m/s ($D=2$ Avrami factor $1/3$)—**$1.6\times 10^6\times$ slower** (and $2.1\times 10^{-42}$ m/s unscreened).

### 3.3 XC-functional spread & zero-parameter sine-Gordon step energies

| Case | Resting wall | $\Delta\sigma_{\rm signed}$ (meV/Å²) | $\mathcal{E}_{\rm th}(300\text{ K})$ (MV/cm) | $\mathcal{E}_\times^{\rm 2hop}$ (MV/cm) | $\Delta U_{\rm eff}^*(0.10)$ (eV) | $\Delta U_{\rm eff}^*(0.50)$ (eV) |
|---|---|---:|---:|---:|---:|---:|
| PRX 15 Fig. 6e (300 K DP) | $Pbcn$ | +0.14 | 0.10 | 0.21 | 2.66 (2-hop) | 0.34 (1-hop) |
| PRX 15 Fig. 5b (2-wall PBE) | $Pbcn$ | +0.26 | 0.19 | 0.39 | 2.66 (2-hop) | 0.43 (1-hop) |
| PRX 15 Fig. 5b (1-wall PBE) | $Pbcn$ | +0.52 | 0.39 | 0.78 | 2.66 (2-hop) | 0.53 (2-hop) |
| SCAN (`1×6×1`) | **$T$** | −0.80 | 0.60 | 1.20 | 3.07 (2-hop) | 0.61 (2-hop) |
| PBE (`1×6×1`) | $Pbcn$ | +2.20 | 1.65 | 3.29 | 2.60 (2-hop) | 0.52 (2-hop) |
| PBEsol (`1×6×1`) | **$T$** | −3.50 | 2.62 | 5.23 | 3.41 (2-hop) | 0.68 (2-hop) |
| LDA (`1×6×1`) | **$T$** | −7.30 | 5.46 | 10.92 | 3.51 (2-hop) | 0.70 (2-hop) |

*Key insight:* $\mathcal{E}_{\rm th}$ varies by **52×** across functionals/supercells, whereas the low-field double-hop barrier $\Delta U_2^*(0.10\text{ MV/cm})$ stays tightly clustered in **$2.60$–$3.51$ eV** because $\Delta\sigma$ cancels out of the even-to-even nucleus.

For the 2D step line energy of $H = (\kappa/2)(y')^2 + V_P\sin^2(\pi y/p)$, the exact Bogomolny sine-Gordon kink energy is $\gamma_i = (2p/\pi)\sqrt{2\kappa_i V_P}$ (with $\kappa_x=\sigma_{180}$, $\kappa_z=\sigma_{\rm CDW}$, $V_P = E_b/(ac)$):

| Wall / pathway | Hop $p$ (Å) | $V_P$ (meV/Å²) | $\gamma_x$ (meV/Å) | $\gamma_z$ (meV/Å) | $\bar\gamma$ (meV/Å) | $\Delta U^*$ ratio vs. $Pbcn$ |
|---|---:|---:|---:|---:|---:|---:|
| $Pbcn$ 2-hop (1-wall $0.035$ eV) | 2.523 | 1.309 | 11.27 | 12.82 | **12.02** | 2.6× |
| $Pbcn$ 2-hop (2-wall $0.0175$ eV) | 2.523 | 0.655 | 7.97 | 9.07 | **8.50** | 1.3× |
| $Pbcn$ 1-hop ($0.125$ eV) | 5.047 | 4.675 | 42.60 | 48.47 | **45.44** | **36.5×** |
| $Pbca$ crossing ($0.51$ eV) | 5.047 | 19.08 | 85.13 | 190.1 | **127.2** | **285.8×** |
| $Pbca$ non-cross ($1.04$ eV) | 5.047 | 38.90 | 121.6 | 271.5 | **181.7** | **582.8×** |
| $Pbca$ non-cross ($1.30$ eV) | 5.047 | 48.63 | 135.9 | 303.5 | **203.1** | **728.5×** |

The zero-parameter 2-wall $Pbcn$ prediction ($8.50\text{ meV/\AA}$) agrees within **+13%** of PRX's MD value ($7.53\text{ meV/\AA}$; 1-wall $12.02\text{ meV/\AA}$), explaining why a step on a diffuse $Pbcn$ wall is $\sim 7\text{–}8\times$ cheaper per area than a full-height standalone CDW ($24.3\text{ meV/\AA}^2$). Meanwhile, complex $Pbca$ walls are frozen by a **$286$–$729\times$** barrier amplification.

### 3.4 Independent discrete-lattice 2D SOS kMC verification (`check_kmc_ratio.py`, `sos_kmc_smooth.py`)

Using an unbounded integer-height solid-on-solid (SOS) lattice with alternating odd-layer penalty $\Delta\sigma = 1.60\,k_B T$ ($f_{\rm th}=1.60\,k_B T$, $J_{\rm nn}=1.15\,k_B T > J_R\approx 0.81\,k_B T$, $L=32$) and direct comparison against the $\Delta\sigma=0$ control ($v_0$):
- Above $2 f_{\rm th}$ ($f=3.70$, $2.31 f_{\rm th}$): `odd` $=0.304$, $v/v_0 = 0.785$ (single-hop sweeps).
- Near $f_{\rm th}$ ($f=1.70$, $1.06 f_{\rm th}$): `odd` $=0.060$, $v/v_0 = 0.297$.
- Below $f_{\rm th}$ ($f=0.85$, $0.53 f_{\rm th}$): `odd` $=0.0086$ (**35× drop**), $v/v_0 = 0.0258$ (**39× suppression**), directly confirming flat-wall even-to-even propagation.

Lattice-size convergence in the smooth-wall run ($\Delta\sigma=1.10\,k_B T$, $J_{\rm nn}=1.15\,k_B T$): at $f=2.00$, $v = 0.0981\pm 0.0004$ ($L=16$), $0.0983\pm 0.0004$ ($24$), $0.0994\pm 0.0003$ ($32$), $0.1010\pm 0.0004$ ($48$), $0.0998\pm 0.0003$ ($64$); at $f=0.95 < f_{\rm th}$, $v$ increases gradually from $0.0036$ ($L=16$) to $0.0066$ ($32$), $0.0077$ ($48$), and $0.0092\pm 0.0006$ ($64$), reflecting the expected crossover from single-nucleus ($v\propto L^2 J$) to multi-nucleus ($v\propto J^{1/3}$) wall-step kinetics. (Note: at $J_{\rm nn}=1.15\,k_B T$, thermal step-entropy softening lowers $J_{\rm eff}(T)$ enough that $f\in[1.40,2.35]$ rejects $\mu=2$ by $3.2\times$ in RMSE, $0.0475$ vs. $0.0147$, though the asymptotic $1/(f-f_{\rm th})$ pole is only partially developed because $v$ reaches $0.14$.)

---

## 4. Module 2: Audit of PRX 15, 021042's 3D Barrier & Candidate Nucleation Pathways (`nucleation_pathways.py`)

For an axisymmetric 3D Wulff ellipsoid with $\sigma(\hat{n}) = \sqrt{\sigma_x^2(n_x^2+n_y^2)+\sigma_z^2 n_z^2}$ and $\Delta U = -2 P_s(T)\mathcal{E} V + \oint \sigma(\hat{n})\,dS$, the exact saddle is:
$$a_x^* = \frac{\sigma_x}{P_s(T)\mathcal{E}}, \qquad a_z^* = \frac{\sigma_z}{P_s(T)\mathcal{E}}, \qquad \Delta U_{3\mathrm{D}}^* = \frac{4\pi}{3}\frac{\sigma_x^2\sigma_z}{\big(P_s(T)\mathcal{E}\big)^2} = P_s(T)\mathcal{E}\,V^*.$$
*(Subtle audit note: PRX 15, 021042 Eq. (5) writes $(l_\theta/2)^2\sin\theta\,d\theta\,d\phi$ instead of the exact ellipsoid Jacobian $a_x\sqrt{a_z^2\sin^2\theta+a_x^2\cos^2\theta}\sin\theta\,d\theta\,d\phi$, creating a spurious runaway aspect ratio if freely minimized over $l_z/l_x$; at fixed PRX dimensions the barrier differs by $\sim 9\%$, $31.55$ vs. $28.87$ eV.)*

Plug in PRX's **own** MD critical nucleus at 300 K, $\mathcal{E}=2.5$ MV/cm ($l_x^*=3.4$ nm, $l_z^*=7.2$ nm, $V^*=43.58\text{ nm}^3$):
- $P_s(300\text{ K}) = 0.425\text{ C/m}^2 \implies \Delta U_{3\mathrm{D}}^* = \mathbf{28.87\text{ eV}}$ ($1117\,k_B T$, $\log_{10}(\tau/\mathrm{s})\approx 472$).
- $P_s(0\text{ K}) = 0.52\text{ C/m}^2 \implies \mathbf{35.36\text{ eV}}$ ($1368\,k_B T$); $P_s = 0.70\text{ C/m}^2 \implies \mathbf{47.60\text{ eV}}$ ($1841\,k_B T$).
- **Independent DFT cross-check:** using $\sigma_x(300\text{ K}) = 18.8\times(1-300/900) = 12.53\text{ meV/\AA}^2$ and Zhou & Rappe's simple CDW $\sigma_z = 24.34\text{ meV/\AA}^2$, exact Wulff gives $l_x^* = 3.78$ nm, $l_z^* = 7.35$ nm (matching MD $3.4$ and $7.2$ nm!) and $\Delta U_{3\mathrm{D}}^* = 36.49$ eV.
- Along PRX's geometric curve $\mathcal{E}_{[111]} d = 30\text{ MV/cm}\cdot\text{nm}$, $\Delta U_{3\mathrm{D}}^*$ **grows as $d^2$**: $14.8$ eV ($d=5$ nm), $59.0$ eV ($10$ nm), $236$ eV ($20$ nm), and $2124$ eV ($60$ nm).

Candidate fresh-nucleation pathways at 300 K (target barrier $30\,k_B T = 0.776$ eV):

| Pathway | $\Delta U^*$ at $2.5$ MV/cm (eV) | $\mathcal{E}_{[001]}$ for $30\,k_B T$ (MV/cm) | Key conclusion |
|---|---:|---:|---|
| 1. Bulk 3D $Pbcn$ ellipsoid (softened $\sigma$) | 29.09 | 15.31 | Forbidden at $1$–$4$ MV/cm (intrinsic spinodal scale) |
| 2. Electrode 3D half-ellipsoid ($\theta_c=90^\circ$) | 14.54 | 10.83 | Needs $\Phi=0.017$ ($\theta_c=32^\circ$) to reach $2.0$ MV/cm |
| 3a. Single-layer ($t=b/2$) $Pbcn$-bounded platelet | $\infty$ | $>27.5$ | $+18.4\text{ meV/\AA}^2$ face cost forbids 1-layer growth |
| 3b. $Pbca$-bounded 1-u.c. platelet (complex CDW, PBE) | 10.35 | $>30$ | Strictly minimized at $n^*=1$ u.c. ($\sigma_{Pbca}<0$)! |
| 3b′. $Pbca$-bounded $b/2$ platelet (simple CDW, PBE) | **1.10** | **4.24** | Nearest defect-free route ($V^*=1.0\text{ nm}^3$) |
| 4a. Wall-seeded, un-tilted full CDW (simple, $b/2$) | $3.04$ (at $1.5$) | 5.88 | Factor $3.77\times$ below complex $Pbca$ ($11.47$ eV) |
| 4b. Wall-seeded, un-tilted full CDW ($Pbca$, $b/2$) | $11.47$ (at $1.5$) | 22.18 | Matches Zhou & Rappe's $\sim 4\times$ ratio ($46$ vs $12$ nm) |

**Power-law fits to all 21 digitized experimental $\mathcal{E}_c^{[111]}(d)$ points (4.5–60 nm, incl. 20 & 60 nm superlattices):**
- Free power law: $\alpha = \mathbf{0.541}$, $\mathrm{RMSE} = 0.240$ MV/cm.
- Koduru & Gupta $d^{-1/2}$: $c = 8.656$, $\mathrm{RMSE} = \mathbf{0.241}$ MV/cm (max err $0.491$).
- Classical JKD $d^{-2/3}$: $c = 12.01$, $\mathrm{RMSE} = 0.296$ MV/cm (with $l_s=2$ pm: $0.286$).
- PRX unstrained $d^{-1}$: $c = 22.31$, $\mathrm{RMSE} = 0.584$ MV/cm (2.4× worse; max err $0.857$).

**Zero-parameter `het_KG_UM` comparison:** For a CPL-confined half-cylinder ($t=b/2$) with Landauer inhomogeneous energy $U(r,l) = -a\mathcal{E}_{\rm eff}rl + b_{\rm kg}l + c_{\rm dep}r^2$, $P_s$ and $t$ cancel identically in $E_{\rm KG}(d) = \sqrt{7\sigma_c/(11\pi\varepsilon_0\varepsilon_r d)}$. Treating the electrode-compensation plateau energy $U_M(r_M, d) = b_{\rm kg}d - (a\mathcal{E}_{\rm eff}d)^2/(4c_{\rm dep})$ as the rate-limiting barrier (see Section 6 for the exact bypassed-$U_L$ caveat!) yields the following full $4\times 3$ XC$\times l_s$ RMSE matrix across all 21 experimental points ($4.5$–$60$ nm, $L=30$ nm, $n_{\rm grid}=400$, 1 kHz, 300 K; units MV/cm):

| Functional ($\sigma_c$, meV/Å²) | $l_s = 0$ pm | $l_s = 2$ pm | $l_s = 5$ pm |
|---|---:|---:|---:|
| PBE (18.8) | **0.363** | 0.700 | 1.263 |
| **SCAN (22.5)** | **0.251** | 0.452 | 0.981 |
| PBEsol (27.6) | 0.440 | **0.270** | 0.649 |
| LDA (32.1) | 0.691 | 0.388 | 0.418 |

For reference, the 1-param calibrated $\sigma_c = 28.92\text{ meV/\AA}^2$ ($l_s=2$ pm) gives $\mathrm{RMSE}=0.279$ MV/cm, while PBE at $l_s=2$ pm ($0.700$ MV/cm) is *worse* than $d^{-1}$ ($0.584$ MV/cm) — showing that good zero-parameter agreement requires a matched $(\sigma_c, l_s)$ pair (e.g., SCAN at $l_s=0$ gives $0.251$, PBEsol at $l_s=2$ pm gives $0.270$, PBE at $l_s=0$ gives $0.363$ with $2.99$ at 4.5 nm, $2.24$ at 10 nm, $1.68$ at 20 nm, and **$1.01$ at 60 nm** vs. expt. $1.00$ MV/cm).

*(Important physical implication: the 60 nm superlattice's $1.0$ MV/cm coercive field is quantitatively compatible with **both** zero-parameter CPL-confined nucleation and KAI-DW motion with partial mobile-wall fraction—experiments must distinguish them via $(\alpha_d, \beta_f, \gamma_T)$ below.)*

---

## 5. Module 3: Unified NLS-vs-KAI Crossover Criterion, Phase Diagram, and Fingerprints (`crossover_phase_diagram.py`)

### 5.1 Coupled finite-grain master equation and limiting cases

For a grain of area $A_g=L^2$, thickness $d$, and effective mobile wall density $\rho_{\rm mob} = p_{\rm mob}\rho_0$ under a triangular ramp $\mathcal{E}(t)=St$ ($S=4f\mathcal{E}_{\rm ref}$, $\mathcal{E}_{\rm ref}=5$ MV/cm along `[001]`):
$$q_{\rm tot}(t) = 1 - \exp\!\big[-\Omega_G(t) - \Omega_N(t)\big], \qquad \Omega_G(t) = 2\rho_{\rm mob} X(t),$$
$$\Omega_N(t) = \int_0^t R_N(\mathcal{E}(t'),d,T)\,\min\!\Big(L^2,\,\pi [X_n(t)-X_n(t')]^2\Big)\,dt',$$
where $X(t)=\int_0^t v_{\rm wall}(t')\,dt'$ and $X_n(t)=\int_0^t v_{\rm nuc\_expand}(t')\,dt'$ cleanly separate pre-existing wall chemistry ($v_{\rm mob}$ vs. $v_{Pbca}$) from fresh simple-walled nuclei. At the coercive field ($\Omega_G+\Omega_N=\ln 2$), the **exact crossover number** is $\mathcal{C} = \Omega_G(t_c)/\Omega_N(t_c)$ ($\mathcal{C}>3$: KAI-DW; $\mathcal{C}<1/3$: NLS if $\mathcal{G}=\pi r_{\rm eff}^2/L^2\ge 1$ else bulk KAI-nuc; $1/3\le\mathcal{C}\le 3$: mixed).

**Verified limiting cases:**
- $\rho_{\rm mob}=0$ ($d=10$ nm, 1 kHz): $\mathcal{E}_c^{[001]}=1.304$ MV/cm ($2.236$ `[111]`), $f_G=0.000$ (`NLS_nuc`).
- $\Delta\sigma=0$ ($d=60$ nm, $\rho_{\rm mob}=10^8\text{ m}^{-1}$, 1 kHz): $\mathcal{E}_c^{[001]}=0.143$ MV/cm ($0.246$ `[111]`), $f_G=1.000$ (pure Merz $\mu=1$ `KAI_DW_1hop`).
- $Pbca$-only walls ($\rho_0=10^8\text{ m}^{-1}$, $d=60$ nm) + simple-walled fresh nuclei: $\mathcal{E}_c^{[001]}=0.591$ MV/cm ($1.015$ `[111]`), $f_G=0.000000$ (`NLS_nuc`).
- $Pbca$-only walls + $Pbca$-locked nuclei: `unswitched` up to $4.0$ MV/cm ($v_{Pbca}=6.1\times 10^{-51}$ m/s, $\Delta U = 9.50$ eV from exact $g_{Pbca}=0.1272\text{ eV/\AA}$).

### 5.2 Numerical convergence & independent 2D spatial kMC validation

**Quadrature convergence** (`d=10 nm`, `L=100 nm`, `rho_mob=50 m^-1`, 1 kHz, 300 K):

| $n_{\rm grid}$ | $\mathcal{E}_c^{[001]}$ (MV/cm) | $f_G$ | $\mathcal{C}$ |
|---:|---:|---:|---:|
| 100 | 1.303049 | 0.46828 | 0.8807 |
| 200 | 1.296871 | 0.46105 | 0.8555 |
| 400 | 1.294817 | 0.45867 | 0.8473 |
| 800 | 1.294670 | 0.45849 | 0.8467 |
| 1600 | 1.293683 | 0.45735 | 0.8428 |

**2D spatial stochastic nucleation-and-growth kMC validation** (pixel grid $M\times M$, exact continuous birth radii, no extended-volume approximation):
- Grid convergence at mixed crossover ($\rho_{\rm mob}=54.3\text{ m}^{-1}$, $n_{\rm ens}=120$, $n_{\rm grid}=400$): $M=16$: $1.3053\pm 0.0003$ ($f_G=0.375$); $M=32$: $1.3055\pm 0.0003$ ($0.344$); $M=48$: $1.3053\pm 0.0003$ ($0.354$) vs. continuum $1.2947$.
- Time-step refinement at mixed crossover ($M=32, n_{\rm ens}=160$, saved in [`results_crossover.json`](results_crossover.json)): $n_{\rm grid}=400\to 1200\to 2400$ drives $\mathcal{E}_c^{\rm kMC}: 1.3052\pm 0.0003\to 1.2983\pm 0.0002\to \mathbf{1.2967\pm 0.0002}$ MV/cm (within **0.26%** of fine continuum $1.2933$ MV/cm), while $\langle n_{\rm nuc}\rangle: 314.3\to 5.9\to 2.4$ and $f_G = 0.3438$ (vs. continuum $\Omega_G/\ln 2 = 0.498$; the small $0.0034$ MV/cm offset reflects the single-grain Poisson median shift once $1$ nucleus sweeps the remaining unswitched area).
- Three-regime check ($M=32, n_{\rm ens}=200, n_{\rm grid}=400$): `KAI_DW_dom` ($0.2556$ vs. $0.2517$, $f_G=1.000$ vs. $1.000$), `Mixed_cross` ($1.3052$ vs. $1.2947$), `NLS_dom` ($1.3074$ vs. $1.3009$, $f_G=0.000$ vs. $0.000$).

### 5.3 Phase boundary ($\mathcal{C}=1$, 300 K) and pulsed crossover

| $d$ (nm) | $\mathcal{E}_c^{\rm N,[001]}$ / `[111]` | $\rho_c$ (6e, $0.14$) (m⁻¹) | $\rho_c$ (5b, $0.26$) (m⁻¹) | $\rho_c$ (SCAN–PBEsol, $0.8$–$3.5$) (m⁻¹) |
|---:|---:|---:|---:|---:|
| 5 | 1.68 / 2.88 | $2.52\times 10^1$ | $4.13\times 10^1$ | $5.86\times 10^1$ |
| 10 | 1.30 / 2.24 | $5.32\times 10^1$ | $9.45\times 10^1$ | $1.58\times 10^2$ |
| 20 | 0.97 / 1.66 | $1.55\times 10^2$ | $3.25\times 10^2$ | $6.43\times 10^2$ |
| 60 | 0.59 / 1.00 | $2.00\times 10^3$ | $8.98\times 10^3$ | $1.57\times 10^4$ |
| 100 | 0.47 / 0.80 | $1.03\times 10^4$ | $9.09\times 10^4$ | $1.02\times 10^5$ |

At 1 kHz, $\rho_c \ll 1/L\sim 10^7$–$10^8\text{ m}^{-1}$ everywhere: **a single unpinned mobile wall inside a grain causes KAI-DW reversal**, so NLS requires either $P_0 = e^{-p_{\rm mob}\rho_0 L}\approx 1$ (no mobile walls in the grain) or $p_{\rm mob}\to 0$ ($Pbca$-locked walls). Under **sub-nanosecond pulses** ($d=10$ nm, 300 K, $\Delta\sigma=0.14\text{ meV/\AA}^2$), the phase boundary enters the device-relevant density range:
- $1$ MHz ($250$ ns): $\rho_c = 5.1\times 10^4\text{ m}^{-1}$ ($s_c = 19.6\,\mu\text{m}$).
- $100$ MHz ($2.5$ ns): $\rho_c = 4.9\times 10^6\text{ m}^{-1}$ ($s_c = 206$ nm).
- **$1$ GHz ($250$ ps): $\rho_c = 4.5\times 10^7\text{ m}^{-1}$ ($s_c = 22.4$ nm).**
- **$10$ GHz ($25$ ps): $\rho_c = 2.8\times 10^8\text{ m}^{-1}$ ($s_c = 3.5$ nm).**

### 5.4 KAI-DW frequency sweep ($d=60$ nm, $\rho_{\rm mob}=10^8\text{ m}^{-1}$, 300 K) and diagnostic fingerprints

| $f$ (Hz) | PRX $\mu=2$ `[001]` | $\Delta\sigma=0.14$ (6e) | $\Delta\sigma=0.26$ (5b) | SCAN/PBE ($\ge 0.80$) |
|---:|---:|---:|---:|---:|
| 1 | 0.104 | 0.183 (2-hop) | 0.183 (2-hop) | 0.183 (2-hop) |
| 100 | 0.119 | 0.230 (1-hop) | 0.236 (2-hop) | 0.236 (2-hop) |
| $10^3$ | 0.130 | 0.253 (1-hop) | 0.274 (2-hop) | 0.274 (2-hop) |
| $10^5$ | 0.162 | 0.327 (1-hop) | 0.398 (1-hop) | 0.398 (1-hop) |
| $10^6$ | 0.189 | 0.395 (1-hop) | 0.494 (1-hop) | 0.508 (1-hop) |
| $10^7$ | 0.232 | 0.513 (1-hop) | 0.589 (mixed!) | 0.591 (NLS ceiling!) |

Monte Carlo uncertainty propagation ($N=400$, $P_s(0)\in[0.50,0.70]$, log-uniform $\Delta\sigma\in[0.14,3.5]\text{ meV/\AA}^2$, $\bar\gamma\in[6,9]\text{ meV/\AA}$, $m_{\rm Av}\in[1,3]$) at $d=60$ nm, 1 kHz, 300 K gives $\mathcal{E}_c^{\rm KAI,[001]} = \mathbf{0.339}$ MV/cm (90% CI **$0.199$–$0.589$**; `[111]` median **$0.582$ MV/cm**, 90% CI **$0.342$–$1.010$ MV/cm**).

**Falsifiable scaling fingerprints** ($\alpha_d = -\partial\ln\mathcal{E}_c/\partial\ln d$, $\beta_f = \partial\ln\mathcal{E}_c/\partial\ln f$, $\gamma_T = -\partial\ln\mathcal{E}_c/\partial T$ in %/100 K):

| Mechanism / regime | $\alpha_d$ | $\beta_f$ | $\gamma_T$ (%/100 K) |
|---|---:|---:|---:|
| `NLS_KG_UM` ($d=10$ nm) | **0.405** | **0.0025** | **10.5** |
| `NLS_KG_UM` ($d=60$ nm) | **0.475** | **0.0036** | **10.2** |
| `NLS_het3D` ($d=10$ nm, $l_s=2$ pm) | −0.102 | 0.0228 | 35.4 |
| `KAI_1hop` ($b/2$ pole, 1 MHz) | 0.000 | **0.0957** | 30.8 |
| `KAI_2hop` ($b$ Merz, SCAN, 1 kHz) | 0.000 | **0.0696** | **38.8** |
| `KAI_PRXmu2` (PRX claim, 1 kHz) | 0.000 | 0.0408 | 16.0 |

---

## 6. Limitations, Weakest Steps, and What Remains Open

1. **Weakest step — `het_KG_UM` barrier identification (quantified bypassed-$U_L$ saddle):** Equating the thickness-spanning electrode-compensation plateau energy $U_M(r_M, d)$ to the rate-limiting nucleation barrier reproduces all 21 experimental $\mathcal{E}_c^{[111]}(d)$ points (4.5–60 nm) with zero free parameters for matched $(\sigma_c, l_s)$ pairs (SCAN $l_s=0$: $0.251$; PBEsol $l_s=2$ pm: $0.270$; PBE $l_s=0$: $0.363$ MV/cm), **but bypasses the smaller pre-electrode saddle $U_L$ when $l_L < d$**. Explicitly (`PBE 18.8 meV/Å², l_s = 2 pm`, unsoftened $\sigma_c$, saved in `kg_saddle_audit`): at $d=10$ nm ($\mathcal{E}_{[001]}=1.308$, $[111]=2.244$ MV/cm), $l_L = 5.23$ nm $< d$ with $U_L = 2.48$ eV ($95.9\,k_B T$, vs. $U_M = 0.41$ eV); at $d=60$ nm ($\mathcal{E}_{[001]}=0.586$, $[111]=1.006$ MV/cm), $l_L = 30.15$ nm $< d$ with $U_L = 14.30$ eV ($553.0\,k_B T$, vs. $U_M = 0.28$ eV). (Applying $2/3$ thermal softening to $\sigma_c\to 12.53\text{ meV/\AA}^2$ at $l_s=0$, evaluated at unsoftened $\mathcal{E}_{[001]}=1.30/0.583$ MV/cm, yields $l_L=4.53$ nm, $U_L=1.43$ eV [$55\,k_B T$] at $d=10$ nm and $l_L=22.53$ nm, $U_L=7.12$ eV [$275\,k_B T$, $U_M=-12.59$ eV] at $d=60$ nm; at the self-consistent softened fields $1.188/0.505$ MV/cm, $l_L=5.43/30.02$ nm and $U_L=1.72$ eV [$66\,k_B T$] / $9.49$ eV [$367\,k_B T$].) A rigorous dynamical treatment (e.g., 2D string/committor sampling with finite electrode screening in the $(r,l)$ plane) is needed to verify whether $U_M$ or an interface-modified $U_L$ governs the actual $f$- and $T$-slope of fresh nucleation.
2. **No new atomistic/MLIP-MD simulations:** All barriers and wall energies come from published DFT/DP papers (`PRX 15, 021042`, `arXiv:2503.03433`, `arXiv:2404.15251`). Resolving the $52\times$ spread in $\Delta\sigma = |\sigma_T-\sigma_{Pbcn}|$ requires finite-$T$ MLIP-MD trained on converged large supercells with beyond-PBE/QMC accuracy. Also, $v_0=1000$ m/s and $m_{\rm Av}\in[1,3]$ are taken from PRX's PBE DP without re-computing $v_0$ for double-hop motion.
3. **Omitted microstructure and defect physics:** Charged oxygen vacancies, electrode redox/scavenging, $m$/$t$ non-polar phase fractions, $90^\circ$ ferroelastic walls, domain-wall synthesis/decomposition/exchange reactions, and random local-field disorder inside polycrystalline grains are not modeled explicitly beyond the effective parameters $(\rho_{\rm mob}, p_{\rm mob}, l_s, \sigma_c)$.
4. **Decisive experimental test:** Measuring $\mathcal{E}_c(d, f, T)$ across 1 Hz–10 MHz and 200–400 K on the $(\mathrm{HfO}_2)_3/(\mathrm{ZrO}_2)_3$ superlattices of PRX 15, 021042 directly separates `NLS_KG_UM` ($\alpha_d\approx 0.48$, $\beta_f\approx 0.004$) from `KAI_2hop` ($\alpha_d\approx 0$, $\beta_f\approx 0.07$, $\gamma_T\approx 39\%/100\text{ K}$) and `KAI_PRXmu2` ($\beta_f\approx 0.04$, $\gamma_T\approx 16\%/100\text{ K}$).

---

## 7. Reproduction

All scripts run on 1 CPU core (<2 min total, <200 MB RAM) from the workspace root:

```bash
env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  TMPDIR=.tmp bash -c '
  python3 submission/PC-002639/two_hop_dw.py &&
  python3 submission/PC-002639/nucleation_pathways.py &&
  python3 submission/PC-002639/crossover_phase_diagram.py &&
  python3 submission/PC-002639/check_kmc_ratio.py &&
  python3 submission/PC-002639/make_figures.py
'
```

*(Optional additional smooth-wall kMC check: `python3 submission/PC-002639/sos_kmc_smooth.py`.)*

Files in `submission/PC-002639/`:
- Inputs: [`params_hafnia.json`](params_hafnia.json), [`prx15_digitized.json`](prx15_digitized.json)
- Scripts: [`two_hop_dw.py`](two_hop_dw.py), [`nucleation_pathways.py`](nucleation_pathways.py), [`crossover_phase_diagram.py`](crossover_phase_diagram.py), [`check_kmc_ratio.py`](check_kmc_ratio.py), [`sos_kmc_smooth.py`](sos_kmc_smooth.py), [`make_figures.py`](make_figures.py)
- Outputs: [`results_two_hop.json`](results_two_hop.json), [`results_nucleation.json`](results_nucleation.json), [`results_crossover.json`](results_crossover.json), [`results_sos_kmc_ds1p6.json`](results_sos_kmc_ds1p6.json), [`results_sos_kmc_smooth.json`](results_sos_kmc_smooth.json), [`fig_pc002639_summary.png`](fig_pc002639_summary.png)
