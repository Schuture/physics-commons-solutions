# Extra First-Wall Heating by 3.52 MeV Fusion Alpha Particles during Parameterized ITER Q = 10 Thermal-Quench Disruptions (PC-011271)

## 1. Executive Summary & Scope

We construct a self-consistent, lower-single-null Grad–Shafranov equilibrium for the ITER $Q=10$ Scenario #2 D–T plasma ($R_{\rm geo} = 6.203\text{ m}$, $a_{\rm geo} = 2.023\text{ m}$, $B_0 = 5.26\text{ T}$, $I_p = 14.91\text{--}15.00\text{ MA}$, $\kappa = 1.686$, $\delta_u = 0.332$, $\delta_l = 0.362$, $q_0 = 1.030$, $q_{95} = 3.056$, $V = 884.6\text{ m}^3$, $W_{\rm th} = 351.5\text{ MJ}$, $P_\alpha = 102.0\text{ MW}$, standing slowing-down alpha inventory $W_\alpha = 30.88\text{ MJ} = 8.78\%\,W_{\rm th}$) surrounded by a realistic ITER-like first-wall and divertor polygon ($A_{\rm FW} = 676.3\text{ m}^2$, $A_{\rm div} = 135.5\text{ m}^2$, $A_{\rm tot} = 811.8\text{ m}^2$). Using three pushers in one C++17/OpenMP code ([alpha_tq.cpp](file://alpha_tq.cpp)) — **Guiding-Center RK4** (GC), **Relativistic Full-Orbit Boris** ($\Delta t = 1\text{ ns}$), and **Zero-Orbit-Width field-line streaming** (ZOW) — we trace isotropic slowing-down fusion alphas through strictly divergence-free ($\nabla\cdot\mathbf{B}=0$), time-evolving 3D synthetic stochastic thermal-quench (TQ) magnetic fields with Faraday 3D inductive $\mathbf{E}_{\rm 3D}$, optional axisymmetric TQ/CQ inductive $E_{\varphi,0}$, and exact Chandrasekhar/Stix time-dependent electron+ion drag and pitch-angle deflection through the collapsing $T_e(r,t)$ and mitigated $n_e(t)$.

**Scope boundary (no overclaim):** No public 3D nonlinear MHD (JOREK/NIMROD/M3D-C1) ITER disruption field snapshot was available. All results are strictly scoped to the **parameterized divergence-free synthetic TQ field families** specified in §3 (broadband $n=1\text{--}5$ global stochasticity, core-only Izzo-2011-like stochasticity, partial edge barrier at $\rho>0.85$, dominant low-$n$ helical + stochastic sea, and pure $n=1$ coherent islands) at smooth axisymmetric wall geometry, excluding self-consistent alpha-driven Alfvén eigenmodes (covered by Lier et al. 2023), 3D blanket-module castellation/tile shadowing, and bound-electron stopping in partially ionized impurities. We recommend verdict **`partial`**.

### Headline Quantitative Findings ($W_\alpha = 30.88\text{ MJ}$, $t_{\rm TQ} = 1.5\text{ ms}$, $t_{\rm end} = 6.0\text{ ms}$, $T_f = 10\text{ eV}$, $n_{e,\rm post} = 10^{20}\text{ m}^{-3}$)

1. **Sharp topology & amplitude threshold:**
   - **Axisymmetric ($\delta B_r/B_0 = 0$) and weak global ($\le 10^{-3}$):** $f_{E,\rm loss} = 0.00\%$ ($N = 10{,}000$ GC, $N = 400$ full-orbit Boris) due to the core-peaked ITER Scenario #2 alpha birth profile and $\sim 12\text{--}14\text{ cm}$ outer blanket gap ($\approx 2.7\,\rho_\alpha$), in stark contrast to TFTR ($I_p \sim 2\text{ MA}$, $3.25\%$ quiescent first-orbit loss).
   - **Core-only stochasticity (Izzo 2011-like, $\delta B_r/B_0 \to 10^{-6}$ for $\rho > 0.8$):** $f_{E,\rm loss} = 0.00\%$ even at **2%** core perturbation. Intact outer flux surfaces completely shield the wall while outward redistribution *increases* collisional slowing-down from $46.7\%$ to $53.7\%$.
   - **Partial outer barrier ($\rho > 0.85$ attenuated $\times 0.15$, converged $\Delta t = 50\text{ ns}$):** suppresses wall loss by **51×** at $\delta B_r/B_0 = 10^{-2}$ ($0.52\%$, $0.16\text{ MJ}$, $99\%$ to divertor) and **2.9×** at $2\times 10^{-2}$ ($19.22\%$, $6.06\text{ MJ}$).
   - **Global broadband stochasticity ($n=1\text{--}5$, 24 modes):** rises sharply above Chirikov overlap ($\delta B_r/B_0 \approx 3\times 10^{-3}$):
     - $3\times 10^{-3}$: $0.71\pm 0.16\%$ ($0.22\text{ MJ}$), peak power $0.71\text{ GW}$ at $1.17\text{ ms}$,
     - $6\times 10^{-3}$: $6.32\pm 0.44\%$ ($1.99\text{ MJ}$), peak power $2.88\text{ GW}$ at $0.51\text{ ms}$,
     - **$10^{-2}$ (headline):** **$26.73\pm 0.22\%$** ($8.26\text{ MJ}$ at converged $N=48{,}000$, seed 42; consistent with original $N=4000$: $26.44\pm 0.74\%$, $N=8000$: $26.38\pm 0.53\%$; **converged 5-seed MHD phase ensemble ($N=6{,}000\text{--}48{,}000$): $30.39\pm 4.56\%$**, $9.40\pm 1.41\text{ MJ}$, range $24.4\text{--}35.0\%$), peak power **$7.79\text{ GW}$ at $0.57\text{ ms}$** ($\sim 3.3\%$ of mean bulk TQ power $351.5/1.5 = 234\text{ GW}$),
     - $1.5\times 10^{-2}$: $46.50\pm 1.08\%$ ($14.70\text{ MJ}$), peak power $19.9\text{ GW}$ at $0.39\text{ ms}$,
     - $2\times 10^{-2}$: **$54.86\pm 0.58\%$** ($16.98\text{ MJ}$ at $N=8000$; $55.24\pm 0.96\%$ at $N=3000$), peak power $39.3\text{ GW}$ at $0.27\text{ ms}$ ($\sim 16.8\%$ of mean bulk TQ power).
   - **Pure coherent $n=1$ islands ($1/1,2/1,3/1$):** only $0.88\%$ ($0.28\text{ MJ}$) at $10^{-2}$ (**30× lower** than broadband) and $31.2\%$ ($9.84\text{ MJ}$) at $2\times 10^{-2}$.
   - **Low-$n$ helical + secondary sea ($1/1,2/1,3/2$ dominant):** $20.63\pm 0.75\%$ ($6.49\text{ MJ}$, 5-seed ensemble $21.9\pm 3.3\%$) at $10^{-2}$, $52.00\%$ ($16.45\text{ MJ}$) at $2\times 10^{-2}$.

2. **Time scale relative to TQ/CQ & impact energy:** In global $\delta B_r/B_0 = 10^{-2}$ ($t_{\rm TQ}=1.5\text{ ms}$, $N=48{,}000$), **79.5%** of lost alpha energy arrives *before* $t_{\rm TQ}$ (energy-weighted quantiles $t_{10}=0.332\text{ ms}$, $t_{50}=0.913\text{ ms}$, $t_{90}=1.826\text{ ms}$, last hit at $4.21\text{ ms}$; number-weighted: $76.2\%$ by $t_{\rm TQ}$, $t_{10}=0.350$, $t_{50}=0.976$, $t_{90}=1.945\text{ ms}$), carrying **97.2% of birth energy** ($\langle E_{\rm hit}\rangle = 1.58\text{ MeV}$ vs $\langle E_0\rangle = 1.63\text{ MeV}$; median $1.48\text{ MeV}$). Consequently, **10× mitigation density** ($n_{e,\rm post} = 10^{21}\text{ m}^{-3}$ pure D at $N=8000$, or $\text{Ne}^{6+}$) thermalizes the *confined* alphas completely within $6\text{ ms}$ ($f_{E,\rm rem}: 36.6\%\to 0.01\text{--}0.04\%$) **but only modestly reduces prompt TQ alpha wall loss** ($26.73\% \to 21.15\%$ D at $N=8000$ [$6.54\text{ MJ}$]; $23.23\%$ $\text{Ne}^{6+}$ at $N=1500$). Conversely, TQ duration is the dominant temporal lever ($t_{\rm TQ}=0.5\to 5.0\text{ ms}$ shifts $f_{E,\rm loss}$ from $12.77\%$ to $46.11\%$).

3. **Wall partitioning, converged peak alpha fluence at stated physical areas, and like-for-like bulk TQ comparison:**
   - **Wall partitioning:** At $\delta B_r/B_0 \ge 6\times 10^{-3}$, **82–88% of lost alpha energy strikes the main-chamber first wall** (not the divertor), e.g. at global $10^{-2}$ ($N=48{,}000$, seed 42): `OUTBOARD_FW` $8.38\%$, `TOP_FW` $2.97\%$, `INBOARD_FW` $10.60\%$, `DIVERTOR` $4.78\%$ ($82.1\%$ main-chamber FW; 5-seed mean $83.2\pm 1.6\%$).
   - **Converged peak alpha fluence & spatial concentration (global $10^{-2}$, §5.3):** Extending marker counts to **$N=48{,}000$** (4 independent batches of $12{,}000$, $11{,}492$ hits) establishes converged peak alpha fluences with quantified MC uncertainties, unbiased split-half cross-validation (CV), bootstrap 95% CIs, and half-bin shift bounds at two resolved physical averaging scales:
     - **ITER blanket-panel scale ($A = 1.00\text{ m}^2$ equal-area bins):** seed 42 gives **$0.304\pm 0.018\text{ MJ/m}^2$** ($k=379$ markers, split-half CV $0.304\pm 0.018\text{ MJ/m}^2$ with $0.0\%$ selection bias, bootstrap 95% CI $[0.271,0.339]$, 4-shift range $0.223\text{--}0.331$, $\mathrm{PF}=29.9$); on the `36×18` $(s_{\rm wall},\varphi)$ grid ($A_{\rm pk}=1.23\text{ m}^2$), **$0.263\pm 0.014\text{ MJ/m}^2$** ($k=525$, CV $0.245\pm 0.014$). Converged **5-seed MHD phase ensemble** ($N=6{,}000\text{--}48{,}000$): **$0.349\pm 0.048\text{ MJ/m}^2$** at $1.00\text{ m}^2$ ($\mathrm{PF}=30.6\pm 5.3$) and **$0.330\pm 0.048\text{ MJ/m}^2$** on `36×18` ($\mathrm{PF}=28.8\pm 4.1$).
     - **Sub-panel scale ($A = 0.25\text{ m}^2$ equal-area bins):** seed 42 gives **$0.486\pm 0.045\text{ MJ/m}^2$** ($k=137$ markers, split-half CV $0.486\pm 0.045\text{ MJ/m}^2$ with $0.0\%$ selection bias, bootstrap 95% CI $[0.426,0.575]$, 4-shift range $0.444\text{--}0.538$, $\mathrm{PF}=47.8$, wetted area $\ge 10\%$ of peak $57.9\text{ m}^2 = 7.1\%$ of wall); on `72×36` ($A_{\rm pk}=0.31\text{ m}^2$), **$0.496\pm 0.038\text{ MJ/m}^2$** ($k=245$, CV $0.455\pm 0.039$, $\mathrm{PF}=48.8$). Converged **5-seed phase ensemble**: **$0.577\pm 0.080\text{ MJ/m}^2$** at $0.25\text{ m}^2$ and **$0.516\pm 0.067\text{ MJ/m}^2$** on `72×36` ($\mathrm{PF}=44.8\pm 4.1$, down sharply from the shot-noise-biased $0.76\pm 0.22\text{ MJ/m}^2$ obtained when four seeds had $N=1500$).
     - **Fine grids (`144×72`, $A_{\rm pk}=0.068\text{ m}^2$; `0.10 m²`) remain unconverged:** Even at $N=48{,}000$, `144×72` drops to $0.689\pm 0.105\text{ MJ/m}^2$ ($k=49$) with split-half CV $0.428\pm 0.077\text{ MJ/m}^2$ ($+61\%$ selection bias) and $\Delta s=0.15\text{ m}$ approaches the guiding-center FLR resolution floor ($2\rho_\alpha=0.103\text{ m}$). We therefore report `144×72` (and low-$N$ Suite B/C single-bin maxima) as unconverged and draw spatial-concentration conclusions only on the converged $0.25\text{--}1.23\text{ m}^2$ scales.
   - **Like-for-like comparison with bulk plasma TQ loads (§5.4):**
     - **Average vs average:** Whole-wall-averaged alpha fluence is **$0.0102\text{ MJ/m}^2$** (seed 42; 5-seed mean **$0.0116\pm 0.0017\text{ MJ/m}^2$**; global $2\times 10^{-2}$: $0.0209\text{ MJ/m}^2$), which is **$2.35\%$** (5-seed **$2.68\pm 0.40\%$**; $2\times 10^{-2}$: $4.83\%$) of the whole-wall-averaged bulk thermal energy $W_{\rm th}/A_{\rm tot}=0.433\text{ MJ/m}^2$. Averaged over the main-chamber FW ($676.3\text{ m}^2$), alphas deliver $0.0100\text{ MJ/m}^2$ (seed 42), i.e. **$1.93\%$** of $W_{\rm th}/A_{\rm FW}=0.520\text{ MJ/m}^2$ ($2.14\%$ of a $90\%$-radiated FW average $0.468\text{ MJ/m}^2$).
     - **Peak vs peak on identical bins (unmitigated conductive TQ proxy):** Tracing bulk thermal energy ($W_{\rm th}=351.5\text{ MJ}$) along the **exact same** global $10^{-2}$ stochastic field lines (ZOW free-streaming proxy, $89.2\%$ conducted, $N=12{,}000$) yields bulk peaks of **$10.55\pm 0.56\text{ MJ/m}^2$** ($1.00\text{ m}^2$), **$12.33\pm 0.54\text{ MJ/m}^2$** (`36×18`), **$15.67\pm 1.35\text{ MJ/m}^2$** ($0.25\text{ m}^2$), and **$19.77\pm 1.36\text{ MJ/m}^2$** (`72×36`). Like-for-like alpha peaks are only **$2.1\%\text{--}3.1\%$** of the unmitigated conductive bulk peak on the same bins (5-seed ensemble: **$2.1\%\text{--}4.0\%$**; global $2\times 10^{-2}$: **$3.9\%\text{--}4.2\%$**), raising the combined peak by only $+0.6\%\text{--}2.5\%$, and remain $<5\%$ of published unmitigated ITER divertor TQ loads ($\sim 10\text{--}20\text{ MJ/m}^2$).
     - **Peak vs peak in a 90%-radiatively mitigated TQ:** Against a smooth radiative FW load ($f_{\rm rad}=0.90$ over $676.3\text{ m}^2$ with radiation peaking factor $\mathrm{PF}_{\rm rad}=1.5\text{--}2.5 \implies 0.70\text{--}1.17\text{ MJ/m}^2$; $0.94\text{ MJ/m}^2$ at $\mathrm{PF}_{\rm rad}=2.0$) plus $10\%$ residual conducted bulk load ($1.06\text{--}1.98\text{ MJ/m}^2$ on $0.25\text{--}1.23\text{ m}^2$), converged alpha peaks **remain below** both bulk peaks (at $10\times$ mitigated density `r_ne1e21_D`, $N=8000$: $0.291\pm 0.041\text{ MJ/m}^2$ at $1.00\text{ m}^2$ and $0.433\pm 0.100\text{ MJ/m}^2$ at $0.25\text{ m}^2$, i.e. **$28\%$** of the 10% conductive peak and **$31\%\text{--}46\%$** of the $\mathrm{PF}_{\rm rad}=2.0$ radiative peak), yet form a non-negligible localized additive heat load on main-chamber FW ribbons because $10\times$ mitigation density barely suppresses prompt alpha losses.

4. **Finite-orbit-width (FOW) vs gyroradius (FLR) separation:** Across global $\delta B_r/B_0 = 3\times 10^{-3}\text{--}2\times 10^{-2}$ and low-$n$ $10^{-2}$, **GC banana-orbit/drift averaging suppresses total lost energy by 23–42%** relative to ZOW field-line streaming ($\mathrm{GC}/\mathrm{ZOW} = 0.58\text{--}0.77$) and shifts hits from `TOP_FW` to `OUTBOARD_FW`. Adding full gyromotion ($\rho_\alpha = 5.14\text{ cm}$ via **relativistic full-orbit Boris**, matched seed, $t_{\rm end}=1.0\text{ ms}$) changes $f_{E,\rm loss}$ by only **$-3.3\%$ to $+1.3\%$** ($\mathrm{Boris}/\mathrm{GC} = 0.967, 0.969, 1.013, 0.986$), **confirming GC accuracy for energy loss**, while steepening the **median wall incidence angle nearly 2×** ($20.7^\circ$ Boris vs $11.8^\circ$ GC at global $10^{-2}$; mean $27.0^\circ$ vs $18.2^\circ$).

---

## 2. Prior Literature & What Is New Here

Only papers directly verified during this work are cited:

- **Lier et al. (2023)**, *arXiv:2301.07470v2* (also A. Lier 2023 TUM PhD thesis, `mediatum.ub.tum.de/doc/1693085/document.pdf`): kinetic CODION+HAGIS study of 3.5 MeV alpha slowing-down and alpha-driven TAEs in ITER 15 MA Scenario #2 thermal quenches (source of Table 1 parameters: $R_0=6.195\text{ m}, a=2.06\text{ m}, B_0=5.26\text{ T}, I_{p0}=15\text{ MA}, n_{e0}=10^{20}\text{ m}^{-3}, T_{e0}=24.7\text{ keV}, T_{i0}=21.2\text{ keV}, Z_{\rm eff}\approx 1$). Reports thermalization in $\approx 6\,t_{\rm TQ}$ ($10^{20}\text{ m}^{-3}$) and $\approx 4.5\,t_{\rm TQ}$ ($10^{21}\text{ m}^{-3}$) for $t_{\rm TQ}=1\text{ ms}$, and explicitly treats post-disruption alpha transport as an **unquantified parameter** (no wall heat load).
- **Zweben et al. (1999)**, *Nucl. Fusion* **39**, 1097–1109: TFTR lost-alpha scintillator measurements finding up to $1000\times$ transient surges during major disruptions at fixed edge detectors, without total lost energy fraction or global wall footprint.
- **Izzo et al. (2011)**, *Nucl. Fusion* **51**, 063032 (ref. [79] in Lier 2023): NIMROD Ar-mitigated shutdown simulation for runaway electrons (not alphas), reporting ITER edge $\delta B_r/B \sim 10^{-4}$ ($1/R$ scaling) peaked inside $q=1$ with zero RE loss during 5.5 ms.
- **Campbell et al. (2025)**, *Nucl. Fusion* **65**, 093002: burning-plasma special-issue overview; Sec. 8 surveys energetic-particle physics qualitatively without quantitative disruption alpha wall heating.
- **Loarte et al. (2007)**, *Nucl. Fusion* **47**, S203–S263 and **Lehnen et al. (2015)**, *J. Nucl. Mater.* **463**, 39–48: ITER Physics Basis Chapter 4 and ITER disruption mitigation design reference establishing the $\sim 350\text{ MJ}$ bulk thermal inventory, unmitigated divertor/FW multi-$\text{MJ/m}^2$ TQ loads ($\sim 2\text{--}20\text{ MJ/m}^2$), and DMS radiative mitigation requirements and radiation peaking factors on the first wall.

**New contribution:** Quantitative ITER $Q=10$ disruption alpha-wall-heating regime map computing $f_{E,\rm loss}$, $W_{\alpha,\rm wall}$ [MJ], $P_{\alpha,\rm wall}(t)$ [GW], marker-converged 2D wall/divertor fluence footprints $[\text{MJ/m}^2]$ at stated physical averaging areas with explicit uncertainties and bias checks, like-for-like average and same-field/same-bin bulk-TQ comparisons, mitigation-density / $E_\phi$ / rotation sensitivity, and explicit ZOW vs GC vs full-orbit Boris FOW/FLR separation across controlled divergence-free stochastic TQ topologies.

---

## 3. Equilibrium, 3D Field Model, Collisions & Numerical Method

### 3.1 ITER Q = 10 Grad–Shafranov Equilibrium & First Wall ([build_equilibrium.py](file://build_equilibrium.py))

We solve the nonlinear Grad–Shafranov equation $\Delta^*\psi = -\mu_0 R^2 p'(\psi) - F F'(\psi)$ on a $161\times 225$ grid ($R\in[3.70, 8.70]\text{ m}$, $Z\in[-4.65, 4.10]\text{ m}$), pinning a lower-single-null separatrix & X-point via 12 homogeneous Cerfon–Freidberg (2010) harmonic modes ($\Delta^*\phi_k = 0$, conditioning $\kappa = 6.83\times 10^4$, Picard convergence $6.41\times 10^{-10}$, interior max residual $4.29\times 10^{-3}$, RMS $1.21\times 10^{-3}$). With right-handed cylindrical $(R,\varphi,Z)$ and $\mathbf{B}_0 = \nabla\psi\times\nabla\varphi + F(\psi)\nabla\varphi$ ($F<0, I_p<0$, so ion $\nabla B$-drift points **downward** toward the lower X-point):

| Parameter | Value | Target / Reference |
|---|---|---|
| $R_{\rm geo}, a_{\rm geo}$ | $6.203\text{ m}, 2.023\text{ m}$ | $6.195, 2.06\text{ m}$ (Lier 2023) |
| Axis / X-point $(R,Z)$ | $(6.468, 0.0045)$ / $(5.390, -3.821)\text{ m}$ | ITER LSN |
| $\kappa, \delta_u, \delta_l$ ($\rho_{\rm pol}=0.985$) | $1.686, 0.332, 0.362$ | $1.70, 0.33$ |
| $I_p, B_0, V$ | $14.905\text{ MA}$ (at $0.985$; $15.0\text{ MA}$ LCFS), $5.26\text{ T}$, $884.6\text{ m}^3$ | $15\text{ MA}, 5.26\text{ T}$ |
| $q_0, q_{95}$ | $1.030, 3.056$ ($3/2$ at $\rho\approx 0.72$, $2/1$ at $0.87$, $3/1$ at $0.97$) | ITER baseline |
| $W_{\rm GS}, \beta_t, \beta_N$ | $355.5\text{ MJ}, 2.43\%, 1.76$ | $\sim 350\text{ MJ}, \beta_N\approx 1.8$ |
| Kinetic $W_{\rm th}, P_\alpha$ ($f_{\rm DT}=0.85, \alpha_T=1.22$) | $351.5\text{ MJ}, 102.0\text{ MW}$ ($P_{\rm fus}=510\text{ MW}$) | $350\text{ MJ}, 100\text{ MW}$ |
| Standing $W_\alpha$ (Bosch–Hale + slowing-down) | **$30.88\text{ MJ}$** ($8.78\%\,W_{\rm th}$, $\tau_{s0}=1.278\text{ s}$) | $\sim 25\text{--}35\text{ MJ}$ |
| Wall areas: OUT / TOP / IN / DIV | $278.9 / 223.6 / 173.8$ (FW $676.3$) / $135.5\text{ m}^2$ (total $811.8\text{ m}^2$, $L_{\rm wall}=21.54\text{ m}$) | $\sim 680 / 150\text{ m}^2$ |

Pre-disruption kinetic profiles use $T_{e0}=24.7\text{ keV}$, $T_{i0}=21.2\text{ keV}$, $n_{e0}=1.0\times 10^{20}\text{ m}^{-3}$ ($n_{e,\rm ped}=0.78\times 10^{20}\text{ m}^{-3}$, $u=1-\rho_{\rm pol}^2$, $n_e\propto u^{0.35}$, $T\propto u^{1.22}$), Bosch–Hale (1992) D–T reactivity, and exact steady-state slowing-down velocity sampling $f_0(v) \propto (v^3+v_c^3)^{-1} U(v_{\alpha 0}-v)$ ($E_{\alpha 0}=3.52\text{ MeV}$, $v_{\alpha 0}=1.303\times 10^7\text{ m/s}$, $\rho_\alpha=5.14\text{ cm}$, $\Omega_\alpha=2.52\times 10^8\text{ rad/s}$, $T_g=24.94\text{ ns}$). Note: `iter_eq_meta.json` retains the earlier $\alpha_T=1.05$ diagnostic integrals ($383.4\text{ MJ}, 114.3\text{ MW}, 34.98\text{ MJ}$), whereas `alpha_tq.cpp` (all run JSONs and this report) uses $\alpha_T=1.22$ ($351.5\text{ MJ}, 102.0\text{ MW}, 30.88\text{ MJ}$).

### 3.2 Strictly Divergence-Free 3D Stochastic Field & Faraday Electric Field

Using a branchless ghost-padded 2D natural cubic B-spline representation for $\psi(R,Z)$ (max node error $7.11\times 10^{-15}\text{ Wb/rad}$) and precomputed 2D toroidal-harmonic potentials $C_n(R,Z), S_n(R,Z)$ ($n=1\ldots N_{\rm tor}$, fused across $n$ into a mathematically identical contiguous coefficient layout verified to $<10^{-12}$ against the unfused implementation at $0.2\text{ ms}$):
$$\tilde{\psi}(R,\varphi,Z,t) = g(t)\sum_{n}\bigl[C_n(R,Z)\cos(n\varphi+\omega_n t) + S_n(R,Z)\sin(n\varphi+\omega_n t)\bigr],$$
with $\delta\mathbf{A} = (\tilde{\psi}/R)\hat{\varphi}$, $\delta B_R = -\frac{1}{R}\partial_Z\tilde{\psi}$, $\delta B_Z = +\frac{1}{R}\partial_R\tilde{\psi}$, $\delta B_\varphi = 0$, and exact Faraday inductive field $\mathbf{E}_{\rm 3D} = -\frac{1}{R}\partial_t\tilde{\psi}\hat{\varphi}$ (plus optional $E_{\varphi,0}(t) = -E_{\max}(1-e^{-t/t_{\rm TQ}})$ parallel to $I_p<0$). Because $B_\varphi<0$ and $B_Z>0$ at the outer midplane, field lines obey $d\theta/d\varphi = -1/q$, so resonant modes at $q=m/n$ take the form $\cos(m\theta_{\rm ell} + n\varphi + \chi_{mn})$ with $\theta_{\rm ell} = \mathrm{atan2}((Z-Z_{\rm ax})/(1.69\,a), R-R_{\rm ax})$ and $r_{\rm res}/m$ potential weighting so every resonant surface receives comparable radial $\delta B_r/B_0$. Amplitudes are auto-calibrated at plateau ($g=1$) to the true RMS radial field $\sqrt{\langle (\delta\mathbf{B}\cdot\nabla\psi / (|\nabla\psi| B_0))^2\rangle}$. The TQ pulse rises as $\sin(\frac{\pi}{2} t/(0.2t_{\rm TQ}))$, holds $g=1$ until $t_{\rm TQ}$, and decays as $e^{-(t-t_{\rm TQ})/t_{\rm TQ}}$.

### 3.3 Collisions, Integrators, Equal-Area Binning & Same-Field Bulk-TQ Proxy

Background plasma cools as $T_e(r,t)=T_f+[T_{e0}(r)-T_f]e^{-t/t_{\rm TQ}}$ (Lier 2023 Eq. 15) and optional mitigated density ramps as $n_e(r,t)=n_{e0}(r)+\max(0,n_{e,\rm post}-n_{e0})(1-e^{-t/(0.3t_{\rm TQ})})$. We use the **exact Chandrasekhar function** $\psi(x)=\mathrm{erf}(x)-\frac{2}{\sqrt{\pi}}xe^{-x^2}$ ($x=v/v_{te}$), dynamic classical/quantum Coulomb logarithms $\ln\Lambda_{ae}, \ln\Lambda_{ai}$, ion drag, and isotropic pitch-angle deflection $\nu_D(v)$. Alphas thermalizing below $2 v_{\rm th,\alpha}$ (for $t>0.5\,t_{\rm TQ}$) are booked cleanly as `fE_therm`.

- **GC:** Exact relativistic Littlejohn/Cary–Brizard guiding-center RK4 ($\Delta t = 200\text{ ns}$ headline; $50\text{ ns}$ for `barrier`).
- **Boris:** Relativistic Cartesian full-orbit Boris pusher ($\Delta t = 1.0\text{ ns}$, $\approx 25$ steps/$T_g$, collisions operator-split every $20\text{ ns}$).
- **ZOW:** Pure field-line streaming at speed $v_\parallel$, giving both the exact zero-orbit-width alpha reference and a **same-field conductive bulk-TQ proxy** (`--bulk_thermal --pusher zow --no_coll --no_E3d`, $\Delta t = 20\text{ ns}$ verified against $10\text{ ns}$, $t_{\rm end}=1.5\text{ ms}$): equal-energy thermal packets ($W_{\rm th}=351.5\text{ MJ}$) sampled proportional to the equilibrium thermal energy density $w_{\rm th}(R,Z)=\frac{3}{2}(n_e T_e + n_i T_i)$ stream along the identical stochastic magnetic field lines at local relativistic electron thermal speed $v_{te}(R,Z)$, tracing the collisionless upper-bound magnetic-footprint conductive load on the exact same wall bins (neglecting ambipolar sheaths, SOL spreading, and radiation transport).
- **Wall fluence binning & uncertainty ([footprint_analysis.py](file://footprint_analysis.py)):** On uniform $(s_{\rm wall},\varphi)$ grids (`36×18`, `72×36`, `144×72`), physical bin area varies $\sim 2\times$ from inboard to outboard ($2\pi R\Delta s / N_\varphi$: $0.83\text{--}1.73\text{ m}^2$ [mean $1.25\text{ m}^2$] on `36×18`; $0.21\text{--}0.43\text{ m}^2$ [mean $0.31\text{ m}^2$] on `72×36`; $0.052\text{--}0.108\text{ m}^2$ [mean $0.078\text{ m}^2$] on `144×72`). To eliminate area distortion and specify exact physical averaging areas, we also bin in exact cumulative surface-area coordinates $(S(s_{\rm wall}),\varphi)$ giving uniform bin areas of **$1.002\text{ m}^2$** (`30×27`, ITER FW panel scale), **$0.251\text{ m}^2$** (`60×54`, sub-panel scale), and **$0.100\text{ m}^2$** (`90×90`, near the GC FLR floor $2\rho_\alpha=0.103\text{ m}$). For every bin we compute the exact marker count $k_{ij}$ and energy-weighted MC standard error $\sigma_u = \frac{w_m}{A_{\rm bin}}\sqrt{\sum_{p\in\text{bin}} E_p^2}$; to diagnose and eliminate extreme-value ("winner's curse") selection bias on $\max_{i,j} \hat{u}_{ij}$, we compute a **split-half cross-validated (CV) unbiased peak estimator** (selecting $\arg\max$ on Half A of $N/2$ independent markers and evaluating that bin on independent Half B, and vice versa), a **1,000-sample marker-level bootstrap 95% CI**, and a **4-shift half-bin alignment band** $(\Delta s/2, \Delta\varphi/2)$.

![ITER Q=10 equilibrium, q profile, and Poincaré maps](figures/fig1_equilibrium_poincare.png)

---

## 4. Verification & Benchmark Suite

All built-in checks (`./alpha_tq --test_limits`) and benchmarks pass:

| Check | Result | Reference / Expectation |
|---|---|---|
| Cubic B-spline max node error | $7.11\times 10^{-15}\text{ Wb/rad}$ | Machine precision |
| Max normalized $\|\nabla\cdot\mathbf{B}\|a/B$ (3D FD $h=10^{-4}\text{ m}$) | $3.83\times 10^{-9}$ (`global`), $1.17\times 10^{-8}$ (`core`) | Exact 0 (FD truncation) |
| Radial $\delta B_r/B_0$ profile (`[0–0.2..0.8–1.0]`, target $3\times 10^{-3}$) | `global`: $1.34, 1.66, 2.47, 3.70, 4.10\times 10^{-3}$ (`CHK 1b` box RMS $3.48\times 10^{-3}$, $+15.9\%$)<br>`core`: $2.15, 2.56, 3.17, 0.95, 0.0011\times 10^{-3}$ (box RMS $1.93\times 10^{-3}$) | Outward-rising ($3.1\times$) global; shielded edge for `core` |
| Faraday $\|\nabla\times\mathbf{E}_{\rm 3D}+\partial_t\mathbf{B}\|/\|\partial_t\mathbf{B}\|$ (during ramp) | $7.94\times 10^{-5}$ | Exact 0 (FD truncation) |
| GC axisymmetric static ($0.1\text{ ms}, \Delta t=50\text{ ns}$) | $\|\Delta E\|/E_0=6.13\times 10^{-8}$, $\|\Delta P_\varphi\|/\|P_{\varphi 0}\|=7.66\times 10^{-8}$ | Exact invariant |
| Boris axisymmetric static ($50\ \mu\text{s}, \Delta t=0.5\text{ ns}$) | $\|\Delta E\|/E_0=1.20\times 10^{-14}$, $\|\Delta P_\varphi\|/\|P_{\varphi 0}\|=2.65\times 10^{-6}$ | Exact invariant |
| Ion $\nabla B$-drift sign (outer midplane) | $v_Z = -25{,}143\text{ m/s}$ | $<0$ (toward lower X-point) |
| Hot core $\tau_s$ ($24.7\text{ keV}, 10^{20}\text{ m}^{-3}$) | Analytic $1.278\text{ s}$ ($\ln\Lambda=19.06$); code $1/\nu_v(0.5v_{\alpha 0})=0.659\text{ s}$ | $1.278/(1+0.89)=0.676\text{ s}$ |
| Cold post-TQ thermalization ($E\to 1\%, t_{\rm TQ}=1\text{ ms}, T_f=10\text{ eV}$) | $6.15\text{ ms}$ ($10^{20}$), $4.28\text{ ms}$ ($10^{21}$) | Lier 2023 Sec. 5: $\approx 6.0\text{ ms}, 4.5\text{ ms}$ |
| Global energy balance `bal_err` (all converged ITER headline runs) | `ZOW`: $\le 5\times 10^{-14}$; `Boris`: $\le 8\times 10^{-8}$; `GC`: $\le 7.4\times 10^{-4}$ (barrier `dt=50ns`; `r_global_1e-2` batches $\le 8.3\times 10^{-5}$) | Exact 0 |
| Bulk conductive proxy $\Delta t$ check ($N=1000$, $1.5\text{ ms}$) | $\Delta t=100\text{ ns}\to 56.3\%$ (unconverged); $50\text{ ns}\to 87.9\%$; **$20\text{ ns}\to 90.5\%$** ($u_{36}=12.88\pm 1.92$); **$10\text{ ns}\to 88.9\%$** ($u_{36}=12.27\pm 1.83$) | Converged at $\Delta t = 20\text{ ns}$ |

**Cylindrical Rechester–Rosenbluth benchmark (`rr_cyl`, $t=0.02\text{ ms}$, isotropic `mono_35`, $\rho_0=0.5$, $q=1.575$):** subtracting the pure banana-excursion oscillation variance at $\delta B=0$ ($D_{\rm GC,0}=383.5\text{ m}^2/\text{s}$, $D_{\rm ZOW,0}=0$), excess guiding-center diffusivity $D_{\rm GC}-D_{\rm GC,0}$ matches ZOW across nearly two decades ($67.6$ vs $61.8$, $307.9$ vs $259.3$, $774.9$ vs $673.7$, $2477$ vs $2941$, $3520$ vs $4649\text{ m}^2/\text{s}$ for $\delta B_r/B_0 = 1,2,3,5,8\times 10^{-3}$; ratio $0.76\text{--}1.19$), scaling as $(\delta B_r/B_0)^2$ at $0.31\text{--}0.59\times D_{\rm RR,iso}$ ($D_{\rm RR,iso}=\frac{1}{2}\pi q R v_{\alpha 0}(\delta B_r/B_0)^2$; Fig. 5d).

**TFTR machine-size check (Zweben et al. 1999, $R_0=2.52\text{ m}, a=0.87\text{ m}, B_0=5\text{ T}, q_0=1.0, q_a=3.5$, $N=2500$):** quiescent axisymmetric first-orbit loss is **$3.25\pm 0.50\%$** ($f_N=1.64\%$), jumping to **$49.2\%$** at $\delta B_r/B_0=3\times 10^{-3}$ (**69×** larger than ITER's $0.71\%$ at identical $\delta B_r/B_0$) and **$96.7\%$** at $10^{-2}$ (vs ITER's $26.7\%$), qualitatively reproducing TFTR's huge disruption loss surge and strong $1/R$–$I_p$ size scaling.

---

## 5. Main Results

![Lost alpha energy fraction vs dB/B0 and Boris vs GC vs ZOW](figures/fig2_loss_vs_dB_topology.png)

### 5.1 Amplitude & Topology Sweep (Suite B, GC, $t_{\rm TQ}=1.5\text{ ms}$, $t_{\rm end}=6\text{ ms}$)

Full numbers are in [results_tables.md](file://results_tables.md). Because single-bin peak fluences at $N=1500\text{--}4000$ suffer finite-$N$ upward shot-noise bias (§5.3), the sweep table below reports the well-converged global metrics and whole-wall-averaged alpha fluence $\bar{u}_{\alpha,\rm all} = W_{\rm loss}/811.8\text{ m}^2$; converged high-$N$ local peak fluences are established separately in §5.3–5.4.

| Case | $\delta B_r/B_0$ | $N$ | $f_{E,\rm loss}$ [%] | $W_{\rm loss}$ [MJ] | $\bar{u}_{\alpha,\rm all}$ [MJ/m²] | $f_{E,\rm coll}$ [%] | OUT / TOP / IN / DIV [%] | `bal_err` |
|---|---:|---:|---:|---:|---:|---:|---|---:|
| `b_axisym` | 0 | 10000 | 0.00 | 0.00 | 0.0000 | 46.70 | 0 / 0 / 0 / 0 | $-7.7\times 10^{-5}$ |
| `b_global_1e-3` | $10^{-3}$ | 1500 | 0.00 | 0.00 | 0.0000 | 46.66 | 0 / 0 / 0 / 0 | $-8.0\times 10^{-5}$ |
| `b_global_3e-3` | $3\times 10^{-3}$ | 2500 | $0.71\pm 0.16$ | 0.22 | 0.0003 | 46.76 | 0.07 / 0.05 / 0.42 / 0.18 | $-8.7\times 10^{-5}$ |
| `b_global_6e-3` | $6\times 10^{-3}$ | 3000 | $6.32\pm 0.44$ | 1.99 | 0.0024 | 44.36 | 2.09 / 0.56 / 2.52 / 1.15 | $-4.2\times 10^{-5}$ |
| `r_s42_N48000` (global) | $10^{-2}$ | 48000 | $26.73\pm 0.22$ | 8.26 | 0.0102 | 36.95 | 8.38 / 2.97 / 10.60 / 4.78 | $+6.2\times 10^{-5}$ |
| `b_global_1.5e-2` | $1.5\times 10^{-2}$ | 2500 | $46.50\pm 1.08$ | 14.70 | 0.0181 | 28.30 | 20.81 / 3.61 / 16.36 / 5.72 | $+1.3\times 10^{-4}$ |
| `r_global_2e-2` | $2\times 10^{-2}$ | 8000 | $54.86\pm 0.58$ | 16.98 | 0.0209 | 24.20 | 22.18 / 4.04 / 22.51 / 6.13 | $+2.9\times 10^{-4}$ |
| `b_core_2e-2` | $2\times 10^{-2}$ | 1500 | 0.00 | 0.00 | 0.0000 | 53.73 | 0 / 0 / 0 / 0 | $-3.8\times 10^{-4}$ |
| `b_barrier_1e-2_dt50` | $10^{-2}$ | 1500 | $0.52\pm 0.20$ | 0.16 | 0.0002 | 60.40 | 0.00 / 0.00 / 0.01 / 0.51 | $-2.2\times 10^{-5}$ |
| `b_barrier_2e-2_dt50` | $2\times 10^{-2}$ | 1500 | $19.22\pm 1.17$ | 6.06 | 0.0075 | 55.31 | 4.89 / 1.35 / 6.10 / 6.89 | $-7.4\times 10^{-4}$ |
| `b_lown_1e-2` | $10^{-2}$ | 3000 | $20.63\pm 0.75$ | 6.49 | 0.0080 | 37.42 | 4.55 / 4.46 / 8.42 / 3.20 | $-2.5\times 10^{-4}$ |
| `b_lown_2e-2` | $2\times 10^{-2}$ | 2000 | $52.00\pm 1.14$ | 16.45 | 0.0203 | 26.12 | 21.94 / 7.86 / 14.65 / 7.56 | $-5.7\times 10^{-6}$ |
| `b_n1_1e-2` | $10^{-2}$ | 1500 | $0.88\pm 0.25$ | 0.28 | 0.0003 | 46.62 | 0.36 / 0.00 / 0.16 / 0.36 | $-1.2\times 10^{-4}$ |
| `b_n1_2e-2` | $2\times 10^{-2}$ | 1500 | $31.20\pm 1.27$ | 9.84 | 0.0121 | 34.22 | 12.20 / 1.52 / 12.51 / 4.97 | $-2.4\times 10^{-4}$ |
| `b_rot1k_1e-2` | $10^{-2}$ | 1500 | $23.67\pm 1.14$ | 7.46 | 0.0092 | 37.69 | 7.25 / 4.14 / 8.31 / 3.97 | $-5.1\times 10^{-5}$ |

### 5.2 Time Scale, Spectrum & Physics Sensitivities

![Time-resolved alpha power, cumulative loss, and energy spectrum](figures/fig3_time_and_energy.png)

- **Origin of lost alphas:** At global $10^{-2}$, lost markers originate from $\rho_0$: $p_{10}=0.22$, median $0.48$, $p_{90}=0.69$; at $3\times 10^{-3}$, only outer-mid-radius alphas ($\rho_0\in[0.62,0.81]$) escape.
- **Ohmic acceleration at large $E_{\varphi,0}$:** At $E_{\varphi,0}=30\text{ V/m}$ (`c_Ephi0_30`), $f_{E,\rm elec}=+28.9\%$ net positive work (second-order acceleration $\langle(v+\Delta v)^2-v^2\rangle/v^2 = (q E t/(m_\alpha v))^2$), raising $f_{E,\rm rem}$ from $36.6\%$ to $55.5\%$ while raising wall loss only from $26.44\%$ to $29.78\%$. At realistic TQ fields ($5\text{--}15\text{ V/m}$), $f_{E,\rm loss}=28.0\text{--}28.1\%$.
- **Other sensitivities around global $10^{-2}$:** `Tf = 5 eV` ($28.37\%$) and `50 eV` ($28.39\%$) match $10\text{ eV}$ within $2\text{ pp}$ (Chandrasekhar $\psi\to 1$); removing Faraday `E_3D` gives $27.39\%$; collisionless gives $29.03\%$; mono-energetic $3.52\text{ MeV}$ overestimates loss at $32.56\%$ ($+6\text{ pp}$); 10× post-TQ density (`r_ne1e21_D`, $N=8000$) gives $21.15\pm 0.46\%$ ($6.54\text{ MJ}$, vs $23.65\pm 1.07\%$ at $N=1500$, and $23.23\%$ for $\text{Ne}^{6+}$).

### 5.3 Marker-Count Convergence & Peak Alpha Fluence at Stated Physical Averaging Areas (Suite R1–R2)

![2D wall fluence maps: converged alphas vs same-field bulk conductive proxy](figures/fig4_wall_footprint_2d.png)
![Peak fluence convergence in N, averaging-area scaling, like-for-like bulk comparison, and 5-seed ensemble](figures/fig6_peak_convergence_and_bulk_comparison.png)

A single-bin maximum $\max_{i,j}\hat{u}_{ij}$ over hundreds to thousands of wall bins is subject to two distinct effects: (i) **finite-$N$ extreme-value upward bias ("winner's curse")** when the peak bin holds few markers (e.g., only $k=13$ markers at $N=4000$ on `72×36`, giving $\sigma_{\rm MC}=\pm 0.17\text{ MJ/m}^2$ or $30\%$), and (ii) genuine **physical dependence on averaging area** $A_{\rm bin}$ because the stochastic magnetic field channels escaping alphas into narrow helical strike ribbons.

To separate these effects cleanly, we simulated four independent marker batches of $N=12{,}000$ each ($N_{\rm tot}=48{,}000$, $11{,}492$ wall hits) for the headline `global` $\delta B_r/B_0 = 10^{-2}$ (seed 42) case, and upgraded all four additional MHD phase realizations (`101, 202, 303, 404`) from $N=1500$ to $N=6000$ each (`r_phase_global_*`). Table R1 tracks $N$-convergence from $500$ to $48{,}000$ across both the original $(s_{\rm wall},\varphi)$ grids and exact equal-area physical bins:

| $N$ (seed 42) | $f_{E,\rm loss}$ [%] | `36×18` ($A_{\rm pk}\approx 1.23\text{ m}^2$) [MJ/m²] ($k$) | Equal-area $1.00\text{ m}^2$ [MJ/m²] ($k$) | `72×36` ($A_{\rm pk}\approx 0.31\text{ m}^2$) [MJ/m²] ($k$) | Equal-area $0.25\text{ m}^2$ [MJ/m²] ($k$) | `144×72` ($A_{\rm pk}\approx 0.068\text{ m}^2$) [MJ/m²] ($k$) |
|---:|---:|---:|---:|---:|---:|---:|
| 500 | $27.53\pm 2.11$ | 0.357 (—) | — | 0.918 (—) | — | 3.444 (—) |
| 1,000 | $28.84\pm 1.53$ | 0.311 (—) | — | 0.634 (—) | — | 1.918 (—) |
| 2,000 | $27.65\pm 1.06$ | 0.307 (—) | — | 0.681 (—) | — | 1.552 (—) |
| 4,000 | $26.44\pm 0.74$ | $0.298\pm 0.049$ (48) | $0.319\pm 0.062$ (33) | $0.582\pm 0.173$ (13) | $0.654\pm 0.183$ (16) | $1.028\pm 0.479$ (5) |
| 8,000 | $26.38\pm 0.53$ | 0.258 (—) | — | 0.499 (—) | — | 0.992 (—) |
| 12,000 | $26.68\pm 0.44$ | $0.301\pm 0.034$ (100) | $0.350\pm 0.038$ (103) | $0.546\pm 0.094$ (41) | $0.567\pm 0.094$ (43) | $1.151\pm 0.295$ (17) |
| 24,000 | $26.59\pm 0.31$ | $0.261\pm 0.022$ (171) | $0.327\pm 0.026$ (201) | $0.510\pm 0.063$ (82) | $0.527\pm 0.066$ (77) | $0.826\pm 0.175$ (26) |
| 36,000 | $26.72\pm 0.25$ | $0.277\pm 0.016$ (402) | $0.328\pm 0.021$ (304) | $0.518\pm 0.045$ (188) | $0.532\pm 0.054$ (116) | $0.790\pm 0.128$ (43) |
| **48,000** | **$26.73\pm 0.22$** | **$0.263\pm 0.014$ (525)** | **$0.304\pm 0.018$ (379)** | **$0.496\pm 0.038$ (245)** | **$0.486\pm 0.045$ (137)** | **$0.689\pm 0.105$ (49)** |

**Unbiased split-half CV, bootstrap 95% CI, and half-bin shift diagnostics ($N=48{,}000$, seed 42):**

| Grid & Physical Area | $u_{\rm peak}^{\rm raw}\pm\sigma_{\rm MC}$ [MJ/m²] ($k$) | Split-half CV $u_{\rm CV}\pm\sigma_{\rm CV}$ [MJ/m²] | Same bin in both halves? | Selection bias (raw vs CV) | Bootstrap 95% CI [MJ/m²] | 4-shift bin-alignment range [MJ/m²] | Status |
|---|---:|---:|:---:|---:|---:|---:|---|
| Equal-area $1.002\text{ m}^2$ (`30×27`) | $0.304\pm 0.018$ (379) | **$0.304\pm 0.018$** | **Yes** (`[24,13]`) | **$0.0\%$** | $[0.271, 0.339]$ | $[0.223, 0.331]$ | **Converged** |
| `36×18` ($A_{\rm pk}=1.228\text{ m}^2$) | $0.263\pm 0.014$ (525) | **$0.245\pm 0.014$** | No (2 tied peaks) | $+7.3\%$ | $[0.244, 0.290]$ | $[0.263, 0.367]$ | **Converged** |
| Equal-area $0.251\text{ m}^2$ (`60×54`) | $0.486\pm 0.045$ (137) | **$0.486\pm 0.045$** | **Yes** (`[49,26]`) | **$0.0\%$** | $[0.426, 0.575]$ | $[0.444, 0.538]$ | **Converged** |
| `72×36` ($A_{\rm pk}=0.313\text{ m}^2$) | $0.496\pm 0.038$ (245) | **$0.455\pm 0.039$** | No (2 tied peaks) | $+9.1\%$ | $[0.455, 0.577]$ | $[0.496, 0.565]$ | **Converged** |
| Equal-area $0.100\text{ m}^2$ (`90×90`) | $0.639\pm 0.078$ (92) | $0.488\pm 0.068$ | No | $+30.9\%$ | $[0.592, 0.793]$ | $[0.610, 0.738]$ | Unconverged / near FLR |
| `144×72` ($A_{\rm pk}=0.068\text{ m}^2$) | $0.689\pm 0.105$ (49) | $0.428\pm 0.077$ | No | **$+61.1\%$** | $[0.674, 0.925]$ | $[0.689, 1.046]$ | **Unconverged / near FLR** |

Key conclusions from convergence testing:
1. At the **ITER FW blanket-panel scale ($1.00\text{ m}^2$)** and **sub-panel scale ($0.25\text{ m}^2$)**, both independent $24{,}000$-marker halves lock onto the **exact same physical hot-spot bin** (lower inboard FW at $R\approx 4.8\text{ m}, Z\approx -3.1\text{ m}$), giving **0.0% selection bias** and $\pm 6\text{--}9\%$ MC uncertainty. On the `(s_wall, phi)` grids (`36×18`, `72×36`), two nearly tied strike ribbons (top FW crown at $R\approx 5.8\text{ m}, Z\approx +3.6\text{ m}$ and lower inboard FW) produce a modest $7\text{--}9\%$ raw-vs-CV difference, confirming convergence to **$0.26\pm 0.01\text{ MJ/m}^2$** (`36×18`, $\mathrm{PF}=25.9$, wetted $\ge 10\%$ area $90.8\text{ m}^2$) and **$0.50\pm 0.04\text{ MJ/m}^2$** (`72×36`, CV $0.46\pm 0.04$, $\mathrm{PF}=48.8$, wetted area $58.2\text{ m}^2 = 7.2\%$).
2. On **`144×72`** ($0.068\text{ m}^2$), the original $N=8000$ value of $0.99\text{ MJ/m}^2$ drops steadily to $0.689\pm 0.105\text{ MJ/m}^2$ at $N=48{,}000$ ($k=49$) and still carries $+61\%$ extreme-value bias relative to split-half CV ($0.428\pm 0.077\text{ MJ/m}^2$). Moreover, $\Delta s = 0.15\text{ m}$ is only $1.5\times$ the alpha Larmor diameter $2\rho_\alpha = 0.103\text{ m}$, where guiding-center approximation cannot resolve finer ribbon structure. Thus `144×72` is reported as **unconverged**.
3. **Grid-free 3D continuous circular-patch verification & physical ribbon widths ($N=48{,}000$, seed 42):** To rule out rectangular bin-shape or boundary artifacts, we evaluated exact curved-wall 3D circular disks of radius $r=\sqrt{A/\pi}$ directly on the toroidal surface (`footprint_analysis.py`, Suite R1e–R1f). Unbiased split-half CV on continuous 3D disks matches the discrete equal-area bins to within $0.2\sigma$: **$0.304\pm 0.017\text{ MJ/m}^2$** (raw $0.319\pm 0.018$, $k=408$, exact area $1.035\text{ m}^2$) at $1.00\text{ m}^2$ and **$0.477\pm 0.045\text{ MJ/m}^2$** (raw $0.543\pm 0.049$, $k=151$, exact area $0.248\text{ m}^2$) at $0.25\text{ m}^2$, while $0.10\text{ m}^2$ ($r=0.178\text{ m}$, $k=79$) still shows $+20.4\%$ optimization bias ($0.768\pm 0.092$ raw vs $0.638\pm 0.083$ CV). Same-disk conductive bulk peaks reach $9.14\pm 0.52\text{ MJ/m}^2$ ($1.00\text{ m}^2$, alpha/bulk $=3.49\%$) and $17.42\pm 1.42\text{ MJ/m}^2$ ($0.25\text{ m}^2$, alpha/bulk $=3.12\%$). Direct measurement of the two dominant strike ribbons shows energy-weighted poloidal widths $\sigma_s = 9.8\text{ cm}$ ($\mathrm{IQR}=16.3\text{ cm}$, $n=776$) on the top FW crown and $\sigma_s = 28.8\text{ cm}$ ($\mathrm{IQR}=43.1\text{ cm}$, $n=918$) on the lower inboard FW — explaining physically why $u_{\rm peak}(A)$ grows between $1.00\text{ m}^2$ and $0.25\text{ m}^2$ and why sub-$0.10\text{ m}^2$ grids intersect the guiding-center FLR resolution floor ($2\rho_\alpha=10.3\text{ cm}$).
4. **Converged 5-seed MHD phase ensemble (`global 1e-2`, $N=48{,}000$ for seed 42; $N=6{,}000$ each for seeds `101, 202, 303, 404`):** Removing the $N=1500$ shot-noise bias cuts the 5-seed `72×36` peak fluence from $0.76\pm 0.22\text{ MJ/m}^2$ down to **$0.516\pm 0.067\text{ MJ/m}^2$** (range $0.417\text{--}0.581$, per-seed MC SE $\pm 0.038\text{--}0.124$, $\mathrm{PF}_{72}=44.8\pm 4.1$); at exact **$1.00\text{ m}^2$**, **$0.349\pm 0.048\text{ MJ/m}^2$** (range $0.304\text{--}0.415$, MC SE $\pm 0.018\text{--}0.060$, $\mathrm{PF}=30.6\pm 5.3$; bootstrap-debiased 5-seed mean $0.340\pm 0.055\text{ MJ/m}^2$, confirming $<3\%$ residual bias across all five seeds); at **$0.25\text{ m}^2$**, **$0.577\pm 0.080\text{ MJ/m}^2$** (range $0.486\text{--}0.669$, MC SE $\pm 0.045\text{--}0.150$, $\mathrm{PF}=50.1\pm 4.5$; bootstrap-debiased 5-seed mean $0.519\pm 0.072\text{ MJ/m}^2$, confirming that seeds 101–404 at $N=6000$ [$k=19\text{--}26$] retain $\sim 10\%$ upward extreme-value bias on $0.25\text{ m}^2$, and $0.443\pm 0.091\text{ MJ/m}^2$ debiased on `72×36`); on **`36×18`**, **$0.330\pm 0.048\text{ MJ/m}^2$** ($k=70\text{--}525$, $\mathrm{PF}=28.8\pm 4.1$). At global **$2\times 10^{-2}$** (`r_global_2e-2`, $N=8000$), converged peaks are **$0.362\pm 0.046\text{ MJ/m}^2$** ($1.00\text{ m}^2$, $k=86$), **$0.385\pm 0.046\text{ MJ/m}^2$** (`36×18`, $k=101$), **$0.561\pm 0.115\text{ MJ/m}^2$** ($0.25\text{ m}^2$, $k=31$), and **$0.580\pm 0.099\text{ MJ/m}^2$** (`72×36`, $k=45$); at `lown` $10^{-2}$ (`r_lown_1e-2`, $N=8000$, $f_{E,\rm loss}=20.54\pm 0.46\%$, $6.36\text{ MJ}$), peaks drop from the $N=3000$ shot-noise-biased $0.583\text{ MJ/m}^2$ (`72×36`) to **$0.251\pm 0.036\text{ MJ/m}^2$** ($1.00\text{ m}^2$, $k=69$), **$0.263\pm 0.033\text{ MJ/m}^2$** (`36×18`, $k=89$), **$0.390\pm 0.093\text{ MJ/m}^2$** ($0.25\text{ m}^2$, $k=23$), and **$0.342\pm 0.083\text{ MJ/m}^2$** (`72×36`, $k=23$).

### 5.4 Like-for-Like Comparison with Bulk Plasma Thermal-Quench Loads (Suite R4)

Comparing a single-bin alpha maximum against the whole-wall-averaged bulk thermal fluence ($351.5/811.8 = 0.433\text{ MJ/m}^2$) mixes peak and average quantities. Here we present strictly **like-for-like** comparisons: (a) average vs average, (b) peak vs peak on the **exact same wall bins** using our same-field conductive bulk-TQ proxy (`--bulk_thermal`, ZOW, $\Delta t=20\text{ ns}$, $t_{\rm end}=1.5\text{ ms}$, $N=12{,}000$ for seed 42 and $N=3{,}000\text{--}6{,}000$ for additional seeds/cases), and (c) peak vs peak against a mitigated radiative ITER FW benchmark (Loarte et al. 2007; Lehnen et al. 2015).

| Comparison Basis & Footprint (Seed 42, global $10^{-2}$ unless noted) | Averaging Area | Alpha Fluence [MJ/m²] | Bulk TQ Fluence [MJ/m²] | Ratio $\alpha/\text{Bulk}$ | Combined Peak Increment |
|---|---|---:|---:|---:|---:|
| **Whole-wall average** (seed 42, $N=48\text{k}$) | $811.8\text{ m}^2$ | $0.0102$ | $0.433$ ($W_{\rm th}/A_{\rm tot}$) | **$2.35\%$** | $+2.35\%$ |
| **Whole-wall average** (5-seed mean, global $10^{-2}$) | $811.8\text{ m}^2$ | $0.0116\pm 0.0017$ | $0.433$ ($W_{\rm th}/A_{\rm tot}$) | **$2.68\pm 0.40\%$** | $+2.68\%$ |
| **Whole-wall average** (global $2\times 10^{-2}$, $N=8\text{k}$) | $811.8\text{ m}^2$ | $0.0209$ | $0.433$ ($W_{\rm th}/A_{\rm tot}$) | **$4.83\%$** | $+4.83\%$ |
| **Main-chamber FW average** (seed 42) | $676.3\text{ m}^2$ | $0.0100$ | $0.520$ ($W_{\rm th}/A_{\rm FW}$) | **$1.93\%$** | $+1.93\%$ |
| **Same-bin peak, unmitigated conductive proxy** (`36×18`) | $1.23\text{ m}^2$ | $0.263\pm 0.014$ | $12.33\pm 0.54$ ($k=517$) | **$2.13\%$** | $+2.13\%$ |
| **Same-bin peak, unmitigated conductive proxy** (equal-area) | $1.00\text{ m}^2$ | $0.304\pm 0.018$ | $10.55\pm 0.56$ | **$2.88\%$** | $+0.72\%$ |
| **Same-bin peak, unmitigated conductive proxy** (`72×36`) | $0.31\text{ m}^2$ | $0.496\pm 0.038$ | $19.77\pm 1.36$ ($k=211$) | **$2.51\%$** | $+2.51\%$ |
| **Same-bin peak, unmitigated conductive proxy** (equal-area) | $0.25\text{ m}^2$ | $0.486\pm 0.045$ | $15.67\pm 1.35$ | **$3.11\%$** | $+0.55\%$ |
| **Same-bin peak, unmitigated conductive proxy** (5-seed range, $1.00 / 0.25\text{ m}^2$) | $1.00 / 0.25\text{ m}^2$ | $0.30\text{--}0.41$ / $0.49\text{--}0.67$ | $10.55\text{--}16.37$ / $15.67\text{--}25.72$ | **$2.2\text{--}3.5\%$** / **$2.6\text{--}4.0\%$** | — |
| **Same-bin peak, unmitigated conductive proxy** (global $2\times 10^{-2}$, $1.00 / 0.25\text{ m}^2$) | $1.00 / 0.25\text{ m}^2$ | $0.362$ / $0.561$ | $8.71$ / $13.56$ | **$4.15\%$** / **$4.14\%$** | — |
| **Same-bin peak, unmitigated conductive proxy** (`lown` $10^{-2}$, $N=8\text{k}$, $1.00 / 0.25\text{ m}^2$) | $1.00 / 0.25\text{ m}^2$ | $0.251$ / $0.390$ | $8.71$ / $14.50$ | **$2.88\%$** / **$2.69\%$** | — |
| **Mitigated TQ: 10% residual conductive** (same bins, `r_ne1e21_D`, $1.00 / 0.25\text{ m}^2$) | $1.00 / 0.25\text{ m}^2$ | $0.291\pm 0.041$ / $0.433\pm 0.100$ | $1.06$ / $1.57$ | **$27.6\%$** / **$27.7\%$** | — |
| **Mitigated TQ: 90% radiated FW** ($\mathrm{PF}_{\rm rad}=2.0$ [range $1.5\text{--}2.5$], `r_ne1e21_D`) | $1.00 / 0.25\text{ m}^2$ | $0.291$ / $0.433$ | $0.936$ [$0.702\text{--}1.170$] | **$31.1\%$** / **$46.3\%$** | — |
| **Unmitigated ITER divertor TQ design context** (Loarte 2007; Lehnen 2015) | $\sim 10\text{--}30\text{ m}^2$ | $0.26\text{--}0.58$ (FW peak) | $\sim 10\text{--}20$ (divertor) | **$\sim 1\text{--}6\%$** | — |

**Physical interpretation:**
1. **In an unmitigated conductive TQ**, alpha wall heating is small in both average ($2.3\text{--}4.8\%$) and like-for-like peak ($2.1\text{--}4.2\%$ on identical $0.25\text{--}1.23\text{ m}^2$ bins, Fig. 4 & Fig. 6c), because bulk thermal energy ($351.5\text{ MJ}$) follows the same stochastic magnetic footprint (spatial Pearson correlation $r = 0.68\text{--}0.74$ across bins) with $\sim 40\times$ more energy and comparable peaking factors ($\mathrm{PF}_{72}=51.2$ bulk vs $48.8$ alphas).
2. **In a 90%-radiatively mitigated TQ** (where DMS radiates $90\%$ of $W_{\rm th}$ smoothly across the $676.3\text{ m}^2$ FW with $\mathrm{PF}_{\rm rad}=1.5\text{--}2.5 \implies 0.70\text{--}1.17\text{ MJ/m}^2$ and leaves $\sim 10\%$ conducted), prompt alphas are only weakly attenuated by $10\times$ post-TQ density (`r_ne1e21_D`: $21.15\%$ loss vs $26.73\%$). While alpha hot spots still **do not exceed** the bulk radiative or 10%-conductive peaks on $0.25\text{--}1.00\text{ m}^2$ scales, they contribute a **localized $\sim 28\text{--}46\%$ incremental load** (or up to $\sim 52\text{--}71\%$ of a $\mathrm{PF}_{\rm rad}=2.0$ radiative peak in unmitigated-density / upper-phase-seed realizations) concentrated onto narrow main-chamber FW ribbons.

### 5.5 Full-Orbit Boris vs GC vs ZOW (Suite D, matched `seed=12345`, $t_{\rm end}=1.0\text{ ms}$)

| Case | $N$ | ZOW $f_E$ [%] | GC $f_E$ [%] | Boris $f_E$ [%] | Boris/GC | Boris $\langle\theta_{\rm inc}\rangle$ | GC $\langle\theta_{\rm inc}\rangle$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `axisym 0` | 400 | 0.00 | 0.00 | 0.00 | — | — | — |
| `global 6e-3` | 200 | 8.59 | $6.68\pm 1.54$ | $6.46\pm 1.61$ | **0.967** | $37.4^\circ$ | $20.2^\circ$ |
| `global 1e-2` | 250 | 23.56 | $15.51\pm 2.20$ | $15.03\pm 2.08$ | **0.969** | $27.0^\circ$ (med $20.7^\circ$) | $18.2^\circ$ (med $11.8^\circ$) |
| `global 2e-2` | 200 | 66.82 | $48.39\pm 3.51$ | $49.02\pm 3.52$ | **1.013** | $31.2^\circ$ | $18.2^\circ$ |
| `lown 1e-2` | 200 | 29.20 | $17.49\pm 2.49$ | $17.24\pm 2.56$ | **0.986** | $25.3^\circ$ | $15.6^\circ$ |

(Full $t_{\rm end}=6\text{ ms}$ GC/ZOW ratios across 8 cases in `results_tables.md` span `0.578–0.767`.)

---

## 6. Convergence, Ensemble Variance & Limitations

![Sensitivity, convergence in N and dt, and cylindrical RR benchmark](figures/fig5_sensitivity_convergence.png)

- **Particle count $N$ (global $10^{-2}$, GC, $6\text{ ms}$, seed 42):** $N=500\to 1000\to 2000\to 4000\to 8000\to 12{,}000\to 24{,}000\to 36{,}000\to 48{,}000$ yields $f_{E,\rm loss} = 27.53\pm 2.11 \to 28.84\pm 1.53 \to 27.65\pm 1.06 \to 26.44\pm 0.74 \to 26.38\pm 0.53 \to 26.68\pm 0.44 \to 26.59\pm 0.31 \to 26.72\pm 0.25 \to \mathbf{26.73\pm 0.22\%}$. Peak fluence converges at $1.00\text{ m}^2$ ($0.304\pm 0.018\text{ MJ/m}^2$, $k=379$, $0.0\%$ CV bias) and $0.25\text{ m}^2$ ($0.486\pm 0.045\text{ MJ/m}^2$, $k=137$, $0.0\%$ CV bias) as well as `36×18` and `72×36`, whereas `144×72` ($0.068\text{ m}^2$) remains unconverged ($+61\%$ CV bias) at $N=48{,}000$ (§5.3).
- **GC time step $\Delta t$ (global $10^{-2}$, $t_{\rm end}=3\text{ ms}$, $N=1500$):** $400\text{ ns}\to 21.19\%$ (unconverged, `bal=-1.5e-3`); **$200\text{ ns}\to 29.08\%$** (`bal=+2.0e-4`); $100\text{ ns}\to 29.36\%$; **$50\text{ ns}\to 29.22\%$** (`bal=+4.5e-5`). At the steeper `barrier` tanh edge, $\Delta t=200\text{ ns}$ gave `bal=-2.3e-2`, motivating the reported $\Delta t=50\text{ ns}$ runs (`bal=-2.2e-5` at $10^{-2}$, $-7.4\times 10^{-4}$ at $2\times 10^{-2}$).
- **Boris time step $\Delta t$ (global $10^{-2}$, $0.5\text{ ms}$, $N=100$):** $2\text{ ns}\to 10.55\%$ (unconverged); **$1\text{ ns}\to 5.94\%$** (`bal=1.3e-10`); **$0.5\text{ ns}\to 6.04\%$** (`bal=4.3e-9`).
- **Mode truncation (global $10^{-2}$):** `global_narrow` ($n=1\text{--}3$, 10 modes): $28.37\pm 1.07\%$; `global` ($n=1\text{--}5$, 24 modes): $26.73\pm 0.22\%$; `global_wide` ($n=1\text{--}6$, 35 modes): $34.29\pm 1.16\%$ (comparable to 5-seed phase variance).
- **MHD phase ensemble (5 independent seeds at $10^{-2}$, converged $N=6{,}000\text{--}48{,}000$):** `global`: **$30.39\pm 4.56\%$** ($9.40\pm 1.41\text{ MJ}$, $\bar{u}_{\alpha,\rm all}=0.0116\pm 0.0017\text{ MJ/m}^2$, $u_{\rm peak}^{1.0\,\rm m^2}=0.349\pm 0.048\text{ MJ/m}^2$, $u_{\rm peak}^{0.25\,\rm m^2}=0.577\pm 0.080\text{ MJ/m}^2$, $u_{\rm peak}^{72\times 36}=0.516\pm 0.067\text{ MJ/m}^2$, $\mathrm{PF}_{72}=44.8\pm 4.1$); `lown` (original 5-seed $N=1500\text{--}3000$): $f_{E,\rm loss}=21.91\pm 3.28\%$ ($6.91\pm 1.04\text{ MJ}$; single-bin peaks at $N=1500$ unconverged). Phase realization dominates over converged marker-count noise on $f_{E,\rm loss}$ and $1.0\text{ m}^2$ peak fluence. Earlier exploratory checks with 6 additional `global 1e-2` phase seeds ($N=600\text{--}1000$) also found occasional sticky-phase realizations down to $13.1\%$ (combined 11-seed mean $\sim 31\text{--}32\%$, range $13\text{--}39\%$).
- **Key limitations:** (1) Synthetic divergence-free TQ fields (not self-consistent 3D JOREK/NIMROD MHD snapshots) — field topology (`core` vs `barrier` vs `global`) drives the largest uncertainty ($0\text{--}55\%$); (2) no self-consistent alpha-driven TAE/wave-particle transport; (3) smooth axisymmetric 2D wall contour (no 3D blanket-module castellation, leading edges, or port recesses, which can locally raise $\mathrm{PF}$); (4) no bound-electron stopping in partially ionized Ne/Ar mitigation plumes; (5) fixed `q` profile during the TQ (no current-profile flattening spike); (6) guiding-center spatial footprints cannot physically resolve sub-$2\rho_\alpha$ ($\lesssim 10\text{ cm}$) features, and `144×72` / low-$N$ Suite B–C single-bin peaks remain unconverged; (7) the same-field `--bulk_thermal` proxy models collisionless field-line streaming without ambipolar sheaths, SOL spreading, or radiation transport; (8) modest `N=200–250` in full-orbit Boris checks (sufficient for `±2–3.5 pp` $f_{E,\rm loss}$ agreement, not for Boris `u_peak`).

---

## 7. Reproduction Command

From the submission directory:
```bash
bash reproduce.sh
```
This rebuilds `iter_eq.bin`, compiles `alpha_tq.cpp` (`g++ -O3 -march=native -fopenmp -std=c++17`), runs the built-in verification suite (`--test_limits`) on `global` and `core`, executes `run_suite.py` (which also invokes `run_revision_suite.py`, resume-safe on 2 CPU cores via `OMP_NUM_THREADS=2`), and runs `analyze.py` (importing `footprint_analysis.py`) to regenerate `results_tables.json`, `results_tables.md`, and all 6 figures in `figures/`. To regenerate all tables and figures from the saved data in `<20 s`:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 analyze.py
```
