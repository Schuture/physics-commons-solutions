# PC-000545: Bulk Equilibrium, Slit-Confinement, and Incomplete Relaxation Contributions to Long Screening Lengths in Concentrated Electrolytes

## Executive Summary & Claims (Within Stated Model Scope)

We analyze the long exponential decay lengths $\lambda_{\text{app}}$ reported in direct surface-force measurements of concentrated electrolytes and neat ionic liquids across three candidate physical mechanisms—**(1) bulk equilibrium charge/density correlations**, **(2) equilibrium surface and slit-confinement effects**, and **(3) incomplete dynamical relaxation and salt trapping during force measurements**—using analytical and converged numerical statistical mechanics (MSA, OZ+HNC with numerical Cauchy Argument-Principle pole counting, 3D Ewald Metropolis MC), inhomogeneous classical DFT (White-Bear FMT + MSAc) cross-checked by 3D slab-Ewald (EW3DC) Grand-Canonical and Canonical Monte Carlo, and coupled cantilever/squeeze-film dynamical models parameterized to the 2026 PNAS experiments of Cross et al. (`PMC12912969`), Smith et al. (2016), and Tilger et al. (`arXiv:2603.08326v2`).

### Scoped Claims

1. **Bulk Equilibrium Pole Counts & Concentrated-Regime Ceiling (Primitive Models, MSA/HNC/MC):**
   - Across **80/80** studied state points spanning symmetric 1:1 RPM ($\Gamma = \ell_B/a \in \{1.68, 3.5, 5.0, 8.0\}$, $a/\lambda_D \in [0.3, 7.0]$, packing fraction $\eta \le 0.43$; 46 points), size-asymmetric 1:1 PM ($a_+/a_- \in \{1.0, 1.5, 2.0\}$; 21 points), and 3:1 $\text{LaCl}_3$-like multivalent PM ($\Gamma \in \{1.8, 2.5\}$, $a/\lambda_D \in [0.5, 3.5]$; 13 points), numerical **Cauchy Argument-Principle** contour integration gives winding number $|W_{\text{below}}| < 3 \times 10^{-16}$ in the searched rectangle $[-20, 20] \times [10^{-4}, 0.92\,\kappa_{\Re,1}]$, finding **no MSA or HNC bulk equilibrium pole decaying more slowly than the leading pole** in that region.
   - **Regime dependence of the decay-length bound:** At dilute and moderate concentrations ($a/\lambda_D \le 1.0$, where $\lambda_D \ge a$), the leading bulk decay length naturally exceeds $1\,a$: in `data/part1_bulk_oz_poles.json`, symmetric 1:1 RPM reaches $\lambda_{qq}^{\text{HNC}}/a = 3.53$ ($3.526$ at $\Gamma = 5.0$, $3.391$ at $\Gamma = 3.5$, $3.294$ at $\Gamma = 1.68$) and $\lambda_{qq}^{\text{MSA}}/a = 3.27$ ($3.268$) at $a/\lambda_D = 0.3$ (with $\lambda_{nn}^{\text{HNC}}/a$ up to $1.56$), reaches $\lambda_{qq}^{\text{HNC}}/a = 1.12$ ($1.122$) at $\Gamma = 8.0, a/\lambda_D = 1.0$, and 3:1 multivalent HNC reaches $1.73\,a$ ($1.734$) at $\Gamma = 1.8, a/\lambda_D = 0.5$ and $1.16\,a$ ($1.155$) at $\Gamma = 2.5, a/\lambda_D = 1.0$. The ~1-diameter ceiling applies specifically to the **concentrated oscillatory regime ($a/\lambda_D \ge 2.5$, up to $a/\lambda_D = 7.0$ and $\eta \le 0.43$; 45/80 state points; the same numerical bounds also hold across all 67 points with $a/\lambda_D \ge 1.3$)**: there, bulk equilibrium correlations obey normal underscreening $\lambda_{\text{bulk}}/\lambda_D \sim (a/\lambda_D)^\nu$ with $\nu_{\text{MSA}} \in [1.53, 1.58]$ and $\nu_{\text{HNC}} \in [1.56, 1.71]$, and satisfy **$\lambda_{\text{bulk}}^{\text{HNC}} \le 1.03\,a$** (max $1.0275\,a$ in charge at $\Gamma=5.0, a/\lambda_D=7.0$; max $1.0260\,a$ in density at $\Gamma=3.5, a/\lambda_D=6.0$) and **$\lambda_{qq}^{\text{MSA}} \le 1.08\,a$** (max $1.0760\,a$ at $a/\lambda_D=7.0$). Size asymmetry $a_+/a_- = 1 \to 2$ *decreases* $\lambda_{\text{bulk}}/a$ slightly (max $0.692\,a$ at $a_+/a_-=2.0$) rather than creating anomalous modes, and 3:1 HNC over $a/\lambda_D \in [2.5, 3.5]$ remains $\le 0.706\,a$. Converged 3D Ewald Metropolis MC ($N = 512, 1024, 2048$ at $\Gamma = 4.0, a/\lambda_D = 3.5$) gives $\lambda_{\text{bulk}}^{\text{MC}}/a = 0.722 \pm 0.013$ ($N=512$), $0.730 \pm 0.014$ ($N=1024$), and $0.756 \pm 0.013$ ($N=2048$) with Stillinger-Lovett 2nd-moment ratio $SL_2(0) = 0.99$–$1.01$.
   - Mapping to physical ion diameters, bulk equilibrium Primitive-Model lengths are comparable in scale to Cross et al.'s (PNAS 2026) quasi-static ionic-liquid screening lengths ($\lambda_{\text{bulk}} \approx 0.53$–$0.75\text{ nm}$ for $a = 0.65$–$0.75\text{ nm}$ vs. measured $0.50\pm 0.05$ and $0.75\pm 0.05\text{ nm}$), but represent **$<10\%$** of the $5$–$12\text{ nm}$ anomalous SFA/SFB decay lengths (and $<6\%$ of Tilger et al.'s $5.5\text{ nm}$ repulsion in $1\text{ m}$ aqueous $\text{LaCl}_3$, where concentrated 3:1 HNC at $a/\lambda_D \in [2.5, 3.5]$ gives $\lambda_{\text{bulk}} \approx 0.16$–$0.32\text{ nm}$ for $a = 0.284$–$0.45\text{ nm}$).

2. **Forensic Audit of Baker et al. (`arXiv:2408.15685`) Prony-BIC "Anomalous Bulk Modes":**
   - Direct inspection of `arXiv:2408.15685` SI Eqs. (S6)–(S9), Steps 2–3, Fig. 1c, Fig. 2, and Figs. S71–S76 identifies **three quantitative failure mechanisms** in the Prony-BIC extraction of $30$–$80\,\text{\AA}$ bulk modes:
     1. **Omitted $1/\Delta r$ discretization factor inferred in `arXiv:2408.15685` SI Eqs. (S6)–(S9):** From Fig. 1c ($f_{\text{Nyq}} = \frac{1}{2\Delta r} = 5.0\,\text{\AA}^{-1}$) and Fig. 2a, the radial bin spacing is $\Delta r = 0.10\,\text{\AA}$, yet SI Eq. (S7) and Steps 2–3 identify polynomial roots as $e^{\gamma_n}$ rather than $e^{\gamma_n \Delta r}$ and omit dividing $\ln(z_n)$ by $\Delta r$. Four internal signatures are consistent with this exact $10\times$ scaling error: (i) all Prony frequencies $\kappa_n^\Im$ in Figs. 2b, S71h, S72c, S73c terminate strictly at $\pm\pi \approx \pm 3.1416$ (radians/sample) instead of $\pi/\Delta r = 31.416\,\text{\AA}^{-1}$; (ii) the dominant 7 M LiCl peak in Fig. 2b sits at $\kappa_\Im \approx \pm 0.17$, matching $0.10 \times (2\pi \times 0.27\,\text{\AA}^{-1}) = 1.70\,\text{\AA}^{-1}$ from their own FFT in Fig. 1c; (iii) the dominant 7 M LiCl decay length in Fig. 2b sits at $\lambda_s \approx 34\,\text{\AA}$, matching $10\times$ their own Table S2 conventional value $3.38 \pm 0.39\,\text{\AA}$; (iv) applying literal SI Eqs. (S7)–(S9) without $/ \Delta r$ to our Argument-Principle-certified short-range HNC ($\lambda_{\text{true}} = 1.97\,\text{\AA}$), converged 3D Ewald MC ($\lambda_{\text{true}} = 2.17$–$2.27\,\text{\AA}$), and a Baker-shaped 7 M LiCl short-range control ($\lambda_{\text{true}} = 3.38\,\text{\AA}$, zero anomalous poles) produces $17$–$22$ apparent modes $>10\,\text{\AA}$ up to $41$–$116\,\text{\AA}$ with $|\kappa_\Im| \le \pi$, whereas restoring $/ \Delta r$ leaves **0 modes $>10\,\text{\AA}$** on all converged datasets (certified HNC, Baker-shaped control, and converged MC runs `N512_high`, `N1024`, `N2048`; the low-statistics noisy `N512_low` 1,500-sweep run still exhibits 1 Prony noise pole at $18.7\,\text{\AA}$, versus 0 for SVD Matrix Pencil).
     2. **Canonical $NVT$ finite-size offset (even WITH correct $1/\Delta r$):** Standard `InterRDF` normalization in an $NVT$ box of $N_{\text{pair}}$ ion pairs yields $g_{qq}^{NVT}(r) \to -2/N_{\text{pair}} \implies r\,g_{qq}^{NVT}(r) \to -2r/N_{\text{pair}}$. Adding this exact offset to noiseless HNC ($\lambda_{\text{true}} = 1.97\,\text{\AA}$) generates a spurious zero-frequency Yukawa mode whose decay length decreases monotonically with $N_{\text{pair}}$ ($\lambda = 133.0, 91.2, 66.6, 45.6\,\text{\AA}$ for $N_{\text{pair}} = 150, 300, 525, 1000$)—mirroring the concentration-decreasing Yukawa trend reported in Baker et al. Fig. 3.
     3. **High-order Prony noise-pole instability (even WITH correct $1/\Delta r$ and zero NVT offset):** Sweeping order $p$ toward $M/2$ (as in Baker's $p = 2\dots 200$ sweep on $M \approx 230$ points) at MD noise $\sigma = 0.01\,\text{\AA}$ produces a $90\%$ false-positive rate ($\lambda_{\max}^{\text{med}} = 17.4\,\text{\AA}$) at $p/M = 0.31$ and $100\%$ ($\lambda_{\max}^{\text{med}} = 107$–$288\,\text{\AA}$) at $p/M = 0.39$–$0.45$, whereas SVD-regularized Matrix Pencil recovers $\lambda_{\text{true}}$ with **0% false positives** across all synthetic and 3D MC datasets.

3. **Equilibrium Surface & Confinement Bounds vs. Incomplete Lateral Exchange (cDFT + 3D EW3DC Slit MC):**
   - **Grand-canonical equilibrium slits** between uniformly charged hard walls ($\sigma \in \{-0.15, -0.20, -0.35\}\,e/a^2$, $\Gamma \in \{4, 6\}$, $a/\lambda_D \in \{3.5, 5.0\}$) yield asymptotic disjoining-pressure decay lengths matching the bulk MSA pole: $\lambda_{\text{slit}}^{\text{GC}}/\lambda_{\text{bulk}} = 0.9992$–$0.9999$ in converged 1D White-Bear FMT + MSAc cDFT (grid-converged $O(\Delta z^2)$ down to $\Delta z = 0.00625\,a$). Full 3D EW3DC slab-Ewald GCMC ($L_{xy} = 10, 14.14, 20\,a$) matches cDFT surface density $N/A$ to $0.4\%$ and gives $\beta\Pi_{\text{GC}}^{\text{MC}}(8a) = -0.026 \pm 0.076$ (zero anomalous repulsion within statistical error).
   - **Confinement-suppressed perpendicular dielectric permittivity $\varepsilon_\perp(D)$** (Fumagalli interfacial dead-layer model, $h_i = 0.75$–$0.80\text{ nm}, \varepsilon_i = 2.1$–$2.5$): produces **0%** shift in asymptotic decay length within a 3-layer dead-layer slab, and even under the extreme upper bound of applying $\varepsilon_\perp(D)$ uniformly across the entire slit, shifts the apparent MSA decay length over $D \in [6, 20]\text{ nm}$ by only **$+4\%$ (neat IL: $0.957 \to 0.993\text{ nm}$)** to **$+17\%$–$19\%$ (2–5 M NaCl: $0.181 \to 0.215\text{ nm}$, $0.247 \to 0.288\text{ nm}$)**.
   - **Incomplete lateral salt exchange (canonical / partially trapped excess — pressures reported, apparent decay length withdrawn):** Retaining **$5\%$–$30\%$** of the salt expelled between a stated reference separation $D_0 = 14a$ and $D \in [4, 13]a$ (at $\Gamma = 4.0, a/\lambda_D = 3.5, \sigma = -0.15\,e/a^2$) replaces the tiny oscillatory GC disjoining pressures ($\beta\Pi_{\text{GC}} = +1.30\times 10^{-3}$ at $D=5a$, $+4.23\times 10^{-5}$ at $8a$, $+3.15\times 10^{-6}$ at $10a$, $+1.06\times 10^{-7}$ at $12a$) with a **purely monotonic, positive osmotic repulsion** that remains repulsive on short-time retraction: for $5\%$ ($15\%$, $30\%$) retention from $D_0 = 14a$, converged cDFT gives $\beta\Pi_{\text{trap}} = +0.0763$ ($+0.2470$, $+0.5638$) at $D = 5a$, $+0.0280$ ($+0.0869$, $+0.1839$) at $D = 8a$, $+0.0145$ ($+0.0442$, $+0.0911$) at $D = 10a$, and $+0.00590$ ($+0.0179$, $+0.0362$) at $D = 12a$. Full 3D EW3DC canonical MC directly checks this pressure jump at matched trapped ion counts relative to $D_0 = 14a$ ($N_{\text{tot}}/A = 1.620$ at $D=5a$, $20.4\%$ trapped vs. GC MC; $N_{\text{tot}}/A = 2.240$ at $D=8a$, $21.7\%$ trapped vs. GC MC): at $D = 5a$, trapping raises $\beta\Pi^{\text{MC}}$ from $-0.040 \pm 0.062$ (GC) to $+0.337 \pm 0.066$ ($>5\sigma$ repulsion, within $0.4\sigma$ of matched canonical cDFT $+0.3644$), and at $D = 8a$ gives $+0.090 \pm 0.074$ (within $0.7\sigma$ of matched canonical cDFT $+0.1428$). **We withdraw our earlier trapped-salt exponential decay length and assign no intrinsic length scale to $\Pi_{\text{trap}}(D)$:** as demonstrated in Section 2.3, $\beta\Pi_{\text{trap}}(D)$ is an algebraic, non-exponential osmotic compression curve governed to leading order by the electrostatics-free geometric factor $(D_0 - D)/(D - 1)$ (matching $\beta\Pi_{\text{geom,lin}}(D) = f_{\text{trap}}\rho_b(\partial(\beta P)/\partial\rho)_{\rho_b}(D_0 - D)/(D - 1)$ to within $1.1\%$–$2.7\%$ at $5\%$ retention across $D = 5a$–$12a$). Consequently, log-linear fits depend strongly on the arbitrary onset $D_0$ ($2.85a, 4.24a, 5.50a$ for $D_0 = 14a, 20a, 60a$ at $5\%$ over $[5a, 12a]$) and fit window ($2.03a$ over $[9a, 13a]$ at $D_0 = 14a$), and already yield $2.88a$ for $(D_0 - D)/(D - 1)$ alone or $2.93a$ for neutral hard-sphere cDFT ($\Gamma = 0, \sigma = 0$). Static 1D trapped-salt calculations therefore demonstrate retraction-repulsive osmotic pressure magnitude at a stated $(D_0, f_{\text{trap}})$, but do **not** yield an intrinsic decay length or account for the $6$–$11\text{ nm}$ SFA/SFB tails.

4. **Incomplete Relaxation in SFA/dSFA vs. Slow Interfacial Structuring in CP-AFM:**
   - **Stepwise SFA (`[C2mim][NTf2]`, $R = 15\text{ mm}, \eta = 37\text{ mPa}\cdot\text{s}, K = 200\text{ N/m}$, Cross et al. Fig. 1):** With hydrodynamic no-slip thickness $b = 5\text{ nm}$, the bare hydrodynamic cantilever relaxation time $\tau_{\text{cant}}(D) = \frac{6\pi\eta R^2}{K(D-b)}$ reaches **$52\text{ s}$ ($D=20\text{ nm}$), $78\text{ s}$ ($15\text{ nm}$), and $157\text{ s}$ ($10\text{ nm}$; or $78.5\text{ s}$ at bare $D_{\text{eff}} = 10\text{ nm}, b=0$)**—vastly exceeding conventional dwell times ($\tau_{\text{dwell}} \le 10\text{ s}$, and $\tau_{\text{cant}} \approx 107\text{ s}$ at $D_{\text{eff}}=10\text{ nm}$ for Smith & Perkin 2016's neat IL SFB). Coupling the cantilever to a purely short-range $\lambda_{\text{eq}} = 0.75\text{ nm}$ force produces apparent exponential tails shrinking monotonically from $>20$–$44\text{ nm}$ to $0.65\text{ nm}$ across two decades of travel time $\tau = 1/v \in [2, 200]\text{ s/nm}$. However, our retraction test shows pure Newtonian drag reverses sign on separation ($F_{\text{app}} = +0.066$ vs. $F_{\text{ret}} = -0.109\text{ mN/m}$ at $D=20\text{ nm}$), showing within this model that Cross et al. Fig. 1's repulsive reversibility at large $D$ requires an additional positive slowly-relaxing stress (e.g., trapped-layer osmotic or structural-aging stress) rather than instantaneous Newtonian drag alone.
   - **Continuous dSFA far-field Newtonian subtraction (`[C4mim][PF6]`, $R = 3.3\text{ mm}, \eta = 157\text{ mPa}\cdot\text{s}$, Cross et al. Fig. 2B):** We compare two non-equilibrium subtraction models against Cross et al.'s post-subtraction lengths ($4.0\pm 0.5\text{ nm}$ at $3.0\text{ nm/s}$, $2.5\pm 0.5\text{ nm}$ at $0.6\text{ nm/s}$, $0.50\pm 0.05\text{ nm}$ at $0.015\text{ nm/s}$):
     - Our **confinement-viscosity lubrication model** ($\alpha_c = 2.5, \ell_c = 2.0\text{ nm}$, Table 3A) produces only **$\lambda_{\text{app}} = 0.90\text{ nm}$ ($v = 3.0\text{ nm/s}$)** and **$0.75\text{ nm}$ ($0.6\text{ nm/s}$)** (rising only to $1.04$ and $0.87\text{ nm}$ even at $\alpha_c = 10$), far shorter than the reported $4.0\pm 0.5$ and $2.5\pm 0.5\text{ nm}$.
     - A **Reynolds-subtraction residual model** with an **assumed** confined no-slip plane shift $\delta b$ (leaving $\frac{6\pi\eta_0 R v\,\delta b}{(D-b)^2}$ above the $0.03\text{ mN/m}$ detection floor) yields **$\lambda_{\text{app}} = 4.65\text{ nm}$ ($3.0\text{ nm/s}$)**—**outside** the reported $4.0 \pm 0.5\text{ nm}$—and **$2.07\text{ nm}$ ($0.6\text{ nm/s}$)** at $\delta b = 0.5\text{ nm}$, dropping below $0.03\text{ mN/m}$ at $0.015\text{ nm/s}$ (leaving $\lambda_{\text{eq}} = 0.50\text{ nm}$). Crucially, the result depends strongly on both the assumed shift and the detection-floor cutoff: varying $\delta b$ from **$0.25$ to $1.0\text{ nm}$** sweeps $\lambda_{\text{app}}$ over **$3.25$–$6.69\text{ nm}$** at $3.0\text{ nm/s}$ and **$1.54$–$2.85\text{ nm}$** at $0.6\text{ nm/s}$ (Table 3A-bis; $3.29$–$6.71$ and $1.57$–$2.86\text{ nm}$ on a fine $\Delta D = 0.02\text{ nm}$ grid), and varying $F_{\min}$ across $0.05$–$0.01\text{ mN/m}$ at $\delta b = 0.5\text{ nm}$ shifts $\lambda_{\text{app}}(3.0\text{ nm/s})$ from $3.75$ to $7.37\text{ nm}$. Even on the fine $\Delta D = 0.02\text{ nm}$ grid, only a narrow sliver ($\delta b \in [0.437, 0.464]\text{ nm}$) clips the opposite outer edges of both reported bands ($4.35$–$4.49\text{ nm}$ vs. $4.0\pm 0.5$ and $2.00$–$2.05\text{ nm}$ vs. $2.5\pm 0.5\text{ nm}$), because the constant-$\delta b$ model predicts $\lambda(3.0)/\lambda(0.6) \approx 2.1$–$2.4$ vs. $1.6$ for the reported central values. Thus, while a sub-nanometer no-slip shift can generate multi-nanometer velocity-dependent residuals of the same order of magnitude, this shift-dependent model does **not** quantitatively reproduce Cross et al. Fig. 2B and does not support a fixed percentage attribution.
   - **Kinetic-regime separation (Cross 2026 vs. Tilger 2026):** Our unified dimensionless timescale map across all 5 geometries shows that viscous/cantilever lag ($\tau_{\text{cant}} \sim 6$–$107\text{ s}$, $\partial\lambda_{\text{app}}/\partial v > 0$) is prominent in mm-to-cm SFA/SFB in viscous ILs, whereas Tilger et al.'s aqueous $\text{LaCl}_3$ CP-AFM ($R = 8.5\,\mu\text{m}, \eta = 1.6\text{ mPa}\cdot\text{s}$) has $\tau_{\text{cant}} = 2.7\times 10^{-4}\text{ s}$ and $\tau_{\text{lat}}^{\text{bulk}} = 3.4\times 10^{-4}\text{ s}$ (five orders of magnitude too fast for drainage lag), while its peak squeeze shear rate drops $6.7\times$ from $\dot{\gamma}_{\max} = 1070\text{ s}^{-1}$ ($v = 200\text{ nm/s}$) to $161\text{ s}^{-1}$ ($30\text{ nm/s}$)—placing it in the opposite kinetic quadrant ($\partial\lambda_{\text{app}}/\partial v < 0, \partial\lambda_{\text{app}}/\partial t_{\text{eq}} > 0$) governed by slow confinement-dependent interfacial structuring/chemistry rather than bulk equilibrium screening or squeeze-film drag.

### Summary Comparison of Model Scales Across Experimental Regimes

| Experimental Regime | Measured $\lambda_{\exp}$ | Bulk Equilibrium ($\lambda_{\text{bulk}}$, Part 1) | Equilibrium Surface / $\varepsilon_\perp(D)$ (Part 2) | Incomplete Relaxation / Trapping / Interfacial Kinetics (Parts 2–3) |
|---|---|---|---|---|
| **Cross et al. (2026) ultra-slow IL** (`[C4mim][PF6]`, `[C2mim][NTf2]`, $v=9$–$15\text{ pm/s}$) | $0.50$–$0.75\text{ nm}$ | **Comparable ($0.53$–$0.75\text{ nm}$ for $a=0.65$–$0.75\text{ nm}$)** | $+0\%$ (GC) to $+4\%$ ($\varepsilon_\perp$) | $<0.05\text{ nm}$ (relaxed: $\tau_{\text{dwell}} \sim \tau_{\text{cant}}$) |
| **Cross et al. (2026) fast dSFA** (`[C4mim][PF6]`, $v=0.6$–$3.0\text{ nm/s}$, after Newt. sub.) | $2.5\pm 0.5$, $4.0\pm 0.5\text{ nm}$ | $0.50$–$0.55\text{ nm}$ | $\le +4\%$ | **Model-dependent (no quantitative attribution):** confinement-viscosity model gives only **$0.90$ and $0.75\text{ nm}$**; Reynolds-subtraction residual depends on assumed shift $\delta b$ (**$4.65$ and $2.07\text{ nm}$** at $\delta b=0.5\text{ nm}$, outside $4.0\pm 0.5\text{ nm}$; **$3.25$–$6.69$ and $1.54$–$2.85\text{ nm}$** for $\delta b=0.25$–$1.0\text{ nm}$). Exact origin of the residual remains open. |
| **Cross et al. (2026) fast SFA / Smith (2016) SFB neat IL** ($v \sim 0.1$–$0.3\text{ nm/s}$) | $6.8$–$11.5\text{ nm}$ | $0.55$–$0.75\text{ nm}$ ($6$–$10\%$) | $\le +4\%$ | **Remaining $\sim 6$–$11\text{ nm}$ ($>85\%$ in PM scope):** cantilever/viscous drainage lag ($\tau_{\text{cant}} = 52$–$157\text{ s} \gg \tau_{\text{dwell}}$ for $K=200\text{ N/m}, b=5\text{ nm}$); pure Newtonian drag reverses sign on retraction, so repulsive reversibility requires an additional positive slowly-relaxing stress (e.g., osmotic or structural-aging stress; microscopic origin and decay length remain open—static trapped-salt slit pressures have no intrinsic decay length) |
| **Smith et al. (2016) SFB 2 M NaCl(aq)** ($R = 10\text{ mm}, \eta = 1.2\text{ mPa}\cdot\text{s}$) | $1.1\text{ nm}$ | $0.20$–$0.30\text{ nm}$ ($18$–$27\%$) | $+0$ to $+19\%$ ($\le 0.36\text{ nm}$) | Hydrodynamically well-relaxed ($\tau_{\text{cant}} = 1.5\text{ s}$); origin of the $\sim 0.7\text{ nm}$ residual above Primitive-Model bulk + $\varepsilon_\perp(D)$ bounds (non-primitive aqueous/surface effects or slow interfacial kinetics) remains open |
| **Tilger et al. (Sep 2026) CP-AFM 1 m $\text{LaCl}_3$(aq)** ($R = 8.5\,\mu\text{m}, t = 48\text{ h}$) | $5.5\text{ nm}$ | $0.16$–$0.32\text{ nm}$ ($3$–$6\%$, 3:1 HNC at $a/\lambda_D \ge 2.5$) | $0\%$ in primitive GC slit | Hydrodynamic drag negligible ($\tau_{\text{cant}} = 2.7\times 10^{-4}\text{ s}$); $>90\%$ is slow (48 h), $R$-thresholded ($2.1 \to 8.5\,\mu\text{m}$), shear-sensitive ($\dot{\gamma}_{\max} = 1070 \to 161\text{ s}^{-1}$) interfacial structuring (microscopic origin open) |

---

## Part 1: Bulk Equilibrium Screening Ceiling & Cauchy Argument-Principle Certification

### 1.1 Models & Methods (`part1_bulk_oz_poles.py`, `mc_rpm_ewald.cpp`)

We solve the Primitive Model of hard-sphere ions (diameters $a_\alpha$, valences $z_\alpha$, number densities $\rho_\alpha$, $\sum_\alpha \rho_\alpha z_\alpha = 0$, Bjerrum length $\ell_B = e^2/(4\pi\varepsilon_0\varepsilon_r k_B T)$, reference mean diameter $a = 1$, reduced coupling $\Gamma = \ell_B/a$, inverse Debye length $\kappa_D = \sqrt{4\pi\ell_B\sum_\alpha \rho_\alpha z_\alpha^2}$) by three independent methods:

1. **Exact analytical MSA (Waisman-Lebowitz)** for symmetric 1:1 RPM: $2\Gamma_{\text{MSA}} = \sqrt{1 + 2\kappa_D} - 1$, $B = \Gamma_{\text{MSA}}/(1+\Gamma_{\text{MSA}})$, yielding the exact entire dispersion function $f_{\text{MSA}}(k) = k^2[1 - \rho\hat{c}_{qq}^{\text{MSA}}(k)]$.
2. **Converged Multicomponent OZ + HNC** using Ng's exact error-function electrostatic split ($\alpha_{\text{Ng}} = 1.0/a$), Type-I discrete sine transforms on exact power-of-2 domains $R_{\max} \in \{32, 64, 128\}a$, $N_r \in \{4096, 8192, 16384, 32768\}$, and Anderson acceleration converged to residual $<10^{-13}$.
3. **Analytic Continuation & Cauchy Argument Principle Certification:** Because $c_{\alpha\beta}^s(r) = c_{\alpha\beta}(r) + z_\alpha z_\beta \ell_B\,\text{erf}(\alpha_{\text{Ng}} r)/r = O(e^{-2\kappa_{\Re,1} r}/r^2)$ decays twice as fast as $h_{\alpha\beta}(r)$, the exact dispersion function $f(k) = k^2 \det[\mathbf{I} - \mathbf{R}\hat{\mathbf{C}}(k)]$ is analytic throughout the strip $|\text{Im}(k)| < 2\kappa_{\Re,1}$. Evaluating the counterclockwise contour winding number
   $$W(\mathcal{C}) = \frac{1}{2\pi}\Delta_{\mathcal{C}} \arg f(k)$$
   around $[-20, 20] \times [10^{-4}, 0.92\,\kappa_{\Re,1}]$ numerically counts poles with decay length $\lambda > 1/(0.92\,\kappa_{\Re,1})$ inside that rectangle ($W_{\text{below}} = 0$ indicates zero poles in the searched strip within the closure).
4. **3D Ewald Metropolis Monte Carlo (`mc_rpm_ewald.cpp`):** Independently simulates 1:1 RPM at $\Gamma = 4.0, a/\lambda_D = 3.5$ ($\rho^* = 0.243705$) across $N = 512$ ($L=12.81a$), $N = 1024$ ($L=16.14a$), and $N = 2048$ ($L=20.33a$) using separable `TrigTable` complex exponentials (verified bit-for-bit identical in energy to direct trig evaluation), single-ion displacements plus charge-swap moves, measuring $g_{++}, g_{--}, g_{+-}, g_{qq}(r) = g_{++} + g_{--} - 2g_{+-}$ with 10-block standard errors, and $S_{qq}(k)$ for direct Stillinger-Lovett 2nd-moment verification.

### 1.2 Convergence Tables (Part 1)

#### Table 1A: HNC Grid & Domain Convergence ($\Gamma = 5.0, a/\lambda_D = 4.0, \rho^* = 0.25465$; relied on $R_{\max}=64, N=16384$, validated beyond at $R_{\max}=128, N=32768$ and $R_{\max}=64, N=32768$)

| $R_{\max}/a$ | $N_r$ | $\Delta r / a$ | Residual | $SL_2(k\to 0)$ | $\lambda_{qq}/a$ | $\kappa_{\Im} a$ | $W_{\text{below}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 32 | 4096 | 0.00781 | $<10^{-13}$ | 0.99999677 | 0.70887438 | 3.03848014 | $+1.92\times 10^{-16}$ |
| 32 | 8192 | 0.00391 | $<10^{-13}$ | 0.99999673 | 0.71104655 | 3.03557925 | $-1.17\times 10^{-16}$ |
| 32 | 16384 | 0.00195 | $<10^{-13}$ | 0.99999672 | 0.71213710 | 3.03413309 | $-3.05\times 10^{-16}$ |
| 64 | 4096 | 0.01562 | $<10^{-13}$ | 0.99999980 | 0.70456537 | 3.04431705 | $-7.73\times 10^{-17}$ |
| 64 | 8192 | 0.00781 | $<10^{-13}$ | 0.99999980 | 0.70887438 | 3.03848014 | $+7.95\times 10^{-17}$ |
| **64 (relied)** | **16384** | **0.00391** | $<10^{-13}$ | **0.99999980** | **0.71104655** | **3.03557925** | **$-9.50\times 10^{-17}$** |
| **64 (beyond)** | **32768** | **0.00195** | $<10^{-13}$ | **0.99999980** | **0.71213710** | **3.03413309** | **$-1.83\times 10^{-16}$** |
| 128 | 16384 | 0.00781 | $<10^{-13}$ | 0.99999998 | 0.70887438 | 3.03848014 | $+8.83\times 10^{-18}$ |
| **128 (beyond)** | **32768** | **0.00391** | $<10^{-13}$ | **0.99999998** | **0.71104655** | **3.03557925** | **$-1.55\times 10^{-17}$** |

At fixed $\Delta r$, $R_{\max} = 32, 64, 128$ agree to **all 8 digits** (zero truncation error); as $\Delta r$ halves, the $O(\Delta r)$ hard-core step error decreases monotonically by factor $1.992$, giving Richardson-extrapolated $\lambda_{qq}/a = 0.71323$ (within $0.3\%$ of our relied $N=16384$ grid).

#### Table 1B: 3D Ewald Bulk MC System-Size & Sweep Convergence ($\Gamma = 4.0, a/\lambda_D = 3.5$; relied on $N=1024$, validated beyond at $N=2048$)

| Run | $N_{\text{ions}}$ | $L/a$ | Prod. sweeps | $\beta U / N$ | $SL_2(k\to 0)$ | $\lambda_{\text{fit}}/a$ (damped cos) | $\kappa_\Im a$ | MP-SVD $\lambda/a$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `mc_bulk_N512_low` | 512 | 12.81 | 1,500 | $-1.9761$ | 1.062 | $0.7668 \pm 0.0216$ | $2.975 \pm 0.035$ | 0.757 |
| `mc_bulk_N512_high` | 512 | 12.81 | 10,000 | $-1.9685$ | 0.988 | $0.7219 \pm 0.0125$ | $2.887 \pm 0.020$ | 0.720 |
| **`mc_bulk_N1024` (relied)** | **1024** | **16.14** | **6,000** | **$-1.9633$** | **1.013** | **$0.7302 \pm 0.0140$** | **$2.897 \pm 0.021$** | **0.735** |
| **`mc_bulk_N2048` (beyond)** | **2048** | **20.33** | **2,500** | **$-1.9693$** | **0.991** | **$0.7564 \pm 0.0130$** | **$2.932 \pm 0.018$** | **0.746** |
| Exact HNC (reference) | $\infty$ | $\infty$ | — | — | 1.000000 | $0.6553$ | $2.873$ | 0.655 |
| Exact MSA (reference) | $\infty$ | $\infty$ | — | — | 1.000000 | $0.7027$ | $2.730$ | 0.703 |

### 1.3 Bulk Equilibrium Screening Lengths Across Symmetric, Size-Asymmetric, and 3:1 Multivalent Primitive Models

Selected points from the full 80-point scan (`data/part1_bulk_oz_poles.json`; **80/80** satisfy $|W_{\text{below}}| < 3\times 10^{-16}$), showing both the **dilute/moderate regime** ($a/\lambda_D \le 1.0$, where $\lambda_D \ge a$ and $\lambda_{\text{bulk}}/a > 1$) and the **concentrated oscillatory regime** ($a/\lambda_D \ge 2.5$):

| Model | $\Gamma$ | $a/\lambda_D$ | $\eta$ | $\lambda_{qq}^{\text{MSA}}/a$ | $\lambda_{qq}^{\text{HNC}}/a$ | $\lambda_{qq}^{\text{HNC}}/\lambda_D$ | $\kappa_\Im^{\text{HNC}} a$ | $\lambda_{nn}^{\text{HNC}}/a$ | $W_{\text{below}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1:1 RPM (dilute) | 1.68 | 0.3 | 0.002 | 3.2684 | 3.2938 | 0.99 | 0.000 | 1.3653 | $+9.2\times 10^{-17}$ |
| 1:1 RPM (dilute) | 5.00 | 0.3 | 0.001 | 3.2684 | 3.5259 | 1.06 | 0.000 | 1.5596 | $-3.8\times 10^{-17}$ |
| 1:1 RPM (mod.) | 1.68 | 1.0 | 0.025 | 0.7852 | 0.8090 | 0.81 | 0.000 | 0.4307 | $+5.1\times 10^{-17}$ |
| 1:1 RPM (mod.) | 8.00 | 1.0 | 0.005 | 0.7852 | 1.1215 | 1.12 | 0.000 | 0.6614 | $-5.7\times 10^{-17}$ |
| 1:1 RPM | 1.68 | 1.3 | 0.042 | 0.4387 | 0.4057 | 0.53 | 0.231 | 0.3281 | $+4.9\times 10^{-17}$ |
| 1:1 RPM | 1.68 | 3.0 | 0.223 | 0.6471 | 0.5611 | 1.68 | 2.846 | 0.4983 | $+1.6\times 10^{-16}$ |
| 1:1 RPM | 1.68 | 4.0 | 0.397 | 0.7572 | 0.6733 | 2.69 | 3.456 | 0.9120 | $+9.1\times 10^{-17}$ |
| 1:1 RPM | 3.50 | 4.0 | 0.190 | 0.7572 | 0.7011 | 2.80 | 3.111 | 0.4425 | $-1.8\times 10^{-17}$ |
| 1:1 RPM | 3.50 | 6.0 | 0.429 | 0.9702 | 0.9274 | 5.56 | 3.756 | 1.0260 | $-2.1\times 10^{-16}$ |
| 1:1 RPM | 5.00 | 5.0 | 0.208 | 0.8643 | 0.8129 | 4.06 | 3.354 | 0.4452 | $+1.5\times 10^{-16}$ |
| 1:1 RPM | 5.00 | 7.0 | 0.408 | 1.0760 | 1.0275 | 7.19 | 3.841 | 0.9333 | $-2.0\times 10^{-16}$ |
| 1:1 RPM | 8.00 | 7.0 | 0.255 | 1.0760 | 1.0230 | 7.16 | 3.699 | 0.4997 | $-4.9\times 10^{-17}$ |
| 1:1 Asym ($a_+/a_-=1.5$) | 4.00 | 3.5 | 0.143 | — | 0.6372 | 2.23 | 2.949 | — | $+1.1\times 10^{-16}$ |
| 1:1 Asym ($a_+/a_-=2.0$) | 4.00 | 3.5 | 0.170 | — | 0.6155 | 2.15 | 3.148 | — | $+2.2\times 10^{-17}$ |
| 1:1 Asym ($a_+/a_-=2.0$) | 4.00 | 4.5 | 0.281 | — | 0.6924 | 3.12 | 3.746 | — | $-1.1\times 10^{-16}$ |
| 3:1 PM (dilute) | 1.80 | 0.5 | 0.002 | — | 1.7342 | 0.87 | 0.080 | — | $-6.9\times 10^{-17}$ |
| 3:1 PM (mod.) | 2.50 | 1.0 | 0.006 | — | 1.1551 | 1.16 | 0.057 | — | $-9.6\times 10^{-17}$ |
| 3:1 PM ($\text{LaCl}_3$-like) | 1.80 | 2.0 | 0.031 | — | 0.6708 | 1.34 | 1.212 | — | $+1.5\times 10^{-16}$ |
| 3:1 PM ($\text{LaCl}_3$-like) | 1.80 | 3.5 | 0.095 | — | 0.7058 | 2.47 | 2.370 | — | $+2.1\times 10^{-16}$ |
| 3:1 PM ($\text{LaCl}_3$-like) | 2.50 | 3.5 | 0.068 | — | 0.6410 | 2.24 | 2.251 | — | $-1.8\times 10^{-17}$ |

Power-law fits $\lambda/\lambda_D \propto (a/\lambda_D)^\nu$ for $a/\lambda_D \in [2.5, 7.0]$ yield $\nu_{\text{MSA}} = 1.53$–$1.58$ and $\nu_{\text{HNC}} = 1.56$–$1.71$ (normal underscreening, far below the anomalous $p = 3$ empirical scaling). Across the **concentrated oscillatory regime** ($a/\lambda_D \ge 2.5$, up to $a/\lambda_D = 7.0$ and $\eta \le 0.43$; 45/80 state points, with the same bounds also holding across all 67 points having $a/\lambda_D \ge 1.3$), HNC charge and density correlation lengths are bounded by $\lambda_{\text{bulk}}^{\text{HNC}} \le 1.03\,a$ (max $1.0275\,a$ in charge, $1.0260\,a$ in density) and symmetric 1:1 MSA values by $\lambda_{qq}^{\text{MSA}} \le 1.08\,a$ (max $1.0760\,a$). Neither bound applies to the dilute/moderate points ($a/\lambda_D \le 1.0$), where $\lambda_D \ge a$ and the leading pole reaches $3.53\,a$ (HNC) and $3.27\,a$ (MSA) at $a/\lambda_D = 0.3$, $1.12\,a$ (HNC) at $\Gamma=8.0, a/\lambda_D=1.0$, and $1.73\,a$ (HNC) for 3:1 at $\Gamma=1.8, a/\lambda_D=0.5$.

---

## Part 1B: Forensic Audit of Baker et al. (`arXiv:2408.15685`) Prony-BIC Multimodal Analysis

Because Baker et al. (`arXiv:2408.15685`, published as JCIS 709:139953, May 2026) is the primary 2024–2026 claim that $30$–$80\,\text{\AA}$ anomalous screening modes already coexist in equilibrium bulk MD, we audited their exact least-squares Prony + BIC algorithm (`part1_prony_audit.py`) directly against our Argument-Principle-certified short-range HNC reference ($\lambda_{\text{true}} = 1.9658\,\text{\AA}$, $a = 3.0\,\text{\AA}$, $W_{\text{below}} = 1.1\times 10^{-17}$), a Baker-shaped 7 M LiCl short-range control ($\lambda_{\text{true}} = 3.38\,\text{\AA}$, matching Baker Table S2 and Fig. 2a's $-17\,\text{\AA}$ first-solvation peak at $r = 4.4\,\text{\AA}$, with zero anomalous poles), and our converged 3D Ewald MC RDFs ($N = 512, 1024, 2048$).

### 1B.1 Evidence for the Omitted $1/\Delta r$ Factor in `arXiv:2408.15685` SI Eqs. (S6)–(S9)

In `arXiv:2408.15685`, SI Eq. (S6) defines the linear prediction on evenly spaced samples $\Delta_t$, but SI Eq. (S7) and Steps 2–3 (SI pp. 5–6) write $z^N - P_1 z^{N-1} - \dots - P_N = \prod_{n=1}^N (z - e^{\gamma_n})$ and extract $\kappa_\Re, \kappa_\Im$ directly from $\gamma_n = \ln(z_n)$—**omitting the required division by the bin spacing $\Delta r$** (which should be $z_n = e^{\gamma_n \Delta r} \implies \gamma_n = \ln(z_n)/\Delta r$). Meanwhile, SI Eq. (S9) reconstructs the signal over sample index $m = 0, \dots, M$, so the reconstruction in Fig. 2a still matches the MD curve perfectly even though every $\kappa_\Re, \kappa_\Im$ is in dimensionless per-sample units rather than $\text{\AA}^{-1}$.

Direct inspection of `arXiv:2408.15685`:
- **Bin spacing $\Delta r = 0.10\,\text{\AA}$:** Fig. 1c (p. 6) plots $|\mathfrak{F}[g_{zz}(r)\cdot r]|$ with maximum cycle frequency $f_{\text{Nyq}} = \frac{1}{2\Delta r} = 5.0\,\text{\AA}^{-1} \implies \Delta r = 0.10\,\text{\AA}$ (confirmed by dot density in Fig. 2a over $r \in [2.0, 25.0]\,\text{\AA}$).
- **Nyquist frequency cutoff at $\pm \pi$:** In Fig. 2b (p. 9), Fig. S71h (p. 71), Fig. S72c (p. 72), and Fig. S73c (p. 73), all extracted Prony frequencies satisfy $|\kappa_n^\Im| \le \pi \approx 3.1416$, the exact principal branch of $\text{Im}[\ln(z_n)]$ in radians/sample, rather than the physical Nyquist angular wavenumber $\pi/\Delta r = 31.416\,\text{\AA}^{-1}$.
- **Exact $10\times$ shift of dominant mode:** In 7 M LiCl, Fig. 1c's dominant FFT peak sits at $k \approx 0.27\,\text{\AA}^{-1}$ ($\omega = 2\pi k \approx 1.70\,\text{\AA}^{-1}$) and Table S2 gives conventional $\lambda_s = 3.38 \pm 0.39\,\text{\AA}$. In Fig. 2b, the highest-amplitude Prony doublet sits at $\kappa_\Im \approx \pm 0.17$ ($= 0.10 \times 1.70$) and $\lambda_s \approx 34\,\text{\AA}$ ($= 10 \times 3.38\,\text{\AA}$)!

#### Table 1C: Direct Numerical Reproduction of Omitting $1/\Delta r$ vs. Correct Scaling & SVD Matrix Pencil ($p = 48$)

| Certified Short-Range Signal (ZERO true anomalous poles) | True $\lambda_{\text{bulk}}$ ($\text{\AA}$) | Prony (correct $/ \Delta r$): dom. $\lambda$ / max $\lambda$ / $n(>10\text{\AA})$ | Literal Baker SI (`omit /dr`): dom. $\lambda$ / max $\lambda$ / $\max\lvert\kappa_\Im\rvert$ / $n(>10\text{\AA})$ | SVD Matrix Pencil $\lambda_{\text{lead}}$ ($\text{\AA}$) |
|---|---:|---|---|---:|
| Baker-shaped 7 M LiCl ($\Delta r=0.1\,\text{\AA}, \sigma=0.01$) | $3.38$ | $4.30$ / $6.37$ / **0** | **$42.99$ / $63.7$ / $3.142$ / 18** | **$3.55$** (rank 3) |
| Certified HNC RPM ($\Delta r=0.1\,\text{\AA}, \sigma=0.01$) | $1.97$ | $1.94$ / $4.06$ / **0** | **$19.43$ / $40.6$ / $3.142$ / 17** | **$1.93$** (rank 2) |
| 3D Ewald MC $N=512$ high ($\Delta r=0.075\,\text{\AA}$) | $2.17 \pm 0.04$ | — / $8.69$ / **0** | — / **$115.9$ / $3.142$ / 20** | **$2.16$** |
| 3D Ewald MC $N=1024$ ($\Delta r=0.075\,\text{\AA}$) | $2.19 \pm 0.04$ | — / $3.07$ / **0** | — / **$40.9$ / $3.142$ / 22** | **$2.21$** |
| 3D Ewald MC $N=2048$ ($\Delta r=0.075\,\text{\AA}$) | $2.27 \pm 0.04$ | — / $4.11$ / **0** | — / **$54.8$ / $3.142$ / 21** | **$2.24$** |

### 1B.2 Two Additional Artifacts Even WITH Correct $1/\Delta r$ Scaling

1. **Canonical $NVT$ Finite-Size Offset (`Test 2`, noiseless HNC $\lambda_{\text{true}} = 1.97\,\text{\AA}$, correct $/ \Delta r$, $p=48$):** Because a fixed-$N$ box misses the reference ion itself in like-ion RDFs ($g_{++}, g_{--} \to 1 - 1/N_{\text{pair}}$ while $g_{+-} \to 1$), $r\,g_{qq}^{NVT}(r)$ acquires a linear ramp $-2r/N_{\text{pair}}$. Prony splits the double pole at $z=1$ into a growing mode plus a spurious zero-frequency Yukawa mode:
   - $N_{\text{pair}} = \infty$ (zero offset): $\lambda_{\max} = 2.05\,\text{\AA}$ (`0` modes $>10\,\text{\AA}$).
   - $N_{\text{pair}} = 150$ (2 M LiCl in $50\,\text{\AA}$ box): $\lambda_{\text{Yukawa}} = 132.97\,\text{\AA}$.
   - $N_{\text{pair}} = 300$: $\lambda_{\text{Yukawa}} = 91.16\,\text{\AA}$.
   - $N_{\text{pair}} = 525$ (7.0 m / 6.25 M LiCl in $50\,\text{\AA}$ box per Baker Table S2; 8.0 m / 7.02 M has 600 ion pairs): $\lambda_{\text{Yukawa}} = 66.55\,\text{\AA}$.
   - $N_{\text{pair}} = 1000$: $\lambda_{\text{Yukawa}} = 45.62\,\text{\AA}$.
   Note that in Baker et al. Fig. S71h (p. 71), the $50\,\text{\AA}$ ($150$ IP) and $80\,\text{\AA}$ ($\sim 614$ IP) boxes at 1.94 M LiCl exhibit nearly the same $\sim 93$–$97\,\text{\AA}$ Yukawa mode; this confirms that the missing $1/\Delta r$ factor (applied to a sub-nm/low-$k$ mode) is the dominant driver in Fig. S71h, while the canonical $NVT$ $-2r/N_{\text{pair}}$ ramp acts as an independent compounding mechanism that produces concentration-decreasing Yukawa modes even after $1/\Delta r$ is restored.

2. **High-Order Noise-Pole Instability (`Test 3`, HNC $\lambda_{\text{true}} = 1.97\,\text{\AA}$, correct $/ \Delta r$, $\sigma = 0.01\,\text{\AA}$, 20 seeds, $M = 231$):** As $p/M$ increases across the range $p = 2\dots 200$ searched by Baker et al., ordinary least-squares Prony places noise roots arbitrarily close to $|z| = 1$:
   - $p = 16, 32$ ($p/M \le 0.14$): **0.0%** false positives ($>10\,\text{\AA}$), $\lambda_{\max}^{\text{med}} = 1.8$–$2.0\,\text{\AA}$.
   - $p = 48$ ($p/M = 0.21$): **5.0%** false positives, $\lambda_{\max}^{\text{med}} = 5.0\,\text{\AA}$.
   - $p = 72$ ($p/M = 0.31$): **90.0%** false positives, $\lambda_{\max}^{\text{med}} = 17.4\,\text{\AA}$.
   - $p = 90$ ($p/M = 0.39$): **100.0%** false positives, $\lambda_{\max}^{\text{med}} = 107.4\,\text{\AA}$.
   - $p = 105$ ($p/M = 0.45$): **100.0%** false positives, $\lambda_{\max}^{\text{med}} = 287.7\,\text{\AA}$.
   By contrast, SVD-regularized Matrix Pencil with Marchenko-Pastur noise thresholding yields **0% false positives** and recovers $\lambda_{\text{true}}$ to within $2\%$.

---

## Part 2: Equilibrium Surface & Confinement Effects vs. Canonical Trapping

### 2.1 1D Classical DFT (White-Bear FMT + MSAc) & 3D EW3DC Slab-Ewald MC (`part2_slit_confinement.py`, `mc_rpm_ewald.cpp`)

We solve the 1D inhomogeneous White-Bear I FMT + bulk-MSA direct correlation (MSAc) functional (exact bulk charge correlation = MSA) in a symmetric charged hard-wall slit $z \in [0, D]$ using midpoint-cell discretization ($O(\Delta z^2)$) with an unconditionally stable tridiagonal SPD Newton-Poisson inner solver + Anderson outer acceleration (residual $<10^{-11}$). Disjoining pressures are extracted via the exact contact theorem $\beta P_{\text{slit}}(D) = \rho_{\text{tot}}(0.5^+) - 2\pi\Gamma\sigma^2$ referenced to $D_{\infty} = 20a$ at the same $\Delta z$, and independently verified against direct finite-difference free-energy derivatives ($-\partial(\beta\Omega/A)/\partial D$ in GC mode and $-\partial(\beta\mathcal{F}/A)/\partial D$ at fixed $N_+/A, N_-/A$ in Canonical mode at $D=5a, 8a$, agreeing to $\le 0.021\%$ in `data/part2_slit_confinement.json`).

We independently verify the cDFT predictions with full **3D EW3DC (Yeh-Berkowitz slab-corrected Ewald with exact net-charge neutralizing-background cancellation $U_{\text{EW3DC}} = \frac{2\pi\Gamma}{V_{\text{ewald}}}(M_z^2 - Q_{\text{ions}}\sum_i q_i u_i^2)$)** Metropolis MC in both **Grand-Canonical** ($\beta\mu_{\text{pair}} = -5.458$, calibrated to bulk $\rho^* = 0.2437$) and **Canonical** (trapped-salt retention relative to $D_0 = 14a$, at $N_{\text{tot}}/A = 1.620$ for $D=5a$ and $2.240$ for $D=8a$, corresponding to $20.4\%$ and $21.7\%$ salt retention relative to GC MC, or $21.0\%$ and $23.8\%$ relative to GC cDFT) ensembles across lateral box widths $L_{xy} \in \{10.0, 14.142, 20.0\}\,a$ at exact $\sigma = -0.1500\,e/a^2$.

### 2.2 Convergence Tables (Part 2)

#### Table 2A: 1D cDFT Grid Convergence ($D = 5.0a, D_{\infty} = 18.0a, \Gamma = 4.0, a/\lambda_D = 3.5, \sigma = -0.15$; relied on $\Delta z = 0.0125$, validated beyond at $\Delta z = 0.00625$)

| $\Delta z / a$ | $\beta\Pi_{\text{GC}}(D=5a)$ | Single-wall contact offset $\beta(P_{18} - P_{\text{bulk}})$ | $N_{\text{tot}}/A$ ($D=5a$) |
|---:|---:|---:|---:|
| 0.05000 | $+1.300757\times 10^{-3}$ | $-1.708\times 10^{-3}$ | 1.15882739 |
| 0.02500 | $+1.304966\times 10^{-3}$ | $+1.222\times 10^{-5}$ | 1.15894066 |
| **0.01250 (relied)** | **$+1.303065\times 10^{-3}$** | **$+7.590\times 10^{-5}$** | **1.15896902** |
| **0.00625 (beyond)** | **$+1.302095\times 10^{-3}$** | **$+2.946\times 10^{-5}$** | **1.15897611** |

$N_{\text{tot}}/A$ displays exact $4.00\times$ $O(\Delta z^2)$ error reduction at every halving; $\beta\Pi_{\text{GC}}(5a)$ is converged to $<0.08\%$.

#### Table 2B: 3D EW3DC Slit MC Lateral Finite-Size Convergence & GC vs. Matched Canonical Trapped-Salt Comparison ($\Gamma = 4.0, a/\lambda_D = 3.5, \sigma = -0.15$; relied on $L_{xy} = 10, 14.14$, validated beyond at $L_{xy} = 20$)

| Ensemble & Geometry | $L_{xy}/a$ | $D/a$ | $\langle N_{\text{tot}}\rangle / A$ (MC) | $N_{\text{tot}}/A$ (cDFT) | $\beta P_{\text{slit}}^{\text{MC}}$ | $\beta\Pi^{\text{MC}} = \beta(P_{\text{slit}} - P_{14})$ | $\beta\Pi^{\text{cDFT}}$ (at matched $N/A$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| GC Slit (reference) | 10.00 | 14.0 | $3.4157 \pm 0.0088$ | 3.3536 | $0.3697 \pm 0.0472$ | $0$ (ref) | $0$ (ref) |
| GC Slit | 10.00 | 8.0 | $1.9151 \pm 0.0067$ | 1.8914 | $0.3441 \pm 0.0593$ | **$-0.026 \pm 0.076$** | **$+4.2\times 10^{-5}$** |
| GC Slit | 10.00 | 5.0 | $1.1606 \pm 0.0047$ | 1.1590 | $0.3299 \pm 0.0402$ | **$-0.040 \pm 0.062$** | **$+1.3\times 10^{-3}$** |
| GC Slit (conv.) | 14.14 | 5.0 | $1.1521 \pm 0.0042$ | 1.1590 | $0.3497 \pm 0.0344$ | $-0.020 \pm 0.058$ | $+1.3\times 10^{-3}$ |
| **GC Slit (beyond)** | **20.00** | **5.0** | **$1.1543 \pm 0.0031$** | **1.1590** | **$0.3231 \pm 0.0259$** | **$-0.047 \pm 0.054$** | **$+1.3\times 10^{-3}$** |
| **Canon. trapped (21.7% vs GC MC, rel. $D_0=14a$)** | **10.00** | **8.0** | **$2.2400$** | 2.2400 | **$0.4600 \pm 0.0567$** | **$+0.090 \pm 0.074$** | **$+0.1428$** ($0.7\sigma$) |
| **Canon. trapped (20.4% vs GC MC, rel. $D_0=14a$)** | **10.00** | **5.0** | **$1.6200$** | 1.6200 | **$0.7067 \pm 0.0469$** | **$+0.337 \pm 0.066$ ($>5\sigma$)** | **$+0.3644$** ($0.4\sigma$) |

### 2.3 Exact Quantitative Results (Part 2)

1. **Grand-Canonical Equilibrium Slit Identity ($\lambda_{\text{slit}}^{\text{GC}} = \lambda_{\text{bulk}}$):**
   - $\Gamma=4.0, a/\lambda_D=3.5, \sigma=-0.15$: bulk MSA $\lambda/a = 0.7027$ ($\kappa_\Im = 2.730$) vs. GC slit $\lambda/a = 0.7024$ ($\kappa_\Im = 2.730$), ratio **0.9996**.
   - $\Gamma=4.0, a/\lambda_D=3.5, \sigma=-0.35$: GC slit $\lambda/a = 0.7022$ ($\kappa_\Im = 2.729$), ratio **0.9992**.
   - $\Gamma=6.0, a/\lambda_D=5.0, \sigma=-0.20$: bulk MSA $\lambda/a = 0.8643$ ($\kappa_\Im = 3.143$) vs. GC slit $\lambda/a = 0.8642$ ($\kappa_\Im = 3.142$), ratio **0.9999**.
2. **Canonical / Partially Trapped Salt Pressures at Stated $D_0 = 14a$ and Withdrawal of Apparent Decay Length:**
   - Retaining a fixed fraction $f_{\text{trap}} \in \{5\%, 15\%, 30\%\}$ of the salt expelled between a stated reference separation $D_0 = 14a$ and $D < D_0$ (at $\Gamma = 4.0, a/\lambda_D = 3.5, \sigma = -0.15\,e/a^2$, $\Delta z = 0.0125a$) replaces the tiny oscillatory GC disjoining pressure with a large, purely monotonic, positive osmotic pressure that stays repulsive on short-time retraction (Table 2C). Grid-convergence checks (`data/part2_slit_confinement.json`, $\Delta z = 0.05 \to 0.025 \to 0.0125 \to 0.00625\,a$) converge these pressures to $<0.01\%$ between $\Delta z = 0.0125a$ and $0.00625a$ (e.g., at $D=5a, 5\%$: $0.076107 \to 0.076260 \to 0.076262 \to 0.076256$; at $D=8a, 5\%$: $0.027897 \to 0.027956 \to 0.027959 \to 0.027957$; at $D=12a, 5\%$: $0.005891 \to 0.005903 \to 0.005904 \to 0.005903$).

   #### Table 2C: Converged Trapped-Salt Disjoining Pressures vs. Grand-Canonical cDFT and Electrostatics-Free Geometric Scaling ($\Gamma = 4.0, a/\lambda_D = 3.5, \sigma = -0.15, D_0 = 14a, \Delta z = 0.0125a$)

   | $D/a$ | $\beta\Pi_{\text{GC}}$ | $\beta\Pi_{\text{trap}}$ ($5\%$) | $\beta\Pi_{\text{geom,lin}}$ ($5\%$, CS) | $\beta\Pi_{\text{geom,nl}}$ ($5\%$, CS) | $\beta\Pi_{\text{trap}}$ ($15\%$) | $\beta\Pi_{\text{trap}}$ ($30\%$) |
   |---:|---:|---:|---:|---:|---:|---:|
   | 5.0 | $+1.303\times 10^{-3}$ | $+0.07626$ | $+0.07419$ ($-2.7\%$) | $+0.07843$ ($+2.8\%$) | $+0.24699$ | $+0.56383$ |
   | 6.0 | $+5.189\times 10^{-5}$ | $+0.05198$ | $+0.05276$ ($+1.5\%$) | $+0.05488$ ($+5.6\%$) | $+0.16632$ | $+0.36790$ |
   | 8.0 | $+4.230\times 10^{-5}$ | $+0.02796$ | $+0.02826$ ($+1.1\%$) | $+0.02887$ ($+3.2\%$) | $+0.08694$ | $+0.18387$ |
   | 10.0 | $+3.154\times 10^{-6}$ | $+0.01445$ | $+0.01466$ ($+1.4\%$) | $+0.01482$ ($+2.5\%$) | $+0.04422$ | $+0.09111$ |
   | 12.0 | $+1.063\times 10^{-7}$ | $+0.00590$ | $+0.00600$ ($+1.6\%$) | $+0.00602$ ($+2.0\%$) | $+0.01786$ | $+0.03616$ |

   - **Why no intrinsic decay length is assigned (withdrawal of earlier apparent length):** Because the trapped ion excess over bulk scales purely geometrically as $\Delta\bar{\rho}(D) \approx f_{\text{trap}}\rho_b(D_0 - D)/(D - 1)$ across the accessible slit width $(D - 1)$, the osmotic pressure follows the **algebraic, electrostatics-free** hard-sphere compression law $\beta\Pi_{\text{geom,lin}}(D) = f_{\text{trap}}\rho_b(\partial(\beta P)/\partial\rho)_{\rho_b}\frac{D_0 - D}{D - 1}$ (where $\rho_b(\partial(\beta P)/\partial\rho)_{\rho_b} = 0.6595$ for the Carnahan-Starling bulk equation of state at $\rho_b = 0.2437$), with nonlinear Carnahan-Starling stiffening $\beta P_{\text{CS}}(\rho_b + \Delta\bar{\rho}) - \beta P_{\text{CS}}(\rho_b)$ at larger $\Delta\bar{\rho}$. Table 2C shows this electrostatics-free linear formula already reproduces the full charged cDFT pressure at $5\%$ retention to within **$1.1\%$–$2.7\%$** across $D = 5a$–$12a$. Because $(D_0 - D)/(D - 1)$ vanishes at the chosen onset $D_0$ and diverges as $D \to 1^+$, it has **no intrinsic exponential decay length**: its local inverse log-slope is $[\frac{1}{D_0 - D} + \frac{1}{D - 1}]^{-1}$, so any log-linear fit depends arbitrarily on both $D_0$ and the chosen fit window—and matches purely electrostatics-free baselines (Table 2D, `non_exponential_diagnostic` in `data/part2_slit_confinement.json`).

   #### Table 2D: Non-Exponential Diagnostic—Sensitivity of Apparent Log-Linear Fits to $D_0$, Fit Window, and Electrostatics-Free Baselines

   | Model / Baseline | $D_0/a$ | Retention | $\beta\Pi(5a)$ / $\beta\Pi(8a)$ / $\beta\Pi(12a)$ | Apparent log-lin fit $[5a, 12a]$ ($R^2$) | Apparent log-lin fit $[9a, 13a]$ ($R^2$) |
   |---|---:|---:|---|---|---|
   | Charged cDFT ($\Delta z = 0.0125a$; $0.025a$ matches to $<0.001a$) | 14 | 5% | $0.0763$ / $0.0280$ / $0.0059$ | $2.85\,a$ ($0.9945$) | $2.03\,a$ ($0.9701$) |
   | Charged cDFT ($\Delta z = 0.0125a$) | 20 | 5% | $0.1299$ / $0.0569$ / $0.0239$ | $4.24\,a$ ($0.9949$) | $4.63\,a$ ($0.9999$) |
   | Charged cDFT ($\Delta z = 0.0125a$) | 60 | 5% | $0.5768$ / $0.2794$ / $0.1559$ | $5.50\,a$ ($0.9790$) | $7.56\,a$ ($0.9972$) |
   | Charged cDFT ($\Delta z = 0.0125a$) | 14 | 15% | $0.2470$ / $0.0869$ / $0.0179$ | $2.77\,a$ ($0.9953$) | $2.00\,a$ ($0.9712$) |
   | Charged cDFT ($\Delta z = 0.0125a$) | 20 | 15% | $0.4491$ / $0.1839$ / $0.0741$ | $3.98\,a$ ($0.9938$) | $4.46\,a$ ($1.0000$) |
   | Charged cDFT ($\Delta z = 0.0125a$) | 60 | 15% | $3.1897$ / $1.1869$ / $0.5754$ | $4.21\,a$ ($0.9708$) | $6.23\,a$ ($0.9959$) |
   | **Pure geometric $(D_0 - D)/(D - 1)$ (no electrostatics)** | 14 | any | — | **$2.88\,a$** ($0.9940$) | **$2.03\,a$** ($0.9701$) |
   | **Pure geometric $(D_0 - D)/(D - 1)$ (no electrostatics)** | 20 | any | — | **$4.33\,a$** ($0.9968$) | **$4.68\,a$** ($0.9999$) |
   | **Pure geometric $(D_0 - D)/(D - 1)$ (no electrostatics)** | 60 | any | — | **$6.21\,a$** ($0.9847$) | **$8.23\,a$** ($0.9977$) |
   | **Neutral hard-sphere cDFT ($\Gamma = 0, \sigma = 0$)** | 14 | 5% | $0.0678$ / $0.0266$ / $0.0057$ | **$2.93\,a$** ($0.9932$) | **$2.04\,a$** ($0.9695$) |
   | **Nonlinear CS hard-sphere baseline (no electrostatics)** | 14 / 20 / 60 | 5% | $0.078$ / $0.136$ / $0.646$ (at $5a$) | **$2.82$ / $4.15$ / $5.15\,a$** | **$2.02$ / $4.57$ / $7.29\,a$** |

   Because these apparent lengths vary from $2.03a$ to $7.56a$ with $D_0$ and fit window and arise almost entirely from the electrostatics-free geometric compression factor $(D_0 - D)/(D - 1)$ (plus hard-sphere stiffening at larger $\Delta\bar{\rho}$), we **withdraw** our earlier trapped-salt decay length and make no claim that static salt trapping accounts for part of the remaining $6$–$11\text{ nm}$ SFA/SFB tails. Three further checks in `data/part2_slit_confinement.json` confirm that this conclusion is robust: (i) integrating $\Pi_{\text{trap}}(D)$ into the crossed-cylinder Derjaguin force $F_{\text{trap}}(D)/R = 2\pi\int_D^{D_0}\Pi_{\text{trap}}(D')\,dD'$ reproduces the analytic electrostatics-free integral $(D_0 - 1)\ln[(D_0 - 1)/(D - 1)] - (D_0 - D)$ to $<0.5\%$ ($2.01a$ vs. $2.02a$ on $[5a, 12a]$ and $1.19a$ vs. $1.18a$ on $[9a, 13a]$ at $D_0=14a, 5\%$), whose apparent log-linear slope varies by nearly an order of magnitude ($1.18a$–$11.32a$) across $D_0 \in \{14, 20, 60\}a$; (ii) at the higher-coupling IL-like state ($\Gamma = 6.0, a/\lambda_D = 5.0, \sigma = -0.20$, where $\lambda_{\text{bulk}}^{\text{MSA}} = 0.864a$ is $23\%$ longer), $5\%$ trapped pressure still matches electrostatics-free linear CS at $D=8a$ ($+0.0539$ vs. $+0.0547$, $+1.5\%$) and apparent fits vary over $2.79a, 4.14a, 5.24a$ ($D_0 = 14, 20, 60a$ on $[5a, 12a]$) and $2.02a$ ($[9a, 13a]$ at $D_0 = 14a$); and (iii) in the true bulk RPM, attractive MSA electrostatic cohesion ($\beta P_{\text{el}}^{\text{MSA}} = -0.0811$, $\partial(\beta P_{\text{el}}^{\text{MSA}})/\partial\rho = -0.338$) lowers the bulk inverse compressibility by $12.5\%$ relative to pure Carnahan-Starling ($2.369$ vs. $2.706$), bringing nonlinear CS+MSA bulk predictions ($+0.356$ at $5a$, $+0.122$ at $8a$) closer to the 3D EW3DC canonical MC pressures ($+0.337 \pm 0.066$, $+0.090 \pm 0.074$) than MSAc cDFT ($+0.364$, $+0.143$), confirming that electrostatics slightly damps rather than generates the trapped-salt repulsion. Within this 1D static model, partial trapping establishes only that retaining expelled salt produces large, monotonic, short-time retraction-repulsive osmotic pressures at stated $(D_0, f_{\text{trap}})$; determining whether realistic lateral-transport lag produces an exponential-like range requires a coupled 2D radial squeeze-flow and salt-transport model rather than a single static onset $D_0$.
3. **Confinement-Suppressed $\varepsilon_\perp(D)$ (Fumagalli Dead-Layer Model):**
   - In a physically consistent 3-layer slab (dead layers $\varepsilon_i$ of thickness $h_i$ adjacent to walls, bulk $\varepsilon_b$ in core), the asymptotic decay length inside the core is strictly **unchanged ($0\%$ shift)**; only the prefactor changes.
   - Even under the extreme upper bound where the entire slit uniformly takes the series-capacitor permittivity $\varepsilon_\perp^{-1}(D) = \frac{2h_i}{D}\varepsilon_i^{-1} + (1 - \frac{2h_i}{D})\varepsilon_b^{-1}$:
     - `2 M NaCl(aq)` ($\varepsilon_b=58, \varepsilon_i=2.1, h_i=0.75\text{ nm}, a=0.35\text{ nm}$): $\lambda_{\text{MSA}}^{\text{bulk}} = 0.181\text{ nm} \to \lambda_{\text{app}}[6\text{–}20\text{ nm}] = 0.215\text{ nm}$ ($1.19\times$).
     - `5 M NaCl(aq)` ($\varepsilon_b=42$): $\lambda_{\text{MSA}}^{\text{bulk}} = 0.247\text{ nm} \to 0.288\text{ nm}$ ($1.17\times$).
     - `Neat IL [C2mim][NTf2]` ($\varepsilon_b=12.3, \varepsilon_i=2.5, h_i=0.80\text{ nm}, a=0.65\text{ nm}$): $\lambda_{\text{MSA}}^{\text{bulk}} = 0.957\text{ nm} \to 0.993\text{ nm}$ ($1.04\times$).

---

## Part 3: Incomplete Relaxation in SFA/dSFA vs. Slow Interfacial Structuring in CP-AFM

### 3.1 Coupled Cantilever & Lubrication Squeeze-Film Dynamics (`part3_noneq_sfa_afm.py`)

We solve the exact coupled experimental equations of motion for BOTH Cross et al. (PNAS 2026) setups:
1. **Continuous dSFA (`[C4mim][PF6]` on borosilicate, $R = 3.3\text{ mm}, \eta_0 = 157\text{ mPa}\cdot\text{s}, \lambda_{\text{eq}} = 0.50\text{ nm}$):** Evaluates the exact vectorized Gauss-Legendre lubrication integral (converged to **10 digits** across $N_r = 60, 120, 240, 480$: $F(10\text{ nm}) = 8.8282597077\text{ mN/m}$) and applies Cross et al.'s exact far-field Newtonian subtraction $F_{\text{non-hyd}}(D)/R = F_{\text{tot}}(D)/R - \frac{6\pi\eta_0 R v}{D - b_{\text{far}}}$ above their $0.03\text{ mN/m}$ noise floor.
2. **Stepwise SFA (`[C2mim][NTf2]` on mica, $R = 15\text{ mm}, \eta_0 = 37\text{ mPa}\cdot\text{s}, K = 200\text{ N/m}, \lambda_{\text{eq}} = 0.75\text{ nm}$):** Integrates the exact coupled cantilever-spring ODE $K(D - Z_{\text{drive}}) = F_{\text{eq}}(D) + F_{\text{aging}}(t) + c_{\text{hyd}}(D)(-\dot{D})$ via RK4 over each piezo step $\Delta z$ and dwell time $\tau_{\text{dwell}}$ (converged to **7 digits** across $n_{\text{sub}} = 10, 20, 40, 80$: $F(15\text{ nm}) = 0.12314534\text{ mN/m}$, $\lambda_{\text{app}} = 34.853771\text{ nm}$).

### 3.2 Force-Velocity Model Comparison with Cross et al. (PNAS 2026) Figs. 1–3

#### Table 3A: Continuous dSFA Far-Field Newtonian Subtraction (`[C4mim][PF6]`, Cross et al. Fig. 2B–C)

| $v$ (nm/s) | $\tau = 1/v$ (s/nm) | $\lambda_{\text{app}}$ (total, nm) | $\lambda_{\text{app}}$ (confinement viscosity, $\alpha_c=2.5, \ell_c=2\text{ nm}$) | $\lambda_{\text{app}}$ (Reynolds residual, assumed $\delta b = 0.5\text{ nm}$) | $R^2$ ($\delta b=0.5\text{ nm}$) | Cross et al. (2026) Reported |
|---:|---:|---:|---:|---:|---:|---|
| 3.000 | 0.33 | 32.41 | **0.90** | **4.65** (outside $4.0\pm 0.5$) | 0.913 | $4.0 \pm 0.5\text{ nm}$ |
| 1.500 | 0.67 | 29.45 | 0.83 | 3.16 | 0.914 | — |
| 0.600 | 1.67 | 27.42 | **0.75** | **2.07** | 0.940 | $2.5 \pm 0.5\text{ nm}$ |
| 0.200 | 5.00 | 24.00 | 0.64 | 1.21 | 0.972 | — |
| 0.060 | 16.67 | 7.42 | 0.50 | 0.68 | 0.996 | — |
| 0.015 | 66.67 | 1.27 | $<0.03\text{ mN/m}$ (eq: 0.50) | $<0.03\text{ mN/m}$ (eq: 0.50) | — | $0.50 \pm 0.05\text{ nm}$ |

#### Table 3A-bis: Sensitivity of dSFA Apparent Decay Length to Assumed No-Slip Shift $\delta b$ (Fixed $b_0 = 6.5\text{ nm}$, Fit Window $F/R \in [0.03, 5]\text{ mN/m}$, $D \ge 8\text{ nm}$)

| Assumed $\delta b$ (nm) | $\lambda_{\text{app}}$ at $v=3.0\text{ nm/s}$ ($R^2$) | $\lambda_{\text{app}}$ at $v=1.5\text{ nm/s}$ | $\lambda_{\text{app}}$ at $v=0.6\text{ nm/s}$ ($R^2$) | $\lambda_{\text{app}}$ at $v=0.2\text{ nm/s}$ | $\lambda(3.0)/\lambda(0.6)$ | Inside both $4.0\pm 0.5$ & $2.5\pm 0.5\text{ nm}$? |
|---:|---|---:|---|---:|---:|---|
| 0.10 | $2.15\text{ nm}$ (0.949) | 1.53 nm | $0.99\text{ nm}$ (0.988) | 0.59 nm | 2.17 | No (both low) |
| **0.25** | **$3.25\text{ nm}$** (0.920) | 2.35 nm | **$1.54\text{ nm}$** (0.965) | 0.90 nm | 2.11 | No (both low) |
| 0.35 | $3.89\text{ nm}$ (0.918) | 2.75 nm | $1.77\text{ nm}$ (0.954) | 1.02 nm | 2.19 | No ($0.6\text{ nm/s}$ low) |
| 0.40 | $4.10\text{ nm}$ (0.913) | 2.87 nm | $1.91\text{ nm}$ (0.949) | 1.12 nm | 2.15 | No ($0.6\text{ nm/s}$ low) |
| **0.50** | **$4.65\text{ nm}$** (0.913) | 3.16 nm | **$2.07\text{ nm}$** (0.940) | 1.21 nm | 2.24 | **No ($3.0\text{ nm/s}$ high)** |
| 0.75 | $5.83\text{ nm}$ (0.919) | 4.00 nm | $2.42\text{ nm}$ (0.921) | 1.44 nm | 2.42 | No ($3.0\text{ nm/s}$ high) |
| **1.00** | **$6.69\text{ nm}$** (0.913) | 4.74 nm | **$2.85\text{ nm}$** (0.915) | 1.59 nm | 2.35 | No ($3.0\text{ nm/s}$ high) |

Two quantitative conclusions follow directly from Tables 3A and 3A-bis:
1. **Confinement-viscosity lubrication falls far short:** With $\alpha_c = 2.5, \ell_c = 2.0\text{ nm}$, the post-subtraction residual yields only **$0.90\text{ nm}$** ($R^2 = 0.997$) at $3.0\text{ nm/s}$ and **$0.75\text{ nm}$** ($R^2 = 0.998$) at $0.6\text{ nm/s}$. Sweeping $\alpha_c \in [1, 10]$ at $\ell_c = 2.0\text{ nm}$ (`data/part3_noneq_sfa_afm.json`) still gives only $0.82$–$1.04\text{ nm}$ ($3.0\text{ nm/s}$) and $0.66$–$0.87\text{ nm}$ ($0.6\text{ nm/s}$), and even doubling the cooperative range to $\ell_c = 4.0\text{ nm}$ at $\alpha_c = 10$ reaches only $1.99$ and $1.65\text{ nm}$—far below $4.0 \pm 0.5$ and $2.5 \pm 0.5\text{ nm}$.
2. **Reynolds-subtraction residuals depend strongly on an assumed shift $\delta b$ (and detection floor $F_{\min}$) and do not quantitatively reproduce Cross et al. Fig. 2B:** Subtracting $1/(D-b_0)$ from $1/(D - b_0 - \delta b)$ leaves $\Delta F/R \approx \frac{6\pi\eta_0 R v\,\delta b}{(D-b)^2}$, whose apparent exponential decay length over a fixed force window scales as $\lambda_{\text{app}}(v) \approx (D_{\text{mid}}(v)-b)/2 \propto (v\,\delta b)^{1/2}$. At $\delta b = 0.5\text{ nm}$ this gives $4.65\text{ nm}$ at $3.0\text{ nm/s}$ (outside the reported $4.0 \pm 0.5\text{ nm}$) and $2.07\text{ nm}$ at $0.6\text{ nm/s}$ (near the lower edge of $2.5 \pm 0.5\text{ nm}$); varying $\delta b$ from $0.25$ to $1.0\text{ nm}$ spans **$3.25$–$6.69\text{ nm}$** ($3.0\text{ nm/s}$) and **$1.54$–$2.85\text{ nm}$** ($0.6\text{ nm/s}$) on the $\Delta D = 0.25\text{ nm}$ grid (and **$3.29$–$6.71$** and **$1.57$–$2.86\text{ nm}$** on a fine $\Delta D = 0.02\text{ nm}$ grid). Because the model's velocity ratio $\lambda(3.0)/\lambda(0.6) \approx 2.1$–$2.4$ is substantially steeper than the experimental central-value ratio $4.0/2.5 = 1.6$, on the $\Delta D = 0.25\text{ nm}$ grid 0 values in $[0.25, 1.0]\text{ nm}$ fall inside both $[3.5, 4.5]$ and $[2.0, 3.0]\text{ nm}$, and even on the converged $\Delta D = 0.02\text{ nm}$ grid (`data/part3_noneq_sfa_afm.json`) only a narrow $0.027\text{ nm}$ sliver ($\delta b \in [0.437, 0.464]\text{ nm}$) clips the opposite outer edges of both intervals ($4.35$–$4.49\text{ nm}$ at $3.0\text{ nm/s}$ and $2.00$–$2.05\text{ nm}$ at $0.6\text{ nm/s}$). Moreover, because $1/(D-b)^2$ is a power law with no intrinsic decay scale, $\lambda_{\text{app}}$ is also strongly window-dependent: varying $F_{\min}$ from $0.05$ to $0.01\text{ mN/m}$ at $\delta b = 0.5\text{ nm}$ shifts $\lambda_{\text{app}}(3.0\text{ nm/s})$ from $3.75$ to $7.37\text{ nm}$ (and $\lambda_{\text{app}}(0.6\text{ nm/s})$ from $1.72$ to $3.09\text{ nm}$). Thus, while an unmeasured sub-nanometer no-slip shift can produce multi-nanometer velocity-dependent apparent tails, it does not quantitatively match Cross et al. Fig. 2B or establish a quantitative attribution share.

#### Table 3B: Stepwise SFA Cantilever Relaxation (`[C2mim][NTf2]`, $R = 15\text{ mm}, \eta = 37\text{ mPa}\cdot\text{s}, K = 200\text{ N/m}$, $b = 5\text{ nm}$, Cross et al. Fig. 1 & 3)

Bare hydrodynamic cantilever relaxation time with $b = 5\text{ nm}$: $\tau_{\text{cant}}(D) = \frac{6\pi\eta R^2}{K(D-b)} = 156.9\text{ s}$ ($D=10\text{ nm}, D-b=5\text{ nm}$), $78.5\text{ s}$ ($D=15\text{ nm}, D-b=10\text{ nm}$), $52.3\text{ s}$ ($20\text{ nm}$), $22.4\text{ s}$ ($40\text{ nm}$).

| Protocol | $\Delta z$ (nm) | $\tau_{\text{dwell}}$ (s) | $\tau = 1/v_{\text{eff}}$ (s/nm) | $\lambda_{\text{app}}$ (Newt., nm) | $\lambda_{\text{app}}$ (Newt.+Aging, nm) |
|---|---:|---:|---:|---:|---:|
| `high_speed` | 1.50 | 2.0 | 2.0 | 44.18 ($R^2=0.962$) | 37.17 ($R^2=0.962$) |
| `fast_speed` | 1.00 | 3.0 | 3.9 | 41.08 ($R^2=0.955$) | 33.30 ($R^2=0.958$) |
| `moderate_Gebbie` | 0.80 | 6.0 | 8.8 | 24.00 ($R^2=0.935$) | 21.27 ($R^2=0.981$) |
| `slow_1` | 0.50 | 12.0 | 26.0 | 5.21 ($R^2=0.786$) | 11.80 ($R^2=0.917$) |
| `slow_2` | 0.40 | 25.0 | 66.5 | 0.72 ($R^2=0.997$) | 3.38 ($R^2=0.777$) |
| `very_slow` | 0.25 | 45.0 | 191.0 | **0.65** ($R^2=0.999$) | **0.68** ($R^2=1.000$) |
| `ultra_slow` | 0.20 | 90.0 | 477.5 | **0.64** ($R^2=0.999$) | **0.65** ($R^2=0.999$) |

*(Note: in the quasi-static plateau, the fitted $0.64$–$0.65\text{ nm}$ is slightly below the $0.75\text{ nm}$ EDL input because the attractive van der Waals tail $-H/(6D^2)$ with $H = 0.8\times 10^{-20}\text{ J}$ steepens $F_{\text{eq}}(D)$ near the $0.02\text{ mN/m}$ cutoff—giving $0.63\text{ nm}$ in static equilibrium vs. exact $0.75\text{ nm}$ at $H = 0$.)*

**Retraction Reversibility Diagnostic (`moderate_Gebbie`, $D = 20\text{ nm}$):** Pure Newtonian drag yields $F_{\text{app}} = +0.066\text{ mN/m}$ vs. $F_{\text{ret}} = -0.109\text{ mN/m}$ (reversing sign!), whereas Cross et al. Fig. 1 observed repulsive reversibility at large $D$. Thus cantilever/hydrodynamic lag governs the $\sim 10$–$150\text{ s}$ relaxation ceiling (with stiffness sensitivity $\lambda_{\text{app}} = 26.7, 24.0, 17.8, 12.6\text{ nm}$ for $K = 100, 200, 500, 1000\text{ N/m}$), while repulsive reversibility on separation requires a positive slowly-relaxing normal stress (such as confined structural-aging stress or an osmotic stress from incomplete lateral salt exchange, which remains positive on short-time retraction in Part 2, although the static 1D trapped-salt model does not establish a decay length).

### 3.3 Unified Dimensionless Timescale Map Separating Cross (2026) vs. Tilger (2026)

| Experiment | Fluid | $R$ ($\mu\text{m}$) | $r_{\text{eff}} = \sqrt{2RD}$ ($\mu\text{m}$, $D=10\text{ nm}$) | $F_{\text{Reyn}}/R$ (mN/m) | $\tau_{\text{cant}}(D_{\text{eff}}=10\text{ nm}, b=0)$ (s) | $\tau_{\text{lat}}^{\text{bulk}}$ (s) | $\dot{\gamma}_{\max}$ ($\text{s}^{-1}$) | Kinetic Regime |
|---|---|---:|---:|---:|---:|---:|---:|---|
| Cross (2026) SFA fast | `[C2mim][NTf2]` | 15,000 | 17.32 | 0.282 | **78.5** | 15.0 | 60.8 | Incomplete squeeze/aging ($\partial\lambda/\partial v > 0$) |
| Cross (2026) SFA slow | `[C2mim][NTf2]` | 15,000 | 17.32 | 0.012 | **78.5** | 15.0 | 2.5 | Quasi-static equilibrium ($\lambda = 0.75\text{ nm}$) |
| Cross (2026) dSFA fast | `[C4mim][PF6]` | 3,300 | 8.12 | 2.930 | **6.45** | 13.2 | 317 | Velocity-dependent post-subtraction tail ($\partial\lambda/\partial v > 0$; mechanism open) |
| Smith (2016) SFB neat IL | `[C4C1Pyrr][NTf2]` | 10,000 | 14.14 | 0.320 | **107** | 20.0 | 36.8 | Incomplete relaxation ($\tau_{\text{dwell}} \ll \tau_{\text{cant}}$) |
| Smith (2016) SFB 2 M NaCl | 2 M NaCl(aq) | 10,000 | 14.14 | 0.0045 | 1.51 | 0.13 | 36.8 | Hydrodynamically relaxed ($\lambda_{\exp} = 1.1\text{ nm}$) |
| Tilger (2026) AFM large slow | 1 m $\text{LaCl}_3$(aq) | 8.5 | 0.41 | 0.0008 | $2.7\times 10^{-4}$ | $3.4\times 10^{-4}$ | **161** | Slow 48 h interfacial structuring ($\partial\lambda/\partial v < 0$) |
| Tilger (2026) AFM large fast | 1 m $\text{LaCl}_3$(aq) | 8.5 | 0.41 | 0.0051 | $2.7\times 10^{-4}$ | $3.4\times 10^{-4}$ | **1070** | Shear-disrupted interfacial structuring |
| Tilger (2026) AFM small slow | 1 m $\text{LaCl}_3$(aq) | 2.1 | 0.20 | 0.0002 | $1.7\times 10^{-5}$ | $8.4\times 10^{-5}$ | 80 | Below $R$-threshold (pure vdW) |
| Kumar (2022) AFM sharp | NaCl/KCl(aq) | 0.25 | 0.07 | 0.0001 | $3.5\times 10^{-7}$ | $3.3\times 10^{-6}$ | 184 | Normal bulk screening only |

---

## Scope, Limitations, What Remains Open, and Weakest Step

- **Exact Scope:** All bulk equilibrium pole certifications and slit-pore calculations apply strictly to continuum-solvent Primitive Models (1:1 symmetric RPM, size-asymmetric 1:1 PM up to $a_+/a_- = 2$, and 3:1 PM) under MSA, HNC, White-Bear FMT + MSAc cDFT, and 3D Ewald/EW3DC Metropolis MC. They do not include explicit polarizable water molecules, molecular ion shape anisotropy, specific chemical ion-surface binding, or nuclear quantum effects. Our forensic audit of Prony-BIC directly inspects the opened preprint `arXiv:2408.15685` (SI Eqs. S6–S9, Figs. 1c, 2, 3, S71–S76) and tests the estimator itself on certified short-range correlation functions; we did not have access to Baker et al.'s raw AMOEBA MD trajectories or the paywalled final JCIS 2026 SI.
- **What Remains Open (`still_open`):**
  1. The microscopic chemical/structural origin of the slow ($48\text{ h}$), probe-radius-thresholded ($R = 2.1 \to 8.5\,\mu\text{m}$), shear-sensitive long-range repulsion in low-viscosity concentrated aqueous $\text{LaCl}_3$ (Tilger et al., `arXiv:2603.08326v2`), the $\sim 0.7\text{ nm}$ residual in 2 M NaCl SFB, and non-viscous bulk-like probes such as fluorescence surface-excess measurements (Gaddam & Ducker 2019) and re-entrant colloidal/brush swelling.
  2. The quantitative origin of the post-subtraction $2.5\text{–}4.0\text{ nm}$ velocity-dependent dSFA tails in `[C4mim][PF6]` (Cross et al. Fig. 2B), since short-range confinement-viscosity lubrication yields only $0.75$–$0.90\text{ nm}$ and the Reynolds-subtraction residual depends strongly on both an assumed shift $\delta b$ and detection floor $F_{\min}$ while predicting a steeper velocity ratio ($2.1$–$2.4$) than the reported central values ($1.6$).
  3. The microscopic origin and decay length of any slowly-relaxing repulsive stress in neat ionic-liquid SFA, including direct experimental separation of trapped-salt osmotic stress vs. confined structural-aging viscoelasticity via controlled retraction-rate and cantilever-stiffness ($K$-scaling) tests, and coupled 2D radial transport/squeeze-flow modeling beyond a static 1D onset $D_0$.
  4. Whether explicit molecular solvent hydrogen-bonding networks or electronic polarizability can produce concentrated-regime ($a/\lambda_D \ge 2.5$) bulk correlation lengths beyond the Primitive Model ceiling $\sim 1.03\,a$ without violating the Stillinger-Lovett sum rules (note that existing bulk SAXS and optical SHS measurements still find normal scaling $p \approx 1$–$2$).
- **Weakest Step (`weakest_step`):** Four steps warrant primary scrutiny: (i) in Part 1, while numerical Cauchy Argument-Principle contour integration finds zero hidden bulk poles inside $[-20, 20] \times [10^{-4}, 0.92\,\kappa_{\Re,1}]$ within HNC/MSA, exact 3D MC ($N \le 2048$) cannot exclude a hypothetical ultra-low-amplitude bulk mode buried below the MC statistical noise floor $\sigma[r\,g_{qq}] \sim 0.02\,\text{\AA}$ (though any such mode would have amplitude far too weak to explain $\sim 1\text{ mN/m}$ SFA forces); (ii) in Part 2, the static 1D trapped-salt calculation fixes a chosen reference separation $D_0$ and constant retention fraction $f_{\text{trap}}$, so its pressure follows the electrostatics-free algebraic compression curve $(D_0 - D)/(D - 1)$ with no intrinsic decay length—establishing only trapped-salt pressure magnitudes and short-time retraction sign at stated $(D_0, f_{\text{trap}})$ rather than a physical length scale; (iii) in Part 3 (continuous dSFA, Cross et al. Fig. 2B), the Reynolds-subtraction residual depends strongly on an unmeasured assumed shift $\delta b$ and detection floor $F_{\min}$ (with $\delta b = 0.5\text{ nm}$ giving $4.65\text{ nm}$, outside $4.0 \pm 0.5\text{ nm}$, and only a narrow $\delta b \in [0.437, 0.464]\text{ nm}$ sliver on a fine grid touching opposite outer edges of both bands), whereas our short-range confinement-viscosity model gives only $0.90$ and $0.75\text{ nm}$; (iv) in Part 3 (stepwise SFA, Cross et al. Fig. 1), the model uses representative spring stiffness $K = 200\text{ N/m}$ (since the PNAS main text omits exact $K$ and `pnas.2517939123.sapp.pdf` was behind a PMC redirect), though our $K$-sensitivity sweep ($100$–$1000\text{ N/m}$) confirms $\tau_{\text{cant}} \in [16, 157]\text{ s}$ across the full physical SFA range.

---

## Closest Prior Results & Novelty

- **Closest prior works (all opened and inspected):**
  - Cross, Garcia, Charlaix, & Kékicheff, *PNAS* **123**(7), e2517939123 (Feb 2026; `PMC12912969`): experimentally demonstrated short-range quasi-static screening ($0.50$–$0.75\text{ nm}$) in two neat ILs and multi-decade approach-speed relaxation, explicitly leaving the physical origin of the multi-decade relaxation and residual non-Newtonian tails open.
  - Baker, Elliott, Wanless, Webber, Craig, & Page, `arXiv:2408.15685` (pub. *J. Colloid Interface Sci.* **709**, 139953, May 2026): claimed simultaneous normal and anomalous bulk modes via Prony-BIC on MD $r\,g_{qq}(r)$.
  - Tilger et al., `arXiv:2603.08326v2` (Sep 2026): demonstrated opposite kinetic dependence ($\partial\lambda/\partial v < 0, t = 48\text{ h}, R = 2.1 \to 8.5\,\mu\text{m}$) in aqueous $\text{LaCl}_3$ CP-AFM.
  - Smith, Lee, & Perkin, *J. Phys. Chem. Lett.* **7**, 2157 (2016); Elliott et al., *Chem. Phys. Lett.* **843**, 141190 (2024); Shvydka & Karpov, `arXiv:2606.15492v2` (Jun 2026).
- **What is new here:**
  1. First **numerical Cauchy Argument-Principle winding-number pole census** across 80 symmetric, size-asymmetric, and 3:1 Primitive Model state points finding zero bulk equilibrium poles slower than $\lambda_{\text{lead}}$ in the searched MSA/HNC strip (with concentrated-regime $a/\lambda_D \ge 2.5$ ceilings $\le 1.03\,a$ in HNC and $\le 1.08\,a$ in MSA), paired with converged $N=512$–$2048$ 3D Ewald MC.
  2. First **quantitative forensic audit** of `arXiv:2408.15685`, identifying the omitted $1/\Delta r = 10\times$ factor in SI Eqs. (S6)–(S9) alongside canonical $NVT$ $-2r/N_{\text{pair}}$ spurious Yukawa modes and high-order $p/M \ge 0.31$ noise-pole blowup.
  3. First **unified model comparison** pairing equilibrium GC vs. trapped-salt Canonical cDFT pressures (with explicit non-exponential $(D_0 - D)/(D - 1)$ and $D_0$/window diagnostics) + 3D EW3DC slab MC and confined $\varepsilon_\perp(D)$ bounds with coupled cantilever/lubrication SFA/dSFA dynamics—quantifying both the shortfall of short-range confinement viscosity ($0.90, 0.75\text{ nm}$) and the $\delta b$-sensitivity of Reynolds-subtraction residuals for Cross et al. Fig. 2B, stepwise cantilever relaxation ($\tau_{\text{cant}} = 52$–$157\text{ s}$) and retraction sign-flip for Fig. 1, and the dimensionless timescale separation between Cross (2026) and Tilger (2026).

---

## Reproduction Instructions

All code and summary data reside in this folder (`code/` and `data/`):
- `code/part1_bulk_oz_poles.py` — Exact MSA, OZ+HNC, Cauchy Argument-Principle pole census (~6–9 min on 1 core).
- `code/mc_rpm_ewald.cpp` — C++17 3D bulk Ewald & EW3DC slab-Ewald Metropolis MC (~35 min total for all 11 bulk + slit runs on 1 core, or ~18 min on 2 cores).
- `code/part1_prony_audit.py` — Forensic audit of Baker et al. Prony-BIC vs. SVD Matrix Pencil (~1–2 s).
- `code/part2_slit_confinement.py` — 1D White-Bear FMT + MSAc cDFT (GC & Canonical pressures + non-exponential $D_0$/window/Derjaguin/IL-state/electrostatics-free diagnostics) + $\varepsilon_\perp(D)$ bounds (~45 s).
- `code/part3_noneq_sfa_afm.py` — Coupled SFA/dSFA/CP-AFM dynamical solver, $\delta b$ & viscosity sensitivity sweeps, and timescale map (~6 s).
- `code/reproduce.sh` — Full end-to-end single-core reproduction script.

Fast verification of Parts 1B, 2 (cDFT + $\varepsilon_\perp$), and 3 using saved reference/MC data runs in **< 60 seconds** from the submission root:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 code/part1_prony_audit.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 code/part2_slit_confinement.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 code/part3_noneq_sfa_afm.py
```
Full from-scratch reproduction (including HNC 80-point scan and all 11 3D C++ Ewald MC simulations):
```bash
bash code/reproduce.sh
```

## Opened Literature Sources & Searches Recorded

- **Opened sources:**
  1. Smith, Lee, & Perkin (JPCL 2016): `https://ora.ox.ac.uk/objects/uuid%3A76e7d24d-7a21-4f3a-a68d-184564cb225d/files/m60134e74d156c26a3f041f76db01ebe8`
  2. Elliott et al. (CPL 843, 141190, 2024): `https://openresearch-repository.anu.edu.au/server/api/core/bitstreams/a2cb9774-faab-4d2d-8d26-398ad77809d1/content`
  3. Baker et al. (`arXiv:2408.15685`, May 2026 JCIS 709:139953): `https://arxiv.org/pdf/2408.15685`
  4. Cross, Garcia, Charlaix, & Kékicheff (PNAS 123(7):e2517939123, Feb 2026): `https://pmc.ncbi.nlm.nih.gov/articles/PMC12912969/`
  5. Tilger et al. (`arXiv:2603.08326v2`, Sep 2026): `https://arxiv.org/pdf/2603.08326`
  6. Shvydka & Karpov (`arXiv:2606.15492v2`, Jun 2026): `https://arxiv.org/pdf/2606.15492`
- **Search queries run:** `"PMC12912969" OR "Short-range electrostatic screening in ionic liquids as inferred by direct force measurements" PNAS 2026`; `"underscreening" concentrated electrolytes ionic liquids 2025 2026 bulk surface relaxation SFA AFM`; `arXiv "2408.15685" OR "anomalous underscreening" OR "electrostatic screening length" concentrated electrolytes 2025 2026`; `"underscreening" "Perkin" 2025 OR 2026 SFA OR "screening length" OR "ionic liquid"`; `"underscreening" "Cross" OR "Kékicheff" OR "Charlaix" 2025 OR 2026 reply OR comment OR PNAS OR arXiv`; `"underscreening" concentrated electrolyte site:arxiv.org 2025 OR 2026`; `"screening length" "concentrated electrolytes" OR "ionic liquids" 2026 site:github.com OR site:zenodo.org OR "J. Chem. Phys." OR "Phys. Rev. Lett." OR "PNAS"`; `"Short-range electrostatic screening in ionic liquids" PNAS "Letter" OR "Reply" OR "Comment" OR "Perkin" 2026`; `"underscreening" "bulk" "surface" "relaxation" OR "hydrodynamic" OR "squeeze" concentrated electrolyte 2024 2025 2026`; `"anomalous underscreening" "molecular dynamics" OR "integral equation" OR "MSA" OR "HNC" OR "dressed ion" 2024 2025 2026`; `"Ribar" "Woodward" "Forsman" underscreening OR "Härtel" "Coupette" "underscreening" 2024 2025 2026`; `"Rondepierre" "Asymptotic Underscreening" OR "Dinpajooh" "Detecting underscreening" OR "Prony" "Baker" "underscreening" 2025 2026`; `"10.1073/pnas.2517939123" OR "2517939123" OR "10.1016/j.jcis.2026.139953" OR "2603.08326"`; `"Lhermerout" "Perkin" "Nanoconfined ionic liquids: Disentangling electrostatic and viscous forces" 2018`; `"Prony" "underscreening" OR "multimodal screening" "Baker" "Page" critique OR comment OR spurious OR noise 2025 2026`; `"Cats" "van Roij" OR "Zeman" "Kondrat" "Holm" "underscreening" slit confinement bulk decay length`; `"underscreening" "non-equilibrium" OR "nonequilibrium" OR "viscoelastic" OR "drainage" OR "relaxation" theory OR model 2024 2025 2026`.
