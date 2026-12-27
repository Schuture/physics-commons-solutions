# PC-003873: Signs, Timescales, Triggering, and Suppression Criteria for Interacting Climate Tipping Elements During Overshoot

## 1. Summary and Verdict Recommendation

Proposed verdict: **`result`** (exact analytical criteria for the stated ODE classes + converged quantitative validation on calibrated conceptual models of GIS, WAIS, AMOC, and Amazon; explicitly scoped *below* 3D coupled ESMs / TIPMIP simulations, which remain open).

This work directly addresses the still-open question of PC-003873:
> *"Under what conditions can one element's transition trigger a second transition that the external warming pathway alone would not cause, and under what conditions do the couplings suppress it?"*

and quantifies the **sign, magnitude, and response time** of the stability shifts for the four principal links (`GIS -> AMOC`, `AMOC -> GIS`, `WAIS -> AMOC`, `AMOC -> Amazon`) during finite-duration overshoots.

We establish two analytical theorems (and one cusp-unfolding corollary) that remove the four main restrictions of prior analytical safe-overshoot criteria (`arXiv:2602.19696`, Sinet et al. 2026; `arXiv:2509.03996`, Ritchie et al. 2025/2026): (i) restriction to asymptotically small, locally quadratic overshoot peaks, (ii) restriction to unidirectional destabilizing forcing (no competing stabilizing pulses), (iii) restriction to equal asymptotic baselines, and (iv) omission of bidirectional negative feedback (`AMOC -> GIS`). We test every result against converged numerical integration of published, calibrated coupled models (`arXiv:2602.19696` / `CascAnalytics.jl`, Cessi 1994, van Nes et al. 2014, SURFER / Robinson et al. 2012, and the 5-box Cimatoribus 2014 AMOC model from `ESD 15:859-873`, Sinet et al. 2024).

### Summary of Principal Links (Sign, Size, Response Time, Triggering/Suppression)

| Directed Link | Sign | Physical Coupling & Published Calibration | Stability Shift / Threshold Size | Response Time / Key Timescale |
| --- | --- | --- | --- | --- |
| **GIS $\to$ AMOC** | **Destabilizing** | Meltwater flux $-\gamma\dot{V}$ into North Atlantic (`arXiv:2602.19696` Sec. 4.2: ref. $\gamma=3.8$, $\theta_{\rm diff}=180$ yr, $\theta_{\rm melt}=470$ yr, $\epsilon_{\rm ref}=0.383$; 5-box `ESD 15:859`: $V_N=2.99\times 10^{15}\text{ m}^3$) | Cessi fold at $F_c=1.29367$ ($\delta=0.19367$, $\sigma_0=4.43619$, $F=2.97865$). Safe-volume limit at **all speeds**: $\gamma \le 0.7085$ ($\gamma\Delta V \le I_{\rm imp}=0.41789$). At $\gamma=3.8$: no-overshoot ends at $D_{\rm GIS}=2376$ yr ($\epsilon=1.3803$), unsafe starts at $1833$ yr ($\epsilon=1.7888$; **542 yr** safe-overshoot window). 5-box: $F_{N,c}=0.1141$ Sv, $P_{N,\rm crit}=1284.2$ yr (pub. `1284 yr`). | GIS tipping duration $8562$ yr (ref.) down to $\sim 1000$ yr ($\epsilon=3.3$); Cessi AMOC $1/(2k)=0.54$ fast units ($\approx 97$ yr); 5-box step 50%/90% at $1/2$ yr, slow complex mode $191$ yr ($550$ yr near $F_N=0.11$ Sv). |
| **AMOC $\to$ GIS** | **Stabilizing** | North Atlantic cooling $-\beta_T(Q_0 - Q)$ upon AMOC weakening ($\Delta T_{\rm off}\in[0,5]\,^\circ\mathrm{C}$, matching Jackson et al. 2015 / Klose et al. 2024 range; fixed ocean timescale $\theta_{\rm diff}=180$ yr so $\theta_{\rm melt}(\epsilon)=180\text{ yr}/\epsilon$) | Pre-tipping effective-inertia multiplier $\tau_{\rm eff}/\tau_{\rm melt}=1+\hat{s}\beta_T\gamma\epsilon|Q_{\rm on}'(\nu)|$: $+15.9\%$ at $\epsilon_{\rm ref}, \Delta T_{\rm off}=3\,^\circ\mathrm{C}$ ($+26.4\%$ at $5\,^\circ\mathrm{C}$), diverging as $0.261(F_c-\nu)^{-1/2}$ ($149.4\times$ at $F_c-\nu=3.04\times 10^{-6}$). At $\epsilon=1.6$ ($\theta_{\rm melt}=112.5$ yr), $\gamma=3.8$: lengthens shortest tipping GIS overshoot from $1360\to 2614$ yr ($T_{\rm peak}=2.5\,^\circ\mathrm{C}, \Delta T_{\rm off}=4\,^\circ\mathrm{C}$) and $847\to 1543$ yr ($T_{\rm peak}=3.5\,^\circ\mathrm{C}, 3\,^\circ\mathrm{C}$). Shifts AMOC fold upward via exact Thm 2B: $2.589\to 4.246\,^\circ\mathrm{C}$ ($\Delta T_{\rm off}=3\,^\circ\mathrm{C}$, $\epsilon=1.6$); cusp unfolding at $\Lambda_{\rm crit}=0.3037$ ($\Delta T_{\rm off}^{\rm cusp}=5.91\,^\circ\mathrm{C}$ at $\epsilon=1.6$, $24.69\,^\circ\mathrm{C}$ at $\epsilon_{\rm ref}$). | Instantaneous in 3D ODE (lower bound on actual lag; atmospheric heat-transport adjustment $\sim$ years–decades omitted; see Weakest Step). At $\epsilon=1.6$ ($\theta_{\rm melt}=112.5$ yr), produces re-entrant rescue ($D_T\ge 2136$ yr at $T_{\rm peak}=3.0\,^\circ\mathrm{C}, \Delta T_{\rm off}=1.0\,^\circ\mathrm{C}$) and $3.6$–$5.4$ kyr relaxation oscillations ($3.60$–$5.38$ kyr at $\epsilon=1.6, \gamma=6.0$; $3.68$–$4.25$ kyr at $\epsilon=2.4, \theta_{\rm melt}=75.0$ yr, $\gamma=3.8$) if regrowth draws freshwater out of the ocean. |
| **WAIS $\to$ AMOC** | **Stabilizing** (in tested 5-box model; sign uncertain in general literature, `ESD 15:41-74`) | Southern Ocean meltwater $\frac{1}{4}F_S$ increases $S_n - S_{ts}$ gradient in 5-box Cimatoribus (`ESD 15:859`: $V_S=3.39\times 10^{15}\text{ m}^3$, fold slope $\delta_S=1.662$, static gain ratio $-g_S/g_N=1.916$) | Reproducing Sinet et al. (2024, `ESD 15:859`, Sec. 3 & Fig. 2d) at $P_N=1000$ yr (GIS alone collapses AMOC): WAIS suppresses AMOC collapse across $P_S\in[86, 1613]$ yr (agreeing with their Fig. 2d and upper limit $P_S\approx 1600$ yr). Lower tip at $P_{S,\min}=86.2$ yr, $\Delta t_{\max}=-145.2$ yr ($[-159.2, -133.9]$ yr, midpoint $-146.6$ yr at $P_S=100$ yr, matching their quoted small-$P_S$ optimum $\approx -150$ yr); horizontal midpoints sit at $-91.1$ to $-97.5$ yr across $P_S=600$–$1612$ yr (e.g., $[-358.4, +163.5]$ yr at $P_S=1200$ yr). | 5-box step 50%/90% at $11/21$ yr (vs $1/2$ yr for $F_N$), impulse peak at $6$ yr (vs $0$ yr for $F_N$), and linearized differential first-moment lag $\tau_S-\tau_N=+190.4$ yr at the ON state ($+202$ yr near the fold, due to compensating tropical-box $-F_N$ sign reversal, $h_N(20\text{ yr})=+0.445>0$). Slow-forcing rate scaling ($r=1\to 0.03125$) and an internal 5-box same-box routing ablation ($F_S=0$, midpoints $-9.4$ to $+5.1$ yr) isolate southern-to-northern inter-box routing as the dynamical source of the negative shift. |
| **AMOC $\to$ Amazon** | **Destabilizing** (basin-region parameterization of `arXiv:2602.19696` Sec. 4.1; sign varies regionally in literature) | Precipitation shift $\gamma\Delta Q(x,y)$ in van Nes et al. (2014) forest model ($P_d=3.9$, forest fold $P_{d,c}=1.9280$ mm day$^{-1}$, $\delta=1.9720$, $\sigma_0=0.000823$, $F=0.04057$) | No-overshoot ends at $\gamma=0.55465$ mm day$^{-1}$/unit $Q$. For $r=10^{-4}$ ($\tau_R=3333.3$, matching `arXiv:2602.19696` Fig. 4c), $\gamma_c$ rises from $0.55966$ ($\epsilon=0.001$) to $0.57694$ ($\epsilon=0.045$); for $r=10^{-2}$, $\gamma_c=0.57878$ ($\epsilon=1/180$) to $0.59993$ ($\epsilon=0.045$). Theorem 1 matches full 4D ODE to $\le 0.05\%$ ($r=10^{-4}$) and $\le 0.09\%$ ($r=10^{-2}$), vs Result 3.1 error $+48.3\%$ and $+56.6\%$. | Fast vegetation/precipitation mode ($\theta_{\rm veg}=1$ yr, $r_P=1$ yr$^{-1}$, fast eigenvalue $-1.003$ yr$^{-1}$) vs AMOC tipping $50$–$2230$ yr. Precipitation lag alters $\gamma_c$ by $<0.00004$ ($<0.01\%$); $>99\%$ of Result 3.1's error is non-parabolicity of $\Delta Q(t)$. At $r=10^{-4}, \epsilon\ge 0.015$, the forcing remains past the fold for $\Delta\tau\approx 41$–$91$ slow units ($2$–$3$ kyr at $\theta_{\rm diff}=1/\epsilon$ yr), recovering only as rising $F(t)$ lifts $Q_{\rm off}(F)$. |

---

## 2. Closest Prior Literature and What Is New

### Sources opened and read directly
1. **Sinet, Delmeire, Ritchie, Dijkstra & von der Heydt (2026)**, *"A Criterion for Safe Overshoot in Coupled Tipping Systems"*, *Chaos* / [arXiv:2602.19696](https://arxiv.org/abs/2602.19696) (code: `sachasinet/CascAnalytics`). Derives asymptotic Result 3.1 and Corollary 3.1 for *unidirectional*, *small* $O(\epsilon^{(i+2)/2})$ overshoots with *quadratic* peaks, no back-coupling, and no external forcing on the fast subsystem. Explicitly notes Result 3.1 breaks down on asymmetric `AMOC -> Amazon` dips (Sec. 4.1) and lists feedback loops and non-minimal interactions as future work (Sec. 5).
2. **Ritchie, Bastiaansen, von der Heydt & Ashwin (2026)**, *"The Role of Coupling and Timescales for Interacting Tipping Elements"*, *SIADS* [10.1137/25M180367X](https://doi.org/10.1137/25M180367X) / [arXiv:2509.03996v2](https://arxiv.org/abs/2509.03996). Classifies unidirectional cascade timing sequences (`UB/DaUB/DoUB/DwUB/UwDB/UoDB/UaDB`) without bidirectional feedback or quantitative suppression bounds.
3. **Wunderling et al. (2024)**, *"Climate tipping point interactions and cascades: a review"*, *Earth Syst. Dynam.* 15, 41–74 ([10.5194/esd-15-41-2024](https://doi.org/10.5194/esd-15-41-2024)), Table 1 (interaction signs, confidence levels).
4. **Sinet, Ashwin, von der Heydt & Dijkstra (2024)**, *"AMOC stability amid tipping ice sheets: the crucial role of rate and noise"*, *Earth Syst. Dynam.* 15, 859–873 ([10.5194/esd-15-859-2024](https://doi.org/10.5194/esd-15-859-2024)). Numerically maps the 5-box Cimatoribus AMOC stabilization region at $P_N=1000$ yr in Sec. 3 and Fig. 2 (especially Fig. 2d), reporting the upper limit $P_S\approx 1600$ yr, a negative optimal lag ($\Delta t_{\max}^{\rm opt}\approx -150$ yr at the small-$P_S$ tip), and $P_{N,\rm crit}=1284$ yr; gives an analytic formula only for the *static* no-overshoot boundary (Appendix B), not a 1D-fold spectral parity analysis or linearized impulse-response lag decomposition.
5. **Klose, Donges, Feudel & Winkelmann (2024)**, *"Rate-induced tipping cascades arising from interactions between the Greenland Ice Sheet and the Atlantic Meridional Overturning Circulation"*, *Earth Syst. Dynam.* 15, 635–652 ([10.5194/esd-15-635-2024](https://doi.org/10.5194/esd-15-635-2024)). Numerically explores bidirectional `GIS <-> AMOC` under ramping forcing (Sec. 4.3); derives no timescale renormalization, fold-shift formula, cusp threshold, or overshoot phase boundary.
6. **Couplet & Crucifix (2025)**, [egusphere-2025-4959](https://doi.org/10.5194/egusphere-2025-4959) (SURFER v3.0 millennial cascade simulations).
7. **Ritchie et al. (2026)**, *Environ. Res. Lett.* 21, 043001 ([10.1088/1748-9326/ae3cad](https://pure.iiasa.ac.at/id/eprint/21338/2/Ritchie_2026_Environ._Res._Lett._21_043001.pdf)), review restating tipping-element interactions as open.
8. **Lux-Gottschalk & Ritchie (2025)**, *Earth Syst. Dynam.* 16, 1153–1168 ([10.5194/esd-16-1153-2025](https://doi.org/10.5194/esd-16-1153-2025)). Uses $\operatorname{sech}^2$ forcing numerically with the inverse-square law; does not derive the exact Pöschl–Teller closed-form threshold or Schrödinger/Birman–Schwinger criterion.

### Search-only (not opened as full PDF)
- Wunderling et al. (2024) *Nat. Commun.* `10.1038/s41467-024-49863-0`, Fang et al. (2026) *Natl. Sci. Rev.* `10.1093/nsr/nwag478`, Sinet et al. (2025) *Sci. Adv.* `10.1126/sciadv.adw3852` (CLIMBER-X WAIS–AMOC), Faure Ragani & Dijkstra (2025) *ESD* `10.5194/esd-16-1287-2025`, Soons et al. (2025) `arXiv:2504.12832`, Ackermann et al. Zenodo `10.5281/zenodo.18718689` (API unreachable here). Targeted web searches for `"Birman-Schwinger"`, `"Sturm comparison"`, `"Schrödinger"`, `"Pöschl-Teller"`, `"timescale renormalization"` combined with `"tipping"` / `"overshoot"` up to Dec 2026 returned no prior publication containing Theorems 1 or 2/2B.

### What is new here
1. **Theorem 1** (exact Riccati–Schrödinger / Birman–Schwinger criterion for arbitrary finite-amplitude, asymmetric, signed multi-pulse forcings with unequal baselines $\nu_\pm < b$), yielding (a) the exact Pöschl–Teller threshold $M_{\rm crit}(\tau) = \delta + \tau^{-1}\sqrt{\delta/\sigma_0}$ valid for *all* $\tau\in(0,\infty)$, (b) the universal sharp Sobolev safe-volume bound $\int p_+(t)\,dt \le 2\sqrt{\delta/\sigma_0}$ (exact in the impulsive limit), (c) Hilbert–Schmidt Birman–Schwinger safe bounds (positive-part and signed), (d) variational exponential and Gaussian sufficient-triggering bounds, and (e) exact parity invariance $\Delta t \leftrightarrow -\Delta t$ for symmetric competing pulses in any 1D fold normal form.
2. **Resolution of the `arXiv:2602.19696` Result 3.1 / Corollary 3.1 breakdown**: error reduced from $+48.3\%$ / $+56.6\%$ to $\le 0.05\%$ / $\le 0.09\%$ on `AMOC -> Amazon` (showing $>99\%$ is profile non-parabolicity, and that at $r=10^{-4}, \epsilon\ge 0.015$ recovery relies on rising $F(t)$ lifting $Q_{\rm off}(F)$ over $\Delta\tau\approx 41$–$91$ slow units), and from $+3145\%$ to $3\times 10^{-8}$ on fast canonical cubic pulses (Corollary 3.1 diverges as $\tilde{\epsilon}^{+1/2}$ whereas the true threshold drops monotonically to $\frac{2}{3}\sqrt{\delta/\sigma_0}$).
3. **Dynamical origin of the 5-box negative WAIS-first shift (building on reproduction of Sinet et al. 2024 Sec. 3 & Fig. 2d)**: reproducing the 5-box stabilization region at $P_N=1000$ yr across $P_S\in[86,1613]$ yr confirms agreement with their Fig. 2d and reconciles their quoted small-$P_S$ tip optimum ($\approx -150$ yr; here $-145.2$ yr at $P_S=86.2$ yr) with the horizontal window midpoints ($-91.1$ to $-97.5$ yr across $P_S=600$–$1612$ yr). Because Theorem 1 proves exact parity symmetry ($\Delta t_{\max}\leftrightarrow -\Delta t_{\max}$, midpoint $0$) for any 1D scalar fold normal form, the negative shift is an intrinsically multi-box effect; linearized 5-box impulse-response analysis ($\tau_S-\tau_N=+190.4$ yr at the ON state, $+202.6$ yr near the fold), six-point slow-forcing rate scaling ($r=1\to 0.03125$), and an internal 5-box same-box routing ablation ($F_S=0$ at $P_N=1000$ yr, shifting midpoints to $-9.4$ to $+5.1$ yr) isolate southern-to-northern inter-box routing as its source.
4. **Theorems 2 and 2B for bidirectional `GIS <-> AMOC`**: exact pre-tipping effective-timescale renormalization $\tau_{\rm eff}(\nu)/\tau_{\rm melt} = 1 + \hat{s}\beta_T\gamma\epsilon|Q_{\rm on}'(\nu)|$ (verified to $2.2\times 10^{-11}$, diverging as $(F_c-\nu)^{-1/2}$), exact feedback-shifted fold formula $T_{\rm fold}(\Lambda)$ maximizing over $Q\in[Q_{\rm on},Q_c]$ (verified to $\le 3.4\times 10^{-4}\,^\circ\mathrm{C}$), exact cusp-unfolding gain $\Lambda_{\rm crit}=0.3037$, full triggering/suppression/rescue phase diagrams (using the consistent timescale $\theta_{\rm melt}(\epsilon)=\theta_{\rm diff}/\epsilon$ at fixed $\theta_{\rm diff}=180$ yr), re-entrant rescue ($D_T\ge 2136$ yr at $T_{\rm peak}=3.0\,^\circ\mathrm{C}, \Delta T_{\rm off}=1.0\,^\circ\mathrm{C}, \epsilon=1.6$), and demonstration that regrowth-freshwater sign (`sym=True` vs melt-only `sym=False`) controls whether AMOC recovers or locks collapsed (and whether $3.6$–$5.4$ kyr relaxation oscillations exist).

---

## 3. Analytical Results and Proofs

### Theorem 1 (Exact Riccati–Schrödinger / Birman–Schwinger Criterion)

Consider the canonical 1D fold normal form (center-manifold reduction of any smooth subsystem satisfying Assumption A1 of `arXiv:2602.19696`, rescaled by $w = w_0^\top (y - y_b)/\alpha_0$):
$$\frac{dw}{dt} = (\nu(t) - b) + \sigma_0 w^2, \qquad \sigma_0 := \frac{F^2}{2} = \frac{1}{4}\lim_{\nu \to b^-} \frac{\lambda^2(\nu)}{b - \nu} > 0, \tag{1}$$
where $\nu(t) = \nu_{\rm ext}(t) + \sum_j \gamma_j \epsilon_j^{i_j} c_j(t)$ is continuous (or piecewise continuous) and approaches sub-critical limits $\nu_\pm := \lim_{t\to\pm\infty}\nu(t) < b$, with $\nu(t) - \nu_\pm \in L^1(\mathbb{R}_\pm)$. Define
$$k_\pm := \sqrt{\sigma_0(b - \nu_\pm)} > 0, \qquad q(t) := \sigma_0(b - \nu(t)), \qquad L := -\frac{d^2}{dt^2} + q(t) \quad \text{on } L^2(\mathbb{R}).$$
(When $\nu_+ = \nu_- = \nu_\infty$, write $\delta := b - \nu_\infty$, $k := \sqrt{\sigma_0\delta}$, $p(t) := \nu(t) - \nu_\infty$, and $L = -\partial_t^2 + k^2 - \sigma_0 p(t)$.)

**Claim.** Let $w_*(t)$ be the unique pullback tracking solution satisfying $\lim_{t\to-\infty} w_*(t) = -k_-/\sigma_0$. Then:
1. *(Exact classification)* $w_*(t)$ exists globally and recovers to $-k_+/\sigma_0$ as $t\to+\infty$ (**safe overshoot**) if $\inf\sigma(L) > 0$; $w_*(t)$ blows up to $+\infty$ in finite time (**unsafe / tipping**) if $\inf\sigma(L) < 0$; and $w_*(t)$ converges to the unstable saddle $+k_+/\sigma_0$ (**critical edge state**) if $\inf\sigma(L) = 0$. Equivalently, for $\nu_+ = \nu_- = \nu_\infty$ and $A := -\partial_t^2 + k^2$, safe $\iff \sup\sigma(\mathcal{B}_k) < 1$ where $\mathcal{B}_k := A^{-1/2}(\sigma_0 p)A^{-1/2}$ is a compact self-adjoint Birman–Schwinger operator.
2. *(Exact Pöschl–Teller threshold, all $\tau>0$)* For $p(t) = M\operatorname{sech}^2(t/\tau)$ with $\nu_+ = \nu_- = \nu_\infty$, the exact boundary separating safe from unsafe overshoot is
   $$M_{\rm crit}(\tau) = \delta + \frac{1}{\tau}\sqrt{\frac{\delta}{\sigma_0}}, \qquad w_{\rm edge}(t) = \frac{k}{\sigma_0}\tanh\!\left(\frac{t}{\tau}\right). \tag{2}$$
   As $\tau\to 0$ with $I = 2M\tau$ fixed, $I_{\rm crit}\to I_{\rm imp} := 2\sqrt{\delta/\sigma_0}$. As $\tau\to\infty$, $(M_{\rm crit}-\delta)\tau/\sqrt{\delta/\sigma_0}=1$, matching the quadratic-peak harmonic-oscillator limit of `arXiv:2602.19696` Result 3.1 ($F(M-\delta)/\sqrt{2c}=1$ with $c = M/\tau^2 \approx \delta/\tau^2$).
3. *(Universal safe-volume bound, all shapes and speeds)* For $\nu_+ = \nu_- = \nu_\infty$ and any continuous $p\in L^1(\mathbb{R})$ with $p_+ := \max(p,0)$,
   $$\int_{-\infty}^{\infty} p_+(t)\,dt \le I_{\rm imp} = 2\sqrt{\frac{\delta}{\sigma_0}} \quad \Longrightarrow \quad \text{strictly safe (no tipping)}. \tag{3}$$
   Equality is attained only in the distributional impulsive limit $p(t) = I_{\rm imp}\,\delta(t - t_0)$.
4. *(Hilbert–Schmidt safe bounds)* For $\nu_+ = \nu_- = \nu_\infty$ and $p\in L^1(\mathbb{R})$,
   $$\mathcal{I}_2(q) := \frac{\sigma_0^2}{4k^2}\iint_{\mathbb{R}^2} q(t)q(s)\,e^{-2k|t-s|}\,dt\,ds < 1 \quad \Longrightarrow \quad \text{strictly safe}, \tag{4}$$
   valid for *both* $q = p_+$ (monotone, strictly tighter than (3) for all finite durations) and signed $q = p$ (capturing moderate cancellation between destabilizing and stabilizing pulses).
5. *(Variational sufficient-triggering bounds)* Tipping is guaranteed if there exist $t_0\in\mathbb{R}$ and $\mu>0$ (or $w>0$) such that
   $$\frac{\sigma_0 \int_{\mathbb{R}} p(t)\,e^{-2\mu|t-t_0|}\,dt}{\mu + k^2/\mu} > 1 \qquad \text{or} \qquad \frac{\sigma_0 \int_{\mathbb{R}} p(t)\,e^{-(t-t_0)^2/(2w^2)}\,dt}{\sqrt{2\pi}\,w\,(k^2 + \frac{1}{4w^2})} > 1. \tag{5}$$
   The exponential bound is sharp in the impulsive limit; the Gaussian bound is sharp for quadratic peaks.
6. *(Parity invariance of competing pulses)* If $p(t;\Delta t) = p_G(t) - p_W(t - \Delta t)$ with even $p_G, p_W$ and $\nu_+=\nu_-$, then $p(-t;\Delta t) = p(t;-\Delta t)$, so the unitary reflection $(\mathcal{P}\psi)(t)=\psi(-t)$ maps $L(\Delta t)$ onto $L(-\Delta t)$. Hence $\sigma(L(\Delta t)) = \sigma(L(-\Delta t))$ identically for all finite amplitudes and durations.

**Proof sketch (complete in `solution.md`):**
- *Riccati–Liouville map:* Set $u(t) = \exp(-\sigma_0\int_{t_0}^t w_*(s)\,ds) > 0$ on the maximal existence interval $(-\infty, T_{\max})$. Then $u'=-\sigma_0 w_* u$ and $u'' = -\sigma_0(w_*' - \sigma_0 w_*^2)u = q(t)u$, so $Lu = 0$. Since $w_*(t)\to -k_-/\sigma_0$ as $t\to-\infty$, $u'/u \to +k_-$ and $u(t)\sim c_- e^{k_- t}$ (unique recessive solution up to scalar). Because $q(t)-k_\pm^2 \in L^1(\mathbb{R}_\pm)$, Weyl's theorem gives $\sigma_{\rm ess}(L) = [\min(k_-^2,k_+^2),\infty) \subset (0,\infty)$, so any spectrum in $(-\infty,0]$ consists of simple discrete eigenvalues (Sturm–Liouville).
- *Part 1:* If $E_0 = \inf\sigma(L) < 0$, let $\phi_0 > 0$ be the ground state ($L\phi_0 = E_0\phi_0$, i.e. $\phi_0'' = (q - E_0)\phi_0$, decaying like $e^{-\kappa_\pm|t|}$ with $\kappa_\pm = \sqrt{k_\pm^2 - E_0} > k_\pm$). If $T_{\max}=\infty$, Levinson's theorem implies $u(t)=O(e^{k_+ t})$ as $t\to+\infty$, so $u\phi_0, u'\phi_0, u\phi_0' \to 0$ at $\pm\infty$. Integrating $(u'\phi_0 - u\phi_0')' = u''\phi_0 - u\phi_0'' = q u\phi_0 - (q - E_0)u\phi_0 = +E_0 u\phi_0$ gives $0 = +E_0 \int_{\mathbb{R}} u\phi_0\,dt < 0$ (since $E_0 < 0$ and $u\phi_0 > 0$), contradiction. Thus $u$ has a first simple zero $T_{\max}<\infty$ with $u'(T_{\max})<0$, so $w_*(t)\to+\infty$. Conversely, if $T_{\max}<\infty$, define $\psi = u\mathbf{1}_{(-\infty,T_{\max})} \in H^1(\mathbb{R})\setminus\{0\}$; integrating by parts gives $\mathcal{Q}[\psi] = \int_{-\infty}^{T_{\max}} [(u')^2 + qu^2]dt = [uu']_{-\infty}^{T_{\max}} + \int u Lu\,dt = 0$, hence strictly $\inf\sigma(L) < 0$ (since $u'(T_{\max}) < 0$ gives $\psi$ a corner at $T_{\max}$, so $\psi$ cannot be a $C^1$ eigenfunction achieving the ground-state minimum). Thus $E_0 \ge 0 \implies T_{\max} = \infty$ and $u > 0$ on $\mathbb{R}$. For $E_0 > 0$, the $e^{k_+ t}$ coefficient cannot vanish (else $u\in H^1$ gives eigenvalue $0$), so $w_*(t) = -u'/(\sigma_0 u) \to -k_+/\sigma_0$. At $E_0 = 0$, $u$ is the positive ground state, $u\sim c_+ e^{-k_+ t}$, so $w_*\to +k_+/\sigma_0$. For Birman–Schwinger, $L = A^{1/2}(I - \mathcal{B}_k)A^{1/2}$ with $A>0$ and $\mathcal{B}_k$ compact self-adjoint (since $p\in L^1$), so $\inf\sigma(L) > 0 \iff \sup\sigma(\mathcal{B}_k) < 1$ by the min-max principle.
- *Part 2:* Direct differentiation of $u(t)=\operatorname{sech}^{k\tau}(t/\tau)>0$ gives $-u'' + (k^2 - \frac{k\tau(k\tau+1)}{\tau^2}\operatorname{sech}^2(t/\tau))u = 0$; matching $\sigma_0 M = k^2 + k/\tau$ gives (2) and $w = -u'/(\sigma_0 u) = (k/\sigma_0)\tanh(t/\tau)$. Verified symbolically (`residual = 0`) in Module 1.
- *Part 3:* For any $\psi\in H^1(\mathbb{R})$ and $t_0\in\mathbb{R}$, $2\psi(t_0)^2 = \int_{-\infty}^{t_0} 2\psi\psi'dt - \int_{t_0}^\infty 2\psi\psi'dt \le \int_{\mathbb{R}}(k^{-1}(\psi')^2 + k\psi^2)dt$, hence $\|\psi\|_\infty^2 \le (2k)^{-1}\langle\psi, A\psi\rangle$. Thus $\langle\psi, L\psi\rangle \ge (1 - \frac{\sigma_0\|p_+\|_{L^1}}{2k})\langle\psi, A\psi\rangle$. For continuous $p\in L^1$, strict inequality holds even at equality because no $H^1$ function is simultaneously $e^{-k|t-t_0|}$ and supported at a single point.
- *Part 4:* Since $A^{-1}$ has Green's kernel $K_k(t,s)=(2k)^{-1}e^{-k|t-s|}$, $\sup\sigma(\mathcal{B}_k)^2 \le \operatorname{Tr}(\mathcal{B}_k^2) = \operatorname{Tr}((A^{-1}V)^2) = \frac{\sigma_0^2}{4k^2}\iint p(t)p(s)e^{-2k|t-s|}dt\,ds$. (Note: for very large negative $p$, negative eigenvalues of $\mathcal{B}_k$ inflate $\operatorname{Tr}(\mathcal{B}_k^2)$ even though $\sup\sigma(\mathcal{B}_k)$ falls; $q=p_+$ avoids this.)
- *Part 5:* Plug $\psi(t) = e^{-\mu|t-t_0|}$ or $e^{-(t-t_0)^2/(4w^2)}$ into $\mathcal{Q}[\psi] < 0$; by Rayleigh–Ritz, $E_0 < 0$.
- *Part 6:* Direct change of variables $t\mapsto -t$. $\square$

*(Subtle note on `arXiv:2602.19696` eq. (1) vs (9): in our canonical scaling $w' = \Delta\nu + \sigma_0 w^2$, a parabolic overshoot $\Delta\nu = M(1 - 4t^2/D^2)$ has $c = 4M/D^2$, giving $\sigma_0 M < \sqrt{\sigma_0 c} \iff (4\sigma_0) M D^2 < 16$, matching `2602.19696` eq. (1) with $\sigma = 4\sigma_0 = 2F^2$.)*

### Theorem 2 & Corollary 2B (Bidirectional Slow–Fast `GIS <-> AMOC`)

Consider the bidirectional extension of `arXiv:2602.19696` eqs. (61)–(63) in slow time $\tau = t_{\rm yr}/\theta_{\rm melt}(\epsilon)$ ($\epsilon = \theta_{\rm diff}/\theta_{\rm melt}(\epsilon)$, with the ocean diffusive timescale held fixed at $\theta_{\rm diff}=180$ yr as in Module 3A and `arXiv:2602.19696` Sec. 4.2, so $\theta_{\rm melt}(\epsilon)=180\text{ yr}/\epsilon$: $470$ yr at $\epsilon_{\rm ref}=180/470\approx 0.383$, $112.5$ yr at $\epsilon=1.6$, and $75.0$ yr at $\epsilon=2.4$):
$$\begin{aligned}
V' &= f_0(V) - \hat{s}\big(\delta T(\tau) - \beta_T(Q_0 - Q(x,y))\big), \\
\epsilon x' &= -\alpha(x-1) - x Q(x,y), \\
\epsilon y' &= F_0 - \gamma\epsilon\,\Phi(V') - y Q(x,y),
\end{aligned} \tag{6}$$
where $f_0(V) = -V^3 + \frac{3}{2}(V_m+V_p)V^2 - 3V_m V_p V + a_0$, $\hat{s} = \frac{(V_p-V_m)^3}{2(T_p-T_m)} > 0$, $\beta_T = \Delta T_{\rm off}/(Q_0 - Q_{\rm off}) \ge 0$, and $\Phi(v) = v$ (symmetric freshwater coupling) or $\Phi(v) = \min(v, 0)$ (melt-only capped).

On the attracting strong AMOC slow manifold ($\nu = F_0 - \gamma\epsilon V' < F_c$, $Q = Q_{\rm on}(\nu)$ with $Q_{\rm on}'(\nu) < 0$), substituting $Q = Q_{\rm on}(\nu)$ yields $G(V') = f_0(V) - \hat{s}\delta T(\tau)$ with $G(v) := v - \hat{s}\beta_T(Q_0 - Q_{\rm on}(F_0 - \gamma\epsilon v))$ (for $v < 0$ in both $\Phi$ choices).

- **Theorem 2 (Effective-timescale renormalization):** $G'(v) = 1 + \hat{s}\beta_T\gamma\epsilon\,|Q_{\rm on}'(\nu)| \ge 1$ everywhere on the upper branch, so $G$ is strictly increasing and invertible. Differentiating $V' = G^{-1}(f_0(V)-\hat{s}\delta T)$ gives the exact local sensitivity (effective GIS timescale):
  $$\frac{\tau_{\rm eff}(\nu)}{\tau_{\rm melt}} = G'(V') = 1 + \hat{s}\beta_T\gamma\epsilon\,|Q_{\rm on}'(\nu)|, \tag{7}$$
  which diverges as $C(F_c - \nu)^{-1/2}$ as $\nu \to F_c^-$ (since $|Q_{\rm on}'(\nu)| \propto (F_c - \nu)^{-1/2}$ at a generic fold). In the weak-melting linear regime, scaling $\tau \to \tau_{\rm eff}$ multiplies the safe overshoot product $MD^2$ by $(\tau_{\rm eff}/\tau_{\rm melt})^2$.
- **Corollary 2B (Exact feedback-shifted AMOC fold & cusp unfolding):** Let $\Lambda := \gamma\epsilon\hat{s}\beta_T \ge 0$ be the dimensionless loop gain and $F_{\rm eq}(Q)$ the Cessi equilibrium curve. At frozen $V$ (with $v < 0$), fast AMOC equilibria solve $F_{\rm eq}(Q) - \Lambda Q = F_0 - \gamma\epsilon(f_0(V) - \hat{s}\delta T) - \Lambda Q_0$. Therefore:
  1. For $\Lambda < \Lambda_{\rm crit} := \max_{Q\in[Q_{\rm on},Q_c]} F_{\rm eq}'(Q)$ ($=0.30365$ for Cessi at $\alpha=3600,\mu^2=6.2$), AMOC remains bistable and loses its strong branch at the *slid* fold $Q_*(\Lambda) \le Q_c$ satisfying $F_{\rm eq}'(Q_*) = \Lambda$, giving the exact warming threshold (at $V=V_p$):
     $$T_{\rm fold}(\Lambda) = T_p + \frac{1}{\hat{s}\gamma\epsilon}\max_{Q\in[Q_{\rm on},Q_c]}\Big[F_{\rm eq}(Q) - F_0 + \Lambda(Q_0 - Q)\Big]. \tag{8}$$
     Notice evaluating at $Q=Q_c$ underestimates $T_{\rm fold}$ by an $O(\Lambda^2)$ positive fold-sliding term.
  2. For $\Lambda > \Lambda_{\rm crit}$, the two AMOC folds annihilate in a cusp bifurcation: $F_{\rm eq}(Q) - \Lambda Q$ is strictly decreasing everywhere, eliminating abrupt AMOC tipping in favor of a smooth intermediate-AMOC branch.

---

## 4. Numerical Validation, Convergence, and Results

### 4.1 Module 1: Symbolic Verification, Convergence, and Limiting Cases (`01_theory_and_limiting_cases.py`)

All 7 symbolic identities in `sympy` evaluate identically to `0` (or exact target expressions): `poschl_teller_schrodinger_residual = 0`, `poschl_teller_riccati_residual = 0`, `harmonic_oscillator_residual_at_M_sqrt_c_over_sigma0 = 0`, `poschl_teller_impulsive_volume_limit = 2*sqrt(delta)/sqrt(sigma0)`, `poschl_teller_slow_ratio = 1`, `competing_pulse_parity_diff = 0`.

**Grid & domain convergence for Pöschl–Teller ($\delta=0.2, \sigma_0=2.0, \tau=1.0$, exact $M_{\rm crit}=0.51622777$, $k=0.632456$):**

| $N$ ($kL=20$) | $\Delta t$ | Order-2 FD rel. err | Order-4 FD rel. err | Birman–Schwinger $\lambda_{\max}-1$ | $kL$ ($N$ matched) | Order-4 rel. err |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 201 | 0.31623 | $2.25\times 10^{-3}$ | $6.54\times 10^{-5}$ | $+6.62\times 10^{-3}$ | 4.0 (641) | $1.32\times 10^{-3}$ |
| 401 | 0.15811 | $5.59\times 10^{-4}$ | $4.20\times 10^{-6}$ | $+1.65\times 10^{-3}$ | 6.0 (961) | $2.42\times 10^{-5}$ |
| 801 | 0.07906 | $1.40\times 10^{-4}$ | $2.65\times 10^{-7}$ | — | 8.0 (1281) | $4.43\times 10^{-7}$ |
| 1601 | 0.03953 | $3.49\times 10^{-5}$ | $1.66\times 10^{-8}$ | — | 12.0 (1921) | $8.86\times 10^{-10}$ |
| 3201 | 0.01976 | $8.72\times 10^{-6}$ | $1.03\times 10^{-9}$ | — | 16.0 (2561) | $1.04\times 10^{-9}$ |
| **6401** (ref.+) | **0.00988** | **$2.18\times 10^{-6}$** | **$7.23\times 10^{-11}$** | — | **24.0 (3841)** | **$1.03\times 10^{-9}$** |

Clean $O(\Delta t^2)$, $O(\Delta t^4)$, and exponential domain convergence (plateauing at $1.03\times 10^{-9}$ from $\Delta t$ truncation). All production runs in Modules 2–3 use `N=3001–4001` (or graded FEM `N_core=1201`), verified against one refinement beyond (`N=6401` / `8001` / `N_core=3201`).

**Limiting cases (`skew` asymmetric pulse $p(t)=e(t/\tau)e^{-t/\tau}\mathbf{1}_{t>0}$ and `cubic` heteroclinic pulse $\dot{X}=\tilde{\epsilon}(3X-X^3+2)$):**
- **Pöschl–Teller sweep** ($k\tau \in [0.05, 20]$): `DOP853` Riccati ODE matches Eq. (2) at every point across $400\times$ variation in duration.
- **Skew asymmetric pulse** ($k\tau \in [0.10, 10.0]$): Theorem 1 matches exact ODE to $1.2\times 10^{-4}$ ($k\tau=0.1$) down to $8.0\times 10^{-9}$ ($k\tau=10$), while the local parabola ratio (`arXiv:2602.19696` Result 3.1) is only $0.256$–$0.696$ (30%–74% error even at $k\tau=10$). Hilbert–Schmidt safe bound `HS+` stays $>1$ everywhere and tightens to $1.003$ ($k\tau=0.10$), $1.016$ ($0.25$), $1.049$ ($0.50$), $1.129$ ($1.00$). Variational triggering bounds stay $<1$ everywhere (`vExp` $=0.960$ at $0.10$; `vG` $=0.987$–$0.999$ at $1.0$–$10.0$).
- **Canonical cubic heteroclinic pulse** (exact test of `arXiv:2602.19696` Corollary 3.1; $\delta=0.2, \sigma_0=2.0$, Sobolev limit $\tilde\gamma_{\rm sob} = \frac{1}{3}I_{\rm imp} = 0.21082$):

| $\tilde{\epsilon}$ | $\tilde\gamma_c$ (ODE) | $\tilde\gamma_c$ (Thm 1) | Thm 1 err | $\tilde\gamma_c$ (Cor. 3.1) | Cor. 3.1 err | $V/I_{\rm imp}$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.020 | 2.77103 | 2.77103 | $1.22\times 10^{-6}$ | 2.78927 | $+0.66\%$ | 13.144 |
| 0.050 | 1.26747 | 1.26747 | $3.87\times 10^{-7}$ | 1.31392 | $+3.66\%$ | 6.012 |
| 0.100 | 0.76277 | 0.76277 | $1.49\times 10^{-7}$ | 0.85895 | $+12.6\%$ | 3.618 |
| 0.200 | 0.50609 | 0.50609 | $8.94\times 10^{-8}$ | 0.71225 | $+40.7\%$ | 2.401 |
| 0.500 | 0.34516 | 0.34516 | $2.98\times 10^{-8}$ | 0.93935 | $+172\%$ | 1.637 |
| 1.000 | 0.28671 | 0.28671 | $2.98\times 10^{-8}$ | 1.59844 | $+458\%$ | 1.360 |
| 2.000 | 0.25425 | 0.25425 | $2.98\times 10^{-8}$ | 3.04980 | $+1100\%$ | 1.206 |
| 5.000 | 0.23173 | 0.23173 | $8.94\times 10^{-8}$ | 7.51999 | $+3145\%$ | 1.099 |

- **Parity invariance** ($\Delta t \in [0.25, 4.0]$, symmetric double $\operatorname{sech}^2$ pulses): $|E_0(+\Delta t) - E_0(-\Delta t)| \le 1.09\times 10^{-11}$, exact ODE $\text{rel\_diff} = 0.00\times 10^{0}$.

![Theorem 1 validation and convergence](fig1_theorem1_validation.png)

### 4.2 Module 2: Unidirectional `AMOC -> Amazon` (`02_amoc_amazon.py`)

Exact reproduction of `arXiv:2602.19696` Sec. 4.1 / `CascAnalytics.jl`: $Q_0=4.555375$, $F_c=1.293671$, $Q_c=3.024672$, $Q_{\min}=1.000003$, $S_{\min}=1.086863$ (FD check $1.086831$), AMOC tipping duration $401.5$ yr at $\epsilon_{\rm ref}=1/180$, Amazon forest fold $P_{d,c}=1.927998$ mm day$^{-1}$, $T_c=69.340\%$, $T_{\rm ref}=75.586119\%$, $P_{\rm ref}=5.008596$ mm day$^{-1}$, $\sigma_0 = 0.000821$ (eigenvalue limit) / $0.000823$ (Assumption A1) / $0.000828$ (1D quasi-steady), fast eigenvalue $-1.003$ yr$^{-1}$.

Because AMOC relaxes to $Q_{\rm off}(F) < Q_0$, the asymptotic baselines are unequal ($\nu_- = 0 < \nu_+ < \delta$). Applying Theorem 1 on the exact `6e5 yr` horizon ($\tau_R = 3333.3$) with a mass-lumped P1 finite-element mesh:

| Rate $r$ | $\epsilon$ | AMOC dur (yr) | $\gamma_c$ (4D ODE) | $\gamma_c$ (2D Am.) | $\gamma_c$ (1D qs) | $\gamma_c$ (Thm 1) | Thm 1 err | $\gamma_c$ (Res. 3.1) | Res. 3.1 err |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $10^{-4}$ | 0.0010 | 2231 | 0.55966 | 0.55966 | 0.55965 | 0.55968 | $+0.00\%$ | 0.56006 | $+0.07\%$ |
| $10^{-4}$ | 0.0020 | 1115 | 0.56391 | 0.56391 | 0.56388 | 0.56400 | $+0.02\%$ | 0.56552 | $+0.29\%$ |
| $10^{-4}$ | 0.0056 | 401 | 0.57355 | 0.57355 | 0.57352 | 0.57385 | $+0.05\%$ | 0.58537 | $+2.06\%$ |
| $10^{-4}$ | 0.0100 | 223 | 0.57630 | 0.57631 | 0.57631 | 0.57632 | $+0.00\%$ | 0.61115 | $+6.05\%$ |
| $10^{-4}$ | 0.0200 | 112 | 0.57656 | 0.57655 | 0.57655 | 0.57656 | $+0.00\%$ | 0.67326 | $+16.77\%$ |
| $10^{-4}$ | 0.0300 | 74 | 0.57672 | 0.57672 | 0.57672 | 0.57673 | $+0.00\%$ | 0.74134 | $+28.54\%$ |
| $10^{-4}$ | 0.0450 | 50 | 0.57694 | 0.57694 | 0.57694 | 0.57695 | $+0.00\%$ | 0.85546 | $+48.28\%$ |
| $10^{-2}$ | 0.0056 | — | 0.57878 | — | — | 0.57927 | $+0.08\%$ | 0.59238 | $+2.35\%$ |
| $10^{-2}$ | 0.0200 | — | 0.59159 | — | — | 0.59192 | $+0.06\%$ | 0.70255 | $+18.76\%$ |
| $10^{-2}$ | 0.0450 | — | 0.59993 | — | — | 0.60046 | $+0.09\%$ | 0.93946 | $+56.60\%$ |

- **Error decomposition** (at $r=10^{-4}, \epsilon=0.045$): parabolic-peak error (`Res. 3.1 - Thm 1`) $= +0.27851$ (**$>99.9\%$** of total error), vs local-fold/global-nonlinearity error (`Thm 1 - 1D qs`) $= +0.00001$, and $P$-lag error (`1D qs - 2D`) $= 0.00000$ (at $\epsilon=0.0056$: $+0.01152$ vs $+0.00033$ vs $+0.00000$).
- **Crucial horizon finding:** On the collapsed Cessi branch, $Q_{\rm off}(F)$ rises slowly from $1.128$ ($F=1.29$) to $1.191$ ($1.40$) to $1.544$ ($2.00$). At $r=10^{-4}, \epsilon\ge 0.015$, $\gamma_c > 0.5764$, meaning the "safe overshoot" remains past the forest fold for $\Delta\tau\approx 41$–$91$ slow time units ($\sim 2$–$3$ kyr at $\theta_{\rm diff}=1/\epsilon$ yr, or $7.5$–$16.5$ kyr at reference $\theta_{\rm diff}=180$ yr) and only recovers as continued background forcing $F(t)$ lifts $Q_{\rm off}$ back up (confirming the finite simulation horizon $\tau_R=3333.3$, i.e. $6\times 10^5$ yr at $\theta_{\rm diff}=180$ yr as in `arXiv:2602.19696` Fig. 4c, plays an active role).
- **Convergence ($\epsilon=0.045$):** `N_core = 401 -> 801 -> 1601 -> 3201` gives `0.57694739 -> 0.57694739 -> 0.57694740 -> 0.57694741`; `Radau rtol = 1e-7 -> 1e-9 -> 1e-11` gives `0.57693975` identically to 8 digits.

### 4.3 Module 3: `GIS -> AMOC` and Competing `GIS + WAIS -> AMOC` (`03_gis_wais_amoc.py`)

**Part 3A (`GIS -> AMOC`, `arXiv:2602.19696` Sec. 4.2, $r=10^{-4}$):** Ref. GIS tipping duration $8562$ yr (pub. $\approx 8550$ yr), $\Delta V = 0.5898$. Sobolev universal safe-volume limit (all collapse speeds): **$\gamma \le 0.7085$**. At physical $\gamma = 3.8$: no-overshoot ends at $\epsilon=1.3803$ ($2376$ yr), unsafe starts at $\epsilon=1.7888$ ($1833$ yr; **542 yr** window, vs pub. $\approx 545$ yr); Theorem 1 predicts $1.7715$ ($1851$ yr; **525 yr** window). Across $\epsilon=0.5\text{--}12.0$:
- At $\epsilon=3.3$ ($994$ yr): $\gamma_{\rm 3D}=2.4561$, Thm 1 $=2.4148$ ($-1.68\%$), Res. 3.1 $=2.7140$ ($+10.50\%$), Cor. 3.1 $=2.7454$.
- At $\epsilon=6.0$ ($547$ yr): $\gamma_{\rm 3D}=1.7434$, Thm 1 $=1.6819$ ($-3.53\%$), Res. 3.1 $=2.2570$ ($+29.46\%$).
- At $\epsilon=12.0$ ($273$ yr): $\gamma_{\rm 3D}=1.3763$, Thm 1 $=1.2434$ ($-9.66\%$), Res. 3.1 $=2.4920$ ($+81.06\%$, turning upward in the wrong direction!). (Note: at $\epsilon=12$, `vE=1.050, vG=1.091` are evaluated at $\gamma_{\rm 3D}=1.3763 > \gamma_{\rm Thm1}=1.2434$, consistent with global 2D Cessi stabilization slightly above the 1D fold normal form.)
- **Convergence ($\epsilon=3.3$):** Thm 1 `N = 501 -> 1001 -> 2001 -> 4001 -> 8001 (ord. 2)` gives `2.41480128 -> 2.41480129 -> 2.41480129 -> 2.41480129 -> 2.41480114`.

![AMOC-Amazon and GIS-AMOC boundaries](fig2_amoc_amazon_and_gis_amoc.png)

**Part 3B (Competing `GIS + WAIS -> AMOC`: reproduction of Sinet et al. 2024 Sec. 3 & Fig. 2d and dynamical lag analysis):**
*(Note: `ESD 15:859-873` eq. (A14) prints $V_{ts} = L_{xA}L_y/D$; the dimensionally consistent Cimatoribus 2014 formula matching eq. (A5) is $V_{ts} = \frac{1}{2}L_{xA}L_y D$.)*
- **Reproduction of `ESD 15:859-873` (Sec. 3 & Fig. 2):** $D=946.6$ m, $q_n=14.16$ Sv, $F_{N,c}(0)=0.1141$ Sv (pub. $\approx 0.11$), $F_{N,c}(0.04)=0.1806$, $F_{N,c}(0.08)=0.2471$, $\delta_S=1.662$ (pub. $\approx 1.68$), **$P_{N,\rm crit}=1284.2$ yr** (pub. `1284 yr`). Solver convergence (`data/03_convergence.json`): across `(max_step, rtol)` $= (100, 10^{-6}) \to (12.5, 10^{-10})$, $P_{N,\rm crit}$ is identically `1284.1455 yr` (bisection tol. $0.05$ yr); across `(50, 10^{-7}) -> (25, 10^{-8}) -> (10, 10^{-10})`, the $P_N=1000$ yr stabilization-window edges are identically `[-159.18, -133.87]` yr ($P_S=100$ yr), `[-342.41, +156.24]` yr ($P_S=1000$ yr), and `[-158.00, -24.73]` yr ($P_S=1600$ yr); independent cross-solver checks (`Radau`, `BDF`, and explicit `DOP853` at `rtol=1e-9, max_step=20 yr`) agree to `0.00 yr` at both $P_S=100$ and $1000$ yr.
- **Reproduced 5-box stabilization region at $P_N=1000$ yr (matching `ESD 15:859-873` Fig. 2d):** Sinet et al. (2024) already report this stabilization window, its upper limit $P_S\approx 1600$ yr, and a negative optimal lag of $\Delta t_{\max}\approx -150$ yr. Our scan across $P_S\in[90, 1612]$ yr agrees with their Fig. 2d across the entire region, spanning from a **lower tip at $P_{S,\min}=86.2$ yr, $\Delta t_{\max}=-145.2$ yr** to an **upper tip at $P_{S,\max}=1613.1$ yr, $\Delta t_{\max}=-91.0$ yr**. Notably, their quoted optimum of $\approx -150$ yr corresponds to the **small-$P_S$ tip** of the stabilization region ($[-159.2, -133.9]$ yr, midpoint $-146.6$ yr at $P_S=100$ yr), whereas the horizontal midpoint of the window shifts rightward with $P_S$ and sits at $-91.1$ to $-97.5$ yr across $P_S=600$–$1612$ yr:

| $P_S$ (yr) | 5-box $[\Delta t_{\min}, \Delta t_{\max}]$ (yr) | 5-box midpoint (yr) | 5-box half-width (yr) | Thm 1 half-width (yr) | No-overshoot half-width (yr) |
| ---: | --- | ---: | ---: | ---: | ---: |
| 90 | $[-152.0, -139.2]$ | $-145.6$ | 6.4 | 0.0 | 0.0 |
| 100 | $[-159.2, -133.9]$ | $-146.6$ | 12.7 | 0.0 | 0.0 |
| 150 | $[-178.0, -113.0]$ | $-145.5$ | 32.5 | 1.9 | 0.0 |
| 200 | $[-190.5, -92.0]$ | $-141.2$ | 49.2 | 21.0 | 0.0 |
| 400 | $[-229.9, -5.7]$ | $-117.8$ | 112.1 | 99.8 | 0.0 |
| 600 | $[-269.7, +76.0]$ | $-96.9$ | 172.9 | 180.0 | 78.8 |
| 800 | $[-308.8, +126.4]$ | $-91.2$ | 217.6 | 259.3 | 178.5 |
| 1000 | $[-342.4, +156.4]$ | $-93.0$ | 249.4 | 336.2 | 278.1 |
| 1200 | $[-358.4, +163.5]$ | $-97.5$ | 260.9 | 408.3 | 361.1 |
| 1400 | $[-324.4, +131.8]$ | $-96.3$ | 228.1 | 472.4 | 410.1 |
| 1550 | $[-233.8, +47.9]$ | $-93.0$ | 140.8 | 512.8 | 429.5 |
| 1600 | $[-158.0, -24.8]$ | $-91.4$ | 66.6 | 524.5 | 432.8 |
| 1612 | $[-110.2, -72.0]$ | $-91.1$ | 19.1 | 527.2 | 433.3 |

- **Dynamical origin of the negative WAIS-first shift (beyond the 1D fold normal form):**
  - By Theorem 1 (Part 6), any 1D fold normal form driven by a single scalar forcing $F_N(t) - \delta_S F_S(t-\Delta t_{\max})$ with even pulses has exact parity symmetry $\Delta t_{\max}\leftrightarrow -\Delta t_{\max}$ (midpoint $0$). The 5-box 1D fold reduction ($\sigma_0=1.1984\times 10^{-2}$ Sv$^{-1}$ yr$^{-2}$, $k=0.03698$ yr$^{-1}$) also gives $P_{N,\rm crit}=1190.1$ yr ($7.3\%$ low) and overestimates half-width at large $P_S$ ($336$ vs $249$ yr at $P_S=1000$ yr) because the 5-box approach to the fold is a *damped oscillatory complex pair* ($\lambda = -0.00523 \pm 0.00307 i$ yr$^{-1}$ at $F_N=0$, shifting to $-0.00182 \pm 0.00230 i$ yr$^{-1}$ at $F_N=0.11$ Sv near the Bogdanov–Takens/Hopf point).
  - Direct impulse-response analysis at the ON state reveals why the 5-box window shifts to negative $\Delta t_{\max}$: $F_N$ instantaneously weakens $q_n$ ($h_N(0)=-7.918$), then reverses sign by $t=20$ yr ($h_N(20)=+0.445$, compensating tropical-box salt balance), yielding mean first-moment lag $\tau_N = -231.9$ yr vs $\tau_S = -41.5$ yr, i.e., **differential first-moment lag $\tau_S - \tau_N = +190.4$ yr** at $(F_N,F_S)=(0,0)$ and **$+202.6$ yr** evaluated near the fold ($F_N = F_{N,c}-10^{-4}$ Sv; identical for $D$ and $q_n$ because $D$ is a common first-order low-pass filter of $q_n$). Short-time 50%/90% step response is $1/2$ yr for $F_N$ vs $11/21$ yr for $F_S$, with $h_S$ peaking at $6$ yr vs $0$ yr for $F_N$.
  - **Six-point rate-scaling check** ($P_N=P_S=1000$ yr, time stretched by $1/r$, all computed in `03_gis_wais_amoc.py`):
    - $r=1.00000$: $\Delta t_{\max}^{\rm mid} = -93.07$ yr (phys. $-93.1$ yr, hw $249.4$ yr, window $[-342.5, +156.4]$ yr)
    - $r=0.50000$: $\Delta t_{\max}^{\rm mid} = -80.76$ yr (phys. $-161.5$ yr, hw $277.7$ yr, linear ON-state $-r(\tau_S-\tau_N)=-95.2$ yr)
    - $r=0.25000$: $\Delta t_{\max}^{\rm mid} = -49.61$ yr (phys. $-198.4$ yr, hw $289.2$ yr, linear $-47.6$ yr)
    - $r=0.12500$: $\Delta t_{\max}^{\rm mid} = -26.46$ yr (phys. $-211.7$ yr, hw $287.7$ yr, linear $-23.8$ yr; window $[-314.2, +261.2]$ yr)
    - $r=0.06250$: $\Delta t_{\max}^{\rm mid} = -13.87$ yr (phys. $-221.9$ yr, hw $284.1$ yr, linear $-11.9$ yr; window $[-298.0, +270.2]$ yr)
    - $r=0.03125$: $\Delta t_{\max}^{\rm mid} = -7.23$ yr (phys. $-231.2$ yr, hw $281.5$ yr, linear $-5.95$ yr; window $[-288.8, +274.3]$ yr)
    As $r\to 0$, the half-width converges monotonically to the static no-overshoot half-width ($278.1$ yr) and $\Delta t_{\max}^{\rm mid}(r)$ vanishes linearly with $r$ on the $\sim -200$ to $-231$ yr differential inter-box lag scale (consistent with the $+190.4$ yr ON-state / $+202.6$ yr near-fold differential first-moment lag plus the one-sided derivative corner where the parabolic $F_S$ pulse turns on/off at the static tangency).
  - **Internal 5-box same-box routing ablation** (keeping the exact same 5-box Cimatoribus model, $P_N=1000$ yr, and fold slope $\delta_S=1.662$, but injecting $-\delta_S F_S(t)$ into the northern box with $F_S=0$ so $\tau_S-\tau_N=0$): the stabilization window shifts to $[-30.7, +13.5]$ yr (midpoint **$-8.6$ yr**) at $P_S=400$ yr, $[-125.2, +106.4]$ yr (midpoint **$-9.4$ yr**) at $P_S=600$ yr, $[-267.8, +273.2]$ yr (midpoint **$+2.7$ yr**) at $P_S=1000$ yr, and $[-316.2, +326.4]$ yr (midpoint **$+5.1$ yr**) at $P_S=1200$ yr. Eliminating southern-to-northern inter-box routing inside the 5-box model removes almost the entire $-93$ to $-97$ yr shift, leaving a nearly parity-symmetric window within $\le 10$ yr of zero. (Note: this is an internal routing diagnostic of the 5-box model, not a claim about how the lag sign depends on a 2-box model without a southern box.)

![Competing GIS+WAIS suppression windows](fig3_competing_gis_wais.png)

### 4.4 Module 4: Bidirectional `GIS <-> AMOC` Under Warming Overshoot (`04_bidirectional_gis_amoc.py`)

With the Cessi ocean diffusive timescale held fixed at $\theta_{\rm diff}=180$ yr (matching `arXiv:2602.19696` Sec. 4.2 and Module 3A), the GIS melt timescale is $\theta_{\rm melt}(\epsilon)=\theta_{\rm diff}/\epsilon$, giving $\theta_{\rm melt}=470$ yr at $\epsilon_{\rm ref}=180/470\approx 0.383$, $\theta_{\rm melt}=112.5$ yr at $\epsilon=1.6$ (GIS tipping duration $\approx 2049$ yr), and $\theta_{\rm melt}=75.0$ yr at $\epsilon=2.4$ (GIS tipping duration $\approx 1366$ yr). For $\delta T(t) = 1.1 + (T_{\rm peak}-1.1)\operatorname{sech}^2((t-t_0)/\tau_T)$ with exceedance duration $D_T$ above $T_p=1.52\,^\circ\mathrm{C}$ ($\sigma_{0,\rm GIS}=0.01865\,^\circ\mathrm{C}^{-1}\tau^{-2}$, $\delta_T=0.42\,^\circ\mathrm{C}$, $\hat{s}=0.02979$):

- **Theorem 2 verification** ($\epsilon_{\rm ref}=180/470\approx 0.383, \gamma=3.8, T=1.65\,^\circ\mathrm{C}$): $\tau_{\rm eff}/\tau_{\rm melt}$ matches FD slow-manifold sensitivity to $7.7\times 10^{-14}$–$2.2\times 10^{-11}$ (`1.0000, 1.0532, 1.1062, 1.1588, 1.2112, 1.2635` for $\Delta T_{\rm off}=0\text{--}5\,^\circ\mathrm{C}$). In full 3D overshoot ODEs at $\epsilon_{\rm ref}$ ($\theta_{\rm melt}=470$ yr), the critical GIS overshoot duration ratio $D_{\rm crit}(\Delta T_{\rm off})/D_{\rm crit}(0)$ directly confirms Theorem 2's linear-regime factor $1 + \hat{s}\beta_T\gamma\epsilon_{\rm ref}|Q_{\rm on}'(F_0)| = 1.0502, 1.1506, 1.2510$ (for $\Delta T_{\rm off}=1, 3, 5\,^\circ\mathrm{C}$) to $0.1\%$–$1.0\%$: at $T_{\rm peak}=2.0\,^\circ\mathrm{C}$, $D_{\rm crit}=8862\to 9317, 10221, 11123$ yr (ratios $1.0513, 1.1533, 1.2551$); at $T_{\rm peak}=2.5\,^\circ\mathrm{C}$, $5680\to 5976, 6565, 7152$ yr ($1.0521, 1.1559, 1.2591$; contrasting directly with the $4.18\times$ shorter uncoupled $1360$ yr at $\epsilon=1.6, \theta_{\rm melt}=112.5$ yr); at $T_{\rm peak}=3.0\,^\circ\mathrm{C}$, $4325\to 4556, 5012, 5463$ yr ($1.0533, 1.1589, 1.2632$). Near the fold ($\epsilon=1.6, \Delta T_{\rm off}=3\,^\circ\mathrm{C}$): $\tau_{\rm eff}/\tau_{\rm melt} = 2.930, 5.203, 8.924, 16.332, 38.518, 149.403$ at $F_c-\nu = 1.88\times 10^{-2}\to 3.04\times 10^{-6}$, with $\tau_{\rm eff}\sqrt{F_c-\nu}\to 0.261$.
- **Theorem 2B fold-shift & cusp verification** ($\epsilon=1.6, \gamma=3.8, V=V_p$): $\Lambda_{\rm crit}=0.30365$ (exact `sympy` analytical derivative check agrees to $4.2\times 10^{-9}$; $Q_{\rm infl}=1.3330$, $\Delta T_{\rm off}^{\rm cusp}=5.91\,^\circ\mathrm{C}$ at $\epsilon=1.6$, $24.69\,^\circ\mathrm{C}$ at $\epsilon_{\rm ref}$).

| $\Delta T_{\rm off}$ ($^\circ$C) | $\Lambda$ | $Q_*(\Lambda)$ | Naive $T_{\rm fold}(Q_c)$ | Exact Eq. (8) | 3D ODE | Err ($^\circ$C) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.0 | 0.0000 | 3.0247 | 2.5892 | 2.5892 | 2.5894 | $2.14\times 10^{-4}$ |
| 1.0 | 0.0514 | 2.7414 | 3.0233 | 3.0638 | 3.0640 | $2.14\times 10^{-4}$ |
| 2.0 | 0.1027 | 2.4695 | 3.4574 | 3.6171 | 3.6173 | $2.14\times 10^{-4}$ |
| 3.0 | 0.1541 | 2.2073 | 3.8915 | 4.2461 | 4.2464 | $2.75\times 10^{-4}$ |
| 4.0 | 0.2055 | 1.9513 | 4.3256 | 4.9484 | 4.9487 | $3.36\times 10^{-4}$ |

- **Critical GIS overshoot duration (lowest tipping $D_T$) and re-entrant AMOC-collapse rescue at $\epsilon=1.6$ ($\theta_{\rm melt}=112.5$ yr), $\gamma=3.8$** (100 yr grid scan over $D_T\in[100, 3000]$ yr with bisection to $\le 1$ yr; all `"none on scan"` cells independently checked on a 25 yr grid):

| $T_{\rm peak}$ ($^\circ$C) | PT Thm 1 (yr) | Uncoupled ODE (yr) | $\Delta T_{\rm off}=1\,^\circ$C (1st tip / rescue) | $\Delta T_{\rm off}=2\,^\circ$C (1st tip / rescue) | $\Delta T_{\rm off}=3\,^\circ$C (1st tip / rescue) | $\Delta T_{\rm off}=4\,^\circ$C (1st tip / rescue) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2.0 | 2067 | 2121 | 2600 / — | none on scan | none on scan | none on scan |
| 2.5 | 1318 | 1360 | 1695 / — | 2009 / — | 2314 / — | 2614 / — |
| 3.0 | 1001 | 1036 | 1326 / **2136** | 1575 / — | 1812 / — | 2043 / — |
| 3.5 | 818 | 847 | 1160 / **1436** | 1350 / **2503** | 1543 / — | 1732 / — |
| 4.0 | 698 | 723 | none on scan | 1270 / **1726** | 1393 / — | 1545 / — |
| 5.0 | 546 | 566 | none on scan | 1997 / — | 2712 / — | 1413 / **2793** |

  Uncoupled ODE matches exact Pöschl–Teller Eq. (2) to $2.6\%$–$3.7\%$ across $T_{\rm peak}=2.0\text{--}5.0\,^\circ\mathrm{C}$. With cooling feedback, pre-tipping AMOC weakening sharply lengthens the first-tip duration (e.g., at $T_{\rm peak}=2.5\,^\circ\mathrm{C}$: $1360\to 2614$ yr at $\Delta T_{\rm off}=4\,^\circ\mathrm{C}$; at $T_{\rm peak}=3.5\,^\circ\mathrm{C}$: $847\to 1543$ yr at $3\,^\circ\mathrm{C}$, $1732$ yr at $4\,^\circ\mathrm{C}$), and **five** parameter pairs exhibit **non-monotonic re-entrant AMOC-collapse rescue islands** within $[100, 3000]$ yr (bolded above; `"none on scan"` means no GIS tipping on the scanned grid over $[100, 3000]$ yr, *not* unconditionally safe at arbitrarily large $D_T$).
- **All 6 regimes appear in the $(T_{\rm peak}, D_T)$ phase diagram at $\epsilon=1.6$ ($\theta_{\rm melt}=112.5$ yr), $\Delta T_{\rm off}=3.0\,^\circ\mathrm{C}$, $\gamma=3.8$** ($D_T\in[250, 2500]$ yr, Fig. 4c: 33 neither, 17 pre-suppressed, 3 GIS-only, 6 GIS-only with safe AMOC overshoot, 4 AMOC rescue, 1 cascade for symmetric coupling; under melt-only capping the single cascade cell at $T_{\rm peak}=4.5\,^\circ\mathrm{C}, D_T=2000$ yr becomes AMOC rescue). At $T_{\rm peak}=3.5\,^\circ\mathrm{C}, D_T=1100$ yr, $\epsilon=1.6$ (where uncoupled GIS tips), along $\gamma=3.8$: $\Delta T_{\rm off}=0\,^\circ\mathrm{C}$ gives **cascade (`11_cascade`)**, $0.5\,^\circ\mathrm{C}$ gives **AMOC-collapse rescue of GIS (`01_amoc_rescue`)**, and $\ge 1.0\,^\circ\mathrm{C}$ gives **pre-tipping suppression (`00_pre_suppressed`)**.
- **Re-entrant rescue & regrowth-freshwater sensitivity** ($T_{\rm peak}=3.0\,^\circ\mathrm{C}, \Delta T_{\rm off}=1.0\,^\circ\mathrm{C}, \epsilon=1.6, \theta_{\rm melt}=112.5$ yr): GIS survives for $D_T\le 1000$ yr (threshold $1326$ yr), collapses for $1500$–$2000$ yr, and **recovers again for $D_T\ge 2200$ yr** (threshold $2136$ yr; $V_{\min}=0.385\to 0.164$, $V_{\rm end}=0.899$) because prolonged elevated warming lets GIS reach peak melt rate, triggering AMOC collapse and cooling Greenland below $T_m=0.3\,^\circ\mathrm{C}$ post-overshoot. Under **symmetric coupling** ($\Phi=v$), both GIS and AMOC recover; under **melt-only capped coupling** ($\Phi=\min(v,0)$), **GIS recovers while AMOC stays permanently collapsed**. Similarly, sustained-warming millennial **relaxation oscillations** with periods **$3.6$–$5.4$ kyr** ($3.60$–$5.38$ kyr at $\gamma=6.0, \epsilon=1.6, \theta_{\rm melt}=112.5$ yr, $T=2.90\text{--}3.40\,^\circ\mathrm{C}$; $3.68$–$4.25$ kyr at $\gamma=3.8, \epsilon=2.4, \theta_{\rm melt}=75.0$ yr, $T=3.10\text{--}3.25\,^\circ\mathrm{C}$; $V\in[0.31,0.73]$) occur only for symmetric coupling, disappearing completely when $\Phi=\min(v,0)$.
- **Radau convergence & independent BDF cross-solver check:** At $T_{\rm peak}=3.5\,^\circ\mathrm{C}, D_T=600$ yr, $\epsilon=1.6, \Delta T_{\rm off}=3.0\,^\circ\mathrm{C}$, `rtol = 1e-6 -> 1e-8 -> 1e-10 -> 1e-12` yields $V_{\min}=0.78944567\to 0.78944623\to 0.78944543\to 0.78944545$ and $Q_{\min}=3.51895307\to 3.51893796\to 3.51895187\to 3.51893742$. Independent `BDF` vs `Radau` cross-solver checks (`rtol=1e-9`) agree to `0.00 yr` across $T_{\rm peak}=2.5\,^\circ\mathrm{C}$ uncoupled ($1359.53$ yr) and $\Delta T_{\rm off}=4\,^\circ\mathrm{C}$ ($2613.38$ yr), the $(3.0, 1.0\,^\circ\mathrm{C})$ re-entrant island ($1325.78 / 2136.41$ yr), and sustained-warming oscillation periods ($3600.94$ yr at $\gamma=6.0,\epsilon=1.6,T=3.20\,^\circ\mathrm{C}$; $4246.25$ yr at $\gamma=3.8,\epsilon=2.4,T=3.25\,^\circ\mathrm{C}$).

![Bidirectional GIS-AMOC results](fig4_bidirectional_gis_amoc.png)

---

## 5. Exact Scope, Assumptions, Limitations, and Weakest Step

- **Scope:** Theorems 1 and 2/2B are exact for the stated 1D fold normal form and 3D slow–fast SURFER–Cessi ODE classes, respectively. Numerical results apply strictly to the published conceptual models cited in Sec. 2 (Cessi 1994, van Nes et al. 2014, SURFER/Robinson 2012, Cimatoribus 2014) over the explicitly scanned parameter ranges. They do **not** establish quantitative collapse thresholds for full 3D coupled Earth System Models (TIPMIP / CMIP6), spatially extended ice sheets (with basal topography/ice-shelf buttressing), or stochastic forcing.
- **Unmodeled physical links:** `AMOC -> WAIS` (Southern Ocean warming) and `GIS <-> WAIS` sea-level feedbacks are omitted from the dynamical integrations (listed qualitatively in `ESD 15:41-74` Table 1); `AMOC -> Amazon` uses a uniform basin-mean precipitation shift (ignoring the dipole/wetting of southern Amazonia); `AMOC -> GIS` ignores atmospheric adjustment lag and assumes linear cooling in $Q_0 - Q$; noise/internal variability is omitted; and in Module 4, the physical GIS–AMOC loop gain sits near $\gamma=3.8$ while relaxation oscillations and cusp unfolding require either faster GIS melting ($\epsilon\ge 1.6$), stronger $\gamma$, or $\Delta T_{\rm off}\ge 5.9\,^\circ\mathrm{C}$.
- **Weakest step:** The **parameterization and instantaneous form of the bidirectional `AMOC -> GIS` coupling** in Module 4 (linear in $Q_0-Q$ with zero heat-transport delay, using the scalar cubic SURFER GIS model rather than a 3D ice-sheet/ocean model, and with AMOC recovery / $3.6$–$5.4$ kyr oscillation existence sensitive to the regrowth-freshwater assumption $\Phi(v)=v$ vs $\min(v,0)$). For the WAIS–AMOC suppression result (Module 3B), the weakest step is using a fixed 5-box Cimatoribus ocean parameterization (routing fraction $1/4$ and fixed box temperatures) rather than a 3D eddying ocean model (where Southern Ocean winds, eddies, and AABW pathways modify both the sign and $\sim 190$–$202$ yr differential lag).

---

## 6. Files and Exact Reproduction Command

- `spectral_overshoot.py`: Core Theorem 1 library (FD order-2/4 Schrödinger, Birman–Schwinger DST-I, Sobolev/HS/variational bounds, Pöschl–Teller formula, fold normal-form extractor, `DOP853` Riccati checker).
- `01_theory_and_limiting_cases.py` $\to$ `data/01_theory_and_limiting_cases.json`
- `02_amoc_amazon.py` $\to$ `data/02_amoc_amazon.json`
- `03_gis_wais_amoc.py` $\to$ `data/03_gis_wais_amoc.json` and `data/03_convergence.json`
- `04_bidirectional_gis_amoc.py` $\to$ `data/04_bidirectional_gis_amoc.json`
- `make_figures.py` $\to$ `fig1_theorem1_validation.png` .. `fig4_bidirectional_gis_amoc.png`
- `run_all.py`: Sequential single-CPU driver.

Reproduction command (~13 min total, 1 CPU core, <500 MB RAM):
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -u run_all.py
```
