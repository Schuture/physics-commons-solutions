# PC-006999: First-Principles Prediction of the Real-Space Matter-Density Profile of Cosmic Voids (Constrained-Gaussian Multi-Shell Models & Spherical EST Baseline)

**Verdict proposed for independent verification:** `partial` (zero-free-parameter first-principles predictions for dark-matter spherical-underdensity voids in flat $\Lambda$CDM, scoped conservatively as `partial` because: (i) higher-resolution PM mesh tests at $192^3$ [all 4 production seeds] and $256^3$ [seed 42] at fixed $R_g = 1.953\,h^{-1}\mathrm{Mpc}$ reverse the $128^3$ ordering between `T8` and the deterministic spherical EST baseline `T2`—`T2` beats `T8` in 6/9 $z=0$ Eulerian bins at $192^3$ and 8/9 at $256^3$, and at all four redshifts $z=0\text{--}2$ at $192^3$—so **no gain of `T8` over `T2` is established beyond the $128^3$ mesh**; (ii) the spherical Eulerian variant `T6` achieves a lower RMSE than ellipsoidal `T8` in 5/9 $z=0$ bins at $128^3$ (mean `0.0446` vs `0.0454`) and 7/9 at both $192^3$ (`0.0428` vs `0.0476`) and $256^3$ (`0.0464` vs `0.0531`), so **our data do not show a net gain from Bond–Myers ellipsoidal shear for Eulerian voids**; (iii) for advected Lagrangian voids, accuracy depends materially on the un-derived nonlinear coupling prescription for the moving-center term $\delta_2$, with Massara & Sheth's Eq. 13 additive form giving higher RMSEs than the multiplicative ansatz even though both stay strictly above $-1$, while `T2+δ₂` beats `T7+δ₂` across $z=0.5\text{--}2.0$ at $128^3$ and also at $z=0, \delta_v=-0.5$ at $192^3$ and $256^3$; (iv) validation uses PM simulations without full TreePM/hydrodynamical SU catalogues; (v) Magneticum watershed voids require a $r_c=0.6 R_{\rm eff}$ core match with wall-location/height mismatches on larger and higher-$z$ bins; and (vi) tracer selection is tested only with a synthetic Poisson $\alpha=1.5$ model without HOD/DESI/UNIONS; see Section 8).

**Exact claim (scoped):** We formulate, implement, and test a hierarchy of **zero-free-parameter** constrained-Gaussian multi-shell predictors—the deterministic single-stream spherical excursion-set trough baseline (**`T2`**), the spherical Eulerian-selection multi-shell ensemble (**`T6`**), and the Bond–Myers ellipsoidal multi-shell variants (**`T7`** Lagrangian, **`T8`** Eulerian)—for predicting the evolved real-space void matter-density profile $\delta_m(r, z) = \rho_m(r, z)/\bar\rho_m - 1$ and enclosed contrast $\Delta_m(<r, z)$ of spherical-underdensity (SU) dark-matter voids in flat $\Lambda$CDM. Given only the cosmology $(\Omega_m, \Omega_b, h, n_s, \sigma_8)$, redshift $z$, smoothing/mesh regularization scale $R_g$, void threshold $\delta_v$, and void radius $R_v$—with **no fitted radial-profile parameters**—the framework combines: (i) the exact joint Gaussian covariance of the enclosed-mass profile and EST constraints $(y_0, y_1 > 0, x_H > 0)$ with filter-consistent global first-crossing; (ii) a flat-$\Lambda$CDM $N_s$-shell collisionless spherical gravitating solver handling arbitrary shell crossing with exact mass conservation (`T4`, `T6`); (iii) statistically independent, radially correlated 3D Doroshkevich traceless tidal shear evolved via uncapped 4th-order RK4 Bond–Myers 3-axis ellipsoidal deformation projected over Fibonacci solid-angle directions (`T7`, `T8`); (iv) ensemble averaging *after* nonlinear evolution; (v) both the Massara & Sheth (2018, Eq. 13) **additive** moving-center coupling $\delta_m = \delta + \delta_2$ and a heuristic **multiplicative** ansatz $1+\delta_m = (1+\delta)(1+\delta_2)$ for conserved advected centers; and (vi) direct Eulerian largest-crossing selection (`T6` spherical, `T8` ellipsoidal) matching the Banerjee & Dalal (2016) / Pylians3 void finder across $(0, r_{\max,f}]$ with explicit rejection of unclosed outer crossings. Across $L = 500\,h^{-1}\mathrm{Mpc}$ 3D dark-matter PM simulations in flat $\Lambda$CDM (Planck 2018; four seeds `42, 101, 202, 303` at $128^3$ and $192^3$, total volume $0.5\,(h^{-1}\mathrm{Gpc})^3$ each, plus seed `42` at $256^3$, all at fixed physical $R_g = 1.953\,h^{-1}\mathrm{Mpc}$; RMSE over $r/R_v \in [0, 3]$):
- **Eulerian Banerjee–Dalal (2016) / Pylians3 SU voids (`BD16`, without $\delta_2$, which always beats adding $\delta_2$):**
  - **No net gain from ellipsoidal shear (`T6` vs `T8`):** At $128^3$ (4 seeds), spherical Eulerian **`T6`** has a lower RMSE than ellipsoidal **`T8`** in **5 of the 9 $z=0$ bins** (e.g., `0.0184` vs `0.0248` at $\delta_v=-0.7$, `0.0205` vs `0.0339` at $\delta_v=-0.8$, `0.0358` vs `0.0424` at $\delta_v=-0.6$, `0.0516` vs `0.0582` at $R\in[15,19]$, `0.0314` vs `0.0363` at $R\in[24,32]$) and a slightly lower 9-bin mean (**`0.0446` vs `0.0454`**; and beats `T8` at $z=0.5, 1.0, 2.0$). At higher mesh resolution this widens: **`T6` beats `T8` in 7 of 9 bins** at both **$192^3$ (4 seeds)** (9-bin mean `0.0428`, or `0.0424` at $N_{\rm MC}=48\text{k}$, vs `T8` `0.0476`; `0.0429` vs `0.0454` freshly evaluated at $192^3$ $\langle R_v\rangle$) and **$256^3$ (seed 42)** (`0.0464`, or `0.0457` at $48\text{k}$, vs `0.0531`). **Thus our data do not show a net gain from Bond–Myers ellipsoidal shear for Eulerian voids.**
  - **No gain of `T8` over `T2` is established beyond the $128^3$ mesh:** At $128^3$ (4 seeds), `T8` gives `0.0555, 0.0503, 0.0424, 0.0248, 0.0339` across $\delta_v=-0.4\text{ to }-0.8$ (vs `T2`: `0.0643, 0.0533, 0.0424, 0.0295, 0.0404`), `0.0635, 0.0582, 0.0441, 0.0363` across $R\in[12,32]\,h^{-1}\mathrm{Mpc}$ (vs `T2`: `0.0823, 0.0563, 0.0479, 0.0349`), and `0.0484, 0.0353, 0.0270, 0.0271` across $z=0\text{--}2$ (vs `T2`: `0.0579, 0.0379, 0.0278, 0.0262`), beating `T2` in 6 of 9 $z=0$ bins (1 tie; 7 of 9 on seed 42; 9-bin mean `0.0454` vs `0.0501`). However, refining the PM mesh at fixed $R_g = 1.953\,h^{-1}\mathrm{Mpc}$ sharpens the nonlinear compensation wall (seed-42 9-bin mean PM shift `0.0337` for $128^3\to 192^3$, halving to `0.0167` for $192^3\to 256^3$) and reverses the ordering: at **$192^3$ (4 seeds, vs stored predictions)**, **`T2` beats `T8` in 6 of 9 $z=0$ bins** (9-bin mean **`0.0443` vs `0.0476`**; e.g. `0.0477` vs `0.0542` at $\delta_v=-0.5$ and `0.0278` vs `0.0312` at $\delta_v=-0.7$; seed 42 alone `0.0507` vs `0.0560` and `0.0256` vs `0.0294`, 6/9; seeds 42+101 `0.0497` vs `0.0556` and `0.0291` vs `0.0327`, 6/9), beats `T8` at all four redshifts ($z=0\text{--}2$: `0.0477, 0.0355, 0.0254, 0.0218` vs `0.0512, 0.0364, 0.0258, 0.0241`), and remains lower in 9-bin mean when freshly evaluated at $192^3$ $\langle R_v\rangle$ (`0.0443` vs `0.0454`). At **$256^3$ (seed 42)**, **`T2` beats `T8` in 8 of 9 bins** (9-bin mean **`0.0479` vs `0.0531`**, including $R\in[12,15]$: `0.0695` vs `0.0778`). Direct-particle stacking differs from raw CIC by only `0.0026–0.0073` and exhibits the same reversal, confirming it is a PM gravitational force-resolution effect.
  - **Spherical `T6` vs `T2`:** Spherical Eulerian `T6` achieves a modestly lower 9-bin mean than deterministic `T2` at all three meshes (`0.0446` vs `0.0501` at $128^3$ [8/9], `0.0428` vs `0.0443` at $192^3$ [7/9; `0.0429` vs `0.0443` freshly evaluated, 6/9], and `0.0464` [`0.0457` at 48k] vs `0.0479` at $256^3$ [6/9; 7/9 at 48k]), while `T2` stays ahead at $\delta_v=-0.4$, $\delta_v=-0.8$ ($\ge 192^3$), and $z=1, 2$ ($192^3$).
- **Lagrangian EST advected voids (`PM_adv`) & sensitivity to the $\delta_2$ coupling choice:**
  - At $z=0$ ($128^3$, 4 seeds), $\delta_v=-0.7$ ($\langle R_v\rangle = 19.38\,h^{-1}\mathrm{Mpc}$, $N=356$): **`T7+δ₂`** gives RMSE **$0.0123$** with multiplicative coupling versus **$0.0410$** with Massara & Sheth (Eq. 13) additive coupling (worse than `T7` without $\delta_2$ at $0.0373$). **`T2+δ₂`** gives **$0.0152$** (mult) versus **$0.0383$** (add; `T2` without $\delta_2$: $0.0406$). At $\delta_v=-0.5$ ($\langle R_v\rangle = 16.73\,h^{-1}\mathrm{Mpc}$, $N=2101$): **`T7+δ₂`** gives **$0.0382$** (mult) versus **$0.0470$** (add; `T7` without $\delta_2$: $0.0568$), while **`T2+δ₂`** gives **$0.0393$** (mult) versus **$0.0430$** (add; `T2` without $\delta_2$: $0.0596$).
  - **Crucial coupling caveat:** The choice between multiplicative and additive $\delta_2$ coupling materially affects the advected-void RMSE (by $0.009\text{--}0.029$ at $z=0$). Because the additive profiles stay strictly above $-1$ in both cases ($\min\delta_m = -0.6782$ at $\delta_v=-0.5$ and $-0.8347$ at $\delta_v=-0.7$, and $-0.6886\text{ to }-0.5057$ across $z=0\text{--}2$), **positivity ($1+\delta_m > 0$) alone does not decide between them**; the multiplicative form is a heuristic nonlinear closure ansatz, not a first-principles derivation.
  - **Redshift & mesh-resolution behavior of advected voids:** At $128^3$ across $z=0.0, 0.5, 1.0, 2.0$, `T7+δ₂` gives $0.0429, 0.0282, 0.0218, 0.0195$ (mult) and $0.0514, 0.0318, 0.0238, 0.0201$ (add), while **`T2+δ₂` beats `T7+δ₂` at $z=0.5, 1.0, 2.0$** under both couplings ($0.0256, 0.0196, 0.0176$ mult; $0.0276, 0.0209, 0.0181$ add) and at $z=0.0$ additively ($0.0470$ vs $0.0514$). Refining to **$192^3$ (4 seeds)** and **$256^3$ (seed 42)** leaves **`T2+δ₂(m)` ahead of `T7+δ₂(m)`** at $z=0, \delta_v=-0.5$ ($0.0261$ vs $0.0296$ at $192^3$; $0.0263$ vs $0.0305$ at $256^3$) and across all four redshifts ($192^3$: $0.0263, 0.0176, 0.0136, 0.0122$ vs $0.0292, 0.0207, 0.0143, 0.0124$), while at $\delta_v=-0.7$ both rise to $0.0250/0.0236$ ($192^3$) and $0.0263/0.0250$ ($256^3$).
- **Secondary checks (no profile fitting, $128^3$):** radial outflow velocity $v_r/(aHR_v)$ RMSE is $0.0080, 0.0119$ for single-stream `T2`, $0.0156, 0.0216$ for `T4` ($N_s$-shell), $0.0118, 0.0194$ for linear continuity from the measured BD16 profile, and $0.0195, 0.0305$ for threshold-only linear continuity; biased Poisson tracer-selected voids ($\alpha=1.5, \delta_v^t=-0.6$) matter-profile RMSE via analytic threshold mapping is $0.0521$ (`T2`), $0.0557$ (`T7`), and $0.0605$ (`T8`); and published Magneticum Box0 hydrodynamical CDM watershed voids (`arXiv:2509.07092`, WMAP7, $N=19{,}355\text{--}169{,}172$, core-matched at $r_c=0.6R_{\rm eff}$ with zero shape parameters) give RMSE $0.0430\text{--}0.0778$ (`T2`), $0.0367\text{--}0.0768$ (`T7`), $0.0422\text{--}0.0834$ (`T8`), $0.0444\text{--}0.0699$ (`T8+δ₂` mult), and $0.0509\text{--}0.0943$ (`T8+δ₂` add).

---

## 1. Literature Triage & Closest Prior Result

All cited arXiv papers below were inspected directly (compact Magneticum CSV benchmarks are archived locally in `data/magneticum/`):

| Paper | Locator read | What is established / missing |
|---|---|---|
| Contarini, Verza & Pisani (2026), *A&A Review*, [`arXiv:2601.14362`](https://arxiv.org/abs/2601.14362) | Sec. 3.2.1–3.2.8 | Explicitly states that *"a predictive theoretical model that matches measured voids would be extremely helpful but unfortunately it does not currently exist"* (Sec. 3.2.1), motivating empirical forms (HSW, Paz, Voivodic), Abel deprojection, or neural emulators (Sec. 3.2.7). |
| Lapi, Corioni, Haridasu, Ronconi & Danese (Dec 2026), *Universe*, [`arXiv:2612.18086`](https://arxiv.org/abs/2612.18086) | Sec. 2.6, 3.1 (Table 1), 4.2, 5.4 | Nonlinear Fokker–Planck VSF, large-scale bias, and **only** the linear outer profile $\delta_m(r|R) \approx b_v(R)\xi_{mm}(r)$ (Eq. 33); explicitly states *"not intended to describe the void interior or the compensation region"* (Sec. 2.6, 4.2). Table 1 provides $\Lambda$CDM spherical-evolution thresholds reproduced in Section 4. |
| Moretti, Frusciante, Verza & Pace (Feb/Jul 2026), [`arXiv:2602.17644`](https://arxiv.org/abs/2602.17644) | Sec. 2.3 | Hydrodynamical evolution of a single isolated **inverse top-hat** void in modified gravity up to shell crossing (no constrained Gaussian profile, variance, or multi-shell post-crossing evolution). |
| Moretti, Verza, Frusciante & Pace (Jul 2025/Feb 2026), [`arXiv:2507.14120`](https://arxiv.org/abs/2507.14120) | Abstract, outline | Same hydrodynamical inverse top-hat framework for $\Lambda$CDM and $w_0w_a$CDM, including shell-crossing epoch determination. |
| Verza, Carbone, Renzi, Barausse & Pisani (2024), *JCAP* 10 (2024) 079, [`arXiv:2401.14451`](https://arxiv.org/abs/2401.14451) | Sec. 4.1 (Table 1), 5.1, 6 | Effective moving-barrier **Lagrangian** void profile (linearly evolved to $z=0$ only; explicitly does *not* perform the Lagrangian-to-Eulerian mapping, Sec. 6). Table 1 reproduced in Section 4. |
| Massara & Sheth (2018), [`arXiv:1811.03132`](https://arxiv.org/abs/1811.03132) | Sec. 3, 4 (Eqs. 13–25), 5, Appendix A | **Closest prior result.** Combines EST profile form (Eq. 29) with Bernardeau mapping (Eq. 2) and adds moving-center bias-evolution term $\delta_2(r)$ additively (Eqs. 13–18), noting that alternative nonlinear combinations agree at lowest order. Crucially, it **fits $(b_{10}, b_{01})$ as free parameters** (Tables 1–2; Sec. 5.1: *"predicting how these parameters depend on void size is beyond the scope of this work"*), uses single-stream Bernardeau approximation without shell crossing, and notes (Sec. 3.3) that averaging and evolution do not commute without computing the conditional Gaussian ensemble average. |
| Schuster, Hamaus, Pisani, Dolag & Weller (Sep 2025), [`arXiv:2509.07092`](https://arxiv.org/abs/2509.07092) | Sec. 2 (Table 1), 3.1, 5.1, 6.2, GitHub CSVs | Magneticum hydrodynamical simulation VIDE/ZOBOV watershed void profiles ($z=5.04\to 0.00$, WMAP7). Public CSVs (`Fig5_midres_cdm_voids.csv`, `Fig13_ultra_hr.csv`) from `github.com/nicosmo/void_profile_analysis` are used in Section 7. |
| Monllor-Berbegal et al. (Oct 2026), [`arXiv:2610.18348`](https://arxiv.org/abs/2610.18348) | Sec. 4.3, 4.4 | DESI DR1 BGS/LRG AVISM void catalogues; fits empirical Ricciardelli (2013) form and infers mass profile from TNG300-2 matched mocks. |
| Martin et al. (Jul 2025/Jan 2026), *MNRAS*, [`arXiv:2507.13450`](https://arxiv.org/abs/2507.13450) | Abstract | UNIONS × BOSS weak-lensing detection ($6.2\sigma$) of void matter profiles using parametric/empirical fits. |
| Findlay & Nadathur (May/Aug 2026), [`arXiv:2605.03779`](https://arxiv.org/abs/2605.03779) | Abstract, Sec. 3.1 | VERSUS spherical void finder aligned with excursion-set void size function predictions (no first-principles profile prediction). |
| Stopyra, Peiris, Pontzen, Jasche & Lavaux (2021), *MNRAS*, [`arXiv:2007.14395`](https://arxiv.org/abs/2007.14395) | Outline, abstract | Tests linearity and Zel'dovich evolution of "anti-halo" voids identified in inverted initial conditions. |

**What is new here relative to Massara & Sheth (2018) and Verza et al. (2024):**
1. Eliminates the free profile parameters $(b_{10}, b_{01})$ entirely by computing the exact joint Gaussian covariance of $(\bar\delta_L(q_1,\dots,q_{N_s}), \bar\delta_p(q_{\rm check}), y_0, y_1, x_H)$ conditioned on exact EST weighting $y_1 \Theta(y_1) F_{\rm BBKS}(x_H) \Theta(x_H)$—both for the deterministic single-stream spherical baseline (`T2`) and for a conditional Gaussian ensemble with filter-consistent global first-crossing $\bar\delta_p(q_{\rm check}) > \delta_v^L$ (`T4`, `T7`).
2. Evaluates the non-commutation $\langle \mathcal{E}[\delta_L] \rangle \neq \mathcal{E}[\langle \delta_L \rangle]$ directly by evolving each realization through an exact flat-$\Lambda$CDM $N_s$-shell collisionless Lagrangian solver past shell crossing.
3. Incorporates exact 3D correlated radial Doroshkevich traceless tidal shear evolved via uncapped 4th-order RK4 Bond–Myers (1996) 3-axis ellipsoidal dynamics (`T7`, `T8`) and tests it explicitly against the spherical multi-shell variants (`T4`, `T6`) and deterministic `T2`: while `T4 -> T7` reduces the spherical ensemble wall overshoot on Lagrangian `PM_fix` voids (e.g. $0.0752\to 0.0565$ at $128^3$), for Eulerian BD16 voids spherical `T6` outperforms ellipsoidal `T8` in 5 of 9 $z=0$ bins at $128^3$ and 7 of 9 at $192^3$ and $256^3$, showing no net gain from Bond–Myers ellipsoidal shear for Eulerian voids.
4. Introduces direct Eulerian largest-crossing selection on both spherical (`T6`) and ellipsoidal (`T8`) multi-shell ensembles, matching the Banerjee & Dalal (2016) / Pylians3 spherical-underdensity void finder without locking $y_0 = \delta_v^L$ and rejecting unclosed outer crossings beyond $r_{\max,f}$, and tests mesh-resolution convergence across $128^3$, $192^3$, and $256^3$ PM simulations at fixed $R_g = 1.953\,h^{-1}\mathrm{Mpc}$—showing that `T8`'s apparent $128^3$ advantage over `T2` reverses at $192^3$ and $256^3$, while spherical `T6` stays modestly below `T2` on average (`0.0428` vs `0.0443` at $192^3$).
5. Directly compares Massara & Sheth's (2018, Eq. 13) additive moving-center coupling $\delta + \delta_2$ against the multiplicative ansatz $(1+\delta)(1+\delta_2)-1$ across both `T2` and `T7`/`T8`, quantifying both the regime separation (conserved advected `PM_adv` vs Eulerian `BD16`, where omitting $\delta_2$ always wins) and the strong sensitivity of advected-void accuracy to the un-derived $\mathcal{O}(\delta_1\delta_2)$ coupling choice even when additive profiles stay strictly above $-1$.

*(Note on `already_solved`: the problem is explicitly **not** already solved as of Dec 2026, confirmed by `2601.14362` Sec. 3.2.1 and `2612.18086` Sec. 2.6/4.2.)*

---

## 2. Mathematical Formulation (E-CGMSE & `T2` Baseline)

All computations use flat $\Lambda$CDM with exact Heath linear growth factor $D(a) \propto E(a)\int_0^a [x E(x)]^{-3} dx$ (normalized $D(1)=1$), growth rate $f(a) = d\ln D/d\ln a$, and Eisenstein & Hu (1998) full baryon-wiggle transfer function $T(k)$ normalized so $\sigma(R=8\,h^{-1}\mathrm{Mpc}) = \sigma_8$. Main benchmarks use Planck 2018 ($\Omega_m=0.315, \Omega_b=0.0493, h=0.6736, n_s=0.9649, \sigma_8=0.8111$); Magneticum checks use WMAP7 ($\Omega_m=0.272, \Omega_b=0.0456, h=0.704, n_s=0.963, \sigma_8=0.809$).

### 2.1 Constrained Gaussian Initial Profile & Filter-Consistent Global First-Crossing (`cosmology.py`, `cgmse_theory.py`)

For a void defined on Eulerian radius $R_v$ and nonlinear enclosed threshold $\delta_v$ at redshift $z$ ($a=(1+z)^{-1}$), exact inversion of the flat-$\Lambda$CDM spherical top-hat ODE gives the linearly extrapolated ($z=0$) threshold $\delta_v^L$ and Lagrangian radius $R_L = R_v (1+\delta_v)^{1/3}$.

Because any mesh void finder locates minima on a finite grid (smoothing scale $R_g$; we match $R_g = 0.5\,\Delta x$), the constraint field uses the regularized spherical top-hat window $W_p(kR) = W_{\rm TH}(kR)\exp(-\tfrac{1}{2}k^2 R_g^2)$, keeping $\sigma_2$ finite for CDM. By rotational invariance, only three scalar constraints correlate with the spherically averaged enclosed-mass profile $\bar\delta_L(q)$:
$$y_0 = \delta_p(R_L), \qquad y_1 = \partial_{R_L}\delta_p(R_L), \qquad x_H = +\nabla^2 \delta_p(R_L)/\sigma_2,$$
with Fourier kernels $W_p(kR_L)$, $\partial_{R_L}W_p(kR_L)$, and $-(k^2/\sigma_2)W_p(kR_L)$. (Spatial gradients $\nabla\delta_p$ and traceless Hessian modes are strictly orthogonal to $\bar\delta_L(q)$.) Under the excursion-set trough (EST) density (Paranjape & Sheth 2012; Massara & Sheth 2018 Appendix A, symmetry $\delta\to -\delta$ from maxima to minima), conditioning on $y_0 = \delta_v^L$ yields
$$P_{\rm EST}(y_1, x_H \mid y_0 = \delta_v^L) \propto y_1\,\Theta(y_1)\,F_{\rm BBKS}(x_H)\,\Theta(x_H)\,\mathcal{N}\!\left((y_1,x_H);\boldsymbol\mu_2,\boldsymbol\Sigma_2\right),$$
where $F_{\rm BBKS}(x)$ is BBKS (1986) Eqs. (A14)–(A19).

Given a vector $\mathbf{d} = (\bar\delta_L(q_1),\dots,\bar\delta_L(q_{N_s}), \delta_p(q_{\rm check},1),\dots,\delta_p(q_{\rm check},64))^T$ with exact covariance $\mathbf{C}_{\rm all}$ and cross-covariance $\mathbf{C}_{qc,{\rm all}}$, each draw combines an importance-sampled constraint vector $\mathbf{c}^{(i)}$ with a conditional Gaussian residual $\mathbf{z}\mathbf{L}_{\Sigma}^T$ ($\boldsymbol\Sigma = \mathbf{C}_{\rm all} - \mathbf{C}_{qc,{\rm all}}\mathbf{C}_{cc}^{-1}\mathbf{C}_{qc,{\rm all}}^T$, square root via clipped symmetric eigendecomposition). Global first-crossing enforces $\delta_p^{(i)}(q_{\rm check}) > \delta_v^L$ on a **fixed** 64-point log grid $q_{\rm check} \in [1.01 R_L, q_{\max}]$ using the **exact same filter $W_p$** as $y_0$—making acceptance strictly independent of $N_s$. Note on shell-smoothing flag: `cgmse_theory.py`'s `predict_void_profile` defaults to `use_pure_tophat_shells=True` (`smooth_mass_shells=False`), whereas `run_benchmarks.py`, `ellipsoidal_cgmse.py`, and `predict_t2_spherical_baseline` pass `smooth_mass_shells=True` (`use_pure_tophat_shells=False`) to match the $R_g$-smoothed mesh density field consistently across `T2`, `T4`, `T7`, and `T8`; the measured sensitivity is reported explicitly in Section 5.1 (`RMSE = 0.01547`, `max_abs = 0.03231`).

### 2.2 Exact Flat-$\Lambda$CDM $N_s$-Shell Collisionless Solver (`spherical_model.py`)

Shells are placed on $[0, q_{\max}]$ with edges $q_{j\pm 1/2}$, exact shell mass weights $\Delta q_j^3 = q_{j+1/2}^3 - q_{j-1/2}^3$, and center radii $q_j = [\tfrac{1}{2}(q_{j-1/2}^3 + q_{j+1/2}^3)]^{1/3}$ so $M_{\rm init}(<q_j) = q_j^3$ to machine precision. Each shell's comoving radius $x_j(\ln a) = r_j/a$ obeys (by Gauss's law, with $\Lambda$ canceling identically against $\ddot a$):
$$x_j'' + \left(2 + \frac{d\ln H}{d\ln a}\right) x_j' = -\frac{1}{2}\Omega_m(a)\left[\frac{M(<x_j)}{x_j^3} - 1\right] x_j, \qquad M(<x_j) = \sum_{k:\,x_k < x_j} \Delta q_k^3 + \tfrac{1}{2}\Delta q_j^3,$$
integrated by RK4 in $\ln a$ from $a_i = \min(10^{-2}, 0.1 a)$ with 2nd-order spherical growing-mode ICs ($\delta_i = \delta_1 + \tfrac{17}{21}\delta_1^2$, $\delta_i' = f_i(\delta_1 + \tfrac{34}{21}\delta_1^2)$) and insertion-sort tracking of arbitrary shell crossings. Each shell deposits continuously in $r^3$ across half-distances to neighbors into Eulerian radial bins (falling back to point deposition only if a shell reverses), conserving mass across crossings.

### 2.3 Exact 3D Doroshkevich Shear & Bond–Myers Ellipsoidal Coupling (`ellipsoidal_cgmse.py`)

By rotational invariance, the traceless initial tidal shear tensor $\tilde\Phi_{ij}(q)$ is statistically independent of all spherically averaged quantities $\bar\delta_L(q')$, with exact Gaussian covariance
$$\langle \tilde\Phi_{ij}(q)\tilde\Phi_{kl}(q')\rangle = \frac{C_{qq}(q,q')}{15}\left(\delta_{ik}\delta_{jl} + \delta_{il}\delta_{jk} - \tfrac{2}{3}\delta_{ij}\delta_{kl}\right).$$
We sample 5 independent Gaussian fields on $q_1,\dots,q_{N_s}$ from the eigen square root of $C_{qq}$ (two diagonal orthonormal modes scaled by $\sqrt{2/15}$ and three off-diagonals scaled by $1/\sqrt{15}$) and diagonalize at each $(m, j)$ to obtain exact traceless eigenvalues $(s_1, s_2, s_3)$ with $s_1+s_2+s_3=0$ and $\langle \sum s_k^2\rangle = \tfrac{2}{3}\sigma^2(q)$.

For each shell, Bond & Myers (1996) 3-axis scale factors $(a_1, a_2, a_3)$ evolve alongside linear growth $D(a)$ via
$$a_k'' + \left(2 + \frac{d\ln H}{d\ln a}\right) a_k' = -\frac{3}{2}\Omega_m(a) a_k \left[\frac{\delta_E}{3} + \frac{b_k'}{2}\delta_E + D(a) s_k\right], \qquad \delta_E = (a_1 a_2 a_3)^{-1} - 1,$$
with $b_k' = \alpha_k - \tfrac{2}{3}$, $\alpha_k = a_1 a_2 a_3 \int_0^\infty dt\,[(a_k^2+t)\prod_l(a_l^2+t)^{1/2}]^{-1}$ evaluated by **8-point Gauss–Legendre quadrature** (`_GL8_U`, `_GL8_W` in `ellipsoidal_cgmse.py`) under $t = (a_1 a_2 a_3)^{2/3} u^2/(1-u)^2$ (normalized to $\sum \alpha_k = 2$). Integration uses **full un-capped 4th-order RK4** (`_bm_rhs`, `_evolve_bm_one`) over all `n_steps` with collapse floor $a_k \ge a_{\rm floor}=0.12$ (sensitivity $\le 0.00037$ over $0.08\text{--}0.25$). The shell's semi-axes are volume-matched to the exact $N_s$-shell radial solution: $r_k = x_j (a_k / (a_1 a_2 a_3)^{1/3})$. Equal-mass Lagrangian solid-angle elements along $N_{\rm dirs}=32$ Fibonacci unit-sphere directions $\hat{\mathbf{n}}$ map to Eulerian radius $r(\hat{\mathbf{n}}) = (r_1^2 \hat n_1^2 + r_2^2 \hat n_2^2 + r_3^2 \hat n_3^2)^{1/2}$ and deposit into radial bins, conserving total mass identically and reducing to spherical CGMSE (`T4`) when $s_k = 0$.

### 2.4 Model Hierarchy (`T0`–`T8`) & Moving-Center $\delta_2$ Couplings

- **`T0`**: Linear threshold-only mean $\langle\bar\delta_L(q)\mid y_0=\delta_v^L\rangle D(a)$.
- **`T1`**: `T0` mapped by Bernardeau (1994) $(1 - D\bar\delta_L/\delta_c)^{-\delta_c} - 1$.
- **`T2` (Simple spherical EST baseline)**: Local EST conditional mean $\langle\bar\delta_L(q)\mid y_0=\delta_v^L, y_1>0, x_H>0\rangle$ mapped deterministically by exact flat-$\Lambda$CDM single-stream spherical evolution (`_single_stream_map(method="exact_lcdm")`, truncated at first shell crossing if any; in practice `t2_shell_crossed = False` across every benchmark bin tested here). As implemented in `cgmse_theory.py`, shell contrast is evaluated via `_enclosed_to_shell(r_vol_mid, Delta_t2)` using `np.gradient` on the output radial bin centers; we also record exact mass-conserving bin-averaged `T2_exactbin` $= \Delta M_b/\Delta V_b - 1$ as a numerical diagnostic (Section 6.1). Fast exact reproduction without MC runs is provided by `predict_t2_spherical_baseline` in `cgmse_theory.py` (bit-for-bit identical to `predict_void_profile(..., include_t0_t3=True, use_pure_tophat_shells=False)["delta_t2"]`).
- **`T3`**: Accepted global-first-crossing EST mean profile evolved by the exact $N_s$-shell solver (single deterministic profile; omits averaging–evolution non-commutation).
- **`T4` (CGMSE-sph)**: Full conditional Gaussian ensemble + global first-crossing + $N_s$-shell solver.
- **Moving-center bias-evolution term $\delta_2(r, a)$ (Massara & Sheth 2018, Eqs. 13–17):**
  $$\delta_2(r, a) = D^2(a)\int\frac{k^2\,dk}{2\pi^2}\,P_L(k)\,b_v(kR_L)\,W_p(kR_L)\,j_0(kr), \qquad b_v(k) = 1 - k^2 \frac{s_0^{pp}}{s_1^{pp}}.$$
  Because $\delta_2$ is a linear-order moving-center correction, nonlinear combinations with a nonlinear profile $\delta_{\rm mod}(r)$ agree at large $r$ (both give the conserved-tracer bias relation $b_E = b_L + 1$) but differ at $\mathcal{O}(\delta_{\rm mod}\,\delta_2)$ inside the void. We report **both** couplings side by side for `T2`, `T4`, `T7`, and `T8`:
  - **Additive (`+δ₂(add)`, Massara & Sheth 2018 Eq. 13)**: $\delta_m(r) = \delta_{\rm mod}(r) + \delta_2(r, a)$ (for `T4`, this is `T5`).
  - **Multiplicative (`+δ₂(mult)`, heuristic closure ansatz)**: $1 + \delta_m(r) = [1 + \delta_{\rm mod}(r)][1 + \delta_2(r, a)]$, i.e., $\delta_m = \delta_{\rm mod} + (1 + \delta_{\rm mod})\,\delta_2$. While this preserves $1+\delta_m > 0$ whenever $\delta_2 > -1$, it is **not** derived from nonlinear perturbation theory, and the additive form already stays strictly above $-1$ in all tested advected benchmarks (Section 6).
- **`T6` (CGMSE-sph, Eulerian SU selection, `predict_eulerian_selected_profile` in `cgmse_theory.py`)**: Importance-samples $y_0 \sim \mathcal{N}(\delta_v^L, \sigma_{\rm imp}^2)$ with exact prior ratio $\mathcal{N}(y_0;0,\sigma_0^2)/\mathcal{N}(y_0;\delta_v^L,\sigma_{\rm imp}^2)$ and BBKS minimum weight $F_{\rm BBKS}(x_H)$, evolves each realization purely spherically with the exact $N_s$-shell solver (no Bond–Myers ellipsoidal shear), locates the true largest upward Eulerian crossing $R_{v,i}$ across $(0, r_{\max,f}]$ where $\Delta_m^{(i)}(<R_{v,i}) = \delta_v$ (rejecting unclosed outer crossings), selects $R_{v,i} \in [0.85, 1.15]\,R_v$, rescales $u = r/R_{v,i}$, and stacks importance-weighted $\delta_m(u)$ ($\sim 25\times$ faster than `T8`).
- **`T7` (E-CGMSE, Lagrangian EST)**: `T4` + exact Doroshkevich Bond–Myers ellipsoidal shear (`n_shells=128, n_steps=60, n_dirs=32, n_mc=2000\text{--}2500` in production).
- **`T8` (E-CGMSE, Eulerian SU selection)**: Ellipsoidal counterpart of `T6`, evolving every importance-sampled realization with 3D Bond–Myers + $N_s$-shell dynamics, evaluating $\Delta_m^{(i)}(<r)$ on a fine radial grid of `nr_f=240` bins extending to $r_{\max,f} = \min(3.5 R_v, 0.98 q_{\max})$ (`r_max_f_fac=6.0` for Magneticum), locating the **true largest upward crossing** $R_{v,i}$ across all of $(0, r_{\max,f}]$ where $\Delta_m^{(i)}(<R_{v,i}) = \delta_v$, **explicitly rejecting** realizations still $\le \delta_v$ at $r_{\max,f}$ (`n_unclosed`), keeping $r_{\rm lo} \le R_{v,i} \le r_{\rm hi}$ (`[0.85, 1.15] R_v`), rescaling $u = r/R_{v,i}$, stacking importance-weighted $\delta_m(u)$, and reporting 16-chunk weighted MC SEMs (`mc_err_t8`) plus diagnostics `ESS`, `frac_near_rhi`, `Delta_at_1`, and `Delta_at_3`. Both `T8+δ₂(mult)` and `T8+δ₂(add)` are computed and stored.

---

## 3. Independent 3D Dark-Matter PM Simulation & Void Finders (`pm3d_sim.py`)

We run an independent 3D dark-matter particle-mesh (PM) code (single-threaded Numba + `numpy.fft.rfftn`):
- Hermitian Gaussian initial conditions from Eisenstein–Hu $P_L(k)$, **2LPT** displacements and canonical momenta $u = a^2 E(a)\,dx/d\ln a$ at $z_{\rm init} = 49$ (exact $\Lambda$CDM $D_2, f_2$ ODE).
- KDK leapfrog in $\sqrt{a}$ (`n_steps = 50` production; `25, 50, 100` tested), CIC deposit/interpolation, Fourier Poisson solver with CIC$^2$ deconvolution capped at $0.05$. (Sign verified: $F = -\nabla\phi$ with $\nabla^2\phi = +\delta$ gives $du/d\ln a = +1.5\,\Omega_m F / (aE)$.)
- **Population A (Lagrangian EST voids)**: 26-neighbor local minima of $W_p$-smoothed $\delta_L$ with largest crossing radius at $\Delta_L(<R_L) \le \delta_v^L$ ($\Delta R = 0.25\,h^{-1}\mathrm{Mpc}$), non-overlapping ($|\mathbf{x}_i - \mathbf{x}_j| \ge R_i + R_j$, largest first); stacked at $z$ around both fixed initial center $\mathbf{q}_0$ (`PM_fix`) and 1LPT-advected center $\mathbf{x}_0 = \mathbf{q}_0 + D(a)\bar{\boldsymbol\Psi}_{R_L}(\mathbf{q}_0)$ (`PM_adv`).
- **Population B (Eulerian BD16 / Pylians3 voids)**: Exact Banerjee & Dalal (2016) algorithm directly on the evolved nonlinear density mesh $\delta_m(\mathbf{x}, z)$: scan radii largest-to-smallest ($\Delta R = 0.25\,h^{-1}\mathrm{Mpc}$ in ablation, threshold, redshift, and radius sweeps; $\Delta R = 0.50\,h^{-1}\mathrm{Mpc}$ in the tracer check), collect cells with $\Delta_m(<R) \le \delta_v$ sorted deepest-first, accept non-overlapping spheres with $|\mathbf{x}_i - \mathbf{x}_j| \ge R_i + R_j$.
- Production suite: 4 independent $128^3$, $L = 500\,h^{-1}\mathrm{Mpc}$ boxes (seeds `42, 101, 202, 303`; $\Delta x = 3.906\,h^{-1}\mathrm{Mpc}$; $R_g = 0.5\Delta x = 1.953\,h^{-1}\mathrm{Mpc}$; total volume $0.5\,(h^{-1}\mathrm{Gpc})^3$). Error bars are realization-to-realization SEMs across the 4 boxes.

---

## 4. Exact Validation & Limiting-Case Tests (`data/validation.json`)

| Test | Result |
|---|---|
| Growth $D(a), f(a)$: Heath integral vs ODE ($a \in [0.1, 1]$) | $\max|\Delta D| = 1.49\times 10^{-12}$, $\max|\Delta f| = 1.22\times 10^{-11}$ |
| Power spectrum normalization $\sigma_8$ (target $0.811100$) | $0.811100$ |
| 2LPT EdS limit ($a=0.5$): $D_2/(-\tfrac{3}{7}D_1^2)$, $f_2$ | $1.000011$, $2.000000$ |
| EdS top-hat ODE vs exact parametric cycloid ($\delta_L = -0.4\text{ to }-4.0$) | $\max|\Delta\delta_E| = 6.51\times 10^{-10}$ to $2.65\times 10^{-8}$ |
| Planck 18 top-hat vs `arXiv:2612.18086` Table 1 ($\delta_v=-0.3\text{ to }-0.8$) | $\delta_L$: $-0.3994,-0.6016,-0.8675,-1.2373,-1.7983,-2.7859$ vs pub $-0.40,-0.60,-0.87,-1.24,-1.80,-2.78$; $R/R_L$: $1.1262\text{--}1.7100$ vs pub $1.13\text{--}1.71$ |
| Planck 13 top-hat vs `arXiv:2401.14451` Table 1 ($z=1, z=0$) | All 12 entries match to $\le 0.0005$ (e.g. $\delta_L=-2.786$: $z=1\ -0.6837$ vs $-0.684$, $z=0\ -0.8000$ vs $-0.800$) |
| $N_s$-shell uniform inverse top-hat ($\delta_L=-1.8, z=0, q<18$) | $\max|x/q - y_{\rm exact}| = 2.44\times 10^{-4}$ |
| $N_s$-shell linear regime ($z=19$, compensated Gaussian) | $\max|\Delta_{N_s} - D\bar\delta_L| = 1.03\times 10^{-2}$; mass integral $-2.32\times 10^{-5}$ |
| $N_s$-shell compensated ($z=0$) & deep shell crossing ($\delta_L=-4.0$) | Mass integral $-2.33\times 10^{-5}$ ($z=0$); deep crossing: $20$ inverted pairs, peak $\delta = +2.447$, min $-0.868$, mass integral $-5.19\times 10^{-6}$ |
| Doroshkevich shear moments ($20{,}000$ draws, $q=[10,20,30]$) | $\max|\sum s_k| = 1.22\times 10^{-15}$; $\langle\sum s_k^2\rangle/(\tfrac{2}{3}\sigma^2) = [1.0052, 1.0065, 1.0046]$ |
| 3D PM fundamental-mode growth ($64^3, L=500, k_0=0.0126$) | $P_{\rm PM}/(D^2 P_{\rm IC}) = 0.9965\ (z=5),\ 0.9964\ (z=2),\ 0.9944\ (z=1),\ 0.9925\ (z=0)$ |
| Isolated 3D spherical void ($96^3, L=400$) vs 1D $N_s$-shell | $\mathrm{RMSE}_{\rm all} = 0.0135$; $\mathrm{RMSE}(r>8\,h^{-1}\mathrm{Mpc}) = 0.0061$ |

*(Note: in `linear z=19`, the $0.0103$ max error occurs in the innermost radial bin from finite $N_s=200$ linear-shell interpolation of the steep Gaussian core, while outer bins match to $<10^{-3}$. For `PM low-k` averaged over $k < 0.06$, the $0.976$ factor is the diagnostic CIC density-assignment window $\mathrm{sinc}^4(k\Delta x/2)$ on the $64^3$ mesh.)*

---

## 5. Convergence Tables (One Step Beyond Relied-Upon Settings)

### 5.1 E-CGMSE Theory Convergence (`T7` and `T8`, $z=0, \delta_v=-0.5, R_g=1.953$; `data/convergence_theory.json`)

**`T7` Lagrangian EST** (`Rv=17.0`; baseline `n_shells=128, n_steps=60, k_max=50, q_max_fac=5.0, n_dirs=32, n_mc=2000, a_collapse_floor=0.12`; global reference `n_shells=256, n_steps=200, k_max=100, q_max_fac=6.5, n_dirs=64, n_mc=4000`, `seed=101`, whose $0.00563$ floor at `n_shells=256` reflects combined independent-seed MC noise):

| Parameter | Sweep values $\to$ RMSE vs finest in sweep (`rmse_vs_ref` in parentheses) | Relied-upon | Beyond |
|---|---|---|---|
| `n_shells` | `64`: $0.01010$ ($0.01425$), `100`: $0.00433$ ($0.00777$), **`128`**: **$0.00328$** ($0.00682$), `200`: $0.00227$ ($0.00613$), `256`: $0.00000$ ($0.00563$) | `128` | `200, 256` |
| `n_steps` (uncapped RK4) | `30`: $0.00001$ ($0.00682$), **`60`**: **$0.00000$** ($0.00682$), `120`: $0.00000$ ($0.00682$), `240`: $0.00000$ ($0.00682$) | `60` | `120, 240` |
| `k_max` [$h$/Mpc] | `10`: $0.00000$, `25`: $0.00000$, **`50`**: **$0.00000$**, `100`: $0.00000$ (all $0.00682$ vs ref) | `50` | `100` |
| `q_max_fac` | `4.0`: $0.00403$ ($0.00608$), **`5.0`**: **$0.00336$** ($0.00682$), `6.5`: $0.00000$ ($0.00851$) | `5.0` | `6.5` |
| `n_dirs` | `8`: $0.00763$ ($0.01016$), `16`: $0.00281$ ($0.00716$), **`32`**: **$0.00250$** ($0.00682$), `64`: $0.00029$ ($0.00506$), `128`: $0.00000$ ($0.00521$) | `32` | `64, 128` |
| `n_mc` | `500`: $0.00560$ ($0.00621$), `1000`: $0.00217$ ($0.00680$), **`2000`**: **$0.00243$** ($0.00682$), `4000`: $0.00000$ ($0.00702$) | `2000` | `4000` |
| `a_collapse_floor` | `0.08`: $0.00037$ ($0.00687$), **`0.12`**: **$0.00029$** ($0.00682$), `0.18`: $0.00019$ ($0.00677$), `0.25`: $0.00000$ ($0.00665$) | `0.12` | `0.08, 0.25` |

- **Why `k_max` is identically flat (`0.00000`)**: the Gaussian smoothing factor $\exp(-\tfrac{1}{2}k^2 R_g^2)$ with $R_g = 1.953\,h^{-1}\mathrm{Mpc}$ already gives $\exp(-\tfrac{1}{2}(10\times 1.953)^2) < 10^{-82}$ at $k = 10\,h\,\mathrm{Mpc}^{-1}$, so all UV modes above $k \sim 5\,h\,\mathrm{Mpc}^{-1}$ are suppressed to machine zero.
- **Shell-smoothing convention sensitivity (`t7_smooth_vs_pure_tophat`)**: comparing `smooth_mass_shells=True` (used across `run_benchmarks.py` for `T2`, `T4`, `T7`, `T8` to match the $R_g$-smoothed mesh density) against `smooth_mass_shells=False` gives `RMSE = 0.01547`, `max_abs = 0.03231` (chiefly in the core, $-0.6166$ vs $-0.6489$ at $u=0.1$).

**`T8` Eulerian BD16 selector** (`Rv=16.802`; baseline `n_shells=128, n_steps=50, n_mc=12000, nr_f=240, r_max_f_fac=3.5, n_dirs=32`; `mc_err_max` is the max 16-chunk weighted MC SEM across $u=0.1\text{--}2.9$):

| Parameter | Sweep values $\to$ RMSE vs finest (`ESS`, `frac_near_rhi`, `Δ(<1)`, `mc_err_max`, `n_unclosed`) | Relied-upon | Beyond |
|---|---|---|---|
| `n_mc` | `4000`: $0.02230$ (`151.1, 0.0759, -0.5000, 0.01975, 0`), `8000`: $0.00909$ (`251.1, 0.0860, -0.4999, 0.02061, 0`), `16000`: $0.00000$ (`571.0, 0.0903, -0.4999, 0.01450, 0`) | `12000–16000` | `16000` |
| `n_shells` | `64`: $0.01179$ (`496.5, 0.0887, -0.4997, 0.01365, 0`), **`128`**: **$0.00652$** (`457.6, 0.0929, -0.5004, 0.01403, 0`), `192`: $0.00000$ (`463.4, 0.0825, -0.4999, 0.01240, 0`) | `128` | `192` |
| `n_steps` (uncapped RK4) | `30`: $0.00001$ (`457.6, 0.0929, -0.5003, 0.01403, 0`), **`60`**: **$0.00000$** (`457.6, 0.0929, -0.5004, 0.01403, 0`), `120`: $0.00000$ (`457.6, 0.0933, -0.5004, 0.01403, 0`) | `50` | `60, 120` |
| `nr_f` | `120`: $0.00169$ (`457.6, 0.0881, -0.4997, 0.01430, 0`), **`240`**: **$0.00117$** (`457.6, 0.0929, -0.5004, 0.01403, 0`), `480`: $0.00000$ (`455.6, 0.0906, -0.5002, 0.01465, 0`) | `240` | `480` |
| `r_max_f_fac` | `2.5`: $0.00107$ (`452.9, 0.0968, -0.4998, 0.01482, 18`), **`3.5`**: **$0.00082$** (`457.6, 0.0929, -0.5004, 0.01403, 0`), `4.8`: $0.00000$ (`451.4, 0.0919, -0.4998, 0.01465, 0`) | `3.5` | `4.8` |

Every `T7` parameter is converged to $\le 0.0034$ (`n_steps=30 -> 1e-5`), and every `T8` discretization parameter is converged to $\le 0.0065$ (`nr_f=0.00117`, `r_max_f_fac=0.00082`, `n_steps <= 1e-5`), with `n_unclosed = 0` at `r_max_f_fac >= 3.5` (`18` caught and rejected at `2.5`), exact crossing calibration `Delta_at_1 = -0.5004` to `-0.4998`, and `frac_near_rhi ≈ 0.08–0.09` (no boundary pileup). Notice `T8` MC sampling noise at `n_mc=12000` (`ESS ~ 450–585`) is `mc_err_max ≈ 0.011–0.015`, shown as error bars in Figure 1 (bottom panels) and reported per bin below.

### 5.2 3D PM Simulation Convergence (BD16, $z=0, \delta_v=-0.5, R_v\in[15,19]$, fixed $R_g=1.953$; `data/convergence_pm.json`)

| Sweep | Config 1 | Config 2 (production) | Config 3 (beyond) |
|---|---|---|---|
| Resolution ($L=500$) | $64^3$ ($\Delta x=7.812, N_v=239$): $\mathrm{RMSE}=0.20854$ ($0.12343$ excl. empty $u=0.3$ bin) | $128^3$ ($\Delta x=3.906, N_v=454$): **$0.02520$** ($0.02569$ excl. $u=0.3$) | $192^3$ ($\Delta x=2.604, N_v=477$): $0.00000$ |
| KDK steps ($128^3, L=500$) | `25`: $0.00170$ | `50`: **$0.00082$** | `100`: $0.00000$ |
| ICs ($z_{\rm init}=49$) | 1LPT: $0.00277$ | 2LPT: **$0.00000$** | — |
| Box size ($\Delta x=3.906$) | $L=250$ ($64^3, N_v=46$): $0.01049$ | $L=500$ ($128^3, N_v=454$): **$0.00608$** | $L=750$ ($192^3, N_v=1470$): $0.00000$ |

At $192^3$, the compensation wall at $u=1.3\text{--}1.5$ sharpens substantially ($+0.091, +0.144$ vs $+0.020, +0.114$ at $128^3$; $\mathrm{RMSE}=0.02520$), while $L=500$ vs $L=750$ at matched $\Delta x$ agrees to $0.00608$. Thus the $128^3$ PM wall peak carries a $\sim 0.025$–$0.056$ finite-force-resolution smoothing compared to $192^3$ (Figure 3 top-right). Section 6.5 extends this resolution study across **all 9 $z=0$ BD16 bins** (and the redshift and Lagrangian suites) using all four production seeds at $192^3$ plus seed 42 at $256^3$ ($\Delta x = 1.953\,h^{-1}\mathrm{Mpc}$), showing the mesh-to-mesh profile shift halves from mean `0.0337` ($128^3\to 192^3$) to `0.0167` ($192^3\to 256^3$) and reverses the `T8` vs `T2` comparison.

---

## 6. Main Quantitative Results vs $4\times 128^3$ 3D PM Simulations (`data/production_benchmarks.json`)

### 6.1 Ablation Ladder `T0`–`T8`, `T2` Baseline, and Additive vs Multiplicative $\delta_2$ ($z=0$, Figure 1)

**Lagrangian fixed-center voids (`PM_fix`, no $\delta_2$):**

| Threshold | $N_v$ | $\langle R_v\rangle$ | `T0` lin | `T1` Bern | `T2` sph | `T3` $N_s$-mean | `T4` sph | `T7` ell |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $\delta_v=-0.5$ | 2101 | 16.733 | 0.2751 | 0.1383 | 0.0594 | 0.0635 | 0.0752 | **0.0565** |
| $\delta_v=-0.7$ | 356 | 19.383 | 0.6462 | 0.0743 | 0.0297 | 0.0300 | 0.0352 | **0.0277** |

**Lagrangian advected voids (`PM_adv`) — comparing `T2`, `T4`, `T7` with no $\delta_2$, multiplicative $\delta_2$, and Massara & Sheth (Eq. 13) additive $\delta_2$:**

| Threshold | `T2` | `T2+δ₂(m)` | `T2+δ₂(a)` | `T4` | `T4+δ₂(m)` | `T5` (`T4+δ₂(a)`) | `T7` | `T7+δ₂(m)` | `T7+δ₂(a)` | $\min\delta_{\rm T7+a}$ | $\min\delta_{\rm T2+a}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $\delta_v=-0.5$ | 0.0596 | 0.0393 | 0.0430 | 0.0592 | 0.0632 | 0.0644 | 0.0568 | **0.0382** | 0.0470 | $-0.6782$ | $-0.6609$ |
| $\delta_v=-0.7$ | 0.0406 | 0.0152 | 0.0383 | 0.0332 | 0.0149 | 0.0404 | 0.0373 | **0.0123** | 0.0410 | $-0.8347$ | $-0.8274$ |

**Eulerian BD16 / Pylians3 SU voids (`BD16`, $z=0$ ablation bins; spherical `T6` from `diagnostics.json`/`resolution_convergence.json`):**

| Threshold | $N_v$ | $\langle R_v\rangle$ | `T2` | `T2+δ₂(m)` | `T2+δ₂(a)` | `T6` (sph) | `T7` | `T7+δ₂(m)` | `T7+δ₂(a)` | `T8` (ell) | `T8+δ₂(m)` | `T8+δ₂(a)` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $\delta_v=-0.5$ | 1680 | 16.802 | 0.0533 | 0.0891 | 0.0995 | 0.0516 | 0.0569 | 0.0933 | 0.1046 | **0.0503** | 0.0758 | 0.0898 |
| $\delta_v=-0.7$ | 561 | 16.529 | 0.0295 | 0.0637 | 0.1035 | **0.0184** | 0.0348 | 0.0700 | 0.1095 | 0.0248 | 0.0569 | 0.0985 |

(`T8` diagnostics in ablation, `n_mc=16000, n_unclosed=0`: $\delta_v=-0.5$ has `sel=3064, ESS=585.9, frac_near_rhi=0.0973, Δ(<1)=-0.4998, Δ(<3)=-0.0088, mc_err_max=0.0112`; $\delta_v=-0.7$ has `sel=4043, ESS=1170.0, frac_near_rhi=0.0866, Δ(<1)=-0.6998, Δ(<3)=-0.1000, mc_err_max=0.0067`.)

**Key profile values across $r/R_v = 0.1, 0.3, \dots, 2.9$ ($z=0$, zero free parameters):**
- **$\delta_v=-0.7$ Lag advected:**
  - `PM_adv`:       `[-0.809, -0.789, -0.764, -0.701, -0.566, -0.371, -0.214, -0.119, -0.067, -0.048, -0.039, -0.032, -0.031, -0.022, -0.018]`
  - `T7+δ₂ (mult)` (`0.0123`): `[-0.790, -0.793, -0.787, -0.702, -0.572, -0.384, -0.212, -0.130, -0.090, -0.066, -0.047, -0.037, -0.026, -0.018, -0.013]`
  - `T7+δ₂ (add)` (`0.0410`):  `[-0.772, -0.813, -0.835, -0.616, -0.473, -0.338, -0.194, -0.121, -0.086, -0.063, -0.046, -0.036, -0.026, -0.018, -0.013]`
  - `T2+δ₂ (mult)` (`0.0152`): `[-0.783, -0.787, -0.781, -0.699, -0.585, -0.405, -0.218, -0.129, -0.086, -0.060, -0.042, -0.030, -0.022, -0.016, -0.003]`
- **$\delta_v=-0.5$ Lag advected:**
  - `PM_adv`:       `[-0.673, -0.644, -0.600, -0.479, -0.262, -0.023, +0.116, +0.141, +0.116, +0.082, +0.055, +0.038, +0.023, +0.013, +0.006]`
  - `T7+δ₂ (mult)` (`0.0382`): `[-0.608, -0.636, -0.643, -0.563, -0.274, +0.043, +0.168, +0.139, +0.090, +0.060, +0.040, +0.028, +0.021, +0.018, +0.013]`
  - `T7+δ₂ (add)` (`0.0470`):  `[-0.589, -0.638, -0.678, -0.568, -0.217, +0.056, +0.162, +0.134, +0.088, +0.059, +0.040, +0.028, +0.021, +0.018, +0.013]`
  - `T2+δ₂ (mult)` (`0.0393`): `[-0.618, -0.624, -0.627, -0.559, -0.309, +0.024, +0.199, +0.142, +0.090, +0.061, +0.043, +0.032, +0.024, +0.018, +0.016]`
- **$\delta_v=-0.7$ Eulerian BD16:**
  - `BD16`:   `[-0.811, -0.807, -0.780, -0.739, -0.670, -0.535, -0.341, -0.182, -0.100, -0.068, -0.054, -0.043, -0.033, -0.028, -0.024]`
  - `T8` (`0.0248`): `[-0.793, -0.786, -0.772, -0.735, -0.644, -0.470, -0.294, -0.181, -0.126, -0.092, -0.064, -0.047, -0.037, -0.029, -0.023]`
  - `T2` (`0.0295`): `[-0.792, -0.786, -0.769, -0.731, -0.641, -0.464, -0.270, -0.168, -0.119, -0.088, -0.065, -0.049, -0.038, -0.029, -0.014]`
- **$\delta_v=-0.5$ Eulerian BD16:**
  - `BD16`:   `[-0.695, -0.673, -0.639, -0.574, -0.451, -0.221, +0.025, +0.125, +0.115, +0.079, +0.048, +0.029, +0.014, +0.005, -0.002]`
  - `T8` (`0.0503`): `[-0.604, -0.627, -0.621, -0.568, -0.405, -0.138, +0.020, +0.047, +0.034, +0.019, +0.011, +0.008, +0.010, +0.009, +0.009]`
  - `T2` (`0.0533`): `[-0.629, -0.622, -0.605, -0.555, -0.401, -0.107, +0.087, +0.064, +0.036, +0.022, +0.015, +0.010, +0.007, +0.005, +0.006]`

**Physics revealed by the ablation:**
1. **Sensitivity to additive vs multiplicative $\delta_2$ coupling:** Comparing Massara & Sheth's (2018, Eq. 13) additive coupling (`T7+δ₂(a)`) with the multiplicative ansatz (`T7+δ₂(m)`) shows that the coupling choice strongly affects advected-void predictions at $z=0$: additive raises `T7+δ₂` RMSE from $0.0382$ to $0.0470$ ($\delta_v=-0.5$) and from $0.0123$ to $0.0410$ ($\delta_v=-0.7$, worse than $0.0373$ without $\delta_2$), and similarly raises `T2+δ₂` from $0.0393$ to $0.0430$ and $0.0152$ to $0.0383$ (and `T4+δ₂` from $0.0149$ to $0.0404$ at $\delta_v=-0.7$). Crucially, **all additive profiles stay strictly above $-1$** in these advected tests ($\min\delta_m = -0.6782$ and $-0.8347$ for `T7+δ₂(a)`), so positivity alone does not decide between the two forms. Physically, at $\delta_v=-0.7$, $\delta_2(r)$ reaches $-0.0611$ at $u=0.5$ and $+0.1176, +0.1580$ across the inner wall $u=0.7\text{--}0.9$ where $1+\delta_{T7}\approx 0.27\text{--}0.37$; adding $\delta_2$ at full linear amplitude produces a $-0.071$ trough at $u=0.5$ and $+0.085\text{ to }+0.093$ inner-wall overshoots, whereas the multiplicative ansatz suppresses $\delta_2$ by the local density factor $(1+\delta_{T7})$. Nevertheless, multiplicative coupling is an un-derived closure ansatz rather than a rigorous nonlinear perturbation-theory result.
2. **Ellipsoidal shear (`T4 -> T7`) vs simple spherical baseline (`T2`):** Adding Doroshkevich Bond–Myers tidal shear (`T4 -> T7`) cuts `PM_fix` RMSE by $24.9\%$ ($\delta_v=-0.5$: $0.0752\to 0.0565$) and $21.3\%$ ($\delta_v=-0.7$: $0.0352\to 0.0277$), smoothing the overly sharp spherical ensemble wall. However, relative to the much simpler deterministic spherical EST baseline **`T2`** ($0.0594$ and $0.0297$ on `PM_fix`; $0.0393$ and $0.0152$ on `PM_adv` with multiplicative $\delta_2$), the $z=0$ improvement of `T7` is modest ($0.001\text{--}0.003$), and under additive $\delta_2$ at $z=0$ `T2+δ₂(a)` actually beats `T7+δ₂(a)` ($0.0430$ vs $0.0470$ at $\delta_v=-0.5$; $0.0383$ vs $0.0410$ at $\delta_v=-0.7$).
3. **Eulerian BD16 voids (`T6` vs `T8` vs `T2`):** Omitting $\delta_2$ beats adding $\delta_2$ (either multiplicatively or additively) for `T2`, `T7`, and `T8` in every Eulerian test. At $128^3$, direct Eulerian selection (`T6` spherical and `T8` ellipsoidal) lowers RMSE relative to `T2` in these two bins (`T6`: $0.0516, 0.0184$; `T8`: $0.0503, 0.0248$; `T2`: $0.0533, 0.0295$). Crucially, however, spherical `T6` already beats ellipsoidal `T8` on $\delta_v=-0.7$ ($0.0184$ vs $0.0248$) and across 5 of the 9 $z=0$ bins overall (mean `0.0446` vs `0.0454`), AND at higher PM mesh resolution ($192^3$ and $256^3$, Section 6.5) the sharper $N$-body wall reverses `T8` vs `T2` (`T2` beats `T8` in 6/9 bins at $192^3$ and 8/9 at $256^3$) while widening `T6`'s lead over `T8` to 7/9 bins.
4. **Why `T2` is so competitive (1D Jensen bump + binning note):** In `T4`/`T7`/`T8`, the innermost bin $u=0.1$ exhibits a slight upward central bump (e.g. $\delta_v=-0.5$: `T7: -0.619 -> -0.635`, `T8: -0.604 -> -0.627` vs `PM_adv: -0.673 -> -0.644`) from 1D concentric conditional variance ($\langle\delta_E(\delta_L)\rangle > \delta_E(\langle\delta_L\rangle)$ by convexity of spherical evolution), whereas deterministic `T2` has no concentric variance bump and zero shell crossing (`t2_shell_crossed = False`) across all tested bins. As a numerical diagnostic, `T2` in `cgmse_theory.py` also evaluates $\delta = \Delta + \frac{r}{3}d\Delta/dr$ via 3-point `np.gradient` on the 15 coarse bin centers ($\Delta u = 0.2$), slightly smoothing the sharp $z=0$ wall relative to exact mass-conserving bin averaging (`T2_exactbin` $= \Delta M_b/\Delta V_b - 1$, which closely tracks `T3`: e.g., $0.0638$ vs $0.0635$ on `PM_fix` $\delta_v=-0.5$, $0.0468$ on `PM_adv` with mult $\delta_2$, and $0.0615, 0.0325$ on BD16 $\delta_v=-0.5, -0.7$). All primary tables report the code's `T2` directly.

### 6.2 Threshold, Redshift, and Radius-Bin Sweeps (Figure 2)

**Table 6.2a — Threshold sweep at $z=0$ ($128^3$ Eulerian BD16; no $\delta_2$ wins everywhere):**

| $\delta_v$ | $N_v$ | $\langle R_v\rangle$ | `T2` | `T2+δ₂(m/a)` | `T6` (sph) | `T7` | `T7+δ₂(m/a)` | `T8` (ell) | `T8+δ₂(m/a)` | `T8 ESS` | `frac_rhi` | `mc_max` | $\min\delta_{\rm T7+a}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $-0.4$ | 1618 | 16.779 | 0.0643 | 0.1122 / 0.1122 | 0.0683 | 0.0675 | 0.1159 / 0.1170 | **0.0555** | 0.0953 / 0.0993 | 258.4 | 0.0818 | 0.0199 | $-0.5810$ |
| $-0.5$ | 1680 | 16.802 | 0.0533 | 0.0891 / 0.0995 | 0.0516 | 0.0569 | 0.0933 / 0.1046 | **0.0503** | 0.0758 / 0.0898 | 585.9 | 0.0973 | 0.0112 | $-0.6784$ |
| $-0.6$ | 1324 | 16.669 | 0.0424 | 0.0730 / 0.0962 | **0.0358** | 0.0482 | 0.0816 / 0.1045 | 0.0424 | 0.0617 / 0.0876 | 753.7 | 0.0869 | 0.0125 | $-0.7731$ |
| $-0.7$ | 561 | 16.529 | 0.0295 | 0.0637 / 0.1035 | **0.0184** | 0.0348 | 0.0700 / 0.1095 | 0.0248 | 0.0569 / 0.0985 | 1170.0 | 0.0866 | 0.0067 | $-0.8536$ |
| $-0.8$ | 191 | 13.457 | 0.0404 | 0.0805 / 0.1619 | **0.0205** | 0.0491 | 0.0922 / 0.1715 | 0.0339 | 0.0739 / 0.1581 | 816.9 | 0.0862 | 0.0064 | $-1.0539$ |

*(Note: $\delta_v=-0.8$ BD16 is the **only** bin across all benchmarks where additive $\delta_2$ drops below $-1$: $\min = -1.0467$ for `T2`, $-1.0539$ for `T7`, $-1.0492$ for `T8`; $\delta_2$ is not used for BD16 voids. Threshold sweep `T8` `Delta_at_1` equals `-0.4002, -0.4998, -0.5998, -0.6998, -0.8000`.)*

**Table 6.2b — Redshift sweep, Lagrangian advected voids (`PM_adv`):**

| Redshift & $\delta_v$ | $N_v$ | $\langle R_v\rangle$ | `T2` | `T2+δ₂(m)` | `T2+δ₂(a)` | `T7` | `T7+δ₂(m)` | `T7+δ₂(a)` | $\min\delta_{\rm T7+a}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $z=0.0, \delta_v=-0.5$ | 2363 | 16.108 | 0.0628 | 0.0439 | 0.0470 | 0.0581 | **0.0429** | 0.0514 | $-0.6886$ |
| $z=0.5, \delta_v=-0.5$ | 2186 | 16.033 | 0.0460 | **0.0256** | 0.0276 | 0.0471 | 0.0282 | 0.0318 | $-0.6428$ |
| $z=1.0, \delta_v=-0.5$ | 1442 | 15.956 | 0.0315 | **0.0196** | 0.0209 | 0.0328 | 0.0218 | 0.0238 | $-0.6167$ |
| $z=2.0, \delta_v=-0.4$ | 1377 | 15.001 | 0.0218 | **0.0176** | 0.0181 | 0.0232 | 0.0195 | 0.0201 | $-0.5057$ |

*(At $z=0.5, 1.0, 2.0$, **`T2+δ₂` beats `T7+δ₂`** under both multiplicative and additive couplings; even exact bin-averaged `T2_exactbin+δ₂(m)` gives $0.0516, 0.0290, 0.0215, 0.0187$, still beating `T7+δ₂(m)` at $z=1.0$ and $z=2.0$ because tidal shear and ensemble variance are weak at higher $z$.)*

**Table 6.2c — Redshift sweep, Eulerian BD16 voids (`BD16`, $128^3$):**

| Redshift & $\delta_v$ | $N_v$ | $\langle R_v\rangle$ | `T2` | `T2+δ₂(m/a)` | `T6` (sph) | `T7` | `T7+δ₂(m/a)` | `T8` (ell) | `T8+δ₂(m/a)` | `T8 ESS` | `frac_rhi` | `mc_max` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $z=0.0, \delta_v=-0.5$ | 1996 | 15.772 | 0.0579 | 0.1059 / 0.1149 | 0.0640 | 0.0606 | 0.1090 / 0.1194 | **0.0484** | 0.0852 / 0.0991 | 428.7 | 0.0803 | 0.0130 |
| $z=0.5, \delta_v=-0.5$ | 1723 | 15.671 | 0.0379 | 0.0581 / 0.0668 | **0.0320** | 0.0409 | 0.0619 / 0.0709 | 0.0353 | 0.0545 / 0.0641 | 663.2 | 0.0929 | 0.0066 |
| $z=1.0, \delta_v=-0.5$ | 1077 | 15.558 | 0.0278 | 0.0407 / 0.0470 | **0.0215** | 0.0292 | 0.0423 / 0.0488 | 0.0270 | 0.0395 / 0.0460 | 818.9 | 0.0924 | 0.0050 |
| $z=2.0, \delta_v=-0.4$ | 1728 | 13.524 | 0.0262 | 0.0335 / 0.0350 | **0.0163** | 0.0257 | 0.0333 / 0.0351 | 0.0271 | 0.0334 / 0.0350 | 760.5 | 0.0905 | 0.0053 |

**Table 6.2d — Radius-bin sweep at $z=0, \delta_v=-0.5$ ($128^3$ Eulerian BD16):**

| Radius bin [$h^{-1}\mathrm{Mpc}$] | $N_v$ | $\langle R_v\rangle$ | `T2` | `T2+δ₂(m/a)` | `T6` (sph) | `T7` | `T7+δ₂(m/a)` | `T8` (ell) | `T8+δ₂(m/a)` | `T8 ESS` | `frac_rhi` | `mc_max` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $R\in[12,15]$ | 2283 | 13.320 | 0.0823 | 0.1558 / 0.1602 | 0.0782 | 0.0822 | 0.1572 / 0.1637 | **0.0635** | 0.1243 / 0.1360 | 360.7 | 0.0805 | 0.0210 |
| $R\in[15,19]$ | 1618 | 16.735 | 0.0563 | 0.0886 / 0.0990 | **0.0516** | 0.0611 | 0.0951 / 0.1061 | 0.0582 | 0.0819 / 0.0950 | 471.1 | 0.0868 | 0.0145 |
| $R\in[19,24]$ | 839 | 21.140 | 0.0479 | 0.0554 / 0.0680 | 0.0455 | 0.0514 | 0.0607 / 0.0734 | **0.0441** | 0.0522 / 0.0656 | 579.0 | 0.0907 | 0.0119 |
| $R\in[24,32]$ | 480 | 27.110 | 0.0349 | 0.0364 / 0.0480 | **0.0314** | 0.0362 | 0.0403 / 0.0518 | 0.0363 | 0.0384 / 0.0503 | 701.8 | 0.0850 | 0.0100 |

*(Across the 9 $z=0$ BD16 bins in Tables 6.2a and 6.2d at $128^3$, the 9-bin mean RMSE is `T6 = 0.0446` [beating `T8` in 5/9 bins and `T2` in 8/9], `T8 = 0.0454` [beating `T2` in 6/9 bins, 1 tie], `T2 = 0.0501`, and `T7 = 0.0542`. See Section 6.5 for the full $192^3$ and $256^3$ mesh-convergence comparison, where `T2` overtakes `T8` and `T6` widens its lead over `T8` to 7/9 bins.)*

*(Threshold sweep rows for $\delta_v=-0.5$ and $-0.7$ reuse the `n_mc=16000` ablation runs; all other `T8` rows use `n_mc=12000`, `n_steps=50`, `nr_f=240`, `r_max_f_fac=3.5`. Note on `T2` vs `T8` where `T2` ties or beats `T8`: at $\delta_v=-0.6$ ($0.0424$ vs $0.0424$), $R\in[15,19]$ ($0.0563$ vs $0.0582$), $R\in[24,32]$ ($0.0349$ vs $0.0363$), and $z=2.0$ ($0.0262$ vs $0.0271$), both the 1D concentric Jensen bump at $u=0.1$—e.g., excluding $u=0.1$, `T8` vs `T2` becomes $0.0420$ vs $0.0428$ at $\delta_v=-0.6$, $0.0320$ vs $0.0338$ at $R\in[24,32]$, $0.0226$ vs $0.0227$ at $z=2.0$—and `T8` finite-ESS MC noise (`mc_max = 0.010–0.015`, notably in $R\in[15,19]$ at `n_mc=12000`) plus `T2`'s coarse-grid gradient smoothing (`T2_exactbin` gives $0.0479, 0.0644, 0.0383, 0.0271$ on those four bins) contribute. In Figure 2, all three panels plot solid `T8` (or `T7+δ₂`) against dashed `T2` (or `T2+δ₂`) matching the legend RMSEs.)*

### 6.3 Secondary Checks: Outflow Velocity & Tracer-Selected Voids (Figure 3 bottom)

- **Radial outflow velocity $v_r/(aHR_v)$** (seed 0 particles, $z=0$, BD16, $R_v\in[15,19]$): single-stream spherical `T2` ($q\,dy/d\ln a / R_v$) achieves RMSE **$0.0080$** ($\delta_v=-0.5, N=452$) and **$0.0119$** ($\delta_v=-0.7, N=124$), outperforming both `T4` ($N_s$-shell ensemble `vrad`: $0.0156, 0.0216$) and linear continuity applied either to the measured BD16 profile ($0.0118, 0.0194$) or to the threshold-only profile ($0.0195, 0.0305$). In `T4`, mass-weighting across 1D ensemble realizations ($\langle(1+\delta)v_r\rangle/\langle 1+\delta\rangle$) weights overdense infalling fluctuations more heavily at $u \ge 1.1$, pulling `vr_cgmse` negatively below `vr_t2` and `vr_pm` (e.g. at $\delta_v=-0.5, u=2.9$: `vr_pm = +0.0026`, `vr_t2 = +0.0037`, `vr_cgmse = -0.0069`; at $\delta_v=-0.7, u=2.9$: `+0.0640`, `+0.0559`, `+0.0441`). Note also the sign of `arXiv:1811.03132` Eq. (25):
  $$\frac{v_{bm}(r|a)}{f a H r}\,[1+\xi_{bm}(r|a)] = -\frac{\bar\xi_{bm}(r|a)}{3} - b_v\frac{\bar\xi_{mm}(r|a)}{3};$$
  with $b_v > 0$ at $r > R_L$ and $\bar\xi_{mm} > 0$, the missing $b_v$ term is negative (inward), opposite to `vr_pm > vr_cgmse`.
- **Biased Poisson tracer-selected voids** (zero tuning): draw tracers $n_t(\mathbf{x}) \sim \mathrm{Poisson}[\bar n (1+\delta_m)^\alpha / \langle(1+\delta_m)^\alpha\rangle]$ with $\alpha=1.5$, find BD16 voids in $\delta_t$ with $\delta_v^t=-0.6$ ($R_v\in[15,20], N=1993, \langle R_v\rangle=17.133, \Delta R = 0.5\,h^{-1}\mathrm{Mpc}$), and apply the naive analytic mapping $\delta_v^m = (1+\delta_v^t)^{1/\alpha}-1 = -0.4571$ (measured $\Delta_m(<R_v) = -0.4061$; the $+0.051$ offset is Jensen's inequality from sub-sphere density variance). Without tuning, the spherical baseline **`T2`** predicts the underlying matter profile to **$\mathrm{RMSE} = 0.0521$** (`T2+δ₂(m/a) = 0.0651 / 0.0723`), beating `T7` ($0.0557$) and `T8` ($0.0605$, `ESS=368.0, frac_near_rhi=0.0860, mc_err_max=0.0162`).

### 6.4 Supplementary Error Separation, Moving-Center Shift Test & High-$N_{\rm MC}$ Diagnostics (`run_diagnostics.py`, `data/diagnostics.json`, Figure 5)

To separate the physical origins of both the $\delta_2$ coupling sensitivity and the `T2` vs `T8` comparisons without altering the production benchmark runs above, `run_diagnostics.py` performs four targeted checks:

1. **Direct 3D PM test of the moving-center shift ($\delta_{\rm PM\_adv} - \delta_{\rm PM\_fix}$) and 4-way $\delta_2$ coupling comparison:**
   Comparing the actual simulation shift $\Delta_{\rm adv}^{\rm PM}(r) \equiv \delta_{\rm PM\_adv}(r) - \delta_{\rm PM\_fix}(r)$ and full `PM_adv` profiles across all four moving-center coupling prescriptions—Massara & Sheth (2018) Eq. (13) additive $\delta + \delta_2$, multiplicative $(1+\delta)(1+\delta_2)-1$, Massara & Sheth Eq. (19) Bernardeau-nonlinearized $(1-\delta_2/1.686)^{-1.686}-1$, and Massara & Sheth Eq. (20) evolving $\bar\delta_L(q) + D(a)\bar\delta_2(<q)$ directly inside nonlinear spherical/ellipsoidal dynamics (automatically conserving mass and preserving $1+\delta_m > 0$):

   | Benchmark | Model / shift | Full $[0,3]$ | Interior $[0,1]$ | Wall $[1,2]$ | Outer $[2,3]$ |
   |---|---|---:|---:|---:|---:|
   | $\delta_v=-0.5$ shift vs `PM_adv - PM_fix` | Additive $\delta_2$ (Eq. 13) | 0.0437 | 0.0691 | 0.0308 | **0.0015** |
   | | Multiplicative $(1+\delta_{\rm fix})\delta_2$ | **0.0358** | **0.0545** | **0.0294** | 0.0019 |
   | | Bernardeau $\delta_2$ (Eq. 19) | 0.0479 | 0.0769 | 0.0309 | 0.0017 |
   | $\delta_v=-0.5$ full profile vs `PM_adv` | `T7` (no $\delta_2$) | 0.0568 | 0.0657 | 0.0687 | 0.0254 |
   | | `T7+δ₂(mult)` | **0.0382** | **0.0516** | **0.0404** | 0.0090 |
   | | `T7+δ₂(Eq. 20, inside evol.)` ($\min=-0.6352$) | 0.0441 | 0.0552 | 0.0519 | 0.0095 |
   | | `T7+δ₂(add, Eq. 13)` | 0.0470 | 0.0680 | 0.0439 | 0.0092 |
   | | `T7+δ₂(Eq. 19)` ($\min=-0.6758$) | 0.0512 | 0.0710 | 0.0523 | **0.0089** |
   | $\delta_v=-0.7$ shift vs `PM_adv - PM_fix` | Additive $\delta_2$ (Eq. 13) | 0.0597 | 0.0999 | **0.0262** | 0.0029 |
   | | Multiplicative $(1+\delta_{\rm fix})\delta_2$ | **0.0301** | **0.0442** | 0.0275 | 0.0035 |
   | | Bernardeau $\delta_2$ (Eq. 19) | 0.0659 | 0.1105 | 0.0283 | **0.0028** |
   | $\delta_v=-0.7$ full profile vs `PM_adv` | `T7` (no $\delta_2$) | 0.0373 | 0.0333 | 0.0536 | 0.0133 |
   | | `T7+δ₂(mult)` | **0.0123** | **0.0143** | **0.0150** | 0.0054 |
   | | `T7+δ₂(Eq. 20, inside evol.)` ($\min=-0.7932$) | 0.0204 | 0.0281 | 0.0210 | **0.0049** |
   | | `T7+δ₂(add, Eq. 13)` | 0.0410 | 0.0679 | 0.0205 | 0.0051 |
   | | `T7+δ₂(Eq. 19)` ($\min=-0.8319$) | 0.0466 | 0.0769 | 0.0243 | 0.0050 |

   This cleanly localizes the entire coupling discrepancy (Figure 5 left): in the outer tail $u\in[2,3]$, all four $\delta_2$ forms yield virtually identical accuracy ($0.0089\text{--}0.0095$ at $\delta_v=-0.5$; $0.0049\text{--}0.0054$ at $\delta_v=-0.7$) and match `PM_adv - PM_fix` to $0.0015\text{--}0.0035$. Inside the void ($u<1$), linear $\delta_2(r)$ (filtered by $W_p(kR_L)$) changes sign near $r\approx R_L$ ($u\approx 0.67$ for $\delta_v=-0.7$), producing a $+0.118\text{ to }+0.158$ feature at $u=0.7\text{--}0.9$, whereas the actual 3D PM shift stays negative throughout $u\le 0.9$ (re-centering onto the deeper Eulerian minimum) and turns positive only at $u\ge 1.1$. The four prescriptions differ primarily in how strongly they suppress $\delta_2$ inside deep underdensities: Eq. (19) amplifies it ($0.0512, 0.0466$), Eq. (13) leaves it unattenuated ($0.0470, 0.0410$), multiplicative attenuates it by $(1+\delta)$ ($0.0382, 0.0123$), and Eq. (20) attenuates it via the nonlinear spherical Jacobian $\sim (1+\delta)^{1+1/\delta_c}$ ($0.0441, 0.0204$ for `T7`; $0.0556, 0.0259$ for `T2`, both improving substantially over Eq. 13 and no-$\delta_2$ at $\delta_v=-0.7$). All four stay strictly above $-1$, confirming that the nonlinear moving-center coupling inside $u<1.5$ is a substantive theoretical uncertainty spanning RMSE $0.0123\text{--}0.0466$ at $\delta_v=-0.7$.

2. **High-$N_{\rm MC}$ ($4\times$ production) MC-noise separation on the `T2` tie/loss bins:**

   | Bin (`T8`, `n_mc=48000`) | `T2` | `T8` (`12k` prod) | `T8` (`48k`) | `T2` ($u\ge 0.3$) | `T8` `48k` ($u\ge 0.3$) | `48k ESS` | `48k mc_max` |
   |---|---:|---:|---:|---:|---:|---:|---:|
   | $\delta_v=-0.6$ | 0.0424 | 0.0424 | **0.0382** | 0.0428 | **0.0376** | 2872.6 | 0.0040 |
   | $R\in[15,19]$ | 0.0563 | 0.0582 | **0.0506** | 0.0555 | **0.0487** | 1786.8 | 0.0076 |
   | $R\in[24,32]$ | **0.0349** | 0.0363 | 0.0351 | 0.0338 | **0.0319** | 2467.6 | 0.0048 |
   | $z=2.0$ ($\delta_v=-0.4$) | **0.0262** | 0.0271 | 0.0269 | **0.0227** | 0.0232 | 2922.6 | 0.0019 |

   | Redshift (`T7+δ₂(m)`, `n_mc=8000`) | `T2+δ₂(m)` | `T7+δ₂` (`2k` prod) | `T7+δ₂` (`8k`) | `T7+δ₂(a)` (`8k`) | `8k mc_max` | Interior $[0,1]$ (`T2`/`T7 8k`) | Wall $[1,2]$ (`T2`/`T7 8k`) |
   |---|---:|---:|---:|---:|---:|---:|---:|
   | $z=0.5, \delta_v=-0.5$ | **0.0256** | 0.0282 | 0.0279 | 0.0318 | 0.0021 | 0.0379 / 0.0422 | 0.0205 / 0.0213 |
   | $z=1.0, \delta_v=-0.5$ | **0.0196** | 0.0218 | 0.0217 | 0.0237 | 0.0015 | 0.0291 / 0.0319 | 0.0154 / 0.0178 |
   | $z=2.0, \delta_v=-0.4$ | **0.0176** | 0.0195 | 0.0190 | 0.0197 | 0.0011 | 0.0276 / 0.0291 | 0.0109 / 0.0130 |

   This cleanly separates finite-MC noise from genuine model behavior (Figure 5 right): on the two $z=0$ intermediate BD16 bins ($\delta_v=-0.6$ and $R\in[15,19]$), raising `n_mc` $4\times$ reduces `T8` below `T2` ($0.0382$ vs $0.0424$; $0.0506$ vs $0.0563$, matching the ablation $\delta_v=-0.5$ result $0.0503$). Conversely, on the weakly nonlinear BD16 bins ($R\in[24,32]$ and $z=2.0$, `ESS = 2467.6–2922.6`) **and** on the high-$z$ advected bins ($z=0.5, 1.0, 2.0$ at `n_mc=8000`, `mc_max = 0.0011–0.0021`), `T2` genuinely ties or beats the full model—primarily in the interior $u\in[0,1]$ and inner wall $u\in[1,2]$—confirming a genuine model-level limit rather than MC variance. Comparing against exact bin-averaged `T2_exactbin` ($0.0290, 0.0215, 0.0187$ on $z=0.5, 1.0, 2.0$ advected voids and $0.0271$ at $z=2.0$ BD16) shows that at higher redshift the exact-bin spherical baseline and the $4\times$-MC full model agree to within $0.0002\text{--}0.0011$, as expected when tidal shear and shell-crossing variance are weak.

3. **Radial-region separation (`T2` vs `T8` on BD16) & $192^3$ PM force-resolution sensitivity:** Across $z=0$ BD16 bins, `T8`'s main gain over `T2` occurs in the wall region $u\in[1,2]$ on small/nonlinear voids (e.g., $R\in[12,15]$: $0.0957$ vs $0.1323$; $\delta_v=-0.4$: $0.0730$ vs $0.0887$; $\delta_v=-0.7$: $0.0390$ vs $0.0468$). However, checking against the single-seed convergence runs in `convergence_pm.json` ($\delta_v=-0.5, R\in[15,19]$) shows that while `T8` beats `T2` at $\Delta x = 3.91\,h^{-1}\mathrm{Mpc}$ ($128^3, L=500$: $0.0472$ vs $0.0510$; $192^3, L=750$: $0.0489$ vs $0.0523$), at higher force resolution ($192^3, L=500, \Delta x=2.60\,h^{-1}\mathrm{Mpc}$) the sharper PM wall moves closer to `T2` (**$0.0429$** vs `T8 = 0.0478`, `T7 = 0.0493`, `T2_exactbin = 0.0508`), reinforcing the need for high-resolution TreePM/hydrodynamical SU validation.

4. **4-box SEM-weighted $\chi^2/\mathrm{dof}$ & pure top-hat shell (`smooth_mass_shells=False`) robustness:** Evaluating $\chi^2/\mathrm{dof}$ against the 4-box PM SEMs confirms that all model residuals are highly significant systematic modeling errors rather than simulation noise (`PM_adv` $\delta_v=-0.7$: `T7+δ₂(m)` $27.15$ vs `T7+δ₂(a)` $659.55$, `T2+δ₂(m)` $19.82$ vs `T2+δ₂(a)` $622.33$; `PM_adv` $\delta_v=-0.5$: `T7+δ₂(m)` $54.92$ vs `T7+δ₂(a)` $102.89$, `T2+δ₂(m)` $47.40$; BD16 $z=0$: $97\text{--}3077$ PM-only, $25\text{--}117$ with `T8` MC SEM). Switching to pure spherical top-hat mass shells (`smooth_mass_shells=False`) slightly raises RMSEs for both models on $z=0$ `PM_adv` (`T7+δ₂(m/a)`: $0.0454/0.0514$ at $\delta_v=-0.5$ and $0.0156/0.0371$ at $\delta_v=-0.7$, $\min\delta_{\rm T7+a} = -0.6975, -0.8477$; `T2+δ₂(m/a)`: $0.0531/0.0519$ and $0.0200/0.0340$), confirming that both the sensitivity to $\delta_2$ coupling (with additive profiles remaining above $-1$) and the `T2` vs `T7` comparison are robust to the mass-shell smoothing convention.

5. **Isolating Eulerian selection (`T6`, spherical) vs Bond–Myers shear (`T8`, ellipsoidal) on $z=0$ BD16 voids (`n_mc=16000`, `smooth_mass_shells=True`):** Comparing spherical Eulerian selection `T6` directly against `T2` and `T8` at $128^3$ shows that **`T6` achieves a lower RMSE than `T8` in 5 of the 9 $z=0$ bins** ($\delta_v=-0.6$: `0.0358` vs `0.0424`; $\delta_v=-0.7$: `0.0184` vs `0.0248`; $\delta_v=-0.8$: `0.0205` vs `0.0339`; $R\in[15,19]$: `0.0516` vs `0.0582`; $R\in[24,32]$: `0.0314` vs `0.0363`) and a slightly lower 9-bin mean (**`0.0446` vs `0.0454`**), while running $\sim 25\times$ faster than `T8`. At $128^3$, `T8` beats `T6` only in the 4 shallow/small bins ($\delta_v=-0.4$, $\delta_v=-0.5$, $R\in[12,15]$, $R\in[19,24]$); at higher PM mesh resolution ($192^3$ and $256^3$, Section 6.5), `T6` overtakes `T8` on $\delta_v=-0.5$, $R\in[12,15]$, and $R\in[19,24]$ as well, beating `T8` in **7 of 9 bins**. Thus our data do not show a net gain from Bond–Myers ellipsoidal shear for Eulerian voids.

### 6.5 Multi-Resolution PM Mesh Convergence ($128^3 \to 192^3 \to 256^3$) and Spherical `T6` vs Ellipsoidal `T8` (`run_resolution_study.py`, `data/resolution_convergence.json`, Figure 6)

To test whether the $128^3$ ordering between `T8`, `T6`, and `T2` survives higher PM force resolution, `run_resolution_study.py` holds the physical void-definition smoothing scale fixed at $R_g = 500/256 = 1.953125\,h^{-1}\mathrm{Mpc}$ ($L = 500\,h^{-1}\mathrm{Mpc}$, `n_steps=50`, 2LPT ICs, exact same `r_search` grids as `run_benchmarks.py`) and evaluates:
- All **four production seeds (`42, 101, 202, 303`)** at **$192^3$** ($\Delta x = 2.604\,h^{-1}\mathrm{Mpc}$, $0.5\,(h^{-1}\mathrm{Gpc})^3$) across all 9 $z=0$ BD16 bins, the 2 $z=0$ Lagrangian EST bins, and all 4 redshift-sweep bins;
- **Seed `42`** at **$128^3$, $192^3$, and $256^3$** ($\Delta x = 1.953\,h^{-1}\mathrm{Mpc}$) for a same-seed three-mesh convergence sequence across all 9 $z=0$ BD16 bins and both $z=0$ Lagrangian bins;
- Both **stored $128^3$ predictions** and **freshly re-evaluated `T2`, `T6`, `T7`, `T8`** at the exact 4-seed $192^3$ $\langle R_v \rangle$ (plus `T6` at $N_{\rm MC}=48{,}000$ and a pure top-hat `smooth_mass_shells=False` check);
- A **stacking decomposition** on seed 42 at $128^3$ and $192^3$ comparing raw CIC mesh stacking against $R_g$-smoothed mesh stacking and direct un-gridded particle stacking.

**Table 6.5a — All 9 $z=0$ Eulerian BD16 bins across $128^3$, $192^3$, and $256^3$ (fixed $R_g = 1.953\,h^{-1}\mathrm{Mpc}$):**

| Bin | $128^3$ (4s) `T2 / T6 / T8` | $192^3$ s42 `T2 / T8` | $192^3$ (4s) `T2 / T6 / T6(48k) / T8` | $192^3$ (4s) fresh $\langle R_v\rangle$ `T2 / T6 / T8` | $256^3$ s42 `T2 / T6 / T6(48k) / T8` | s42 $\Delta_{\rm PM}$ ($128\!\to\!192$ / $192\!\to\!256$) |
|---|---:|---:|---:|---:|---:|---:|
| $\delta_v=-0.4$ | `0.0643 / 0.0683 / 0.0555` | `0.0539 / 0.0537` | `0.0524 / 0.0592 / 0.0564 / 0.0509` | `0.0522 / 0.0494 / 0.0513` | `0.0518 / 0.0592 / 0.0553 / 0.0534` | `0.0278 / 0.0096` |
| $\delta_v=-0.5$ | `0.0533 / 0.0516 / 0.0503` | `0.0507 / 0.0560` | `0.0477 / 0.0445 / 0.0425 / 0.0542` | `0.0473 / 0.0493 / 0.0504` | `0.0515 / 0.0482 / 0.0466 / 0.0614` | `0.0282 / 0.0145` |
| $\delta_v=-0.6$ | `0.0424 / 0.0358 / 0.0424` | `0.0422 / 0.0524` | `0.0400 / 0.0332 / 0.0330 / 0.0502` | `0.0400 / 0.0324 / 0.0394` | `0.0468 / 0.0409 / 0.0408 / 0.0588` | `0.0317 / 0.0099` |
| $\delta_v=-0.7$ | `0.0295 / 0.0184 / 0.0248` | `0.0256 / 0.0294` | `0.0278 / 0.0198 / 0.0232 / 0.0312` | `0.0278 / 0.0240 / 0.0303` | `0.0285 / 0.0230 / 0.0252 / 0.0330` | `0.0457 / 0.0068` |
| $\delta_v=-0.8$ | `0.0404 / 0.0205 / 0.0339` | `0.0331 / 0.0388` | `0.0238 / 0.0369 / 0.0292 / 0.0284` | `0.0243 / 0.0371 / 0.0416` | `0.0249 / 0.0338 / 0.0273 / 0.0265` | `0.0617 / 0.0325` |
| $R\in[12,15]$ | `0.0823 / 0.0782 / 0.0635` | `0.0693 / 0.0655` | `0.0679 / 0.0594 / 0.0654 / 0.0667` | `0.0679 / 0.0597 / 0.0585` | `0.0695 / 0.0603 / 0.0650 / 0.0778` | `0.0380 / 0.0281` |
| $R\in[15,19]$ | `0.0563 / 0.0516 / 0.0582` | `0.0577 / 0.0658` | `0.0518 / 0.0513 / 0.0487 / 0.0595` | `0.0519 / 0.0467 / 0.0517` | `0.0625 / 0.0642 / 0.0598 / 0.0736` | `0.0275 / 0.0185` |
| $R\in[19,24]$ | `0.0479 / 0.0455 / 0.0441` | `0.0481 / 0.0468` | `0.0480 / 0.0452 / 0.0461 / 0.0458` | `0.0478 / 0.0499 / 0.0516` | `0.0518 / 0.0482 / 0.0489 / 0.0494` | `0.0223 / 0.0131` |
| $R\in[24,32]$ | `0.0349 / 0.0314 / 0.0363` | `0.0369 / 0.0385` | `0.0394 / 0.0356 / 0.0374 / 0.0411` | `0.0394 / 0.0372 / 0.0335` | `0.0438 / 0.0397 / 0.0425 / 0.0441` | `0.0204 / 0.0177` |
| **9-bin mean** | **`0.0501 / 0.0446 / 0.0454`** | **`0.0464 / 0.0497`** | **`0.0443 / 0.0428 / 0.0424 / 0.0476`** | **`0.0443 / 0.0429 / 0.0454`** | **`0.0479 / 0.0464 / 0.0457 / 0.0531`** | **`0.0337 / 0.0167`** |
| **Win counts** | `T8<T2: 6/9 (1 tie); T6<T8: 5/9` | `T2<T8: 6/9` | `T2<T8: 6/9; T6<T8: 7/9; T6<T2: 7/9` | `T8<T2: 5/9; T6<T8: 7/9; T6<T2: 6/9` | `T2<T8: 8/9; T6<T8: 7/9; T6<T2: 6/9 (7/9 48k)` | — |

*(Note: 2-seed $192^3$ [seeds 42, 101] gives `T2` ahead in 6/9 bins, mean `0.0448` vs `T8 = 0.0478`, including `0.0497` vs `0.0556` at $\delta_v=-0.5$ and `0.0291` vs `0.0327` at $\delta_v=-0.7$. On seed 42 at $128^3$, `T8` beats `T2` in 7/9 bins, mean `0.0459` vs `0.0507`. Using low-MC-noise `T8_48k` from Section 6.4 against 4-seed $192^3$ gives `0.0421` vs `T2 = 0.0400` / `T6_48k = 0.0330` at $\delta_v=-0.6$, `0.0516` vs `0.0518` / `0.0487` at $R\in[15,19]$, and `0.0390` vs `0.0394` / `0.0374` at $R\in[24,32]$; `T2_exactbin` averages `0.0492` at 4-seed $192^3$ and `0.0515` at $256^3$, still beating `T8`'s `0.0531` at $256^3$.)*

**Key physical findings from the multi-resolution study (Figure 6):**
1. **PM convergence & wall sharpening explain the `T8` vs `T2` reversal:** Between $128^3$ and $192^3$ (seed 42), the mean PM profile shifts by `0.0337` (4-seed mean `0.0299`), halving to `0.0167` between $192^3$ and $256^3$ (`0.0068` at $\delta_v=-0.7$, `0.0096` at $\delta_v=-0.4$, `0.0099` at $\delta_v=-0.6$). Physically, $128^3$ PM force softening ($\Delta x = 3.91\,h^{-1}\mathrm{Mpc}$) suppressed the nonlinear compensation wall (e.g. at $\delta_v=-0.5, u=1.1, 1.3, 1.5$: `-0.221, +0.025, +0.125` at $128^3$ vs `-0.172, +0.109, +0.156` at $192^3$; at $R\in[12,15]$: `-0.265, -0.028, +0.120` vs `-0.219, +0.087, +0.210`). Because Bond–Myers shear in `T8` heavily smears the wall (`-0.138, +0.020, +0.047` at $\delta_v=-0.5$), `T8` coincidentally benefited from the under-resolved $128^3$ wall; once the $N$-body wall sharpens at $192^3$ and $256^3$, it moves away from `T8` and closer to spherical `T2` (`-0.107, +0.087, +0.064`) and `T6` (`-0.104, +0.079, +0.065`). Freshly re-evaluating `T2`, `T6`, `T7`, `T8` at the exact $192^3$ $\langle R_v \rangle$ (which shifts by only $|\Delta R_v| \le 0.11\,h^{-1}\mathrm{Mpc}$) leaves `T8`'s 9-bin mean (`0.0454`) above both `T2` (`0.0443`) and `T6` (`0.0429`), with individual-bin fluctuations in `T8` dominated by $N_{\rm MC}=16{,}000$ sampling noise (`mc_err_max ~ 0.006–0.017`). **No gain of `T8` over `T2` is established beyond the $128^3$ mesh.**
2. **Direct-particle vs CIC stacking confirms force resolution (not CIC gridding) drives the reversal:** On seed 42 at $192^3$, direct un-gridded particle stacking agrees with raw CIC stacking to `RMSE = 0.0026–0.0057` (`0.0031–0.0073` at $128^3$) and shows the exact same `T2` vs `T8` ordering whether stacked on raw CIC (`dv=-0.5`: `0.0507` vs `0.0560`; `dv=-0.7`: `0.0256` vs `0.0294`), $R_g$-smoothed density (`0.0429` vs `0.0474`; `0.0197` vs `0.0241`), or direct particles (`0.0496` vs `0.0542`; `0.0268` vs `0.0307`).
3. **Redshift sweep and Lagrangian advected voids at $192^3$ and $256^3$:** Across all four redshifts ($z=0.0, 0.5, 1.0, 2.0$) at $192^3$ (4 seeds), `T2` beats `T8` on Eulerian BD16 voids at every redshift (`0.0477, 0.0355, 0.0254, 0.0218` vs `0.0512, 0.0364, 0.0258, 0.0241`; `T6`: `0.0462, 0.0351, 0.0279, 0.0238`). On Lagrangian advected voids (`PM_adv`), refining to $192^3$ (4 seeds) and $256^3$ (seed 42) moves `T2+δ₂(m)` ahead of `T7+δ₂(m)` at $z=0, \delta_v=-0.5$ (`0.0261` vs `0.0296` at $192^3$; `0.0263` vs `0.0305` at $256^3$; additive `0.0349/0.0363` vs `0.0425/0.0440`) and across all four redshifts (`192^3`: `0.0263, 0.0176, 0.0136, 0.0122` vs `0.0292, 0.0207, 0.0143, 0.0124`), while at $z=0, \delta_v=-0.7$ both rise from their $128^3$ values to `0.0250` vs `0.0236` ($192^3$, additive `0.0473` vs `0.0496`) and `0.0263` vs `0.0250` ($256^3$).
4. **Pure top-hat shell convention (`smooth_mass_shells=False`) & high-$N_{\rm MC}$ ($48{,}000$) MC-noise checks:** Re-evaluating `T2`, `T6`, `T7`, and `T8` with pure unsmoothed spherical top-hat mass shells (matching the $\Delta x \to 0$ unsmoothed matter field around $R_g$-selected voids) reinforces the `T2` vs `T8` reversal: **`T2` beats `T8` in 7 of 9 bins at $192^3$** (4 seeds: 9-bin mean `0.0412` vs `0.0472`, `T7 = 0.0418`, `T2_exactbin = 0.0510`) and **6 of 9 bins at $256^3$** (seed 42: `0.0435` vs `0.0486`, `T7 = 0.0452`, `T2_exactbin = 0.0517`). Notably, unregularized small-$q$ CDM variance degrades spherical multi-shell `T6` strongly under `smooth_mass_shells=False` (`0.0701` at $192^3$, `0.0679` at $256^3$), confirming that `T6`'s slight edge over `T2` under `smooth_mass_shells=True` is sensitive to the mass-shell smoothing convention and should not be over-claimed. Finally, removing `T8` MC noise by raising $N_{\rm MC}=48{,}000$ across all seven higher-variance bins (`T8_hi`, combined with the already low-SEM `dv=-0.7, -0.8` runs) leaves every conclusion intact: `T8_hi` beats `T2` in 8/9 bins at $128^3$ (`0.0446` vs `0.0501`) but reverses at $192^3$ (4 seeds: `T2` beats `T8_hi` in 5/9 bins, mean `0.0443` vs `0.0446`; `T6_48k` beats `T8_hi` in 6/9, `0.0424` vs `0.0446`) and $256^3$ (seed 42: `T2` beats `T8_hi` in 7/9 bins, `0.0479` vs `0.0496`; `T6_48k` beats `T8_hi` in 7/9, `0.0457` vs `0.0496`).

---

## 7. Comparison with Published Magneticum Hydrodynamical Profiles (`arXiv:2509.07092`; Figure 4)

Data archived in `data/magneticum/` (source: `github.com/nicosmo/void_profile_analysis`, WMAP7). **Crucial caveat:** Magneticum uses **VIDE/ZOBOV watershed voids**, not spherical-underdensity voids.

- **Test A (`Fig13_ultra_hr.csv`, Box4 $L=48\,h^{-1}\mathrm{Mpc}$, fixed $z=0.07$ voids evolved from $z=2.79\to 0.07$, $u\in[0.2, 2.5]$):** $N_s$-shell vs linear-growth RMSE is $0.7526$ vs $0.8760$ ($Q=[0.0,0.25], N=60$), $0.3772$ vs $0.3735$ ($[0.25,0.5], N=61$), $0.3747$ vs $0.3862$ ($[0.5,0.75], N=59$), and $0.1789$ vs $0.1322$ ($[0.75,1.0], N=60$). Because Box4 contains only $\sim 60$ voids per quartile with noisy $0.05 R_v$ bins, inverting the noisy $z=2.79$ profile amplifies inner-core fluctuations, so this test is inconclusive beyond confirming consistent evolution amplitude.
- **Test B (`Fig5_midres_cdm_voids.csv`, Box0 $L=2688\,h^{-1}\mathrm{Mpc}$, $r/R_{\rm eff}\in[0,5]$):** Matching a single core threshold $\Delta_m(<r_c)$ at $r_c = 0.6 R_{\rm eff}$ (zero radial shape parameters; $R_g = 1.0\,h^{-1}\mathrm{Mpc}$):

| Case | $N_v$ | $r_c$ | $\delta_v^c$ | `T2` | `T2+δ₂(m/a)` | `T7` | `T7+δ₂(m/a)` | `T8` | `T8+δ₂(m/a)` | $\min\delta_{\rm T7+a}$ | Wall peak Mag vs `T7+δ₂(m)` vs `T8` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| $z=0.00, [15,20]$ | 169172 | 10.5 | $-0.5847$ | 0.0778 | 0.0911 / 0.1068 | 0.0768 | 0.0959 / 0.1142 | 0.0834 | **0.0699** / 0.0943 | $-0.8023$ | $+0.2905@1.05$ vs $+0.2656@0.85$ vs $+0.0202@1.15$ |
| $z=0.00, [20,25]$ | 121331 | 13.5 | $-0.5863$ | 0.0581 | 0.0637 / 0.0784 | 0.0545 | 0.0647 / 0.0811 | 0.0622 | **0.0537** / 0.0713 | $-0.7526$ | $+0.1651@1.05$ vs $+0.1173@0.85$ vs $+0.0043@2.65$ |
| $z=0.00, [25,30]$ | 59033 | 16.5 | $-0.5915$ | 0.0494 | 0.0542 / 0.0679 | **0.0453** | 0.0523 / 0.0672 | 0.0506 | 0.0488 / 0.0635 | $-0.7355$ | $+0.0915@1.05$ vs $+0.0225@0.85$ vs $+0.0063@2.95$ |
| $z=0.00, [30,35]$ | 19355 | 19.5 | $-0.6055$ | 0.0430 | 0.0478 / 0.0609 | **0.0367** | 0.0440 / 0.0579 | 0.0422 | 0.0444 / 0.0574 | $-0.7311$ | $+0.0491@1.15$ vs $+0.0022@4.85$ vs $+0.0024@4.15$ |
| $z=0.90, [20,25]$ | 138987 | 13.5 | $-0.4955$ | 0.0542 | 0.0478 / 0.0504 | 0.0500 | **0.0434** / 0.0464 | 0.0569 | 0.0487 / 0.0509 | $-0.6192$ | $+0.1041@1.05$ vs $+0.0021@4.05$ vs $+0.0010@4.35$ |
| $z=1.98, [20,25]$ | 140535 | 13.5 | $-0.4265$ | 0.0601 | 0.0560 / 0.0563 | 0.0564 | **0.0519** / 0.0521 | 0.0604 | 0.0562 / 0.0562 | $-0.5596$ | $+0.0722@1.05$ vs $-0.0003@3.95$ vs $-0.0009@4.95$ |

*(With `T8 ESS = 348.7–543.1`, `frac_near_rhi = 0.0655–0.0972`.)* Across all 6 watershed bins, `T7` modestly outperforms `T2` (by $0.001\text{--}0.006$), while additive $\delta_2$ again yields higher RMSEs than multiplicative $\delta_2$ on every $z=0$ bin while remaining well above $-1$ ($\min = -0.8023\text{ to }-0.5139$). The `T7+δ₂(m)` compensation wall sits **`-0.20 R_eff` inward** of the Magneticum watershed wall (`0.85` vs `1.05`) in `[15,20], [20,25], [25,30]` (reflecting the geometric mismatch between spherical core-matched radius $r_c = 0.6 R_{\rm eff}$ and Voronoi ridge radius $R_{\rm eff}$), approaches the peak height only at `[15,20]` (`+0.2656` vs `+0.2905`), and misses the wall ridge on `[25,30]`, `[30,35]`, `z=0.90`, and `z=1.98`.

---

## 8. Weakest Step, Limitations & What Remains Open

- **Weakest steps:**
  1. **No net gain from Bond–Myers ellipsoidal shear for Eulerian voids, and reversal of `T8` vs `T2` beyond $128^3$:** Coupling Bond–Myers isolated homogeneous ellipsoidal deformation independently per shell over-smears the Eulerian compensation wall (leaving a $\sim 0.08\text{--}0.11$ wall-height deficit at $\delta_v=-0.5$), adds a 1D concentric Jensen central bump at $u=0.1$, and introduces finite-ESS MC noise (`mc_err_max = 0.005–0.021`). Consequently, spherical Eulerian `T6` beats ellipsoidal `T8` in 5/9 $z=0$ bins at $128^3$ (`0.0446` vs `0.0454`) and 7/9 at both $192^3$ (`0.0428` vs `0.0476`) and $256^3$ (`0.0464` vs `0.0531`), while refining the PM mesh from $128^3 \to 192^3 \to 256^3$ sharpens the $N$-body wall and causes simple deterministic `T2` to overtake `T8` in 6/9 bins at $192^3$ (`0.0443` vs `0.0476`; and at all four redshifts $z=0\text{--}2$) and 8/9 bins at $256^3$ (`0.0479` vs `0.0531`).
  2. **Un-derived nonlinear $\delta_2$ coupling:** Combining the linear-theory void-motion term $\delta_2(r)$ multiplicatively versus additively (Massara & Sheth 2018, Eq. 13) changes `PM_adv` RMSE sharply at $z=0$ ($0.0382$ vs $0.0470$ at $\delta_v=-0.5$; $0.0123$ vs $0.0410$ at $\delta_v=-0.7$, worse than $0.0373$ without $\delta_2$) while all advected additive profiles remain strictly above $-1$, so positivity alone does not decide between them; deriving the exact nonlinear moving-center displacement convolution remains open.
- **Still open:**
  1. A first-principles non-spherical / tidal-web dynamics treatment that captures filamentary/sheet infall and non-overlapping void-in-cloud exclusion without over-smearing the compensation wall—so that it reliably improves upon simple spherical predictors (`T2` and `T6`) at converged high force resolution ($\ge 192^3\text{--}256^3$ PM and TreePM).
  2. First-principles derivation of the nonlinear void-motion coupling beyond the additive (Massara & Sheth Eq. 13) vs multiplicative $\mathcal{O}(\delta_1\delta_2)$ ambiguity.
  3. First-principles treatment of **watershed/topological void finders** (VIDE/ZOBOV, AVISM) without a finder-dependent core-radius mapping (`r_c = 0.6 R_eff`), closing the `-0.20 R_eff` wall-location offset and missing wall ridges on large/high-$z$ Magneticum bins.
  4. Coupling to a non-calibrated **conditional halo mass function / HOD**, including Jensen fluctuation corrections (our $\alpha=1.5$ Poisson demo shows a $+0.051$ threshold shift), plus **RSD, Alcock–Paczyński, and weak-lensing** comparison against Stage-IV surveys (DESI, Euclid, Roman, UNIONS×BOSS).
  5. Validation against large-volume, high-resolution **full TreePM/hydrodynamical $N$-body SU void catalogues** (our PM study spans $\Delta x = 3.91, 2.60, 1.95\,h^{-1}\mathrm{Mpc}$ with no baryonic physics), and eliminating the 1D concentric Jensen bump at $u=0.1$ and mass-weighted outer-velocity bias in `T4`.

---

## 9. Exact Reproduction Command & Search Log

Run from inside this folder:

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 -u run_benchmarks.py           # full 128^3 suite (~60 min on 1 core, <1 GB RAM); `--only production` for production_benchmarks.json (~31 min)
python3 -u analyze_magneticum.py       # ~8 min on 1 core (uses local data/magneticum/)
python3 -u run_diagnostics.py          # ~10 min on 2 cores (error separation, 48k T8 check -> data/diagnostics.json)
python3 -u run_resolution_study.py     # ~60 min on 2 cores (4-seed 192^3, seed-42 256^3, T2/T6/T7/T8 convergence -> data/resolution_convergence.json)
python3 -u make_figures.py             # ~4 s (generates figures/fig1..fig6)
python3 -u test_physics.py             # ~12 s quick physics unit tests
```

**Files included:** `cosmology.py`, `spherical_model.py`, `cgmse_theory.py`, `ellipsoidal_cgmse.py`, `pm3d_sim.py`, `run_benchmarks.py`, `analyze_magneticum.py`, `run_diagnostics.py`, `run_resolution_study.py`, `make_figures.py`, `test_physics.py`, `pilot_compare.py`, `requirements.txt`, `solution.md`, `result.json`, `ISSUE.md`, `RESPONSE.md`, `data/{validation.json, convergence_theory.json, convergence_pm.json, production_benchmarks.json, magneticum_comparison.json, diagnostics.json, resolution_convergence.json, magneticum/{Fig5_midres_cdm_voids.csv, Fig13_ultra_hr.csv}}`, `figures/{fig1_ablation_ladder.png, fig2_sweeps.png, fig3_convergence.png, fig4_magneticum.png, fig5_diagnostics.png, fig6_resolution_and_t6.png}`.

**Literature searches logged:**
1. `"cosmic void" "density profile" "first principles" OR "excursion set" OR "constrained" 2025 2026 arxiv`
2. `site:arxiv.org "void" "matter density profile" "spherical" OR "Zel'dovich" OR "Lagrangian" 2024 2025 2026`
3. `"2612.18086" OR "2602.17644" OR "2601.14362" arxiv void profile`
4. `"Massara" "Sheth" "void" "density profile" "2024" OR "2025" OR "2026" arxiv`
5. `site:arxiv.org "excursion set" "void" "density profile" "spherical" 2023 2024 2025 2026`
6. `site:arxiv.org "void" "matter density profile" "shell crossing" OR "constrained" "peak" 2024 2025 2026`
7. `"void" "density profile" "1811.03132" OR "Massara" "excursion set peaks" OR "constrained" "trough"`
8. `"void density profile" "first-principles" OR "perturbation theory" OR "Zel'dovich" OR "Eulerian" "2022" OR "2023" OR "2024" OR "2025" OR "2026"`
9. `"Stopyra" "void" "Zel'dovich" "density profile" 2021 arxiv`
10. `"spherical" "void finder" "matter density profile" "excursion set" "Massara" OR "Verza" OR "Jennings" OR "Chan" 2020..2026 arxiv`
11. `"void density profile" "shell crossing" "multi-shell" OR "conditional variance" OR "constrained realization" arxiv`
12. `"void" "density profile" "constrained" "Gaussian" "spherical" "evolution" OR "multi-shell" "shell crossing"`
13. `"Banerjee & Dalal" OR "Pylians" "spherical void" "density profile" "theory" OR "excursion set"`
14. `"void" "density profile" "excursion set peak" OR "BBKS" "spherical" "evolution" "non-commutation" OR "variance" "multi-shell"`
15. `"spherical underdensity" "void density profile" "first principles" "no free parameters" OR "parameter-free" arxiv`
16. Direct arXiv inspections of `2601.14362`, `2602.17644`, `2612.18086`, `2610.18348`, `2507.13450`, `2509.07092`, `2507.14120`, `2504.15902`, `2504.14616`, `2605.03779`, `2502.05262`, `2608.13347`, `1811.03132` (incl. Section 4 Eq. 13), `2401.14451`, `2007.14395`; GitHub datasets `nicosmo/void_profile_analysis` and `oscarmonllor99/AVISM_BGS_LRG_voids`.
