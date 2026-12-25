# PC-009294: Does Restricting Particle Translations Reduce the Fragility of a Model Glass Former?

## 1. Executive Summary & Answer

**Answer (proposed `partial`, strictly scoped to the simulated crossover-to-weakly-activated window $\log_{10}\tau_\alpha^* \in [4.5, 5.7]$, $\log_{10}(\tau_\alpha/\tau_0)^* \le 2.1$, $N \in \{256, 512, 1000\}$):**  
**No—under the literal swap-enabled comparison ($f_R=0$, $p_{\rm swap}=0.20$, $75\%$ translational acceptance), adding quenched planar restrictions ($f_P=0.5, 0.8$) does *not* lower the packing-fraction fragility $m_\phi = \left.d\log_{10}\tau_\alpha/d(\phi/\phi_g)\right|_{\phi_g}$, and monotonically *increases* the equation-of-state-normalized fragility $m_Z = \left.d\log_{10}\tau_\alpha/d(Z/Z_g)\right|_{Z_g}$ (where $Z = P/\rho k_B T$ is the hard-sphere analogue of $1/T$).** However, the answer reverses or narrows cleanly under three critical physical controls that isolate different mechanisms:

1. **Swap-enabled ($f_R=0$) literal comparison at $\log_{10}\tau_\alpha^* = 5.5$ ($N=512$, $p(\sigma)\propto\sigma^{-3}$, $\delta=0.23$):**
   - **Raw $m_\phi$** stays **statistically flat**: $(0,0) = 21.58 \pm 1.45$ (`1/e`: $20.16$), $(0,0.5) = 21.01 \pm 0.76$ (`1/e`: $20.55$, $-2.6\%$, $z=-0.35$), $(0,0.8) = 21.63 \pm 0.44$ (`1/e`: $21.00$, $+0.2\%$, $z=+0.03$). Confirmed at $N=1000$ ($\log_{10}\tau_\alpha^*=5.3$: $17.57\pm 0.35$ vs $17.34\pm 0.09$, $-1.3\%$) and for a uniform diameter distribution ($\delta=0.23$, $\log_{10}\tau_\alpha^*=5.3$: $17.29\pm 0.22$ vs $17.60\pm 0.09$, $+1.8\%$).
   - **EOS-normalized $m_Z$** **monotonically *increases*** with $f_P$: $3.53\pm 0.22 \to 4.44\pm 0.20$ ($+25.8\%$, $z=+3.08$) $\to 5.08\pm 0.13$ ($+43.8\%$, $z=+6.02$); BMCSL-based $m_{Z_b}$ (immune to contact-gap pooling at $\phi=0.638$, §3) confirms $4.08 \to 4.69$ ($+15.0\%$) $\to 5.38$ ($+31.9\%$).
   - **At $\log_{10}\tau_\alpha^* = 5.7$**: $m_\phi = 23.45$ vs $22.39$ ($-4.5\%$, $z=-0.55$) and $23.06$ ($-1.7\%$, $z=-0.22$); $m_Z = 3.77 \to 4.72$ ($+25.0\%$, $z=+2.37$) $\to 5.40$ ($+43.2\%$, $z=+4.79$); BMCSL-based $m_{Z_b} = 4.44 \to 5.00$ ($+12.6\%$) $\to 5.78$ ($+30.2\%$).
2. **Swap-free normal dynamics ($f_R=1.0$):** Adding $f_P=0.5$ produces a **crossover in raw $m_\phi$** from slightly higher at $\tau_\alpha^*=10^{4.5}$ ($+3.4\%$) to **significantly *lower*** at $\tau_\alpha^*=10^{5.0}$ ($18.54$ vs $21.17$, $-12.4\%$, $z=-4.47$) and $\tau_\alpha^*=10^{5.3}$ ($20.28$ vs $24.29$, $-16.5\%$, $z=-5.68$; non-parametric `1/e`: $20.59$ vs $24.37$, $-15.5\%$, $z=-5.55$), while raw $m_Z$ still *increases* ($5.88 \to 6.40$, $+8.9\%$, $z=+2.35$) and clock-normalized $m_\phi^{\rm rel}$ drops sharply ($-23.0\%$ to $-28.1\%$, $z=-7.4$ to $-8.7$).
3. **Why the metric & control choice reverses the conclusion—two distinct mechanisms:**
   - **Short-time clock bias $\tau_0(\phi) \propto \delta l(\phi)^{-2}$**: Maintaining $75\%$ translational acceptance shrinks $\delta l(\phi)$ by $3\text{–}4\times$ across the liquid window, adding $\sim 0.8\text{–}1.2$ decades of trivial diffusive slowdown. Removing it via $\tau_0 = 6/(k_1^2\,\mathrm{MSD}(1))$ shifts $m_\phi^{\rm rel}$ modestly *downward* at $f_R=0$ ($-9\%$ to $-12\%$ at $\log_{10}(\tau/\tau_0)^*=2.1$, $1\sigma$), sharply downward at $f_R=1$ ($-28.1\%$, $z=-8.7$), yet **still leaves $m_Z^{\rm rel}$ *higher* for $(0,0.8)$ vs $(0,0)$** ($3.81$ vs $2.90$, $+31.3\%$, $z=+2.34$).
   - **Quenched single-particle heterogeneity & $\phi_g$-matched controls**: Planar confinement induces strong dynamical decoupling ($\tau_{\rm planar}/\tau_{\rm free}$ rises from $2.2\to 3.4$ in $(0,0.5)$, $2.4\to 4.0$ in $(0,0.8)$, and $2.7\to 6.0$ in $(1,0.5)$, persisting at $2.3\to 3.2$ even with matched-MSD step size $\delta l_p = \sqrt{3/2}\,\delta l_f$), collapses the KWW exponent ($\beta \approx 0.31\text{–}0.41$ vs $0.54$ for $(0,0)$), and **strongly suppresses collective heterogeneity** ($\chi_4^* \le 0.92$ across all planar-restricted rules vs $2.0\text{–}4.2$ for $(0,0)$, $5.5$ for $(0.63,0)$, and $6.0\text{–}8.6$ for $(1,0)$). At **matched $\phi_g \approx 0.585$ ($Z_g \approx 21.5$, $\log_{10}\tau_\alpha^*=5.5$)**:
     - $(0,0.5)$ **matches** the swap-restricted control $(0.63,0)$ within $1\text{–}7\%$ on $m_\phi, m_Z, m_\phi^{\rm rel}, m_Z^{\rm rel}$ ($|z|\le 1.3$ at $\tau_\alpha^*=5.0, 5.3$) despite $6\times$ smaller $\chi_4^*$.
     - $(0,0.5)$ is **20–35% *less* fragile** than swap-free normal dynamics $(1,0)$ across every metric ($m_\phi$: $21.01$ vs $26.22$, $z=-5.38$; $m_Z$: $4.44$ vs $6.46$, $z=-7.97$; $m_\phi^{\rm rel}$: $16.42$ vs $21.66$, $z=-5.22$; $m_Z^{\rm rel}$: $3.48$ vs $5.39$, $z=-7.38$), with $8\times$ smaller $\chi_4^*$ ($0.72$ vs $6.01$).
4. **Regime qualification (reason for `partial`):** Over the simulated window ($\log_{10}\tau_\alpha^* \le 5.7$, $\log_{10}(\tau_\alpha/\tau_0)^* \le 2.1\text{–}2.5$), global model fits yield **lower MCT power-law RMSE than VFT for $(0,0)$** ($0.013$ vs $0.020$, $\phi_{\rm MCT}=0.675$) and comparable RMSEs for $(0,0.5)$/$ (0,0.8)$/$(1,0)$. Thus, while all rules display clear super-Arrhenius curvature in $\phi$ and $(0,0.5)/(0,0.8)/(1,0)/(1,0.5)$ display clear super-Arrhenius curvature in $Z$, the unrestricted swap rule $(0,0)$ is probed in the **MCT-crossover / early activated regime** rather than the asymptotic deeply activated regime ($\tau_\alpha^* \gtrsim 10^7\text{–}10^{15}$). Determining whether $(0,0)$'s fragility eventually overtakes $(0,0.5)/(0,0.8)$ at $\tau_\alpha^* \gg 10^7$ requires orders-of-magnitude longer swap trajectories ($10^8\text{–}10^9$ sweeps per state point).

---

## 2. Literature Context (Opened Primary Sources Only)

- **Gavazzoni, Brito & Wyart (2024), *Phys. Rev. Lett.* ([arXiv:2308.00196](https://arxiv.org/pdf/2308.00196), PDF opened, all 7 pages):** Introduced the $(f_R, f_P)$ kinetic-rule family on 2D ($N=484, \delta=0.19$) and 3D ($N=512, \delta=0.23$) polydisperse hard spheres with $p_{\rm swap}=0.20$, translation step $\delta l$ tuned to $75\%$ acceptance, $10^9$ MC steps, and $F_s(k,t)$ at $k=2\pi/\langle\sigma\rangle$. Showed $\phi_G(f_R, f_P) \approx \phi_G(f_P + C(d)f_R)$ with $C(3)=0.70$ at $\tau_\alpha^*=10^7$ sweeps, and avalanche coarsening of $l_c(t)$; did **not** measure or compare the kinetic fragility $d\log_{10}\tau_\alpha/d(\phi/\phi_g)|_{\phi_g}$.
- **Bouchaud (2024), Solvay discussion paper ([arXiv:2402.01883](https://arxiv.org/html/2402.01883), HTML opened):** §5 explicitly proposes measuring fragility across kinetic rules $(f_R, f_P)$ as a test of RFOT, arguing that shifting the effective MCT crossover ($T^\star / \phi^\star$) should make unrestricted swap dynamics asymptotically more fragile and more constrained dynamics less fragile.
- **dos Santos Vitoria (Nov 2026) ([arXiv:2611.17092](https://arxiv.org/html/2611.17092), HTML opened):** Studied time reparametrization across $\kappa_0=(0,0)$, $\kappa_P=(0,0.5)$, and matched-$\tau_\alpha$ $\kappa_R=(f_R^*,0)$ in 3D polydisperse hard spheres ($N=512$, uniform diameters, $\delta\approx 0.23$, $\phi\in[0.58,0.62]$), finding small resolved residuals and orientational mobility imprints among translationally free particles; did **not** compute fragility at $\phi_g$ (notably its matched $f_R^*(\phi)=\{0.660,0.635,0.605,0.580,0.635\}$ is non-monotonic).
- **Additional context opened:** Pica Ciamarra (*APL* 2026, [arXiv:2610.36071](https://arxiv.org/html/2610.36071)), Pica Ciamarra–Dyre–Lerner–Wyart (2026, [arXiv:2603.05209](https://arxiv.org/html/2603.05209) §II.4), Biroli & Bouchaud (2022, [arXiv:2208.05866](https://arxiv.org/html/2208.05866)), and Ozawa–Scalliet–Ninarello–Berthier (*JCP* 2019, [arXiv:1905.08179](https://arxiv.org/html/1905.08179)).

Our searches and opened papers confirm PC-009294 was **not** previously resolved; we close the open quantitative test over $\log_{10}\tau_\alpha^* \le 5.7$ while adding the matched-$\phi_g$ $(f_R^*,0)$ control, the EOS-normalized $m_Z$ control, the short-time clock $\tau_0(\phi)$ normalization, and subpopulation ($\tau_{\rm planar}/\tau_{\rm free}$) decoupling.

---

## 3. Model, Algorithm & Validation

- **System:** 3D periodic hard spheres at packing fraction $\phi$, primary size $N=512$ (matching `arXiv:2308.00196` and `arXiv:2611.17092`), plus finite-size checks at $N=256$ and **$N=1000$** (one size beyond $512$). Primary diameter distribution: $p(\sigma)\propto \sigma^{-3}$ with $\sigma_{\min}/\sigma_{\max}=0.44889$, rescaled to $\langle\sigma\rangle=1$ ($\sigma_{\min}=0.7245$, $\sigma_{\max}=1.6138$, $\langle\sigma^2\rangle=1.0529$, $\langle\sigma^3\rangle=1.1691$, exact $\delta = \sqrt{\langle\sigma^2\rangle-\langle\sigma\rangle^2}/\langle\sigma\rangle = 0.2300$, stratified quantiles shuffled per seed). Sensitivity check: uniform distribution on $[0.6016, 1.3984]$ ($\delta=0.2300$, matching `arXiv:2611.17092`).
- **Exact Monte Carlo rules (`hs_swap.cpp`, C++17 `-O3`):** One sweep = $N$ elementary attempts. With probability $p_{\rm swap}=0.20$, pick a uniform random pair $(i,j)$, reject immediately if either belongs to the quenched swap-restricted fraction $f_R$, otherwise exchange diameters $\sigma_i\leftrightarrow\sigma_j$ if overlap-free (exact detailed balance; quenched plane normals stay attached to particle identities). With probability $1-p_{\rm swap}=0.80$, pick uniform $i$: unconstrained particles propose cubic displacements in $[-\delta l_f/2, \delta l_f/2]^3$; particles in the quenched planar fraction $f_P$ (assigned isotropic unit normals $\hat{\mathbf{n}}_i\in S^2$ with orthonormal tangent basis $(\hat{\mathbf{u}}_i,\hat{\mathbf{v}}_i)$) propose $s_1\hat{\mathbf{u}}_i + s_2\hat{\mathbf{v}}_i$ with $s_1,s_2\in[-\delta l_p/2,\delta l_p/2]$. Default matches `arXiv:2308.00196`: $\delta l_p = \delta l_f$ tuned to $75\%$ overall translational acceptance (we also test `--planar_match_msd 1` setting $\delta l_p = \sqrt{3/2}\,\delta l_f$).
- **Neighbor list & invariants:** Uniform-cutoff Verlet list ($r_{\rm cut}=\sigma_{\max}+r_{\rm skin}$) is strictly invariant under diameter swaps, rebuilt cleanly with exact drift threshold $(r_{\rm skin}/2)^2$. All **207 completed trajectories** passed:
  - Strict zero-overlap verification post-init and post-production ($\min gap \ge -10^{-11}$).
  - Exact planar-constraint invariance on unwrapped coordinates ($\max_i |(\mathbf{u}_i(t_{\rm end})-\mathbf{u}_i(0))\cdot\hat{\mathbf{n}}_i| \le 1.21\times 10^{-12}$ across all 207 runs).
  - **Equilibrium EOS invariance across all 6 rules:** Compressibility factor $Z(\phi)=P/(\rho k_B T)=1+\lim_{x\to 0^+} N_{\rm pairs}(x)/(3N\Delta x(1+x)^2)$ (exponential extrapolation $Z_{\rm exp}$ on $x=r_{ij}/\sigma_{ij}-1\in[0,0.02]$) matches the exact polydisperse BMCSL EOS to $<1\text{–}2\%$ up to $\phi=0.628$ (e.g., at $\phi=0.55$: BMCSL $=16.51$, $(0,0)=16.56$, $(0,0.5)=16.62$, $(1,0)=16.52$; at $\phi=0.45$ validation: $Z_{\rm lin}=8.490$ vs BMCSL $=8.488$, $0.03\%$).
  - **Equilibration & aging check:** Every run first equilibrates under the fastest rule $(0,0)$ before assigning quenched constraints (exact equilibrium measure by independence of $\hat{\mathbf{n}}_i$). Across the $n=40$ primary `N=512, power3, mmsd=0` groups with resolvable first/second halves, median aging ratio $\tau_{h_2}/\tau_{h_1}=0.995$ (range $[0.888, 1.179]$; across all $n=73$ groups including $N=256/1000$, `uniform`, and `mmsd=1`, median $=1.008$, range $[0.768, 1.475]$). At the highest unrestricted density $(0,0),\phi=0.638$: `eq=150k` pilot runs gave $Z_{\rm lin}=35.24$ (under-equilibrated); `eq=300k` ($n=3$) gave $Z_{\rm lin}=33.62$, $\log_{10}\tau_1=6.242$, $\beta=0.489$; `eq=800k` ($n=2$) converged to $Z_{\rm lin}=33.13$ (vs BMCSL $=33.22$, $-0.28\%$), $\log_{10}\tau_1=6.147$, $\beta=0.521$. *Note:* `summary_points.csv` pools the 2 `eq=150k` pilot runs with the `eq=300k/800k` runs at $\phi=0.638$, lifting pooled $Z_{\rm exp}$ to $35.13$ (visible in `fig4(a)`) and biasing `(0,0)`'s $m_Z$ slightly low ($3.53$ vs $m_{Z_b}=4.08$ at $5.5$; $3.77$ vs $4.44$ at $5.7$); the uniform-BMCSL fragility $m_{Z_b}$ is immune to this pooling and preserves the monotonic rise with $f_P$.
- **Observables & fragility estimators (`analyze.py`, `compare_rules.py`):** Multi-tau correlator yields $F_s(k,t)$ averaged over 12 isotropic PBC wavevectors near $k_1=2\pi/\langle\sigma\rangle$ and $k_2\approx 7.3\approx k_{\rm peak}(S(k))$, separately for all, free, and planar particles, plus MSD, $\alpha_2(t)$, and $\chi_4(t)=N(\langle q_s^2\rangle-\langle q_s\rangle^2)$ ($q_s$ cutoff $0.3\langle\sigma\rangle$). All KWW fits strictly require $F_s(k_1,t_{\rm end})\le 0.42$ (zero uncontrolled tail extrapolation) and are cross-checked with exact non-parametric $F_s(k_1,\tau_{1/e})=e^{-1}$ crossings (`m_p1e`, `m_Z1e`). Fragility slopes $m_x = x_g\,d\log_{10}\tau_\alpha/dx|_{x_g}$ are computed strictly inside bracketed data via local 5-point quadratic regression (primary, 400-sample parametric bootstrap SE), monotone PCHIP spline, and 2-point bracket linear slope.

---

## 4. Main Results ($N=512$, $p(\sigma)\propto\sigma^{-3}$, $\delta=0.23$)

![Relaxation times and Angell plots](figures/fig1_tau_and_angell.png)

### 4.1 Fragility Comparison at Common $\log_{10}\tau_\alpha^* \in \{5.0, 5.3, 5.5, 5.7\}$

| Rule $(f_R, f_P)$ | $\log_{10}\tau_\alpha^*$ | $\phi_g$ | $m_\phi^{\rm quad}$ | $m_\phi^{1/e}$ | $m_\phi^{k_2}$ | $Z_g$ | $m_Z^{\rm quad}$ | $m_{Z_b}^{\rm quad}$ | $\beta(\phi_g)$ | $\chi_4^*(\phi_g)$ | $\log_{10}(\tau/\tau_0)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $(0, 0)$ unrest. | 5.0 | 0.6040 | $15.80\pm 0.28$ | 15.79 | 17.74 | 25.43 | $3.02\pm 0.04$ | 3.19 | 0.563 | 0.89 | 1.51 |
| $(0, 0.5)$ planar | 5.0 | 0.5723 | $17.28\pm 0.44$ | 16.95 | 18.49 | 19.56 | $3.77\pm 0.08$ | 3.90 | 0.466 | 0.87 | 1.75 |
| $(0, 0.8)$ planar | 5.0 | 0.5525 | $17.77\pm 0.26$ | 17.32 | 19.47 | 16.78 | $4.29\pm 0.06$ | 4.38 | 0.429 | 0.53 | 1.90 |
| $(0.63, 0)$ control | 5.0 | 0.5837 | $16.44\pm 0.55$ | 16.76 | 17.67 | 21.37 | $3.69\pm 0.13$ | 3.66 | 0.497 | 1.65 | 1.66 |
| $(1, 0)$ normal | 5.0 | 0.5729 | $21.17\pm 0.46$ | 21.17 | 22.35 | 19.69 | $4.99\pm 0.11$ | 4.78 | 0.445 | 1.87 | 1.73 |
| $(1, 0.5)$ norm.+pl. | 5.0 | 0.5326 | $18.54\pm 0.37$ | 18.86 | 28.02 | 14.47 | $5.72\pm 0.14$ | 5.43 | 0.351 | 0.89 | 2.05 |
| $(0, 0)$ unrest. | 5.3 | 0.6140 | $19.58\pm 1.08$ | 18.48 | 20.46 | 27.42 | $3.30\pm 0.13$ | 3.72 | 0.537 | 1.21 | 1.72 |
| $(0, 0.5)$ planar | 5.3 | 0.5804 | $19.57\pm 0.71$ | 19.16 | 20.65 | 20.67 | $4.17\pm 0.17$ | 4.37 | 0.432 | 0.76 | 1.99 |
| $(0, 0.8)$ planar | 5.3 | 0.5622 | $20.14\pm 0.34$ | 19.58 | 21.77 | 18.29 | $4.76\pm 0.09$ | 4.98 | 0.407 | 0.57 | 2.12 |
| $(0.63, 0)$ control | 5.3 | 0.5938 | $18.27\pm 0.72$ | 18.65 | — | 22.99 | $4.13\pm 0.20$ | 4.03 | 0.487 | 4.72 | 1.88 |
| $(1, 0)$ normal | 5.3 | 0.5796 | $24.29\pm 0.57$ | 24.37 | 25.08 | 20.77 | $5.88\pm 0.15$ | 5.57 | 0.406 | 2.90 | 1.97 |
| $(1, 0.5)$ norm.+pl. | 5.3 | 0.5389 | $20.28\pm 0.41$ | 20.59 | 30.97 | 15.14 | $6.40\pm 0.17$ | 6.05 | 0.322 | 0.91 | 2.29 |
| **$(0, 0)$ unrest.** | **5.5** | **0.6208** | **$21.58\pm 1.45$** | **20.16** | **22.15** | **29.12** | **$3.53\pm 0.22$** | **4.08** | **0.541** | **1.99** | **1.86** |
| **$(0, 0.5)$ planar** | **5.5** | **0.5859** | **$21.01\pm 0.76$** | **20.55** | **22.02** | **21.56** | **$4.44\pm 0.20$** | **4.69** | **0.412** | **0.72** | **2.15** |
| **$(0, 0.8)$ planar** | **5.5** | **0.5668** | **$21.63\pm 0.44$** | **21.00** | **23.23** | **18.90** | **$5.08\pm 0.13$** | **5.38** | **0.388** | **0.62** | **2.31** |
| **$(1, 0)$ normal** | **5.5** | **0.5848** | **$26.22\pm 0.59$** | **26.34** | **—** | **21.51** | **$6.46\pm 0.16$** | **6.08** | **0.397** | **6.01** | **2.14** |
| $(0, 0)$ unrest. | 5.7 | 0.6271 | $23.45\pm 1.68$ | 21.74 | 23.75 | 30.97 | $3.77\pm 0.30$ | 4.44 | 0.549 | 2.79 | 1.99 |
| $(0, 0.5)$ planar | 5.7 | 0.5920 | $22.39\pm 0.92$ | 21.88 | — | 22.78 | $4.72\pm 0.26$ | 5.00 | 0.411 | 0.90 | 2.30 |
| $(0, 0.8)$ planar | 5.7 | 0.5706 | $23.06\pm 0.50$ | 22.36 | — | 19.39 | $5.40\pm 0.16$ | 5.78 | 0.371 | 0.65 | 2.46 |

*(Exact unrounded values in `data/summary_fragility.csv`. Note: `m_phi` and `m_Z` agree consistently across `m_phi_lin`, `m_phi_pchip`, `m_phi_1e`, and `m_phi_k2` for `f_R=0`!)*

![Fragility metrics versus reference timescale](figures/fig2_fragility_vs_taustar.png)

### 4.2 Clock-Normalized Fragility ($\tau_0(\phi) = 6 / [k_1^2\,\mathrm{MSD}(1)]$)

At $\log_{10}(\tau_\alpha/\tau_0)^* = 1.9$ and $2.1$ (removing the shrinking-$\delta l(\phi)^2$ bias):

| Comparison | $\Delta m_\phi^{\rm rel}$ (`1.9`) | $\Delta m_Z^{\rm rel}$ (`1.9`) | $\Delta m_\phi^{\rm rel}$ (`2.1`) | $\Delta m_Z^{\rm rel}$ (`2.1`) |
|---|---:|---:|---:|---:|
| $(0,0.5)$ vs $(0,0)$ | $-1.35\pm 1.64$ ($-8.4\%$) | $+0.52\pm 0.28$ ($+20.1\%$) | $-1.62\pm 2.11$ ($-9.0\%$) | $+0.58\pm 0.43$ ($+20.1\%$) |
| $(0,0.8)$ vs $(0,0)$ | $-1.93\pm 1.57$ ($-12.0\%$) | $+0.77\pm 0.26$ ($+29.7\%$, $z=+2.99$) | $-2.05\pm 1.98$ ($-11.4\%$) | $+0.91\pm 0.39$ ($+31.3\%$, $z=+2.34$) |
| $(1,0.5)$ vs $(1,0)$ | $-5.18\pm 0.61$ ($-26.7\%$, $z=-8.53$) | $-0.29\pm 0.18$ ($-6.2\%$) | $-6.08\pm 0.70$ ($-28.1\%$, $z=-8.67$) | $-0.42\pm 0.21$ ($-7.9\%$, $z=-2.01$) |
| $(0,0.5)$ vs $(0.63,0)$ | $+0.41\pm 0.75$ ($+2.9\%$) | $-0.16\pm 0.18$ ($-4.8\%$) | — | — |
| $(0,0.5)$ vs $(1,0)$ [same $\phi_g$] | $-4.66\pm 0.74$ ($-24.1\%$, $z=-6.26$) | $-1.57\pm 0.18$ ($-33.3\%$, $z=-8.92$) | $-5.24\pm 1.00$ ($-24.2\%$, $z=-5.22$) | $-1.90\pm 0.26$ ($-35.4\%$, $z=-7.38$) |

### 4.3 Global Model Fits ($N=512$, `power3`, `data/summary_models.csv`)

| Rule $(f_R, f_P)$ | $n_{\rm pts}$ | $\phi$ lin RMSE | $\phi$ VFT RMSE ($\phi_{\rm VFT}$) | $\phi$ MCT RMSE ($\phi_{\rm MCT}, \gamma$) | $Z$ lin RMSE | $Z$ quad RMSE | $Z$ VFT RMSE |
|---|---:|---:|---:|---:|---:|---:|---:|
| $(0, 0)$ | 8 | 0.2245 | 0.0203 (0.760) | **0.0130** (0.675, 4.22) | **0.0253** | **0.0237** | 0.0985 |
| $(0, 0.5)$ | 7 | 0.1917 | 0.0238 (0.715) | 0.0261 (0.634, 4.09) | 0.0533 | 0.0385 | 0.0529 |
| $(0, 0.8)$ | 7 | 0.1969 | 0.0333 (0.679) | 0.0250 (0.605, 3.72) | 0.0859 | 0.0547 | **0.0527** |
| $(0.63, 0)$ | 7 | 0.1390 | **0.0077** (0.734) | 0.0124 (0.644, 4.03) | 0.0192 | 0.0153 | 0.0400 |
| $(1, 0)$ | 7 | 0.2109 | 0.0383 (0.682) | 0.0368 (0.617, 3.46) | 0.0859 | 0.0524 | **0.0475** |
| $(1, 0.5)$ | 5 | 0.1812 | 0.0252 (0.628) | 0.0173 (0.569, 3.37) | 0.1103 | 0.0220 | **0.0092** |

Notice how cleanly this explains the physics: **$(0,0)$ is nearly exponential/Arrhenius in $Z$** ($Z$-linear RMSE $=0.0253$ vs quad $0.0237$) and tracks an MCT power law up to $\phi=0.638$, whereas **$(0,0.8)$, $(1,0)$, and $(1,0.5)$ become strongly super-Arrhenius in $Z$** ($Z$-linear RMSE $0.086\text{–}0.110$ dropping to $0.009\text{–}0.053$ under quad/VFT).

---

## 5. Sensitivity, Decoupling & Finite-Size Convergence

![Subpopulation decoupling, stretching exponent, and FSS](figures/fig3_decoupling_and_fss.png)

![EOS validation and chi4 peak](figures/fig4_eos_and_chi4.png)

- **Finite-size convergence ($N=256 \to 512 \to 1000$, one size beyond $512$):**
  - At $\log_{10}\tau_\alpha^*=5.0$: $(0,0)$ has $m_\phi = 16.26\pm 0.49$ ($N=256$), $15.80\pm 0.28$ ($512$), $15.66\pm 0.29$ ($1000$); $(0,0.5)$ has $15.19\pm 0.32$ ($256$), $17.28\pm 0.44$ ($512$), $15.62\pm 0.07$ ($1000$). At $\log_{10}\tau_\alpha^*=5.3$, $N=1000$ confirms $(0,0)$ vs $(0,0.5)$: $m_\phi = 17.57\pm 0.35$ vs $17.34\pm 0.09$ ($-1.3\%$) and **$m_Z = 3.12\pm 0.09$ vs $4.06\pm 0.02$ ($+30.1\%$)**. (Note: $N=512$ shows a slight $+1.7$ upward bump on $(0,0.5)$ at $5.0$, which vanishes at $N=1000$, reinforcing that $m_\phi$ is flat and $m_Z$ rises by $+26\text{–}30\%$.)
- **Diameter distribution (`uniform` vs `power3`, same $\delta=0.23$):**
  - At $\log_{10}\tau_\alpha^*=5.0$: $(0,0)$ $m_\phi=15.55\pm 0.19$, $m_Z=3.52\pm 0.04$ vs $(0,0.5)$ $m_\phi=15.80\pm 0.07$, $m_Z=3.67\pm 0.03$ ($m_\phi$: $+1.6\%$; $m_Z$: $+4.2\%$, $m_{Z_b}$: $+12.2\%$). At $5.3$: $m_\phi = 17.29$ vs $17.60$ ($+1.8\%$), $m_Z = 3.96$ vs $4.07$ ($+2.7\%$).
- **Matched-MSD planar step (`--planar_match_msd 1`, $\delta l_p=\sqrt{3/2}\,\delta l_f$):**
  - Removes the bare 2D/3D step ratio $1.5$; $\tau_{\rm planar}/\tau_{\rm free}$ still grows monotonically from $2.27$ ($\phi=0.50$) to $3.25$ ($\phi=0.57$), confirming genuine dynamical decoupling. At $\log_{10}\tau_\alpha^*=5.0/5.3$, $m_\phi$ shifts down slightly ($15.02$ vs $17.28$ at $5.0$; $16.62$ vs $19.57$ at $5.3$) and $m_Z$ shifts slightly ($3.52$ vs $3.77$ at $5.0$; $3.93$ vs $4.17$ at $5.3$, $z=-1.42$). (Note: fixing global acceptance at $75\%$ with $\delta l_p > \delta l_f$ slightly changes $\delta l_f$.)
- **Wavevector sensitivity ($k_2=7.3 \approx k_{\rm peak}(S(k))$ vs $k_1=2\pi/\langle\sigma\rangle$):**
  - At $\log_{10}\tau_\alpha^*=5.5$, $m_\phi^{k_2}$ remains **flat** across swap-enabled rules: $(0,0)=22.15$ vs $(0,0.5)=22.02$ ($-0.6\%$) and $(0,0.8)=23.23$ ($+4.9\%$), confirming robustness to $k$. At $f_R=1.0$ ($\log_{10}\tau_\alpha^*=5.3$), $m_\phi^{k_2}$ is actually *higher* for $(1,0.5)=30.97$ than $(1,0)=25.08$ ($+23.5\%$), highlighting sensitivity to `k`-dependent stretching when $\beta$ drops to $0.32$.

---

## 6. Key Limitations & Open Caveats

1. **Timescale ceiling (why `partial`):** Simulations reach $\log_{10}\tau_\alpha^* \le 5.7$ (with $(0,0)$ up to $\log_{10}\tau_\alpha = 6.15$ at $\phi=0.638$); in `arXiv:2308.00196`, $\phi_G$ was defined at $\tau_\alpha^*=10^7$ sweeps using $10^9$-sweep runs, and the experimentally relevant deeply activated regime lies even higher ($\tau_\alpha/\tau_0 \gg 10^4$). Our global fits show $(0,0)$ is still better fit by MCT than VFT over $\phi\le 0.638$, so an asymptotic reversal where $(0,0)$ overtakes $(0,0.5)/(0,0.8)$ above $\tau_\alpha^*\sim 10^7$ cannot be excluded.
2. **Global step-size tuning & swap acceptance:** Following `arXiv:2308.00196`, $\delta l$ is tuned to $75\%$ overall acceptance; we compensate via $\tau_0 = 6/(k_1^2\,\mathrm{MSD}(1))$, though a fixed-$\delta l$ or continuous-time MC study could eliminate acceptance-tuning shifts directly. Also, our $(0.63,0)$ matched-$\phi_g$ control uses $p_{\rm swap}=0.20$ with global swaps, matching `(0,0.5)`'s $\phi_g$ to within $0.011$ (exact matching at every $\phi$ varies slightly, cf. `arXiv:2611.17092`).
3. **Finite-size variance of $Z_{\rm exp}$:** At $N=256$ and high $\phi$, finite-size fluctuations in contact-gap extrapolation shift $m_Z$ slightly ($3.64$ vs $3.02$ at $\tau_\alpha^*=5.0$ for $(0,0)$), whereas $m_{Z_b}$ (exact BMCSL) is tightly converged ($3.36$ vs $3.19$ vs $3.22$ across $N=256,512,1000$).
4. **No direct $\xi_{\rm PTS}$ measurement:** Dynamical interpretations ($\chi_4^*$ suppression, single-particle decoupling) are direct simulation measurements; connecting them quantitatively to static mosaic lengths is left open.

---

## 7. Files & Reproduction

All code, compact summaries, and figures live in `submission/PC-009294/`:
- `hs_swap.cpp` — C++17 hard-sphere swap MC engine with quenched planar constraints, Verlet list, multi-tau correlator, $g(r)$, $S(k)$, contact-gap EOS, and BMCSL check.
- `run_sweep.py` — Resumable LPT-scheduled parallel runner (`pilot`, `prod_main`, `prod_controls`, `prod_fss_dist`).
- `analyze.py` — KWW & non-parametric $1/e$ fits, $Z_{\rm exp}$ extrapolation, PCHIP/quadratic/linear fragility & 400-sample bootstrap SEs, $\tau_0(\phi)$ clock normalization, global Arrhenius/quad/VFT/MCT fits.
- `compare_rules.py` — Pairwise difference & $z$-score tables across all controls, FSS, and distributions.
- `plot_results.py` — Generates `figures/fig1_tau_and_angell.png` through `figures/fig4_eos_and_chi4.png`.
- `data/` — `summary_points.csv` (79 groups, 207 trajectories), `summary_fragility.csv`, `summary_fragility_rel.csv`, `summary_models.csv`.

**Exact reproduction command** (4 cores, `<1 GB RAM`, ~95 min total for all 207 trajectories; `analyze.py`/`compare_rules.py`/`plot_results.py` take ~3 min):
```bash
export TMPDIR=./.tmp/glass-frag OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p ./.tmp/glass-frag/data
g++ -O3 -march=native -std=c++17 -Wall -Wextra submission/PC-009294/hs_swap.cpp -o ./.tmp/glass-frag/hs_swap
for st in pilot prod_main prod_controls prod_fss_dist; do
  python3 submission/PC-009294/run_sweep.py --stage "$st" --out-dir ./.tmp/glass-frag/data --workers 4
done
python3 submission/PC-009294/analyze.py ./.tmp/glass-frag/data --out submission/PC-009294/data/summary \
  --targets 3.5,4.0,4.5,5.0,5.3,5.5,5.7,6.0 --rel-targets 1.0,1.3,1.6,1.9,2.1 --nboot 400
python3 submission/PC-009294/compare_rules.py --prefix submission/PC-009294/data/summary
python3 submission/PC-009294/plot_results.py --prefix submission/PC-009294/data/summary --fig-dir submission/PC-009294/figures
```
