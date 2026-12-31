# PC-002272: Joint Accretion, Halo Assembly, and Clustering Corrections to Merger-Rate Bounds on Extended PBH Populations

## Executive Summary

We construct and converge a self-consistent, continuous-redshift coupled population calculation for an initial log-normal **number** distribution of primordial black holes (PBHs), $p_{N,i}(m_i; M_{c,N}, \sigma)$ with initial dark-matter mass fraction $f_i$, evolved from recombination ($z_{\rm rec}=1100$) to $z=0$ in Planck 2018 flat $\Lambda$CDM ($\Omega_m=0.315$, $\Omega_\Lambda=0.685$, $\Omega_b=0.0493$, $h=0.674$, $\sigma_8=0.811$, $n_s=0.965$, maximum baryonic fraction increment $F_{b,\max}=\Omega_b/\Omega_c=0.1855$). The solver couples baryonic mass growth, compound-Poisson-boosted Sheth–Tormen halo assembly (bracketing **both** evolved `f^1_evol` and initial `f^1_init` Poisson seeding), cohort-resolved mass memory (2nd-order geometric-midpoint freezing in $\ln m$ and $\ln(1+z)$), cosmic baryon depletion, channel-exact binary orbital hardening ($e2$: $r^{3p/37}$, $e3$: $r^{p/7}$), the exact early three-body mass-composition factor $\bar{\mathcal{F}}(m_1, m_2)$ of Eqs. (75) and (80) in `arXiv:2404.08416` (lightest black hole ejected, removing all ad-hoc low-mass floors), evolving disruption $S_1(t_{\rm eq})S_2(t,f_z)$, collapsed-cohort-only late halo 2/3-body captures, and mass-ratio-modulated initial spatial clustering (Poisson $\xi_0=0$ vs. Dizon 2025 $q^{-6/5}$ scaling) against a scalar-calibrated LVK O1–O4a selection proxy (`LIGO-T2000012` ASDs, Ajith et al. 2008 IMR waveform, Finn & Chernoff 1993 projection CDF, $c_{\rm cal}=0.7994$, public 86-event GWTC-4.0 catalog).

To isolate the true effect of coupling on a strictly like-for-like basis, we perform a three-way ablation across three accretion regimes:

- **Model A (Fixed masses):** Zero baryonic accretion; halo assembly tracked for late channels.
- **Model B (`B_matched`, like-for-like separable):** Uncoupled accretion up to a fixed cutoff ($z_{\rm cut}=7$ matching $z_{\rm reion}$ for pure coupling isolation, and $z_{\rm cut}=10$ matching Konovalov & Postnov 2026) with the **same cosmic-baryon budget** and the **same accretion-driven binary hardening** as Model C, but instantaneous virialization at $z_{\rm cut}$ with no continuous cohort freezing or Poisson halo-assembly feedback during accretion. (The legacy unbudgeted, unhardened $z_{\rm cut}=10$ variant `B_raw`, which ends with unphysical $f_{\rm PBH}(0)>1$ at 18/20 Eddington-capped BHL points, is retained solely as a diagnostic.)
- **Model C (Jointly coupled):** Continuous redshift coupling of accretion, baryon depletion, Sheth–Tormen + PBH compound-Poisson white-noise halo assembly, cohort-resolved mass reshaping, channel-exact orbital hardening (Jeans-like constant specific AM $a\propto r^{-1}, p=7$ vs. zero-AM $a\propto r^{-3}, p=15$), global disruption $S_2(t,f_z)$, and collapsed-cohort-only late halo captures.

**Headline quantitative findings (with exact $\bar{\mathcal{F}}(m_1, m_2)$ and exact cutoff step-clipping; baryon-viable 95% CL bounds clearly separated from extreme-accretion model sensitivity contours):**

1. **Baryon-viable 95% CL bounds — Park–Ricotti (`PR_23`) radiative feedback:** At $(M_{c,N}=20\,M_\odot,\sigma=0.6,f_i=10^{-4})$, fractional mass growth is $\Delta M/M=3.410\times 10^{-5}$ ($c_{s,\rm in}=5$ km/s), $7.114\times 10^{-6}$ ($10$ km/s), $3.928\times 10^{-7}$ ($23$ km/s), $2.650\times 10^{-8}$ ($40$ km/s), and $2.205\times 10^{-9}$ ($c_{s,\rm in}=25c_s$). Across all 20 `PR_23` grid points in $M_{c,N}\in[1,100]\,M_\odot$, $\sigma\in[0,1.5]$, baryon consumption is $<2.5\times 10^{-7}$ of $F_{b,\max}$ ($<10^{-8}$ for $\sigma\le 1.0$) and the 95% CL upper bound is unchanged from fixed-mass Model A ($f_{i,\max}^{(C)}/f_{i,\max}^{(A)}=1.000$; $\Delta N_{\rm exp}/N_{\rm exp}\le 5.94\times 10^{-5}$ even at $c_{s,\rm in}=5$ km/s).
2. **Baryon-viable 95% CL GW merger-rate bounds — Sub-Eddington / outflow-regulated BHL (`BHL_edd01`, $\lambda_{\rm Edd}=0.1$, $z_{\rm reion}=7$):** Across all 20 grid points, coupled `BHL_edd01` consumes only **`0.06%–1.87%`** of cosmic baryons (leaving **`98.1%–99.94%`** of cosmic baryons intact, and maintaining depletion-consistent late rates $\mathcal{R}_{L3}t_0/n_{\rm PBH}=9.3\times 10^{-17}\ll 1$; subject to independent CMB/21-cm radiative-efficiency assumptions). Mass growth (`3.61–5.06×`) shifts the 95% CL bound strongly relative to fixed-mass Model A (`prod` vs `fine` $N_{\rm exp}$ convergence **`0.263%`**):
   - **Vs. Model A (`f^1_evol`, Jeans):** Tightens at low and intermediate mass (`0.087×` at `(1,0)`, `0.070×` at `(1,1.0)`, `0.209×` at `(10,0.6)`, `0.765×` at `(30,0.6)`), crosses near $30\,M_\odot$ (`1.019×` at `(30,1.0)`), and relaxes at high mass (`4.331×` at `(100,0)`, `3.427×` at `(100,0.6)`, `1.746×` at `(100,1.5)`). Zero-AM hardening spans `0.040–3.285×`; conservative `f^1_init` gives nearly identical bounds (`0.070–4.815×`).
   - **Pure coupling isolation vs. like-for-like `B_matched(z7)`:** Continuous halo cohort freezing acts as a brake on accretion from both sides of the LVK sensitivity peak — coupled Model C is **weaker than separable at 12 of 20 points** (all $M_{c,N}\le 10\,M_\odot$, `1.004–1.101×`, peak at `(1,0)`) and **tighter at 8 of 20 points** (all $M_{c,N}\ge 30\,M_\odot$, `0.095–0.990×`, rescuing in-band binaries at `(100,0)` by $10.5\times$ where separable `B_matched(z7)` pushes the entire monochromatic population above the LVK horizon). Against `B_matched(z10)`, `C_J/B_m10` spans `0.387–2.052` (tighter at 12/20, weaker at 8/20).
3. **Extreme-accretion model sensitivity study (NOT 95% CL cosmological constraints) — Uninhibited Eddington-capped BHL (`BHL_edd1`, $\lambda_{\rm Edd}=1$, $z_{\rm reion}=7$):** Because **19 of 20** coupled `BHL_edd1` histories exhaust **`100.0%`** of cosmic baryons (and `57.3%` at `(1,0)`), these $N_{\rm exp}=3$ detection-threshold contours ($f_{i,3}$) represent an **extreme model sensitivity study**, not viable cosmological constraints on $f$. Including exact $\bar{\mathcal{F}}(m_1, m_2)$ (`prod` vs `fine` $N_{\rm exp}$ convergence **`1.458%`**) substantially alters extended-mass sensitivity relative to the earlier $\bar{\mathcal{F}}=1$ floor proxy:
   - **Vs. Model A (`f^1_evol`, Jeans):** $f_{i,3}^{(C)}/f_{i,\max}^{(A)}$ spans **`0.014`** at `(1,0)` to **`31.69`** at `(100,0)` (monochromatic points unchanged since $\bar{\mathcal{F}}=1$ identically for $\sigma=0$), while extended-mass ratios rise substantially: **`1.922`** at `(10,0.6)` (vs. `0.908` previously), **`8.879`** at `(30,0.6)`, **`9.576`** at `(30,1.0)` (vs. `3.69`), and **`15.77`** at `(100,1.0)`. Under conservative `f^1_init`: `0.045` at `(1,0)` to `66.75` at `(100,0)`. Zero-AM hardening (`f^1_evol`): `0.0027` at `(1,0)` to `24.31` at `(100,0)`.
   - **Exact $\bar{\mathcal{F}}(m_1,m_2)$ eliminates the artificial low-mass `e3` dominance:** For equal-mass pairs at $\sigma=0.6$, exact $\bar{\mathcal{F}}$ equals `0.01400` at $M/(2\langle m\rangle)=0.5$, `0.9517` at `1.0`, and `125.59` at `3.0` (narrow-width $\mathbb{E}[\bar{\mathcal{F}}]=1.0011$ at $\sigma=0.01$). Consequently, the `e3` share of $N_{\rm exp}$ for $M_{c,N}\ge 10\,M_\odot, \sigma\ge 0.6$ drops from `88–92%` down to **`15.4%–28.3%`** (`15.4%–58.7%` across all 20 points, highest at monochromatic $\sigma=0$; only `0.38%–2.78%` in `BHL_edd01` and `0.19%–1.48%` in `PR_23`).
   - **Like-for-like separable comparison (retracting the `'19 of 20 tighter'` claim):** Giving separable Model B the same cosmic-baryon budget (eliminating the unphysical $f_{z=0}>1$ violation at 18/20 legacy `B_raw` points) and the same accretion-driven binary hardening yields a sign-flipping comparison: against **`B_matched(z10)`**, coupled `C_J` is **weaker at 4 of 20 points** — all four $M_{c,N}=1\,M_\odot$ points (`3.305` at `(1,0)`, `4.958` at `(1,0.6)`, `1.378` at `(1,1.0)`, `1.503` at `(1,1.5)`) — and tighter at `16/20` (`0.081–0.881`; `f^1_init`: also weaker at all 4/20 $M_{c,N}=1\,M_\odot$ points, `1.016–10.71`, and tighter at `16/20`, `0.228–0.989`). Against same-cutoff **`B_matched(z7)`**, `C_J` is weaker at `2/20` points (`f^1_evol`: `(1,1.0)` `1.378`, `(1,1.5)` `1.503`; `(1,0.6)` is `0.997`) and `3/20` points under `f^1_init` (`1.016–1.040`), while tighter at `18/20` (`0.081–0.997`, `f^1_evol`) or `17/20` (`0.228–0.989`, `f^1_init`).
4. **Initial clustering ($\xi_0=1$) & GWTC-4.0 ultra-conservative bounds:** With Dizon (2025) $G(q)=(1+\xi_0)q^{-6/5}$, $\xi_0=1$ boosts $\mathcal{R}_{e2}$ by $2.572\times$ at $(10,1.2,f_i=10^{-2})$ and shifts coupled `f_C` by `-30.21%` to `+67.28%` in `PR_23` (within `±2.4%` for $M_{c,N}\ge 10\,M_\odot, \sigma\ge 0.6$), `-1.13%` to `+8.23%` in baryon-viable `BHL_edd01`, and `-0.11%` to `+9.41%` in extreme `BHL_edd1`. Treating all 86 public GWTC-4.0 events as potential PBHs ($N_{95}=102.9$) relaxes `PR_23` 95% CL bounds by `6.55–8.85×` (`1.07e-4 -> 7.32e-4` at `(30,0.6)`) and baryon-viable `BHL_edd01` bounds by `6.16–6.41×` (`8.17e-5 -> 5.08e-4` at `(30,0.6)`, still consuming only `0.37%–1.61%` of cosmic baryons).

![Joint accretion, coupling isolation, bounds, and mass reshaping](figures/coupled_ablation_and_Rz.png)

*Figure 1: (a) Coupled vs. fixed-mass shift $f_i^{(C)}/f_i^{(A)}$ (`f^1_evol`, exact $\bar{\mathcal{F}}$, $\xi_0=0$) contrasting baryon-viable 95% CL bounds (`PR-23`, sub-Eddington `BHL λ_Edd=0.1`) with the baryon-exhausted extreme sensitivity contour (`BHL λ_Edd=1`). (b) Pure coupling isolation $f_i^{(C)}/f_i^{(B_{\rm match})}$ at matched cosmic-baryon budget and matched Jeans hardening, illustrating the sign flip between low initial mass (coupling weakens $f_i$) and high initial mass (coupling tightens $f_i$). (c) Baryon-viable O1–O4a 95% CL bounds at $\sigma=0.6,\xi_0=0$ alongside `2605.15749` O4a, GWTC-4.0 ultra-conservative ($N_{95}=102.9$), and the clearly separated extreme-BHL sensitivity contours. (d) Smooth cohort-resolved $z=0$ mass reshaping $dF/d\ln m$ (`n_m=121` display pass) at $(M_{c,N}=20\,M_\odot,\sigma=0.6,f_i=10^{-4})$.*

![Channel-resolved R(z) and exact F_bar(m,m) audit](figures/Fbar_and_Rz_channels.png)

*Figure 2: (a) Channel-resolved $\mathcal{R}(z)$ at $(20\,M_\odot,0.6,10^{-4})$ showing early (`e2+e3`) and collapsed-cohort-only late (`l2+l3`) channels (for baryon-viable `BHL λ_Edd=0.1`, late `l2+l3` sits at $\sim 10^{-8}\text{–}10^{-13}\,\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}$, well below the plotted floor). (b) Exact three-body mass-composition factor $\bar{\mathcal{F}}(m,m)$ from Eqs. (75) and (80) of `arXiv:2404.08416` (lightest BH ejected) across $\sigma\in\{0.3,0.6,1.0,1.5\}$, contrasted against the discontinued $P(m_3<m)$ proxy and $\bar{\mathcal{F}}=1$.*

---

## 1. Source Verification & Equation Audit

Every cited equation was checked directly against primary arXiv sources:

1. **Raidal, Vaskonen & Veermäe (`arXiv:2404.08416`, 2024/2025), Eqs. (75), (80), (81) & Andrés-Carcasona et al. (`arXiv:2605.15749v2`, 15 Jul 2026), Eqs. (11)–(12):**
   - Eq. (11) of `2605.15749`: $\psi(m)\equiv \rho_{\rm PBH}^{-1} d\rho_{\rm PBH}/d\ln m$, so $[\psi(m_1)\psi(m_2)/(m_1 m_2)]dm_1 dm_2 = \psi(m_1)\psi(m_2)d\ln m_1 d\ln m_2$ ($\psi_w = w_N(1)w_N(2)\,m_1 m_2/\langle m\rangle_{N,i}^2$).
   - Eq. (12) of `2605.15749` (from Eq. 81 of `2404.08416`): early 3-body prefactor $7.9\times 10^4\,\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}$ with $\gamma=1$, $\mathcal{K}=4$, $\gamma/(28/9-\gamma)=9/19$ (effective `1.497e5`), exponent $179/259 - 2122/333 = -5.6813$ on $M/(2\langle m\rangle)$, $144/259+47/37$ on $f_{\rm PBH}$, $-27/37$ on $\langle m\rangle$, $-10/7$ on $4\eta$, and $-6/7$ on $t/t_0$, multiplied by the exact mass-composition factor $\bar{\mathcal{F}}(m_1, m_2)$ defined in Eqs. (75) and (80) of `2404.08416`:
     $$\mathcal{F}(m_1,m_2,m_3) = m_1^{5/3} m_2^{5/3} m_3^{7/9}\left(\frac{m_1+m_2}{2}\right)^{4/9}\left(\frac{m_1+m_2+m_3}{3}\right)^{2/9}\langle m\rangle^{-43/9},$$
     $$\bar{\mathcal{F}}(m_1,m_2) = \int_0^{\min(m_1,m_2)} \frac{\mathrm{d}n(m)}{n}\Big[\mathcal{F}(m,m_1,m_2) + \mathcal{F}(m,m_2,m_1) + \mathcal{F}(m_1,m_2,m)\Big]$$
     in the lightest-black-hole-ejected limit ($\lambda\to\infty$), symmetrized in surviving binary masses $(m_1, m_2)$ (exact under symmetric pair integration and identically $1$ in the monochromatic limit $\sigma\to 0$). Because $\mathcal{F}$ is homogeneous of degree $43/9$ in $(m_1,m_2,m_3)$ and the integration range restricts $m<\min(m_1,m_2)$, the product $(M/(2\langle m\rangle))^{-5.6813}\bar{\mathcal{F}}(m_1,m_2)\psi(m_1)\psi(m_2)$ vanishes super-exponentially as $m_1,m_2\to 0$; no low-mass floor or mass-ratio cutoff is needed.
2. **Carr, Iovino, Perna, Vaskonen & Veermäe (`arXiv:2601.06024v2`, 1 Apr 2026), Eq. (33):** Prints $f_{\rm PBH}^{-21/37} \psi(m_1)\psi(m_2)/(m_1 m_2)$, equivalent to `2605.15749` Eq. (11) when $\int \psi\,d\ln m = f_{\rm PBH}$. We normalize $\int\psi\,d\ln m = 1$ and write $f^{53/37}$ explicitly.
3. **Konovalov & Postnov (`arXiv:2607.06737v2`, 16 Nov 2026), Eqs. (1)–(13), (19)–(21), (34):** Dolgov–Silk Eq. (13); PR $c_s^{\rm in}=25c_s$ (Sec. 2.3); late 2-body Eq. (19) ($\delta_{\rm eff}=10^5$); late 3-body Eqs. (20)–(21) ($\delta_{\rm eff}=10^7$, $\kappa_{\min}=5$, $\gamma_a=2$, $\sigma_v=1$ km/s).
4. **Dizon (`arXiv:2506.06648v4`, 2025/2026), Eqs. (11), (19), (21)–(22), Fig. 1:** Adopts the Fig. 1 scaling $G(q)=(1+\xi_0)q^{-6/5}$ avoiding the equal-mass $q=1$ endpoint pole of Eq. (11).
5. **Accretion & feedback context:** `arXiv:2403.18895v1` (Agius et al., Mar 2024), `arXiv:2510.14877v2` (Agius et al., Feb 2026), `arXiv:2610.28723v1` (Carr et al., Oct 2026), `arXiv:2412.11921v1` (Jangra, Dec 2024), and sub-Eddington / outflow-regulated BHL suppression (Bosch-Ramon & Bellomo 2020; De Luca et al. 2020; Piga et al. 2022).

---

## 2. Physical Model & Numerical Method

Implementation: [pbh_coupled_solver.py](pbh_coupled_solver.py) and [control_z10_and_decomp.py](control_z10_and_decomp.py), fully self-contained using bundled data in [data/](data/).

- **Background IGM & Accretion:** Smooth RecFast/ROM08 $T_{\rm gas}(z)=2.7255(1+z)/(1+137/(1+z))$ (floor $0.01 T_{\rm CMB}$) and $x_e(z)$ paired with streaming rms $v_{\rm rel}=30\min((1+z)/1000,1)$ km/s (`n_v=24` 3D Maxwellian quadrature). BHL (with field DM mini-halo dress $M_{\rm eff}/M=1+(1-f)3(1000/(1+z))$) and PR rates (with $r_B(c_{s,\rm in})$-enclosed halo mass) use **exact exponential RK2 in $\ln m$** with **exact cutoff step-clipping** at $z_{\rm stop}\in\{z_{\rm reion}, z_{\rm cut}\}$ (eliminating discrete-grid overshoot of the accretion cutoff). We evaluate three regimes: `PR_23` ($c_{s,\rm in}=23$ km/s), baryon-viable sub-Eddington `BHL_edd01` ($\lambda_{\rm Edd}=0.1$, modeling outflow/duty-cycle regulation), and extreme Eddington-capped `BHL_edd1` ($\lambda_{\rm Edd}=1.0$; plus 6-point `BHL_edd10` check).
- **Compound-Poisson halo assembly & cohort memory:** Eisenstein–Hu (1998) zero-baryon transfer ($\sigma_8=0.811$) plus exact compound-Poisson PBH white-noise variance:
  $$\sigma_{\rm iso}^2(M_h, z) = f_{\rm PBH}\left(\frac{\Omega_c}{\Omega_m}\right)\frac{\langle m^2\rangle_N/\langle m\rangle_N}{M_h}\,D_{\rm iso}^2(z), \qquad D_{\rm iso}(z) = 1 + \frac{3}{2}\frac{1+z_{\rm eq}}{1+z},$$
  bracketing **both** `f^1_evol` $(f_{\rm curr}, m_{\rm curr})$ and `f^1_init` $(f_i, m_i)$. Sheth–Tormen (1999) HMF is integrated with trapezoid weights in $\ln M_h$ (`n_Mh=80`). Newly collapsed fractions $\Delta F_k$ freeze at 2nd-order geometric-midpoint mass and redshift, conserving PBH number to $\le 2.2\times 10^{-16}$.
- **Like-for-like separable baseline (`Model B_matched`):** Enforces the exact same cosmic-baryon depletion $\rho_{\rm gas}(z)=\max(1-(f-f_i)/F_{b,\max},0)$, the exact same per-step baryon-budget cap, and the exact same channel-exact binary orbital hardening ($e2$: $r^{3p/37}$, $e3$: $r^{p/7}$) as Model C, differing **only** in the absence of continuous cohort-resolved halo freezing and Poisson halo-assembly feedback during accretion (evaluated at both $z_{\rm cut}=7$ and $z_{\rm cut}=10$).
- **Exact $\bar{\mathcal{F}}(m_1, m_2)$ quadrature:** Evaluated via 64-point Gauss–Legendre quadrature over $u=\ln(m/M_{c,N})\in[-10\sigma,\min(u_1,u_2)]$, exploiting exact scale invariance in $M_{c,N}$. Late halo captures (`L2`, `L3`) are strictly gated to collapsed cohorts (`cohorts_z >= z`) using halo-internal $\delta_{\rm eff}$ (without double-counting $F_{\rm prev}$) and cohort-local $f_c=\min(f_i\langle m\rangle_c/\langle m\rangle_i,1)$.
- **Selection function & GWTC-4.0:** Official `LIGO-T2000012` ASDs ([data/psd/](data/psd/)), Ajith et al. (2008) non-spinning IMR, Finn & Chernoff (1993) CDF (`200k` MC, seed `42`), exact bilinear VT lookup (verified to `1.57e-14` relative precision vs. `RegularGridInterpolator`), $T_{\rm O3,eff}=0.90$ yr, $T_{\rm O4a}=0.3463$ yr, SNR threshold `8.0`, scalar **$c_{\rm cal}=0.7994$**, and the 86-event public GWTC-4.0 catalog ([data/gwtc4_86_summary.json](data/gwtc4_86_summary.json)).

### Table 1: Selection-Function Calibration & Blind Validation vs. `2605.15749` O4a (Exact $\bar{\mathcal{F}}$)

| Mode | $M$ or $M_{c,N}$ [$M_\odot$] | $\langle m\rangle_N$ [$M_\odot$] | Published $f_{\max}$ | Model $f_{\max}$ | Ratio (model/pub) |
|---|---:|---:|---:|---:|---:|
| Mono (cal.) | 0.6 | 0.6 | $5.863\times 10^{-3}$ | $3.506\times 10^{-3}$ | 0.598 |
| Mono (cal.) | 1.0 | 1.0 | $2.182\times 10^{-3}$ | $2.022\times 10^{-3}$ | 0.927 |
| Mono (cal.) | 3.0 | 3.0 | $7.114\times 10^{-4}$ | $6.720\times 10^{-4}$ | 0.945 |
| Mono (cal.) | 10.0 | 10.0 | $2.470\times 10^{-4}$ | $2.401\times 10^{-4}$ | 0.972 |
| Mono (cal.) | 30.0 | 30.0 | $1.067\times 10^{-4}$ | $1.083\times 10^{-4}$ | 1.015 |
| Mono (cal.) | 100.0 | 100.0 | $1.034\times 10^{-4}$ | $1.169\times 10^{-4}$ | 1.131 |
| Mono (cal.) | 200.0 | 200.0 | $2.409\times 10^{-4}$ | $2.603\times 10^{-4}$ | 1.080 |
| $\sigma=0.6$ (blind) | 1.0 | 1.2 | $3.694\times 10^{-3}$ | $1.436\times 10^{-3}$ | 0.389 |
| $\sigma=0.6$ (blind) | 3.0 | 3.6 | $7.506\times 10^{-4}$ | $4.645\times 10^{-4}$ | 0.619 |
| $\sigma=0.6$ (blind) | 10.0 | 12.0 | $2.530\times 10^{-4}$ | $1.703\times 10^{-4}$ | 0.673 |
| $\sigma=0.6$ (blind) | 30.0 | 35.9 | $1.454\times 10^{-4}$ | $1.068\times 10^{-4}$ | 0.735 |
| $\sigma=0.6$ (blind) | 100.0 | 119.7 | $2.196\times 10^{-4}$ | $1.693\times 10^{-4}$ | 0.771 |

---

## 3. Limiting Cases, Exact $\bar{\mathcal{F}}$ Verification, and Convergence Checks

### Table 2: Limiting-Case, Analytical & Exact $\bar{\mathcal{F}}$ Verification

| Test | Configuration | Result |
|---|---|---|
| Limit 1: Zero accretion C vs. A | $M_{c,N}=20,\sigma=0.6,f_i=10^{-3}$ | Relative diff in $N_{\rm exp}$ = **`1.485e-09`** |
| Limit 2: `2607`-style `B_raw` ($z_{\rm cut}=10$, PR, `edd=None`) | $f_{\rm ref}=10^{-4}, n_z=120$ | growth `1.000x`, $\mathcal{R}_{L2}=1.10\times 10^{-8}$, $\mathcal{R}_{L3}=5.18\times 10^{-12}$ |
| Limit 2: `2607`-style `B_raw` ($z_{\rm cut}=10$, BHL, `edd=1.0`) | $f_{\rm ref}=10^{-6}, n_z=120$ (exact $z$-clip) | growth `9.780e3x` ($f_{z=0}=0.0098$), $\mathcal{R}_{L2}=1.49\times 10^{-4}$, $\mathcal{R}_{L3}=5.55\times 10^{8}$ |
| Limit 2: `2607`-style `B_raw` ($z_{\rm cut}=10$, BHL, `edd=None`) | $f_{\rm ref}=10^{-6}$ vs. $10^{-4}$ | growth **`1.621e6x`** (`f=1e-6`, $e^{20}$ clip) vs. `1.338e4x` (`f=1e-4`, $f_{\rm curr}>1$ halo shutoff) |
| Limit 3: Dizon+`xi0=1` vs. Poisson ($\xi_0=0$) | $M_{c,N}=10,\sigma=1.2,f_i=10^{-2}$, no acc. | $\mathcal{R}_{e2}$ ratio = **`2.572x`** |
| Limit 4: Exact $\bar{\mathcal{F}}(m,m)$ (`2404.08416` Eqs. 75, 80) | Equal pair masses, $\sigma=0.6$, $x=M/(2\langle m\rangle)$ | $x=0.25\to$ `6.55e-5`; $0.5\to$ **`0.01400`**; $1.0\to$ `0.9517`; $2.0\to$ `24.97`; $3.0\to$ **`125.59`** |
| Limit 4: Narrow-width limit $\mathbb{E}[\bar{\mathcal{F}}]$ | $\sigma\in\{0.01, 0.05, 0.10, 0.60\}$ | `1.00112`, `1.00597`, `1.02126`, `2.06850` ($\to 1$ as $\sigma\to 0$) |
| Hardening ODE: Jeans ($\alpha=1$, `e2=21/37`, `e3=1`) | Exact integrating factor, $r_f\in\{2,5,10\}$, fixed $j$ | max rel. err **`1.57e-7`** (`e2`), **`2.77e-7`** (`e3`) |
| Hardening ODE: Zero-AM ($\alpha=3$, `e2=45/37`, `e3=15/7`) | Exact integrating factor, $r_f\in\{2,5,10\}$, fixed $j$ | max rel. err **`1.60e-7`** (`e2`), **`2.82e-7`** (`e3`) |
| Number conservation ($\sum_k\Delta F_k\sum_j w_{N,j}-1$) | All runs | $\le$ **`2.22e-16`** |

### Table 3: Joint & Isolated Convergence (Exact $\bar{\mathcal{F}}$, $M_{c,N}=20\,M_\odot,\sigma=0.6,f_i=10^{-4}$)

| Regime & Level | $(n_m,n_z,n_v,n_{M_h},n_{\sigma_m})$ | Growth $z=0$ | $F_{\rm halo}(0)$ | $N_{\rm exp,tot}$ | $N_{e2}$ / $N_{e3}$ | $\mathcal{R}_{\rm tot}(0)$ | Cons. err |
|---|---|---:|---:|---:|---:|---:|---:|
| **`BHL_edd01` `coarse`** (viable) | $(17,55,14,40,4.5)$ | 5.0005 | 0.62974 | 10.292769 | 10.177 / 0.115 | $1.376\times 10^{-1}$ | `0.0e+00` |
| `BHL_edd01` `mid` | $(25,110,20,60,5.0)$ | 5.0014 | 0.62988 | 10.277645 | 10.163 / 0.114 | $1.376\times 10^{-1}$ | `2.2e-16` |
| **`BHL_edd01` `prod`** | **$(31,160,24,80,5.5)$** | **5.0030** | **0.62993** | **10.262665** | **10.149 / 0.114** | **$1.376\times 10^{-1}$** | **`0.0e+00`** |
| `BHL_edd01` `fine` | $(61,440,48,160,6.5)$ | 5.0038 | 0.62998 | 10.289745 | 10.176 / 0.114 | $1.376\times 10^{-1}$ | `1.1e-16` |
| **`BHL_edd1` `coarse`** (sens.) | $(17,55,14,40,4.5)$ | 1856.3865 | 0.96003 | 0.011625 | 0.00895 / 0.00267 | $1.316\times 10^{7}$ | `0.0e+00` |
| `BHL_edd1` `mid` | $(25,110,20,60,5.0)$ | 1856.4760 | 0.95939 | 0.010833 | 0.00840 / 0.00244 | $1.283\times 10^{7}$ | `2.2e-16` |
| **`BHL_edd1` `prod`** | **$(31,220,24,80,5.5)$** | **1856.4750** | **0.95916** | **0.010618** | **0.00827 / 0.00235** | **$1.265\times 10^{7}$** | **`1.1e-16`** |
| `BHL_edd1` `fine` | $(61,440,48,160,6.5)$ | 1856.4753 | 0.95904 | 0.010465 | 0.00818 / 0.00229 | $1.221\times 10^{7}$ | `1.1e-16` |

- **`BHL_edd01` `prod` vs `fine`:** **`0.263%`** in $N_{\rm exp,tot}$ and **`0.004%`** in $\mathcal{R}_{\rm tot}(0)$. Isolated `prod` vs finest drifts: `0.009%` ($n_z$), `0.371%` ($n_m$), `0.233%` ($n_{\sigma_m}$), `0.001%` ($n_{M_h}$), `0.000%` ($n_v$).
- **`BHL_edd1` `prod` vs `fine`:** **`1.458%`** in $N_{\rm exp,tot}$ and **`3.666%`** in out-of-band $\mathcal{R}_{\rm tot}(0)$. Isolated `prod` vs finest drifts: `1.072%` ($n_z$), `0.342%` ($n_m$), `0.088%` ($n_{\sigma_m}$), `0.022%` ($n_{M_h}$), `0.055%` ($n_v$).

---

## 4. Main Results: Baryon-Viable 95% CL Bounds & Extreme-BHL Sensitivity Study

### Table 4: Baryon-Viable 95% CL GW Merger-Rate Bounds — Sub-Eddington BHL (`BHL_edd01`, $\lambda_{\rm Edd}=0.1$, $\xi_0=0$)

*(All 20 points leave $98.1\%\text{–}99.94\%$ of cosmic baryons intact. `PR_23` leaves $>99.99997\%$ intact across all 20 points and $>99.999999\%$ for $\sigma\le 1.0$, with $f_C/f_A=1.000$ at every point. Subject to independent CMB/21-cm radiative-efficiency assumptions.)*

| $M_{c,N}$ | $\sigma$ | $f_A$ | $f_{B_{\rm m7}}$ (`z7`) | $f_{B_{\rm m10}}$ (`z10`) | $f_{C,\rm J}$ (`evol`) | $f_{C,\rm 0}$ (`evol`) | $f_{C,\rm J}$ (`init`) | $C_J/A$ | $C_J/B_{\rm m7}$ | $C_J/B_{\rm m10}$ | Bar. `C` | `e3` % |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1.0 | 0.0 | $2.02\times 10^{-3}$ | $1.60\times 10^{-4}$ | $4.56\times 10^{-4}$ | $1.76\times 10^{-4}$ | $1.07\times 10^{-4}$ | $1.76\times 10^{-4}$ | **0.087** | **1.101** | 0.387 | 0.27% | 1.5% |
| 1.0 | 0.6 | $1.44\times 10^{-3}$ | $9.64\times 10^{-5}$ | $2.69\times 10^{-4}$ | $1.05\times 10^{-4}$ | $6.24\times 10^{-5}$ | $1.05\times 10^{-4}$ | 0.073 | **1.093** | 0.391 | 0.18% | 0.9% |
| 1.0 | 1.0 | $8.33\times 10^{-4}$ | $5.38\times 10^{-5}$ | $1.29\times 10^{-4}$ | $5.80\times 10^{-5}$ | $3.37\times 10^{-5}$ | $5.79\times 10^{-5}$ | **0.070** | **1.078** | 0.450 | 0.10% | 0.5% |
| 1.0 | 1.5 | $3.32\times 10^{-4}$ | $4.85\times 10^{-5}$ | $8.04\times 10^{-5}$ | $5.12\times 10^{-5}$ | $2.97\times 10^{-5}$ | $5.11\times 10^{-5}$ | 0.154 | **1.056** | 0.637 | 0.10% | 0.4% |
| 3.0 | 0.0 | $6.72\times 10^{-4}$ | $5.46\times 10^{-5}$ | $1.45\times 10^{-4}$ | $5.87\times 10^{-5}$ | $3.43\times 10^{-5}$ | $5.87\times 10^{-5}$ | 0.087 | **1.075** | 0.404 | 0.11% | 2.0% |
| 3.0 | 0.6 | $4.65\times 10^{-4}$ | $4.03\times 10^{-5}$ | $9.55\times 10^{-5}$ | $4.30\times 10^{-5}$ | $2.50\times 10^{-5}$ | $4.30\times 10^{-5}$ | 0.093 | **1.067** | 0.450 | 0.08% | 1.2% |
| 3.0 | 1.0 | $2.58\times 10^{-4}$ | $3.84\times 10^{-5}$ | $6.72\times 10^{-5}$ | $4.04\times 10^{-5}$ | $2.35\times 10^{-5}$ | $4.04\times 10^{-5}$ | 0.156 | **1.052** | 0.601 | 0.08% | 0.8% |
| 3.0 | 1.5 | $1.76\times 10^{-4}$ | $6.11\times 10^{-5}$ | $7.98\times 10^{-5}$ | $6.32\times 10^{-5}$ | $3.68\times 10^{-5}$ | $6.30\times 10^{-5}$ | 0.359 | **1.034** | 0.792 | 0.13% | 0.6% |
| 10.0 | 0.0 | $2.40\times 10^{-4}$ | $2.77\times 10^{-5}$ | $5.39\times 10^{-5}$ | $2.90\times 10^{-5}$ | $1.66\times 10^{-5}$ | $2.90\times 10^{-5}$ | 0.121 | **1.047** | 0.538 | 0.06% | 2.7% |
| 10.0 | 0.6 | $1.70\times 10^{-4}$ | $3.44\times 10^{-5}$ | $5.12\times 10^{-5}$ | $3.56\times 10^{-5}$ | $2.06\times 10^{-5}$ | $3.56\times 10^{-5}$ | 0.209 | **1.036** | 0.695 | 0.08% | 1.3% |
| 10.0 | 1.0 | $1.36\times 10^{-4}$ | $5.32\times 10^{-5}$ | $6.41\times 10^{-5}$ | $5.43\times 10^{-5}$ | $3.17\times 10^{-5}$ | $5.43\times 10^{-5}$ | 0.401 | **1.022** | 0.848 | 0.12% | 0.9% |
| 10.0 | 1.5 | $1.79\times 10^{-4}$ | $1.25\times 10^{-4}$ | $1.27\times 10^{-4}$ | $1.25\times 10^{-4}$ | $7.35\times 10^{-5}$ | $1.25\times 10^{-4}$ | 0.700 | **1.004** | 0.985 | 0.27% | 0.7% |
| 30.0 | 0.0 | $1.08\times 10^{-4}$ | $5.50\times 10^{-5}$ | $4.91\times 10^{-5}$ | $5.45\times 10^{-5}$ | $3.15\times 10^{-5}$ | $5.45\times 10^{-5}$ | 0.503 | 0.990 | 1.109 | 0.12% | 2.8% |
| 30.0 | 0.6 | $1.07\times 10^{-4}$ | $8.35\times 10^{-5}$ | $6.94\times 10^{-5}$ | $8.17\times 10^{-5}$ | $4.80\times 10^{-5}$ | $8.17\times 10^{-5}$ | 0.765 | 0.978 | 1.177 | 0.18% | 1.1% |
| 30.0 | 1.0 | $1.39\times 10^{-4}$ | $1.46\times 10^{-4}$ | $1.19\times 10^{-4}$ | $1.42\times 10^{-4}$ | $8.38\times 10^{-5}$ | $1.42\times 10^{-4}$ | 1.019 | 0.970 | 1.194 | 0.31% | 0.8% |
| 30.0 | 1.5 | $2.85\times 10^{-4}$ | $3.67\times 10^{-4}$ | $2.97\times 10^{-4}$ | $3.40\times 10^{-4}$ | $2.09\times 10^{-4}$ | $3.53\times 10^{-4}$ | 1.196 | 0.927 | 1.147 | 0.67% | 0.6% |
| 100.0 | 0.0 | $1.17\times 10^{-4}$ | $5.32\times 10^{-3}$ | $2.47\times 10^{-4}$ | $5.06\times 10^{-4}$ | $3.84\times 10^{-4}$ | $5.63\times 10^{-4}$ | **4.331** | **0.095** | 2.052 | 1.07% | 2.0% |
| 100.0 | 0.6 | $1.69\times 10^{-4}$ | $1.48\times 10^{-3}$ | $3.38\times 10^{-4}$ | $5.80\times 10^{-4}$ | $4.12\times 10^{-4}$ | $6.56\times 10^{-4}$ | 3.427 | **0.393** | 1.715 | 1.19% | 0.6% |
| 100.0 | 1.0 | $2.99\times 10^{-4}$ | $1.56\times 10^{-3}$ | $5.35\times 10^{-4}$ | $7.28\times 10^{-4}$ | $5.04\times 10^{-4}$ | $8.66\times 10^{-4}$ | 2.432 | 0.468 | 1.361 | 1.39% | 0.5% |
| 100.0 | 1.5 | $7.62\times 10^{-4}$ | $6.62\times 10^{-3}$ | $1.25\times 10^{-3}$ | $1.33\times 10^{-3}$ | $9.33\times 10^{-4}$ | $1.95\times 10^{-3}$ | 1.746 | **0.201** | 1.066 | 1.87% | 0.5% |

### Table 5: Extreme-Accretion Model Sensitivity Study (NOT 95% CL Constraints) — Uninhibited Eddington-Capped BHL (`BHL_edd1`, $\lambda_{\rm Edd}=1$, $\xi_0=0$)

*(Detection-threshold contours $f_{i,3}$ where $N_{\rm exp}=3$; **19 of 20** coupled histories exhaust **100.0%** of cosmic baryons and `57.3%` at `(1,0)`. Shown solely as a model sensitivity study contrasting exact $\bar{\mathcal{F}}$ and like-for-like separable `B_matched` against legacy unbudgeted `B_raw` which violates $f_{z=0}\le 1$ at 18/20 points.)*

| $M_{c,N}$ | $\sigma$ | $f_A$ | $f_{B_{\rm m7}}$ (`z7`) | $f_{B_{\rm m10}}$ (`z10`) | $f_{C,\rm J}$ (`evol`) | $f_{C,\rm 0}$ (`evol`) | $f_{C,\rm J}$ (`init`) | $C_J/A$ | $C_J/B_{\rm m7}$ | $C_J/B_{\rm m10}$ | `init`/$B_{\rm m10}$ | Bar. `C` | `e3` % | $f_{z=0}(B_{\rm raw})$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1.0 | 0.0 | $2.02\times 10^{-3}$ | $3.30\times 10^{-4}$ | $8.55\times 10^{-6}$ | $2.82\times 10^{-5}$ | $5.38\times 10^{-6}$ | $9.16\times 10^{-5}$ | **0.014** | 0.086 | **3.305** | **10.71** | 57.3% | 53.7% | 0.00 |
| 1.0 | 0.6 | $1.44\times 10^{-3}$ | $8.98\times 10^{-5}$ | $1.81\times 10^{-5}$ | $8.95\times 10^{-5}$ | $7.02\times 10^{-6}$ | $9.34\times 10^{-5}$ | 0.062 | 0.997 | **4.958** | **5.175** | 100% | 47.8% | 0.05 |
| 1.0 | 1.0 | $8.33\times 10^{-4}$ | $1.53\times 10^{-4}$ | $1.53\times 10^{-4}$ | $2.11\times 10^{-4}$ | $2.16\times 10^{-5}$ | $1.56\times 10^{-4}$ | 0.254 | **1.378** | **1.378** | **1.017** | 100% | 33.5% | **1.15** |
| 1.0 | 1.5 | $3.32\times 10^{-4}$ | $3.54\times 10^{-4}$ | $3.54\times 10^{-4}$ | $5.32\times 10^{-4}$ | $7.85\times 10^{-5}$ | $3.60\times 10^{-4}$ | 1.602 | **1.503** | **1.503** | **1.016** | 100% | 23.3% | **1.07** |
| 3.0 | 0.0 | $6.72\times 10^{-4}$ | $9.17\times 10^{-4}$ | $9.17\times 10^{-4}$ | $7.39\times 10^{-5}$ | $1.77\times 10^{-5}$ | $2.10\times 10^{-4}$ | 0.110 | 0.081 | 0.081 | 0.229 | 100% | 58.7% | **1.05** |
| 3.0 | 0.6 | $4.65\times 10^{-4}$ | $2.66\times 10^{-4}$ | $2.66\times 10^{-4}$ | $1.35\times 10^{-4}$ | $2.32\times 10^{-5}$ | $2.56\times 10^{-4}$ | 0.291 | 0.510 | 0.510 | 0.964 | 100% | 39.4% | **1.03** |
| 3.0 | 1.0 | $2.58\times 10^{-4}$ | $3.45\times 10^{-4}$ | $3.45\times 10^{-4}$ | $2.75\times 10^{-4}$ | $5.34\times 10^{-5}$ | $3.39\times 10^{-4}$ | 1.064 | 0.797 | 0.797 | 0.984 | 100% | 28.6% | **1.07** |
| 3.0 | 1.5 | $1.76\times 10^{-4}$ | $8.09\times 10^{-4}$ | $8.09\times 10^{-4}$ | $7.13\times 10^{-4}$ | $1.92\times 10^{-4}$ | $8.00\times 10^{-4}$ | 4.051 | 0.881 | 0.881 | 0.989 | 100% | 19.1% | **1.10** |
| 10.0 | 0.0 | $2.40\times 10^{-4}$ | $2.97\times 10^{-3}$ | $2.97\times 10^{-3}$ | $2.42\times 10^{-4}$ | $9.76\times 10^{-5}$ | $8.07\times 10^{-4}$ | 1.009 | 0.081 | 0.081 | 0.271 | 100% | 48.8% | **1.01** |
| 10.0 | 0.6 | $1.70\times 10^{-4}$ | $1.13\times 10^{-3}$ | $1.13\times 10^{-3}$ | $3.27\times 10^{-4}$ | $1.21\times 10^{-4}$ | $1.02\times 10^{-3}$ | **1.922** | 0.290 | 0.290 | 0.903 | 100% | **28.3%** | **1.07** |
| 10.0 | 1.0 | $1.36\times 10^{-4}$ | $1.13\times 10^{-3}$ | $1.13\times 10^{-3}$ | $5.40\times 10^{-4}$ | $2.04\times 10^{-4}$ | $1.10\times 10^{-3}$ | 3.982 | 0.478 | 0.478 | 0.975 | 100% | **22.8%** | **1.08** |
| 10.0 | 1.5 | $1.79\times 10^{-4}$ | $2.21\times 10^{-3}$ | $2.21\times 10^{-3}$ | $1.29\times 10^{-3}$ | $5.99\times 10^{-4}$ | $2.11\times 10^{-3}$ | 7.183 | 0.583 | 0.583 | 0.956 | 100% | **16.9%** | **1.10** |
| 30.0 | 0.0 | $1.08\times 10^{-4}$ | $9.18\times 10^{-3}$ | $9.18\times 10^{-3}$ | $8.18\times 10^{-4}$ | $4.79\times 10^{-4}$ | $2.93\times 10^{-3}$ | 7.552 | 0.089 | 0.089 | 0.319 | 100% | 43.8% | **1.01** |
| 30.0 | 0.6 | $1.07\times 10^{-4}$ | $4.31\times 10^{-3}$ | $4.31\times 10^{-3}$ | $9.49\times 10^{-4}$ | $5.46\times 10^{-4}$ | $3.32\times 10^{-3}$ | **8.879** | 0.220 | 0.220 | 0.770 | 100% | **20.8%** | **1.04** |
| 30.0 | 1.0 | $1.39\times 10^{-4}$ | $3.82\times 10^{-3}$ | $3.82\times 10^{-3}$ | $1.33\times 10^{-3}$ | $7.60\times 10^{-4}$ | $3.28\times 10^{-3}$ | **9.576** | 0.348 | 0.348 | 0.858 | 100% | **18.0%** | **1.06** |
| 30.0 | 1.5 | $2.85\times 10^{-4}$ | $6.25\times 10^{-3}$ | $6.25\times 10^{-3}$ | $2.84\times 10^{-3}$ | $1.86\times 10^{-3}$ | $4.61\times 10^{-3}$ | 9.972 | 0.454 | 0.454 | 0.737 | 100% | **15.4%** | **1.10** |
| 100.0 | 0.0 | $1.17\times 10^{-4}$ | $3.42\times 10^{-2}$ | $3.42\times 10^{-2}$ | $3.71\times 10^{-3}$ | $2.84\times 10^{-3}$ | $7.80\times 10^{-3}$ | **31.69** | 0.108 | 0.108 | 0.228 | 100% | 48.9% | **1.01** |
| 100.0 | 0.6 | $1.69\times 10^{-4}$ | $1.88\times 10^{-2}$ | $1.88\times 10^{-2}$ | $3.89\times 10^{-3}$ | $2.98\times 10^{-3}$ | $8.25\times 10^{-3}$ | 22.99 | 0.207 | 0.207 | 0.439 | 100% | **18.3%** | **1.04** |
| 100.0 | 1.0 | $2.99\times 10^{-4}$ | $1.55\times 10^{-2}$ | $1.55\times 10^{-2}$ | $4.72\times 10^{-3}$ | $3.63\times 10^{-3}$ | $8.48\times 10^{-3}$ | 15.77 | 0.305 | 0.305 | 0.548 | 100% | **15.8%** | **1.08** |
| 100.0 | 1.5 | $7.62\times 10^{-4}$ | $2.18\times 10^{-2}$ | $2.18\times 10^{-2}$ | $8.86\times 10^{-3}$ | $7.54\times 10^{-3}$ | $1.14\times 10^{-2}$ | 11.64 | 0.406 | 0.406 | 0.523 | 100% | **15.8%** | **1.13** |

*Note:* Late channels (`l2+l3`) contribute `<0.015%` of LVK $N_{\rm exp}$ at $\xi_0=0$ (`<0.018%` at $\xi_0=1$, and $<3\times 10^{-4}\%$ across all `PR_23` and `BHL_edd01` points). The 6-point super-Eddington sensitivity check (`BHL_edd10`, all 6/6 baryon-exhausted) gives $C_J/A = 0.119\text{–}8.533$ and $C_J/B_{\rm m7} = 0.087\text{–}2.032$ (weaker than matched separable at 2/6 points: `(3,1.0)` and `(10,1.0)`).

### Table 6: Step-by-Step Mechanism Decomposition (Exact $\bar{\mathcal{F}}$, $n_z=160$)

Separating the legacy `B_raw(z10)` gap into (1) cosmic-baryon budget, (2) Jeans hardening (`B_matched`), (3) cutoff redshift ($z=10\to 7$), (4) continuous Sheth–Tormen cohort freezing (`noPoisson`), and (5) compound-Poisson halo feedback (`init` vs `evol`):

| Regime & $(M_{c,N},\sigma)$ | `A` | `B_raw(z10)` | `+Budget` | `+Hard (Bm10)` | `Bm7` | `C7_noPois` | `C7_pinit` | `C7_evol` | `C7/Bm7` | `C10/Bm10` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`BHL_edd01` (1, 0.0)** | $2.02\times 10^{-3}$ | $5.91\times 10^{-4}$ | $5.91\times 10^{-4}$ | $4.56\times 10^{-4}$ | $1.60\times 10^{-4}$ | $1.76\times 10^{-4}$ | $1.76\times 10^{-4}$ | $1.76\times 10^{-4}$ | **1.101** | **1.047** |
| `BHL_edd01` (10, 0.6) | $1.70\times 10^{-4}$ | $6.90\times 10^{-5}$ | $6.90\times 10^{-5}$ | $5.12\times 10^{-5}$ | $3.44\times 10^{-5}$ | $3.56\times 10^{-5}$ | $3.56\times 10^{-5}$ | $3.56\times 10^{-5}$ | **1.036** | **1.013** |
| `BHL_edd01` (30, 0.6) | $1.07\times 10^{-4}$ | $9.39\times 10^{-5}$ | $9.39\times 10^{-5}$ | $6.94\times 10^{-5}$ | $8.35\times 10^{-5}$ | $8.17\times 10^{-5}$ | $8.17\times 10^{-5}$ | $8.17\times 10^{-5}$ | 0.978 | 1.002 |
| `BHL_edd01` (100, 0.0) | $1.17\times 10^{-4}$ | $3.39\times 10^{-4}$ | $3.39\times 10^{-4}$ | $2.47\times 10^{-4}$ | $5.32\times 10^{-3}$ | $5.76\times 10^{-4}$ | $5.63\times 10^{-4}$ | $5.06\times 10^{-4}$ | **0.095** | 0.966 |
| **`BHL_edd1` (1, 0.0)** | $2.02\times 10^{-3}$ | $2.38\times 10^{-5}$ | $2.38\times 10^{-5}$ | $8.77\times 10^{-6}$ | $3.30\times 10^{-4}$ | $9.29\times 10^{-5}$ | $9.29\times 10^{-5}$ | $2.82\times 10^{-5}$ | 0.086 | **1.039** |
| `BHL_edd1` (1, 0.6) | $1.44\times 10^{-3}$ | $1.61\times 10^{-4}$ | $1.65\times 10^{-4}$ | $1.80\times 10^{-5}$ | $8.91\times 10^{-5}$ | $9.21\times 10^{-5}$ | $9.21\times 10^{-5}$ | $8.97\times 10^{-5}$ | **1.006** | 0.974 |
| `BHL_edd1` (3, 0.0) | $6.72\times 10^{-4}$ | $5.53\times 10^{-3}$ | $1.30\times 10^{-3}$ | $9.17\times 10^{-4}$ | $9.17\times 10^{-4}$ | $2.08\times 10^{-4}$ | $2.08\times 10^{-4}$ | $7.30\times 10^{-5}$ | 0.080 | 0.054 |
| `BHL_edd1` (10, 0.6) | $1.70\times 10^{-4}$ | $6.70\times 10^{-3}$ | $2.00\times 10^{-3}$ | $1.12\times 10^{-3}$ | $1.12\times 10^{-3}$ | $1.03\times 10^{-3}$ | $1.01\times 10^{-3}$ | $3.27\times 10^{-4}$ | 0.292 | 0.292 |
| `BHL_edd1` (30, 0.0) | $1.08\times 10^{-4}$ | $4.56\times 10^{-2}$ | $1.10\times 10^{-2}$ | $9.18\times 10^{-3}$ | $9.18\times 10^{-3}$ | $7.17\times 10^{-3}$ | $2.93\times 10^{-3}$ | $8.17\times 10^{-4}$ | 0.089 | 0.089 |
| `BHL_edd1` (30, 0.6) | $1.07\times 10^{-4}$ | $2.33\times 10^{-2}$ | $6.28\times 10^{-3}$ | $4.33\times 10^{-3}$ | $4.33\times 10^{-3}$ | $4.21\times 10^{-3}$ | $3.31\times 10^{-3}$ | $9.47\times 10^{-4}$ | 0.219 | 0.219 |
| `BHL_edd1` (30, 1.0) | $1.39\times 10^{-4}$ | $1.94\times 10^{-2}$ | $6.09\times 10^{-3}$ | $3.85\times 10^{-3}$ | $3.85\times 10^{-3}$ | $3.83\times 10^{-3}$ | $3.28\times 10^{-3}$ | $1.33\times 10^{-3}$ | 0.346 | 0.346 |
| `BHL_edd1` (100, 0.0) | $1.17\times 10^{-4}$ | $1.41\times 10^{-1}$ | $3.78\times 10^{-2}$ | $3.42\times 10^{-2}$ | $3.42\times 10^{-2}$ | $3.42\times 10^{-2}$ | $7.80\times 10^{-3}$ | $3.70\times 10^{-3}$ | 0.108 | 0.108 |

Removing the DM mini-halo boost (`C7_noMiniHalo`) collapses growth to `1.000–1.009×` and recovers **Model A identically** across all 8 benchmarks in both `BHL_edd01` and `BHL_edd1`. Notice also that at `(10, 0.6)`–`(100, 0.0)` in `BHL_edd1`, the cosmic baryon budget alone shrinks `B_raw(z10)` by **$3.2\text{–}4.1\times$** and Jeans hardening adds another **$1.1\text{–}1.8\times$**, accounting for most of the original gap against `B_raw`; the remaining tightening factor of `2.9–11×` (`Bm7 / C7_evol`, or `1.1–4.4×` for `Bm7 / C7_pinit`) is the genuine coupling contribution from continuous cohort freezing and Poisson halo-assembly feedback.

### Table 7: Systematic Audits ($\bar{\mathcal{F}}$ vs. Legacy Floor, `r_pair_cap`, `R_L3` Depletion, `GWTC-4.0`, `xi0`)

- **Exact $\bar{\mathcal{F}}(m_1, m_2)$ vs. discontinued floor proxy (`C_coupled BHL_edd1`, $M_{c,N}=20,\sigma=0.6,f_i=10^{-4}$):**
  - Exact $\bar{\mathcal{F}}$ (no floor, no $q$ cut): $N_{\rm exp,tot}=0.010618$ ($N_{e2}=0.008268$, $N_{e3}=0.002350$). Adding `q <= 100` changes $N_{e3}$ by `0.00e+00` at `(20, 0.6)` and by $<10^{-5}\%$ in $N_{e3}$ (`0.0063%` in $\mathcal{R}_{e3}(0)$) even at `(20, 1.5)`. Compared to the discontinued $\bar{\mathcal{F}}=1, \text{floor}=0.5$ proxy ($N_{e3}=0.15734$), exact $\bar{\mathcal{F}}$ reduces $N_{e3}$ by **$67\times$** (ratio `0.0149`).
  - `r_pair_cap`: `10.0` $\to N_{\rm tot}=0.008501$ (`-20%`); `100.0` $\to 0.010618$; `inf` $\to 0.010618$ (cap `100` inactive).
- **Collapsed-only `R_L3(z=0)` PBH depletion audit ($(20\,M_\odot, 0.6, 10^{-4})$):**
  - **`BHL_edd01` (baryon-viable):** $\mathcal{R}_{L3}(0)=4.68\times 10^{-13}\,\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}$ ($N_{\rm exp,l3}=1.99\times 10^{-12}$, dominant cohort $z=4.95$, $\langle m\rangle_c=128\,M_\odot$, $f_c=5.3\times 10^{-4}$), depletion ratio **$\mathcal{R}_{L3}t_0/n_{\rm PBH}=9.28\times 10^{-17}\ll 1$** — completely self-consistent!
  - **`BHL_edd1` (extreme sensitivity):** $\mathcal{R}_{L3}(0)=1.265\times 10^7\,\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}$ (out of band, $N_{\rm exp,l3}=9.77\times 10^{-14}$, dominant cohort $z=10.19$, $\langle m\rangle_c=2.53\times 10^5\,M_\odot$, $f_c=1.000$), depletion ratio **$\mathcal{R}_{L3}t_0/n_{\rm PBH}=1.24\times 10^4\gg 1$**, confirming that un-depleted Eq. (20) of `2607.06737` cannot be extrapolated to $2.5\times 10^5\,M_\odot$ IMBHs.
- **GWTC-4.0 86-event bins (`N_both` / Garwood `N95`):** sub-solar $[0.1,1)$: `0/3.00`; NS $[1,3)$: `0/3.00` (`N_m2=2`); lower-gap $[3,5)$: `0/3.00` (`N_m1=1`); stellar $[5,50)$: `63/77.70`; PISN $[50,120)$: `4/9.15`; IMBH $[120,300)$: `0/3.00` (`N_m1=1`). Ultra-conservative full-catalog $N_{95}=102.9$ relaxes `PR_23` by `6.55–8.85×` (`1.79e-3` `(10,0)`, `1.37e-3` `(10,0.6)`, `1.20e-3` `(10,1.0)`, `7.09e-4` `(30,0)`, `7.32e-4` `(30,0.6)`, `1.02e-3` `(30,1.0)`) and baryon-viable `BHL_edd01` by `6.16–6.41×` (`1.78e-4`, `2.22e-4`, `3.48e-4`, `3.37e-4`, `5.08e-4`, `8.86e-4`, consuming only `0.37%–1.61%` of cosmic baryons).
- **Spatial correlation (`xi0=1` vs. `0`, all 20 points):**
  - `PR_23`: `-30.21%` `(1,1.5)` to `+67.28%` `(1,0)` (`±2.4%` for $M_{c,N}\ge 10\,M_\odot,\sigma\ge 0.6$ and $M_{c,N}\ge 30\,M_\odot$).
  - `BHL_edd01` (viable): `-1.13%` `(1,1.0)` to `+8.23%` `(100,0)` (`+0.08%` at `(10,0.6)`, `+0.24%` at `(30,0.6)`).
  - `BHL_edd1` (sens.): `-0.11%` `(100,1.5)` to `+9.41%` `(100,0)` (`+1.22%` at `(10,0.6)`, `+2.09%` at `(30,0.6)`).

### Table 8: Extended Diagnostics — Finite-$\lambda$ Ejection Sensitivity, $\lambda_{\rm Edd}$ Viability Boundary & 2D $(m_1, m_2)$ Rate Density

Implementation: [extended_diagnostics.py](extended_diagnostics.py) $\to$ [results/extended_diagnostics.json](results/extended_diagnostics.json).

- **Finite three-body ejection parameter $\lambda\in\{0, 3, 10, \infty\}$ (`arXiv:2404.08416` Eqs. 77–80, $p_i\propto e^{-\lambda m_i/(m_1+m_2+m_3)}$):** For equal-mass pairs at $\sigma=0.6$, $\bar{\mathcal{F}}_\lambda(m,m)$ at $x=M/(2\langle m\rangle)\in\{0.5, 1.0, 3.0\}$ shifts monotonically from `[0.1763, 1.316, 46.71]` ($\lambda=0$, equal probability) through `[0.0719, 0.991, 67.12]` ($\lambda=3$) and `[0.0206, 0.806, 102.5]` ($\lambda=10$) to `[0.0140, 0.952, 125.6]` ($\lambda\to\infty$, lightest ejected).
  - In **baryon-viable `BHL_edd01`**, finite $\lambda$ has minimal impact because `e2` dominates: $C_J/A$ changes by `1.03%` at `(10,0.6)` (`0.207–0.209`, `e3` `3.3%→1.3%`), `<2.7%` at `(30,0.6)` (`0.745–0.765`, `6.2%→1.1%`), and `0.866→0.989→1.017→1.019` across $\lambda=0,3,10,\infty$ at `(30,1.0)` (converged within `0.2%` by $\lambda=10$).
  - In **extreme-sensitivity `BHL_edd1`**, finite $\lambda$ is a `1.4–3.2×` systematic at broad widths: `(10,0.6)` shifts from `1.366` ($\lambda=0$, `e3=68.5%`) to `1.922` ($\lambda=\infty$, `28.3%`), `(30,0.6)` from `6.171` to `8.879`, and `(30,1.0)` from `3.024` (`95.1%`) through `6.609` ($\lambda=3$) and `9.339` ($\lambda=10$) to `9.576` (`18.0%`).
- **Continuous $\lambda_{\rm Edd}\in[0.02, 1.0]$ cosmic baryon-viability boundary (Figure 3c–d):** Across anchor populations `(1,0)`, `(10,0.6)`, `(30,0.6)`, `(100,0)`, the entire $1\text{–}100\,M_\odot$ grid remains inside the baryon-viable `<10%` zone up to **$\lambda_{\rm Edd}\lesssim 0.15\text{–}0.20$** (`barC` at `(100,0)`: `0.03%` at `0.02`, `1.07%` at `0.10`, `3.96%` at `0.15`, crossing `10.33%` at `0.20`, `44.6%` at `0.30`, and saturating at `100.0%` by `0.50`, where `(30,0.6)` also hits `100.0%` and `(10,0.6)` reaches `67.7%`). At each mass scale, pure coupling $C/B_{\rm m7}$ first sits slightly above `1.0` (`1.01–1.10`) while accretion moves binaries into the LVK sweet spot, then drops sharply to `0.026–0.086` at the critical $\lambda_{\rm Edd}$ where separable `B_matched(z7)` pushes the population above the LVK upper-mass cutoff.
- **2D source-mass differential merger-rate density $\mathrm{d}^2\mathcal{R}_{\rm early}(z=0)/\mathrm{d}\ln m_1 \mathrm{d}\ln m_2$ (`Mc=20, sig=0.6, f_i=1e-4, n_m=61`, Figure 3a–b):**

| Model (`z=0`, early `e2+e3`) | $\mathcal{R}_e(0)$ [$\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}$] | In-band $[1,300]\,M_\odot$ | Median $(m_1, m_2, q)_{\rm tot}$ | Median $(m_1, m_2, q)_{\rm LVK\text{-}det}$ |
|---|---:|---:|---:|---:|
| `A_fixed` | $5.52\times 10^{-2}$ | `100.0%` | $(34.7,\,17.9,\,0.52)$ | $(43.2,\,22.3,\,0.58)$ |
| `Bm7_BHL01` (viable sep.) | $1.43\times 10^{-1}$ | `83.3%` | $(186.0,\,95.2,\,0.51)$ | $(148.9,\,85.1,\,0.64)$ |
| `C_BHL01` (viable coupled) | $1.37\times 10^{-1}$ | `84.7%` | $(186.0,\,85.1,\,0.51)$ | $(148.9,\,85.1,\,0.64)$ |
| `Bm7_BHL1` (sens. sep.) | $5.28\times 10^{-2}$ | `0.000001%` | $(7.19\times 10^4,\,2.85\times 10^4,\,0.48)$ | $(305.8,\,208.8,\,0.67)$ |
| `C_BHL1` (sens. coupled) | $4.36\times 10^{-2}$ | **`0.23%`** | $(1.06\times 10^4,\,4.31\times 10^3,\,0.48)$ | $(252.7,\,141.7,\,0.63)$ |

In extreme `BHL_edd1`, continuous cohort-resolved halo freezing produces a diagonal $(m_1, m_2)$ ridge stretching from the initial $20\,M_\odot$ population up to $\sim 10^5\,M_\odot$ IMBHs, rescuing the in-band $[1,300]\,M_\odot$ merger-rate density by **$1.70\times 10^5\times$** over matched separable `Bm7_BHL1` (`1.00e-4` vs. `5.88e-10 Gpc^-3 yr^-1`). In baryon-viable `BHL_edd01`, `84.7%` of the $z=0$ early rate remains inside $[1,300]\,M_\odot$ (`2.11×` higher than Model A's in-band rate), shifting LVK-detected median masses from `(43.2, 22.3) Msun` ($q=0.58$) to `(148.9, 85.1) Msun` ($q=0.64$).

- **Catalog-aware 6-bin GWTC-4.0 mass-binned 95% CL bounds & IGM thermal-profile audit ([catalog_and_igm_audit.py](catalog_and_igm_audit.py) $\to$ [results/catalog_and_igm_audit.json](results/catalog_and_igm_audit.json)):**
  - Enforcing simultaneous per-bin Garwood 95% CL upper limits ($N_{\rm exp,b} \le N_{95,b}$ across the six disjoint GWTC-4.0 bins: sub-solar `3.00`, NS-mass `3.00`, lower-gap `3.00`, stellar `77.70`, PISN-gap `9.15`, IMBH `3.00`) along $\sigma=0.6,\xi_0=0$ amplifies baryon-viable `BHL_edd01` tightening at $10\text{–}30\,M_\odot$ because accretion shifts binaries out of crowded astrophysical bins into sparser high-mass bins (`10 Msun`: stellar $\to$ PISN-gap, `C/A = 0.090` vs. `0.209` zero-background; `30 Msun`: PISN-gap $\to$ 0-event IMBH bin, `C/A = 0.220` vs. `0.765`), while preserving the exact coupling sign flip (`C/Bm7 = 1.293, 1.097, 1.066, 1.042` at $1,3,10,30\,M_\odot$ flipping to **`0.126`** at $100\,M_\odot$) and `<1.7%` cosmic baryon usage throughout:

| $M_{c,N}$ ($\sigma=0.6$) | $f_A^{\rm 6\text{-}bin}$ [binding bin] | $f_{B_{\rm m7}}^{\rm 6\text{-}bin}$ [bin] | $f_C^{\rm 6\text{-}bin}$ (`BHL_edd01`) [bin] | $C/A$ | $C/B_{\rm m7}$ | Bar. `C` |
|---:|---:|---:|---:|---:|---:|---:|
| 1.0 | $2.65\times 10^{-3}$ [NS-mass] | $7.50\times 10^{-4}$ [stellar] | $9.70\times 10^{-4}$ [stellar] | **0.366** | **1.293** | 1.43% |
| 3.0 | $1.61\times 10^{-3}$ [lower-gap] | $2.47\times 10^{-4}$ [stellar] | $2.71\times 10^{-4}$ [stellar] | **0.169** | **1.097** | 0.51% |
| 10.0 | $1.18\times 10^{-3}$ [stellar] | $1.00\times 10^{-4}$ [PISN-gap] | $1.07\times 10^{-4}$ [PISN-gap] | **0.090** | **1.066** | 0.22% |
| 30.0 | $6.48\times 10^{-4}$ [PISN-gap] | $1.36\times 10^{-4}$ [IMBH] | $1.42\times 10^{-4}$ [IMBH] | **0.220** | **1.042** | 0.31% |
| 100.0 | $4.12\times 10^{-4}$ [IMBH] | $6.76\times 10^{-3}$ [IMBH] | $8.49\times 10^{-4}$ [IMBH] | **2.062** | **0.126** | 1.66% |

  - Switching the IGM sound-speed profile from `ROM08` (adiabatic cooling below $z_{\rm dec}\approx 137$) to `SPIK20` (`2607.06737` Eq. 34, warmer $c_s\propto(1+z)^{1/2}$) shifts baryon-viable `BHL_edd01` bounds by only **`+3.79%`** at `(10,0.6)`, **`+0.13%`** at `(30,0.6)`, and **`-0.10%`** at `(100,0)` (and extreme `BHL_edd1` by `-11.9%` to `+21.9%` for $M_{c,N}\ge 10\,M_\odot$, still `100%` baryon-exhausted), but weakens `(1,0)` strongly (`+463%` in `BHL_edd01`, `+3413%` in `BHL_edd1`, to `9.93e-4`) because $1\,M_\odot$ BHL rates are sub-Eddington and scale as $c_s^{-3}$.
- **Accretion-enhanced $S_2(t, f_z)$ cluster disruption feedback & clustering-kernel audit ([disruption_and_clustering_audit.py](disruption_and_clustering_audit.py) $\to$ [results/disruption_and_clustering_audit.json](results/disruption_and_clustering_audit.json)):**
  - Isolating evolved $S_2(t, f_z)$ against frozen $S_2(t, f_i)$ and $S_2=1$ explains why `e3` remains negligible in `BHL_edd01` yet reaches `15–59%` in `BHL_edd1`: in baryon-viable `BHL_edd01`, $f_{\rm PBH}(0)\lesssim 2.5\times 10^{-3}$ keeps $S_2(t_0, f_{z=0})=1.000$ (`evol/fi = 1.000×` across all four anchors `(1,0)`, `(10,0.6)`, `(30,0.6)`, `(100,0)`). In extreme `BHL_edd1`, baryon growth to $f_{\rm PBH}(0)\simeq 0.11\text{–}0.19$ collapses $S_2(t_0, f_{z=0})$ to `0.031–0.048` (suppressing `e2` by $21\text{–}32\times$), which relaxes $f_{i,3}$ by **`1.88–3.14×`** (`3.140×` at `(10,0.6)`, `2.779×` at `(30,0.6)`) and boosts the `e3` share from `0.9%–7.3%` (at frozen $S_2(t,f_i)$) up to `20.8%–53.7%`.
  - Comparing `dizon_fit` $(1+\xi_0)q^{-6/5}$ against the strictly $\ge 1$ `biv_gauss` kernel $1+\xi_0 e^{-(\ln q)^2/2}$ at $\xi_0=1$ shows opposite signs at broad low-mass `PR_23` (`(1,1.5)`: `-30.21%` vs. `+53.10%`, because $q^{-6/5}<1$ for $q>1.78$ reduces $\bar{N}$), while both kernels stay small (`-1.06%` to `+3.20%`) across all four `BHL_edd01` benchmarks and `<4.7%` for `PR_23` at $M_{c,N}\ge 10\,M_\odot$ (where $f_i \ll \sigma_M$).

![2D source-mass differential merger-rate density and lambda_Edd baryon-viability scan](figures/R_m1_m2_and_lambda_scan.png)

*Figure 3: (a–b) $z=0$ 2D differential early merger-rate density $\log_{10}(\mathrm{d}^2\mathcal{R}_{\rm early}/\mathrm{d}\ln m_1 \mathrm{d}\ln m_2)$ at $(20\,M_\odot, 0.6, 10^{-4})$ for baryon-viable `C: BHL λ_Edd=0.1` and extreme-sensitivity `C: BHL λ_Edd=1`, with Model A contours and the $[1,300]\,M_\odot$ LVK box overlaid. (c) Cosmic baryon budget consumed vs. $\lambda_{\rm Edd}\in[0.02, 1.0]$ across four $(M_{c,N},\sigma)$ anchors, identifying the baryon-viable boundary $\lambda_{\rm Edd}\lesssim 0.15\text{–}0.20$. (d) Continuous evolution of $f_i^{(C)}/f_i^{(A)}$ (solid) and pure coupling $f_i^{(C)}/f_i^{(B_{\rm m7})}$ (dashed) across $\lambda_{\rm Edd}$.*

---

## 5. Limitations & Honest `partial` Scope

1. **CMB/21-cm radiative-efficiency caveat for sub-Eddington `BHL_edd01`:** Although `BHL_edd01` ($\lambda_{\rm Edd}=0.1$) preserves `>98%` of cosmic baryons and yields baryon-viable GW merger-rate bounds, steady BHL accretion without radiative feedback can also be constrained by CMB anisotropies and 21-cm heating (`arXiv:2403.18895`, `arXiv:2510.14877`) unless accretion is radiatively inefficient (ADAF) or mechanically quenched by outflows; conversely, `PR_23` satisfies both baryon and CMB limits with negligible mass growth.
2. **Extreme `BHL_edd1` is a sensitivity study, not a constraint:** Because 19/20 `BHL_edd1` histories turn essentially all cosmic baryons into black holes (and its out-of-band IMBH $\mathcal{R}_{L3}$ violates PBH depletion by $1.2\times 10^4$), its $f_{i,3}$ contours quantify model sensitivity rather than viable dark-matter constraints.
3. **Narrow-mass-function derivation of `e3` & Poisson seeding bracket:** Although exact $\bar{\mathcal{F}}(m_1, m_2)$ eliminates the artificial low-mass divergence and floor systematic, Eq. (12) of `2605.15749` (from `2404.08416` Sec. 2.3) still assumes hierarchical decoupling and the $\lambda\to\infty$ lightest-ejected limit; direct N-body calibration for broad accreted populations remains open. Compound-Poisson seeding (`f^1_init` vs. `f^1_evol`) is negligible (`<0.3%` for $M_{c,N}\le 30\,M_\odot, \sigma\le 1.0$, `1.04×` at `(30,1.5)`, and `1.11–1.47×` at $100\,M_\odot$) in baryon-viable `BHL_edd01`, but spans `0.68–3.58×` (`0.68×` at `(1,1.5)` to `3.58×` at `(30,0)`) in baryon-exhausted `BHL_edd1`.
4. **Selection function & eccentricity:** Scalar-calibrated non-spinning ASD/IMR proxy (blind $\sigma=0.6$ ratio `0.619–0.771` for $M_{c,N}\ge 3\,M_\odot$, `0.389` at $1\,M_\odot$; official LVK injection-set hierarchical likelihoods and `GWTC-6.0` not included). Hardening scalings assume fixed eccentricity $j=\sqrt{1-e^2}$.

---

## 6. Deliverables & Reproduction

All outputs live in this folder:
- Summary & metadata: [README.md](README.md), [solution.md](solution.md), [result.json](result.json)
- Scripts: [pbh_coupled_solver.py](pbh_coupled_solver.py), [control_z10_and_decomp.py](control_z10_and_decomp.py), [extended_diagnostics.py](extended_diagnostics.py), [catalog_and_igm_audit.py](catalog_and_igm_audit.py), [disruption_and_clustering_audit.py](disruption_and_clustering_audit.py)
- Self-contained data: [data/gwtc4_86_summary.json](data/gwtc4_86_summary.json), [data/o4a_2605_reference.json](data/o4a_2605_reference.json), [data/psd/](data/psd/)
- Results: [results/selection_calibration.json](results/selection_calibration.json), [results/limiting_case_checks.json](results/limiting_case_checks.json), [results/ablation_3way.json](results/ablation_3way.json), [results/sensitivity_and_Rz.json](results/sensitivity_and_Rz.json), [results/convergence_tables.json](results/convergence_tables.json), [results/control_z10_and_decomp.json](results/control_z10_and_decomp.json), [results/extended_diagnostics.json](results/extended_diagnostics.json), [results/catalog_and_igm_audit.json](results/catalog_and_igm_audit.json), [results/disruption_and_clustering_audit.json](results/disruption_and_clustering_audit.json)
- Figures: [figures/coupled_ablation_and_Rz.png](figures/coupled_ablation_and_Rz.png), [figures/Fbar_and_Rz_channels.png](figures/Fbar_and_Rz_channels.png), [figures/R_m1_m2_and_lambda_scan.png](figures/R_m1_m2_and_lambda_scan.png)

Standalone reproduction command (2 CPU workers, no external files required):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u pbh_coupled_solver.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u control_z10_and_decomp.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u extended_diagnostics.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u catalog_and_igm_audit.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u disruption_and_clustering_audit.py
```
