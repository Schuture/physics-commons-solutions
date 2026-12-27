# PC-009008: Parametric Population Signatures Distinguishing Horizon-Reentry vs Scalar-Lump PBH Formation Mechanisms

## Scope & Honest Framing (`partial`)

This study provides a **quantitative parametric distinguishability analysis** in an overlapping stellar-mass gravitational-wave window ($m \in [1, 100]\,M_\odot$), comparing two PBH formation templates evolved under **symmetric post-formation accretion and second-generation (2g) mergers**:

- **Model A (horizon-reentry collapse):** negligible birth spin ($a_{*,0} = 10^{-3}$) and a re-centered critical-collapse / log-normal birth number template $\psi_A(\ln m) \propto (m/m_0)^{1/\gamma}\exp[-\ln^2(m/m_0)/(2\sigma^2)]$ ($\gamma=0.36$, $\sigma=0.6$, $m_0 = m_c e^{-\sigma^2/\gamma} = 5.518\,M_\odot$), which simplifies algebraically to a log-normal number density $dn_A/d\ln m \propto \exp[-\ln^2(m/m_c)/(2\sigma^2)]$ with mode $m_c = 15\,M_\odot$ and geometric mean $14.98\,M_\odot$ (its dark-matter mass abundance $f_A(m) \propto m\,dn_A/d\ln m$ peaks at $m_c e^{\sigma^2} = 21.50\,M_\odot$).
- **Model B (subhorizon scalar-lump / Q-ball template):** birth spin mixture $(1-f_{\rm cool})\,\mathrm{Beta}(3.5, 2.0)$ (mean $\bar{a}_* = 0.636$, matching uncooled matter-like assembly in `arXiv:2106.03237`) plus cooled fraction $f_{\rm cool}\in[0,1]$ at $a_{*,0} = 10^{-3}$ (scalar-radiation cooling, `arXiv:2106.03237`). For the mass template, Kasuya et al. (`arXiv:2511.17075`, Eqs. 60–61; formation rates $\beta_f(M)$ in Eqs. 58–59) derive the present dark-matter **mass abundance** $f_B(m)\propto (m/m_c)^{+5/6}$ for $m\le m_c$ and $(m/m_c)^{-5/2}$ for $m>m_c$. Converting mass abundance to an event **number distribution** per $\ln m$ requires dividing by $m$:
  $$\frac{dn_B}{d\ln m} \propto \frac{f_B(m)}{m} \propto \begin{cases} (m/m_c)^{-1/6}, & m \le m_c, \\ (m/m_c)^{-7/2}, & m > m_c, \end{cases}$$
  with break mass $m_c = 15\,M_\odot$ (the peak of $f_B(m)$). Unlike $f_B(m)$, $dn_B/d\ln m$ is monotonically decreasing on $[1,100]\,M_\odot$ (mode at the lower boundary $M_{\rm lo} = 1\,M_\odot$, geometric mean $4.00\,M_\odot$ vs $8.72\,M_\odot$ for the legacy abundance template).
- **Symmetric post-formation evolution applied to BOTH models:**
  1. **Thin-disk Bondi–Salpeter accretion (`arXiv:2003.02778` Eqs. 3.6–3.7):** integrated directly on all 401 mass cell edges from $z_{\rm start}=300$ to $z_{\rm cut}\in\{30, 10, 7\}$ with conservative finite-volume advection and exact Bardeen (1970) thin-disk spin-up $r_{\rm ISCO}(\chi_f) = r_{\rm ISCO}(\chi_0)\,e^{-2\Lambda_{\rm disk}}$ (clamped at $\chi_{\max}=0.998$) applied to arbitrary birth spins $\chi_0$ in **both** Model A and Model B.
  2. **Second-generation (1g+1g$\to$2g) dynamical core mergers (`arXiv:2609.01331`):** applied to **both** Model A and Model B (primary baseline: symmetric fraction $f_{\rm core,A}=f_{\rm core,B}=f_{\rm core}\in[0,0.5]$; asymmetric $f_{\rm core,A}\ne f_{\rm core,B}$ also mapped), generating 2g remnants from each model's own spinning 1g+1g parents via the HBR16 final-spin fit (`arXiv:1605.01938`) and **BMR12 numerical-relativity radiated-energy remnant mass growth** $M_{\rm rem} = (1 - E_{\rm rad}/M)(m_1 + m_2)$ (`arXiv:1206.3803`, Eq. 18; $E_{\rm rad}/M = 0.04827$ for equal-mass spinless pairs, ranging over $0.031$–$0.099$ with spin). Both post-accretion 2g (`acc_then_2g`, primary) and early dense-core pre-accretion 2g (`2g_then_acc`, sensitivity) orderings are evaluated. BHs exceeding $100\,M_\odot$ via accretion or 2g growth are dropped (not clamped) and tracked in `f_exited`.
- **Observable 3 (redshift evolution):** clustered PBH merger rate $\mathcal{R}_{\rm cl}(z)\propto t(z)^{-45/14}$ for $t>t_{\rm sup}$ (`arXiv:2506.11290`, Eq. 26) vs canonical isolated Poisson $\mathcal{R}_{\rm P}(z)\propto t(z)^{-34/37}$ across 3G redshift horizons $z_{\max}\in[1,30]$.

**Critical disclosure (why `partial`):** Concrete lattice-calibrated gauge-mediated SUSY Q-ball PBHs (`arXiv:2511.17075`) sit at **asteroid masses ($10^{-15}$–$5\times 10^{-12}\,M_\odot$)**, outside current GW bands, and `arXiv:2506.11290`'s clustered redshift scaling applies to *any* initially clustered PBH model (not uniquely Q-balls). Thus, the $1$–$100\,M_\odot$ comparison establishes **model-agnostic parametric distinguishability thresholds** rather than a first-principles simulation of a stellar-mass Q-ball cosmology. Detector SNR selection functions, full unequal-mass binary inference, astrophysical black-hole (ABH) foregrounds, and microlensing tests remain open.

---

## Summary of Quantitative Findings

Using a deterministic grid engine on $[1,100]\,M_\odot \times [-1,1]$ ($n_m=401, \Delta\ln m=0.0115$; $n_\chi=241, \Delta\chi=0.00833$; $n_a=51$) with exact closed-form `erf`/`exp` Gaussian-convolved trapezoidal $\chi_{\rm eff}$ kernels for **LVK-O4-like** ($\sigma_{\ln m}=0.15, \sigma_{\chi_{\rm eff}}=0.12$) and **ET/CE-like** ($\sigma_{\ln m}=0.02, \sigma_{\chi_{\rm eff}}=0.02$) measurement errors, we compute the exact expected per-event log-Bayes factor $D_{\rm KL}(p_A \| p_B)$ and required catalog size $N_{\rm det}^{90}$ for $P(\ln\mathcal{B}_{A/B} > \ln 10) \ge 0.90$ (CLT formula verified against exact finite-$N$ Monte Carlo):

1. **Symmetric accretion degrades pure spin discrimination everywhere; distinct birth masses introduce a mass-mediated accretion spin offset** ([fig1_spin_distinguishability_map.png](file://fig1_spin_distinguishability_map.png), Tables 1A–1B):
   - **Matched-birth-mass spin-only control (pure spin isolation, Table 1B):** When both models share the same birth mass distribution ($m_c=15\,M_\odot$), accretion acts identically on both mass pools and **monotonically degrades** spin distinguishability across the entire $(f_{\rm core}, f_{\rm cool})$ grid. At $f_{\rm core}=f_{\rm cool}=0$, $N_{\rm det}^{90}$ rises from **$9.1/1.6$** (no accretion, LVK/ET) to **$17.2/4.4$** (moderate, $z_{\rm cut}=10$) and **$34.3/9.0$** (strong, $z_{\rm cut}=7$). Crucially, at $(f_{\rm core}=0, f_{\rm cool}=0.9)$, strong accretion **increases** $N_{\rm det}^{90}$ from **$185.3/18.6$** (none) to **$640.2/142.9$** (moderate) and **$1{,}506/349.6$** (strong) — overturning the prior submission's `71.2/39.0` artifact that came from omitting accretion on Model B — and the entire $f_{\rm cool}=1$ column remains strictly **$\infty$** for all $f_{\rm core}$ and accretion levels.
   - **Full revised templates (Model A $14.98\,M_\odot$ vs corrected Model B $4.00\,M_\odot$, Table 1A):** Because the $1/m$ conversion makes Model B much lighter than Model A (only **6.5%** of Model B exceeds the strong-accretion spin-up threshold $M_{\rm trans}=15.8\,M_\odot$ and **1.3%** exceeds $25.1\,M_\odot$, compared to **46.7%** and **19.7%** for Model A), symmetric accretion spins up far more of Model A than Model B. At $(f_{\rm core}=0, f_{\rm cool}=0)$, $N_{\rm det}^{90}$ is **$9.1/1.6$** (`none`), **$19.2/4.5$** (`moderate`), and **$43.2/9.3$** (`strong`). At $(f_{\rm core}=0, f_{\rm cool}=0.9)$ and $(0, 1.0)$, this mass-mediated spin-up produces finite strong-accretion separation (**$153.4/96.1$** and **$71.6/27.3$**; moderate: **$652.5/282.1$** and **$140.0/37.9$**), which is driven by the birth-mass mismatch rather than intrinsic birth spin.
2. **Symmetric 2g mergers (with BMR12 remnant mass growth) eliminate the diagonal degeneracy ridge; asymmetric 2g fractions restore it along $1 - f_{\rm core,A} \approx (1 - f_{\rm core,B})f_{\rm cool}$** ([fig1_spin_distinguishability_map.png](file://fig1_spin_distinguishability_map.png), [fig2_accretion_and_redshift.png](file://fig2_accretion_and_redshift.png)c, Tables 1 & 3):
   - When both models undergo the same 2g core fraction $f_{\rm core}$, Model A retains a spinless 1g fraction $1 - f_{\rm core}$ whereas Model B retains only $(1 - f_{\rm core})f_{\rm cool}$. Thus the diagonal ridge $f_{\rm core}\approx 1-f_{\rm cool}$ collapses onto the **vertical wall $f_{\rm cool}=1$**. Without accretion at $(f_{\rm core}=0.5, f_{\rm cool}=0.5)$, spin-only $N_{\rm det}^{90}$ drops from `5608/407.7` to **$231.0/58.3$** (full templates) and **$244.0/60.2$** (matched birth mass), while at $(0.5, 0.9)$ it is **$3{,}073/840.4$** (full) / **$4{,}929/1{,}138$** (matched). Under moderate/strong accretion, full-template $(0.5, 0.5)$ sits at **$391.4/86.6$** and **$913.2/138.9$** (matched-mass: **$283.9/75.4$** and **$443.4/110.0$**).
   - **Asymmetric 2g fractions & mass–spin degeneracy breaking ($f_{\rm core,A}\ne f_{\rm core,B}$, Table 3A):** If Model A is more clustered than Model B ($f_{\rm core,A} > f_{\rm core,B}$), a spin-only ridge reappears at $f_{\rm cool}\approx (1-f_{\rm core,A})/(1-f_{\rm core,B})$ (e.g., for $f_{\rm core,A}=0.5, f_{\rm core,B}=0.25$, no-accretion spin-only peak shifts to $f_{\rm cool}=0.75$ with $2{,}890/1{,}060$ events, and $12{,}338/403.5$ at $f_{\rm core,A}=0.5, f_{\rm core,B}=0, f_{\rm cool}=0.5$). Conversely, if scalar-lump PBHs are *more* clustered ($f_{\rm core,B} > f_{\rm core,A}$), Model B always has a smaller spinless fraction than Model A and spin degeneracy disappears even at $f_{\rm cool}=1$ ($19.5/3.4$ at $f_{\rm core,A}=0, f_{\rm core,B}=0.5$). Crucially, **2g remnant mass growth breaks these ridges in the mass and joint $(m, \chi_{\rm eff})$ observables even when birth mass distributions are identical**: at the spin-degenerate point $(f_{\rm core,A}=0.5, f_{\rm core,B}=0, f_{\rm cool}=0.5)$ with matched birth masses, remnant mass doubling alone yields mass-only $N_{\rm det}^{90} = 58.5/54.0$ and joint **$46.2/26.1$** without accretion (`133.8/126.1` mass-only and **$91.5/43.6$** joint at $z_{\rm cut}=10$). Even at symmetric $f_{\rm core,A}=f_{\rm core,B}=0.5, f_{\rm cool}=0.5$ with identical birth masses, separating low-mass 1g binaries from heavier 2g binaries improves joint $(m, \chi_{\rm eff})$ sensitivity by $\sim 31$–$39\%$ over spin-only (**$156.0/41.6$** vs `244.0/60.2` without accretion; **$171.7/47.3$** vs `283.9/75.4` at $z_{\rm cut}=10$).
   - **Early core-collapse ordering (`2g_then_acc`, Table 3):** If 2g mergers precede cosmic accretion, heavier 2g remnants accrete more strongly and exit $>100\,M_\odot$ faster (up to `52.6%` of Model A vs `10.4%` of Model B at $z_{\rm cut}=7, f_{\rm core}=0.5$). This modestly lowers LVK/ET spin-only requirements at $(0.5, 0.5)$ to **$271.8/51.1$** (moderate) and **$245.5/45.8$** (strong) while keeping the matched-mass $f_{\rm cool}=1$ degeneracy wall intact.
3. **Corrected scalar-lump number distribution ($dn_B/d\ln m \propto f_B/m$), 2g mass growth, and joint discrimination** ([fig2_accretion_and_redshift.png](file://fig2_accretion_and_redshift.png)a, Table 2):
   - Converting $f_B(m)$ to $dn_B/d\ln m \propto f_B(m)/m$ lowers no-accretion mass-only $N_{\rm det}^{90}$ at $f_{\rm core}=0$ from `21.5/19.9` to **$4.78/4.49$** (LVK-O4/ET-CE; exact finite-$N$ MC integer threshold: $5/5$ events). With symmetric accretion applied to both models, mass-only $N_{\rm det}^{90}$ increases slightly to **$4.86/4.59$** (`moderate`) and **$5.07/4.81$** (`strong`) — reversing the prior monotonic drop that came from accreting Model A alone — and increases modestly with 2g remnant mass growth to **$5.49/5.23$** (`none`), **$5.53/5.29$** (`moderate`), and **$5.70/5.46$** (`strong`) at $f_{\rm core}=0.5$.
   - Across the entire $(f_{\rm core}, f_{\rm cool})$ grid, **joint (mass+spin) $N_{\rm det}^{90}$** spans **$3.15$–$5.20$** (`none`), **$3.20$–$5.27$** (`moderate`), and **$3.54$–$5.43$** (`strong`) in **LVK-O4** (overall **$3.15$–$5.43$**), and **$1.26$–$4.49$**, **$1.30$–$4.59$**, and **$1.76$–$4.81$** in **ET/CE** (overall **$1.26$–$4.81$**). Notably, at $f_{\rm core}=0.5, f_{\rm cool}=1.0$ without accretion, joint $N_{\rm det}^{90}$ ($5.20/4.49$) stays strictly below mass-only ($5.49/5.23$) because 2g mass growth places the 1g$\to$2g spin transition at different masses in Model A vs Model B, breaking spin degeneracy in the $(m, \chi_{\rm eff})$ plane.
   - **Mass-template alignment & cutoff caveat (Table 2B):** The small `~4.8/4.5` mass-only threshold relies heavily on Model B's bottom-heavy $m^{-1/6}$ pile-up near $M_{\rm lo}=1\,M_\odot$ and on matching Model A's *number* mode to Model B's *abundance* peak at $15\,M_\odot$. Aligning both models' dark-matter mass-abundance peaks at $15\,M_\odot$ (Model A number mode $10.47\,M_\odot$) lifts mass-only $N_{\rm det}^{90}$ to **$7.72/7.06$** (`none`) and **$7.55/7.02$** (`strong`). Raising the observation threshold to $M_{\rm lo}=3\,M_\odot$ or $5\,M_\odot$ lifts no-accretion mass-only to **$10.79/10.06$** and **$19.32/17.56$**, and strong-accretion mass-only to **$15.53/14.66$** and **$43.18/39.57$**. Thus, matched-mass spin and redshift scaling remain the more conservative discriminators whenever mass spectra are phenomenologically close or low-mass sensitivity is limited.
4. **Step-by-step ablation from the original submission (Table 2C):** Applying each correction in isolation confirms the individual physical impacts: (i) symmetric strong accretion alone (retaining legacy $f_B(m)$, $f_{\rm core}=0$) raises LVK mass-only from `10.6` to **$22.3$** (`21.0` ET) and LVK $(0, 0.9)$ spin-only from `71.2` to **$1{,}535$** (`896` ET) while $(0, 0)$ changes modestly to **$38.4/9.2$**; (ii) symmetric 2g with BMR12 mass growth alone (no accretion, legacy $f_B(m)$) drops $(0.5, 0.5)$ spin-only from `5608/407.7` to **$237.2/58.3$** (mass-only `25.8/24.3`, joint `19.4/11.7`); (iii) converting $f_B(m)$ to $dn_B/d\ln m \propto f_B/m$ alone drops no-accretion mass-only from `21.5/19.9` to **$4.78/4.49$**.
5. **Clustered merger-rate redshift scaling (`2506.11290` vs Poisson)** ([fig2_accretion_and_redshift.png](file://fig2_accretion_and_redshift.png)d, Table 4): Unchanged — shape-only $N_{\rm det}^{90}$ is minimized at $z_{\max} \approx z_{\rm sup}$ ($43.0$ events at $z_{\rm sup}=z_{\max}=2$; $16.6$ at $5$; $9.9$ at $10$) and diluted when $z_{\max} \gg z_{\rm sup}$ ($200.0$ at $z_{\max}=10$ and $426.4$ at $z_{\max}=30$ for $z_{\rm sup}=2$; $913.5$ even at $z_{\max}=1$ for $z_{\rm sup}=0.5$).

---

## Tables

### Table 1A: Full Revised Spin-Only $N_{\rm det}^{90}$ (BF $> 10$, 90% prob.) — LVK-O4 / ET-CE
*(Symmetric accretion & symmetric 2g + BMR12 mass growth on both models; Model A $14.98\,M_\odot$ vs corrected Model B $dn_B/d\ln m \propto f_B/m$, $4.00\,M_\odot$)*

| Accretion | $f_{\rm core}$ | $f_{\rm cool}=0.00$ | $f_{\rm cool}=0.50$ | $f_{\rm cool}=0.75$ | $f_{\rm cool}=0.90$ | $f_{\rm cool}=1.00$ |
|---|---:|---:|---:|---:|---:|---:|
| None ($z_{\rm cut}=30$) | 0.00 | 9.1 / 1.6 | 20.8 / 3.2 | 52.0 / 7.0 | 185.3 / 18.6 | $\infty$ / $\infty$ |
| None ($z_{\rm cut}=30$) | 0.25 | 28.5 / 8.1 | 77.5 / 19.8 | 238.6 / 61.9 | 1083 / 288.7 | 37665 / 14903 |
| None ($z_{\rm cut}=30$) | 0.50 | 78.3 / 24.3 | 231.0 / 58.3 | 726.4 / 184.0 | 3073 / 840.4 | 43824 / 21498 |
| Mod. ($z_{\rm cut}=10, \lambda=1$) | 0.00 | 19.2 / 4.5 | 59.1 / 12.5 | 262.1 / 50.3 | 652.5 / 282.1 | 140.0 / 37.9 |
| Mod. ($z_{\rm cut}=10, \lambda=1$) | 0.25 | 43.4 / 11.8 | 143.5 / 32.0 | 601.5 / 125.6 | 1756 / 524.8 | 829.2 / 312.4 |
| Mod. ($z_{\rm cut}=10, \lambda=1$) | 0.50 | 108.8 / 32.6 | 391.4 / 86.6 | 1713 / 337.8 | 6904 / 1498 | 3842 / 1138 |
| Strong ($z_{\rm cut}=7, \lambda=1$) | 0.00 | 43.2 / 9.3 | 156.8 / 29.1 | 313.7 / 125.5 | 153.4 / 96.1 | 71.6 / 27.3 |
| Strong ($z_{\rm cut}=7, \lambda=1$) | 0.25 | 88.8 / 19.7 | 315.0 / 55.6 | 531.0 / 179.1 | 327.1 / 188.0 | 197.8 / 101.8 |
| Strong ($z_{\rm cut}=7, \lambda=1$) | 0.50 | 223.7 / 51.9 | 913.2 / 138.9 | 1382 / 395.0 | 830.8 / 419.5 | 525.6 / 260.8 |

*(Note: at $z_{\rm cut}=30, f_{\rm cool}=1.00$ with $f_{\rm core}>0$, finite values $\sim 4\times 10^4$ arise solely from the tiny $0.4\%$–$0.9\%$ 2g exit above $100\,M_\odot$ in Model A and different equal-mass 1g/2g overlap variances.)*

### Table 1B: Matched-Birth-Mass Spin-Only $N_{\rm det}^{90}$ (Pure Spin Isolation) — LVK-O4 / ET-CE
*(Identical birth mass PDF $p_{B,0}=p_{A,0}$, symmetric accretion & symmetric 2g + BMR12 mass growth on both models)*

| Accretion | $f_{\rm core}$ | $f_{\rm cool}=0.00$ | $f_{\rm cool}=0.50$ | $f_{\rm cool}=0.75$ | $f_{\rm cool}=0.90$ | $f_{\rm cool}=1.00$ |
|---|---:|---:|---:|---:|---:|---:|
| None ($z_{\rm cut}=30$) | 0.00 | 9.1 / 1.6 | 20.8 / 3.2 | 52.0 / 7.0 | 185.3 / 18.6 | $\infty$ / $\infty$ |
| None ($z_{\rm cut}=30$) | 0.25 | 28.6 / 8.1 | 79.8 / 20.2 | 260.6 / 65.6 | 1411 / 343.5 | $\infty$ / $\infty$ |
| None ($z_{\rm cut}=30$) | 0.50 | 78.8 / 24.3 | 244.0 / 60.2 | 855.8 / 204.0 | 4929 / 1138 | $\infty$ / $\infty$ |
| Mod. ($z_{\rm cut}=10, \lambda=1$) | 0.00 | 17.2 / 4.4 | 43.5 / 10.6 | 130.3 / 31.2 | 640.2 / 142.9 | $\infty$ / $\infty$ |
| Mod. ($z_{\rm cut}=10, \lambda=1$) | 0.25 | 37.6 / 11.3 | 106.5 / 27.9 | 354.1 / 93.4 | 1955 / 509.7 | $\infty$ / $\infty$ |
| Mod. ($z_{\rm cut}=10, \lambda=1$) | 0.50 | 91.0 / 30.4 | 283.9 / 75.4 | 1001 / 259.4 | 5790 / 1484 | $\infty$ / $\infty$ |
| Strong ($z_{\rm cut}=7, \lambda=1$) | 0.00 | 34.3 / 9.0 | 89.0 / 21.3 | 282.6 / 67.6 | 1506 / 349.6 | $\infty$ / $\infty$ |
| Strong ($z_{\rm cut}=7, \lambda=1$) | 0.25 | 64.6 / 18.4 | 181.6 / 44.2 | 609.6 / 149.0 | 3412 / 831.7 | $\infty$ / $\infty$ |
| Strong ($z_{\rm cut}=7, \lambda=1$) | 0.50 | 143.3 / 45.6 | 443.4 / 110.0 | 1561 / 377.0 | 9036 / 2166 | $\infty$ / $\infty$ |

### Table 2: Mass-Only & Joint $N_{\rm det}^{90}$, Window Exit Fractions, Cutoff Sensitivity & Ablation

**Table 2A — Full Revised Model (LVK-O4 / ET-CE):**

| Accretion | Mass-only ($f_{\rm core}=0.00$) | Mass-only ($f_{\rm core}=0.25$) | Mass-only ($f_{\rm core}=0.50$) | Joint min–max (LVK / ET) | $f_{\rm exit}(>100\,M_\odot)$ A ($0 / 0.5$) | $f_{\rm exit}(>100\,M_\odot)$ B ($0 / 0.5$) |
|---|---:|---:|---:|---:|---:|---:|
| None ($z_{\rm cut}=30$) | 4.78 / 4.49 | 5.23 / 4.95 | 5.49 / 5.23 | 3.15–5.20 / 1.26–4.49 | 0.000 / 0.009 | 0.000 / 0.0004 |
| Mod. ($z_{\rm cut}=10, \lambda=1$) | 4.86 / 4.59 | 5.28 / 5.01 | 5.53 / 5.29 | 3.20–5.27 / 1.30–4.59 | 0.076 / 0.121 | 0.004 / 0.007 |
| Strong ($z_{\rm cut}=7, \lambda=1$) | 5.07 / 4.81 | 5.47 / 5.21 | 5.70 / 5.46 | 3.54–5.43 / 1.76–4.81 | 0.322 / 0.374 | 0.029 / 0.041 |

*(In-window 2g fraction $f_{2g,{\rm win}}$ at intrinsic $f_{\rm core}=0.50$: Model A `0.496 / 0.474 / 0.459`, Model B `0.500 / 0.498 / 0.494` for none / moderate / strong.)*

**Table 2B — Mass-Alignment & Lower-Cutoff $M_{\rm lo}$ Sensitivity ($f_{\rm core}=0$, mass-only LVK-O4 / ET-CE):**

| Mass-template variant | None ($z_{\rm cut}=30$) | Moderate ($z_{\rm cut}=10$) | Strong ($z_{\rm cut}=7$) |
|---|---:|---:|---:|
| Default (Model A mode $15\,M_\odot$, $M_{\rm lo}=1\,M_\odot$) | 4.78 / 4.49 | 4.86 / 4.59 | 5.07 / 4.81 |
| Abundance-peak-matched ($f_A, f_B$ peak $15\,M_\odot$; A mode $10.47\,M_\odot$) | 7.72 / 7.06 | 7.63 / 7.04 | 7.55 / 7.02 |
| Higher lower cutoff $M_{\rm lo}=3\,M_\odot$ (A mode $15\,M_\odot$) | 10.79 / 10.06 | 11.71 / 11.04 | 15.53 / 14.66 |
| Higher lower cutoff $M_{\rm lo}=5\,M_\odot$ (A mode $15\,M_\odot$) | 19.32 / 17.56 | 22.52 / 20.80 | 43.18 / 39.57 |

**Table 2C — Step-by-Step Ablation from Original Submission (LVK-O4 / ET-CE):**

| Ablation case | Key metric | Original | Revised ablation |
|---|---|---:|---:|
| Fix 1 only: symmetric strong accretion ($z_{\rm cut}=7$, legacy $f_B(m)$, $f_{\rm core}=0$) | Mass-only / Spin $(0,0)$ / Spin $(0,0.9)$ | 10.6/9.8 ; 43.2/9.4 ; 71.2/39.0 | **22.3/21.0** ; **38.4/9.2** ; **1535/896** |
| Fix 2 only: symmetric 2g + BMR12 mass growth (no accr., legacy $f_B(m)$, $f_{\rm core}=f_{\rm cool}=0.5$) | Spin-only / Mass-only / Joint | 5608/407.7 ; 21.5/19.9 ; 21.5/19.9 | **237.2/58.3** ; **25.8/24.3** ; **19.4/11.7** |
| Fix 3 only: $dn_B/d\ln m \propto f_B/m$ (no accr., $f_{\rm core}=0$) | Mass-only | 21.5 / 19.9 | **4.78 / 4.49** |

### Table 3: Asymmetric 2g Core Fractions, Evolution Ordering & Pairing Sensitivity

**Table 3A — Asymmetric $(f_{\rm core,A}, f_{\rm core,B})$ Spin-Only, Mass-Only & Joint $N_{\rm det}^{90}$ (matched birth mass, no accretion, LVK-O4 / ET-CE):**

| $(f_{\rm core,A}, f_{\rm core,B})$ | Spin $f_{\rm cool}=0.00$ | Spin $f_{\rm cool}=0.50$ | Spin $f_{\rm cool}=0.75$ | Spin $f_{\rm cool}=0.90$ | Spin $f_{\rm cool}=1.00$ | Mass-only ($f_{\rm cool}=0.50$) | Joint ($f_{\rm cool}=0.50 / 0.75$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| $(0.50, 0.00)$ | 101.2 / 26.5 | **12338 / 403.5** | 141.3 / 54.5 | 44.6 / 14.4 | 148.8 / 6.8 | 58.5 / 54.0 | **46.2/26.1** ; 38.8/21.3 |
| $(0.50, 0.25)$ | 88.8 / 25.4 | 993.7 / 146.1 | **2890 / 1060** | 351.1 / 129.4 | 156.4 / 50.8 | 265.6 / 249.1 | 124.5/43.9 ; **210.4/115.1** |
| $(0.50, 0.50)$ (sym.) | 78.8 / 24.3 | 244.0 / 60.2 | 855.8 / 204.0 | 4929 / 1138 | **$\infty$ / $\infty$** | $\sim\infty$ | **156.0/41.6** ; 500.9/126.4 |
| $(0.25, 0.50)$ | 26.7 / 8.0 | 47.6 / 13.2 | 76.1 / 22.2 | 112.0 / 34.6 | 155.9 / 50.7 | 267.0 / 250.5 | 39.1/11.8 ; 61.6/20.3 |
| $(0.00, 0.50)$ | 8.4 / 1.6 | 11.5 / 2.0 | 14.5 / 2.5 | 17.2 / 3.0 | 19.5 / 3.4 | 58.4 / 53.9 | 10.1/2.0 ; 12.4/2.5 |

**Table 3B — Early Core-Collapse Ordering (`2g_then_acc`) at $f_{\rm core}=0.50$ (LVK-O4 / ET-CE):**

| Accretion ($f_{\rm core}=0.50$) | $f_{\rm exit}$ (A / B) | Spin full $(0.5, 0.0)$ | Spin full $(0.5, 0.5)$ | Spin full $(0.5, 0.9)$ | Spin matched $(0.5, 0.5)$ | Spin matched $(0.5, 0.9)$ | Mass-only |
|---|---:|---:|---:|---:|---:|---:|---:|
| Mod. ($z_{\rm cut}=10$) `2g_then_acc` | 0.218 / 0.020 | 102.6 / 24.4 | 271.8 / 51.1 | 897.3 / 263.0 | 238.5 / 56.3 | 4653 / 1082 | 5.80 / 5.53 |
| Strong ($z_{\rm cut}=7$) `2g_then_acc` | 0.526 / 0.104 | 117.3 / 24.3 | 245.5 / 45.8 | 387.7 / 147.5 | 242.3 / 55.3 | 4579 / 1049 | 5.85 / 5.59 |

**Table 3C — Unequal-Mass Pairing Sensitivity Cross-Check (MC, no accretion, $f_{\rm core}=f_{\rm cool}=0.5$, LVK-O4 / ET-CE):**
- Equal-mass 1g+1g parents + equal-mass observable binaries: spin `231.7/57.3` (matched-mass `240.4/60.0`), mass `5.52/5.26`, joint `4.93/3.75`.
- Random 1g+1g parents ($m_1, m_2 \sim p_{1g}$) + equal-mass observable binaries: spin `226.7/51.8` (matched-mass `180.6/52.1`), mass `5.47/5.16`, joint `4.78/3.09`.
- Random 1g+1g parents + random observable binaries ($m_1 = \max(m_a, m_b)$, mass-weighted $\chi_{\rm eff}$): spin `354.7/84.4` (matched-mass `283.4/79.6`), mass `3.99/3.69`, joint `3.73/2.93`.

### Table 4: Redshift-Evolution Shape-Only $N_{\rm det}^{90}$ (`t^{-45/14}` vs `t^{-34/37}`)

| $z_{\max}$ | $z_{\rm sup}=0.5$ | $z_{\rm sup}=1.0$ | $z_{\rm sup}=2.0$ | $z_{\rm sup}=5.0$ | $z_{\rm sup}=10.0$ |
|---:|---:|---:|---:|---:|---:|
| 1 | 913.5 | 111.7 | 111.7 | 111.7 | 111.7 |
| 2 | 3535.2 | 246.2 | 43.0 | 43.0 | 43.0 |
| 5 | 13692.2 | 905.3 | 100.6 | 16.6 | 16.6 |
| 10 | 27994.2 | 1836.5 | 200.0 | 24.5 | 9.9 |
| 20 | 47348.2 | 3096.6 | 335.2 | 40.5 | 13.2 |
| 30 | 60393.5 | 3945.3 | 426.4 | 51.4 | 16.8 |

*(Note: when $z_{\max} \le z_{\rm sup}$, every event lies in the perturbed $t^{-45/14}$ regime, so columns become identical. Extending $z_{\max} \gg z_{\rm sup}$ dilutes the **per-event** KL divergence—raising fixed-catalog $N_{\rm det}^{90}$ from `43.0` at $z_{\max}=2$ to `426.4` at $z_{\max}=30$ for $z_{\rm sup}=2$—but in **fixed observing time** $T_{\rm obs}^{90} \propto N_{\rm det}^{90}/\!\int_0^{z_{\max}} (dN/dz)\,dz$, deeper horizons increase total event counts and anchor the high-$z$ $t^{-34/37}$ baseline, **reducing** required observing time by $3.4\times$ ($T_{\rm obs}^{90}/T_{\rm obs}^{90}(z_{\max}=2) = 1.00 \to 0.340 \to 0.306 \to 0.292$ at $z_{\max}=2, 5, 10, 30$). Adding ET/CE-like redshift noise $\sigma_z=0.05(1+z)$ or a soft SNR horizon $p_{\rm det}=[1+(z/z_h)^4]^{-1}$ changes $z_{\rm sup}=2$ $N_{\rm det}^{90}$ by $\le 9\%$ (`47.0/38.9` at $z_{\max}=2$, `101.5/106.3` at $5$, `202.9/204.1` at $10$), whereas LVK-like noise $\sigma_z=0.20(1+z)$ lifts it to `125.8`, `170.0`, and `328.3`.)*

### Table 5: Extended Physical & Numerical Robustness Checks ([fig3_robustness_and_selection.png](file://fig3_robustness_and_selection.png))

**Table 5A — 50% Retrograde Initial Thin-Disk Accretion ($f_{\rm core}=0$, LVK-O4 / ET-CE):**

| Accretion ($50\%$ retrograde vs $100\%$ prograde baseline) | Spin full $(0, 0)$ | Spin full $(0, 0.5)$ | Spin full $(0, 0.9)$ | Spin matched $(0, 0)$ | Spin matched $(0, 0.5)$ | Spin matched $(0, 0.9)$ |
|---|---:|---:|---:|---:|---:|---:|
| Moderate ($z_{\rm cut}=10, 50\%$ retro.) | 19.3 / 4.6 | 59.5 / 12.5 | 634.7 / 275.3 | 19.1 / 4.6 | 48.1 / 10.7 | 707.9 / 143.4 |
| Strong ($z_{\rm cut}=7, 50\%$ retro.) | 44.8 / 9.4 | 154.7 / 28.6 | 147.8 / 93.4 | 41.1 / 9.6 | 104.5 / 21.8 | 1752 / 349.1 |

*(Compare prograde baselines in Tables 1A–1B: changes are $\le 16\%$ for LVK and $\le 7\%$ for ET/CE, always slightly raising matched-mass $N_{\rm det}^{90}$.)*

**Table 5B — LVK-Like Mass-Dependent Detection-Volume Sensitivity ($V_{\rm det}(m)$, $f_{\rm core}=0$, LVK-O4):**

| Detection volume weighting $V_{\rm det}(m)$ | Mass-only (none / mod. / strong) | Spin $(0,0)$ (none / mod. / strong) | Spin $(0,0.9)$ (none / mod. / strong) | Joint $(0,0)$ (none / mod. / strong) |
|---|---:|---:|---:|---:|
| Uniform (baseline; ET/CE-complete) | 4.8 / 4.9 / 5.1 | 9.1 / 19.2 / 43.2 | 185.3 / 652.5 / 153.4 | 3.15 / 3.20 / 3.54 |
| Power-law $m^{1.5}$ | 11.4 / 14.9 / 37.8 | 9.1 / 72.6 / 326.5 | 185.3 / 155.8 / 399.7 | 5.18 / 7.45 / 17.72 |
| LVK O4-like $m^{2.2}\exp[-(m/70\,M_\odot)^2]$ | 15.2 / 22.2 / 71.8 | 9.1 / 62.6 / 297.0 | 185.3 / 252.2 / 841.9 | 5.85 / 9.15 / 25.19 |

**Table 5C — Additional Model-Form & Dynamical Checks (LVK-O4 / ET-CE):**
- **True Niemeyer–Jedamzik critical-collapse Model A** ($dn_A/d\ln m \propto (m/15)^{1/\gamma}\exp[-(m/15)^{1/\gamma}]$, $\gamma=0.36$, geometric mean $12.20\,M_\odot$, $f_{\rm core}=0$): mass-only `5.40/5.02` (`none`), `5.32/5.03` (`moderate`), `5.25/5.02` (`strong`); spin $(0,0)$ `9.1/1.6`, `10.8/2.5`, `51.4/10.9`; spin $(0,0.9)$ `185.3/18.6`, `358.9/73.8`, `117.4/68.8`.
- **Gravitational-capture-weighted 2g formation ($\sigma_{\rm cap}\propto m^2$, $f_{\rm core}=f_{\rm cool}=0.5$):** shifts Model B's 2g bump upward toward Model A while expelling more heavy Model A 2g remnants past $100\,M_\odot$, lifting mass-only to `12.31/11.40` (`none`) and `11.53/10.82` (`moderate`), joint to `8.93/5.13` and `8.80/5.17`, while lowering spin-only to `148.2/35.6` and `133.2/30.5`.
- **GW recoil-kick retention (`arXiv:1108.2009`, $q\in[0.5,1]$):** spinless Model A 1g+1g mergers have median $v_{\rm kick} = 79.0\,\mathrm{km/s}$ ($32.1\%$ retained at $v_{\rm esc}=50\,\mathrm{km/s}$, $100.0\%$ at $200\,\mathrm{km/s}$), whereas uncooled Model B ($f_{\rm cool}=0$) has median $695.4\,\mathrm{km/s}$ ($0.3\%$ at $50\,\mathrm{km/s}$, $10.1\%$ at $200\,\mathrm{km/s}$; half-cooled $f_{\rm cool}=0.5$: $375.0\,\mathrm{km/s}$, $8.4\%$ / $35.2\%$). In clusters with $v_{\rm esc}\lesssim 200\,\mathrm{km/s}$, superkicks thus physically drive $f_{\rm core,B} < f_{\rm core,A}$ (motivating Table 3A).
- **Uncooled Model B birth-spin prior sensitivity (matched birth mass):** varying the uncooled Beta prior from $\mathrm{Beta}(2.0,3.0)$ (mean `0.40`) $\to$ default $\mathrm{Beta}(3.5,2.0)$ (`0.64`) $\to$ $\mathrm{Beta}(6.0,1.5)$ (`0.80`) shifts no-accretion $(0,0)$ from `21.1/2.1` $\to$ `9.1/1.6` $\to$ `6.5/1.4` (`40.6/5.8` $\to$ `17.2/4.4` $\to$ `12.2/4.0` moderate) and $(0.5,0.5)$ from `858.1/84.5` $\to$ `244.0/60.2` $\to$ `133.3/47.7` (`947.6/105.6` $\to$ `283.9/75.4` $\to$ `159.6/60.7` moderate).
- **CMB-safer non-runaway accretion regimes (matched birth mass, $f_{\rm core}=0$):** at $(z_{\rm cut}=10, \lambda=0.5)$ ($M_i=31.6\to 44.5\,M_\odot$, `1.8%` exit) and $(z_{\rm cut}=7, \lambda=0.3)$ ($31.6\to 51.4\,M_\odot$, `3.3%` exit), thin-disk spin-up turns on only in the upper tail, keeping $(0,0)$ near no-accretion (`9.4/1.9` and `9.1/1.8`) and $(0,0.9)$ at `209.5/36.1` and `188.4/27.2`.

**Table 5D — Nuisance-Marginalized & Strictly Conservative Profile-GLRT Selection (True Model B vs Unknown Model A Family, Matched Birth Mass $15\,M_\odot$, LVK-O4 / ET-CE):**
*(Model A floats unknown $z_{\rm cut}\in\{30, 15, 10, 7\}$, $f_{\rm core,A}\in[0, 0.5]$, and in 3D also birth peak $m_{c,A}\in[8, 22]\,M_\odot$; exact finite-$N$ MC integer $N_{\rm det}^{90}$ for profile-GLRT $\ln\mathcal{L}_B - \max_{\theta_A}\ln\mathcal{L}_A(\theta_A) > \ln 10$ [zero Occam bonus] with Bayes-marginalized values in parentheses.)*

| True Model B (matched birth mass) | Spin-only 2D $(z_{\rm cut}, f_{\rm core,A})$ | Joint 2D $(z_{\rm cut}, f_{\rm core,A})$ | Joint 3D $(z_{\rm cut}, f_{\rm core,A}, m_{c,A})$ |
|---|---:|---:|---:|
| Uncooled ($f_{\rm cool}=0$), no accr., $f_{\rm core}=0$ | 344 / 61 (137 / 27) | **29 / 13** (18 / 8) | **66 / 24** (28 / 10) |
| Uncooled ($f_{\rm cool}=0$), mod. accr. ($z_{\rm cut}=10$), $f_{\rm core}=0$ | 227 / 54 (94 / 25) | **49 / 18** (33 / 12) | **77 / 28** (37 / 12) |
| Half-cooled ($f_{\rm cool}=0.5$), no accr., $f_{\rm core}=0$ | $>500$ / $>500$ ($>500$ / 292) | **66 / 28** (39 / 17) | **174 / 59** (66 / 25) |
| Uncooled ($f_{\rm cool}=0$), mod. accr., $f_{\rm core}=0.25$ | 212 / 53 (89 / 25) | **61 / 20** (40 / 13) | **84 / 28** (36 / 13) |

*(Because both accretion spin-up and 2g remnant mass growth in Model A are strictly mass-segregated—leaving low-mass 1g BHs spinless—joint $(m, \chi_{\rm eff})$ rejects the entire unknown Model A nuisance family in $4\times$–$>10\times$ fewer events than spin-only even when birth masses are identical and $m_{c,A}$ floats freely. Conversely, if Model A is true and Model B permits $f_{\rm cool}=1$, Model B nests Model A identically in matched-mass $(m, \chi_{\rm eff})$, requiring distinct mass spectra or an upper bound $f_{\rm cool}<1$ to rule out Model B.)*

**Table 5E — Template-Free Mass–Spin Observables (Matched Birth Mass $15\,M_\odot$, LVK-O4 / ET-CE):**
*(Non-parametric Pearson correlation $\rho(\ln m_{\rm obs}, |\chi_{\rm eff,obs}|)$ and low-mass spin excess $P(|\chi_{\rm eff,obs}| > \chi_{\rm thr} \mid m_{\rm obs} < 12\,M_\odot)$ with $\chi_{\rm thr}=0.25$ [LVK] / $0.15$ [ET]; $N_{\rm lo}$ [$N_{\rm tot}$] is the exact binomial low-mass [total] catalog size to reject Model A at $p<0.01$ with $90\%$ power when uncooled Model B is true.)*

| Accretion | $f_{\rm core}$ | $\rho_A$ (LVK / ET) | $\rho_B(f_{\rm cool}=0)$ (LVK / ET) | $P_A(\mid m<12)$ (LVK / ET) | $P_B(f_{\rm cool}=0 \mid m<12)$ (LVK / ET) | Template-free $N_{\rm lo}$ [$N_{\rm tot}$] (LVK / ET) |
|---|---:|---:|---:|---:|---:|---:|
| None ($z_{\rm cut}=30$) | 0.00 | 0.000 / 0.000 | 0.000 / 0.000 | 0.034 / 0.000 | 0.404 / 0.597 | **12 [34] / 3 [9]** |
| None ($z_{\rm cut}=30$) | 0.50 | +0.239 / +0.361 | +0.022 / +0.026 | 0.127 / 0.177 | 0.412 / 0.604 | **29 [132] / 15 [70]** |
| Mod. ($z_{\rm cut}=10$) | 0.00 | +0.356 / +0.551 | +0.115 / +0.142 | 0.034 / 0.000 | 0.404 / 0.597 | **12 [46] / 3 [12]** |
| Mod. ($z_{\rm cut}=10$) | 0.50 | +0.277 / +0.397 | +0.070 / +0.085 | 0.129 / 0.181 | 0.412 / 0.604 | **29 [169] / 17 [103]** |
| Strong ($z_{\rm cut}=7$) | 0.00 | +0.478 / +0.623 | +0.180 / +0.214 | 0.034 / 0.000 | 0.404 / 0.597 | **12 [53] / 3 [14]** |
| Strong ($z_{\rm cut}=7$) | 0.50 | +0.329 / +0.439 | +0.105 / +0.125 | 0.132 / 0.187 | 0.412 / 0.604 | **32 [209] / 17 [116]** |

---

## Benchmarks, Null Tests & Convergence

1. **Bardeen (1970) exact Kerr spin-up & retrograde-to-prograde relations:** For $\chi_0=0$ ($M/M_0\in[1.0, 2.40]$), ODE reproduces $M/M_0 = \sqrt{6/r_{\rm ISCO}(\chi)}$ to max abs error **`8.67e-9`**. For arbitrary prograde initial spins $\chi_0 \in \{10^{-3}, 0.3, 0.65, 0.9\}$ at $M_i \in \{15, 22, 30\}\,M_\odot$ ($z_{\rm cut}=10$), the closed-form map agrees with direct `solve_ivp` integration to **`7.09e-9`**. For signed retrograde-to-prograde evolution ($a_0 \in \{-0.95, -0.636, -0.3\}$), `r_ISCO_signed(a_f) = r_ISCO_signed(a_0) exp(-2 Lambda_disk)` agrees with `solve_ivp` to **`5.43e-9`**.
2. **HBR16 (`arXiv:1605.01938`), BMR12 (`arXiv:1206.3803`, Eq. 18) & LZ11 (`arXiv:1108.2009`) benchmarks:** $a_{\rm fin}(q=1, 0, 0) = 0.68646$ (exact 5-digit match); radiated GW energy fraction $E_{\rm rad}/M$ at $q=1$ reproduces `0.04827` (spinless), `0.09948` (extremal aligned), and `0.03120` (extremal anti-aligned) exactly; LZ11 recoil fit reproduces the `3677.76 km/s` pure superkick ($\theta=90^\circ$) and `4915.1 km/s` peak hangup-superkick ($\theta=51^\circ$).
3. **Exact closed-form $\chi_{\rm eff}$ convolution & accretion numerical upgrades:** Analytic `erf`/`exp` Gaussian-convolved trapezoidal kernel matches 20,001-point quadrature to **`7.27e-7`** (zero MC noise). Integrating the accretion ODE directly on all 402 mass cell edges with conservative finite-volume advection eliminates both the original 25-node interpolation error (`max |Δ ln M_f| = 0.096` at $z_{\rm cut}=7$) and picket-fence aliasing where $d\ln M_f/d\ln M_i > 1$ (up to $5.1\times$ at $z_{\rm cut}=7$).
4. **Exact zero-separation null tests:** $p_B = p_A$ gives $D_{\rm KL} = 0.00$, $N_{\rm det}^{90} = \infty$, $P(\mathcal{B}>10) = 0.00$. Matched-birth-mass Model B at $f_{\rm cool}=1$ yields exact max $D_{\rm KL} = 0.00$ (`N90 = inf`) across all accretion regimes and $f_{\rm core}\in\{0, 0.25, 0.5\}$.
5. **Small-$N$ exact finite-$N$ MC vs CLT verification (20,000 catalogs):** At $f_{\rm core}=f_{\rm cool}=0$, mass-only CLT $N_{\rm det}^{90} = 4.78/4.86/5.07$ (LVK none/moderate/strong) and $4.49/4.59/4.81$ (ET) match exact discrete MC thresholds $N_{\rm MC}^{90} = 5/5/6$ (LVK, $P(\mathcal{B}>10) \ge 0.909$ at $\lceil N_{\rm CLT}^{90} \rceil$) and $5/5/5$ (ET, $P \ge 0.906$); spin-only $(0,0)$ CLT $9.1/19.2/43.2$ (LVK) and $1.6/4.5/9.3$ (ET) match $N_{\rm MC}^{90} = 10/20/45$ and $2/5/10$.
6. **Monte Carlo replication convergence ($N_{\rm det}=100$, ET/CE, moderate accretion, $f_{\rm core}=0.1, f_{\rm cool}=0$):** $N_{\rm rep} = 50 \to 200 \to 800 \to 3200$ yields $\mathbb{E}[\ln\mathcal{B}] = 237.28 \pm 2.02 \to 239.11 \pm 0.88 \to 237.98 \pm 0.45 \to 237.94 \pm 0.22$ (**0.016% drift** from 800 to 3200).
7. **Grid, orientation & edge-truncation convergence:**
   - $(n_m, n_\chi) = (201,121) \to (401,241) \to (801,481)$ at ET/CE ($\sigma=0.02$): $D_{\rm KL,mass}^{\rm none} = 1.1953 \to 1.1958 \to 1.1960$ (**0.012% shift**), $D_{\rm KL,mass}^{\rm strong} = 0.94864 \to 0.94886 \to 0.94890$ (**0.004% shift**), $D_{\rm KL,spin}(0 \text{ vs } 0.636) = 2.076540 \to 2.076540 \to 2.076540$ ($<10^{-9}$ shift).
   - Spin-magnitude grid $n_a = 51 \to 101$: ET none $(0.5, 0.5)$ spin $N_{90} = 58.30 \to 58.23$ (**0.11% shift**), joint $3.701 \to 3.700$ (**0.02% shift**); LVK strong matched-mass $(0, 0.9)$ spin $1506.0 \to 1505.8$ (**0.02% shift**).
   - 2g orientation sampling $n_{\rm iso} = 2000 \to 10000$: ET strong $(0.5, 0.5)$ spin $N_{90} = 138.88 \to 138.95$ (**0.05% shift**), joint $4.102 \to 4.103$ (**0.01% shift**).
   - Observation-domain edge check: extending observable mass range from $[1, 100]\,M_\odot$ to $[0.5, 200]\,M_\odot$ shifts no-accretion mass-only $N_{90}$ by $3\%$ in LVK (`4.78 -> 4.63`) and $0.4\%$ in ET/CE (`4.49 -> 4.47`).

## Reproduction

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 solve_pc009008.py
```
Runtime: ~179 s on 1 CPU core, `<1 GB` RAM. Outputs: `results_main.json`, `fig1_spin_distinguishability_map.png`, `fig2_accretion_and_redshift.png`, `fig3_robustness_and_selection.png`.

## Limitations & Weakest Step

1. **Mass-scale gap & phenomenological templates (weakest step):** Concrete lattice-calibrated Q-ball PBHs (`arXiv:2511.17075`) form at $10^{-15}$–$5\times 10^{-12}\,M_\odot$, not $1$–$100\,M_\odot$. Moreover, the uncooled Q-ball spin PDF $\mathrm{Beta}(3.5,2.0)$ and Bondi–Eddington prefactor (`0.016 * (M/M_sun) * ((1+z)/20)^-1`, capped at $\dot{m}\le 10$) are simplified parameterizations; in particular, $z_{\rm cut}=7$ exhibits illustrative runaway growth ($M_i=31.6\,M_\odot \to M_f=8{,}041\,M_\odot$, $\Lambda=5.538$) ignoring CMB accretion limits. Prograde Bardeen–Petterson alignment is assumed in the primary grid, though Table 5A shows 50% retrograde initial disks alter $N_{\rm det}^{90}$ by $\le 16\%$ (LVK) / $\le 7\%$ (ET/CE).
2. **Equal-mass baseline & no full detector selection / ABH foreground:** The primary 2D grid assumes equal-mass pairings (random-pairing and capture-weighted 2g sensitivities in Tables 3C and 5C) and uniform detectability across $[1,100]\,M_\odot$ and $[0, z_{\max}]$. As Table 5B shows, LVK-like mass-dependent detection volume ($V_{\rm det}\propto m^{2.2}\exp[-(m/70\,M_\odot)^2]$) suppresses Model B's $1$–$5\,M_\odot$ excess and increases LVK mass-only $N_{\rm det}^{90}$ to `15.2–71.8` and strong-accretion $(0,0.9)$ spin-only to `841.9`. Full SNR selection functions, unequal-mass population inference, and astrophysical BH foregrounds remain open.
3. **No microlensing light-curve / parallax discriminator:** Focuses on GW population observables $(m, \chi_{\rm eff}, z)$; microlensing sensitivity is left outside this study.
4. **Non-uniqueness of clustering:** `arXiv:2506.11290`'s $t^{-45/14}$ scaling distinguishes *clustered* vs *Poisson* PBHs, not Q-balls from non-Gaussian horizon-reentry clusters.
