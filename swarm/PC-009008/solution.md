# PC-009008: Parametric Population Signatures Distinguishing Horizon-Reentry vs Scalar-Lump PBH Formation Mechanisms

## Scope & Honest Framing (`partial`)

This study provides a **quantitative parametric distinguishability analysis** in an overlapping stellar-mass GW window ($m \in [1, 100]\,M_\odot$) comparing:
- **Model A (horizon-reentry collapse):** negligible birth spin ($a_{*,0} = 10^{-3}$), evolved through thin-disk Bondi–Salpeter accretion spin-up (`arXiv:2003.02778` Eq. 3.6–3.7) and a fraction $f_{\rm core}\in[0, 0.5]$ of dynamical 1g+1g$\to$2g mergers from **spinless** 1g+1g parents without subsequent post-merger accretion spin-up (`arXiv:1605.01938` HBR16 final spin; mechanism from `arXiv:2609.01331`), with a re-centered critical-collapse + log-normal mass template ($\psi_A(m)\propto (m/m_0)^{1/\gamma}\exp[-\ln^2(m/m_0)/(2\sigma^2)]$, $\gamma=0.36$, $\sigma=0.6$, $m_0 = m_c e^{-\sigma^2/\gamma} = 5.518\,M_\odot$ so the mode in $\ln m$ sits exactly at $m_c=15\,M_\odot$; geometric mean $14.98\,M_\odot$).
- **Model B (subhorizon scalar-lump / Q-ball template):** spin mixture $(1-f_{\rm cool})\,\mathrm{Beta}(3.5, 2.0)$ (mean $\bar{a}_* = 0.636$, matching uncooled matter-like assembly in `arXiv:2106.03237`) plus cooled fraction $f_{\rm cool}\in[0,1]$ at $a_* = 10^{-3}$ (scalar-radiation cooling, `arXiv:2106.03237`), with a broken-power-law mass template ($\psi_B(m)\propto (m/m_c)^{+5/6}$ for $m\le m_c$, $(m/m_c)^{-5/2}$ for $m>m_c$, mode $m_c=15\,M_\odot$, geometric mean $8.72\,M_\odot$) rescaled from the lattice-calibrated Q-ball derivation of Kasuya et al. (`arXiv:2511.17075`, Eqs. 60–61; formation rates $\beta_f(M)$ in Eqs. 58–59).
- **Observable 3 (redshift evolution):** clustered PBH merger rate $\mathcal{R}_{\rm cl}(z)\propto t(z)^{-45/14}$ for $t>t_{\rm sup}$ (`arXiv:2506.11290`, Eq. 26) vs canonical isolated Poisson $\mathcal{R}_{\rm P}(z)\propto t(z)^{-34/37}$ across 3G redshift horizons $z_{\max}\in[1,30]$.

**Critical disclosure (why `partial`):** Concrete lattice-calibrated gauge-mediated SUSY Q-ball PBHs (`arXiv:2511.17075`) sit at **asteroid masses ($10^{-15}$–$5\times 10^{-12}\,M_\odot$)**, outside current GW bands, and `arXiv:2506.11290`'s clustered redshift scaling applies to *any* initially clustered PBH model (not uniquely Q-balls). Thus, the $1$–$100\,M_\odot$ comparison below establishes **model-agnostic parametric distinguishability thresholds** rather than a first-principles simulation of a stellar-mass Q-ball cosmology. It also does not include microlensing cadence/parallax light-curve tests or astrophysical foreground (ABH) contamination.

---

## Summary of Quantitative Findings

Using exact noise-convolved population densities on $[1,100]\,M_\odot \times [-1,1]$ ($n_m=401, \Delta\ln m=0.0115 < 0.02$; $n_\chi=241, \Delta\chi=0.00833$) for **LVK-O4-like** ($\sigma_{\ln m}=0.15, \sigma_{\chi_{\rm eff}}=0.12$) and **ET/CE-like** ($\sigma_{\ln m}=0.02, \sigma_{\chi_{\rm eff}}=0.02$) measurement errors, we compute the exact expected per-event log-Bayes factor $D_{\rm KL}(p_A \| p_B)$ and required catalog size $N_{\rm det}^{90}$ for $P(\ln\mathcal{B}_{A/B} > \ln 10) \ge 0.90$ (CLT formula verified against Monte Carlo):

1. **Spin-only discrimination survives *except* along a diagonal degeneracy ridge shifting with accretion** ([fig1_spin_distinguishability_map.png](file://fig1_spin_distinguishability_map.png)):
   - **No accretion ($z_{\rm cut}=30$):** Uncooled Q-balls vs spinless horizon-reentry PBHs ($f_{\rm core}=f_{\rm cool}=0$) separate in just **$N_{\rm det}^{90} = 9.1$** events (LVK-O4) and **$1.6$** (ET/CE). However, along the **dynamical-capture vs radiative-cooling ridge $f_{\rm core} \approx 1 - f_{\rm cool}$**, $N_{\rm det}^{90}$ explodes to **$5{,}608$** ($f_{\rm core}=0.5, f_{\rm cool}=0.5$), **$8{,}263$** ($0.25, 0.75$), and **$\infty$** ($0, 1$) in LVK-O4 (**$407.7, 404.8, \infty$** in ET/CE; `660` at `(0.10, 0.90)` in `fig1`).
   - **Thin-disk accretion ($z_{\rm cut}=10, \lambda=1$, transition $M(\chi\ge 0.5)=25.1\,M_\odot$; `7.9%` exit $>100\,M_\odot$):** Because peak-matched Model A ($m_{\rm peak}=15\,M_\odot$) straddles $M_{\rm trans}=25.1\,M_\odot$, accretion alone lifts $N_{\rm det}^{90}$ ($f_{\rm core}=f_{\rm cool}=0$) by **$2.1\times$–$2.9\times$** to **$18.8$** (LVK-O4) and **$4.6$** (ET/CE). The worst-case degeneracy shifts diagonally to $(f_{\rm core}=0, f_{\rm cool}=0.9)$ (**$550.0$ / $214.6$**), $(0.25, 0.50)$ (**$696.8$ / $117.4$**), $(0.25, 0.75)$ (**$532.4$ / $190.8$**), and $(0.50, 0.50)$ (**$1{,}427$ / $403.5$**).
   - **Strong accretion ($z_{\rm cut}=7, \lambda=1$, $M(\chi\ge 0.5)=15.8\,M_\odot$; `33.4%` exit $>100\,M_\odot$; illustrative runaway $\Lambda=5.538$, e.g. $M_i=31.6\,M_\odot \to M_f=8{,}041\,M_\odot$ ignoring CMB accretion bounds):** Pushes surviving BHs above $\sim 16\,M_\odot$ to $\chi_{\max}=0.998$, yielding **$N_{\rm det}^{90} = 43.2$** ($f_{\rm core}=0$) to **$427.1$** ($f_{\rm core}=0.5$) in LVK-O4 (**$9.4$–$99.9$** in ET/CE) against uncooled Q-balls. Against strongly cooled Q-balls ($f_{\rm cool}=0.9$), strong accretion drops $N_{\rm det}^{90}$ from `550.0 / 214.6` (moderate) back down to **$71.2$ / $39.0$** (`29.8 / 10.6` at $f_{\rm cool}=1$).
2. **Peak-matched mass-function shape:** With both models mode-matched at $m_c=15\,M_\odot$ (note Model A has geometric mean $14.98\,M_\odot$ vs Model B's $8.72\,M_\odot$ due to asymmetric tails), mass-only **$N_{\rm det}^{90} = 21.5$ / $19.9$** (no accretion), **$13.3$ / $12.4$** (moderate), and **$10.6$ / $9.8$** (strong) for LVK-O4 / ET-CE. Across the full $(f_{\rm core}, f_{\rm cool})$ grid, **joint (mass+spin) $N_{\rm det}^{90}$** spans **$1.54$–$31.52$** (`none`), **$1.67$–$26.33$** (`moderate`), and **$1.95$–$10.20$** (`strong`) for **ET/CE** (overall **`1.54–31.52`**), and **$6.45$–$21.50$**, **$5.85$–$17.71$**, and **$5.80$–$11.88$** for **LVK-O4** (overall **`5.80–21.50`**). *Caveat:* Mass-only separation still reflects the assumed power-law vs log-normal tail shape, so spin-only and redshift evolution remain the conservative discriminators when mass functions are phenomenologically matched.
3. **Clustered merger-rate redshift scaling (`2506.11290` vs Poisson)** ([fig2_accretion_and_redshift.png](file://fig2_accretion_and_redshift.png)): Shape-only $N_{\rm det}^{90}$ is **minimized at $z_{\max} \approx z_{\rm sup}$** ($43.0$ events at $z_{\rm sup}=z_{\max}=2$; $16.6$ at $5$; $9.9$ at $10$). Extending $z_{\max} \gg z_{\rm sup}$ *dilutes* the test with the identical high-$z$ $t^{-34/37}$ regime unless events at $z \le z_{\rm sup}$ are analyzed specifically (e.g., $z_{\rm sup}=2$: $N_{\rm det}^{90}$ rises from $43.0$ at $z_{\max}=2$ to $200.0$ at $z_{\max}=10$ and $426.4$ at $z_{\max}=30$). If $z_{\rm sup}=0.5$, distinguishing the slope from Poisson requires $914$ events even at $z_{\max}=1$ and $>10^4$ at $z_{\max}\ge 5$.

---

## Tables

### Table 1: Spin-Only $N_{\rm det}^{90}$ (BF $> 10$, 90% prob.) — LVK-O4 / ET-CE

| Accretion | $f_{\rm core}$ | $f_{\rm cool}=0.00$ | $f_{\rm cool}=0.50$ | $f_{\rm cool}=0.75$ | $f_{\rm cool}=0.90$ | $f_{\rm cool}=1.00$ |
|---|---:|---:|---:|---:|---:|---:|
| None ($z_{\rm cut}=30$) | 0.00 | 9.1 / 1.6 | 20.9 / 3.2 | 52.5 / 7.0 | 187.4 / 18.6 | $\infty$ / $\infty$ |
| None ($z_{\rm cut}=30$) | 0.25 | 30.1 / 8.9 | 181.0 / 41.5 | 8263 / 404.8 | 201.9 / 51.9 | 50.7 / 7.7 |
| None ($z_{\rm cut}=30$) | 0.50 | 94.3 / 30.6 | 5608 / 407.7 | 134.3 / 39.4 | 43.3 / 11.7 | 20.3 / 4.2 |
| Mod. ($z_{\rm cut}=10, \lambda=1$) | 0.00 | 18.8 / 4.6 | 59.0 / 12.8 | 268.4 / 52.9 | 550.0 / 214.6 | 104.0 / 28.7 |
| Mod. ($z_{\rm cut}=10, \lambda=1$) | 0.25 | 50.4 / 14.7 | 696.8 / 117.4 | 532.4 / 190.8 | 88.4 / 27.0 | 33.4 / 7.8 |
| Mod. ($z_{\rm cut}=10, \lambda=1$) | 0.50 | 153.4 / 49.5 | 1427 / 403.5 | 91.2 / 28.8 | 34.3 / 9.6 | 17.4 / 4.3 |
| Strong ($z_{\rm cut}=7, \lambda=1$) | 0.00 | 43.2 / 9.4 | 156.6 / 32.4 | 167.2 / 86.3 | 71.2 / 39.0 | 29.8 / 10.6 |
| Strong ($z_{\rm cut}=7, \lambda=1$) | 0.25 | 120.0 / 27.3 | 603.2 / 214.0 | 103.2 / 51.3 | 39.4 / 15.0 | 19.8 / 6.2 |
| Strong ($z_{\rm cut}=7, \lambda=1$) | 0.50 | 427.1 / 99.9 | 286.8 / 141.7 | 54.6 / 20.1 | 24.8 / 7.8 | 13.9 / 4.1 |

*Out-of-window accreted fractions (`M_f > 100 M_sun`, dropped and renormalized inside $[1, 100]\,M_\odot$, NOT clamped):* `none`: `0.000`, `moderate`: `0.0791`, `strong`: `0.3340`.

### Table 2: Redshift-Evolution Shape-Only $N_{\rm det}^{90}$ (`t^{-45/14}` vs `t^{-34/37}`)

| $z_{\max}$ | $z_{\rm sup}=0.5$ | $z_{\rm sup}=1.0$ | $z_{\rm sup}=2.0$ | $z_{\rm sup}=5.0$ | $z_{\rm sup}=10.0$ |
|---:|---:|---:|---:|---:|---:|
| 1 | 913.5 | 111.7 | 111.7 | 111.7 | 111.7 |
| 2 | 3535.1 | 246.2 | 43.0 | 43.0 | 43.0 |
| 5 | 13692.2 | 905.3 | 100.6 | 16.6 | 16.6 |
| 10 | 27994.2 | 1836.5 | 200.0 | 24.5 | 9.9 |
| 20 | 47348.2 | 3096.6 | 335.2 | 40.5 | 13.2 |
| 30 | 60393.5 | 3945.3 | 426.4 | 51.4 | 16.8 |

*(Note: when $z_{\max} \le z_{\rm sup}$, every event lies in the perturbed $t^{-45/14}$ regime, so columns become identical.)*

---

## Benchmarks, Null Tests & Convergence

1. **Bardeen (1970) exact Kerr spin-up relation:** For $M/M_0 \in [1.0, 2.40]$ ($\chi_0=0, \chi_{\max}=0.99999$), ODE integration reproduces $M/M_0 = \sqrt{6/r_{\rm ISCO}(\chi)}$ with max abs error **`8.67e-9`** (`1.53e-11` at $M/M_0\le 1.50$, `2.11e-10` at $\le 2.00$).
2. **Accretion transition (`arXiv:2003.02778` Model I):** $z_{\rm cut}=30$: non-spinning everywhere ($\chi(31.6\,M_\odot)=0.001$); $z_{\rm cut}=15$: transition $M(\chi\ge 0.5)=50.1\,M_\odot$; $z_{\rm cut}=10$: **$M(\chi\ge 0.5)=25.1\,M_\odot$** ($\chi(31.6)=0.924$, matching `2003.02778` $\mathcal{O}(30\,M_\odot)$); $z_{\rm cut}=7$: $15.8\,M_\odot$ ($\chi(31.6)=0.998$).
3. **HBR16 (`arXiv:1605.01938`) final-spin benchmark:** $a_{\rm fin}(q=1, a_1=a_2=0) = 0.68646$ (exact 5-digit match to reference `0.68646`). Isotropic spinless 1g+1g ($q\in[0.5,1]$) gives median 2g spin `0.675` (range `[0.623, 0.686]`).
4. **Zero-separation null test ($p_B = p_A$):** $D_{\rm KL} = 0.00$, $\mathbb{E}[\ln\mathcal{B}] = 0.00 \pm 0.00$ at $N_{\rm det}=100, 500$, $P(\mathcal{B}>10) = 0.00$. Exact corner $(f_{\rm core}=0, f_{\rm cool}=1)$ with no accretion reproduces $N_{\rm det}^{90}=\infty$.
5. **Monte Carlo convergence ($N_{\rm det}=100$, ET/CE, $z_{\rm cut}=10, f_{\rm core}=0.1, f_{\rm cool}=0$):** $N_{\rm rep} = 50 \to 200 \to 800 \to 3200$ yields $\mathbb{E}[\ln\mathcal{B}] = 172.91 \pm 1.69 \to 169.04 \pm 0.97 \to 169.37 \pm 0.49 \to 169.34 \pm 0.25$ (**0.02% drift** between 800 and 3200).
6. **Grid convergence $(n_m, n_\chi)$ at ET/CE ($\sigma=0.02$):** `(201,121)` $\to$ `(401,241)` $\to$ `(801,481)` gives $D_{\rm KL,mass} = 0.2763 \to 0.2763 \to 0.2764$ (**0.04% shift**) and $D_{\rm KL,spin}(0 \text{ vs } 0.636) = 2.0758 \to 2.0765 \to 2.0767$ (**0.01% shift**).

## Reproduction

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-009008/solve_pc009008.py
```
Runtime: ~32 s on 1 CPU core, `<1 GB` RAM. Outputs: `results_main.json`, `fig1_spin_distinguishability_map.png`, `fig2_accretion_and_redshift.png`.

## Limitations & Weakest Step

1. **Mass-scale gap & phenomenological templates (weakest step):** Concrete lattice-calibrated Q-ball PBHs (`arXiv:2511.17075`) form at $10^{-15}$–$5\times 10^{-12}\,M_\odot$, not $1$–$100\,M_\odot$. Moreover, our uncooled Q-ball spin PDF $\mathrm{Beta}(3.5,2.0)$ and Bondi-Eddington prefactor (`0.016 * (M/M_sun) * ((1+z)/20)^-1`, capped at $\dot{m}\le 10$) are simplified parameterizations; in particular, `z_cut=7` exhibits illustrative runaway growth (`M_i=31.6 M_sun -> M_f=8041 M_sun`, $\Lambda=5.538$, $254\times$) ignoring CMB accretion limits.
2. **2g spin assumption:** `f_core` 2g remnants are generated from **spinless** 1g+1g parents without subsequent post-merger accretion spin-up (representing early core collapse / neglecting post-merger accretion).
3. **Equal-mass pairing & no astrophysical foreground / selection function:** $\chi_{\rm eff}$ uses symmetric equal-mass pairing $(a_1\cos\theta_1+a_2\cos\theta_2)/2$ and assumes uniform detectability across $[1,100]\,M_\odot$ and $[0, z_{\max}]$ (omitting mass/redshift-dependent SNR selection bias and ABH populations).
4. **No microlensing light-curve / parallax discriminator:** Focuses on GW population observables $(m, \chi_{\rm eff}, z)$; microlensing sensitivity is left outside this study.
5. **Non-uniqueness of clustering:** `arXiv:2506.11290`'s $t^{-45/14}$ scaling distinguishes *clustered* vs *Poisson* PBHs, not Q-balls from non-Gaussian horizon-reentry clusters.
