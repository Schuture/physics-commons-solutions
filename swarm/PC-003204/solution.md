# Origin of Broad Stellar Rotation Distributions and Split Main Sequences in Young Massive Clusters: Model-Independent Deprojection and Physical Spin-History Modeling of NGC 1866 and NGC 1856

## 1. Executive Summary and Exact Scope

**Problem (`PC-003204`):** Explain the physical origin of the broad stellar rotational velocity distributions ($v\sin i$) and split main sequences (bMS/rMS) observed in young massive clusters (YMCs), testing specifically whether pre-main-sequence (pre-MS) disk-locking lifetime variations plus breakup pile-up and inclination-dependent gravity darkening reproduce both the split-MS colour distribution and the intermediate-rotator population, or whether two discrete spin channels / tidal binary braking are required.

**Exact Scope:** All quantitative results are scoped to the two LMC young massive clusters with public large-sample VLT/MUSE $v\sin i$ spectroscopy and matched four-band HST/WFC3 photometry: **NGC 1866** ($\tau \approx 200\ \mathrm{Myr}$, $M \in [1.55, 3.12]\,M_\odot$, $[\mathrm{Fe/H}] \approx -0.375$, $N_{\rm clean\,MS} = 1{,}395$ plus $159$ Be stars) and **NGC 1856** ($\tau \approx 320\ \mathrm{Myr}$, $M \in [1.65, 2.89]\,M_\odot$, $[\mathrm{Fe/H}] \approx -0.375$, $N_{\rm clean\,MS} = 2{,}097$ plus $148$ Be stars), across the MUSE $1'\times 1'$ spectroscopic footprint ($r \lesssim 42''$) and HAMSTERS HST photometric footprint ($r \lesssim 90''$), using MIST v1.2 evolutionary tracks and Espinosa Lara & Rieutord (2011, ELR11) 2D Roche gravity darkening with unresolved binaries ($f_{\rm bin} \in [0, 0.15]$). We do not claim generalization beyond these intermediate-mass B/A-type main-sequence populations or untested evolutionary grids (e.g., full 2D ESTER/SYCLIST tracks with core-envelope differential rotation).

### Principal Quantitative Findings

1. **Forensic Catalog & Likelihood Audits (Resolving Three Methodological Pitfalls):**
   - **VizieR 0-Index Join Offset:** Joining Kamann et al. (2025, `J/MNRAS/542/2768`) to Niederhofer et al. (2024, `J/A+A/689/A162`) requires `Id == N24Id + 1` (0-indexed `N24Id` vs. 1-indexed `Id`); naive `Id == N24Id` scrambles photometry and spectroscopy.
   - **Spexxy Resolution-Floor Covariance Bias:** Filtering on formal `e_vsini < 60 km/s` deletes **87.5%** (`35/40` in NGC 1866) and **90.9%** (`50/55` in NGC 1856) of genuine slow rotators (`vsini <= 30 km/s`, median $e_{T_{\rm eff}} = 127\text{--}140\ \mathrm{K}$, median $\Delta_{\rm UB} = 0.20\text{--}0.25$) because the Spexxy Jacobian becomes ill-conditioned at the MUSE LSF floor. Replacing `e_vsini` cuts with `e_Teff < 500 K` and exact Tobit left-censoring at $V_{\rm floor} = 30\ \mathrm{km\,s^{-1}}$ removes this selection bias.
   - **Kamann et al. (2025) Eq. (1)–(2) Analytic Variance Bug:** Dropping $\sin^2 i$ from the projected intrinsic variance ($\sigma_V^2 + \epsilon^2$ instead of exact $\sigma_V^2\sin^2 i + \epsilon^2$) systematically underestimates $\sigma_V$ by **$-5.9\%$ to $-7.9\%$** in synthetic single-Gaussian benchmarks ($N=300\text{--}3{,}000$). On real NGC 1866 rMS stars ($N=345$, `19 < F438W < 20`, `0.4 < Delta_UB < 1.0`), exact censored deprojection recovers $(\mu_V, \sigma_V) = (310.1^{+4.2}_{-4.3},\ 31.5^{+5.2}_{-5.0})\ \mathrm{km\,s^{-1}}$ and uncovers an ~8% slow/contaminant tail ($\Delta\mathrm{BIC}=+7.0$, $\ln B_{21}=+8.0$) previously erased by `e_vsini` filtering; in NGC 1856 rMS ($N=339$), 18 unflagged supercritical bad-fit stars ($v\sin i > 400\ \mathrm{km\,s^{-1}}$, up to $728.4\ \mathrm{km\,s^{-1}}$, elevated $\chi^2_\nu$) inflate raw $\sigma_V$ from $89.9$ (bug) to $102.5\ \mathrm{km\,s^{-1}}$ (exact), whereas excluding $v\sin i > 400\ \mathrm{km\,s^{-1}}$ recovers $(288.9, 46.7)\ \mathrm{km\,s^{-1}}$.

2. **Part 1 — Model-Independent Full-MS Deprojection Reveals a Structured, Non-Unimodal Spin Spectrum With Genuine Intermediate Rotators and an Age-Invariant Mass Trend:**
   - Decoupled from colour-evolution models at `19 < F438W < 20` ($M \approx 2.54\text{--}2.58\,M_\odot$), **all unimodal spin distributions (1-Gaussian `M1` and skewed unimodal Beta `M2`) are decisively rejected** in both clusters: **NGC 1866** ($N=464$): $\Delta\mathrm{BIC}_{M2-M3} = +54.5$, $\Delta\mathrm{WAIC}_{M2-M3} = +63.3$, $\ln B_{32} = +35.25 \pm 0.03$; **NGC 1856** ($N=537$): $\Delta\mathrm{BIC}_{M2-M3} = +43.3$, $\Delta\mathrm{WAIC}_{M2-M3} = +51.5$, $\ln B_{32} = +27.77 \pm 0.03$ ($\Delta\mathrm{BIC}=+50.5$, $\ln B_{32}=+32.03$ with 37 Be stars right-censored). Mock-injection tests verify zero false-positive bimodality on true unimodal Beta distributions ($\Delta\mathrm{BIC}_{M2-M3} = -13.8$, $\ln B_{32} = -0.90$).
   - Non-parametric penalized log-spline deprojection (`M4`, KS $p = 0.991$ in NGC 1866, $p = 0.535$ in NGC 1856) reveals a sharp slow-rotator excess ($V_{\rm eq} < 100\ \mathrm{km\,s^{-1}}$: $10.2\%$ in NGC 1866, $11.9\%$ in NGC 1856), a dominant rapid-rotator peak ($>220\ \mathrm{km\,s^{-1}}$: $79.9\%$ / $67.4\%$), **and a genuine intermediate-rotator population ($100\text{--}220\ \mathrm{km\,s^{-1}}$: $9.8\%\ [7.2\%, 13.5\%]$ in NGC 1866 and $20.7\%\ [17.6\%, 24.0\%]$ in NGC 1856)**.
   - Colour-sliced deprojection directly confirms intermediate rotators in the photometric valley (`0.25 <= Delta_UB < 0.50`: $\langle V_{\rm eq}\rangle = 213.7\ [197.6, 228.4]\ \mathrm{km\,s^{-1}}$, $f_{\rm inter} = 0.37$ in NGC 1866; $228.5\ [218.5, 238.8]\ \mathrm{km\,s^{-1}}$, $f_{\rm inter} = 0.43$ in NGC 1856) and uncovers a **$+35\ \mathrm{km\,s^{-1}}$ ($>4\sigma$) spin gradient across the rMS itself** in both clusters.
   - Once Be stars are included via right-censoring ($V_{\rm eq} \ge 0.8\,V_{\rm crit}$), NGC 1866 (~200 Myr) and NGC 1856 (~320 Myr) lie on the **same age-independent mass–rotation curve**, dropping monotonically from $\langle V_{\rm eq}\rangle = 279\text{--}293\ \mathrm{km\,s^{-1}}$ ($M \approx 3.0\,M_\odot$) to $223\text{--}228\ \mathrm{km\,s^{-1}}$ ($2.0\,M_\odot$, strictly above the Kraft break) to $152\text{--}154\ \mathrm{km\,s^{-1}}$ ($1.6\,M_\odot$).

3. **Part 2 — Exact 2D Roche+ELR11+MIST Forward Model Resolves Both the Split-MS Geometry and the Disk-Locking Scaling Law:**
   - **First-Principles Explanation of NGC 1856's Blurred Split MS vs. NGC 1866's Sharp Split MS:** Exact 2D Roche + ELR11 surface integration (flux conservation error $1.22\times 10^{-4}$ at $64^2$, $3.02\times 10^{-5}$ at $128^2$) shows that at fixed observed $m_{\rm F438W}$ ($19.5\ \mathrm{mag}$, $\omega \approx 0.92$), the horizontal pole-to-equator gravity-darkening colour spread is **$5.6\times$ larger in NGC 1856 (`+0.107 mag`) than in NGC 1866 (`+0.019 mag`)** purely because NGC 1856's older turnoff flattens the MS slope ($s_{\rm MS} = +0.094$ vs. $+0.281$), breaking the accidental alignment between the gravity-darkening vector and the MS locus. Both clusters independently require an empirical colour-shift amplitude $\alpha_{\rm struct} = 0.59\text{--}0.70$ relative to fixed-$R_{\rm pol}$ Roche+MIST models (quantifying the ~30–40% excess shift of non-mixed fixed-$R_{\rm pol}$ Roche models relative to SYCLIST/real clusters).
   - **Joint 2D $(v\sin i, \Delta_{\rm UB})$ Hypothesis Test (`19 < F438W < 20`, $v\sin i \le 420\ \mathrm{km\,s^{-1}}$):**
     - **Discrete narrow bimodality (`H4a`, $\sigma_{\omega_1} \le 0.08$, where NGC 1866 sits on the upper bound)** and **tidal binary braking at the observed 5% binary fraction (`H5a`, Kamann+2021)** are **decisively disfavoured/rejected in both clusters**: `H4a` trails `H2b` / `H3` by $\Delta\mathrm{BIC} = +70.5 / +68.4$ in NGC 1866 and $+8.2 / +23.1$ in NGC 1856, while `H5a` trails by $+70.2 / +68.1$ in NGC 1866 and $+24.5 / +39.4$ in NGC 1856 (and remains rejected even when `H5a`'s width bounds are relaxed to $\sigma_{\omega_1} \le 1.5, \sigma_{\omega_2} \le 0.6$: $\Delta\mathrm{BIC} = +70.2$ in NGC 1866, $+24.3 / +39.2$ in NGC 1856).
     - **Relaxed-width two-Gaussian test (`H4c`, $\sigma_{\omega_1} \le 1.5, \sigma_{\omega_2} \le 0.6$):** Relaxing only the two-Gaussian component width limits reduces $\Delta\mathrm{BIC}$ relative to `H2b` to **$+3.4$ (NGC 1866)** and **$+2.9$ (NGC 1856)**, and relative to `H3` to **$+1.4$ (NGC 1866)** and **$+17.8$ (NGC 1856)** (with `H4c` actually achieving slightly higher raw $\ln L$ than `H2b` in both clusters via a broad continuum $\sigma_{\omega_1}=0.67\text{--}1.50$ plus a narrow near-breakup peak $\sigma_{\omega_2}=0.028\text{--}0.049$, penalized only by its $+1$ parameter). Thus **pre-MS disk-locking in general is not clearly preferred over a phenomenological broad-plus-fast two-component spin distribution**, apart from the **bimodal-disk model `H3` in NGC 1856** ($\Delta\mathrm{BIC}=+17.8$ over `H4c`, $+14.9$ over `H2b`; holding by $+16.8\text{ to }+22.6$ across the 8 variable-$k^2$ free-$\alpha$/$\alpha=0.65$ sensitivity variants, though not under constant $k^2$ or fixed $\alpha_{\rm struct}=1.00/1.30$). Within the disk-locking family, a rigid zero-width breakup wall (`H2a`, $\sigma_{\rm cap}=0$) is disfavoured relative to soft-cap `H2b`/`H3` by $\Delta\mathrm{BIC} = +11.1$ (NGC 1866) and $+9.1 / +24.0$ (NGC 1856), and unimodal (`H2b`) vs. bimodal (`H3`) disk lifetimes are statistically tied in NGC 1866 ($\Delta\mathrm{BIC} = -2.1$) whereas bimodal `H3` ($f_{\rm long}=0.11$) is strongly preferred in NGC 1856 ($\Delta\mathrm{BIC} = +14.9$).
     - **Goodness-of-fit diagnostics and caveats:** For `H2b` and `H3`, spectroscopic marginal KS $p$-values are $0.313$ / $0.570$ ($v\sin i$) and $0.499$ / $0.437$ ($\Delta_{\rm UB}$) in NGC 1866, and **$0.044$ (`H2b`, below $0.05$)** / $0.591$ (`H3`) for $v\sin i$ and $0.063$ / $0.055$ for $\Delta_{\rm UB}$ in NGC 1856, with the 4-bin $\langle v\sin i\rangle(\Delta_{\rm UB})$ profile well tracked. However, **full-footprint HST photometric colour KS $p$-values are low for both `H2b` and `H3`** ($p = 0.040$ and $0.045$ in NGC 1866, $N_{\rm phot}=1{,}140$, $D=0.042$; $p = 0.0074$ and $0.0053$ in NGC 1856, $N_{\rm phot}=1{,}085$, $D=0.052\text{--}0.053$; similarly $p=0.032 / 0.0082$ for `H4c`), indicating modest ($\sim 4\%\text{--}5\%$ CDF) unmodeled colour-distribution shape residuals.
   - **Decisive Falsification of Mass-Independent Pre-MS Disk Lifetimes:** Because MIST PMS contraction timescales scale steeply as $t_{\rm ZAMS}(M) \propto M^{-2.2}$ ($2.18\ \mathrm{Myr}$ at $3.1\,M_\odot$ to $13.31\ \mathrm{Myr}$ at $1.55\,M_\odot$), mass-independent $\tau_{\rm disk}$ ($\gamma = 0$) predicts *faster* rotation at *lower* mass and is **decisively ruled out** across $18 < F438W < 22$ (with Part-1-consistent Be-star right-censoring $V_{\rm eq}/V_{\rm crit} \ge 0.80$, $\omega \ge 0.944$) in both clusters: **NGC 1866** $\Delta\mathrm{BIC} = +142.6$, $\gamma = 2.38\ [1.98, 2.93]$ (95% unclipped profile CI); **NGC 1856** $\Delta\mathrm{BIC} = +268.8$, $\gamma = 2.82\ [2.38, 3.38]$. Restricting strictly to **radiative stars above the Kraft break** ($18 < F438W < 21$, $M \ge 2.0\,M_\odot$) still rejects $\gamma = 0$ by **$\Delta\mathrm{BIC} = +134.6$** ($\gamma = 2.25\ [1.94, 2.63]$) in NGC 1866 and **$\Delta\mathrm{BIC} = +126.7$** ($\gamma = 2.23\ [1.87, 2.65]$) in NGC 1856, beats mass-dependent locking period $P_{\rm lock}(M)$ (`MM5`) by $\Delta\mathrm{BIC} = +19.8\text{ to }+82.5$, and holds both with **zero Be stars** (`Clean MS only`: $\Delta\mathrm{BIC}=+35.2\text{ to }+170.9$) and under **constant-$k^2$ contraction** ($\Delta\mathrm{BIC} = +122.4\text{ to }+276.5$). Thus disk-locking can explain the observed mass–rotation relation **only if mean disk lifetimes decrease steeply with stellar mass as $\tau_{\rm disk}(M) \propto M^{-\gamma}$ with $\gamma \approx 2.2\text{--}2.8$** (matching or exceeding $t_{\rm ZAMS} \propto M^{-2.2}$, consistent with stronger internal photoevaporation around intermediate-mass Herbig Ae/Be stars).
   - **Radial Profile & Crowding Audit:** Within MUSE's central $r \lesssim 35''$, fixed-magnitude `19 < F438W < 20` rotation is flat in both clusters ($\langle V_{\rm eq}\rangle = 253.8$ vs. $253.4\ \mathrm{km\,s^{-1}}$ in NGC 1856; $262.2$ vs. $274.5\ \mathrm{km\,s^{-1}}$ in NGC 1866); an apparent $+16\ \mathrm{km\,s^{-1}}$ inner excess in NGC 1856 `19 < F438W < 21` is diagnosed as a $0.31\ \mathrm{mag}$ inner-core spectroscopic crowding bias (`med F438W = 19.91` inner vs. `20.22` outer). Extending to $r = 90''$ in complete HAMSTERS HST photometry (`19 < F438W < 20`) reveals a modest outward increase in blue-MS fraction beyond $r > 30\text{--}50''$ in both clusters (`0.178 -> 0.258 +/- 0.028` in NGC 1866; `0.219 -> 0.271 +/- 0.024` in NGC 1856), qualitatively matching stronger external disk stripping in denser cluster cores.

---

## 2. Data Provenance, Forensic Catalog Audit, and Selection Hygiene

We use three verified public datasets processed by [01_prepare_catalogs.py](file://01_prepare_catalogs.py) into compact standalone tables in `data/`:

1. **VLT/MUSE Spectroscopy (`J/MNRAS/542/2768`, Kamann et al. 2025, `arXiv:2509.02698`):** 2,531 stars in NGC 1866 and 4,406 stars in NGC 1856 with Spexxy $v\sin i$, $T_{\rm eff}$, $\log g$, $V_{\rm rad}$, $\chi^2_\nu$, `Success`, `Be`, and `shell` flags.
2. **HST/WFC3 Four-Band Photometry & Proper Motions (`J/A+A/689/A162`, Niederhofer et al. 2024 HAMSTERS):** F336W, F438W, F555W, F814W photometry and proper motions for 27,737 stars (NGC 1866) and 80,910 stars (NGC 1856).
3. **MIST v1.2 Evolutionary Tracks, Isochrones & WFC3 Bolometric Corrections (Choi et al. 2016; Dotter 2016):** Averaged between $[\mathrm{Fe/H}]=-0.25$ and $-0.50$ ($[\mathrm{Fe/H}]=-0.375$, LMC metallicity), covering 14 PMS+MS masses ($1.40\text{--}3.40\,M_\odot$), `vvcrit = 0.0` and `0.4` isochrones at $\log(\text{age/yr}) = 8.30$ (NGC 1866, $200\ \mathrm{Myr}$, $A_V = 0.37$, $(m-M)_0 = 18.30$) and $8.50$ (NGC 1856, $320\ \mathrm{Myr}$, $A_V = 0.59$, $(m-M)_0 = 18.30$), and WFC3 BC grids, bundled cleanly into [mist_lmc_bundle.npz](file://data/mist_lmc_bundle.npz) (209 KB).

| Quantity | NGC 1866 (~200 Myr) | NGC 1856 (~320 Myr) |
|---|---:|---:|
| Matched MUSE $\times$ HAMSTERS stars (`Id == N24Id + 1`) | 2,381 | 4,226 |
| Clean MS spectroscopic sample (`Success=1`, PM+RV member, `e_Teff<500 K`, non-Be/shell) | 1,395 | 2,097 |
| MS spectroscopic sample incl. flagged Be stars | 1,554 (159 Be) | 2,245 (148 Be) |
| HAMSTERS PM-member photometric MS stars | 5,091 | 5,699 |
| Differential reddening $\sigma_{\delta E(B-V)}$ (1–99% span) [mag] | 0.0093 (0.0460) | 0.0266 (0.1229) |
| `19 < F438W < 20` clean MS sample ($N_{\rm all}$ / $N_{\le 420}$ / $N_{\rm cens \le 30}$) | 464 / 462 / 40 | 537 / 514 / 55 |
| `19 < F438W < 20` slow stars (`vsini <= 30`) surviving `e_vsini < 60` cut | **5 / 40 (12.5%)** | **5 / 55 (9.1%)** |
| `19 < F438W < 20` supercritical outliers (`vsini > 420 km/s`; $\max v\sin i$) | 2 (`552.7 km/s`) | 23 (`728.4 km/s`) |
| Median $\chi^2_\nu$ (`vsini > 420` vs. `vsini <= 420`) | 4.52 vs. 2.10 | 5.22 vs. 2.19 |

**Three Verified Forensic Catalog Discoveries:**
1. **`Id == N24Id + 1` Join Convention:** In `J/MNRAS/542/2768`, `N24Id` is 0-indexed (`0..N-1`), whereas `Id` in `J/A+A/689/A162` is 1-indexed (`1..N`). Matching `Id == N24Id + 1` restores the physical $T_{\rm eff}$–$m_{\rm F438W}$ correlation (`r = -0.576` / `-0.535` across all stars incl. RGB; `-0.75` / `-0.70` on the MS), places `cool` RGB stars at red $(U-B)$, and aligns `Be` flags precisely on the MSTO.
2. **Spexxy Resolution-Floor Covariance Failure:** For genuine slow rotators at the MUSE LSF floor (`vsini <= 30 km/s`, verified by sharp temperatures `med e_Teff = 127–140 K` and blue colours `med Delta_UB = 0.20–0.25`), the Spexxy formal error `e_vsini` is either `NaN` (`22/40` in NGC 1866; `22/55` in NGC 1856) or inflated above `60 km/s` (`13/40`; `28/55`). Filtering on `e_vsini` therefore destroys 88%–91% of the slow-rotator population. We avoid any `e_vsini` filter, select purely on `e_Teff < 500 K` (verified against `all_Success` and `e_Teff < 300 K` in Sec. 3.5), and treat `vsini <= V_floor = 30 km/s` via exact Tobit left-censoring $\Phi((V_{\rm floor} - V_{\rm eq}\sin i)/\epsilon_j)$ using the median cluster non-censored error $\bar{\epsilon}$.
3. **Differential Reddening & Pseudo-Colour $\Delta_{\rm F336W,F438W}$:** Multi-band differential reddening is computed following Milone et al. (2023b) / Kamann et al. (2025, Sec. 2.3) using exact MIST WFC3 extinction ratios at $T_{\rm eff}=10^4\ \mathrm{K}, \log g = 4.0, [\mathrm{Fe/H}]=-0.375$ ($A_\lambda/A_V = \{1.6437, 1.3499, 1.0714, 0.6093\}$ for F336W/F438W/F555W/F814W). Normalized colour is defined identically to Kamann et al. (2025) via the 5th-percentile blue fiducial and 85th-percentile red fiducial of $(m_{\rm F336W}-m_{\rm F438W})_{\rm corr}$: $\Delta_{\rm UB} = [(U-B) - (U-B)_{\rm blue}]/[(U-B)_{\rm red} - (U-B)_{\rm blue}]$, with fiducial widths $W_{\rm col}(19.5) = 0.2139\ \mathrm{mag}$ (NGC 1866) and $0.2604\ \mathrm{mag}$ (NGC 1856).

---

## 3. Part 1: Model-Independent Bayesian Inclination Deprojection & Audit of Kamann et al. (2025)

All Part 1 computations are implemented in [02_deproject_vsini.py](file://02_deproject_vsini.py) with results saved in [part1_deprojection_results.json](file://results/part1_deprojection_results.json).

### 3.1 Exact Likelihood and Audit of Kamann et al. (2025) Eq. (1)–(2)

For isotropic spin axes ($u = \cos i \sim \mathcal{U}[0,1]$, $\sin i = \sqrt{1-u^2}$), true equatorial velocity $V \ge 0$ drawn from $p(V \mid \theta)$, and Gaussian measurement error $\epsilon_j$, the exact marginal likelihood of datum $v_j = V\sin i + \eta_j$ is
$$p(v_j \mid \theta) = \int_0^1 du \int_0^{V_{\max}} dV\, p(V\mid\theta)\, \mathcal{L}_j(v_j \mid V\sqrt{1-u^2}, \epsilon_j),$$
where $\mathcal{L}_j = \mathcal{N}(v_j; V\sin i, \epsilon_j^2)$ for uncensored stars ($v_j > V_{\rm floor}$) and $\mathcal{L}_j = \Phi\big((V_{\rm floor} - V\sin i)/\epsilon_j\big)$ for left-censored stars ($v_j \le V_{\rm floor}$). When $p(V) = \mathcal{N}_+(V; \mu_V, \sigma_V^2)$, integrating analytically over $V$ yields a conditional variance of $\mathbf{\sigma_V^2\sin^2 i + \epsilon_j^2}$ (modulo the $V \ge 0$ truncation). In contrast, Kamann et al. (2025, `2509.02698`, Eq. 1–2) write $\sigma_{\rm proj}^2 = \sigma_V^2 + \epsilon_j^2$, omitting the $\sin^2 i$ projection factor. Because $\mathbb{E}[\sin^2 i] = 2/3 < 1$, dropping $\sin^2 i$ overestimates the projected spread for a given $\sigma_V$, biasing inferred $\sigma_V$ downward.

**Table 1A — Synthetic Benchmark of Kamann et al. (2025) Eq. (1)–(2) Variance Bug ($\epsilon_j = 20\ \mathrm{km\,s^{-1}}$):**

| True $(\mu_V, \sigma_V)$ [km/s] | $N$ (reps) | Bug $\hat{\mu}_V$ | Bug $\hat{\sigma}_V$ (Bias) | Exact $\hat{\mu}_V$ | Exact $\hat{\sigma}_V$ (Bias) |
|---|---:|---:|---:|---:|---:|
| $(300, 35)$ | 300 (20) | $298.5 \pm 3.8$ | $32.9 \pm 3.1$ (**$-6.1\%$**) | $299.6 \pm 3.7$ | $34.0 \pm 3.2$ ($-2.8\%$) |
| $(300, 60)$ | 300 (20) | $298.4 \pm 4.5$ | $55.2 \pm 3.2$ (**$-7.9\%$**) | $301.2 \pm 4.3$ | $58.5 \pm 3.6$ ($-2.5\%$) |
| $(300, 35)$ | 3000 (3) | $298.3 \pm 1.5$ | $32.3 \pm 0.9$ (**$-7.7\%$**) | $299.4 \pm 1.4$ | $33.3 \pm 1.0$ ($-4.7\%$) |
| $(300, 60)$ | 3000 (3) | $296.2 \pm 1.3$ | $56.4 \pm 1.2$ (**$-5.9\%$**) | $299.0 \pm 1.2$ | $60.2 \pm 1.4$ ($+0.3\%$) |

**Table 1B — Real rMS Audit (`19 < F438W < 20`, `0.4 < Delta_UB < 1.0`):**

| Cluster & Sample | $N$ ($N_{\le 30}$) | Kamann Bug Uncens. $(\mu_V, \sigma_V)$ | Exact Uncens. $(\mu_V, \sigma_V)$ | Exact Cens. $30$ $(\mu_V, \sigma_V)$ | 2-Gauss vs. 1-Gauss ($\Delta\mathrm{BIC}$, $\ln B_{21}$) |
|---|---:|---:|---:|---:|---:|
| NGC 1866 all clean rMS | 345 (14) | $(307.2,\ 34.3)$ | $(310.3,\ 30.9)$ | $(310.1^{+4.2}_{-4.3},\ 31.5^{+5.2}_{-5.0})$ | **$+7.03$, $+8.03$** ($w_1=8.3\%$ slow tail) |
| NGC 1866 `e_vsini < 60` | 329 (4) | $(310.5,\ 29.8)$ | $(311.5,\ 29.8)$ | $(311.9^{+4.1}_{-4.1},\ 30.0^{+5.0}_{-5.0})$ | $-14.38$, $-0.35$ (tail erased!) |
| NGC 1856 all clean rMS | 339 (10) | $(291.4,\ 89.9)$ | $(295.9,\ 102.5)$ | $(325.0,\ 102.0)$ | $-10.00$, $+2.23$ (18 stars $>400$ km/s) |
| NGC 1856 `e_vsini < 60` | 322 (0) | $(296.8,\ 84.8)$ | $(305.2,\ 92.2)$ | $(315.5,\ 80.8)$ | $-7.04$, $+1.41$ |

In NGC 1866, the rMS variance bug shifts $\mu_V$ by $+2.9\ \mathrm{km\,s^{-1}}$ while hiding a genuine $8.3\%$ slow/binary contaminant tail on the rMS (`dBIC = +7.0`, `lnB = +8.0`) that disappears when `e_vsini < 60` removes 10 of the 14 resolution-floor stars. In NGC 1856, the 18 supercritical $v\sin i > 400\ \mathrm{km\,s^{-1}}$ outliers (up to $728\ \mathrm{km\,s^{-1}}$) amplify the exact-vs-bug $\sigma_V$ difference from $89.9$ to $102.5\ \mathrm{km\,s^{-1}}$ ($+14\%$); excluding $v\sin i > 400\ \mathrm{km\,s^{-1}}$ ($N=321$) restores $(\mu_V, \sigma_V) = (288.9, 46.7)\ \mathrm{km\,s^{-1}}$, consistent with Kamann et al. (2025, Table 1: $291.3 \pm 6.0,\ \sigma = 40.5\ \mathrm{km\,s^{-1}}$).

### 3.2 Model-Independent Full-MS Deprojection (`19 < F438W < 20`)

We compare four models for $p(V_{\rm eq})$ over all clean MS stars in `19 < F438W < 20` (`-0.2 < Delta_UB < 1.2`) via affine-invariant ensemble MCMC (Goodman–Weare, 32 walkers, 3,000 steps; converged to 6,000 steps in Sec. 3.5), importance-sampled marginal likelihoods $\ln Z$, WAIC, BIC, and posterior-predictive KS tests:
- **`M1` (1-Gaussian):** Unimodal truncated normal on $[0, V_{\max}]$.
- **`M2` (Unimodal Skewed Beta):** Flexible unimodal Beta$(\alpha, \beta)$ on $[0, V_{\rm top}]$ with $\alpha, \beta \ge 1$ (captures sharp breakup pile-up + skewed low-$V$ tail without a second mode).
- **`M3` (2-Gaussian Mixture):** $w_1\mathcal{N}_+(\mu_1, \sigma_1^2) + (1-w_1)\mathcal{N}_+(\mu_2, \sigma_2^2)$.
- **`M4` (Penalized Log-Spline):** Non-parametric 16-knot piecewise-linear log-spline with second-difference roughness penalty $\lambda$ chosen by 5-fold cross-validation (`lam = 0.5`) and 60 bootstrap resamples.

**Table 1C — Full-MS Model Comparison (`19 < F438W < 20`, decoupled from colour):**

| Cluster | Model | BIC | WAIC | $\ln Z \pm \text{SE}$ | $\max \hat{R}$ | KS $p$ | $\langle V_{\rm eq}\rangle$ [km/s] | $f_{\rm slow}(<100)$ | $f_{\rm inter}(100\text{--}220)$ | $f_{\rm fast}(>220)$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **NGC 1866** | `M1` 1-Gauss | 5301.84 | 5292.47 | $-2648.29 \pm 0.02$ | 1.019 | 0.0077 | — | — | — | — |
| ($N=464$, | `M2` Unim. Beta | 5298.73 | 5288.05 | $-2653.01 \pm 0.02$ | 1.038 | 0.0002 | — | — | — | — |
| $M=2.58\,M_\odot$) | **`M3` 2-Gauss** | **5244.26** | **5224.72** | **$-2617.76 \pm 0.02$** | 1.052 | **0.3881** | $268.4^{+5.1}_{-6.1}$ | $0.116^{+0.018}_{-0.017}$ | $0.068^{+0.029}_{-0.032}$ | $0.816^{+0.032}_{-0.030}$ |
| | **`M4` Spline** | — | — | — | — | **0.9914** | $266.6$ | $0.102^{+0.012}_{-0.021}$ | **$0.098^{+0.037}_{-0.026}$** | $0.799^{+0.033}_{-0.029}$ |
| **NGC 1856** | `M1` 1-Gauss | 6518.81 | 6509.59 | $-3257.85 \pm 0.02$ | 1.022 | 0.1905 | — | — | — | — |
| ($N=537$, | `M2` Unim. Beta | 6534.70 | 6520.69 | $-3271.62 \pm 0.02$ | 1.039 | 0.0203 | — | — | — | — |
| $M=2.54\,M_\odot$) | **`M3` 2-Gauss** | **6491.43** | **6469.24** | **$-3243.84 \pm 0.02$** | 1.051 | **0.4139** | $253.7^{+6.3}_{-6.4}$ | $0.131^{+0.016}_{-0.015}$ | $0.185^{+0.019}_{-0.018}$ | $0.684^{+0.024}_{-0.025}$ |
| | **`M4` Spline** | — | — | — | — | **0.5349** | $252.9$ | $0.119^{+0.015}_{-0.015}$ | **$0.207^{+0.033}_{-0.031}$** | $0.674^{+0.034}_{-0.028}$ |
| **NGC 1856+Be** | **`M3` (+37 Be)** | — | — | $\ln B_{32}=+32.03$ | — | — | $265.3^{+5.7}_{-6.0}$ | $0.121^{+0.015}_{-0.014}$ | $0.160^{+0.016}_{-0.018}$ | $0.720^{+0.021}_{-0.023}$ |

In **both** clusters, unimodal models (`M1`, `M2`) are decisively rejected ($\Delta\mathrm{BIC}_{M2-M3} = +54.47$ in NGC 1866, $+43.27$ in NGC 1856; $\ln B_{32} = +35.25$ and $+27.77$). Restricting to $v\sin i \le 420\ \mathrm{km\,s^{-1}}$ (reproduced directly in `part2_spin_history_results.json['convergence_and_systematics']['part1_supercritical_audit']`) strengthens this further: NGC 1866 ($N=462$) gives $\Delta\mathrm{BIC}_{M2-M3} = +54.36$ ($\Delta\mathrm{BIC}_{M1-M3}=+96.06$), `M4` $(f_s, f_i, f_f) = (0.108, 0.085, 0.807)$; NGC 1856 ($N=514$) gives $\Delta\mathrm{BIC}_{M2-M3} = +48.74$ ($\Delta\mathrm{BIC}_{M1-M3}=+83.03$), tightening the fast mode from $(309, \sigma=106)$ to $(274.6, \sigma=63.4)\ \mathrm{km\,s^{-1}}$ while preserving `M4` $(f_s, f_i, f_f) = (0.132, 0.199, 0.670)$. Likewise, NGC 1856 rMS excluding $v\sin i > 400\ \mathrm{km\,s^{-1}}$ ($N=321$) yields exact censored $(\mu_V, \sigma_V) = (288.9, 46.7)\ \mathrm{km\,s^{-1}}$ (`part1_supercritical_audit`).

### 3.3 Colour-Sliced Deprojection (`19 < F438W < 20`)

**Table 1D — Intrinsic $p(V_{\rm eq} \mid \Delta_{\rm UB})$ Across Four Colour Slices:**

| Cluster | Colour Slice ($\Delta_{\rm UB}$) | $N$ | Med. $v\sin i$ | `M3` $\langle V_{\rm eq}\rangle$ [km/s] | `M3` $(f_s, f_i, f_f)$ | `M4` $f_{\rm inter}$ |
|---|---|---:|---:|---:|---:|---:|
| **NGC 1866** | bMS core $[-0.20, 0.25)$ | 62 | 99.4 | $129.1\ [118.3, 142.5]$ | $(0.43, 0.40, 0.16)$ | 0.49 |
| | **Interm. valley $[0.25, 0.50)$** | **46** | **165.3** | **$213.7\ [197.6, 228.4]$** | **$(0.11, 0.37, 0.51)$** | **0.33** |
| | rMS core $[0.50, 0.75)$ | 235 | 244.4 | $283.3\ [276.5, 289.5]$ | $(0.04, 0.03, 0.93)$ | 0.02 |
| | rMS red edge $[0.75, 1.05)$ | 105 | 295.2 | **$318.3\ [307.7, 329.3]$** | $(0.06, 0.02, 0.91)$ | 0.00 |
| **NGC 1856** | bMS core $[-0.20, 0.25)$ | 87 | 72.8 | $111.4\ [101.0, 122.8]$ | $(0.53, 0.32, 0.14)$ | 0.33 |
| | **Interm. valley $[0.25, 0.50)$** | **135** | **172.3** | **$228.5\ [218.5, 238.8]$** | **$(0.08, 0.43, 0.49)$** | **0.44** |
| | rMS core $[0.50, 0.75)$ | 174 | 235.5 | $291.6\ [283.1, 299.9]$ | $(0.02, 0.13, 0.85)$ | 0.07 |
| | rMS red edge $[0.75, 1.05)$ | 108 | 285.2 | **$327.2\ [316.1, 337.6]$** | $(0.01, 0.03, 0.95)$ | 0.00 |

Two model-independent facts emerge directly: (1) stars in the colour valley ($0.25 \le \Delta_{\rm UB} < 0.50$) are not merely a mix of slow bMS ($<100\ \mathrm{km\,s^{-1}}$) and rapid rMS ($>280\ \mathrm{km\,s^{-1}}$) stars — 33%–44% are genuine intermediate rotators ($100\text{--}220\ \mathrm{km\,s^{-1}}$); and (2) across the rMS itself (`0.50–0.75` $\to$ `0.75–1.05`), deprojected $\langle V_{\rm eq}\rangle$ rises by **$+35.0\ \mathrm{km\,s^{-1}}$** in NGC 1866 and **$+35.6\ \mathrm{km\,s^{-1}}$** in NGC 1856 ($>4\sigma$ in each), reflecting both continuous spin-colour correlation and equatorial gravity-darkening inclination alignment.

### 3.4 Shared Age-Invariant Mass–Rotation Trend (with Right-Censored Be Stars)

**Table 1E — Deprojected Rotation Across Stellar Mass (`18 < F438W < 22`):**

| Cluster | $m_{\rm F438W}$ | $M_{\rm med}$ [$M_\odot$] | $N_{\rm clean}$ ($N_{\rm Be}$) | Clean $\langle V_{\rm eq}\rangle$ | Clean $(f_s, f_i, f_f)$ | **Incl. Be $\langle V_{\rm eq}\rangle$** | **Incl. Be $(f_s, f_i, f_f)$** |
|---|---|---:|---:|---:|---:|---:|---:|
| **NGC 1866** | $[18, 19)$ | 3.12 | 313 (78) | $243.0\ [234.9, 251.6]$ | $(0.144, 0.206, 0.649)$ | **$279.2\ [272.0, 286.8]$** | **$(0.113, 0.116, 0.771)$** |
| | $[19, 20)$ | 2.58 | 464 (0) | $268.9\ [262.9, 274.4]$ | $(0.112, 0.067, 0.820)$ | **$268.9\ [262.9, 274.4]$** | **$(0.112, 0.067, 0.820)$** |
| | $[20, 21)$ | 2.00 | 355 (0) | $222.7\ [214.9, 229.8]$ | $(0.195, 0.244, 0.559)$ | **$222.7\ [214.9, 229.8]$** | **$(0.195, 0.244, 0.559)$** |
| | $[21, 22)$ | 1.55 | 118 (0) | $152.2\ [140.0, 163.3]$ | $(0.350, 0.378, 0.277)$ | **$152.2\ [140.0, 163.3]$** | **$(0.350, 0.378, 0.277)$** |
| **NGC 1856** | $[18, 19)$ | 2.89 | 248 (109) | $249.0\ [240.4, 258.2]$ | $(0.154, 0.196, 0.650)$ | **$292.5\ [285.2, 299.1]$** | **$(0.107, 0.075, 0.816)$** |
| | $[19, 20)$ | 2.54 | 537 (37) | $254.0\ [247.6, 260.6]$ | $(0.130, 0.185, 0.683)$ | **$265.9\ [259.4, 271.5]$** | **$(0.121, 0.158, 0.722)$** |
| | $[20, 21)$ | 2.07 | 624 (0) | $228.4\ [222.9, 234.4]$ | $(0.160, 0.241, 0.600)$ | **$228.4\ [222.9, 234.4]$** | **$(0.160, 0.241, 0.600)$** |
| | $[21, 22)$ | 1.65 | 393 (0) | $154.4\ [146.4, 161.3]$ | $(0.414, 0.254, 0.335)$ | **$154.4\ [146.4, 161.3]$** | **$(0.414, 0.254, 0.335)$** |

Excluding Be stars creates an artificial turnover at $M \approx 3\,M_\odot$ (`243–249 km/s`), because 20%–31% of the fastest near-critical rotators become Be stars. Accounting for Be stars via right-censoring ($V_{\rm eq} \ge 0.8\,V_{\rm crit}$) reveals an **age-invariant, strictly monotonic mass–rotation curve** shared by both 200 Myr and 320 Myr clusters, including a substantial $-40\ \mathrm{km\,s^{-1}}$ decline between $2.55\,M_\odot$ and $2.0\,M_\odot$ — well above the $\sim 1.5\text{--}1.6\,M_\odot$ Kraft magnetic-braking break.

### 3.5 Part 1 Convergence, Sensitivity, and Mock-Injection Calibration

**Table 1F — Quadrature/Grid Convergence, MCMC Convergence (One Size Beyond Fiducial), and Sensitivity (NGC 1866 `19-20`):**

| Check Type | Configuration | $\ln L_{M2}$ | $\ln L_{M3}$ | $\Delta\mathrm{BIC}_{M2-M3}$ | $\ln B_{32}$ | $\max \hat{R}_{M3}$ | $\langle V_{\rm eq}\rangle$ / `M4` $(f_s, f_i, f_f)$ |
|---|---|---:|---:|---:|---:|---:|---:|
| Quadrature & Grid | $N_u=16, N_V=100$ | $-2640.385$ | $-2606.736$ | $+55.02$ | — | — | — |
| | $N_u=32, N_V=100$ | $-2640.237$ | $-2606.608$ | $+54.98$ | — | — | — |
| | **$N_u=64, N_V=200$ (fiducial)** | $-2640.154$ | $-2606.778$ | **$+54.47$** | $+35.25$ | — | — |
| | $N_u=128, N_V=200$ | $-2640.157$ | $-2606.780$ | $+54.47$ | — | — | — |
| | **$N_u=256, N_V=400$ (beyond)** | $-2640.155$ | $-2606.869$ | **$+54.29$** | — | — | — |
| MCMC Length | 1,500 steps | — | — | — | $+35.24$ | 1.100 | $268.07\ \mathrm{km\,s^{-1}}$ |
| | **3,000 steps (fiducial)** | — | — | — | **$+35.23$** | 1.058 | $267.93\ \mathrm{km\,s^{-1}}$ |
| | **6,000 steps (beyond)** | — | — | — | **$+35.22$** | **1.031** | $267.99\ \mathrm{km\,s^{-1}}$ |
| $V_{\rm floor}$ Censoring | $V_{\rm floor} = 0\ \mathrm{km\,s^{-1}}$ ($N_{\rm cens}=0$) | — | — | $+48.84$ | — | — | $(0.096, 0.104, 0.800)$ |
| | $V_{\rm floor} = 20\ \mathrm{km\,s^{-1}}$ ($N_{\rm cens}=36$) | — | — | $+57.23$ | — | — | $(0.097, 0.104, 0.799)$ |
| | $V_{\rm floor} = 30\ \mathrm{km\,s^{-1}}$ ($N_{\rm cens}=40$) | — | — | $+54.47$ | — | — | $(0.102, 0.098, 0.799)$ |
| | $V_{\rm floor} = 40\ \mathrm{km\,s^{-1}}$ ($N_{\rm cens}=40$) | — | — | $+43.70$ | — | — | $(0.108, 0.086, 0.806)$ |
| Quality Cuts | NGC 1866 `all_Success` ($N=468$) | — | — | $+55.62$ | — | — | $(0.104, 0.096, 0.800)$ |
| | NGC 1866 `e_Teff<300` ($N=446$) | — | — | $+52.26$ | — | — | $(0.098, 0.094, 0.808)$ |
| | NGC 1856 `all_Success` ($N=549$) | — | — | $+44.32$ | — | — | $(0.123, 0.203, 0.674)$ |
| | NGC 1856 `e_Teff<300` ($N=500$) | — | — | $+51.54$ | — | — | $(0.118, 0.210, 0.673)$ |

**Table 1G — Mock-Injection Recovery Calibration ($N=464$, realistic NGC 1866 errors & $30\ \mathrm{km\,s^{-1}}$ censoring):**

| Mock Truth | True $(f_s, f_i, f_f)$ | Recovered `M3` $(f_s, f_i, f_f)$ | `M4` $f_{\rm inter}$ | $\Delta\mathrm{BIC}_{M2-M3}$ | $\ln B_{32}$ | Verdict |
|---|---:|---:|---:|---:|---:|---|
| **Mock A:** True Unimodal Beta | $(0.017, 0.248, 0.735)$ | $(0.016, 0.237, 0.746)$ | 0.226 | **$-13.76$** | **$-0.90$** | Correctly prefers unimodal (0% false pos.) |
| **Mock B:** True Clean Bimodal | $(0.269, 0.056, 0.675)$ | $(0.281, 0.044, 0.670)$ | 0.056 | **$+81.90$** | **$+47.42$** | Decisively detects bimodality; bias $\le 0.012$ |
| **Mock C:** Broad + Breakup Pile-Up | $(0.153, 0.216, 0.631)$ | $(0.129, 0.262, 0.609)$ | 0.280 | **$-2.00$** | **$+7.18$** | Recovers fractions within $\le 0.046$ |

---

## 4. Part 2: Physical Angular-Momentum-History Forward Model

All Part 2 computations are implemented in standalone [03_spin_history_model.py](file://03_spin_history_model.py) using [mist_lmc_bundle.npz](file://data/mist_lmc_bundle.npz), with results in [part2_spin_history_results.json](file://results/part2_spin_history_results.json).

### 4.1 Exact 2D Roche + ELR11 Gravity Darkening & First-Principles Split-MS Width Comparison

For dimensionless rotation $\omega = \Omega/\Omega_{\rm crit} \in [0, 0.985]$, we solve the exact Roche surface $1/x + \frac{1}{2}\omega^2 x^2 \sin^2\theta = \frac{3}{2}$ ($x = r / R_{\rm eq,crit}$, keeping $R_{\rm pol} = R_0$ so equatorial expansion is not double-counted against 1D MIST radii) and the exact Espinosa Lara & Rieutord (2011, A&A 533, A43, Eq. 24 & 31) radiative-envelope gravity-darkening flux $F(\theta) \propto [\tan\vartheta(\theta)/\tan\theta]^2\, g_{\rm eff}(\theta)$. Local intensities weighted by linear limb darkening ($u_U=0.50, u_B=0.45$) and exact MIST WFC3 bolometric corrections $\mathrm{BC}_{\rm F336W,F438W}(\log T_{\rm loc}, \log g_{\rm loc})$ are integrated over the visible hemisphere for 64 Gauss–Legendre inclinations $u = \cos i$. To obtain the horizontal colour shift at **fixed observed magnitude** $m_{\rm F438W}$, we subtract the empirical MS slope: $\delta(U-B)_{\rm fix\,B}(\omega, u) = [\delta(U-B) - s_{\rm MS}\,\delta B]$, scaled by a single structural calibration factor $\alpha_{\rm struct}$ encoding rotational-mixing brightening and polar contraction differences between fixed-$R_{\rm pol}$ Roche and full 2D/SYCLIST models.

**Table 2A — Exact 2D Roche + ELR11 + MIST WFC3 Photometric Diagnostics at $m_{\rm F438W} = 19.5$ ($\alpha_{\rm struct}=1.0$):**

| Cluster (Age, $M_0$, $s_{\rm MS}$) | Max Flux Err ($64^2$) | Cluster Width $W_{\rm col}$ | $\omega\approx 0.92$ $V_{\rm eq}$ | $\delta(U-B)_{\rm pole}$ | $\delta(U-B)_{\rm eq}$ | **Pole-to-Eq GD Spread** | Binary Mean $\Delta_{\rm UB}$ Shift |
|---|---:|---:|---:|---:|---:|---:|---:|
| **NGC 1866** ($200\ \mathrm{Myr}, 2.59\,M_\odot, s_{\rm MS}=+0.281$) | $1.22\times 10^{-4}$ | $0.2139\ \mathrm{mag}$ | $314.5\ \mathrm{km\,s^{-1}}$ | $+0.1980\ \mathrm{mag}$ | $+0.2172\ \mathrm{mag}$ | **`+0.0192 mag`** ($0.090\,W$) | $+0.540$ |
| **NGC 1856** ($320\ \mathrm{Myr}, 2.57\,M_\odot, s_{\rm MS}=+0.094$) | $1.22\times 10^{-4}$ | $0.2604\ \mathrm{mag}$ | $284.4\ \mathrm{km\,s^{-1}}$ | $+0.1354\ \mathrm{mag}$ | $+0.2428\ \mathrm{mag}$ | **`+0.1074 mag`** ($0.412\,W$) | $+0.208$ |

**Physical Insight:** At $\omega \approx 0.92$, pole-on rapid rotators are brighter in F438W ($\delta B < 0$) and hotter than equator-on rotators. In younger NGC 1866, the steeper MS ($s_{\rm MS} = +0.281$) shifts the reference non-rotating colour blueward by almost the exact amount of polar brightening, so the gravity-darkening vector runs **nearly parallel to the MS**, leaving a tiny horizontal inclination blur of `0.0192 mag` ($0.09\,W$). In older NGC 1856, proximity to the turnoff flattens the MS ($s_{\rm MS} = +0.094$), opening a **`0.1074 mag` ($5.6\times$ larger, $0.41\,W$)** horizontal gravity-darkening spread across inclination — explaining from first principles why NGC 1856's split MS is visibly fuzzier than NGC 1866's (Kamann et al. 2025, Sec. 4.2) even before differential reddening.

### 4.2 Joint 2D $(v\sin i, \Delta_{\rm UB})$ Spin-History Fit (`19 < F438W < 20`)

We map pre-MS disk dispersal times $\tau_{\rm disk}$ to cluster-age rotation $\omega(t_{\rm cl})$ along real MIST v1.2 PMS+MS tracks conserving angular momentum $J = k^2(t) M R(t)^2 \Omega(t)$ after release from magnetic disk-locking at $P_{\rm lock} = 3.5\ \mathrm{d}$ ($\sigma_{\ln P} = 0.25$ via 7-point Gauss–Hermite quadrature, with physical Hayashi-convective $k^2=0.205 \to$ Henyey/ZAMS radiative $k^2=0.075 \to$ MS contraction, plus constant-$k^2$ sensitivity). Breakup shedding $W = \min(W_{\rm raw}, C)$ is mapped onto $\omega$ via the exact analytical survival-function identity $S_W(e_k) = S_{\rm raw}(e_k)\,S_C(e_k)$, $p_W[k] = S_W(e_k) - S_W(e_{k+1})$, accommodating both rigid walls ($\sigma_{\rm cap}=0$, `H2a`) and realistic star-to-star breakup ceiling scatter $C \sim \mathcal{N}_+(w_{\rm cap}, \sigma_{\rm cap}^2)$ (`H1, H2b, H3`). To test whether any preference over phenomenological two-component spin models depends on component-width constraints, we evaluate three nested width regimes for two Gaussians in $\omega$ truncated to $[0, 0.99]$: narrow (`H4a`: $\sigma_{\omega_1} \le 0.08, \sigma_{\omega_2} \le 0.25$), moderately broad (`H4b`: $\sigma_{\omega_1} \le 0.35, \sigma_{\omega_2} \le 0.25$), and relaxed (`H4c`: $\sigma_{\omega_1} \le 1.5, \sigma_{\omega_2} \le 0.6$, initialized across all `H4a`, `H4b`, and wide starts), plus a relaxed-width check on 5% tidal braking (`H5a_rel`: $f_{\rm slow}=0.05$, $\sigma_{\omega_1} \le 1.5, \sigma_{\omega_2} \le 0.6$). All models share identical per-star $V_{\rm crit}(F438W)$ scaling, 5-point Gauss–Legendre unresolved binary marginalization ($q \in [0.2, 1.0]$, $f_{\rm bin}=0.08$), spectroscopic systematic floor ($\sigma_{v,\rm sys}=15\ \mathrm{km\,s^{-1}}$), exact Tobit-scaled 1% uniform outlier slab ($p_{\rm out}=0.01$, integrated over $v \in [0, 30]$ for left-censored stars), exclusion of unphysical supercritical outliers ($v\sin i > 420\ \mathrm{km\,s^{-1}}$: 2 in NGC 1866, 23 in NGC 1856), and fitted $(\alpha_{\rm struct}, \sigma_\Delta, \Delta_{\rm off})$.

**Table 2B — Joint 2D $(v\sin i, \Delta_{\rm UB})$ Model Comparison (`19 < F438W < 20`, $v\sin i \le 420\ \mathrm{km\,s^{-1}}$; $N_{\rm phot} = 1{,}140$ in NGC 1866, $1{,}085$ in NGC 1856):**

| Cluster | Hypothesis | $k$ | $\ln L$ | BIC | $\Delta\mathrm{BIC}$ | $\alpha_{\rm struct}$ | KS$_v$ $p$ | KS$_{\Delta,\rm spec}$ $p$ | KS$_{\Delta,\rm phot}$ $p$ | Intrinsic $(f_s, f_i, f_f)$ | $\langle v\sin i\rangle$ by 4 Colour Bins (Pred vs. Obs) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **NGC 1866** | **`H2b` Unim. LN Disk (Soft Cap)** | **7** | **$-2510.55$** | **5064.05** | **$0.0$** | **0.69** | 0.313 | 0.499 | **0.040** | $(0.08, 0.10, 0.82)$ | `[81, 175, 233, 265]` vs `[99, 168, 224, 256]` |
| ($N=462$) | **`H3` Bimodal LN Disk (Soft Cap)** | **9** | **$-2505.45$** | **5066.11** | **$+2.1$** | **0.70** | 0.570 | 0.437 | **0.045** | $(0.07, 0.11, 0.82)$ | `[81, 176, 235, 263]` |
| | **`H4c` Relaxed Two-Gauss ($\sigma_1\le 1.5, \sigma_2\le 0.6$)** | **8** | **$-2509.20$** | **5067.47** | **$+3.4$** | **0.69** | 0.299 | 0.485 | **0.032** | $(0.07, 0.11, 0.81)$ | `[83, 172, 234, 262]` |
| | `H4b` Broad + Fast ($\sigma_1\le 0.35$) | 8 | $-2510.73$ | 5070.54 | $+6.5$ | 0.69 | 0.203 | 0.508 | 0.056 | $(0.07, 0.12, 0.81)$ | `[85, 171, 232, 264]` |
| | `H1` Unim. Exp Disk (Soft Cap) | 6 | $-2517.05$ | 5070.91 | $+6.9$ | 0.67 | 0.498 | 0.515 | 0.015 | $(0.10, 0.06, 0.83)$ | `[62, 180, 233, 263]` |
| | `H2a` Unim. LN Disk (Hard Cap) | 6 | $-2519.17$ | 5075.15 | $+11.1$ | 0.68 | 0.282 | 0.232 | 0.007 | $(0.08, 0.11, 0.81)$ | `[84, 173, 239, 258]` |
| | `H5b` Tidal Binaries ($f_{\rm slow}=15\%$) | 7 | $-2518.30$ | 5079.54 | $+15.5$ | 0.68 | 0.048 | 0.068 | 0.000 | $(0.06, 0.08, 0.87)$ | `[81, 179, 233, 263]` |
| | `H5a` Tidal Binaries ($f_{\rm slow}=5\%$) | 7 | $-2545.63$ | 5134.21 | **$+70.2$** | 0.62 | 0.015 | 0.000 | 0.000 | $(0.05, 0.06, 0.89)$ | `[91, 187, 229, 264]` |
| | `H5a_rel` Tidal 5% (Relaxed widths) | 7 | $-2545.64$ | 5134.23 | **$+70.2$** | 0.62 | 0.020 | 0.000 | 0.000 | $(0.05, 0.06, 0.89)$ | `[91, 187, 227, 266]` |
| | `H4a` Discrete Narrow ($\sigma_1\le 0.08$) | 8 | $-2542.71$ | 5134.50 | **$+70.5$** | 0.62 | 0.275 | 0.000 | 0.000 | $(0.09, 0.05, 0.86)$ | `[72, 183, 228, 266]` |
| **NGC 1856** | **`H3` Bimodal LN Disk (Soft Cap)** | **9** | **$-2886.00$** | **5828.18** | **$0.0$** | **0.60** | 0.591 | 0.055 | **0.0053** | $(0.13, 0.19, 0.69)$ | `[90, 156, 216, 257]` vs `[87, 167, 217, 254]` |
| ($N=514$) | `H1` Unim. Exp Disk (Soft Cap) | 6 | $-2900.56$ | 5838.57 | $+10.4$ | 0.61 | 0.024 | 0.023 | 0.0011 | $(0.15, 0.07, 0.78)$ | `[89, 164, 216, 252]` |
| | **`H2b` Unim. LN Disk (Soft Cap)** | **7** | **$-2899.70$** | **5843.09** | **$+14.9$** | **0.60** | **0.044** | 0.063 | **0.0074** | $(0.15, 0.10, 0.75)$ | `[89, 161, 219, 254]` |
| | **`H4c` Relaxed Two-Gauss ($\sigma_1\le 1.5, \sigma_2\le 0.6$)** | **8** | **$-2898.00$** | **5845.94** | **$+17.8$** | **0.59** | 0.476 | 0.068 | **0.0082** | $(0.14, 0.15, 0.71)$ | `[92, 154, 215, 254]` |
| | `H5b` Tidal Binaries ($f_{\rm slow}=15\%$) | 7 | $-2903.00$ | 5849.69 | $+21.5$ | 0.62 | 0.013 | 0.018 | 0.0007 | $(0.13, 0.06, 0.81)$ | `[93, 168, 213, 246]` |
| | `H4a` Discrete Narrow ($\sigma_1\le 0.08$) | 8 | $-2900.69$ | 5851.32 | **$+23.1$** | 0.62 | 0.021 | 0.013 | 0.0004 | $(0.12, 0.08, 0.80)$ | `[92, 166, 210, 247]` |
| | `H2a` Unim. LN Disk (Hard Cap) | 6 | $-2907.37$ | 5852.20 | $+24.0$ | 0.57 | 0.120 | 0.145 | 0.0307 | $(0.15, 0.17, 0.68)$ | `[91, 155, 221, 260]` |
| | `H4b` Broad + Fast ($\sigma_1\le 0.35$) | 8 | $-2902.58$ | 5855.10 | $+26.9$ | 0.61 | 0.083 | 0.021 | 0.0009 | $(0.14, 0.08, 0.78)$ | `[91, 160, 214, 251]` |
| | `H5a_rel` Tidal 5% (Relaxed widths) | 7 | $-2911.84$ | 5867.37 | **$+39.2$** | 0.66 | 0.000 | 0.013 | 0.0004 | $(0.05, 0.11, 0.84)$ | `[119, 176, 212, 246]` |
| | `H5a` Tidal Binaries ($f_{\rm slow}=5\%$) | 7 | $-2911.93$ | 5867.56 | **$+39.4$** | 0.66 | 0.000 | 0.012 | 0.0003 | $(0.05, 0.11, 0.84)$ | `[120, 177, 212, 245]` |

**Key Findings from Table 2B:**
1. **Discrete narrow bimodality (`H4a`) and observed-fraction 5% tidal binary braking (`H5a`) remain decisively disfavoured/rejected in both clusters:** `H4a` (where $\sigma_{\omega_1}$ is capped at $0.08$ and sits on that boundary in NGC 1866) trails `H2b` / `H3` by $\Delta\mathrm{BIC} = +70.5 / +68.4$ in NGC 1866 and $+8.2 / +23.1$ in NGC 1856 (and trails relaxed `H4c` itself by $+67.0$ and $+5.4$). Gravity darkening and unresolved binaries alone cannot bridge the colour–spin valley when the slow component is narrow. Five-percent tidal braking (`H5a`) fails by $+70.2 / +68.1$ in NGC 1866 and $+24.5 / +39.4$ in NGC 1856, and **relaxing `H5a`'s width limits (`H5a_rel`: $\sigma_{\omega_1} \le 1.5, \sigma_{\omega_2} \le 0.6$) leaves it equally rejected** ($+70.2$ in NGC 1866; $+24.3$ vs. `H2b` and $+39.2$ vs. `H3` in NGC 1856).
2. **Relaxed-width two-Gaussian test (`H4c`) narrows the disk-locking claim:** When only the two-Gaussian width limits are relaxed to $\sigma_{\omega_1} \le 1.5, \sigma_{\omega_2} \le 0.6$, `H4c` converges to a broad continuum spanning $[0, 0.99]$ superposed on a narrow near-breakup peak ($f_{\rm slow}=0.286, \omega_1=0.914, \sigma_{\omega_1}=0.666, \omega_2=0.914, \sigma_{\omega_2}=0.028$ in NGC 1866; $f_{\rm slow}=0.375, \omega_1=0.983, \sigma_{\omega_1}=1.497, \omega_2=0.984, \sigma_{\omega_2}=0.049$ in NGC 1856; note that `H4b`'s $\sigma_{\omega_1} \le 0.35$ cap was binding in both clusters and in NGC 1856 `H4b` had also settled in a local optimum worse than `H4a`, whereas `H4c` strictly improves on both). In **NGC 1866**, `H4c` actually achieves slightly higher log-likelihood ($\ln L = -2509.20$) than `H2b` ($-2510.55$) and trails `H2b` by only **$\Delta\mathrm{BIC} = +3.4$** (and `H3` by **$+1.4$**). In **NGC 1856**, `H4c` likewise achieves higher log-likelihood ($\ln L = -2898.00$) than `H2b` ($-2899.70$) and trails `H2b` by only **$\Delta\mathrm{BIC} = +2.9$**. Therefore, at fixed mass (`19 < F438W < 20`), **disk-locking in general is not clearly preferred over a broad-plus-fast two-component spin distribution**; the sole clear advantage over `H4c` is the **bimodal-disk model `H3` in NGC 1856** ($\Delta\mathrm{BIC} = +17.8$, $\Delta\ln L = +12.00$ for $\Delta k=1$, $f_{\rm long}=11.0\%$, $\tau_{\rm short}=1.59\ \mathrm{Myr}$), which captures a distinct slow-rotator excess together with a broad intermediate continuum and a near-breakup fast peak.
3. **Unimodal vs. bimodal disk lifetimes, breakup pile-up, and structural shift $\alpha_{\rm struct}$:** Within the disk-locking models, finite-width breakup pile-up (`H2b`/`H3`, $\sigma_{\rm cap} = 0.03\text{--}0.06$) is preferred over a rigid zero-width wall (`H2a`) by $\Delta\mathrm{BIC} = +11.1$ (NGC 1866) and $+9.1 / +24.0$ (NGC 1856). Unimodal (`H2b`, $\tau_{\rm med}=1.17\ \mathrm{Myr}, \sigma_{\ln\tau}=0.43$) and bimodal (`H3`) disk lifetimes are statistically tied in NGC 1866 ($\Delta\mathrm{BIC}=-2.1$), while NGC 1856 strongly prefers bimodal `H3` over unimodal `H2b` ($\Delta\mathrm{BIC}=+14.9$). Both clusters constrain $\alpha_{\rm struct} = 0.59\text{--}0.70$, quantifying the ~30%–40% structural colour-shift reduction relative to fixed-$R_{\rm pol}$ Roche+MIST.
4. **Goodness-of-fit caveats (spectroscopic vs. photometric KS tests):** For `H2b` and `H3`, spectroscopic marginal KS $p$-values are $0.313$ / $0.570$ ($v\sin i$) and $0.499$ / $0.437$ ($\Delta_{\rm UB}$) in NGC 1866, while in NGC 1856 `H3` gives $0.591$ ($v\sin i$) and $0.055$ ($\Delta_{\rm UB}$) and **`H2b` gives $v\sin i$ KS $p = 0.044$ (below $0.05$)** and $\Delta_{\rm UB}$ KS $p = 0.063$ (with `H4c` giving $0.299/0.485$ in NGC 1866 and $0.476/0.068$ in NGC 1856). Crucially, against the larger full-footprint HST photometric samples ($N_{\rm phot} = 1{,}140$ in NGC 1866, $1{,}085$ in NGC 1856), **the photometric colour KS $p$-values are low for both `H2b` and `H3`**: $p = 0.040$ (`H2b`) and $0.045$ (`H3`) in NGC 1866 ($D = 0.042$), and $p = 0.0074$ (`H2b`) and $0.0053$ (`H3`) in NGC 1856 ($D = 0.052\text{--}0.053$; `H4c` similarly gives $0.032$ and $0.0082$). Because the KS distances are comparable between the photometric and spectroscopic samples ($D = 0.042$ vs. $0.039\text{--}0.040$ in NGC 1866; $D = 0.052\text{--}0.053$ vs. $0.058\text{--}0.059$ in NGC 1856), these low photometric $p$-values reflect the higher statistical power of $N_{\rm phot}>1{,}000$ resolving modest ($\sim 4\%\text{--}5\%$ CDF) unmodeled colour-shape residuals (such as non-Gaussian differential-reddening/photometric error tails, outer-halo radial variation beyond the MUSE field, finite mass spread across the 1-mag bin, or simplified fixed-$\alpha_{\rm struct}$ gravity darkening).

### 4.3 Simultaneous Multi-Mass Disk-Locking Test (`18 < F438W < 22`)

The sharpest discriminator for disk-locking physics is the **mass dependence** across $18 < F438W < 22$ ($1.55\text{--}3.11\,M_\odot$), including Be stars as right-censored at the **exact Part 1 threshold $V_{\rm eq}/V_{\rm crit,Roche} \ge 0.80$ ($\omega \ge 0.944$)** and excluding supercritical $v\sin i > 420\ \mathrm{km\,s^{-1}}$ outliers (plus a `Clean MS only (no Be)` sensitivity test below). Because MIST PMS contraction timescales decrease steeply with mass ($t_{\rm ZAMS} = 13.31 \to 6.98 \to 3.71 \to 2.18\ \mathrm{Myr}$ from $1.55$ to $3.11\,M_\odot$, $t_{\rm ZAMS} \propto M^{-2.2}$), a **mass-independent** disk lifetime ($\tau_{\rm disk}(M) = \mathrm{const}$, `MM1`/`MM3`) leaves lower-mass stars *more* time to contract after disk dispersal and therefore predicts **higher** rotation speeds at lower mass — opposite to the observed shared decline (Table 1E). We test $\tau_{\rm disk}(M) = \tau_0 (M/2.5\,M_\odot)^{-\gamma}$ (`MM2` unimodal, `MM4` bimodal) against $\gamma=0$ (`MM1`, `MM3`) and mass-dependent locking period $P_{\rm lock}(M) = P_0 (M/2.5\,M_\odot)^{-\beta}$ (`MM5`), using coarse 1D $\gamma$-grid initialization, multi-start Nelder–Mead + Powell global optimization, and outward warm-started unclipped profile-likelihood confidence intervals.

**Table 2C — Simultaneous Multi-Mass Disk-Locking Test (Be $V_{\rm eq}/V_{\rm crit} \ge 0.80$ & Clean-MS No-Be Sensitivity):**

| Cluster & Mass Suite | $N_{\rm tot}$ | `MM1` ($\gamma=0$) BIC | **`MM2` ($\tau_{\rm disk}\propto M^{-\gamma}$)** BIC ($\Delta\mathrm{BIC}$) | **$\gamma$ (95% Unclipped CI)** | `MM5` ($P_{\rm lock}\propto M^{-\beta}$) BIC ($\Delta\mathrm{BIC}$ vs `MM1`) | `MM3` (Bim, $\gamma=0$) BIC | `MM4` (Bim, free $\gamma$) BIC ($\gamma$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **NGC 1866** All 4 ($1.55\text{--}3.11\,M_\odot$) | 1,313 | 13903.1 | **13760.5 ($+142.6$)** | **$2.38\ [1.98, 2.93]$** | 13800.1 ($+103.0$, $\beta=2.51$) | 13864.4 | 13774.9 ($2.37$) |
| **NGC 1866** Radiative ($2.01\text{--}3.11\,M_\odot$) | 1,196 | 12731.5 | **12596.9 ($+134.6$)** | **$2.25\ [1.94, 2.63]$** | 12679.4 ($+52.1$, $\beta=2.93$) | 12730.6 | 12602.5 ($1.86$) |
| **NGC 1866** Clean MS only (no Be: All 4 / Rad) | 1,235 / 1,118 | — | $\Delta\mathrm{BIC} = \mathbf{+80.1\ /\ +35.2}$ | **$2.53\ [1.94, 3.89]$ / $2.22\ [1.75, 2.94]$** | — | — | — |
| **NGC 1856** All 4 ($1.65\text{--}2.89\,M_\odot$) | 1,905 | 19470.8 | **19202.0 ($+268.8$)** | **$2.82\ [2.38, 3.38]$** | 19221.8 ($+249.0$, $\beta=2.61$) | 19272.9 | 19210.5 ($2.75$) |
| **NGC 1856** Radiative ($2.07\text{--}2.89\,M_\odot$) | 1,516 | 15549.2 | 15422.5 ($+126.7$) | **$2.23\ [1.87, 2.65]$** | 15456.0 ($+93.2$, $\beta=2.34$) | 15475.3 | **15418.4 ($1.71$)** |
| **NGC 1856** Clean MS only (no Be: All 4 / Rad) | 1,759 / 1,370 | — | $\Delta\mathrm{BIC} = \mathbf{+170.9\ /\ +67.6}$ | **$2.60\ [2.10, 3.36]$ / $1.68\ [1.35, 2.06]$** | — | — | — |

**Physical Interpretation:** Mass-independent disk lifetimes ($\gamma = 0$) are ruled out at $\Delta\mathrm{BIC} = +126.7$ to $+268.8$ in both clusters with Be-star right-censoring — **even strictly above the Kraft break ($M \ge 2.0\,M_\odot$)** where post-ZAMS magnetic braking is absent — and remain decisively ruled out even if Be stars are omitted completely ($\Delta\mathrm{BIC} = +35.2\text{ to }+170.9$). Varying $P_{\rm lock}(M)$ alone (`MM5`) performs worse in every suite ($\Delta\mathrm{BIC} = +19.8$ to $+82.5$ behind `MM2`). Reproducing the observed monotonic mass–rotation drop requires $\gamma \approx 2.2\text{--}2.8$, matching or exceeding the PMS Kelvin–Helmholtz exponent $2.2$ so that $\tau_{\rm disk}(M)/t_{\rm ZAMS}(M)$ decreases toward higher mass — consistent with accelerated internal UV/X-ray photoevaporation of Herbig Ae/Be disks. This conclusion is **invariant to constant-$k^2$ contraction** (`P_lock = 1.3 d`, zero clipped CIs): NGC 1866 yields $\gamma = 3.19\ [2.52, 4.65]$ ($\Delta\mathrm{BIC}=+139.4$) / radiative $2.72\ [2.41, 3.16]$ ($\Delta\mathrm{BIC}=+133.9$); NGC 1856 yields $\gamma = 4.23\ [3.40, 5.66]$ ($\Delta\mathrm{BIC}=+276.5$) / radiative $3.00\ [2.50, 3.64]$ ($\Delta\mathrm{BIC}=+122.4$).

### 4.4 Radial Profile & External Photoevaporation Audit

**Table 2D — MUSE Spectroscopic Radial Check vs. Full HAMSTERS HST Photometric Profile (`19 < F438W < 20`):**

| Cluster | Probe | Inner / $0\text{--}15''$ | $15\text{--}30''$ | $30\text{--}50''$ | Outer / $50\text{--}90''$ |
|---|---|---|---|---|---|
| **NGC 1866** | MUSE `19-20` ($r_{\rm split}=21.7''$, $N=462$) | med $B=19.46$, $v\sin i=226.5$, $f_{<0.35}=0.199$ | — | — | med $B=19.54$, $v\sin i=236.8$, $f_{<0.35}=0.152$ |
| | HST Phot `19-20` ($N=1{,}132$) $f(\Delta_{\rm UB}<0.35)$ | $0.182 \pm 0.025$ ($N=236$) | $0.173 \pm 0.020$ ($N=375$) | $0.181 \pm 0.023$ ($N=277$) | **$0.258 \pm 0.028$ ($N=244$)** |
| **NGC 1856** | MUSE `19-20` ($r_{\rm split}=18.6''$, $N=514$) | med $B=19.55$, $v\sin i=191.9$, $f_{<0.35}=0.237$ | — | — | med $B=19.61$, $v\sin i=199.6$, $f_{<0.35}=0.237$ |
| | MUSE `19-21` ($r_{\rm split}=21.1''$, $N=1{,}134$) | med $B=\mathbf{19.91}$, $v\sin i=191.4$ | — | — | med $B=\mathbf{20.22}$, $v\sin i=187.9$ |
| | HST Phot `19-20` ($N=1{,}080$) $f(\Delta_{\rm UB}<0.35)$ | $0.216 \pm 0.021$ ($N=380$) | $0.223 \pm 0.022$ ($N=364$) | $0.268 \pm 0.030$ ($N=213$) | **$0.276 \pm 0.040$ ($N=123$)** |

Inside MUSE's central $1'\times 1'$ FoV ($r \lesssim 35''$), fixed-magnitude `19 < F438W < 20` $v\sin i$ shows no statistically significant radial drop in either cluster (Part 1 deprojected $\langle V_{\rm eq}\rangle = 253.8$ inner vs. $253.4\ \mathrm{km\,s^{-1}}$ outer in NGC 1856; $262.2$ vs. $274.5\ \mathrm{km\,s^{-1}}$ in NGC 1866). The apparent $+16.2\ \mathrm{km\,s^{-1}}$ central excess in Part 1 NGC 1856 `19-21` ($250.1$ vs. $233.9\ \mathrm{km\,s^{-1}}$) is driven by a **$0.31\ \mathrm{mag}$ inner-core MUSE crowding incompleteness bias** (`med F438W = 19.91` inner vs. `20.22` outer). In contrast, complete HAMSTERS HST photometry out to $r = 90''$ shows a consistent modest outward rise in the slow-rotator blue-MS fraction beyond $r > 30\text{--}50''$ in both clusters ($+0.080 \pm 0.031$, $2.6\sigma$ in NGC 1866; $+0.052 \pm 0.028$, $1.9\sigma$ in NGC 1856), qualitatively consistent with enhanced early external disk stripping inside the cluster core (where $r \lesssim 2\text{--}3\,r_c$) combined with partial two-body radial mixing over 200–320 Myr.

### 4.5 Part 2 Convergence and Dual-Cluster 11-Variant Physics Systematics Tables

**Table 2E — ELR11 Surface Integration and Joint 2D Likelihood Grid Convergence (NGC 1866, Including One Size Beyond Fiducial):**

| Surface Grid ($N_\theta \times N_\phi$) | Max Flux Err | $\delta(U-B)_{\omega=0.92,\rm eq}$ | $\delta(U-B)_{\omega=0.92,\rm pole}$ | GD Spread | Likelihood Grid ($N_u \times N_\omega$) | $\ln L_{H2b}$ | $\ln L_{H3}$ | $\ln L_{H4c}$ | $\Delta\mathrm{BIC}_{H2b-H3}$ | $\Delta\mathrm{BIC}_{H4c-H2b}$ | $\Delta\mathrm{BIC}_{H4c-H3}$ |
|---|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|
| $32 \times 32$ | $4.84\times 10^{-4}$ | $0.21706$ | $0.19736$ | $0.01970$ | $32 \times 60$ | $-2510.46$ | $-2510.46$ | $-2509.44$ | $-12.27$ | $+4.10$ | $-8.17$ |
| **$64 \times 64$ (fiducial)** | **$1.21\times 10^{-4}$** | **$0.21701$** | **$0.19754$** | **$0.01947$** | **$64 \times 120$ (fiducial)** | **$-2510.55$** | **$-2505.45$** | **$-2509.20$** | **$-2.06$** | **$+3.43$** | **$+1.36$** |
| **$128 \times 128$ (beyond)** | **$3.02\times 10^{-5}$** | **$0.21701$** | **$0.19758$** | **$0.01943$** | **$128 \times 240$ (beyond)** | **$-2510.41$** | **$-2505.30$** | **$-2509.35$** | **$-2.05$** | **$+4.00$** | **$+1.95$** |

**Table 2F — 11-Variant Physics Systematics Sweep on NGC 1866 (`19 < F438W < 20`, $N=462$):**

| Physics Variant | `H2b` BIC | `H3` BIC | `H4a` BIC | `H4b` BIC | `H4c` BIC | `H5a` BIC | $\Delta\mathrm{BIC}_{H4c-H2b}$ | $\Delta\mathrm{BIC}_{H4c-H3}$ | $\alpha_{\rm struct}$ (`H2b`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Baseline (Free $\alpha$, ELR11, $f_{\rm bin}=0.08$)** | **5064.05** | 5066.11 | 5134.50 | 5070.54 | 5067.47 | 5134.21 | $+3.43$ | $+1.36$ | 0.687 |
| Fixed $\alpha_{\rm struct} = 0.65$ (SYCLIST scale) | **5056.74** | 5069.06 | 5129.13 | 5063.77 | 5061.07 | 5128.02 | $+4.33$ | $-7.99$ | 0.650 |
| Fixed $\alpha_{\rm struct} = 1.00$ (Raw fixed-$R_{\rm pol}$ Roche) | 5195.35 | 5208.44 | 5202.64 | **5189.53** | 5189.55 | 5247.55 | **$-5.79$** | **$-18.89$** | 1.000 |
| Fixed $\alpha_{\rm struct} = 1.30$ (Strong shift — disfavoured by $+357\text{--}400$) | 5438.59 | 5465.84 | 5425.08 | 5425.26 | 5424.15 | **5420.97** | **$-14.44$** | **$-41.69$** | 1.300 |
| von Zeipel ($\beta=0.25$) Gravity Darkening\* | 5071.79 | 5074.06 | 5128.73 | 5078.76 | 5076.18 | 5127.80 | $+4.39$ | $+2.11$ | 0.688 |
| Constant $k^2$ (Bastian+2020, $P_{\rm lock}=1.3\ \mathrm{d}$) | 5075.14 | 5077.88 | 5134.50 | 5070.54 | **5067.47** | 5134.21 | **$-7.67$** | **$-10.41$** | 0.688 |
| $f_{\rm bin} = 0.00$ (No unresolved binaries) | **5068.69** | 5071.39 | 5116.49 | 5075.65 | 5073.13 | 5112.85 | $+4.44$ | $+1.74$ | 0.689 |
| $f_{\rm bin} = 0.15$ (High binary fraction) | **5078.39** | 5080.02 | 5155.96 | 5085.44 | 5082.87 | 5159.76 | $+4.48$ | $+2.85$ | 0.683 |
| $\sigma_{\ln P} = 0.00$ (Fixed $P_{\rm lock} = 3.5\ \mathrm{d}$) | **5062.00** | 5068.78 | 5134.50 | 5070.54 | 5067.47 | 5134.21 | $+5.47$ | $-1.30$ | 0.689 |
| $\sigma_{v,\rm sys} = 0.0\ \mathrm{km\,s^{-1}}$ (Formal errors only) | **5072.73** | 5073.72 | 5138.94 | 5079.87 | 5076.04 | 5137.18 | $+3.31$ | $+2.32$ | 0.667 |
| $p_{\rm out} = 0.00$ (No outlier slab) | **5077.16** | 5078.47 | 5139.24 | 5084.40 | 5081.06 | 5138.90 | $+3.90$ | $+2.59$ | 0.679 |

\*Under von Zeipel in NGC 1866, hard-cap `H2a` (`5071.37`) edges out `H2b` (`5071.79`) by `0.42` BIC.

**Table 2G — 11-Variant Physics Systematics Sweep on NGC 1856 (`19 < F438W < 20`, $N=514$):**

| Physics Variant | `H2b` BIC | `H3` BIC | `H4a` BIC | `H4b` BIC | `H4c` BIC | `H5a` BIC | $\Delta\mathrm{BIC}_{H4c-H2b}$ | $\Delta\mathrm{BIC}_{H4c-H3}$ | $\alpha_{\rm struct}$ (`H3`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Baseline (Free $\alpha$, ELR11, $f_{\rm bin}=0.08$)** | 5843.09 | **5828.18** | 5851.32 | 5855.10 | 5845.94 | 5867.56 | $+2.86$ | **$+17.77$** | 0.596 |
| Fixed $\alpha_{\rm struct} = 0.65$ (SYCLIST scale) | 5838.75 | **5825.24** | 5844.38 | 5851.34 | 5842.94 | 5861.38 | $+4.19$ | **$+17.69$** | 0.650 |
| Fixed $\alpha_{\rm struct} = 1.00$ (Raw fixed-$R_{\rm pol}$ Roche) | 5945.99 | 5943.70 | 5930.88 | 5930.41 | **5930.36** | 5931.63 | **$-15.63$** | **$-13.34$** | 1.000 |
| Fixed $\alpha_{\rm struct} = 1.30$ (Strong shift — disfavoured by $+251\text{--}279$) | 6096.09 | 6107.44 | 6088.54 | 6089.14 | 6089.14 | **6079.58** | **$-6.95$** | **$-18.29$** | 1.300 |
| von Zeipel ($\beta=0.25$) Gravity Darkening | 5847.66 | **5834.77** | 5854.38 | 5858.61 | 5851.61 | 5871.46 | $+3.96$ | **$+16.84$** | 0.620 |
| Constant $k^2$ (Bastian+2020, $P_{\rm lock}=1.3\ \mathrm{d}$) | 5855.45 | 5846.76 | 5851.32 | 5855.10 | **5845.94** | 5867.56 | **$-9.51$** | **$-0.82$** | 0.591 |
| $f_{\rm bin} = 0.00$ (No unresolved binaries) | 5851.00 | **5836.28** | 5860.86 | 5862.85 | 5853.59 | 5875.95 | $+2.59$ | **$+17.31$** | 0.580 |
| $f_{\rm bin} = 0.15$ (High binary fraction) | 5838.22 | **5823.20** | 5845.00 | 5849.55 | 5842.39 | 5862.20 | $+4.17$ | **$+19.18$** | 0.587 |
| $\sigma_{\ln P} = 0.00$ (Fixed $P_{\rm lock} = 3.5\ \mathrm{d}$) | 5842.21 | **5824.91** | 5851.32 | 5855.10 | 5845.94 | 5867.56 | $+3.73$ | **$+21.03$** | 0.589 |
| $\sigma_{v,\rm sys} = 0.0\ \mathrm{km\,s^{-1}}$ (Formal errors only) | 5855.18 | **5835.57** | 5864.54 | 5869.65 | 5858.16 | 5882.30 | $+2.98$ | **$+22.59$** | 0.576 |
| $p_{\rm out} = 0.00$ (No outlier slab) | 5889.08 | **5871.42** | 5901.50 | 5903.40 | 5892.87 | 5921.79 | $+3.79$ | **$+21.44$** | 0.542 |

**Exact Sensitivity-Sweep Verdict (Tables 2F and 2G):** Model rankings do **not** hold uniformly across all 11 variants in either cluster:
- **Variants where disk-locking (`H2b`/`H3`) loses to two-component spin models:** In **NGC 1866** (Table 2F), both `H4b` and `H4c` achieve lower BIC than both `H2b` and `H3` under **constant $k^2$** (`H4b = 5070.54`, `H4c = 5067.47` vs. `H2b = 5075.14`, `H3 = 5077.88`) and under **fixed $\alpha_{\rm struct} = 1.00$** (`H4b = 5189.53`, `H4c = 5189.55` vs. `H2b = 5195.35`, `H3 = 5208.44`), while under **fixed $\alpha_{\rm struct} = 1.30$** (disfavoured overall by $+357\text{--}400$ in BIC because over-predicting the colour shift pushes slow rotators off the bMS), `H4a`, `H4b`, `H4c`, and `H5a` are **all** lower in BIC than both `H2b` and `H3`. In **NGC 1856** (Table 2G), under **constant $k^2$**, `H4c` (`5845.94`) slightly edges out `H3` (`5846.76`) and `H4a`/`H4b`/`H4c` all beat `H2b` (`5855.45`), while under **fixed $\alpha_{\rm struct} = 1.00$ and $1.30$** (disfavoured overall by $+102\text{--}279$ in BIC), `H4a`, `H4b`, `H4c`, and `H5a` are all lower in BIC than both `H2b` and `H3`.
- **What holds robustly across the 8 variable-$k^2$ free-$\alpha$ and $\alpha=0.65$ variants:** Across all 8 of these variants in both clusters, narrow two-channel bimodality (`H4a`) and 5% tidal binary braking (`H5a`) remain decisively disfavoured relative to the best models ($\Delta\mathrm{BIC} = +44\text{ to }+81$ above `H2b` in NGC 1866; $+19\text{ to }+50$ above `H3` in NGC 1856), and $\alpha_{\rm struct}$ converges robustly to $0.67\text{--}0.69$ (NGC 1866) and $0.54\text{--}0.62$ (NGC 1856). Unimodal disk-locking `H2b` stays only $+3.3\text{ to }+5.5$ (NGC 1866) and $+2.6\text{ to }+4.2$ (NGC 1856) ahead of relaxed `H4c` (and in NGC 1866 `H4c` beats `H3` under $\alpha=0.65$ and $\sigma_{\ln P}=0$). Only **bimodal disk-locking `H3` in NGC 1856** maintains a strong preference over `H4c` across all 8 variable-$k^2$ free-$\alpha$/$\alpha=0.65$ variants ($\Delta\mathrm{BIC}_{H4c-H3} = +16.8\text{ to }+22.6$).

---

## 5. Prior Art Through December 2026 and Genuine Novelty

We opened and audited the primary literature through Dec 2026:
- **Kamann et al. (2025, MNRAS 542, 2768, `arXiv:2509.02698`):** Published the NGC 1866 & NGC 1856 MUSE $v\sin i$ catalogs, modeled only the rMS with a single Gaussian using Eq. (1)–(2), noted the broad intermediate $v\sin i$ distribution qualitatively, and explicitly left the physical origin of the broad spin distribution and split MS open.
- **Bastian et al. (2025, A&A, `arXiv:2509.07708`):** Compared $v\sin i$ of blue-straggler/bUMS vs. bMS stars across NGC 1850/1866/1856 ($p < 0.025$), arguing against binary-merger formation of the bMS (Wang et al. 2022), without deprojecting the full MS or fitting physical spin-history models.
- **Bastian et al. (2020, MNRAS 495, 1978, `arXiv:2005.01779`):** Proposed qualitatively that pre-MS disk-locking lifetime differences could generate split main sequences without fitting joint $(v\sin i, \Delta_{\rm col}, M)$ likelihoods or deriving the required $\tau_{\rm disk}(M)$ mass scaling.
- **Kamann et al. (2021, MNRAS 508, 2302, `arXiv:2109.06947`):** Measured equal $\sim 5\%$ binary fractions on NGC 1850's bMS and rMS, arguing against tidal binary braking.

**What Is Strictly New Here:** (1) Identification and quantification of the `Id == N24Id + 1` VizieR join convention, Spexxy LSF-floor `e_vsini` selection bias (`88–91%` slow-rotator loss), and Kamann+2025 Eq. (1)–(2) dropped-$\sin^2 i$ variance bias (`-6% to -8%`); (2) first full-MS model-independent Bayesian + non-parametric inclination deprojection across colour, mass (with Be-star right-censoring revealing an age-invariant shared $\langle V_{\rm eq}\rangle(M)$ curve), and radius; (3) exact 2D Roche + ELR11 + MIST WFC3 explanation of NGC 1856's $5.6\times$ larger horizontal gravity-darkening blur via $s_{\rm MS}$ and empirical measurement of $\alpha_{\rm struct} = 0.59\text{--}0.70$; (4) first joint 2D $(v\sin i, \Delta_{\rm UB})$ likelihood test decisively rejecting discrete narrow two-channel bimodality (`H4a`) and 5% tidal binary braking (`H5a`, even with relaxed widths) in both clusters, while showing that unimodal/bimodal disk-locking is otherwise statistically comparable to a relaxed broad-plus-fast two-Gaussian distribution (`H4c`) except for bimodal disk-locking (`H3`) in NGC 1856 (under variable-$k^2$ contraction and fitted/SYCLIST-scale $\alpha_{\rm struct}$); and (5) simultaneous multi-mass test ruling out mass-independent pre-MS disk lifetimes within the rigid-body common-$P_{\rm lock}$ disk-locking framework at $\Delta\mathrm{BIC} = +126.7\text{ to }+268.8$ (and $+35.2\text{ to }+170.9$ without Be stars) even strictly above the Kraft break and measuring $\tau_{\rm disk}(M) \propto M^{-(2.2\text{--}2.8)}$.

---

## 6. Exact Reproduction Command and Weakest Step

**Standalone Reproduction Command** (runs from any working directory on $\le 2$ cores using only bundled files in `data/`):
```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMBA_NUM_THREADS=2 python3 02_deproject_vsini.py && \
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMBA_NUM_THREADS=2 python3 03_spin_history_model.py
```
(`02_deproject_vsini.py` takes ~17 min and generates [part1_deprojection_results.json](file://results/part1_deprojection_results.json); `03_spin_history_model.py` takes ~22 min and generates [part2_spin_history_results.json](file://results/part2_spin_history_results.json). Catalog preparation from raw VizieR downloads is documented in [01_prepare_catalogs.py](file://01_prepare_catalogs.py).)

**Honest Weakest Step & Remaining Limitations:**
1. **Degeneracy Between Disk-Locking and Phenomenological Broad-Plus-Fast Spin Distributions & Photometric Fit Residuals:** At fixed mass (`19 < F438W < 20`), relaxing the two-Gaussian width limits (`H4c`: $\sigma_{\omega_1} \le 1.5, \sigma_{\omega_2} \le 0.6$) matches unimodal disk-locking `H2b` within $\Delta\mathrm{BIC} = +2.9\text{ to }+3.4$ in both clusters (and `H3` within $+1.4$ in NGC 1866), and outperforms both `H2b` and `H3` under constant-$k^2$ contraction or fixed $\alpha_{\rm struct} = 1.00/1.30$. Only bimodal disk-locking `H3` in NGC 1856 clearly beats `H4c` ($\Delta\mathrm{BIC} = +17.8$, and $+16.8\text{ to }+22.6$ across the 8 variable-$k^2$ free-$\alpha$/$\alpha=0.65$ variants). Furthermore, full-footprint HST photometric colour KS $p$-values are low for `H2b`, `H3`, and `H4c` ($p = 0.032\text{--}0.045$ in NGC 1866; $0.0053\text{--}0.0082$ in NGC 1856, alongside NGC 1856 `H2b` $v\sin i$ KS $p=0.044$), pointing to ~4%–5% CDF colour-shape residuals from non-Gaussian photometric/reddening scatter, within-bin mass variation, or simplified fixed-$\alpha_{\rm struct}$ gravity darkening.
2. **Unmodeled 2D Evolutionary Structure & Mass-Dependent Locking Physics:** While $\alpha_{\rm struct} \in [0.59, 0.70]$ empirically absorbs the colour-shift offset between fixed-$R_{\rm pol}$ Roche+MIST and full rotating evolutionary grids (e.g., SYCLIST/ESTER with rotational mixing and polar contraction), our multi-mass disk-locking mapping assumes rigid-body angular momentum conservation from a common initial locking period $P_{\rm lock}$ after disk dispersal. In reality, partial core–envelope decoupling, early pre-MS wind torques, or a mass-dependent convective-to-radiative magnetic decoupling efficiency across $1.6\text{--}3.0\,M_\odot$ could share part of the steep $\gamma \approx 2.2\text{--}2.8$ exponent we attribute to $\tau_{\rm disk}(M) \propto M^{-\gamma}$.
3. **Spectroscopic S/N & Supercritical Outliers:** The public VizieR catalog `J/MNRAS/542/2768` omits per-star spectroscopic S/N, requiring `e_Teff < 500 K` as an unbiased quality proxy and a physical breakup cut (`vsini <= 420 km/s`) in Part 2 to remove 2 (NGC 1866) and 23 (NGC 1856) unflagged supercritical fitting artifacts (`up to 728 km/s`). Full spectrum-level re-extraction of MUSE datacubes (including SB2 and weak-Be screening) and wider-field spectroscopy beyond $r > 40''$ would sharpen both the unimodal-vs-bimodal $p(\tau_{\rm disk})$ distinction (`H2b` vs. `H3`) and the outer-cluster radial photoevaporation test.

---

## 7. References (All Primary Papers Opened and Verified)

- Bastian, N., Kamann, S., Amard, L., et al. (2020), *MNRAS* 495, 1978 (`arXiv:2005.01779`).
- Bastian, N., Kamann, S., Saracino, S., et al. (2025), *A&A* (`arXiv:2509.07708`).
- Choi, J., Dotter, A., Conroy, C., et al. (2016), *ApJ* 823, 102 (MIST v1.2 evolutionary tracks & WFC3 BCs).
- Espinosa Lara, F., & Rieutord, M. (2011), *A&A* 533, A43 (ELR11 radiative gravity darkening).
- Kamann, S., Bastian, N., Gossage, S., et al. (2021), *MNRAS* 508, 2302 (`arXiv:2109.06947`).
- Kamann, S., Bastian, N., Saracino, S., et al. (2025), *MNRAS* 542, 2768 (`arXiv:2509.02698`, VizieR `J/MNRAS/542/2768`).
- Niederhofer, F., Bellini, A., Kozhurina-Platais, V., et al. (2024), *A&A* 689, A162 (HAMSTERS HST catalog, VizieR `J/A+A/689/A162`).
