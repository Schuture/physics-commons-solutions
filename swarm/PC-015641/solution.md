# PC-015641: Gauge-Invariant Expanded-Ensemble Sampler for Localized Bubbles in 3D SU(2)-Higgs Lattice Theory

## 1. Executive Summary

We construct, validate, and benchmark a **gauge-invariant, exact-detailed-balance Markov-chain expanded-ensemble sampler** ([su2higgs_v6.cpp](su2higgs_v6.cpp)) for localized bubbles in the 3D SU(2)-Higgs lattice theory at volumes up to **$60^3 = 216{,}000$ sites** (matching the coarsest production volume at $x = 0.0152473$, $a g_3^2 = 0.5455087$ in Gould, Güyer & Rummukainen, `arXiv:2205.07238`, Table 1, mapped via Moore `hep-lat/9709053` to Kajantie, Laine, Rummukainen & Shaposhnikov `hep-lat/9510020` at $\beta_G = 8.0$, $x_n = 0.018301$, $\beta_{H,c} = 0.3450806$, $\beta_R = 0.00027240$). Every archived run—including all 15 `.cfg` files, CSV time series, logs, converged `W_*.txt` weight tables, and exact replay commands ([commands.sh](commands.sh))—is stored self-contained under `data/`, and [build_summary_and_plots.py](build_summary_and_plots.py) reproduces [scaling_results.json](scaling_results.json) and `fig1`–`fig5` directly from `data/`.

Our revised, self-contained results establish four quantitatively verified points (scope: **`partial`**, Sec. 6):

1. **Volume-independent ($O(V^0)$ sweeps, $O(V^1)$ single-core wall time) traversal of a fixed-window-centre bubble-entry ladder across $15.63\times$ in volume ($L = 24 \to 60$):** Using four fixed physical cosine-tapered spherical shells ($r = [1.5,2.5] \to [2.8,3.8] \to [4.2,5.2] \to [5.5,6.8]$, $\mathcal{O}_3 \in [5.0, 8.5]$), identical weight tables (`data/W_loc_entry_0..3.txt`), identical offsets $\eta = (0.0, -35.574, -73.432, -85.226)$, fixed `nswaps = 10`, and a common global ceiling $M_{\max} = 24{,}000$ ($8.4\sigma_M$ even at $L=60$, eliminating bulk-tail clipping and keeping $N_{\rm cov} = V$ identically on all five runs):
   - Ensemble round-trip times (`0 ↔ 3`): $\tau_{\rm ERT} = 606.1 \pm 105.5\ (L=24)$, $555.6 \pm 106.9\ (L=32)$, $571.4 \pm 124.7\ (L=40)$, $441.2 \pm 75.7\ (L=48)$, and $428.6 \pm 93.5\ (L=60)$ sweeps (`ert = 33, 27, 21, 34, 21`), consistent with a constant $\bar{\tau}_{\rm ERT} = 501.0$ sweeps ($\chi^2/\mathrm{dof} = 2.80/4 = 0.70$). Weighted power-law fits (unscaled Poisson covariance) give **$\tau_{\rm ERT}(V) \propto V^{-0.14 \pm 0.09}$ sweeps** and **$\tau_{\rm ERT}^{\rm wall}(V) \propto V^{+0.86 \pm 0.09}$ CPU wall seconds**.
   - Fixed-table biased partition ratios remain $V$-invariant across all five boxes: $\Delta\tilde{F}_{0\to 1} = 34.36\text{--}35.13$, $\Delta\tilde{F}_{1\to 2} = 37.64\text{--}37.77$, $\Delta\tilde{F}_{2\to 3} = 11.06\text{--}11.86$, total $\Delta\tilde{F}_{0\to 3} = 83.28\text{--}84.66$.
   - The corresponding exact canonical barriers **for a fixed window centre $x_0$** are likewise $V$-invariant across the entire entry range $\mathcal{O}_3 \in [5.0, 8.5]$: $F_{\rm can}^{\rm fix}(\text{ens}=1) - F_0 = 5.38\text{--}6.13$, $F_{\rm can}^{\rm fix}(\text{ens}=2) - F_0 = 17.80\text{--}19.26$, **$F_{\rm can}^{\rm fix}(\text{ens}=3,\,\mathcal{O}_3<6) - F_0 = 24.36\text{--}25.88$ e-folds**, rising cleanly to a weighted mean of $63.9 \pm 0.4$ e-folds across $L = 24\text{--}60$ at $\mathcal{O}_3 \in [8.0, 8.5)$ ($\chi^2/\mathrm{dof} = 3.45/4$; these values refer strictly to a fixed window centre $x_0$, not to the translation-invariant probability of a nucleus anywhere in $V$; Sec. 2.3 and 4.2).

2. **Exact canonical reweighting (`1/(m N_cov)` and Rao–Blackwellized `1/G_eff`) verified at $L = 6$ and across a 19.3-e-fold coexistence barrier at $L = 16$:** We prove in Sec. 2.3 that naive $e^{W_I+\eta_I}/m(U,\Phi,x_0)$ reweighting yields a canonical average weighted by the covered-centre count $N_{\rm cov}(U,\Phi) = \sum_{x_0}\mathbf{1}[m(U,\Phi,x_0)\ge 1]$, and that dividing by $N_{\rm cov}(U,\Phi)$—or using its exact Rao–Blackwellized marginal weight $1/G_{\rm eff}(U,\Phi)$—computed via an exact separable 3D DFT in [su2higgs_v6.cpp](su2higgs_v6.cpp), gives exact unbiased canonical expectations on the covered support $\Omega_{\rm cov} = \{N_{\rm cov}(U,\Phi) \ge 1\}$.
   - On $L=6$ (`data/val_L6_{can,part,full}`, $\bar{R}^2_{{\rm hi},0} = 2.85 > 2.75 = o_{{\rm lo},1}$ guaranteeing $\Omega_{\rm cov} = \Omega$ by pigeonhole with $N_{\rm cov} \in [101, 216]$), naive `1/m` is biased ($2.8751 \pm 0.0040$ vs. canonical $2.8911 \pm 0.0038$, $z = -2.92$), whereas exact `1/(m N_cov)` ($2.8895 \pm 0.0037$, $z = -0.30$) and `1/G_eff` ($2.8890 \pm 0.0035$, $z = -0.42$) recover the canonical mean (Fig. 2a).
   - On $L=16$ at the **exact coexistence point** (`data/eer_L16_val`, 50k sweeps, bridging two local spherical windows across a partial-coverage zone $\bar{R}^2 \in (3.25, 3.50)$ with $\Omega_{\rm cov} = \Omega$ by pigeonhole into a full-volume top subensemble on $[3.50, 7.45]$), both `1/(m N_cov)` ($\chi^2/\mathrm{dof} = 8.45/19 = 0.44$, $\mathrm{ESS} \ge 40.4$) and `1/G_eff` ($\chi^2/\mathrm{dof} = 6.19/19 = 0.33$, $\mathrm{ESS} \ge 107.5$) reproduce `gl_L16`'s entire **19.3-e-fold** canonical free-energy curve at **zero shift**, while naive `1/m` exhibits a $+0.632 \pm 0.007$ e-fold ($+96.3\sigma$ paired) bias inside the partial-coverage zone ($N_{\rm cov} \in [1{,}553, 3{,}074]$, median $2{,}149$; Sec. 3.2, Fig. 2b).

3. **Full-core $L = 24$ bubbles resolved and exact fixed-centre profile $F_{\rm can}^{\rm fix}(\mathcal{O}_3)$ measured:** On $L=24$, `eeloc4_L24_fc` (`W_loc_fc_3.txt`, span $90.55$, 25k sweeps) achieves **5 full-core round trips (`rt = 5`) and 32 ensemble round trips (`ert = 32`, $\tau_{\rm ERT} = 781.2 \pm 138.1$ sw)** across $\mathcal{O}_3 \in [5.0, 12.48]$ (`n(O_3 >= 10) = 1,923`, biased-ensemble `maxloc = 13.83` in $M \in [16\mathrm{k}, 18\mathrm{k})$, rising to `16.24` in $[20\mathrm{k}, 22\mathrm{k})$, smoothed 3D snapshot [bub_loc4_L24.txt](bub_loc4_L24.txt) dropping from $13.06$ at $r=0$ to $1.02$ at $r=11a$). Binned in its own flattened coordinate $\mathcal{O}_3$, every $0.5$-wide bin has effective sample size $\mathrm{ESS} = 82\text{--}176$, giving a smooth exact fixed-centre canonical profile $F_{\rm can}^{\rm fix}(\mathcal{O}_3) - F_0$ climbing from $25.62 \pm 0.47$ at $[5.0, 5.5)$ (matching all five $L=24\text{--}60$ runs through $[8.0, 8.5)$) to $92.40 \pm 0.67$ at $[10.5, 11.0)$ and $111.19 \pm 0.70$ at $[12.0, 12.5)$ (subject to the run's global ceiling $M \le 22{,}000$, which begins binding for $\mathcal{O}_3 \ge 9.0$; Sec. 5.1).

4. **Withdrawal of $L = 24$ `EE-loc4` and `lowk` canonical $F(M)$ values ($M > 2{,}500$), denser-core canonical explanation, and thin-wall match (Sec. 5.2):** Earlier revisions reported $F(16{,}000) = 58.1 \pm 4.0$ (`1/(m N_cov)`) and $55.4 \pm 2.1$ (`1/G_eff`) from `eeloc4_L24_fc` (and $49.1 \pm 4.1$ from `lk_L24_q135`) as canonical $F(M)$ and compared them against the lattice thin-wall scale $\Delta F_{\rm TW}(16{,}000) = 64.7 \pm 1.8$ ($\sigma_{\rm lat} = 0.1183(32)$). We **withdraw** all of these $M > 2{,}500$ `EE-loc4` and `lowk` $F(M)$ estimates, the denser-core explanation of canonical $F(M)$ differences, the `maxloc >= 8.5` zero-shift check, and the thin-wall match resting on them. Direct 3D-DFT coverage evaluation on all 12,500 measurements of the unrestricted `gl_L24_exact` run (`--auxeecfg data/eeloc4_L24_fc.cfg --covevery 2`) shows two quantitative reasons: (a) `eeloc4_L24_fc`'s `rbar_hi` cuts leave up to $76\%$ of canonical bulk configurations outside $\Omega_{\rm cov}$ at intermediate $M$ ($P_{\rm can}(\Omega_{\rm cov} \mid M) = 0.235 \pm 0.030$ at $M = 7{,}600$, $\Delta F_{\rm cov} = +1.45 \pm 0.13$), while at $M = 16{,}000$ coverage recovers to $P_{\rm can}(\Omega_{\rm cov} \mid M) = 0.982 \pm 0.010$ so **even the covered-sector canonical free energy is $F_{\rm can}(16{,}000, \Omega_{\rm cov}) = 41.81 \pm 0.32$**, matching unrestricted `gl_L24_exact` ($41.79 \pm 0.32$, $\Delta F_{\rm cov} = +0.02 \pm 0.01$); and (b) reweighting a 1D $\mathcal{O}_3$- or $Q_{k_1}$-biased run to the orthogonal global coordinate $M$ suffers catastrophic overlap collapse above $M = 2{,}500$ (`ESS = 1.05` for `1/(m N_cov)` and `1.93` for `1/G_eff` at $M = 16{,}000$, missing the dominant $\mathcal{O}_3 \in [5.0, 7.4)$ bulk sector inside $\Omega_{\rm cov}$; identically `ESS = 1.13` in `lk_L24_q135`). Only in the fully covered symmetric phase $M \le 2{,}500$ ($N_{\rm cov} = V$, $\mathrm{ESS} = 20\text{--}717$) do `eeloc4_L24_fc` and `gl_L24_exact` validly agree on $F_{\rm can}(M)$. The corrected sharp-interface thin-wall scale $\Delta F_{\rm TW}(16{,}000) = 64.7 \pm 1.8$ is retained solely as a reference showing why unrestricted $L=24$ `gl_L24_exact` ($41.79 \pm 0.32$) sits $\sim 23$ e-folds below the single-droplet scale and is dominated by homogeneous bulk fluctuations.

---

## 2. Algorithm, Gauge Invariance, and Exact Reweighting

### 2.1 Lattice Action and Observables

Following Kajantie, Laine, Rummukainen & Shaposhnikov (`hep-lat/9510020`), the 3D SU(2)-Higgs lattice action is
$$S[U, \Phi] = \beta_G \sum_{x,\,i<j}\!\left(1 - \frac{1}{2}\operatorname{Tr} P_{ij}(x)\right) - \beta_H \sum_{x,\,i} \frac{1}{2}\operatorname{Tr}\!\left[\Phi^\dagger(x) U_i(x) \Phi(x+\hat{\imath})\right] + \sum_x R^2(x) + \beta_R \sum_x \bigl(R^2(x) - 1\bigr)^2,$$
with $U_i(x) \in \mathrm{SU}(2)$, quaternion Higgs field $\Phi(x)$, local gauge-invariant condensate $R^2(x) = \frac{1}{2}\operatorname{Tr}[\Phi^\dagger(x)\Phi(x)]$, global average $\bar{R}^2 = \frac{1}{V}\sum_x R^2(x)$, and excess condensate $M = V(\bar{R}^2 - \rho_S)$ ($\rho_S = 3.08$). The sampler implements local gauge-invariant $\rho(x)$ in three modes: `raw` ($\rho(x) = R^2(x)$), `smeared1` (1-step gauge-covariant smoothing, `2205.07238` Eq. `eq:smoothing`), and `lowk` ($Q_{k_1} = \frac{1}{V}[\sum_{d=1}^3 |\sum_x \rho(x) e^{i 2\pi x_d/L}|^2]^{1/2}$).

For local subensembles $i = 0,\dots,N_{\rm ens}-1$ centred at an auxiliary lattice site $x_0 \in \mathbb{Z}_L^3$, the window observable is the spherically tapered average
$$\mathcal{O}_i(U,\Phi; x_0) = \frac{\sum_{\delta} w_i(\delta)\,\rho(x_0 + \delta)}{\sum_{\delta} w_i(\delta)}, \qquad w_i(\delta) = \begin{cases} 1, & |\delta| \le r_{{\rm in},i}, \\ \frac{1}{2}\!\left[1 + \cos\!\left(\frac{\pi(|\delta|-r_{{\rm in},i})}{r_{{\rm out},i}-r_{{\rm in},i}}\right)\right], & r_{{\rm in},i} < |\delta| < r_{{\rm out},i}, \\ 0, & |\delta| \ge r_{{\rm out},i}. \end{cases}$$

### 2.2 Joint Target Distribution and Detailed-Balance Moves

The extended state $(U, \Phi, I, x_0)$ is sampled from
$$\pi(U, \Phi, I, x_0) = \frac{1}{\mathcal{Z}} \exp\!\Bigl(-S[U,\Phi] - W_I\bigl(\mathcal{O}_I(U,\Phi; x_0)\bigr) - \eta_I\Bigr)\,\mathbf{1}_I(U, \Phi; x_0),$$
where $\mathbf{1}_I = \mathbf{1}[\mathcal{O}_I \in [o_{{\rm lo},I}, o_{{\rm hi},I}] \wedge \bar{R}^2 \in [\bar{R}^2_{{\rm lo},I}, \bar{R}^2_{{\rm hi},I}]]$ and $W_I$ is a piecewise-linear spline table (`WeightTable`). Each Monte Carlo sweep executes: (1) 1 Kennedy–Pendleton SU(2) heatbath + 1 gauge overrelaxation sweep; (2) 1 Metropolis-corrected Gaussian Higgs heatbath + 1 Higgs overrelaxation sweep accepting with $\min(1, e^{-\Delta W_I})\mathbf{1}_I$; (3) `nshifts` nearest-neighbor $\pm\hat{\mu}$ shifts plus 1 uniform global shift of $x_0$ on $\mathbb{Z}_L^3$; and (4) `nswaps` symmetric $I \to I \pm 1$ proposals accepting with $\min(1, e^{-[W_j(\mathcal{O}_j)+\eta_j - W_I(\mathcal{O}_I)-\eta_I]})\mathbf{1}_j$. All shift and swap proposal counts are state-independent, preserving exact detailed balance.

### 2.3 Exact Canonical Reweighting (`1/(m N_cov)` and `1/G_eff`) and Fixed-Centre Barriers

Define the per-centre multiplicity $m(U,\Phi,x_0) = \sum_{j=0}^{N_{\rm ens}-1} \mathbf{1}_j(U,\Phi; x_0)$ and the **covered-centre count**
$$N_{\rm cov}(U,\Phi) = \sum_{x_0 \in \mathbb{Z}_L^3} \mathbf{1}\bigl[m(U,\Phi,x_0) \ge 1\bigr] \in \{0, 1, \dots, V\}.$$
Evaluating the expectation of $f(U,\Phi)\,e^{W_I(\mathcal{O}_I)+\eta_I}/m(U,\Phi,x_0)$ under $\pi$ gives
$$\mathbb{E}_\pi\!\left[f(U,\Phi)\,\frac{e^{W_I(\mathcal{O}_I(x_0))+\eta_I}}{m(U,\Phi,x_0)}\right]
= \frac{1}{\mathcal{Z}} \int \mathcal{D}U\,\mathcal{D}\Phi\, f(U,\Phi)\, e^{-S[U,\Phi]} \sum_{x_0 \in \mathbb{Z}_L^3} \sum_{I=0}^{N_{\rm ens}-1} \frac{\mathbf{1}_I(U,\Phi; x_0)}{m(U,\Phi,x_0)}
= \frac{1}{\mathcal{Z}} \int \mathcal{D}U\,\mathcal{D}\Phi\, f(U,\Phi)\, N_{\rm cov}(U,\Phi)\, e^{-S[U,\Phi]}.$$
Thus naive $1/m$ weights configurations by $N_{\rm cov}(U,\Phi)$ and is biased whenever `rbar_hi` cuts leave some centres uncovered.

On the covered support $\Omega_{\rm cov} = \{(U,\Phi) : N_{\rm cov}(U,\Phi) \ge 1\}$, **exact canonical expectations conditioned on $\Omega_{\rm cov}$** are obtained by either:
1. **Corrected Horvitz–Thompson (`1 / (m N_cov)`):**
   $$\mathbb{E}_{\rm can}[f \mid \Omega_{\rm cov}] = \frac{\mathbb{E}_\pi\!\left[f(U,\Phi)\,\dfrac{e^{W_I(\mathcal{O}_I(x_0))+\eta_I}}{m(U,\Phi,x_0)\, N_{\rm cov}(U,\Phi)}\right]}{\mathbb{E}_\pi\!\left[\dfrac{e^{W_I(\mathcal{O}_I(x_0))+\eta_I}}{m(U,\Phi,x_0)\, N_{\rm cov}(U,\Phi)}\right]}.$$
2. **Exact Rao–Blackwellized (marginalized over $(I, x_0)$) weight (`1 / G_eff`):**
   $$\mathbb{E}_{\rm can}[f \mid \Omega_{\rm cov}] = \frac{\mathbb{E}_\pi\!\left[f(U,\Phi)\,/\,G_{\rm eff}(U,\Phi)\right]}{\mathbb{E}_\pi\!\left[1\,/\,G_{\rm eff}(U,\Phi)\right]}, \qquad G_{\rm eff}(U,\Phi) = \sum_{x_0 \in \mathbb{Z}_L^3} \sum_{j=0}^{N_{\rm ens}-1} e^{-W_j(\mathcal{O}_j(U,\Phi; x_0)) - \eta_j}\,\mathbf{1}_j(U,\Phi; x_0).$$
   Since $\mathbb{E}_\pi[e^{W_I+\eta_I}/(m\,N_{\rm cov}) \mid U,\Phi] = 1/G_{\rm eff}(U,\Phi)$, the Rao–Blackwell theorem guarantees lower variance. Both $N_{\rm cov}(U,\Phi)$ and $\ln G_{\rm eff}(U,\Phi)$ are computed exactly in [su2higgs_v6.cpp](su2higgs_v6.cpp) (`CoverageCalc`, `--covevery`) via a separable 3D DFT of $\rho(x)$ against the precomputed window spectra $\hat{w}_j(k)^*/(V v_{w,j})$.

Two practical conditions are required for these identities to yield valid finite-sample canonical estimates of an observable such as $F_{\rm can}(M) = -\ln P_{\rm can}(M)$:
- **Coverage ($\Omega_{\rm cov}$):** $\mathbb{E}_{\rm can}[f \mid \Omega_{\rm cov}]$ equals the unrestricted canonical average $\mathbb{E}_{\rm can}[f]$ only when $\Omega_{\rm cov}$ captures the canonical support of interest ($P_{\rm can}(\Omega_{\rm cov} \mid M) \approx 1$). Whenever $\Omega_{\rm cov} \subsetneq \Omega$, the exact covered-sector free energy differs from the unrestricted canonical free energy by $F_{\rm can}(M, \Omega_{\rm cov}) - F_{\rm can}(M) = -\ln P_{\rm can}(\Omega_{\rm cov} \mid M) \ge 0$ (assuming full coverage at the reference bin).
- **Importance-sampling overlap (`ESS`):** Even inside $\Omega_{\rm cov}$, reweighting a run flattened in a local variable $\mathcal{O}_3$ (or $Q_{k_1}$) to an orthogonal global variable $M$ fails if the biased chain does not visit the dominant canonical sub-region at fixed $M$, diagnosed directly by effective sample size $\mathrm{ESS} = (\sum_t w_t)^2 / \sum_t w_t^2 \approx 1$ (Sec. 5.2).

Finally, for single-ensemble **fixed-window-centre** canonical free-energy differences (used to characterize both the $L=24\text{--}60$ entry ladder and the $L=24$ full-core profile), conditioning on $I = k$ *without* dividing by $m$ yields, by translation invariance of $S[U,\Phi]$,
$$\mathbb{E}_\pi\!\left[\mathbf{1}[I=k, A(x_0)]\, e^{W_k(\mathcal{O}_k(x_0))+\eta_k}\right] = \frac{V}{\mathcal{Z}} \int \mathcal{D}U\,\mathcal{D}\Phi\, e^{-S[U,\Phi]}\,\mathbf{1}_k(U,\Phi; 0)\,\mathbf{1}_{A(0)},$$
so $F_{\rm can}^{\rm fix}(k, A) - F_{\rm can}^{\rm fix}(0) = -\ln\bigl(\mathbb{E}_\pi[\mathbf{1}[I=k,A]\,e^{W_k+\eta_k}] / \mathbb{E}_\pi[\mathbf{1}[I=0]\,e^{W_0+\eta_0}]\bigr)$ is strictly the canonical free-energy cost of event $A$ (subject to $\mathbf{1}_k$ and $\mathbf{1}_0$'s global $\bar{R}^2$ bounds) **at a fixed window centre $x_0$** (`fixed_centre_F` in [analyze_ee.py](analyze_ee.py)). Because $W_3(\mathcal{O}_3)$ flattens $\mathcal{O}_3$ directly, binning $A$ in $\mathcal{O}_3$ avoids overlap collapse completely ($\mathrm{ESS} = 82\text{--}176$).

---

## 3. Parameters and Validation Gates

### 3.1 Continuum-Lattice Mapping and Lattice Surface Tension

At $\beta_G = 8.0$, Moore's $O(a)$ matching factors (`hep-lat/9709053`: $Z_g = 0.91658$, $Z_m = 0.96845$) map `2205.07238`'s benchmark $(x = 0.0152473,\, a g_3^2 = 0.5455087)$ to `hep-lat/9510020`'s coexistence point:
$$\beta_G = 8.0, \qquad x_n = 0.018301, \qquad \beta_{H,c} = 0.3450806, \qquad \beta_R = 0.00027240,$$
with coexistence condensate jump $\Delta R^2 = 13.31$ (`hep-lat/9510020`, $m_H^* = 35\text{ GeV}$). From `hep-lat/9510020` (`table:sigma`), the dimensionless surface tension is $\sigma/(T_c^*)^3 = 0.0917(25)$. Using `hep-lat/9510020`'s unimproved matching $g_3^2 / T_c^* = 0.44015$ and $a g_3^2 = 4/\beta_G = 0.50$, we obtain $a T_c^* = 0.50 / 0.44015 = 1.1360$ and the surface tension **in lattice units**:
$$\sigma_{\rm lat} = \frac{\sigma a^2}{T_c^*} = \frac{\sigma}{(T_c^*)^3}\,(a T_c^*)^2 = 0.0917(25) \times (1.13598)^2 = 0.1183(32),$$
which sets the sharp-interface spherical-droplet reference scale $\Delta F_{\rm TW}(M) = \sigma_{\rm lat}\cdot 4\pi R^2$ ($R = [3M/(4\pi\cdot 13.31)]^{1/3} = 6.60a$ and $\Delta F_{\rm TW}(16{,}000) = 64.7 \pm 1.8$ at $M = 16{,}000$).

### 3.2 Unit, Gauge-Invariance, 3D-DFT, and $L = 6$ Reweighting Tests

All tests in [test_unit.py](test_unit.py) pass:
- **Local SU(2) gauge invariance & incremental drift:** plaquette, hopping, action, and observable invariance to machine precision ($\le 1.8 \times 10^{-15}$); incremental drift $\le 4.4 \times 10^{-15}$; pure-gauge strong coupling ($\beta_G = 0.5, L = 8$) matches analytic $u(0.5)$.
- **Exact 3D-DFT `N_cov` / `log_Geff` unit test (`--task cov_unit`):** matches brute-force evaluation over all $x_0 \in \mathbb{Z}_L^3$ identically in integer `ncov` and to $\le 8.9 \times 10^{-16}$ on `val_L6_part.cfg` at $L = 6, 15, 16, 24$, as well as in the nontrivial partial-coverage regime $0 < N_{\rm cov} < V$ ($\mathrm{err} = 0$ on `val_L6_part.cfg` at $N_{\rm cov} = 155/216$, $\le 2.7 \times 10^{-15}$ on `eer_L16_val.cfg` at $N_{\rm cov} = 2{,}503/4{,}096$, and $\le 2.8 \times 10^{-13}$ on `eeloc4_L24_fc.cfg` bubble configurations at $N_{\rm cov} = 2{,}043/13{,}824$, taking $1\text{--}2\text{ ms}$ per call at $L=24$).
- **$L = 6$ partial- vs. full-coverage reweighting proof** ($\beta_G = 8.0, \beta_H = 0.340, \beta_R = 0.0003$, 60k sweeps each, archived in `data/val_L6_{can,part,full}.{cfg,csv,log}`, Fig. 2a):
  - Canonical ($W = 0$): $\langle \bar{R}^2 \rangle = 2.89114 \pm 0.00378$.
  - Partial coverage (`val_L6_part`, `ens=0` cut at `rbar_hi = 2.85`, `ens=1` local `o_lo = 2.75`, guaranteeing $N_{\rm cov} \ge 1$ everywhere by pigeonhole since $\frac{1}{V}\sum_{x_0}\mathcal{O}_1(x_0) = \bar{R}^2 > 2.85 > 2.75$, giving $\Omega_{\rm cov} = \Omega$ identically with $N_{\rm cov} \in [101, 216]$, mean $198.7$):
    - Naive `1/m`: $2.87506 \pm 0.00400$ (**$z = -2.92$**, biased low because high-$\bar{R}^2$ configs have smaller $N_{\rm cov}$).
    - Exact `1/(m N_cov)`: $2.88954 \pm 0.00374$ (**$z = -0.30$**).
    - Exact Rao–Blackwell `1/G_eff`: $2.88897 \pm 0.00350$ (**$z = -0.42$**).
  - Full coverage (`val_L6_full`, no `rbar_hi`, $N_{\rm cov} = 216$ identically): `1/m` and `1/(m N_cov)` are identical ($2.88463 \pm 0.00293$, $z = -1.36$) and `1/G_eff` matches ($2.88480 \pm 0.00274$, $z = -1.36$).
- **$L = 16$ coexistence 19.3-e-fold canonical reweighting validation** ($\beta_G = 8.0, \beta_H = 0.3450806, \beta_R = 0.00027240$, archived in `data/eer_L16_val.{cfg,csv,log}`, `data/W_eer_L16_{0,1,2}.txt`, 50k sweeps, `rt = 6`, `ert = 18`, `visits = 10399, 11249, 28352`, Fig. 2b):
  - Bridges two local windows (`ens=0`: $r=[1.5,2.5]$, $\bar{R}^2 \le 3.25$; `ens=1`: $r=[2.8,3.8]$, $o_{{\rm lo},1} = 3.24 < 3.25$ guaranteeing $\Omega_{\rm cov} = \Omega$ by pigeonhole, $\bar{R}^2 \le 4.00$) into a full-volume top subensemble (`ens=2`: $\bar{R}^2 \in [3.50, 7.45]$).
  - Across all 19 non-anchor bins spanning the **19.3-e-fold** coexistence barrier (`gl_L16` peak $19.32 \pm 0.37$ vs. `eer_L16_val` $19.53 \pm 0.58$ at $\bar{R}^2 = 6.39$), **zero-shift** agreement with `gl_L16` is exact: $\chi^2/\mathrm{dof} = 8.45/19 = 0.44$ for `1/(m N_cov)` ($\min \mathrm{ESS} = 40.4$) and $\chi^2/\mathrm{dof} = 6.19/19 = 0.33$ for `1/G_eff` ($\min \mathrm{ESS} = 107.5$).
  - Inside the partial-coverage zone $\bar{R}^2 \in (3.25, 3.50)$ where only `ens=1` is active ($N_{\rm cov} \in [1{,}553, 3{,}074]$, median $2{,}149$, $\ln(4096/2149) = 0.645$), naive `1/m` gives $F = 3.420 \pm 0.075$ ($z = +2.88$ vs. `gl_L16`'s $2.983 \pm 0.132$; paired bias $+0.632 \pm 0.007$ e-folds, $+96.3\sigma$), whereas exact `1/(m N_cov)` ($2.788 \pm 0.074$, $z = -1.29$) and `1/G_eff` ($2.791 \pm 0.080$, $z = -1.24$) remove the coverage bias completely (Fig. 2b inset).

![Canonical reweighting validation at L=6 and L=16 coexistence and overlap diagnostic at L=24](fig2_reweight_check.png)

---

## 4. Volume-Scaling Benchmark (`EE-loc4`, $L = 24 \to 60$)

All production runs executed single-threaded (`OMP_NUM_THREADS=1`, `nor=1`, `nhiggs=1`, `meas=2`) at $\beta_G = 8.0$, $x_n = 0.018301$, $\beta_H = 0.3450806$, $\beta_R = 0.00027240$. All raw files (including every `.cfg`) are archived in `data/`, verified bit-for-bit against [commands.sh](commands.sh), and summarized in [scaling_results.json](scaling_results.json).

### 4.1 Complete Archived Run Table

| Run | Method | $L$ | $V=L^3$ | Sweeps | Wall [s] | ms/sw | `rt` | `ert` | $\tau_{\rm ERT}$ [sw] | $\tau_{\rm ERT}$ [s] | `acc_sw` | `acc_sh` | `ml_{16-18k}` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `gl_L16` | `global` | 16 | 4,096 | 25k | 118.9 | 4.76 | 5 | 0 | — | — | — | 1.000 | 10.43 |
| `eer_L16_val` | `ee_val_L16` | 16 | 4,096 | 50k | 239.8 | 4.80 | 6 | 18 | $2777.8 \pm 654.7$ | 13.3 | 0.149 | 0.859 | — |
| `gl_L24_exact` | `global` (+aux cov) | 24 | 13,824 | 25k | 450.4 | 18.02 | 8 | 0 | — | — | — | 1.000 | 7.27 |
| `lk_L24_q80` | `lowk` ($q_{\rm hi}=0.80$) | 24 | 13,824 | 25k | 478.5 | 19.14 | 7 | 0 | — | — | — | 0.000 | 9.47 |
| `lk_L24_q135` | `lowk` ($q_{\rm hi}=1.35$) | 24 | 13,824 | 25k | 495.3 | 19.81 | 3 | 0 | — | — | — | 0.000 | 10.89 |
| `eeloc4_L24_flat3` | `ee_loc4_fc` (tilted $W_3$) | 24 | 13,824 | 30k | 577.4 | 19.25 | 0 | 59 | $508.5 \pm 66.2$ | 9.8 | 0.096 | 0.360 | — |
| `eeloc4_L24_fc` | `ee_loc4_fc` (flat $W_3$) | 24 | 13,824 | 25k | 415.4 | 16.62 | **5** | **32** | $781.2 \pm 138.1$ | 13.0 | 0.072 | 0.338 | **13.83**† |
| `eeloc4_L24_gold` | `ee_loc4` (entry) | 24 | 13,824 | 20k | 371.3 | 18.57 | 0 | **33** | **$606.1 \pm 105.5$** | **11.3** | 0.088 | 0.380 | — |
| `eeloc4_L32_gold` | `ee_loc4` (entry) | 32 | 32,768 | 15k | 699.5 | 46.64 | 1 | **27** | **$555.6 \pm 106.9$** | **25.9** | 0.094 | 0.390 | — |
| `eeloc4_L40_prod` | `ee_loc4` (entry) | 40 | 64,000 | 12k | 1,107.9 | 92.32 | 0 | **21** | **$571.4 \pm 124.7$** | **52.8** | 0.088 | 0.389 | — |
| `eeloc4_L48_prod` | `ee_loc4` (entry) | 48 | 110,592 | 15k | 2,288.4 | 152.56 | 0 | **34** | **$441.2 \pm 75.7$** | **67.3** | 0.091 | 0.364 | — |
| `eeloc4_L60_prod` | `ee_loc4` (entry) | 60 | 216,000 | 9k | 2,536.9 | 281.88 | 4 | **21** | **$428.6 \pm 93.5$** | **120.8** | 0.089 | 0.362 | — |

† Biased-ensemble mean $\max_{x_0}\mathcal{O}_{r=3}(x_0)$ in $M \in [16\mathrm{k}, 18\mathrm{k})$; rises to $16.24$ for $M \in [20\mathrm{k}, 22\mathrm{k})$. Note `rt` for `eeloc4_L60_prod` reflects natural $\sigma_M \approx 2{,}859$ bulk fluctuations combined with entry nuclei crossing $M \in [600, 16{,}000]$, not full-core bubbles ($\max \mathcal{O}_3 = 8.50$). `gl_L24_exact` was replayed with identical seed `401` and passive `--auxeecfg data/eeloc4_L24_fc.cfg --covevery 2`, preserving all 12,500 Markov-chain measurements bit-for-bit (`rt = 8`, `acc_h = 0.9972`) while adding exact 3D-DFT coverage on every measured row.

![EE-loc4 volume scaling in sweeps and single-core wall seconds from L=24 to L=60](fig1_scaling.png)

### 4.2 Biased Partition-Ratio Invariance & Fixed-Window-Centre Entry Barriers

For the five headline runs (`eeloc4_L24_gold` through `eeloc4_L60_prod`), all four local windows (`W_loc_entry_0..3.txt`), offsets $\eta = (0, -35.574, -73.432, -85.226)$, and $\mathcal{O}_3 \in [5.0, 8.5]$ are held **strictly fixed** with a common global ceiling $M_{\max} = 24{,}000$ ($8.4\sigma_M$ even at $L=60$, $\max M \le 18{,}348$ across all five runs, so `ncov = V` identically on every sampled configuration—zero bulk clipping):

| Run | $L$ | `visits` | `ov 0↔1` | `ov 1↔2` | `ov 2↔3` | $\Delta\tilde{F}_{0\to 1}$ | $\Delta\tilde{F}_{1\to 2}$ | $\Delta\tilde{F}_{2\to 3}$ | $\Delta\tilde{F}_{0\to 3}$ | $F_{\rm can}^{\rm fix}(1)-F_0$ | $F_{\rm can}^{\rm fix}(2)-F_0$ | $F_{\rm can}^{\rm fix}(3,\,\mathcal{O}_3<6)-F_0$ | $\max\mathcal{O}_3$ | `ncov` |
|---|---:|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `eeloc4_L24_gold` | 24 | `1377,3995,4963,9665` | `0.278/0.087` | `0.148/0.089` | `0.567/0.065` | 34.51 | 37.64 | 11.13 | 83.28 | 6.01 | 18.53 | **$24.60 \pm 0.57$** | 8.50 | `13824` |
| `eeloc4_L32_gold` | 32 | `1210,3151,3447,7192` | `0.266/0.111` | `0.137/0.090` | `0.580/0.076` | 34.62 | 37.77 | 11.06 | 83.44 | 5.84 | 18.91 | **$24.71 \pm 0.72$** | 8.50 | `32768` |
| `eeloc4_L40_prod` | 40 | `1944,3016,3629,3411` | `0.273/0.126` | `0.186/0.084` | `0.611/0.084` | 35.13 | 37.67 | 11.86 | 84.66 | 6.13 | 19.26 | **$25.88 \pm 0.37$** | 8.47 | `64000` |
| `eeloc4_L48_prod` | 48 | `1198,4022,4937,4843` | `0.225/0.097` | `0.144/0.084` | `0.577/0.086` | 34.36 | 37.65 | 11.81 | 83.83 | 5.38 | 17.80 | **$24.36 \pm 0.39$** | 8.48 | `110592` |
| `eeloc4_L60_prod` | 60 | `1083,2395,2785,2737` | `0.242/0.128` | `0.176/0.083` | `0.624/0.063` | 34.78 | 37.71 | 11.81 | 84.30 | 5.66 | 18.29 | **$25.02 \pm 0.49$** | 8.50 | `216000` |

As derived in Sec. 2.3, $\Delta\tilde{F}_{i\to i+1} = -(\eta_{i+1}-\eta_i)-\ln(v_{i+1}/v_i)$ is the fixed-table biased partition ratio, whereas $F_{\rm can}^{\rm fix}(k, A) - F_0$ is the exact canonical free energy **for a fixed window centre $x_0$**. Across all five volumes ($15.63\times$ in $V$), the entire fixed-centre curve $F_{\rm can}^{\rm fix}(\mathcal{O}_3) - F_0$ collapses cleanly across $\mathcal{O}_3 \in [5.0, 8.5]$ (Fig. 5 left: $24.36\text{--}25.88$ at $[5.0, 5.5)$ up to a weighted mean of $63.92 \pm 0.40$ at $[8.0, 8.5)$, $\chi^2/\mathrm{dof} = 3.45/4$: $62.97\text{--}64.35$ for $L=24,32,48,60$ and $67.35 \pm 3.28$ with $n=16$ for $L=40$, matching `eeloc4_L24_fc`'s $64.17 \pm 0.53$). Weighted fits (unscaled Poisson uncertainties) yield:
$$\tau_{\rm ERT}(V) = 2251\,V^{-0.135 \pm 0.089}\ \text{sweeps}\quad (\text{constant }\bar{\tau}=501.0\text{ sw},\ \chi^2/\mathrm{dof}=2.80/4),\qquad \tau_{\rm ERT}^{\rm wall}(V) = 3.29\times 10^{-3}\,V^{+0.859 \pm 0.089}\ \text{s}.$$

![Fixed-centre canonical barrier invariance across L=24..60 and L=24 exact 3D-DFT coverage N_cov](fig5_lowk_snr_and_df.png)

---

## 5. $L = 24$ Full-Core Bubble Resolution, Fixed-Centre Profile, and Canonical $F(M)$ Audit

### 5.1 Full-Core Bubbles and Exact Fixed-Centre $F_{\rm can}^{\rm fix}(\mathcal{O}_3)$ in `eeloc4_L24_fc`

Using the flattened window-3 table `data/W_loc_fc_3.txt` (`o in [5.0, 12.5]`, span $90.55$) with balanced offsets $\eta = (0, -36.603, -72.828, -88.365)$ and per-ensemble `rbar_hi` cuts ($M_{\rm cut} = 2{,}500, 6{,}000, 13{,}000, 22{,}000$), `eeloc4_L24_fc` (25k sweeps) achieves `rt = 5`, `ert = 32` ($\tau_{\rm ERT} = 781.2 \pm 138.1$ sw), balanced visits (`4262, 5417, 5031, 10290`), and `n(O_3 >= 10) = 1,923` (`1,591` in $[10.5, 12.5]$). Its saved 5-step covariantly smoothed 3D snapshot ([bub_loc4_L24.txt](bub_loc4_L24.txt), Fig. 4) shows a compact spherical broken-phase droplet dropping from $|\Phi_s|^2 = 13.06$ at $r=0$ to $1.02$ at $r=11a$.

Because `W_loc_fc_3.txt` flattens $\mathcal{O}_3$ directly, the **exact fixed-window-centre canonical free-energy profile** $F_{\rm can}^{\rm fix}(\mathcal{O}_3) - F_0$ is well-sampled across every $0.5$-wide bin (`ens=0` reference $\mathrm{ESS} = 467$, with `rbar_hi(0)` excluding only $0.11\%$ or $0.001$ e-folds of the symmetric peak as checked directly on `gl_L24_exact`; Fig. 5 left):

| $\mathcal{O}_3$ bin | `n` | `ESS` | $F_{\rm can}^{\rm fix}(\mathcal{O}_3) - F_0$ [$k_B T$] | $\langle M \rangle_{\rm can}$ | Notes |
|---|---:|---:|---:|---:|---|
| $[5.0, 5.5)$ | 264 | 125.4 | $25.62 \pm 0.47$ | 3,685 | Matches $L=24\text{--}60$ (`24.36–25.88`) |
| $[6.0, 6.5)$ | 375 | 126.4 | $38.92 \pm 0.39$ | 5,768 | Matches $L=24\text{--}60$ (`37.79–39.32`) |
| $[7.0, 7.5)$ | 329 | 115.0 | $52.10 \pm 0.45$ | 8,618 | Matches $L=24\text{--}60$ (`50.67–53.32`) |
| $[8.0, 8.5)$ | 295 | 107.9 | $64.17 \pm 0.53$ | 12,477 | Matches $L=24\text{--}60$ (`62.97–67.35`) |
| $[9.0, 9.5)$ | 322 | 129.7 | $75.31 \pm 0.57$ | 17,098 | Compact core; $7\%$ weight in $M>21\mathrm{k}$ |
| $[10.0, 10.5)$ | 332 | 111.7 | $86.60 \pm 0.60$ | 19,446 | Ceiling binds ($29\%$ in $M>21\mathrm{k}$) |
| $[10.5, 11.0)$ | 356 | 119.0 | $92.40 \pm 0.67$ | 19,811 | Conditioned on $M \le 22{,}000$ ($25\%$) |
| $[11.5, 12.0)$ | 488 | 135.3 | $104.82 \pm 0.72$ | 20,821 | Conditioned on $M \le 22{,}000$ ($50\%$) |
| $[12.0, 12.5)$ | 324 | 176.1 | $111.19 \pm 0.70$ | 21,091 | Conditioned on $M \le 22{,}000$ ($64\%$) |

(All 15 bins are stored in `F_fix_O3_profile` in [scaling_results.json](scaling_results.json); note that $F_{\rm can}^{\rm fix}(\mathcal{O}_3 \in [10.5, 12.5]) - F_0 = 92.39 \pm 0.67$ is dominated by the bottom $[10.5, 11.0)$ bin and, like all bins with $\mathcal{O}_3 \ge 9.0$, is explicitly conditioned on the run's ceiling $M \le 22{,}000$.)

![Resolved localized 3D electroweak bubble snapshot and radial profile on L=24](fig4_bubble_profile.png)

### 5.2 Audit of $L = 24$ Canonical $F(M)$: Withdrawal of `EE-loc4` / `lowk` $F(M)$ ($M > 2{,}500$), Coverage Probability, and Thin-Wall Scale

We **withdraw** the values previously reported from `eeloc4_L24_fc` as canonical $F(M)$ above $M = 2{,}500$ (specifically $58.1 \pm 4.0$ via `1/(m N_cov)` and $55.4 \pm 2.1$ via `1/G_eff` at $M = 16{,}000$), together with the earlier biased `1/m - ln(24^3)` low-$k$ agreement claim ($\chi^2/\mathrm{dof} = 2.69/6$), the $M > 2{,}500$ `lowk` $F(M)$ curves (`49.1 ± 4.1` at $M=16{,}000$), the `maxloc >= 8.5` conditional $F(M)$ check, the denser-core explanation of canonical $F(M)$ differences, and the thin-wall comparison resting on those values.

An exact unbiased canonical estimator of $F(M)$ (or of the covered-sector $F_{\rm can}(M, \Omega_{\rm cov})$) must agree across samplers on the same support; sampling denser cores in the biased distribution $\pi$ cannot legitimately raise a converged canonical $F(M)$ estimate above the unrestricted value `41.79 ± 0.32` from `gl_L24_exact`. Evaluating `eeloc4_L24_fc.cfg` coverage directly on all 12,500 measurements of `gl_L24_exact` (`--auxeecfg data/eeloc4_L24_fc.cfg --covevery 2`, 8 round trips, paired on the exact same rows so $F_{\rm can}(M, \Omega_{\rm cov}) - F_{\rm can}(M) = \Delta F_{\rm cov}$ identically in every bin) and computing the effective sample size $\mathrm{ESS} = (\sum w)^2 / \sum w^2$ in every $M$ bin isolates both reasons quantitatively (Figs. 2c, 3 left, 5 right):

| $M$ | Unrestricted $F_{\rm can}(M)$ (`gl_L24_exact`) | Covered $F_{\rm can}(M, \Omega_{\rm cov})$ (`gl_L24_exact`) | $P_{\rm can}(\Omega_{\rm cov} \mid M)$ | $\Delta F_{\rm cov}$ | `gl` ESS | `lk135` ESS | `fc` `1/(m N_cov)` ESS | `fc` `1/G_eff` ESS | Thin-wall ref. ($\sigma_{\rm lat}=0.1183$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 600 | $0.00 \pm 0.00$ | $0.00 \pm 0.00$ | $1.000 \pm 0.000$ | $+0.00 \pm 0.00$ | 743.2 | 2,091.6 | 241.5 | 716.8 | — |
| 2,000 | $2.57 \pm 0.07$ | $2.57 \pm 0.07$ | $1.000 \pm 0.000$ | $+0.00 \pm 0.00$ | 544.1 | 200.3 | 19.7 | 87.9 | 16.17 |
| 4,800 | $11.83 \pm 0.11$ | $11.83 \pm 0.11$ | $1.000 \pm 0.000$ | $+0.00 \pm 0.00$ | 505.9 | 2.1 | 52.0 | 14.8 | 28.99 |
| 7,600 | $21.56 \pm 0.24$ | $23.01 \pm 0.24$ | $0.235 \pm 0.030$ | $+1.45 \pm 0.13$ | 342.1 | 5.7 | 2.6 | 2.0 | 39.39 |
| 10,400 | $29.81 \pm 0.32$ | $30.16 \pm 0.35$ | $0.705 \pm 0.032$ | $+0.35 \pm 0.05$ | 559.7 | 1.7 | 1.1 | 1.2 | 48.55 |
| 13,200 | $36.26 \pm 0.30$ | $36.36 \pm 0.31$ | $0.907 \pm 0.015$ | $+0.10 \pm 0.02$ | 548.6 | 1.7 | 2.2 | 1.5 | 56.91 |
| **16,000** | **$41.79 \pm 0.32$** | **$41.81 \pm 0.32$** | **$0.982 \pm 0.010$** | **$+0.02 \pm 0.01$** | **212.1** | **1.1** | **1.05** | **1.93** | **$64.70 \pm 1.76$** |
| 17,400 | $44.02 \pm 0.38$ | $44.02 \pm 0.38$ | $1.000 \pm 0.000$ | $+0.00 \pm 0.00$ | 210.9 | 3.0 | 1.9 | 2.0 | 68.42 |
| 18,800 | $46.21 \pm 0.39$ | $46.21 \pm 0.39$ | $1.000 \pm 0.000$ | $+0.00 \pm 0.00$ | 116.3 | 1.5 | 1.5 | 1.2 | 72.04 |

Three conclusions follow directly from this audit:
1. **Exact support cut ($\Omega_{\rm cov}$):** In `eeloc4_L24_fc.cfg`, `rbar_hi(1)` turns off `ens=1` at $M = 6{,}000$, causing $P_{\rm can}(\Omega_{\rm cov} \mid M)$ to dip to $0.235 \pm 0.030$ at $M = 7{,}600$ ($\Delta F_{\rm cov} = +1.45 \pm 0.13$ e-folds; Fig. 3 left inset and Fig. 5 right). By $M = 16{,}000$, however, $\bar{R}^2 = 4.24$ fluctuates above $o_{{\rm lo},3} = 5.0$ at hundreds of window centres even in homogeneous bulk configurations (median $N_{\rm cov} = 508$ in `gl_L24_exact`), restoring $P_{\rm can}(\Omega_{\rm cov} \mid M = 16{,}000) = 0.982 \pm 0.010$ and $F_{\rm can}(16{,}000, \Omega_{\rm cov}) = 41.81 \pm 0.32$ ($\Delta F_{\rm cov} = +0.02 \pm 0.01$).
2. **Catastrophic overlap collapse (`ESS ~ 1`) in orthogonal reweighting to $M$:** Although `1/(m N_cov)` and `1/G_eff` are formally exact on $\Omega_{\rm cov}$ (verified at $L=6$, across 19.3 e-folds on $L=16$ when bridged to a full-volume top subensemble in `eer_L16_val`, and in the fully covered symmetric phase $M \le 2{,}500$ on $L=24$, where `eeloc4_L24_fc` gives $2.46 \pm 0.29$ and $2.83 \pm 0.12$ vs. `gl_L24_exact`'s $2.57 \pm 0.07$ at $M = 2{,}000$), at $M = 16{,}000$ the canonical weights inside `eeloc4_L24_fc` span $50$ e-folds with $\mathrm{ESS} = 1.05$ (`1/(m N_cov)`, a single configuration carrying $97.6\%$ of the bin weight) and $\mathrm{ESS} = 1.93$ (`1/G_eff`, $68.9\%$). Evaluating `eeloc4_L24_fc`'s exact marginal weight $G_{\rm eff}(U,\Phi)$ on `gl_L24_exact` proves this directly: $\ln \mathbb{E}_{\rm can}[G_{\rm eff} \mid M \approx 16\mathrm{k},\,\text{bulk}] = +16.16$ vs. $\ln \mathbb{E}_{\rm can}[G_{\rm eff} \mid M \approx 600] = -14.57$, so inside the biased ensemble $\pi_{\rm fc}$, bulk configurations at $M \approx 16{,}000$ occur with relative probability $e^{-41.79 + 16.16 + 14.57} = e^{-11.07} = 1.57 \times 10^{-5}$—predicting only **$0.034$ bulk visits** in the entire 12,500-sample run vs. $194$ observed compact-core samples (a $1.7 \times 10^{-4}$ suppression of bulk states inside $\pi_{\rm fc}$; observed $\min\mathcal{O}_3 = 7.40$, completely missing the dominant $\mathcal{O}_3 \in [5.0, 7.4)$ bulk sector inside $\Omega_{\rm cov}$). The same overlap collapse affects `lk_L24_q135` ($\mathrm{ESS} = 1.13$ at $M = 16{,}000$, $\min Q_{k_1} = 0.618$, missing bulk $Q_{k_1} \approx 0.28$), `lk_L24_q80` ($\mathrm{ESS} = 2.57$), and the previously plotted `maxloc >= 8.5` conditional $F(M)$ curve ($\mathrm{ESS} = 1.00\text{--}2.06$ for $M \ge 11\mathrm{k}$, and $1.00$ / $1.01$ at $M = 16{,}000$). Hence none of those $M > 2{,}500$ curves is a valid canonical $F(M)$ estimate.
3. **Biased-ensemble branch separation and thin-wall reference:** What `eeloc4_L24_fc` *does* show cleanly in Fig. 3 right is **biased-ensemble branch separation**: in $\pi$, `gl_L24_exact` populates homogeneous bulk configurations (`maxloc = 7.27` at $M \in [16\mathrm{k}, 18\mathrm{k})$), `lk_L24_q135` populates intermediate modulations (`10.89`), and `eeloc4_L24_fc` populates compact broken-phase bubble cores (`13.83`, rising to `16.24` in $[20\mathrm{k}, 22\mathrm{k})$). Meanwhile, comparing unrestricted canonical `gl_L24_exact` ($F_{\rm can}(16{,}000) = 41.79 \pm 0.32$) with the corrected lattice thin-wall droplet scale $\Delta F_{\rm TW}(16{,}000) = 64.7 \pm 1.8$ ($\sigma_{\rm lat} = 0.1183(32)$) confirms why unrestricted $L = 24$ canonical $F_{\rm can}(M)$ is $\sim 23$ e-folds below the single-droplet scale and bulk-dominated; no claim is made that `EE-loc4` reproduces $\Delta F_{\rm TW}(16{,}000)$.

![Canonical bulk free energy on L=24 and biased-ensemble condensation anatomy](fig3_condensation_3way.png)

---

## 6. Scope, Limitations, and What Remains Open

This work constitutes a **`partial`** result toward PC-015641. What is established and reproducible from the files in this folder is: (i) an exact-detailed-balance, gauge-invariant expanded-ensemble sampler ([su2higgs_v6.cpp](su2higgs_v6.cpp)) with exact 3D-DFT reweighting (`1/(m N_cov)` and Rao–Blackwellized `1/G_eff`), verified against exact canonical Monte Carlo at $L=6$ and across a 19.3-e-fold coexistence barrier at $L=16$ (`eer_L16_val` vs. `gl_L16`, zero-shift $\chi^2/\mathrm{dof} = 8.45/19$ and $6.19/19$); (ii) $O(V^0)$-sweep ($O(V^1)$-wall) volume scaling across $L=24 \to 60$ for a fixed-window-centre bubble-entry ladder ($\mathcal{O}_3 \in [5.0, 8.5]$, $F_{\rm can}^{\rm fix}(\mathcal{O}_3<6)-F_0 \approx 24.4\text{--}25.9$ e-folds) with zero bulk clipping ($N_{\rm cov}=V$); and (iii) full-core 3D bubble sampling ($\mathcal{O}_3 \in [5.0, 12.48]$, `rt = 5`, `ert = 32`) and high-ESS ($\mathrm{ESS} = 82\text{--}176$) fixed-window-centre canonical free-energy measurement $F_{\rm can}^{\rm fix}(\mathcal{O}_3) - F_0$ on $L=24$.

Still open:
1. **Full-core $O(V^0)$ scaling at $L = 32\text{--}60$:** The five headline $L=24 \to 60$ scaling runs intentionally bound $\mathcal{O}_3 \le 8.5$ (entry ladder); extending the flattened full-core `W_loc_fc_3.txt` ($\mathcal{O}_3 \le 12.5$) to $L=32\text{--}60$ remains to be timed.
2. **Full-box canonical bubble-branch free energy at large volume:** Reweighting a purely local 1D $\mathcal{O}_3$-biased run to global $M$ collapses to $\mathrm{ESS} \sim 1$ wherever bulk configurations dominate $P_{\rm can}(M)$. Extracting full-box nucleation probabilities (without fixed-centre conditioning or global-ceiling cuts) will require either a full-volume top subensemble with controlled overlap into the supercooled critical-bubble sector (where bubbles dominate over bulk at large $V$) or explicit 2D/bubble-sector conditioning with verified $\mathrm{ESS} \gg 1$.
3. **Supercooled critical-bubble sampling & published nucleation rates:** All archived production runs are at coexistence ($\beta_H = 0.3450806$, one coupling $x_n = 0.018301$, one bare lattice spacing $\beta_G = 8.0$). Supercooled `EE-loc4` production, reproduction of published rates in `2205.07238`, multiple lattice spacings for $a \to 0$, weaker couplings $x$, and real-time Langevin dynamical prefactors $A_{\rm dyn}$ remain open.
4. **Unarchived secondary ablations omitted:** Earlier secondary exploratory runs whose raw files were not archived in this folder are omitted so that every reported number is 100% reproducible from `data/`.

---

## 7. File Inventory and Exact Reproducibility

Every file required to inspect, check, or replay all 15 archived runs is included in this folder:
- **Source & tests:** [su2higgs_v6.cpp](su2higgs_v6.cpp) (final production sampler with `--covevery` / `--auxeecfg` 3D-DFT `CoverageCalc`), [su2higgs.cpp](su2higgs.cpp), [test_unit.py](test_unit.py).
- **Analysis, plotting, & replay scripts:** [commands.sh](commands.sh) (exact compile and run commands with seeds for every archived run), [build_summary_and_plots.py](build_summary_and_plots.py) (rebuilds [scaling_results.json](scaling_results.json) and `fig1`–`fig5` solely from `data/`), [analyze_ee.py](analyze_ee.py), [run_scaling.py](run_scaling.py), [transfer_weights.py](transfer_weights.py), [pilot_muca.py](pilot_muca.py), [make_plots.py](make_plots.py).
- **Archived raw data in `data/` (15 runs, complete `.cfg` + `.csv` + `.log` + `W_*.txt`):**
  - Five headline scaling runs: `data/eeloc4_L{24_gold,32_gold,40_prod,48_prod,60_prod}.{cfg,csv,log}` and converged `data/W_loc_entry_{0,1,2,3}.txt`.
  - $L=24$ comparison & full-core runs: `data/{gl_L24_exact,lk_L24_q80,lk_L24_q135,eeloc4_L24_flat3,eeloc4_L24_fc}.{cfg,csv,log}`, `data/W_{gl_L24,lk_L24_q80,lk_L24_q135}.txt`, `data/W_loc_flat_{0,1,2,3}.txt`, `data/W_loc_fc_3.txt`, Stage-A initial weights `data/W_loc_{0,1,2,3}.txt`, and snapshot `data/bub_loc4_L24_fc.txt` (copied to [bub_loc4_L24.txt](bub_loc4_L24.txt), with reference $L=20$ subcritical profile [bub_L20_crit.txt](bub_L20_crit.txt) retained for Fig. 4).
  - $L=6$ & $L=16$ exact-reweighting validations: `data/val_L6_{can,part,full}.{cfg,csv,log}`, `data/W_val_L6_{0,1}.txt`, `data/gl_L16.{cfg,csv,log}`, `data/W_gl_L16.txt`, `data/eer_L16_val.{cfg,csv,log}`, `data/W_eer_L16_{0,1,2}.txt`.
- **Outputs & documentation:** [README.md](README.md), [solution.md](solution.md), [scaling_results.json](scaling_results.json), [result.json](result.json), [ISSUE.md](ISSUE.md), [RESPONSE.md](RESPONSE.md), `fig1_scaling.png`–`fig5_lowk_snr_and_df.png`.

To compile and verify all numbers from the archived `data/` files:
```bash
g++ -O3 -std=c++17 -march=native -fopenmp su2higgs_v6.cpp -o su2higgs_v6
python3 test_unit.py
python3 build_summary_and_plots.py
```
To rerun any individual simulation verbatim, execute the corresponding command in [commands.sh](commands.sh).
