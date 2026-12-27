# PC-015641: Gauge-Invariant Expanded-Ensemble Sampler for Localized Bubbles in 3D SU(2)-Higgs Lattice Theory

## 1. Executive Summary

We construct, validate, and benchmark a **gauge-invariant, exact-detailed-balance Markov-chain expanded-ensemble sampler** ([su2higgs_v6.cpp](file://su2higgs_v6.cpp)) for localized bubbles in the 3D SU(2)-Higgs lattice theory at volumes up to **$60^3 = 216{,}000$ sites** (matching the coarsest production volume at $x = 0.0152473$, $a g_3^2 = 0.5455087$ in Gould, Güyer & Rummukainen, `arXiv:2205.07238`, Table 1, mapped via Moore `hep-lat/9709053` to Kajantie, Laine, Rummukainen & Shaposhnikov `hep-lat/9510020` at $\beta_G = 8.0$, $x_n = 0.018301$, $\beta_{H,c} = 0.3450806$, $\beta_R = 0.00027240$). Every archived run—including CSV time series, logs, `.cfg` files, converged `W_*.txt` weight tables, and exact replay commands ([commands.sh](file://commands.sh))—is stored self-contained under `data/`, and [build_summary_and_plots.py](file://build_summary_and_plots.py) reproduces [scaling_results.json](file://scaling_results.json) and `fig1`–`fig5` directly from `data/`.

Our revised, self-contained results establish four quantitatively verified points (scope: **`partial`**, Sec. 6):

1. **Volume-independent ($O(V^0)$ sweeps, $O(V^1)$ single-core wall time) traversal of a fixed-window-centre bubble-entry ladder across $15.63\times$ in volume ($L = 24 \to 60$):** Using four fixed physical cosine-tapered spherical shells ($r = [1.5,2.5] \to [2.8,3.8] \to [4.2,5.2] \to [5.5,6.8]$, $\mathcal{O}_3 \in [5.0, 8.5]$), identical weight tables (`data/W_loc_entry_0..3.txt`), identical offsets $\eta = (0.0, -35.574, -73.432, -85.226)$, fixed `nswaps = 10`, and a common global ceiling $M_{\max} = 24{,}000$ ($>8.4\sigma_M$ even at $L=60$, eliminating bulk-tail clipping and keeping $N_{\rm cov} = V$ identically on all five runs):
   - Ensemble round-trip times (`0 ↔ 3`): $\tau_{\rm ERT} = 606.1 \pm 105.5\ (L=24)$, $555.6 \pm 106.9\ (L=32)$, $571.4 \pm 124.7\ (L=40)$, $441.2 \pm 75.7\ (L=48)$, and $428.6 \pm 93.5\ (L=60)$ sweeps (`ert = 33, 27, 21, 34, 21`), consistent with a constant $\bar{\tau}_{\rm ERT} = 501.0$ sweeps ($\chi^2/\mathrm{dof} = 2.80/4 = 0.70$). Weighted power-law fits (unscaled Poisson covariance) give **$\tau_{\rm ERT}(V) \propto V^{-0.14 \pm 0.09}$ sweeps** and **$\tau_{\rm ERT}^{\rm wall}(V) \propto V^{+0.86 \pm 0.09}$ CPU wall seconds**.
   - Fixed-table biased partition ratios remain $V$-invariant across all five boxes: $\Delta\tilde{F}_{0\to 1} = 34.36\text{–}35.13$, $\Delta\tilde{F}_{1\to 2} = 37.64\text{–}37.77$, $\Delta\tilde{F}_{2\to 3} = 11.06\text{–}11.86$, total $\Delta\tilde{F}_{0\to 3} = 83.28\text{–}84.66$.
   - The corresponding exact canonical entry barriers **for a fixed window centre $x_0$** are likewise $V$-invariant: $F_{\rm can}^{\rm fix}(\text{ens}=1) - F_0 = 5.38\text{–}6.13$, $F_{\rm can}^{\rm fix}(\text{ens}=2) - F_0 = 17.80\text{–}19.26$, and **$F_{\rm can}^{\rm fix}(\text{ens}=3,\,\mathcal{O}_3<6) - F_0 = 24.36\text{–}25.88$ e-folds** (these values explicitly refer to a fixed window centre $x_0$, not to the translation-invariant probability of a nucleus anywhere in $V$; Sec. 2.3 and 4.2).

2. **Corrected exact canonical reweighting (`1/(m N_cov)` and Rao–Blackwellized `1/G_eff`) verified at $L = 6$:** We correct the Horvitz–Thompson formula in Sec. 2.3: weighting by $e^{W_I+\eta_I}/m(U,\Phi,x_0)$ produces a canonical expectation weighted by $N_{\rm cov}(U,\Phi) = \sum_{x_0}\mathbf{1}[m(U,\Phi,x_0)\ge 1]$, so it is biased whenever `rbar_hi` cuts leave some centres uncovered. Dividing by $N_{\rm cov}(U,\Phi)$—or using its exact Rao–Blackwellized marginal weight $1/G_{\rm eff}(U,\Phi)$—computed to `< 4.1e-13` via an exact separable 3D DFT in [su2higgs_v6.cpp](file://su2higgs_v6.cpp), restores unbiased canonical averages. On $L=6$ (`data/val_L6_{can,part,full}`), where a partial `rbar_hi = 2.85` cut gives $N_{\rm cov} \in [101, 216]$, naive `1/m` is biased ($2.8751 \pm 0.0040$ vs. canonical $2.8911 \pm 0.0038$, $z = -2.92$), whereas exact `1/(m N_cov)` ($2.8895 \pm 0.0037$, $z = -0.30$) and `1/G_eff` ($2.8890 \pm 0.0035$, $z = -0.42$) both recover the exact canonical value.

3. **Full-core $L = 24$ bubbles resolved with exact reweighting; biased $-\ln(24^3)$ low-$k$ comparison withdrawn:** On $L=24$, `eeloc4_L24_fc` (`W_loc_fc_3.txt`, span $90.55$, 25k sweeps) achieves **5 full-core round trips (`rt = 5`) and 32 ensemble round trips (`ert = 32`, $\tau_{\rm ERT} = 781.2 \pm 138.1$ sw)** across $\mathcal{O}_3 \in [5.0, 12.48]$ (`n(O_3 >= 10) = 1,923`, fixed-centre barrier $F_{\rm can}^{\rm fix}(\mathcal{O}_3 \in [10.5, 12.5]) - F_0 = 92.39 \pm 0.67$, smoothed profile [bub_loc4_L24.txt](file://bub_loc4_L24.txt) dropping from $13.06$ at $r=0$ to $1.02$ at $r=11a$). Exact 3D-DFT evaluation reveals $N_{\rm cov} \approx 951\text{–}2{,}814$ for $M \in [2{,}500, 20{,}000]$ (NOT $O(1)$), so the earlier submission's `1/m - ln(24^3)` estimator over-subtracted by $\sim 7\text{–}8$ e-folds. We withdraw the earlier $L=24$ `chi2/dof = 2.69/6` claim against `lowk` and replace it with the exact zero-shift `1/(m N_cov)` and `1/G_eff` analysis (Sec. 5.2).

4. **Corrected lattice thin-wall comparison ($\sigma_{\rm lat} = 0.1183(32)$):** Converting `hep-lat/9510020`'s $\sigma/(T_c^*)^3 = 0.0917(25)$ with $g_3^2 = 0.44015\,T_c^*$ and $a = 4/(\beta_G g_3^2)$ gives $a T_c^* = 1.1360$ and $\sigma_{\rm lat} = \sigma a^2 / T_c^* = 0.1183(32)$, yielding $\Delta F_{\rm TW}(M=16{,}000) = 64.7 \pm 1.8$ (not $50.2$). Our exact unbiased $L=24$ `EE-loc4` values at $M = 16{,}000$ ($58.1 \pm 4.0$ via `1/(m N_cov)`, $55.4 \pm 2.1$ via `1/G_eff`) lie $6\text{–}9$ e-folds below the sharp-interface thin-wall asymptote, consistent with finite wall thickness and periodic-box overlap at $2R/L = 13.2/24 = 0.55$, and well above both `global` ($41.8$, homogeneous bulk) and `lowk` $Q_{k_1}\le 1.35$ ($49.1 \pm 4.1$, lower-core modulations).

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
Evaluating the expectation of $f(U,\Phi)\,e^{W_I(\mathcal{O}_I)+\eta_I}/m(U,\Phi,x_0)$ under $\pi$ directly gives
$$\mathbb{E}_\pi\!\left[f(U,\Phi)\,\frac{e^{W_I(\mathcal{O}_I(x_0))+\eta_I}}{m(U,\Phi,x_0)}\right]
= \frac{1}{\mathcal{Z}} \int \mathcal{D}U\,\mathcal{D}\Phi\, f(U,\Phi)\, e^{-S[U,\Phi]} \sum_{x_0 \in \mathbb{Z}_L^3} \sum_{I=0}^{N_{\rm ens}-1} \frac{\mathbf{1}_I(U,\Phi; x_0)}{m(U,\Phi,x_0)}
= \frac{1}{\mathcal{Z}} \int \mathcal{D}U\,\mathcal{D}\Phi\, f(U,\Phi)\, N_{\rm cov}(U,\Phi)\, e^{-S[U,\Phi]},$$
because the inner sum over $I$ equals $1$ when $m(U,\Phi,x_0)\ge 1$ and $0$ when $m(U,\Phi,x_0)=0$. Thus the naive $1/m$ weight gives a canonical average **weighted by $N_{\rm cov}(U,\Phi)$**; it is unbiased only when $N_{\rm cov}(U,\Phi)$ is constant across configurations (e.g., $N_{\rm cov} = V$ identically when at least one ensemble covers every centre $x_0$), and is biased whenever an `rbar_hi` cut turns off `ens=0` and leaves some centres uncovered.

On the covered support $\Omega_{\rm cov} = \{(U,\Phi) : N_{\rm cov}(U,\Phi) \ge 1\}$, **exact unbiased canonical expectations** are obtained by either:
1. **Corrected Horvitz–Thompson (`1 / (m N_cov)`):**
   $$\mathbb{E}_{\rm can}[f \mid \Omega_{\rm cov}] = \frac{\mathbb{E}_\pi\!\left[f(U,\Phi)\,\dfrac{e^{W_I(\mathcal{O}_I(x_0))+\eta_I}}{m(U,\Phi,x_0)\, N_{\rm cov}(U,\Phi)}\right]}{\mathbb{E}_\pi\!\left[\dfrac{e^{W_I(\mathcal{O}_I(x_0))+\eta_I}}{m(U,\Phi,x_0)\, N_{\rm cov}(U,\Phi)}\right]}.$$
2. **Exact Rao–Blackwellized (marginalized over $(I, x_0)$) weight (`1 / G_eff`):**
   $$\mathbb{E}_{\rm can}[f \mid \Omega_{\rm cov}] = \frac{\mathbb{E}_\pi\!\left[f(U,\Phi)\,/\,G_{\rm eff}(U,\Phi)\right]}{\mathbb{E}_\pi\!\left[1\,/\,G_{\rm eff}(U,\Phi)\right]}, \qquad G_{\rm eff}(U,\Phi) = \sum_{x_0 \in \mathbb{Z}_L^3} \sum_{j=0}^{N_{\rm ens}-1} e^{-W_j(\mathcal{O}_j(U,\Phi; x_0)) - \eta_j}\,\mathbf{1}_j(U,\Phi; x_0).$$
   Since $\mathbb{E}_\pi[e^{W_I+\eta_I}/(m\,N_{\rm cov}) \mid U,\Phi] = 1/G_{\rm eff}(U,\Phi)$, the Rao–Blackwell theorem guarantees lower variance while remaining exact even when $N_{\rm cov} = V$ with strongly varying weights across $x_0$. Both $N_{\rm cov}(U,\Phi)$ and $\ln G_{\rm eff}(U,\Phi)$ are computed exactly in [su2higgs_v6.cpp](file://su2higgs_v6.cpp) (`CoverageCalc`, flag `--covevery`) via a separable 3D DFT of $\rho(x)$ against the precomputed window spectra $\hat{w}_j(k)^*/(V v_{w,j})$.

Finally, for single-ensemble **fixed-window-centre** canonical free-energy differences (used to characterize the local entry barrier of `EE-loc4`), conditioning on $I = k$ *without* dividing by $m$ yields, by translation invariance of $S[U,\Phi]$,
$$\mathbb{E}_\pi\!\left[\mathbf{1}[I=k, A(x_0)]\, e^{W_k(\mathcal{O}_k(x_0))+\eta_k}\right] = \frac{V}{\mathcal{Z}} \int \mathcal{D}U\,\mathcal{D}\Phi\, e^{-S[U,\Phi]}\,\mathbf{1}_k(U,\Phi; 0)\,\mathbf{1}_{A(0)},$$
so $F_{\rm can}^{\rm fix}(k, A) - F_{\rm can}^{\rm fix}(0) = -\ln\bigl(\mathbb{E}_\pi[\mathbf{1}[I=k,A]\,e^{W_k+\eta_k}] / \mathbb{E}_\pi[\mathbf{1}[I=0]\,e^{W_0+\eta_0}]\bigr)$ is strictly the canonical free-energy cost of event $A$ **at a fixed window centre $x_0$** (implemented in `fixed_centre_F` in [analyze_ee.py](file://analyze_ee.py)). By contrast, the translation-invariant full-box free energy of finding a localized nucleus *anywhere* in $V$ is reduced by translational entropy relative to the fixed-centre value.

---

## 3. Parameters and Validation Gates

### 3.1 Continuum-Lattice Mapping and Lattice Surface Tension

At $\beta_G = 8.0$, Moore's $O(a)$ matching factors (`hep-lat/9709053`: $Z_g = 0.91658$, $Z_m = 0.96845$) map `2205.07238`'s benchmark $(x = 0.0152473,\, a g_3^2 = 0.5455087)$ to `hep-lat/9510020`'s coexistence point:
$$\beta_G = 8.0, \qquad x_n = 0.018301, \qquad \beta_{H,c} = 0.3450806, \qquad \beta_R = 0.00027240,$$
with coexistence condensate jump $\Delta R^2 = 13.31$ (`hep-lat/9510020`, $m_H^* = 35\text{ GeV}$). From `hep-lat/9510020` (`table:sigma`), the dimensionless surface tension is $\sigma/(T_c^*)^3 = 0.0917(25)$. Using `hep-lat/9510020`'s unimproved matching $g_3^2 / T_c^* = 0.44015$ and $a g_3^2 = 4/\beta_G = 0.50$, we obtain $a T_c^* = 0.50 / 0.44015 = 1.1360$ and the surface tension **in lattice units**:
$$\sigma_{\rm lat} = \frac{\sigma a^2}{T_c^*} = \frac{\sigma}{(T_c^*)^3}\,(a T_c^*)^2 = 0.0917(25) \times (1.13598)^2 = 0.1183(32).$$

### 3.2 Unit, Gauge-Invariance, 3D-DFT, and $L = 6$ Reweighting Tests

All tests in [test_unit.py](file://test_unit.py) pass:
- **Local SU(2) gauge invariance & incremental drift:** plaquette, hopping, action, and observable invariance to machine precision ($\le 1.8 \times 10^{-15}$); incremental drift $\le 2.1 \times 10^{-14}$; pure-gauge strong coupling ($\beta_G = 0.5, L = 8$) matches analytic $u(0.5)$.
- **Exact 3D-DFT `N_cov` / `log_Geff` unit test (`--task cov_unit`):** matches brute-force evaluation over all $x_0 \in \mathbb{Z}_L^3$ identically in integer `ncov` and to `8.9e-16` ($L=6$), `2.8e-14` ($L=15, 16$), and `4.1e-13` ($L=24$, `2.55 ms` per call for 4 windows).
- **$L = 6$ partial- vs. full-coverage reweighting proof** ($\beta_G = 8.0, \beta_H = 0.340, \beta_R = 0.0003$, 60k sweeps each, archived in `data/val_L6_{can,part,full}.{cfg,csv,log}`, Fig. 2 left):
  - Canonical ($W = 0$): $\langle \bar{R}^2 \rangle = 2.89114 \pm 0.00378$.
  - Partial coverage (`val_L6_part`, `ens=0` cut at `rbar_hi = 2.85`, `ens=1` local `o_lo = 2.75`, guaranteeing $N_{\rm cov} \ge 1$ everywhere by pigeonhole with $N_{\rm cov} \in [101, 216]$, mean $198.7$):
    - Naive `1/m`: $2.87506 \pm 0.00400$ (**$z = -2.92$**, biased low because high-$\bar{R}^2$ configs have smaller $N_{\rm cov}$).
    - Exact `1/(m N_cov)`: $2.88954 \pm 0.00374$ (**$z = -0.30$**).
    - Exact Rao–Blackwell `1/G_eff`: $2.88897 \pm 0.00350$ (**$z = -0.42$**).
  - Full coverage (`val_L6_full`, no `rbar_hi`, $N_{\rm cov} = 216$ identically): `1/m` and `1/(m N_cov)` are identical ($2.88463 \pm 0.00293$, $z = -1.36$) and `1/G_eff` matches ($2.88480 \pm 0.00274$, $z = -1.36$).

![Verification of exact canonical reweighting on L=6 and L=24 localized branch](file://fig2_reweight_check.png)

---

## 4. Volume-Scaling Benchmark (`EE-loc4`, $L = 24 \to 60$)

All production runs executed single-threaded (`OMP_NUM_THREADS=1`, `nor=1`, `nhiggs=1`, `meas=2`) at $\beta_G = 8.0$, $x_n = 0.018301$, $\beta_H = 0.3450806$, $\beta_R = 0.00027240$. All raw files are archived in `data/` and summarized in [scaling_results.json](file://scaling_results.json).

### 4.1 Complete Archived Run Table

| Run | Method | $L$ | $V=L^3$ | Sweeps | Wall [s] | ms/sw | `rt` | `ert` | $\tau_{\rm ERT}$ [sw] | $\tau_{\rm ERT}$ [s] | `acc_sw` | `acc_sh` | `ml_{16-18k}` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `gl_L16` | `global` | 16 | 4,096 | 25k | 118.9 | 4.76 | 5 | 0 | — | — | — | 1.000 | 10.43 |
| `gl_L24_exact` | `global` | 24 | 13,824 | 25k | 467.9 | 18.72 | 8 | 0 | — | — | — | 1.000 | 7.27 |
| `lk_L24_q80` | `lowk` ($q_{\rm hi}=0.80$) | 24 | 13,824 | 25k | 478.5 | 19.14 | 7 | 0 | — | — | — | 0.000 | 9.47 |
| `lk_L24_q135` | `lowk` ($q_{\rm hi}=1.35$) | 24 | 13,824 | 25k | 495.3 | 19.81 | 3 | 0 | — | — | — | 0.000 | 10.89 |
| `eeloc4_L24_flat3` | `ee_loc4_fc` (tilted $W_3$) | 24 | 13,824 | 30k | 577.4 | 19.25 | 0 | 59 | $508.5 \pm 66.2$ | 9.8 | 0.096 | 0.360 | — |
| `eeloc4_L24_fc` | `ee_loc4_fc` (flat $W_3$) | 24 | 13,824 | 25k | 415.4 | 16.62 | **5** | **32** | $781.2 \pm 138.1$ | 13.0 | 0.072 | 0.338 | **13.83**† |
| `eeloc4_L24_gold` | `ee_loc4` (entry) | 24 | 13,824 | 20k | 371.3 | 18.57 | 0 | **33** | **$606.1 \pm 105.5$** | **11.3** | 0.088 | 0.380 | — |
| `eeloc4_L32_gold` | `ee_loc4` (entry) | 32 | 32,768 | 15k | 699.5 | 46.64 | 1 | **27** | **$555.6 \pm 106.9$** | **25.9** | 0.094 | 0.390 | — |
| `eeloc4_L40_prod` | `ee_loc4` (entry) | 40 | 64,000 | 12k | 1,107.9 | 92.32 | 0 | **21** | **$571.4 \pm 124.7$** | **52.8** | 0.088 | 0.389 | — |
| `eeloc4_L48_prod` | `ee_loc4` (entry) | 48 | 110,592 | 15k | 2,288.4 | 152.56 | 0 | **34** | **$441.2 \pm 75.7$** | **67.3** | 0.091 | 0.364 | — |
| `eeloc4_L60_prod` | `ee_loc4` (entry) | 60 | 216,000 | 9k | 2,536.9 | 281.88 | 4 | **21** | **$428.6 \pm 93.5$** | **120.8** | 0.089 | 0.362 | — |

† Mean $\max_{x_0}\mathcal{O}_{r=3}(x_0)$ in $M \in [16\mathrm{k}, 18\mathrm{k})$; rises to $16.4$ for $M \in [20\mathrm{k}, 22\mathrm{k})$. Note `rt` for `eeloc4_L60_prod` reflects natural $\sigma_M \approx 2{,}846$ bulk fluctuations combined with entry nuclei crossing $M \in [600, 16{,}000]$, not full-core bubbles ($\max \mathcal{O}_3 = 8.50$).

![EE-loc4 volume scaling in sweeps and single-core wall seconds from L=24 to L=60](file://fig1_scaling.png)

### 4.2 Biased Partition-Ratio Invariance & Fixed-Window-Centre Entry Barriers

For the five headline runs (`eeloc4_L24_gold` through `eeloc4_L60_prod`), all four local windows (`W_loc_entry_0..3.txt`), offsets $\eta = (0, -35.574, -73.432, -85.226)$, and $\mathcal{O}_3 \in [5.0, 8.5]$ are held **strictly fixed** with a common global ceiling $M_{\max} = 24{,}000$ ($>8.4\sigma_M$ even at $L=60$, so `ncov = V` identically on every sampled configuration—zero bulk clipping!):

| Run | $L$ | `visits` | `ov 0↔1` | `ov 1↔2` | `ov 2↔3` | $\Delta\tilde{F}_{0\to 1}$ | $\Delta\tilde{F}_{1\to 2}$ | $\Delta\tilde{F}_{2\to 3}$ | $\Delta\tilde{F}_{0\to 3}$ | $F_{\rm can}^{\rm fix}(1)-F_0$ | $F_{\rm can}^{\rm fix}(2)-F_0$ | $F_{\rm can}^{\rm fix}(3,\,\mathcal{O}_3<6)-F_0$ | $\max\mathcal{O}_3$ | `ncov` |
|---|---:|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `eeloc4_L24_gold` | 24 | `1377,3995,4963,9665` | `0.278/0.087` | `0.148/0.089` | `0.567/0.065` | 34.51 | 37.64 | 11.13 | 83.28 | 6.01 | 18.53 | **$24.60 \pm 0.57$** | 8.50 | `13824` |
| `eeloc4_L32_gold` | 32 | `1210,3151,3447,7192` | `0.266/0.111` | `0.137/0.090` | `0.580/0.076` | 34.62 | 37.77 | 11.06 | 83.44 | 5.84 | 18.91 | **$24.71 \pm 0.72$** | 8.50 | `32768` |
| `eeloc4_L40_prod` | 40 | `1944,3016,3629,3411` | `0.273/0.126` | `0.186/0.084` | `0.611/0.084` | 35.13 | 37.67 | 11.86 | 84.66 | 6.13 | 19.26 | **$25.88 \pm 0.37$** | 8.47 | `64000` |
| `eeloc4_L48_prod` | 48 | `1198,4022,4937,4843` | `0.225/0.097` | `0.144/0.084` | `0.577/0.086` | 34.36 | 37.65 | 11.81 | 83.83 | 5.38 | 17.80 | **$24.36 \pm 0.39$** | 8.48 | `110592` |
| `eeloc4_L60_prod` | 60 | `1083,2395,2785,2737` | `0.242/0.128` | `0.176/0.083` | `0.624/0.063` | 34.78 | 37.71 | 11.81 | 84.30 | 5.66 | 18.29 | **$25.02 \pm 0.49$** | 8.50 | `216000` |

As derived in Sec. 2.3, $\Delta\tilde{F}_{i\to i+1} = -(\eta_{i+1}-\eta_i)-\ln(v_{i+1}/v_i)$ is the fixed-table biased partition ratio (invariant across $V$ for fixed $W_i$), whereas $F_{\rm can}^{\rm fix}(k, A) - F_0$ is the exact canonical free energy **for a fixed window centre $x_0$**. Across all five volumes ($15.63\times$ in $V$), $F_{\rm can}^{\rm fix}(\text{ens}=3,\,\mathcal{O}_3<6) - F_0$ remains flat at **$24.36\text{–}25.88$ e-folds** (`25.12 ± 0.28` and `25.62 ± 0.47` in the $L=24$ full-core runs `eeloc4_L24_flat3` and `eeloc4_L24_fc`). Weighted fits (unscaled Poisson uncertainties) yield:
$$\tau_{\rm ERT}(V) = 2251\,V^{-0.135 \pm 0.089}\ \text{sweeps}\quad (\text{constant }\bar{\tau}=501.0\text{ sw},\ \chi^2/\mathrm{dof}=2.80/4),\qquad \tau_{\rm ERT}^{\rm wall}(V) = 3.29\times 10^{-3}\,V^{+0.859 \pm 0.089}\ \text{s}.$$

![EE-loc4 fixed-centre volume invariance and L=24 coverage count N_cov(U,Phi)](file://fig5_lowk_snr_and_df.png)

---

## 5. $L = 24$ Full-Core Bubble Resolution, Exact Reweighting Comparison, and Corrected Thin-Wall Analysis

### 5.1 Full-Core Bubbles in `eeloc4_L24_fc`

Using the flattened window-3 table `data/W_loc_fc_3.txt` (`o in [5.0, 12.5]`, span $90.55$) with balanced offsets $\eta = (0, -36.603, -72.828, -88.365)$ and per-ensemble `rbar_hi` cuts ($M_{\rm cut} = 2{,}500, 6{,}000, 13{,}000, 22{,}000$), `eeloc4_L24_fc` (25k sweeps) achieves `rt = 5`, `ert = 32` ($\tau_{\rm ERT} = 781.2 \pm 138.1$ sw), balanced visits (`4262, 5417, 5031, 10290`), and `n(O_3 >= 10) = 1,923` (`1,591` in $[10.5, 12.5]$), with fixed-window-centre full-core barrier $F_{\rm can}^{\rm fix}(\mathcal{O}_3 \in [10.5, 12.5]) - F_0 = 92.39 \pm 0.67$. Its saved 5-step covariantly smoothed 3D snapshot ([bub_loc4_L24.txt](file://bub_loc4_L24.txt), Fig. 4) shows a compact spherical broken-phase droplet dropping from $|\Phi_s|^2 = 13.06$ at $r=0$ to $1.02$ at $r=11a$.

![Resolved localized 3D electroweak bubble snapshot and radial profile on L=24](file://fig4_bubble_profile.png)

### 5.2 Exact Unbiased $L = 24$ Comparison, Withdrawal of Naive `1/m - ln(24^3)`, and Corrected Thin-Wall Curve

In `eeloc4_L24_fc`, exact 3D-DFT evaluation of $N_{\rm cov}(U,\Phi)$ (Fig. 5 right) shows why the earlier submission's `1/m - ln(24^3)` comparison with `lowk` was biased and must be withdrawn:
- For $M < 2{,}500$ (`rbar <= rbar_hi(0)`), $N_{\rm cov} = 24^3 = 13{,}824$ identically.
- Once $M > 2{,}500$ shuts off `ens=0`, median $N_{\rm cov}$ does **not** drop to $O(1)$; instead, $N_{\rm cov} = 951$ ($M\in[2.5\mathrm{k},5\mathrm{k})$), $1{,}130$ ($[5\mathrm{k},9\mathrm{k})$), $1{,}520$ ($[9\mathrm{k},14\mathrm{k})$), and $2{,}814$ ($[14\mathrm{k},20\mathrm{k})$), because hundreds to thousands of sites $x_0$ around the growing droplet (and upward bulk fluctuations) satisfy $\mathcal{O}_{1,2,3}(x_0) \ge o_{{\rm lo},1,2,3}$.
- Consequently, the true coverage-entropy factor $\ln(V/N_{\rm cov})$ is only $1.59\text{–}2.68$, so subtracting $\ln(24^3) = 9.53$ over-subtracted by **$6.9\text{–}7.9$ e-folds**, artificially pulling `EE-loc4` down onto `lk_L24_q135` and the erroneous `50.2` thin-wall value.

Recomputing $F(M) = -\ln P_{\rm can}(M)$ (anchored at the symmetric peak $M = 600$, zero ad-hoc shift) with our exact unbiased estimators gives the clean physical hierarchy shown in Fig. 3 (left):

| $M$ | `gl_L24_exact` (bulk) | `lk_L24_q135` ($Q_{k_1}\le 1.35$) | Withdrawn `1/m - ln(24^3)` | Exact `1/(m N_cov)` | Exact `1/G_eff` (RB) | Corrected thin-wall ($\sigma_{\rm lat}=0.1183$) |
|---:|---:|---:|---:|---:|---:|---:|
| 600 | 0.00 | $0.00 \pm 0.00$ | $-9.53$ | $0.00 \pm 0.00$ | $0.00 \pm 0.00$ | — |
| 2,000 | 2.57 | $2.52 \pm 0.18$ | $-7.06$ | $2.46 \pm 0.29$ | $2.83 \pm 0.12$ | 16.17 |
| 7,600 | 21.56 | $25.17 \pm 0.73$ | 26.58 | $32.71 \pm 0.93$ | $28.91 \pm 1.14$ | 39.39 |
| 11,800 | 33.18 | $37.39 \pm 2.75$ | 37.19 | $44.34 \pm 2.30$ | $43.17 \pm 1.37$ | 52.81 |
| 13,200 | 36.26 | $43.65 \pm 1.50$ | 44.76 | $52.12 \pm 3.78$ | $46.75 \pm 5.21$ | 56.91 |
| **16,000** | **41.79** | **$49.10 \pm 4.13$** | 50.56 | **$58.14 \pm 4.00$** | **$55.38 \pm 2.06$** | **$64.70 \pm 1.76$** |
| 17,400 | 44.02 | $56.07 \pm 1.83$ | 56.68 | $64.54 \pm 1.35$ | $59.25 \pm 1.26$ | 68.42 |
| 18,800 | 46.21 | $56.93 \pm 5.41$ | 58.51 | $66.47 \pm 1.59$ | $61.26 \pm 2.41$ | 72.04 |

Two physical conclusions follow directly:
1. **Why unconditional $L = 24$ $F(M)$ does not match `lk_L24_q135`:** At fixed $M = 16{,}000$, `gl_L24_exact` samples the homogeneous bulk (`maxloc = 7.27`), `lk_L24_q135` still integrates over diffuse/lower-core modulations (`maxloc = 10.89`), whereas `eeloc4_L24_fc` isolates compact broken-phase cores (`maxloc = 13.83` in $[16\mathrm{k},18\mathrm{k})$, up to `16.4` in $[20\mathrm{k},22\mathrm{k})$, Fig. 3 right). Consequently, `EE-loc4`'s exact unbiased $F(M)$ lies $6\text{–}9$ e-folds above `lk_L24_q135` at $M=16{,}000$. Even when both runs are conditioned on $\mathrm{maxloc} \ge 8.5$ (Fig. 2 right), `1/G_eff` tracks `lk_L24_q135` closely at zero shift ($\chi^2/\mathrm{dof} = 17.9/7 = 2.56$, matching at $M = 16{,}000$: $56.2 \pm 5.0$ vs. $56.0 \pm 1.0$) while residual core-density mismatch remains near $M = 10\mathrm{k}$ (`1/(m N_cov)` $\chi^2/\mathrm{dof} = 71.9/7$). We therefore withdraw the earlier $L=24$ `lowk` agreement claim and rely on the $L=6$ full-space check (Sec. 3.2) for exact detailed-balance verification.
2. **Corrected thin-wall comparison:** With the corrected $\sigma_{\rm lat} = 0.1183(32)$ and $R = [3M/(4\pi\cdot 13.31)]^{1/3} = 6.60a$ at $M = 16{,}000$, the sharp-interface thin-wall free energy is $\Delta F_{\rm TW}(16{,}000) = 64.7 \pm 1.8$ (not $50.2$). Our exact unbiased $L=24$ `EE-loc4` values ($58.1 \pm 4.0$ via `1/(m N_cov)` and $55.4 \pm 2.1$ via `1/G_eff`) lie $6\text{–}9$ e-folds below this sharp-interface limit—as expected for a thick bubble wall ($w \sim 2\text{–}3a$) with finite curvature and periodic-image interaction ($2R/L = 0.55$) on $L=24$.

![Bulk-vs-bubble condensation anatomy and corrected thin-wall curve on L=24](file://fig3_condensation_3way.png)

---

## 6. Scope, Limitations, and What Remains Open

This work constitutes a **`partial`** result toward PC-015641. What is established and reproducible from the files in this folder is: (i) an exact-detailed-balance, gauge-invariant expanded-ensemble sampler ([su2higgs_v6.cpp](file://su2higgs_v6.cpp)) with exact 3D-DFT reweighting (`1/(m N_cov)` and Rao–Blackwellized `1/G_eff`), verified against exact canonical Monte Carlo at $L=6$; (ii) $O(V^0)$-sweep ($O(V^1)$-wall) volume scaling across $L=24 \to 60$ for a fixed-window-centre bubble-entry ladder ($\mathcal{O}_3 \in [5.0, 8.5]$, $F_{\rm can}^{\rm fix}(\mathcal{O}_3<6)-F_0 \approx 24.4\text{–}25.9$ e-folds) with zero bulk clipping ($N_{\rm cov}=V$); and (iii) full-core 3D bubble sampling ($\mathcal{O}_3 \in [10.5, 12.5]$, `rt = 5`, `ert = 32`) on $L=24$.

Still open:
1. **Full-core $O(V^0)$ scaling at $L = 32\text{–}60$:** The five headline $L=24 \to 60$ scaling runs intentionally bound $\mathcal{O}_3 \le 8.5$ (entry ladder); extending the flattened full-core `W_loc_fc_3.txt` ($\mathcal{O}_3 \le 12.5$) to $L=40\text{–}60$ remains to be timed.
2. **Supercooled critical-bubble sampling & published nucleation rates:** All archived production runs are at coexistence ($\beta_H = 0.3450806$, one coupling $x_n = 0.018301$, one bare lattice spacing $\beta_G = 8.0$). Supercooled `EE-loc4` production, reproduction of published rates in `2205.07238`, multiple lattice spacings for $a \to 0$, weaker couplings $x$, and real-time Langevin dynamical prefactors $A_{\rm dyn}$ remain open.
3. **Unarchived secondary ablations withdrawn:** Earlier secondary exploratory runs whose raw files were not archived in this folder (intermediate `lowk` $L=28\text{–}40$, `smeared1` $L=16$, `EE-glob3` $L=20$, rectangular $8^2\times 24$ coexistence, and bare supercooled $L=24$ `lowk`) are omitted from the revised tables and claims so that every number reported here is 100% reproducible from `data/`.

---

## 7. File Inventory and Exact Reproducibility

Every file required to inspect, check, or replay all runs is included in this folder:
- **Source & tests:** [su2higgs_v6.cpp](file://su2higgs_v6.cpp) (final production sampler with `--covevery` / `--auxeecfg` 3D-DFT `CoverageCalc`), [su2higgs.cpp](file://su2higgs.cpp), [test_unit.py](file://test_unit.py).
- **Analysis, plotting, & replay scripts:** [commands.sh](file://commands.sh) (exact compile and run commands with seeds for every archived run), [build_summary_and_plots.py](file://build_summary_and_plots.py) (rebuilds [scaling_results.json](file://scaling_results.json) and `fig1`–`fig5` solely from `data/`), [analyze_ee.py](file://analyze_ee.py), [run_scaling.py](file://run_scaling.py), [transfer_weights.py](file://transfer_weights.py), [pilot_muca.py](file://pilot_muca.py), [make_plots.py](file://make_plots.py).
- **Archived raw data in `data/`:**
  - Five headline scaling runs: `data/eeloc4_L{24_gold,32_gold,40_prod,48_prod,60_prod}.{cfg,csv,log}` and converged `data/W_loc_entry_{0,1,2,3}.txt`.
  - $L=24$ free-energy comparison: `data/{gl_L24_exact,lk_L24_q80,lk_L24_q135,eeloc4_L24_flat3,eeloc4_L24_fc}.{cfg,csv,log}`, `data/W_{gl_L24,lk_L24_q80,lk_L24_q135}.txt`, `data/W_loc_flat_{0,1,2,3}.txt`, `data/W_loc_fc_3.txt`, Stage-A initial weights `data/W_loc_{0,1,2,3}.txt`, and snapshot `data/bub_loc4_L24_fc.txt` (copied to [bub_loc4_L24.txt](file://bub_loc4_L24.txt), with reference $L=20$ subcritical profile [bub_L20_crit.txt](file://bub_L20_crit.txt) retained from the original archive for Fig. 4).
  - $L=6$ exact-reweighting proof & $L=16$ baseline: `data/val_L6_{can,part,full}.{cfg,csv,log}`, `data/W_val_L6_{0,1}.txt`, `data/gl_L16.{cfg,csv,log}`, `data/W_gl_L16.txt`.
- **Outputs:** [scaling_results.json](file://scaling_results.json), [result.json](file://result.json), [RESPONSE.md](file://RESPONSE.md), `fig1_scaling.png`–`fig5_lowk_snr_and_df.png`.

To compile and verify all numbers from the archived `data/` files:
```bash
g++ -O3 -std=c++17 -march=native -fopenmp su2higgs_v6.cpp -o su2higgs_v6
python3 test_unit.py
python3 build_summary_and_plots.py
```
To rerun any individual simulation verbatim, execute the corresponding command in [commands.sh](file://commands.sh).
