# Astrophysical Prior Odds for the Overlapping-Image Lensing Interpretation of GW231123

## 1. Scope and Executive Summary

We compute dilute-limit estimates and controlled-regime partial prior odds $\Pi_{\rm L/U}$ for the overlapping-image gravitational-lensing interpretations of **GW231123** across the **open embedded-lens families** left unresolved by the prior literature through December 2026:

1. **Stellar-mass microlenses and compact remnants** ($\kappa_*=0.15$ galaxy, $\kappa_*=0.01$ cluster; Chabrier $[0.1,1.5]\,M_\odot$ plus 20% mass in remnants up to $27\,M_\odot$, and $m_{\rm BH,max}=50,80\,M_\odot$ variations), evaluated in both the **dilute single-perturber (Chang–Refsdal) limit** — explicitly separating the controlled dilute domain $\kappa_*|\mu_{\rm macro}|\le 1$ from the extrapolated $\kappa_*|\mu_{\rm macro}|>1$ tail — and **non-dilute $N$-star embedded ray-shooting simulations**.
2. **Embedded primordial black holes (PBHs) and generic compact-object/BH dark matter** inside galaxy and cluster macro-lenses, evaluated at every mass $M\in[0.1,10^{4.5}]\,M_\odot$ against observational envelopes from `bradkav/PBHbounds` (both strict and conservative combinations, excluding future projections), again reporting both the full formal dilute-limit extrapolation and the controlled $\kappa_*|\mu_{\rm macro}|\le 1$ contribution.
3. **Embedded intermediate-mass black holes (IMBHs)** in globular clusters ($f=2\times 10^{-7}$) and nuclear star clusters ($f=10^{-8}$) as cross-checks against Vujeva et al. (2026, `arXiv:2608.07667`).
4. **Three-or-more overlapping-image configurations** (favoured by the most flexible analyses in Liu et al. 2026, `arXiv:2611.31389`), combining the **exact Chang–Refsdal parity topology**, an **exact closed-form $y_2=0$ corner analysis and numerical box-sensitivity scan** for the Liu et al. (2026) NRSur 90% intervals (including two-decimal rounding edges), and an **$N=2$ embedded binary proof-of-existence scan**.
5. **Cross-checks** against the isolated point-mass benchmark of Cheung et al. (2026, `arXiv:2607.21834`), wave-optics vs geometric-optics validity via exact `mpmath` Kummer ${}_1F_1$ diffraction integrals, and published subhalo / IMBH-GC results (`arXiv:2612.07753`, `arXiv:2608.07667`).

**Headline quantitative results** (fiducial GWTC-5.0 BBH population, O4low PSD, Planck 2018 cosmology, fixed NRSur7dq4 medians from Goyal et al. 2025/2026 `arXiv:2512.17631` and overlapping-image windows from Liu et al. 2026 `arXiv:2611.31389`). Throughout, because $\kappa_*|\mu_{\rm macro}|>1$ invalidates the isolated single-perturber potential above $|\mu_{\rm macro}|=1/\kappa_*$ ($6.67$ for a galaxy with $\kappa_*=0.15$; $100$ for a cluster with $\kappa_*=0.01$), **all full-$\mu$ galaxy-lens values are formal dilute-limit extrapolations rather than controlled astrophysical prior odds**, and the controlled $\kappa_*|\mu_{\rm macro}|\le 1$ contribution is reported next to every headline value:

- **GW231123-conditioned 2-image window** (`2_gw`: $\Delta t_{21}\in[15,28]\,\mathrm{ms}$, $\mu_{21}\in[0.12,0.49]$), integrated over unconstrained $\mu_{\rm macro}$:
  - **Galaxy macro-lens, Type I minimum ($\kappa_*=0.15$, controlled dilute region $|\mu_{\rm macro}|\le 6.67$) — formal dilute-limit extrapolations** (controlled $|\mu|\le 6.67$ contribution in brackets):
    - stars+remnants: **`2.93e-5`** [controlled: **`0.0`** (`0%`); same-parity `2_gw_sp`: **`2.60e-5`**, controlled **`0.0`**];
    - PBH strict: **`1.92e-5`** ($M_{\rm opt}=56\,M_\odot$) [controlled at $M_{\rm opt}$: **`0.0`**; re-optimized inside $|\mu|\le 6.67$: **`2.25e-8`** at $100\,M_\odot$ (`0.12%`)];
    - PBH cons: **`9.56e-5`** ($147\,M_\odot$) [controlled: **`1.13e-6`** (`1.2%`); re-opt: **`1.22e-6`** at $178\,M_\odot$ (`1.3%`)];
    - BH all (incl. Leo-I): **`2.62e-5`** ($68\,M_\odot$) [controlled: **`1.78e-8`** (`0.07%`); re-opt: **`1.77e-7`** at $562\,M_\odot$ (`0.67%`)];
    - BH no-LeoI: **`4.23e-4`** ($121\,M_\odot$) [controlled: **`3.67e-6`** (`0.87%`); re-opt: **`4.11e-6`** at $147\,M_\odot$ (`0.97%`)];
    - unit DM ($f=1$): **`2.01e-2`** ($178\,M_\odot$) [inside $\kappa_*|\mu|\le 1$: `1.16e-3`; inside total discrete $\kappa_{\rm tot}|\mu|\le 1$ ($|\mu|\le 3$): **`2.58e-4`** (`1.3%`)];
    - IMBH-GC / IMBH-NSC: **`2.50e-13`** [controlled: **`2.47e-13`** (`99%`)] / **`1.25e-14`** [controlled: **`1.23e-14`** (`99%`)].
    Note that even though $f_{\rm PBH/BH}\ll 1$, at $|\mu_{\rm macro}|>6.67$ the background galaxy stellar field already has $\kappa_*|\mu_{\rm macro}|>1$, so the isolated single-perturber approximation is uncontrolled for PBHs/BHs above $\mu=6.67$ as well.
  - **Galaxy macro-lens, Type II saddle ($\kappa_*=0.15$, controlled $|\mu|\le 6.67$) — formal dilute-limit extrapolations** [controlled contribution]:
    - stars+remnants: **`1.46e-9`** [controlled: **`0.0`**; zero inside the 4-image caustic, arising solely from a narrow $O(|a|^{5/2})$ outside-cusp 2-saddle sliver at $\mu\ge 48$];
    - PBH strict: **`2.46e-8`** ($316\,M_\odot$) [ctrl: **`1.16e-10`**, re-opt **`3.50e-10`** at $464\,M_\odot$];
    - PBH cons: **`9.16e-6`** ($383\,M_\odot$) [ctrl: **`1.19e-7`**, re-opt **`1.98e-7`** at $562\,M_\odot$];
    - BH all: **`3.33e-5`** ($562\,M_\odot$) [ctrl: **`1.01e-6`** (`3.0%`)];
    - BH no-LeoI: **`4.05e-5`** ($464\,M_\odot$) [ctrl: **`8.45e-7`**, re-opt **`1.01e-6`** at $562\,M_\odot$];
    - IMBH-GC / NSC: **`3.27e-9`** [ctrl: **`2.04e-10`** (`6.2%`)] / **`1.63e-10`** [ctrl: **`1.02e-11`**].
  - **Cluster macro-lens, Type I ($\kappa_*=0.01$, controlled dilute region $|\mu|\le 100$)** — in contrast to galaxies, **roughly half** of each cluster value comes from the controlled dilute region [controlled $|\mu|\le 100$ in brackets]:
    - stars+remnants: **`3.49e-7`** [controlled: **`1.98e-7`** (`57%`)]; PBH strict: **`4.73e-6`** [ctrl: **`2.36e-6`** (`50%`)]; PBH cons: **`2.34e-5`** [ctrl: **`1.28e-5`** (`55%`)]; BH all: **`6.46e-6`** [ctrl: **`3.19e-6`** (`49%`)]; BH no-LeoI: **`1.03e-4`** [ctrl: **`5.53e-5`** (`54%`)]; unit DM: **`3.64e-3`** [inside $\kappa_{\rm tot}|\mu|\le 1$: `0.0` since cluster $\mu_{\min}=5>3$].
  - **Cluster macro-lens, Type II ($\kappa_*=0.01$, controlled $|\mu|\le 100$)**:
    - stars+remnants: **`1.98e-11`** [ctrl: **`1.71e-11`** (`86%`)]; PBH strict: **`6.62e-9`** [ctrl: **`3.64e-9`** (`55%`)]; PBH cons: **`2.51e-6`** [ctrl: **`1.61e-6`** (`64%`)]; BH all: **`9.43e-6`** [ctrl: **`7.24e-6`** (`77%`)]; BH no-LeoI: **`1.13e-5`** [ctrl: **`8.15e-6`** (`72%`)]; IMBH-GC: **`9.44e-10`** [ctrl: **`8.17e-10`** (`87%`)].
  - **Non-dilute $N$-star galaxy fields** (`chabrier_rem`, $m_{\rm BH,max}=27\,M_\odot$, `nx` up to `800`, `max_imgs=2048`): at $z_L=0.5$, $\mu_{\rm macro}=3\text{–}100$ (`n_real=150`), caustic networks reach 95th-percentile arrival-time spreads `dt_q95 = 0.46–15.0 ms` (`max = 17.9 ms` at $\mu=100$) with `p_2broad_merged = 0.57` (Type I) and `0.73` (Type II), and `0/150` in `2_gw` (`95%` upper limit `0.0198`). Because the formal dilute probability at $\mu=100$ is only `0.0014` ($z_L=0.5$) to `0.0028` (at the GW231123 mean lens redshift $\langle z_L\rangle=1.274$), predicting only `~0.22–0.42` events in 150 trials, **`0/150` does not test the dilute rate**, and the formal dilute extrapolation `2.93e-5` is **neither an upper nor a lower bound** on the true non-dilute rate. At $\mu=100, z_L=1.274$ (`n_real=300`), `dt_q50/q95/max` reach `12.3 / 30.3 / 37.4 ms` (straddling the GW231123 window), with `0/300` (`95%` UL `0.0099`) for the earliest-arriving merged pair but `1/300 = 0.0033` for the two brightest 2-ms clusters carrying $\ge 70\%$ of cluster flux — comparable to the dilute probability (`0.0028`). A converged non-dilute caustic-network rate (requiring multi-star wave optics and likelihood matching) remains open.
- **Single-perturber 3-image numerical finding (exact stated box vs rounding sensitivity):**
  - **Exact parity topology (all Chang–Refsdal lenses):** By mass-sheet invariance, every single embedded point perturber in any smooth macro-lens $(\kappa_s,\gamma)$ has Type I 4-image parities `(min, min, saddle, saddle)` = **SSD**, Type II 4-image parities `(min, saddle, saddle, saddle)` = **DSS** (never SSD, though `max_r_dss = 104`), and Type III at most 2 images outside the dead zone $|y|<2\sqrt{|a|}$.
  - **Numerical finding for the exact stated NRSur 90% CI box** ($\mu_{21}\in[0.12,0.49]$, $\mu_{31}\in[0.01,0.09]$, SSD, $r\equiv\Delta t_{32}/\Delta t_{21}\in[1,3]$): our exact closed-form $y_2=0$ solver and 2D scan find **`A_3full = 0.0`** inside this exact rectangle. The exact Type I corner $(\mu_{21},\mu_{31})=(0.49, 0.01)$ on $y_2=0$ lies at **`a/b = 0.0133204`** ($\mu_{\rm SIS}=75.07$, $y_1=0.086766$), giving **`r = 0.99802 < 1.000`** (a `0.20%` margin; moving off-axis $y_2>0$ at fixed `(0.49, 0.01)` monotonically decreases $r$; our $900\times 900$ grid attains `0.9960`). At the published NRSur median `(0.27, 0.04)`, exact finite-$a/b$ Chang–Refsdal gives `r = 0.0926` ($a/b=0.0521$; asymptotic $a/b\to 0^+$ formula `0.120`) vs observed `1.73`.
  - **Rounding sensitivity and scope caveat:** The `0.20%` margin is **smaller than the two-decimal rounding** of the published intervals, and a rectangular box built from separate 1D 90% intervals does **not** imply zero prior odds for the 3-image configuration. Keeping $\mu_{31}\ge 0.01$ and raising $\mu_{21}$ from `0.49` to `0.495` already gives an exact corner ratio **`r = 1.0200`** ($a/b=0.013279$; `r = 1.000` is crossed at $\mu_{21}=0.49045$ or $\mu_{31}=0.009946$) and opens a small nonzero single-perturber sliver (`max_A_3full = 7.39e-5`; formal dilute Galaxy I odds `1.63e-12` PBH strict to `1.25e-9` BH no-LeoI; controlled Cluster I `3.23e-10` BH no-LeoI; stars+rem remains `0` because $\Delta\phi_{21}\approx 1.5$ enforces $M_{Lz}\sim 500\text{–}1000\,M_\odot$). Full two-decimal rounding `[0.115,0.495]x[0.005,0.095]` gives `r = 1.2726` (formal dilute Galaxy I `1.96e-9–1.03e-6`; controlled Cluster I `1.02e-8` BH no-LeoI), and the relaxed box `[0.10,0.52]x[0.005,0.10]` (matching XPNR/XPHM-ST $\mu_{21}$ bounds) gives `r = 1.4100` (formal dilute Galaxy I `2.81e-9–2.16e-6`; controlled Cluster I `6.02e-8` BH no-LeoI).
  - **Embedded binary ($N=2, q_m=0.3$)** easily reaches the interior of the exact box: Type I $\mu=10$ gives `9/1500` SSD, `1/1500` FULL (`r=1.92, mu21=0.343, mu31=0.044`, $M_{{\rm tot},z}\sim 3200\,M_\odot$); $\mu=30$ gives `22/1500` SSD, `8/1500` FULL (`r=2.56, mu21=0.468, mu31=0.071`, $M_{{\rm tot},z}\sim 4850\,M_\odot$).
- **Implication for posterior odds $\mathcal{O}^{\rm L}_{\rm U}=\Pi\times\mathcal{B}^{\rm L}_{\rm U}$**: Multiplying our Galaxy Type I `2_gw` **formal dilute-limit extrapolations** (`2.93e-5` stars+remnants, `1.92e-5–9.56e-5` PBH, `2.62e-5–4.23e-4` BH bounds) by the Liu et al. (2026) NRSur Bayes factor $\log_{10}\mathcal{B}=3.05$ ($\approx 1.12\times 10^3$, 2-image-equivalent upper bound) gives **formal dilute-limit posterior-odds extrapolations** $\mathcal{O}\sim 0.02\text{–}0.47$ (and across the full waveform spread $\log_{10}\mathcal{B}\in[0.7,4.65]$, $\mathcal{O}\sim 10^{-4}\text{–}19$). Restricting to the controlled dilute region $\kappa_*|\mu|\le 1$ at $\log_{10}\mathcal{B}=3.05$ gives `0` for galaxy stars+remnants, `2.5e-5` to `4.6e-3` (re-optimized) for galaxy PBH/BH, `2.2e-4` for cluster Type I stars+remnants, and `2.6e-3` to `6.2e-2` for cluster Type I PBH/BH. For the 3-image SSD configuration, single-perturber prior odds vanish in the exact stated marginal box (`0.20%` margin) and remain $\lesssim 10^{-6}$ (formal dilute Galaxy I) or $\lesssim 6\times 10^{-8}$ (controlled Cluster I) even in the rounding-widened and relaxed boxes, requiring either joint-posterior reweighting near the extreme corner or a rare multi-body perturber ($\ge 2$ compact masses totaling $\sim 3\text{–}5\times 10^3\,M_\odot$).

---

## 2. Literature Triage and Inputs

All four listed problem sources plus key supporting papers through December 2026 were opened directly in full text/HTML (or abstract where noted) and confirmed not to solve the open embedded prior-odds problem:

- **Liu et al. (Nov 2026), `arXiv:2611.31389`** (*On the evidence of lensing in GW231123*): Table 1 NRSur $\log_{10}\mathcal{B}=3.05$ (3 imgs; $\mu_{21}=0.27^{+0.22}_{-0.15}$, $\mu_{31}=0.04^{+0.05}_{-0.03}$, $\Delta t_{21}=22^{+6}_{-7}\,\mathrm{ms}$, $\Delta t_{32}=38^{+7}_{-10}\,\mathrm{ms}$; parities **SSD**; SNRs 18, 10, 3.9; significance $3.96^{+0.68}_{-0.30}\sigma$); XPNR `2.84`, XPHM-ST `4.65`, XO4a `0.7` (2 imgs); PE priors $\mu_{j1}\in[0.01,100]$, $\Delta t_{ji}\in[1,100]\,\mathrm{ms}$.
- **Cheung et al. (Jul 2026), `arXiv:2607.21834`** (*The diffraction-lensing interpretation of GW231123 with astrophysical priors*): isolated PM Table 1 $\log_{10}\mathcal{O}=-1.55$ (`f_PBH`, $M_{\rm opt}=627\,M_\odot$), $+2.02$ (`f_BH`, $938\,M_\odot$), $-5.12$ (IMBH star cluster); gSIS/CIS SIDM $+0.24/-0.29$; NFW $\lesssim -6$. Table 2 NRSur medians (PM: $\mathcal{M}=117.7, q=0.48, d_L=4376, |\chi_1|=0.71, |\chi_2|=0.49$; unL: $m_1=127.4, m_2=105.5, \mathcal{M}=138.3, q=0.83, d_L=2015, |\chi_{1,2}|=0.91$). Embedded case explicitly deferred.
- **Vujeva et al. (Aug 2026), `arXiv:2608.07667`**: IMBHs in GCs inside galaxy lenses; relative rate $\le 10^{-3}$ ($10^{-4}$ fiducial, $\sim 1\%$ at $\mu>100$); GW231123 prior odds $4.64\times 10^{-10}$, $\mathcal{B}=1/166$, $\mathcal{O}=2.80\times 10^{-12}$.
- **Cheng & Cheung (Dec 2026), `arXiv:2612.07753`**: DM subhalo compound lensing $p({\rm CL}|{\rm SL})\sim 8\times 10^{-4}$ (CDM) / $3\times 10^{-3}$ (SIDM, $f_{\rm coll}=0.2$), wave optics $\le 0.2\%$, hour-scale delays; O4 $R_{\rm SL,det}=0.16$ (min) $+0.065$ (saddle) $=0.22\,\mathrm{yr}^{-1}$; GWTC-5 Madau–Dickinson $\mathcal{R}_0=18\,\mathrm{Gpc^{-3}\,yr^{-1}}, \gamma=3.04, \kappa=3.6, z_p=2.2$.
- **Goyal et al. (2025/2026), `arXiv:2512.17631`** (ApJL 1008, L12): Table S1 NRSur unL ($\mathcal{M}_c^{\rm det}=139, q=0.83, d_L=2099\,\mathrm{Mpc}, z=0.38, a_{1,2}=0.91$) and embedded PL ($\mathcal{M}_c^{\rm det}=125, q=0.48, d_L=8880\,\mathrm{Mpc}, z=1.2, \mu_{\rm macro}=5.0, \kappa=\gamma=0.4, a_1=0.81, a_2=0.41$); App. E discusses $62\times 10\,M_\odot$ stars.
- **Shan et al. (2025/2026), `arXiv:2512.19118`**: NRSur embedded lensing $\log_{10}\mathcal{B}=2.60$ (EB-I) and $2.44$ (EPM-I).
- **GWTC-5.0 population, `arXiv:2605.27226`**: Broken power-law+peak $\alpha_1=1.5^{+1.0}_{-1.4}, \alpha_2=5.4^{+1.4}_{-1.6}, m_{\rm break}=37.5^{+10.9}_{-7.8}, m_{\rm high}=300, \beta_q=1.0^{+0.8}_{-0.7}, \kappa_z=2.5\pm 0.7$; 72% $m_1\in(8,15)\,M_\odot$; 80% $\chi\le 0.5$ (TGMM: 85% low + 15% $\chi\sim 0.7$); $R(z=0.2)=30.4\,\mathrm{Gpc^{-3}\,yr^{-1}}$; IMBH $[100,200)^2$ rate $6.4^{+16.7}_{-5.3}\times 10^{-3}\,\mathrm{Gpc^{-3}\,yr^{-1}}$ (FullPop).
- **Zumalacárregui & Shan (2026), `arXiv:2606.17765`**: Chabrier $[0.1,1.5]\,M_\odot$ plus 20% mass in stellar remnants up to $27\,M_\odot$.
- **Abstracts screened (no conflict / no solution)**: Cuceu et al. (Nov 2026, `2611.37154`, waveform systematics / false alarms), Hegde & Janquart (`2609.03935`), Chan et al. (`2512.16916`), LVK GWTC-4 lensing (`2512.16347`), Seo et al. (`2611.05947`), Vujeva et al. (`2510.14953`).

**Staged self-contained data (`data/`):**
- `aligo_O4low.txt` (BNS range `164.7 Mpc`, fiducial) and `aligo_O4high.txt` (`185.3 Mpc`), LIGO-T2000012-v2.
- `pbh_bh_bounds.csv` (221 log-spaced rows, $M\in[0.1,10^{4.5}]\,M_\odot$) compiled from `bradkav/PBHbounds`: `f_BH_all`, `f_BH_noLeoI`, `f_PBH_strict` (includes Serpico+2020 `CMB.txt`), `f_PBH_cons` (uses `CMB-Agius2024.txt`, omits `Leo-I.txt`); excludes future projections such as `GW-Lensing.txt`.

---

## 3. Formulation, Validity Domain, and Three-Image Geometry

### 3.1 Cosmology, Populations, and Macro-Lenses (`cosmo_pop.py`)
- Planck 2018 `FlatLCDM` verified at $d_L(1)=6791.7\,\mathrm{Mpc}$, $d_L(2)=15926.6\,\mathrm{Mpc}$, $\Sigma_{\rm crit}(0.5,2)=2023.3\,M_\odot\,\mathrm{pc}^{-2}$.
- GWTC-5.0 `BBHPopulation`: reproduces `frac(m1 in [8,15]) = 0.704` (paper 0.72), `R(z=0.2) = 31.3 Gpc^-3 yr^-1` (paper 30.4), `imbh_frac(100,200) = 8.95e-5`.
- `O4DetectorNetwork`: exact H1/L1 ECEF antenna tensors ($\langle w^2\rangle_{\rm single}=0.1604$ vs exact `0.16`), IMRPhenomB-calibrated amplitude; `O4low` gives GW231123 face-on SNR `49.1` (median ~23 vs observed 21.95), `R_U_det = 110.72 yr^-1`, and galaxy strong-lensing rate `R_SL_gal = 0.1173 (I) + 0.0542 (II) = 0.1715 yr^-1` (`O4high`: `162.12 yr^-1`, `0.1904 + 0.0809 = 0.2712 yr^-1`; compare Cheng & Cheung 2026 Table 2: `0.22 yr^-1`).
- Galaxy macro-lenses: Choi et al. (2007) SIS VDF ($\kappa=\gamma$ fiducial; $\kappa/\gamma=0.5,1.0,1.5$ tested). Cluster macro-lenses: Sheth–Tormen halo mass function + Dutton–Macciò $c(M,z)$ using $\rho_c$ with a `1.5×` BCG boost (`R_SL_cl = 0.00979 yr^-1` per branch).

### 3.2 Mass-Sheet Invariance, Dilute Optical Depth, and Controlled Validity Domain (`chang_refsdal.py`, `prior_odds.py`)
For a point perturber of redshifted mass $M_{Lz}=M_L(1+z_L)$ embedded in a smooth macro-lens $(\kappa_s,\gamma)$ with macro-magnification $|\mu_{\rm macro}| = |(1-\kappa_s)^2-\gamma^2|^{-1}$, the Fermat potential transforms under mass-sheet scaling to the **Chang–Refsdal** lens:
$$\phi(\mathbf{x};\mathbf{y}) = \frac{1}{2}a x_1^2 + \frac{1}{2}b x_2^2 - \ln|\mathbf{x}| - \mathbf{x}\cdot\mathbf{y}, \quad a = 1-\kappa_s-\gamma,\; b = 1-\kappa_s+\gamma,$$
with $|\mu_{\rm macro}| = |ab|^{-1}$ and physical time delay $\Delta t_{ji} = \frac{4 G M_{Lz}}{c^3}\Delta\phi_{ji}$ ($t_0 = 4 G M_\odot / c^3 = 19.702\,\mu\mathrm{s}$, matching `cosmo_pop.py:29`) in coordinates normalized to the $M_{Lz}$ point-mass Einstein radius. Rescaling lengths and potentials by $\sqrt{|b|}$ shows every single Chang–Refsdal lens's image multiplicities, relative magnifications $\mu_{j1}$, parities, and delay ratios $r=\Delta t_{32}/\Delta t_{21}$ depend **solely** on the single ratio $a/b = (1-\tilde\gamma)/(1+\tilde\gamma)$ where $\tilde\gamma=\gamma/(1-\kappa_s)$.

In the dilute single-perturber limit, the expected number of perturbers of species $i$ (surface convergence $\kappa_i$, mass function $p(M)$) placing the source inside cross-section $\mathcal{A}_{\mathcal{C}}(\mu_{\rm macro}, M_{Lz}, z_S)$ (in normalized source-plane units) is
$$\tau_{\mathcal{C}} = \frac{\kappa_i |\mu_{\rm macro}|}{\pi} \int dM\, p(M)\,\mathcal{A}_{\mathcal{C}}, \qquad P_{\rm dilute}(\mathcal{C}|{\rm SL},\mu_{\rm macro}) = 1 - e^{-\tau_{\mathcal{C}}}.$$
The single-perturber approximation is **controlled only where the overlapping stellar caustic density is small**, $\kappa_* |\mu_{\rm macro}| \le 1$, i.e. $|\mu_{\rm macro}| \le 1/0.15 = 6.67$ for a galaxy lens ($\kappa_*=0.15$) and $|\mu_{\rm macro}| \le 1/0.01 = 100$ for a cluster lens ($\kappa_*=0.01$). Above $|\mu_{\rm macro}| = 1/\kappa_*$, overlapping stellar caustics merge into a dense non-dilute caustic network — breaking the isolated Chang–Refsdal approximation **both** for stars+remnants and for any rare PBH/BH perturber embedded inside the same stellar field. For the hypothetical unit-DM ($f=1$) case, the total discrete convergence requires the even tighter condition $\kappa_{\rm tot}|\mu_{\rm macro}| \le 1$ ($|\mu|\le 3$ for a Type I SIS lens). We therefore include the exact boundary node $\mu=1/0.15=6.6667$ (alongside $\mu=100$) in our $\mu_{\rm macro}$ grid, integrate cross-sections with smooth $\sinh$-coordinate quadrature ($y_k = \eta\sinh u_k$, $\eta=0.1\sqrt{|a|}$, $N=600\times 600$, plus an exact disjoint refinement box around the narrow Type II outside-cusp 2-saddle sliver of size $O(|a|)\times O(|a|^{3/2})$), and report **both** the full-$\mu$ formal dilute-limit extrapolation and the controlled $\kappa_*|\mu_{\rm macro}|\le 1$ partial integral for every species and environment.

### 3.3 Exact Source-Prior Mapping and Distinction of Prior Odds Definitions
We distinguish strictly between three quantities often conflated in the literature:
1. **Conditional lensing probability** $P(\mathcal{C}|{\rm SL},\mu_{\rm macro})$: probability that a strongly lensed source at $\mu_{\rm macro}$ satisfies configuration $\mathcal{C}$.
2. **Population event-level prior odds** $\Pi_{\rm event}(\mathcal{C}) = R_{\mathcal{C},\rm det} / R_{\rm U,det}$: fraction of all O4-detected BBHs satisfying $\mathcal{C}$ (before conditioning on GW231123's measured $(\mathcal{M}_c^{\rm det}, q, d_L^{\rm eff}, \chi_{1,2})$).
3. **GW231123-conditioned prior odds** $\Pi_{\rm GW231123}(\mathcal{C})$:
$$\Pi_{\rm GW231123}(\mathcal{C}) = \int d\log_{10}\mu_{\rm macro}\, \frac{d\tau_{\rm SL}}{d\log_{10}\mu_{\rm macro}}\, P(\mathcal{C}|{\rm SL},\mu_{\rm macro})\, \frac{p_{\rm pop}(\theta_{\rm src}(\mu_{\rm macro})\mid {\rm L})\, |J_{\rm L}(\mu_{\rm macro})|}{p_{\rm pop}(\theta_{\rm src,U})\, |J_{\rm U}|},$$
where $d_L(z_S) = d_L^{\rm eff}\sqrt{|\mu_{\rm macro}|}$ fixes $z_S(\mu_{\rm macro})$ and $m_{1,2}(\mu_{\rm macro}) = m_{1,2}^{\rm det}/(1+z_S(\mu_{\rm macro}))$. We integrate the unlensed denominator `R_U_det` on an exact quadrature grid (`z_u_grid`) rather than raw Monte Carlo, eliminating rare low-$z$ shot noise. Because the detector-frame GW231123 likelihood already enters $\mathcal{B}^{\rm L}_{\rm U}$, the ratio of source-frame densities times the comoving-volume Jacobian (`|dd_L/dz_S|^{-1} dV_c/dz_S (1+z_S)^{-1}`) and $\mu_{\rm macro}$-induced shift of $(m_1, q, z_S, \chi_{1,2})$ enters $\Pi_{\rm GW231123}$ directly — driving a **sharp peak** at $\mu_{\rm macro}\approx 100\text{–}150$ (`source_ratio` peaks at **`1.712e4`** at $\mu=150, z_S=5.085, m_1=34.51\,M_\odot$, moving $m_1$ out of the steep $\alpha_2=5.4$ upper-mass tail into the bulk below $m_{\rm break}=37.5\,M_\odot$). For a galaxy lens ($\kappa_*=0.15$), this peak lies deep inside the extrapolated non-dilute regime ($\kappa_*|\mu|=15\text{–}22.5$), whereas for a cluster lens ($\kappa_*=0.01$) it straddles the controlled dilute boundary ($\kappa_*|\mu|=1.0\text{–}1.5$).

### 3.4 Single-Perturber Three-Image Parity Topology and Exact Box Corner Analysis
For any single embedded point perturber (any $\kappa_s,\gamma$), the 4-image solutions of $\nabla\phi=0$ satisfy a Ferrari quartic solved in Numba (`chang_refsdal.py`, including exact symmetry-axis branches $|y_{1,2}|<10^{-12}$ and general Jacobian root selection for $\kappa/\gamma\ne 1$), cross-checked against closed-form $y_2=0$ algebraic formulas (`exact_type1_y2zero`, `exact_type1_corner`).
- **Exact parity topology (all single Chang–Refsdal lenses):**
  - **Type I ($a,b>0$):** $\nabla^2\phi = a+b > 0$, so 4-image configurations always consist of 2 minima (parity `0`) and 2 saddles (`0.5`), time-ordered `(min, min, saddle, saddle)` = **SSD** (matching Liu+2026's parity).
  - **Type II ($a<0<b$):** no smooth maximum exists ($\nabla^2\phi=2(1-\kappa_s)>0$ for $\kappa_s<1$), so every 4-image configuration is `(min, saddle, saddle, saddle)` = **DSS** (never SSD), though $r>1$ occurs freely (`max_r_dss = 104`).
  - **Type III ($a,b<0$):** overfocused dead zone $|y|<2\sqrt{|a|}$; at most 2 images outside.
- **Numerical finding for the exact stated NRSur 90% CI box** ($\mu_{21}\in[0.12,0.49]$, $\mu_{31}\in[0.01,0.09]$, SSD, $r\in[1,3]$):
  Along $y_2=0$ ($b=1$, $0<a<1$), the two minima lie at $x_{1,\pm}=(y_1\pm\sqrt{y_1^2+4a})/(2a)$ and the two symmetric saddles lie on $r^2=1$ at $x_{1,s}=-y_1/(1-a)$, $x_{2,s}=\pm\sqrt{1-x_{1,s}^2}$. Solving these exact finite-$a/b$ equations (`exact_type1_corner`) yields:
  - At the **exact stated NRSur corner** $(\mu_{21},\mu_{31})=(0.49, 0.01)$ on $y_2=0$: **`a/b = 0.0133204`** ($\mu_{\rm SIS}=75.07$, $y_1=0.086766$, $\Delta\phi_{21}=1.53826$, $\Delta\phi_{32}=1.53521$), giving **`r = 0.99802 < 1.000`** (margin **`0.20%`**; our $900\times 900$ 2D grid finds `max_r = 0.9960`). Holding `(0.49, 0.01)` exact and moving off-axis $y_2>0$ monotonically *decreases* $r$ (`0.99793` at $y_2=10^{-3}$, `0.99712` at $10^{-2}$, `0.98916` at $0.1$, `0.95987` at $0.5$; `outputs/three_image_corner_check.csv`). Thus our numerical scan gives `A_3full = 0.0` inside the exact stated box.
  - **Erratum to the earlier draft:** At the previously misquoted value `a/b = 0.013167` with $\mu_{21}=0.49$ on $y_2=0$, the exact third-image ratio is $\mu_{31}=0.009884$ (outside `[0.01, 0.09]`) with $r=1.00227$.
  - **Exact $r=1.000$ thresholds on $y_2=0$:** $r$ crosses `1.000` at $\mu_{21}=0.49045$ (holding $\mu_{31}=0.01$, $a/b=0.013317$) or at $\mu_{31}=0.009946$ (holding $\mu_{21}=0.49$, $a/b=0.013249$).
  - **NRSur median `(0.27, 0.04)`:** Exact finite-$a/b$ Chang–Refsdal on $y_2=0$ gives `r = 0.0926` at $a/b=0.0521$ ($\mu_{\rm SIS}=19.18$), compared with the $a/b\to 0^+$ asymptotic formula $\mu_{31}=\frac{a}{2b}(1+\mu_{21})$, $\Delta\phi_{21}=\frac{1-\mu_{21}^2}{2\mu_{21}}-\ln\mu_{21}$, $\Delta\phi_{32}=\frac{1}{2}\ln\frac{1+\mu_{21}}{2\mu_{31}}+\frac{1}{2}\ln\mu_{21}-\frac{1-\mu_{21}}{2}$ which gives `r = 0.120` (both far below the observed median `38/22 = 1.73`).
  - **Rounding sensitivity & non-exclusion caveat:** Because the `0.20%` margin is **smaller than the two-decimal rounding** ($\pm 0.005$) of the published intervals — raising $\mu_{21}$ from `0.49` to `0.495` at $\mu_{31}=0.01$ already gives **`r = 1.0200`** — and because a rectangular box built from separate 1D 90% credible intervals does not represent the joint 4D posterior support, the exact-box zero is a **numerical finding for the exact stated box** rather than a proof of zero prior odds for the 3-image configuration. Section 4.3 quantifies the nonzero single-perturber prior odds across rounding-widened and relaxed boxes.

---

## 4. Quantitative Results

### 4.1 GW231123-Conditioned Formal Dilute-Limit Extrapolations and Controlled ($\kappa_*|\mu|\le 1$) Contributions
From `outputs/summary.json` (O4low, GWTC-5.0, smooth $\sinh$ grid $N=600\times 600$, integrated over $\mu_{\rm macro}$). Every entry shows **`full formal dilute extrapolation [controlled κ*|μ| ≤ 1]`**; for PBH/BH bounds, `(M)` gives $M_{\rm opt}$ [$M_\odot$] of the full integral, and footnotes note the re-optimized controlled maximum where it shifts in mass. **All Galaxy full-range entries are formal dilute-limit extrapolations**; Cluster entries receive ~49–87% of their integral from the controlled region $|\mu|\le 100$.

| Environment / Branch | Config | Macro SL only (`full [ctrl]`) | Stars+Rem (`full [ctrl]`) | PBH strict (`full (M) [ctrl]`) | PBH cons (`full (M) [ctrl]`) | BH all incl. Leo-I (`full (M) [ctrl]`) | BH no-LeoI (`full (M) [ctrl]`) | Unit DM $f=1$ (`full [κ*μ≤1 / κμ≤1]`) | IMBH-GC (`full [ctrl]`) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Galaxy I** ($\kappa_*=0.15$, ctrl $\mu\le 6.67$) | `2_broad` | `3.99e-2 [1.13e-2]` | `1.40e-2 [1.34e-3]` | `1.06e-2 (3) [2.96e-4]` | `1.06e-2 (3) [2.96e-4]` | `1.31e-2 (5) [8.07e-4]` | `1.54e-2 (7) [1.37e-3]` | `3.90e-2 [1.04e-2 / 3.09e-3]` | `6.51e-8 [1.98e-9]` |
| **Galaxy I** *(formal extrap.)* | `2_gw` | `3.99e-2 [1.13e-2]` | **`2.93e-5 [0.0]`** | **`1.92e-5 (56) [0.0*]`** | **`9.56e-5 (147) [1.13e-6*]`** | **`2.62e-5 (68) [1.78e-8*]`** | **`4.23e-4 (121) [3.67e-6*]`** | `2.01e-2 [1.16e-3 / 2.58e-4]` | `2.50e-13 [2.47e-13]` |
| **Galaxy I** *(formal extrap.)* | `2_gw_sp` | `3.99e-2 [1.13e-2]` | `2.60e-5 [0.0]` | `1.88e-5 (56) [0.0]` | `9.42e-5 (147) [0.0]` | `2.59e-5 (68) [0.0]` | `4.17e-4 (121) [0.0]` | `1.88e-2 [0.0 / 0.0]` | `0.0 [0.0]` |
| **Galaxy I** *(formal extrap.)* | `2_goyal` | `3.99e-2 [1.13e-2]` | `3.74e-5 [0.0]` | `2.16e-5 (56) [0.0*]` | `1.94e-4 (178) [1.59e-6]` | `6.48e-5 (562) [1.56e-6]` | `6.86e-4 (121) [3.78e-6*]` | `2.39e-2 [1.93e-3 / 4.70e-4]` | `6.88e-10 [1.10e-10]` |
| **Galaxy I** *(formal extrap.)* | `3_ssd` | `3.99e-2 [1.13e-2]` | `4.28e-6 [0.0]` | `1.31e-5 (56) [0.0]` | `6.13e-5 (147) [0.0]` | `1.78e-5 (68) [0.0]` | `2.75e-4 (121) [0.0]` | `1.58e-2 [0.0 / 0.0]` | `0.0 [0.0]` |
| **Galaxy I** *(exact box only)* | `3_full` | `3.99e-2 [1.13e-2]` | `0.0 [0.0]` | `0.0 [0.0]` | `0.0 [0.0]` | `0.0 [0.0]` | `0.0 [0.0]` | `0.0 [0.0 / 0.0]` | `0.0 [0.0]` |
| **Galaxy II** ($\kappa_*=0.15$, ctrl $\mu\le 6.67$) | `2_broad` | `2.39e-2 [2.26e-3]` | `6.45e-3 [1.40e-4]` | `3.16e-3 (3) [3.45e-6]` | `3.16e-3 (3) [3.45e-6]` | `3.74e-3 (5) [4.12e-5]` | `5.71e-3 (8) [1.71e-4]` | `2.39e-2 [2.26e-3 / 0.0]` | `7.34e-8 [2.81e-9]` |
| **Galaxy II** *(formal extrap.)* | `2_gw` | `2.39e-2 [2.26e-3]` | **`1.46e-9 [0.0]`** | `2.46e-8 (316) [1.16e-10*]` | `9.16e-6 (383) [1.19e-7*]` | `3.33e-5 (562) [1.01e-6]` | `4.05e-5 (464) [8.45e-7*]` | `1.69e-2 [8.44e-4 / 0.0]` | `3.27e-9 [2.04e-10]` |
| **Galaxy II** | `3_ssd`/`3_full` | `2.39e-2 [2.26e-3]` | `0.0 [0.0]` | `0.0 [0.0]` | `0.0 [0.0]` | `0.0 [0.0]` | `0.0 [0.0]` | `0.0 [0.0 / 0.0]` | `0.0 [0.0]` |
| **Cluster I** ($\kappa_*=0.01$, ctrl $\mu\le 100$) | `2_broad` | `4.96e-3 [4.32e-3]` | `2.88e-4 [1.57e-4]` | `2.21e-3 (3) [1.64e-3]` | `2.21e-3 (3) [1.64e-3]` | `2.61e-3 (5) [2.00e-3]` | `2.93e-3 (7) [2.31e-3]` | `4.96e-3 [4.32e-3 / 0.0]` | `1.56e-8 [9.34e-9]` |
| **Cluster I** | `2_gw` | `4.96e-3 [4.32e-3]` | **`3.49e-7 [1.98e-7]`** | **`4.73e-6 (56) [2.36e-6]`** | **`2.34e-5 (147) [1.28e-5]`** | **`6.46e-6 (68) [3.19e-6]`** | **`1.03e-4 (121) [5.53e-5]`** | `3.64e-3 [3.00e-3 / 0.0]` | `4.74e-16 [0.0]` |
| **Cluster I** | `3_ssd` | `4.96e-3 [4.32e-3]` | `5.16e-8 [3.74e-8]` | `3.24e-6 (56) [1.66e-6]` | `1.53e-5 (147) [8.72e-6]` | `4.44e-6 (68) [2.32e-6]` | `6.82e-5 (121) [3.86e-5]` | `3.08e-3 [2.44e-3 / 0.0]` | `0.0 [0.0]` |
| **Cluster II** ($\kappa_*=0.01$, ctrl $\mu\le 100$) | `2_gw` | `4.96e-3 [4.32e-3]` | `1.98e-11 [1.71e-11]` | `6.62e-9 (316) [3.64e-9*]` | `2.51e-6 (383) [1.61e-6*]` | `9.43e-6 (562) [7.24e-6]` | `1.13e-5 (464) [8.15e-6]` | `3.97e-3 [3.35e-3 / 0.0]` | `9.44e-10 [8.17e-10]` |

*\*Re-optimized controlled ($\kappa_*|\mu|\le 1$) maxima where optimal mass shifts inside the cutoff:*
- Galaxy I `2_gw`: PBH strict `2.25e-8` ($100\,M_\odot$), PBH cons `1.22e-6` ($178\,M_\odot$), BH all `1.77e-7` ($562\,M_\odot$), BH no-LeoI `4.11e-6` ($147\,M_\odot$).
- Galaxy I `2_goyal`: PBH strict `2.26e-8` ($121\,M_\odot$), BH no-LeoI `4.97e-6` ($178\,M_\odot$).
- Galaxy II `2_gw`: PBH strict `3.50e-10` ($464\,M_\odot$), PBH cons `1.98e-7` ($562\,M_\odot$), BH no-LeoI `1.01e-6` ($562\,M_\odot$).
- Cluster II `2_gw`: PBH strict `4.19e-9` ($383\,M_\odot$), PBH cons `1.75e-6` ($464\,M_\odot$).
- IMBH-NSC equals `0.05×` IMBH-GC in every row (e.g. Galaxy I `2_gw`: `1.25e-14 [1.23e-14]`; Galaxy II `2_gw`: `1.63e-10 [1.02e-11]`).

*Why controlled Galaxy I contributions vanish for `stars_rem` and all `2_gw_sp`/`3_ssd` species:*
1. At $\mu_{\rm macro}=6.67$ ($z_S=1.397$, $\langle z_L\rangle\approx 0.56$), the largest dimensionless delay inside the `2_gw` box is $\max\Delta\phi_{21}\approx 8.1$, requiring $M_{Lz} \ge 15\,\mathrm{ms}/(t_0 \times 8.1) \approx 94\,M_\odot$ ($M_L \ge 60\,M_\odot > 27\,M_\odot$), so `stars_rem` has strictly zero integrand through $\mu = 15$ (`outputs/gw231123_vs_mu.csv`).
2. For `2_gw_sp` and `3_ssd`, Type I same-parity (min+min) image pairs with $\mu_{21}\le 0.49$ do not exist anywhere in the source plane below $|\mu_{\rm macro}| = 7.90$ ($a/b\le 0.1266$; at $\mu=7.0$, $\min\mu_{21}=0.548>0.49$), so the controlled Galaxy I (`<= 6.67`) contribution is identically `0` for every species.

*Note on numerical refinement vs earlier draft:* Adding the exact $\mu=1/0.15=6.6667$ boundary node and replacing coarse linear strips with smooth $\sinh$-coordinate quadrature ($N=600\times 600$) shifts the Galaxy I `2_gw` formal extrapolations by `+3.9%` for stars+remnants (`2.82e-5 → 2.93e-5`) and `<2%` for PBH/BH (`1.96e-5–4.24e-4 → 1.92e-5–4.23e-4`), removes high-$\mu$ quadrature dropouts at $\mu\ge 320$ (raising `3_ssd` stars from `2.45e-6 → 4.28e-6`), and resolves the tiny Type II outside-cusp 2-saddle sliver (`0 → 1.46e-9`, still four orders of magnitude below Type I and zero for $\mu\le 32$).

*Resolution of the apparent `BH_all < PBH_cons` ordering:* `f_BH_all` (`2.62e-5`) falls below `f_PBH_cons` (`9.56e-5`) solely because `f_BH_all` includes the `Leo-I.txt` dwarf-galaxy dynamical bound while `f_PBH_cons` omits it; removing `Leo-I.txt` consistently yields `f_BH_noLeoI = 4.23e-4 >= 9.56e-5`.

**Selected event-level prior odds $\Pi_{\rm event}=R_{\mathcal{C},\rm det}/R_{\rm U,det}$** (O4low, before GW231123 conditioning; format `full [controlled κ*|μ| ≤ 1]`, with full-range `P(C|SL,det)` in parentheses):
- **Galaxy I** *(formal dilute extrapolations for full range)*: `stars_rem` `2_broad = 2.55e-4 [5.80e-5]` (`0.241`), `2_gw = 3.00e-7 [0.0]` (`2.83e-4`), `3_ssd = 3.56e-8 [0.0]`; `pbh_strict` `2_gw = 1.69e-7 [8.82e-11]`; `pbh_cons` `2_gw = 1.74e-6 [4.63e-8]`; `bh_all` `2_gw = 2.80e-7 [7.82e-10]`; `imbh_gc` `2_gw = 2.43e-14 [2.40e-14]`.
- **Galaxy II**: `stars_rem` `2_broad = 9.53e-5 [5.61e-6]` (`0.195`), `2_gw = 1.79e-11 [0.0]`; `bh_all` `2_gw = 6.00e-7 [4.01e-8]`.
- **Cluster I** *(controlled $\mu\le 100$ accounts for ~43–55%)*: `stars_rem` `2_broad = 4.69e-6 [2.16e-6]` (`0.053`), `2_gw = 3.65e-9 [1.95e-9]`; `pbh_strict` `2_gw = 4.26e-8 [2.21e-8]`; `pbh_cons` `2_gw = 4.20e-7 [1.79e-7]`; `bh_all` `2_gw = 7.07e-8 [3.26e-8]`.

### 4.2 Macro-Magnification Dependence and Isolated Benchmark Cross-Check
In `outputs/gw231123_vs_mu.csv` (Galaxy I, flagged with `kappa_star_mu` and `in_controlled_dilute`), `p_cond_2gw_stars` is `0.0` at every tabulated magnification through $\mu_{\rm macro}=15$, while `source_ratio` rises sharply with $\mu_{\rm macro}$, peaking at **`17,122`** at $\mu_{\rm macro}=150$ ($z_S=5.085, m_1=34.51\,M_\odot$). The formal dilute-limit integrand $d\Pi_{\rm 2gw}/d\log_{10}\mu_{\rm macro}$ peaks deep in the extrapolated regime:
- `stars_rem`: **`4.69e-5`** at $\mu_{\rm macro}=100$ ($z_S=4.279, m_1=39.78\,M_\odot$, $\kappa_*|\mu|=15$, `p_cond_2gw_stars = 0.00279`).
- `pbh_strict`: **`3.00e-5`** at $\mu_{\rm macro}=150$ ($\kappa_*|\mu|=22.5$).
- `bh_all`: **`4.12e-5`** at $\mu_{\rm macro}=150$ ($\kappa_*|\mu|=22.5$).

**Cross-check vs isolated PM (Cheung et al. 2026 `arXiv:2607.21834`):** At $\log_{10}\mathcal{B}=3.17$, our pipeline yields `log10(Pi_iso) + 3.17 = -3.15` (`PBH_strict`, $M=627\,M_\odot$, vs `-1.55` in `2607.21834`) and `+0.32` (`BH_all`, $938\,M_\odot$, vs `+2.02`). The ~1.6–1.7 dex offset reflects the tighter `LeoT.txt`/`CMB.txt` envelopes in `bradkav/PBHbounds` and our fixed-median approximation vs full posterior reweighting; the GWTC-5.0 isolated source-ratio breakdown is `14.86 = 0.61 (mass) × 0.70 (z_vol) × 34.85 (spin)`.

### 4.3 Three-Image Corner Verification, Rounding-Box Sensitivity, and Embedded Binary ($N=2$) Test
From `outputs/asymptotic_3img_check.csv` ($900\times 900$ smooth $\sinh$-coordinate grid for Type I SSD):

| $a/b$ | $\mu_{\rm SIS}$ | `A_3ssd` (exact box) | `A_3full` (exact box) | `max_r` (exact box) | `A_3full` (`+0.005` $\mu_{21}$) | `max_r` (`+0.005` $\mu_{21}$) | `A_3full` (relaxed) | `max_r` (relaxed) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.100` | `10.0` | `0.0076` | `0.0` | `0.187` | `0.0` | `0.193` | `0.0` | `0.239` |
| `0.050` | `20.0` | `0.622` | `0.0` | `0.484` | `0.0` | `0.496` | `0.0` | `0.565` |
| `0.020` | `50.0` | `1.326` | `0.0` | `0.844` | `0.0` | `0.863` | `0.0` | `0.953` |
| `0.015` | `66.7` | `1.366` | `0.0` | `0.954` | `0.0` | `0.966` | `0.00125` | `1.079` |
| `0.01332` | `75.1` | `1.327` | `0.0` | **`0.9960`** | **`7.3e-5`** | **`1.014`** | `0.00264` | `1.120` |
| `0.012` | `83.3` | `1.288` | `0.0` | `0.984` | `3.3e-5` | `1.008` | `0.00446` | `1.161` |
| `0.010` | `100.0` | `1.230` | `0.0` | `0.975` | `0.0` | `0.995` | `0.00837` | `1.232` |
| `0.007` | `142.9` | `1.145` | `0.0` | `0.953` | `0.0` | `0.974` | **`0.01825`** | **`1.381`** |
| `0.001` | `1000.0` | `0.975` | `0.0` | `0.915` | `0.0` | `0.935` | `0.00919` | `1.317` |

**Exact corner and single-perturber 3-image prior odds across box choices** (`outputs/three_image_corner_check.csv`, `outputs/three_image_box_sensitivity.csv`; Galaxy I values are formal dilute extrapolations with controlled $\kappa_*|\mu|\le 1$ equal to `0.0` for all boxes and species, since $r\ge 1$ requires $\mu_{\rm macro}\gtrsim 65$):

| Box definition ($\mu_{21}\times\mu_{31}$) | Exact corner $a/b$ ($\mu_{\rm SIS}$) | Exact corner $r$ | `max_A_3full` | Gal I formal dilute: Stars | Gal I formal dilute: PBH strict / cons | Gal I formal dilute: BH all / no-LeoI | Cluster I controlled ($\mu\le 100$): PBH cons / BH no-LeoI |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Exact NRSur 90% `[0.12, 0.49] × [0.01, 0.09]` | `0.013320` (`75.1`) | **`0.9980`** | `0.0` | `0.0` | `0.0` / `0.0` | `0.0` / `0.0` | `0.0` / `0.0` |
| `+0.005` $\mu_{21}$ edge `[0.12, 0.495] × [0.01, 0.09]` | `0.013279` (`75.3`) | **`1.0200`** | `7.39e-5` | `0.0` | `1.63e-12` / `3.39e-10` | `1.95e-11` / `1.25e-9` | `8.76e-11` / `3.23e-10` |
| 2-decimal rounding `[0.115, 0.495] × [0.005, 0.095]` | `0.006665` (`150.0`) | **`1.2726`** | `9.54e-3` | `0.0` | `1.96e-9` / `3.03e-7` | `1.92e-8` / `1.03e-6` | `3.00e-9` / `1.02e-8` |
| Relaxed XPNR-like `[0.10, 0.52] × [0.005, 0.10]` | `0.006559` (`152.5`) | **`1.4100`** | `1.91e-2` | `0.0` | `2.81e-9` / `5.86e-7` | `3.37e-8` / `2.16e-6` | `1.64e-8` / `6.02e-8` |

Note why single-perturber `stars+rem` remains `0.0` across all four boxes: near the $r\ge 1$ corner, $\Delta\phi_{21}\approx 1.38\text{–}1.54$, so $\Delta t_{21}\in[15,28]\,\mathrm{ms}$ enforces $M_{Lz}\sim 500\text{–}1000\,M_\odot$ ($M_L\sim 200\text{–}500\,M_\odot\gg 27\,M_\odot$). Even for PBHs/BHs, the rounding-widened and relaxed single-perturber slivers give formal dilute Galaxy I odds $\le 2.2\times 10^{-6}$ (and controlled Cluster I odds $\le 6.0\times 10^{-8}$) — over two orders of magnitude smaller than the `2_gw` values — and cannot approach the median ratio `1.73`.

**Embedded binary (`N=2, q_m=0.3`, `outputs/embedded_binary_check.json`, 1500 trials per setting):**
- Type I $\mu=10$: `9/1500` SSD, **`1/1500` FULL** (`r=1.92, mu21=0.343, mu31=0.044`, implying $M_{{\rm tot},z}\sim 3200\,M_\odot$).
- Type I $\mu=30$: `22/1500` SSD, **`8/1500` FULL** (`r=2.56, mu21=0.468, mu31=0.071`, $M_{{\rm tot},z}\sim 4850\,M_\odot$).
- Type I $\mu=5,100$ and all tested Type II ($\mu=5,10,30,100$): `0/1500` SSD, `0/1500` FULL in the tested box/trial count (finite trials, not a proof of impossibility for Type II binaries).

### 4.4 Non-Dilute Exact Multi-Star Embedded Fields (`stellar_field.py`)
Exact $N$-body ray-shooting with elliptical Gauss-theorem background subtraction, triangle-split root finding, and Newton polishing (`max_imgs=2048`, `nx` up to `800`, exact Chabrier `[0.1,1.5]` mean `0.3601 M_sun`; validated: $N=0$ returns $\mu=10.0$ exact; $N=1$ matches `chang_refsdal.py` to 8 digits; `n_fail=0` across all rows). Key rows from `outputs/stellar_field_results.csv` ($z_L=0.5$ unless labeled):

| Label | $\mu_{\rm macro}$ | $n_{\rm real}$ | $\langle N_*\rangle$ | $\langle N_{\rm img}\rangle$ | `flux_ratio` | `dt_q50` [ms] | `dt_q95` [ms] | `dt_max` [ms] | `p(MM>0.01)` | `p_2broad_merged` | `p_2gw_merged` (`95%` UL) | `p_2gw_top2_cl_clean` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `gal_k0.15_I` | 3 | 150 | 17.8 | 17.0 | 1.16 | 0.12 | 0.46 | 1.21 | 0.00 | 0.00 | `0/150` (`0.020`) | `0/150` |
| `gal_k0.15_I` | 5 | 150 | 29.1 | 27.0 | 0.88 | 0.18 | 0.73 | 1.56 | 0.00 | 0.00 | `0/150` (`0.020`) | `0/150` |
| `gal_k0.15_I` | 10 | 150 | 63.7 | 58.4 | 0.93 | 0.46 | 1.73 | 2.79 | 0.04 | 0.013 | `0/150` (`0.020`) | `0/150` |
| `gal_k0.15_I` | 20 | 150 | 116.5 | 106.6 | 0.99 | 0.99 | 3.19 | 6.17 | 0.27 | 0.053 | `0/150` (`0.020`) | `0/150` |
| `gal_k0.15_I` | 50 | 150 | 283.2 | 259.3 | 0.96 | 3.38 | 8.17 | 9.58 | 0.74 | 0.247 | `0/150` (`0.020`) | `0/150` |
| `gal_k0.15_I` | 100 | 150 | 587.6 | 530.6 | 0.85 | 7.41 | 14.96 | 17.87 | 0.90 | 0.573 | `0/150` (`0.020`) | `0/150` |
| **`gal_k0.15_I_zL1p27`** | **100** | **300** | **645.2** | **580.4** | **0.84** | **12.27** | **30.30** | **37.38** | **0.95** | **0.603** | **`0/300` (`0.010`)** | **`1/300` (`0.0033`)** |
| `gal_k0.15_II` | 10 | 150 | 63.7 | 58.1 | 0.93 | 0.50 | 2.03 | 2.92 | 1.00 | 0.020 | `0/150` (`0.020`) | `0/150` |
| `gal_k0.15_II` | 50 | 150 | 283.2 | 258.8 | 0.88 | 2.80 | 6.33 | 7.97 | 1.00 | 0.333 | `0/150` (`0.020`) | `0/150` |
| `gal_k0.15_II` | 100 | 150 | 587.6 | 531.7 | 0.90 | 7.49 | 13.38 | 17.46 | 1.00 | 0.727 | `0/150` (`0.020`) | `0/150` |
| `cl_k0.01_I` | 30 | 150 | 3.3 | 4.6 | 0.92 | 0.00 | 0.34 | 0.51 | 0.00 | 0.00 | `0/150` (`0.020`) | `0/150` |
| `cl_k0.01_I` | 300 | 150 | 29.2 | 34.1 | 0.98 | 0.86 | 2.89 | 3.80 | 0.007 | 0.053 | `0/150` (`0.020`) | `0/150` |
| `gal_k0.15_mBH80_I` | 20 | 120 | 287.7 | 256.2 | 0.91 | 1.23 | 6.76 | 13.49 | 0.48 | 0.125 | `0/120` (`0.025`) | `0/120` |
| `gal_k0.15_mBH80_I` | 50 | 120 | 538.1 | 480.5 | 0.87 | 3.66 | 13.85 | 20.23 | 0.77 | 0.358 | `0/120` (`0.025`) | `0/120` |
| `gal_mono10Msun_I` | 10 | 100 | 14.8 | 14.6 | 0.91 | 6.84 | 13.33 | 15.91 | 0.80 | 0.710 | `0/100` (`0.030`) | `0/100` |
| `gal_mono10Msun_I` | 30 | 100 | 42.7 | 43.5 | 0.97 | 20.59 | 33.86 | 40.31 | 0.99 | 0.750 | `0/100` (`0.030`) | `1/100` (`0.010`) |
| `hybrid_M30_f1e-03_I` | 30 | 120 | 225.9 | 205.1 | 0.95 | 1.69 | 5.18 | 7.37 | 0.49 | 0.142 | `0/120` (`0.025`) | `0/120` |
| `hybrid_M100_f3e-04_I` | 30 | 120 | 186.9 | 170.6 | 0.93 | 1.78 | 4.43 | 6.67 | 0.56 | 0.108 | `0/120` (`0.025`) | `0/120` |

Two critical diagnostics follow from this table:
1. **Why `0/150` does not test the dilute rate:** At $\mu=100$, the formal dilute `p_cond_2gw_stars` is `0.0014` ($z_L=0.5$) and `0.0028` ($\langle z_L\rangle=1.274$), predicting only `~0.22–0.42` expected events in 150 trials (`95%` upper limit `0.0198`, 7–14× higher than the dilute rate). Raising `nx` to `800` improves $\mu=100$ flux conservation from `0.68–0.70` to `0.84–0.90`, and at the GW231123 peak redshift $z_L=1.274$ (`n_real=300`), `dt_q95 = 30.3 ms` reaches across the GW231123 window; while the earliest-pair metrics still give `0/300` (`95%` UL `0.0099`), grouping images into 2-ms clusters and taking the two brightest clusters carrying $\ge 70\%$ of total cluster flux (`p_2gw_top2_cl_clean`) yields **`1/300 = 0.0033`**, comparable to the dilute value `0.0028`.
2. **Qualitative difference from an isolated 2-image lens:** At $\mu=100$, each realization produces `~530–580` geometric-optics micro-images, and `gal_mono10Msun_I` confirms the tens-of-milliseconds timescale of Goyal et al. (2026) App. E. Determining the true non-dilute prior odds requires wave-optics diffraction across the full multi-star caustic network (individual $0.36\,M_\odot$ stars have $w_{60\rm Hz}\sim 0.003\ll 1$) together with matched-filter likelihood mapping onto the GW231123 2- or 3-image waveform models.

### 4.5 Wave-Optics vs Geometric-Optics Boundary (`wave_optics_check.py`)
Exact `mpmath` (`dps=30`) isolated point-mass Kummer ${}_1F_1$ amplification factors weighted by `O4low` in `[20, 150]` Hz (`outputs/wave_optics_check.csv`, $y=0.5$):

| $M_{Lz}\,[M_\odot]$ | $w_{60\rm Hz}$ | `mm(WO, unlensed)` | `mm(WO, GO)` | $\max|F-1|$ |
| :---: | :---: | :---: | :---: | :---: |
| `1` | `0.0074` | `1.98e-5` | `2.28e-5` | `0.015` |
| `10` | `0.074` | `5.67e-4` | `6.34e-4` | `0.146` |
| `30` | `0.223` | `2.13e-3` | `2.05e-3` | `0.427` |
| `100` | `0.743` | `7.55e-3` | `3.31e-3` | `0.927` |
| `300` | `2.23` | `0.0147` (`0.0516` at $y=1$) | `1.64e-3` | `0.927` |
| `1000` | `7.43` | `0.161` | `6.08e-4` | `1.026` |

This confirms that isolated stellar-mass lenses ($M\lesssim 30\,M_\odot$) produce negligible wave-optics mismatch (`<=0.2%`), while GW231123-scale single-lens delays (`M_Lz ~ 300–1000 M_sun`) lie in the transition/GO regime (`mm(WO,GO) <= 1.6e-3`).

---

## 5. Convergence and Sensitivity Tables

### 5.1 Numerical Convergence
- **Chang–Refsdal cross-section grid** (`outputs/chang_refsdal_convergence.csv`, smooth $\sinh$-coordinate quadrature; production uses `N=600`, checked at `N=150, 300, 600, 1200` and `2x` domain):
  - Type I $\mu=30$: `A4`: `3.713 (N=150) → 3.709 (300) → 3.712 (600) → 3.711 (1200)`, `2x(600)=3.712`; `A_2gw`: `1.535 → 1.528 → 1.533 → 1.533`; `A_3ssd`: `1.092 → 1.093 → 1.094 → 1.094`; `tau_2gw_stars(z_L=1)`: `4.38e-4 → 4.74e-4 → 4.48e-4 → 4.57e-4`.
  - Type I $\mu=75$: `A4`: `4.733 → 4.733 → 4.734 → 4.734`; `A_2gw`: `1.773 → 1.769 → 1.771 → 1.772`; `A_3ssd`: `1.324 → 1.327 → 1.327 → 1.327`; `max_r`: `0.940 → 0.986 → 0.994 → 0.9973` (all `<1`, exact corner `0.99802`).
  - Type I $\mu=100$: `A4`: `5.043 → 5.042 → 5.044 → 5.044`; `A_2gw`: `1.796 → 1.807 → 1.799 → 1.798`; `tau_2gw_stars(z_L=1)`: `2.21e-3 → 2.50e-3 → 2.21e-3 → 2.28e-3`.
  - Type I $\mu=320$: `A4`: `6.246 → 6.240 → 6.243 → 6.242`; `tau_2gw_stars(z_L=1)`: `2.4e-5 (N=150) → 3.58e-3 (300) → 3.76e-3 (600) → 3.99e-3 (1200)`.
  - Type II $\mu=30$: `A4`: `1.098 → 1.103 → 1.106 → 1.103`; `A_2gw`: `1.264 → 1.250 → 1.251 → 1.252`; `A_3ssd = 0.0` at all $N$.
- **Monte Carlo / quadrature convergence** (`outputs/mc_convergence.csv`; production `n_mc=80000, n_z_sl=40`, finer `160000, 60`):

| `n_mc` | `n_z_sl` | `R_U_det` [yr⁻¹] | `R_SL_gal_I` | `ev_I_2gw_stars` | `gw_I_2gw_stars` | `gw_I_2gw_bh` |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `10,000` | `20` | `110.723` | `0.11735` | `3.003e-7` | `2.93172e-5` | `2.62405e-5` |
| `40,000` | `30` | `110.723` | `0.11732` | `3.003e-7` | `2.93205e-5` | `2.62430e-5` |
| `80,000` | `40` | `110.723` | `0.11732` | `3.003e-7` | `2.93224e-5` | `2.62442e-5` |
| `160,000` | `60` | `109.820` | `0.11334` | `2.954e-7` | `2.93231e-5` | `2.62445e-5` |

  `gw_I_2gw_stars` converges to `0.002%` (`2.93172e-5 → 2.93231e-5`); `R_U_det` shifts `0.8%` (`110.723 → 109.820`) and `R_SL_gal_I` shifts `3.4%` (`0.11732 → 0.11334`) at `n_mc=160k, n_z_sl=60`.
- **Stellar-field finite-box convergence** (`outputs/stellar_field_convergence.csv`, `gal_k0.15_I mu=10`): increasing box padding increases $\langle N_*\rangle$ from `43.5 → 56.3 → 96.3 → 120.1`, shifting `flux_ratio` `0.87 → 0.90 → 1.07 → 0.91`, `dt_q50` `0.58 → 0.49 → 0.60 → 0.54 ms`, `dt_q95` `1.24 → 1.70 → 2.44 → 2.53 ms`, and `p(MM>0.01)` `0.02 → 0.053 → 0.15 → 0.28`. This **slow heavy-tail growth** is an explicit physical effect of rare distant heavy remnants (5–27 $M_\odot$ BHs have Einstein radii 5–9× larger than typical $0.36\,M_\odot$ stars) and limits strict quantitative convergence of tail percentiles in finite boxes.

### 5.2 Astrophysical & Macro-Lens Sensitivities
From `outputs/sensitivity_table.csv` (Galaxy I formal dilute-limit extrapolations, with controlled $\kappa_*|\mu|\le 1$ values in brackets; `ev_I_2gw_stars` uses `n_mc=15k`, within `0.6%` of `3.003e-7`):

| Scenario | `I_SL_only` | `I_2gw_stars [ctrl]` | `I_2gw_pbh_cons [ctrl]` | `I_2gw_bh_all [ctrl]` | `I_3ssd_stars` | `I_3full_bh_all` *(exact box)* |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `fiducial_GWTC5` | `3.99e-2` | `2.93e-5 [0.0]` | `9.56e-5 [1.13e-6]` | `2.62e-5 [1.77e-8]` | `4.28e-6` | `0.0` |
| `alpha2_low_3p8` / `high_6p8` | `1.68e-2` / `1.07e-1` | `5.21e-6 [0]` / `1.39e-4 [0]` | `1.88e-5 [7.30e-7]` / `4.38e-4 [1.66e-6]` | `4.78e-6 [9.74e-9]` / `1.25e-4 [2.98e-8]` | `8.18e-7` / `1.90e-5` | `0.0` |
| `alpha2_4p8_FullPop` | `2.80e-2` | `1.52e-5 [0.0]` | `5.11e-5 [9.57e-7]` | `1.37e-5 [1.41e-8]` | `2.29e-6` | `0.0` |
| `m_high_200` / `500` | `3.99e-2` | `2.93e-5 [0.0]` | `9.56e-5 [1.13e-6]` | `2.62e-5 [1.77e-8]` | `4.28e-6` | `0.0` |
| `beta_q_0p3` / `1p8` | `5.96e-2` / `2.56e-2` | `4.49e-5 [0]` / `1.87e-5 [0]` | `1.46e-4 [1.66e-6]` / `6.09e-5 [7.27e-7]` | `4.02e-5 [2.62e-8]` / `1.67e-5 [1.14e-8]` | `6.52e-6` / `2.73e-6` | `0.0` |
| `spin_TGMM_15pct_hi` | `2.71e-3` | **`2.00e-6 [0.0]`** | `6.50e-6 [7.68e-8]` | `1.79e-6 [1.20e-9]` | `2.91e-7` | `0.0` |
| `spin_flat` | `1.70e-3` | `1.25e-6 [0.0]` | `4.07e-6 [4.81e-8]` | `1.12e-6 [7.54e-10]` | `1.82e-7` | `0.0` |
| `redshift_PL_zmax4` | `6.08e-2` | `6.69e-5 [0.0]` | `1.72e-4 [9.51e-7]` | `4.43e-5 [1.50e-8]` | `1.28e-5` | `0.0` |
| `kstar_0p05` / `0p25` / `radial` | `3.99e-2` | `9.78e-6 [1.86e-8]` / `4.88e-5 [0]` / `2.89e-5 [0]` | `1.24e-4 [8.01e-6]` / `6.75e-5 [2.03e-7]` / `9.65e-5 [1.47e-6]` | `3.39e-5 [1.01e-6]` / `1.86e-5 [0]` / `2.64e-5 [4.78e-8]` | `1.43e-6` / `7.13e-6` / `4.21e-6` | `0.0` |
| `m_bh_max_50` / `80` | `3.99e-2` | **`1.84e-4 [0]` / `7.67e-4 [6.60e-7]`** | `9.56e-5 [1.13e-6]` | `2.62e-5 [1.77e-8]` | `9.40e-5` / `5.02e-4` | `0.0` |
| `fixed_dLeff_2099` | `1.84e-2` | `3.89e-5 [0.0]` | `1.93e-4 [1.58e-7]` | `4.90e-5 [4.11e-9]` | `3.69e-6` | `0.0` |
| `lowspin_4376` | `9.01e-2` | `5.75e-5 [0.0]` | `1.69e-4 [2.94e-6]` | `4.66e-5 [5.83e-8]` | `9.31e-6` | `0.0` |

**Macro-lens $\kappa/\gamma$ sweep (`outputs/mass_sheet_sensitivity.csv`):** for $\kappa/\gamma = 0.5 / 1.0 / 1.5$, Galaxy I `2_gw` stars formal dilute extrapolation gives `3.68e-5 / 2.98e-5 / 2.64e-5` (`~1.4×` variation), `pbh_cons` gives `7.21e-5 / 9.52e-5 / 9.09e-5`, and Galaxy II `2_gw` stars gives `1.07e-9 / 1.43e-9 / 1.80e-9`.

---

## 6. Weakest Steps and Honest Limitations

1. **Dilute-limit breakdown in galaxies ($\kappa_*|\mu_{\rm macro}|>1$ for $|\mu|>6.67$):** Almost all of the Galaxy Type I `2_gw` formal dilute-limit integrals (`100%` for stars+remnants, `98.7–99.9%` for PBH/BH bounds, `100%` for `2_gw_sp` and `3_ssd`) arise at $|\mu_{\rm macro}|>6.67$, peaking at $\mu=100\text{–}150$ where $\kappa_*|\mu|=15\text{–}22.5\gg 1$. In this regime, overlapping stellar caustics produce ~530–580 micro-images per realization rather than isolated Chang–Refsdal pairs. Moreover, our $N$-star sample sizes (`n_real=150` at $z_L=0.5$ and `300` at $z_L=1.274$) lack the statistical power to test a `~0.0014–0.0028` per-realization rate (`0/150` gives `95%` UL `0.020`, and brightest-2-cluster matching at $z_L=1.274$ gives `1/300 = 0.0033`). Thus the galaxy values are **formal dilute-limit extrapolations** (neither upper nor lower bounds), whereas the cluster values ($\kappa_*=0.01$, controlled up to $\mu=100$) provide genuine controlled partial odds (~49–87% inside $\kappa_*|\mu|\le 1$).
2. **Finite-box heavy-tail uncertainty and missing multi-star wave optics in `stellar_field.py`:** Increasing padding at $\mu=10$ shifts `dt_q95` from `1.24 → 2.53 ms` (`p(MM>0.01)` `0.02 → 0.28`) due to rare distant heavy BH remnants, and at $\mu=100$ `flux_ratio = 0.84–0.90` still reflects ~10–16% finite-box/grid flux loss across ~590–645 stars. Full $N$-star wave-optics diffraction integrals (critical for $0.36\,M_\odot$ stars with $w_{60\rm Hz}\sim 0.003\ll 1$) are not computed; wave-optics checks are for isolated point masses only.
3. **Point-estimate medians and marginal 90% CI boxes vs full joint posterior reweighting:** We evaluate GW231123 using published NRSur medians (`dL_eff = 3971 Mpc` held fixed without feeding `mean_mu1` back into `mu_tot`) and rectangular 90% CI boxes rather than reweighting full joint posterior samples over $(m_1, q, d_L^{\rm eff}, \chi_{1,2}, \mu_{j1}, \Delta t_{ji})$. In particular, for the 3-image SSD configuration, the `0.20%` exact-box margin (`r=0.99802` vs `1.000`) is smaller than two-decimal interval rounding (`+0.005` on $\mu_{21}$ already yields `r=1.0200` and nonzero sliver odds), so full joint posterior reweighting is needed for a definitive single-perturber 3-image prior odds value.
4. **Astrophysical population leverage (~1–2 dex):** The largest astrophysical uncertainties are `m_bh_max` (`26×` from `27→80 M_sun`), high-mass slope $\alpha_2$ (`27×` across `3.8–6.8`), high-spin mixture (`15×` lower under `spin_TGMM`), and `Leo-I` inclusion in BH bounds (`16×` gap `2.62e-5 → 4.23e-4`).
5. **Unmodeled waveform systematics & macro-counterpart non-detection:** We do not incorporate waveform-systematics false-alarm probabilities (flagged in `2611.37154` and `2609.03935`; companion problem PC-013723), the cluster BCG boost (`1.5×`) is calibrated only to order unity, and conditioning on the non-detection of a strongly lensed macro-counterpart image would further modify the high-$\mu$ tail depending on O4 duty cycle.

---

## 7. Files and Exact Reproduction Command

All code, staged data, outputs, and figures are self-contained in this submission directory:
- Code: `cosmo_pop.py`, `chang_refsdal.py`, `stellar_field.py`, `prior_odds.py`, `wave_optics_check.py`, `run_all.py`.
- Data: `data/aligo_O4low.txt`, `data/aligo_O4high.txt`, `data/pbh_bh_bounds.csv`.
- Outputs: `outputs/summary.json`, `chang_refsdal_convergence.csv`, `three_image_corner_check.csv`, `three_image_box_sensitivity.csv`, `asymptotic_3img_check.csv`, `conditional_vs_mu_galaxy.csv`, `conditional_vs_mu_cluster.csv`, `gw231123_vs_mu.csv`, `mc_convergence.csv`, `sensitivity_table.csv`, `mass_sheet_sensitivity.csv`, `stellar_field_results.csv`, `stellar_field_convergence.csv`, `embedded_binary_check.json`, `wave_optics_check.csv`.
- Figures: `figures/fig1_conditional_vs_mu.png`, `figures/fig2_gw231123_prior_odds_vs_mu.png`, `figures/fig3_stellar_field_and_3img.png`.

**Exact reproduction command** (runtime ~270 s + ~5 s, single-threaded, `<3 GB` RAM):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 run_all.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 wave_optics_check.py
```
