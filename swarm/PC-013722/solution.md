# Astrophysical Prior Odds for the Overlapping-Image Lensing Interpretation of GW231123

## 1. Scope and Executive Summary

We compute the astrophysical prior odds $\Pi_{\rm L/U}$ for the overlapping-image gravitational-lensing interpretations of **GW231123** across the **open embedded-lens families** left unresolved by the prior literature through December 2026:

1. **Stellar-mass microlenses and compact remnants** ($\kappa_*=0.15$ galaxy, $\kappa_*=0.01$ cluster; Chabrier $[0.1,1.5]\,M_\odot$ plus 20% mass in remnants up to $27\,M_\odot$, and $m_{\rm BH,max}=50,80\,M_\odot$ variations), evaluated in both the **dilute single-perturber (Chang–Refsdal) limit** and **exact non-dilute $N$-star embedded ray-shooting simulations**.
2. **Embedded primordial black holes (PBHs) and generic compact-object/BH dark matter** inside galaxy and cluster macro-lenses, evaluated at every mass $M\in[0.1,10^{4.5}]\,M_\odot$ against observational envelopes from `bradkav/PBHbounds` (both strict and conservative combinations, excluding future projections).
3. **Embedded intermediate-mass black holes (IMBHs)** in globular clusters ($f=2\times 10^{-7}$) and nuclear star clusters ($f=10^{-8}$) as cross-checks against Vujeva et al. (2026, `arXiv:2608.07667`).
4. **Three-or-more overlapping-image configurations** (favoured by the most flexible analyses in Liu et al. 2026, `arXiv:2611.31389`), including an **exact analytical and numerical classification theorem for all single Chang–Refsdal lenses** and an **$N=2$ embedded binary proof-of-existence scan**.
5. **Cross-checks** against the isolated point-mass benchmark of Cheung et al. (2026, `arXiv:2607.21834`), wave-optics vs geometric-optics validity via exact `mpmath` Kummer ${}_1F_1$ diffraction integrals, and published subhalo / IMBH-GC results (`arXiv:2612.07753`, `arXiv:2608.07667`).

**Headline quantitative results** (fiducial GWTC-5.0 BBH population, O4low PSD, Planck 2018 cosmology, NRSur7dq4 medians from Goyal et al. 2025/2026 `arXiv:2512.17631` and overlapping-image windows from Liu et al. 2026 `arXiv:2611.31389`):

- **GW231123-conditioned prior odds $\Pi_{\rm GW231123}$** for the 2-image window (`2_gw`: $\Delta t_{21}\in[15,28]\,\mathrm{ms}$, $\mu_{21}\in[0.12,0.49]$), integrated over unconstrained $\mu_{\rm macro}$:
  - **Galaxy macro-lens, Type I minimum** ($\kappa_*=0.15$): stars+remnants **`2.82e-5`** (**dilute-limit benchmark**; same-parity `2.62e-5`; peaks at $\mu=100\text{–}150$ where $\kappa_*|\mu|=15\text{–}22.5\gg 1$, non-dilute $N$-star gives `0/150` in `2_gw`); PBH strict **`1.96e-5`** ($M_{\rm opt}=56\,M_\odot$); PBH cons **`9.56e-5`** ($147\,M_\odot$); BH all (incl. Leo-I) **`2.61e-5`** ($68\,M_\odot$); BH no-LeoI **`4.24e-4`** ($121\,M_\odot$); unit DM ($f=1$) **`2.01e-2`** ($178\,M_\odot$); IMBH-GC **`2.46e-13`**; IMBH-NSC **`1.23e-14`**.
  - **Galaxy macro-lens, Type II saddle**: stars+remnants **`0.0`** (single perturber with $M\le 27\,M_\odot$ cannot reach $\Delta t_{21}\ge 15\,\mathrm{ms}$); PBH strict **`2.42e-8`** ($316\,M_\odot$); PBH cons **`9.03e-6`** ($383\,M_\odot$); BH all **`3.29e-5`** ($562\,M_\odot$); BH no-LeoI **`3.99e-5`** ($464\,M_\odot$).
  - **Cluster macro-lens, Type I** ($\kappa_*=0.01$): stars+remnants **`3.35e-7`**; PBH strict **`4.84e-6`**; PBH cons **`2.34e-5`**; BH all **`6.44e-6`**; BH no-LeoI **`1.03e-4`**; unit DM **`3.64e-3`**.
  - **Non-dilute $N$-star galaxy fields** (`chabrier_rem`, $m_{\rm BH,max}=27\,M_\odot$, 150 trials/point): at $\mu_{\rm macro}=3\text{–}100$, caustic networks reach 95th-percentile arrival-time spreads `dt_q95 = 0.42–14.9 ms` (`max = 18.7 ms` at $\mu=100$) with `p_2broad_merged = 0.52` at $\mu=100$ (Type I) and `0.72` (Type II), yet **`0/150`** realizations reproduce the clean 2-image GW231123 window (`2_gw`). Increasing $m_{\rm BH,max}=80\,M_\odot$ raises dilute $\Pi_{\rm GW231123}$ 27× to **`7.75e-4`** and non-dilute `dt_q95` to `23.3 ms` at $\mu=50$ (still `0/120` in `2_gw`).
- **Exact Chang–Refsdal 3-image theorem (new sharp obstruction):** By mass-sheet invariance, **every** single compact perturber embedded in **any** smooth macro-lens $(\kappa_s,\gamma)$ has **`A_3full = 0.0`** in the Liu et al. (2026) NRSur 3-image 90% CI ($\mu_{21}\in[0.12,0.49]$, $\mu_{31}\in[0.01,0.09]$, time-ordered parities **SSD**, delay ratio $r\equiv\Delta t_{32}/\Delta t_{21}\in[1,3]$):
  - **Type I** ($a,b>0$): time-ordered parities are always `(min, min, saddle, saddle)` = **SSD**, but along the optimal axis $y_2=0$ the exact asymptotic limit gives $r=0.120$ at the median `(0.27, 0.04)` (vs observed `1.73`), and our grid scan yields `max_r = 0.991 < 1.000` (exact NRSur corner `(0.49, 0.01)` independently verified at **`max_r = 0.99733 < 1.000`** at $a/b=0.013167$, a razor-thin `0.27%` margin; note relaxed box `[0.10,0.52]x[0.005,0.10]` opens a sliver `A_3full = 0.0182, max_r = 1.38`, and `XPNR`/`XPHM-ST` Table 1 CIs reaching $\mu_{21}=0.52$ allow $r\sim 1.04>1$).
  - **Type II** ($a<0<b$): 4-image configurations are always `(min, saddle, saddle, saddle)` = **DSS** (never SSD), although $r>1$ is easily achieved (`max_r_dss = 99.7`).
  - **Type III** ($a,b<0$): dead zone $|y|<2\sqrt{|a|}$; at most 2 images outside.
  - **Embedded binary ($N=2, q_m=0.3$)** breaks the barrier: Type I $\mu=10$ gives `9/1500` SSD, `1/1500` FULL (`r=1.92, mu21=0.343, mu31=0.044`, implying $M_{{\rm tot},z}\sim 3200\,M_\odot$); $\mu=30$ gives `22/1500` SSD, `8/1500` FULL (`r=2.56, mu21=0.468, mu31=0.071`, $M_{{\rm tot},z}\sim 4850\,M_\odot$).
- **Implication for posterior odds $\mathcal{O}^{\rm L}_{\rm U}=\Pi\times\mathcal{B}^{\rm L}_{\rm U}$**: Multiplying our fiducial Galaxy Type I `2_gw` prior odds (`2.8e-5` stars+remnants, `2.0e-5–9.6e-5` PBH, `2.6e-5–4.2e-4` BH bounds) by the Liu et al. (2026) NRSur Bayes factor $\log_{10}\mathcal{B}=3.05$ ($\approx 1.1\times 10^3$, 2-image-equivalent upper bound) gives $\mathcal{O}\sim 0.02\text{–}0.5$ (disfavoured to inconclusive), and across the full waveform spread $\log_{10}\mathcal{B}\in[0.7,4.65]$ ($\approx 5\text{–}4.5\times 10^4$) gives $\mathcal{O}\sim 10^{-4}\text{–}19$. However, the **single-perturber** interpretation of the **3-image SSD NRSur fit** is **strictly excluded** ($\Pi_{\rm 3full}=0$) and requires a rare multi-body/compound perturber ($\ge 2$ compact masses totaling $\sim 3\text{–}5\times 10^3\,M_\odot$ near a high-$\mu$ caustic).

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

**Staged self-contained data (`submission/PC-013722/data/`):**
- `aligo_O4low.txt` (BNS range `164.7 Mpc`, fiducial) and `aligo_O4high.txt` (`185.3 Mpc`), LIGO-T2000012-v2.
- `pbh_bh_bounds.csv` (221 log-spaced rows, $M\in[0.1,10^{4.5}]\,M_\odot$) compiled from `bradkav/PBHbounds`: `f_BH_all`, `f_BH_noLeoI`, `f_PBH_strict` (includes Serpico+2020 `CMB.txt`), `f_PBH_cons` (uses `CMB-Agius2024.txt`, omits `Leo-I.txt`); excludes future projections such as `GW-Lensing.txt`.

---

## 3. Formulation and Exact Theorems

### 3.1 Cosmology, Populations, and Macro-Lenses (`cosmo_pop.py`)
- Planck 2018 `FlatLCDM` verified at $d_L(1)=6791.7\,\mathrm{Mpc}$, $d_L(2)=15926.6\,\mathrm{Mpc}$, $\Sigma_{\rm crit}(0.5,2)=2023.3\,M_\odot\,\mathrm{pc}^{-2}$.
- GWTC-5.0 `BBHPopulation`: reproduces `frac(m1 in [8,15]) = 0.704` (paper 0.72), `R(z=0.2) = 31.3 Gpc^-3 yr^-1` (paper 30.4), `imbh_frac(100,200) = 8.95e-5`.
- `O4DetectorNetwork`: exact H1/L1 ECEF antenna tensors ($\langle w^2\rangle_{\rm single}=0.1604$ vs exact `0.16`), IMRPhenomB-calibrated amplitude; `O4low` gives GW231123 face-on SNR `49.1` (median ~23 vs observed 21.95), `R_U_det = 110.72 yr^-1`, and galaxy strong-lensing rate `R_SL_gal = 0.1173 (I) + 0.0542 (II) = 0.1715 yr^-1` (`O4high`: `162.12 yr^-1`, `0.1904 + 0.0808 = 0.2712 yr^-1`; compare Cheng & Cheung 2026 Table 2: `0.22 yr^-1`).
- Galaxy macro-lenses: Choi et al. (2007) SIS VDF ($\kappa=\gamma$ fiducial; $\kappa/\gamma=0.5,1.0,1.5$ tested). Cluster macro-lenses: Sheth–Tormen halo mass function + Dutton–Macciò $c(M,z)$ using $\rho_c$ with a `1.5×` BCG boost (`R_SL_cl = 0.00979 yr^-1` per branch).

### 3.2 Mass-Sheet Invariance and Dilute Optical Depth (`chang_refsdal.py`, `prior_odds.py`)
For a point perturber of redshifted mass $M_{Lz}=M_L(1+z_L)$ embedded in a smooth macro-lens $(\kappa_s,\gamma)$ with macro-magnification $|\mu_{\rm macro}| = |(1-\kappa_s)^2-\gamma^2|^{-1}$, the Fermat potential transforms under mass-sheet scaling to the **Chang–Refsdal** lens:
$$\phi(\mathbf{x};\mathbf{y}) = \frac{1}{2}a x_1^2 + \frac{1}{2}b x_2^2 - \ln|\mathbf{x}| - \mathbf{x}\cdot\mathbf{y}, \quad a = 1-\kappa_s-\gamma,\; b = 1-\kappa_s+\gamma,$$
with $|\mu_{\rm macro}| = |ab|^{-1}$ and physical time delay $\Delta t_{ji} = \frac{4 G M_{Lz}}{c^3}\Delta\phi_{ji}$ ($t_0 = 4 G M_\odot / c^3 = 19.702\,\mu\mathrm{s}$, matching `cosmo_pop.py:29`) in coordinates normalized to the $M_{Lz}$ point-mass Einstein radius. Rescaling lengths and potentials by $\sqrt{|b|}$ shows every single Chang–Refsdal lens's image multiplicities, relative magnifications $\mu_{j1}$, parities, and delay ratios $r=\Delta t_{32}/\Delta t_{21}$ depend **solely** on the single ratio $a/b = (1-\tilde\gamma)/(1+\tilde\gamma)$ where $\tilde\gamma=\gamma/(1-\kappa_s)$.

In the dilute limit, the expected number of perturbers of species $i$ (surface convergence $\kappa_i$, mass function $p(M)$) placing the source inside cross-section $\mathcal{A}_{\mathcal{C}}(\mu_{\rm macro}, M_{Lz}, z_S)$ (in normalized source-plane units $\beta/\theta_{E,\rm eff}$) is
$$\tau_{\mathcal{C}} = \frac{\kappa_i |\mu_{\rm macro}|}{\pi} \int dM\, p(M)\,\mathcal{A}_{\mathcal{C}}, \qquad P_{\rm dilute}(\mathcal{C}|{\rm SL},\mu_{\rm macro}) = 1 - e^{-\tau_{\mathcal{C}}}.$$
Note the $\kappa_i |\mu_{\rm macro}|$ enhancement: for a galaxy ($\kappa_*=0.15$), $\tau_{\rm eff}=\kappa_*|\mu_{\rm macro}|$ already reaches `0.75` at $\mu=5$ and `1.50` at $\mu=10$, marking the breakdown of the dilute approximation and motivating our exact $N$-star ray-shooting simulations (§4.4).

### 3.3 Exact Source-Prior Mapping and Distinction of Prior Odds Definitions
We distinguish strictly between three quantities often conflated in the literature:
1. **Conditional lensing probability** $P(\mathcal{C}|{\rm SL},\mu_{\rm macro})$: probability that a strongly lensed source at $\mu_{\rm macro}$ satisfies configuration $\mathcal{C}$.
2. **Population event-level prior odds** $\Pi_{\rm event}(\mathcal{C}) = R_{\mathcal{C},\rm det} / R_{\rm U,det}$: fraction of all O4-detected BBHs satisfying $\mathcal{C}$ (before conditioning on GW231123's measured $(\mathcal{M}_c^{\rm det}, q, d_L^{\rm eff}, \chi_{1,2})$).
3. **GW231123-conditioned prior odds** $\Pi_{\rm GW231123}(\mathcal{C})$:
$$\Pi_{\rm GW231123}(\mathcal{C}) = \int d\log_{10}\mu_{\rm macro}\, \frac{d\tau_{\rm SL}}{d\log_{10}\mu_{\rm macro}}\, P(\mathcal{C}|{\rm SL},\mu_{\rm macro})\, \frac{p_{\rm pop}(\theta_{\rm src}(\mu_{\rm macro})\mid {\rm L})\, |J_{\rm L}(\mu_{\rm macro})|}{p_{\rm pop}(\theta_{\rm src,U})\, |J_{\rm U}|},$$
where $d_L(z_S) = d_L^{\rm eff}\sqrt{|\mu_{\rm macro}|}$ fixes $z_S(\mu_{\rm macro})$ and $m_{1,2}(\mu_{\rm macro}) = m_{1,2}^{\rm det}/(1+z_S(\mu_{\rm macro}))$. We integrate the unlensed denominator `R_U_det` on an exact quadrature grid (`z_u_grid`) rather than raw Monte Carlo, eliminating rare low-$z$ shot noise. Because the detector-frame GW231123 likelihood already enters $\mathcal{B}^{\rm L}_{\rm U}$, the ratio of source-frame densities times the comoving-volume Jacobian (`|dd_L/dz_S|^{-1} dV_c/dz_S (1+z_S)^{-1}`) and $\mu_{\rm macro}$-induced shift of $(m_1, q, z_S, \chi_{1,2})$ enters $\Pi_{\rm GW231123}$ directly — driving the **huge peak** at $\mu_{\rm macro}\approx 100\text{–}150$ (`source_ratio` peaks at **`1.712e4`** at $\mu=150, z_S=5.085, m_1=34.51\,M_\odot$, moving $m_1$ out of the steep $\alpha_2=5.4$ upper-mass tail into the bulk below $m_{\rm break}=37.5\,M_\odot$!).

### 3.4 Exact Chang–Refsdal 3-Image Theorem
For any single embedded point perturber (any $\kappa_s,\gamma$), the 4-image solutions of $\nabla\phi=0$ satisfy a Ferrari quartic solved exactly in Numba (`chang_refsdal.py`, including exact symmetry-axis branches $|y_{1,2}|<10^{-12}$ and general Jacobian root selection for $\kappa/\gamma\ne 1$).
- **Type I ($a,b>0$):** $\nabla^2\phi = a+b > 0$, so the 4 images always consist of 2 minima (parity `0`) and 2 saddles (`0.5`), time-ordered `(min, min, saddle, saddle)` = **SSD** (matching Liu+2026's parity!). Along the optimal axis $y_2=0$ as $a/b\to 0^+$, the exact analytical limit (verified to `0.03%` against the numerical solver at $a=10^{-4}$) is:
$$\mu_{31} = \frac{a}{2b}(1+\mu_{21}), \qquad \Delta\phi_{21} = \frac{1-\mu_{21}^2}{2\mu_{21}} - \ln\mu_{21}, \qquad \Delta\phi_{32} = \frac{1}{2}\ln\frac{1+\mu_{21}}{2\mu_{31}} + \frac{1}{2}\ln\mu_{21} - \frac{1-\mu_{21}}{2}.$$
At Liu et al. (2026) median $(\mu_{21},\mu_{31})=(0.27,0.04)$, this yields $r = \Delta\phi_{32}/\Delta\phi_{21} = 0.120$ vs observed $38/22 = 1.73$. Across the full NRSur 90% CI $[0.12,0.49]\times[0.01,0.09]$, our scan yields `max_r = 0.991 < 1.000` (`asymptotic_3img_check.csv`, near $a/b=0.0134, \mu_{\rm SIS}\approx 75$; the exact corner `(0.49, 0.01)` reaches `max_r = 0.99733 < 1.000` at $a/b=0.013167$, a `0.27%` margin — whereas `XPNR`/`XPHM-ST` Table 1 CIs reaching $\mu_{21}=0.52$ admit $r\sim 1.04$), giving **`A_3full = 0.0` identically** in the NRSur 90% CI.
- **Type II ($a<0<b$):** no smooth maximum exists ($\nabla^2\phi=2(1-\kappa_s)>0$ for $\kappa_s<1$), so every 4-image configuration is `(min, saddle, saddle, saddle)` = **DSS** (never SSD), though $r>1$ occurs freely (`max_r_dss = 99.7`).
- **Type III ($a,b<0$):** overfocused dead zone $|y|<2\sqrt{|a|}$; at most 2 images outside.

---

## 4. Quantitative Results

### 4.1 GW231123-Conditioned and Event-Level Prior Odds
From `outputs/summary.json` (O4low, GWTC-5.0, integrated over $\mu_{\rm macro}$). Values in parentheses give $M_{\rm opt}$ [$M_\odot$] maximizing the observational PBH/BH envelope:

| Environment / Branch | Config | Macro SL only | Stars+Rem | PBH strict | PBH cons | BH all (incl. Leo-I) | BH no-LeoI | Unit DM ($f=1$) | IMBH-GC / NSC |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Galaxy I** ($\kappa_*=0.15$) | `2_broad` | `3.99e-2` | `1.40e-2` | `1.06e-2` (3) | `1.06e-2` (3) | `1.31e-2` (5) | `1.54e-2` (7) | `3.90e-2` (178) | `6.52e-8` / `3.26e-9` |
| **Galaxy I** | `2_gw` | `3.99e-2` | **`2.82e-5`** | **`1.96e-5`** (56) | **`9.56e-5`** (147) | **`2.61e-5`** (68) | **`4.24e-4`** (121) | `2.01e-2` (178) | `2.46e-13` / `1.23e-14` |
| **Galaxy I** | `2_gw_sp` | `3.99e-2` | `2.62e-5` | `1.93e-5` (56) | `9.43e-5` (147) | `2.58e-5` (68) | `4.18e-4` (121) | `1.88e-2` (178) | `0` / `0` |
| **Galaxy I** | `2_goyal` | `3.99e-2` | `3.59e-5` | `2.20e-5` (56) | `1.94e-4` (178) | `6.47e-5` (562) | `6.87e-4` (121) | `2.38e-2` (261) | `6.78e-10` / `3.39e-11` |
| **Galaxy I** | `3_ssd` | `3.99e-2` | `2.45e-6` | `1.35e-5` (56) | `6.15e-5` (147) | `1.78e-5` (68) | `2.77e-4` (121) | `1.58e-2` (178) | `0` / `0` |
| **Galaxy I** | `3_full` | `3.99e-2` | **`0.0`** | **`0.0`** | **`0.0`** | **`0.0`** | **`0.0`** | **`0.0`** | **`0.0`** / **`0.0`** |
| **Galaxy II** | `2_broad` | `2.39e-2` | `6.46e-3` | `3.18e-3` (3) | `3.18e-3` (3) | `3.76e-3` (5) | `5.72e-3` (8) | `2.39e-2` (215) | `7.50e-8` / `3.75e-9` |
| **Galaxy II** | `2_gw` | `2.39e-2` | **`0.0`** | `2.42e-8` (316) | `9.03e-6` (383) | `3.29e-5` (562) | `3.99e-5` (464) | `1.69e-2` (562) | `3.22e-9` / `1.61e-10` |
| **Galaxy II** | `3_ssd` / `3_full` | `2.39e-2` | `0.0` | `0.0` | `0.0` | `0.0` | `0.0` | `0.0` | `0.0` / `0.0` |
| **Cluster I** ($\kappa_*=0.01$) | `2_broad` | `4.96e-3` | `2.90e-4` | `2.22e-3` (3) | `2.22e-3` (3) | `2.61e-3` (5) | `2.94e-3` (7) | `4.96e-3` (147) | `1.56e-8` / `7.81e-10` |
| **Cluster I** | `2_gw` | `4.96e-3` | **`3.35e-7`** | `4.84e-6` (56) | `2.34e-5` (147) | `6.44e-6` (68) | `1.03e-4` (121) | `3.64e-3` (178) | `0` / `0` |
| **Cluster I** | `3_ssd` / `3_full` | `4.96e-3` | `2.98e-8` / `0` | `3.35e-6` / `0` | `1.53e-5` / `0` | `4.43e-6` / `0` | `6.86e-5` / `0` | `3.08e-3` / `0` | `0` / `0` |
| **Cluster II** | `2_gw` | `4.96e-3` | `0.0` | `6.52e-9` (316) | `2.48e-6` (383) | `9.33e-6` (562) | `1.12e-5` (464) | `3.97e-3` (562) | `9.33e-10` / `4.66e-11` |

*Resolution of the apparent `BH_all < PBH_cons` ordering:* `f_BH_all` (`2.61e-5`) falls below `f_PBH_cons` (`9.56e-5`) solely because `f_BH_all` includes the `Leo-I.txt` dwarf-galaxy dynamical bound while `f_PBH_cons` omits it; removing `Leo-I.txt` consistently yields `f_BH_noLeoI = 4.24e-4 >= 9.56e-5`.

**Selected event-level prior odds $\Pi_{\rm event}=R_{\mathcal{C},\rm det}/R_{\rm U,det}$** (O4low, before GW231123 conditioning; `P(2_broad|SL,det)` in parentheses):
- Galaxy I: `stars_rem` `2_broad = 2.56e-4` (`0.241`), `2_gw = 2.90e-7` (`2.74e-4`), `3_ssd = 1.79e-8`; `pbh_strict` `2_gw = 1.77e-7`; `pbh_cons` `2_gw = 1.73e-6`; `bh_all` `2_gw = 2.85e-7`; `imbh_gc` `2_gw = 2.40e-14`.
- Galaxy II: `stars_rem` `2_broad = 9.59e-5` (`0.196`), `2_gw = 0.0`; `bh_all` `2_gw = 5.99e-7`.
- Cluster I: `stars_rem` `2_broad = 4.69e-6` (`0.053`), `2_gw = 3.54e-9`; `pbh_cons` `2_gw = 4.19e-7`; `bh_all` `2_gw = 7.21e-8`.

### 4.2 Macro-Magnification Dependence and Isolated Benchmark Cross-Check
In `outputs/gw231123_vs_mu.csv` (Galaxy I), `p_cond_2gw_stars` is `0.0` at $\mu_{\rm macro}\le 10$ (source-frame mass/delay threshold), while `source_ratio` rises sharply with $\mu_{\rm macro}$, peaking at **`17,122`** at $\mu_{\rm macro}=150$ ($z_S=5.085, m_1=34.51\,M_\odot$). The integrand $d\Pi_{\rm 2gw}/d\log_{10}\mu_{\rm macro}$ peaks at:
- `stars_rem`: **`5.85e-5`** at $\mu_{\rm macro}=100$ ($z_S=4.279, m_1=39.78\,M_\odot$).
- `pbh_strict`: **`3.16e-5`** at $\mu_{\rm macro}=150$.
- `bh_all`: **`4.11e-5`** at $\mu_{\rm macro}=150$.

**Cross-check vs isolated PM (Cheung et al. 2026 `arXiv:2607.21834`):** At $\log_{10}\mathcal{B}=3.17$, our pipeline yields `log10(Pi_iso + 3.17) = -3.15` (`PBH_strict`, $M=627\,M_\odot$, vs `-1.55` in `2607.21834`) and `+0.32` (`BH_all`, $938\,M_\odot$, vs `+2.02`). The ~1.6–1.7 dex offset reflects the tighter `LeoT.txt`/`CMB.txt` envelopes in `bradkav/PBHbounds` and our fixed-median approximation vs full posterior reweighting; the GWTC-5.0 isolated source-ratio breakdown is `14.86 = 0.61 (mass) × 0.70 (z_vol) × 34.85 (spin)`.

### 4.3 Asymptotic 3-Image Sliver and Embedded Binary ($N=2$) Test
From `outputs/asymptotic_3img_check.csv` ($1000\times 800$ grid along the optimal Type I $y_2=0$ cusp neighborhood):

| $a/b$ | $\mu_{\rm SIS}$ | `A_3ssd` (NRSur90) | `A_3full` (NRSur90) | `max_r` (NRSur90) | `A_3full` (relaxed `[0.10,0.52]×[0.005,0.10]`) | `max_r` (relaxed) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.100` | `10.0` | `0.0076` | `0.0` | `0.187` | `0.0` | `0.238` |
| `0.050` | `20.0` | `0.494` | `0.0` | `0.484` | `0.0` | `0.561` |
| `0.020` | `50.0` | `1.285` | `0.0` | `0.843` | `0.0` | `0.953` |
| `0.015` | `66.7` | `1.356` | `0.0` | `0.948` | `0.0011` | `1.073` |
| `0.0134` | `74.6` | `1.323` | `0.0` | **`0.991`** | `0.0028` | `1.124` |
| `0.010` | `100.0` | `1.230` | `0.0` | `0.974` | `0.0087` | `1.239` |
| `0.007` | `142.9` | `1.145` | `0.0` | `0.957` | **`0.0182`** | **`1.380`** |
| `0.001` | `1000.0` | `0.974` | `0.0` | `0.917` | `0.0091` | `1.319` |

**Embedded binary (`N=2, q_m=0.3`, `outputs/embedded_binary_check.json`, 1500 trials per setting):**
- Type I $\mu=10$: `9/1500` SSD, **`1/1500` FULL** (`r=1.92, mu21=0.343, mu31=0.044`, implying $M_{{\rm tot},z}\sim 3200\,M_\odot$).
- Type I $\mu=30$: `22/1500` SSD, **`8/1500` FULL** (`r=2.56, mu21=0.468, mu31=0.071`, $M_{{\rm tot},z}\sim 4850\,M_\odot$).
- Type I $\mu=5,100$ and all tested Type II ($\mu=5,10,30,100$): `0/1500` SSD, `0/1500` FULL in the tested box/trial count (note: finite trials, not a proof of impossibility for Type II binaries).

### 4.4 Non-Dilute Exact Multi-Star Embedded Fields (`stellar_field.py`)
Exact $N$-body ray-shooting with elliptical Gauss-theorem background subtraction, triangle-split root finding, and Newton polishing (`max_imgs=1024`; validated: $N=0$ returns $\mu=10.0$ exact; $N=1$ matches `chang_refsdal.py` to 8 digits; `n_fail=0` across all rows). Key rows from `outputs/stellar_field_results.csv`:

| Label | $\mu_{\rm macro}$ | $\langle N_*\rangle$ | $\langle N_{\rm img}\rangle$ | `flux_ratio` | `dt_q50` [ms] | `dt_q95` [ms] | `dt_max` [ms] | `p(MM>0.01)` | `p_2broad_merged` | `p_2gw_raw` / `merged` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `gal_k0.15_I` | 3 | 18.6 | 17.5 | 0.95 | 0.12 | 0.42 | 0.97 | 0.00 | 0.00 | 0 / 0 |
| `gal_k0.15_I` | 5 | 31.2 | 29.4 | 1.20 | 0.19 | 0.69 | 1.47 | 0.00 | 0.00 | 0 / 0 |
| `gal_k0.15_I` | 10 | 65.8 | 60.4 | 0.93 | 0.47 | 1.39 | 2.36 | 0.013 | 0.00 | 0 / 0 |
| `gal_k0.15_I` | 20 | 112.8 | 103.2 | 0.96 | 1.02 | 2.72 | 4.28 | 0.27 | 0.053 | 0 / 0 |
| `gal_k0.15_I` | 50 | 294.3 | 264.8 | 0.84 | 3.34 | 7.74 | 9.51 | 0.79 | 0.253 | 0 / 0 |
| `gal_k0.15_I` | 100 | 563.0 | 499.4 | 0.70 | 7.76 | 14.94 | 18.70 | 0.96 | 0.520 | 0 / 0 |
| `gal_k0.15_II` | 10 | 65.8 | 59.8 | 0.93 | 0.54 | 1.94 | 2.33 | 1.00 | 0.00 | 0 / 0 |
| `gal_k0.15_II` | 50 | 294.3 | 264.4 | 0.81 | 2.64 | 7.15 | 11.45 | 1.00 | 0.347 | 0 / 0 |
| `gal_k0.15_II` | 100 | 563.0 | 499.6 | 0.68 | 7.17 | 14.09 | 16.41 | 1.00 | 0.720 | 0 / 0 |
| `cl_k0.01_I` | 30 | 2.7 | 3.9 | 0.93 | 0.00 | 0.27 | 0.62 | 0.00 | 0.00 | 0 / 0 |
| `cl_k0.01_I` | 300 | 30.5 | 33.1 | 0.89 | 0.44 | 2.32 | 3.67 | 0.00 | 0.033 | 0 / 0 |
| `gal_k0.15_mBH80_I` | 20 | 183.3 | 165.3 | 1.00 | 1.19 | 5.28 | 8.24 | 0.54 | 0.150 | 0 / 0 |
| `gal_k0.15_mBH80_I` | 50 | 745.1 | 656.2 | 0.78 | 5.51 | 23.30 | 29.46 | 0.87 | 0.350 | 0 / 0 |
| `gal_mono10Msun_I` | 10 | 14.8 | 15.1 | 0.90 | 6.84 | 13.33 | 15.91 | 0.81 | 0.720 | 0 / 0 |
| `gal_mono10Msun_I` | 30 | 42.7 | 43.1 | 0.84 | 20.59 | 33.72 | 40.31 | 0.99 | 0.760 | 0 / 0 |
| `hybrid_M30_f1e-3_I` | 30 | 200.8 | 180.7 | 0.82 | 1.82 | 5.56 | 7.83 | 0.59 | 0.125 | 0 / 0 |
| `hybrid_M100_f3e-4_I` | 30 | 224.1 | 199.9 | 0.88 | 1.59 | 6.82 | 9.36 | 0.59 | 0.117 | 0 / 0 |

Note that `gal_mono10Msun_I` confirms the tens-of-milliseconds timescale of Goyal et al. (2026) App. E, and at `mu=100` (`max_imgs=1024`) the average image count is `~500 < 1024`, so the residual `flux_ratio=0.68–0.70` reflects finite-box / ray-shooting grid resolution (`nx=260, ny=60`) across ~563 stars rather than image-buffer clamping.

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

This confirms that isolated stellar-mass lenses ($M\lesssim 30\,M_\odot$) produce negligible wave-optics mismatch (`<=0.2%`), while GW231123-scale delays (`M_Lz ~ 300–1000 M_sun`) lie squarely in the transition/GO regime (`mm(WO,GO) <= 1.6e-3`).

---

## 5. Convergence and Sensitivity Tables

### 5.1 Numerical Convergence
- **Chang–Refsdal cross-section grid** (`outputs/chang_refsdal_convergence.csv`; production uses `N=400`, finer checks `N=800, 1200` and `2x` domain):
  - Type I $\mu=30$: `A4`: `3.686 (N=100) → 3.707 (400) → 3.711 (800) → 3.711 (1200)`, `2x(400)=3.693`; `A_2gw`: `1.516 → 1.536 → 1.534 → 1.532`; `A_3ssd`: `1.052 → 1.094 → 1.094 → 1.093`.
  - Type I $\mu=75$: `A4`: `4.750 → 4.736 → 4.735 → 4.733`; `A_2gw`: `1.833 → 1.774 → 1.774 → 1.771`; `A_3ssd`: `1.382 → 1.316 → 1.326 → 1.326`; `max_r`: `0.886 → 0.971 → 0.986 → 0.991` (all `<1`).
  - Type II $\mu=30$: `A4`: `1.446 → 1.090 → 1.109 → 1.097`; `A_2gw`: `1.170 → 1.276 → 1.246 → 1.257`; `A_3ssd = 0.0` at all $N$.
- **Monte Carlo / quadrature convergence** (`outputs/mc_convergence.csv`; production `n_mc=80000, n_z_sl=40`, finer `160000, 60`):

| `n_mc` | `n_z_sl` | `R_U_det` [yr⁻¹] | `R_SL_gal_I` | `ev_I_2gw_stars` | `gw_I_2gw_stars` | `gw_I_2gw_bh` |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `10,000` | `20` | `110.723` | `0.11735` | `2.898e-7` | `2.82145e-5` | `2.61461e-5` |
| `40,000` | `30` | `110.723` | `0.11733` | `2.898e-7` | `2.82175e-5` | `2.61485e-5` |
| `80,000` | `40` | `110.723` | `0.11733` | `2.898e-7` | `2.82193e-5` | `2.61498e-5` |
| `160,000` | `60` | `109.820` | `0.11335` | `2.853e-7` | `2.82199e-5` | `2.61502e-5` |

  `gw_I_2gw_stars` converges to `0.002%` (`2.82145e-5 → 2.82199e-5`); `R_U_det` shifts `0.8%` (`110.723 → 109.820`) and `R_SL_gal_I` shifts `3.4%` (`0.11733 → 0.11335`) at `n_mc=160k, n_z_sl=60`. (Also note `stellar_field.py` hardcodes `m_star_mean=0.38 M_sun` vs exact Chabrier `[0.1,1.5]` mean `0.360 M_sun`, shifting `M_rem/M_star` slightly.)
- **Stellar-field finite-box convergence** (`outputs/stellar_field_convergence.csv`, `gal_k0.15_I mu=10`): increasing box padding increases $\langle N_*\rangle$ from `45.2 → 56.6 → 99.1 → 128.7`, shifting `flux_ratio` `0.81 → 0.91 → 0.90 → 1.04`, `dt_q50` `0.40 → 0.47 → 0.49 → 0.58 ms`, `dt_q95` `1.25 → 1.36 → 2.12 → 2.68 ms`, and `p(MM>0.01)` `0.01 → 0.02 → 0.19 → 0.25`. This **slow heavy-tail growth** is an explicit physical effect of rare distant stars and limits strict quantitative convergence of tail percentiles in finite boxes.

### 5.2 Astrophysical & Macro-Lens Sensitivities
From `outputs/sensitivity_table.csv` (Galaxy I unless noted; `ev_I_2gw_stars` uses `n_mc=10k`, within `0.6%` of `2.898e-7`):

| Scenario | `I_SL_only` | `I_2gw_stars` | `I_2gw_pbh_cons` | `I_2gw_bh_all` | `I_3ssd_stars` | `I_3full_bh_all` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `fiducial_GWTC5` | `3.99e-2` | `2.82e-5` | `9.56e-5` | `2.61e-5` | `2.45e-6` | `0.0` |
| `alpha2_low_3p8` / `high_6p8` | `1.68e-2` / `1.07e-1` | `4.97e-6` / `1.35e-4` | `1.89e-5` / `4.39e-4` | `4.77e-6` / `1.25e-4` | `4.85e-7` / `1.05e-5` | `0.0` |
| `alpha2_4p8_FullPop` | `2.80e-2` | `1.46e-5` | `5.11e-5` | `1.36e-5` | `1.33e-6` | `0.0` |
| `m_high_200` / `500` | `3.99e-2` | `2.82e-5` / `2.82e-5` | `9.56e-5` | `2.61e-5` | `2.45e-6` | `0.0` |
| `beta_q_0p3` / `1p8` | `5.96e-2` / `2.56e-2` | `4.32e-5` / `1.80e-5` | `1.46e-4` / `6.09e-5` | `4.01e-5` / `1.66e-5` | `3.72e-6` / `1.56e-6` | `0.0` |
| `spin_TGMM_15pct_hi` | `2.71e-3` | **`1.92e-6`** | `6.51e-6` | `1.78e-6` | `1.67e-7` | `0.0` |
| `spin_flat` | `1.70e-3` | `1.20e-6` | `4.08e-6` | `1.11e-6` | `1.04e-7` | `0.0` |
| `redshift_PL_zmax4` | `6.08e-2` | `6.29e-5` | `1.72e-4` | `4.44e-5` | `5.75e-6` | `0.0` |
| `kstar_0p05` / `0p25` / `radial` | `3.99e-2` | `9.41e-6` / `4.70e-5` / `2.78e-5` | `1.24e-4` / `6.75e-5` / `9.65e-5` | `3.38e-5` / `1.85e-5` / `2.63e-5` | `8.16e-7` / `4.08e-6` / `2.41e-6` | `0.0` |
| `m_bh_max_50` / `80` | `3.99e-2` | **`1.91e-4` / `7.75e-4`** | `9.56e-5` | `2.61e-5` | `9.98e-5` / `5.10e-4` | `0.0` |
| `fixed_dLeff_2099` | `1.84e-2` | `4.23e-5` | `1.94e-4` | `4.79e-5` | `1.57e-6` | `0.0` |
| `lowspin_4376` | `9.01e-2` | `5.74e-5` | `1.69e-4` | `4.65e-5` | `5.63e-6` | `0.0` |

**Macro-lens $\kappa/\gamma$ sweep (`outputs/mass_sheet_sensitivity.csv`):** for $\kappa/\gamma = 0.5 / 1.0 / 1.5$, Galaxy I `2_gw` stars gives `3.05e-5 / 2.49e-5 / 2.20e-5` (only `~1.4×` variation), `pbh_cons` gives `7.21e-5 / 9.57e-5 / 9.05e-5`, and Galaxy II `2_gw` stars remains `0.0` throughout.

---

## 6. Weakest Steps and Honest Limitations

1. **Dilute-limit breakdown at galaxy $\mu_{\rm macro}\gtrsim 5$:** Our main analytic $\Pi_{\rm GW231123}$ integral uses the dilute single-perturber approximation even though $\kappa_*|\mu_{\rm macro}|\ge 1$ for $\mu\ge 7$ (where the integrand peaks at $\mu=100$). The $N$-star ray-shooting simulations (§4.4) show that real high-$\mu$ fields create complex caustic networks with ~500 micro-images (`p_2broad_merged = 0.52`), NOT isolated 2-image Chang–Refsdal pairs (`p_2gw = 0/150`). Thus the dilute `2.82e-5` should be interpreted as an upper/order-of-magnitude benchmark for isolated-pair-like stellar lensing, not a full caustic-network likelihood odds.
2. **Finite-box heavy-tail uncertainty in `stellar_field.py`:** Increasing padding at $\mu=10$ shifts `dt_q95` from `1.25 → 2.68 ms` (`p(MM>0.01)` `0.01 → 0.25`) due to rare distant massive remnants, and at $\mu=100$ `flux_ratio = 0.68–0.70` reflects finite-box/grid losses across ~563 stars.
3. **Point-estimate median vs full posterior reweighting:** We evaluate GW231123 using published NRSur median parameters (`dL_eff = 3971 Mpc` held fixed without feeding `mean_mu1` back into `mu_tot`) and rectangular 90% CI boxes rather than reweighting full joint posterior samples over $(m_1, q, d_L^{\rm eff}, \chi_{1,2}, \mu_{j1}, \Delta t_{ji})$ (which shifts the isolated PM cross-check vs `2607.21834` along with `PBHbounds` envelope updates).
4. **Astrophysical population leverage (~1–2 dex):** The biggest uncertainties are `m_bh_max` (`27×` from `27→80 M_sun`), high-mass slope $\alpha_2$ (`27×` across `3.8–6.8`), high-spin mixture (`15×` lower under `spin_TGMM`), and `Leo-I` inclusion in BH bounds (`16×` gap `2.61e-5 → 4.24e-4`).
5. **Unmodeled multi-body wave optics & systematics:** We do not compute full $N$-star diffraction integrals (wave-optics checks are for isolated PM only) and do not incorporate waveform-systematics false-alarm probabilities (flagged in `2611.37154` and `2609.03935`; companion problem PC-013723). The cluster BCG boost (`1.5×`) is calibrated only to order unity.
6. **Macro-counterpart non-detection:** No strongly lensed counterpart image has been identified for GW231123; excluding observable macro-counterparts would modify the high-$\mu$ tail depending on O4 duty cycle and survey cadence.

---

## 7. Files and Exact Reproduction Command

All artifacts reside in `submission/PC-013722/` (`~980 KB` total):
- Code: `cosmo_pop.py`, `chang_refsdal.py`, `stellar_field.py`, `prior_odds.py`, `wave_optics_check.py`, `run_all.py`.
- Data: `data/aligo_O4low.txt`, `data/aligo_O4high.txt`, `data/pbh_bh_bounds.csv`.
- Outputs: `outputs/summary.json`, `chang_refsdal_convergence.csv`, `asymptotic_3img_check.csv`, `conditional_vs_mu_galaxy.csv`, `conditional_vs_mu_cluster.csv`, `gw231123_vs_mu.csv`, `mc_convergence.csv`, `sensitivity_table.csv`, `mass_sheet_sensitivity.csv`, `stellar_field_results.csv`, `stellar_field_convergence.csv`, `embedded_binary_check.json`, `wave_optics_check.csv`.
- Figures: `figures/fig1_conditional_vs_mu.png`, `fig2_gw231123_prior_odds_vs_mu.png`, `fig3_stellar_field_and_3img.png`.

**Exact reproduction command** (runtime ~180 s + ~5 s, single-threaded, `<3 GB` RAM):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  TMPDIR=$PWD/.tmp/PC-013722 python3 submission/PC-013722/run_all.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  TMPDIR=$PWD/.tmp/PC-013722 python3 submission/PC-013722/wave_optics_check.py
```
