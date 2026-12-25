# PC-003234: Existence and Temperature Regime of an Underlying Universal Linear-Response Spectrum in Supercooled Liquids

**Verdict:** `partial` (rigorous quantitative resolution for open Roskilde molecular-liquid dielectric, shear-modulus, shear-compliance/fluidity, bulk-modulus, and high-pressure dielectric datasets + exact analytical theory of estimator bias, modulus–compliance inversion, and self/cross-correlation superposition; raw DDLS spectra, aprotic ionic liquids, and inorganic network liquids remain open because the relevant public repositories are bot-gated or data-on-request).

---

## 1. Executive Summary

We combine (i) exact analytical/numerical theory and (ii) a reproducible multi-modal reanalysis of **991 deduplicated open experimental spectra** (reduced from 1,012 raw files after removing 7 mislabeled upstream duplicate `GlyNeat_*5K.txt` files in `PCCP_20_1716_2018_data.zip` whose numerical bodies match `GlyWat03/05/06` and 14 cross-archive `Squalane bulk_K` duplicates in `JCP146_2017` matching calibrated `JCP154_2021`). Of the 991 unique records, **535 pass QC** (401 rejected for `insufficient_peak_coverage`: 191 `cov_no_whalf`, 162 `cov_hi_lt_1.2`, 48 `cov_lo_lt_0.6`; 50 `no_interior_peak`; 2 `sub_debye_artifact` below $w_{1/2} = 1.10$ decades vs. exact Debye floor $2\log_{10}(2+\sqrt{3}) = 1.1439$ dec; 2 `spike_only`; 1 `too_few_pts`).

**Pre-QC vs. post-QC liquid coverage** (`glass.ruc.dk/data/`):
- **Pre-QC:** 36 dielectric, 27 shear-modulus ($G''$), 4 bulk-modulus ($K''$), 4 high-pressure dielectric liquids/mixtures; 19 paired diel+shear.
- **Post-QC:** **32 dielectric**, **23 shear $G''$** (16 non-mixture, non-oligomer), **4 bulk $K''$**, **4 high-$P$ dielectric**; **15 paired diel+shear** (dropped: `3M3H`, `6M3H`, `PPG400`, `SSA` in diel; `3M3H`, `4M3H`, `5M3H`, `6M3H` in shear).
- Cross-check against Nielsen et al.'s (2009) published `1MinimumSlope` table across **85 matched spectra**: median $\Delta\beta_{\min} = -0.000008$ (IQR $= 0.0009$), median $\Delta w_{1/2} = +0.0223$ dec (IQR $= 0.0579$).

**Core findings (strictly scoped to the analyzed molecular liquids and $(T, P)$ windows):**

1. **Unresolved Tension Between `GG(2, 0.5)` and `KWW(0.67)` vs. Pure `CD` Estimator Confound:**
   - Exact kernel audit (validated to $3.49 \times 10^{-13}$ for GG and $1.94 \times 10^{-15}$ against the exact Faddeeva closed form for `KWW(0.5)`) shows that on $\log_{10}(\nu/\nu_{\max}) \in [-1.0, 2.0]$:
     - `GG(alpha=2, beta=0.50)` ($w_{1/2} = 1.9666$ dec, $\beta_{\min}(2.0) = 0.468$) is closely mimicked by `KWW(0.545)` ($\text{RMSE} = 0.0072$ log$_{10}$) and by **`CD(0.390)`** ($\text{RMSE} = 0.0183$ log$_{10}$).
     - By contrast, **`KWW(0.67)`** (Simon, Barrat, Berthier, *PRX* **16**, 011035, 2026; `arXiv:2506.21290v2`; $w_{1/2} = 1.6497$ dec, $\beta_{\min}(2.0) = 0.646$) is **genuinely distinct** from `GG(2, 0.50)` ($\text{RMSE} = 0.0473 / 0.0668 / 0.0872$ log$_{10}$ on $[-1, 1.5/2.0/2.5]$; best-fit `GG(2, beta)` gives $\beta_{\mathrm{GG}} = 0.816 / 0.791 / 0.770$).
     - Meanwhile, `CD` fitted to `KWW(0.67)` gives $\beta_{\mathrm{CD}} = 0.521 / 0.561 / 0.588$ ($\text{RMSE} = 0.0155\text{--}0.0237$). Hence the **lower edge** of Rössler & Becher's (2025) abstract range ($\beta_{\mathrm{CD}} = 0.39, \beta_K = 0.52$) coincides with `GG(2, 0.50)`, whereas $\beta_K = 0.67$ and the upper edge ($\beta_{\mathrm{CD}} = 0.80, \beta_K = 0.73$) represent genuinely narrower/steeper spectra.
   - Exact analytical identity confirmed numerically: `GG(alpha=1, beta=0.50)` equals `KWW(beta_K=0.50)` ($w_{1/2} = 2.1892$ dec, $\text{asym} = 1.361$, $\beta_{\min}(1.5,2.0,3.0,5.0) = (0.415, 0.453, 0.485, 0.499)$).

2. **Exact Two-Component Self + Cross-Correlation Superposition Model:**
   - For unit-strength superposition $\chi''(\omega) = (1-f)\chi''_{\mathrm{self}}(\omega;\omega_s) + f\chi''_{\mathrm{cross}}(\omega;\omega_c)$ with Kirkwood weight $f = (g_K - 1)/g_K$, $\chi''_{\mathrm{self}} = \mathrm{GG}(2, 0.5)$, and $\chi''_{\mathrm{cross}} = \text{Debye}$ ($r = \omega_c/\omega_s$):
     - At $r = 1.0$, increasing $g_K = 1 \to 6$ monotonically drives $\beta_{\min}(2.0): 0.468 \to 0.829$ and $w_{1/2}: 1.97 \to 1.21$ dec while remaining unimodal.
     - At $r = 0.1$ (slow Debye mode), the response is **non-monotonic**: moderate $g_K = 1.5\text{--}2.0$ *first broadens* the merged peak ($w_{1/2} \to 2.40$ dec, $\beta_{\min}(2.0) \to 0.427$) before steeper $g_K \ge 4$ pushes $\beta_{\min}(2.0)$ above $0.55$.
     - **High-frequency reversion lemma:** because Debye decays as $\omega^{-1}$ while unit-strength `GG(2, 0.5)` decays as $A_s \omega^{-1/2}$ with exact coefficient $A_s = \pi / [\Gamma(1/4)\sqrt{\omega_s}] = 0.671622$ at true peak $\omega_s = 1.664516$ (grid-peak estimate in `theory_audit.json`: $0.670685$, numerical check at $\omega/\omega_s = 10^6$: $0.670304$), the cross-mode dominates only below $\omega_x/\omega_s = [(g_K-1)r/A_s]^2$; above $\omega_x$, the asymptotic slope always reverts to $-1/2$.
     - **Antiparallel positivity bound:** subtracting a Debye mode at ratio $r$ while preserving $\chi''(\omega) \ge 0$ everywhere imposes $g_{K,\min}(r) = 0.774, 0.487, 0.403, 0.423$ at $r = 0.2, 0.5, 1.0, 1.5$.

3. **Non-Universality in Raw Dielectric $\varepsilon''$ and Shear Modulus $G''$ vs. Apolar vdW Clustering and Compliance/Fluidity Representation:**
   - **Raw dielectric $\varepsilon''$ (27 non-monoalcohol liquids):** universal `GG(2, 0.5)` is rejected overall (median $\text{RMSE} = 0.0291$ vs. $0.0058$ for free `GG(2, beta)`; only $10/27$ satisfy $\text{RMSE} \le 0.025$ and $5/27 \le 0.015$; $\beta_{\mathrm{GG}}$ median $= 0.5729$, IQR $= 0.3455$, LOO MAE $= 0.1987$). `KWW(0.67)` likewise passes only $10/27$ ($\text{RMSE} = 0.0352$), hitting polar vdW ($5/10$) and H-bonded polyols ($3/6$) while missing apolar/weakly polar vdW ($2/7$).
   - **Apolar / weakly polar vdW liquids cluster near `GG(2, 0.5)`:**
     - Dielectric ($n=7$): median $\beta_{\mathrm{GG}} = 0.5301$ (95% CI $[0.3678, 0.6289]$), $\beta_{\min}(2.0) = 0.5023$, median $\text{RMSE}_{\mathrm{GG}(2,0.5)} = 0.0210$ vs. `KWW(0.67)` $= 0.0402$ (`GG(2,0.5)` beats `KWW(0.67)` on $6/7$; note Fisher exact test for $4/7$ vs. $2/7$ compatibility at $\le 0.025$ gives $p = 0.592$ due to small $n=7$). `DC704` ($\text{RMSE} = 0.0054$), `DC705` ($0.0062$), and `TPE` ($0.0074$) match `GG(2, 0.5)` to $< 1.8\%$ RMS, whereas `DHIQ` ($0.0787$), `nPB` ($0.0431$), and `Squalane` ($0.0324$) deviate.
     - Shear modulus $G''$ ($n=6$): median $\beta_{\mathrm{GG}} = 0.4392$, median $\text{RMSE}_{\mathrm{GG}(2,0.5)} = 0.0117$ vs. `KWW(0.67)` $= 0.0564$ (`GG(2,0.5)` beats `KWW(0.67)` on $6/6$).
   - **Shear modulus $G''$ vs. Retardation Compliance $J''_{\mathrm{ret}}$ and Fluidity $\phi'(\nu) = \mathrm{Re}[1/\eta^*(\nu)]$:**
     - Across all $23$ post-QC shear-$G''$ liquids/mixtures, **`0/23` satisfy `KWW(0.67)`** at $\text{RMSE} \le 0.025$ (`GG(2,0.5)` beats `KWW(0.67)` on **`23/23`**).
     - In modulus representation $G''$, H-bonded polyols and monoalcohols ($n=8$) are systematically *broader* than `GG(2,0.5)` (median $\beta_{\mathrm{GG}} = 0.3104$, IQR $= 0.0366$, $0/8$ pass $\le 0.025$). In our reciprocal inversion calculation (Part 2 of `theory_analysis.py`), a `CD(0.5)` retardation compliance with realistic supercooled parameters ($\Delta J/J_\infty = 3\text{--}10$, $\eta_0/(G_\infty\tau) = 0.5\text{--}3$) inverts to a much broader modulus $G''$ ($w_{1/2} = 2.61\text{--}3.81$ dec, $\beta_{\min}(2.0) = 0.432\text{--}0.442$) shifted **higher in frequency** by $+0.85$ to $+1.77$ decades — matching the observed direction in all 18 real liquids ($J''_{\mathrm{ret}} - G''$ peak shift $= -0.344$ to $-2.362$ decades). By contrast, small $\Delta J/J_\infty = 1, \eta_r = 3$ shifts $G''$ *lower* ($-0.989$ dec).
     - Converting $G'' \to J''_{\mathrm{ret}}$ gives a **representation-dependent improvement that is not statistically universal** once mixtures are separated:
       - **All 17 non-oligomer entries** (12 pure + 5 `GlyWat` mixtures): median `GG(2,0.5)` RMSE drops $0.0294 \to 0.0198$ (improved $12/17$, worsened $5/17$: `DBP`, `DC704`, `DEP`, `TPE`, `mTol`; compat. $\le 0.025$: $7/17 \to 14/17$; **Wilcoxon $p = 0.0984$**).
       - **Pure molecular liquids only ($n=12$):** median RMSE $0.0296 \to 0.0228$ (improved $7/12$, worsened $5/12$; compat. $\le 0.025$: $5/12 \to 9/12$; **Wilcoxon $p = 0.4238$**). Strongest gains occur in H-bonded/slow-mode liquids (`Glycerol` $0.0414 \to 0.0175$, $\beta_{\mathrm{GG}}: 0.295 \to 0.582$, 7/7 spectra resolving $w_{1/2}$; `126HT` $0.0537 \to 0.0166$, $0.223 \to 0.486$; `DHIQ` $0.0999 \to 0.0170$, $0.200 \to 0.492$; `Squalane` $0.0565 \to 0.0233$, $0.233 \to 0.466$).
     - **Viscous baseline $1/\eta_0$ bias in fluidity $\phi'(\omega) = \omega J''_{\mathrm{ret}}(\omega) + 1/\eta_0$:** on $[0.8, 2.0]$ decades above the $G''$ peak, omitting the terminal $1/\eta_0$ term inflates raw $\beta_\phi = 1 - d\log_{10}\phi'/d\log_{10}\nu$ upward by $\sim +0.03$ to $+0.12$ (making raw $\beta_\phi$ appear tightly centered on $0.50$: median $0.5091$, IQR $0.0462$ for $n=17$; median $0.4946$, IQR $0.0703$ for pure $n=12$). Subtracting $1/\eta_0$ yields the true retarded fluidity exponent **$\beta_{\phi,\mathrm{ret}}$**: median **$0.4321$** (IQR $0.0880$, $n=17$) and **$0.4131$** (IQR $0.0722$, pure $n=12$; full range $0.284\text{--}0.490$), consistent with `GG(2, 0.5)`'s finite-window slope ($0.440$ at $\Omega=1.5$, $0.468$ at $\Omega=2.0$) on the upper half of the range, while `DHIQ` ($0.295$), `Squalane` ($0.284$), `126HT` ($0.356$), and `DBP` ($0.371$) lie clearly lower.
     - **Truncation and $\eta_0$ caveat:** 7 liquids (`Glycerol` 7/7 spectra, `DBP` 2/4, `DC704` 2/9, `PIB680` 2/2, `5PPE` 1/3, `PG` 1/2, `TPG` 1/3) resolve `Jret_w_half` in at least one spectrum, while only `Glycerol` resolves `w_half` across its entire multi-$T$ $J''_{\mathrm{ret}}$ series (deduplicated $T=198\text{--}210$ K). Under $\eta_0 \pm 3\%$ perturbations, $J''_{\mathrm{ret}}$ shifts in peak frequency by $0.15\text{--}0.40$ dec and fitted $\beta_{\mathrm{GG}}$ by $0.04\text{--}0.12$ (though `rmse_GG2_0.5` remains $0.004\text{--}0.021$).

4. **Controlled Cross-Correlation & High-Pressure Evidence:**
   - **Octanol structural isomers ($x$-methyl-3-heptanol, $x=2\text{--}6$, $T=182.5$ K):** ring-forming isomers show broad/weak dielectric loss (`2M3H`: $w_{1/2}=2.868, \beta_{\min}=0.249$; `4M3H`: $3.085, 0.355$), whereas chain-forming `5M3H` is Debye-dominated ($w_{1/2}=1.204, \beta_{\min}=0.749$); shear $G''$ overlays closely up to its $+0.4$ dec limit at $182.5$ K (Fig. 3).
   - **Monoalcohol Debye + `GG(2, beta)` decomposition:** `2-butanol` ($143\text{--}146$ K) and `2E1H` ($175\text{--}181$ K) give $f_{\mathrm{Debye}} = 0.980\text{--}0.984$, $\log_{10}(\omega_D/\omega_\alpha) = -2.73$ to $-2.57$, and fixing the residual $\alpha$-mode to `GG(2, 0.5)` fits the full spectrum to $\text{RMSE} = 0.0055\text{--}0.0102$ log$_{10}$. Note that `one_over_1_minus_f_Debye` ($50.6\text{--}61.3$) is a phenomenological mode-area ratio $1/(1-f_{\mathrm{Debye}})$, **not** the static Kirkwood factor $g_K$ (which is typically $\sim 2.5\text{--}3.5$ in monoalcohols because the Debye mode captures intramolecular/cross dipole projections beyond pure $g_K$); free residual $\beta_\alpha$ hits the lower bound $0.25$, confirming weak identifiability from dielectric spectra alone.
   - **High-pressure isochronal test (`JCP139_2013_HP`):** within every fixed-$\tau_\alpha$ isochrone, pressure **monotonically broadens `126HT` toward `GG(2, 0.5)`** ($\rho_S = -1.000$ in all 3 isochrones, $n=5, 6, 5$; overall $\rho_S = -0.768$, $P=99\text{--}399$ MPa; at $\log_{10}\nu_{\max}\approx 3.00$, $\beta_{\mathrm{GG}}: 0.693 \to 0.619$, $\text{RMSE}_{0.5}: 0.0310 \to 0.0200$) and **`Glycerol`** ($\rho_S = -1.000$ in both isochrones, $n=3, 5$; overall $\rho_S = -0.667$, $P=100\text{--}300$ MPa). **`5PPE`** stays nearly flat at $\log_{10}\nu_{\max} \approx 0.25$ ($\text{RMS} = 0.00247$ log$_{10}$, $\beta_{\mathrm{GG}} = 0.539\text{--}0.555$, $\rho_S = -1.000$) and $3.06$ ($0.551\text{--}0.583$, $\rho_S = -0.800$), though the $3.96$ isochrone spans $0.661\text{--}0.752$ ($\rho_S = -0.500$, $n=3$). `DEP` shows mixed signs (`+0.5, +1.0, -0.8, -0.5`; overall $\rho_S = +0.129$).

5. **Temperature / Relaxation-Time Windows (TTS Plateau vs. Crossover vs. Drift):**
   - **`DC704` dielectric:** flat TTS plateau at $\beta_{\mathrm{GG}} = 0.5295 \pm 0.0049$ (SD), slope $= -0.0011 \pm 0.0009$ dec$^{-1}$ (Durbin–Watson $\text{DW} = 1.68$, mild quad $p = 0.013$; $n=13$, $\text{RMSE}_{0.5} = 0.0038\text{--}0.0068$) across **$T = 215.4\text{--}233.6$ K ($\log_{10}\nu_{\max} \in [-1.15, +3.83]$, 4.98 decades)**, turning sharply upward above $\log_{10}\nu_{\max} \approx 4.0$ ($0.5757$ at $235.6$ K / $4.26$ dec; $0.6905$ at $237.6$ K / $4.65$ dec).
   - **`TPE` dielectric:** flat TTS plateau at $\beta_{\mathrm{GG}} \in [0.505, 0.556]$, slope $= +0.0024 \pm 0.0039$ dec$^{-1}$ ($\text{DW} = 1.83$, quad $p = 0.65$) across **$T = 254\text{--}274$ K ($\log_{10}\nu_{\max} \in [-1.44, +3.13]$, 4.57 decades)**.
   - **`5PPE` dielectric:** $\beta_{\mathrm{GG}} \in [0.625, 0.646]$ in `JCP123_2005` ($252\text{--}264$ K, $-0.71$ to $+2.33$ dec; $\text{DW}=1.11$); inter-setup comparison with `JCP139_2013_HP` ($255.6$ K, $0.7$ MPa) yields $\beta_{\mathrm{GG}} = 0.555$, quantifying a $\sim 0.07$ inter-cell systematic uncertainty.
   - **`Glycerol` dielectric:** **no flat $\beta=0.5$ plateau** down to $T = 192$ K ($\log_{10}\nu_{\max} = -1.87$); continuous upward drift (OLS slope $+0.0397 \pm 0.0023$ dec$^{-1}$, $\beta_{\mathrm{GG}} = 0.761 \to 1.032$ over $6.49$ decades), with strong serial autocorrelation and positive curvature ($\text{DW} = 0.845$, quadratic $p = 0.0040$; naive i.i.d. $t$-ratio overstates precision). Deduplicated **`Glycerol` shear $G''$** ($n=9$, $T=192\text{--}208$ K) shows crisp TTS collapse ($\text{RMS} = 0.00485$ log$_{10}$ vs. $0.0201$ before deduplicating the upstream `GlyWat` copies).
   - **`126HT` dielectric:** continuous upward drift (OLS slope $+0.0777 \pm 0.0020$ dec$^{-1}$, $\beta_{\mathrm{GG}} = 0.556 \to 0.941$ over $5.01$ decades; $\text{DW} = 0.659$, quadratic $p = 1.6 \times 10^{-4}$), approaching $0.50$ only near $T_g$ ($\log_{10}\nu_{\max} \lesssim 0$).

---

## 2. Prior Literature and Open-Source Audit

- **Opened and read:**
  - Böhmer, Pabst, Gabriel, Zeißler, Blochowicz, *J. Chem. Phys.* **162**, 120902 (2025), [`arXiv:2412.17014v1`](https://arxiv.org/abs/2412.17014): reviews generic $\nu^{-1/2}$ / GG($\alpha=2, \beta=0.5$) DDLS line shape, Kirkwood $g_K$ vs. $\beta$ relation, intramolecular modes, and high-$T$ diversity.
  - Simon, Barrat, Berthier, *Phys. Rev. X* **16**, 011035 (2026), [`arXiv:2506.21290v2`](https://arxiv.org/abs/2506.21290): flip-MC OTP-like molecular model down to $T_g$ finds approximate TTS in $C_2(t)$ with $\beta_K \approx 0.67$ (increasing to $\approx 0.8$ near onset) plus $T$-dependent excess wings.
  - Hecksher, Olsen, Dyre (2022), [`arXiv:2204.04499`](https://arxiv.org/abs/2204.04499) (abstract opened): fits dynamic shear compliance/modulus of DC704 and DC705 across $>5$ decades with additive $\alpha+\beta$ compliance and an $\omega^{-1/2}$ $\alpha$-process tail (beating HN, BEL, and CD).
- **Metadata/abstract only (paywalled; data not open):**
  - Bierwirth, Böhmer, Gainaru, *Phys. Rev. Lett.* **119**, 248001 (2017): generic primary mechanical fluidity $\mathrm{Re}[1/\eta^*(\nu)]$ response of nonpolymeric viscous liquids (analogous to Jonscher universal dielectric response).
  - Rössler & Becher, *J. Chem. Phys.* **163**, 054510 (2025), `doi:10.1063/5.0273910`: abstract reports $\beta_{\mathrm{CD}} = 0.39\text{--}0.80$, $\beta_K = 0.52\text{--}0.73$, with $3/8$ molecular glass formers deviating from the generic shape; data available on request only.
  - Dyre & Ediger, *Nature Reviews Physics* **8**, 383–396 (2026), `doi:10.1038/s42254-026-00940-x`: review restating universal relaxation functions among three unsolved problems in glass science.
- **Bot-gated repositories NOT accessed or bypassed:** TUdatalib (`tudatalib-1918`, Anubis PoW challenge) and Zenodo record `18223653` (HTTP 403 `/unblock`).
- **Open experimental data used (SHA-256 verified, downloaded via `fetch_data.py` from `https://glass.ruc.dk/data/data/`):** JCP 123, 234511 (2005); JCP 129, 184502 (2008); JCP 130, 154508 (2009); JCP 136, 081102 (2012); JCP 138, 12A543 (2013); JCP 139, 101101 (2013); JCP 141, 101104 (2014); JCP 146, 154504 (2017); JCP 154, 184508 (2021); JPCB 112, 16320 (2008); JNCS 357, 267 (2011); PCCP 20, 1716 (2018). Raw copyrighted `.dat`/`.txt` files are **not** copied into `submission/PC-003234/`.
- **Data-hygiene notes:** (a) 7 `GlyNeat_*5K.txt` files in `PCCP_20_1716_2018_data.zip` (165/170/175/180/185/195/205 K) have numerical bodies byte-identical to `GlyWat03/05/06` and are automatically dropped in `load_roskilde.py` (keeping the `GlyWat` labels); (b) 14 `Squalane bulk_K` files in `JCP146_2017` duplicating `JCP154_2021` are deduplicated; (c) `DC705` `JCP130_2009` `Real.dat` has uncalibrated bridge scale ($\sim 4\times 10^{10}$), so `T_times_deps` is guarded (`dv > 1e5 -> None`).

---

## 3. Methodology & Validation

1. **Exact kernels (`theory_analysis.py`):** `GG(alpha, beta)` grid vs. adaptive `scipy.integrate.quad` (max rel. err. $3.49 \times 10^{-13}$); `<tau/tau0> = 0.67597824` (8-digit exact match); `KWW(beta)` contour integral vs. exact Faddeeva `wofz` at $\beta_K = 0.5$ (max rel. err. $1.94 \times 10^{-15}$); exact `A_s = 0.671622` at true $\omega_s = 1.664516$ (grid-peak `0.670685`, numerical `0.670304` at $\omega/\omega_s = 10^6$); `CD` and `HN` closed forms.
2. **Independent experimental pipeline check:** our peak finder + 0.20-decade local-quadratic derivative vs. Nielsen et al. (2009) `1MinimumSlope` across **85 matched spectra**: median $\Delta\beta_{\min} = -0.000008$ (IQR $= 0.0009$), median $\Delta w_{1/2} = +0.0223$ dec (IQR $= 0.0579$).
3. **Model comparison & sensitivity:** 8 models fit in $\log_{10}(\chi''/\chi''_{\max})$ on $[-0.8, 1.5]$ (sensitivity: $[-0.8, 1.2]$, $[-0.8, 2.0]$, $[-1.0, 2.5]$); AIC/BIC with autocorrelation-safe $N_{\mathrm{eff}} = \max(6, 3\cdot\text{span}_{\mathrm{dec}})$ and $\sigma_{\mathrm{ref}} \in \{0.005, 0.015, 0.030\}$. At $\sigma = 0.015$: dielectric non-monoalcohols ($267$ spectra) favor `GG2_free` ($98$), `KWW_free` ($49$), `CD_free` ($35$), `GG2_0.5` ($27$); shear molecular $G''$ ($121$ spectra) favor `GG2_free` ($47$), `KWW_0.5` ($26$), `KWW_free` ($25$), `GG2_0.5` ($21$); at $\sigma = 0.005$, `HN_free` wins $147/267$ dielectric spectra.
4. **Limiting case & QC check:** physical sub-Debye filter $w_{1/2} \ge 1.10$ dec rejected exactly 2 noise-bump artifacts (`DC704` diel $210.0$ K, `Squalane` shear $158.0$ K) and zero genuine $\alpha$-peaks.
5. **Summary row outside raw-spectrum scope:** in Nielsen's `1MinimumSlope` table (not raw spectrum), the protic ionic liquid `DBAF` (dibutylammonium formate) at $T = 161.96$ K ($\log_{10}\nu_{\max} = 0.419$) has $\beta_{\min} = 0.6697$, $w_{1/2} = 1.2836$ dec — markedly steeper/narrower than `GG(2, 0.5)`.

---

## 4. Key Tables (Exact Numbers from `results/`)

### A. Estimator & Fit-Window Equivalence (`results/estimator_table.csv`, `results/theory_audit.json`)

| Model | $w_{1/2}$ [dec] | Asym. | $\beta_{\min}(1.5)$ | $\beta_{\min}(2.0)$ | $\beta_{\min}(3.0)$ | $\beta_{\min}(5.0)$ |
|---|---:|---:|---:|---:|---:|---:|
| `GG(2, 0.50)` | 1.9666 | 1.426 | 0.440 | 0.468 | 0.490 | 0.499 |
| `GG(2, 0.67)` | 1.7724 | 1.313 | 0.560 | 0.602 | 0.641 | 0.664 |
| `GG(1, 0.50)` | 2.1892 | 1.361 | 0.415 | 0.453 | 0.485 | 0.499 |
| `KWW(0.50)` | 2.1892 | 1.361 | 0.415 | 0.453 | 0.485 | 0.499 |
| `KWW(0.67)` | 1.6497 | 1.263 | 0.617 | 0.646 | 0.665 | 0.670 |
| `CD(0.50)` | 1.5868 | 1.433 | 0.491 | 0.497 | 0.500 | 0.500 |
| `CD(0.67)` | 1.3686 | 1.231 | 0.661 | 0.667 | 0.670 | 0.670 |

Cross-fits on $[-1.0, 2.0]$: `CD` $\to$ `GG(2, 0.5)`: $\beta_{\mathrm{CD}} = 0.3902$ ($\text{RMSE} = 0.0183$); `KWW` $\to$ `GG(2, 0.5)`: $\beta_K = 0.5446$ ($0.0072$); fixed `KWW(0.67)` $\to$ `GG(2, 0.5)`: $\text{RMSE} = 0.0668$; `GG(2)` $\to$ `KWW(0.67)`: $\beta_{\mathrm{GG}} = 0.7906$ ($0.0045$); `CD` $\to$ `KWW(0.67)`: $\beta_{\mathrm{CD}} = 0.5613$ ($0.0201$).

### B. Class-by-Class Subset Statistics (`results/analysis_summary.json`, window $[-0.8, 1.5]$)

| Subset | $n$ | Median $\beta_{\mathrm{GG}}$ [95% CI] | IQR | Med. $\text{RMSE}_{\mathrm{GG}(2,0.5)}$ | Med. $\text{RMSE}_{\mathrm{KWW}(0.67)}$ | Med. $\text{RMSE}_{\mathrm{GG,free}}$ | Compat. $\le 0.025$ (GG0.5 / KW67) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `diel_all` | 32 | 0.5988 [0.4447, 0.6915] | 0.3835 | 0.0328 | 0.0408 | 0.0070 | 10/32 vs 10/32 |
| `diel_no_monoalcohols` | 27 | 0.5729 [0.4418, 0.6505] | 0.3455 | 0.0291 | 0.0352 | 0.0058 | 10/27 vs 10/27 |
| `diel_apolar_weakly_polar_vdW` | 7 | 0.5301 [0.3678, 0.6289] | 0.1357 | 0.0210 | 0.0402 | 0.0045 | 4/7 vs 2/7 |
| `diel_polar_vdW` | 10 | 0.6389 [0.4950, 0.7836] | 0.1803 | 0.0277 | 0.0241 | 0.0079 | 3/10 vs 5/10 |
| `diel_H_bonded_polyol` | 6 | 0.6831 [0.2953, 1.0982] | 0.4512 | 0.0403 | 0.0375 | 0.0049 | 1/6 vs 3/6 |
| `shear_all` | 23 | 0.3526 [0.3134, 0.3920] | 0.0877 | 0.0309 | 0.0740 | 0.0040 | 8/23 vs 0/23 |
| `shear_molecular_no_mix_no_olig` | 16 | 0.3422 [0.3074, 0.4234] | 0.1175 | 0.0304 | 0.0745 | 0.0033 | 6/16 vs 0/16 |
| `shear_apolar_weakly_polar_vdW` | 6 | 0.4392 [0.2837, 0.5288] | 0.1269 | 0.0117 | 0.0564 | 0.0026 | 4/6 vs 0/6 |
| `shear_H_bonded_and_monoalc` | 8 | 0.3104 [0.2590, 0.3318] | 0.0366 | 0.0372 | 0.0806 | 0.0043 | 0/8 vs 0/8 |
| `bulk_K_all` | 4 | 0.3677 [0.2804, 0.4492] | 0.1198 | 0.0350 | 0.0730 | 0.0169 | 1/4 vs 0/4 |

Full tables (incl. `shear_G_vs_Jret.csv` and `shear_G_vs_Jret_summary.json` with `n=17` and pure `n=12` aggregates) are in `submission/PC-003234/results/`.

---

## 5. Figures

- `figures/fig1_theory_audit.png`: exact model curves, finite-window slope bias $\beta_{\min}(\Omega_{\max})$, and $(g_K, r)$ self+cross-correlation phase diagram.
- `figures/fig2_paired_diel_shear.png`: matched-$\tau_\alpha$ dielectric $\varepsilon''$ vs. shear modulus $G''$ across 12 paired molecular liquids.
- `figures/fig3_octanol_isomers.png`: $x$-methyl-3-heptanol ($x=2\text{--}6$, $182.5$ K) ring-to-chain dielectric evolution vs. shear modulus.
- `figures/fig4_landscape_and_tts.png`: full $(w_{1/2}, \beta_{\min})$ shape landscape across all liquids vs. exact theory loci and deduplicated temperature-window tracks.
- `figures/fig5_Jret_fluidity_highP_TTS.png`: Glycerol tri-representation ($\varepsilon''$, $G''$, $J''_{\mathrm{ret}}$), all 17 non-oligomer liquids comparing raw $\beta_\phi$ and retarded $\beta_{\phi,\mathrm{ret}}$ against $G''$ and $\varepsilon''$, high-$P$ isochronal broadening of `126HT` vs. `5PPE` (low-$\nu_{\max}$ flat), and `DC704` TTS plateau + crossover.

---

## 6. Weakest Step & Remaining Open Scope

1. **No raw DDLS/PCS spectra, aprotic ionic liquids, or inorganic network liquids ($\mathrm{SiO_2}, \mathrm{B_2O_3}, \mathrm{GeO_2}$):** TUdatalib (`tudatalib-1918`), Zenodo (`18223653`), and paywalled `10.1063/5.0273910` could not be accessed without bypassing bot gates or requesting data from authors. Universality claims are **strictly restricted** to the analyzed Roskilde molecular liquids and $(T, P)$ windows.
2. **Modulus-to-compliance subtraction & viscous-baseline sensitivity:** $J''_{\mathrm{ret}}$ is sensitive to $\pm 3\%$ error in $\eta_0$ when the left half-max is truncated, and only 7/12 pure liquids improve in $J''_{\mathrm{ret}}$ vs. $G''$ (Wilcoxon $p = 0.424$ pure, $p = 0.098$ incl. mixtures). Similarly, raw fluidity $\beta_\phi$ is biased up by $\sim +0.03\text{--}0.12$ due to the unsubtracted $1/\eta_0$ baseline; subtracting it gives $\beta_{\phi,\mathrm{ret}} = 0.413$ (pure) / $0.432$ (all 17).
3. **Cross-correlation ground truth:** directly measured static Kirkwood factors $g_K(T, P)$ are absent from the Roskilde archives.
4. **High-$T$ regime:** dielectric/piezo-shear data stop at $\nu_{\max} \lesssim 10^5$ Hz ($\tau_\alpha \gtrsim 10^{-6}$ s), capturing the onset of `DC704`'s departure above $10^4$ Hz but not the MHz–THz regime.
5. **Inter-setup uncertainty:** `5PPE` differs by $\Delta\beta_{\mathrm{GG}} \approx 0.07$ between `JCP123_2005` ($0.629$) and `JCP139_2013_HP` ($0.555$) at matched $T, \nu_{\max}$.

---

## 7. Reproduction Command

All scripts run on **1 CPU core** (`OMP/OPENBLAS/MKL/NUMBA_NUM_THREADS=1`) in **~7.5 minutes** total (fetching the 12 public Roskilde ZIPs into `.tmp/PC-003234/` with SHA-256 verification on first run):

```bash
bash submission/PC-003234/run_all.sh .tmp/PC-003234
```
