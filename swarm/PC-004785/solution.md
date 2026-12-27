# PC-004785: Intrinsic and Selection Effects in the Blazar Luminosity–Peak-Frequency Relation

## Executive Summary & Scoped Claim

Across the high-latitude Fermi-LAT 4LAC-DR3 blazar catalog ($N=3{,}407$ AGNs: $755$ FSRQs, $1{,}379$ BL Lacs, $1{,}208$ BCUs) cross-matched to two independent 15 GHz Doppler-factor catalogs (Homan et al. 2021 MOJAVE XIX VLBA core brightness temperatures, $N=349$; Liodakis et al. 2018 OVRO flux-variability monitoring, $N=522$; triple overlap $N=274$, $254$ FSRQ+BLL) and two beaming-independent power anchors (Keenan et al. 2021 300 MHz extended radio luminosity $L_{\rm ext}$, $N=567$; Paliya et al. 2021 spectroscopic accretion-disk luminosity $L_{\rm disk}$, $N=703$), we resolve what jet-frame dependence of synchrotron peak frequency ($\nu'_{\rm syn}$) and Compton dominance ($CD'$) on jet luminosity ($L'$) remains after controlling for Doppler measurement errors, external-Compton (EC) vs. synchrotron self-Compton (SSC) beaming exponents, viewing-angle spread, Fermi-LAT $\Gamma_\gamma$-dependent flux selection, and BL Lac redshift incompleteness:

1. **Two-mechanism refutation of the naive positive de-beamed blazar sequence** (Nieppola et al. 2008; Fan et al. 2017; Ou et al. 2026):
   - **Mechanism 1 (FSRQs — Random Measurement-Error Artifact):** Across $N=177$ MOJAVE×OVRO FSRQs, the two independent 15 GHz Doppler estimators barely correlate ($r=0.131$, $\mathrm{std}(\log\delta_{\rm MOJAVE}-\log\delta_{\rm OVRO})=0.515\text{ dex}$), decomposing into a narrow intrinsic spread $\sigma_d=0.141\text{ dex}$ versus random measurement noise $\sigma_{\eta_1}=\sigma_{\eta_2}=0.364\text{ dex}$ (**$86.9\%$ of $\log\hat{\delta}$ variance is noise**). By our exact errors-in-variables (EIV) identity, naive point-by-point de-beaming ($\log\hat{\nu}'=\log\nu-\log\hat{\delta}$, $\log\hat{L}'=\log L-p\log\hat{\delta}$) injects $+p\sigma_\eta^2\approx +0.53\text{ dex}^2$ of spurious positive covariance, flipping the flat observed FSRQ $L_{\rm syn}$–$\nu_{\rm syn}$ slope ($b=-0.097\pm0.121$) to $+1.776$ (MOJAVE) and $+2.026$ (OVRO), and $L_\gamma$–$\nu_{\rm syn}$ ($-0.328\pm0.157$) to $+1.689/+1.584$ ($p=4$) and $+2.777/+2.666$ (EC $p=6$). Removing independent Doppler noise via split-catalog instrumental-variable (IV) cross-de-beaming and hierarchical latent-$\delta$ MLE completely eliminates the positive flip: on the GOF-passing $L_\gamma$ and $L_{\rm IC}$ relations (where MOJAVE and OVRO correlate identically with $L_\gamma$, $r=+0.348$ vs. $+0.352$, $\chi^2_{\rm gof}=2.94, p=0.23$), $b_{\rm IV}(L'_\gamma\text{ on }\nu'_{\rm syn})=-0.526\ [-1.068,-0.190]$ ($p=4$; MLE $-0.392\ [-0.654,-0.168]$) and $-0.281\ [-1.005,+0.180]$ (EC $p=6$; MLE $-0.096\ [-0.442,+0.245]$). On $L_{\rm syn}$–$\nu_{\rm syn}$, the symmetrized IV midpoint is $-0.049\ [-0.522,+0.248]$ ($p_s=4$; MLE $+0.033\ [-0.211,+0.318]$) and $-0.172\ [-0.550,+0.070]$ ($p_s=3$), though MOJAVE's stronger radio-synchrotron correlation with $L_{\rm syn}$ ($r=+0.497$ vs. OVRO $r=+0.106$) splits the two IV branches ($b_{12}=-0.656$ vs. $b_{21}=+0.557$) and fails the equal-error MLE GOF ($p=1.3\times10^{-4}$). Any positive shared radio-to-$\gamma$ error correlation ($\rho_{\eta_1\eta_2}>0$) drives the FSRQ slope strictly more negative ($\rho=0.1\implies -0.461\ [-1.115,-0.063]$; $\rho=0.2\implies -0.967$).
   - **Mechanism 2 (BL Lacs — Systematic 15 GHz Radio-to-High-Energy Doppler Decoupling / HSP "Doppler Crisis"):** Across $N=77$ MOJAVE×OVRO BL Lacs, both 15 GHz radio catalogs correlate strongly ($r=0.594$, $\sigma_d=0.403\text{ dex}$) because *both* decline steeply with $\nu_{\rm syn}$ ($b=-0.302\pm0.045$ MOJAVE, $-0.288\pm0.052$ OVRO; median $\delta_{\rm MOJAVE}$ drops from $5.30$ in LSPs to $1.40$ in HSPs while $\theta_{\rm MOJAVE}$ jumps $3.0^\circ\to 34.0^\circ$). Consequently, even IV using 15 GHz $\delta_R$ yields an apparent positive slope $b_{\rm IV}=+0.782\ [+0.700,+0.867]$ ($p_s=4$). Two independent beaming-free tests refute this as a real jet-frame positive sequence: (i) against beaming-free $L_{\rm ext}$ ($N=132$) and $L_{\rm disk}$ ($N=216$), BL Lac $\nu_{\rm syn}$ is strongly **anti-correlated** ($b_{\nu,L_{\rm ext}}=-0.620\pm0.087$, $p=5.5\times10^{-11}$, persisting after de-beaming $\nu_{\rm syn}$ by MOJAVE [$-0.627\pm0.169$] or OVRO [$-0.717\pm0.128$], and $b_{\nu,L_{\rm disk}}=-0.826\pm0.126$, $p=4.0\times10^{-10}$); and (ii) applying 15 GHz $\delta_R$ to synchrotron/$\gamma$-ray luminosities forces $\log(L'_{\rm syn}/L_{\rm ext})$ to jump by $+3.20\text{ dex}$ ($1{,}590\times$, MOJAVE) / $+4.52\text{ dex}$ ($33{,}056\times$, OVRO; $p=5.4\times10^{-7}$) from LSP to HSP, pushing total one-sided jet radiative power $L_{\rm rad,tot}/P_{\rm kin}$ from $18.3\%$ ($-0.74\text{ dex}$, $N=35$, LSP) to **$247.9\%$ ($+0.39\text{ dex}$, $N=6$, HSP)** under $L_{\rm tot}/\delta^2$ — and from **$8.9\%$ ($-1.05\text{ dex}$, $N=24$, LSP)** to **$143.5\%$ ($+0.16\text{ dex}$, $N=6$, HSP)** under exact one-sided $\frac{4}{3}\frac{\Gamma^2}{\delta^4}(L_{\rm syn}+L_{\rm IC})/P_{\rm kin}$ ($17.8\%\to 287\%$ for a two-sided jet matching two-sided $P_{\rm kin}$) — violating energy conservation and requiring $\delta_{\rm syn/\gamma}/\delta_{R,15\,\mathrm{GHz}}\approx 3.7\text{–}4.8\times$ in HSPs.
2. **Surviving jet-frame $(\nu'_{\rm syn}, CD', L')$ relations** (jointly constrained by beaming-free anchors and smooth importance-weighted forward population synthesis on all high-latitude 4LAC-DR3 FSRQs and BL Lacs with exact Dermer 1995 EC transformation $CD_{\rm obs}=(\delta/\Gamma)^2 CD_{\rm com}$ and true persistent-source comoving volume $\mathrm{d}V_c/\mathrm{d}z \propto d_c^2/E(z)$):
   - **Synchrotron peak vs. jet-frame luminosity:** A negative intrinsic relation survives inside **both** classes, invariant to discrete-blob ($p_s=4$) vs. continuous-jet ($p_s=3$) beaming: $\beta_{\nu L}^{\rm FSRQ}=\mathrm{d}\log\nu'_{\rm syn}/\mathrm{d}\log L'_{\rm syn}=-0.476$ ($p_s=4$) / $-0.448$ ($p_s=3$) (profile-deviance minimum at $-0.70$, rejecting $\beta_{\nu L}=0$ by $\Delta G_{\rm FSRQ}=+286.8$), and $\beta_{\nu L}^{\rm BLL}=-0.638$ ($p_s=4$) / $-0.550$ ($p_s=3$) (profile minimum near $-0.70$, rejecting $\beta_{\nu L}=0$ by $\Delta G_{\rm BLL}=+64.3$, matching the beaming-free $L_{\rm ext}$ slope $-0.620\pm0.087$). Constrained positive-sequence models ($\beta_{\nu L}\ge +0.30$) are decisively rejected ($\Delta G_{\rm all}=+483.6$, $\Delta G_{\rm cls}=+493.8$) because relativistic beaming ($\delta^4$ vs. $\delta^1$) already tilts observed $(L_{\rm syn},\nu_{\rm syn})$ positively.
   - **Jet-frame Compton dominance:** In SSC-dominated BL Lacs ($CD'=CD_{\rm obs}$, Lorentz-invariant), $CD'$ increases positively with jet power ($b_{CD,L_{\rm ext}}=+0.130\pm0.026$, $p=1.3\times10^{-6}$; forward fit $\beta_{CD,L}^{\rm BLL}=+0.146$ [$p_s=4$] / $+0.153$ [$p_s=3$]) and decreases identically with $\nu_{\rm syn}^{\rm obs}$ in $z$-known ($-0.134\pm0.011$, $N=587$) and $z$-missing ($-0.133\pm0.014$, $N=383$) objects. In EC-dominated FSRQs, Part I beaming-free anchors show $CD_{\rm obs}$ rising with $L_{\rm ext}$ ($+0.153\pm0.035$) and $L_{\rm disk}$ ($+0.189\pm0.035$) while MOJAVE $\log\Gamma$ rises as $(+0.130\pm0.038)\log L_{\rm ext}$ ($p=7.8\times10^{-4}$) and $(+0.152\pm0.044)\log L_{\rm disk}$ ($p=7.7\times10^{-4}$), leaving AGN-frame $CD_{\rm AGN}=CD_{\rm obs}/\delta^2=u_{\rm ext}/u'_B$ flat vs. $L_{\rm ext}/L_{\rm disk}$ ($-0.097\pm0.100, p=0.33$; $-0.125\pm0.128, p=0.33$) while comoving $CD_{\rm com}=CD_{\rm obs}(\Gamma/\delta)^2=\Gamma^2 u_{\rm ext}/u'_B$ rises ($+0.195\pm0.122$). In Part II's exact comoving-$CD_{\rm com}$ forward fit (regressed against $L'_{\rm syn}$ with $\beta_{CD,\nu}^{\rm FSRQ}=0$), $\beta_{CD,\rm com}^{\rm FSRQ}=+0.547$ ($p_s=4$, $\kappa_\Gamma=+0.132$) / $+0.353$ ($p_s=3$, $\kappa_\Gamma=+0.103$), decomposing cleanly into a $\Gamma^2$-boosting contribution $2\kappa_\Gamma=+0.264$ ($48\%$, $p_s=4$) / $+0.206$ ($58\%$, $p_s=3$) plus a residual positive $CD_{\rm AGN}$ slope vs. $L'_{\rm syn}$ ($\beta_{CD,\rm AGN}=\beta_{CD,\rm com}-2\kappa_\Gamma=+0.283$ / $+0.147$), consistent with $L'_{\rm syn}\ne L_{\rm ext}/L_{\rm disk}$ (variations in $u'_B$ anti-correlate $L'_{\rm syn}$ with $u_{\rm ext}/u'_B$, and fixing $\beta_{CD,\nu}^{\rm FSRQ}=0$ absorbs cooling-driven $CD'$–$\nu'_{\rm syn}$ anti-correlation into $\beta_{CD,\rm com}$).
3. **Quantitative attribution of physical and observational effects needed to reproduce 4LAC-DR3** ($N_{\rm sim}=10^6$, slopes converged to $<0.01$ at $N_{\rm sim}=2\times10^6$ and verified against $5\times10^6$ unweighted rejection draws):
   - **Single-population selection-only (`M0`, Giommi-like)** fails catastrophically ($G_{\rm all}=4806.3$ vs. $1280.2$ for `M2_full_blob` and $1201.0$ for `M2_full_cont`; predicts flat/positive $L_{\rm syn}\text{–}\nu_{\rm syn}=+0.021$).
   - **Two-population FSRQ/BLL dichotomy (`M1`, flat intra-class)** captures **$85.1\%$** of the `M0`$\to$`M2_full_blob` global deviance drop ($\Delta G_{\rm all}=-3001.0$) and $67\text{–}72\%$ of the combined slopes, but fails inside both classes ($G_{\rm cls}=1655.7$ vs. $1062.9$ [`M2_full_blob`] / $994.8$ [`M2_full_cont`], $\Delta G_{\rm cls}=+592.8/+660.9$).
   - **Intra-class jet-frame cooling slopes (`M2`)** supply the remaining $\Delta G_{\rm all}=-525.1$ ($p_s=4$) / $-604.3$ ($p_s=3$) and $\Delta G_{\rm cls}=-592.8$ / $-660.9$.
   - **Four leave-one-out paired-CRN observational ablations of `M2_full_blob`** rank the required observational/beaming ingredients: viewing-angle beaming spread ($\Delta G_{\rm all}=+1679.3$, $\Delta G_{\rm cls}=+2708.7$; removing it *steepens* observed slopes dramatically because beaming dilutes the intrinsic anti-correlation), host-galaxy optical-dilution BL Lac redshift incompleteness ($\Delta G_{\rm all}=+315.8$, $\Delta G_{\rm BLL,2D}=+129.1$, $\Delta G_z=+6477$; reproducing all 5 completeness bins with $G_z=2.65$ and shifting `All Ls~nu` by $+0.086$), EC differential $(\delta/\Gamma)^2$ boosting in FSRQs ($\Delta G_{\rm all}=+271.1$, $\Delta G_{\rm cls}=+241.9$; removing it flips FSRQ $L_{\rm syn}$–$\nu_{\rm syn}$ to $+0.633$), and Fermi-LAT's $\Gamma_\gamma$-dependent flux limit (paired CRN $\Delta G_{\rm all}=+19.7$, $\Delta G_{\rm cls}=+9.8$; shifting `BLL Ls~nu` by $+0.030$).

---

## 1. Data Provenance, Units, and Sample Construction

All analyses run offline from the self-contained catalogs in [submission/PC-004785/data/](file://data/), assembled by [build_dataset.py](file://build_dataset.py) in flat $\Lambda$CDM cosmology ($H_0=70\text{ km s}^{-1}\text{ Mpc}^{-1}$, $\Omega_m=0.3$, $\Omega_\Lambda=0.7$, 64-point Gauss–Legendre $d_L(z)$ accurate to $<10^{-13}$ for $z<10$):

| Catalog | Official Provenance | Rows / 4LAC-DR3 Match ($<15''$) | Verified Units, Frames & Key Columns |
|---|---|---|---|
| **Fermi 4LAC-DR3** (high-lat, $|b|>10^\circ$) | NASA FSSC `table-4LAC-DR3-h.fits` (Ajello et al. 2022; column metadata verified vs. VizieR `J/ApJS/263/24`) | **3,407 AGNs**: 755 FSRQ (100% $z$, 696 $z$+syn, 616 $z$+syn+IC), 1,379 BLL (62.4% $z$, 693 $z$+syn, 587 $z$+syn+IC, 383 no-$z$ syn+IC), 1,208 BCU (11.1% $z$, 535 no-$z$ syn+IC), 42 RDG | `nu_syn`: observer-frame Hz (verified via exact `SED_class` cuts $10^{14},10^{15}\text{ Hz}$ and against Paliya+21 rest-frame `lognuSyn`); converted via $\nu_{\rm syn}^{\rm rest}=\nu_{\rm syn}(1+z)$. `HE_nuFnuPeak`: $\text{MeV cm}^{-2}\text{ s}^{-1}\times 1.602176634\times10^{-6}\to\text{erg cm}^{-2}\text{ s}^{-1}$. `nuFnu_syn`, `Energy_Flux100`: $\text{erg cm}^{-2}\text{ s}^{-1}$. $CD_{\rm obs}=(\nu F_\nu)_{\rm IC}/(\nu F_\nu)_{\rm syn}$ ($z$-independent). $L_\gamma=4\pi d_L^2 F_{0.1-100}(1+z)^{\Gamma_\gamma-2}$. |
| **Homan et al. (2021)** (MOJAVE XIX) | Harvard CfA VizieR `J/ApJ/923/67/mojave19` (`https://arxiv.org/abs/2109.04977`) | 447 jets; **349** matched (198 FSRQ, 123 BLL) | 15 GHz VLBA median core brightness temperature $\delta_{\rm MOJAVE}$, $\Gamma_{\rm MOJAVE}$, $\theta_{\rm MOJAVE}$, $\beta_{\rm app}$, censoring flag `l_delta` |
| **Liodakis et al. (2018)** (OVRO) | Harvard CfA VizieR `J/ApJ/866/137/table2` (*ApJ* 866, 137) | 878 blazars; **522** matched (380 FSRQ, 117 BLL) | 15 GHz OVRO variability Doppler factor $\delta_{\rm OVRO}$ with asymmetric uncertainties |
| **Triple 4LAC×MOJAVE×OVRO** | Intersection of above | **274** AGNs (**254** FSRQ+BLL: 177 FSRQ, 77 BLL; **244** with $z+\nu_{\rm syn}+L_{\rm syn}$: 173 FSRQ, 71 BLL; **233** with $CD$: 166 FSRQ, 67 BLL) | Two independent 15 GHz $\delta$ estimators per object (uncensored MOJAVE: 234 FSRQ+BLL; $5''$ match: identical 254/244) |
| **Paliya et al. (2021)** | Harvard CfA VizieR `J/ApJS/253/46/blazars` (*ApJS* 253, 46) | 1,030 blazars; **703** matched (394 FSRQ, 278 BLL) | Spectroscopic $\log M_{\rm BH}$, beaming-free $\log L_{\rm disk}$, rest-frame `lognuSyn`, `CD` |
| **Keenan et al. (2021)** (TEX) | Harvard CfA VizieR `J/MNRAS/505/4726/table6,7` (`https://arxiv.org/abs/2007.12661`) | 1,045 TEX jets; **567** matched (322 FSRQ, 184 BLL, 14 RDG) | Beaming-free 300 MHz extended lobe luminosity $\log L_{\rm ext}$; kinetic power $\log P_{\rm kin}=0.64(\log L_{\rm ext}-40)+43.54$ (Keenan+21 adopting Cavagnolo+10) |
| **Fan et al. (2017)** | Harvard CfA VizieR `J/ApJ/835/L38/blazars` (`https://arxiv.org/abs/1702.05692`) | **86** blazars ([fan17_benchmark.csv](file://data/fan17_benchmark.csv)) | Direct benchmark sample for reproducing naive de-beaming |

**Observed 4LAC-DR3 baseline slopes (high-latitude FSRQ + BLL):**
- Combined ($z$+syn, $N=1{,}389$): $L_{\rm syn}\text{ on }\nu_{\rm syn}^{\rm rest} = -0.317\pm0.017$ ($r=-0.445$), $L_\gamma\text{ on }\nu_{\rm syn}^{\rm rest} = -0.525\pm0.020$ ($r=-0.568$), $CD_{\rm obs}\text{ on }\nu_{\rm syn}^{\rm obs} = -0.205\pm0.007$ ($N=1{,}586$, $r=-0.575$).
- FSRQs ($N=696$): $L_{\rm syn}\text{ on }\nu_{\rm syn}^{\rm rest} = -0.364\pm0.048$ ($r=-0.275$), $L_\gamma\text{ on }\nu_{\rm syn}^{\rm rest} = -0.520\pm0.066$ ($r=-0.285$), $CD_{\rm obs}\text{ on }\nu_{\rm syn}^{\rm obs} = -0.178\pm0.038$ ($N=616$, $r=-0.186$).
- BL Lacs ($N=693$): $L_{\rm syn}\text{ on }\nu_{\rm syn}^{\rm rest} = -0.032\pm0.026$ ($r=-0.047$, nearly flat), $L_\gamma\text{ on }\nu_{\rm syn}^{\rm rest} = -0.182\pm0.028$ ($r=-0.242$), $CD_{\rm obs}\text{ on }\nu_{\rm syn}^{\rm obs} = -0.137\pm0.008$ ($N=970$, $r=-0.467$; identical for $z$-known $-0.134\pm0.011$ [$N=587$] and $z$-missing $-0.133\pm0.014$ [$N=383$]).

---

## 2. Part I — Analytical Errors-in-Variables Theorem, Split-Catalog IV/MLE, HSP Energetics, and Beaming-Free Anchors

Implemented in [part1_eiv_analysis.py](file://part1_eiv_analysis.py) (outputs in [part1_results.json](file://part1_results.json)).

### 2.1 Exact Analytical EIV Theorem for Relativistic De-Beaming

Let $x' = \log_{10}\nu'_{\rm syn}$, $y' = \log_{10} L'$ (or $\log_{10} CD'$), and $d = \log_{10}\delta_{\rm true}$ denote true jet-frame quantities and true beaming factor of the high-energy emitting region. Relativistic beaming transforms observed rest-frame quantities as $x = x' + p_x d$ ($p_x=1$ for synchrotron peak frequency) and $y = y' + p_y d$ (where $p_y=3+\alpha=4$ at the peak for a moving blob, $p_y=2+\alpha=3$ for a continuous jet, $p_y=4+2\alpha_{\rm IC}=6$ for EC peak luminosity, and $p_y=\Delta p = +2$ for EC Compton dominance vs. $0$ for SSC).

Suppose a Doppler estimator obeys $\hat{d} = d + \eta$, where $\eta$ combines random measurement noise ($\mathrm{Var}(\eta)=\sigma_\eta^2$) and any systematic physical mismatch between the radio-measured $\delta_R$ and the high-energy $\delta_{\rm syn/\gamma}$ ($c_{\eta x'} = \mathrm{Cov}(\eta, x')$, $c_{\eta y'} = \mathrm{Cov}(\eta, y')$). Point-by-point naive de-beaming ($\hat{x}' = x - p_x\hat{d} = x' - p_x\eta$, $\hat{y}' = y - p_y\hat{d} = y' - p_y\eta$) yields the exact moments:

$$\mathrm{Var}(\hat{x}') = \sigma_{x'}^2 + p_x^2\sigma_\eta^2 - 2 p_x c_{\eta x'}, \qquad \mathrm{Cov}(\hat{x}', \hat{y}') = \mathrm{Cov}(x', y') + p_x p_y \sigma_\eta^2 - p_y c_{\eta x'} - p_x c_{\eta y'}.$$

For pure random noise ($c_{\eta x'} = c_{\eta y'} = 0$, $p_x=1$, $p_y=p$), the naive OLS slope of $\hat{y}'$ on $\hat{x}'$ is an exact convex combination of the true intrinsic slope $\beta_{\rm int} = \mathrm{Cov}(x',y')/\sigma_{x'}^2$ and $+p$:

$$\hat{\beta}_{\rm naive} = (1-\lambda)\beta_{\rm int} + \lambda p, \qquad \lambda \equiv \frac{\sigma_\eta^2}{\sigma_{x'}^2 + \sigma_\eta^2}.$$

Thus naive de-beaming **flips any negative intrinsic slope $\beta_{\rm int} < 0$ to positive** whenever the Doppler error exceeds the exact sign-flip threshold:

$$\sigma_{\eta,\rm crit} = \sigma_{x'}\sqrt{\frac{-\beta_{\rm int}}{p}}.$$

For FSRQs ($\sigma_{x'}\approx 0.38\text{ dex}$, $p=4$, $\beta_{\rm int}=-0.5$), $\sigma_{\eta,\rm crit}=0.134\text{ dex}$ — nearly $3\times$ smaller than the actual single-catalog error $\sigma_\eta = 0.364\text{ dex}$!

**Split-catalog Instrumental Variable (IV) & Hierarchical Latent-$\delta$ MLE:** With two independent Doppler estimators $\hat{d}_1 = d + \eta_1$ (MOJAVE) and $\hat{d}_2 = d + \eta_2$ (OVRO) having $\mathrm{Cov}(\eta_1, \eta_2) = \sigma_{\rm phys}^2$ (zero under independent measurement noise, or parameterized via $\rho_{\eta_1\eta_2} = \sigma_{\rm phys}^2 / (\sigma_{\eta_1}\sigma_{\eta_2})$ for shared radio-to-$\gamma$ physical scatter), the cross-de-beamed estimators $\hat{x}'_k = x - p_x\hat{d}_k$, $\hat{y}'_k = y - p_y\hat{d}_k$ satisfy:

$$\mathrm{Cov}(\hat{x}'_1, \hat{y}'_2) = \mathrm{Cov}(x', y') + p_x p_y \sigma_{\rm phys}^2 - p_y c_{\eta_2 x'} - p_x c_{\eta_1 y'}, \qquad \mathrm{Cov}(\hat{x}'_1, \hat{x}'_2) = \sigma_{x'}^2 + p_x^2\sigma_{\rm phys}^2 - p_x(c_{\eta_1 x'} + c_{\eta_2 x'}).$$

At $\sigma_{\rm phys}=0$ and $c_{\eta x'}=c_{\eta y'}=0$, both split-catalog branches $b_{12}=\mathrm{Cov}(\hat{x}'_1,\hat{y}'_2)/\mathrm{Cov}(\hat{x}'_1,\hat{x}'_2)$, $b_{21}=\mathrm{Cov}(\hat{x}'_2,\hat{y}'_1)/\mathrm{Cov}(\hat{x}'_1,\hat{x}'_2)$ and their symmetrized average $b_{\rm IV} = \frac{1}{2}(b_{12}+b_{21})$ are **asymptotically unbiased** for $\beta_{\rm int}$. We corroborate IV via full 4D Gaussian latent-variable MLE on $(x, y, \hat{d}_1, \hat{d}_2)$ enforcing strict positive-definiteness of $\Sigma_{\rm latent}(x', y', d)$ (**8** free covariance parameters — 6 in the Cholesky factor of $\Sigma_{\rm latent}$ plus $\sigma_{\eta_1}, \sigma_{\eta_2}$ — against 10 observed covariance moments, yielding a direct **$\mathrm{df}=2$** goodness-of-fit test $\chi^2_{\rm gof}$ against unequal error correlations $c_{\eta_k y'} \ne 0$, with bootstrap CIs). Critically, if *both* 15 GHz radio estimators systematically underestimate $\delta_{\rm syn/\gamma}$ at high $\nu'_{\rm syn}$ ($c_{\eta x'} < 0$), then $-p_y c_{\eta x'} > 0$ still biases $b_{\rm IV}$ positively — a testable signature checked in Section 2.4.

### 2.2 Limiting Case 1 & Synthetic Ground-Truth Recovery

1. **Fan et al. (2017) Benchmark ($N=86$, [fan17_benchmark.csv](file://data/fan17_benchmark.csv)):**
   - Observed slopes reproduce Fan et al. (2017, Table 2) to three decimal places: $L_p^{\rm ob}\text{ on }\nu_p^{\rm ob} = -0.301\pm0.122$ ($r=-0.259$, $p=0.0159$; Fan+17: $-0.300\pm0.122$, $r=-0.259$, $p=1.6\%$) and $L_\gamma^{\rm ob}\text{ on }\nu_p^{\rm ob} = -0.580\pm0.166$ ($r=-0.356$, $p=7.75\times10^{-4}$; Fan+17: $-0.580\pm0.166$, $r=-0.356$, $p=7.73\times10^{-4}$).
   - Naive point-by-point de-beaming reproduces the exact positive sign-flip: fixed-$p$ gives $+0.504\pm0.091$ ($p=3$) and $+0.804\pm0.111$ ($p=4$) for $L_p$, and $+0.260\pm0.115$ ($p=3$) / $+0.561\pm0.130$ ($p=4$) for $L_\gamma$ (Fan+17 Table 2 reports $+0.451/+0.720$ for $L_p$ via re-fitted parabolic SEDs and $+0.666/+0.935$ for $L_\gamma$ using source-by-source $p+1=3+\alpha_\gamma, 4+\alpha_\gamma$ with $\langle\alpha_\gamma\rangle>1$).
2. **Synthetic Mock Recovery ($N=250$, 400 trials [50 trials for MLE], $\sigma_{x'}=0.85$, $\sigma_d=0.28$, $\sigma_{\eta_1}=0.37$, $\sigma_{\eta_2}=0.35$, $p=4$):**

| True $b_{\rm true}$ | Analytic Naive Bias Eq. | Simulated Naive Mean $\pm$ SD | Split-Catalog IV Mean $\pm$ SD | Latent MLE Mean $\pm$ SD |
|---|---|---|---|---|
| **$-0.300$** | $+0.385$ | $+0.374 \pm 0.114$ | **$-0.312 \pm 0.113$** | **$-0.304 \pm 0.115$** |
| **$+0.000$** | $+0.637$ | $+0.636 \pm 0.104$ | **$-0.007 \pm 0.104$** | **$-0.008 \pm 0.100$** |
| **$+0.200$** | $+0.805$ | $+0.809 \pm 0.101$ | **$+0.203 \pm 0.104$** | **$+0.201 \pm 0.107$** |

Simulated naive slopes match the exact analytic bias formula to $\le 0.011$, while IV and MLE recover every ground-truth slope unbiasedly to $\le 0.012$.

### 2.3 Empirical MOJAVE vs. OVRO Doppler Error Decomposition & Main IV/MLE Results

| Sample | $N$ | $r(\log\delta_{\rm MOJ}, \log\delta_{\rm OVR})$ | $\mathrm{std}(\Delta\log\delta)$ | $\sigma_d$ (dex) | $\sigma_{\eta,\rm MOJ}$ (dex) | $\sigma_{\eta,\rm OVR}$ (dex) | Noise Var. Frac. (MOJ / OVR) |
|---|---|---|---|---|---|---|---|
| All FSRQ+BLL ($<15''$ & $<5''$) | 254 | $0.423$ | $0.504$ | $0.305$ | $0.375$ | $0.336$ | $60.3\%$ / $55.0\%$ |
| All Uncensored MOJAVE | 234 | $0.427$ | $0.501$ | $0.306$ | $0.359$ | $0.349$ | $58.0\%$ / $56.6\%$ |
| **FSRQ (all)** | **177** | **$0.131$** | **$0.515$** | **$0.141$** | **$0.364$** | **$0.364$** | **$86.9\%$ / $87.0\%$** |
| FSRQ (uncensored MOJAVE) | 174 | $0.132$ | $0.518$ | $0.143$ | $0.366$ | $0.367$ | $86.8\%$ / $86.8\%$ |
| **BL Lac (all)** | **77** | **$0.594$** | **$0.472$** | **$0.403$** | **$0.356$** | **$0.310$** | **$43.8\%$ / $37.2\%$** |
| BL Lac (uncensored MOJAVE) | 60 | $0.670$ | $0.445$ | $0.449$ | $0.308$ | $0.322$ | $32.0\%$ / $34.0\%$ |

**Split-Catalog IV ($N_{\rm boot}=4{,}000$) and Latent-$\delta$ MLE Slopes ($y$ regressed on $x=\log\nu'_{\rm syn}$; 68% CI in brackets, $\mathrm{df}=2$ GOF $\chi^2_{\rm gof}$ and $p_{\rm gof}$ reported explicitly):**

| Relation & Beaming $(p_x, p_y)$ | Class | $N$ | Observed $b_{\rm obs}$ ($r$) | Naive MOJ / OVR | IV Branches ($b_{12}$ / $b_{21}$) | Symm. IV $b_{\rm IV}$ [16%, 84%] | Latent MLE ($\sigma_{\rm phys}=0$) | MLE $\chi^2_{\rm gof}$ ($p_{\rm gof}$, df=2) |
|---|---|---|---|---|---|---|---|---|
| $L_{\rm syn}$ vs. $\nu_{\rm syn}$ (blob $p_s=4$) | **FSRQ** | 173 | $-0.097\pm0.121$ ($-0.060$) | $+1.776$ / $+2.026$ | $-0.656$ / $+0.557$ | **$-0.049$ [$-0.522,+0.248$]** | $+0.033$ [$-0.211,+0.318$] | $17.86$ ($1.3\times10^{-4}$)$^*$ |
| $L_{\rm syn}$ vs. $\nu_{\rm syn}$ (cont $p_s=3$) | **FSRQ** | 173 | $-0.097\pm0.121$ ($-0.060$) | $+1.232$ / $+1.485$ | $-0.701$ / $+0.358$ | **$-0.172$ [$-0.550,+0.070$]** | $-0.113$ [$-0.302,+0.143$] | $17.86$ ($1.3\times10^{-4}$)$^*$ |
| **$L_\gamma$ vs. $\nu_{\rm syn}$ (blob $p=4$)** | **FSRQ** | 173 | $-0.328\pm0.157$ ($-0.145$) | $+1.689$ / $+1.584$ | **$-0.837$ / $-0.214$** | **$-0.526$ [$-1.068,-0.190$]** | **$-0.392$ [$-0.654,-0.168$]** | **$2.94$ ($0.230$, PASS)** |
| **$L_\gamma$ vs. $\nu_{\rm syn}$ (EC $p=6$)** | **FSRQ** | 173 | $-0.328\pm0.157$ ($-0.145$) | $+2.777$ / $+2.666$ | $-0.747$ / $+0.185$ | **$-0.281$ [$-1.005,+0.180$]** | **$-0.096$ [$-0.442,+0.245$]** | **$2.94$ ($0.230$, PASS)** |
| **$L_{\rm IC}$ vs. $\nu_{\rm syn}$ (EC $p=6$)** | **FSRQ** | 166 | $-0.253\pm0.148$ ($-0.117$) | $+2.877$ / $+2.630$ | $-0.671$ / $+0.295$ | **$-0.188$ [$-0.900,+0.278$]** | **$-0.074$ [$-0.508,+0.293$]** | **$2.86$ ($0.239$, PASS)** |
| $CD$ vs. $\nu_{\rm syn}$ (EC $\Delta p=2$) | **FSRQ** | 166 | $-0.195\pm0.091$ ($-0.144$) | $+1.062$ / $+0.645$ | $-0.004$ / $-0.294$ | **$-0.149$ [$-0.422,+0.038$]** | $-0.197$ [$-0.455,-0.007$] | $29.03$ ($5\times10^{-7}$)$^*$ |
| $CD$ vs. $\nu_{\rm syn}$ (invar $\Delta p=0$) | **FSRQ** | 166 | $-0.195\pm0.091$ ($-0.144$) | $-0.033$ / $-0.400$ | $-0.070$ / $-0.678$ | **$-0.374$ [$-0.506,-0.268$]** | $-0.433$ [$-0.594,-0.335$] | $29.03$ ($5\times10^{-7}$)$^*$ |
| $L_{\rm syn}$ vs. $\nu_{\rm syn}$ (blob $p_s=4$) | **BLL** | 71 | $-0.274\pm0.116$ ($-0.267$) | $+1.025$ / $+0.922$ | $+0.763$ / $+0.801$ | $+0.782$ [$+0.700,+0.867$]$^\dagger$ | $+0.778$ [$+0.690,+0.852$]$^\dagger$ | $2.67$ ($0.263$, PASS) |
| $L_{\rm syn}$ vs. $\nu_{\rm syn}$ (cont $p_s=3$) | **BLL** | 71 | $-0.274\pm0.116$ ($-0.267$) | $+0.698$ / $+0.608$ | $+0.486$ / $+0.525$ | $+0.505$ [$+0.431,+0.576$]$^\dagger$ | $+0.500$ [$+0.421,+0.554$]$^\dagger$ | $2.67$ ($0.263$, PASS) |
| $L_\gamma$ vs. $\nu_{\rm syn}$ (SSC $p=4$) | **BLL** | 71 | $-0.292\pm0.127$ ($-0.265$) | $+1.000$ / $+0.890$ | $+0.733$ / $+0.771$ | $+0.752$ [$+0.668,+0.839$]$^\dagger$ | $+0.747$ [$+0.652,+0.815$]$^\dagger$ | $3.02$ ($0.221$, PASS) |
| $CD$ vs. $\nu_{\rm syn}$ (SSC $\Delta p=0$) | **BLL** | 67 | $-0.022\pm0.046$ ($-0.056$) | $-0.024$ / $-0.029$ | $-0.026$ / $-0.030$ | $-0.028$ [$-0.057,+0.001$] | $-0.028$ [$-0.055,-0.004$] | $0.35$ ($0.838$, PASS) |

$^*$ **Diagnostic of FSRQ $L_{\rm syn}$ IV asymmetry & GOF:** In FSRQs ($N=173$), MOJAVE 15 GHz core brightness temperature $\delta_1$ correlates much more strongly with $L_{\rm syn}$ ($r=+0.497, p=3.4\times10^{-12}$) than OVRO variability $\delta_2$ ($r=+0.106, p=0.17$), violating $\mathrm{Cov}(\eta_1, y')=0$ for synchrotron luminosity (splitting $b_{12}=-0.656$ vs. $b_{21}=+0.557$ and rejecting the equal-error MLE on $L_{\rm syn}$ and $CD$). By contrast, on **$L_\gamma$ and $L_{\rm IC}$** — the exact observables of Fan+2017 and Ou+2026 — MOJAVE and OVRO correlate identically with $L_\gamma$ ($r=+0.348$ vs. $+0.352$), the equal-error latent-$\delta$ model **passes GOF cleanly** ($\chi^2_{\rm gof}=2.94, p=0.230$ and $2.86, p=0.239$), and **both** IV and MLE decisively eliminate the naive positive flip.
$^\dagger$ Apparent positive BL Lac IV/MLE slope using 15 GHz $\delta_R$ is driven by Mechanism 2 (HSP radio deceleration / Doppler crisis, proven in Section 2.4).

**Robustness & Convergence of Part I IV ($L_{\rm syn}$ vs. $\nu_{\rm syn}$, $p_s=4$):**
- **Uncensored MOJAVE only:** FSRQ ($N=170$): $b_{\rm IV}=-0.057\ [-0.510,+0.260]$; BLL ($N=58$): $+0.819\ [+0.732,+0.905]$. Strict $<5''$ match: identical sample ($N=173, 71$) and slopes.
- **Residual shared error correlation $\rho_{\eta_1\eta_2} \in \{0.0, 0.1, 0.2, 0.3\}$:**
  - FSRQ: $\rho=0.0 \implies -0.049\ [-0.513,+0.257]$; $\rho=0.1$ ($\sigma_{\rm phys}=0.115\text{ dex}$) $\implies \mathbf{-0.461\ [-1.115,-0.063]}$; $\rho=0.2$ ($\sigma_{\rm phys}=0.163\text{ dex}$) $\implies \mathbf{-0.967\ [-1.956,-0.420]}$; $\rho=0.3$ ($\sigma_{\rm phys}=0.199\text{ dex}$) $\implies \mathbf{-1.601\ [-3.149,-0.851]}$.
  - BLL: $\rho=0.0 \implies +0.782$; $\rho=0.1 \implies +0.761$; $\rho=0.2 \implies +0.740$; $\rho=0.3 \implies +0.718$.
- **Bootstrap convergence ($N_{\rm boot}=500\to 2{,}000\to 4{,}000\to 16{,}000$, $4\times$ beyond relied-on $4{,}000$):**
  - FSRQ SE / 68% CI: $500 \to 0.4007\ [-0.5006,+0.2578]$; $2{,}000 \to 0.4124\ [-0.4957,+0.2458]$; $4{,}000 \to 0.4217\ [-0.5045,+0.2590]$; $16{,}000 \to 0.4239\ [-0.4996,+0.2589]$ (converged to $\le 0.005$).
  - BLL SE / 68% CI: $500 \to 0.0793\ [+0.7058,+0.8635]$; $2{,}000 \to 0.0824\ [+0.7038,+0.8654]$; $4{,}000 \to 0.0837\ [+0.7025,+0.8636]$; $16{,}000 \to 0.0811\ [+0.7023,+0.8599]$ (converged to $\le 0.004$).

### 2.4 Mechanism 2: HSP BL Lac 15 GHz Radio-to-High-Energy Doppler Decoupling

Across BL Lacs with 4LAC-DR3 SED classes, both MOJAVE and OVRO 15 GHz Doppler factors decline steeply with $\log\nu_{\rm syn}^{\rm rest}$ ($b_{\log\delta_1,\nu}=-0.302\pm0.045$, $N=87$, $p=2.6\times10^{-9}$; $b_{\log\delta_2,\nu}=-0.288\pm0.052$, $N=98$, $p=2.5\times10^{-7}$; $b_{\log\Gamma_1,\nu}=-0.298\pm0.048$, $N=55$, $p=1.0\times10^{-7}$, confirming Homan et al. 2021). Simultaneously, beaming-free extended power $\log L_{\rm ext}$ declines steeply ($b=-0.456\pm0.064$, $N=132$, $p=5.5\times10^{-11}$). Treating 15 GHz $\delta_R$ as the synchrotron/$\gamma$-ray Doppler factor produces an unphysical energetics catastrophe in HSPs (every column computed and saved in [part1_results.json](file://part1_results.json)):

| BL Lac Class | Med $\log\nu_{\rm syn}^{\rm rest}$ | Med $\log L_{\rm ext}$ | Med $\log P_{\rm kin}$ | Med $\delta_{\rm MOJ}$ / $\delta_{\rm OVR}$ | Med $\Gamma_{\rm MOJ}$ / $\theta_{\rm MOJ}$ | Med $\log(L'_{\rm syn}/L_{\rm ext})$ (MOJ / OVR) | Med $\log(L_{\rm rad,syn}/P_{\rm kin})$ ($L/\delta^2$) | Med $\log(L_{\rm rad,tot}/P_{\rm kin})$ ($L/\delta^2$) | Med $\log(\frac{4}{3}\frac{\Gamma^2}{\delta^4}L_{\rm tot}/P_{\rm kin})$ (one-sided) |
|---|---|---|---|---|---|---|---|---|---|
| **LSP** | $13.57$ | $41.72$ ($N=97$) | $44.64$ | $5.30$ / $10.60$ | $11.8$ / $3.0^\circ$ | $-0.22$ ($N=36$) / $-0.46$ ($N=37$) | $-1.02$ ($9.6\%$) | **$-0.74$ ($18.3\%$, $N=35$)** | **$-1.05$ ($8.9\%$, $N=24$)** |
| **ISP** | $14.61$ | $40.98$ ($N=42$) | $44.16$ | $4.80$ / $9.07$ | $5.2$ / $8.6^\circ$ | $+0.84$ ($N=8$) / $+0.81$ ($N=8$) | $-0.62$ ($24.0\%$) | $-0.29$ ($51.8\%$, $N=8$) | $+0.24$ ($172.2\%$, $N=6$) |
| **HSP** | $16.06$ | $40.42$ ($N=38$) | $43.81$ | **$1.40$** / **$2.03$** | **$1.79$** / **$34.0^\circ$** | **$+2.98$ ($N=7$) / $+4.06$ ($N=6$)** | **$+0.34$ ($220.0\%$)** | **$+0.39$ ($247.9\%$, $N=6$)** | **$+0.16$ ($143.5\%$, $N=6$)** |

*(Note: For a two-sided jet matching the two-sided lobe kinetic power $P_{\rm kin}$, the exact radiative-to-kinetic efficiency is $2\times$ larger: $17.8\%$ in LSPs $\to 287.0\%$ in HSPs.)* Regressed continuously against $\log\nu_{\rm syn}^{\rm rest}$, $\log(L'_{\rm syn}/L_{\rm ext})$ rises with slope $+1.580\pm0.274$ ($N=51$, $r=+0.636$, $p=5.4\times10^{-7}$, MOJAVE) and $+1.678\pm0.357$ ($p=2.1\times10^{-5}$, OVRO), while $\log(L_{\rm rad,tot}/P_{\rm kin})$ rises with slope $+0.715\pm0.151$ ($N=49$, $p=2.1\times10^{-5}$). Restoring uniform radiative efficiency across LSP$\to$HSP requires $\delta_{\rm syn/\gamma}/\delta_{R,15\,\mathrm{GHz}} = \mathbf{4.78\times}$ (synchrotron) / $\mathbf{3.68\times}$ (total syn+IC) in HSPs — matching the spine-sheath / decelerating-jet "Doppler crisis" ($\delta_{\rm high\text{-}E}\sim 5\text{–}15$ vs. parsec-scale 15 GHz $\delta_R\sim 1.4\text{–}2.0$), creating $c_{\eta x'}<0$ in the EIV formula and explaining the spurious $+0.78$ BL Lac IV slope.

### 2.5 Beaming-Free Anchors ($L_{\rm ext}, L_{\rm disk}$), Jet-Frame $CD'$, and Redshift-Imputation Robustness

| Class | Relation (Regression of $y$ on $x$) | $N$ | Slope $\pm$ SE | Pearson $r$ | $p$-value | Physical Interpretation |
|---|---|---|---|---|---|---|
| **BLL** | $\log\nu_{\rm syn}^{\rm rest}$ on $\log L_{\rm ext}$ | 132 | **$-0.620 \pm 0.087$** | $-0.532$ | $5.5\times10^{-11}$ | Strong negative intrinsic sequence (beaming-free) |
| **BLL** | $\log(\nu_{\rm syn}^{\rm rest}/\delta_{\rm MOJ})$ on $\log L_{\rm ext}$ | 51 | **$-0.627 \pm 0.169$** | $-0.468$ | $5.3\times10^{-4}$ | Survives $\nu_{\rm syn}$ de-beaming cleanly |
| **BLL** | $\log(\nu_{\rm syn}^{\rm rest}/\delta_{\rm OVR})$ on $\log L_{\rm ext}$ | 51 | **$-0.717 \pm 0.128$** | $-0.624$ | $9.9\times10^{-7}$ | Survives $\nu_{\rm syn}$ de-beaming cleanly |
| **BLL** | $\log\nu_{\rm syn}^{\rm rest}$ on $\log L_{\rm disk}$ | 216 | **$-0.826 \pm 0.126$** | $-0.409$ | $4.0\times10^{-10}$ | Confirmed by independent spectroscopic anchor |
| **BLL** | $\log CD_{\rm obs}$ ($=CD'$, SSC) on $\log L_{\rm ext}$ | 159 | **$+0.130 \pm 0.026$** | $+0.372$ | $1.3\times10^{-6}$ | Positive jet-frame $CD'$–jet-power scaling |
| **BLL** | $\log CD_{\rm obs}$ ($=CD'$, SSC) on $\log L_{\rm disk}$ | 172 | **$+0.228 \pm 0.041$** | $+0.392$ | $1.1\times10^{-7}$ | Positive jet-frame $CD'$–accretion-power scaling |
| **FSRQ** | $\log\nu_{\rm syn}^{\rm rest}$ on $\log L_{\rm ext}$ | 306 | **$-0.064 \pm 0.031$** | $-0.118$ | $0.040$ | Weakly negative / nearly flat (narrow FSRQ $\nu$ range) |
| **FSRQ** | $\log(\nu_{\rm syn}^{\rm rest}/\delta_{\rm MOJ})$ on $\log L_{\rm ext}$ | 144 | **$-0.216 \pm 0.055$** | $-0.310$ | $1.5\times10^{-4}$ | Stronger when $\nu_{\rm syn}$ is de-beamed ($\mathrm{d}\log\nu'/\mathrm{d}\log P_{\rm kin}\approx -0.34$) |
| **FSRQ** | $\log\nu_{\rm syn}^{\rm rest}$ on $\log L_{\rm disk}$ | 381 | **$-0.154 \pm 0.031$** | $-0.250$ | $7.4\times10^{-7}$ | Weakly negative with disk power |
| **FSRQ** | $\log CD_{\rm obs}$ on $\log L_{\rm ext}$ / $\log L_{\rm disk}$ | 283 / 360 | **$+0.153\pm0.035$ / $+0.189\pm0.035$** | $+0.250$ / $+0.274$ | $2.0\times10^{-5}$ / $1.3\times10^{-7}$ | Observed EC $CD$ rises with power |
| **FSRQ** | $\log\Gamma_{\rm MOJ}$ on $\log L_{\rm ext}$ / $\log L_{\rm disk}$ | 130 / 133 | **$+0.130\pm0.038$ / $+0.152\pm0.044$** | $+0.291$ / $+0.288$ | $7.8\times10^{-4}$ / $7.7\times10^{-4}$ | Bulk Lorentz factor rises with jet/disk power |
| **FSRQ** | $\log CD_{\rm AGN}$ ($CD_{\rm obs}/\delta^2$) on $\log L_{\rm ext}$ / $\log L_{\rm disk}$ | 139 / 153 | **$-0.097\pm0.100$ / $-0.125\pm0.128$** | $-0.082$ / $-0.080$ | $0.33$ / $0.33$ | $u_{\rm ext}/u'_B$ is flat vs. $L_{\rm ext}, L_{\rm disk}$ ($R_{\rm BLR/DT}\propto L_{\rm disk}^{1/2}$) |
| **FSRQ** | $\log CD_{\rm com}$ ($CD_{\rm obs}(\Gamma/\delta)^2$) on $\log L_{\rm ext}$ / $\log L_{\rm disk}$ | 123 / 129 | **$+0.195\pm0.122$ / $+0.207\pm0.151$** | $+0.143$ / $+0.120$ | $0.11$ / $0.17$ | Comoving $CD'=\Gamma^2 u_{\rm ext}/u'_B$ rises via $\Gamma^2$-boosting |

**BL Lac Redshift-Imputation Sensitivity ($N=1{,}125$ BL Lacs with $\nu_{\rm syn}$):** Imputing missing BL Lac redshifts across $z_{\rm imp} \in \{0.3, 0.5, 0.8, 1.2\}$ keeps $L_{\rm syn}$–$\nu_{\rm syn}$ nearly flat ($+0.017, -0.006, -0.017, -0.014$ vs. $z$-known $-0.032\pm0.026$) and preserves the highly significant negative $L_\gamma$–$\nu_{\rm syn}$ slope ($-0.136, -0.162, -0.175, -0.173$, all $p<10^{-11}$, vs. $z$-known $-0.182\pm0.028$).

---

## 3. Part II — Forward-Modeling Population Synthesis & Ablation Study on Full 4LAC-DR3

Implemented in [part2_forward_population.py](file://part2_forward_population.py) (outputs in [part2_results.json](file://part2_results.json)).

### 3.1 Forward Model Specification

For each class (FSRQ, BL Lac), we evaluate smooth Common-Random-Numbers (CRN) importance-weighted Monte Carlo populations over $(z, \log L'_{\rm syn}, \cos\theta_{\rm view}, \Gamma, \log\nu'_{\rm syn}, \log CD')$:
- **Redshift & jet-frame luminosity function:** Persistent-source comoving volume $\mathrm{d}V_c/\mathrm{d}z \propto d_c(z)^2/E(z)$ with density evolution $\mathrm{d}N/\mathrm{d}z \propto \frac{\mathrm{d}V_c}{\mathrm{d}z}(1+z)^{k_{\rm evol}} e^{-z/z_0}$ on $z\in[0.005,4.0]$; smooth broken power-law $\Phi(\log L'_{\rm syn}) \propto [10^{g_1(\log L'-l_{\rm brk})} + 10^{g_2(\log L'-l_{\rm brk})}]^{-1}$ ($g_1=0.3$) sampled via broad Gaussian proposal $\mathcal{N}(41.2, 1.8^2)$ with exact importance weight $1/q_L$ ($N_{\rm eff}^{\rm FSRQ}=28{,}494$, $N_{\rm eff}^{\rm BLL}=44{,}283$ at $N_{\rm sim}=10^6$).
- **Jet-frame scaling relations:** $\log\nu'_{\rm syn} = \mu_\nu + \beta_{\nu L}(\log L'_{\rm syn}-l_{\rm brk}) + \epsilon_\nu$ ($\epsilon_\nu\sim\mathcal{N}(0,\sigma_\nu^2)$, or skew-normal in `M0`); log-normal bulk Lorentz factor calibrated to Homan et al. (2021) MOJAVE XIX ($\log_{10}\Gamma = \mu_{\log\Gamma} + \sigma_{\log\Gamma}\epsilon_\Gamma + \kappa_\Gamma(\log L'_{\rm syn}-l_{\rm brk})$, with $\mu_{\log\Gamma}=1.18, \sigma_{\log\Gamma}=0.20$ for FSRQs and $0.90, 0.28$ for BL Lacs), isotropic viewing angles via a 3-zone importance proposal on $[0^\circ, 40^\circ]$; and comoving Compton dominance $\log CD_{\rm com} = \mu_{CD} + \beta_{CD,\rm com}(\log L'_{\rm syn}-l_{\rm brk}) + \beta_{CD,\nu}(\log\nu'_{\rm syn}-\mu_\nu) + \epsilon_{CD}$ (with $\beta_{CD,\nu}\equiv 0$ in FSRQs to keep minimal DOF).
- **Relativistic beaming & exact EC vs. SSC transformation:** $\log\nu_{\rm rest} = \log\nu'_{\rm syn}+\log\delta$, $\log L_{\rm syn} = \log L'_{\rm syn}+p_s\log\delta + \epsilon_{\rm var}$ ($\sigma_{\rm var}=0.20\text{ dex}$, baseline blob $p_s=4$, continuous-jet sensitivity $p_s=3$). For EC FSRQs, we apply the **exact Dermer (1995) comoving-to-observer transformation**:
  $$\log CD_{\rm obs} = \log CD_{\rm com} + 2(\log\delta - \log\Gamma) = \log(\delta^2 u_{\rm ext}/u'_B),$$
  so the implied AGN-frame scaling is directly $\beta_{CD,\rm AGN} = \beta_{CD,\rm com} - 2\kappa_\Gamma$. For SSC BL Lacs, $\log CD_{\rm obs} = \log CD_{\rm com}$.
- **Observational selection:** Empirical 4LAC-DR3 photon index $\Gamma_\gamma(\nu_{\rm obs})$ (`2.924 - 0.036 log nu_obs ± 0.194` FSRQ; `3.504 - 0.100 log nu_obs ± 0.162` BLL) and bolometric-to-band ratio; Fermi-LAT $\Gamma_\gamma$-dependent energy-flux completeness $P_{\rm det} = \Phi_{\rm norm}([\log F_\gamma - (-11.95 + 0.376(\Gamma_\gamma-2.2))]/0.16)$; and for BL Lacs, physical host-galaxy optical-dilution redshift completeness using a giant elliptical host ($\log L_{\rm host}=44.15\pm0.25$) competing against jet optical flux $\log L_{\rm opt,jet} = \log L_{\rm syn} - 0.14(\log\nu_{\rm rest}-\log\nu_{\rm opt,rest})^2$.
- **Joint Objective:** Binned 2D multinomial $G$-test deviance $G_{\rm all}$ across 4 combined planes ($\nu_{\rm rest}$–$L_{\rm syn}$, $\nu_{\rm rest}$–$L_\gamma$, $\nu_{\rm obs}$–$CD$, $\nu_{\rm obs}$–$\Gamma_\gamma$) and class-resolved $G_{\rm cls} = G_{\rm FSRQ,3planes} + G_{\rm BLL,3planes} + G_{z,\rm 5bins}$, plus non-parametric 16-direction sliced Wasserstein-1 distances $W_{\rm all}, W_{\rm cls}$.

### 3.2 Best-Fit Jet-Frame Parameters & 5-Model + Observational Ablation Results ($N_{\rm sim}=10^6$)

**Best-Fit Jet-Frame Parameters (Exact Values Read Directly from `part2_results.json`; Persistent Comoving Volume $\mathrm{d}V_c/\mathrm{d}z \propto d_c^2/E(z)$):**

| Model | Class | $\beta_{\nu L}$ | $\beta_{CD,\rm com}$ | $\kappa_\Gamma$ / $\beta_{CD,\nu}$ | $\beta_{CD,\rm AGN}$ | $\mu_\nu$ / $\sigma_\nu$ | $\mu_{CD}$ / $\sigma_{CD}$ | $l_{\rm brk}$ / $g_2$ | $k_{\rm evol}$ / $z_0$ |
|---|---|---|---|---|---|---|---|---|---|
| `M1_dichot_flat` | FSRQ | $0$ | $0$ | $\kappa_\Gamma=0$ | $0$ | $11.95$ / $0.41$ | $+0.11$ / $0.39$ | $42.86$ / $4.48$ | $+1.46$ / $0.86$ |
| `M1_dichot_flat` | BLL | $0$ | $0$ | $\beta_{CD,\nu}=0$ | $0$ | $14.05$ / $1.25$ | $-0.36$ / $0.35$ | $43.54$ / $0.85$ | $-0.96$ / $0.45$ |
| **`M2_full_blob` ($p_s=4$)** | **FSRQ** | **$-0.476$** | **$+0.547$** | $\kappa_\Gamma=+0.132$ | **$+0.283$** | $11.69$ / $0.24$ | $+0.42$ / $0.41$ | $42.29$ / $4.00$ | $+1.62$ / $0.83$ |
| **`M2_full_blob` ($p_s=4$)** | **BLL** | **$-0.638$** | **$+0.146$** | $\beta_{CD,\nu}=-0.083$ | $+0.146$ | $13.74$ / $0.87$ | $-0.26$ / $0.30$ | $41.94$ / $1.02$ | $-0.21$ / $0.45$ |
| **`M2_full_cont` ($p_s=3$)** | **FSRQ** | **$-0.448$** | **$+0.353$** | $\kappa_\Gamma=+0.103$ | **$+0.147$** | $11.67$ / $0.26$ | $+0.28$ / $0.36$ | $43.26$ / $4.74$ | $+2.25$ / $0.85$ |
| **`M2_full_cont` ($p_s=3$)** | **BLL** | **$-0.550$** | **$+0.153$** | $\beta_{CD,\nu}=-0.071$ | $+0.153$ | $13.93$ / $0.99$ | $-0.23$ / $0.29$ | $43.60$ / $1.08$ | $-0.33$ / $0.46$ |
| `M3_pos_constr` ($\ge +0.3$) | FSRQ | $+0.406$ | $+0.707$ | $\kappa_\Gamma=+0.059$ | $+0.589$ | $12.00$ / $0.52$ | $+0.16$ / $0.37$ | $41.19$ / $2.91$ | $+2.12$ / $0.85$ |
| `M3_pos_constr` ($\ge +0.3$) | BLL | $+0.305$ | $+0.234$ | $\beta_{CD,\nu}=-0.150$ | $+0.234$ | $14.33$ / $1.39$ | $-0.38$ / $0.26$ | $41.57$ / $0.96$ | $+0.28$ / $0.45$ |

*(Detected Doppler spreads in `M2_full_blob`: $\sigma_{\log\delta}=0.199\text{ dex}$ FSRQ, $0.332\text{ dex}$ BLL, matching Part I MOJAVE×OVRO $0.141$ and $0.403\text{ dex}$; BL Lac comoving evolution $k_{\rm evol}=-0.21$ to $-0.33$ reflects the known negative evolution of BL Lacs.)*

**5-Model Comparison & Paired-CRN Leave-One-Out Observational Ablations ($N_{\rm sim}=1{,}000{,}000$; Pearson $r$ in parentheses):**

| Model / Ablation | $G_{\rm all}$ | $G_{\rm cls}$ | $W_{\rm all}$ | $W_{\rm cls}$ | All $L_{\rm syn}\!\sim\!\nu$ | All $L_\gamma\!\sim\!\nu$ | All $CD\!\sim\!\nu_{\rm obs}$ | FSRQ $L_{\rm syn}\!\sim\!\nu$ | FSRQ $CD\!\sim\!\nu_{\rm obs}$ | BLL $L_{\rm syn}\!\sim\!\nu$ | BLL $L_\gamma\!\sim\!\nu$ | BLL $CD\!\sim\!\nu_{\rm obs}$ | BLL $f_z$ |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **4LAC-DR3 Observed** | **0.0** | **0.0** | **0.000** | **0.000** | **$-0.317$ ($-0.45$)** | **$-0.525$ ($-0.57$)** | **$-0.205$ ($-0.57$)** | **$-0.364$ ($-0.27$)** | **$-0.178$ ($-0.19$)** | **$-0.032$ ($-0.05$)** | **$-0.182$ ($-0.24$)** | **$-0.137$ ($-0.47$)** | **0.616** |
| `M0_giommi` (1-pop sel.) | 4806.3 | — | 0.230 | — | $+0.021$ ($+0.03$) | $-0.017$ ($-0.03$) | $-0.014$ ($-0.04$) | — | — | — | — | — | — |
| `M1_dichot_flat` (2-pop flat) | 1805.3 | 1655.7 | 0.117 | 0.200 | $-0.228$ ($-0.25$) | $-0.355$ ($-0.35$) | $-0.137$ ($-0.38$) | $+0.173$ ($+0.08$) | $+0.128$ ($+0.12$) | $+0.021$ ($+0.03$) | $+0.005$ ($+0.01$) | $-0.004$ ($-0.01$) | 0.613 |
| **`M2_full_blob` ($p_s=4$)** | **1280.2** | **1062.9** | **0.083** | **0.130** | **$-0.281$ ($-0.34$)** | **$-0.488$ ($-0.49$)** | **$-0.210$ ($-0.61$)** | **$+0.032$ ($+0.02$)** | **$-0.245$ ($-0.25$)** | **$-0.003$ ($-0.00$)** | **$-0.169$ ($-0.23$)** | **$-0.154$ ($-0.56$)** | **0.611** |
| `M3_pos_constr` ($\beta_{\nu L}\ge+0.3$) | 1763.8 | 1556.7 | 0.114 | 0.178 | $-0.079$ ($-0.12$) | $-0.251$ ($-0.29$) | $-0.175$ ($-0.56$) | $+0.446$ ($+0.34$) | $+0.009$ ($+0.01$) | $+0.184$ ($+0.29$) | $+0.042$ ($+0.06$) | $-0.129$ ($-0.49$) | 0.609 |
| **`M2_full_cont` ($p_s=3$)** | **1201.0** | **994.8** | **0.071** | **0.105** | **$-0.274$ ($-0.36$)** | **$-0.463$ ($-0.49$)** | **$-0.191$ ($-0.59$)** | **$-0.133$ ($-0.08$)** | **$-0.084$ ($-0.09$)** | **$-0.017$ ($-0.02$)** | **$-0.154$ ($-0.21$)** | **$-0.128$ ($-0.49$)** | **0.607** |
| `M2_noFermiGrad` (flat $F_{\rm lim}$) | 1299.9 | 1072.7 | 0.080 | 0.150 | $-0.240$ ($-0.29$) | $-0.439$ ($-0.44$) | $-0.204$ ($-0.59$) | $+0.035$ ($+0.02$) | $-0.237$ ($-0.24$) | $+0.027$ ($+0.04$) | $-0.136$ ($-0.19$) | $-0.151$ ($-0.55$) | 0.606 |
| `M2_noMissingZ` (100% $z$) | 1596.0 | 7669.4$^*$ | 0.113 | 0.188 | $-0.195$ ($-0.25$) | $-0.396$ ($-0.43$) | $-0.210$ ($-0.61$) | $+0.032$ ($+0.02$) | $-0.245$ ($-0.25$) | $-0.015$ ($-0.02$) | $-0.183$ ($-0.23$) | $-0.154$ ($-0.56$) | 1.000 |
| `M2_noECboost` ($\Delta p_{\rm EC}=0$) | 1551.3 | 1304.8 | 0.092 | 0.160 | $-0.219$ ($-0.28$) | $-0.426$ ($-0.47$) | $-0.207$ ($-0.64$) | $+0.633$ ($+0.32$) | $-0.508$ ($-0.53$) | $-0.003$ ($-0.00$) | $-0.169$ ($-0.23$) | $-0.154$ ($-0.56$) | 0.611 |
| `M2_noBeaming` (fixed $\delta$) | 2959.5 | 3771.6 | 0.160 | 0.239 | $-0.631$ ($-0.76$) | $-0.797$ ($-0.76$) | $-0.169$ ($-0.52$) | $-1.138$ ($-0.71$) | $-0.444$ ($-0.44$) | $-0.392$ ($-0.48$) | $-0.503$ ($-0.53$) | $-0.111$ ($-0.36$) | 0.586 |

$^*$ For `M2_noMissingZ`, $G_{\rm cls}=7669.4$ includes $G_z=6480.1$; excluding $G_z$, the 2D BL Lac deviance worsens by $\Delta G_{\rm BLL,2D}=+129.1$ ($G_{bs}: 170.5\to 214.1$; $G_{bg}: 142.7\to 228.1$). Note that `M2_noFermiGrad` ($\Delta G_{\rm all}=+19.7$, $\Delta G_{\rm cls}=+9.8$) is evaluated on paired CRN draws so the shift is clean despite independent-seed tail-bin jitter.
`M2_full_blob` reproduces all 5 BL Lac redshift-completeness bins with $G_z=2.65$ (**observed**: `[0.578, 0.572, 0.586, 0.691, 0.767]`; **M2**: `[0.596, 0.573, 0.592, 0.643, 0.749]`), reproduces BL Lac $CD_{\rm obs}\text{–}\nu_{\rm obs}$ identically in $z$-known ($-0.155$ vs. obs $-0.134$) and $z$-missing ($-0.150$ vs. obs $-0.133$) subsets, and reproduces $CD_{\rm obs}\text{–}L_\gamma$ across ALL ($+0.246$ vs. obs $+0.290$), FSRQ ($+0.266$ vs. obs $+0.335$), and BLL ($+0.124$ vs. obs $+0.157$).

### 3.3 Convergence Ladder, Unweighted Cross-Check, Profile Scans, and End-to-End Closure

1. **5-Level Monte Carlo Convergence Ladder for `M2_full_blob`** (including $N_{\rm sim}=2\times10^6$, one full doubling beyond relied-on $N_{\rm sim}=10^6$, evaluated on independent seeds at each level):

| $N_{\rm sim}$ | $N_{\rm eff, FSRQ}$ | $N_{\rm eff, BLL}$ | $G_{\rm all}$ | $G_{\rm cls}$ | $W_{\rm all}$ | All $L_{\rm syn}\!\sim\!\nu$ | FSRQ $L_{\rm syn}\!\sim\!\nu$ | BLL $L_{\rm syn}\!\sim\!\nu$ | BLL $L_\gamma\!\sim\!\nu$ | BLL $CD\!\sim\!\nu_{\rm obs}$ | BLL $f_z$ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| $1.0\times10^5$ | 2,878 | 4,056 | 1295.4 | 1160.7 | 0.0825 | $-0.2788$ | $-0.0013$ | $+0.0075$ | $-0.1689$ | $-0.1610$ | 0.6091 |
| $2.5\times10^5$ | 6,634 | 10,319 | 1322.1 | 1138.9 | 0.0818 | $-0.2782$ | $+0.0650$ | $-0.0078$ | $-0.1788$ | $-0.1575$ | 0.6105 |
| $5.0\times10^5$ | 14,738 | 22,481 | 1295.9 | 1108.8 | 0.0842 | $-0.2860$ | $+0.0561$ | $-0.0035$ | $-0.1718$ | $-0.1558$ | 0.6101 |
| **$1.0\times10^6$** | **27,636** | **42,272** | **1280.0** | **1093.5** | **0.0797** | **$-0.2830$** | **$+0.0399$** | **$-0.0054$** | **$-0.1727$** | **$-0.1535$** | **0.6109** |
| **$2.0\times10^6$** | **57,521** | **84,429** | **1265.8** | **1049.4** | **0.0812** | **$-0.2812$** | **$+0.0418$** | **$+0.0023$** | **$-0.1656$** | **$-0.1560$** | **0.6125** |

Between $10^6$ and $2\times10^6$, all summary slopes and $f_z$ converge to $<0.008$ (`all_Ls` to $0.0018$, `bll_CD` to $0.0025$, `f_z` to $0.0016$), while sparse outer-tail 2D histogram bins contribute $\sim 25\text{–}30$ points of independent-seed jitter in $G_{\rm cls}$ (explaining `evals` `1062.9` vs. `convergence[1M]` `1093.5` and `convergence[2M]` `1049.4` — negligible compared to model separations of $484\text{–}3526$, and cancelled out in paired-CRN ablation comparisons).

2. **Independent Brute-Force Unweighted Rejection-Sampling Cross-Check ($N_{\rm raw}=5\times10^6$):**
   - **FSRQ** ($N_{\rm det}=1{,}843$): Weighted `Ls~nu=+0.0316, Lg~nu=-0.1046, CD~nu=-0.2452` vs. Unweighted `+0.0429, -0.0608, -0.2149` (within $1\sigma$ finite-$N_{\rm det}$ sampling scatter).
   - **BLL** ($N_{\rm det}=5{,}267$): Weighted `Ls~nu=-0.0029, Lg~nu=-0.1688, CD~nu=-0.1537, f_z=0.6106` vs. Unweighted `+0.0198, -0.1456, -0.1557, f_z=0.6161` (agreement to $0.002\text{–}0.023$), validating the exact importance-weight normalization.

3. **Profile-Deviance Scans for $\beta_{\nu L}$** (re-optimizing the 5 core nuisance parameters $(l_{\rm brk},\mu_\nu,\sigma_\nu,\mu_{CD},g_2)$ at each grid point and evaluating on fixed $N_{\rm sim}=10^6$ draws; note `profile_bll` evaluates the three 2D SED planes excluding $G_z$):
   - **FSRQ** ($\beta_{\nu L} \mapsto G_{\rm FSRQ}$, predicted observed $b(L_{\rm syn}\sim\nu)$):
     `-1.00 -> 634.9 (-0.172)` | **`-0.70 -> 474.8 (-0.028)`** | `-0.50 -> 536.7 (+0.032)` | `-0.30 -> 674.2 (+0.322)` | `-0.10 -> 705.6 (+0.378)` | `0.00 -> 761.6 (+0.426)` | `+0.20 -> 891.2 (+0.628)` | `+0.40 -> 1047.3 (+0.624)`.
   - **BLL** ($\beta_{\nu L} \mapsto G_{\rm BLL,3planes}$, predicted observed $b(L_{\rm syn}\sim\nu), b(L_\gamma\sim\nu)$):
     `-1.40 -> 554.6 (-0.038, -0.191)` | `-1.00 -> 487.4 (-0.029, -0.197)` | **`-0.70 -> 478.2 (-0.006, -0.170)`** | `-0.50 -> 493.7 (+0.015, -0.155)` | `-0.30 -> 491.7 (+0.054, -0.087)` | `0.00 -> 542.5 (+0.098, -0.017)` | `+0.25 -> 664.4 (+0.163, +0.071)` | `+0.50 -> 745.0 (+0.175, +0.103)`.

4. **End-to-End Closure Test:** Applying radio-bright selection (top $30\%$ synchrotron flux) + empirical MOJAVE/OVRO measurement noise ($\sigma_{\eta_1},\sigma_{\eta_2}$) + HSP 15 GHz radio deceleration ($-0.30\max(\log\nu_{\rm rest}-13.5,0)$ in BL Lacs) to synthetic `M2_full_blob` populations reproduces *both* Part I mechanisms simultaneously:
   - **FSRQ:** True detected jet-frame $b(L'_{\rm syn}\text{ on }\nu'_{\rm syn})=-1.145 \xrightarrow{\text{beaming+radio cut}}$ Obs $+0.077 \xrightarrow{\text{naive MOJ/OVR}} +1.501 / +1.456 \xrightarrow{\text{IV}} \mathbf{-1.128}$ (exact recovery!).
   - **BLL:** True detected jet-frame $b=-0.675 \xrightarrow{\text{beaming+radio cut}}$ Obs $-0.108 \xrightarrow{\text{naive MOJ/OVR}} +0.565 / +0.523 \xrightarrow{\text{IV (using }\delta_R)} \mathbf{+0.378}$ (reproducing the spurious positive BL Lac IV slope induced by 15 GHz radio deceleration!).

---

## 4. Exact Scope, Limitations, and Weakest Step

1. **Scope:** Quantitative slopes apply specifically to the high-latitude ($|b|>10^\circ$) Fermi-LAT 4LAC-DR3 FSRQ and BL Lac populations (and their MOJAVE XIX, OVRO, Keenan+2021 TEX, and Paliya+2021 cross-matched subsamples) under flat $\Lambda$CDM cosmology ($H_0=70, \Omega_m=0.3, \Omega_\Lambda=0.7$). Unclassified BCUs ($N=1{,}208$, $88.9\%$ missing $z$) are excluded from class-resolved fits.
2. **FSRQ Residuals & Reconciliation of Part I vs. Part II $CD_{\rm AGN}$:**
   - In Part I, MOJAVE's stronger radio-synchrotron correlation with $L_{\rm syn}$ ($r=+0.497$ vs. OVRO $r=+0.106$) breaks the equal-error assumption for FSRQ $L_{\rm syn}$ and $CD$ ($\chi^2_{\rm gof}=17.86$ and $29.03$), making the GOF-passing $L_\gamma$ and $L_{\rm IC}$ relations ($\chi^2_{\rm gof}=2.94, p=0.23$; $2.86, p=0.24$) the cleaner direct IV/MLE proof for FSRQs.
   - In Part II, exact Dermer EC beaming ($\log CD_{\rm obs}=\log CD_{\rm com}+2(\log\delta-\log\Gamma)$) fixes the FSRQ $CD\text{–}\nu_{\rm obs}$ slope (`-0.245` vs. obs `-0.178`) while leaving a residual on intra-class FSRQ $L_{\rm syn}\text{–}\nu_{\rm syn}$ (`+0.032` blob / `-0.133` cont vs. obs `-0.364`) and $L_\gamma\text{–}\nu_{\rm syn}$ (`-0.105` vs. obs `-0.520`), and requires rising $CD_{\rm AGN}$ vs. $L'_{\rm syn}$ ($\beta_{CD,\rm AGN}=+0.283$ blob / $+0.147$ cont) alongside $\Gamma^2$-boosting ($2\kappa_\Gamma=+0.264 / +0.206$). This differs from Part I's flat $CD_{\rm AGN}$ vs. $L_{\rm ext}/L_{\rm disk}$ ($p=0.33$) because $L'_{\rm syn}$ is not identical to $L_{\rm ext}/L_{\rm disk}$ (variations in $u'_B$ anti-correlate $L'_{\rm syn}$ and $CD_{\rm AGN}$) and fixing $\beta_{CD,\nu}^{\rm FSRQ}=0$ forces cooling-driven $CD'$–$\nu'_{\rm syn}$ anti-correlation into $\beta_{CD,\rm com}$.
3. **Weakest Step:** Two linked calibration uncertainties bound our inference:
   - *(a) Unmeasured radio-to-$\gamma$ Doppler decoupling in Part I:* Split-catalog IV removes *independent* measurement noise between MOJAVE and OVRO, but any *shared* physical discrepancy between 15 GHz parsec-scale $\delta_R$ and the $\gamma$-ray emitting zone's $\delta_{\rm syn/\gamma}$ enters via $\rho_{\eta_1\eta_2}$ and $c_{\eta x'}$. For FSRQs, $\rho_{\eta_1\eta_2}>0$ only strengthens our refutation ($b_{\rm IV}\to -0.967$ at $\rho=0.2$); for BL Lacs, proving $c_{\eta x'}<0$ relies on Keenan et al. (2021)'s 300 MHz $L_{\rm ext}$ and Cavagnolo et al. (2010)'s $P_{\rm kin}$ scaling (which carries $\sim 0.5\text{–}0.7\text{ dex}$ individual-source scatter, though the $+3.20\text{–}4.52\text{ dex}$ LSP$\to$HSP jump in $L'_{\rm syn}/L_{\rm ext}$ is calibration-independent and exceeds individual scatter by $>5\sigma$).
   - *(b) Parametric SED/LF idealization in Part II:* Forward synthesis uses single-zone beaming exponents ($p_s=4$ blob and $p_s=3$ jet), parametric $\Gamma_\gamma(\nu_{\rm obs})$ and host-galaxy dilution curves, fixed $\beta_{CD,\nu}^{\rm FSRQ}=0$, and a single MOJAVE-calibrated $\Gamma$ distribution per class rather than spine-layer velocity gradients inside HSPs.
4. **Literature Note:** Ou, Ye, Fan & Yuan (2026/2027, *MNRAS* 554, 1, `doi:10.1093/mnras/stag2172`) is paywalled with no arXiv preprint; we cite strictly the claims verified in its official Crossref metadata and full abstract.

---

## 5. Offline Reproduction Command

From the repository root (``), run the full offline Part I + Part II pipeline and automated verification suite (deterministic, single-threaded, $\approx 11.7\text{ min}$ total on 1 CPU core using only `submission/PC-004785/data/*.csv`):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-004785/run_all.py
```

To verify existing outputs (`part1_results.json` and `part2_results.json`) instantaneously without recomputing:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-004785/run_all.py --check-only
```

---

## 6. References (Opened Primary Sources & Catalogs Only)

1. **Ajello et al. (2022)**, *Fermi-LAT 4LAC-DR3* high-latitude catalog: NASA FSSC `table-4LAC-DR3-h.fits` & VizieR `J/ApJS/263/24` (opened FITS binary table & column metadata).
2. **Boula, S., Mastichiadis, A., & Kazanas, D. (2025)**, *A&A* Letter, [arXiv:2512.14479](https://arxiv.org/abs/2512.14479) (opened full text; fixed $\Gamma=30, \delta=15, M_{\rm BH}=10^8 M_\odot$, Tables A.1–A.2).
3. **Cerruti, M. (2020)**, *Galaxies* 8(4), 72, [arXiv:2012.13302](https://arxiv.org/abs/2012.13302) (opened full text; poses blazar sequence origin as open).
4. **Chen, Y. et al. (2023)**, [arXiv:2302.11276](https://arxiv.org/abs/2302.11276) (opened full text; observed 4FGL-DR2 + Paliya+21 "L-shape" and $CD\text{–}\nu_{\rm syn}$ anti-correlation).
5. **Fan, J. H. et al. (2017)**, *ApJL* 835, L38, [arXiv:1702.05692](https://arxiv.org/abs/1702.05692) & VizieR `J/ApJ/835/L38/blazars` (opened full text Table 2 & $N=86$ table).
6. **Homan, D. C. et al. (2021)**, MOJAVE XIX, *ApJ* 923, 67, [arXiv:2109.04977](https://arxiv.org/abs/2109.04977) & VizieR `J/ApJ/923/67/mojave19` (opened full text Tables 1–2 & $N=447$ catalog).
7. **Keenan, M., Meyer, E. T., Georganopoulos, M., Reddy, K., & French, O. J. (2021)**, *MNRAS* 505, 4726, [arXiv:2007.12661](https://arxiv.org/abs/2007.12661) & VizieR `J/MNRAS/505/4726/table6,7` (opened full text, Type I/II dichotomy, Cavagnolo+10 300 MHz $L_{\rm kin}$ scaling, & $N=1{,}045$ TEX tables).
8. **Liodakis, I. et al. (2018)**, *ApJ* 866, 137, VizieR `J/ApJ/866/137/table2` (opened $N=878$ OVRO variability Doppler-factor catalog).
9. **Ou, L.-J., Ye, X.-H., Fan, J.-H., & Yuan, Z.-L. (2026/2027)**, *MNRAS* 554, 1, [doi:10.1093/mnras/stag2172](https://doi.org/10.1093/mnras/stag2172) (opened official Crossref metadata & full abstract only; cited strictly to verified abstract claims).
10. **Paliya, V. S. et al. (2021)**, *ApJS* 253, 46, VizieR `J/ApJS/253/46/blazars` (opened $N=1{,}030$ spectroscopic $M_{\rm BH}/L_{\rm disk}/CD$ catalog).
11. **Prandini, E., & Ghisellini, G. (2022)**, *Galaxies* 10(1), 35, [arXiv:2202.07490](https://arxiv.org/abs/2202.07490) (opened full text; 3LAC Fermi sequence review & Section 6 qualitative critiques).
12. **Xiong, D. et al. (2026)**, [arXiv:2608.15498](https://arxiv.org/abs/2608.15498) (opened full text; 4LAC-DR3 jet–disk–spin catalog).
