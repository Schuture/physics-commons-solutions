# Do Early Milky Way $r$-Process Abundances Require an Additional Prompt Source? Unified Multi-Messenger, Pulsar, Disk, and Hierarchical Stochastic Halo Analysis (PC-002889)

## 1. Executive Summary and Main Quantitative Results

Whether binary neutron star (BNS) mergers alone can explain the rapid neutron-capture ($r$-process) enrichment of the early Milky Way—or whether an additional prompt massive-star source (such as magneto-rotational supernovae [MR-SNe] or collapsars) is required—has sharpened dramatically following **Maoz & Nakar (2024, arXiv:2406.08630)**. Using 18 Galactic double neutron star (DNS) recycled millisecond pulsars, Maoz & Nakar (2024) inferred a two-population fast+slow BNS delay-time distribution (DTD) and showed that it reproduces the Milky Way thick-disk $[\text{Eu/Fe}]$ "knee" at $[\text{Fe/H}] \approx -0.5$ *without* a prompt source, directly challenging deterministic disk analyses favoring a prompt channel (Côté et al. 2019, arXiv:1809.03525; Chen et al. 2024/2025, arXiv:2402.03696; Molero et al. 2025, arXiv:2511.13372; Lee et al. 2026, arXiv:2605.20596). However, Maoz & Nakar (2024) did not test their fast+slow DNS DTD against **stochastic metal-poor Galactic halo stars at $[\text{Fe/H}] < -2.5$ and $< -3.0$** (specifically the Kaplan–Meier Eu-free fraction $f_0$, interquartile dispersion $\text{IQR}_{\rm Eu}$, median $[\text{Eu/Fe}]$, and $r$-I/$r$-II fractions) or **natal-kick escape in low-mass accreted proto-halos** (Cavallo, Cescutti & Matteucci 2023, arXiv:2304.12913).

We test these constraints jointly inside a unified analytic + Numba-accelerated hierarchical stochastic framework anchored to three primary observational datasets extracted verbatim:
1. All **18 Galactic DNS pulsars** (Maoz & Nakar 2024, Table 1, exact unbinned Poisson likelihood);
2. All **362 unique-coordinate / 378 Milky Way disk stars** (Battistini & Bensby 2016, A&A 586, A49, arXiv:1511.00966, vector-extracted from `Eufullsample.pdf` to $<2\times 10^{-7}\text{ dex}$ axis calibration precision);
3. **Metal-poor Galactic halo stars** at $[\text{Fe/H}] < -2.5$ and $< -3.0$: all **232 star-by-star halo giants** from Holmbeck et al. (2020, ApJS 249, 30, arXiv:2007.00749, RPA DR4 `datafile5.txt`) plus the full-RPA (94 $r$-pure stars) and Roederer et al. (2014, R14, 40 $r$-pure stars) Kaplan–Meier survival benchmarks of Brauer et al. (2021, arXiv:2010.15837, Table 1), alongside LVK GWTC-3, Zevin et al. (2022) sGRB DTD constraints, and An, Kuske & Arcones (2026, arXiv:2610.23395) Hauser–Feshbach nuclear-physics yield systematics.

In this revised analysis, we enforce strict **causal post-DNS-formation timing** in the stochastic multi-halo simulator ($t_{\rm dep,BNS} = t_{\rm birth} + t_{\rm CC} + \tau_{\rm gw}$ with massive-star lifetime $t_{\rm CC} = 8\text{ Myr}$, so $t_i = \tau_{\rm gw,\min}$ is the post-DNS-formation gravitational-wave inspiral delay matching the 18 DNS pulsars and total delay from star birth is $8\text{ Myr} + t_i$), replace the earlier single-epoch halo likelihood with a **cross-validated exact proto-halo/metallicity mixture compound-Poisson likelihood**, map the merger-only survival boundary across fixed-parameter variations with an explicit 95% pass criterion ($\chi^2_{\rm halo,3} \le 7.815$, 3-seed mean at $N_{\rm halo}=1600$), and report exact prior distributions alongside posteriors for every MCMC run.

Our four primary quantitative results establish a **conditional, model-dependent dichotomy** answering PC-002889:

1. **Exact Analytic Delay-Time Bottleneck & Compound-Poisson Vise Theorems (Theorems 1 & 2)**:
   For any delayed BNS DTD $D(\tau)$ (post-CCSN coalescence delay $\tau = \tau_{\rm gw} \ge t_i$) and conservative upper-bound 3D Maxwellian natal-kick retention $f_{\rm ret}(\tau; M_{\rm gal}, \sigma_{\rm kick})$, the causal delay–retention efficiency $F_{\rm delay}(t_*)$ at enrichment time $t_* = t - t_{\rm CC}$ strictly bounds the mean $[\text{Eu/Fe}]$ at $[\text{Fe/H}] < -2.5$ independently of turbulent mixing mass $M_{\rm mix}$: $10^{\langle[\text{Eu/Fe}]\rangle} = f_{\rm Fe}^{\rm CC}(z=0)^{-1}[(1-f_{\rm prompt,0})F_{\rm delay}(t_*) + f_{\rm prompt,0} F_{\rm prompt}]$. Simultaneously, matching the observed RPA zero-enrichment limit $f_0 = 0.04^{+0.10}_{-0.04}$ and scatter $\text{IQR}_{\rm Eu} = 0.50^{+0.15}_{-0.10}\text{ dex}$ traps the effective enriching event count per parcel (breaking the $M_{\rm mix}$ degeneracy: enlarging $M_{\rm mix}$ lowers $f_0$ but cannot cure a mean $[\text{Eu/Fe}]$ deficit and shrinks $\text{IQR}_{\rm Eu}$). Because natal-kick escape timescale $\tau_{\rm esc} = r_g/\bar{v}_{\rm kick} \approx 0.5\text{ kpc}/(80\text{ km s}^{-1}) \approx 6\text{ Myr}$ in $10^7\,M_\odot$ proto-halos, a post-SN onset $t_i = 10\text{ Myr}$ with realistic kicks ($\sigma_{\rm kick} = 50\text{ km s}^{-1}$) slashes $F_{\rm delay}$ of Maoz & Nakar (2024)'s two-power-law DTD from $0.448$ (zero kicks) to **$0.045\text{--}0.073$** ($t_* = 50\text{--}200\text{ Myr}$).

2. **Live Confirmation of Maoz & Nakar (2024) on Pulsars + Disk, Followed by Parameter-Dependent Halo Survival Boundaries**:
   - Re-fitting all 18 DNS pulsars confirms Maoz & Nakar's strong preference for a two-population DTD over a single power law ($\Delta\text{AIC} = -8.66$ for 2-PL: $\alpha_1 = -1.073, \alpha_2 = -2.337, A = 388.4$ at $t_i = 10\text{ Myr}$; $\Delta\text{AIC} = -7.51$ for cutoff: $\alpha_1 = -1.116, \tau_{\rm cut} = 453.8\text{ Myr}, A = 30.2$).
   - On Battistini & Bensby (2016)'s 362 disk stars ($d[\text{Eu/Fe}]/d[\text{Fe/H}] = -0.526$), canonical $t^{-1}$ ($\chi^2_{\rm disk} = 285.1$, slope $+0.083$) and Zevin+2022 sGRB ($t_i = 184\text{ Myr}$, $\chi^2_{\rm disk} = 475.3$, slope $+0.008$) fail catastrophically, whereas **Maoz & Nakar's 2-PL BNS-only DTD succeeds on the disk** ($\chi^2_{\rm disk} = 47.8$ at $t_i = 10\text{ Myr}$, $39.3$ at $t_i = 3\text{ Myr}$, matching pure prompt's $40.5$).
   - **Causal Hierarchical Stochastic Multi-Halo Boundary (3-seed mean at $N_{\rm halo} = 1600$; explicit 95% pass criterion $\chi^2_{\rm halo,3} \le 7.815$ for 3 dof on evaluated $t_i$ grids)**:
     - **Maoz & Nakar Exponential-Cutoff BNS-only (`S3`, $t_i = 10\text{ Myr}$)** fails decisively ($f_0 = 0.855$, $\chi^2_{\rm halo,3} = 1128.3$); even allowing $t_i$ down to $1\text{ Myr}$ (`Case 8`), the joint MCMC raises the 95% lower bound on $f_{\rm prompt}([\text{Fe/H}]<-2.5)$ from prior $0.174$ to $0.878$ (posterior median $0.995$, prior median $0.954$) and yields $f_{\rm prompt}(z=0) = 0.956\;[0.713\text{--}0.998]$.
     - **Maoz & Nakar Two-Power-Law BNS-only at fiducial post-SN $t_i = 10\text{ Myr}$ (total delay $18\text{ Myr}$)** fails across every tested combination of $M_{\rm mix} \in [2\times 10^7, 7\times 10^7]\,M_\odot$, $\eta_{\rm BNS} \in [10^{-3}, 10^{-2}]$, $\tau_{\rm SF,ref} \in [4, 16]\text{ Gyr}$, and $\sigma_{\rm kick} \in [0, 80]\text{ km s}^{-1}$ (at fiducial parameters: `S4` with $50\text{ km s}^{-1}$ kicks gives $f_0 = 0.671$, $\chi^2_{\rm halo,3} = 1101.6$; `S5` without kicks gives $f_0 = 0.530$, $\chi^2_{\rm halo,3} = 1085.8$).
     - **Parameter-Dependent Causal BNS-Only Survival Range**: At fiducial $(M_{\rm mix}=4\times 10^7\,M_\odot, \eta_{\rm BNS}=3\times 10^{-3}, \tau_{\rm SF,ref}=8\text{ Gyr})$, BNS-only passes only for evaluated grid points **$t_i \le 1.0\text{ Myr}$** ($\chi^2_{\rm halo,3} = 5.27$ at $50\text{ km s}^{-1}$, $5.14$ without kicks; failing at $1.5\text{ Myr}$ with $\chi^2_{\rm halo,3} = 10.4$ and $9.0$). Varying the fixed halo parameters shifts this boundary across the full evaluated range: **none passing ($<0.5\text{ Myr}$)** at low $M_{\rm mix}=2\times 10^7\,M_\odot$ or $\eta_{\rm BNS}=10^{-3}$, **$t_i \le 0.5\text{ Myr}$** for fast SF ($\tau_{\rm SF}=4\text{ Gyr}$), **$t_i \le 1.5\text{ Myr}$** for slow SF ($16\text{ Gyr}$), **$t_i \le 2.0\text{ Myr}$** at $M_{\rm mix}=7\times 10^7\,M_\odot$ (with or without kicks), **$t_i \le 3.0\text{ Myr}$** at high $\eta_{\rm BNS}=10^{-2}$, and up to **$t_i \le 4.0\text{ Myr}$** ($50\text{ km s}^{-1}$) or **$t_i \le 5.0\text{ Myr}$** (no kicks) when all three parameters are simultaneously set to their most favorable values ($M_{\rm mix}=7\times 10^7\,M_\odot, \eta_{\rm BNS}=10^{-2}, \tau_{\rm SF}=16\text{ Gyr}$). (We also document the audit of the earlier uncorrected `bns_offset=0` timing in Section 5.1, where the same parameter sweep spanned `<1.0 Myr` to `7.0 Myr`.)

3. **Joint Multi-Constraint Bayesian Bounds — Reporting Priors Alongside Posteriors (Validated Exact Mixture Halo Likelihood)**:
   Using our Numba-accelerated exact proto-halo/metallicity mixture halo likelihood—validated at matched parameters against the discrete simulator to within $\le 0.02\text{--}0.05\text{ dex}$ in median $[\text{Eu/Fe}]$, $\le 0.015$ in $f_0$, and $\le 0.04\text{ dex}$ in $\text{IQR}$ (Section 5.3)—across our 320,000-draw 7-parameter joint MCMC ($\max\hat{R} = 1.0011$, $\min\text{ESS} = 2442$) for standard post-SN binary-evolution onset $t_i \in [5, 50]\text{ Myr}$ (total delay $13\text{--}58\text{ Myr}$, $\sigma_{\rm kick} = 50\text{ km s}^{-1}$, $\log_{10}\lambda_0 \in [0.1, 1.5]$, metallicity-independent yields):
   - **Direct solar-epoch prompt fraction** $f_{\rm prompt}(z=0)$: **prior median $0.493$ ($95\%: 0.024\text{--}0.974$)** $\longrightarrow$ **posterior $0.924\;[68\%: 0.798\text{--}0.982,\; 95\%: 0.596\text{--}0.997]$**.
   - **Derived early halo prompt fraction** $f_{\rm prompt}([\text{Fe/H}] < -2.5)$: **induced prior median $0.980$ ($95\%: 0.269\text{--}1.000$)** $\longrightarrow$ **posterior $0.995\;[68\%: 0.953\text{--}1.000,\; 95\%: 0.821\text{--}1.000]$**. Because the production prior on $(f_{\rm prompt,0}, t_i)$ already places high prior weight near unity on the nonlinear ratio $f_{\rm prompt}([\text{Fe/H}]<-2.5)$, the primary effect of the data on the early fraction is to **raise its 95% lower bound from $0.269$ to $0.821$** (and to shift the flat-prior parameter $f_{\rm prompt}(z=0)$ from $0.493$ to $0.924$).
   - **Direct flat-prior check (`Case 11`)**: Placing a flat $\text{Uniform}(0, 1)$ prior directly on $f_{\rm prompt}([\text{Fe/H}]<-2.5)$ (**prior median $0.496$, $95\%: 0.024\text{--}0.974$**, which strongly favors BNS-dominated $f_{\rm prompt}(z=0)$ with prior median $0.02$) still yields posterior **$f_{\rm prompt}([\text{Fe/H}]<-2.5) = 0.963\;[95\%: 0.740\text{--}0.999]$** and **$f_{\rm prompt}(z=0) = 0.858\;[95\%: 0.490\text{--}0.994]$**.
   - **Robustness & escape hatch**: Across all causal sensitivity runs with $t_i \in [5, 50]\text{ Myr}$ (`Cases 1, 3–7, 10, 12`; $\max\hat{R} \le 1.0053$), the data consistently raise the 95% lower bound on $f_{\rm prompt}([\text{Fe/H}]<-2.5)$ well above the prior (to $0.755$ without kicks, $0.741$ for $\tau_{\rm SF}=16\text{ Gyr}$, $0.575/0.476$ under An+2026 GSF/NLD nuclear uncertainties, $0.650$ on R14, $0.815$ for field-MW $N_{\rm Ia}=0.0013$, and $0.848$ for wider $\log_{10}\lambda_0 \le 1.7$). Only when ultra-fast post-SN Case-BB mergers down to $t_i = 1\text{ Myr}$ (total delay $9\text{--}58\text{ Myr}$) are allowed (`Case 2`) do the data leave a BNS-dominated tail open ($f_{\rm prompt,early}$: prior $0.896\;[0.082\text{--}1.000] \to$ posterior $0.937\;[0.126\text{--}1.000]$; $f_{\rm prompt}(z=0) = 0.847\;[0.104\text{--}0.995]$).

4. **Discriminating Surviving Physical Channels (MR-SNe vs Collapsars vs Ultra-Fast Case-BB BNS)**:
   In 3-seed causal hierarchical stochastic simulations (`S1`–`S9`), **MN24 2-PL BNS ($t_i = 10\text{ Myr}$) + Prompt MR-SNe (`S7`, $\eta_{\rm MR} = 1.5\%$ of CCSNe, $f_{\rm prompt,0} = 0.80$)** achieves the best joint fit across all three datasets ($\chi^2_{\rm DNS} = 0.0, \chi^2_{\rm disk} = 41.9, \chi^2_{\rm halo,3} = 1.9, \chi^2_{\rm halo,5} = 3.6$; $f_0 = 0.091, \text{med} = +0.18, \text{IQR} = 0.45, r\text{-I} = 31.9\%, r\text{-II} = 3.1\%$), cleanly matching Molero et al. (2025)'s Pareto-optimal short delay and frequent moderate-yield site. Prompt power-law collapsars (`S9`, $\eta_{\rm coll} = 0.18\%$, $M_{\rm mix} = 7\times 10^7\,M_\odot$) match the $r$-II fraction ($7.3\%$ vs RPA DR4 $6.7 \pm 3.4\%$) but yield a broader $\text{IQR} = 0.74$ and lower median $+0.01$ ($\chi^2_{\rm halo,3} = 12.2, \chi^2_{\rm halo,5} = 19.0$). Surviving ultra-fast Case-BB BNS-only models (`S6b`: $t_i = 1\text{ Myr}, M_{\rm mix}=4\times 10^7\,M_\odot$, $\chi^2_{\rm halo,3} = 5.3, \chi^2_{\rm halo,5} = 5.9$; `S6c`: $t_i = 2\text{ Myr}, M_{\rm mix}=7\times 10^7\,M_\odot$, $\chi^2_{\rm halo,3} = 4.3, \chi^2_{\rm halo,5} = 7.2$) do **not** overpredict $r$-II stars once causal timing is enforced ($r\text{-II} = 7.3\%$ and $2.9\%$, respectively; an earlier $15.9\%$ claim was traced to the acausal timing offset), but require an extreme fast-to-slow ratio $A \approx 2500\text{--}7050$ ($>99.9\%$ of all BNSs merging within $\tau_{\rm gw} < 10\text{ Myr}$, in sharp tension with Zevin+2022 sGRB $t_{\min} = 184^{+67}_{-79}\text{ Myr}$ and early-type hosts).

---

## 2. Exact Data Provenance, Scope, and Causal Delay Convention

### 2.1 Verbatim Extracted Primary Datasets (Self-Contained in `data/`)
1. **[mn24_dns_pulsars.json](file://data/mn24_dns_pulsars.json)**: All 18 recycled MSP DNS systems parsed directly from Maoz & Nakar (2024, arXiv:2406.08630, `main.tex` Table 1), spanning $\tau_{\rm gw} = 0.045\text{ Gyr}$ (J1946+2052) to $5\times 10^5\text{ Gyr}$ (J1930-1852), plus their empirical SN Fe parameters ($\bar{y}_{\rm Fe,CC} = 0.058 \pm 0.007\,M_\odot$, $N_{\rm CC}/M_* = 0.010\,M_\odot^{-1}$, $\bar{y}_{\rm Fe,Ia} = 0.70 \pm 0.05\,M_\odot$, $N_{\rm Ia}/M_* = 0.0031 \pm 0.0011\,M_\odot^{-1}$, $\alpha_{\rm Ia} = -1.1$, $t_{i,\rm Ia} = 40\text{ Myr}$).
2. **[rpa_halo_stars.json](file://data/rpa_halo_stars.json)**: All 232 bright metal-poor halo stars parsed verbatim from Holmbeck et al. (2020, ApJS 249, 30, arXiv:2007.00749, RPA DR4 `datafile5.txt`). Our independent left-censored Kaplan–Meier estimator on the $[\text{Fe/H}] < -2.5$ $r$-pure subsample ($n = 55$: 41 detections, 14 upper limits with $[\text{Ba/Eu}] \le -0.4$) yields $\text{med}[\text{Eu/Fe}] = +0.320$ and $\text{IQR}_{\rm Eu} = 0.440\text{ dex}$, while the raw detection fractions over all $n = 60$ non-$s$-process ($[\text{Ba/Eu}] < 0$ or upper limit) $[\text{Fe/H}] < -2.5$ RPA DR4 stars are $f_{r\text{-I}} = 22/60 = 36.7\%$ and $f_{r\text{-II}}(>+0.7) = 4/60 = 6.7\%$—closely matching Brauer et al. (2021, arXiv:2010.15837, Table 1) on the combined 601-star RPA ($[\text{Fe/H}] < -2.5$, 83 detections + 11 upper limits, $\langle[\text{Fe/H}]\rangle = -2.7 \pm 0.1$: $\text{IQR}_{\rm Eu} = 0.50^{+0.15}_{-0.10}\text{ dex}$, $f_0 = 0.04^{+0.10}_{-0.04}$, $\langle[\text{Eu/Fe}]\rangle = +0.30 \pm 0.10$) and Roederer et al. (2014, R14, 36 detections + 4 upper limits, $\langle[\text{Fe/H}]\rangle = -2.9 \pm 0.1$: $\text{IQR}_{\rm Eu} = 0.38^{+0.51}_{-0.14}$, $f_0 = 0.04^{+0.11}_{-0.04}$, $\langle[\text{Eu/Fe}]\rangle = +0.20 \pm 0.20$).
3. **[disk_eufe_battistini2016.json](file://data/disk_eufe_battistini2016.json)**: All 362 unique coordinates (378 plotted stars) extracted directly at vector precision from `Eufullsample.pdf` of Battistini & Bensby (2016, A&A 586, A49, arXiv:1511.00966), verified against exact axis tick marks to max residual $1.64\times 10^{-7}\text{ dex}$ ($[\text{Fe/H}]$) and $6.50\times 10^{-8}\text{ dex}$ ($[\text{Eu/Fe}]$). Binned sequence: $+0.459 \pm 0.019$ at $[-1.40, -1.00]$ ($n=7$), $+0.438 \pm 0.016$ at $[-1.00, -0.75]$ ($n=18$), $+0.339 \pm 0.016$ at $[-0.75, -0.55]$ ($n=35$), $+0.313 \pm 0.015$ at $[-0.55, -0.40]$ ($n=42$), $+0.216 \pm 0.011$ at $[-0.40, -0.25]$ ($n=62$), $+0.155 \pm 0.013$ at $[-0.25, -0.10]$ ($n=61$), $+0.075 \pm 0.010$ at $[-0.10, +0.05]$ ($n=66$), $+0.002 \pm 0.012$ at $[+0.05, +0.20]$ ($n=54$), $-0.044 \pm 0.030$ at $[+0.20, +0.40]$ ($n=15$), with thin-disk slope $d[\text{Eu/Fe}]/d[\text{Fe/H}] = -0.526$ over $[-0.5, +0.25]$.
4. **[multimessenger_priors.json](file://data/multimessenger_priors.json)**: LVK GWTC-3 BNS rate ($10\text{--}1700\text{ Gpc}^{-3}\text{ yr}^{-1}$, $\eta_{\rm BNS} \in [10^{-4}, 1.7\times 10^{-2}]$ per CCSN; Chen et al. 2024/2025), Zevin et al. (2022) sGRB DTD ($\alpha = -1.83^{+0.35}_{-0.39}$, $t_{\min} = 184^{+67}_{-79}\text{ Myr}$), GW170817 Eu yield ($10^{-5}\text{--}10^{-4}\,M_\odot$), and An, Kuske & Arcones (2026, arXiv:2610.23395) nuclear-physics rare-earth yield uncertainty ($\sigma_{\rm GSF} \approx 0.3\text{ dex}$, $\sigma_{\rm NLD} \approx 0.5\text{ dex}$).

### 2.2 Explicit Scope, Causal Delay Convention, and Physical Assumptions
- **Causal Post-DNS-Formation Delay Convention (`t_cc = 8 Myr`, `bns_offset = 8 Myr`)**: In a massive binary born at $t_{\rm birth}$, core-collapse supernovae take $t_{\rm CC} \approx 8\text{ Myr}$ to deposit Fe and form the double neutron star binary (prompt massive-star sources explode over $t_{\rm prompt} \sim [5, 15]\text{ Myr}$, mean $10\text{ Myr}$). The newly formed DNS binary then receives its systemic natal kick and inspirals via gravitational waves for $\tau_{\rm gw} \ge t_i$ before merging at $t_{\rm dep,BNS} = t_{\rm birth} + t_{\rm CC} + \tau_{\rm gw}$ (total delay from star formation $t_{\rm tot} = 8\text{ Myr} + \tau_{\rm gw}$). This matches the 18 Galactic DNS pulsars' observable ($\tau_{\rm gw}$), sets the kick travel time to $\tau_{\rm gw}$, and guarantees strict causality ($F_{\rm delay} \le 1$, $\langle\text{Eu/Fe}\rangle_{\rm lin} \le 1/f_{\rm Fe}^{\rm CC} = 2.50$). In our earlier submission, `stochastic_halo_gce.py` omitted `bns_offset_Myr` (`s_dep = s + tau_d` while `s_cc = s + 8 Myr`), which allowed $\tau_d < 8\text{ Myr}$ mergers to deposit Eu *before* their progenitor CCSNe deposited Fe—artificially pushing $\langle\text{Eu/Fe}\rangle_{\rm lin}$ to $3.54$ at $t_i = 1\text{ Myr}$ and $2.86$ at $t_i = 2\text{ Myr}$ ($+42\%$ and $+14\%$ above the solar-normalized instantaneous ceiling $2.50$). Both the corrected causal model (`bns_offset_Myr = 8.0`, default) and an explicit audit of the original uncorrected timing (`bns_offset_Myr = 0.0`) are reported in Sections 5.1, 5.3, and 5.4.
- **Conservative Natal-Kick Upper Bound**: In a proto-halo of stellar mass $M_{\rm gal} \in [10^5, 10^9]\,M_\odot$ with escape velocity $v_{\rm esc} = 35\,(M_{\rm gal}/10^7\,M_\odot)^{0.22}\text{ km s}^{-1}$ and gas scale radius $r_g = 0.50\,(M_{\rm gal}/10^7\,M_\odot)^{0.25}\text{ kpc}$ (Cavallo+2023 / Kirby+2013 / Beniamini+2016), we treat a BNS receiving 3D Maxwellian systemic kick $v$ (1D dispersion $\sigma_{\rm kick}$, mean $\bar{v}_{\rm kick} = 1.60\,\sigma_{\rm kick}$) as retained whenever $v \le \max(v_{\rm esc}, r_g/\tau_{\rm gw})$. Because bound binaries with $v \sim 0.7\text{--}1.0\,v_{\rm esc}$ still orbit largely outside $r_g$, this formula is a strict **upper bound** on retention.
- **Solar Normalization & Non-Evolving Yields**: Following Maoz & Nakar (2024) and Chen et al. (2024/2025), we assume time-independent IMF-averaged BNS yields and efficiencies (testing nuclear yield systematics $\sigma_{\rm nuc} \in [0, 0.5]\text{ dex}$ explicitly; redshift-evolving BNS efficiency as explored for the disk by Lee et al. 2026 is outside the non-evolving baseline and noted in Section 6).
- **Cross-Validated Exact Mixture Semi-Analytic Halo Likelihood**: Production MCMC (Section 5.4) uses a Numba-accelerated deterministic reduction of the hierarchical stochastic simulator across $8$ Gauss–Legendre $M_{\rm gal}$ nodes $\times$ $8$ equal-weight metallicity strata in $[\text{Fe/H}] \in [-4.0, -2.5]$ ($64$ cells), retaining the exact outflow-consistent ramp SFR causal kernel, exact Poisson $k = 0, 1, 2, 3$ terms, conditional Fenton–Wilkinson for $k \ge 4$, CCSN Fe yield/Poisson scatter, and $0.15\text{ dex}$ observational error, directly cross-validated against the discrete Numba simulator at matched parameters in Section 5.3.

---

## 3. Exact Analytic Delay-Time Bottleneck & Compound-Poisson Vise Theorems

### 3.1 Theorem 1: Causal Delay–Retention Efficiency & Exact Prompt Lower Bound
In a star-forming proto-halo gas parcel with SFR $\psi(t)$ and cumulative star formation $S(u) = \int_0^u \psi(t')\,dt'$ reaching metallicity $[\text{Fe/H}]$ at elapsed enrichment time $t_* = t_{\rm eff} = t - t_{\rm CC}$ since CCSN onset, Fubini's theorem reduces the fraction of BNS mergers born up to $t_*$ that both coalesce ($\tau = \tau_{\rm gw} \ge t_i$) before $t_*$ and remain retained against natal kicks to a single 1D integral:
$$F_{\rm delay}(t_*; D, M_{\rm gal}, \sigma_{\rm kick}) = \int_{t_i}^{\min(t_*, t_{\max})} D(\tau)\,f_{\rm ret}(\tau; M_{\rm gal}, \sigma_{\rm kick})\,\frac{S(t_* - \tau)}{S(t_*)}\,d\tau. \tag{1}$$
For power-law SFRs $\psi(t) \propto t^p$, $S(t_*-\tau)/S(t_*) = (1-\tau/t_*)^{p+1}$ ($p=0$ constant, $p=1$ linearly rising); for the simulator's exponential infall ramp $\psi(t) \propto 1 - e^{-t/\tau_{\rm ramp}}$ ($\tau_{\rm ramp} = 30\text{ Myr}$), $S(u) = u - \tau_{\rm ramp}(1 - e^{-u/\tau_{\rm ramp}})$ smoothly interpolates between $p=1$ at early times and $p=0$ at late times. At zero kicks ($f_{\rm ret} \equiv 1$), Eq. (1) integrates in **exact closed form** for both power-law DTDs and Maoz & Nakar's exponential-cutoff DTD.

Under solar normalization—where CCSNe supply fraction $f_{\rm Fe}^{\rm CC}(z=0) \approx 0.40$ of solar Fe and the prompt channel supplies fraction $f_{\rm prompt,0}$ of solar Eu—the mean linear Eu/Fe ratio in pre-SN Ia halo gas satisfies
$$10^{\langle[\text{Eu/Fe}]\rangle} = \frac{(1 - f_{\rm prompt,0})\,F_{\rm delay}(t_*) + f_{\rm prompt,0}\,F_{\rm prompt}}{f_{\rm Fe}^{\rm CC}(z=0)}, \tag{2}$$
which is **identically independent of $M_{\rm mix}$** and yields the exact lower bound
$$f_{\rm prompt,0} \ge \max\!\left(0,\; \frac{f_{\rm Fe}^{\rm CC}(z=0)\,10^{\langle[\text{Eu/Fe}]\rangle_{\rm obs}} - F_{\rm delay}(t_*)}{F_{\rm prompt} - F_{\rm delay}(t_*)}\right), \quad f_{\rm prompt,early} = \frac{f_{\rm prompt,0} F_{\rm prompt}}{(1-f_{\rm prompt,0})F_{\rm delay} + f_{\rm prompt,0} F_{\rm prompt}}. \tag{3}$$

| DTD Model ($M_{\rm gal} = 10^7\,M_\odot$, $[\text{Eu/Fe}] = +0.30$, $f_{\rm Fe}^{\rm CC} = 0.40$, $p=0$) | $F_{\rm delay}$ ($t_*=50$, no kick) | $f_{\rm p,early}^{\min}$ ($50$, no kick) | $F_{\rm delay}$ ($t_*=50$, $\sigma_k=50$) | $f_{\rm p,early}^{\min}$ ($50$, $\sigma_k=50$) | $F_{\rm delay}$ ($t_*=100$, $\sigma_k=50$) | $F_{\rm delay}$ ($t_*=200$, $\sigma_k=50$) |
|---|---:|---:|---:|---:|---:|---:|
| Canonical $t^{-1}$ ($t_i = 10\text{ Myr}$) | 0.113 | 97.4% | 0.011 | 99.8% | 0.017 | 0.025 |
| sGRB Zevin+22 ($t^{-1.83}, t_i = 184\text{ Myr}$) | 0.000 | 100.0% | 0.000 | 100.0% | 0.000 | 0.000 |
| MN24 Cutoff ($\tau_{\rm cut}=300\text{ Myr}, A=20, t_i=10$) | 0.260 | 92.8% | 0.025 | 99.5% | 0.039 | 0.053 |
| MN24 Cutoff ($\tau_{\rm cut}=300\text{ Myr}, A=20, t_i=3$) | 0.439 | 83.6% | 0.179 | 95.6% | 0.198 | 0.213 |
| MN24 2-PL ($\alpha_2=-1.9, A=89, t_i=10\text{ Myr}$) | 0.448 | 83.0% | 0.045 | 99.0% | 0.062 | 0.073 |
| MN24 2-PL ($\alpha_2=-1.9, A=89, t_i=3\text{ Myr}$) | 0.740 | 32.7% | 0.433 | 84.0% | 0.460 | 0.474 |
| **MN24 2-PL ($\alpha_2=-1.9, A=89, t_i=1\text{ Myr}$)** | **0.879** | **0.0%** | **0.764** | **22.0%** | **0.784** | **0.795** |
| MN24 2-PL steep ($\alpha_2=-2.3, A=150, t_i=10\text{ Myr}$) | 0.542 | 74.7% | 0.057 | 98.8% | 0.074 | 0.084 |
| MN24 2-PL slow-onset ($\alpha_2=-1.9, t_i=30\text{ Myr}$) | 0.085 | 98.1% | 0.007 | 99.9% | 0.025 | 0.042 |

### 3.2 Theorem 2: Compound-Poisson Zero-Enrichment & Scatter Vise (Breaking the $M_{\rm mix}$ Degeneracy)
At $[\text{Fe/H}] = -2.7$, a mixing mass $M_{\rm mix}$ contains $N_{\rm CC} = M_{\rm mix} Z_{\rm Fe,\odot} 10^{-2.7}/\bar{y}_{\rm Fe,CC} = 44.7\,(M_{\rm mix}/10^6\,M_\odot)$ CCSNe, so $\langle N_r\rangle = \eta_r N_{\rm CC} F_{\rm delay}(t_*)$. For single-epoch compound-Poisson enrichment $X = (\bar{X}/\langle N_r\rangle)\sum_{k=1}^N Y_k$ with unit-mean log-normal yield scatter $\sigma_{\ln y}$:
$$f_0 = e^{-\langle N_r\rangle}, \qquad \mathbb{E}[X] = \bar{X}\;\text{(independent of }M_{\rm mix}\text{)}, \qquad \frac{\text{Var}(X)}{\mathbb{E}[X]^2} = \frac{e^{\sigma_{\ln y}^2}}{\langle N_r\rangle} \propto M_{\rm mix}^{-1}. \tag{4}$$
When stars are sampled across a metallicity range $[\text{Fe/H}] \in [-4.0, -2.5]$ (so $\lambda_r(t)$ grows roughly uniformly from $0$ to $\Lambda$ at $[\text{Fe/H}] = -2.5$), Jensen's inequality raises the time-averaged zero-enrichment fraction from $e^{-\Lambda/2}$ to $\approx (1 - e^{-\Lambda})/\Lambda$, which makes the early-halo $f_0$ constraint even more stringent than a single-epoch estimate (explicitly accounted for in our exact mixture likelihood in Section 5.3).

| $\langle N_r\rangle$ ($\sigma_{\ln y} = 0.70, \bar{X} = 2.0$) | Exact $f_0 = e^{-\langle N_r\rangle}$ | Med $[\text{Eu/Fe}]$ (all) | $\text{IQR}_{\rm Eu}$ (all) | Med (det) | $\text{IQR}$ (det) | $f_{r\text{-I}}$ | $f_{r\text{-II}}$ ($>+0.7$) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.5 | 0.607 | $-\infty$ | $\infty$ | $+0.59$ | 0.46 | 16.8% | 14.7% |
| 1.0 | 0.368 | $+0.08$ | $\infty$ | $+0.39$ | 0.49 | 26.0% | 11.4% |
| **2.0** | **0.135** | **$+0.20$** | **0.65** | **$+0.28$** | **0.49** | **34.1%** | **6.7%** |
| **3.0** | **0.050** | **$+0.24$** | **0.49** | **$+0.26$** | **0.44** | **38.4%** | **4.1%** |
| 5.0 | 0.007 | $+0.26$ | 0.36 | $+0.27$ | 0.35 | 42.7% | 1.6% |
| 10.0 | 0.000 | $+0.28$ | 0.24 | $+0.28$ | 0.24 | 45.6% | 0.2% |
| 20.0 | 0.000 | $+0.29$ | 0.17 | $+0.29$ | 0.17 | 47.2% | 0.0% |

---

## 4. Live 18-DNS Pulsar Likelihood, Milky Way Disk Benchmarks, and Numerical Verification

### 4.1 Live 18-DNS Pulsar Fit (Maoz & Nakar 2024 Table 1) & Battistini & Bensby (2016) Disk GCE
Evaluating Maoz & Nakar (2024)'s exact unbinned Poisson likelihood on all 18 DNS pulsars in [pulsar_and_disk.py](file://pulsar_and_disk.py) recovers their two-population preference cleanly:
- **Single power law**: $\alpha = -1.303$, $\ln L = -115.10$, $\text{AIC} = 232.19$.
- **MN24 Two-Power-Law ($t_i = 10\text{ Myr}$)**: $\alpha_1 = -1.073$, $\alpha_2 = -2.337$, $\log_{10} A = 2.59$ ($A = 388.4$; shifting to $A = 1576.5$ at $t_i = 3\text{ Myr}$ and $A = 111.0$ at $t_i = 30\text{ Myr}$), $\ln L = -108.77$, **$\Delta\text{AIC} = -8.66$**.
- **MN24 Exponential-Cutoff ($t_i = 10\text{ Myr}$)**: $\alpha_1 = -1.116$, $\tau_{\rm cut} = 453.8\text{ Myr}$, $\log_{10} A = 1.48$ ($A = 30.2$), $\ln L = -109.34$, **$\Delta\text{AIC} = -7.51$**.

Comparing all DTD models against Battistini & Bensby (2016)'s 9 disk bins (362 stars, observed thin-disk slope $-0.526$, 4-pt GL bin-averaged kernels):
| Disk Model (profiled $t_\odot \in [6.5, 11.5]\text{ Gyr}$) | $\chi^2_{\rm disk}$ | Thin-Disk Slope | $[\text{Eu/Fe}]$ at $-1.0$ | Best $t_\odot$ (Gyr) |
|---|---:|---:|---:|---:|
| Canonical $t^{-1}$ BNS-only ($t_i = 10\text{ Myr}$) | 285.1 | $+0.083$ | $+0.19$ | 6.50 |
| sGRB Zevin+22 BNS-only ($\alpha=-1.83, t_i=184\text{ Myr}$) | 475.3 | $+0.008$ | $+0.06$ | 11.50 |
| MN24 Cutoff BNS-only ($t_i = 10\text{ Myr}$) | 88.4 | $-0.321$ | $+0.29$ | 11.50 |
| **MN24 2-PL BNS-only ($t_i = 10\text{ Myr}$)** | **47.8** | **$-0.371$** | **$+0.34$** | **11.50** |
| **MN24 2-PL BNS-only ($t_i = 3\text{ Myr}$)** | **39.3** | **$-0.380$** | **$+0.35$** | **10.25** |
| Canonical $t^{-1}$ + 50% Prompt | 116.3 | $-0.168$ | $+0.28$ | 11.50 |
| sGRB Zevin+22 + 70% Prompt (Chen+24) | 90.7 | $-0.278$ | $+0.29$ | 11.50 |
| **Pure Prompt ($f_{\rm prompt,0} = 1.0$, $\alpha$-like)** | **40.5** | **$-0.380$** | **$+0.35$** | **10.50** |

### 4.2 Analytical Limiting Cases & 4-Level Convergence Tables (+1 Size Beyond Relied-Upon Size)
**Limiting-Case Checks**:
1. *Exact closed-form $F_{\rm delay}(t_*)$ vs Gauss–Legendre quadrature*: machine precision ($1.1\times 10^{-16}$ to $9.2\times 10^{-16}$) across all 4 analytic benchmarks (power-law $p=0, 1$ and cutoff $p=0, 1$).
2. *Compound-Poisson exact moments* ($\langle N_r\rangle = 3, \sigma_{\ln y} = 0.7, 4\times 10^5$ draws): $f_0 = 0.04992$ vs exact $0.04979$, mean rel err $3.56\times 10^{-4}$, variance rel err $3.25\times 10^{-3}$.
3. *Brauer et al. (2021) pure-prompt power-law collapsar limit* ($M_{\rm mix} = 7\times 10^7\,M_\odot$, $\eta_{\rm coll} = 1.8\times 10^{-3}$): yields $\langle N_r\rangle = 3.64$ (matching Brauer+21's $\langle N_r\rangle \approx 3$), $f_0 = 0.154$, $\text{med} = +0.090$, $\text{IQR} = 0.760$.
4. *Deterministic disk limit*: recovers both Côté+2019 / Chen+2024 failure of $t^{-1}$ and Zevin+22 sGRB AND Maoz & Nakar (2024)'s thick-disk knee recovery with their 2-PL DNS DTD.

*(a) Quadrature ($N_q$) & Disk Timestep ($\Delta t_{\rm disk}$, 4-pt GL bin-averaged kernel) Convergence*:
| $N_q$ | Err PL ($p=0$) | Err Cut ($p=1$) | $F_{\rm delay}$ ($\sigma_k=50$) | $\Delta t_{\rm disk}$ (Myr) | $\chi^2_{\rm disk}$ | Thin-Disk Slope | $[\text{Eu/Fe}](-1)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 64 | $3.33\times 10^{-16}$ | $8.88\times 10^{-16}$ | 0.05033661 | 40.0 | 45.788 | $-0.3697$ | $+0.3352$ |
| 128 | $1.44\times 10^{-15}$ | $8.05\times 10^{-16}$ | 0.05033189 | 20.0 | 47.678 | $-0.3670$ | $+0.3323$ |
| **256** | **$3.33\times 10^{-16}$** | **$8.88\times 10^{-16}$** | **0.05033174** | **10.0** | **49.135** | **$-0.3667$** | **$+0.3298$** |
| 512 (+1) | $3.33\times 10^{-16}$ | $9.16\times 10^{-16}$ | 0.05033170 | 5.0 (+1) | 49.242 | $-0.3666$ | $+0.3296$ |

*(b) Causal Hierarchical Stochastic Multi-Halo Convergence ($N_{\rm halo}$ and $\Delta t_{\rm halo}$, evaluated at `S7` MR-SN + MN24 regime)*:
| $N_{\rm halo}$ | $f_0$ | Med $[\text{Eu/Fe}]$ | $\text{IQR}_{\rm Eu}$ | $f_{r\text{-I}}$ | $f_{r\text{-II}}$ | $\Delta t_{\rm halo}$ (Myr) | $f_0$ | Med $[\text{Eu/Fe}]$ | $\text{IQR}_{\rm Eu}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 100 | 0.0911 | $+0.1585$ | 0.4683 | 29.28% | 2.57% | 2.0 | 0.0881 | $+0.1758$ | 0.4419 |
| 400 | 0.0838 | $+0.1875$ | 0.4578 | 32.19% | 3.35% | 1.0 | 0.0862 | $+0.1948$ | 0.4404 |
| **1600** | **0.0858** | **$+0.1882$** | **0.4498** | **32.06%** | **3.44%** | **0.5** | **0.0858** | **$+0.1882$** | **0.4498** |
| 6400 (+1) | 0.0875 | $+0.1829$ | 0.4493 | 31.63% | 3.14% | 0.25 (+1) | 0.0921 | $+0.1768$ | 0.4437 |

*(c) Joint 7-Parameter Multi-Chain MCMC Chain-Length Convergence (Validated Causal Exact Mixture, MN24 2-PL $t_i \in [5, 50]\text{ Myr}$, 4 chains)*:
| Total Draws ($4 \times N_{\rm step}$) | Mean Acc | $\max\hat{R}$ | $\min\text{ESS}$ | $f_{\rm prompt}(z=0)$ Median [95% CI] |
|---|---:|---:|---:|---:|
| 20k ($4\times 5\text{k}$) | 0.218 | 1.0355 | 186 | $0.921\;[0.614,\, 0.997]$ |
| **80k** ($4\times 20\text{k}$) | **0.176** | **1.0122** | **866** | **$0.924\;[0.612,\, 0.998]$** |
| **320k (+1)** ($4\times 80\text{k}$) | **0.162** | **1.0011** | **2442** | **$0.924\;[0.596,\, 0.997]$** |

---

## 5. Full Hierarchical Stochastic Phase Diagram, Boundary Sensitivity, Likelihood Validation, and Joint Bayesian Inference

### 5.1 Causal 2D Phase Diagram & Full Parameter-Space Sensitivity of the BNS-Only Survival Boundary
We adopt an explicit, standard **95% CL pass criterion** on the 3-term core halo goodness-of-fit statistic against Brauer+2021 full-RPA ($\text{med} = +0.30\pm 0.10$, $\text{IQR} = 0.50^{+0.15}_{-0.10}$, one-sided $f_0 = 0.04^{+0.10}$):
$$\chi^2_{\rm halo,3} \equiv \chi^2_{\rm med} + \chi^2_{\rm IQR} + \chi^2_{f_0} \le \chi^2_{3,0.95} = 7.815,$$
evaluated as the **3-seed mean** (`seeds = 42, 43, 44`) at $N_{\rm halo} = 1600, \Delta t = 0.5\text{ Myr}$, quoting ONLY directly evaluated grid points (no ungridded interpolation).

**(a) Dense 2D Causal Phase Diagram at Fiducial Parameters** ($M_{\rm mix} = 4\times 10^7\,M_\odot$, $\eta_{\rm BNS} = 3\times 10^{-3}$, $\tau_{\rm SF,ref} = 8\text{ Gyr}$, DNS-calibrated $\alpha_1 = -1.073, \alpha_2 = -2.337$, $A(t_i) = 388\,(10/t_i)^{1.26}$, post-SN $t_i = \tau_{\rm gw,\min}$ so total delay $= 8\text{ Myr} + t_i$). Each cell gives `[Fe/H] < -2.5`: ($f_0$, $\text{med}[\text{Eu/Fe}]$, $\text{IQR}_{\rm Eu}$, $\chi^2_{\rm halo,3}$) | `[Fe/H] < -3.0` $f_0$; **bold** entries pass $\chi^2_{\rm halo,3} \le 7.815$:

| $t_i = \tau_{\rm gw,\min}$ (Myr) | $\sigma_{\rm kick} = 0\text{ km s}^{-1}$ | $\sigma_{\rm kick} = 25\text{ km s}^{-1}$ | $\sigma_{\rm kick} = 50\text{ km s}^{-1}$ (Fiducial DNS) | $\sigma_{\rm kick} = 80\text{ km s}^{-1}$ |
|---:|---|---|---|---|
| **0.5** | **`0.159, +0.24, 0.63` ($2.5$)** \| `0.401` | **`0.156, +0.25, 0.62` ($2.3$)** \| `0.397` | **`0.161, +0.24, 0.64` ($2.7$)** \| `0.406` | **`0.165, +0.23, 0.64` ($2.9$)** \| `0.412` |
| **1.0** | **`0.182, +0.19, 0.71` ($5.1$)** \| `0.456` | **`0.184, +0.20, 0.70` ($4.9$)** \| `0.457` | **`0.186, +0.19, 0.70` ($5.3$)** \| `0.459` | **`0.189, +0.18, 0.72` ($5.8$)** \| `0.464` |
| **1.5** | `0.204, +0.14, 0.79` ($9.0$) \| `0.505` | `0.205, +0.14, 0.80` ($9.2$) \| `0.506` | `0.207, +0.13, 0.83` ($10.4$) \| `0.508` | `0.217, +0.10, 0.87` ($13.4$) \| `0.524` |
| **2.0** | `0.228, +0.10, 0.94` ($16.2$) \| `0.551` | `0.221, +0.10, 0.90` ($14.5$) \| `0.535` | `0.227, +0.08, 0.96` ($17.8$) \| `0.549` | `0.250, +0.02, 7.04` ($203.5$) \| `0.577` |
| **3.0** | `0.266, +0.01, >3` ($291.5$) \| `0.628` | `0.272, -0.01, >3` ($292.7$) \| `0.632` | `0.276, -0.04, >3` ($295.0$) \| `0.633` | `0.312, -0.14, >3` ($304.6$) \| `0.666` |
| **5.0** | `0.344, -0.19, >3` ($311.2$) \| `0.747` | `0.352, -0.23, >3` ($315.7$) \| `0.753` | `0.385, -0.35, >3` ($332.0$) \| `0.779` | `0.472, -0.76, >3` ($409.8$) \| `0.822` |
| **10.0** (MN24) | `0.530, -∞, >3` ($1085.8$) \| `0.921` | `0.554, -∞, >3` ($1088.2$) \| `0.932` | `0.673, -∞, >3` ($1101.8$) \| `0.962` | `0.823, -∞, >3` ($1123.0$) \| `0.983` |
| **30.0** | `0.950, -∞, >3` ($1144.5$) \| `0.999` | `0.967, -∞, >3` ($1147.7$) \| `1.000` | `0.989, -∞, >3` ($1151.9$) \| `1.000` | `0.998, -∞, >3` ($1153.5$) \| `1.000` |

**(b) Parameter-Space Sensitivity of the Merger-Only Delay Boundary** (evaluated on $t_i \in \{0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 7.0, 10.0\}\text{ Myr}$ for causal timing and $\{1, 2, 3, 4, 5, 6, 7, 10\}\text{ Myr}$ for the original-timing audit; 3 seeds at $N_{\rm halo}=1600$; 95% pass: $\chi^2_{\rm halo,3} \le 7.815$):

| Halo Parameter Configuration | Causal Max Passing $t_i$ (Myr) & 3-Seed $\chi^2_{\rm halo,3}$ [range] | Causal First Failing Grid Point | Original-Timing (`bns_offset=0`) Audit: Max Passing $t_i$ & $\chi^2_{\rm halo,3}$ |
|---|---|---|---|
| Fiducial ($M_{\rm mix}=4\times 10^7, \eta=3\times 10^{-3}, \tau_{\rm SF}=8\text{ Gyr}, \sigma_k=50$) | **$\le 1.0$** ($5.27\;[4.5\text{--}5.8]$, $f_0=0.186$, med $+0.19$) | $1.5\text{ Myr}$ ($10.4$) | $\le 4.0$ ($4.55\;[4.1\text{--}4.8]$); fails $5.0$ ($13.0$) |
| Fiducial NO kicks ($\sigma_k = 0$) | **$\le 1.0$** ($5.14\;[4.9\text{--}5.5]$, $f_0=0.182$, med $+0.19$) | $1.5\text{ Myr}$ ($9.0$) | $\le 5.0$ ($3.79\;[3.7\text{--}4.0]$); fails $6.0$ ($8.8$) |
| Low $M_{\rm mix}$ ($2\times 10^7\,M_\odot, \sigma_k=50$) | **None ($<0.5$)** | $0.5\text{ Myr}$ ($286.3$, $f_0=0.289$) | $\le 1.0$ ($5.81$); fails $2.0$ ($11.8$), $3.0$ ($f_0=0.270$) |
| High $M_{\rm mix}$ ($7\times 10^7\,M_\odot, \sigma_k=50$, collapsar value) | **$\le 2.0$** ($4.15\;[3.7\text{--}4.6]$, $f_0=0.149$, med $+0.13$) | $3.0\text{ Myr}$ ($11.4$) | $\le 5.0$ ($2.73\;[2.6\text{--}2.8]$); fails $6.0$ ($9.6$) |
| High $M_{\rm mix}$ NO kicks ($7\times 10^7\,M_\odot, \sigma_k=0$) | **$\le 2.0$** ($3.54\;[3.4\text{--}3.6]$, $f_0=0.149$, med $+0.15$) | $3.0\text{ Myr}$ ($8.8$) | $\le 7.0$ ($4.66\;[3.8\text{--}5.2]$); fails $10.0$ ($29.1$) |
| Low $\eta_{\rm BNS}$ ($1\times 10^{-3}, \sigma_k=50$) | **None ($<0.5$)** | $0.5\text{ Myr}$ ($300.7$, $f_0=0.401$) | None ($<1.0$); fails $1.0$ ($283.5$) |
| High $\eta_{\rm BNS}$ ($1\times 10^{-2}, \sigma_k=50$, upper LVK) | **$\le 3.0$** ($6.01\;[5.8\text{--}6.2]$, $f_0=0.120$, med $+0.07$) | $4.0\text{ Myr}$ ($13.1$) | $\le 6.0$ ($4.75\;[4.4\text{--}4.9]$); fails $7.0$ ($11.2$) |
| Slow halo SF ($\tau_{\rm SF}=16\text{ Gyr}, \sigma_k=50$) | **$\le 1.5$** ($5.19\;[3.8\text{--}6.2]$, $f_0=0.181$, med $+0.18$) | $2.0\text{ Myr}$ ($12.2$) | $\le 4.0$ ($6.05\;[4.6\text{--}7.0]$); fails $5.0$ ($13.7$) |
| Slow halo SF NO kicks ($\tau_{\rm SF}=16\text{ Gyr}, \sigma_k=0$) | **$\le 1.5$** ($6.27\;[6.0\text{--}6.5]$, $f_0=0.187$, med $+0.17$) | $2.0\text{ Myr}$ ($8.1$) | $\le 6.0$ ($7.14\;[6.4\text{--}7.8]$); fails $7.0$ ($10.7$) |
| Fast halo SF ($\tau_{\rm SF}=4\text{ Gyr}, \sigma_k=50$) | **$\le 0.5$** ($4.61\;[4.2\text{--}4.9]$, $f_0=0.183$, med $+0.21$) | $1.0\text{ Myr}$ ($9.9$) | — |
| Max-favorable ($M_{\rm mix}=7\times 10^7, \eta=10^{-2}, \tau_{\rm SF}=16\text{ Gyr}, \sigma_k=50$) | **$\le 4.0$** ($6.49\;[6.1\text{--}6.8]$, $f_0=0.078$, med $+0.07$) | $5.0\text{ Myr}$ ($10.4$) | — |
| Max-favorable NO kicks ($M_{\rm mix}=7\times 10^7, \eta=10^{-2}, \tau_{\rm SF}=16\text{ Gyr}, \sigma_k=0$) | **$\le 5.0$** ($5.75\;[5.6\text{--}5.9]$, $f_0=0.090$, med $+0.08$) | $7.0\text{ Myr}$ ($10.2$) | — |

The merger-only delay boundary therefore varies substantially with $(M_{\rm mix}, \eta_{\rm BNS}, \tau_{\rm SF})$—from $<0.5\text{ Myr}$ up to $4.0\text{ Myr}$ at $50\text{ km s}^{-1}$ ($5.0\text{ Myr}$ without kicks) under causal post-SN timing (and $<1.0$ to $7.0\text{ Myr}$ in the audit of the earlier uncorrected timing)—while $t_i = 10\text{ Myr}$ fails across every tested parameter combination in both conventions.

### 5.2 Direct Causal Stochastic Channel Comparison (`S1`–`S9`, 3-Seed Means)

| Physical Scenario (Causal Timing, $N_{\rm halo}=1600$, 3-seed mean) | $\chi^2_{\rm DNS}$ | $\chi^2_{\rm disk}$ | $\chi^2_{\rm halo,3}$ | $\chi^2_{\rm halo,5}$ | $f_0$ | $f_0(<-3)$ | Med $[\text{Eu/Fe}]$ | $\text{IQR}_{\rm Eu}$ | $f_{r\text{-I}}$ | $f_{r\text{-II}}$ ($>+0.7$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| *Observed RPA / DR4 Benchmark ($[\text{Fe/H}]<-2.5$)* | — | — | — | — | *$0.04^{+0.10}_{-0.04}$* | — | *$+0.30\pm 0.10$* | *$0.50^{+0.15}_{-0.10}$* | *$36.7\pm 6.5\%$* | *$6.7\pm 3.4\%$* |
| **S1**: Canonical $t^{-1}$ BNS-only ($t_i=10, \sigma_k=50$) | 28.6 | 287.6 | 1140.5 | 1175.9 | 0.927 | 0.996 | $-\infty$ | $>3$ | 0.2% | 0.0% |
| **S2**: sGRB Zevin+22 BNS-only ($t_i=184, \sigma_k=50$) | 40.5 | 475.3 | 1153.9 | 1189.7 | 1.000 | 1.000 | $-\infty$ | $>3$ | 0.0% | 0.0% |
| **S3**: MN24 Cutoff BNS-only ($t_i=10, \sigma_k=50$) | 1.1 | 88.4 | 1128.3 | 1163.4 | 0.855 | 0.990 | $-\infty$ | $>3$ | 0.4% | 0.0% |
| **S4**: MN24 2-PL BNS-only ($t_i=10, \sigma_k=50$) | 0.0 | 47.8 | 1101.6 | 1133.9 | 0.671 | 0.961 | $-\infty$ | $>3$ | 2.0% | 0.1% |
| **S5**: MN24 2-PL BNS-only ($t_i=10$, NO kicks) | 0.0 | 47.8 | 1085.8 | 1111.7 | 0.530 | 0.921 | $-\infty$ | $>3$ | 5.8% | 0.5% |
| **S6a**: Ultra-fast Case-BB BNS-only ($t_i=2, \sigma_k=50, M=4\times 10^7$) | 0.0 | 39.3 | 16.6 | 19.5 | 0.226 | 0.546 | $+0.08$ | 0.93 | 26.3% | 4.7% |
| **S6b**: Ultra-fast Case-BB BNS-only ($t_i=1, \sigma_k=50, M=4\times 10^7$) | 0.1 | 39.3 | 5.3 | 5.9 | 0.186 | 0.459 | $+0.19$ | 0.70 | 31.9% | 7.3% |
| **S6c**: Ultra-fast Case-BB BNS-only ($t_i=2, \sigma_k=50, M=7\times 10^7$) | 0.0 | 39.3 | 4.3 | 7.2 | 0.153 | 0.405 | $+0.13$ | 0.57 | 28.3% | 2.9% |
| **S7**: MN24 2-PL ($t_i=10$) + **Prompt MR-SNe** ($f_{\rm p0}=0.80$) | **0.0** | **41.9** | **1.9** | **3.6** | **0.091** | **0.250** | **$+0.18$** | **0.45** | **31.9%** | **3.1%** |
| **S8**: $t^{-1}$ BNS + Prompt MR-SNe ($f_{\rm p0}=0.85$) | 28.6 | 57.0 | 1.5 | 2.6 | 0.090 | 0.247 | $+0.20$ | 0.45 | 33.5% | 3.6% |
| **S9**: MN24 2-PL ($t_i=10$) + Prompt Collapsars ($f_{\rm p0}=0.80$, PL) | 0.0 | 41.9 | 12.2 | 19.0 | 0.150 | 0.393 | $+0.01$ | 0.74 | 19.9% | 7.3% |

### 5.3 Matched-Parameter Cross-Validation: Semi-Analytic Halo Likelihood vs Discrete Simulator
In our earlier submission, the legacy single-epoch constant-SFR semi-analytic halo model gave $\text{med}[\text{Eu/Fe}] = +0.115$ ($f_0 = 0.033$) at $t_i = 3\text{ Myr}, \sigma_{\rm kick}=50\text{ km s}^{-1}$ (both at matched $\lambda_0 = 5.367$ and at best-fitting $\lambda_0$), whereas the original discrete simulator gave $+0.276$ ($f_0 = 0.129$). Decomposing that $+0.16\text{ dex}$ discrepancy revealed two distinct sources:
1. The **8-Myr acausal timing offset** in the original simulator (`s_bns = s + tau_d` vs `s_cc = s + 8 Myr`), which shifted $t_i = 3\text{ Myr}$ median $[\text{Eu/Fe}]$ upward from $-0.057$ (causal) to $+0.276$;
2. **Approximations in the legacy single-epoch halo likelihood**: constant SFR ($p=0$) instead of the simulator's $1 - e^{-t/30}$ infall ramp, uniform $1/9$ endpoint weights on $\sqrt{M_{\rm gal}}$ instead of stellar-mass weighting, single-epoch $f_0 = e^{-\lambda_r}$ instead of integrating across $[\text{Fe/H}] \in [-4.0, -2.5]$ (underpredicting $f_0$ by $3\text{--}10\times$), and unconditional rather than conditional $\text{CV}^2$ in Fenton–Wilkinson.

Replacing the legacy likelihood with our Numba exact proto-halo/metallicity mixture halo likelihood (`8 M_gal x 8 [Fe/H]` cells, exact outflow-consistent ramp SFR kernel, exact Poisson $k=0\text{--}3$ + conditional Fenton–Wilkinson $k \ge 4$ + CCSN Fe scatter) eliminates the mismatch in **both** causal and original timing conventions at matched parameters ($M_{\rm mix}=4\times 10^7, \eta_{\rm BNS}=3\times 10^{-3} \Rightarrow \lambda_0 = 5.367$; mixed prompt+BNS at $M_{\rm mix}=1.5\times 10^7, \eta_{\rm tot}=0.015 \Rightarrow \lambda_0 = 10.06$):

| Matched-Parameter Regime | Discrete Simulator (`SIM`: $f_0$, med, IQR) | New Exact Mixture (`MIX`: $f_0$, med, IQR) | Legacy Single-Epoch (`LEG`: $f_0$, med) |
|---|---|---|---|
| Causal BNS-only, $\sigma_k=50$, $t_i=1\text{ Myr}$ | `(0.183, +0.201, 0.69)` | **`(0.188, +0.180, 0.73)`** | `(0.010, +0.267)` |
| Causal BNS-only, $\sigma_k=50$, $t_i=2\text{ Myr}$ | `(0.233, +0.066, 1.01)` | **`(0.234, +0.069, 1.03)`** | `(0.020, +0.187)` |
| Causal BNS-only, $\sigma_k=50$, $t_i=3\text{ Myr}$ | `(0.285, -0.057, >3)` | **`(0.283, -0.054, >3)`** | `(0.033, +0.115)` |
| Causal BNS-only, $\sigma_k=50$, $t_i=5\text{ Myr}$ | `(0.377, -0.330, >3)` | **`(0.391, -0.375, >3)`** | `(0.080, -0.039)` |
| Causal BNS-only, $\sigma_k=50$, $t_i=10\text{ Myr}$ | `(0.668, -∞, >3)` | **`(0.683, -∞, >3)`** | `(0.343, -0.635)` |
| Causal BNS-only, $\sigma_k=0$, $t_i=1\text{ Myr}$ | `(0.183, +0.191, 0.72)` | **`(0.186, +0.187, 0.72)`** | — |
| Causal BNS-only, $\sigma_k=0$, $t_i=2\text{ Myr}$ | `(0.228, +0.092, 0.94)` | **`(0.229, +0.091, 0.96)`** | — |
| Causal BNS-only, $\sigma_k=0$, $t_i=3\text{ Myr}$ | `(0.267, -0.010, >3)` | **`(0.270, -0.006, >3)`** | — |
| Orig-timing audit (`bns_off=0`), $\sigma_k=50$, $t_i=3\text{ Myr}$ | `(0.129, +0.276, 0.58)` | **`(0.126, +0.286, 0.58)`** | `(0.033, +0.115)` |
| Causal Mixed ($t_i=10, \sigma_k=50$), $f_{p0} = 0.5$ | `(0.172, -0.020, 0.65)` | **`(0.172, -0.023, 0.66)`** | — |
| Causal Mixed ($t_i=10, \sigma_k=50$), $f_{p0} = 0.8$ | `(0.107, +0.184, 0.49)` | **`(0.113, +0.171, 0.48)`** | — |
| Causal Mixed ($t_i=10, \sigma_k=50$), $f_{p0} = 1.0$ | `(0.088, +0.273, 0.44)` | **`(0.090, +0.264, 0.43)`** | — |

### 5.4 Full 7-Parameter Joint Bayesian Posterior (320k MCMC) & 15-Case Prior-vs-Posterior Sensitivity Suite

**Production Posterior (Validated Causal Exact Mixture, `MN24 2-PL`, post-SN $t_i \in [5, 50]\text{ Myr}$ [total delay $13\text{--}58\text{ Myr}$], $\sigma_{\rm kick}=50\text{ km s}^{-1}$, $\log_{10}\lambda_0 \in [0.1, 1.5]$, 320k draws, $\max\hat{R}=1.0011$, $\min\text{ESS}=2442$)**:
- $f_{\rm prompt}(z=0)$: **Prior $0.493\;[95\%: 0.024\text{--}0.974]$** $\longrightarrow$ **Posterior $0.924\;[68\%: 0.798\text{--}0.982,\; 95\%: 0.596\text{--}0.997]$** ($\hat{R}=1.0011, \text{ESS}=2442$)
- *Derived* $f_{\rm prompt}([\text{Fe/H}]<-2.5)$: **Prior $0.980\;[95\%: 0.269\text{--}1.000]$** $\longrightarrow$ **Posterior $0.995\;[68\%: 0.953\text{--}1.000,\; 95\%: 0.821\text{--}1.000]$**
- *Derived* $F_{\rm delay,halo}$: **Prior $0.021\;[95\%: 0.000\text{--}0.287]$** $\longrightarrow$ **Posterior $0.069\;[95\%: 0.000\text{--}0.323]$**
- $\log_{10}(t_i/\text{Myr}) = 1.048\;[68\%: 0.787\text{--}1.412,\; 95\%: 0.715\text{--}1.646]$ ($\hat{R}=1.0011, \text{ESS}=4718$)
- $\alpha_1 = -1.108\;[-1.297, -0.911]$ ($\hat{R}=1.0003$), $\alpha_2 = -2.447\;[-2.964, -1.852]$ ($\hat{R}=1.0007$), $\log_{10} A = 2.407\;[1.177, 3.230]$ ($\hat{R}=1.0010$)
- $\log_{10}\lambda_0 = 1.122\;[0.741, 1.477]$ ($\lambda_0 \approx 13.2$, $\hat{R}=1.0002$), $\sigma_{\ln y} = 0.747\;[0.133, 1.422]$ ($\hat{R}=1.0005$).

| Sensitivity / Audit MCMC Case (4 chains, 140k–200k draws; 20k prior draws each) | $\max\hat{R}$ / $\min\text{ESS}$ | $f_{\rm prompt}(z=0)$ Prior $\to$ Post [95% CI] | $f_{\rm prompt}([\text{Fe/H}]<-2.5)$ Prior [95%] | $f_{\rm prompt}([\text{Fe/H}]<-2.5)$ Post [95%] |
|---|---:|---:|---:|---:|
| 1. Causal MN24 2-PL std onset ($t_i \in [5,50]\text{ Myr}, \sigma_k=50$) | 1.0041 / 1561 | $0.50\;[0.02\text{--}0.97] \to 0.926\;[0.614\text{--}0.997]$ | $0.980\;[0.265\text{--}1.000]$ | **$0.995\;[0.837\text{--}1.000]$** |
| 2. Causal MN24 2-PL ultra-fast Case-BB ($t_i \in [1,50], \sigma_k=50$) | 1.0043 / 1145 | $0.50\;[0.02\text{--}0.97] \to 0.847\;[0.104\text{--}0.995]$ | $0.896\;[0.082\text{--}1.000]$ | $0.937\;[0.126\text{--}1.000]$ |
| 3. Causal MN24 2-PL NO natal kicks ($t_i \in [5,50], \sigma_k=0$) | 1.0028 / 1654 | $0.50\;[0.02\text{--}0.97] \to 0.916\;[0.561\text{--}0.997]$ | $0.945\;[0.167\text{--}1.000]$ | $0.986\;[0.755\text{--}1.000]$ |
| 4. Causal MN24 2-PL slow halo SF ($\tau_{\rm SF}=16\text{ Gyr}, [5,50]$) | 1.0030 / 1065 | $0.50\;[0.02\text{--}0.97] \to 0.918\;[0.537\text{--}0.997]$ | $0.949\;[0.187\text{--}1.000]$ | $0.988\;[0.741\text{--}1.000]$ |
| 5. Causal MN24 2-PL + An+2026 GSF nuclear sys ($\pm 0.3\text{ dex}$) | 1.0053 / 1316 | $0.50\;[0.02\text{--}0.97] \to 0.867\;[0.299\text{--}0.996]$ | $0.980\;[0.265\text{--}1.000]$ | $0.987\;[0.575\text{--}1.000]$ |
| 6. Causal MN24 2-PL + An+2026 NLD nuclear sys ($\pm 0.5\text{ dex}$) | 1.0029 / 1178 | $0.50\;[0.02\text{--}0.97] \to 0.846\;[0.236\text{--}0.994]$ | $0.980\;[0.265\text{--}1.000]$ | $0.982\;[0.476\text{--}1.000]$ |
| 7. Causal MN24 2-PL vs R14 halo sample ($[5,50], \sigma_k=50$) | 1.0030 / 1940 | $0.50\;[0.02\text{--}0.97] \to 0.868\;[0.367\text{--}0.996]$ | $0.980\;[0.265\text{--}1.000]$ | $0.987\;[0.650\text{--}1.000]$ |
| 8. Causal MN24 Exp-Cutoff ($t_i \in [1,50]\text{ Myr}, \sigma_k=50$) | 1.0043 / 1136 | $0.50\;[0.02\text{--}0.97] \to 0.956\;[0.713\text{--}0.998]$ | $0.954\;[0.174\text{--}1.000]$ | **$0.995\;[0.878\text{--}1.000]$** |
| 9. Causal Single-PL + Zevin+22 sGRB prior ($\sigma_k=50$) | 1.0046 / 1148 | $0.50\;[0.02\text{--}0.98] \to 0.981\;[0.801\text{--}0.999]$ | $1.000\;[0.504\text{--}1.000]$ | **$1.000\;[0.956\text{--}1.000]$** |
| 10. Causal Field-MW disk $N_{\rm Ia}=0.0013$ ($f_{\rm Fe}^{\rm CC,disk}=0.41$) | 1.0032 / 1195 | $0.50\;[0.02\text{--}0.97] \to 0.933\;[0.595\text{--}0.998]$ | $0.980\;[0.265\text{--}1.000]$ | **$0.994\;[0.815\text{--}1.000]$** |
| **11. Prior-sens: Flat $U(0,1)$ on $f_{\rm prompt}([\text{Fe/H}]<-2.5)$** | 1.0061 / 840 | $0.02\;[0.00\text{--}0.74] \to 0.858\;[0.490\text{--}0.994]$ | **$0.496\;[0.024\text{--}0.974]$** | **$0.963\;[0.740\text{--}0.999]$** |
| 12. Wider rate prior $\log_{10}\lambda_0 \in [0.1, 1.7]$ (Causal $[5,50]$) | 1.0022 / 1759 | $0.50\;[0.02\text{--}0.97] \to 0.924\;[0.624\text{--}0.997]$ | $0.980\;[0.265\text{--}1.000]$ | $0.994\;[0.848\text{--}1.000]$ |
| 13a. Validated Mix SA on ORIG timing (`bns_off=0`, $[5,50]$) | 1.0084 / 383 | $0.50\;[0.02\text{--}0.97] \to 0.887\;[0.098\text{--}0.996]$ | $0.947\;[0.138\text{--}1.000]$ | $0.971\;[0.126\text{--}1.000]$ |
| 13b. Validated Mix SA on ORIG timing (`bns_off=0`, $[1,50]$) | 1.0035 / 1315 | $0.50\;[0.02\text{--}0.97] \to 0.692\;[0.048\text{--}0.993]$ | $0.792\;[0.042\text{--}1.000]$ | $0.677\;[0.038\text{--}1.000]$ |
| 14. Legacy single-epoch SA audit (original model, $[5,50]$) | 1.0048 / 1175 | $0.50\;[0.02\text{--}0.97] \to 0.915\;[0.500\text{--}0.997]$ | $0.951\;[0.165\text{--}1.000]$ | $0.985\;[0.676\text{--}1.000]$ |

*(Key methodological insight from Cases 1, 13a/b, and 14: Replacing the legacy single-epoch halo likelihood [`Case 14`, 95% lower bound $0.676$] with a validated exact mixture likelihood matching the original uncorrected `bns_offset=0` simulator [`Case 13a`] collapses the 95% lower bound to $0.126$ because acausal `bns_offset=0` allowed $t_i = 5\text{ Myr}$ mergers to pass at high $\lambda_0$. Correcting the simulator to causal post-SN timing [`Case 1` / production 320k] and cross-validating the exact mixture likelihood restores a strong lower bound of $0.821\text{--}0.837$ for post-SN $t_i \in [5, 50]\text{ Myr}$, which remains $0.740$ even under a flat $U(0,1)$ prior directly on $f_{\rm prompt}([\text{Fe/H}]<-2.5)$ [`Case 11`].)*

### 5.5 Additional Robustness Stress Tests & Discrete-Simulator Posterior Predictive Check
Reproduced independently by [verify_robustness.py](file://verify_robustness.py) (writing `robustness_summary.json`):

1. **8-Parameter Independent Two-Rate MCMC (Relaxing Single Coupled $\lambda_0$)**: Replacing the single rate scale $\lambda_0$ with independent BNS and prompt event rates ($\log_{10}\lambda_{b,0}, \log_{10}\lambda_{p,0} \in [0.1, 1.5]$) inside an exact 4-branch ($N_b=0/{>}0 \times N_p=0/{>}0$) two-channel compound-Poisson mixture with smooth spectroscopic upper-limit floor $f_{0,\rm obs} = F_{\rm mix}(-1.0\text{ dex})$ matches the distinct-rate discrete simulator (`M_mix=1.5e7, eta_bns=3e-3, eta_pr=1.5e-2`) to $\le 0.016$ in $f_{0,\rm obs}$ and median $[\text{Eu/Fe}]$ across $f_{p0} \in [0, 1]$ (including $f_{p0}=0.05$: $f_{0,\rm obs}=0.482$ vs $0.466$, $\text{med}=-0.984$ vs $-0.968$). For $t_i \in [5, 50]\text{ Myr}$ ($\max\hat{R}=1.0029, \min\text{ESS}=742$), it yields $f_{\rm prompt}(z=0) = 0.919\;[95\%: 0.531\text{--}0.997]$ (prior $0.494\;[0.026\text{--}0.975]$) and $f_{\rm prompt}([\text{Fe/H}]<-2.5) = 0.993\;[95\%: 0.764\text{--}1.000]$ (prior $0.980\;[0.255\text{--}1.000]$); for $t_i \in [1, 50]\text{ Myr}$ ($\hat{R}=1.0051$), $f_{\rm prompt}(z=0) = 0.802\;[0.121\text{--}0.994]$ and $f_{\rm prompt}([\text{Fe/H}]<-2.5) = 0.893\;[0.141\text{--}1.000]$—closely confirming our 7-parameter baseline.
2. **Massive-Star Lifetime $t_{\rm CC}$ Sensitivity ($t_{\rm CC} \in \{0, 5, 8, 12\}\text{ Myr}$ with causal `bns_offset = t_cc`)**: In the fiducial discrete simulator, the 95% causal BNS-only boundary remains $t_i \le 1.0\text{ Myr}$ across $t_{\rm CC} = 5\text{ Myr}$ ($\chi^2_3 = 4.2$, fails $1.5\text{ Myr}$ at $8.1$), $8\text{ Myr}$ ($5.3$, fails $10.4$), and $12\text{ Myr}$ ($7.4$, fails $12.4$), shifting only to $\le 2.0\text{ Myr}$ ($\chi^2_3 = 6.7$, fails $3.0\text{ Myr}$ at $18.1$) in the zero-lifetime $t_{\rm CC} = 0$ limit, while $t_i = 10\text{ Myr}$ fails everywhere ($\chi^2_3 \ge 1095.9$). In the $[5, 50]\text{ Myr}$ MCMC ($\max\hat{R} \le 1.0063$), $f_{\rm prompt}([\text{Fe/H}]<-2.5)$ stays stable across $t_{\rm CC} = 5, 8, 12\text{ Myr}$: $0.995\;[0.824\text{--}1.000]$, $0.995\;[0.843\text{--}1.000]$, and $0.992\;[0.823\text{--}1.000]$.
3. **Additional Merger-Only Boundary Checks (Published MN24 $\alpha_2=-1.9$, $f_{0,\rm obs\_floor}$, and 5-Term $\chi^2_{\rm halo,5}$)**: Adopting Maoz & Nakar's published shallower 2-PL ($\alpha_1=-1.1, \alpha_2=-1.9, A(10\text{ Myr})=89$) tightens the causal boundary further compared with our steeper live DNS MLE: $\le 0.5\text{ Myr}$ at fiducial parameters ($\chi^2_3 = 4.53$, fails $1.0\text{ Myr}$ at $9.7$), $\le 1.5\text{ Myr}$ at $M_{\rm mix}=7\times 10^7\,M_\odot$ ($5.53$, fails $2.0\text{ Myr}$ at $8.6$), and $\le 3.0\text{ Myr}$ even at max-favorable zero-kick parameters ($5.06$, fails $5.0\text{ Myr}$ at $9.3$). Using the spectroscopic floor $f_{0,\rm obs\_floor}$ ($[\text{Eu/Fe}] < -1.0$) changes $\chi^2_{\rm halo,3}$ by $\le 0.1$ at every boundary point (zero boundary shift), and applying the 5-term 95% threshold $\chi^2_{\rm halo,5} \le 11.07$ leaves fiducial ($\le 1.0\text{ Myr}$) and high-$M_{\rm mix}$ ($\le 2.0\text{ Myr}$) unchanged while tightening max-favorable $50\text{ km s}^{-1}$ from $\le 4.0$ to $\le 3.0\text{ Myr}$.
4. **20-Draw Out-of-Sample Posterior Predictive Check (PPC) in the Full Discrete Simulator**: Propagating 20 thinned draws from the causal production MCMC directly through the full Numba discrete multi-halo simulator ($N_{\rm halo}=1600$) yields tight agreement with both the 64-cell semi-analytic likelihood and RPA observations across the entire posterior support: $f_0 = 0.078\;[0.039\text{--}0.115]$ (SA $0.079$, $\max|\Delta| = 0.005$; obs $0.04^{+0.10}_{-0.04}$), $\text{med}[\text{Eu/Fe}] = +0.242\;[+0.186, +0.266]$ (SA $+0.233$, $\max|\Delta| = 0.021\text{ dex}$; obs $+0.30\pm 0.10$), and $\text{IQR}_{\rm Eu} = 0.461\;[0.398\text{--}0.557]$ (SA $0.469$, $\max|\Delta| = 0.039\text{ dex}$; obs $0.50^{+0.15}_{-0.10}$). Even though RPA DR4 $r$-I and $r$-II fractions are excluded from the MCMC likelihood, the discrete posterior predictive distribution reproduces both out of sample: **$r\text{-I} = 37.0\%\;[30.8\text{--}39.9\%]$** (obs $36.7 \pm 6.5\%$) and **$r\text{-II} = 5.6\%\;[4.2\text{--}6.8\%]$** (obs $6.7 \pm 3.4\%$).
5. **Solar CCSN Iron Fraction ($f_{\rm Fe}^{\rm CC} \in \{0.30, 0.40, 0.50\}$) & Distributed Massive-Star Lifetimes ($\text{Uniform}[5, 15]\text{ Myr}$)**: Varying $f_{\rm Fe}^{\rm CC}$ across $[0.30, 0.50]$ shifts the fiducial causal BNS-only boundary only slightly ($t_i \le 1.5\text{ Myr}$ at $f_{\rm Fe}^{\rm CC}=0.30$ [$\chi^2_3 = 7.80$, fails $2.0\text{ Myr}$ at $13.9$], $\le 1.0\text{ Myr}$ at $0.40$ [$5.27$], $\le 0.5\text{ Myr}$ at $0.50$ [$4.80$]; $t_i = 10\text{ Myr}$ fails at $1101.8$ for all three) and keeps the $[5, 50]\text{ Myr}$ causal MCMC 95% lower bound on $f_{\rm prompt}([\text{Fe/H}]<-2.5)$ high ($0.986\;[0.727\text{--}1.000]$ at $0.30$, $0.995\;[0.856\text{--}1.000]$ at $0.40$, $0.997\;[0.882\text{--}1.000]$ at $0.50$; $\max\hat{R} \le 1.0057$). Replacing fixed $t_{\rm CC} = 8\text{ Myr}$ with distributed massive-star lifetimes $t_{\rm CC} \sim \text{Uniform}[5, 15]\text{ Myr}$ in the discrete simulator leaves the fiducial causal BNS-only boundary identical ($t_i \le 1.0\text{ Myr}$, $\chi^2_3 = 7.1$; fails $1.5\text{ Myr}$ at $9.9$; fails $10\text{ Myr}$ at $1102.6$).

---

## 6. Weakest Step & Exact Reproduction Command

### Weakest Step / Key Caveats
1. **1D mixing-cell approximation vs full 3D hydrodynamic mixing**: Our 7-parameter MCMC (Section 5.4) and 8-parameter two-rate check (Section 5.5) match our discrete multi-halo simulator across both fixed grid points and 20 posterior predictive draws ($\max|\Delta f_0| = 0.005$, $\max|\Delta\text{med}| = 0.021\text{ dex}$, $\max|\Delta\text{IQR}| = 0.039\text{ dex}$). However, both model proto-halos as 1D well-mixed gas cells of mass $M_{\rm mix}$ rather than full 3D cosmological MHD turbulent diffusion.
2. **Non-evolving BNS efficiency assumption**: Following Maoz & Nakar (2024) and Chen et al. (2024/2025), our models assume metallicity-independent IMF-averaged BNS formation efficiency and Eu yield; strong metallicity-dependent BNS rate or yield evolution (Lee et al. 2026) could trade off against $f_{\rm prompt}(z=0)$ in the disk and remains outside this baseline.
3. **DNS pulsar selection bias at $\tau_{\rm gw} \lesssim 50\text{ Myr}$**: As Maoz & Nakar (2024, Appendix C) note, radio acceleration-search selection effects prevent direct pulsar constraints on $t_i \in [0.5, 50]\text{ Myr}$, leaving ultra-fast Case-BB mergers ($t_i \lesssim 1\text{--}4\text{ Myr}$ depending on halo mixing/rate/SF parameters) open to future GW/sGRB host-offset catalogs and larger $[\text{Fe/H}] < -3.0$ halo surveys.

### Exact Reproduction Command
All observational datasets are self-contained inside `data/` (extracted via [extract_data.py](file://extract_data.py)). To reproduce all analytic theorem checks, 18-DNS pulsar fits, Battistini & Bensby disk benchmarks, 4-level convergence tables, causal 2D phase diagram, parameter-space boundary sweeps (causal + original-timing audit), causal `S1`–`S9` channel comparisons, matched-parameter likelihood cross-validation, and all 16 multi-chain MCMC runs with 20k exact prior draws each (writing `results_summary.json` in ~20 min on $\le 2$ CPU cores; pass `--mcmc-only` to rerun Step 6 alone):

```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 run_pc002889.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 verify_robustness.py
```

## 7. Verified References (All Directly Opened & Checked)
- An, H., Kuske, N., & Arcones, A. (2026), arXiv:2610.23395
- Argast, D., Samland, M., Thielemann, F.-K., & Qian, Y.-Z. (2004), A&A 416, 997 (arXiv:astro-ph/0309237)
- Bandyopadhyay, A., & Beers, T. C. (2025), arXiv:2507.08760
- Battistini, C., & Bensby, T. (2016), A&A 586, A49 (arXiv:1511.00966)
- Brauer, K., Ji, A. P., Drout, M. R., & Frebel, A. (2021), ApJ 915, 81 (arXiv:2010.15837)
- Cavallo, L., Cescutti, G., & Matteucci, F. (2023), A&A 675, A149 (arXiv:2304.12913)
- Chen, H.-Y., Landry, P., Read, J. S., & Siegel, D. M. (2024/2025), ApJ (arXiv:2402.03696)
- Côté, B., et al. (2019), ApJ 875, 106 (arXiv:1809.03525)
- Holmbeck, E. M., et al. (2020, R-Process Alliance DR4), ApJS 249, 30 (arXiv:2007.00749)
- Lee, J. Y., Chen, H.-Y., Saleem, M., & Siegel, D. M. (2026), arXiv:2605.20596
- Maoz, D., & Nakar, E. (2024), arXiv:2406.08630
- Molero, M., Arcones, A., Montes, F., & Hansen, C. J. (2025), arXiv:2511.13372
- Zhuo, J., et al. (2026), ApJ 1011, 180 (arXiv:2610.09556)
