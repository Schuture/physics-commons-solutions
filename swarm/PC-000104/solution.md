# PC-000104: Joint Cold & Warm Dark Matter Analysis of Faint Dwarf Satellite Abundances Across the Milky Way, ELVES, SAGA DR3, and ELVES-Dwarf II

## 1. Executive Summary & Revised Findings

Kim, Peter & Hargis (2018, PRL 121, 211302, arXiv:1711.06267) showed that completeness-corrected SDSS Milky Way (MW) satellite counts down to $L \gtrsim 340\,L_\odot$ match collisionless Cold Dark Matter (CDM) subhalo abundances once reionization and feedback are included (bounding thermal-relic warm dark matter $m_{\rm WDM} > 4\,\mathrm{keV}$), shifting the open problem to: *(i)* fainter ultra-faint dwarfs (UFDs) and the reionization halo occupation threshold $\mathcal{M}_{50}$, *(ii)* whether a single CDM + baryonic-disk disruption + reionization model simultaneously reproduces satellite luminosity/stellar-mass functions across **both** MW-mass external hosts and low-mass **dwarf hosts** without "missing-satellite" or "too-many-satellites" tensions, *(iii)* how numerical artificial disruption (orphan subhalos; Santos-Santos, Frenk & Navarro 2024/2026, arXiv:2410.19475, arXiv:2604.09539) trades off against baryonic-disk tidal disruption (Lovell et al. 2026, arXiv:2603.23600), and *(iv)* whether any small-scale dark matter suppression is required.

Subsequent studies constrained only subsets of this four-regime space: Drlica-Wagner et al. (2020, ApJ 893, 47, arXiv:1912.03302) and Nadler et al. (2020, ApJ 893, 48; 2021, PRL 126, 091101, arXiv:2008.00022) analyzed MW DES+PS1 alone ($N_{\rm MW}(M_V<0) = 220 \pm 50$, $m_{\rm WDM} > 6.5\,\mathrm{keV}$); Liu, Gong & Liao (2026, ApJ, arXiv:2512.01361) combined MW + M31 ($N_{\rm MW}(M_V<0) = 222^{+47}_{-46}$, $m_{\rm WDM} > 6.20\,\mathrm{keV}$); Carlsten et al. (2022, ELVES, arXiv:2203.00014), Mao et al. (2024, SAGA III, arXiv:2404.14498), and Tortora et al. (2026, VST-SMASH II, arXiv:2606.21117) surveyed external MW-mass hosts; and Li et al. (Aug 2026, ELVES-Dwarf II, arXiv:2609.00283, Sec. VII.3) delivered the first 39-host dwarf-galaxy satellite census, flagging individual hosts (`DDO 161`, `NGC 4214`, `NGC 4700`, `UGC 05423`) outside single-host $2\sigma$ bands and explicitly leaving a quantitative joint CDM/SHMR inference across the dwarf-host regime to future work.

Here we test a parametric CDM (+ WDM) subhalo-to-galaxy hierarchical forward model via DE-MCMC and profile-likelihood analysis across **all four public observational regimes—167 hosts spanning 3.7 decades in host stellar mass ($10^{7.35}\text{--}10^{11.09}\,M_\odot$) and 8 decades in satellite stellar mass ($10^{2.2}\text{--}10^{10.5}\,M_\odot$)**: **MW** (34 DES Y3A2 + PS1 DR1 statistical satellites, $M_V \le 0$), **ELVES** (28 external MW-mass hosts, $\log M_\star \ge 6.0$), **SAGA DR3** (101 MW-analog hosts, $\log M_\star \ge 6.75$), and **ELVES-Dwarf II** (37 external hosts excl. LMC/M33; sensitivity on all 39 and 31 strictly isolated hosts, $\log M_\star \ge 5.7$). We establish four definite, explicitly qualified findings:

1. **Significant cross-subset likelihood tensions prevent the baseline 7-parameter single-power-law CDM model from fitting MW, ELVES, SAGA DR3, and ELVES-Dwarf consistently with one shared parameter set.**
   Although survey-summed bin-level posterior-predictive $\chi^2$ checks pass in the joint 4-regime DMO fit ($\max\hat{R} = 1.0112$ at 4000 steps, $1.0065$ at 8000 steps; **MW** $p_{\chi^2} = 0.330$, **ELVES** $0.247$, **SAGA** $0.216$, **ELVES-Dwarf ext37** $0.097$), exact MAP subset refits reveal large likelihood-level disagreements masked by coarse bin sums:
   - Forcing shared parameters between **MW** and **all external data** (`ELVES + SAGA + ELVES-Dwarf`) costs **$\Delta(-2\ln\mathcal{L}_{\rm data}) = 32.96$** ($\Delta(-2\ln P) = 33.20$).
   - Forcing shared parameters between **MW** and **ELVES + SAGA** costs **$\Delta(-2\ln\mathcal{L}_{\rm data}) = 26.28$** ($\Delta(-2\ln P) = 26.71$).
   - Forcing shared parameters between **MW + ELVES + SAGA** and **ELVES-Dwarf** costs **$\Delta(-2\ln\mathcal{L}_{\rm data}) = 30.68$** ($\Delta(-2\ln P) = 30.53$), and between **ELVES + SAGA** and **ELVES-Dwarf** costs **$24.00$** ($24.05$), whereas **ELVES** and **SAGA** alone are mutually consistent (**$4.75$** / **$4.67$**).
   - Most strikingly, fitting external hosts without the MW gives a tightly bounded two-sided occupation threshold **$\log_{10}(\mathcal{M}_{50}/M_\odot) = 9.371^{+0.079}_{-0.078}$** (**95% CI `[9.220, 9.527]`**, MAP `9.368`; `ELVES + SAGA` alone gives **`9.101 [8.996, 9.199]`**) and shallower slope $\beta = 1.946 \pm 0.089$, in sharp conflict with the joint limit **$\log_{10}(\mathcal{M}_{50}/M_\odot) < 8.03$** (95% CL; $\beta = 2.413^{+0.079}_{-0.071}$). The external-only MAP predicts only **5.4** detected MW satellites (zero below $M_V = -5.5$, $\ln\mathcal{L}_{\rm MW} = -359.1$ vs. $-14.4$ standalone). Diagnostic ablations (Sec. 4.1) trace this disagreement to a nearly flat empirical SMF in the faintest external bins—`ELVES [6.0, 6.75)` (`3.42/dex` vs. `2.82/dex` in `[6.75, 7.5)`) and confirmed `ELVES-Dwarf [5.7, 6.5)` (`3.14/dex` vs. `2.97/dex` in `[6.5, 7.5)`)—which external-only fits accommodate by turning $\mathcal{M}_{50}$ into a turnover at $\log M_\star \sim 6.0\text{--}6.3$: dropping only `ELVES [6.0, 6.75)` cuts `MW` vs. `ELVES+SAGA` from $26.71$ to **$5.18$**, while a broken low-mass SHMR reduces `MW` vs. `External` from $33.20$ to **$20.60$** without eliminating it on the full dataset.

2. **Baryonic-disk tidal disruption ($f_{\rm disk}$) is NOT robustly measured by combining ELVES-Dwarf with MW + ELVES + SAGA, and the baseline joint ELVES-Dwarf overprediction must be separated from this fit-forced compromise.**
   In the baseline smooth-disk model ($f_{\rm surv} = 1 - (1-f_{\rm disk})M_\star/(M_\star + 10^{9.8}\,M_\odot)$), the joint 4-regime posterior peaks at $f_{\rm disk} = 0.704^{+0.146}_{-0.142}$ (MAP `0.671`). However, profile-likelihood audits (Sec. 4.2) show this interior value is an artifact of forcing inconsistent subsets together:
   - **MW + ELVES + SAGA** alone puts $f_{\rm disk}$ at its prior floor **`0.150`** and disfavors `0.67` by **$\Delta(-2\ln P) = 17.75$** (`18.19` at `0.70`, `21.55` at `1.00`), driven overwhelmingly by SAGA (`+14.18`) and ELVES (`+3.08`).
   - **ELVES-Dwarf** alone *also* peaks at `0.150` and barely constrains $f_{\rm disk}$ (**$\Delta(-2\ln P) = 1.73$** at `0.67`, `1.82` at `0.70`, `2.66` at `1.00`; MCMC 95% CI `[0.157, 0.911]`).
   - Mechanism dissection proves why: at $f_{\rm disk} = 0.15$, $f_{\rm surv}(M_\star)$ drops by $2.1\text{--}2.4\times$ across $\log M_\star \in [9.93, 11.09]$, so `MW + ELVES + SAGA` exploits $f_{\rm disk} \to 0.15$ to flatten the observed decline of $N_{\rm sat}/(M_{\rm vir}\,{\rm cov})$ with host stellar mass in SAGA (`4.93 -> 2.67 -> 2.19` per $10^{12}\,M_\odot$, partly due to 35/40 outer-annulus satellites in low-mass hosts with $R_{\rm vir} < 300\,\mathrm{kpc}$) and massive ELVES hosts (`10.94 -> 11.07 -> 3.14`), raising $\log M_{\star,10}$ to `8.09` and predicting `126.9` ELVES-Dwarf satellites vs. `29` observed. When $f_{\rm disk}$ is decoupled from this intra-MW-mass host slope (assigning constant $f_{\rm disk}$ across MW/ELVES/SAGA, `ALL4_flat_mwmass_fdisk`), `MW + ELVES + SAGA`'s preference for `0.15` vanishes, the `ALL4` vs. (`MW+ELVES+SAGA` + `EDWARF`) tension drops from $30.53$ to **$11.38$**, and the joint fit moves to **MAP $f_{\rm disk} = 1.000$** (disfavoring `0.67` by `5.07`; converged MCMC `0.908`, 95% CI `[0.723, 0.995]`). Similarly, allowing separate survey dispersions ($r_E, r_S, r_D$) collapses `ALL4` to $f_{\rm disk} = 0.160$. We therefore withdraw the claim that ELVES-Dwarf measures $f_{\rm disk}$.
   - **Re-interpreting the ELVES-Dwarf overprediction**: Because the baseline joint prediction ($50.9 \pm 11.8$ vs. $29$ confirmed / $35.15$ $P_{\rm sat}/C$-wt on `ext37`, $1.75\times$, $p_{\rm le} = 0.0191$) depends directly on the compromised $f_{\rm disk} = 0.67\text{--}0.70$ (dropping to **`41.7`** MAP / **`44.8`** MCMC under `ALL4_flat_mwmass_fdisk`, only $1.19\times$ above the $35.15$ $P_{\rm sat}/C$-weighted count, while `[7.0, 8.5)` is *underpredicted* at `6.6` vs. `11.0`), the overall factor-of-1.8 excess cannot be read directly as a universal dwarf-host CDM deficit. By contrast, a **model-independent internal ELVES-Dwarf test** (using zero MW/ELVES/SAGA data) still establishes a real internal rate drop in the 9 massive LMC-mass hosts ($\log M_\star \in [9.2, 10.0)$) relative to the 28 lower-mass hosts ($[7.0, 9.2)$): **`2.94x`** lower confirmed rate (`3.45` vs. `10.17` per $10^{12}\,M_\odot$; Poisson $p = 0.0058$, free-$r$ NB $p = 0.0428$) and **`2.98x`** lower $P_{\rm sat}/C$-weighted rate (`4.15` vs. `12.36`; Poisson $p = 0.0022$, NB $p = 0.0135$; on `all39`, `3.20x / 3.30x`, NB $p = 0.0233 / 0.0057$).

3. **A host-specific tail-probability look-elsewhere analysis withdraws the unqualified claim that `DDO 161` and `NGC 4214` are expected order statistics: at single-rate mean-matched totals, `DDO 161` remains a genuine outlier under Poisson scatter and borderline at $r=2.50$, becoming moderate only under strong dwarf-host overdispersion ($r \sim 1$) or a separate lower-mass normalization.**
   Evaluated strictly at the observed 39-host ELVES-Dwarf totals ($\sum\mu_i = 30.0$ confirmed and $36.15$ $P_{\rm sat}/C$-weighted, preserving $M_{\rm vir}\,f_{\rm area}$ scaling and using zero information from MW/ELVES/SAGA), pure Poisson already matches empty hosts alone ($E[N_0] = 20.49$, exact $P(N_0 \ge 21) = 0.501$), while the exact Negative Binomial vs. Poisson LRT across the full host-count distribution establishes genuine dwarf-host overdispersion (**$r_{\rm dwarf, MLE} = 0.985$**, $2\Delta\ln\mathcal{L} = 6.22$, one-sided $p = 0.0063$ on `all39`; $r = 1.038, p = 0.0094$ on `ext37`; notably, under free-rate NB on `ext37`, allowing the `[9.2, 10.0)` hosts their own lower rate raises $r_{\rm dwarf}$ from $1.00 \to 1.70$ confirmed and $1.74 \to 4.58$ weighted, though the 28 lower-mass hosts $\log M_\star < 9.2$ alone remain strongly overdispersed with $r_{\rm lo28, MLE} = 0.575, p = 0.0044$). Crucially, the raw unweighted maximum $P(\max_{39} N_i \ge 4) = 64.6\%$ (Poisson) to $86.7\%$ ($r=0.985$) at $\sum\mu_i = 30.0$ is misleading because it is driven overwhelmingly by the 11 massive hosts ($\log M_\star \ge 9.2$, carrying $17.35$ of $30.0$ expected satellites and `0.923` of the expected `0.979` hosts with $N \ge 4$ under Poisson, even though they are observed with at most `2` satellites), whereas across the **28 lower-mass external hosts** ($\log M_\star < 9.2$, where both `DDO 161` and `NGC 4214` reside) $P(\max_{28,\rm lo} N_i \ge 4)$ is only **`5.42%`** (Poisson) / **`15.01%`** ($r = 2.50$) / **`28.58%`** ($r = 0.985$). Using an exact look-elsewhere statistic based on each host's own upper-tail probability $p_i(N_i) = P(N_i^{\rm sim} \ge N_i \mid \mu_i, r)$ (Sec. 5.1, Table 5.1), the survey-wide probability of *some* host being as extreme as `DDO 161` ($k=4, \log M_\star = 8.40, \mu_{30} = 0.413$) at $\sum\mu_i = 30.0$ is **`1.48%`** ($r=\infty$, Poisson; `1.18%` conditional on $\sum N_i = 30$), **`6.49%`** ($r = 2.50$; `5.67%` conditional), and **`18.46%`** ($r = 0.985$; `18.13%` conditional)—rising to **`3.21%` / `12.44%` / `28.39%`** at $\sum\mu_i = 36.15$ ($P_{\rm sat}/C$-wt). `NGC 4214` ($k=4, \log M_\star = 8.87, \mu_{30} = 0.767$) is individually much milder (`12.68%` / `36.44%` / `59.86%` for at least one host as extreme), but observing $\ge 2$ hosts as extreme as `NGC 4214` has probability **`0.81%` / `7.44%` / `22.74%`** (and jointly $p_{(1)} \le p_{\rm DDO161} \wedge p_{(2)} \le p_{\rm NGC4214}$ has **`0.17%` / `2.18%` / `10.09%`**; `0.78%` / `6.18%` / `19.65%` at $\sum = 36.15$). We therefore **withdraw** the statement that both hosts are expected order statistics under single-rate Poisson or mild-scatter models: accommodating `DDO 161` (and the pair) requires substantial dwarf-host overdispersion ($r \sim 1$, itself fitted to the same sample) and/or a higher lower-mass normalization reflecting the $\sim 3\times$ massive-host rate drop (an exploratory *a posteriori* two-rate split with $\sum_{\rm lo28}=21, \sum_{\rm hi11}=9$ raises $P_{\rm LE}(\le p_{\rm DDO161})$ to `9.37%` Pois / `30.97%` $r=2.50$ / `38.78%` $r_{\rm 2r}=1.75$).

4. **No small-scale dark matter suppression is preferred ($\max\Delta\ln\mathcal{L}_{\rm WDM-CDM} \le -0.0001$), with a subset-consistent MW-only frequentist limit of $m_{\rm WDM} > 4.87\,\mathrm{keV}$ (1-sided 95% CL) and a model-dependent joint limit of $> 5.47\,\mathrm{keV}$ (`> 5.09 keV` with decoupled $f_{\rm disk}$ or restored orphans).**
   Using exact Liu, Gong & Liao (2026, arXiv:2512.01361 Eqs. 11–12) WDM subhalo suppression, CDM ($M_{\rm hm} = 0$) is the global maximum across all profiles:
   - **Subset-consistent frequentist baselines**: **MW-only** excludes **$m_{\rm WDM} < 4.87\,\mathrm{keV}$** (1-sided 95% CL, $2\Delta\ln\mathcal{L} = 2.706$, $M_{\rm hm} < 7.67\times 10^7\,M_\odot$) and **$< 4.34\,\mathrm{keV}$** (2-sided 95% CL, $2\Delta\ln\mathcal{L} = 3.841$; Bayesian MCMC $> 5.83\,\mathrm{keV}$ under $1/m_{\rm WDM}$ prior). **External-only (166 hosts, zero MW data)** independently excludes **$m_{\rm WDM} < 2.18\,\mathrm{keV}$** (1-sided) / **$< 2.06\,\mathrm{keV}$** (2-sided).
   - **Qualified joint 4-regime limits & shift decomposition (Sec. 6.2)**: The baseline joint 4-regime profile limit is **$m_{\rm WDM} > 5.47\,\mathrm{keV}$** (1-sided) / **$> 4.83\,\mathrm{keV}$** (2-sided; MCMC $> 6.23\,\mathrm{keV}$ uniform $\log M_{\rm hm}$, $> 5.89\,\mathrm{keV}$ uniform $1/m_{\rm WDM}$). However, because combining the four regimes incurs large likelihood tensions, this $+0.60\,\mathrm{keV}$ gain over MW-only is **model-dependent**: fixing $f_{\rm disk} = 0.67$ inside **MW-only** already raises the limit from `4.84 keV` (at $f_{\rm disk} = 1.00$) to **`5.35 keV`** ($+0.48\,\mathrm{keV}$ of the $+0.60\,\mathrm{keV}$ shift), whereas removing the intra-MW-mass $f_{\rm surv}$ slope (`ALL4_flat_mwmass_fdisk`, $f_{\rm disk} \to 1.00$) brings the joint bound back to **`5.09 / 4.50 keV`** (matching the baseline orphan-inclusive $A_{\rm orph} = 1.8$ limit **`5.09 / 4.47 keV`**). Conversely, `MW + ELVES + SAGA` without ELVES-Dwarf spuriously inflates the limit to `7.66 / 6.83 keV` via the unphysical $f_{\rm disk} = 0.15$ floor. Across consistent data cuts (`ELVES >= 6.75`, `SAGA R_proj <= R_vir`, `ELVES-Dwarf P_sat/C-wt`, flat MW-mass $f_{\rm disk}$, where all pairwise tensions drop to $\Delta(-2\ln P) = 5.3\text{--}8.9$) and broken-SHMR / MW-radial variants, the 1-sided 95% CL limit spans **$4.87\text{--}6.33\,\mathrm{keV}$**.

---

## 2. Exact Data Scope, Cuts, Cross-Survey Halo-Mass Harmonization & Reproduction

All real public catalogs are staged locally in `data/` (total 450 KB; zero network access required):

1. **Milky Way (Drlica-Wagner et al. 2020, arXiv:1912.03302; Pace LVDB v1.1.3 `lvdb_mw_dwarfs.csv`)**:
   - Exact 16 DES Y3A2 (Table 3) + 18 non-overlapping PS1 DR1 (Table 4; removing DES overlap per DW20 Eq. 4) = **34 statistical MW satellites** within $r \le 300\,\mathrm{kpc}$, $r_{1/2} \ge 10\,\mathrm{pc}$, $M_V \le 0.0$ across 5 bins: $[-16.0, -8.5)$ (8 obs), $[-8.5, -5.5)$ (3 obs), $[-5.5, -3.5)$ (9 obs), $[-3.5, -2.0)$ (8 obs), $[-2.0, 0.0]$ (6 obs; inclusive of Cetus II at $M_V = 0.00$).
   - Exact post-masking areas from DW20 Sec. III/VI: $A_{\rm DES} = 4{,}844\,\mathrm{deg}^2$ ($f_{\rm DES} = 0.11742$), $A_{\rm PS1\setminus DES} = 24{,}343 - 4{,}844 = 19{,}499\,\mathrm{deg}^2$ ($f_{\rm PS1\setminus DES} = 0.47267$).
   - Stellar-mass–luminosity conversion calibrated on 69 LVDB MW dwarfs: $\mathrm{median}\log_{10}(M_\star/L_V) = 0.2980$ ($M_\star/L_V = 2.0$, $M_{V,\odot} = 4.83 \implies \log_{10}(M_\star/M_\odot) = 2.23303 - 0.4\,M_V$).
   - Size–luminosity relation calibrated on 33 DW20 satellites (excluding ultra-diffuse outlier Crater II at $r_{1/2} = 1066\,\mathrm{pc}$): $\log_{10}(r_{1/2}/\mathrm{pc}) = -0.1231\max(M_V, -12.5) + 1.2038$ with scatter $0.237\,\mathrm{dex}$ and star-cluster cut $r_{1/2} \ge 10\,\mathrm{pc}$.
   - Integrating DW20 Table 5 & Eq. (2) 50% contours ($\sigma_{\log r} = 0.22$) over the DW20 cored-NFW radial profile $r^2 n(r) \propto (r + 20\,\mathrm{kpc})^{-1}$ on $[20, 300]\,\mathrm{kpc}$ with DES LMC anisotropy factor $b_{\rm LMC} = 1.5$ (reflecting ~6 LMC-associated dwarfs in DES; Nadler+2020) yields population-averaged completeness-corrected $N_{\rm MW}(M_V \le 0) = 214.8$ (DW20 Eq. 4 direct volume-weighted $239.5 \pm 69.6$), closely matching Nadler+2020 ($220 \pm 50$) and Liu+2026 ($222^{+47}_{-46}$). Isotropic $b_{\rm LMC} = 1.0$ ($286.3$), NFW $c=12$ ($263.2$), and disk-depleted ($264.9$) radial profiles are run explicitly as sensitivity branches.

2. **ELVES MW-Mass External Hosts (`elves_hosts.csv`, `elves_table9.tsv`; Carlsten et al. 2022, ApJ 933, 47)**:
   - 28 external hosts ($9.93 \le \log M_\star \le 11.09$, $r_{\rm cover} \in \{150, 200, 300, 330, 370\}\,\mathrm{kpc}$; excluding MW, M31, and unsurveyed NGC 3621).
   - Four stellar-mass bins above $\log M_\star \ge 6.0$: $[6.0, 6.75)$ (113.3 wt), $[6.75, 7.5)$ (93.3 wt), $[7.5, 8.5)$ (68.5 wt), $[8.5, 11.0)$ (26.0 wt); total **301.05** $P_{\rm sat}$-weighted (**267** confirmed; tested in Table 4.6) within $R_{\rm proj} \le r_{\rm cover}$. Note that while every cataloged satellite with $\log M_\star \ge 6.0$ has $M_V < -9.5$, the faintest bin $[6.0, 6.75)$ is nearly flat relative to $[6.75, 7.5)$ (`3.42/dex` vs. `2.82/dex`); we explicitly test restricting ELVES to $\log M_\star \ge 6.75$ in Sec. 4.1.
   - Exact per-host projected radial coverage $C_{\rm proj}(r_{\rm cover}/R_{\rm vir})$ computed by exact 3D-to-2D cylindrical quadrature of a cored-NFW satellite profile ($r_c/R_{\rm vir} = 0.07, r_s/R_{\rm vir} = 0.25$, truncated at $R_{\rm vir}$), yielding $C_{\rm proj}(0.50) = 0.6537$, $C_{\rm proj}(0.67) = 0.8212$, $C_{\rm proj}(1.0) = 1.000$.

3. **SAGA DR3 MW-Analog Hosts (`saga-dr3-tableC1.txt`, `C3.txt`, `C4.txt`; Mao et al. 2024, arXiv:2404.14498)**:
   - 101 hosts ($10.10 \le \log M_\star \le 10.94$) surveyed to a **fixed projected aperture $R_{\rm proj} \le 300\,\mathrm{kpc}$**, yielding 360 confirmed Gold+Silver satellites in 3 bins: $[6.75, 7.5)$ (117 confirmed Silver vs. 343.18 Mao+2024 completeness-corrected `nsat-GS - nsat-G`, distance-dependent logistic completeness calibrated via exact `brentq` normalization to mean $C_{\rm Silver} = 0.3409$), $[7.5, 8.5)$ (156 confirmed Gold, $C = 0.9035$ from `nsat-G = 259.66`), and $[8.5, 11.0)$ (87 confirmed Gold, $C = 1.000$).
   - **Aperture audit**: Because 65/101 SAGA hosts ($64.4\%$) have $R_{\rm vir}(\text{Bayes}) < 300\,\mathrm{kpc}$ ($\min 208.0$, median $275.3$, $\max 446.3\,\mathrm{kpc}$), **40/360 ($11.1\%$)** of the fitted SAGA satellites (35 of them in the lowest-mass tertile!) lie in the outer annulus $R_{\rm vir} < R_{\rm proj} \le 300\,\mathrm{kpc}$ while $C_{\rm proj}(300/R_{\rm vir})$ caps at $1.0$. Sections 4.1–4.3 explicitly test cutting SAGA strictly to $R_{\rm proj} \le R_{\rm vir}(\text{Bayes})$ ($320$ satellites), as well as Gold-only ($\log M_\star \ge 7.5$) and Lim+2017 group halo masses.

4. **ELVES-Dwarf II (`ELVES-Dwarf_host_cat_v1.fits`, `ELVES-Dwarf_master_cat_v1.fits`; Li et al. Aug 2026, arXiv:2609.00283)**:
   - 39 total dwarf hosts ($7.35 \le \log M_\star \le 9.94$, $74.6 \le R_{\rm vir} \le 196.1\,\mathrm{kpc}$), 37 external hosts (fiducial, excluding LMC and M33 to prevent double-counting Local Group sub-hosts), and 31 strictly isolated hosts.
   - Within $R_{\rm proj} \le R_{\rm vir}$ ($\sim 10\%$ 2D line-of-sight projection excess over 3D $r \le R_{\rm vir}$; Li+2026 Sec. 4) and $\log M_\star \ge 5.7$ (noting Li+2026 Sec. 3.3's 50% completeness limit near $\log M_\star \sim 5.7$ for $D > 8\,\mathrm{Mpc}$ hosts): **30** confirmed satellites across all 39 hosts (exact host-count distribution `{0:21, 1:10, 2:6, 4:2}`; **29** across 37 external; **20** across 31 isolated) and **36.15** $P_{\rm sat}/C$-weighted (**35.15** across 37 external) in 3 bins $[5.7, 6.5)$, $[6.5, 7.5)$, $[7.5, 10.0)$. Crucially, all 10 unconfirmed non-rejected candidates (`sum Psat/C = 5.45`) lie in the faintest bin $[5.7, 6.5)$, while $[6.5, 7.5)$ has zero unconfirmed candidates. Effective unmasked sky fraction `frac_unmasked` is applied per host (1.0 for the 7 literature hosts where `frac_unmasked` is NaN).

5. **Homogeneous Bryan-Norman $M_{\rm vir}$ Calibration ($\Delta_{\rm vir} = 100, \rho_{\rm crit} = 136\,M_\odot\,\mathrm{kpc}^{-3}$)**:
   - Computing the exact **Bayesian HMF-weighted posterior mean** $\langle \log_{10} M_{\rm vir} \mid \log_{10} M_\star \rangle$ (Moster+2013 with $\sigma_{\log M_\star} = 0.18\,\mathrm{dex}$, $z=0$ HMF $dn/d\log M \propto M^{-0.90}\exp[-(M/10^{14.15})^{0.72}]$, plus $+0.14\,\mathrm{dex}$ $M_{\rm vir}/M_{200c}$ offset) avoids naive SHMR-inversion Eddington inflation while matching **both** ELVES-Dwarf's published $R_{\rm vir}$-derived $M_{\rm vir}$ ($\mathrm{median\ diff} = +0.025\,\mathrm{dex}, \sigma = 0.024\,\mathrm{dex}$) **and** SAGA's Lim+2017 `log(Mhalo)` ($\mathrm{median\ diff} = +0.008\,\mathrm{dex}, \sigma = 0.210\,\mathrm{dex}$) across all 3.7 decades. However, as diagnosed in Sec. 4.2, assigning an average all-galaxy SHMR to predominantly late-type massive spirals ($\log M_\star \gtrsim 10.6$) can still overestimate halo masses at the upper end of SAGA and ELVES, contributing to the declining observed $N_{\rm sat}/(M_{\rm vir}\,{\rm cov})$ in the highest host-mass tertiles.

### Exact Reproduction Commands
```bash
# Full pipeline from scratch (~28 min on 2 threads; regenerates results_pc000104.json completely):
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
python3 analyze_pc000104.py

# Fast incremental reproduction of the subset-tension, f_disk-profile, model-extension,
# WDM-decomposition audits, and the 3 additional MCMC chains (~7 min on 2 threads):
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
python3 analyze_pc000104.py --revision-audit

# Fast incremental reproduction of the spiral-SF host SHMR, parametric bootstrap null calibration,
# and decoupled-disk WDM MCMC (~3 min on 2 threads):
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
python3 analyze_pc000104.py --extended-audit

# Fast deterministic exact tail-probability look-elsewhere, MC/conditional-DP cross-checks, LRT & aperture sensitivities (~20 s):
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
python3 analyze_pc000104.py --supplement-only
```
Every posterior, MAP subset fit, tension statistic, $f_{\rm disk}$ profile, model extension, WDM decomposition, extreme-value mock, convergence table, and limiting-case test reported below is stored in `results_pc000104.json` and reproduced directly by `analyze_pc000104.py`.

---

## 3. Physical Forward Model & Hierarchical Likelihood

1. **Surviving DMO Subhalo Peak-Mass Function** (Kim, Peter & Hargis 2018 Eq. 7; Dooley+2017; Jiang & van den Bosch 2016):
   $$\frac{dN_{\rm DMO}}{d\ln M_{\rm peak}} = A_{\rm orph}\,K_{\rm sh}\left(\frac{M_{\rm vir}}{10^{12}\,M_\odot}\right)^{\delta_h}\psi^{-\alpha_{\rm sh}}\exp\!\left[-B\,\psi^{\zeta}\right], \qquad \psi \equiv \frac{M_{\rm peak}}{M_{\rm vir}}$$
   with $\alpha_{\rm sh} = 0.87$, $\delta_h = 1 - \alpha_{\rm sh} = 0.13$ (linear scaling with $M_{\rm vir}$ at fixed $M_{\rm peak}$), $K_{\rm sh} = 1.88\times 10^{-3}\,(10^{12})^{0.13} = 0.068259$ (recovering Kim+2018 Eq. 7 $N_{\rm DMO}(M_{\rm peak} > 10^8\,M_\odot \mid 1.25\times 10^{12}) = 296.0944$ to $6.8\times 10^{-14}$ at $B=0$), and $B = 50, \zeta = 4$. Fiducial surviving DMO sets $A_{\rm orph} = 1.0$; orphan-inclusive upper limit sets $A_{\rm orph} = 1.8$ (Santos-Santos+2024/2026); slope sensitivity checks $\alpha_{\rm sh} = 0.90, \delta_h = 0.10$. In Sec. 4.1 we also test multiplying the host amplitude by $(M_{\rm vir}/10^{12}\,M_\odot)^{\gamma_h}$ to test sub-linear host-mass scaling.
2. **Host-Mass-Dependent Baryonic-Disk Disruption (Baseline & Decoupled Variants)**:
   $$f_{\rm surv}(M_\star^{\rm host}) = 1 - (1 - f_{\rm disk})\frac{M_\star^{\rm host}}{M_\star^{\rm host} + M_{\star,\rm disk}}, \qquad M_{\star,\rm disk} = 10^{9.8}\,M_\odot\;\;(\text{also tested at }10^{9.3}\,M_\odot)$$
   with $f_{\rm disk} \in [0.15, 1.0]$. Because $M_\star/(M_\star + 10^{9.8})$ still varies significantly across the MW-mass regime ($\log M_\star \in [9.93, 11.09]$: $0.57 \to 0.95$, making $f_{\rm surv}$ drop by $2.1\text{--}2.4\times$ at $f_{\rm disk} = 0.15$), Sec. 4.1–4.2 explicitly test two decoupled alternatives: *(a)* `flat_mwmass_fdisk`, setting $f_{\rm surv} \equiv f_{\rm disk}$ identically across MW, ELVES, and SAGA while retaining the smooth transition on ELVES-Dwarf, and *(b)* `step_fdisk_9p5`, setting $f_{\rm surv} = f_{\rm disk}$ for $\log M_\star \ge 9.5$ and $1.0$ below.
3. **Reionization Halo Occupation & WDM Suppression**:
   $$f_{\rm occ}(M_{\rm peak}) = \frac{1}{2}\!\left[1 + \mathrm{erf}\!\left(\frac{\log_{10} M_{\rm peak} - \log_{10}\mathcal{M}_{50}}{\sqrt{2}\,\sigma_{\rm re}}\right)\right], \qquad \sigma_{\rm re} = 0.25\,\mathrm{dex}$$
   $$M_{\rm hm}(m_{\rm WDM}) = 4.3\times 10^8\,M_\odot\!\left(\frac{m_{\rm WDM}}{3\,\mathrm{keV}}\right)^{-3.564}, \qquad f_{\rm WDM}(M_{\rm peak}) = \left[1 + \left(\frac{2.5\,M_{\rm hm}}{M_{\rm peak}}\right)^{0.9}\right]^{-1}$$
   (exact Liu, Gong & Liao 2026, arXiv:2512.01361 Eqs. 11–12; CDM sets $M_{\rm hm} = 0 \implies f_{\rm WDM} \equiv 1$).
4. **Low-Mass SHMR with Log-Normal Scatter**:
   $$\log_{10} M_{\star,\rm med}(M_{\rm peak}) = \log_{10} M_{\star,10} + \beta_{\rm shmr}(\log_{10} M_{\rm peak} - 10.0) - (\beta_{\rm shmr} - 0.6)\log_{10}\!\left(1 + \frac{M_{\rm peak}}{10^{11.30}\,M_\odot}\right)$$
   (also tested with Bryan-Norman Moster+2013 knee $10^{11.73}\,M_\odot$ and with a broken low-mass slope $\beta_{\rm faint}$ below $M_{\rm brk}$ in Sec. 4.1), convolved analytically via exact `erf` bin probabilities (external surveys) and 8-node Gauss-Legendre $M_V$ integration against continuous $C_{\rm MW}(M_V)$ (MW), over a 200-node Gauss-Legendre $\log_{10} M_{\rm peak} \in [6.8, 13.3]$ grid (exact to $<10^{-11}$ against 800 nodes).
5. **Exact Host-Level Gamma-Poisson Likelihood**:
   Every external host $h$ shares a host-level Gamma multiplier $G_h \sim \mathrm{Gamma}(r_{\rm host}, 1/r_{\rm host})$ across its mass bins (exact marginalized $\ln\mathcal{L}_h = \ln\Gamma(K_h + r) - \ln\Gamma(r) + r\ln r - (K_h+r)\ln(r + M_h) + \sum_b [k_{h,b}\ln\mu_{h,b} - \ln\Gamma(k_{h,b}+1)]$), with robustness checks allowing separate dwarf dispersion (`separate_r_dwarf`) and separate three-survey dispersions ($r_{\rm ELVES}, r_{\rm SAGA}, r_{\rm EDWARF}$). For the MW, $\log_{10} M_{\rm vir}^{\rm MW}$ is marginalized with prior $\mathcal{N}(\log_{10} 1.25\times 10^{12}, 0.12^2)$ plus fixed-$M_{\rm vir}$ subhalo scatter $r_{\rm int} = 1/0.18^2 = 30.86$ (Boylan-Kolchin+2010), and $\sigma_M$ has a mild truncated prior $\mathcal{N}(0.25, 0.20^2)$ on $[0.05, 0.75]$. Chains use `emcee` DE-MCMC (`DEMove` + `DESnookerMove`, 32 walkers).

---

## 4. CDM Posteriors, Subset Likelihood Tensions & Disk-Disruption Audit

### Table 4.1: Converged CDM Posteriors Across Joint, Subset, and Decoupled-Disk Runs
*(Note: $\log_{10}\mathcal{M}_{50}$ is reported as a 95% upper limit where the posterior abuts the lower prior boundary `7.0`, and as **median [95% CI]** where interior and tightly bounded.)*

| Model / Dataset Variant | $\log_{10} M_{\star,10}$ [68% CI] | $\beta_{\rm shmr}$ [68% CI] | $\sigma_M$ | $f_{\rm disk}$ [68% CI] | $\log_{10}(\mathcal{M}_{50}/M_\odot)$ (95% CL) | $r_{\rm host}$ ($r_{\rm dw}$) | $N_{\rm MW}(M_V\le 0)$ | $\max\hat{R}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Fiducial Joint 4-Regime (DMO, smooth $f_{\rm surv}$)** | 7.048 [6.895, 7.221] | 2.413 [2.343, 2.492] | 0.299 | 0.704 [0.562, 0.849]* | < 8.03 | 2.50 | 186.4 | 1.0112 |
| **Joint 4-Regime, Decoupled MW-Mass $f_{\rm disk}$ (`flat_mwmass`)** | **6.886 [6.777, 6.993]** | **2.452 [2.376, 2.529]** | **0.319** | **0.908 [0.819, 0.969]** | **< 8.08** | **2.44** | **187.4** | **1.0115** |
| Orphan-Inclusive ($A_{\rm orph}=1.8$, smooth $f_{\rm surv}$) | 6.660 [6.486, 6.818] | 2.532 [2.453, 2.616] | 0.368 | 0.502 [0.404, 0.616]* | < 8.20 | 2.57 | 170.4 | 1.0125 |
| Separate Dwarf Dispersion ($r_{\rm host}, r_{\rm dwarf}$) | 7.414 [7.134, 7.715] | 2.353 [2.278, 2.438] | 0.280 | 0.443 [0.284, 0.640]* | < 7.87 | 3.05 (0.77) | 192.5 | 1.0208 |
| ELVES-Dwarf All 39 Hosts (incl. LMC/M33) | 7.014 [6.863, 7.173] | 2.440 [2.366, 2.519] | 0.306 | 0.732 [0.594, 0.873]* | < 8.03 | 2.46 | 184.4 | 1.0193 |
| ELVES-Dwarf 31 Strictly Isolated Hosts | 7.050 [6.882, 7.237] | 2.406 [2.331, 2.485] | 0.306 | 0.703 [0.553, 0.862]* | < 8.02 | 2.55 | 188.8 | 1.0220 |
| ELVES-Dwarf $P_{\rm sat}/C$-Weighted (37 ext) | 7.185 [7.026, 7.364] | 2.386 [2.313, 2.458] | 0.295 | 0.589 [0.458, 0.729]* | < 7.95 | 2.68 | 191.6 | 1.0158 |
| SAGA Gold-Only ($\log M_\star \ge 7.5$) | 7.052 [6.881, 7.233] | 2.532 [2.443, 2.625] | 0.302 | 0.654 [0.514, 0.797]* | < 8.07 | 2.13 | 165.6 | 1.0159 |
| SAGA Lim+2017 Group `log(Mhalo)` | 6.967 [6.836, 7.115] | 2.430 [2.356, 2.504] | 0.306 | 0.793 [0.654, 0.916]* | < 8.06 | 2.33 | 186.2 | 1.0194 |
| MW Isotropic ($b_{\rm LMC} = 1.0$) | 7.063 [6.913, 7.229] | 2.402 [2.329, 2.476] | 0.298 | 0.696 [0.558, 0.840]* | < 7.97 | 2.51 | 209.6 | 1.0176 |
| MW NFW $c=12$ Radial Profile | 7.062 [6.903, 7.226] | 2.402 [2.329, 2.482] | 0.290 | 0.697 [0.564, 0.845]* | < 8.00 | 2.51 | 198.5 | 1.0218 |
| Disk Transition $M_{\star,\rm disk} = 10^{9.3}\,M_\odot$ | 6.980 [6.838, 7.152] | 2.431 [2.360, 2.510] | 0.307 | 0.806 [0.681, 0.922]* | < 8.04 | 2.48 | 190.0 | 1.0210 |
| SHMF Slope $\alpha_{\rm sh} = 0.90$ | 7.159 [6.997, 7.338] | 2.466 [2.395, 2.544] | 0.297 | 0.733 [0.586, 0.884]* | < 8.01 | 2.55 | 192.8 | 1.0236 |
| **External-Only (166 hosts, no MW)** | **7.524 [7.369, 7.663]** | **1.946 [1.858, 2.035]** | **0.242** | **0.384 [0.297, 0.497]** | **9.371 [9.220, 9.527]** | **2.75** | — | **1.0193** |
| **ELVES + SAGA Only (129 hosts)** | **7.947 [7.862, 8.028]** | **1.864 [1.781, 1.951]** | **0.274** | **0.166 [0.154, 0.186]** | **9.101 [8.996, 9.199]** | **3.60** | — | **1.0198** |
| **ELVES-Dwarf Only (37 ext hosts)** | **7.109 [6.871, 7.372]** | **2.839 [2.392, 3.090]** | **0.294** | **0.382 [0.213, 0.667]**† | **9.120 [7.132, 9.683]** | **1.25** | — | **1.0265** |
| **MW-Only (34 DES+PS1 satellites)** | 6.496 [5.890, 7.259] | 2.197 [1.900, 2.573] | 0.271 | 0.651 [0.373, 0.899] | < 8.17 | — | 177.3 | 1.0329 |
| **MW + ELVES + SAGA (no ELVES-Dwarf)** | 8.003 [7.897, 8.105] | 2.251 [2.179, 2.324] | 0.280 | **0.170 [0.156, 0.200]** | < 7.54 | 3.59 | 197.6 | 1.0404 |

*\*In smooth-$f_{\rm surv}$ joint runs, $f_{\rm disk}$ is a model-forced compromise rather than an empirical measurement of disk disruption (see Sec. 4.2). †ELVES-Dwarf-only 95% CI for $f_{\rm disk}$ is `[0.157, 0.911]`.*

---

### 4.1 Subset Likelihood Disagreements & Physical Origin of the MW vs. External Tension

To test whether one shared parameter set actually fits the four datasets consistently, we perform multi-start L-BFGS-B + Nelder-Mead MAP optimizations of the exact baseline likelihood across every subset and evaluate the exact likelihood-ratio cost of forcing shared parameters: $\Delta(-2\ln\mathcal{L}_{\rm data}) = 2[(\ln\mathcal{L}_A + \ln\mathcal{L}_B) - \ln\mathcal{L}_{A\cup B}]$ (and analogously $\Delta(-2\ln P)$ including the two Gaussian priors on $\log M_{\rm vir}^{\rm MW}$ and $\sigma_M$).

#### Table 4.2: Exact Baseline Subset MAP Refits & Pairwise Likelihood Tensions
| Subset / Comparison | $\ln\mathcal{L}_{\rm data}$ | $\ln P_{\rm MAP}$ | $\log M_{\star,10}$ | $\beta_{\rm shmr}$ | $f_{\rm disk}$ | $\log\mathcal{M}_{50}$ | $r_{\rm host}$ | Pred Totals (MW / E / S / D) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `ALL4` (MW+ELVES+SAGA+EDWARF) | $-753.18$ | $-753.33$ | 7.096 | 2.403 | 0.671 | 7.001 | 2.55 | 38.3 / 338.6 / 368.3 / 51.7 |
| `MW` only (obs 34) | $-14.39$ | $-14.39$ | 6.504 | 2.063 | 0.515 | 7.001 | — | 34.0 / 177.4 / 157.2 / 32.1 |
| `EXT_ALL` (E+S+D, no MW) | $-722.30$ | $-722.34$ | 7.570 | 1.939 | 0.360 | **9.368** | 2.79 | **5.4** / 290.7 / 374.6 / 55.9 |
| `ELVES_SAGA` (E+S, no MW/D) | $-639.35$ | $-639.35$ | 8.012 | 1.859 | **0.150** | **9.091** | 3.67 | **5.4** / 293.8 / 383.6 / 94.7 |
| `MW_ELVES_SAGA` (no EDWARF) | $-666.88$ | $-667.10$ | 8.088 | 2.231 | **0.150** | 7.001 | 3.71 | 39.5 / 322.7 / 358.8 / **126.9** |
| `EDWARF` only (37 ext, obs 29) | $-70.96$ | $-70.96$ | 7.227 | 2.276 | **0.150** | **9.530** | 1.14 | **2.2** / 110.7 / 154.7 / 33.9 |
| `ELVES` only (28 hosts, obs 301.1) | $-209.50$ | $-209.54$ | 8.088 | 1.865 | 0.150 | 9.056 | 2.57 | 5.8 / 311.9 / 420.9 / 100.9 |
| `SAGA` only (101 hosts, obs 360) | $-427.48$ | $-427.48$ | 7.973 | 1.913 | 0.150 | 7.123 | 5.26 | 80.3 / 394.5 / 371.8 / 163.3 |

**Pairwise tension summary (exact baseline likelihood & 80-mock parametric bootstrap null calibration)**:
To avoid relying on asymptotic $\chi^2_7$ degrees of freedom in the presence of boundary parameters ($f_{\rm disk} \in [0.15, 1.0]$, $\log\mathcal{M}_{50} \ge 7.0$), we draw $N_{\rm boot} = 80$ exact host-level Gamma-Poisson mock 4-regime catalogs from the baseline `ALL4` MAP model and refit all subsets:
- `ALL4` vs. (`MW` + `EXT_ALL`): **$\Delta(-2\ln\mathcal{L}_{\rm data}) = 32.96$**, **$\Delta(-2\ln P) = 33.20$** vs. null mean $\nu_{\rm eff} = 2.39$ (95th percentile `7.10`, max `10.16`, `0/80` exceed obs; calibrated $\chi^2(\nu_{\rm eff})$ $p = 1.2\times 10^{-7}$).
- `MW_ELVES_SAGA` vs. (`MW` + `ELVES_SAGA`): **$\Delta(-2\ln\mathcal{L}_{\rm data}) = 26.28$**, **$\Delta(-2\ln P) = 26.71$** vs. null $\nu_{\rm eff} = 2.07$ (95th `6.53`, max `7.95`, `0/80`; $p = 1.8\times 10^{-6}$).
- `ALL4` vs. (`MW_ELVES_SAGA` + `EDWARF`): **$\Delta(-2\ln\mathcal{L}_{\rm data}) = 30.68$**, **$\Delta(-2\ln P) = 30.53$** vs. null $\nu_{\rm eff} = 4.96$ (95th `10.45`, max `15.21`, `0/80`; $p = 1.1\times 10^{-5}$).
- `EXT_ALL` vs. (`ELVES_SAGA` + `EDWARF`): **$\Delta(-2\ln\mathcal{L}_{\rm data}) = 24.00$**, **$\Delta(-2\ln P) = 24.05$** vs. null $\nu_{\rm eff} = 4.63$ (95th `9.70`, max `13.07`, `0/80`; $p = 1.5\times 10^{-4}$).
- `ELVES_SAGA` vs. (`ELVES` + `SAGA`): **$\Delta(-2\ln\mathcal{L}_{\rm data}) = 4.75$**, **$\Delta(-2\ln P) = 4.67$** (mutually consistent).

**Why does `MW` disagree with `ELVES + SAGA` by $26.7$ and with `EXT_ALL` by $33.2$?**
Inspecting the normalized empirical satellite stellar mass function $dN/d\log_{10} M_\star$ per $10^{12}\,M_\odot$ of host $M_{\rm vir}$ (computed directly from the catalogs in `results_pc000104.json`) exposes the exact mechanism:
- Across bright classical dwarfs ($\log M_\star \in [6.75, 11.0]$), ELVES (`0.24 -> 1.55 -> 2.82/dex`), SAGA (`0.25 -> 1.22 -> 3.23/dex`), and ELVES-Dwarf (`0.46 -> 2.97/dex`) agree closely and follow a relatively shallow SHMR slope ($\beta \approx 1.86\text{--}1.95$).
- Immediately below $\log M_\star = 6.75$, however, the observed SMF **flattens** in both `ELVES [6.0, 6.75)` (`3.42/dex` vs. `2.82/dex` in `[6.75, 7.5)`) and confirmed `ELVES-Dwarf [5.7, 6.5)` (`3.14/dex` vs. `2.97/dex` in `[6.5, 7.5)`, rising to `4.69/dex` when the 10 unconfirmed candidates are included via $P_{\rm sat}/C$)—echoing the MW's own low count in `[4.43, 5.63]` ($M_V \in [-8.5, -5.5]$: `3.33/dex`).
- Below $\log M_\star = 4.43$ ($M_V > -5.5$), the completeness-corrected MW UFD abundance rises steeply (`25.8 -> 72.1 -> 117.2/dex`).
- Because $f_{\rm occ}(M_{\rm peak}; \mathcal{M}_{50})$ is the only low-mass turnover in the 7-parameter model, fitting external catalogs *without* the MW exploits $\log\mathcal{M}_{50} = 9.06\text{--}9.53$ (corresponding to $\log M_\star \approx 6.0\text{--}6.3$) to turn down the faintest external bins. Adding MW UFDs forces $\log\mathcal{M}_{50} < 8.03$, removing that turnover and forcing ELVES `[6.0, 6.75)` (`161.5` pred vs. `113.3` obs) and ELVES-Dwarf `[5.7, 6.5)` (`27.9` pred vs. `11.0` obs) into overprediction.

#### Table 4.3: Mechanism Dissection — Effect of Targeted Data Cuts & Model Extensions on Pairwise Tensions ($\Delta(-2\ln P)$)
| Model / Cut Variant | `ALL4` vs `MW+EXT` | `MES` vs `MW+ES` | `ALL4` vs `MES+ED` | `EXT` vs `ES+ED` | `MES` $\Delta(-2\ln P)$ (0.67 vs 0.15) | `ALL4` MAP $f_{\rm disk}$ ($\Delta$ at 1.0) | `EDW ext37` Pred / Obs (`[9.2,10)`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Baseline (full data, smooth $f_{\rm surv}$)** | **33.20** | **26.71** | **30.53** | **24.05** | **+17.75** | **0.671 (2.40)** | **51.7 / 29.0 (27.1 / 8.0)** |
| **Decoupled MW-mass $f_{\rm disk}$ (`flat_mwmass`)** | 25.88 | 22.17 | **11.38** | **7.67** | **$-13.49$**† | **1.000 (0.00)** | **41.7 / 29.0 (23.4 / 8.0)** |
| Step $f_{\rm disk}$ at $\log M_\star = 9.5$ | 27.33 | 22.17 | **12.04** | **6.89** | $-13.49$† | **0.931 (0.15)** | 43.4 / 29.0 (23.6 / 8.0) |
| SAGA cut strictly $R_{\rm proj} \le R_{\rm vir}$ | 28.25 | 22.93 | 22.53 | 17.21 | **+10.69** | 0.635 (3.63) | 48.3 / 29.0 (25.2 / 8.0) |
| SAGA Lim+2017 `log(Mhalo)` | 30.39 | 27.32 | 19.87 | 16.80 | **+7.84** | 0.803 (0.79) | 47.2 / 29.0 (25.4 / 8.0) |
| **Spiral-SF Host SHMR (SAGA 300 kpc, smooth $f_{\rm surv}$)** | 31.15 | 30.04 | 22.38 | 21.27 | **+7.21** | **1.000 (0.00)** | 48.0 / 29.0 (26.7 / 8.0) |
| **Spiral-SF Host SHMR + SAGA $R_{\rm proj}\le R_{\rm vir}$ (smooth $f_{\rm surv}$)** | 25.26 | 23.33 | **13.70** | **11.77** | **$-0.96$** | **0.942 (0.08)** | **44.2 / 29.0 (24.4 / 8.0)** |
| **ELVES $\log M_\star \ge 6.75$ only** (drop `[6.0,6.75)`) | **19.81** | **5.18** | 36.50 | 21.86 | +19.57 | 0.684 (2.47) | 56.8 / 29.0 (29.7 / 8.0) |
| Broken low-mass SHMR ($\beta_{\rm hi},\beta_{\rm lo},M_{\rm brk}$) | **20.60** | **14.23** | 30.49 | 24.11 | +23.66 | 0.456 (8.76) | 58.6 / 29.0 (29.2 / 8.0) |
| Free global host-mass slope $M_{\rm vir}^{1+\gamma_h}$ | 30.92 | 20.31 | 37.95 | 27.34 | $-4.22$ | **1.000 (0.00)** | 62.2 / 29.0 (30.7 / 8.0) |
| Separate 3-survey dispersions ($r_E, r_S, r_D$) | 36.34 | 26.60 | 22.34 | 12.59 | +18.18 | **0.160 (8.13)** | 115.0 / 29.0 (52.2 / 8.0) |
| Consistent-cut (`E>=6.75 + S R<=Rvir + D wt`, smooth) | **11.02** | **4.09** | 20.42 | 13.50 | +12.22 | 0.572 (6.23) | 58.2 / 35.1 (29.8 / 9.6) |
| **Consistent-cut + decoupled `flat_mwmass` $f_{\rm disk}$** | **7.56** | **5.28** | **8.88** | **6.60** | $-3.14$ | **0.791 (1.91)** | 50.9 / 35.1 (27.3 / 9.6) |

*†With constant $f_{\rm disk}$ across MW/ELVES/SAGA, $f_{\rm disk}$ is degenerate with $M_{\star,10}$ until $M_{\star,10}$ hits its upper bound `8.5` at $f_{\rm disk}=0.15$.*

Table 4.3 pinpoints the sources of both tensions cleanly:
1. Dropping only `ELVES [6.0, 6.75)` cuts `MW` vs. `ELVES+SAGA` from $26.71$ to **$5.18$**, proving that $\sim 21.5$ of that $26.7$ tension lives specifically in the faintest ELVES bin. Adding a broken low-mass SHMR ($\beta_{\rm hi}=1.94$, steepening to $\beta_{\rm lo}=3.14$ below $\log M_{\rm peak}=9.70$) improves `ALL4` by $\Delta(-2\ln P)=18.0$ and reduces `MW` vs. `EXT` to $20.60$, but cannot remove it on the full dataset because a monotonic SHMR cannot generate a plateau at $\log M_\star \sim 5.7\text{--}6.75$ followed by the steep MW UFD rise below $4.4$.
2. Combining the consistent cuts (`ELVES >= 6.75`, `SAGA R_proj <= R_vir`, `ELVES-Dwarf P_sat/C-wt`) with decoupled MW-mass $f_{\rm disk}$ reduces **every** pairwise tension to $\Delta(-2\ln P) = 5.3\text{--}8.9$ (consistent with 5–7 shared parameters). However, because dropping `ELVES [6.0, 6.75)` excludes 38% of ELVES satellites without an independent proof of incompleteness in that bin, we retain the full dataset as our primary baseline and **report the tensions prominently** rather than hiding them by trimming the catalog.

---

### 4.2 Audit of Baryonic-Disk Disruption ($f_{\rm disk}$) & Re-Interpretation of the ELVES-Dwarf Overprediction

#### Table 4.4: Exact Profile Likelihood $\Delta(-2\ln P)$ vs. $f_{\rm disk}$ Across Baseline Subsets
| Subset (MAP $f_{\rm disk}$) | $f_{\rm disk}=0.15$ | $0.25$ | $0.40$ | $0.55$ | **$0.67$** | **$0.70$** | $0.85$ | $1.00$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`ALL4` (MAP `0.671`)** | 18.69 | 9.65 | 3.08 | 0.50 | **0.00** | 0.03 | 0.81 | 2.40 |
| **`MW + ELVES + SAGA` (MAP `0.150`)** | **0.00** | 6.03 | 11.96 | 15.67 | **17.75** | **18.19** | 20.05 | 21.55 |
| **`ELVES-Dwarf` only (MAP `0.150`)** | **0.00** | 0.36 | 0.87 | 1.36 | **1.73** | **1.82** | 2.25 | 2.66 |
| **`External-only` (MAP `0.360`)** | 5.82 | 1.17 | 0.11 | 1.89 | 4.24 | 4.90 | 8.54 | 12.50 |
| **`ELVES + SAGA` only (MAP `0.150`)** | **0.00** | 6.92 | 14.51 | 19.99 | **23.45** | **24.23** | 27.72 | 30.72 |

Table 4.4 directly refutes our original claim that adding ELVES-Dwarf breaks the $f_{\rm disk}$–SHMR degeneracy to measure $f_{\rm disk} = 0.70$:
1. **Neither `MW + ELVES + SAGA` nor `ELVES-Dwarf` favors $f_{\rm disk} \approx 0.67\text{--}0.70$**: `MW + ELVES + SAGA` hits the prior floor `0.150` and disfavors `0.67` by **17.75** (and `1.00` by `21.55`), while `ELVES-Dwarf` alone *also* hits `0.150` and changes by only **1.73** from `0.15` to `0.67` (MCMC 95% CI `[0.157, 0.911]`).
2. **Why `MW + ELVES + SAGA` strongly prefers $f_{\rm disk} = 0.15$**: Decomposing the `17.75` penalty in `MW + ELVES + SAGA` between $f_{\rm disk} = 0.67$ and $0.15$ shows **`+14.18` comes from SAGA**, **`+3.08` from ELVES**, and only `+0.35` from the MW. Empirically, observed satellite counts per unit $M_{\rm vir}\,{\rm cov}$ decline strongly across host stellar-mass tertiles in **all three** external surveys:
   - **ELVES (28)**: `10.94 -> 11.07 -> 3.14` per $10^{12}\,M_\odot$ (a $3.5\times$ drop in the highest tertile $\log M_\star > 10.72$).
   - **SAGA (101, 300 kpc)**: `4.93 -> 2.67 -> 2.19` per $10^{12}\,M_\odot$ (`3.34 -> 2.52 -> 2.19` when cut strictly to $R_{\rm host} \le R_{\rm vir}$, which removes 35/40 outer-annulus satellites from Tertile 1; `3.94 -> 2.25 -> 2.37` under Lim+2017 `Mhalo`).
   - **ELVES-Dwarf (`ext37`)**: `11.70 -> 11.77 -> 3.69` per $10^{12}\,M_\odot$.
   Because smooth $f_{\rm surv}(M_\star) = 1 - (1-f_{\rm disk})M_\star/(M_\star + 10^{9.8})$ drops by $2.1\text{--}2.4\times$ across $\log M_\star \in [9.93, 11.09]$ at $f_{\rm disk} = 0.15$ (and even further if the floor is lowered—lowering the floor to `0.02` drives `MW+ELVES+SAGA` straight to `0.020`), `MW + ELVES + SAGA` hijacks $f_{\rm disk} \to 0.15$ to flatten this host-mass slope, cutting SAGA's penalty in half when SAGA is cut to $R_{\rm vir}$ (`17.75 -> 10.69`) or switched to Lim+2017 halo masses (`17.75 -> 7.84`). **Astrophysical root-cause test**: replacing the all-galaxy Moster+2013 SHMR (whose massive-halo tail is dominated by quenched ellipticals, inflating massive spiral $M_{\rm vir}$ by $0.18\text{--}0.49\,\mathrm{dex}$ at $\log M_\star = 10.7\text{--}11.1$) with a star-forming spiral SHMR ($\log M_1 = 11.70, \gamma_{\rm SF} = 0.20$) for SAGA and ELVES late-type spirals improves the exact same 300 kpc `ALL4` log-posterior by **`+19.8` in $-2\ln P$** (`-753.33 -> -743.43`, raising $r_{\rm host}$ from `2.55 -> 3.24`) and pushes `ALL4` MAP $f_{\rm disk} \to \mathbf{1.000}$; combined with cutting SAGA strictly to $R_{\rm host} \le R_{\rm vir}({\rm SF})$, SAGA's tertile rates become completely flat (`3.41 -> 2.81 -> 3.28` per $10^{12}\,M_\odot$, ratio **`1.04x`**), `MW + ELVES + SAGA`'s preference for $f_{\rm disk}=0.15$ over `0.67` **vanishes completely** (`+17.75 -> -0.96`) even with smooth $f_{\rm surv}(M_\star)$ unchanged, `ALL4` vs. (`MES` + `EDWARF`) drops from `30.53` to **`13.70`**, and `ALL4` MAP $f_{\rm disk}$ moves to **`0.942`** ($\Delta(-2\ln P) = 0.08$ from `1.000`).
3. **Why `ALL4` lands at $f_{\rm disk} = 0.67\text{--}0.70$, and why removing the slope artifact removes the "measurement"**: At $f_{\rm disk} = 0.15$, `MW + ELVES + SAGA` compensates by raising $\log M_{\star,10}$ to `8.09`, which explodes the diskless ELVES-Dwarf prediction to **`126.9`** vs. `29` observed ($\Delta(-2\ln\mathcal{L}) \approx 64$ penalty on ELVES-Dwarf). Forcing all 4 surveys together compromises at $f_{\rm disk} = 0.671$ at a joint cost of **`30.68`** in $-2\ln\mathcal{L}_{\rm data}$ (`30.53` in $-2\ln P$). Once $f_{\rm disk}$ is decoupled from the intra-MW-mass slope (`flat_mwmass_fdisk`), the `ALL4` vs. (`MES` + `EDWARF`) tension drops from `30.53` to **`11.38`**, and the joint 4-regime MAP moves to **$f_{\rm disk} = 1.000$** (disfavoring `0.67` by `5.07`; MCMC `0.908`, 95% CI `[0.723, 0.995]`)—matching the fact that normalized satellite counts per $10^{12}\,M_\odot$ in ELVES-Dwarf (`2.97/dex` in `[6.5, 7.5]`) are equal to, not $1/f_{\rm disk}$ above, ELVES (`2.82/dex`) and SAGA (`3.23/dex`). Even in the consistent-cut decoupled model (`ALL4` MAP `0.791`), $f_{\rm disk} = 1.00$ sits only $\Delta(-2\ln P) = 1.91$ away. Hence **baryonic-disk disruption is NOT measured by these data**.

**Consequences for interpreting the ELVES-Dwarf overprediction**:
- **What depends on the joint-fit tension**: The headline `1.75x–1.89x` global ELVES-Dwarf confirmed overprediction (`50.9` vs. `29` on `ext37`, `56.7` vs. `30` on `all39`) is directly coupled to the compromised baseline $f_{\rm disk} = 0.67\text{--}0.70$ and $\log M_{\star,10} = 7.05\text{--}7.10$. Under `ALL4_flat_mwmass_fdisk` ($f_{\rm disk} \to 1.00$), the `ext37` MAP prediction drops from `51.7` to **`41.7`** (MCMC `44.8 [41.1, 49.1]`), which is only `1.44x` above `29` confirmed and `1.19x` above the `35.15` $P_{\rm sat}/C$-weighted count, while the 15 lowest-mass hosts (`[7.0, 8.5)`) are *underpredicted* (`6.6` vs. `11.0` confirmed) and `[8.5, 9.2)` agrees closely (`11.7` vs. `10.0`). Thus the global total excess in the baseline fit should not be overinterpreted as an unalloyed dwarf-host CDM deficit.
- **What IS robust and strictly internal to ELVES-Dwarf**: Testing satellite rate per unit $M_{\rm vir}\,f_{\rm area}$ strictly **within** ELVES-Dwarf alone (zero MW/ELVES/SAGA data) compares the 28 lower-mass hosts ($\log M_\star \in [7.0, 9.2)$) against the 9 massive LMC-mass external hosts ($[9.2, 10.0)$):
  - **`ext37` confirmed**: `21` (`10.17` per $10^{12}\,M_\odot$) vs. `8` (`3.45` per $10^{12}\,M_\odot$) — a **`2.94x`** drop (Poisson $2\Delta\ln\mathcal{L} = 7.62, p = 0.0058$; free-$r$ NB $2\Delta\ln\mathcal{L} = 4.10, p = 0.0428$, raising $r_{\rm dwarf}$ from $1.00 \to 1.70$).
  - **`ext37` $P_{\rm sat}/C$-weighted**: `25.53` (`12.36`) vs. `9.62` (`4.15`) — **`2.98x`** drop (Poisson $2\Delta\ln\mathcal{L} = 9.41, p = 0.0022$; free-$r$ NB $2\Delta\ln\mathcal{L} = 6.10, p = 0.0135$, raising $r_{\rm dwarf}$ from $1.74 \to 4.58$).
  - **`all39` confirmed / $P_{\rm sat}/C$-weighted**: `21` vs. `9` (**`3.20x`**, Poisson $p = 0.0021$, NB $p = 0.0233$) and `25.53` vs. `10.62` (**`3.30x`**, Poisson $p = 0.0005$, NB $p = 0.0057$, $r_{\rm dwarf}: 1.51 \to 4.35$).
  Thus the **relative** satellite deficit in the massive LMC-mass dwarf hosts (`[9.2, 10.0)`) is an internal feature of ELVES-Dwarf itself (and accounts for a substantial part of its apparent overdispersion), independent of the joint 4-regime fit.

---

### 4.3 Baseline Bin-Level Posterior-Predictive Checks & Aperture/Catalog Sensitivities

For transparency and direct comparison with the host-level likelihood tests above, Tables 4.5–4.6 preserve the bin-summed posterior-predictive checks and catalog-cut MAP sensitivities of the baseline model. Notice why Table 4.5 gave a misleadingly benign picture on its own: aggregating across hosts into 3–5 survey-wide mass bins with host-scatter variance $r_{\rm host} = 2.50$ washes out both the host-mass scaling trends inside SAGA/ELVES and the $\sim 26\text{--}33$ likelihood cost of forcing shared parameters across subsets.

#### Table 4.5: Per-Regime Bin-Summed Posterior Predictive Goodness-of-Fit (Baseline Joint DMO & Orphan-Inclusive)
| Regime (Bins) | Obs Total | Pred Total (DMO) | $\chi^2_{\rm obs}$ (df) | PP $p_{\chi^2}$ (DMO) | PP $p_{\rm tot \le obs}$ (DMO) | Bin $z$-Scores (DMO) | PP $p_{\chi^2}$ / $p_{\rm le}$ ($A_{\rm orph}=1.8$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| MW DES+PS1 (5 $M_V$ bins) | 34.0 | $38.7 \pm 11.4$ | 5.24 (5) | 0.330 | 0.391 | $[+0.35, -1.95, -0.25, +0.86, +0.73]$ | 0.266 / 0.463 |
| ELVES (28 hosts, 4 $M_\star$ bins) | 301.1 | $339.2 \pm 55.5$ | 5.05 (4) | 0.247 | 0.254 | $[-1.70, +0.40, +0.99, -1.02]$ | 0.302 / 0.318 |
| SAGA DR3 (101 hosts, 3 $M_\star$ bins) | 360.0 | $371.5 \pm 41.2$ | 4.30 (3) | 0.216 | 0.411 | $[+1.52, -0.54, -1.30]$ | 0.196 / 0.426 |
| ELVES-Dwarf (37 ext, 3 $M_\star$ bins) | 29.0 (35.15 wt) | $50.9 \pm 11.8$ | 6.23 (3) | 0.097 | 0.0191 | $[-2.31, -0.64, -0.71]$ | 0.053 / 0.0058 |
| ELVES-Dwarf (all 39, 3 $M_\star$ bins) | 30.0 (36.15 wt) | $56.7 \pm 12.6$ | 7.79 (3) | 0.057 | 0.0070 | $[-2.54, -0.94, -0.67]$ | 0.031 / 0.0031 |

#### Table 4.6: Deterministic MAP Sensitivity to SAGA Aperture, ELVES Confirmed-Only & High-Mass SHMR Knee
| MAP Variant (Baseline Smooth $f_{\rm surv}$) | $\log M_{\star,10}$ | $\beta_{\rm shmr}$ | $f_{\rm disk}$ | $r_{\rm host}$ | $N_{\rm MW}(M_V\le 0)$ | ELVES (Obs / Pred) | SAGA (Obs / Pred) | ELVES-Dwarf ext37 (Obs / Pred) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Fiducial Baseline ($m_{\rm pivot}=11.30$) | 7.096 | 2.403 | 0.671 | 2.55 | 194.2 | 301.1 / 338.6 | 360 / 368.3 | 29 / 51.7 |
| SAGA Cut Strictly to $R_{\rm proj} \le R_{\rm vir}(\text{Bayes})$ | 7.026 | 2.394 | 0.635 | 2.92 | 187.1 | 301.1 / 306.6 | 320 / 331.6 | 29 / 48.3 |
| ELVES Confirmed-Only (267 sats) | 7.095 | 2.472 | 0.653 | 2.55 | 180.1 | 267.0 / 322.1 | 360 / 360.3 | 29 / 49.5 |
| High-Mass SHMR Knee $m_{\rm pivot} = 11.73$ | 7.116 | 2.351 | 0.629 | 2.56 | 201.4 | 301.1 / 336.6 | 360 / 365.4 | 29 / 54.0 |

---

## 5. Extreme-Value / Tail-Probability Look-Elsewhere Analysis of "Too-Many-Satellites" Dwarf Hosts

### 5.1 Exact Dwarf-Only Overdispersion LRT & Host-Specific Tail-Probability Look-Elsewhere Controls
Because the baseline joint fit overpredicts the 39-host ELVES-Dwarf confirmed total ($56.7$ vs. $30$) and reflects cross-subset tensions (Sec. 4.1–4.2), simulating from the uncalibrated joint mean artificially inflates both the upper extreme-value probabilities and the empty-host Poisson discrepancy. Table 5.1 therefore uses **exact mean-matched controls** calibrated strictly to the observed ELVES-Dwarf totals ($\sum\mu_i = 30.0$ confirmed and $\sum\mu_i = 36.15$ $P_{\rm sat}/C$-weighted, preserving $M_{\rm vir}\,f_{\rm area}$ scaling and **independent of MW, ELVES, SAGA, and $f_{\rm disk}$**), computed **exactly analytically** via Poisson-binomial recursion and cross-checked against $N_{\rm mock} = 10^5$ and $5\times 10^5$ Monte Carlo realizations (Table 7.4):

- **Exact dwarf-only NB vs. Poisson LRT** (at exact observed mean $\sum\mu_i = 30.0$):
  - `all39` ($M_{\rm vir}\,f_{\rm area}$ scaling): **$r_{\rm dwarf, MLE} = 0.985$**, $2\Delta\ln\mathcal{L} = 6.22$, one-sided **$p = 0.0063$** (`ext37`: $r = 1.038, 2\Delta\ln\mathcal{L} = 5.52, p = 0.0094$; fiducial-model shape gives $r = 0.997, 2\Delta\ln\mathcal{L} = 6.01, p = 0.0071$).
  - At $\sum\mu_i = 30.0$, pure Poisson yields $E[N_0] = 20.49$ empty hosts (exact $P(N_0 \ge 21) = 0.501$), showing that the 21 empty hosts alone do *not* reject Poisson; rather, the $2.5\sigma$ overdispersion signal arises from the joint host-count distribution combining 21 empty hosts, two 4-satellite lower-mass hosts (`DDO 161`, `NGC 4214`), and the $3\times$ satellite paucity of the massive LMC-mass dwarf hosts (`[9.2, 10.0)`, Sec. 4.2). Notably, restricting strictly to the **28 lower-mass hosts** ($\log M_\star < 9.2$, 21 confirmed satellites, 18 empty hosts) still yields strong internal overdispersion: **$r_{\rm lo28, MLE} = 0.575$**, $2\Delta\ln\mathcal{L} = 6.87$, one-sided **$p = 0.0044$** (whereas fitting all 39 hosts with a two-rate split at $\log M_\star = 9.2$ gives $r_{\rm 2r, MLE} = 1.75, 2\Delta\ln\mathcal{L} = 2.37, p = 0.062$).

- **Why the unweighted count maximum $P(\max_{39} N_i \ge 4)$ is misleading**:
  Across the 39 ELVES-Dwarf hosts, expected counts $\mu_i \propto M_{\rm vir,i}\,f_{\rm area,i}$ vary by $17.4\times$ ($0.135$ for `ESO 252-001` to $2.344$ for `IC 5332` at $\sum\mu_i = 30.0$). The **11 massive hosts** ($\log M_\star \ge 9.2$: 9 external + LMC + M33) carry $17.35$ of the $30.0$ expected satellites, even though they are observed with only `9` confirmed satellites and **at most `2`** in any host (`NGC 0045`). Consequently, under single-rate $\sum\mu_i = 30.0$:
  - **Poisson ($r=\infty$)**: $E[\#_{39}(N \ge 4)] = 0.979$, of which **`0.923`** (94.3%) comes from the 11 massive hosts ($\log M_\star \ge 9.2$) and only **`0.056`** from the 28 lower-mass hosts ($\log M_\star < 9.2$, all 28 external). Thus $P(\max_{39} \ge 4) = 0.6463$ is driven almost entirely by the massive hosts ($P(\max_{11,\rm hi} \ge 4) = 0.6260$), while for the **28 lower-mass external hosts** (where both `DDO 161` at $\log M_\star = 8.40$ and `NGC 4214` at $\log M_\star = 8.87$ reside) it is only **`5.42%`** ($P(\#_{28}(N\ge 4) \ge 2) = 0.14\%$).
  - **Fiducial $r = 2.50$ / Dwarf MLE $r = 0.985$**: $E[\#_{39}(N \ge 4)] = 1.476$ (`1.314` in $\log M_\star \ge 9.2$, `0.162` in $< 9.2$) and $1.876$ (`1.543` vs. `0.333`), so $P(\max_{28,\rm lo} \ge 4)$ is only **`15.01%`** (`1.11%` for $\ge 2$) at $r = 2.50$ and **`28.58%`** (`4.29%` for $\ge 2$) at $r = 0.985$ (vs. $79.5\%$ and $86.7\%$ across all 39).

- **Exact host-specific tail-probability look-elsewhere statistic**:
  To place heterogeneous-mass hosts on an equal statistical footing without imposing an arbitrary mass cut, define each host's own exact upper-tail probability $p_i(k) = P(N_i \ge k \mid \mu_i, r)$. At any single-host threshold $p_*$, host $i$ reaches a count at least as extreme as $p_*$ with exact discrete probability $q_i(p_*) = \max\{p_i(k) : p_i(k) \le p_*\}$ (so massive hosts with $\log M_\star \ge 9.2$ require $k \ge 6\text{--}9$ under Poisson and $8\text{--}14$ under $r=0.985$ to match `DDO 161`'s $k = 4$ at $\mu_{30} = 0.413$). For any host subset $S$:
  $$P_{\rm LE}(S; p_*) \equiv P\!\left(\min_{i \in S} p_i(N_i) \le p_*\right) = 1 - \prod_{i \in S}\!\bigl[1 - q_i(p_*)\bigr], \qquad P_{\rm LE, 2}(S; p_*) \equiv P\!\left(\#\{i \in S : p_i(N_i) \le p_*\} \ge 2\right)$$
  and we also evaluate the stricter exact joint probability $P_{\rm LE, joint}(S) \equiv P\bigl(p_{(1)} \le p_{\rm DDO161}(4) \;\wedge\; p_{(2)} \le p_{\rm NGC4214}(4)\bigr)$ via exact Poisson-binomial recursion. Across observed hosts at $\sum=30.0$, `DDO 161` ($k=4, \mu_{30}=0.413$) always has the smallest single-host tail probability (`0.00087` Pois, `0.00304` $r=2.50$, `0.00742` $r=0.985$); `NGC 4214` ($k=4, \mu_{30}=0.767$) is second-most extreme at Poisson (`0.00786`) and $r=2.50$ (`0.02004`), and third at $r=0.985$ (`0.03579`, marginally behind `DDO 046` with $k=2, \mu_{30}=0.227, p=0.03429$), while `UGC 05423` ($k=2, p=0.056\text{--}0.075$) and `NGC 4700` ($k=2, p=0.151\text{--}0.166$) are unremarkable.

### Table 5.1: Exact Host-Specific Tail-Probability Look-Elsewhere Controls (Primary, Joint-Fit-Independent) & Sensitivity / Uncalibrated References
| Control / Model ($\sum_{39}\mu_i$, Dispersion $r$) | $p_{\rm DDO161}$ ($k\ge 4$) | $p_{\rm NGC4214}$ ($k\ge 4$) | **$P_{\rm LE}(\min_{39} p_i \le p_{\rm DDO161})$** (`ext37` / `lo28`) | $P_{\rm LE}(\min_{39} p_i \le p_{\rm NGC4214})$ | **$P_{\rm LE,2}(\le p_{\rm NGC4214})$** (`joint`) | **$P(\max_{28,\rm lo}\ge 4)$** ($E_{\ge 4}$: `lo28` / `all39`) | $E[N_0]$ ($P\ge 21$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Single-Rate $\sum=30.0$ (Poisson, $r=\infty$)** | 0.00087 | 0.00786 | **0.0148** (0.0144 / 0.0106) | 0.1268 | **0.0081** (0.0017) | **0.0542** (0.056 / 0.979) | 20.49 (0.501) |
| **Single-Rate $\sum=30.0$ (Fiducial $r=2.50$)** | 0.00304 | 0.02004 | **0.0649** (0.0618 / 0.0437) | 0.3644 | **0.0744** (0.0218) | **0.1501** (0.162 / 1.476) | 22.09 (0.712) |
| **Single-Rate $\sum=30.0$ (Dwarf MLE $r=0.985$)** | 0.00742 | 0.03579 | **0.1846** (0.1749 / 0.1290) | 0.5986 | **0.2274** (0.1009) | **0.2858** (0.333 / 1.876) | 23.93 (0.883) |
| **Single-Rate $\sum=36.15$ (Poisson, $r=\infty$)** | 0.00172 | 0.01466 | **0.0321** (0.0306 / 0.0222) | 0.2619 | **0.0367** (0.0078) | **0.1012** (0.106 / 1.591) | 18.38 (0.224) |
| **Single-Rate $\sum=36.15$ (Fiducial $r=2.50$)** | 0.00553 | 0.03322 | **0.1244** (0.1168 / 0.0830) | 0.5377 | **0.1769** (0.0618) | **0.2458** (0.279 / 2.134) | 20.23 (0.463) |
| **Single-Rate $\sum=36.15$ (Dwarf MLE $r=0.985$)** | 0.01236 | 0.05355 | **0.2839** (0.2696 / 0.1986) | 0.7465 | **0.3918** (0.1965) | **0.4138** (0.526 / 2.534) | 22.36 (0.739) |
| *Two-Rate Split ($\sum_{\rm lo28}=21, \sum_{\rm hi11}=9$; Pois)*† | *0.00535* | *0.04039* | *0.0937 (0.0865 / 0.0666)* | *0.5344* | *0.1742 (0.0469)* | *0.2676 (0.308 / 0.438)* | *18.66 (0.272)* |
| *Two-Rate Split ($\sum_{\rm lo28}=21, \sum_{\rm hi11}=9$; $r=2.50$)*† | *0.01458* | *0.07299* | *0.3097 (0.2978 / 0.2337)* | *0.8041* | *0.4771 (0.2343)* | *0.4948 (0.668 / 0.960)* | *20.48 (0.499)* |
| *Two-Rate Split ($\sum_{\rm lo28}=21, \sum_{\rm hi11}=9$; $r_{\rm 2r}=1.75$)*† | *0.01855* | *0.08244* | *0.3878 (0.3733 / 0.2935)* | *0.8544* | *0.5661 (0.3132)* | *0.5594 (0.800 / 1.151)* | *21.14 (0.585)* |
| *Uncalibrated Decoupled-Disk MAP ($\sum=46.9, r=2.43$)*‡ | *0.00953* | *0.06179* | *0.2259 (0.2138 / 0.1600)* | *0.7890* | *0.4533 (0.1699)* | *0.4109 (0.519 / 3.547)* | *18.24 (0.211)* |
| *Uncalibrated Baseline Fiducial MAP ($\sum=57.7, r=2.55$)*‡ | *0.02257* | *0.11005* | *0.4719 (0.4515 / 0.3540)* | *0.9521* | *0.8001 (0.4391)* | *0.6527 (1.022 / 4.740)* | *15.41 (0.035)* |

*Note: All primary values are exact analytic (machine precision) and verified against $N_{\rm mock}=10^5$ and $5\times 10^5$ MC realizations (Table 7.4). For the 31 strictly isolated hosts (`iso31`, containing `DDO 161` but not `NGC 4214`), single-rate $P_{\rm LE}(\min_{31,\rm iso} p_i \le p_{\rm DDO161})$ is `0.0122 / 0.0502 / 0.1442` at $\sum=30.0$ and `0.0245 / 0.0970 / 0.2273` at $\sum=36.15$ across $r=\infty / 2.50 / 0.985$. Conditioning strictly on $\sum_{39} N_i = 30$ via exact forward-backward DP ($N=2\times 10^5$ exact conditional draws per dispersion) yields slightly tighter tail-probability look-elsewhere values across all three dispersions: $P_{\rm LE}(\le p_{\rm DDO161}) = 0.0118 / 0.0567 / 0.1813$, $P_{\rm LE,2}(\le p_{\rm NGC4214}) = 0.0041 / 0.0450 / 0.2117$, and joint $0.0007 / 0.0109 / 0.0755$ (with $P(\max_{28,\rm lo} \ge 4) = 0.0465 / 0.1427 / 0.2927$). Replacing $M_{\rm vir}\,f_{\rm area}$ with Bayesian Moster+2013 $M_{\rm vir}\,f_{\rm area}$ or full forward-model SHMF+SHMR shapes ($f_{\rm disk}=1.00$ or $0.671$) shifts $P_{\rm LE}(\le p_{\rm DDO161})$ at $\sum=30.0$ only within `0.0107–0.0168` (Poisson), `0.0499–0.0713` ($r=2.50$), and `0.1481–0.1918` ($r=0.985$; mid-$p$ gives `0.0148 / 0.0607 / 0.1626`). †Exploratory a posteriori sensitivity conditioning on the observed $\log M_\star = 9.2$ rate split (Sec. 4.2); even within `lo28` alone, Poisson is rejected at $p=0.0044$ ($r_{\rm lo28, MLE} = 0.575$). ‡Tension-affected joint MAP predictions shown solely for comparison.*

**Revised conclusion on `DDO 161` and `NGC 4214`**: We **withdraw** the earlier statement that both `DDO 161` and `NGC 4214` are expected upper order statistics across Poisson and overdispersed controls. Using the proper host-specific tail-probability look-elsewhere statistic at single-rate $\sum\mu_i = 30.0$ confirmed satellites:
1. **Under pure Poisson scatter ($r = \infty$)**, `DDO 161` (`1.48%` look-elsewhere; `3.21%` at $\sum=36.15$) and the two-host extreme tail (`0.81%` for $\ge 2$ hosts as extreme as `NGC 4214`, `0.17%` jointly for `DDO 161` + `NGC 4214`) remain genuine $\sim 2.2\text{--}2.9\sigma$ outliers, consistent with the dwarf-only LRT rejecting Poisson ($p = 0.0063$).
2. **At the fiducial global scatter ($r = 2.50$)**, `NGC 4214` alone is unremarkable (`36.4%` for at least one host as extreme), whereas `DDO 161` (`6.49%` at $\sum=30.0$; `12.44%` at $\sum=36.15$) and the joint pair (`2.18%` at $\sum=30.0$; `6.18%` at $\sum=36.15$) remain borderline.
3. **Only under strong dwarf-host overdispersion ($r_{\rm dwarf, MLE} = 0.985$)**—which is itself inferred from the same 39-host dataset—do the single-rate look-elsewhere probabilities become moderate (`18.46%` for `DDO 161`, `22.74%` for $\ge 2$ hosts as extreme as `NGC 4214`, `10.09%` jointly; `28.39%` / `39.18%` / `19.65%` at $\sum=36.15$). Crucially, a leave-one-out check shows this moderation is largely in-sample: excluding `DDO 161` shifts the single-rate MLE to $r_{\rm LOO,38} = 1.66$ ($2\Delta\ln\mathcal{L} = 2.16, p = 0.071$; giving $P_{\rm LE}(\le p_{\rm DDO161}) = 10.65\%$ at $\sum=30.0$, or `6.46%` at the LOO rate $\sum=26.36$), and excluding both `DDO 161` and `NGC 4214` removes the global single-rate overdispersion signal altogether ($r_{\rm LOO,37} = 6.99, 2\Delta\ln\mathcal{L} = 0.09, p = 0.381$, giving $P_{\rm LE} = 2.86\%$; within `lo28` alone, excluding `DDO 161` still leaves $r_{\rm lo27} = 0.70, p = 0.027$). An exploratory *a posteriori* two-rate normalization accounting for the $\sim 3\times$ massive-host rate drop ($\sum_{\rm lo28}=21, \sum_{\rm hi11}=9$) also raises `DDO 161` to `9.37%` (Poisson) / `30.97%` ($r=2.50$) / `38.78%` ($r_{\rm 2r}=1.75$), demonstrating that `DDO 161`'s apparent extremity under single-rate scaling is coupled to both strong dwarf-host scatter and the low observed rate in massive LMC-mass hosts.

---

## 6. CDM vs. WDM Constraints & Decomposition of the Joint-Fit Shift

### 6.1 Primary Subset-Consistent Baselines & Joint Profile/MCMC Bounds

#### Table 6.1: CDM vs. WDM Profile-Likelihood and Bayesian MCMC Constraints
| Dataset / Systematic Branch | Max $\Delta\ln\mathcal{L}_{\rm WDM-CDM}$ | Profile 1-sided 95% CL ($2\Delta\ln\mathcal{L}=2.706$) | Profile 2-sided 95% CL ($2\Delta\ln\mathcal{L}=3.841$) | MCMC 95% CL Lower Bound ($M_{\rm hm}$ Upper) |
| :--- | :---: | :---: | :---: | :---: |
| **MW-Only (DMO, subset-consistent baseline)** | **$-0.0106$** | **$m_{\rm WDM} > 4.87\,\mathrm{keV}$** ($7.67\times 10^7$) | **$m_{\rm WDM} > 4.34\,\mathrm{keV}$** ($1.16\times 10^8$) | **$> 5.83\,\mathrm{keV}$** ($4.02\times 10^7$, $1/m$) |
| **External-Only (166 hosts, zero MW data)** | **$-0.0001$** | **$m_{\rm WDM} > 2.18\,\mathrm{keV}$** ($1.33\times 10^9$) | **$m_{\rm WDM} > 2.06\,\mathrm{keV}$** ($1.66\times 10^9$) | — |
| *Baseline Joint 4-Regime (DMO, smooth $f_{\rm surv}$)*† | $-0.0104$ | $> 5.47\,\mathrm{keV}$ ($5.06\times 10^7$) | $> 4.83\,\mathrm{keV}$ ($7.91\times 10^7$) | $6.23\,\mathrm{keV}$ ($\log M_{\rm hm}$) / $5.89\,\mathrm{keV}$ ($1/m$) |
| *Joint 4-Regime, Decoupled MW-Mass $f_{\rm disk}$ (`flat_mwmass`)* | $-0.0085$ | **$> 5.09\,\mathrm{keV}$** ($6.56\times 10^7$) | **$> 4.50\,\mathrm{keV}$** ($1.01\times 10^8$) | **$> 5.73\,\mathrm{keV}$** ($4.29\times 10^7$, $1/m$) |
| *Orphan-Inclusive Joint ($A_{\rm orph} = 1.8$)*† | $-0.0090$ | $> 5.09\,\mathrm{keV}$ ($6.56\times 10^7$) | $> 4.47\,\mathrm{keV}$ ($1.03\times 10^8$) | $> 5.35\,\mathrm{keV}$ ($5.47\times 10^7$, $1/m$) |
| *MW Isotropic Joint ($b_{\rm LMC} = 1.0$)*† | $-0.0186$ | $> 6.33\,\mathrm{keV}$ ($3.01\times 10^7$) | $> 5.57\,\mathrm{keV}$ ($4.74\times 10^7$) | $> 6.83\,\mathrm{keV}$ ($2.30\times 10^7$, $1/m$) |
| *MW NFW $c=12$ Radial Profile Joint*† | $-0.0179$ | $> 6.26\,\mathrm{keV}$ ($3.13\times 10^7$) | $> 5.51\,\mathrm{keV}$ ($4.93\times 10^7$) | — |

*†Joint 4-regime bounds are conditional on combining subsets that exhibit $\Delta(-2\ln\mathcal{L}_{\rm data}) = 30.7\text{--}33.0$ tension under the baseline smooth-$f_{\rm surv}$ model; see Table 6.2 for the exact shift decomposition.*

### 6.2 Quantitative Decomposition of the $+0.60\,\mathrm{keV}$ Shift ($4.87 \to 5.47\,\mathrm{keV}$)

#### Table 6.2: Sensitivity of the Frequentist 95% CL WDM Limit to $f_{\rm disk}$, SHMR Freedom & Consistent Cuts
| Profile-Likelihood Variant | CDM MAP $f_{\rm disk}$ | CDM MAP $\beta_{\rm shmr}$ | CDM MAP $\log M_{\star,10}$ | 1-sided 95% CL ($2\Delta\ln\mathcal{L}=2.706$) | 2-sided 95% CL ($2\Delta\ln\mathcal{L}=3.841$) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **MW-only (free $f_{\rm disk}$)** | 0.515* | 2.063 | 6.504 | **$> 4.87\,\mathrm{keV}$** | **$> 4.34\,\mathrm{keV}$** |
| **MW-only (fixed $f_{\rm disk} = 1.00$)** | 1.000 | 2.090 | 5.974 | **$> 4.84\,\mathrm{keV}$** | **$> 4.32\,\mathrm{keV}$** |
| **MW-only (fixed $f_{\rm disk} = 0.67$)** | 0.670 | 2.068 | 6.293 | **$> 5.35\,\mathrm{keV}$** | **$> 4.78\,\mathrm{keV}$** |
| MW-only (fixed $f_{\rm disk} = 0.50$) | 0.500 | 2.062 | 6.528 | $> 5.75\,\mathrm{keV}$ | $> 5.14\,\mathrm{keV}$ |
| `ALL4` baseline (smooth $f_{\rm surv}$) | 0.671 | 2.403 | 7.096 | $> 5.47\,\mathrm{keV}$ | $> 4.83\,\mathrm{keV}$ |
| **`ALL4` decoupled MW-mass $f_{\rm disk}$ (`flat_mwmass`)** | **1.000** | 2.463 | 6.791 | **$> 5.09\,\mathrm{keV}$** | **$> 4.50\,\mathrm{keV}$** |
| `ALL4` broken low-mass SHMR (smooth $f_{\rm surv}$) | 0.456 | 1.944 | 7.461 | $> 6.22\,\mathrm{keV}$ | $> 5.57\,\mathrm{keV}$ |
| `ALL4` broken SHMR + decoupled `flat_mwmass` $f_{\rm disk}$ | 0.793 | 2.048 | 7.173 | $> 5.48\,\mathrm{keV}$ | $> 4.98\,\mathrm{keV}$ |
| `ALL4` broken SHMR + free host slope $\gamma_h$ | 1.000 | 2.132 | 6.975 | $> 5.58\,\mathrm{keV}$ | $> 4.95\,\mathrm{keV}$ |
| `MW + ELVES + SAGA` (free $f_{\rm disk} \to 0.15$ floor!) | **0.150** | 2.231 | 8.088 | *7.66 keV (artifact)* | *6.83 keV (artifact)* |
| `MW + ELVES + SAGA` (fixed $f_{\rm disk} = 0.67$) | 0.670 | 2.340 | 7.139 | $> 5.66\,\mathrm{keV}$ | $> 5.04\,\mathrm{keV}$ |
| `MW + ELVES + SAGA` (fixed $f_{\rm disk} = 1.00$) | 1.000 | 2.422 | 6.811 | $> 5.26\,\mathrm{keV}$ | $> 4.68\,\mathrm{keV}$ |
| `ALL4` consistent-cut + `flat_mwmass` $f_{\rm disk}$ | 0.791 | 2.256 | 6.950 | $> 5.71\,\mathrm{keV}$ | $> 5.12\,\mathrm{keV}$ |

*\*Under WDM suppression, free `MW-only` raises $f_{\rm disk} \to 1.00$ to maximize surviving subhalos, matching `MW-only (fixed f_disk = 1.00)`.*

Table 6.2 demonstrates why the $+0.60\,\mathrm{keV}$ gain from `4.87` to `5.47 keV` must be qualified:
1. **`+0.48 keV` (80%) of the `+0.60 keV` gain comes purely from pinning $f_{\rm disk}$ near `0.67`**: In `MW-only`, fixing $f_{\rm disk} = 0.67$ already yields `5.35 / 4.78 keV` (vs. `4.84 / 4.32 keV` at $f_{\rm disk} = 1.00$), because stronger disk disruption leaves fewer surviving subhalos and forces faint UFDs into smaller $M_{\rm peak}$ halos.
2. **When $f_{\rm disk}$ is decoupled from the intra-MW-mass slope (`ALL4_flat_mwmass_fdisk`)**, $f_{\rm disk}$ returns to `1.000` and the joint 4-regime bound relaxes to **`5.09 / 4.50 keV`** (only `+0.22 keV` above MW-only, matching the orphan-inclusive baseline `5.09 / 4.47 keV`).
3. **Uncontrolled disk-floor artifacts can severely overstate WDM bounds**: In `MW + ELVES + SAGA` without ELVES-Dwarf, the artificial floor $f_{\rm disk} = 0.15$ inflates the bound to `7.66 / 6.83 keV` (dropping to `5.26 / 4.68 keV` at $f_{\rm disk} = 1.00$).
4. **Conclusion on WDM**: While **no** subset or model variant prefers WDM over CDM, the most conservative, tension-free frequentist lower limit is the **MW-only** bound **$m_{\rm WDM} > 4.87\,\mathrm{keV}$** (1-sided 95% CL; **$> 4.34\,\mathrm{keV}$** 2-sided), with joint 4-regime extensions spanning **$5.09\text{--}5.71\,\mathrm{keV}$** depending on disk survival, SHMR curvature, and external faint-end cuts (and **`5.09 keV`** with $A_{\rm orph} = 1.8$ orphans restored).

---

## 7. Convergence Tables (+1 Step Beyond) & Analytic Limiting-Case Tests

### Table 7.1: $M_{\rm peak}$ Quadrature Convergence (operating point $N_{\rm grid} = 200$, checked to $400$ and $800$)
| $N_{\rm grid}$ | $\sum \mu_{\rm MW, det}$ | $\sum \mu_{\rm MW, int}$ | $\sum \mu_{\rm ELVES}$ | $\sum \mu_{\rm EDWARF, ext37}$ |
| :---: | :---: | :---: | :---: | :---: |
| 50 | 40.783591 | 103.001435 | 311.266264 | 50.968627 |
| 100 | 40.780954 | 102.997273 | 311.267834 | 50.972624 |
| **200 (fiducial)** | **40.780954** | **102.997273** | **311.267835** | **50.972622** |
| **400 (+1 beyond)** | **40.780954** | **102.997273** | **311.267835** | **50.972622** |
| **800 (+2 beyond)** | **40.780954** | **102.997273** | **311.267835** | **50.972622** |

Shift from $200 \to 800$: $< 10^{-11}$ relative across all regimes.

### Table 7.2: Radial Projection & MW Completeness Quadrature Convergence (operating point $N_r = 250$, checked to $500$)
| $N_r$ | $N_{\rm MW, corr}^{\rm pop}$ | $C_{\rm MW}[-2, 0]$ | $C_{\rm proj}(0.50)$ | $C_{\rm proj}(0.67)$ |
| :---: | :---: | :---: | :---: | :---: |
| 50 | 214.72142 | 0.051224 | 0.653031 | 0.821446 |
| 100 | 214.76266 | 0.051201 | 0.653523 | 0.821160 |
| **250 (fiducial)** | **214.75437** | **0.051205** | **0.653728** | **0.821191** |
| **500 (+1 beyond)** | **214.75411** | **0.051205** | **0.653773** | **0.821178** |

Shift from $250 \to 500$: $1.2\times 10^{-6}$ relative in $N_{\rm MW, corr}$, $4.5\times 10^{-5}$ in $C_{\rm proj}(0.5)$.

### Table 7.3: Hierarchical DE-MCMC Convergence (Baseline Joint 4-Regime CDM, 32 walkers; operating point 4000, checked to 8000)
| MCMC Steps | $\max\hat{R}$ | $\tau_{\max}$ | $\mathrm{ESS}_{\min}$ | $\log M_{\star,10}$ | $\beta_{\rm shmr}$ | $f_{\rm disk}$ | $\log\mathcal{M}_{50}$ | $r_{\rm host}$ | $N_{\rm MW}(M_V\le 0)$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 1000 | 1.0442 | 21.5 | 967 | 7.0537 | 2.4230 | 0.6982 | 7.4167 | 2.549 | 185.1 |
| 2000 | 1.0261 | 26.8 | 1553 | 7.0603 | 2.4202 | 0.6895 | 7.4419 | 2.532 | 186.2 |
| **4000 (fiducial)** | **1.0112** | **27.4** | **3038** | **7.0478** | **2.4134** | **0.7038** | **7.4651** | **2.503** | **186.4** |
| **8000 (+1 beyond)** | **1.0065** | **27.5** | **6056** | **7.0481** | **2.4200** | **0.7068** | **7.4500** | **2.526** | **188.2** |

Shift from $4000 \to 8000$: $|\Delta\log M_{\star,10}| = 0.0003$, $|\Delta\beta| = 0.0066$, $|\Delta f_{\rm disk}| = 0.0030$. All three additional revision chains also converged cleanly: `ALL4_flat_mwmass_fdisk` (4000 steps, $\max\hat{R} = 1.0115$), `ELVES_plus_SAGA_only` (3000 steps, $\max\hat{R} = 1.0198$), and `ELVES_Dwarf_ext37_only` (6000 steps, $\max\hat{R} = 1.0265$, $\mathrm{ESS}_{\min} = 1711$).

### Table 7.4: ELVES-Dwarf Extreme-Value Monte Carlo Convergence & Exact Analytic Cross-Check (operating point $N_{\rm mock} = 10^5$, checked to $5\times 10^5$ & exact)
| $N_{\rm mock}$ | Fid. PP $P(N_{\rm DDO161} \ge 4)$ | Fid. PP $P(\max_{39} \ge 4)$ | Mean-Matched ($\sum=30, r=0.985$) $P_{\rm LE}(\le p_{\rm DDO161})$ | Mean-Matched ($\sum=30, r=0.985$) $P_{\rm LE,2}(\le p_{\rm NGC4214})$ | Mean-Matched ($\sum=30, r=0.985$) $P(\max_{28,\rm lo}\ge 4)$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $5\times 10^3$ | 0.0238 | 0.9932 | — | — | — |
| $2\times 10^4$ | 0.0238 | 0.9943 | — | — | — |
| **$10^5$ (MC check)** | **0.0222** | **0.9937** | **0.1838** | **0.2273** | **0.2848** |
| **$5\times 10^5$ (+1 beyond)** | **0.0226** | **0.9939** | **0.1840** | **0.2267** | **0.2854** |
| **Exact Analytic (Primary)** | — | — | **0.1846** | **0.2274** | **0.2858** |

### Analytic Limiting-Case Tests
1. **Kim, Peter & Hargis (2018, PRL Eq. 7) exact benchmark**: $B=0, A_{\rm orph}=1, f_{\rm disk}=1, f_{\rm occ}=1, f_{\rm WDM}=1$ yields $N_{\rm DMO}(M_{\rm peak} > 10^8\,M_\odot \mid 1.25\times 10^{12}) = 296.09437738723$ vs. exact analytic $296.09437738725$ (relative error $6.83\times 10^{-14}$).
2. **CDM limit ($M_{\rm hm} \to 0$) & exact Liu+2026 Eq. 11**: $\max|f_{\rm WDM}(M_{\rm peak}; 0) - 1| = 0.0$; $M_{\rm hm}(3\,\mathrm{keV}) = 4.300\times 10^8\,M_\odot$, $M_{\rm hm}(6.20\,\mathrm{keV}) = 3.235\times 10^7\,M_\odot$.
3. **Zero-scatter unbroken power-law SHMR limit** ($\sigma_M = 0.02, B=0, M_{\rm pivot}\to\infty, \beta=2.0$): numerical SMF slope $d\log_{10} N/d\log_{10} M_\star = -0.435020$ vs. analytic $-\alpha_{\rm sh}/\beta = -0.435000$ ($|\Delta| = 1.98\times 10^{-5}$).
4. **Baryonic-disk tidal disruption limits**: $f_{\rm surv}(10^4\,M_\odot) = 0.9999993 \to 1.0$; $f_{\rm surv}(10^{15}\,M_\odot) = 0.5500028 \to f_{\rm disk} = 0.55$ ($|\Delta| = 2.84\times 10^{-6}$).
5. **Host-level Gamma-Poisson exactness**: Poisson limit ($r = 10^6$) matches `scipy.stats.poisson.logpmf` to $0.0$; 2-cell PMF sums to $1.000000$ ($|\Delta| = 1.11\times 10^{-16}$) with exact cross-cell covariance $\mathrm{Cov}(k_1,k_2) = 0.192500$ vs. analytic $\mu_1\mu_2/r = 0.1925$ ($|\Delta| = 1.39\times 10^{-16}$).

---

## 8. Scope, Caveats, and What Remains Open

- **Scope**: Results apply to satellite populations within: *(i)* $r \le 300\,\mathrm{kpc}$, $M_V \le 0$ ($M_\star \gtrsim 10^{2.2}\,M_\odot$), $r_{1/2} \ge 10\,\mathrm{pc}$ in the MW (DES+PS1); *(ii)* $R_{\rm proj} \le r_{\rm cover}$ ($\le R_{\rm vir}$ for 24/28 hosts; capped at $C_{\rm proj} \le 1$) and $\log M_\star \ge 6.0$ in ELVES; *(iii)* fixed projected aperture $R_{\rm proj} \le 300\,\mathrm{kpc}$ and $\log M_\star \ge 6.75$ in SAGA DR3 (where 65/101 = 64.4% of hosts have $R_{\rm vir}(\text{Bayes}) < 300\,\mathrm{kpc}$ and 40/360 = 11.1% of fitted satellites lie at $R_{\rm vir} < R_{\rm proj} \le 300\,\mathrm{kpc}$, explicitly tested in Tables 4.3 & 4.6); and *(iv)* $R_{\rm proj} \le R_{\rm vir}$ ($\sim 10\%$ 2D projection excess over 3D $r \le R_{\rm vir}$; Li+2026 Sec. 4) and $\log M_\star \ge 5.7$ (noting Li+2026 Sec. 3.3's 50% completeness limit near $\log M_\star \sim 5.7$ for $D > 8\,\mathrm{Mpc}$ hosts) in ELVES-Dwarf II, under a parametric SHMR and host-mass-dependent disk survival on a Bayesian Bryan-Norman $M_{\rm vir}$ scale.
- **Key modeling caveats**:
  1. **Cross-regime likelihood tensions**: Under the baseline 7-parameter single-power-law model, forcing shared parameters across MW and external surveys costs $\Delta(-2\ln\mathcal{L}_{\rm data}) = 32.96$ ($26.28$ for MW vs. ELVES+SAGA) and combining MW+ELVES+SAGA with ELVES-Dwarf costs $30.68$. All joint-fit parameters and joint WDM bounds ($5.47\,\mathrm{keV}$ baseline vs. $4.87\,\mathrm{keV}$ MW-only and $5.09\,\mathrm{keV}$ decoupled-disk) are explicitly conditional on this model specification.
  2. **Host halo-mass scaling & unmeasured disk disruption**: Using an all-galaxy Moster+2013 Bayesian $M_{\rm vir}(M_\star)$ relation plus SAGA's fixed $300\,\mathrm{kpc}$ aperture produces declining $N_{\rm sat}/(M_{\rm vir}\,{\rm cov})$ across host stellar mass in SAGA and massive ELVES hosts, which smooth $f_{\rm surv}(M_\star)$ absorbs by driving `MW+ELVES+SAGA` to $f_{\rm disk} = 0.15$. Once decoupled (`flat_mwmass_fdisk`), the data do not measure $f_{\rm disk} < 1$, leaving baryonic-disk tidal disruption degenerate with the SHMR normalization and host halo-mass calibration.
  3. **MW selection function**: Our MW model integrates Drlica-Wagner et al. (2020) Table 5's analytic 50% detectability contours over the empirical MW size–luminosity relation with scalar DES LMC boost $b_{\rm LMC} = 1.5$ rather than the full 4D position-dependent DES+PS1 classifier coupled to cosmological LMC-analog zoom-in realizations; this is bracketed via isotropic ($b_{\rm LMC} = 1.0$), NFW $c=12$, disk-depleted, and orphan-inclusive ($A_{\rm orph} = 1.8$) branches.
- **What remains open**: *(1)* Resolving the cross-regime likelihood tension between MW UFDs and external bright-satellite surveys—specifically testing whether the nearly flat SMF in `ELVES [6.0, 6.75)` and confirmed `ELVES-Dwarf [5.7, 6.5)` reflects residual surface-brightness/detection incompleteness near catalog limits or a genuine non-monotonic feature/break in the low-mass SHMR—with deeper Rubin/LSST MW ultra-faint searches and spectroscopic/SBF completion of external candidates; *(2)* calibrating individual host halo masses (accounting for spiral vs. elliptical SHMR differences and exact radial apertures) so baryonic-disk tidal disruption $f_{\rm disk}$ can be measured independently of intra-survey host-mass scaling; *(3)* explaining the internal $3\times$ satellite rate deficit in the 9 massive LMC-mass ELVES-Dwarf hosts ($\log M_\star \in [9.2, 10.0)$, NB $p = 0.0135\text{--}0.043$), strong dwarf-host overdispersion ($r_{\rm dwarf, MLE} = 0.985, p = 0.0063$; $r_{\rm lo28, MLE} = 0.575, p = 0.0044$), and rich low-mass systems such as `DDO 161` ($P_{\rm LE} = 1.48\%\text{--}18.46\%$ at single-rate $\sum = 30.0$ across $r = \infty \to 0.985$) with larger dwarf-host surveys (ID-MAGE, VST-SMASH); *(4)* measuring the true reionization occupation threshold $\mathcal{M}_{50}$ below $10^8\,M_\odot$; and *(5)* probing dark subhalos below $10^8\,M_\odot$ independently of baryonic modeling via strong gravitational lensing and stellar streams.
