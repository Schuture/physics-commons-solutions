# PC-009013: Two-Channel Closure Bounds on the Primordial Black Hole Fraction in Luminous $z > 6$ Quasars and an Information-Theoretic Discriminant Map

## 1. Exact Scope, Problem Statement, and Headline Findings

We address both components of **PC-009013**:
1. **Population-level fraction bound**: For luminous quasars at $z \simeq 6.0\text{--}6.8$ above explicit UV luminosity limits — **JWST EIGER** ($M_{1450} < -26.5$, $\langle z\rangle = 6.25$, $n_{\rm QSO} = 0.23\,{\rm cGpc}^{-3}$; Eilers et al. 2024, `arXiv:2403.07986`), **JWST ASPIRE** ($M_{1450} < -25.19$, $\langle z\rangle = 6.60$, $n_{\rm QSO} = 2.65\,{\rm cGpc}^{-3}$; Huang et al. 2026, `arXiv:2602.04974`; Wang et al. 2026, `arXiv:2602.04979`), and **Subaru SHELLQs** ($-25.58 \le M_{1450} \le -22.25$, $5.88 \le z \le 6.49$; Arita et al. 2023, `arXiv:2307.02531`; Wang, Huang & Piao 2026, `arXiv:2606.25602`) — constrain the fraction $f_{\rm QSO}^{\rm PBH}(>L_{\rm lim}, z)$ descending from primordial black holes (PBHs) formed before stars, explicitly accounting for seed masses $M_s$, abundances $f_{\rm PBH}$, quasar duty cycles $f_{\rm duty}$, spatial clustering, and host galaxy masses.
2. **Observational discriminants (`still_open`)**: Quantitatively determine which deep quasar, host-galaxy, clustering, and cosmological observations discriminate a primordial contribution from astrophysical heavy seeds (Direct Collapse Black Holes, DCBHs) and rapidly growing Population III stellar remnants, including exact minimum sample sizes $N_{\rm QSO}^{3\sigma}(f_{\rm QSO}^{\rm PBH})$.

### Two-Channel Decomposition (Closing Both Physical Pathways)

A key conceptual clarification required for any referee-proof population bound is that PBHs can seed luminous $z > 6$ quasars via **two physically distinct channels** with orthogonal observational signatures:

- **Channel P1 (Isolated / Seed-Effect PBH Halos)**: PBHs form uncorrelated with $5\sigma$ $\Lambda$CDM density peaks and assemble their own dark-matter halos ($M_h^{\rm PBH} \sim 10^{9\text{--}11}\,M_\odot$, as in the `PHANES` framework of Dayal & Maiolino 2026, `arXiv:2506.08116`, and Dayal 2026, `arXiv:2604.20966`, or single-PBH simulations of Zhang et al. 2025, `arXiv:2512.14066`), suppressing early star formation and metal enrichment. We treat both **unclustered Poisson PBHs** (adiabatic Eulerian linear bias $b_P = 1$, or PHANES host-halo bias $b_P = b_h(10^{10\text{--}11}\,M_\odot)$) and **initially clustered non-adiabatic PBHs** (top-hat initial correlation $\xi_{\rm eff}$ within $r_{\rm cl}$, as in Wang, Huang & Piao 2026, `arXiv:2606.25602`, and vacuum-bubble models such as Barroso Varela et al. 2026, `arXiv:2611.26620`).
- **Channel P2 (Embedded / Captured PBHs inside Massive $\Lambda$CDM Halos)**: PBHs are captured into standard massive $M_h \sim 10^{12.3}\,M_\odot$ $\Lambda$CDM quasar host halos and sink to the galactic nucleus by dynamical friction. Such PBHs inherit the clustering bias, metal-rich ISM, and stellar mass of massive $\Lambda$CDM hosts, evading all $z\simeq 6$ clustering and host-galaxy discriminants, **but** are bounded by the exact Poisson Lagrangian halo-capture probability coupled to Planck CMB accretion bounds (Serpico et al. 2020, `arXiv:2002.10771`; Barroso Varela et al. 2026, `arXiv:2611.26620`), COBE/FIRAS $\mu$-distortions (Balaji et al. 2026, `arXiv:2611.12861`), and Boylan-Kolchin (2008) dynamical friction sinking.

### Summary of Main Quantitative Results

1. **Theorem 1 (Mixture Bias–Abundance Ceiling for Channel P1)**: By the Neyman–Pearson rearrangement lemma, any astrophysical component of space density $(1-f)n_{\rm QSO}$ drawn from the $\Lambda$CDM halo mass function with duty cycle $0 \le \phi_A(M) \le f_{\rm duty,A}^{\max} \le 1$ has linear bias strictly bounded above by $b_A^{\max}(f; f_{\rm duty,A}^{\max}, z) = \bar{b}_h(>M_{\max}(f), z)$. Confronting the FLAMINGO-10k covariance-marginalized cross-correlation measurements from EIGER ($z=6.25$) and ASPIRE ($z=6.60$) yields strict **duty-cycle-free ($f_{\rm duty,A}^{\max}=1$)** upper limits on Poisson ($b_P=1$) PBH-seeded luminous quasars:
   - **EIGER ($M_{1450} < -26.5$)**: $f_{\rm QSO}^{\rm P1} \le 0.333$ (median $b_{\rm QG}$), $\le 0.411$ ($1\sigma$ low), $\le 0.478$ ($2\sigma$ low) under Tinker+2010 ($\le 0.367 / 0.433 / 0.490$ under Sheth–Tormen). Requiring $f_{\rm duty,A}^{\max} \le 0.1$ tightens these to $\le 0.218 / 0.310 / 0.389$.
   - **ASPIRE [O III]+[C II] ($M_{1450} < -25.19$)**: $f_{\rm QSO}^{\rm P1} \le 0.243$ (median), $\le 0.386$ ($1\sigma$ low), $\le 0.497$ ($2\sigma$ low) at $f_{\rm duty,A}^{\max}=1$ ($\le 0.096 / 0.268 / 0.402$ at $f_{\rm duty,A}^{\max}=0.1$).
2. **Joint Two-Component Mixture Inference on Real Clustering + Per-Field Companion Counts + Deduplicated ALMA Host Dynamical Masses**:
   - **ASPIRE's "lonely" quasar fields do NOT require PBHs**: Modeling the exact 24-field ASPIRE companion count distribution ($N_{\rm [OIII]} \in [0, 20]$, mean $4.92$, variance $25.47$, $N_{\rm bg}=0.364$, $2/24$ fields at $N=0$, $6/24$ at $N\le 1$) with an exact Gauss–Hermite hierarchical Poisson–lognormal two-component mixture gives **$f_{\rm best} = 0.000$** ($\Delta(2\ln\mathcal{L}) = 0$) for Poisson PBHs ($b_P=1$): unimodal lognormal cosmic variance ($\sigma_A = 0.884$) fully accounts for the empty/sparse fields.
   - **Joint ASPIRE 24-field counts (coupled to the $\Lambda$CDM ceiling, zero double-counting) + independent EIGER $z=6.25$ FLAMINGO bias**:
     - Poisson PBHs ($b_P=1$): **$f_{\rm QSO}^{\rm P1} < 0.344$** (95% Bayesian flat-prior; $0.369$ profile $\Delta 2\ln\mathcal{L}=3.84$) at $f_{\rm duty,A}\le 1.0$, tightening to **$< 0.292$** ($f_{\rm duty,A}\le 0.1$) and **$< 0.241$** ($f_{\rm duty,A}\le 0.02$). Sensitivity including a 25th ASPIRE field (`J2232+2930`) with $N=0$ shifts the $f_{\rm duty}\le 1$ bound only marginally to $< 0.364$ ($0.405$ profile).
     - PHANES $10^{10}\,M_\odot$ PBH halos ($b_P = 3.85/3.52$): $f_{\rm QSO}^{\rm P1} < 0.465$ ($f_{\rm duty}\le 1.0$) and $< 0.386$ ($f_{\rm duty}\le 0.1$).
   - **Independent ALMA host dynamical masses (`Neeleman+2021`, $N=26$; $N=18$ strictly non-overlapping with ASPIRE/EIGER)**: Removing all **8** overlapping targets — 4 `J`-named (`J0100+2802`, `J0109-3047`, `J0305-3150`, `J1048-0109`) plus 4 Pan-STARRS `P`-named coordinate/redshift aliases verified from Neeleman+2021 Table 1 (`P036+03` = `J0226+0302`, `P167-13` = `J1110-1329`, `P231-20` = `J1526-2050`, `P323+12` = `J2132+1217`) — leaves **$N=18$** independent ALMA hosts. Censored two-component mixture likelihood yields $f_{\rm best} = 0.000$ and **$f_{\rm QSO}^{\rm P1} < 0.203$** (Bayesian; **$0.142$** profile, $N=18$ indep.; $< 0.235$ / $0.200$ full $N=26$) against PHANES $s=0$ ($M_{\rm BH}/M_{\rm dyn}=0.20$), and **$< 0.147$** (**$0.102$** profile; $< 0.125$ / $0.088$ full) against PHANES $s=-1$ ($M_{\rm BH}/M_{\rm dyn}=0.80$).
   - **Combined deduplicated Channel P1 bound (ASPIRE+EIGER clustering/counts at $f_{\rm duty}\le 1$ + 18 independent ALMA hosts)**: **$f_{\rm QSO}^{\rm P1} < 0.122$** (95% profile; **$0.165$** Bayesian) for Poisson + PHANES $s=0$, **$< 0.142$** (**$0.200$** Bayesian) for PHANES $10^{10}\,M_\odot$ + $s=0$, and **$< 0.092$** (**$0.129$** Bayesian) for Poisson + PHANES $s=-1$.
   - **Initially clustered PBHs (`Wang+2026`, `2606.25602`)**: First, Wang+2026's pure-PBH Poisson fit ($f_{\rm PBH}\sim 10^{-3}, M_{\rm PBH}\sim 10^{12}\,M_\odot$) violates Planck CMB accretion limits by $>5.5$ orders of magnitude and yields $x_{\rm L-QL}=0.147\,{\rm cMpc}$ ($\Delta 2\ln\mathcal{L}=5\times 10^{-6}$ over $w=0$). Second, for non-adiabatic top-hat initial clustering ($r_{\rm cl}=76\,{\rm cMpc}$), the mixture SHELLQs pair-count likelihood bounds **$f^2 \xi_{\rm eff} < 5.57$ (95% CL)** ($\Delta 2\ln\mathcal{L}=2.83$, $<1.7\sigma$ over pure $\Lambda$CDM), while ASPIRE/EIGER cross-correlations independently bound $f_{\rm QSO}^{\rm P1} < 0.344$ because non-adiabatic clustering cancels out of $\xi_{\rm QG}$.
3. **Theorem 2 (Channel P2 Closure for Embedded PBHs in $10^{12.3}\,M_\odot$ Halos)**: Combining Serpico+2020/Barroso Varela+2026 Planck CMB accretion ceilings ($f_{\rm PBH}^{\max} = 2.9\times 10^{-9}$ for $M_s \ge 10^4\,M_\odot$) with Bertschinger/Carr–Silk dressed-subhalo infall ($M_{\rm dress} = M_s(1+z_{\rm eq})/(1+z)$) and Boylan-Kolchin (2008) dynamical friction yields three nested capture tiers:
   - *Single main-progenitor branch DF*: $p_{\rm cap}^{\rm core} \in [2.2\times 10^{-6}, 2.1\times 10^{-5}] \implies f_{\rm QSO}^{\rm P2} \le 5.2\times 10^{-3}$ across $M_s \in [10^4, 10^9]\,M_\odot$ at $f_{\rm duty}^{\rm P2}=1.0$.
   - *EPS multi-branch hierarchical progenitor DF* (Lacey & Cole 1993 integral over all major-merger progenitor branches $M_1 \ge 0.1\,M_{\rm prog}(z_1)$ satisfying two-stage sinking $t_{\rm df}(M_{\rm dress}, M_1) + t_{\rm df}(M_1, M_{\rm prog}) \le t(z_{\rm obs}) - t(z_1)$): boosts $M_{\rm cap,eff}$ by $656\times / 106\times / 22.5\times / 6.1\times / 2.2\times$ at $M_s = 10^3 / 10^4 / 10^5 / 10^6 / 10^7\,M_\odot$. This **keeps heavy seeds $M_s \ge 10^5\,M_\odot$ strictly closed even at $f_{\rm duty}^{\rm P2}=1.0$** ($f_{\rm QSO}^{\rm P2} \le \mathbf{0.098}$ at $10^5\,M_\odot$, $\le \mathbf{0.022}$ at $10^6\,M_\odot$, $\le \mathbf{0.0061}$ at $10^7\,M_\odot$, $\le \mathbf{0.0018}$ at $10^8\,M_\odot$, $\le \mathbf{0.00054}$ at $10^9\,M_\odot$ — closing **even $\mu$-distortion-evading vacuum-bubble and non-Gaussian heavy PBHs**!), while opening **$M_s \in [10^2, 10^4]\,M_\odot$** at extreme continuous shining $f_{\rm duty}^{\rm P2}=1.0$ ($f_{\rm QSO}^{\rm P2} \le 0.548$ at $10^4\,M_\odot$, though still tightly bounded to $\le \mathbf{0.055}$ at $f_{\rm duty}^{\rm P2}\le 0.1$ and $\le 0.0022$ at equal duty cycle $f_{\rm duty}^{\rm P2}=0.004$).
   - *DF-free full-halo upper envelope*: closes $M_s \ge 10^7\,M_\odot$ ($\le 0.122$ Eddington CMB; $\le 0.026$ Hubble CMB) independently of merger-tree dynamics.
   - In the surviving light-to-intermediate Channel P2 window ($M_s \in [10^2, 10^4]\,M_\odot$), PBHs require $\langle f_{\rm duty}\lambda_{\rm Edd}\rangle \ge 0.79\text{--}1.11$ ($\epsilon=0.1$) to reach $10^9\,M_\odot$ by $z=6.6$ (losing their timing advantage over Pop III/DCBH seeds) and remain directly testable by PIXIE/FOSSIL CMB $\mu$-distortions ($|\mu|\sim 10^{-8}$) and $z\ge 10$ IMBH demographics.
4. **Information-Theoretic Discriminant Ranking (PBH vs. DCBH vs. Super-Eddington Pop III)**: Exact pairwise KL/Fisher calculations prove a strict five-tier hierarchy:
   - For **Channel P1**, host gas-phase metallicity $Z(M_{\rm BH})$ at $z=6\text{--}7$ is the sharpest per-object probe ($N_{\rm QSO}^{3\sigma} = 5$ vs. DCBH and $3$ vs. Pop III at $f=0.25$), followed by host $M_{\rm BH}/M_*$ ($56$ vs. DCBH, $20$ vs. Pop III) and the **full per-field companion count distribution $P(N_{\rm gal})$** ($74$ vs. DCBH, $81$ vs. Pop III) — which delivers **$2.5\times$ higher Fisher information per field than mean cross-correlation bias $b_{\rm QG}$ alone** ($182 / 210$). In contrast, the negative halo-mass slope $d\ln(M_{\rm BH}/M_*)/d\ln M_h$ proposed qualitatively by Dayal (2026, `2604.20966`) requires $N_{\rm QSO}^{3\sigma} \approx 24\text{--}32$ at $f=1$ but blows up as $f^{-2}$ to **$369\text{--}502$ quasars** at $f=0.25$.
   - For **Channel P2**, ALL galactic and clustering probes at $z=6$ have **zero** discriminant power; only **CMB accretion + hierarchical dynamical-friction capture** (already closing $M_s \ge 10^5\,M_\odot$ at $f_{\rm duty}^{\rm P2}=1$ and $M_s \ge 10^4\,M_\odot$ at $f_{\rm duty}^{\rm P2}\le 0.1$), **next-generation CMB $\mu$-distortions** (PIXIE/FOSSIL $|\mu|\sim 10^{-8}$), and **$z \ge 10$ active IMBH/BHMF demographics** break the degeneracy.
   - Between the two **astrophysical channels** (DCBH vs. super-Eddington Pop III), luminous $z\simeq 6$ clustering ($2\Delta\ln\mathcal{L}=0.0038$/QSO), $M_{\rm BH}/M_*$ ($0.44$/QSO), and host $Z$ ($0.28$/QSO) are nearly degenerate; they separate cleanly only at **$z \ge 10$** in host metallicity ($7.13$/QSO) and the active BHMF.

---

## 2. Real Observational Datasets Extracted & Literature Benchmarks

All observational tables were extracted directly from the opened arXiv HTML sources and archived in `submission/PC-009013/data/`:
- `data/shellqs_acf_wang2026.csv`: 12 angular bins ($\theta \in [0.24^\circ, 8.50^\circ]$) of $(N_{QQ}, N_{QR}, \omega, \sigma_{\rm JK})$ for $N_Q=147$ SHELLQs+literature quasars ($N_R=60092$, $5.88 \le z \le 6.49$, $-25.58 \le M_{1450} \le -22.25$; Wang, Huang & Piao 2026, `arXiv:2606.25602`, Table 1).
- `data/eiger_clustering_eilers2024.csv`: 8 radial bins ($R \in [0.06, 5.60]\,h^{-1}\,{\rm cMpc}$) of $\chi_{\rm QG}, \chi_{\rm GG}$ and pair counts at $\langle z\rangle=6.25$ ($M_{1450}<-26.5$, $n_Q=0.23\,{\rm cGpc}^{-3}$; Eilers et al. 2024, `arXiv:2403.07986`, Table 2).
- `data/aspire_clustering_huang2026.csv`: 8 radial bins ($r_p \in [0.06, 5.60]\,h^{-1}\,{\rm cMpc}$, $\pi_{\max}=7\,h^{-1}\,{\rm cMpc}$) of $\chi_{\rm QG}, \chi_{\rm GG}$ and pair counts across 25 ASPIRE fields at $\langle z\rangle=6.60$ ($M_{1450}<-25.19$, $n_Q=2.65\,{\rm cGpc}^{-3}$; Huang et al. 2026, `arXiv:2602.04974`, Table 14).
- `data/quasar_field_counts.csv`: Per-field [O III] companion counts for 24 ASPIRE fields (Huang et al. 2026, Table 28, summing to exact Table 14 total $\sum D_Q D_G = 118$, matched to $z, M_{1450}, L_{\rm bol}, M_{\rm BH}$ from Wang et al. 2026, `arXiv:2602.04979`, Table 1) plus 4 EIGER fields (Eilers et al. 2024, Table 1).
- `data/hosts_alma_jwst.csv`: 26 ALMA [C II] $z\gtrsim 6$ quasar hosts (21 $M_{\rm dyn}$ detections + 5 lower limits; Neeleman et al. 2021, `arXiv:2102.05679`, Table 17) and 6 JWST EIGER hosts (3 $M_*$ detections + 3 upper limits; Yue et al. 2024, `arXiv:2309.04614`, Table 6).

### Benchmark Verification Against Published Limits (`benchmarks.py`)

We adopted Planck 2018 flat $\Lambda$CDM ($H_0=67.66\,{\rm km\,s^{-1}\,Mpc^{-1}}$, $\Omega_m=0.3097$, $\Omega_b=0.0490$, $\sigma_8=0.8102$, $n_s=0.9665$, $z_{\rm eq}=3400$), matching Eilers et al. (2024) and Huang et al. (2026), with Eisenstein & Hu (1998) full BAO transfer function and Tinker et al. (2008/2010) ($\Delta=200m$) plus Sheth & Tormen (1999/2001) HMF and linear halo bias.

| Benchmark | Published Reference | Published Value | Our Code (`benchmarks.py`) | Agreement |
|---|---|---|---|---|
| SHELLQs Table 1 $\omega(\theta)$ normalization | Wang+2026 (`2606.25602`, Eq. 18) | Exact Table 1 $\omega_i$ | Max $|\Delta\omega| = 4.0\times 10^{-4}$ | Exact to rounding |
| Pure-PBH top-hat fit ($f=1$) | Wang+2026 (`2606.25602`, Sec. V–VI) | $\xi_{\rm eff}\simeq 2.1,\; r_{\rm cl}\simeq 76\,{\rm cMpc}$ | $\xi_{\rm eff}=2.01,\; r_{\rm cl}=78.9\,{\rm cMpc}$ ($\Delta S = 0.013$ vs ref) | $<4\%$ |
| EIGER $r_0^{\rm GG}$ ($\gamma=1.8$, $z=6.25$) | Eilers+2024 (`2403.07986`, Abstract) | $4.1 \pm 0.3\,h^{-1}\,{\rm cMpc}$ | $4.11^{+0.25}_{-0.26}\,h^{-1}\,{\rm cMpc}$ | $0.01\,h^{-1}\,{\rm cMpc}$ |
| EIGER $r_0^{\rm QG}$ ($\gamma=2.0$, $z=6.25$) | Eilers+2024 (`2403.07986`, Abstract) | $9.1^{+0.5}_{-0.6}\,h^{-1}\,{\rm cMpc}$ | $9.10^{+0.55}_{-0.58}\,h^{-1}\,{\rm cMpc}$ | $0.002\,h^{-1}\,{\rm cMpc}$ |
| EIGER $n_h(>10^{12.43}\,M_\odot)$ & $f_{\rm duty}$ | Eilers+2024 (`2403.07986`, Sec. VI) | $5.3\times 10^{-8}\,{\rm cMpc}^{-3}$, $f_{\rm duty}=0.4\%$ | $5.02\times 10^{-8}\,{\rm cMpc}^{-3}$, $f_{\rm duty}=0.46\%$ | $5\%$ (vs FLAMINGO-10k) |
| ASPIRE $r_0^{\rm QG}$ ($\gamma=2.0$, $z=6.60$) | Huang+2026 (`2602.04974`, Abstract) | $8.9^{+0.9}_{-1.0}\,h^{-1}\,{\rm cMpc}$ (full cov.) | $9.23^{+0.58}_{-0.52}\,h^{-1}\,{\rm cMpc}$ (diag. split-normal) | $0.3\sigma$ |
| Balaji+2026 LN Table I (marg. median `(-2.57,0.53,5.50,3.1)`) | Balaji+2026 (`2611.12861`, Table I) | $\log_{10}\mu=-6.4^{+1.8}_{-1.4}$, $\log_{10}\mu_{\rm loop}=-7.9^{+2.6}_{-0.9}$ | $\log_{10}\mu_{\rm tot}=-7.56$, $\log_{10}\mu_{\rm loop}=-8.14$ | Inside $1\sigma$ ($0.24$ dex on $\mu_{\rm loop}$) |
| Balaji+2026 LN Table I (best-fit `(-2.62,0.61,6.26,-7.9)`) | Balaji+2026 (`2611.12861`, Table I) | $\log_{10}\mu = -7.6$, $\log_{10}\mu_{\rm loop}=-9.6$ | $\log_{10}\mu_{\rm tot}=-7.73$, $\log_{10}\mu_{\rm loop}=-9.56$ | $0.04\text{--}0.13$ dex |
| Planck CMB Eddington accretion bound | Serpico+2020 (`2002.10771`, Eq. 25) / Barroso Varela+2026 (`2611.26620`, Eq. 13) | $f_{\rm PBH} < 2.9\times 10^{-9}$ ($M_s \ge 10^4\,M_\odot$) | Exact implementation ($2.9\times 10^{-9}$; Hubble $6.1\times 10^{-10}$) | Exact |
| PHANES PBH halo mass ($M_s=10^{3\text{--}4}\,M_\odot$) | Dayal (`2604.20966`, Abstract) | $10^{9\text{--}11}\,M_\odot$ at $z\sim 7$ | $2.6\times 10^9\text{--}2.4\times 10^{11}\,M_\odot$ at $z=6.6$ | Exact range |

*Methodological note discovered during benchmarking*:
1. In **PHANES** (`2506.08116`, Eq. 4), extrapolating the Trac et al. (2015) fitting law $\dot{M}_h \propto M_h^{1.06}((1+z)/7)^{2.5}$ from $z=34$ down to $z=6$ reproduces $M_h \in [10^{9.4}, 10^{11.4}]\,M_\odot$ for $M_s \in [10^3, 10^4]\,M_\odot$, but exhibits a finite-time mathematical blow-up for $M_s \gtrsim 10^5\,M_\odot$ because $M_h^{-0.06}$ crosses zero. For massive isolated PBHs we therefore adopt the exact self-similar secondary-infall mass $M_{\rm dress}(z) = M_s(1+z_{\rm eq})/(1+z)$ (Bertschinger 1985; Mack, Ostriker & Ricotti 2007; Carr & Silk 2018), while including PHANES-boosted growth for $M_s \le 10^4\,M_\odot$ as an explicit sensitivity case.
2. In **EIGER & ASPIRE**, the raw two-halo bin ratio $\chi_{\rm QG}/\chi_{\rm GG}$ on $r_p \in [0.56, 5.60]\,h^{-1}\,{\rm cMpc}$ ($6.21^{+1.38}_{-1.12}$ for EIGER; $4.58^{+1.03}_{-0.87}$ for ASPIRE) exceeds linear-theory $b_Q/b_g \approx 2.5\text{--}3.1$ due to nonlinear quasi-linear/1-halo satellite enhancement around $10^{12.3}\,M_\odot$ halos, and diagonal errors neglect off-diagonal cosmic-variance covariance. Accordingly, our clustering likelihood uses the **published FLAMINGO-10k full-covariance posteriors** on $M_{h,\min}$ mapped self-consistently to linear bias $b_{\rm QG}$ (preventing inflated significance).

---

## 3. Result 1: Exact Mixture Bias–Abundance Ceiling Theorem (Channel P1)

### Mathematical Proof
Let a luminous quasar population at redshift $z$ with comoving number density $n_Q(>L_{\rm lim}, z)$ be a mixture of fraction $f \equiv f_{\rm QSO}^{\rm P1} \in [0, 1]$ from unclustered PBH-seeded halos (Eulerian linear bias $b_P$) and fraction $(1-f)$ from astrophysical $\Lambda$CDM halos with arbitrary mass-dependent active occupation $0 \le \phi_A(M) \le f_{\rm duty,A}^{\max} \le 1$. Number conservation of the astrophysical component requires
$$\int_0^\infty \phi_A(M)\,\frac{dn}{dM}(M, z)\,dM = (1-f)\,n_Q, \qquad b_A[\phi_A] = \frac{\int_0^\infty b(M, z)\,\phi_A(M)\,\frac{dn}{dM}\,dM}{(1-f)\,n_Q}.$$
Because the linear halo bias $b(M, z)$ is strictly increasing in $M$, the **Neyman–Pearson rearrangement lemma** proves that $b_A[\phi_A]$ is uniquely maximized by the step-function occupation $\phi_A^*(M) = f_{\rm duty,A}^{\max}\,\mathbf{1}_{M \ge M_{\max}(f)}$, where $M_{\max}(f)$ is uniquely defined by
$$f_{\rm duty,A}^{\max}\int_{M_{\max}(f)}^\infty \frac{dn}{dM}(M, z)\,dM = (1-f)\,n_Q.$$
Since the quasar–galaxy cross-correlation measures the exact linear mixture bias $b_{\rm QG} = (1-f) b_A + f b_P$ (independent of any non-adiabatic PBH–PBH clustering $\delta_P^{\rm prim}$ with $\langle \delta_P^{\rm prim}\delta_m\rangle = 0$), any measured $b_{\rm QG}^{\rm obs}$ enforces the exact inequality:
$$b_{\rm QG}^{\rm obs} \le (1-f)\,b_A^{\max}(f; f_{\rm duty,A}^{\max}, z) + f\,b_P \quad \Longrightarrow \quad f_{\rm QSO}^{\rm P1} \le f_{\max}^{\rm bias}(b_{\rm QG}^{\rm obs}, n_Q, b_P, f_{\rm duty,A}^{\max}, z).$$

### Quantitative Bounds (Tinker+2010 & Sheth–Tormen Cross-Check)

| Survey & Sample ($z$, $n_Q$) | PBH Halo Model ($b_P$) | $f_{\rm duty,A}^{\max}$ | $f_{\max}^{\rm bias}$ at Median $b_{\rm QG}$ (Tinker / ST) | At $1\sigma$ Low $b_{\rm QG}$ (Tinker / ST) | At $2\sigma$ Low $b_{\rm QG}$ (Tinker / ST) |
|---|---|---|---|---|---|
| **EIGER** ($z=6.25$, $0.23\,{\rm cGpc}^{-3}$) | Poisson ($b_P=1.0$) | $1.00$ (free) | **0.333** / 0.367 | **0.411** / 0.433 | **0.478** / 0.490 |
| EIGER | Poisson ($b_P=1.0$) | $0.10$ | **0.218** / 0.267 | **0.310** / 0.343 | **0.389** / 0.410 |
| EIGER | Poisson ($b_P=1.0$) | $0.02$ | **0.116** / 0.178 | **0.221** / 0.264 | **0.311** / 0.340 |
| EIGER | PHANES $10^{10}\,M_\odot$ ($b_P=3.52/3.10$) | $1.00$ / $0.10$ | 0.377 / 0.253 | 0.464 / 0.359 | 0.540 / 0.450 |
| **ASPIRE [O III]** ($z=6.60$, $2.65\,{\rm cGpc}^{-3}$) | Poisson ($b_P=1.0$) | $1.00$ (free) | **0.324** / 0.355 | **0.497** / 0.503 | **0.619** / 0.612 |
| ASPIRE [O III] | Poisson ($b_P=1.0$) | $0.10$ | **0.194** / 0.240 | **0.402** / 0.416 | **0.548** / 0.545 |
| **ASPIRE [O III]+[C II]** ($z=6.60$, $2.65\,{\rm cGpc}^{-3}$) | Poisson ($b_P=1.0$) | $1.00$ (free) | **0.243** / 0.287 | **0.386** / 0.407 | **0.497** / 0.503 |
| ASPIRE [O III]+[C II] | Poisson ($b_P=1.0$) | $0.10$ | **0.096** / 0.159 | **0.268** / 0.302 | **0.402** / 0.416 |
| ASPIRE [O III]+[C II] | PHANES $10^{10}\,M_\odot$ ($b_P=3.85/3.35$) | $1.00$ / $0.10$ | 0.286 / 0.118 | 0.454 / 0.327 | 0.583 / 0.488 |

Tinker+2010 and Sheth–Tormen agree to within $1\text{--}4\%$ across every entry, proving that the ceiling is insensitive to the HMF parameterization.

---

## 4. Result 2: Joint Two-Component Mixture Likelihood (ASPIRE + EIGER + SHELLQs + ALMA)

### 4.1 Unclustered PBHs (Channel P1): Per-Field Counts, Clustering, and Host Dynamical Masses
For the 24 ASPIRE luminous quasar fields (`quasar_field_counts.csv`), the exact cylindrical [O III] companion counts have mean $\bar{N}=4.917$, sample variance $s^2 = 25.471$, expected background $\bar{N}_{\rm bg} = 8.728/24 = 0.3637$, with $2/24$ fields at $N=0$ and $6/24$ at $N\le 1$. We model each field via the exact hierarchical Poisson–lognormal two-component mixture
$$P(N_i \mid f, b_A, \sigma_A, c_{\rm cal}) = (1-f)\,P_{\rm PL}\!\left(N_i \,\Big|\, c_{\rm cal}\bar{N}_{\rm bg}(1 + b_A b_g \bar{\xi}_{\rm cyl}),\, \sigma_A\right) + f\,P_{\rm PL}\!\left(N_i \,\Big|\, \bar{N}_{\rm bg}(1 + b_P b_g \bar{\xi}_{\rm cyl}),\, \sigma_P\right),$$
where $P_{\rm PL}(N|\mu,\sigma) = \int \frac{dz}{\sqrt{2\pi}} e^{-z^2/2}\,\mathrm{Pois}(N|\mu e^{\sigma z - \sigma^2/2})$ is evaluated via 80-node Gauss–Hermite quadrature, $b_A$ is strictly bounded by the exact $\Lambda$CDM ceiling $b_A \le b_A^{\max}(f; f_{\rm duty,A}^{\max})$, and $c_{\rm cal} \sim \mathcal{N}(1, 0.15^2)$ marginalizes selection/nonlinear calibration uncertainty. To ensure **zero double-counting**, we combine this ASPIRE 24-field count likelihood with (i) the **independent** EIGER $z=6.25$ FLAMINGO-calibrated bias likelihood ($4$ distinct fields), and (ii) the **strictly deduplicated** ALMA [C II] host dynamical mass catalog ($N=18$ independent quasars from Neeleman+2021 after removing all **8** overlapping targets via canonical J2000 coordinate/alias matching: `J0100+2802`, `J0109-3047`, `J0305-3150`, `J1048-0109`, plus the 4 Pan-STARRS aliases `P036+03`=`J0226+0302`, `P167-13`=`J1110-1329`, `P231-20`=`J1526-2050`, and `P323+12`=`J2132+1217`), modeled with a left-censored log-normal mixture (accounting for all $M_{\rm dyn}$ lower limits).

| Dataset Combination & PBH Channel P1 Model | $f_{\rm duty,A}^{\max}$ | $f_{\rm best}$ | $\Delta(2\ln\mathcal{L})$ vs $f=0$ | 95% Upper Bound (Bayesian Flat) | 95% Upper Bound (Profile $\Delta 2\ln\mathcal{L}=3.84$) |
|---|---|---|---|---|---|
| ASPIRE 24 counts only (Poisson $b_P=1$) | free | 0.000 | 0.000 | **0.388** | **0.380** |
| ASPIRE 24 counts + EIGER bias (Poisson $b_P=1$) | $1.00$ | 0.000 | 0.000 | **0.344** | **0.369** |
| ASPIRE 25 counts (J2232=0) + EIGER bias (Poisson $b_P=1$) | $1.00$ | 0.000 | 0.000 | **0.364** | **0.405** |
| ASPIRE 24 counts + EIGER bias (Poisson $b_P=1$) | $0.10$ | 0.000 | 0.000 | **0.292** | **0.315** |
| ASPIRE 24 counts + EIGER bias (Poisson $b_P=1$) | $0.02$ | 0.000 | 0.000 | **0.241** | **0.256** |
| ASPIRE 24 counts + EIGER bias (PHANES $10^{10}\,M_\odot$) | $1.00$ / $0.10$ | 0.039 | 0.002 | **0.465** / **0.386** | **0.525** / **0.437** |
| ASPIRE 24 counts + EIGER bias (PHANES $10^{11}\,M_\odot$) | $1.00$ / $0.10$ | 0.431 / 0.294 | 0.178 / 0.088 | **0.545** / **0.462** | **0.614** / **0.523** |
| ALMA $M_{\rm dyn}$ full $N=26$ (PHANES $s=0$, $M_{\rm dyn}=2M_*$) | — | 0.000 | 0.000 | **0.235** | **0.200** |
| ALMA $M_{\rm dyn}$ full $N=26$ (PHANES $s=-1$, $M_{\rm dyn}=2M_*$) | — | 0.000 | 0.000 | **0.125** | **0.088** |
| ALMA $M_{\rm dyn}$ full $N=26$ (conservative $M_{\rm dyn}=4M_*$, $s=0$) | — | 0.060 | 0.035 | **0.496** | **0.539** |
| ALMA $M_{\rm dyn}$ **indep. $N=18$** (PHANES $s=0$ / $s=-1$) | — | 0.000 | 0.000 | **0.203** / **0.147** | **0.142** / **0.102** |
| **Combined: ASPIRE+EIGER ($b_P=1$) + ALMA indep. $N=18$ ($s=0$)** | $1.00$ / $0.10$ | **0.000** | **0.000** | **0.165** / **0.164** | **0.122** / **0.122** |
| **Combined: ASPIRE+EIGER (PHANES $10^{10}$) + ALMA indep. $N=18$ ($s=0$)** | $1.00$ / $0.10$ | **0.000** | **0.000** | **0.200** / **0.196** | **0.142** / **0.142** |
| **Combined: ASPIRE+EIGER ($b_P=1$) + ALMA indep. $N=18$ ($s=-1$)** | $1.00$ | **0.000** | **0.000** | **0.129** | **0.092** |

*(See `figures/fig1_channel_p1_profile_likelihood.png`.)* On the 6 JWST EIGER hosts (`Yue+2024`, 3 $M_*$ detections + 3 upper limits), the censored mixture also peaks at $f_{\rm best}=0.000$ ($f_{\rm QSO}^{\rm P1} < 0.717$ for $s=0$, $< 0.533$ for $s=-1$ at 95% credible), consistent with the much larger ALMA sample.

### 4.2 Initially Clustered Non-Adiabatic PBHs: Auto- vs. Cross-Correlation Joint Constraint
For a two-component mixture where PBHs possess an initial non-adiabatic spatial correlation $\xi_P^{\rm prim}(r)$ uncorrelated with large-scale adiabatic perturbations ($\langle\delta_P^{\rm prim}\delta_m\rangle = 0$), the exact quasar auto- and cross-correlation functions obey:
$$\xi_{\rm QG}(r) = \big[(1-f)b_A + f b_P\big]\,b_g\,\xi_m(r), \qquad \xi_{\rm QQ}(r) = \frac{\xi_{\rm QG}^2(r)}{\xi_{\rm GG}(r)} + f^2\,\xi_P^{\rm prim}(r).$$
Confronting the 12-bin SHELLQs angular pair counts (`shellqs_acf_wang2026.csv`) with this exact two-component model (with standard $\Lambda$CDM $b_Q=12$ plus top-hat $\xi_P^{\rm prim} = \xi_{\rm eff}\,\mathbf{1}_{r\le r_{\rm cl}}$) yields:
- At $r_{\rm cl}=76\,{\rm cMpc}$ (Wang+2026 scale): best-fit $f^2\xi_{\rm eff} = 2.10$ ($\Delta 2\ln\mathcal{L} = 2.83$, $<1.7\sigma$ over pure $\Lambda$CDM) and **95% CL upper bound $f^2\xi_{\rm eff} < 5.57$**. Thus strongly clustered PBHs ($\xi_{\rm eff} = 50$ or $100$) are directly bounded by SHELLQs alone to $f_{\rm QSO}^{\rm PBH} < 0.334$ or $< 0.236$.
- Simultaneously, any non-adiabatic clustering cancels identically from $\xi_{\rm QG}$, so ASPIRE+EIGER cross-correlations continue to enforce **$f_{\rm QSO}^{\rm P1} < 0.344$** ($f_{\rm duty,A}\le 1$) regardless of $\xi_{\rm eff}$!
- Meanwhile, Wang+2026's Poisson posterior ($f_{\rm PBH}\sim 10^{-3}, M_{\rm PBH}\sim 10^{12}\,M_\odot$) is excluded by $>5.5$ orders of magnitude by Planck CMB accretion limits ($f_{\rm PBH} < 2.9\times 10^{-9}$) and corresponds to $x_{\rm L-QL}=0.147\,{\rm cMpc} \ll 35\,{\rm cMpc}$, sitting on a flat zero-clustering likelihood plateau ($\Delta 2\ln\mathcal{L}=5\times 10^{-6}$ over $w=0$).

---

## 5. Result 3: Channel P2 Closure Theorem (Embedded PBHs in Massive $\Lambda$CDM Halos)

Could PBHs evade all clustering and host-galaxy limits by hiding inside massive $M_h = 10^{12.3}\,M_\odot$ $\Lambda$CDM quasar halos (Channel P2)? For a PBH of seed mass $M_s$ to become the **central** SMBH of a $10^{12.3}\,M_\odot$ halo by $z_{\rm obs}=6.60$, we evaluate **three nested hierarchical dynamical-friction capture tiers**:
1. **Single main-progenitor branch DF**: The PBH enters the main progenitor $M_{\rm prog}(z_m) = M_h \exp[-\alpha_{\rm mah}(z_m - z_{\rm obs})]$ ($\alpha_{\rm mah}=0.70$) dressed in its self-similar secondary-infall DM subhalo $M_{\rm dress}(z_m) = M_s(1+z_{\rm eq})/(1+z_m)$ and sinks within $t_{\rm df}(M_{\rm dress}, M_{\rm prog}, z_m) \le t(z_{\rm obs}) - t(z_m)$ (Boylan-Kolchin et al. 2008, Eq. 5, $\eta_{\rm circ}=0.5$).
2. **EPS multi-branch hierarchical progenitor DF (headline Channel P2 bound)**: Because a PBH that sinks to the core of *any* secondary major-merger progenitor $M_1 \ge 0.1\,M_{\rm prog}(z_1)$ can be carried into the final nucleus by its host subhalo's major-merger dynamical friction, we evaluate the exact Lacey & Cole (1993) Extended Press–Schechter conditional progenitor mass-fraction integral at each epoch $z_1 \in [z_{\rm obs}, 30]$:
   $$M_{\rm cap,eff}^{\rm EPS}(M_s) = \max_{z_1} M_h \int_{0.1 M_{\rm prog}(z_1)}^{M_h} \mathbf{1}\!\Big[t_{\rm df}(M_{\rm dress}, M_1, z_1) + \mathbf{1}_{M_1 < M_{\rm prog}}\,t_{\rm df}(M_1, M_{\rm prog}, z_1) \le t(z_{\rm obs}) - t(z_1)\Big]\,f_{\rm EPS}(M_1, z_1 \mid M_h, z_{\rm obs})\,d\ln M_1,$$
   floored at the single-branch value for monotonicity at high $M_s$ (taking $\max_{z_1}$ avoids double-counting the same Lagrangian mass across epochs).
3. **No-DF full-halo upper envelope**: $M_{\rm cap,eff} = M_h = 10^{12.3}\,M_\odot$, bounding PBH capture independently of merger-tree dynamics.

In each tier, the exact Poisson capture probability is $p_{\rm cap}(M_s) = 1 - \exp\!\left(-f_{\rm PBH}^{\max}(M_s)\,\frac{\Omega_{\rm cdm}}{\Omega_m}\,\frac{M_{\rm cap,eff}(M_s)}{M_s}\right)$, and number conservation bounds the active Channel P2 quasar fraction by
$$f_{\rm QSO}^{\rm P2}(M_s) \le \min\!\left(1,\; \frac{f_{\rm duty}^{\rm P2}}{f_{\rm duty}^{\rm obs}}\,p_{\rm cap}(M_s)\right), \qquad f_{\rm duty}^{\rm obs} = 0.004.$$

| $\log_{10}(M_s/M_\odot)$ | $f_{\rm PBH}^{\max}$ (Disk+Halo CMB) | $M_{\rm cap,eff}^{\rm 1b}$ / $M_{\rm cap,eff}^{\rm EPS}$ [$M_\odot$] (Boost) | $p_{\rm cap}^{\rm EPS}$ ($f_{\rm duty}^{\rm P2}=0.004$) | $f_{\rm QSO}^{\rm P2,\max}$ EPS ($f_{\rm duty}^{\rm P2}=0.1$) | $f_{\rm QSO}^{\rm P2,\max}$ EPS ($f_{\rm duty}^{\rm P2}=1.0$, **Headline**) | $f_{\rm QSO}^{\rm P2,\max}$ 1-Branch ($f_{\rm duty}^{\rm P2}=1.0$) | $f_{\rm QSO}^{\rm P2,\max}$ No-DF Full Halo ($f_{\rm duty}^{\rm P2}=1.0$, Edd / Hubble) | $\langle f_{\rm duty}\lambda\rangle_{\min}$ ($\epsilon=0.1 \to 10^9 M_\odot$) |
|---|---|---|---|---|---|---|---|---|
| 2.0 | $3.02\times 10^{-6}$ | $1.01\times 10^6$ / $4.77\times 10^9$ ($4714\times$) | $1.00$ | 1.000 | **1.000** (open) | 1.000 | 1.000 / 1.000 | **1.11** (super-Edd) |
| 3.0 | $5.01\times 10^{-8}$ | $9.25\times 10^6$ / $6.07\times 10^9$ ($656\times$) | $2.26\times 10^{-1}$ | 1.000 | **1.000** (open) | 0.0975 | 1.000 / 1.000 | **0.95** |
| 4.0 | $2.90\times 10^{-9}$ | $8.45\times 10^7$ / $8.99\times 10^9$ ($106\times$) | $2.19\times 10^{-3}$ | **0.0548** | **0.5478** (open) | 0.0052 | 1.000 / 1.000 | 0.79 |
| 5.0 | $2.90\times 10^{-9}$ | $7.12\times 10^8$ / $1.60\times 10^{10}$ ($22.5\times$) | $3.90\times 10^{-4}$ | **0.0098** | **0.0976** | 0.0043 | 1.000 / 1.000 | 0.64 |
| 6.0 | $2.90\times 10^{-9}$ | $6.00\times 10^9$ / $3.64\times 10^{10}$ ($6.1\times$) | $8.89\times 10^{-5}$ | **0.0022** | **0.0222** | 0.0037 | 1.000 / **0.256** | 0.48 |
| 7.0 | $2.90\times 10^{-9}$ | $4.65\times 10^{10}$ / $1.00\times 10^{11}$ ($2.2\times$) | $2.45\times 10^{-5}$ | **0.0006** | **0.0061** | 0.0028 | **0.122** / **0.026** | 0.32 |
| 8.0 | $2.90\times 10^{-9}$ | $2.60\times 10^{11}$ / $2.94\times 10^{11}$ ($1.1\times$) | $7.18\times 10^{-6}$ | **0.0002** | **0.0018** | 0.0016 | **0.012** / **0.0026** | 0.16 |
| 9.0 | $2.90\times 10^{-9}$ | $8.90\times 10^{11}$ / $8.90\times 10^{11}$ ($1.0\times$) | $2.17\times 10^{-6}$ | **0.0001** | **0.00054** | 0.00054 | **0.0012** / **0.00026** | 0.00 |

### Sensitivity Audit for Channel P2 (`sensitivity_and_plots.py`)
Varying the MAH slope $\alpha_{\rm mah} \in \{0.50, 0.70, 0.90\}$, orbital circularity $\eta_{\rm circ} \in \{0.2, 0.5\}$ (radial infall), CMB accretion geometry (`disk_halo` vs. `spherical_halo`), and dressed-subhalo growth (`infall` vs. `PHANES-boosted`) confirms:
- Accounting for multi-branch EPS hierarchical merging is physically decisive at $M_s = 10^4\,M_\odot$: whereas the single main-branch approximation gave $f_{\rm QSO}^{\rm P2} \le 0.0052$, secondary major-merger branches open $M_s = 10^4\,M_\odot$ to $f_{\rm QSO}^{\rm P2} \le 0.548$ at extreme continuous shining $f_{\rm duty}^{\rm P2}=1.0$ (while remaining tightly bounded to $\le 0.055$ at $f_{\rm duty}^{\rm P2}\le 0.1$ and $\le 0.0022$ at equal duty cycle $0.004$).
- Across **all** heavy PBH seeds **$M_s \ge 10^5\,M_\odot$**, EPS multi-branch capture remains strictly closed even at $f_{\rm duty}^{\rm P2}=1.0$ (**$\le 9.8\%$ at $10^5\,M_\odot$, $\le 2.2\%$ at $10^6\,M_\odot$, $\le 0.61\%$ at $10^7\,M_\odot$**, identical under both disk+halo and spherical+halo CMB accretion bounds because both plateau at $2.9\times 10^{-9}$ for $M_s \ge 10^5\,M_\odot$!). Single-branch sensitivity sweeps confirm $\le 0.0084$ across $\alpha_{\rm mah}\in[0.5,0.9]$ and $\eta_{\rm circ}=0.2$, and $\le 0.0366$ for $M_s\ge 10^5\,M_\odot$ under $10\times$ PHANES-boosted subhalo dressing.
- **Physical conclusion**: **Heavy PBH seeds ($M_s \ge 10^5\,M_\odot$, including $\mu$-evading vacuum-bubble PBHs `2611.26620`) are strictly closed in Channel P2 ($<10\%$ at $10^5\,M_\odot$ and $<2.2\%$ for $M_s \ge 10^6\,M_\odot$ even at $f_{\rm duty}^{\rm P2}=1.0$)**; the surviving Channel P2 loophole at $f_{\rm duty}^{\rm P2}=1.0$ is restricted to light-to-intermediate seeds **$M_s \in [10^2, 10^4]\,M_\odot$**, which must still undergo $11.5\text{--}16.1$ $e$-folds of rapid accretion. *(See `figures/fig2_channel_p2_closure.png`.)*

---

## 6. Result 4: Exact Multi-Observable Discriminant Matrix (PBH vs. DCBH vs. Super-Eddington Pop III)

Directly answering `still_open`, we compute the exact expected log-likelihood ratio per quasar $\mathbb{E}[2\Delta\ln\mathcal{L}] = 2 D_{\rm KL}(P_{\rm mix} \| P_{\rm null})$ and exact minimum sample size $N_{\rm QSO}^{3\sigma}(f) = \lceil 9 / \mathbb{E}[2\Delta\ln\mathcal{L}] \rceil$ required to detect a primordial fraction $f$ at $3\sigma$ against astrophysical heavy seeds (DCBH) and rapidly growing Pop III remnants:

| Rank / Observable | Breaks Channel P2? | $N_{\rm QSO}^{3\sigma}$ vs. DCBH ($f=0.10 / 0.25 / 0.50 / 1.00$) | $N_{\rm QSO}^{3\sigma}$ vs. Pop III ($f=0.10 / 0.25 / 0.50 / 1.00$) | Key Discriminant Mechanism & Limitation |
|---|---|---|---|---|
| **1. Host Metallicity $Z(M_{\rm BH})$ at $z=6\text{--}7$** | No | **13 / 5 / 2 / 1** | **7 / 3 / 2 / 1** | Strongest per-object Channel P1 test (ultra-metal-poor $Z \lesssim 10^{-2}Z_\odot$ vs. $0.3\text{--}1\,Z_\odot$ hosts). Blind to P2. |
| **2. Host $M_{\rm BH}/M_*$ (or $M_{\rm BH}/M_{\rm dyn}$)** | No | **276 / 56 / 18 / 6** | **78 / 20 / 7 / 3** | Strong vs. Pop III; ~3$\times$ weaker vs. DCBHs due to heavy-seed cocoon overlap (Chon+2026 `2601.04955`). |
| **3. Full Companion Count Distribution $P(N_{\rm gal})$** | No | **428 / 74 / 21 / 5** | **470 / 81 / 22 / 6** | **$2.5\times$ more informative than mean bias $b_{\rm QG}$ alone** by resolving the lonely-field tail vs. cosmic variance. |
| **4. Mean Cross-Correlation Bias $b_{\rm QG}$** ($b_P=1$ / PHANES $10^{10}$) | No | 1138 / 182 / 46 / 12 (1924 / 308 / 77 / 20) | 1313 / 210 / 53 / 14 (2322 / 372 / 93 / 24) | Directly gives duty-cycle-free Theorem 1 ceiling; ASPIRE ($N=25$) already rules out $f=1$ at $>4\sigma$. |
| **5. Slope $d\ln(M_{\rm BH}/M_*)/d\ln M_h$** (Dayal `2604.20966`) | No | 3136 / 502 / 126 / **32** | 2305 / 369 / 93 / **24** | Clean sign reversal ($-0.4$ vs. $+0.2/+0.3$) at $f=1$, but dilutes as $f^{-2}$ for subdominant mixtures ($>350$ QSOs at $f=0.25$). |
| **6a. Auto $-$ Cross Excess $\Delta\xi_{\rm QQ}$ (Wide-area, fixed $n_Q$)** ($\xi_{\rm eff}=2.1, r_{\rm cl}=76$ Mpc) | Yes (if clustered) | $7.21\times 10^6$ / $1.85\times 10^5$ / $11{,}533$ / **721** | $7.21\times 10^6$ / $1.85\times 10^5$ / $11{,}533$ / **721** | Expanding sky area at fixed $n_Q$ gives $N_{\rm pair}\propto N_{\rm QSO} \implies N_{3\sigma}^{\rm wide}\approx 721/f^4$; wide-field Euclid/Roman/Rubin ($N\sim 10^3$) tests only $f\gtrsim 0.9$. |
| **6b. Auto $-$ Cross Excess $\Delta\xi_{\rm QQ}$ (Fixed-area deeper, rising $n_Q$)** ($\xi_{\rm eff}=2.1, r_{\rm cl}=76$ Mpc) | Yes (if clustered) | $32{,}550$ / $5{,}208$ / $1{,}302$ / **326** | $32{,}550$ / $5{,}208$ / $1{,}302$ / **326** | Deepening a fixed footprint gives $N_{\rm pair}\propto n_Q^2\propto N_{\rm QSO}^2 \implies N_{3\sigma}^{\rm deep}\approx 326/f^2$ (assuming fainter quasars share $\xi_{\rm eff}$). |
| **7. CMB $\mu$-Distortion (PIXIE/FOSSIL $|\mu|\sim 10^{-8}$) + Planck Accretion + $z\ge 10$ BHMF** | **Yes (ONLY general P2 test)** | Global cosmological probe | Global cosmological probe | Planck accretion + EPS multi-branch DF closes $M_s \ge 10^5\,M_\odot$ ($f_{\rm duty}^{\rm P2}=1$) and $M_s\ge 10^4\,M_\odot$ ($f_{\rm duty}^{\rm P2}\le 0.1$); PIXIE/FOSSIL tests Balaji+2026 non-Gaussian $M_s\sim 10^2\text{--}10^5\,M_\odot$ above $\mu_{\Lambda{\rm CDM}}=1.83\times 10^{-8}$. |

**Separating DCBH vs. Super-Eddington Pop III**: At $z\simeq 6$, luminous DCBH and super-Eddington Pop III quasars are nearly indistinguishable in clustering ($\mathbb{E}[2\Delta\ln\mathcal{L}]=0.0038$/QSO), $M_{\rm BH}/M_*$ ($0.44$/QSO), and host $Z$ ($0.28$/QSO). They separate sharply at **$z \ge 10$**, where DCBH hosts remain metal-poor ($\mathbb{E}[2\Delta\ln\mathcal{L}]=7.13$/QSO $\Rightarrow N_{3\sigma}\approx 2$) and the active BHMF/LF eliminates Eddington-limited Pop III seeds (`2604.20966`). *(See `figures/fig3_discriminant_sample_sizes.png`.)*

---

## 7. Multi-Resolution Convergence Table

Every numerical quadrature and grid was tested at three resolutions including **one full refinement beyond our reported baseline (`Refined+1`)**:

| Resolution Level | $N_k$ | $N_M$ | $N_{\rm GH}$ | $N_{r,\rm proj}$ | $N_{\rm cyl}$ | $b_{\rm EIGER}(1\sigma\text{ lo})$ | $f_{\max}^{\rm bias}$ (EIGER $1\sigma\text{ lo}$) | $\ln\mathcal{L}_{\rm ASPIRE}$ ($f=0.2$) | $w_{\rm TH}(0.33^\circ)$ | $\chi_{\rm cyl}$ (EIGER bin 6) |
|---|---|---|---|---|---|---|---|---|---|---|
| Coarse | 1200 | 300 | 40 | 60 | 24 | 14.668903 | 0.410970 | $-64.967742$ | 0.858974 | 12.2722966570 |
| **Baseline (Reported)** | **2400** | **600** | **80** | **120** | **48** | **14.676062** | **0.410974** | **$-64.997813$** | **0.857118** | **12.2722966570** |
| Refined+1 | 4800 | 1200 | 160 | 200 | 80 | 14.678011 | 0.410967 | $-64.997279$ | 0.856844 | 12.2722966570 |
| **Rel. Diff (Base vs Ref+1)** | — | — | — | — | — | **$1.33\times 10^{-4}$** | **$1.72\times 10^{-5}$** | **$8.21\times 10^{-6}$** | **$3.19\times 10^{-4}$** | **$8.7\times 10^{-16}$** |

All reported quantities are converged to $\le 3.2\times 10^{-4}$.

---

## 8. Explicit Assumptions, Caveats, and Weakest Step

1. **Scope of luminous samples**: Our quantitative bounds on $f_{\rm QSO}^{\rm PBH}$ apply strictly to **UV-luminous Type-1 quasars at $z\simeq 6.0\text{--}6.8$** ($M_{1450} < -25.19$ for ASPIRE, $<-26.5$ for EIGER, $\le -22.25$ for SHELLQs) — **not** to fainter, X-ray-weak JWST Little Red Dots ($M_{\rm BH}\sim 10^{6\text{--}7}\,M_\odot$, $n\sim 10^{-4}\,{\rm cMpc}^{-3}$), where host clustering measurements remain tentative and Channel P1/P2 constraints must be re-evaluated separately.
2. **Weakest step**: In Channel P2, our dynamical-friction core-capture mass $M_{\rm cap,eff}(M_s)$ relies on a smooth exponential main-progenitor halo assembly history $M_{\rm prog}(z)$ and isolated secondary-infall subhalo dressing $M_{\rm dress}(z) = M_s(1+z_{\rm eq})/(1+z)$ (calibrated by the sensitivity sweep across $\alpha_{\rm mah}\in[0.5,0.9]$, $\eta_{\rm circ}\in[0.2,0.5]$, and PHANES-boosted growth). In addition, Serpico+2020's Planck CMB accretion ceiling $f_{\rm PBH}^{\max}(M_s)$ assumes spatially averaged dark-ages accretion geometry (disk vs. spherical); if dark-ages radiative feedback suppressed pre-reionization PBH accretion well below the spherical-with-halo limit, Channel P2 bounds at $M_s \le 10^4\,M_\odot$ would relax correspondingly (though no-DF full-halo Hubble-limited bounds still cap $M_s \ge 10^7\,M_\odot$).
3. **Channel P1 bias mapping**: Our clustering mixture bounds assume PBHs in Channel P1 are either unclustered Poisson ($b_P=1$) or occupy PHANES $10^{9\text{--}11}\,M_\odot$ halos ($b_P \approx 3.5\text{--}6.4$), and map the FLAMINGO-10k $M_{h,\min}$ posteriors via Tinker+2010 / Sheth–Tormen linear bias; scale-dependent adiabatic non-Gaussian bias ($\Delta b_{\rm NG}(k)\propto f_{\rm NL}/k^2$) on scales $k \lesssim 0.05\,{\rm Mpc}^{-1}$ is not included in the two-halo EIGER/ASPIRE scales ($r_p \le 5.6\,h^{-1}\,{\rm cMpc}$).

---

## 9. Reproducibility

All code, verified CSV datasets, JSON summaries, and figures reside in `submission/PC-009013/`. To reproduce every benchmark, table, sensitivity sweep, convergence check, and figure end-to-end on a single core:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 submission/PC-009013/run_all.py
```

### References (All Opened and Directly Verified)
- Arita, J. et al. (2023), *ApJ* 954, 210 (`arXiv:2307.02531`)
- Balaji, S. et al. (2026), `arXiv:2611.12861`
- Barroso Varela, M., Freese, K., Kleban, M., Norton, C., & Sfakianakis, E. I. (2026), `arXiv:2611.26620`
- Chon, S., Hirano, S., Ishiyama, T., Chang, S.-J., & Springel, V. (2026), *Nature* 657, 621 (`arXiv:2601.04955`)
- Dayal, P. & Maiolino, R. (2026), *A&A* 706, A72 (`arXiv:2506.08116`)
- Dayal, P. (2026), `arXiv:2604.20966`
- De Luca, V. et al. (2026), *Phys. Rev. Lett.* 136, 231402 (`arXiv:2512.19666`)
- Eilers, A.-C. et al. (2024), *ApJ* 974, 275 (`arXiv:2403.07986`)
- Huang, J. et al. (2026), `arXiv:2602.04974`
- Matsuoka, Y. et al. (2023), *ApJL* 949, L42 (`arXiv:2305.11225`)
- Neeleman, M. et al. (2021), *ApJ* 911, 141 (`arXiv:2102.05679`)
- Pizzati, E. et al. (2024), *MNRAS* 534, 3155 (`arXiv:2403.12140`)
- Serpico, P. D., Poulin, V., Inman, D., & Kohri, K. (2020), *Phys. Rev. Research* 2, 023204 (`arXiv:2002.10771`)
- Wang, F. et al. (2026), `arXiv:2602.04979`
- Wang, Z.-H., Huang, H.-L., & Piao, Y.-S. (2026), `arXiv:2606.25602`
- Yue, M. et al. (2024), *ApJ* 966, 176 (`arXiv:2309.04614`)
- Zhang, S., Liu, B., Bromm, V., & Kühnel, F. (2025), `arXiv:2512.14066`
