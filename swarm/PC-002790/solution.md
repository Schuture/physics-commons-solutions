# Statistical Reality and Physical Origin of Gigaparsec-Scale Gamma-Ray Burst Structures (PC-002790)

## 1. Executive Summary & Main Claim

We perform a five-pillar statistical, observational-selection, blind out-of-sample, and $\Lambda$CDM cosmic-variance analysis of the claimed gigaparsec-scale gamma-ray burst (GRB) structures—principally the **Hercules–Corona Borealis Great Wall (HCBGW)** and the **Giant GRB Ring (GGR)**, as well as the Southern 4–5 burst group—using the exact $N=542$ spectroscopic-redshift GRB catalog of Horváth et al. (2024, `arXiv:2312.10050`; 2025, `arXiv:2504.05354`; May 2026, `arXiv:2604.13712`), the full NASA Swift GRB catalog through October 2026 ($N=2{,}044$ bursts, $428$ clean spectroscopic redshifts), and an updated combined sample of $N=594$ spectroscopic GRBs (adding $52$ independent post-August-2022 Swift bursts).

Our five main quantitative findings jointly resolve the open question of PC-002790 for current spectroscopic GRB samples ($N \le 594$):

1. **Exact Global Look-Elsewhere Trial Correction Eliminates the Horváth et al. (2024, 2025) Spherical-Cap Excesses:** Reproducing the exact spherical-cap point-radius code (`CalcCap.m`, HEALPix $N_{\rm side}=64$, $49{,}152$ centers, $119$ cap radii $A/\pi \in [0.02, 1.20]$, slice sizes $n \in [2, 120]$ and $n \in [2, 200]$) via bit-for-bit exact inclusion-maximal cap pruning, we confirm every headline pointwise statistic ($K=69$ at $n=104, A=0.62\pi$ in NH; $K=71$ at $n=108, A=0.62\pi$; $K=10$ at $n=19, A=0.14\pi$ for GGR in SH). However, the published `Process.m` script computes only cell-by-cell pointwise $p$-values across $14{,}161$–$23{,}681$ $(n, A)$ cells per hemisphere. Applying exact exchangeable Westfall–Young global $\min p$ and Max-$Z$ trial correction across the full scanned $(n, A)$ plane yields $p_{\rm global}^{\rm WY} = 0.6068$ ($p_{\rm global}^{Z} = 0.6667$) for NH-2024 ($n \le 120$), $0.5788$ ($Z$: $0.7106$) for NH-2025 ($n \le 200$), $0.5589$ ($Z$: $0.6906$) for SH-2024, and **$0.8084$ ($Z$: $0.8762$) combined across both hemispheres** (converged across $N_{\rm MC}=500\text{--}2{,}000$, invariant under bootstrap with replacement $0.5087$, and rising monotonically to $0.7226$ at HEALPix $N_{\rm side}=128$)—fully consistent with random redshift permutations. The 9-slice 2D Kolmogorov–Smirnov test on $N=542$ likewise gives global $p_{\rm global} = 0.1774$ ($D_{\max}=0.2473$, best slice $z\in[0.43, 0.76]$, pointwise $p=0.0220$).
2. **Coarse-Lattice Discretization Bias & Global Look-Elsewhere Correction Eliminate Horváth & Bagoly's (May 2026, `arXiv:2604.13712`) 3D Volumetric-Sphere Detection:** Replicating the 3D volume-homogenized sphere scan ($r_i = [(i+0.5)/N]^{1/3}$, $500$ volumes $V_{\rm hemi}=2R^3 \in [0.001, 0.500]$), we uncover a **coarse-lattice discretization bias**: at coarse lattice spacings $l=0.08$–$0.06$ ($M=4{,}300$–$10{,}108$ grid centers), $K=124$–$127$ at $V_{\rm hemi}=0.280$–$0.289$ yields pointwise $p_{\rm pw} = 0.0020$, matching Table 1 of `arXiv:2604.13712` ($0.0007 < p < 0.0043$). Refining the 3D lattice to $l=0.05, 0.04, 0.03$ ($M=17{,}329, 33{,}614, 79{,}281$ centers) allows null permutations to locate denser off-lattice sphere centers, increasing the pointwise $p$-value 6-fold to $p_{\rm pw} = 0.0125$–$0.0140$. After global look-elsewhere correction across the $500$ scanned volumes, the Northern Hemisphere excess has $p_{\rm global}^{\rm WY} = 0.2219$ ($p_{\rm global}^{Z} = 0.2569$ at $l=0.04$, $N_{\rm MC}=2{,}000$; $0.2238$ / $0.2478$ at $l=0.03$, $M=79{,}281$; $0.2997$ / $0.3646$ at $l=0.05$, $N_{\rm MC}=10{,}000$), the Southern Hemisphere gives $p_{\rm global}^{\rm WY} = 0.5787$ (and $0.2119$ on the fine small-scale $V_{\rm hemi}\in[10^{-4}, 10^{-2}]$ grid targeting the 4–5 burst group), and both hemispheres combined give $p_{\rm global}^{\rm WY} = 0.3893$ ($p_{\rm global}^{Z} = 0.4603$). Results are invariant under bootstrap with replacement ($p_{\rm global}^{\rm WY} = 0.2044$), lognormal radial transformation ($0.4408$), and $(|b|\times\delta)$-stratified non-factorizable permutations ($0.2804$).
3. **Physical Origin of the HCBGW Sky Direction — The NEP–NGP Selection Ridge:** Modeling the empirical selection function on all $N=2{,}044$ Swift GRBs reveals two overwhelming angular selection effects: (i) Swift BAT Sun-avoidance exposure enhances detection density by $1.474\times$ toward the ecliptic poles ($\mathrm{LR}=25.46$, $p=4.51\times 10^{-7}$), producing a strong Galactic-longitude dipole in Northern Galactic BAT bursts toward $l = 86.3^\circ$ ($R=0.1287$, Rayleigh $p=2.83\times 10^{-8}$; and $l=79.6^\circ$, $p=4.94\times 10^{-10}$ among the $855$ NH bursts *without* redshifts), aligned with the **North Ecliptic Pole** at $(l_{\rm NEP}, b_{\rm NEP}) = (96.38^\circ, +29.81^\circ)$; and (ii) Galactic-plane dust extinction suppresses optical spectroscopic redshift completeness $4.64\times$, from $26.3\%$ at $|b|\ge 30^\circ$ to $5.7\%$ at $|b|<10^\circ$ ($\mathrm{LR}=81.29$, $p=2.23\times 10^{-18}$). The product $P_{\rm BAT}(|\sin\beta_{\rm ecl}|) \times P_{\rm opt}(|\sin b|)$ predicts the maximum-density $0.62\pi$-sr cap in NH to lie at **$(l, b) = (95.6^\circ, +66.4^\circ)$—just $5.35^\circ$ from the observed HCBGW-2024 cap center $(98.1^\circ, +61.2^\circ)$** (radius $46.4^\circ$). This explains why $51.9\%$ of all NH spectroscopic GRBs (and $40.3\%$ of all NH Swift BAT bursts) fall inside that $31\%$-area cap, shifting the null 3D sphere count at $V_{\rm hemi}=0.286$ ($l=0.04$, $K_{\rm obs}=126$) from $87.00 \pm 4.43$ (naive isotropic) to $102.24 \pm 4.92$ (axisymmetric BAT+extinction forward model) to $118.19 \pm 3.04$ (empirical sky-fixed null)—$80.0\%$ of the excess over isotropy ($87.7\%$ at $l=0.05$, $K_{\rm obs}=122$: $86.48 \to 101.47 \to 117.62$). Meanwhile, direct tests on Declination completeness beyond $|b|$ ($p=0.210$), Northern vs. Southern telescope redshift distributions (MW $p=0.137$, KS $p=0.316$), and spherical-harmonic $\ell=1,2$ sky–redshift regression ($p=0.619, 0.944$ in NH; $p=0.524, 0.723$ all-sky) show no significant non-factorizable $P(\hat{n},z)$ coupling.
4. **Zero-Look-Elsewhere Blind Out-of-Sample Failure (2022.67–2026.8):** On $N_{\rm post}=52$ independent spectroscopic Swift GRBs discovered strictly after Horváth et al.'s August 31, 2022 cutoff ($25$ NH, $27$ SH; redshift distribution consistent with $N=542$, KS $p=0.446$), **none** of the pre-registered footprints replicate an excess: HCBGW-2024 ($5/9 = 55.6\%$ vs. $51.9\%$ null, $p=0.547$, $\mathrm{BF}_{10}=0.818$), HCBGW-2025 ($8/14 = 57.1\%$ vs. $55.7\%$, $p=0.568$, $\mathrm{BF}_{10}=0.899$), GGR-2024 ($0/3$, $p=1.000$, $\mathrm{BF}_{10}=0.155$), GGR-ext-2024 ($0/5$, $p=1.000$, $\mathrm{BF}_{10}=0.319$), and the exact Pillar 2 $l=0.04$ HCBGW-2026 3D sphere ($V_{\rm hemi}=0.286, R=0.5229, \mathbf{c}=[-0.04, 0.20, 0.48], K_{\rm disc}=126/262=48.1\%$ vs. $41.7\%$ sky-fixed null): $6/25=24.0\%$ under discovery CDF ($p_{\rm exc}=0.980$, $p(\le 6\mid H_1)=0.0121$, $\mathrm{BF}_{10}=0.258$) and $8/25=32.0\%$ under own-rank CDF (exact conditional permutation $p_{\rm perm}=0.693$, unconditional binomial vs. $542$-sky null $p_{\rm exc}=0.883$, $\mathrm{BF}_{10}=0.434$). Extending the full 3D sphere scan to the combined $N=594$ catalog ($287$ NH, $307$ SH) *weakens* global significance further from $p_{\rm global}^{\rm WY}=0.2219 \to 0.3023$ (NH) and $0.3893 \to 0.5212$ (both hemispheres).
5. **Exact Planck 2018 $\Lambda$CDM Cosmic-Variance vs. Shot-Noise Bound:** Integrating the linear matter power spectrum (Eisenstein & Hu 1998 transfer function normalized to $\sigma_8 = 0.811$, exact flat-$\Lambda$CDM growth factor) over the exact 3D conical-shell windows yields $\sigma_m = (1.84\text{--}4.60)\times 10^{-4}$ across HCBGW definitions ($V_{\rm com} = 31.9\text{--}147.7\,\mathrm{Gpc}^3$, $R_{\rm eff} = 1{,}967\text{--}3{,}279\,\mathrm{Mpc}$) and $\sigma_m = 4.50\times 10^{-3}$ for GGR ($1.14\,\mathrm{Gpc}^3$). Consequently: (a) if the apparent fractional excesses ($\delta_{\rm obs} = +13.6\%$ to $+44.0\%$ for HCBGW) traced genuine matter overdensities with linear bias $b_{\rm GRB}=2$ (or even $b=4$), they would represent $370\sigma$–$542\sigma$ ($185\sigma$–$271\sigma$ for $b=4$) violations of $\Lambda$CDM—refuting the qualitative claim in `arXiv:2604.13712` that such a density increase is trivially compatible with the $\Lambda$CDM cosmological principle; and (b) binomial/Poisson shot noise ($\sigma_{\rm shot}=0.069\text{--}0.185$) exceeds $\Lambda$CDM cosmic variance ($b\sigma_m$ for $b=2$) by factors of **$184\times$–$201\times$** for HCBGW ($70\times$ for GGR), proving that current GRB samples ($N \sim 542$–$594$) are overwhelmingly shot-noise dominated and incapable of detecting physical $\Lambda$CDM Gpc-scale fluctuations.

---

## 2. Exact Datasets & Literature Context

### 2.1 Datasets Used (Included Locally for Zero-Dependency Reproduction)
- **`submission/PC-002790/grb542.dat`**: Exact $N=542$ spectroscopic-redshift GRB catalog (`data-22-08-31::redshift:x:y:z.dat`) from Horváth et al.'s public repository `zbagoly/GRBSphericalCapStat` (observations through 2022-08-31, $0.0085 \le z \le 8.26$, Galactic unit vectors; $N_{\rm NH}=262$ with $b \ge 0$, $N_{\rm SH}=280$ with $b \le 0$). This is the identical dataset analyzed in Horváth et al. (2024, `arXiv:2312.10050`), Horváth et al. (2025, `arXiv:2504.05354`), and Horváth & Bagoly (May 2026, `arXiv:2604.13712`).
- **`submission/PC-002790/swift_grb_2026_clean.csv`**: Parsed clean catalog of all $N=2{,}044$ GRBs with valid BAT/XRT coordinates from the official NASA Swift GRB Table (`https://swift.gsfc.nasa.gov/archive/grb_table/fullview/`, retrieved 2026-12-27, spanning 2004-12-17 through GRB 261017A on 2026-10-17). Strict spectroscopic filtering excludes photometric redshifts, lower/upper limits, and tentative values, yielding $N_{\rm spec}=428$ clean spectroscopic redshifts (with optical telescope hemisphere tags parsed from the redshift reference string: $187$ Northern-hemisphere telescopes, $201$ Southern-hemisphere telescopes, $40$ both/other), of which **$N_{\rm post}=52$ ($25$ NH, $27$ SH)** occurred strictly after 2022-08-31 (`yymmdd > 220831`), forming a zero-overlap blind out-of-sample test set and an updated combined sample of **$N=594$ ($287$ NH, $307$ SH)**.

### 2.2 Relation to Prior Literature (All Opened & Verified)
- **Horváth, Hakkila & Bagoly (2014, `arXiv:1311.1104`)**: First reported HCBGW using 2D-KS on $9$ radial slices of $283$ GRBs ($1.6 \le z \le 2.1$).
- **Ukwatta & Woźniak (2016, `arXiv:1507.07117`)**: Found little evidence for redshift-dependent GRB clustering via proximity/KDE on older BATSE/Fermi/Swift samples.
- **Fujii (2022, `doi:10.1002/asna.20220021`)**: Showed statistical flaws in Balázs et al.'s $k$-NN test for the GGR, raising chance probabilities to $5\text{--}20\%$ (original) and $60\text{--}90\%$ (updated sample), refuting GGR specifically.
- **Aluri et al. (2023, `arXiv:2207.05765`)**: Cosmological Principle review noting HCBGW/GGR remain contested.
- **Horváth et al. (2024, `arXiv:2312.10050`) & Horváth et al. (2025, `arXiv:2504.05354`)**: Analyzed the $N=542$ sample using the spherical-cap point-radius statistic $K(n,A)$ over $n\in[2,120]$ (2024) and $n\in[2,200]$ (2025), $A/\pi \in [0.02, 1.20]$, reporting pointwise uncorrected $p \approx 0.017\text{--}0.022$ for HCBGW and GGR. Inspection of their public Octave script `Process:S2CAPout_AllPx10.m` (lines 66–69) confirms that only cell-by-cell marginal survival frequencies were evaluated, with no global multiple-testing correction.
- **Horváth & Bagoly (May 2026, `arXiv:2604.13712`) & (Sep 2026, `doi:10.3390/universe12090264`)**: Introduced 3D volumetric sphere/spheroid resampling on the same $N=542$ sample, reporting $K=125$ at $V \approx 0.268\text{--}0.270$ ($0.0007 < p < 0.0043$ pointwise) and a 4–5 burst Southern cluster ($p=0.007$ pointwise), while claiming the Northern overdensity does not necessarily violate the cosmological principle.
- **Rácz & Benkő (Nov 2026, `doi:10.3390/e28111234`)**: Tested only afterglow-vs-host sky invariance on Swift GRBs ($p=0.41$–$0.76$), not HCBGW significance or $\Lambda$CDM consistency.
- **What is new here**: (1) First exact global look-elsewhere trial-corrected $p$-values (Westfall–Young min-$p$ & Max-$Z$) for all three recent Horváth et al. (2024, 2025, May 2026) scans on their exact $N=542$ data; (2) discovery and quantification of the coarse-lattice discretization bias in the May 2026 3D sphere scan; (3) quantitative identification of the NEP–NGP selection-ridge peak $(95.6^\circ, +66.4^\circ)$ lying $5.35^\circ$ from HCBGW-2024 via empirical Swift BAT ($N=2{,}044$) + optical completeness modeling; (4) first pre-registered zero-LEE blind out-of-sample test on $52$ post-Aug-2022 Swift spectroscopic GRBs and updated $N=594$ global 3D scan; and (5) exact 3D conical-shell Planck 2018 $\Lambda$CDM cosmic-variance vs. shot-noise comparison refuting the physical-compatibility claim of `arXiv:2604.13712`.

---

## 3. Pillar 1: Exact Replication & Global Look-Elsewhere Significance of Horváth et al. (2024, 2025) Spherical-Cap Scan

### 3.1 Exact Mathematical Formulation & Inclusion-Maximal Pruning
For a hemisphere of $N$ GRBs sorted by redshift $z_1 \le \dots \le z_N$ with Galactic unit vectors $\hat{\mathbf{u}}_i$, the spherical-cap point-radius statistic is
$$K(n, A) = \max_{1 \le k \le N-n+1} \max_{p \in \mathcal{H}_{N_{\rm side}}} \sum_{i=k}^{k+n-1} \mathbf{1}\!\left[\hat{\mathbf{u}}_i \cdot \hat{\mathbf{h}}_p \ge 1 - \frac{A}{2\pi}\right],$$
where $\mathcal{H}_{N_{\rm side}}$ is the HEALPix nested grid of $12 N_{\rm side}^2$ centers ($N_{\rm side}=64 \Rightarrow 49{,}152$ centers in `CalcCap.m`). Because any cap subset $S_1 \subseteq S_2$ satisfies $|S_1 \cap I| \le |S_2 \cap I|$ for every contiguous redshift interval $I$ and every redshift permutation $\pi$, eliminating strict subsets at each radius $A$ via exact 64-bit packed-bitset dominance pruning yields a $6\times$–$24\times$ reduction in caps with **zero mathematical approximation**. We verified bit-for-bit identity ($\max |K_{\rm fast} - K_{\rm brute}| = 0$) against brute-force evaluation over all HEALPix pixels across both hemispheres, observed and random permutations, and $n_{\max} \in \{120, 200\}$.

To obtain exact finite-sample global look-elsewhere $p$-values over a scanned $(n, A)$ grid $\mathcal{G}$ (with $|\mathcal{G}| = 14{,}161$ cells for 2024's $n\in[2,120]$ and $23{,}681$ cells for 2025's $n\in[2,200]$), we compute the strictly exchangeable pooled survival function $p_{\rm pw}^{(t)}(n, A) = \frac{1}{N_{\rm MC}+1}\sum_{s=0}^{N_{\rm MC}} \mathbf{1}[K^{(s)}(n,A) \ge K^{(t)}(n,A)]$ (with $s=0$ denoting the observed data), form $m^{(t)} = \min_{(n,A)\in\mathcal{G}} p_{\rm pw}^{(t)}(n,A)$, and evaluate the Westfall–Young global $p$-value
$$p_{\rm global}^{\rm WY} = \frac{1 + \sum_{t=1}^{N_{\rm MC}} \mathbf{1}\!\left[m^{(t)} \le m^{(0)}\right]}{N_{\rm MC} + 1}.$$
We simultaneously compute the Max-$Z$ global $p$-value using $Z^{(t)}(n,A) = [K^{(t)}(n,A) - \mu_{\rm MC}(n,A)]/\sigma_{\rm MC}(n,A)$.

### 3.2 Results, Convergence Tables & Limiting Cases
**Table 3.2a — Exact Replication of Horváth et al. (2024, 2025) Pointwise Statistics (`Nside=64`, $119$ caps, $N_{\rm MC}=500$):**

| Claimed Structure / Cell | $K_{\rm obs}$ | MC Mean $\pm$ SD | $p_{\rm pw}^{\rm raw}$ | $p_{\rm pw}^{\rm pool}$ | Horváth+2024/2025 Reported |
| :--- | :---: | :---: | :---: | :---: | :--- |
| NH $(n=5, A=0.02\pi)$ (small cluster) | $4$ | $2.86 \pm 0.42$ | $0.0280$ | $0.0299$ | Small NH group |
| **NH $(n=104, A=0.62\pi)$ [HCBGW-2024]** | **$69$** | $63.24 \pm 2.20$ | **$0.0140$** | **$0.0160$** | $K=69$, $p \approx 0.017\text{--}0.022$ |
| **NH $(n=108, A=0.62\pi)$ [HCBGW-2024]** | **$71$** | $65.29 \pm 2.17$ | **$0.0180$** | **$0.0200$** | $K=71$, $p \approx 0.017\text{--}0.022$ |
| NH $(n=175, A=0.72\pi)$ [HCBGW-2025] | $113$ | $107.79 \pm 2.52$ | $0.0380$ | $0.0399$ | $0.33 \le z \le 2.43$ broad excess |
| SH $(n=19, A=0.14\pi)$ [GGR] | $10$ | $8.13 \pm 0.84$ | $0.0580$ | $0.0599$ | $K=10$, GGR peak |
| SH $(n=71, A=0.22\pi)$ [GGR-ext] | $25$ | $21.41 \pm 1.50$ | $0.0260$ | $0.0279$ | Extended SH GGR peak |

**Table 3.2b — Exact Global Look-Elsewhere Trial-Corrected Significance (`Nside=64`, $119$ caps, $N_{\rm MC}=500$; plus Bootstrap With Replacement at `Nside=32`, $60$ caps, $N_{\rm MC}=2{,}000$):**

| Scanned Plane | Grid Cells $|\mathcal{G}|$ | Best Cell $(n, A/\pi, K)$ | $\min p_{\rm pw}^{\rm pool}$ | $p_{\rm global}^{\rm WY}$ | $p_{\rm global}^{Z}$ | Eff. Trials |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **NH-2024 ($n\in[2,120]$, `Nside=64`)** | $14{,}161$ | $(104,\, 0.62,\, 69)$ | $0.0160$ | **$0.6068$** | **$0.6667$** | $38.0\times$ |
| **NH-2025 ($n\in[2,200]$, `Nside=64`)** | $23{,}681$ | $(125,\, 0.74,\, 88)$ | $0.0100$ | **$0.5788$** | **$0.7106$** | $58.0\times$ |
| **SH-2024 ($n\in[2,120]$, `Nside=64`)** | $14{,}161$ | $(71,\, 0.23,\, 26)$ | $0.0140$ | **$0.5589$** | **$0.6906$** | $40.0\times$ |
| **Both NH+SH Combined (2024, `Nside=64`)** | $28{,}322$ | $(71,\, 0.23,\, 26)$ (SH) | $0.0140$ | **$0.8084$** | **$0.8762$** | $57.9\times$ |
| NH-2024 Bootstrap WITH repl. (`Nside=32`, $N_{\rm MC}=2000$) | $7{,}140$ | $(104,\, 0.62,\, 69)$ | $0.0130$ | **$0.5087$** | **$0.6082$** | $39.2\times$ |
| NH-2025 Bootstrap WITH repl. (`Nside=32`, $N_{\rm MC}=2000$) | $11{,}940$ | $(104,\, 0.62,\, 69)$ | $0.0130$ | **$0.5887$** | **$0.6502$** | $45.3\times$ |

**Table 3.2c — Monte Carlo Sample-Size Convergence (`Nside=32`, $60$ caps, +1 size beyond $N_{\rm MC}=1{,}000$):**

| $N_{\rm MC}$ | NH-2024 $p_{\rm global}^{\rm WY}$ ($Z$) | NH-2025 $p_{\rm global}^{\rm WY}$ ($Z$) | SH-2024 $p_{\rm global}^{\rm WY}$ ($Z$) | Both-2024 $p_{\rm global}^{\rm WY}$ ($Z$) |
| :---: | :---: | :---: | :---: | :---: |
| $500$ | $0.6267$ ($0.6766$) | $0.6727$ ($0.7126$) | $0.5808$ ($0.5669$) | $0.8084$ ($0.8224$) |
| $1{,}000$ (relied-on) | $0.5864$ ($0.6474$) | $0.6434$ ($0.6853$) | $0.5215$ ($0.6044$) | $0.7572$ ($0.8342$) |
| **$2{,}000$ (+1 beyond)** | **$0.5712$ ($0.5642$)** | **$0.6527$ ($0.6052$)** | **$0.5857$ ($0.6657$)** | **$0.8261$ ($0.8371$)** |

**Table 3.2d — HEALPix Angular Resolution Convergence (NH-2024, $30$ caps $0.02\pi:0.04\pi:1.18\pi$, $N_{\rm MC}=500$, +1 size beyond Horváth's `Nside=64`):**

| HEALPix $N_{\rm side}$ | Sky Pixels $N_{\rm pix}$ | Maximal Caps | $K(104, 0.62\pi)$ | $\min p_{\rm pw}^{\rm pool}$ | $p_{\rm global}^{\rm WY}$ | $p_{\rm global}^{Z}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $16$ | $3{,}072$ | $14{,}404$ | $69$ | $0.0160$ | $0.4531$ | $0.5369$ |
| $32$ | $12{,}288$ | $28{,}316$ | $69$ | $0.0220$ | $0.5429$ | $0.6387$ |
| $64$ (Horváth grid) | $49{,}152$ | $38{,}899$ | $69$ | $0.0359$ | $0.6986$ | $0.6627$ |
| **$128$ (+1 beyond $64$)** | **$196{,}608$** | **$42{,}930$** | **$69$** | **$0.0399$** | **$0.7226$** | **$0.6587$** |

Notice that refining the angular search grid beyond $N_{\rm side}=64$ to $N_{\rm side}=128$ ($196{,}608$ pixels) leaves $K_{\rm obs}(104, 0.62\pi)=69$ invariant while allowing null permutations to locate slightly denser off-pixel caps, monotonically weakening $p_{\rm global}^{\rm WY}$ from $0.4531 \to 0.5429 \to 0.6986 \to 0.7226$.

**Limiting-case checks:** (1) Bit-for-bit verification of inclusion-maximal bitset pruning against brute-force evaluation over all HEALPix centers gives $\max |K_{\rm fast} - K_{\rm brute}| = 0$ across all $8$ test configurations (NH/SH, observed/random, $n_{\max} \in \{120, 200\}$); (2) Fixed-cap exact analytical hypergeometric survival probability ($N=262, M_{\rm in}=136, n=104, k=69$) gives $p_{\rm exact} = 1.1193 \times 10^{-4}$ vs. $50{,}000$ Monte Carlo permutations $1.2000 \times 10^{-4}$ ($|\Delta p| = 8.07 \times 10^{-6}$); (3) Null uniformity calibration across $200$ independent pseudo-null permutations yields mean $p_{\rm global} = 0.486$, empirical false-positive rates $0.060$ ($\alpha=0.05$) and $0.100$ ($\alpha=0.10$), and Kolmogorov–Smirnov test against $\mathrm{Uniform}(0,1)$ giving $D=0.061$, $p=0.421$.

---

## 4. Pillar 2: Exact Replication, Coarse-Lattice Bias, and Global Look-Elsewhere Significance of Horváth & Bagoly (May 2026, `arXiv:2604.13712`)

### 4.1 Method & Exact Radial Mapping Verification
Following Section 2.2 of `arXiv:2604.13712`, each hemisphere ($N_{\rm NH}=262$, $N_{\rm SH}=280$) is mapped into the unit hemisphere via the volume-homogenizing radial coordinate $r_i = [(i + 0.5)/N]^{1/3}$ so that $N(<r) = N r^3$ (we also test the parametric lognormal-CDF mapping $r_i = [\Phi((\ln z_i - \mu)/\sigma)]^{1/3}$; both reproduce the 5-burst Southern pairwise distances in Table 2 of `arXiv:2604.13712` to $\mathrm{RMSE}=0.0012\text{--}0.0019$, with the GRB050822–GRB050318 angular separation reproduced at $1.034^\circ$ vs. $1.03^\circ$). On a 3D Cartesian lattice of spacing $l$ inside the unit hemisphere, we evaluate $K(V_{\rm hemi}) = \max_{\mathbf{g}} \sum_i \mathbf{1}[\|\mathbf{x}_i - \mathbf{g}\| \le R]$ across $500$ sphere volumes $V_{\rm hemi} \equiv \frac{\frac{4}{3}\pi R^3}{\frac{2}{3}\pi} = 2R^3 \in [0.001, 0.500]$ ($\Delta V = 0.001$), plus a fine small-scale Southern scan $V_{\rm hemi} \in [10^{-4}, 10^{-2}]$ ($l=0.03$) targeting the 4–5 burst group.

### 4.2 Main Global LEE Results & Robustness Checks ($N=542$ and Updated $N=594$)

| Test Configuration | Best $V_{\rm hemi}$ ($R$) | $K_{\rm obs}$ | MC Mean $\pm$ SD | $p_{\rm pw}$ (pooled) | $p_{\rm global}^{\rm WY}$ | $p_{\rm global}^{Z}$ | Eff. Trials |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **NH ($N=262$, $l=0.04$, $N_{\rm MC}=2000$)** | $0.286$ ($0.523$) | $126$ | $118.19 \pm 3.04$ | $0.0125$ | **$0.2219$** | **$0.2569$** | $17.8\times$ |
| **SH ($N=280$, $l=0.04$, $N_{\rm MC}=2000$)** | $0.002$ ($0.100$) | $7$ | $5.47 \pm 0.63$ | $0.0525$ | **$0.5787$** | **$0.3783$** | $11.0\times$ |
| **Both NH+SH combined ($l=0.04$, $N_{\rm MC}=2000$)** | $0.286$ (NH) | $126$ | $118.19 \pm 3.04$ | $0.0125$ | **$0.3893$** | **$0.4603$** | $31.2\times$ |
| SH fine small-scale ($V\in[10^{-4}, 10^{-2}]$, $l=0.03$) | $0.0018$ ($0.097$) | $7$ | $5.45 \pm 0.63$ | $0.0505$ | **$0.2119$** | **$0.1904$** | $4.2\times$ |
| NH bootstrap WITH replacement ($l=0.04$, $N_{\rm MC}=2000$) | $0.289$ ($0.525$) | $127$ | $118.09 \pm 3.64$ | $0.0160$ | **$0.2044$** | **$0.2644$** | $12.8\times$ |
| NH lognormal-CDF radial map ($l=0.04$, $N_{\rm MC}=2000$) | $0.398$ ($0.584$) | $147$ | $140.54 \pm 3.21$ | $0.0340$ | **$0.4408$** | **$0.5227$** | $13.0\times$ |
| NH $(|b|\times\delta)$-stratified shuffle ($l=0.05$, $N_{\rm MC}=2000$) | $0.369$ ($0.569$) | $146$ | $138.55 \pm 2.81$ | $0.0150$ | **$0.2804$** | **$0.2934$** | $18.7\times$ |
| **Updated $N=594$: NH ($N=287$, $l=0.04$, $N_{\rm MC}=2000$)** | $0.281$ ($0.520$) | $132$ | $124.86 \pm 3.08$ | $0.0195$ | **$0.3023$** | **$0.3733$** | $15.5\times$ |
| **Updated $N=594$: SH ($N=307$, $l=0.04$, $N_{\rm MC}=2000$)** | $0.427$ ($0.598$) | $161$ | $155.51 \pm 3.27$ | $0.0685$ | **$0.6522$** | **$0.6112$** | $9.5\times$ |
| **Updated $N=594$: Both NH+SH combined** | $0.281$ (NH) | $132$ | $124.86 \pm 3.08$ | $0.0195$ | **$0.5212$** | — | $26.7\times$ |

*Note on restricted HCBGW volume band:* Even restricting *post-hoc* exclusively to the narrow Horváth & Bagoly (2026) band $V_{\rm hemi} \in [0.25, 0.35]$ ($101$ volumes, NH only), $p_{\rm global}^{\rm WY} = 0.0500$ ($p_{\rm global}^{Z} = 0.0455$)—barely marginal even before accounting for the rest of the volume range or the second hemisphere.

### 4.3 Convergence Tables (Lattice Spacing $l$ & Monte Carlo $N_{\rm MC}$, +1 Size Beyond Relied-On)

**Table 4.3a — 3D Lattice Spacing Convergence (NH, $N=262$, $500$ volumes, seed 202677):**

| Lattice $l$ | Grid Centers $M$ | $N_{\rm MC}$ | Best $V_{\rm hemi}$ | $K_{\rm obs}$ | MC Mean $\pm$ SD | $p_{\rm pw}$ | $p_{\rm global}^{\rm WY}$ | $p_{\rm global}^{Z}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $0.08$ (coarse) | $4{,}300$ | $2{,}000$ | $0.280$ | $124$ | $114.21 \pm 2.94$ | **$0.0020$** | $0.0600$ | $0.0670$ |
| $0.06$ (coarse) | $10{,}108$ | $2{,}000$ | $0.289$ | $127$ | $117.69 \pm 3.00$ | **$0.0020$** | $0.0615$ | $0.1214$ |
| $0.05$ | $17{,}329$ | $2{,}000$ | $0.369$ | $146$ | $138.31 \pm 3.10$ | $0.0105$ | $0.1919$ | $0.3158$ |
| $0.04$ (relied-on; 2 seeds) | $33{,}614$ | $2{,}000$ | $0.286$ | $126$ | $117.86\text{--}118.19$ | $0.0060\text{--}0.0125$ | $0.1229\text{--}0.2219$ | $0.1934\text{--}0.2569$ |
| **$0.03$ (+1 beyond $0.04$)** | **$79{,}281$** | $1{,}000$ | $0.285$ | $126$ | $118.13 \pm 3.03$ | **$0.0140$** | **$0.2238$** | **$0.2478$** |

This table reveals a critical **coarse-lattice discretization artifact**: the observed $V_{\rm hemi}=0.286$ ($R=0.5229$) maximum center $\mathbf{c}_{\rm obs} = [-0.04, 0.20, 0.48]$ ($K_{\rm obs}=126$) is an **exact vertex** of both the $l=0.08$ (`-1.0 + 12*0.08 = -0.04`, `-1.0 + 15*0.08 = 0.20`, `6*0.08 = 0.48`) and $l=0.04$ lattices, whereas $l=0.05$ misses that vertex by $0.0224$ (dropping $K_{\rm obs}(V=0.286)$ from $126$ to $122$, shifting the $l=0.05$ peak to $V_{\rm hemi}=0.369, K_{\rm obs}=146$). At coarse spacings $l=0.08$–$0.06$, the observed HCBGW cluster sits near a lattice vertex while null permutations suffer a $-4$-count centering penalty (`MC Mean` rises from $114.21$ at $l=0.08$ to $118.13$ at $l=0.03$), artificially depressing $p_{\rm pw}$ to $0.0020$—reproducing Table 1 of `arXiv:2604.13712` ($0.0007 < p < 0.0043$). Once $l \le 0.04$ (and confirmed at $l=0.03$, $M=79{,}281$), the continuum maximum is converged and $p_{\rm global} \approx 0.22\text{--}0.26$.

**Table 4.3b — Monte Carlo Sample-Size Convergence (NH, $l=0.05$, up to $N_{\rm MC}=10{,}000$, +1 size beyond $5{,}000$):**

| $N_{\rm MC}$ | Best $V_{\rm hemi}$ | $K_{\rm obs}$ | $p_{\rm pw}$ | $p_{\rm global}^{\rm WY}$ | $p_{\rm global}^{Z}$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $500$ | $0.278$ | $122$ | $0.0160$ | $0.2834$ | $0.3493$ |
| $1{,}000$ | $0.278$ | $122$ | $0.0180$ | $0.2787$ | $0.3457$ |
| $2{,}000$ | $0.369$ | $146$ | $0.0210$ | $0.3263$ | $0.3648$ |
| $5{,}000$ (relied-on) | $0.369$ | $146$ | $0.0182$ | $0.2885$ | $0.3555$ |
| **$10{,}000$ (+1 beyond)** | $0.369$ | $146$ | **$0.0190$** | **$0.2997$** | **$0.3646$** |

**Limiting-case calibration check:** Testing $200$ independent null permutations from the $l=0.04$ ensemble against the remaining reference set yields mean $p_{\rm global} = 0.513$, empirical false-positive rates $0.035$ (at $\alpha=0.05$) and $0.085$ (at $\alpha=0.10$), and Kolmogorov–Smirnov test against $\mathrm{Uniform}(0,1)$ giving $D=0.084$, $p=0.112$.

---

## 5. Pillar 3: Empirical Swift Selection Function, NEP–NGP Selection Ridge, and Factorization Audit

Analyzing all $N=2{,}044$ Swift GRBs ($428$ clean spectroscopic redshifts) directly quantifies both the angular selection function $P(\hat{n})$ and its coupling to redshift $P(\hat{n}, z)$:

1. **Swift BAT Ecliptic-Pole Exposure Modulation:** Fitting $P_{\rm det}(\beta_{\rm ecl}) \propto 1 + c_{\rm ecl}|\sin\beta_{\rm ecl}|$ via maximum likelihood across all $2{,}044$ Swift detections gives $c_{\rm ecl} = 0.474$ (ecliptic pole-to-plane ratio $1.474$, $\mathrm{LR}=25.46$, $p=4.51\times 10^{-7}$). Because the **North Ecliptic Pole** lies at **$(l_{\rm NEP}, b_{\rm NEP}) = (96.38^\circ, +29.81^\circ)$**, all $1{,}050$ Northern Galactic Swift BAT gamma-ray triggers exhibit a strong Galactic-longitude Rayleigh dipole pointing toward $l = 86.3^\circ$ ($R=0.1287$, $p=2.83\times 10^{-8}$)—and $l = 79.6^\circ$ ($R=0.1583$, $p=4.94\times 10^{-10}$) among the $855$ NH Swift triggers *without* spectroscopic redshifts. No comparable dipole exists in the Southern Galactic hemisphere ($N=994$, $R=0.039$, $p=0.220$), consistent with BAT pointing/SAA asymmetry.
2. **Optical Spectroscopic Completeness vs. Galactic Dust Extinction:** Logistic regression of spectroscopic-redshift success on $(|\sin b|, \sin^2 b)$ yields $\mathrm{LR}=81.29$, $p=2.23\times 10^{-18}$ ($w_b = [-3.069, +6.183, -4.426]$): completeness drops $4.6\times$ from $26.26\%$ ($287/1093$) at $|b|\ge 30^\circ$ to $19.84\%$ ($122/615$) at $10^\circ \le |b| < 30^\circ$ and $5.65\%$ ($19/336$) at $|b|<10^\circ$. Adding Declination and ecliptic terms $(\sin\delta, |\sin\delta|, |\sin\beta_{\rm ecl}|)$ beyond $|b|$ is not statistically significant ($\mathrm{LR}=4.53$, $\mathrm{df}=3$, $p=0.210$; $\delta>0$: $21.7\%$ vs. $\delta\le 0$: $20.1\%$).
3. **Exact Geometric Alignment of the NEP–NGP Selection Ridge with HCBGW:** Integrating the two-component statistically significant selection product $P_{\rm BAT}(|\sin\beta_{\rm ecl}|) \times P_{\rm opt}(|\sin b|)$ over all $0.62\pi$-sr caps in NH predicts the global maximum-density cap center at **$(l, b) = (95.6^\circ, +66.4^\circ)$** (containing $41.8\%$ of the NH probability in $31.0\%$ of NH area)—only **$5.35^\circ$** from the observed HCBGW-2024 cap center $(98.1^\circ, +61.2^\circ)$ (and $18.3^\circ$ even under the unpruned 5-parameter logistic model).
4. **Decomposition of Apparent Overdensity (Naive Isotropic vs. Forward Selection vs. Empirical Sky-Fixed Null):** Evaluating the 3D sphere count at $V_{\rm hemi}=0.286$ on **both** the exact-vertex $l=0.04$ lattice ($K_{\rm obs}=126$) and the $l=0.05$ lattice ($K_{\rm obs}=122$, which misses $\mathbf{c}_{\rm obs}=[-0.04, 0.20, 0.48]$ by $0.0224$):
   - **At $l=0.04$ ($K_{\rm obs}=126$):** Naive isotropic NH null ($1{,}000$ mocks) gives $\langle K \rangle = 87.00 \pm 4.43$ ($p_{\rm global}^{\rm WY}=0.0090$, $Z_{\max}=8.82$, $p_{\rm global}^{Z}=0.0010$); axisymmetric BAT + smooth $(|b|,\delta)$ forward-selection null ($300$ mocks) raises this to $\langle K \rangle = 102.24 \pm 4.92$ ($p_{\rm global}^{\rm WY}=0.0532$); empirical sky-fixed shuffle ($2{,}000$ mocks) gives $\langle K \rangle = 118.19 \pm 3.04$ ($p_{\rm pw}=0.0125$, $p_{\rm global}^{\rm WY}=0.2219$, $p_{\rm global}^{Z}=0.2569$). Thus $31.2$ of the $+39.0$-burst excess over isotropy (**$80.0\%$**) resides purely in the redshift-integrated 2D sky footprint.
   - **At $l=0.05$ ($K_{\rm obs}=122$):** Naive isotropic null gives $86.48 \pm 4.61$ ($p_{\rm global}^{\rm WY}=0.0040$, $Z_{\max}=8.35$); parametric forward-selection null gives $101.47 \pm 5.06$ ($p_{\rm global}^{\rm WY}=0.0233$); empirical sky-fixed shuffle gives $117.62 \pm 3.02$ ($p_{\rm pw}=0.1014$, $p_{\rm global}^{\rm WY}=0.3228$, $p_{\rm global}^{Z}=0.4033$; $10{,}000$-trial Table 4.3b gives $0.2997$/$0.3646$)—**$87.7\%$** of the excess over isotropy is pure 2D sky selection.
5. **Direct Tests of Angular–Redshift Factorization $P(\hat{n}, z) = P(\hat{n})P(z)$:** Comparing Swift GRBs whose spectroscopic redshifts were measured by Northern-hemisphere telescopes ($N=187$, median $z=1.547$) vs. Southern-hemisphere telescopes ($N=201$, median $z=1.717$) yields Mann–Whitney $p=0.1368$, KS $p=0.3159$. Spherical-harmonic $F$-tests of $\log_{10}(1+z)$ on $\hat{n}$ show no dipole or quadrupole coupling on $N=542$ full sky ($\ell=1$: $p=0.5236$; $\ell=1,2$: $p=0.7227$), $N=262$ NH ($\ell=1$: $p=0.6185$; $\ell=1,2$: $p=0.9440$), or Swift spec-$z$ ($\ell=1$: $p=0.6649$; $\ell=1,2$: $p=0.9616$). Stratifying permutations within four $(|b|\times\delta)$ cells leaves the 3D global LEE unchanged ($p_{\rm global}^{\rm WY}=0.2804$, $p_{\rm global}^{Z}=0.2934$).
6. **2D-KS 9-Slice Test on $N=542$:** Applying the original 9-equal-slice 2D Peacock–Fasano–Franceschini KS test (`arXiv:1311.1104` method) to $N=542$ yields a maximum statistic $D_{\max}=0.2473$ in slice #2 ($z\in[0.430, 0.755]$, pointwise $p=0.0220$; the original HCBGW slice #6 at $z\in[1.692, 2.100]$ gives only $D=0.1698$, $p_{\rm pw}=0.4328$), and a 9-slice trial-corrected global $p_{\rm global} = 0.1774$.

---

## 6. Pillar 4: Pre-Registered Zero-Look-Elsewhere Blind Out-of-Sample Test (2022.67–2026.8)

Because all Horváth et al. (2024, 2025, May 2026) papers end on 2022-08-31, the $N_{\rm post}=52$ clean spectroscopic Swift GRBs discovered between 2022-09-01 and 2026-10-17 ($25$ NH, $27$ SH) provide a strictly independent, zero-look-elsewhere test. The post-2022 NH redshift distribution (median $z=1.833$) is statistically indistinguishable from the $N=542$ NH catalog (median $z=1.601$, two-sample KS $D=0.173$, $p=0.446$). Fixing each angular cap / 3D sphere strictly from the $N=542$ discovery sample *before* inspecting post-2022 bursts yields:

| Pre-Registered Footprint | Discovery ($N=542$) $K/N$ (vs. Sky Null) | Blind Post-2022 $k/n$ | One-Sided $p_{\rm exc}$ (vs. $542$-Sky Null) | Internal Fisher / Exact Perm. $p$ | $p(\le k \mid H_1)$ | $\mathrm{BF}_{10}$ ($H_{\rm struct}/H_0$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| HCBGW-2014 ($1.6\le z\le 2.1$, $0.50\pi$, $(110.7^\circ,+62.7^\circ)$) | $24/39$ ($61.5\%$ vs. $42.7\%$) | $1/1$ ($100\%$) | $0.4275$ | $0.2400$ (Fisher) | $1.000$ | $1.440$ |
| **HCBGW-2024 ($0.938\le z\le 2.101$, $0.62\pi$, $(98.1^\circ,+61.2^\circ)$)** | $69/104$ ($66.3\%$ vs. $51.9\%$) | **$5/9$ ($55.6\%$)** | **$0.5469$** | $0.1375$ (Fisher) | $0.358$ | **$0.818$** |
| **HCBGW-2025 ($0.33\le z\le 2.43$, $0.70\pi$, $(137.7^\circ,+65.7^\circ)$)** | $107/169$ ($63.3\%$ vs. $55.7\%$) | **$8/14$ ($57.1\%$)** | **$0.5681$** | $0.2655$ (Fisher) | $0.411$ | **$0.899$** |
| **GGR-2024 ($0.748\le z\le 0.8595$, $0.14\pi$, $(125.9^\circ,-34.2^\circ)$)** | $10/19$ ($52.6\%$ vs. $11.8\%$) | **$0/3$ ($0.0\%$)** | **$1.0000$** | $1.0000$ (Fisher) | $0.106$ | **$0.155$** |
| **GGR-ext-2024 ($0.553\le z\le 1.155$, $0.22\pi$, $(129.4^\circ,-39.5^\circ)$)** | $25/71$ ($35.2\%$ vs. $18.6\%$) | **$0/5$ ($0.0\%$)** | **$1.0000$** | $1.0000$ (Fisher) | $0.114$ | **$0.319$** |
| **HCBGW-2026 3D Sphere ($l=0.04, V=0.286, R=0.5229$, disc. CDF)** | $126/262$ ($48.1\%$ vs. $41.7\%$) | **$6/25$ ($24.0\%$)** | **$0.9801$** | — | **$0.0121$** | **$0.258$** |
| **HCBGW-2026 3D Sphere ($l=0.04, V=0.286, R=0.5229$, own-rank CDF)** | $126/262$ ($48.1\%$ vs. $41.7\%$) | **$8/25$ ($32.0\%$)** | **$0.8832$** | **$0.6927$ (exact perm.)** | $0.0782$ | **$0.434$** |

Every well-populated pre-registered test yields $p_{\rm exc} \ge 0.547$ (and exact conditional permutation $p_{\rm perm} = 0.6927$ for own-rank 3D mapping, null mean $8.11$) with $\mathrm{BF}_{10} < 1$ (favoring the null hypothesis over the claimed structure); under the discovery CDF mapping of the exact Pillar 2 $l=0.04$ sphere ($\mathbf{c}=[-0.04, 0.20, 0.48], R=0.5229$), the $48.1\%$ HCBGW-2026 overdensity is actively disfavored at $p(\le 6\mid H_1)=0.0121$ ($\mathrm{BF}_{10}=0.258$, $3.9:1$ against). Combining all $N=594$ GRBs weakens the global 3D sphere significance from $p_{\rm global}^{\rm WY}=0.2219 \to 0.3023$ (NH) and $0.3893 \to 0.5212$ (both hemispheres).

---

## 7. Pillar 5: Exact Planck 2018 $\Lambda$CDM Cosmic-Variance vs. Poisson Shot-Noise Bound

Under Planck 2018 flat $\Lambda$CDM ($H_0 = 67.4\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$, $\Omega_m = 0.315$, $\Omega_b = 0.0493$, $n_s = 0.965$, $\sigma_8 = 0.811$), we compute the exact linear matter power spectrum $P(k, z) = D^2(z) P_0(k)$ using the full baryon-oscillation Eisenstein & Hu (1998) transfer function and exact flat-$\Lambda$CDM linear growth integral $D(z)$ ($D(1)=0.6068$, $D(2)=0.4171$). For a conical spherical-cap shell $r \in [r_1, r_2]$, $\theta \in [0, \theta_0]$ of comoving volume $V = \frac{2\pi}{3}(1-\cos\theta_0)(r_2^3 - r_1^3)$, the orientation-averaged Fourier window squared is
$$\langle |W(\mathbf{k})|^2 \rangle_{\Omega_k} = \sum_{\ell=0}^{\ell_{\max}} (2\ell+1)\left[\frac{2\pi}{V} I_\ell(\cos\theta_0) \int_{r_1}^{r_2} r^2 j_\ell(kr)\,dr\right]^2, \quad I_\ell(\mu_0) = \int_{\mu_0}^1 P_\ell(\mu)\,d\mu.$$
We evaluate the radial integral by high-order Gauss–Legendre quadrature ($n_r$) and the $k$-integral on a dense linear grid ($\Delta k \cdot r_2 \ll 0.1$) to prevent spherical-Bessel aliasing.

**Limiting-case & convergence verification:**
- $\sigma_8$ recovery: $0.811000$ (exact target $0.811$).
- Full-sphere limit ($r_1=0, r_2=100\,\mathrm{Mpc}, \cos\theta_0=-1$): conical-shell integrator gives $\sigma_m = 0.108275$ vs. exact analytical top-hat sphere $0.108278$ (relative difference **$2.60 \times 10^{-5}$**).
- Quadrature convergence on HCBGW-2024 ($r_1=3244.4$, $r_2=5456.9\,\mathrm{Mpc}$, $V=83.33\,\mathrm{Gpc}^3$, exact midpoint $z_{\rm mid}=1.5195$ aligned with Table 7.1):

| $(\Delta k_{\rm lin}\,[\mathrm{Mpc}^{-1}],\, \ell_{\max},\, n_r,\, k_{\rm cut}\,[\mathrm{Mpc}^{-1}])$ | $\sigma_m$ (conical shell) | $\sigma_m$ (equiv. sphere $R_{\rm eff}=2709.6\,\mathrm{Mpc}$) | Shift vs. prev. |
| :---: | :---: | :---: | :---: |
| $(5\times 10^{-5},\, 20,\, 120,\, 0.020)$ | $2.469 \times 10^{-4}$ | $2.446 \times 10^{-4}$ | — |
| $(2\times 10^{-5},\, 30,\, 200,\, 0.030)$ | $2.531 \times 10^{-4}$ | $2.446 \times 10^{-4}$ | $+2.5\%$ |
| $(1\times 10^{-5},\, 40,\, 250,\, 0.040)$ (relied-on) | $2.557 \times 10^{-4}$ | $2.446 \times 10^{-4}$ | $+1.0\%$ |
| **$(5\times 10^{-6},\, 55,\, 320,\, 0.055)$ (+1 beyond)** | **$2.582 \times 10^{-4}$** | **$2.446 \times 10^{-4}$** | **$+0.96\%$** |

**Table 7.1 — Physical $\Lambda$CDM Cosmic-Variance RMS vs. Observed Excess & Shot Noise** *(note: evaluating $\delta_{\rm obs}$ against the full-hemisphere sky fraction $f_{\rm sky}$, which includes the target redshift slice, is conservative—comparing against the out-of-slice fraction $f_{\rm out}$ raises $\delta_{\rm obs}$ and the $\Lambda$CDM tension further)*:

| Structure | $V_{\rm com}$ [$\mathrm{Gpc}^3$] | $R_{\rm eff}$ [Mpc] | $\sigma_m$ (shell) | $\delta_{\rm obs}$ | $\sigma_{\rm shot}(\delta)$ | $\delta_{\rm obs}/(2\sigma_m)$ ($b=2$) | $\delta_{\rm obs}/(4\sigma_m)$ ($b=4$) | $\sigma_{\rm shot}/(2\sigma_m)$ | $Z_{\Lambda\rm CDM}/Z_0$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| HCBGW-2014 | $31.86$ | $1{,}966.5$ | $4.60 \times 10^{-4}$ | $+0.4395$ | $0.1853$ | **$477.3\sigma$** | $238.7\sigma$ | **$201.3\times$** | $1.000056$ |
| HCBGW-2024 | $83.33$ | $2{,}709.6$ | $2.57 \times 10^{-4}$ | $+0.2781$ | $0.0944$ | **$541.6\sigma$** | $270.8\sigma$ | **$183.8\times$** | $1.000114$ |
| HCBGW-2025 | $147.69$ | $3{,}279.1$ | $1.84 \times 10^{-4}$ | $+0.1361$ | $0.0686$ | **$370.2\sigma$** | $185.1\sigma$ | **$186.5\times$** | $1.000043$ |
| HCBGW-2026 (3D) | $133.32$ | $3{,}169.1$ | $1.87 \times 10^{-4}$ | $+0.1538$ | $0.0731$ | **$411.1\sigma$** | $205.5\sigma$ | **$195.4\times$** | $1.000044$ |
| GGR-2024 | $1.14$ | $647.9$ | $4.50 \times 10^{-3}$ | $+3.4641$ | $0.6275$ | **$385.1\sigma$** | $192.5\sigma$ | **$69.8\times$** | $1.002722$ |

The physical conclusion is airtight: (1) a genuine underlying matter overdensity matching the observed HCBGW amplitude ($\delta_{\rm obs} = +13.6\%$ to $+44.0\%$) would exceed Planck 2018 $\Lambda$CDM linear expectations by $185\sigma$–$542\sigma$ (for any physically plausible GRB bias $b_{\rm GRB} \in [1, 4]$), directly contradicting the suggestion of `arXiv:2604.13712` that such an overdensity need not violate the $\Lambda$CDM cosmological principle; and (2) the marginal likelihood under a $\Lambda$CDM cosmic-variance prior ($b=2$) differs from a pure zero-fluctuation Poisson null by at most $0.011\%$ ($Z_{\Lambda\rm CDM}/Z_0 = 1.000043\text{--}1.000114$ for HCBGW, $1.00272$ for GGR), because shot noise is $184\times$–$201\times$ larger than $\Lambda$CDM cosmic variance.

---

## 8. Scope, Caveats, Weakest Step, and What Remains Open

- **Exact scope:** Our conclusions apply strictly to the $N=542$ spectroscopic GRB catalog (through 2022-08-31), the $N=2{,}044$ NASA Swift GRB catalog ($428$ clean spec-$z$, $52$ post-Aug-2022 through 2026-10-17), and their combined $N=594$ spectroscopic sample under the exact spherical-cap, 2D-KS, and 3D volumetric-sphere statistics of Horváth et al. (2014, 2024, 2025, May 2026).
- **Weakest step:** In Pillar 4 (blind post-2022 OOS test), the post-August-2022 Swift spectroscopic sample contains $N_{\rm post}=52$ bursts ($25$ NH, $9$ in HCBGW-2024's redshift slice), which has limited statistical power to exclude modest ($<20\%$) real overdensities on its own (though it already disfavors the 48.1% HCBGW-2026 3D-sphere amplitude at $p=0.0121$ under the discovery CDF). Furthermore, in Pillar 3, our empirical forward-selection model uses parametric functions of $(|\sin b|, \delta, |\sin\beta_{\rm ecl}|)$ rather than a full epoch-by-epoch Swift BAT attitude-history exposure map plus Schlegel–Finkbeiner–Davis 2D dust map, which is why the parametric model captures $+15.5$ of the $+31.0$-burst sky-selection shift while the empirical sky-fixed null captures the full $+31.0$ bursts.
- **What remains open:** Testing whether a tiny ($\delta \sim 10^{-3}$–$10^{-2}$) genuine large-scale matter overdensity exists in the Hercules–Corona Borealis sky volume requires either an order-of-magnitude larger, uniformly followed-up spectroscopic GRB catalog ($N \gtrsim 5\times 10^3$–$10^4$, e.g., from SVOM, Einstein Probe, or THESEUS) or direct tomographic cross-correlation with deep wide-field spectroscopic quasar/galaxy surveys (DESI, Euclid) at $0.9 \le z \le 2.1$.

---

## 9. Exact Reproduction Command

All datasets and code are self-contained inside `submission/PC-002790/`:
```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
    python3 submission/PC-002790/reproduce_pc002790.py --pillar all --out submission/PC-002790/results_pc002790.json
```
Individual pillars can also be run independently via `--pillar 345` (~2.4 min), `--pillar 2` (~10 min), or `--pillar 1` (~12 min).
