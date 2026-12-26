# Deriving and Relating the Distance Exponents of Urban Gravity Models (PC-007809)

## Executive Summary

We answer both parts of PC-007809—deriving the power-law distance exponents $\gamma$ for (ii) urban expansion and (iii) interaction-based economic output using only quantities determined without fitting the kernel, and resolving whether one kernel can govern (i) mobility, (ii) urban expansion, and (iii) economic interaction simultaneously:

1. **Exact Compatibility / Incompatibility Theorem (Theorem 1):** No single power-law kernel $K(r) \propto r^{-\gamma}$ can simultaneously produce asymptotic superlinear socioeconomic scaling in setting (iii) ($\gamma_{\text{(iii)}} < D_p$) and a size-independent, normalizable (localized) urban-expansion kernel in setting (ii) on a 2D land lattice ($\gamma_{\text{(ii)}} > 2$) whenever the population correlation/fractal dimension satisfies $D_p \le 2$:
   $$\gamma_{\text{(iii)}} = (2 - \beta_{\text{super}}) D_p < D_p \le 2 < \gamma_{\text{(ii)}}.$$
   A narrow 3D loophole exists only when expansion stays 2D ($d_{\text{exp}} = 2$) while population occupies a 3D fractal ($2 < D_p \le 3$), requiring $\beta_{\text{super}} < 2 - 2/D_p$. At the empirical 3D box-counting reference value $D_p \approx 2.14$ for large UK cities (Molinero & Thurner 2021; used as the closest available empirical proxy for 3D urban population dimension, rather than a directly measured pair correlation dimension $D_2$), this caps $\beta_{\text{super}} < 1.065$, which is rejected by every European national point estimate in Bettencourt & Lobo (2015, Table 1; $\beta_{\text{GDP}} \in [1.08, 1.20]$). Matching $\gamma_{\text{Paris}} \approx 2.5$ with France's $\beta_{\text{GDP}} = 1.20$ would require $D_p = 3.125 > 3$, which is geometrically impossible in $\mathbb{R}^3$. Thus, **the three kernels must carry different exponents**, unless one drops either planar localization ($\gamma_{\text{(ii)}} > 2$) or asymptotic power-law superlinearity ($\gamma_{\text{(iii)}} < D_p$).

2. **Derivation of $\gamma_{\text{(ii)}}$ for Urban Expansion (Section 3):**
   - *Theorem 2 (Continuous preferential-attachment gravity growth, exact):* For unbounded population growth $\partial_t \rho = \lambda (P * \rho)$ with $P(r) = \frac{\gamma - 2}{2\pi} a^{\gamma - 2}(r^2 + a^2)^{-\gamma/2}$ ($\gamma \in (2, 4)$), the exact 2D Fourier transform is a MacDonald-Bessel function, $\rho(\mathbf{r}, t)/M(t)$ converges to a 2D isotropic Lévy $(\gamma - 2)$-stable law of core scale $L(t) \sim (\ln M)^{1/(\gamma-2)}$, the far-field radial density slope equals $-\gamma_{\text{(ii)}}$, and the constant-density footprint area $A(M) = \pi r_*(M)^2$ yields the kernel-fit-free estimator
     $$\gamma_{\text{(ii)}}^{\text{PA}} = \frac{2}{\beta_A^{\text{eff}}(M)}\left(1 + \frac{1}{\ln(M/M_0)}\right) \xrightarrow{M \to \infty} \frac{2}{\beta_A}.$$
     Using France's urbanized-area allometry $\beta_A = 0.85\,[0.75, 0.95]$ (Bettencourt & Lobo 2015, 15 FUAs incl. Paris) gives $\gamma_{\text{(ii)}}^{\text{PA}} = 2.35\,[2.11, 2.67]$ asymptotically, and $2.50$–$2.59$ with the finite-size log correction ($M_{\text{ref}} \in [2.4\times 10^6, 1.15\times 10^7], M_0 \in [1, 100]$), matching Paris's fitted $\gamma_{\text{Paris}} \approx 2.5$ (Rybski et al. 2013). **Crucial scope test:** simulations of the *binary* model $w_k \in \{0, 1\}$ (Rybski et al. 2013 Eq. 1) confirm localization for $\gamma > 2$ and an outer sparse-tail slope near $2.23$ at $\gamma = 2.5, N = 513$, but show that binary saturation breaks $\beta_A = 2/\gamma$ ($\beta_A^{\text{core}} \in [1.03, 1.17]$ for $\gamma = 2.50$, and $[1.02, 1.21]$ across all fitted runs at $\gamma = 2.50, 3.50$, instead of $0.80$).
   - *Additional mechanism-dependent bridges* (with explicit extra assumptions): (a) mobility plus intervening-land screening gives $\gamma_{\text{(ii)}}^{\text{comp}} = \gamma_0 + D_u$ ($2.67$ using Boucherie et al. 2025's global $\gamma_0 \approx 1$ and all-Denmark address $\alpha = 0.67 \Rightarrow D_2 = 1.67$; $2.29 \pm 0.20$ using intra-city $\beta_{\text{loc}} = 0.60 \pm 0.20$ and building $D_2 = 1.69 \pm 0.04$ from the 30 largest Danish cities, or $2.27 \pm 0.21$ using address $D_2 = 1.67 \pm 0.05$); (b) Alonso–Muth–Mills Cobb–Douglas bid-rent with logit land conversion gives $\gamma_{\text{(ii)}}^{\text{AMM}} = \frac{\varepsilon_H}{\alpha_H \mu_{\text{mob}}}\gamma_{\text{(i)}}$ ($\approx 2.5$–$3.0$ for housing share $\alpha_H \approx 1/3$, $\gamma_{\text{(i)}} \approx 0.85$–$1.0$, and $\varepsilon_H/\mu_{\text{mob}} \approx 1$).

3. **Derivation of $\gamma_{\text{(iii)}}$ from Contact-Consistent Choice Rules (Section 4):**
   - Person-rank ($\gamma = D_p$, $Y \sim N \ln N$) and radiation ($\gamma = 2D_p$, $Y \sim N$) fail asymptotic power-law superlinearity (verified on Soneira–Peebles fractals with $D_p = 1.5$ up to $N = 4096$).
   - *Theorem 3a (2D Schläpfer co-visitation):* From $q_x(r,f) = k_x/(rf)^2$ (Schläpfer et al. 2021), the exact 2D co-location convolution scales as $p_{\text{meet}}(r) \sim \frac{4\pi}{r^2}\ln(r/r_\varepsilon)$ (verified numerically to $99.98\%$ at $r = 40$). For uniform venues $M \propto N$ and fixed $k_x$, $Y_{\text{co-vis}}(N) \sim N[\ln(N/N_0)]^2$, yielding local slope $1 + 2/\ln(N/N_0) = 1.145$ at $N/N_0 = 10^6$—mimicking superlinearity over real city sizes while decaying to $1$ asymptotically.
   - *Theorem 3b (Fractal-street generalized Schläpfer law):* Replacing the Euclidean circle perimeter $2\pi r$ in Schläpfer's radial flux-conservation equation with a fractal street-network boundary measure $\propto r^{D_{\text{infra}}-1}$ and imposing $rf$-collapse forces $q_x(r,f) \propto (rf)^{-D_{\text{infra}}}$ ($\eta = D_{\text{infra}}$, a falsifiable prediction!) and links directly to Ribeiro's isotropic pairwise kernel $\gamma_{\text{(iii)}} = D_{\text{infra}}$ (giving $\beta_{\text{super}} = 2 - D_{\text{infra}}/D_p$ when $D_{\text{infra}} < D_p$). Separately, for co-visitation with vertical stacking ($M \sim R^{D_{\text{infra}}} \sim N^{D_{\text{infra}}/D_p}$ street venues, $C_{\text{infra}} = N/M \sim N^{1 - D_{\text{infra}}/D_p}$, fixed daily trip budget), $Y = \sum_{x=1}^M V_x^2 \sim M C_{\text{infra}}^2 \sim N^{2 - D_{\text{infra}}/D_p}$ holds for *any* budget-normalized translation-invariant kernel (driven by venue-count dimension $M$, not by $\eta$; UK $D_p = 2.14, D_{\text{infra}} = 1.84 \implies \beta_{\text{super}} = 1.140$, vs. GDP $1.12\,[1.00, 1.25]$). We also prove a constant-budget homogeneous-venue no-go condition ($\sum_z \Lambda_z^2 = N$ if $\Lambda_z$ is uniform).
   - *Theorem 3c (Maximum-entropy log-cost travel budget):* Maximizing entropy at fixed geometric-mean interaction distance $r_g = \exp\langle \ln r \rangle$ yields $K_{\text{(iii)}}(r) \propto r^{-\gamma_{\text{(iii)}}}$ with $\gamma_{\text{(iii)}}$ determined exactly by inverting $\mathcal{L}((D_p - \gamma)\ln(R_{\max}/r_1)) = \ln(r_g/r_1)/\ln(R_{\max}/r_1)$. Asymptotically $\gamma_{\text{(iii)}} = D_p - 1/|\ln(r_g/R_{\max})| = D_p - \phi/(1-\phi)$ ($\phi = \langle r \rangle / R_{\max}$), **iff** $r_g \gg \sqrt{r_1 R_{\max}}$ and $r_g/R_{\max}$ stays bounded away from $0$; holding $r_g = 3$ km fixed drives $\gamma > D_p = 2$ past $R_{\max} = r_g^2/r_1 = 900$ km, collapsing output to linear scaling. (Because MaxEnt normalizes $\sum_j p_{ij}=1$, obtaining $\beta_{\text{super}} = 2 - \gamma/D_p$ requires interpreting $r_{ij}^{-\gamma}$ as an unnormalized interaction propensity rather than a fixed-budget probability.)

4. **Reconciliation of Setting (i) Mobility (Section 5):** We reconcile the broad empirical range $\gamma_{\text{(i)}} \in [0.5, 3]$ via observable/normalization mismatch (Section 1), origin–destination mass regimes in radiation-on-landscape (Hong et al. 2019), core–periphery traffic heterogeneity (Kwon et al. 2023), and city-scale aggregation in Boucherie et al. (2025). Evaluating Boucherie et al.'s SI §3.5 Eqs. (158)–(162) exactly reveals a subtle sensitivity to city-radius exponent $\tau_R$ and weighting: with self-consistent $p(r) \propto r$, the intermediate slope is $\mathrm{clamp}(\sigma, \beta_{\text{loc}}, \alpha_{\text{loc}})$ with $\sigma = \tau_R - p_{\text{wt}} + 1$ ($p_{\text{wt}} = 2$ for address weighting, $p_{\text{wt}} = 4$ for pair weighting).

**Verdict classification:** `partial` (rigorous incompatibility theorem, exact continuous PA derivation of $\gamma_{\text{(ii)}}$ matching Paris's $\approx 2.5$ from non-fitted $\beta_A$, exact contact-consistent derivations of $\gamma_{\text{(iii)}}$ under explicit assumptions, and complete reproducible verification; *not* a closed parameter-free derivation of the *binary* Paris kernel $\gamma_{\text{Paris}} \approx 2.5$ without either replacing binary saturation with unbounded population PA growth or invoking an extra screening/elasticity assumption, and the empirical test uses published summary exponents rather than raw land-cover/mobility microdata).

---

## Reproduction

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-007809/verify_urban_gravity.py
```

Outputs `submission/PC-007809/results_data.json` (~100 KB) in ~31 s on 1 CPU core (Python 3.10, `numpy`, `scipy`). All literature values cited come exclusively from papers downloaded and opened during this session (Section 8); paywalled `Singularity cities` (Li, Rybski & Kropp 2021) was not accessed in full text, so no equations from it are quoted.

---

## 1. Exact Observable-to-Kernel Dictionary

Much of the reported spread $\gamma \in [0.5, 3]$ arises from conflating mathematically distinct observables:

| Observable | Scaling vs. distance $r$ | Relation to pairwise kernel $K(r) \propto r^{-\gamma}$ | Source |
|---|---|---|---|
| Pair-normalized move density $\pi(r) = f(r)/p(r)$ | $r^{-s}$ | $\gamma = s$ (directly isolates $K(r)$; $s = 0.98$ globally, $0.60 \pm 0.20$ intra-city, $2.0 \pm 0.21$ inter-city) | Boucherie et al. (2025) |
| Raw 1D move-distance PDF $f(r)$ | $r^{-\alpha_f}$ | On a fractal with pair correlation dimension $D_2$ ($p(r) \propto r^{D_2 - 1}$), $\gamma = \alpha_f + D_2 - 1$ ($\alpha_f + 1$ in uniform 2D) | Boucherie et al. (2025) |
| Area-normalized visitation flux $V_{x',x}/A_{x'}$ | $r^{-\gamma_A}$ | If density around a typical site scales as $\rho(r) \propto r^{D_p - 2}$, per-person kernel $dV/dN \propto r^{-\gamma_K}$ has $\gamma_K = \gamma_A + D_p - 2$ (equals $\gamma_A$ when $D_p = 2$, equals $D_p$ when $\gamma_A = 2$ and $D_p < 2$) | Schläpfer et al. (2021); Dong et al. (2020) |
| Doubly-rescaled OD flow $T_{ij}/(T_i T_j)$ | $r^{-\gamma_{kk'}}$ | Depends on traffic-volume group pair $(k, k')$ (e.g. Chicago: $\gamma_{1,1} \approx 0.10$, $\gamma_{10,10} \approx 0.94$, aggregate $\gamma_s \approx 0.53$) | Kwon et al. (2023) |

**Critical distinction (correlation dimension vs. radial profile):** For a statistically homogeneous fractal of correlation dimension $D_2$, the average number of individuals within radius $r$ of a typical individual scales as $N(r) \propto r^{D_2}$, so the pair PDF obeys $p(r) \propto r^{D_2 - 1}$ (Boucherie et al. 2025 report $p(r) \propto r^{0.67}$ for all-Denmark buildings and addresses at $25\text{ m}$–$4\text{ km}$, i.e. $D_2 = 1.67$, and in SI Fig. 10 for the 30 largest Danish cities report $\langle \alpha \rangle = 0.69 \pm 0.04$ for buildings and $0.67 \pm 0.05$ for addresses at $25$–$200\text{ m}$). By contrast, around a single CBD, the radial density profile $\rho(r)$ decreases outward (exponentially in Clark's law or as a power law in the outer tail of preferential-attachment growth). The two exponents must not be conflated.

---

## 2. Theorem 1: Exact Compatibility / Incompatibility Theorem

### Statement

Consider an urban system with population correlation/fractal dimension $D_p$ (so $N(r) = N_0 r^{D_p}$ for $r_1 \le r \le R_{\max}$, with total population $N = N_0 R_{\max}^{D_p}$), and an urban-expansion process on a $d_{\text{exp}}$-dimensional lattice of linear radius $L$ (with lattice spacing $a = 1$) governed by the normalized gravity rule of Rybski et al. (2013, Eq. 1):
$$q_j = C\,\frac{\sum_{k \neq j} w_k\, d_{jk}^{-\gamma_{\text{(ii)}}}}{\sum_{k \neq j} d_{jk}^{-\gamma_{\text{(ii)}}}}, \qquad C = \frac{1}{\max_j \left(\sum_{k \neq j} w_k d_{jk}^{-\gamma_{\text{(ii)}}} / \sum_{k \neq j} d_{jk}^{-\gamma_{\text{(ii)}}}\right)}.$$
Suppose setting (iii) uses $p_{\text{int}}(r) \propto r^{-\gamma_{\text{(iii)}}}$ with distance-independent per-interaction output $g(r) = \text{const}$ (Ribeiro et al. 2017; Ribeiro, Li, Born & Rybski 2023 Eq. 10), so that
$$Y(N) = N \left[ c_1 N^{1 - \gamma_{\text{(iii)}}/D_p} + c_2 \right] \quad (\gamma_{\text{(iii)}} \neq D_p), \qquad Y(N) \sim N \ln N \quad (\gamma_{\text{(iii)}} = D_p).$$

1. **Condition for asymptotic superlinear scaling in (iii):** $Y(N) \sim N^{\beta_{\text{super}}}$ with $\beta_{\text{super}} > 1$ as $N \to \infty$ holds **if and only if**
   $$\gamma_{\text{(iii)}} < D_p, \qquad \text{with } \gamma_{\text{(iii)}} = (2 - \beta_{\text{super}})\,D_p.$$
2. **Conditions for size-independent, localized expansion in (ii):** On the $d_{\text{exp}}$-dimensional lattice with bulk normalization sum $Z_\gamma(L) = \sum_{0 < |x| \le L} |x|^{-\gamma}$:
   - **$Z_\gamma(L)$ converges as $L \to \infty$ iff $\gamma_{\text{(ii)}} > d_{\text{exp}}$.**
   - For a single central seed in disk $B(0, L)$ (continuum approximation, UV cutoff $a = 1$), the outer-annulus probability fraction $F_{\text{out}}(\gamma, L) = \mathbb{P}(r \in [L/2, L])$ and expected single-step displacement $\langle r \rangle(\gamma, L)$ satisfy:
     $$F_{\text{out}}(\gamma, L) = \begin{cases} \dfrac{1 - 2^{\gamma - d_{\text{exp}}}}{1 - (a/L)^{d_{\text{exp}} - \gamma}} \xrightarrow{L \to \infty} 1 - 2^{\gamma - d_{\text{exp}}} > 0, & \gamma < d_{\text{exp}}, \\[6pt] \dfrac{\ln 2}{\ln(L/a)} \to 0, & \gamma = d_{\text{exp}}, \\[6pt] \dfrac{2^{\gamma - d_{\text{exp}}} - 1}{(L/a)^{\gamma - d_{\text{exp}}} - 1} \sim (2^{\gamma - d_{\text{exp}}} - 1)(a/L)^{\gamma - d_{\text{exp}}} \to 0, & \gamma > d_{\text{exp}}. \end{cases}$$
     For $d_{\text{exp}} = 2$, $\langle r \rangle = \Theta(L)$ for $\gamma < 2$, $\sim L/\ln(L/a)$ for $\gamma = 2$, $\sim \frac{\gamma-2}{3-\gamma} a^{\gamma-2} L^{3-\gamma}$ for $2 < \gamma < 3$, $\sim a \ln(L/a)$ for $\gamma = 3$, and $\to \frac{\gamma-2}{\gamma-3} a < \infty$ for $\gamma > 3$ (finite variance requires $\gamma > 4$).
3. **Strict incompatibility when $D_p \le d_{\text{exp}}$:** In particular, for any planar city ($D_p \le 2$) on a 2D land-cover grid ($d_{\text{exp}} = 2$)—or any 3D city ($D_p \le 3$) with 3D expansion ($d_{\text{exp}} = 3$)—no single exponent $\gamma$ satisfies both conditions:
   $$\gamma_{\text{(iii)}} = (2 - \beta_{\text{super}}) D_p < D_p \le d_{\text{exp}} < \gamma_{\text{(ii)}}, \qquad \gamma_{\text{(ii)}} - \gamma_{\text{(iii)}} > (\beta_{\text{super}} - 1) D_p + (d_{\text{exp}} - D_p) > 0.$$
4. **Exact 3D dimensional-mismatch window ($d_{\text{exp}} = 2 < D_p \le 3$):** A single $\gamma = \gamma_{\text{(ii)}} = \gamma_{\text{(iii)}}$ can satisfy both $\gamma > 2$ and $\gamma < D_p$ **if and only if**
   $$D_p > 2 \quad \text{and} \quad 1 < \beta_{\text{super}} < 2 - \frac{2}{D_p}.$$

*Proof.* Part 1 follows by integrating $N_0 D_p r^{D_p - 1 - \gamma} dr$ from $r_1$ to $R_{\max} = (N/N_0)^{1/D_p}$ (Ribeiro, Li, Born & Rybski 2023, Eqs. 8–10). Part 2 follows by evaluating $\int_{L/2}^L r^{d_{\text{exp}}-1-\gamma} dr / \int_a^L r^{d_{\text{exp}}-1-\gamma} dr$ and $\int_a^L r^{d_{\text{exp}}-\gamma} dr / \int_a^L r^{d_{\text{exp}}-1-\gamma} dr$ (with the $d_{\text{exp}}=2$ integral checks at $\gamma = 2, 3$ elementary). Parts 3–4 follow immediately from chaining $\gamma_{\text{(iii)}} = (2 - \beta_{\text{super}})D_p$ with $\gamma_{\text{(ii)}} > d_{\text{exp}}$. $\square$

*(Scope caveat: if interaction output grows strongly with distance, $g(r) \propto r^\eta$ with $\eta > 0$ as in Yakubo et al. summarized in Ribeiro & Rybski 2023 Eq. 50, the threshold shifts to $\gamma_{\text{(iii)}} < D_p + \eta$. Likewise, if expansion in setting (ii) uses a domain-dependent non-normalizable kernel $\gamma \le 2$, city morphology ceases to be localized, as verified in Section 3.3.)*

### Numerical Verification (2D Square Lattice, $L = 64 \to 2048$; $L = 2048$ is one size beyond $1024$)

| $\gamma$ | $L=64$: $Z / F_{\text{out}} / \langle r \rangle$ | $L=256$: $Z / F_{\text{out}} / \langle r \rangle$ | $L=1024$: $Z / F_{\text{out}} / \langle r \rangle$ | $L=2048$: $Z / F_{\text{out}} / \langle r \rangle$ | Continuum limit ($F_{\text{out}}$; $\langle r \rangle/L$) |
|---:|---|---|---|---|---|
| 1.50 | 90.42 / 0.3260 / 23.68 | 190.98 / 0.3085 / 89.82 | 392.04 / 0.3004 / 350.10 | 558.61 / 0.2982 / 694.98 | 0.2929; 0.3333 ($Z \to \infty$) |
| 2.00 | 28.71 / 0.1520 / 13.86 | 37.43 / 0.1164 / 42.87 | 46.14 / 0.0944 / 139.37 | 50.49 / 0.0863 / 254.77 | 0; 0 ($Z \sim 2\pi \ln L$; $F_{\text{out}}^{\text{cont}}(2048)=0.0909$) |
| 2.50 | 13.67 / 0.0477 / 6.62 | 14.45 / 0.0225 / 13.21 | 14.85 / 0.0110 / 26.41 | 14.96 / 0.0077 / 37.34 | 0; 0 ($Z$ conv., $\langle r \rangle \sim L^{0.5}$) |
| 3.00 | 8.94 / 0.0110 / 3.21 | 9.01 / 0.0027 / 4.15 | 9.03 / 0.0007 / 5.11 | 9.03 / 0.0003 / 5.59 | 0; 0 ($Z$ conv., $\langle r \rangle \sim \ln L$) |
| 3.50 | 7.00 / 0.0021 / 1.95 | 7.01 / 0.0003 / 2.06 | 7.01 / 0.0000 / 2.12 | 7.01 / 0.0000 / 2.13 | 0; 0 (both conv.) |
| 4.00 | 6.03 / 0.0004 / 1.48 | 6.03 / 0.0000 / 1.49 | 6.03 / 0.0000 / 1.50 | 6.03 / 0.0000 / 1.50 | 0; 0 (both conv.) |

At $\gamma = 2.00$, $Z(2L) - Z(L) = 4.3553$ between $L=1024$ and $2048$, matching $2\pi \ln 2 = 4.3552$.

### Empirical Test of the 3D Compatibility Window

Using $D_p = 2.14$ (largest UK cities, Molinero & Thurner 2021) gives $\beta_{\text{super}}^{\max} = 2 - 2/2.14 = 1.0654$. Testing against Bettencourt & Lobo (2015, Table 1) GDP scaling exponents:

| Urban system ($N_c$) | $\beta_{\text{GDP}}$ [95% CI] | $\gamma_{\text{(iii)}}$ if $D_p=2$ | $\gamma_{\text{(iii)}}$ if $D_p=2.14$ [CI] | $D_p$ needed for $\gamma = 2.5$ | Single $\gamma > 2$? |
|---|---:|---:|---:|---:|---|
| France (15) | 1.20 [1.15, 1.26] | 1.60 | 1.71 [1.58, 1.82] | **3.125** ($>3$) | **No** (even CI $< 2$) |
| UK (15) | 1.12 [1.00, 1.25] | 1.76 | 1.88 [1.61, 2.14] | 2.841 | Point est. No |
| Spain (8) | 1.13 [0.97, 1.30] | 1.74 | 1.86 [1.50, 2.20] | 2.874 | Point est. No |
| Italy (11) | 1.08 [0.82, 1.35] | 1.84 | 1.97 [1.39, 2.55] | 2.717 | Point est. No |
| Germany (24) | 1.17 [1.06, 1.28] | 1.66 | 1.78 [1.54, 2.01] | 3.012 ($>3$) | Point est. No |
| Europe pooled (102) | 1.17 [1.11, 1.22] | 1.66 | 1.78 [1.67, 1.90] | 3.012 ($>3$) | **No** (even CI $< 2$) |

Every point estimate fails $\gamma_{\text{(iii)}} > 2$; for both France and pooled Europe, the entire 95% CI lies below $2$. Moreover, achieving $\gamma = \gamma_{\text{Paris}} \approx 2.5$ at $\beta_{\text{super}} = 1.15$ requires $D_p = 2.5/0.85 = 2.94$ (near-solid 3D packing), and at France's $\beta_{\text{GDP}} = 1.20$ requires $D_p = 3.125 > 3$.

---

## 3. Deriving $\gamma_{\text{(ii)}}$ for Urban Expansion (Without Fitting the Kernel)

### 3.1 Theorem 2: Exact Continuous Preferential-Attachment Gravity Growth

Consider a non-saturating 2D population-growth model (the continuous limit of attaching each new inhabitant at site $\mathbf{x}$ with probability proportional to $\sum_k m_k (|\mathbf{x} - \mathbf{x}_k|^2 + a^2)^{-\gamma/2}$, $\gamma \in (2, 4)$):
$$\partial_t \rho(\mathbf{r}, t) = \lambda (P * \rho)(\mathbf{r}, t), \qquad \rho(\mathbf{r}, 0) = M_0 \delta(\mathbf{r}), \qquad P(\mathbf{r}) = \frac{\gamma - 2}{2\pi}\, a^{\gamma - 2} (r^2 + a^2)^{-\gamma/2}.$$
1. **Exact solution:** Setting $\lambda = 1$ (so mean total mass is $M(t) = M_0 e^t$, $t = \ln(M/M_0)$), the 2D Fourier transform is $\hat{\rho}(\mathbf{k}, t) = M_0 \exp(t \hat{P}(\mathbf{k}))$, where for $\nu = (\gamma - 2)/2 \in (0, 1)$,
   $$\hat{P}(k) = \frac{2^{1-\nu}}{\Gamma(\nu)}\,(ak)^\nu K_\nu(ak) = 1 - c_\nu (ak)^{2\nu} + O((ak)^2), \qquad c_\nu = \frac{\Gamma(1 - \nu)}{\nu\,\Gamma(\nu)\,2^{2\nu}}.$$
   (At $\gamma = 3, \nu = 1/2$: $\hat{P}(k) = e^{-ak}$ exactly, so $P^{*n}(r) = \frac{na}{2\pi(r^2 + n^2 a^2)^{3/2}}$.)
2. **Exact Lévy-stable core and power-law radial tail:** For $r \gg a$, the normalized smooth density $\bar{\rho}(r, t) = \rho(r, t)/M(t)$ converges to $L(t)^{-2} f_\nu(r/L(t))$ with core scale $L(t) = a(c_\nu t)^{1/(2\nu)} = a(c_\nu \ln(M/M_0))^{1/(\gamma-2)}$, where $f_\nu$ is the 2D isotropic $(2\nu)$-stable density with large-$x$ series expansion ($x = r/L(t)$):
   $$f_\nu(x) \sim \frac{1}{\pi x^2} \sum_{m=1}^\infty \frac{(-1)^m}{m!}\,\frac{\Gamma(1 + m\nu)}{\Gamma(-m\nu)}\left(\frac{2}{x}\right)^{2m\nu}.$$
   By Stirling's formula, the term magnitudes scale as $\sim m^{(2\nu - 1)m}(2/x)^{2m\nu}$: the series is **convergent for $\gamma \in (2, 3]$** ($\nu < 1/2$ for all $x > 0$; $\nu = 1/2$ for $x > 1$), and is a **divergent asymptotic expansion as $x \to \infty$ for $\gamma \in (3, 4)$** ($\nu \in (1/2, 1)$). (At $\gamma = 3.5, x = 5.0$, odd-index terms reach a minimum near $m = 39$ at $\sim 10^{-7.6}$ before diverging; `verify_urban_gravity.py` truncates at `n_terms = 35`, safely before growth, yielding $\sim 5.6\times 10^{-7}$ accuracy at $x = 5$.) Keeping $m = 1$ and using Euler's reflection identity $\Gamma(\nu)\Gamma(1 - \nu) = \pi/\sin(\pi\nu)$ yields the exact far-field tail for $r \gg L(t)$:
   $$\rho(r, M) \sim \frac{\gamma - 2}{2\pi}\, a^{\gamma - 2}\, M \ln(M/M_0)\, r^{-\gamma}.$$
   Thus the **far-field radial density slope** is $-\gamma_{\text{(ii)}}$ identically. Note also the slow crossover: at $\gamma = 2.5$ ($\nu = 1/4$), $L(t) \propto (\ln M)^2$ is large, so inside $r \lesssim 200a$ the local effective density slope is significantly flatter ($1.6$–$2.1$) than $2.5$.
3. **Exact allometric inversion:** Defining the urbanized extent by a fixed density threshold $\rho(r_*, M) = \rho_*$ (in the tail $r_* \gg L(t), a$) gives $r_*(M) \sim \big[\frac{\gamma-2}{2\pi \rho_*} a^{\gamma-2} M \ln(M/M_0)\big]^{1/\gamma}$ and footprint area $A(M) = \pi r_*(M)^2 \sim (M \ln(M/M_0))^{2/\gamma}$. Differentiating $\ln A$ with respect to $\ln M$ yields:
   $$\beta_A^{\text{eff}}(M) = \frac{2}{\gamma_{\text{(ii)}}}\left(1 + \frac{1}{\ln(M/M_0)}\right) \quad \Longleftrightarrow \quad \boxed{\gamma_{\text{(ii)}}^{\text{PA}} = \frac{2}{\beta_A^{\text{eff}}(M)}\left(1 + \frac{1}{\ln(M/M_0)}\right) \xrightarrow{M \to \infty} \frac{2}{\beta_A}.}$$

#### Numerical Verification of Theorem 2

- **Exact Hankel vs. closed-form Poisson series ($\gamma = 3$):** across $t \in \{4, 8, 12\}$ and $r \in \{20, 50, 100\}$, relative error is $1.35\times 10^{-13}$ to $1.08\times 10^{-12}$.
- **Quadrature cutoff convergence ($\gamma = 2.5, t = 12, r = 100$):** `kmax = 5, 10, 20, 40, 80` gives relative diff vs. `kmax = 80` of $5.79\times 10^{-6}$, $2.69\times 10^{-8}$, $7.64\times 10^{-12}$, $0.00$, $0.00$.
- **Stable2D series vs. full Bessel Hankel ($\gamma = 2.5, t = 12$):** relative difference $1.19\times 10^{-3}$ at $r = 100$ and $1.17\times 10^{-4}$ at $r = 400$. At $\gamma = 3.0$, relative error vs. exact Poisson series drops $5.31\times 10^{-3} \to 1.37\times 10^{-3} \to 5.55\times 10^{-5} \to 5.55\times 10^{-7}$ from $r = 100$ to $10{,}000$.
- **Radial tail convergence ($t = 12$):** Note that the $\gamma = 2.50$ and $3.50$ rows evaluate the **asymptotic 2D isotropic stable limit** $L(t)^{-2} f_\nu(r/L(t))$ (not the finite-$a$ full Bessel Hankel solution; at $\gamma = 3.50, t = 12$, finite-$a$ vs. stable-limit differs by $40.7\%$ at $r = 20$, $1.59\%$ at $r = 100$, and $0.06\%$ at $r = 500$), while $\gamma = 3.00$ evaluates the exact finite-$a$ Poisson-Cauchy series.

| $\gamma$ | $r$ sequence: $\rho_{\text{norm}} / [t P(r)]$ | Local slope $-d\ln\rho/d\ln r$ |
|---:|---|---|
| 2.50 | $r=50, 200, 10^3, 5\cdot 10^3, 2\cdot 10^4, 10^5$: $0.178 \to 0.435 \to 0.698 \to 0.854 \to 0.925 \to 0.966$ | $1.598 \to 2.063 \to 2.314 \to 2.420 \to 2.461 \to 2.483$ |
| 3.00 | $r=20, 100, 500, 2\cdot 10^3, 10^4$: $0.600 \to 0.974 \to 0.999 \to 0.99993 \to 0.999997$ | $2.191 \to 2.948 \to 2.998 \to 2.9999 \to 2.99999$ |
| 3.50 | $r=20, 100, 500, 2\cdot 10^3, 10^4$: $1.775 \to 1.073 \to 1.006 \to 1.0008 \to 1.00007$ | $3.672 \to 3.605 \to 3.509 \to 3.501 \to 3.5001$ |

- **Exact allometric inversion ($\rho_* = 10^{-5}$, exact solver throughout, $t = \ln(M/M_0) = 8, 12, 16, 20$; $t = 20$ exceeds typical city $\ln M \approx 16.3$):**

| $\gamma_{\text{true}}$ | $t=8$: $\beta_A^{\text{eff}} / \hat{\gamma}_{\text{PA}}$ | $t=12$: $\beta_A^{\text{eff}} / \hat{\gamma}_{\text{PA}}$ | $t=16$: $\beta_A^{\text{eff}} / \hat{\gamma}_{\text{PA}}$ | $t=20$: $\beta_A^{\text{eff}} / \hat{\gamma}_{\text{PA}}$ (rel. err.) |
|---:|---|---|---|---|
| 2.30 | 0.9950 / 2.261 | 0.9782 / 2.215 | 0.9583 / 2.217 | 0.9402 / 2.234 (2.89%) |
| 2.50 | 0.9144 / 2.461 | 0.8781 / 2.467 | 0.8571 / 2.479 | 0.8440 / 2.488 (0.47%) |
| 2.75 | 0.8219 / 2.738 | 0.7898 / 2.743 | 0.7736 / 2.747 | 0.7640 / 2.749 (0.04%) |
| 3.00 | 0.7501 / 2.9995 | 0.7222 / 2.9999 | 0.7083 / 3.0000 | 0.7000 / 3.0000 (0.0003%) |
| 3.50 | 0.6412 / 3.509 | 0.6187 / 3.502 | 0.6071 / 3.5005 | 0.6000 / 3.5001 (0.003%) |

- **Stochastic branching random walk check ($\gamma = 2.5, M = 4096$, 200 trials):** Sequential preferential attachment embeds a random recursive tree (exact mean depth $H_M - 1 = 7.8951$, variance $7.2504$, compared against Poisson $t = \ln M = 8.3178$). Using true across-trial standard errors (essential because particles within one tree are strongly correlated: true relative SE is $3.7\%$–$7.0\%$, vs. naive Poisson $0.5\%$–$0.7\%$!), the simulated mean density agrees with the exact RRT depth-generating Hankel density across $r \in [10.7, 214.3]$ (`mc/rrt` $= 0.904$–$1.090$, $z \in [-2.85, +1.17]$; and an independent uncorrelated i.i.d.-depth check confirms the exact RRT density to $0.966$–$1.017$ with $\text{SE} \approx 0.011$).

### 3.2 Empirical Comparison of $\gamma_{\text{(ii)}}^{\text{PA}}$ (No Kernel Fit)

Using urbanized-area allometry exponents $\beta_A$ from Bettencourt & Lobo (2015, Table 1) (and noting Fluschnik et al. 2014 find global land-cover cluster allometry $\delta \approx 0.85$–$0.93$, giving the same bracket):

| Region | $\beta_A$ [95% CI] | $M_{\text{ref}}$ | $\gamma_{\text{(ii)}}^{\text{PA}}$ asymp. $2/\beta_A$ [CI] | Log-corr. ($M_0=1$) | Log-corr. ($M_0=100$) |
|---|---:|---:|---|---:|---:|
| **France (15 FUAs)** | 0.85 [0.75, 0.95] | $2.4\times 10^6$ | **2.35 [2.11, 2.67]** | **2.51** | **2.59** |
| **Paris scale ref.** | 0.85 [0.75, 0.95] | $1.15\times 10^7$ | **2.35 [2.11, 2.67]** | **2.50** | **2.56** |
| UK (15 FUAs) | 0.90 [0.85, 0.95] | $2.4\times 10^6$ | 2.22 [2.11, 2.35] | 2.37 | 2.44 |
| Italy (11 FUAs) | 0.86 [0.68, 1.04] | $1.5\times 10^6$ | 2.33 [1.92, 2.94] | 2.49 | 2.57 |
| Germany (24 FUAs) | 0.95 [0.84, 1.06] | $1.5\times 10^6$ | 2.11 [1.89, 2.38] | 2.25 | 2.32 |
| Europe pooled (102) | 0.93 [0.88, 0.98] | $1.5\times 10^6$ | 2.15 [2.04, 2.27] | 2.30 | 2.37 |

*(For France, the log-corrected estimate $2.50$–$2.59$ closely matches Rybski et al. 2013's fitted $\gamma_{\text{Paris}} \approx 2.5$. Caveat: Spain's small 8-city estimate $\beta_A = 1.09\,[0.86, 1.32]$ has point value $> 1$, which would push $2/\beta_A < 2$ into the non-local regime; also $M_0$ is a seed-population scale, shifting the log correction by $\approx 3\%$ between $M_0 = 1$ and $100$.)*

### 3.3 Direct Check of the *Binary* Rybski et al. (2013) Model (Honest Scope Test!)

We simulated Rybski et al. (2013, Eq. 1) directly via exact zero-padded 2D FFT convolution for $N \in \{65, 129, 257, 513\}$ ($N = 513$ is one size beyond $257$), with stopping target $p = 0.05$ (actual final $p_{\text{occ}}$ overshoots in a single iteration to $0.150, 0.089, 0.250, 0.160$ at $\gamma = 1.50$, $0.065, 0.085, 0.064, 0.057$ at $\gamma = 2.50$, and $0.063, 0.063, 0.057, 0.052$ at $\gamma = 3.50$):

| $\gamma$ | $N=65$: $Z$ / $r_{q90}/L$ / $F_{\text{out}}$ / tail / $\beta_A^{\text{core}}$ | $N=129$: $Z$ / $r_{q90}/L$ / $F_{\text{out}}$ / tail / $\beta_A^{\text{core}}$ | $N=257$: $Z$ / $r_{q90}/L$ / $F_{\text{out}}$ / tail / $\beta_A^{\text{core}}$ | $N=513$: $Z$ / $r_{q90}/L$ / $F_{\text{out}}$ / tail / $\beta_A^{\text{core}}$ |
|---:|---|---|---|---|
| 1.50 | 96.7 / 1.038 / 0.599 / 1.12 / — | 140.6 / 1.028 / 0.613 / 0.76 / — | 202.8 / 1.083 / 0.691 / — / — | 290.9 / 1.069 / 0.689 / 0.59 / — |
| 2.50 | 13.8 / 0.750 / 0.234 / 2.79 / — | 14.2 / 0.787 / 0.258 / 2.65 / 1.17 | 14.5 / 0.855 / 0.299 / 2.06 / 1.03 | 14.7 / 0.773 / 0.308 / 2.23 / 1.12 |
| 3.50 | 7.00 / 0.435 / 0.041 / 4.70 / 1.02 | 7.01 / 0.470 / 0.075 / 4.25 / 1.21 | 7.01 / 0.391 / 0.073 / 3.60 / 1.17 | 7.01 / 0.604 / 0.116 / 2.79 / 1.10 |

- **Regime transition verified:** At $\gamma = 1.50 < 2$, $Z$ grows with $N$, $F_{\text{out}} \approx 0.60$–$0.69$, and $r_{q90}/L > 1$ (delocalized across the entire domain; corners lie at $\sqrt{2} L$). At $\gamma = 2.50$ and $3.50$, $Z$ converges and a compact core forms ($r_{\text{core}} = 40$ and $52$ at $N = 513$).
- **Outer tail vs. $\gamma$:** At $N = 513, \gamma = 2.5$, the sparse outer urban-fraction profile decays with slope $2.23$ (slightly below $2.5$ because satellite clusters add secondary potential).
- **Crucial failure of $\beta_A = 2/\gamma$ in the binary model:** Because $w_k \in \{0, 1\}$ saturates at $1$, the core area scales linearly with core mass ($\beta_A^{\text{core}} \in [1.03, 1.17]$ for $\gamma = 2.50$, and $[1.02, 1.21]$ across all fitted runs at $\gamma = 2.50, 3.50$), **not** as $2/\gamma = 0.80$. Therefore Theorem 2 applies strictly to unbounded-density urban growth (where existing cells densify vertically/infill), **not** to the binary saturated model fitted to Paris—even though real cities obey $\beta_A < 1$ precisely because they are *not* binary.
- **MLE pipeline check:** Maximizing Rybski et al. (2013, Eq. 5) Bernoulli log-likelihood $Q(\gamma)$ on a synthetic transition generated at $\gamma_{\text{true}} = 2.5$ ($N = 129$, $1{,}568$ new urban cells, $12{,}563$ remaining vacant) uniquely recovers $\hat{\gamma}_{\text{MLE}} = 2.5$ ($Q = -3813.99$, vs. $-3825.07$ at $2.4$ and $-3815.68$ at $2.6$).

### 3.4 Two Alternative Mechanistic Bridges for $\gamma_{\text{(ii)}}$ (With Explicit Extra Assumptions)

1. **Mobility + intervening-land screening:** If a relocating household chooses a target distance with intrinsic propensity $K_{\text{mob}}(r) \propto r^{-\gamma_0}$ *and* must pass closer already-urbanized sites of count $N_u(r) \propto r^{D_u}$ (Stouffer screening factor $1/N_u(r)$), the combined conversion kernel has exponent $\gamma_{\text{(ii)}}^{\text{comp}} = \gamma_0 + D_u$. Using Boucherie et al. (2025) values (zero kernel fit): global $\gamma_0 \approx 1$, all-Denmark address $D_2 = 1.67 \implies 2.67$; intra-city $\gamma_0 = 0.60 \pm 0.20$, 30-largest-cities building $D_2 = 1.69 \pm 0.04 \implies 2.29 \pm 0.20$ (address $D_2 = 1.67 \pm 0.05 \implies 2.27 \pm 0.21$). *(Assumption: multiplicative independence of intrinsic move decay and intervening-land screening.)*
2. **Alonso–Muth–Mills Cobb–Douglas bid-rent + logit conversion:** With Cobb–Douglas housing share $\alpha_H$ and effective net wage $w(r) = w_0 r^{-\tau}$, spatial indifference yields bid-rent $R(r) \propto w(r)^{1/\alpha_H} \propto r^{-\tau/\alpha_H}$. Under logit/Pareto land-conversion elasticity $\varepsilon_H$ (for rare conversion $q_j \ll 1$, as in Paris 2000–2006), $q(r) \propto R(r)^{\varepsilon_H} \propto r^{-\varepsilon_H \tau / \alpha_H}$. If residential mobility responds to $\ln w(r)$ with logit scale $\mu_{\text{mob}}$, then $\gamma_{\text{(i)}} = \mu_{\text{mob}}\tau$, giving
   $$\gamma_{\text{(ii)}}^{\text{AMM}} = \frac{\varepsilon_H}{\alpha_H \mu_{\text{mob}}}\,\gamma_{\text{(i)}}.$$
   When $\varepsilon_H \approx \mu_{\text{mob}}$ and $\alpha_H \approx 1/3$, land-conversion deterrence is $\sim 3\times$ stronger than mobility deterrence: $\gamma_{\text{(i)}} \in [0.80, 0.98]$ yields $\gamma_{\text{(ii)}}^{\text{AMM}} \in [2.40, 2.94]$ (sensitivity across $\alpha_H \in [0.25, 0.35]$ and $\varepsilon_H/\mu_{\text{mob}} \in [0.7, 1.0]$ is tabulated in `results_data.json`, spanning $1.68$–$3.92$ for $\gamma_{\text{(i)}} \in [0.60, 0.98]$). *(Assumptions: monocentric equilibrium, log travel-cost utility, and $\varepsilon_H/\mu_{\text{mob}}$ treated as an independent economic ratio.)*

---

## 4. Deriving $\gamma_{\text{(iii)}}$ from Contact-Consistent Choice Rules

### 4.1 Baseline Failure of Person-Rank and Radiation (Verified Numerically)

On a 2D Soneira–Peebles fractal ($D_p = 1.5$, $\eta = 2$, $\lambda = 2^{1/1.5}$, $R_0 = N^{1/D_p}$, 24 realizations per size, $N = 128 \to 4096$; $N = 4096$ is one size beyond $2048$):

| $N$ | $\langle k \rangle_{\text{rank}}$ (slope of $Y$) | $\langle k \rangle_{\text{rad}}$ (slope of $Y$) | $\langle k \rangle_{\gamma=1.2}$ (slope of $Y$) |
|---:|---|---|---|
| 128 | 5.425 (—) | 0.4922 (—) | 9.286 (—) |
| 256 | 6.120 (1.1739) | 0.4961 (1.0113) | 10.891 (1.2300) |
| 512 | 6.815 (1.1550) | 0.4981 (1.0056) | 13.599 (1.3203) |
| 1024 | 7.508 (1.1398) | 0.4990 (1.0028) | 17.526 (1.3660) |
| 2048 | 8.202 (1.1274) | 0.4995 (1.0014) | 20.785 (1.2460) |
| 4096 | 8.895 (1.1171) | 0.4998 (1.0007) | 24.800 (1.2548) |

Person-rank grows by $+0.694 \approx \ln 2 = 0.693$ per doubling ($Y \sim N \ln N$, slope drifting steadily down toward $1$); radiation converges to $\sum_{r=1}^\infty \frac{1}{(1+r)(2+r)} = \frac{1}{2}$ ($Y \sim N$, slope $1.0007$); the long-range kernel $\gamma = 1.2 < D_p = 1.5$ exhibits persistent superlinearity toward $2 - 1.2/1.5 = 1.20$ (shifted slightly upward at finite $N$ by the negative short-range offset $-c_2$ in $k(N) = c_1 N^{0.2} - c_2$ and Soneira–Peebles cluster variance).

### 4.2 Theorem 3a: Co-visitation Under the 2D Universal Visitation Law (Schläpfer et al. 2021)

In Schläpfer et al. (2021), the spectral visitor flow per unit origin area and unit frequency to destination $\mathbf{x}$ is $q_{\mathbf{x}}(r, f) = k_{\mathbf{x}}/(rf)^2$, so daily trips scale as $V_{\mathbf{x}',\mathbf{x}}/A_{\mathbf{x}'} = k_{\mathbf{x}} r^{-2} \ln(f_{\max}/f_{\min})$. Two individuals at $\mathbf{x}_i, \mathbf{x}_j$ separated by $r = |\mathbf{x}_i - \mathbf{x}_j|$ meet at a *third* venue $\mathbf{z}$ with probability proportional to the 2D convolution
$$I(r) = \int_{B(0, R_{\max}) \setminus (B(0, r_\varepsilon) \cup B(r\hat{\mathbf{e}}_1, r_\varepsilon))} |\mathbf{z}|^{-2}\,|\mathbf{z} - r\hat{\mathbf{e}}_1|^{-2}\, d^2 z \sim \frac{4\pi}{r^2}\ln\!\left(\frac{r}{r_\varepsilon}\right) \qquad (r_\varepsilon \ll r \ll R_{\max}).$$
*Verification (exact polar angular integral):* at $r = 10, 20, 40, 80, 160, 320$ ($r_\varepsilon = 1, R_{\max} = 1000$), $I_{\text{exact}} / [(4\pi/r^2)\ln r] = 0.9978, 0.9995, 0.9998, 0.9996, 0.9987, 0.9953$.

Integrating against uniform 2D density ($\rho = \text{const}$, $M \propto N$, $R_{\max} \sim N^{1/2}$) gives:
$$Y_{\text{co-vis}}(N) \sim N \left[\ln\!\left(\frac{R_{\max}}{r_\varepsilon}\right)\right]^2 \propto N \left[\ln\!\left(\frac{N}{N_0}\right)\right]^2, \qquad \beta_{\text{eff}}(N) = 1 + \frac{2}{\ln(N/N_0)}.$$
For $N/N_0 \in [10^5, 10^7]$, $\beta_{\text{eff}} \in [1.124, 1.174]$ ($1.145$ at $10^6$), numerically indistinguishable from typical empirical superlinearity on finite urban catalogs, **though strictly logarithmic** ($\beta_{\text{eff}} \to 1$ as $N \to \infty$). *(Normalization caveats: keeping $k_x$ fixed means per-capita trip rate grows as $\ln(R_{\max}/r_\varepsilon)$; enforcing a strictly constant per-capita trip budget cancels $[\ln(N/N_0)]^2$ and reduces output to $Y \propto N$. More generally, if every person's visits satisfy $\sum_z p_i(z) = 1$ and venue load $\Lambda(z) = \sum_i p_i(z)$ is uniform across $M = N$ venues, then $\sum_z \Lambda(z)^2 = N$ identically for **any** distance kernel.)*

### 4.3 Theorem 3b: Generalized Fractal-Street Visitation Law (True Power-Law Superlinearity)

Replace the Euclidean perimeter $2\pi r$ in Schläpfer et al.'s radial flux conservation (arXiv:2002.06070, Eq. 2) by the accessible street-network boundary measure $\mu_{\text{infra}}(\partial B(x, r)) = c r^{D_{\text{infra}} - 1}$, while retaining $rf$-collapse $q_x(r, f) = F_x(rf)$:
$$\int_{f_{\min}}^{f_{\max}} F_x(rf)\, df = \frac{1}{r} \int_{r f_{\min}}^{r f_{\max}} F_x(u)\, du \propto r^{-D_{\text{infra}}}.$$
For $F_x(u) \propto u^{-\eta}$ with $\eta > 1$ (dominated by the lower limit $u = r f_{\min}$), this uniquely forces
$$\eta = D_{\text{infra}}, \qquad q_x(r, f) \propto (rf)^{-D_{\text{infra}}}, \qquad \gamma_{\text{(iii)}} = D_{\text{infra}}.$$
(Note $Q_{\text{tot}}(R) = \int_{r_\varepsilon}^R c r^{D_{\text{infra}}-1} r^{-D_{\text{infra}}} dr \propto \ln(R/r_\varepsilon)$ remains logarithmic, consistent with Schläpfer et al. Fig. 3b!) Thus $\eta = D_{\text{infra}}$ connects the generalized visitation law directly to **Ribeiro's isotropic pairwise interaction kernel** $K(r) \propto r^{-\gamma_{\text{(iii)}}}$ with $\gamma_{\text{(iii)}} = D_{\text{infra}} < D_p$, which gives $\beta_{\text{super}} = 2 - D_{\text{infra}}/D_p$.

**Separate stacked-venue co-visitation check:** Now embed a 3D vertical city ($N \sim R^{D_p}$ with $D_p > D_{\text{infra}}$, $M \sim R^{D_{\text{infra}}} \sim N^{D_{\text{infra}}/D_p}$ street-level destinations, and $C_{\text{infra}} = N/M \sim N^{1 - D_{\text{infra}}/D_p}$ residents per street cell, matching Molinero & Thurner 2021). Under a fixed daily trip budget (normalizing per-person flux by $\ln(R/r_\varepsilon)$), total incoming visits per street venue scale as $V_x \propto C_{\text{infra}}$, so total pairwise co-visitation encounters scale as:
$$Y(N) = \sum_{x=1}^M V_x^2 \sim M\, C_{\text{infra}}^2 \sim N^{2 - D_{\text{infra}}/D_p}, \qquad \beta_{\text{super}} = 2 - \frac{D_{\text{infra}}}{D_p}, \qquad \beta_{\text{sub}} = \frac{D_{\text{infra}}}{D_p}.$$
*(Precision caveat: under a budget-normalized, translation-invariant kernel over $M$ uniform street venues, $Y = M C_{\text{infra}}^2$ holds for **any** kernel exponent $\eta$—it is driven by venue-count dimension $M \sim R^{D_{\text{infra}}}$ and vertical stacking $N/M$, not by the value of $\eta$ itself. Changing $D_{\text{infra}}$ from $2$ to $1.84$ changes $\beta_{\text{super}}$ from $1.065$ to $1.140$ via $M$, not via $\eta$.)*
- **Empirical check (zero kernel fit):** For large UK cities (Molinero & Thurner 2021), $D_p = 2.14$ (3D box-counting dimension) and $D_{\text{infra}}/D_p = 0.86 \implies \gamma_{\text{(iii)}} = D_{\text{infra}} = 1.84 < 2.14$ and $\beta_{\text{super}} = 1.140$ (measured GDP: $1.12\,[1.00, 1.25]$; France $d_i/d_p = 0.79 \implies \beta_{\text{super}} = 1.21$, vs. GDP $1.20\,[1.15, 1.26]$; Germany $0.81 \implies 1.19$, vs. $1.17\,[1.06, 1.28]$; Italy $0.81 \implies 1.19$, vs. $1.08\,[0.82, 1.35]$; Spain $0.82 \implies 1.18$, vs. $1.13\,[0.97, 1.30]$). By contrast, $D_{\text{infra}} = 2$ on $D_p = 2.14$ yields only $\beta_{\text{super}} = 2 - 2/2.14 = 1.065$.
- **Falsifiable prediction:** $\eta$ in Schläpfer et al.'s visitation law should track $D_{\text{infra}}$ (slightly below $2$ in more fractal cities). *(Caveat: if trip rates are *not* budget-normalized and instead grow as $\ln R$, an extra $(\ln N)^2$ factor lifts the local slope at $N = 10^6$ from $1.166$ to $1.292$, tabulated in `results_data.json`.)*
- **Numerical check ($D_{\text{infra}} = 1.84, D_p = 2.14$, $N = 10^4 \to 3\times 10^7$):** exact pair-integral local slope converges monotonically toward $1.1402$: $1.1882 \to 1.1790 \to 1.1719 \to 1.1663 \to 1.1618 \to 1.1582 \to 1.1552$.

### 4.4 Theorem 3c: Maximum-Entropy Logarithmic Travel-Budget Rule

Maximizing Shannon entropy $S = -\sum_j p_{ij} \ln p_{ij}$ subject to $\sum_j p_{ij} = 1$ and fixed mean log-distance $\langle \ln(r/r_1) \rangle = \ln(r_g/r_1)$ on a fractal $N(r) = N_0 r^{D_p}$ ($r_1 \le r \le R_{\max}$) yields $p_{ij} \propto r_{ij}^{-\gamma_{\text{(iii)}}}$ where, letting $L = \ln(R_{\max}/r_1)$, $\chi = \ln(r_g/r_1)/L$, and $x = (D_p - \gamma_{\text{(iii)}})L$:
$$\mathcal{L}(x) \equiv \frac{1}{1 - e^{-x}} - \frac{1}{x} = \chi.$$
For $x \gg 1$ (which requires **both** $R_{\max}/r_g \gg 1$ and $r_g \gg \sqrt{r_1 R_{\max}}$, i.e. $\chi > 1/2$), this gives kernel-fit-free formulas in terms of $r_g/R_{\max}$ or arithmetic mean fraction $\phi = \langle r \rangle / R_{\max}$:
$$\gamma_{\text{(iii)}} \simeq D_p - \frac{1}{|\ln(r_g/R_{\max})|} \simeq D_p - \frac{\phi}{1 - \phi}, \qquad \beta_{\text{super}} \simeq 1 + \frac{\phi}{D_p(1 - \phi)}.$$

| $r_g$ ($R=30$ km, $r_1=10$ m, $D_p=2$) | $\chi$ | $\gamma_{\text{exact}}$ | $\gamma_{\text{asymp}}$ | $\beta_{\text{super}}^{\text{exact}}$ | $\phi = \langle r \rangle/R$ | Conv. as $R/r_1 = 10^3, 10^4, 10^5, 10^6$ |
|---:|---:|---:|---:|---:|---:|---|
| 1.0 km | 0.575 | 1.886 | 1.706 | 1.057 | 0.171 | $1.987 \to 1.822 \to 1.761 \to 1.734$ |
| 2.0 km | 0.662 | 1.741 | 1.631 | 1.130 | 0.236 | $1.807 \to 1.699 \to 1.660 \to 1.644$ |
| 3.0 km | 0.712 | 1.640 | 1.566 | 1.180 | 0.280 | $1.689 \to 1.610 \to 1.583 \to 1.573$ |
| 5.0 km | 0.776 | 1.478 | 1.442 | 1.261 | 0.348 | $1.507 \to 1.461 \to 1.448 \to 1.444$ |

**Constant-$r_g$ collapse test ($r_g = 3$ km, $r_1 = 10$ m, $D_p = 2$):** as $R$ grows through $20, 50, 200, 1000, 10{,}000$ km, $\chi$ drops $0.750 \to 0.670 \to 0.576 \to 0.495 \to 0.413$ and $\gamma_{\text{exact}}$ crosses $D_p = 2$ at $R = r_g^2/r_1 = 900$ km ($1.526 \to 1.742 \to 1.907 \to 2.005 \to 2.077$), destroying superlinearity. Thus, under a fixed time budget $T_b$, sustained power-law superlinearity requires rising effective speed $u(N) \propto R_{\max}$ (or Bettencourt's income-funded travel cost $c \sim y$). *(Normalization caveat: because MaxEnt normalizes $\sum_j p_{ij} = 1$, plugging $\gamma_{\text{(iii)}}$ into Ribeiro's formula $\beta_{\text{super}} = 2 - \gamma_{\text{(iii)}}/D_p$ requires interpreting $r_{ij}^{-\gamma_{\text{(iii)}}}$ as an unnormalized interaction propensity—i.e., degree grows with $N$—rather than a fixed-budget probability distribution, which would give $Y = N$.)*

---

## 5. Reconciling Setting (i) Mobility Exponents ($\gamma_{\text{(i)}} \in [0.5, 3]$)

Setting (i) spans $0.5$ to $3$ because it aggregates distinct mechanisms and OD scales:
1. **Radiation-on-landscape (Hong et al. 2019, Eqs. 18, 20, 22):** On a fractal of dimension $d_f$ with site-population tail $P(m) \sim m^{-\beta_{\text{pop}}}$, $\alpha = d_f/(\beta_{\text{pop}} - 1)$ ($\beta_{\text{pop}} < 2$) or $d_f$ ($\beta_{\text{pop}} > 2$), yielding $\gamma = 2\alpha$ ($m_i, m_j \ll s_{ij}$), $\gamma = \alpha$ ($m_i \ll s_{ij} \ll m_j$), and $\gamma = 0$ ($m_i \gg s_{ij}$). For $d_f = 1.5, \beta_{\text{pop}} = 3$: $\gamma \in \{0, 1.5, 3.0\}$.
2. **Traffic-volume heterogeneity (Kwon et al. 2023):** Across 12 US MSAs (LODES 1 km commuting), Chicago shows $\gamma_s \approx 0.53$ overall, $\gamma_{1,1} \approx 0.10$ between peripheral cells, and $\gamma_{10,10} \approx 0.94$ between core cells.
3. **Intrinsic pair-normalized kernel and piecewise-to-global aggregation (Boucherie et al. 2025):** Global moves give $\pi(r) \propto r^{-0.98}$, whereas individual Danish towns follow a piecewise law ($\beta_{\text{loc}} = 0.60 \pm 0.20$ for $r \le R_c$, $\alpha_{\text{loc}} = 2.0 \pm 0.21$ for $r > R_c$). Re-integrating SI §3.5 Eqs. (158)–(160) with $g(R_c) \propto R_c^{-\tau_R}$ on $R_c \in [100, 20{,}000]$ m reveals an exact asymptotic scaling law for the intermediate regime ($R_{\min} \ll r \ll R_{\max}$) with self-consistent $p(r) \propto r$:
   $$\gamma_{\text{global}}^{\text{mid}} = \operatorname{clamp}(\sigma, \beta_{\text{loc}}, \alpha_{\text{loc}}), \qquad \sigma = \tau_R - p_{\text{wt}} + 1,$$
   where $p_{\text{wt}} = 2$ for address weighting ($R_c^2 g(R_c)$) and $p_{\text{wt}} = 4$ for pair weighting ($R_c^4 g(R_c)$). Thus $\gamma_{\text{global}}^{\text{mid}} = 1$ requires $\tau_R = 2$ (address-weighted) or $\tau_R = 4$ (pair-weighted); at Boucherie et al.'s Fig. 3f.iv theoretical patch-radius tail $\tau_R = 4 - 0.67 = 3.33$, address weighting gives finite-window slope $1.87$ (far $2.00$), while pair weighting gives finite-window slope $0.94$ (asymptotically $\beta_{\text{loc}} = 0.60$). (Note also that Boucherie et al.'s Extended Data Table 1 reports an empirical MLE city-radius power-law exponent of $3.05$ with $\text{KS} = 0.58, p = 0.11, n = 1367, x_{\min} = 2878\text{ m}$, and SI Eq. 162 swaps the integration limits relative to Eq. 161 while retaining $1/R_c^2$.) Imposing $p(r) \propto r^{2/3}$ externally (Eq. 160) with address weighting gives $0.98$ at $\tau_R = 2.0$ and $1.54$ at $\tau_R = 3.33$. (In `results_data.json`, trapezoidal quadrature across the $r = R_c$ cusp produces a harmless $0.003$ difference vs. adaptive `quad` at $p_{\text{wt}} = 2, \tau_R = 2.50$: $1.533$ vs. $1.536$.) (In addition, as Boucherie et al. SI §3.1.2 Eq. 153 notes, $\pi(r) = 1/r$ agrees with the radiation rule $\Phi(r)^{-2}$ only if $\Phi(r) \propto r^{1/2}$, i.e., $D_2 = 1/2$, ruled out by $D_2 \approx 1.67$.)

---

## 6. Master Synthesis: One Structure, Three Different Exponents

| Setting | Formula (no kernel fit) | Non-fitted inputs | Predicted $\gamma$ (or $\beta$) | Empirical / fitted value | Status |
|---|---|---|---|---|---|
| **(i) Mobility** (address, global) | Weber–Fechner log-cost logit (Boucherie 2025) | $\mu\alpha_c = 1$ | $\gamma \approx 1$ (piecewise $0.6, 2.0$) | $s = 0.98$; $0.60\pm 0.20, 2.0\pm 0.21$ | Matches scale-aggregated law |
| **(i) Mobility** (radiation-on-landscape) | $\{0, \alpha, 2\alpha\}$, $\alpha = D_p/\max(1,\beta_{\text{pop}}-1)$ | $D_p=1.5, \beta_{\text{pop}}=3$ | $0, 1.5, 3.0$ | Fitted mobility $\in [0.5, 3]$ | Matches OD regime spread |
| **(i) Mobility** (visitation flux) | Schläpfer Eq. (2) / fractal-street Thm 3b | $D_{\text{infra}} = 1.84$–$2.0$ | $\gamma_A = 1.84$–$2.0$ | $\eta \approx 2$ (Schläpfer 2021) | Matches; predicts $\eta = D_{\text{infra}}$ |
| **(ii) Expansion** (PA continuous) | $\frac{2}{\beta_A}(1 + 1/\ln(M/M_0))$ (Thm 2) | France $\beta_A = 0.85$ | **2.35** asymp.; **2.50–2.59** log-corr. | Paris $\gamma_{\text{Paris}} \approx \mathbf{2.5}$ | Exact for unbounded PA; **fails** for binary cap |
| **(ii) Expansion** (screening) | $\gamma_0 + D_2$ (Sec. 3.4) | $\gamma_0 = 1$ (or $0.60$), $D_2 = 1.67$ ($1.69$) | **2.67** (or **2.29 $\pm$ 0.20**) | Paris $\approx \mathbf{2.5}$ | Conditional on independence |
| **(ii) Expansion** (AMM-logit) | $\frac{\varepsilon_H}{\alpha_H \mu_{\text{mob}}}\gamma_{\text{(i)}}$ (Sec. 3.4) | $\alpha_H \approx 1/3$, $\varepsilon_H/\mu_{\text{mob}} \approx 1$ | **2.40–2.94** | Paris $\approx \mathbf{2.5}$ | Conditional on $\varepsilon_H/\mu_{\text{mob}}$ |
| **(iii) Interaction** (person-rank / rad.) | $D_p$ / $2D_p$ | $D_p = 2.0$ | $2.0$ / $4.0$ ($\beta \to 1$) | $\beta_{\text{GDP}} = 1.12$–$1.20$ | **Ruled out** for power-law $\beta > 1$ |
| **(iii) Interaction** (2D Schläpfer co-vis) | $\gamma = 2$, $Y \sim N[\ln(N/N_0)]^2$ (Thm 3a) | $N/N_0 = 10^6$ (fixed $k_x$) | $\beta_{\text{eff}} = \mathbf{1.145}$ | $\beta_{\text{GDP}} = 1.12$–$1.20$ | Mimics power law; $\to 1$ as $N\to\infty$ (or fixed budget) |
| **(iii) Interaction** (fractal-street Schläpfer) | $\eta = \gamma = D_{\text{infra}}$, $\beta = 2 - D_{\text{infra}}/D_p$ (Thm 3b) | UK $D_p=2.14, D_{\text{infra}}=1.84$ | $\gamma = \mathbf{1.84}$, $\beta = \mathbf{1.140}$ | UK $\beta_{\text{GDP}} = 1.12\,[1.00, 1.25]$ | Ribeiro link via $\gamma$; $MC_{\text{infra}}^2$ indep. of $\eta$ |
| **(iii) Interaction** (MaxEnt log-cost) | $D_p - \phi/(1-\phi)$ (Thm 3c) | $D_p=2, r_g=2\text{ km}, R=30\text{ km}$ | $\gamma = \mathbf{1.741}$, $\beta = \mathbf{1.130}$ | EU $\beta_{\text{GDP}} = 1.17\,[1.11, 1.22]$ | Needs $r_g/R=\text{const}$ & unnorm. propensity |

**Answer to the unification question:** One *identical* exponent $\gamma$ cannot yield (i)–(iii) (Theorem 1). Instead, one *shared* urban geometry $(D_p, D_{\text{infra}}, D_2, \beta_A)$ and travel/utility structure generates **different** effective exponents across the three classes via distinct physical operators: (i) pair-normalized utility or intervening-opportunities absorption ($\gamma_{\text{(i)}} \approx 0.5$–$3$), (ii) density-thresholded branching growth, land-screening, or $1/\alpha_H$ bid-rent amplification ($\gamma_{\text{(ii)}} > 2$, $\approx 2.3$–$2.7$), and (iii) flux-conserving co-visitation over fractal street venues or scale-preserving travel budgets ($\gamma_{\text{(iii)}} < D_p$, $\approx 1.6$–$1.9$).

---

## 7. Weakest Step & What Remains Open

- **Weakest step:** Relating Theorem 2's exact formula $\gamma_{\text{(ii)}}^{\text{PA}} = \frac{2}{\beta_A}(1 + 1/\ln(M/M_0))$ directly to Rybski et al. (2013)'s *Paris* fit $\gamma_{\text{Paris}} \approx 2.5$. Rybski et al. fitted a **binary** saturation model ($w_k \in \{0, 1\}$), for which our simulations prove $\beta_A^{\text{core}} \in [1.03, 1.17]$ for $\gamma = 2.50$ ($[1.02, 1.21]$ across all fitted runs at $\gamma = 2.50, 3.50$), not $2/\gamma$, whereas real functional urban areas have $\beta_A < 1$ (France: $0.85$) because population density grows inside urban cells. Thus the numerical match $2.50$–$2.59$ vs. $2.5$ bridges an unbounded-density model to a binary land-cover estimate; testing Theorem 2 directly on non-binary longitudinal population rasters (e.g., GHSL/INSEE grids for Paris) has not yet been done.
- **Still open:**
  1. Direct empirical estimation of $\gamma_{\text{(ii)}}$ on multi-city, multi-decade *population-density* (not binary) rasters to test $\gamma_{\text{(ii)}} = \frac{2}{\beta_A}(1 + 1/\ln(M/M_0))$ across countries with differing $\beta_A$ (e.g., France $0.85$ vs. Germany $0.95$ vs. UK $0.90$), and direct testing of the binary sparse-tail slope $\alpha_u(\gamma)$ on Paris/European land-cover maps.
  2. Measuring city-by-city Schläpfer visitation exponent $\eta$ against independently box-counted $D_{\text{infra}}$ to falsify or confirm Theorem 3b's prediction $\eta = D_{\text{infra}}$.
  3. Determining empirically whether interaction geometric-mean distance $r_g$ scales linearly with city radius $R_{\max}$ (preserving $\gamma_{\text{(iii)}} < D_p$ in Theorem 3c) or sublinearly (reverting toward linearity at megacity scales).
  4. Measuring the exact radial exponent of the binary Rybski (2013) front speed $R_c(i)$ and comparing with the paywalled `Singularity cities` (Li, Rybski & Kropp 2021) population model equations.
  5. Extending Theorem 1 to heterogeneous/multiscale kernels (e.g., Boucherie et al.'s piecewise $\pi_c(r)$ with intra-city $\beta_{\text{loc}} = 0.60 < D_2$ and inter-city $\alpha_{\text{loc}} = 2.0$, which offers a natural way for *one* piecewise kernel to be long-range inside a city while decaying rapidly outside it!).

---

## 8. References (All Opened Except Where Marked)

1. Ribeiro, F. L., & Rybski, D. (2023). *Mathematical models to explain the origin of urban scaling laws.* Physics Reports 1012, 1–39 (PIK preprint opened).
2. Rybski, D., García Cantú Ros, A., & Kropp, J. P. (2013). *Distance weighted city growth.* Phys. Rev. E 87, 042114 (`arXiv:1209.3699v2`, opened).
3. Pan, W., Ghoshal, G., Krumme, C., Cebrian, M., & Pentland, A. (2013). *Urban characteristics attributable to density-driven tie formation.* Nature Communications 4, 1961 (`arXiv:1210.6070`, opened).
4. Fluschnik, T., Kriewald, S., García Cantú Ros, A., Zhou, B., Reusser, D. E., Kropp, J. P., & Rybski, D. (2014). *The size distribution, scaling properties and spatial organization of urban clusters: a global and regional perspective.* (`arXiv:1404.0353v1`, opened).
5. Bettencourt, L. M. A., & Lobo, J. (2015). *Urban Scaling in Europe.* (`arXiv:1510.00902`, opened; Table 1).
6. Rybski, D. (2016). *Relating urban scaling, fundamental allometry, and density scaling.* (`arXiv:1609.01217v1`, opened).
7. Chen, Y., & Huang, L. (2018). *A Scaling Approach to Evaluating the Distance Exponent of the Urban Gravity Model.* Chaos, Solitons & Fractals 109, 303–313 (`arXiv:1511.01171`, opened).
8. Hong, I., Jung, W.-S., & Jo, H.-H. (2019). *Gravity model explained by the radiation model on a population landscape.* PLOS ONE 14(6), e0218028 (`PMC6553773`, opened).
9. Dong, L., O'Keeffe, K., Santi, P., Vazifeh, M., Anklesaria, S., Schläpfer, M., West, G., & Ratti, C. (2020). *The spectral dimension of human mobility.* (`arXiv:2002.06740v1`, opened).
10. Schläpfer, M., Dong, L., O'Keeffe, K., Santi, P., Szell, M., Salat, H., Anklesaria, S., Vazifeh, M., Ratti, C., & West, G. B. (2021). *The universal visitation law of human mobility.* Nature 593, 522–527 (preprint `arXiv:2002.06070v1`, opened).
11. Molinero, C., & Thurner, S. (2021). *How the geometry of cities determines urban scaling laws.* J. R. Soc. Interface 18, 20200705 (`arXiv:1908.07470`, opened).
12. Ribeiro, F. L., Li, Y., Born, S., & Rybski, D. (2023). *Analytical solution for the long- and short-range every-pair-interactions model.* (`arXiv:2307.07783v1`, opened).
13. Kwon, O.-H., Hong, I., Jung, W.-S., & Jo, H.-H. (2023). *Multiple gravity laws for human mobility within cities.* EPJ Data Science (`arXiv:2305.15665v2`, opened).
14. Boucherie, L., Maier, B. F., & Lehmann, S. (2025). *Decoupling geographical constraints from human mobility.* Nature Human Behaviour 9, 2564–2575 (`arXiv:2405.08746v2`, opened).
15. Prieto-Curiel, R. (2025). *The gravity model for social systems.* (`arXiv:2504.01586`, opened).
16. Li, Y., Rybski, D., & Kropp, J. P. (2021). *Singularity cities.* Environment and Planning B 48(1), 43–59 (paywalled; **only** public RePEc abstract and problem-statement summary viewed; no equations quoted).
