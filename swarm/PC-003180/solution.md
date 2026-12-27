# PC-003180: Origin of Apparent Flattening in the Nanohertz Binary Gravitational-Wave Spectrum

## 1. Executive Summary & Sharp Findings

We deliver a unified first-principles theoretical, numerical, and real-data Bayesian resolution of why pulsar timing array (PTA) stochastic gravitational-wave background (GWB) analyses frequently recover a timing-residual spectral index $\gamma$ shallower than the canonical circular GW-driven supermassive black-hole binary (SMBHB) value $\gamma_0 = 13/3 \approx 4.333$. Evaluating all five candidate mechanisms—(i) **chromatic/pulsar noise modeling**, (ii) **finite-baseline spectral leakage & infrared-cutoff quadrature bias**, (iii) **finite-population discreteness & cosmic variance**, (iv) **environmental hardening by stars or gas**, and (v) **orbital eccentricity**—within a single self-consistent framework on three real public NANOGrav 15-year (NG15) Hellings–Downs (HD) free-spectrum KDE datasets alongside June 2026 NANOGrav custom chromatic noise (`arXiv:2606.28554`) and May 2026 EPTA DR2 spectral-leakage (`arXiv:2511.21933`) benchmarks yields **five sharp, quantitative results**:

1. **Real-Data Bayesian Evidence Collapse Under Chromatic Noise Modeling (`NG15-HD-pure` $\to$ `NG15-HD-DMGP`, matching June 2026 CNM)**:
   - Under standard DMX chromatic noise (`NG15_HD_pure_14f`), marginalizing exact 1D/2D Gauss–Legendre evidences yields **strong Bayesian preference** against pure circular $\gamma = 13/3$ ($M_0$): $\ln\mathrm{BF} = \mathbf{+3.18}$ ($\mathrm{BF} = 24.0$) for a free power law ($\gamma = 3.10\,[2.83, 3.43]$), $\mathbf{+3.57}$ ($\mathrm{BF} = 35.5$) for BHMF-averaged stellar hardening, $\mathbf{+3.49}$ ($\mathrm{BF} = 32.8$) for viscous gas hardening ($\kappa = 8/3$), $\mathbf{+2.84}$ ($\mathrm{BF} = 17.1$) for single-scale stellar hardening ($\kappa = 10/3$), and $\mathbf{+2.23}$ ($\mathrm{BF} = 9.3$) for exact Peters–Mathews eccentricity.
   - Our exact bin-by-bin residual audit proves that **100% of this DMX flattening evidence comes from just two bins**: Bin 1 ($1.98\text{ nHz}$, $\Delta\ln\mathcal{L}_1 = +2.908$) and Bin 8 ($15.81\text{ nHz}$, PSR J1713+0747 chromatic excursion, $\Delta\ln\mathcal{L}_8 = +2.525$), while the other 12 bins sum to $-0.272$.
   - Once chromatic noise is modeled via a 100-frequency Gaussian process (`NG15_HD_DMGP_14f`, explicitly shown in `arXiv:2606.28554` §3.1.1 to reproduce the June 2026 CNM spectrum $\gamma_{\rm HD} = 3.51^{+0.72}_{-0.62}$), Bin 8's anomaly drops by $-2.14$ to $+0.382$, **reversing the free power-law Bayes factor to $\ln\mathrm{BF}_{\rm PL/M_0} = \mathbf{-0.63}$ ($\mathrm{BF} = 0.53$, favoring pure circular $\gamma = 13/3$)** with $\gamma = 3.69\,[3.31, 4.11]$. Every physical turnover model collapses to **statistically inconclusive** ($\ln\mathrm{BF} \in [+0.82, +1.01]$, $\mathrm{BF} = 2.3\text{–}2.7$, $<1.5\sigma$): stellar hardening $f_{\rm env} = 2.43\text{ nHz}$ ($<4.35\text{ nHz}$ at 95% CL), gas hardening $\ln\mathrm{BF}=+0.85$, and exact eccentricity $e_0(1\text{ nHz}) = 0.63$ ($<0.72$ at 95% CL). Crucially, **94.1% of the residual turnover preference** ($\Delta\ln\mathcal{L}_{\rm max} = +2.487$) resides in **Bin 1 alone** ($\Delta\ln\mathcal{L}_1 = +2.341$), while bins 2–14 ($4\text{–}28\text{ nHz}$) are fully consistent with pure circular GW-driven binaries ($\sum_{k=2}^{14} \Delta\ln\mathcal{L}_k = +0.146$). Thus **current NG15 data after chromatic noise modeling do NOT yet require a physical departure from circular GW-driven SMBHBs**.

2. **Sign-Reversing Spectral-Leakage Bifurcation & Turnover Quadrature Amplification in Exact `G`-Projected `enterprise` Likelihood (`spectral_leakage_kernel.py`)**:
   - In a **naive post-fit periodogram** (ignoring inter-frequency covariance after quadratic spin-down projection $\mathbf{P}_\perp = \mathbf{G}\mathbf{G}^\top$), bin 1 ($1/T$) loses $90.8\%$ of its variance ($R_1 = 0.0920$) while cubic-Legendre sub-fundamental ($f < 1/T$) power leaks across all bins as $k^{-2}$ ($R_{14} = 94.35$), severely flattening the slope from $4.333$ down to **$1.981$** ($\Delta\gamma = -2.352$ on 14f, $-2.837$ on 5f).
   - **However**, in the **exact `G`-projected `enterprise` Gaussian likelihood** $\mathbf{C}_{\rm std} = \mathbf{G}^\top\mathbf{F}\boldsymbol{\Phi}\mathbf{F}^\top\mathbf{G} + \sigma_w^2\mathbf{I}$, exact Woodbury Gaussian Kullback–Leibler divergence minimization proves a **sign-reversing bifurcation** governed by the infrared cutoff ratio $x_{\rm IR} \equiv f_{\min} T_{\rm obs}$:
     - **Regime I (Unbroken continuous $f^{-13/3}$ power law, $x_{\rm IR} \le 0.30$)**: Spectral leakage does **NOT** flatten the `enterprise` slope; odd sub-fundamental cubic residuals boost the lowest projected eigenmode, causing a small **steepening** $\Delta\gamma_{\rm leak} = \mathbf{+0.024}$ (NG15 16.03 yr 14f; $+0.022$ on 5f), $\mathbf{+0.037}$ (EPTA DR2new 10.3 yr 9f), and $\mathbf{+0.022}$ (EPTA DR2full 24.8 yr), validated directly by 40-array time-domain Monte Carlo ($\langle\hat{\gamma}_{\rm MC}\rangle = 4.388 \pm 0.042$ for NG15; $4.475 \pm 0.067$, median $4.381$ for DR2new). Adding sub-fundamental modes down to $1/(3T)$ shifts EPTA DR2new by **$-0.110$** ($4.370 \to 4.260$), directionally consistent with Ferranti et al. (2026, `arXiv:2511.21933` §3.1.3: $\Delta\gamma = -0.12 \pm 0.14$; see §2.1 caveat on linear-midpoint sub-fundamental weighting).
     - **Regime II (IR-truncated / turned-over / sparse low-$f$ spectrum, $x_{\rm IR} \in [0.5, 1.0]$)**: Standard midpoint quadrature $S(1/T)/T$ overpredicts bin-1 variance, flipping the sign to **strong artificial flattening** up to $\Delta\gamma_{\rm leak} = \mathbf{-0.816}$ (EPTA DR2new) and $\mathbf{-0.580}$ (NG15 14f; $-0.625$ on 5f) at $x_{\rm IR} = 1.0$.
     - **Physical-Turnover Quadrature Amplification**: Even for a smooth stellar turnover $S(f) = [1 + (f_{\rm env}/f)^{10/3}]^{-1}$, standard `enterprise` adds an extra flattening bias of $\Delta\gamma_{\rm quad} = \mathbf{-0.142}$ (EPTA DR2new) and $\mathbf{-0.071}$ (NG15 14f) at $f_{\rm env} = 2\text{ nHz}$ beyond the exact binned spectrum.

3. **Finite-Population Discreteness Generically *Steepens* (Not Flattens) the Median Spectrum (`unified_attribution_identifiability.py`)**:
   - Across $N_{\rm real} = 20{,}000$ converged exact compound-Poisson realizations (converged across $2.5\text{k}\to 20\text{k}$ to $<0.004$) weighted by the real NG15 DMGP per-bin inverse variances, the declining binary count $\Delta N \propto f^{-11/3}$ pulls high-frequency medians progressively farther below the Phinney mean, producing a **systematic steepening bias**:
     - `LM24_Comb+MM13` ($M_{\rm peak}^{\rm GW}=10^{9.36}\,M_\odot$): $\Delta\gamma_{\rm disc} = \mathbf{+0.204 \pm 0.163}$ on 14f ($P(\hat{\gamma}\le 3.51) < 5\times 10^{-5}$) and $\mathbf{+0.103 \pm 0.424}$ on 5f ($P(\hat{\gamma}\le 3.51) = 2.6\%$).
     - `B10+MM13` scaled to $A=2.1\times 10^{-15}$ ($10^{9.53}\,M_\odot$): $\Delta\gamma_{\rm disc} = \mathbf{+0.277 \pm 0.221}$ on 14f ($P\le 3.51 = 0.0\%$) and $\mathbf{+0.188 \pm 0.634}$ on 5f ($5.3\%$).
     - Heavy-tail control ($10^{10.0}\,M_\odot$): $\Delta\gamma_{\rm disc} = \mathbf{+0.681 \pm 0.363}$ on 14f and $\mathbf{+0.451 \pm 1.065}$ on 5f ($10.1\%$).
   - Directly on real NG15 data, adding exact circular discreteness alone (`M1_disc_LM24` / `M1_disc_B10`) *reduces* the Bayesian evidence ($\ln\mathrm{BF} = -0.25$ to $-0.42$ across all datasets). Discreteness can mimic flattening only through a rare upward high-frequency loud-source fluctuation ($<3\%$ on 5f, $<0.1\%$ on 14f).

4. **Exact Eccentricity Steepening Threshold & Cross-Frequency Harmonic-Correlation Signature (`physical_smbhab_spectra.py` + `unified_attribution_identifiability.py`)**:
   - Because exact Peters–Mathews GW energy conservation ($\int d\ln f\,f^{2/3}[S(f)-1] = 0$, verified to $I_{\rm ecc}/I_{\rm circ} = 1.0012$) piles low-frequency radiated energy into the Enoki–Nagashima (2007) harmonic excess bump ($S_{\max} = 1.616$), **moderate eccentricity $e_0(1\text{ nHz}) < e_{\rm crit}$ actually *steepens* the NG15 band**, with exact `brentq` ($n_{\max}=1000$) crossover thresholds **$e_{\rm crit}(5\text{f}) = 0.5399$** and **$e_{\rm crit}(14\text{f}) = 0.5988$** (e.g., $\gamma_{5\rm f} = 4.624$ at $e_0 = 0.40$ and $4.484$ at $e_0 = 0.50$). Explaining $\gamma \approx 3.5$ purely via eccentricity requires extreme $e_0(1\text{ nHz}) \gtrsim 0.65\text{–}0.75$, whereas stellar ($\kappa = 10/3$) or gas ($\kappa = 8/3$) hardening flattens monotonically for every $f_{\rm env} > 0$.
   - **New Observable — Low-Frequency Eccentric Cross-Frequency Harmonic Correlations**: Sampling continuous-orbital-frequency loud eccentric binaries (`LM24`, $N_{\rm real}=4000$, $n_{\max}=800$, exact mean recovery median rel. err. $1.9\text{–}2.7\%$ for $e_0 \in [0.70, 0.80]$) shows that loud eccentric binaries coherently light up adjacent low-frequency bins via multi-harmonic combs while $F(e)$ shortens their residence time, producing strong positive inter-bin correlations **$r_{1,2} = \mathrm{Corr}(\ln h_c^2(f_1), \ln h_c^2(f_2)) = 0.77\text{–}0.88$**, $r_{2,3} = 0.60\text{–}0.77$, $r_{3,4} = 0.37\text{–}0.57$ for $e_0 \in [0.70, 0.80]$ ($r_{1,2}$ shifts by $0.05\text{–}0.07$ across `cut_frac` $= 2\times 10^{-3} \to 10^{-3} \to 5\times 10^{-4}$), falling cleanly to $r_{k,k+1} \le 0.014$ at circularized high frequencies ($k \ge 8$; and $r_{1,2}=0.50, r_{2,3}=0.67$, high-$f$ $0.11$ at $e_0=0.85$)—whereas circular binaries (with or without environmental hardening) have $r_{j,k} \equiv 0$ identically for all $j \ne k$.

5. **Cosmic-Variance Ceiling & Cross-Frequency Covariance Boost on Breaking the Eccentricity–Environment Degeneracy**:
   - Minimizing log-strain $\chi^2$ between exact eccentric spectra and the closest circular stellar/gas hardening model across baselines $T_{\rm obs} \in [10.3, 40]\text{ yr}$ using **exact per-$T$ compound-Poisson FFT circular cosmic variance** AND **exact eccentric diagonal / full-covariance $\boldsymbol{\Sigma}_{\rm ecc}^{-1}$** matrices (at $T = 16.0$ and $30.0\text{ yr}$) reveals a sharp identifiability boundary:
     - **At $T = 16.0\text{ yr}$ (NG15)**: Irreducible cosmic variance caps 1D diagonal distinguishability strictly below **$2.3\sigma$** for every $e_0 \in [0.70, 0.85]$—both under exact circular CV ($1.66 / 1.29 / 0.82 / 1.92\sigma$) and under the smaller true eccentric diagonal CV ($2.27 / 1.79 / 1.15 / 1.42\sigma$, reduced in bins 2–5 by harmonic spreading). Even with the full eccentric covariance $\boldsymbol{\Sigma}_{\rm ecc}^{-1}$, realistic populations ($e_0 \le 0.80$) stay at $1.78\text{–}2.12\sigma$ (and all $e_0 \le 0.85$ stay $\le 2.12\sigma$ once $5\%$ measurement error is included).
     - **At $T = 30.0\text{ yr}$ (IPTA/SKA)**: Under exact diagonal circular CV, $e_0 \le 0.75$ stays at **$2.00\text{–}2.07\sigma$** ($1.76\text{–}1.94\sigma$ with $5\%$ measurement error), while $e_0 = 0.80/0.85$ reach $3.73/3.27\sigma$ ($3.07/2.61\sigma$ with $5\%$ meas.). Exploiting the full eccentric cross-frequency covariance $\boldsymbol{\Sigma}_{\rm ecc}^{-1}$ boosts zero-noise separability by **$1.6\text{–}3.0\times$** ($3.17 / 4.12 / 6.94 / 9.62\sigma$ for $e_0 = 0.70 / 0.75 / 0.80 / 0.85$), directly quantifying the diagnostic leverage of our harmonic-correlation observable—yet with realistic $5\%$ measurement noise, **$e_0 \le 0.75$ still remains $<3\sigma$ ($2.41\sigma$)** at $30\text{ yr}$.
     - **At $T = 40.0\text{ yr}$**: Exact circular CV reaches $2.65 / 4.86 / 3.97 / 5.88\sigma$ ($2.26 / 3.05 / 3.46 / 3.65\sigma$ with $5\%$ meas.) for $e_0 = 0.70 / 0.75 / 0.80 / 0.85$; thus $e_0 \le 0.70$ remains $<2.7\sigma$ from 1D spectral shape even at $40\text{ yr}$, requiring cross-frequency harmonic correlations or resolved eccentric continuous waves.

---

## 2. Exact Mathematical Derivations, Convergence & Benchmarks

### 2.1 Spectral Transmission Kernel $W_k(f; T_{\rm obs})$ & Exact Gaussian KL Bias Theorem

For $N_{\rm TOA}$ timing residuals $\mathbf{r}$ over $[-T/2, +T/2]$ with quadratic spin-down design matrix $\mathbf{M} = [1, u, u^2]$ ($u = 2t/T$) and orthonormal null-space projection matrix $\mathbf{G} \in \mathbb{R}^{N_{\rm TOA}\times (N_{\rm TOA}-3)}$ ($\mathbf{G}^\top\mathbf{M} = \mathbf{0}$, $\mathbf{G}^\top\mathbf{G} = \mathbf{I}$, $\mathbf{P}_\perp = \mathbf{G}\mathbf{G}^\top$), a stationary continuous-spectrum process with one-sided PSD $S(f) = \frac{A^2}{12\pi^2}(f/f_{\rm yr})^{-\gamma}\,\mathrm{yr}^3$ has exact projected covariance
$$\mathbf{C}_{G,\rm true} = \int_{f_{\min}}^{f_{\max}} S(f)\Bigl[(\mathbf{G}^\top\mathbf{c}_f)(\mathbf{G}^\top\mathbf{c}_f)^\top + (\mathbf{G}^\top\mathbf{s}_f)(\mathbf{G}^\top\mathbf{s}_f)^\top\Bigr]\,df + \sigma_w^2 \mathbf{I},$$
where $\mathbf{c}_f = \cos(2\pi f\mathbf{t})$, $\mathbf{s}_f = \sin(2\pi f\mathbf{t})$. Because $\mathbf{G}^\top[1, t, t^2] = \mathbf{0}$, expanding $\sin(2\pi f t) = 2\pi f t - \frac{(2\pi f t)^3}{6} + \dots$ annihilates $O(1), O(f), O(f^2)$ identically, regulating the infrared divergence as $\|\mathbf{G}^\top\mathbf{s}_f\|^2 \propto (f T)^6$ for all $\gamma < 7$. The surviving cubic Legendre polynomial $P_3(u) = \frac{1}{2}(5u^3 - 3u)$ has Fourier projection $\langle P_3, \sin(k\pi u)\rangle \propto (-1)^k / k$, so sub-fundamental ($f < 1/T$) power leaks into post-fit Fourier bin $k$ asymptotically as **$k^{-2}$** (confirmed numerically: $k^2 P_{{\rm sub},k}$ is constant within $2\%$ across $k = 4\ldots 14$, giving $R_1 = 0.0920$ and $R_{14} = 94.35$).

In the exact `enterprise` Gaussian likelihood $\mathbf{C}_{\rm std}(A,\gamma) = \mathbf{G}^\top\mathbf{F}\boldsymbol{\Phi}(A,\gamma)\mathbf{F}^\top\mathbf{G} + \sigma_w^2\mathbf{I}$ (evaluated in $O(N_f^3)$ via the exact Woodbury identity and matrix determinant lemma), the asymptotic maximum-likelihood estimator minimizes the exact Gaussian Kullback–Leibler divergence:
$$(\hat{A}_{\rm KL}, \hat{\gamma}_{\rm KL}) = \arg\min_{A,\gamma}\;\frac{1}{2}\Bigl[\ln\det\mathbf{C}_{\rm std}(A,\gamma) + \mathrm{Tr}\bigl(\mathbf{C}_{\rm std}(A,\gamma)^{-1}\mathbf{C}_{G,\rm true}\bigr) - \ln\det\mathbf{C}_{G,\rm true} - n_G\Bigr].$$

**Convergence of Exact KL Spectral-Leakage Bias ($T = 10.3\text{ yr}$ EPTA DR2new, $N_f = 9$, holding white-noise PSD $S_w = 2\sigma_w^2 T / N_{\rm TOA}$ fixed at its $N_{\rm TOA}=160, \sigma_w=0.3\,\mu\text{s}$ value, $\gamma_{\rm true}=13/3$)**:

| $(N_{\rm TOA}, \sigma_w\,[\mu\text{s}], N_{\rm fquad}, f_{\min} T)$ | $\hat{\gamma}_{\rm KL}$ | $\Delta\gamma_{\rm leak}$ | $\log_{10}\hat{A}_{\rm KL}$ | $D_{\rm KL}$ |
|---|---:|---:|---:|---:|
| $(100, 0.237, 1000, 10^{-2})$ | 4.36986 | $+0.03652$ | $-14.68812$ | 0.00179 |
| $(160, 0.300, 2000, 10^{-3})$ | 4.37020 | $+0.03686$ | $-14.68834$ | 0.00172 |
| $(240, 0.367, 3000, 10^{-4})$ | 4.37049 | $+0.03715$ | $-14.68850$ | 0.00168 |
| $(320, 0.424, 4000, 10^{-4})$ [refinement] | 4.37063 | $+0.03730$ | $-14.68857$ | 0.00166 |

*(Holding $S_w$ fixed isolates numerical discretization error cleanly: $\hat{\gamma}_{\rm KL}$ converges monotonically to $0.00014$ between $N_{\rm TOA}=240$ and $320$.)*

**Sign-Reversing IR-Cutoff Bifurcation ($x_{\rm IR} = f_{\min} T_{\rm obs}$) & Physical-Turnover Quadrature Amplification ($N_{\rm TOA}=160$ unified across all scenarios)**:

| Baseline / Model | $x_{\rm IR} = 10^{-3}$ | $x_{\rm IR} = 0.30$ | $x_{\rm IR} = 0.50$ | $x_{\rm IR} = 0.70$ | $x_{\rm IR} = 0.85$ | $x_{\rm IR} = 1.00$ | Sub-fund $1/(3T)$ shift | Extra quad bias ($f_{\rm env}=2\text{ nHz}$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **EPTA DR2new** (10.3 yr, 9f) | $+0.037$ | $+0.002$ | $-0.100$ | $-0.300$ | $-0.526$ | **$-0.816$** | **$-0.110$** (vs $-0.12\pm 0.14$ in `2511.21933`) | **$-0.142$** |
| **NG15** (16.03 yr, 5f) | $+0.022$ | $-0.004$ | $-0.080$ | $-0.228$ | $-0.399$ | **$-0.625$** | — | — |
| **NG15** (16.03 yr, 14f) | $+0.024$ | $-0.001$ | $-0.074$ | $-0.215$ | $-0.374$ | **$-0.580$** | $-0.040$ ($1/(4T)$) | **$-0.071$** |

*(Caveat on sub-fundamental modes: extending the `enterprise` basis to linear-midpoint-weighted modes at $1/(3T), 2/(3T)$ increases the model mismatch $D_{\rm KL}$ roughly $6\times$ from $0.00172$ to $0.01056$ because midpoint bin-width weighting misweights the steep $f^{-13/3}$ power law across $[1/(6T), 1/T]$; our $-0.110$ shift is therefore a directional check against Ferranti et al. 2026's $-0.12 \pm 0.14$ rather than an exact equivalence to their log-spaced `FFTInt` basis.)*

### 2.2 Exact Peters–Mathews Eccentric Spectrum & Environmental Hardening Convergence

For binaries with eccentricity $e_{\rm ref}$ at $f_{\rm ref} = 1\text{ nHz}$ ($f_{\rm orb,ref} = 0.5\text{ nHz}$) evolving via exact Peters (1964) circularization $c(e)/c(e_{\rm ref}) = (f_{\rm orb,ref}/f_{\rm orb})^{2/3}$ with optional environmental hardening $t_{\rm GW}(e)/t_{\rm env} = (f_{\rm env}/(2 f_{\rm orb}))^{\kappa_{\rm env}} / F(e)$,
$$S(f) \equiv \frac{h_c^2(f)}{h_{c,\rm circ,GW}^2(f)} = \sum_{n=1}^{n_{\max}} \left(\frac{2}{n}\right)^{2/3} \frac{g\bigl(n, e(f/n)\bigr)}{F\bigl(e(f/n)\bigr)} \left[1 + \frac{(f_{\rm env}/(2f/n))^{\kappa_{\rm env}}}{F(e(f/n))}\right]^{-1}.$$

- **Exact Peters–Mathews sum rule $|\sum_{n=1}^{n_{\max}} g(n,e) - F(e)| / F(e)$**: reaches $6.5\times 10^{-16}$ at $e=0.70$ ($n_{\max}=200$), $9.4\times 10^{-16}$ at $e=0.85$ ($n_{\max}=500$), $1.55\times 10^{-14}$ at $e=0.90$ ($n_{\max}=1000$), and $1.60\times 10^{-14}$ at $e=0.95$ ($n_{\max}=2000$).
- **Spectral harmonic-cutoff convergence** (refining beyond $n_{\max}=800$ used in inference to $1200 \to 2000$): at $e_0 = 0.80$, $S(f_1)$ shifts by $0.6\%$ (`0.020283 -> 0.020406 -> 0.020522`) and $S(f_{14})$ by $0.06\%$ (`1.25385 -> 1.25426 -> 1.25464`); at $e_0 = 0.90$, $S(f_1)$ shifts by $0.3\%$ (`0.001424 -> 0.001426 -> 0.001428`) and $S(f_{14})$ by $0.8\%$ (`1.15767 -> 1.16265 -> 1.16728`).
- **Exact energy conservation**: at $e_0 = 0.70$, $\int_{0.05\text{ nHz}}^{500\text{ nHz}} f^{2/3} S(f)\,d\ln f / \int f^{2/3}\,d\ln f = 1.001225$ (exact $1.000$), producing an Enoki–Nagashima harmonic bump peaking at $S_{\max} = 1.6160$ at $7.82\text{ nHz}$.
- **BHMF-averaged vs single-scale environmental hardening**: averaging $f_{\rm env}(M) = f_{\rm env,9}(M/10^9 M_\odot)^{-0.7}$ over the `LM24` BHMF shifts the effective turnover downward (since $M_{\rm peak}^{\rm GW} = 10^{9.36}\,M_\odot > 10^9\,M_\odot$) and broadens the transition smoothly across frequency, yielding slightly higher Bayesian evidence than single-scale stellar hardening on DMX ($\ln\mathrm{BF} = +3.57$ vs $+2.84$) and DMGP ($+0.93$ vs $+0.85$).

---

## 3. Real-Data NG15 Bayesian Model Comparison & Convergence

All evidences $\ln Z_M = \ln \int \mathcal{L}(\boldsymbol{\rho} \mid \boldsymbol{\theta})\,\pi(\boldsymbol{\theta})\,d\boldsymbol{\theta}$ are computed by exact Gauss–Legendre quadrature over identical uniform priors ($\log_{10} A \in [-15.5, -14.0]$, $\gamma \in [1, 6]$, $\log_{10}(f_{\rm env}/\mathrm{nHz}) \in [-1.0, 1.3]$, $e_0(1\text{ nHz}) \in [0, 0.92]$).

**Quadrature Convergence Check (`NG15_HD_DMGP_14f`, $N_q = 32 \to 64 \to 128$)**:
- $N_q = 32$: $\ln Z(M_0) = -9.40288$, $\ln\mathrm{BF}_{\rm st} = +0.88474$, $\ln\mathrm{BF}_{\rm ecc} = +0.84392$, $\ln\mathrm{BF}_{\rm PL} = -0.58675$.
- **$N_q = 64$**: $\ln Z(M_0) = -9.35013$, $\ln\mathrm{BF}_{\rm st} = +0.84726$, $\ln\mathrm{BF}_{\rm ecc} = +0.81620$, $\ln\mathrm{BF}_{\rm PL} = -0.63111$.
- $N_q = 128$ [refinement]: $\ln Z(M_0) = -9.35742$, $\ln\mathrm{BF}_{\rm st} = +0.85222$, $\ln\mathrm{BF}_{\rm ecc} = +0.81870$, $\ln\mathrm{BF}_{\rm PL} = -0.62304$ (converged to $\le 0.008$ in $\ln\mathrm{BF}$!).

### 3.1 Full Model Comparison Table on Real Public NG15 HD Free Spectra

| NG15 Dataset | $\ln\mathrm{BF}$ `M1_Disc` (LM24) | $\ln\mathrm{BF}$ `M2_Stellar` ($\kappa=10/3$) | $\ln\mathrm{BF}$ `M2_PopAvg` (LM24) | $\ln\mathrm{BF}$ `M3_Gas` ($\kappa=8/3$) | $\ln\mathrm{BF}$ `M4_Ecc` ($e_0$) | $\ln\mathrm{BF}$ `M5_Joint` ($e_0, f_{\rm env}$) | $\ln\mathrm{BF}$ `M_PL` (free $\gamma$) | $\gamma$ med [68% CI] | $f_{\rm env,st}$ med (95% UL) [nHz] | $e_0(1\text{ nHz})$ med (95% UL) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `NG15_HD_pure` (5f, DMX) | $-0.38$ | $+1.15$ | $+1.54$ | $+1.41$ | $+0.95$ | $+1.26$ | $+0.84$ | $3.20\,[2.86,3.68]$ | $2.87\;(<5.72)$ | $0.66\;(<0.76)$ |
| `NG15_HD_pure` (14f, DMX) | $-0.29$ | **$+2.84$** | **$+3.57$** | **$+3.49$** | **$+2.23$** | **$+2.92$** | **$+3.18$** | $3.10\,[2.83,3.43]$ | $4.25\;(<7.40)$ | $0.74\;(<0.81)$ |
| `NG15_HD_MPDP` (14f, DMX) | $-0.25$ | $+2.19$ | $+2.64$ | $+2.85$ | $+1.78$ | $+2.32$ | $+2.39$ | $3.05\,[2.74,3.45]$ | $4.63\;(<8.63)$ | $0.75\;(<0.82)$ |
| **`NG15_HD_DMGP` (5f, CNM-like)** | **$-0.27$** | **$+0.84$** | **$+1.00$** | **$+0.88$** | **$+0.83$** | **$+1.01$** | **$-0.07$** | **$3.42\,[2.96,3.95]$** | **$2.48\;(<4.53)$** | **$0.63\;(<0.72)$** |
| **`NG15_HD_DMGP` (14f, CNM-like)** | **$-0.42$** | **$+0.85$** | **$+0.93$** | **$+0.85$** | **$+0.82$** | **$+1.01$** | **$-0.63$** | **$3.69\,[3.31,4.11]$** | **$2.43\;(<4.35)$** | **$0.63\;(<0.72)$** |

---

## 4. Unified 5-Mechanism Flattening Attribution Budget & Future Identifiability

### 4.1 Quantitative 5-Mechanism Decomposition of $\Delta\gamma = \gamma_{\rm obs} - 13/3$

| Dataset | Observed $\gamma_{\rm obs}$ ($\Delta\gamma_{\rm obs}$) | (1) Chromatic / Pulsar Noise $\Delta\gamma_{\rm noise}$ | (2) Spectral Leakage / IR Cutoff $\Delta\gamma_{\rm leak}$ | (3) Discreteness Median $\pm 1\sigma$ CV $\Delta\gamma_{\rm disc}$ | (4) Residual Physical Need $\Delta\gamma_{\rm phys}$ | Required Physical Mechanism? |
|---|---|---|---|---|---|---|
| **NG15 DMX (14f)** (`ng15_hd_pure`) | $3.10^{+0.33}_{-0.27}$ ($-1.23$) | **$-0.59$** (Bin 8 J1713+0747 artifact: $+2.53 \to +0.38$ in $\Delta\ln\mathcal{L}_8$) | $+0.024$ (unbroken) to $-0.071$ (quad amp if $f_{\rm env}=2\text{ nHz}$) | $+0.204 \pm 0.163$ (`LM24` steepens!) | $-0.64 \pm 0.40$ (DMGP residual) | **Artificial DMX inflation** ($\ln\mathrm{BF}_{\rm PL}: +3.18 \to -0.63$ once removed) |
| **NG15 DMGP (14f) / CNM 2026** (`2606.28554`) | $3.69^{+0.42}_{-0.38}$ (DMGP) / $3.51^{+0.72}_{-0.62}$ (CNM 90%) ($\Delta\gamma \approx -0.64$ to $-0.82$) | Mitigated (CNM / 100f DMGP) | $+0.024$ (unbroken) to $-0.071$ (quad amp) | $+0.204 \pm 0.163$ (14f); $+0.103 \pm 0.424$ (5f) | Consistent with $0$ within $1.5\sigma$ ($\ln\mathrm{BF}_{\rm st}=+0.85$, $\ln\mathrm{BF}_{\rm PL}=-0.63$) | **None statistically required** ($\mathrm{BF}\le 2.7$); if real, Bin 1 alone allows $f_{\rm env}\lesssim 4.35\text{ nHz}$ or $e_0\lesssim 0.72$ (95% UL) |
| **EPTA DR2new (10.3 yr, 9f)** (`2511.21933`) | $2.71^{+1.18}_{-0.71}$ ($-1.62$) | Dominant pulsar RN–GWB degeneracy + J1713 transient (`2409.03627`) | $+0.037$ (unbroken), **$-0.142$** (turnover amp), up to **$-0.816$** (if IR-cutoff / off-grid sparse near $1/T$) | $+0.10\text{ to }+0.20 \pm 0.45$ | $\sim 2\sigma$ statistical + noise/off-grid fluctuation (`2511.21933` median sim $3.92$, selected $3.14$) | **Primarily short-baseline noise degeneracy + off-grid leakage** (verified by DR2full) |
| **EPTA DR2full (24.8 yr)** (`2511.21933`) | $4.19^{+0.73}_{-0.63}$ ($-0.14$) | Legacy mono-freq DM dilution (lower S/N, unbiased slope) | $+0.022$ (unbroken) | $+0.20 \pm 0.16$ | $-0.14 \pm 0.68$ (**$0.2\sigma$ from $13/3$**) | **Fully compatible with pure circular $\gamma = 13/3$** |

### 4.2 Discreteness Convergence, Eccentric Cross-Frequency Correlations & Future-PTA Identifiability

**Finite-Population Discreteness MC Convergence (`LM24_Comb+MM13`, NG15 DMGP-weighted)**:
- $N_{\rm real} = 2{,}500$: 5f $\Delta\gamma = +0.1040 \pm 0.4616$, 14f $+0.2035 \pm 0.1538$.
- $N_{\rm real} = 5{,}000$: 5f $+0.1111 \pm 0.4147$, 14f $+0.2059 \pm 0.1640$.
- $N_{\rm real} = 10{,}000$: 5f $+0.1081 \pm 0.4248$, 14f $+0.2041 \pm 0.1656$.
- **$N_{\rm real} = 20{,}000$**: 5f **$+0.1031 \pm 0.4238$**, 14f **$+0.2038 \pm 0.1633$** (median converged to $<0.004$).

**Eccentric vs Environment Future-PTA Identifiability Table (Exact per-$T$ Circular FFT CV & Exact Eccentric Diagonal / Full-Covariance $\boldsymbol{\Sigma}_{\rm ecc}^{-1}$)**:

| Baseline $T_{\rm obs}$ | $e_0(1\text{ nHz}) = 0.70$: $\sigma_{\rm req}^{3\sigma}$ / circ CV ($5\%$+CV) / ecc diag / ecc full-cov ($5\%$+cov) | $e_0 = 0.75$ | $e_0 = 0.80$ | $e_0 = 0.85$ |
|---|---|---|---|---|
| **16.0 yr (NG15)** | $11.1\%$ / $1.66\sigma$ ($1.59\sigma$) / $2.27\sigma$ / $2.12\sigma$ ($1.93\sigma$) | $10.4\%$ / $1.29\sigma$ ($1.25\sigma$) / $1.79\sigma$ / $1.82\sigma$ ($1.62\sigma$) | $7.4\%$ / $0.82\sigma$ ($0.79\sigma$) / $1.15\sigma$ / $1.78\sigma$ ($1.34\sigma$) | $5.2\%$ / $1.92\sigma$ ($1.58\sigma$) / $1.42\sigma$ / **$3.84\sigma$** ($2.12\sigma$) |
| **25.0 yr** | $13.7\%$ / $1.88\sigma$ ($1.82\sigma$) / — / — | $12.5\%$ / $1.52\sigma$ ($1.45\sigma$) / — / — | $9.5\%$ / $2.56\sigma$ ($1.91\sigma$) / — / — | $12.4\%$ / $2.43\sigma$ ($2.20\sigma$) / — / — |
| **30.0 yr (IPTA/SKA)** | $15.0\%$ / $2.00\sigma$ ($1.94\sigma$) / $2.81\sigma$ / **$3.17\sigma$** ($2.41\sigma$) | $13.9\%$ / $2.07\sigma$ ($1.76\sigma$) / $2.50\sigma$ / **$4.12\sigma$** ($2.41\sigma$) | $11.6\%$ / **$3.73\sigma$** (**$3.07\sigma$**) / $2.90\sigma$ / **$6.94\sigma$** (**$3.61\sigma$**) | $13.8\%$ / **$3.27\sigma$** ($2.61\sigma$) / **$3.14\sigma$** / **$9.62\sigma$** (**$5.15\sigma$**) |
| **40.0 yr** | $17.2\%$ / $2.65\sigma$ ($2.26\sigma$) / — / — | $16.4\%$ / **$4.86\sigma$** (**$3.05\sigma$**) / — / — | $15.9\%$ / **$3.97\sigma$** (**$3.46\sigma$**) / — / — | $15.9\%$ / **$5.88\sigma$** (**$3.65\sigma$**) / — / — |

### 4.3 Summary Figure

![PC-003180 Summary Figure](pc003180_summary.png)

---

## 5. Exact Scope, Assumptions, Limitations & Weakest Steps

1. **Free-spectrum factorized likelihood vs full time-domain PTA MCMC**: Our Bayesian model comparison uses the official public `ceffyl` per-bin HD KDE posteriors (`ng15_hd_pure`, `ng15_hd`, `ng15_hd_dmgp`), which factorize across Fourier bins and hold single-pulsar noise marginalized within each bin. This matches the standard `ceffyl` methodology used by NANOGrav (`2606.28554` Fig. 14–15, `2601.09481`) and `gwbtensioncalc` (`2607.05208`), and our Module 1 directly quantifies the neglected inter-frequency covariance (`enterprise` `G`-matrix KL bias).
2. **DMGP as public proxy for June 2026 CNM**: Because the June 2026 CNM (`2606.28554`) per-bin KDE arrays have not been publicly posted, we use the official `NG15-HD-100fDMGP` KDEs—which `2606.28554` §3.1.1 explicitly verifies reproduce the CNM spectral shift—and benchmark directly against the published CNM posterior ($\gamma_{\rm HD} = 3.51^{+0.72}_{-0.62}$ 90% CI vs our DMGP 14f $3.69^{+0.42}_{-0.38}$ 68% CI and 5f $3.42^{+0.53}_{-0.46}$).
3. **Homogeneous eccentricity at $1\text{ nHz}$, pure-GW $e(f_{\rm orb})$ in $M_5$, and fixed $P_k(y)$ in $M_1$**:
   - Models $M_4$ and $M_5$ parameterize a single population-representative eccentricity $e_0$ evaluated at **observed** GW frequency $f_{\rm ref} = 1\text{ nHz}$ (neglecting redshift $p(z)$ smearing across source-frame frequency $(1+z)f$), and `M5_joint` substitutes the pure-GW Peters (1964) trajectory $e(f_{\rm orb})$ inside the environmental hardening denominator (neglecting explicit environmental eccentricity driving $de/dt|_{\rm env}$). A broad astrophysical distribution $p(e_0)$ or redshift smearing further broadens the Enoki–Nagashima harmonic bump, *reinforcing* our 1D spectral degeneracy theorem; conversely, strong continuous gas-driven eccentricity pumping in the nHz band could maintain eccentricity to higher frequencies and shift both $e_{\rm crit}$ and the high-$f$ cross-frequency correlation tail.
   - In the Bayesian model comparison, `M1_disc_LM24` and `M1_disc_B10` hold the normalized compound-Poisson shape PDF $P_k(y)$ fixed at the fiducial local BHMF while marginalizing the overall normalization $\log_{10} A$, isolating pure finite-population shape scatter at fixed BHMF mass scale.
4. **Weakest step**: Our spectral-leakage KL analysis (Module 1) models uniform-cadence, equal-baseline pulsars with a single common red process and white noise, isolating the pure GWB timing-model/basis-truncation bias cleanly rather than simultaneously sampling heterogeneous pulsar baselines and per-pulsar chromatic/spin red noise (which Ferranti+2026 `2511.21933` show contributes the additional RN–GWB degeneracy in EPTA DR2new). Similarly, our eccentric cross-frequency correlation simulation ($n_{\max}=800$) uses a loud/faint split at `cut_frac = 1e-3`, with $r_{1,2}$ showing a $0.05\text{–}0.07$ threshold sensitivity across `cut_frac` $= 2\times 10^{-3} \to 10^{-3} \to 5\times 10^{-4}$ (`0.875 -> 0.878 -> 0.808` at $e_0 = 0.75$), median per-bin mean recovery $1.9\text{–}2.7\%$ for $e_0\in[0.70,0.80]$, and occasional single-realization high-$f$ outliers of $7\text{–}27\%$ in bins $10\text{–}14$ due to rare nearby loud draws.

---

## 6. Reproducibility

From `submission/PC-003180/`, run the self-contained single-core pipeline (~4.8 min total):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 run_all.py
```

This regenerates `spectral_leakage_results.json`, `physical_spectra_results.json`, `unified_attribution_results.json`, and `pc003180_summary.png` directly from `data/`.

## 7. References (All Opened & Verified)

- Agazie et al. / NANOGrav Collaboration (2023a), *ApJL* 951, L8; Zenodo `10.5281/zenodo.8106173` (NG15 HD & DMGP KDE free spectra via `steph-buttigieg/gwbtensioncalc`).
- Agazie et al. / NANOGrav Collaboration (2024), `arXiv:2404.07020` (discrete SMBHB spectral signatures in NG15).
- Agarwal et al. / NANOGrav Collaboration (June 2026), `arXiv:2606.28554` (custom chromatic noise models in NG15: $\gamma_{\rm HD} = 3.51^{+0.72}_{-0.62}$, $A_{\rm HD|\gamma=13/3} = 2.1^{+0.6}_{-0.5}\times 10^{-15}$, DMGP correspondence).
- Agazie et al. / NANOGrav Collaboration (Jan 2026), `arXiv:2601.09481` (Bayesian piecewise power-law reconstruction of NG15).
- Buttigieg et al. (July/Sept 2026), `arXiv:2607.05208v2` (`gwbtensioncalc` & NG15 `ceffyl` KDEs).
- Chen, S., Sesana, A., & Del Pozzo, W. (2017), *MNRAS* 470, 1738 (`arXiv:1612.00455`; eccentric + environmental SMBHB GWB analytic parameterization).
- Chen et al. (2026), *Nature Astronomy*, `arXiv:2411.05906`.
- Enoki, M. & Nagashima, M. (2007), *Prog. Theor. Phys.* 117, 241 (`astro-ph/0609377`; eccentric SMBHB GWB harmonic excess bump & energy redistribution).
- Ferranti et al. (May 2026), *A&A* `10.1051/0004-6361/202558270`, `arXiv:2511.21933` (EPTA DR2full vs DR2new spectral leakage & `FFTInt` sub-fundamental shift $\Delta\gamma = -0.12\pm 0.14$).
- Goncharov et al. (2025), *Nature Communications* 16, 9692, `arXiv:2409.03627` (EPTA/NG15 SMBHB spectral signatures & pulsar noise biases).
- Liepold & Ma (2024), *ApJL* 971, L29, `arXiv:2407.14595` & Erratum (June 2026, `10.3847/2041-8213/ae5f96`).
- Peters & Mathews (1963), *Phys. Rev.* 131, 435; Peters (1964), *Phys. Rev.* 136, B1224 (exact eccentric harmonic spectrum $g(n,e)$ and orbital evolution $c(e)$).
- Sesana & Figueroa (Aug 2026), *ARAA*, `10.1146/annurev-astro-122325-025132`.
