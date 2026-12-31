# Solution for PC-005307: Internal Molecular versus Compact Multiquark Structure of the Doubly Charmed Tetraquark $T_{cc}(3875)^+$

## Executive Summary & Main Results

We address **PC-005307** by constructing a strictly three-body-unitary, four-channel coupled Lippmann–Schwinger equation (LSE) analysis of $T_{cc}(3875)^+$ in the $\{D^{*+}D^0(S),\, D^{*0}D^+(S),\, D^{*+}D^0(D),\, D^{*0}D^+(D)\}$ basis incorporating time-ordered perturbation theory (TOPT) $u$-channel one-pion exchange (OPE), energy-dependent $D^{*+}/D^{*0}$ self-energies ($D\pi + D\gamma$), explicit short-range isoscalar contact + derivative + compact bare-core/CDD-pole interactions $V_{\rm SR}^{I=0}(M,p,p') = C_0 + C_2(p^2+p'^2) + g_0^2/(M-m_{4q})$, and lattice-QCD-constrained isovector repulsion $V_{\rm SR}^{I=1} = C_1$, fitted directly to the live LHCb Run 1+2 HEPData `ins1915358` unbinned $D^0D^0\pi^+$ dataset ($N=867$ `sPlot`-weighted events, $\sum w = 424.10$, global $s_W = \sum w/\sum w^2 = 0.7239$, peak $s_W^{\rm peak} = 0.8775$) and cross-checked against LHCb $D^0D^0$ (`Fig 4a`), $D^+D^0$ (`Fig 4b`), and $D^+D^0\pi^+$ (`Fig 5b`) spectra, real binned profile fits, and calibrated 2D `sPlot` pseudo-experiment coverage tests.

**Primary conclusions (exact scope, estimator/background sensitivity, and caveats stated explicitly in Sections 4–6):**

1. **Resolution of the Ampuku, Yamaguchi & Harada (`arXiv:2511.13003`) three-solution degeneracy:**
   - Reproducing `2511.13003`'s exact 19-bin (200 keV, $[3.873, 3.877]$ GeV, background-free) fit confirms that its compact-dominated `M+C` ($\chi^2_{19}=18.53$), `Mol.1` ($16.41$), and `Mol.2` ($14.79$) solutions are nearly degenerate on the narrow 4 MeV window due to the $\sim 400$ keV LHCb mass resolution.
   - Switching on **(i) the full 867-event unbinned LHCb $[3.871, 3.900]$ GeV dataset with LHCb's $B_2$ (or $B'_{20}/B'_{21}$) background**, **(ii) 2025 lattice-QCD $I=1$ repulsion** ($a_0^{I=1} \in [-1,0]$ fm, Meng et al. `2411.06266`, Prelovsek et al. `2504.03473`) plus **LHCb `Fig 5b` ($D^+D^0\pi^+$)**, and **(iii) explicit $S+D$ OPE + exact 3-body $DD\pi$ dynamics** lifts the three branches by distinct mechanisms, with the strength of the `M+C` exclusion depending strongly on how $(C_0, g_0, m_{4q}, \beta)$ are profiled and on the restriction placed on the production ratio $\beta = P_2/P_1$:
     - `Ampuku M+C`: Keeping $(C_0, C_1, g_0, \beta)$ at the rounded Table 2 values ($-1.38, -0.31, 0.14, +0.29$, $Z_{\rm bare}=0.920$, $\Gamma_{\rm pole}=6.1$ keV) gives $\Delta(-2\ln\mathcal{L})_{\rm eff} = 168.12$ ($\chi^2_{57}=151.9$; refitting only $m_{4q}$ moves the pole to $-204$ keV with $\Delta=161.47$) only because the small $g_0$ at fixed $\beta=+0.29$ puts $94\%$ of the template into the non-resonant continuum above $3.877$ GeV. Holding $C_1=-0.31$ and **profiling all four parameters $(C_0, g_0, m_{4q}, \beta)$** (Section 3, Table 3B) yields a much weaker, $\beta$-dependent exclusion: if $Z_{\rm bare}$ is unconstrained the fit smoothly leaves the `M+C` branch to the pure-molecular minimum ($Z_{\rm bare}=0$, $\Delta=0.00$); constraining $Z_{\rm bare}=0.90\text{--}0.92$ ($\Gamma_{\rm pole}=6.0\text{--}7.6$ keV) under $B_2$ gives $\Delta=22.3\text{--}25.4$ ($4.7\text{--}5.0\sigma$) for $\beta\in[0,1]$ (hitting $\beta=0$; $45.0\text{--}48.8$ if $\Delta m_{4q}\le 2$ MeV), $\Delta=16.7\text{--}17.9$ ($4.1\text{--}4.2\sigma$) for pure isoscalar $\beta=-1$, $\Delta=16.4\text{--}17.7$ ($4.1\text{--}4.2\sigma$, pole $-353$ to $-355$ keV; $17.1\text{--}17.9$ for $\Delta m_{4q}\le 2$ MeV) for $\beta\in[-1.5,1.5]$ (hitting $\beta=-1.5$), and $\Delta=9.25\text{--}10.17$ ($3.0\text{--}3.2\sigma$) if unrestricted $\beta\in(-\infty,\infty)$ is permitted (which selects $\Delta m_{4q}=0.48\text{--}0.69$ MeV and $\beta=+3.06\text{--}3.27$, requiring unphysically large prompt isospin violation $|P_2/P_1|^2\approx 9\text{--}11$). Under LHCb's three-body background $B'_{20}/B'_{21}$, the profiled `M+C` exclusion weakens further to $\Delta=8.9\text{--}11.0$ ($3.0\text{--}3.3\sigma$) for $\beta=-1$ or $\beta\in[-1.5,1.5]$, and to $\Delta=4.37\text{--}7.54$ ($2.1\text{--}2.7\sigma$) for unrestricted $\beta=+3.15\text{--}4.39$ ($\Delta=2.81\text{--}3.77$ in refitted Neyman $\chi^2_{57}$ under $B_2$). In our full 4-channel 3-body + OPE + lattice-$I=1$ framework ($\beta=-1$, $\Delta m_{4q}=+50$ MeV), $Z_{\rm bare}=0.90$ is disfavored at $4.1\sigma$ ($\Delta=17.17$) under $B_2$ unbinned $2 s_W \Delta\text{NLL}_w$, $3.3\sigma$ ($\Delta=10.85\text{--}11.03$) under $B'_{20}/B'_{21}$, and $2.6\text{--}4.0\sigma$ across refitted binned estimators under $B_2$.
     - `Ampuku Mol.1` ($C_1 = -20.2\text{ GeV}^{-2}$) and `Ampuku Mol.2` ($C_1 = -23.6\text{ GeV}^{-2}$): Fixed Table 2 `Mol.1` gives $\Delta=10.59$ on `Fig 1`, while `Mol.2` gives $\Delta=2.30$; once $(C_0, \beta)$ are refitted on the 867 events, **both** fit the $D^0D^0\pi^+$ line shape acceptably ($\Delta=0.36$ for `Mol.1`, $-1.91$ for `Mol.2`). Both are instead **decisively eliminated by the $I=1$ constraint**: `Mol.1` predicts an unphysical near-threshold $I=1$ virtual state ($a_0^{I=1}=+70.80$ fm), and `Mol.2` ($C_1 = -23.6 < C_1^{\rm crit} = -20.38\text{ GeV}^{-2}$) binds a spurious **doubly charged isovector tetraquark $T_{cc}^{++}(D^{*+}D^+)$ at $M = 3.8788$ GeV ($E_B = 1.10$ MeV)** (plus a deep second $D^{*+}D^0$ bound pole $6.16$ MeV below $E_{\rm th1}$), directly contradicted by lattice QCD (`2411.06266`, `2504.03473`) and LHCb `Fig 5b` ($1.16 \pm 1.16$ events in $[3.876, 3.879]$ GeV vs $\sim 186$ $T_{cc}^+$ events).
2. **Scheme-, regulator-, background-, and estimator-explicit bounds on compact admixture $Z$ and short-range effective range $r_{\rm short}$:**
   - The global maximum-likelihood solution under the nominal $B_2$ background is **purely molecular ($Z_{\rm bare} = 0.000$)** with $\delta m_{\rm pole} = -376.5$ keV, $\Gamma_{\rm pole} = 54.3$ keV, $a_0 = -6.22$ fm, $r_0 = -2.53$ fm ($\chi^2_{57} = 49.6$ at unbinned parameters; real binned refit $\chi^2_{57} = 47.09/53\text{ dof}$).
   - Across **all 4 compositeness definitions**—explicit bare Fock weight $Z_{\rm bare}$, exact generalized complex-pole residue $Z_{\rm res} = 1 - \operatorname{Re}(X_{\rm mol} + X_{\rm OPE})$ (matching $Z_{\rm bare}$ to $<1.2\times 10^{-8}$ via $X_{\rm mol}+X_{\rm OPE}+Z_{\rm bare}=1$), Baru–Hanhart spectral density integral $Z_{\rm BH}(\Delta = 1\text{ MeV})$, and OPE+isospin-subtracted Weinberg/ERE $Z_W^{\rm sub}$—our **nominal $B_2$** full 3-body + OPE + lattice-$I=1$ weighted-likelihood ($2 s_W \Delta\text{NLL}_w$ at LHCb's standard thresholds $\Delta(-2\ln\mathcal{L}) = 1.0,\, 2.71,\, 3.84$; $N_{\rm GL}=96$, $\Lambda = 0.5$ GeV sharp, $s_{\rm res}=1.05$, $\Delta m_{4q}=+50$ MeV, PCHIP interpolation) upper limits are:
     - **68% CL ($\Delta=1.0$):** $Z_{\rm bare} < 0.148$, $Z_{\rm BH}(1\text{ MeV}) < 0.161$, $Z_W^{\rm sub} < 0.200$, $-r_{\rm short} < 1.61$ fm ($-r_0 < 4.14$ fm).
     - **90% CL ($\Delta=2.71$):** **$Z_{\rm bare} < 0.336$**, **$Z_{\rm BH}(1\text{ MeV}) < 0.362$**, **$Z_W^{\rm sub} < 0.409$** ($Z_W^{\rm raw} < 0.493$), **$-r_{\rm short} < 4.61$ fm** ($-r_0 < 7.14$ fm).
     - **95% CL ($\Delta=3.84$):** **$Z_{\rm bare} < 0.424$**, **$Z_{\rm BH}(1\text{ MeV}) < 0.455$**, **$Z_W^{\rm sub} < 0.495$**, **$-r_{\rm short} < 6.65$ fm** ($-r_0 < 9.18$ fm).
   - **Regulator and cutoff invariance:** Across all **9** cutoff/regulator combinations ($\Lambda \in \{0.5, 0.7, 1.0, 1.5\}$ GeV sharp; Gaussian $\Lambda \in \{0.5, 0.7, 1.0\}$ GeV; dipole $\Lambda \in \{0.7, 1.0\}$ GeV), the nominal $B_2$ 90% CL limit varies by only **$\pm 0.005$**: $Z_{\rm bare} < 0.332\text{--}0.341$ ($Z_{\rm BH} < 0.362\text{--}0.373$, $-r_{\rm short} < 4.19\text{--}4.71$ fm). It is similarly stable under $\Delta m_{4q} \in \{20, 50, 200\}$ MeV ($0.331\text{--}0.347$), free direct compact production $c_4$ ($0.339$), and lattice $I=1$ strength ($0.336\text{--}0.344$).
   - **Dominant systematic sensitivity — below-threshold three-body background $B'_{nm}$ and binned cross-checks:**
     - Under $B_2$ (which forces the non-$T_{cc}^+$ background to vanish below the $D^{*+}D^0$ threshold), two low-mass events at $3.87138$ and $3.87225$ GeV ($\sum w = 1.92$ vs $0.021$ expected) contribute half of $\Delta(-2\ln\mathcal{L})_{\rm eff}$ (`+1.40` of `+2.81` at $Z_{\rm bare}=0.345$). Including LHCb's systematic three-body non-$D^*$ phase-space background $B'_{nm} = B_n + (\Phi_{D^0D^0\pi^+}\times P_m)*\mathfrak{R}$ (`2109.01056` Eq. 2)—which reproduces LHCb's own systematic UBW limit $|g| > 5.05\ (4.23)$ GeV vs published $5.1\ (4.3)$ GeV and improves the fit by $\Delta(-2\ln\mathcal{L})_{\rm eff} \approx 6.1$—relaxes our unbinned $2 s_W \Delta\text{NLL}_w$ upper limits to **$Z_{\rm bare} < 0.526$ (90% CL) / $< 0.604$ (95% CL)** for $B'_{20}$ and **$< 0.530$ / $< 0.607$** for $B'_{21}$ (still narrower in $B_1$–$B_3$ alone: up to $0.412$ / $0.508$).
     - **Real binned profile refits** (optimizing $C_0$ and all yields directly to each binned statistic under $B_2$) yield **$Z_{\rm bare} < 0.537$ (90%) / $< 0.623$ (95%)** for bin-center Neyman $\chi^2_{57}$ ($< 0.629 / < 0.714$ bin-integrated, reflecting low-count Neyman variance bias and insensitivity to the two subthreshold events), **$Z_{\rm bare} < 0.423$ (90%) / $< 0.518$ (95%)** for 58-bin extended weighted-Poisson ($2 s_W \Delta\text{NLL}_{\rm Poiss}$, restoring the omitted empty bin $[3.8715, 3.8720)$ GeV), and **$Z_{\rm bare} < 0.346$ (90%) / $< 0.441$ (95%)** for 58-bin Bohm–Zech per-bin scaled-Poisson (`arXiv:1309.1287`).
   - **Coverage verification with calibrated 2D `sPlot` pseudo-experiments (Section 4.4):** As shown by Langenbruch (`arXiv:1911.01303`), global $s_W = \sum w / \sum w^2$ rescaling is not asymptotically exact in general, and public 1D HEPData lacks the raw $(m_{D^0_1}, m_{D^0_2})$ coordinates needed for a full analytical nuisance-parameter covariance. Using a calibrated 3-species 2D $(m_{D^0_1}, m_{D^0_2})$ `sPlot` generator matching the empirical weight distribution and mass-dependent $s_W(m)$ of `ins1915358_Fig_1_unbinned.csv` ($N_{\rm toys}=1000$ per $Z_{\rm true}$), we verify that one-sided upper-limit coverage $\mathbb{P}(Z_{\rm UL} \ge Z_{\rm true})$ for $2 s_W \Delta\text{NLL}_w$ at thresholds $2.71 / 3.84$ exceeds nominal across all tested $Z_{\rm true} \in [0, 0.611]$ and all weighting variants (static, refitted 2D yields, refitted 2D shapes, asymmetric-window shapes, and 10% 3-body background misspecification): **$99.7\% / 99.9\%$** at $Z_{\rm true}=0.344$ and **$98.4\% / 99.9\%$** at $Z_{\rm true}=0.426$ under $B_2$; **$97.7\% / 99.3\%$** at $Z_{\rm true}=0.512$ and **$96.1\% / 99.1\%$** at $Z_{\rm true}=0.611$ under $B'_{20}$ (and $\ge 91\%$ even at the asymptotic one-sided 90% threshold $\Delta = 1.64$). Because this validates a reconstructed 2D `sPlot` model rather than LHCb's unpublished 2D fit, we report the nominal $B_2$ limit ($< 0.336 / 0.424$) explicitly alongside the conservative all-background envelope ($< 0.53 / 0.61$ under $B'_{20}/B'_{21}$) and binned cross-checks ($< 0.54 / 0.62$ for Neyman $\chi^2_{57}$).
3. **Exact numerical certifications:** 3-body matrix optical theorem satisfied to **$2.45\times 10^{-15}$** (production forward theorem to **$3.89\times 10^{-16}$**); Sherman–Morrison–Woodbury exactness verified to **$1.55\times 10^{-14}$**; contour-angle independence ($\theta = 0.15$ vs $0.25$ rad) verified to **$3.34\times 10^{-7}$ keV** (sharp) and **$<5.3\times 10^{-4}$ keV** (Gaussian/dipole); Gauss–Legendre mesh convergence demonstrated across $N_{\rm GL} \in \{32, 64, 96, 128\}$ ($N_{\rm GL}=64$ vs $96$ bound shift $<0.0002$).

---

## Exact Reproduction Commands & Deliverables

1. **Main analysis pipeline** (benchmarks including UBW $B'_{20}$, unitarity/contour/convergence checks, degeneracy-lifting ablation + continuous 4-parameter Ampuku `M+C` profiling, nominal unbinned + real binned profile refits, high-$Z$ significance table, Scheme III $\beta$-sensitivity check, $C_2$ scan, and 23-variant systematics matrix; ~370 s on 1 CPU core, exit code 0, zero warnings under `-W always`):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_all.py
```

2. **2D `sPlot` pseudo-experiment coverage study** ($N_{\rm toys}=1000$ per true $Z_{\rm bare}$ across $B_2$, $B'_{20}$, 10% 3-body misspecification, and 5 weighting schemes; runs on 2 CPU cores, produces `coverage_summary.json`):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_coverage.py
```

Deliverables inside the submission folder:
- `tcc_core.py`: Core physics library (HEPData loaders, LHCb double-Gaussian resolution & Bernstein two-body $B_n$ and three-body $B'_{nm}$ phase-space backgrounds, LHCb UBW model, Ampuku analytic model, 4-channel 3-body + OPE + compact/CDD/$C_2$ LSE solver, exact Sherman–Morrison–Woodbury accelerator, Baru–Hanhart spectral density, and exact generalized Weinberg sum rule).
- `run_all.py`: End-to-end driver producing `results_summary.json` (including real binned profile refits and $B'_{20}/B'_{21}$ systematics).
- `run_coverage.py`: Verified-exact (`0.00e+00` diff vs exhaustive `L-BFGS-B`) 2D `sPlot` pseudo-experiment coverage driver producing `coverage_summary.json`.
- `results_summary.json` and `coverage_summary.json`: Complete machine-readable archives of every reported number.
- `data/`: Byte-exact local copies of all live LHCb HEPData `ins1915358` and `ins1915457` CSVs.
- `solution.md`, `result.json`, `README.md`, `ISSUE.md`, `RESPONSE.md`.

---

## 1. Data Inputs, Conventions & Benchmark Verification

### 1.1 Experimental Datasets and LHCb Detector Model

All data were downloaded directly from LHCb's official HEPData record `ins1915358` (`10.17182/hepdata.113470.v1`, Aaij et al., *Nature Commun.* **13**, 3351 (2022) [`arXiv:2109.01056`]):
- `ins1915358_Fig_1_unbinned.csv`: $867$ $D^0D^0\pi^+$ candidates in $[3.871, 3.900]$ GeV with non-$D^0$ `sPlot` weights ($\sum w = 424.10$, $\sum w^2 = 585.83$, global $s_W = \sum w / \sum w^2 = 0.7239$; local peak $[3.873, 3.877]$ GeV $s_W^{\rm peak} = 0.8775$; weight range $[-0.6346, +1.2065]$ with the characteristic 3-peak structure of a 2D $(m_{D^0_1}, m_{D^0_2})$ `sPlot` decomposition). Rebinning into 500 keV bins reproduces the 57 non-empty bins of `ins1915358_Fig_1.csv` to 5 significant digits (noting bin 1 $[3.8715, 3.8720)$ GeV is empty and omitted from the 57-bin table, while bin 3 $[3.8725, 3.8730)$ GeV contains a single negative-weight candidate $y=-0.397\pm 0.397$); rebinning into 200 keV bins on $[3.873, 3.877]$ GeV yields **19 non-empty bins**, matching Ampuku et al. (`2511.13003`).
- `ins1915358_Fig_4a.csv` ($D^0D^0$, 56 bins), `ins1915358_Fig_4b.csv` ($D^+D^0$, 46 bins), `ins1915358_Fig_3.csv` ($D^0\pi^+$, 25 bins), `ins1915358_Fig_5a.csv` ($D^+D^+$, 26 bins), and `ins1915358_Fig_5b.csv` ($D^+D^0\pi^+$, 48 bins on $[3.876, 4.020]$ GeV).

From `2109.01056` Methods, the LHCb $D^0D^0\pi^+$ mass resolution $\mathfrak{R}(\Delta m)$ is a zero-mean double Gaussian with $\alpha = 0.778$, $\sigma_1 = s_{\rm res} \times 263\text{ keV}$, $\sigma_2 = 2.413\,\sigma_1$ (nominal $s_{\rm res} = 1.05$, RMS $\approx 397.4$ keV; systematic range $s_{\rm res} \in [1.00, 1.10]$). The nominal non-$T_{cc}^+$ background is $B_n(m) = \big[\Phi_{D^{*+}D^0}(m)\sum_{k=0}^n c_k B_{k,n}(u(m))\big] * \mathfrak{R}$ ($c_k \ge 0$, nominal $n=2$). Following `2109.01056` Eq. (2) (Systematic uncertainties), we also implement LHCb's extended background family including non-$D^*$ three-body $D^0D^0\pi^+$ combinations,
$$B'_{nm}(m) = B_n(m) + \big[\Phi_{D^0D^0\pi^+}(m)\sum_{k=0}^m d_k B_{k,m}(u(m))\big] * \mathfrak{R}, \qquad d_k \ge 0,$$
where $\Phi_{D^0D^0\pi^+}(m)$ is the exact relativistic three-body phase space opening at $E_{\rm th,3b} = 2 m_{D^0} + m_{\pi^+} = 3.86925$ GeV. We use PDG masses matching `2110.13765` Eq. (13): $m_{D^0}=1.86484$, $m_{D^+}=1.86966$, $m_{D^{*0}}=2.00685$, $m_{D^{*+}}=2.01026$, $m_{\pi^+}=0.13957039$, $m_{\pi^0}=0.1349768$ GeV ($E_{\rm th1} = 3.87510$ GeV, $E_{\rm th2} = 3.87651$ GeV, $\Delta_{\rm th} = 1.41$ MeV), $g=0.57$, $f_\pi=92.1$ MeV, and PDG radiative partial widths ($\Gamma(D^{*+}\to D^+\gamma)=1.334$ keV, $\Gamma(D^{*0}\to D^0\gamma)=19.19$ keV).

We solve the globally convex extended weighted log-likelihood over unit-normalized non-negative template yields $a = (N_s, a_0, \dots, a_k) \ge 0$: $\text{NLL}_w(a) = \sum_j a_j - \sum_{i=1}^{867} w_i \ln(\sum_j a_j M_{j,i})$ using exact analytic gradients (`L-BFGS-B`, `jac=True`). Because global rescaling $\Delta(-2\ln\mathcal{L})_{\rm eff} = 2 s_W \Delta\text{NLL}_w$ ($s_W = 0.7239$) is **not in general asymptotically exact** for `sPlot`-weighted fits (Langenbruch `arXiv:1911.01303`), we do **not** assume it is conservative a priori; instead, we directly evaluate its empirical coverage alongside unscaled $2\Delta\text{NLL}_w$ and real binned fits using calibrated 2D `sPlot` pseudo-experiments in Section 4.4.

### 1.2 Benchmark 1A: LHCb Unitarised Breit–Wigner (`2109.01056`)

Implementing `2109.01056` Eqs. (35)–(79) with exact relativistic Dalitz integrals and once-subtracted dispersion relation $\xi(s)$ on the 867 unbinned events reproduces LHCb's published benchmark accurately—including both the statistical-only ($B_2$) and systematic ($B'_{20}$) lower limits on $|g|$:

| $|g|$ [GeV] | $\delta m_U$ [keV] | $\delta m_{\rm pole}$ [keV] | $\Gamma_{\rm pole}$ [keV] | $a$ [fm] | $r_g$ [fm] | $Z_W^{\rm LHCb}$ | $\Delta(-2\ln\mathcal{L})_{\rm eff}$ ($B_2$) | $2\Delta\text{NLL}_w$ ($B_2$) | $\chi^2_{57}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $50.0$ (baseline) | $-366.1$ | $-366.5$ | $42.1$ | $-6.97+1.78i$ | $-0.12$ | $0.017$ | $0.00$ | $0.00$ | $50.38$ |
| $10.0$ | $-362.1$ | $-362.2$ | $33.3$ | $-5.98+1.28i$ | $-3.04$ | $0.269$ | $1.73$ | $2.40$ | $51.05$ |
| $7.7$ (LHCb 90% stat) | $-359.4$ | $-359.5$ | $29.1$ | $-5.43+1.05i$ | $-5.13$ | $0.364$ | $2.77$ | $3.83$ | $51.55$ |
| $6.2$ (LHCb 95% stat) | $-356.3$ | $-356.3$ | $24.9$ | $-4.84+0.83i$ | $-7.91$ | $0.447$ | $4.00$ | $5.53$ | $52.22$ |
| $5.1$ (LHCb 90% syst) | $-353.5$ | $-353.5$ | $20.8$ | $-4.20+0.62i$ | $-11.69$ | $0.521$ | $5.49$ | $7.59$ | $53.14$ |
| $4.3$ (LHCb 95% syst) | $-350.1$ | $-350.1$ | $17.3$ | $-3.62+0.46i$ | $-16.44$ | $0.582$ | $7.10$ | $9.80$ | $54.19$ |
| $3.0$ | $-343.0$ | $-343.0$ | $10.7$ | $-2.39+0.20i$ | $-33.78$ | $0.694$ | $11.07$ | $15.30$ | $56.89$ |

With nominal $B_2$, our profile yields statistical-only limits **$|g| > 7.80\ (6.35)$ GeV** at 90% (95%) CL (LHCb published $7.7\ (6.2)$ GeV from $-\Delta\ln\mathcal{L}=1.35\ (1.92)$). Switching to LHCb's three-body background **$B'_{20}$** yields **$|g| > 5.05\ (4.23)$ GeV** at 90% (95%) CL, matching LHCb's systematic-inclusive limits **$|g| > 5.1\ (4.3)$ GeV** to $0.4\text{--}0.7\%$ and demonstrating that the below-threshold three-body background $\Phi_{D^0D^0\pi^+}$ is the dominant systematic driver of LHCb's coupling limit.

### 1.3 Benchmark 1B: Ampuku, Yamaguchi & Harada (`2511.13003` Table 2)

Implementing `2511.13003` Eqs. (4)–(9) with sharp cutoff $\Lambda = 0.50$ GeV and $\Gamma_{D^{*0}} = 56.2$ keV on the 19 non-empty 200 keV bins in $[3.873, 3.877]$ GeV reproduces all three Table 2 solutions:

| Solution (`2511.13003`) | $(\beta/\alpha, C_0, C_1, g_0, m_{4q})$ | Pole $\delta E - i\Gamma/2$ [keV] | $\Gamma_{\rm pole}$ [keV] | Our $\chi^2_{19}$ | Published $\chi^2_{19}$ |
|---|---|---:|---:|---:|---:|
| `M+C` | $(0.29, -1.38, -0.31, 0.14, 3.8757)$ | $-298.6 - 3.1i$ | **$6.2$** | $18.53$ | $15.0$ |
| `Mol.1` | $(0.058, -22.9, -20.2, 0, -)$ | $-349.7 - 40.5i$ | $80.9$ | $16.41$ | $16.0$ |
| `Mol.2` | $(0.93, -29.5, -23.6, 0, -)$ | $-351.9 - 34.5i$ | $69.1$ | $14.79$ | $15.9$ |

### 1.4 Benchmark 1C: Du et al. (`2110.13765` Schemes I–III, Tables 2–4)

Solving our 4-channel momentum-space LSE (`tcc_core.py`, $N_{\rm GL}=96$, $\Lambda=0.5$ GeV sharp, $\theta=0.20$ rad) at Du et al.'s Table 1 couplings $v_0 \in \{-23.34, -22.88, -5.04\}\text{ GeV}^{-2}$ reproduces Schemes I–III poles, couplings, compositeness, and ERE parameters:

| Scheme | $v_0$ [$\text{GeV}^{-2}$] | Our Pole [keV] | Du Table 2 [keV] | $g_1$ [GeV] (Du) | $g_2$ [GeV] (Du) | $X_1(S)$ | $X_2(S)$ | $X_{\rm OPE}$ | Sum-rule err | $a_{\rm phys}$ [fm] (Du) | $a_0$ [fm] (Du) | $r_0$ [fm] (Du) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| I | $-23.34$ | $-370.74 - 37.56i$ | $-368 - 37i$ | $1.027 - 0.002i$ | $-1.027 + 0.002i$ | $0.7055$ | $0.2945$ | $0.0000$ | $9.8\times 10^{-9}$ | $-7.34+1.96i$ ($-7.38+1.96i$) | $-6.28-0.05i$ ($-6.31+0.05i$) | $-2.56$ ($-2.78$) |
| II | $-22.88$ | $-330.80 - 17.62i$ | $-333 - 18i$ | $1.003 - 0.010i$ | $-1.003 + 0.010i$ | $0.7140$ | $0.2860$ | $0.0000$ | $1.2\times 10^{-8}$ | $-8.02+1.90i$ ($-8.00+1.88i$) | $-6.67-0.33i$ ($-6.64-0.10i$) | $-2.60$ ($-2.80$) |
| III | $-5.04$ | $-358.29 - 28.18i$ | $-356 - 28i$ | $1.033 - 0.006i$ ($1.03-0.01i$) | $-0.992 + 0.014i$ ($-0.99+0.01i$) | $0.7039$ | $0.2522$ | $0.0206$ | $1.1\times 10^{-8}$ | $-7.88+1.66i$ ($-7.76+2.44i$) | $-6.55-0.41i$ ($-6.72-0.10i$) | $-2.14$ ($-2.40\pm 0.85$) |

*Note on $r_0$ definition:* Evaluating $r_0$ via the exact pole–threshold identity $r_0 = \operatorname{Re}\big[2(i k_p - 1/a_0)/k_p^2\big]$ with $M_{\rm bp} = E_{\rm th1} - \frac{i}{2}\Gamma_c(M_{\rm bp},0)$ (cross-checked against the pole-residue identity $r_0^{\rm (res)} = -2.13$ fm in Scheme III) avoids the nearby 3-body OPE branch point ($|k_{\rm lhc}| \approx 20.2$ MeV), converges to 6 digits in $N_{\rm GL}$, and cancels identically in $r_{\rm short} = r_0 - r_0^{\rm mol}(\Lambda)$.

---

## 2. Full Dynamical Coupled-Channel 3-Body LSE: Unitarity, Contour Independence & Convergence

### 2.1 Dynamical Formulation & Exact Generalized Sum Rule

We solve the coupled-channel LSE in the 4-channel particle basis $\{D^{*+}D^0(S),\, D^{*0}D^+(S),\, D^{*+}D^0(D),\, D^{*0}D^+(D)\}$:
$$T_{\alpha\gamma}(M,p,p') = V_{\alpha\gamma}(M,p,p') - \sum_{\beta=1}^4 \int_{\mathcal{C}} \frac{q^2\,dq}{2\pi^2}\, V_{\alpha\beta}(M,p,q)\, G_\beta(M,q)\, T_{\beta\gamma}(M,q,p'),$$
with $V = V_{\rm SR} + V_{\rm OPE}(M,p,p')$, where $V_{\rm OPE}$ is the full TOPT $u$-channel $S+D$-wave one-pion exchange matrix (`2110.13765` Eqs. 16–20) regulated by $f_{\rm reg}(p)f_{\rm reg}(p')$ for smooth regulators (`gaussian`: $e^{-(p/\Lambda)^2}$; `dipole`: $(1+p^2/\Lambda^2)^{-1}$) or sharp cutoff $q\le\Lambda$, and
$$V_{\rm SR}^{I=0}(M,p,p') = \left[C_0 + C_2(p^2+p'^2) + \frac{g_0^2}{M - m_{4q}}\right] f_{\rm reg}(p) f_{\rm reg}(p'), \qquad V_{\rm SR}^{I=1}(p,p') = C_1 f_{\rm reg}(p) f_{\rm reg}(p').$$
Using the exact homogeneous vertex equation $|\Gamma\rangle = -V(M_p)G(M_p)|\Gamma\rangle$ extracted via an 8-point Cauchy circle around $M_p$, the residue normalization satisfies the **exact generalized Weinberg–Gamermann–Hyodo sum rule**:
$$\underbrace{\sum_{\alpha=1}^4 \int_{\mathcal{C}} \frac{q^2\,dq}{2\pi^2}\,\Gamma_\alpha(q)^2 \frac{\partial G_\alpha}{\partial M}\bigg|_{M_p}}_{X_{\rm mol}} \;\underbrace{- \langle\psi|\frac{\partial V_{\rm OPE}}{\partial M}\bigg|_{M_p}|\psi\rangle}_{X_{\rm OPE}} \;+\; \underbrace{\frac{\langle v_c|\psi\rangle^2}{(M_p - m_{4q})^2}}_{Z_{\rm bare}} = 1 + 0i,$$
verified to $|X_{\rm mol} + X_{\rm OPE} + Z_{\rm bare} - 1| < 1.2\times 10^{-8}$ at every pole. Our exact Sherman–Morrison–Woodbury reduction (`FastWoodburyLSE`) reproduces the dense $4N\times 4N$ LSE to **$1.55\times 10^{-14}$**.

### 2.2 Exact 3-Body Unitarity & Contour-Angle Independence

1. **Exact 3-body matrix optical theorem** ($M = E_{\rm th1} - 0.5$ MeV, $\Gamma_{\rm rad}=0$, $\theta=0$, $N_{\rm GL}=64$): relative error **$2.45\times 10^{-15}$** (production forward optical theorem: **$3.89\times 10^{-16}$**).
2. **Contour-angle independence** ($\theta = 0.15$ vs $0.25$ rad, $N_{\rm GL} = 96$):

| Regulator & Cutoff | $C_0$ [$\text{GeV}^{-2}$] | $\delta E(\theta=0.15)$ [keV] | $\Gamma(\theta=0.15)$ [keV] | $|M_{\rm pole}(0.15) - M_{\rm pole}(0.25)|$ [keV] |
|---|---:|---:|---:|---:|
| Sharp, $\Lambda = 0.5$ GeV | $-5.047$ | $-361.04$ | $56.21$ | **$3.34\times 10^{-7}$** |
| Sharp, $\Lambda = 1.0$ GeV | $+15.855$ | $-361.08$ | $57.41$ | **$2.53\times 10^{-5}$** |
| Gaussian, $\Lambda = 0.5$ GeV | $-23.304$ | $-361.20$ | $60.31$ | **$5.29\times 10^{-4}$** |
| Gaussian, $\Lambda = 0.7$ GeV | $-7.931$ | $-361.12$ | $58.19$ | **$5.15\times 10^{-4}$** |
| Gaussian, $\Lambda = 1.0$ GeV | $+4.339$ | $-361.08$ | $57.18$ | **$5.09\times 10^{-4}$** |
| Dipole, $\Lambda = 0.7$ GeV | $+1.617$ | $-361.11$ | $58.02$ | **$5.14\times 10^{-4}$** |
| Dipole, $\Lambda = 1.0$ GeV | $+12.948$ | $-361.09$ | $57.47$ | **$5.15\times 10^{-4}$** |

### 2.3 Gauss–Legendre Mesh Convergence ($N_{\rm GL} = 32, 64, 96, 128$)

| Mode | $N_{\rm GL}$ | $\delta E$ [keV] | $\Gamma_{\rm pole}$ [keV] | $X_{\rm mol}$ | $X_{\rm OPE}$ | $Z_{\rm bare}$ | Sum-rule err | $\operatorname{Re} a_0$ [fm] | $r_0$ [fm] |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Pure Mol. | $32$ | $-358.293986$ | $56.370086$ | $0.979421$ | $0.020579$ | $0.000000$ | $1.06\times 10^{-8}$ | $-6.55068$ | $-2.12042$ |
| Pure Mol. | $64$ | $-358.292795$ | $56.369567$ | $0.979420$ | $0.020580$ | $0.000000$ | $1.05\times 10^{-8}$ | $-6.54868$ | $-2.13453$ |
| Pure Mol. | **$96$** | **$-358.292795$** | **$56.369575$** | **$0.979420$** | **$0.020580$** | **$0.000000$** | **$1.05\times 10^{-8}$** | **$-6.54764$** | **$-2.13703$** |
| Pure Mol. | $128$ | $-358.292795$ | $56.369575$ | $0.979420$ | $0.020580$ | $0.000000$ | $1.06\times 10^{-8}$ | $-6.54769$ | $-2.13689$ |
| Hybrid | $32$ | $-360.000777$ | $37.387946$ | $0.650871$ | $0.013671$ | $0.335458$ | $7.89\times 10^{-9}$ | $-5.12775$ | $-6.73672$ |
| Hybrid | $64$ | $-360.000001$ | $37.387560$ | $0.650869$ | $0.013672$ | $0.335459$ | $7.83\times 10^{-9}$ | $-5.12405$ | $-6.76741$ |
| Hybrid | **$96$** | **$-360.000000$** | **$37.387565$** | **$0.650869$** | **$0.013672$** | **$0.335459$** | **$7.81\times 10^{-9}$** | **$-5.12326$** | **$-6.77028$** |
| Hybrid | $128$ | $-360.000000$ | $37.387565$ | $0.650869$ | $0.013672$ | $0.335459$ | $7.84\times 10^{-9}$ | $-5.12331$ | $-6.77008$ |

---

## 3. Systematic Lifting of the Ampuku et al. (`2511.13003`) 3-Solution Degeneracy

| Model / Step | $\chi^2_{19}$ | $\Delta(-2\ln\mathcal{L})_{\rm eff}$ (867 ev, $B_2$) | $\chi^2_{57}$ | $\chi^2_{4a}$ ($D^0D^0$) | $\chi^2_{4b}$ ($D^+D^0$) | $\Gamma_{\rm pole}$ [keV] | $Z_{\rm bare}$ | $I=1$ ($D^{*+}D^+$) Status |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `Ampuku M+C` (Table 2 fixed, $\beta=+0.29$, $-311$ keV) | $18.35$ | $168.12$ | $151.9$ | $78.2$ | $30.5$ | $6.1$ | $0.920$ | Unbound ($a_0^{I=1}=+0.01$ fm) |
| `Ampuku M+C` (Table 2 fixed, refit $m_{4q}$ only) | $23.64$ | $161.47$ | $148.1$ | $79.2$ | $30.8$ | $7.2$ | $0.906$ | Unbound ($a_0^{I=1}=+0.01$ fm) |
| `Ampuku Mol.1` (Table 2 fixed, $C_1=-20.2$; refit $\Delta=0.36$) | $16.39$ | $10.59$ | $61.0$ | $78.7$ | $30.4$ | $80.8$ | $0.000$ | **Unphysical virtual $a_0^{I=1}=+70.80$ fm** |
| `Ampuku Mol.2` (Table 2 fixed, $C_1=-23.6$; refit $\Delta=-1.91$) | $14.82$ | $2.30$ | $49.7$ | $78.7$ | $30.3$ | $68.6$ | $0.000$ | **BOUND $T_{cc}^{++}$ at $3.8788$ GeV ($E_B=1.10$ MeV)** |
| Step (i): Phys. Mol. Scheme I ($C_1=0$, $\beta=-1$) | $16.30$ | $0.00$ | $49.6$ | $78.2$ | $30.2$ | $74.9$ | $0.000$ | Unbound ($a_0^{I=1}=0.00$ fm) |
| Step (ii): Phys. Mol. Scheme I + Lattice $I=1$ | $16.27$ | $0.02$ | $49.5$ | $78.2$ | $30.2$ | $74.2$ | $0.000$ | Repulsive ($a_0^{I=1}=-0.41$ fm) |
| Step (iii): Full 3-body + $S+D$ OPE ($C_1=0$) | $15.34$ | $0.79$ | $49.5$ | $78.2$ | $30.2$ | $55.2$ | $0.000$ | Unbound ($a_0^{I=1}=0.00$ fm) |
| **Step (iii): Full 3-body + OPE + Lattice $I=1$** | **$15.56$** | **$1.06$** | **$49.6$** | **$78.3$** | **$30.3$** | **$54.3$** | **$0.000$** | **Repulsive ($a_0^{I=1}=-0.41$ fm)** |
| **Step (iii) Compact-dom. refit ($Z=0.892$, $\beta=-1$)** | **$27.59$** | **$17.85$ ($\Delta=+16.79$)** | **$60.1$** | **$78.3$** | **$30.4$** | **$6.1$** | **$0.892$** | Repulsive ($a_0^{I=1}=-0.41$ fm) |

### 3.1 Full 4-Parameter Profiling of the Ampuku `M+C` Branch ($(C_0, g_0, m_{4q}, \beta)$ with $C_1=-0.31$)

The values $\Delta(-2\ln\mathcal{L})_{\rm eff} = 168.12$ and $161.47$ above apply **only** when $(C_0, C_1, g_0, \beta)$ are held fixed at Ampuku et al.'s rounded Table 2 values (refitting only $m_{4q}$ shifts the pole to $-203.9$ keV). Physically, in Ampuku's production amplitude $K_{t,u}(M) = \alpha(1 + G_1 T_{11}) + \beta G_2 T_{12}$, keeping $\beta/\alpha = +0.29$ with small $g_0 = 0.14$ leaves $94\%$ of the normalized signal template in the non-resonant tree-level continuum above $3.877$ GeV (only $N_{\rm pk}\approx 21$ events in the peak).

Holding $C_1 = -0.31$ and **profiling all four remaining parameters $(C_0, g_0, m_{4q}, \beta)$** in the Scheme I model yields a qualitatively different picture:
- **Unconstrained $Z_{\rm bare}$:** Because $V_{I=0}(M) = C_0 + g_0^2/(M-m_{4q})$ contains the pure-molecular limit ($g_0 \to 0$, $C_0 \to -23.40\text{ GeV}^{-2}$), profiling $(C_0, g_0, m_{4q}, \beta)$ without constraining $Z_{\rm bare}$ smoothly exits the compact-dominated `M+C` branch and collapses onto the molecular minimum ($Z_{\rm bare} = 0.000$, $\beta = -0.75$, $\Delta = -0.03$ vs $\beta=-1$).
- **Fixed compact-dominated `M+C` branch ($Z_{\rm bare} = 0.90$ [$\Gamma_{\rm pole}\approx 7.5\text{--}7.6$ keV] and Table 2's $Z_{\rm bare} = 0.92$ [$\Gamma_{\rm pole}\approx 6.0\text{--}6.1$ keV]):** Profiling $(C_0, g_0, m_{4q}, \beta)$ over $\Delta m_{4q} \in [0.5, 100]$ MeV (with exact algebraic pole/compositeness matching verified against the 96-point LSE to $<0.01$ keV and $<10^{-5}$ in $Z$) yields the following dependence on the restriction placed on $\beta = P_2/P_1$, background model, and estimator (`results_summary.json["ampuku_mc_full_profile"]`):

| Restriction on $\beta = P_2/P_1$ | $Z_{\rm bare}$ | $B_2$ unb. $2s_W\Delta\text{NLL}_w$ ($\Delta$/$\sigma$, $\beta_{\rm opt}$, $\Delta m_{4q}$) | $B'_{20}$ unb. $2s_W\Delta\text{NLL}_w$ ($\Delta$/$\sigma$, $\beta_{\rm opt}$) | $B'_{21}$ unb. $2s_W\Delta\text{NLL}_w$ ($\Delta$/$\sigma$, $\beta_{\rm opt}$) | $B_2$ refit Neyman $\chi^2_{57}$ ($\Delta$/$\sigma$, $\beta_{\rm opt}$) |
|---|---:|---|---|---|---|
| Fixed Table 2 ($\beta = +0.29$) | $0.90$ / $0.92$ | $68.96$ ($8.3\sigma$) / $86.16$ ($9.3\sigma$), $100$ MeV | $73.44$ ($8.6\sigma$) / $90.64$ ($9.5\sigma$) | $72.98$ ($8.5\sigma$) / $89.97$ ($9.5\sigma$) | $47.10$ ($6.9\sigma$) / $54.62$ ($7.4\sigma$) |
| $\beta \in [0, 1]$, near-th. ($\Delta m_{4q}\le 2$ MeV) | $0.90$ / $0.92$ | $45.02$ ($6.7\sigma$) / $48.81$ ($7.0\sigma$), $\beta=0.00$, $2$ MeV | — | — | — |
| $\beta \in [0, 1]$, free $\Delta m_{4q} \le 100$ MeV | $0.90$ / $0.92$ | $22.26$ ($4.7\sigma$) / $25.36$ ($5.0\sigma$), $\beta=0.00$, $100$ MeV | $23.04$ ($4.8\sigma$) / $28.05$ ($5.3\sigma$), $\beta=0.00$ | $23.04$ ($4.8\sigma$) / $27.69$ ($5.3\sigma$), $\beta=0.00$ | $13.91$ ($3.7\sigma$) / $16.69$ ($4.1\sigma$), $\beta=0.00$ |
| Pure isoscalar $I=0$ ($\beta = -1$) | $0.90$ / $0.92$ | $16.73$ ($4.1\sigma$) / $17.94$ ($4.2\sigma$), $100$ MeV | $10.16$ ($3.2\sigma$) / $10.97$ ($3.3\sigma$) | $10.12$ ($3.2\sigma$) / $10.96$ ($3.3\sigma$) | $8.44$ ($2.9\sigma$) / $9.02$ ($3.0\sigma$) |
| Bounded $\beta \in [-1.5, 1.5]$, $\Delta m_{4q}\le 2$ MeV | $0.90$ / $0.92$ | $17.13$ ($4.1\sigma$) / $17.93$ ($4.2\sigma$), $\beta=-1.50$, $2$ MeV | — | — | — |
| Bounded $\beta \in [-1.5, 1.5]$, free $\Delta m_{4q}$ | $0.90$ / $0.92$ | $16.39$ ($4.1\sigma$) / $17.68$ ($4.2\sigma$), $\beta=-1.50$, $10$ MeV | $9.09$ ($3.0\sigma$) / $9.87$ ($3.1\sigma$), $\beta=-1.50$ | $8.91$ ($3.0\sigma$) / $9.72$ ($3.1\sigma$), $\beta=-1.50$ | $7.48$ ($2.7\sigma$) / $8.04$ ($2.8\sigma$), $\beta=-1.50$ |
| Unrestricted $\beta \in (-\infty, \infty)$ (incl. $\beta \ge 0$) | $0.90$ / $0.92$ | **$9.25$ ($3.0\sigma$) / $10.17$ ($3.2\sigma$)**, $\beta=+3.06/+3.27$, $0.69/0.48$ MeV | **$6.42$ ($2.5\sigma$) / $7.54$ ($2.7\sigma$)**, $\beta=+4.04/+4.39$ | **$4.37$ ($2.1\sigma$) / $5.68$ ($2.4\sigma$)**, $\beta=+3.15/+3.37$ | **$2.81$ ($1.7\sigma$) / $3.77$ ($1.9\sigma$)**, $\beta=+3.10/+3.33$ |

*Physical interpretation of the $\beta$ restriction and reworded degeneracy conclusion:*
1. **Why $\beta$ matters so strongly:** In the particle basis with $I=0$ proportional to $(1,-1)/\sqrt{2}$, the isospin decomposition of the source is $P_{I=0}=(1-\beta)/\sqrt{2}$ and $P_{I=1}=(1+\beta)/\sqrt{2}$. Restricting $\beta \in [0, 1]$ (the positive sub-unity range of Ampuku Table 2) forces destructive interference between the $D^{*+}D^0$ and $D^{*0}D^+$ pole residues and pushes the fit to $\beta = 0$ ($\Delta = 22.3\text{--}25.4$ under $B_2$; $45.0\text{--}48.8$ when $\Delta m_{4q} \le 2$ MeV). Allowing negative $\beta$ around the pure isoscalar source ($\beta = -1$, or bounded $|\beta| \le 1.5$ where $|P_{I=1}/P_{I=0}| \le 0.20$) reduces the exclusion under $B_2$ to **$\Delta = 16.4\text{--}17.9$ ($4.1\text{--}4.2\sigma$, pole $-343$ to $-355$ keV, $\Gamma = 6.0\text{--}7.5$ keV)**, and to **$8.9\text{--}11.0$ ($3.0\text{--}3.3\sigma$)** under $B'_{20}/B'_{21}$ (or $7.5\text{--}9.0$, $2.7\text{--}3.0\sigma$, in refitted Neyman $\chi^2_{57}$).
2. **Unrestricted $\beta$ ($\beta > 1$):** If $\beta$ is completely unrestricted (including unbounded $\beta \ge 0$), continuous 3D refinement over $(\delta E, \Delta m_{4q}, \beta)$ locates a smooth global minimum at a near-threshold bare mass ($\Delta m_{4q} = 0.41\text{--}0.71$ MeV; moving $\Delta m_{4q}$ below $+0.4$ MeV rapidly worsens $\Delta$ to $>100$) with **$\beta = +3.06\text{--}4.39$**, where constructive Fano interference between the tree-level continuum and $\beta G_2 T_{12}$ fills the $[3.8755, 3.8775]$ GeV shoulder and absorbs most of the non-resonant background ($N_s \approx 364$ out of $424$ weighted events under $B_2$). This weakens the `M+C` tension to **$3.0\text{--}3.2\sigma$ under $B_2$**, **$2.1\text{--}2.7\sigma$ under $B'_{20}/B'_{21}$**, and **$1.7\text{--}1.9\sigma$ in refitted Neyman $\chi^2_{57}$** (cross-checked directly against Ampuku's relativistic Eq. (9): $\Delta = 10.12$ vs $9.28$ at $\beta = +3.17$, $Z=0.90$, $\Delta m_{4q}=0.8$ MeV). However, $\beta \approx +3.1\text{--}4.4$ requires extreme prompt isospin violation ($|P_2/P_1|^2 = \beta^2 \approx 9\text{--}19$ and $|P_{I=1}/P_{I=0}| \approx 1.6\text{--}2.0$, dominated by $I=1$ production despite the $1.41$ MeV threshold splitting).
3. **Updated degeneracy conclusion:** On the full 867-event LHCb dataset, **both `Mol.1` and `Mol.2` remain compatible with the $D^0D^0\pi^+$ line shape once $(C_0, \beta)$ are refitted** ($\Delta = 0.36$ and $-1.91$), and are **decisively ruled out by the $I=1$ constraint** (lattice QCD repulsion + LHCb `Fig 5b`). The compact-dominated **`M+C` branch ($Z_{\rm bare} = 0.90\text{--}0.92$) is still disfavored, but far less strongly than the fixed-Table-2 values $168/161$ indicate**: once $(C_0, g_0, m_{4q}, \beta)$ are profiled, its exclusion is $\approx 4.1\text{--}4.2\sigma$ under nominal $B_2$ with physically isoscalar/near-isoscalar production ($\beta = -1$ or $|\beta| \le 1.5$), weakening to $\approx 3.0\text{--}3.3\sigma$ under $B'_{20}/B'_{21}$ and to $2.1\text{--}3.2\sigma$ ($1.7\text{--}1.9\sigma$ in binned Neyman $\chi^2_{57}$) if extreme prompt isospin violation ($\beta \approx +3.1\text{--}4.4$) is allowed.

---

## 4. Profile-Likelihood Bounds, Real Binned Cross-Checks & 2D `sPlot` Coverage Verification

### 4.1 Parametrization & Four Compositeness Definitions

We write $V_{\rm SR}^{I=0}(M) = C_0 + g_0^2/(M-m_{4q})$ with $m_{4q} = E_{\rm th1} + \Delta m_{4q}$ (nominal $\Delta m_{4q}=+50$ MeV), scan $\lambda_Z = g_0^2/(m_{4q}-M_{\rm ref})^2 \in [0, 20000]\text{ GeV}^{-3}$, and profile $C_0$ plus all template yields $(N_s, a_0, \dots, a_k) \ge 0$ at every point. At every scan point we evaluate: (1) explicit bare Fock weight $Z_{\rm bare}$, (2) exact complex-pole residue $Z_{\rm res} = 1 - \operatorname{Re}(X_{\rm mol} + X_{\rm OPE})$ (equal to $Z_{\rm bare}$ to $<10^{-8}$), (3) Baru–Hanhart spectral density integral $Z_{\rm BH}(\Delta)$, and (4) OPE+isospin-subtracted Weinberg/ERE $Z_W^{\rm sub} = 1 - (1 + 2|r_{\rm short}/\operatorname{Re} a_0|)^{-1/2}$ with $r_{\rm short} = r_0 - r_0^{\rm mol}(\Lambda)$ (separating out $\Delta r_{\rm IB} = -3.781$ fm and finite-range OPE+regulator range $+1.25$ fm at $\Lambda=0.5$ GeV sharp).

### 4.2 Nominal Unbinned Scan & True Binned Profile Refits ($N_{\rm GL}=96$, $\Lambda=0.5$ GeV sharp, $B_2$)

| $\lambda_Z$ [$\text{GeV}^{-3}$] | $Z_{\rm bare}$ | $Z_{\rm BH}(1.0)$ | $Z_W^{\rm sub}$ ($Z_W^{\rm raw}$) | $\delta m_p$ [keV] | $\Gamma_p$ [keV] | $r_{\rm short}$ [fm] | $2 s_W \Delta\text{NLL}_w$ | $2\Delta\text{NLL}_w$ | $\Delta\chi^2_{57,\rm refit}$ | $\Delta\text{Poiss}_{58,s_W}$ | $\Delta\text{Poiss}_{58,\rm BZ}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $0$ | $0.000$ | $0.000$ | $0.000$ ($0.257$) | $-376.5$ | $54.3$ | $0.00$ | **$0.00$** | $0.00$ | $0.00$ | $0.00$ | $0.00$ |
| $50$ | $0.022$ | $0.024$ | $0.032$ ($0.273$) | $-376.2$ | $53.1$ | $-0.21$ | $0.13$ | $0.18$ | $0.03$ | $0.10$ | $0.14$ |
| $150$ | $0.062$ | $0.068$ | $0.089$ ($0.301$) | $-375.5$ | $50.9$ | $-0.62$ | $0.39$ | $0.54$ | $0.10$ | $0.29$ | $0.41$ |
| $300$ | $0.117$ | $0.127$ | $0.161$ ($0.339$) | $-374.5$ | $48.0$ | $-1.23$ | $0.77$ | $1.07$ | $0.21$ | $0.56$ | $0.79$ |
| $500$ | $0.180$ | $0.196$ | $0.240$ ($0.384$) | $-373.2$ | $44.6$ | $-2.04$ | $1.25$ | $1.72$ | $0.36$ | $0.89$ | $1.25$ |
| $800$ | $0.260$ | $0.282$ | $0.330$ ($0.440$) | $-371.3$ | $40.3$ | $-3.23$ | $1.93$ | $2.66$ | $0.62$ | $1.36$ | $1.88$ |
| $1200$ | $0.345$ | $0.372$ | $0.418$ ($0.499$) | $-369.0$ | $35.8$ | $-4.81$ | $2.81$ | $3.88$ | $1.03$ | $1.98$ | $2.69$ |
| $1700$ | $0.427$ | $0.458$ | $0.498$ ($0.556$) | $-366.2$ | $31.4$ | $-6.73$ | $3.88$ | $5.36$ | $1.59$ | $2.75$ | $3.66$ |
| $2400$ | $0.512$ | $0.546$ | $0.575$ ($0.616$) | $-362.6$ | $26.9$ | $-9.34$ | $5.28$ | $7.29$ | $2.38$ | $3.75$ | $4.90$ |
| $3600$ | $0.610$ | $0.646$ | $0.659$ ($0.684$) | $-357.3$ | $21.6$ | $-13.64$ | $7.33$ | $10.13$ | $3.60$ | $5.26$ | $6.73$ |
| $6000$ | $0.722$ | $0.757$ | $0.749$ ($0.762$) | $-350.0$ | $15.5$ | $-21.60$ | $10.35$ | $14.29$ | $5.39$ | $7.51$ | $9.41$ |
| $12000$ | $0.837$ | $0.865$ | $0.838$ ($0.843$) | $-341.8$ | $9.2$ | $-38.33$ | $14.43$ | $19.93$ | $7.67$ | $10.63$ | $13.12$ |
| $20000$ | $0.895$ | $0.915$ | $0.881$ ($0.883$) | $-338.1$ | $5.9$ | $-55.44$ | $16.95$ | $23.41$ | $8.95$ | $12.62$ | $15.49$ |

**Summary of 68% ($\Delta=1.0$), 90% ($\Delta=2.71$), and 95% ($\Delta=3.84$) upper limits across unbinned and true binned estimators (nominal $B_2$, plus $B'_{20}$ unbinned comparison):**

| Estimator & Background | 68% CL $Z_{\rm bare}$ | 90% CL $Z_{\rm bare}$ | 95% CL $Z_{\rm bare}$ | 90% CL $Z_{\rm BH}(1)$ | 90% CL $Z_W^{\rm sub}$ | 90% CL $-r_{\rm short}$ [fm] |
|---|---:|---:|---:|---:|---:|---:|
| **Unbinned $2 s_W \Delta\text{NLL}_w$ ($B_2$, nominal)** | **$< 0.148$** | **$< 0.336$** | **$< 0.424$** | **$< 0.362$** | **$< 0.409$** | **$< 4.61$** |
| Unbinned unscaled $2\Delta\text{NLL}_w$ ($B_2$) | $< 0.110$ | $< 0.263$ | $< 0.342$ | $< 0.285$ | $< 0.333$ | $< 3.29$ |
| **Unbinned $2 s_W \Delta\text{NLL}_w$ ($B'_{20}$, LHCb 3-body bg)** | **$< 0.348$** | **$< 0.526$** | **$< 0.604$** | **$< 0.564$** | **$< 0.588$** | **$< 10.00$** |
| Real refit 58-bin Bohm–Zech scaled-Poisson ($B_2$) | $< 0.147$ | $< 0.346$ | $< 0.441$ | $< 0.373$ | $< 0.420$ | $< 4.83$ |
| Real refit 58-bin extended weighted-Poisson $s_W$ ($B_2$) | $< 0.199$ | $< 0.423$ | $< 0.518$ | $< 0.454$ | $< 0.494$ | $< 6.62$ |
| Real refit 57-bin Neyman $\chi^2_{57}$, bin-center ($B_2$) | $< 0.337$ | $< 0.537$ | $< 0.623$ | $< 0.576$ | $< 0.600$ | $< 10.45$ |
| Real refit 57-bin Neyman $\chi^2_{57}$, bin-integrated ($B_2$) | $< 0.440$ | $< 0.629$ | $< 0.714$ | $< 0.669$ | $< 0.678$ | $< 14.95$ |

**High-$Z_{\rm bare}$ exclusion significance by $Z_{\rm bare}$, background, and estimator** (full 4-channel 3-body + OPE + lattice-$I=1$ model, $N_{\rm GL}=96$, $\Lambda=0.5$ GeV sharp, $\Delta m_{4q}=+50$ MeV, pure isoscalar source $\beta=-1$, PCHIP-interpolated with an extra $\lambda_Z = 30000\text{ GeV}^{-3}$ anchor at $Z_{\rm bare}=0.928$; `results_summary.json["high_Z_significance"]`):

| Estimator & Background | $\Delta$ ($\sqrt{\Delta}\,\sigma$) at $Z_{\rm bare}=0.77$ | $\Delta$ ($\sqrt{\Delta}\,\sigma$) at $Z_{\rm bare}=0.85$ | $\Delta$ ($\sqrt{\Delta}\,\sigma$) at $Z_{\rm bare}=0.90$ | $\Delta$ ($\sqrt{\Delta}\,\sigma$) at $Z_{\rm bare}=0.92$ | $Z_{\rm bare}$ at $4.0\sigma$ ($\Delta=16$) |
|---|---:|---:|---:|---:|---:|
| **Unbinned $2 s_W \Delta\text{NLL}_w$ ($B_2$, nominal)** | $11.93$ ($3.5\sigma$) | **$14.94$ ($3.9\sigma$)** | **$17.17$ ($4.1\sigma$)** | $18.16$ ($4.3\sigma$) | **$0.875$** |
| Unbinned raw $2\Delta\text{NLL}_w$ ($B_2$) | $16.47$ ($4.1\sigma$) | $20.63$ ($4.5\sigma$) | $23.71$ ($4.9\sigma$) | $25.08$ ($5.0\sigma$) | $0.760$ |
| **Unbinned $2 s_W \Delta\text{NLL}_w$ ($B'_{20}$)** | $7.20$ ($2.7\sigma$) | **$9.33$ ($3.1\sigma$)** | **$10.85$ ($3.3\sigma$)** | $11.49$ ($3.4\sigma$) | $> 0.925$ |
| **Unbinned $2 s_W \Delta\text{NLL}_w$ ($B'_{21}$)** | $7.24$ ($2.7\sigma$) | **$9.44$ ($3.1\sigma$)** | **$11.03$ ($3.3\sigma$)** | $11.71$ ($3.4\sigma$) | $> 0.925$ |
| Refit 58-bin Bohm–Zech scaled-Poisson ($B_2$) | $10.84$ ($3.3\sigma$) | **$13.59$ ($3.7\sigma$)** | **$15.70$ ($4.0\sigma$)** | $16.67$ ($4.1\sigma$) | $0.906$ |
| Refit 58-bin extended weighted-Poisson $s_W$ ($B_2$) | $8.71$ ($3.0\sigma$) | **$11.03$ ($3.3\sigma$)** | **$12.80$ ($3.6\sigma$)** | $13.61$ ($3.7\sigma$) | $> 0.925$ |
| Refit 57-bin Neyman $\chi^2_{57}$, bin-center ($B_2$) | $6.36$ ($2.5\sigma$) | **$8.00$ ($2.8\sigma$)** | **$9.11$ ($3.0\sigma$)** | $9.56$ ($3.1\sigma$) | $> 0.925$ |
| Refit 57-bin Neyman $\chi^2_{57}$, bin-integrated ($B_2$) | $4.69$ ($2.2\sigma$) | **$6.06$ ($2.5\sigma$)** | **$7.00$ ($2.6\sigma$)** | $7.39$ ($2.7\sigma$) | $> 0.925$ |

**Justification of binned low-count error treatment & origin of the Neyman $\chi^2_{57}$ vs Poisson/unbinned difference:**
In `ins1915358_Fig_1.csv` (500 keV bins, wider than LHCb's $\sigma_1 = 276$ keV resolution core), the low-mass region $[3.871, 3.874]$ GeV contains 6 sparse bins with $n_b \in \{1, 0, 1, 1, 3, 2\}$ events: bin $[3.8715, 3.8720)$ is empty ($n=0$) and omitted from the 57-bin CSV, while bin $[3.8725, 3.8730)$ has one negative-weight candidate ($y = -0.397 \pm 0.397$). Refitting $(C_0, N_s, a_{\rm bg})$ directly to **Neyman $\chi^2_{57}$** (observed variance $\sigma_b^2 = \sum_{e\in b} w_e^2$) lowers $\chi^2_{57,\min}$ from $49.60$ to $47.09$ and relaxes the limits from $0.510/0.592$ (unbinned parameters) to **$0.537/0.623$** (bin-center) or **$0.629/0.714$** (bin-integrated). Two well-known statistical pathologies of Neyman $\chi^2$ explain this gap (Baker & Cousins 1984; Bohm & Zech `arXiv:1309.1287`):
1. **Low-count Neyman downward yield bias:** Over-weighting downward bin fluctuations pulls the fitted total yield down by $8.1\%$ ($N_s + N_b = 183.2 + 206.4 = 389.6$ vs the exact $\sum w = 424.1$), and produces lower one-sided coverage at the asymptotic $1.64$ threshold (`84–85%` at $Z_{\rm true}=0.51\text{--}0.61$, Table 4.4) than the Poisson likelihoods.
2. **Low-mass tail leverage under $B_2$:** Two single positive-weight events at $3.87138$ ($w=+0.983$) and $3.87225$ GeV ($w=+0.942$) sit where $B_2 + T_{cc}$ predicts only $0.021$ total events. In Neyman $\chi^2_{57}$, these bins contribute $\Delta\chi^2 = +0.013$ (virtually insensitive to a factor of 2–3 change in a $10^{-3}$ expectation), whereas in unbinned/Poisson log-likelihood under $B_2$ they contribute $+1.40$ of $+2.81$ at $Z_{\rm bare}=0.345$ (and $+2.45$ of $+4.24$ in binned Poisson at $Z_{\rm bare}=0.512$). Restoring the empty bin in a **58-bin extended weighted-Poisson** likelihood ($2 s_W \sum_{b=1}^{58}[\mu_b - y_b\ln\mu_b]$, which avoids Neyman yield bias and keeps $y_3=-0.397$ exact; clamping $y_3\to 0$ gives $0.415/0.511$) yields $0.423/0.518$, while **Bohm–Zech per-bin scaled-Poisson** ($s_b = y_b/\sigma_b^2 \approx 0.88$ in the peak) gives $0.346/0.441$. Crucially, adding LHCb's three-body non-$D^*$ background $B'_{20}$ absorbs those two subthreshold events into $\Phi_{D^0D^0\pi^+}$ and moves the unbinned $2 s_W \Delta\text{NLL}_w$ limit to $0.526/0.604$—closely consistent with the refitted Neyman $\chi^2_{57}$ cross-check ($0.537/0.623$).

### 4.3 Smooth Derivative Counterterm $C_2(p^2 + p'^2)$ Check (No Explicit CDD Pole)

Varying the NLO contact range counterterm $C_2 \in [-20, +40]\text{ GeV}^{-4}$ (profiling $C_0$ with $g_0=0$) shifts $r_0$ smoothly by only $\Delta r_0 \in [-0.35, +0.50]$ fm ($r_0 \in [-2.88, -2.03]$ fm, $\Gamma_{\rm pole} \in [52.8, 56.5]$ keV) with a nearly flat likelihood $|\Delta(-2\ln\mathcal{L})_{\rm eff}| < 0.27$, confirming natural-size smooth EFT range corrections cannot mimic a large negative $r_{\rm short} \lesssim -5$ fm.

### 4.4 Coverage Verification via Calibrated 2D `sPlot` Pseudo-Experiments (`arXiv:1911.01303`)

As proved by Langenbruch (`arXiv:1911.01303`), rescaling a weighted log-likelihood by global $s_W = \sum w / \sum w^2$ is **not asymptotically correct in general**: the asymptotically exact static-weight covariance is the Godambe sandwich $C = H^{-1} D H^{-1}$, and for `sPlot` weights an additional correction arises from yield/shape nuisance parameters in the discriminating fit (`1911.01303` Eqs. 38–40). Evaluating the expected-Fisher Godambe ratio on the LHCb data gives $s_{\rm eff}^{\rm Fisher}(\lambda_Z) = 0.89\text{--}0.94$ ($B_2$) and $0.84\text{--}0.90$ ($B'_{20}$), while the observed Hessian in $\lambda_Z$ becomes negative (concave saturation) at $\lambda_Z \gtrsim 500\text{ GeV}^{-3}$, proving that quadratic asymptotic approximations fail and **direct finite-sample pseudo-experiments** are required.

Because HEPData `ins1915358_Fig_1_unbinned.csv` provides only $(m_i, w_i)$ without the raw 2D $(m_{D^0_1}, m_{D^0_2})$ coordinates, we reconstruct LHCb's 3-species symmetric 2D `sPlot` model (`DD`, `DB`, `BB` on $[-65, +65]^2$ MeV; `2109.01056` Methods) calibrated directly to the empirical weight distribution and non-$D^0$ mass spectrum $(m_i, 1-w_i)$: Gaussian $D^0$ width $\sigma_D = 9.00$ MeV, yields $(N_{DD}, N_{DB}, N_{BB}) = (424.1, 218.2, 224.7)$, reproducing $w_{\max}=+1.18$ (data $+1.21$), $w_{\min}=-0.637$ (data $-0.635$), corner peak $+0.167$ (data $\sim +0.13$), $\sum w^2 = 590.7$ (data $585.8$), global $s_W = 0.718$ (data $0.724$), and the mass-dependent $s_W(m)$ across all 6 mass intervals ($0.93\to 0.61$ vs data $0.87\to 0.63$). For each true $Z_{\rm bare}$ value near our quoted limits, we run **$N_{\rm toys} = 1000$** full pseudo-experiments (`run_coverage.py`, active-set damped Newton with exact `L-BFGS-B` fallback verified to `0.00e+00` discrepancy vs exhaustive `L-BFGS-B`), refitting the 2D `sPlot` yields on every toy (plus static weights, floating 2D shapes $(\sigma_D, \alpha_{\rm bg})$, an asymmetric $[-0.35, 1.0]$ Langenbruch nuisance stress test, unweighted `DD` toys, and a 10% 3-body background misspecification stress test for $B_2$).

For each estimator, we measure the **one-sided upper-limit coverage** $\mathbb{P}(Z_{\rm UL} \ge Z_{\rm true}) = \mathbb{P}(q_1(Z_{\rm true}) \le c)$ at LHCb's thresholds $c = 2.71$ (quoted 90% CL) and $c = 3.84$ (quoted 95% CL), as well as at the asymptotic one-sided 90% threshold $c = 1.64$ and the empirical 90th/95th percentiles $q_1^{(90)} / q_1^{(95)}$ (`coverage_summary.json`):

| Model & $Z_{\rm true}$ | Weighting Scheme ($N_{\rm toys}=1000$) | `unb_sW` cov (1.64 / **2.71** / **3.84**) | `unb_sW` $q_1^{(90/95)}$ | `unb_raw` cov (**2.71** / **3.84**) | `ney57` cov (**2.71** / **3.84**) | `p58_sW` cov (**2.71** / **3.84**) | `p58_BZ` cov (**2.71** / **3.84**) |
|---|---|---:|---:|---:|---:|---:|---:|
| $B_2$, $Z=0.259$ | 2D `sPlot` (refit yields) | 98.9 / **99.7** / **99.8%** | 0.69 / 0.98 | 99.2 / 99.7% | 99.7 / 100% | 99.9 / 100% | 99.7 / 99.9% |
| $B_2$, $Z=0.344$ | 2D `sPlot` (refit yields) | 97.3 / **99.7** / **99.9%** | 0.93 / 1.30 | 98.2 / 99.8% | 99.1 / 100% | 100 / 100% | 98.8 / 100% |
| $B_2$, $Z=0.426$ | 2D `sPlot` (refit yields) | 95.6 / **98.4** / **99.9%** | 1.06 / 1.51 | 96.6 / 98.6% | 97.1 / 98.9% | 98.9 / 99.7% | 96.8 / 98.9% |
| $B_2$, $Z=0.512$ | 2D `sPlot` (refit yields) | 92.5 / **97.7** / **99.1%** | 1.40 / 2.09 | 94.2 / 98.0% | 93.7 / 98.5% | 97.6 / 99.4% | 95.8 / 97.8% |
| $B_2$, $Z=0.611$ | 2D `sPlot` (refit yields) | 91.0 / **96.0** / **98.9%** | 1.37 / 2.44 | 93.0 / 96.2% | 91.4 / 97.0% | 96.5 / 98.9% | 94.4 / 96.9% |
| $B_2$, $Z=0.344$ | Static weights / Refit shapes / Unweighted | 97.4 / **99.7** / **99.9%** (`shapes`: 99.5/99.8%; `unw`: 98.9/99.7%) | 0.86–1.13 / 1.27–1.72 | 98.2–98.9 / 99.6–99.7% | — | — | — |
| $B_2$, $Z=0.344$ | Asym $[-0.35, 1.0]$ refit yields / shapes | 97.0–97.8 / **99.6–99.7** / **99.8–99.9%** | 0.76–0.80 / 1.26–1.32 | — | — | — | — |
| $B_2$ fit, $Z=0.344\text{--}0.512$ | 10% 3-body bg misspecification | — / **97.5–99.5** / **99.0–100%** | 1.03–1.22 / 1.53–1.89 | — | 94.3–98.6 / 98.5–99.7% | 97.3–99.7 / 99.2–100% | 95.3–98.6 / 98.4–99.9% |
| $B'_{20}$, $Z=0.344$ | 2D `sPlot` (refit yields) | 97.9 / **99.9** / **100%** | 0.90 / 1.29 | 98.5 / 99.9% | 98.6 / 99.9% | 99.9 / 100% | 99.7 / 99.9% |
| $B'_{20}$, $Z=0.512$ | 2D `sPlot` (refit yields) | 92.7 / **97.7** / **99.3%** | 1.27 / 1.99 | 94.6 / 98.0% | 93.9 / 98.3% | 97.9 / 99.5% | 97.0 / 98.8% |
| $B'_{20}$, $Z=0.611$ | 2D `sPlot` (refit yields) | 91.4 / **96.1** / **99.1%** | 1.29 / 2.38 | 93.1 / 96.1% | 91.4 / 96.6% | 96.4 / 98.5% | 95.5 / 98.3% |
| $B'_{20}$, $Z=0.512$ | Static / Refit shapes / Unweighted | 94.1–95.1 / **98.2–98.6** / **99.5–99.7%** (`unw`: 96.5/98.7%) | 0.97–1.48 / 1.63–2.26 | 96.1–96.5 / 98.1–98.7% | — | — | — |

*Key conclusions from the coverage study:*
1. Within our calibrated 2D `sPlot` ensemble, $2 s_W \Delta\text{NLL}_w$ at thresholds $2.71 / 3.84$ **does not undercover**: its empirical one-sided coverage is $96.0\text{--}99.9\%$ (90% CL) and $98.9\text{--}100\%$ (95% CL) across all tested $Z_{\rm true} \in [0, 0.611]$ for both $B_2$ and $B'_{20}$ (two-sided coverage is also conservative: $91.0\text{--}94.5\%$ at $2.71$ and $96.8\text{--}98.1\%$ at $3.84$). This overcoverage is driven by three effects verified in the toys: (i) using two-sided $\chi^2_1$ thresholds ($2.71/3.84$) for one-sided upper limits, (ii) the physical boundary $Z_{\rm bare} \ge 0$, and (iii) higher signal-region purity ($s_{\rm eff} \approx 0.85\text{--}0.94$) than global $s_W = 0.724$. By contrast, unscaled `unb_raw` and `ney57` drop below $90\%$ at the one-sided asymptotic threshold $1.64$ for $Z_{\rm true} \ge 0.51$ (`88.0–89.1%` and `82.8–85.4%`).
2. **Explicit limitation:** Because LHCb's raw 2D $(m_{D^0_1}, m_{D^0_2})$ coordinates, non-factorizable 2D background parameterization, and any residual correlation between $(m_{D^0_1}, m_{D^0_2})$ and $m(D^0D^0\pi^+)$ are not in the public HEPData release, this ensemble validates a reconstructed 2D `sPlot` model rather than LHCb's internal multidimensional dataset; the limits should therefore be interpreted with this caveat rather than claimed as exact assumption-free frequentist calibration.

---

## 5. Full 23-Variant Systematics Matrix (Regulator, Cutoff, Resolution, Background incl. $B'_{nm}$, Lattice $I=1$, Bare Mass & Production)

All entries below report $2 s_W \Delta\text{NLL}_w$ upper limits ($\Delta = 2.71 / 3.84$) on the identical 13-point $\lambda_Z$ grid ($N_{\rm GL}=64$; nominal $N_{\rm GL}=64$ gives $0.3356$ vs $0.3358$ at $N_{\rm GL}=96$):

| Systematic Configuration | $r_0^{\rm mol}$ [fm] | 90% CL $Z_{\rm bare}$ | 90% CL $Z_{\rm BH}(1)$ | 90% CL $Z_W^{\rm sub}$ | 90% CL $-r_{\rm short}$ [fm] | 95% CL $Z_{\rm bare}$ |
|---|---:|---:|---:|---:|---:|---:|
| **Nominal ($B_2$, $\Lambda=0.5$ sharp, $\Delta m_{4q}=50$)** | **$-2.53$** | **$< 0.336$** | **$< 0.362$** | **$< 0.409$** | **$< 4.61$** | **$< 0.424$** |
| Cutoff $\Lambda = 0.7$ GeV sharp | $-2.43$ | $< 0.338$ | $< 0.368$ | $< 0.411$ | $< 4.68$ | $< 0.430$ |
| Cutoff $\Lambda = 1.0$ GeV sharp | $-2.23$ | $< 0.341$ | $< 0.372$ | $< 0.411$ | $< 4.71$ | $< 0.440$ |
| Cutoff $\Lambda = 1.5$ GeV sharp | $-1.98$ | $< 0.339$ | $< 0.373$ | $< 0.407$ | $< 4.66$ | $< 0.470$ |
| Regulator Gaussian, $\Lambda = 0.5$ GeV | $-1.59$ | $< 0.338$ | $< 0.366$ | $< 0.378$ | $< 4.19$ | $< 0.424$ |
| Regulator Gaussian, $\Lambda = 0.7$ GeV | $-2.09$ | $< 0.339$ | $< 0.367$ | $< 0.398$ | $< 4.47$ | $< 0.428$ |
| Regulator Gaussian, $\Lambda = 1.0$ GeV | $-2.30$ | $< 0.339$ | $< 0.370$ | $< 0.407$ | $< 4.62$ | $< 0.432$ |
| Regulator Dipole, $\Lambda = 0.7$ GeV | $-2.11$ | $< 0.332$ | $< 0.365$ | $< 0.392$ | $< 4.39$ | $< 0.424$ |
| Regulator Dipole, $\Lambda = 1.0$ GeV | $-2.23$ | $< 0.340$ | $< 0.370$ | $< 0.407$ | $< 4.63$ | $< 0.436$ |
| Resolution scale $s_{\rm res} = 1.00$ | $-2.52$ | $< 0.307$ | $< 0.331$ | $< 0.380$ | $< 4.05$ | $< 0.394$ |
| Resolution scale $s_{\rm res} = 1.10$ | $-2.53$ | $< 0.366$ | $< 0.395$ | $< 0.440$ | $< 5.28$ | $< 0.456$ |
| Background order $n=1$ ($B_1$) | $-2.52$ | $< 0.402$ | $< 0.431$ | $< 0.474$ | $< 6.07$ | $< 0.490$ |
| Background order $n=3$ ($B_3$) | $-2.52$ | $< 0.412$ | $< 0.441$ | $< 0.484$ | $< 6.30$ | $< 0.508$ |
| **Background $B'_{20}$ ($B_2 + \Phi_{D^0D^0\pi^+}$)** | **$-2.53$** | **$< 0.526$** | **$< 0.564$** | **$< 0.588$** | **$< 10.00$** | **$< 0.604$** |
| **Background $B'_{21}$ ($B_2 + \Phi_{D^0D^0\pi^+} P_1$)** | **$-2.54$** | **$< 0.530$** | **$< 0.571$** | **$< 0.591$** | **$< 10.22$** | **$< 0.607$** |
| Lattice $I=1$: $a_0^{I=1} = 0.0$ fm | $-2.12$ | $< 0.344$ | $< 0.373$ | $< 0.413$ | $< 4.76$ | $< 0.431$ |
| Lattice $I=1$: $a_0^{I=1} = -1.0$ fm | $-2.53$ | $< 0.336$ | $< 0.362$ | $< 0.409$ | $< 4.61$ | $< 0.424$ |
| Bare mass $\Delta m_{4q} = +5$ MeV | $-2.53$ | $< 0.263$ | $< 0.291$ | $< 0.347$ | $< 3.49$ | $< 0.363$ |
| Bare mass $\Delta m_{4q} = +20$ MeV | $-2.53$ | $< 0.347$ | $< 0.375$ | $< 0.423$ | $< 4.91$ | $< 0.430$ |
| Bare mass $\Delta m_{4q} = +200$ MeV | $-2.53$ | $< 0.331$ | $< 0.357$ | $< 0.403$ | $< 4.50$ | $< 0.421$ |
| Direct compact source ($c_4$ free) | $-2.53$ | $< 0.339$ | $< 0.366$ | $< 0.413$ | $< 4.71$ | $< 0.424$ |
| $S$-wave OPE only (no $D$-wave) | $-3.13$ | $< 0.323$ | $< 0.348$ | $< 0.411$ | $< 4.57$ | $< 0.410$ |
| No OPE (Scheme II 3-body) | $-2.91$ | $< 0.287$ | $< 0.314$ | $< 0.374$ | $< 4.01$ | $< 0.379$ |

*Production-ratio $\beta = P_2/P_1$ stability check in the full 3-body + OPE + lattice-$I=1$ model (`results_summary.json["scheme3_beta_sensitivity"]`):* Relaxing the pure isoscalar source ($\beta = -1$) to a physical near-isoscalar range $\beta \in [-1.5, -0.5]$ ($|P_{I=1}/P_{I=0}| \le 1/3$) shifts the 90%/95% CL upper limits negligibly: under $B_2$ from $0.336/0.424$ to **$0.337/0.426$** ($\Delta = 16.98$ / $4.1\sigma$ at $Z_{\rm bare} = 0.895$), and under $B'_{20}$ from $0.526/0.604$ to **$0.535/0.614$** ($\Delta = 10.34$ / $3.2\sigma$). Only allowing completely unrestricted prompt isospin breaking $\beta \in (-\infty, \infty)$ relaxes the limits further, to $0.352/0.444$ ($\Delta = 11.50$ / $3.4\sigma$ at $Z=0.896$) under $B_2$ and $0.609/0.687$ ($\Delta = 9.12$ / $3.0\sigma$ at $Z=0.895$) under $B'_{20}$.

---

## 6. Context in 2025–2026 Literature, Scope & Honest Limitations

1. **Consistency with recent EFT and lattice QCD studies:**
   - **Peng, Geng & Xie (`2611.11472`, Nov 2026)** find a short-distance compact weight of **$1.3\text{--}14.4\%$** in $T_{cc}^+$ (for separation radii $0.5\text{--}1.5$ fm) in a BOEFT/meson-exchange-saturation framework—fully compatible with our experimental bounds ($Z_{\rm bare} < 0.148$ at 68% CL, $< 0.336$ at 90% CL under $B_2$; $< 0.530$ under $B'_{21}$).
   - **Kang & Ding (`2412.19597`)** inferred a predominantly compact compositeness $X = 0.23^{+0.40}_{-0.09}$ ($Z \approx 0.77^{+0.09}_{-0.40}$) from a single-channel CDD-pole fit. In our full coupled-channel 3-body + OPE + lattice-$I=1$ fit ($\beta=-1$), $Z_{\rm bare} = 0.77$ lies above the 95% CL limit of every tested variant ($0.424$ nominal $B_2$, $0.508$ for $B_3$, $0.607$ for $B'_{21}$, $0.623$ for refitted bin-center Neyman $\chi^2_{57}$, and $0.714$ bin-integrated), corresponding to $\Delta = 11.93$ ($3.5\sigma$) for nominal unbinned $B_2$ ($2 s_W \Delta\text{NLL}_w$), $\Delta = 7.20\text{--}7.24$ ($2.7\sigma$) for unbinned $B'_{20}/B'_{21}$, and $\Delta = 4.69\text{--}10.84$ ($2.2\text{--}3.3\sigma$) across refitted binned estimators under $B_2$. However, we **do not** claim that $Z > 0.51$ is excluded at $>95\%$ CL across all schemes: once LHCb's three-body non-$D^*$ background $B'_{20}/B'_{21}$ ($< 0.607$ at 95% CL) or a refitted binned Neyman $\chi^2_{57}$ ($< 0.623$ bin-center, $< 0.714$ bin-integrated) is used, intermediate compact fractions $Z_{\rm bare} \in [0.51, 0.62]$ remain allowed at 95% CL.
   - **2026 lattice QCD advances:** **Lachini & Briceño (`2607.19009`)** and **Alharazin, Baião Raposo et al. (`2602.17204`)** highlight that physical-pion-mass three-body $DD\pi$ lattice calculations remain an open frontier.
2. **No overclaim of $Z = 0$ or universal $>4\sigma$ exclusion:** While pure-molecular dynamics ($Z_{\rm bare} = 0$) is the global maximum-likelihood solution under $B_2$, strongly compact-dominated states are excluded with a significance that depends explicitly on $Z_{\rm bare}$, background model, and estimator (Section 4.2): at $Z_{\rm bare} = 0.85$ (full 3-body + OPE + lattice-$I=1$ model, $\beta=-1$), $\Delta = 14.94$ ($3.9\sigma$) for nominal unbinned $2 s_W \Delta\text{NLL}_w$ under $B_2$ (reaching $4.0\sigma$ only at $Z_{\rm bare} = 0.875$, and $4.1\sigma$ / $\Delta = 17.17$ at $Z_{\rm bare} = 0.90$), $\Delta = 9.33\text{--}9.44$ ($3.1\sigma$; $3.3\sigma$ at $Z_{\rm bare} = 0.90$) for unbinned $2 s_W \Delta\text{NLL}_w$ under $B'_{20}/B'_{21}$, and $\Delta = 6.06\text{--}13.59$ ($2.5\text{--}3.7\sigma$; $2.6\text{--}4.0\sigma$ at $Z_{\rm bare} = 0.90$) across refitted binned estimators under $B_2$. Meanwhile, LHCb Run 1+2 statistics ($\sim 186$ signal events, $\sim 400$ keV resolution) still permit a substantial compact admixture: $Z_{\rm bare} < 0.336$ (90% CL) / $< 0.424$ (95% CL) nominally under $B_2$, up to $< 0.412$ / $< 0.508$ across $B_1$–$B_3$, and up to $< 0.530$ / $< 0.607$ when allowing LHCb's three-body non-$D^*$ background $B'_{21}$ (or $< 0.537$ / $< 0.623$ in a refitted bin-center Neyman $\chi^2_{57}$ cross-check; $< 0.629 / < 0.714$ bin-integrated).
3. **Nonrelativistic EFT / 3-body scope:** Following `2110.13765`, our LSE uses nonrelativistic $D^{(*)}$ and pion kinematics (well justified within the $\sim 30$ MeV window where $p/m_D < 0.08$), includes $S+D$ OPE and $D\pi + D\gamma$ widths, absorbs $D^*D^*$ into contact couplings, and relies on $m_\pi \approx 280$ MeV lattice QCD for $I=1$ repulsion.
4. **Weighted-likelihood calibration caveat:** Although our calibrated 2D `sPlot` pseudo-experiments show $>96\%$ (at $\Delta=2.71$) and $>98.9\%$ (at $\Delta=3.84$) empirical one-sided coverage for $2 s_W \Delta\text{NLL}_w$ across all tested weighting models, public HEPData omits LHCb's raw 2D $(m_{D^0_1}, m_{D^0_2})$ coordinates and fit covariance; definitive frequentist calibration requires either the unsubtracted multidimensional LHCb dataset or higher-statistics Run 3+4 data.

---

## 7. References (All Opened & Directly Verified)

- R. Aaij et al. (LHCb Collaboration), *Observation of an exotic narrow doubly charmed tetraquark*, Nature Phys. **18**, 751 (2022) [`arXiv:2109.01038`]; *Study of the doubly charmed tetraquark $T_{cc}^+$*, Nature Commun. **13**, 3351 (2022) [`arXiv:2109.01056`]; HEPData `ins1915358` (`10.17182/hepdata.113470.v1`).
- C. Langenbruch, *Parameter uncertainties in weighted unbinned maximum likelihood fits*, Eur. Phys. J. C **82**, 393 (2022) [`arXiv:1911.01303`].
- G. Bohm and G. Zech, *Statistics of weighted Poisson events and its applications*, Nucl. Instrum. Meth. A **748**, 1 (2014) [`arXiv:1309.1287`]; S. Baker and R. D. Cousins, *Clarification of the use of chi-square and likelihood functions in fits to histograms*, Nucl. Instrum. Meth. **221**, 437 (1984).
- M.-L. Du, V. Baru, X.-K. Dong, A. Filin, F.-K. Guo, C. Hanhart, A. Nefediev, J. Nieves, and Q. Wang, *Coupled-channel approach to $T_{cc}^+$ including three-body effects*, Phys. Rev. D **105**, 014024 (2022) [`arXiv:2110.13765`].
- M. Padmanath and S. Prelovsek, *Signature of a doubly charm tetraquark pole in $DD^*$ scattering on the lattice*, Phys. Rev. Lett. **129**, 032002 (2022) [`arXiv:2202.10110`].
- L. Meng, E. Ortiz-Pacheco, V. Baru, E. Epelbaum, M. Padmanath, and S. Prelovsek, *Doubly charm tetraquark channel with isospin 1 from lattice QCD*, Phys. Rev. D **111**, 034509 (2025) [`arXiv:2411.06266`].
- X.-W. Kang and W.-S. Ding, *Composite nature of the $T_{cc}$ state*, [`arXiv:2412.19597`].
- M.-L. Du, F.-K. Guo, and B. Wu, *Effective range expansion with the left-hand cut and its application to the $T_{cc}(3875)$*, [`arXiv:2502.19774`].
- S. Prelovsek, E. Ortiz-Pacheco, S. Collins, L. Leskovec, M. Padmanath, and I. Vujmilovic, *Doubly heavy tetraquarks from lattice QCD: incorporating diquark-antidiquark operators and the left-hand cut*, [`arXiv:2504.03473`].
- S. Ampuku, Y. Yamaguchi, and M. Harada, *A Study of $T_{cc}(3875)^+$ Nature : Compact v.s. Molecule*, [`arXiv:2511.13003`].
- H. Alharazin, A. Baião Raposo, J. Bulava, S. Dawid, J. R. Green, C. Morningstar, F. Romero-López, M. Salg, S. R. Sharpe, and A. Stump, *Three-body study of the $T_{cc}(3875)^+$ from lattice QCD*, [`arXiv:2602.17204`].
- N. Pitanga Lachini and R. A. Briceño, *Resolving the $T_{cc}^+$ with $\pi$ Exchange from Lattice QCD*, [`arXiv:2607.19009`].
- F.-Z. Peng, L.-S. Geng, and J.-J. Xie, *Short-range dynamics of $X(3872)$ and $T_{cc}(3875)^+$ in a coupled-channel framework*, [`arXiv:2611.11472`].
