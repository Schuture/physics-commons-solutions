# Solution for PC-005307: Internal Molecular versus Compact Multiquark Structure of the Doubly Charmed Tetraquark $T_{cc}(3875)^+$

## Executive Summary & Main Results

We address **PC-005307** by constructing a strictly three-body-unitary, four-channel coupled Lippmann–Schwinger equation (LSE) analysis of $T_{cc}(3875)^+$ in the $\{D^{*+}D^0(S),\, D^{*0}D^+(S),\, D^{*+}D^0(D),\, D^{*0}D^+(D)\}$ basis incorporating time-ordered perturbation theory (TOPT) $u$-channel one-pion exchange (OPE), energy-dependent $D^{*+}/D^{*0}$ self-energies ($D\pi + D\gamma$), explicit short-range isoscalar contact + derivative + compact bare-core/CDD-pole interactions $V_{\rm SR}^{I=0}(M,p,p') = C_0 + C_2(p^2+p'^2) + g_0^2/(M-m_{4q})$, and lattice-QCD-constrained isovector repulsion $V_{\rm SR}^{I=1} = C_1$, fitted directly to the live LHCb Run 1+2 HEPData `ins1915358` unbinned $D^0D^0\pi^+$ dataset ($N=867$ weighted events, $\sum w = 424.10$, global $s_W = \sum w/\sum w^2 = 0.7239$, peak $s_W^{\rm peak} = 0.8775$) and cross-checked against LHCb $D^0D^0$ (`Fig 4a`), $D^+D^0$ (`Fig 4b`), and $D^+D^0\pi^+$ (`Fig 5b`) spectra.

**Primary conclusions (exact scope and caveats stated explicitly in Section 6):**

1. **Resolution of the Ampuku, Yamaguchi & Harada (`arXiv:2511.13003`) three-solution degeneracy:**
   - Reproducing `2511.13003`'s exact 19-bin (200 keV, $[3.873, 3.877]$ GeV, background-free) fit confirms that its compact-dominated `M+C` ($\chi^2_{19}=18.53$), `Mol.1` ($16.41$), and `Mol.2` ($14.79$) solutions are nearly degenerate on the narrow 4 MeV window due to the $\sim 400$ keV LHCb mass resolution.
   - Switching on **(i) the full 867-event unbinned LHCb $[3.871, 3.900]$ GeV dataset with LHCb's $B_2$ phase-space background**, **(ii) 2025 lattice-QCD $I=1$ repulsion** ($a_0^{I=1} \in [-1,0]$ fm, Meng et al. `2411.06266`, Prelovsek et al. `2504.03473`) plus **LHCb `Fig 5b` ($D^+D^0\pi^+$)**, and **(iii) explicit $S+D$ OPE + exact 3-body $DD\pi$ dynamics** lifts all three branches by complementary, physically transparent mechanisms:
     - `Ampuku M+C` ($P_2/P_1 = +0.29$, $Z_{\rm bare} = 0.920$, $\Gamma_{\rm pole} = 6.1$ keV) is strongly excluded on the full 867-event `[3.871, 3.900]` GeV spectrum by $\Delta(-2\ln\mathcal{L})_{\rm eff} = 168.12$ ($\chi^2_{57} = 151.9$; refitting $m_{4q}$ on 867 events still gives $\Delta = 161.47$, $\chi^2_{57} = 148.1$), driven by both its extreme narrowing ($\Gamma_{\rm pole}=6.1$ keV) and its tree-level continuum + in-window bare mass $m_{4q}=3.8757$ GeV distorting the above-threshold tail. Even when a compact-dominated state ($Z_{\rm bare} = 0.892$, $\Gamma_{\rm pole} = 6.1$ keV) with a heavy bare mass ($m_{4q} = E_{\rm th1} + 50$ MeV, zero in-window CDD distortion) is **optimally refitted inside the full 4-channel 3-body + OPE + lattice-$I=1$ framework** with free $C_0$ and free $B_2$ background, it remains excluded at **$4.1\sigma$** ($\Delta(-2\ln\mathcal{L})_{\rm eff} = 16.79$, raw $2\Delta\text{NLL}_w = 23.20$, $\Delta\chi^2_{57} = +10.5$).
     - `Ampuku Mol.1` ($P_2/P_1 = +0.058$, $C_1 = -20.2\text{ GeV}^{-2}$) is disfavored on `Fig 1` ($\Delta(-2\ln\mathcal{L})_{\rm eff} = 10.59$, $\chi^2_{57} = 61.0$) and predicts an unphysical near-threshold $I=1$ virtual state with $a_0^{I=1} = +70.80$ fm, excluded by lattice $I=1$ repulsion.
     - `Ampuku Mol.2` ($P_2/P_1 = +0.93$, $C_1 = -23.6\text{ GeV}^{-2}$) remains acceptable on the $D^0D^0\pi^+$ line shape alone ($\Delta(-2\ln\mathcal{L})_{\rm eff} = 2.30$, $\chi^2_{57} = 49.7$), showing that **the $D^0D^0\pi^+$ spectrum alone cannot rule out `Mol.2`**, but it is **decisively eliminated by the $I=1$ constraint**: because $C_1 = -23.6 < C_1^{\rm crit} = -20.38\text{ GeV}^{-2}$, `Mol.2` binds a spurious **doubly charged isovector tetraquark $T_{cc}^{++}(D^{*+}D^+)$ at $M = 3.8788$ GeV ($E_B = 1.10$ MeV)** (in addition to a deep second $D^{*+}D^0$ bound pole $6.16$ MeV below $E_{\rm th1}$), directly contradicted by lattice QCD (`2411.06266`, `2504.03473`) and by LHCb `Fig 5b` ($1.16 \pm 1.16$ events in $[3.876, 3.879]$ GeV vs $\sim 186$ $T_{cc}^+$ events).
2. **Scheme- and regulator-explicit profile-likelihood bounds on compact admixture $Z$ and short-range effective range $r_{\rm short}$:**
   - The global maximum-likelihood solution is **purely molecular ($Z_{\rm bare} = 0.000$)** with $\delta m_{\rm pole} = -376.5$ keV, $\Gamma_{\rm pole} = 54.3$ keV, $a_0 = -6.22$ fm, $r_0 = -2.53$ fm, and $\chi^2_{57} = 49.6/53\text{ dof}$ (exceeding the LHCb UBW fit $\chi^2_{57}=50.38$).
   - Across **all 4 compositeness definitions**—explicit bare Fock weight $Z_{\rm bare}$, exact generalized complex-pole residue $Z_{\rm res} = 1 - \operatorname{Re}(X_{\rm mol} + X_{\rm OPE})$ (matching $Z_{\rm bare}$ to $<10^{-8}$ via the exact sum rule $X_{\rm mol}+X_{\rm OPE}+Z_{\rm bare}=1$), Baru–Hanhart spectral density integral $Z_{\rm BH}(\Delta = 1\text{ MeV})$, and OPE+isospin-subtracted Weinberg/ERE $Z_W^{\rm sub}$—our nominal full 3-body + OPE + lattice-$I=1$ sPlot-scaled ($2 s_W \Delta\text{NLL}_w$) profile-likelihood upper bounds ($N_{\rm GL}=96$, $\Lambda = 0.5$ GeV sharp, $s_{\rm res}=1.05$, $B_2$, $\Delta m_{4q}=+50$ MeV, shape-preserving PCHIP interpolation) are:
     - **68% CL:** $Z_{\rm bare} < 0.148$, $Z_{\rm BH}(1\text{ MeV}) < 0.161$, $Z_W^{\rm sub} < 0.200$, $-r_{\rm short} < 1.61$ fm ($-r_0 < 4.14$ fm).
     - **90% CL:** **$Z_{\rm bare} < 0.336$**, **$Z_{\rm BH}(1\text{ MeV}) < 0.362$**, **$Z_W^{\rm sub} < 0.409$** ($Z_W^{\rm raw} < 0.493$), **$-r_{\rm short} < 4.61$ fm** ($-r_0 < 7.14$ fm).
     - **95% CL:** **$Z_{\rm bare} < 0.424$**, **$Z_{\rm BH}(1\text{ MeV}) < 0.455$**, **$Z_W^{\rm sub} < 0.495$**, **$-r_{\rm short} < 6.65$ fm** ($-r_0 < 9.18$ fm).
   - **Regulator and cutoff invariance:** Across all **9** cutoff/regulator combinations ($\Lambda \in \{0.5, 0.7, 1.0, 1.5\}$ GeV sharp; Gaussian $\Lambda \in \{0.5, 0.7, 1.0\}$ GeV; dipole $\Lambda \in \{0.7, 1.0\}$ GeV) on the identical 13-point $\lambda_Z$ grid, the 90% CL upper bound varies by only **$\pm 0.005$**: $Z_{\rm bare} < 0.332\text{--}0.341$ ($Z_{\rm BH} < 0.362\text{--}0.373$, $-r_{\rm short} < 4.19\text{--}4.71$ fm). It is similarly stable under $\Delta m_{4q} \in \{20, 50, 200\}$ MeV ($0.331\text{--}0.347$), free direct compact production $c_4$ ($0.339$), and lattice $I=1$ strength ($0.336\text{--}0.344$).
   - **Dominant experimental systematics:** Resolution scaling ($s_{\rm res} \in [1.00, 1.10]$: $Z_{\rm bare} < 0.307\text{--}0.366$) and background polynomial order ($B_1, B_2, B_3$: up to $Z_{\rm bare} < 0.412$ at 90% CL / $0.508$ at 95% CL for cubic $B_3$). Taking the conservative envelope over all 21 systematic variants yields **$Z_{\rm bare} < 0.41$ (90% CL)** and **$Z_{\rm bare} < 0.51$ (95% CL)**—establishing **molecular dominance ($1 - Z_{\rm bare} > 0.59$ at 90% CL across all systematics, $>0.66$ nominally)**, fully consistent with Peng, Geng & Xie (`2611.11472`, $1.3\text{--}14.4\%$ short-distance weight in BOEFT), strongly constraining Kang & Ding's single-channel binned CDD fit (`2412.19597`, $X = 0.23^{+0.40}_{-0.09}$), while honestly demonstrating that Run 1+2 LHCb statistics ($\sim 186$ signal events with $\sim 400$ keV resolution) cannot yet exclude a $10\text{--}35\%$ compact admixture or claim $Z=0$.
3. **Exact numerical certifications:** 3-body matrix optical theorem satisfied to **$2.45\times 10^{-15}$** (production forward theorem to **$3.89\times 10^{-16}$**); Sherman–Morrison–Woodbury exactness verified to **$1.55\times 10^{-14}$**; contour-angle independence ($\theta = 0.15$ vs $0.25$ rad) verified to **$3.34\times 10^{-7}$ keV** (sharp) and **$<5.3\times 10^{-4}$ keV** (Gaussian/dipole); Gauss–Legendre mesh convergence demonstrated across $N_{\rm GL} \in \{32, 64, 96, 128\}$ (one size beyond the $N_{\rm GL}=96$ nominal mesh, with $N_{\rm GL}=64$ vs $96$ bound shift $<0.0002$).

---

## Exact Reproduction Command & Deliverables

Run the entire offline pipeline (all benchmarks, unitarity/contour/convergence checks, degeneracy-lifting ablation, nominal profile scan, $C_2$ scan, and 21-variant systematics matrix; runs in ~158 s on 1 CPU core with exit code 0 and zero warnings even under `-W always`):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-005307/run_all.py
```

Deliverables inside `submission/PC-005307/`:
- `tcc_core.py`: Core physics library (HEPData loaders, LHCb double-Gaussian resolution & Bernstein phase-space backgrounds, LHCb UBW model, Ampuku analytic model, 4-channel 3-body + OPE + compact/CDD/$C_2$ LSE solver with two-panel closed-bump smooth contours, pole-adapted Dalitz quadrature, exact Sherman–Morrison–Woodbury accelerator, Baru–Hanhart spectral density, and exact generalized Weinberg sum rule).
- `run_all.py`: End-to-end reproducible driver using globally convex analytic-gradient (`jac=True`) unbinned ML optimization and PCHIP profile interpolation, producing `results_summary.json`.
- `results_summary.json`: Complete machine-readable archive of every reported number.
- `data/`: Byte-exact local copies of all live LHCb HEPData `ins1915358` CSVs (`Fig_1`, `Fig_1_unbinned`, `Fig_3`, `Fig_3_unbinned`, `Fig_4a`, `Fig_4a_unbinned`, `Fig_4b`, `Fig_4b_unbinned`, `Fig_5a`, `Fig_5b`) and `ins1915457` (`Fig_1`, `Fig_1_unbinned`).
- `solution.md`: This report.

---

## 1. Data Inputs, Conventions & Benchmark Verification

### 1.1 Experimental Datasets and LHCb Detector Model

All data were downloaded directly from LHCb's official HEPData record `ins1915358` (`10.17182/hepdata.113470.v1`, corresponding to Aaij et al., *Nature Commun.* **13**, 3351 (2022) [`arXiv:2109.01056`]):
- `ins1915358_Fig_1_unbinned.csv`: $867$ $D^0D^0\pi^+$ candidates in $[3.871, 3.900]$ GeV with non-$D^0$ sPlot weights ($\sum w = 424.10$, $\sum w^2 = 585.83$, global sPlot variance-correction factor $s_W = \sum w / \sum w^2 = 0.7239$; local peak $[3.873, 3.877]$ GeV factor $s_W^{\rm peak} = 0.8775$). Rebinning into 500 keV bins reproduces `ins1915358_Fig_1.csv` (57 bins) to 5 significant digits; rebinning into 200 keV bins on $[3.873, 3.877]$ GeV yields **19 non-empty bins**, matching Ampuku et al. (`2511.13003`).
- `ins1915358_Fig_4a.csv` ($D^0D^0$, 56 bins), `ins1915358_Fig_4b.csv` ($D^+D^0$, 46 bins), `ins1915358_Fig_3.csv` ($D^0\pi^+$, 25 bins), `ins1915358_Fig_5a.csv` ($D^+D^+$, 26 bins), and `ins1915358_Fig_5b.csv` ($D^+D^0\pi^+$, 48 bins on $[3.876, 4.020]$ GeV).

From `2109.01056` Methods, the LHCb $D^0D^0\pi^+$ mass resolution $\mathfrak{R}(\Delta m)$ is a zero-mean double Gaussian with $\alpha = 0.778$, $\sigma_1 = s_{\rm res} \times 263\text{ keV}$, $\sigma_2 = 2.413\,\sigma_1$ (nominal $s_{\rm res} = 1.05$, RMS $\approx 397.4$ keV; systematic range $s_{\rm res} \in [1.00, 1.10]$). The non-$T_{cc}^+$ background is $B_n(m) = \big[\Phi_{D^{*+}D^0}(m)\sum_{k=0}^n c_k B_{k,n}(u(m))\big] * \mathfrak{R}$ with $c_k \ge 0$ and nominal quadratic Bernstein order $n=2$. We use PDG masses matching `2110.13765` Eq. (13): $m_{D^0}=1.86484$, $m_{D^+}=1.86966$, $m_{D^{*0}}=2.00685$, $m_{D^{*+}}=2.01026$, $m_{\pi^+}=0.13957039$, $m_{\pi^0}=0.1349768$ GeV ($E_{\rm th1} = 3.87510$ GeV, $E_{\rm th2} = 3.87651$ GeV, $\Delta_{\rm th} = 1.41$ MeV), $g=0.57$, $f_\pi=92.1$ MeV, and radiative partial widths matching PDG branching fractions ($\Gamma(D^{*+}\to D^+\gamma)=1.334$ keV, $\Gamma(D^{*0}\to D^0\gamma)=19.19$ keV).

Because `Fig_1_unbinned.csv` carries sPlot weights $w_i$, we solve the globally convex extended weighted log-likelihood over unit-normalized non-negative template yields $a = (N_s, a_0, \dots, a_n) \ge 0$: $\text{NLL}_w(a) = \sum_j a_j - \sum_{i=1}^{867} w_i \ln(\sum_j a_j M_{j,i})$ using exact analytic gradients (`L-BFGS-B`, `jac=True`). Following standard weighted-likelihood asymptotic variance calibration, we report our primary profile-likelihood intervals using the global sPlot-scaled statistic $\Delta(-2\ln\mathcal{L})_{\rm eff} = 2 s_W \Delta\text{NLL}_w$ ($s_W = 0.7239$). Because the signal region $[3.873, 3.877]$ GeV has a higher purity ($s_W^{\rm peak} = 0.8775$, matching the expected-Fisher sandwich scale $s_{\rm eff} \approx 0.87$), global $s_W = 0.7239$ yields **strictly conservative** upper bounds on $Z$ (by $\sim 17\%$ relative to local peak weighting); we also report unscaled $2\Delta\text{NLL}_w$ and 57-bin $\Delta\chi^2_{57}$ intervals for complete transparency.

### 1.2 Benchmark 1A: LHCb Unitarised Breit–Wigner (`2109.01056`)

Implementing `2109.01056` Eqs. (35)–(79) with exact relativistic Dalitz integrals (pole-adapted tangent/double-$\operatorname{asinh}$ quadrature) and once-subtracted principal-value dispersion relation $\xi(s)$ on the 867 unbinned events reproduces LHCb's published benchmark accurately:

| $|g|$ [GeV] | $\delta m_U$ [keV] | $\delta m_{\rm pole}$ [keV] | $\Gamma_{\rm pole}$ [keV] | $a$ [fm] | $r_g$ [fm] | $Z_W^{\rm LHCb}$ | $\Delta(-2\ln\mathcal{L})_{\rm eff}$ | $2\Delta\text{NLL}_w$ | $\chi^2_{57}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $50.0$ (baseline) | $-366.1$ | $-366.5$ | $42.1$ | $-6.97+1.78i$ | $-0.12$ | $0.017$ | $0.00$ | $0.00$ | $50.38$ |
| $10.0$ | $-362.1$ | $-362.2$ | $33.3$ | $-5.98+1.28i$ | $-3.04$ | $0.269$ | $1.73$ | $2.40$ | $51.05$ |
| $7.7$ (LHCb 90% stat) | $-359.4$ | $-359.5$ | $29.1$ | $-5.43+1.05i$ | $-5.13$ | $0.364$ | $2.77$ | $3.83$ | $51.55$ |
| $6.2$ (LHCb 95% stat) | $-356.3$ | $-356.3$ | $24.9$ | $-4.84+0.83i$ | $-7.91$ | $0.447$ | $4.00$ | $5.53$ | $52.22$ |
| $5.1$ (LHCb 90% syst) | $-353.5$ | $-353.5$ | $20.8$ | $-4.20+0.62i$ | $-11.69$ | $0.521$ | $5.49$ | $7.59$ | $53.14$ |
| $4.3$ (LHCb 95% syst) | $-350.1$ | $-350.1$ | $17.3$ | $-3.62+0.46i$ | $-16.44$ | $0.582$ | $7.10$ | $9.80$ | $54.19$ |
| $3.0$ | $-343.0$ | $-343.0$ | $10.7$ | $-2.39+0.20i$ | $-33.78$ | $0.694$ | $11.07$ | $15.30$ | $56.89$ |

In `2109.01056` (pp. 6 & 10), LHCb obtained **statistical-only** limits $|g| > 7.7\ (6.2)$ GeV at 90% (95%) CL from $-\Delta\ln\mathcal{L} = 1.35\ (1.92)$ ($\Delta(-2\ln\mathcal{L}) = 2.71\ (3.84)$), and took the smallest limit over alternative resolution and background fit models to quote the systematic-inclusive bounds $|g| > 5.1\ (4.3)$ GeV. Our profile yields statistical-only limits **$|g| > 7.80\ (6.35)$ GeV** at 90% (95%) CL—matching LHCb's $7.7\ (6.2)$ GeV to $1.3\%\ (2.4\%)$—alongside $\delta m_{\rm pole} = -366.5$ keV ($-359\pm 40$ keV), $N_s = 177.8$ ($186\pm 24$), $\Gamma_{\rm pole}=42.1$ keV ($48\pm 2$ keV), $a = (-6.97+1.78i)$ fm ($-7.16+1.85i$ fm), $r_g(|g|=5.1)=-11.69$ fm ($-11.9$ fm), $r_g(|g|=4.3)=-16.44$ fm ($-16.9$ fm), and $Z_W(|g|=5.1)=0.521$ ($0.52$).

### 1.3 Benchmark 1B: Ampuku, Yamaguchi & Harada (`2511.13003` Table 2)

Implementing `2511.13003` Eqs. (4)–(9) with sharp cutoff $\Lambda = 0.50$ GeV and $\Gamma_{D^{*0}} = 56.2$ keV on the 19 non-empty 200 keV bins in $[3.873, 3.877]$ GeV reproduces all three Table 2 solutions:

| Solution (`2511.13003`) | $(\beta/\alpha, C_0, C_1, g_0, m_{4q})$ | Pole $\delta E - i\Gamma/2$ [keV] | $\Gamma_{\rm pole}$ [keV] | Our $\chi^2_{19}$ | Published $\chi^2_{19}$ |
|---|---|---:|---:|---:|---:|
| `M+C` | $(0.29, -1.38, -0.31, 0.14, 3.8757)$ | $-298.6 - 3.1i$ | **$6.2$** | $18.53$ | $15.0$ |
| `Mol.1` | $(0.058, -22.9, -20.2, 0, -)$ | $-349.7 - 40.5i$ | $80.9$ | $16.41$ | $16.0$ |
| `Mol.2` | $(0.93, -29.5, -23.6, 0, -)$ | $-351.9 - 34.5i$ | $69.1$ | $14.79$ | $15.9$ |

Note two critical structural features immediately exposed by this reproduction: (1) `M+C` has an ultra-narrow intrinsic width $\Gamma_{\rm pole} = 6.2$ keV ($8\times$ narrower than LHCb's $48$ keV) and 4-digit rounding of $m_{4q}=3.8757$ GeV shifts its pole from $-311$ keV to $-298.6$ keV ($\chi^2_{19}$ from $15.0$ to $18.53$); (2) `Mol.2` has a second deep $D^{*+}D^0$ bound pole $6.16$ MeV below $E_{\rm th1}$ and $C_1 = -23.6 < -20.38\text{ GeV}^{-2}$, which binds an isovector $T_{cc}^{++}$.

### 1.4 Benchmark 1C: Du et al. (`2110.13765` Schemes I–III, Tables 2–4)

Solving our 4-channel momentum-space LSE (`tcc_core.py`, $N_{\rm GL}=96$, $\Lambda=0.5$ GeV sharp, $\theta=0.20$ rad) at Du et al.'s Table 1 couplings $v_0 \in \{-23.34, -22.88, -5.04\}\text{ GeV}^{-2}$ reproduces Schemes I–III poles, couplings, compositeness, and ERE parameters:

| Scheme | $v_0$ [$\text{GeV}^{-2}$] | Our Pole [keV] | Du Table 2 [keV] | $g_1$ [GeV] (Du) | $g_2$ [GeV] (Du) | $X_1(S)$ | $X_2(S)$ | $X_{\rm OPE}$ | Sum-rule err | $a_{\rm phys}$ [fm] (Du) | $a_0$ [fm] (Du) | $r_0$ [fm] (Du) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| I | $-23.34$ | $-370.74 - 37.56i$ | $-368 - 37i$ | $1.027 - 0.002i$ | $-1.027 + 0.002i$ | $0.7055$ | $0.2945$ | $0.0000$ | $9.8\times 10^{-9}$ | $-7.34+1.96i$ ($-7.38+1.96i$) | $-6.28-0.05i$ ($-6.31+0.05i$) | $-2.56$ ($-2.78$) |
| II | $-22.88$ | $-330.80 - 17.62i$ | $-333 - 18i$ | $1.003 - 0.010i$ | $-1.003 + 0.010i$ | $0.7140$ | $0.2860$ | $0.0000$ | $1.2\times 10^{-8}$ | $-8.02+1.90i$ ($-8.00+1.88i$) | $-6.67-0.33i$ ($-6.64-0.10i$) | $-2.60$ ($-2.80$) |
| III | $-5.04$ | $-358.29 - 28.18i$ | $-356 - 28i$ | $1.033 - 0.006i$ ($1.03-0.01i$) | $-0.992 + 0.014i$ ($-0.99+0.01i$) | $0.7039$ | $0.2522$ | $0.0206$ | $1.1\times 10^{-8}$ | $-7.88+1.66i$ ($-7.76+2.44i$) | $-6.55-0.41i$ ($-6.72-0.10i$) | $-2.14$ ($-2.40\pm 0.85$) |

*Note on $r_0$ definition:* Because the $D^{*0}D^+$ threshold ($\Delta_{\rm th}=1.41$ MeV, $\kappa_2 = \sqrt{2\mu_{0c}\Delta_{\rm th}}=52.2$ MeV) lies close to the $T_{cc}^+$ binding momentum ($\gamma_p \approx 26.3$ MeV) while the 3-body OPE logarithmic branch point lies at $k_{\rm lhc}^2 \approx 4.08\times 10^{-4}\text{ GeV}^2$ ($|k_{\rm lhc}|\approx 20.2$ MeV), direct $k^2$-differentiation around $M_{\rm bp}$ suffers from the nearby OPE cut and $p$-dependent $\Gamma_c(M,p)$. Evaluating $r_0$ via the exact pole–threshold identity $r_0 = \operatorname{Re}\big[2(i k_p - 1/a_0)/k_p^2\big]$ with $M_{\rm bp} = E_{\rm th1} - \frac{i}{2}\Gamma_c(M_{\rm bp},0)$ (cross-checked against the pole-residue identity $r_0^{\rm (res)} = \operatorname{Re}[i/k_p - (2\pi/\mu_{c0}^2)(2 M_p/g_1^2)] = -2.13$ fm in Scheme III) is completely immune to the OPE branch cut, converges to 6 digits in $N_{\rm GL}$, and differs from the $k=0$ Taylor derivative solely by the exact coupled-channel threshold curvature $\Delta r_{\rm IB}(k_p^2) - \Delta r_{\rm IB}(0) \approx +0.20$ fm (which cancels identically in $r_{\rm short} = r_0 - r_0^{\rm mol}(\Lambda)$).

---

## 2. Full Dynamical Coupled-Channel 3-Body LSE: Unitarity, Contour Independence & Convergence

### 2.1 Dynamical Formulation & Exact Generalized Sum Rule

We solve the coupled-channel LSE in the 4-channel particle basis $\{D^{*+}D^0(S),\, D^{*0}D^+(S),\, D^{*+}D^0(D),\, D^{*0}D^+(D)\}$:
$$T_{\alpha\gamma}(M,p,p') = V_{\alpha\gamma}(M,p,p') - \sum_{\beta=1}^4 \int_{\mathcal{C}} \frac{q^2\,dq}{2\pi^2}\, V_{\alpha\beta}(M,p,q)\, G_\beta(M,q)\, T_{\beta\gamma}(M,q,p'),$$
with $V = V_{\rm SR} + V_{\rm OPE}(M,p,p')$, where $V_{\rm OPE}$ is the full TOPT $u$-channel $S+D$-wave one-pion exchange matrix (`2110.13765` Eqs. 16–20) regulated by $f_{\rm reg}(p)f_{\rm reg}(p')$ for smooth regulators (`gaussian`: $e^{-(p/\Lambda)^2}$; `dipole`: $(1+p^2/\Lambda^2)^{-1}$) or sharp cutoff $q\le\Lambda$, and the short-range $S$-wave potential is
$$V_{\rm SR}^{I=0}(M,p,p') = \left[C_0 + C_2(p^2+p'^2) + \frac{g_0^2}{M - m_{4q}}\right] f_{\rm reg}(p) f_{\rm reg}(p'), \qquad V_{\rm SR}^{I=1}(p,p') = C_1 f_{\rm reg}(p) f_{\rm reg}(p').$$
The two-body propagators $G_1 = G_3$ ($D^{*+}D^0$) and $G_2 = G_4$ ($D^{*0}D^+$) carry the exact energy- and momentum-dependent 3-body $D\pi$ self-energies (`2110.13765` Eqs. 24–27) plus $D\gamma$ radiative widths, with the RS-II branch cut of $\Sigma_{ijk}(M,p)$ rotated to $\arg(z) = -\pi/2$ so analytic continuation onto RS-II ($\operatorname{Im} M < 0$) across the 3-body cut is smooth.

Using the exact homogeneous vertex equation $|\Gamma\rangle = -V(M_p)G(M_p)|\Gamma\rangle$ extracted via an 8-point Cauchy circle around $M_p$, the residue normalization satisfies the **exact generalized Weinberg–Gamermann–Hyodo sum rule**:
$$\underbrace{\sum_{\alpha=1}^4 \int_{\mathcal{C}} \frac{q^2\,dq}{2\pi^2}\,\Gamma_\alpha(q)^2 \frac{\partial G_\alpha}{\partial M}\bigg|_{M_p}}_{X_{\rm mol} = X_1(S)+X_2(S)+X_3(D)+X_4(D)} \;\underbrace{- \langle\psi|\frac{\partial V_{\rm OPE}}{\partial M}\bigg|_{M_p}|\psi\rangle}_{X_{\rm OPE}} \;+\; \underbrace{\frac{\langle v_c|\psi\rangle^2}{(M_p - m_{4q})^2}}_{Z_{\rm bare}} = 1 + 0i,$$
where $|\psi\rangle = G(M_p)|\Gamma\rangle$ and $|v_c\rangle = \frac{g_0}{\sqrt{2}} f_{\rm reg}(q)(1,-1,0,0)^T$. Every pole computed in this study verifies $|X_{\rm mol} + X_{\rm OPE} + Z_{\rm bare} - 1| < 1.2\times 10^{-8}$.

For likelihood fitting, we derive an **exact Sherman–Morrison–Woodbury reduction** (`FastWoodburyLSE`): factoring the rank-$r$ ($r=2$ or $4$ with $C_2$) short-range potential $V_{\rm SR} = U_R C(M) U_R^T$ isolates the pole-free OPE resolvent $M_0(M) = U_R^T G (I + V_{\rm OPE} G)^{-1} U_R$ and exact 3-body Dalitz Hermitian matrix $H_{3b}(M)$ (computed with pole-adapted $\arctan$ diagonal + double-$\operatorname{asinh}$ interference quadrature to eliminate all on-shell $D^{*+}$ peak aliasing above $E_{\rm th1}$). This reproduces the full dense $4N\times 4N$ LSE to **$1.55\times 10^{-14}$** while running $10^4\times$ faster.

### 2.2 Exact 3-Body Unitarity & Contour-Angle Independence

1. **Exact 3-body matrix optical theorem** (at $M = E_{\rm th1} - 0.5\text{ MeV} = 3.87460$ GeV, above the $D^0D^0\pi^+$ and $D^0D^+\pi^0$ 3-body cuts, $\Gamma_{\rm rad}=0$, real axis $\theta=0$, $N_{\rm GL}=64$):
   $$\frac{\|\tilde{T} - \tilde{T}^\dagger - [(I - \tilde{T}G)(V - V^\dagger)(I - G^\dagger \tilde{T}^\dagger) - \tilde{T}(G - G^\dagger)\tilde{T}^\dagger]\|_F}{\|\tilde{T} - \tilde{T}^\dagger\|_F} = \mathbf{2.45\times 10^{-15}}.$$
   The corresponding production forward optical theorem for $U = (I+VG)^{-1}P$ holds to **$3.89\times 10^{-16}$**.
2. **Contour-angle independence** ($\theta = 0.15$ vs $0.25$ rad at $N_{\rm GL} = 96$): For smooth regulators (`gaussian`, `dipole`), we use a two-panel closed-bump contour whose Panel 1 ($q(t) = t - i\tan\theta\,t(1-t/q_{\rm split})^2$ on $[0, q_{\rm split}]$) clears the 3-body cut ($p_{3b}\approx 0.104$ GeV) and joins the purely real Panel 2 ($[q_{\rm split}, q_{\max}/\infty)$) with zero slope, avoiding both large-$q$ Gaussian oscillations and dipole poles at $q = \pm i\Lambda$:

| Regulator & Cutoff | $C_0$ [$\text{GeV}^{-2}$] | $\delta E(\theta=0.15)$ [keV] | $\Gamma(\theta=0.15)$ [keV] | $|M_{\rm pole}(0.15) - M_{\rm pole}(0.25)|$ [keV] |
|---|---:|---:|---:|---:|
| Sharp, $\Lambda = 0.5$ GeV | $-5.047$ | $-361.04$ | $56.21$ | **$3.34\times 10^{-7}$** |
| Sharp, $\Lambda = 1.0$ GeV | $+15.855$ | $-361.08$ | $57.41$ | **$2.53\times 10^{-5}$** |
| Gaussian, $\Lambda = 0.5$ GeV | $-23.304$ | $-361.20$ | $60.31$ | **$5.29\times 10^{-4}$** |
| Gaussian, $\Lambda = 0.7$ GeV | $-7.931$ | $-361.12$ | $58.19$ | **$5.15\times 10^{-4}$** |
| Gaussian, $\Lambda = 1.0$ GeV | $+4.339$ | $-361.08$ | $57.18$ | **$5.09\times 10^{-4}$** |
| Dipole, $\Lambda = 0.7$ GeV | $+1.617$ | $-361.11$ | $58.02$ | **$5.14\times 10^{-4}$** |
| Dipole, $\Lambda = 1.0$ GeV | $+12.948$ | $-361.09$ | $57.47$ | **$5.15\times 10^{-4}$** |

All 7 configurations are path-independent to $<0.6$ eV ($<2\times 10^{-10}$ relative to $M_{T_{cc}}$).

### 2.3 Gauss–Legendre Mesh Convergence ($N_{\rm GL} = 32, 64, 96, 128$)

We rely on $N_{\rm GL}=96$ for our primary profile scan ($N_{\rm GL}=64$ for the 21-row systematics matrix) and verify one size beyond at $N_{\rm GL}=128$ for both the pure-molecular (`Scheme III`, $v_0=-5.04\text{ GeV}^{-2}$) and compact-hybrid ($\lambda_Z = 1200\text{ GeV}^{-3}$, $Z_{\rm bare}\approx 0.335$) benchmarks ($\Lambda=0.5$ GeV sharp, $\theta=0.20$ rad):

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

Between $N_{\rm GL}=96$ and $N_{\rm GL}=128$, $|\Delta\delta E| < 10^{-9}$ keV, $|\Delta\Gamma| < 2\times 10^{-8}$ keV, $|\Delta Z_{\rm bare}| < 2\times 10^{-11}$, and $|\Delta r_0| \le 2\times 10^{-4}$ fm (and on the identical 13-point $\lambda_Z$ profile grid, the 90% CL bound shifts by only $0.0002$ between $N_{\rm GL}=64$ and $96$).

---

## 3. Systematic Lifting of the Ampuku et al. (`2511.13003`) 3-Solution Degeneracy

Matching `2511.13003` Eq. (8) ($K_{t,u} = \alpha(1 + G_{\rm Amp,1} T_{11}) + \beta G_{\rm Amp,2} T_{12}$) with $G_{\rm LSE} = -G_{\rm Amp}$ and $T_{\rm LSE} = T_{\rm Amp}$ requires $P_2 / P_1 = +\beta/\alpha$ (so $P_2 = +0.29, +0.058, +0.93$ for `M+C`, `Mol.1`, `Mol.2`, verified to match Benchmark 1B $\chi^2_{19}$ to $<0.2$). Table 3 below tracks each branch across the exact sequence of constraints: (0) 19-bin 200 keV background-free $\chi^2_{19}$ (`2511.13003` setup), (i) full 867-event unbinned LHCb likelihood + $B_2$ background ($\Delta(-2\ln\mathcal{L})_{\rm eff}$ and $\chi^2_{57}$) plus near-threshold $D^0D^0$ (`Fig 4a`, first 16 bins) and $D^+D^0$ (`Fig 4b`, first 16 bins) spectra, (ii) 2025 lattice-QCD $I=1$ repulsion ($a_0^{I=1} \in [-1,0]$ fm from Meng et al. `2411.06266` and Prelovsek et al. `2504.03473`) + LHCb `Fig 5b` ($D^+D^0\pi^+$), and (iii) full 4-channel $S+D$ OPE + exact 3-body $DD\pi$ cut:

| Model / Step | $\chi^2_{19}$ | $\Delta(-2\ln\mathcal{L})_{\rm eff}$ (867 ev) | $\chi^2_{57}$ | $\chi^2_{4a}$ ($D^0D^0$) | $\chi^2_{4b}$ ($D^+D^0$) | $\Gamma_{\rm pole}$ [keV] | $Z_{\rm bare}$ | $I=1$ ($D^{*+}D^+$) Status |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `Ampuku M+C` ($P_2=+0.29$, exact $-311$ keV) | $18.35$ | **$168.12$** | $151.9$ | $78.2$ | $30.5$ | $6.1$ | $0.920$ | Unbound ($a_0^{I=1}=+0.01$ fm) |
| `Ampuku M+C` ($P_2=+0.29$, refit $m_{4q}$) | $23.64$ | **$161.47$** | $148.1$ | $79.2$ | $30.8$ | $7.2$ | $0.906$ | Unbound ($a_0^{I=1}=+0.01$ fm) |
| `Ampuku Mol.1` ($P_2=+0.058$, $C_1=-20.2$) | $16.39$ | **$10.59$** | $61.0$ | $78.7$ | $30.4$ | $80.8$ | $0.000$ | **Unphysical virtual $a_0^{I=1}=+70.80$ fm** |
| `Ampuku Mol.2` ($P_2=+0.93$, $C_1=-23.6$) | $14.82$ | **$2.30$** | $49.7$ | $78.7$ | $30.3$ | $68.6$ | $0.000$ | **BOUND $T_{cc}^{++}$ at $3.8788$ GeV ($E_B=1.10$ MeV)** |
| Step (i): Phys. Mol. Scheme I ($C_1=0$) | $16.30$ | $0.00$ | $49.6$ | $78.2$ | $30.2$ | $74.9$ | $0.000$ | Unbound ($a_0^{I=1}=0.00$ fm) |
| Step (ii): Phys. Mol. Scheme I + Lattice $I=1$ | $16.27$ | $0.02$ | $49.5$ | $78.2$ | $30.2$ | $74.2$ | $0.000$ | Repulsive ($a_0^{I=1}=-0.41$ fm) |
| Step (iii): Full 3-body + $S+D$ OPE ($C_1=0$) | $15.34$ | $0.79$ | $49.5$ | $78.2$ | $30.2$ | $55.2$ | $0.000$ | Unbound ($a_0^{I=1}=0.00$ fm) |
| **Step (iii): Full 3-body + OPE + Lattice $I=1$** | **$15.56$** | **$1.06$** | **$49.6$** | **$78.3$** | **$30.3$** | **$54.3$** | **$0.000$** | **Repulsive ($a_0^{I=1}=-0.41$ fm)** |
| **Step (iii) Compact-dom. refit ($Z=0.892$)** | **$27.59$** | **$17.85$ ($\Delta=+16.79$)** | **$60.1$** | **$78.3$** | **$30.4$** | **$6.1$** | **$0.892$** | Repulsive ($a_0^{I=1}=-0.41$ fm) |

*Key physical mechanisms lifting the degeneracy:*
1. **Full-spectrum exclusion of compact `M+C`:** In `2511.13003`, omitting $B_2$ and fitting only 19 bins in $[3.873, 3.877]$ GeV hid both `M+C`'s ultra-narrow intrinsic width ($\Gamma_{\rm pole}=6.1$ keV) and its tree-level continuum + in-window bare mass ($m_{4q}=3.8757$ GeV), which produce a severe above-threshold distortion on $[3.871, 3.900]$ GeV ($\Delta(-2\ln\mathcal{L})_{\rm eff}=168.12$, or $161.47$ after refitting $m_{4q}$). Removing the in-window $m_{4q}$ artifact completely by setting $m_{4q} = E_{\rm th1} + 50$ MeV and optimally refitting $C_0$ and $B_2$ inside the full 4-channel 3-body + OPE + lattice-$I=1$ framework still excludes a compact-dominated state ($Z_{\rm bare}=0.892$, $\Gamma_{\rm pole}=6.1$ keV) at **$4.1\sigma$** ($\Delta(-2\ln\mathcal{L})_{\rm eff} = 16.79$, raw $2\Delta\text{NLL}_w = 23.20$, $\Delta\chi^2_{57} = +10.5$).
2. **Essential role of the $I=1$ constraint in eliminating `Mol.2` (and `Mol.1`):** With the exact $P_2 = +0.93$ convention, `Ampuku Mol.2` fits the entire 867-event `Fig 1` spectrum reasonably well ($\Delta(-2\ln\mathcal{L})_{\rm eff} = 2.30$, $\chi^2_{57} = 49.7$)—demonstrating quantitatively that `Fig 1` alone cannot lift `Mol.2`. Instead, `Mol.2` is **decisively ruled out by isovector dynamics**: in the $D^{*+}D^+$ ($I=1$) channel ($E_{\rm th}^{++} = 3.87992$ GeV, $\Lambda=0.5$ GeV), the critical binding coupling is $C_1^{\rm crit} = -\pi^2/(\mu_{++}\Lambda) = -20.38\text{ GeV}^{-2}$, so `Mol.2` ($C_1 = -23.6$) predicts a **bound doubly charged $T_{cc}^{++}$ at $M=3.8788$ GeV ($E_B=1.10$ MeV)** (plus a second deep $D^{*+}D^0$ bound pole $6.16$ MeV below $E_{\rm th1}$), while `Mol.1` ($C_1=-20.2$) sits $0.9\%$ from binding ($a_0^{I=1} = +70.80$ fm) and is already disfavored on `Fig 1` ($\Delta=10.59$). Both contradict lattice QCD ($I=1$ weakly repulsive, $a_0^{I=1} \in [-1,0]$ fm, `2411.06266`, `2504.03473`) and LHCb `Fig 5b` ($D^+D^0\pi^+$), which observes only $1.16 \pm 1.16$ events in $[3.876, 3.879]$ GeV ($6.80 \pm 3.77$ in $[3.879, 3.882]$ GeV; total $6.21 \pm 6.78$ across $[3.876, 3.885]$ GeV—consistent with zero, vs $\sim 186$ signal events in $T_{cc}^+$).
3. **Role of OPE + 3-body cut & $DD$ spectra:** While $D^0D^0$ (`Fig 4a`) and $D^+D^0$ (`Fig 4b`) have low sensitivity to $Z$ (their 500 keV binning integrates over the $T_{cc}^+$ line shape, giving $\chi^2_{4a}\approx 78.3$ and $\chi^2_{4b}\approx 30.3$), switching on $S+D$ OPE + exact 3-body $DD\pi$ dynamics lowers the molecular width from $74.2$ keV to $54.3$ keV—matching LHCb ($48\pm 2$ keV) and Du et al. ($56$ keV) at identical $\chi^2_{57}=49.6$.

---

## 4. Scheme- & Regulator-Explicit Profile-Likelihood Bounds on $Z$ and $r_{\rm short}$

### 4.1 Parametrization, Bare-Mass Universality & Four Compositeness Definitions

Because at $\Lambda \ge 0.7$ GeV the $S$–$D$ OPE tensor attraction requires a positive counterterm $C_0(\Lambda) > 0$, setting $C_0=0$ fails at larger cutoffs and places an artificial CDD zero inside the LHCb window $[3.871, 3.900]$ GeV. Instead, we write $V_{\rm SR}^{I=0}(M) = C_0 + g_0^2/(M-m_{4q})$ with physical bare mass $m_{4q} = E_{\rm th1} + \Delta m_{4q}$ (nominal $\Delta m_{4q} = +50$ MeV, $m_{4q} = 3.9251$ GeV), scan the bare-coupling strength $\lambda_Z = g_0^2/(m_{4q} - M_{\rm ref})^2 = -\partial V_{\rm SR}/\partial M \in [0, 20000]\text{ GeV}^{-3}$ (smoothly spanning $Z_{\rm bare} \in [0, 0.895]$ at *every* cutoff and regulator), and profile $C_0$ plus all template yields $(N_s, a_0, \dots, a_n)$ at every point. As verified explicitly in Section 5, the likelihood profile as a function of $Z_{\rm bare}$ is invariant across $\Delta m_{4q} \in \{20, 50, 200\}$ MeV to $\pm 0.008$.

At every scan point, we evaluate **all four compositeness/compactness definitions**:
1. **Explicit bare-state Fock weight $Z_{\rm bare}$:** exact bare-core term $\langle v_c|\psi\rangle^2/(M_p - m_{4q})^2$ in the exact sum rule $X_{\rm mol} + X_{\rm OPE} + Z_{\rm bare} = 1$.
2. **Complex-pole residue compactness $Z_{\rm res}$:** $Z_{\rm res} = 1 - \operatorname{Re}(X_{\rm mol} + X_{\rm OPE})$, verified equal to $Z_{\rm bare}$ to $<10^{-8}$; we also compute the naive 2-channel $S$-wave deficit $Z_{\rm res}^{(2S)} = 1 - \operatorname{Re}(X_1(S)+X_2(S))$ (which at $Z_{\rm bare}=0$ equals $0.0456$, reflecting $2.4\%$ $D$-wave molecular probability plus $2.1\%$ OPE energy dependence rather than a compact core).
3. **Baru–Hanhart spectral density integral $Z_{\rm BH}(\Delta)$:** $Z_{\rm BH}(\Delta) = \int_{M_p-\Delta}^{M_p+\Delta} w_{\rm BH}(M)\,dM$, where $w_{\rm BH}(M) = -\frac{1}{\pi}\operatorname{Im}[M - m_{4q} - \Sigma_c(M)]^{-1}$ uses the exact dressed bare-state self-energy $\Sigma_c(M)$ in the full 4-channel $DD\pi$ + OPE background, evaluated for $\Delta \in \{0.5, 1.0, 2.0\}$ MeV.
4. **Weinberg / ERE compositeness ($Z_W^{\rm sub}$, $Z_W^{\rm raw}$) & OPE-subtracted $r_{\rm short}$:** Separating $r_0$ into exact coupled-channel isospin splitting $\Delta r_{\rm IB} = -(\mu_{0c}/\mu_{c0})^2/\sqrt{2\mu_{0c}\Delta_{\rm th}} = -3.7809$ fm (`-3.781` fm; cf. `2110.13765` Eq. 40), finite-range OPE + regulator shift $r_{\rm OPE+reg}(\Lambda) = r_0^{\rm mol}(\Lambda) - \Delta r_{\rm IB}$ ($+1.25$ fm at $\Lambda=0.5$ GeV sharp, of which $r_0^{\rm III} - r_0^{\rm II} = +0.47$ fm is physical 3-body OPE—noting that unlike lattice QCD at $m_\pi > \Delta M$ in Du–Guo–Wu `2502.19774` Eqs. 16–18 where $\mu_{\rm ex}^2 > 0$ creates a below-threshold lhc, at physical $m_\pi < m_{D^*}-m_D$ one has $\mu_{\rm ex}^2 < 0$ promoting the lhc into the 3-body $DD\pi$ cut treated exactly by our LSE), and genuine short-range/compact effective range $r_{\rm short} \equiv r_0 - r_0^{\rm mol}(\Lambda) \le 0$:
   $$Z_W^{\rm sub} = 1 - \left(1 + 2\left|\frac{r_{\rm short}}{\operatorname{Re} a_0}\right|\right)^{-1/2}, \qquad Z_W^{\rm raw} = 1 - \left(1 + 2\left|\frac{r_0}{\operatorname{Re} a_0}\right|\right)^{-1/2}.$$

### 4.2 Nominal Full-Dynamics Profile-Likelihood Scan ($N_{\rm GL}=96$, $\Lambda=0.5$ GeV sharp)

| $\lambda_Z$ [$\text{GeV}^{-3}$] | $Z_{\rm bare}$ ($=Z_{\rm res}$) | $Z_{\rm BH}(0.5/1.0/2.0)$ | $Z_W^{\rm sub}$ ($Z_W^{\rm raw}$) | $\delta m_p$ [keV] | $\Gamma_p$ [keV] | $a_0$ [fm] | $r_0$ [fm] | $r_{\rm short}$ [fm] | $\Delta(-2\ln\mathcal{L})_{\rm eff}$ | $2\Delta\text{NLL}_w$ | $\chi^2_{57}$ |
|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $0$ | $0.000$ | $0.000 / 0.000 / 0.000$ | $0.000$ ($0.257$) | $-376.5$ | $54.3$ | $-6.22$ | $-2.53$ | $0.00$ | **$0.00$** | $0.00$ | $49.6$ |
| $50$ | $0.022$ | $0.021 / 0.024 / 0.027$ | $0.032$ ($0.273$) | $-376.2$ | $53.1$ | $-6.15$ | $-2.74$ | $-0.21$ | $0.13$ | $0.18$ | $49.6$ |
| $150$ | $0.062$ | $0.061 / 0.068 / 0.076$ | $0.089$ ($0.301$) | $-375.5$ | $50.9$ | $-6.01$ | $-3.15$ | $-0.62$ | $0.39$ | $0.54$ | $49.7$ |
| $300$ | $0.117$ | $0.115 / 0.127 / 0.143$ | $0.161$ ($0.339$) | $-374.5$ | $48.0$ | $-5.82$ | $-3.76$ | $-1.23$ | $0.77$ | $1.07$ | $49.8$ |
| $500$ | $0.180$ | $0.178 / 0.196 / 0.219$ | $0.240$ ($0.384$) | $-373.2$ | $44.6$ | $-5.58$ | $-4.57$ | $-2.04$ | $1.25$ | $1.72$ | $50.0$ |
| $800$ | $0.260$ | $0.258 / 0.282 / 0.312$ | $0.330$ ($0.440$) | $-371.3$ | $40.3$ | $-5.27$ | $-5.76$ | $-3.23$ | $1.93$ | $2.66$ | $50.3$ |
| $1200$ | $0.345$ | $0.342 / 0.372 / 0.407$ | $0.418$ ($0.499$) | $-369.0$ | $35.8$ | $-4.91$ | $-7.33$ | $-4.81$ | $2.81$ | $3.88$ | $50.8$ |
| $1700$ | $0.427$ | $0.425 / 0.458 / 0.496$ | $0.498$ ($0.556$) | $-366.2$ | $31.4$ | $-4.54$ | $-9.26$ | $-6.73$ | $3.88$ | $5.36$ | $51.4$ |
| $2400$ | $0.512$ | $0.511 / 0.546 / 0.585$ | $0.575$ ($0.616$) | $-362.6$ | $26.9$ | $-4.12$ | $-11.87$ | $-9.34$ | $5.28$ | $7.29$ | $52.3$ |
| $3600$ | $0.610$ | $0.612 / 0.646 / 0.683$ | $0.659$ ($0.684$) | $-357.3$ | $21.6$ | $-3.58$ | $-16.17$ | $-13.64$ | $7.33$ | $10.13$ | $53.7$ |
| $6000$ | $0.722$ | $0.727 / 0.757 / 0.787$ | $0.749$ ($0.762$) | $-350.0$ | $15.5$ | $-2.90$ | $-24.13$ | $-21.60$ | $10.35$ | $14.29$ | $55.8$ |
| $12000$ | $0.837$ | $0.844 / 0.865 / 0.884$ | $0.838$ ($0.843$) | $-341.8$ | $9.2$ | $-2.07$ | $-40.86$ | $-38.33$ | $14.43$ | $19.93$ | $58.6$ |
| $20000$ | $0.895$ | $0.901 / 0.915 / 0.928$ | $0.881$ ($0.883$) | $-338.1$ | $5.9$ | $-1.60$ | $-57.97$ | $-55.44$ | $16.95$ | $23.41$ | $60.2$ |

**Summary of nominal 68% / 90% / 95% CL upper bounds across statistical estimators (PCHIP interpolation):**

| Estimator | CL | $Z_{\rm bare}$ ($=Z_{\rm res}$) | $Z_{\rm BH}(1\text{ MeV})$ | $Z_W^{\rm sub}$ | $Z_W^{\rm raw}$ | $-r_{\rm short}$ [fm] | $-r_0$ [fm] |
|---|---|---:|---:|---:|---:|---:|---:|
| **sPlot-scaled unbinned** ($2 s_W \Delta\text{NLL}_w$, **primary**) | 68% | $< 0.148$ | $< 0.161$ | $< 0.200$ | $< 0.361$ | $< 1.61$ | $< 4.14$ |
| **sPlot-scaled unbinned** ($2 s_W \Delta\text{NLL}_w$, **primary**) | **90%** | **$< 0.336$** | **$< 0.362$** | **$< 0.409$** | **$< 0.493$** | **$< 4.61$** | **$< 7.14$** |
| **sPlot-scaled unbinned** ($2 s_W \Delta\text{NLL}_w$, **primary**) | **95%** | **$< 0.424$** | **$< 0.455$** | **$< 0.495$** | **$< 0.554$** | **$< 6.65$** | **$< 9.18$** |
| Unscaled weighted unbinned ($2\Delta\text{NLL}_w$) | 90% / 95% | $< 0.263 / 0.342$ | $< 0.285 / 0.369$ | $< 0.333 / 0.416$ | $< 0.442 / 0.497$ | $< 3.29 / 4.75$ | $< 5.82 / 7.28$ |
| Binned 500 keV $\Delta\chi^2_{57}$ (information-loss check) | 90% / 95% | $< 0.510 / 0.592$ | $< 0.544 / 0.628$ | $< 0.573 / 0.644$ | $< 0.614 / 0.671$ | $< 9.28 / 12.68$ | $< 11.81 / 15.21$ |

### 4.3 Smooth Derivative Counterterm $C_2(p^2 + p'^2)$ Check (No Explicit CDD Pole)

Varying the NLO contact range counterterm $C_2 \in [-20, +40]\text{ GeV}^{-4}$ (profiling $C_0$ with $g_0=0$) shifts $r_0$ smoothly by only $\Delta r_0 \in [-0.35, +0.50]$ fm (well inside the EFT range $r_0 \in [-2.88, -2.03]$ fm, $\Gamma_{\rm pole} \in [52.8, 56.5]$ keV) with a nearly flat likelihood $|\Delta(-2\ln\mathcal{L})_{\rm eff}| < 0.27$. This confirms that smooth EFT NLO range corrections of natural size $\sim \Lambda^{-1}$ cannot mimic a large negative effective range ($r_{\rm short} \lesssim -5$ fm), which specifically requires an explicit compact/CDD pole, while natural-size $C_2$ remains completely allowed by Run 1+2 data.

---

## 5. Full 21-Variant Systematics Matrix (Regulator, Cutoff, Resolution, Background, Lattice $I=1$, Bare Mass & Production)

All entries below report the sPlot-scaled ($2 s_W \Delta\text{NLL}_w$) 90% and 95% CL upper bounds on the identical 13-point $\lambda_Z$ grid with PCHIP interpolation ($N_{\rm GL}=64$; nominal $N_{\rm GL}=64$ gives $0.3356$ vs $0.3358$ at $N_{\rm GL}=96$, confirming true mesh convergence $<0.0002$). For $\Lambda \ge 0.7$ GeV sharp and $\Lambda=1.0$ GeV dipole, the Wigner hard-sphere saturation limit $|a_{0,\max}^{I=1}(\Lambda)| = (\pi/2\Lambda)\hbar c$ ($\approx 0.44, 0.31, 0.21$ fm at $\Lambda=0.7, 1.0, 1.5$ GeV) restricts any physical repulsive contact potential ($C_1 \ge 0$, no spurious $I=1$ bound state); our solver strictly enforces the monotone repulsive branch ($C_1$ saturating at $+40\text{ GeV}^{-2}$), cleanly avoiding the singular $1/r^3$ tensor-OPE $I=1$ bound-state limit cycle at $\Lambda = 1.5$ GeV.

| Systematic Configuration | $r_0^{\rm mol}$ [fm] | 90% CL $Z_{\rm bare}$ | 90% CL $Z_{\rm BH}(1)$ | 90% CL $Z_W^{\rm sub}$ | 90% CL $-r_{\rm short}$ [fm] | 95% CL $Z_{\rm bare}$ |
|---|---:|---:|---:|---:|---:|---:|
| **Nominal ($\Lambda=0.5$ sharp, $\Delta m_{4q}=50$)** | **$-2.53$** | **$< 0.336$** | **$< 0.362$** | **$< 0.409$** | **$< 4.61$** | **$< 0.424$** |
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
| Lattice $I=1$: $a_0^{I=1} = 0.0$ fm | $-2.12$ | $< 0.344$ | $< 0.373$ | $< 0.413$ | $< 4.76$ | $< 0.431$ |
| Lattice $I=1$: $a_0^{I=1} = -1.0$ fm | $-2.53$ | $< 0.336$ | $< 0.362$ | $< 0.409$ | $< 4.61$ | $< 0.424$ |
| Bare mass $\Delta m_{4q} = +5$ MeV | $-2.53$ | $< 0.263$ | $< 0.291$ | $< 0.347$ | $< 3.49$ | $< 0.363$ |
| Bare mass $\Delta m_{4q} = +20$ MeV | $-2.53$ | $< 0.347$ | $< 0.375$ | $< 0.423$ | $< 4.91$ | $< 0.430$ |
| Bare mass $\Delta m_{4q} = +200$ MeV | $-2.53$ | $< 0.331$ | $< 0.357$ | $< 0.403$ | $< 4.50$ | $< 0.421$ |
| Direct compact source ($c_4$ free) | $-2.53$ | $< 0.339$ | $< 0.366$ | $< 0.413$ | $< 4.71$ | $< 0.424$ |
| $S$-wave OPE only (no $D$-wave) | $-3.13$ | $< 0.323$ | $< 0.348$ | $< 0.411$ | $< 4.57$ | $< 0.410$ |
| No OPE (Scheme II 3-body) | $-2.91$ | $< 0.287$ | $< 0.314$ | $< 0.374$ | $< 4.01$ | $< 0.379$ |

*Physical notes on two edge cases in the matrix:*
- At $\Lambda = 1.5$ GeV sharp, the 90% CL bound (`0.339`) agrees tightly with all lower cutoffs, while the 95% CL bound rises slightly (`0.470` vs `0.424`–`0.440`) because the large positive OPE counterterm $C_0^{\rm mol} = +36.3\text{ GeV}^{-2}$ places the short-range potential zero $V_{\rm SR}^{I=0}(M_{\rm zero})=0$ at $M_{\rm zero} \approx E_{\rm th1} + C_0^{\rm mol}/\lambda_Z \in [3.883, 3.899]$ GeV inside the LHCb window at large $\lambda_Z$.
- At $\Delta m_{4q} = +5$ MeV, the bare state $m_{4q} = 3.8801$ GeV lies inside the LHCb fit window, producing an in-window amplitude zero (for $c_4=0$) or an excluded second peak (for $c_4\neq 0$), which tightens the bound to $Z_{\rm bare} < 0.263$ (90% CL); our nominal $\Delta m_{4q} = +50$ MeV ($\simeq +200$ MeV) is therefore strictly more conservative.

---

## 6. Context in 2025–2026 Literature, Scope & Honest Limitations

1. **Consistency with recent 2025–2026 EFT and lattice QCD studies:**
   - **Peng, Geng & Xie (`2611.11472`, Nov 2026)** analyzed $X(3872)$ and $T_{cc}(3875)^+$ jointly in a coupled-channel 3-body + OPE + meson-exchange-saturation framework with Born–Oppenheimer EFT spatial decomposition, finding a short-distance compact weight of **$1.3\text{--}14.4\%$** in $T_{cc}^+$ (for separation radii $0.5\text{--}1.5$ fm)—completely compatible with our experimental profile-likelihood interval ($Z_{\rm bare} < 0.148$ at 68% CL, $< 0.336$ at 90% CL).
   - **Kang & Ding (`2412.19597`, updated May 2025)** fitted the $D^0D^0\pi^+$ mass spectrum with a single-channel CDD-pole model and inferred a predominantly compact compositeness $X = 0.23^{+0.40}_{-0.09}$ ($Z \approx 0.77^{+0.09}_{-0.40}$). In our full coupled-channel 3-body + OPE + lattice-$I=1$ unbinned fit, $Z_{\rm bare} = 0.77$ is disfavored by $\Delta(-2\ln\mathcal{L})_{\rm eff} \approx 12$ ($3.5\sigma$), and our 95% CL upper bound ($Z_{\rm bare} < 0.424$ nominal, $< 0.508$ across all 21 systematics) rules out compact-dominated ($Z > 0.51$) scenarios at $>95\%$ CL across all tested schemes.
   - **2026 lattice QCD advances:** **Lachini & Briceño (`2607.19009`, Jul 2026)** incorporated nonperturbative OPE into finite-volume $DD^*$ scattering at $m_\pi \approx 391$ MeV, and **Alharazin, Baião Raposo et al. (`2602.17204`, Feb 2026)** initiated the first full three-body relativistic field-theoretic $DD\pi$ lattice study on CLS ensembles—pointing toward future physical-pion-mass lattice determinations that will complement Run 3+4 LHCb data.
2. **No overclaim of $Z = 0$:** While pure-molecular dynamics ($Z_{\rm bare} = 0$) is the global maximum-likelihood solution and compact-dominated models ($Z_{\rm bare} \gtrsim 0.85$) are excluded at $>4\sigma$, the finite LHCb Run 1+2 statistics ($\sim 186$ signal events) and $\sim 400$ keV detector mass resolution still allow a compact admixture up to $Z_{\rm bare} < 0.336$ (90% CL nominal; $< 0.41$ conservatively across all 21 systematics including cubic background $B_3$). Resolving $Z_{\rm bare} = 0$ from $Z_{\rm bare} = 0.10\text{--}0.25$ requires higher-statistics LHCb Run 3+4 data and/or direct measurement of $T_{cc}^+$ radiative ($D^0D^+\gamma$) decays and physical-pion-mass lattice QCD.
3. **Nonrelativistic EFT / 3-body scope:** Following `2110.13765`, our LSE uses nonrelativistic $D^{(*)}$ and pion kinematics (well justified within the $\sim 30$ MeV fit window where $p/m_D < 0.08$), includes $S+D$ OPE and $D\pi + D\gamma$ widths, and treats $D^*D^*$ coupled-channel effects (threshold $\sim 142$ MeV higher) as absorbed into short-range contact interactions $C_0, C_2$.
4. **Weighted-likelihood calibration:** Because HEPData `ins1915358` provides sPlot-weighted events rather than raw multidimensional $(m_{D^0}, m_{D^0}, m_{D^0D^0\pi^+})$ data, we use the exact global asymptotic sPlot variance scaling $s_W = \sum w / \sum w^2 = 0.7239$ (strictly conservative relative to local peak $s_W^{\rm peak} = 0.8775$, and reported alongside unscaled $2\Delta\text{NLL}_w$ and binned $\Delta\chi^2_{57}$).

---

## 7. References (All Opened & Directly Verified)

- R. Aaij et al. (LHCb Collaboration), *Observation of an exotic narrow doubly charmed tetraquark*, Nature Phys. **18**, 751 (2022) [`arXiv:2109.01038`]; *Study of the doubly charmed tetraquark $T_{cc}^+$*, Nature Commun. **13**, 3351 (2022) [`arXiv:2109.01056`]; HEPData `ins1915358` (`10.17182/hepdata.113470.v1`).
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
