# Do Weakly and Strongly Mixed Localized Vibrations Share a Spectrum in Two-Dimensional Glasses?

## 1. Summary of Main Result

We test directly whether weakly mixed (small below-band, $N=256, 512$) and strongly hybridized (large, $N=2048, 4096$) quasi-localized vibrations (QLVs) share the same frequency density $D_{\rm loc}(\omega)$ in two-dimensional (2D) structural glasses prepared with the **identical quench protocol** ($T_{\rm melt}=2.5$ high-$T$ liquid melt, swap-MC equilibration at $T_p=0.20$, FIRE 2.0 + Newton-CG minimization to $|\mathbf{F}|_\infty \le 10^{-12}$, 100% converged), filtered strictly for exact $2\times 2$ area-preserving elastic-Hessian shear stability (`EH2_ok = 1`), and analyzed with **two independent hybridization-immune mode-demixing methods** (`PHM` and `cQLM`) using **bin-origin-free unbinned MLE exponents, integrated window densities $I_{\rm win}/N$, two-sample Kolmogorov-Smirnov (KS) tests, and bootstrap CIs over independent configurations**.

**Model**: 2D polydisperse inverse-power-law `IPL12` ($v \propto (\sigma_{ij}/r)^{12}$, $C^2$-smooth cutoff at $1.25\,\sigma_{ij}$, $\rho=1.0$, $\sigma_{\min}/\sigma_{\max}=0.45$, $\sigma_{ij}=\tfrac{1}{2}(\sigma_i+\sigma_j)(1-0.2|\sigma_i-\sigma_j|)$) at $T_p = 0.20$ across 5 system sizes spanning $16\times$ in $N$ ($4\times$ in $L$ and $\omega_{T1}$): $N=256$ (`n=300`, `278` EH-stable, $\omega_{T1}=0.850$), $N=512$ (`n=153`, `149` EH-stable, $\omega_{T1}=0.592$), $N=1024$ (`n=49`, `47` EH-stable, $\omega_{T1}=0.421$), $N=2048$ (`n=20`, `20` EH-stable, $\omega_{T1}=0.305$), and $N=4096$ (`n=8`, `8` EH-stable, $\omega_{T1}=0.209$). Plus a high-$T_p$ control `N=256, Tp=0.35` (`n=200`, `186` EH-stable).

### Verdict (`partial` — Clear Split Between Spectral Shape and Per-Particle Weight)

1. **Normalized spectral SHAPE agrees between weakly and strongly mixed regimes** (under identical demixing and matched frequency windows):
   - **`PHM` (`[0.25, 0.70]`)**: pooled small ($N\le 512$, $n=198$ modes) vs large ($N=4096$, $n=59$) gives `KS = 0.1567` ($p = 0.1894$); `N=256` vs `N=4096`: `KS = 0.1576` ($p = 0.3053$).
   - **`PHM` (`[0.25, 0.55]`, strictly below $\omega_{T1}(256)=0.850$ and $\omega_{T1}(512)=0.592$)**: pooled small ($n=88$) vs large ($n=32$) gives `KS = 0.1420` ($p = 0.6777$), with matching MLE exponents $\beta_S = 2.24$ vs $\beta_L = 2.42 \pm 0.49$.
   - **Independent `cQLM` (`[0.25, 0.70]`, $N=256\text{--}2048$)**: pooled small vs `N=2048` gives `KS = 0.1061` ($p = 0.7730$), with matching MLE exponents $\beta_S = 2.25$ vs $\beta_L = 2.27 \pm 0.46$.
2. **Per-particle spectral WEIGHT $I_{\rm win}/N$ does NOT remain $N$-independent — it increases logarithmically with $N$ in 2D**, accompanied by logarithmic growth of the median participation size $N_{\rm eff} = N\,e_{\rm PR}$ (signature of the 2D $1/r$ elastic far field, consistent with Kapteijns et al. arXiv:1803.11383):
   - **`PHM` (`[0.25, 0.70]`)**: $I_{\rm win}/N$ grows from `1.22e-3 ± 1.26e-4` (`N=256`) to `2.12e-3 ± 2.15e-4` (`N=2048`) and `1.80e-3 ± 2.05e-4` (`N=4096`); weighted fit $I_{\rm win} = a + b\ln N$ gives $b = (2.84 \pm 0.75)\times 10^{-4}$ (**$3.78\sigma$**, $\chi^2/\text{dof}=3.52/3$), $I_{4096}/I_{256}=1.473$ ($2.40\sigma$), and `N_eff_med` rises from `43.0` to `93.5` ($R^2 = 0.968$ vs $\ln N$).
   - **`PHM` (`[0.25, 0.55]`)**: $I_{\rm win}/N$ rises monotonically `5.34e-4 -> 6.55e-4 -> 6.86e-4 -> 9.03e-4 -> 9.77e-4`; $b = (1.57\pm 0.54)\times 10^{-4}$ (**$2.91\sigma$**, $\chi^2/\text{dof}=0.48/3$), $I_{4096}/I_{256}=1.829$ ($2.46\sigma$), `N_eff_med`: `41.3 -> 115.4` ($R^2 = 0.957$).
   - **Independent `cQLM` (`[0.25, 0.70]`, $N=256\text{--}2048$)**: $I_{\rm win}/N$ rises monotonically `8.01e-4 -> 9.18e-4 -> 1.04e-3 -> 1.20e-3`; $b = (1.84\pm 0.82)\times 10^{-4}$ (**$2.23\sigma$**, $\chi^2/\text{dof}=0.03/2$), $I_{2048}/I_{256}=1.494$ ($2.03\sigma$), `N_eff_med`: `43.7 -> 77.2` ($R^2 = 0.912$).
3. **Why un-demixed, unfiltered, or binned comparisons disagree**:
   - **Acoustic hybridization**: On `[0.25, 0.55]`, raw harmonic `I_win/N` explodes **3.07×** from `N=256` (`1.87e-3`) to `N=1024` (`5.73e-3`) and $\beta_{\rm MLE}$ collapses from **`4.00 ± 0.56`** to **`1.81 ± 0.15`** purely as $\omega_{T1} \propto L^{-1}$ sweeps into the window.
   - **Shear stability (`EH2`)**: At `N=256, Tp=0.20`, `22/300` (`7.3%`) of quenched configs are EH-unstable (`minEH2 = -5.23`, `G_xy = 0.197` vs `4.773`), hosting **2.9× more** low-frequency harmonic modes per config (`1.409` vs `0.486` in `[0.20, 0.55]`). Filtering to `EH2=1` raises `N=256` raw harmonic $\beta_{\rm MLE}$ on `[0.25, 0.55]` from `3.03 ± 0.40` to **`4.00 ± 0.56`** (at `N=256, Tp=0.35`, `3.11±0.24 -> 3.32±0.25`; for `N>=2048`, `fEH=1.000`).
   - **Bin-origin sensitivity (PRL 129.019901 erratum)**: Shifting uniform bin edges by `0.00, 0.02, 0.04` on the exact same `N=256` EH-stable harmonic sample swings log-binned slope across `3.78 ± 0.31`, `2.96 ± 0.39`, and `3.93 ± 0.51`. Our unbinned MLE removes this bias completely.
   - **Method dependence even below $\omega_{T1}$**: On `N=256` `[0.15, 0.55]` (strictly below $\omega_{T1}=0.850$), `harm`, `PHM`, and `cQLM` give distinct prefactors and effective exponents (`harm`: `1.90e-3`, $\beta=4.07$; `PHM`: `5.48e-4`, $\beta=2.77$; `cQLM`: `2.95e-4`, $\beta=2.61$), proving one must apply the **same** demixing operator in both regimes.

The verdict is `partial` rather than full `result` because: (i) the test covers one model (`IPL12`) and primarily one parent temperature ($T_p=0.20$, poorly annealed, where $\beta_{\rm eff}\approx 2.2\text{--}2.7$ rather than the deep ultra-stable $\omega^4$ asymptote; `Tp=0.101` and larger `N>=8192` PHM ensembles were deferred due to compute budget); (ii) `cQLM` at `N=4096` was not run (`N=256..2048` only); (iii) distinguishing a true $\ln N$ divergence from finite-window softening toward a constant asymptotic $I_\infty$ requires $N \ge 8192\text{--}32768$ at lower $T_p$.

---

## 2. Methods and Exact Demixing Functionals

### 2.1 Pseudoharmonic Modes (`PHM`) and Cubic Barrier Modes (`cQLM`)

We isolate unpinned, unhybridized localized excitations by minimizing two independent scale- and translation-invariant cost functionals over unit vectors $\mathbf{z} \in \mathbb{R}^{2N}$:
$$\mathcal{C}_{\rm PHM}(\mathbf{z}) = \frac{(\mathbf{z}^T\mathcal{H}\mathbf{z})^2}{\sum_{\langle ij\rangle}((\mathbf{z}_i-\mathbf{z}_j)\cdot\hat{\mathbf{r}}_{ij})^4}, \qquad \mathcal{B}_{\rm cQLM}(\mathbf{z}) = \frac{(\mathbf{z}^T\mathcal{H}\mathbf{z})^3}{(\mathcal{T}:\mathbf{z}\mathbf{z}\mathbf{z})^2}.$$
Both diverge as $\propto N$ for extended plane waves while remaining $O(1)$ for localized cores. We solve both via inverse-power fixed-point iteration $\mathbf{z}^{(t+1)} \propto \mathcal{H}^{-1}\mathbf{w}(\mathbf{z}^{(t)})$ (provably monotonically decreasing for `PHM` by Hölder + Cauchy-Schwarz inequalities; safeguarded damping for `cQLM`), seeded on a spatial grid ($\approx 2.5$ spacing, cavity-masked Phase 1) and **always polished in Phase 2 with the exact full unmasked, unpinned global $\mathcal{H}^{-1}$** to dimensionless gradient norm $<10^{-5}$, deduplicated by $|\mathbf{z}_\alpha\cdot\mathbf{z}_\beta| > 0.5$. One-to-one matching in `N=4096` pilot checks shows `PHM` and `cQLM` recover the same underlying excitations with $\omega$ agreeing to $\sim 1\%$ and shear couplings agreeing to $\sim 2\%$. Rare grazing-pair artifacts ($N_{\rm eff} < 3$) are checked explicitly; excluding or including them gives identical results in `[0.25, 0.70]` (`1.2225e-3` vs `1.2225e-3` at `N=256`, `1.8005e-3` vs `1.8005e-3` at `N=4096`).

### 2.2 Exact Shear Stability (`EH2`) and Unbinned Statistics

We compute the exact $2\times 2$ area-preserving shear elastic Hessian from Born-Huang moduli and CG-solved nonaffine responses ($G_{xy}=C_{22}^{\rm eff}$, $G_{\rm pure}=\tfrac{1}{4}(C_{00}^{\rm eff}+C_{11}^{\rm eff}-2C_{01}^{\rm eff})-\tfrac{1}{2}P$, verified against FD of $U(e^\epsilon x, e^{-\epsilon}y)$ to $10^{-6}$). A configuration passes `EH2` iff CG converges with strictly positive definite particle Hessian and $\lambda_{\min}(\mathbf{C}_{\rm shear}^{\rm eff}) > 0$. Exponents $\beta$ are estimated by unbinned bounded MLE on $[\omega_{\min}, \omega_{\max}]$; all SEs use bootstrap resampling over **independent configurations**, never correlated modes.

---

## 3. Complete Results Tables (`IPL12`, $T_p=0.20$, `EH2=1`, $N_{\rm eff}\ge 3$)

### 3.1 `PHM` on `[0.25, 0.70]` (matched overlap)

| $N$ | Configs (EH-ok) | $f_{\rm EH}$ | $\omega_{T1}$ | Modes | $I_{\rm win}/N \pm \text{SE}$ | $\beta_{\rm MLE}\pm \text{SE}$ | $A_4\pm \text{SE}$ | $N_{\rm eff,med}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 256 | 278 / 300 | 0.927 | 0.850 | 87 | $(1.222 \pm 0.126)\times 10^{-3}$ | $2.23 \pm 0.45$ | $0.037 \pm 0.004$ | 43.0 |
| 512 | 149 / 153 | 0.974 | 0.592 | 111 | $(1.455 \pm 0.110)\times 10^{-3}$ | $2.30 \pm 0.43$ | $0.044 \pm 0.003$ | 46.8 |
| 1024 | 47 / 49 | 0.959 | 0.421 | 84 | $(1.745 \pm 0.151)\times 10^{-3}$ | $2.61 \pm 0.50$ | $0.052 \pm 0.005$ | 65.9 |
| 2048 | 20 / 20 | 1.000 | 0.305 | 87 | $(2.124 \pm 0.215)\times 10^{-3}$ | $2.74 \pm 0.54$ | $0.064 \pm 0.006$ | 75.5 |
| 4096 | 8 / 8 | 1.000 | 0.209 | 59 | $(1.801 \pm 0.205)\times 10^{-3}$ | $1.61 \pm 0.31$ | $0.054 \pm 0.006$ | 93.5 |

### 3.2 `PHM` on `[0.25, 0.55]` (strictly below $\omega_{T1}(256)$ and $\omega_{T1}(512)$)

| $N$ | Modes | $I_{\rm win}/N \pm \text{SE}$ | $\beta_{\rm MLE}\pm \text{SE}$ | $A_4\pm \text{SE}$ | $N_{\rm eff,med}$ |
|---:|---:|---:|---:|---:|---:|
| 256 | 38 | $(5.34 \pm 0.89)\times 10^{-4}$ | $2.37 \pm 0.80$ | $0.054 \pm 0.009$ | 41.3 |
| 512 | 50 | $(6.55 \pm 0.86)\times 10^{-4}$ | $2.14 \pm 0.77$ | $0.066 \pm 0.009$ | 61.1 |
| 1024 | 33 | $(6.86 \pm 1.02)\times 10^{-4}$ | $2.45 \pm 0.78$ | $0.069 \pm 0.010$ | 68.6 |
| 2048 | 37 | $(9.03 \pm 1.36)\times 10^{-4}$ | $3.00 \pm 0.81$ | $0.092 \pm 0.014$ | 85.3 |
| 4096 | 32 | $(9.77 \pm 1.60)\times 10^{-4}$ | $2.42 \pm 0.47$ | $0.099 \pm 0.016$ | 115.4 |

### 3.3 Independent `cQLM` on `[0.25, 0.70]`

| $N$ | Modes | $I_{\rm win}/N \pm \text{SE}$ | $\beta_{\rm MLE}\pm \text{SE}$ | $A_4\pm \text{SE}$ | $N_{\rm eff,med}$ |
|---:|---:|---:|---:|---:|---:|
| 256 | 57 | $(8.01 \pm 0.94)\times 10^{-4}$ | $2.45 \pm 0.58$ | $0.024 \pm 0.003$ | 43.7 |
| 512 | 70 | $(9.18 \pm 1.00)\times 10^{-4}$ | $2.09 \pm 0.52$ | $0.027 \pm 0.003$ | 45.1 |
| 1024 | 50 | $(1.04 \pm 0.13)\times 10^{-3}$ | $3.00 \pm 0.63$ | $0.031 \pm 0.004$ | 60.9 |
| 2048 | 49 | $(1.20 \pm 0.17)\times 10^{-3}$ | $2.27 \pm 0.46$ | $0.036 \pm 0.005$ | 77.2 |

### 3.4 Raw Harmonic Control (`[0.25, 0.55]`) — Hybridization & Stability Effects

- `EH2=1`: `N=256` `I_win/N = 1.87e-3 ± 0.14e-3` ($\beta=4.00\pm 0.56$), `N=512` `3.71e-3 ± 0.14e-3` ($\beta=3.50\pm 0.27$), `N=1024` `5.73e-3 ± 0.12e-3` ($\beta=1.81\pm 0.15$).
- Unfiltered: `N=256` `2.10e-3 ± 0.14e-3` ($\beta=3.03\pm 0.40$), `N=512` `3.69e-3 ± 0.13e-3` ($\beta=3.44\pm 0.26$), `N=1024` `5.76e-3 ± 0.12e-3` ($\beta=1.77\pm 0.15$).
- High-$T_p$ control `N=256, Tp=0.35` (`[0.20, 0.65]`, `fEH=0.930`): `PHM` gives `1.24e-3` ($\beta=2.15\pm 0.43$) for `EH2=1` vs `1.15e-3` ($\beta=2.15\pm 0.42$) unfiltered; raw harmonic shifts `3.11±0.24 -> 3.32±0.25`.

### 3.5 Convergence & Sensitivity Verification

- **Engine checks (`test_engine.cpp`, `check_gpure.cpp`)**: Forces vs FD $\le 7.1\times 10^{-9}$, Hessian rel. err. $\le 9.2\times 10^{-9}$, cubic $\mathcal{T}:\mathbf{z}^3$ rel. err. $\le 1.1\times 10^{-9}$ (Euler $\le 3.4\times 10^{-15}$, grad $\le 8.7\times 10^{-10}$), zero modes $\sim 10^{-14}$, `G_rel` CG vs dense eigsum $\le 1.2\times 10^{-15}$ (`IPL12`), $G_{\rm pure}$ vs FD $\le 10^{-6}$, `min_ok = 1.000` ($|\mathbf{F}|_\infty \le 10^{-12}$) across all 530 `Tp=0.20` and 200 `Tp=0.35` configs.
- **PHM enumerator sensitivity** (11 matched `EH2=1` configs, `N=1024, Tp=0.20`, `[0.25, 0.70]`): base (`grid_m=13, rc=4.0, dedup=0.5, gtol=1e-5`) gives `22` modes (`1.95e-3`); finer (`m=26, gtol=1e-6`) gives `18` (`1.60e-3`); wide (`rc=5.5, dedup=0.3`) gives `19` (`1.69e-3`); tight (`rc=3.0, dedup=0.7`) gives `19` (`1.69e-3`).

## 4. Reproduction Command

```bash
TMPDIR=$PWD/.tmp g++ -O3 -std=c++17 submission/PC-011572/sim_glass2d.cpp -o work/sim_glass2d_v4 -llapack -lopenblas -lm
bash work/f2.sh & bash work/f3.sh & wait   # plus N=256 Tp=0.20 (nconf=300, seed0=100000) and N=1024 Tp=0.20 (nconf=49, seed0=120000)
python3 submission/PC-011572/analyze_11572.py
```

## 5. References (opened and read)

- Wang, Szamel & Flenner, *Phys. Rev. Lett.* **127**, 248001 (2021), arXiv:2107.01505 (and Erratum PRL **129**, 019901, 2022).
- Wang, Szamel & Flenner, *J. Chem. Phys.* **158**, 126101 (2023), arXiv:2211.07543.
- Kapteijns, Bouchbinder & Lerner, *Phys. Rev. Lett.* **121**, 055501 (2018), arXiv:1803.11383.
- Mizuno, Shiba & Ikeda, *PNAS* **114**, E9767 (2017), arXiv:1703.10004.
- Chakraborty, Maharana, Karmakar & Ramola, arXiv:2412.06475 (2024; JCP 2025).
- Flenner & Szamel, *J. Phys. Chem. B* **129**, 1855 (2025), arXiv:2504.15878.
- Szamel & Flenner, *Science Advances* **11**, eadu6097 (2025), arXiv:2406.18667.
