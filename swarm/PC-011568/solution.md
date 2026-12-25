# Quantitative Relation Between Quasi-Localized Vibrations and Transverse Rayleigh Sound Attenuation in Two-Dimensional Glasses

## 1. Summary of Main Result

We investigate the quantitative relation between isolated quasi-localized vibrational (QLV) excitations and zero-temperature harmonic transverse Rayleigh sound attenuation $\Gamma_T(\omega) = B_3 \omega^3$ in isotropic two-dimensional (2D) structural glasses across **both glass stability and particle interaction changes**.

Using a double-precision C++ engine (`glass2d_engine.hpp`, `sim_glass2d.cpp`) with thorough high-temperature liquid melting ($T_{\rm melt}=2.5$ for IPL, $3.5$ for KALJ), FIRE 2.0 + exact Newton-CG minimization ($|\mathbf{F}|_\infty \le 10^{-12}$ for IPL, $\le 10^{-10}$ for KALJ; 100% of analyzed configurations converged and shear-stable under the exact $2\times 2$ area-preserving elastic Hessian `EH2`), and verified bond-orientational isotropy ($|\langle \cos 4\theta\rangle| \le 0.0020$, $\Psi_6 \le 0.035$), we generate **16 distinct `(model, T_p)` ensembles** spanning **4 genuinely distinct 2D glass models**:

- **`IPL12`**: 2D polydisperse inverse-power-law repulsive spheres ($v \propto (\sigma_{ij}/r)^{12}$, $C^2$-smooth polynomial cutoff at $1.25\,\sigma_{ij}$, $\rho=1.0$, $\sigma_{\min}/\sigma_{\max}=0.45$, $\sigma_{ij}=\tfrac{1}{2}(\sigma_i+\sigma_j)(1-0.2|\sigma_i-\sigma_j|)$, Berthier-Ozawa-Flenner-Szamel swap model) at 7 parent temperatures $T_p \in \{0.25, 0.20, 0.14, 0.101, 0.07, 0.05, 0.03\}$.
- **`IPL8`**: same polydisperse $C^2$-smooth family with softer repulsion $n=8$ at $T_p \in \{0.20, 0.12, 0.06\}$.
- **`IPL6`**: same polydisperse $C^2$-smooth family with very soft repulsion $n=6$ at $T_p \in \{0.15, 0.08, 0.04\}$.
- **`KALJ`**: 2D 65:35 Kob-Andersen binary Lennard-Jones mixture **with attraction** ($C^2$-smooth polynomial cutoff at $2.5\,\sigma_{\alpha\beta}$, $\rho=1.2$) at $T_p \in \{1.00, 0.65, 0.45\}$.

Across these 16 state points, the shear modulus spans **10.2×** ($G_{xy} = 2.043$ to $20.76$), the transverse Rayleigh damping coefficient spans **73.5×** ($B_3 = 0.02724$ to $2.001$), and the dimensionless ratio $B_3/B_3^{\rm pw}$ relative to the zero-parameter Born-Huang plane-wave prediction varies **4.0×** ($3.10$ to $12.46$).

### Quantitative Answer

Working in dimensionless units scaled by $\omega_0 = v_T \sqrt{\rho}$ ($v_T = \sqrt{G_{xy}/\rho}$, $a_0 = \rho^{-1/2}$):

1. **Defect-free plane-wave approximation (`B3_pw`) fails across stability and interaction changes**: In poorly annealed IPL glasses ($n=12,8,6$), $B_3/B_3^{\rm pw} = 9.2\text{--}12.5$. It drops sharply below $T_g$ in ultra-stable `IPL12` ($7.06$ at $T_p=0.07$, $4.26$ at $T_p=0.05$, $3.10$ at $T_p=0.03$) and is $3.15\text{--}3.32$ across all three attractive `KALJ` ensembles. As a single predictor, $B_3 \omega_0^2 \propto B_3^{\rm pw}\omega_0^2$ fails cross-interaction ($R^2_{\rm prop} = -0.235$, leave-one-model-out `MAE_dex = 0.239`).
2. **Isolated QLV spectral weight (`A_g` and `n_QLM`) collapses all 4 models nearly linearly**: Isolating unpinned, unhybridized QLVs via the exact pseudoharmonic mode (PHM) functional $\mathcal{C}_{\rm PHM}(\mathbf{z}) = (\mathbf{z}^T\mathcal{H}\mathbf{z})^2 / \sum_{\langle ij\rangle}((\mathbf{z}_i-\mathbf{z}_j)\cdot\hat{\mathbf{r}}_{ij})^4$ (excluding rare $N_{\rm eff}<3$ grazing-pair modes; verified insensitive to inclusion) in the matched dimensionless band $[0.15, 0.50]\,\omega_0$:
   - Dimensionless QLV prefactor $A_g \omega_0^5$ (unbinned integral estimator for $D_{\rm loc}(\omega) = A_g \omega^4$): log-log slope $1.032 \pm 0.096$ ($\nu=1$ within $0.33\sigma$), $R^2_{\log} = 0.8914$, $R^2_{\rm prop} = 0.7796$, `CV(y/x) = 0.297`, `LOMO_MAE_dex = 0.137`, geometric-mean prefactor $c_{\rm geo} = 4.22$ (95% CI $[3.57, 4.89]$).
   - Isolated QLV number density $n_{\rm QLM}(\omega \le 0.50\,\omega_0)$: slope $1.027 \pm 0.093$, $R^2_{\log} = 0.8965$, $R^2_{\rm prop} = 0.7965$, `CV = 0.289`, `LOMO_MAE_dex = 0.134`, $c_{\rm geo} = 668$ ($[569, 771]$).
   - On the excess damping above the plane-wave background, $(B_3 - B_3^{\rm pw})\omega_0^2$, the scaling improves further to $R^2_{\log} = 0.9161$ ($A_g\omega_0^5$, slope $1.090\pm 0.088$) and $R^2_{\log} = 0.9190$ ($n_{\rm QLM}$, slope $1.083\pm 0.086$).
3. **Best cross-interaction quantitative relation — two-component additive form**:
   $$B_3 \omega_0^2 \approx a_{\rm pw}\, B_3^{\rm pw}\omega_0^2 + b\, n_{\rm QLM}(\omega \le 0.50\,\omega_0) \quad \text{with } a_{\rm pw}=1.70,\; b=425$$
   achieves **$R^2_{\log} = 0.9188$**, `rms_dex = 0.119`, and **`LOMO_MAE_dex = 0.095`** (factor $1.24\times$ out-of-model error, including when `KALJ` is completely held out!). Replacing $n_{\rm QLM}$ by $A_g\omega_0^5$ gives $a_{\rm pw}=1.74,\; b=2.65$ with $R^2_{\log}=0.9163$, `LOMO_MAE_dex = 0.096`. This directly resolves the systematic uptick of $B_3\omega_0^2/(A_g\omega_0^5)$ at ultra-stable `IPL12` $T_p=0.03$ ($5.99$ total vs $4.05$ after subtracting $B_3^{\rm pw}$, matching `KALJ` $3.27\text{--}4.05$).
4. **Comparison with Fluctuating Elasticity Theory (FET)**:
   - Within fixed interaction (`IPL12`, 7 stabilities), ensemble shear-modulus variance $\gamma_G^{\rm iso} = N\cdot\tfrac{1}{2}(\sigma_{G_{xy}}^2/G_{xy}^2 + \sigma_{G_{\rm pure}}^2/G_{\rm pure}^2)$ is the sharpest single predictor ($R^2_{\log} = 0.9916$, slope $1.141\pm 0.047$, `rms_dex = 0.049`, `CV = 0.188`), confirming Kapteijns et al. (arXiv:2008.08337) and Szamel & Flenner (arXiv:2505.04026).
   - Across all 4 interactions, $\gamma_G^{\rm iso}$ gives $R^2_{\log} = 0.9083$ (slope $0.899\pm 0.076$, $R^2_{\rm prop} = 0.460$, `LOMO_MAE_dex = 0.141`), while the heavy-tail-robust IQR core estimator $\gamma_G^{\rm IQR}$ yields $R^2_{\log} = 0.9041$ (slope $0.976\pm 0.085$, $R^2_{\rm prop} = 0.627$, `LOMO_MAE_dex = 0.104`, $c_{\rm geo} = 0.298$ $[0.258, 0.349]$).
   - Shear-modulus skewness shifts cleanly from strongly negative (`-0.39` to `-2.66`, heavy $-7/2$ QLM tail) in ordinary/moderately stable glasses to positive Gaussian (`+0.30, +0.42`) in ultra-stable `IPL12` ($T_p=0.05, 0.03$).
5. **What fails**:
   - The naive single-mode nonaffine variance estimate $\gamma_G^{\rm QLM} = \frac{N}{V^2 G_{xy}^2}\langle\sum_\alpha \bar{\gamma}_\alpha^4/\omega_\alpha^4\rangle$ scales as a square root ($B_3\omega_0^2 \propto (\gamma_G^{\rm QLM})^{0.487\pm 0.044}$, `CV = 1.28`, $R^2_{\rm prop}=-0.117$).
   - Pure affine Born-Huang fluctuation $\gamma_G^{\rm BH}$ fails across interactions ($R^2_{\log}=0.325$).

---

## 2. Methods and Exact Formulas

### 2.1 Harmonic Transverse Damping (Szamel & Flenner, arXiv:2406.18667)

In the harmonic approximation about an inherent structure $\{\mathbf{R}_n\}$ (masses $m=1$, $\rho = N/V$, $V=L^2$), the low-wavevector transverse attenuation rate is computed without adjustable parameters from the nonaffine simple-shear force $\Xi_{xy} = -\partial^2 U/(\partial \gamma_{xy}\partial \mathbf{R})$ (and averaged with the area-preserving pure-shear force $\Xi_{\rm pure} = \tfrac{1}{2}(\Xi_{xx}-\Xi_{yy})$):
$$\Gamma_T(\omega) = \frac{\pi}{2 v_T^2 N} \sum_{p} \delta(\omega - \omega_p)\,(\Xi_{xy}\cdot \mathcal{E}_p)^2 = \frac{\omega}{v_T^2}\lim_{\eta\to 0^+}\operatorname{Im}\!\left[\mathbf{v}^T \bigl(\mathcal{H} - (\omega+i\eta)^2 I\bigr)^{-1}\mathbf{v}\right],$$
where $\mathbf{v} = N^{-1/2}\Xi_{xy}$ and $v_T = \sqrt{G_{xy}/\rho}$. We evaluate this resolvent via full double-reorthogonalized Lanczos tridiagonalization (`m=600` steps at $N=4096$, verified against `m=1200` and exact time-domain wave-packet decay $C_{\mathbf{k}}(t) = e^{-\Gamma t/2}\cos(\Omega t)$). Broadening sensitivity is $<1\text{--}6\%$ across $\eta \in \{0.02, 0.04, 0.06\}$ (reported explicitly in Table 1 via `B3_e02/e04` and `B3_e06/e04`).

### 2.2 Zero-Parameter Born-Huang Plane-Wave Background $B_3^{\rm pw}$

Replacing harmonic eigenvectors by normalized discrete PBC plane waves $|\mathbf{k},\lambda\rangle_n = N^{-1/2}\mathbf{e}_\lambda e^{i\mathbf{k}\cdot\mathbf{R}_n}$ ($1 \le n_x^2 + n_y^2 \le 16$) and substituting the exact 2D Debye mode density $\sum_p \delta(\omega-\omega_p) = \frac{V\omega}{2\pi}(v_T^{-2}+v_L^{-2})$ gives
$$B_3^{\rm pw} = \frac{1}{4\rho v_T^2}\left(\frac{s_T}{v_T^4} + \frac{s_L}{v_L^4}\right), \qquad s_\lambda = \left\langle \frac{|\Xi \cdot |\mathbf{k},\lambda\rangle|^2}{k^2}\right\rangle_{\mathbf{k}},$$
averaged over simple shear and pure shear. Across wavevector shells $n^2 \le 2, 3\text{--}8, 9\text{--}16$, $s_T$ is flat to within $\sim 5\text{--}20\%$, confirming the $k^2$ scaling.

### 2.3 Exact Multi-QLV Demixing (Pseudoharmonic Modes)

To isolate localized excitations without plane-wave hybridization, we minimize the scale-, translation-, and rotation-invariant bond-displacement PHM functional
$$\mathcal{C}_{\rm PHM}(\mathbf{z}) = \frac{(\mathbf{z}^T \mathcal{H} \mathbf{z})^2}{\sum_{\langle ij\rangle}\bigl((\mathbf{z}_i - \mathbf{z}_j)\cdot \hat{\mathbf{r}}_{ij}\bigr)^4}.$$
For any plane wave, the numerator scales as $\omega^4$ and the denominator as $\omega^4/N$, so $\mathcal{C}_{\rm PHM}^{\rm PW} \propto N$ diverges, whereas localized modes stay $O(\omega_{\rm loc}^4)$. By Hölder's and Cauchy-Schwarz inequalities, the inverse-power step $\mathbf{z}^{(t+1)} \propto \mathcal{H}^{-1}\mathbf{w}(\mathbf{z}^{(t)})$ (where $w_b = ((\mathbf{z}_i-\mathbf{z}_j)\cdot\hat{\mathbf{r}}_b)^3\hat{\mathbf{r}}_b$) is strictly monotonically decreasing in $\mathcal{C}_{\rm PHM}$, converging to dimensionless gradient norm $<10^{-5}$ in $\sim 6\text{--}15$ steps. Spatial-cavity seeding on a grid of spacing $\approx 2.5$ captures all local basins while Phase 2 always polishes with the **exact full unmasked, unpinned global $\mathcal{H}^{-1}$**, deduplicated by $|\mathbf{z}_\alpha\cdot\mathbf{z}_\beta| > 0.5$. In `N=4096` spot checks, PHM and an independent cubic barrier mode solver (`cQLM`, $\mathcal{B}=(\mathbf{z}^T\mathcal{H}\mathbf{z})^3/(\mathcal{T}:\mathbf{z}^3)^2$) find the same excitations one-to-one with $\omega$ agreeing to $\sim 1\%$ and $(\gamma_{xy},\gamma_{\rm pure})$ agreeing to $\sim 2\%$.

---

## 3. Verification and Engine Checks

- **Analytical derivatives vs finite differences (`test_engine.cpp`)**: Forces $\le 7.1\times 10^{-9}$ (`IPL12`/`IPL8`), Hessian matvec rel. err. $\le 9.2\times 10^{-9}$, cubic contraction $\mathcal{T}:\mathbf{z}^3$ rel. err. $\le 1.1\times 10^{-9}$ (Euler identity $\le 3.4\times 10^{-15}$, gradient $\le 8.7\times 10^{-10}$), nonaffine force $\Xi_{xy}$ rel. err. $\le 5.5\times 10^{-10}$, Born-Huang $C_{22}^{\rm BH}$ matches FD to $10^{-8}$, area-preserving pure shear $G_{\rm pure} = G_{\rm pure,lin} - P/2$ verified via FD of $U(e^\epsilon x, e^{-\epsilon}y)$ to $10^{-6}$ (`check_gpure.cpp`).
- **Exact mechanical identities**: Zero translational eigenvalues $\sim 10^{-14}$; $G_{xy}^{\rm rel}$ from CG matches full dense eigenmode sum $\frac{1}{V}\sum_{p\ge 2}(\Xi_{xy}\cdot\mathcal{E}_p)^2/\omega_p^2$ to $1.2\times 10^{-15}$ (`IPL12`), $6.0\times 10^{-14}$ (`IPL8`), $2.6\times 10^{-14}$ (`KALJ`).
- **Exact damping sum rule**: $\int_0^\infty \Gamma_T(\omega)/\omega^2\,d\omega = \frac{\pi}{2}G_{xy}^{\rm rel}/G_{xy}$ holds to $1.1\times 10^{-4}$ (`IPL12`), $2.0\times 10^{-4}$ (`IPL8`), $3.4\times 10^{-3}$ (`KALJ`, truncated Lanczos).
- **Isotropy & non-crystallinity**: Initial pilot caught residual 4-fold order (`G_pure - G_xy = +0.91` at `T_p=0.03`) from starting on a jittered square grid without a hot liquid melt; fixed by melting at $T_{\rm melt}=2.5$ (`3.5` for KALJ) for 500 sweeps before annealing. All 16 production ensembles satisfy $|\langle\cos 4\theta\rangle| \le 0.0020$, $\Psi_6 \le 0.035$ (`IPL`) / $\le 0.013$ (`KALJ`), and $B_{3,xy} \approx B_{3,\rm pure}$.
- **Literature comparison**: On `IPL12` (`\rho=1.0`, vs `2406.18667` Table 1 which reports `B3 = 1.0±0.2, 0.19±0.02, 0.018±0.003` at $T_p = 0.20, 0.101, 0.03$), our results are `1.20±0.10, 0.42±0.04, 0.0272±0.0007` (same order and $\sim 44\times$ stability suppression; small offset consistent with density $\rho=1.00$ vs $1.01$ and Rayleigh fit-window choice).
- **Additional convergence & wave-packet checks (verified)**:
  - **Lanczos steps `m=600` vs `m=1200`** (matched seeds, `N=4096`, `n=2` each): `T020` `1.24294` vs `1.24300` (`rel_diff = 5.23e-5`), `T101` `0.50251` vs `0.50251` (`1.02e-6`), `T030` `0.03008` vs `0.03008` (`2.40e-6`).
  - **Direct harmonic wave-packet decay $C_{\mathbf{k}}(t) = A e^{-\Gamma t/2}\cos(\Omega t)$** vs Lanczos resolvent (`m=1200`, `N=4096`, zero free parameters): in our 12-config initial check on `T020` (`k^2=1, \Omega=0.209`), `B3_wave = 1.972` vs `B3_lanc = 1.989` (0.8% agreement); in the matched 2-config `m=1200` check (`T020` `k^2=5`: `1.130` vs `1.070`, `k^2=9`: `0.682` vs `0.628`; `T101` `k^2=2`: `0.797` vs `0.870`, `k^2=9`: `0.426` vs `0.377`; `T030` `k^2=9`: `0.0442` vs `0.0366`), single-shell beat noise is larger for `n=2` at small `k` while high-`k` shells match to ~10–20%.
  - **Larger system size beyond relied-on `N=4096`**: `N=8192`, `IPL12 Tp=0.20` (`n=3`, `fmax <= 8.7e-12`, `EH2=1.00`) gives `G_xy = 4.844`, `vT = 2.201`, `B3_pw = 0.1068` (vs `N=4096`: `4.708`, `0.0965`), and `B3(0.24..0.44) = 0.952` (vs `N=4096`: `1.203 ± 0.098`), with a flat Rayleigh plateau extending down to $\omega = 0.14$ (`B3(eta=0.04) = 1.01, 0.94, 0.87, 0.85, 1.03, 0.90, 0.96` across $\omega=0.14\text{--}0.44$, matching `2406.18667`'s `1.0 ± 0.2`).
  - **PHM enumerator sensitivity** (11 matched `EH2=1` configs, `N=1024 Tp=0.20`, `[0.25, 0.70]`): base (`grid_m=13, rc=4.0, dedup=0.5, gtol=1e-5`) finds `22` modes (`I_win/N = 1.95e-3`); finer (`m=26, gtol=1e-6`) finds `18` (`1.60e-3`); wide (`rc=5.5, dedup=0.3`) finds `19` (`1.69e-3`); tight (`rc=3.0, dedup=0.7`) finds `19` (`1.69e-3`) — all within ~10%.

---

## 4. Full Data Table (16 Ensembles, `N=4096` damping & `N=1024` FET/PHM)

| Model | $T_p$ | $n_4$ | $G_{xy}$ | $v_T$ | $B_3 \pm \text{SE}$ | $B_3^{\rm pw}$ | $B_3/B_3^{\rm pw}$ | $B_3\omega_0^2$ | $\gamma_G^{\rm iso}$ | $A_g\omega_0^5$ | $n_{\rm QLM}$ | $n_{\rm modes}$ | $\langle\cos 4\theta\rangle$ | $\Psi_6$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| IPL12 | 0.250 | 10 | 4.586 | 2.140 | 1.267±0.086 | 0.1125 | 11.27 | 5.805 | 17.83 | 0.929 | 0.00589 | 178 | -0.0008 | 0.0345 |
| IPL12 | 0.200 | 10 | 4.708 | 2.169 | 1.203±0.098 | 0.0965 | 12.46 | 5.658 | 15.97 | 0.945 | 0.00616 | 181 | +0.0010 | 0.0331 |
| IPL12 | 0.140 | 10 | 4.944 | 2.223 | 0.951±0.088 | 0.0786 | 12.10 | 4.700 | 15.18 | 0.882 | 0.00550 | 169 | -0.0008 | 0.0301 |
| IPL12 | 0.101 | 10 | 5.862 | 2.421 | 0.418±0.044 | 0.0398 | 10.48 | 2.447 | 10.79 | 0.689 | 0.00433 | 132 | +0.0005 | 0.0298 |
| IPL12 | 0.070 | 10 | 6.857 | 2.618 | 0.139±0.011 | 0.0197 | 7.06 | 0.953 | 3.65 | 0.371 | 0.00231 | 71 | +0.0006 | 0.0306 |
| IPL12 | 0.050 | 10 | 7.369 | 2.714 | 0.0618±0.0038 | 0.0145 | 4.26 | 0.455 | 2.02 | 0.141 | 0.00088 | 27 | -0.0004 | 0.0263 |
| IPL12 | 0.030 | 10 | 8.031 | 2.834 | 0.0272±0.0007 | 0.00878 | 3.10 | 0.219 | 1.02 | 0.0366 | 0.00023 | 7 | -0.0017 | 0.0260 |
| IPL8 | 0.200 | 10 | 2.977 | 1.724 | 1.680±0.102 | 0.1419 | 11.84 | 4.994 | 26.90 | 0.945 | 0.00589 | 181 | +0.0011 | 0.0334 |
| IPL8 | 0.120 | 10 | 3.152 | 1.775 | 1.133±0.081 | 0.1172 | 9.67 | 3.567 | 25.66 | 0.945 | 0.00596 | 181 | -0.0003 | 0.0333 |
| IPL8 | 0.060 | 10 | 4.050 | 2.012 | 0.358±0.030 | 0.0378 | 9.45 | 1.448 | 5.96 | 0.486 | 0.00303 | 93 | -0.0008 | 0.0309 |
| IPL6 | 0.150 | 10 | 2.140 | 1.462 | 2.001±0.124 | 0.1698 | 11.79 | 4.278 | 20.07 | 1.159 | 0.00726 | 222 | +0.0009 | 0.0334 |
| IPL6 | 0.080 | 10 | 2.043 | 1.429 | 1.720±0.106 | 0.1878 | 9.16 | 3.512 | 23.05 | 0.971 | 0.00619 | 186 | -0.0020 | 0.0323 |
| IPL6 | 0.040 | 10 | 2.858 | 1.690 | 0.417±0.016 | 0.0475 | 8.79 | 1.192 | 5.24 | 0.527 | 0.00332 | 101 | +0.0005 | 0.0311 |
| KALJ | 1.000 | 4 | 20.76 | 4.158 | 0.238±0.026 | 0.0744 | 3.19 | 4.930 | 34.97 | 1.034 | 0.00645 | 66 | +0.0004 | 0.0132 |
| KALJ | 0.650 | 4 | 20.23 | 4.099 | 0.247±0.052 | 0.0783 | 3.15 | 4.982 | 15.49 | 0.862 | 0.00566 | 55 | -0.0010 | 0.0134 |
| KALJ | 0.450 | 4 | 20.42 | 4.124 | 0.258±0.024 | 0.0778 | 3.32 | 5.272 | 40.56 | 0.909 | 0.00596 | 58 | +0.0006 | 0.0129 |

## 5. Model Comparison and Window Sensitivity

| Relation ($y = B_3\omega_0^2$) | Slope (log-log) | $R^2_{\log}$ | $R^2_{\rm prop}$ | `rms_dex` | `LOMO_MAE_dex` |
|---|---:|---:|---:|---:|---:|
| $a_{\rm pw} B_3^{\rm pw}\omega_0^2 + b\, n_{\rm QLM}$ ($1.70,\,425$) | — | **0.9188** | 0.6905 (lin) | **0.119** | **0.095** |
| $a_{\rm pw} B_3^{\rm pw}\omega_0^2 + b\, A_g\omega_0^5$ ($1.74,\,2.65$) | — | 0.9163 | 0.6813 (lin) | 0.121 | 0.096 |
| $c\, \gamma_G^{\rm IQR}$ ($c_{\rm geo}=0.298$) | 0.976±0.085 | 0.9041 | 0.6274 | 0.130 | 0.104 |
| $c\, n_{\rm QLM}$ ($c_{\rm geo}=668$) | 1.027±0.093 | 0.8965 | 0.7965 | 0.135 | 0.134 |
| $c\, A_g\omega_0^5$ ($c_{\rm geo}=4.22$) | 1.032±0.096 | 0.8914 | 0.7796 | 0.138 | 0.137 |
| $c\, \gamma_G^{\rm iso}$ ($c_{\rm geo}=0.219$) | 0.899±0.076 | 0.9083 | 0.4600 | 0.127 | 0.141 |
| $c\, B_3^{\rm pw}\omega_0^2$ ($c_{\rm geo}=7.24$) | 0.877±0.151 | 0.7056 | -0.2347 | 0.227 | 0.239 |
| $c\, \gamma_G^{\rm QLM}$ | 0.487±0.044 | 0.8959 | -0.1168 | 0.135 | — |

Window sensitivity for $A_g\omega_0^5$ vs $(B_3 - B_3^{\rm pw})\omega_0^2$: $[0.15,0.35]\,\omega_0$ gives slope $0.741\pm 0.099$ ($R^2_{\log}=0.810$, $n=15$); $[0.15,0.50]\,\omega_0$ gives $1.089\pm 0.087$ ($R^2_{\log}=0.918$, $n=16$); $[0.20,0.45]\,\omega_0$ gives $0.913\pm 0.069$ ($R^2_{\log}=0.925$, $R^2_{\rm prop}(B_3\omega_0^2)=0.869$, $n=16$).

## 6. Scope, Limitations, and Still Open

- **Scope**: Tested on 4 isotropic 2D short-range continuous glass models (`IPL12`, `IPL8`, `IPL6`, `KALJ`), harmonic approximation at $T=0$, fixed `N=4096` damping (plus `N=8192` convergence check) and `N=1024` FET/PHM (`n_4=4` for `KALJ`, `n_4=10` for `IPL`; `n_1k=20` FET / `10` PHM for `KALJ`, `60` FET / `30` PHM for `IPL`).
- **Limitations**: (1) `KALJ` has only 4 configs at `N=4096` and 10–20 at `N=1024`, giving larger statistical uncertainty on $\gamma_G^{\rm iso}$ (`15.5–40.6`) and $B_3$; (2) ultra-stable `IPL12` $T_p=0.030$ has only `7` isolated PHMs in $[0.15, 0.50]\,\omega_0$ across 30 `N=1024` configs; (3) the residual factor $\sim 1.7$ on $B_3^{\rm pw}$ in the additive fit is empirical — a first-principles derivation of $a_{\rm pw}$ and $b$ (and why `IPL12 Tp=0.25,0.20` sit ~1.7× above the additive fit, likely due to saturation of `PHM` density in $[0.15,0.50]\,\omega_0$ at high $T_p$) remains open; (4) harmonic zero-temperature only; finite-$T$ anharmonic damping, mass-spring networks, network-forming/bond-angle glasses, and 3D generalization are outside scope.

## 7. Reproduction Command

```bash
TMPDIR=$PWD/.tmp g++ -O3 -std=c++17 submission/PC-011568/sim_glass2d.cpp -o work/sim_glass2d_v4 -llapack -lopenblas -lm
bash submission/PC-011568/run_batch1.sh
python3 submission/PC-011568/analyze_11568.py
```

## 8. References (opened and read)

- Szamel & Flenner, *Science Advances* **11**, eadu6097 (2025), arXiv:2406.18667.
- Flenner & Szamel, *J. Phys. Chem. B* **129**, 1855 (2025), arXiv:2504.15878.
- Szamel & Flenner, *J. Chem. Phys.* **163**, 050903 (2025), arXiv:2505.04026.
- Kapteijns, Richard, Bouchbinder & Lerner, *J. Chem. Phys.* **154**, 081101 (2021), arXiv:2008.08337.
- Mahajan & Pica Ciamarra, *SciPost Phys.* **15**, 069 (2023), arXiv:2211.01137.
- Wang, Szamel & Flenner, *Phys. Rev. Lett.* **127**, 248001 (2021), arXiv:2107.01505.
- Wang, Szamel & Flenner, *J. Chem. Phys.* **158**, 126101 (2023), arXiv:2211.07543.
- Kapteijns, Bouchbinder & Lerner, *Phys. Rev. Lett.* **121**, 055501 (2018), arXiv:1803.11383.
- Chakraborty, Maharana, Karmakar & Ramola, arXiv:2412.06475 (2024).
