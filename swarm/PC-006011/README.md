# PC-006011: Universality of Yielding in Overdamped Atomistic and Elastoplastic Models

This folder contains the full analytical derivation, C++20/FFTW3 simulator, deterministic data-generation and fitting scripts, and compact summary tables for our partial resolution of **PC-006011**, scoped explicitly to 2D scalar Picard-type elastoplastic models (EPMs) on periodic $L \times L$ lattices up to $L = 512$ (uniform thresholds $\sigma_Y = 1$, 2D Poisson ratio $\nu_2 = 0.70$, steady simple shear, $\Delta t = 0.2$ with $\Delta t = 0.1$ convergence checks).

See [`solution.md`](solution.md) for the complete derivation, tables, and analysis, and [`result.json`](result.json) for the structured claim.

## Main Quantitative Summary

1. **Exact 2D compressible overdamped Navier–Cauchy propagator:**
   - Derived exact two-mode Fourier stress evolution ($D_T = \mu/\Gamma$, $D_L = \frac{2}{1-\nu_2}D_T$, $W_T = (q_x^2-q_y^2)^2/q^4$, $W_L = (D_T/D_L)4q_x^2 q_y^2/q^4$), all-orders $1/q^2$ causal cancellation for $\nu_2 < 1$, exact real-space closed form via $H_4(u)$ (matching Puosi, Rottler & Barrat, PRE 2014 Eqs. 13–14 to ratio `1.0000000`), and a discrete-Laplacian FFT preserving machine-precision causal locality ($O(10^{-18})$ at $(64,0)$, $t=2$).
2. **Static scaling matches 2D MD across all $4 \times 2$ models (`inst`, `kv`, `ball`, `diff` $\times$ $\eta \in \{0, 0.5\}$):**
   - Avalanche size exponents $\tau \approx 1.18\text{--}1.34$, $d_f^{\text{QS}} \approx 0.84\text{--}0.98$ (`inst_p`: $0.84 \pm 0.02$; `inst_u`: $0.93 \pm 0.03$), pseudogap $\theta = 0.65\text{--}0.77$, stress fluctuations $\phi = 1.02\text{--}1.16$ (MD: $1.00 \pm 0.10$), and quiescence crossover $x = 1.94\text{--}1.99$ (MD: $2.00 \pm 0.04$).
3. **Pre-asymptotic dynamical signatures and multi-seed power-spectrum collapse ($L = 256$):**
   - Massless Kelvin–Voigt viscosity (`kv_u`, elastic-stress readout) stays close to the instantaneous class: 4-seed ensemble $z/d_f = 0.68 \pm 0.05$ (vs `inst_u` $0.62 \pm 0.03$), high-$\omega$ slope $-1.56 \pm 0.10$ (vs $-1.42 \pm 0.45$), and domed activity profiles (`mid/early = 1.44–1.51`).
   - Critically-damped ballistic waves (`ball_u`) sit near 4-seed ensemble $z/d_f = 1.00 \pm 0.09$.
   - Compressible diffusive drag flips activity profiles to deeply dipped/intermittent shapes (`mid/early = 0.26–0.37`) even at uniform rate $\eta = 0$ (`diff_u`, 4-seed ensemble $z/d_f = 1.19 \pm 0.04$).
   - Combining diffusive drag with saddle-node kinetics (`diff_p`, $D_T = 4, \eta = 0.5$) gives the highest spectral collapse ratio among the tested 2D EPMs, but **does not sharply reproduce** 2D MD ($z\nu/\beta = 0.62, d_f\nu/\beta = 0.38, z/d_f = 1.63$, high-$\omega$ slope $-0.61 \pm 0.05$):
     - Across 8 independent seeds (`12345, 1..7`) at the default sub-microscopic window ($\omega \le 0.65, \dot{\gamma} \le 10^{-2}$), single-seed `diff_p` values span $z/d_f = 1.21\text{--}1.69$ (mean $1.42 \pm 0.16$ SD; `seed=1`: $1.33$, `seed=2`: $1.62$, `seed=12345`: $1.69$ at the upper tail, with archived single-seed fit span $1.48\text{--}2.26$).
     - Averaging spectra over all 8 seeds reduces collapse residual `rms_log` from $0.29$ to $0.14$ and gives $z\nu/\beta = 0.581 \pm 0.021$, $d_f\nu/\beta = 0.409 \pm 0.012$, and $z/d_f = 1.42 \pm 0.06$ (leave-one-seed-out jackknife SE; $\pm 0.19$ SD across fit choices $\omega_{\max} \in [0.3, 2.0]$, $\dot{\gamma}_{\max} \in [3\times 10^{-3}, 3\times 10^{-2}]$; ensemble span $1.21\text{--}1.50$ below $\omega_{\max} \le 0.65$ and $1.21\text{--}1.88$ up to $\omega_{\max} = 2.0$; combined uncertainty $z/d_f = 1.42 \pm 0.20$), with high-$\omega$ slope $-0.83 \pm 0.04$. An independent empirical-variance-weighted polynomial master-curve $\chi^2$ collapse gives $z/d_f = 1.54 \pm 0.04$ ($\chi^2_r = 2.96$; jumping to $\chi^2_r = 10.1\text{--}13.4$ for $\omega_{\max} \in [1, 2]$), and a 4-seed $L=128$ check gives consistent $1.56 \pm 0.12$ pairwise / $1.58 \pm 0.07$ weighted.
     - **Separate $z$ and $d_f$ comparison:** multiplying the scaled spectral exponents by `diff_p`'s own FSS $\beta/\nu = 1.68 \pm 0.26$ (rescaled bootstrap 95% CI $[1.25, 2.30]$) gives $z = 0.97 \pm 0.04$ (spectral SE; $\pm 0.15$ including FSS bootstrap; `1.17` on `seed=12345`; `1.00 ± 0.15` weighted) and $d_f = 0.69 \pm 0.02$ ($\pm 0.11$ including FSS bootstrap; `0.70` on `seed=12345`; `0.65 ± 0.10` weighted), both substantially below 2D MD ($z = 1.55 \pm 0.10$, $d_f = 0.95 \pm 0.05$). Only the scaled combinations $(z\nu/\beta, d_f\nu/\beta)$ and their ratio $z/d_f$ lie in the broad neighborhood of MD.
4. **Asymptotic dynamic universality with 2D MD is NOT restored:**
   - **Quasistatic diffusive crossover ($L \in \{32, 64\}$, $D_T \in [0.25, 64]$, uniform `--seed 12345`):** Fitting $T(L, D_T) = T^{\text{inst}}(L) + c_D L^{z_d}/D_T^{\alpha_{D_T}}$ gives:
     - `diff_u` ($\eta=0$): $z_d = 2.168 \pm 0.040$ [rescaled $\pm 0.077$], $\alpha_{D_T} = 1.105 \pm 0.010$ [$\pm 0.019$] for $T_2/T_1$; $z_d = 1.966 \pm 0.040$ [$\pm 0.044$], $\alpha_{D_T} = 1.075 \pm 0.010$ [$\pm 0.011$] for $T_{95}$. A 4-seed check (`seeds 12345, 1, 2, 3`) gives $z_d = 2.150 \pm 0.051$ ($T_2/T_1$) and $z_d = 1.972 \pm 0.039$ ($T_{95}$, single-seed range $1.85\text{--}2.04$).
     - `diff_p` ($\eta=0.5$): $z_d = 2.133 \pm 0.249$ [rescaled $\pm 0.273$], $\alpha_{D_T} = 1.052 \pm 0.077$ [$\pm 0.084$] for $T_2/T_1$ (1-param $z_d=2, \alpha=1$: $\chi^2_r = 0.96$); $z_d = 1.954 \pm 0.074$, $\alpha_{D_T} = 1.033 \pm 0.029$ for $T_{95}$ (1-param: $2.10\%$ rel. RMS, $\chi^2_r = 0.61$).
     - Across both kinetics and duration measures, $z_d \in [1.95, 2.17]$ supports diffusive scaling $z_{\text{asym}} \approx 2$ rather than MD's $1.55 \pm 0.10$.
   - **Steady-state FSR rheology ($L \le 512$):** Diffusive lag lowers uniform-kinetics `diff_u` to Bingham-linear $\beta = 1.034 \pm 0.022$ ($L \ge 256$ composite; pure $L=256$: $0.966 \pm 0.023$; pure $L=512$: $1.038 \pm 0.023$; $L=128$ across $D_T \in \{1,4,16\}$: $0.79\text{--}1.09$) vs `inst_u` $1.425 \pm 0.030$. Progressive `diff_p` gives $\beta = 1.566 \pm 0.013$ [rescaled $\pm 0.037$] ($L \ge 256$ composite; pure $L=256$: $1.576 \pm 0.020$; pure $L=512$: $1.545 \pm 0.014$) and FSS $\beta = 1.53, \nu = 0.91, \beta/\nu = 1.68$ ($\chi^2_r = 2.91$), distinct from 2D MD ($\beta = 1.80 \pm 0.10, \nu = 0.72 \pm 0.06, \beta/\nu = 2.50$).

## Files in This Folder

- `solution.md` — Full derivation, numerical tables, convergence checks, and physical analysis.
- `result.json` — Machine-readable summary of the revised claim, open questions, and verification.
- `epm_dynamic.cpp` — Self-contained C++20 + `libfftw3` 2D EPM simulator (`inst`, `kv`, `ball`, `diff`; `qs`, `fsr`, `impulse`).
- `verify_propagator.py` — Verifies $H_4(u)$, exact $G_{\text{diff}}(\mathbf{r}, t)$ vs Puosi et al. (2014), and discrete-Laplacian FFT causal locality.
- `run_qs_sweep.py` — Deterministically regenerates `data/qs_summary.tsv`, `data/qs_convergence.tsv`, `data/qs_corr_prof.tsv`, and `data/qs_px_summary.tsv`.
- `run_multiseed_check.py` — Deterministically regenerates `data/qs_multiseed_check.tsv` (4-seed QS zero-mode check).
- `run_fsr_spectra.py` — Deterministically regenerates `data/power_spectra.tsv` (`--seed 12345`), `data/power_spectra_multiseed.tsv` (`--preset multiseed`), and `data/power_spectra_size_check.tsv` (`--preset sizecheck`).
- `analyze_all.py` — Self-contained master analysis and fitting script reading exclusively from `data/*.tsv`.
- `data/` — Compact archived input and summary tables (`qs_summary.tsv`, `qs_convergence.tsv`, `qs_corr_prof.tsv`, `qs_px_summary.tsv`, `qs_multiseed_check.tsv`, `fsr_flowcurves.tsv`, `fsr_summary.tsv`, `power_spectra.tsv`, `power_spectra_multiseed.tsv`, `power_spectra_size_check.tsv`, `power_spectrum_summary.tsv`).

## Exact Reproduction Commands

```bash
# 1. Verify exact 2D Navier-Cauchy propagator against Puosi et al. (2014)
python3 verify_propagator.py

# 2. Compile C++20 EPM simulator and verify impulse response
g++ -O3 -std=c++20 -march=native epm_dynamic.cpp -lfftw3 -lm -o epm_dynamic
./epm_dynamic --mode impulse --prop diff --L 256 --nu2 0.70 --DT 1.0

# 3. Reproduce all tables, uncertainties, and fits from archived data/*.tsv
python3 analyze_all.py --data-dir data

# 4. (Optional full regeneration from epm_dynamic.cpp)
python3 run_qs_sweep.py --binary ./epm_dynamic --data-dir data --workers 2
python3 run_multiseed_check.py --binary ./epm_dynamic --data-dir data --workers 2
python3 run_fsr_spectra.py --binary ./epm_dynamic --data-dir data --L 256 --seed 12345 --workers 2
python3 run_fsr_spectra.py --binary ./epm_dynamic --data-dir data --L 256 --preset multiseed --workers 2
python3 analyze_all.py --data-dir data --write-summaries
```
