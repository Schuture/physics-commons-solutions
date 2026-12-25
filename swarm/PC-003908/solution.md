# Mode-Resolved Identification of Quasilocalized Vibrations at the Glass Boson Peak (PC-003908)

## Summary

We construct, validate on planted-truth synthetic superpositions, and apply across two 2D model glass formers (`PIPL2D` at two annealing stabilities and `KA2D`) and four system sizes (`N = 512, 1024, 2048, 4096`) a mode-resolved decomposition of individual harmonic eigenmodes below, at, and above the boson peak $\omega_{\rm BP}$ (peak of the reduced 2D VDoS $D(\omega)/\omega$).

Two genuinely independent methods—(i) **M1-PWR**, frequency-adaptive transverse/longitudinal plane-wave projection plus null-calibrated spatial core segmentation (connected components `K_cc` and peak-seeded watershed `K_ws`), and (ii) **M2-DICT**, a mode-agnostic blind uniform grid of clamped-boundary local-Hessian soft modes solved by joint acoustic / sparse Orthogonal Matching Pursuit (`K_omp`)—are benchmarked against the cage-relative top-5% heuristic of Mahajan et al. (`arXiv:2409.13169`, **M3-CR**).

Key findings (scoped strictly to 2D `PIPL2D` and `KA2D`, $N=512\text{--}4096$):
1. **Validation and null calibration:** Both `M1-CC` and `M2-OMP` achieve **0.0% false-positive rate (FPR)** on pure acoustic plane waves (single T waves and resonant Debye wave packets; 180 trials across 3 glasses), and `M2-OMP` achieves **0.0% FPR** on isotropic random Gaussian vectors (90 trials), compared to **83.3%–100.0% FPR** for `M3-CR` (`mean K_cr = 4.93–5.13` on pure wave packets, nearly indistinguishable from real glasses `5.78–5.97`, though `M3-CR` still attains high rank correlation $K_{\rm cr}\;\rho = 0.950\text{--}0.973$ on planted `eshelby_plus_pw` variations). On planted dictionary QLMs (`dict_qlm_plus_pw`, an *in-dictionary self-consistency sanity check*), `M2-OMP` recovers $K_{\rm true}$ with **MAE = 0.000, Spearman $\rho = 1.000$, recall = 1.000, precision = 1.000** (360 trials). On off-dictionary synthetic Eshelby quadrupoles superposed with plane waves (`eshelby_plus_pw`, 450 trials, no inverse crime), `M1-CC` tracks $K_{\rm true}$ near 1:1 up to $K=4$ (e.g., $1.00, 1.80, 3.60\text{--}4.00$ even at $f_{\rm pw}=0.8$), `M1-WS` attains Spearman $\rho = 0.780\text{--}0.848$ (recall $0.92$, precision $0.78\text{--}0.81$), and `M2-OMP` explains $53.2\%\text{--}58.4\%$ of the non-acoustic residual $\psi_{\rm res}$ (per-mode `mean(f_qlv_omp/f_res)`; ratio of means `mean(f_qlv_omp)/mean(f_res)` = $54.4\%\text{--}60.7\%$).
2. **Test of the mean-field prediction (Moriel, Lerner, & Bouchbinder, PRR 6, 023053, 2024):**
   - **Confirmed (many coupled localized components + extensive-like growth with $N$):** Across $N=512, 1024, 2048, 4096$ in swap-annealed `PIPL2D` ($T_p=0.06$), residual-normalized component counts at $\omega_{\rm BP}$ grow cleanly as power laws with $N$: $K_{\rm cc} \propto N^{0.837 \pm 0.008}$ ($R^2=1.000$, $2.08 \to 11.79$), $K_{\rm ws} \propto N^{0.889 \pm 0.016}$ ($R^2=0.999$, $5.37 \to 33.80$), $K_{\rm omp} \propto N^{0.738 \pm 0.020}$ ($R^2=0.999$, $6.73 \to 31.03$), $K_{\rm eff,ws} \propto N^{0.722 \pm 0.015}$ ($R^2=0.999$), and $K_{\rm eff,omp} \propto N^{0.576 \pm 0.007}$ ($R^2=1.000$), while the non-acoustic and QLV energy fractions stay $N$-invariant ($f_{\rm res} \sim N^{-0.021 \pm 0.164}$, $f_{\rm QLV,OMP} \sim N^{-0.045 \pm 0.194}$).
   - **Crucial physical distinction — extensive non-affine dressing background vs strongly active QLVs:** Normalizing $\psi_{\rm res}$ by $f_{\rm res}$ measures the extensive background of non-affine response patches even in 98%–99% acoustic tail phonons (e.g., at `pipl_lo_4096`, $0.22\,\omega_{\rm BP}$ has $f_{\rm pw}=0.987, f_{\rm res}=0.013$, yet already yields $K_{\rm cc}=8.42, K_{\rm ws}=30.32, K_{\rm omp}=30.58$, vs $11.79, 33.80, 31.03$ at $\omega_{\rm BP}$). Moreover, independent Gaussian-residual null checks show `M1-WS` carries a linear noise floor ($0.38, 1.12, 2.25, 5.75$ at $N=512\text{--}4096$, $\sim 17\%$ of `K_ws` at $N=4096$), whereas `M1-CC` and `M2-OMP` stay strictly at $0.00$ across all sizes. By contrast, `f_res`, `f_qlv_omp`, unnormalized total-energy counts (`K_cc_abs`, `K_ws_abs`, `K_omp_abs`, noting $\theta_{\rm abs} \propto (\ln M)/N$ shrinks with $N$, giving `K_omp_abs(w_BP) = [0.575, 0.473, 0.850, 3.043]`, $\gamma=0.806\pm 0.336, R^2=0.743$), and the $N$-independent `K_omp_1pct` (atoms carrying $\ge 1\%$ of total mode norm) cleanly separate weak acoustic dressing from strongly active boson-peak modes: within `pipl_lo_4096`, lowest-8 tail modes ($f_{\rm pw}=0.980$) give $K_{\rm omp,abs}=0.100, K_{\rm ws,abs}=0.100, K_{\rm omp,1pct}=0.000$, rising at $\omega_{\rm BP}$ to $K_{\rm omp,abs}=3.043$ (**30.4×** over lowest-8 tail; **57.8×** over $0.22\,\omega_{\rm BP}$'s $0.053$), $K_{\rm ws,abs}=2.971$ (**29.7×** over lowest-8 tail), and $K_{\rm omp,1pct}=0.986$ (and $2.000$ at $1.75\,\omega_{\rm BP}$); in `pipl_hi_2048`, `K_omp_abs=5.937, K_ws_abs=4.538`.
   - **Deviation from the naive mean-field peak shape:** Whereas the mean-field model (`arXiv:2304.03661`, Fig. 2b) predicts a distinct peak of participating oscillators near $\omega_p$ followed by a lower plateau, in our 2D glasses `K(\omega)` and `K_abs(\omega)` show **no sharp peak at $\omega_{\rm BP}$**: in stable `PIPL2D` ($N=4096$) they increase monotonically from $0.7\,\omega_{\rm BP}$ through $1.75\,\omega_{\rm BP}$ before flattening, and in disordered `PIPL2D` ($T_p=0.50$) and `KA2D` they form a broad plateau spanning $\sim 0.7\text{--}1.75\,\omega_{\rm BP}$.
   - **Annealing & potential universality:** Swap annealing `PIPL2D` from $T_p=0.50$ to $0.06$ raises $G$ by $+42\%$ ($4.96 \to 7.03$ at $N=1024$) while shifting $\omega_{\rm BP}$ by only $+6\%$ ($1.044 \to 1.108$), drops $f_{\rm res}$ and $f_{\rm QLV,OMP}$ by $\sim 2.5\times\text{--}3\times$, and drops $K_{\rm omp,abs}$ by $\sim 7\times$ ($5.94 \to 0.85$ at $N=2048$), while `K_omp` drops only mildly ($20.7 \to 18.1$). Attractive binary `KA2D` ($N=1024$) collapses quantitatively onto disordered `PIPL2D` ($f_{\rm res}=0.360$, $f_{\rm QLV,OMP}=0.202$, $K_{\rm cc}=3.461$, $K_{\rm omp}=12.267$, $K_{\rm omp,abs}=3.010$).

## 1. Model Glasses & Exact Harmonic Verification

All simulations use a double-precision C++20/17 engine (`glass2d.hpp`, `gen_configs.cpp`) with exact $C^2$-smooth pair potentials, periodic cell lists, and FIRE 2.0 minimization to $\max_i |F_i| \le 10^{-11}$:
- **`PIPL2D`**: 2D polydisperse non-additive inverse-power-law $r^{-12}$ spheres ($\rho=1.0$, $\eta=0.2$, $p(\sigma)\propto \sigma^{-3}$ sampled on a stratified quantile grid so every configuration and system size shares the exact same packing fraction, $r_c=1.25\,\sigma_{ij}$ with $C^2$ polynomial shift $c_0 + c_2 x^2 + c_4 x^4$). Equilibrated with NVT+25% Swap MC at $T_p=0.06$ (ultra-stable, $u/N \approx 0.168$) and pure NVT MC at $T_p=0.50$ (poorly annealed, $u/N \approx 0.255$).
- **`KA2D`**: 2D binary 65:35 Kob-Andersen Lennard-Jones ($\rho=1.2$, $\sigma_{AA}=1.0, \sigma_{AB}=0.8, \sigma_{BB}=0.88$, $\epsilon_{AA}=1.0, \epsilon_{AB}=1.5, \epsilon_{BB}=0.5$, $C^2$ polynomial shift at $r_c=2.5\,\sigma_{\alpha\beta}$), equilibrated at $T_p=0.45$ ($u/N \approx -2.90$).

Engine verification (finite-difference checks at $\gamma=0.07$ Lees-Edwards strain, $N=512$):
- `PIPL2D`: force FD err $3.2\times 10^{-8}$, $\sigma_{xy}$ err $3.7\times 10^{-10}$, $G_{\rm aff}$ err $1.4\times 10^{-10}$, $\Xi$ err $3.6\times 10^{-7}$, Hessian err $1.3\times 10^{-7}$, row-sum translation err $0.00$, cell-vs-brute err $1.7\times 10^{-13}$.
- `KA2D`: force FD err $3.4\times 10^{-7}$, $\sigma_{xy}$ err $2.9\times 10^{-10}$, $G_{\rm aff}$ err $3.6\times 10^{-9}$, $\Xi$ err $2.1\times 10^{-6}$, Hessian err $7.7\times 10^{-7}$, row-sum err $0.00$, cell-vs-brute err $2.5\times 10^{-12}$.
- Every minimized configuration across all 8 ensembles (125 configurations total) has **zero negative nontrivial Hessian eigenvalues** (`n_neg_tot = 0`), with elastic-force translational orthogonality error $\le 7.1\times 10^{-14}$.

| Ensemble | $N$ | $n_{\rm cfg}$ | $G$ | $K$ | $c_T$ | $c_L$ | $\omega_D$ | $\omega_{\rm BP}$ | $\omega_{\rm BP}/\omega_D$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `pipl_lo_512` | 512 | 24 | $7.165\pm 0.461$ | 26.05 | 2.675 | 5.763 | 12.164 | 1.506 | 0.124 |
| `pipl_lo_1024` | 1024 | 20 | $7.028\pm 0.269$ | 26.17 | 2.651 | 5.762 | 12.072 | 1.108 | 0.092 |
| `pipl_lo_2048` | 2048 | 10 | $7.190\pm 0.288$ | 26.17 | 2.681 | 5.776 | 12.190 | 1.108* | — |
| `pipl_lo_4096` | 4096 | 5 | $7.057\pm 0.075$ | 26.26 | 2.657 | 5.772 | 12.098 | 1.108* | — |
| `pipl_hi_512` | 512 | 24 | $4.968\pm 1.289$ | 31.85 | 2.207 | 6.067 | 10.371 | 0.812 | 0.078 |
| `pipl_hi_1024` | 1024 | 20 | $4.960\pm 0.458$ | 32.02 | 2.225 | 6.081 | 10.471 | 1.044 | 0.100 |
| `pipl_hi_2048` | 2048 | 8 | $4.649\pm 0.945$ | 31.95 | 2.144 | 6.049 | 10.118 | 1.044* | — |
| `ka_1024` | 1024 | 14 | $21.572\pm 2.718$ | 130.60 | 4.232 | 11.260 | 21.744 | 2.331 | 0.107 |

(*Using $\omega_{\rm BP}$ determined from the full $N=1024$ exact diagonalization; $N=2048,4096$ use sparse shift-invert `eigsh`. Note: $\omega_D = \sqrt{8\pi\rho/(c_T^{-2}+c_L^{-2})}$ normalizes $\int_0^{\omega_D} D_D(\omega)\,d\omega = 1$ for $2N$ total modes in 2D; an earlier draft used $4\pi\rho$, which has been corrected here and in `analyze_modes.py` and `*_elastic.csv`.) Note that at $N=1024$, the lowest longitudinal acoustic shell $c_L (2\pi/L)$ lies right near $\omega_{\rm BP}$ ($1.13 \approx 1.11$ in `pipl_lo_1024`, $1.19 \approx 1.23$ in `pipl_hi_1024`, $2.42 \approx 2.33$ in `ka_1024`), producing a discrete longitudinal spike in $f_L$ that vanishes cleanly by $N=4096$ and is also controlled by restricting to transverse-dominated modes ($f_L < 0.05$).

## 2. Decomposition Methodology

For each harmonic eigenmode $\psi$ ($\|\psi\|_2 = 1$, frequency $\omega$), we form the exact orthonormalized real plane-wave basis $\Phi_{\rm pw} = \mathrm{orth}([\Phi_T, \Phi_L])$ spanning wavevectors $0 < |k| \le \alpha_{\rm pw}\,\omega/c_T$ (default $\alpha_{\rm pw} = 1.5$, tested across $1.25\text{--}2.5$):
$$\psi = \psi_{\rm pw} + \psi_{\rm res}, \qquad f_{\rm pw} = \|\Phi_{\rm pw}^T \psi\|^2, \quad f_{\rm res} = \|\psi_{\rm res}\|^2 = 1 - f_{\rm pw}.$$
(We track transverse $f_T$ and longitudinal $f_L$ weights separately alongside the random-subspace null $M_{\rm pw}/(2N)$.)

1. **M1-PWR (Plane-wave residual core segmentation):** Compute local residual energy $e_i = |\psi_{{\rm res},i}|^2$. In the residual-normalized variant, $s_i = N e_i / f_{\rm res}$; in the total-energy (`_abs`) variant, $s_i = N e_i$ (suppressing weak acoustic dressing when $f_{\rm res} \ll 1$). Connected components (`K_cc`, `K_cc_abs`) link nearest neighbors ($r < r_{\rm nn}$ from the first minimum of $g(r)$) with $s_i > \tau$ ($\tau=5.0$, tested $4\text{--}6$) and size $\ge 3$. Peak-seeded watershed (`K_ws`, `K_ws_abs`) splits touching cores around local maxima ($s_i > \tau$, at least one neighbor $>0.65\tau$, separation $\ge 2.5 a_0$). We also compute the participation-ratio effective count $K_{\rm eff} = (\sum_m w_m)^2/\sum_m w_m^2$.
2. **M2-DICT (Blind clamped-boundary local-Hessian dictionary + joint OMP):** Place overlapping disks (radius $R_d = 3.2 a_0$, spacing $2.4 a_0$) uniformly across the box without inspecting $\psi$. Clamp exterior particles ($u_j = 0$), diagonalize each local Hessian, keep the lowest 3 modes, and deduplicate (overlap $>0.65$), yielding $M \approx 215\text{--}1915$ strictly localized atoms (`N=512..4096`). After projecting the dictionary orthogonal to $\Phi_{\rm pw}$, run Orthogonal Matching Pursuit with spatial distinctness ($\ge 2.0 a_0$, overlap $<0.45$) and null-calibrated stopping threshold $\theta_{\rm stop} = 3 \cdot \frac{2\ln M}{2N} f_{\rm res}$ (`K_omp`), plus the unnormalized total-energy active-atom count `K_omp_abs` requiring leave-one-out variance weight $w_m \ge 3\cdot \frac{2\ln M}{2N}$.
3. **M3-CR (Mahajan et al. `arXiv:2409.13169` baseline):** Cage-relative displacement $u_i^{\rm cr} = u_i - \frac{1}{N_v}\sum_{j\in {\rm Vor}(i)} u_j$, taking top 5% of $|u_i^{\rm cr}|^2$ and Voronoi-clustering ($n \ge 3$).

## 3. Planted-Truth Synthetic Validation (1,080 Trials)

| Test (`pipl_lo_1024`; `hi`/`ka` virtually identical) | $n$ | $f_{\rm pw}$ est / MAE | FPR (`CC` / `WS` / `OMP` / `CR`) | `K_ws` $\rho$ | `K_omp` MAE / $\rho$ | Center recall / prec (`M1-WS` or `OMP`) |
|---|---:|---:|---|---:|---:|---:|
| `pure_pw_packet` ($K_{\rm true}=0$) | 30 | 1.000 | **0.000 / 0.000 / 0.000** / **1.000** | — | — | `mean K_cr = 5.133` |
| `single_T_pw` ($K_{\rm true}=0$) | 30 | 1.000 | **0.000 / 0.000 / 0.000** / **0.933** | — | — | `mean K_cr = 2.367` |
| `random_gauss` ($K_{\rm true}=0$) | 30 | 0.035 | **0.033** / 0.700 / **0.000** / **0.900** | — | — | `p99 max_s = 10.8, omp2 = 0.009` |
| `dict_qlm_plus_pw` (in-dict sanity check, $K\in\{1,2,4,8\}$) | 120 | MAE 0.196 | — | 0.884 | **0.000 / 1.000** | **1.000 / 1.000** (OMP) |
| `eshelby_plus_pw` ($K\in\{1..12\}$, off-dict) | 150 | MAE 0.279 | — | 0.780 | 4.893 / 0.478 | **0.922 / 0.804** (WS) |

In the off-dictionary `eshelby_plus_pw` breakdown (`pipl_lo_1024`), `M1-CC` merges the 4 pure-shear lobes of each Eshelby quadrupole into a single component:
- $f_{\rm pw,true}=0.0$: $K_{\rm cc} = 1.00, 1.80, 4.00, 5.30, 4.50$ for $K_{\rm true}=1,2,4,8,12$ (recall $1.00$ for $K\le 4$, $0.90$ at $K=8$).
- $f_{\rm pw,true}=0.8$: $K_{\rm cc} = 1.00, 1.80, 3.60, 5.70, 4.50$ for $K_{\rm true}=1,2,4,8,12$ (recall $1.00$ for $K\le 4$, $0.96$ at $K=8$, precision $0.96\text{--}0.98$ at $K=8,12$).
- **Important projection-bias quantification:** Because an Eshelby quadrupole's $r^{-1}$ far field overlaps low-$k$ transverse plane waves, $f_{\rm pw,est} \approx f_{\rm pw,true} + 0.49(1 - f_{\rm pw,true})$ (`0.490` at `0.0`, `0.741` at `0.5`, `0.899` at `0.8`). Thus $f_{\rm pw}$ is a rigorous *upper bound* on extended plane-wave content, while $f_{\rm res}$ is a *lower bound* on non-acoustic content. Meanwhile, `K_ws_abs` and `K_omp_abs` correlate negatively with $K_{\rm true}$ in the fixed-$f_{\rm pw}$ synthetic test ($\rho \approx -0.31$ to $-0.49$) purely because dividing a fixed $1-f_{\rm pw}$ energy across more defects reduces the per-defect amplitude below the fixed threshold; their role in real glasses is strictly to distinguish *weakly dressed acoustic modes* from *strongly active hybridized modes*.

## 4. Mode-Resolved Results & Test of the Mean-Field Prediction

At the boson peak ($\omega/\omega_{\rm BP} \in [0.90, 1.10]$):

| Ensemble | $N$ | $f_{\rm pw}$ | $f_T$ / $f_L$ | `K_cc` | `K_cc_abs` | `K_ws` | `K_ws_abs` | `K_omp` | `K_omp_abs` | $f_{\rm QLV,OMP}$ | $f_{\rm unexpl}$ | `N_PR` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `pipl_lo_512` | 512 | 0.823 | 0.526 / 0.297 | 2.078 | 0.078 | 5.366 | 0.299 | 6.728 | 0.575 | 0.108 | 0.069 | 241 |
| `pipl_lo_1024` | 1024 | 0.883 | 0.596 / 0.287 | 3.721 | 0.097 | 9.496 | 0.283 | 10.632 | 0.473 | 0.066 | 0.051 | 518 |
| `pipl_lo_2048` | 2048 | 0.876 | 0.674 / 0.203 | 6.761 | 0.206 | 18.017 | 0.700 | 18.100 | 0.850 | 0.067 | 0.056 | 977 |
| `pipl_lo_4096` | 4096 | 0.834 | 0.704 / 0.131 | 11.786 | 1.071 | 33.800 | 2.971 | 31.029 | 3.043 | 0.096 | 0.069 | 1580 |
| `pipl_hi_512` | 512 | 0.625 | 0.615 / 0.011 | 2.043 | 0.348 | 5.072 | 1.043 | 6.652 | 1.971 | 0.220 | 0.155 | 213 |
| `pipl_hi_1024` | 1024 | 0.608 | 0.523 / 0.088 | 3.867 | 0.800 | 10.333 | 2.295 | 12.157 | 3.738 | 0.229 | 0.163 | 358 |
| `pipl_hi_2048` | 2048 | 0.620 | 0.555 / 0.066 | 7.231 | 1.503 | 20.196 | 4.538 | 20.671 | 5.937 | 0.216 | 0.164 | 639 |
| `ka_1024` | 1024 | 0.640 | 0.424 / 0.216 | 3.461 | 0.534 | 9.932 | 1.743 | 12.267 | 3.010 | 0.202 | 0.158 | 389 |

Inter-method mode-by-mode Spearman correlations at $\omega_{\rm BP}$ (`pipl_lo_4096`): $\rho(K_{\rm cc}, K_{\rm omp}) = 0.761$, $\rho(K_{\rm ws}, K_{\rm omp}) = 0.708$, $\rho(K_{\rm ws,abs}, K_{\rm omp,abs}) = 0.834$, $\rho(f_{\rm res}, f_{\rm QLV,OMP}) = 0.980$. Across all 8 ensembles, `M2-OMP` explains $53.2\%\text{--}58.4\%$ of $f_{\rm res}$ per mode (`mean(f_qlv_omp/f_res)`, hitting $58.4\%$ at `pipl_lo_512`; ratio of means `mean(f_qlv_omp)/mean(f_res)` = $54.4\%\text{--}60.7\%$).

Transverse-dominated control ($f_L < 0.05$) removes the discrete $n=1$ longitudinal shell dip at $N=1024, 2048$ and yields smoother monotonic scaling: `pipl_lo_4096` gives $f_{\rm pw}=0.824$, $K_{\rm cc}=11.46$, $K_{\rm cc,abs}=1.08$, $K_{\rm ws,abs}=3.12$, $K_{\rm omp}=30.73$, $K_{\rm omp,abs}=2.92$, $f_{\rm QLV,OMP}=0.101$.

**Sensitivity (`pipl_lo_1024` at $\omega_{\rm BP}$):** Varying $\alpha_{\rm pw} \in [1.25, 2.50]$ ($M_{\rm pw} = 42 \to 183$) shifts $f_{\rm pw}$ modestly from $0.838 \to 0.923$ while keeping $K_{\rm cc}$ steady at $3.25\text{--}4.09$ ($\tau=5.0$); varying $\tau \in [4, 6]$ at $\alpha_{\rm pw}=1.5$ shifts $K_{\rm cc}$ from $4.62 \to 2.94$ and $K_{\rm ws}$ from $12.15 \to 7.40$.

**Figure:** `bp_decomposition_v2.png` (size scaling, $K_{\rm abs}/N$ collapse, annealing/potential comparison, and `M1-CC` vs `M2-OMP` agreement).

## 5. Limitations & Open Directions

- **2D only:** All results cover 2D `PIPL2D` and `KA2D` up to $N=4096$; 3D glasses (where Eshelby far fields decay as $r^{-2}$ instead of $r^{-1}$, reducing plane-wave overlap!) remain to be tested with the same pipeline.
- **Residual closure (~43%):** `M2-OMP` using clamped-disk harmonic modes captures $53\%\text{--}57\%$ of $f_{\rm res}$; the remaining $\sim 43\%$ likely reflects Eshelby far-field tails outside $R_d = 3.2 a_0$, core-shape mismatch, and continuum elastic heterogeneity (as seen in `eshelby_plus_pw`). Replacing clamped-disk atoms with nonlinear pseudo-harmonic modes (PHMs) or multi-scale dipole Green's functions could close more of $f_{\rm res}$.
- **Far-field projection bias:** `f_pw` upper-bounds true extended acoustic weight because low-$k$ components of Eshelby far fields lie in $\Phi_{\rm pw}$.
- **Lowest-frequency $\omega^4$ tail statistics:** At $T_p=0.06$ and $N \le 4096$, truly isolated non-acoustic QLMs below the first acoustic shell are rare (only 1 mode at $0.35\,\omega_{\rm BP}$ in `pipl_lo_1024`), so tail-vs-peak comparisons rely primarily on the lowest acoustic-hybridized modes plus the few genuine tail QLMs observed.

## 6. Reproducibility

From the workspace root (3 CPU cores max, `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`):
```bash
g++ -O3 -std=c++17 -Isubmission/PC-003908 work/PC-003908/gen_configs.cpp -o work/PC-003908/gen_configs
./work/PC-003908/gen_configs --model PIPL2D --N 1024 --seed_start 0 --n_cfg 20 --Tp 0.06 --sweeps 1800 --swap 0.25 --outdir work/PC-003908/data/pipl_lo_1024
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-003908/analyze_modes.py --datadir work/PC-003908/data/pipl_lo_1024 --outprefix work/PC-003908/results_v2/pipl_lo_1024 --w_bp 1.1079 --run_synth
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-003908/summarize_and_plot.py --prefixes pipl_lo_1024:work/PC-003908/results_v2/pipl_lo_1024 --outdir work/PC-003908/summary_check
```
Files in `submission/PC-003908/`: `glass2d.hpp`, `gen_configs.cpp`, `analyze_modes.py`, `summarize_and_plot.py`, `freq_summary.csv`, `freq_summary_noL.csv`, `tail_summary.csv`, `sens_summary.csv`, `synth_summary.csv`, `synth_{pipl_lo,pipl_hi,ka}_1024.csv`, `bp_decomposition_v2.png`.
