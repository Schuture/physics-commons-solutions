# PC-003792: 2LPT Nonlinear Collapse Threshold, Abundance, and Spin in Early Matter Domination

## Scope & Honest Framing (`partial`)

This study directly targets the open nonlinear-dynamics gap explicitly stated in Ye et al. (2025, [`arXiv:2508.10070`](https://arxiv.org/abs/2508.10070), Sec. VI): *"Our calculation of PBH spins is carried out only to first order in the displacement vector $\vec{D}$, thereby neglecting nonlinear contributions. It remains unclear whether higher-order terms could make a significant impact on the spin."* It also cross-checks the triaxial collapse threshold against the Newtonian limit of the $w=0$ profile studied in 3+1D numerical relativity by Yoo, Escrivà, Harada & Kohri (2026, [`arXiv:2609.14218`](https://arxiv.org/abs/2609.14218), Eq. 5.1) and the soft-fluid context of Escrivà & Yoo (2025, [`arXiv:2410.03452`](https://arxiv.org/abs/2410.03452)).

**Why `partial`:** All calculations here are **Newtonian** — exact second-order Lagrangian perturbation theory (2LPT) on 3D periodic FFT grids with Hoffman–Ribak (1991) peak conditioning, cross-checked against Bond–Myers (1996) ellipsoidal collapse ODEs and Thorne's hoop conjecture. We do **not** run constraint-satisfying 3+1D full-GR evolutions, do **not** map soft fluids ($0 < w < 1/10$), and do **not** resolve the dust-caustic vs. collisionless-particle apparent-horizon gap reported in `arXiv:2609.14218`.

---

## Summary of Main Findings

1. **Exact IR logarithmic divergence in Ye et al. (`arXiv:2508.10070`) Eq. (40) for broad spectra ($\gamma < 1$)** ([fig1_abundance_1lpt_vs_2lpt.png](file://fig1_abundance_1lpt_vs_2lpt.png), right panel):
   - In Eq. (40) of `arXiv:2508.10070`, holding $\nu, \lambda_1, \lambda_2 > 0$ fixed and letting the smallest Hessian eigenvalue $\lambda_3 \to 0^+$ (infinitely elongated prolate ellipsoid, $A_3 = \sqrt{2\nu/\lambda_3}\,q_0^* \to \infty$), the hoop condition on $T(s_c)\Lambda^{-1}T(s_c)$ scales as $|\tilde D_B|, |\tilde D_C|, |w_3| \propto \lambda_3^{-1/2}$ and $|w_1|, |w_2| \propto \lambda_3^{0}$. Combined with the Vandermonde factor ($\propto \lambda_3^1$), mass ($\propto \lambda_3^{-1/2}$), and spin ($\tilde a \propto \lambda_3^{-1/2}$ from Eq. 47):
     - $dN_{\rm BH}/d\ln\lambda_3 \propto \lambda_3^{+1/2}$ (**convergent**),
     - $d\beta/d\ln\lambda_3 \propto \lambda_3^{0} = \mathrm{const}$ (**logarithmically divergent** as $\ln(1/\sigma_h^*)$),
     - $d(\langle\tilde a\rangle N_{\rm BH})/d\ln\lambda_3 \propto \lambda_3^{0} = \mathrm{const}$ (**logarithmically divergent** as $\ln(1/\sigma_h^*)$).
   - Direct uniform-box numerical integration across **4 decades** ($\lambda_3 = 10^{-1}\to 10^{-5}$ at $\gamma=0.70, \nu=2, \lambda_1=1, \lambda_2=0.5, \sigma_h^*=10^{-8}$; `max_box_frac` $\le 0.98$) confirms: $dN_{\rm BH}/d\ln\lambda_3/\sigma_h^{*5}$ drops $29.58 \to 0.22$ ($\propto\lambda_3^{+1/2}$), while $d\beta/d\ln\lambda_3/\sigma_h^{*5}$ stays flat at **$753\text{–}1058$** (`801` at $10^{-3}$, `782` at $10^{-5}$) and $d(\tilde a N_{\rm BH})/d\ln\lambda_3/\sigma_h^{*5.5}$ stays flat at **$27.7\text{–}34.0$** (`<a>/σ_h*^{1/2}` grows $0.94 \to 148.2$). Strictly monochromatic ($\gamma=1$) and narrow ($\gamma=0.99$) peaks escape this pole because $\lambda_1 \simeq \lambda_2 \simeq \lambda_3$. Fixed-width sampling (Eq. 86 of `2508.10070`) suppresses the $\lambda_3 \ll 1$ tail, effectively introducing an implicit regulator $\lambda_3 \gtrsim 0.05\text{–}0.1$ where the quadratic peak expansion (Eq. 23) remains local.
   - Accordingly, we report all broad-spectrum 1LPT-vs-2LPT comparisons with an explicit regulator **$\lambda_3 \ge 0.10$** and verify regulator independence across $\lambda_{3,\min} \in [0.02, 0.20]$.

2. **2LPT enhances PBH abundance by $\sim 5.4\text{–}7.2\times$ while preserving $\beta \propto \sigma_h^{*5}$** ([fig1_abundance_1lpt_vs_2lpt.png](file://fig1_abundance_1lpt_vs_2lpt.png), left panel):
   - In an Einstein–de Sitter (EdS) background, $\nabla_q \cdot \mathbf{D}^{(2)} = -\frac{3}{7}\mu_2(D^{(1)}_{,})$ ($D_2 = -\frac{3}{7} D_1^2$; verified against exact spherical collapse: $b(\delta_1) = 1 - \frac{1}{3}\delta_1 - \frac{1}{21}\delta_1^2$, $\delta_{\rm NL} = \delta_1 + \frac{17}{21}\delta_1^2$, collapse scale $f_2 = s_c^{\rm 2LPT}/s_c^{\rm 1LPT} = (-7+\sqrt{133})/6 = 0.75543$).
   - Analytically, earlier isotropic collapse expands the allowed 5D tidal volume by $f_2^{-10}(1 + s_c^{\rm 2LPT}\kappa)^{-5}$, giving **$5.41\times$** for the Gaussian monochromatic profile using the finite-$e=0.02$ secant slope $\kappa = dM_2/dM_1 = 0.11036$ ($e\to 0$ limit: $\kappa \to 4/35 = 0.11429 \Rightarrow 5.22\times$).
   - Exact 9D peak-theory MC using the exact 3D FFT bilinear tensor $B_{ab}$ + 96 Hoffman–Ribak residual realizations gives ($\sigma_h^* = 10^{-6}, \lambda_3 \ge 0.10$):
     - $\gamma = 0.9891$ (`"0.99"`): `7.21×` (`6.79×` mean-field only), $\bar M/M^* = 15.1 \to 15.1$.
     - $\gamma = 0.8002$ (`"0.80"`): `6.16×` (`6.16×` MF), $\bar M/M^* = 30.4 \to 28.5$.
     - $\gamma = 0.7058$ (`"0.70"`): `6.30×` (`6.49×` MF), $\bar M/M^* = 40.8 \to 39.4$.
     - $\gamma = 0.6378$ (`"0.64"`): `5.40×` (`5.67×` MF), $\bar M/M^* = 48.2 \to 46.4$.
   - **Regulator independence** ($\gamma=0.7058, \sigma_h^*=10^{-4}$): $\lambda_{3,\min} = 0.20, 0.10, 0.05, 0.02$ shifts $\beta_{\rm 2LPT}/\beta_{\rm 1LPT}$ only gently: **`6.42× → 5.99× → 5.79× → 5.67×`**. (The `γ=0.99` bump to `8.22×` at $\sigma_h^*=5\times 10^{-3}$ reflects finite sampling `ESS = 106, SE = 9.5%`; at $\sigma_h^* = 0.01, 0.05$ for `γ=0.99`, `ESS` drops to `15..56` and `4..5`.)

3. **2LPT preserves $\langle\tilde a\rangle_{\rm BH}(t_c) \propto \sigma_h^{*+1/2}$ at collapse, *but breaks* Ye et al.'s turnaround/collapse epoch-equivalence claim** ([fig2_spin_scaling_and_pdf.png](file://fig2_spin_scaling_and_pdf.png)):
   - At collapse $t_c$, enforcing the hoop conjecture on the total 2LPT tensor $T(s_c) = \mathbb{1} - s_c M_1 - s_c^2 M_2 = \mathcal{O}(\sigma_h^*)$ forces the physical lever arm to $\mathcal{O}(\sigma_h^*) q_0$, so by Cauchy–Schwarz the spin stays $\propto \sigma_h^{*+1/2}$ with only an $\mathcal{O}(1)$ shift: $\langle\tilde a\rangle_{\rm BH}/\sigma_h^{*1/2}$ shifts **`0.0455 → 0.0435`** ($\gamma=0.99$), **`0.402 → 0.430`** ($\gamma=0.80$), **`0.596 → 0.695`** ($\gamma=0.71$, `+17%`), and **`0.713 → 0.825`** ($\gamma=0.64$, `+16%`).
   - **However, at turnaround $t_{\rm ta}$ ($s_{\rm ta} = s_c/2$), 2LPT *reverses* the scaling to $\langle\tilde a_{\rm 2LPT}(t_{\rm ta})\rangle_{\rm BH} \simeq c_\gamma\,\sigma_h^{*-1/2}$**! Because $D_1 \propto a$ and $D_2 \propto a^2$ cannot cancel at both $t_{\rm ta}$ and $t_c$, peaks collapsing isotropically at $t_c$ carry an $\mathcal{O}(1)$ linear off-diagonal tide $w^{(1)}_i = -s_c w^{(2)}_i + \mathcal{O}(\sigma_h^*)$ sourced by the residual 2LPT shear $w^{(2)}_i \neq 0$ (for all $\gamma < 1$). This yields the striking **V-shaped crossover** in `fig2`:
     - In 1LPT, $\langle\tilde a(t_{\rm ta})\rangle / \langle\tilde a(t_c)\rangle = 2^{-3/2} = 0.354$ identically (confirming Ye et al. Sec. IV *within 1LPT*).
     - In 2LPT+residual at $\sigma_h^* = 10^{-6}$, $\langle\tilde a(t_{\rm ta})\rangle$ rises to **`2.8e-3`** ($\gamma=0.99$), **`0.10`** ($\gamma=0.80$), **`0.158`** ($\gamma=0.71$, **228× larger** than `6.95e-4` at $t_c$), and **`0.23`** ($\gamma=0.64$), scaling cleanly as $c_\gamma \sigma_h^{*-1/2}$ with $c_\gamma = 1.0\times 10^{-4}$ ($\gamma=0.80$), $1.6\times 10^{-4}$ ($\gamma=0.71$), and $2.3\times 10^{-4}$ ($\gamma=0.64$). Note that pure mean-field `2LPT(MF)` yields $c_\gamma = 0$ by mirror symmetry (which kills $w_i^{(2),\rm MF}$), so the $\sigma_h^{*-1/2}$ reversal is driven purely by the non-mirror-symmetric Hoffman–Ribak residual shear $M_2^{\rm res}$. Evaluating at exact 2LPT spherical turnaround $d(s\bar b)/ds = 0$ gives $s_{\rm ta} = 1.1943$ vs $s_c/2 = 1.1331$ (`+5.4%`), shifting the turnaround spin factor by only `0.968×` without altering the scaling.
     - In our **direct 3D CM-subtracted Hoffman–Ribak volume integrals** on triaxial peaks ($\nu=2.5, \vec\lambda \propto (1.5,1,0.5)$, 24 realizations; values quoted are **medians** of $\tilde a\sqrt{\sigma_h^*}$), pure quadratic 2LPT with exact hoop cancellation at $t_c$ verifies $\tilde a(t_c) \le 9.56\times 10^{-18}$ (max; medians `3.2e-18`–`3.7e-18`) vs $\tilde a(t_{\rm ta})\sigma_h^{*1/2} = 9.39\times 10^{-5}$ ($\gamma=0.99$), $6.65\times 10^{-4}$ ($\gamma=0.80$), and $8.33\times 10^{-4}$ ($\gamma=0.71$; `2.50e-18` for the spherical peak, where the central quadratic terms $\mathbf{q}\times(-M_1\mathbf{q}) = \mathbf{q}\times(-M_2\mathbf{q}) = 0$ vanish identically). Because individual random HR realizations are not spherically symmetric at finite $r$, beyond-quadratic $O(q^4)$ terms in 1LPT (`1lpt_full_cm` medians: `5.46e-3`, `6.14e-3`, `7.63e-3` triaxial; `2.97e-4` spherical), 2LPT (`2qxd2` medians: `5.00e-3`, `7.01e-3`, `6.86e-3` triaxial; `2.19e-4` spherical), and the cross-term $\mathbf{D}^{(1)}\times\mathbf{D}^{(2)}$ (`s1xd2` medians: `1.83e-3`, `2.59e-3`, `2.54e-3` triaxial; `5.71e-4` spherical) remain non-zero when only the central $\mathbf{q}=0$ Hessian/tide is constrained (`boundary_r_rms_1lpt = 0.28–0.38 q_0`).

4. **Triaxial collapse thresholds $\mu_{\rm th}(e, p)$ vs. `arXiv:2609.14218` NR** ([fig3_triaxial_thresholds_vs_nr.png](file://fig3_triaxial_thresholds_vs_nr.png), [triaxial_thresholds_p0.csv](file://triaxial_thresholds_p0.csv)):
   - For the exact `arXiv:2609.14218` Eq. (5.1) profile at $aH = k/\sqrt{6}$ (normalization $d_{\rm phys} = \frac{12}{5}\mu M_1$), our FFT 1LPT matches Eq. (5.15) $\hat h(e,p)$ to 4+ digits on the ordered eigenvalue domain $e + p \ge 0$ (including all of $p = 0$; at oblate $(e=0.05, p=-0.10)$ where $1-2p > 1+3e+p$ swaps the first two eigenvalues, raw Eq. 5.15 gives `0.2622` vs. the correctly sorted FFT `0.2770`, producing the physical kink at $e=0.10$ in `fig3` right panel).
   - Nonlinear collapse **systematically lowers** $\mu_{\rm th}$ relative to 1LPT: at $e=0.20, p=0$, **$\mu_{\rm th} = 0.4517$** (1LPT) $\to$ **`0.3677`** (2LPT, **`0.814×`**) $\to$ **`0.2630`** (Bond–Myers ODE, **`0.582×`**). Across the full 2D grid $e\in[0.05,0.25], p\in[-0.10,0.10]$, ratios span **`0.642–0.854×`** (2LPT/1LPT) and **`0.394–0.666×`** (Bond–Myers/1LPT).
   - Both nonlinear estimates stay well inside `2609.14218`'s wide $20\times$ NR uncertainty gap at $e=0.20$ (dust fluid crashes before horizon formation for $\mu \le 0.95$; collisionless particles form an apparent horizon for $\mu \ge 0.05$ with localized Hamiltonian constraint violation).

---

## Tables

### Table 1: Regulated Peak-Theory 1LPT vs 2LPT ($\sigma_h^* = 10^{-6}, \lambda_3 \ge 0.10$, `N_mc = 60,000`)

| $\gamma$ (exact) | $\beta_{\rm 1LPT}/\sigma_h^{*5}$ (SE) | $\beta_{\rm 2LPT+res}/\sigma_h^{*5}$ (SE) | Ratio (MF) | $\bar M/M^*$ (1LPT → 2LPT) | $\langle\tilde a(t_c)\rangle/\sigma_h^{*1/2}$ (1LPT → 2LPT) | $c_\gamma = \langle\tilde a(t_{\rm ta})\rangle\sigma_h^{*1/2}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.9891 | 9,796 (4.7%) | 70,652 (4.7%) | 7.21× (6.79×) | 15.1 → 15.1 | 0.0455 → 0.0435 | $<10^{-5}$ |
| 0.8002 | 47,363 (2.2%) | 291,543 (2.0%) | 6.16× (6.16×) | 30.4 → 28.5 | 0.4020 → 0.4297 | $1.0\times 10^{-4}$ |
| 0.7058 | 93,408 (2.3%) | 588,154 (2.0%) | 6.30× (6.49×) | 40.8 → 39.4 | 0.5957 → 0.6946 | $1.6\times 10^{-4}$ |
| 0.6378 | 136,005 (2.3%) | 734,808 (2.0%) | 5.40× (5.67×) | 48.2 → 46.4 | 0.7130 → 0.8253 | $2.3\times 10^{-4}$ |

### Table 2: Triaxial Collapse Thresholds $\mu_{\rm th}(e, p=0)$ (`2609.14218` Eq. 5.1 Profile)

| $e$ | 1LPT Eq. (5.15) | 1LPT (FFT) | 2LPT (3D FFT) | 2LPT/1LPT | Bond–Myers ODE | BM/1LPT |
|---:|---:|---:|---:|---:|---:|---:|
| 0.00 | 0.0000 | 0.0000 | 0.0000 | — | 0.0001 | — |
| 0.02 | 0.1029 | 0.1029 | 0.0738 | 0.717× | 0.0375 | 0.365× |
| 0.05 | 0.2186 | 0.2186 | 0.1606 | 0.735× | 0.0861 | 0.394× |
| 0.10 | 0.3422 | 0.3422 | 0.2609 | 0.763× | 0.1559 | 0.456× |
| 0.15 | 0.4125 | 0.4125 | 0.3255 | 0.789× | 0.2143 | 0.520× |
| 0.20 | 0.4517 | 0.4517 | 0.3677 | 0.814× | 0.2630 | 0.582× |
| 0.25 | 0.4720 | 0.4720 | 0.3954 | 0.838× | 0.3032 | 0.642× |
| 0.30 | 0.4805 | 0.4805 | 0.4132 | 0.860× | 0.3360 | 0.699× |

---

## Benchmarks, Identities & Convergence

1. **Doroshkevich (`1609.01588`) & Monochromatic $\gamma=1$ (`2508.10070` Tables 4–5):** At $\sigma_h^* = 10^{-6}$ ($10^{-4}$): $\beta_0/\sigma^5 = 0.05622$ (`0.05625`, ref `0.05556`); $\bar M/M^* = 14.697$ (`6√6 = 14.6969`, ref `14.7`); $\beta/\bar\sigma_h^5 = 1.0777$ (`1.0822`, ref `1.08`, ratio `19.17×` / `19.24×`). Even at $\sigma_h^* = 0.01, 0.05$, we match Table 4 (`14.715` vs `14.7`, `15.451` vs `15.5`) and Table 5 (`1.498` vs `1.51`, `2.761` vs `2.77`).
2. **Harada et al. (`1707.03595`) Eq. (60) unfiltered 1LPT coefficient:** $\frac{2}{5}\sqrt{\frac{3}{5}} = 0.30984\,q\,\sigma_H^{-1/2}$ (contrasting with hoop-filtered $\sigma_h^{*+1/2}$ at $t_c$).
3. **Exact 2LPT Poisson trace & Hoffman–Ribak constraints:** $\max|\mathrm{tr}(M_2) - \frac{3}{7}\mu_2(M_1)| \le 2.2\times 10^{-15}$ ($\gamma=0.99$), $7.5\times 10^{-14}$ ($0.80$), $3.1\times 10^{-11}$ ($0.70$), $8.0\times 10^{-8}$ ($0.64$); HR constraint residual $\le 2.5\times 10^{-14}$. Rotational invariance of $M_2$ eigenvalues across $\theta_{\rm mis}=0^\circ, 15^\circ, 30^\circ, 45^\circ$ is exact to 5 decimals (`[0.01644, 0.04713, 0.06215]`).
4. **Spherical collapse & Bond–Myers ODE tolerance convergence:** `alpha_ellip_vec` sum error `0.00e+00`. Spherical $a_c$: `rtol = 1e-6 → 1e-8 → 1e-10` yields `1.686447 → 1.686501 → 1.686503` (exact cycloid $\delta_c = 1.686470$, 1LPT `3.000000`, 2LPT `2.266281`).
5. **MC convergence ($\gamma=0.7058, \sigma_h^*=10^{-4}, \lambda_3\ge 0.10$, 2LPT+res):** `N_mc = 15k → 30k → 60k → 120k` gives $\beta/\sigma_h^{*5} = 593{,}292\,(5.1\%) \to 575{,}965\,(4.2\%) \to 582{,}432\,(2.0\%) \to 574{,}717\,(1.4\%)$ (`ESS = 563 → 681 → 1801 → 4643`; **1.3% drift over 8× samples**).
6. **3D FFT grid & box convergence ($e=0.20, p=0$, 2LPT):** `N=32, 48, 64, 96` ($L=24$) and `L=16, 32` ($N=64$) all yield **`mu_th_2lpt = 0.367734`** (`0.367735` at $L=32$, $\mathrm{tr}(M_2)$ err $\le 8.2\times 10^{-13}$).

## Reproduction

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u submission/PC-003792/solve_pc003792.py
```
Runtime: ~4m24s on 1 CPU core, `<1 GB` RAM. Code: `lpt_peak_core.py`, `solve_pc003792.py`. Outputs: `results_main.json`, `triaxial_thresholds_p0.csv`, `fig1_abundance_1lpt_vs_2lpt.png`, `fig2_spin_scaling_and_pdf.png`, `fig3_triaxial_thresholds_vs_nr.png`.

## Limitations & Weakest Step

1. **Newtonian approximation vs. 3+1D GR (weakest step):** Truncated 2LPT and Bond–Myers ODEs with the flat-space hoop conjecture omit GR horizon dynamics, pressure/shell-crossing physics, and post-turnaround virialization/accretion, so they cannot resolve the `2609.14218` dust-vs-particle threshold gap or give true Kerr remnant spins.
2. **Uniform-FFT dynamic range ($\gamma \ge 0.64$):** Very broad spectra ($\gamma \approx 0.30$) require $k_{\max}/k_{\min} > 100$ (adaptive/multigrid FFTs) beyond our $N=32\text{–}96$ uniform grids; the log-normal $\Delta=0.72$ box discretizes to $\gamma=0.6378$.
3. **Finite-size non-local hoop & 96-sample residual pool:** Our 9D MC constrains $T(s_c)$ at $\mathbf{q}=0$ using a 96-realization residual pool `L_pool, R_pool`, omitting full 3D boundary-integrated hoop distortion (`boundary_r_rms_1lpt = 0.28–0.38 q_0`), velocity dispersion (`arXiv:2507.18312`), and 3LPT+ terms (which can be $\mathcal{O}(1)$ relative to 2LPT at $t_{\rm ta}$ and $t_c$).
4. **Sampling variance at $\gamma=0.99, \sigma_h^* \ge 5\times 10^{-3}$:** `ESS` falls to `106` (`SE 9.5%`) at $5\times 10^{-3}$, `56` (`13.3%`) at $0.01$, and `5` (`45.5%`) at $0.05$ where the asymptotic proposal shifts near the nonlinear turnover.
