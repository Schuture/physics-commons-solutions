# PC-003792: 2LPT Nonlinear Collapse Threshold, Abundance, and Spin in Early Matter Domination

## Scope & Honest Framing (`partial`)

This study targets the open nonlinear-dynamics gap noted in Ye et al. (2025, [`arXiv:2508.10070`](https://arxiv.org/abs/2508.10070), Sec. VI): *"Our calculation of PBH spins is carried out only to first order in the displacement vector $\vec{D}$, thereby neglecting nonlinear contributions. It remains unclear whether higher-order terms could make a significant impact on the spin."* It also cross-checks the triaxial collapse threshold against the Newtonian limit of the $w=0$ profile studied in 3+1D numerical relativity by Yoo, Escrivà, Harada & Kohri (2026, [`arXiv:2609.14218`](https://arxiv.org/abs/2609.14218), Eq. 5.1) and the soft-fluid context of Escrivà & Yoo (2025, [`arXiv:2410.03452`](https://arxiv.org/abs/2410.03452)).

**Why `partial`:** All calculations here are **Newtonian** — exact second-order Lagrangian perturbation theory (2LPT) on 3D periodic FFT grids with Hoffman–Ribak (1991) peak conditioning, cross-checked against Bond–Myers (1996) ellipsoidal collapse ODEs and Thorne's flat-space hoop criterion. We do **not** run constraint-satisfying 3+1D full-GR evolutions, do **not** map soft fluids ($0 < w < 1/10$), do **not** treat initial angular momentum beyond tidal torque, and do **not** resolve the dust-caustic vs. collisionless-particle apparent-horizon gap reported in `arXiv:2609.14218`.

---

## Summary of Main Findings

### 1. Absolute Convergence and Two-Regime $\lambda_3$-Tail of Eq. (40) (`arXiv:2508.10070`)

*(Correction: an earlier draft erroneously claimed a logarithmic divergence as $\lambda_3 \to 0^+$; that claim is withdrawn.)*

- **Absolute convergence at fixed $\sigma_h^* > 0$:** In Eq. (40) of `arXiv:2508.10070`, the integrand is proportional to $(2\nu)^{3/2}(\lambda_1\lambda_2\lambda_3)^{1/2} (\lambda_1-\lambda_2)(\lambda_2-\lambda_3)(\lambda_1-\lambda_3)\, e^{-Q_3/2}\,\Theta(x_{\rm th} - x_l)$. Because $\Theta \in \{0, 1\}$ and $e^{-Q_3/2}$ is Gaussian-integrable over the five tidal parameters $(\tilde D_B, \tilde D_C, w_1, w_2, w_3)$ uniformly as $\lambda_3 \to 0^+$, the integral **converges absolutely** for every fixed $\sigma_h^* > 0$.
- **Two-regime structure in $\lambda_3$** ([fig1_abundance_1lpt_vs_2lpt.png](file://fig1_abundance_1lpt_vs_2lpt.png), right panel; Table 3): Holding $(\gamma=0.70, \nu=2, \lambda_1=1, \lambda_2=0.5)$ fixed:
  - **Intermediate plateau ($\sigma_h^{*2} \ll \lambda_3 \ll \lambda_2$):** All five hoop widths ($\Delta\tilde D_B, \Delta\tilde D_C, \Delta w_3 \propto \sigma_h^*\lambda_3^{-1/2}$; $\Delta w_1, \Delta w_2 \propto \sigma_h^*\lambda_3^{0}$) lie inside the Gaussian core of $e^{-Q_3/2}$, so $dN_{\rm BH}/d\ln\lambda_3 \propto \sigma_h^{*5}\lambda_3^{+1/2}$ while $d\beta/d\ln\lambda_3 / \sigma_h^{*5} \approx 775\text{–}990$ and $d(\tilde a N_{\rm BH})/d\ln\lambda_3 / \sigma_h^{*5.5} \approx 31\text{–}42$ stay nearly flat.
  - **Gaussian-saturation turnover ($\lambda_3 \lesssim \sigma_h^{*2}$):** Once $\sigma_h^*\lambda_3^{-1/2} \gtrsim \mathcal{O}(1)$, the Gaussian $e^{-Q_3/2}$ cuts off $(\tilde D_B, \tilde D_C, w_3)$ at $\mathcal{O}(1)$ while $(w_1, w_2)$ remain $\mathcal{O}(\sigma_h^*)$. Both $d\beta/d\ln\lambda_3$ and $d(\tilde a N_{\rm BH})/d\ln\lambda_3$ then decay cleanly as **$\propto \lambda_3^{+3/2}$** ($d\beta/d\ln\lambda_3 \propto \sigma_h^{*2}\lambda_3^{+3/2}$). At $\sigma_h^* = 10^{-2}$, $d\beta/d\ln\lambda_3 / \sigma_h^{*5}$ drops from `1577` ($\lambda_3 = 10^{-2}$) to `10.71` ($10^{-4}$), `0.341` ($10^{-5}$), `0.0111` ($10^{-6}$), and `3.47e-4` ($10^{-7}$), with $(d\beta/d\ln\lambda_3 / \sigma_h^{*5})/\lambda_3^{3/2} = (1.07\text{–}1.11)\times 10^7$. Across $\sigma_h^* = 10^{-4}$ and $10^{-6}$, the curves collapse onto a single function of $\lambda_3/\sigma_h^{*2}$ (Table 3).
- **Consequence for the full uncut integral ($\lambda_3 > 0$) and comparison with `arXiv:2508.10070` Tables 1–3:** Integrating the intermediate plateau over $\sigma_h^{*2} \lesssim \lambda_3 \lesssim \mathcal{O}(1)$ yields a finite integral at every fixed $\sigma_h^* > 0$, but for broad spectra ($\gamma < 1$) the uncut ratios $\beta/\sigma_h^{*5}$, $\bar M/M^*$, and $\langle\tilde a(t_c)\rangle_{\rm BH}/\sigma_h^{*1/2}$ grow linearly with $\ln(1/\sigma_h^*)$ as $\sigma_h^* \to 0^+$ (while $N_{\rm BH}/\sigma_h^{*5}$ approaches a constant). At $\sigma_h^* = 10^{-2}$, where $\lambda_3 \sim \sigma_h^{*2} = 10^{-4}$ lies inside the core, our converged uncut 1LPT integral matches `arXiv:2508.10070` Tables 1–3 ($\gamma=0.99$: `12,557` vs `12,647`, $\bar M = 15.1$; $\gamma=0.80$: `93,514` vs `91,338`, $\bar M = 36.6$ vs `36.3`; $\gamma=0.70$: `273,734` vs `266,296`, $\bar M = 58.5$ vs `57.7`, $\langle\tilde a\rangle/\sigma_h^{*1/2} = 0.96$ vs `0.91`). At $\sigma_h^* = 10^{-6}$, however, both the factorized `Gamma(2.5)` + fixed-width Gaussian sampler of `arXiv:2508.10070` Eq. (86) (`99%` of accepted samples at $\lambda_3 > 0.022$ for $\gamma = 0.70$, giving `1.78e5`) and an unstratified `Gamma(1.5)` sampler with `l3_min = 0` (giving `2.3–5.0e5`, mean `~3.2e5`, `ESS = 42–355`, because $v = \lambda_2 - \lambda_3 \sim \mathrm{Gamma}(2.5)$ has infinite variance against the $v^0$ small-$\lambda_3$ integrand and misses $\lambda_3 \in [10^{-10}, 10^{-3}]$) undersample the plateau; converged log-stratified MC over $(0,\infty)$ gives $\beta_{\rm 1LPT}/\sigma_h^{*5} = 1{,}129{,}613 \pm 21{,}500$ at $\gamma = 0.70$ (`1,043,157` at grid $\gamma = 0.7058$).
- **Why we report both uncut ($\lambda_3 > 0$) and compact-peak ($\lambda_3 \ge 0.10$) results:** The uncut integral is finite and we evaluate it directly with converged log-stratified MC. At the same time, peaks in the $\lambda_3 \ll 0.1$ tail have semi-major axis $A_3 = \sqrt{2\nu/\lambda_3}\,q_0^* \gg q_0^*$ (up to $10^5\,q_0^*$ at $\sigma_h^* = 10^{-6}$), far outside both the local quadratic peak expansion (`2508.10070` Eq. 23) and our $L = 24\text{–}32\,q_0^*$ periodic FFT boxes. Reporting both the **uncut ($\lambda_3 > 0$)** integral and the **compact-peak ($\lambda_3 \ge 0.10$, $A_3 \lesssim 7\,q_0^*$)** subpopulation separates model-domain behavior from the extreme-prolate tail without invoking any divergence.

### 2. 2LPT Abundance Enhancement: Uncut ($\lambda_3 > 0$) and Compact-Peak ($\lambda_3 \ge 0.10$)

- In an Einstein–de Sitter (EdS) background, $\nabla_q \cdot \mathbf{D}^{(2)} = -\frac{3}{7}\mu_2(D^{(1)}_{,})$ ($D_2 = -\frac{3}{7} D_1^2$; verified against exact spherical collapse: $b(\delta_1) = 1 - \frac{1}{3}\delta_1 - \frac{1}{21}\delta_1^2$, $\delta_{\rm NL} = \delta_1 + \frac{17}{21}\delta_1^2$, collapse scale $f_2 = s_c^{\rm 2LPT}/s_c^{\rm 1LPT} = (-7+\sqrt{133})/6 = 0.75543$).
- Analytically, earlier isotropic collapse expands the allowed 5D tidal volume by $f_2^{-10}(1 + s_c^{\rm 2LPT}\kappa)^{-5}$, giving **`5.22×`** for the Gaussian monochromatic profile in the $e \to 0$ limit ($\kappa = 4/35 = 0.11429$; symmetric $e=0.02$ difference gives $\kappa_{zy} = 0.11428$, while the one-sided $zx$ secant gives $0.11036 \Rightarrow 5.41\times$).
- Exact 9D peak-theory MC using the exact 3D FFT bilinear tensor $B_{ab}$ + 96 Hoffman–Ribak residual realizations gives ([fig1_abundance_1lpt_vs_2lpt.png](file://fig1_abundance_1lpt_vs_2lpt.png), left panel; Tables 1a–1b):
  - **Uncut domain ($\lambda_3 > 0$, converged log-stratified MC, $\sigma_h^* = 10^{-6}$, SE `1.2–2.0%`):** 2LPT+res enhances $\beta$ by **`3.85–7.66×`** over 1LPT across $\gamma = 0.6378\text{–}0.9891$: `7.66×` (`7.48×` MF) at $\gamma = 0.9891$, `4.38×` (`4.32×` MF) at $\gamma = 0.8002$, `4.70×` (`4.58×` MF) at $\gamma = 0.7058$, and `3.85×` (`3.99×` MF) at $\gamma = 0.6378$. At $\sigma_h^* = 10^{-2}$, the uncut enhancement spans **`3.12–7.45×`**. For $\gamma < 1$, the uncut enhancement is smaller than on compact peaks because strongly prolate peaks ($\lambda_3 \ll 0.1$) carry positive $M_2$ anisotropy ($\tilde D_B^{(2)} > 0$), forcing $\tilde D_B \approx -s_c \tilde D_B^{(2)} < 0$ against the positive $y\gamma$ correlation in $Q_3$ and shifting the Gaussian-saturation turnover up by $f_2^{-2}$. Consequently, 2LPT shifts relative weight slightly toward more compact peaks and lowers uncut $\bar M/M^*$ (`116.9→87.5`, `330.2→259.9`, `522.8→410.3`).
  - **Compact-peak subpopulation ($\lambda_3 \ge 0.10$, $\sigma_h^* = 10^{-6}$, SE `1.2–2.0%`):** 2LPT+res preserves $\beta \propto \sigma_h^{*5}$ and enhances $\beta$ by **`5.27–7.66×`**: `7.66×` (`7.48×` MF) at $\gamma = 0.9891$ (identical to uncut since $\lambda_3 < 0.10$ is negligible for narrow spectra), `5.85×` (`6.17×` MF) at $\gamma = 0.8002$, `6.15×` (`6.35×` MF) at $\gamma = 0.7058$, and `5.27×` (`5.74×` MF) at $\gamma = 0.6378$.
  - **Cutoff sensitivity ($\gamma = 0.7058$):** Across $\lambda_{3,\min} = 0.20, 0.10, 0.05, 0.02, 0$ (uncut), $\beta_{\rm 2LPT+res}/\beta_{\rm 1LPT}$ moves smoothly from **`6.49× → 5.97× → 5.87× → 5.54× → 4.70×`** at $\sigma_h^* = 10^{-6}$ (`6.48× → 5.93× → 5.88× → 5.53× → 4.47×` at $\sigma_h^* = 10^{-4}$).

### 3. Collapse Spin $\langle\tilde a(t_c)\rangle_{\rm BH}$ and Tentative Truncated-2LPT Turnaround Diagnostic

- **Spin at collapse $t_c$** ([fig2_spin_scaling_and_pdf.png](file://fig2_spin_scaling_and_pdf.png)): Enforcing the hoop criterion on $T(s_c) = \mathbb{1} - s_c M_1 - s_c^2 M_2 = \mathcal{O}(\sigma_h^*)$ keeps the physical lever arm at collapse $\mathcal{O}(\sigma_h^*) q_0$, so spin remains small as $\sigma_h^* \to 0^+$ in 2LPT:
  - **Uncut ($\lambda_3 > 0$):** Because the $\sigma_h^{*2} \ll \lambda_3 \ll \lambda_2$ prolate plateau contributes logarithmically to $a N_{\rm BH}$ while $N_{\rm BH}/\sigma_h^{*5}$ stays constant, $\langle\tilde a(t_c)\rangle_{\rm BH}$ scales as $\sigma_h^{*1/2}\ln(1/\sigma_h^*)$ for $\gamma < 1$ (and $\sigma_h^{*1/2}$ for $\gamma = 0.9891$). At $\sigma_h^* = 10^{-6}$, 2LPT shifts $\langle\tilde a(t_c)\rangle_{\rm BH}/\sigma_h^{*1/2}$ slightly downward (`-3%` to `-16%`): **`0.0455 → 0.0441`** ($\gamma=0.99$), **`2.319 → 1.957`** ($\gamma=0.80$), **`6.839 → 6.569`** ($\gamma=0.71$), and **`10.449 → 9.992`** ($\gamma=0.64$), because 2LPT favors more compact peaks relative to the high-spin $\lambda_3 \ll 0.1$ tail.
  - **Compact-peak subpopulation ($\lambda_3 \ge 0.10$):** $\langle\tilde a(t_c)\rangle_{\rm BH} \propto \sigma_h^{*+1/2}$ cleanly with an $\mathcal{O}(1)$ shift: **`0.0455 → 0.0441`** ($\gamma=0.99$), **`0.392 → 0.433`** ($\gamma=0.80$, `+10%`), **`0.586 → 0.690`** ($\gamma=0.71$, `+18%`), and **`0.705 → 0.816`** ($\gamma=0.64$, `+16%`).
- **Turnaround diagnostic at $t_{\rm ta} = s_c/2$ (*tentative* truncated-2LPT central-tensor effect):**
  - Within truncated quadratic 2LPT evaluated at $\mathbf{q} = 0$, $D_1 \propto a$ and $D_2 \propto a^2$ cannot cancel simultaneously at $t_{\rm ta}$ and $t_c$. Peaks constrained to collapse isotropically at $t_c$ therefore carry an $\mathcal{O}(1)$ off-diagonal 1LPT tide $w^{(1)}_i = -s_c w^{(2)}_i + \mathcal{O}(\sigma_h^*)$ sourced by the non-mirror-symmetric Hoffman–Ribak residual shear $M_2^{\rm res}$ (pure mean-field `2LPT(MF)` gives $w^{(2),\rm MF}_i = 0$). Evaluated at $s_{\rm ta} = s_c/2$, this produces a **tentative** turnaround upturn $\langle\tilde a_{\rm 2LPT}(t_{\rm ta})\rangle_{\rm BH} \simeq c_\gamma \sigma_h^{*-1/2}$ with $c_\gamma = 1.0\times 10^{-4}, 1.6\times 10^{-4}, 2.4\times 10^{-4}$ for $\gamma = 0.80, 0.71, 0.64$ on the $\lambda_3 \ge 0.10$ subpopulation (`3.5e-4, 9.7e-4, 1.6e-3` uncut; exact 2LPT spherical turnaround $d(s\bar b)/ds = 0$ gives $s_{\rm ta} = 1.1943$ vs $s_c/2 = 1.1331$, shifting the factor by `0.968×`).
  - **Why this turnaround $\sigma_h^{*-1/2}$ reversal is marked *tentative*:** (1) At $t_{\rm ta}$ and $t_c$, $s_c \delta \sim 1$ so 3LPT+ higher-order terms are $\mathcal{O}(1)$ relative to 2LPT and can modify or spoil the $t_c$-vs-$t_{\rm ta}$ cancellation; (2) our own **direct 3D CM-subtracted Hoffman–Ribak volume integrals** on triaxial peaks ($\nu=2.5, \vec\lambda \propto (1.5, 1, 0.5)$, 24 realizations; medians of $\tilde a\sqrt{\sigma_h^*}$) confirm that while pure quadratic 2LPT cancellation gives $\tilde a(t_c) \le 9.56\times 10^{-18}$ vs $\tilde a(t_{\rm ta})\sigma_h^{*1/2} = 9.39\times 10^{-5}$ ($\gamma=0.99$), $6.65\times 10^{-4}$ ($\gamma=0.80$), and $8.33\times 10^{-4}$ ($\gamma=0.71$; `2.50e-18` spherical), beyond-quadratic $\mathcal{O}(q^4)$ terms in 1LPT (`1lpt_full_cm` medians: `5.46e-3, 6.14e-3, 7.63e-3` triaxial; `2.97e-4` spherical), 2LPT (`2qxd2`: `5.00e-3, 7.01e-3, 6.86e-3`), and $\mathbf{D}^{(1)}\times\mathbf{D}^{(2)}$ (`s1xd2`: `1.83e-3, 2.59e-3, 2.54e-3`) are an order of magnitude larger when only the central $\mathbf{q}=0$ tensor is constrained (`boundary_r_rms_1lpt = 0.28–0.38 q_0`); and (3) non-perturbative/GR turnaround-to-collapse torque evolution is not modeled. We therefore treat the turnaround scaling reversal strictly as a tentative truncated-2LPT diagnostic rather than an established physical prediction.

### 4. Triaxial Collapse Thresholds $\mu_{\rm th}(e, p)$ vs. `arXiv:2609.14218` NR

*(Correction: fixed the axis-pairing bug in `hoop_mu_threshold_from_model` by projecting $M_2$ into the sorted eigenbasis of $M_1$ so all three principal axes are matched identically for all $(e, p, \theta_{\rm mis})$.)*

- For the exact `arXiv:2609.14218` Eq. (5.1) profile at $aH = k/\sqrt{6}$ (normalization $d_{\rm phys} = \frac{12}{5}\mu M_1$), our FFT 1LPT matches Eq. (5.15) $\hat h(e,p)$ to 4+ digits on the ordered eigenvalue domain $e + p \ge 0$ (including all of $p = 0$; at oblate $(e=0.05, p=-0.10)$ where $1-2p > 1+3e+p$ swaps the first two eigenvalues, raw Eq. 5.15 gives `0.2622` vs. the correctly sorted FFT `0.2770`).
- With matched principal axes, nonlinear collapse **systematically lowers** $\mu_{\rm th}$ relative to 1LPT ([fig3_triaxial_thresholds_vs_nr.png](file://fig3_triaxial_thresholds_vs_nr.png), [triaxial_thresholds_p0.csv](file://triaxial_thresholds_p0.csv), Table 2):
  - At $e = 0.20, p = 0$: **$\mu_{\rm th} = 0.4517$** (1LPT) $\to$ **`0.3751`** (2LPT FFT, **`0.830×`**) $\to$ **`0.2630`** (Bond–Myers ODE, **`0.582×`**).
  - Over $e = 0.02\text{–}0.30$ at $p = 0$: `2LPT/1LPT` runs smoothly from **`0.731×` to `0.878×`** (`0.73–0.88`), and `BM/1LPT` runs from **`0.365×` to `0.699×`**.
  - Across the 2D grid $e \in [0.05, 0.25], p \in [-0.10, 0.10]$ (25 points): `2LPT/1LPT` spans **`0.749–0.859×`** (smooth across prolate and oblate $p$, with the previous spurious kink at $p=-0.10$ eliminated by matched axis pairing) and `BM/1LPT` spans **`0.394–0.666×`**.
- Both nonlinear Newtonian estimates lie well inside `2609.14218`'s wide $20\times$ NR uncertainty gap at $e = 0.20$ (dust fluid crashes before horizon formation for $\mu \le 0.95$; collisionless particles form an apparent horizon for $\mu \ge 0.05$ with localized Hamiltonian constraint violation).

---

## Tables

### Table 1a: Full Uncut Peak-Theory 1LPT vs 2LPT ($\lambda_3 > 0$, no cutoff; $\sigma_h^* = 10^{-6}$, converged log-stratified MC)

| $\gamma$ (exact) | $\beta_{\rm 1LPT}/\sigma_h^{*5}$ (SE) | $\beta_{\rm 2LPT+res}/\sigma_h^{*5}$ (SE) | Ratio (MF) | $\bar M/M^*$ (1LPT → 2LPT) | $\langle\tilde a(t_c)\rangle/\sigma_h^{*1/2}$ (1LPT → 2LPT) | Tentative $c_\gamma^{\rm ta}$ (2LPT) |
|---:|---:|---:|---:|---:|---:|---:|
| 0.9891 | 9,087 (1.2%) | 69,632 (1.4%) | 7.66× (7.48×) | 15.1 → 15.0 | 0.0455 → 0.0441 | $<10^{-5}$ |
| 0.8002 | 205,558 (1.7%) | 901,265 (1.8%) | 4.38× (4.32×) | 116.9 → 87.5 | 2.319 → 1.957 | $3.5\times 10^{-4}$ |
| 0.7058 | 1,043,157 (1.9%) | 4,898,561 (1.9%) | 4.70× (4.58×) | 330.2 → 259.9 | 6.839 → 6.569 | $9.7\times 10^{-4}$ |
| 0.6378 | 2,417,416 (2.0%) | 9,315,485 (1.9%) | 3.85× (3.99×) | 522.8 → 410.3 | 10.449 → 9.992 | $1.6\times 10^{-3}$ |

*(Bottom power-law cap stratum $\lambda_3 \in (0, 5\times 10^{-14}]$ contributes $< 10^{-4}\%$ of $\beta$. At $\sigma_h^* = 10^{-2}$, uncut `2LPT+res/1LPT` ratios are `7.45×`, `4.77×`, `3.91×`, and `3.12×` for $\gamma = 0.9891, 0.8002, 0.7058, 0.6378$, respectively. Tentative $c_\gamma^{\rm ta} = \langle\tilde a_{\rm 2LPT}(t_{\rm ta})\rangle\sigma_h^{*1/2}$ is a truncated-2LPT central-tensor diagnostic only.)*

### Table 1b: Compact-Peak Subpopulation ($\lambda_3 \ge 0.10$, peak-expansion locality $A_3 \lesssim 7\,q_0^*$; $\sigma_h^* = 10^{-6}$)

| $\gamma$ (exact) | $\beta_{\rm 1LPT}/\sigma_h^{*5}$ (SE) | $\beta_{\rm 2LPT+res}/\sigma_h^{*5}$ (SE) | Ratio (MF) | $\bar M/M^*$ (1LPT → 2LPT) | $\langle\tilde a(t_c)\rangle/\sigma_h^{*1/2}$ (1LPT → 2LPT) | Tentative $c_\gamma^{\rm ta}$ (2LPT) |
|---:|---:|---:|---:|---:|---:|---:|
| 0.9891 | 9,087 (1.2%) | 69,632 (1.4%) | 7.66× (7.48×) | 15.1 → 15.0 | 0.0455 → 0.0441 | $<10^{-5}$ |
| 0.8002 | 46,789 (2.0%) | 273,749 (1.8%) | 5.85× (6.17×) | 30.1 → 28.8 | 0.3921 → 0.4330 | $1.0\times 10^{-4}$ |
| 0.7058 | 92,063 (2.0%) | 566,080 (1.9%) | 6.15× (6.35×) | 40.8 → 38.9 | 0.5856 → 0.6905 | $1.6\times 10^{-4}$ |
| 0.6378 | 133,423 (1.9%) | 702,753 (1.9%) | 5.27× (5.74×) | 47.9 → 45.5 | 0.7047 → 0.8158 | $2.4\times 10^{-4}$ |

### Table 2: Triaxial Collapse Thresholds $\mu_{\rm th}(e, p=0)$ (`2609.14218` Eq. 5.1 Profile, Matched Eigenframe)

| $e$ | 1LPT Eq. (5.15) | 1LPT (FFT) | 2LPT (3D FFT) | 2LPT/1LPT | Bond–Myers ODE | BM/1LPT |
|---:|---:|---:|---:|---:|---:|---:|
| 0.00 | 0.0000 | 0.0000 | 0.0000 | — | 0.0001 | — |
| 0.02 | 0.1029 | 0.1029 | 0.0752 | 0.731× | 0.0375 | 0.365× |
| 0.05 | 0.2186 | 0.2186 | 0.1636 | 0.749× | 0.0861 | 0.394× |
| 0.10 | 0.3422 | 0.3422 | 0.2659 | 0.777× | 0.1559 | 0.456× |
| 0.15 | 0.4125 | 0.4125 | 0.3319 | 0.805× | 0.2143 | 0.520× |
| 0.20 | 0.4517 | 0.4517 | 0.3751 | 0.830× | 0.2630 | 0.582× |
| 0.25 | 0.4720 | 0.4720 | 0.4035 | 0.855× | 0.3032 | 0.642× |
| 0.30 | 0.4805 | 0.4805 | 0.4219 | 0.878× | 0.3360 | 0.699× |

### Table 3: Two-Regime $\lambda_3$-Tail Convergence of `arXiv:2508.10070` Eq. (40) ($\gamma=0.70, \nu=2, \lambda_1=1, \lambda_2=0.5$, 1LPT)

| $\sigma_h^*$ | $\lambda_3$ | $dN_{\rm BH}/d\ln\lambda_3 / \sigma_h^{*5}$ | $d\beta/d\ln\lambda_3 / \sigma_h^{*5}$ (SE) | $d(\tilde a N_{\rm BH})/d\ln\lambda_3 / \sigma_h^{*5.5}$ | $(d\beta/d\ln\lambda_3 / \sigma_h^{*5})/\lambda_3^{3/2}$ | Regime |
|---:|---:|---:|---:|---:|---:|:---|
| $10^{-2}$ | $10^{-2}$ | 13.94 | 1576.6 (19.1) | 62.09 | $1.58\times 10^{6}$ | turnover bump |
| $10^{-2}$ | $10^{-4}$ | 0.009 | 10.71 (0.12) | 0.679 | $1.07\times 10^{7}$ | $\propto \lambda_3^{+3/2}$ decay |
| $10^{-2}$ | $10^{-5}$ | $3\times 10^{-5}$ | 0.3414 (0.0040) | 0.0217 | $1.08\times 10^{7}$ | $\propto \lambda_3^{+3/2}$ decay |
| $10^{-2}$ | $10^{-6}$ | $1\times 10^{-7}$ | 0.0111 (0.0001) | 0.0007 | $1.11\times 10^{7}$ | $\propto \lambda_3^{+3/2}$ decay |
| $10^{-4}$ | $10^{-2}$ | 7.21 | 815.9 (10.6) | 29.80 | $8.16\times 10^{5}$ | flat plateau |
| $10^{-4}$ | $10^{-6}$ | 0.132 | 1488.3 (21.0) | 65.87 | $1.49\times 10^{12}$ | turnover bump |
| $10^{-4}$ | $10^{-8}$ | $3\times 10^{-5}$ | 9.604 (0.125) | 0.663 | $9.60\times 10^{12}$ | $\propto \lambda_3^{+3/2}$ decay |
| $10^{-4}$ | $10^{-9}$ | $1\times 10^{-7}$ | 0.3101 (0.0040) | 0.0217 | $9.81\times 10^{12}$ | $\propto \lambda_3^{+3/2}$ decay |
| $10^{-6}$ | $10^{-5}$ | 0.221 | 789.4 (11.9) | 33.08 | $2.50\times 10^{10}$ | flat plateau |
| $10^{-6}$ | $10^{-10}$ | 0.001 | 1427.3 (20.0) | 63.11 | $1.43\times 10^{18}$ | turnover bump |
| $10^{-6}$ | $10^{-12}$ | $3\times 10^{-7}$ | 9.556 (0.121) | 0.658 | $9.56\times 10^{18}$ | $\propto \lambda_3^{+3/2}$ decay |
| $10^{-6}$ | $10^{-13}$ | $1\times 10^{-9}$ | 0.3087 (0.0041) | 0.0214 | $9.76\times 10^{18}$ | $\propto \lambda_3^{+3/2}$ decay |

---

## Benchmarks, Identities & Convergence

1. **Doroshkevich (`1609.01588`) & Monochromatic $\gamma=1$ (`2508.10070` Tables 4–5):** At $\sigma_h^* = 10^{-6}$ ($10^{-4}$): $\beta_0/\sigma^5 = 0.05622$ (`0.05625`, ref `0.05556`); $\bar M/M^* = 14.697$ (`6√6 = 14.6969`, ref `14.7`); $\beta/\bar\sigma_h^5 = 1.0777$ (`1.0822`, ref `1.08`, ratio `19.17×` / `19.24×`). At $\sigma_h^* = 0.01, 0.05$, we match Table 4 (`14.715` vs `14.7`, `15.451` vs `15.5`) and Table 5 (`1.498` vs `1.51`, `2.761` vs `2.77`).
2. **Broad-spectrum 1LPT vs `arXiv:2508.10070` Tables 1–3 & 2LPT $\lambda_3$-tail decay:** At exact $\gamma = 0.99$, our conditional-$\nu$ Gaussian-product sampler gives `9,062 (1.3%)` at $\sigma_h^* = 10^{-6}$ (ref `9,037`, $\bar M = 15.1$, $\langle\tilde a\rangle/\sigma_h^{*1/2} = 0.0434$ vs `0.0423`), `12,557 (2.3%)` at $\sigma_h^* = 10^{-2}$ (ref `12,647`), and `26,636 (3.9%)` at $\gamma=0.9891, \sigma_h^*=0.05$ (`ESS=655`, ref `27,071`, $\bar M=15.9$). At $\sigma_h^* = 10^{-2}$, exact uncut $\gamma = 0.80$ gives `93,514 (1.5%)`, $\bar M = 36.6$ (ref `91,338`, `36.3`), and $\gamma = 0.70$ gives `273,734 (1.6%)`, $\bar M = 58.5$, $\langle\tilde a\rangle/\sigma_h^{*1/2} = 0.959$ (ref `266,296`, `57.7`, `0.91`). At $\sigma_h^* = 10^{-6}$, reproducing `arXiv:2508.10070` Eq. (86) gives `59,609` ($\gamma=0.80$, $q_{01}(\lambda_3)=0.0383$) and `178,267` ($\gamma=0.70$, $q_{01}(\lambda_3)=0.0224$), confirming it undersamples the $\lambda_3 \in [10^{-10}, 10^{-2}]$ plateau captured by our log-stratified uncut sampler (`205,299` and `1,129,613`). In 2LPT+res at $\gamma = 0.7058, \sigma_h^* = 10^{-2}$, $d\beta/d\ln\lambda_3 / \sigma_h^{*5}$ likewise decays as $\lambda_3^{+3/2}$ (`7.86`, `0.255`, `0.0081` at $\lambda_3 = 10^{-4}, 10^{-5}, 10^{-6}$, with $/ \lambda_3^{3/2} = (7.86\text{–}8.10)\times 10^6$).
3. **Harada et al. (`1707.03595`) Eq. (60) unfiltered 1LPT coefficient:** $\frac{2}{5}\sqrt{\frac{3}{5}} = 0.30984\,q\,\sigma_H^{-1/2}$.
4. **Exact 2LPT Poisson trace & Hoffman–Ribak constraints:** $\max|\mathrm{tr}(M_2) - \frac{3}{7}\mu_2(M_1)| \le 2.2\times 10^{-15}$ ($\gamma=0.99$), $7.5\times 10^{-14}$ ($0.80$), $3.1\times 10^{-11}$ ($0.70$), $8.0\times 10^{-8}$ ($0.64$); HR constraint residual $\le 2.5\times 10^{-14}$.
5. **Spherical collapse & Bond–Myers ODE tolerance convergence:** `alpha_ellip_vec` sum error `0.00e+00`. Spherical $a_c$: `rtol = 1e-6 → 1e-8 → 1e-10` yields `1.686447 → 1.686501 → 1.686503` (exact cycloid $\delta_c = 1.686470$, 1LPT `3.000000`, 2LPT `2.266281`).
6. **MC convergence ($\gamma=0.7058, \sigma_h^*=10^{-6}$, `0.5× → 1.0× → 2.0×` samples):**
   - **Uncut ($\lambda_3 > 0$):** 1LPT $\beta/\sigma_h^{*5} = 1{,}039{,}428\,(2.6\%) \to 1{,}017{,}932\,(1.8\%) \to 1{,}033{,}520\,(1.3\%)$ (`ess_equiv = 1458 → 3044 → 6092`); 2LPT+res $= 4{,}876{,}910\,(2.8\%) \to 4{,}788{,}440\,(2.0\%) \to 4{,}791{,}551\,(1.3\%)$ (`ess_equiv = 1250 → 2492 → 5581`, ratio `4.69× → 4.70× → 4.64×`, **1.8% drift over 4× samples**).
   - **Compact ($\lambda_3 \ge 0.10$):** 2LPT+res $= 589{,}829\,(2.9\%) \to 591{,}271\,(2.0\%) \to 585{,}385\,(1.5\%)$ (`ess_equiv = 1196 → 2522 → 4522`, ratio `5.97× → 6.32× → 6.25×`, **1.0% drift over 4× samples**).
7. **3D FFT grid, box, rotational & degenerate-eigenvalue convergence ($e=0.20, p=0$, 2LPT, matched eigenframe):** `N=32, 48, 64, 96` ($L=24$) and `L=16, 32` ($N=64$) all yield **`mu_th_2lpt = 0.375104`** (`0.3751038–0.3751049`, $\mathrm{tr}(M_2)$ err $\le 8.2\times 10^{-13}$). Across $\theta_{\rm mis} = 0^\circ, 15^\circ, 30^\circ, 45^\circ$, `mu_th_2lpt = 0.37510444–0.37510456` (7-digit rotational invariance) and $M_2$ eigenvalues stay `[0.01644, 0.04713, 0.06215]`. Direct $6\times 6$ quadratic-eigenvalue companion-matrix checks agree with `hoop_mu_threshold_from_model` to $\le 1.4\times 10^{-12}$ across both triaxial and axisymmetric degenerate ($p = \pm e$, $\theta_{\rm mis} = 0^\circ, 17^\circ, 37^\circ$) cases, and across all 25 2D $(e, p)$ points $| \mu_{\rm 2LPT}(N=64) - \mu_{\rm 2LPT}(N=48) | \le 2.8\times 10^{-12}$.
8. **Independent analytic, Jacobian & HR-grid cross-checks (`verify_revision.py`, ~45s):** The analytic $E(e)\to 1$ disk asymptote of Eq. (40) as $\lambda_3 \to 0^+$ gives $(d\beta/d\ln\lambda_3)/(\sigma_h^{*2}\lambda_3^{3/2}) = 9.83 \pm 0.09$, matching our Table 3 MC (`9.81` at $\sigma_h^* = 10^{-4}$, `9.76` at $10^{-6}$) within $1\sigma$; direct raw-$\theta$ MC at $\sigma_h^* = 10^{-2}, \lambda_3 = 10^{-4}$ gives `10.40 ± 0.39` vs. `10.71`; central finite-difference checks of the analytic Jacobian $|\det(\partial\theta/\partial e_5)|$ in `_solve_theta_newton` agree to $\le 1.8\times 10^{-9}$ across plateau ($\lambda_3 = 10^{-6}$), turnover ($\lambda_3 = 10^{-11}$), and large-$\sigma_h^*$ regimes; `HR2LPTBasis` grid refinement `N=32` ($\gamma=0.7058$) $\to$ `N=48` ($\gamma=0.7008$) shifts uncut and compact 2LPT(MF)/1LPT ratios by $< 2\%$; all spin PDFs integrate to `1.0000`.

## Reproduction

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u solve_pc003792.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u verify_revision.py
```
Runtime: ~15.6 min (`solve_pc003792.py`) and ~45 s (`verify_revision.py`) on 1 CPU core, `<1 GB` RAM. Code: `lpt_peak_core.py`, `solve_pc003792.py`, `verify_revision.py`. Outputs: `results_main.json`, `triaxial_thresholds_p0.csv`, `fig1_abundance_1lpt_vs_2lpt.png`, `fig2_spin_scaling_and_pdf.png`, `fig3_triaxial_thresholds_vs_nr.png`.

## Limitations & Weakest Step

1. **Newtonian approximation vs. 3+1D GR (weakest step):** Truncated 2LPT and Bond–Myers ODEs with the flat-space hoop criterion omit GR horizon dynamics, pressure/shell-crossing physics, and post-turnaround virialization/accretion, so they cannot resolve the `2609.14218` dust-vs-particle threshold gap or give true Kerr remnant spins.
2. **Breakdown of the local peak expansion in the $\lambda_3 \ll 0.1$ tail:** Although Eq. (40) is mathematically finite on $\lambda_3 \in (0,\infty)$, the $\lambda_3 \ll 0.1$ plateau dominating the uncut broad-spectrum integral at $\sigma_h^* \ll 1$ corresponds to peaks with semi-major axis $A_3 = \sqrt{2\nu/\lambda_3}\,q_0^* \gg q_0^*$, outside the local quadratic peak expansion (`2508.10070` Eq. 23) and finite FFT boxes ($L = 24\text{–}32\,q_0^*$).
3. **Tentative status of turnaround spin reversal & non-local hoop terms:** Our 9D MC constrains $T(s_c)$ at $\mathbf{q}=0$ using a 96-realization residual pool, omitting 3LPT+ terms (which are $\mathcal{O}(1)$ relative to 2LPT at $t_{\rm ta}$ and $t_c$), full 3D boundary-integrated hoop distortion (`boundary_r_rms_1lpt = 0.28–0.38 q_0`), and velocity dispersion (`arXiv:2507.18312`).
4. **Uniform-FFT dynamic range ($\gamma \ge 0.64$):** Very broad spectra ($\gamma \approx 0.30$) require $k_{\max}/k_{\min} > 100$ beyond $N=32\text{–}96$ uniform grids; our broadest log-normal box ($\Delta = 0.72, L = 32, N = 32$) discretizes to $\gamma = 0.6378$. (With the Gaussian-product narrow-spectrum proposal, all $\gamma \in [0.6378, 0.9891]$ and $\sigma_h^* \in [10^{-6}, 0.05]$ achieve `1.2–3.9%` SE and `ess_equiv = 655–6876`; an independent residual-pool check `n_pool = 96` vs `256` at $\gamma=0.7058, \sigma_h^*=10^{-6}$ shifts uncut $\beta$ by `-1.7%` and compact $\beta$ by `-0.9%`.)
