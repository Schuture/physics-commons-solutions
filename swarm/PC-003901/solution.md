# Cooling Dependence of the Amorphous Mismatch Free Energy in a 2D Swap Soft-Sphere Liquid (`PC-003901`)

## Executive Summary & Verdict Recommendation

**Recommended verdict: `partial`.** We apply all three estimators—unconstrained-cavity $\varepsilon$-parallel tempering (`cavity_pt`, $N=576$, $T \in \{0.200, 0.115, 0.070\}$, $R \in \{2,4\}$), periodic-box bulk $\varepsilon$-PT (`bulk_pt`, $L=8, N=64$, $T \in \{0.200, 0.165, 0.115, 0.070\}$), and inherent-structure (IS) disk exchange (`is_swap`, $N=576$, $T \in \{0.200, 0.165, 0.135, 0.115, 0.090, 0.070\}$, $R \in \{2,3,4,5,6,8\}$, $n=120$ pairs/$R$ plus exact $1152\times 1152$ Hessian vibrational free energy on $n=12$ pairs/$R$, and a $+1$ size check at $N=1024, T=0.070, R \in \{2,4,6,8,10\}$)—to the **exact same 2D polydisperse non-additive $r^{-12}$ soft-sphere liquid** of Guiselin, Tarjus & Berthier (2022, J. Chem. Phys. **156**, 194503, `arXiv:2201.10183`).

The opposite temperature trends reported between the cavity estimate (`arXiv:2201.10183`, $\sim 40\%$ drop on cooling, $\Upsilon/T$ rising) and IS energy estimates (`arXiv:0904.1522`, growing sharply on cooling) are **quantitatively reconciled in a single liquid at identical $T$** by four separable mechanisms (from $T=0.200 \to 0.070$):

1. **Binary overlap jump $\Delta Q$ accounts for the apparent cavity decrease.** Our raw GTB Eq. (12) estimate reproduces the $\sim 40\%$ decrease ($\Upsilon_{\mathrm{GTB}}: 0.1323\pm 0.0797 \to 0.0789\pm 0.0423$, $-40.4\%$, while $\Upsilon_{\mathrm{GTB}}/T: 0.662 \to 1.128$, $+70.4\%$). However, Eq. (12) assumes $\Delta Q = 1$, whereas the asymptotic Debye–Waller overlap jump $\Delta Q_{\mathrm{asym}} = Q(\varepsilon_{\max}) - Q(\varepsilon_{\min})$ grows $+24.5\%$ at $R=2$ ($0.538 \to 0.670$) and $+8.2\%$ at $R=4$ ($0.588 \to 0.636$). Replacing $\varepsilon^*(R)$ by $\varepsilon^*(R)\Delta Q_{\mathrm{asym}}(R)$ converts the raw $-40.4\%$ drop into a flat-to-slightly-rising estimate ($\Upsilon_{\mathrm{GTB}}^{\Delta Q}: 0.0485\pm 0.0459 \to 0.0547\pm 0.0283$, $+12.9\%$, within $\pm 0.03\text{–}0.05$ SE; note $\Delta Q_{\mathrm{br}}$ still gives $-59.6\%$; $\Upsilon_{\mathrm{GTB}}^{\Delta Q}/T: 0.242 \to 0.782$, $+222.5\%$). Note also that $Q(\varepsilon_{\min})$ is still on the rising crossover wing at finite $\varepsilon_{\min}$ (see §2.1–2.2), so $\Delta Q_{\mathrm{asym}}$ slightly underestimates the true $\varepsilon = 0 \to \infty$ jump.
2. **Diffuse cavity halo broadening absorbs a growing bulk-entropy cost (opposite to IS interfaces).** In unconstrained cavities, the high-overlap patch extends well beyond nominal $R$ and broadens strongly on cooling ($R=2$: $w_{\tanh}=0.362 \to 0.889 \to 2.246$, $R_{\mathrm{eff}}^{\mathrm{int}}=2.327 \to 3.295 \to 3.272$; $R=4$: $w_{\tanh}=0.728 \to 1.671 \to 2.639$, $R_{\mathrm{eff}}^{\mathrm{int}}=4.222 \to 4.508 \to 5.812$, with residual far-field tail $\overline{\Delta q}_{\mathrm{far}}=0.1257$ at $T=0.070, R=4$ where **all 4 configs have `rt = 0`**, so `s0`- vs melt-initialized replica memory outside the cavity inflates $q_{\mathrm{hi,far}} - q_{\mathrm{lo,far}} = 0.3422 - 0.2165 = 0.1257$; similarly $T=0.070, R=2$ has `rt=[2,6,9,0]`, $\overline{\Delta q}_{\mathrm{far}}=0.0682$, and $T=0.115, R=4$ has `rt=[0,0,0,0]`, $\overline{\Delta q}_{\mathrm{far}}=0.0292$). In contrast, the IS disk-swap displacement interface **sharpens** slightly or stays compact ($R=2$: $\sigma_{\Delta r}=1.065 \to 0.950$; $R=8$: $\sigma_{\Delta r}=1.407 \to 1.204$). Subtracting the halo entropy over $\pi R_{\mathrm{eff}}^2$ accounts for $62\text{–}66\%$ of the **raw** (uncorrected for $\Delta Q_{\mathrm{asym}}$) single-radius bulk-subtracted excess at $T=0.200$ ($R=2: 66.3\%$, $R=4: 61.9\%$) — and **$43.1\%$ ($R=2$) and $21.2\%$ ($R=4$)** after $\Delta Q_{\mathrm{asym}}$ correction — rising further at low $T$ (pushing $\Upsilon_{\mathrm{geom}}^{\Delta Q}(R=4)$ to zero/negative when using $R_{\mathrm{eff}}^{\mathrm{int}}$; see Caveats).
3. **Pure cross-bond energy $E_{\mathrm{cross}}$ dilutes Cammarota's raw IS growth.** By exact partition $E_\alpha = E_\alpha^{\mathrm{int}} + E_\alpha^{\mathrm{ext}} + E_\alpha^{\mathrm{cross}}$, symmetrizing Cammarota et al. (2009, `arXiv:0904.1522`) Eqs. (8)–(9) yields $\tfrac{1}{2}(E_s^{\alpha\beta}+E_s^{\beta\alpha}) = \Delta E_{\mathrm{IS}} + \overline{E}_{\mathrm{cross}}$, where $\Delta E_{\mathrm{IS}} = \tfrac{1}{2}(E_{\alpha\beta}+E_{\beta\alpha}-E_\alpha-E_\beta)$ vanishes identically for $\alpha=\beta$ while $\overline{E}_{\mathrm{cross}}>0$ does not. For this purely repulsive $r^{-12}$ liquid at $R=8$, $\overline{E}_{\mathrm{cross}}/(2\pi R)$ falls $-21.8\%$ on cooling ($0.1441 \to 0.1127$), diluting the true cross-bond-subtracted mismatch energy growth from **$3.41\times$ ($+240.8\%$, $0.0866 \to 0.2951$)** down to **$1.77\times$ ($+76.8\%$, $0.2307 \to 0.4078$)** in raw $E_s^{\mathrm{Cam}}/(2\pi R)$.
4. **Harmonic vibrational entropy softens—but does not reverse—the IS growth, and finite-$R$ curvature accounts for apparent $\theta>1$.** Across all $6\,T\times 6\,R$ ensembles ($n=12$ pairs/$R$, $0$ negative modes beyond the 2 translational zero modes), frustrated stiffer interface bonds yield $\Delta S_{\mathrm{vib}} < 0$ everywhere ($\Delta F_{\mathrm{vib}} = -T\Delta S_{\mathrm{vib}} > 0$). At $R=8$, $\Delta F_{\mathrm{vib}}/(2\pi R)$ decreases from $+0.0414$ ($+43\%$ of $\Delta E_{\mathrm{IS}}$) at $T=0.200$ to $+0.0256$ ($+8.2\%$) at $T=0.070$, reducing the growth of $\Upsilon_{\mathrm{harm}} = (\Delta E_{\mathrm{IS}}+\Delta F_{\mathrm{vib}})/(2\pi R)$ to **$2.46\times$ ($+146.4\%$, $0.1371 \to 0.3378$)** (still strongly rising on cooling, rejecting $\Upsilon \propto T$: $\Upsilon_{\mathrm{harm}}/T$ climbs from $0.686$ to $4.825$). On $N=576$ ($R=2\text{–}8$), single-power-law fits yield apparent $\theta = 1.18\text{–}1.28$ due to a growing negative curvature offset $c(T)$ in $\Delta E_{\mathrm{IS}} = 2\pi Y_\infty R - c$ ($c: 0.486 \to 1.786$; $Y_\infty: 0.0943 \to 0.3265$, $3.46\times$). At $N=1024, T=0.070$ ($R=2\text{–}10$), $\Delta E_{\mathrm{IS}}/(2\pi R)$ **plateaus** ($0.3017\pm 0.0036$ at $R=8$ vs $0.2998\pm 0.0031$ at $R=10$), confirming agreement with $\theta = 1$ asymptotically and matching $N=576$ within $<2\%$.

**Why `partial` rather than `result`:** While the IS energy, cross-bond decomposition, harmonic vibrational free energy, $N=1024$ finite-size plateau, and cavity radial-profile broadening results have small statistical errors and full convergence, the unconstrained-cavity $\varepsilon$-PT runs are restricted to modest sample sizes ($M=4\text{–}6$ independent reference configurations vs $n_m \in [3,13]$ with 144 centers/cfg in `arXiv:2201.10183`), resulting in large two-radius subtraction uncertainties ($\pm 0.04\text{–}0.08$ on $\Upsilon_{\mathrm{GTB}}$), zero PT round trips (`rt = 0.0`) at $R=4$ for $T=0.115$ and $T=0.070$ (with residual $\overline{\Delta q}_{\mathrm{far}}=0.126$ at $T=0.070, R=4$), one $T=0.200, R=4$ configuration hitting the lower $\varepsilon=0.12$ grid edge, no $R=3$ or $N=1024$ cavity PT, and harmonic-only vibrational entropy (omitting anharmonic/basin-merging free energy). Thus the full finite-temperature equilibrium free-energy mismatch $\Upsilon(T)$ of sharp compact amorphous interfaces remains bounded between the rising $\Upsilon_{\mathrm{harm}}(T)$ ($\sim 0.14\to 0.34$) and the flat-to-weakly-rising $\Upsilon_{\mathrm{GTB}}^{\Delta Q}(T)$ ($\sim 0.05\to 0.055$) rather than pinned with sub-10% precision on the cavity branch.

---

## 1. Model, Observables, and Validation

### 1.1 Exact Model Specification (`arXiv:2201.10183` §III.1–III.2)

We simulate the 2D polydisperse non-additive soft-sphere liquid in a periodic square box of area $L^2 = N/\rho$ ($\rho = 1$, $k_B = 1$, $m = 1$, $v_0 = 1$):
- Diameters drawn from $\mu(\sigma) \propto \sigma^{-3}$ on $[\sigma_{\min}, \sigma_{\max}]$ with $\sigma_{\max} = 1.613048$. To enforce $\langle \sigma \rangle = 1$ identically, [`rfot_ups.cpp`](file://rfot_ups.cpp#L35-L38) sets $\sigma_{\min} = \sigma_{\max}/(2\sigma_{\max}-1) = 0.72460785$ (paper quotes $\sigma_{\min} \approx 0.725$, $\sigma_{\max}/\sigma_{\min} \approx 2.225$).
- Pair potential for $x = r_{ij}/\sigma_{ij} < x_c = 1.25$ with non-additive diameter $\sigma_{ij} = \tfrac{1}{2}(\sigma_i+\sigma_j)(1 - \eta|\sigma_i-\sigma_j|)$, $\eta = 0.2$:
  $$v(x) = x^{-12} + c_0 + c_2 x^2 + c_4 x^4, \qquad c_0 = -\frac{28}{x_c^{12}},\; c_2 = \frac{48}{x_c^{14}},\; c_4 = -\frac{21}{x_c^{16}}.$$
- Reference temperature scales from `arXiv:2201.10183`: $T_{\mathrm{on}} = 0.2$, $T_{\mathrm{mct}} = 0.115$, $T_g = 0.068$.
- Smooth overlap observable (Eq. (9) of `arXiv:2201.10183`):
  $$\widehat{Q}_{\mathbf{x}}^{(R)}[\mathbf{r};\mathbf{r}_0^N] = \frac{\sum_{i,j=1}^N w(|\mathbf{r}_i-\mathbf{r}_{j,0}|/a)\,\phi(|\mathbf{r}_i-\mathbf{x}|/R)}{\sum_{i=1}^N \phi(|\mathbf{r}_i-\mathbf{x}|/R)},$$
  with $w(x) = e^{-x^4 \ln 2}$, $a = 0.22$ (truncated at $0.62$, where $w<10^{-18}$), and $\phi(s)$ the $C^1$ smoothed step on $[1, 1+b]$ with $b=0.07$ ($\kappa_3 = 4b e^{-b^4}/(1-e^{-b^4})$, $\kappa_2 = -b\kappa_3$). Note that $\widehat{Q}$ depends only on positions, so diameter swap MC moves leave $\widehat{Q}$ strictly unchanged.
- **Thermostat & sampling protocol:** Canonical NVT uses exact BAOAB Langevin dynamics ($\mathrm{d}t = 0.005$, $\gamma = 2.0$; replacing GTB's Nosé–Hoover thermostat $\tau_{\mathrm{th}}=0.5$). Equilibration melts at $T_{\mathrm{melt}}=\max(0.4, T)$, anneals across 25 linear stages to $T$, then executes `eq_rounds` rounds of $50$ BAOAB steps plus $10N$ swap MC attempts (matching GTB's $n_{\mathrm{MD}}=50, n_{\mathrm{swap}}=10$). Swap MC explicitly excludes the $i\text{–}j$ pair from $\Delta E$ since $\sigma_{ij}$ is symmetric under $\sigma_i \leftrightarrow \sigma_j$ ([`rfot_ups.cpp`](file://rfot_ups.cpp#L282-L303)), preserving exact detailed balance.
- **Parallel tempering (`cavity_pt`, `bulk_pt`):** For each independent reference configuration $m=0\dots M-1$ (1 cavity center per independent configuration), half the $\varepsilon$-replicas start from the reference and half from a $T=0.8$ melt cooled to $T$. Each round performs $30$ (cavity) or $35$ (bulk) BAOAB steps, $6N$ swap MC attempts, and nearest-neighbor $\varepsilon$-PT swaps. Biased potential is $H_\varepsilon = H_{\mathrm{pot}} - V_{\mathrm{eff}} \varepsilon \widehat{Q}$, with $V_{\mathrm{eff}} = \pi R^2 \rho$ (cavity) or $N$ (bulk).
- **Inherent-structure disk exchange (`is_swap`):** Following `arXiv:0904.1522` §Methods, pairs of independently equilibrated ISs $(\alpha,\beta)$ (quenched with FIRE to $\max_i|\mathbf{F}_i|\le 10^{-10}$) are cut along a disk of radius $R$ centered so $N_{\mathrm{in}}(\alpha) = N_{\mathrm{in}}(\beta)$ (best of up to 400 random centers), swapped in both orientations ($\alpha\beta$ and $\beta\alpha$), pre-relaxed with 800 $T=0$ single-particle MC moves within $|r-R|<2.0$ (step $0.12$), and quenched with FIRE to $\max_i|\mathbf{F}_i| \le 10^{-10}$.

### 1.2 Verification & Self-Tests

[`rfot_ups.cpp`](file://rfot_ups.cpp) `selftest` passes all checks:
- $\langle \sigma \rangle = 1.000191708$ ($\sigma_{\min}=0.7253, \sigma_{\max}=1.6053$ in sample), $v/v'/v''$ continuity at $x_c$: $\le 6.7\times 10^{-16}$.
- Pair force finite-difference (FD) relative error: $\max = 3.24\times 10^{-9}$; cavity bias force FD (including $b=0.07$ boundary shell, `shell_hits=2`): $\max = 6.89\times 10^{-9}$.
- NVE energy drift: $8.71\times 10^{-5}$; NVT kinetic temperature: $T_{\mathrm{meas}} = 0.1484$ (target $0.15$); global hexatic order $|\Psi_6| = 0.0826$.
- Cell-list vs brute-force energy difference: $0$; FIRE quench $\max|\mathbf{F}| = 9.79\times 10^{-11}$; self-swap $\Delta E_{\mathrm{IS}}^{\alpha\alpha} = 0$; $E_\alpha = E_\alpha^{\mathrm{int}} + E_\alpha^{\mathrm{ext}} + E_\alpha^{\mathrm{cross}}$ identity error: $1.07\times 10^{-14}$ / $3.55\times 10^{-15}$.
- Measured swap relaxation times ($N=576$, 50 MD + $4N$ swaps/round): $\tau_\alpha^{\mathrm{swap}} = 19.0$ rds ($T=0.200$), $49.0$ rds ($T=0.135$), $\sim 170$ rds ($T=0.090$), $\sim 260$ rds ($T=0.070$), with $|\Psi_6| \le 0.038$. All production $N=576$ IS runs have $|\Psi_6| \le 0.043$ and $N=1024$ IS has $|\Psi_6| = 0.0250$; no crystallization occurs.

---

## 2. Quantitative Results

All numbers below are computed by [`analyze_all.py`](file://analyze_all.py) and [`analyze_rfot.py`](file://analyze_rfot.py) and saved in [`rfot_ups_data.json`](file://rfot_ups_data.json) (398 KB).

### 2.1 Periodic-Box Bulk $\varepsilon$-PT (`L=8, N=64, M=8`)

| $T$ | $\varepsilon^*_{\mathrm{pc}}$ | $\varepsilon^*_{\mathrm{pool}}$ | $\Delta Q_{\mathrm{asym}}$ ($Q_{\mathrm{lo}}\to Q_{\mathrm{hi}}$) | $\Delta Q_{\mathrm{br}}$ | $\Sigma_{\mathrm{raw}}=\varepsilon^*_{\mathrm{pc}}/T$ | $\Sigma_{\Delta Q}=\varepsilon^*_{\mathrm{pc}}\Delta Q_{\mathrm{asym}}/T$ | PT min acc | Mean RT | Split-half $\varepsilon^*_{\mathrm{pool}}$ | $|\Psi_6|_{\max}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.200 | $0.1900\pm 0.0151$ | $0.1936\pm 0.0224$ | 0.453 (0.244→0.697) | 0.149 | 0.950 | 0.430 | 0.365 | 3.9 | [0.1684, 0.2202] | 0.276 |
| 0.165 | $0.1474\pm 0.0068$ | $0.1458\pm 0.0056$ | 0.506 (0.301→0.807) | 0.172 | 0.893 | 0.452 | 0.257 | 2.1 | [0.1485, 0.1417] | 0.181 |
| 0.115 | $0.0790\pm 0.0074$ | $0.0975\pm 0.0090$ | 0.562 (0.311→0.873) | 0.193 | 0.687 | 0.386 | 0.125 | 0.6 | [0.1006, 0.0942] | 0.169 |
| 0.070 | $0.0209\pm 0.0016$ | $0.0215\pm 0.0018$ | 0.724 (0.166→0.890) | 0.262 | 0.299 | 0.217 | 0.415 | 0.25 | [0.0219, 0.0216] | 0.208 |

*Note:* $|\Psi_6| \sim 0.17\text{–}0.28$ reflects finite-size $1/\sqrt{64} \approx 0.125$ isotropic fluctuations at $L=8$; no $L=10$ check was performed. At $T=0.115$ (`rt=0.6`, $\varepsilon_{\min}=0.050$) and $T=0.070$ (`rt=0.25`, $\varepsilon_{\min}=0.000$), $Q(\varepsilon)$ still has a steep low-$\varepsilon$ crossover-wing slope (`slope_lo = 4.60` and `6.42`, with $Q(0.000)=0.166$ vs $Q(0.008)=0.218$ at $T=0.070$), so $\Delta Q_{\mathrm{asym}}$ slightly underestimates the full low-to-high plateau jump.

### 2.2 Unconstrained-Cavity $\varepsilon$-PT (`N=576, L=24`)

| $T$ | $R$ | $M$ | $\varepsilon^*_{\mathrm{pc}}$ | $\varepsilon^*_{\mathrm{pool}}$ | $\Delta Q_{\mathrm{asym}}$ ($Q_{\mathrm{lo}}\to Q_{\mathrm{hi}}$) | $\Delta Q_{\mathrm{br}}$ | $R_{\mathrm{eff}}^{\tanh}$ | $w_{\tanh}$ | $R_{\mathrm{eff}}^{\mathrm{int}}$ | $\overline{\Delta q}_{\mathrm{far}}$ | PT min | RT | Split-half |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.200 | 2 | 6 | $0.2912\pm 0.0196$ | $0.2681\pm 0.0114$ | 0.538 (0.338→0.875) | 0.256 | 2.140 | 0.362 | 2.327 | 0.0065 | 0.569 | 8.7 | [0.2714, 0.2698] |
| 0.200 | 4 | 6 | $0.2250\pm 0.0347$ | $0.2879\pm 0.0070$ | 0.588 (0.269→0.857) | 0.148 | 4.120 | 0.728 | 4.222 | 0.0033 | 0.287 | 1.5 | [0.2747, 0.3039] |
| 0.115 | 2 | 4 | $0.1176\pm 0.0250$ | $0.1144\pm 0.0234$ | 0.575 (0.350→0.925) | 0.288 | 2.513 | 0.889 | 3.295 | 0.0333 | 0.391 | 8.0 | [0.1192, 0.1109] |
| 0.115 | 4 | 4 | $0.1069\pm 0.0188$ | $0.0720\pm 0.0460$ | 0.635 (0.237→0.872) | 0.178 | 4.113 | 1.671 | 4.508 | 0.0292 | 0.217 | **0.0** | [0.0741, 0.0716] |
| 0.070 | 2 | 4 | $0.0658\pm 0.0211$ | $0.0656\pm 0.0200$ | 0.670 (0.282→0.952) | 0.348 | 1.939 | 2.246 | 3.272 | 0.0682 | 0.124 | 4.25 | [0.0643, 0.0670] |
| 0.070 | 4 | 4 | $0.0264\pm 0.0017$ | $0.0252\pm 0.0035$ | 0.636 (0.247→0.883) | 0.237 | 5.125 | 2.639 | 5.812 | **0.1257** | 0.404 | **0.0** | [0.0257, 0.0252] |

Per-configuration $\varepsilon^*_m$ arrays (exact GTB Eq. (12) definition $\langle\varepsilon^*_{\mathbf{x}}\rangle$):
- `T=0.200, R=2` ($\varepsilon\in[0.180,0.860]$): `[0.2599, 0.3143, 0.3092, 0.2650, 0.2344, 0.3670]`
- `T=0.200, R=4` ($\varepsilon\in[0.120,0.640]$): `[0.1460, 0.1200*, 0.3124, 0.3046, 0.1850, 0.2812]` (`*` hit lower grid boundary)
- `T=0.115, R=2` ($\varepsilon\in[0.060,0.540]$): `[0.0780, 0.1764, 0.1428, 0.0744]`
- `T=0.115, R=4` ($\varepsilon\in[0.040,0.300]$): `[0.0634, 0.1381, 0.1381, 0.0881]`
- `T=0.070, R=2` ($\varepsilon\in[0.020,0.340]$): `[0.1256, 0.0408, 0.0320, 0.0648]`
- `T=0.070, R=4` ($\varepsilon\in[0.005,0.120]$): `[0.0257, 0.0312, 0.0243, 0.0240]`

All radial profiles in [`radial_profiles.png`](file://figures/radial_profiles.png) come from coexistence-window replicas (`src = mid_coex`) and show $|\Psi_6|_{\max} \le 0.102$ ($0.066\text{–}0.078$ except one $0.1015$ at `T=0.115, R=2`). Low-$\varepsilon$ crossover-wing slopes $\mathrm{d}Q/\mathrm{d}\varepsilon|_{\varepsilon_{\min}}$ remain nonzero (`1.47` at `T=0.200, R=2`; `2.97` at `T=0.115, R=2`; `4.03` at `T=0.115, R=4`; `5.08` at `T=0.070, R=2`; `6.70` at `T=0.070, R=4`, e.g., $Q(0.005)=0.247$ vs $Q(0.015)=0.314$), meaning $\Delta Q_{\mathrm{asym}}$ slightly underestimates the true $\varepsilon = 0 \to \infty$ jump (cf. `bulk_L8 T=0.070` $Q(0)=0.166$). Note the striking contrast in `radial_profiles.png`: at $T=0.200$ the overlap excess decays sharply to zero by $r\approx R+1.2$, whereas at $T=0.070$ it broadens to $w_{\tanh}=2.25$ ($R=2$) and $2.64$ ($R=4$), reflecting a combination of equilibrium halo broadening as $\xi_{\mathrm{ps}}\to 4$ (`arXiv:2201.10183` §IV.1) and `rt=0` `s0`- vs melt-replica memory (`T=0.070, R=4`: `rt=[0,0,0,0]`, $q_{\mathrm{hi,far}}-q_{\mathrm{lo,far}}=0.3422-0.2165=0.1257$; `T=0.070, R=2`: `rt=[2,6,9,0]`, $\overline{\Delta q}_{\mathrm{far}}=0.0682$; `T=0.115, R=4`: `rt=[0,0,0,0]`, $\overline{\Delta q}_{\mathrm{far}}=0.0292$).

### 2.3 Unified Decomposition Across All Estimators

Using GTB Eq. (12) for $d=2,\rho=1,\theta=1$ ($\Upsilon_{\mathrm{GTB}} = 2[\varepsilon^*_{\mathrm{pc}}(2)-\varepsilon^*_{\mathrm{pc}}(4)]$), $\Delta Q_{\mathrm{asym}}$-corrected $\Upsilon_{\mathrm{GTB}}^{\Delta Q} = 2[\varepsilon^*_{\mathrm{pc}}(2)\Delta Q_2-\varepsilon^*_{\mathrm{pc}}(4)\Delta Q_4]$, single-radius bulk-subtracted $\Upsilon_{\mathrm{app}}(R) = \tfrac{R}{2}[\varepsilon^*_{\mathrm{pc}}(R)-\varepsilon^*_{\mathrm{bulk}}]$, halo-subtracted $\Upsilon_{\mathrm{geom}}^{\Delta Q}(R) = [R^2\varepsilon^*_{\mathrm{pc}}\Delta Q_R - R_{\mathrm{eff}}^2 \varepsilon^*_{\mathrm{bulk}}\Delta Q_{\mathrm{bulk}}]/(2 R_{\mathrm{eff}})$ (balancing field work over the biased area $\pi R^2$ against bulk entropy over the entire high-overlap core+halo area $\pi R_{\mathrm{eff}}^2$ and interface cost over $2\pi R_{\mathrm{eff}}$), and IS/harmonic tensions:

| Estimator | $T=0.200$ | $T=0.115$ | $T=0.070$ | Change ($0.200\to 0.070$) |
|---|---:|---:|---:|---:|
| $\Upsilon_{\mathrm{GTB}}$ raw Eq. (12) | $0.1323\pm 0.0797$ | $0.0213\pm 0.0626$ | $0.0789\pm 0.0423$ | **$0.60\times$ ($-40.4\%$)** |
| $\Upsilon_{\mathrm{GTB}}/T$ raw | $0.662$ | $0.185$ | $1.128$ | **$1.70\times$ ($+70.4\%$)** |
| $\Upsilon_{\mathrm{GTB}}$ (pooled MBAR) | $-0.0396\pm 0.0267$ | $0.0848\pm 0.1033$ | $0.0808\pm 0.0405$ | sign flip at $0.200$ (see Caveats) |
| $\Upsilon_{\mathrm{GTB}}^{\Delta Q}$ ($\Delta Q_{\mathrm{asym}}$-corr.) | $0.0485\pm 0.0459$ | $-0.0007\pm 0.0374$ | $0.0547\pm 0.0283$ | **$1.13\times$ ($+12.9\%$)** |
| $\Upsilon_{\mathrm{GTB}}^{\Delta Q}/T$ | $0.242$ | $-0.006$ | $0.782$ | **$3.22\times$ ($+222.5\%$)** |
| $\Upsilon_{\mathrm{GTB}}^{\Delta Q_{\mathrm{br}}}$ | $0.0824$ | $0.0297$ | $0.0333$ | $0.40\times$ ($-59.6\%$) |
| $\Upsilon_{\mathrm{app}}(R=2)$ | $0.1012\pm 0.0247$ | $0.0386\pm 0.0261$ | $0.0449\pm 0.0211$ | $0.44\times$ ($-55.7\%$) |
| $\Upsilon_{\mathrm{app}}(R=4)$ | $0.0701\pm 0.0757$ | $0.0558\pm 0.0403$ | $0.0108\pm 0.0047$ | $0.15\times$ ($-84.5\%$) |
| $\Upsilon_{\mathrm{geom}}^{\Delta Q}(R=2)$, $R_{\mathrm{eff}}^{\mathrm{int}}$ / $R_{\mathrm{eff}}^{\tanh}$ | $0.0345$ / $0.0543$ | $-0.0322$ / $-0.0020$ | $0.0022$ / $0.0308$ | strongly halo-reduced |
| $\Upsilon_{\mathrm{geom}}^{\Delta Q}(R=4)$, $R_{\mathrm{eff}}^{\mathrm{int}}$ / $R_{\mathrm{eff}}^{\tanh}$ | $0.0691$ / $0.0796$ | $0.0204$ / $0.0408$ | $-0.0210$ / $-0.0127$ | halo exceeds raw excess at $0.070$ |
| $\Sigma_{\mathrm{GTB}}=(2\varepsilon^*_4-\varepsilon^*_2)/T$ | $0.794$ | $0.837$ | **$-0.187$** | noisy at $M=4$ |
| $E_s^{\mathrm{Cam}}/(2\pi R)$ ($R=8$) | $0.2307$ | $0.3377$ | $0.4078$ | **$1.77\times$ ($+76.8\%$)** |
| $\overline{E}_{\mathrm{cross}}/(2\pi R)$ ($R=8$) | $0.1441$ | $0.1268$ | $0.1127$ | **$0.78\times$ ($-21.8\%$)** |
| $\Delta E_{\mathrm{IS}}/(2\pi R)$ ($R=8$, $n=120$) | $0.0866\pm 0.0026$ | $0.2109\pm 0.0025$ | $0.2951\pm 0.0026$ | **$3.41\times$ ($+240.8\%$)** |
| $Y_\infty^{\mathrm{IS}}$ ($\Delta E_{\mathrm{IS}}=2\pi Y_\infty R-c$) | $0.0943\pm 0.0032$ | $0.2294\pm 0.0030$ | $0.3265\pm 0.0031$ | **$3.46\times$ ($+246.3\%$)** |
| $\Delta E_{\mathrm{IS}}/(2\pi R)$ ($R=8$, $n=12$ Hess. sub.) | $0.0957$ | $0.2153$ | $0.3121$ | **$3.26\times$ ($+226.0\%$)** |
| $\Delta F_{\mathrm{vib}}/(2\pi R)$ ($R=8$, $n=12$) | $+0.0414$ | $+0.0339$ | $+0.0256$ | $0.62\times$ ($-38.0\%$) |
| $\Upsilon_{\mathrm{harm}}(R=8)$ ($n=12$) | $0.1371$ | $0.2492$ | $0.3378$ | **$2.46\times$ ($+146.4\%$)** |

Finite-$T$ potential-energy differences $\Delta U = \langle H_{\mathrm{pot}}\rangle_{\mathrm{hi}} - \langle H_{\mathrm{pot}}\rangle_{\mathrm{lo}}$ yield $\Upsilon_U = (\Delta U - \pi R^2 \Delta u_{\mathrm{bulk}})/(2\pi R)$ of $+0.005$ ($T=0.200$), $-0.016/-0.002$ ($T=0.115$), and $-0.047/-0.011$ ($T=0.070$), because total-box potential-energy fluctuations ($\sqrt{C_V T^2} \sim \sqrt{N}T \sim 1.7$) overwhelm single-cavity excess energies at $N=576$.

![Unified mismatch tension and ratio to T](figures/ups_vs_T.png)
![Cavity radial overlap profiles](figures/radial_profiles.png)

### 2.4 Inherent-Structure Scaling, Cross-Bond Decomposition, and $N=1024$ Check

Full $N=576$ `is_swap` ($n_{\mathrm{parents}}=30, n=120$ pairs/$R$, $\max|\mathbf{F}|\le 1.00\times 10^{-10}$, $|\Psi_6|\in[0.037,0.043]$):

| $T$ | $\langle E_{\mathrm{par}}\rangle$ | $\Delta E_{\mathrm{IS}}/(2\pi R)$ at $R=2,3,4,5,6,8$ | $\overline{E}_{\mathrm{cross}}/(2\pi R)$ ($R=8$) | $\theta$ ($R=2\text{–}8$) | $\theta$ ($R=4\text{–}8$) | $Y_\infty^{\mathrm{IS}}$ | $c$ | $\sigma_{\Delta r}(R=2/4/8)$ |
|---:|---:|---|---:|---:|---:|---:|---:|---:|
| 0.200 | 120.37 | 0.0578, 0.0675, 0.0767, 0.0721, 0.0819, 0.0866 | 0.1441 | $1.265\pm 0.049$ | $1.236\pm 0.079$ | $0.0943\pm 0.0032$ | $0.486\pm 0.087$ | 1.065 / 2.120 / 1.407 |
| 0.165 | 116.28 | 0.0965, 0.1026, 0.1085, 0.1157, 0.1219, 0.1253 | 0.1402 | $1.201\pm 0.031$ | $1.198\pm 0.049$ | $0.1345\pm 0.0032$ | $0.546\pm 0.084$ | 0.987 / 2.086 / 1.362 |
| 0.135 | 110.71 | 0.1346, 0.1430, 0.1470, 0.1586, 0.1657, 0.1697 | 0.1332 | $1.177\pm 0.021$ | $1.181\pm 0.037$ | $0.1805\pm 0.0030$ | $0.645\pm 0.077$ | 1.008 / 1.903 / 1.418 |
| 0.115 | 105.64 | 0.1535, 0.1732, 0.1821, 0.1937, 0.2058, 0.2109 | 0.1268 | $1.221\pm 0.017$ | $1.201\pm 0.028$ | $0.2294\pm 0.0030$ | $1.022\pm 0.077$ | 0.954 / 1.942 / 1.274 |
| 0.090 | 99.13 | 0.1827, 0.2077, 0.2201, 0.2330, 0.2442, 0.2523 | 0.1185 | $1.217\pm 0.014$ | $1.187\pm 0.025$ | $0.2746\pm 0.0031$ | $1.223\pm 0.078$ | 0.934 / 1.886 / 1.244 |
| 0.070 | 93.12 | 0.1986, 0.2222, 0.2515, 0.2650, 0.2820, 0.2951 | 0.1127 | $1.281\pm 0.013$ | $1.230\pm 0.021$ | $0.3265\pm 0.0031$ | $1.786\pm 0.078$ | 0.950 / 1.833 / 1.204 |

- **Area-fraction mismatch control (`|dphi| < 0.02` & $\Delta\phi^2$ intercept):** At every $(T,R)$ the screened subset ($n=57\text{–}112$ of $120$) and the $\Delta\phi^2\to 0$ regression intercept agree with the full sample within $<1.5\sigma$ (e.g., $T=0.070, R=8$: all $14.833\pm 0.128$, screened $14.863\pm 0.142$ [$n=100$], intercept $14.758$).
- **2D curvature analog of `arXiv:0904.1522` Eq. (1) ($\Delta E_{\mathrm{IS}} = 2\pi Y_\infty R - \delta R^{0.5}$):** Gives slightly higher $Y_\infty$ ($0.1141 \to 0.3995$, $3.50\times$), with $\delta$ growing from $0.507$ to $1.857$. Raw $E_s^{\mathrm{Cam}}$ power-law fits give $\theta_{\mathrm{Cam}} = 1.094\text{–}1.186$.
- **`+1` size check (`N=1024, L=32, T=0.070`, $n_{\mathrm{parents}}=14, n=48$/$R$, $|\Psi_6|=0.0250$, $\max|\mathbf{F}|\le 1.00\times 10^{-10}$):**
  - $R=2$: $0.1973\pm 0.0071$ (`Cam` $0.3063$, `Ec` $0.1090$)
  - $R=4$: $0.2485\pm 0.0057$ (`Cam` $0.3594$, `Ec` $0.1109$)
  - $R=6$: $0.2758\pm 0.0040$ (`Cam` $0.3872$, `Ec` $0.1114$)
  - $R=8$: $0.3017\pm 0.0036$ (`Cam` $0.4134$, `Ec` $0.1117$)
  - $R=10$: $0.2998\pm 0.0031$ (`Cam` $0.4118$, `Ec` $0.1120$)
  The effective exponent rolls over monotonically toward $1$ ($\theta=1.235\pm 0.017$ on $R=2\text{–}10$, $1.195\pm 0.023$ on $R\ge 4$, $1.152\pm 0.034$ on $R\ge 6$), and the linear-plus-offset fit yields $Y_\infty = 0.3281\pm 0.0035, c = 1.736\pm 0.115$ (matching $N=576$: $Y_\infty = 0.3265\pm 0.0031, c = 1.786\pm 0.078$).

### 2.5 Exact $1152\times 1152$ Hessian Vibrational Free Energy (`N=576, n=12/R`)

Computing $\Delta F_{\mathrm{vib}} = \tfrac{T}{2}\cdot\tfrac{1}{2}\big(\ln\det'\mathcal{H}_{\alpha\beta} + \ln\det'\mathcal{H}_{\beta\alpha} - \ln\det'\mathcal{H}_\alpha - \ln\det'\mathcal{H}_\beta\big)$ (excluding the 2 translational zero modes) gave **0 negative modes** across all $6\times 6\times 12\times 4 = 1728$ Hessians:

| $T$ | $R=2$: $(\Delta E_{\mathrm{IS}}, \Delta F_{\mathrm{vib}}, \Delta S_{\mathrm{vib}})$ | $R=4$: $(\Delta E_{\mathrm{IS}}, \Delta F_{\mathrm{vib}}, \Delta S_{\mathrm{vib}})$ | $R=8$: $(\Delta E_{\mathrm{IS}}, \Delta F_{\mathrm{vib}}, \Delta S_{\mathrm{vib}})$ | $\Upsilon_{\mathrm{harm}}(R=8)$ |
|---:|---:|---:|---:|---:|
| 0.200 | $(1.034, +0.741\pm 0.089, -3.70)$ | $(1.788, +1.157\pm 0.155, -5.79)$ | $(4.812, +2.080\pm 0.181, -10.40)$ | 0.1371 |
| 0.165 | $(1.048, +0.637\pm 0.114, -3.86)$ | $(2.392, +1.047\pm 0.198, -6.35)$ | $(5.641, +1.210\pm 0.287, -7.33)$ | 0.1363 |
| 0.135 | $(1.930, +0.508\pm 0.110, -3.76)$ | $(3.429, +0.937\pm 0.106, -6.94)$ | $(8.112, +1.952\pm 0.137, -14.46)$ | 0.2002 |
| 0.115 | $(1.894, +0.267\pm 0.100, -2.32)$ | $(4.614, +0.734\pm 0.065, -6.38)$ | $(10.824, +1.703\pm 0.159, -14.80)$ | 0.2492 |
| 0.090 | $(2.377, +0.343\pm 0.053, -3.81)$ | $(5.923, +0.685\pm 0.075, -7.61)$ | $(12.687, +1.187\pm 0.099, -13.18)$ | 0.2760 |
| 0.070 | $(2.591, +0.180\pm 0.023, -2.58)$ | $(6.094, +0.550\pm 0.064, -7.86)$ | $(15.689, +1.289\pm 0.068, -18.41)$ | 0.3378 |

*(Full `R=3, 5, 6` entries are in [`rfot_ups_data.json`](file://rfot_ups_data.json).)* Note that $|\Delta S_{\mathrm{vib}}|$ increases from $10.4$ to $18.4$ at $R=8$ (more frustrated stiffer contacts at low-$T$ deep-glass mismatches), yet $T|\Delta S_{\mathrm{vib}}|$ declines from $2.08$ to $1.29$, shifting $\Upsilon_{\mathrm{harm}}(T)$ upward more at high $T$ than at low $T$ without altering its strongly negative slope $\mathrm{d}\Upsilon/\mathrm{d}T < 0$.

![IS scaling with R and E_cross / dF_vib breakdown](figures/is_scaling.png)

---

## 3. Literature Context & Resolution of the Discrepancy

- **Guiselin, Tarjus & Berthier (2022, J. Chem. Phys. 156, 194503, `arXiv:2201.10183`):** Formulated the cavity overlap crossover field $\epsilon^*(R,T) = T\Sigma(T) + d\Upsilon(T)/(\rho R^{d-\theta})$ (Eq. (7)) and two-radius estimator Eq. (12), observing $\Upsilon(T)$ falling $\sim 40\%$ on cooling while $\Upsilon/T$ grows (§IV.2, Fig. 3(b)), and explicitly noting that geometry of rearranging regions or curvature effects neglected in Eq. (7) could cause Eq. (12) to overestimate $\Upsilon$ at high $T$. Our data directly validate and decompose that remark: finite $\Delta Q_{\mathrm{asym}}$ alone flips the $-40.4\%$ drop to $+12.9\%$, while cavity halo broadening absorbs a substantial fraction of the remaining single-radius excess.
- **Cammarota et al. (2009, `arXiv:0904.1522`):** Defined IS sphere-swap energy $E_s^{\alpha\beta} = E_{\alpha\beta} - E_\beta^{\mathrm{int}} - E_\alpha^{\mathrm{ext}}$ (Eqs. (8)–(9)) and finite-size scaling $E_s = Y_\infty R^\theta - \delta R^\omega$ (Eq. (1)) with $\theta=2, \omega=1.5(2)$ in 3D soft spheres, finding $E_s$ growing strongly on cooling. Our cross-bond identity shows that in 2D soft spheres Eq. (8) includes a repulsive cross-bond baseline $\overline{E}_{\mathrm{cross}}/(2\pi R) = 0.144 \to 0.113$ that actually *dilutes* the true excess $\Delta E_{\mathrm{IS}}$ growth ($1.77\times$ vs $3.41\times$), while confirming the negative finite-$R$ curvature correction ($-c$ or $-\delta R^{0.5}$).
- **Ozawa et al. (2019, `arXiv:1905.08179`):** Noted the RFOT proposals $\theta = d-1$ and $\theta = d/2$ (both equal $1$ in $d=2$) and $\theta \le d-1$, motivating our independent $R=2\text{–}10$ verification that $\Delta E_{\mathrm{IS}}/(2\pi R)$ plateaus at $R=8\text{–}10$.
- **Pica Ciamarra (2026, APL Perspective, `arXiv:2610.36071`):** Restates $\xi_{\mathrm{PTS}}(T) \sim [\Upsilon(T)/(T s_c(T))]^{1/(d-\theta)}$ (Eq. (3)) and notes that the temperature dependence of $\Upsilon(T)/T$ relative to $s_c(T)$ controls $\xi_{\mathrm{PTS}}$ growth. Across all our estimators—raw cavity ($1.70\times$), $\Delta Q$-corrected cavity ($3.22\times$), IS energy ($9.7\times$ in $\Delta E_{\mathrm{IS}}/(2\pi RT)$), and harmonic free energy ($7.0\times$ in $\Upsilon_{\mathrm{harm}}/T$)—**$\Upsilon \propto T$ is consistently violated in the same direction ($\Upsilon/T$ grows on cooling)**, though by very different factors depending on whether the interface is unconstrained/diffuse or sharply clamped between distinct amorphous minima.

---

## 4. Weakest Steps & Explicit Caveats

1. **Modest cavity sample counts ($M=4\text{–}6$) and wide two-radius error bars:** Taking $2[\varepsilon^*(2)-\varepsilon^*(4)]$ amplifies jackknife/per-config SE to $\pm 0.04\text{–}0.08$ (comparable to the signal itself). At $T=0.200$, `per_cfg` ($0.2250\pm 0.0347$, giving $\Upsilon_{\mathrm{GTB}}=+0.1323$) and `pooled` ($0.2879\pm 0.0070$, giving $-0.0396$) diverge strongly because 1 of 6 configurations (`0.1200`) hit the lower $\varepsilon=0.12$ boundary; at $T=0.070$, $\Sigma_{\mathrm{GTB}}=-0.187$ is unphysically negative due to one `R=2` outlier (`0.1256`). Larger $M$ (and multi-center averaging per configuration) is needed to tighten the cavity branch.
2. **Incomplete PT diffusion at $R=4$ low $T$:** `cav_N576_T0.115_R4` and `cav_N576_T0.07_R4` both achieved `round_trips = 0.0` (despite PT min acceptance $0.217$ and $0.404$, indicating slow basin diffusion across the coexistence barrier), and `T=0.07_R4` retains $\overline{\Delta q}_{\mathrm{far}} = 0.1257$ at $r\in[6.5,8.0]$. That residual tail inflates $R_{\mathrm{eff}}^{\mathrm{int}}=5.812$, causing $\Upsilon_{\mathrm{geom}}^{\Delta Q}(R=4)$ to turn negative ($-0.0210$ with $R_{\mathrm{eff}}^{\mathrm{int}}$, $-0.0127$ with $R_{\mathrm{eff}}^{\tanh}$).
3. **Missing intermediate/larger cavity runs:** No $R=3$ or $N=1024$ cavity PT was executed, and `bulk_L8` ($N=64$, $|\Psi_6|=0.17\text{–}0.28$) lacks an $L=10$ finite-size check.
4. **Harmonic vs full anharmonic/basin-merging free energy:** $\Upsilon_{\mathrm{harm}}$ is a sharp-cut, non-equilibrium-clamped mismatch free energy between typical parent ISs (not minimized over target states $\beta$ as in `arXiv:0904.1522` Eq. (12)); it omits anharmonicity, intra-basin hopping, and the entropic gain from choosing among exponentially many target states or wetting an unconstrained exterior. Therefore the remaining gap between $\Upsilon_{\mathrm{harm}}(T=0.070) = 0.338$ and $\Upsilon_{\mathrm{GTB}}^{\Delta Q}(T=0.070) = 0.055$ plausibly reflects wetting/relaxation of the unconstrained exterior plus finite-temperature anharmonic softening—not quantified here beyond the harmonic term.
5. **Single dimension ($d=2$):** Results pertain strictly to the 2D swap soft-sphere model of `arXiv:2201.10183` (no 3D runs).

---

## 5. Exact Reproduction Commands

```bash
# 1. Compile and run self-tests
mkdir -p ./.tmp/rfot-ups/prod
g++ -O3 -std=c++17 -fopenmp -march=native submission/PC-003901/rfot_ups.cpp -o ./.tmp/rfot-ups/rfot_ups
./.tmp/rfot-ups/rfot_ups selftest

# 2. Periodic-box bulk epsilon-PT (L=8, N=64, M=8)
BIN=./.tmp/rfot-ups/rfot_ups; OUT=./.tmp/rfot-ups/prod
$BIN bulk_pt 64 8.0 0.200 0 0.08,0.10,0.12,0.14,0.16,0.18,0.20,0.22,0.24,0.28 8 100 120 400 35 2 10200 $OUT/bulk_L8_T0.20.jsonl
$BIN bulk_pt 64 8.0 0.165 0 0.09,0.11,0.13,0.15,0.17,0.19,0.21,0.23,0.25,0.27 8 130 140 420 35 2 10165 $OUT/bulk_L8_T0.165.jsonl
$BIN bulk_pt 64 8.0 0.115 0 0.05,0.08,0.10,0.11,0.12,0.13,0.14,0.15,0.16,0.175,0.19,0.21 8 260 220 550 35 2 10115 $OUT/bulk_L8_T0.115.jsonl
$BIN bulk_pt 64 8.0 0.070 0 0.0,0.008,0.014,0.019,0.024,0.029,0.034,0.04,0.046,0.052,0.06,0.07,0.082,0.095 8 550 450 650 35 3 10070 $OUT/bulk_L8_T0.07.jsonl

# 3. Unconstrained-cavity epsilon-PT (N=576, L=24)
$BIN cavity_pt 576 24.0 0.200 2 0.18,0.25,0.31,0.37,0.43,0.49,0.56,0.64,0.74,0.86 6 90 100 320 30 2 20202 $OUT/cav_N576_T0.20_R2.jsonl
$BIN cavity_pt 576 24.0 0.200 4 0.12,0.17,0.22,0.26,0.30,0.35,0.40,0.46,0.54,0.64 6 90 100 320 30 2 20204 $OUT/cav_N576_T0.20_R4.jsonl
$BIN cavity_pt 576 24.0 0.115 2 0.06,0.11,0.16,0.20,0.24,0.28,0.33,0.39,0.46,0.54 4 180 180 350 30 2 21152 $OUT/cav_N576_T0.115_R2.jsonl
$BIN cavity_pt 576 24.0 0.115 4 0.04,0.07,0.095,0.115,0.135,0.155,0.18,0.21,0.25,0.30 4 180 180 350 30 2 21154 $OUT/cav_N576_T0.115_R4.jsonl
$BIN cavity_pt 576 24.0 0.070 2 0.02,0.05,0.075,0.10,0.125,0.15,0.18,0.22,0.27,0.34 4 400 450 450 30 3 20072 $OUT/cav_N576_T0.07_R2.jsonl
$BIN cavity_pt 576 24.0 0.070 4 0.005,0.015,0.023,0.030,0.037,0.044,0.052,0.062,0.075,0.095,0.12 4 400 450 450 30 3 20074 $OUT/cav_N576_T0.07_R4.jsonl

# 4. IS disk exchange + Hessian dumps (N=576 and +1 size N=1024)
# (eq_rounds tuned above measured tau_alpha^swap(T); exact N=1024 seed=40070, N=576 seeds=30000+1000*T)
for T in 0.20 0.165 0.135 0.115 0.09 0.07; do
  SEED=$(python3 -c "print(30000 + int(round(1000 * float('$T'))))")
  $BIN is_swap 576 24.0 $T 2,3,4,5,6,8 30 120 500 $SEED $OUT/is_N576_T${T}.jsonl 12
done
$BIN is_swap 1024 32.0 0.07 2,4,6,8,10 14 48 500 40070 $OUT/is_N1024_T0.07.jsonl 0

# 5. Exact 2N x 2N Hessian analysis + master decomposition & figures
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -c '
import json, sys; sys.path.insert(0, "submission/PC-003901"); import analyze_rfot as ar
Ts = ["0.20", "0.165", "0.135", "0.115", "0.09", "0.07"]
out = {t: ar.analyze_hess_file(f"./.tmp/rfot-ups/prod/is_N576_T{t}.jsonl.hess.jsonl") for t in Ts}
json.dump(out, open("./.tmp/rfot-ups/prod/hess_all.json", "w"), indent=2)
'
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=./.tmp/rfot-ups python3 submission/PC-003901/analyze_all.py
```

*(Note: [`run_production.py`](file://run_production.py) contains higher-$M$ reference schedules (`M=10..12`); the production dataset analyzed above used the exact fast CLI invocations listed above.)*

## Files

- [`solution.md`](file://solution.md) — this report
- [`rfot_ups.cpp`](file://rfot_ups.cpp) — standalone C++17/OpenMP engine (`selftest`, `tau_swap`, `cavity_pt`, `bulk_pt`, `is_swap`)
- [`analyze_rfot.py`](file://analyze_rfot.py) — MBAR/WHAM, radial profile fits, IS decomposition, exact $2N\times 2N$ Hessian log-determinant
- [`analyze_all.py`](file://analyze_all.py) — master temperature decomposition, JSON export, and figure generator
- [`run_production.py`](file://run_production.py) — higher-$M$ driver template
- [`rfot_ups_data.json`](file://rfot_ups_data.json) — compact processed dataset (398 KB)
- `figures/`: [`ups_vs_T.png`](file://figures/ups_vs_T.png), [`radial_profiles.png`](file://figures/radial_profiles.png), [`is_scaling.png`](file://figures/is_scaling.png)
