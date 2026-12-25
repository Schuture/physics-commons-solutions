# Critical Exponents and Universality of the 2D BKT-to-First-Order Tricritical Point (PC-002567)

## Executive Summary and Verdict

**Verdict: `partial`.** Using exact overlapping-window replica-exchange umbrella sampling with Wolff cluster updates and exact WHAM/MBAR stitching (`mc_umbrella.cpp`, `analyze_umbrella_ext.py`; 94 analyzed runs up to $L=96$, jackknife errors, half-run consistency checks, and overlap diagnostics) together with exact $\mathbb{Z}_p$- and $U(1)$-symmetric Gilt-TNR2D with charge- and translation-parity-resolved transfer-matrix spectra (`sym_gilt.py`, `sym_scan.py`; up to $\chi=40, \text{gilt\_eps}=3\times 10^{-5}$), we obtain four concrete, reproducible findings while leaving the asymptotic $(L,\chi)\to\infty$ tricritical exponents $(\Delta_h^t, \Delta_g^t)$ and CFT central charge $c$ honestly open:

1. **Refinement of $(T_t, \mu_t)$ for $p=8, h=0$ (and correction of `arXiv:2609.13110`):** The point $T=0.455$ (within the reported $T_t = 0.4545 \pm 0.003$, $\mu_t = -1.1137 \pm 0.005$ of `arXiv:2609.13110v1`) lies on the **weakly first-order side**, NOT at criticality: weighted linear fits to $\Delta F(L) = a + 2\beta\sigma L$ over $L=16\text{–}96$ give $2\beta\sigma = +0.0257 \pm 0.0054$ ($+4.8\sigma$, $\chi^2/\mathrm{dof}=1.24$), with $U_{\Delta\rho} = 0.633\text{–}0.641$ (approaching the first-order limit $2/3$), $\chi_\rho^{\max} \sim L^{1.80 \pm 0.02}$ ($L\ge 32$: $1.84 \pm 0.04$), $\beta\Upsilon_{\mathrm{hi}} = 1.123\text{–}1.310$ (well above the upper BKT jump $2/\pi \approx 0.6366$), and $\mathbb{Z}_8$ Gilt-TNR $\Delta_2^{(q=0,+)}$ plunging monotonically ($0.2105\to 0.1175$ at $\chi=40$, $c$ spiking to $2.261$ at $L=64$). Our refined bracket is **$T_t(p=8) = 0.460 \pm 0.004$, $\mu_t(p=8) = -1.103 \pm 0.008$** ($T=0.460$: zero barrier slope $2\beta\sigma = -0.0001 \pm 0.0037$; $T=0.465$: $-5.0\sigma$ vanishing barrier $2\beta\sigma = -0.0212 \pm 0.0042$; $T \ge 0.470$: saturated $\chi_\rho^{\max}$ and $\Delta F \to 0$).
2. **Sector identification and pre-asymptotic scaling dimensions at $p=8$:** Exact $\mathbb{Z}_8$ charge/parity resolution confirms that the $\Delta_2 \approx 0.21\text{–}0.24$ mode sits strictly in the **singlet even-parity ($q=0, P=+1$) density/energy sector** (not $q=\pm 2$ nematic) and flows irrelevant inside the QLRO phase while $q=\pm 1, \pm 2, \pm 3$ obey exact Gaussian $n^2$ scaling. At $T=0.460$ ($\chi=28\to 40$, $L=2\text{–}32$), effective values are $\Delta_g^{\mathrm{eff}} = 0.209\text{–}0.223$, $\Delta_h^{\mathrm{eff}} = 0.091\text{–}0.128$ (MC helicity bound $1/(4\pi\beta\Upsilon_{\mathrm{hi}}) = 0.0831$ at $L=96$; $\chi_m \sim L^{1.73}$), and $c^{\mathrm{eff}} = 1.43\text{–}1.68$ (sharply spiking to $1.923$ at $L=64$ before dropping to $0.496$ at $L=128$ at $\chi=40$). Because raising $\chi=28\to 40$ shifts $\Delta_g^{(q=0,+)}$ slightly *down* and sharpens the $c$ spike (unlike our Blume-Capel tricritical control at $\chi=36$, which stays flat at $c=0.695\to 0.686$, $\Delta_t=0.199\to 0.195$, $\Delta_h=0.0751\to 0.0738$, $\Delta_g=1.209\to 1.215$), current sizes ($L\le 96, \chi\le 40$) do **not** establish whether the $L,\chi\to\infty$ limit is a distinct tricritical CFT or a large-$\xi$ crossover / weakly first-order endpoint flowing to $c=1, \Delta_h^t=1/8$.
3. **Analytical and benchmark refutation of `arXiv:2609.13110`'s FSS hypothesis:** From $f_s(t,g,h;L) = L^{-d}\mathcal{F}(t L^{y_t}, g L^{y_g}, h L^{y_h})$ with $g = \mu - \mu_t + a(T-T_t)$ and $t = T-T_t + b(\mu-\mu_t)$, $\chi_\rho = -\partial^2 f/\partial\mu^2|_T$ scales as $b^2 L^{2y_t - d}\mathcal{F}_{tt} + 2b L^{y_t+y_g-d}\mathcal{F}_{tg} + L^{2y_g-d}\mathcal{F}_{gg}$. Setting $\Delta_t=0$ ($y_t=d$) yields $b^2 L^d\mathcal{F}_{tt} + 2b L^{y_g}\mathcal{F}_{tg} + L^{2y_g-d}\mathcal{F}_{gg}$; dropping the bulk term ($b^2 L^d$) while keeping $2b L^{y_g}$ is inconsistent unless $\mathcal{F}_{tt}(0,v)\equiv 0$ with $\mathcal{F}_{tg}(0,v)\not\equiv 0$ (unjustified). For $b=0$ (pure-$g$), $\chi_\rho^{\max}\sim L^{d-2\Delta_g^t}$, predicting $1.52$ (not $1.76$) for $\Delta_g^t=0.24$, and $1.58$ for $\Delta_g^{\mathrm{eff}}=0.21$ — **closely matching** the measured $L$-scaling at $T_t(p)$ ($\alpha = 1.60\pm 0.03$ for $p=8$, $1.56\pm 0.05$ for XY, $1.60\pm 0.09$ for $p=7$, $1.50\pm 0.08$ for $p=6$). As an exact control, our Blume-Capel ($p=2$) tricritical MC at $(0.60858, -1.5440)$ gives $\alpha = 1.568 \pm 0.023$ and flat $\Delta F$ ($2\beta\sigma = +0.0008\pm 0.0059$), confirming $2y_t - d = 8/5 = 1.600$ (NOT $y_g = 0.800$).
4. **Universality across $p > 4$ and continuous-angle XY ($p=0$):**
   - **$p=12$ and XY ($p=0$)** match each other within $1\sigma$ in MC (`T=0.460, L=48`: $\mu_{\mathrm{eq}}=-1.10170$ vs $-1.10172$, $\Delta F=2.49\pm 0.23$ vs $2.67\pm 0.32$, $\beta\Upsilon_{\mathrm{hi}}=0.988$ vs $0.991$) and to 7 digits in $\mathbb{Z}_{12}$ vs $U(1)$ Gilt-TNR ($\chi=24, T=0.460$: $\mu_c=-1.1016494$ in both; free energy differs by exact $-T\ln 12$). Between $p=8$ and XY, there is only a small shift ($\Delta\mu\approx -0.0018$, $\Delta T_t \approx +0.001\text{–}0.002$), with identical flat-barrier scaling at $T=0.460$.
   - **$p=7, 6, 5$** show a **systematic upward shift of $T_t(p)$** governed by the competition with the lower BKT locking threshold $\beta\Upsilon(T_1) = p^2/(8\pi)$: $p=7$ has $T_t \approx 0.470(4)$ ($\mu_{\mathrm{eq}}=-1.0904$, $\alpha=1.60\pm 0.09$, flat $\Delta F\approx 2.1$, $\beta\Upsilon_{\mathrm{hi}}=1.03 < 1.950$, QLRO); $p=6$ is deeply first-order in $\mathbb{Z}_6$-locked LRO at $T=0.455\text{–}0.465$ ($\Delta F=10\text{–}20$, $U_\phi=0.500$, $\beta\Upsilon_{\mathrm{hi}}=1.80\text{–}1.88 > 1.432$), entering QLRO only near its shifted upper endpoint **$T_t(p=6) \approx 0.505(4)$, $\mu_t \approx -1.044(8)$** ($\alpha=1.50\pm 0.08$, flat $\Delta F\approx 1.9$, $\beta\Upsilon_{\mathrm{hi}}=1.18\text{–}1.21 < 1.432$); **$p=5$** at $T=0.460$ is shifted by $\Delta\mu \approx -0.128$ to $\mu_c=-1.2297$ ($\mathbb{Z}_5$ Gilt-TNR $\chi_{\mathrm{inv}}=6.00=p+1$, $U_\phi=0.500$, pure $\mathbb{Z}_5$ LRO–SRO first-order coexistence, NO QLRO).

---

## 1. Model, Conventions, and Literature Context

On the $L\times L$ periodic square lattice ($d=2, J=1$), with annealed occupancies $\eta_i \in \{0,1\}$ and angles $\theta_i = 2\pi k_i / p$ ($k_i = 0,\ldots,p-1$ summed over at every site including vacancies; phantom-spin convention):
$$H = -J \sum_{\langle i,j\rangle} \eta_i \eta_j \cos(\theta_i - \theta_j) - \mu \sum_i \eta_i - h \sum_i \eta_i \cos\theta_i.$$
The phantom-spin and no-phantom conventions are related exactly by $Z_{\mathrm{phantom}}(T, \mu) = p^{L^2} Z_{\mathrm{no\text{-}phantom}}(T, \mu - T\ln p)$ (verified numerically to `5.42e-16` on the $2\times 2$ torus in `verify_pc002567.py`). For $p=2$, $\cos(\theta_i-\theta_j) \in \{\pm 1\}$ reduces identically to the 2D spin-1 Blume-Capel model with $s_i = \eta_i \cos\theta_i \in \{-1,0,1\}$ and $D = -\mu + T\ln 2$ (`rel_err = 4.71e-15`). For $p=0$, $\theta_i \in [0, 2\pi)$ is integrated uniformly with measure $d\theta_i/(2\pi)$ (continuous-angle diluted XY model).

**Prior work opened directly:**
- `arXiv:2609.13110v1` (Rogé, Holdsworth, Poncet, 11 Sep 2026; full `main.tex` and PDFs opened): posed the problem for $p=8$, estimating $T_t = 0.4545 \pm 0.003, \mu_t = -1.1137 \pm 0.005$ from the disappearance of the $\chi_{\mathrm{inv}}$ peak (and $T_t \approx 0.457, \mu_t \approx -1.114$ from $\chi_\rho$ divergence), quoting $\Delta_h^t = 0.075(10)$ and $\Delta_g^t = 0.24(1)$ from NNR-TNR plateaus and fitting $\chi_\rho^{\max}(L) \sim L^{1.76}$. Direct inspection of `tricritical_diag_T_0_457_vs175.pdf` confirms minor typographical discrepancies in Fig. 9: caption writes $L=2^{N_{\mathrm{iter}}}$ while the plotted diamonds lie at $L=(\sqrt{2})^{N_{\mathrm{iter}}}$ ($4\text{–}90.5$); the legend reads `0.65 * L^{-1.76}` (missing sign inversion); captions omit minus signs on $\mu = -1.1085, -1.1185, -1.1130$; and the red diamonds at $L=64, 90.5$ bend *above* the $0.65 L^{1.76}$ curve (`~1150, ~2050` vs `1790`), consistent with our first-order finding at $T=0.455$.
- `arXiv:0809.4770` (Nienhuis, Guo, Blöte, 2008; abstract opened): exact Coulomb-gas results for the 2D tricritical $O(n)$ model apply only for $n \le 3/2$ (not $n=2$).
- `arXiv:2401.02720` (Moueddene, Fytas, Holovatch, Kenna, Berche, 2024; abstract opened): partition-function-zero analysis of the 2D Blume-Capel critical and tricritical points.
- Web/arXiv searches found no later 2026 paper superseding `arXiv:2609.13110` on PC-002567. (Older bibliographic references mentioned in `2609.13110`, such as Cardy–Scalapino 1979, Berker–Nelson 1979, Vanderzande 1988, and Dillon–Chiesa–Scalettar 2010, were not opened in full and are not quoted here.)

---

## 2. Numerical Methods and Validation

### 2.1 Overlapping-Window Replica-Exchange Umbrella Sampling + Exact WHAM (`mc_umbrella.cpp`, `analyze_umbrella_ext.py`)
Single-chain grand-canonical MC suffers exponential tunneling suppression across the coexistence barrier, and 1D Wang-Landau/MUCA failed (`RT=0`) at $L\ge 48$. We therefore simulate $W$ overlapping canonical density windows $[\mathrm{lo}_w, \mathrm{hi}_w]$ ($\sim 40\%$ overlap) spanning $[r_{\min} N, r_{\max} N]$ ($N=L^2$), each with a fixed post-warmup linear tilt $\mu_{\mathrm{eff},w}$, local Metropolis occupancy/angle updates, 2 Wolff cluster reflections per sweep, and adjacent-window Metropolis replica exchanges. Exact self-consistent WHAM (`tol=1e-10`–`1e-11`) reconstructs $\ln Z(N)$ with **no barrier penalty** and **no reweighting extrapolation error**. All error bars come from 10-block jackknife; we enforce quality gates `ov_min >= 500` (minimum adjacent-window overlap count), interior-gap check `ig`, tail probability check, and 1st-half vs 2nd-half consistency `h1/h2_dF`.

Measured observables: $\chi_\rho^{\max} = \max_\mu \beta N \mathrm{Var}(\rho)$, equal-height barrier $\Delta F = \frac{1}{2}(\ln P(\rho_{\mathrm{lo}})/P(\rho_{\min}) + \ln P(\rho_{\mathrm{hi}})/P(\rho_{\min}))$ (checked against equal-weight `dF_ew` and Gaussian smoothing $\sigma/N \in \{0.004, 0.008, 0.012\}$), $\Delta\rho = \rho_{\mathrm{hi}} - \rho_{\mathrm{lo}}$, Binder cumulant $U_{\Delta\rho} = 1 - \langle(\rho-\bar\rho)^4\rangle / (3\langle(\rho-\bar\rho)^2\rangle^2)$ at $\mu^*$ (first-order $\to 2/3$, Gaussian $\to 0$), magnetic susceptibility $\chi_m(\mu_{\mathrm{eq}})$, helicity modulus $\beta\Upsilon_{\mathrm{hi}}$ in the high-density phase (giving $\Delta_h^{\mathrm{eff}} = 1/(4\pi\beta\Upsilon_{\mathrm{hi}})$), and $p$-fold orientational Binder cumulant $U_\phi = 1 - \langle\cos^4(p\phi)\rangle / (2\langle\cos^2(p\phi)\rangle^2)$ ($0.250$ for uniform QLRO, $0.500$ for $\mathbb{Z}_p$-locked LRO).

### 2.2 Exact $\mathbb{Z}_p$- and $U(1)$-Symmetric Gilt-TNR2D (`sym_gilt.py`, `sym_scan.py`)
Self-contained pure NumPy/SciPy Gilt-TNR2D exploiting exact $\mathbb{Z}_p$ ($p>0$) and Bessel-Fourier $U(1)$ ($p=0$, cutoff $n_{\max}$) block symmetry. Each iteration coarse-grains $L \to 2L$ (area $4^k$). CFT data are extracted from the $L_x=1, L_y=2$ row transfer matrix $T_2$ resolved by **total charge $Q$** and **1-site translation parity $P=\pm 1$** (even/odd conformal spin), yielding $c = (12/\pi)(\ln\lambda_0 - 2\ln\alpha)$, $\Delta = -(1/\pi)\ln(|\lambda|/\lambda_0)$, and Gu–Wen gauge invariant $\chi_{\mathrm{inv}} = (\mathrm{Tr}\,M)^2 / \mathrm{Tr}\,M^2$.

### 2.3 Validation Suite (`verify_pc002567.py`, ALL CHECKS PASSED)
- Exact $2\times 2$ periodic torus $Z$ (brute force vs `sym_gilt` tensors): $p=2$ `rel_err = 8.35e-16`; $p=5$ `rel_err = 2.98e-15`; Blume-Capel equivalence $Z_{\mathrm{BC}} = Z_{p=2}/16$ `rel_err = 2.36e-15` / `4.71e-15`; $p=8$ phantom-spin shift `rel_err = 5.42e-16`; exact $U(1)$ XY ($n_{\max}=10$) vs $p=32/32^4$ `rel_err = 7.79e-16`.
- Synthetic 2-window bimodal WHAM recovery (`2e6` samples/window): `wham_err = 9.86e-12`, `max|rec-true| = 0.0342`, `|dF_err| = 0.0097`.
- **Blume-Capel ($p=2$) tricritical control** ($T_t=0.60858, D_t=1.96582$, exact $c=7/10, \Delta_h=3/40, \Delta_t=1/5, \Delta_g=6/5$):
  - $\mathbb{Z}_2$ Gilt-TNR ($\chi=36, \epsilon=2\times 10^{-5}$, $L=8\to 128$): $c = 0.700\to 0.695\to 0.693\to 0.690\to 0.686$; $q_0^+ = [0, 0.1997\to 0.1947, 1.2018\to 1.2099]$; $q_1^+ = [0.0751\to 0.0738]$.
  - MC umbrella (`u_bc_L16..48`, `ov_min = 3667..4145`): $\Delta F = 2.24\to 1.89\to 2.04\to 2.39\pm 0.19$ (`2βσ = +0.0008±0.0059`), $U_{\Delta\rho} = 0.562\text{–}0.579$, $\chi_\rho^{\max} \sim L^{1.568\pm 0.023}$ (matching exact $2y_t - d = 8/5 = 1.600$, NOT $y_g = 0.800$).
- **Clean $p=8$ BKT control** ($T=0.893, \mu=20.0$, $\chi=28\to 40$): $c = 0.961\to 0.972$ ($\to 1$), $q_0^+ = 2.04\to 1.95$ ($\to 2$), $q_0^- = 1.03\to 1.03$ ($\to 1$), $q_1^+ = 0.111$, $q_2^+ = 0.446$, $q_3^+ = 1.023$ (exact Gaussian $1:4:9$ ratios).
- (Note: earlier buggy prototype runs using an older `mc_clock` binary and `RT=0` MUCA runs at $L=48$ were discarded and excluded from all tables and fits.)

---

## 3. Main Results for $p=8, h=0$

### 3.1 Exact WHAM Umbrella-Sampling Finite-Size Scaling ($L=16\text{–}96$)

| $T$ | $L$ | `ovM` | $\mu_{\mathrm{eq}}$ | $\chi_\rho^{\max}$ | $\Delta F_{\mathrm{eq}}$ (`h1/h2`) | $\Delta\rho$ | $U_{\Delta\rho}$ | $\chi_m(\mu_{\mathrm{eq}})$ | $\beta\Upsilon_{\mathrm{hi}}$ | $\Delta_h^{(\Upsilon)}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.445 | 16 | 2614 | -1.13662 | $70.9\pm 1.0$ | $4.38\pm 0.16$ (4.44/4.33) | 0.773 | 0.630 | 69.3 | 1.478 | 0.0538 |
| 0.445 | 24 | 3594 | -1.13488 | $155.7\pm 1.8$ | $4.81\pm 0.18$ (4.70/4.95) | 0.748 | 0.639 | 159.6 | 1.476 | 0.0539 |
| 0.445 | 32 | 2121 | -1.13252 | $272.7\pm 2.3$ | $5.89\pm 0.23$ (5.91/5.97) | 0.721 | 0.649 | 284.1 | 1.475 | 0.0540 |
| 0.445 | 48 | 2470 | -1.13193 | $599.5\pm 6.2$ | $7.30\pm 0.45$ (8.20/6.53) | 0.701 | 0.655 | 607.5 | 1.485 | 0.0536 |
| 0.445 | 64 | 2481 | -1.13152 | $1066.0\pm 6.5$ | $9.05\pm 0.27$ (9.05/9.48) | 0.691 | 0.661 | 1119.2 | 1.486 | 0.0536 |
| 0.455 | 16 | 3942 | -1.11857 | $59.1\pm 0.8$ | $3.12\pm 0.15$ (3.13/3.16) | 0.723 | 0.605 | 61.5 | 1.310 | 0.0607 |
| 0.455 | 24 | 3907 | -1.11498 | $121.8\pm 1.9$ | $3.36\pm 0.17$ (3.32/3.45) | 0.684 | 0.616 | 132.4 | 1.287 | 0.0619 |
| 0.455 | 32 | 3616 | -1.11394 | $201.1\pm 3.6$ | $3.45\pm 0.24$ (3.61/3.48) | 0.667 | 0.614 | 226.8 | 1.234 | 0.0645 |
| 0.455 | 48 | 2040 | -1.11356 | $421.6\pm 9.3$ | $4.21\pm 0.22$ (4.19/4.35) | 0.620 | 0.627 | 492.0 | 1.234 | 0.0645 |
| 0.455 | 64 | 1795 | -1.11311 | $739.4\pm 21.3$ | $4.87\pm 0.48$ (5.09/5.10) | 0.600 | 0.641 | 867.7 | 1.241 | 0.0641 |
| 0.455 | 96 | 1302 | -1.11250 | $1448.6\pm 79.7$ | $4.25\pm 0.60$ (4.19/4.55) | 0.580 | 0.633 | 1826.6 | 1.123 | 0.0708 |
| 0.460 | 24 | 4709 | -1.10492 | $103.2\pm 2.0$ | $2.71\pm 0.13$ (2.66/2.79) | 0.642 | 0.591 | 119.9 | 1.173 | 0.0679 |
| 0.460 | 32 | 4404 | -1.10484 | $172.0\pm 3.5$ | $2.88\pm 0.13$ (2.79/3.03) | 0.618 | 0.598 | 207.2 | 1.147 | 0.0694 |
| 0.460 | 48 | 2825 | -1.10347 | $325.0\pm 7.0$ | $3.17\pm 0.16$ (3.16/3.16) | 0.575 | 0.594 | 414.3 | 1.093 | 0.0728 |
| 0.460 | 64a | 1187 | -1.10317 | $473.3\pm 26.0$ | $2.30\pm 0.34$ (2.97/1.88) | 0.537 | 0.569 | 621.4 | 0.996 | 0.0799 |
| 0.460 | 64b | 6917 | -1.10302 | $493.2\pm 14.2$ | $2.48\pm 0.17$ (2.63/2.51) | 0.538 | 0.584 | 667.0 | 0.986 | 0.0807 |
| 0.460 | 96 | 1152 | -1.10296 | $981.4\pm 55.1$ | $3.19\pm 0.33$ (3.37/3.33) | 0.490 | 0.602 | 1377.5 | 0.958 | 0.0831 |
| 0.465 | 24 | 5330 | -1.09642 | $85.0\pm 1.6$ | $2.05\pm 0.12$ (2.18/1.95) | 0.597 | 0.562 | 104.4 | 1.069 | 0.0744 |
| 0.465 | 32 | 4570 | -1.09521 | $137.0\pm 4.4$ | $2.00\pm 0.17$ (2.11/1.94) | 0.580 | 0.564 | 176.0 | 0.997 | 0.0798 |
| 0.465 | 48 | 4662 | -1.09367 | $206.5\pm 11.7$ | $1.28\pm 0.15$ (1.18/1.55) | 0.511 | 0.502 | 300.5 | 0.841 | 0.0947 |
| 0.465 | 64a | 2465 | -1.09325 | $318.0\pm 29.3$ | $1.48\pm 0.47$ (1.05/2.15) | 0.439 | 0.519 | 503.5 | 0.835 | 0.0953 |
| 0.465 | 64b | 6122 | -1.09310 | $292.7\pm 13.5$ | $1.29\pm 0.18$ (1.10/1.60) | 0.439 | 0.501 | 473.5 | 0.803 | 0.0991 |
| 0.465 | 96 | 1581 | -1.09296 | $436.9\pm 63.3$ | $0.66\pm 0.49$ (0.52/1.04) | 0.332 | 0.426 | 806.0 | 0.713 | 0.1116 |
| 0.470 | 24–96 | $\ge 1434$ | -1.08265 (96) | $69\to 99\to 140\to 201\to 179$ | $1.44\to 1.35\to 0.62\to 0.90\to 0.17\pm 0.14$ | $\to 0.128$ | $\to 0.259$ | $\to 458.1$ | $\to 0.397$ | — |
| 0.475 | 24–64 | $\ge 1208$ | -1.07325 (64)* | $52\to 75\to 94\to 97.1\pm 8.2$ | $0.72\to 0.55\to 0.10\to 0.25\pm 0.15$ | $\to 0.154$ | — | — | $\to 0.366$ | — |
| 0.480 | 32–48 | $\ge 4389$ | -1.06349 (48)* | $55.2\to 65.8\pm 4.1$ | $0.25\to 0.00\pm 0.02$ | $\to 0.000$ | — | — | $\to 0.275$ | — |

(`*` denotes $\mu^*$; full 94-run JSON including `u_p8_470..480` is in `summary_results.json`. All $p=8$ bimodal runs have $U_{\phi,\mathrm{hi}} = 0.248\text{–}0.252$, confirming pure QLRO, not $\mathbb{Z}_8$-locked LRO.)

**Weighted least-squares fits (`ov_min >= 500`, `summary_results.json`):**

| $p$ | $T$ | $L$ set | $\alpha_{\mathrm{all}}$ (`chi_max` $\sim L^\alpha$, $\chi^2/\mathrm{dof}$) | $\alpha_{L\ge 32}$ | $\chi_m$ slope | $\Delta F(L) = a + (2\beta\sigma) L$ ($\chi^2/\mathrm{dof}$) |
|---:|---:|---|---:|---:|---:|---|
| 2 (BC) | 0.6086 | 16,24,32,48 | $1.568\pm 0.023$ (2.59) | — | 1.83 | $(2.17\pm 0.14) + (+0.0008\pm 0.0059) L$ (3.05) |
| 8 | 0.445 | 16,24,32,48,64 | $1.958\pm 0.009$ (0.48) | $1.968\pm 0.015$ | 1.99 | $(2.67\pm 0.20) + (+0.0984\pm 0.0062) L$ (0.82) |
| 8 | 0.455 | 16,24,32,48,64,96 | $1.799\pm 0.016$ (0.75) | $1.839\pm 0.038$ | 1.90 | $(2.75\pm 0.18) + (+0.0257\pm 0.0054) L$ (1.24) |
| 8 | 0.460 | 24,32,48,64a,64b,96 | $1.599\pm 0.026$ (1.57) | $1.542\pm 0.039$ | 1.73 | $(2.82\pm 0.17) + (-0.0001\pm 0.0037) L$ (3.32) |
| 8 | 0.465 | 24,32,48,64a,64b,96 | $1.274\pm 0.040$ (2.76) | $1.100\pm 0.069$ | 1.48 | $(2.54\pm 0.18) + (-0.0212\pm 0.0042) L$ (1.04) |
| 8 | 0.470 | 24,32,48,64,96 | $0.911\pm 0.059$ (4.74) | $0.703\pm 0.096$ | — | $(1.79\pm 0.14) + (-0.0175\pm 0.0025) L$ (1.85) |
| 8 | 0.475 | 24,32,48,64 | $0.731\pm 0.079$ (5.63) | $0.427\pm 0.123$ | — | $(1.00\pm 0.18) + (-0.0143\pm 0.0043) L$ (2.10) |
| 0 (XY) | 0.455 | 24,32,48 | $1.730\pm 0.041$ (0.00) | — | 1.91 | $(2.36\pm 0.29) + (+0.0274\pm 0.0096) L$ (0.02) |
| 0 (XY) | 0.460 | 24,32,48,64 | $1.556\pm 0.052$ (0.83) | $1.469\pm 0.091$ | 1.69 | $(2.40\pm 0.35) + (+0.0050\pm 0.0100) L$ (0.22) |
| 0 (XY) | 0.465 | 32,48,64 | $1.180\pm 0.098$ (0.04) | $1.180\pm 0.098$ | 1.49 | $(2.08\pm 0.34) + (-0.0161\pm 0.0085) L$ (0.54) |
| 7 | 0.470 | 24,32,48 | $1.595\pm 0.085$ (0.60) | — | 1.80 | $(2.10\pm 0.40) + (-0.0014\pm 0.0131) L$ (0.38) |
| 6 | 0.500 | 24,48 | $1.782\pm 0.069$ (0.00) | — | 2.16 | $(1.10\pm 0.37) + (+0.0612\pm 0.0127) L$ (0.00) |
| 6 | 0.505 | 24,32,48 | $1.495\pm 0.080$ (0.84) | — | 1.94 | $(1.99\pm 0.40) + (-0.0021\pm 0.0124) L$ (0.36) |
| 6 | 0.510 | 24,32,48,64 | $1.263\pm 0.064$ (3.03) | $1.083\pm 0.097$ | 1.81 | $(1.36\pm 0.24) + (-0.0036\pm 0.0068) L$ (1.23) |

**Caveat on $p=8, T=0.455$ and $T=0.460$:** At $T=0.455$, the $L=96$ barrier ($4.25\pm 0.60$) sits slightly below $L=64$ ($4.87\pm 0.48$, a $0.8\sigma$ dip), yet the 6-point fit gives $+4.8\sigma$ positive tension ($2\beta\sigma = +0.0257\pm 0.0054$, $\beta\sigma \approx 0.013$, consistent with a correlation length $\xi \sim (\beta\sigma)^{-1} \sim 80$), and `U_drho = 0.633–0.641`, `chi_max` slope $1.80\text{–}1.84$ (`48→64` local slope `1.95`), and `chi_m` slope `1.90` all point to a weak first-order transition. At $T=0.460$, the dip at $L=64$ is reproduced in two independent seeds (`2.30±0.34`, `2.48±0.17` vs `3.17±0.16` at $L=48$ and `3.19±0.33` at $L=96$, giving $\chi^2/\mathrm{dof}=3.32$ for a flat line). Because we do not reach $L\ge 128\text{–}256$, we cannot rigorously rule out that $T=0.460$ itself is extremely weakly first-order ($\beta\sigma \le 0.004$) or a true tricritical point with $\Delta F \to \mathrm{const}\approx 2.8$.

### 3.2 $\mathbb{Z}_8$-Symmetric Gilt-TNR2D Convergence ($\chi=28 \to 40$)

| Run | $\mu_c$ (vs MC $\mu_{\mathrm{eq}}$) | $L=2\to 64$ $c$ | $q_0^+$ (2nd state, $\Delta_g^{\mathrm{eff}}$) | $q_1^+$ (1st state, $\Delta_h^{\mathrm{eff}}$) |
|---|---:|---|---|---|
| `T=0.445`, $\chi=28$ | -1.131162 (-1.13152) | $1.58\to 1.31\to 1.17\to 1.02\to 0.90\to 1.06$ (2.38 at 128) | $0.191\to 0.159\to 0.126\to 0.092\to 0.056\to 0.039$ | $0.080\to 0.064\to 0.105$ |
| `T=0.455`, $\chi=28$ | -1.112356 (-1.11311) | $1.64\to 1.40\to 1.32\to 1.26\to 1.19\to 1.20$ (2.10 at 128) | $0.210\to 0.190\to 0.175\to 0.158\to 0.131\to 0.099$ | $0.087\to 0.109\to 0.149$ |
| `T=0.455`, $\chi=40$ | -1.113071 (-1.11311) | $1.65\to 1.45\to 1.35\to 1.29\to 1.36\to 2.26$ (0.49 at 128) | $0.211\to 0.192\to 0.176\to 0.148\to 0.118\to 0.392$ | $0.088\to 0.142\to 0.464$ |
| `T=0.460`, $\chi=28$ | -1.102708 (-1.10302) | $1.66\to 1.45\to 1.39\to 1.42\to 1.50\to 1.69$ (1.49 at 128) | $0.220\to 0.208\to 0.209\to 0.223\to 0.262\to 0.370$ | $0.090\to 0.154\to 0.238$ |
| `T=0.460`, $\chi=40$ | -1.103465 (-1.10302) | $1.67\to 1.49\to 1.43\to 1.47\to 1.68\to 1.92$ (0.50 at 128) | $0.220\to 0.210\to 0.209\to 0.211\to 0.243\to 0.492$ | $0.091\to 0.196\to 0.463$ |
| `T=0.465`, $\chi=28$ | -1.092750 (-1.09310) | $1.68\to 1.48\to 1.45\to 1.50\to 1.56\to 1.50$ (1.15 at 128) | $0.230\to 0.228\to 0.250\to 0.311\to 0.453\to 0.748$ | $0.093\to 0.180\to 0.272$ |
| `T=0.470`, $\chi=28$ | -1.082481 (-1.08265) | $1.70\to 1.51\to 1.49\to 1.51\to 1.47\to 1.36$ (1.13 at 128) | $0.241\to 0.250\to 0.297\to 0.411\to 0.657\to 1.033$ | $0.095\to 0.190\to 0.276$ |
| `T=0.480`, $\chi=28$ | -1.061072 (-1.06349) | $1.73\to 1.55\to 1.51\to 1.45\to 1.33\to 1.28$ (1.12 at 128) | $0.264\to 0.298\to 0.400\to 0.619\to 0.971\to 1.243$ | $0.100\to 0.197\to 0.273$ |

Key observations: (i) At $T=0.455$, raising $\chi=28\to 40$ ($\epsilon=6\times 10^{-5}\to 3\times 10^{-5}$) shifts $\mu_c$ directly onto the MC value (`-1.11307` vs `-1.11311`, diff `4e-5`) and drives $q_0^+$ *faster* toward $0$ ($0.148, 0.118$ vs $0.158, 0.131$), reinforcing that $T=0.455$ is first-order. (ii) At $T=0.460$, raising $\chi=28\to 40$ makes $q_0^+$ flatter near $0.21$ ($0.220\to 0.210\to 0.209\to 0.211\to 0.243$) and sharpens the $c$ spike ($1.69\to 1.92$ at $L=64$ before plunging to $0.50$ at $L=128$, where `classify_phase` pins the bisection). (iii) Notice the stark contrast with the true second/tricritical BC fixed point ($\chi=36$), where $c, q_0^+, q_1^+$ remain flat through $L=128$ with no $c$ spike. Thus $c\approx 1.45\text{–}1.50$ on $L=4\text{–}16$ may reflect finite-size/coexistence mixing or an emergent $c=3/2$ neighborhood; our $\chi\le 40$ data cannot distinguish these asymptotically.

---

## 4. Test of the Vanishing-Thermal-Dimension FSS Proposal

Let $f_s(t,g,h;L) = L^{-d}\mathcal{F}(t L^{y_t}, g L^{y_g}, h L^{y_h})$ near $(T_t, \mu_t)$ with $g = (\mu-\mu_t) + a(T-T_t)$ and $t = (T-T_t) + b(\mu-\mu_t)$. Differentiating twice in $\mu$ at fixed $T, h=0$:
$$\chi_\rho = -\left.\frac{\partial^2 f_s}{\partial\mu^2}\right|_T = b^2 L^{2y_t - d}\mathcal{F}_{tt} + 2b L^{y_t + y_g - d}\mathcal{F}_{tg} + L^{2y_g - d}\mathcal{F}_{gg}.$$
- **Blume-Capel check ($y_t=9/5, y_g=4/5, b\neq 0$):** exponents are $2y_t-d = 8/5 = 1.600$, $y_t+y_g-d = 0.600$, $2y_g-d = -0.400$ (vs $y_g = 0.800$). Our BC MC gives $\alpha = 1.568\pm 0.023$, matching $1.600$.
- **`arXiv:2609.13110` proposal ($\Delta_t = 0 \implies y_t = d = 2$):** the three terms are $b^2 L^2 \mathcal{F}_{tt} + 2b L^{y_g} \mathcal{F}_{tg} + L^{2y_g - 2}\mathcal{F}_{gg}$. Setting the amplitude of $b^2 L^2$ to zero while retaining $2b L^{y_g}$ is logically inconsistent unless $\mathcal{F}_{tt}(0,v)\equiv 0$ with $\mathcal{F}_{tg}(0,v)\not\equiv 0$. Setting $b=0$ eliminates the cross-term too, leaving pure-$g$ scaling $\chi_\rho^{\max} \sim L^{2-2\Delta_g^t}$.
- **Quantitative test:** Under pure-$g$ scaling, $\Delta_g^t = 0.24$ gives $1.52$ (not $1.76$, which would imply $\Delta_g^t = 0.12$). Intriguingly, our effective $\Delta_g^{\mathrm{eff}} = 0.209\text{–}0.211$ at $T=0.460$ gives $2 - 2\Delta_g^{\mathrm{eff}} = 1.58$, which matches the measured $p=8, T=0.460$ slope ($1.599\pm 0.026$, $L\ge 32$: $1.542\pm 0.039$), XY ($1.556\pm 0.052$), $p=7$ ($1.595\pm 0.085$), and $p=6$ ($1.495\pm 0.080$). Whether this agreement is genuine pure-$g$ tricritical scaling or a finite-size crossover from $L^2$ coexistence to finite BKT $\chi_\rho$ remains open.

---

## 5. Universality Across $p > 4$ and Continuous-Angle XY ($p=0$)

Because the lower BKT transition occurs when $\cos(p\theta)$ becomes relevant ($\Delta_p = p^2 \Delta_h = 2$, i.e. $\beta\Upsilon(T_1) = p^2/(8\pi)$), the proximity of $T_1(p)$ to the vacancy-driven first-order line controls the phase behavior across $p$:

| Model | $\beta\Upsilon(T_1) = p^2/(8\pi)$ | Upper endpoint $(T_t, \mu_t)$ | High-$\rho$ phase at $T_t$ (`bups_hi`, $U_\phi$) | Key comparison (`summary_results.json`) |
|---|---:|---|---|---|
| $p=5$ | 0.9947 | Not QLRO at $T=0.460$ ($\mu_c=-1.2297$) | $\mathbb{Z}_5$ LRO ($U_\phi=0.500$) | `Z_5` Gilt-TNR `chi_inv=6.00=p+1`, pure 1st-order LRO–SRO (MC `u_p5_*` shifted off `mu_ref`, `ovM=0`, barriers excluded) |
| $p=6$ | 1.4324 | $T_t \approx 0.505(4)$, $\mu_t \approx -1.044(8)$ | QLRO (`1.18–1.21 < 1.432`) | Deep 1st-order LRO at $0.455\text{–}0.465$ ($\Delta F=10\text{–}20, U_\phi=0.500$); flat $\Delta F\approx 1.9$, $\alpha=1.50\pm 0.08$ at $0.505$; BKT by $0.520\text{–}0.530$ |
| $p=7$ | 1.9496 | $T_t \approx 0.470(4)$, $\mu_t \approx -1.091(8)$ | QLRO (`1.03–1.09 < 1.950`) | 1st-order at $0.460$; flat $\Delta F\approx 2.1$, $\alpha=1.60\pm 0.09$ at $0.470$; BKT at $0.480$ |
| $p=8$ | 2.5465 | $T_t \approx 0.460(4)$, $\mu_t \approx -1.103(8)$ | QLRO (`0.96–1.09`, $U_\phi=0.250$) | Weak 1st-order at $0.455$ ($+4.8\sigma$); flat $\Delta F\approx 2.8$, $\alpha=1.60\pm 0.03$ at $0.460$; BKT by $0.465\text{–}0.470$ |
| $p=12$ | 5.7296 | $T_t \approx 0.459(4)$, $\mu_t \approx -1.102(8)$ | QLRO (`0.988`, $U_\phi=0.253$) | Matches XY within $1\sigma$ in MC (`L=48`) and to 7 digits in Gilt-TNR ($\mu_c=-1.1016494$) |
| XY ($p=0$) | $\infty$ | $T_t \approx 0.459(4)$, $\mu_t \approx -1.102(8)$ | QLRO (`0.960–0.991`) | Flat $\Delta F\approx 2.4\text{–}2.7$, $\alpha=1.56\pm 0.05$ at $0.460$ ($L=24\text{–}64$); `U(1)` Gilt-TNR $\chi=24$ matches $\mathbb{Z}_{12}$ identically |

Notice that $\mathbb{Z}_{12}$ and exact $U(1)$ XY ($\chi=24, n_{\max}=8, T=0.460$) yield identical flows: $L=2\to 32$, $c=[1.654, 1.436, 1.454, 1.666, 1.873]$, $q_0^+=[0.2205, 0.2070, 0.2108, 0.2477, 0.4927]$, $q_1^+=[0.0925, 0.0994, 0.1233, 0.1933, 0.4586]$, and $f(Z_{12}) - f(\mathrm{XY}) = -1.143056$ vs exact $-0.460\ln 12 = -1.143057$. Note also for $p=6$ at $T=0.455\text{–}0.465$, barriers are large ($\Delta F\sim 10\text{–}20$) so `ov_min` drops to $0\text{–}151$; those points serve only to establish LRO ($\mu_{\mathrm{eq}} \approx -1.161$ to $-1.138$, $U_\phi=0.500$) and are excluded from all fits.

---

## 6. Reproducibility and Remaining Open Questions

**Deliverables in `submission/PC-002567/`:**
- `mc_umbrella.cpp`: C++ overlapping-window replica-exchange umbrella sampling + Wolff MC ($p>0$ and $p=0$ XY).
- `analyze_umbrella_ext.py`: exact WHAM/MBAR + 10-block jackknife + Clausius-Clapeyron + Binder/helicity analysis.
- `sym_gilt.py`, `sym_scan.py`: exact $\mathbb{Z}_p$ and $U(1)$ Gilt-TNR2D engine and bisection driver.
- `build_summary.py`, `summary_results.json` (1.24 MB): complete 94-run table, weighted fits, and 13 Gilt-TNR bisection flows.
- `verify_pc002567.py`: fast (<15 s, 1 core) self-contained validation suite (`ALL PC-002567 VERIFICATION CHECKS PASSED.`).

**Reproduce commands (1 core for Python):**
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-002567/verify_pc002567.py
g++ -O3 -std=c++17 submission/PC-002567/mc_umbrella.cpp -o <path>
<path> 8 32 0.460 -1.1040 0.18 0.96 14 4000 12000 2 100 <path>
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-002567/analyze_umbrella_ext.py <path>
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-002567/sym_scan.py bisect clock 8 0.460 -1.1040 -1.1027 40 3e-5 7 10 <path>
```

**Still open (why verdict is `partial`):**
1. Asymptotic $(L,\chi)\to\infty$ values of $\Delta_h^t, \Delta_g^t$, and $c$ at the upper endpoint (requiring $L\ge 128\text{–}256$ MC and $\chi\ge 64\text{–}96$ symmetric Gilt-TNR / NNR-TNR cross-check to resolve whether $T_t(p=8)=0.460$ is a genuine tricritical CFT with $c\approx 1.45\text{–}1.50$ or flows asymptotically to $c=1, \Delta_h^t=1/8$ or a very weakly first-order endpoint).
2. Full phase-diagram location of the upper endpoint for $p=5$ at $T > 0.470$ (checking whether a tiny QLRO sliver exists before melting directly from $\mathbb{Z}_5$ LRO).
3. Direct rigorous proof or numerical test of whether $\mathcal{F}_{tt}(0,v)\equiv 0$ can occur in a BKT-to-first-order effective theory, and exact 2D $(N, E_{\mathrm{bond}})$ covariance scaling (including $\mathrm{Var}(E|N)$).
