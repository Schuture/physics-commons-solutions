# PC-004967: Generating Fragile-Liquid Stretched Relaxation and Strong Stokes–Einstein Breakdown in 2D Thermal Elasto-Plastic Models

**Verdict:** `partial` (positive construction for fragile-level stretched relaxation $\beta \approx 0.54\text{--}0.72$, stationary bounded stress variance, and substantial $D\tau_\alpha$ growth up to $4.4\text{--}5.2\times$ in on-site/total tracer rules and $2.14\times$ in mobile hopping over $2.1\text{--}11.1$ decades while retaining Eshelby elastic interactions; caveats remain on Arrhenius rather than super-Arrhenius $\tau_\alpha(T)$, milder wide-window fractional Stokes–Einstein exponents $\xi_{\rm SE}$ on the hopping tracer $D_{\rm hop}$, and the 2D geometric $\ln L$ prefactor in elastic displacements $D_{\rm el}$).

---

## 1. Executive Summary

In the quiescent 2D thermal elasto-plastic (TEP) model posed by Ozawa & Biroli (*Phys. Rev. Lett.* **130**, 138201, 2023; `arXiv:2209.08861v1`) and Tahaei *et al.* (*Phys. Rev. X* **13**, 031034, 2023; `arXiv:2305.00219v2`), uniform block parameters ($\sigma_Y = 1$, $K = 1$, $z_0 = 1$, $\alpha = 3/2$) produce nearly exponential persistence ($\beta \approx 0.87\text{--}0.93$) and modest Stokes–Einstein (SE) decoupling ($D\tau_\alpha$ grows $1.7\text{--}1.8\times$ in scalar and $1.14\text{--}1.26\times$ in tensor models across $9\text{--}10$ decades of $\tau_\alpha$). This matches the open question in Sec. XIII.4 of Pica Ciamarra, Dyre, Lerner, & Wyart (`arXiv:2603.05209v1`, 2026): *can physically motivated modifications retaining stress-mediated Eshelby interactions generate both fragile-like stretched relaxation and substantial $D\tau_\alpha$ decoupling?*

Across **207 production runs** (33 series, $L \in \{16, 32, 64, 128\}$, single-threaded exact continuous-time Gillespie/KMC in `tep_sim.cpp`) plus **292 screening runs** at $L=32$, we demonstrate within the tested 2D scalar and tensorial models:

1. **Two stationary mechanisms achieve fragile-level stretching ($\beta \approx 0.54\text{--}0.72$) and strong $D\tau_\alpha$ growth while retaining Eshelby interactions and bounded stress fluctuations ($\sigma_{\rm rms} \approx 0.48\text{--}0.96$):**
   - **Class A — Pure-Eshelby heavy-low-tail yield threshold** (`S2_wsig05_z1_esh`, $\sigma_Y \sim \mathrm{Weibull}(k=1, \text{scale}=0.5)$ with floor $0.05$, $z_0=1$, $K=1$, zero core barrier $E_0=0$): On the converged $L=64$ window $T=0.20\to 0.05$ ($2.12$ dec), $\beta = 0.542\to 0.713$, $\chi_4^* = 2.0\to 49.8$, fitted $D_{\rm hop}\tau_\alpha$ grows **$2.14\pm 0.20\times$** ($\xi = 0.846$, endpoint $\mathrm{MSD}/(4t)\tau_\alpha$: **$1.83\times$** as `slope_hop` drops $0.88\to 0.83$), $D_{\rm onsite}\tau_\alpha$ grows **$3.61\pm 0.41\times$** ($\xi = 0.746$, cf. 2D/3D R10 `0.75`/`0.752`), and $D_{\rm tot}\tau_\alpha$ grows **$2.22\pm 0.04\times$** ($\xi = 0.838$, endpoint $2.01\times$). The exact stress-conserving random-permutation control (`S2_wsig05_z1_mf`) slows down by only $0.85$ dec on the same $T$ window (`tau = 7.67 -> 54.0` vs Eshelby `11.5 -> 1504`) and gives only $1.20\pm 0.02\times$ in $D_{\rm hop}\tau_\alpha$ and $1.85\pm 0.03\times$ in $D_{\rm onsite}\tau_\alpha$, while the non-interacting control never equilibrates ($\mathbb{E}[e^{\sigma_Y^{3/2}/T}] = \infty$). At $L=64, T=0.032$ a finite-size avalanche burst compresses $\beta$ to $0.937\pm 0.027$; increasing to **$L=128, T=0.032$** restores smooth stretched relaxation (**$\beta = 0.562$, $\mathrm{RMSE} = 0.0105$, $\chi_4^* = 605$**).
   - **Class B — Hybrid core activation barrier + finite mechanical ceiling** (`S4_expE0c_esh`: $E_0 \sim \mathrm{Exp}(0.3), \sigma_{\rm mec}=2.0$; `S5_gE0c_esh`: $E_0 \sim |\mathcal{N}(0, 0.4^2)|, \sigma_{\rm mec}=2.5$; tensorial `S7_tens_gE0c`: $\sigma_{\rm mec}=2.0$): The finite ceiling $\sigma_{\rm mec}$ prevents the diffusive unbounded-stress aging instability uncovered in uncapped `hard_E0` variants (`AGING_gE0h` vs `CAP_gE0c`, Sec. 6). In `S4_expE0c_esh` ($L=64, T=0.25\to 0.055$, $7.30$ dec), $\beta$ stays flat in **$0.631\text{--}0.652$**, $\chi_4^*$ grows $0.4\to 26.6$, and Eshelby exceeds the exact permutation control `S4_expE0c_mf` on all three tracer rules: fitted $D_{\rm hop}\tau_\alpha = 1.93\pm 0.06\times$ (endpoint $1.68\times$; `LONG_S4_L32` diffusive $1.58\times$; MF $1.40\pm 0.05\times$), $D_{\rm onsite}\tau_\alpha = 4.47\pm 0.13\times$ (MF $3.37\pm 0.08\times$), $D_{\rm tot}\tau_\alpha = 5.22\pm 0.89\times$ (MF $4.09\pm 0.74\times$). **Any conserved stress redistribution combined with $\sigma_{\rm mec}$** (including `mf_shuffled`, which runs **`7.4×` faster** than Eshelby at $T=0.055$: $2.42\times 10^8$ vs $1.78\times 10^9$) restores ergodicity $5.5\times$ below the non-interacting Bouchaud trap transition $T_g^{\rm trap} = \bar E_0 = 0.30$, while spatial Eshelby correlations add the extra slowdown and `D_hop`/`D_onsite` enhancement. In `S5_gE0c_esh` ($11.1$ dec) and tensorial `S7_tens_gE0c` ($8.42$ dec), $\beta$ decreases monotonically with cooling (**$0.758\to 0.661$** and **$0.754\to 0.612$**), with $D_{\rm onsite}\tau_\alpha$ growing **$4.53\pm 0.12\times$** and **$4.42\pm 0.14\times$** (vs baseline $1.80\times$ scalar, $1.26\times$ tensor), while diffusive `D_hop*tau` growth is modest (`LONG_L32`: $1.11\times$ in `S5`, $1.09\times$ in `S7_tens_gE0c`).
2. **Negative and stability controls clarify what fails:** Soft bounded barrier disorder with $E(x\le 0)=0$ (`gauss_sigmay`, `lognorm_K`, bimodal $\sigma_Y$, bimodal $E_0$) re-enters toward $\beta \approx 0.77\text{--}0.89$ at low $T$ because Eshelby stress diffusion erases moderate barrier heterogeneity. Uncapped `hard_E0` models undergo non-stationary aging ($\sigma_{\rm rms}: 1.40 \to 2.09 \to 4.47$ over $20\text{k}\to 1.2\text{M}$ equilibration events at $L=32, T=0.08$), completely eliminated by $\sigma_{\rm mec}$ ($\sigma_{\rm rms}: 0.60\to 0.62\to 0.60$, $\tau_\alpha$ flat within $\pm 6\%$).
3. **Honest limitations:** All stationary models remain nearly Arrhenius ($\text{Ea\_ratio} \approx 0.80\text{--}1.01$, not super-Arrhenius fragile curvature). Over wide $7\text{--}11$ dec windows in `S4/S5/S7`, effective fractional SE exponents are $\xi_{\rm onsite} = 0.916\text{--}0.944$ and $\xi_{\rm hop} = 0.962\text{--}0.985$ (still $2.5\text{--}4\times$ larger $h$ than baseline in $D_{\rm onsite}$, but milder than the $0.75\text{--}0.84$ seen in $2\text{--}3.6$ dec MD windows). In 2D, $D_{\rm el}$ contains a geometric $\ln L$ factor from $\sum_{r\ne 0} r^{-2}$.

---

## 2. Models, Kernels, Controls, and Observables

All simulations run in `submission/PC-004967/tep_sim.cpp` (C++17, single-threaded, `-O3 -march=native`) on an $L\times L$ periodic square lattice ($N=L^2$).

### 2.1 Dynamics and Barrier Laws

Each block $i$ carries a stress state (scalar $\sigma_i$ with $\sum_i \sigma_i = 0$, or 2D traceless symmetric tensor $(\sigma_{xx,i}, \sigma_{xy,i})$ with $\sum_i \sigma_{\alpha\beta,i} = 0$, norm $|\sigma_i| = \sqrt{\sigma_{xx,i}^2 + \sigma_{xy,i}^2}$) and local parameters $(\sigma_{Y,i}, K_i, E_{0,i})$. Writing $x_i = \sigma_{Y,i} - |\sigma_i|$, the site rearranges thermally at Arrhenius rate $\Gamma_i = \exp[-E_i / T]$ (attempt rate $\tau_0^{-1} = 1$) with:
- **Soft-yield law (baseline, `S1, S2, S3, S6, S7_tens_unif`):** $E_i = K_i \max(x_i, 0)^\alpha$, $\alpha = 3/2$ (instantaneous barrier $0$ when $|\sigma_i| \ge \sigma_{Y,i}$).
- **Hybrid core-barrier + finite mechanical ceiling (`S4, S5, S7_tens_gE0c`):**
  $$E_i = \begin{cases} E_{0,i} + K_i (\sigma_{Y,i} - |\sigma_i|)^{3/2}, & |\sigma_i| < \sigma_{\rm mec}, \\ 0, & |\sigma_i| \ge \sigma_{\rm mec}. \end{cases}$$
  This combines a local cage/core barrier $E_{0,i}$ (analogous to the trap energies highlighted in `arXiv:2106.01759` and `arXiv:2603.05209v1` Sec. XIII.4) with a finite mechanical instability stress $\sigma_{\rm mec}$ representing local yield beyond which a block cannot remain trapped indefinitely. In `S4`, $E_{0,i} \sim \mathrm{Exp}(\bar E_0 = 0.3)$, $\sigma_Y=1, K=1, \sigma_{\rm mec}=2.0$; in `S5`, $E_{0,i} \sim |\mathcal{N}(0, 0.4^2)|$, $\sigma_{\rm mec}=2.5$; in `S7_tens_gE0c`, $E_{0,i} \sim |\mathcal{N}(0, 0.4^2)|$, $\sigma_{\rm mec}=2.0$.

Upon yielding at site $i$, its stress resets to $\sigma_i^{\rm new} = \mathrm{sgn}(\sigma_i)(\sigma_{Y,i} - z)$ (scalar) or along the dipole direction (tensor), with **uncapped** $z \sim \frac{1}{z_0} e^{-z/z_0}$, giving $\delta\sigma = (z + |\sigma_i| - \sigma_{Y,i})\,\mathrm{sgn}(\sigma_i)$. Note that because $z$ is uncapped, in `S2` ($z_0=1.0$, $\sigma_Y \sim \mathrm{Exp}(0.5)$ with floor $0.05$), $z > \sigma_{Y,i}$ flips the sign of $\sigma_i^{\rm new}$ on $\approx 64\%$ of yielding events (and small $z$ with $|\sigma_i| < \sigma_{Y,i}$ flips the sign of $\delta\sigma$); scale-matched `S3` ($z_0 = 0.5$) reduces this overshoot and confirms the same qualitative stretching and decoupling regime. All local parameters $(\sigma_{Y,i}, K_i, E_{0,i})$ are annealed (redrawn independently) upon rearrangement unless tagged `_q` (quenched).

### 2.2 Eshelby Kernels and Controls

- **Scalar kernel (`ob_sample`):** Following Ozawa & Biroli (`arXiv:2209.08861v1` App. A–B), the rotated quadrupole kernel $G^\psi(\mathbf{r}) \propto -\cos(4(\theta-\psi))/r^2$ is sampled on a shift-free $2L\times 2L$ grid at $(2y, 2x)$ with $n_{\rm ori} = 36$ discrete angles $\psi \in [0,\pi)$ and normalized so $G^\psi(0) = -1$ and $\sum_{\mathbf{r}} G^\psi(\mathbf{r}) = 0$.
- **Tensorial kernel (`--unnorm_tensor`):** Following Tahaei *et al.* (`arXiv:2305.00219v2` App. A.2), the 2D incompressible Eshelby projector in Fourier space uses continuum wavevectors $q_\alpha = 2\pi n_\alpha / L$ (strictly PSD; eigenvalues verified to be $[-1, 0]$ to $10^{-15}$), with $G_{xxxx}(0)=-0.4293$, $G_{xyxy}(0)=-0.5704$, $G_{xxxy}(0)=0$.
- **Coupling modes:**
  1. `eshelby`: full spatially structured Eshelby stress redistribution $\sigma_j \leftarrow \sigma_j + G^\psi(\mathbf{r}_j - \mathbf{r}_i)\,\delta\sigma$.
  2. `mf_shuffled`: applies the exact self-term $G^\psi(0)\delta\sigma$ (or $(G_{xxxx}(0), G_{xyxy}(0), G_{xxxy}(0))$ in tensor) at the yielding site $i$ and a uniform Fisher–Yates random spatial permutation of the exact off-site propagator entries $G^\psi(\mathbf{r}\ne 0)$ (paired $(G_{xxxx}, G_{xyxy}, G_{xxxy})$ in tensor) across all $j\ne i$. This preserves **exact stress conservation** ($\max |\bar\sigma| = 2.11\times 10^{-15}$, $\max\text{drift} = 3.38\times 10^{-15}$ across all 40 `mf_shuffled` runs) and the **exact heavy-tailed $r^{-2}$ kick-magnitude distribution**, while destroying spatial Eshelby correlations and dynamic facilitation. *(Note: an earlier Gaussian-kick draft of `mf_shuffled` failed to conserve stress by $-\delta\sigma$/event and was caught during independent verification; it was replaced in `tep_sim.cpp` and all 40 `L=64` `*_mf` runs in `prod_batch{1,2}.jsonl` were rerun.)*
  3. `none`: no stress transfer to neighbors ($\sigma_j$ unchanged for $j\ne i$; site $i$ simply redraws $z$ and disorder parameters).
- **Exact continuous-time Gillespie/KMC:** Rates are summed with active-site thresholding (`CUT = 60.0` relative to $\min_i (E_i/T)$, error $e^{-60} \approx 8.7\times 10^{-27}$), avoiding floating-point cancellation at $T$ down to $0.015$ ($\tau_\alpha \sim 10^{15}$).

### 2.3 Observables, Fit Windows, and Units

- **Persistence $P(t)$:** Fraction of blocks that have **not rearranged** in a time interval of length $t$, accumulated over $M_{\rm orig}$ uniformly spaced time origins (censoring-free continuous-time survival curve). $\tau_\alpha$ solves $P(\tau_\alpha) = e^{-1}$ by log-linear interpolation.
- **KWW stretching exponent $\beta$:** Fit $P(t) = \exp[-(t/\tau_\alpha)^\beta]$ primarily on $P \in [0.10, 0.90]$ (`beta_10_90`, nonlinear least squares minimizing unweighted RMSE `rmse_10_90`, also reporting `rmsll_10_90` and `maxerr_10_90`), cross-checked against $P\in [0.05, 0.95]$ (`beta_05_95`), $P\in [0.10, 0.80]$ (`beta_10_80`), and a free 2-parameter fit $\exp[-(t/\tau_{\rm free})^{\beta_{\rm free}}]$ (`beta_free`, `tau_free`).
- **Dynamic heterogeneity:** Peak $\chi_4^*$ of the uniform-origin variance $\chi_4(t) = N(\langle p(t)^2\rangle - \langle p(t)\rangle^2)$ and non-Gaussian peak $\alpha_2^*$.
- **Three tracer diffusion rules** (all using **$\mathrm{MSD}(t) = 4Dt$**, whereas Tahaei *et al.* `arXiv:2305.00219v2` define $\Delta^2(t)=Dt$, a factor-of-4 difference that cancels identically in all $D\tau_\alpha$ ratios):
  - **Rule 1a (`D_hop`):** One tracer per site; whenever site $i$ rearranges, each tracer currently at $i$ jumps randomly to one of its 4 nearest neighbors (identical to Tahaei *et al.* App. B.4).
  - **Rule 1b (`D_onsite`):** Stationary mean-rate proxy $D_{\rm onsite} = \frac{1}{4}\langle \Gamma \rangle = \frac{1}{4} R_{\rm tot}/N$ (exact $L$-independent limit of a non-interacting Poissonian hopping clock weighted by local activity, matching the trap-model diffusion diagnostic).
  - **Rule 2 (`D_el`, `D_tot`):** Includes the 2D incompressible Eshelby far-field displacement $\mathbf{u}^\psi(\mathbf{r}) = \frac{c_u \delta\sigma}{r}\sin(2(\theta-\psi))\hat{\mathbf{e}}_r$ ($c_u = 1/\pi$) summed over all rearrangements (`D_tot` adds local nearest-neighbor hop + $\mathbf{u}^\psi$). **Important 2D geometry note:** Because $\sum_{\mathbf{r}\ne 0} r^{-2} \sim 2\pi \ln L$, the single-event mean elastic variance per site `el_var_per_ds2` scales as $L^{-2}\ln L$, so `D_el` at event rate $\propto N=L^2$ carries a logarithmic finite-size factor $\propto \ln L$. Therefore `D_el` and `D_tot` ratios are compared strictly at fixed $L$.
- **SE breakdown metrics:** Fit $D\tau_\alpha \propto \tau_\alpha^{1-\xi}$ (fractional SE exponent $\xi$, so $D\propto \tau_\alpha^{-\xi}$; classic SE is $\xi=1$) and $D\tau_\alpha \propto T^{-h}$ (Tahaei scaling). Effective activation energy $E_a$ is fitted to $\ln\tau_\alpha = E_a/T + c$, with Arrhenius curvature diagnostic `Ea_ratio` $= E_{a,\text{last pair}} / E_{a,\text{first pair}}$ ($=1$ strictly Arrhenius; $>1$ super-Arrhenius).
- **Equilibration & sampling diagnostics:** Half-split drift `max_dP_halves` $= \max_t |P_{h1}(t) - P_{h2}(t)|$ (reported as `n/a` when `T_win` is too short for disjoint half-windows), `tau_h1`/`tau_h2`, `beta_h1`/`beta_h2`, mean-stress conservation `mean_sig`, and diffusive MSD log-log slope `slope_hop`, `slope_tot` (ideally $\to 1$).

---

## 3. Code Validation & Baseline Reproduction

| Check | Result | Source |
|---|---|---|
| Pure-Python random-sequential MC vs C++ KMC (`L=16`, scalar uniform) | `T=0.15`: `MC_tau=26.14`, `KMC_tau=26.60` (**1.73%** diff), `Do*t=0.520` vs `0.506`; `T=0.12`: `MC_tau=65.71`, `KMC_tau=65.64` (**0.11%** diff), `Do*t=0.594` vs `0.598` | `data/mc_vs_kmc.json` |
| Orientation quadrature (`L=32`, uniform, `n_ori=36` vs `72`) | `T=0.05`: `tau=2.002e4`, `b=0.895` (`n_ori=72`); `T=0.025`: `tau=2.152e8, b=0.916` (`36`) vs `2.027e8, b=0.894` (`72`) (**5.8%** in $\tau_\alpha$, `0.022` in $\beta$) | `.tmp/.../screen.jsonl`, `stageA.jsonl` |
| Scalar `ob_sample` kernel (`L=64`) | $G(0)=-1.0$, $\sum G = -5.55\times 10^{-17}$ (`psi=0,0.3`), $-5.55\times 10^{-16}$ (`psi=pi/4`); $\sum_{r\ne 0} G^2 = 0.0913$ (`psi=0`), $0.0285$ (`0.3`), $0.1903$ (`pi/4`) | `data/theory_kernel_diagnostics.txt` |
| Tensor continuum-$q$ projector (`L=64`) | Eigenvalues `[-1.0000000000000004, +1.11e-16]` (exact PSD), $G_{xxxx}(0)=-0.4293$, $G_{xyxy}(0)=-0.5704$, $G_{xxxy}(0)=0.0$ | `data/theory_kernel_diagnostics.txt` |
| Exact stress conservation | `max |mean_sig| = 7.39e-15`, `max_sig_drift = 8.88e-15` across all `eshelby` + `mf_shuffled` runs (`2.11e-15` / `3.38e-15` on fixed `mf_shuffled` alone) | `prod_batch*.jsonl` |
| Single-event elastic variance `el_var_per_ds2` ($c_u=1/\pi$) | `L=32: 1.024e-3`, `L=64: 3.098e-4`, `L=128: 9.093e-5`, `L=256: 2.610e-5` (verifying $N\cdot\text{var} \propto \ln L$) | `data/theory_kernel_diagnostics.txt` |
| Baseline scalar uniform (`S1_unif_esh`, `L=64`, $9.13$ dec) | $\beta = 0.868\to 0.907\to 0.891$, $E_a = 0.460$, $h_{\rm hop} = 0.303$, $h_{\rm onsite} = 0.345$ (cf. $h = \nu(d_f-\tilde d_f) = 0.255\pm 0.09$ derived from Tahaei *et al.* Tables 1–2) | `data/summary.json` |
| Baseline tensor uniform (`S7_tens_unif`, `L=64`, $9.98$ dec) | $\beta = 0.928\to 0.895$, $E_a = 0.493$ (cf. Tahaei $E_c=0.42$), $h_{\rm hop} = 0.189$, $h_{\rm onsite} = 0.212$ (cf. $h = 0.28\pm 0.09$ derived from Tahaei Tables 1–2) | `data/summary.json` |

---

## 4. Published Fragile-Liquid Benchmarks (Opened Sources Only)

| System | Source (opened) | $\beta_{\rm KWW}$ | SE exponent $\xi_{\rm SE}$ ($D\propto \tau_\alpha^{-\xi}$) | $D\tau_\alpha$ / range |
|---|---|---|---|---|
| 2D R10 ($V\propto r^{-10}$) | Sengupta *et al.*, *JCP* **138**, 12A548 (2013), `arXiv:1211.0686` | $\approx 0.85 \to 0.62$ | `0.75` (Table I) | $\sim 6\times$ over $\sim 3.3$ dec |
| 3D R10 ($V\propto r^{-10}$) | Sengupta *et al.* (2013), `arXiv:1211.0686` | — | `0.752` (Table I) | $\sim 5.7\times$ over $\sim 3.6$ dec |
| 3D KA (Kob–Andersen) | Sengupta *et al.* (2013), `arXiv:1211.0686` | $\approx 0.80 \to 0.72$ | `0.83` (Table I) | $\sim 3\times$ over $\sim 3.5$ dec |
| 2D MKA | Sengupta *et al.* (2013), `arXiv:1211.0686` | — | `0.84` (Table I) | — |
| 2D / 3D polydisperse soft spheres | Scalliet, Guiselin & Berthier, *PRX* **12**, 041028 (2022), `arXiv:2207.00491` | $\approx 0.60$ (2D), $\approx 0.56$ (3D), nearly $T$-independent | — | $\tau_\alpha < 10^7$ |
| Baseline 2D TEP (uniform) | Tahaei *et al.*, *PRX* **13**, 031034 (2023), `arXiv:2305.00219v2` | $\approx 1$ (nearly exp.) | Derived from Tables 1–2: $h=0.255\pm 0.09$ (scalar), $0.28\pm 0.09$ (tensor) | Modest ($\sim 1.4\text{--}1.8\times$ over $9.5$ dec, Fig. 10) |

---

## 5. Main $L=64$ Production Results (207 Total Runs: 66 + 78 + 63)

Note on seed counts: `S1_unif_esh` has $n=3$ seeds at $T=0.10, 0.06, 0.04, 0.025$ (retained from 3 seeds before trimming `S1_unif_esh` to $n=2$ at $T=0.018$); all other $L=64$ series have $n=2$ independent seeds. Full error bars (SE) and all KWW windows are stored in `data/summary.json`.

### 5.1 Persistence Collapse, $\beta$, SE Decoupling, and $\chi_4^*$

![Persistence collapse for baseline, Weibull yield, and hybrid core-barrier+ceiling models](figures/fig1_persistence_collapse.png)

![Stretching exponent, hopping and on-site SE decoupling, and dynamic susceptibility across all L=64 series](figures/fig2_beta_SE_chi4.png)

| Series (`L=64`) | $T$ range | dec($\tau_\alpha$) | $\beta_{10\text{--}90}$ (hi $\to$ lo) | `rmse` range | $\chi_4^*$ (hi $\to$ lo) | $\sigma_{\rm rms}$ | $D_{\rm hop}\tau_\alpha$ growth ($\xi$, $h$) | $D_{\rm onsite}\tau_\alpha$ growth ($\xi$, $h$) | $D_{\rm tot}\tau_\alpha$ growth ($\xi$) | $E_a$ (`Ea_rat`) |
|---|---|---|---|---|---|---|---|---|---|---|
| `S1_unif_esh` (scalar base) | `0.10→0.018` | `9.13` | `0.868 → 0.907 → 0.891` | `0.0011–0.0044` | `2.2 → 46.7` | `0.32–0.22` | `1.70±0.03×` (`0.976`, `0.303`) | `1.80±0.08×` (`0.974`, `0.345`) | `1.67±0.30×` (`0.976`) | `0.460` (`0.92`) |
| `S7_tens_unif` (tensor base) | `0.05→0.015` | `9.98` | `0.928 → 0.895` | `0.0012–0.0021` | `3.6 → 57.6` | `0.44–0.43` | `1.24±0.05×` (`0.990`, `0.189`) | `1.26±0.08×` (`0.990`, `0.212`) | `1.14±0.03×` (`0.993`) | `0.493` (`0.95`) |
| **`S2_wsig05_z1_esh`** ($T\ge 0.05$) | `0.20→0.05` | `2.12` | **`0.542 → 0.713`** | `0.0044–0.0178` | `2.0 → 49.8` | `0.96–0.74` | **`2.14±0.20×`** (**`0.846`**, `0.554`) | **`3.61±0.41×`** (**`0.746`**, `0.923`) | **`2.22±0.04×`** (**`0.838`**) | `0.321` (`0.81`) |
| `S2_wsig05_z1_esh` (full*) | `0.20→0.022` | `5.50` | `0.542 → 0.937* → 1.024*` | `0.0044–0.0420` | `2.0 → 138.8` | `0.96–0.72` | `2.38±0.68×` (`0.941`, `0.380`) | `4.31±1.18×` (`0.900`, `0.652`) | `2.58±0.66×` (`0.944`) | `0.310` (`0.79`) |
| **`S3_wsig05_z05_esh`** ($z_0=0.5$) | `0.30→0.10` | `3.76` | **`0.495 → 0.637 → 0.608`** | `0.0037–0.0188` | `11.8 → 89.1` | `0.64–0.62` | `1.57±0.53×` (`0.947`, `0.436`) | `2.61±0.83×` (`0.892`, `0.886`) | `2.98±1.17×` (`0.881`) | `1.298` (`0.89`) |
| **`S4_expE0c_esh`** (Exp $E_0$+ceil) | `0.25→0.055` | `7.30` | **`0.651 → 0.631 → 0.652`** | `0.0065–0.0151` | `0.4 → 26.6` | `0.63–0.66` | **`1.93±0.06×`** (`0.962`, `0.437`) | **`4.47±0.13×`** (`0.916`, **`0.982`**) | **`5.22±0.89×`** (`0.914`) | `1.180` (`0.89`) |
| **`S5_gE0c_esh`** (Gauss $E_0$+ceil) | `0.25→0.035` | `11.10` | **`0.758 → 0.661`** | `0.0071–0.0164` | `0.6 → 35.7` | `0.61–0.65` | `1.45±0.03×` (`0.985`, `0.190`) | **`4.53±0.12×`** (`0.944`, **`0.767`**) | `2.53±0.04×` (`0.964`) | `1.038` (`0.92`) |
| **`S7_tens_gE0c`** (Tensor $E_0$+ceil) | `0.25→0.05` | `8.42` | **`0.754 → 0.612`** | `0.0129–0.0173` | `0.7 → 41.9` | `0.50–0.48` | `1.35±0.06×` (`0.983`, `0.192`) | **`4.42±0.14×`** (`0.927`, **`0.924`**) | `2.08±0.38×` (`0.965`) | `1.208` (`0.90`) |
| `S6_gsig07_esh` (soft Gauss $\sigma_Y$) | `0.20→0.04` | `11.85` | `0.746 → 0.780 → 0.774` | `0.0018–0.0047` | `3.5 → 74.8` | `0.58–0.54` | `1.71×` (`0.980`, `0.349`) | `1.88×` (`0.978`, `0.405`) | `2.66×` (`0.967`) | `1.363` (`0.95`) |
| `S6_lnK10_esh` (soft Lognorm $K$) | `0.25→0.04` | `6.26` | `0.688 → 0.865 → 0.833` | `0.0030–0.0055` | `0.9 → 46.9` | `0.49–0.32` | `2.04×` (`0.954`, `0.387`) | `2.75×` (`0.935`, `0.546`) | `2.27×` (`0.947`) | `0.685` (`0.94`) |

*\*Flagged outliers:*
- **`S2_wsig05_z1_esh`, $L=64$:** At $T=0.032$, both seeds exhibit a sharp avalanche drop (`s=1: b=0.964, rmse=0.0429`; `s=2: b=0.911, rmse=0.0411`); at $T=0.022$, `s=1` gives `b=0.752, rmse=0.0025` while `s=2` gives `b=1.297, rmse=0.0637` (`dP=0.30–0.34`, `T_win` finite-size burst). Running the **exact same $T=0.032$ point at $L=128$** (`FSS_wsig05_T0032_check`, `eq=180k, prod=650k`) resolves the burst and restores smooth fragile stretching: **`beta_10_90 = 0.562` (`beta_free = 0.559`, `rmse = 0.0105`), `Dh*t = 0.500`, `Do*t = 3.466`, `Dt*t = 9.900`, `std_sig = 0.684`, `chi4* = 604.9`** (red star in Fig. 2a; note short `T_win/tau=2.86` inflates $\chi_4^*$).
- **`S3_wsig05_z05_esh`, $T=0.10$:** `dP=0.385`, `slope_hop=0.59`, large seed variance (`Dh*t=0.472±0.159`, `Do*t=8.12±2.59`).
- **KWW fit-window sensitivity:** Across `S1, S4, S5, S7`, `beta_05_95`, `beta_10_90`, `beta_10_80`, and `beta_free` agree within `0.001–0.035` (`tau_free/tau_alpha` within `0.998–1.062`), confirming that stretching is genuine structural-regime shape rather than window tuning. For `S4/S5/S7`, `rmsll_10_90 = 0.020–0.089` and `maxerr_10_90 = 0.028–0.044`, slightly higher than baseline (`0.002–0.016`) because the core-barrier models have a mild short-time tail deviation from pure KWW (just like real trap/liquid correlators).
- **Subdiffusive bias audit on `D_hop*tau` (direct endpoint `MSD/(4t)*tau` from `curves/*_MSD.csv`, `seed=1`):** Because `fit_D_from_msd` averages `MSD/(4t)` while `slope_hop` drops with cooling, fitted `D_hop*tau` growth ratios overestimate true long-time diffusive ratios. Direct endpoint checks yield:
  | Series (`L=64, s=1`) | `tmax/τ` (hi → lo) | `slope_hop` (`late_sl`) | Fitted `Dh*t` ratio | Endpoint `Dh*t` ratio | `LONG_L32` diffusive `Dh*t` | Endpoint `Dt*t` ratio |
  |---|---|---|---|---|---|---|
  | `S1_unif_esh` (`0.10→0.018`) | `19.5 → 16.2` | `1.01→0.96` (`1.04→0.93`) | `1.70×` | **`1.59×`** | — | `2.02×` |
  | `S2_wsig05_z1_esh` (`0.20→0.05`) | `7.2 → 4.1` | `0.88→0.83` (`0.88→0.85`) | `2.14×` | **`1.83×`** | `1.20×` (`0.08→0.05`) | `2.01×` |
  | `S3_wsig05_z05_esh` (`0.30→0.10`) | `3.4 → 1.2` | `0.78→0.61` (`0.75→0.57`) | `1.57×` | `1.85×` (subdiff.) | — | `4.47×` |
  | `S4_expE0c_esh` (`0.25→0.055`) | `8.8 → 2.3` | `0.94→0.78` (`0.94→0.75`) | `1.93×` | **`1.68×`** | **`1.58×`** (`sl=0.95–0.97`) | `5.77×` |
  | `S5_gE0c_esh` (`0.25→0.035`) | `10.0 → 3.6` | `0.97→0.73` (`0.97→0.70`) | `1.45×` | **`1.16×`** | **`1.11×`** (`sl=0.95–0.98`) | `2.10×` |
  | `S7_tens_unif` (`0.05→0.015`) | `9.3 → 8.0` | `0.98→0.96` (`1.00→0.94`) | `1.24×` | **`1.18×`** | — | `1.11×` |
  | `S7_tens_gE0c` (`0.25→0.05`) | `8.6 → 2.4` | `0.94→0.68` (`0.93→0.63`) | `1.35×` | **`1.11×`** | **`1.09×`** (`sl=0.78–0.91`) | `2.62×` |
- **Equilibration `max_dP_halves` coverage at `L=64`:** `S1_unif_esh` achieves `dP = 0.010–0.062` across all 5 $T$; `S2_wsig05_z1_esh` has `dP = 0.042` (`0.20`), `n/a` (`0.12`), `0.163` (`0.08`), `0.138` (`0.05`), `0.061` (`0.032`), `0.320` (`0.022`); `S5_gE0c_esh` has `0.015–0.020` (`0.25–0.16`), `n/a` (`0.09–0.055`), `0.215` (`0.035`); `S4_expE0c_esh` (all 4 $T$) and `S7_tens_gE0c` ($T\le 0.15$) have `dP = n/a` at $L=64$ (too short for disjoint half-windows), so their equilibrium stationarity is established via the `LONG_*_L32` half-split audits in Sec. 6.2 (`dP = 0.005–0.094`).
- **Elastic back-stress screening (`D_el / D_el_theory`):** Scalar models show moderate anti-correlation screening (`0.41–0.77`), while tensorial models exhibit **much stronger elastic screening** (`S7_tens_unif: 0.20–0.27`; `S7_tens_gE0c: 0.18–0.32`), keeping $D_{\rm tot}\tau_\alpha$ closer to $D_{\rm hop}\tau_\alpha$ than in scalar models.

### 5.2 Matched-Range Eshelby vs Mean-Field (`mf_shuffled`) vs Non-Interacting (`none`) Controls

![Controls comparing Eshelby, mean-field shuffled, and non-interacting models](figures/fig3_controls_eshelby_vs_mf_none.png)

| Matched comparison (`L=64`) | Coupling | dec($\tau_\alpha$) | $\beta_{10\text{--}90}$ | $D_{\rm hop}\tau_\alpha$ growth ($h$) | $D_{\rm onsite}\tau_\alpha$ growth ($h$) | $D_{\rm tot}\tau_\alpha$ growth |
|---|---|---|---|---|---|---|
| `S1_unif` (`0.10→0.04`) | `eshelby` | `3.11` | `0.868 → 0.900` | `1.31±0.01×` (`0.298`) | `1.47±0.01×` (`0.425`) | `1.26±0.07×` |
| | `mf_shuffled` | `2.12` | `0.898 → 0.948` | `1.01±0.02×` (`0.011`) | `1.16±0.04×` (`0.166`) | `1.09±0.03×` |
| | `none`* | `6.43` | `0.752 → 0.754` | `1.13±0.02×` (`0.131`) | `2.40±0.03×` (`0.957`) | `2.53±0.34×` |
| **`S2_wsig05_z1`** (`0.20→0.05`) | **`eshelby`** | **`2.12`** | **`0.542 → 0.713`** | **`2.14±0.20×`** (`0.554`) | **`3.61±0.41×`** (`0.923`) | **`2.22±0.04×`** |
| | `mf_shuffled` | `0.85` | `0.581 → 0.633` | `1.20±0.02×` (`0.126`) | `1.85±0.03×` (`0.440`) | `1.70±0.20×` |
| | `none` (`L=32`) | — | never equilibrates | — | — | — |
| `S3_wsig05_z05` (`0.30→0.14`) | `eshelby` | `2.24` | `0.495 → 0.637` | `1.54±0.11×` (`0.567`) | `2.30±0.11×` (`1.094`) | `2.67±0.52×` |
| | `mf_shuffled` | `1.66` | `0.489 → 0.624` | `1.27±0.02×` (`0.311`) | `1.99±0.07×` (`0.903`) | `1.57±0.18×` |
| **`S4_expE0c`** (`0.25→0.055`) | **`eshelby`** | **`7.30`** | **`0.651 → 0.652`** | **`1.93±0.06×`** (`0.437`) | **`4.47±0.13×`** (`0.982`) | **`5.22±0.89×`** |
| | `mf_shuffled` | `6.53` | `0.673 → 0.643` | `1.40±0.05×` (`0.225`) | `3.37±0.08×` (`0.806`) | `4.09±0.74×` |
| | `none` (`T>0.30` only) | — | diverges at $T=0.30$ | — | — | — |
| **`S5_gE0c`** (`0.25→0.055`) | **`eshelby`** | **`6.50`** | **`0.758 → 0.696`** | **`1.26±0.03×`** (`0.160`) | **`3.41±0.06×`** (`0.809`) | **`3.20±0.27×`** |
| | `mf_shuffled` | `5.99` | `0.774 → 0.668` | `1.05±0.01×` (`0.027`) | `2.95±0.13×` (`0.714`) | `2.51±0.17×` |
| `S5_gE0c` (`0.25→0.16`) | `eshelby` | `1.09` | `0.758 → 0.727` | `1.02±0.03×` (`0.051`) | `1.52±0.03×` (`0.932`) | `1.35±0.08×` |
| | `none` | `1.76` | `0.596 → 0.557` | `1.35±0.02×` (`0.665`) | `2.80±0.04×` (`2.307`) | `2.62±0.24×` |

*\*Note:* `S1_unif_none` has short `T_win/tau_alpha` (`4.4–7.3`, `dP=n/a`), so its apparent $\chi_4^*=12.2$ at $T=0.025$ is a finite-window artifact. In `S4_expE0c_none`, equilibrium exists only for $T > T_g^{\rm trap} = 0.30$ ($T=0.60\to 0.36$: $\beta=0.782\to 0.564$, $D_{\rm onsite}\tau_\alpha = 0.370\to 0.864$, exact Bouchaud trap behavior matching `data/theory_kernel_diagnostics.txt`). In `S5_gE0c_none` at $T=0.25$, $\tau_\alpha=221, \beta=0.596, D_{\rm onsite}\tau_\alpha=1.15$ (cf. pure truncated-Gaussian quadrature without the $x^{3/2}$ term: $\tau_\alpha=17.0, \beta=0.619, D_{\rm onsite}\tau_\alpha=0.626$).

**Mechanistic conclusion from the fixed permutation controls:**
- In **pure-Eshelby Weibull `S2`**, spatial Eshelby facilitation is **essential**: `mf_shuffled` (with exact $r^{-2}$ kick distribution and exact stress conservation) barely slows down (`0.85` dec, `tau: 7.67→54.0` vs Eshelby `11.5→1504`; even at `T=0.032`, `mf_shuffled` is `117` vs Eshelby `4.69e4` at $L=64$ / `1.13e4` at $L=128$) and yields little decoupling (`Dh*t: 1.20×` vs `2.14×`; `Do*t: 1.85×` vs `3.61×`).
- In **hybrid core-barrier + ceiling `S4`**, **any conserved stress redistribution + $\sigma_{\rm mec}$** (including `mf_shuffled`, which relaxes **$7.4\times$ faster** than Eshelby at $T=0.055$: $2.42\times 10^8$ vs $1.78\times 10^9$) restores ergodicity $5.5\times$ below $T_g^{\rm trap}=0.30$. Furthermore, heavy-tailed $r^{-2}$ kick magnitudes + $\sigma_{\rm mec}$ alone generate **68% of excess `D_onsite*tau` growth** ($(3.37-1)/(4.47-1)$: `3.37×` vs Eshelby `4.47×`) and **73% of excess `D_tot*tau` growth** ($(4.09-1)/(5.22-1)$: `4.09×` vs Eshelby `5.22×`), while **spatial Eshelby correlations** produce the extra `7.4×` slowdown, stretching stability, and the clear `D_hop*tau` excess (`1.93×` vs MF `1.40×`; `h: 0.437` vs `0.225`).
- In **Gaussian `S5`**, spatial Eshelby boosts all three rules above `mf_shuffled` (`Dh: 1.26× vs 1.05×`, `Do: 3.41× vs 2.95×`, `Dt: 3.20× vs 2.51×`) while still *renormalizing/suppressing* the bare Gaussian trap decoupling (`2.80×` in $1.76$ dec for `none` vs `1.52×` for Eshelby).

---

## 6. Stationarity, Aging Stability, Long-Window Checks, and Finite-Size Scaling

### 6.1 Uncapped `hard_E0` Aging Instability vs Ceiling Stabilization (`L=32, T=0.08`)

| Series (`L=32, T=0.08`, `n=1`) | `eq_events` | $\tau_\alpha$ | $\beta_{10\text{--}90}$ | $\sigma_{\rm rms}$ | $D_{\rm hop}\tau_\alpha$ | $D_{\rm onsite}\tau_\alpha$ | $D_{\rm tot}\tau_\alpha$ | `slope_hop` | `dP` |
|---|---|---|---|---|---|---|---|---|---|
| `AGING_gE0h_eq20k` (no ceiling) | `20k` | `1.129e6` | `0.639` | **`1.40`** | `0.178` | `2.218` | `2.830` | `0.73` | `0.085` |
| `AGING_gE0h_eq200k` (no ceiling) | `200k` | `2.125e6` | `0.524` | **`2.09`** | `0.136` | `2.985` | `5.185` | `0.74` | `0.062` |
| `AGING_gE0h_eq1200k` (no ceiling) | `1.2M` | **`5.762e6`** | **`0.429`** | **`4.47`** | `0.147` | `5.908` | `10.632` | `0.65` | `n/a` |
| `CAP_gE0c_eq20k` ($\sigma_{\rm mec}=2.5$) | `20k` | `5.600e5` | `0.692` | **`0.60`** | `0.253` | `1.624` | `2.062` | `0.92` | `0.065` |
| `CAP_gE0c_eq200k` ($\sigma_{\rm mec}=2.5$) | `200k` | `5.920e5` | `0.694` | **`0.62`** | `0.255` | `1.663` | `2.785` | `0.95` | `0.016` |
| `CAP_gE0c_eq1200k` ($\sigma_{\rm mec}=2.5$) | `1.2M` | **`5.274e5`** | **`0.701`** | **`0.60`** | `0.250` | `1.569` | `1.959` | `1.00` | `0.043` |

Without a mechanical yield ceiling, deep core barriers $E_{0,i}$ trap sites indefinitely while absorbing random Eshelby kicks, causing an unbounded stress random walk ($\sigma_{\rm rms} \propto \sqrt{t_{\rm eq}}$) and spurious continuous aging of $\tau_\alpha$ and $\beta$. Imposing $\sigma_{\rm mec}$ completely eliminates aging across a **$60\times$** range in equilibration duration. All uncapped `hard_E0` runs are therefore excluded from our stationary claims.

### 6.2 Long-Window Equilibrium Audits (`L=32`, `eq_tau=15`, `prod_tau=60`, `msd_mult=100`)

| Series (`L=32`) | $T$ | `T_win/τ` | $\tau_\alpha$ (`h1`, `h2`) | $\beta$ (`h1`, `h2`) | `dP` | `sl_h` / `sl_t` | `Dh*t` | `Do*t` | `Dt*t` |
|---|---|---|---|---|---|---|---|---|---|
| `LONG_S1_unif` | `0.040` | `55.1` | `2.046e5` (`2.26e5`, `1.83e5`) | `0.907` (`0.915`, `0.902`) | `0.073` | `1.03 / 1.05` | `0.405` | `0.973` | `1.667` |
| `LONG_S2_wsig05` | `0.080` | `17.2` | `2.338e2` (`1.96e2`, `2.72e2`) | `0.645` (`0.626`, `0.678`) | `0.089` | `0.90 / 0.83` | `0.383` | `2.862` | `5.886` |
| `LONG_S2_wsig05` | `0.050` | `15.3` | `2.504e3` (`1.91e3`, `2.73e3`) | `0.738` (`0.733`, `0.768`) | `0.100` | `0.88 / 0.96` | `0.459` | `3.734` | `13.71` |
| `LONG_S4_expE0c` | `0.150` | `32.9` | `3.412e3` (`3.23e3`, `3.50e3`) | `0.628` (`0.624`, `0.633`) | `0.019` | `0.97 / 0.95` | `0.254` | `1.758` | `2.041` |
| `LONG_S4_expE0c` | `0.090` | `26.6` | `6.860e5` (`6.33e5`, `7.36e5`) | `0.661` (`0.659`, `0.659`) | `0.036` | `0.97 / 0.98` | `0.336` | `2.758` | `4.163` |
| `LONG_S4_expE0c` | `0.055` | `22.1` | `3.282e9` (`2.85e9`, `3.90e9`) | `0.688` (`0.688`, `0.692`) | `0.077` | `0.95 / 1.04` | `0.402` | `4.255` | `7.373` |
| `LONG_S5_gE0c` | `0.160` | `51.3` | `6.174e2` (`6.22e2`, `6.15e2`) | `0.728` (`0.726`, `0.731`) | `0.005` | `0.98 / 1.05` | `0.232` | `0.834` | `1.453` |
| `LONG_S5_gE0c` | `0.090` | `43.3` | `1.321e5` (`1.29e5`, `1.36e5`) | `0.702` (`0.705`, `0.698`) | `0.013` | `0.98 / 0.99` | `0.242` | `1.466` | `1.902` |
| `LONG_S5_gE0c` | `0.055` | `31.3` | `2.375e8` (`2.28e8`, `2.37e8`) | `0.687` (`0.684`, `0.682`) | `0.009` | `0.95 / 0.91` | `0.257` | `2.195` | `3.013` |
| `LONG_S7_tens_gE0c` | `0.150` | `39.8` | `3.192e3` (`3.07e3`, `3.23e3`) | `0.651` (`0.649`, `0.653`) | `0.013` | `0.91 / 1.08` | `0.162` | `1.032` | `0.611` |
| `LONG_S7_tens_gE0c` | `0.100` | `30.5` | `2.815e5` (`2.46e5`, `3.19e5`) | `0.616` (`0.620`, `0.607`) | `0.051` | `0.86 / 1.19` | `0.161` | `1.788` | `0.760` |
| `LONG_S7_tens_gE0c` | `0.070` | `20.2` | `9.698e7` (`7.28e7`, `1.24e8`) | `0.595` (`0.608`, `0.572`) | `0.094` | `0.78 / 1.02` | `0.177` | `3.136` | `0.999` |

Every hybrid model (`S4, S5, S7_tens_gE0c`) passes strict half-split stationarity (`dP = 0.005–0.094`, `beta_h1` vs `beta_h2` within `0.000–0.036`) with diffusive slopes `slope_hop = 0.95–0.98` (scalar) and `0.78–0.91` (tensor), `slope_tot = 0.91–1.19`. On `LONG_S4_expE0c_L32` ($5.98$ dec), `Do*t` grows `2.42×`, `Dt*t` grows `3.61×`, and `Dh*t` grows `1.58×`; on `LONG_S7_tens_gE0c_L32` ($4.48$ dec), `Do*t` grows `3.04×` with `beta = 0.651 → 0.595`.

### 6.3 Finite-Size Scaling ($L = 16, 32, 64, 128$, One Factor of 2 Beyond Relied-On $L=64$)

![Finite-size scaling of beta, D_onsite*tau, and D_hop*tau from L=16 to L=128](figures/fig4_finite_size_scaling.png)

| Series | $L$ (`n`) | $\tau_\alpha$ | $\beta_{10\text{--}90}$ | `Dh*t` | `Do*t` | `Dt*t` | `std_sig` | `sl_h` | `T_win/τ` (`s=1`) | $\chi_4^*$ |
|---|---|---|---|---|---|---|---|---|---|---|
| `FSS_unif_T004` | `16` (`3`) | `2.775e5±2.1e4` | `0.884±0.014` | `0.494±0.031` | `1.058±0.018` | `1.553` | `0.258` | `1.00` | `36.0` | `10.6` |
| | `32` (`3`) | `2.129e5±4.7e3` | `0.899±0.008` | `0.441±0.008` | `0.982±0.019` | `1.533` | `0.239` | `1.01` | `40.9` | `11.2` |
| | `64` (`3`) | `1.993e5±2.5e3` | `0.904±0.004` | `0.451±0.006` | `0.980±0.022` | `1.862` | `0.233` | `1.02` | `18.6` | `8.8` |
| | `128` (`2`) | `1.804e5±3.6e3` | `0.906±0.001` | `0.433±0.001` | `0.949±0.021` | `1.867` | `0.233` | `1.00` | `6.6` | `4.4` |
| `FSS_wsig05_T008` | `16` (`3`) | `3.737e2±1.6e2` | `0.638±0.011` | `0.448±0.077` | `3.752±1.022` | `6.123` | `0.838` | `0.85` | `16.5` | `9.5` |
| | `32` (`3`) | `1.930e2±5.4e0` | `0.635±0.003` | `0.391±0.004` | `2.495±0.027` | `7.018` | `0.803` | `0.90` | `14.6` | `4.3` |
| | `64` (`3`) | `1.431e2±3.3e0` | `0.619±0.006` | `0.404±0.001` | `2.234±0.025` | `7.398` | `0.790` | `0.86` | `8.1` | `17.0` |
| | `128` (`2`) | `7.357e1±2.6e0` | `0.569±0.001` | `0.396±0.005` | `1.680±0.036` | `6.832` | `0.785` | `0.77` | `5.6` | `126.6`* |
| `FSS_expE0c_T015` | `16` (`3`) | `3.451e3±2.6e2` | `0.625±0.006` | `0.261±0.004` | `1.727±0.056` | `1.903` | `0.643` | `0.98` | `34.3` | `0.8` |
| | `32` (`3`) | `3.368e3±1.3e2` | `0.627±0.003` | `0.260±0.005` | `1.745±0.045` | `2.443` | `0.637` | `0.97` | `25.5` | `0.9` |
| | `64` (`3`) | `2.898e3±2.8e1` | `0.631±0.001` | `0.267±0.002` | `1.576±0.005` | `2.749` | `0.630` | `0.91` | `11.6` | `2.1` |
| | `128` (`2`) | `1.901e3±2.7e1` | `0.649±0.002` | `0.280±0.001` | `1.249±0.012` | `2.921` | `0.609` | `0.84` | `6.2` | `34.2`* |
| `FSS_gE0c_T009` | `16` (`3`) | `1.209e5±8.1e2` | `0.697±0.006` | `0.253±0.004` | `1.444±0.009` | `1.748` | `0.605` | `0.97` | `37.9` | `1.4` |
| | `32` (`3`) | `1.285e5±1.1e3` | `0.703±0.003` | `0.236±0.003` | `1.450±0.009` | `2.209` | `0.593` | `0.97` | `33.2` | `1.1` |
| | `64` (`3`) | `1.077e5±1.3e3` | `0.715±0.002` | `0.262±0.004` | `1.319±0.004` | `2.515` | `0.585` | `0.91` | `13.8` | `2.0` |
| | `128` (`2`) | `8.327e4±3.3e2` | `0.723±0.004` | `0.293±0.005` | `1.185±0.010` | `2.550` | `0.555` | `0.87` | `6.5` | `27.0`* |

*\*Important caveats:*
1. **Real finite-size drop in $\tau_\alpha$ and $D_{\rm onsite}\tau_\alpha$:** Across $L=16\to 128$, the disordered models display a substantial downward drift in $\tau_\alpha$ and $D_{\rm onsite}\tau_\alpha$ (consistent with extreme-value nucleation / growing avalanche size): in `FSS_wsig05_T008`, `L=64→128` drops $\tau_\alpha$ by **$-49\%$** (`143→73.6`; `L=16→128`: `374→73.6`, **$-80\%$**) and `Do*t` by **$-25\%$** (`2.23→1.68`; `L=16→128`: `3.75→1.68`, **$-55\%$**); in `FSS_expE0c_T015`, `L=64→128` drops $\tau_\alpha$ by **$-34\%$** (`2898→1901`; `L=16→128`: `3451→1901`, **$-45\%$**) and `Do*t` by **$-21\%$** (`1.58→1.25`; `L=16→128`: `1.73→1.25`, **$-28\%$**); in `FSS_gE0c_T009`, `L=64→128` drops $\tau_\alpha$ by **$-23\%$** and `Do*t` by **$-10\%$**; whereas uniform `FSS_unif_T004` drops $\tau_\alpha$ by only **$-9\%$**.
2. **Short `T_win/tau_alpha` at $L=128$:** The fixed event budget (`420k–600k`) yielded shorter `T_win/tau_alpha` (`5.6–6.6`, `dP=n/a`), inflating the sample variance of $p(t)$ ($\chi_4^*$). Crucially, `beta` (`0.569`, `0.649`, `0.723`), `std_sig`, and `Dh*t` (`0.396`, `0.280`, `0.293`) remain firmly in the fragile-stretched regime with no collapse toward $\beta \approx 0.90$.

---

## 7. Summary of $L=32$ Screening Campaign (Why Alternatives Failed)

Before finalizing `S1–S7`, we screened 292 runs at $L=32$ (`.tmp/PC-004967/screen{,2,3}.jsonl`, `stageA.jsonl`):

| Variant family ($L=32$) | Observed $\beta_{10\text{--}90}$ | Outcome / Reason excluded from main claims |
|---|---|---|
| `gsig_0.4`, `lnK_0.6`, `lnK_1.0`, `lnK_1.5`, `bimod_soft`, `bimod_hard`, `bimE0h_0.8_0.25`, `bimsig_1.8/2.2`, `unif_a2`, `unif_z0_0.3`, `expE0_soft_0.3`, `gE0_soft_0.4` | `0.65–0.89 → 0.74–0.95` | Soft/bounded disorder re-enters toward $\beta\approx 0.8\text{--}0.93$ at low $T$ under stress diffusion |
| `gsig_q_0.5`, `lnK_q_0.8`, `gE0_q_0.4` (quenched) | `0.63–0.64`, `0.69–0.73`, `0.83–0.87` | Quenched $\sigma_Y$/$K$ keeps $\beta\approx 0.63\text{--}0.73$, but `Do*t` only `1.21–1.96` (weak decoupling) |
| `expE0_hard_0.3`, `gE0_hard_0.4`, `gE0_hard_0.8` (uncapped) | `0.75 → 0.40` | **Excluded:** unbounded stress random walk & aging (`std_sig → 4.47`, Sec. 6.1) |
| `gE0h_0.4_rho{0.4,0.7,0.85}`, `bimE0h_rho08`, `wsig_p05_k1_rho` | `0.77–0.89` | **Excluded:** neighbor-averaged redraw shrinks variance by CLT and biases draws toward fast sites (breaks detailed balance) |
| `gE0h_0.4_pf{0.03,0.25,1}`, `expE0h_0.3_pf025` | `0.80–0.89` | Local facilitation penalty raised $\beta$ back toward exponential |
| `wsig_k0.7`, `wsig_k1.0`, `wsig05_k0.8`, `tens_wsig05_k1` (at low $T$) | `0.40–0.70` then arrest | Heavy high-$\sigma_Y$ tails arrest at fixed budget without floor/`z0` matching (note `tens_wsig05_k1` showed `b=0.73→0.49→0.40`, `Do*t=0.34→0.88→5.64` on $T=0.9\to 0.4$ before arresting) |

---

## 8. Limitations and Open Questions

1. **Arrhenius vs super-Arrhenius fragility:** All stationary models tested (`S2, S3, S4, S5, S7_tens_gE0c`) exhibit nearly constant effective activation energy (`Ea_ratio = 0.81–0.92` on $L=64$; `0.96–1.01` on `LONG_*` $L=32$), rather than the super-Arrhenius Angell curvature of fragile molecular liquids. Generating genuine super-Arrhenius curvature within a stationary Eshelby-coupled TEP model likely requires a temperature-dependent cooperative barrier scale (e.g., elastic stiffness $K(T)$ or stress-mediated facilitation length coupled to core barriers).
2. **Hopping tracer vs on-site proxy and subdiffusive bias:** In `S4/S5/S7` over $7\text{--}11$ decades, `D_onsite*tau` and `D_tot*tau` reach $4.4\text{--}5.2\times$ (with $h=0.77\text{--}0.98$, $2.5\text{--}4\times$ baseline), whereas `D_hop*tau` (Tahaei's exact single-particle hopping rule) is milder once subdiffusive low-$T$ `slope_hop` bias is removed (direct endpoint ratios: `S4: 1.68×`, `LONG_S4_L32: 1.58×`, `S5: 1.16×`, `LONG_S5_L32: 1.11×`, `S7_tens_gE0c: 1.11×`, `LONG_S7_L32: 1.09×`; fitted ratios $1.35\text{--}1.93\times$, $\xi_{\rm hop} = 0.962\text{--}0.985$). Only `S2` reaches $\xi_{\rm hop}=0.846$ (fitted $2.14\times$, endpoint $1.83\times$), and over a narrower $2.12$-decade window ($T\ge 0.05$). Moreover, in `S4` the exact permutation control shows that heavy-tailed $r^{-2}$ kick magnitudes + $\sigma_{\rm mec}$ account for most of `D_onsite*tau` (`3.37×` vs `4.47×`) and `D_tot*tau` (`4.09×` vs `5.22×`).
3. **2D geometric $\ln L$ in $D_{\rm el}$:** Elastic displacement diffusion $D_{\rm el}$ in 2D carries a $\ln L$ prefactor, so absolute `D_tot*tau` values cannot be extrapolated to $L\to\infty$ without regularizing the displacement cutoff or moving to 3D ($r^{-4}$ converges).
4. **Finite-size drift & short `T_win/tau_alpha` at $L=128$:** `L=16→128` drops $\tau_\alpha$ by $45\text{--}80\%$ and `D_onsite*tau` by $28\text{--}55\%$ in `S2/S4` (Sec. 6.3), and fixed event budgets at $L=128$ gave `T_win/tau_alpha = 2.9–6.6` (`dP=n/a`), inflating $\chi_4^*$. Long multi-seed $L\ge 128$ runs and 3D extensions remain open.

---

## 9. Opened References

1. M. Pica Ciamarra, J. C. Dyre, E. Lerner, and M. Wyart, *"Theories of the Glass Transition Based on Local Excitations"*, `arXiv:2603.05209v1` [cond-mat.soft] (2026), Sec. XIII.4 (and Sec. X).
2. M. Ozawa and G. Biroli, *"Elasticity, Facilitation and Dynamic Heterogeneity in Glass Forming Liquids"*, *Phys. Rev. Lett.* **130**, 138201 (2023), `arXiv:2209.08861v1`.
3. A. Tahaei, G. Biroli, M. Ozawa, M. Popović, and M. Wyart, *"Scaling Description of Dynamical Heterogeneity and Avalanches of Relaxation in Glass-Forming Liquids"*, *Phys. Rev. X* **13**, 031034 (2023), `arXiv:2305.00219v2`.
4. C. Scalliet, B. Guiselin, and L. Berthier, *"Excess wings and asymmetric relaxation spectra in a facilitated trap model"*, *J. Chem. Phys.* **155**, 064505 (2021), `arXiv:2106.01759v2`.
5. C. Scalliet, B. Guiselin, and L. Berthier, *"Thirty Milliseconds in a Glass-Forming Liquid"*, *Phys. Rev. X* **12**, 041028 (2022), `arXiv:2207.00491`.
6. S. Sengupta, S. Karmakar, C. Dasgupta, and S. Sastry, *"Breakdown of the Stokes-Einstein relation in two, three, and four dimensions"*, *J. Chem. Phys.* **138**, 12A548 (2013), `arXiv:1211.0686v1`.

---

## 10. Reproduction Commands (1 CPU Core)

Full end-to-end reproduction (~83 min on 1 CPU core: batch 1 = 24.6 min, batch 2 = 27.1 min, batch 3 = 31.1 min, compile + validation + summary + figures < 15 s):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  bash submission/PC-004967/run_all.sh
```

Fast verification from the saved production JSONLs (~10 s on 1 CPU core):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  bash -c '
    g++ -O3 -std=c++17 -march=native submission/PC-004967/tep_sim.cpp -o .tmp/PC-004967/tep_sim_v2
    python3 submission/PC-004967/theory_and_validate.py
    python3 submission/PC-004967/mc_cross_check.py
    python3 submission/PC-004967/build_summary.py
    python3 submission/PC-004967/make_figures.py
  '
```

*(Output files: `submission/PC-004967/data/prod_batch{1,2,3}.jsonl` [207 runs], `data/curves/` [99 CSV files], `data/summary.json`, `data/summary_tables.txt`, `data/mc_vs_kmc.json`, `data/theory_kernel_diagnostics.txt`, `figures/fig{1..4}_*.png`.)*
