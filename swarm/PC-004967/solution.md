# PC-004967: Stretched Relaxation and Modest Diffusion–Relaxation Decoupling in 2D Thermal Elasto-Plastic Models with Broad Block Disorder

**Verdict:** `partial` (at $L=64$ in 2D scalar thermal elasto-plastic models retaining exact conserved Eshelby stress redistribution, two stationary broad-disorder parameterizations—equilibrated and verified against doubled burn-in—produce stretched persistence $\beta \approx 0.52\text{--}0.74$ with bounded stress variance $\sigma_{\rm rms} \approx 0.64\text{--}0.98$, while mobile hopping-tracer $D_{\rm hop}\tau_\alpha$ growth stays modest at $\approx 2.0\text{--}2.2\times$ [endpoint $1.97\text{--}1.98\times$] and the on-site mean-rate proxy $D_{\rm onsite}\tau_\alpha$ grows $3.35\text{--}4.93\times$; results remain $L=64$-limited because $\tau_\alpha$ and $\beta$ still change at $L=128$, $\tau_\alpha(T)$ remains nearly Arrhenius rather than super-Arrhenius, and 2D elastic-displacement $D_{\rm el}$ carries a geometric $\ln L$ factor).

---

## 1. Executive Summary

In the quiescent 2D thermal elasto-plastic (TEP) model studied by Ozawa & Biroli (*Phys. Rev. Lett.* **130**, 138201, 2023; `arXiv:2209.08861v1`) and Tahaei *et al.* (*Phys. Rev. X* **13**, 031034, 2023; `arXiv:2305.00219v2`), uniform block parameters ($\sigma_Y = 1$, $K = 1$, $z_0 = 1$, $\alpha = 3/2$) yield nearly exponential persistence ($\beta \approx 0.87\text{--}0.93$) and modest Stokes–Einstein (SE) decoupling ($D\tau_\alpha$ grows $1.7\text{--}1.8\times$ in scalar and $1.14\text{--}1.26\times$ in tensor models across $9\text{--}10$ decades of $\tau_\alpha$). This motivates the open question in Sec. XIII.4 of Pica Ciamarra, Dyre, Lerner, & Wyart (`arXiv:2603.05209v1`, 2026): whether physically motivated modifications retaining stress-mediated Eshelby interactions can produce stretched structural relaxation together with diffusion–relaxation decoupling.

Across **207 baseline/FSS/audit runs** ($L \in \{16, 32, 64, 128\}$) plus **52 extended-equilibration and doubled-burn-in runs** at $L=64$ (exact continuous-time Gillespie/KMC in `tep_sim.cpp`) and **292 screening runs** at $L=32$, we find within the tested 2D $L=64$ models:

1. **Two stationary broad-disorder parameterizations at $L=64$ (verified invariant under burn-in doubling) produce stretched persistence ($\beta \approx 0.52\text{--}0.74$) with bounded stress variance ($\sigma_{\rm rms} \approx 0.64\text{--}0.98$), modest hopping-tracer decoupling ($\approx 2.0\text{--}2.2\times$), and larger growth in the on-site rate proxy ($3.35\text{--}4.93\times$):**
   - **Class A — Pure-Eshelby heavy-low-tail yield threshold** (`S2_wsig05_z1_esh`, $\sigma_Y \sim \mathrm{Weibull}(k=1, \text{scale}=0.5)$ with floor $0.05$, $z_0=1$, $K=1$, zero core barrier $E_0=0$): On the equilibrated $L=64$ window $T=0.20\to 0.05$ (`eq = 600k–1.0M` events, verified against doubled burn-in `1.2M–2.0M` in Sec. 5.1), $\tau_\alpha$ spans **$2.27$ decades** (`16.2±0.3 -> 2.99±0.41 × 10³`; doubled burn-in: `2.30` dec, `15.5 -> 3.06 × 10³`), $\beta_{10\text{--}90} = 0.520\to 0.741$ (doubled: `0.522 -> 0.730`), $\chi_4^* = 0.8\to 10.7$, fitted $D_{\rm hop}\tau_\alpha$ grows **$2.16\pm 0.06\times$** ($\xi = 0.857$, diffusive `slope_hop = 0.96–0.98`, endpoint $\mathrm{MSD}/(4t)\tau_\alpha$: **$1.98\times$**; doubled: `2.11±0.09×`, endpoint `2.01×`), $D_{\rm onsite}\tau_\alpha$ grows **$3.35\pm 0.15\times$** ($\xi = 0.776$; doubled: `3.47±0.08×`), and $D_{\rm tot}\tau_\alpha$ grows **$2.54\pm 0.27\times$** ($\xi = 0.822$, endpoint `2.53×`; doubled: `2.91±0.20×`). The equilibrated stress-conserving random-permutation control (`S2_wsig05_z1_mf`) slows down by only $1.00$ dec on the same $T$ window (`tau = 9.53 -> 94.9`) and yields only $1.14\pm 0.01\times$ in $D_{\rm hop}\tau_\alpha$ and $2.00\pm 0.08\times$ in $D_{\rm onsite}\tau_\alpha$, while the non-interacting control never equilibrates ($\mathbb{E}[e^{\sigma_Y^{3/2}/T}] = \infty$). At lower temperatures $T\le 0.032$ at $L=64$, shorter runs show finite-size avalanche bursts (`b=0.94–1.02`, not shown to be equilibrated); an exploratory $L=128, T=0.032$ run (short per-site burn-in) gives $\beta = 0.562$.
   - **Class B — Hybrid exponential core activation barrier + finite mechanical ceiling** (`S4_expE0c_esh`: $E_0 \sim \mathrm{Exp}(0.3), \sigma_{\rm mec}=2.0$): The finite ceiling $\sigma_{\rm mec}$ eliminates the unbounded-stress aging instability present in uncapped `hard_E0` variants (`AGING_gE0h` vs `CAP_gE0c`, Sec. 6.1). On the equilibrated $L=64$ window $T=0.25\to 0.055$ (`eq = 500k–1.1M` events, verified against doubled burn-in `1.0M–2.2M` in Sec. 5.1), $\tau_\alpha$ spans **$7.52$ decades** (`99.0±0.6 -> 3.27±0.09 × 10⁹`; doubled: `7.49` dec, `97.8 -> 3.04 × 10⁹`), $\beta_{10\text{--}90} = 0.626\text{--}0.693$ (`0.637 -> 0.626 -> 0.655 -> 0.693`; doubled: `0.623–0.695`), $\chi_4^* = 0.4\to 6.3$, fitted $D_{\rm hop}\tau_\alpha$ grows **$2.02\pm 0.03\times$** ($\xi = 0.960$, diffusive `slope_hop = 0.96–0.99`, endpoint `1.97×`; doubled: `1.98±0.02×`, endpoint `1.99×`), $D_{\rm onsite}\tau_\alpha$ grows **$4.93\pm 0.13\times$** ($\xi = 0.913$; doubled: `4.72±0.06×`), and $D_{\rm tot}\tau_\alpha$ grows **$4.80\pm 0.49\times$** (endpoint `5.51×`; doubled: `4.66±0.68×`). Equilibrating `S4_expE0c_esh` at $L=64$ resolves the earlier mismatch against `LONG_S4_expE0c_L32` at $T=0.055$ ($\tau_\alpha = 3.28\times 10^9, \beta = 0.688$ at $L=32$ vs $3.27\times 10^9, \beta = 0.693$ at $L=64$). In the equilibrated random-permutation control (`S4_expE0c_mf`, $6.77$ dec, $6.7\times$ faster than Eshelby at $T=0.055$), $D_{\rm hop}\tau_\alpha$ grows $1.33\pm 0.02\times$ and $D_{\rm onsite}\tau_\alpha$ grows $3.69\pm 0.08\times$ (showing that conserved $r^{-2}$ kicks plus $\sigma_{\rm mec}$ already restore ergodicity below $T_g^{\rm trap}=0.30$ and supply $69\%$ of excess $D_{\rm onsite}\tau_\alpha$ growth, while spatial Eshelby correlations add the extra $6.7\times$ slowdown and hopping-tracer enhancement).
   - **Additional $L=64$ variants not subjected to full burn-in doubling:** The Gaussian core-barrier scalar (`S5_gE0c_esh`), scale-matched Weibull (`S3_wsig05_z05_esh`), and tensorial Gaussian core-barrier (`S7_tens_gE0c`) $L=64$ series were run only with shorter initial burn-in (`60k–110k` events) and are **explicitly labeled as not shown to be equilibrated at $L=64$** (a single-seed probe at $L=64, T=0.05$ confirms `S7_tens_gE0c` is still drifting at `eq = 1.0M` events; their stationary evidence in this study rests on the long-window $L=32$ audits in Sec. 6.2).
2. **Negative and stability controls clarify what fails:** Soft bounded barrier disorder with $E(x\le 0)=0$ (`gauss_sigmay`, `lognorm_K`, bimodal $\sigma_Y$, bimodal $E_0$) re-enters toward $\beta \approx 0.77\text{--}0.89$ at low $T$ because Eshelby stress diffusion erases moderate barrier heterogeneity. Uncapped `hard_E0` models undergo non-stationary aging ($\sigma_{\rm rms}: 1.40 \to 2.09 \to 4.47$ over $20\text{k}\to 1.2\text{M}$ equilibration events at $L=32, T=0.08$), eliminated by $\sigma_{\rm mec}$ ($\sigma_{\rm rms}: 0.60\to 0.62\to 0.60$, $\tau_\alpha$ flat within $\pm 6\%$).
3. **Key limitations ($L=64$-limited, partial result):** (i) Finite-size tables ($L=16\to 128$, Sec. 6.3) show $\tau_\alpha$, $\beta$, and $D_{\rm onsite}\tau_\alpha$ still changing at $L=128$ (in part compounded by shorter per-site burn-in at $L=128$), so all quantitative claims are strictly limited to $L=64$; (ii) all stationary models remain nearly Arrhenius (`Ea_ratio` $\approx 0.86\text{--}1.01$, no super-Arrhenius fragility curvature); (iii) hopping-tracer $D_{\rm hop}\tau_\alpha$ decoupling stays modest ($\approx 2.0\text{--}2.2\times$, $\xi_{\rm hop} = 0.857$ over $2.27$ dec in `S2` and $0.960$ over $7.52$ dec in `S4`); and (iv) in 2D, $D_{\rm el}$ contains a geometric $\ln L$ prefactor from $\sum_{r\ne 0} r^{-2}$.

---

## 2. Models, Kernels, Controls, and Observables

All simulations run in `tep_sim.cpp` (C++17, single-threaded, `-O3 -march=native`) on an $L\times L$ periodic square lattice ($N=L^2$).

### 2.1 Dynamics and Barrier Laws

Each block $i$ carries a stress state (scalar $\sigma_i$ with $\sum_i \sigma_i = 0$, or 2D traceless symmetric tensor $(\sigma_{xx,i}, \sigma_{xy,i})$ with $\sum_i \sigma_{\alpha\beta,i} = 0$, norm $|\sigma_i| = \sqrt{\sigma_{xx,i}^2 + \sigma_{xy,i}^2}$) and local parameters $(\sigma_{Y,i}, K_i, E_{0,i})$. Writing $x_i = \sigma_{Y,i} - |\sigma_i|$, the site rearranges thermally at Arrhenius rate $\Gamma_i = \exp[-E_i / T]$ (attempt rate $\tau_0^{-1} = 1$) with:
- **Soft-yield law (baseline, `S1, S2, S3, S6, S7_tens_unif`):** $E_i = K_i \max(x_i, 0)^\alpha$, $\alpha = 3/2$ (instantaneous barrier $0$ when $|\sigma_i| \ge \sigma_{Y,i}$).
- **Hybrid core-barrier + finite mechanical ceiling (`S4, S5, S7_tens_gE0c`):**
  $$E_i = \begin{cases} E_{0,i} + K_i (\sigma_{Y,i} - |\sigma_i|)^{3/2}, & |\sigma_i| < \sigma_{\rm mec}, \\ 0, & |\sigma_i| \ge \sigma_{\rm mec}. \end{cases}$$
  This combines a local cage/core barrier $E_{0,i}$ (analogous to the trap energies highlighted in `arXiv:2106.01759` and `arXiv:2603.05209v1` Sec. XIII.4) with a finite mechanical instability stress $\sigma_{\rm mec}$ beyond which a block cannot remain trapped indefinitely. In `S4`, $E_{0,i} \sim \mathrm{Exp}(\bar E_0 = 0.3)$, $\sigma_Y=1, K=1, \sigma_{\rm mec}=2.0$; in `S5`, $E_{0,i} \sim |\mathcal{N}(0, 0.4^2)|$, $\sigma_{\rm mec}=2.5$; in `S7_tens_gE0c`, $E_{0,i} \sim |\mathcal{N}(0, 0.4^2)|$, $\sigma_{\rm mec}=2.0$.

Upon yielding at site $i$, its stress resets to $\sigma_i^{\rm new} = \mathrm{sgn}(\sigma_i)(\sigma_{Y,i} - z)$ (scalar) or along the dipole direction (tensor), with **uncapped** $z \sim \frac{1}{z_0} e^{-z/z_0}$, giving $\delta\sigma = (z + |\sigma_i| - \sigma_{Y,i})\,\mathrm{sgn}(\sigma_i)$. Because $z$ is uncapped, in `S2` ($z_0=1.0$, $\sigma_Y \sim \mathrm{Exp}(0.5)$ with floor $0.05$), $z > \sigma_{Y,i}$ flips the sign of $\sigma_i^{\rm new}$ on $\approx 64\%$ of yielding events; scale-matched `S3` ($z_0 = 0.5$) reduces this overshoot. All local parameters $(\sigma_{Y,i}, K_i, E_{0,i})$ are annealed upon rearrangement unless tagged `_q` (quenched).

### 2.2 Eshelby Kernels and Controls

- **Scalar kernel (`ob_sample`):** Following Ozawa & Biroli (`arXiv:2209.08861v1` App. A–B), the rotated quadrupole kernel $G^\psi(\mathbf{r}) \propto -\cos(4(\theta-\psi))/r^2$ is sampled on a shift-free $2L\times 2L$ grid at $(2y, 2x)$ with $n_{\rm ori} = 36$ discrete angles $\psi \in [0,\pi/2)$ and normalized so $G^\psi(0) = -1$ and $\sum_{\mathbf{r}} G^\psi(\mathbf{r}) = 0$.
- **Tensorial kernel (`--unnorm_tensor`):** Following Tahaei *et al.* (`arXiv:2305.00219v2` App. A.2), the 2D incompressible Eshelby projector in Fourier space uses continuum wavevectors $q_\alpha = 2\pi n_\alpha / L$ (strictly PSD; eigenvalues $[-1, 0]$ to $10^{-15}$), with $G_{xxxx}(0)=-0.4293$, $G_{xyxy}(0)=-0.5704$, $G_{xxxy}(0)=0$.
- **Coupling modes:**
  1. `eshelby`: spatially structured Eshelby stress redistribution $\sigma_j \leftarrow \sigma_j + G^\psi(\mathbf{r}_j - \mathbf{r}_i)\,\delta\sigma$.
  2. `mf_shuffled`: exact self-term $G^\psi(0)\delta\sigma$ at yielding site $i$ plus a uniform Fisher–Yates random spatial permutation of the exact off-site propagator entries $G^\psi(\mathbf{r}\ne 0)$ across all $j\ne i$, preserving exact stress conservation ($\max |\bar\sigma| < 4\times 10^{-15}$) and the exact $r^{-2}$ kick-magnitude distribution while destroying spatial Eshelby correlations.
  3. `none`: no stress transfer to neighbors ($\sigma_j$ unchanged for $j\ne i$).
- **Exact continuous-time Gillespie/KMC:** Rates are summed with active-site thresholding (`CUT = 60.0` relative to $\min_i (E_i/T)$, error $e^{-60} \approx 8.7\times 10^{-27}$). For burn-in doubling checks (`--double_check`), a single deterministic trajectory with `--eq_events E --prod_events P` ($P \le E$) measures the disjoint windows $[E, E+P)$ and $[2E, 2E+P)$, verified bit-for-bit identical to two separate executions with `--eq_events E` and `--eq_events 2E`.

### 2.3 Observables, Fit Windows, and Units

- **Persistence $P(t)$:** Fraction of blocks with no rearrangement in an interval of length $t$ (censoring-free continuous-time survival curve). $\tau_\alpha$ solves $P(\tau_\alpha) = e^{-1}$ by log-linear interpolation.
- **KWW stretching exponent $\beta$:** Fit $P(t) = \exp[-(t/\tau_\alpha)^\beta]$ on $P \in [0.10, 0.90]$ (`beta_10_90`, unweighted nonlinear least squares, RMSE `rmse_10_90`), cross-checked against $P\in [0.05, 0.95]$ (`beta_05_95`), $P\in [0.10, 0.80]$ (`beta_10_80`), and a free 2-parameter fit (`beta_free`, `tau_free`).
- **Dynamic heterogeneity:** Peak $\chi_4^*$ of $\chi_4(t) = N(\langle p(t)^2\rangle - \langle p(t)\rangle^2)$ over uniformly spaced time origins and non-Gaussian peak $\alpha_2^*$.
- **Three tracer diffusion rules** (all using $\mathrm{MSD}(t) = 4Dt$, canceling identically against Tahaei's $\Delta^2(t)=Dt$ in all $D\tau_\alpha$ ratios):
  - **Rule 1a (`D_hop`):** One tracer per site; upon rearrangement at $i$, each tracer on $i$ hops randomly to one of its 4 nearest neighbors (Tahaei *et al.* App. B.4).
  - **Rule 1b (`D_onsite`):** Stationary mean-rate proxy $D_{\rm onsite} = \frac{1}{4}\langle \Gamma \rangle = \frac{1}{4} R_{\rm tot}/N$.
  - **Rule 2 (`D_el`, `D_tot`):** Adds 2D incompressible Eshelby far-field displacement $\mathbf{u}^\psi(\mathbf{r}) = \frac{c_u \delta\sigma}{r}\sin(2(\theta-\psi))\hat{\mathbf{e}}_r$ ($c_u = 1/\pi$). Because $\sum_{\mathbf{r}\ne 0} r^{-2} \sim 2\pi \ln L$, `D_el` carries a geometric $\ln L$ prefactor in 2D, so `D_el`/`D_tot` are compared only at fixed $L$.
- **SE breakdown metrics:** Fit $D\tau_\alpha \propto \tau_\alpha^{1-\xi}$ (fractional SE exponent $\xi$) and $D\tau_\alpha \propto T^{-h}$. Effective activation energy $E_a$ fits $\ln\tau_\alpha = E_a/T + c$, with Arrhenius curvature diagnostic `Ea_ratio` $= E_{a,\text{last pair}} / E_{a,\text{first pair}}$.
- **Equilibration & sampling diagnostics:** Direct burn-in doubling (`eq` $\to$ `2*eq` with fixed `prod`, verifying $\tau_\alpha$, $\beta$, decades, and $D\tau_\alpha$ invariance), half-split drift `max_dP_halves` $= \max_t |P_{h1}(t) - P_{h2}(t)|$, mean-stress conservation `max_sig_drift`, and diffusive MSD log-log slope `slope_hop`.

---

## 3. Code Validation & Baseline Reproduction

| Check | Result | Source |
|---|---|---|
| Pure-Python random-sequential MC vs C++ KMC (`L=16`, scalar uniform) | `T=0.15`: `MC_tau=26.14`, `KMC_tau=26.60` (**1.73%** diff), `Do*t=0.520` vs `0.506`; `T=0.12`: `MC_tau=65.71`, `KMC_tau=65.64` (**0.11%** diff), `Do*t=0.594` vs `0.598` | `data/mc_vs_kmc.json` |
| Orientation quadrature (`L=32`, uniform, `n_ori=36` vs `72`) | `T=0.025`: `tau=2.152e8, b=0.916` (`36`) vs `2.027e8, b=0.894` (`72`) (**5.8%** in $\tau_\alpha$, `0.022` in $\beta$) | screening logs |
| Scalar `ob_sample` kernel (`L=64`) | $G(0)=-1.0$, $\sum G = -5.55\times 10^{-17}$ (`psi=0,0.3`), $-5.55\times 10^{-16}$ (`psi=pi/4`); $\sum_{r\ne 0} G^2 = 0.0913$ (`psi=0`), $0.0285$ (`0.3`), $0.1903$ (`pi/4`) | `data/theory_kernel_diagnostics.txt` |
| Tensor continuum-$q$ projector (`L=64`) | Eigenvalues `[-1.0000000000000004, +1.11e-16]` (exact PSD), $G_{xxxx}(0)=-0.4293$, $G_{xyxy}(0)=-0.5704$, $G_{xxxy}(0)=0.0$ | `data/theory_kernel_diagnostics.txt` |
| Exact stress conservation | `max |mean_sig| < 8e-15`, `max_sig_drift < 9e-15` across all `eshelby` + `mf_shuffled` runs | `data/equilibrated_*.jsonl`, `data/summary.json` |
| Bit-exact `--double_check` verification (`L=16, T=0.08`) | Zero-byte diff against two separate runs with `--eq_events 10000` and `--eq_events 20000` | `tep_sim.cpp` |
| Single-event elastic variance `el_var_per_ds2` ($c_u=1/\pi$) | `L=32: 1.024e-3`, `L=64: 3.098e-4`, `L=128: 9.093e-5`, `L=256: 2.610e-5` (verifying $N\cdot\text{var} \propto \ln L$) | `data/theory_kernel_diagnostics.txt` |
| Baseline scalar uniform (`S1_unif_esh`, `L=64`, $9.13$ dec) | $\beta = 0.868\to 0.907\to 0.891$, $E_a = 0.460$, $h_{\rm hop} = 0.303$, $h_{\rm onsite} = 0.345$ (cf. $h = 0.255\pm 0.09$ derived from Tahaei *et al.* Tables 1–2) | `data/summary.json` |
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

## 5. Main $L=64$ Production Results and Equilibration Verification

### 5.1 Burn-In Doubling Verification (`1x` vs `2x` Burn-In at $L=64$)

In our initial submission, `max_eq_events` was capped at `90k–100k` at $L=64$ ($N=4096$, only $\sim 22\text{--}24$ events/site, i.e., $\sim 1.5\text{--}2\,\tau_\alpha$ at low $T$), leaving broad-disorder $L=64$ runs under-equilibrated (yielding $\tau_\alpha \approx 12.0$ at $T=0.20$ seed 1 and $1.5\times 10^3$ at $T=0.05$ in `S2`, and $\tau_\alpha = 1.78\times 10^9, \beta = 0.652$ at $T=0.055$ in `S4`). We therefore re-ran `S2_wsig05_z1_esh`, `S4_expE0c_esh`, and their random-permutation controls `S2_wsig05_z1_mf` and `S4_expE0c_mf` with `6–11×` longer explicit burn-in (`eq_events = 400k–1.1M`) and verified invariance when doubling burn-in (`2*eq_events = 800k–2.2M`) at fixed production length (`data/equilibrated_*.jsonl`).

![Burn-in doubling verification comparing original short burn-in, 1x equilibrated, and 2x doubled burn-in at L=64](figures/fig5_equilibration_doubling.png)

| Series (`L=64`) | $T$ | `eq` (`1x → 2x`) | `prod` | $\tau_\alpha$ (`1x`) | $\tau_\alpha$ (`2x`) | $\Delta\tau/\tau$ | $\beta_{10\text{--}90}$ (`1x` / `2x`) | `Dh*t` (`1x` / `2x`) | `Do*t` (`1x` / `2x`) | `sl_h` (`1x` / `2x`) |
|---|---|---|---|---|---|---|---|---|---|---|
| `S2_wsig05_z1_esh` ($n=2$) | `0.200` | `600k → 1.2M` | `600k` | `16.2±0.3` | `15.5±0.5` | `-4.2%` | `0.520` / `0.522` | `0.229` / `0.226` | `1.131` / `1.083` | `0.98` / `0.97` |
| | `0.120` | `600k → 1.2M` | `600k` | `58.3±3.9` | `59.1±0.3` | `+1.2%` | `0.562` / `0.559` | `0.314` / `0.310` | `1.900` / `1.902` | `0.96` / `0.96` |
| | `0.080` | `800k → 1.6M` | `800k` | `243±1.5` | `227±5.3` | `-6.6%` | `0.649` / `0.645` | `0.399` / `0.401` | `2.775` / `2.769` | `0.97` / `0.98` |
| | `0.050` | `1.0M → 2.0M` | `1.0M` | `2.99±0.41×10³` | `3.06±0.15×10³` | `+2.3%` | `0.741` / `0.730` | `0.494` / `0.477` | `3.788` / `3.757` | `0.96` / `0.93` |
| **`S2_esh` summary** | `0.20→0.05` | `1x` vs `2x` | — | **`2.27` dec** | **`2.30` dec** | — | **`0.520→0.741`** / `0.522→0.730` | **`2.16±0.06×`** / `2.11±0.09×` | **`3.35±0.15×`** / `3.47±0.08×` | `0.96–0.98` / `0.93–0.98` |
| `S4_expE0c_esh` ($n=2$) | `0.250` | `500k → 1.0M` | `500k` | `99.0±0.6` | `97.8±1.8` | `-1.2%` | `0.637` / `0.639` | `0.205` / `0.202` | `0.848` / `0.844` | `0.97` / `0.97` |
| | `0.150` | `600k → 1.2M` | `600k` | `3.50±0.10×10³` | `3.45±0.01×10³` | `-1.4%` | `0.626` / `0.623` | `0.261` / `0.262` | `1.785` / `1.751` | `0.97` / `0.96` |
| | `0.090` | `800k → 1.6M` | `700k` | `8.10±0.13×10⁵` | `8.17±0.21×10⁵` | `+0.9%` | `0.655` / `0.659` | `0.337` / `0.344` | `3.051` / `3.098` | `0.99` / `0.99` |
| | `0.055` | `1.1M → 2.2M` | `900k` | `3.27±0.09×10⁹` | `3.04±0.17×10⁹` | `-7.1%` | `0.693` / `0.695` | `0.415` / `0.400` | `4.175` / `3.984` | `0.96` / `0.97` |
| **`S4_esh` summary** | `0.25→0.055` | `1x` vs `2x` | — | **`7.52` dec** | **`7.49` dec** | — | **`0.626–0.693`** / `0.623–0.695` | **`2.02±0.03×`** / `1.98±0.02×` | **`4.93±0.13×`** / `4.72±0.06×` | `0.96–0.99` / `0.96–0.99` |
| `S2_wsig05_z1_mf` (endpts*) | `0.200` | `400k → 800k` | `300k` | `9.53±0.05` | `10.5` ($n=1$) | `+10.6%` | `0.561` / `0.554` | `0.179` / `0.177` | `0.789` / `0.854` | `0.94` / `0.93` |
| | `0.050` | `700k → 1.4M` | `400k` | `94.9±4.8` | `93.5` ($n=1$) | `-1.5%` | `0.658` / `0.651` | `0.204` / `0.209` | `1.578` / `1.526` | `0.96` / `0.92` |
| `S4_expE0c_mf` (endpts*) | `0.250` | `400k → 800k` | `300k` | `83.1±1.9` | `85.3` ($n=1$) | `+2.6%` | `0.652` / `0.652` | `0.185` / `0.188` | `0.776` / `0.792` | `0.96` / `0.96` |
| | `0.055` | `600k → 1.2M` | `400k` | `4.92±0.01×10⁸` | `4.43×10⁸` ($n=1$) | `-9.9%` | `0.680` / `0.683` | `0.246` / `0.238` | `2.865` / `2.748` | `0.96` / `0.96` |

*\*Individual seed 1 values for `S2_wsig05_z1_esh` (`1x` / `2x`):* $T=0.20$: $\tau_\alpha = 15.8$ / $15.0$; $T=0.05$: $\tau_\alpha = 2.57\times 10^3$ / $3.21\times 10^3$ (seed 2: $3.40\times 10^3$ / $2.91\times 10^3$). Notice three important consequences of proper equilibration:
1. **No systematic drift upon burn-in doubling** in `S2_wsig05_z1_esh` or `S4_expE0c_esh`: every temperature matches within statistical error across $\tau_\alpha$, $\beta$, $D_{\rm hop}\tau_\alpha$, and $D_{\rm onsite}\tau_\alpha$, and `S4_expE0c_esh` at $L=64, T=0.055$ (`3.27e9, b=0.693`) now agrees closely with `LONG_S4_expE0c_L32` (`3.28e9, b=0.688`).
2. **Diffusive hopping slopes achieved:** Longer production windows raise `slope_hop` to **`0.96–0.99`**, eliminating the earlier subdiffusive low-$T$ bias so fitted and direct endpoint `MSD/(4t)*tau` ratios now closely agree (`S2`: `2.16×` vs `1.98×`; `S4`: `2.02×` vs `1.97×`).
3. **Earlier large $\chi_4^*$ peaks in `S4`/`S2` were partly non-stationary drift artifacts:** Once equilibrated, $\chi_4^*$ drops from `49.8` to `10.7` in `S2` ($T=0.05$) and from `26.6` to `6.3` in `S4` ($T=0.055$, matching `LONG_S4_L32`'s `3.7`).

**Series NOT shown to be equilibrated at $L=64$:** `S5_gE0c_esh`, `S5_gE0c_mf`, `S7_tens_gE0c`, `S3_wsig05_z05_esh`, `S3_wsig05_z05_mf`, `S6_gsig07_esh`, `S6_lnK10_esh`, and `S2_wsig05_z1_esh` at $T\le 0.032$ were not re-run with full burn-in doubling at $L=64$ and are explicitly tagged as **not shown to be equilibrated at $L=64$** below. Diagnostic single-seed multi-window probes confirm that `S5_gE0c_esh` at $T=0.035$ shifts from the short-burn-in $\tau_\alpha=6.26\times 10^{12}, \beta=0.661, \chi_4^*=35.7$ to a plateau around $\tau_\alpha\approx 1.0\text{--}1.2\times 10^{13}, \beta\approx 0.688, D_{\rm onsite}\tau_\alpha\approx 2.86, \chi_4^*\approx 4.5$ by `eq = 500k`, whereas tensorial `S7_tens_gE0c` at $T=0.05$ is still climbing steadily at `eq = 1.0M` ($\tau_\alpha: 4.3\times 10^{10}\to 1.1\times 10^{11}\to 1.6\times 10^{11}\to 2.8\times 10^{11}$).

### 5.2 Persistence Collapse, $\beta$, SE Decoupling, and $\chi_4^*$ at $L=64$

![Persistence collapse for baseline, equilibrated Weibull yield, and equilibrated hybrid core-barrier+ceiling models](figures/fig1_persistence_collapse.png)

![Stretching exponent, hopping and on-site SE decoupling, and dynamic susceptibility across L=64 series](figures/fig2_beta_SE_chi4.png)

| Series (`L=64`) | Eq. status | $T$ range | dec($\tau_\alpha$) | $\beta_{10\text{--}90}$ (hi $\to$ lo) | `rmse` range | $\chi_4^*$ (hi $\to$ lo) | $\sigma_{\rm rms}$ | $D_{\rm hop}\tau_\alpha$ growth ($\xi$, $h$) | $D_{\rm onsite}\tau_\alpha$ growth ($\xi$, $h$) | $D_{\rm tot}\tau_\alpha$ growth ($\xi$) | $E_a$ (`Ea_rat`) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `S1_unif_esh` (scalar base) | Half-split checked | `0.10→0.018` | `9.13` | `0.868 → 0.907 → 0.891` | `0.0011–0.0044` | `2.2 → 46.7` | `0.32–0.22` | `1.70±0.03×` (`0.976`, `0.303`) | `1.80±0.08×` (`0.974`, `0.345`) | `1.67±0.30×` (`0.976`) | `0.460` (`0.92`) |
| `S7_tens_unif` (tensor base) | Half-split checked | `0.05→0.015` | `9.98` | `0.928 → 0.895` | `0.0012–0.0021` | `3.6 → 57.6` | `0.44–0.43` | `1.24±0.05×` (`0.990`, `0.189`) | `1.26±0.08×` (`0.990`, `0.212`) | `1.14±0.03×` (`0.993`) | `0.493` (`0.95`) |
| **`S2_wsig05_z1_esh`** ($T\ge 0.05$) | **Doubling verified** | `0.20→0.05` | **`2.27`** | **`0.520 → 0.741`** | `0.0031–0.0151` | `0.8 → 10.7` | `0.98–0.78` | **`2.16±0.06×`** (`0.857`, `0.557`) | **`3.35±0.15×`** (`0.776`, `0.878`) | **`2.54±0.27×`** (`0.822`) | `0.346` (`0.87`) |
| **`S4_expE0c_esh`** (Exp $E_0$+ceil) | **Doubling verified** | `0.25→0.055` | **`7.52`** | **`0.637 → 0.626 → 0.693`** | `0.0024–0.0164` | `0.4 → 6.3` | `0.64–0.68` | **`2.02±0.03×`** (`0.960`, `0.469`) | **`4.93±0.13×`** (`0.913`, `1.054`) | **`4.80±0.49×`** (`0.915`) | `1.215` (`0.88`) |
| `S3_wsig05_z05_esh` ($z_0=0.5$) | *Not shown eq.* | `0.30→0.10` | `3.76` | `0.495 → 0.637 → 0.608` | `0.0037–0.0188` | `11.8 → 89.1` | `0.64–0.62` | `1.57±0.53×` (`0.947`, `0.436`) | `2.61±0.83×` (`0.892`, `0.886`) | `2.98±1.17×` (`0.881`) | `1.298` (`0.89`) |
| `S5_gE0c_esh` (Gauss $E_0$+ceil) | *Not shown eq.* | `0.25→0.035` | `11.10` | `0.758 → 0.661` | `0.0071–0.0164` | `0.6 → 35.7` | `0.61–0.65` | `1.45±0.03×` (`0.985`, `0.190`) | `4.53±0.12×` (`0.944`, `0.767`) | `2.53±0.04×` (`0.964`) | `1.038` (`0.92`) |
| `S7_tens_gE0c` (Tensor $E_0$+ceil) | *Not eq. at low $T$* | `0.25→0.05` | `8.42` | `0.754 → 0.612` | `0.0129–0.0173` | `0.7 → 41.9` | `0.50–0.48` | `1.35±0.06×` (`0.983`, `0.192`) | `4.42±0.14×` (`0.927`, `0.924`) | `2.08±0.38×` (`0.965`) | `1.208` (`0.90`) |
| `S6_gsig07_esh` (soft Gauss $\sigma_Y$) | *Not shown eq.* | `0.20→0.04` | `11.85` | `0.746 → 0.780 → 0.774` | `0.0018–0.0047` | `3.5 → 74.8` | `0.58–0.54` | `1.71×` (`0.980`, `0.349`) | `1.88×` (`0.978`, `0.405`) | `2.66×` (`0.967`) | `1.363` (`0.95`) |
| `S6_lnK10_esh` (soft Lognorm $K$) | *Not shown eq.* | `0.25→0.04` | `6.26` | `0.688 → 0.865 → 0.833` | `0.0030–0.0055` | `0.9 → 46.9` | `0.49–0.32` | `2.04×` (`0.954`, `0.387`) | `2.75×` (`0.935`, `0.546`) | `2.27×` (`0.947`) | `0.685` (`0.94`) |

- **Lower-$T$ `S2_wsig05_z1_esh` outliers ($T\le 0.032$, short burn-in, not shown equilibrated):** At $L=64, T=0.032$ and $0.022$, the short-burn-in runs exhibit finite-size avalanche bursts (`b=0.937±0.027` and `1.024±0.272`, `rmse=0.033–0.042`). An exploratory single-seed $L=128, T=0.032$ run (`eq=180k, prod=650k`, short per-site burn-in) gives `beta_10_90 = 0.562` (`rmse = 0.0105`, `tau = 1.13e4`).
- **KWW fit-window sensitivity:** Across equilibrated `S2` and `S4` (as well as `S1`), `beta_05_95`, `beta_10_90`, `beta_10_80`, and `beta_free` agree within `0.001–0.015` (RMSE drops to `0.0024–0.0036` at the lowest $T$).
- **Direct endpoint `MSD/(4t)*tau` audit (seed 1, from `curves/*_MSD.csv`):**
  | Series (`L=64, s=1`) | `tmax/τ` (hi → lo) | `slope_hop` | Fitted `Dh*t` ratio | Endpoint `Dh*t` ratio | `LONG_L32` diffusive `Dh*t` | Endpoint `Dt*t` ratio |
  |---|---|---|---|---|---|---|
  | `S1_unif_esh` (`0.10→0.018`) | `19.5 → 16.2` | `1.01→0.96` | `1.70×` | `1.59×` | — | `2.02×` |
  | **`S2_wsig05_z1_esh` (`0.20→0.05`, `1x` eq.)** | `16.3 → 8.4` | `0.99→0.95` | **`2.16×`** | **`1.98×`** | `1.20×` (`0.08→0.05`) | **`2.53×`** |
  | `S2_wsig05_z1_esh` (`0.20→0.05`, `2x` eq.) | `17.3 → 8.2` | `0.97→0.90` | `2.11×` | `2.01×` | — | `3.77×` |
  | **`S4_expE0c_esh` (`0.25→0.055`, `1x` eq.)** | `18.0 → 6.8` | `0.98→0.96` | **`2.02×`** | **`1.97×`** | `1.58×` (`0.15→0.055`) | **`5.51×`** |
  | `S4_expE0c_esh` (`0.25→0.055`, `2x` eq.) | `18.2 → 6.8` | `0.98→0.97` | `1.98×` | `1.99×` | — | `4.13×` |
  | `S5_gE0c_esh` (`0.25→0.035`, short burn-in) | `10.0 → 3.6` | `0.97→0.73` | `1.45×` | `1.16×` | `1.11×` (`0.16→0.055`) | `2.10×` |
  | `S7_tens_unif` (`0.05→0.015`) | `9.3 → 8.0` | `0.98→0.96` | `1.24×` | `1.18×` | — | `1.11×` |
  | `S7_tens_gE0c` (`0.25→0.05`, short burn-in) | `8.6 → 2.4` | `0.94→0.68` | `1.35×` | `1.11×` | `1.09×` (`0.15→0.07`) | `2.62×` |
- **Elastic back-stress screening (`D_el / D_el_theory`):** Scalar models show moderate anti-correlation screening (`0.41–0.77`), while tensorial models exhibit much larger screening (`0.18–0.32`), keeping $D_{\rm tot}\tau_\alpha$ closer to $D_{\rm hop}\tau_\alpha$.

### 5.3 Matched-Range Eshelby vs Mean-Field (`mf_shuffled`) vs Non-Interacting (`none`) Controls

![Controls comparing Eshelby, mean-field shuffled, and non-interacting models](figures/fig3_controls_eshelby_vs_mf_none.png)

| Matched comparison (`L=64`) | Coupling | dec($\tau_\alpha$) | $\beta_{10\text{--}90}$ | $D_{\rm hop}\tau_\alpha$ growth ($h$) | $D_{\rm onsite}\tau_\alpha$ growth ($h$) | $D_{\rm tot}\tau_\alpha$ growth |
|---|---|---|---|---|---|---|
| `S1_unif` (`0.10→0.04`) | `eshelby` | `3.11` | `0.868 → 0.900` | `1.31±0.01×` (`0.298`) | `1.47±0.01×` (`0.425`) | `1.26±0.07×` |
| | `mf_shuffled` | `2.12` | `0.898 → 0.948` | `1.01±0.02×` (`0.011`) | `1.16±0.04×` (`0.166`) | `1.09±0.03×` |
| | `none`* | `6.43` | `0.752 → 0.754` | `1.13±0.02×` (`0.131`) | `2.40±0.03×` (`0.957`) | `2.53±0.34×` |
| **`S2_wsig05_z1`** (`0.20→0.05`, **eq.**) | **`eshelby`** | **`2.27`** | **`0.520 → 0.741`** | **`2.16±0.06×`** (`0.557`) | **`3.35±0.15×`** (`0.878`) | **`2.54±0.27×`** |
| | `mf_shuffled` (**eq.**) | `1.00` | `0.561 → 0.658` | `1.14±0.01×` (`0.093`) | `2.00±0.08×` (`0.500`) | `1.70±0.13×` |
| | `none` (`L=32`) | — | never equilibrates | — | — | — |
| **`S4_expE0c`** (`0.25→0.055`, **eq.**) | **`eshelby`** | **`7.52`** | **`0.637 → 0.693`** | **`2.02±0.03×`** (`0.469`) | **`4.93±0.13×`** (`1.054`) | **`4.80±0.49×`** |
| | `mf_shuffled` (**eq.**) | `6.77` | `0.652 → 0.680` | `1.33±0.02×` (`0.192`) | `3.69±0.08×` (`0.872`) | `3.45±0.95×` |
| | `none` (`T>0.30` only) | — | diverges at $T=0.30$ | — | — | — |
| `S5_gE0c` (`0.25→0.055`, *short burn-in*) | `eshelby` | `6.50` | `0.758 → 0.696` | `1.26±0.03×` (`0.160`) | `3.41±0.06×` (`0.809`) | `3.20±0.27×` |
| | `mf_shuffled` | `5.99` | `0.774 → 0.668` | `1.05±0.01×` (`0.027`) | `2.95±0.13×` (`0.714`) | `2.51±0.17×` |
| `S5_gE0c` (`0.25→0.16`, *short burn-in*) | `eshelby` | `1.09` | `0.758 → 0.727` | `1.02±0.03×` (`0.051`) | `1.52±0.03×` (`0.932`) | `1.35±0.08×` |
| | `none` | `1.76` | `0.596 → 0.557` | `1.35±0.02×` (`0.665`) | `2.80±0.04×` (`2.307`) | `2.62±0.24×` |

*\*Note:* In `S4_expE0c_none`, equilibrium exists only for $T > T_g^{\rm trap} = 0.30$ ($T=0.60\to 0.36$: $\beta=0.782\to 0.564$, $D_{\rm onsite}\tau_\alpha = 0.370\to 0.864$, matching `data/theory_kernel_diagnostics.txt`).

**Mechanistic conclusion from the equilibrated permutation controls:**
- In **pure-Eshelby Weibull `S2`**, spatial Eshelby facilitation is essential: equilibrated `mf_shuffled` slows down by only $1.00$ dec (`tau: 9.53 -> 94.9` vs Eshelby `16.2 -> 2989`) and yields only `1.14×` in $D_{\rm hop}\tau_\alpha$ (vs Eshelby `2.16×`) and `2.00×` in $D_{\rm onsite}\tau_\alpha$ (vs Eshelby `3.35×`).
- In **hybrid core-barrier + ceiling `S4`**, any conserved stress redistribution plus $\sigma_{\rm mec}$ (including equilibrated `mf_shuffled`, which relaxes $6.7\times$ faster than Eshelby at $T=0.055$: $4.92\times 10^8$ vs $3.27\times 10^9$) restores ergodicity $5.5\times$ below $T_g^{\rm trap}=0.30$. Heavy-tailed $r^{-2}$ kick magnitudes plus $\sigma_{\rm mec}$ alone generate **69% of excess `D_onsite*tau` growth** ($(3.69-1)/(4.93-1)$) and **65% of excess `D_tot*tau` growth** ($(3.45-1)/(4.80-1)$), while spatial Eshelby correlations produce the extra $6.7\times$ slowdown and boost `D_hop*tau` from `1.33×` to `2.02×` ($h$: `0.192` to `0.469`).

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

Without a mechanical yield ceiling, deep core barriers $E_{0,i}$ trap sites while absorbing Eshelby kicks, causing an unbounded stress random walk ($\sigma_{\rm rms} \propto \sqrt{t_{\rm eq}}$) and continuous aging. Imposing $\sigma_{\rm mec}$ eliminates aging across a $60\times$ range in equilibration duration.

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

Note how closely the equilibrated $L=64$ runs in Sec. 5.1 now match `LONG_S2_wsig05_L32` (`T=0.08`: `234, b=0.645` vs `243, b=0.649`; `T=0.05`: `2.50e3, b=0.738` vs `2.99e3, b=0.741`) and `LONG_S4_expE0c_L32` (`T=0.15`: `3.41e3, b=0.628` vs `3.50e3, b=0.626`; `T=0.055`: `3.28e9, b=0.688` vs `3.27e9, b=0.693`).

### 6.3 Finite-Size Scaling ($L = 16, 32, 64, 128$, Fixed-Budget Legacy Series)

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

*\*Important caveats on large-$L$ behavior:*
1. **Unresolved $L$-dependence at $L=128$:** In this fixed-event-budget FSS table, $\tau_\alpha$, $\beta$, and $D_{\rm onsite}\tau_\alpha$ are still changing between $L=64$ and $L=128$ (and the $L=64$ and $L=128$ FSS entries used only `100k–180k` burn-in events, i.e., `24` and `9–11` events/site respectively, so finite-size effects and under-equilibration are confounded at $L=128$, as confirmed by comparing `FSS_wsig05_T008` $L=64$ [`143`] and `FSS_expE0c_T015` $L=64$ [`2898`] against the equilibrated Sec. 5.1 values [`243` and `3501`]). Accordingly, we do **not** claim large-$L$ convergence; all main claims are restricted to $L=64$.
2. **Short `T_win/tau_alpha` at $L=128$:** The fixed event budgets (`420k–600k`) yielded `T_win/tau_alpha = 5.6–6.6` (`dP=n/a`), inflating $\chi_4^*$. Properly equilibrated multi-seed $L\ge 128$ scaling remains open.

---

## 7. Summary of $L=32$ Screening Campaign (Why Alternatives Failed)

Before finalizing `S1–S7`, we screened 292 runs at $L=32$:

| Variant family ($L=32$) | Observed $\beta_{10\text{--}90}$ | Outcome / Reason excluded from main claims |
|---|---|---|
| `gsig_0.4`, `lnK_0.6`, `lnK_1.0`, `lnK_1.5`, `bimod_soft`, `bimod_hard`, `bimE0h_0.8_0.25`, `bimsig_1.8/2.2`, `unif_a2`, `unif_z0_0.3`, `expE0_soft_0.3`, `gE0_soft_0.4` | `0.65–0.89 → 0.74–0.95` | Soft/bounded disorder re-enters toward $\beta\approx 0.8\text{--}0.93$ at low $T$ under stress diffusion |
| `gsig_q_0.5`, `lnK_q_0.8`, `gE0_q_0.4` (quenched) | `0.63–0.64`, `0.69–0.73`, `0.83–0.87` | Quenched $\sigma_Y$/$K$ keeps $\beta\approx 0.63\text{--}0.73$, but `Do*t` only `1.21–1.96` (weak decoupling) |
| `expE0_hard_0.3`, `gE0_hard_0.4`, `gE0_hard_0.8` (uncapped) | `0.75 → 0.40` | **Excluded:** unbounded stress random walk & aging (`std_sig → 4.47`, Sec. 6.1) |
| `gE0h_0.4_rho{0.4,0.7,0.85}`, `bimE0h_rho08`, `wsig_p05_k1_rho` | `0.77–0.89` | **Excluded:** neighbor-averaged redraw shrinks variance by CLT and biases draws toward fast sites |
| `gE0h_0.4_pf{0.03,0.25,1}`, `expE0h_0.3_pf025` | `0.80–0.89` | Local facilitation penalty raised $\beta$ back toward exponential |
| `wsig_k0.7`, `wsig_k1.0`, `wsig05_k0.8`, `tens_wsig05_k1` (at low $T$) | `0.40–0.70` then arrest | Heavy high-$\sigma_Y$ tails arrest at fixed budget without floor/`z0` matching |

---

## 8. Limitations and Open Questions

1. **Arrhenius vs super-Arrhenius $\tau_\alpha(T)$:** All stationary models tested (`S2, S4` equilibrated at $L=64$; `LONG_*` at $L=32$) exhibit nearly Arrhenius activation (`Ea_ratio = 0.87–0.88` at $L=64$; `0.96–1.01` at $L=32$), rather than super-Arrhenius Angell curvature.
2. **Modest hopping-tracer decoupling:** Even after full equilibration into the diffusive regime (`slope_hop = 0.96–0.99`), mobile hopping-tracer $D_{\rm hop}\tau_\alpha$ grows only $2.16\pm 0.06\times$ (endpoint $1.98\times$, $\xi_{\rm hop} = 0.857$) over $2.27$ dec in `S2` and $2.02\pm 0.03\times$ (endpoint $1.97\times$, $\xi_{\rm hop} = 0.960$) over $7.52$ dec in `S4`. In `S4`, the equilibrated random-permutation control shows that conserved $r^{-2}$ kicks plus $\sigma_{\rm mec}$ already account for $69\%$ of excess $D_{\rm onsite}\tau_\alpha$ growth (`3.69×` vs `4.93×`) and $65\%$ of excess $D_{\rm tot}\tau_\alpha$ growth (`3.45×` vs `4.80×`).
3. **2D geometric $\ln L$ in $D_{\rm el}$:** Elastic displacement diffusion $D_{\rm el}$ in 2D carries a $\ln L$ prefactor, so absolute `D_tot*tau` values cannot be extrapolated to $L\to\infty$ without a cutoff or 3D ($r^{-4}$ converges).
4. **Large-$L$ ($L\ge 128$), 3D, and non-equilibrated auxiliary series:** Finite-size scaling at $L=128$ was run with short per-site burn-in (`9–11` ev/site) and still shows $\tau_\alpha$ and $\beta$ changing; auxiliary $L=64$ series (`S3`, `S5`, `S6`, `S7_tens_gE0c`, `S2` at $T\le 0.032$) have not been shown to be equilibrated by burn-in doubling at $L=64$. Equilibrated $L\ge 128$ and 3D studies remain open.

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

Reproduce the equilibrated $L=64$ runs (`S2_esh`, `S4_esh`, `S2_mf`, `S4_mf`, including `1x` and `2x` doubled burn-in), validation, summary, and figures:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  bash run_all.sh
```

(Set `RUN_LEGACY_BATCHES=1` to also rerun the legacy baseline, FSS, long-$L=32$, and aging batches.)

Fast verification from the saved JSONL and summary files (~10 s on 1 CPU core):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  bash -c '
    g++ -O3 -std=c++17 -march=native tep_sim.cpp -o tep_sim_v2
    python3 theory_and_validate.py > data/theory_kernel_diagnostics.txt
    python3 mc_cross_check.py --bin ./tep_sim_v2 --out data/mc_vs_kmc.json
    python3 build_summary.py
    python3 make_figures.py
  '
```

*(Output files: `data/equilibrated_{S2_esh,S4_esh,S2_mf,S4_mf}.jsonl` [52 equilibrated/doubling runs], `data/summary_original.json` [207 legacy runs], `data/curves/`, `data/summary.json`, `data/summary_tables.txt`, `data/mc_vs_kmc.json`, `data/theory_kernel_diagnostics.txt`, `figures/fig{1..5}_*.png`.)*
