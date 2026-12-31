# PC-004967: Kernel-Corrected Assessment of Stretched Relaxation and Weak Stokes–Einstein Decoupling in 2D Scalar Thermal Elasto-Plastic Models

**Verdict:** `partial` (after correcting the 2D scalar Eshelby propagator from legacy point sampling `ob_sample` to the four-site fine-grid average `ob_avg` of Ozawa & Biroli [PRL **130**, 138201, 2023, App. B], the earlier $z_0=1$ headline claims at $L=64$ do not survive: at $z_0=1$ with uncapped stress drops and $G(0)=-1$, both the uniform baseline `S1` and the Weibull yield-threshold model `S2` are athermally fluidized, and the exponential core-barrier + ceiling model `S4` remains nearly exponential [$\beta \approx 0.87\to 0.83$] with weak hopping-tracer decoupling [$D_{\rm hop}\tau_\alpha$ grows $1.51\times$ over $3.02$ dec on $T=0.25\to 0.055$, or $1.85\times$ over $7.47$ dec down to $T=0.025$]; reducing $z_0$ below the analytical variance-balance fluidization threshold $z_{0,c}^{\rm MF}=\sigma_Y/(1+S_2)\approx 0.691\,\sigma_Y$ restores glassy slowing in the uniform baseline [$z_0=0.5$, $\beta\approx 0.85\text{--}0.92$] and partially recovers stretched relaxation in broad-disorder models at $L=64$ [$\beta\approx 0.66\to 0.70$ in `S4` at $z_0=0.5$ over $6.72$ dec; $\beta\approx 0.55\to 0.75$ in `S2` at $z_0=0.3$ over $3.49$ dec], while diffusive hopping-tracer decoupling remains weak [$1.51\text{--}1.70\times$, $\xi_{\rm hop}\approx 0.95\text{--}0.97$], and in `S4` the stress-conserving random-permutation control reproduces virtually identical stretching [$\beta\approx 0.66\to 0.71$] and $79\%$ of excess on-site rate growth; all claims remain $L=64$-limited and nearly Arrhenius).

---

## 1. Executive Summary

In quiescent 2D thermal elasto-plastic (TEP) models (Ozawa & Biroli, *Phys. Rev. Lett.* **130**, 138201, 2023 [`arXiv:2209.08861v1`]; Tahaei *et al.*, *Phys. Rev. X* **13**, 031034, 2023 [`arXiv:2305.00219v2`]), uniform block parameters yield nearly exponential persistence ($\beta \approx 0.85\text{--}0.93$) and weak Stokes–Einstein (SE) decoupling. Problem **PC-004967** (following Pica Ciamarra, Dyre, Lerner, & Wyart, `arXiv:2603.05209v1` Sec. XIII.4) asks whether physically motivated modifications retaining stress-mediated Eshelby interactions can produce both stretched structural relaxation and substantial $D\tau_\alpha$ growth.

Our previous submission contained a discretization error in the 2D scalar Eshelby kernel (`kmode=ob_sample`): after inverse Fourier transforming on the $2L\times 2L$ fine grid, it kept only the single point $(2y, 2x)$ rather than averaging the four fine-grid sites $(2y+a, 2x+b)$ ($a,b\in\{0,1\}$) belonging to each coarse lattice site as specified in Appendix B of Ozawa & Biroli (`arXiv:2209.08861v1`). Normalizing $G(0)=-1$ after point sampling suppressed off-site stress coupling severely and anisotropically: $S_2(\psi)=\sum_{\mathbf{r}\neq 0} G^\psi(\mathbf{r})^2$ varied by $9\times$ with orientation from $0.0215$ to $0.1903$ (mean $0.0766$), compared with the nearly isotropic $0.4226$ to $0.4797$ (mean $0.4479$, close to the continuum 2D Eshelby value $0.50$ and the projected tensorial value $0.4734$) for the four-site average `ob_avg`.

We have corrected the default scalar kernel in `tep_sim.cpp` to `ob_avg`, re-validated against independent Python random-sequential Monte Carlo (`mc_cross_check.py`), and executed **135 new equilibrated and burn-in-doubled $L=64$ runs** (`data/ob_avg_*.jsonl`) covering all headline models plus matching uniform and stress-conserving random-permutation (`mf_shuffled`) controls. What survives with the corrected kernel is strictly narrower than previously claimed:

1. **Original $z_0=1.0$ (uncapped $z$) parameterizations under the corrected `ob_avg` kernel ($L=64$):**
   - **Analytical fluidization threshold:** With $G(0)=-1$ and uncapped $z\sim \mathrm{Exp}(z_0)$, mean-field stress-variance balance at $|\sigma_*|=\sigma_Y$ requires $z_0/\sigma_Y < z_{0,c}^{\rm MF} = 1/(1+S_2)$ (Sec. 2.2). Under `ob_sample` ($\langle S_2\rangle=0.0766$), $z_{0,c}^{\rm MF}=0.929$ (and spatial Eshelby anti-correlations kept $z_0=1.0$ glassy), masking the instability. Under `ob_avg` ($\langle S_2\rangle=0.4479$), $z_{0,c}^{\rm MF}=0.691$ (numerically $z_{0,c}^{\rm esh}\approx 0.92 < 1.0$), so $z_0=1.0$ with $G(0)=-1$ and uncapped $z$ lies **above the athermal fluidization threshold**.
   - **Uniform scalar baseline (`S1_avg_z1_esh`, $T=0.10\to 0.025$):** Fluidized rather than glassy: $\tau_\alpha = 3.22\pm 0.02 \to 6.49\pm 0.02$ ($0.30$ dec; doubled burn-in $-1.5\%,-1.6\%$), $\beta = 0.970\to 0.916$, $\sigma_{\rm rms}=0.994\to 0.821$, $D_{\rm hop}\tau_\alpha$ grows $1.12\pm 0.01\times$, $D_{\rm onsite}\tau_\alpha$ grows $1.13\pm 0.002\times$ (matching `S1_avg_z1_mf`: $\tau_\alpha=2.78\to 4.37$, $\beta=1.006\to 0.990$, $1.00\times$ / $1.04\times$). Even at $T=0.002$ ($L=32$), $\tau_\alpha$ saturates near $14.6$.
   - **Pure-Eshelby Weibull yield-threshold (`S2_avg_z1_esh`, $\sigma_Y\sim\mathrm{Weibull}(k=1,\text{scale}=0.5)$, floor $0.05$, $z_0=1.0$, $T=0.20\to 0.05$):** Completely fluidized ($\sigma_{\rm rms}=2.01\to 1.92\gg \langle\sigma_Y\rangle=0.5$): $\tau_\alpha = 1.304\pm 0.0003 \to 1.475\pm 0.0014$ ($0.054$ dec; doubled burn-in $+0.5\%, +0.9\%$), $\beta=0.974\to 0.962$ (`2x`: $0.975\to 0.961$), $D_{\rm hop}\tau_\alpha$ grows $0.985\pm 0.016\times$ (endpoint $0.97\times$), $D_{\rm onsite}\tau_\alpha$ grows $1.014\pm 0.003\times$ (matching `S2_avg_z1_mf`: $\tau_\alpha=1.289\to 1.443$, $\beta=0.978\to 0.971$). The phase-filtered `ob_sym` option ($S_2\in[0.068,0.412]$) similarly yields minimal slowing ($\tau_\alpha=2.21\to 4.31$, $\beta=0.813\to 0.707$). **Nothing from the previous `S2` ($z_0=1$) claim survives.**
   - **Hybrid exponential core-barrier + mechanical ceiling (`S4_avg_z1_esh`, $E_0\sim\mathrm{Exp}(0.3)$, $\sigma_{\rm mec}=2.0$, $z_0=1.0$):** Stronger stress kicks ($\sigma_{\rm rms}=0.953\to 0.753$) drive sites into $\sigma_{\rm mec}=2.0$ far more often. On the original $T=0.25\to 0.055$ window, $\tau_\alpha$ drops from $7.52$ dec to **$3.02$ dec** ($9.04\pm 0.03 \to 9.51\pm 1.4\times 10^3$; seed 1: $9.01\to 8.07\times 10^3$; doubled burn-in $+2.4\%,+4.8\%$), persistence becomes **nearly exponential** ($\beta = 0.867\to 0.830$, `2x`: $0.862\to 0.841$), $D_{\rm hop}\tau_\alpha$ grows **$1.51\pm 0.02\times$** (endpoint $1.42\times$, `2x` $1.53\times$, `slope_hop=0.95–1.00`), and $D_{\rm onsite}\tau_\alpha$ grows **$1.89\pm 0.03\times$** (vs `S4_avg_z1_mf` over $2.20$ dec: $\beta=0.898\to 0.866$, `Dh*t` $1.10\pm 0.05\times$, `Do*t` $1.39\pm 0.01\times$). Cooling further to $T=0.025$ spans **$7.47$ dec** ($\tau_\alpha=9.04\to 2.66\pm 0.42\times 10^8$; `2x`: $2.47\pm 0.39\times 10^8$, $-7.0\%$), yet $\beta$ remains nearly exponential (**$0.867\to 0.826\to 0.832$**, `2x`: $0.862\to 0.854$), $D_{\rm hop}\tau_\alpha$ grows **$1.85\pm 0.10\times$** ($\xi_{\rm hop}=0.966$, $h_{\rm hop}=0.271$, endpoint $1.85\times$, `2x` $1.99\times$), and $D_{\rm onsite}\tau_\alpha$ grows **$2.49\pm 0.05\times$** (vs `S4_avg_z1_mf` over $5.44$ dec: $\beta=0.898\to 0.842$, `Dh*t` $1.23\pm 0.08\times$, `Do*t` $1.74\pm 0.02\times$). This decoupling ($h_{\rm hop}=0.271$) is comparable to the uniform-model benchmark of Tahaei *et al.* ($h=0.255\pm 0.09$), and fragile-liquid stretching ($\beta\approx 0.56\text{--}0.72$) is absent.

2. **Sub-critical stress-drop glassy regime ($z_0 < z_{0,c}^{\rm MF}\sigma_Y$) under the same corrected `ob_avg` kernel ($L=64$):**
   Because $z_0=1.0$ fluidizes even the uniform baseline under `ob_avg` ($G(0)=-1$, uncapped $z$), we also test sub-critical $z_0$ values under `ob_avg` to isolate whether broad disorder produces stretching and decoupling once the baseline itself is glassy:
   - **Uniform baseline (`S1_avg_z05_esh`, $z_0=0.5$, $T=0.10\to 0.015$):** Restores glassy slowing over **$7.99$ dec** ($\tau_\alpha = 60.8\pm 0.7 \to 5.93\pm 1.1\times 10^9$; two-seed doubled burn-in at $T=0.015$: $5.67\pm 0.01\times 10^9$, $-4.3\%$), nearly exponential $\beta = 0.851\to 0.916\to 0.893$ (`2x`: $0.930$), $\sigma_{\rm rms}=0.371\to 0.280$, $D_{\rm hop}\tau_\alpha$ growth **$1.46\pm 0.03\times$** ($\xi_{\rm hop}=0.980$, endpoint $1.41\times$, `2x` $1.52\times$), and $D_{\rm onsite}\tau_\alpha$ growth **$1.85\pm 0.11\times$** (vs `S1_avg_z05_mf`, $6.07$ dec, $\beta=0.867\to 0.976\to 0.926$, `2x` $-5.3\%$: `Dh*t` $1.08\pm 0.01\times$, `Do*t` $1.38\pm 0.05\times$).
   - **Hybrid exponential core-barrier + ceiling (`S4_avg_z05_esh`, $E_0\sim\mathrm{Exp}(0.3)$, $\sigma_{\rm mec}=2.0$, $z_0=0.5$, $T=0.25\to 0.055$):** Over **$6.72$ dec** ($\tau_\alpha=72.1\pm 2.2\to 3.79\pm 0.27\times 10^8$; `2x`: $74.6\to 3.72\pm 0.15\times 10^8$, $-1.9\%$), **stretched relaxation partially survives** with **$\beta=0.658\to 0.655\to 0.702$** (`2x`: $0.652\to 0.730$), well below the uniform baseline ($\beta\approx 0.85\text{--}0.93$), **while hopping-tracer decoupling remains weak**: $D_{\rm hop}\tau_\alpha$ grows **$1.70\pm 0.04\times$** ($\xi_{\rm hop}=0.967$, endpoint $1.73\times$, `2x` $1.79\times$, `slope_hop=0.93–0.99`) and $D_{\rm onsite}\tau_\alpha$ grows **$4.08\pm 0.09\times$** (`2x`: $3.92\times$). However, the matched random-permutation control `S4_avg_z05_mf` ($6.31$ dec, `2x` at $T=0.055$: $-4.2\%$) already produces **nearly identical stretching** ($\beta=0.664\to 0.656\to 0.706$, `2x`: $0.724$) and **$79\%$ of excess $D_{\rm onsite}\tau_\alpha$ growth** ($3.42\pm 0.07\times$ vs $4.08\pm 0.09\times$), while `Dh*t` grows $1.26\pm 0.02\times$.
   - **Pure-Eshelby Weibull yield-threshold (`S2_avg_z03_esh`, $\sigma_Y\sim\mathrm{Weibull}(k=1,\text{scale}=0.5)$, floor $0.05$, $z_0=0.3$, $T=0.20\to 0.05$):** Below fluidization ($z_0/\langle\sigma_Y\rangle=0.60 < 0.691$), $\tau_\alpha$ spans **$3.49$ dec** ($46.7\pm 2.4\to 1.43\pm 0.13\times 10^5$; two-seed doubled burn-in: $+7.5\%$ at $T=0.20$, $-7.5\%$ at $T=0.05$), $\beta$ stretches at high $T$ then rises on cooling (**$0.550\to 0.750$**, `2x`: $0.550\to 0.754$), $D_{\rm hop}\tau_\alpha$ grows only **$1.51\pm 0.06\times$** ($\xi_{\rm hop}=0.954$, endpoint $1.46\times$, `2x` $1.58\times$), and $D_{\rm onsite}\tau_\alpha$ grows **$2.38\pm 0.18\times$** (vs `S2_avg_z03_mf`, $2.59$ dec, $\beta=0.559\to 0.704$: `Dh*t` $1.04\pm 0.04\times$, `Do*t` $1.72\pm 0.004\times$).

3. **Exact tensorial baseline (unaffected by the scalar fine-grid bug):** The 2D continuum-$q$ tensorial projector (`S7_tens_unif`, Tahaei *et al.* App. A.2, `proj_sumG2_over_self2 = 0.4734`) has $\beta=0.928\to 0.895$ and $D_{\rm hop}\tau_\alpha$ growth $1.24\pm 0.05\times$ over $9.98$ dec. All earlier legacy `ob_sample` scalar variants (`S3, S5, S6`, finite-size scaling, and `S7_tens_gE0c` at low $T$) are **not** relied on for any positive claim; finite-size scaling under `ob_avg` and equilibrated tensorial disorder remain open.

---

## 2. Models, Corrected Eshelby Kernel, Controls, and Observables

All simulations run in `tep_sim.cpp` (C++17, `-O3 -march=native`, exact continuous-time Gillespie/KMC with active-site cutoff `CUT = 60.0`) on an $L\times L$ periodic square lattice ($N=L^2$).

### 2.1 Dynamics and Barrier Laws

Each block $i$ carries a local scalar shear stress $\sigma_i$ ($\sum_i \sigma_i = 0$) and local parameters $(\sigma_{Y,i}, K_i, E_{0,i})$. Writing $x_i = \sigma_{Y,i} - |\sigma_i|$, block $i$ rearranges at rate $\Gamma_i = \exp(-E_i/T)$ ($\tau_0^{-1}=1$) with:
- **Soft-yield law (`S1`, `S2`):** $E_i = K_i \max(x_i, 0)^{3/2}$ ($K_i=1$, $E_i=0$ for $|\sigma_i|\ge\sigma_{Y,i}$).
- **Hybrid core-barrier + finite mechanical ceiling (`S4`):**
  $$E_i = \begin{cases} E_{0,i} + (\sigma_{Y,i} - |\sigma_i|)^{3/2}, & |\sigma_i| < \sigma_{\rm mec}, \\ 0, & |\sigma_i| \ge \sigma_{\rm mec}, \end{cases}$$
  with $E_{0,i}\sim\mathrm{Exp}(\bar E_0=0.3)$, $\sigma_Y=1$, $\sigma_{\rm mec}=2.0$ (annealed upon yielding; the finite ceiling prevents the unbounded stress-diffusion aging documented in Sec. 6.1).

Upon yielding at site $i$, we draw uncapped $z \sim \frac{1}{z_0} e^{-z/z_0}$, compute $\delta\sigma = (z + |\sigma_i| - \sigma_{Y,i})\operatorname{sgn}(\sigma_i)$, update $\sigma_j \leftarrow \sigma_j + G^{\psi_i}(\mathbf{r}_j - \mathbf{r}_i)\,\delta\sigma$ for all $j$ (so $\sigma_i \leftarrow \operatorname{sgn}(\sigma_i)(\sigma_{Y,i} - z)$ since $G^{\psi_i}(0)=-1$), and redraw $\psi_i$ and local disorder parameters.

### 2.2 Corrected Scalar Eshelby Kernel (`ob_avg`) vs Legacy `ob_sample` and Fluidization Threshold

Following Appendix B of Ozawa & Biroli (`arXiv:2209.08861v1`), for each of $n_{\rm ori}=36$ orientations $\psi_o = \frac{\pi}{2}\frac{o}{36}$, we evaluate the rotated discrete-Laplacian Eshelby propagator on a $2L\times 2L$ fine grid:
$$\widehat{G}^{\psi}(\mathbf{q}) = -\frac{4(1-\cos q_x')(1-\cos q_y')}{(2-\cos q_x'-\cos q_y')^2}, \qquad (q_x', q_y') = R_\psi(q_x, q_y), \qquad \widehat{G}^\psi(\mathbf{0})=0,$$
invert via 2D IFFT to obtain $g_{\rm fine}(y_f, x_f)$, and **average the four fine-grid sites belonging to each coarse lattice site** (`kmode=ob_avg`, now default in `tep_sim.cpp`):
$$G^{\psi}_{\rm raw}(y, x) = \frac{1}{4}\Big[g_{\rm fine}(2y,2x) + g_{\rm fine}(2y,2x+1) + g_{\rm fine}(2y+1,2x) + g_{\rm fine}(2y+1,2x+1)\Big],$$
normalized so $G^\psi(0)=-1$ and $\sum_{\mathbf{r}} G^\psi(\mathbf{r}) = 0$ (uniform $O(10^{-16})$ zero-sum shift on $\mathbf{r}\neq 0$).

| Scalar / Tensor Kernel ($L=64, n_{\rm ori}=36$) | Raw $G(0)$ range | Off-site $S_2 = \sum_{\mathbf{r}\neq 0} G^2$ (min / mean / max) | $\max_{\mathbf{r}\neq 0}|G(\mathbf{r})|$ | MF fluidization threshold $z_{0,c}^{\rm MF} = 1/(1+\langle S_2\rangle)$ | Status |
|---|---|---|---|---|---|
| **`ob_avg` (Ozawa–Biroli App. B 4-site avg)** | `-0.1365 .. -0.1278` | **`0.4226 / 0.4479 / 0.4797`** | `0.239 .. 0.359` | **`0.691`** | **Primary corrected scalar kernel** |
| `ob_sym` (phase-filtered $\cos(q_x/2)\cos(q_y/2)$) | `-0.2312 .. -0.2079` | `0.0682 / 0.1989 / 0.4116` | `0.075 .. 0.237` | `0.834` | Kernel-sensitivity diagnostic |
| `ob_sample` (legacy single-point $(2y,2x)$) | `-0.6365 .. -0.5050` | `0.0215 / 0.0766 / 0.1903` | `0.036 .. 0.162` | `0.929` | **Legacy bug (not Ozawa–Biroli)** |
| `unrot_lxL` (unrotated $L\times L$ Laplacian) | `-0.6363` | `0.3102 / 0.3102 / 0.3102` | `0.142` | `0.763` | Reference |
| Continuum 2D Eshelby ($\widehat{G}=-\sin^2 2\phi$, $G(0)=-1$) | `-0.5000` | `0.5000` (isotropic) | — | `0.667` | Exact continuum limit |
| Tensor continuum-$q$ projector (Tahaei *et al.* App. A.2) | `-0.4293, -0.5704` | `0.4734` (projected ratio) | — | — | Exact tensorial reference |

**Analytical variance-balance fluidization threshold:** For uniform $\sigma_Y$, $G(0)=-1$, and uncapped $z\sim\mathrm{Exp}(z_0)$, a plastic event at $|\sigma_i|=\sigma_*$ changes $\sum_j \sigma_j^2$ in mean-field by $\langle(\sigma_Y-z)^2\rangle - \sigma_*^2 + S_2\langle(z+\sigma_*-\sigma_Y)^2\rangle$. Setting $\sigma_*=\sigma_Y$ (the boundary between thermally activated freezing and athermal overdriving) gives $\langle\Delta\sum_j\sigma_j^2\rangle = 2z_0[(1+S_2)z_0 - \sigma_Y]$, yielding:
$$z_{0,c}^{\rm MF} = \frac{\sigma_Y}{1 + S_2}.$$
For `ob_avg` ($\langle S_2\rangle=0.4479$), $z_{0,c}^{\rm MF}=0.691\,\sigma_Y$, and $L=32$ scans confirm that even with spatial Eshelby correlations, the uniform model fluidizes above $z_{0,c}^{\rm esh}\approx 0.92\,\sigma_Y < 1.0\,\sigma_Y$ (whereas `ob_sample` had $\langle S_2\rangle=0.0766$, hiding this threshold above $z_0=1$). Reducing $z_0$ to $0.5$ (for $\sigma_Y=1$) or $0.3$ (for $\langle\sigma_Y\rangle=0.5$) moves cleanly below $z_{0,c}^{\rm MF}$ and restores glassy slowing under `ob_avg`. (Note also that because `ob_avg` averages $(2y+a, 2x+b)$ around a point source at $(0,0)$, it shifts the coarse block center by half a fine lattice spacing, introducing local inversion asymmetry $\max|G(\mathbf{r})-G(-\mathbf{r})|=0.469$ while preserving exact $\sum G=0$ and near-isotropic $S_2\in[0.423,0.480]$.)

### 2.3 Controls and Observables

Every `eshelby` series is paired with an exact stress-conserving random-permutation control (`mf_shuffled`, which applies the exact $G^\psi(0)\delta\sigma$ locally and uniformly Fisher–Yates permutes the exact off-site propagator entries $G^\psi(\mathbf{r}\neq 0)$ across $j\neq i$, preserving $\max|\bar\sigma|<10^{-14}$ and the exact $r^{-2}$ kick-magnitude distribution while destroying spatial Eshelby correlations).

Observables follow the exact definitions of PC-004967 and Tahaei *et al.* App. B.4:
- **Persistence $P(t)$** (exact censoring-free survival curve), $\tau_\alpha$ solving $P(\tau_\alpha)=e^{-1}$, KWW fit $P(t)=\exp[-(t/\tau_\alpha)^\beta]$ on $P\in[0.10,0.90]$ (`beta_10_90`, RMSE `rmse_10_90`), cross-checked against $[0.05,0.95]$ and 2-parameter free fits.
- **Dynamic susceptibility peak $\chi_4^*$** over uniformly spaced time origins.
- **Tracer diffusion ($\mathrm{MSD}(t)=4Dt$):** Rule 1a (`D_hop`, mobile hopping tracer hopping to a random nearest neighbor upon host rearrangement; also audited by direct endpoint $\mathrm{MSD}(t_{\max})/(4t_{\max})\tau_\alpha$ from `curves/*_MSD.csv`), Rule 1b (`D_onsite` $=\frac{1}{4}\langle\Gamma\rangle$), and Rule 2 (`D_tot`, adding 2D incompressible Eshelby far-field displacement with $c_u=1/\pi$, which carries a geometric $\ln L$ prefactor in 2D and is compared only at fixed $L=64$).
- **SE breakdown metrics:** Fractional SE exponent $\xi$ from $D\tau_\alpha\propto\tau_\alpha^{1-\xi}$, power-law exponent $h$ from $D\tau_\alpha\propto T^{-h}$, and Arrhenius curvature diagnostic `Ea_ratio` $= E_{a,\text{last pair}}/E_{a,\text{first pair}}$.
- **Equilibration check (`--double_check`):** Bit-exact trajectory measurement on $[E, E+P)$ (`1x`) vs $[2E, 2E+P)$ (`2x`) at fixed production length $P$.

---

## 3. Code Validation and Kernel Verification

| Check | Result | Source |
|---|---|---|
| Independent Python random-sequential MC vs C++ Gillespie KMC (`L=16`, corrected `ob_avg`) | `z0=0.5, T=0.12`: `MC_tau=30.13` vs `KMC_tau=32.02` (**5.9%**), `Do*t=0.499` vs `0.522`; `z0=0.5, T=0.10`: `66.72` vs `62.37` (**7.0%**), `Do*t=0.606` vs `0.583`; `z0=1.0, T=0.10`: `3.23` vs `3.42` (**5.6%**), `Do*t=0.260` vs `0.266` | `data/mc_vs_kmc.json` |
| Corrected scalar `ob_avg` kernel (`L=64, 36` angles) | $G(0)=-1.0$, $\max|\sum G|=2.2\times 10^{-16}$, $S_2=\sum_{r\neq 0}G^2\in[0.4226, 0.4797]$ (mean `0.4479`), $z_{0,c}^{\rm MF}=0.6907$ | `data/theory_kernel_diagnostics.txt` |
| Exact stress conservation across all 135 `ob_avg`/`ob_sym` runs | `max_sig_drift < 1e-14` for all `eshelby` and `mf_shuffled` trajectories | `data/ob_avg_*.jsonl` |
| Tensor continuum-$q$ projector (`L=64`) | Eigenvalues `[-1.0000000000000004, +1.11e-16]`, $G_{xxxx}(0)=-0.4293$, $G_{xyxy}(0)=-0.5704$, projected off-site ratio `0.4734` | `data/theory_kernel_diagnostics.txt` |
| Zero-warning compile & bit-exact `--double_check` | Clean `-Wall -Wextra` C++17 build of `tep_sim.cpp`; identical to separate `E` and `2E` runs | `tep_sim.cpp` |

---

## 4. Published Fragile-Liquid Benchmarks (Opened Sources Only)

| System | Source (opened) | $\beta_{\rm KWW}$ | SE exponent $\xi_{\rm SE}$ ($D\propto \tau_\alpha^{-\xi}$) | $D\tau_\alpha$ / range |
|---|---|---|---|---|
| 2D R10 ($V\propto r^{-10}$) | Sengupta *et al.*, *JCP* **138**, 12A548 (2013), `arXiv:1211.0686` | $\approx 0.85 \to 0.62$ | `0.75` (Table I) | $\sim 6\times$ over $\sim 3.3$ dec |
| 3D R10 ($V\propto r^{-10}$) | Sengupta *et al.* (2013), `arXiv:1211.0686` | — | `0.752` (Table I) | $\sim 5.7\times$ over $\sim 3.6$ dec |
| 3D KA (Kob–Andersen) | Sengupta *et al.* (2013), `arXiv:1211.0686` | $\approx 0.80 \to 0.72$ | `0.83` (Table I) | $\sim 3\times$ over $\sim 3.5$ dec |
| 2D MKA | Sengupta *et al.* (2013), `arXiv:1211.0686` | — | `0.84` (Table I) | — |
| 2D / 3D polydisperse soft spheres | Scalliet, Guiselin & Berthier, *PRX* **12**, 041028 (2022), `arXiv:2207.00491` | $\approx 0.60$ (2D), $\approx 0.56$ (3D) | — | $\tau_\alpha < 10^7$ |
| Baseline 2D TEP (uniform) | Tahaei *et al.*, *PRX* **13**, 031034 (2023), `arXiv:2305.00219v2` | $\approx 1$ (nearly exp.) | Derived from Tables 1–2: $h=0.255\pm 0.09$ (scalar), $0.28\pm 0.09$ (tensor) | Modest ($\sim 1.4\text{--}1.8\times$ over $9.5$ dec, Fig. 10) |

---

## 5. Main $L=64$ Results with the Corrected `ob_avg` Kernel

### 5.1 Kernel Sensitivity: Legacy `ob_sample` vs `ob_sym` vs Corrected `ob_avg` ($z_0=1.0, L=64$)

![Kernel coupling strength vs orientation and low-T relaxation time and stretching across ob_sample, ob_sym, and ob_avg](figures/fig4_kernel_comparison.png)

| Model ($L=64, z_0=1.0$, `eshelby`) | Kernel | $S_2=\sum_{r\neq 0}G^2$ | $T$ range | $\tau_\alpha$ (hi $\to$ lo) | dec($\tau_\alpha$) | $\beta_{10\text{--}90}$ (hi $\to$ lo) | $\sigma_{\rm rms}$ | $D_{\rm hop}\tau_\alpha$ growth | $D_{\rm onsite}\tau_\alpha$ growth |
|---|---|---|---|---|---|---|---|---|---|
| `S2` Weibull $\sigma_Y$ | `ob_sample` *(legacy bug)* | `0.022–0.190` | `0.20→0.05` | `16.2 → 2.99e3` | `2.27` | `0.520 → 0.741` | `0.98→0.78` | `2.16±0.06×` | `3.35±0.15×` |
| | `ob_sym` *(diag., $n=1$)* | `0.068–0.412` | `0.20→0.05` | `2.21 → 4.31` | `0.29` | `0.813 → 0.707` | `1.29→1.15` | `1.07×` | `1.34×` |
| | **`ob_avg` (OB App. B)** | **`0.423–0.480`** | `0.20→0.05` | **`1.30 → 1.48`** | **`0.054`** | **`0.974 → 0.962`** | **`2.01→1.92`** | **`0.985±0.016×`** | **`1.014±0.003×`** |
| `S4` Exp $E_0$+ceil | `ob_sample` *(legacy bug)* | `0.022–0.190` | `0.25→0.055` | `99.0 → 3.27e9` | `7.52` | `0.637 → 0.693` | `0.64→0.68` | `2.02±0.03×` | `4.93±0.13×` |
| | `ob_sym` *(diag., $n=1$)* | `0.068–0.412` | `0.25→0.055` | `31.8 → 8.86e6` | `5.44` | `0.752 → 0.728` | `0.73→0.70` | `1.67×` | `3.05×` |
| | **`ob_avg` (OB App. B)** | **`0.423–0.480`** | `0.25→0.055` | **`9.04 → 9.51e3`** | **`3.02`** | **`0.867 → 0.830`** | **`0.95→0.75`** | **`1.51±0.02×`** | **`1.89±0.03×`** |
| | **`ob_avg` (cooled to `0.025`)** | **`0.423–0.480`** | `0.25→0.025` | **`9.04 → 2.66e8`** | **`7.47`** | **`0.867 → 0.832`** | **`0.95→0.76`** | **`1.85±0.10×`** | **`2.49±0.05×`** |

Increasing $S_2$ monotonically from `ob_sample` through `ob_sym` to `ob_avg` dramatically raises $\sigma_{\rm rms}$, fluidizing `S2` at $z_0=1$ and cutting off deep core traps via $\sigma_{\rm mec}=2.0$ in `S4` so that $\beta$ rises from $\approx 0.63\text{--}0.69$ to $\approx 0.83\text{--}0.87$.

### 5.2 Complete $L=64$ Summary Under Corrected `ob_avg` (Original $z_0=1$ and Sub-Critical $z_0=0.5, 0.3$)

![Persistence collapse for corrected ob_avg series at L=64](figures/fig1_persistence_collapse.png)

![Stretching exponent, hopping and on-site SE decoupling, and chi4 across corrected ob_avg series at L=64](figures/fig2_beta_SE_chi4.png)

| Series (`L=64`, `ob_avg` unless noted) | $z_0$ | $T$ range | dec($\tau_\alpha$) | $\beta_{10\text{--}90}$ (hi $\to$ lo) | `rmse` range | $\chi_4^*$ (hi $\to$ lo) | $\sigma_{\rm rms}$ | $D_{\rm hop}\tau_\alpha$ growth ($\xi$, $h$) | $D_{\rm onsite}\tau_\alpha$ growth ($\xi$, $h$) | $D_{\rm tot}\tau_\alpha$ growth | $E_a$ (`Ea_rat`) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `S1_avg_z1_esh` (unif., fluidized) | `1.0` | `0.10→0.025` | `0.30` | `0.970 → 0.916` | `0.0019–0.0024` | `1.4 → 3.4` | `0.99→0.82` | `1.12±0.01×` (`0.842`, `0.080`) | `1.13±0.002×` (`0.829`, `0.087`) | `1.20±0.07×` | `0.022` (`0.32`) |
| `S2_avg_z1_esh` (Weibull, fluidized) | `1.0` | `0.20→0.05` | `0.05` | `0.974 → 0.962` | `0.0042–0.0061` | `0.3 → 0.3` | `2.01→1.92` | `0.985±0.016×` (`1.128`, `-0.011`) | `1.014±0.003×` (`0.892`, `0.010`) | `0.99±0.07×` | `0.008` (`0.31`) |
| `S4_avg_z1_esh` (Exp $E_0$+ceil, orig. $T$) | `1.0` | `0.25→0.055` | `3.02` | `0.867 → 0.830` | `0.0026–0.0080` | `1.3 → 18.8` | `0.95→0.75` | `1.51±0.02×` (`0.941`, `0.275`) | `1.89±0.03×` (`0.910`, `0.428`) | `1.67±0.01×` | `0.490` (`0.92`) |
| `S4_avg_z1_esh` (Exp $E_0$+ceil, cooled) | `1.0` | `0.25→0.025` | `7.47` | `0.867 → 0.826 → 0.832` | `0.0019–0.0080` | `1.3 → 62.7` | `0.95→0.76` | `1.85±0.10×` (`0.966`, `0.271`) | `2.49±0.05×` (`0.951`, `0.394`) | `1.93±0.27×` | `0.477` (`0.91`) |
| **`S1_avg_z05_esh`** (unif., glassy base) | `0.5` | `0.10→0.015` | **`7.99`** | **`0.851 → 0.916 → 0.893`** | `0.0018–0.0056` | `1.3 → 58.7` | `0.37→0.28` | **`1.46±0.03×`** (`0.980`, `0.197`) | **`1.85±0.11×`** (`0.969`, `0.320`) | `1.49±0.10×` | `0.324` (`0.88`) |
| **`S4_avg_z05_esh`** (Exp $E_0$+ceil) | `0.5` | `0.25→0.055` | **`6.72`** | **`0.658 → 0.655 → 0.702`** | `0.0037–0.0131` | `0.5 → 8.0` | `0.67→0.73` | **`1.70±0.04×`** (`0.967`, `0.345`) | **`4.08±0.09×`** (`0.915`, `0.915`) | `3.44±0.35×` | `1.086` (`0.89`) |
| **`S2_avg_z03_esh`** (Weibull $\sigma_Y$) | `0.3` | `0.20→0.05` | **`3.49`** | **`0.550 → 0.750`** | `0.0023–0.0066` | `2.1 → 20.3` | `0.74→0.74` | **`1.51±0.06×`** (`0.954`, `0.290`) | **`2.38±0.18×`** (`0.898`, `0.612`) | `1.71±0.15×` | `0.534` (`0.92`) |
| `S7_tens_unif` *(exact tensor baseline)* | `1.0` | `0.05→0.015` | `9.98` | `0.928 → 0.895` | `0.0012–0.0021` | `3.6 → 57.6` | `0.44→0.43` | `1.24±0.05×` (`0.990`, `0.189`) | `1.26±0.08×` (`0.990`, `0.212`) | `1.14±0.03×` | `0.493` (`0.95`) |

- **KWW window robustness:** Across all corrected `ob_avg` series, `beta_10_90`, `beta_05_95`, and `beta_free` agree within `0.001–0.008` (RMSE `0.0019–0.0066` at low $T$).
- **Direct endpoint `MSD/(4t)*tau` audit (seed 1, `curves/*_MSD.csv`):**
  - `S1_avg_z1_esh`: `slope_hop=0.99–1.00`, fitted `Dh*t` `1.12×` vs endpoint `1.11×` (`2x`: `1.10×`).
  - `S2_avg_z1_esh`: `slope_hop=0.99–1.00`, fitted `Dh*t` `0.985×` vs endpoint `0.97×` (`2x`: `1.01×`).
  - `S4_avg_z1_esh` (`0.25→0.055`): `slope_hop=0.94–1.04`, fitted `Dh*t` `1.51×` vs endpoint `1.42×` (`2x`: `1.53×`).
  - `S4_avg_z1_esh` (`0.25→0.025`): `slope_hop=0.94–1.04`, fitted `Dh*t` `1.85×` vs endpoint `1.85×` (`2x`: `1.99×`).
  - `S1_avg_z05_esh` (`0.10→0.015`): `slope_hop=0.96–1.07`, fitted `Dh*t` `1.46×` vs endpoint `1.41×` (`2x`: `1.52×`).
  - `S4_avg_z05_esh` (`0.25→0.055`): `slope_hop=0.92–0.94` (`2x`: `0.94–1.02`), fitted `Dh*t` `1.70×` vs endpoint `1.73×` (`2x`: `1.79×`).
  - `S2_avg_z03_esh` (`0.20→0.05`): `slope_hop=0.91–0.94` (`2x`: `0.94–0.99`), fitted `Dh*t` `1.51×` vs endpoint `1.46×` (`2x`: `1.58×`).

### 5.3 Matched Eshelby vs Random-Permutation (`mf_shuffled`) Controls (`ob_avg`, $L=64$)

![Matched Eshelby vs random-permutation controls under the corrected ob_avg kernel](figures/fig3_controls_eshelby_vs_mf_none.png)

| Matched series (`L=64`, `ob_avg`) | Coupling | dec($\tau_\alpha$) | $\beta_{10\text{--}90}$ (hi $\to$ lo) | $D_{\rm hop}\tau_\alpha$ growth ($h$) | $D_{\rm onsite}\tau_\alpha$ growth ($h$) | $D_{\rm tot}\tau_\alpha$ growth |
|---|---|---|---|---|---|---|
| `S1_avg_z1` (`0.10→0.025`, $z_0=1$) | `eshelby` | `0.30` | `0.970 → 0.916` | `1.12±0.01×` (`0.080`) | `1.13±0.002×` (`0.087`) | `1.20±0.07×` |
| | `mf_shuffled` | `0.20` | `1.006 → 0.990` | `1.00±0.003×` (`-0.004`) | `1.04±0.007×` (`0.025`) | `1.14±0.07×` |
| `S2_avg_z1` (`0.20→0.05`, $z_0=1$) | `eshelby` | `0.05` | `0.974 → 0.962` | `0.985±0.016×` (`-0.011`) | `1.014±0.003×` (`0.010`) | `0.99±0.07×` |
| | `mf_shuffled` | `0.05` | `0.978 → 0.971` | `0.988±0.006×` (`-0.007`) | `1.007±0.005×` (`0.005`) | `1.05±0.06×` |
| `S4_avg_z1` (`0.25→0.055`, $z_0=1$) | `eshelby` | `3.02` | `0.867 → 0.830` | `1.51±0.02×` (`0.275`) | `1.89±0.03×` (`0.428`) | `1.67±0.01×` |
| | `mf_shuffled` | `2.20` | `0.898 → 0.866` | `1.10±0.05×` (`0.067`) | `1.39±0.01×` (`0.217`) | `1.51±0.14×` |
| `S4_avg_z1` (`0.25→0.025`, $z_0=1$) | `eshelby` | `7.47` | `0.867 → 0.832` | `1.85±0.10×` (`0.271`) | `2.49±0.05×` (`0.394`) | `1.93±0.27×` |
| | `mf_shuffled` | `5.44` | `0.898 → 0.842` | `1.23±0.08×` (`0.077`) | `1.74±0.02×` (`0.244`) | `1.95±0.09×` |
| **`S1_avg_z05`** (`0.10→0.015`, $z_0=0.5$) | `eshelby` | `7.99` | `0.851 → 0.916 → 0.893` | `1.46±0.03×` (`0.197`) | `1.85±0.11×` (`0.320`) | `1.49±0.10×` |
| | `mf_shuffled` | `6.07` | `0.867 → 0.976 → 0.926` | `1.08±0.01×` (`0.028`) | `1.38±0.05×` (`0.159`) | `1.25±0.07×` |
| **`S4_avg_z05`** (`0.25→0.055`, $z_0=0.5$) | `eshelby` | `6.72` | `0.658 → 0.655 → 0.702` | `1.70±0.04×` (`0.345`) | `4.08±0.09×` (`0.915`) | `3.44±0.35×` |
| | `mf_shuffled` | `6.31` | `0.664 → 0.656 → 0.706` | `1.26±0.02×` (`0.151`) | `3.42±0.07×` (`0.810`) | `2.78±0.44×` |
| **`S2_avg_z03`** (`0.20→0.05`, $z_0=0.3$) | `eshelby` | `3.49` | `0.550 → 0.750` | `1.51±0.06×` (`0.290`) | `2.38±0.18×` (`0.612`) | `1.71±0.15×` |
| | `mf_shuffled` | `2.59` | `0.559 → 0.704` | `1.04±0.04×` (`0.021`) | `1.72±0.004×` (`0.381`) | `1.48±0.21×` |

**Mechanistic takeaway from the corrected controls:**
1. At $z_0=1$, `S4_avg_z1_esh` does retain genuine spatial Eshelby facilitation over `mf_shuffled` ($130\times$ slower at $T=0.025$: $2.66\times 10^8$ vs $2.04\times 10^6$; `Dh*t` $1.85\times$ vs $1.23\times$), **but** its stretching ($\beta=0.832$) and decoupling ($h_{\rm hop}=0.271$) stay close to uniform-model behavior rather than fragile-liquid targets.
2. Below the fluidization threshold ($z_0=0.5$ in `S4_avg_z05`, $z_0=0.3$ in `S2_avg_z03`), spatial Eshelby correlations add only modest hopping-tracer enhancement (`Dh*t`: $1.70\times$ vs $1.26\times$ in `S4_avg_z05`; $1.51\times$ vs $1.04\times$ in `S2_avg_z03`, barely exceeding the freezing uniform baseline `S1_avg_z05`'s $1.46\times$). Moreover, in `S4_avg_z05`, **the non-spatial `mf_shuffled` control already generates virtually identical stretching ($\beta=0.664\to 0.706$ vs $0.658\to 0.702$) and $79\%$ of the excess `D_onsite*tau` growth** ($(3.42-1)/(4.08-1)$). Thus, under the corrected kernel, stretching in `S4_avg_z05` is predominantly a single-site core-barrier + random-kick effect rather than an emergent spatial Eshelby effect, while spatial Eshelby interactions mainly add a $2.8\times$ slowdown at $T=0.055$ and raise `Dh*t` from $1.26\times$ to $1.70\times$.

### 5.4 Burn-In Doubling Verification (`1x` vs `2x` at $L=64$, `ob_avg`)

![Burn-in doubling verification for S4_avg_z1 and S4_avg_z05 at L=64](figures/fig5_equilibration_doubling.png)

| Series (`L=64`, `ob_avg`) | $T$ | `eq` (`1x → 2x`) | `n` (`1x`/`2x`) | $\tau_\alpha$ (`1x`) | $\tau_\alpha$ (`2x`) | $\Delta\tau/\tau$ | $\beta_{10\text{--}90}$ (`1x` / `2x`) | `Dh*t` (`1x` / `2x`) | `Do*t` (`1x` / `2x`) | `sl_h` (`1x` / `2x`) |
|---|---|---|---|---|---|---|---|---|---|---|
| `S1_avg_z1_esh` | `0.100` | `200k → 400k` | `2/1` | `3.22±0.02` | `3.17` | `-1.5%` | `0.970` / `0.976` | `0.269` / `0.266` | `0.261` / `0.259` | `1.00` / `1.00` |
| | `0.025` | `200k → 400k` | `2/1` | `6.49±0.02` | `6.38` | `-1.6%` | `0.916` / `0.916` | `0.300` / `0.298` | `0.294` / `0.291` | `1.00` / `0.99` |
| `S2_avg_z1_esh` | `0.200` | `250k → 500k` | `2/2` | `1.304±0.0003` | `1.311±0.003` | `+0.5%` | `0.974` / `0.975` | `0.237` / `0.234` | `0.256` / `0.256` | `1.00` / `0.99` |
| | `0.050` | `250k → 500k` | `2/2` | `1.475±0.0014` | `1.489±0.0003` | `+0.9%` | `0.962` / `0.961` | `0.233` / `0.231` | `0.259` / `0.260` | `0.99` / `0.99` |
| `S4_avg_z1_esh` | `0.250` | `250k → 500k` | `2/1` | `9.04±0.03` | `9.26` | `+2.4%` | `0.867` / `0.862` | `0.251` / `0.248` | `0.326` / `0.328` | `1.00` / `1.00` |
| | `0.055` | `250k → 500k` | `2/2` | `9.51±1.4×10³` | `9.97±0.25×10³` | `+4.8%` | `0.830` / `0.841` | `0.380` / `0.374` | `0.615` / `0.628` | `0.95` / `1.01` |
| | `0.025` | `300k → 600k` | `2/2` | `2.66±0.42×10⁸` | `2.47±0.39×10⁸` | `-7.0%` | `0.832` / `0.854` | `0.465` / `0.498` | `0.812` / `0.809` | `0.95` / `1.04` |
| `S1_avg_z05_esh` | `0.100` | `150k → 300k` | `2/1` | `60.8±0.7` | `60.1` | `-1.1%` | `0.851` / `0.854` | `0.293` / `0.296` | `0.580` / `0.580` | `1.00` / `1.01` |
| | `0.015` | `350k → 700k` | `2/2` | `5.93±1.1×10⁹` | `5.67±0.01×10⁹` | `-4.3%` | `0.893` / `0.930` | `0.428` / `0.424` | `1.076` / `1.007` | `1.01` / `1.03` |
| `S4_avg_z05_esh` | `0.250` | `200k → 400k` | `2/1` | `72.1±2.2` | `74.6` | `+3.5%` | `0.658` / `0.652` | `0.208` / `0.209` | `0.758` / `0.767` | `0.95` / `0.94` |
| | `0.055` | `400k → 800k` | `2/2` | `3.79±0.27×10⁸` | `3.72±0.15×10⁸` | `-1.9%` | `0.702` / `0.730` | `0.354` / `0.342` | `3.090` / `3.005` | `0.95` / `0.99` |
| `S2_avg_z03_esh` | `0.200` | `350k → 700k` | `2/2` | `46.7±2.4` | `50.2±0.7` | `+7.5%` | `0.550` / `0.550` | `0.245` / `0.251` | `1.607` / `1.679` | `0.91` / `0.93` |
| | `0.050` | `400k → 800k` | `2/2` | `1.43±0.13×10⁵` | `1.33±0.08×10⁵` | `-7.5%` | `0.750` / `0.754` | `0.371` / `0.362` | `3.818` / `3.534` | `0.98` / `0.95` |

Every primary `eshelby` endpoint (`S1_avg_z1`, `S2_avg_z1`, `S4_avg_z1`, `S1_avg_z05`, `S4_avg_z05`, `S2_avg_z03`) agrees within `0.5%–7.5%` in $\tau_\alpha$ under burn-in doubling, with diffusive hopping slopes (`slope_hop = 0.91–1.04`). Matching `mf_shuffled` endpoints likewise agree within `0.2%–5.3%` except `S4_avg_z1_mf` at $T=0.025$ (`2.04±0.14e6` vs `2.52±0.06e6`, `+23.7%`, with `Dh*t` `0.284` vs `0.283` and `Do*t` `0.520` vs `0.515`).

---

## 6. Stability Controls and Scope Limits

### 6.1 Uncapped `hard_E0` Aging Instability vs Ceiling Stabilization

As established in our legacy $L=32, T=0.08$ stability audit (`data/summary.json`, `legacy_ob_sample_reference`), uncapped `hard_E0` models undergo unbounded stress diffusion ($\sigma_{\rm rms}: 1.40\to 2.09\to 4.47$ over `eq=20k -> 200k -> 1.2M`, $\tau_\alpha: 1.13\times 10^6 \to 5.76\times 10^6$, $\beta: 0.639\to 0.429$), which a finite mechanical ceiling $\sigma_{\rm mec}$ eliminates ($\sigma_{\rm rms}=0.60\to 0.62\to 0.60$, $\tau_\alpha$ stationary within $\pm 6\%$). Under the corrected `ob_avg` kernel, `std_sig` remains strictly bounded and invariant under burn-in doubling across every tested series (`S4_avg_z1`: `0.757/0.756` at $T=0.025$; `S4_avg_z05`: `0.725/0.724` at $T=0.055$; `S2_avg_z03`: `0.737/0.755` at $T=0.05$).

### 6.2 What Remains Open (Limitations)

1. **Failure of the original $z_0=1$ broad-disorder models under `ob_avg`:** Neither Weibull yield thresholds (`S2`, fluidized) nor exponential core barriers with $\sigma_{\rm mec}=2.0$ (`S4`, $\beta\approx 0.83$, $h_{\rm hop}=0.271$) generate fragile-liquid stretched relaxation or strong Stokes–Einstein breakdown at $z_0=1$ once the scalar Eshelby kernel is corrected.
2. **Weak hopping-tracer decoupling even in the sub-critical glassy regime ($z_0=0.5, 0.3$):** Mobile hopping-tracer $D_{\rm hop}\tau_\alpha$ grows only $1.51\text{--}1.70\times$ ($\xi_{\rm hop}=0.954\text{--}0.967$, vs published fragile-liquid benchmarks $\xi_{\rm SE}=0.75\text{--}0.84$, $3\text{--}6\times$ over $3.3\text{--}3.6$ dec), barely exceeding the freezing uniform baseline (`1.46×`). In `S4_avg_z05`, stretching ($\beta\approx 0.66\to 0.70$) and $79\%$ of excess `D_onsite*tau` growth already occur in the non-spatial random-permutation control.
3. **Nearly Arrhenius dynamics:** All glassy stationary series remain nearly Arrhenius (`Ea_ratio = 0.88–0.92`, no super-Arrhenius curvature).
4. **Finite-size scaling, 3D, and tensorial disorder:** All new corrected `ob_avg` production runs are restricted to $L=64$ in 2D (where `D_el` also carries a geometric $\ln L$ prefactor); equilibrated $L\ge 128$ finite-size scaling under `ob_avg`, 3D Eshelby TEP models, and equilibrated low-$T$ tensorial core-barrier models (note our earlier `S7_tens_gE0c` at $L=64, T=0.05$ was not equilibrated at `eq=1.0M`) remain open.
5. **Kernel discretization nuance:** The literal Ozawa–Biroli Appendix B four-site average `ob_avg` uses a point fine-grid source averaged over $(2y+a,2x+b)$, which gives isotropic $S_2\in[0.423,0.480]$ but breaks local inversion symmetry ($\max|G(\mathbf{r})-G(-\mathbf{r})|=0.469$) and requires $z_0 < z_{0,c}$ (or bounded reset stress $|\sigma_i^{\rm new}|<\sigma_Y$, or unnormalized projector $G(0)\approx -0.53$) to avoid athermal fluidization at $G(0)=-1$. Clarifying how kernel discretization and stress-reset rules jointly set $z_{0,c}$ and low-$T$ transport across scalar and tensorial models remains an open methodological question.

---

## 7. Opened References

1. M. Pica Ciamarra, J. C. Dyre, E. Lerner, and M. Wyart, *"Theories of the Glass Transition Based on Local Excitations"*, `arXiv:2603.05209v1` [cond-mat.soft] (2026), Sec. XIII.4 (and Sec. X).
2. M. Ozawa and G. Biroli, *"Elasticity, Facilitation and Dynamic Heterogeneity in Glass Forming Liquids"*, *Phys. Rev. Lett.* **130**, 138201 (2023), `arXiv:2209.08861v1` (Appendix B).
3. A. Tahaei, G. Biroli, M. Ozawa, M. Popović, and M. Wyart, *"Scaling Description of Dynamical Heterogeneity and Avalanches of Relaxation in Glass-Forming Liquids"*, *Phys. Rev. X* **13**, 031034 (2023), `arXiv:2305.00219v2`.
4. C. Scalliet, B. Guiselin, and L. Berthier, *"Excess wings and asymmetric relaxation spectra in a facilitated trap model"*, *J. Chem. Phys.* **155**, 064505 (2021), `arXiv:2106.01759v2`.
5. C. Scalliet, B. Guiselin, and L. Berthier, *"Thirty Milliseconds in a Glass-Forming Liquid"*, *Phys. Rev. X* **12**, 041028 (2022), `arXiv:2207.00491`.
6. S. Sengupta, S. Karmakar, C. Dasgupta, and S. Sastry, *"Breakdown of the Stokes-Einstein relation in two, three, and four dimensions"*, *J. Chem. Phys.* **138**, 12A548 (2013), `arXiv:1211.0686v1`.

---

## 8. Reproduction Commands

Full end-to-end reproduction of all 135 corrected `ob_avg`/`ob_sym` $L=64$ runs, kernel diagnostics, Python MC cross-check, summary tables, and figures (set `WORKERS=2` on 2 CPU cores):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  WORKERS=2 bash run_all.sh
```

Fast verification from saved JSONL files (~15 s on 1 CPU core):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  bash -c '
    g++ -O3 -std=c++17 -march=native tep_sim.cpp -o tep_sim_v3
    python3 theory_and_validate.py > data/theory_kernel_diagnostics.txt
    python3 mc_cross_check.py --bin ./tep_sim_v3 --out data/mc_vs_kmc.json
    python3 build_summary.py
    python3 make_figures.py
  '
```

*(Primary output files: `data/ob_avg_*.jsonl` [135 corrected `ob_avg`/`ob_sym` runs], `data/curves/`, `data/summary.json`, `data/summary_tables.txt`, `data/mc_vs_kmc.json`, `data/theory_kernel_diagnostics.txt`, `figures/fig{1..5}_*.png`. Legacy `ob_sample` files `data/equilibrated_*.jsonl` and `data/summary_original.json` are retained only as clearly labeled legacy references for the kernel-comparison table and exact tensorial baseline.)*
