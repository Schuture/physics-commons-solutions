# [PC-1477] Model Study of $\beta'\text{-EtMe}_3\text{Sb[Pd(dmit)}_2]_2$: Local Korringa NMR-Calibrated Spinon $\kappa_0/T$ Depends Sharply on Level Width $\gamma$ and Whether $\gamma$ Is Static or Dephasing; Micron-Scale Walls Fail

This folder contains the complete, self-contained theoretical analysis, numerical code, and reproduced data for Physics Commons open problem **PC-001477** (*Role of sub-kelvin inhomogeneity in heat transport of $\text{EtMe}_3\text{Sb[Pd(dmit)}_2]_2$*).

## Summary of Revised Main Findings

Within non-interacting fermionic spinon models on the $t'/t = 0.907$ triangular lattice calibrated to sub-kelvin $^{13}\text{C}$-NMR ($\beta = 0.60$) using the **exact local Korringa integral**
$$\frac{1}{T_{1,i} T} \propto \int_{-\infty}^{\infty} dE\,\left(-\frac{\partial f(E)}{\partial E}\right)\left[\rho_i(E; \gamma)\right]^2, \qquad \rho_i(E; \gamma) = -\frac{1}{\pi}\mathrm{Im}\,G_{ii}^R(E + i\gamma),$$
together with exact RGF Landauer–Büttiker transport, MacKinnon–Kramer localization scaling, and spectral Callaway/Boltzmann phonon transport anchored to `arXiv:2512.16137`:

1. **Macroscopic cooling walls fail ($<0.4\%$ suppression):** Planar walls ($|\delta t/t| \le 30\%$, $V \le 0.5\,t_s$, $w \le 4\,a_0$) spaced $5\,\mu\text{m}$ apart give $T_{\mathrm{wall}} = 0.840\text{–}0.979$, reducing a putative clean SFS $\kappa_0/T = 1.93\text{ mW K}^{-2}\text{cm}^{-1}$ by $<0.4\%$ (reaching $0.02$ or $0.004$ requires near-crack $T_{\mathrm{wall}} \le 2.09 \times 10^{-4}$ or $4.15 \times 10^{-5}$, excluded by $\rho(300\text{ K})$ invariance and SEM), and yield NMR $\beta_{\mathrm{eff}} \ge 0.9943$ even at $10\times$ contrast.
2. **Exact local Korringa calibration saturates below $1\text{ K}$ at fixed $\gamma$:** At $k_B T = 0.008\,t_s$ ($1.0\text{–}3.5\text{ K}$), open-$x$ interior-slice RGF ($L = 64\text{–}80$, verified against periodic dense `eigh` $L = 48$ to $|\Delta\beta| \le 0.006$) gives:
   - **SFS onsite:** $W_{\mathrm{site}}/t_s = 3.85$ ($\gamma = 0.004$), $3.92$ ($\gamma = 0.008$; periodic $L=48$: $4.00$), $4.28$ ($\gamma = 0.015$), and $4.57$ ($\gamma = 0.027$; periodic $L=48$: $4.61$, above the $n_s = 40$ Fudan-$0.004$ threshold $W_{\mathrm{site}}^* = 4.39$).
   - **SFS bond:** $W_{\mathrm{bond}} = 0.708$ ($\gamma = 0.004$), $0.719$ ($\gamma = 0.008$), $0.762$ ($\gamma = 0.015$), and $0.829$ ($\gamma = 0.027$, near $W_{\mathrm{bond}}^* = 0.838$).
   - **$C_6$ Dirac:** $W_{\mathrm{site}}/t_s = 3.77$ ($\gamma = 0.004$), $4.25$ ($\gamma = 0.008$), $4.64$ ($\gamma = 0.015$), $5.05$ ($\gamma = 0.027$); $W_{\mathrm{bond}} = 0.687$, $0.685$, $0.788$, $0.891$.
   - Lowering $k_B T$ from $0.008 \to 0.002 \to 0\,t_s$ at fixed $\gamma \ge 0.004\,t_s$ causes $W_{\mathrm{cal}}$ to saturate (e.g., SFS $\gamma = 0.008$: $3.92 \to 3.84 \to 3.83$), so no rise of $\kappa_0/T$ above $0.02\text{ mW K}^{-2}\text{cm}^{-1}$ occurs below $1\text{ K}$ at fixed $\gamma$.
3. **Spinon $\kappa_0/T$ depends sharply on $\gamma$ and whether $\gamma$ is static or dephasing (in $\text{mW K}^{-2}\text{cm}^{-1}$):**
   - **Static non-dephasing $\gamma$ (retaining $\ell_\phi = 0.5\,\mu\text{m}$):**
     - **SFS ($\gamma = 0.004\text{–}0.008\,t_s$):** $\kappa_0(0.5\,\mu\text{m})/T = 0.0108\text{–}0.0165$ (onsite) and $0.0119\text{–}0.0171$ (bond) — below Sherbrooke's $0.02$, but **above Fudan's $0.004$ bound**.
     - **SFS ($\gamma = 0.015\text{–}0.027\,t_s$):** onsite drops below $0.004$ to $3.55\text{–}4.03 \times 10^{-3}$ ($\gamma = 0.015$) and **$7.45 \times 10^{-4}\text{–}1.92 \times 10^{-3}$** ($\gamma = 0.027$); bond reaches $4.27\text{–}6.25 \times 10^{-3}$ at $\gamma = 0.027$.
     - **$C_6$ Dirac ($\gamma = 0.004\text{–}0.027\,t_s$):** stays **strictly below $0.004$** ($3.25 \times 10^{-13}$ to $2.05 \times 10^{-3}$ conservative $\phi_y = 0$; $\le 7.5 \times 10^{-7}$ under 4-twist doped leads).
     - *Physical caveat:* If static $\gamma$ arises from coherent 3D interlayer hopping ($\gamma = \gamma_\perp$), the 2D-to-3D crossover scale $L_\perp = \sqrt{D\hbar/(2\gamma_\perp)} = 3.2\text{–}12.4\text{ nm}$ (SFS) cuts off 2D weak localization, leaving a 3D diffusive metal rather than a $0.5\,\mu\text{m}$ 2D localized state.
   - **Dephasing $\gamma = \gamma_\phi$ ($\tau_\phi^{-1} = 2\gamma/\hbar$ standard; $\gamma/\hbar$ conservative):**
     - The 2D Einstein relation collapses $\ell_\phi(\gamma)$ to **$3.2\text{–}12.4\text{ nm}$** ($4.5\text{–}17.5\text{ nm}$) in SFS and **$5.0\text{–}38.0\text{ nm}$** ($7.1\text{–}53.8\text{ nm}$) in $C_6$ Dirac across $\gamma = 0.004\text{–}0.027\,t_s$ (preserving $\ell_\phi = 0.5\,\mu\text{m}$ in SFS requires $\gamma_\phi \le 1.1\text{–}2.4 \times 10^{-6}\,t_s$).
     - Cutting off 2D weak localization at $\ell_\phi(\gamma)$ leaves **SFS** at $\kappa_0(\ell_\phi)/T = \mathbf{0.0125\text{–}0.0258}$ (even at $\gamma = 0.027, W_{\mathrm{site}} = 4.57$: $0.0127\text{–}0.0132$, corroborated contact-free by exact bulk Kubo–Greenwood from the same $G^R(E+i\gamma)$ at $L = 48, n_s = 4$: $\mathbf{0.0159\text{–}0.0261}$, including $0.0159 \pm 0.0008$ at $\gamma = 0.027$) and **$C_6$ Dirac** (4-twist doped leads) at $\mathbf{0.0040\text{–}0.0060}$ (Kubo–Greenwood at $\gamma = 0.027$: $0.0039\text{–}0.0067$ onsite, $0.0049$ bond at $L=50$; near/slightly above $0.004$, below $0.02$).
4. **10 T field test and phonon suppression:** Multi-realization ($n_s = 4$, $4\times 4$ twist) $10\text{ T}$ DOS passes $<5\%$ for SFS at both $t_s = 125, 441\text{ K}$ ($\le 0.83\%$), while $C_6$ Dirac onsite passes at $t_s = 441\text{ K}$ ($+0.18\%$ to $+1.89\%$) and is borderline at $t_s = 125\text{ K}$ only for $\gamma = 0.027$ ($+3.05\%$ to $+9.36\%$; fails for $\gamma \le 0.015$). Klemens dislocations allowed by the $0.05^\circ$ XRD rocking curve suppress $\kappa_{\mathrm{ph}}(0.3\text{ K})$ by $\le 0.15\%$; dirty-spinon Pippard ($\ell_s \lesssim 3\text{ nm}$, matching SFS Drude $\ell_s = 0.56\text{–}1.27\text{ nm}$) plus non-magnetic TLS fits Sherbrooke C1 over $0.08\text{–}5\text{ K}$ (`rms = 0.077`), and intrinsic magnetic+microscopic scattering explains $3.3\text{–}4.2\times$ (lower bound, $12\text{–}19\%$ of rapid-cooled $\Gamma_{\mathrm{extra}}$) up to $75\text{–}100\%$ of the suppression in unstressed slow-cooled crystals.

## File Manifest

- `solution.md` — Full theoretical derivation, quantitative tables, verification benchmarks, and scoped conclusions.
- `result.json` — Structured claim, verification summary, and open limitations.
- `nmr_inhomogeneity.py` — Module 1: Zolotarev Lévy inversion, exact local Korringa open-$x$ RGF and periodic dense / tail-corrected `eigsh` calibrations, finite-size convergence up to $L = 96\text{–}128$, domain-wall and random-singlet NMR tests.
- `spinon_localization.py` — Module 2: Clean SFS & $C_6$ Dirac Kubo benchmarks, planar domain-wall transmission, MacKinnon–Kramer localization lengths, Landauer transport ($L = 12\text{–}80$), 2D scaling, and multi-realization $10\text{ T}$ DOS audit.
- `phonon_transport_bte.py` — Module 3: Dual-velocity spectral Callaway/BTE phonon solver, XRD dislocation bound, exact 4-level Boltzmann $10\text{ T}$ random-singlet test, Pippard profile likelihood, and linear-extrapolation audit.
- `run_all.py` — Master single-command reproduction script writing `summary_results.json`.
- `subkelvin_thresholds_check.py` — Companion audit writing `threshold_checks.json` ($n_s = 40$ SFS thresholds $W_{\mathrm{site}}^*, W_{\mathrm{bond}}^*$, full static-vs.-dephasing transport and Einstein $\ell_\phi(\gamma)$ audit, and independent contact-free bulk Kubo–Greenwood verification).
- `summary_results.json`, `threshold_checks.json` — Reproduced machine-readable output datasets.

## Reproduction

Single-threaded ($< 350\text{ MB}$ RAM, $\sim 17.5\text{ min}$ total wall time):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 run_all.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 subkelvin_thresholds_check.py
```
