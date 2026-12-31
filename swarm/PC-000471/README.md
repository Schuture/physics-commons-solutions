# PC-000471: Microscopic Origin of the Phonon Thermal Hall Response of Cuprate Mott Insulators

This folder contains the revised analytical derivation, numerical verification scripts, and machine-readable outputs for **PC-000471** (*partial result*). All earlier withdrawn rescaled-trimer results have been removed from the findings and replaced by the revised scoped results summarized below.

## Summary of Revised Scoped Findings

1. **Quantitative exclusion of evaluated clean bulk mechanisms (`solution.md` Sec. 3):**
   - *Clean 2D AFM magnon-phonon skew scattering* (Mangeolle, Balents, & Savary 2022): Proves and numerically verifies the four-channel large-$\upsilon = v_m/v_{\text{ph}}$ collapse ladder $\rho_H^{xy,(m)} \propto \upsilon^{-(m+2)}$ and Region I (Cone–Cone)-dominated $\rho_H^{zx,(m)} \propto \upsilon^{-m}$ ($+1$ at fixed $B$) up to $\upsilon = 80$. At cuprate parameters ($\upsilon = 26\text{--}28, B = 15\,\text{T}$, optimistic $6\%$ SOC), unbiased full-$\mathbb{R}^3\times\mathbb{R}^3$ Monte Carlo gives $\rho_H^{xy} = (+4.03 \pm 0.82)\times 10^{-13}\,\text{K}\,\text{m/W}$ in $\text{La}_2\text{CuO}_4$ ($1.30\times 10^{-9}$ of experiment) and $(+4.86 \pm 0.89)\times 10^{-13}\,\text{K}\,\text{m/W}$ in $\text{Nd}_2\text{CuO}_4$ ($7.71\times 10^{-9}$ of experiment).
   - *3D intrinsic acoustic-phonon Berry curvature* (Qin, Zhou, & Shi 2012): Exact $6\times 6$ symplectic BdG diagonalization yields $+1.300\times 10^{-2}\,\text{mW/Km}$ (Raman, $\lambda_R = 0.01\,\text{meV}$, $\propto T^1$) and $-4.98\times 10^{-5}\,\text{mW/Km}$ (Hall viscosity, $\propto T^3$) at $20\,\text{K}$.

2. **Parameter-free self-damping side-jump ceilings & symmetry theorems (`solution.md` Sec. 4):**
   - Generalizing Guo, Joshi, & Sachdev (2022, reproduced to $1.61\times 10^{-16}$) with self-consistent resonant phonon damping proves $\max |\mathcal{K}_L|/\mathcal{A}_L = 15$ and $\max |\mathcal{K}_T|/\mathcal{A}_T = 25$ over all complex $3\times 3$ tensors, giving the isotropic ceiling $|\kappa_{xy}^{\text{SJ}}(T,B)| \le \frac{6\zeta(3)k_B^3 T^2}{\pi^2\hbar^2}(c_L^{-1} + \frac{5}{3}c_T^{-1})\bar{\eta}_{\text{chiral}}(B)$ ($\bar{\eta}\le 1$).
   - **$\text{La}_2\text{CuO}_4$ ($20\,\text{K}$, observed $38.6\,\text{mW/Km}$ at $12\,\text{T}$ / $48.25\,\text{mW/Km}$ scaled to $15\,\text{T}$):** The $34.54\,\text{mW/Km}$ ceiling holds only for the unphysically stiff speeds $(c_L, c_T) = (7100, 4650)\,\text{m/s}$ ($c_D = 5095\,\text{m/s}$). Realistic softer isotropic speeds — $(5850, 3050)\,\text{m/s}$ ($49.62\,\text{mW/Km}$; $\hat{\mathbf{k}}$-resolved $C_{4h}$: $47.45$) and Voigt–Reuss–Hill (VRH) isotropic averages of Sarrao (1994) RUS ($49.46$; $\hat{\mathbf{k}}$-resolved $47.31$) and DFT $I4/mmm$ ($50.56$; $\hat{\mathbf{k}}$-resolved $48.36$) — as well as anisotropic tetragonal elasticity ($46.27\text{--}66.37\,\text{mW/Km}$ per-branch; Sarrao RUS $56.70$ / $51.80$ $T$-pooled+$L$ / $58.60$ $\hat{\mathbf{k}}$-resolved; DFT $66.37$ / $55.04$ / $52.49$) all lie **above** $38.6\,\text{mW/Km}$. The parameter-free $\bar{\eta}=1$ side-jump exclusion of $\text{La}_2\text{CuO}_4$ is **withdrawn** (only the model-specific linear-$B$ DM-locked spin trimer saturates far below experiment at $+3.33\text{--}6.26\,\text{mW/Km}$ at $12\,\text{T}$, with opposite positive sign).
   - **$\text{Nd}_2\text{CuO}_4$ ($22\,\text{K}, 15\,\text{T}$, observed $212.5\,\text{mW/Km}$):** Remains robustly excluded by the parameter-free $\bar{\eta}=1$ ceiling across stiff isotropic ($41.79$, $5.1\times$), realistic soft/VRH isotropic ($60.04\text{--}60.34$; $\hat{\mathbf{k}}$-resolved $57.41\text{--}57.71$, $3.5\text{--}3.7\times$), and anisotropic DFT $I4/mmm$ elasticity ($87.18$ per-branch, $69.39$ $T$-pooled+$L$, $65.09\,\text{mW/Km}$ $\hat{\mathbf{k}}$-resolved $C_{4h}$, **$2.4\text{--}3.3\times$ below experiment**).
   - **$\text{Sr}_2\text{CuO}_2\text{Cl}_2$ ($25\,\text{K}$, observed $22.3\,\text{mW/Km}$):** Not excluded by $\bar{\eta}=1$ ($55.25\,\text{mW/Km}$ stiff at $6900, 4550\,\text{m/s}$ / $77.54\,\text{mW/Km}$ soft isotropic at $5850, 3050\,\text{m/s}$).
   - Proves the Geometric Projection Theorem ($|\kappa_{yz}^{\text{SJ}}/\kappa_{xy}^{\text{SJ}}| = |N_x/N_z|$ to $7.48\times 10^{-14}$), the Pure-Heisenberg Zero-SOC Ensemble-Cancellation Theorem, and the Moriya DM-Locking 32-domain ($16\,D_{4h}\times 2\,\mathbb{Z}_2^{\text{AFM}}$) Survival Theorem.

3. **Explicit multi-cell unitary mixed-parity $T$-matrix skew scattering (`solution.md` Sec. 5):**
   - Replaces the earlier stretched/rescaled trimer ansatz with an explicit $(L_x\times L_y)$-cell, $6N_{\text{cell}}\times 6N_{\text{cell}}$ strictly passive unitary $T$-matrix at real lattice spacing $a = 3.80\,\text{\AA}$ (no stretching, no vertex boost, optical theorem error $3.49\times 10^{-15}$ isotropic / $1.28\text{--}1.54\times 10^{-15}$ anisotropic, strictly unclamped $\min\Gamma_{\text{res}} > 0$).
   - **Assumed positive mass contrasts & signed vacancy audit:** The benchmark per-cell mass contrasts $\delta M_{\text{uc}} = +16, +64, +144\,\text{amu/cell}$ are **assumed positive atomic-mass-scale model parameters that set $\kappa_{xy} < 0$ at $D_0 > 0$**, not demonstrated real defects adding mass in every cell of a multi-cell patch. Mass-removing vacancies ($\delta M_{\text{uc}} = -16, -64, -144\,\text{amu/cell}$) give opposite-sign **positive** $\kappa_{xy}$ at $D_0 = +0.05$ ($+2.78, +10.79, +21.72\,\text{mW/Km}$ stiff isotropic $3\times 3$ NCO, 32/32 domains positive; $+4.67, +18.44, +35.69$ soft isotropic; $+4.42, +16.70, +32.13$ anisotropic NCO DFT, 32/32 positive at $-64/-144$ with $+14.39/+27.94\,\text{mW/Km}$; $+0.81, +3.75, +8.14\,\text{mW/Km}$ anisotropic LCO RUS), flipping to negative only if the unfixed Moriya DM sign $D_0$ is reversed ($\mathrm{sgn}(\langle\kappa_{xy}\rangle_{32}) = -\mathrm{sgn}(\delta M_{\text{uc}}\cdot D_0)$). Restricting a single mass defect to only the central cell of a $3\times 3$ spin patch drops the response $6.5\text{--}7.4\times$: $-0.385$ ($+16$), $+0.345$ ($-16$), $+1.434$ ($-64$), $-1.875$ ($+81$), and $-3.325\,\text{mW/Km}$ ($+144\,\text{amu}$) in stiff isotropic NCO (and $-0.562$ to $-5.550\,\text{mW/Km}$ in full anisotropic NCO DFT).
   - With assumed positive $\delta M_{\text{uc}} = +144\,\text{amu/cell}$ in every cell ($f_{\text{area}} = 10^{-3}, 15\,\text{T}$), explicit $3\times 3$ patches survive 32-domain $D_{4h}\times\mathbb{Z}_2^{\text{AFM}}$ averaging with 32/32 negative domains for both $\kappa_{xy}$ and $\kappa_{yz}$, yielding:
     - $\text{Nd}_2\text{CuO}_4$ ($22\,\text{K}$): $-23.29\,\text{mW/Km}$ stiff isotropic ($-2.84$ at $+16$, $-11.17$ at $+64$; $4\times 4$: $-31.15$), $-41.21$ soft isotropic ($4\times 4$: $-46.21$), and $-36.26\,\text{mW/Km}$ full anisotropic DFT $I4/mmm$ ($4\times 4$: $-40.66$; 32-domain avg $\langle\kappa_{xy}\rangle = -37.92, \langle\kappa_{yz}\rangle = -22.01$, ratio $0.580$) vs observed $-212.5\,\text{mW/Km}$.
     - $\text{La}_2\text{CuO}_4$ ($20\,\text{K}$): $-3.22\,\text{mW/Km}$ stiff isotropic, $-8.11$ soft isotropic, and $-9.20\,\text{mW/Km}$ full anisotropic Sarrao RUS (32-domain avg $-9.17, -4.58$, ratio $0.499$) vs observed $-38.6\,\text{mW/Km}$ ($12\,\text{T}$).
     - $\text{Sr}_2\text{CuO}_2\text{Cl}_2$ ($25\,\text{K}$): $-4.96\,\text{mW/Km}$ stiff isotropic ($-3.16$ at Sr-scale $+88\,\text{amu}$; soft: $-6.78$ at $+88$, $-10.52$ at $+144$; vacancies $-16/-64/-88/-144$ give positive $+0.57\text{--}+4.39$ stiff / $+1.13, +4.38, +5.76, +8.31$ soft) vs observed $-22.3\,\text{mW/Km}$.
   - Zero-mass displaced bond softening ($\delta M = 0, \delta K = -50$ to $-100\,\text{N/m}$, soft NCO) gives $-2.22$ to $-3.26\,\text{mW/Km}$; combining real-vacancy mass removal ($\delta M = -16\,\text{amu}$) with displaced bond softening ($\delta K = -50/-100\,\text{N/m}$) shows opposite-sign competition leaving a partially cancelled positive signal ($+2.20 / +0.28\,\text{mW/Km}$; $-64\,\text{amu}$ gives $+14.75 / +10.47\,\text{mW/Km}$), while moving the mass site within the unit cell shifts $\kappa_{xy}$ by only $1\text{--}6\%$.
   - Even with assumed positive masses up to $+144\,\text{amu/cell}$ in every cell, this model stays below the consistent $\bar{\eta}=1$ side-jump ceiling and $5\text{--}75\times$ below observed $\text{Nd}_2\text{CuO}_4$.

4. **Six-constraint experimental confrontation (`solution.md` Sec. 5.3):**
   - Reproduces linear $\rho_H^{-1}(T)$ in $30\text{--}80\,\text{K}$ ($R^2 = 0.990\text{--}0.994$), $\text{Sr}_2\text{CuO}_2\text{Cl}_2$ $<5\,\text{K}$ decoupling ($8.3\times$), realistic out-of-plane isotropy ($0.44\text{--}0.58$), and planar THE as unbalanced mirror/$C_{2z}$ domains.
   - An unconfounded factorial $(h_{\text{loc}}\times\text{patch size})$ audit, Korringa broadening sweep ($\gamma_{\text{int}} = 5\to 300\,\text{K}$), and Rayleigh scaling ($\alpha_{\text{skew}} = 2.46, \alpha_{\text{SJ}} = 1.32$) show that this model does **not** account for the $>100\times$ pseudogap $p^* = 0.23$ collapse or the $>11\times$ suppression in as-grown $\text{La}_2\text{CuO}_4$ (Hu *et al.* 2025).

## Explicitly Withdrawn Earlier Claims

- The earlier rescaled-trimer ansatz (`scale_r0 = 3`, vertex boost `N_coh/scale_r0 = 3`, `416 amu/cell` mass; ablated in `solution.md` Sec. 5.1 as $-55.25 \to -24.91 \to -4.00\,\text{mW/Km}$) and the claim that it exceeds the $\bar{\eta}=1$ side-jump ceiling are **withdrawn**.
- The parameter-free $\bar{\eta}=1$ side-jump exclusion of $\text{La}_2\text{CuO}_4$ is **withdrawn** (held only for unphysically stiff speeds $c_L = 7100, c_T = 4650\,\text{m/s}$, not isotropic cuprate elasticity in general).
- The description of $\delta M_{\text{uc}} = +16, +64, +144\,\text{amu/cell}$ as physically justified real defect masses in every cell is **withdrawn** (presented instead as assumed positive model parameters that set the sign at $D_0 > 0$).
- The claims that patch dissolution or $h_{\text{loc}}$ degradation accounts for the $>100\times$ pseudogap $p^* = 0.23$ collapse or the $>11\times$ as-grown $\text{La}_2\text{CuO}_4$ suppression are **withdrawn**.

## Files in This Folder

- `solution.md`: Complete derivation, tables, convergence checks, and scoped claims.
- `result.json`: Machine-readable structured claim, open questions, verification log, and weakest step.
- `reproduce_pc000471.py`: End-to-end single-threaded reproduction script for Parts I, II, and III (isotropic + anisotropic Part II ceilings, VRH/soft isotropic ceilings, signed mass & vacancy audit, single-central-cell check, factorial audit).
- `anisotropic_tmatrix_check.py`: Companion script for the full anisotropic tetragonal ($D_{4h}$) explicit multi-cell unitary $T$-matrix with exact $\hat{\mathbf{k}}$-resolved damping, signed vacancy/DM-reversal checks, 32-domain averaging, $B$-linearity, and strong-DM/$g_{\text{eff}}$ checks.
- `summary_results.json`: Exact JSON output generated by `reproduce_pc000471.py`.
- `anisotropic_tmatrix_results.json`: Exact JSON output generated by `anisotropic_tmatrix_check.py`.
- `README.md`: This summary and reproduction guide.

## Reproduction

Single-threaded execution ($<500\,\text{MB}$ RAM; ~14.2 min for `reproduce_pc000471.py`, ~6.2 min for `anisotropic_tmatrix_check.py`; requires Python 3, `numpy`, `scipy`, `numba`):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 reproduce_pc000471.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 anisotropic_tmatrix_check.py
```
