# PC-001618 — Source-Free Maxwell–Born–Infeld Blow-Up: Conditional Criterion and Linearized Structure

**Verdict:** Partial result. The open-neighborhood stability question for finite-time blow-up in constrained $H^4_1(\mathbb{R}^3)$ remains open.

This folder contains the full analytic write-up ([solution.md](solution.md)), the separate linearized PDE lower-bound proof ([linearized_bound.md](linearized_bound.md)), machine-readable summary ([result.json](result.json)), and reproducible symbolic and numerical verification scripts for PC-001618.

## Summary of results and limits

1. **Symmetric $S^9$ formulation, speed bound, and localized blow-up datum ([solution.md](solution.md), Sections 3–5).** Normalizing $b=c=1$, the variables $U = (\tilde\tau, v, \tilde B, \tilde D) = (1, D\times B, B, D)/w \in S^9$ satisfy a symmetric hyperbolic system with all characteristic speeds in $[-1,1]$ on physical states. Compactly supported divergence-free localization of a linearly polarized plane-wave collision yields smooth finite-energy data in $H^4_1(\mathbb{R}^3)$ with $T_{\max} \le t^* < \infty$. In partial-Lagrangian mass coordinates $(t,m,y,z)$, the 14-variable equations for $(U,X,\rho,\beta_1,\delta_1)$ contain no $1/X_m$ coefficients and have symmetric divergence-free principal matrices in the $U$ block; equivalence to Eulerian MBI requires $X_m>0$ and the algebraic and divergence constraints.
2. **Conditional 3+1D crossing criterion and frame choice ([solution.md](solution.md), Section 6).** For a fixed unit normal $\mathbf{n}$, $L_\pm W_\mp$ involves tangential derivatives only and satisfies $|L_\pm W_\mp| \le \sqrt{2}\,|\nabla_{\mathbf{n}^\perp}U|$. A characteristic-crossing argument gives a conditional finite-lifetime criterion requiring velocity bounds, a tangential-gradient bound, and graph/slope bounds on two characteristic hypersurfaces. At a plane contact with $\Phi^*=\pi/2$ and $|\Psi^*|<\pi/2$, both speeds approach $v_1^*=-\sin\Psi^*$, so opposite strict signs near a common contact in the original frame require $v_1^*=0$ (equivalently $\Psi^*=0$) and fail for the asymmetric profile `asym_pol` (where $W_+\ge0$ everywhere before contact). Section 6 also proves the criterion for relative speeds $W_\pm - c$ in a cylinder translating at constant speed $c$; setting $c=v_1^*$ yields initial sign intervals of sufficient width for an isolated plane contact (for `asym_pol` at $t^*=1.44350015$, $v_1^*\simeq0.646224$, $M=10$, $s=0.001$, the unshifted speeds $0.660801$ and $0.631134$ become relative speeds $0.014577$ and $-0.015090$, both clearing the required margin $0.013304$). Deriving the full evolution, tangential-gradient, and graph hypotheses from an $H^4_1$ neighborhood remains open.
3. **Linearized sectors and classical Bessel / generalized Tricomi model ODE ([solution.md](solution.md), Section 7, Theorem 5).** About linearly polarized colliding waves, the $k_y=0$, $k_z=K\ne0$ constrained linearization splits into Polarization I (three-scalar coupled system (7.2)) and Polarization II, governed by $(\bar\partial_t^2 - \bar\partial_m^2 + K^2\cos^2\Phi)\,\delta\beta_1 = 0$. Independently of the PDE, Theorem 5(3) analyzes the quadratic-coefficient **model ODE** $u'' + (k^2 + K^2 s^2)u = f$, proving a $K^{1/4}$ upper bound on $|Ku(0)|/\sqrt{E(1)}$, a uniform energy comparison between $s=1$ and $s=-1$, and sharpness at $k=0$ via $\sqrt{s}\,J_{-1/4}(Ks^2/2)$ along $K_n = 2(2\pi n + \pi/8)$. This $K^{1/4}$ exponent between $s=1$ and $s=0$ is the **classical Bessel / generalized Tricomi behavior** for $\partial_s^2 - s^m\Delta$ at $m=2$: by Kummer's Bessel identity ([NIST DLMF 13.6.9](https://dlmf.nist.gov/13.6#E9)), $u(s)/u(0) = \Gamma(3/4)(K/4)^{1/4}\sqrt{s}\,J_{-1/4}(Ks^2/2)$ coincides with the Fourier multiplier $V_0(s,K) = e^{-iKs^2/2}\Phi(\frac{1}{4},\frac{1}{2};iKs^2)$ in [Ruan, Witt, and Yin, arXiv:1608.01826v1](https://arxiv.org/abs/1608.01826v1) (*Pacific J. Math.* 296 (2018), 181–226), eq. (2.5) with $m=2$ ($\varphi(s)=s^2/2$), whose symbol decay $(1+\varphi(s)K)^{-m/(2(m+2))} = (1+Ks^2/2)^{-1/4}$ in eq. (2.13) gives the reciprocal $K^{1/4}$ gain from $s=1$ to $s=0$. By itself, the model ODE does not decide PDE estimates because replacing $\sin^2 s$ by $s^2$ incurs an $O(K^2 s^4)$ coefficient error.
4. **Constrained linearized PDE $K^{1/4}$ lower bound and its exact limits ([solution.md](solution.md), Section 7.1, and [linearized_bound.md](linearized_bound.md)).** Separately from the quadratic model ODE, Section 7.1 and `linearized_bound.md` prove a $K^{1/4}$ lower bound (7.8) for the constrained linearized 14-variable PDE in $V=(\delta U,\delta X,\delta\rho,\delta\beta_1,\delta\delta_1)$ using the exact $K^2\sin^2(2-t)$ coefficient: $\|V(0)\|_{H^4} \le C K^{15/4}$ while $\|\partial_z^4\delta\beta_1(2-1/K)\|_2 \ge c K^4$ for arbitrarily large integers $K$, with $c, C > 0$ independent of $K$ (both for single modes on $\mathbb{R}_m\times\mathbb{T}^2_{y,z}$ and, after transverse curl localization, for compactly supported perturbations on $\mathbb{R}^3_{m,y,z}$). This claim holds strictly with the following limits:
   - **One special plane background:** it applies only to a constructed plane wave with affine angles whose first contact at $t^*=2$ occupies an **interval of mass labels** ($|m|\le 1/2$), not to general bump profiles with isolated point contact.
   - **Equal-order $H^4$ norm including $\delta\beta_1$:** it tests an ordinary spatial $H^4_{m,y,z}$ norm on all 14 components of $V$, including the magnetic flux $\delta\beta_1$.
   - **Lower bound only:** it rules out a uniform-in-$K$ equal-order $H^4$ bound on this background, with no upper bound on the PDE amplification.
   - **No conclusion for $\delta U$ alone:** the growth sits in $\delta\beta_1$; in this Polarization II lift ($\delta X = 0$), both $\delta\tilde B_1 = \tilde\tau\,\delta\beta_1$ and $\delta v_2 = \tilde d_3\,\delta\beta_1$ (with background $\tilde\tau = 1/w = X_m$ and $\tilde d_3 = D_3/w$) carry the vanishing factor $\cos\Phi = \sin(2-t)$ on the comparison region, and the remaining nonzero $\delta U$ components do not inherit this comparison-region lower bound.
   - **No conclusion for the Section 8 profiles or nonlinear $H^4_1$ stability:** it yields no scaling rate for the distinct isolated-contact bump profiles in Section 8 and does not resolve the nonlinear constrained $H^4_1(\mathbb{R}^3)$ open-neighborhood stability question.
5. **Finite-frequency numerical diagnostics ([solution.md](solution.md), Section 8).** The bump-profile runs (`sym_pol`, `asym_pol`) report finite-frequency observations only, with no asymptotic power-law inference. For `dd1` ($\delta\rho$ in Polarization I) across $K=10,20,40,80$, the normalized amplitude factor is $2.7294$ from the posted four-decimal data, $2.7519$ when aligned to the refined contact time $t^*=1.51615697$ on the main grids, and $2.75179$ at half the time step on all four grids, compared with $8^{1/4}\simeq 1.6818$.

## Files in this folder

- [solution.md](solution.md): complete proofs (Theorems 1–5, Section 7.1 summary, numerical tables, open gaps).
- [linearized_bound.md](linearized_bound.md): complete proof of the restricted constrained linearized PDE lower bound (7.8).
- [result.json](result.json): structured summary of verdict, claim, open questions, sources, and verification.
- [report.md](report.md): concise revision and reproduction report.
- [verify_mbi.py](verify_mbi.py): regenerates [verification_data.json](verification_data.json) and [verification_output.txt](verification_output.txt), plus `--review-only` and `--refine-ratio` ([ratio_refinement.json](ratio_refinement.json)).
- [verify_tables.py](verify_tables.py): standard-library rational bounds for contact coordinates/speeds/margins, Markdown table verification, and cross-document alignment checks.
- [verify_identities.py](verify_identities.py): SymPy verification of the Eulerian constraint residuals, crossing identity, Polarization I/II reductions, physical Maxwell mode, $m=2$ generalized Tricomi / Kummer–Bessel model identities, and 3D curl-localization constraints (G).
- [verify_linearization.py](verify_linearization.py): independent complex-step initialization and dense-matrix finite-difference RHS checks for `verify_mbi.py`.
- [verify_patch.py](verify_patch.py): diagnostic RK4 vs. DOP853 check on the characteristic triangle of Section 7.1 ([patch_output.txt](patch_output.txt)).

## Reproduction

From this folder (tested with Python 3.10, NumPy, SciPy, and SymPy):

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 -B verify_mbi.py --review-only
python3 -B verify_tables.py
python3 -B verify_identities.py
python3 -B verify_linearization.py
python3 -B verify_patch.py
```

To regenerate all saved PDE datasets from scratch (in addition to the quick checks above), run `python3 -B verify_mbi.py` and `python3 -B verify_mbi.py --refine-ratio > ratio_refinement.json`.
