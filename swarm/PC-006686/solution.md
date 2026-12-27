# Implementation and Validation of Relativistic Three-Neutron Integral Equations (PC-006686)

## 1. Executive Summary and Exact Scope

We develop, optimize, and validate a single-core Python/NumPy/SciPy numerical implementation of the infinite-volume relativistic three-neutron ($3n$) integral equations derived formally in Sec. 4.2 of Draper, Hansen, Romero-López, and Sharpe (2023) [arXiv:2303.10219], using the exact two-neutron ($nn$), smooth-cutoff, Wigner-rotation, and short-range $\mathcal{K}_{\mathrm{df},3}$ conventions of Schaaf and Sharpe (2025/2026) [arXiv:2512.24508].

**Verdict: `partial`.** All building blocks requested in PC-006686 are implemented, cross-checked, and validated in the total center-of-mass frame ($\boldsymbol{P}=0$) for pair angular momenta $\ell \le \ell_{\max} = 1$, energies $E^* < 3M_N + M_\pi$ (with $M_\pi/M_N = 0.15$), and leading $\mathcal{O}(k^2)$ threshold $\mathcal{K}_{\mathrm{df},3}$ couplings $(c_A, c_B)$:

- Coupled unsymmetrized ladder equation for $D_\infty^{(u,u)}(p,k)$ with Fermi minus signs, smooth subthreshold cutoff $H(k)$, and momentum-dependent spin-1/2 Wigner rotations, projected onto definite $J^P$ ($1/2^\pm, 3/2^\pm, 5/2^\pm, 7/2^\pm$), validated above $3M_N$ via continuum on-shell three-body unitarity using independent real-$E^*$ evaluators of $\Delta G^{Q,J^P}$ and $\rho_2^{Q,(\ell)}$ (reaching `0.34%–0.83%` across $1/2^\pm, 3/2^\pm$ and `0.13%` on pure $P$-wave pairs after $\epsilon \to 0^+$ extrapolation).
- Left/right dressing kernels $L_\infty^{(u)}, R_\infty^{(u)}$ and exact closed-form Sherman–Morrison solution of the $T$-matrix equation summing $\mathcal{K}_{\mathrm{df},3}$ insertions (leveraging an exact verified global rank-1 theorem with $\mathcal{K}_A = 3\mathcal{K}_B$ in $J^P = 1/2^-$ and $\mathcal{K}_A = 0$ in $3/2^-$, with dressed on-shell unitarity $-\operatorname{Im}\alpha_K = \langle L\boldsymbol{v}|(\rho_2+\Delta G)|L\boldsymbol{v}\rangle$ verified to `0.71%` in $1/2^-$ and `0.037%–0.055%` in $3/2^-$).
- External 9-term cyclic spin/momentum antisymmetrization $\mathcal{A}[\mathcal{M}_3^{(u,u)}]$, verified across all $3!\times 3! = 36$ permutations (`5.53e-16`), parity (`1.01e-15`), and $SO(3)$ rotations (`1.38e-15`).
- End-to-end single-core reproduction via `reproduce.sh` (`verify_all.py`: `203.6 s`; `verify_onshell_unitarity.py`: `3449.0 s`; `run_benchmarks.py`: `3419.6 s`; `< 500 MB` RAM).

Two technical discoveries proved crucial for numerical correctness above the $3M_N$ threshold:
1. **Moving-cut topology above $3M_N$:** The one-neutron-exchange branch points $k_{\mathrm{lo}}(p), k_{\mathrm{hi}}(p)$ migrate into *opposite* complex half-planes for $p > k_0 \approx 0.3193\,M_N$ at $E^* = 3.10\,M_N$ (so no single $\operatorname{Im} k < 0$ contour that returns to the real axis at $k_{\mathrm{thr}}$ avoids all moving cuts simultaneously). We therefore use a cusp-removed real-axis Gauss–Legendre mesh ($k = k_{\mathrm{thr}} \pm u^2$) at $E_c = E^* + i\epsilon$ with $\epsilon \to 0^+$ extrapolation (**Method A**), validated directly by independent continuum on-shell three-body unitarity rather than by complex-contour deformation (Sec. 3.3 and Sec. 4.2).
2. **Holomorphic complex-pole angular subtraction:** Subtracting the numerator at the clipped *real* part $\operatorname{Re} x_0$ leaves a residual $i\operatorname{Im}(x_0)\,F'(x_0)/(x-x_0)$ pole that stalled $n_x$ convergence at `0.2%–0.4%` (`n_x = 12..36`). Evaluating the subtraction at the exact *complex* pole $x_0 = \alpha/(2pk)$ with holomorphic Condon–Shortley Legendre polynomials in `fast_g.py` achieves `8.29e-11` at $n_x = 12$ and `7.52e-15` at $n_x = 28$ on $D(0.10, 0.14)$ in $J^P = 1/2^+$ (and `6.46e-16`–`1.73e-15` at $\epsilon = 10^{-4}$).

**Why `partial` rather than `result`:** (i) Total antisymmetrized $\mathcal{M}_3$ at a generic on-shell triad ($p_m=0.10, k_m=0.14\,M_N$, spectator magnitudes up to $0.345\,M_N$) still shifts by `56.1%` between $J_{\max}=5/2$ and $7/2$ due to the long-range $b^2=M_N^2$ one-neutron-exchange pole; (ii) truncating $I^Q(\boldsymbol{k})$ to $\ell\le 1$ drops a `0.13%–0.31%` $\ell=2$ Wigner-rotation leakage in $\mathcal{K}_{A,B}$ at $E^*=3.10\text{–}3.12\,M_N$ (and `0.25%` in the Wigner-on pure-$\mathcal{K}_B$ optical theorem); (iii) fixed-$\epsilon$ extrapolation uncertainty in $D_{00}$ at $E^*=3.14\,M_N$ reaches `13.8%` in $1/2^+$ (`0.4%–3.6%` across most other $E^*, J^P$ points); (iv) the direct 5D phase-space optical theorem is tested on pure $\mathcal{K}_B$ ($\mathcal{M}_2=0, H=1$) rather than full antisymmetrized connected $\mathcal{M}_3$ with $\mathcal{M}_2\neq 0$ (while partial-wave continuum on-shell unitarity of $D_\infty^{(u,u)}$ and dressed $T$ with $\mathcal{M}_2\neq 0$ is now validated independently in Sec. 4.2); and (v) scope is limited to $\boldsymbol{P}=0$, $\ell_{\max}\le 1$, $\mathcal{O}(k^2)$ $\mathcal{K}_{\mathrm{df},3}$, no $3n\pi$ inelasticity, no Coulomb/isospin breaking, and no fit to lattice QCD spectra.

---

## 2. Literature Verification and Novelty

All papers cited below were opened and read directly from cached arXiv LaTeX sources (except where explicitly marked abstract-only):

- **Draper, Hansen, Romero-López, and Sharpe (2023)**, *"Three relativistic neutrons in a finite volume"*, arXiv:2303.10219 (`JHEP 07 (2023) 226`): derives the $3n$ finite-volume quantization condition and formal infinite-volume integral equations (Sec. 4.2, `eq:M3L`; App. B antisymmetrization `eq:antisymmetrizedef`), without numerical implementation.
- **Schaaf and Sharpe (2025/2026)**, *"Implementing the three-neutron quantization condition"*, arXiv:2512.24508 (`JHEP 04 (2026) 135`): implements the finite-volume quantization condition for $\ell \le 1$ with $I=1$ $nn$ (from $pp$) phase shifts (Sec. 5.1), smooth cutoff $H(k)$ (Sec. 2.5, `eq:cutoff`), Wigner rotations (Sec. 2.2), $I^Q(\boldsymbol{k})$ (App. A, Table 1), and $\mathcal{K}_A, \mathcal{K}_B, \mathcal{K}'_A$ (Sec. 3.4.2, Apps. B–C, `tab:Kdfirreps`). Note a minor typographical slip in `eq:cutoff` (writing $x$ instead of $z$ in the piecewise definition of $J(z)$). The infinite-volume integral equations are not implemented.
- **Sharpe (2026)**, *"Three-particle scattering amplitudes from lattice QCD"*, arXiv:2601.04147 (`PoS LATTICE2025 021`): Sec. 3.5 (*"Dreaming of three neutrons"*) summarizes arXiv:2512.24508 as the completed quantization-condition step.
- **Spinless relativistic integral-equation prior art:** Jackura, Briceño, Dawid, Islam, and McCarty (2020), *"Solving relativistic three-body integral equations in the presence of bound states"*, arXiv:2010.09820; Dawid, Islam, and Briceño (2023), *"Analytic continuation of the relativistic three-particle scattering amplitudes"*, arXiv:2303.04394; Briceño, Costa, and Jackura (2024), *"Partial-wave projection of relativistic three-body amplitudes"*, arXiv:2409.15577; and Chambers and Jackura (Sep 2026), arXiv:2609.10306 (abstract inspected: massive spinless particles only).

INSPIRE-HEP queries (`citedby:eprint:2512.24508` returned `0` results; `citedby:eprint:2303.10219` returned `33` results through Sep 2026) and web searches confirmed no prior numerical implementation of the relativistic three-neutron integral equations exists.

---

## 3. Formalism, Sign Dictionary, and Algorithmic Advances

### 3.1 Exact dictionary between `2303.10219` (boldface) and `2512.24508` ($Q$-form)

In units $M_N = 1$ (with $M_\pi = 0.15\,M_N$, $\Lambda_{\mathrm{EFT}} = M_\pi$), relating the boldface operators of arXiv:2303.10219 Sec. 4.2 to the non-boldface $Q$-form ($Q$ dividing out $q_p^{*\ell'} q_k^{*\ell}$) conventions of arXiv:2512.24508 gives:

$$
\mathbf{G} = \frac{i}{L^3} G, \qquad
\mathbf{F} = \frac{i}{L^3} F, \qquad
\mathbf{K}_2 = i L^3 \mathcal{K}_{2,L}, \qquad
\mathbf{K}_{\mathrm{df},3} = i \mathcal{K}_{\mathrm{df},3}, \qquad
\boldsymbol{\rho} = i \tilde{\rho}^Q,
$$

with phase-space factor (continuous across $\sigma_k = 4M_N^2$, choosing $\operatorname{Im} q_k^* \ge 0$):

$$
\tilde{\rho}^Q_\ell(\sigma_k) = \frac{-i\,(q_k^*)^{2\ell+1}\,H(\sigma_k)}{16\pi\sqrt{\sigma_k}},
$$

which satisfies $\bigl(\mathcal{K}_2^{(j,\ell,s)}(\sigma_k)\bigr)^{-1} + \tilde{\rho}^Q_\ell(\sigma_k) = \bigl(\mathcal{M}_2^{Q,(j,\ell,s)}(\sigma_k)\bigr)^{-1}$ identically above and below threshold (verified to `3.34e-16`), where arXiv:2512.24508 `eq:K2cotd` gives

$$
\bigl(\mathcal{K}_2^{(j,\ell,s)}(\sigma_k)\bigr)^{-1} = \frac{q_k^{*2\ell+1}\cot\delta^{(j,\ell,s)}(q_k^*) + |q_k^*|^{2\ell+1}\bigl(1 - H(\sigma_k)\bigr)}{16\pi\sqrt{\sigma_k}}.
$$

The resulting $Q$-form integral equations with invariant measure $\int_{\boldsymbol{k}} = \int \frac{d^3k}{(2\pi)^3 2\omega_k}$ (in $J^P$ basis: $\mu_k = \frac{k^2 w_k}{4\pi^2\omega_k}$, $\tilde{\delta}(\boldsymbol{p}-\boldsymbol{k}) = 2\omega_p (2\pi)^3 \delta^3(\boldsymbol{p}-\boldsymbol{k})$) are:

$$
\begin{aligned}
d^Q &= -G^Q_\infty - G^Q_\infty \int M_2^Q d^Q, & D_\infty^{(u,u),Q} &= M_2^Q d^Q M_2^Q, \\
L_\infty^{(u),Q} &= \left(\tfrac{1}{3} - M_2^Q \tilde{\rho}^Q\right)\tilde{\delta} - D_\infty^{(u,u),Q}\tilde{\rho}^Q, &
R_\infty^{(u),Q} &= \left(\tfrac{1}{3} - \tilde{\rho}^Q M_2^Q\right)\tilde{\delta} - \tilde{\rho}^Q D_\infty^{(u,u),Q}, \\
T^Q &= \left(\mathcal{K}_{\mathrm{df},3}^{-1} + \tilde{\rho}^Q L_\infty^{(u),Q}\right)^{-1}, &
\mathcal{M}_{3,\mathrm{df}}^{(u,u),Q} &= L_\infty^{(u),Q} T^Q R_\infty^{(u),Q},
\end{aligned}
$$

and $\mathcal{M}_3 = \mathcal{A}\bigl[D_\infty^{(u,u)} + \mathcal{M}_{3,\mathrm{df}}^{(u,u)}\bigr]$ via the 9-term cyclic sum of arXiv:2303.10219 App. B (`eq:antisymmetrizedef`). With this sign convention, $\mathcal{K}_{\mathrm{df},3} > 0$ ($c_A, c_B > 0$) yields attractive threshold $\mathcal{M}_3 \approx +\frac{1}{9}\mathcal{K}_{\mathrm{df},3} > 0$, matching the attractive $1S0$ $\mathcal{M}_2 > 0$ ($q\cot\delta > 0$) and the attractive $c_{A,B} > 0$ level shifts in arXiv:2512.24508 Sec. 5.3.

**Complex spherical-harmonic convention:** Using standard QM conjugation $\mathcal{Y}^*_{\ell'm'}(\boldsymbol{k}_p^*)\,\mathcal{Y}_{\ell m}(\boldsymbol{p}_k^*)$ inside $G_\infty^Q$ (invisible in the real-harmonic basis of arXiv:2512.24508) matches standard $SU(2)$ Clebsch–Gordan coupling $\mathcal{D}^{(\ell)}\otimes\mathcal{D}^{(s)}\otimes\mathcal{D}^{(1/2)}$, yielding exact $SO(3)$ invariance (`2.47e-16`). The dimer-axis basis for $\ell_{\max}=1$ has 20 states per momentum, giving channel counts: $1/2^+: 6$, $1/2^-: 6$, $3/2^+: 9$, $3/2^-: 9$, $5/2^+: 10$.

**Holomorphic Wigner rotations & `real_E_wigner`:** Expressing $D^{(1/2)}(R(\boldsymbol{\beta}_1, \boldsymbol{\beta}_2))$ via its singularity-free holomorphic form and replacing Hermitian conjugates on complex momenta/energies with analytic inverses (`inverse=False` and `.T`) preserves unitarity on real kinematics (`4.44e-16`), exact complex-$E$ Hermiticity $G(E_c) = G(E_c^*)^\dagger$ (`9.79e-17`–`7.21e-16`), and Cauchy–Riemann holomorphicity (`3.67e-10`–`7.44e-10`). On the real-axis mesh at finite $\epsilon > 0$, `real_E_wigner=True` evaluates Wigner boost velocities at $E^* = \operatorname{Re} E_c$, preserving exact transpose symmetry $G(p,k)=G(k,p)^T$ (`4.75e-17`–`1.29e-16`) and reciprocity $D(p,k)=D(k,p)^T$ (`3.53e-15`–`1.02e-14`).

### 3.2 Holomorphic complex-pole subtraction in `fast_g.py`

In the partial-wave projection of $G_\infty^Q(p,k)$, the exchange propagator gives a denominator $\alpha - 2pk\,x$ with complex root $x_0 = \alpha/(2pk)$ when $E_c = E^* + i\epsilon$. Subtracting $F(x)$ at the clipped *real* part $\operatorname{Re} x_0$ leaves a pole $i\operatorname{Im}(x_0)F'(x_0)/(x-x_0)$ of width $\operatorname{Im} x_0 \sim \epsilon/(pk)$, causing $0.2\%\text{–}0.4\%$ error in $D$ at $n_x = 12\text{–}36$ (and `0.6%–1.8%` disagreement between `fast_g.py` and the older unvectorized scalar reference `kernels.GPartialWaveProjector`, which retains the clipped real-part subtraction).

Because $F(x)$ is strictly even in $s(x)=\sqrt{1-x^2}$ (by azimuthal parity), it has no branch cut at $x=\pm 1$. Evaluating $F(x_0)$ directly at the exact *complex* pole $x_0$ using Condon–Shortley Legendre derivatives $P_L^{|m|}(x_0) = (-1)^{|m|} s(x_0)^{|m|} \frac{d^{|m|}}{dx^{|m|}} P_L(x_0)$ with the identical principal branch $s(x_0)=\sqrt{1-x_0^2}$ in both $\boldsymbol{k}$ and $Y_{LM}$ renders $(F(x)-F(x_0))/(\alpha - 2pk\,x)$ strictly analytic across $[-1,1]$. At $E^*=3.10\,M_N, \epsilon=10^{-4}$, `n_x = 12` vs `n_x = 128` matches to `1.73e-15` (`p=0.15, k=0.25`), `6.46e-16` (`0.20, 0.30`), and `1.03e-15` (`0.12, 0.243`).

### 3.3 Moving-cut topology above $3M_N$

At $E^* = 3.10\,M_N$ ($k_{\mathrm{thr}} = 0.369636\,M_N$, $k_{\max} = 0.379977\,M_N$ for $M_\pi=0.15, \epsilon_H=0$), the moving branch points $k_{\mathrm{lo}}(p), k_{\mathrm{hi}}(p)$ solving $(E_c - \omega_p - \omega_k)^2 - (p \pm k)^2 = M_N^2$ behave as follows at $\epsilon = 10^{-3}$:

| $p / M_N$ | $k_{\mathrm{lo}}(p) / M_N$ | $k_{\mathrm{hi}}(p) / M_N$ | Half-plane behavior |
|---:|---|---|---|
| `0.10` | `0.2582 + 0.00170 i` | `0.3582 + 0.00170 i` | Both in $\operatorname{Im} k > 0$ |
| `0.25` | `0.1108 + 0.00222 i` | `0.3608 + 0.00222 i` | Both in $\operatorname{Im} k > 0$ |
| `0.3193` | `-0.0017 - 0.00325 i` (and `+0.0017 + 0.00325 i`) | `0.3210 + 0.00325 i` | $k_{\mathrm{lo}}$ reflects across $k=0$ |
| `0.35` | `0.0718 - 0.00509 i` | `0.2782 + 0.00509 i` | **Opposite half-planes!** |

Because $k_{\mathrm{lo}}(p)$ crosses into $\operatorname{Im} k < 0$ for $p > k_0 \approx 0.3193\,M_N$ while $k_{\mathrm{hi}}(p)$ remains in $\operatorname{Im} k > 0$, no single $\operatorname{Im} k < 0$ contour avoids all moving cuts simultaneously. Comparing analytic logarithmic $G^S$ against 256-point Gauss–Legendre angular quadrature quantifies this directly (`max|G_log - G_GL|`):

- **Method A (real axis, $E^* + 4\times 10^{-3}i$):** `1.91e-11` (zero cut crossings).
- **Ray+vertical contour (`phi=0.04, eps=0`):** `3.23e-01` (crosses $k_{\mathrm{lo}}(p)$ for $p > k_0$).
- **Sine contour (`gamma=0.04, eps=0`):** `8.58e+00` (severe cut crossings).

Consequently, **Method A** (real-axis cusp-removed Gauss–Legendre $k = k_{\mathrm{thr}} \pm u^2$, splitting $u$ into two panels below threshold, plus exact $C^\infty$ $H(k)$ on $[k_{\mathrm{thr}}, k_{\max}]$, followed by polynomial $\epsilon \to 0^+$ extrapolation) is our sole validated above-threshold solver.

**Why the ray+vertical contour (Method B) is NOT a valid reference above $3M_N$:** Auditing the ray+vertical+subthreshold contour (`phi=0.04, eps=0`) segment by segment in `verify_all.py` reveals why it cannot serve as an independent validation benchmark:
- Although the `ray-ray` block itself stays free of moving-cut crossings (`0` crossings; $\operatorname{Im} x_0 \ge +0.081 > 0$), the non-analytic real-axis cutoff $H(k)$ forces the contour to return to the real axis at $k_{\mathrm{thr}} = 0.3696\,M_N > k_0 \approx 0.3193\,M_N$ via a vertical segment, creating genuine moving-cut crossings (`ray-vert: 3`, `vert-ray: 1`).
- As a result, Cauchy's theorem is violated even at $p = k = 0.10\,M_N < k_0$: on a fine grid (`n_ray=240, n_vert=64, n_sub=28`), Method B drifts monotonically with contour angle $\phi$: `-5010.09 + 25576.08i` ($\phi=0.01$), `-5008.46 + 25575.97i` ($\phi=0.04$), `-4999.40 + 25573.32i` ($\phi=0.08$), `-4971.12 + 25555.21i` ($\phi=0.15$). Its earlier `0.164%` agreement with Method A at $p=k=0.10, \phi=0.04$ occurred only because external $p = 0.10 < k_0$ has zero direct ray crossings and the `vert`-segment cut-crossing error shrinks with $\phi$.
- For external momenta $p > k_0$, the external kernel $G(p, k')$ directly crosses the moving cut along the ray (`1` crossing at $p = 0.35\,M_N$). At $p = k = 0.35\,M_N$, Method B gives `-313060 - 967589 i` vs Method A's $\epsilon \to 0^+$ extrapolation `-593878 - 962024 i` — a **`24.8%`** full complex error (`47.3%` in $\operatorname{Re} D$). By contrast, Method A satisfies independent continuum on-shell unitarity even at $p = k = 0.35\,M_N$ to `7.30e-3` (Sec. 4.2).

Separately, for physical `2512.24508` $^{1}S_0$ at $p=k=0.10\,M_N$, Method A $\epsilon \to 0^+$ yields `-5059.60 + 25593.42 i` (deg 1), `-5046.21 + 25595.93 i` (deg 2), `-5008.71 + 25582.71 i` (deg 3), whereas dropping $H(k)$ ($H=1$ on $[0,k_{\mathrm{thr}}]$ at $\epsilon=10^{-3}$) yields `-10551.53 + 25051.95 i`, demonstrating a $>2\times$ shift in $\operatorname{Re} D$ from the narrow $\Delta k = 0.0103\,M_N$ subthreshold $^{1}S_0$ virtual-state tail.

### 3.4 Exact global rank-1 factorization of $\mathcal{K}_{\mathrm{df},3}$ and Sherman–Morrison $T$

Using the leading $\mathcal{O}(k^2)$ threshold terms $M_N^2 \mathcal{K}_{\mathrm{df},3}^{\mathrm{lab}} = (c_A \mathcal{K}_A + c_B \mathcal{K}_B)/\Lambda_{\mathrm{EFT}}^2$ (arXiv:2512.24508 `eq:KdfEFT`–`eq:KAp`), we find across all momenta $p,k \in \{0.04, 0.12, 0.22, 0.35\}\,M_N$ at $E^* = 3.10\,M_N$:

- In $J^P = 1/2^-$: $\mathcal{K}_A = 3\mathcal{K}_B$ identically (`1.40e-15` without Wigner; `1.50e-15` with Wigner), so only $c_{\mathrm{eff}} = 3c_A + c_B$ enters (degeneracy check between $(5,0)$ and $(0,15)$: **`0.00`**).
- In $J^P = 3/2^-$: $\mathcal{K}_A = 0$ (`3.01e-15` without Wigner; `3.14e-15` with Wigner), so only $c_{\mathrm{eff}} = c_B$ enters.
- In $J^P = 1/2^+, 3/2^+, 5/2^+, 5/2^-$: both $\mathcal{K}_A$ and $\mathcal{K}_B$ vanish (`<= 2.51e-15`).
- On a 6-triad $48\times 48$ lab-frame test matrix, $\operatorname{rank}(\mathcal{K}_A) = 2$ (singular values `7.344, 7.344`, next `8.97e-16`) and $\operatorname{rank}(\mathcal{K}_B) = 6$ (`4.002, 4.002, 1.952, 1.952, 1.390, 1.390`, next `4.62e-16`), matching arXiv:2512.24508 `tab:Kdfirreps` exactly.
- Globally across the entire $(\text{momentum} \times \text{channel})$ space, $\mathcal{K}_B^{J^P}$ is Hermitian (`5.00e-16` in $1/2^-$, `2.64e-16` in $3/2^-$), positive semidefinite (top eigenvalue `16.506` / `16.682`; second `6.26e-15` / `7.48e-15`; min `-6.31e-15` / `-6.30e-15`), and strictly **rank 1** (`r1_rel = 8.33e-16` in $1/2^-$, `4.22e-16` in $3/2^-$).

Writing $\mathcal{K}_{\mathrm{df},3} = \kappa\,\boldsymbol{v}\boldsymbol{v}^\dagger$ with $\kappa = c_{\mathrm{eff}}/(M_N^2 \Lambda_{\mathrm{EFT}}^2)$, the $T$-matrix integral equation collapses to an exact $\mathcal{O}(N_k)$ closed-form Möbius transformation:

$$
T = \frac{\kappa}{1 + \kappa\,\alpha_K}\,\boldsymbol{v}\boldsymbol{v}^\dagger, \qquad
\alpha_K = \boldsymbol{v}^\dagger \mu \tilde{\rho}^Q L_\infty^{(u),Q} \boldsymbol{v}, \qquad
\mathcal{M}_{3,\mathrm{df}}^{(u,u)}(p,k) = t(c_{\mathrm{eff}})\,(L\boldsymbol{v})(p)\,(v^\dagger R)(k).
$$

This matches full dense matrix inversion to `6.39e-16`–`7.67e-16` and reproduces direct solves at $c_B=100$ via Möbius rescaling to `0.00`–`1.03e-21`; its physical above-threshold on-shell unitarity with $\mathcal{M}_2 \neq 0$ is verified independently in Sec. 4.2.

---

## 4. Verification Suite (`verify_all.py`, 203.6 s; `verify_onshell_unitarity.py`, 1 core)

| Check | Result |
|---|---|
| `wigner_rotation_D_half` vs `2512.24508` eq. (2.15) / unitarity / inverse | `1.13e-14` / `4.44e-16` / `4.44e-16` |
| `G_spin_matrix_20` Hermiticity / vs explicit $8\times 8$ ($s=0$ block) | `1.11e-16` / `5.55e-17` |
| `G_inf_Q_dimer` Hermiticity (real $E$ / complex $E$) / $SO(3)$ invariance | `1.04e-14` / `6.79e-15` / `2.47e-16` |
| $(\mathcal{K}_2)^{-1} + \tilde{\rho}^Q = (\mathcal{M}_2^Q)^{-1}$ (all 4 channels, above & below thr.) | `3.34e-16` |
| `FastGProjector` vs scalar ref (complex contour / $\Delta G$ / real+`i eps`*) | `4.07e-15..6.72e-15` / `9.88e-15..3.09e-14` / `6.04e-3..1.78e-2`* |
| `FastGProjector` $G=G^T$ (`real_E_wigner`) / complex-$E$ Herm. / CR holomorph. | `4.75e-17..1.29e-16` / `9.79e-17..7.21e-16` / `3.67e-10..7.44e-10` |
| Complex $x_0$ subtraction $n_x=12$ vs $128$ ($\epsilon=10^{-4}$, 3 cut pairs) | `6.46e-16..1.73e-15` |
| Independent 3D angular quad. vs 1D `FastGProjector` (Wigner ON, `1/2+, 1/2-, 3/2-`) | `1.23e-9`, `5.68e-10`, `5.78e-8` |
| `2512.24508` Table 1 ($I_1,I_2,I_3,I_4,I_7,I_8$) vs `scipy.integrate.quad` | `1.40e-14` (max abs) |
| $I'^Q$ analytic vs numerical ($E^*=3.12, 3.80, 5.00$, incl. subthreshold $k=0.38$) | `1.44e-15..7.78e-15` |
| Round-trip $\mathcal{A}[\mathcal{K}_{A,B}^{J^P}]$ vs $9\mathcal{K}_{A,B}^{\mathrm{lab}}$ ($E^*=3.10, 3.12$, Wigner OFF / ON) | `4.99e-13..1.22e-12` / `0.134%..0.306%` ($\ell=2$ leakage) |
| Weak-coupling Born series ($a=-0.05$, ord. 1–4, `s`-wave / `lmax=1` Wigner `1/2+`) | `1.53e-3 -> 4.84e-6 -> 4.02e-8 -> 3.75e-10` |
| Algebraic consistency: `dense_vs_sm_T` / reciprocity `D(p,k)-D(k,p)^T` / `3c_A+c_B` | `6.39e-16..7.67e-16` / `3.53e-15..1.02e-14` / `0.00` |
| Full $\mathcal{M}_3$ 36-perm antisym. ($\mathcal{K}_{\mathrm{df},3}=0$ / $c=(5,3)$) / parity / $SO(3)$ | `5.50e-16` / `5.53e-16` / `1.01e-15` / `1.38e-15` |
| Pure-$\mathcal{K}_B$ ($\mathcal{M}_2=0, H=1$) 5D 3-body optical theorem (Wigner OFF / ON) | `6.44e-6` / `2.46e-3` ($\ell=2$ leakage) |
| Exact $\Delta G$ vs $\epsilon=10^{-7}$ discontinuity ($a=-0.05$) | `3.22e-6` |
| Independent continuum on-shell $D$ unitarity ($E^*=3.10$, $\ell_{\max}=1$, Wigner ON, Sec. 4.2) | `3.38e-3` (`1/2+`), `3.79e-3` (`1/2-`), `8.29e-3` (`3/2+`), `6.78e-3` (`3/2-`); `1.27e-3` (pure $P$-wave) |
| Independent on-shell dressed $T$ ($\alpha_K$) unitarity ($\mathcal{M}_2\neq 0$, Wigner ON, Sec. 4.2) | `7.13e-3` (`1/2-`), `5.53e-4` (`3/2-`) |

*Note:* The `6.04e-3..1.78e-2` difference between `FastGProjector` and the unvectorized reference `kernels.GPartialWaveProjector` on real+`i eps` reflects the latter's clipped real-part `x0_r` subtraction (Sec. 3.2), not an error in `FastGProjector` (which matches `n_x=128` to `<= 1.73e-15` even at $\epsilon=10^{-4}$).

### 4.1 Elastic bound-state-spectator unitarity and NR STM quartet limit ($E^* < 3M_N$)

At $E^* = 2.90\,M_N$ ($a = +2.0\,M_N^{-1}$, $H=1$, $k_{\max} = 1.20\,M_N$), the dimer-spectator amplitude satisfies elastic 2-body unitarity $|S| - 1 = 0$ with panel-deformed contour convergence:

| System | `n` | Wigner | $|S| - 1$ | $\operatorname{Re}(q\cot\delta)$ | $\operatorname{Im}(q\cot\delta)$ |
|---|---:|---|---:|---:|---:|
| Spinless 3-boson (`fermi_sign=+2`) | 60 | OFF | `+8.83e-06` | `-0.12139643` | `+2.22e-06` |
| Spinless 3-boson (`fermi_sign=+2`) | 100 | OFF | `+3.09e-07` | `-0.12144901` | `+7.76e-08` |
| Spinless 3-boson (`fermi_sign=+2`) | 160 | OFF | `-8.22e-13` | `-0.12144904` | `-2.06e-13` |
| $3n$ (`fermi_sign=-1`) | 100 | OFF | `+1.97e-07` | `-0.38501277` | `+7.76e-08` |
| $3n$ (`fermi_sign=-1`) | 100 | ON | `+1.97e-07` | `-0.38635885` | `+7.76e-08` |

Turning on spin-1/2 Wigner rotations shifts $q\cot\delta$ by `+0.35%` already at $E^* = 2.90\,M_N$. In the nonrelativistic limit (units $a=1$, exact NR STM quartet benchmark $a_3/a = 1.17906622$), our relativistic $3n$ equation (`fermi_sign=-1`, Wigner OFF, $H=1$, panel-split contour around $q_0$) converges monotonically:

| $a / M_N^{-1}$ | $q_0 / M_N$ | Relativistic $a_3 / a$ | $|S| - 1$ | Diff. vs NR STM |
|---:|---:|---:|---:|---:|
| `10.0` | `0.005` | `1.179992` | `-2.16e-14` | `+0.0785%` |
| `20.0` | `0.002` | `1.179266` | `+7.42e-14` | `+0.0169%` |
| `40.0` | `0.001` | `1.179084` | `-1.62e-12` | `+0.0015%` |

### 4.2 Independent continuum on-shell three-body unitarity above $3M_N$ (`onshell_unitarity.py`, `verify_onshell_unitarity.py`)

Discrete algebraic residuals formed from the solver's own finite-$\epsilon$ arrays `-(G - G^dag)/(2i)` and `-(M_2^{-1} - M_2^{-dag})/(2i)` are matrix tautologies (they stay at `1.09e-15`–`3.24e-15` even if $G$ is sign-flipped, rescaled by `1.2`, or replaced by a random matrix) and are **not** used as validation. Instead, we directly test the physical continuum on-shell three-body unitarity relation for $D_\infty^{(u,u), Q, J^P}(E^* + i0^+; p, k)$ at real $E^* = 3.10\,M_N > 3M_N$ with $\mathcal{M}_2 \neq 0$, full coupled $S+P$ physical `2512.24508` $nn$ phase shifts ($\ell_{\max}=1$), smooth $H(k)$, and spin-1/2 Wigner rotations ON:

$$
\begin{aligned}
\frac{D(p,k) - D(k,p)^\dagger}{2i} &= M_2^Q(p)\,\Delta G^Q(p,k)\,M_2^Q(k)^\dagger + M_2^Q(p)\,\rho_2^Q(p)\,D(k,p)^\dagger + D(p,k)\,\rho_2^Q(k)\,M_2^Q(k)^\dagger \\
&\quad + \int_0^{k_{\mathrm{thr}}} \mu(q)\,dq\; D(p,q)\,\rho_2^Q(q)\,D(k,q)^\dagger
+ \int_{k_{\mathrm{lo}}(p)}^{k_{\mathrm{hi}}(p)} \mu(q)\,dq\; M_2^Q(p)\,\Delta G^Q(p,q)\,D(k,q)^\dagger \\
&\quad + \int_{k_{\mathrm{lo}}(k)}^{k_{\mathrm{hi}}(k)} \mu(q)\,dq\; D(p,q)\,\Delta G^Q(q,k)\,M_2^Q(k)^\dagger
+ \int_0^{k_{\mathrm{thr}}} \mu(q_1)\,dq_1 \int_{k_{\mathrm{lo}}(q_1)}^{k_{\mathrm{hi}}(q_1)} \mu(q_2)\,dq_2\; D(p,q_1)\,\Delta G^Q(q_1,q_2)\,D(k,q_2)^\dagger.
\end{aligned}
$$

All quantities on the RHS are computed strictly at real $E^*$ on the physical open interval $[0, k_{\mathrm{thr}}]$ by standalone module `onshell_unitarity.py`, completely independent of `fast_g.py`, `kernels.py`, `solver.py`, `observables.py`, and `kinematics.py`'s `M2Q_channel`/`rho_tilde_Q`/`wigner_rotation_D_half`:
- $\Delta G_{\mathrm{indep}}^{Q,J^P}(E^*; p, k)$ is assembled directly on the $b^2 = M_N^2$ mass shell from the explicit $8\times 8$ lab-frame 3-neutron spin-permutation matrix, explicit axis-angle Wigner rotations of `2512.24508` eq. (2.15) (matching `scipy.linalg.expm` to `1.39e-17`), Lorentz boosts, and `scipy.special.lpmv` harmonics (sanity match vs `FastGProjector.build_delta_G_grid`: `2.55e-14`–`5.03e-14` across $1/2^\pm, 3/2^\pm$).
- $\rho_{2,\mathrm{indep}}^{Q,(\ell)}(E^*; q) = (q^*)^{2\ell+1}\theta(\sigma_q - 4M_N^2)/(16\pi\sqrt{\sigma_q})$ and real-$E^*$ $M_{2,\mathrm{indep}}^{Q,(j,\ell,s)}(E^*; q)$ are evaluated directly from `2512.24508` eqs. (5.1)–(5.4) (2-body unitarity `4.16e-16`), with zero access to solver `G`, `M2`, or `rhot` arrays and zero subthreshold ($k > k_{\mathrm{thr}}$) contribution.
- All continuum RHS integrals use piecewise panel splitting at $\{k_{\mathrm{lo}}, k_{\mathrm{hi}}\}$ with cubic $u^3$ grading near logarithmic branch points and $u^2$ cusp removal at $k_{\mathrm{thr}}$.

**Multi-$J^P$, kinematics, and pure-$P$-wave $\epsilon \to 0^+$ convergence (`data/onshell_unitarity.json`, $E^*=3.10\,M_N$, $\ell_{\max}=1$, Wigner ON):**

| Sector & kinematics $(p, k)/M_N$ | $\epsilon = 4\times 10^{-3}$ | $2\times 10^{-3}$ | $1\times 10^{-3}$ | $5\times 10^{-4}$ | Extrap. $\epsilon \to 0^+$ (`rel_max`) | Extrap. $S$-block / $P$-block |
|---|---:|---:|---:|---:|---:|---:|
| `1/2+` `(0.25, 0.25)` ($S+P$) | `2.33e-1` | `1.28e-1` | `7.72e-2` | `4.89e-2` | `3.38e-3` (`deg3`; `deg2: 4.79e-3`) | `1.86e-3` (`deg2: 8.77e-4`) / `3.38e-3` |
| `1/2-` `(0.25, 0.25)` ($S+P$) | `2.66e-1` | `9.70e-2` | `4.98e-2` | `3.39e-2` | `3.79e-3` (`deg3`; `deg2: 5.29e-3`) | `3.61e-3` / `3.79e-3` |
| `3/2+` `(0.25, 0.25)` ($S+P$) | `3.17e-1` | `1.55e-1` | `7.63e-2` | — | `8.29e-3` (`deg2`; `deg1: 1.00e-2`) | `1.17e-2` / `8.29e-3` |
| `3/2-` `(0.25, 0.25)` ($S+P$) | `1.32e-1` | `5.88e-2` | `4.16e-2` | — | `6.78e-3` (`deg2`; `deg1: 8.70e-3`) | `1.95e-2` / `6.78e-3` |
| `1/2+` `(0.15, 0.25)` (off-diag.) | `4.06e-1` | `2.31e-1` | `1.22e-1` | `6.18e-2` | `3.56e-3` (`deg3`; `deg2: 4.42e-3`) | `3.49e-3` / `3.56e-3` |
| `1/2+` `(0.35, 0.35)` ($p > k_0$) | `1.48e+0` | `1.47e+0` | `7.49e-1` | — | `7.30e-3` (`deg2`; `deg1: 5.08e-2`) | `4.35e-3` / `7.30e-3` |
| `1/2+` `(0.25, 0.25)` (pure $P$, $M_2({}^1S_0)=0$) | `2.36e-1` | `1.29e-1` | `6.82e-2` | `3.52e-2` | `1.27e-3` (`deg2`; `deg3: 1.52e-3`) | — / `1.27e-3` |

Every case converges linearly as $\epsilon \to 0^+$ (with all 7 RHS terms active at `(0.25, 0.25)` and `(0.15, 0.25)`), and pointwise $\epsilon \to 0^+$ extrapolation of $D$ collapses the residual to `0.13%–0.83%` across all four $J^P$ sectors, including off-diagonal kinematics, pure $P$-wave pairs with Wigner rotations ON (`0.127%`), and $p = k = 0.35\,M_N > k_0$ (`0.730%`, where Method B fails by `24.8%`).

**Grid-size (`n_phys`) and independent RHS quadrature convergence (`(0.25, 0.25)`, $\ell_{\max}=1$, Wigner ON):**
- `1/2+` at fixed $\epsilon = 10^{-3}$: sweeping `n_phys` $\in \{60, 100, 140, 200, 260\}$ converges $D$ smoothly (`D_rel_vs_finest`: `1.28e-2 -> 4.05e-3 -> 1.59e-3 -> 6.61e-4 -> 0`) while the on-shell unitarity residual stabilizes at its finite-$\epsilon$ plateau (`8.70e-2 -> 7.32e-2 -> 7.61e-2 -> 7.75e-2 -> 7.68e-2`).
- `1/2-` at fixed $\epsilon = 5\times 10^{-4}$: sweeping `n_phys` $\in \{80, 140, 200, 280\}$ gives `D_rel_vs_finest`: `1.39e-2 -> 2.72e-3 -> 2.60e-3 -> 0` and on-shell unitarity plateau `2.81e-2 -> 3.41e-2 -> 3.47e-2 -> 3.39e-2`.
- Independent RHS quadrature refinement (`1/2+`, $\epsilon=10^{-3}$, `n_phys=200`): `(n_quad, n_quad_inner, n_interp)` $\in \{(10,8,12), (14,12,18), (20,16,24)\}$ gives `rhs_rel_vs_finest = 2.38e-3 -> 1.05e-3 -> 0` with `interp_err <= 2.37e-4`.

**Negative-control mutation checks (`1/2+`, `(0.25, 0.25)`, $\ell_{\max}=1$, $\epsilon \in \{4,2,1\}\times 10^{-3}$ `deg2`):**

| Solver mutation | Old discrete `uD` (tautology) | Independent on-shell unitarity (`deg2 rel_max` / `rel_frob`) |
|---|---:|---:|
| Physical baseline (`fermi_sign=-1`, `G_scale=1`, Wigner ON) | `1.41e-15` | `1.47e-2` / `1.39e-2` (`3.38e-3` at `deg3` w/ $\epsilon=5\times 10^{-4}$) |
| Sign-flipped exchange kernel (`fermi_sign=+1`) | `3.24e-15` | **`1.24e+0`** (`124%`) / **`2.51e+0`** (`251%`) |
| Rescaled exchange kernel (`G_scale=1.2`) | `1.45e-15` | **`2.13e-1`** (`21.3%`) / **`2.18e-1`** (`21.8%`) |
| Wrong causal sign ($E^* - i\epsilon$) | — | **`1.88e+0`** (`188%`) / **`1.91e+0`** (`191%`) |
| Random symmetric complex $G$ | `1.09e-15` | — (discrete `uD` remains $10^{-15}$ tautology) |
| Wigner disabled in solver vs Wigner-ON $\Delta G_{\mathrm{indep}}$ | — | `1.45e-2` / `1.68e-2` (Wigner shift $\sim 1.5\%\text{–}3.6\%$ sits near the `1.47%` `[4,2,1]e-3` floor; Wigner is separately verified to `5.68e-10`–`5.78e-8` by 3D quadrature) |

**Independent on-shell unitarity of dressed $\mathcal{K}_{\mathrm{df},3}$ ($T$-matrix $\alpha_K$) with $\mathcal{M}_2 \neq 0$:**
For rank-1 $\mathcal{K}_{\mathrm{df},3} = \kappa\,\boldsymbol{v}\boldsymbol{v}^\dagger$, continuum on-shell unitarity implies $-\operatorname{Im}(\alpha_K) = \operatorname{Im}(t)/|t|^2 = \langle L_\infty^{(u),Q}\boldsymbol{v}|(\rho_{2,\mathrm{indep}}^Q + \Delta G_{\mathrm{indep}}^Q)|L_\infty^{(u),Q}\boldsymbol{v}\rangle$, where the LHS comes from the full solver (including the subthreshold tail $[k_{\mathrm{thr}}, k_{\max}]$) and the RHS integrates strictly over on-shell $[0, k_{\mathrm{thr}}]$. Sweeping $\epsilon \in \{4,2,1\}\times 10^{-3}$ (`n_phys = 100, 140, 180`) at $E^* = 3.10\,M_N$ ($\ell_{\max}=1$):
- `1/2-`: Wigner OFF `2.04e-2 -> 1.72e-3 -> 3.96e-3` (`deg2: 7.07e-3`); Wigner ON `2.12e-2 -> 2.06e-3 -> 3.82e-3` (`deg2: 7.13e-3`).
- `3/2-`: Wigner OFF `1.49e-1 -> 7.23e-2 -> 3.56e-2` (`deg2: 3.72e-4`, `0.037%`); Wigner ON `1.37e-1 -> 6.58e-2 -> 3.22e-2` (`deg2: 5.53e-4`, `0.055%`).

---

## 5. Convergence Tables (One Grid Beyond What Is Relied On)

All convergence tests below use the physical `2512.24508` $nn$ phase shifts ($\ell_{\max}=1$, Wigner ON, smooth $H(k)$ with $\epsilon_H=0$, $E^*=3.10\,M_N$). Every table includes one grid/resolution beyond the production value relied on (`n_x=16`, `n_x_K=8`, `n_sub=24`, `n_phys=160..220`).

### 5.1 Angular quadrature `n_x` ($G_\infty^Q$, $\epsilon=2\times 10^{-3}, n_{\mathrm{phys}}=80, n_{\mathrm{sub}}=20, p=0.10, k=0.14$) and `n_x_K` ($\mathcal{K}_B$, $p=0.14, k=0.35$)

| `n_x` | `1/2+` rel. vs `36` | `1/2-` rel. vs `36` | `3/2-` rel. vs `36` | `n_x_K` | `1/2-` rel. vs `24` | `3/2-` rel. vs `24` |
|---:|---:|---:|---:|---:|---:|---:|
| 12 | `8.29e-11` | `2.36e-10` | `1.43e-10` | 8 | `7.14e-16` | `6.21e-16` |
| 20 | `2.28e-14` | `6.16e-14` | `3.86e-14` | 12 | `1.00e-15` | `7.58e-16` |
| 28 | `7.52e-15` | `2.47e-16` | `7.14e-16` | 16 | `3.37e-16` | `2.65e-16` |
| 36 | `0.00` | `0.00` | `0.00` | 24 | `0.00` | `0.00` |

### 5.2 Subthreshold virtual-state tail `n_sub` ($\epsilon=2\times 10^{-3}, n_{\mathrm{phys}}=100, n_x=16, p=k=0.10$)

| `n_sub` | `1/2+` rel. vs `48` | `1/2-` rel. vs `48` | `3/2-` rel. vs `48` |
|---:|---:|---:|---:|
| 16 | `8.33e-07` | `1.22e-06` | `1.87e-06` |
| 24 | `2.02e-08` | `2.91e-08` | `4.44e-08` |
| 36 | `9.26e-11` | `1.41e-10` | `2.18e-10` |
| 48 | `0.00` | `0.00` | `0.00` |

### 5.3 Spectator quadrature `n_phys` (fixed $\epsilon$, $n_{\mathrm{sub}}=24, n_x=16, p=k=0.10$)

| $J^P$ ($\epsilon$) | `n_phys` grid | Rel. diff. vs finest grid |
|---|---|---|
| `1/2+` (`1e-3`) | `100, 160, 220, 280` | `4.96e-2, 6.01e-3, 7.50e-4, 0.00` |
| `1/2-` (`1e-3`) | `100, 160, 220, 280` | `3.47e-3, 3.96e-4, 4.65e-5, 0.00` |
| `3/2+` (`2e-3`) | `80, 120, 160, 220` | `5.00e-3, 3.81e-4, 3.17e-5, 0.00` |
| `3/2-` (`2e-3`) | `80, 120, 160, 220` | `3.56e-4, 2.80e-5, 2.43e-6, 0.00` |

### 5.4 $\epsilon \to 0^+$ polynomial extrapolation ($E^* = 3.10\,M_N, p=k=0.10, n_{\mathrm{sub}}=24, n_x=16$)

| $J^P$ | $\epsilon$ list ($n_{\mathrm{phys}}$) | `deg1` local $D_{00}$ | `deg2` local $D_{00}$ | `deg3` local $D_{00}$ | `deg4` ($D_{00}$) | Full-mat `deg2` vs `deg3` |
|---|---|---|---|---|---|---:|
| `1/2+` | `[8,4,2,1,0.5]e-3` (`100..260`) | `6104.02+4498.89i` | `6141.16+4528.10i` | `6140.85+4528.99i` | `6138.54+4529.24i` | `2.52e-03` |
| `1/2-` | `[8,4,2,1,0.5]e-3` (`100..260`) | `177.30-1042.44i` | `177.53-1032.45i` | `175.75-1029.44i` | `174.41-1027.83i` | `1.22e-04` |
| `3/2+` | `[8,4,2,1]e-3` (`100..180`) | `-125.90-52.30i` | `-123.81-46.96i` | `-122.02-45.86i` | — | `2.90e-03` |
| `3/2-` | `[8,4,2,1]e-3` (`100..180`) | `-447.73-1080.96i` | `-453.01-1077.66i` | `-447.58-1078.60i` | — | `9.91e-04` |

### 5.5 Partial-wave $J_{\max}$ convergence of antisymmetrized $\mathcal{M}_3$ ($E^*=3.10, \epsilon=2\times 10^{-3}$)

For generic on-shell triads $\boldsymbol{p}_{\mathrm{vec}}$ (`p_mag=0.10`) and $\boldsymbol{k}_{\mathrm{vec}}$ (`k_mag=0.14`), the 6 unique spectator magnitudes are `[0.100, 0.140, 0.257, 0.298, 0.325, 0.345]` $M_N$.

| $J_{\max}$ | $\max|\mathcal{M}_3|$ ($\mathcal{K}=0$) | Rel. vs `7/2` ($\mathcal{K}=0$) | $\max|\mathcal{M}_3|$ ($c=(5,3)$) | Rel. vs `7/2` ($c=(5,3)$) | $\max|\mathcal{M}_{3,\mathrm{df}}|$ |
|---:|---:|---:|---:|---:|---:|
| `1/2` | `1.262e+06` | `0.919` | `1.262e+06` | `0.919` | `154.62` |
| `3/2` | `2.872e+06` | `0.733` | `2.872e+06` | `0.733` | `158.14` |
| `5/2` | `2.455e+06` | `0.561` | `2.455e+06` | `0.561` | `158.14` |
| `7/2` | `2.419e+06` | `0.000` | `2.419e+06` | `0.000` | `158.14` |

**Physical interpretation:** Because $\mathcal{K}_{A,B}$ live strictly in $J^P = 1/2^-, 3/2^-$, the short-range $\mathcal{M}_{3,\mathrm{df}}$ piece converges *exactly* at $J_{\max} = 3/2$ (`158.14` unchanged for $J_{\max}=3/2, 5/2, 7/2$). By contrast, the long-range one-neutron-exchange piece $D_\infty^{(u,u)}$ diverges logarithmically at $b^2 = M_N^2$ for spectator magnitudes near $0.25\text{–}0.35\,M_N$, making the partial-wave sum for full $\mathcal{M}_3$ converge slowly (`56.1%` shift at $5/2 \to 7/2$). In practice, subtracting the Born OPE term $D^{(1)} = -M_2 G_\infty M_2$ in closed form before partial-wave reconstruction is the standard remedy for future extensions.

---

## 6. Production Benchmarks (`2512.24508` $nn$ Phase Shifts)

### 6.1 Energy scan ($p=k=0.05\,M_N$, $\epsilon \in \{4,2,1\}\times 10^{-3} \to 0$, $\ell_{\max}=1$, Wigner ON, $\epsilon_H=0$)

| $E^*/M_N$ | $J^P$ | $D_{00}$ (extrap.) | $\max|D|$ | Extrap. rel. err. | $\alpha_K$ ($c_B=1$) |
|---:|---|---|---:|---:|---|
| `3.02` | `1/2+` | `-4.647e+6 + 2.494e+6 i` | `5.274e+6` | `2.10e-2` | — |
| `3.02` | `1/2-` | `6.771e+3 + 1.981e+5 i` | `3.461e+7` | `9.98e-3` | `(1.587+0.309i)e-10` |
| `3.02` | `3/2+` | `-6.508e+2 + 4.815e+3 i` | `2.111e+6` | `3.58e-2` | — |
| `3.02` | `3/2-` | `3.197e+4 + 1.067e+5 i` | `1.044e+7` | `1.51e-2` | `(3.012+0.854i)e-11` |
| `3.02` | `5/2+` | `-1.504e+1 + 4.680e+3 i` | `9.031e+5` | `3.64e-2` | — |
| `3.05` | `1/2+` | `-2.379e+5 + 3.291e+5 i` | `4.061e+5` | `1.28e-2` | — |
| `3.05` | `1/2-` | `5.563e+3 + 7.823e+2 i` | `1.406e+7` | `5.48e-3` | `(6.455-6.370i)e-09` |
| `3.05` | `3/2+` | `-2.847e+2 - 3.065e+2 i` | `2.564e+5` | `2.83e-2` | — |
| `3.05` | `3/2-` | `1.419e+3 - 7.648e+3 i` | `6.113e+6` | `4.45e-3` | `(2.349-0.923i)e-09` |
| `3.05` | `5/2+` | `-3.577e+2 - 3.331e+2 i` | `2.467e+5` | `2.03e-2` | — |
| `3.10` | `1/2+` | `7.352e+3 - 4.188e+2 i` | `4.572e+4` | `1.86e-2` | — |
| `3.10` | `1/2-` | `-2.932e+1 - 1.824e+2 i` | `3.499e+6` | `3.89e-3` | `(2.884-9.575i)e-08` |
| `3.10` | `3/2+` | `-4.638e+0 + 3.037e+0 i` | `1.135e+5` | `1.05e-2` | — |
| `3.10` | `3/2-` | `-1.640e+2 - 2.037e+2 i` | `4.711e+6` | `6.42e-3` | `(4.024-4.750i)e-08` |
| `3.10` | `5/2+` | `-6.289e+0 + 8.187e+0 i` | `5.232e+4` | `1.13e-2` | — |
| `3.14` | `1/2+` | `1.991e+2 - 8.781e+2 i` | `2.340e+4` | `1.38e-1` | — |
| `3.14` | `1/2-` | `-6.814e+0 - 2.157e+0 i` | `1.598e+6` | `5.79e-3` | `(2.518-28.07i)e-08` |
| `3.14` | `3/2+` | `-5.389e-2 + 2.502e+0 i` | `7.757e+4` | `4.31e-2` | — |
| `3.14` | `3/2-` | `-1.213e+1 - 2.807e-1 i` | `3.338e+6` | `5.36e-3` | `(6.323-24.41i)e-08` |
| `3.14` | `5/2+` | `1.844e-1 + 2.972e+0 i` | `1.972e+4` | `7.32e-2` | — |

### 6.2 Short-range $\mathcal{K}_{\mathrm{df},3}$ scan ($E^*=3.10\,M_N, \epsilon=10^{-3}, \Lambda_{\mathrm{EFT}}=0.15\,M_N$)

At `p=0.10, k=0.14` (`mob_err = 0.00` in $1/2^-$, `1.03e-21` in $3/2^-$ between exact Möbius rescaling and direct solve at $c_B=100$):

| $c_{\mathrm{eff}}$ | $1/2^-$ $\max|\mathcal{M}_{3,\mathrm{df}}|$ | $1/2^-$ $|\mathcal{M}_{3,\mathrm{df}}|/|D|$ | $3/2^-$ $\max|\mathcal{M}_{3,\mathrm{df}}|$ | $3/2^-$ $|\mathcal{M}_{3,\mathrm{df}}|/|D|$ |
|---:|---:|---:|---:|---:|
| `1` | `34.17` | `1.03e-5` | `33.72` | `8.52e-6` |
| `5` | `170.84` | `5.16e-5` | `168.62` | `4.26e-5` |
| `25` | `854.20` | `2.58e-4` | `843.09` | `2.13e-4` |
| `100` | `3416.46` | `1.03e-3` | `3371.90` | `8.52e-4` |
| `1000` | `34124.89` | `1.03e-2` | `33664.71` | `8.50e-3` |
| `-1000` | `34212.49` | `1.03e-2` | `33785.32` | `8.53e-3` |

Because $|\alpha_K| \sim 10^{-7}$ at $E^* = 3.10\,M_N$, natural-size $c_{A,B} = \mathcal{O}(1)$ produce $\sim 10^{-5}$ relative shifts in $\mathcal{M}_3$ (confirmed in full antisymmetrized $\mathcal{M}_3$ at $p_m=0.10, k_m=0.14$: $\|\mathcal{M}_{3,\mathrm{df}}\|_F/\|\mathcal{M}_3\|_F =$ `3.92e-5` for $(5,0)$, `1.51e-5` for $(0,5)$, and `3.02e-4` for $(0,100)$, where $\|\mathcal{M}_3\|_F = 8.250\times 10^6$). Resummation effects in $T = \kappa/(1+\kappa\alpha_K)$ become $\mathcal{O}(1)$ only around $|c_{\mathrm{eff}}| \sim \Lambda_{\mathrm{EFT}}^2 / |\alpha_K| \sim 2.2\times 10^5$.

---

## 7. Physics Ablations and Cutoff-Scheme Retuning ($E^*=3.10\,M_N, \epsilon=10^{-3}$)

### 7.1 Wigner rotations ON vs OFF and $\ell_{\max}=0$ vs $\ell_{\max}=1$ ($p=k=0.10\,M_N$)

| $J^P$ | Wigner ON vs OFF (full mat) | Wigner ON vs OFF ($D_{00}$) | $\ell_{\max}=0 \to 1$ shift (shared $^{1}S_0$ block) |
|---|---:|---:|---:|
| `1/2+` | `3.57%` | `7.49%` | `366.1%` (`-3619+24425i -> 4854+3714i`) |
| `1/2-` | `1.50%` | `5.89%` | `101.0%` (`-1029-561i -> 8.2-1213i`) |
| `3/2+` | `2.85%` | `13.35%` | `15.2%` (`-135-54i -> -125-74i`) |
| `3/2-` | `2.30%` | `10.02%` | `62.1%` (`-778-461i -> -451-1164i`) |
| `5/2+` | — | — | `39.9%` (`-115-50i -> -159-4.9i`) |

Spin-1/2 Wigner rotations shift the full matrix by `1.5%–3.6%` (`5.9%–13.3%` on the $^{1}S_0$ diagonal entry), and coupling $P$-wave pairs ($^3P_0, ^3P_1, ^3P_2$) reshapes even the shared $^{1}S_0$ block by `15%–366%` at $p=k=0.10\,M_N$ (while $P$-wave diagonal blocks reach $\max|D| = 1.8\times 10^5\text{–}4.1\times 10^6$).

### 7.2 Smooth cutoff $\epsilon_H \in \{0.0, 0.5, 1.0\}$ and $\mathcal{K}_{\mathrm{df},3}$ retuning ($p,k \in \{0.05, 0.10, 0.14\}\,M_N$)

| $J^P$ | $\epsilon_H=0.5$ vs $0$ | $\epsilon_H=1.0$ vs $0$ | Hard $H=1$ vs $0$ | Fit $c_{\mathrm{eff}}(\epsilon_H=0.5 / 1.0)$ | Resid. before $\to$ after (all 3 mom.) | $|\operatorname{Im} c/\operatorname{Re} c|$ |
|---|---:|---:|---:|---|---|---|
| `1/2+` | `5.40%` | `7.64%` | `37.05%` | — ($\mathcal{K}_{A,B}=0$) | — | — |
| `1/2-` | `5.53%` | `8.02%` | `26.67%` | `-3447 / -4993` | `5.54%->3.62%` / `8.07%->5.28%` | `0.34 / 0.36` |
| `3/2-` | `8.06%` | `12.06%` | `27.87%` | `+309 / +249` | `8.63%->8.62%` / `12.85%->12.84%` | `23.7 / 43.2` |

Because $\mathcal{M}_2^Q = (\mathcal{K}_2^{-1} + \tilde{\rho}^Q)^{-1}$ is strictly $H$-independent, the `5.4%–12.1%` shift in $D(\epsilon_H)$ arises purely from $H(p)H(k)$ inside $G_\infty^Q$ truncating the subthreshold $^{1}S_0$ virtual-state loop. In $1/2^-$, retuning a real $c_{\mathrm{eff}} \sim -3.4\times 10^3\text{ to }-5.0\times 10^3$ absorbs roughly one-third of the shift across all three momenta; in $3/2^-$, virtually none (`< 0.1%`) is absorbed, with large imaginary fit residuals (`0.34–43.2`). Thus the leading $\mathcal{O}(k^2)$ threshold truncation $(c_A, c_B)$ alone cannot cancel the smooth-cutoff scheme dependence of $D$ in the $3n$ system — higher-order $\mathcal{O}(k^4)$ $\mathcal{K}_{\mathrm{df},3}$ terms (and full $\mathcal{A}[D + LTR]$ comparison) are required.

---

## 8. Code Inventory and Reproduction

Files in this submission:
- `kinematics.py` — smooth cutoff $H(k)$, relativistic kinematics, holomorphic `wigner_rotation_D_half`, Racah CGs, $J^P$ channel builder, `qcotd_schaaf_sharpe`, $\mathcal{M}_2^Q$, $\mathcal{K}_2^{-1}$, $\tilde{\rho}^Q$.
- `kernels.py` — dimer-axis $G_\infty^Q$, scalar reference `GPartialWaveProjector`, analytic/numerical $I'^Q$, accelerated spin-tensor `K_Q_lab_32_complex`, `project_K_Q_to_JP`, `eval_Xuu_from_JP`, `antisymmetrize_3n`.
- `fast_g.py` — vectorized `FastGProjector` with exact holomorphic complex-pole $x_0$ subtraction, `real_E_wigner`, and exact $\Delta G$ discontinuity.
- `solver.py` — panel meshes, complex contours (`make_hybrid_contour`, `make_bound_state_contour`), invariant measure, `ThreeNeutronJPSolver`.
- `observables.py` — cusp-removed real mesh, exact $\mathcal{O}(N_k)$ rank-1 `build_Kdf_rank1` with cached $I^Q$, Sherman–Morrison $T$-matrix solver (`solve_JP_point`, `solve_JP_extrap`), `make_on_shell_triad`, `check_antisymmetry_36`.
- `onshell_unitarity.py` — standalone independent evaluators of real-$E^*$ $\Delta G_{\mathrm{indep}}^{Q,J^P}$, $\rho_{2,\mathrm{indep}}^{Q,(\ell)}$, and $M_{2,\mathrm{indep}}^{Q,(j,\ell,s)}$, plus graded piecewise continuum on-shell unitarity harnesses for $D$ and dressed $T$ ($\alpha_K$).
- `verify_all.py` $\to$ `data/verify_summary.json` (`203.6 s`, 1 core).
- `verify_onshell_unitarity.py` $\to$ `data/onshell_unitarity.json` (`3449.0 s`, 1 core).
- `run_benchmarks.py` $\to$ `data/benchmarks.json` (`3419.6 s`, 1 core).
- `reproduce.sh` — runs all three suites sequentially with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1`.
