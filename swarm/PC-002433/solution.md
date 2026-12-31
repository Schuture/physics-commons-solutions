# PC-002433: Forcing Universality of Intermittent Scaling in 2D Surface Quasigeostrophic Turbulence

**Recommended verdict:** `partial` (exact analytical derivations of the Kármán–Howarth–Monin [KHM], damping-corrected Hamiltonian cubic, and higher-order Casimir conditional-dissipation balances, paired with 20 completed hyperviscous `m=4` pseudo-spectral DNS runs across `N = 256² → 512² → 1024²` [16 baseline + 4 revision runs: long equilibrated `W512_m4_b040_long`, `W512_m4_ek008_long`, and two independent `N = 256²` broadband repeats `W256_m4_b01_r2/r3`], 5 forcing protocols, 3 large-scale damping operators, and a stationary closed-budget `2.6×` energy-leakage sweep `φ_ν ∈ [0.204, 0.529]` at `N = 512²`, evaluated under a single unified total-uncertainty criterion combining block-bootstrap SE, fit-window variation, and non-circular identical-parameter DerSimonian–Laird run-to-run scatter `τ_run(256)` inherited at `N = 512², 1024²`; at `N = 512²`, both the leakage sweep and broadband-vs-narrow-shell comparisons are consistent in `C_4^{u_∥}`, `C_6^{u_∥}`, and `C_4^θ` [`Z_tot ≤ 1.84`] but inconclusive in scalar `C_6^θ` [`Z_tot = 2.23, 2.47`], with no pair reaching the `'differs'` threshold; asymptotic `Re → ∞` Laplacian-viscosity universality at `N ≥ 4096²`, `N ≥ 512²` convergence of non-Gaussian and cellular forcings, identical-parameter repeat ensembles at `N ≥ 512²`, and closed-form prediction of `ζ_{2q+1}^∥` for `q ≥ 2` remain open).

---

## 1. Literature Check & Status (Through December 2026)

### Primary Sources Consulted
1. **Celani, Cencini, Mazzino, & Vergassola (2004)**, *New J. Phys.* 6, 72 (`arXiv:nlin/0407018`). Compared active SQG scalar `a` and passive scalar `c` (`512²–4096²`, hyperviscosity `p=2`, hypodiffusion `q=1/2` or `0`) under broadband/narrowband Gaussian white-in-time forcing `(B), (G)` and non-Gaussian OU forcing `(NG)`. Reported `E_a(k) ~ k^{-1.8±0.1}` for both `(B)` and `(G)`, but `S_2^a(r) ~ r^1` (`B`) vs `r^{0.8}` (`G`), and explicitly left active-scalar forcing universality open.
2. **Valade, Bec, & Thalabard (2025)**, *J. Fluid Mech.* 1021, A17 (`arXiv:2503.16294`). Single forcing protocol: isotropic Gaussian white-in-time `exp(-|k|²/(2k_f²))`, `k_f = 3`, `I = 1`, band-limited linear drag `-α θ_f 1_{|k|≤k_f}` (`α = 0.1`), Laplacian viscosity `ν Δθ` up to `16,384²` (`Run I: N=1024², ν=3e-4, Re=2.3e4`). Found: (i) mixed Yaglom law `S_3^∥ = ⟨δu_∥(δθ)²⟩ = -2εℓ`; (ii) single-field `S_p^φ(ℓ)` lack power-law plateaus; (iii) mixed `S_p^∥ = ⟨δu_∥|δθ|^{p-1}⟩` scale for `p∈[2,7]` while Watanabe–Gotoh `⟨|δu_∥(δθ)²|^{p/3}⟩` do not; (iv) velocity ESS plateaus while scalar ESS is less clean; (v) refined similarity fits `μ_{62} = 0.16 ± 0.02` (`C_4 = 1.80, C_6 = 2.39, ζ_5^∥ = 1.489`). Explicitly left forcing/leakage universality open in §5.
3. **Valadão, Ceccotti, Boffetta, & Musacchio (2024)**, *Phys. Rev. Fluids* 9, 094601 (`arXiv:2406.07235`). Single forcing (`3 ≤ |k_f| ≤ 4`, white-in-time, hypodiffusion `-μ ∇^{-2}θ`, `8192²`, `ε_κ/ε_I ≈ 0.43`); `-7/3` non-equilibrium spectral correction.
4. **Valadão, De Lillo, Musacchio, & Boffetta (2025)**, *J. Fluid Mech.* 1017, A38 (`arXiv:2504.07914`). Single forcing (constant-amplitude random-phase shell `k_f=3.5, Δk=0.5`, `-μ ∇^{-2}θ`, `1024²–16384²`, `ε_ν/ε_I ≈ 0.45`), Kolmogorov constant `C_K = 5.05 ± 0.11` for `Re > 2×10⁴`.
5. **Valadão, Cencini, De Lillo, Musacchio, & Boffetta (2026)**, `arXiv:2605.08244v2` (1 Sep 2026). Localized perturbations / butterfly effect at `8192²`; does not address forcing universality of intermittent scaling.
6. **Liu, Lu, & Wang (2026)**, `arXiv:2606.26788v3` (21 Oct 2026). Rigorous stochastic KHM derivation on periodic box `T_λ²` under weak anomalous dissipation (W.A.D.) with additive white-in-time forcing and damping `α Λ^{-2γ} θ`: proves direct SPE Yaglom law `S_E(ℓ) → -2εℓ` (`ℓ_ν ≪ ℓ ≪ 1`), inverse Hamiltonian law `S_H(ℓ) → ηℓ`, small-scale Hamiltonian cubic law `S_H(ℓ) → (χ/8)ℓ³` (`χ = (1/2)Σ_n ⟨|Λ^{1/2} g_n|²⟩`), large-scale SPE vanishing, and Onsager-type Besov obstructions (`B_{3,∞}^s`, `s > 1/3`). Does not treat higher-order mixed moments `⟨δu_∥(δθ)^n⟩` (`n > 2`), non-white/deterministic/feedback forcing, finite-`α` damping corrections, or forcing universality of intermittent exponents `ζ_p^∥` and ESS ratios.

**Conclusion:** PC-002433 remains open through December 2026.

---

## 2. Exact Analytical Results

Consider forced–dissipative 2D SQG on `𝕋² = [0, 2π)²`:
$$\partial_t \theta + \mathbf{u}\cdot\nabla\theta = -\nu_m(-\Delta)^m\theta - \alpha\mathcal{L}_\alpha\theta + F, \qquad \psi = (-\Delta)^{-1/2}\theta, \qquad \mathbf{u} = \sigma \nabla^\perp\psi \;(\sigma = \pm 1),$$
with `∇^⊥ = (-∂₂, ∂₁)` and self-adjoint positive damping `ℒ_α` (`band`: `1_{|k|≤k_d}`, `ekman`: `I` [`γ=0`], `hypo`: `(-Δ)^{-1}` [`γ=1`]).

### 2.1 Sign-Convention Conjugacy
Under the reflection `ℛ: (x₁, x₂) ↦ (x₁, -x₂)` with `θ̃(x₁, x₂) = θ(x₁, -x₂)`, we have `ũ = (u₁(x₁,-x₂), -u₂(x₁,-x₂)) = -∇^⊥ ψ̃`. Hence `σ = -1` (Valade et al. 2025) and `σ = +1` (Valadão et al. 2024) are exact mirror conjugates; in both conventions `∂_tθ + u·∇θ = …` yields the **same** negative sign `S_3^∥(ℓ) = -2ε_ν ℓ`. Flipping `u` *only* in the observable (or flipping `θ → -θ` with fixed `u`, changing `+u·∇θ` to `-u·∇θ`) flips `S_3^∥` to `+2ε_ν ℓ`. Verified numerically to `2.665e-15` in `sqg_solver.py`.

### 2.2 Exact KHM / Yaglom Relation, Energy Leakage, and Damping-Law Scaling
Global stationary SPE and Hamiltonian balances are `I = ε_ν + ε_α` and `η_I = γ_ν + γ_α`, defining the **energy leakage fraction** `φ_ν := ε_ν / I = 1 - k_α/k_I`, where `k_α := ε_α/γ_α` and `k_I := I/η_I`. Over a finite time window `[t_0, t_0 + T]` under additive white-in-time forcing, Itô's formula yields the exact finite-time balance
$$\overline{\varepsilon_\nu} + \overline{\varepsilon_\alpha} - I = -\frac{E(t_0 + T) - E(t_0)}{T} + M_T, \qquad \mathrm{Var}(M_T) = \frac{1}{T}\sum_{k>0}\frac{4\,E(k)\,Q_F(k)}{N_{\mathrm{modes}}(k)},$$
showing that finite-window energy-budget residuals reflect both energy storage `dE/dt` and the zero-mean stochastic injection martingale `M_T` (whose standard deviation `σ_M` increases when weak large-scale damping allows large `E(k=1)`).

For arbitrary statistically stationary, homogeneous forcing `F` (white or non-white/deterministic), defining `Q_F(h) = ½(⟨θ(x)F(x+h)⟩ + ⟨θ(x+h)F(x)⟩)` (reducing to `½Σ_n⟨g_n(x)g_n(x+h)⟩` for additive white noise), `M_α(h) = ⟨θ(x)(ℒ_α θ)(x+h)⟩`, and `D_m(h) = ⟨(Λ^m θ)(x)(Λ^m θ)(x+h)⟩`:
$$\nabla_{\mathbf{h}}\cdot \langle (\delta\theta)^2 \delta\mathbf{u}\rangle = -4Q_F(\mathbf{h}) + 4\alpha M_\alpha(\mathbf{h}) + 4\nu_m D_m(\mathbf{h}).$$
Substituting `Q_F(0) - α M_α(0) = ε_ν` and averaging isotropically over `|h| ≤ ℓ` yields:
$$S_3^\parallel(\ell) = -2\varepsilon_\nu\ell\Big[1 - \mathfrak{C}_F(\ell) + \mathfrak{C}_\alpha^+(\ell) - \mathfrak{C}_\nu(\ell)\Big],$$
with (all positive for monotone correlations):
$$\mathfrak{C}_F(\ell) = \frac{2}{\varepsilon_\nu\ell^2}\int_0^\ell r\,[Q_F(0)-\bar Q_F(r)]\,dr, \quad \mathfrak{C}_\alpha^+(\ell) = \frac{2\alpha}{\varepsilon_\nu\ell^2}\int_0^\ell r\,[M_\alpha(0)-\bar M_\alpha(r)]\,dr, \quad \mathfrak{C}_\nu(\ell) = \frac{2\nu_m}{\varepsilon_\nu\ell^2}\int_0^\ell r\,\bar D_m(r)\,dr.$$
*(Note: Valade et al. 2025 Eq. (3.1) writes a single minus-sign `ℭ_f` with `α/ε` rather than separating `+ℭ_α^+` and `-ℭ_F`.)*

**Exact consequences for forcing/damping dependence:**
1. **Smooth forcing + `band`/`hypo` damping (`γ=1`):** Expanding `Q_F(r) = I[1 - ¼⟨k²⟩_F r² + …]` and `M_α(r) = M_α(0)[1 - ¼⟨k²⟩_α r² + …]` gives
   $$\mathfrak{C}_F(\ell) - \mathfrak{C}_\alpha^+(\ell) = \frac{1}{8\varepsilon_\nu}\big[I\langle k^2\rangle_F - \varepsilon_\alpha\langle k^2\rangle_\alpha\big]\ell^2 + O(\ell^4), \qquad \mathfrak{C}_\alpha^+(\ell) \propto \ell^2.$$
   When `⟨k²⟩_F > ⟨k²⟩_α` (e.g., broadband `W` with sharp drag `|k|≤k_d`, or `hypo`), decreasing `φ_ν` (stronger damping) amplifies the `O(ℓ²)` contamination via `φ_ν^{-1}`. When `⟨k²⟩_F = ⟨k²⟩_α`, `φ_ν^{-1}` cancels at `O(ℓ²)`.
2. **Uniform Ekman drag (`γ=0`, `ℒ_α = I`):** Since `M_0(0) - M̄_0(r) = ½ S_2^θ(r)`, we obtain the **non-analytic inertial-range scaling**
   $$\mathfrak{C}_\alpha^+(\ell) = \frac{\alpha}{\varepsilon_\nu\ell^2}\int_0^\ell r\,S_2^\theta(r)\,dr \propto \frac{\alpha}{\varepsilon_\nu}\,\ell^{\,\zeta_2^\theta} \quad (\text{NOT } \ell^2).$$
   Because `ℭ_α^+` enters with a **plus** sign (`1 - ℭ_F + ℭ_α^+ - ℭ_ν`), Ekman drag lifts `S_3^∥/(-2ε_ν ℓ)` strictly above `1.0` in the inertial range and biases the apparent local slope `ζ_3^∥ > 1` (confirmed directly in DNS: `W512_m4_ek008_long` gives `CA_slope = 1.06`, `Yag = 1.23`, `Kerr = 0.031`, `ζ_3^∥ = 1.17 ± 0.06`).
3. **Limits `ℓ → 0` and `ℓ → ∞`:** As `ℓ → 0`, `ℭ_ν(ℓ) → 1`, so `1 - ℭ_ν → 0`; as `ℓ → ∞`, `1 - ℭ_F + ℭ_α^+ → 1 - (I - ε_α)/ε_ν = 0` identically (verified symbolically with SymPy).

### 2.3 Finite-`α`, Finite-`ν` Hamiltonian Cubic Law (Extending Liu, Lu, & Wang 2026)
From `∇_h·⟨δu δθ δψ⟩ = -2 K_F(h) + 2α B_α(h) + 2ν_m A_m(h)` with `K_F(0) - α B_α(0) = γ_ν = ν_m A_m(0)`, expanding at small `ℓ`:
$$S_H(\ell) = -\gamma_\nu\ell + \frac{\chi - \alpha\chi_\alpha}{8}\,\ell^3 + O(\ell^5), \qquad \chi_\alpha := -\Delta B_\alpha(0) = \sum_{\mathbf{k}\neq 0} 2 E(k)\,|\mathbf{k}|\,L_\alpha(\mathbf{k}).$$
- At finite `N`, the `-γ_ν ℓ` term dominates `S_H(ℓ)` for `ℓ ≲ 0.15` (flipping the raw sign of `S_H` negative); subtracting `-γ_ν ℓ` isolates the cubic coefficient.
- For **`band` and `hypo` (`γ=1`)**, `χ_α < ∞` uniformly in `ν`: at finite `α`, the leading cubic coefficient is `(χ - α χ_α)/8`, **not** the bare `χ/8` of Liu, Lu, & Wang (2026) Theorem 2.9(i). On well-equilibrated runs with moderate `α` (`W512_m4_b01`, `W512_m4_hy050`, `W256_m4_b01_r2`, `W256_m4_b01_f64`), `(corr − obs)/obs` is `−4.0%`, `+4.6%`, `+4.8%`, and `+13.4%`, respectively, whereas `(obs − bare)/bare` is `−42.1%`, `−54.5%`, `−45.5%`, and `−44.3%`. Under strong band damping (`W512_m4_b040_long`, `α=0.40`, `budg = −0.003`), `α χ_α` cancels most of `χ` (`corr = +0.065` vs `obs = +0.168`), so higher-order `O(ℓ⁵)` terms are already non-negligible over `ℓ ∈ [0.05, 0.18]`; finite-window or anisotropic residuals also remain on `W512_m4_b003` (`+24.9%`), `W1024_m4_b01` (`+35.7%`, `T/τ_I = 2.2`), `N512_m4_b01` (`+39.1%`), and `K512_m4_b01` (`−44.2%`, anisotropic forcing).
- For **`ekman` (`γ=0`)**, `χ_α = ⟨|Λ^{1/2}θ|²⟩` diverges UV as `k_ν^{1/3}`, destroying the `O(ℓ³)` expansion (confirmed in DNS: `W512_m4_ek008_long` gives `obs = −0.012` vs bare `+0.343`).

### 2.4 Exact Higher-Order Mixed (Casimir) Balances — Why `ζ_{2q+1}^∥` Is Not Closed by Dynamics
For Laplacian viscosity (`m=1`) and any integer `q ≥ 1`, integration by parts (verified spectrally to `≤ 3.0e-14` for `q = 1, 2, 3`) yields `⟨(δθ)^{2q-1} δ(Δθ)⟩ = (1/q)Δ_h⟨(δθ)^{2q}⟩ - 2(2q-1)⟨(δθ)^{2q-2}|∇θ|²⟩` (after `h ↔ -h` symmetrization). Hence for stationary homogeneous SQG:
$$\nabla_{\mathbf{h}}\cdot\langle \delta\mathbf{u}\,(\delta\theta)^{2q}\rangle = -4q(2q-1)\,\langle (\delta\theta)^{2q-2}\varepsilon(\mathbf{x})\rangle + 2\nu\,\Delta_{\mathbf{h}}\langle(\delta\theta)^{2q}\rangle + 2q\langle(\delta\theta)^{2q-1}\delta F\rangle - 2q\alpha\langle(\delta\theta)^{2q-1}\delta(\mathcal{L}_\alpha\theta)\rangle,$$
where `ε(x) = ν|∇θ(x)|²`. For Gaussian white-in-time forcing, Itô's formula replaces `2q⟨(δθ)^{2q-1}δF⟩` by `+4q(2q-1)[Q_F(0)-Q_F(h)]⟨(δθ)^{2q-2}⟩`, yielding:
$$S_{2q+1}^\parallel(\ell) = -\frac{4q(2q-1)}{\ell}\int_0^\ell r\,\big[\langle(\delta\theta(r))^{2q-2}\varepsilon(\mathbf{x})\rangle - (Q_F(0)-\bar Q_F(r))S_{2q-2}^\theta(r)\big]\,dr + 2\nu\frac{dS_{2q}^\theta}{d\ell} - \frac{2q\alpha}{\ell}\int_0^\ell r\,\overline{\langle(\delta\theta)^{2q-1}\delta(\mathcal{L}_\alpha\theta)\rangle}(r)\,dr.$$
- At **`q = 1`**, `(δθ)^0 = 1` closes the first term to `-2ε_ν ℓ`, fixing **`ζ_3^∥ = 1`** independently of forcing.
- At **`q ≥ 2`**, the balance is **not closed** by a constant flux: it couples directly to the **dissipation–increment correlator** `⟨(δθ(ℓ))^{2q-2} ε(x)⟩`. Thus `ζ_{2q+1}^∥` cannot be derived from global Casimir flux alone; instead, inertial-range scaling implies `⟨(δθ(ℓ))^{2q-2} ε(x)⟩ ∝ ℓ^{ζ_{2q+1}^∥ - 1}` and a **negative dissipation–increment anomaly** `δ_{2q-2} := (ζ_{2q+1}^∥ - 1) - ζ_{2q-2}^θ`. Under K62 log-normal scaling `ζ_p = p/3 + μ_{62}(p/3)(1 - p/3)`, `δ_{p-3} = -[2(p-3)/3] μ_{62}`, predicting `δ_2 = -(4/3) μ_{62} ≈ -0.213` for `μ_{62} = 0.16` (correcting a typographical `-(7/3)` prefactor in the initial draft; `W1024_m4_b01` gives `δ_2 = -0.28`, and `W512_m4_b01` yields `ζ_5^∥ - 1 = 0.55 ± 0.10`, `slope(ce2) = 0.57 ± 0.02`, vs uncorrelated `ζ_2^θ = 0.97`, `δ_2 = -0.42`).
- Moreover, forcing enters differently for white-in-time (`∝ (r/ℓ_F)² φ_ν^{-1} S_{2q-2}^θ`) vs non-white/deterministic forcing (`2q⟨(δθ)^{2q-1}δF⟩`), and smooth Casimirs constrain only odd `p = 2q+1`, not even `p = 2, 4, 6`.

### 2.5 Bernard's Ageostrophic Balance (Symbolic Inverse)
With SymPy, we verified `ℒ_M[-2εℓ] = 0`, `ℒ_{u_∥}[ℓ^{±1}] = 0`, and `ℒ_{u_∥}[r log²(ℓ_a/r)] = [4 log(ℓ_a/r) - 2]/(3r)` (with `ℒ_{u_∥} = -(1/3)(∂_r² + r^{-1}∂_r - r^{-2})`), showing that the logarithmic ageostrophic term `⟨a_∥ ω⟩ ~ (ε/r) log(ℓ_a/r)` (Valade et al. 2025 Eq. 3.6) integrates to `r log²(ℓ_a/r) + O(r log(ℓ_a/r))` plus homogeneous `c₁ r + c₂ r^{-1}` terms — explaining analytically why `S_3^{u_∥}` lacks a pure power law.

---

## 3. Numerical Method, Validation, and Unified Uncertainty Criterion

### 3.1 Solver, Protocols, and Precision Checks
- **Solver:** `sqg_solver.py` — 2/3-dealiased pseudo-spectral 2D SQG solver on `[0, 2π)²`, integrating-factor RK4 (`IF-RK4`) + exact Itô additive noise / exact OU update, `ctypes` backend to `libfftw3.so.3` (`float64`) / `libfftw3f.so.3` (`float32`), 1 core/job (~114 MB RAM at `512²`).
- **Unit tests (all passed):** inviscid `E/H` drift over 200 steps `−3.184e-08 / −3.997e-09` (`f64`) and `−2.631e-08 / −1.951e-08` (`f32`); Parseval `|u|² = θ²` rel. diff `2.542e-16`; `max|∇·u| = 8.363e-14`; exact reflection conjugacy `minus↔plus` `2.665e-15`; Fourier upsampling `128→256` `1.271e-16`; white-noise injection MC check at `N=512, f32` (`exact_I = 1.0000`, `MC = 0.9968 ± 0.0092`); Casimir IBP identity `≤ 3.0e-14`; exact full-360° FFT formulas verified vs `np.roll` to `~1e-20`.
- **Precision & CFL convergence (`W256_m4_b01` [`f32, cfl=0.65`] vs `W256_m4_b01_f64` [`f64, cfl=0.45`]):** `C_4^{u_∥} = 1.78±0.01 vs 1.80±0.02`, `C_6^{u_∥} = 2.39±0.05 vs 2.38±0.11`, `C_4^θ = 1.68±0.02 vs 1.68±0.01`, `C_6^θ = 2.13±0.07 vs 2.16±0.05`, `Yag = 0.91 vs 0.91`, `CA_slope = 1.92 vs 1.92`, `sk_u = +0.14 vs +0.14`.
- **Forcing protocols tested:**
  - `W`: Isotropic Gaussian white-in-time `exp(-|k|²/(2k_f²))`, `k_f=3.0`, `I=1.0` (Valade et al. 2025).
  - `N`: Narrow-shell isotropic Gaussian white-in-time `k ∈ [3.0, 4.0]`, `I=1.0`.
  - `C`: Deterministic constant-power shell feedback `F̂_k = [I/(2E_s)] θ̂_k` on `k ∈ [3.0, 4.0]`, `I=1.0`.
  - `K`: Deterministic steady anisotropic Kolmogorov `F = f₀√2 cos(3y)` (`f₀=1.25` in `m=4`).
  - `D`: Deterministic steady cellular `F = f₀(cos 3x + cos 3y)` (`m=2` pilot).
  - `NG`: Mirror-symmetry-breaking finite-time OU `F = f₀[g + 0.7(g² - ⟨g²⟩)]`, `τ_f = 1.5`, `f₀=1.35` (`m=4`).
- **Hyperviscosity:** `ν_4 = 3.3e-14 (256²), 2.0e-16 (512²), 1.3e-18 (1024²)` (`k_max/k_d ≈ 1.27–1.33`, `k_ν ≈ 60 → 125 → 243`, giving `~1.0–1.4` decades of flat spectral flux `Π(k)/ε_ν ≈ 0.97–1.13`).

### 3.2 Unified Total-Uncertainty Model & Single Symmetric Decision Criterion
To evaluate both "insensitive" and "differs" claims on an identical footing (addressing the limitations of within-run bootstrap SEs alone), every ESS exponent `X ∈ {C_4^{u_∥}, C_6^{u_∥}, C_4^θ, C_6^θ}` is assigned a **total uncertainty** combining three distinct components (implemented in `analyze_revision.py`):
1. **Within-run temporal sampling error `σ_{stat,i}`:** Moving-block bootstrap SE (`B = 400`, deterministic `zlib.crc32` seed per run, `bl = max(1, min(3, n_sn//6))`), verified against leave-one-block-out jackknife SEs.
2. **Inertial-range fit-window sensitivity `σ_{win,i}`:** Maximum deviation of `X_i` from the primary window (`[0.081, 0.220]` at `N=256`; `[0.050, 0.180]` at `N=512`; `[0.030, 0.160]` at `N=1024`) across perturbed inertial-range windows: `narrow` (`[1.15 r_lo, 0.85 r_hi]`), `wide` (`[0.80 r_lo, 1.25 r_hi]`), and — at `N ≥ 512` — `deep` (`[0.025, 0.100]`, available for all `C_4` runs and for both `C_4` and `C_6` on the `revision_data/` runs). The `near`-forcing window (`[0.120, 0.300]`) is additionally tracked for sign-consistency across scale.
3. **Excess run-to-run realization scatter `τ_run(N, X)`:** Estimated via the DerSimonian–Laird random-effects estimator `τ² = max(0, (Q - df)/C)` strictly from **identical-parameter** repeat realizations so that real damping- or protocol-induced differences are never circularly absorbed into noise:
   - At `N = 256`: directly from the 4 independent realizations of identical baseline parameters (`W256_m4_b01`, `W256_m4_b01_f64`, `W256_m4_b01_r2`, `W256_m4_b01_r3`; `dof = 3`), yielding `τ_run(256) = 0.0134` (`C_4^{u_∥}`, `s_rep = 0.0168`, `Q = 6.27`), `0.0648` (`C_6^{u_∥}`, `s_rep = 0.0885`, `Q = 7.79`), `0.0000` (`C_4^θ`, `s_rep = 0.0090`, `Q = 0.59`), and `0.0000` (`C_6^θ`, `s_rep = 0.0216`, `Q = 0.30`).
   - At `N = 512` and `N = 1024`: to avoid circularly counting cross-damping spread as noise, our **primary** classification inherits the non-circular identical-parameter estimate `τ_run(256) = (0.0134, 0.0648, 0.0000, 0.0000)` (`dof = 3`; Q-profile 95% CIs `[0, 0.0614]`, `[0, 0.3230]`, `[0, 0.0264]`, `[0, 0.0422]`). (The descriptive cross-damping spread of the 4 stationary `W512` runs is retained in `final_results.json` solely as an unused diagnostic field.) As robustness checks on the `C_6^θ` comparisons where `τ_run(256) = 0`, we verify below that exact full-360° FFT `C_6^θ`, leave-one-block-out jackknife SEs, substituting the unadjusted `N = 256` pooled repeat SD `s_rep(C_6^θ) = 0.0216`, and even the 95% Q-profile upper bound (`0.0422` on `N512` vs `W512_stat_ens`, `Z = 2.22`) leave the inconclusive verdicts intact; we also report a supplementary direct identical-parameter `N = 512` repeat audit (`W512_m4_b01_r2/r3`) in §4.5.

For an ensemble mean `X̄_A` over `n_A` independent realizations of protocol `A`, the combined uncertainty (keeping systematic window sensitivity unshrunk by `1/√n_A`) is
$$\sigma_{\mathrm{tot}}(\bar{X}_A) = \sqrt{\frac{\overline{\sigma_{\mathrm{stat},A}^2} + \tau_{\mathrm{run}}^2(N, X)}{n_A} + \overline{\sigma_{\mathrm{win},A}}^2}.$$
For any pairwise comparison `A` vs `B`, we compute `Δ = X̄_A - X̄_B`, `σ_Δ = √(σ_tot(X̄_A)² + σ_tot(X̄_B)²)`, and `Z_tot = |Δ| / σ_Δ`, and apply **one symmetric classification rule**:
- **Consistent ("insensitive" within current uncertainties):** `Z_tot ≤ 2.0`.
- **Supported difference ("differs"):** `Z_tot ≥ 3.0`, **and** `Δ` preserves the same sign across all shared fit windows (`narrow`, `primary`, `wide`, `deep` [when `N ≥ 512`], and `near`), **and** (for stationary inertial-range claims) the difference is confirmed at `N = 512` (not relying solely on a single-resolution `N = 256` run; non-stationary condensation breakdown `C256` is separately confirmed by monotonic flatness runaway).
- **Inconclusive:** `2.0 < Z_tot < 3.0`, or `Z_tot ≥ 3.0` with sign reversal across fit windows, or observed only at `N = 256` without `N = 512` deep-window confirmation.

---

## 4. Complete Results

### 4.1 Stationarity Audit of the Low-Leakage `N = 512²` Runs
The initial submission's two lowest-leakage `512²` runs (`W512_m4_b040`, `T/τ_I = 10.5`; `W512_m4_ek008`, `T/τ_I = 22.1`) exhibited large energy-budget residuals (`+0.230` and `+0.263`) and half-window energy shifts (`4.12 → 3.02` and `5.76 → 7.16`). We therefore re-ran both cases after extended `N = 256²` large-scale equilibration (`t_spin = 35` for `b040`, `t_spin = 50` for `ek008`), Fourier upsampling to `N = 512²`, `t_spin = 4.0` small-scale relaxation, and `t_prod = 32.0` production averaging (20 snapshots, 129 diagnostic time points; bundled in `revision_data/` and plotted in `figures/fig4_stationarity_and_unified_errors.png`).

| Run (`N=512, m=4, F=W`) | Damp (`α`) | `φ_ν` | `T/τ_I` | `budg` | `budg_h1 / h2` | `E_mean` (`h1 → h2`, `%`) | `dE/dt` | `σ_M` (`z_M`) | `φ_h1 → φ_h2` | Strict `|budg|≤0.12` |
|---|---|---:|---:|---:|---|---:|---:|---|---:|---|
| `W512_m4_b003` (orig) | band (0.03) | 0.529 | 13.2 | `−0.030` | — | `10.11` (`9.44→10.63`, `+11.8%`) | — | — | `0.520→0.538` | **Pass** |
| `W512_m4_b01` (orig) | band (0.10) | 0.353 | 25.4 | `−0.032` | — | `5.51` (`4.87→6.12`, `+22.5%`) | — | — | `0.361→0.348` | **Pass** |
| `W512_m4_hy050` (orig) | hypo (0.50) | 0.276 | 10.3 | `−0.116` | — | `3.98` (`3.81→4.07`, `+6.6%`) | — | — | `0.237→0.312` | **Pass** |
| `W512_m4_b040` (orig, superseded) | band (0.40) | 0.207 | 10.5 | `+0.230` | — | `3.55` (`4.12→3.02`, `−31.0%`) | — | — | `0.210→0.208` | Fail |
| **`W512_m4_b040_long` (new)** | band (0.40) | **0.204** | **31.1** | **`−0.003`** | `+0.049 / −0.056` | `3.08` (`3.29→2.87`, `−13.7%`) | `−0.026` | `0.063` (`−0.46`) | `0.199→0.211` | **Pass** |
| `W512_m4_ek008` (orig, superseded) | ekman (0.08) | 0.178 | 22.1 | `+0.263` | — | `6.49` (`5.76→7.16`, `+21.5%`) | — | — | `0.173→0.183` | Fail |
| **`W512_m4_ek008_long` (new)** | ekman (0.08) | **0.208** | **29.6** | `−0.161` | `−0.162 / −0.160` | `4.15` (`4.10→4.20`, **`+2.4%`**) | `+0.015` | `0.094` (`−1.56`) | `0.217→0.200` | Borderline* |

*\*Notes:*
1. `W512_m4_b040_long` closes the energy budget to `−0.3%` (`budg = −0.003`, both half-windows within `±5.6%`) over `T/τ_I = 31.1` (~25 damping times `τ_α = 1/(2α) = 1.25`), settling the lower end of the strictly closed-budget (`|budg| ≤ 0.12`) `N = 512²` stationary broadband leakage-sweep range at **`φ_ν = 0.204`** (`φ_ν ∈ [0.204, 0.529]`, a `2.6×` sweep).
2. `W512_m4_ek008_long` eliminates the transient energy growth of the original run (`E = 4.10 → 4.20`, `+2.4%`, OLS trend `+0.008 ± 0.004`, `dE/dt = +0.015`) and shows that the true stationary Ekman leakage fraction at `α = 0.08` is `φ_ν = 0.208` (consistent with `W256_m4_ek008`'s `0.213`, rather than the original transient-depressed `0.178`). Because weak Ekman drag (`τ_α = 6.25`) retains `4×` larger `k = 1` energy (`E(1) = 1.36` vs `0.34` in `b040`), the exact white-noise finite-time martingale SD over `T = 32` is `σ_M = 0.094`, placing `(budg + dE/dt) = −0.146` at `−1.56 σ_M` (and the two independent `ek008` runs bracket zero: `+0.263` and `−0.161`). Conservatively excluding `W512_m4_ek008_long` from the strict `|budg| ≤ 0.12` sweep leaves the supported stationary leakage range at **`φ_ν ∈ [0.204, 0.529]`**; notably, all four of `W512_m4_ek008_long`'s ESS exponents (`C_4^{u_∥} = 1.774 ± 0.021`, `C_6^{u_∥} = 2.411 ± 0.061`, `C_4^θ = 1.648 ± 0.032`, `C_6^θ = 2.126 ± 0.112`) lie strictly inside the 4-run closed-budget intervals (eliminating the original transient `C_4^θ = 1.570` dip).

### 4.2 Main Hyperviscous Suite (`m = 4`, `N = 256² → 512² → 1024²`)

*(Archived original short runs `W512_m4_b040` and `W512_m4_ek008` are superseded by `_long` below and retained in `original_results.json` / §4.1 for auditability; 4 new runs added in revision are marked with `*`.)*

| Run | `N` | `F` | Damp | `α` | `φ_ν` | `budg` | `k_ν` | `T/τ_I` | `E(k)` | `Π/ε` | `C_K` | `Yag` | `Kerr` | `CA_slp` | `C_4^{u_∥}` | `C_6^{u_∥}` | `C_4^θ` | `C_6^θ` | `sk_u` | `sk_θ` | `F_θ(1pt)` |
|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---|---|---|---:|---:|---:|
| `W256_m4_b01` | 256 | W | band | 0.10 | 0.360 | +0.068 | 61.8 | 60.1 | −1.99 | 0.98 | 5.26 | 0.91 | 0.041 | 1.92 | `1.78±0.01` | `2.39±0.05` | `1.68±0.02` | `2.13±0.07` | +0.14 | −0.01 | 3.68 |
| `W256_m4_b01_f64` | 256 | W | band | 0.10 | 0.374 | −0.112 | 61.4 | 57.2 | −1.96 | 0.97 | 5.27 | 0.91 | 0.033 | 1.92 | `1.80±0.02` | `2.38±0.11` | `1.68±0.01` | `2.16±0.05` | +0.14 | +0.02 | 3.26 |
| `W256_m4_b01_r2`* | 256 | W | band | 0.10 | 0.366 | +0.037 | 61.8 | 38.3 | −2.00 | 0.97 | 5.15 | 0.96 | 0.032 | 1.92 | `1.81±0.01` | `2.50±0.04` | `1.67±0.02` | `2.14±0.07` | +0.15 | +0.03 | 3.74 |
| `W256_m4_b01_r3`* | 256 | W | band | 0.10 | 0.356 | −0.043 | 61.4 | 27.7 | −1.96 | 0.97 | 4.95 | 0.91 | 0.029 | 1.92 | `1.82±0.01` | `2.56±0.04` | `1.66±0.02` | `2.10±0.08` | +0.14 | −0.03 | 3.32 |
| `N256_m4_b01` | 256 | N | band | 0.10 | 0.412 | −0.030 | 62.2 | 83.1 | −2.01 | 1.05 | 5.04 | 1.00 | 0.064 | 1.91 | `1.79±0.02` | `2.47±0.07` | `1.68±0.02` | `2.12±0.05` | +0.14 | −0.03 | 4.06 |
| `K256_m4_b01` | 256 | K | band | 0.10 | 0.294 | −0.044 | 62.5 | 73.4 | −2.06 | 1.07 | 4.96 | 1.01 | 0.071 | 1.91 | `1.77±0.03` | `2.23±0.13` | `1.78±0.04` | `2.24±0.12` | +0.11 | +0.02 | 6.54 |
| `NG256_m4_b01` | 256 | NG | band | 0.10 | 0.383 | +0.021 | 62.5 | 79.6 | −2.15 | 0.99 | 5.20 | 0.91 | 0.009 | 1.91 | `1.81±0.02` | `2.44±0.10` | `1.81±0.02` | `2.51±0.05` | +0.12 | +0.01 | 5.81 |
| `C256_m4_b01` | 256 | C | band | 0.10 | 0.293 | −0.091 | 65.4 | 74.1 | −2.49 | 0.53 | 6.61 | 0.48 | 0.434 | 1.91 | `1.94±0.03` | `2.78±0.09` | `1.81±0.03` | `2.52±0.10` | +0.05 | +0.01 | **16.84** |
| `W256_m4_ek008` | 256 | W | ekman | 0.08 | 0.213 | −0.061 | 59.9 | 34.8 | −2.01 | 1.23 | 5.30 | **1.23** | 0.061 | **1.18** | `1.79±0.01` | `2.47±0.04` | `1.65±0.01` | `2.15±0.05` | +0.14 | +0.00 | 3.24 |
| `W256_m4_hy050` | 256 | W | hypo | 0.50 | 0.243 | +0.146 | 61.0 | 38.9 | −1.96 | 1.09 | 4.94 | 1.00 | 0.046 | 1.86 | `1.80±0.01` | `2.50±0.05` | `1.69±0.02` | `2.23±0.05` | +0.15 | −0.02 | 3.48 |
| `W512_m4_b01` | 512 | W | band | 0.10 | 0.353 | −0.032 | 123.0 | 25.4 | −1.88 | 0.98 | 5.61 | 1.01 | 0.040 | 1.96 | `1.81±0.01` | `2.57±0.04` | `1.67±0.02` | `2.19±0.05` | +0.15 | −0.04 | 3.73 |
| `N512_m4_b01` | 512 | N | band | 0.10 | 0.440 | −0.108 | 123.5 | 36.4 | −1.86 | 1.01 | 5.38 | 1.01 | 0.035 | 1.95 | `1.82±0.03` | `2.61±0.14` | `1.70±0.02` | `2.33±0.08` | +0.15 | +0.00 | 3.57 |
| `K512_m4_b01` | 512 | K | band | 0.10 | 0.339 | +0.028 | 124.2 | 32.6 | −1.90 | 1.01 | 5.43 | 0.98 | 0.022 | 1.95 | `1.73±0.02` | `2.15±0.09` | `1.76±0.03` | `2.28±0.08` | +0.13 | −0.00 | 7.61 |
| `W512_m4_b003` | 512 | W | band | 0.03 | **0.529** | −0.030 | 124.8 | 13.2 | −1.83 | 1.00 | 5.65 | 0.97 | 0.063 | 1.95 | `1.75±0.02` | `2.35±0.05` | `1.61±0.02` | `2.02±0.05` | +0.15 | +0.02 | 3.47 |
| `W512_m4_b040_long`* | 512 | W | band | 0.40 | **0.204** | **−0.003** | 120.1 | 31.1 | −1.86 | 0.99 | 5.40 | 0.91 | 0.047 | 1.96 | `1.78±0.01` | `2.43±0.04` | `1.67±0.02` | `2.14±0.08` | +0.15 | +0.02 | 3.83 |
| `W512_m4_ek008_long`* | 512 | W | ekman | 0.08 | 0.208 | −0.161 | 118.7 | 29.6 | −1.87 | 1.13 | 5.44 | **1.23** | 0.031 | **1.06** | `1.77±0.02` | `2.41±0.06` | `1.65±0.03` | `2.13±0.11` | +0.15 | −0.00 | 3.02 |
| `W512_m4_hy050` | 512 | W | hypo | 0.50 | 0.276 | −0.116 | 120.9 | 10.3 | −1.90 | 1.07 | 5.71 | 1.02 | 0.053 | 1.90 | `1.78±0.02` | `2.47±0.09` | `1.65±0.04` | `2.04±0.14` | +0.15 | −0.05 | 3.48 |
| `W1024_m4_b01` | 1024 | W | band | 0.10 | 0.335 | −0.094 | **242.9** | 2.2 | −1.83 | 1.01 | 6.05 | 1.01 | 0.037 | 1.98 | `1.77±0.01` | `2.37±0.04` | `1.64±0.02` | `2.12±0.05` | +0.15 | −0.03 | 3.08 |

*Fit windows:* `N=256: [0.081, 0.220] (0.43 dec)`; `N=512: [0.050, 0.180] (0.56 dec)`; `N=1024: [0.030, 0.160] (0.72 dec)`. Errors shown in this table are within-run moving-block bootstrap SEs `σ_stat`; total combined errors `σ_tot` including fit-window and run-to-run scatter are given in §4.4.

### 4.3 Exact Full-360° FFT Mixed, Casimir & Hamiltonian Results (`N = 512²` & `1024²`)

| Run | `ζ_3^∥` | `ζ_5^∥` | `ζ_7^∥` | `ζ_2^θ` | `slope(ce₂)` | `δ₂` | `C_4^θ` (FFT) | `C_6^θ` (FFT) | `(S_H+γ_νℓ)/ℓ³` | bare `χ/8` | corr `(χ−αχ_α)/8` |
|---|---|---|---|---:|---|---:|---|---|---|---|---|
| `W512_m4_b01` | `0.98±0.06` | `1.55±0.10` | `1.86±0.41` | 0.97 | `0.57±0.02` | −0.42 | `1.66±0.02` | `2.18±0.05` | `+0.199` | +0.343 | **`+0.191`** |
| `N512_m4_b01` | `0.97±0.04` | `1.56±0.10` | `1.10±0.66` | 1.01 | `0.60±0.02` | −0.45 | `1.70±0.02` | `2.33±0.08` | `+0.217` | +0.428 | `+0.302` |
| `K512_m4_b01` | `0.86±0.05` | `1.30±0.18` | `2.03±0.44` | 1.15 | `0.55±0.03` | −0.85 | `1.74±0.03` | `2.25±0.08` | `+0.234` | +0.391 | `+0.131` |
| `W512_m4_b003` | `0.96±0.05` | `1.43±0.15` | `1.89±0.59` | 0.94 | `0.50±0.02` | −0.51 | `1.61±0.02` | `2.01±0.05` | `+0.216` | +0.343 | **`+0.269`** |
| `W512_m4_b040_long`* | `0.85±0.04` | `1.22±0.13` | `1.36±0.77` | 1.00 | `0.59±0.02` | −0.78 | `1.67±0.02` | `2.15±0.08` | `+0.168` | +0.343 | `+0.065`* |
| `W512_m4_ek008_long`* | **`1.17±0.06`** | **`1.91±0.22`** | `2.75±0.46` | 1.00 | `0.57±0.03` | −0.09 | `1.66±0.03` | `2.16±0.12` | **`−0.012`** | +0.343 | **`−0.103`** |
| `W512_m4_hy050` | `0.94±0.10` | `1.43±0.27` | `1.83±0.80` | 1.00 | `0.55±0.05` | −0.58 | `1.65±0.04` | `2.05±0.13` | `+0.156` | +0.343 | **`+0.163`** |
| `W1024_m4_b01` | **`1.01±0.05`** | **`1.61±0.09`** | `2.09±0.22` | 0.89 | `0.51±0.02` | −0.28 | `1.64±0.02` | `2.12±0.04` | `+0.143` | +0.343 | **`+0.194`** |

*\*Note: Under strong band damping `α = 0.40` (`W512_m4_b040_long`, `budg = −0.003`), `α χ_α` cancels most of `χ`, so `O(ℓ⁵)` terms are already significant over `ℓ ∈ [0.05, 0.18]`; for `ekman` (`γ = 0`), `χ_α` diverges UV as `k_ν^{1/3}` so the `O(ℓ³)` expansion itself breaks down.*

### 4.4 Unified-Criterion Cross-Protocol & Leakage Comparisons
All comparisons below use the exact single criterion of §3.2 (`σ_tot` combining block-bootstrap `σ_stat`, fit-window `σ_win`, and non-circular identical-parameter DerSimonian–Laird `τ_run = (0.0134, 0.0648, 0.0000, 0.0000)`; full table including all 6 pairwise stationary `W512` leakage pairs in `final_results.json` and plotted in `figures/fig5_unified_zscores_512.png`):

| `N` | Comparison | `C_4^{u_∥}` (`Δ ± σ_Δ`, `Z_tot`, verdict) | `C_6^{u_∥}` (`Δ ± σ_Δ`, `Z_tot`, verdict) | `C_4^θ` (`Δ ± σ_Δ`, `Z_tot`, verdict) | `C_6^θ` (`Δ ± σ_Δ`, `Z_tot`, verdict) | Window sign / pair note |
|---:|---|---|---|---|---|---|
| 256 | `N256` vs `W256_ens` (n=4) | `−0.006±0.036` (`0.17`, **consistent**) | `+0.010±0.132` (`0.07`, **consistent**) | `+0.009±0.029` (`0.29`, **consistent**) | `−0.010±0.089` (`0.11`, **consistent**) | Flat across windows |
| 256 | `W256_ek008` vs `W256_ens` | `−0.013±0.037` (`0.34`, **consistent**) | `+0.010±0.115` (`0.09`, **consistent**) | `−0.020±0.031` (`0.63`, **consistent**) | `+0.019±0.094` (`0.20`, **consistent**) | Flat across windows |
| 256 | `W256_hy050` vs `W256_ens` | `+0.003±0.032` (`0.08`, **consistent**) | `+0.042±0.115` (`0.36`, **consistent**) | `+0.018±0.030` (`0.59`, **consistent**) | `+0.095±0.086` (`1.10`, **consistent**) | Flat across windows |
| 256 | `K256` vs `W256_ens` | `−0.031±0.044` (`0.72`, **consistent**) | `−0.230±0.175` (`1.32`, **consistent**) | `+0.109±0.052` (`2.10`, inconclusive) | `+0.105±0.147` (`0.71`, **consistent**) | `C_4^{u_∥}` reverses in `near` |
| 256 | `NG256` vs `W256_ens` | `+0.010±0.034` (`0.31`, **consistent**) | `−0.019±0.142` (`0.14`, **consistent**) | `+0.146±0.033` (`4.44`, **inconclusive***) | `+0.374±0.083` (`4.51`, **inconclusive***) | *Single `256²` run; untested at `512²` |
| 256 | `C256` vs `W256_ens` | **`+0.140±0.037` (`3.80`, differs)** | `+0.326±0.130` (`2.50`, inconclusive) | **`+0.138±0.037` (`3.67`, differs)** | `+0.393±0.132` (`2.96`, inconclusive) | Same sign in ALL windows + runaway |
| 512 | `W512_b003` vs `W512_b01` | `−0.065±0.057` (`1.14`, **consistent**) | `−0.216±0.118` (`1.84`, **consistent**) | `−0.058±0.044` (`1.31`, **consistent**) | **`−0.169±0.076` (`2.23`, inconclusive)** | `φ_ν = 0.529` vs `0.353` |
| 512 | `W512_b040_long` vs `W512_b01` | `−0.036±0.068` (`0.52`, **consistent**) | `−0.133±0.207` (`0.64`, **consistent**) | `−0.000±0.043` (`0.00`, **consistent**) | `−0.044±0.098` (`0.45`, **consistent**) | `φ_ν = 0.204` vs `0.353` (`budg=−0.003`) |
| 512 | `W512_hy050` vs `W512_b01` | `−0.038±0.053` (`0.71`, **consistent**) | `−0.096±0.182` (`0.53`, **consistent**) | `−0.023±0.055` (`0.41`, **consistent**) | `−0.150±0.155` (`0.97`, **consistent**) | `φ_ν = 0.276` vs `0.353` |
| 512 | `W512_b003` vs `W512_b040_long` | `−0.029±0.074` (`0.40`, **consistent**) | `−0.082±0.206` (`0.40`, **consistent**) | `−0.058±0.032` (`1.79`, **consistent**) | `−0.125±0.103` (`1.22`, **consistent**) | Extreme `φ_ν` endpoints (`0.529` vs `0.204`) |
| 512 | `W512_b003` vs `W512_hy050` | `−0.027±0.061` (`0.45`, **consistent**) | `−0.119±0.181` (`0.66`, **consistent**) | `−0.035±0.047` (`0.75`, **consistent**) | `−0.019±0.158` (`0.12`, **consistent**) | `φ_ν = 0.529` vs `0.276` |
| 512 | `W512_b040_long` vs `W512_hy050` | `+0.002±0.071` (`0.03`, **consistent**) | `−0.037±0.249` (`0.15`, **consistent**) | `+0.023±0.046` (`0.49`, **consistent**) | `+0.106±0.170` (`0.62`, **consistent**) | `φ_ν = 0.204` vs `0.276` |
| 512 | `W512_ek008_long` vs `W512_b01` / `W512_ens` | `−0.041±0.056` (`0.74`) / `−0.007±0.060` (`0.11`, **consistent**) | `−0.156±0.158` (`0.98`) / `−0.044±0.165` (`0.27`, **consistent**) | `−0.021±0.050` (`0.41`) / `−0.001±0.040` (`0.01`, **consistent**) | `−0.060±0.131` (`0.46`) / `+0.031±0.131` (`0.23`, **consistent**) | Inside all 4 closed-budget ranges |
| 512 | `N512` vs `W512_b01` / `W512_ens` | `+0.002±0.051` (`0.03`) / `+0.036±0.055` (`0.66`, **consistent**) | `+0.041±0.176` (`0.23`) / `+0.152±0.182` (`0.83`, **consistent**) | `+0.037±0.045` (`0.82`) / `+0.057±0.033` (`1.73`, **consistent**) | `+0.146±0.095` (`1.54`, consistent) / **`+0.237±0.096` (`2.47`, inconclusive)** | Matched `b01` consistent; vs `W512_ens` inconclusive |
| 512 | `K512` vs `W512_b01` / `W512_ens` | `−0.090±0.059` (`1.53`, **consistent**) / `−0.055±0.062` (`0.89`, **consistent**) | **`−0.414±0.148` (`2.79`, inconclusive)** / `−0.303±0.155` (`1.95`, **consistent**) | `+0.088±0.102` (`0.86`) / `+0.108±0.098` (`1.10`, **consistent**) | `+0.096±0.123` (`0.78`) / `+0.187±0.124` (`1.51`, **consistent**) | `C_4^{u_∥}` reverses in `near` (`1.805` vs `1.765`); `C_4^θ` drops `2.00 → 1.66` (`deep`) |
| 1024 | `W1024_b01` vs `W512_b01` / `W512_ens` | `−0.047±0.039` (`1.20`) / `−0.013±0.045` (`0.28`, **consistent**) | `−0.199±0.115` (`1.73`) / `−0.088±0.124` (`0.71`, **consistent**) | `−0.024±0.041` (`0.58`) / `−0.004±0.028` (`0.13`, **consistent**) | `−0.065±0.067` (`0.97`) / `+0.026±0.068` (`0.38`, **consistent**) | Consistent across all orders |

### 4.5 Synthesis: What Is Insensitive, What Differs, and What Remains Inconclusive
1. **Consistent (`Z_tot ≤ 2.0`) under non-circular identical-parameter `τ_run = (0.0134, 0.0648, 0, 0)`:**
   - **Across all four ESS observables (`C_4^{u_∥}, C_6^{u_∥}, C_4^θ, C_6^θ`) at `N = 256` and for `ek008_long` / `W1024` at `N = 512–1024`:** Broadband (`W`) vs narrow-shell (`N`) white forcing at `N = 256` (`Z_tot ≤ 0.29`), `W256_ek008` and `W256_hy050` vs `W256_ens` (`Z_tot ≤ 1.10`), the equilibrated long Ekman run `W512_m4_ek008_long` (`φ_ν = 0.208`, flat `E: 4.10 → 4.20`, `budg = −0.161 = −1.56 σ_M`) vs `W512_b01` and `W512_stat_ens` (`Z_tot ≤ 0.98`, lying strictly inside all four closed-budget `W512` intervals: `C_4^{u_∥} = 1.774`, `C_6^{u_∥} = 2.411`, `C_4^θ = 1.648`, `C_6^θ = 2.126`), and `W1024_m4_b01` vs `W512_b01` / `W512_stat_ens` (`Z_tot ≤ 1.73`).
   - **In `C_4^{u_∥}`, `C_6^{u_∥}`, and `C_4^θ` at `N = 512` (with scalar `C_6^θ` inconclusive — see item 4 below):**
     - Across all 6 pairs of the 4 strictly closed-budget (`|budg| ≤ 0.12`) stationary broadband `N = 512` runs spanning `φ_ν ∈ [0.204, 0.529]` (`2.6×`: `W512_m4_b040_long`, `W512_m4_hy050`, `W512_m4_b01`, `W512_m4_b003`), `Z_tot ≤ 1.14` (`C_4^{u_∥}`), `Z_tot ≤ 1.84` (`C_6^{u_∥}`), and `Z_tot ≤ 1.79` (`C_4^θ`), with **separate observed ranges**:
       - Velocity `C_4^{u_∥} ∈ [1.750, 1.815]` (span `0.065`, mean `1.780`, SD `0.027`; `μ_{ess,u} ∈ [0.107, 0.166]`, matching Valade's `0.16 ± 0.02` and `W1024_m4_b01`'s `0.165`);
       - Velocity `C_6^{u_∥} ∈ [2.350, 2.566]` (span `0.216`, mean `2.455`, SD `0.089`);
       - Scalar `C_4^θ ∈ [1.610, 1.668]` (span `0.058`, mean `1.648`, SD `0.027`, systematically `~0.13` below `C_4^{u_∥}`);
       - Scalar `C_6^θ ∈ [2.017, 2.186]` (span `0.169`, mean `2.095`, SD `0.082`; inconclusive between `b003` and `b01` at `Z_tot = 2.23`, see item 4);
       - Plus positive velocity skewness `sk_u = +0.15`, near-zero scalar skewness `sk_θ ∈ [−0.05, +0.02]`, spectral slope `∈ [−1.83, −1.90]`, `Π/ε_ν ∈ [0.98, 1.07]`, and mixed ratio `ζ_5^∥/ζ_3^∥ ∈ [1.44, 1.63]` (including `ek008_long` and `W1024`).
     - Between broadband (`W`) and narrow-shell (`N`) white forcing at `N = 512`, `Z_tot ≤ 0.66` (`C_4^{u_∥}`), `Z_tot ≤ 0.83` (`C_6^{u_∥}`), and `Z_tot ≤ 1.73` (`C_4^θ`), with matching mixed/Casimir exponents (`ζ_3^∥ = 0.98 vs 0.97`, `ζ_5^∥ = 1.55 vs 1.56`, `ce_2 = 0.57 vs 0.60`), while scalar `C_6^θ` is inconclusive against `W512_stat_ens` (`Z_tot = 2.47`; see item 4).
   - **Exact-FFT `C_4^θ, C_6^θ` match lattice-shift `SF` to `≤ 0.03`** across all stationary runs; **dissipation–increment anomaly** `δ_2 = (ζ_5^∥ − 1) − ζ_2^θ` is consistently negative across all `band`/`hypo` runs (`−0.28` to `−0.78`), with `slope(ce_2) ∈ [0.50, 0.60]` well below `ζ_2^θ ∈ [0.89, 1.01]`.
2. **Finite-scale non-universality controlled analytically:**
   - Uniform Ekman drag (`γ = 0`, `W512_m4_ek008_long`) confirms `CA_slope = 1.06` (vs `1.90–1.98` for `band`/`hypo`), lifts `S_3^∥/(-2ε_ν ℓ)` to `1.23` (`Kerr = 0.031`), biases apparent `ζ_3^∥ = 1.17 ± 0.06` and `ζ_5^∥ = 1.91 ± 0.22`, and destroys the `O(ℓ³)` Hamiltonian cubic law (`obs = −0.012` vs bare `+0.343`), while leaving ESS ratios (`C_4`, `C_6`) consistent with `W512` (`Z_tot ≤ 0.98`).
3. **Supported protocol breakdown (`C` forcing at `N = 256²`):**
   - Deterministic constant-power shell feedback (`C256_m4_b01`, `F̂_k = [I/(2E_s)] θ̂_k`) triggers non-stationary coherent-vortex condensation runaway (`F_θ(t): 2.94 → 32.5` over `t ∈ [0, 65]`), starves the direct cascade (`Π/ε = 0.53`, `Yag = 0.48`, `Kerr = 0.434`), and shifts `C_4^{u_∥} = 1.939` (`Z_tot = 3.80` vs the 4-run `W256` ensemble) and `C_4^θ = 1.807` (`Z_tot = 3.67`) upward with the same sign in every fit window (`narrow`, `primary`, `wide`, `near`).
4. **Inconclusive comparisons and protocols under the unified criterion:**
   - **`N = 512` leakage sweep and broadband vs narrow-shell in scalar `C_6^θ` (overall `C_4`–`C_6` verdicts inconclusive at `N = 512`; no pair reaches `'differs'`):** Using the non-circular identical-parameter `τ_run(256) = (0.0134, 0.0648, 0, 0)`, while `C_4^{u_∥}`, `C_6^{u_∥}`, and `C_4^θ` are consistent (`Z_tot ≤ 1.84`), in scalar `C_6^θ` we find `W512_m4_b003` (`2.017`) vs `W512_m4_b01` (`2.186`) gives `Δ = −0.169 ± 0.076` (**`Z_tot = 2.23`**; the other 5 pairs among the 4 closed-budget runs have `Z_tot ≤ 1.22`, including the extreme endpoints `b003` vs `b040_long` at `Z_tot = 1.22`, and `C_6^θ` is non-monotonic in `φ_ν`: `2.142, 2.036, 2.186, 2.017`), and `N512_m4_b01` (`2.333`) vs the 4-run stationary `W512` ensemble (`2.095`) gives `Δ = +0.237 ± 0.096` (**`Z_tot = 2.47`**; vs matched-damping `W512_m4_b01`, `Z_tot = 1.54`). Neither reaches the `Z_tot ≥ 3.0` `'differs'` threshold, and both remain in `2.0 < Z < 3.0` under exact full-360° FFT `C_6^θ` (`Z = 2.16, 2.38`), leave-one-block-out jackknife SEs (`Z = 2.19, 2.39`), and substituting the unadjusted `N = 256` sample SD `s_rep(C_6^θ) = 0.0216` (`Z = 2.07, 2.40`); even at the 95% Q-profile upper bound of `τ_run(256)` (`0.0422`), `N512` vs `W512_stat_ens` remains inconclusive (`Z = 2.22`). **Supplementary direct `N = 512` identical-parameter repeat diagnostic (`revision_data/W512_m4_b01_r2`, `W512_m4_b01_r3`, `diagnostic_512_repeats` in `final_results.json`):** Two additional independent realizations of `W512_m4_b01` — strictly closed-budget `W512_m4_b01_r2` (`budg = +0.012`, `T/τ_I = 30.8`, `C_4^{u_∥} = 1.763`, `C_6^{u_∥} = 2.369`, `C_4^θ = 1.640`, `C_6^θ = 2.113`; plotted in `fig4`d) and borderline-budget `W512_m4_b01_r3` (`budg = +0.180`, `z_M = +0.97`, `T/τ_I = 31.1`, `C_4^{u_∥} = 1.809`, `C_6^{u_∥} = 2.491`, `C_4^θ = 1.700`, `C_6^θ = 2.289`) — directly show that identical-parameter `N = 512` realization scatter is non-zero (`dof = 1` closed-budget `τ_DL = (0.035, 0.133, 0.014, 0.034)`; `dof = 2` all-3 `τ_DL = (0.029, 0.100, 0.025, 0.067)` with `Q = 6.2–12.9`), yet even with the strictly closed-budget `dof = 1` estimate `N512` vs `W512_stat_ens` remains inconclusive (`Z = 2.35`). Because strictly closed-budget identical-parameter `N = 512` repeats currently have only `dof = 1`, we conservatively retain our primary **inconclusive** verdicts across full `C_4`–`C_6` (consistent in `C_4^{u_∥}, C_6^{u_∥}, C_4^θ`, inconclusive in `C_6^θ`) pending larger closed-budget `N = 512` repeat ensembles.
   - **Steady anisotropic Kolmogorov (`K`):** Large-scale anisotropy and vortex clustering (`F_θ = 7.61`) strongly elevate scalar `C_4^θ` near forcing (`1.998` over `[0.12, 0.30]`), but deep in the inertial range at `N = 512` isotropy is restored (`S_2^x/S_2^y = 1.00`) and `C_4^θ` collapses to `1.664` (`Z_tot ≤ 1.10` in `C_4^θ`, `Z_tot ≤ 1.51` in `C_6^θ`). For velocity ESS, `K512_m4_b01` (`C_4^{u_∥} = 1.725`, `C_6^{u_∥} = 2.152`) yields `Z_tot = 1.53` vs `W512_m4_b01` (`0.89` vs `W512_stat_ens`) on `C_4^{u_∥}` — reversing sign in the near-forcing window (`1.805` vs `1.765`) and moving toward `W` in the deep window (`1.765`) — and `Z_tot = 2.79` (`1.95` vs `W512_stat_ens`) on `C_6^{u_∥}`. Under our unified criterion, an inertial-range velocity ESS difference for `K` is **inconclusive** without repeat `N ≥ 512` realizations.
   - **Non-Gaussian mirror-breaking OU (`NG256_m4_b01`, `sk_1pt = +0.975`, `Kerr = 0.009`):** Matches `W256` in velocity ESS (`Z_tot = 0.31` for `C_4`, `0.14` for `C_6`) and shows decaying scalar skewness (`+0.023 → +0.007`), while elevating scalar `C_4^θ = 1.815` (`Z_tot = 4.44`) and `C_6^θ = 2.506` (`Z_tot = 4.51`) over `[0.08, 0.22]` at `N = 256` (`near = 1.893`). Because this rests on a single `N = 256` run — and `K` demonstrated that an `N = 256` near-forcing scalar excess can vanish in the deep inertial window at `N = 512` — whether `NG` alters deep inertial-range scalar scaling is classified as **inconclusive**.
5. **Summary of earlier `m = 1, 2` pilot runs (`N = 256²`):** Lower `k_ν = 8.1` (`m = 1`, too short for scaling at `256²`) and `27–32` (`m = 2`) confirm that `m = 4` hyperviscosity is necessary on CPU to open a flat-flux inertial range; in `m = 4`, the hyperviscous dissipation proxy `μ_rv` drops `3.51 → 1.97 → 0.85` with `N` and is not comparable to Laplacian `μ_{62} = 0.16`, whereas `μ_{ess,u} ≈ 0.11–0.17` is.

---

## 5. Key Caveats & Open Questions
- **Hyperviscosity (`m=4`) vs Laplacian (`m=1`):** Production runs use `m=4` hyperviscosity to achieve `k_ν = 60 → 125 → 243` on CPU; Laplacian (`m=1`) universality at `N ≥ 4096²–16384²` remains open.
- **Finite-time averaging & realization ensembles:** `W1024_m4_b01` averages only `T/τ_I = 2.2` (5 snapshots upsampled from equilibrated `W512_m4_b01`). While `W512_m4_b040_long` closes its energy budget to `−0.003` (`T/τ_I = 31.1`) and `W512_m4_ek008_long` stabilizes `E` to `+2.4%` (`T/τ_I = 29.6`), Ekman drag's slow large-scale damping time (`τ_α = 6.25`) retains a `−0.161` finite-time budget fluctuation (`−1.56 σ_M`), so strict closed-budget (`|budg| ≤ 0.12`) stationary runs span `φ_ν ∈ [0.204, 0.529]`. Identical-parameter repeat ensembles at `N = 512²` (for `W`, `N`, `K`, and `NG`, plus `N ≥ 512²` runs for `NG` and cellular `D`) remain open; without them, `τ_run(512)` is inherited non-circularly from `N = 256²` repeats, leaving `N = 512²` scalar `C_6^θ` comparisons (both the leakage sweep and `W` vs `N`), `K` velocity ESS, and `NG` scalar ESS classified as **inconclusive** under our unified criterion.
- **`C` forcing:** Only `N = 256²` completed (runaway `u_max` prevents steady-state comparison); whether stronger damping covering `k ≤ 6` arrests condensation runaway remains open.
- **Theoretical closure:** Closed-form dynamical determination of the Casimir dissipation–increment correlator `⟨(δθ)^{2q-2}ε(x)⟩` for `q ≥ 2` and higher-order (`p ≥ 8`) saturation exponents remain open.

---

## 6. Files & Reproduction

- `README.md` — Concise repository summary synchronized with `solution.md` and `result.json`.
- `sqg_solver.py` — FFTW3-backed dealiased pseudo-spectral SQG solver + unit tests.
- `sqg_analysis.py` — Exact full-360° FFT KHM, `S_3^∥/S_5^∥/S_7^∥`, `S_4^θ/S_6^θ`, `ce_2/ce_4`, multi-direction SF, and refined-similarity diagnostics.
- `run_sqg.py` — CLI simulation runner with spin-up, Fourier upsampling, and state checkpoints.
- `analyze_suite.py`, `build_final_report_data.py`, `postprocess_final.py` — Original suite analysis and figure builders.
- `analyze_revision.py` — Unified uncertainty (`σ_stat`, `σ_win`, non-circular identical-parameter DerSimonian–Laird `τ_run`), stationarity/martingale audit, symmetric comparison criterion (all 6 pairwise `W512` leakage pairs + `C_6^θ` robustness checks), and `fig4`/`fig5` generator.
- `original_results.json` — Archived 16-run baseline dataset.
- `revision_data/` — Complete raw diagnostic/snapshot archives (`diag.npz`, `spec.npz`, `khm.npz`, `sf.npz`, `rss.npz`, `summary.json`) for all revision runs (`W512_m4_b040_long`, `W512_m4_ek008_long`, `N = 256²` repeats `W256_m4_b01_r2/r3`, and supplementary `N = 512²` identical-parameter repeats `W512_m4_b01_r2/r3`).
- `final_results.json` — Complete merged dataset with stationarity audit, stationary leakage summary, non-circular repeat-scatter estimates, Q-profile 95% CIs, supplementary `N = 512²` identical-repeat diagnostics, unified pairwise comparisons, and `C_6^θ` sensitivity checks.
- `figures/fig1_spectra_khm.png`, `figures/fig2_exponents_ess.png`, `figures/fig3_damping_hamiltonian_casimir.png` — Summary figures for the original 16-run baseline suite (retained for auditability); `figures/fig4_stationarity_and_unified_errors.png`, `figures/fig5_unified_zscores_512.png` — Equilibrated `_long` low-leakage stationarity, non-circular unified `C_4`/`C_6` error bars, and `N = 512²–1024²` `Z_tot` verdicts.

**Verification commands (from this folder, 1 core):**
```bash
# Solver unit tests (~1 s):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 sqg_solver.py

# Reproduce final_results.json, unified comparison tables, stationarity audit, fig4, and fig5 (~15 s):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 analyze_revision.py

# Re-run the stationary low-leakage band run W512_m4_b040_long (spin-up at 256^2 + 512^2 production):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_sqg.py \
  --name spin256_b040 --outdir ./tmp_b040_spin --N 256 --nu 3.3e-14 --m_visc 4 --alpha 0.40 \
  --damp_type band --k_damp 3.0 --forcing W --I_inj 1.0 --k_f 3.0 --cfl_max 0.65 \
  --t_spin 35 --t_prod 0.05 --dt_snap 0.04 --dt_diag 0.04 --spec_only --dtype float32 \
  --seed 401 --save_state ./tmp_b040_spin.npz
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_sqg.py \
  --name W512_m4_b040_long --outdir ./revision_data/W512_m4_b040_long --N 512 --nu 2.0e-16 \
  --m_visc 4 --alpha 0.40 --damp_type band --k_damp 3.0 --forcing W --I_inj 1.0 --k_f 3.0 \
  --cfl_max 0.65 --init_from ./tmp_b040_spin.npz --t_spin 4.0 --t_prod 32.0 \
  --dt_snap 1.6 --dt_diag 0.25 --dtype float32 --seed 402
```
