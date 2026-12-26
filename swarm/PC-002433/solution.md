# PC-002433: Forcing Universality of Intermittent Scaling in 2D Surface Quasigeostrophic Turbulence

**Recommended verdict:** `partial` (rigorous analytical derivations of the exact Kármán–Howarth–Monin [KHM], damping-corrected Hamiltonian cubic, and higher-order Casimir conditional-dissipation balances, paired with 16 completed hyperviscous `m=4` pseudo-spectral DNS runs across `N = 256² → 512² → 1024²`, 5 forcing protocols, 3 large-scale damping operators, and a `3.0×` energy-leakage sweep `φ_ν ∈ [0.178, 0.529]`, plus 6 `m=1,2` pilot runs at `N=256²`; asymptotic `Re → ∞` Laplacian-viscosity universality at `N ≥ 4096²` and closed-form prediction of `ζ_{2q+1}^∥` for `q ≥ 2` remain open).

---

## 1. Literature Check & Status (Through December 2026)

### Primary Sources Opened and Read Locally
1. **Celani, Cencini, Mazzino, & Vergassola (2004)**, *New J. Phys.* 6, 72 (`arXiv:nlin/0407018`, downloaded `.tmp/PC-002433/papers/0407018.pdf`, 36 pp.). Compared active SQG scalar `a` and passive scalar `c` (`512²–4096²`, hyperviscosity `p=2`, hypodiffusion `q=1/2` or `0`) under broadband/narrowband Gaussian white-in-time forcing `(B), (G)` and non-Gaussian OU forcing `(NG)`. Reported `E_a(k) ~ k^{-1.8±0.1}` for both `(B)` and `(G)`, but `S_2^a(r) ~ r^1` (`B`) vs `r^{0.8}` (`G`), and explicitly left active-scalar forcing universality open.
2. **Valade, Bec, & Thalabard (2025)**, *J. Fluid Mech.* 1021, A17 (`arXiv:2503.16294`, downloaded `2503.16294.pdf`, 28 pp.). Single forcing protocol: isotropic Gaussian white-in-time `exp(-|k|²/(2k_f²))`, `k_f = 3`, `I = 1`, band-limited linear drag `-α θ_f 1_{|k|≤k_f}` (`α = 0.1`), Laplacian viscosity `ν Δθ` up to `16,384²` (`Run I: N=1024², ν=3e-4, Re=2.3e4`). Found: (i) mixed Yaglom law `S_3^∥ = ⟨δu_∥(δθ)²⟩ = -2εℓ`; (ii) single-field `S_p^φ(ℓ)` lack power-law plateaus; (iii) mixed `S_p^∥ = ⟨δu_∥|δθ|^{p-1}⟩` scale for `p∈[2,7]` while Watanabe–Gotoh `⟨|δu_∥(δθ)²|^{p/3}⟩` do not; (iv) velocity ESS plateaus while scalar ESS is less clean; (v) refined similarity fits `μ_{62} = 0.16 ± 0.02` (`C_4 = 1.80, C_6 = 2.39, ζ_5^∥ = 1.489`). Explicitly left forcing/leakage universality open in §5.
3. **Valadão, Ceccotti, Boffetta, & Musacchio (2024)**, *Phys. Rev. Fluids* 9, 094601 (`arXiv:2406.07235`, opened locally). Single forcing (`3 ≤ |k_f| ≤ 4`, white-in-time, hypodiffusion `-μ ∇^{-2}θ`, `8192²`, `ε_κ/ε_I ≈ 0.43`); `-7/3` non-equilibrium spectral correction.
4. **Valadão, De Lillo, Musacchio, & Boffetta (2025)**, *J. Fluid Mech.* 1017, A38 (`arXiv:2504.07914`, opened locally). Single forcing (constant-amplitude random-phase shell `k_f=3.5, Δk=0.5`, `-μ ∇^{-2}θ`, `1024²–16384²`, `ε_ν/ε_I ≈ 0.45`), Kolmogorov constant `C_K = 5.05 ± 0.11` for `Re > 2×10⁴`.
5. **Valadão, Cencini, De Lillo, Musacchio, & Boffetta (2026)**, `arXiv:2605.08244v2` (1 Sep 2026, opened locally). Localized perturbations / butterfly effect at `8192²`; does not address forcing universality of intermittent scaling.
6. **Liu, Lu, & Wang (2026)**, `arXiv:2606.26788v3` (21 Oct 2026, opened locally). Rigorous stochastic KHM derivation on periodic box `T_λ²` under weak anomalous dissipation (W.A.D.) with additive white-in-time forcing and damping `α Λ^{-2γ} θ`: proves direct SPE Yaglom law `S_E(ℓ) → -2εℓ` (`ℓ_ν ≪ ℓ ≪ 1`), inverse Hamiltonian law `S_H(ℓ) → ηℓ`, small-scale Hamiltonian cubic law `S_H(ℓ) → (χ/8)ℓ³` (`χ = (1/2)Σ_n ⟨|Λ^{1/2} g_n|²⟩`), large-scale SPE vanishing, and Onsager-type Besov obstructions (`B_{3,∞}^s`, `s > 1/3`). **Does NOT solve PC-002433**: does not treat higher-order mixed moments `⟨δu_∥(δθ)^n⟩` (`n > 2`), non-white/deterministic/feedback forcing, finite-`α` damping corrections, or forcing universality of intermittent exponents `ζ_p^∥` and ESS ratios.

### Web Search Queries Recorded
1. `"nlin/0407018" surface quasi-geostrophic OR quasigeostrophic turbulence`
2. `"2503.16294" surface quasi-geostrophic OR quasigeostrophic turbulence`
3. `"surface quasi-geostrophic" OR "surface quasigeostrophic" intermittency "forcing" scaling 2025 OR 2026`
4. `"surface quasi-geostrophic" OR "SQG" "Yaglom" OR "Karman-Howarth-Monin" OR "structure function" "mixed" forcing 2025 OR 2026`
5. `"Valade" "Bec" "Thalabard" "surface quasigeostrophic" OR "SQG" 2025 OR 2026`
6. `"Surface quasigeostrophic" "forcing" "universality" OR "forcing-independent" OR "forcing schemes" OR "different forcing"`
7. `"stochastic" "surface quasi-geostrophic" "dual cascade" "Kármán" OR "Yaglom" OR "structure function" 2025 OR 2026`
8. `site:zenodo.org OR site:github.com "surface quasigeostrophic" OR "SQG" turbulence "intermittency" OR "structure function" 2024 OR 2025 OR 2026`
9. `"surface quasigeostrophic" "relative scaling" OR "extended self-similarity" OR "ESS" OR "mixed structure function"`
10. `"2503.16294" OR "The refined study of an active scalar" cited OR citing 2025 OR 2026`
11. `"Liu" "Lu" "Wang" "surface quasi-geostrophic" "dual cascade" OR "Yaglom" OR "structure function" 2026`
12. `"SQG" "turbulence" "forcing" "intermittency" "scaling" "exponent" site:arxiv.org`
13. `"surface quasi-geostrophic" OR "surface quasigeostrophic" "2601." OR ... OR "2612." site:arxiv.org`
14. `"Valadão" OR "Valadao" "surface quasi-geostrophic" OR "SQG" 2024 OR 2025 OR 2026`
15. `"Nonequilibrium fluctuations of the direct cascade in surface quasi-geostrophic turbulence" arxiv OR doi`
16. `"Scaling and predictability in surface quasi-geostrophic turbulence" arxiv OR doi`
17. `"surface quasigeostrophic" OR "surface quasi-geostrophic" "universality" "forcing" "intermittency" 2025 OR 2026`
18. `"intermittency" "surface quasi-geostrophic" OR "surface quasigeostrophic" "forcing" site:journals.aps.org OR site:cambridge.org`

**Conclusion:** PC-002433 remains open through December 2026.

---

## 2. Exact Analytical Results

Consider forced–dissipative 2D SQG on `𝕋² = [0, 2π)²`:
$$\partial_t \theta + \mathbf{u}\cdot\nabla\theta = -\nu_m(-\Delta)^m\theta - \alpha\mathcal{L}_\alpha\theta + F, \qquad \psi = (-\Delta)^{-1/2}\theta, \qquad \mathbf{u} = \sigma \nabla^\perp\psi \;(\sigma = \pm 1),$$
with `∇^⊥ = (-∂₂, ∂₁)` and self-adjoint positive damping `ℒ_α` (`band`: `1_{|k|≤k_d}`, `ekman`: `I` [`γ=0`], `hypo`: `(-Δ)^{-1}` [`γ=1`]).

### 2.1 Sign-Convention Conjugacy
Under the reflection `ℛ: (x₁, x₂) ↦ (x₁, -x₂)` with `θ̃(x₁, x₂) = θ(x₁, -x₂)`, we have `ũ = (u₁(x₁,-x₂), -u₂(x₁,-x₂)) = -∇^⊥ ψ̃`. Hence `σ = -1` (Valade et al. 2025) and `σ = +1` (Valadão et al. 2024) are exact mirror conjugates; in both conventions `∂_tθ + u·∇θ = …` yields the **same** negative sign `S_3^∥(ℓ) = -2ε_ν ℓ`. Flipping `u` *only* in the observable (or flipping `θ → -θ` with fixed `u`, changing `+u·∇θ` to `-u·∇θ`) flips `S_3^∥` to `+2ε_ν ℓ`. Verified numerically to `2.665e-15` in `sqg_solver.py`.

### 2.2 Exact KHM / Yaglom Relation, Energy Leakage, and Damping-Law Scaling
Global stationary SPE and Hamiltonian balances are `I = ε_ν + ε_α` and `η_I = γ_ν + γ_α`, defining the **energy leakage fraction** `φ_ν := ε_ν / I = 1 - k_α/k_I`, where `k_α := ε_α/γ_α` and `k_I := I/η_I`.

For arbitrary statistically stationary, homogeneous forcing `F` (white or non-white/deterministic), defining `Q_F(h) = ½(⟨θ(x)F(x+h)⟩ + ⟨θ(x+h)F(x)⟩)` (reducing to `½Σ_n⟨g_n(x)g_n(x+h)⟩` for additive white noise), `M_α(h) = ⟨θ(x)(ℒ_α θ)(x+h)⟩`, and `D_m(h) = ⟨(Λ^m θ)(x)(Λ^m θ)(x+h)⟩`:
$$\nabla_{\mathbf{h}}\cdot \langle (\delta\theta)^2 \delta\mathbf{u}\rangle = -4Q_F(\mathbf{h}) + 4\alpha M_\alpha(\mathbf{h}) + 4\nu_m D_m(\mathbf{h}).$$
Substituting `Q_F(0) - α M_α(0) = ε_ν` and averaging isotropically over `|h| ≤ ℓ` yields:
$$S_3^\parallel(\ell) = -2\varepsilon_\nu\ell\Big[1 - \mathfrak{C}_F(\ell) + \mathfrak{C}_\alpha^+(\ell) - \mathfrak{C}_\nu(\ell)\Big],$$
with (all positive for monotone correlations):
$$\mathfrak{C}_F(\ell) = \frac{2}{\varepsilon_\nu\ell^2}\int_0^\ell r\,[Q_F(0)-\bar Q_F(r)]\,dr, \quad \mathfrak{C}_\alpha^+(\ell) = \frac{2\alpha}{\varepsilon_\nu\ell^2}\int_0^\ell r\,[M_\alpha(0)-\bar M_\alpha(r)]\,dr, \quad \mathfrak{C}_\nu(\ell) = \frac{2\nu_m}{\varepsilon_\nu\ell^2}\int_0^\ell r\,\bar D_m(r)\,dr.$$
*(Note: Valade et al. 2025 Eq. (3.1) writes a single minus-sign `ℭ_f` with `α/ε` rather than separating `+ℭ_α^+` and `-ℭ_F`!)*

**Exact consequences for forcing/damping dependence:**
1. **Smooth forcing + `band`/`hypo` damping (`γ=1`):** Expanding `Q_F(r) = I[1 - ¼⟨k²⟩_F r² + …]` and `M_α(r) = M_α(0)[1 - ¼⟨k²⟩_α r² + …]` gives
   $$\mathfrak{C}_F(\ell) - \mathfrak{C}_\alpha^+(\ell) = \frac{1}{8\varepsilon_\nu}\big[I\langle k^2\rangle_F - \varepsilon_\alpha\langle k^2\rangle_\alpha\big]\ell^2 + O(\ell^4), \qquad \mathfrak{C}_\alpha^+(\ell) \propto \ell^2.$$
   When `⟨k²⟩_F > ⟨k²⟩_α` (e.g., broadband `W` with sharp drag `|k|≤k_d`, or `hypo`), decreasing `φ_ν` (stronger damping) **amplifies** the `O(ℓ²)` contamination via `φ_ν^{-1}`. When `⟨k²⟩_F = ⟨k²⟩_α` (narrow shell forced & damped on the same shell), `φ_ν^{-1}` cancels at `O(ℓ²)`.
2. **Uniform Ekman drag (`γ=0`, `ℒ_α = I`):** Since `M_0(0) - M̄_0(r) = ½ S_2^θ(r)`, we obtain the **non-analytic inertial-range scaling**
   $$\mathfrak{C}_\alpha^+(\ell) = \frac{\alpha}{\varepsilon_\nu\ell^2}\int_0^\ell r\,S_2^\theta(r)\,dr \propto \frac{\alpha}{\varepsilon_\nu}\,\ell^{\,\zeta_2^\theta} \quad (\text{NOT } \ell^2!).$$
   Because `ℭ_α^+` enters with a **plus** sign (`1 - ℭ_F + ℭ_α^+ - ℭ_ν`), Ekman drag **lifts `S_3^∥/(-2ε_ν ℓ)` strictly above `1.0`** in the inertial range and biases the apparent local slope `ζ_3^∥ > 1` (confirmed directly in DNS: `W512_m4_ek008` gives `CA_slope = 1.02`, `Yag = 1.17`, `ζ_3^∥ = 1.13 ± 0.05`!).
3. **Note on `ℓ → 0` and `ℓ → ∞`:** As `ℓ → 0`, `ℭ_ν(ℓ) → 1`, so `1 - ℭ_ν → 0`; as `ℓ → ∞`, `1 - ℭ_F + ℭ_α^+ → 1 - (I - ε_α)/ε_ν = 0` identically. (Checked symbolically with SymPy.)

### 2.3 Finite-`α`, Finite-`ν` Hamiltonian Cubic Law (Extending Liu, Lu, & Wang 2026)
From `∇_h·⟨δu δθ δψ⟩ = -2 K_F(h) + 2α B_α(h) + 2ν_m A_m(h)` with `K_F(0) - α B_α(0) = γ_ν = ν_m A_m(0)`, expanding at small `ℓ`:
$$S_H(\ell) = -\gamma_\nu\ell + \frac{\chi - \alpha\chi_\alpha}{8}\,\ell^3 + O(\ell^5), \qquad \chi_\alpha := -\Delta B_\alpha(0) = \sum_{\mathbf{k}\neq 0} 2 E(k)\,|\mathbf{k}|\,L_\alpha(\mathbf{k}).$$
- At finite `N`, the `-γ_ν ℓ` term dominates `S_H(ℓ)` for `ℓ ≲ 0.15` (flipping the raw sign of `S_H` negative!); subtracting `-γ_ν ℓ` isolates the cubic coefficient.
- For **`band` and `hypo` (`γ=1`)**, `χ_α < ∞` uniformly in `ν`: at finite `α`, the true coefficient is `(χ - α χ_α)/8`, **NOT** the bare `χ/8` of Liu, Lu, & Wang (2026) Theorem 2.9(i). On the three well-equilibrated runs `W512_m4_b01`, `W512_m4_hy050`, and `W256_m4_b01_f64`, `(corr − obs)/obs` is `−4.0%`, `+4.6%`, and `+13.4%`, respectively, whereas `(obs − bare)/bare` is `−42.1%`, `−54.5%`, and `−44.3%` (`(bare − obs)/obs = +72.7%, +119.9%, +79.6%`). Larger finite-window or anisotropic residuals remain on `W512_m4_b003` (`+24.9%`), `W1024_m4_b01` (`+35.7%`, `T/τ_I = 2.2`), `N512_m4_b01` (`+39.1%`, `budg = −0.108`), and `K512_m4_b01` (`−44.2%`, anisotropic forcing).
- For **`ekman` (`γ=0`)**, `χ_α = ⟨|Λ^{1/2}θ|²⟩` diverges UV as `k_ν^{1/3}` — **destroying the `O(ℓ³)` expansion** (confirmed in DNS: `W512_m4_ek008` gives `+0.024` vs bare `+0.343`, and `α χ_α = 4.33 > χ = 2.75`!).

### 2.4 Exact Higher-Order Mixed (Casimir) Balances — Why `ζ_{2q+1}^∥` Is Not Closed by Dynamics
For Laplacian viscosity (`m=1`) and any integer `q ≥ 1`, integration by parts (verified numerically to `~1e-16`) yields `⟨(δθ)^{2q-1} δ(Δθ)⟩ = (1/q)Δ_h⟨(δθ)^{2q}⟩ - 2(2q-1)⟨(δθ)^{2q-2}|∇θ|²⟩` (after `h ↔ -h` symmetrization). Hence for stationary homogeneous SQG:
$$\nabla_{\mathbf{h}}\cdot\langle \delta\mathbf{u}\,(\delta\theta)^{2q}\rangle = -4q(2q-1)\,\langle (\delta\theta)^{2q-2}\varepsilon(\mathbf{x})\rangle + 2\nu\,\Delta_{\mathbf{h}}\langle(\delta\theta)^{2q}\rangle + 2q\langle(\delta\theta)^{2q-1}\delta F\rangle - 2q\alpha\langle(\delta\theta)^{2q-1}\delta(\mathcal{L}_\alpha\theta)\rangle,$$
where `ε(x) = ν|∇θ(x)|²`. For Gaussian white-in-time forcing, Itô's formula replaces `2q⟨(δθ)^{2q-1}δF⟩` by `+4q(2q-1)[Q_F(0)-Q_F(h)]⟨(δθ)^{2q-2}⟩`, yielding:
$$S_{2q+1}^\parallel(\ell) = -\frac{4q(2q-1)}{\ell}\int_0^\ell r\,\big[\langle(\delta\theta(r))^{2q-2}\varepsilon(\mathbf{x})\rangle - (Q_F(0)-\bar Q_F(r))S_{2q-2}^\theta(r)\big]\,dr + 2\nu\frac{dS_{2q}^\theta}{d\ell} - \frac{2q\alpha}{\ell}\int_0^\ell r\,\overline{\langle(\delta\theta)^{2q-1}\delta(\mathcal{L}_\alpha\theta)\rangle}(r)\,dr.$$
- At **`q = 1`**, `(δθ)^0 = 1` closes the first term to `-2ε_ν ℓ`, fixing **`ζ_3^∥ = 1`** independently of forcing.
- At **`q ≥ 2`**, the balance is **NOT closed** by a constant flux: it couples directly to the **dissipation–increment correlator** `⟨(δθ(ℓ))^{2q-2} ε(x)⟩`. Thus `ζ_{2q+1}^∥` cannot be derived from global Casimir flux alone; instead, inertial-range scaling implies the falsifiable relation `⟨(δθ(ℓ))^{2q-2} ε(x)⟩ ∝ ℓ^{ζ_{2q+1}^∥ - 1}` and a **negative dissipation–increment anomaly** `δ_{2q-2} := (ζ_{2q+1}^∥ - 1) - ζ_{2q-2}^θ` (K62 log-normal predicts `δ_2 = -(7/3) μ_{62} ≈ -0.373` for `μ_{62} = 0.16`). In DNS (`m=4`, proxy `ε_4 = ν_4|Δ²θ|²`), `W512_m4_b01` yields `ζ_5^∥ - 1 = 0.55 ± 0.11`, `slope(ce2) = 0.57 ± 0.02`, vs uncorrelated `ζ_2^θ = 0.97` (`δ_2 = -0.42`).
- Moreover, **forcing enters differently** for white-in-time (`∝ (r/ℓ_F)² φ_ν^{-1} S_{2q-2}^θ`) vs non-white/deterministic forcing (`2q⟨(δθ)^{2q-1}δF⟩`), and smooth Casimirs constrain only odd `p = 2q+1`, not even `p = 2, 4, 6`.

### 2.5 Bernard's Ageostrophic Balance (Symbolic Inverse)
With SymPy, we verified `ℒ_M[-2εℓ] = 0`, `ℒ_{u_∥}[ℓ^±1] = 0`, and `ℒ_{u_∥}[r log²(ℓ_a/r)] = [4 log(ℓ_a/r) - 2]/(3r)`, showing that the logarithmic ageostrophic term `⟨a_∥ ω⟩ ~ (ε/r) log(ℓ_a/r)` (Valade et al. 2025 Eq. 3.6) integrates to `r log²(ℓ_a/r) + O(r log(ℓ_a/r))` plus homogeneous `c₁ r + c₂ r^{-1}` terms — explaining analytically why `S_3^{u_∥}` lacks a pure power law.

---

## 3. Numerical Method & Validation

- **Solver:** `submission/PC-002433/sqg_solver.py` — 2/3-dealiased pseudo-spectral 2D SQG solver on `[0, 2π)²`, integrating-factor RK4 (`IF-RK4`) + exact Itô additive noise / exact OU update, `ctypes` backend to `libfftw3.so.3` (`float64`) / `libfftw3f.so.3` (`float32`), 1 core/job (`OMP/OPENBLAS/MKL=1`, ~114 MB RAM at `512²`).
- **Unit tests (all passed):** inviscid E/H drift over 200 steps `−3.184e-08 / −3.997e-09` (`f64`) and `−2.631e-08 / −1.951e-08` (`f32`); Parseval `|u|²=θ²` rel. diff `2.542e-16`; `max|∇·u| = 8.363e-14`; exact reflection conjugacy `minus↔plus` `2.665e-15`; Fourier upsampling `128→256` `1.271e-16`; Casimir IBP identity `~1e-16`; exact full-360° FFT formulas for `S_3^∥, S_5^∥, S_7^∥, S_4^θ, S_6^θ, ce_2, ce_4` verified vs `np.roll` to `~1e-20`.
- **Precision & CFL convergence (`W256_m4_b01` [`f32, cfl=0.65`] vs `W256_m4_b01_f64` [`f64, cfl=0.45`]):** `C_4^{u_∥} = 1.78±0.01 vs 1.80±0.02 (z=+0.8)`, `C_6^{u_∥} = 2.39±0.05 vs 2.38±0.11 (z=−0.1)`, `C_4^θ = 1.68±0.02 vs 1.68±0.01 (z=0.0)`, `C_6^θ = 2.13±0.07 vs 2.16±0.05 (z=+0.3)`, `Yag = 0.91 vs 0.91`, `CA_slope = 1.92 vs 1.92`, `sk_u = +0.14 vs +0.14`.
- **Forcing protocols tested:**
  - `W`: Isotropic Gaussian white-in-time `exp(-|k|²/(2k_f²))`, `k_f=3.0`, `I=1.0` (Valade et al. 2025).
  - `N`: Narrow-shell isotropic Gaussian white-in-time `k ∈ [3.0, 4.0]`, `I=1.0`.
  - `C`: Deterministic constant-power shell feedback `F̂_k = [I/(2E_s)] θ̂_k` on `k ∈ [3.0, 4.0]`, `I=1.0`.
  - `K`: Deterministic steady anisotropic Kolmogorov `F = f₀√2 cos(3y)` (`f₀=1.25` in `m=4`).
  - `D`: Deterministic steady cellular `F = f₀(cos 3x + cos 3y)` (`m=2` pilot).
  - `NG`: Mirror-symmetry-breaking finite-time OU `F = f₀[g + 0.7(g² - ⟨g²⟩)]`, `τ_f = 1.5`, `f₀=1.35` (`m=4`).
- **Hyperviscosity:** `ν_4 = 3.3e-14 (256²), 2.0e-16 (512²), 1.3e-18 (1024²)` (`k_max/k_d ≈ 1.27–1.33`, `k_ν ≈ 62 → 123 → 243`, giving `~1.0–1.4` decades of flat spectral flux `Π(k)/ε_ν ≈ 0.98–1.01` — far wider than `m=1` at matched CPU resolution!).
- **Uncertainty quantification:** Moving-block bootstrap (`B=400`, deterministic `zlib.crc32` seed per run, `bl = max(1, min(3, n_sn//6))`) and leave-one-block-out jackknife SEs (max diff `≤0.01` for `C_4` [0.0052], `≤0.05` for `C_6` [0.0483], and `≤0.11` for `C_7` [0.1073]), plus window-halving stationarity diagnostics.

---

## 4. Complete Results

### 4.1 Main 16-Run Hyperviscous Suite (`m = 4`, `N = 256² → 512² → 1024²`)

| Run | `N` | `F` | Damp | `α` | `φ_ν` | `budg` | `k_ν` | `T/τ_I` | `E(k)` | `Π/ε` | `C_K` | `Yag` | `Kerr` | `CA_slp` | `C_4^{u_∥}` | `C_6^{u_∥}` | `C_4^θ` | `C_6^θ` | `sk_u` | `sk_θ` | `F_θ(1pt)` |
|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---|---|---|---:|---:|---:|
| `W256_m4_b01` | 256 | W | band | 0.10 | 0.360 | +0.068 | 61.8 | 60.1 | −1.99 | 0.98 | 5.26 | 0.91 | 0.041 | 1.92 | `1.78±0.01` | `2.39±0.05` | `1.68±0.02` | `2.13±0.07` | +0.14 | −0.01 | 3.68 |
| `W256_m4_b01_f64` | 256 | W | band | 0.10 | 0.374 | −0.112 | 61.4 | 57.2 | −1.96 | 0.97 | 5.27 | 0.91 | 0.033 | 1.92 | `1.80±0.02` | `2.38±0.11` | `1.68±0.01` | `2.16±0.05` | +0.14 | +0.02 | 3.26 |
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
| `W512_m4_b040` | 512 | W | band | 0.40 | **0.207** | +0.230 | 121.1 | 10.5 | −1.88 | 0.99 | 5.29 | 0.95 | 0.021 | 1.96 | `1.78±0.01` | `2.45±0.03` | `1.63±0.03` | `2.06±0.09` | +0.15 | −0.00 | 3.29 |
| `W512_m4_ek008` | 512 | W | ekman | 0.08 | **0.178** | +0.263 | 120.2 | 22.1 | −1.84 | 1.13 | 5.56 | **1.17** | 0.075 | **1.02** | `1.76±0.03` | `2.32±0.15` | `1.57±0.03` | `1.96±0.12` | +0.15 | −0.02 | 3.19 |
| `W512_m4_hy050` | 512 | W | hypo | 0.50 | 0.276 | −0.116 | 120.9 | 10.3 | −1.90 | 1.07 | 5.71 | 1.02 | 0.053 | 1.90 | `1.78±0.02` | `2.47±0.09` | `1.65±0.04` | `2.04±0.14` | +0.15 | −0.05 | 3.48 |
| `W1024_m4_b01` | 1024 | W | band | 0.10 | 0.335 | −0.094 | **242.9** | 2.2 | −1.83 | 1.01 | 6.05 | 1.01 | 0.037 | 1.98 | `1.77±0.01` | `2.37±0.04` | `1.64±0.02` | `2.12±0.05` | +0.15 | −0.03 | 3.08 |

*Fit windows:* `N=256: [0.081, 0.220] (0.43 dec)`; `N=512: [0.050, 0.180] (0.56 dec)`; `N=1024: [0.030, 0.160] (0.72 dec)`. `budg = (ε_ν + ε_α − I)/I`. `Kerr = mean|S_3^∥ − S_{3,KHM}^∥|/(2ε_ν ℓ)`. `Valade et al. (2025)` log-normal `μ_{62} = 0.16 ± 0.02` gives `C_4 = 1.80, C_6 = 2.39`. `NG256_m4_b01` has 1-pt scalar skewness `sk_1pt = +0.975`.

### 4.2 Exact Full-360° FFT Mixed, Casimir & Hamiltonian Results (`N = 512²` & `1024²`)

| Run | `ζ_3^∥` | `ζ_5^∥` | `ζ_7^∥` | `ζ_2^θ` | `slope(ce₂)` | `δ₂` | `C_4^θ` (FFT) | `C_6^θ` (FFT) | `(S_H+γ_νℓ)/ℓ³` | bare `χ/8` | corr `(χ−αχ_α)/8` |
|---|---|---|---|---:|---|---:|---|---|---|---|---|
| `W512_m4_b01` | `0.98±0.06` | `1.55±0.10` | `1.86±0.41` | 0.97 | `0.57±0.02` | −0.42 | `1.66±0.02` | `2.18±0.05` | `+0.199` | +0.343 | **`+0.191`** |
| `N512_m4_b01` | `0.97±0.04` | `1.56±0.10` | `1.10±0.66` | 1.01 | `0.60±0.02` | −0.45 | `1.70±0.02` | `2.33±0.08` | `+0.217` | +0.428 | `+0.302` |
| `K512_m4_b01` | `0.86±0.05` | `1.30±0.18` | `2.03±0.44` | 1.15 | `0.55±0.03` | −0.85 | `1.74±0.03` | `2.25±0.08` | `+0.234` | +0.391 | `+0.131` |
| `W512_m4_b003` | `0.96±0.05` | `1.43±0.15` | `1.89±0.59` | 0.94 | `0.50±0.02` | −0.51 | `1.61±0.02` | `2.01±0.05` | `+0.216` | +0.343 | **`+0.269`** |
| `W512_m4_b040` | `0.91±0.08` | `1.47±0.19` | `1.78±0.47` | 1.00 | `0.54±0.04` | −0.52 | `1.64±0.03` | `2.09±0.10` | `+0.199` | +0.343 | `+0.022`* |
| `W512_m4_ek008` | **`1.13±0.06`** | **`1.85±0.14`** | `2.82±0.38` | 0.95 | `0.49±0.04` | −0.10 | `1.58±0.03` | `2.00±0.12` | **`+0.024`** | +0.343 | **`−0.197`** |
| `W512_m4_hy050` | `0.94±0.10` | `1.43±0.27` | `1.83±0.80` | 1.00 | `0.55±0.05` | −0.58 | `1.65±0.04` | `2.05±0.13` | `+0.156` | +0.343 | **`+0.163`** |
| `W1024_m4_b01` | **`1.01±0.05`** | **`1.61±0.09`** | `2.09±0.22` | 0.89 | `0.51±0.02` | −0.28 | `1.64±0.02` | `2.12±0.04` | `+0.143` | +0.343 | **`+0.194`** |

*\*Note: `W512_m4_b040` had `budg = +0.230` and `W512_m4_ek008` had `budg = +0.263` over finite windows, explaining their residual offsets; for `ek008` (`γ=0`), `χ_α` diverges UV as `k_ν^{1/3}` so the `O(ℓ³)` expansion itself breaks down.*

### 4.3 Synthesis: What Is Insensitive vs What Genuinely Depends on the Protocol
1. **Insensitive across Gaussian white-in-time bandwidth (`W` vs `N`), damping operator (`band` vs `hypo` vs `ekman`), and `3.0×` energy-leakage sweep (`φ_ν ∈ [0.178, 0.529]`):**
   - `W` and `N` agree within `≤ 1.3σ` at both `N=256` (`C_4^{u_∥}: +0.015, z=+0.7; C_4^θ: +0.002, z=+0.1`) and `N=512` (`C_4^{u_∥}: +0.002, z=0.0; C_6^{u_∥}: +0.041, z=+0.3; C_4^θ: +0.037, z=+1.3`; `ζ_3^∥ = 0.98 vs 0.97`, `ζ_5^∥ = 1.55 vs 1.56`, `ce₂ = 0.57 vs 0.60`).
   - Across `φ_ν ∈ [0.178, 0.529]` at `N=512`: `C_4^{u_∥} ∈ [1.75, 1.81]` (`μ_{ess,u} ∈ [0.108, 0.179]` for `W` runs [`0.094` for `N512`], matching Valade's `0.16 ± 0.02`; note `W1024_m4_b01` gives `μ_{ess,u} = 0.165`), `C_4^θ ∈ [1.57, 1.67]` (systematically `~0.14` below `C_4^{u_∥}`), `sk_u = +0.15` (identical to 2 dp), `sk_θ ∈ [−0.05, +0.02]`, `E(k)` slope `∈ [−1.83, −1.90]`, and `Π/ε_ν ∈ [0.98, 1.13]`. Minor `~3σ` drift appears in `W512_m4_b003` (`C_4^{u_∥} = 1.75±0.02` vs `W512_m4_b01 = 1.81±0.01`, `z = −3.0`), while `W1024_m4_b01` sits at `1.77±0.01` (`z = −2.9` vs `W512_m4_b01`, reflecting finite-window variability at `T/τ_I = 2.2` and/or slight `Re` drift).
   - **Exact-FFT `C_4^θ, C_6^θ` match lattice-shift `SF` to `≤ 0.04`** (max `0.038` on `W512_m4_ek008 C_6^θ`) across all runs.
   - **Dissipation–increment anomaly:** `δ_2 = (ζ_5^∥ − 1) − ζ_2^θ` is strongly negative (`−0.28` to `−0.58`) across all stationary `band`/`hypo` runs, and `slope(ce₂) ∈ [0.49, 0.60]` closely tracks `ζ_5^∥ − 1 ∈ [0.43, 0.61]` rather than uncorrelated `ζ_2^θ ∈ [0.89, 1.01]`.
   - **Mixed ratio `ζ_5^∥ / ζ_3^∥`:** `W512 = 1.58`, `N512 = 1.60`, `K512 = 1.50`, `b003 = 1.49`, `b040 = 1.61`, `hy050 = 1.51`, `W1024 = 1.59` (vs Valade LN `1.489`, K41 `1.667`).
2. **Finite-scale non-universality controlled analytically:**
   - Changing damping from `band`/`hypo` (`CA_slope = 1.86–1.98`) to **uniform Ekman drag `γ=0`** (`CA_slope = 1.02` at `512²`) lifts `S_3^∥/(-2ε_ν ℓ)` to `1.17–1.23`, biases apparent `ζ_3^∥` to `1.13±0.06` (`ζ_5^∥` to `1.85±0.14`), and destroys the `O(ℓ³)` Hamiltonian cubic law (`+0.024` vs bare `+0.343`).
   - At finite `α`, `band` and `hypo` obey `(χ − αχ_α)/8` rather than bare `χ/8`.
3. **Genuine forcing-protocol effects & finite-`Re` crossovers:**
   - **Deterministic constant-power shell feedback (`C256_m4_b01`, `F̂_k = [I/(2E_s)]θ̂_k`):** Triggers coherent-vortex condensation runaway (`F_θ(t)` grows monotonically `2.94 → 32.5` over `t ∈ [0, 65]`), starves the direct cascade (`Π/ε = 0.53`, `Yag = 0.48`, `Kerr = 0.434`), and shifts ESS exponents sharply toward smooth-core scaling `(2, 3)`: `C_4^{u_∥} = 1.94±0.03` (`+5.4σ` vs `W256`), `C_6^{u_∥} = 2.78±0.09` (`+3.8σ`), `C_4^θ = 1.81±0.03` (`+4.2σ`), `C_6^θ = 2.52±0.10` (`+3.1σ`). *(A `512²` continuation `C512` was killed at 59 min CPU due to runaway `u_max`.)*
   - **Steady anisotropic Kolmogorov (`K`):** At `N=256`, `S_2^{θ,x}/S_2^{θ,y} ≈ 0.90` persisted across all `r` and `C_4^θ` climbed to `1.96` near forcing. At `N=512` (matched `ε_ν=0.362, φ_ν=0.339, k_ν=124.2`), **isotropy is restored deep in the inertial range (`S_2^x/S_2^y = 1.00` for `r ≤ 0.06`)** and `C_4^θ(ℓ)` drops from `2.00` (`r ∈ [0.12, 0.30]`) to `1.66` (`r ∈ [0.03, 0.09]`, matching `W512`). However, persistent vortex clustering (`F_θ = 7.61` vs `3.73`) yields slightly lower velocity ESS (`C_4^{u_∥} = 1.73±0.02, z = −3.4; C_6^{u_∥} = 2.15±0.09, z = −4.0` vs `W512_m4_b01`) and steeper flux decay (`ζ_3^∥ = 0.86±0.05`, though `ζ_5^∥/ζ_3^∥ = 1.50`).
   - **Non-Gaussian mirror-breaking OU (`NG256_m4_b01`, `sk_1pt = +0.975`, `Kerr = 0.009`):** Matches `W256` in velocity ESS (`C_4^{u_∥} = 1.81±0.02, z = +1.3; C_6^{u_∥} = 2.44±0.10, z = +0.4`), and `sk_θ` decays from `+0.023` (`r∈[0.15,0.38]`) to `+0.007` (`r∈[0.04,0.12]`), while `C_4^θ = 1.81±0.02` (`+5.5σ`) and `C_6^θ = 2.51±0.05` (`+4.4σ`) are elevated at `r ∈ [0.08, 0.22]` (archived near-forcing window `scale_dep.C4_th_near` is `1.8928` vs `W256`'s `1.7196`). *(Caveat: `NG512` was killed at the clock cap, so `NG` is only established at `N=256`.)*
4. **Additional `m = 1, 2` pilot runs (`N = 256²`, `.tmp/PC-002433/pilots/analysis.json`):** Confirm lower `k_ν = 8.1` (`m=1`, too short for scaling at `256²`) and `27–32` (`m=2`: `N` gives `C_4^{u_∥}=1.75±0.04, C_4^θ=1.74±0.07`; `K` `1.82±0.03`; `D` cellular `1.87±0.02`; `NG` `1.92±0.03`; `C` `1.70±0.10, F_θ=8.91`). Notice in `m=4`, `μ_rv` from the hyperviscous dissipation proxy `ε_4 = ν_4|Δ²θ|²` drops `3.51 → 1.97 → 0.85` as `N` increases (`m=4` proxy is **not** comparable to Laplacian `μ_{62} = 0.16`, whereas `μ_{ess,u} ≈ 0.11–0.18` is).

---

## 5. Key Caveats & Open Questions
- **Hyperviscosity (`m=4`) vs Laplacian (`m=1`):** Production runs use `m=4` hyperviscosity to achieve `k_ν = 62 → 123 → 243` on CPU; `W1024_m1_b01` (exact Valade Run I `ν=3e-4, m=1`) and `N1024_m4_b01`, `NG512_m4_b01` were terminated at the clock cap (21:59 EST).
- **Finite-time averaging:** `W1024_m4_b01` averages only `T/τ_I = 2.2` (5 snapshots, though upsampled from equilibrated `W512_m4_b01`, giving `~40` small-scale turnover times at `k=132`). `W512_m4_b040` and `W512_m4_ek008` retain finite budget residuals (`budg = +0.230, +0.263`).
- **`C` forcing:** Only `N=256` completed; stronger damping covering `k ≤ 6` was not tested to see whether vortex runaway can be arrested.
- **Still open:** Proof/disproof of asymptotic `Re → ∞` forcing universality for Laplacian SQG (`N ≥ 4096²–16384²`), `N ≥ 512²` convergence of `NG` and `D`, higher-order (`p ≥ 8`) saturation exponents, and dynamical closure of `⟨(δθ)^{2q-2}ε(x)⟩` for `q ≥ 2`.

---

## 6. Files & Reproduction

- `submission/PC-002433/sqg_solver.py` — FFTW3-backed dealiased pseudo-spectral SQG solver + unit tests.
- `submission/PC-002433/sqg_analysis.py` — Exact full-360° FFT KHM, `S_3^∥/S_5^∥/S_7^∥`, `S_4^θ/S_6^θ`, `ce_2/ce_4`, multi-direction SF, and refined-similarity diagnostics.
- `submission/PC-002433/run_sqg.py` — CLI simulation runner with spin-up, upsampling, and state checkpoints.
- `submission/PC-002433/analyze_suite.py` & `build_final_report_data.py` — Block-bootstrap, block-jackknife, window-halving, pairwise z-tests, and figure generation.
- `submission/PC-002433/final_results.json` — Complete analyzed dataset for all 16 Wave 1–3 runs.
- `submission/PC-002433/figures/fig{1_spectra_khm,2_exponents_ess,3_damping_hamiltonian_casimir}.png` — Summary figures.

**Verification commands (1 core):**
```bash
# Solver unit tests (~1 s):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=$PWD/.tmp/PC-002433 \
  python3 submission/PC-002433/sqg_solver.py

# Rebuild final_results.json & figures from saved raw Wave 1-3 snapshots in .tmp/PC-002433/ (not bundled in submission/PC-002433/; ~26 s):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=$PWD/.tmp/PC-002433 \
  python3 submission/PC-002433/build_final_report_data.py

# Re-run a single fast 256^2 case (e.g., W256_m4_b01, ~13 min on 1 core):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=$PWD/.tmp/PC-002433 \
  python3 submission/PC-002433/run_sqg.py --name W256_m4_b01 --outdir .tmp/PC-002433/repro_W256 \
  --N 256 --nu 3.3e-14 --m_visc 4 --alpha 0.1 --damp_type band --k_damp 3.0 \
  --forcing W --I_inj 1.0 --k_f 3.0 --cfl_max 0.65 --t_spin 15 --t_prod 50 --dt_snap 1.5 --dtype float32 --seed 101
```
