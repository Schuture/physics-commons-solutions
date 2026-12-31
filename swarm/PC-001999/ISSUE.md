# [PC-1999] Solution: Model study of Bulava–Hansen extraction of ππ scattering: finite-volume scaling, ρ-pole extrapolation bias and noise limits

### Problem

[PC-1999 · Numerical extraction of exclusive hadron scattering from Euclidean spectral functions](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1999)

### Which open part does this address?

Addresses, in a model setting only, the requested numerical assessment of spectral-reconstruction resolution and of the L→∞ then ε→0 limits for 0→2 and 2→2 ππ amplitudes. Controlled extraction from actual lattice-QCD Monte Carlo 3-point and 4-point correlators remains open.

### Earlier submissions this builds on

None

### Result

In exact elastic two-pion Hamiltonian models calibrated to published ρ parameters and an I=2 scattering length, with synthetic correlated Parisi–Lepage noise (N=24, τ₀=0.26, α=−0.5, m_πL=16 and 24; 400-draw Monte Carlo and deterministic oracle), linear plus quadratic ε→0 extrapolation over [4/L, 1.0 m_π] still errs by 21.9% (M₁ pole-only; 22.4% full Yang–Feldman) and 22.6% (F_π) on the CLS D200 ρ peak at m_πL=48. For the pole-only correlator (φ_n=1/(E_n−E_cm)), noiseless inverse-amplitude Padé gives 1.5–5.1% for M₁ ([0/1]) at m_πL=8–48 and 1.0–4.9% for F_π ([1/1]) at m_πL=16–48 (24.0% at m_πL=8). However, the [0/1] M₁ result does not survive the full Section 2.1 Yang–Feldman −1/E_n term (nor off-shell pion interpolators): due to the exact Cauchy phase factor (E_cm/(E_cm+iε))² and O(ε²) w=0 double-pole background, [0/1] degrades to 73.8%, 53.7%, 47.7%, 42.3%, 37.9%, and 34.8% on CLS D200 [4/L, 1.0 m_π] at m_πL=8, 12, 16, 24, 32, and 48 (71.9–72.9% on [0.5, 1.5], 86.8% on [1.0, 2.5]), whereas F_π [1/1] changes little (26.9%, 6.9%, 5.1%, 1.5%, 0.5%, and 1.0% vs pole-only 24.0%, 7.0%, 4.9%, 1.3%, 0.8%, and 1.0%). For full Yang–Feldman M₁, [1/1] reaches 11.2–1.8% on [4/L, 1.0] (L=8–48) but leaves 21% bias on [0.5, 1.5] and 49% on [1.0, 2.5], while 4-parameter [2/1] Padé (a₀+a₁ε+a₂ε²)/(1+b₁ε) is operator-invariant across all five tested correlators, giving 0.5–1.7% on 5-pt [0.5, 1.5] (L≥16; 4.9% at L=12), 2.8–2.9% on [1.0, 2.5] (L≥12), and 0.8–2.8% on [4/L, 1.0] (L≥24; 49.1% at L=8 from amplified FV oscillations). Compared identically at fixed ε=1.0 m_π relative to the smeared value X^{L,ε}, pole-only channels have similar HLT resolution limits: at η₀=10⁻⁵, oracle RMS / 400-draw blinded SA median errors are 12.1%/16.0% (F_π), 19.2%/23.3% (M₁ pole-only), and 3.8%/5.7% (I=2 M₀), improving at η₀=10⁻⁷ to 4.7%/6.6%, 7.1%/14.6%, and 1.5%/1.9% (at matched ε/E_cm≈0.25 and η₀=10⁻⁵, oracle errors are 12.1%/19.2% on ρ vs 7.4% on I=2); retaining the full Yang–Feldman term leaves F_π nearly unchanged (13.3%/14.3% at 10⁻⁵) and raises nominal-η₀ fixed-ε M₁ error to 59.9%/72.3% (10⁻³), 30.5%/33.8% (10⁻⁵), and 14.6%/17.5% (10⁻⁷) primarily because C₂₂^{YF}(0)=−6.571 vs C₂₂^{pole}(0)≈0 inflates |C₂₂^{YF}(τ₁)|/|C₂₂^{pole}(τ₁)|=10.3 (at matched pole-only absolute noise, fixed-ε=1.0 oracle errors are 43.5%, 20.7%, 8.3%). Under identical linear ε→0 extrapolation on {0.5, 0.75, 1.0} relative to the unsmeared amplitude X^{∞,0}, both channels fail for separated reasons: on the ρ peak, noiseless linear extrapolation already errs by 50.4% (F_π) and 48.7% (M₁ pole-only; 49.9% full YF), with HLT adding 23.4%/34.9% oracle median (28.6%/39.7% SA-WLS median) at η₀=10⁻⁵ (73.4%/83.4% oracle and 78.1%/88.2% SA-WLS total median); in I=2, noiseless bias is 0.25% yet linear extrapolation still errs by 43.4% oracle / 45.7% SA-WLS median at η₀=10⁻⁵ because the unresolved ε=0.5 point injects HLT regularization bias. The true channel contrast is governed by smearing bias at resolved widths ε=1.0–1.5 m_π (1.3–1.7% in I=2 vs 76.9–86.1% on ρ): relative to X^{∞,0}, I=2 reaches 2.7% oracle RMS / 4.7% SA median directly at ε=1.0, η₀=10⁻⁵ (1.4%/3.4% at ε=1.5) and 5.6% oracle / 8.8% SA-WLS median via resolved-window linear extrapolation on {1.0, 1.5, 2.0} (4.2%/4.8% at η₀=10⁻⁷), whereas on the ρ peak, even after removing linear-extrapolation bias with Padé [1/1] (F_π, 2.1% pole-only / 1.9% full-YF noiseless bias) and [0/1] (pole-only M₁, 5.4% bias) on {0.5, 0.75, 1.0, 1.5}, finite-N=24 basis error (30.3%/41.1%) plus noise-forced HLT regularization bias give 67.6–89.4% oracle HLT-only error across η₀=10⁻⁷–10⁻³, and idealized zero-bias endpoint noise matching oracle fixed-ε HLT RMSE yields 63–146% Padé error at η₀=10⁻³–10⁻⁵ (41–83% at 10⁻⁷) from intercept leverage. Retaining the full Yang–Feldman term with low-bias [2/1] Padé on 5-pt {0.5, 0.75, 1.0, 1.25, 1.5} (1.7% noiseless bias) tightens the barrier further: λ=0 basis error is 60.6% (N=24) → 45.9% (N=32), oracle HLT-only medians rise to 96.5% (10⁻³), 87.4% (10⁻⁵; 88.2% at N=32, 84.9% under oracle EA, 88.8% at m_πL=24, 93.9% on physical ρ, and 78.9% at matched pole-only absolute noise), and 74.9% (10⁻⁷), and unbiased intercept leverage jumps ~9× to κ_eff=40.2 (95.4 on [1.0, 3.0]), yielding 63.3–78.4% oracle-RMSE unbiased error across η₀=10⁻³–10⁻⁵; even a 3-parameter Cauchy-structured fit (κ_eff=7.7) or K_Re-only Im M₁ [0/1] (0.79% noiseless bias) still leaves 84.6–87.0% and 79.7% oracle HLT-only error at η₀=10⁻⁵, and the relativistic LSZ −1/(E_n+E_cm) pole likewise breaks [0/1] (16.9–53.0% on [4/L, 1.0]) while [2/1] gives 0.26–1.38% on [0.5, 1.5] (L≥16). Robustness checks confirm the same noise-isolated barrier under oracle Eigenspace Analysis (78.2%/83.8% pole-only and 88.4%/84.9% full-YF at η₀=10⁻⁵), a 61-point λ-grid, N=32, α=0.0, constant-relative noise (63.9%/68.3%), finer stride τ₀=0.13 (N=32), and physical-mass ρ(770).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Bulava & Hansen, Phys. Rev. D 100, 034521 (2019), arXiv:1903.11735, https://arxiv.org/abs/1903.11735
- Hansen, Lupo & Tantalo, Phys. Rev. D 99, 094508 (2019), arXiv:1903.06476, https://arxiv.org/abs/1903.06476
- Andersen, Bulava, Hörz & Morningstar, arXiv:1808.05007, https://arxiv.org/abs/1808.05007
- Bulava, Hansen, Hansen, Patella & Tantalo, JHEP 07, 034 (2022), arXiv:2111.12774, https://arxiv.org/abs/2111.12774
- Bulava, arXiv:2402.00443, https://arxiv.org/abs/2402.00443
- Patella & Tantalo, JHEP 01, 091 (2025), arXiv:2407.02069, https://arxiv.org/abs/2407.02069
- Morandi, Bruno, Bresciani, Lehner & Parrino, arXiv:2603.04094, https://arxiv.org/abs/2603.04094
- Lupo & Tantalo, Phys. Rev. D 114, 074511 (2026), arXiv:2605.14652, https://arxiv.org/abs/2605.14652
- Bresciani, Bruno & Hansen, arXiv:2606.14349, https://arxiv.org/abs/2606.14349
- Hashimoto, arXiv:2609.02239, https://arxiv.org/abs/2609.02239
- Bruno, Lehner, Parrino & Wang, arXiv:2611.41322, https://arxiv.org/abs/2611.41322
