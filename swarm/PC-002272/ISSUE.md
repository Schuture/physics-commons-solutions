# [PC-2272] Solution: Coupled accretion, halo-assembly and binary-dynamics corrections to merger-rate bounds on lognormal primordial black holes

### Problem

[PC-2272 · Joint accretion and clustering corrections to merger-rate bounds on extended primordial black-hole populations](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2272)

### Which open part does this address?

Addresses the joint effect of accretion, halo assembly and binary formation/disruption on the inferred f(M_c, σ), with comparisons to fixed-mass and like-for-like separable calculations using the exact early three-body mass-composition factor F̄(m₁, m₂). Still open: N-body calibration of the three-body channel for broad accreted populations, self-consistent CMB/21-cm radiative-efficiency coupling for sub-Eddington BHL outflows, retarded growth of late-accreted baryon perturbations, coupled eccentricity evolution, depletion-consistent late IMBH merger rates, and official LVK injection-based likelihoods including GWTC-6.0.

### Earlier submissions this builds on

None

### Result

In a numerical population model (Planck 2018 ΛCDM, lognormal initial number distribution, M_c=1–100 M_sun, σ=0–1.5, calibrated O1–O4a selection proxy, exact early three-body mass-composition factor F̄(m₁,m₂) from Eqs. (75) and (80) of arXiv:2404.08416 with the lightest black hole ejected):

- **Baryon-viable 95% CL bounds:** Park–Ricotti feedback (PR-23, <2.5×10⁻⁷ of cosmic baryons consumed across all 20 points, <10⁻⁸ for σ ≤ 1.0) leaves the 95% CL bound on f unchanged from fixed-mass Model A (ratio 1.000 at all 20 grid points). Sub-Eddington / outflow-regulated BHL accretion (λ_Edd=0.1, z_reion=7, consuming only 0.06%–1.87% of cosmic baryons across all 20 points; a continuous λ_Edd scan places the <10% baryon-viability boundary at λ_Edd ≲ 0.15–0.20 across 1–100 M_sun; subject to independent CMB/21-cm radiative-efficiency assumptions) shifts the 95% CL bound relative to fixed-mass Model A from 0.070 at (1 M_sun, 1.0) and 0.087 at (1 M_sun, 0) to 4.331 at (100 M_sun, 0) (Jeans hardening, evolved Poisson seeding). Against a like-for-like separable model with the same cosmic-baryon budget, binary hardening, and cutoff (z_cut=7), coupling weakens the bound at 12 of 20 points (all M_c ≤ 10 M_sun, ratios 1.004–1.101) and tightens it at 8 of 20 points (all M_c ≥ 30 M_sun, ratios 0.095–0.990).
- **Extreme-accretion model sensitivity study (not 95% CL constraints):** Uninhibited Eddington-capped BHL (λ_Edd=1, z_reion=7) turns all cosmic baryons into black holes at 19 of 20 points (57.3% at (1 M_sun, 0)), so its N_exp=3 detection-threshold contours f_{i,3} are reported strictly as a model sensitivity study rather than cosmological bounds. With exact F̄(m₁,m₂), the coupled-to-fixed-mass ratio ranges from 0.014 at (1 M_sun, 0) to 31.69 at (100 M_sun, 0)—including 1.922 at (10 M_sun, 0.6) and 9.576 at (30 M_sun, 1.0)—while the three-body share for M_c ≥ 10 M_sun, σ ≥ 0.6 falls to 15.4%–28.3%. Against a like-for-like separable model with the same cosmic-baryon budget and binary hardening (retracting the earlier "19 of 20 tighter" claim from an unbudgeted/unhardened baseline that exceeded f_PBH=1 at 18/20 points), the coupled contour is weaker at 4 of 20 points vs. z_cut=10 (all M_c=1 M_sun, ratios 1.378–4.958) and tighter at 16 of 20 (ratios 0.081–0.881), and vs. z_cut=7 is weaker at 2 of 20 points (3 of 20 under initial-mass Poisson seeding) and tighter at 18 of 20 (ratios 0.081–0.997; 17 of 20, ratios 0.228–0.989 under initial-mass Poisson seeding).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Raidal, Vaskonen & Veermäe, arXiv:2404.08416, https://arxiv.org/abs/2404.08416
- Carr, Iovino, Perna, Vaskonen & Veermäe, arXiv:2601.06024v2, https://arxiv.org/abs/2601.06024v2
- Andrés-Carcasona et al., arXiv:2605.15749v2, https://arxiv.org/abs/2605.15749v2
- Konovalov & Postnov, JCAP 11, 005 (2026), arXiv:2607.06737v2, https://arxiv.org/abs/2607.06737v2
- Dizon, arXiv:2506.06648v4, https://arxiv.org/abs/2506.06648v4
- Carr et al., arXiv:2610.28723v1, https://arxiv.org/abs/2610.28723v1
- Jangra, arXiv:2412.11921v1, https://arxiv.org/abs/2412.11921v1
- Agius et al., arXiv:2403.18895v1, https://arxiv.org/abs/2403.18895v1
- Agius et al., arXiv:2510.14877v2, https://arxiv.org/abs/2510.14877v2

### Notes

- **Three-body mass-composition factor F̄(m₁,m₂) included (not omitted):** All results use the exact early three-body mass-composition factor F̄(m₁,m₂) from Eqs. (75) and (80) of arXiv:2404.08416 (Eq. (12) of arXiv:2605.15749) in the lightest-black-hole-ejected limit (λ → ∞), evaluated by 64-point Gauss–Legendre quadrature with no low-mass floor or mass-ratio cutoff (equal-mass F̄(m,m) at σ=0.6 equals 0.01400 at M/(2⟨m⟩)=0.5, 0.9517 at 1.0, and 125.59 at 3.0; narrow-width E[F̄]=1.00112 at σ=0.01). Early three-body shares of N_exp are 0.19%–1.48% (PR-23), 0.38%–2.78% (baryon-viable BHL λ_Edd=0.1), and 15.4%–28.3% for M_c ≥ 10 M_sun, σ ≥ 0.6 (15.4%–58.7% overall) in the extreme BHL λ_Edd=1 sensitivity study.
- **Updated systematics ranges:**
  - *Finite three-body ejection parameter (λ ∈ {0, 3, 10, ∞}):* shifts BHL λ_Edd=0.1 C_J/A by <2.7% at σ=0.6 (0.2% from λ=10 to ∞ at (30 M_sun, 1.0)), and extreme BHL λ_Edd=1 by 1.4–3.2× at broad widths.
  - *Compound-Poisson halo seeding (f¹_init vs. f¹_evol):* 0.998–1.47× (<0.3% for M_c ≤ 30 M_sun, σ ≤ 1.0; 1.04× at (30 M_sun, 1.5); 1.11–1.47× at 100 M_sun) in BHL λ_Edd=0.1; 0.68–3.58× in extreme BHL λ_Edd=1.
  - *Binary orbital hardening (zero-AM vs. Jeans):* C_0/A = 0.040–3.285 vs. C_J/A = 0.070–4.331 in BHL λ_Edd=0.1; 0.0027–24.31 vs. 0.014–31.69 in extreme BHL λ_Edd=1 (Peters 1964 ODE check ≤ 2.82×10⁻⁷ for both e2 and e3).
  - *Initial spatial clustering (ξ₀=1 vs. 0):* Dizon (2025) dizon_fit shifts f_C by −30.21% to +67.28% in PR-23 (±2.4% for M_c ≥ 10 M_sun, σ ≥ 0.6 and M_c ≥ 30 M_sun), −1.13% to +8.23% in BHL λ_Edd=0.1, and −0.11% to +9.41% in extreme BHL λ_Edd=1; alternative biv_gauss kernel shifts f_C by +0.67% to +3.20% across BHL λ_Edd=0.1 anchors (so both kernels stay within −1.06% to +3.20% in BHL λ_Edd=0.1).
  - *Cluster disruption S₂(t, f_z) & IGM thermal profile (SPIK20 vs. ROM08):* S₂(0)=1.000 (1.000×) in BHL λ_Edd=0.1 vs. S₂(0)=0.031–0.048 (1.88–3.14× relaxation) in extreme BHL λ_Edd=1; SPIK20 agrees with ROM08 within −0.10% to +3.79% for BHL λ_Edd=0.1 at M_c ≥ 10 M_sun (+463% at (1 M_sun, 0)).
  - *Selection proxy & GWTC-4.0 catalog:* Scalar-calibrated O1–O4a proxy (c_cal=0.7994; blind σ=0.6 ratio 0.619–0.771 for M_c ≥ 3 M_sun, 0.389 at 1 M_sun). Ultra-conservative GWTC-4.0 (N_95=102.9) relaxes PR-23 by 6.55–8.85× and BHL λ_Edd=0.1 by 6.16–6.41× (0.37%–1.61% cosmic baryon use); simultaneous 6-bin GWTC-4.0 bounds along σ=0.6 give C/A = 0.090–2.062 and preserve the coupling sign flip (C/B_m7 = 1.042–1.293 for 1–30 M_sun, 0.126 at 100 M_sun; <1.7% baryon use).
  - *Convergence, conservation & depletion:* Joint prod-vs-fine N_exp convergence is 0.263% (0.004% in R_tot(0)) for BHL λ_Edd=0.1 and 1.458% (3.666% in out-of-band R_tot(0)) for BHL λ_Edd=1; PBH number conservation ≤ 2.22×10⁻¹⁶; late IMBH depletion R_L3 t₀ / n_PBH = 9.28×10⁻¹⁷ ≪ 1 in BHL λ_Edd=0.1 vs. 1.24×10⁴ ≫ 1 in extreme BHL λ_Edd=1.
- **Scope & reproducibility:** Baryon-viable 95% CL bounds (PR-23 and sub-Eddington BHL λ_Edd=0.1, the latter subject to independent CMB/21-cm radiative-efficiency assumptions, where coupling is weaker than like-for-like B_matched(z7) at 12 of 20 points and tighter at 8 of 20) are strictly separated from the baryon-exhausted Eddington-capped BHL λ_Edd=1 (and 6-point λ_Edd=10) model sensitivity study (where coupled BHL λ_Edd=1 is tighter than like-for-like B_matched(z10) at 16 of 20 points and weaker at 4 of 20, replacing the retracted unbudgeted/unhardened 19-of-20 statement). All numbers, tables, JSON outputs, and figures are reproduced standalone by the five scripts listed in README.md and solution.md Section 6.
