# Notes on the submission (mode `law`: `efimov_law : Efimov.GeometricLawForAll`)

Status labels: **[Lean]** proved in Lean, axioms only `propext`, `Quot.sound`, `Classical.choice`; **[paper]** proved on paper only;
**[conj]** conjectured or numerical only.

Every statement listed below is **[Lean]**. Nothing in the submitted proof is [paper] or [conj]. The paper versions of the arguments are in `work/SKETCH.md`.

## Idea
Work on the six-dimensional Euclidean space `E6` with coordinates `x`, `Y = (2/√3) y` and hyperradius `ρ = ‖z‖`, where the kinetic energy is the plain Dirichlet
integral. There is an explicit smooth positive function `Ψ` which is a generalized ground state of the three-body operator at large `ρ`. Writing a function of the sector as `Ψφ`
turns the energy into `∫Ψ²|∇φ|² - s²∫Ψ²φ²/ρ²` plus small terms, and functions `φ = h(log ρ)` see the one-dimensional problem `-h'' - s²h + λe^{2t}h = 0`.
A second explicit function `Φ` with a repulsive `3/ρ²` gives a spectral gap above this radial channel. No Fourier transform, no spectral theorem for unbounded operators and no
Rellich theorem is used; eigenfunctions are replaced by approximate eigenvectors from finite-dimensional linear algebra.

## Modules (order of concatenation in `Solution.lean`) and main lemmas
1. `Basics`: existence and uniqueness of the exponent `s` (`exponent_exists`, `exponent_unique`), a critical potential exists (`exists_critical`, so the target is not vacuous), implications between the milestones.
2. `Base6`, `Geom`, `GroundState`, `Radial`, `Defs`: `E6`, the sector `D6`, forms `en6`, `ip6`, min-max values `lev6`; integration by parts; ground-state representation `en6_ground`; calculus of `h(log ρ)`.
3. `RadialSmooth`, `TwoBody`: `contDiff_comp_norm`; `exists_resonance`: for critical `V` a smooth positive radial `f` with `Δf = Vf` and `f = 1/|x|` for `|x| ≥ a`.
4. `Transfer`: `bosonLevel_eq_lev6`.
5. `MinMaxAbs`: `exists_approx_eigen`, `absLevel_le_of_quasimode` (quasi-mode gives an upper bound for the next min-max value).
6. `Poinc`: `poincare_convex`, `finite_rank_approx` (replacement for Rellich).
7. `RadialODE`: decaying solution `k` of `k'' = (e^{2τ}-s²)k`, `shift` (quasi-periodicity), `wronskian`: `(1-e^{-2u})∫k(τ)k(τ-u)e^{2τ}dτ = B sin(su)`, `green`.
8. `Forms`, `Tools`: bilinear forms on `D6`; radial integrals against `Ψ²`; weak radial equation; Cauchy-Schwarz in the tubes.
9. `TrialNeg`: `lev6_neg` (all levels negative). `Effect`: `lev6_tendsto` (levels tend to 0), `vanish` (approximate eigenfunctions lose their mass in every ball).
10. `RadConst`: `∫G(ρ)Ψ² = v∫G r dr + O(∫|G|dr)`. `GeomC`: `exists_geom`, the explicit `Ψ = Σ_i F(z_i)`, `F(x,Y) = f(x) sinh(s arctan(f(x)|Y|))/(2|Y|)`,
    and `Φ` with `sin(√3 ·)` in place of `sinh(s ·)`. The exponent equation `s cosh(πs/2) = (8/√3) sinh(πs/6)` is used exactly once, to cancel the `ρ^{-2}` term inside the tubes `|x_i| < a`.
11. `TubePoinc`: `tube_poincare`. `Gap`: `gap` (constant `3+s²` up to `O(1/R)`), `coercive`.
12. `Duality`: `duality`: radial averages of an approximate eigenfunction agree with a multiple of `k(log ρ + ½ log λ)` up to a small error.
13. `ModelFun`: overlaps, norms and equations of the model functions `Ψ k(log ρ + ½ log λ)`; the sum of two of them with energies `λ` and `λe^{-2π/s}` is a quasi-mode at the smaller energy.
14. `ThmC`: `eig_close`: every approximate eigenfunction with small eigenvalue `-λ` is `L²`-close to a multiple of the model function.
15. `Final`: `lev6_ratio`. Orthogonality of consecutive approximate eigenfunctions plus the Wronskian integral gives `limsup E_{n+1}/E_n ≤ e^{-2π/s}`; the quasi-mode gives `liminf ≥ e^{-2π/s}`.

## Open gaps
None in the submitted theorem. Not attempted: a rate of convergence, sectors other than bosonic `L = 0`, the full space without symmetry, unequal masses.

## Approaches that failed or were changed on the way
* A first version of the interface for the tube integrals assumed `∫G r dr < ∞`; this excludes the weight `r^{-2}` needed in `TubePoinc`. Replaced by `∫G dr < ∞`.
* Proving calculus lemmas directly on `E6` ran into elaboration timeouts; they are proved for a general inner product space and then specialised.
* Two sharper bounds of the sketch were not needed: `∫_T^∞ k_λ² ≤ C log(1/λ)` was replaced by `C λ^{-1/2}`, and the cutoff function planned for `Effect` by the ground-state representation on the whole space.
* Numerical checks (`work/num/check_psi.py`, not part of the proof): `s = 1.00623782510…`, `e^{2π/s} = 515.035`, and the behaviour of `HΨ/Ψ`, `HΦ/Φ` inside and outside the tubes; they were done before the Lean proof of `exists_geom`.
