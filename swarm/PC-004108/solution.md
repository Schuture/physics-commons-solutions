# PC-004108: Global Path-Integral Crystal Structure Prediction for Solid Methane (CH₄)

**Verdict: `partial`** — We construct and validate a symmetry-agnostic, zero-seeded global crystal structure prediction (CSP) pipeline that represents candidate packings directly as extended nuclear path-integral distributions (translational centroids + ring-polymer beads + continuous SO(3) orientational clouds) and ranks discovered candidates using exact path-integral Helmholtz/Gibbs free energies via replica-exchange thermodynamic integration (TI) with a discrete-`P` quantum Einstein crystal + free quantum spherical-top rotor reference. Using two rigid-body 5-site tetrahedral CH₄ potentials (verbatim published OPLS-AA with `q_H = +0.060 e`, and an octupole-scaled sensitivity variant `q_H = +0.143 e`), the pipeline discovers close-packed FCC/HCP/BCC motifs from random triclinic cells (`Z = 1, 2, 4, 8`) with zero prototype seeding, demonstrates strong non-Gaussian orientational delocalization (where fixed-orientation harmonic/Gaussian approximations exhibit 18–28/48 negative rotational modes), correctly ranks plastic Phase I (`Fm-3m` / melted `Fm-3c`) decisively below static-0 K and potential-energy-ranked competitors at 50 K, and captures the bimodal partial ordering of Phase II (`Fm-3c`) at 10–30 K (`q_H = 0.143 e`). The verdict is `partial` rather than `result` because the demonstration uses rigid-molecule empirical pair potentials (not flexible-molecule DFT or an ab initio MLIP), treats `OPLS-AA` without reproducing the exact experimental 20.4 K Phase II–I boundary, and exhibits a residual ~1 K statistical near-degeneracy between plastic `Fm-3m` and plastic `HCP` at 50 K in `OPLS-AA` (`N = 108` vs `96`, `P = 4`).

---

## 1. Prior Literature Check

We inspected the following references directly before writing this summary:
- **Poletaev & Oganov (2025/2026)**, arXiv:2512.24849 (*npj Comput. Mater.*, 2026): evolutionary CSP integrated with SSCHA (Gaussian trial distribution) and MLIPs/TDEPs, validated on `LaH10`. Does not treat non-Gaussian orientational delocalization or plastic rotors.
- **Wang et al. (2026)**, arXiv:2604.20230 (*Phys. Rev. B* 114, 194102): Deep Free Energy learning of the SCHA free-energy surface for `La-Sc-H` at 200 GPa, 300 K; explicitly notes that Gaussian SCHA breaks down when nuclear density deviates significantly from a Gaussian.
- **Shapeev, Novikov & Spirande (2026)**, arXiv:2611.36489: Bayesian/Gaussian-process reconstruction of quantum free energies from PIMD for *two previously selected* benzene phases (no global structure search).
- **Kapil & Engel (2021/2022)**, arXiv:2102.13598 (*PNAS* 119, e2111769119): end-to-end ab initio Gibbs free energies via MLIPs and TI for organic polymorphs (benzene, glycine, succinic acid), without global search over delocalized/plastic nuclear distributions.
- **Solid CH₄ experiment & potential provenance**:
  - **Jorgensen, Maxwell & Tirado-Rives (1996)**, *J. Am. Chem. Soc.* 118, 11225–11236 — OPLS-AA CH₄ parameters (verified against an open PMC tabulation): rigid tetrahedron `r_CH = 1.09 Å`, `σ_CC = 3.50 Å`, `ε_CC = 0.066 kcal/mol` (`33.2125 K`), `σ_HH = 2.50 Å`, `ε_HH = 0.030 kcal/mol` (`15.0966 K`), geometric combining rules (`σ_CH = 2.95804 Å`, `ε_CH = 22.3918 K`), `q_H = +0.060 e`, `q_C = -0.240 e`.
  - **Octupole sensitivity model (`OPLS-AA-oct`)**: retains OPLS-AA Lennard-Jones parameters and `r_CH = 1.09 Å`, replacing partial charges with `q_H = +0.143 e`, `q_C = -0.572 e` (the Murad–Gubbins 1978 partial-charge magnitude, giving octupole `Ω_xyz = (10/3√3) q_H r_CH³ = 0.356 e·Å³ ≈ 1.71×10⁻³⁴ esu·cm³`, vs `0.72×10⁻³⁴ esu·cm³` for `q_H = 0.060 e`). Note: this is a controlled sensitivity model, not a separately refitted literature force field.
  - **Ground-state rotational constant**: `B_0(CH₄) = 5.2412 cm⁻¹` (experimental); our rigid `r_CH = 1.09 Å`, `m_C = 12.0 u`, `m_H = 1.007825032 u` geometry gives `I = (8/3) m_H r_CH² = 3.193055 u·Å²` and `B = ħ²/(2I k_B) = 7.595656 K` (`5.279 cm⁻¹`, within 0.7% of `B_0`). Molecular mass `M = 16.031300 u`, `ħ²/(M k_B) = 3.025750 Å²·K`.
  - **Solid methane structure**: Phase I is orientationally disordered FCC (`Fm-3m`, `a ≈ 5.82–5.87 Å` above `20.4 K`), Phase II is partially ordered cubic `Fm-3c` (`Z = 32`, `a_II ≈ 11.64 Å ≈ 2 × 5.82 Å` below `20.4 K`; 24 ordered `24d` sites of `D_{2d}` symmetry + 8 nearly free `8a` sites of `m-3` symmetry; Press 1972 *J. Chem. Phys.* 56, 2597; Yamamoto, Kataoka & Okada 1977 *J. Chem. Phys.* 66, 2701), and experimental sublimation enthalpy is `Δ_sub H ≈ 9.7 kJ/mol` (`≈ 1167 K`, NIST WebBook).
  - **Rotational PIMC & Frenkel–Ladd**: Müser & Berne (1996) / Noya, Vega & McBride (2011, *J. Chem. Phys.* 134, 054117); Polson, Trizac, Pronk & Frenkel (2000, *J. Chem. Phys.* 112, 5339) fixed-center-of-mass finite-size free-energy formula.

No published study found in our searches through Dec 2026 combines a symmetry-agnostic global search over extended non-Gaussian translational+rotational path-integral distributions with converged quantum TI free-energy ranking for solid CH₄.

---

## 2. Method (`ch4_pimc.hpp`, `global_csp.cpp`, `free_energy.cpp`)

### 2.1 Potential Energy & Periodic Boundary Conditions
All energies are in Kelvin (`k_B = 1`), lengths in Å, pressure conversion `1 GPa = 72.429705 K/Å³`, electrostatic constant `e²/(4πε₀ k_B · 1 Å) = 167100.956 K·Å`. Whole-molecule center-of-mass (COM) spherical cutoff `r_c` (default `10.5 Å` in ranking, `8.5 Å` in global search screening) is summed over **all periodic lattice images** (exact triclinic bound `n_a = floor(r_c/h_a + 0.5 + 10⁻⁹)` for small cells; minimum image when orthorhombic and `r_c < 0.49 min(h_a, h_b, h_c)`), plus the analytical isotropic site–site Lennard-Jones tail energy `U_tail/N = 2πρ Σ_{α,β} n_α n_β 4ε_{αβ} (σ_{αβ}¹²/(9 r_c⁹) − σ_{αβ}⁶/(3 r_c³))` and tail pressure `P_tail = ρ² × tail_pref`. Because CH₄ is neutral with zero dipole and zero quadrupole, whole-molecule truncation avoids spurious monopole/dipole surface-charge errors (electrostatic tail decays as `r_c⁻⁴`). An unshifted cutoff leaves a small boundary-impulse pressure `P_step ≈ -(2π/3) ρ² r_c³ u(r_c) ≈ +0.02 GPa` at `r_c = 10.5 Å` (verified directly: the smooth virial pressure estimator gives `+0.017 to +0.025 GPa` at `P_ext = 0` and drops to `-0.006 GPa` by `r_c = 14.0 Å`). An exact Verlet neighbor list (`skin = 1.2 Å`, rebuilt whenever any bead drifts `> 0.42 Å`) matches brute-force summation to `≤ 2.9×10⁻¹¹ K`.

### 2.2 Exact Translational + Spherical-Top Rotational Path Integral
Each molecule `i = 1..N` is represented by `P` imaginary-time beads `(r_{i,k}, q_{i,k})`, with unit quaternions `q_{i,k} ∈ S³` (avoiding Euler-angle gimbal lock):
- **Translational propagator**: free-particle primitive kernel `exp[-(P T / (2 ħ²/(M k_B))) |r_{i,k+1} - r_{i,k}|²]`, evaluated with both the primitive and centroid-virial kinetic-energy estimators.
- **Exact SO(3) spherical-top propagator** (`τ = β/P`, `τ B = B/(P T)`):
  `ρ_0(ω; τB) = Σ_{J=0}^∞ (2J+1) [sin((J+1/2)ω)/sin(ω/2)] e^{-τB J(J+1)}` for `τB > 0.35`, and its exact Poisson-resummed (Camporesi/Schulman) form
  `ρ_0(ω; τB) = [e^{τB/4}/(2 sin(ω/2))] √(π/(τB)³) Σ_{n=-6}^6 (-1)^n (ω + 2πn) exp[-(ω + 2πn)²/(4τB)]` for `τB ≤ 0.35` (strictly positive, zero cancellation).
- **Exact nuclear-spin-symmetrized CH₄ option (`spin = 1`, `A:5, T:3, E:1 per 1D irrep; total 5:9:2 = 16`; `spin = 2`, pure `A`)**: applied on **exactly one closing link** (`k = P-1 → 0`), `ρ_spin(q_{P-1}, q_0) = (1/12) Σ_{g ∈ T} w(g) ρ_0(ω(q_{P-1}⁻¹ q_0 g))` with `w(E)=16, w(C_2)=w(C_3)=4` for equilibrium CH₄ (all strictly positive, zero sign problem, avoiding the non-idempotent `P_spin^P` bug).
- **Monte Carlo moves**: single-bead translations/rotations, whole-molecule centroid translations, whole-molecule local and Haar-uniform global SO(3) rotations, exact Brownian-bridge translational staging, rigid multi-bead rotational segment moves, isotropic NPT volume moves (holding internal bead vectors fixed so Jacobian is `V^N`, plus `d(ln V)` proposal giving `+(N+1) d(ln V)`), and triclinic cell-strain moves.

### 2.3 Symmetry-Agnostic Global Structure Search (`global_csp.cpp`)
Given only CH₄ molecular parameters, `(P_ext, T)`, `P`, and the pair potential (zero prototype seeding):
1. Generate 48 random general-triclinic cells across `Z ∈ {1, 2, 4, 8}` (`8, 12, 16, 12` per `Z`; angles `60°–120°`, `V/Z ∈ [38, 62] Å³`, only hard-core `r_CC > 2.9 Å` rejection, Haar-uniform random initial orientations). Notice the primitive cell of `Fm-3c` has `Z_prim = 8` (2 `8a` + 6 `24d`), so `Z ≤ 8` can represent `Fm-3m`, `P6_3/mmc`, `Im-3m`, `Pm-3m`, `Pa-3`, `Fmmm`, and `Fm-3c`.
2. Pre-relax steric clashes via path-integral mean force `⟨F_i⟩_PI`, anneal in NPT from `max(140 K, 2.5 T)` down to `T` with **full triclinic cell-strain moves**, global uniform SO(3) rotations, and ring-polymer sampling (plus periodic mean-force centroid steps).
3. Perform 16 evolutionary basin-hopping cell-shear/centroid-shake/reorientation mutations from the top 6 overall + top 2 `Z = 8` candidates (64 total candidates per search).
4. Sample time-averaged cell matrix `⟨H⟩`, continuously unwrapped fractional centroids `⟨s_i⟩`, screening energy `⟨U⟩ + P_ext ⟨V⟩`, translational spread `σ_tr`, and the reference-free `T_d`-invariant octupolar orientational localization parameter `L_i = (9/32) Σ_{αβγ} ⟨T_{αβγ}^{(i)}⟩² ∈ [0, 1]` (`L_i = 0` for isotropic plastic rotors, `1` for frozen tetrahedra).
5. Classify discovered cells automatically in `analyze_csp.py` using `spglib` and Steinhardt bond-orientational order parameters `(Q_4, Q_6, CN)`. A matched static-0 K baseline (`P = 1`, cooled to `0.5 K`) is run from the exact same random seed (`2026`).

### 2.4 Exact Quantum Path-Integral Free-Energy TI (`free_energy.cpp`)
Top discovered candidates and reference prototypes (`fm3m`, `fm3c`, `hcp`, `bcc`, `pa3`, `fcc_ferro`) are equilibrated in NPT-PIMC to obtain `⟨V⟩/N` at `P_ext = 0`, then ranked by Helmholtz free energy (`G = F` at `P_ext = 0`) using Hamiltonian replica-exchange TI along `U_λ = λ U_CH₄ + (1 − λ) U_ref` with power-law warped Gauss–Legendre quadrature `λ(u) = u³` (for `k_rot = 0`, clustering nodes smoothly near `λ = 0` to eliminate head-on H–H clash variance; `λ = u` when `k_rot > 0`):
- Translational reference: discrete-`P` exact 3D quantum Einstein crystal `F_HO^(1D)(T, k_E, M, P) = (T/2) Σ_{m=0}^{P-1} ln[(βħω_E/P)² + 4 sin²(πm/P)]`.
- Rotational reference: exact free quantum spherical-top rotor (`k_rot = 0`), cross-checked on `Fm-3c` against a smooth `T`-invariant octupolar tether `u_rot^T(q, q_0) = 1 − (9/32) T(q) : T(q_0) ∈ [0, 2]` applied to the 24 `24d` sites (with single-molecule `ΔF_rot_teth` computed independently via `N = 1`, GL-12 PIMC-TI).
- **Exact all-slice-CM-pinned correction**: pair moves `(i += dr, j -= dr)` pin `Σ_i r_{i,k} = N cm_0` for every imaginary-time slice `k = 0..P-1`, giving the exact finite-`(N, P)` identity:
  `F_phys(N, V, T; P)/N = 3((N-1)/N) F_HO^(1D)(k_E, P) + F_rot_ref + (1/N) TI_int + (3T/(2N)) ln(Λ²/N) − (T/N) ln(V/N)`.
  To compare polymorphs simulated at different supercell sizes `N` without the analytic Polson–Frenkel–Vega `−(3T/(2N)) ln N − (T/N) ln(V/N)` offset, we report **both** `F_phys/N` and the `O(ln N / N)`-free quantity `f_PFV(N) = F_phys(N)/N + (3T/(2N)) ln N + (T/N) ln(V/N)`.
- Error bars reported directly by `free_energy.cpp` are **naive** block standard errors `se = √(var/n)` across 16–20 consecutive MC blocks per `λ` node (NOT multiplied by `√τ_int`, and `ti_var` omits replica-exchange cross-`λ` correlation). Sokal integrated autocorrelation times `τ_int` are reported alongside each run (`max_tau = 2.1–5.5` at `P = 8..16`), so effective `1σ` uncertainties are roughly `1.5–2.3×` larger than the raw table `SE` column (and explain the `±4 K` scatter across `P = 8, 12, 16`). Note also that `move_cell_strain` in `global_csp.cpp` has a minor `O(e²)` normal-strain proposal asymmetry (used in screening only; Stage 3 TI uses a fixed cell).

---

## 3. Exact Limiting-Case & Code Verification (`test_limits.cpp`)

All 6 internal verification tests passed (`TOTAL FAILS = 0`):
1. **SO(3) propagator `J`-series vs Poisson-resummed** (`τB ∈ [0.15, 0.50]`, `ω ∈ [0, π]`): max `|Δ ln ρ| = 3.84×10⁻¹¹`, max rel `|Δ(−∂_{τB} ln ρ)| = 4.16×10⁻¹¹`.
2. **Free quantum spherical-top rotor (`T = 10 K, P = 8`, PIMC vs exact `J`-sum)**: distinguishable (`spin=0`) `13.03 ± 6.04` vs `13.0875 K` (`z = 0.01`); equilibrium CH₄ (`spin=1`, `A:5, T:3, E:1 per 1D irrep; total 5:9:2 = 16`) `7.96 ± 4.00` vs `5.8911 K` (`z = 0.52`); pure `A`-CH₄ (`spin=2`) `6.76 ± 5.88` vs `0.0705 K` (`z = 1.14`).
3. **Ideal 3D discrete-`P` quantum Einstein crystal (`T = 10 K, k_E = 150 K/Å², ħω = 21.30 K, P = 8`)**: `U = 19.93 ± 0.47`, `K_vir = 20.11 ± 0.04`, `K_prim = 20.75 ± 0.60`, `E_tot = 40.04 K` vs exact `40.2774 K` (`U = K = 20.1387 K`).
4. **Single-molecule `T_d` crystal field (`T = 15 K, k_rot = 40 K, P = 1`)**: PIMC-TI (GL-8) `32.413 ± 0.109 K` vs 200k-sample Haar SO(3) integration `32.4097 K` (`diff = +0.0030 K`).
5. **Coupled `N = 8` 3D harmonic crystal (`P = 4, T = 20 K`)**: fixed-slice-CM Frenkel–Ladd TI `−31.481 ± 0.444 K` vs exact normal-mode free energy `−32.1516 K` (`z = 1.51`). This test caught and eliminated a `2.15 K` error from omitting the `m ≥ 1` slice-CM modes in the naive `P = 1` Polson formula.
6. **Forces, cutoff, cell invariance, Verlet list, pressure virial**: central-FD force rel error `1.31×10⁻⁹`; `Z = 4` (image-sum) vs `Z = 256` (min-image) `|ΔE/N| = 3.50×10⁻¹¹ K`; Verlet list vs brute force (`N = 32, P = 2`) `|ΔU| = 1.46×10⁻¹¹ K`, `|Δu_mol| = |Δu_pair| = 0`; pressure virial vs central FD `−∂U/∂V`: `11.874967` vs `11.874973 K/Å³` (`diff = 6.46×10⁻⁶ K/Å³`, after fixing a periodic-wrap mismatch in `vir_cent`).

---

## 4. Results

### 4.1 Zero-Seeded Global CSP Discovery (`global_csp` + `analyze_csp.py`)

Each run generates 48 random triclinic cells (`Z = 1, 2, 4, 8`) + 16 mutations (64 total):

| Search | `q_H` (`e`) | `T` (K) | `P` | Top-30 Motifs `(FCC/HCP/BCC/other)` | Rank #1 (`Z`, motif, `SG(0.5 Å)`) | `U_#1` (K) | `V_#1` (`Å³`) | `⟨L⟩_#1` |
|---|---|---:|---:|---|---|---:|---:|---:|
| `csp_opls06_50K_st` | 0.060 | 0.5 (static) | 1 | `5 / 21 / 4 / 0` | `Z=4`, BCC (`C2/c`, `Q4=0.029, Q6=0.436`) | −1610.46 | 41.02 | 0.996 |
| `csp_opls06_50K_q` | 0.060 | 50 | 4 | `12 / 12 / 0 / 6` | `Z=4`, HCP (`Fddd`, `Q4=0.098, Q6=0.457`) | −1357.18 | 45.53 | 0.588 |
| `csp_opls06_30K_q` | 0.060 | 30 | 4 | `13 / 13 / 0 / 4` | `Z=2`, FCC (`P2_1/m`, `Q4=0.188, Q6=0.539`) | −1369.36 | 46.25 | 0.426 |
| `csp_oct143_30K_q` | 0.143 | 30 | 4 | `12 / 16 / 0 / 2` | `Z=4`, FCC (`C2/m`, `Q4=0.199, Q6=0.554`) | −1412.45 | 44.54 | 0.780 |
| `csp_oct143_10K_q` | 0.143 | 10 | 4 | `14 / 15 / 1 / 0` | `Z=2`, FCC (`Fmmm`/`I4/mmm`, `Q4=0.183, Q6=0.572`) | −1524.86 | 43.78 | 0.786 |

Key discovery contrast (same seed `2026`): the static 0 K search in `OPLS-AA` puts a dense ordered `BCC C2/c` phase at #1 (`−1610.46 K`, `V = 41.02 Å³`, 17% denser than experiment) and `HCP` in 21/30 top slots, leaving `FCC` down at #10 (`−1558.03 K`, +52 K worse). Turning on quantum ring polymers (`P = 4`) removes the spurious static BCC from the top 30 completely, surfaces FCC/HCP close-packed manifolds equally (`12/12` at 50 K, `13/13` at 30 K), and in `OPLS-AA-oct` discovers clean FCC (`Q4=0.183–0.199, Q6=0.554–0.572`) at #1 for both 30 K and 10 K (plus partially ordered bimodal FCC at #15 at 30 K with `L_min = 0.103, L_max = 0.728`).

### 4.2 Quantum Free-Energy Ranking — OPLS-AA (`q_H = 0.060 e`, `T = 50 K`, `P_ext = 0`, `r_c = 10.5 Å`)

From `summary.json` (quantum `P = 8`, distinguishable `spin = 0`, plus `spin = 1` nuclear-spin-symmetrized check; `f_PFV` removes the analytic `O(ln N / N)` Polson offset):

| Candidate | `N` | `V/N` (`Å³`) | `a_fcc` (`Å`) | `⟨L⟩` | `σ_tr` (`Å`) | `rot_spr` (rad) | `F_phys/N` (K) | `f_PFV` (K) | SE (K) | `Δf_PFV` vs `fm3m` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `fm3c` (melts plastic) | 32 | 48.86 | 5.803 | 0.205 | 0.115 | 0.347 | −1335.65 | −1321.45 | 1.84 | −0.42 ± 2.56 K |
| `fm3m` (plastic Phase I) | 32 | 48.63 | 5.794 | 0.293 | 0.117 | 0.350 | −1335.22 | −1321.03 | 1.78 | 0.00 |
| `hcp` (plastic HCP) | 48 | 48.72 | 5.798 | 0.272 | 0.115 | 0.353 | −1326.15 | −1316.05 | 1.61 | +4.98 ± 2.40 K |
| `bcc` (plastic BCC) | 54 | 49.12 | 5.814 | 0.256 | 0.117 | 0.354 | −1315.76 | −1306.62 | 1.62 | +14.41 ± 2.41 K |
| `csp_q_r5` (FCC `C2/m`) | 36 | 49.24 | 5.818 | 0.279 | 0.115 | 0.347 | −1312.35 | −1299.47 | 1.66 | +21.56 ± 2.43 K |
| `csp_st_r0` (static #1 `C2/c`) | 72 | 47.44 | 5.747 | 0.418 | 0.117 | 0.352 | −1302.01 | −1294.87 | 1.49 | +26.16 ± 2.32 K |
| `csp_q_r0` (quant `U` #1 HCP) | 48 | 47.76 | 5.759 | 0.436 | 0.117 | 0.354 | −1299.00 | −1288.92 | 1.97 | +32.11 ± 2.66 K |

- **Crucial honesty check on `fm3m` vs `hcp` (larger `N`) and effective `τ_int`-adjusted significance**: at `P = 4, T = 50 K`, `fm3m (N=108)` gives `f_PFV = −1326.31 ± 0.96 K` vs `hcp (N=96)` `−1325.36 ± 0.97 K` (`Δf_PFV = +0.95 ± 1.36 K`); at `P = 1, T = 50 K`, `fm3m (N=108)` gives `−1413.52 ± 0.90 K` vs `hcp (N=96)` `−1412.97 ± 0.83 K` (`Δf_PFV = +0.55 ± 1.22 K`). Thus in verbatim `OPLS-AA` at 50 K, **plastic FCC (`Fm-3m`) and plastic HCP are degenerate within ~1 K**, whereas **every non-close-packed and ordered CSP competitor (`bcc`, `csp_st_r0` static-#1 `C2/c`, `csp_q_r0` `U`-#1 HCP, strained `csp_q_r5`) is decisively ruled out by `+14` to `+32 K` (naive `6σ–12σ`, `τ_int`-adjusted `~3.5σ–7σ`)**!
- **Exact nuclear-spin-symmetrized CH₄ (`spin = 1`, `A:5, T:3, E:1 per 1D irrep; total 5:9:2 = 16`, `P = 8, T = 50 K`)**: `fm3m` (`N=32`) gives `f_PFV = −1335.17 ± 1.85 K` vs `hcp` (`N=48`) `−1331.48 ± 1.48 K` (`Δf_PFV = +3.69 ± 2.37 K`), shifting the two free energies down by `−14.14 K` and `−15.43 K` respectively, consistent with the exact high-`T` nuclear-spin entropy `−T ln(4/3) = −14.38 K`!
- **Classical (`P = 1`, `T = 50 K`) comparison**: all four FCC starts (`fm3c`, `fm3m`, `fcc_ferro`, `pa3`) melt into plastic FCC (`⟨L⟩ = 0.185–0.238`, `f_PFV = −1420.68` to `−1415.19 K`, `V/N = 45.87–46.21 Å³`, `a_fcc = 5.683–5.697 Å`), beating `bcc` (`+8.45 ± 1.21 K`), static #1 `csp_st_r0` (`+11.86 ± 1.25 K`), static #2 `csp_st_r1` (`+10.67 ± 1.27 K`), and quantum-`U` #1 `csp_q_r0` (`+19.20 ± 1.41 K`). Quantum motion at 50 K expands the lattice by `+2.7 Å³` (`+5.9%` volume, `a_fcc: 5.683 → 5.794 Å`, right at experiment `5.82 Å`) and raises `f_PFV` by `+96 K` (zero-point energy).

### 4.3 Octupole Sensitivity Model — `OPLS-AA-oct` (`q_H = 0.143 e`, `T = 10 K` & `30 K`)

| `T` (K) | `P` | Candidate | `N` | `V/N` (`Å³`) | `a_fcc` (`Å`) | `⟨L⟩` (`L_24d / L_8a`) | `σ_tr` (`Å`) | `f_PFV` (K) | SE (K) |
|---:|---:|---|---:|---:|---:|---|---:|---:|---:|
| 10 | 1 | `fm3c` | 32 | 43.00 | 5.561 | 0.913 (0.928 / 0.868) | 0.000 | −1447.45 | 0.73 |
| 10 | 1 | `fm3m` | 32 | 42.96 | 5.560 | 0.904 | 0.000 | −1436.28 | 1.04 |
| 10 | 1 | `pa3` | 32 | 42.94 | 5.559 | 0.916 | 0.000 | −1434.40 | 1.21 |
| 10 | 1 | `hcp` | 48 | 43.21 | 5.570 | 0.882 | 0.000 | −1432.36 | 0.85 |
| 10 | 8 | `csp_oct143_10K_q` #1 (`Fmmm`) | 54 | 44.99 | 5.646 | 0.664 | 0.159 | **−1231.13** | 1.40 |
| 10 | 8 | `fm3c` (`k_rot = 0`) | 32 | 45.30 | 5.659 | 0.599 (0.658 / 0.421) | 0.160 | −1224.67 | 1.36 |
| 10 | 8 | `fm3c` (`k_rot = 60 K`, 24/32 teth) | 32 | 45.38 | 5.662 | 0.588 (0.646 / 0.412) | 0.161 | −1221.93 | 1.28 |
| 10 | 8 | `fm3m` (ordered FCC start) | 32 | 45.62 | 5.672 | 0.522 | 0.170 | −1207.29 | 1.10 |
| 10 | 8 | `hcp` | 48 | 45.84 | 5.681 | 0.542 | 0.167 | −1204.85 | 1.22 |
| 30 | 8 | `fm3m` | 32 | 47.37 | 5.744 | 0.476 | 0.140 | **−1238.83** | 1.69 |
| 30 | 8 | `fm3c` | 32 | 47.21 | 5.737 | 0.472 (0.524 / 0.315) | 0.141 | −1236.82 | 1.80 |
| 30 | 8 | `hcp` | 48 | 47.36 | 5.743 | 0.476 | 0.138 | −1231.31 | 1.58 |

- **Exact `k_rot = 0` vs `k_rot = 60 K` cross-check (`fm3c, 10 K, P = 8`)**: `−1224.67 ± 1.36` vs `−1221.93 ± 1.28 K` (`diff = +2.74 ± 1.87 K`, `1.47σ`) — verifies the `T`-invariant octupolar tether reference and replica-exchange TI consistency!
- **Phase II → I ordering & FCC vs HCP separation (`τ_int`-adjusted significance noted)**: With the physical-magnitude octupole charge `q_H = 0.143 e`, FCC sits below HCP at both 30 K (`+7.52 ± 2.31 K`, naive `3.25σ`, `τ_int`-adjusted `~2σ`) and 10 K (`fm3c` beats `hcp` by `+19.82 ± 1.83 K`, naive `10.8σ`, `τ_int`-adjusted `~5σ`). At 10 K, quantum motion expands `a_fcc` by `+0.098 Å` (`+5.3%` volume), drives `σ_tr = 0.160 Å` and `rot_spread = 0.456 rad` (`26°`), and drops `L_8a` from `0.868` (classical) to `0.421` (quantum) while `L_24d` stays `0.658`. Note honestly that our zero-seeded 10 K CSP run also discovered a tetragonally distorted `Fmmm`/`I4/mmm` ordered FCC polymorph (`csp_rank0_id49_Z2`) that sits `−6.46 ± 1.95 K` below `fm3c` (naive `3.3σ`, `τ_int`-adjusted `~1.5–2σ`), reflecting the known over-ordering tendency when `q_H = 0.143 e` is combined with unadjusted OPLS-AA `σ_H = 2.50 Å`.

### 4.4 Non-Gaussian Orientational Delocalization & Harmonic/SSCHA Failure

From `dist_analysis.txt` (`c = (9/32) T(q) : T(q_ref) ∈ [−1, 1]`; exact Haar-uniform on SO(3): `⟨c⟩ = 0.0011`, `P(c < 0) = 0.4996`):

| State / Sublattice | `⟨c⟩` | `P(c < 0)` | `KL ‖ Haar` | `KL ‖ Gauss(σ*)` (`σ*`) | `KL ‖ Gauss(σ ≤ 0.5)` |
|---|---:|---:|---:|---:|---:|
| `50 K, P=8, fm3c` (melted plastic, all) | −0.001 | 0.496 | **0.0040** | 0.0036 (1.50) | 0.1677 |
| `50 K, P=8, fm3m` (plastic Phase I) | +0.049 | 0.451 | **0.0131** | 0.0044 (0.72) | 0.1008 |
| `50 K, P=8, csp_st_r0` (ordered `C2/c`) | +0.442 | 0.155 | 0.7403 | 0.1015 (0.35) | 0.1015 |
| `30 K, qH=0.143, P=8, fm3c` — `24d` | +0.638 | 0.013 | 1.5237 | 0.0314 (0.30) | 0.0314 |
| `30 K, qH=0.143, P=8, fm3c` — `8a` | −0.050 | 0.545 | **0.0420** | 0.0396 (1.20) | 0.2721 |
| `10 K, qH=0.143, P=8, fm3c` — `24d` | +0.766 | 0.000 | 2.3224 | 0.0130 (0.20) | 0.0130 |
| `10 K, qH=0.143, P=8, fm3c` — `8a` | +0.274 | 0.224 | 0.2957 | 0.0395 (0.50) | 0.0395 |
| `10 K, qH=0.143, P=8, csp_r0` (`Fmmm`) | +0.686 | 0.006 | 1.7822 | 0.0021 (0.25) | 0.0021 |

Local 3×3 rotational Hessians (`harmonic_check.py`) confirm why Gaussian trial distributions (harmonic/SSCHA) fail on these phases: in plastic `Fm-3m` (random orientations), **18–28 out of 48** rotational eigenvalues are **negative**; even in ordered `Fm-3c` at `a = 5.82 Å`, the `8a` sublattice has negative rotational curvature (`−20.5 K/rad²` for `q_H = 0.060 e`; `−545.3, −315.0 K/rad²` for `q_H = 0.143 e`), whereas the `24d` sublattice is strictly positive (librons `60–168 K`).

---

## 5. Convergence Tables (`OPLS-AA, q_H = 0.060 e, T = 50 K, fm3m` unless noted)

- **Trotter number `P`** (`N = 32, r_c = 10.5 Å, n_lam = 10`):
  - `P = 1`: `V/N = 45.92 Å³`, `σ_tr = 0.000 Å`, `f_PFV = −1416.63 ± 1.88 K`
  - `P = 2`: `V/N = 47.53 Å³`, `σ_tr = 0.093 Å`, `f_PFV = −1360.59 ± 1.68 K`
  - `P = 4`: `V/N = 48.43 Å³`, `σ_tr = 0.109 Å`, `f_PFV = −1329.83 ± 1.79 K`
  - `P = 8` (relied-on): `V/N = 48.63 Å³`, `σ_tr = 0.117 Å`, `rot_spr = 0.350 rad`, `f_PFV = −1321.03 ± 1.78 K`
  - `P = 12` (short `ti_eq=80` → longer `ti_eq=350`): `V/N = 48.49 → 48.82 Å³`, `rot_spr = 0.319 → 0.330 rad`, `f_PFV = −1332.22 → −1315.96 ± 1.56 K`
  - `P = 16` (short `ti_eq=80` → longer `ti_eq=350`): `V/N = 48.48 → 48.80 Å³`, `rot_spr = 0.276 → 0.326 rad`, `f_PFV = −1341.09 → −1325.35 ± 1.70 K`
  - *Note*: `V/N` (`48.63–48.82 Å³`) and `σ_tr` (`0.116–0.117 Å`) are converged from `P = 8 → 16`, while `f_PFV` across `P = 8, 12(eq), 16(eq)` fluctuates around `−1320.8 ± 3.8 K` (slow internal rotational Rouse relaxation at `P ≥ 12` without rotational normal-mode/staging moves is noted honestly as a limitation).
- **Supercell size `N`** (`T = 50 K`, one larger size beyond relied-on `N = 32`):
  - `P = 1`: `N = 32`: `f_PFV = −1418.78 ± 1.72 K` (`V/N = 46.31`); `N = 108`: `−1413.52 ± 0.90 K` (`46.17`); `N = 256`: `−1413.34 ± 0.61 K` (`46.13`) — flat to `0.18 K` from `N = 108 → 256`!
  - `P = 4`: `N = 32`: `−1330.36 ± 1.72 K` (`48.45`); `N = 108`: `−1326.31 ± 0.96 K` (`48.67`). For `hcp`: `N = 48`: `−1326.62 ± 1.41 K` (`48.56`); `N = 96`: `−1325.36 ± 0.97 K` (`48.78`).
- **Cutoff `r_c`**:
  - `P = 1, N = 108`: `8.5 Å`: `−1411.70 ± 0.80`; `10.5 Å`: `−1411.91 ± 0.98`; `12.0 Å`: `−1412.31 ± 1.09`; `14.0 Å`: `−1415.70 ± 0.90 K` (`P_inst` drops from `+0.025` to `−0.006 GPa`).
  - `P = 4, N = 32`: `8.5 Å`: `−1329.13 ± 2.35`; `10.5 Å`: `−1330.36 ± 1.72`; `12.0 Å`: `−1336.09 ± 1.96 K`.
- **TI quadrature nodes `n_lam`** (`P = 4, N = 32, λ = u³`): `n_lam = 6`: `−1331.72 ± 2.07 K`; `10`: `−1330.36 ± 1.72 K`; `16`: `−1329.15 ± 1.44 K` (all agree within `1σ`).
- **Einstein spring constant `k_E` invariance** (`P = 4, N = 32`): `k_E = 400`: `−1328.05 ± 2.31 K` (`F_ref = −223.44`); `700`: `−1330.36 ± 1.72 K` (`−179.38`); `1200`: `−1325.64 ± 1.63 K` (`−135.52`) — `88 K` shift in `F_ref` cancels `TI_int` to within `~1.5σ`.

---

## 6. Scope, Limitations & Reproduction

**Limitations**:
1. Rigid-body 5-site empirical pair potentials (`OPLS-AA` and `OPLS-AA-oct`); no intramolecular C–H flexibility, many-body polarization/dispersion, or DFT/MLIP accuracy.
2. In verbatim `OPLS-AA`, plastic `Fm-3m` and plastic `HCP` differ by only `0.95 ± 1.36 K` at 50 K (`N = 108/96, P = 4`), whereas `Fm-3m/Fm-3c` beats `HCP` decisively in `OPLS-AA-oct`. Moreover, `OPLS-AA-oct` stabilizes a tetragonally distorted `Fmmm` polymorph below `Fm-3c` at 10 K.
3. Unshifted whole-molecule cutoff `r_c = 10.5 Å` leaves a `~0.02 GPa` step-impulse offset and `~3–6 K` shift vs `12–14 Å`; a smooth switching taper or Ewald/multipole sum is preferable for precision high-pressure work.
4. No rotational Rouse/normal-mode staging move for `P ≥ 12`, leaving a residual `~±4 K` sampling scatter across `P = 8, 12, 16` at `T = 50 K`; also `global_csp` screens with `⟨U⟩ + P_ext ⟨V⟩` rather than direct free-energy ranking inside the evolutionary loop, and `spin = 1` treats thermally equilibrated spins (not quenched 5:9:2 normal CH₄).

**Exact Reproduction Command** (single CPU core, `< 100 MB` RAM):
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
g++ -O3 -march=native -std=c++17 submission/PC-004108/test_limits.cpp -o .tmp/test_limits && ./.tmp/test_limits
g++ -O3 -march=native -std=c++17 submission/PC-004108/global_csp.cpp  -o .tmp/global_csp
g++ -O3 -march=native -std=c++17 submission/PC-004108/free_energy.cpp -o .tmp/free_energy
./.tmp/global_csp work/PC-004108/csp_opls06_50K_q.json 0.060 50.0 0.0 4 48 2026 quantum
python3 submission/PC-004108/analyze_csp.py submission/PC-004108/csp_*.json
python3 submission/PC-004108/analyze_dist.py submission/PC-004108/hist_*.dat
python3 submission/PC-004108/harmonic_check.py
bash submission/PC-004108/run_quantum_suite.sh  # full 57-run PIMC-TI campaign (~50 min on 1 core)
```
