# PC-003789 revision report

## Result and scope

Both review points were correct. The revised claim is a partial result on a periodic three-torus with one canonical scalar. The solver accepts a prescribed conformal metric, transverse-traceless (TT) curvature and independent field and normal-momentum profiles. Section 3 proposes local branch selection by continuation from a specified regular expanding solution.

1. The original step-0.02 continuation sampled a maximum of 0.154683762861 at N = 128. At that point the coupled Schur eigenvalue was −0.115759. Using the sign change to bracket a root and Newton-correcting the constraints at trial mean conformal factors gives **λ_c ≈ 0.15468827, ψ_max ≈ 0.881574 and lowest fixed-W eigenvalue ≈ +51.4035**. A zero of the branch slope and a negative second derivative support the fold interpretation in this discretization. The change in the refined parameter from N = 32 to N = 128 is about 8.9×10⁻¹⁰. The sampling gap at N = 128 changes from 4.51×10⁻⁶ to 1.33×10⁻⁸ as the step decreases from 0.02 to 0.0025. A separate adaptive boundary-value calculation gives 0.154688270416, within 6.2×10⁻¹¹ of the N = 128 result. The N = 128 interpolants have maximum Hamiltonian and momentum residuals of 2.03×10⁻⁸ and 1.23×10⁻⁸ halfway between the grid points. These comparisons do not provide rigorous continuum error bars.

2. Section 4, Level 2, divides the flat CMC Hamiltonian by ψ and integrates by parts. Equation (6) is (2/3) K₀² ∫ψ⁴ = 16π ∫ψ⁴ρ₀ + 8π ∫|∇φ|² + ∫ψ⁻⁸|Ā|² + 8 ∫|∇ψ|²/ψ², with ρ₀ = Π²/2 + V(φ) and Ā the total conformal shear. The necessary bound is K₀² ≥ 24π min V(φ). At N = 96 the normalized left and right sides in Example 1B-ex1 are 4.154506805525955 and 4.154506805526075. The symbolic difference before integration is a pure divergence.

The matched pair at λ = 0.152 uses identical free data. Its Schur eigenvalues are +2.91676 and −2.77483, while both fixed-W eigenvalues are positive. The statement of the branch criterion now distinguishes a real, isolated local crossing from a general rule for selecting solutions. The flat CMC convex-hull test applies only to the momentum condition. When ψ, K and the TT data can vary together, the large-shear construction uses a particular TT family. The mean-equation expansion in Section 4 now separates the large-amplitude limit from the additional small-modulation approximation.

## Supporting computations

I checked the saved 1D fields by direct Fourier differentiation and compared the analytic derivatives with centered differences. Section 4.1 now distinguishes the singular initial linear solve in Example 1B-ex3, where a minimum-norm first step is used, from the later Newton steps. In Example 3D-C the mean-zero momentum solve reached a roundoff floor near the old target. The driver now checks its achieved maximum against 5×10⁻¹² and the separate mean against 10⁻¹², and reports the physical residuals independently. In the non-flat Test 3D-B at N = 25, the reconstructed Hamiltonian and momentum maxima are 7.90×10⁻¹⁴ and 8.70×10⁻⁵ with fixed ψ, and 1.61×10⁻⁵ and 2.69×10⁻⁵ with fixed K.

## Reproduction

In the revised folder, with Python 3, NumPy, SciPy and SymPy installed, run

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 verify_symbolic.py
python3 run_1d_analysis.py
python3 verify_fold_bvp.py
python3 verify_revision.py
python3 run_3d_experiments.py
```

The first three scripts write the symbolic, 1D and independent boundary-value JSON files. The fourth tests the saved fields by FFT differentiation, mode equations, fold bracket, analytic derivatives, branch pairing and flat CMC balance. The last regenerates the 3D examples. The optional `python3 plot_fold.py` uses Matplotlib and the 1D results for Figure 1. The supplied `python3 check.py submission` is a format check only.

## Sources consulted

I used the posted problem, issue, review and original files. The papers below provide the comparison with the platform record and the geometric and numerical background.

- [Aurrekoetxea, Clough and Lim, review §2.4](https://arxiv.org/html/2409.01939v2) and [CTTK](https://arxiv.org/pdf/2207.03125) on periodic compatibility and the fixed-ψ method.
- [Garfinkle and Mead](https://arxiv.org/pdf/2006.16360) on the momentum kernel and the rescaled scalar velocity, and [Joana](https://arxiv.org/html/2406.00811v1) on the non-flat example with homogeneous scalar field.
- [GRTresna, version 2](https://arxiv.org/html/2501.13046v2) and [Csukás](https://arxiv.org/abs/2607.21308) for the prior solver and fluid constructions.
- [Baumgarte, Clough and Giblin](https://arxiv.org/html/2509.26470v2) for the independent spherical comparison in Section 3.2.
- [García et al.](https://arxiv.org/abs/gr-qc/0309008) for the three-dimensional Cotton criterion.

## What remains open

The evidence for the periodic fold is numerical in the x-dependent sector. It leaves global branch selection and uniqueness open. The 3D examples test specific input data and resolutions. The construction does not give general solvability for fixed geometry or a minimum shear or curvature cost. Other matter, other boundaries and evolution lie outside this calculation.
