# PC-012441: The f₀(500) scattering pole in the three-flavor chiral limit of one-loop SU(3) IAM

**Claim status:** partial result (within one-loop coupled-channel SU(3) Inverse Amplitude Method unitarized ChPT; whether full nonperturbative three-flavor QCD produces a finite-mass σ or a massless dilaton remains open).

## Summary of result

In one-loop SU(3) ChPT unitarized by the coupled-channel Inverse Amplitude Method (IAM) for the (ππ, KK̄, ηη) I = J = 0 system, the broad σ-related poles retain finite limiting complex energies E = √s_p = m − iΓ/2 on trajectories A and B from physical meson masses to zero ([solution.md](solution.md), §§1, 4.3).

* **Sheet adjacency in the chiral limit:** With all three pseudoscalar thresholds merged at s = 0, the sheet adjacent to the physical amplitude above threshold is **sheet V** (label `111`, crossing all three cuts), not sheet II. At F0 = 80 MeV, the SU(3)-singlet pole on sheet V lies at √s = (306.6–312.1) − i(126.9–184.9) MeV across ten published low-energy-constant (LEC) sets:
  * **Sheet V (crossing all three cuts; adjacent to the physical amplitude above the merged threshold):** for the GNP02 fit at F0 = 80 MeV, the pure SU(3)-singlet pole (reached from the associated shadow pole) is at **312.02 − 144.72i MeV**, and the scalar octet is at **421.51 − 324.90i MeV**.
  * **Label II (crossing the ππ cut only):** the GNP02 pole at **415.00 − 217.99i MeV** (415.0 − 218.0i MeV) is the pole continued across the ππ cut only. It tracks the physical-mass σ with its original cut label and is not adjacent to the physical amplitude once all thresholds coincide.
* **Exact zero mass vs. positive-mass approach:** The local exclusion of poles at or near s = 0 holds **only for the exactly massless amplitude** (m_u = m_d = m_s = 0) at fixed finite F0 > 0, fixed scale μ, and finite real L1^r, L2^r, L3, across all eight prescribed channel-sign continuations (with T → 0 at the s = 0 branch point; for massless GNP02 at F0 = 80 MeV, integer interval arithmetic certifies no pole in 0 < |E| ≤ 206.9 MeV on any of the eight labels, and |E| < 279.4 MeV for the massless V singlet alone; [solution.md](solution.md) §3.2, [CERTIFICATE.md](CERTIFICATE.md) §§1–2). It does **not** hold uniformly along the positive-mass approach: for example, at small positive equal meson masses M_π = M_K = M_η = M0 with fixed f_π = F0, the plain IAM generates distinct unphysical real subthreshold poles near the leading singlet Adler zero with E/M0 → √2/3 ≈ 0.4714 on all eight continuation labels (for GNP02 at F0 = 80 MeV, 9.715570–9.715628 MeV at M0 = 20 MeV and ≈ 2.363051 MeV at M0 = 5 MeV, with sheet V singlet residues dropping from 1.41×10⁻⁴ to 3.77×10⁻⁹ MeV², compared with 7.52×10⁴ and 7.56×10⁴ MeV² for the broad singlet; [solution.md](solution.md) §3.3).
* **Prior work and specific addition:** Finite chiral-limit singlet and octet scales were already obtained by Oller and Oset (1999) in coupled-channel N/D (quoted in Oller 2020 as roughly 400 − 250i and 500 − 350i MeV) and in one-loop IAM trajectories by Peláez, Rabán, and Ruiz de Elvira (2026). The addition here is the closed-form massless one-loop IAM partial-wave reduction and pole equations, the scan over ten LEC sets, and the integer-interval certified pole counts (0, 1, 2, 1, 2, 1, 0, 1) across continuation labels I–VIII in 1 ≤ Re E ≤ 1200, −700 ≤ Im E ≤ −1 MeV (excluding the real axis) for the massless GNP02 benchmark at F0 = 80 MeV.

## Main files

* [solution.md](solution.md) — full technical derivation, pole tables, trajectory checks, prior-work comparison, and limitations.
* [CERTIFICATE.md](CERTIFICATE.md) — integer-interval verification of massless pole counts across ([0, 1200] × [−700, 0]) \ {0} MeV (including zero-free real- and imaginary-axis strips, the 206.9 MeV all-eight-label disk, the 279.4 MeV V-singlet radius, and all ten LEC sets of §4.2), the algebraic uniqueness proof of sheet V physical-rim adjacency at M0 = 0, unique simple pole certification (via dual-number interval derivatives) in all 16 finite-mass Adler brackets, and the equal-mass convergence argument.
* [result.json](result.json) — machine-readable summary of the claim, scope, finite-mass checks, and sources.
* [reproduce.sh](reproduce.sh) — end-to-end single-thread reproduction script for all tables, certificates, figures, and consistency checks.
* [review_checks.py](review_checks.py), [adler_certificate.py](adler_certificate.py), [massless_certificate.py](massless_certificate.py) — fast checks for the prior-work comparison, M0 = 0 physical-rim adjacency, finite-mass Adler poles, and massless winding counts.
* [su3_chpt_iam.py](su3_chpt_iam.py), [chiral_limit_exact.py](chiral_limit_exact.py), [analyze_chiral_poles.py](analyze_chiral_poles.py), [trajectories_and_paths.py](trajectories_and_paths.py), [pole_residues.py](pole_residues.py), [rigor_checks_and_plots.py](rigor_checks_and_plots.py), [nnlo_su2_check.py](nnlo_su2_check.py), [dchpt_comparison.py](dchpt_comparison.py) — core amplitude, trajectory, auxiliary check, and plotting scripts.
* [verify_submission.py](verify_submission.py) — cross-checks all generated JSON tables, certificates, figures, and text files.

## Reproduction

Run the fast verification and interval checks (no third-party dependencies for the two certificate scripts):

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 review_checks.py
python3 adler_certificate.py
python3 massless_certificate.py
```

Or rebuild all tables, figures, and consistency checks from scratch:

```bash
bash reproduce.sh
```
