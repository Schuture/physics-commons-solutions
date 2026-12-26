# PC-001237 revision report

## Result

This partial result tests the proposed bulk permittivities at $0<k<k_{\rm crit}=\gamma/v^{\rm Tr}$ and fixed positive relaxation rate. The kinetic calculation for a parabolic gas gives quadratic spatial corrections at fixed nonzero frequency. The proposed factors have a linear term. The difference persists off shell. At $\omega=0.05v_Fk$, reducing $k/k_{\rm crit}$ from 0.01 to 0.0001 takes the normalized longitudinal correction from 0.0350 to 0.000350 in the number-conserving gas with momentum relaxation. It stays at 0.999655 in the proposed model.

In the static limit the proposed longitudinal law gives $k^2\Delta\varepsilon^{\rm L}\to0$. Nonzero proper compressibility requires a nonzero limit. The proposed transverse pole weight $R$ is linear in wave number. Bounded static inverse permeability requires $R/k^2$ to stay bounded.

The loss threshold was already known. Negative transverse conduction loss and excess pole weight occur only above it. With the core permittivity set to one, the bulk Maxwell modes decay below the cutoff and are neutral at equality. Above it the extrapolated equation has two growing roots per transverse polarization. In the specular Au example, 38.51% and 92.58% of the static TE impedance integral at parallel wave numbers of 2 and 20 million inverse metres come from above the cutoff. These fractions quantify the use of the extrapolation. They do not measure force errors.

## Reproduction

In the revised folder, with Python 3.10.19 and the versions in `requirements.txt` (mpmath 1.3.0, NumPy 2.2.6 and SymPy 1.14.0), run

```bash
python3 domain_certificate.py
python3 verify_nonlocal.py --check
```

A shorter read-only command, `python3 verify_nonlocal.py --check-domain`, runs the domain checks using mpmath and prints the main comparisons. The certificate script checks the algebra and series independently of the numerical output. The full numerical check recomputes all sections using one CPU and compares them with `verification_data.json`. Run `python3 verify_nonlocal.py` to regenerate the JSON.

| Review evidence | Solution sections | Numerical data |
|---|---|---|
| Fixed frequency, off-shell path and static limits inside the cutoff | 1.3–1.4, 2.1–2.2, 3.4 | `inside_domain`, `lindhard`, `qed_3p1` |
| Positive-frequency loss, spectral weights and roots on both sides | 3.1–3.3 | `km_obstructions` |
| Impedance split and formal Cu half-space calculation | 3.5–3.6 | `specular_domain`, `km_obstructions`, `dhital_2026` |

Section 5 of `solution.md` describes numerical precision and convergence. The checks include direct discretization of the collision equation, substitution of roots into the rational dispersion equation, and quadrature of the impedance on each side of the cutoff. The 40- and 60-digit runs agreed on the physical values reported in the tables. To repeat the precision check, use a separate copy of the numerical script, change `mp.mp.dps = 40` to `mp.mp.dps = 60` and regenerate the data. Compare the physical quantities, since roundoff residuals vary with precision. The supplied checker returned `format ok`. It checks only the submission structure.

## Sources and tools

I consulted the problem statement, posted issue, review and original files. The key prior-art passages are [Mostepanenko and Klimchitskaya after Eq. (9)](https://arxiv.org/pdf/2506.14955#page=7) and [Henkel after Eq. (35)](https://arxiv.org/pdf/2411.12538#page=12). The original [KM calculation, Eqs. (2), (5), (7), (8), (17)–(21) and (28)](https://arxiv.org/pdf/2112.07283) supplies the impedance conventions and model. [Section IV, p. 8](https://arxiv.org/pdf/2112.07283#page=8) specifies the Au parameters and the formulas used to calculate the pressure. [Wang](https://arxiv.org/abs/2502.10656) provides the earlier semi-infinite lattice comparison. [Shastry and Arciniaga, Appendices D and E.1](https://arxiv.org/pdf/2111.04891#page=34) give the compressibility sum rule and distinguish the response to the total potential from the response to an external potential. [Henkel, Appendix A](https://arxiv.org/pdf/2411.12538#page=13) relates spatial dispersion to magnetism.

The bulk Dirac and sheet benchmarks use [Bordag et al.](https://arxiv.org/abs/2107.10369), [Koshino and Hizbullah](https://arxiv.org/abs/1510.02191), [KM on graphene](https://arxiv.org/abs/2305.16762), [Fialkovsky et al.](https://arxiv.org/abs/1102.1757) and [Koshino, Arimura and Ando](https://arxiv.org/abs/0903.1690). The Cu geometry, material parameters and local comparison follow [Dhital et al. (2025)](https://arxiv.org/abs/2508.10534) and [Dhital et al. (2026)](https://arxiv.org/abs/2611.25856). The reference list in the solution gives journal details.

Paper checks used web and arXiv searches and PDF text extraction. I used Python with mpmath, NumPy and SymPy for the computations. Independent checks used SciPy quadrature, real polynomials in $s=-i\omega$, and direct integration in $k_z/K$. I used Ruff for source checks, Mistune for Markdown parsing and [KaTeX](https://cdn.jsdelivr.net/npm/katex@0.16.22/dist/katex.min.js) for the mathematical expressions.

## Remaining questions

The calculation does not identify a material-specific microscopic law for general interfaces, a unique high-wave-number completion, or a resolution of the reported Casimir and Cu dipole discrepancies. Its instability result assumes a unit core. The illustrative Lorentz oscillator changes the onset. The static arguments assume ordinary thermodynamic limits, so they place no general bound on the accuracy of an empirical fit over a finite window.
