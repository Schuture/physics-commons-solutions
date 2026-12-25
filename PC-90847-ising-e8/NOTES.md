# Structure of the proof

Every item is proved in `Solution.lean`; the names in brackets are its sections.

The proof does not use integrability, factorized scattering or the form factor bootstrap. It is a computer assisted proof: a ring of
finite circumference `L` (`L m₁ = 29.3`) is diagonalized rigorously in the scaling limit, and the finite size corrections are controlled
by correlation inequalities and reflections of tori.

1. **Exact solution of the critical ring at zero field** (`E11Defs, E11Alg, E11Fs, E11Wick, E11Pair, E11Schur, E11Cas, E11Fock`).
   Majorana operators, the two vacua, the Fock basis of all `2^L` eigenvectors of the transfer matrix of a ring of `L` sites, momenta,
   Casimir energies, Wick theorem between the two vacua, limits of the matrix elements of the spin (a product formula for a Pfaffian).
2. **Critical two-point function** (`E9Defs, E9Wick, E9Cauchy, E9Perron, E9Strip, E9Ghs, E10Crit`): upper and lower bounds with the
   exponent 1/4 from explicit determinants on 45 degree strips, GHS/Lebowitz inequalities (four copies), reflection inequality.
3. **Tori, rings, plane** (`E10Defs, E10Torus, E10Rem, E10Gap, E10Form, E10Chain, E10Plane, E8Fkg, E8Vol, E12Tor, E12Con`): transfer
   matrices, the identity `tr T_V^M = tr T_M^V`, doubling of rings, the row sums of the infinite cylinders converge to `rowSum`.
4. **Perturbation theory of the ring in the field `H = 2 π g/(L² μ_L)`, `g = 7`** (`E12Defs, E12Zm, E12Abs, E12Abt, E12Lim, E12Enr, E12Spec,
   E12Thin, E13Base, E14Rest, E14Cnt, E14Spec`, energies `E18Defs, E18Lo, E18Up, E18Spec`, `E20Defs, E20Lo, E20Up, E20Spec, E20Enc`, weights `E21Defs, E21Dec, E21Spec`): form bound for the perturbation from the monotonicity of the
   ring energies; lower bounds of the three lowest zero-momentum energies by counting the negative directions of tail forms taken at the energies themselves, upper bounds by
   trial vectors with a second-order correction outside a block of 3023 states; two sided bounds for the weights of the two lowest particles, where the part of an eigenvector outside the block is bounded by the difference of the energies (from `<out|(G-x)|out> = <in|(G-x)|in>`), and a
   second-order bound for the weight of all higher levels; a count of the levels below three thresholds.
   Result: `4.6643 <= t₁ <= 4.6678` (gap in units `2π/L`), `1.6173 <= t₂/t₁ <= 1.61874`, weights
   `f₁ >= 0.02212`, `0.1441 <= f₂/f₁ <= 0.2009`, next level `>= 1.9696 t₁`.
5. **Finite certificates, checked by the kernel** (`E12GDefs, E12KDefs, E12TDefs, E12Dat*, E12Fs, E12Pr, E12Ps, E12Fp, E12Chi, E12Fa, E12Gsr,
   E12Grel, E12Fg, E12Fl, E12Pw, E12Fv, E12Fm, E14DatC, E14Fc, E14DatZ, E14Fz, E18Wb*`, `E20DatV, E20DatM, E20TDefs, E20Tab, E20MDefs, E20Abs, E20Gr, E20Con, E20Red, E20Sum, E20Bl2, E20Blk`): positivity of matrices of size 551 (main ring), 213
   (counting of levels) and small ones (thin rings) in packed integer arithmetic, exact Gram matrices of the chiral matrix elements (recursion from the Virasoro algebra), `decide +kernel`.
6. **Counting certificate for all momenta** (`E19DatT, E19DatF, E19TDefs, E19Frm, E19Lim, E19Cnt, E19Sec, E19Tab, E19Fin, E19Fin2, E19Tl`): at most 1, 3, 5 excited states of the ring, of any
   momentum, have a mass below `4.737`, `5.005`, `5.36` (in units `2π/L`). So the trace over all excited states at the time `7L/16` is at most `1.572e-5`.
7. **Exact gap above the lowest mass** (`E13Defs, E13Cov, E13Tw, E13Zt, E14Ch, E15Pi, E15Ch, E17Ch, E18Ch, E21Ch`): for the double covers of a graph
   `Z_χ + Z_χ' <= Z_1 + Z_χχ'`; on sheared tori this gives `Z_2L(t;s) + Z_2L(t;s+L) <= Z_L(t;s)² + Z_L(2t;2s)`, and after averaging over the
   shear `s` an inequality for the traces over the states of momentum zero (`Wz_step3`; the term with the double time contains only the
   momenta `0` and `π`, and the momentum `π` part is negligible). These traces count levels with weight one, so a level close to `m₁`
   cannot be hidden. The leading level stays separated under all doublings `L -> 2L -> 4L -> ...` (`chain8`; the first doubling is used at the time `7L/16`, the second one at `9L/16`,
   with a comparison of the leading levels of the rings `2L` and `4L` through two neighbouring times).
8. **Ring error** (`E12Ring, E13Rs, E14Fkg, E14Tc, E14Ns, E14Mag, E15Fold, E15Mono, E15Jen, E15Ns, E19Jmp, E19Rg`): correlation inequality of FKG type for a double cover
   of a ferromagnet: `<s_x s_y>_1 <= <s_x s_y>_χ` and `Z_χ <s_x s_y>_χ <= Z_1 <s_x s_y>_1`, `s` = half the sum of the spins of the two
   sheets. The difference of the row sums of the rings `L` and `2L` is nonincreasing in the time distance up to a small explicit term (`St_mono`;
   folding of the double cover along a reflection plane and the four-spin variables of Ellis-Monroe-Newman). The size of the difference
   is bounded by the change of the magnetization per site from the ring `L` to the ring `2L`, see item 9.
   Result (`near6`): `-1.17e-12 <= (difference)/(L μ_L²) <= 1.11e-13 x^n + 4e-16`, and the sum of the negative parts over the times `n, 2n, ...` is at most `4.14e-14 L/n`.
9. **Change of the magnetization and of the susceptibility from the ring `L` to the ring `2L`** (`E16Defs, E16Eve, E16Mur, E16Uni, E16Sca, E16Rng, E16Cal,
   E17Defs, E17Exp, E17Jmp, E17Ns, E17Late, E17Rg`): the logarithm of the top eigenvalue of a ring is a universal function of the coupling along all even ring sizes, and
   the ring `a N` in the field `(b/a)^(15/8) H` has the scaled energy of the ring `b N` in the field `H` (scaling law). Together with
   `tr T_V^M = tr T_M^V` the vacuum energies of the rings `L`, `2L` in neighbouring fields are the same quadratic function up to terms `1e-13`; the
   concavity of the magnetization and of the susceptibility bounds (GHS) turns this into a bound for the first and second derivatives (`jump_sum`).
10. **Polynomial certificates** (`E12Poly, E13Poly, E14Poly, E14Top, E15Top, E15Poly, E17Top, E17Poly, E21Pb, E21Poly, E21Lim`): test polynomials of degree 42 in `(353/500)^s` and degree 44 in `(18/25)^s` (`s` = mass
   divided by `t₁`), paired with the errors by summation by parts and with the bound for the sum of the errors. They give the lower bound for the
   leading level of the large rings, and weight below `1.6233 m₁`.
11. **Limit** (`E12Fin, E13Lim, E14Lim, E15Lim, E17Lim, E12Asm, E13Num, E14Num, E15Num, E17Num, E18Num, E21Num, E21Asm`): the mesh is matched to the ring size by
   `a^(15/8) h = H(L)`; subsequences and ultrafilter limits along `L = 2^k`.

The first solution (`LatticeSecondParticle (1/100)`) used other modules (matrix product states in packed integer arithmetic on finite
strips); they are not part of the present file.

## Relation to the literature

* The idea of comparing a ring with a ring of twice the size through a two-copy representation was suggested by the preprint
  arXiv 2612.28882 (December 2026). Its theorem is not used and not assumed. The inequality on sheared
  tori, the explicit doubling chain and all constants were derived here **[Lean]**.
* Classical tools that were re-proved in Lean: GKS, FKG (Mathlib's four functions theorem), GHS/Lebowitz, Messager-Miracle-Sole type
  reflections, Cauchy/Schur determinant identities, the exact solution of the critical ring. No source with a formal proof was used.
