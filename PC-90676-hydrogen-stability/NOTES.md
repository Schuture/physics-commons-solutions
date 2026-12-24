# Structure of the proof

## Proof outline

Units: Hartree. `K` protons, `N` electrons, `delta(x)` = distance from `x` to the nearest proton. All steps are proved in `Solution.lean`; the names in brackets are its sections.

1. **Reduction to fixed protons** (`Reduce`, `Dens`). The kinetic energy of the protons is dropped. It is enough to show
   `E >= -mu (N + K)` for every antisymmetric electron wave function and all pairwise different proton positions. The constant is
   `b = mu / .49973` (atomic binding energy with the reduced mass).
2. **Lieb-Thirring inequality** (`LT1D*`, `LT958*`, `LTLift`, `LTBody*`, `HLT*`).
   `T >= K_T int rho^(5/3)` with `K_T = 2.6085`, which is `(3/4)^(1/3) = .9086` times the semiclassical constant for two spin states. It is
   proved through a one-dimensional inequality for matrix-valued functions, lifted to three dimensions, in a localised version.
3. **Localised kinetic energy** (`Kin2*`, `KinS*`). For a profile `h(delta(x)) <= 1`
   `T >= theta K_T int (h^2 rho)^(5/3) + 1/2 int rho W`, where `W` comes from the remaining radial kinetic energy on the rays of the
   Voronoi cells (ground-state substitution with a function `g`, which may depend on the length of the ray).
4. **Conditional Lieb-Thirring inequality** (`LTC1`, `Cond`, `KinS`). For a fixed configuration of the electrons of one spin direction, the
   electrons of the other direction feel a repulsive potential that depends on these positions. The part of the Coulomb repulsion that is
   lost by smearing the charges (the slack) pays for this potential.
5. **Smearing of the charges, Onsager inequality with slack** (`HB*`, `Ons*`, `Loc6`, `SLab6`). Every electron is replaced by a mixture of
   uniformly charged spheres that depends on the density at its position (density classes, 48 radii). The interaction of two spheres is
   explicit. `1/|x-y|` minus the interaction of the two mixtures is the slack; it is nonnegative.
6. **Exchange functional from tables** (`XC*`, `X4Defs`, `XPack*`, `XGrd`, `XCost`, `XAsm*`, `Intv4*`, `Tail4`, `Asm6*`). The self-energy of the
   clouds minus the gain of step 4 is bounded by a function of the density for 14 values of the kinetic constant. A checker with
   natural numbers (greedy rule for the best potentials) is proved correct and evaluated by the kernel.
7. **Pair term** (`P8Defs`, `Pair8`, `Tab8`, `Pt8`, `IntA8`, `IntQ8`, `IntR8`, `One8`, `Chk*8`). 40 % of the slack is not used in step 4. It gives
   a term `1/2 (P(rho(x)) - P(rho(y)))^2` for every pair `x, y`. With tangent planes at reference densities it becomes a correction of the
   one-point functional. A density `rho(y)` below its reference `z` is paid for by the kinetic energy, if the dual density is at least
   `z' > z` (reserve density). For a point `x` at the distance `r` from its nearest proton, only points `y` inside the ball of radius `r` around
   this proton are used, so no information about the other protons is needed.
8. **Electrostatics** (`Vor*`, `Coul`, `LO*`, `Dir9*`, `Sph9`, `Grad9*`, `Elec9`). Every proton gets the same radial trial charge, which is stopped
   at the boundary of its Voronoi cell. The classical energy is an average over directions of a function of the inverse ray length `lambda`.
   The trial potential gets a correction `phi(r, lambda)` inside the cells. The radial part of its field energy is
   computed on the rays. The tangential part is bounded by an inequality on the sphere: for `lambda = 1/(length of the ray)` one has
   `Laplace(lambda) + 2 lambda >= 0`, so the average of `A'(lambda) |grad lambda|^2` is at most the average of `2 lambda A(lambda)`.
9. **One-dimensional certificate** (`NumDefs5`, `NumDefs9`, `Cell9`, `Corr9`, `Bet9`, `Step9`, `Short9`, `Final9`). For every length of a ray the
   local functional is bounded from below by a dual function `g`. The certificate contains 110 ray lengths and radial cells of the
   length 1/100. Between two ray lengths a convexity argument is used; very short rays are treated by scaling. The checker works with
   natural numbers and is proved correct.
10. **Kernel computations.** All tables are checked by `decide +kernel`. There is no `native_decide`, no `sorry` and no additional axiom.


## Sources of the ideas

- The constant of the Lieb-Thirring inequality in step 2 is the one of Read and Schulz, [arXiv:2609.10478](https://arxiv.org/abs/2609.10478); it is proved again here. Earlier constant: Frank, Hundertmark, Jex and Nam, [arXiv:1808.09017](https://arxiv.org/abs/1808.09017).
- Smearing of the charges follows Onsager, Lieb and Oxford; compare Lewin, Lieb and Seiringer, [arXiv:2203.12473](https://arxiv.org/abs/2203.12473).

## What remains open

A bound with the count N − 1 for the systems with 3 to 12 particles. A per-particle constant below 2/3 would give all of them at once; this method is expected to stop near 0.9.
