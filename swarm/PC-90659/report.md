# Report on PC-90659

## Result

**Proved, written argument.** For the neutral spin-balanced Dirichlet Hamiltonian, in Hartree per electron after the thermodynamic limit, the result for all sufficiently small positive radii is
\[
 \left| e_c-A\log r_s-C-\lambda_1 r_s\log r_s\right|\le K r_s .
\]
The exact expressions are in [NOTES.md](NOTES.md). This gives the proposed limit since the error in the quotient is at most \(K/|\log r_s|\). **Computer-assisted (certified).** A separate two-sided power bound with exponent \(1/6653\), including a stronger lower estimate with \(r_s^{19/1000}|\log r_s|\), has a Lean proof.

Read [NOTES.md](NOTES.md) through Section 6 for the power rate. Sections 4 and 5 re-evaluate the finite error bounds in the seed and locate the bottlenecks. [PRICES.md](PRICES.md) proves sharp orders for the simultaneous cost of the two nonnegative errors in the seed upper comparison, allowing arbitrary admissible choices including non-power schedules. The smaller cost with independent bin step and grazing slope gives the certified choice of Section 5.4. The finer result uses Sections 1–3 and 7–9, 11–12, and the following parts of the written proof.

* [UPPER.md](UPPER.md) constructs a periodic trial, evaluates it to the required accuracy and passes to the physical model by a boundary warp and replication.
* [LOWER.md](LOWER.md) reduces a physical lower bound to an upper bound on a finite thermal pressure. [THERMAL.md](THERMAL.md) identifies the terms to retain using discrete frequencies. [LOOPS.md](LOOPS.md) bounds finite Taylor coefficients and gradients. [PRESSURE.md](PRESSURE.md) proves the comparison by entropy and determinant estimates. The most delicate step is the combination of the triangular transformations with the soft-field expansion and hard-direction error estimate.
* [SCREENING.md](SCREENING.md) gives consequences of the two bounds. These include the slack in the positive pressure comparison, an entropy and variance estimate for that law and a formula (Q4)–(Q5) for the angularly averaged physical structure factor at the screening scale. The last result has a radial integral, with either an interval test or vanishing smoothing in the rescaled momentum. It does not give a pointwise structure factor. [DIRECTIONAL.md](DIRECTIONAL.md) extends this to any spin fraction and integrals over balls and boxes in the full momentum variable. In (Y1) the smoothing width in the rescaled variable can be any fixed power \(g^p\) with \(p\ge2\).

* Section 10 and [SPIN.md](SPIN.md) give the upper estimate and coefficients (S1) at every fixed polarization. [POLARIZED.md](POLARIZED.md) proves the matching lower estimate in (V1) using a Fourier bound on a complex measure before taking the absolute value of the spin product. The bounds cover the limsup and liminf along arbitrary spin populations with the prescribed limiting ratio. Section S4.2 gives the joint limit when \(\zeta/\sqrt{r_s}\to t\). The spin calculations distinguish the fixed fully polarized gas from the limit through positive minority densities, with a correction to the interpretation of Loos and Gill (2016), (33b).

* [UNIFORM.md](UNIFORM.md) gives (W1)–(W2) for both physical bounds uniformly in all polarizations. In the logarithmic term of order \(r_s\) the minority direct term involves \(-2\log_+(a_{\min}/\sqrt{\kappa})\), with \(a_{\min}=(1-|\zeta|)^{1/3}\). This describes the transition to full polarization as well as the two limits in S2.1. See (W3) for paths with \(a_{\min}=g^\delta\).

* [SECTORS.md](SECTORS.md) proves existence of the thermodynamic limit at every spin fraction and every fixed positive density for the neutral cubes and balls. It uses a finite-volume modulus \(C_\rho(k/N)^{1/27}\) for changing \(k\) spin labels, followed by a packing argument. This establishes equality of the two box limits used in the spin bounds.

* [BOXES.md](BOXES.md) gives the two physical bounds with error \(K(g+g^{-111}N^{-1/3})\) before the volume limit at the actual population ratio, in particular with \(O(g)\) accuracy for every \(N\ge g^{-336}\). The powers are only sufficient conditions for this accuracy.

**Open here.** I do not identify the next linear coefficient or a useful numerical threshold on the density. I have no quantitative rate for convergence in the physical box size. The full logarithmic estimate for the Hamiltonian is a paper proof. Only the indicated weaker rate for the Hamiltonian has a kernel certificate.

## Reproduction

Run the following from the original problem root. Files under `.tmp` are disposable. The format checker does no mathematical validation.

```bash
python3 check.py submission
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONPYCACHEPREFIX="$PWD/.tmp/pycache"
python3 submission/lean/rates.py
for design in first limit tied
do
    python3 submission/lean/rates.py "--$design"
done
for test in scales price_terms spot_checks insertion sharp profile slicing graph transition estimates spins near_balance thermal trace matsubara mesh loops flow pressure contractions response localization schur variation flatten screening fourier_cut multipliers uniform_spin sector adjacent moment pack ray directional boxes
do
    python3 "submission/audit/$test.py"
done
bash submission/lean/check_all.sh
bash submission/lean/replay.sh
bash submission/lean/sharp.sh
bash submission/lean/profile.sh
bash submission/lean/momentum.sh
bash submission/lean/spin.sh
bash submission/lean/matrix.sh
bash submission/lean/variation.sh
bash submission/lean/shift.sh
bash submission/lean/cut.sh
bash submission/lean/time.sh
bash submission/lean/paths.sh
bash submission/lean/flow.sh
bash submission/lean/trial.sh
bash submission/lean/moment.sh
bash submission/lean/pack.sh
bash submission/lean/ray.sh
```

The four outputs of `rates.py` are `rates.out`, `rates_first.out`, `rates_limit.out` and `rates_tied.out`. The latter two repeat the leading powers of the endpoint designs without adjusting logarithms. The exact two-variable check is `price_terms.py`. The numerical checks include angular weights and lattice-bin counts (scales), constants, shell and exchange estimates (spot_checks, insertion, sharp, profile, slicing), exterior-algebra and Gaussian trial identities (graph, transition, estimates, moment), the weighted particle and hole shift cancellation (ray), the Gaussian packing argument (pack), polarization and cell counts (spins, near_balance), discrete time and thermal response (thermal, trace, matsubara, mesh, response), Wick contractions and flow counts (loops, flow, contractions, adjacent), determinant inequalities and block estimates (pressure, schur, variation, flatten), the entropy and radial test variation (screening), signed perturbations and the spin-uniform profile (directional), Fourier cutoffs and fixed-field estimates (fourier_cut, multipliers), minority shells and exponents (uniform_spin), the finite spin transfer and its radial map (sector), finite boxes and extra Slater orbitals (boxes), and short-range normal ordering and the partition in squares (localization).

The reproducible checks are in [audit](audit) with the matching `.out` files. The numerical scripts use Python, NumPy, SciPy, SymPy and mpmath. They do not use downloaded input data. The Lean scripts need Lean 4.35.0, commit `eb6cafb7290e8bd5f2937522d8d804f58f02bafc`, and an already built mathlib with its package dependencies. I used mathlib commit `56a005855ea17e0b0958f73ec801ae140b0a1679` in `<lean-env>/PhysLean/.lake/packages`. Set `MATH_PACKAGES` to the equivalent package directory if needed. The seed files are SHA-checked against [seed.sha256](lean/seed.sha256). The schedules are generated from the supplied source and checked against the original definitions. [PowerStatement.lean](lean/PowerStatement.lean) gives the stand-alone specification. [PowerGMB.lean](lean/PowerGMB.lean) discharges it. The second pass replays each module with `leanchecker`. See [build.out](audit/build.out) and [replay.out](audit/replay.out). The two top-level axiom lists each contain `propext`, `Classical.choice` and `Quot.sound`.

A further [build and replay](audit/sharp_lean.out) checks the unconditional expansion for the direct ring integral, and the insertion coefficient under a weighted \(L^1\) matching assumption. It also checks the implication from this hypothesis and the two-sided physical comparison to [PhysicalGMBSharp](lean/SharpStatement.lean). Section 6.1 of the notes describes this implication. The [next build](audit/profile_lean.out) proves the weighted integrability for the explicit combined angular integral (K) and verifies the bound and limit for the comparison energy unconditionally in [LogCoefficient.lean](lean/LogCoefficient.lean). Thus only the two-sided many-body comparison with this integral is assumed in `sharp_of_physical_bound`. Section 6.2 gives the shorter proof used in the certificate.

The [momentum certificate](audit/momentum_lean.out) checks the reduction from (F) to (K), beginning with the original signed momentum integral. Section 6.3 gives the angular calculation. [MomentumLimit.lean](lean/MomentumLimit.lean) includes the bound and limit for the comparison functional with no hypothesis and the reduction to the one remaining premise concerning the full energy.

The [polarization checks](audit/spin_lean.out) prove the scaling identities and limits for both unexpanded integrals at exactly one occupied species. They also verify the distinct limits of the two-species coefficients of (S1), including the jump (S6). See S2.1 for the scope of these results.

The standalone [determinant certificate](lean/LogDet.lean) checks (P31) with constant 6 for all finite complex matrices, with [output](audit/matrix_lean.out). It uses only Lean and mathlib. P6 describes the two theorem statements, including the variant for singular matrices. P9 adds [three checks](audit/variation_lean.out) of the block identities, the explicit determinant inequality with a separate cutoff error and the conditional entropy estimate. The inputs include norm and trace bounds, the density identity and scalar integration by parts. The establishment of these inputs and the rest of (P3)–(P4) are written proofs.

In L4.2 the [shift checks](audit/shift_lean.out) establish the implication from the one-step polynomial norm estimates to the subgaussian inequality for the tilted trace integral. This includes the even-length trace comparison by reflection and the Gaussian change of variables. The one-step Fock estimates and application to the determinant law are written proofs.

The [spin cutoff checks](audit/cut_lean.out) verify (V6b) and the deduction of (V3) and (V8) from the one-slice integrability and sandwich bounds, the frame bound and the explicit length and scalar conditions in V2.2. The certificate uses the continuous cutoff of (V8a). It includes the tilted product trace, the Fourier supremum and the evaluation of the scalar damping integral. The estimates on the actual Fock matrices and field samples are written proofs.

The [discrete time checks](audit/time_lean.out) cover (T3)–(T4), including coincident frequencies, a one-sided bound on the real part, and the cyclic estimate for loops with high spatial momentum in T5.1. These use only mathlib, with [Matsubara.lean](lean/Matsubara.lean), [BubbleUpper.lean](lean/BubbleUpper.lean) and [HighLoop.lean](lean/HighLoop.lean).

The [tensor grouping checks](audit/paths_lean.out) prove the deterministic block and summation estimates used in (P10)–(P11), including all two- and three-edge groupings and the mixed weights. The same script checks the labelled log-series sum of D1 in [WickRoots.lean](lean/WickRoots.lean) and the joint low and high contraction identities in [WickDiagonal.lean](lean/WickDiagonal.lean), including the nonadjacent contraction estimate. The Gaussian moment reduction and the rest of the pressure proof are written arguments.

The [flow checks](audit/flow_lean.out) prove the edge rank formula on arbitrary finite directed multigraphs, and the exponents from the boundary hypotheses of D2.1, including the two free bases when there are at least four links between circles. The same script replays the new lower-threshold exponents (W18) and band arithmetic of W6. See [FlowMinority.lean](lean/FlowMinority.lean) and [MinorityBands.lean](lean/MinorityBands.lean).

The [trial-state checks](audit/trial_lean.out) give an independent polynomial proof of (U22) and (S7) from the perturbed Slater overlap, the squeeze and scalar trace identities, the exchange reindexing with a cutoff and the four signs of (U40). Section U5.3 explains the hypotheses of the individual statements. The same build checks [PriceLimit.lean](lean/PriceLimit.lean) on the elimination and equality cases in B2.

The [Gaussian matrix moment checks](audit/moment_lean.out) prove (U12) directly from the Gaussian density in [GaussianMoment.lean](lean/GaussianMoment.lean), including integrability and the integration by parts. The [rectangular version](lean/RectMoment.lean) is the form used in P2. The decoupling and the applications to the non-Gaussian laws are written proofs. See U3.3. The [packing certificate](audit/pack_lean.out) checks (P6b), the estimate for the separated functionals in the elementary alternative to the convex comparison in P2.0.

The [ray certificate](audit/ray_lean.out) proves the weighted integral estimate in U7.1 that gives the gain for comparable small transfers in (U35). The integrand includes both curved occupation indicators, the radial Jacobian and the two exponential gap factors. The bound holds on each ray, with constant \(64\).

## Sources and scope of the search

The cutoff for public results is 25 December 2026. I opened the sources below and used the supplied Lean files, web search, direct PDF retrieval and `pdftotext -layout`. My searches included arXiv, journal pages, Zenodo, GitHub, Hexagon and Physics Commons, using the title and variants of “jellium”, “Gell-Mann Brueckner”, “correlation energy”, “exchange”, “high density”, “rigorous” and the problem numbers. I make no priority or exhaustiveness claim.

* The closest input in the precise physical problem is [Chen, Ma and Zhao](https://arxiv.org/pdf/2612.34140), Theorem 1.1, through the constant, and their supplied proof in `files/gmb`. The notes cite the intermediate statements and source lines used, especially the pre-asymptotic estimates leading to (29) and (37). Those estimates are essential to my proof. I rebuilt their solution and checked the stronger rates independently of their final choice of parameters. For (Z1) I used the ball packing, rotation, packet and field arguments of Proposition A.1 and Lemma A.2, especially (44)–(46). I also searched on the thermodynamic limit with fixed polarization and spin sectors. No separate theorem about continuity in the spin fraction is invoked.
* [Lauritsen](https://hexagonmath.org/pdf/2612.03995v1), Theorems 1.4 and A.1 and Proposition 7.5. The report dated December 18 also treats \(q\) spin states in Appendix A. Its periodic convention has kinetic energy \(-\Delta\), and Theorem A.1 states a lower error \(C_q k_F^3/\log k_F\) per volume with a two-sided \(o(\rho)\). I adapted the techniques of its Lemmas 5.3, 5.4 and (6.3) for the short-range lower bound and proved the required estimates in L2.
* The coefficient and its diagrammatic interpretation are compared with [Loos and Gill](https://arxiv.org/pdf/1601.03544), Table I and (29), (33a), [Marques, Pires and Pittalis](https://arxiv.org/pdf/2611.31426), (11)–(13), (18), (20), and [Imoto](https://arxiv.org/pdf/2603.23283), (33), (35)–(36), (58)–(59). I checked the normalizations and derived the estimates used in the notes.
* I also opened [Loos and Gill 2011](https://arxiv.org/pdf/1104.0498), especially Table I and (18)–(29). I checked the exact scaling of the unexpanded direct integral and the limiting discrepancy in their (29), as explained in S2.1.
* Other background consulted includes Christiansen, Hainzl and Nam [upper](https://arxiv.org/pdf/2208.01581) and [lower](https://arxiv.org/pdf/2405.01386) on the mean-field problem, and [Benedikter, Lill, Porta and Schlein](https://arxiv.org/pdf/2610.25262). The results in those papers are not inputs to the asserted physical bounds.
* The [current Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090659/) and [PC-594](https://openrsi.foundation/openrsi-physics/commons/p/PC-000594/) were checked for context. The seed authors are credited above. No separate solution from a competing submission is used.
* For the pressure proof P2 I consulted [Song and Talagrand](https://arxiv.org/pdf/2610.07876), Theorem 0.1 on convex comparison for subgaussian laws. I checked the subgaussian hypothesis in (L16) and gave an elementary alternative in P2.0 which allows logarithmic losses. The Gaussian estimates used in the upper trial are proved in U3.

I also searched for “Coulomb jellium structure factor high density” and “random phase approximation screening” in connection with (Q4). The corollary is derived in full from the two energy comparisons. I do not use an external result on the interacting structure factor.

The [progress log](progress.md) describes the unsuccessful approaches and development of the two proofs. The numerical values are checks of the exact expressions. Only the declared Lean portion is kernel-certified.

