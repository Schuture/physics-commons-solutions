# What the Lean file proves

**The scored result is milestone 1 (L2).** The global declaration
`physical_jellium_gmb_rate : Jellium.GMBRate` takes the exponent
\(\gamma=1/650\). In particular the energy is the limit of the frozen
Dirichlet, spin-balanced problem at each fixed positive radius, and
\[
 |e(r)-\mathrm{homogeneousHF}(r)-A\log r-C|\le K r^{1/650}
\]
for all sufficiently small positive \(r\). This is a power rate with
existential constants. The file does not supply numerical values for
\(K\) or the starting radius.

I did not prove the unconditional propositions `Jellium.NoSquareLog`
or `Jellium.PhysicalNextOrder`. There are two distinct results at the
sharp scale. The momentum integral has the required coefficient and
error unconditionally. The theorems about the **physical** next term
have hypotheses. The distinction matters because a bound of order
\(r^{1/650}\) permits even an \(r\log^2 r\) contribution.

The section names inside comments such as `/- Recenter -/` are search
keys in the single file. All proofs use the public imports. The required
declaration uses only `propext`, `Classical.choice` and `Quot.sound`.

## The physical power rate

Write \(g=1/k_F=\alpha r\), \(L=-\log g\).
`Jellium.two_rates` bounds the physical GMB remainder from below by
\(-C_1 g^{19/1000}L\) and from above by \(C_1g^{1/650}\).
`Jellium.physical_power_remainder` absorbs the faster lower error and
converts to the radius. The witness in `physical_jellium_gmb_power` is
`Jellium.thermodynamicEnergy` with
`Jellium.finite_thermodynamic_limit`. The last conversion to the fixed
target is in `FastRateTarget`.

I used the supplied GMB proof through the start of the field estimates,
including its limit theorem. I first checked the supplied power construction
with exponent 1/6653, using the generated lower and upper estimates as
well as the statement files. I then changed several estimates and
recomputed the proof of the upper bound. The version here has exponent
1/650. Regeneration of any inequalities during development was external
to Lean. The submitted file contains ordinary proof terms and tactic
proofs for the comparisons, with no dependency on the generators.

### Where the original rate is lost

Line numbers here refer to `files/gmb-proof/Solution.lean`.

* The direct term uses the limit of `ringDifference` under an integrable
  majorant (lines 27662–27787 and `continuumRing_high_density`, line
  28775). The arguments for the crossed term, including
  `annular_cross_limit`, `annular_exchange_limit` and
  `envelope_integral_limit` at 42833, 44715 and 56770, also give limits
  without rates.
* The operator comparison has separate losses. For example
  `matching_rate` at 45484 only gives \(L^{-512}\), and taking the step
  and reserve on the inverse-logarithmic scale leaves inverse powers
  of \(L\) after multiplication by a logarithm. The old upper grid with
  \(R=L+8\) pays a term proportional to \(1/R\).
* The supplied paper's Sections 2–6 and the corresponding quantitative
  exchange, ring and grid proofs replace these uses of limits. The
  extracted direct-ring estimate `ring_power_rate` already suffices for
  L2. I retained the supplied lower schedule. See `FastPowerLower`,
  `FastAnnularRate`, `FastEnvelopeRate`, `FastRingBound` and
  `FastPhysicalRate`.

### Changes to the upper estimate

* `SmallFactor` uses orthogonality of the homogeneous particle sectors
  after applying a quartet creator, and duality for its adjoint. The
  lower-order contractions are estimated separately.
  `quartet_quadratic` and `reduced_row_defect` allow the quadratic
  \(3(n+5)^2\) in `packetFactor`.
* `Recenter` writes \(Y^*Yp=tp+q\) with
  \(t=\|Y\|^2/24\) for the alternating four-tensor. The scalar
  contribution to the expectation is kept explicitly.
  `recentered_energy` and `centered_quartet` let the error depend on
  the norm of the centered vector. The corresponding cost in
  `centeredBound` is \(4(By_1)^2+(By_0)y_a\).
* `row_probe` groups the two annihilators by row and uses the number
  bound, giving linear sector dependence for the squared norm.
  `NewField`, `NewEvaluate` and `NewTrial` use this bound, the centered
  square and a count of the nonzero frequency blocks. In particular a
  kinetic allowance uses one mode count and two bin counts.
* `NewCross` and `NewDensity` use the zero-frequency lune resolvent
  to make the inverse-gap integral bound uniform in the outer radius.
  The resulting `bulkPrice` is independent of that radius.
* `FastUpper` checks the revised schedule including all rounding, growth
  and admissibility conditions. With \(b=g^{1/650}\), examples are
  \(d=\sqrt g\,b^{8.54}\), \(a=\sqrt g\,b^{0.5}\),
  \(Q=\sqrt g\,b^{-63.5}\), \(R=8+b^{-1}\), and
  \(\mathrm{slope}=\mathrm{logStep}=b^{1.001}\).
  `scaled_trial_remainder_rate` gives
  \(O(g^{251/162500}L^4)\), which is \(o(b)\).
  The restrictions proved in `PRICES.md` concern the old error
  expressions. The changes above affect the expressions themselves.

## Sharp analytic result and the exact missing comparison

In `files/paper-proof/lean`, the statement files specify propositions.
For the momentum insertion the supporting proofs do establish the
required profile. In the assembled proof, `Jellium.momentum_profile`
is unconditional. The sharp direct ring and the insertion give
`Jellium.momentum_energy_bound` and `Jellium.momentum_energy_limit`
for `comparisonEnergy momentumP`. The sum of the two coefficients
is \(\alpha(7\pi^2/6-12\log 2-1)/(4\pi^3)\).

`sharp_of_momentum_comparison` still takes `PhysicalComparison momentumP`.
`SharpBridge` proves the converse as well, using uniqueness of the
finite thermodynamic limit. In particular
`Jellium.next_order_iff_integral` identifies the missing bound exactly as
\[
 e(r)-\mathrm{homogeneousHF}(r)-\mathrm{comparisonEnergy}(\mathrm{momentumP},r)=O(r).
\]
For L3, `Jellium.no_square_log_iff_ring` uses the direct ring plus
second-order exchange with error \(O(r|\log r|)\).
`Jellium.no_square_log_increment_iff` and
`Jellium.next_order_increment_iff` are alternatives obtained by
telescoping the differences at \(r\) and \(r/2\). L2 supplies convergence
of the remainder needed in the telescoping argument.

## Reducing the missing physical inequalities

Here \(z=k_F\), so the physical energy scale is \(z^2\).
The most specialized reductions are `Jellium.no_square_log_of_scheduled`
and `Jellium.next_order_of_scheduled`. Both take a
`Jellium.ScheduledComparison E w`. For small positive radii this requires
a `ShortRange.NominalBound` at \(E-Kw\) and an
`Exterior.DeterminantUpper` at \(E+Kw\).
For L3 take `ringReference` and `logWeight`. For L4 take
`sharpReference` and `id`. The reductions retain explicit differential
operators, finite sums, determinants and Gaussian integrals. The last
section below specifies the remaining estimates.

### From a finite trial to the thermodynamic upper bound

`Jellium.Repeat.Trial.physical` gives an error at most \(1/z\).
The packet replication argument uses the exact density of a dephased
warped packet and the spin-balanced join identities in the seed. The
distant interaction error uses neutrality and reflection symmetry
through the quadratic Taylor terms and a summable inverse fourth power
for the rest. The near-field estimate uses the edge mass. This implements
the step to the thermodynamic limit in U10. The mesh is \(z^{-4096}\),
the smoothing width is \(z^{-6144}\), and the near/far split is
\(z^{2048}\).

`Jellium.Exterior` supplies the determinant formulas for U4–U5.
`principal_minor`, `overlap` and `response_coeff` handle a general
matrix on the occupied orbitals and the coefficients through order two.
Polarization gives the distinct-particle response. The formulas also
hold at singular overlaps. `Ensemble` integrates the states and both
response coefficients. `DeterminantUpper.trial` proves that the
support, normalization and price conditions suffice.

### From a pressure estimate to the thermodynamic lower bound

* In `Jellium.Cells`, `physical_cell_lower`, `physical_box_lower`,
  `physical_periodic_lower` and `physical_galerkin_lower` give successive
  reductions. Smooth translated windows have a square partition and
  exact kinetic identity. Coordinates outside the chosen cell are
  frozen and integrated out. Arbitrary local spin populations are
  allowed. A fraction of the positive periodic zero mode pays for the
  images, including the term quadratic in local occupation. A sector
  cutoff and the Fourier gap control the momentum projection.
* `Jellium.Cells.Scale.physical_grand_lower` uses a single finite Fock
  Hamiltonian. Its normal-ordered interaction subtracts the same-slot
  contraction before compression. The initial band has ends \(z^{-5}\)
  and \(z^2\), the periodic side is \(z^{100}\), and each integer momentum
  coordinate is cut at \(\lceil z^{1100}\rceil\).
* For L14–L16 the exterior lift is multiplicative, with exact trace
  \(\mathrm{tr}\,\Gamma(A)=\det(1+A)\). A centered pair of time steps
  has a cubic norm error. A finite independent law with the required
  reflected covariance gives a transfer estimate. Spin duplication
  gives a squared determinant. The Hermite recurrence and spectral
  theorem produce a finite Gaussian quadrature rule. Polynomial
  dependence in each time slice makes its use exact, even with the
  other slices integrated out. The inverse temperature is \(z\sqrt z\)
  and the number of slices is \(2\lceil z^{68000}\rceil\).
  See `Jellium.Quadrature.paths_exact` and
  `Jellium.Cells.Scale.physical_gaussian_lower`.
* `Jellium.SpaceTime.det_cycle` and `Jellium.Cells.Scale.factorization` divide out the
  free determinant in anti-periodic time. `mean_pos`,
  `moment_integrable` and `subgaussian` prove the Laplace estimate
  for the actual relative determinant law with an admissible capped
  multiplier. The proof uses shifted quadrature, the trace inequalities
  and a positive unshifted transfer operator.

### Removing the ultraviolet tail

I used a different estimate for the short-range part. In
`Jellium.ShortRange` the pair quadratic form is positive. Split its
pair annihilators into the part with both labels in the sea and the
rest. Drop the square of the rest, bound the first square by the
filled-sea answer minus a hole cost, and estimate the mixed term by
a sum of cubic sources paired with outside annihilators.
`conv_identity`, `cubic_square` and `cubic_bound` use the canonical
anticommutation relations to bound these sources. The spin labels are
retained in the momentum sums. `short_floor` charges a fraction of
the kinetic energy and a linear number penalty.

`restore_band` joins this to the tangent estimate for the removed
low momenta. For \(z=a^{200}\), the choice in `ScaleChoice` is
\(B=a^{136}\), kinetic fraction \(a^{-202}\) and denominator floor
\(z^{-2}\). The weight sum in the source bound uses shells with
successive price ratio \(a^2\). There are at most 220501 shells
up to the stated momentum cutoff. The inverse-square tail of
`envelope` matters on the outer shells. `ScaleChoice.total` bounds
all restoration losses at the target particle number by
\(z^{-3}\mathrm{targetN}(z)\). `BandTest.account` and
`BandTest.net_lower` perform the background cancellation.
`NominalBound.physical` then has an error of order \(1/z\) per particle.

## Determinants on the typical event

These statements isolate deterministic parts of the argument in
`PRESSURE.md`. The hypotheses in the structures are part of the
statements. In particular `Pressure.Pencil.Typical` is a predicate on a
field and matrices. Its name does not assert any probability bound.

* **P13.** The two block eliminations can be done together. In
  `Pressure.Pencil.Bands.rotate` put \(H\) equal to the whole high
  perturbation, including the counterterm. The mixed factors after
  elimination have the forms \(Y=Lb+bH\) and \(X=cU+Hc\). With
  \(K=(1+H)^{-1}\), the last term uses
  \(YKX=YX-YHX+YH^2KX\) exactly. This places only short products
  and the two outer norm bounds in `ShortPaths`. In particular,
  with \(q^{10000}=g\), the bounds \(q^{1550}\) on the high
  perturbation and \(q^{-930}\) on each mixed factor give the
  tail \(2q^{1240}\). `ShortPaths.reference` bounds the remaining
  low error after subtracting the specified diagonal by \(q^{1000}\).
  `JointWick` establishes the algebra of the shared contractions for
  the low and high labels.
* **P7.2.** `Pressure.Pencil.from_short` bounds the norm of each
  real multilinear differential through order 3 of the difference
  between the determinant log and the D1 polynomial by
  \(8\cdot 8^j g^{10}\). The polynomial has a fixed even cutoff
  determined by the size exponent. The hypotheses include short
  product bounds on the complex disk, bounds on the dimensions
  and a bound for a unit field insertion. The proof uses
  \(\det(1-yA-y^2B)\) as the characteristic determinant of a
  companion matrix. A polynomial recurrence identifies the retained
  powers with the weighted trace words. Triangularization bounds
  the trace tail using the zero-free disk. A local analytic logarithm
  of the ratio after exponentiating the polynomial gives the
  mixed derivative estimates. This avoids requiring the norm of the
  complete field matrix to be small.
* **P28–P31.** `Pressure.Hard.EdgeControl.first` estimates the
  corrected field sandwich. Two opposite choices of the factor
  estimated in Hilbert–Schmidt norm cancel the band-thickness loss.
  The second soft variation is kept separate as a product through
  the high row. `Control.second` handles the inverse with a split
  into narrow and remaining bands. The transition into narrow bands
  requires a column estimate. Using just the norm of the whole inverse
  error here would leave the exponent .005 in the paper. The
  estimates for products and traces give `Control.hard` and
  `Pressure.Hard.compare`, using the supplied
  `Pressure.Block.schur_displacement`. The latter comparison is
  exponentiated, so the final low block can be singular. The parameter
  in its quadratic error is \(39s\) under the bounds specified by
  `Control`. Deriving these bounds for the actual random blocks is
  still required.

### Additional estimates for the probability and the path tensors

* **P2.0.** `MatrixMoment.Laplace.uniform_tail` is a high-probability
  version of the comparison of linear forms. I used the supplied
  Gaussian packing proof, a maximal local net and recursion on the
  remaining covering depth. On each level the exponential probability
  budget dominates the local packing number. Coordinate estimates
  control the residual when \(4^j\) exceeds the dimension. Three
  disjoint translates of the slab bound the radii of the dual vectors.
  A norming functional and Riesz representation then give
  `MatrixMoment.Laplace.norm_tail` for an arbitrary continuous linear map.
  `Jellium.SpaceTime.tilted_probability` normalizes the actual determinant
  density. `Jellium.SpaceTime.typical` proves that if the Gaussian
  moment of positive integer order \(k\) is at most \(M^k\) after
  normalization, the probability under this tilt of exceeding
  \(10^8 M\log z\) is at most \(z^{-N}\) once
  \(\log z\ge N+74618\) and the scale and field hypotheses hold.
  This is a tail statement. It covers linear maps of the tilted field.
* **P1.** `ratio_square` uses pairs of time paths to prove square
  integrability under the base measure. `ratio_positive` holds almost
  everywhere under the tilted measure. The inequality
  \(|a\log a|\le 1+a^2\) for \(a\ge0\) gives the needed logarithmic
  integrability. `Jellium.SpaceTime.pressure_identity` gives the identity
  with an arbitrary integrable log correction for the reference law.
  `Coupled.nominal` includes the integration of the typical and exceptional
  estimates and the absorption of the linear and quadratic displacement
  costs. Its coupling hypothesis explicitly retains the entropy transport
  bound and the moment estimates.
* **P10.** `Pressure.Paths.double_bound` and `triple_bound` use
  the supplied `block_hs`, `path2_bound` and `path3_bound`. I combined
  them with an injective indexing of the nonzero entries at fixed
  conserved label. This gives an operator norm bound for the actual
  two- and three-edge coefficient matrices for every indicated
  grouping of the transfers, including restrictions of the endpoint
  supports. It is the deterministic part of P10. Passing from the
  coefficient tensors to the Wick products still requires probabilistic
  estimates.


### The soft Taylor remainder in P4

`Pressure.Soft.Control.scalar` is a dimension-independent estimate
of the log determinant after subtracting both the high-only
contribution and the first three trace powers. Take \(A\) to be
the negative of the full soft perturbation after the inverse factors,
and \(H\) its high-high block extended by zero. Let \(R\) bound
the Hilbert–Schmidt norm of \(A-H\), and \(t\) the operator norm
of \(H\). The operator norms are at most 1/4. Let \(M\) bound
both \(Rt\) and the Hilbert–Schmidt norm of \(A^2-H^2\). The
hypothesis on the trace with a single low-touching edge is explicit.
The proof estimates differences of powers in Hilbert–Schmidt norm
and uses cyclicity to obtain
\[
 |\operatorname{tr}(A^{n+4}-H^{n+4})|\le 5M^2 2^{-n}.
\]
Summing the series gives a bound of \(10 M^2\) on the residual
log modulus. This avoids a separate count of the low and high
words. The intended scale for \(M\) is
\(\sqrt{\mathcal V}\tau^2\) up to logarithms.

`Pressure.Soft.Direction.gradient` treats the corresponding
resolvent trace with one hard insertion after subtracting degrees
zero and one in the soft field. Its bound is \(24 d s M\), with
\(s\) an upper bound for both operator norms, and \(d\) the
direction cost in `Direction`. It uses the two mixed row and column
bounds of the type in P35, a bound on the real part of the cubic
term, and the high-block trace identities. These are hypotheses.
The desired application requires proving them, including the
improvement on the cubic term from the cancellation for bare
real matrices. Both soft estimates concern the low contribution
after subtraction of the high determinant.
## What remains and review of the paper argument

The open lower estimate is a bound on the relative determinant mean
at the stated pressure price, with the nominal value high enough for
the reference energy. This needs the screened reference law, control
of the nonlinear field products and the cutoff errors, the soft Taylor
remainder and linear form estimates in P4, and the evaluation of the
surviving thermal loops. The deterministic estimates alone do not
provide these facts. For the upper estimate one needs to construct
a feasible ensemble with the required bound on the grid energy,
including the normalization and exchange terms. The finite Slater
formulas alone do not estimate those integrals.

I found no verified counterexample to a step of the written argument.
In particular the assumptions on the path products in the Lean
Taylor result and on the columns in the displacement result are
unproved obligations in this formalization. I have not verified
every argument in the supplied papers. My changes to the proof of
ultraviolet removal and to the order of block elimination are
alternative derivations. They do not certify the omitted estimates.
