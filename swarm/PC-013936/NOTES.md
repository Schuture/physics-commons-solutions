# When do stationary currents fail for a quenched interval?

## Result

[Seven-page research note with the main derivation and figures](brief/paper.pdf) · [Figure and PDF sources](brief/README.md) · [Numerical calculator](checks/predict.md)

**Proved as a ballistic prediction under the paired BMFT–quench-action principle. Heuristic for the microscopic quantum limit.** For every fixed finite \(c/d>0\), the predicted first departure from the stationary-current flow of [Horváth, Doyon & Ruggiero (HDR), (6)–(8), (21)–(23)](https://doi.org/10.1103/gds2-l18d) is a **strictly negative sixth-cumulant correction**. For **every** nonzero finite real field the paired slope is strictly below that stationary prediction. The paired answer is real analytic. The stationary prediction at the bias tied to the counting field acquires a nonanalytic \(|\lambda|^7\) term. The two partners must share a fluctuating initial occupation. In coordinates that straighten the trajectories, the sign of the bare velocity then selects **both** the reservoir and the counting tilt in the formula for the slope. The unbiased partitioning problem itself still uses dressed velocities.

### The law

Start from the zero-momentum \(N\)-boson condensate in the thermodynamic limit at density \(d\), with post-quench dispersion \(k^2\) and repulsion \(2c\delta(x)\). Write \(\langle u\rangle=\int u(k)\,dk/(2\pi)\), with a subscript \(+\) for the positive half-line. Use \(v=2k\), \(K(k,q)=2c/[c^2+(k-q)^2]\), acting by integration in this measure, and \(K^-(k,q)=K(k,q)-K(k,-q)\) acting on the positive half-line. Put \(p(l)=\log(1+e^l)\) and solve the two homogeneous equations
\[
 \ell_j=-\log\frac{k^2(k^2+c^2/4)}{d_j^2 c^2}+Kp(\ell_j),\qquad
 d_L=d,\quad d_R=d e^\lambda .
\]
Define \(\ell_m=(\ell_L+\ell_R)/2,\ \Pi=(p(\ell_L)+p(\ell_R))/2\). One scalar integral equation on \(k>0\) gives the answer
\[
 \boxed{\quad Z=\Pi-p(\ell_m-K^- Z),\qquad
       g(\lambda)=-2\langle v Z\rangle_+ .\quad}
\]
Iterate from zero. The map on nonnegative bounded functions contracts. Equivalently if \(n_j=p'(\ell_j)\), iterate
\[
 Z=-\log\left(\sqrt{(1-n_L)(1-n_R)}
                 +\sqrt{n_L n_R}\,e^{-K^-Z}\right).
\]
The quantity predicted here is exactly the requested Euler counterpart of
\[
 \lim_{T\to\infty}\lim_{X\to\infty}
 \frac{\log\langle e^{\lambda Q_{[0,X]}(T)}\rangle_{\Omega}
       -\log\langle e^{\lambda Q_{[0,X]}(0)}\rangle_{\Omega}}{2T}.
\]
In fact the finite-interval Euler functional equals
\[
 X d(e^\lambda-1)+2Tg(\lambda)
 +\frac{16}{3\pi}(dc)^2(e^\lambda-1)^2\,T^3/X^2
 +O_{c,d}(\lambda^2 T(T/X)^4)
\]
as \(X/T\to\infty\). This controls the fast pairs in the ordered limits within the theory, including after any fixed number of field derivatives. At general \(X/T\) the whole crossover reduces to a scalar maximization over the last rapidity with overlapping pair intervals, (D1). The denominator already accounts for both ends.

### First changed cumulant

Only the unbiased solution is needed. Put \(n=p'(\ell_L),\ \chi=n(1-n)\),
\[
 h=(1-Kn)^{-1}1,\quad w=(1-Kn)^{-1}v,\quad
 \alpha=\lim_{k\to0}\chi(k)/k^2,\quad M=w'(0),\quad
 \Gamma=[(1-Kn)^{-1}K(\chi h|w|)]\!(0).
\]
Then
\[
 {\cal C}=\frac{\alpha h(0)^2\Gamma^4}{2\pi M^3}>0,\qquad
 g-f_{\rm dyn}=-\frac5{12}{\cal C}\lambda^6+O(|\lambda|^7).
\]
Thus orders one through five agree. The **sixth derivative of the difference divided by \(d^2\)** is \(-300{\cal C}/d^2\), a function of \(c/d\) alone. HDR §VI B, especially the discussion after (63), left the first coefficient undetermined and considered fourth and sixth order. The calculation here fixes the order, sign and size including the response of all rapidities. [Horváth & Bertini §§III–IV](https://arxiv.org/pdf/2609.09139) proposed the field measure and solved examples with free fermions and Rule 54. The continuum of interacting velocities changes how one must treat a moving zero.

**Proved refinements.** At geometric mean density \(d_m=d e^{\lambda/2}\) use \({\cal C}_m,h_m\) for the equilibrium data evaluated there. Inserting \(d_m\) back into the original convention,
\[
 f_{\rm dyn}-g={\cal C}_m\left(\frac5{12}\lambda^6-\frac{h_m(0)}7|\lambda|^7\right)
      +O(\lambda^8).
\]
The right minus left seventh derivative of \(f_{\rm dyn}\) at fixed \(d\) is \(-1440{\cal C}h(0)\). The singular term comes from the logistic response inside the swept strip. At strong and weak repulsion, respectively, the sixth-order coefficient obeys
\[
 \frac{\mathcal C}{d^2}\sim
 \begin{cases}
 \displaystyle (1024/\pi^5)\gamma^{-4}\log^4\gamma,&\gamma=c/d\to\infty,\\
 \displaystyle (2/\gamma)e^{-8/\sqrt\gamma},&\gamma\to0^+ .
 \end{cases}
\]

**Computer-assisted.** These are outward-enlarged enclosures from [the certificate](checks/certified.txt).

| \(c/d\) | \((g-f_{\rm dyn})^{(6)}(0)/d^2\) | absolute error at most |
|---:|---:|---:|
| 0.25 | −0.000164466 | \(2\,10^{-10}\) |
| 0.5 | −0.007068334 | \(1\,10^{-9}\) |
| 1 | −0.06700679 | \(7\,10^{-9}\) |
| 2 | −0.19114099 | \(5\,10^{-9}\) |
| 3 | −0.222354903 | \(1\,10^{-9}\) |
| 4 | −0.208526697 | \(7\,10^{-10}\) |
| 5 | −0.182390564 | \(7\,10^{-10}\) |
| 10 | −0.082527402 | \(3\,10^{-10}\) |

For example the absolute effect at \(c/d=3\) is over 30 times that at HDR's \(c=1,d=2\) in density-scaled units. Run the [verifier](checks/certify.py) as explained in [certification.md](checks/certification.md). No high-cumulant fit is involved.

**Absolute slopes at \(c/d=3\), computer-assisted.** The paired values \(g^{(j)}(0)/d^2\) for \(j=2,3,4,5\) are \(-1.76252367,-3.96679352,-7.0422495,-11.596822\), each within \(4\,10^{-6}\). At order six the three predictions separate.

| Sixth derivative divided by \(d^2\) | Value within \(0.00008\) |
|:--|--:|
| Paired interval | −18.46269 |
| Stationary BFT as in HDR | −18.24034 |
| Fixed bare tilt from the dressed splice, (33) | −18.19587 |

The [absolute certificate](checks/absolute.md) uses a Taylor recursion and transposed odd dressing. The [saved enclosures](checks/absolute.txt) include the tail, quadrature error and error propagation between orders. The discrepancy relative to the BFT magnitude is between 1.21% and 1.23%. For a finite-interval comparison let \(S_X=({\cal F}_6-Xd)/(2Td^2)\). By (D3),
\[
 S_X=g^{(6)}(0)/d^2+\frac{1488}{\pi}(dT/X)^2+O((dT/X)^4)\qquad (c/d=3).
\]
Thus even the leading length correction can obscure the sign of the effect. Its magnitude equals the discrepancy at \(X/(dT)\) between 46 and 47. This is a scale comparison with the first term only. Using \((4S_{2X}-S_X)/3\) at the same time cancels that term.

**Finite field, computer-assisted and numerical.** At \(c/d=3,\lambda=\log 3\) the [finite-field certificate](checks/finite.md) gives \(g/d^2=-2.5813524\) within \(9\,10^{-8}\) and \((f_{\rm dyn}-g)/d^2>0.0006285\). Independent [direct numerical integration](checks/flow.md) gives gaps of about \(0.00105455\) (BFT) and \(0.00107357\) (fixed bare tilt at the dressed interface) in these units. The proof of the comparisons uses neither mesh extrapolation nor empirical fits.

**Independent quantum obstruction and a variance test.** In a separate junction experiment prepare two condensates with definite atom numbers. Then the ordered product of the [June proposal](https://arxiv.org/pdf/2606.20445) equals a single final count times a scalar, exactly. At unequal densities the paired and fixed-tilt prescriptions give **opposite** corrections to the stationary variance, (R3). If one side starts empty, the other cannot gain atoms. At large tilts toward such a gain the unrestricted stationary continuations violate this exact bound, (R4)–(R5). The paired prediction satisfies it. This counterexample concerns the indicated junction, with no assumption of quantum-classical equivalence. It does not by itself decide the small-field interval question.

**Mechanism, proved at Euler scale.** The net answer separates as
\[
 \frac{(g-f_{\rm dyn})^{(6)}(0)}{{\cal C}}=
 \underbrace{-360}_{\text{paired interval minus unpaired optimization}}
 +\underbrace{60}_{\text{unpaired optimization minus BFT}} .
\]
Both stationary calculations use the same biased zero-ray input. This distinction is detectable even without quench pairs in a separate microscopic control. At equilibrium occupied fraction \(1/3\) in a classical gas of equal hard rods, stationary BFT gives the opposite sign of the exact fourth derivative of the limiting particle-current generator, (M1). That statement concerns the particle current. It does not compare different quantum orderings.

## Argument and checks

**Shortest proof path.** Read items 1–4 below and item 8 for convergence after differentiation. Items 5–7 provide independent checks on the mechanism and the strict sign away from zero. Items 12–13 identify what can already be proved for microscopic initial probabilities and a precise auxiliary process. The remaining items are extensions. The [reproduction guide](checks/README.md) distinguishes rigorous enclosures from numerical checks.

**Method and endpoint log.** At the start (23:41 EST) I chose to contract the paired rate functional in GHD trajectory coordinates, keeping both preimages of an edge and varying their displacements. The target was the entire small-real-field slope and its first difference from HDR. The first derivation (23:42) found a cancellation for all three sign patterns of the partners at a single edge. I then changed to a two-end proof (23:44) to control the unbounded speeds directly. At 23:45 I switched the comparison to a residual at fixed integrated dressed charge to include the response of the fast modes. At 23:50 I separated the preparation and transfer fields to test the mechanism. At 00:02 I extended the interval proof to arbitrary real fields using invariant sets and triangular dressing in the sum and difference channels. At 00:10 I introduced a comparison that freezes the BFT sign partway along the tilt. At 00:23 I used the semicircle limit and Poisson convolution to study weak coupling. At 00:26 I reduced the finite problem to a single cutoff and at 00:29 centered the two density biases to resolve the first nonanalyticity. At 00:33 I constructed the backward field on the same trajectories as a check on the jump rule. At 00:37 I turned to the full weak-repulsion limit using an odd Hilbert transform with an unknown boundary. At 00:44 I added a phase-twist identity for the quantum ordering. At 00:45 I set out to derive the continuum law for sampled spectral cells with a specified transport rule, including taking the infinite separation limit first. At 00:59 I tested the stationary rules in the dilute limit. At 01:07 I separated the two fields across the diagonal and at 01:11 I began enclosing absolute cumulant slopes directly. At 01:18 I imposed the density constraint, including the vacuum event, on the original pair profiles. At 01:21 I chose a junction with definite initial numbers to remove the ordering ambiguity in an independent test. At 01:32 I used the exact hard-rod current as an independent check of the stationary approximation, then separated its two contributions in the LL case using independent fields. At 01:44 I set out to bound the discrepancy relative to the integrated susceptibility inside the actual swept interval, to test when the sixth-order onset would change. The interval endpoint stayed the same.

1. **[Homogeneous solution and cost](thermodynamics.md), (1)–(6).** The pair rate becomes a relative Bernoulli entropy times the density of available states. A half-plane factorization verifies the TBA solution, initial Poisson pressure and strictly positive quadratic coefficient of the holes.
2. **[Finite interval and slope](interval.md), (7)–(21).** The Jacobian of the trajectory coordinate cancels the density of states. Opposite rapidities have one common occupation function in that coordinate. Their four endpoints admit two interleavings. The integrated Bernoulli pressure is the maximum of two affine forms in the endpoints. Dressing each choice cancels the unknown displacements. A compact fixed-point argument supplies the reverse inequality, resolving the jump selection. The formula works for every ratio and every finite real field. Its fast-sector estimate yields the law above. Section 7 checks the return to the stationary pressure with a cubic power of \(X/T\) per length.
3. **[Stationary comparison](stationary.md), (22)–(30).** The BFT velocity zero moves as \(k=(\Gamma/M)(\lambda-\beta)+O(\lambda^2)\) during the tilt \(\beta\). Compute the error at the same integrated dressed charge and transpose a secant dressing. Its weight vanishes linearly at the origin because the paired solution has even final tilted filling. In the swept strip there are two powers from the fields, one from width, one from this weight and two from \(\chi\). The scaled integral is \(2\int_0^1 x^3(1+x^2)/2\,dx=5/12\). The moving-boundary proof of regularity gives ordinary derivatives through order six.
4. **[Counting protocol](protocol.md), (31)–(33).** The input is a one-time count. The [June proposal](https://arxiv.org/pdf/2606.20445) uses a bare sign in the log but a dressed sign for zero-ray reservoir selection. Applying that functional with the same bulk states gives \(f_{\rm fixed}-g={\cal C}\lambda^6/2+O(|\lambda|^7)\). The exact quantum rewriting involves a biased dyad or a symmetric insertion. At finite atom number the coefficients of the logs of the two products with the corresponding preparations agree after averaging over an initial phase twist, (O2). The difference of phase averages of log moduli at finite field is exactly a weighted count of zeros, (O3). The implications for fixed-phase quantum measurements are conditional.
5. **[Pair memory](memory.md), (34)–(39).** At fixed preparation bias \(\eta\) the excess integrated current variance predicted by the paired theory is **positive**, \({\cal C}\eta^4/6+O(|\eta|^5)\). The unequal-time kernel is given in (38). The two-field calculation (39) shows why inferring the sign of the interval correction from this variance alone fails. On setting the transfer bias equal to \(\eta\), the other terms reverse it.
6. **[Unpaired stationary control](unpaired.md).** Applying the macroscopic variational principle to the homogeneous stationary input gives \(U-g={\cal C}\lambda^6/2+O(|\lambda|^7)\). Thus using the same optimization theory on both sides gives a stationary excess over the interval generator. The coefficient differs from BFT's \(5/12\).
7. **[All fields](global-sign.md), (G1)–(G4).** Freezing the sign partway through the flow gives a monotone lower bound. Even freezing at the very beginning gives a strictly larger value than the paired slope. This proves the sign globally. The same strict sign holds for (33). Both stationary prescriptions are strictly below the stationary variational maximum (U4). The latter and (33) first differ at order 22 for this bias, (U6).
8. **[The cutoff and cumulant limits](cutoff.md), (D1)–(D3).** For any initial profile the separation of the two inner endpoints is dressed by an actual mean filling. Its velocity is monotone. There is only one crossing, and finite-ratio derivatives converge to the claimed slopes.
9. **[The coupling limits](coupling.md), (C1)–(C7).** At weak coupling the derivative of the velocity at zero and the response at the edge of the occupied rapidity range both enter. The proof treats them separately.
10. **[Direct saddle check](adjoint.md), (A1)–(A3).** The transported counting multipliers solve both boundary conditions and the original forward and backward equations under a controlled interpolation through the jumps. The [variance and third cumulant](low-orders.md) at every aspect ratio and the full free-pair answer give additional checks.
11. **[Full-field coupling limits](scaling.md), (S1)–(S10).** At fixed nonzero field, \(g/d^2\) scales as \(-\sqrt{\gamma}\) times a positive function of the field at weak coupling, and diverges as \(-(4/\pi)(e^\lambda-1)^2\log\gamma\) at strong coupling. The former function only needs one real root and a quadrature. See [independent numerical tests](checks/scaling.md).
12. **[Microscopic initial data](cell-law.md).** Given the exact finite-box overlaps, the full spectral probability law of Bethe data in independent periodic cells has rate (6), including the pairing constraint. The proof treats both number parities, the quantum-number lattice, the determinants and the rapidity tails.
13. **[Random transport theorem](cell-transport.md), (T1)–(T9).** Sample those exact cell probabilities, spread the atoms uniformly in their cells, and use the specified height dynamics. In this process the variational principle and the slope follow as theorems as the microscopic cell length and the number of cells per ballistic length both diverge. The answer holds with the ends separated first, and also if their separation in ballistic units tends to infinity arbitrarily slowly or quickly. Key inputs are a uniform exponential bound on fast atoms by insertion of Bethe pairs and the continuity of the height solution at every finite-rate limit.
14. **[Negative fields](dilute.md), (V1)–(V8).** In the original density convention the paired generator stays finite toward \(\lambda=-\infty\). Both stationary prescriptions eventually turn positive and their ordering reverses relative to small fields.
15. **[Independent preparation and transfer tilts](two-fields.md), (B1)–(B5).** The edge generator comes from a scalar extremum whose type changes at the diagonal. At fixed positive preparation bias the fifth transfer derivative jumps across this line even though the diagonal restriction is analytic.
16. **[Histograms and empty intervals](histograms.md), (H1)–(H6).** The increase per \(2T\) of the Euler cost at density \(\rho>0\) is initially \(-g(\log(\rho/d))\), with a positive kernel for its mixed density response. Imposing zero count directly gives the limiting value \(\langle v p(\ell_L)\rangle_+\). The approach to it has a logarithm. On the dense side \(g\sim-32\sqrt c\,(de^\lambda)^{3/2}/(9\pi)\).
17. **[The junction with definite numbers](junction.md), (R1)–(R6).** The variance comparison has [certified benchmarks](checks/variance.md). The vacuum obstruction at large positive transfer field follows from a support bound and needs no numerical calculation.
18. **[Response at any relative bias](response.md), (X1)–(X3).** The simultaneous small-field polynomial splits the interval correction into two contributions. For small positive preparation field \(\eta\), the discrepancy with BFT changes sign twice for positive transfer field \(\beta\) in a neighborhood of zero, near \(\beta/\eta=0.067\) and \(2.496\). A [rational calculation](checks/polynomials.txt) checks the leading polynomials and isolates their roots.
19. **[Microscopic hard-rod test](rods.md), (M1)–(M4).** Sorting free points reproduces the known rod rate. Its comparison with the actually evolving sign in the BFT equations gives distinct coefficients. It tests the distinction between a final velocity zero and a history of sign changes in a model with an independent microscopic solution.
20. **[When does fourth order return?](susceptibility.md), (Y1)–(Y6).** An error bound relative to the integrated susceptibility in the swept interval gives the exact small-field cancellation criterion for a wider class of initial rates. If \(\chi(k)\sim a_*|k|^p\), the BFT excess has power \(p+4\) and its ratio to the fixed-tilt excess tends to \((p+3)/(p+4)\). A crossover calculation gives the quartic contribution of a small constant term in \(\chi\). The actual condensate has \(p=2\) and ratio \(5/6\).

## What remains open

**Physical assumptions.** The proof uses the local paired quench-action large-deviation principle and noiseless GHD transport for real exponential weights. The initial periodic-cell spectral law and its consequences under the prescribed transport are proved separately. Its use for the unmeasured infinite gas still requires a dynamical assumption. The auxiliary random process does not include off-diagonal quantum matrix elements. Fixed-ratio Euler asymptotics of a quantum log generating function with an unspecified \(o(X)\) remainder alone would not justify taking \(X\to\infty\) first. The prediction uses the same ballistic principle on the boundary scale after subtracting the initial pressure. The direct edge solution and the two-edge estimate agree within this theory. A microscopic derivation of transport of these fluctuations, control of quantum corrections on that scale, and a general ordering theorem for the June observable remain open.

A sensitive independent test would keep the right preparation density at \(de^\eta\) and measure the unequal-time covariance (38) away from coincidence. It tests pair transport already in a second response. For a direct test of the original observable compare the time-linear sixth cumulant near \(c/d=3\) with both current prescriptions, accounting for the finite-interval tail (19).
