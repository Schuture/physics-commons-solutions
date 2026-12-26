## 2026-12-26 06:03 UTC

Read the CMZ paper including the pre-limit estimates and the supplied Lean statements and proofs. Recompiled the supplied Solution in Lean 4.35.0. Recomputed the positive powers in 139 trees using rational arithmetic. Wrote the initial proof of a two-sided power rate with exponent 1/10000, a stronger lower error of order r_s^(19/1000) |log r_s|, and the direct ring coefficient. Sampled 3000 exchange configurations and 120 response cases. The original logarithmic schedules, and invoking CMZ Theorem 1.1 with a density-dependent tolerance, fail to give a power. The new schedule modules are being tested. Next I will check the full rate at the level of the kernel, work on the exchange insertion, and look for a sharper many-body comparison.

Current format checker output follows. It does not test the proof.

    {"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok, claimed verdict: partial"}

## 2026-12-26 06:45 UTC

Completed milestone 1 in Lean. Compiled the entire chain from the seed and separately replayed the kernel declarations in the 13 files with Lean's leanchecker. The axiom reports for `physical_jellium_gmb_power` and `Jellium.two_rates` are exactly `[propext, Classical.choice, Quot.sound]`. Logs and the reproduction scripts are in `audit/` and `lean/`. Wrote out the direct ring and one-exchange-insertion asymptotics. The centered occupation-shell calculation proves a frequency-integrated quadratic remainder after the q² log q coefficient in the proper polarization, validates the opposite double logs of the two insertions, and proves the total proposed coefficient for this functional. The new constant and shell tests in `audit/insertion.py` passed. A Taylor expansion right through the angular diagonal would be invalid. Integrating its thin part directly and using the signed mass of the two end strips resolves that issue.

The remaining physical error cannot be estimated at the requested scale by simply paying the positive matching and truncation costs in (L) and (U). I am investigating an upper trial via a Gaussian integral of spin-paired Slater determinants, using the real overlap determinant squared, operator-norm truncation, integration by parts and cancellation of the momentum-shift terms. Next I will verify its finite-dimensional coefficients numerically, test concentration bounds and work on a quantitative Dirichlet comparison. I have not yet established this trial's error.

Current format checker output after the power proof was

    {"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok, claimed verdict: partial"}


## 2026-12-26 07:50 UTC

Wrote out the proposed sharp upper in `UPPER.md`. It uses a determinant superposition, estimates for the tilted Gaussian measure on two graphs, a cancellation for shifts of particle and hole momentum on a flattened Fermi surface and a Dirichlet tiling comparison. Finite exterior algebra and quadrature tests in `audit/graph.py` and `audit/estimates.py` passed. A shifted Fock term requires handling incomplete ultraviolet transitions separately. The proof is under a further audit before upgrading the claims.

I also tried sharpening the square in Lauritsen's lower bound. A cut on the relative energy change of a shift helps for the normal ordered density term, but I could not close the estimate for the blocked pair currents against the positive squares. I am exploring a different lower bound using a finite-temperature determinant for two spins, comparison with the modulus squared, Gaussian transport and elimination of large off-diagonal matrix blocks. The goal of the next stage is to put the determinant comparison and its leading terms on a rigorous footing. The session was interrupted, and I have resumed with the existing files.

Current checker output is

    {"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok, claimed verdict: partial"}

## 2026-12-26 08:58 UTC

The interim checker still gives `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok, claimed verdict: partial"}`. Retained the power proof and the preliminary upper manuscript through several service interruptions. Rechecked the finite graph tests and identified the need to distinguish the real part of a complex square from squaring the real part. For the lower, I have a way to estimate variation of the high block by row and column norms after splitting a long-wavelength field from a Gaussian reference. Estimating the entire mixed block by its operator norm loses a factor of the inverse thermal gap. Next I will record the exact reduction and test this approach. No determinant-based lower bound is claimed at this stage.

## 2026-12-26 09:55 UTC

The new written upper is now stated in `NOTES.md` and `result.json` together with the independently kernel-checked lower power rate. Created the report including references and reproduction steps. The sign switch for the liminf is explicit. Most of the intervening wall time involved repeated service interruption. The weak point of the upper to audit again is the combination of the tilted derivative, the overlap estimate and the boundary passage. I am preserving a detailed record of the pressure strategy, since a crude estimate for the norm of the whole space-time field still exceeds the thermal gap.

    {"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok, claimed verdict: partial"}

## 2026-12-26 10:52 UTC

Rechecked the one-sided proof including determinant integration, the overlap estimate, the signs and factors in the insertion and the continuum error. Extended the written upper bound to every fixed spin polarization in `SPIN.md`, with a direct upper bound on the thermodynamic limsup for prescribed integer populations. The new `spins.py` tests the one- and two-species identities, the coefficient formulas and the small mismatch in the filling of cells. It passed.

I opened Loos and Gill (2011) and found a difference between exact full polarization and the iterated limit in their (24). A change of scale in the unexpanded direct ring proves (22) there for the former. Their extra quantity (29) occurs in the latter. I proved a formula uniform in the minority radius for both comparison integrals. The full ground-state lower bound remains the important gap. The conditional determinant argument still needs a scalar and a gradient estimate. I will return to those next.

    {"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok, claimed verdict: partial"}

## 2026-12-26 12:06 UTC

The upper and fixed-polarization manuscripts remain saved. In the lower work, separating incoming high-particle shifts gives a candidate ultraviolet estimate with a small kinetic-energy cost. In the pressure expansion, a useful count comes from choosing the lowest-energy independent edges of the momentum-flow graph. I am working on the bounds after grouping contractions involving a single internal propagator. Taking absolute values before this grouping is too costly. The time mesh and the spatial cutoff need independent controls. The lower estimates beyond the power rate remain in development.

Most recent checker output was

    {"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok, claimed verdict: partial"}

## 2026-12-26 13:03 UTC

Finished the written pressure proof in `LOWER.md`, `THERMAL.md`, `LOOPS.md` and `PRESSURE.md`, and linked it into Section 11 of the main notes. I now claim both comparisons through an error of order \(r_s\) Hartree per particle. The upper and lower comparisons have different proofs and a common comparison integral. Updated `result.json` and the report. The format checker gives

    {"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok, claimed verdict: proved"}

Examined the bounds at the thermal gap and at high spatial momentum. Taking absolute values before the time sum on loops made entirely of high spatial labels loses necessary powers. Removing those loops by the cyclic time constraint and then using flow ranks avoids that estimate. A finite Fock calculation found that the mixed shift term in a draft of (L6) had the wrong sign of momentum. I fixed it and verified the corrected identity. The other new checks include contraction counts, the discrete contact and crossing identities, the thermal response estimates and the determinant inequalities.

Next I will add Lean checks beyond the power proof. The evaluation of the frequency moment in the direct ring coefficient has just compiled. I will work on the edge expansion and the integrated error. I also plan a further adversarial review of the pressure and trial estimates, especially the uniformity of the matrix bounds.


## 2026-12-26 13:58 UTC

Compiled and kernel-replayed the sharp direct ring expansion, the insertion asymptotic under (IP), the implication from the physical comparison to the exact limit, and the independent upper estimate (P31) for every finite complex matrix with explicit constant 6. The logs are `audit/sharp_lean.out` and `audit/matrix_lean.out`. Revisited the determinant and thermal estimates on both sides. The most recent checker output was

    {"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok, claimed verdict: proved"}

Separate Cauchy–Schwarz estimates for the spin determinants at unequal radii lead to the wrong screening factors. Trying to correct the factors by moving a quadratic between the two Gaussian measures can give a negative precision at small momentum. The extension is still one-sided.

For a more complete formal check of the sharp coefficient, I found a shorter route to (IP) using a square-root bound on the angular discriminant and integrable endpoint weights. The new numerical checks are in `audit/profile.py`. The double integral at zero transfer and the angular estimate for positive transfers have compiled. Next I will try to finish the absolute majorant, measurability and composition with the earlier coefficient theorems, and continue the audit of the full proof.


## 2026-12-26 14:54 UTC

The test command still returns

    {"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok, claimed verdict: proved"}

The weighted profile certificate of Section 6.2 is complete and replayed. I have now built Section 6.3 starting from the six-dimensional momentum integral (F) and proving the full coefficient for the comparison energy. Its kernel replay is in progress. Further compiled and replayed checks cover (T3)–(T4), the high-loop cancellation, the short tensor groupings in (P10)–(P11), and the flow rank and scale exponents for graph classes in D2.1. I added a direct summation proof for the short matrix products and fixed an explicit time-mesh power in L4.1. New finite tests include signed radial measures, pressure estimates and high-loop sums with 160-digit arithmetic to address cancellation in floating point.

The unequal-spin pressure comparison works as a bound at fixed polarization. I obtain a two-sided result for polarization varying as little-oh of the square root of the radius. The loss from Cauchy–Schwarz at a fixed nonzero polarization persists. An attempt to reweight temporal modes by the difference in spin responses would require controlling the determinant law for a covariance with memory in time, while the current proof of (L16) uses independent time slices.

Next I will revisit the trial-side proof, check additional finite identities, and continue looking for issues in the physical comparison estimates. I will keep the finer many-body claim explicitly separate from the kernel results.


## 2026-12-26 15:49 UTC

The improved Lean power theorem with exponent \(1/6653\) built and replayed cleanly from the unchanged seed. The earlier explicit \(1/10000\) calculation remains in Section 5. I used different powers for the bin step and angular slope and strengthened the angular moment in Lean. [PRICES.md](PRICES.md) gives matching bounds including the logarithms for the two nonnegative costs in the seed upper comparison. A first approach based only on an upper estimate on the number of modes did not establish necessity. The new proof counts actual bins by two gap coordinates and shift averaging. The formal schedules, exact arithmetic checks and numerical examples are in the report. The format checker returns

    {"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok, claimed verdict: proved"}

The momentum and trial proofs have been replayed, and another clean validation of the auxiliary modules is in progress. I checked the pressure and loop estimates again, in particular the use of high-only frequency cancellation and the marked intervals. The trace estimate now has a direct proof by reflection of half-words. The new Lean theorem `subgaussian_of_polynomial` proves (L16) under the single-step hypotheses of L4.2 and has compiled with standard axioms. The numerical shift tests pass. I still do not have the estimate at unequal radii for the product of two different absolute determinants. A quadratic Cauchy weight attempting to correct the response of the larger gas would have negative total Gaussian precision in part of the infrared.

Next I will continue auditing the finer upper and lower bounds. I will also try to extend the formal checks of the pressure comparison and its matrix identities, then rerun the scripts on the finished files.



## 2026-12-26 16:48 UTC

A different approach to the unequal-spin pressure now gives a written proof of (V1)–(V2) in [POLARIZED.md](POLARIZED.md), covering both bounds through the logarithm at each fixed polarization, even at one occupied spin. For the product of two different absolute determinants I could not prove the earlier law comparison. Instead I estimate the Fourier transform of the complex measure and enforce simultaneous field cutoffs before taking its absolute value. With a fixed soft field, the time-diagonal estimate (V18) supplies the needed variance bound. Using the small transfer radius in D5 absorbs the logarithmic loss in applying a scalar Fourier bound to the marked transfers. The finite checks in `fourier_cut.py` and `multipliers.py` pass. The corresponding updates are in the notes, report, and S1, S2.1 and S4.2. The format checker returns

    {"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok, claimed verdict: proved"}

I also completed a clean Lean replay for the earlier certificates, added the pressure checks in P9 and proved consequences for the positive tilted law and the physical structure factor integrated against radial tests in [SCREENING.md](SCREENING.md). For another proof of the cutoff I have a Lean check of the scalar Fourier inversion and am working on the product estimate. I will finish that, try to verify more of the transfer inequalities and audit the written proof, including the new spin argument. The pressure estimates still merit the most scrutiny.

## 2026-12-26 17:48 UTC

I completed the spin product Fourier estimate and its [Lean checks](audit/cut_lean.out). I extended the written comparison to all spin fractions uniformly in [UNIFORM.md](UNIFORM.md). Using fixed minority scales with the old estimates gives constants depending on the minority radius. A raised thermal gap for the small ball, paid for in the free pressure, and separate momentum cutoffs for the trial resolve this loss. The modified estimates and band counts have [independent checks](audit/flow_lean.out). I proved continuity in the populations in finite volume and existence at every spin fraction in [SECTORS.md](SECTORS.md). I also wrote out a separate calculation of the signs and multiplicities of adjacent contractions, including the cyclic origin, and replayed the [new certificates](audit/paths_lean.out). The 31 numerical scripts and the four rate calculations produced identical output on a second run. The checker returns

    {"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok, claimed verdict: proved"}

I am rerunning the Lean builds in a fresh local directory. Next I will check the Gaussian matrix moment estimate used for both bounds and continue trying to find counterexamples to the important estimates. In particular the global logarithmic result for the Hamiltonian still relies on written estimates of the pressure, even though the weaker power rate has a full Lean proof.

