# Second independent review (GPT-6.3 Astra, 2 hours, with Lean builds)

Verdict: pass. Lean build: ok, axioms check: True.

## Statement certified by the reviewer

For fixed m>=3, 2<=j<=2m-2 and fixed 1<=alpha<2, use the known centered Legendre source, independent uniform-start Gaussian station paths with increment variance 2(|t-s|/tau)^alpha, and independent tagged weak-light Poisson arrivals on one record. Optimize each scalar separately at zero with all nuisance derivatives, charging discards, first taking long-time liminf and limsup and then small delta. With lambda=R tau, L=min(1,1/lambda), d=delta^2, k=floor(j/2), h=ceil(k/2), I_j^[min(m,6)] ~order I_j ~order delta^(2j) lambda (lambda L)^(j mod 2) integral_0^L ds/(d^k+d^h L^alpha+d L^(2alpha)+s^alpha). Calibrated order delta^(2 ceil(j/2)) starts at lambda of order d^(-k/alpha). At that onset the least disjoint adaptive group bound is 2 if (1+alpha) floor(k/2)<=k, else 3. All tags, spatial access and classical feedback are allowed, with no quantum links between groups. The all-rate split formula and exact individual and uniform minima are certified in Theorem C of the report.

## Issues and fixes

| # | Severity | Issue | Requested fix |
|---|---|---|---|
| 1 | minor | The wording specifies independent configurations and uniform dilation marginals. The low-order cancellation needs independent fresh dilations as well. A common draw with Z=1 gives variance 275 N_0^2 for M=4. | Use iid dilations independent of the process and independent local randomization. Condition on the thinned base configurations, then factor the two finite differences. Fix 2 supplies the construction and proof. |
| 2 | minor | The increment-list argument needs an integer degree cap u. The phrase nonnegative u alone permits fractional values. | Write nonnegative integer u. The count of unit increments is then sl+u. All actual uses have this form. See fix 3. |
| 3 | minor | The pointwise comparison and its integration are valid but the summation over linked partners with different holomorphic extensions is compressed. An exchange with the tag-dependent change of measure could cost an extra factor of record length. | Use the common outside-variable envelope of fix 4, sum edge weights first, then normalize separately per target and integrate its single predictable reciprocal. |
| 4 | minor | The abstract and standalone summary leave key quantifiers implicit, including the lower degree, the onset qualifier, the path and risk conventions and the meaning of the later H symbol. | Use fix 5 and the certified statement. Specify all nuisance derivatives, group boundaries, charged discards, known support and centroid, fixed-parameter long exposure before small size, and orders up to constants. |
| 5 | minor | The calibrated comparison omits Tsang’s 2021 rigorous submodel theorem. The scalar SLD citation can be sharpened because Theorem 5.2 uses a full-vector condition. | Cite Tsang PRA 104, 052411, Theorem 1, alongside the earlier work and Suzuki et al. Theorem 5.3 for scalar nuisance estimation. Keep the direct finite-grid proof and identify the tracking power with Berry et al. Eq. 17. |
| 6 | minor | The arbitrary-outcome extension would benefit from an explicit jointly measurable history-density argument. The finite-dimensional proof does not require a regular conditional law for arbitrary transcript spaces. | Use the joint reference history measure and entrywise Radon–Nikodym construction in §1. The finite number of matrix entries and full rank at fixed size suffice. See fix 6. |
