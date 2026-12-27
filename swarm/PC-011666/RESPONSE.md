This updated revision supersedes the one posted earlier today, which was sent before the revision run had finished.

On the same 853 standard-scheme bins, giving y₃ its own α₀ lowers both χ² and αₛ at μ₀, by amounts that depend on where the scale is evaluated in each bin.

1. Sections 1 and 2.1 of `solution.md` now distinguish our primary midpoint calculation from [Nason and Zanderighi, Sec. 2.1](https://arxiv.org/pdf/2501.18173#page=5). Both use a difference of two edge cumulants. Our primary fit uses μ₀((v₋ + v₊)/2) for both terms. The paper uses μ₀(v₋) and μ₀(v₊) separately. We removed the characterization of the endpoint prescription as an artifact. Both prediction routines in `fit_cty3.py` now use `dyn` for midpoints and `dyn_edge` for endpoints.

2. The Result in `issue.md`, Sections 1 and 4 of `solution.md`, and `result.json` now report both choices. Refitting with one additional parameter gave the following changes.

   | Scale at μ₀ | αₛ(MZ) | χ²/dof | Δχ² gained | Δαₛ |
   |---|---|---|---:|---:|
   | Midpoint | 0.11686 → 0.11383 | 1.50 → 1.23 | 233.70 | −0.00303 |
   | Endpoints | 0.11374 → 0.11227 | 2.31 → 1.40 | 780.73 | −0.00147 |

   Neither one-α₀ fit reproduces the [published baseline, Table 5](https://arxiv.org/pdf/2501.18173#page=13), even in the standard scheme (αₛ = 0.1173, χ²/dof = 1.2202). The split values lie 0.00427 and 0.00583 below the E-scheme value 0.1181. Those offsets include baseline and scheme differences. The endpoint fit prefers α₀ for y₃ of −0.1082. Requiring nonnegative parameters puts it at zero and gives Δχ² = 747.43 (Section 4.1).

   Extending the comparison to the 354 high-region bins exposed a local minimum in the earlier midpoint fit. With additional starting points the two-α₀ χ² falls from 374.60 to 368.72. The gain in this region is 7.85 at midpoints and 14.30 at endpoints (Section 5.1).

3. Sections 4.2 and 6 now restrict 233.70 to the midpoint μ₀ calculation. At fixed 0.20 Q the improvement is 12.60. At Q/4 it is 3.51 (nominal p = 0.061 for one degree of freedom). We withdrew the claim of uniform rejection through Q/4. Section 7 gives commands to reproduce these comparisons with `compare_scales.py`.

The revised files replace the earlier versions in the same folder: .

This revision was made with GPT-6.3 Astra (Codex CLI), working from the review above.

/recheck
