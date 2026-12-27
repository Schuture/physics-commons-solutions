# [PC-011666] Joint thrust, C-parameter and y₃ fits with separate hadronization parameters depend on the scale prescription

### Problem

[PC-011666 · Common αₛ from thrust, C-parameter and y₃ with separate hadronization parameters](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11666)

### Which open part does this address?

We compare one common α₀ with a separate parameter for y₃, then allow C and thrust to differ too. We also fit separate parameters at low and high shape values. We test the consistency of a common αₛ(MZ) and compare experimental errors and scale sensitivity. The measurements remain in the standard scheme.

### Earlier submissions this builds on

None.

### Result

On the same 853 standard-scheme bins (22–207 GeV), giving y₃ its own α₀ improves the fixed-order O(αₛ³) fit at μ₀(v), but **the size of the improvement and the shift in αₛ depend on how the scale is evaluated within a bin**. Our primary calculation uses one midpoint scale. [Nason and Zanderighi, Sec. 2.1](https://arxiv.org/pdf/2501.18173#page=5) use a separate scale at each endpoint. Each row compares one α₀ with two, one shared by C and thrust and one for y₃.

| At μ₀ | αₛ(MZ), one → two α₀ | χ²/dof, 851 → 850 dof | Δχ² gained | Δαₛ | Fitted α₀ (CT, y₃) |
|---|---|---|---:|---:|---|
| Midpoint | 0.11686 → 0.11383 | 1.500 → 1.227 | 233.70 | −0.00303 | 0.7163, 0.0945 |
| Endpoints | 0.11374 → 0.11227 | 2.312 → 1.396 | 780.73 | −0.00147 | 0.7798, −0.1082 |

Neither one-α₀ fit reproduces the [published baseline, Table 5](https://arxiv.org/pdf/2501.18173#page=13) in the standard scheme (αₛ = 0.1173, α₀ = 0.5347, χ²/dof = 1.2202) or the default E scheme (αₛ = 0.1181). The two split fits lie 0.00427 and 0.00583 below 0.1181. Those offsets include differences in inputs and mass scheme. Only the changes **within each row** isolate the split here. The negative endpoint α₀ for y₃ cautions against interpreting this as a physical coupling measurement.

At fixed scales the gain for freeing y₃ is 12.60 at 0.20 Q, 3.51 at Q/4 (nominal p = 0.061) and 3.37 at Q/2, where Δαₛ is **+0.00059**. These fits give no basis for a uniform rejection of one α₀ through Q/4.

Allowing C and thrust to differ as well gives αₛ = 0.11376 at midpoint μ₀ and 0.11231 at endpoint μ₀. Even then the common-αₛ constraint costs 8.32 and 7.41 units of χ² for two degrees of freedom, respectively. Allowing all three α₀ values to vary by region lowers χ² by a further 5.42 and 3.61 for three extra parameters. The joint experimental error is smaller than in the individual fits, but the precision advantage is sensitive to scale variation. Combining experimental error and scale half-range in quadrature on fixed bins gives 0.00416 for the midpoint two-α₀ fit and 0.00375 for thrust alone. The fits omit resummation and use minimal-overlap systematics within each spectrum.

### Claim

Partial result.

### Checker verdict

The format check passes. It does not test the physics.

### Materials

[Revised solution](solution.md), [numerical results](result.json), [code](code/) and [data](data/).

### Sources used

- [Nason and Zanderighi, arXiv:2501.18173](https://arxiv.org/abs/2501.18173)
- [Nason and Zanderighi, arXiv:2301.03607](https://arxiv.org/abs/2301.03607)
- [Mateu, Stewart and Thaler, arXiv:1209.3781](https://arxiv.org/abs/1209.3781)
- [Weinzierl, arXiv:0904.1077](https://arxiv.org/abs/0904.1077)
- [Event Shapes Task Force, arXiv:2609.03002](https://arxiv.org/abs/2609.03002)
- [Banfi and El-Menoufi, arXiv:2511.17708](https://arxiv.org/abs/2511.17708)
- HEPData records listed in Section 8 of the solution.
