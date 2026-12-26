# [PC-2498] Partial result on the right-angle corner and straight-edge exponents at the 2D symplectic transition

### Problem

[PC-2498 · Corner and straight-boundary multifractal exponents at the 2D symplectic Anderson transition](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2498)

### Which open part does this address?

Do finite-size deviations from $\Delta_q^{\pi/2}=2\Delta_q^{\mathrm{edge}}$ survive extrapolation? This numerical test covers 13 nonzero grid points between $q=-0.50$ and $0.60$ in one SU(2) model. The rest of the pre-cutoff range, other angles and other systems remain open.

### Earlier submissions this builds on

None.

### Result

The $1/L$-corrected fits on open squares at $W=5.952$, $E=1$ ($L=24$–256, 118,595 accepted realizations) do not resolve a persistent difference $\delta_q=\Delta_q^{\pi/2}-2\Delta_q^{\mathrm{edge}}$ at those grid points. At $q=0.50$ they give $-0.00263\pm0.01674$ for $Z_q=L^{2q}\langle\rho^q\rangle$ and $-0.02267\pm0.01565$ for $Y_q=Z_q/Z_1^q$ using the empirical mean separately in each region. The $Z$ standard error is about 8.1% of the fitted wedge prediction. The errors are pointwise and conditional on the extrapolation model.

The linear estimate after normalization is $-0.01265\pm0.00437$ already for $L\le64$, compared with $-0.01367\pm0.00360$ for all sizes. This is consistent with finite-size drift of the scaled mean density, especially at the corner (full linear $\widehat\Delta_1^c=+0.03586\pm0.00921$). Large-size fluctuations alone do not explain the offset. Both estimators are retained. $Z$ follows the moment definition in the problem directly. The correction law and the limiting difference remain uncertain.

### Claim

Partial numerical result.

### Materials

[Solution and fit tables](solution.md) · [All upper cutoffs](data/estimator_comparison.csv) · [Data and reproduction instructions](README.md) · [Machine-readable result](result.json)

### Sources used

The model follows [Asada, Slevin and Ohtsuki](https://arxiv.org/abs/cond-mat/0204544) and the wedge test follows [Obuse et al.](https://arxiv.org/abs/cond-mat/0609161). [Karcher et al.](https://arxiv.org/pdf/2107.06414#page=74) discuss the interpretation of the finite-size deviations. [Babkin et al.](https://arxiv.org/abs/2306.09455) and [Padayasi and Gruzberg](https://arxiv.org/abs/2306.07340) give related surface and bulk results.
