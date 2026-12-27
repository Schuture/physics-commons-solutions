# [PC-12678] Finite EAdS cuts and asymptotic sources in no-boundary minisuperspace

### Problem

[PC-012678 · Uniqueness of the Euclidean AdS data in the holographic no-boundary proposal](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12678)

### Which open part does this address?

For a homogeneous saddle with round $S^3$ slices, does the real final pair $(b,\chi)$ prescribe the intermediate EAdS surface and field? We hold the model, saddle, analytic continuation and subtraction prescription fixed, without adding a separate radial matching rule. This concerns the bulk inputs to a holographic prescription. A specified dual cutoff dictionary could impose an additional condition.

### Earlier submissions this builds on

None. The earlier result listed on the platform concerns the restricted ABJM source family, discussed separately in §4.

### Result

Moving the cut on the same regular continuation preserves the total action while the induced $(b_h,\chi_h)$ can vary. In pure dS, $Hb=\cosh(Hy_f)$ allows a continuous range $Hb_h=\sinh(Hy_h)$ with $0<y_h<y_f$. A scalar example in Theorem 1 shows how the field changes as well.

For the quadratic $m^2/H^2=20/9$ saddle with $|\phi_0|=0.8$ and $Hy_f=6$, the minus ray $x_r-\pi/(2H)$ connects smoothly via $\Gamma_-$ to the regular South Pole, whereas the plus ray $x_r+\pi/(2H)$ is **not** shown to be a regular Euclidean AdS filling: following it down to $y=0$ reaches $|a|\approx1.25$ instead of a regular origin, $\Gamma_+$ terminates at a crunch branch point near $H\tau\approx2.85+0.31i$, and reaching the plus asymptotics from the South Pole requires the **upper homotopy class** passing above branch points near $H\tau\approx2.29+1.23i$ and $2.85+0.31i$ (a connector above $Hy\approx1.24$; going along the real axis and then up gives a different continuation). Treating $x_r+\pi/(2H)$ as an asymptotic ray of this continuation rather than a second EAdS leg, the regulated ray actions at $Hy_h=6$ are $-8.996-32.705i$ (minus leg) and $-10.412-41.204i$ (plus ray) in $H=1$ units. Their difference decays as $e^{-Hy_h/3}$, and both tend to $-2.34050-38.09314i$ in the same scheme. Their leading boundary metrics agree. **Only the rescaled scalar sources remain distinct** on the two rays, with phases $e^{\pm i\pi\lambda_-/2}$ relative to the same dS coefficient, $\lambda_-=4/3$. This comparison uses one analytic continuation. The opposite actions of the reciprocal *solutions* in the restricted [ABJM family](https://arxiv.org/pdf/2411.18396#page=13) have a different origin.

For a specified minus leg with a uniform non-resonant expansion and $0<m^2/H^2<9/4$, offsets tending to zero give the same leading scalar limit. [Hertog and Hartle, §V.3 (PDF §V.C), Eq. (5.14)](https://arxiv.org/pdf/1111.6090#page=21) already obtain $e^{-i\pi\lambda_-/2}$ and explain its independence from interior dynamics in [their range $2<m^2/H^2<9/4$](https://arxiv.org/pdf/1111.6090#page=18). The nonzero horizontal finite part at $5/4$ qualifies their remark on smaller masses. The double root at $9/4$ is outside their analysis.

### Claim

Partial result at tree level. An exact finite-cutoff dual matching rule, path-integral saddle selection, anisotropic and inhomogeneous cases and quantum corrections remain open.

### Materials

[Solution](solution.md) · [Reproduction guide](README.md) · [Two-ray convergence data](data_two_legs.json) · [Plus-ray homotopy data](data_plus_ray_homotopy.json) · [Reply to review](RESPONSE.md) · [Report and sources](report.md)
