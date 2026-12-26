# PC-004192 · Coupled four-point bootstrap

[Solution](solution.md) · [Revised issue text](issue.md) · [Result](result.json) · [Review response](RESPONSE.md)

## Scope

Set $x^2=8\pi G M^2/g_{\rm YM}^2$ and measure masses in units of $M$. Section 4 gives a **partial dual obstruction**. In the specified reduced system with nonempty data, each valid finite-truncation functional allows arbitrarily large $x$. This statement concerns a fixed functional, including the specified matrix positivity conditions. It does not construct amplitudes at large $x$.

The argument requires **$c_{\rm EFT}/g_{\rm YM}^2$ independent of $x$**. This includes eliminating free EFT coefficients, fixing coefficients in absolute units at fixed $M$ and $g_{\rm YM}^2$, or fixing them in units of $g_{\rm YM}^2$. Fixing double-trace ratios $g^{(2)}/(8\pi G)$ is **excluded**. With such ratios held fixed the normalized EFT term can be $A+B x^2$, so the coefficient that matters is $c_G+B$.

The basic Corollary excludes the extra $k=0$ crossing rule $X_0$ between $ghgh(+-)$ and $gghh(+-)$. The inequality $2h_K+h_X\ge0$ alone does not fix the sign of $h_K$. **Section 4.2** gives a separate proof of $c_G\ge0$ for the two specified shifts, provided $X_0$ adds no pole and the $gg$ and $hh$ diagonals are unchanged. It uses the combined transform and singlet positivity. Deriving the full physical crossing kernel and determining the sign in that extension remain open (Section 8, item 4).

## Check of the excluded normalization

Section 4.1 uses only four-gluon moments at $k\ge2$, $k+r\le4$ for $D=10$, $SO(32)$. With **both** sets of ratios $g^{(1)}/Y$ and $g^{(2)}/H$ fixed to heterotic values ($Y=g_{\rm YM}^2$, $H=8\pi G$), the displayed integer combination gives $x^2<0.41361045$. This conditional inequality does not assume that the full amplitude is heterotic. It certifies one bound with those inputs, without asserting optimality.

Run `python3 fixed_ratio_certificate.py` with SymPy to regenerate [the exact checks](fixed_ratio_certificate.json). The calculation checks continuous mass and the full allowed spin range. It needs no solver.

## Reproduction

Section 9 of [solution.md](solution.md) gives the full command sequence. Run it from this folder. The analytic proof is in Section 4. Numerical tests of identities and sampled optimizations have separate roles. The latter include out-of-sample violations and are not continuum certificates.

### Rechecking the review points

For a read-only check of the supplied artifacts, run `python3 audit_fixed_ratio.py`. This uses only the Python standard library. It reads the multipliers from the published table, checks them against the JSON, reconstructs the sign tests from the Gegenbauer recurrence and checks the low-energy quotient independently.

To regenerate the certificates, run these two scripts with Python 3 and SymPy (which uses mpmath). Both can run before any optimization.

```bash
python3 fixed_ratio_certificate.py
python3 prove_nogo.py
```

The first checks the integer multipliers in Section 4.1, including the low spins, the polynomial tails and the rational enclosure of the ratio. The second checks the color and crossing identities in Section 4.2. In [nogo_certificates.json](nogo_certificates.json) the contractions under `singlet_plus_odd` must be $(0,0,0,1)$ and `two_shift_check.trace_identity_residual` must be zero. The Bessel integration tests in this second script use finite precision.

### Full reproduction

The tested environment was Python 3.10.19 with the direct dependencies in [requirements.txt](requirements.txt). Install these with `python3 -m pip install -r requirements.txt` in a clean environment if needed. The six data-generating scripts overwrite their outputs in place. The audit is read-only. The calculation uses one thread and no external data or commercial solvers. The optimization requires CVXPY and CLARABEL. The other scripts can run without them, including `verify_certificates.py` on the supplied vectors. Use standard Python settings with assertions enabled.

The historical filename `dual_certs.npz` refers to sampled floating-point candidates. Check [verification_report.json](verification_report.json) alongside [bootstrap_results.json](bootstrap_results.json) for the minimum weight or eigenvalue on a second grid and the equality errors. Some finite programs have low-accuracy statuses or reach the cutting-plane cap. Run `python3 verify_certificates.py --series` to re-evaluate the four reported gluon Bessel minima with a 70-digit series using the supplied report and vectors. These files have no role in the order-four sign certificate.
