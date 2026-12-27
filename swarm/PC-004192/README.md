# PC-004192 · Coupled four-point bootstrap

[Solution](solution.md) · [Revised issue text](ISSUE.md) · [Result](result.json) · [Review response](RESPONSE.md)

## Scope

Set $x^2=8\pi G M^2/g_{\rm YM}^2$ and measure masses in units of $M$. Section 4 gives a **partial dual obstruction** in the specified reduced system:

* **Collective obstruction with explicit mixed kernels (Section 4.3, Theorem 4, Corollary 2, and Proposition 1).** When the mixed $gggh$ pole row is absent ($C=0$), grows as $m^r$ ($r>0$) relative to the $O(1)$ diagonals (including the $k=-1$ $gggh$ pole contour of Section 2.2, giving $c_{\rm mix}=0$ and $C=0$), or has an explicit scale-matched $O(1)$ total limit $W_{\rm mix}(b)=P(b)+\int_{(0,1]}\Phi(bp)\,d\mu_{\rm mix}(p)$ with $c_{\rm mix}=\alpha_{\rm mix}\int_{(0,1]}p^{-2}\,d\mu_{\rm mix}(p)$ (covering both any continuous $\Phi(z)\to0$ with $z\Phi(z)\in L^1(0,\infty)$ and $\kappa_\Phi=\int_0^\infty z\Phi(z)\,dz\ne0$ and any finite multi-harmonic sum $\Phi(z)=\sum_j w_j z^{q_j} g_{\nu+q_j}(z)$ with $\kappa_\Phi\ne0$ for real $D>4$), every admissible finite-truncation dual functional obeys the **uniform bound** $|c_{\rm mix}|\le C_\Phi c_G$ (without $X_0$, under Section 4.2's two shifts, and under Proposition 1's non-pointwise spinning-$X_0$ shifts for $A\ge\frac12$; for a single harmonic in $D=10$, $C_{10,0}=\frac{\sqrt{2}}{2}|\alpha_{\rm mix}/w_0|$ and $C_{10,1}=\frac{15\sqrt{2}}{128}|\alpha_{\rm mix}/w_0|$). Whenever the simultaneous dual-allowed set contains some $x_*\ge0$ ($x_*=0$ for free EFT data), **all admissible functionals taken together** allow every $x\ge\max(x_*,C-x_*)$ and yield no finite upper bound on $x^2$.
* **Unspecified or degenerate mixed kernels.** Under only the qualitative detection hypothesis ($W_{\rm mix}\equiv0\Rightarrow c_{\rm mix}=0$) without scale matching (or when $\kappa_\Phi=0$), the basic Corollary gives a single-functional obstruction and whether all admissible functionals taken together allow arbitrarily large $x$ remains open. Section 4.3 constructs explicit $D=10$, $SO(N)$ impact-parameter counterexamples with $|c_{\rm mix}|/c_G\propto 1/p_0\to\infty$ ($\approx0.251106/p_0$ for $SO(32)$, scale-mismatched) and $|c_{\rm mix}|/c_G\propto\ln(1/p_0)\to\infty$ (degenerate $\kappa_\Phi=0$).
* **EFT normalization.** The argument requires **$c_{\rm EFT}/g_{\rm YM}^2$ independent of $x$**. This includes eliminating free EFT coefficients, fixing coefficients in absolute units at fixed $M$ and $g_{\rm YM}^2$, or fixing them in units of $g_{\rm YM}^2$. Fixing double-trace ratios $g^{(2)}/(8\pi G)$ is **excluded**. With such ratios held fixed the normalized EFT term can be $A+B x^2$, so the coefficient that matters is $c_G+B$.
* **Crossing.** The basic Theorems 2–3 exclude the extra $k=0$ crossing rule $X_0$ between $ghgh(+-)$ and $gghh(+-)$. The inequality $2h_K+h_X\ge0$ alone does not fix the sign of $h_K$. **Section 4.2** proves $c_G\ge0$ for the two specified shifts, provided $X_0$ adds no pole and the $gg$ and $hh$ diagonals are unchanged; Section 4.3 extends $|c_{\rm mix}|\le C_\Phi c_G$ to that two-shift system (Theorem 4) and further to non-pointwise spinning $X_0$ kernels $S_{12}=-\alpha\tilde h_X$ above the sharp threshold $A=\frac{|\alpha|\sqrt{n_V\omega}|\kappa_{\Psi_X}|}{D-4}\ge\frac12$ with zero loss in $C_\Phi$, while exhibiting explicit $c_G<0$ counterexamples for $0<A<\frac12$ (Proposition 1). Deriving the full physical crossing kernel and determining the sign in that extension remain open (Section 8, item 4). Neither result constructs primal amplitudes at large $x$.

## Check of the excluded normalization

Section 4.1 uses only four-gluon moments at $k\ge2$, $k+r\le4$ for $D=10$, $SO(32)$. With **both** sets of ratios $g^{(1)}/Y$ and $g^{(2)}/H$ fixed to heterotic values ($Y=g_{\rm YM}^2$, $H=8\pi G$), the displayed integer combination gives $x^2<0.41361045$. This conditional inequality does not assume that the full amplitude is heterotic. It certifies one bound with those inputs, without asserting optimality.

Run `python3 fixed_ratio_certificate.py` with SymPy to regenerate [the exact checks](fixed_ratio_certificate.json). The calculation checks continuous mass and the full allowed spin range. It needs no solver.

## Reproduction

Section 9 of [solution.md](solution.md) gives the full command sequence. Run it from this folder. The analytic proofs are in Section 4. Numerical tests of identities and sampled optimizations have separate roles. The latter include out-of-sample violations and are not continuum certificates.

### Rechecking the review points

For read-only checks of the supplied artifacts using only the Python standard library, run `python3 audit_fixed_ratio.py` (Section 4.1) and `python3 audit_nogo.py` (Sections 4, 4.2, and 4.3). The first reads the multipliers from the published table, checks them against the JSON, reconstructs the sign tests from the Gegenbauer recurrence and checks the low-energy quotient independently. The second independently checks the exact rational $SO(N)$/$E_8$ color inversions, the Section 4.2 two-shift identity, the exact rational $2C_{D,q}^2$ constants, multi-harmonic Laplace–Bessel and Green–Bessel integrals, and the $D=10$ scale-mismatched counterexample.

To regenerate the certificates, run these two scripts with Python 3 and SymPy (which uses mpmath). Both can run before any optimization.

```bash
python3 fixed_ratio_certificate.py
python3 prove_nogo.py
```

The first checks the integer multipliers in Section 4.1, including the low spins, the polynomial tails and the rational enclosure of the ratio. The second checks the color, crossing, spinning-$X_0$, AM–GM, collective-ray, and $gggh$ pole-residue/kinematic identities in Section 4, together with 40-digit samples of the Green–Bessel identity, the Laplace–Bessel hypergeometric identity for Theorem 4, and the Section 4.3 sharpness counterexamples. In [nogo_certificates.json](nogo_certificates.json), the contractions under `singlet_plus_odd` must be $(0,0,0,1)$, `two_shift_check.trace_identity_residual` and the algebraic residuals under `uniform_mixed_bound` and `spinning_x0_extension` must be zero, `uniform_mixed_bound.laplace_bessel_max_err_q0_to_q3` must be below $10^{-32}$, and the 40-digit counterexample residuals (`h0_equals_g4_sq_max_err`, `F_antiderivative_max_err`, `A_lt_half_w_eq_transform_max_err`) must be below $10^{-35}$.

### Full reproduction

The tested environment was Python 3.10.19 with the direct dependencies in [requirements.txt](requirements.txt). Install these with `python3 -m pip install -r requirements.txt` in a clean environment if needed. The six data-generating scripts overwrite their outputs in place. The audit is read-only. The calculation uses one thread and no external data or commercial solvers. The optimization requires CVXPY and CLARABEL. The other scripts can run without them, including `verify_certificates.py` on the supplied vectors. Use standard Python settings with assertions enabled.

The historical filename `dual_certs.npz` refers to sampled floating-point candidates. Check [verification_report.json](verification_report.json) alongside [bootstrap_results.json](bootstrap_results.json) for the minimum weight or eigenvalue on a second grid and the equality errors. Some finite programs have low-accuracy statuses or reach the cutting-plane cap. Run `python3 verify_certificates.py --series` to re-evaluate the four reported gluon Bessel minima with a 70-digit series using the supplied report and vectors. These files have no role in the analytic proofs in Section 4.
