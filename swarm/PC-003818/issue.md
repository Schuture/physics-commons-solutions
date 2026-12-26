# [PC-3818] Local path-deformation stability and benchmarks for coupled thermal bounce determinants

### Problem

[PC-3818 · Convergence and fluctuation determinants for coupled finite-temperature bounces](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3818)

### Which open part does this address?

This partial result gives local conditions for an alternating path update, tests failure modes and a preconditioner, and validates a numerical evaluation of the renormalized scalar determinant on curved two- and three-field bounces. The fields have canonical kinetic terms at a fixed temperature.

### Earlier results and scope of the contribution

[Blinov and Morrissey, arXiv:1310.4174, Appendix A](https://arxiv.org/pdf/1310.4174#page=16) already use scaling and the single negative mode to argue for minimality under path deformations. Theorem 1 identifies the Hessian after solving the tangential equation. It establishes invertibility of the tangential block and bounds the normal Schur complement below by the second radial min-max value, $S_\perp\ge\mu_2(\mathcal H) I$. This gives a step-size test for the linearized iteration.

[Ekstedt, arXiv:2104.11804](https://arxiv.org/pdf/2104.11804) is the closest prior work for Part B. It gives the coupled-scalar matrix Gel'fand–Yaglom method in three dimensions (Appendix B.1), translational zero-mode removal for two scalars (Sec. 5.2, Eq. 5.23) and any number (Appendix D, Eq. D.9), and a two-scalar numerical example (Sec. 6.4). Here we evaluate the same primed determinant using a differentiated solution column, include the additional $(\ell+1/2)^{-3}$ trace subtraction in the partial-wave sum and test the benchmarks against Fredholm and finite-difference calculations.

The earlier platform reference [Hua and Zhu, arXiv:2501.15236](https://arxiv.org/abs/2501.15236) treats field-dependent wave-function factors. This submission keeps the kinetic metric fixed.

### Result

For a regular O(3) bounce with a positive false-vacuum Hessian, one negative radial eigenvalue and a positive gap in the rest of the radial spectrum, the reduced normal Hessian is positive under the frame assumptions in Part A. On a symmetric discretization preserving these properties, an exact local tangential solve followed by one explicit normal step has a contracting linearization precisely for $0<\alpha<2/\lambda_{\max}(S_\perp)$. A Sobolev preconditioner controls the mesh dependence under the stated discretization assumptions.

The radial step bound applies to a different grid from the spline test. On 70 arc-length points $f=0.004$ gave a step 12.15 times the curvature estimate $(\Delta x)^2/(6\max|dx/dr|^2)$. The collapse is consistent with ordinary step-size instability. At 0.75 of the respective estimates the weighted profile error decreased on all 800 updates, from 0.277976 to 0.210233 on 70 points and from 0.277492 to 0.037515 on 25. The inner iteration reached its cap. Global basin selection and convergence of the moving spline iteration remain open.

For the two-field `M1_curved` benchmark the log absolute primed determinant ratio is 15.231900 at angular cutoff 140, with a tail estimate giving 15.231859. The scalar factor $|\det'\mathcal O/\det\mathcal O_f|^{-1/2}$ is approximately $4.92543\times10^{-4}$. The separate translational collective-coordinate factor is $(S_3/(2\pi T))^{3/2}$. The numerical tests cover moderate mass splittings. Large hierarchies and coupled thin walls require further validation.

### Claim

Partial result.

### Materials

The revised files include `solution.md`, `result.json`, `reproduce.sh`, the numerical routines and the generated tables. The two review checks can be run separately with `python3 spline_check.py` and `python3 zero_mode_check.py`.
