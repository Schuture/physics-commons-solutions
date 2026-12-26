# PC-007460 · Winding tachyon condensation on compact flat three-manifolds

[Physics Commons problem PC-7460](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7460) · **Partial result**

### Result

For type II strings on $(T^2\times S^1)/\mathbb Z_N$ with $N=2,3,4,6$, the isolated untwisted winding perturbation for $s_3=1$ at the covering radius $R=\sqrt{\alpha'}$ gives an $\mathcal N=(1,1)$ sine-Gordon model with a massive circle sector.

For twisted modes we study particular Class I $\mathcal N=(2,2)$ gauged linear sigma models (GLSMs) with one extra flat direction and their Landau–Ginzburg (LG) mirrors. Here $W_0$ is the undeformed torus polynomial, $a$ its mirror parameter for the Kähler modulus, and $u_{\rm tw}$ the variable specified in §4.1. We consider the transverse LG fields at fixed $\mu=e^{-Y_P/N}\ne0$ and generic nonsingular $a\ne0$.

* For $s_g=1$ with $N=3,4,6$, or either lift with $N=2$, the specified linear deformation $W_0+\mu u_{\rm tw}$ has only massive critical points.
* For $s_g=0$, $s_3=1$, $N=3,4,6$, in the leading winding window $\sqrt N<R/\sqrt{\alpha'}<\sqrt{2N}$, **the tuned GLSM with mirror $W_0+\mu u_{\rm tw}^{N-1}$** has massive critical points and a branch with minimal-model sector $\hat c=c/3=1-2/[N(N-1)]$. In this GLSM the branch carries a free discrete identification involving the circle. The first-order tachyon class alone does not fix this branch. Other representatives of the same class can give different infrared phases if one omits the higher-order terms induced by a change of fields.

For example, at $N=3$, $u_1u_2\equiv-3u_3^2/a$ modulo the derivatives of $W_0$. At $a=1$ or $2$, $W_0+\mu(u_3^2/2-a u_1u_2/6)$ has eight nondegenerate critical points. The tuned $W_0+\mu u_3^2$ has four simple points and one degenerate point of multiplicity four. These are counts before the finite mirror quotient.

### What remains open

The physical prescription for extending the leading tachyon to finite coupling, including its second-order contact terms, remains open. The subleading staircase in §4.3 also assumes a specified polynomial. We do not determine the full dynamical metric and dilaton, twisted marginal flows at threshold or a Class II GLSM with the fixed-point grading.

### Reading and reproducing the result

[The solution](solution.md) gives the spectrum and currents in §§1–2, the untwisted flow in §3, the GLSM and mirror in §§4.1–4.2, and the comparison of representatives of the same first-order class in §4.3. The [report](report.md) includes an independent check of the counts by elimination. See §§5–6 for Class II and remaining assumptions.

From this folder with Python 3, NumPy and SymPy, run

```bash
python3 -B verify_family_b.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -B verify_pc007460.py
```

The first command uses only SymPy and the standard library. It checks the representative comparison using exact polynomials. The second includes those checks and writes [verify_results.json](verify_results.json). Neither command needs network access.
