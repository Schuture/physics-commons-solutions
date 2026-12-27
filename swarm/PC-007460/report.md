# PC-007460 revision report

## Result and limitations

The result is partial. The isolated untwisted perturbation at $R=\sqrt{\alpha'}$ with $s_3=1$ gives a massive sine-Gordon circle sector. For the specified Class I linear mirror perturbations, the transverse critical points are massive at generic nonsingular $a\ne0$.

For Class I with $(s_g,s_3)=(0,1)$, $N=3,4,6$, and $\sqrt N<R/\sqrt{\alpha'}<\sqrt{2N}$, the branch with $\hat c=1-2/[N(N-1)]$ belongs to the **tuned** GLSM with mirror $W_0+\mu u_{\rm tw}^{N-1}$. The alternative $W_{\rm tun}-\mu\partial_{u_{\rm tw}}W_0/(2N)$ has the same first-order class and different finite critical points. At $N=3$, $a=1,2$ it gives eight simple points, including the origin. The tuned origin has multiplicity four. All counts concern the transverse polynomial at fixed nonzero $\mu$, before the finite quotient.

For $N=4,6$ the alternative makes the two fields other than $u_{\rm tw}$ massive at the origin. There the local $\hat c$ falls from $5/6$ to $1/3$ and from $14/15$ to $3/5$, respectively. These comparisons establish an ambiguity in extending the first-order class to finite LG potentials. We do not derive a microscopic GLSM for the alternative. The physical contact terms, the full dynamical metric and dilaton, the twisted flows at marginality and the Class II graded GLSM remain open. The solution does not infer real-time string evolution.

## Reproduction

Run from the directory containing the scripts. The checks use one CPU core and require no network access. The versions used were Python 3.10.19, NumPy 2.2.6 and SymPy 1.14.0. Leave Python assertions enabled.

```bash
python3 -B verify_family_b.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -B verify_pc007460.py
```

The first script requires only SymPy beyond the standard library. It prints a JSON record of the exact polynomial checks. The second writes [verify_results.json](verify_results.json) with the same record under `family_b_representatives`, alongside the original classes of checks. The polynomial counts have no numerical tolerance. The Newton and modular residuals are floating-point comparisons. The format checker is separate and does not check physics.

## Independent check of the critical-point counts

This gives a pencil-and-paper check of the gradient-ideal computation in [§4.3 of the solution](solution.md). Put $t=u_{\rm tw}$ and let $v,w$ be the other variables in order. The exponents $(N,p,q)$ are $(3,3,3),(4,4,2),(6,3,2)$. By the invertible rescaling $u_j\mapsto\mu^{N/d_j}u_j$ take $\mu=1$. Write
$$W=t^N+b t^{N-1}+v^p+w^q+a(t-c)vw.$$
The tuned choice is $(b,c)=(1,0)$ and the alternative is $(1/2,1/(2N))$.

On the axis $v=w=0$ the derivative is $t^{N-2}(Nt+(N-1)b)$. The nonzero root is simple in all three variables because the other Hessian block has determinant $-a^2(t-c)^2$. At the alternative origin this block remains invertible, giving multiplicity $N-2$. At the tuned origin the lowest-weight part $t^{N-1}+v^p+w^q$ is isolated and gives multiplicity $(N-2)(p-1)(q-1)$. The exact local quotient dimensions are checked directly by the script.

Off the axis, $s=t-c\ne0$. The two transverse equations give
$$
 w=-\frac{p v^{p-1}}{as},\qquad
 v^L=K s^q,\qquad L=(p-1)(q-1)-1,\qquad K=\frac{(-1)^q a^q}{q p^{q-1}}.
$$
There are exactly $L$ pairs for each $t$, with transverse Hessian determinant $L a^2s^2$. Since $p/L$ is integral and $pq=NL$, the reduced polynomial is $t^N+b t^{N-1}+\delta s^N$ with $\delta=-(p/N)K^{p/L}$.

| $N$ | $L$ | $\delta$ at $a=1$ | $\delta$ at $a=2$ | Tuned origin length + other simple points | Alternative origin length + other simple points |
|---|---|---|---|---|---|
| 3 | 3 | $1/27$ | $8/27$ | $4+4$ | $1+7$ |
| 4 | 2 | $-1/64$ | $-1/4$ | $6+3$ | $2+7$ |
| 6 | 1 | $-1/432$ | $-4/27$ | $8+2$ | $4+6$ |

For the tuned choice there is one nonzero root of the reduced derivative, $t=-(N-1)/[N(1+\delta)]$. For the alternative, divide the derivative by $Ns^{N-1}$ and set $z=t/s$. The equation becomes
$$
 P(z)=z^{N-2}(Nz-(N-1))+\delta=0,\qquad
 P'(z)=(N-1)z^{N-3}(Nz-(N-2)).
$$
None of the tabulated $\delta$ values is $0,-1$ or $((N-2)/N)^{N-2}$ for its row. Consequently $z=0,1$ are excluded and $P$ has no multiple roots. The change of variable is invertible there. The nonzero transverse Hessian block and simple reduced roots make every off-axis point simple. Adding the nonzero axial point gives $1+L$ other simple points for the tuned model and $1+L(N-1)$ for the alternative. This also checks that the alternative has no displaced degenerate point in any of these examples.

## Sources and tools

* The problem statement, posted issue, numbered review and original solution, code and data for PC-007460. The reviewer supplied the normalized cubic example.
* [Acharya et al., arXiv:2010.02933](https://arxiv.org/abs/2010.02933) for the spectrum, spin structures, grading and open question.
* [David, Gutperle, Headrick and Minwalla, hep-th/0111212](https://arxiv.org/abs/hep-th/0111212) for the cylinder and Liouville interpretation.
* [Vafa, hep-th/0111051](https://arxiv.org/abs/hep-th/0111051) and [Hori and Vafa, hep-th/0002222](https://arxiv.org/abs/hep-th/0002222) for compact mirrors and the hypersurface prescription.
* [Witten, hep-th/9304026](https://arxiv.org/abs/hep-th/9304026) for the LG central-charge formula.
* [Bajnok et al., hep-th/0309120](https://arxiv.org/abs/hep-th/0309120) and [Hegedűs, arXiv:0710.2417](https://arxiv.org/abs/0710.2417) for the supersymmetric sine-Gordon perturbation and mass convention.
* Python, SymPy, NumPy and the supplied format checker. The comparison of the two polynomials uses direct algebra and the included scripts.
* Document and code checks used markdown-it-py, [KaTeX 0.16.22](https://www.npmjs.com/package/katex/v/0.16.22), Chromium via Playwright and Ruff. These tools are optional for reproducing the calculations.
