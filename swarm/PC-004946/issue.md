# [PC-4946] Solution: Two-loop lattice-to-MSbar matching terms from the |Φ|^6 coupling in the 3D SU(2)×U(1) gauge-Higgs theory

### Problem

[PC-4946 · Lattice test of gauge-invariant bubble nucleation in thermal SMEFT](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4946)

### Which open part does this address?

This addresses the lattice-matching prerequisite for testing the perturbative bounce exponent. The accuracy of $B_0+B_1$ against continuum-extrapolated lattice suppression remains open. The nucleation simulation and both the statistical and dynamical rate prefactors are outside this calculation.

### Earlier submissions this builds on

None

### Result

For $V=m_3^2|\Phi|^2+\lambda_3|\Phi|^4+c_{6,3}|\Phi|^6$ in the 3D Wilson gauge–Higgs theory, write $c=c_{6,3}(\mu)$, $\lambda=\lambda_3(\mu)$, $I=\Sigma/(4\pi a)$, $L=\ln[6/(a\mu)]+\zeta$ and $D=\Sigma^2/4-\delta$. The matching through two loops in Feynman gauge gives

$$
\begin{aligned}
c_{6,L}&=c+\frac{204c^2}{16\pi^2}L,\\
\lambda_L&=\lambda-12c_{6,L}I
-\frac{c}{16\pi^2}\left[(18g_3^2+6g_3'^2-96\lambda)L+(18g_3^2+6g_3'^2)D\right],\\
m_L^2&=m_3^2(\mu)-\left(\tfrac32g_3^2+\tfrac12g_3'^2+6\lambda_L\right)I
-36c_{6,L}I^2+\delta m_{\rm sr}^{2,(2)}\big(\lambda_3(\mu)\big).
\end{aligned}
$$

The known super-renormalizable two-loop mass term $\delta m_{\rm sr}^{2,(2)}$ uses the **renormalized quartic $\lambda_3(\mu)$** in both its logarithmic and finite parts [Laine and Rajantie, Sec. 5.2, Eqs. (33)–(34)](https://arxiv.org/pdf/hep-lat/9705003#page=12). In the mass relation, **$\lambda_L$ enters only the $I$ term and $c_{6,L}$ only the $I^2$ term**. The definition of $\lambda_L$ above includes its dependence on $c_{6,L}$. Keeping those two insertions unexpanded retains selected higher-order terms. The coefficient of $c_{6,3}/a$ in $d m_L^2/d\ln\mu$ vanishes with this prescription. There is no sextic contribution to wave-function matching through two loops.

For the original 3D inputs labelled $\Lambda=670$ GeV and $T=89.65$ GeV in [Section 4](solution.md), using $\lambda_L$ in that two-loop term instead shifts $m_L^2/g_3^4$ by $+0.0739333$, or $31.18\%$ of $y=m_3^2(\mu)/g_3^4=0.2371$, at $ag_3^2=0.25$ and $\mu=g_3^2$. This control is separate from the revised four-dimensional input matching for the illustrative bounces in Section 5.

### Claim

partial result

### Checker verdict

The format check passes. It does not evaluate the physics.

### Materials

[Revised solution](solution.md) and [reproduction instructions](README.md)

### Sources used

- [Chala, Dashko, Guedes, arXiv:2510.26878](https://arxiv.org/abs/2510.26878)
- [Laine, arXiv:hep-lat/9504001](https://arxiv.org/abs/hep-lat/9504001)
- [Laine, Rajantie, arXiv:hep-lat/9705003](https://arxiv.org/abs/hep-lat/9705003)
- [Liu, Qin, Bian, arXiv:2512.05565](https://arxiv.org/abs/2512.05565)
- [Liu, Qin, Bian, arXiv:2601.05793](https://arxiv.org/abs/2601.05793)
- [Croon et al., arXiv:2009.10080](https://arxiv.org/abs/2009.10080)
- [Qin and Bian, arXiv:2407.01981](https://arxiv.org/abs/2407.01981)
