# [PC-4413] Conditional quartic spectrum in the interacting KHGPS fRSB phase

### Problem

[PC-4413 · Analytical derivation of the universal quartic vibrational spectrum inside the RSB phase of the KHGPS model](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4413)

### Which open part does this address?

This addresses the low-frequency exponent inside the diagonal-controlled glass, where the shifted stiffness $m=\kappa-J^2\chi$ takes both signs. The argument is conditional. Deriving the hypotheses from the interacting ground state remains open.

### Earlier submissions this builds on

None.

### Result

**We explicitly assume $\Lambda>0$**, where $\Lambda=1-J^2\int_0^\infty p_a(a)\,a^{-2}\,da$ for the effective curvature density $p_a$. We assume the limiting regular part of marginality is this bulk integral times $J^2$ and the double-well layer carries the full remainder $\Lambda$. The existence of double wells alone does not establish a nonzero share.

With a single power $D_P(y)\sim C y^{-\beta_{\rm exp}}$, $C>0$, **$5/2<\beta_{\rm exp}<3$**, the unproved magnetization-slope bound and the layer matching of §4, the balance selects $\beta_{\rm exp}=13/5$. In particular, at $5/2$ the near-critical scale overlaps the double-well scale and the argument does not apply. The separate Sturm–Liouville calculation for exponent 3 is conditional on its similarity limit.

With a common limiting field density $0<P_0=P(\infty,0;0)<\infty$ along the curvature integral and the stated Parisi and Pastur assumptions, the prediction is
$$
D(\omega)=\frac{4\sqrt{3}\,P_m(0)P_0}{\Lambda^{5/2}}\,\omega^4+o(\omega^4).
$$
The exponent is independent of $\alpha\ge0$ under these conditions. The prefactor need not be. The slope estimate, two-sided matching, strict positivity of $\Lambda$, existence of the required solution and alternatives to the assumed power law are unresolved.

**Numerical limitation.** The runs through inverse temperature $B=1000$ do not yet confirm $\beta_{\rm exp}=13/5$. For $\alpha=0$, $P(B,0;0)$ has not saturated. From $B=300$ to $1000$ it falls from 0.3141 to 0.2139 at $J=0.40$ and from 0.1108 to 0.0786 at $J=0.55$. At $1000$ the respective $p_{\rm fit}$ values are **1.454 and 1.527** versus $p=\beta_{\rm exp}-1=1.600$. Over the same interval $C_{\rm num}/C_{\rm pred}$ **rises from 0.96 to 1.37** at $J=0.40$ and **from 1.32 to 1.68** at $J=0.55$. Both end farther from unity. These are the archived comparisons using the Pastur estimate and finite-$B$ inputs, as specified in §5.

### Claim

Partial result.

### Materials

[Solution](solution.md) · [Reproduction instructions](README.md) · [Machine-readable result](result.json)

### Sources used

- [Folena and Urbani, J. Stat. Mech. (2022) 053301](https://arxiv.org/abs/2106.16221)
- [Pettinari, Lerner and Düring, arXiv:2611.27564](https://arxiv.org/abs/2611.27564)
- [Suda, Lerner and Bouchbinder, Phys. Rev. B 114, 134113 (2026)](https://arxiv.org/abs/2607.23603)
