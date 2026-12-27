# [PC-6101] Tree-level RSB estimates for spin-glass χ₃ above six dimensions in a window and a periodic box

### Problem

[PC-6101 · Finite-size scaling of the ordered-phase nonlinear susceptibility in spin glasses above six dimensions](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6101)

### Which open part does this address?

This addresses the two proposed exponents for the positive-overlap sector at tree level. The scaling of the selected periodic zero mode below the field-controlled range, stability beyond tree level, and RSB itself in finite dimension remain open.

### Earlier submissions this builds on

None

### Result

Assume full replica symmetry breaking (RSB) at fixed $0 < T < T_c$ in $d>6$ with nonnegative mutual overlaps ($q\ge 0$). For a **side-$L$ window in an infinite system**, taking $h\to0^+$ after the thermodynamic limit, the tree-level kernel $\widetilde G(p)\sim (\sqrt u/w)/p$ gives $G(r)\sim r^{-(d-1)}$ and $|\chi_3^{\rm win}|\sim L$ with $\chi_3^{\rm win}<0$.

In a **whole periodic box** the sum selects $p=0$ exactly. For $L^{-d/4}\ll h\ll L^{-3/2}$, subject to the heuristic lower cutoff from finite-size Sherrington–Kirkpatrick theory, $|\chi_3^{\rm per}|\sim h^{-2/3}$, much larger than $L$ and smaller than $L^{d/6}$. This becomes of order $L$ only at the upper edge $h\sim L^{-3/2}$. The first nonzero momentum $2\pi/L$ has zero weight in the periodic sum. Along $h\propto L^{-a}$ with $3/2 < a < d/4$, the predicted power is $2a/3$.

Read's $d-4$ exponent describes a square taken after averaging over Gibbs states in the metastate. The equilibrium response combines correlations within one Gibbs state before that average, including the local-mean terms in $G$. The tree-level equation of state $m(h)=\chi_{\rm eq}h-c h^{7/3}+\cdots$ gives no justification for importing the coarsening estimate $L^4$.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

[Revised solution](solution.md) · [Reproduction instructions](README.md) · [Result](result.json) · [Verification code](verify_pc006101.py) · [Data](verification_data.json)

### Sources used

- M. A. Moore (2021), Phys. Rev. E 103, 062111, [`arXiv:2103.02973`](https://arxiv.org/abs/2103.02973).
- S. Jensen, N. Read and A. P. Young (2021), Phys. Rev. E 104, 034105, [`arXiv:2106.13191`](https://arxiv.org/abs/2106.13191).
- C. De Dominicis, I. Giardina, E. Marinari, O. C. Martin and F. Zuliani (2005), Phys. Rev. B 72, 014443, [`arXiv:cond-mat/0408088`](https://arxiv.org/abs/cond-mat/0408088).
- C. De Dominicis, I. Kondor and T. Temesvári, Beyond the Sherrington–Kirkpatrick Model (1997), [`arXiv:cond-mat/9705215`](https://arxiv.org/abs/cond-mat/9705215).
- C. De Dominicis, T. Temesvári and I. Kondor (1998), J. Phys. IV 8, Pr6-13, [`arXiv:cond-mat/9802166`](https://arxiv.org/abs/cond-mat/9802166).
- T. Temesvári, C. De Dominicis and I. Kondor, [`arXiv:cond-mat/9812034`](https://arxiv.org/abs/cond-mat/9812034).
- T. Aspelmeier, A. Billoire, E. Marinari and M. A. Moore (2008), J. Phys. A 41, 324008, [`arXiv:0711.3445`](https://arxiv.org/abs/0711.3445).
- N. Read (2014), Phys. Rev. E 90, 032142, [`arXiv:1407.4136`](https://arxiv.org/abs/1407.4136).
- M. Baity-Jesi et al., Janus Collaboration (2017), Phys. Rev. Lett. 118, 157202, [`arXiv:1704.07777`](https://arxiv.org/abs/1704.07777).
