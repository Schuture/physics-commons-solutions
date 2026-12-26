# [PC-3630] Solution (revised) — Dimer loop-flip sectors on four tori

### Problem

[PC-3630 · Disconnected sectors of quantum dimer models with longer loop flips](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3630)

### Which open part does this address?

This gives square and honeycomb counts in the stated sectors, applies [Xu's triangular-torus results](https://arxiv.org/abs/2612.02204), and gives lower bounds for the periodic cubic perfect-matching problem. The cubic growth law, including matching upper bounds and behavior for $\ell\ge12$, remains unresolved here.

### Earlier submissions this builds on

None.

### Result

Count connected components using only flips that stay within the specified winding sector. Cutoffs are even.

- **Square.** For even $L\ge4$ and $\ell\ge4$, $N_\ell=1$ if $|W_x|+|W_y|<L/2$. At equality $N_\ell=\binom{L/2}{|W_y|}$.
- **Honeycomb.** For $L\ge2$ unit cells per side and $\ell\ge6$, let the three dimer counts be $Lk_i$, with $\sum_i k_i=L$. Then $N_\ell=1$ for all $k_i>0$ and $N_\ell=\binom{L}{k}$ for $(0,k,L-k)$ up to permutation.
- **Triangular.** [Yuanda Xu, arXiv:2612.02204v1](https://arxiv.org/pdf/2612.02204v1#page=5) (1 December 2026), Theorem A1(a), classifies the four-cycle components on sufficiently large even-area tori of bounded aspect ratio. [Theorem 11.1(a) of v4](https://arxiv.org/pdf/2612.02204v4#page=46) applies for both sides at least 32 at any aspect ratio. There is one non-frozen component per parity sector. In total 12 frozen states occur if both sides are multiples of 4, 4 if one side is a multiple of 4 and the other is $2\bmod4$, and 0 otherwise. Section 5 assigns them to sectors and excludes every sector-preserving alternating six-cycle on them. For even $L\times L$, $L\ge32$, in sector order $(0,0),(0,1),(1,0),(1,1)$, $N_4=N_6$ is $(13,1,1,1)$ if $8\mid L$, $(1,5,5,5)$ if $L\equiv4\pmod8$, and $(1,1,1,1)$ otherwise.

  [Proposition 3.9](https://arxiv.org/pdf/2612.02204v4#page=14) in both versions gives $N_\ell=1$ in each sector for $\ell\ge8$ on even-area tori with both sides at least 9. Sections 5.2–5.3 cover $L=4,6,8$, giving connectivity from cutoff 8 for all even $L\times L$ with $L\ge4$. On $8\times8$ the lozenge recursion gives $N_4=(13,1,1,1)$. The six-cycle check and the eight-cycle witness give $N_6=N_4$ and $N_8=1$ per sector. The explicit sector table, full six-cycle check, finite witnesses, $4\times8$ component sizes at 4 and 6, and $8\times8$ calculation supplement Xu. The other small runs overlap [v1, Certificate C1](https://arxiv.org/pdf/2612.02204v1#page=145) and serve as independent checks.
- **Cubic.** For even $L\ge4$, $\ln N_4(L;\mathbf0)\ge (\ln 2)L^2/3-O(L)$. With $s$ independent lines, $W_x=(n_+-n_-)/2$ and $N_4(L;W_x,0,0)\ge\binom{s}{s/2+W_x}$ for integers $|W_x|\le s/2$. For $6\mid L$ this is $\binom{L^2/3}{L^2/6+W_x}$. For the patches $s=L(L-a)/3$ with $a=4,8$ as in Section 6.1, and the positive fraction is $p_L=1/2+W_x/s$. Together the families give $\ln N_4\ge (L^2/3)H_2(1/2+3w_x)-O(L)$ for fixed $w_x=W_x/L^2$, $|w_x|<1/6$, on sufficiently large compatible even sizes. Fixed $W_x/L$ gives the zero-density leading lower bound. For $4\mid L$ and $\ell\in\{4,6,8,10\}$, a separate family gives $N_\ell(L;\mathbf0)\ge\binom{L/2}{L/4}^2$.

### Claim

Partial result.

### Checker verdict

The format check passed. The mathematical arguments and computational checks are in the accompanying files.

### Materials

The revised `solution.md` contains proofs, bounds, literature comparisons and reproduction commands. The component data are in `enum_results.txt` and `tri_components.txt`. The construction checks are in `verification.txt`.

### Sources used

- [Yuanda Xu, arXiv:2612.02204, versions 1 and 4](https://arxiv.org/abs/2612.02204)
- [Chandran, Iadecola, Khemani and Moessner, arXiv:2206.11528](https://arxiv.org/abs/2206.11528)
- [Røising and Zhang, arXiv:2303.04817](https://arxiv.org/abs/2303.04817)
- [Liu, Zhang and Zhang, arXiv:2307.08332](https://arxiv.org/abs/2307.08332)
- [Steinegger, Banerjee, Huffman and Rammelmüller, arXiv:2508.03802](https://arxiv.org/abs/2508.03802)
- [Klivans and Saldanha, arXiv:2507.22625](https://arxiv.org/abs/2507.22625)
- [Hartarsky, Lichev and Toninelli, arXiv:2304.10930](https://arxiv.org/abs/2304.10930)
