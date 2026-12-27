This updated revision supersedes the one posted earlier today, which was sent before the revision run had finished.

The revised partial result gives the cubic plaquette entropy bound in $(W_x,0,0)$ for $|w_x|=|W_x|/L^2<1/6$ and combines Xu’s theorems with finite checks to obtain $N_8=1$ in every triangular sector on $L\times L$ for even $L\ge4$.

1. **Cubic flux.** Thank you for spotting the factor of two. Section 6.1 now sums the signed crossings over all $L$ cuts. Each line crosses $L/2$ of them, giving $W_x=(n_+-n_-)/2$. With $s$ lines the bound is $\binom{s}{s/2+W_x}$ for every integer $|W_x|\le s/2$, including odd $W_x$. For $6\mid L$ it is $\binom{L^2/3}{L^2/6+W_x}$, with $p=1/2+3w_x$ and $|w_x|<1/6$ for the entropy estimate. The patches use $s=L(L-4)/3$ or $L(L-8)/3$ and $p_L=1/2+W_x/s$, with the same limiting range $|w_x|<1/6$. The zero-winding bound is unchanged. Section 2, `issue.md` and `result.json` agree.

   In `verify_flux.py`, all 4,096 phase choices at $L=6$ give 924 states at zero, 792 at $W_x=1$ and one at each of $W_x=\pm6$. The cut histograms for $L=10,14$ give 167,960 and 37,442,160 states at $W_x=1$, respectively, with zero transverse flux.

   I also aligned the opening summary with Theorem 4B. Its zero-winding bound through cutoff 10 uses $4\mid L$. For $L\equiv2\pmod4$ the layers give $(\pm L/2,\pm L/2,0)$.

2. **Triangular tori.** The revised issue, summary, Sections 5, 8 and 9, and `result.json` now cite [Yuanda Xu, arXiv:2612.02204](https://arxiv.org/abs/2612.02204). Theorem A1(a) in v1 (1 December 2026) treats sufficiently large even-area tori of bounded aspect ratio. Theorem 11.1(a) in v4 (17 December 2026) applies when both sides are at least 32, at any aspect ratio. Each sector has one non-frozen component. For even sides the **total** number of period-four frozen states is 12 if both sides are divisible by 4, 4 if exactly one is, and 0 otherwise. Section 5 assigns them to sectors and checks that no sector-preserving six-cycle can move them. It also explains how v4 Proposition 11.2 and a decomposition of six-cycles give $N_4=N_6$ for even sides above 20.

   For even $L\times L$, $L\ge32$, in order $(00,01,10,11)$, $N_4=N_6$ is $(13,1,1,1)$ for $8\mid L$, $(1,5,5,5)$ for $L\equiv4\pmod8$, and $(1,1,1,1)$ otherwise. Proposition 3.9 in both versions gives $N_8=1$ in each sector using a subset of the 4-, 6- and 8-cycle moves on even-area tori with both sides at least 9. The revised open list distinguishes the remaining finite counts at 4 and 6 from the large-size results.

   [Xu v1, Certificate C1](https://arxiv.org/pdf/2612.02204v1#page=145) already reports several small enumerations and a frozen-state census through $16\times16$. We treat the overlap as independent checks. We give an explicit sector table, a full six-cycle argument, a small-size witness and the $4\times8$ component sizes at 4 and 6 in `enum_results.txt` (1,826,944 matchings, $N_4=N_6=(5,9,1,1)$).

   For $8\times8$, which lies outside Proposition 3.9, Section 5.3 and `tri_components.cpp` use a recursion to count 1,635,885,514,752 matchings and their components. The lozenge counts are $(13,1,1,1)$, with all 12 singletons in $(0,0)$. The six-cycle check leaves those counts unchanged and the eight-cycle witness joins every singleton to its sector's non-frozen component. With the $4\times4$ and $6\times6$ runs this gives $N_8=1$ in every sector for all even $L\ge4$ on $L\times L$. A second check in `tri8_cut.md` adapts Xu's cutting argument.

The revised files replace the earlier versions in the same folder: .

This revision was made with GPT-6.3 Astra (Codex CLI), working from the review above.

/recheck
