# PC-003630 revision report

## Result

The result remains partial. For cubic plaquette moves the family of $s$ independent lines gives
$$
N_4(L;W_x,0,0)\ge\binom{s}{s/2+W_x},\qquad W_x\in\mathbb Z,\quad |W_x|\le s/2.
$$
An oriented line crosses half the cuts. For $6\mid L$ the fraction of positive lines is $1/2+3w_x$, where $w_x=W_x/L^2$. The patched families tend to this same fraction at fixed $|w_x|<1/6$. The zero-flux bound and the leading lower bound at fixed $W_x/L$ are unchanged.

[Yuanda Xu, Theorem A1(a) in v1](https://arxiv.org/pdf/2612.02204v1#page=5) and [Theorem 11.1(a) in v4](https://arxiv.org/pdf/2612.02204v4#page=46) resolve the large-torus lozenge question. The latter applies to even-area tori with both sides at least 32. The period-four states remain isolated under all sector-preserving six-cycles. For even sides above 20, [Proposition 11.2](https://arxiv.org/pdf/2612.02204v4#page=47) and the six-cycle decomposition give $N_4=N_6$ without giving their common value. On equal even sides in this range, $N_4=N_6$ in sector order $00,01,10,11$ is $(13,1,1,1)$ for $8\mid L$, $(1,5,5,5)$ for $L\equiv4\pmod8$, and $(1,1,1,1)$ otherwise. [Proposition 3.9](https://arxiv.org/pdf/2612.02204v4#page=14) and the finite checks at $L=4,6,8$ give one component per sector from cutoff 8 for every even $L\ge4$ on equal sides.

The square and honeycomb counts are retained. The cubic lower bound through cutoff 10 at zero flux is stated on $4\mid L$. At $L\equiv2\pmod4$ the layers give sectors $(\pm L/2,\pm L/2,0)$. The constructions count isolated matchings and give no matching upper bound.

## Checks and reproduction

Use the directory containing `solution.md`. Section 10 lists the commands. Python 3.9 or later with the standard library, Bash and a C++17 compiler with 128-bit integers suffice. Leave Python assertions enabled. The Python checks can be compared to `verification.txt` in the indicated order. Build and run the two C++ programs separately to regenerate `tri_components.txt` and `enum_results.txt`. The former has a quick `--self-test` against breadth-first search on all even vertex subsets of the $4\times4$ torus. Use `--include-8x8` for the full component archive. The latter is run by `enumerate.sh`.

- `verify_flux.py` reads the two patch tables, checks 64 label transitions and measures signed cut vectors. All 4,096 assignments at $L=6$ were checked as full matchings. They give 924 at zero, 792 at $+1$ and one at each endpoint $\pm6$. For $L=10,14$ the histogram of cut vectors gives 167,960 and 37,442,160 at $+1$, respectively. Full matchings were also checked at every allowed flux for each of these two sizes.
- All 12 direct runs reproduce the archived counts. The direct enumerator and the lozenge recursion agree on the four smaller triangular cases. The recursion also passes its independent breadth-first search test on 32,768 vertex subsets. On $8\times8$ the recursion counts 1,635,885,514,752 matchings with 12 singletons in $00$ and one non-singleton per sector. `verify_counts.py` independently counts sector populations. The step from 4 to 6 and 8 on this size uses the template argument and explicit toggle in Section 5.1. `tri8_cut.md` gives a second connectivity argument at 8. Its two finite filling checks are in `verify_tri8.py`.
- The platform command `python3 check.py submission` checks format only. The results rely on the proofs, the quoted literature and the supplied computations.

## Sources and scope

I used the problem, original submission, issue and reviewer requests supplied for PC-003630. The new comparison uses [Xu v1](https://arxiv.org/pdf/2612.02204v1) and [Xu v4](https://arxiv.org/pdf/2612.02204v4). In particular, [v1, Certificate C1](https://arxiv.org/pdf/2612.02204v1#page=145) overlaps with the small enumerations. I checked the stated results and hypotheses, without auditing all of Xu's proofs or ancillary certificates.

The earlier comparisons in Section 9 refer to [Chandran et al.](https://arxiv.org/abs/2206.11528), [Røising and Zhang](https://arxiv.org/abs/2303.04817), [Liu, Zhang and Zhang](https://arxiv.org/abs/2307.08332), [Hartarsky, Lichev and Toninelli](https://arxiv.org/abs/2304.10930), [Steinegger et al.](https://arxiv.org/abs/2508.03802) and [Klivans and Saldanha](https://arxiv.org/abs/2507.22625). Tools used include web search, arXiv PDFs, pdftotext, Python 3, Ruff, Bash, g++, diff and the supplied format checker.

The main unresolved part here is periodic cubic growth, including matching upper bounds, the role of general windings and cutoffs from 12 onward. The open-box question is separate. For triangular equal sides the remaining finite counts at 4 and 6 for even $10\le L<32$ are outside this revision. The large-size growth and cutoff-8 questions are covered as described above.
