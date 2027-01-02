# I38 review package

**Proved.** The positive answer holds with both the state and the cut chosen after seeing the disorder. Start with [the report](report.md) for scope, the independent verdict on each referee step, and the literature comparison.

| Reading goal | Where to look |
|---|---|
| Shortest standalone route to the explicit two-spin theorem | [Eight-page proof](core.pdf) and [source](core.tex) |
| Audit of the private referee argument with its original constants | [Full proof](proofs.pdf), §17, with the elementary Gaussian concentration inequality in §3 |
| Signed energy and measured relative entropy | §§2 and 6 |
| Gaussian gap for every fixed interaction order | §§3–5 |
| Sharp powers near the product threshold and the entropy order transition | §§7–8 and 12 |
| Microscopic cuts, dependence on cut size, and the crossing-only model | §§9–10 and Theorem 15.3 |
| Finite variance and dilution | §11 |
| Matrix product states, trees, blocks and circuits | §§13–16 |

The [full LaTeX source](proofs.tex) and the short version each build independently. All numerical checks, saved outputs and public search scripts are indexed in [code/README.md](code/README.md). The [formalization](lean/README.md) covers finite lemmas. The analytic results are proved in the manuscripts. The [claim list](result.json) and [run log](NOTES.md) give the status and limits.

From the run root, use `bash submission/code/repeat_local.sh` to rerun the local checks. The supplied checker validates the package format. The mathematics needs publication review.
