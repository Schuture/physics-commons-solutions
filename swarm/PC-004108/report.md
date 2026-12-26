# PC-004108 revision report

## Main result

This is a partial result for a rigid, charged five-site methane model. The original phase-ranking claim for the three search starts is withdrawn. A replacement C++17 implementation makes path-integral sampling and thermodynamic integration testable again. All three mean cell vectors and all drift-corrected molecular centers now enter the TI reference. A supplied cubic FCC start is distinguished from a fresh random-cell screen and from the three deposited search starts named in review. The proposed issue text is in `issue.md` and the numbered comment is in `RESPONSE.md`.

## Reproduction

Work in the revised folder. `bash verify.sh` builds all programs, runs the seven test groups and a small strained calculation, tests negative controls for the original bug, and independently recomputes the reported estimates from the saved block means. `bash run_search.sh` repeats the screen. `bash run_quantum_suite.sh` reruns the 50 K simulations. Use `python3 -B summarize_all.py build/rerun --write build/summary.json` for the regenerated data. See section 5 of `solution.md` for details. The format checker tests the presence and size of files and parses the JSON. It does not test the scientific assertions.

## Sources and tools

* The supplied problem, original issue, review, C++ callers, tests, Python model and archived search outputs determine the question, model parameters and starting structures. I checked the [submitted GitHub tree](https://github.com/Schuture/physics-commons-solutions/tree/b51fb0e53bc0f27203f929589ed86ccab10f544e/swarm/PC-004108) for the header. The implementation is reconstructed. It is not a recovery of the missing source.
* [Maynard-Casely, Hester and Brand, IUCrJ (2020)](https://journals.iucr.org/m/issues/2020/05/00/zx5020/) describes the experimental methane phase-I target.
* [Poletaev and Oganov](https://arxiv.org/abs/2512.24849) describes evolutionary SSCHA prediction. [Kapil and Engel](https://arxiv.org/abs/2102.13598) describes molecular-crystal free energies. These papers place the calculation in context. I have not used an absence-of-literature or priority claim.
* Tools used for the revision include Bash, GCC 11.4, Python 3, NumPy 2.2.6, GitHub repository inspection and web literature lookup. Production programs are single-threaded. The optional space-group package is not needed for the reported counts.

## What remains open

The search screens by potential energy plus pressure times volume. With free-energy estimation performed separately, this test does not establish that the search selects the known phase against genuinely localized relaxed competitors. A decisive ranking would require evidence for persistent basin identity and error control for sampling, cell relaxation, path discretization, quadrature, interaction cutoff and size. The empirical rigid interaction is another limitation for comparisons with experiment.
