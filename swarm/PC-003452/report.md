# PC-003452 revision report

## Main result

Díaz et al. already identify an intermediate minimum of effective diffusivity and compare crack-growth resistance for three trap energies. Differentiating their Part II Eq. (49) gives the equilibrium reference $E_b=RT\ln[(N_L-C_L)/C_L]$. At 300 K the paper's stated lattice occupancy gives 34.6631 kJ/mol and the specified slab's steady occupancy gives 37.3466 kJ/mol. The numerical maximization of excess delay and an algebraic equality check reproduce the two values.

The additional comparisons concern fixed-time local damage during charging of a finite slab, a variable direct damage penalty for trapped H, and lattice retention during release. The primary result is conditional on a prescribed one-dimensional transport model. The revised issue text is in `issue.md`, and `RESPONSE.md` answers the two review requests in order.

## Results at the stated grids

* Benign traps, $t/\tau_D=20.5$ at the midpoint. The original grid picks 43 kJ/mol. The finer sweep picks 42.75 kJ/mol with normalized lattice H of 0.88621, compared with 0.96663 at the equilibrium reference and 0.98705 at 100 kJ/mol. The sharp-front wall time of $18.96\tau_D$ provides a reference for the change in ranking.
* Direct damage, $t/\tau_D=10$. An improvement of more than $10^{-4}$ over both tested endpoints gives first and last passing weights 0.00727 and 0.02334 in Experiment 2, or 0.00708 and 0.02334 in the 400-cell sweep. All three sweeps select the same 41 weights when the margin is raised to $10^{-3}$.
* Degassing. Holding the midpoint, time $20.5\tau_D$ and rates fixed gives 0.12391 at 43 versus $2.47\times10^{-6}$ at 100 kJ/mol. The initial lattice concentration is fixed across energies. Total initial inventory varies with binding.

## Reproduction

From the directory containing `solution.md`, run `python3 compare_eq49.py` for the Eq. (49) checks. The command `python3 audit_results.py` checks the stored samples with the Python standard library. [The equilibrium proof](proof.md) explains the fixed-inventory result, the limit after front arrival and the continuous-weight calculation at fixed sampled energies.

To rebuild all the numerical tables and figures, follow [§6 of the solution](solution.md). Use one CPU thread. The longer parameter sweeps can be run separately from the article comparison. The full verification and focused controls are in `run_verification.py` and `run_slab_checks.py`. The supplied format checker is separate from these scientific checks.

## Sources and tools

* PC-003452 problem and partial-results list, posted issue, review requests, submitted code and data.
* A. Díaz, J. M. Alegre, I. I. Cuesta and E. Martínez-Pañeda, [Part II, §4.2.3](https://arxiv.org/html/2503.01765v1#S4.SS2.SSS3), Eq. (49) and Figs. 19 and 21. [Published version](https://doi.org/10.1016/j.engfracmech.2025.111008), [authors' PDF](https://mechmat.web.ox.ac.uk/sites/default/files/mechmat/documents/media/2025_diaz_efmv2.pdf), pp. 23–25. §2.3 specifies the degradation law. The text and Fig. 21 disagree about $N_T/N_L$. The stationary energy and the normalized excess-delay comparison are independent of that ratio.
* The same authors, [Part I, Table 3 and §4.4](https://arxiv.org/html/2503.01736v1), for selected transport inputs and a kinetic benchmark.
* [Kristensen et al., Table 1](https://arxiv.org/pdf/2008.05452#page=14), [Martin et al.](https://doi.org/10.1063/5.0012851) and the [hydrogen transport material data repository](https://github.com/IAEA-NDS/h-transport-materials/blob/c426b21d6eeb0060c33bd16cb6f916c2f461ee78/h_transport_materials/property_database/iron.py) provide context for the auxiliary examples. The four comparisons from the problem record were cross-checked against [TiC/VC](https://www.nature.com/articles/s41529-024-00546-7), [Mo and Ti carbides](https://pmc.ncbi.nlm.nih.gov/articles/PMC10808193/), [Cu precipitates](https://www.nature.com/articles/s41529-026-00883-9) and [NbC](https://www.sciencedirect.com/science/article/pii/S2238785426003595).
* Source checks used arXiv HTML, the journal PDF, Poppler and the public GitHub data file. Markdown and equation checks used markdown-it-py, latex2mathml and [KaTeX 0.16.22](https://cdn.jsdelivr.net/npm/katex@0.16.22/dist/katex.min.js). Reproduction uses Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 and Matplotlib 3.10.8. The arithmetic audit uses the standard library.

## Remaining question

It remains to test whether the observed finite-rate, local-damage and release effects persist for a specified alloy and trap arrangement under the actual charging and mechanical history, using measured fracture resistance or ductility. Coupled phase-field crack propagation itself is already part of the comparison by Díaz et al.
