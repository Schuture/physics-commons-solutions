# PC-003452 revision report

## Main result

Díaz et al. already identify an intermediate minimum of effective diffusivity and compare crack-growth resistance for three trap energies. Differentiating their Part II Eq. (49) gives the equilibrium reference $E_b=RT\ln[(N_L-C_L)/C_L]$. At 300 K the paper's stated lattice occupancy gives 34.6631 kJ/mol and the specified slab's steady occupancy gives 37.3466 kJ/mol. The numerical maximization of excess delay and an algebraic equality check reproduce the two values.

The additional comparisons concern fixed-time local damage during charging of a finite slab, a variable direct damage penalty for trapped H, and lattice retention during release. The primary result is conditional on a prescribed one-dimensional transport model. The revised issue text is in `issue.md`, and `RESPONSE.md` answers the two review requests in order.

## Results at the stated grids

* Benign traps, $t/\tau_D=20.5$ at the midpoint. The original grid picks 43 kJ/mol. The finer sweep picks 42.75 kJ/mol with normalized lattice H of 0.88621, compared with 0.96663 at the equilibrium reference and 0.98705 at 100 kJ/mol. The sharp-front wall time is $18.96\tau_D$. On 400 cells, the small apparent advantage of 70 over 100 kJ/mol at $19\tau_D$ changes sign when the step is halved and stays negative on the second halving. All three steps favor 100 over 47 at $19.3\tau_D$ and favor 47 over 100 at $19.4\tau_D$ by 0.01788–0.01798 in normalized concentration. This comparison brackets a change in ranking for that pair only.
* Direct damage, $t/\tau_D=10$. All four sweeps select the same 41 sampled weights from 0.00768 to 0.02272 for a margin of $10^{-3}$ in normalized damage. At $10^{-4}$ the first passing weight varies from 0.00540 to 0.00727 as time step and mesh change. The last is 0.02334. Restriction to the same 68 energies confirms that variation in the lower edge persists when energy spacing is held fixed.
* Degassing. Holding the midpoint, time $20.5\tau_D$ and rates fixed gives 0.12391 at 43 versus $2.47\times10^{-6}$ at 100 kJ/mol. The initial lattice concentration is fixed across energies. Total initial inventory varies with binding. A separate sweep near the back face at $\kappa=1.68\times10^8$ s$^{-1}$ gives the most residual lattice hydrogen at 40 kJ/mol after $10\tau_D$ on a grid spaced by 2 kJ/mol.

## Reproduction

From the directory containing `solution.md`, run `python3 compare_eq49.py` for the Eq. (49) checks. The command `python3 audit_results.py` checks the stored samples with the Python standard library. [The equilibrium proof](proof.md) explains the fixed-inventory result, the limit after front arrival and the continuous-weight calculation at fixed sampled energies.

To rebuild all the numerical tables and figures, follow [§6 of the solution](solution.md). Use one CPU thread. The longer parameter sweeps can be run separately from the article comparison. The full verification and focused controls are in `run_verification.py` and `run_slab_checks.py`. The option `--wall-only` for `run_slab_checks.py` repeats the last six timing tests using the existing data. The supplied format checker is separate from these scientific checks.

## Scope of the reruns

The verification, convergence and focused slab JSON files were reproduced byte for byte from the scripts alone. The focused runs comprise three sets of 86 charging and six degassing trajectories, plus six smaller-step checks of wall arrival. A separate copy regenerated the Eq. (49) data and both figures identically. A comparison of 159 numerical entries in the manuscript against the tables caught and corrected one last-place rounding error.

The transport checks use the original evolution equations. The revision distinguishes the largest sampled energy from infinite binding, locates the first threshold crossing even if the discrete curve is nonmonotone, and tests the improvement against both endpoints. The competing-threshold helper now accounts for an optimum at zero binding. Its numerical check uses a bounded search independent of the analytical energy.

The Eq. (49) comparison, verification and convergence tables, focused slab runs, Experiments 1, 2 and 5, the release part of Experiment 3 and the two supplementary stress cases in Experiment 6 were recomputed. The supplementary stress cases now have generators with explicit meshes and time grids. These replace previously tabulated auxiliary values. For example, near the notch at $5\,\mu\mathrm m$ and $0.02\tau_D$, the raw best sample changes from 70 to 60 kJ/mol. Its advantage over 70 is only $2.73\times10^{-6}$ in units of the peak steady concentration. We draw no energy recommendation from that difference. The remaining rate, capture-barrier, main placement and temperature sweeps retain the submitted numerical values. The field names for the capture estimate and the getter's finite 90 kJ/mol comparison have been clarified. With the supplied table present, `python3 run_phase_diagrams.py --only 2 5 degas stress 1` regenerates the updated groups. Clearing those groups in a separate copy and running that command reproduced the entire sweep file byte for byte. All seven experiments can be regenerated by `python3 run_phase_diagrams.py`.

## Sources and tools

* PC-003452 problem and partial-results list, posted issue, review requests, submitted code and data.
* A. Díaz, J. M. Alegre, I. I. Cuesta and E. Martínez-Pañeda, [Part II, §4.2.3](https://arxiv.org/html/2503.01765v1#S4.SS2.SSS3), Eq. (49) and Figs. 19 and 21. [Published version](https://doi.org/10.1016/j.engfracmech.2025.111008), [authors' PDF](https://mechmat.web.ox.ac.uk/sites/default/files/mechmat/documents/media/2025_diaz_efmv2.pdf), pp. 20 and 22–25. §2.3 specifies the degradation law. The text and Fig. 21 disagree about $N_T/N_L$. The stationary energy and the normalized excess-delay comparison are independent of that ratio.
* The same authors, [Part I, Table 3 and §4.4](https://arxiv.org/html/2503.01736v1), for selected transport inputs and a kinetic benchmark.
* [Kristensen et al., Table 1](https://arxiv.org/pdf/2008.05452#page=14), [Martin et al.](https://doi.org/10.1063/5.0012851) and the [hydrogen transport material data repository](https://github.com/IAEA-NDS/h-transport-materials/blob/c426b21d6eeb0060c33bd16cb6f916c2f461ee78/h_transport_materials/property_database/iron.py) provide context for the auxiliary examples. The four comparisons from the problem record were cross-checked against [TiC/VC](https://www.nature.com/articles/s41529-024-00546-7), [Mo and Ti carbides](https://pmc.ncbi.nlm.nih.gov/articles/PMC10808193/), [Cu precipitates](https://www.nature.com/articles/s41529-026-00883-9) and [NbC](https://www.sciencedirect.com/science/article/pii/S2238785426003595).
* Source checks used arXiv HTML, the journal PDF, Poppler and the public GitHub data file. Python syntax and imports were checked with the standard library and Ruff. Markdown and equation checks used markdown-it-py, latex2mathml and [KaTeX 0.16.22](https://cdn.jsdelivr.net/npm/katex@0.16.22/dist/katex.min.js). Reproduction uses Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 and Matplotlib 3.10.8. The arithmetic audit uses the standard library.

## Remaining question

It remains to test whether the observed finite-rate, local-damage and release effects persist for a specified alloy and trap arrangement under the actual charging and mechanical history, using measured fracture resistance or ductility. Coupled phase-field crack propagation itself is already part of the comparison by Díaz et al.
