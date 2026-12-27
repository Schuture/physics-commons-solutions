# PC-013944 revision report

## Main result

The old comparison skipped the five-, seven- and nine-layer static selections in the full-Bloch dynamical calculation. At 0.1 K and constant coupling the three eigenvalues with normal-state renormalization are 0.591, 0.838 and 1.792 with the original cap of 180 positive frequencies. Nine layers gives the largest value among the ten selections and across the 528 eligible points on the original grids, including the separate damped 20-layer scan. At a field of 1.0 V/nm and density of 1.75 in units of $10^{12}$ cm$^{-2}$ the nine-layer equation crosses unity near 1.82 K on the specified mesh. Increasing the frequency target from 5.5 to 11 times the reference energy moves it to 1.773 K. With the original target, refining both spatial meshes gives 1.515 K. The occupied region of the nine-layer state has three holes. Requiring one region without holes on two meshes gives a highest sampled eigenvalue of 0.949 at six layers. The simpler filter requiring one crossing per ray misses this non-star-shaped region.

The density 2.10 was the upper boundary of the original comparison. All three thicker samples improve at higher density. At fixed field 1.0 V/nm on the wide radial grid, the reviewer probes at densities 2.25, 2.60 and 2.75 give 1.066, 0.833 and 0.625 at 12, 16 and 20 layers, respectively. A closer scan at 16 layers gives 1.775 at density 2.63, which falls to 0.701 upon moving the angular nodes by half a step. This sample does not justify a claim of a high transition temperature. At the 12-layer lower-field point (0.8, 1.30) the direct calculation gives 0.361. The unsupported enhancement has been removed.

## Reproduction

Run the commands in Section 7 of `solution.md` from the submission directory. The primary data are in `results_review.json`. The driver `review_points.py` uses the original dynamical equation. For instance, `python3 review_points.py --point 9 1.0 1.75` recalculates the principal example with both the 0.1 K and temperature-scan conventions. The high-density samples include a cut in steps of 0.05 through 3.10 and eight local samples per layer. For the pocket check, `pocket_check.py --rank` tests the highest eigenvalues first at each layer. The stored ranks and connectivity tests can be checked without searching the whole grid again. The numerical sensitivity files vary one source of uncertainty at a time. The two pairing implementations agree within $4.0\times10^{-15}$ in 159 comparisons of the deposited data at identical quadrature.

Use `python3 verify.py` to check the numerical records without third-party libraries, and `python3 test_reduction.py --live` to rerun both eigensolvers on a shared field. A clean copy reproduced the nine-layer result from the gate inputs and the 159 solver comparisons. The unchanged posted sources also reproduced the eight 0.1 K values checked separately (five, seven, eight and nine layers, the three higher-density probes and the lower-field control) and the nine-layer bracket endpoints. The format checker tests only the presence and structure of the deliverables. Its score is unrelated to physical correctness.

## Sources and tools

* Physics Commons problem PC-013944, the submitted issue and code, numerical archives and three reviewer requests supplied with the problem.
* [Chou, Zhu, Sau and Das Sarma, Superconductivity from phonon-mediated retardation in a single-flavor metal](https://arxiv.org/pdf/2512.23790) for the phonon model, curvature comparison and circular benchmark.
* [Ghazaryan, Holder, Berg and Serbyn, Multilayer graphenes as a platform for interaction-driven physics and topological superconductivity](https://arxiv.org/pdf/2211.02492) for hopping parameters.
* [Hua et al., Multi-Knob Switchable Chiral Superconductivity Quartet in Rhombohedral Graphene](https://arxiv.org/abs/2607.06520) for the six-layer experimental context recorded on the platform.
* Web access to the cited preprints, shell tools, Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3, Matplotlib 3.10.8, the supplied scripts and the added numerical drivers. The calculations use one CPU thread. No external numerical dataset supplies the revised eigenvalues.

## Open question

The calculation imposes a single flavor. A gap screen does not select the thermodynamically stable spin- and valley-polarized single-pocket region. A fixed-temperature eigenvalue ranking on finite grids also leaves open the optimized transition temperature as a function of thickness. The model leaves the scaling of the phonon coupling, vertex corrections, Coulomb dynamics and competing orders unresolved. The finite fixed-density examples through forty layers do not settle survival or extinction in the surface-state limit.
