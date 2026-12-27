# PC-012746 revision report

## Main result

The partial result is a time-dependent balance for a one-dimensional gas-fed CO/H₂ cell. The electro-osmotic term follows from imposed current and an assumed coefficient. The originally tabulated R5, charge-transfer and other buffer terms give a net reaction source of +10.353 mmol m⁻² s⁻¹ at 1 ms. An explicit 900 s pre-hold at 0.01 mA cm⁻² before 200 gives +10.320 and whole-MEA storage of −10.304 in the same units. Three grids with longer holds bracket the anode reversal between 50 and 60 mA cm⁻² and the net consumption balance between 120 and 130. Only the latter agrees approximately with the corresponding 130 mA cm⁻² result in Heydari et al.

The original 1000 mA cm⁻² values for the thickness and packing sweeps have been removed from the old sweep. In a dedicated calculation for a 50 µm membrane with the 8 M steric scale, the last two mesh levels give −1.1714 and −1.1638 mmol m⁻² s⁻¹ at the anode, with normalized net consumption −0.16342 and −0.16346. Changing the grading and tightening the time tolerance gives −1.1713 and −0.16369. All six thickness and ion-packing combinations have stable anode and net-consumption signs on 400, 800 and 1600 cells and on the second 1600-cell grading. Across them the largest changes on the last doubling are 0.01195 mmol m⁻² s⁻¹ in the anode flux and 0.000078 in normalized consumption, rounded up. These are empirical numerical comparisons for the specified equations. Channel film water continues to accumulate.

## How to reproduce

From the project root, run `python3 check.py submission` for format and `python3 submission/verify_results.py` for numerical checks. Before regenerating the data, `python3 submission/verify_tables.py` compares 306 printed values and sampling bounds against the supplied JSON. Run `python3 submission/rerun_baselines.py` for the original hydrated startup and sweep through 130, `bash submission/reproduce_all.sh check` to rebuild the figures, `bash submission/reproduce_all.sh review` to rerun the computations added in the revision, or `bash submission/reproduce_all.sh all` for the entire suite. See §9 of `solution.md` for individual commands and the treatment of timeouts. The implementation uses Python, NumPy, SciPy sparse BDF and Radau integration, and Matplotlib. The original model, code, saved simulations, platform issue, problem description and reviewer requests are the starting material. All new numerical work uses the same model parameters and constitutive laws.

## Verification

I recomputed the initialized startup and the low-current hold, checked the latter with a finer mesh and a different integrator, and ran the three long-hold sequences and six high-current mesh series. As a separate control, I reran the full 50 µm initialized startup with its original output times and the first five holds of the original 300 s sweep. The individual 1 ms budget terms reproduced within 0.000001 mmol m⁻² s⁻¹, as did all five anode fluxes. I used the archived results for the other protocols. I checked the water-budget residuals independently for 26 distinct original trajectories. The new audit also integrates the stored rates for each layer at three time sampling densities, checks that phase transfers cancel and compares profile averages using the actual cell widths. At 300 s the finest output sampling on the baseline grid gives a 0.00354 mmol m⁻² discrepancy for a −119.91742 mmol m⁻² change in MEA water. The two meshes give different inventory changes despite small time-integration residuals.

The original convergence study addresses only a 200 mA cm⁻² startup. A direct pilot at 1000 on successively finer grids exceeded a run-time limit. The replacement continuation applies two intermediate currents on the first mesh and relaxes for 600 s at 1000 after each transfer. Each reported flux is evaluated on the indicated grid. Starting each of the six cases independently on 200 cells and transferring directly to 1600 at a tighter integration tolerance changes the endpoint anode flux by less than 0.00015 mmol m⁻² s⁻¹ and the normalized consumption by less than 0.000005. The solution distinguishes the effects of mesh refinement, solver and grading checks, residual storage, and continuing channel accumulation.

## Reproduction checks

A targeted rerun in an isolated copy reproduced the step budget, longer holds, 50 µm high-current series with 8 M packing scale, and six figures byte for byte. I also ran `bash submission/reproduce_all.sh review` in a fresh copy containing the code, documents, and only the four archived comparison files. This regenerated the nine new data files and all six plots. The resulting data and figure directories were byte-identical to those supplied, in the same software environment. The 306 numerical table entries and sampling bounds passed the comparison against the regenerated files. Other environments can change the last digits.

The format checker returned `format ok`. The independent numerical audit, Python code checks and local document links passed. The `review` run reuses the legacy sweeps, transients, sensitivity and convergence records. I checked those records and reran the two original controls relevant to the review. I did not repeat the entire legacy suite in `all` mode.

## Sources checked

I used web search and the source pages below for the published comparisons. I used the supplied code and data for all simulations, Python’s standard library for the independent numerical audit, and Ruff and Markdown parsing for code and document checks.

* [Heydari et al., Chemical Engineering Journal 532, 174240 (2026)](https://doi.org/10.1016/j.cej.2026.174240), especially the [TU Delft copy, pp. 7–8 and Fig. 4](https://repository.tudelft.nl/file/File_39d661de-750b-4b5c-ba98-db44e81a975d#page=9), for the sign convention and the two reported transition currents.
* [Bohn et al., ACS Energy Letters 10, 975–981 (2025)](https://doi.org/10.1021/acsenergylett.4c03003), publisher text excerpts for Fig. 3 and its discussion, for the measured region, humidity and electrolyte underlying the older scalar comparison.
* [Disch et al., Nature Communications 13, 6099 (2022)](https://doi.org/10.1038/s41467-022-33694-y) and [Marufu et al., EES Catalysis 4, 708–716 (2026)](https://doi.org/10.1039/D6EY00012F) for the scope of the neutron-imaging comparisons. The revision uses the supplied implementations of the protocols. It does not reconstruct experimental maps from these articles.

## Still open

The model uses substitute transport parameters and approximations to ionomer storage and ion crowding. It does not address liquid-product chemistry, the full image geometry, salt transport with precipitation and dissolution, electrowetting, or validated local failure times. Quantitative predictions of dry-out or flooding in the problem's liquid-fuel device remain open.
