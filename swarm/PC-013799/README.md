# PC-013799 · Matched e+Au and e+p away-side widths

The result is a **partial model estimate**. At $\sqrt{s_{eN}}=90$ GeV, $Q^2=4$ GeV$^2$, $y=0.85$, $P_T=4$ GeV, the simulated Au-minus-proton RMS shifts are +0.00617 ± 0.00176 rad for reconstructed $R=0.4$ dijets, +0.00978 ± 0.00131 rad for jet-tagged fiducial recoil with $\Delta\eta=3$ and +0.00597 ± 0.00225 rad for leading visible hadrons. The original all-visible pair selection gives +0.00755 ± 0.00186 rad. Errors are paired Monte Carlo statistics only. Experimental sensitivity remains open.

**Two different analytic selections are supplied.** The original +0.0078 rad for dijets and +0.0080 rad for the dihadron model, `scan_results.json` benchmarks and the three original scan CSVs are **equal-parton-$p_T$ slices** with $p_{1T}=p_{2T}=P_T$. The separate asymmetry check compares two fixed configurations. Integrating over imbalance at fixed vector $P_T=4$ GeV with both effective parton magnitudes in [3,5] GeV and $q_T$ in [0.02,3.4] GeV gives +0.00460 and +0.00538 rad respectively. Neither analytic selection is directly comparable with Pythia's reconstructed final-state cuts. See [solution.md](solution.md) for definitions and model dependence.

## Running the calculations

To check the stored outputs and the bundled checkpoint without installing dependencies, run `python3 verify_results.py` in this folder. This consistency check uses the Python standard library. To regenerate the results, use a Python 3.10 environment with NumPy, SciPy, PyTorch, Pythia and FastJet. From the directory containing this file, a fresh Linux environment can be prepared with

```bash
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install torch==2.8.0 --index-url https://download.pytorch.org/whl/cpu
python3 -m pip install -r requirements.txt
```

A CPU build of PyTorch suffices. The benchmark alone only imports NumPy, SciPy and PyTorch. Run the following commands individually as needed.

```bash
# Limit individual Python runs to one numerical thread, as in run_all.sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

# Main finite-cut calculation and independent integration check
python3 integrate_imbalance.py --benchmark-only
python3 cartesian_check.py

# Entire calculation, including the event simulation and summary
bash run_all.sh

# Optional direct check of the generated input distribution and errors
python3 verify_event_inputs.py
```

The full driver uses one thread, resolves paths relative to itself and writes beside the scripts. From the parent directory of a folder named `submission`, the equivalent full command is `bash submission/run_all.sh`. No downloads are needed after dependency installation. Generated results replace the tables in this folder. To repeat only one part, use `bash run_all.sh --analytic-only` or `bash run_all.sh --mc-only`. With both sets of tables in place, `python3 verify_results.py --write` rebuilds `result.json`. The Monte Carlo is the longest step. The file `pythia_fastjet_results.partial.json` is temporary during that step.

## Dipole input

The unmodified [CCNU-CGC-py checkpoint](https://github.com/CCNU-CGC-py/CGC-Py-DIS-LO/blob/3711d3f09abb64a966b1d87981d34fd922befcff/model_ciBK_best.pt) is included here as `model_ciBK_best.pt` (79,942 bytes). [Raw download](https://raw.githubusercontent.com/CCNU-CGC-py/CGC-Py-DIS-LO/3711d3f09abb64a966b1d87981d34fd922befcff/model_ciBK_best.pt) and [architecture](https://github.com/CCNU-CGC-py/CGC-Py-DIS-LO/blob/3711d3f09abb64a966b1d87981d34fd922befcff/NN_model.py) are pinned to the same revision. `nn_model.py` contains the architecture. `CiBKDipole` checks the bundled weights' SHA-256 before loading on CPU with `weights_only=True`.

```text
b634d93b1bc2f971bf00cd60bde4d1e20ea75d37b5ef3dc34bbcfcef7f2569e5  model_ciBK_best.pt
```

Credit to the [CGC-py authors](https://arxiv.org/abs/2609.03434) and the PINN dipole studies [2603.08008](https://arxiv.org/abs/2603.08008) and [2607.27603](https://arxiv.org/abs/2607.27603). Only the proton dipole network is used. The gold prescription and the simulation here are separate models.

## File guide

| Script or file | Contents |
|---|---|
| `cgc_core.py` | Shared dipoles, spectra, Sudakov factors and slice metrics |
| `validate_and_calibrate.py` | Identities, quadrature checks and selected literature comparisons in `validation_results.json` |
| `scan_eic_windows.py` | Fixed slices in `dijet_scan.csv`, `dihadron_scan.csv`, `fiducial_scan.csv` and `scan_results.json` |
| `integrate_imbalance.py` | Finite cuts, convergence and model variations in `imbalance_results.json`. Without `--benchmark-only` also generates `imbalance_scan.csv` |
| `cartesian_check.py` | Cartesian cross-check against the polar result with a common tabulated spectrum in `cartesian_results.json` |
| `verify_event_inputs.py` | Replay S0 and S1, integrate the generator CDF and check the paired errors by jackknife |
| `verify_results.py` | Check the checkpoint, grids, widths, uncertainties and summary using the stored outputs |
| `pythia_fastjet_study.py` | Paired event samples, selections and statistical checks in `pythia_fastjet_results.json` |
| `issue.md`, `RESPONSE.md` | Revised issue text and reply to review |
| `solution.md`, `result.json` | Interpretation, limitations and summary |

All angular RMS values and differences are in radians. `rel_pct` is $100(\sigma_{\rm Au}/\sigma_p-1)$. `ep_rms` and `eA_rms` are widths in that order and `d_rms` is their difference, Au minus proton. A missing half-maximum crossing is `null` in JSON and `nan` in the slice CSVs. SNR fields refer only to sensitivity to model variations. The finite-cut grid includes 724 rows. In three fiducial rows the calculated density becomes negative inside acceptance. The code flags these as `negative_in_acceptance` and leaves the shift blank. Section 5 of `solution.md` gives the checks and conventions.
