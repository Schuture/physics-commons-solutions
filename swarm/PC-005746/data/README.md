# Numerical inputs and outputs

The [reproduction instructions](../solution.md#7-reproduction) start with the files in this directory. The two rate calculations can run independently. Neither requires network access.

## Inputs

* [`extracted_limits.json`](extracted_limits.json) contains the observed and expected curves and printed table entries from the seven searches in [Section 2.2](../solution.md#22-published-inputs). Curve vertices are ordered pairs. For CMS Fig. 7 the left panel uses (proper length in mm, cross section in fb) and the right panel uses (mass in GeV, cross section in fb). The ATLAS charged-particle contour uses (lifetime in ns, mass in GeV). Other cross sections are in pb. Axis fit residuals test consistency of calibration points only. They are not experimental uncertainties.
* [`sources.json`](sources.json) gives URLs, local names and SHA-256 digests. `extract_limits.py --fetch` checks the seven versioned papers and the two standalone CMS panels. Set `RPV_PDF_DIR` to select a download directory. If the papers are already present, the same command checks them before use. Running without `--fetch` uses local files and skips the standalone comparison if those two panels are absent.
* `grids/` contains the original metadata and compressed member 0 for each [LHAPDF set](https://lhapdfsets.web.cern.ch/current/). The grid digests in `sources.json` refer to the uncompressed files. `verify.py` checks the supplied copies. The code uses a local interpolator and does not need an LHAPDF installation.

| Grid | Use | Reference |
|---|---|---|
| `NNPDF31_lo_as_0118` | Resonances, running strong coupling for widths, equal-mass boost diagnostics | [Ball et al., NNPDF3.1](https://arxiv.org/abs/1706.00428) |
| `NNPDF31_nlo_as_0118` | Nominal pair rates with LO matrix elements, conversion geometry, resonance variation | [Ball et al., NNPDF3.1](https://arxiv.org/abs/1706.00428) |
| `CT14lo` | Alternative PDF choice | [Dulat et al., CT14](https://arxiv.org/abs/1506.07443) |

## Output conventions

[`rpv_lambda211_results.json`](rpv_lambda211_results.json) imposes exact degeneracy throughout. `prompt_resonant_limits` lists thresholds in the coupling magnitude. The historical key suffix `NLO_K130` means the LO rate multiplied by 1.30. `displaced_dijet_limits` gives proper-length and coupling intervals in increasing order, so their endpoints correspond in reverse order. A `true` clipping flag refers to a proper-length domain edge. A pair of nulls means no passing point within that domain. The stable and metastable charged-track blocks assume that weak conversion is closed.

[`conversion_30mm.json`](conversion_30mm.json) compares the same-mass baseline with a prescribed nonzero splitting. `points` and `crossings` use the neutral mass at a 30 mm neutral proper length. Each bracket lists the signed effective rate minus the CMS limit at two masses. `B_conv_min` uses the electron channel alone. `charged_lifetime_comparison` instead fixes the **charged** mass and the coupling specified in Section 1.3. `radial_check_1042` stores the numerical bounds derived in [the geometry note](../conversion_geometry.md). They are independent of the assumed ratios of event efficiencies.
