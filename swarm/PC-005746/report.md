# PC-005746 revision report

## Result

This is a partial Run 2 rate reinterpretation for a left slepton doublet with only $\lambda'_{211}$ varied in the down-quark mass basis. The review identified a missing weak transition. I chose the reviewer's option of imposing exact equality of the two pole masses for the original scan. This condition is explicit in the text, plot and machine-readable results. The 538 GeV ATLAS estimate at 30 ns and the CMS stable estimates of 640.5 GeV for pairs or 787.6–863.9 GeV including associated production apply only to that simplified model and its stated efficiency assumptions.

For a separate illustration, the tree-level mass relation at $\tan\beta=10$ specifies the gap. Adding even the electron channel to the charged width reduces the 538 GeV smuon proper length from 8.99 m to at most about $9.42\times10^{-5}$ mm at the same coupling. The calculation also corrects the direct RPV branching fraction.

With a 30 mm **sneutrino** proper length, a 1042 GeV sneutrino and a 3.034 GeV splitting, the estimated conversion probability is at least 0.999912 to the quoted precision. The charged proper length is at most about 2.63 micrometres in this estimate. Counting two final sneutrinos and recomputing unequal-mass production gives 0.04246 fb versus the [CMS observed limit](https://arxiv.org/pdf/2012.01581v2#page=21) of 0.04277 fb at 1042 GeV. The rate crossing shifts from 1042.4 to 1040.8 GeV under equal efficiencies, or to 1026.9 GeV for a 10% loss in converted events. Only the approximate scale of 1.04 TeV persists under the equal-efficiency assumption. A 0.73% change in the common production normalization would already change the comparison at 1042 GeV.

The corrected lifetime interpolation in the equal-mass model uses both panels of CMS Fig. 7. At 1 TeV the observed window is 3.62–122 mm. The 30 mm mass test uses the corresponding mass curve directly. The neutral-pair-only crossing is 768.1 GeV. The original 750 GeV was the last passing point on a coarse grid.

## Reproduction and checks

Run these commands from the folder containing `solution.md`. The supplied experimental curves and compressed grids are sufficient offline.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 rpv_doublet_engine.py
python3 conversion_check.py
python3 plot_limits.py
python3 verify.py
```

For an optional re-extraction run `RPV_PDF_DIR=./papers python3 extract_limits.py --fetch` before the four commands. `data/sources.json` supplies the exact versions, URLs and digests. The tested software was Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3, Matplotlib 3.10.8, PyMuPDF 1.28.2 and Pillow 10.4.0. The last two packages serve the extraction only. I also consulted the PDF text with `pdftotext` and checked the Python files with Ruff. I used `latex2mathml` to check the Markdown equations.

A clean rebuild reproduced the experimental input JSON, both generated rate tables and the figure byte for byte. The format checker reported `format ok`. Separately, `verify.py` integrates the decay with an explicit electron angle and production in two parton momentum fractions. It brackets the 30 mm crossings in 1042–1043 GeV and 1040–1041 GeV, respectively. The largest relative rate difference for the tested channels and sums at 1040 through 1043 GeV was $1.92\times10^{-5}$. The geometric bounds and their assumptions are given in `conversion_geometry.md`.

## Sources and scope

* I used the supplied problem, submission, review and original files. The earlier [ATLAS variable-coupling study](https://arxiv.org/abs/2603.15007) includes a gluino–bino benchmark with two equal LQD couplings. [Dreiner et al.](https://arxiv.org/abs/2608.21033) discuss prompt pair and cascade signatures. This revision concerns direct doublet production and includes single resonances.
* The spectrum and conversion discussion uses [Martin, Eq. (8.4.16)](https://arxiv.org/pdf/hep-ph/9709356#page=108) and [Katz and Tweedie](https://arxiv.org/abs/1003.5664). The rate conventions and historical comparison draw on [Djouadi, Eq. (2.11)](https://arxiv.org/pdf/hep-ph/0503172#page=75), [Choudhury, Majhi and Ravindran](https://arxiv.org/abs/hep-ph/0207247) and [Barbier et al.](https://arxiv.org/abs/hep-ph/0406039).
* Search inputs are [ATLAS trigger-level jets](https://arxiv.org/abs/1804.03496), [CMS dijet tables](https://arxiv.org/abs/1806.00843), [CMS high-mass dijets](https://arxiv.org/abs/1911.03947), [CMS paired dijets](https://arxiv.org/abs/2206.09997), [CMS displaced jets](https://arxiv.org/abs/2012.01581) and its [separate Fig. 7 panels](https://cms-results.web.cern.ch/cms-results/public-results/publications/EXO-19-021/index.html#Figure_007), [CMS heavy charged particles](https://arxiv.org/abs/2410.09164) and [ATLAS heavy charged particles](https://arxiv.org/abs/2502.06694).
* Parton distributions are [NNPDF3.1](https://arxiv.org/abs/1706.00428) and [CT14](https://arxiv.org/abs/1506.07443) from the [LHAPDF repository](https://lhapdfsets.web.cern.ch/current/).

The solution leaves open a loop-corrected MSSM scan with inclusive weak widths, finite charged flights and detector-level efficiencies. The sensitivity gap between prompt resonances and displaced searches, other LQD choices, LLE, UDD and basis-specified bilinear violation remain outside this partial result.
