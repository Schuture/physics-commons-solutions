# PC-008303 revision report

## Main result

This partial result calculates elongation of an already nucleated β-Sn whisker given an effective transport coefficient, stress and temperature histories and a specified root geometry. For room-temperature aging, the pure Sn example with parabolic intermetallic growth ($B_S=1.76\times10^{-19}$ m²/s, $\varepsilon_i^0=-0.002$) gives 0.0871 nm/s at 1,000 s and 18.93 µm added between 900 s and $10^6$ s.

The two Si cycling examples start with a 2 µm root and no crack. Over 250 cycles from −40 to +85 °C the radius and crack half-angle vary linearly. Sliding friction is 1 MPa on the intact arc, and the oxide thickness times fracture stress is 2 Pa·m on the full perimeter. With final radius $0.15a_0$ and half-angle $0.98\pi$, the largest increment is 220.1 nm in cycle 206 at collection radius $b=100$ µm and 131.3 nm in cycle 211 at $b=12$ µm. The respective sums are 34.33 and 19.44 µm.

At $b=100$ µm, changing only the final radius to $0.50a_0$ gives a 124.4 nm peak and 26.14 µm total. Changing only the final half-angle to $0.50\pi$ gives a 167.7 nm peak and 26.13 µm total. The nearly equal totals conceal distinct histories. In the first case growth continues through cycle 250, while in the second the first zero increment occurs in cycle 218. The roughly 15% variation previously discussed concerns two choices of timing with fixed endpoints. It does not bound sensitivity to the endpoints.

The rise and fall of growth during narrowing and detachment were described by Sarobol et al. The revision limits the Eq. (1.7) comparison to gradients after partial detachment. The contribution here is a numerical annular conductance coupled to conditional aging and cycling calculations.

## Reproduction

The replacement folder includes the revised issue in `issue.md`, the comment in `RESPONSE.md`, the model and equations in `solution.md` and the partial claim in `result.json`. From the directory containing those files, run the following with Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 and Matplotlib 3.10.8 (versions used here).

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 mixed_bvp_solver.py
python3 aging_and_cycling.py
python3 endpoint_sensitivity.py
python3 polar_fvm.py
python3 generate_figures.py
python3 verify_results.py
```

For review request 1 alone, running `python3 endpoint_sensitivity.py` suffices. The four CSV files it writes in `data/` contain the 48 linear scenarios, all 12,000 increments, six fixed-endpoint timing cases and eight time-step comparisons at three resolutions. Section 5.2 and Figure 5 summarize them. For request 2, see Sections 3.2 and 5.2, Figures 2 and 4, and the gradient ratios in `data/sarobol_eq17_error.csv` under the original filename.

The numerical checks include finite elements and sector finite volumes for conductance, exponential decay and a thin-intermetallic approximation for aging, and an independent continuous-ramp integration for cycling with the recorded conductances. A clean rebuild reproduced the 12 data files and five figures byte for byte. The continuous-ramp check gave the same peak cycle in every linear case. Across those cases the largest relative differences were $8.25\times10^{-5}$ for the peak and $8.73\times10^{-5}$ for the total. The maximum single-cycle difference was 0.01563 nm. The included verifier reported `PASS: numerical cross-checks and result summaries`.

The external command `python3 check.py submission` returned `format ok`. It checks the submission format only.

## Sources and tools

- The supplied problem statement and record of partial results, original issue, reviewer requests, and original solution, Python programs and data.
- [Sarobol et al., Mitigating Tin Whisker Risks, Ch. 1 (2016)](https://catalogimages.wiley.com/images/db/pdf/9780470907238.excerpt.pdf), pp. 4–7 and 10–13, especially the sequence on pp. 12–13 and the scope of Eqs. (1.7) and (1.8).
- [Boettinger et al., Acta Materialia 53 (2005)](https://tsapps.nist.gov/publication/get_pdf.cfm?pub_id=853388), Eqs. [7]–[8], Appendix, material inputs and Fig. 17. Page references use the NIST manuscript. The reference curve reading is reproducible offline with `python3 fig17.py`. To check the recorded coordinates, supply that PDF as the script's argument with PyMuPDF installed.
- [Chason et al., Applied Physics Letters 92 (2008)](https://nepp.nasa.gov/whisker/reference/tech_papers/2008-Chason-whisker-Sn-and-SnPb.pdf), Fig. 1 and discussion, for the stress scale.
- [Wang, Blendell and Handwerker, Journal of Materials Science 49 (2014)](https://doi.org/10.1007/s10853-013-7788-5), cited for the prior result as summarized in the problem record. No quantitative data were extracted from this paper.
- Source checks used web and PDF viewing, curl, Poppler text extraction and PyMuPDF. Numerical programs and plots use the Python libraries listed above. The rebuild requires no network access.

## Remaining uncertainties

The calculations assume an isotropic film, effective grain-boundary transport and complete incorporation at a prescribed root. Root narrowing and crack growth, local kinetic coefficients, friction and oxide strength need independent determination. The comparison between the plotted and calculated creep rates in Boettinger et al. remains unresolved. Numerical agreement within this model leaves the central experimental test open. It requires measurements of stress, geometry and elongation on the same whisker during aging or over successive cycles.
