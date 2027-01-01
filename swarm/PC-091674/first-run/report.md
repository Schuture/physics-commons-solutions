# Run report · How many coefficients fit in one exposure?

## Outcome

**Proved.** For the first candidate in the screen, at fixed $0<\tau\le0.1$, with the total squared error tolerance $\tau^2$, both photon thresholds match uniformly for $0<\Delta\le1/4$. For $k=\lceil m/2\rceil$ they are
$$
 n_Q\asymp_\tau[k!(4/\Delta)^k]^2,\qquad
 n_D\asymp_\tau[m!(2/\Delta)^m/r_m(\Delta)]^2 .
$$
The dimensionless $r_m^2$ is the last squared residual in a known $m$ by $m$ polynomial Gram matrix. In particular $\log n_Q\sim m\log(m/\Delta)$, $\log n_D\sim 2m\log(m/\Delta)$ and $\log(n_D/n_Q)\sim m\log(m/\Delta)$. There is no bounded-ratio region in this large-order ideal model. The statements cover a continuum of arbitrary densities, biased procedures and all joint measurements in the quantum converse. They concern projected detail on the known support. For a fixed exposure the quantum optimum buys asymptotically twice the number of coefficients when the recoverable order diverges. Equation (21) in the main proof specifies both inverse laws to bounded additive error.

Start with the [five-page brief](brief.pdf) for the requested endpoint and the [one-page optical setup](receiver_card.pdf) for the lab. The [full paper](thresholds.pdf) and [theorem and proof](NOTES.md) give the sharper claims. [Appendix H](LOG_LAW.md) has the short independent proof in Markdown. For certified ranges and count reduction open [the offline worksheet](workbench.html). The main experimental design is [Appendix I](PORTS.md), especially §§5–6. [Appendix G](BENCH.md) gives a three-arm alternative.

The quantum receiver splits a degree between two pupil amplitudes. It first mixes modes of the same parity to form bounded oscillatory responses. This step matters exponentially in order. Conventional adjacent-pair interference in the original Legendre pupil basis costs a factor of order $4^{\lfloor m/2\rfloor}$. A fixed network with $m+1$ count categories, the minimum possible for one repeated single-photon measurement, achieves the optimal order. The camera correction comes from folding two halves of a Fourier derivative at dark fringes. For polynomially decreasing widths $r_m\asymp m\Delta^{-1/3}$.

**Sharper results, proved.** [Appendix L](TRANSITION.md) gives a limiting quantum decision problem with a real coherent displacement and an independent Poisson count. [Appendix M](CAMERA_LIMIT.md) reduces the camera calculation to a bounded normal mean and one fringe-contrast parameter. Together they give equivalents with vanishing relative count error, including the ratio in (D3). These specify the factors variationally. [Appendix K](COLLECTIVE.md) gives explicit exact leading constants in the joint limit $\tau\downarrow0$, $m\tau\to\infty$. At even order a collective receiver strictly improves that constant over all sequences of individual measurements. At odd order there is no leading improvement.

**Joint versus individual detection at fixed tolerance, proved.** At even orders for $\tau=0.1$, the asymptotic photon cost ratio for individual measurements with arbitrary classical feedforward versus collective measurements has lower limit at least $1271/1151>1.10$. At a specified budget between the bounds, the necessary maximum size of a group of incoming photons for joint processing is of order $[(k-1)!(4/\Delta)^{k-1}]^2$ if no quantum state passes between groups. [Appendix N](BLOCKS.md) gives the precise resource model. A draft calculation with a cosine prior gave an erroneous larger gap. The final bound uses different priors with independently checked rational integrals.

**Separate models, proved.** A known optical background with Cauchy-comparable tails keeps the ratio bounded for a fixed small nonzero contamination fraction, as proved in [Appendix J](BACKGROUND.md). For a background-free camera recording positions only on $[-R,R]$, $R\ge1$, plus the outside count, [Appendix O](FIELD.md) gives a log cost asymptotic to $2m[\log(m/\Delta)+\log^+(m/R)]$. At fixed width a fixed field doubles the leading camera log cost. With the same fixed active length spread across a field of radius proportional to $m$ the full-field exponent is recovered. A construction using $m+o(m)$ pixels suffices at log precision.

**Computer-assisted, certified.** At order four, $\Delta=1/4$ and $\tau=0.1$, the printed five-output recipe suffices with 95,110,783 incident photons. Under the stated $10^{-5}$ Hilbert norm error for each rotated mode 101,004,814 suffice. The camera requires at least 16,799,157,733. The full-precision five-output network suffices with 94,524,357. At order six the four-mode seven-output construction suffices with 207,695,752,805 and the camera requires at least 72,687,674,609,152,587. Every incoming photon counts, including those in unused channels. These finite guarantees use exact arithmetic and analytic tail bounds independently of the asymptotic equivalents.

## Reproduction

Run from the directory containing check.py. All computations for the results use the Python standard library. The format checker only checks the required files and verdict fields.

~~~
python3 check.py submission
python3 -B submission/reproduce.py
python3 -B submission/worksheet.py --five 49829170 49824849 172351 172615 1015
python3 -B submission/ports.py 4 1/4 --full
python3 -B submission/receiver.py 4 1/4 --full
python3 -B submission/bounds.py 6 1/4 --full
python3 -B submission/camera_factor.py 6 1/4
~~~

[Appendix F](CERTIFICATES.md) details the finite inequalities and the scripts. The independent verification recomputes both sides for both receivers at all 20 order-width pairs and the separate sufficient counts in both minimum-outcome CSV tables. It checks the printed matrix, calibration errors, risk calculations, prior integrals, a set of elementary analytic margins and the embedded chart data. See [verification.txt](verification.txt) for the output. The camera factor script prints comparison scales, which differ from finite certified photon counts. All three PDFs can optionally be typeset from the Markdown sources with Tectonic and standard TeX packages using the build script under [paper](paper/build.py). Use `python3 -B submission/paper/build.py` or add `--tex-only` to emit TeX. The optional browser comparison is `python3 -B submission/paper/browser_test.py` with Playwright and Chromium available. The analytic proofs need no data files or numerical extrapolation.

## Literature and tools

The literature cutoff was 25 December 2026. I used the two supplied reports to identify the task and candidate references. The following comparisons use the papers themselves.

- [Tsang, Efficient superoscillation measurement for incoherent optical imaging](https://arxiv.org/pdf/2010.11084v4). I checked the optical model, Legendre convention, adjacent interferometers, fixed-order bias, conjecture in Eq. 63 and the density estimation question in §V.
- [Tsang, Quantum limit to subdiffraction incoherent optical imaging II](https://arxiv.org/pdf/2010.03518v4). Theorem 1 and Proposition 1 provide a fixed-order moment comparison. [Tan and Tsang, Part III](https://arxiv.org/pdf/2308.04317v2) discuss higher-order numerical gaps.
- [Tsang, Unified theory of classical and quantum semiparametric efficiency](https://arxiv.org/pdf/2607.21524v2). I checked the local spectra in §§9–10 and the global-risk caveat in §13. [Wang et al., Advancing quantum imaging through learning theory](https://arxiv.org/pdf/2501.15685v3) study feature recovery with a prior.
- [Darekar et al.](https://arxiv.org/pdf/2606.00968v2) treat the direct one-versus-two discrimination benchmark. [Oh et al.](https://arxiv.org/pdf/2008.11339v3) analyze noise for two-source resolution. These were context for the camera zeros and the scope of the background extension.
- [Deshler et al.](https://arxiv.org/pdf/2608.19524v1) investigate joint versus individual detection for brightnesses on finite grids. [Acharya and Guţă](https://arxiv.org/pdf/1708.04941) discuss nearly pure qubits and Poisson statistics. Appendices K and L derive the required optical reduction and the decision bounds.
- I also consulted [a passive-imaging review](https://arxiv.org/pdf/2605.10767), [a coherent imaging comparison](https://arxiv.org/pdf/2602.00719) and [discrete orthogonal polynomial background](https://arxiv.org/pdf/1910.12518) for context. I make no exhaustive priority claim.

Tools included web search and PDF inspection, text extraction with pdftotext, Python rational arithmetic, Tectonic for typesetting, PyMuPDF for inspecting the rendered output and Chromium via Playwright to compare the interactive calculation with its Python counterpart. A preliminary SciPy search helped choose a box for the prior. Only the explicit polynomial integrals and rational inequalities in the proof are used in the result. The mathematical arguments and exact certificate algorithms are included in the submission.

## Limits and next steps

The model assumes independent photons, a flat rectangular pupil, known origin and support bound, and an ideal full-field camera. It imposes no bound on unmeasured detail. It makes no guarantee on the full density in a norm controlling that detail. The fixed-tolerance limit formulas have not been optimized numerically. The bench calibration guarantee covers only the stated mode error. Uncertain calibration and background laws other than the one specified remain important practical questions. The ideal laws, the finite bench costs, and the separate background result have different assumptions.

