# PC-012516 revision report

## Result and limits

This partial result concerns a spatially uniform photonic time crystal with one damped Lorentz oscillator. The resonance alternates between 1.5 and 2.5 for equal times, in plasma-frequency units.

- The electric and magnetic harmonic reductions are isospectral. Replacing one field by the other changes the ordinary biorthogonal connection through a frequency-dependent map. At an even cycle's symmetry centre, the magnetic operator is complex symmetric. A transpose-normalized eigenvector on a simple closed band returns up to a sign. For band 1, period 4 and the contour with imaginary part $-g/4$, the 24 samples from $g=0.02$ through $0.25$ give electric deviations of $0.006419\pi$ to $0.096841\pi$ and a maximum magnetic residual of about $7.32\times10^{-9}\pi$.
- The lossless matter-like interval is approximately $(0.614164,0.830238)$. At $w=0.622$ the original first grid hits $0.040$ and $0.1025$ refine to $0.039841$ and $0.100203$ for loss of dominance and real-pair coalescence. At $w=0.749$ the corresponding thresholds are $0.268330$ and $0.349390$. The growing part ends near $g=0.172719$, while a split real pair persists in a moving interval. The two moving boundaries approach one another near $g=0.431124$, and the scan resolves a split pair again at $0.435$. The scans cover 441 momenta and 184 losses.
- The photon-like example at $T=6$ measures a finite contrast. With 20 cycles per side and $g$ increasing from 0 to 0.05, the contrast rises from 2.32 to 5.33 at $w=0.5984$ and from 2.14 to 5.54 at $w=0.599$.

The phase comparison rules out inferring a representation-independent loss of quantization from the electric loop alone. The observed contrast does not establish topological protection. A bulk–boundary rule tied to a physical transport law, excitation and material termination remains open, as do wider tests of dispersion and disorder. The gap map is numerical. It resolves the sampled branch, without ruling out finer structure between samples.

## Reproduction and checks

The submission folder contains the replacement issue in `issue.md`, the two-point reply in `RESPONSE.md`, the derivation in `solution.md` and the machine-readable claim in `result.json`. From the submission folder run

```bash
python3 solve_pc012516.py
python3 verify_pc012516.py
python3 plot_pc012516.py
```

The rerun used Python 3.10.19, NumPy 2.2.6 and SciPy 1.15.3. Only the optional figure requires Matplotlib (3.10.8 here). The solver uses a single numerical thread and seed `20261225`. It writes the detailed `results_pc012516.json`, the summary and six CSV tables. The verifier also runs directly against the supplied data. It compares CSV and JSON entries, recomputes the principal phase rows with augmented matrix pencils, and checks the time-domain thresholds, exit phases and contrasts in electric-displacement coordinates using Taylor propagation. Its numerical checks are recorded in `verification.json`. The separately supplied `python3 check.py submission` checks file format only.

The clean rerun passed the independent checks. For the six main phase rows the largest discrepancy with the augmented calculation was below $4\times10^{-14}\pi$. The verifier sampled 80,448 interior points in the fixed-momentum scan and 4,416 in the moving interval. All independently bracketed thresholds at eight momenta agreed within $10^{-9}$ in $g$. For 76 finite-time exit phases the largest difference was below $3.2\times10^{-12}$ rad. These comparisons check numerical consistency at specified resolutions. They do not bound the continuum truncation error.

## Sources and tools

The supplied problem statement, issue, review, original derivation, Python code, JSON and tables define the scope, conventions and starting values. The following sources were consulted for physical and bibliographic context.

- [Dixon et al., Revisiting “Edge States” in Photonic Time Crystals](https://arxiv.org/pdf/2612.01973) describes the Lorentz model and lossless incomplete-gap example.
- [Xiong et al., Observation of wave amplification and temporal topological state](https://arxiv.org/pdf/2507.02223) gives the transmission-line phase and interface comparison.
- [Yang et al., Disorder induced topological phase transition in time photonic crystals](https://arxiv.org/pdf/2612.23628) supplies the dispersionless disorder control and log-ratio criterion.
- [Hooper, Partial Quantisation of Non-Hermitian Berry Phases in Time-Varying Media](https://arxiv.org/pdf/2605.10329) provides context on the real part of a non-Hermitian phase. The field comparison here follows from the two explicitly specified harmonic operators.

The numerical values for the revision were computed from the supplied model. The main calculation uses SciPy matrix exponentials, Fréchet derivatives, eigenproblems and scalar root finding with NumPy array operations. The independent calculation uses generalized eigenproblems and scaled Taylor series. No external numerical datasets are required.
