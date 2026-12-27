# PC-012045 revision report

## Main result

At three electrons per dimer, U = 3.7 eV and J = 0.6 eV, two-site RISB in the 2D Luo model gives an M-point zero-frequency diagnostic of −0.03547 eV without subtraction and +0.09515 eV with self-consistent HF subtraction. The corresponding quasiparticle maxima are −0.02561 and +0.06529 eV. All four numbers use the same 96 × 96 mesh and inverse smearing of 145 eV⁻¹.

The original +0.070 eV HF-subtracted ED-CDMFT estimate is indicative only. The four-bath checkpoint gave −0.121 eV, and the positive six-bath rerun gives +0.06985 eV at residual 0.000848 eV with an impurity filling of 2.58656 for lattice filling 3. Allocating the same six poles as (2,1,2,1) in (x+, z+, x−, z−) order gives −0.09649 eV with residual 0.000915 eV and impurity filling 2.87466. An extended four-bath calculation gives −0.12105 eV at residual 0.000957 eV. This sign sensitivity prevents independent confirmation of the HF-subtracted crossing. Taking one update with larger state limits and a weight cutoff of 1e−6 preserves both signs but raises the positive layout’s residual to 0.001496 eV, above tolerance.

A separate HF-subtracted eight-bath test reaches +0.06778 eV at residual 0.000439 eV with impurity filling 2.82212 in a single-state approximation. The lowest other sector found in a 21-sector scan lies 8.65 meV higher. Its relative weight of 0.285 for one state explains the thermal caveat. At 200 Lanczos steps a bath refit gives residual 0.000328 eV. Starting instead from the positive six-bath run gives +0.06774 eV, residual 0.00000110 eV and filling 2.82226. Both eight-bath runs pass the limited sector scan. The tracked state in the first scan has just 48.3% of the sampled thermal weight when spin-reflected partners are included. A six-bath fixed-sector control fails its energy check and is excluded from the evidence.

At U = 3 eV, the Luo model without subtraction gives a lower even quasiparticle band filling of 1.999997 at J = 0 and 1.777443 at J = U/4. The zero-Hund result differs from the Fmmm study. With self-consistent HF subtraction those fillings become 1.698752 and 1.856763. The relative HF shift changes sign between those settings. Partial substitution of the reported local parameters does not reproduce the full dispersion. The solution compares the interaction paths and distinguishes orbital occupations, quasiparticle occupations and spectral measurements.

Of 33 additional initial conditions at 11 dimer settings, 31 recover the original sign diagnostic within 1e−7 eV. One attempt missed tolerance and one found a higher internal-energy solution with inverted orbital populations. A separate rerun of the illustrative trajectory found a failed default solve at hopping scale 1.08 without subtraction. Continuation from the preceding scale gives −0.04034 eV with residual below 1e−12. Figure 3 uses this root. These are sampled model results and do not determine a pressure threshold.

## Reproduction and evidence

From the parent of the revised folder use the following commands.

```bash
python3 check.py submission
bash submission/reproduce_all.sh --check
```

The first checks file format only. The second checks saved numerical results and regenerates the three figures. The site-basis implementation in `verify_embedding.py` independently reconstructs all 53 two-site embeddings. `verify_review.py` also checks the integrated band fillings and extrema of 63 RISB points using the full square lattice and checks the ED diagnostics directly from the saved self-energies. For a new numerical run, `bash submission/reproduce_all.sh --review` repeats the targeted calculations. Use `--all` to regenerate the historical sweeps as well. These two longer options overwrite data. The original full sweeps were retained where applicable, without rerunning every historical case in this revision.

Fresh runs of the first 59 revised comparison points and the hopping test reproduced the numerical data. Four more points compare the HF prescription on the Hund cuts. The tests use Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 and Matplotlib 3.10.8. Computations used single-threaded numerical libraries. No network access is needed to run the tests. The numerical outputs, scripts and checks belong to the revised folder. An independent check of the sign criterion is given in section 1.2.

The format check returned `valid: true` and `format ok`. In a clean copy, `--check` passed the atomic tests, sector and density checks, band integrations and independent embedding tests. Regeneration left the three figure files byte-for-byte unchanged. The largest constraint residual in the separate embedding check was 3.86 × 10⁻¹¹. These are checks of the supplied approximations.

## Sources consulted

I used the supplied problem, posted issue, reviewer comments and original software and data. I used web search, arXiv articles and source files to check the comparisons. The approximate reference occupations in section 3.1 are readings of plotted symbols, distinct from the computed data in the tables.

* [Lechermann, Bötzel and Eremin](https://arxiv.org/abs/2503.12412v2), sections II and III.1–III.3, Fig. 4 and [source with the supplemental material](https://arxiv.org/src/2503.12412v2).
* [LaBollita, Millis and Gingras](https://arxiv.org/abs/2606.07199v1), Figs. 1 and 2 and supplement S3.
* [Zong, Yu and Li](https://arxiv.org/abs/2605.10101v2), Eq. (4) and Fig. 2.
* [Luo et al.](https://arxiv.org/abs/2305.15564) and [Sakakibara et al.](https://arxiv.org/abs/2306.06039) for the model inputs.
* [Ryee, Witt and Wehling](https://arxiv.org/abs/2310.17465) for the single-site and cluster comparison.
* [Inoue et al.](https://arxiv.org/abs/2503.12925) ([published paper](https://doi.org/10.1038/s42005-026-02511-z)) and [Zhou, Song and Lu](https://arxiv.org/abs/2608.02261) for the calculations in the earlier platform record.

## Still open

The discrete-bath and saddle-point checks do not select a physical subtraction, pressure-specific crystal field or interbilayer dispersion. The possible role of in-plane correlations and frequency-dependent screening remains. The existence and extent of a γ sheet in pressurized bulk La₃Ni₂O₇ remain open.
