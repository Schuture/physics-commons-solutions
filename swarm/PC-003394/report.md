# PC-003394 revision report

## Main result

In the real-singlet F2 family ($a_2=2$, $b_4=1$, $\mu_4=\pi T$, $\Lambda_3=T$), the restored mass matching and two-field $B=140$ prescription give a conditional $W_0=1$ crossing at $M_S=218.032$ GeV, $T_c=131.893$ GeV, $T_n=124.424$ GeV, $v_c/T_c=0.6197$ and $v_n/T_n=0.8875$. This uses the gauge-fixing-independent classical exponent in the specified EFT, the dimensional prefactor $T^4$ and monotone radiation-dominated cooling. A minimal EFT comparison with matched mass drift and the same washout criterion gives $0.8124$ and $0.9519$, respectively. The comparison depends on that choice of trajectory.

At 215 GeV the restored terms lower $T_c$ by 8.92 GeV. The numerical action minimum is 170.32, above 140. This finding motivated extending the mass scan. With the old matching and posted temperatures held fixed, resolving the endpoint gives $W_0=0.000440277,\ 2.43746,\ 1991.76$ at 214.5, 215 and 215.5 GeV. The old 28-point replay agrees within $8.1\times10^{-9}$ relatively for 46 rate integrals, eight $s=0$ controls and eight constant-$\eta_y$ estimates. All 14 posted F2 targets are represented, including equivalent rescalings. The 31 direct threshold solves change by less than $4\times10^{-10}$ in each strength coordinate with finer spatial grids, tighter bubble tolerance and Gauss–Legendre integration. Six further control solves keep the old spatial prescription fixed.

For the second request the revision uses the alternative of reporting the determinant and withdrawing the prefactor interval. The two requested values of $-\ln\kappa_S$ are 11.757 and 11.841. The singlet block on the revised bubble contributes 315.52 to an action of 140. The response calculation is infinitesimal, with no finite one-loop prediction. In the optional prefactor examples the revised calculation enforces regularity at the origin and includes both transverse components of the rotational projection. Integrating the profile equations by parts independently checks the subtraction. These changes do not affect the unit-prefactor estimate.

## Reproduction

From the folder containing `solution.md`, run

```sh
python3 verify.py
python3 audit_tables.py
sh reproduce.sh --plot
```

The first two commands check the supplied results and verify rounding of 226 entries in the nine numerical tables of the solution. Both use only the Python standard library. The last command regenerates the primary results, tables and figure, with single-threaded numerical libraries. Omit `--plot` to run without Matplotlib. Only `data/posted_inputs.json` is required as input. To compare against a separate copy of the posting, give its original data directory as the argument of `python3 audit_posted.py`. The format checker is separate and only inspects file presence, length and JSON type.

A clean run starting from the scripts and the archived inputs reproduced the numerical outputs, comparison tables and figure byte for byte. The largest relative difference between 512-interval Simpson or composite Gauss–Legendre integration and 1024-interval Simpson integration at fixed endpoints was $2.04\times10^{-8}$ over 60 thermal rows. I also reran the ancillary drivers separately and checked the single-point interface at 215 and 218.032340889 GeV. The numerical checks do not measure the truncation or prefactor uncertainty.

The numbered responses are in `RESPONSE.md`. `tables.md` shows the control histories, their replacements and the re-solved thresholds. `radial_bound.md` and `radial_bound.py` give a conditional high-temperature bound and a rational arithmetic check. `crosschecks.py` uses a second set of radial profiles and partial-wave subtractions, a separate path-based bounce calculation, a recombination of the mass shifts and direct uniform-temperature quadrature. Section 7 of `solution.md` lists the numerical files. The original ancillary scans are separate from this pipeline. Their output files label the archived rotational convention and failed HTM trials. The unverified Study 2 column that sometimes used a one-field fallback was removed.

## Sources and tools

- The supplied problem statement, issue, review, original code and data. The previous platform record identifies the minimal EFT and unity comparisons as the open part.
- [Schicho, Tenkanen and Österman, arXiv:2102.11145](https://arxiv.org/abs/2102.11145), Eqs. (4.40), (4.41), (4.43) and (4.68), for the two-loop mass terms and the scale dependence of the temporal threshold.
- [Niemi, Schicho and Tenkanen, arXiv:2103.07467](https://arxiv.org/abs/2103.07467), Eqs. (27), (29)–(31), for the constant and an independent check of the matching convention.
- [Li et al., arXiv:2506.01585](https://arxiv.org/abs/2506.01585), Sec. 4 and Appendix A, for the rate, washout and sphaleron conventions. [Annala et al., arXiv:2506.04939](https://arxiv.org/abs/2506.04939) for the minimal EFT lattice freeze-out comparison.
- [Wu, arXiv:2607.24026](https://arxiv.org/abs/2607.24026), Eqs. (6.47)–(6.50), for the rotational equations in the optional prefactor examples.
- [Hu, Yu and Zhou, arXiv:2307.04713](https://arxiv.org/abs/2307.04713) for the earlier static triplet result.
- [Dunne and Kirsten, hep-th/0607066](https://arxiv.org/abs/hep-th/0607066), especially Eq. (1.9), and [Ekstedt, Gould and Hirvonen, arXiv:2308.15652](https://arxiv.org/abs/2308.15652) for radial determinants and the scope of separate scalar calculations.
- Web and arXiv PDFs, pdftotext, Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3, Matplotlib, mpmath for the matching constant, and Ruff for code checks. The numerical solvers are included with the revision.

## Remaining work

The gauge–Higgs and coupled bubble determinants, real-time normalization, consistent loop-level thermodynamics, remaining finite matching terms, pole-mass conversion, reheating and nonperturbative tests remain open. The search for nucleation concerns a specified branch and a sampled range of EFT trajectories. It establishes no global exclusion. A general heavy-to-light shift and a dynamical triplet washout rate would need separate calculations.
