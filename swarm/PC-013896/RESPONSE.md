This updated revision supersedes the one posted earlier today, which was sent before the revision run had finished.

We now report a finite-spacing classical SU(3) estimate with separate scale and plateau uncertainties, alongside preliminary 4D results through 3 GeV.

1. Section 4.1 of `solution.md` and Fig. 1 now compare our estimate with the preliminary fit by M. Barroso, G. D. Moore and J. H. Weber, [*Sphaleron Rate from Lattice Gauge Theory*, Lattice 2023](https://indico.fnal.gov/event/57249/contributions/270661/attachments/169511/227503/PosterLattice2023.pdf), Eq. (7) and Fig. 4. The poster reports preliminary 4D results from 0.2 to 3 GeV with near-physical light quarks. With the same fixed-three-flavor four-loop running used in our model, its continuum term $14.6(6)\,\alpha_s^4(1.6\pi T)$ gives $\Gamma_s/T^4$ of 0.02480, 0.01097 and 0.00733 at 1, 2 and 3 GeV. These are 2.776, 2.633 and 2.578 times our central values and 1.048, 1.227 and 1.307 times our upper scale edges. The 4.8% excess at 1 GeV is comparable to the 4.1% coefficient uncertainty. All three central poster values lie inside the wider range obtained by varying scale and plateau together. `poster_comparison.csv` gives the inputs and ratios. Sections 1 and 5 and the revised issue acknowledge preliminary 4D evidence above 0.57 GeV. A controlled continuum result at physical masses remains open.

2. Sections 2–3 and Fig. 3 now identify the 23 fitted runs as finite-spacing measurements. All four below $\tilde\sigma=0.29$ (0.04, 0.08, 0.10, 0.15) use $aN_cg^2T=1.5$. The central three-flavor estimates require $\tilde\sigma=0.0763$–$0.2003$ over 0.5–100 GeV. We separate the nominal $G_0=7.05\pm0.42$ fit error from scale variation and a plateau systematic. The alternative lag-slope fit gives 6.17. The Hamiltonian comparison in [Moore and Tassler, Table III](https://arxiv.org/pdf/1011.1167) gives 7.81–11.45 for spacings 0.6–1.5.

   Section 2.3 and Fig. 5 give a separate check at $\tilde\sigma=0.10$. Using 12 independent chains at each of $aN_cg^2T=1.2,1.5,2.0$ gives rescaled rates $F$ of 5.77 ± 1.01, 7.22 ± 2.09 and 7.89 ± 1.26, respectively. The finest-spacing mean falls 0.35 below the 6.12–11.15 range from the slope and Hamiltonian scenarios, less than one standard error. We include these new means in the sensitivity analysis and keep them outside the fit. Propagating $G=5.81$–$11.45$ at $\mu=2\pi T$ gives plateau ranges [0.007389, 0.01430], [0.003448, 0.006627] and [0.002355, 0.004507] around the central rates 0.008934, 0.004164 and 0.002842 at 1, 2 and 3 GeV. These are sensitivity ranges. `rates_2p1.csv` reports each variation separately. Section 4.2 treats the power-law comparison as descriptive. We withdraw the earlier claims of continuum control and statistical exclusion.

3. The corrected citation in `issue.md`, Section 1 of `solution.md` and `result.json` is C. Bonanno, F. D'Angelo, M. D'Elia, L. Maio and M. Naviglio, [*Sphaleron Rate of $N_f=2+1$ QCD*](https://arxiv.org/abs/2308.01287), Phys. Rev. Lett. 132, 051903 (2024).

The revised files replace the earlier versions in the same folder: .

This revision was made with GPT-6.3 Astra (Codex CLI), working from the review above.

/recheck
