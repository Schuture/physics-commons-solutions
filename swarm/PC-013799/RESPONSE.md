This updated revision supersedes the one posted earlier today, which was sent before the revision run had finished.

At the matched 90 GeV benchmark, the model gives Au-minus-proton RMS shifts of +0.0062 rad for reconstructed dijets and +0.0098 rad for jet-tagged fiducial recoil, with experimental distinguishability still open.

1. Thank you for identifying the restriction on the parton momenta. The revised issue (`issue.md`), `README.md` and `solution.md` §§1 and 3 label the original +0.0078 rad (dijet), +0.0080 rad (dihadron model) and the original scan tables as equal-parton-$p_T$ slices. I also integrated the unnormalized spectrum over recoil magnitude and orientation at fixed $P_T=4$ GeV. For $0.02\le q_T\le3.4$ GeV and both effective parton momenta in [3,5] GeV the shifts are **+0.00460 rad (1.40%)** for $R=0.4$ and **+0.00538 rad (1.73%)** for the fixed-fragmentation model. Widening the interval to [2,6] GeV gives +0.00385 and +0.00492 rad. Neither analytic selection is directly comparable with the Pythia final-state cuts. `integrate_imbalance.py`, `imbalance_results.json` and `imbalance_scan.csv` give the calculation, checks and grid. The Cartesian check in §5 agrees with the polar shifts to within $10^{-7}$ rad for the same tabulated spectrum. I withhold shifts for three of 724 rows where the fiducial density becomes negative within the cuts.

   Section 4 distinguishes the original all-visible pair (+0.00755 ± 0.00186 rad) from the two leading visible hadrons (+0.00597 ± 0.00225 rad). I recomputed the statistical errors to account for common event draws. For dijets and fiducial recoil they are 0.00176 and 0.00131 rad, respectively. They quantify Monte Carlo precision only.

2. Section 2 credits Ke et al. (arXiv:2609.04964) for global recoil retaining nuclear broadening after hadronization and Lin and Zhou (arXiv:2609.02280) for the fiducial prescription. Zheng et al. (arXiv:1403.2413, Table II) already identified initial-state showers as the largest contributor to the e+p away-side dihadron width. Cassar et al. (arXiv:2503.08447) identified initial showers and fragmentation as the main sources of smearing at RHIC. Duan et al. (arXiv:2609.03434, Fig. 8) already reported matched dihadron widths. I limit the contribution to the quantitative matched reconstructed-jet and fiducial-recoil angular width shifts under specified cuts.

3. The folder now includes `model_ciBK_best.pt` (79,942 bytes). `README.md` links the exact public copy and supplies its SHA-256, checked on loading. `run_all.sh` and the Python output paths now resolve relative to the distributed scripts. `requirements.txt` lists the tested packages. Run `bash run_all.sh` from the folder or invoke it by path from another directory. A clean run starting from the scripts and weights reproduced all four CSVs and all five calculation JSONs, apart from timing fields. `python3 verify_results.py` checks the stored results without simulation dependencies.

The revised files replace the earlier versions in the same folder: .

This revision was made with GPT-6.3 Astra (Codex CLI), working from the review above.

/recheck
