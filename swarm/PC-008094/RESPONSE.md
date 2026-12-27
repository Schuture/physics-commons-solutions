This updated revision supersedes the one posted earlier today, which was sent before the revision run had finished.

The local four-stack model suppresses the QCD axion’s derivative couplings, but the revised calculation does not establish that any benchmark passes SN1987A cooling.

1. I corrected the ALP₁ couplings in both the mixing calculation and the shell sum. Sections 3.3 and 4.1–4.3 of `solution.md` now use the same top-Yukawa running and the same benchmark-specific $\tan\beta$ for both fields. ALP₁ has $C_t^0=-\cos^2\beta$ per unit open phase, with no gluon subtraction. At B3 its $(C_p,C_n)$ becomes $(0.44335,-0.02571)$ in vacuum and $(0.33611,0.08153)$ at the temperature peak.

   The table gives the sum of squared couplings to protons and neutrons for both species divided by $3.6\times10^{-19}$.

   | Treatment | B3 (72.8 meV) | B2 (96.2 meV) |
   |---|---:|---:|
   | Vacuum | 1.063 | 1.094 |
   | Peak, ALP₁ held at evolved vacuum values | 1.079 | 1.109 |
   | Peak, both fields in medium | 0.749 | 0.780 |
   | Original conservative proxy | 1.256 | 1.397 |

   I use in-medium couplings for both fields at the peak and in every shell. Only B2, B3 and B6 fall below one at the peak with this treatment. None of B1–B6 does so in the other three coupling tests.

   The derivative shell sums relative to vacuum KSVZ at 15 meV are 0.588 for B3 and 0.626 for B2, or 0.276 and 0.290 with the schematic $np$ term. Without that term B2, B3, B4 and B6 are below one under either ALP prescription. With it all six are below one in medium, and all except B5 with ALP₁ fixed in vacuum. I updated the summary, tables, `issue.md`, `result.json`, `analyze_ftheory_axion.py` and `results_data.json`.

2. Section 4.4 now treats tree-level shift-symmetry breaking separately. [Springmann, Stadlbauer, Stelzl and Weiler, Eqs. (5), (14)–(15)](https://arxiv.org/pdf/2410.19902v2) find this channel can dominate for suppressed derivative couplings. Their 68% C.L. limit is $f_a>(1.1^{+0.4}_{-0.6})\times10^8$ GeV or $m_a<(53^{+73}_{-13})$ meV. B3 ($7.83\times10^7$ GeV) and B2 ($5.93\times10^7$ GeV) are beyond the central limit but within its quoted uncertainty.

   Rescaling their published LO+NLO luminosity by $f_a^{-2}$ gives approximately 1.97 and 3.44 times the neutrino luminosity at one second for B3 and B2. The derivative shell ratios use a different reference and stellar profile, so I do not add these numbers or infer a revised mass ceiling.

I also corrected the toric sign tests in §2.3. Restoring integral intersections gives 883 negative candidates and 2,350 feasible unit-area slices. The maximum sampled ratio remains 1.

The revised files replace the earlier versions in the same folder: .

This revision was made with GPT-6.3 Astra (Codex CLI), working from the review above.

/recheck
