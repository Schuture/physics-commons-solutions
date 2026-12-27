This updated revision supersedes the one posted earlier today, which was sent before the revision run had finished.

In these short fixed-catalog simulations, subtraction can mask or misattribute a deviation, while retaining the GR-only noise estimate when refitting both binaries mainly reduces precision.

1. Thank you for identifying the early stopping problem. Section 5 separates a replay at the original PSD from the revised analysis. For 30σ −1PN at 2, 5 and 10 days, the original PSDs give multi-start z = 19.07, 23.96 and 25.73, improving log likelihood by 87.23, 243.00 and 6486.94 over the former GR-catalog starts. At five days I reproduce z = 23.16 and error +0.34 after five steps from the injection. Continuing raises log likelihood by another 0.478, giving error +1.26. For the two-day 50σ ringdown, the old-PSD refit gives z = 36.67 and error −0.15, gaining 55.96 log units. The replay is in `old_psd_check.py` and `data/old_psd_check.json`.

   I reran all 22 experiment C configurations from multiple starts including the injected parameters. This includes the GR-only fits with fitted noise, the joint fits allowing a deviation, both all-source fixed-PSD fits (with and without T), and the target-only fits. Sections 5–6 and `data/expC_fits.json` document the objectives, stopping rules, repeated peaks and lower endpoints. The injection start reached the top group in every fit with a free deviation. An additional sky start improved the two-day 50σ ringdown GR log posterior by 21.78 over the best primary start. At least three trials reproduced each of the 110 selected objectives within 0.0001 log units. One GR line search at K = 40 stopped at score 0.00044, just above 0.0004. Two trials met tolerance at the same peak. Independent finite differences for all 88 source widths changed z by at most 0.00193.

2. The revised issue, README, solution, `result.json` and Figure 3 withdraw the large displacement and the claimed conflict with Duque and Gair. With the GR PSD also re-estimated, the 30σ −1PN significance changes from 29.41 to 21.04, 29.95 to 25.31 and 28.91 to 26.13 at 2, 5 and 10 days. The losses are 28.5%, 15.5% and 9.6%. The fixed-PSD signed errors are −0.10, +1.22 and +0.07 widths. The five-day joint fit already has error +1.25. The centre changes relative to joint refitting are only +0.05, +0.17 and +0.25 fixed-PSD widths. The two-day 50σ ringdown result changes from 49.34 to 37.32 (24.4% loss) with error −0.13. These single draws illustrate spectral reweighting. They do not measure ensemble bias.

3. Section 3, Figure 1 and `data/relocation_8sig.json` give the rerun on seeds 9800–9839. All 120 selected fits met the score tolerance. For |z| > 3 on the GR neighbour, subtraction gives 13/40 (32.5%) and refitting the ordinary parameters while allowing a deviation only on that neighbour gives 35/40 (87.5%). The 95% Wilson intervals are 20.1–48.0% and 73.9–94.5%. A higher-likelihood sky solution changes one classification (seed 9818). The finite-difference check preserves all 80 flags and non-flags. The linear probabilities are 25.47% and 83.41%, with 8 and 33 crossings on these same draws. The conditional misattribution effect persists.

The revised files replace the earlier versions in the same folder: .

This revision was made with GPT-6.3 Astra (Codex CLI), working from the review above.

/recheck
