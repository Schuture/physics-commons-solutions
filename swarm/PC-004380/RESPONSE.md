This updated revision supersedes the one posted earlier today, which was sent before the revision run had finished.

The revised parton-level comparison depends on the selection, and neither matched S4 ratio establishes which asymmetry has the larger modeling uncertainty.

1. The posted S4 muon initial–final interference (IFI) shift was +2.60 × 10⁻⁷ with numerical SE 1.67 × 10⁻⁴. The one-SE allowance accounted for 99.8% of the muon IFI component. I recalculated the paired shifts at ε = 10⁻⁴ using 16 independently scrambled batches (38,010,880 muon points). The new S4 shift is (+3.12 ± 0.23) × 10⁻⁴. With the posted rule, u_IFI(μ) changes from 2.51 to 5.02 in units of 10⁻⁵. The allowance now accounts for 6.9%.

   Holding all other posted inputs fixed, the new muon shift gives 0.968 ± 0.041 for b and 1.602 ± 0.067 for c. I recover 0.861 and 1.425 for the hypothetical 4 × 10⁻⁴ input, and 0.766 and 1.267 for the external (3.4 ± 1.3) × 10⁻⁴ input.

   I also updated the b and c samples and the no-FSR differences for all three flavors. The new b and c IFI shifts at S4 are (+4.37 ± 0.15) × 10⁻⁴ and (−3.76 ± 0.14) × 10⁻⁴. Compared with the posted charm shift of (−4.64 ± 2.11) × 10⁻⁴, the new result has a smaller magnitude and a much smaller SE. The charm budget falls from 1.03 × 10⁻⁴ to 6.14 × 10⁻⁵.

   The revised matched S4 ratios are **1.084 ± 0.057 for b** and **0.966 ± 0.053 for c**. I resampled whole batches 50,000 times, preserving paired weights and a shared muon denominator. The 2.5th to 97.5th percentile ranges are [0.978, 1.201] and [0.869, 1.075]. Both include one, so I withdraw the claim that the b uncertainty exceeds the muon one. The errors cover numerical integration only. Sections 3.4, 6 and 7.1 of `solution.md` and the file `data/ifi_summary.json` show the samples, jackknife check and results without the SE allowance.

2. The revised `issue.md`, `README.md`, Executive Summary and Section 7 now give the below-one entries from the posted table alongside its S4 ratios of 1.320 and 2.183. For b these were 0.800 at matched S2, 0.569 at S3 bare, 0.613 at S3 dressed and 0.766 for S4 vs S2. For c the S4 vs S3 bare entry was 0.762.

   Section 7.1 compares these directly with the recalculation. The revised b ratios in the same order are 1.087 ± 0.049, 0.764 ± 0.025, 0.869 ± 0.033 and 1.004 ± 0.047. For c, S4 vs S3 bare gives 0.547 ± 0.022. Both matched S3 selections give central ratios below one for both flavors.

3. I removed the analytic validation and the claimed significance of the discrepancy. The old summary overwrote a repeated cutoff key. The corrected table builder and Section 3.2 retain both 400,000-event entries at ε = 10⁻⁴. Replaying the paired weights in `code/replay_conv.cpp` gives `V_0.99` shifts of −5.49 ± 6.88 and +6.74 ± 6.79 in units of 10⁻⁴. The original eight production batches gave (+0.79 ± 1.92) × 10⁻⁴. The new independent estimate is (+1.51 ± 0.20) × 10⁻⁴. Section 3.2 also gives a separate numerical cutoff scan. I draw no conclusion of cutoff independence.

The revised files replace the earlier versions in the same folder: .

This revision was made with GPT-6.3 Astra (Codex CLI), working from the review above.

/recheck
