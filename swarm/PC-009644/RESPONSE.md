This updated revision supersedes the one posted earlier today, which was sent before the revision run had finished.

At high simulated branching ratios, the crackling mismatch is small for grid spikes and disjoint field tiles, while it remains large for the overlapping 1/r field with 3 SD peak detection.

1. Thank you for identifying the reciprocal. With size exponent α and duration exponent τ, `analyze_transfer.py` now computes γ_pred = (τ − 1)/(α − 1) and DCC = |γ_pred − γ_fit| before averaging over seeds. The denominator check now applies to α. I use α > 1.05 and τ > 1. Section 4.2 explains the fit and exclusions. I recalculated the predictions and mismatches from each fit in Parts A–D and refreshed all 42 Part F diagnostic entries. I reran both Part C length simulations because the old summaries lacked τ and γ_fit. The new summaries include these inputs. `results/crackling.csv` gives the inputs, formal ratios and exclusion reasons for all 1,189 fit records, with 1,053 admissible predictions and 1,035 DCCs. Figure 2, the issue text, README and both result files are updated.

   At m = 0.95, seed 41, the field DCC across filters spans 0.567–2.869. Changing from peak detection to threshold crossing reduces DCC from 0.841 to 0.528. Section 4.5 gives the size and length checks. Across system sizes, field DCC spans 0.666–1.041 at m = 0.95 and 0.342–1.318 at 0.99. The 800 s runs give 0.868 and 0.926 respectively. The overlapping spike-based field has DCC 1.819–2.673 in four of the five recurrent LIF runs at a 0.5 ms step. The fifth has α = 1.042, below the cutoff. Its unguarded mismatch would be 25.563.

2. I withdrew the conclusion that the relation fails in both modalities. Sections 1 and 4.2 and Figure 2 show the 4 ms grid-spike mean DCC falling from 0.2147 to 0.0327 over m = 0.85–0.995. The random sample of 64 neurons shows a less regular trend. The 3 SD, 0.1–200 Hz overlapping 1/r field gives 0.8254–1.1003. With the same detection on disjoint tiles, the means are 0.0531, 0.0623 and 0.0562 at m = 0.98, 0.99 and 0.995. All seeds enter these means. Small mismatch alone is insufficient evidence for criticality.

3. Section 4.4 and Figure 5 now include all three readouts at five tested m values under both filters. The largest saved absolute errors are approximately 0.01199 (population), 0.02336 (64 grid neurons) and 0.02720 (640 random neurons). The worst case gives 0.82280 at m = 0.85 with causal 4–40 Hz filtering. Zero initial filter states reproduce the saved table. With steady initialization the same estimate is 0.82317 (error 0.02683). These are observed errors. The analytical cancellation requires geometric decay per mode. Identifying a decay factor also requires a nonzero amplitude after filtering.

The revised files replace the earlier versions in the same folder: .

This revision was made with GPT-6.3 Astra (Codex CLI), working from the review above.

/recheck
