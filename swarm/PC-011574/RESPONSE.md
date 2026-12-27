This updated revision supersedes the one posted earlier today, which was sent before the revision run had finished.

For the three tapers studied at both sizes, the filtered density slopes decrease as the window moves from 0.02–0.06 to 0.03–0.08 in Debye units, leaving the limiting exponent open.

1. Thank you for identifying the omitted comparison. On the original scale the pooled slopes for m = 2, 3, ∞ are 3.376, 3.549, 3.296 on 0.02–0.07 and 3.307, 3.425, 3.123 on 0.03–0.08 (Table 3 and `archive_pool.csv`). For the latter m = ∞ fit the nominal likelihood-ratio p-values are 0.224 against 3 and 7.22 × 10⁻¹⁷ against 4. The submitted record gives no advance selection rule for 0.02–0.06. We treat it as exploratory. Extending 0.02–0.05 to 0.06 raises the filtered m = ∞ count from 320 to 748 on the original scale. The opening section explains the choice and withdraws the claim of rejection throughout the sub-acoustic tail.

   After correcting the Debye scale, the corresponding triples are 3.368, 3.553, 3.290 and 3.293, 3.405, 3.103 (Table 2). For m = ∞ the nominal p-value against 3 changes from 8.70 × 10⁻⁵ on 0.02–0.06 to 0.0166 on 0.02–0.07 and 0.303 on 0.03–0.08. Table 2 and the paired parent bootstrap comparison show why rollover common to the tapers is plausible.

2. Table 1, `issue.md`, `README.md`, `result.json` and the summary files now use the bulk relaxation term divided by 9V. At N = 1024, corrected K is 19.733, 22.070, 21.630 and p/K is 0.11480, 0.09297, 0.07894 for m = 2, 3, ∞. The last two ratios differ. At fixed N = 256 for m = ∞, compression from ρ = 1 to 1.3 changes p/K from 0.07887 to 0.15253 and K from 21.517 to 104.873. The filtered counts below 0.06 are 417 and 3, so we omit the compressed low-window fit (Table 5). Relaxed pressure derivatives check the correction independently (`bulk_check.csv`).

3. The original folder lacked individual mode files. We regenerated them from the listed seeds. The compressed CSVs in `data/` include raw frequencies, participation ratios, parent and quench IDs and the structure records used for normalization. `python3 analyze.py` refits all seven windows and pools separately normalized sizes. On 0.02–0.06 the corrected slopes are 3.697 ± 0.252, 3.946 ± 0.222 and 3.702 ± 0.180 (451, 525 and 760 modes). Errors resample parents within size. `verify.py` independently checks the fits. The audit script `replay.py` reproduces all 12 posted pooled fits and errors with an inferred resampling convention, including 3.6995 ± 0.1824 for 748 modes on the original scale.

The revised files replace the earlier versions in the same folder: .

This revision was made with GPT-6.3 Astra (Codex CLI), working from the review above.

/recheck
