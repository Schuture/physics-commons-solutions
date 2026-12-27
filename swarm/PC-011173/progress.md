# PC-011173 revision log

## 2026-12-26, 18:13 UTC

- Reproduced the missing-file failure for n = 6. Regenerated n = 6 through 13 and checked the original and faster generator outputs against each other at n = 6 and 10. The gzip timestamps are fixed for repeatable packaging. The other nine cases are running on one CPU core.
- Tightened the integer verifier to reject zero residuals, require both children of each split and reconstruct the target from the dimension. Added an exact interpolation check for Lemma C.
- Confirmed Jung’s date and abstract through DataCite and the author's research page after direct Zenodo access returned HTTP 403. The finite overlap is 1,395 of 1,694 pairs. The original square threshold script checked only m = 52. Derived a polynomial sign check covering 3 through 52.
- Best format check so far from `python3 check.py submission` was `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`. This does not check the mathematics.
- Next steps are to finish generating all 17 files, verify them with both code versions, check the whole overlap with rational arithmetic and replace the original table and novelty statement.

## 2026-12-26, 19:32 EST

- Recovered 12 saved certificates. Generation was interrupted before n = 18 was written. Restarted the five outstanding searches for n = 14 through 18 with fixed gzip timestamps and one solver thread.
- The new audit constructs the quadratic form in the eigenvalues and checks the gap coefficients separately. Both verifiers rejected tests with missing branches, altered targets, invalid multipliers and a zero minimum residual. Exact comparisons of all 1,395 shared pairs and the polynomial sign checks passed.
- The best format result remains `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`.
- Next I will rebuild the table from all 17 files, compare every residual coefficient against the posted code and test the versioned download after extraction.

## 2026-12-26, 20:01 EST

- Regenerated all 17 certificates, including the five interrupted cases. A fresh run for n = 6 through 13 with the revised generator reproduced those files byte for byte. The original and revised verifiers and the independent audit agreed on all 284,796 coefficients across 57 leaves. The minimum was 1,229,862,988,480 at n = 13, with scale 10^16. File lengths total 189,983 bytes.
- Compared all 17 table rows with the posted counts, purities and minima. The archive passed extraction, SHA-256 checks, local link checks and replay of all three calculations. The symbolic proof checks also passed, including the APPT sum of squares, the 1,395 common pairs and the four polynomial coefficient lists. A preliminary text comparison mistook a table heading for a witness. Restricting it to integer pairs verified all seven examples.
- The response points to the version 2 materials and download, cites Jung and limits the additional band relative to Jung and Tran to m >= 36 and 4m+1 <= n <= floor(m^2/4). No external publication was performed.
- Best checker output remains `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`. The format checker does not assess proof validity.
- Last step is a clean-directory replay with the original format checker and the complete folder.
- The clean-directory replay passed the unmodified format checker, all certificate checks, all table comparisons and the Theorem 2 tests. The reply is 291 words and ends with /recheck. The two review requests are addressed in the local materials. Further classification of m >= 7 lies outside this revision.
