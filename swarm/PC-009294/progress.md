## 2026-12-26 13:09 EST

Copied the posted folder, removed the entire unrestricted 0.638 group (all seven trajectories), verified the other 78 rows against the original, and reran the original local-slope and global fits with 400 bootstrap draws. The revised unrestricted values at log10 tau* = 5.5 are 19.02 ± 0.41 and 3.51 ± 0.10. Updated the issue, README, response and JSON. The first format check returned {"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}. It cannot assess the science.

The posted pilot schedule and individual raw curves are absent. Subtracting only the pilots from a nonlinear pooled decay fit would require those data. The review allowed dropping the whole point. A relative target of 2.1 no longer has a bracket, and the old unrestricted preference for a mode-coupling fit failed after the cut. I will finish the text and plots, record sensitivity to the fitting method, test a separate longer equilibration at the remaining endpoint, and verify all reproducible outputs.

## 2026-12-26 18:56 EST · resumed work

The corrected issue, reply, solution, result file, figures and tables are in place. Independent slope checks covered 64 absolute and 53 relative rows. At 5.5 the unrestricted 20,000-draw errors (0.427, 0.103) agree closely with first-order propagation (0.426, 0.103). The two-point packing contrast at 50% is −0.32 ± 2.89, so its negative sign is poorly determined. The format checker still returns {"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}.

The first longer preparation check at 0.628 was interrupted before it wrote a trajectory. I restarted this separate validation with one worker and 2,400,000 preparation sweeps. Next I will check the raw decay and slope sensitivity without changing the retained historical pool, then replay the submission in a clean directory.

## 2026-12-26 19:34 EST

Rebuilding from the unfiltered point table in a clean folder reproduced all eight historical analysis CSVs and four figures byte for byte. The platform format check still returned {"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}. The independent slope and endpoint checks also passed.

Completed the longer-preparation runs at 0.615 (seed 1002) and 0.628 (seed 1001). Substituting the latter alone moves the unrestricted mZ from 3.51 to 4.58. A robust ordering by pressure fails this sensitivity test. The separate pressure-only and time-only replacements gave 4.40 and 3.69, respectively. I added that limitation to the revised post, response, documentation and machine-readable claim. I am repeating the upper endpoint with an independent seed because the two halves of seed 1001 differed substantially. Next I will compare the trajectories, check the new tables and finish the reproduction report.

## 2026-12-26 19:53 EST · final

The two independent runs at each retained bracketing density finished. I kept all four separate from the 200 historical trajectories. Replacing the two historical points with the two new pooled decays gives unrestricted packing and pressure slopes of 19.41 and 4.11 at 5.5. With one run selected at each density, the four pairings give 18.98–19.74 and 3.62–4.58. The half-run ratios for the two new pools are 1.224 and 1.186. All eight halves cross 1/e, but the longer preparations did not establish stationarity. The conclusion is limited to the observed fitting window.

An independent endpoint check initially assumed every bracketed data set had a quadratic root in range. The pressure-only substitution for seeds 1004 and 1001 at 5.7 fails that assumption. Checking the polynomial roots confirms that this cell should stay blank. The independent verification now covers all 72 rows, including that case.

A clean rebuild from the original table and the four new run outputs reproduced all ten analysis CSVs and five figures byte for byte. Both numerical verification programs passed, and the original format checker returned {"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}. The report, revised issue, response, solution and result file are final. No simulations are running. The remaining activated-regime question would require deeper equilibrated data for both dynamics.

## 2026-12-31 15:47 EST · Round 2 revision (final, 5 paired seeds)

Completed the Round 2 revision addressing both open review points: synchronized `ISSUE.md`/`issue.md` with all post-exclusion values and global-fit RMSE ordering, added the archived `mmsd = 1` ($f_P = 0.5$) control directly alongside the primary results (tables, `summary_comparisons.csv`, `summary_sensitivity.csv`, `fig2_fragility_vs_taustar.png`, `result.json`), ran a separate 60-trajectory five-seed paired check (`seeds 2001–2005`, `data/mmsd_check/`, `mmsd_check.py`, `fig6_step_rule_check.png`) extending `mmsd = 1` through $\phi = 0.595$, and revised the headline and `solution.md` §5. All verification scripts (`verify.py`, `endpoint_check.py --check`, `mmsd_check.py --check`) and `check.py submission` (`format ok`) pass.
