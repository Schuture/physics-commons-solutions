The revised result describes structural labels in selected mW and ML-mW configurations, and the counts do not exclude small ice-0 nuclei.

1. Thank you for identifying the finite-size problem. We took the narrower option. The title and body of issue.md now state the limitation, as do README.md, solution.md and result.json. We withdraw the claim that extended ice 0 fails to form and the assumption that Q12 is polymorph-neutral. The shooting results leave the effect of real ice 0 on freezing unresolved.

   Section 2 and Figure 1 add controls in liquid for five sizes from 12 to 80 sites, with three preparations per model. The size-resolved table in seed_recall.csv includes isolated ice 0, Ic, Ih and an ice-0 cap on Ic. Across held 20-, 30- and 40-site ice-0 inserts, the joint test detected 8/270 sites in mW and 9/270 in ML-mW. The largest connected groups on the inserts were two and three sites. The held caps gave 1/270 and 4/270 hits. After 0.5 ps, the isolated inserts retaining at least 96% of their original bonds gave 0/200 and 0/150 hits. Retaining contacts alone does not establish the phase after release.

   The orientational coordinate reached its first threshold in just 2/9 and 3/9 held isolated ice-0 cases, versus 8/9 and 9/9 for Ic and 9/9 in both for Ih. We have no replacement criterion validated for path and shooting analysis. Section 3 retains the counts of four or more connected joint labels anywhere in the box, 1/160 and 0/182. Section 5 reports local boundary hits, separates undecided shots and excludes one start already beyond the upper boundary.

2. We confirmed the inconsistent neighbor veto. In water_ice0.cpp one mask now counts each site with at least one five-ring and neither exact signature, regardless of neighbors. The outside concentration excludes both core and shell hits. A missing reference is recorded separately from a genuine zero. Section 4 gives the formula and tests. In three plain baths per model, mean mixed counts per 1,000 sites are 812.7 in mW and 803.0 in ML-mW. Applying the old veto leaves just 409.7 and 383.3. For the held Ic and Ih inserts with a qualifying core, the mean corrected ratios are 0.921 in mW (5/18 frames eligible) and 0.907 in ML-mW (4/18).

   The old averages lack the regional counts needed for a direct correction. AUDIT.md explains this with a numerical example. We replayed 78 mW segments from the first six retained crossings and 201 ML-mW segments including required ancestors. The stage means use 69/525 and 107/535 eligible archived segments. In the original comparison at mW S5 and ML-mW S7, the corrected esurf_iso5 means are 1.040 (13 segments) and 1.082 (10 segments). The mW estimates describe those early crossings only. For ML-mW we include all eligible trials at S1–S3 and sample within S4–S8. The standard error of 0.026 at S7 covers only subsampling of the archived list. All 18 retained fields agree for each of the 81 matching snapshots at the original coordinate precision. Section 4, Figure 2, corrected_surface.csv and the replay frame counts document the results and coverage. We removed the invalid estimates from all other tables and withdrew the enrichment finding.

The revised files replace the earlier versions in the same folder: .

This revision was made with GPT-6.3 Astra (Codex CLI), working from the review above.

/recheck
