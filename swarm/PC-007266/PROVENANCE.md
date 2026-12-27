# Provenance Record Status (PC-007266)

## Status of the Requested AI Session Record

**The raw timestamped AI session logs from the original discovery and initial verification runs are missing and cannot be supplied here.**

They were not archived alongside the posted submission files (`solution.md`, `result.json`, `verify_exponents.py`). Because a summary, file list, or verification replay does not substitute for the actual conversation and tool logs with timestamps, no reconstructed log or `trace/` folder has been added.

## What Is Missing

1. **Original discovery-run session log(s):** the timestamped conversation transcript and tool-call log showing intermediate literature searches, dead ends, proof attempts, and how the argument developed into `solution.md`.
2. **Original verification-run session log(s):** the timestamped conversation transcript and tool-call log of the initial independent check referenced in the original `result.json`.
3. **Unarchived scratch verification script:** the original `result.json` mentioned a separate temporary verification script that was never included in the posted folder. That temporary script is missing; its mathematical checks (full open-interval piecewise-linear proof on $(0, 3/23)$, exact finite-Fock-space checks of the algebraic identities, and $[-8, 8]^3$ lattice sums) have now been reimplemented cleanly in `verify_proof_checks.py` so every mathematical check reported in `solution.md` and `result.json` is reproducible from code in this folder. `verify_proof_checks.py` is a mathematical reproducibility script and **not** a substitute for the missing session logs.

## What Survives from the Original Record (Shared Here)

1. **`result.json` (`searches` field):** the 23 literature search queries recorded with the original submission (reproduced below).
2. **`result.json` (`weakest_step` and `verification` notes):** the preserved audit record noting the external theorem dependence on Fournais (arXiv:2011.00309, Thm. 3.1 & Lem. 3.3, including two verified typos in that paper), the checked gaps/typos in arXiv:2310.11347, and the corrections caught during the initial check of the proof (specifically resolving the Stage 1 IMS $(01,22)$ pair bound via $S_{\widetilde{\mathcal{H}}}$ and clarifying Lemma 3.4 $F_1$).
3. **`verify_exponents.py`:** the original exact-rational and structural verification script (only docstring path prefixes were cleaned).

### Preserved Literature Search Queries (from `result.json`)

1. `"2002.03406" OR "2011.00309" OR "2310.11347" OR "2401.00784" OR "2510.20493" Bose gas depletion`
2. `Bose gas "ground state" depletion "N^{3\kappa/2}" OR "3\kappa/2" OR "5\kappa/2" OR "beyond Gross-Pitaevskii" Schlein OR Brennecke OR Boccato OR Caraci OR Olgiati OR Aubourg`
3. `site:arxiv.org "beyond the Gross-Pitaevskii regime" "condensation" "depletion" 2024 OR 2025 OR 2026`
4. `site:arxiv.org "Bose-Einstein condensation" "dilute" "Bogoliubov" 2025 OR 2026`
5. `"Bose gas" "Lee-Huang-Yang" OR "excitation spectrum" "kappa" 2024 2025 2026 arxiv`
6. `"quantum depletion" "beyond the Gross-Pitaevskii" OR "intermediate regime" OR "dilute Bose gas" 2023 2024 2025 2026`
7. `"Morris Brooks" "Bose" OR "Brennecke" "Oldenburg" "Bose" OR "Chong" "Liang" "Nam" "Bose" 2025 2026`
8. `"Fournais" "Solovej" "Bose gas" "condensation" OR "depletion" OR "Lee-Huang-Yang" 2023 2024 2025 2026`
9. `"junge" "2026" "Bose" "condensation" OR "Lee-Huang-Yang" OR "overlapping Neumann"`
10. `"boccato" "bose" "2023" OR "2024" OR "2025" OR "2026" "beyond" OR "depletion" OR "condensation"`
11. `"2506.04153" OR "2605.06844" OR "2304.02405" OR "2402.18510" Bose gas`
12. `"depletion" "3/2" OR "N^{3\kappa/2}" OR "1.5" "kappa" "Bose gas" "condensation"`
13. `"Brennecke" "Caporaletti" "Schlein" "Excitation Spectrum for Bose Gases beyond the Gross-Pitaevskii Regime" arxiv`
14. `"Diagonalizing Bose Gases in the Gross-Pitaevskii Regime and Beyond" cited OR journal OR published OR "2310.11347"`
15. `"2002.03406" "3\kappa/2" OR "3/2" OR "optimal" "depletion" "beyond"`
16. `"optimal" "condensation" "beyond the Gross-Pitaevskii" OR "N^{3\kappa/2}" Bose gas 2024 2025 2026`
17. `"Morris Brooks" "erratum" OR "corrigendum" OR "condensation" "Bose" 2024 2025 2026`
18. `"Bose gas" "condensation" "N^{3\kappa/2}" OR "a^{3/2}" "ground state" "rate" 2023 2024 2025 2026`
19. `"optimal rate" "Bose-Einstein condensation" "beyond" "Gross-Pitaevskii" 2021 2022 2023 2024 2025 2026`
20. `"depletion" "N^{3\kappa/2}" OR "N^{3/2 \kappa}" OR "3\kappa/2" "Bose" "2024" OR "2025" OR "2026"`
21. `"Brooks" "2310.11347" OR "Diagonalizing Bose Gases" "depletion" OR "excitation number" OR "optimal rate"`
22. `"2410.13576" "kappa" OR "beyond" "Gross-Pitaevskii"`
23. `"2311.07433" "kappa" OR "beyond" OR "depletion"`
