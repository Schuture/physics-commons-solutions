# Replacement manuscript

**Status.** Complete replacement LaTeX, with an article layout for referee use. The overall theorem is **computer-assisted**. The manuscript's status convention covers derivations and explicitly separates refutations, checks and literature scope. Use the entire set together. To use it in a copy of the old paper, copy every `.tex` here into that copy, replacing files of the same names. The new `main.tex` loads only the included sources. Old figures, BibTeX database, `app_conv.tex`, `app_field.tex` and `app_status.tex` are no longer referenced. Author identification follows the supplied draft. No changes have been made to the original files.

In this directory `tectonic --only-cached main.tex` builds the modular paper using the available TeX cache. Alternatively, from the job root run

```bash
bash submission/patches/build.sh
```

This recursively expands the inputs to `submission/proofs.tex` and uses Tectonic to rebuild `submission/proofs.pdf`. The single file also compiles independently. These builds use the existing offline cache. The computer-assisted sign files live in the sibling `code` directory. They must accompany the manuscript for review.

| File stem | Contents and main changes |
|---|---|
| `main` | Title and abstract, status, precision access and charge, `thm:main`, `prop:degree`, phase boundary, stronger precision and compactness result, and proof map. |
| `macros`, `appendix` | Lemma labels and notation, ordered modules. Lettered identifiers such as C4 are explicit. |
| `app_closed` | Exact number sectors, unrestricted-input refutation, TV reference counterexample, two-copy identity and containment. |
| `app_rates` | Uniform local and rate estimates, C5 integer check, strict and critical asymptotics. Corrects the bounded-spin equivalent. |
| `app_harmonics` | Projection and finite transfer polynomials, open coefficient and critical tilted-plane error including tails. |
| `app_sampling` | Score evaluation, gap with finite constants, average perturbations, corrected C10, finite tests and worst-case bit caps. |
| `app_info` | Mixed conditional observation, information PDE, boundary condition, F1 slope certificate, list-selection limitation. |
| `app_excursion` | Sufficient evaluation criterion, P3 with a positive floor, independent first half, truncated arrivals and dyadic coupling. |
| `app_inverse` | F7–F11 with corrected quantifiers, finite-block analysis, physical sparse counterexample, transfer of stability. |
| `app_edge` | W6 and F4 through a centered resolvent and a phase-fixed rank calculation, including the tilted probability comparison and finite spectral identity. |
| `app_pilot` | F3 for a specified class of queries, F5–F6 and F13 sign coupling, amplification and finite implementation of the pilot. |
| `app_weight` | Coherent cutoffs, W7, F14 full and reduced derivative, W2–W5 with the separate third occupation window and pinned overlap. |
| `app_transfer` | T1–T9. Includes the integration measure, clipped logs, phase-uniform localization, restricted divergence, joint window removal, acceptance and total error. |
| `app_spin` | Strict spin region and a local analytic proof near transition, empirically tuned input tilt, measurement and moment bounds. |
| `app_rect` | Rectangular harmonic reduction and W9 truncation for unequal counts. |
| `app_cost` | W11 via an analytic sum in the Fischer norm and Gaussian contraction. Closes the informative theorem on the strict spin region and extends it to the total. |
| `app_cert` | W8 for the entire informative region. Includes both phase charts, analytic limit, rounding and coverage for the replacement interval code. |
| `app_access` | Local uniformity, finite covers, near-minimal mean precision, Gaussian perturbation and polar projection for logarithmic data. |
| `app_context` | Relative-error corollary, literature scope and provenance, finite checks with explicit protocols in `code/README.md`. Retires the unsupported benchmark and validation claims. |

The ledger maps the referee issues to labels. The report maps the public precursor to the new modules. Fixed-parameter existence, the constants chosen by compactness and the distinction between the finite programs and the numerical checks are important parts of the statements.
