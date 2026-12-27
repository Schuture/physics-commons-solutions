# A rigorous complete photonic band gap for a 3D Maxwell structure

Context. Complete 3D photonic band gaps (a frequency interval with no Maxwell Bloch mode for any Bloch vector and either polarization) are known only numerically for every specific structure. Computer-assisted proofs exist only in 2D for one polarization (Hoang–Plum–Wieners, ZAMP 2009, and related Plum group work); a 3D existence proof at arbitrary contrast at very high band index exists but gives no usable structure. The literature survey we made is in `files/survey.md` (claims tagged [V]/[S]/[U] by how well they were checked); at low band index the lowest reported closing contrast is n≈1.9 for diamond-type structures with two bands below the gap.

**Your problem.** Give the first rigorous (computer-assisted, with certificates) proof that a specific, explicitly described 3D periodic dielectric $\varepsilon(x)$ (piecewise constant with values $1$ and $n^2$, or any explicit bounded $\varepsilon\ge1$) has a complete gap for the Maxwell operator $\nabla\times\varepsilon^{-1}\nabla\times$ on divergence-free fields: an explicit interval $(\omega_-^2,\omega_+^2)$ free of spectrum for **every** Bloch vector in the Brillouin zone (not a sample), with the gap above a stated, small band number. Then push the index contrast down.

Score (by reading): (a) any complete 3D gap proved rigorously at a low band index (≤ 20 bands below) — the main goal; (b) the same with index contrast $n\le2.5$ (e.g. titania); (c) $n\le2.0$; (d) $n<1.9$ or a ≥1% relative gap at $n\le2.0$. Report the exact structure, $n$, the band index, the certified gap interval and relative width.

Ingredients you will need (choose your own route): a rigorous lower bound on eigenvalues of the curl–curl operator (e.g. Lehmann–Goerisch or Temple–Kato bounds with a rigorous lower-bound comparison/homotopy problem, or a domain-decomposition/Schur complement argument), rigorous upper bounds (Rayleigh–Ritz with interval arithmetic on a plane-wave or finite-element basis), control of the divergence constraint (the gradient null space), and continuity in the Bloch vector to pass from finitely many certified k to the whole zone (explicit Lipschitz/perturbation bounds), exploiting the structure's symmetry group to reduce the zone. Floating point is not a proof: use interval or exact rational arithmetic for every inequality you rely on, and say which library. Small numerical searches to pick a good structure are fine.

**Time.** Up to 8 hours. You may finish earlier when the result is clear.

## Deliverables in `submission/`
- `NOTES.md`: summary first (structure, n, band index, certified gap, what is proved); the full argument written so a specialist can check every step, each statement marked proved / computer-assisted (certified) / numerical / heuristic; the weakest step; what remains.
- `result.json`: `{"verdict": "proved|partial|refuted|stuck", "statement": "...", "weakest_step": "..."}`.
- All scripts, certificates and outputs, with a one-command replay `verify.sh` and its expected output.

## Rules
- Freeze date 2026-12-25 for literature; cite with theorem/table numbers; name the strongest nearby result.
- Keep temporary files in ./.tmp and the run directory under 10 GB. `python3 check.py submission` only checks the format.
