# The r_s ln r_s term of the three-dimensional electron gas

## The problem (Physics Commons, accepted as PC-90659; statement as posted)

### Statement
**Model.** Three-dimensional jellium, exactly as in [1]. In Hartree atomic units, ρ = 3/(4π r_s³) and k_F = (3π²ρ)^{1/3}. Put N/2 electrons of each spin in a cube Λ_L of volume L³ = N/ρ with Dirichlet boundary conditions and a uniform neutralizing background of density ρ:

  H_{N,L} = −½ Σ_i Δ_i + Σ_{i<j} 1/|x_i − x_j| − ρ Σ_i ∫_{Λ_L} dy/|x_i − y| + (ρ²/2) ∬_{Λ_L×Λ_L} dx dy/|x − y|.

Let E_{N,L} be its ground-state energy, e(r_s) = lim E_{N,L}/N as N → ∞ along even N at fixed density (the limit exists [1]), and

  e_c(r_s) = e(r_s) − e_FS(r_s),  e_FS = 3k_F²/10 − 3k_F/(4π),

the correlation energy per electron relative to the filled Fermi sea. The thermodynamic limit is taken first; the interaction is the bare Coulomb potential with its physical strength.

**Known.** e_c(r_s) = A ln r_s + C + o(1) as r_s → 0, with A = (1 − ln 2)/π² = 0.0310907 and C = −0.0469203 Ha (the Gell-Mann–Brueckner formula; proved in this setting in [1]). This is the subject of catalogue problem PC-594 (see also challenge #138 on its domain class); a separate preprint treats spinless jellium (Lauritsen, hexagonmath.org 2612.03995, December 2026; title checked only). The present problem continues [1], for electrons with spin in cubes.

**Task.** Prove the next term of the expansion:

  lim_{r_s→0} [e_c(r_s) − A ln r_s − C] / (r_s ln r_s) = λ₁,
  λ₁ = (α/(4π³)) (7π²/6 − 12 ln 2 − 1) = 0.00922921 Ha,  α = (4/(9π))^{1/3}.

**Milestones.** Only proofs count.
1. *A rate for the Gell-Mann–Brueckner formula:* |e_c(r_s) − A ln r_s − C| ≤ K r_s^γ for some γ > 0 and all small r_s. The theorem of [1] has an error o(1) with no rate.
2. *No stronger logarithm:* e_c(r_s) − A ln r_s − C = O(r_s |ln r_s|). Individual diagrams contain r_s ln² r_s; the claim is that these cancel.
3. *The coefficient* (success): the limit above equals λ₁.
4. One-sided versions of 3 (an upper or a lower bound with the sharp coefficient), and the same statement at fixed spin polarization, are partial results.

The coefficient of the following term, linear in r_s, is not part of the task; its value is under revision in the physics literature (see below).

### Best known result
**In the physical setting.** Chen, Ma and Zhao [1], Theorem 1.1: for every ε > 0 there is r₀ > 0 with e_ring(r_s) + X − ε ≤ e_c(r_s) ≤ e_ring(r_s) + X + ε for 0 < r_s < r₀, where e_ring is the direct ring (random phase approximation) energy and X = (ln 2)/6 − 3ζ(3)/(4π²) the second-order exchange constant. The authors state that the threshold r₀(ε) is not effective: parts of the argument use dominated convergence without a rate, and others decay no faster than 1/|ln r_s|. Nothing beyond the constant term is controlled.

**In mean-field scaling on a fixed torus.** Christiansen, Hainzl and Nam [4, 5] prove the analogue of the Gell-Mann–Brueckner formula, with matching upper and lower bounds including the exchange contribution, for spinless fermions, with an error smaller than the exchange term by a factor k_F^{−1/6+ε}. In mean-field scaling r_s corresponds to k_F^{−2}, so that this translates formally to r_s^{1/12}, far larger than r_s ln r_s. Benedikter, Lill, Porta and Schlein [6] prove an upper bound of random-phase type in the thermodynamic limit for smooth interactions.

**The formula.** The coefficient goes back to DuBois (1959) and Carr and Maradudin (1964). Following Loos and Gill [2, Table I and Eq. (33a)], λ₁ = λ₁ᵃ + λ₁ᵇ with α = (4/(9π))^{1/3} (the usual convention; [2, Eq. (11)] defines α as the reciprocal, and the prefactor printed in [2, Table I] has to be read accordingly: the numerical values below, not the printed prefactor, agree with [2, Eq. (33a)]) and

  λ₁ᵃ = α (π² − 6)/(24π³) = 0.00270954,  λ₁ᵇ = α (π² − 12 ln 2)/(4π³) = 0.00651968.

The first part comes from the expansion of the ring energy itself; the second from ring diagrams with one first-order exchange insertion (self-energy and vertex corrections). We recomputed the three numbers. No discrepancy about λ₁ at zero polarization is known to us; an independent numerical evaluation quoted in [2] gives 0.0092292, in agreement to all digits given.

**What is not settled even in physics.** The linear coefficient was quoted for decades as −0.010 Ha. A preprint of November 2026 [3] re-evaluates the same diagrams, attributes part of the old value to an error in a coupling-constant integration going back to 1959, and obtains −0.0078 Ha. For this reason the task stops at r_s ln r_s. A separate analysis argues that r_s ln² r_s terms cancel [7]; milestone 2 asks for a proof.

### Why it matters
- **Use in density functional theory.** The correlation energy of the uniform gas is the input of the local density approximation, and its high-density expansion is an exact constraint in the standard parametrizations and in interpolations between the high- and low-density limits. The first two terms are now a theorem; the third is used on the same footing and has no proof.
- **Where the high-density regime is physical.** Ordinary metals have r_s between 2 and 6, where the expansion is not accurate by itself. Matter under strong compression (planetary and stellar interiors, inertial-confinement targets) reaches r_s below 1, where the expansion is quantitatively relevant.
- **What a proof would show.** The r_s ln r_s term is the first place where screening and exchange act together: its larger part, λ₁ᵇ, comes from exchange corrections inside the ring series, which bosonization of particle–hole pairs around the free Fermi sea does not capture. A proof needs the screened interaction and the Fock self-energy with its logarithmic singularity at the Fermi surface under simultaneous control, uniformly in the volume. That is also the mechanism behind the effective mass and the spin susceptibility of the electron gas.
- **A quantitative version of the existing theorem.** Milestone 1 would turn the Gell-Mann–Brueckner theorem into a statement with an error bar at a given density.

### How an answer can be checked
A written proof, preferably with a formal statement that can be machine-checked, as was done for [1]. A checker should verify:
- the model and the order of limits: bare Coulomb interaction, neutral boxes, N → ∞ at fixed r_s before r_s → 0;
- the reference energy e_FS and the constants A and C;
- that the remainder is o(r_s |ln r_s|) for the full ground-state energy, with both an upper and a lower bound;
- the value of λ₁ in Hartree per electron.

### Sources
1. Y. Chen, Y. Ma, Z. Zhao, "The Gell-Mann–Brueckner formula through constant order for Coulomb jellium in the thermodynamic limit", arXiv:2612.34140 (2026). Theorem 1.1 and the paragraph on non-effectiveness. (The proposer of this problem is a coauthor.)
2. P.-F. Loos, P. M. W. Gill, "The uniform electron gas", WIREs Comput. Mol. Sci. 6 (2016) 410–429, doi:10.1002/wcms.1257, arXiv:1601.03544. Table I, Eqs. (21), (33a), (34).
3. M. A. L. Marques, P. R. Pires, S. Pittalis, "High-density correlation energy of the electron gas", arXiv:2611.31426 (2026).
4. M. R. Christiansen, C. Hainzl, P. T. Nam, "The Gell-Mann–Brueckner formula for the correlation energy of the electron gas: a rigorous upper bound in the mean-field regime", Comm. Math. Phys. 401 (2023) 1469–1529, doi:10.1007/s00220-023-04672-2, arXiv:2208.01581.
5. M. R. Christiansen, C. Hainzl, P. T. Nam, "The correlation energy of the electron gas in the mean-field regime", arXiv:2405.01386.
6. N. Benedikter, S. Lill, M. Porta, B. Schlein, "Upper bound on the correlation energy of a dense Fermi gas in the thermodynamic limit", arXiv:2610.25262 (2026).
7. F. Imoto, "Revisiting the r_s expansion of the uniform electron gas in d dimensions: log r_s terms from coincident Mellin poles", arXiv:2603.23283 (2026).

## Seed

`files/gmb/` holds the complete Lean proof of the Gell-Mann–Brueckner theorem of [1] (`Solution.lean`, kernel-checked, no `sorry`) and its challenge statement (`challenge/`). The paper [1] is public on arXiv (2612.34140). Reuse its structure: where exactly does it lose the rate, and which estimates need a quantitative version?

## Target

Milestone 1 (a rate $K r_s^\gamma$ for the GMB formula, both bounds) is the first goal and would already be a strong result; then milestone 2 and the one-sided and two-sided versions of 3. A written proof is the deliverable; a Lean formalisation of any part is a bonus, not required.

## Deliverables in `submission/`

- `NOTES.md`: start with a one-paragraph summary of what you obtained. Then the proof (or certificate description) written so that a specialist can check every step, or the most precise partial result reached. Mark each statement as **proved**, **computer-assisted (certified)**, **numerical**, **heuristic** or **refuted**; list the gaps and the approaches that failed. A clean negative result (counterexample, obstruction, error found in the literature) counts as much as a positive one.
- `result.json`: `{"verdict": "proved|partial|refuted|stuck", "statement": "...", "weakest_step": "..."}`. `statement` is the strongest result you claim, as one precise sentence; `weakest_step` names the step you trust least.
- All scripts and data used, with their output, so that every number can be reproduced.

## Rules

- Freeze date **2026-12-25**: do not use results that became public later. Cite published theorems with their theorem/equation number, after opening the source yourself. Search the literature (arXiv, journals, Zenodo, GitHub, hexagonmath.org, Physics Commons) before claiming novelty, and name the strongest nearby result.
- You have many hours. Do not stop at the first partial result: after a milestone, push to the next one. Before you finish, try hard to break your own argument.
- Test every key inequality numerically in a small case before relying on it. Numerics support a claim but do not prove it.
- If the problem as stated is trivially true, trivially false or ill posed, say so first, state the corrected version you use, and work on that.
- Earlier submissions on Physics Commons may be read and built upon; credit them in `NOTES.md` and say what you checked yourself.
- `python3 check.py submission` only checks the file format. The mathematics is judged by reading.
