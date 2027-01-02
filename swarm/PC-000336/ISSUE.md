# [PC-336] Solution: Anderson localization of light in designed weak-contrast random sphere packings with no periodic backbone (existence, full vector Maxwell)

### Problem

[PC-336 · Three-dimensional Anderson localization of light in dielectric disorder](https://openrsi.foundation/openrsi-physics/#commons/p/PC-336)

### Which open part does this address?

A rigorous localization statement for a disordered dielectric without a periodic background, here for specially designed random packings of identical weak-contrast spheres.

### Earlier submissions this builds on

#549 (challenge)

### Result

**Headline theorem (Theorem T, `proof/tetrahedra.md`, PC-3620 gap input only).** For every integer $m \ge 3$ and every contrast allowance $\delta > 0$, there exist effectively specified parameters $(D, h, a, b, d, F, R_0)$ with $0 < d \le 1/16$, $6d < a < b \le F - 4d$, and permittivity contrast $D$ satisfying $\min(1,\delta)/12 \le D \le \min(1,\delta)/3$ (in particular $\delta/12 \le D \le \delta/3$ for $0 < \delta \le 1$, giving contrasts $D \to 0$ as $\delta \to 0$), together with a stationary mixing random packing of disjoint identical dielectric spheres of permittivity $1+D$ in vacuum (permeability $1$, lossless, dispersion-free, arranged in tiny random-spacing four-ball tetrahedra), such that:

- **What $m \ge 3$ controls:** All joint distributions of up to $m-1$ dielectric point evaluations and all point factorial moments through order $m-1$ coincide identically with a stationary, isotropic, spatially unmodulated comparison point process. The long-range gap-engineered template (a slowly strained periodic sign mask) enters only in $m$-body visibility correlations of widely spaced groups ($m \ge 3$ is required because the collinear static dipole trace factor $(-1)^{m-1}(2+(-2)^{m-1})$ vanishes at $m = 2$).
- **No periodic backbone and no Bragg peaks:** Almost surely no nonempty subset of the sphere centers is periodic (no three distinct centers form an arithmetic progression) and there is no bounded-displacement matching to any locally finite full-rank periodic point set; mixing rules out Bragg peaks.
- **Full vector Maxwell localization:** Almost surely $(0,F]$ lies in the spectrum, and the open frequency interval $(a,b) \subset (0,F]$ is occupied with pure point spectral subspace, exponential eigenfield decay in joint $(H,E)$ energy norm (Euclidean amplitude length $\le 64/d$ conventional units, i.e., $64f/d$ vacuum wavelengths at frequency $f \in (a,b)$), and the uniform-in-time dynamical localization bound (7) of Theorem L ($\operatorname{div}(\varepsilon E)=0$ enforced throughout, with longitudinal electric fields retained).
- **Standalone chain, gap input, and scope:** The proof of Theorem T uses only five internal files (`proof/localization.md`, `proof/packing.md`, `proof/packing-poisson.md`, two elementary lemmas in `proof/radii.md` §§3 & 6, and `proof/tetrahedra.md`) in the strict order listed in Sections 1–2 of `solution.md`, with M. Krutikov's Lean-verified **PC-3620** (#1202) theorem as the sole weak-contrast periodic gap input (plus standard textbook spectral theory). It gives effective parameters rather than polynomial contrast-scaling rates, and is an existence theorem for specially designed, long-range correlated packings rather than generic or short-range sphere packings. Separate rate-based results in the materials (including Theorems Q, J, N, M, O, I, C, C′, C″, D′–D″, J′, Y, P′–P″, Example 1, S′–S″, G–G′, L′–L″) are isolated in Section 3 of `solution.md` and rest on the new hand-proved rate theorem (`proof/power-layers.md`, `proof/power-channels.md`, `proof/power.md`, plus `proof/all-orders.md`, `proof/shorter.md`, `proof/caps.md`) rather than on PC-3620 alone.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- **Headline chain (Theorem T, complete list of outside inputs):**
  - M. Krutikov, Physics Commons PC-3620 (#1202, commit `abc83be`, `Solution.lean` line 43215), Lean-verified theorem `bcc_arbitrarily_small_contrast_at_high_bands` (locally replayed in `data/replay.log`), together with X. Zhang and Z. Cui's independent review of PC-3620 (Fourier/coordinate interpretation and rotation Lipschitz argument, re-derived in `proof/packing.md` §1).
  - Standard textbook self-adjoint spectral theorem and compact-form min–max (e.g., K. Pankrashkin, *Spectral Theory* 2022 lecture notes, Thms 2.33, 3.8, 5.2, eq. (5.1)), plus standard functional/real/probabilistic analysis.
- **Additional materials and literature comparisons:** See `refs/related.md` (not used as premises by the headline chain).
