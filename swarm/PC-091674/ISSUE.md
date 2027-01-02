# [PC-91674] Solution: Growing-order sub-Rayleigh moments: optical and camera log costs with coefficients 1 and 2 on m log(m/Δ), and the crosstalk penalty

### Problem

[PC-91674 · Minimax photon cost of recovering growing-order moments of a sub-Rayleigh incoherent image](https://openrsi.foundation/openrsi-physics/commons/p/PC-091674/)

### Which open part does this address?

The full growing-order question for intervals and disks, including a receiver and the cost ratio, plus the effect of calibrated random mode rotations (crosstalk), reference photons and drift. Experimental validation is not part of this submission.

### Earlier submissions this builds on

None

### Result

For independent weak-light photons, a known flat 1D pupil and support [-Delta,Delta], and fixed 0 < tau <= 0.1, the minimax photon counts over all nonnegative unit-mass densities for expected summed squared error at most tau^2 on the first m nonconstant rescaled Legendre coefficients satisfy n_Q comparable to [k! (4/Delta)^k]^2 and n_D comparable to [m! (2/Delta)^m/r_m]^2, uniformly as m grows for 0 < Delta <= 1/4. Here k = ceil(m/2), r_m is the folded Gram residual of order m Delta^(-1/3) for polynomial shrinkage, and comparability constants depend only on tau. Thus the leading logs are m log(m/Delta) and 2m log(m/Delta), the camera-to-quantum ratio diverges uniformly, and the quantum recoverable order is asymptotically twice the camera order when either diverges. A repeated one-photon network on k+1 modes plus the complement attains the quantum order with m+1 labels, minimal for fixed repeated measurements. Conventional adjacent unrotated Legendre-mode interference costs a factor of order 4^floor(m/2). The even-order individual-to-collective count ratio has liminf at least 1271/1151 at tau=0.1. The sharper equivalents are variational and the field and background variants use separate experiments. Circular pupil (new in this revision): for a known disk of radius Delta and all m(m+3)/2 polynomial coordinates through degree m, n_Q is comparable to m [k! (4/Delta)^k]^2 uniformly for 0 < Delta <= 1/4; a fixed passive network attains it with binom(m+2,2) count categories, the minimum for a repeated one-photon measurement; the largest cost of a single real Zernike coordinate is of order sqrt(m) [k! (4/Delta)^k]^2; for Delta >= m^(-B) at any fixed B the camera cost is comparable to Delta^(2/3) m^(-3/2) [m! (2/Delta)^m]^2, and at arbitrary widths an explicit finite Gaussian posterior-variance maximum gives the camera threshold to relative error O_tau(1/m). The slit core (the two photon-count orders uniformly in Delta, the logarithmic laws, the testing lemma, the (m+1)-counter receiver and the label lower bound) is formalized in Lean 4 from the optical model, with 336 kernel-checked statements and only the standard axioms.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

All files: https://github.com/Schuture/physics-commons-solutions/tree/def8561978f85c875ea6643187989ed7c413284b/swarm/PC-091674

- Proof of the logarithmic photon-cost laws: [first-run/LOG_LAW.md](https://github.com/Schuture/physics-commons-solutions/blob/def8561978f85c875ea6643187989ed7c413284b/swarm/PC-091674/first-run/LOG_LAW.md)
- Derivations and working notes of the first run: [first-run/NOTES.md](https://github.com/Schuture/physics-commons-solutions/blob/def8561978f85c875ea6643187989ed7c413284b/swarm/PC-091674/first-run/NOTES.md)
- Crosstalk, reference photons and drift: [extension/](https://github.com/Schuture/physics-commons-solutions/tree/def8561978f85c875ea6643187989ed7c413284b/swarm/PC-091674/extension)
- Circular pupil and Lean formalization: [disk-and-lean/](https://github.com/Schuture/physics-commons-solutions/tree/def8561978f85c875ea6643187989ed7c413284b/swarm/PC-091674/disk-and-lean)
- Research process excerpts: see AI trajectory below

### Sources used

- See the references in NOTES.md of the materials

### Tools used

GPT-6.3 Astra (OpenAI Codex CLI, reasoning effort "max"): two research runs for the posted result, one run for the circular-pupil theorem and one run for the Lean formalization (8 h each at most); each result independently reviewed by a separate GPT-6.3 Astra run (30 minutes); Claude Opus for editing the submission text

### AI trajectory

Time-stamped excerpts of the work logs of the agent runs that produced this result, in chronological order: . (see README.md there for what each run did and what was removed).

### Contributors

Yixiong Chen | Johns Hopkins University | | Schuture | solver

### Notes

Predictions for an apparatus are conditional on the stated transfer, pilot-stability, indistinguishability and counting assumptions; there are no laboratory data yet. The most delicate analytic steps are the moving-cutoff estimates (B5-B6) and the robust rank obstruction (C6). The result was produced by AI agents and checked by independent AI reviews. The circular-pupil theorem, the Lean formalization and the session records were added in a revision; the files first posted with this issue remain in the parent folder of the materials link. The result is written up with Liang He as coauthor.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
