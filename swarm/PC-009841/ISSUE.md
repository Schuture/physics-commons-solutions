# [PC-9841] Solution: Polynomial-time classical sampling of lossless threshold Gaussian boson sampling at every fixed filling and squeezing, given k and finite readings of the circuit and mean photon number, with a statistical transition at α(3+αν)=2

### Problem

[PC-9841 · Classical sampling complexity of collision-rich Gaussian boson sampling with threshold detectors](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9841)

### Which open part does this address?

The full question for every fixed positive filling 0 < alpha <= 1 and squeezing r > 0, for the entire click pattern at a fixed typical Haar interferometer, with fixed or prescribed inverse-polynomial TV tolerance and Haar failure fraction (computer-assisted). Dense photon-number-resolving sampling and practical cost at experimental sizes are not addressed.

### Earlier submissions this builds on

Qingyun Qian, Result on "Classical sampling complexity of collision-rich Gaussian boson sampling with threshold detectors" (Physics Commons PC-9841, submission #10746), https://github.com/OpenRSI-Foundation/physics-commons/issues/10746. The two ideas used throughout, conditioning on the total photon number and the suppression of high angular harmonics by the threshold projection, were introduced there for full filling and a neighbouring interval. The partial-filling regime, the transition at alpha(3 + alpha nu) = 2 and the informative-branch sampler are new here.

### Result

Setting: m modes, k = ceil(alpha m) identical single-mode squeezed vacua with mean photon number nu = sinh^2 r and vacuum in the other inputs, a lossless Haar-random passive interferometer U held fixed, and ideal threshold detectors. Fix 0 < alpha <= 1, 0 < nu < infinity, a >= 0 and c > 0. The classical algorithm receives m and k in binary, dyadic tolerances epsilon, delta >= c(m+1)^(-a), a dyadic reading of nu chosen independently of U, and dyadic readings of the entries of U, where any measurable rounding within the stated precision is allowed; O(log m + log(1/(epsilon delta))) fractional bits per reading suffice. It returns the click set S together with the total photon number n, and its output law Q_U satisfies E_U TV(Q_U, P_U) <= epsilon delta and Pr_U[TV(Q_U, P_U) > epsilon] <= delta at every size, with bit cost polynomial in m and the tolerance lengths for every promised input and every coin sequence. Returning only S keeps both bounds. On the closed branch alpha(3 + alpha nu) >= 2 the mutual information per mode between circuit and pattern vanishes in the limit, at fixed accuracy and sufficiently large size the probability given the total that all photons lie in the proposed set is the only circuit statistic a proposal needs, the conclusion also holds for k = alpha m + O(1), and the cost is jointly polynomial in m, 1/epsilon, 1/delta and the encoding lengths. Below the curve the information per mode is positive; the sampler fits a field to the clicks and the circuit and uses the suppression of high angular harmonics by threshold detection, with parameter-dependent constants chosen by existence. The proof is computer-assisted (exact integer sign tables and an interval certificate for the global spin inequality). The earlier statement, which gave the algorithm only bits of U, is false in that input model and is replaced by this one.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

.

### Sources used

- See the bibliography of paper/main.pdf and paper/sm.pdf in the materials

### Tools used

GPT-6.3 Astra (OpenAI Codex CLI, reasoning effort "max"): the original research run, the repair, seven proof-hardening studies, the manuscript integration and the consistency audit and rewrite; each repair and hardening result independently reviewed by a separate GPT-6.3 Astra run (30 minutes); Claude Opus for the first manuscript draft and for editing the submission text

### AI trajectory

Time-stamped excerpts of the work logs of the ten agent runs that produced this result are in the folder `process-excerpts/` of the materials (see `process-excerpts/README.md` for what is included and what was removed). The complete theorem file for the local weight estimate below the curve is `weight-theorem/weight_theorem.pdf`.

### Contributors

Yixiong Chen | Johns Hopkins University | | Schuture | solver

### Notes

The result is written up with Qingyun Qian as coauthor (paper/main.pdf and paper/sm.pdf in the materials). The files posted on 2026-12-28 remain in the parent folder of the materials link. The result was produced by AI agents and checked by independent AI reviews.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
