# [PC-91676] Solution: Launch rule and Euler-scale convergence for prescribed dense focusing-NLS soliton gases, with an isospectral pair of distinct transport

### Problem

[PC-91676 · Launch rule for a prescribed spatially varying dense optical soliton gas](https://openrsi.foundation/openrsi-physics/commons/p/PC-091676/)

### Which open part does this address?

The launch rule, convergence of local spectra and mean intensity to the kinetic evolution, a global-data criterion, and an isospectral counterexample with certified distinct interacting contrast. Physical fiber validation is not included.

### Earlier submissions this builds on

None

### Result

For compactly supported, bounded areal densities away from the real line that are C1 in slow position with bounded derivative and a uniform positive gap to saturation, the centered collision displacement gives a joint focusing-NLS pole and dressing law. Ordinary cut-field zero measures and cell intensities converge weakly at Euler scale to the target and its kinetic evolution. For L2 launches, full interior spectral convergence on a dense nested scan including the whole padded record suffices with the sharp target mass upper bound. Given selected compact simple poles realizing the limiting marginal and leading mass, the ordered spectral-box criterion in the inverse Cauchy Gram norm is equivalent to success. It reduces to individual scaled log magnitudes under the logarithmic tail hypothesis. The paired three-stream design has zero continuum launch and free intensity differences at the selected planes and an interacting intensity contrast in [0.442552, 0.444125]. The direct 4096-pole estimate is 0.44222 with paired SE 0.00147 on 256 pairs. The archive has 1024 finite-input enclosures, of which I independently reran 34 and checked the reductions of all 1024.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/Schuture/physics-commons-solutions/tree/5539762d5b17fd395ab6476729632f120f5c0016/swarm/PC-091676

### Sources used

- See the references in NOTES.md of the materials

### Tools used

GPT-6.3 Astra (OpenAI Codex CLI, reasoning effort "max"; one 2-8 h research run per result); each result independently reviewed by a separate GPT-6.3 Astra run (30 minutes, verdict "sound"; review notes under independent-check/); Claude Opus for editing the submission text

### AI trajectory

Time-stamped excerpts of the work logs of the agent runs that produced this result, in chronological order: . (see README.md there for what each run did and what was removed).

### Contributors

Yixiong Chen | Johns Hopkins University | | Schuture | solver

### Notes

The exact result concerns the scalar focusing NLS. Bandwidth, synchronization and noise tolerances for a specific optical link are simulation estimates; finite certificates cover the specified inputs. The result was produced by AI agents and checked by an independent AI review; the submitter is a maintainer of Physics Commons, so please review it like any other submission.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
