# [PC-6078] Solution: Model study: CD8–SHP-1 covariation and ERK feedback in T-cell ligand discrimination under protein variation

### Problem

[PC-6078 · Robustness of ligand discrimination to signaling-protein variation in a T-cell clone](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6078)

### Which open part does this address?

Addresses which network and fluctuation features (SHP-1 negative feedback, ERK positive feedback, proofreading depth, CD8–SHP-1 covariation, variance asymmetry, and intrinsic molecular noise) affect agonist sensitivity versus weak-ligand activation in two published well-mixed models at their reference parameters. Spatial organization, mixtures of agonist and self ligands, broader parameter exploration, measured multi-protein covariance, and validation in primary T cells remain open.

### Earlier submissions this builds on

None

### Result

In a well-mixed, single-ligand Lipniacki et al. (2008) SHP-1/ERK dual-feedback model (evaluated over 300 s and 360 s), with lognormal CD8 (CV 0.32) and SHP-1 (CV 0.62) variation, d ln CD8/d ln SHP-1 = 0.40, and CD8 modeled as scaling the ITAM phosphorylation rate, full 51-reaction Gillespie single-cell simulations (4,000 cells per headline case) show that intrinsic molecular noise substantially reduces the 30-ligand agonist gain compared with deterministic quadrature (68.0% to 78.9%): adding covariation raises 30-ligand activation (τ = 10 s) from 59.3% ± 0.8% to 62.8% ± 0.8% at 300 s endpoint and from 67.9% ± 0.7% to 73.6% ± 0.7% by 300 s peak ppERK (69.1% to 75.4% over 360 s), compared with fixed wild-type reference values of 67.4% ± 1.7% (endpoint) and 79.4% ± 1.4% (300 s peak) under pure intrinsic noise (which are wild-type reference points rather than upper bounds, as activation rises smoothly to 100% at 1.5–2× wild-type t_p and 99.8% endpoint / 100% peak at 0.5× wild-type SHP-1). By contrast, weak-ligand suppression at 10^5 ligands (τ = 2 s) largely persists under full stochastic simulation, falling 9.3× at endpoint from 6.73% ± 0.40% to 0.725% ± 0.134% (defensive mixture importance sampling: 0.685% ± 0.058%, 9.8×; deterministic: 7.38% to 0.657%) and 6.3× by peak ppERK from 9.00% ± 0.45% to 1.43% ± 0.19% (IS: 1.36% ± 0.19%, 6.6×). In the Francois et al. (2013) adaptive proofreading model, closed-form steady-state and boundary-slope expressions are derived, and with 5 proofreading steps at reference parameters weak-ligand activation at τ = 3 s remains 43.3% despite the same covariation.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Feinerman et al., Science 2008, https://pmc.ncbi.nlm.nih.gov/articles/PMC2673522/
- Francois et al., PNAS 2013, https://pmc.ncbi.nlm.nih.gov/articles/PMC3593884/
- Lipniacki et al., J. Theor. Biol. 2008, https://pmc.ncbi.nlm.nih.gov/articles/PMC2577002/
- Altan-Bonnet & Germain, PLoS Biol. 2005, https://pmc.ncbi.nlm.nih.gov/articles/PMC1262625/
- Dunlock & Regot, Sci. Signal. 2026, https://pmc.ncbi.nlm.nih.gov/articles/PMC13721107/
