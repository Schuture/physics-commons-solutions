# [PC-1252] Solution: Carbon releases during declining CO₂ emissions: TIPMIP Phase 1 diagnostics and idealised tipping-pulse warming estimates

### Problem

[PC-1252 · Carbon-cycle tipping and warming as CO₂ emissions decline](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1252)

### Which open part does this address?

Addresses how prescribed or model-simulated land and ocean carbon changes alter atmospheric CO₂ and CO₂-driven global warming along declining, zero and negative-emissions pathways, including weaker mitigation. It remains open to isolate the causal AMOC effect with paired hosing experiments, including AMOC dynamical cooling and regional responses, and to represent regional dieback, abrupt permafrost thaw and methane feedbacks.

### Earlier submissions this builds on

[#7477](https://github.com/OpenRSI-Foundation/physics-commons/issues/7477). Independent work; no part is taken from them. #7477 proves equilibrium thresholds, stability windows and rate-induced tipping in two box models. The calculation here is separate: it gives the added warming of a prescribed carbon release along emission pathways and reads nine Earth system model runs (eight with AMOC output).

### Result

In a coupled state-dependent CO₂ impulse-response and two-layer energy-balance model, a prescribed 200 PgC vegetation (100 yr) plus 150 PgC ocean (200 yr) release at ECS = 3 K gives year-349 warming of +0.569 K on the 2 °C pathway, +0.470 K on the 4 °C pathway and +0.576 K on the 4→2 °C overshoot pathway (year-349 ranges over ECS = 2–5 K: +0.362–0.931, +0.264–0.855 and +0.352–0.954 K, with an early local maximum of +0.366 K at year 202 on 4→2 °C at ECS = 2 K). Extending to 2,000 years yields multi-century maxima at ECS = 3 K of +0.637 K (year 998) on 2 °C, +0.559 K (year 1599, local maximum within 2,000 yr) on 4 °C and +0.621 K (year 809) on 4→2 °C, so 2 °C exceeds 4→2 °C at the multi-century maximum across ECS = 2–5 K (0–2,000 yr ranges: +0.392–1.121 K on 2 °C and +0.381–1.047 K on 4→2 °C, all interior maxima; +0.319–1.089 K on 4 °C, where ECS = 2 K hits the iIRF100 = 97 yr cap at year 781 and ECS = 4–5 K are still rising at year 2,000). In single-member TIPMIP Phase 1 Earth system model output, 6 of 9 models are net land carbon sources after negative emissions stop at 2 °C (−41.8 to −212.9 PgC; the three net sinks are ACCESS-ESM1-5 +22.5, GISSE2.1-G-CC2 +10.6 and UKESM1-2 +4.4 PgC), and the 4 °C/2 °C ocean sink efficiency ratio is associated with the AMOC change between those runs (r = +0.924, p = 0.0011, n = 8; r = +0.723, p = 0.0666 without GISSE2.1-G-CC2).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Jones et al. (2026), Geosci. Model Dev. 19, 6941–6966, https://doi.org/10.5194/gmd-19-6941-2026
- Kaufhold et al. (2025), Environ. Res. Lett. 20, 044027, https://doi.org/10.1088/1748-9326/adb6be
- Köhn, E. E. (2026), TIPMIP_carbon_cycle postprocessed archive, https://github.com/eikekoehn/TIPMIP_carbon_cycle (commit `18b82693cc622227256945ec11c6e76a0fa35cc8`)
- Ritchie et al. (2026), Environ. Res. Lett. 21, 043001, https://doi.org/10.1088/1748-9326/ae3cad
- Sherwood & Forest (2024), Atmos. Chem. Phys. 24, 2679–2686, https://doi.org/10.5194/acp-24-2679-2024
