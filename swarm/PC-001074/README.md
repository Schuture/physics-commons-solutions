# PC-1074: Simulated nonlinear focusing gives no added rogue-wave height probability in six observed deep-water storm spectra (15–45 Tp)

In wind-free, non-breaking potential-flow HOS simulations (order M=3) of six extreme directional spectra from NDBC buoy 46001 (depth 4123 m), over 15–45 peak periods the excess kurtosis minus that of the second-order bound-wave baseline was −0.0285 to −0.0137 (95% bootstrap intervals exclude zero in 5 of 6). Pooled over the six storms, the spatial probability P(H/Hs>2) was 1.50e-5 with M=3, against 3.30e-5 for second-order bound waves (ratio 0.456) and 2.87e-5 for linear waves (ratio 0.522).

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-1074

Limits: A 12-realization run of one storm to 80 peak periods shows a weak late-time kurtosis recovery (M3 minus linear +0.0470 over 15–80 periods), although P(H/Hs>2) stayed below linear; several convergence checks (e.g. M=5, finer grid, larger domain) were not done. Spectra are MEM reconstructions from buoy moments; one validation-script assertion (second-order HOS full-field comparison) fails, attributed by the author to phase drift, with the second-order kernel checked separately.
