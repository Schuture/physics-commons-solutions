# PC-1942: Thin c-Si efficiency under the Collin–Giteau multi-resonant envelope: 30.65–30.86% at 17.5–18.5 µm (300 K, numerical)

Numerically, for undoped c-Si at 300 K under AM1.5G with a perfect rear mirror, A_ub = 1−exp[−(8π/√3)n²αd], Green 2008 optics, Niewelt 2022 Auger and Debye–Hückel bandgap narrowing, η_max = 30.65% at d = 17.55 µm for isotropic emittance A_ub, 30.78% at 17.66 µm for hemispherical emittance 1−exp(−4n²αd), and 30.86% at 18.48 µm with zero radiative loss. The same model gives Lambertian benchmarks of 29.22% at 114.5 µm (rational form) and 29.34% at 101.1 µm (exact, diffuse rear), and 29.85% at 60.9 µm for the isotropic 4n² absorptance bound.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-1942

Limits: A_ub is an ideal upper bound, and isotropic emittance equal to A_ub violates the bulk density-of-states sum rule below about 109 µm (capping it at min(1, 4n²αd) gives 30.77% at 17.37 µm). Values depend on the recombination and bandgap-narrowing models (±20% Auger changes the 30.78% case to 30.66–30.93%), and Debye–Hückel narrowing stands in for the full Schenk model, especially uncertain below 1 µm. The statement that isotropic 4n² trapping stays below 30% applies to the baseline material model.
