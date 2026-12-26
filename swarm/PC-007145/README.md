# PC-7145: PSP E01–E28: switchback-patch autocorrelation is fit much better by time decay than by a purely spatial scale

For Parker Solar Probe encounters E01–E28 (63,903 10-min bins), with ballistic mapping to 2.5 solar radii and radially normalized log10(z_parker+0.005), where z_parker=(1−b̂·b̂_Parker)/2, the 2D space-time autocorrelation is fit with weighted R²=0.925 by a time-only exponential and 0.534 by a space-only exponential. A separable space-time exponential (R²=0.927) gives τ0=2.00 h (95% encounter bootstrap 1.56–2.65 h) and angular scale Δθ0=16.3° (5.69–200°), so the spatial scale is poorly bounded from above.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-7145

Limits: Single-spacecraft ballistic analysis without PFSS connectivity; rapid velocity scrambling (100 km/s, 2 h) applied to a static 5° pattern can mimic the short timescale seen beyond 35 solar radii. Scan speeds above 2°/h occur only very near the Sun, where switchback amplitude collapses. Discrete-patch durations and cadence (about 5 h) also match filtered broadband f^-0.9 noise, so they do not establish a characteristic clock.
