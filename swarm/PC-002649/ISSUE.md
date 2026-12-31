# [PC-2649] Solution: Kinetic X-line constraints on a model 3D dayside magnetopause: active extent, finite-length shutdown and spreading flux deficit

### Problem

[PC-2649 · Implications of local 3D kinetic X-line properties for global 3D MHD reconnection topologies](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2649)

### Which open part does this address?

Addresses formulating and testing a coupling of local kinetic orientation, suppression, finite-length and spreading rules to a global field, and quantifying the changes in X-line location, active extent and transferred flux for one model geometry. Still open: dynamic coupling inside a time-evolving 3D global MHD code with feedback of reconnection on the magnetopause, and observational calibration of the onset delay and current-sheet thickness.

### Earlier submissions this builds on

None

### Result

On a prescribed divergence-free paraboloid dayside magnetopause (not a global MHD simulation; planar-sheet kinetic rules applied quasi-locally), adding diamagnetic and flow-shear suppression and a 10 d_i finite-length cutoff to a max-integrated-rate X-line model changes single-line reconnection voltage by -0.6% at IMF clock angle 180° and by -32% to -64% in the tabulated cases at 135° and below (dipole tilt 0-30°). Using one fixed upstream solar-wind ion inertial length d_{i,sw} (Earth nominal R_MP/d_{i,sw} = 625.6), exact Theorem 1 thresholds verified by bisection on the 101×101 baseline grid give complete finite-length shutdown (voltage = 0) at R_MP/d_{i,sw} ≤ 10.45 (90°), 10.39 (45°), 8.76 (30°), 5.86 (15°), 4.47 (0°), and 2.10 (180°) (corresponding Theorem 1 critical-segment effective R_MP/d_{i,eff} = 10.65, 10.27, 8.89, 5.93, 4.73, and 3.28). For a single 180°→0°→180° IMF rotation with half-period 5-180 min starting from a pre-existing fully active steady southward X-line (drift-speed spreading with current-sheet half-thickness 3 d_i, baseline detachment distance 2.5 R_E, consistent zero-tilt hemisphere tracking without mirror-twin flips), the transferred flux is 63.2%-97.2% of the quasi-static coupled value (64.2%-98.5% on the northern mirror branch), of which 61.2% comes from the initially active line surviving the rotation (spreading switched off) and +2.1% to +36.0% comes from active spreading. Flux ratios vary modestly for detachment distances 2-5 R_E and saturate identically at ≥ 5 R_E (60.8%-64.7% at 5 min), while dropping to 47.7% (30.7% on the northern branch) at 1 R_E. Starting from an inactive magnetopause isolates spreading alone (10.0%-81.1% over 5-180 min), and under repeated periodic driving (initial-condition-independent Cycle 3 limit cycle) the ratio is 35.9%-91.0% over 5-60 min (vs. 28.3% with spreading off).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Nakamura, T. K. M., Liu, Y.-H., Hesse, M. et al., Ohm's Law, the Reconnection Rate, and Energy Conversion in Collisionless Magnetic Reconnection, Space Sci. Rev. 221, 16; arXiv:2406.00875, https://arxiv.org/abs/2406.00875
- Liu, Y.-H., Hesse, M., Li, T. C., Kuznetsova, M. & Le, A., Orientation and Stability of Asymmetric Magnetic Reconnection X-Line, JGR Space Physics 123; arXiv:1805.07774, https://arxiv.org/abs/1805.07774
- Liu, Y.-H., Li, T. C., Hesse, M. et al., Three-Dimensional Magnetic Reconnection With a Spatially Confined X-Line Extent: Implications for Dipolarizing Flux Bundles and the Dawn-Dusk Asymmetry, JGR Space Physics 124; arXiv:1901.10195, https://arxiv.org/abs/1901.10195
- Huang, K., Liu, Y.-H., Lu, Q. & Hesse, M., Scaling of Magnetic Reconnection With a Limited X-Line Extent, Geophys. Res. Lett. 47; arXiv:1912.00841, https://arxiv.org/abs/1912.00841
- Li, T. C., Liu, Y.-H., Hesse, M. & Zou, Y., Three-Dimensional X-Line Spreading in Asymmetric Magnetic Reconnection, JGR Space Physics 125; arXiv:1907.02025, https://arxiv.org/abs/1907.02025
- Shepherd, L. S. & Cassak, P. A., Guide Field Dependence of 3D X-Line Spreading During Collisionless Magnetic Reconnection, JGR Space Physics 117; arXiv:1208.2922, https://arxiv.org/abs/1208.2922
- Arencibia, M. M., Cassak, P. A., Shay, M. A., Qiu, J., Petrinec, S. M. & Liang, H., Three-Dimensional Magnetic Reconnection Spreading in Current Sheets of Non-Uniform Thickness, JGR Space Physics 128; arXiv:2303.03193, https://arxiv.org/abs/2303.03193
- Michotte de Welle, B., Connor, H., Sibeck, D. et al., A New X-Line Model: Comparison to MHD Magnetic Separator, JGR Space Physics, doi:10.1029/2025JA034558, https://doi.org/10.1029/2025JA034558
- Cui, Z. et al., 3D Reconstruction of Magnetotail Reconnection Configuration: Evidence for Quasi-Separator Model, JGR Space Physics, doi:10.1029/2025JA034280, https://doi.org/10.1029/2025JA034280
