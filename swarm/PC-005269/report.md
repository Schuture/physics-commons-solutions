# PC-005269 revision report

## Main result

The revised calculation treats enantiomer-dependent high harmonics from a gas driven by two crossing, phase-locked colours. The randomly oriented four-centre short-trajectory SFA supplies the local polarization. A forward 3D angular-spectrum Maxwell calculation attenuates each harmonic field from its production plane to the gas exit. All conclusions about measured intensities are conditional on the stated model and detector.

The equilibrium-compatible main reference is 0.500 bar of carvone at 490 K. At 1° half-angle, 60 µm waists and 0.5% prescribed ionization, the nominal H22 chiral and relative phase lengths are 0.314 and 5.90 mm. In a 250 Mb limonene-based scenario the intensity and field lengths are 5.44 and 10.88 µm. The nominal relative phase change is 0.0058 rad in one field length. Two colours suffice for interference over this depth. The focused 1.2 mm run gives about +0.225% contrast in the specified central angular window. The exact axial ray vanishes by symmetry.

The 0.500 bar, 404 K point exceeds saturation. Its 0.353 and 5.27 mm estimates are retained only as formal phase scales. The old interpretation of near-quadratic growth over 20 mm is withdrawn. At a fixed exit the last 100 µm account for over 99.9% of the signed difference in both wide-beam proxy runs. Even the separate historical scalar H21 control at the new density changes its moving-exit 20-to-5 mm ratio from 17.41 without loss to 0.804 at 230 Mb when the source and integration rule are held fixed.

With the revised H22 method at fixed 250 Mb, the contrast changes from 0.21806% at the old formal density to 0.22484% at the main density. The direct exit-layer check resolves the attenuation with a 0.25 µm step. Integrating the final 240 µm of the focused H22 volume with Simpson’s rule gives 0.224854% contrast. The signed difference agrees with the 1.2 mm production calculation to 0.015%. Retabulating the microscopic source at finer parameter and phase resolution gives 0.226291% on the main propagation grid.

## How to reproduce

In the directory containing `solution.md` run the following commands with Python 3.10, NumPy 2.2.6, SciPy 1.15.3 and Matplotlib 3.10.8.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 benchmarks_and_scans.py
python3 legacy_control.py
python3 exit_layer.py
python3 make_figures.py
python3 verify.py
```

The input constants are in the code. The computation is offline. `python3 benchmarks_and_scans.py --analytic` provides a fast check of the gas parameters, phase estimates, mode tuning and absorbing kernel. `verify.py` also runs on the saved JSON using the standard library alone. The seven harmonic orders, both moving and fixed exits, and the numerical refinements were rebuilt from source. The saved analytical output matched the fast run, and the independent numerical checks passed. `proof.md` gives the conditional impossibility arguments and the field bound.

## Sources and tools

* The supplied problem, earlier issue, review and posted calculation defined the scope and historical controls.
* The [NIST Chemistry WebBook carvone entry](https://webbook.nist.gov/cgi/cbook.cgi?ID=C99490&Mask=4&Units=SI) gives the SI Antoine parameters and temperature interval from [Stull (1947)](https://doi.org/10.1021/ie50448a022).
* [Śmiałek et al. (2012)](https://doi.org/10.1039/C2CP22847E), especially [Fig. 11 and Section 5.4](https://scispace.com/pdf/limonene-electronic-state-spectroscopy-by-high-resolution-svogjo9h1h.pdf#page=7), give the absolute limonene absorption scale and its electron-scattering origin near 15 eV. The [MPI-Mainz UV/VIS Spectral Atlas](https://doi.org/10.5194/essd-5-365-2013) supplies the [116 nm datum](https://www.uv-vis-spectral-atlas-mainz.org/uvvis_data/cross_sections/Terpenes/Limonene%28C10H16%29_Smialek%282012%29_298K_116-285nm.txt). Section 2.3 of the solution gives the explicit interpolation. The spectrum has not been digitized point by point.
* [Löhr et al.](https://arxiv.org/abs/2610.05271), Tables I and II, supply the low-order benchmark and neutral susceptibility normalization. [Li et al.](https://arxiv.org/abs/2609.12944) and [Neufeld et al.](https://arxiv.org/abs/2503.19433) give context for chiral light and earlier propagation studies. [Mayer et al.](https://arxiv.org/pdf/2612.09919) use a thin gas jet for high orders.
* Tools used include web and PDF lookup, text extraction, Python, NumPy, SciPy, Matplotlib and the supplied format checker.

## Limitations

The vapour check tests equilibrium pressure. The cross sections are scenarios based on a close analogue with separate 20 and 100 Mb sensitivity runs. The real neutral XUV index is a reference. Actual complex carvone dispersion, ab initio continuum dipoles and yields, depletion, pulse propagation, competing three-colour channels and high-harmonic capillary coupling and loss remain open. The evidence for the three-colour construction concerns real wave vectors and propagation of two assumed source terms.
