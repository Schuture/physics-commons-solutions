# PC-2941 · Infinite-volume waves in stealthy media

**Proved for explicit laws. Refuted as a universal implication.** The structure gap alone permits both attenuation and transmission. I specify the law, the incident channel and the observable in each assertion. A positive Lyapunov exponent, decay of a complex ensemble average, inverse loss of a bulk Green function and physical localization describe different measurements. [NOTES.md](NOTES.md) is the guide to the statements and hypotheses. [Core.pdf](Core.pdf) is a short proof route. [Proofs.pdf](Proofs.pdf) and the corresponding [Markdown chapters](proofs/) contain the detailed arguments, including for the separate positive examples.

## Main result

**Proved.** A simple law on the line starts with one pair per unit cell with iid half-separation uniform on $[a,2a]$, $0<a\le.01$. An explicit convolution equation adjusts pair centers, leaving every half-separation intact. A uniform origin makes the law stationary and ergodic. It has a true structure-measure gap $K=1$. For point interactions of strength $W=w$, or layers of width $0<b\le a$ with $W=-b\lambda k^2$, the infinite-length amplitude Lyapunov exponent has a strictly positive term of order $W^4$ at each fixed $0<k<1/2$. At every fixed $\lambda>-1$ other than zero, the leading low-frequency layer exponent is
$$
  \gamma(k^2)=
       \frac{b^4\lambda^4}{8(1+2b\lambda)}\,
                       \mathcal S_D(0)\,k^6+o(k^6),
               \qquad \mathcal S_D(0)\ge 4(.82)^2 a^2/12 .
$$
The local observable $D$ is the integral of the squared density primitive in (2.8). Sections 1, 2, 3.1, 4.2, (4.12) and 4A give the proof. At each fixed nonzero $w$ or admissible nonzero $\lambda$ there is **no zero-exponent interval anywhere** at positive energy, by Sections 3 and 4B. Localization in the small-scattering region is proved separately in 4C–4D. Section 15.1 gives a version with absolutely continuous centered diffraction.

**Proved.** The general frequency-tested fourth-order term in 4F changes by an exact sinc-squared multiplier on replacing points by finite layers at equal integrated strength. This result concerns the exponent after infinite length. The finite-word expansion in 4E is a separate calculation. The gap permits a zero fourth-order coefficient on a band even with later nonzero terms (4I). Other explicitly controlled laws give actual zero bands (4G–4H, 4J–4N) and a different response to points and layers on the same centers (4Q–4R).

**Proved.** Sections 4S–4V sample all free coordinates in an open chart of the usual one-dimensional collective-coordinate constraints. For example, use flat physical position volume in the chart with the zero-temperature prescription of S1. In every thermodynamic subsequential limit, $\liminf_{\epsilon\to0}\gamma/(a^2\epsilon^2)\ge1/24-Ca$ for sufficiently small $a$ in (C1), where $\epsilon=W^2/p$. There is also an exponential bound on mean transmission (4U.2), and exponential dynamical localization (4V.1). The patch restriction is essential to this proof. The argument estimates a conditional angular transfer operator after separating active blocks, without assuming independent positions.

**Proved.** The full support result of 4W extends positivity almost everywhere at each strength to both of these priors in almost every ergodic component. The law of 4X uses only one displaced particle per cell and flat position volume in a chart near an equally spaced lattice. It has positive exponent almost everywhere and a positive tested quartic on every window in the gap for points and finite layers. Section 4Y extends this to every cutoff $0<K<\pi$ with $K/(2\pi)$ irrational at unit density. [GroundStates.pdf](GroundStates.pdf) collects the chart arguments and their dependencies.

**Proved.** In 2D and 3D I use three distinct settings.

* For independent laterally shifted rows of balls, all evanescent orders are retained in reducing Maxwell, scalar and a decoupled longitudinal elastic problem to crossing channels. At fixed nonzero admissible contrast and low positive $k$, the coherent amplitude at normal incidence is bounded by $C e^{-cNk^2}$ for vector Maxwell and $C e^{-cNk^6}$ for the scalar case. Sections 5–7 give the typical rates and the different bound needed for the mean. Sections 7D–7E give an entire first-order band at a single sufficiently small contrast away from grazing. A different positive-entropy arrangement has a transmitting band at normal incidence (7F–7G). The transverse periods in these examples permit a proof of full-space absolute continuity and ballistic escape of physical packets across the transverse plane (7H–7I).
* For disorder in every spatial direction, Sections 61–63 construct a translation-mixing isotropic process with absolutely continuous centered diffraction. Under fixed contrast the inverse mean propagator has strictly positive loss at every sufficiently low **real** dispersion crossing with leading term (63.2). The mean field has a distance bound (34.1) faster than any stretched exponential with exponent less than one. The common-shift averages and removal of damping in Sections 30–32, and their use in the isotropic geometry, warrant especially close scrutiny. This example has very long correlations.
* For a second isotropic law with shorter correlations, Sections 64–68 and 71 give a positive fourth-order density for all free momenta $0<|p|<K/2$, a resolved positive kinetic linewidth at fixed contrast, and absence of stationary modes at any prescribed nonzero momentum in a low interval. Sections 38–55 give results for wider classes. The scale limits have their own hypotheses and order of limits.

## What was tested

**Numerical.** [NUMERICS.md](NUMERICS.md) includes the calculations, limitations, and links between [scripts](scripts/), [outputs](data/) and [figures](figures/). The numerical tests are independent of the proofs. I used small exact-arithmetic, finite-dimensional, high-precision and Fourier tests of the estimates. The large runs include 72 streams of $2^{30}$ paired cells in 1D, 384 independent Maxwell stacks at each final size through $2^{28}$ and $2^{31}$ rows respectively, a separate recombination experiment for rare powers, fully nonperiodic bulk coefficients with up to 50,331,648 points, and a positive-frequency torus experiment at $k=\pi/8$ using the limiting small-radius double scattering. The finite Fourier windows, shape approximations, lead and rare-event effects in these tests are discussed in the numerical notes. **Heuristic.** Applying the asymptotic distributions at particular finite parameters is an extrapolation. No finite simulation resolves the hierarchy lengths of Section 63.

## Reproduction

Paths below assume the directory containing the original checker. Only the first command is a submission-format check. It does not verify mathematics.

```sh
python3 check.py submission
cd submission
bash scripts/reproduce.sh smoke small-run
bash scripts/reproduce.sh checks
bash scripts/reproduce.sh samples
JOBS=3 bash scripts/reproduce.sh billion
bash scripts/reproduce.sh figures
```

The last four stages are also `bash scripts/reproduce.sh all`. They use the CPU only and save to `reproduced/` by default. The billion-cell stage can take hours. The provided outputs can be inspected immediately. Use Python 3.10, [requirements.txt](requirements.txt), a C++17 compiler invoked as `g++` and double-precision FFTW with `libfftw3.so.3`. The scripts set library thread counts and use local scratch. The pseudorandom seeds in the scripts regenerate the raw samples. For the proof typesetting alone, with Pandoc and Tectonic on the path, run `python3 scripts/make_book.py`, `python3 scripts/make_book.py --core` and `python3 scripts/make_book.py --ground` inside `submission/`. These PDF builds use no experiment results other than the already supplied plots. The linked Markdown files are the source of the proofs.

**Numerical reproduction check.** On this node I compared all 98 data files and six figures against a separate run with [verify_outputs.py](scripts/verify_outputs.py). For the 72 long streams I used the saved raw table for the postprocessing rerun and independently regenerated the first two full streams. The 102 regenerated data rows matched the raw prefix exactly. I reran the smaller checks and other sample drivers from their seeds. All compared bytes matched. The repeated use of that one raw table is important when interpreting this check. Differences in floating-point libraries or compilers can change the bytes. To repeat the comparison after the full reproduction, run the following from `submission/`.

```sh
python3 scripts/verify_outputs.py reproduced
python3 scripts/long_line.py --seeds 2 --jobs 2 --save reproduced/repeat
python3 scripts/verify_outputs.py reproduced --prefix reproduced/repeat_raw.csv
```

**Proof navigation.** The 39-page core volume is sufficient for checking the two central counterexamples. The 78-page ground-state volume includes its prerequisites and the one-particle extension. The full 441-page volume starts with a guide and has a linked table of contents. The formal checker reported `format ok, claimed verdict: proved`. The analytic proofs are for specialist review and have not been machine-verified.

## Sources and tools

The literature cutoff is 25 December 2026. [SOURCES.md](SOURCES.md) gives the full comparison, links, theorem and equation numbers, prior submissions and access limitations. In particular I consulted the [Physics Commons listing](https://openrsi.foundation/openrsi-physics/commons/p/PC-002941/), [Yuan, Vanoni and Torquato (8)–(17)](https://arxiv.org/pdf/2610.02501v1), [Klatt, Steinhardt and Torquato (1)–(3), Section 5](https://torquato.princeton.edu/wp-content/uploads/2026/06/Paper_502.pdf) and [Kim and Torquato (41)–(47)](https://arxiv.org/pdf/2401.08448). The closest prior all-orders stack calculation I found is [Denis Titov, Physics Commons 1842](https://github.com/OpenRSI-Foundation/physics-commons/issues/1842), statement (1), for 2D disks. I use his approach to evanescent orders and independently derive the required reduction, dependence estimates and rates. See the linked comparison also for Feng-Yuan Kuang's submissions 6467 and 6753. I consulted [Björklund, Theorems 1.1–1.2 and Corollary 4.7](https://arxiv.org/pdf/2607.25616v1) on the structure of processes with a gap. Searches used the web, arXiv and journal sites, GitHub, Physics Commons, Zenodo and Hexagon. I used public PDF and text retrieval, GitHub tools, `pdftotext`, Python with NumPy, SciPy, pandas, mpmath, Numba and Matplotlib, C++/FFTW, shell tools, Pandoc and Tectonic. The proof and verification log is [progress.md](progress.md).

## Remaining questions

The hypotheses do not identify the thermodynamic law of a collective-coordinate optimizer. Sections 4S–4Y concern restricted charts. The unrestricted law remains open. I leave open the physical spectral type of the individual fully disordered 2D and 3D media, and a strictly positive infinite-distance exponential rate at fixed real frequency in the isotropic examples. The stronger physical spectral and exponential transmission results rely on transverse periodicity. The elastic calculation uses a longitudinal invariant sector and does not address arbitrary coupled elastic modes.
