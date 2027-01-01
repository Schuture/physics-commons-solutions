# Using the results

Start with [NOTES.md](NOTES.md) for scope and links to the proofs, the [paper](paper/main.pdf) for the main argument and [sources.md](sources.md) for the literature checks. The following instructions are for a shell in the directory **containing** `submission/`. All the data, code and proof inputs are included. You can copy `submission/` alone into an empty directory. The only temporary location the scripts need is the sibling `.tmp/`.

## Shortest path through the evidence

| Question | Primary evidence | What it uses |
|---|---|---|
| Does the prescription work on the complex wave? | [Paper §§2–3](paper/main.pdf#page=2), Theorem 1 | Finite Darboux identities, a thin set of interfering poles and a scalar projection estimate. This proof stands on its own. |
| Are the designs a null test against free streaming? | [Paper §4](paper/main.pdf#page=7), [trial and enclosure](certificate/README.md) | Symmetries of the target and integer bounds on the kinetic residual. No field data. |
| What did independent instruments measure? | [Direct solver](numerics.md), [finite checks](large-pairs.md), [receiver proof](field-only.md), [stepper](optics.md#9-a-512-pole-propagation-from-samples-alone) | The direct solver and stepper use complex samples. The independent finite checks use the original scattering lists. The receiver proof takes samples and a step size. |
| Does the launch measurement predict the output without assuming an ensemble? | [Paper §5](paper/main.pdf#page=11), [transfer](transfer.md), [one-ended scan](prefix.md) | Analytic space-time transfer and the field energy budget. No randomness assumption. |
| Is that law of log normings forced? | [Paper §6](paper/main.pdf#page=16), [inverse proof](inverse.md), [exception](pairs.md), [general criterion](singular.md) | The preceding column limits, interpolation, or singular values on spectral boxes. |

The additional theorems on local statistics, fluctuations, precision and device control have their own hypotheses. The first two rows can be evaluated independently of those extensions.

## Quick audit of saved data

Run `python3 submission/code/quick.py` with Python and NumPy alone. It recomputes contrasts and standard errors directly from the three-band measurements, checks the reported receiver discrepancies and the arithmetic comparison of the archived enclosures, and rechecks the forecast, time stepping and four-slice comparisons. It treats the saved observations and certificate tables as inputs. The verification modes below reconstruct the underlying enclosures. The [recorded audit](results/quick.txt) shows example output.

## One measurement, one prediction and a new launch

Use 64-bit Linux, GNU make, GNU C++17 with libquadmath, the FFTW double runtime `libfftw3.so.3`, and Python. The run used g++ 11.4.0, Python 3.10.19, numpy 2.2.6, scipy 1.15.3, matplotlib 3.10.8 and python-flint 0.9.0. Use the normal interpreter with checks enabled. A repeatable starting point, with these dependencies on the search paths, is

~~~sh
bash submission/reproduce.sh demo
bash submission/reproduce.sh continuum
~~~

* The first command compiles the small libraries, runs a **field-only** receiver on a saved 4,096-pole pair, checks it against independently certified numbers, and runs a spectral image receiver on a separate input window. It also prepares a new pair from [example.json](example.json) and checks two implementations of the launch rule. The derived image and new fields are in `.tmp/dos.npz` and `.tmp/demo.npz`. See [prescribe.md](prescribe.md) for designing other targets.
* The second verifies **both continuum certificates** and diffs their integer bounds against the archived ones. These take no waveforms as inputs. For the primary contrast alone one needs just a C++ compiler and [certificate/](certificate/README.md). For the further test with identical patch populations see [shell-cert/](shell-cert/README.md).
* The demo also runs a **forecast using only measured launch data** in [scan_input.npz](results/scan_input.npz). The one-way scan takes the complex arrays on \([-3L,3L]\), spacing, scale and the requested slow distance. It predicts the two central cells of each arm before any comparison with output observations. See [forecast.md](forecast.md) and the [one-anchor theorem](prefix.md).
* The four separate array rows in [big_fields_4096_0.npz](results/big_fields_4096_0.npz) are A and B at launch and at the readout plane, indexed as `q[arm,plane,sample]` on the two consecutive central cells. The only other data in the file are `dx`. The receiver by itself can be run as below. No design calculations, eigenvalues, verification outputs or labels are needed. The two fields in this example have a downstream intensity contrast of about 0.4092. The prediction near 0.4433 is a large-system limit. It has a finite-draw spread.

~~~sh
python3 submission/code/demo.py submission/results/big_fields_4096_0.npz
python3 submission/code/meter.py submission/results/window_A_0.npz .tmp/map.npz --seed 75173062
~~~

The first uses fixed spectral bands. The second produces the unthresholded two-dimensional DOS smoothed at the specified resolution on a fixed rectangular grid. The offset reproduces [meter_example.npz](results/meter_example.npz). [Numerics](numerics.md) defines the probes, cell conventions, checks on discretization error and sampling uncertainty. For the 8,192-sample finite drive, use [launch_pair.npz](results/launch_pair.npz) with [optics.md](optics.md). The smaller pilot and the spectral-slice records have their own sample rates, grid sizes and modulation rules.

## Independent checks

The [script](reproduce.sh) gives the command order. Use `WORKERS=1` through `WORKERS=8`, default 6. It sets BLAS and other numerical thread counts to one per worker. With individual commands use the same environment, in particular `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`. Make the libraries with `make -C submission/code` before using the individual Python tools, even for verification, since they share import paths. Only the integer acceleration library is used as compiled application code for proof decisions in the batch verifier.

| Command after `bash submission/reproduce.sh` | Work performed |
|---|---|
| `precise` | Verify the refined three-disk bounds in the paper by the signed quadratic enclosures. The first `continuum` check uses a simpler and wider bound for this test. |
| `forecast` | Run the launch-only scan and transport calculation on 64 pairs of 512 poles, repeat discretization tests and compare to independent output observations. |
| `doublets` | Recheck the [exponentially close pairs](pairs.md) at 32 and 128 poles, using complex balls, fixed global poles and equal norming magnitudes. |
| `individual` | Verify the small and large individual pairs, two shallow-spectrum examples, two delay examples and the programmed peak. |
| `receiver` | Prove 24 counts and bound eight cell intensities by direct scattering from **samples alone**. Compare with the separately certified reflectionless data. Takes several minutes. |
| `tolerance` | Certify the coherent-error budgets for those 24 counts, again using the complex samples and spacing alone. |
| `commands` | Verify the finite piecewise linear controls and the downstream measurements **including radiation**. This can take over half an hour. |
| `digital` | Verify the analog commands and then the [binary words](digital.md) and error bounds for their global discrete data and local measurements through propagation. This includes the `commands` step. |
| `forward` | Repeat propagation and comparison on a 512-pole pair, starting from sampled envelopes. This can take hours with one worker. |
| `ensemble` | Recheck every archived pair from its dyadic input and sign witnesses. Compute ball enclosures of finite-ensemble statistics and differences from the sampled receiver. |
| `read` | Reread the 512-, 2,048- and 4,096-pole field archives with fine angular scans, phase winds and the two near-circle estimators. This rewrites their numerical results. |
| `summarize` | Recompute the main tables, tests, plots and optical comparisons from the stored arrays. Rewrites summaries. The certificate summaries here assume prior verification. |
| `regenerate` | Generate all simulation ensembles, finite certificates and plots in sequence, including the longer follow-up tests. This can take many hours. It overwrites results. Use a **separate fresh copy**. |

For example, to verify just the first four pairs at size 128 after building, run

~~~sh
python3 submission/code/batchcheck.py verify --n 128 --count 4
~~~

The full ensemble verification is much more expensive than the demo. To verify both sides of the [exact comparison](results/comparison.json), run `precise` as well as `ensemble`. The comparison can be repeated from the archived bounds alone with `python3 submission/certificate/compare.py`. The dyadic data in `results/certified_*.zip` make it independent of RNG or floating design differences. The optional `--replay` also checks bitwise regeneration of the input data on the original numerical stack. This additional test can be sensitive to libraries, elementary functions and CPU. The arguments, discretizations and exact meaning of the certificates are in [finite-pairs.md](finite-pairs.md), [large-pairs.md](large-pairs.md), [edges.md](edges.md), [delay.md](delay.md) and [peaks.md](peaks.md). The ball calculations rely on the enclosure semantics of Arb in FLINT. All certificate programs reject inconclusive bounds. A separate generation step may try a different method on such an input.

For the certified receiver, [field-only.md](field-only.md) specifies the two inputs, comparison and error proof. You can check a single window without any compiled project library or design code. The [compact control certificate](compact.md) uses the separate [energy identity](radiation.md). For the smaller positive-contrast example alone run the following after building

~~~sh
python3 submission/code/drivecheck.py --n 32 --i 1
python3 submission/code/driveout.py --n 32 --i 1
~~~

## Repeating the numerics

For full regeneration use a fresh copy of the entire directory, including `certificate/` and `shell-cert/`. The continuum bounds are inputs to the comparison. To verify these inputs use the `continuum` and `precise` commands. Numerical jobs cache per-trial arrays under `.tmp` to allow restarts. Use a new sibling `.tmp` for each variant. Direct measurements in the main experiment have axes **trial, arm, stage, cell, observable** in `ensemble_N_count.npz`. The stages are launch, propagated and the isolated-position control. Observables start with populations ordered by increasing real spectral part, then intensity. `main` also has the three inner spectral tests. `aux` concatenates cell widths 1/8, 1/2 and 1, with respective counts 32, 8 and 4. The scripts preserve the earlier sample sizes and also regenerate 256 pairs for every size. The larger data files include the earlier trials. [cells.csv](results/cells.csv) is a human-readable table.

* [targets.py](code/targets.py), [predictions.py](code/predictions.py) and [innovations.py](code/innovations.py) provide the prescribed functions, quadratures and label predictions. [ensemble.py](code/ensemble.py) makes the waveforms and obtains direct observations. [analyze.py](code/analyze.py) computes paired statistics. The exact interval comparisons are a separate calculation.
* [reset.py](code/reset.py) and [pulse.py](code/pulse.py) use the two fine traces in the sample launch archive. They produce alternative commands with a common phase increment or independent IQ perturbations before pulse shaping. Both examples run in the demo. See [one-phase.md](one-phase.md) and [pulse.md](pulse.md) for the proofs and exact decoding instructions.
* The optical time stepper and the field receiver take only complex samples and grids. The `tx_legacy_*` files document an earlier noise seed overlap, discussed in [optics.md](optics.md). Only the corrected noise schedule enters the final inference. A clean run first recreates those old files, then uses the corrected schedule.
* Clean regeneration can give small numerical differences. The long split-step propagation, optimizer outputs, phase near a shallow zero and estimates close to a bin threshold are particularly sensitive. Recheck the reported refinement diagnostics when changing platforms. A certificate about an archived input has no floating-platform tolerance on that input.
* The two integer or ball continuum verifiers are separate from regeneration. Trial coefficients are proof witnesses. Optional generation scripts are provided in their directories. Do not replace the archived coefficients when checking a specific published enclosure.

To rebuild the paper with its archived graphics, use `mkdir -p .tmp` and `tectonic -o .tmp submission/paper/main.tex`, or compile `main.tex` twice from `submission/paper` with a standard LaTeX PDF toolchain. This step has no role in numerical verification. The format checker supplied with the task tests the shape of the submission only.


## Checking the archive

Before regenerating or rewriting any results, run `(cd submission && sha256sum -c SHA256SUMS)` to check file integrity. The manifest covers the submitted sources, proof witnesses, observations, figures and documents. New compilation products are outside the manifest.

