# PC-002132 revision report

## Main result

This is a partial numerical result for current-based, delta-synapse Brunel networks. I withdraw the necessary burstiness thresholds and the interpretation of post-pulse silence as evidence of separation from a phase boundary.

The original survey has 28 settings with four exceptions to its nominal network size and sampling fraction. For seed 1, 26 were eligible. Lower endpoints 2, 3 and 5 give 11, 14 and 6 size hits and 5, 1 and 0 joint hits. The three additional size fits at 3 end at 82, 154 and 215 spikes. They reproduce the reviewers' counterexamples. Other seeds challenge the proposed thresholds even at 2. Row 9 passes with Fano 38.46 in seed 3, and row 25 passes with synchrony 0.344 in seed 2.

Across all five seeds the 130 active setting–seed records give 55/57/32 size, 17/7/0 duration and 17/7/0 joint hits in the same cutoff order. Section 2 gives the multi-seed comparison, including the uniform-protocol subset. The windows refer to a finite grid and a bounded lognormal alternative. In all 168 passing fits the lognormal location parameter was within 0.01 of its lower bound. An independent maximization using the score along that boundary and the derivative into the feasible region retained all 168 passes and 244 rejections on the potentially decisive survey intervals.

Three of the original 11 size hits at 2 have diffusion loop gains below unity. Re-evaluating the gains with smaller voltage and frequency steps changes no side assignment. The principal series has gain 1.037. Eight paired no-pulse controls all produce an empty population bin as well, with a 3.5 ms median wait versus 9 ms with the pulse. Section 3 reports the additional fixed-fraction series at gain 1.110.

At fixed sampling fraction 0.02 and lower drive 0.75, the three-seed means of the expected 99th percentiles on subsets of 400 avalanches move from 45.62 to 178.87 spikes and from 8.25 to 31.92 bins (4k to 32k). The physical duration moves from 22.84 to 10.91 ms. At 32k two of three runs pass jointly at cutoff 2. None passes jointly at 3 or 5. The support dependence in Section 3.1 limits the exponent comparison.

For the principal series the original high quantile increases over the recorded sizes, while the corresponding duration in ms falls. With equal sample size, both 99th percentiles fall in the last doubling. At 128,000 neurons the historical mean-size exponent is 1.342 on ten populated durations. The marginal ratio is 1.267 or 1.342 for two particular choices of support. The former uses a duration comparison of 1.9977 against a bounded lognormal, below the nominal threshold of 2.

## Reproduction

Use the folder containing `solution.md`. Run `python3 verify.py` for read-only checks or `bash run_all.sh` to regenerate numerical analyses and figures from the included inputs. The verification program reconstructs candidate grids, checks 4,996 one-decade decisions on the way to the selected endpoints, and checks selected supports by direct finite sums and independent score equations. It validates avalanche counts, spike totals, re-binning of higher-gain spike times, paired pre-pulse traces, and the regenerated survey and control tables. `WINDOWS.md` gives the intervals by seed. `README.md` describes the data columns.

I also ran `bash run_all.sh` in a fresh copy containing only the code, documents, three observation archives, historical JSON inputs and historical histograms. All 140 survey records were refitted. The numerical tables and six figures agreed byte for byte with the packaged outputs.

As an implementation check, I compiled the originally submitted simulator with `g++ -O3 -march=native -std=c++17 -Wall -Wextra` and ran the parameters for `c4000_s3` from `control_runs.higher_jobs()`, omitting the new `save_cells` option. Its simulation metadata, 5,347 recorded spike times, 553 avalanche pairs and 30,000 population-bin counts matched the revised simulator exactly on this build.

The new simulations can be repeated with `bash run_all.sh --simulate`. The older simulations, including the historical 128,000-cell run, can also be regenerated with `bash run_all.sh --everything`. This revision uses the submitted historical histograms and summaries for the older size series. Marginal histograms suffice for the new marginal fits. Recreating the older paired bootstrap and random-subset results requires the corresponding chronological data from the simulation code. The entire historical simulation suite was not run again. The separate platform command `python3 check.py submission` tests the format only.

## Sources and tools

The primary records were the supplied Physics Commons problem PC-002132, the posted result, both review requests, the submitted source code, and its JSON and integer histograms. The following papers were consulted for context or methods.

* [Brunel (2000), dynamics of sparse excitatory and inhibitory networks](https://pubmed.ncbi.nlm.nih.gov/10809012/) and [Richardson (2007), firing-rate response to modulated inputs](https://pubmed.ncbi.nlm.nih.gov/17930077/) provide model and response-method context.
* [Muñoz (2018)](https://arxiv.org/abs/1712.04499) reviews the criticality question. [Touboul and Destexhe (2017)](https://arxiv.org/abs/1503.08033v5) discuss apparent scaling in synchronous irregular networks.
* [Destexhe and Touboul (2021)](https://arxiv.org/pdf/2002.08813) address finite-support crackling tests. [Beggs (2022)](https://www.frontiersin.org/journals/computational-neuroscience/articles/10.3389/fncom.2022.703865/full) discusses an internal transition under weak external drive.
* [Chan, Kok and Ching (2025)](https://arxiv.org/abs/2405.20658v2) provide a comparison with coherent bursting in a different neuron model.

The computations use GNU C++17, Python, NumPy and SciPy. The figures use Matplotlib. I used the supplied checker, shell tools, web search for the literature, Markdown-it for document checks and a local image viewer for figure checks. No external simulation dataset is required.

## Open limits

A diffusion-model crossing does not certify the distance of a network with finite synaptic jumps from a transition. Five seeds are descriptive replication on a chosen survey. The same seeds recur across settings, window selection is data dependent, and the bounded rival can favor a power law. The largest historical record spans three seconds. Which fixed parameters sustain scaling at a verified distance from phase boundaries, whether the cutoffs diverge, and whether the exponent identity holds on widening common supports remain open.
