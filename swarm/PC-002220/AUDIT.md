# What can be recovered from the posted tables?

## Inventory and projection

[The manifest](data/archive_manifest.json) lists the original files by relative name, byte length and SHA-256. It includes every original CSV header and the hash of the retained projection. The archive contains rows *about* configurations whose identifiers end in `.xyz`. Coordinate files and per-observation motif partitions are absent from this inventory. To check against a pristine copy, run the following with an unused destination directory.

```bash
python3 prepare_archive.py ORIGINAL NEW_DIRECTORY
diff data/archive_manifest.json NEW_DIRECTORY/archive_manifest.json
```

The projection keeps the original filenames. It reduces configuration references to basename keys within each system and removes the retired `n_iso5` and `f_iso5` fields and all legacy `esurf_*` columns. The latter also had a reference-region issue. `n_esurf_obs` is the original geometric eligibility count, independent of motif. Two stage files ended mid-record. The mW S6 and ML-mW S8 fragments have success flag 0 and only 10 and 9 CSV fields, respectively, counting the trailing empty field in mW. The manifest records the discarded fragments by position and field count. The retained stage tables have 46 and 120 last-stage rows respectively. They do not give the total trial counts of those stages. The successful configurations beyond the retained stage rows are kept with unknown ancestry. Historical averages printed in the original plotting script without source trajectories are outside this analysis.

## Why a rescaling would be underdetermined

This is a statement about the information in **count summaries**, independent of access to trajectories. Write $C,S,B=N-C-S$ for the core, shell and outside sizes, $h$ for mixed shell hits, $u$ for the narrower old whole-box total, $v$ for the mixed whole-box total and $w$ for mixed core hits. The old frame expression used $(h/S) B/(u-h)$. It contains neither $v$ nor $w$. The corrected expression uses $(h/S) B/(v-w-h)$.

For example, take $(N,C,S,u,h)=(1000,20,30,440,24)$. Both of the following hypothetical count tables fit those same inputs, with all 440 narrower sites in the outside region.

| Mixed total | Mixed core | Mixed shell | Mixed outside | Corrected ratio |
|---:|---:|---:|---:|---:|
| 820 | 4 | 24 | 792 | 760/792 |
| 780 | 4 | 24 | 752 | 760/752 |

All counts lie within the respective region sizes. The two corrected results differ even with the old formula's inputs fixed. These integers illustrate algebraic information loss, and are not simulated frames. The posted segment averages give less information still. In the separate snapshot files, the shell mixed count itself is also missing. See `legacy_integrity()` in [analyze_ice0.py](analyze_ice0.py) for an executable check. The recalculation replays identified trials and records the missing partitions. No ratio is imputed to an unreplayed trial.

## How to check the ring bounds

The archived snapshot tables do give total exact-ring hits $R$, shell hits $r$, $C$, and $S$. The unknown number of hits in the outside region is between $L=\max(0,R-r-C)$ and $U=\min(B,R-r)$, because the core can contribute anywhere from zero to $C$ hits. For the retained frames $L>0$, checked in `bounds()`. Multiplication of $[1/U,1/L]$ by $rB/S$ and separate averaging of the endpoints bounds the snapshot mean. These are algebraic outer bounds, with no independence or uncertainty interpretation. The [snapshot index](data/tables/snapshot_index.csv) records both endpoints and the successful-trial root, when known, for every configuration.

## Core limit and the last listed milestone

The original example command ended its list of orientational milestones at 30 for mW and 25 for ML-mW. The engine also passes the *last* milestone as an exclusive limit on the size of the ice-I core when computing shell statistics. There is reason to separate these parameters. For example, mW `s6_19.xyz` has a core of size 34, yet the corresponding S6 success (the 20th in row order) has 11 eligible observations out of 11. For `s6_26.xyz` the corresponding numbers are 30 and 21 out of 21. A strict core limit of 30 would reject the last observations if the recorded configurations are used. These data do not identify the historical upper limit. An XYZ saved at reduced precision can also change a threshold test.

For the replays we use the listed **crossings** as stopping conditions and a separate common **core limit** of 85, chosen to lie well above the observed core sizes. We require the resulting geometric count for every included segment to match `n_esurf_obs`. The largest observed core for each replay appears in the coverage section of `result.json`. The [snapshot cutoff check](data/tables/snapshot_core_limit.csv) gives the bounds with either listed final milestone as the model-specific limit, with 85, and without an active upper limit. The more restrictive choice drops two mW configurations and gives bounds of 0.243 to 0.277 over the remaining 156. It leaves the ML-mW sample unchanged.

## Replay design and uncertainty

A trial is identified by model, stage and zero-based row number within that stage. The first stage stores selected crossings. Within each later stage the archived `parent` field indexes the *successful* trials of the preceding stage, in row order. Ancestry can thus be followed without rerunning unsuccessful siblings. We use the original RNG initialization for each trial, check its parent draw against the entire historical pool and restore the full-precision parent configuration. Newly drawn velocities and rebuilt forces match the branch-start operations of the FFS engine. The replay checks the observed milestone hit or return at its recorded time and compares every retained field with its historical value. A mismatch aborts collection. This verifies agreement on archived observables. It does not guarantee bitwise identity to missing coordinates.

At each stage we first identify retained segments with at least one geometrically eligible observation. The denominators in the solution count **all** such segments in the archive. The two replay designs then differ.

* For mW, `--all --through-root R` replays all retained segments whose root index is at most R, including those without an eligible observation. The indices count first crossings before the original shuffle and truncation of the pool. Only roots retained in the historical pool have descendants. The mean covers just these early roots. There is no random sample over the other roots and no extrapolation. We leave the design-error fields blank.
* For ML-mW, all eligible stage-1 segments are included. At each later stage, shuffle the list of eligible indices within the stage using `random.Random(20261226 + stage)` and take the first requested number. The size at each stage is the smaller of the eligible count and the depth times the stage multiplier in `replay.py`. The subsample is nested as depth increases. A trial required only to start another trial has `selected=0`. Those trials supply no additional weight in the stage means. Sampling depends on indices and eligibility, without reference to corrected ratios. The [nested samples](data/tables/sampling_sensitivity.csv) show the estimates at smaller depths from the same shuffles. They share trials and do not constitute independent replications.

For an ML-mW stage sample of size $n$ drawn without replacement from $M$ eligible segments, with sample variance $s^2$ of their means, we report $\sqrt{(1-n/M)s^2/n}$. This is the standard design-based estimate of the standard error for a simple random sample from a **fixed finite list**. A census has zero subsampling error. These errors describe neither the variability across independent nucleation runs nor uncertainty about the true structure. In particular, a shared root can dominate one stage. The companion table gives equal-frame, equal-root (average the within-root trial means), and pooled-site alternatives to expose the weighting choice in both models. None of these choices converts the segment averages to path probabilities.

## Direct check of the two corrected comparisons

The following standalone Python calculation uses only the replay selection flags and integer counts, without reading an engine ratio or importing the analysis code. Run it from the directory containing this file. It uses exact fractions until printing. It shows the difference between averaging trial means and pooling the counts over sites and times.

```python
from collections import defaultdict
from csv import DictReader
from fractions import Fraction
from pathlib import Path
from statistics import mean

for folder, stage in [('mw', '5'), ('mlmw', '7')]:
    directory = Path('data/replay') / folder
    with (directory / 'stage_stats.csv').open() as f:
        trials = {r['trial'] for r in DictReader(f)
                  if r['stage'] == stage and r['selected'] == '1'}
    values = defaultdict(list)
    sh = sn = oh = on = 0
    with (directory / 'frames.csv').open() as f:
        for r in DictReader(f):
            if r['stage'] != stage or r['trial'] not in trials:
                continue
            n, c, s, h, hc, hs = (int(r[k]) for k in
                ('N', 'N_core', 'N_shell', 'iso5', 'iso5_core', 'iso5_shell'))
            b, ho = n-c-s, h-hc-hs
            assert b == int(r['N_outside']) and ho == int(r['iso5_outside'])
            if 5 <= c < 85 and s > 0 and b > 20 and ho > 0:
                values[r['trial']].append(Fraction(hs*b, s*ho))
                sh, sn, oh, on = sh+hs, sn+s, oh+ho, on+b
    assert set(values) == trials
    by_trial = mean(mean(v) for v in values.values())
    by_site = Fraction(sh*on, sn*oh)
    print(folder, len(trials), f'{float(by_trial):.6f}',
          f'{sh}/{sn}', f'{oh}/{on}', f'{float(by_site):.6f}')
```

| Model and stage | Trials | Mean of trial means | Shell hits / sites | Outside hits / sites | Ratio after pooling |
|---|---:|---:|---:|---:|---:|
| mW S5 | 13 | 1.040425 | 2964/3554 | 124923/155581 | 1.038664 |
| ML-mW S7 | 10 | 1.082149 | 485/569 | 32896/41182 | 1.067072 |

A site that appears at multiple observation times contributes once per observation in the pooled counts. These counts cannot be used as independent sample sizes. Trial selection and the regional mask are checked separately by the replay and coordinate checks.

## Replayed terminal coordinates and historical snapshots

The forward-flux engine analyzes each frame before saving it. In a separate operation, `save_xyz_box` wrote coordinates and box lengths with the default stream precision of six significant figures. The archived snapshot analyses used the saved configurations. We reproduce both measurement points in [crossings.py](crossings.py). Each replayed success has a stored, full-precision XYZ. The program checks 18 quantities against the final frame, including the three mixed-site counts. For a match to a historical snapshot, it identifies the success index from all preceding records of that stage, rounds the coordinates and box as before and checks all 18 archived numerical fields. The [output](data/tables/crossing_match.csv) lists any descriptors sensitive to rounding.

For example, mW S3 trial 62 is success 36 (zero-based indices). The orientational component size is 11 at full precision and 12 after rounding, agreeing with the archived `s3_36.xyz` descriptor. In ML-mW S6 trial 55, the last observation has 127 exact-ring sites with tetrahedrality at least 0.80. The corresponding rounded snapshot `s6_9.xyz` has 128. See [the frame counts](data/replay/mlmw/frames.csv) and [the archived descriptors](data/snaps_mlmw_206t_all.csv). The selected-snapshot recount retains the posted post-processing values. The new mixed-site ratios use the full-precision frames. The two datasets should not be merged by row number.

## Scope of the tests

The archive recount checks the joined snapshot and shooting descriptors, ancestry links, and the ranges of their counts. Finite-seed tests use known input geometry and fixed molecule identities. The recomputed trials have their own stage and frame identifiers. The analysis verifies that all eligible frame ratios reconstruct the engine's trial means, including the cases where a trial has no valid denominator. A missing ratio and a measured zero are treated separately.
