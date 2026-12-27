# Extra mixed searches

**Computer-assisted (certified).** To check the claims in [ALL_ODD.md](../../ALL_ODD.md), run these in the submitted directory.

~~~sh
python3 -B -S all_odd.py
python3 -B -S relaxed_project.py --workers 3
~~~

To check correspondence between the chosen data and the saved trials run

~~~sh
python3 -B -S search/two_levels/choose.py
python3 -B -S search/two_levels/assemble.py
~~~

The first assembly selects the lower and upper mixed rows of `q20.json` and `q11.json` respectively. The single rows come from `level2.json`. The second gives the complete selection of vectors for every added tiling and OPE bound in `relaxed.json`. Neither assembly needs external packages. Passing `--write` replaces the corresponding data file with one generated afresh.

## Repeating numerical experiments

**Heuristic.** This directory includes exploratory scripts, both successful and failed numerical trials, and their outputs. Filenames are the stems used in the research runs. All the numerical scripts can overwrite data with matching names. Use a separate copy of the submission for research. From that copy, prepare an unpacked version of the main numerical archive as in [the search notes](../README.md).

~~~sh
here=$PWD
python3 -B -S search/unpack.py ../experiments
cd ../experiments/.tmp/work
source setup.sh
cd "$here/search/two_levels"
~~~

The setup sets the module path and the parallelism limits of numerical libraries. The main optimization files are in the unpacked `.tmp/work`, with the earlier exact arithmetic in `.tmp/searchbase`. The supplementary scripts resolve some other inputs, such as `certificates/reduce3.json`, relative to their own paths here. Run the following commands separately with the numerical environment in [versions.log](../versions.log).

| Command after `python3 -B -u` | Output log | Purpose |
|---|---|---|
| `scan13.py` | [trial13.log](trial13.log) | Search without using any unequal-pair family, for the four-row proof |
| `scan18.py 15 3 "[(.5,5,'ward')]"` | subset of [scan18.log](scan18.log) | Quick proof with the low scalar restriction only in the first product |
| `relaxed_search.py 17 3 5` | [relax17.log](relax17.log) | Case A tiles on the first smaller rectangle |
| `weak_gap.py 17 3 1.37` | [weak_gap17b.log](weak_gap17b.log) | Case B tiles, without a known stress direction |
| `single_search.py 23` | [single_search23.log](single_search23.log) | Additional single-correlator OPE rows |
| `trial_box.py 19 3` | [trial_box19.log](trial_box19.log) | Next tiling and OPE pair in A |
| `solo_box.py 19 3` | [solo_box19.log](solo_box19.log) | Next tiling and OPE pair in B |
| `trial_upper.py 21 3` | [trial_upper21.log](trial_upper21.log) | Leftmost strips in A |
| `next_flex.py 21 3 0` | [next21.log](next21.log) | Leftmost strips in B |
| `next_flex.py 23 3 1` | [next23.log](next23.log) | Further reduction in A |
| `last_solo.py 23 3` | [last_solo.log](last_solo.log) | Further trials in B |

**Heuristic.** `light.py` adds individual violated signs to a conic problem. `noiso.py` omits every unequal-pair family from the isolated terms. `no_odd_gap.py` instead keeps the relation between the two permuted occurrences of the first OPE coefficient, but allows additional scalar primaries from unitarity. `ss_only.py` appends the extra second-diagonal constraints to the numerical matrix. `tiles.py` provides candidate rectangle geometries and `trial_box.py` uses the known interval in both OPE variables. The optimization need not enforce all of the final checks. Its output is just an integer candidate.

**Reproduction notes.** The `check_*.py` scripts are historical selections of exact tests to run against trial rows. The second branch uses `check_solo.py` to test the complete spin-two matrix at 3. For example, with the module path from `setup.sh` removed, run

~~~sh
PYTHONPATH= python3 -B -S check_loose.py loose_50_fresh1_1_L23.json
PYTHONPATH= python3 -B -S check_solo.py solo_1370_new6_0_L21.json
~~~

The log [weak_gap17.log](weak_gap17.log) records an initial array shape error in the numerical code. The retry [weak_gap17b.log](weak_gap17b.log) included the corrected reshape. [check_next23.log](check_next23.log) ends when an unfinished search had yet to create one of the files. That check was repeated with the completed data in [check_fresh23.log](check_fresh23.log). The verification script in the parent proof directory rechecks the chosen rows with the final hypotheses.

**Reproduction notes.** Earlier `relaxed_*.py` and `assemble_*.py` snapshots are included as records of intermediate stages. To run an old stage, use a scratch copy of the submitted directory with its `relaxed.py` and `relaxed.json` replaced by the matching pair in this directory. For `relaxed_first.py` the early JSON was just the `rows` member of `weak500_55_3.json`. The delivered `relaxed.py` has options for the short stages too.

**Numerical.** `obsolete.py` and `past_tail.py` investigate particular failures of the old mixed vectors. See [past_tail.log](past_tail.log) and [obsolete.log](obsolete.log). The separate proof of six full-block sign failures is [FULL_TAIL.md](../../FULL_TAIL.md).


**Heuristic.** [combine.py](combine.py) repeats the multiplier optimization for the relaxed cases and compares to the submitted JSON. Use `python3 -B -u combine.py` here with `setup.sh` already sourced as above. The optional `--write` changes the JSON. See [combine.log](combine.log). [threshold.py](threshold.py) was an exploratory calculation for the version saved as `relaxed_full.py` and `relaxed_full.json`, prior to the last refinement in case B.

## Lowering the spin-two gap to 5

**Heuristic.** [spin5.py](spin5.py) tried changing the lower limit in the order-13 signs on the original 61 tiles. See [spin5.log](spin5.log). I then searched anew. The following commands run here in the numerical environment. Use a research copy and retain the relative locations of the proof inputs.

~~~sh
python3 -B -u try_five.py
for n in 0 1 2 3
do
    python3 -B -u split_five.py "$n" --through-one
done
python3 -B -S join_five.py
for n in 0 1
do
    python3 -B -u high_five.py 21 30 5000 "$n"
done
for i in 36 38 39 56 57
do
    python3 -B -u top_strip.py "$i"
done
python3 -B -S join_high.py
~~~

[try_five.log](try_five.log) and the four `split_five_*.log` files show the order-13 LP results. I used the 61 earlier tile geometries and alternately split the two dimensions when necessary. The original split runs also explored $x>1$ at this order. Two such linear programs stalled for several minutes and I stopped those local processes after their needed outputs for $x\le1$ had been written. The flag `--through-one` skips those extra trials. [join_five.py](join_five.py) selects only the 66 successful rows for $x\le1$. It compares bytewise by default. Passing `--write` regenerates the proof file.

I tried the strip $[1,1.1]$ separately at orders 17, 19 and 21 with radial cuts 24, 28 and 30. The last two arguments to `high_five.py` are the gap in thousandths and the group index. The new LP calls allow 12 seconds for a HiGHS attempt before the alternative solver. See the `high_*_5000_*.log` files. Two broad order-21 tiles succeeded. For each of the five other tiles both halves split at $x=1.05$ succeeded, see `top_*.log`. [join_high.py](join_high.py) selects all 12 order-21 vectors and defaults to bytewise comparison. The only proof inputs from these searches are the two JSON files, verified in [FOURIER.md](../../FOURIER.md). Numerical convergence is irrelevant to the mathematical validity of a chosen integer vector.
