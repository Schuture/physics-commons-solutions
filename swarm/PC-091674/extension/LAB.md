# Data reduction and bench order

**These are proposed settings and pre-data predictions.** No measurements are bundled. The protocols and their budgets are separate. See [card.pdf](card.pdf) for the printable version of the main runs and [proofs.pdf](proofs.pdf) D1–D15 for derivations. All photon numbers are incident at the imaging apparatus. Engineering time, source preparation and preliminary alignment are separate. Do not mix specifications between tests.

## Quick disk test, one counted port

Read [SQUARE](SQUARE.md) for the phase, flux, leakage and profile requirements. Use two orthogonal reflection differences in sequence. Prepare A on the axes and B on the diagonals. Each image has four incoherently mixed points. On a separate trusted computer create a **new** secret order file. Its second column is the batch number containing B. Take 100 rounds, 300,000 expected incident photons per batch, independent Poisson fluxes and independent fair swaps. Report only the two scalar totals to the decision recorder. These commands illustrate the key, the first decision with example counts and the final scoring command.

```sh
python3 -B submission/pair_readout.py draw square disk_key.csv
python3 -B submission/pair_readout.py observe square disk_answers.csv 1 1 8
python3 -B submission/pair_readout.py score square disk_answers.csv disk_key.csv
```

Use the actual two totals in order in the second command. Advance the round number by one and archive each decision with a witness before the next round. Only unblind after all 100 commitments. The threshold is 82 correct in the **local** trial. Use a fresh key and record for the correlated control. Its score and count variance are a separate forecast. Do not pool controls or report the better score. Source control, true incoherence, spatial and power accuracy and lack of source-dependent timing marks are external hardware obligations. The recorder cannot enforce them.

### Alternative using one hidden command per pulse

Use [PULSES](PULSES.md) and select mode `pulse` instead of `square` in all three commands. Take **200 rounds**, 30 million pulses per batch at 0.01 incident photons per pulse, and record one binary hit or empty slot per pulse. Sum the hits for the recorder. The threshold is **168** wins. The secret key file gives the batch orders only. Supply fresh private uniform two-bit vertex commands at the source for every pulse, including empty ones. Keep the commands off the recorder. A shared command within a slot is allowed. Predeclare this source model and its timing and energy bounds. The D10 ceiling for independent photons would be too stringent a comparison here.

### Pulsed version with calibrated common steering error

Predeclare [AFFINE](AFFINE.md) and use the mode `affine` in all three commands above. The trigger, private two-bit steering and slot requirements are the same as D12. Use **171 wins out of 200**. Check the residual command errors after one common linear deformation and offset (U1). The leakage caps are 0.0006 per stage and 0.000001 on the joint moment, with the other simultaneous requirements in D13 §1. This has different tolerances and a different threshold from D12.

### Optional detector hold-off for the affine trial

Use [HOLDOFF](HOLDOFF.md) for a detector with an electrical hold-off and bounded late afterpulse hazard. Keep the same 171-of-200 decision. Fully reset before each batch. Disable the next 100 gates after every click for the 10-microsecond option. Record every scheduled slot in the incident budget. Save headerless CSV for one round, with two integers per row giving batch (1 then 2) and the zero-based slot of each recorded hit in order. End **each** batch with its exclusive endpoint 30000000 even with no hits. Check the record by running

~~~sh
python3 -B submission/holdoff.py round.csv --gates 100
~~~

Use the two printed counts in the affine observation command. The script rejects a hit on a disabled gate. It cannot detect lost events, insufficient resets or violations of the conditional detector model. See card.pdf p. 9.

### Optional private source monitor

Use [SOURCE](SOURCE.md) for the affine version with common power uncertainty of up to 5%. On the trusted source controller, after all 200 commitments, run

~~~sh
python3 -B submission/source_check.py audit.csv
~~~

Use one private headerless file of 1600 rows in order by round (1–200) then angle index (0–7). Each row gives those two integers, the total frequency of that command and the number of monitor hits in the first five million slots with this command, or all its slots if fewer. Both even and odd command subtotals must be 30 million per round. The monitor uses its own high-flux beam and trusted reference. Keep the entire file and any failure indicators off the decision recorder. Report failed studies. Only after a pass report the affine score and confidence limit. Add $2\cdot10^{-9}$ to the printed camera tail, capping at one. Read D15 for the meaning of the unconditional error bound and monitor assumptions. See card.pdf p. 10.

### Reporting the wins

For each of the three disk ordering experiments, the scorer reports a 99% lower bound on the average conditional probability of a win and the ideal-camera dose ratio required to match it. Read D13 §6 for the precise guarantee. It concerns one predeclared primary trial, with its own model and shot budget. Do not use it on the best of several runs. The score lower bound does not rely on the assumed receiver transfer function. The comparison with a camera still requires the stated source, flux and information limits. At 196 out of 200 the D13 lower dose ratio would be 4.82. This is an example, with no observed data.

## Six-mode disk reconstruction

[ZERNIKE](ZERNIKE.md) gives the three groups of interferometers, the phase convention, tolerances, bias and statistical bound. Independent from the quick disk test, use 17 billion scene photons and point calibrations at normalized radii 0, 0.7 and 1 with 2, 5 and 12 billion photons respectively. The reference angle is zero before rotation. For each input rotate through $2\pi l/12$ with equal incident means. Save headerless CSV with 48 rows. Each row has input label `scene`, `0`, `0.7` or `1`, rotation index 0 through 11, then the 12 integer counts. Use A ports 0 to 2, B ports 0 to 5, C ports 0 to 2, in that order. Read the result with

```sh
python3 -B submission/disk_readout.py run.csv
```

For a worksheet test only, create constructed near-mean counts in a new file using `python3 -B submission/disk_readout.py --example .tmp/test_disk.csv`. Read it with the same command, substituting that filename. The actual risk includes returning zero on a failed inverse guard. A pass alone cannot validate the underlying optical assumptions. No count deletion or rerun on unfavorable results.

## 1. Four-strip receiver

Use [EXPERIMENT.md](EXPERIMENT.md) §§1–3 for the slit scale, phase convention, simultaneous tolerances, input order and all 18 exposure lengths. Check strip profiles, tap transmissions, detector linearity, dark rate per incident photon, phase calibration, input flux and reference stability. With commanded offsets off, first test both single-stage and joint null counts, allowing the separate diagnostic budget in [PREDICTION.md](PREDICTION.md). If using the forecast, blind the profile sign. Fit the calibration on the local data only. Charge any fallback as a zero estimate.

```sh
python3 -B submission/readout.py local.csv --camera camera.csv --correlated reset.csv
```

All files are headerless. The mode files contain six rows, each starting with the literal input label in order `scene`, `+1`, `+0.7`, `0`, `-0.7`, `-1`, followed by eight nonnegative integer totals. Keep the ports in E+, E−, O order as in (E1). The optional matched-camera file has rows `scene`, `shutter`, each followed by the 512 counts from left to right. The two optional switches can be omitted. For an offline test on **rounded mean counts only**, run

```sh
python3 -B submission/reproduce.py --example .tmp/test_counts
python3 -B submission/readout.py .tmp/test_counts/local.csv --camera .tmp/test_counts/camera.csv --correlated .tmp/test_counts/reset.csv
```

Use a new output directory for each example. The calibrated estimate is (E2). For the linear estimates only, compare the reported ratios to D3 §3. Verify the gains and test the bias using the known profiles separately. Intervals are per comparison. One measured squared error cannot determine a minimax risk.

### With recovery veto and binary data

Use [RECOVERY](RECOVERY.md) for a clocked alternative. Retain the 10.65 billion live target. At the designated flux, cap **all illumination** including veto and switching at 10,916,250,000 for the 100 ns guard, or 11,182,500,000 for 500 ns. The reset comparison uses 100 ns only. Include the raw-hit abort and zero return specified in D8 §1. Use the source controller privately. Choose `local` or `reset` and a D3 profile `plus` or `minus`, or `unknown` for a fixed scene. Generate a new table and reduce the corresponding raw file as follows.

```sh
python3 -B submission/recovery.py plan local plus 100 > .tmp/private.csv
python3 -B submission/recovery.py reduce local plus 100 raw.csv > .tmp/local_digital.csv
python3 -B submission/readout.py .tmp/local_digital.csv --guard 100
```

The first two commands belong on the acquisition side. Plan rows are sequential fixed-command stretches, with source and phase labels as in D8 §6. Credit 2 units if empty, 1 if hit on each unfinished port of an eligible tick. End on the first tick when all have reached the last column. Veto on **every** trigger until the requisite count of complete empty ticks. Start each new stretch recovered.

For the raw log, use headerless rows of three integers. Give stretch number starting at 1, tick number in that stretch starting at 0, and nonzero decimal bit mask for **each** occupied tick, including all vetoed ones. Bit 0 is the first listed port of that setting. Omit empty ticks. End every stretch with a zero mask at its exclusive stopping tick. Use the controller to enforce caps in real time. On a cap failure report the prescribed zero and the failure, without using incomplete data. Keep the settings, elapsed overhead, raw durations and profile labels hidden from inference. Only the resulting six-row file goes to the readout command. Keep the guard flag on the readout for the D8 ball projection and the full price. The camera and correlated options still work with the corresponding D8 ledger and the D3 camera. These ratios are registered count statistics.

### With smooth drift

For the time-dependent Poisson model of [DRIFT](DRIFT.md), keep the main 10.65 billion ledger. Use [controls/drift.csv](controls/drift.csv) for the order of all settings and inputs in each live sweep. Repeat it 1000 times at $10^7$ incident photons per second. Start and stop ticks are in nanoseconds and the end of a window is excluded. Check that the command source settles before live counting. The shortest window is about 455 microseconds. Pool into the usual six rows for the calibrated estimator. This guarantees D1 risk under D7 assumptions. D3 forecasts still require their specified effective means. Rebuild a copy of the timing table with `python3 -B submission/drift.py --table .tmp/new_sweep.csv`.

### Optional transfer test on a separate ledger

For an internal error law that cannot be trusted, see [QUALIFICATION](QUALIFICATION.md) and [controls/wide.csv](controls/wide.csv). Use 12 billion near and 2 billion wide incident photons to test the stationary transfer function, then a **new** 15.975 billion for estimation, with the altered cutoff. This requires accurate calibration-point commands across the entire wide field. Use the five reference labels above for near data, the 73 signed integer labels in the first column of the wide table for wide data and all six labels for the new estimation run. Each row has a label and eight counts. Keep both qualification records independent of estimation.

```sh
python3 -B submission/qualify.py verify near.csv wide.csv
python3 -B submission/qualify.py estimate fresh.csv
```

Report a failed qualification. Under the D6 model a fixed unsafe device has probability below 0.003 of passing this single test. This separate design costs 29.975 billion incident photons including qualification.

## 2. Blind pair ordering

Select the **short** trial in [PAIR_TEST.md](PAIR_TEST.md) §3 or the **robust** trial in [ROBUST_PAIR.md](ROBUST_PAIR.md) before starting. Only the latter uses [controls/tilt.csv](controls/tilt.csv) and [controls/object.csv](controls/object.csv). To rebuild those tables use `python3 -B submission/tilt_table.py --table .tmp/new_tables`. The tilt table has 65 rows and its final exclusive endpoint is exactly $2^{64}$. Read it with integers that can represent that endpoint. For each pair draw a fresh random integer from 0 through $2^{64}-1$ and use the first row whose last field exceeds it. Independently draw the two object indices uniformly from 0 through 7. The cosine column must be divided by $10^{12}$. In the short trial use a fresh exact standard Gaussian and continuous arcsine draws or D4's specified quadrature. No ramp labels or command-dependent timing may reach the analyzer.

On a separate trusted source controller create a private fair order list. In these examples replace `robust` everywhere by `short` for the shorter schedule.

```sh
python3 -B submission/pair_readout.py draw robust private.csv
```

Each row is a round number and the position of the broad object, 1 or 2. Use both objects each round, in independent Poisson batches of mean 100,000 incident pairs each. Use a fresh tilt per pair and independent draws in the two arms of the indicated object. Interleave the two batches privately if useful to preserve common response. Only the two pooled totals with public labels 1 and 2 are reported to the decision recorder. Do not retune on the identity of the inputs.

On the analyzer the following illustrates two rounds with arbitrary example integers. Use the actual counts once, in order. Archive **each** response with a witness or independent timestamp before permitting the next round. The file alone is editable and does not certify that procedure. No previous answers are overwritten by this command.

```sh
python3 -B submission/pair_readout.py observe robust decisions.csv 1 245 271
python3 -B submission/pair_readout.py observe robust decisions.csv 2 260 260
```

Append all rounds before transferring the key to the scorer. The decision CSV has five integer fields per line, giving the round, first coincidence count, second coincidence count, independent tie bit, and committed answer. The scorer checks consistency, reports the one-sided bound for the actual score and prints both sample means and sample variances. Also retain the record itself, the acquisition times and the measured operating conditions.

```sh
python3 -B submission/pair_readout.py score robust decisions.csv private.csv
```

The scripts enforce record format, not the optical contract, privacy or absence of bias in source preparation. No early stopping, omitted rounds, multiple-design selection or retrospective changes to the decision rule enter the power calculation. A failed operating-condition check voids the comparison under that model. Report such failures separately.

## 3. Separate order-two reconstruction run

Follow [PAIR_TEST.md](PAIR_TEST.md) §2. This worksheet uses the **fixed** incident ledger of 22 million scene and 17.3 million reference pairs, with common Gaussian tilt of rms one and the full-pair readout specified there. Pass the numbers of full detections in the two runs. Retain the first 14 million full scene and 11 million full reference pairs, with zeros for the remaining arguments if either run undershoots. For the scene, sum $(s_1+s_2)/2$ in each successive half of 7 million retained pairs. Also give the two split counts among the retained pairs, scene first, reference second. With those six integer inputs the command computes (H7) or the prescribed fallback. The following numbers are a worksheet example only.

```sh
python3 -B submission/pair_readout.py estimate 14100000 11080000 0 0 28000 22000
```

This run uses sign-resolving analyzers, no accepted spurious pairs and higher efficiency than the ordering test. Passing one trial does not qualify a lab for the other. All model parameters, including stable mean rates across commanded inputs, require independent validation.
