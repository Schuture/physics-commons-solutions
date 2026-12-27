# Replaying the proof terms

**Computer-assisted (certified).** The inputs are the Lean declarations in [targets](targets) with their auxiliary definitions, including the full dependency chain of `Cubic.beta_exists`. The mathematical translation into A1–A7 is [a separate hand argument](README.md). Neither the cooling proof nor the explicit spin estimates in this submission are Lean proofs.

## Main check

From the experiment directory run the following on x86-64 Linux with Bash, curl, sha256sum, sed, awk, tar, zstd and xz. Use a clean directory with at least 10 GB temporary disk available for one toolchain, and allow tens of minutes for each replay. Internet access is needed for the named public inputs.

```sh
bash submission/cert/replay.sh native
cmp submission/cert/output/raw.txt .tmp/b1-replay/check-4.37.0-rc1/raw.txt
```

[replay.sh](replay.sh) downloads the Linux release corresponding to the upstream [Lean toolchain](https://github.com/TheoryLandscape/three-dimensional-ising-model-lean/blob/f339630163792719524599b8a05268244be3bf3a/lean-toolchain), the [NERV-WMY proof reader and rebuilder](https://github.com/NERV-WMY/ising-cubic-critical-lean/tree/74685f88775d08567d51a38a58a4c99a93553831/proof) and the [beta-v1 data](https://github.com/NERV-WMY/ising-cubic-critical-lean/releases/tag/beta-v1). [SHA256SUMS](SHA256SUMS) pins these inputs, including both compressed and decompressed proofs. For offline use the script accepts previously downloaded inputs with these file names in `.tmp/b1-replay/`. The derivation archive is a source reference. The data actually parsed are the exported terms in `power.ndjson`. The expanded file and the toolchain tarball can be removed from the temporary directory once that replay ends.

[Direct.lean](Direct.lean) runs a new verification using the project's parser, declaration conversion and one proof substitution from [Rebuild.lean](https://github.com/NERV-WMY/ising-cubic-critical-lean/blob/74685f88775d08567d51a38a58a4c99a93553831/proof/Rebuild.lean). As in the project, use `scalar_window_factored` for `UniqueCFT.Entropy.Planar.Correction.scalar_window` after equality of their types and universe parameters. The factored proof itself is checked, and so is the use at the original name. This checks a different proof of that one theorem. The discarded, very long proof term is not verified here.

The procedure is as follows.

* Take the complete dependency closure, including dependencies in proof terms. Fail on duplicates, missing declarations, unsafe or partial constants, and axioms outside the three named below.
* Start an empty Lean kernel environment with zero imports. Keep the original names including Lean core and Mathlib names. Reconstruct inductive declarations, allowing the kernel to generate the constructors and eliminators. Use the built-in quotient declaration. Submit each declaration via [Kernel.Environment.addDeclCore](https://github.com/leanprover/lean4/blob/v4.37.0-rc1/src/Lean/Environment.lean#L335-L349), the [checking entry point](https://github.com/leanprover/lean4/blob/v4.37.0-rc1/src/kernel/environment.cpp#L291-L305). In particular imported Lean or Mathlib theorems do not enter this environment by reference to precompiled libraries.
* Look up every selected name in the resulting environment and compare types and available values to the inputs after factoring. Check theorem status and write the expressions of the 201 listed names. The three axioms are printed with their types, and are also included in the independent library comparison below.

[Native output](output/native.log) gives 206,496 parsed declarations, 203,795 selected, 200,255 kernel submissions, zero recursor type differences, and all 17 target theorems accepted. The difference between declarations and submissions includes automatically generated constants. The only axioms are `propext`, `Classical.choice` and `Quot.sound`. [Extract.lean](Extract.lean) produced the [expression listing](output/raw.txt), a [reading aid](output/readable.txt), [definition dependencies](output/deps.txt) and [the nonstandard inductives and their constructors](output/inductives.txt). The reading aid suppresses implicit arguments. Consult the full expressions for such things as the particular real operations. The numbered guide in [README.md](README.md) refers to both dumps.

## Meaning of standard constants

After the main check, run the following in the same directory, with Git also available.

```sh
bash submission/cert/compare.sh
```

[compare.sh](compare.sh) uses the native Mathlib at revision [31ce06ea](https://github.com/leanprover-community/mathlib4/tree/31ce06eaadf4a200c0e1407c5f10953cf606b8f8), taken from the upstream [lake-manifest.json](https://github.com/TheoryLandscape/three-dimensional-ising-model-lean/blob/f339630163792719524599b8a05268244be3bf3a/lake-manifest.json). It needs access to the Lean package dependencies and Mathlib cache. [Compare.lean](Compare.lean) follows the interface recursively through types and through values of definitions, including implicit arguments and typeclass instances. It follows theorem types only. The definitions of `Cubic.spontaneous` and `Cubic.onset` can be left abstract here since items 10–11 and 15 specify them on the entire domain used. Their definitions and the proofs using them are checked in the main pass. This comparison ignores expression metadata and the nondependency flag on a let binding. It also compares recursor information and the axioms. The result was [3,904 matches, 201 Ising-specific names, zero differences, zero other names](output/compare.log), with the lists in [standard.txt](output/standard.txt) and [interface.txt](output/interface.txt). All 201 names are in the numbered expression dump. This comparison is a check of the dictionary only. The proof verification does not load that installation of Mathlib.

## Additional checks

Run these separately from the native installation if temporary space is limited.

```sh
bash submission/cert/replay.sh port
cmp submission/cert/output/raw.txt .tmp/b1-replay/check-4.33.1/raw.txt
bash submission/cert/fresh.sh
```

* [Second replay](output/port.log). Linux Lean 4.33.1 as used in the NERV-WMY verification. The same unprefixed kernel calculation succeeded with identical counts including zero recursor differences. The two expression files, dependency list and constructor list compared equal byte for byte. The last working directory in the two replay logs is abbreviated.
* [Additional verification](fresh.sh). Use the original prefixed reconstruction for `Cubic.beta_exists` with the initial library restricted to Init. In this version most constants are renamed under `CLMX437`. As in the authors' checker, 28 recursors with different expressions were synthesized afresh by the kernel. The exported recursors are never submitted to it. The unprefixed checks above do not require any such allowance. [Rebuild log](output/core.log), [theorem and axiom inspection](View.lean), [printed output](output/view.log), [fresh replay of the resulting module](output/fresh.log). The latter used the stock `leanchecker --fresh -v B1Proof`. The shell file assembles the commands used for this additional check. Elapsed times in the log are machine dependent.

The main scripts were run on this node. The additional prefixed run used its own working directory. The trust assumptions are those of a Lean kernel check, the listed standard axioms, correct operation of the computer and tools, and the human identification of the theorem statements. In particular the logs are provided for inspection, and the scripts regenerate the verification from the original public data. No solver, accuracy estimate, fit or decimal approximation is part of the proof-term check.


**Exploratory lookup only.** A preliminary [text indexer](find.py) helped locate theorem names. It covers selected record layouts and is independent of the checker. Here are [some lookups](output/lookups.txt) with the type-expression indices from the data.

~~~sh
xz -dc .tmp/b1-replay/power.ndjson.xz | python3 submission/cert/find.py | \
    grep -E '^(CubicInput\.(direct|mesh)|Cubic.beta_exists|UniqueCFT.FixedOn\.dimension) '
~~~

