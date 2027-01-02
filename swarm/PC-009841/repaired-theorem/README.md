# Repaired and hardened main theorem (revision of 2027-01-01)

* `paper/main.pdf` (80 pages) and `paper/sm.pdf` (Supplemental Material, 138 pages): the manuscript "Polynomial-time classical simulation of lossless Gaussian boson sampling with threshold detectors" by the submitter and Qingyun Qian. Theorem 1 (`thm:main`) in Sec. II is the result of this submission; Sec. II.B gives the input model.
* `2026-12-31-repair/repair/`: the repaired proof (`proofs.tex`/`proofs.pdf`, `patches/`), the computer-assisted checks in `code/` (exact sign tables C5 and F1, identity checks, the interval certificate `certify.cpp` of the global spin inequality W8) and three finite lemmas checked in Lean 4 in `lean/`.
* `2027-01-01-hardening/`: replacement text and code for the seven most delicate parts of the proof (`wN/study/writeup.pdf`, `wN/study/code/`). `w3/study/code/` is an independent Arb/MPFR re-certification of W8; `w7/study/code/` is a small-scale implementation of both branches with exact reference distributions; `integration/` holds verification scripts and the numerical demonstration package.

`$LEAN_ENV` stands for a local Lean 4 + Mathlib installation and `$PYTHON_ENV` for a local Python environment.
