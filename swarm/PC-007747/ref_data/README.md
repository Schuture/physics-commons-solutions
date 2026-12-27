# Reference inputs

The verification in `run_all.sh` uses these local files and requires no downloads.

- [GHLP differential equations](https://arxiv.org/src/1807.09812v1/anc/Atilde_W.txt) are stored as `Atilde_W.txt`. Script `08` compares the reduced logarithmic derivative directly with its rows and columns 59–61. It also checks the block in `ghlp_pentabox_top.json`.
- [GHLP canonical master definitions](https://arxiv.org/src/1807.09812v1/anc/pentabox_basis2.txt) supply the coefficients in `ghlp_pentabox_top.json` and `ghlp_subsectors_top.json`. The suffix after `G_` contains the eleven indices in order, with `m1` denoting minus one. A row keeps the terms with positive indices on every required cut line. The square root of the Gram discriminant is called `SQ`. Coefficients include the displayed powers of `eps` and omit the common exponential factor.
- [Bourjaily's four-dimensional ancillary file](https://arxiv.org/src/2610.10672v1/anc/two_loop_masters.m) is stored as `two_loop_masters.m`. Script `07` reads the compressed numerator data and counts entries by topology and external leg multiplicities.

## Optional comparison with the unabridged master definitions

For a separate provenance check, save the linked GHLP canonical master definitions as `pentabox_basis2.txt` in this directory and run

```bash
python3 verify_sources.py pentabox_basis2.txt
```

This script verifies the three v1 file digests, reads the 61 master definitions and checks both the set of terms surviving the indicated cuts and their coefficients. In each rational equality it clears denominators and reduces modulo $S^2-\Delta_5$. It checks six terms from 59–61 and ten terms from the three other blocks. The external file is only needed to repeat this optional comparison.
