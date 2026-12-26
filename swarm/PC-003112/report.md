# PC-003112 revision report

## Result and scope

The revised submission retains the explicit qubit–ququart example of the [original issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/7568). Its state and partial transpose both have eigenvalues 1/160, 1/8 and 39/160 of multiplicities 3, 2 and 3. The product-positive witness has expectation 1 − 57√2/80. The computer-assisted argument gives an Alice-to-Bob local hidden state model after each pair of single-copy filters with nonzero joint success probability, determined before the settings. This gives shared randomness and independent response functions for every finite collection of local POVMs. It does not decide the behavior of the suggested Tendick–Kampermann–Bruß state or activation with several copies.

**Request 1.** The linked [source commit](https://github.com/Schuture/physics-commons-solutions/commit/4f01e01981aaa10d10b6ce4ea6e5da1ef39a4465) supplied 864 vertices. The schedule and the 51 supplied archives are unchanged. A fit to each missing target yielded 180 additional vertices in slices 02, 05, 13, 14, 21, 26, 28, 45, 53 and 54. The cover now has 61 closed intervals meeting exactly from 0 to 1. An independent rebuild matched all 62 SHA-256 entries including the schedule.

The proof checks the biased measurement simulation using 2,174 boxes in two variables, then checks the mesh geometry, positive matrices and residual norms by integer inequalities. Over the 1,044 vertices, the moment and matrix slacks respectively exceed 5.9068 × 10⁻⁶ and 2.4997 × 10⁻⁷. Section 6 of `solution.md` distinguishes those bounds from the original padded floating-point diagnostics. The optimizer is used only to find witnesses. This is a computer-assisted mathematical argument and requires reading the analytic implications in Sections 1–6.

**Request 2.** A [later issue comment](https://github.com/OpenRSI-Foundation/physics-commons/issues/7568#issuecomment-8101635031) links the original [Gemini Helium export](https://github.com/Schuture/physics-commons-solutions/tree/21a565fafb98ec6cd025f5b675d1e0a6c89adb4f/swarm/PC-003112/trace). The local `trace/original/` files contain 176 solver and 33 verifier tool events from 25 December. The extraction script verifies both public Git blob IDs and reproduces the selected, additionally redacted records. The [contribution guide](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/CONTRIBUTING.md) explains the purpose of the discovery trajectory. The revision log is separate.

The public follow-up commit has 55 archives. Its schedule, all 51 original inputs, four new archives and the reconstruction code matched the local copies. To check the repair use the full directory here or regenerate with `--fresh` as described below. The public follow-up alone still lacks slices 02, 05, 13, 14, 28 and 45. With the 11 Python files and 56 entries from its certificate directory identified by their public Git blob IDs, the rebuild reproduced all 62 hashes and its own verifier passed. See `revision/public-inputs.txt`, `revision/public-rebuild.txt` and `revision/public-verification.txt`.

## Delivery and checks

The incremental Git bundle in `revision/` supplies commit `82900dfd4889cb9a3c019b9f043abf6304309d59` directly on the original source commit. It is distributed here without pushing to the source repository. The accompanying text parts reassemble to the same bundle. After a fresh fetch I compared the extracted proof with the submitted folder, verified all 62 checksums and ran `verify_all.py` successfully. See `revision/import.txt` and `revision/verification.txt`. The standalone verifier also passed in an earlier clean copy. Seven regression tests passed, including deliberately missing and damaged inputs. The supplied format checker returned `format ok`.

The earlier four-height interval calculation was also checked for all ten scheduled biased cases at 28 decimal places (101,564 certified leaves). The original run was interrupted after nine successful cases. The tenth was run separately with the unchanged interval module. See `revision/legacy-intervals.txt`. The end-to-end revised checks used the independent two-height integer calculation.

## Reproduction

From the revised folder, use Python 3.10.19 and the versions in `requirements.txt`. Run

```bash
sha256sum -c certs/SHA256SUMS
python3 -u verify_all.py
python3 test_revision.py
```

For per-slice results, run `python3 rational_checks.py`. For the original four-height interval calculation as well, run `python3 -u verify_all.py --also-iv`. To reproduce the ten archives in a new directory on one core, run

```bash
python3 -u restore_slices.py --fresh rebuild
python3 -u rebuild/verify_all.py
(cd rebuild && sha256sum -c ../certs/SHA256SUMS)
```

The final command compares bytes with the manifest in this release. It assumes the command is run with the supplied `certs/SHA256SUMS` available. A different numerical library can change a fitted witness, in which case the mathematical checks on the new files are decisive. The supplied format checker checks only the presence and structure of the requested documents.

## Sources and tools

The starting materials were the problem statement, submission, review, original code and data, and the public issue and commit linked above. The mathematical references consulted were

- [Tendick, Kampermann and Bruß](https://arxiv.org/abs/1904.07899) for the single-copy question and candidate.
- [Hirsch et al., proof of Theorem 1](https://arxiv.org/abs/1606.02215) and [Bowles et al., Lemma 1](https://arxiv.org/abs/1510.06721) for filtering an LHS model.
- [Hirsch et al., Protocol 2](https://arxiv.org/abs/1307.4404) for the projective-to-POVM construction.
- [Hirsch et al., Lemma 2](https://arxiv.org/abs/1609.06114) and [Oszmaniec et al.](https://arxiv.org/abs/1609.06139) for simulation of noisy qubit measurements.
- [Gurvits and Barnum, Theorem 1](https://arxiv.org/abs/quant-ph/0204159) for the bipartite Frobenius ball.

Codex used Python, NumPy, SciPy, SymPy and mpmath for the checks, Clarabel for a preliminary fitting experiment, Git and SHA-256 for delivery and integrity checks, and GitHub and web search for the public record and primary references. The mathematical verifier needs no network connection, search solver or unpublished data.
