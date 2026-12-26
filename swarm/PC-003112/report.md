# PC-003112 revision report

## Result and scope

The revised submission retains the explicit qubit–ququart example of the [original issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/7568). Its state and partial transpose both have eigenvalues 1/160, 1/8 and 39/160 of multiplicities 3, 2 and 3. The product-positive witness has expectation 1 − 57√2/80. The computer-assisted argument gives an Alice-to-Bob local hidden state model after each pair of single-copy filters with nonzero joint success probability, determined before the settings. This gives shared randomness and independent response functions for every finite collection of local POVMs. It does not decide the behavior of the suggested Tendick–Kampermann–Bruß state or activation with several copies.

**Request 1.** The linked [source commit](https://github.com/Schuture/physics-commons-solutions/commit/4f01e01981aaa10d10b6ce4ea6e5da1ef39a4465) supplied 864 vertices. The schedule and the 51 supplied archives are unchanged. A fit to each missing target yielded 180 additional vertices in slices 02, 05, 13, 14, 21, 26, 28, 45, 53 and 54. The cover now has 61 closed intervals meeting exactly from 0 to 1. An independent rebuild matched all 62 SHA-256 entries including the schedule.

The proof checks the biased measurement simulation using 2,174 boxes in two variables, then checks the mesh geometry, positive matrices and residual norms by integer inequalities. Over the 1,044 vertices, the moment and matrix slacks respectively exceed 5.9068 × 10⁻⁶ and 2.4997 × 10⁻⁷. Section 6 of `solution.md` distinguishes those bounds from the original padded floating-point diagnostics. The optimizer is used only to find witnesses. This is a computer-assisted mathematical argument and requires reading the analytic implications in Sections 1–6.

**Request 2.** The issue identifies a Gemini Helium team for discovery and Claude for editing. I found no original discovery session export in the supplied materials, the linked project or the issue. The redacted log under `trace/` records the revision, including an explicitly guided derivation from the known state, the search trials and the verification outputs. The historical export from the original team is still needed for grade A provenance under the [contribution guide](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/CONTRIBUTING.md).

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

The final command compares bytes with the published manifest. A different numerical library can change a fitted witness, in which case the mathematical checks on the new files are decisive. The supplied format checker checks only the presence and structure of the requested documents.

## Sources and tools

The starting materials were the problem statement, submission, review, original code and data, and the public issue and commit linked above. The mathematical references consulted were

- [Tendick, Kampermann and Bruß](https://arxiv.org/abs/1904.07899) for the single-copy question and candidate.
- [Hirsch et al., proof of Theorem 1](https://arxiv.org/abs/1606.02215) and [Bowles et al., Lemma 1](https://arxiv.org/abs/1510.06721) for filtering an LHS model.
- [Hirsch et al., Protocol 2](https://arxiv.org/abs/1307.4404) for the projective-to-POVM construction.
- [Hirsch et al., Lemma 2](https://arxiv.org/abs/1609.06114) and [Oszmaniec et al.](https://arxiv.org/abs/1609.06139) for simulation of noisy qubit measurements.
- [Gurvits and Barnum, Theorem 1](https://arxiv.org/abs/quant-ph/0204159) for the bipartite Frobenius ball.

Codex used Python, NumPy, SciPy, SymPy and mpmath for the checks, Clarabel for a preliminary fitting experiment, Git and SHA-256 for delivery and integrity checks, and GitHub and web search for the public record and primary references. The mathematical verifier needs no network connection, search solver or unpublished data.
