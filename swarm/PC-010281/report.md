# PC-010281 revision report

## Main result

The result remains partial. The regenerated witnesses certify the six original boxes, ending at the exact point (0.9785611521837, 0.1474401923750). For a translation-invariant spin-1/2 state on any cubic lattice in the question and any nonzero displacement, the two-site marginal is Bell-local for all binary projective measurements if its one-site states are maximally mixed, its correlation matrix is symmetric or axially twisted XXZ, and its largest singular value is at most 0.9785611521837. The twisted-isotropic and separable XXZ special cases in Section 3 also remain in force. This is a sufficient condition for a single model over all directions.

## What was repaired

The submitted verifier originally stopped on the missing first gzip file. All six compressed files are included, totaling 292,451 bytes. Their meshes and sign decompositions are new, while their five rational parameters and the two resulting box coordinates are unchanged for every box. The original verifier ran on the new data to its success line. The revised verifier checks the exact six endpoint pairs, tests file identities, and rejects disabled assertions. It uses arbitrary-precision integer packing with a base greater than the total weight, so that no carry between entries is possible. The separate audit obtains the correlations by sign disagreement counts, tests ellipsoid inclusion by polar vertices, and bounds the XY integrals using rational series.

The tightest Riemann bound leaves about 0.000002263965 of slack on the P5 to P6 chord. The separate series method gives an integral margin near 0.000008148570. The Werner model is an external theorem. The supplied arithmetic checks the conversion to the starting coordinate 0.6828.

The text also fixes the sign of the third transformed Heisenberg correlation and makes the Fourier convention consistent with the pairing term. It restricts the XY example to the indicated symmetry-restored limits, corrects the exact coupling ratio, and separates the finite XXZ calculations from the infinite-chain proof. Numerical searches without archived inputs no longer support any statement in the submission.

## Materials and fresh download

The revised Materials field in `issue.md` and the reply in `RESPONSE.md` link to the included portable Git bundle, `PC-010281.bundle`. It contains commit `c2237026c7ce89b18bf66bbe5ed18bc985b17478`. Its SHA-256 is `5954be7399323926719cd1c57be927d7ec3e10a059b921a2de29573f345a8607`.

I tested a fresh HTTP download of the bundle over loopback, cloned it into an empty directory, checked the commit ID, ran Git's integrity check and compared every tracked file to the supplied materials. The manifest passed. Running `python3 verify_all.py` from that clone exited with status 0 and the output matched `verification.txt` byte for byte. I also ran the original verifier on the extracted certificates and three-qubit witness. It reached the same success line. The verifier transcript also matched with Python 3.10.12 and NumPy 1.21.5 on a clean copy. The download test used the portable artifact locally. The links in the revised posting refer to the included bundle. No public repository or platform issue was changed.

```sh
git clone PC-010281.bundle PC-010281
cd PC-010281
git rev-parse HEAD
```

## Reproduction

From the materials directory with Python 3.10 or later and NumPy installed, run the following commands. The verifier needs assertions enabled.

```sh
sha256sum -c SHA256SUMS
python3 verify_all.py
python3 audit.py
python3 examples.py
```

The expected final line of the main verifier is `ALL EXACT CHECKS PASSED!` with exit status zero. The audit requires only the standard library. To repeat the optional single-threaded search, run `python3 generate_certs.py rebuilt` with a C99 compiler available. It verifies each candidate before writing the final file. A separate rebuild produced six byte-identical gzip files with the toolchain listed below. The mathematical tests do not depend on reproducing a particular floating-point search trajectory.

## Sources and tools

- The supplied Physics Commons statement, issue and request 1, and [the original materials tree](https://github.com/Schuture/physics-commons-solutions/tree/f6cc89b175ffd1776dc4274c38e8a20ae57edb89/swarm/PC-010281) for the box parameters, C solver and original verifier.
- N. von Selzam and F. Marquardt, [arXiv:2407.04673](https://arxiv.org/abs/2407.04673), for the motivation and the XXZ examples.
- T. R. de Oliveira, A. Saguia and M. S. Sarandy, [arXiv:1208.5503](https://arxiv.org/abs/1208.5503), for the earlier CHSH argument and erratum.
- F. Hirsch et al., [arXiv:1609.06114](https://arxiv.org/abs/1609.06114), Eq. (2) for the projective Werner visibility.
- S. Designolle et al., [arXiv:2302.04721](https://arxiv.org/abs/2302.04721), full-correlator Lemma 1 and Algorithm 2.
- Python 3.10.19, NumPy 2.2.6, GCC 11.4.0 and Git 2.34.1. Initial mesh selection used SciPy 1.15.3. The generator records all rational ring parameters, so rerunning the generation or verification does not require SciPy.

## Remaining scope

No general proof or counterexample is supplied for arbitrary TI ground states. In particular, nonzero one-site Bloch vectors, general nonsymmetric correlations outside the certified region, and the remaining high-singular-value cases are unresolved by this method. The I3322 example has unequal one-site marginals. The finite-ring table cannot be used to infer an infinite-chain cutoff in the Hamiltonian parameter.
