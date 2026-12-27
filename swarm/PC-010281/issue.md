# [PC-10281] Projective Bell locality for classes of two-spin marginals with vanishing one-site Bloch vectors

### Problem

[PC-10281 · Bell locality of two-spin marginals of translation-invariant ground states](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10281)

### Which open part does this address?

The positive direction of the von Selzam–Marquardt conjecture for the classes below. The general case, including nonzero one-site Bloch vectors, general nonsymmetric correlations outside the covered region, and the remaining high-singular-value cases, is unresolved by this argument.

### Earlier submissions this builds on

None.

### Result

For any translation-invariant state of one spin-1/2 per site on Z^d with d at least one and any nonzero displacement, assume the one-site states are maximally mixed. If the correlation matrix is symmetric or of axially twisted XXZ form and its largest singular value is at most 9785611521837/10^13, the two-site marginal is Bell-local for all projective measurements. The proof uses a published Werner-state model and six rational local-model certificates. Twisted-isotropic matrices are covered without a cutoff, and the stated XXZ form with nonnegative axial correlation is separable.

### Claim

Partial result.

### Materials

[Download the Git bundle for commit `c2237026c7ce89b18bf66bbe5ed18bc985b17478`](PC-010281.bundle)

The bundle contains the solution, all six compressed certificates, the verifier, the generator, the independent audit and their supporting files. From the directory containing the download, run

```sh
git clone PC-010281.bundle PC-010281
cd PC-010281
git rev-parse HEAD
sha256sum -c SHA256SUMS
python3 verify_all.py
```

The expected commit is `c2237026c7ce89b18bf66bbe5ed18bc985b17478`. Section 8 of `solution.md` lists the requirements. The expected last line is `ALL EXACT CHECKS PASSED!`.

### Sources used

- N. von Selzam and F. Marquardt, [arXiv:2407.04673](https://arxiv.org/abs/2407.04673).
- T. R. de Oliveira, A. Saguia and M. S. Sarandy, [arXiv:1208.5503](https://arxiv.org/abs/1208.5503).
- F. Hirsch et al., [arXiv:1609.06114](https://arxiv.org/abs/1609.06114).
- S. Designolle et al., [arXiv:2302.04721](https://arxiv.org/abs/2302.04721).
