# PC-011033 revision report

## Main result

The result remains partial and concerns a molecule with two nuclei and one electron. Theorem 4(3) in `solution.md` now uses a common finite angular cutoff for each radial test vector. The cutoff varies across the domain and leaves every output channel available. Section 6.1 proves Hilbert space density and inclusion in the radial Hamiltonian domain by reconstructing an $H^2$ wavefunction in the specified angular momentum sector. It also explains the failure of the original $1/\ell$ example. The first-order continuum estimate on finite input energy bands extends down to zero. The radial test domain uses positive compact energy intervals.

The proof distinguishes the fixed spherical harmonic and prolate standing-wave frames. Section 3 accounts for the midpoint translation and verifies the needed smoothness of finite prolate columns. Section 4 gives the Wigner reduction. Section 5 uses a fixed reference resolvent to justify differentiating the continuum reconstruction. Section 6 specifies the full transported domain and how to evaluate the grouped second derivatives. The weak formulation uses a separate form core.

## Reproduction

From the directory containing the submitted scripts run

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 verify_algebra.py
python3 verify_h2plus_born_huang.py
```

The algebra script checks the $J=m=0$ angular forms by exact Legendre polynomial integration. At $L=4,8$ these are $73/12$ and $3001/280$. It also checks the Coriolis matrix against the exact Clebsch–Gordan basis for $J,l_q=0,1,2,3$, the coordinate and chart identities, and two finite-difference identities. The numerical script regenerates `h2plus_data.json`. An isolated run with the saved JSON removed reproduced the revised data file byte for byte. All 343 numerical values agree with the posted data after excluding elapsed time, which is now printed separately. The four electronic tables agree with the JSON at the displayed precision. A separate check of the final phase diagnostic gave a leading correction of $6.810\times 10^{-3}$ at $\xi_{\max}=50$. For example the direct radial norm squared is $0.1030497674$, the truncated sum is $0.10208301$, and including the Rydberg extrapolation gives $0.10293961$. The finite checks illustrate the formulas. The domain result rests on the estimates in the text.

The format command from the parent of the submitted folder is `python3 check.py submission`. It returned `valid: true` and `format ok`. It checks only file format.

## Sources and tools

The problem statement, posted issue, numbered review and original files supplied the scope, notation and numerical baseline.

- [T. Jecko, §5, equations (5.2)–(5.3)](https://arxiv.org/abs/1303.5833) for the direct-integral superposition.
- [E. Skibsted, §1.1 and §10](https://arxiv.org/abs/2111.13077) for fixed-nuclei context, wave matrices and Parseval identities.
- [E. Skibsted, Condition 1.1 and Theorem 1.2](https://arxiv.org/abs/1106.4654) for weighted resolvent control at low energies.
- [E. Skibsted and X. P. Wang, publisher's overview](https://link.springer.com/book/10.1007/978-981-97-2624-0) for the prior two-cluster threshold problem.
- NIST Digital Library of Mathematical Functions [§13.14](https://dlmf.nist.gov/13.14), [§13.19](https://dlmf.nist.gov/13.19), [§33.2](https://dlmf.nist.gov/33.2), [§33.10](https://dlmf.nist.gov/33.10) and [§33.11](https://dlmf.nist.gov/33.11) for Whittaker and Coulomb conventions and asymptotics.

Calculations used Python 3.10.19, SymPy 1.14.0, NumPy 2.2.6, SciPy 1.15.3 and mpmath 1.3.0. Markdown structure and math syntax were checked with markdown-it-py and KaTeX 0.16.22.

## Limits

The corrected space is dense in the amplitude Hilbert space. No graph or form core claim is made for it. Global high-energy control, simultaneous Rydberg and continuum threshold estimates, separate full-space bounds for all second-order products, coupling asymptotics at the ends of the radial interval, and the general molecular case remain outside this result.
