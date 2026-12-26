# PC-004192 revision report

## Result

The revised submission is partial. Write $Y=g_{\rm YM}^2>0$, $H=8\pi G$ and $x^2=HM^2/Y$. Section 4 gives an obstruction for a single valid, finite-truncation dual functional in a specified reduced coupled system with nonempty data. It requires $c_{\rm EFT}/Y$ independent of $x$ in gap units. A prescribed double-trace coefficient proportional to $H$ can change the total quadratic coefficient. The base proof omits the extra mixed crossing rule $X_0$.

* For $SO(32)$ in $D=10$ with both sets of heterotic ratios fixed through degree four, the integer combination in Section 4.1 has no explicit pole term. Its normalized IR side is $A+B x^2$ with $B<0$. The sign certificate checks all six channels for every allowed spin and continuous $m^2\ge1$ in gap units. It gives $0.41361044<A/(-B)<0.41361045$ and $x^2\le A/(-B)$. This is one conditional bound. The multipliers from a numerical search with SciPy/HiGHS and integer rounding are supplied directly. Rechecking the result needs no optimization.
* For the two crossing shifts in Section 4.2, the odd diagonal alone leaves the sign of $h_K$ undetermined. Under the stated assumptions on the leading matrix entries and absence of a new pole, a positive singlet test matrix cancels the $h_X$ contribution. The combined transform gives $c_G\ge0$. The trace identity has symbolic residual zero.

## Reproduction

Run from the folder containing the scripts using the versions in `requirements.txt`. The data generators write their results beside the source. The audit reads the certificate and the published table.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 fixed_ratio_certificate.py
python3 prove_nogo.py
python3 audit_fixed_ratio.py
python3 heterotic_and_sumrules.py
python3 crosschecks.py
python3 coupled_bootstrap_numerics.py
python3 verify_certificates.py
python3 verify_certificates.py --series
```

The first two scripts check the review points using SymPy. The Green–Bessel integral samples also use mpmath. The read-only audit independently checks all six polynomial signs and the quotient using rational arithmetic in the standard library. The following two scripts test string residues, color reductions and contour kernels. Direct string sums at 16,384 levels agree with the prescribed twenty normalized moments to a maximum absolute difference of $1.97\times10^{-7}$ or less. This finite check is independent of the proof by polynomial signs.

The final commands perform the floating-point scans, evaluate the stored candidates on another grid and check four negative Bessel weights by integrating a series in 70-digit arithmetic. Section 6 explains the corrected odd gluon weight, the graviton moments, the two pole normalizations and how to read the residuals. The numerical calculations use NumPy, SciPy, CVXPY and CLARABEL. The supplied format checker tests only the presence and format of the required files.

The scans include 16 searches for $c_G=-1$ with free EFT data eliminated. All reported infeasibility at iteration zero. The second grid shows negative residuals for the stored candidates. At $(6,5)$ the coupled $SO(32)$ scalar run with zero single trace gives an objective of $-3.6959$ and a second-grid minimum of $-2.64\times10^{-4}$. The coupled run with free single trace at $(6,4)$ failed in both coordinate systems. Its earlier objective has been withdrawn.

A separate run starting with the scripts and text alone reproduced all six generated JSON files byte for byte. The candidate archive contained 97 arrays for 12 vectors and their associated bases and row data. The maximum absolute difference over all arrays was zero. This is a reproducibility check. It does not change the interpretation of the solver statuses.

## Sources

The problem, original submission, earlier issue and two review requests supplied with PC-004192 set the scope of the revision.

* [Boisvert, Knop and Rastelli, Where is tree-level heterotic string theory?](https://arxiv.org/html/2606.09980v1) supplies the amplitude conventions, color decomposition and four-point contours used for comparison in Sections 2, 4 and 6.
* [Chiang, Huang and Weng, Cornering the Heterotic String](https://arxiv.org/abs/2610.12318) is the earlier four-dimensional result with extra higher-point input identified in the platform record.
* [Albert, Knop and Rastelli, Where is tree-level string theory?](https://arxiv.org/abs/2406.12959) gives the planar open-string context for the decoupled example.

## Remaining questions

The physical ten-dimensional spinning crossing matrices, the pole content of the physical $X_0$ rule, and the existence of a primal family with arbitrarily large ratios remain open here. The naive fixed-polarization singlet fails the ten-dimensional heterotic check. Finite grids have negative residuals, so the numerical objectives are diagnostics. The independent conditional order-four inequality requires additional EFT input.
