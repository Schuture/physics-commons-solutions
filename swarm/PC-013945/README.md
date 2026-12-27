# PC-013945 · Odd-parity pairing in thick rhombohedral graphene

**Partial result.** The calculation assumes one active spin and valley. It tests pairing channels in this metal without determining where that normal state is stable.

## Result

In the 50 mK static calculation with warped SWMc bands and acoustic phonons ($g_0=0.474$ eV nm$^2$), 401 points at $n=7$–$12,16,20$ pass the Hartree and contour cuts. The $C_3$ channel $m=+1$ leads at all 65 points with largest eigenvalue $\lambda_{\max}\ge1$ and all 117 with $\lambda_{\max}\ge0.5$. Using the stored band gauges (section 2.2), the $f$-wave-like channel $m=0$ leads at 69 points, with largest winning eigenvalue 0.2258. A large average Berry curvature alone does not select a leading $f$-wave instability in this sample.

For each tested $n=4$–$12,16,20$ we took **the point with the largest static eigenvalue**. At $T=5\times10^{-3}\Omega_0$, the frequency-dependent phonon calculation ranks $m=+1$ first at all 11 points both with and without normal-state renormalization $Z(\omega)$. Without $Z$, the search found **no $T_c$ down to $5\times10^{-4}\Omega_0$** at $n=11$ and $20$ (47.49 and 49.75 mK, respectively). With $Z$, **only $n=12$** has a leading eigenvalue above one at the comparison temperature (1.15, versus 0.41–0.83 at the other ten). This $n=12$ point has $D/\epsilon_0=0.8$ V/nm and $n_e=1.3\times10^{12}$ cm$^{-2}$.

A separate dynamical RPA Coulomb calculation at $n=12$, $D/\epsilon_0=0.8$ V/nm and $n_e=1.7\times10^{12}$ cm$^{-2}$ favors $m=0$ on the tested grids. It omits Coulomb self-energy and vertex corrections. The cutoff comparison uses **one Fermi-contour grid**, `n_wedge=24` (72 nodes). With damped Hartree, $T=0.10$ K and gate distance 30 nm, it gives $\lambda_0=0.503,0.840,1.114$ at 15, 25, 35 meV, respectively. Holding the cutoff at 25 meV gives about 0.71, 0.84, 0.96, 1.05, 1.17 for `n_wedge=16,24,32,48,80`. The magnitude and whether it exceeds one in the converged calculation remain unresolved. The $m=0$ mode is a candidate. Whether it yields a superconducting transition driven by thickness remains open.

![Only n=12 exceeds one with phonon Z at the comparison temperature. In the separate Coulomb test m=0 leads on five grids and moves from below one to above one as the grid is refined.](review.png)

*The dashed lines mark the linearized threshold. Panel a compares the same point with and without $Z$ at each sampled layer count. Panel b varies the numerical grid at one fixed physical point. The two $n=12$ points have different densities.*

## How to check

Read [solution.md](solution.md) for the model, point selection, tables and limits. [result.json](result.json) records the claim and [RESPONSE.md](RESPONSE.md) addresses the review. Run these commands from this folder.

```sh
python3 audit.py
```

The audit uses the Python standard library and the saved data. It selects the maxima from `exp1_hartree_map.json` by eigenvalue and joins to `exp2_dynamic_results.json` by layer count, field and density. The 11 labels are `static_max_n*`. The five `top_m0win_*` rows and the failed-Hartree diagnostic are separate. The audit also compares 66 recomputed fixed-temperature eigenvalues and checks 18 no-$Z$ temperatures per point at $n=11,20$. A missing temperature search is recorded as `null`. A zero in a search result means subcritical at its lower endpoint. A value at the upper endpoint means the channel was still at or above threshold there.

To rerun the numerical checks, use Python 3.10 with NumPy, SciPy, Matplotlib and ContourPy. The tested versions are pinned in `requirements.txt`.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 run_phonon_checks.py
python3 run_coulomb_grid.py
python3 run_screening_control.py
python3 run_pocket_check.py
python3 audit.py
python3 plot_review.py
```

The first two Python scripts regenerate `phonon_checks.json` and `coulomb_grid.json`. The latter includes all three Coulomb channels, the fixed-grid cutoff and gate tests, and a separate comparison using the Hartree setup of experiment 3. The next two scripts hold screening fixed during contour refinement and check the normal and pair contours at the two $n=12$ densities (sections 4.1 and 2.2). Run `python3 verify_searches.py` to repeat the 19 temperature searches in the main table. The plot command rebuilds `review.png`. Section 6 of the solution gives the full calculation sequence.
