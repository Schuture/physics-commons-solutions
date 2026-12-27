# PC-013944 revision report

## Main result

Across the 528 eligible points on the original parameter grids (using the separate damped Hartree scan for $n=20$), the largest full-Bloch dynamical acoustic-phonon pairing eigenvalue with normal-state $Z(\omega_n)$ at $T=0.1$ K and constant coupling $g_0=0.474$ eV nm$^2$ is **$\mu_Z=1.792$ at $n=9$** ($D_0=1.0$ V/nm, $n_e=1.75\times 10^{12}$ cm$^{-2}$, $m=+1$) with a cap of 180 positive frequencies (**1.577** without the cap at frequency target $5.5\,\Omega_0$; 1.289 at $4g_0/n$). At this point the linearized gap equation crosses unity near **1.82 K** on the original spatial mesh (bracketed in $1.8242\text{--}1.8282$ K at target $5.5\,\Omega_0$; 1.773 K at target $11\,\Omega_0$) and **1.515 K** on the jointly refined spatial mesh. The previously omitted $n=5$ and $n=7$ static selections give 0.591 and 0.838 at $g_0$ (0.495 and 0.597 at $4g_0/n$) and remain below unity from 0.05 to 2 K; $n=8$ gives 1.217 with a unit crossing near 0.707 K (0.690 K refined).

Polar connectivity checks show that the occupied conduction-band region at $n=9$ (and $n=8$) has **three holes** on both tested meshes ($361\times 216$ and $721\times 432$). Requiring one occupied region without holes (with positive separations from the valence and second conduction bands) yields a highest sampled value of **$\mu_Z=0.949$ at $n=6$** ($D_0=1.0$ V/nm, $n_e=0.70\times 10^{12}$ cm$^{-2}$; **0.871** uncapped at target $5.5\,\Omega_0$) on those grids, whereas the simpler one-crossing-per-ray radial filter misses this non-star-shaped pocket and gives 0.563 at $(6, 0.8, 0.85)$ (0.546 uncapped).

Extending the $D_0=1.0$ V/nm density cuts beyond the former $2.10\times 10^{12}$ cm$^{-2}$ boundary raises $\mu_Z(0.1\,\text{K}, g_0, \text{cap }180)$ for $n=12, 16, 20$ from 0.666, 0.458, 0.441 (0.437 at cap 220) to 1.056 on the 260-point radial mesh and 1.066 on the 280-point wide mesh ($n_e=2.25$; 0.966 uncapped on the 260-point mesh), 0.829/0.833 on those two meshes ($n_e=2.60$), and 0.625 ($n_e=2.75$; 0.618 at cap 220), and up to 1.410 ($n_e=2.30$), 0.833 ($n_e=2.60$; with a mesh-sensitive local spike of 1.775 at $n_e=2.63$ that drops to 0.701 under a half-step angular shift and 0.725 refined), and 0.634 ($n_e=2.85$) through $3.10\times 10^{12}$ cm$^{-2}$. Direct calculation at the lower-field $n=12$ control $(12, 0.8, 1.30)$ gives $\lambda_0=0.240$ and $\mu_Z(0.1\,\text{K})=0.361$ (0.353 uncapped). At fixed $(D_0, n_e)=(1.0, 0.85)$ for $n=20,26,32,40$, static $\lambda_0$ stays at 0.140–0.141 with constant $g_0$ ($\mu_Z=0.377\text{--}0.455$) and drops from 0.028 to 0.014 under imposed $4g_0/n$. No large-$n$ trend of the optimized transition temperature follows from these finite, mesh-dependent comparisons.

## Synchronization and cleanup

The issue title, Result field, and open-problem scope, together with `README.md`, `result.json`, and the opening summary of `solution.md`, are now mutually consistent and free of the withdrawn $n=12$ enhancement and the unsupported coupling-scaling title claim. Unused leftover artifacts (`density_20_partial.json` and a stale round-1 log `progress.md`) were removed.

## Reproduction

Run the commands in Section 7 of `solution.md` from this directory:

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 verify.py
python3 test_reduction.py --live
python3 review_points.py --point 9 1.0 1.75
```

All saved records pass `verify.py` (standard library only, auditing all 8 printed tables in `solution.md` and summary files), `test_reduction.py` confirms agreement within $4.0\times 10^{-15}$ across 159 direct-versus-reduced comparisons alongside Hamiltonian symmetry and unprojected dense checks, and clean-room regenerations reproduce the archived eigenvalues and temperature brackets.

## Sources and tools

- Physics Commons problem PC-013944, submitted issue, code, numerical archives, and review threads.
- [Chou, Zhu, Sau and Das Sarma, Superconductivity from phonon-mediated retardation in a single-flavor metal](https://arxiv.org/pdf/2512.23790) (Phys. Rev. Lett. 137, 026001, 2026) for the acoustic-phonon pairing model, curvature estimates, and circular benchmark.
- [Ghazaryan, Holder, Berg and Serbyn, Multilayer graphenes as a platform for interaction-driven physics and topological superconductivity](https://arxiv.org/pdf/2211.02492) (Phys. Rev. B 107, 104502, 2023) for SWMc hopping parameters.
- [Hua et al., Multi-Knob Switchable Chiral Superconductivity Quartet in Rhombohedral Graphene](https://arxiv.org/abs/2607.06520) for the $n=6$ experimental result in the platform record.
- Python 3, NumPy, SciPy, and Matplotlib (single-threaded execution).

## Open question

The model imposes single-flavor polarization without establishing thermodynamic stability of the spin- and valley-polarized single-pocket quarter metal. Fixed-temperature eigenvalue rankings on finite meshes do not determine the optimized $T_c$ over $(D_0, n_e)$, its trend for $n>6$, or its $n\to\infty$ limit. The microscopic layer scaling of $g(n)$, vertex corrections, Hartree–Fock and competing orders, dynamical Coulomb interactions, and experiments for $n>6$ remain open.
