# PC-010110 · Free fall and the information in equal-time vacuum entanglement

**Verdict:** Partial result (`"verdict": "partial"` in [result.json](result.json)).

This folder contains the analysis, proofs, scripts, and numerical data for **PC-010110** (*Free fall in the metric reconstructed from bulk entanglement*).

## Summary of results

1. **Massive scalar leading rates and Dirac factorization on fixed static slices ([solution.md](solution.md) §2).**
   For a minimally coupled constant-mass real scalar on a smooth static spacetime $ds^2 = -N^2 dt^2 + h_{ij} dx^i dx^j$ (connected, complete spatial manifold without boundary of bounded geometry, $0 < N_{\min} \le N \le N_{\max}$, bounded $\Delta_h\sqrt{N}/\sqrt{N}$), for each fixed distinct pair $x \ne y$ the leading large-mass rates $-\log\langle\phi(x)\phi(y)\rangle/m$ and $-\log|\langle\pi(x)\pi(y)\rangle|/m$ converge to $d_h(x,y)$ as $m \to \infty$, leaving $N$ undetermined by these leading rates. Finite-mass correlators can still depend on $N$ ([solution.md](solution.md) §2.2; [numerics.md](numerics.md) Table 1D). For Dirac fields ([solution.md](solution.md) §2.3), only the Hamiltonian factorization $H_D = \sqrt{N}(D_h + mB)\sqrt{N}$, resolvent identity, and numerical comparisons are retained; no curved spinor decay-rate theorem, entropy limit, or modular-operator limit is claimed.

2. **Möbius-invariant vacua and a fixed-clock ring probe test ([solution.md](solution.md) §3, [certificate.md](certificate.md)).**
   For CFTs on $\mathbb{R}\times S^d$ with an $\mathrm{SO_0}(2,d+1)$-invariant vacuum—and for exact finite positive-bond free-fermion rings of even size $L \ge 4$ with twist $s = (-1)^{L/2-1}$—the Hamiltonians $H_\beta$ with weight $N_\beta(\theta) = \cosh(2\beta) - \sinh(2\beta)\cos\theta$ share the exact same equal-time vacuum state (and, in a common factorizing regulator preserving the identity, all equal-time reduced density matrices and modular Hamiltonians on their support) at fixed subsystem labels, leaving the time generator undetermined.

   On the free-fermion ring, reconstructing a spatial cycle from each site's two largest mutual-information partners (weights $\propto I^{-1/2}$, shortest paths, circumference $2\pi$) and joining snapshots at fixed sites with zero shift and unit lapse in the same Hamiltonian clock yields $g_{\mathrm{ring}} = -dt^2 + d\theta^2$. A localized deformed right-moving probe ($\beta = \tfrac{1}{2}\log 3$) launched at $\theta_0 = \pi/3$ with the same limiting initial speed $1$ as the uniform probe ($\beta = 0$) reaches $\pi$ rather than $2\pi/3$ at $t = \pi/3$ (limiting mismatch $\pi/3$ rad; at $L=6144$, the deformed packet is $0.01498$ rad from its own null ray and $1.03221$ rad from $2\pi/3$, or $1.03294$ rad from the straight line at its measured launch speed). This trajectory mismatch is specific to that local mutual-information rule with the imposed unit clock on the ring.

3. **Synchronous slicing and fixed-input diagnostics ([solution.md](solution.md) §§1, 4).**
   Static slices have normal acceleration $D^i \log N$, whereas Gaussian normal coordinates launched orthogonally from $t=0$ give $h_{ij}^{\mathrm{syn}}(\tau, X) = h_{ij}(X) - \tau^2 (D_i D_j N)/N + O(\tau^4)$. In the 1D Gaussian lapse well at $\tau/L_c = 0.5$, $h_{XX}^{\mathrm{syn}}(0.5 L_c, 0) = \cos^2(0.5) \approx 0.770151153$ (direct geodesic check $0.770152364$ in [run_slicing.py](run_slicing.py)), versus $1$ when keeping $h$ and setting $N=1$. The 1D bound-orbit and 2D lensing runs ([numerics.md](numerics.md)) compare wave packets against imposed unit-lapse product metrics at fixed input spatial geometry, not a synchronous entanglement reconstruction.

## What remains open

- **Free fall in the Cao–Carroll synchronous construction (P2) remains open.** No entanglement reconstruction on synchronous slices is performed here.
- No general verdict is claimed for mutual-information graph reconstructions (P1), Cao–Carroll synchronous reconstructions (P2), or modular-Hamiltonian reconstructions (P3) (see the summary table in [solution.md](solution.md)).
- Inference from finite-mass subleading correlators, nonstationary state sequences, and dynamical or strongly coupled bulk-entanglement reconstructions remain open.

## Files

| File | Description |
|---|---|
| [solution.md](solution.md) | Main write-up: verdict, static vs. synchronous slicing, scalar/Dirac analysis, Möbius vacua and matched-launch ring test, diagnostic interpretation, reproduction |
| [result.json](result.json) | Machine-readable claim, scope, open questions, verification summary, and data inventory |
| [certificate.md](certificate.md) | Proof of finite-ring vacuum invariance and continuum localized-packet convergence for the matched-launch ring test |
| [numerics.md](numerics.md) | Complete numerical record (Tables 1A–1D, 2A–2C, 3A–3B, 4A–4B) and estimator definitions |
| [report.md](report.md) | Technical summary of verification, reproduction environment, sources, and open issues |
| [run_slicing.py](run_slicing.py) | Gaussian normal coordinate check in the 1D lapse well → [slicing_data.json](slicing_data.json) |
| [run_matched.py](run_matched.py) | All-pairs MI cycle check and matched-launch ring packet evolution → [matched_data.json](matched_data.json) |
| [run_experiments.py](run_experiments.py) | Main 1D/2D field and spin-chain diagnostics → [results_data.json](results_data.json) |
| [run_refinements.py](run_refinements.py) | Supplementary 2D radial slopes, lensing scales, and mass-barrier slopes → [refinements_data.json](refinements_data.json) |
| [run_diagnostics.py](run_diagnostics.py) | Unclipped interval modular matrix and lensing systematics → [diagnostics_data.json](diagnostics_data.json) |
| [verify.py](verify.py) | Independent verification of normal flow, momentum-space ring evolution, analytic angular moments, and reference rays |
| [audit_tables.py](audit_tables.py) | Checks all 81 printed table rows (661 cells) in [solution.md](solution.md) and [numerics.md](numerics.md) against the archived JSON files |

## Reproduction

Requires Python 3.10+ with NumPy and SciPy. To check the printed tables against the archived JSON data:

```bash
python3 -B audit_tables.py
```

To regenerate all five JSON data files and run the independent numerical checks:

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B run_slicing.py
python3 -B run_matched.py
python3 -B run_experiments.py
python3 -B run_refinements.py
python3 -B run_diagnostics.py
python3 -B verify.py
```
