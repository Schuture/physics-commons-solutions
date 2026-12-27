# PC-012363 revision report

## Main result

The change of sign of the relaxed classical vacancy energy minus interstitial energy extrapolates to $d/a\simeq0.227$ for the symmetric dual-gated repulsion. Here $a$ is the bulk triangular lattice spacing. The two box conventions approach the crossing from opposite sides. With $M=16,24,32,48$ and interpolation intervals of width $0.0005$, separate linear fits in $1/M^2$ give intercepts $0.226899$ and $0.226893$. The separate $M=64$ results are $0.227204$ and $0.226822$. The smaller cells in Table 4A are finite-cell baselines. The common background correction cancels out of the energy difference.

The vacancy is cheaper just below the estimated crossing. With matching density, $M=48$, and three interstitial starts, the vacancy-to-interstitial ratios are $0.6957,0.4775,0.3505,0.2633$ at $d/a=0.15,0.10,0.07,0.05$. A Hessian check at $M=16,48$ gives positive lowest nontranslation curvatures for the selected configurations at the four ratios and near the crossing. At $M=16$ and $d/a=0.10$, the higher-energy triangle-center start instead has a negative curvature mode. The frozen-pocket argument has been withdrawn. These samples do not determine a limiting law.

The other result is conditional on a sharp-wall model of prescribed densities and positive line tension. At and above $[7\zeta(3)/\pi^2]d^2(\Delta n)^2$, macroscopic phase separation has lower energy density than every nontrivial periodic partition of finite perimeter. Below that tension some alternating stripes lower the energy relative to phase separation at each fixed fraction. The revised solution separates this statement from the numerical comparisons of trial patterns and from the illustrative melting-boundary estimates. Table 3 now uses the same linearized density difference throughout.

## Reproduction and validation

From the folder containing `solution.md`, run

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 defect_scaling.py
python3 check_defect_crossover.py
python3 defect_modes.py
python3 verify_defects.py
python3 microemulsion_exact.py
python3 phase_boundary_defects.py
python3 refine_boundary_and_defects.py
python3 verify_support.py
python3 plot_defects.py
```

The first two calculations produce the inputs for Table 4. The third repeats selected relaxations for local curvature checks. Both verification scripts can be run directly on the distributed data with the Python standard library. They check the saved data and printed numbers. The remaining calculations regenerate the wall, phase-boundary and elastic data. The optional last command draws the figure. The calculations use Python, NumPy, SciPy and mpmath, with Matplotlib for the figure. The supplied platform format checker tests only the presence and basic format of the deliverables.

In a clean directory initially containing no generated data, the scripts reproduced all eight JSON data files and the figure byte for byte. The scaling run was split into the crossing, ratio and diagnostic parts. Both verification scripts passed on the regenerated files. The checks include reconstruction of the crossing from each sign bracket, an independent linear regression, comparison with the displayed tables and verification of the density contrast used to calculate each illustrative wall tension. The format result was “format ok”. These checks establish numerical reproducibility in the tested environment. They do not establish the accuracy of the microscopic phase models.

## Sources

The platform problem, posted issue, numbered review, original solution and accompanying code and data establish the question and comparison conventions. The review supplied the proposed size sequence and ratio checks. The numerical entries in the revision were calculated from the included scripts.

- [Valenti et al., arXiv:2501.16430](https://arxiv.org/html/2501.16430v1) for the symmetric-gate model, crystal–liquid comparison, reentrance and approximate melting criteria.
- [Matus and Holder, arXiv:2607.18477](https://arxiv.org/html/2607.18477v2) for the elastic conventions and conditional dislocation and hexatic theory.
- [Yang et al., arXiv:2410.07445](https://arxiv.org/abs/2410.07445) for the dual-gate functional used for the comparison fluid energies.
- [Attaccalite et al.](https://arxiv.org/abs/cond-mat/0109492) and [Gori-Giorgi et al.](https://arxiv.org/abs/cond-mat/0403050) for the Coulomb fluid parametrizations implemented in the original numerical model.
- [Spivak and Kivelson](https://arxiv.org/abs/cond-mat/0310712) for background on microemulsions. The threshold here uses the symmetric two-gate kernel.

## Scope

The extrapolation is numerical and the relaxations explore a finite set of starts. They do not certify global minima. A comparison of isolated classical defects cannot establish proliferation or a self-doped ground state. The microscopic wall tension, consistent coexistence densities and quantum energies of intermediate states remain undetermined. The equilibrium question for the spin-½ gas and the surviving translational and bond-orientational order, including at the low-density reentrant edge, remain open.
