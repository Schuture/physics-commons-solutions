# PC-003394 · Broken-phase sphaleron washout with a dynamical real singlet in the 3D EFT

## Summary

This folder contains a **partial result** for **PC-003394**: a **conditional tree-level, unit-prefactor estimate**—not a physical washout bound—for broken-phase sphaleron washout along a $\mathbb{Z}_2$-symmetric real-singlet two-step benchmark family (F2: $a_2 = 2.0$, $b_4 = 1.0$) in the gauge-fixing-independent three-dimensional effective field theory (3D EFT).

Under partial 4D-to-3D matching with the $c + \ln(3T/\Lambda_3)$ two-loop mass terms included ($\mu_{\rm 4D} = \pi T$, $\Lambda_3 = T$), the tree-level two-field bubble criterion $B(T_n) = 140$ on the rising branch, monotone radiation-dominated cooling without reheating, and the assumed unit-prefactor rate $\Gamma_0/T^4 = e^{-S_{\rm sph}}$:

- **F2 $W_0 = 1$ crossing:** $M_S = 218.032\text{ GeV}$ ($218.03\text{ GeV}$), $T_c = 131.893\text{ GeV}$, $T_n = 124.424\text{ GeV}$, $x(T_c) = 0.3621$, $v_n/T_n = 0.8875$ ($11.3\%$ below $1$), $v_c/T_c = 0.6197$ ($38.0\%$ below $1$), $S_{\rm sph}(T_n) = 34.204$, and $\Gamma_0/T_n^4 = 1.398 \times 10^{-15}$ ($\Gamma_0(T_n) = 3.350 \times 10^{-7}\text{ GeV}^4$). Locally along this branch, $W_0 \le 1$ corresponds to higher transition strengths (smaller $M_S$).
- **Bounce scan at lower $M_S$:** With the $c + \ln(3T/\Lambda_3)$ mass terms included, the searched two-field bounce branch over $M_S = 214.0\text{--}215.5\text{ GeV}$ remains above $140$ ($B_{\min} = 220.0$ down to $149.6$; at $M_S = 215\text{ GeV}$, $T_c = 123.475\text{ GeV}$, $v_c/T_c = 0.9297$, and $B_{\min} = 170.32$), so no $B = 140$ crossing is resolved there.
- **Uncontrolled singlet one-loop terms:** The singlet one-loop contributions are large and uncontrolled. On the sphaleron at the crossing, $-\ln\kappa_S = 11.86$ ($\approx 11.9$, $\kappa_S = 7.10 \times 10^{-6}$). On the two-field bubble at the crossing, the singlet $S,S$-block determinant alone contributes $D_b^{SS} = 315.52$ ($\approx 315.5$) against a tree-level action of $B = 140$. The coupled Higgs–singlet bubble remainder (Schur complement), the gauge–Higgs fluctuation determinant, and the real-time prefactor are uncomputed. Constant-prefactor multipliers ($\kappa$, denoted $k$ in `solution.md`, Section 4.3) are illustrative examples only and do **not** define an uncertainty band. Only infinitesimal local derivatives at zero loop weight are reported (`solution.md`, Section 5); no physical one-loop washout bound or prefactor error interval is claimed.
- **Scale sensitivity and quadrature checks:** Varying $\Lambda_3/T$ from $0.5$ to $2$ shifts the $W_0 = 1$ crossing over $M_S = 220.880\text{--}215.255\text{ GeV}$, $v_c/T_c = 0.6606\text{--}0.5639$, and $v_n/T_n = 0.8878\text{--}0.8871$; varying $\mu_{\rm 4D}/T$ from $\pi/2$ to $2\pi$ at $\Lambda_3 = T$ moves it over $M_S = 218.118\text{--}217.802\text{ GeV}$ and $v_c/T_c = 0.6166\text{--}0.6221$. Other two-loop finite matching terms remain omitted, and no finite-matching error estimate is claimed. Endpoint-resolved quadrature (512/1024 Simpson intervals and composite Gauss–Legendre) resolves the cooling boundary layer ($71.0\%$ of $W_0$ arises within $1\text{ GeV}$ of $T_n$). Control comparisons against the earlier mass and grid prescriptions are documented in `solution.md` (Section 4.1) and `tables.md`.
- **Minimal EFT comparison:** An illustrative minimal $SU(2)$–Higgs EFT reference trajectory with matched $T_c$, $y(T) - y(T_c)$, $G/T$, $H$, $B = 140$, and $W_0 = 1$ gives $x = 0.03092$, $T_n = 131.762\text{ GeV}$, $v_c/T_c = 0.8124$, and $v_n/T_n = 0.9519$; F2 is lower by $0.1927$ at coexistence and $0.0644$ at nucleation. This difference depends on the chosen reference trajectory and is distinct from the minimal-EFT lattice freeze-out criterion ($x(T_c) \lesssim 0.025$, $v_c/T_c \gtrsim 1.33$).
- **Still open:** Consistent loop-level matching and thermal history, coupled bubble and gauge–Higgs fluctuation determinants, real-time rate normalization, reheating, nonperturbative lattice rates, general parameter space, and dynamical triplet washout curves.

### Key numbers at a glance ($W_0 = 1$, conditional tree-level, unit-prefactor estimate)

| Case | $M_S$ (GeV) | $T_c$ (GeV) | $T_n$ (GeV) | $v_c/T_c$ | $v_n/T_n$ | Note |
|---|---:|---:|---:|---:|---:|---|
| F2 default ($\Lambda_3 = T$) | 218.032 | 131.893 | 124.424 | 0.6197 | 0.8875 | $x(T_c)=0.3621$, $S_{\rm sph}(T_n)=34.204$ |
| F2 ($\Lambda_3 = T/2$) | 220.880 | 132.096 | 125.433 | 0.6606 | 0.8878 | 3D matching scale variation |
| F2 ($\Lambda_3 = 2T$) | 215.255 | 131.958 | 123.443 | 0.5639 | 0.8871 | 3D matching scale variation |
| Minimal EFT reference | — | 131.893 | 131.762 | 0.8124 | 0.9519 | $x=0.03092$, matched drift and $B=140, W_0=1$ |

At the F2 default crossing, the uncontrolled singlet one-loop terms are $-\ln\kappa_S = 11.86$ ($\kappa_S = 7.10\times 10^{-6}$) on the sphaleron and $D_b^{SS} = 315.52$ on the two-field bubble against tree action $B = 140$.

## Verification and reproduction

Requires Python 3.10+, NumPy, and SciPy (`verify.py`, `audit_tables.py`, `radial_bound.py`, and `audit_posted.py` use only the standard library; `plot_revision.py` also requires Matplotlib). Run from this folder:

```sh
python3 verify.py        # check consistency of supplied numerical tables and result.json
python3 audit_tables.py  # verify rounding of all 226 table entries in solution.md
python3 radial_bound.py  # independent rational-arithmetic check of the high-T bounce bound
sh reproduce.sh          # regenerate all revised data products and tables on one core, then run verify.py
sh reproduce.sh --plot   # same, plus regenerate data/revision.png
```

Only `data/posted_inputs.json` is needed as input.

## Folder contents

- `solution.md`: full derivation, equations, tables, and scope discussion.
- `tables.md`: generated before/after control tables, fixed-mass refits, cooling rates, and 31 direct threshold solves.
- `radial_bound.md` and `radial_bound.py`: analytic high-$T$ bounce lower bound ($B > 153.3$ on the certified box) and sufficient singlet Hessian stability check.
- `result.json`: machine-readable summary of the conditional estimate and checks.
- `report.md`: revision report.
- Core pipeline: `dr_xsm.py`, `sphaleron_3d.py`, `two_step.py`, `washout.py`, `singlet_loop.py`, `bounce_3d.py`, `bounce_check.py`, `run_revision.py`, `posted_grid.py`, `refit_inputs.py`, `threshold_resolution.py`, `loop_response.py`, `minimal_reference.py`, `crosschecks.py`, `branch_checks.py`, `review_tables.py`, `plot_revision.py`, `reproduce.sh`.
- Verification scripts: `verify.py`, `audit_tables.py`, `audit_posted.py`.
- Ancillary scripts (separate from the revision pipeline; see `solution.md`, Section 7): `benchmarks_and_gates.py`, `physics_scans.py`, `followup_scans.py`.
- `data/`: JSON outputs and `data/revision.png`.
