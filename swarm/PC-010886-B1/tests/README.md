# Reproduction guide for the small tests

Run these commands at the root of the experiment. All saved test outputs have the same stem as the script and end in .txt. No test uses a machine-specific input path.

~~~sh
python3 -B submission/reproduce.py --tests --explore --strict
python3 -B submission/reproduce.py --exact
python3 check.py submission
~~~

The first command also runs the radial test in the bootstrap directory. [The transcript](../reproduce.txt) compares stdout. Omit --strict for a different numerical environment. A script failure is always an error. The second command rechecks the entire rational crossing proof, requiring exact output equality, independent of numerical environment. [Exact replay transcript](../exact-replay.txt). See [details](../bootstrap/README.md) for what is certified and [the search guide](../bootstrap/explore/README.md) for the separate, optional procedure for generating the witnesses. For the large external proof archive use [these instructions](../cert/how.md) and [the tuple extension](../cert/four/README.md). The last command checks file format only. There is also a quick [package audit](../audit_files.py) with output in audit_files.txt, run with python3 -B submission/audit_files.py. It checks internal agreement of the saved evidence and completeness of the replay list.

Tests used Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 and SymPy 1.14.0, with one BLAS thread. Use standard Python with assertions enabled. To run an individual script go to its directory, set OPENBLAS_NUM_THREADS=1, OMP_NUM_THREADS=1 and MKL_NUM_THREADS=1, and run python3 -B followed by its filename. The solver search has its own requirements. The literature discovery scripts use curl and for HTML parsing Beautiful Soup 4.14.3.

**Computer-assisted (certified)** applies only to explicit exact arithmetic, such as an exhaustive finite enumeration with integers or fractions or a covering of a parameter interval with rigorous bounds. **Numerical** applies to floating point comparisons, numerical quadrature and optimization, synthetic data and cylinder transfer matrices. Some scripts have both types of checks. A test on a finite graph does not certify a universal inequality. The finite computations in the proofs which are needed beyond testing are described at their point of use. In particular the rational inequality in mirror.py, the constant computations in the two-sided bounds and the crossing checks have mathematical uses.

## Index

The table gives file stems. The text of each proof gives the role of the tests at the relevant steps.

| Argument or object | Scripts |
|---|---|
| Finite correlation and plane sum estimates | finite, layers, bridges, nested |
| FK, cooling, geometric margins and reversed summation | fk, geometry, heat, reverse, slab |
| Critical spin improvements and disordered profiles | upper, lower, centered, onesided, contact, sharper, shifted, mirror, order_bound, massive |
| Mirror hitting, deletion obstruction and gluing | excursion, mixed |
| Regular variation and exponent arithmetic | variation, amplitudes, cover |
| Temperature response and strict magnetization inequality | thermal, cubes, pin, holes, erasure, ghost, overlap, ladder |
| Field and one- and two-current cluster calculations | field, animals, rate, replicas, edge |
| Mass anisotropy, path cut, forward bounds and spread | directional, spine, spread, front, slab_join, pin_band |
| Renewal and tilted plane method | behind, marks, pole, residue, tilt, analytic_mass |
| Scaling, pinning, derivatives and analytic continuation | germ, screen, grid, gains, joint, pressure, energy_scales, slopes, edge_local, complex_temp, free_edge, fourier_moments |
| Spherical operators and the additional hypothesis for pure powers | charge, log_transfer |
| Optional alternative barrier below | curvature |

**Heuristic and numerical.** The directory [explore](explore) contains earlier experiments. These include varying geometric shapes and estimating costs of separators, attempts at iterating an inequality, searching for a sign obstruction for inverse covariance on small graphs, and varying the transfer of a marked cluster. The ordered and ordered2 searches led to the certified bound in order_bound. The escape search motivated the counterexample in [excursion.md](../excursion.md). The signed, fixed and fold calculations test additional conjectures. The search outputs themselves are only numerical. The two .err files show warnings in the earlier searches from trial singular configurations or steps outside optimization bounds. No proof uses their optimization results.

## Optional four-point barrier

**Computer-assisted (certified), unused in the main result.** This gives the derivation for [curvature.py](curvature.py), [output](curvature.txt). It is unrelated to the temperature derivatives in [curvature.md](../curvature.md). For four distinct positions in three dimensions write $r_{ab}=|x_a-x_b|$,
\[
 T_i=\left(\prod_{a<b}r_{ab}\right)^{-1/2}
       \left(\prod_{j\ne i}r_{ij}\right)^{1/3},
 \quad H=\sum_i T_i.
\]
By AM–GM, $H\ge4(\prod_{a<b}r_{ab})^{-1/3}$. Fix $i$, renumber the other indices by $0,1,2$, and for each permutation $(j,k,l)$ of these indices put
\[
 v_j=(x_i-x_j)/r_{ij}^2,\quad n_j=|v_j|^2,\quad
 d'_j=|v_k-v_l|^2,\quad N=\sum_j n_j,\quad D'=\sum_j d'_j .
\]
Then
\[
 B=-36\Delta_i H/T_i
   =3N+D'+\sum_j (d'_k d'_l/n_j^2)^{1/6}
          (2n_j+6d'_j+3D'-3N)\ge N/10.
\]
Indeed $\nabla_i\log r_{ij}=v_j$, $\Delta_i\log r_{ij}=n_j$. In $T_i$ the three powers at $i$ are $-1/6$, and in $T_j$ they are $-1/6,-1/2,-1/2$ with the first at $j$. The bracket follows on expanding $5n_j+9d'_j-6v_j\cdot(v_k+v_l)$. The ratio $T_j/T_i$ follows from $d'_j=r_{kl}^2/(r_{ik}r_{il})^2$.

If $D'\ge N$ the inequality follows at once. Otherwise normalize the three lengths $\nu_j=\sqrt{n_j}$ in decreasing order to $(1,a,b)$. Put $l_j=(\nu_k-\nu_l)^2$, $t_j=d'_j-l_j\ge0$ and $\delta=\sum t_j<3$. The magnitude of each negative part of the summand is bounded by
\[
 \left[\nu_j(l_k+l_l+\delta)/2\right]^{1/3}
 \left[6(\nu_k+\nu_l)-5\nu_j
       -(9l_j+3\delta+6t_j)/\nu_j\right]_+ .
\]
Use $2v_j\cdot v_k=2\nu_j\nu_k-t_l$ and AM–GM on $\sqrt{d'_k d'_l}$. Holding $\delta$ fixed, the sum of these upper bounds is convex in the $t_j$ so a vertex with one $t_j=\delta$ suffices. The code subdivides $0\le b\le a\le1$, $0\le\delta/3\le1$. It stores lengths in units of $1/M$, squares in units of $1/M^2$. The arrays m,u bound $l_j$ from below and above. The upper bound on the cube root is verified by cubing an integer and division in the subtracted terms rounds down, using the upper endpoint of $\nu_j$ as divisor. The value total is the sum with each $t_j$ set to zero in the bracket. Subtracting best gives the largest of the three vertex bounds. The last comparison in good checks $10(D'-\mathrm{total}+\mathrm{best})+29N\ge0$ with lower bounds for $D',N$. Half-open boxes discarded by symmetry have disjoint ordered interiors, and their shared boundary is covered by the retained closed boxes. The integer volume check accounts for all 63,582 leaves.
