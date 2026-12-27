# PC-003394 revision report

## Main result

In the real-singlet F2 family ($a_2=2$, $b_4=1$, $\mu_4=\pi T$, $\Lambda_3=T$), the restored $c+\ln(3T/\Lambda_3)$ two-loop mass matching terms and tree-level two-field $B=140$ prescription give a **conditional tree-level, unit-prefactor estimate**—not a physical washout bound—with $W_0=1$ at $M_S=218.032$ GeV, $T_c=131.893$ GeV, $T_n=124.424$ GeV, $x(T_c)=0.3621$, $v_c/T_c=0.6197$, $v_n/T_n=0.8875$, and $S_{\rm sph}(T_n)=34.204$. This uses the gauge-fixing-independent classical exponent in the partially matched EFT, the assumed unit prefactor $\Gamma_0/T^4=e^{-S_{\rm sph}}$, and monotone radiation-dominated cooling without reheating. An illustrative minimal $SU(2)$–Higgs EFT reference with matched $T_c$, $y(T)-y(T_c)$, $G/T$, $H$, $B=140$, and $W_0=1$ gives $x=0.03092$, $v_c/T_c=0.8124$, and $v_n/T_n=0.9519$ (F2 lower by $0.1927$ and $0.0644$, respectively). The comparison depends on that choice of trajectory and is distinct from the minimal-EFT lattice freeze-out criterion ($x(T_c)\lesssim 0.025$, $v_c/T_c\gtrsim 1.33$).

At 215 GeV the restored terms lower $T_c$ from 132.390 to 123.475 GeV (by 8.92 GeV) and raise $v_c/T_c$ from 0.5478 to 0.9297. Over $M_S=214.0\text{--}215.5$ GeV the numerical bounce action minimum on the scanned branch stays above 140 ($B_{\min}=220.0$ down to $149.6$, with $B_{\min}=170.32$ at 215 GeV), motivating extending the scan to 218.032 GeV. Varying $\Lambda_3/T\in[0.5,2]$ moves the $W_0=1$ crossing over $M_S=220.880\text{--}215.255$ GeV, $v_c/T_c=0.6606\text{--}0.5639$, and $v_n/T_n=0.8878\text{--}0.8871$. With the old matching and posted temperatures held fixed, resolving the endpoint gives $W_0=0.000440277,\ 2.43746,\ 1991.76$ at 214.5, 215, and 215.5 GeV, and a direct old-mass $W_0=1$ solve gives $v_n/T_n=0.88713$ and $v_c/T_c=0.55646$. The 31 direct threshold solves change by less than $4\times10^{-10}$ in each strength coordinate with finer spatial grids, tighter bubble tolerance, and Gauss–Legendre integration.

The uncontrolled singlet one-loop terms are large: on the sphaleron $-\ln\kappa_S=11.856$ ($\approx 11.9$, $\kappa_S=7.10\times10^{-6}$) at the revised crossing ($11.757$ and $11.841$ on the old 214.5 and 215.0 GeV backgrounds), and the singlet $S,S$-block determinant on the revised bubble contributes $315.52$ against a tree action of $140$. Only infinitesimal local derivatives at zero loop weight are reported, and the earlier $M_S\in[214.0,215.5]$ GeV values ($v_n/T_n\ge 0.902$, $v_c/T_c\ge 0.560$), the 0.5 GeV finite-matching error estimate, and the $\kappa\in[10^{-4},1]$ uncertainty band are withdrawn.

In the metadata-alignment update, the issue title and body (`Result`, `Which open part does this address?`, and `Sources used`), `README.md`, `solution.md` (`Result and scope` and Section 4 heading), `result.json` (including `singlet_loop_at_crossing`), `verify.py`, and `report.md` were updated to state this conditional tree-level, unit-prefactor framing and the uncontrolled singlet loop sizes consistently across all summaries.

## Reproduction

From this folder, run:

```sh
python3 verify.py
python3 audit_tables.py
python3 radial_bound.py
sh reproduce.sh --plot
```

The first three commands check the supplied data products, verify rounding of all 226 numerical entries in the nine tables of `solution.md`, and verify the rational-arithmetic high-$T$ bounce lower bound ($B>153.3$ on the certified box), using only the Python standard library. The last command regenerates all revised numerical outputs, `tables.md`, and `data/revision.png` with single-threaded numerical libraries, reading only `data/posted_inputs.json` as input. Omit `--plot` to run without Matplotlib.

A clean regeneration run from the scripts and `data/posted_inputs.json` reproduced all 13 generated JSON data files, `tables.md`, and `data/revision.png` byte for byte, passing `verify.py` (largest relative quadrature difference $2.04\times10^{-8}$ over 60 thermal rows) and `audit_tables.py` (226/226 entries). The single-point Python check in Section 7 of `solution.md` returns `no_crossing_resolved` at $215.0$ GeV ($T_c=123.475$ GeV) and `ok` at $218.032340889$ GeV ($T_c=131.893$ GeV, $T_n=124.424$ GeV, $W_0=1.000000$).

## Sources and tools

- The problem statement, posted issue, review thread, code, and data.
- [Schicho, Tenkanen and Österman, arXiv:2102.11145](https://arxiv.org/abs/2102.11145), Eqs. (4.40), (4.41), (4.43), and (4.68), for the two-loop mass terms and temporal threshold scale dependence.
- [Niemi, Schicho and Tenkanen, arXiv:2103.07467](https://arxiv.org/abs/2103.07467), Eqs. (27), (29)–(31), for the matching constant and convention check.
- [Li, Ramsey-Musolf, Tenkanen and Wu, arXiv:2506.01585](https://arxiv.org/abs/2506.01585), Sec. 4 and Appendix A, for the rate, washout, and sphaleron conventions.
- [Annala, Rummukainen and Tenkanen, arXiv:2506.04939](https://arxiv.org/abs/2506.04939) for the minimal EFT lattice freeze-out comparison.
- [Wu, arXiv:2607.24026](https://arxiv.org/abs/2607.24026), Eqs. (6.47)–(6.50), for the rotational equations in the optional prefactor examples.
- [Hu, Yu and Zhou, arXiv:2307.04713](https://arxiv.org/abs/2307.04713) for the earlier static triplet sphaleron result.
- [Dunne and Kirsten, hep-th/0607066](https://arxiv.org/abs/hep-th/0607066), Eq. (1.9), and [Ekstedt, Gould and Hirvonen, arXiv:2308.15652](https://arxiv.org/abs/2308.15652) for radial determinants.
- Python 3, NumPy, SciPy, Matplotlib.

## Remaining work

Consistent loop-level matching and thermal history, the coupled Higgs–singlet bubble remainder and gauge–Higgs fluctuation determinant, the real-time dynamical rate normalization, remaining two-loop finite matching terms, pole-mass conversion, reheating, nonperturbative lattice rates, general parameter space, and dynamical triplet washout curves remain open.
