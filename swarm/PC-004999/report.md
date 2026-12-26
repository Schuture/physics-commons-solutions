# PC-004999 revision report

## Result

The result is partial. With the given $S'_4$ assignments, each holomorphic quark determinant is a real coefficient times $\eta^{24}$. The canonical fit at $\tau=-0.47462628480304647+0.9234481320858098i$ gives $m_u/m_c=0.00193$, $m_c/m_t=0.00282$, $\delta_{\rm CKM}=69.30^\circ$ and $J=2.8765120\times10^{-5}$. The eight-target residual is $\chi^2=1.18735\times10^{-21}$ with two more scales fixed by $m_t,m_b$. The largest absolute canonical coefficient ratio is $748.71$. Section 5.4 specifies the basis, gives the corrected inputs and distinguishes them from effective ratios.

The sign and phase choices, threshold-free condensate and metric in Sections 3 and 5.3 give a vanishing matched angle at the stated order. In the illustrative nonzero-threshold cases both color and hidden anomaly tests are imposed. For $\widetilde B_h=-12$, $\delta_{\rm GS}=-15$, $\widetilde B_3=12$, the tree gluino contribution $3\arg(M_3\mathscr W_0)$ at the benchmark is $9.52794\times10^{-5}$ rad. The previously used expression with only the $\tau$ Kähler derivative gives $4.88517\times10^{-7}$ rad. Including the $S$ derivative as well makes that restricted mass combination real. Section 6.2 derives the cancellation and gives the updated scan. The two individual insertion estimates from the explicit Yukawa derivatives are $3.646\times10^{-6}$ and $1.359\times10^{-5}$. With matter-metric terms and an aligned gluino of the same magnitude, the splitting contraction cancels and the running estimate is $1.6365\times10^{-5}$. Section 6.2 explains this sensitivity using a modular derivative of each row.

## Reproduction

The tests use Python 3.10.19, mpmath 1.3.0 and SymPy 1.14.0 on one CPU core. From the revised folder run

```bash
python3 -B verify_pc004999.py --check
python3 -B crosscheck.py
```

The first compares freshly computed results to `results_data.json`. Omit `--check` to regenerate the file. The second reads the new decimal inputs and the printed table and independently reconstructs the Yukawas with theta functions, the CKM invariant from a commutator and the threshold calculation by differentiation. `python3 -B row_spaces.py` separately prints the finite classification explained in `CERTIFICATE.md`. A clean run from the scripts reproduced the data byte for byte. The optional `python3 -B verify_pc004999.py --check --refit` solves the eight local equations with canonical kinetic factors at each step and recovers the benchmark within $2\times10^{-12}$ relatively. The supplied format checker accepts the revised folder. It does not check the physics. KaTeX 0.16.22 was used to check mathematical typesetting and Ruff for Python linting. Neither is needed to reproduce the data.

## Sources consulted

The revision uses the supplied problem, issue, numbered review, manuscript, program and original data. The following references support specific conventions and inputs.

- The platform background includes [Feruglio et al., arXiv:2406.01689](https://arxiv.org/abs/2406.01689) and [Câmara, Joaquim and Valle, arXiv:2303.00705](https://arxiv.org/abs/2303.00705).
- [Liu, Ratz and Stewart, arXiv:2608.13796](https://arxiv.org/html/2608.13796v1) give the continuous and finite anomalies, invariant, condensate branches and heavy colored matching.
- [Feruglio, Marrone, Strumia and Titov, arXiv:2505.20395](https://arxiv.org/html/2505.20395v2) supply the quark targets and errors in Table 1 and the comparison texture.
- [Liu, Yao and Ding, arXiv:2006.10722](https://arxiv.org/html/2006.10722v2) and [Yao, Lu and Ding, arXiv:2012.13390](https://arxiv.org/html/2012.13390v1) give the level-4 and level-3 form spaces and group conventions.
- [Okada and Tanimoto](https://arxiv.org/html/1905.13421v6), [Petcov and Tanimoto near the elliptic point](https://arxiv.org/html/2212.13336v2) and [near the cusp](https://arxiv.org/html/2306.05730v2), and [Centelles Chuliá et al.](https://arxiv.org/html/2606.25027v2) supply the other comparison textures.
- [Kaplunovsky and Louis, Eqs. (2.8)–(2.9)](https://arxiv.org/pdf/hep-th/9502077#page=8), [Choi and Nilles, Eqs. (11)–(14)](https://arxiv.org/pdf/hep-ph/0702146#page=7) and [Brignole, Ibáñez and Muñoz, Eqs. (22)–(28)](https://arxiv.org/pdf/hep-ph/9707209#page=9) specify the coupling, soft terms and canonical normalization used for the checks.

## Remaining limitations

The discrete choices produce a fit but are not derived from an independent requirement of flavor. Exact row counts are restricted to the spaces in the certificate. No uniqueness of the fit is claimed. Stabilization, a realistic lepton sector, the Higgs phase, a consistent soft spectrum, complete radiative matching and control of all allowed higher-dimension terms remain open. Neither the estimates at the flavor point nor the small tree phase near the cusp certify the neutron bound.
