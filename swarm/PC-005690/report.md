# PC-005690 revision report

## Result

This is a partial result for the zero-bath-temperature DMFE of spherical mixed $(p+s)$-spin models.

- **Exact-step obstruction (Sections 2.3–2.5, `STEP_PROOF.md`, `step_certificate.py`).** Relative to a one-step weak reference, a full marginal response step of height $X_{\rm mg}$ with zero response between the initial overlap $q_0$ and $C_1$ forces the fixed-time response $r_\infty$ and memory term $\Delta_{\rm mem}(\infty)$ to vanish under the regularity and fixed-time hypotheses of Section 2.3. Combining the resulting initial-overlap equation (8) with the FFRT balance (14) drives $C_1\to0$ as $q_0\downarrow0$, forcing $T\to0$ for $p\ge3$ and $T\to2\lambda\chi_W$ for $p=2$, and thereby excluding such a step at any continuous onset above those limits (including any continuous onset in the paramagnetic Gibbs regime).
- **Conditional $\nu=s\eta$ relation (Section 2.4, `moment_tests.py`).** Keeping a one-step weak reference, marginal radial reaction $\mu_\infty=2\sqrt{f''(1)}$ and unchanged short-time susceptibility $a=1/\sqrt{f''(1)}$, write $h_q=X_{\rm mg}-X_q$ for the deficit in the full limiting response density on $[q_0,1)$ (including early times). If $|h_q|\le H$ on $[q_0,Kq_0]$ for fixed $K>1$ and $\int_{Kq_0}^1 c^{s-1}|h_q(c)|\,dc=o(q_0^s)$, then $E_W-E=O(q_0^s)$. If also $\beta_{cu}>X_{\rm mg}$ with $h_q\ge0$ on $[q_0,Kq_0]$, or the positive moment separation $\liminf(D_s-D_p)>0$, then $E_W-E$ is bounded above and below by positive multiples of $q_0^s$. If leading power laws exist under these hypotheses, $\nu=s\eta$ follows. There is no universal prefactor, and Eq. (19) requires nonvanishing relative memory $(r_\infty(0)+\Delta_{\rm mem}(\infty))/q_0\to1$ ($p\ge3$) or $1-2\lambda\chi_W/T_{cu}$ ($p=2$). Exact rational checks in `moment_tests.py` exhibit two manufactured $(2+3,1/2)$ densities at $\beta_*=0.9$ with distinct scaled-gap limits $0.2000$ and $0.3375$, and a signed deviation with higher-order gap $q_0^4/(4+6q_0)$. These hypotheses remain unverified for the full dynamics.
- **Continued-equation $p=2$ bound (Section 2.2).** Under the weak-side hypotheses of Section 2.2, $T_{cu}^{\rm cont}\ge T_{\rm lin}=2\lambda\chi_W$ holds for the **formally continued** equations (1)–(4). However, weak-glass marginal stability gives $\chi_W\le 1/\sqrt{2\lambda}$—proved generally from the zero-overlap stability condition $1-2\lambda\chi_W^2\ge0$ and explicitly across the 1-RSB ($f'(1)^2-2\lambda f''(1)=s(1-\lambda)[s-3(s-2)\lambda]\ge0$ for $\lambda\le s/[3(s-2)]$), 1-FRSB, and FRSB phases—and hence $2\lambda\chi_W\le\sqrt{2\lambda}$. Because the equilibrium paramagnet has stability eigenvalue $\Lambda_1=1-2\lambda/T^2<0$ below $\sqrt{2\lambda}$ (where equilibrium breaks replica symmetry and Eqs. (1)–(4) no longer describe a Gibbs start), this bound gives **no information about $T_{cu}$ for the Gibbs protocol in the problem**.
- **Finite-time checks (Section 3).** For $(2+3,1/2)$ at $T=1.06>T_d\simeq1.02062$ (in the paramagnetic Gibbs regime, above the step supremum $(0.968895,0.968896)$), $E(10^4)=-1.55092083<E_W=-1.55$ at $n=256$. For $(2+5,1/2)$ at $T=0.96<\sqrt{2\lambda}=1$ (outside the paramagnetic Gibbs regime, for the formally continued Eqs. (1)–(4) only), $E(10^4)=-1.70171478$ versus $E_W=-1.70138544$ at $n=256$, in numerical tension with the reported $0.9230(2)$ for those equations. A diagonal-index bug (`bc = 1.0` instead of $C(t_n,0)$ at $j=n$) was also fixed in `dmfe_uniform.cpp` and the $t\le2$ startup of `dmfe_fast.cpp`, restoring second-order refinement for both $Q(20)$ (ratio $4.024$) and $E(20)$ (ratio $3.960$), and all `short`, `key`, and `grid` archived data were regenerated. The finite-time integrations have no certified continuum discretization bound.

## Reproduction

Run these commands from the folder containing `solution.md`. Output defaults to `repro_out`. Use a fresh `OUT_DIR` for each integration study.

```bash
bash run_all.sh --audit
python3 step_certificate.py --fractions
OUT_DIR=repro_short bash run_all.sh --short
OUT_DIR=repro_case bash run_all.sh --case p25_096_N256_du04
OUT_DIR=repro_full bash run_all.sh --full
```

`--audit` re-evaluates the one-step reference, the $p=2$ marginal-stability inequalities and exact rational 1-RSB identity (`verify_revision.py`), the ten exact rational step enclosures (`step_certificate.py`), the fifteen exact-arithmetic moment tests (`moment_tests.py`), the saved finite-time traces and profiles (`analyze_pc005690.py`), and all 33 numerical table rows in `solution.md` (`tables.py --check`). See `README.md` for an overview of the revised result and limits, and `data/README.md` for manifest details and column definitions.

## Sources consulted

- [Folena, Franz and Ricci-Tersenghi, Phys. Rev. X 10, 031045 (2020), arXiv:1903.01421v3](https://arxiv.org/pdf/1903.01421v3) and [HTML](https://arxiv.org/html/1903.01421v3#A5): Sec. IV (paramagnetic-initial-condition DMFE validity above $T_K$), Eq. (10) and Appendix E Eq. (22) [PDF (E1)] (first step balance and energy difference), Eq. (24) [PDF (E3)] (empirical closure), Appendices A, C, and D.
- [Lang, Sachdev and Diehl, Phys. Rev. Lett. 135, 247101 (2025), arXiv:2504.06849v2](https://arxiv.org/pdf/2504.06849v2): finite-temperature DMFE, Table I, Supplemental Fig. S2.
- [Lang, Citro, Leuzzi and Ricci-Tersenghi, arXiv:2608.20623](https://arxiv.org/pdf/2608.20623): random-start weak-glass phase diagram, Eqs. (8)–(13), End Matter Eqs. (A.11), (A.15), (A.18), (A.22).
- [Crisanti and Leuzzi, Phys. Rev. B 73, 014412 (2006), arXiv:cond-mat/0505748](https://arxiv.org/pdf/cond-mat/0505748): equilibrium phase diagram of $(2+p)$ models and paramagnetic stability eigenvalue Eq. (21).
- [Citro and Ricci-Tersenghi, Phys. Rev. Lett. 135, 247102 (2025), arXiv:2504.12367](https://arxiv.org/abs/2504.12367) and [DYNAMITE, arXiv:2604.06309](https://arxiv.org/abs/2604.06309): numerical context.

## What remains open

An analytic criterion or bound for $T_{cu}$ in the Gibbs protocol, validation of the full-response localization, non-cancellation and memory hypotheses from the dynamics, existence and leading forms of the singularities of $q_0(T)$ and $E_W-E(T)$, the individual exponents $\eta$ and $\nu$, their dependence on $(p,s)$ and continuity in $\lambda$, and symmetry-broken equilibrium initial conditions all remain open.
