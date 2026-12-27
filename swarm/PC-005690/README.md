# PC-005690 · Finite-temperature initial conditions at the weak-to-strong glass transition in spherical mixed p-spin dynamics

This folder contains the revised partial solution, proofs, verification scripts, C++ DMFE solvers, and archived numerical data for **PC-005690**. See [`solution.md`](solution.md) for the complete derivations and numerical checks.

## Summary of revised result

- **Initial-overlap identity (Section 2.1).** For the zero-bath-temperature paramagnetic-initial-condition DMFE, Eqs. (1)–(4), writing $Q(t)=C(t,0)$, the identity $Q(t)=R(t,0)+\beta\int_0^t R(t,u)f'(Q(u))\,du$ holds (Folena, Franz and Ricci-Tersenghi, arXiv:1903.01421v3, App. C).
- **Obstruction to an exact single-step profile (Sections 2.3–2.5, `STEP_PROOF.md`, `step_certificate.py`).** Relative to a one-step weak reference ($X_{\rm mg}=\omega/f'(1)-1/\omega$, $\omega=\sqrt{f''(1)}$), an exact marginal step $X(c)=X_{\rm mg}\mathbf{1}_{c>C_1}$ with zero response between $q_0$ and $C_1$ (under the regularity and fixed-time hypotheses of Section 2.3) forces $r_\infty\equiv 0$ and $\Delta_{\rm mem}(\infty)=0$. Combining the resulting Eq. (8) ($q_0=\beta\chi f'(q_0)$) with the FFRT balance Eq. (14) ($X_{\rm mg}C_1 f'(C_1)=\beta q_0 f'(q_0)$, arXiv:1903.01421v3 Eq. (10) and App. E Eq. (22) [PDF (E1)]) drives $C_1\to 0$ as $q_0\downarrow 0$, forcing $T\to 0$ for $p\ge 3$ and $T\to 2\lambda\chi_W$ for $p=2$. This excludes such a step at any continuous onset above those limits—including any continuous onset in the paramagnetic Gibbs regime. The earlier single-step derivation of $\nu/\eta=s$ and its closed-form energy-gap prefactor are withdrawn.
- **Conditional $\nu=s\eta$ relation from the full limiting response (Section 2.4, `moment_tests.py`).** Relative to a one-step weak reference, retain marginal radial reaction $\mu_\infty=2\sqrt{f''(1)}$ and unchanged short-time susceptibility $a=1/\sqrt{f''(1)}$, and write $h_q(c)=X_{\rm mg}-X_q(c)$ for the deficit in the *full* limiting response density on $[q_0,1)$ (including fixed earlier times). If $|h_q(c)|\le H$ on $[q_0,Kq_0]$ for fixed $K>1$ and $\int_{Kq_0}^1 c^{s-1}|h_q(c)|\,dc=o(q_0^s)$ (Eq. (17)), then $E_W-E=O(q_0^s)$. If also $h_q\ge 0$ on $[q_0,Kq_0]$ with $\beta_{cu}>X_{\rm mg}$, or the positive moment separation $\liminf(D_s-D_p)>0$, then $E_W-E$ is bounded above and below by positive multiples of $q_0^s$ (Eq. (18)), with **no universal prefactor**. If both $q_0(T)$ and $E_W-E(T)$ follow leading power laws as $T\uparrow T_{cu}$, this gives $\nu=s\eta$. Equation (19) requires nonvanishing limiting relative memory $(r_\infty(0)+\Delta_{\rm mem}(\infty))/q_0\to 1$ ($p\ge 3$) or $1-2\lambda\chi_W/T_{cu}$ ($p=2$). Exact rational checks in `moment_tests.py` show that distinct profiles at the same $\beta_*=0.9$ in $(2+3,1/2)$ give different scaled-gap limits ($0.2000$ and $0.3375$) and that a signed deviation can produce a higher-order gap $q_0^4/(4+6q_0)$.
- **Weak-side $p=2$ bound for the formally continued equations only (Section 2.2).** For $p=2$, under the weak-side monotonicity, nonnegative-response, and susceptibility-convergence hypotheses of Section 2.2, the **formally continued** equations (1)–(4) satisfy $T_{cu}^{\rm cont}\ge T_{\rm lin}=2\lambda\chi_W$ (Eq. (9)). However, weak-glass marginal stability implies $\chi_W\le 1/\sqrt{2\lambda}$—generally from $1-2\lambda\chi_W^2\ge 0$ (arXiv:2608.20623, Eqs. (A.11), (A.15)) and explicitly across all three $p=2$ weak-glass phases via $f'(1)^2-2\lambda f''(1)=s(1-\lambda)[s-3(s-2)\lambda]\ge 0$ in 1-RSB ($\lambda\le s/[3(s-2)]$) and $\chi_W=1/\sqrt{2\lambda}$ in 1-FRSB and FRSB—so $2\lambda\chi_W\le\sqrt{2\lambda}$. Because the equilibrium paramagnet has stability eigenvalue $\Lambda_1=1-2\lambda/T^2<0$ below $\sqrt{2\lambda}$ (Crisanti and Leuzzi, arXiv:cond-mat/0505748 Eq. (21)), equilibrium breaks replica symmetry for $T<\sqrt{2\lambda}$ and Eqs. (1)–(4) no longer describe a Gibbs start. Equation (9) therefore gives **no information about $T_{cu}$ for the Gibbs protocol in the problem**.
- **Finite-time numerical checks (Section 3).** For $(2+3,\lambda=1/2)$ at $T=1.06>T_d\simeq 1.02062$ (in the paramagnetic Gibbs regime, above the step supremum $(0.968895,0.968896)$), $E(10^4)=-1.55092083<E_W=-1.55$ at $n=256$. For $(2+5,\lambda=1/2)$ at $T=0.96<\sqrt{2\lambda}=1$ (outside the paramagnetic Gibbs regime, for the formally continued Eqs. (1)–(4) only), $E(10^4)=-1.70171478<E_W=-1.70138544$ at $n=256$, in numerical tension with the reported $T_{cu}=0.9230(2)$ (arXiv:2504.06849) for those continued equations.

## Limits and open questions

- **Single-step profile withdrawn and excluded.** An exact single-step marginal profile $X(c)=X_{\rm mg}\mathbf{1}_{c>C_1}$ with no response between $q_0$ and $C_1$ is inconsistent with a continuous onset above $T=0$ ($p\ge 3$) or $T=2\lambda\chi_W$ ($p=2$) under the assumptions of Section 2.3. It is not used to derive $\nu=s\eta$, and its energy-gap prefactor is withdrawn.
- **Unverified dynamical hypotheses for $\nu=s\eta$.** Section 2.4 applies only to a one-step weak-glass reference and assumes marginality ($\mu_\infty=2\sqrt{f''(1)}$), unchanged short-time susceptibility $a$, bounded localized deviation from $X_{\rm mg}$ on $[q_0,Kq_0]$ with weighted tail $o(q_0^s)$ on $[Kq_0,1]$ for the *full* limiting response (including early times), non-cancellation of signed deviations, nonvanishing limiting memory/initial response Eq. (19), and existence of leading power laws. None of these hypotheses is derived from the DMFE, and non-monotone response profiles (such as arXiv:2504.06849v2 Supplemental Fig. S2) allow sign cancellation.
- **Scope of the $p=2$ bound and continued equations.** Eqs. (1)–(4) implement the Gibbs protocol only above the static replica-symmetry-breaking transition $T_c$ (with $T_c\ge\sqrt{2\lambda}$ for $p=2$). Both the weak-side bound $T_{cu}^{\rm cont}\ge 2\lambda\chi_W$ (Section 2.2) and the $(2+5,\lambda=1/2)$ $T=0.96$ energy comparison (Section 3.2) apply only to the formally continued equations and provide no bound on $T_{cu}$ for the Gibbs protocol.
- **Finite-time numerics.** Grid and time-step sensitivity checks do not certify continuum error bounds, and finite-time trajectories cannot establish limiting overlaps, memory, or critical exponents.
- **What remains open.** An analytic criterion for $T_{cu}$, derivation of the limiting response structure from the dynamics, existence and leading forms of the singularities of $q_0(T)$ and $E_W-E(T)$, individual values of $\eta$ and $\nu$, their dependence on $(p,s,\lambda)$, and symmetry-broken Gibbs initial conditions remain open.

## Files and reproduction

| File | Description |
|---|---|
| `solution.md` | Full derivations, tables, and numerical diagnostics |
| `STEP_PROOF.md` | Supplementary proof of the exact-step memory obstruction and support check |
| `result.json` | Structured summary of claim, prior results, verification, and open questions |
| `report.md` | Revision report, reproduction summary, and sources consulted |
| `theory_exact.py` | Weak-glass reference values, equilibrium transitions, and scalar closures |
| `step_certificate.py` | Exact rational/integer interval enclosures for the sharp-step supremum |
| `moment_tests.py` | Exact rational tests of Eqs. (16)–(19) on 15 manufactured response profiles |
| `analyze_pc005690.py` | Spline-quadrature postprocessor for traces and profiles |
| `tables.py` | Prints and checks all 33 numerical table rows in `solution.md` |
| `verify_revision.py` | Regression audit, $p=2$ marginal-stability checks, and pure $p=2$ benchmark |
| `dmfe_fast.cpp`, `dmfe_uniform.cpp` | Mapped-grid BDF2 and uniform-grid trapezoidal DMFE integrators |
| `cases.tsv`, `run_all.sh` | Run manifest and serial reproduction harness |
| `data/`, `data/README.md` | Archived traces, profiles, derived JSON summaries, and column documentation |

To verify all scalar checks, $p=2$ stability inequalities, exact rational certificates, moment tests, archived finite-time diagnostics, and all 33 table rows in `solution.md` without re-integrating:

```bash
bash run_all.sh --audit
```

See `data/README.md` for integration modes (`--smoke`, `--short`, `--case TAG`, `--key`, `--full`) and data conventions.
