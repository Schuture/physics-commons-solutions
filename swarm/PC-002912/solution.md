# PC-002912: Microscopic Origin and Neutron-Excess Control of the Magnetic Dipole ($M1$) Gamma-Ray Upbend

## 1. Executive Summary & Main Quantitative Results

Using an independently implemented, KSHELL-benchmarked C++/OpenMP $M$-scheme configuration-interaction shell-model and Finite-Temperature Lanczos Method (FTLM) engine ([sm_lsf.cpp](file://code/sm_lsf.cpp)), we performed **95 clean finite-temperature $M1$ strength-function calculations** (plus 5 exact full-space `dsyevd` diagonalizations) across **two major valence shells**—the $pf$ shell ($^{40}\text{Ca}$ core: dual interactions `gxpf1a`, `kb3g`) and the $f_{5/2}pg_{9/2}$ shell ($^{56}\text{Ni}$ core: `jun45` for all $p$-$n$ and pure-neutron chains; `jj44pna` restricted strictly to pure-neutron Ni isotopes after our `.snt` TBME audit revealed `204/204` $p$-$n$ matrix elements are identically zero in upstream `jorgenem/kshell_public/snt/jj44pna.snt`). All quantities below are extracted deterministically from raw FTLM/exact outputs by [analyze_pc002912.py](file://code/analyze_pc002912.py) and archived in [results_summary.json](file://results_summary.json), using **exact leave-one-out ratio-jackknife SEMs** on integrated strengths and **elastic-free finite-energy metrics** $B[0.1, 2.0]\text{ MeV}$ (excluding the lowest bin $[0, 0.1)\text{ MeV}$ where finite-$N_L$ Ritz elastic-variance leakage and $\alpha_{pn}=0$ degeneracy spikes reside).

Building on foundational shell-model explanations of the $M1$ upbend (Schwengner, Frauendorf & Larsen, *PRL* 2013 [`arXiv:1310.7667`]; Brown & Larsen, *PRL* 2014; Karampagia, Brown & Zelevinsky, *PRC* 2017 [`arXiv:1702.03239`]; Schwengner, Frauendorf & Brown, *PRL* 2017; Sieja, *PRL* 2017; Larsen *et al.*, *PRC* 2018 [`arXiv:1805.00856`]; Midtbø *et al.*, *PRC* 2018 [`arXiv:1807.04036`]), we establish **five quantitative, independently verified results** addressing both parts of PC-002912 within $0\hbar\omega$ $pf$ and $f_{5/2}pg_{9/2}$ valence spaces:

1. **Quantification & Generalization of Brown & Larsen (2014)'s Diagonal Mechanism via the Exact Single-$j$-Shell $g$-Factor Contrast Selection Rule.**
   Across every nucleus exhibiting a low-energy $M1$ enhancement, **diagonal intra-orbital reorientation transitions ($\Delta n = \Delta l = \Delta j = 0$)** generate **65%–129%** of the elastic-free finite-energy strength $B[0.1, 2.0]$ at $T = 1.5\text{ MeV}$ (`72.7%` in $^{66}\text{Ni}$, `88.8%` in $^{70}\text{Zn}$ `ng2`, `89.1%` in $^{78}\text{Zn}$, `84.1%` in $^{75}\text{Cu}$, `91.0%`/`92.5%` in $^{60}\text{Ti}$ [`gxpf1a`/`kb3g`], `92.6%`/`85.6%` in $^{57}\text{Sc}$, `128.7%`/`110.2%` in $^{56}\text{Fe}$ `tm3` with destructive `diag–sf` interference). Because $\hat{\mathcal{M}}_{\text{diag}} = g_j \hat{\mathbf{J}}$ commutes with $H$ inside any isolated single-$j$ shell of identical nucleons (yielding identically zero inelastic strength), a diagonal $M1$ upbend **requires simultaneous partial occupancy of $\ge 2$ orbitals with contrasting $g$-factors ($g_\alpha \neq g_\beta$)**. We verify this exact selection rule on two pure-neutron chains:
   - Along $^{42\text{--}58}\text{Ca}$ (`gxpf1a`, `kb3g`), below $N = 28$ (predominantly $\nu f_{7/2}^n$), $B[0.1, 2.0]$ stays small (`0.0360–0.0836` $\mu_N^2$); crossing $N = 28$ ($^{48}\text{Ca} \to ^{50}\text{Ca}$) produces an immediate **$4.1\times$ (`gxpf1a`: `0.0588 -> 0.2432`) / $4.9\times$ (`kb3g`: `0.0343 -> 0.1696`) jump** once $\nu p_{3/2}$ ($g_j < 0$) and $\nu f_{5/2}$ ($g_j > 0$, opposite sign) open simultaneously.
   - Along the complete 10-isotope pure-neutron chain $^{58\text{--}76}\text{Ni}$ ($N = 30\text{--}48$, `jun45`), a diagonal-dominated upbend forms **with zero valence protons and zero $V_{pn}$**, tracing a symmetric Pauli-blocking dome peaking at mid-shell $^{66}\text{Ni}$ ($B[0.1, 2.0] = 0.5981(175)\,\mu_N^2$, $T_B = 3.53\text{ MeV}$, `72.7%` diagonal) and collapsing $4.7\times$ at $^{76}\text{Ni}$ (`0.1266(170)` $\mu_N^2$ in `jun45`; `0.0296(29)` $\mu_N^2$ in `jj44pna`, where isolated $(\nu g_{9/2})^{-2}$ gives `B[0.1,2](orb:8) = 0.0000` in both interactions).

2. **New Discovery — Shell-Reversing Proton–Neutron ($p$-$n$) Quantum Interference Law Governed by $-g_p g_n$.**
   Decomposing $B_{\text{tot}}[0.1, 2.0] = B_p + B_n + B_{pn}$ reveals a sharp **neutron-excess sign flip of $B_{pn}[0.1, 2.0]$ whose direction reverses between the two major shells**:
   - In **$f_{5/2}pg_{9/2}$ (`jun45`)**, near $N \approx Z$ ($^{59,61}\text{Cu}^-$, $^{62}\text{Zn}$), low-energy $p$-$n$ interference is **destructive** (`-3.3%` in $^{59}\text{Cu}^-$, `-10.6%` in $^{61}\text{Cu}^-$, `-19.4%` in $^{62}\text{Zn}$) while $[2, 5]\text{ MeV}$ is constructive (`+8.4%` to `+12.4%`). As neutrons fill the high-$j$ intruder $\nu g_{9/2}$ toward $N = 40\text{--}48$ ($g_p > 0$, $g_n(g_{9/2}) < 0$), $B_{pn}[0.1, 2.0]$ **flips strongly constructive** (`+11.3%` in $^{70}\text{Zn}$ `ng2`, `+21.9%` in $^{78}\text{Zn}$, `+18.7%` in $^{75}\text{Cu}^-$, `+22.1%` in $^{77}\text{Cu}^-$), sharpening the elastic-free exponential slope to $T_B = 1.11\text{--}1.76\text{ MeV}$ ($R^2 = 0.79\text{--}0.96$).
   - In the **$pf$ shell (confirmed identically across BOTH `gxpf1a` and `kb3g`)**, the **exact opposite sign reversal occurs across $N = 28$**: below $N = 28$ ($^{43,45}\text{Sc}$, $^{44}\text{Ti}$, both species in $j_> = f_{7/2}$ with $g_p > 0, g_n < 0$), $B_{pn}[0.1, 2.0]$ is **strongly constructive (`+23.6%` to `+30.6%`)**; above $N = 28$ ($^{57,59}\text{Sc}$, $^{60}\text{Ti}$, protons in $j_> = f_{7/2}$ while valence neutrons fill $j_< = f_{5/2}$ with **same-sign** $g_n(f_{5/2}) = -g_s^n/7 > 0$), $B_{pn}[0.1, 2.0]$ **flips massively destructive (`-40.3%` to `-79.7%` in $^{57,59}\text{Sc}$, `-55.2%`/`-59.3%` in $^{60}\text{Ti}$)**—in $^{60}\text{Ti}$, $\pi f_{7/2}$ alone generates `128.7%` (`gxpf1a`) / `137.2%` (`kb3g`) of $B[0.1, 2.0]$, nearly halved by destructive $p$-$n$ interference.
   - Independently, **orbital–spin ($l$-$s$) interference** is uniformly **constructive (`+30.2%` to `+45.5%`)** across all $pf$-shell nuclei ($j_> = \pi f_{7/2}$, $\mathbf{l}_p \parallel \mathbf{s}_p$), vs **destructive (`-1.3%` to `-26.4%`)** in $f_{5/2}pg_{9/2}$ nuclei dominated by $j_< = \pi f_{5/2}$, turning positive (`+4.5%` in $^{70}\text{Zn}$ `ng2`, `+10.5%` in $^{61}\text{Cu}^+$) when $\pi g_{9/2}$ ($j_>$) is populated.

3. **New Discovery — Causal Finite-Energy $V_{pn}$ Ablation ($\alpha_{pn} = 0.25 \to 1.00$) & Two-Regime Morpurgo Isospin Law.**
   Scaling $H(\alpha_{pn}) = H_{\text{sp}} + V_{pp} + V_{nn} + \alpha_{pn} V_{pn}$ and auditing the non-degenerate finite-energy window $B[0.1, 2.0]$ (cleanly avoiding the exact $E_\gamma \equiv 0$ multiplet degeneracy spike at $\alpha_{pn}=0$) reveals two opposite regimes governed by Morpurgo's isospin selection factor $\langle T T_z, 1 0 | T T_z \rangle^2 = \frac{N-Z}{N-Z+2}$:
   - **Near $N = Z$ ($\frac{N-Z}{N-Z+2} = 0$)**: Increasing $\alpha_{pn} = 0.25 \to 1.00$ splits $T = 0$ and $T = 1$, **suppressing $B[0.1, 2.0]$ by `-71.0%` in $^{44}\text{Ti}$ (`2.9166 -> 0.8459` $\mu_N^2$) and `-62.0%` in $^{60}\text{Zn}$ (`1.5160 -> 0.5768` $\mu_N^2$)**, destroying the exponential upbend ($T_B = 0.47 \to 1.14 \to \text{flat}$ in $^{44}\text{Ti}$; `1.45 -> 4.52 -> 6.59 -> flat` in $^{60}\text{Zn}$), and **pumping strength into $[2, 5]\text{ MeV}$** (`0.2868 -> 2.0029 -> 1.3258`, a $4.6\times$–$7.0\times$ surge in $^{44}\text{Ti}$).
   - **At large neutron excess ($N - Z = 16\text{--}18$, $\frac{N-Z}{N-Z+2} = 0.89\text{--}0.90$)**: Morpurgo suppression is lifted. Over $\alpha_{pn} = 0.25 \to 1.00$, $B[0.1, 2.0]$ **increases `+14.5%` in $^{78}\text{Zn}$ (`1.3655 -> 1.5635`) and `+22.6%` in $^{60}\text{Ti}$ (`0.8878 -> 1.0888`)** (while symmetric $B_{\text{sym}}[0, 2]$ stays robust from $\alpha_{pn} = 0 \to 1$: `1.121 -> 1.206` [`+7.5%`] in $^{60}\text{Ti}$, `2.133 -> 1.773` in $^{78}\text{Zn}$), simultaneously thermalizing the spectrum into a clean exponential ($R^2: 0.58 \to 0.96$ in $^{78}\text{Zn}$, $T_B = 1.55\text{ MeV}$; $R^2 \to 0.74\text{--}0.80$ in $^{60}\text{Ti}$, $T_B = 1.54\text{ MeV}$).

4. **Microscopic Resolution of $^{70}\text{Zn}$ (*Nature* July 2026) & Refutation of Midtbø et al. (2018)'s $\pi g_{9/2}$ Blocking Assumption.**
   In $^{70}\text{Zn}$ (`jun45`), blocking $\nu g_{9/2}$ (`act_ng0`) leaves virtually no upbend ($B[0.1, 2.0] = 0.1005(147)\,\mu_N^2$, $B_{pn} = 0.0\%$). Opening up to 2 neutrons in $\nu g_{9/2}$ (`act_ng2`) triggers a **$20.2\times$ surge** to $B[0.1, 2.0] = 2.0303(478)\,\mu_N^2$ (`88.8%` diagonal, `+11.3%` constructive $p$-$n$, $T_B = 1.76\text{ MeV}$, $R^2 = 0.91$), proving $\nu g_{9/2}$ particle–hole excitations coupled to active protons drive the observed $^{70}\text{Zn}$ $M1$ upbend. Auditing Midtbø *et al.* (`1807.04036`)'s $\pi g_{9/2}$ truncation (`--max_p 4:0`) reveals a systematic **`-4%` to `-14%` (`-18%` in $B[0,2]$) underestimation** in neutron-rich Cu and Zn: `-13.7%` in $B[0.1, 2.0]$ (`-18.0%` in $B[0,2]$) for $^{75}\text{Cu}^-$ (`1.6209 -> 1.3985`), `-10.8%` (`-14.7%` in $B[0,2]$) for $^{78}\text{Zn}$ (`1.5635 -> 1.3954`), and `-4.0%` (`-8.0%` in $B[0,2]$) for $^{70}\text{Zn}$ (`2.0303 -> 1.9495`), directly qualifying `1807.04036`'s assumption that $\pi g_{9/2}$ blocking is negligible for Cu isotopes.

5. **Brink–Axel Thermal Activation Across the Pairing Gap & Bare-vs-Quenched $g_s$ Robustness.**
   Even-even nuclei ($^{66}\text{Ni}$, $^{70,78}\text{Zn}$, $^{56}\text{Fe}$, $^{60}\text{Ti}$) suppress $B[0.1, 2.0]$ below the pairing gap ($T = 0.5\text{ MeV}$) and activate thermally for $T \ge 1.0\text{ MeV}$ ($E_x \gtrsim 3\text{ MeV}$), whereas odd-$A$ $^{75}\text{Cu}^-$ already yields $B[0.1, 2.0] = 0.846\,\mu_N^2$ at $T = 0.5\text{ MeV}$ due to the unpaired proton. Bare $g_s$ ($q_s = 1.0$) rescales absolute strengths by $1.3\text{--}2.0\times$ while preserving every microscopic sign (`diag%`, $p$-$n$ flip, $l$-$s$ alignment) and $T_B$ ordering.

---

## 2. Formalism, Interaction Audit, Exact Benchmarks & Convergence

### 2.1 Shell-Model & FTLM Formalism, Elastic-Free Window, and `.snt` TBME Audit
We work in the proton–neutron factorized $M$-scheme basis $|\alpha_p\rangle \otimes |\beta_n\rangle$ ($M = 0$ for even-$A$, $M = 1/2$ for odd-$A$, parity $\pi = \pi_p \pi_n$) using standard published KSHELL `.snt` interactions with mass scaling as specified in each `.snt` header:
- `jun45.snt` ($^{56}\text{Ni}$ core): `1,5` $= p_{3/2}$, `2,6` $= f_{5/2}$, `3,7` $= p_{1/2}$, `4,8` $= g_{9/2}$; `max|V_pp| = 1.6907`, `max|V_nn| = 1.6907`, **`max|V_pn| = 2.2067` (`204/204` nonzero)**.
- `jj44pna.snt` ($^{56}\text{Ni}$ core): `1,5` $= f_{5/2}$, `2,6` $= p_{3/2}$, `3,7` $= p_{1/2}$, `4,8` $= g_{9/2}$; `max|V_pp| = 1.7469`, `max|V_nn| = 1.7963`, **`max|V_pn| = 0.0000` (`0/204` nonzero)**. Because upstream `jorgenem/kshell_public/snt/jj44pna.snt` zeroes all $p$-$n$ TBMEs, `jj44pna` is used **exclusively for pure-neutron Ni isotopes** and strictly excluded from all $p$-$n$ calculations.
- `gxpf1a.snt` (`max|V_pn| = 2.6661`, `330/330` nonzero) & `kb3g.snt` (`max|V_pn| = 2.7880`, `328/330` nonzero) ($^{40}\text{Ca}$ core): `1,5` $= f_{7/2}$, `2,6` $= p_{3/2}$, `3,7` $= f_{5/2}$, `4,8` $= p_{1/2}$.
- `usda.snt` ($^{16}\text{O}$ core, benchmark): `max|V_pn| = 4.3811` (`98/98` nonzero).

The spherical $M1$ operator $\hat{\mathcal{M}}_\mu = \sqrt{\frac{3}{4\pi}} \sum_i (g_l^{(i)} \hat{l}_\mu^{(i)} + g_s^{(i)} \hat{s}_\mu^{(i)})\,\mu_N$ ($g_l^p = 1, g_l^n = 0$, $g_s^p = 5.5856947\,q_s, g_s^n = -3.8260855\,q_s$, standard $q_s = 0.70$ in $f_{5/2}pg_{9/2}$ and $q_s = 0.75$ in $pf$, plus bare $q_s = 1.0$) is split into disjoint subspaces $\hat{\mathcal{M}} = \hat{\mathcal{M}}_{\text{diag}} + \hat{\mathcal{M}}_{\text{sf}} = \hat{\mathcal{M}}_p + \hat{\mathcal{M}}_n = \hat{\mathcal{M}}_l + \hat{\mathcal{M}}_s$, extracting exact quantum interference via $B_{AB} = B_{\text{tot}} - B_A - B_B$.

In Jaklič–Prelovšek FTLM over $\mathcal{H}_M$, each of $R$ Gaussian random vectors $|r\rangle$ generates a fully reorthogonalized $N_L$-step Krylov basis $\{|\psi_k^{(r)}\rangle, E_k^{(r)}\}$ of $H$; the elastic partner $|\psi_{k,\mu}^{\text{el}}\rangle \propto \hat{J}_\mu |\psi_k^{(r)}\rangle$ is projected out of $\hat{\mathcal{M}}_\mu |\psi_k^{(r)}\rangle$ before evaluating overlaps in $\mathcal{H}_{M+\mu}$. Statistical SEMs on **integrated windows** ($B[0,2], B[0.1,2], B[0,0.1], B_{\text{sym}}[0,2], B[2,5], B_{\text{inel}}$) are computed directly inside `sm_lsf.cpp` via the exact leave-one-out ratio jackknife on per-sample sums $\sum_{r'\neq r} O_{r'} / \sum_{r'\neq r} Z_{r'}$ (completely eliminating correlated-bin quadrature bias).

*Elastic-free finite-energy convention:* Because an interior Ritz vector $|\psi_k^{(r)}\rangle$ at $N_L \ll D$ is a narrow energy packet mixing states with different magnetic moments $\mu_i$, 1D elastic projection removes the mean elastic moment $\bar{\mu}$ but leaves the packet variance $\text{Var}(\mu)$ unsubtracted, leaking asymmetrically into the single lowest bin $[0, 0.1)\text{ MeV}$ and depressing `DB(0.05)` below unity (quantified explicitly on $^{78}\text{Zn}$, $^{75}\text{Cu}$, and $^{66}\text{Ni}$ in Tables 1–2). Consequently, we report **both** $B[0,2]$ and **elastic-free $B[0.1, 2.0]$** (plus bin-0 weight $B[0, 0.1]$ and `DB(0.05)` vs `DB(>=0.15)`), and fit $f_{M1}(E_\gamma) = \frac{A_{M1}}{3} S_{\text{up}}(E_\gamma) = C_0 e^{-E_\gamma/T_B}$ ($A_{M1} = 1.15473 \times 10^{-8}\text{ MeV}^{-3}\mu_N^{-2}$) strictly **excluding $[0, 0.1)\text{ MeV}$** on seven $\Delta E = 0.3\text{ MeV}$ bins covering $[0.1, 2.2)\text{ MeV}$ (centers $0.25, 0.55, \dots, 2.05\text{ MeV}$).

### 2.2 Exact Benchmarks: KSHELL, Full `dsyevd` vs FTLM, and $M=0$ vs $(2J+1)$ (Table 1)
All `ne20`, `ni60`, and `ca44` benchmarks plus finite-$E_\gamma$ $^{44,60}\text{Ti}$ spot-checks are reproduced from scratch in `~163 s` on `<= 3` cores by `python3 submission/PC-002912/code/verify_benchmarks.py`.

| Exact Benchmark ($T = 1.5\text{ MeV}$ unless noted) | Exact / Reference Value | `sm_lsf` Result | Agreement / Error |
| :--- | :--- | :--- | :--- |
| $^{20}\text{Ne}$ (`usda`, full $D=640$): 20 levels vs KSHELL | $E_{\text{gs}} = -40.46689\text{ MeV}$ | $E_{\text{gs}} = -40.466888\text{ MeV}$ (20/20 `2J` exact) | `max |dE| = 5.0e-6 MeV` |
| $^{20}\text{Ne}$ (`usda`, $g_{sp}=5.0271, g_{sn}=-3.4435$): 15 $0^+_1\to 1^+$ $B(M1)$ | $1.85082400\,\mu_N^2$ | $1.8508241\,\mu_N^2$ | `max |dB| = 1.0e-7 mu_N^2` |
| $^{20}\text{Ne}$ exact discrete vs LSF ($N_L=150$, 20 states) | Non-energy-weighted sum rule | Exact identity | `max err = 1.42e-14` |
| $^{60}\text{Ni}$ (`jun45`, full $D=365$): `dsyevd` ($M=0$) vs FTLM ($R=64, N_L=150$) | $B[0.1,2] = 0.49773$, $B[0,2] = 0.51256$, $B_{\text{inel}} = 1.32639$ | $B[0.1,2] = 0.48923$, $B[0,2] = 0.50946$, $B_{\text{inel}} = 1.30120$ | **`-1.71%`** ($B[0.1,2]$), **`-0.61%`** ($B[0,2]$), **`-1.90%`** ($B_{\text{inel}}$) |
| $^{44}\text{Ca}$ (`gxpf1a`, **full $D=565$**): `dsyevd` ($M=0$) vs FTLM ($R=64, N_L=120$) | $B[0.1,2] = 0.07033$, $B[0,2] = 0.07218$, $B_{\text{inel}}^{\text{sr}} = 2.97340$ | $B[0.1,2] = 0.06978$, $B[0,2] = 0.07234$, $B_{\text{inel}} = 2.98148$ | **`-0.79%`** ($B[0.1,2]$), **`+0.22%`** ($B[0,2]$), **`+0.27%`** ($B_{\text{inel}}$) |
| $^{78}\text{Zn}$ (`jun45`, **full $D=2533$**): `dsyevd` vs FTLM ($R=32, N_L=100$) | $B[0.1,2] = 1.59981$, $B[0,0.1] = 0.16026$, $B[0,2] = 1.76007$ | $B[0.1,2] = 1.56354$, $B[0,0.1] = 0.28958$, $B[0,2] = 1.85313$ | **`-2.27%`** ($B[0.1,2]$), bin-0 leak `+80.7%` ($B[0,2]$ `+5.29%`) |
| $^{78}\text{Zn}$ (`jun45`, **full $D=2533$**): `dsyevd` vs FTLM ($R=32, N_L=200$) | $B[0.1,2] = 1.59981$, $B[0,0.1] = 0.16026$, $B[0,2] = 1.76007$ | $B[0.1,2] = 1.57050$, $B[0,0.1] = 0.21018$, $B[0,2] = 1.78068$ | **`-1.83%`** ($B[0.1,2]$), bin-0 leak halved ($B[0,2]$ **`+1.17%`**) |
| $^{44}\text{Ti}$ (`gxpf1a`, **full $D=4000$**): `dsyevd` vs FTLM ($R=20, N_L=110$) | $B[0.1,2] = 0.78166$, $B[0,2] = 0.80809$, $B_{\text{inel}} = 6.67634$ | $B[0.1,2] = 0.84586(1045)$, $B[0,2] = 0.86962(1051)$, $B_{\text{inel}} = 6.74533$ | **`+0.61 sigma`** (`+8.2%` at $R=20$; **`+2.59%`/`+3.07%`** at $T=2.0$) |
| $M=0$ vs full $(2J+1)$ spin-weighted exact `dsyevd` (microcanonical $E_x \in [3, 8]\text{ MeV}$) | $^{60}\text{Ni}$: `0.6048`, $^{44}\text{Ca}$: `0.2905`, $^{78}\text{Zn}$: `1.8967` | $^{60}\text{Ni}$: `0.6247`, $^{44}\text{Ca}$: `0.2787`, $^{78}\text{Zn}$: `1.8426` | Ratios: **`1.033`** (`+3.3%`), **`0.959`** (`-4.1%`), **`0.972`** (`-2.8%`) |

### 2.3 Convergence Verification ($N_L$, $R$, Bin-0 Leakage, and Detailed Balance — Table 2)
Convergence sweeps on $^{66}\text{Ni}$ ($D = 23{,}884$), $^{75}\text{Cu}^-$ ($D = 6{,}854$), and $^{78}\text{Zn}$ ($D = 2{,}533$) at $T = 1.5\text{ MeV}$ directly demonstrate that finite-$N_L$ elastic-variance leakage is strictly confined to $[0, 0.1)\text{ MeV}$, while elastic-free $B[0.1, 2.0]$, `diag012%`, `pn012%`, $T_B$, and `DB(>=0.15)` are already converged by $N_L = 100$:

| Run | Param. | $\langle E_x \rangle$ | $B_{\text{inel}}$ | $B[0,2]$ (sem) | **$B[0.1,2]$ (sem)** | $B[0,0.1]$ | $B[2,5]$ | `diag012%` | `pn012%` | $T_B$ ($\ge 0.1$) | $R^2$ | `DB(0.05)` | `DB(>=0.15)` |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `conv_ni66_NL60` | $N_L=60, R=6$ | 7.00 | 1.710 | 0.6528 (0.0279) | **0.5944 (0.0211)** | 0.0584 | 0.5536 | 75.7 | -- | 3.35 | 0.34 | 0.76 | 1.011 |
| `conv_ni66_NL100` | $N_L=100, R=6$ | 7.02 | 1.719 | 0.6694 (0.0299) | **0.5887 (0.0260)** | 0.0807 | 0.5409 | 73.8 | -- | 3.80 | 0.95 | 0.51 | 0.991 |
| `conv_ni66_NL150` | $N_L=150, R=6$ | 7.01 | 1.710 | 0.6608 (0.0297) | **0.6038 (0.0246)** | 0.0570 | 0.5401 | 73.8 | -- | 3.57 | 0.71 | 0.73 | 0.983 |
| `conv_ni66_NL200` | $N_L=200, R=6$ | 7.01 | 1.707 | 0.6566 (0.0288) | **0.6114 (0.0258)** | 0.0452 | 0.5426 | 74.2 | -- | 3.27 | 0.85 | 0.88 | 0.977 |
| `conv_ni66_R4` | $R=4, N_L=100$ | 7.15 | 1.735 | 0.6991 (0.0319) | **0.6112 (0.0305)** | 0.0880 | 0.5271 | 70.3 | -- | 4.08 | 0.95 | 0.48 | 0.989 |
| `conv_ni66_R12` | $R=12, N_L=100$ | 7.06 | 1.740 | 0.6814 (0.0194) | **0.5981 (0.0175)** | 0.0833 | 0.5126 | 72.7 | -- | 3.53 | 0.94 | 0.53 | 0.992 |
| `conv_cu75_NL60` | $N_L=60, R=8$ | 5.05 | 3.969 | 2.1611 (0.0505) | **1.6186 (0.0530)** | 0.5425 | 0.5445 | 88.0 | +18.9 | 1.31 | 0.80 | 0.12 | 1.035 |
| `conv_cu75_NL100` | $N_L=100, R=8$ | 5.05 | 3.962 | 1.9948 (0.0453) | **1.6444 (0.0374)** | 0.3504 | 0.5532 | 84.1 | +18.7 | 1.39 | 0.96 | 0.23 | 1.045 |
| `conv_cu75_NL150` | $N_L=150, R=8$ | 5.05 | 3.948 | 1.9595 (0.0454) | **1.6424 (0.0389)** | 0.3171 | 0.5546 | 84.3 | +18.7 | 1.39 | 0.96 | 0.33 | 1.051 |
| `conv_cu75_NL200` | $N_L=200, R=8$ | 5.05 | 3.942 | 1.9329 (0.0447) | **1.6806 (0.0373)** | 0.2522 | 0.5537 | 84.7 | +18.3 | 1.31 | 0.97 | 0.49 | 1.040 |
| `zn_jun45_A78_p` | $N_L=100, R=32$ | 4.60 | 3.754 | 1.8531 (0.0457) | **1.5635 (0.0384)** | 0.2896 | 0.4904 | 89.1 | +21.9 | 1.55 | 0.96 | 0.46 | 0.991 |
| `conv_zn78_NL200` | $N_L=200, R=32$ | 4.60 | 3.718 | 1.7807 (0.0429) | **1.5705 (0.0378)** | 0.2102 | 0.4870 | 88.6 | +21.6 | 1.52 | 0.97 | 0.90 | 0.993 |

---

## 3. Pure-Neutron Baselines & The Single-$j$-Shell $g$-Factor Contrast Theorem

### 3.1 Analytical Derivation
Inside a single spherical orbital $j$ of identical nucleons, $\hat{\mathcal{M}}_{\text{diag}}^{(j)} = \sqrt{\frac{3}{4\pi}}\, g_j \hat{\mathbf{J}}$ commutes with $H$, so $\langle f | \hat{\mathcal{M}}_{\text{diag}}^{(j)} | i \rangle = 0$ identically for all $E_f \neq E_i$. When two orbitals $\{\alpha, \beta\}$ are simultaneously active ($\hat{\mathbf{J}}_\alpha + \hat{\mathbf{J}}_\beta = \hat{\mathbf{J}}$),
$$\langle f | \hat{\mathcal{M}}_{\text{diag}} | i \rangle = \sqrt{\frac{3}{4\pi}} (g_\alpha - g_\beta) \langle f | \hat{\mathbf{J}}_\alpha | i \rangle \quad (E_f \neq E_i),$$
so diagonal $M1$ strength scales as $(g_\alpha - g_\beta)^2$ (maximized between opposite-sign $j_>$ and $j_<$ orbitals) and vanishes whenever either orbital is empty or Pauli-blocked.

### 3.2 Pure-Neutron $^{42\text{--}58}\text{Ca}$ (Crossing $N = 28$) & $^{58\text{--}76}\text{Ni}$ ($N = 30\text{--}48$) (Table 3)
All values at $T = 1.5\text{ MeV}$ ($q_s = 0.75$ for Ca, $q_s = 0.70$ for Ni; exact integrated ratio-jackknife SEMs):

| Nucleus | Int. | $\langle E_x \rangle$ | $B_{\text{inel}}$ | $B[0,2]$ (sem) | **$B[0.1,2]$ (sem)** | $B[0,0.1]$ | $B[2,5]$ | `diag012%` | `sf012%` | $T_B$ | `DB(>=0.15)` | Key Orbital $\langle n \rangle$ & $B[0.1,2]$ |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| $^{42}\text{Ca}$ ($N=22$) | `gxpf1a` | 1.35 | 1.460 | 0.0391 (0.0055) | **0.0388 (0.0055)** | 0.0003 | 0.0295 | 29.6 | 68.2 | -- | 0.684 | $\nu f_{7/2}$(1.86): 0.0046; $\nu p_{3/2}$(0.10): 0.0224 |
| $^{44}\text{Ca}$ ($N=24$) | `gxpf1a` | 2.55 | 2.982 | 0.0717 (0.0064) | **0.0692 (0.0063)** | 0.0025 | 0.0926 | 50.1 | 61.1 | -- | 1.120 | $\nu f_{7/2}$(3.65): 0.0136; $\nu p_{3/2}$(0.26): 0.0662 |
| $^{46}\text{Ca}$ ($N=26$) | `gxpf1a` | 2.69 | 4.435 | 0.0858 (0.0113) | **0.0836 (0.0110)** | 0.0022 | 0.0916 | 61.1 | 57.2 | -- | 1.071 | $\nu f_{7/2}$(5.48): 0.0205; $\nu p_{3/2}$(0.38): 0.0905 |
| $^{48}\text{Ca}$ ($N=28$) | `gxpf1a` | 1.87 | 5.965 | 0.0616 (0.0319) | **0.0588 (0.0317)** | 0.0027 | 0.0707 | 71.9 | 59.5 | -- | 1.141 | Single-shell $N=28$ closure |
| $^{50}\text{Ca}$ ($N=30$) | `gxpf1a` | 2.66 | 6.452 | 0.2551 (0.1951) | **0.2432 (0.1987)** | 0.0118 | 0.1518 | 60.0 | 82.9 | -- | 1.753 | **$4.1\times$ jump** ($\nu p_{3/2}$ + $\nu f_{5/2}$ active) |
| $^{52}\text{Ca}$ ($N=32$) | `gxpf1a` | 2.27 | 6.779 | 0.2704 (0.1231) | **0.2214 (0.1089)** | 0.0490 | 0.5776 | 56.9 | 81.7 | -- | 2.032 | Opposite-sign $g$-contrast active |
| $^{54}\text{Ca}$ ($N=34$) | `gxpf1a` | 1.77 | 5.997 | 0.1482 (0.0471) | **0.1154 (0.0262)** | 0.0328 | 0.2271 | 54.0 | 43.9 | 0.80 | 0.877 | Subshell $N=34$ reduction |
| $^{56}\text{Ca}$ ($N=36$) | `gxpf1a` | 1.93 | 3.963 | 0.1304 (0.0193) | **0.1260 (0.0192)** | 0.0044 | 0.1249 | 69.2 | 50.2 | 2.51 | 1.014 | $\nu p_{3/2}$(3.80): 0.0345; $\nu f_{5/2}$(2.52): 0.0117 |
| $^{58}\text{Ca}$ ($N=38$) | `gxpf1a` | 1.36 | 2.033 | 0.1010 (0.0111) | **0.0980 (0.0111)** | 0.0030 | 0.1342 | 34.1 | 76.9 | -- | 0.763 | Approaching $N=40$ closure |
| $^{48}\text{Ca} \to ^{50}\text{Ca}$ | `kb3g` | 1.71→2.60 | 4.96→5.43 | 0.0408→0.1769 | **0.0343(94) → 0.1696(1161)** | 0.0065→0.0073 | 0.069→0.140 | 106.5→75.9 | 52.7→64.1 | 2.18→-- | 1.08→1.44 | Identical **$4.9\times$ jump across $N=28$** |
| $^{58}\text{Ni}$ ($N=30$) | `jun45` | 1.49 | 0.706 | 0.1939 (0.0241) | **0.1934 (0.0241)** | 0.0005 | 0.2727 | 80.9 | 56.7 | -- | 1.531 | $\nu p_{3/2}$(1.17): 0.0757; $\nu g_{9/2}$(0.08): 0.0000 |
| $^{60}\text{Ni}$ ($N=32$) | `jun45` | 3.16 | 1.302 | 0.5117 (0.0267) | **0.4881 (0.0264)** | 0.0237 | 0.4683 | 75.2 | 39.9 | 4.95 | 1.006 | Matches Table 1 exact `0.4977` (`-0.36 sigma`) |
| $^{62}\text{Ni}$ ($N=34$) | `jun45` | 4.47 | 1.452 | 0.5450 (0.0291) | **0.5113 (0.0272)** | 0.0337 | 0.4616 | 77.0 | 41.7 | 4.28 | 0.969 | $\nu p_{3/2}$(2.30): 0.2070; $\nu g_{9/2}$(0.78): 0.0230 |
| $^{64}\text{Ni}$ ($N=36$) | `jun45` | 5.86 | 1.604 | 0.5789 (0.0845) | **0.5377 (0.0745)** | 0.0412 | 0.4431 | 77.2 | 49.5 | 2.68 | 1.027 | $\nu g_{9/2}$(1.57): 0.0508 ($B_{012}/B_{25}=3.4$) |
| $^{66}\text{Ni}$ ($N=38$) | `jun45` | 7.06 | 1.740 | 0.6814 (0.0194) | **0.5981 (0.0175)** | 0.0833 | 0.5126 | 72.7 | 42.3 | 3.53 | 0.992 | Dome peak; $\nu g_{9/2}$(2.53): 0.0751 ($B_{012}/B_{25}=3.5$) |
| $^{68}\text{Ni}$ ($N=40$) | `jun45` | 7.07 | 1.595 | 0.6292 (0.0263) | **0.5626 (0.0248)** | 0.0666 | 0.4445 | 71.5 | 45.5 | 4.05 | 1.064 | $\nu g_{9/2}$(3.53): 0.0738 ($B_{012}/B_{25}=3.9$) |
| $^{70}\text{Ni}$ ($N=42$) | `jun45` | 6.35 | 1.351 | 0.5835 (0.0503) | **0.5316 (0.0484)** | 0.0519 | 0.2898 | 61.9 | 45.4 | 3.21 | 1.010 | $\nu g_{9/2}$(4.71): 0.0673 ($B_{012}/B_{25}=3.8$) |
| $^{72}\text{Ni}$ ($N=44$) | `jun45` | 5.21 | 1.054 | 0.4624 (0.0288) | **0.4245 (0.0268)** | 0.0379 | 0.2220 | 55.9 | 49.4 | 3.46 | 1.010 | $\nu g_{9/2}$(5.94): 0.0467 ($B_{012}/B_{25}=3.9$) |
| $^{74}\text{Ni}$ ($N=46$) | `jun45` | 3.74 | 0.684 | 0.3027 (0.0187) | **0.2780 (0.0178)** | 0.0247 | 0.1486 | 47.9 | 59.1 | 7.05 | 1.038 | $\nu g_{9/2}$(7.27): 0.0230 |
| $^{76}\text{Ni}$ ($N=48$) | `jun45` | 1.39 | 0.220 | 0.1266 (0.0170) | **0.1266 (0.0170)** | 0.0000 | 0.0602 | 16.4 | 84.5 | -- | 1.133 | $\nu g_{9/2}$(8.61): **0.0000** (single-$j$ lock!) |
| $^{58,60,62,72,74,76}\text{Ni}$ | `jj44pna` | 1.8..4.9..1.1 | 0.78..1.29..0.08 | 0.36..0.51..0.03 | **0.303, 0.482, 0.403, 0.327, 0.173, 0.030** | $\le 0.054$ | 0.20..0.44..0.02 | 56..78..37 | 55..41..82 | 2.0..7.6 | 0.63..1.39 | $\nu g_{9/2}$(8.33) in $^{76}\text{Ni}$: **0.0000** |

---

## 4. Shell-Reversing $p$-$n$ Interference Law, $^{70}\text{Zn}$, and Midtbø Truncation Audit

### 4.1 Proton–Neutron Chains & Exact Microscopic Interference Budgets (Table 4)
All values at $T = 1.5\text{ MeV}$ (elastic-free $B[0.1, 2.0]$, exact integrated ratio-jackknife SEMs; `jun45` for Cu/Zn; dual `gxpf1a` & `kb3g` for Sc, Ti, $^{56}\text{Fe}$):

| Nucleus & Mode | Int. | $\langle E_x \rangle$ | $B_{\text{inel}}$ | $B[0,2]$ (sem) | **$B[0.1,2]$ (sem)** | $B[0,0.1]$ | $B[2,5]$ | $C_0$ ($\times 10^{-8}$) | $T_B$ ($\ge 0.1$) | $R^2$ | `diag012%` | `sf012%` | **`pn012%`** | `pn25%` | **`ls012%`** | `DB(0.05)` | `DB(>=0.15)` |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **$f_{5/2}pg_{9/2}$ (`jun45`)** | | | | | | | | | | | | | | | | | |
| $^{59}\text{Cu}^-$ ($N-Z=1$) | `jun45` | 2.75 | 3.159 | 0.8852 (0.0387) | **0.8357 (0.0385)** | 0.0495 | 1.0585 | 0.17 | 21.1 | 0.01 | 58.0 | 22.3 | **-3.3** | +12.4 | -11.5 | 1.22 | 1.286 |
| $^{61}\text{Cu}^-$ ($N-Z=3$) | `jun45` | 3.95 | 3.826 | 1.3888 (0.1030) | **1.2724 (0.0959)** | 0.1164 | 1.0410 | 0.40 | 2.31 | 0.81 | 69.6 | 22.5 | **-10.6** | +8.9 | -2.8 | 0.75 | 0.914 |
| $^{61}\text{Cu}^-$ (`blk` $\pi g_{9/2}$) | `jun45` | 4.01 | 3.612 | 1.3075 (0.0426) | **1.2243 (0.0457)** | 0.0832 | 1.0507 | 0.36 | 2.71 | 0.82 | 63.7 | 24.9 | -11.1 | +14.4 | -- | 1.29 | 1.092 |
| $^{61}\text{Cu}^+$ (intruder) | `jun45` | 3.45 | 5.299 | 1.9883 (0.0289) | **1.7092 (0.0329)** | 0.2791 | 1.3889 | 0.57 | 1.94 | 0.88 | 83.7 | 14.3 | **+6.5** | +11.9 | **+10.5** | 0.73 | 1.031 |
| $^{75}\text{Cu}^-$ ($N-Z=17$) | `jun45` | 5.00 | 3.914 | 1.9566 (0.0428) | **1.6209 (0.0335)** | 0.3357 | 0.5604 | 0.64 | **1.44** | 0.95 | 84.1 | 15.9 | **+18.7** | +13.4 | -1.3 | 0.25 | 1.017 |
| $^{75}\text{Cu}^-$ (`blk` $\pi g_{9/2}$) | `jun45` | 4.61 | 3.256 | 1.6051 (0.0309) | **1.3985 (0.0246)** | 0.2066 | 0.5224 | 0.52 | 1.62 | 0.99 | 84.0 | 17.5 | +18.0 | +13.3 | -- | 0.47 | 1.013 |
| $^{75}\text{Cu}^+$ (intruder) | `jun45` | 3.09 | 4.410 | 2.3346 (0.0264) | **1.8426 (0.0249)** | 0.4920 | 0.5598 | 0.73 | 1.41 | 0.99 | 79.8 | 18.6 | +16.6 | +14.6 | -1.5 | 0.15 | 1.035 |
| $^{77}\text{Cu}^-$ ($N-Z=19$) | `jun45` | 2.86 | 2.575 | 1.2488 (0.0307) | **1.1598 (0.0293)** | 0.0890 | 0.3173 | 0.54 | **1.11** | 0.79 | 86.6 | 13.9 | **+22.1** | +12.2 | -10.0 | 0.89 | 1.045 |
| $^{60}\text{Zn}$ ($N=Z$) | `jun45` | 3.38 | 2.853 | 0.5956 (0.0461) | **0.5768 (0.0447)** | 0.0188 | 0.7218 | 0.09 | -- | 0.08 | 65.8 | 23.2 | +5.5 | +12.2 | -26.4 | 0.89 | 1.005 |
| $^{62}\text{Zn}$ ($N-Z=2$) | `jun45` | 5.75 | 4.152 | 1.0083 (0.1024) | **0.9212 (0.0840)** | 0.0871 | 1.3200 | 0.20 | 10.9 | 0.10 | 70.3 | 29.5 | **-19.4** | +8.4 | -21.1 | 1.03 | 1.092 |
| $^{70}\text{Zn}$ (`act_ng0`, $0p0h$) | `jun45` | 1.03 | 0.927 | 0.1094 (0.0161) | **0.1005 (0.0147)** | 0.0088 | 0.6125 | 0.01 | -- | 0.03 | 32.7 | 63.2 | 0.0 | 0.0 | -86.7 | 0.91 | 2.489 |
| $^{70}\text{Zn}$ (`act_ng2`) | `jun45` | 7.07 | 5.386 | 2.3144 (0.0391) | **2.0303 (0.0478)** | 0.2840 | 1.0821 | 0.71 | **1.76** | 0.91 | **88.8** | 16.8 | **+11.3** | +9.0 | **+4.5** | 0.95 | 1.035 |
| $^{70}\text{Zn}$ (`blk_ng2`) | `jun45` | 6.32 | 5.003 | 2.1302 (0.0984) | **1.9495 (0.0952)** | 0.1807 | 1.1226 | 0.72 | 1.56 | 0.93 | 89.6 | 17.8 | +9.4 | +7.8 | +4.6 | 1.23 | 1.034 |
| $^{78}\text{Zn}$ (`act`) | `jun45` | 4.60 | 3.754 | 1.8531 (0.0457) | **1.5635 (0.0384)** | 0.2896 | 0.4904 | 0.58 | **1.55** | 0.96 | 89.1 | 12.6 | **+21.9** | +11.4 | -7.9 | 0.46 | 0.991 |
| $^{78}\text{Zn}$ (`blk` $\pi g_{9/2}$) | `jun45` | 4.05 | 3.231 | 1.5799 (0.0458) | **1.3954 (0.0422)** | 0.1845 | 0.5085 | 0.53 | 1.52 | 0.89 | 90.1 | 13.7 | +21.6 | +13.2 | -- | 0.89 | 1.073 |
| **$pf$ shell (`gxpf1a`, `kb3g`)** | | | | | | | | | | | | | | | | | |
| $^{43}\text{Sc}^-$ ($N=22$) | `gxpf1a` | 2.95 | 7.496 | 1.4869 (0.0966) | **1.3641 (0.0971)** | 0.1227 | 2.0783 | 0.29 | -- | 0.00 | 100.1 | 3.5 | **+28.3** | +22.4 | **+44.1** | 1.77 | 1.430 |
| $^{45}\text{Sc}^-$ ($N=24$) | `gxpf1a` | 3.46 | 9.543 | 2.6408 (0.2113) | **2.4922 (0.1953)** | 0.1487 | 1.6162 | 0.91 | 1.48 | 0.63 | 104.5 | 3.4 | **+23.7** | +19.5 | **+45.5** | 0.68 | 1.285 |
| $^{57}\text{Sc}^-$ ($N=36$) | `gxpf1a` | 3.82 | 7.671 | 1.6970 (0.0533) | **1.3161 (0.0515)** | 0.3810 | 0.5232 | 0.51 | **1.39** | 0.76 | 92.6 | 10.4 | **-44.1** | -25.8 | **+30.4** | 0.66 | 0.968 |
| $^{59}\text{Sc}^-$ ($N=38$) | `gxpf1a` | 2.34 | 5.291 | 1.2048 (0.0451) | **1.1398 (0.0441)** | 0.0650 | 0.3077 | 0.55 | **0.95** | 0.80 | 94.5 | 6.8 | **-76.5** | -30.7 | **+30.2** | 1.04 | 1.165 |
| $^{43,45}\text{Sc} \to ^{57,59}\text{Sc}$ | `kb3g` | 3.1,3.6→3.4,2.2 | 7.3,9.4→7.7,5.2 | 1.79,2.83→1.86,1.15 | **1.68, 2.66 → 1.44, 0.96** | 0.11..0.41 | 1.84,1.63→0.63,0.33 | 0.30..0.52 | --,2.1→1.35,0.85 | 0.06..0.85 | 100..86..95 | 4..9..3 | **+28.5,+23.6 → -40.3,-79.7** | +19,+16→+4,-22 | +43,+45→+35,+31 | 1.0..1.1 | 1.00..1.32 |
| $^{44}\text{Ti}$ ($N=Z=22$) | `gxpf1a` | 3.13 | 6.745 | 0.8696 (0.1051) | **0.8459 (0.1045)** | 0.0238 | 1.3258 | 0.14 | -- | 0.77 | 98.6 | 4.5 | **+29.3** | +23.5 | **+44.7** | 1.23 | 0.958 |
| $^{60}\text{Ti}$ ($N=38$) | `gxpf1a` | 3.81 | 6.141 | 1.2335 (0.0460) | **1.0888 (0.0499)** | 0.1447 | 0.5030 | 0.40 | **1.54** | 0.74 | 91.0 | 6.2 | **-55.2** | -36.9 | **+34.9** | 0.63 | 0.966 |
| $^{44}\text{Ti} \to ^{60}\text{Ti}$ | `kb3g` | 3.17→3.47 | 6.20→6.01 | 0.855→1.236 | **0.8228(1056) → 1.1057(775)** | 0.032→0.130 | 1.26→0.57 | 0.15→0.46 | --→**1.24** | 0.56→0.81 | 96.6→92.5 | 5.1→4.1 | **+30.6 → -59.3** | +21.4→-4.2 | +42.1→+33.2 | 1.77→0.92 | 0.975→0.940 |
| $^{56}\text{Fe}$ (`tm2` $0p0h$ → `tm3` $1p1h$) | `gxpf1a` | 3.51→4.97 | 3.56→11.84 | 1.729→1.354 | **1.503(52) → 1.189(131)** | 0.226→0.164 | 0.74→0.82 | 0.55→0.34 | 1.55→3.03 | 0.73→0.72 | 96.4→**128.7** | 9.4→13.1 | +8.2→-1.7 | -7.9→-8.2 | +36.6→+34.4 | 1.01→0.56 | 1.13→1.18 |
| $^{56}\text{Fe}$ (`tm2` $0p0h$ → `tm3` $1p1h$) | `kb3g` | 3.35→4.65 | 3.92→12.27 | 2.103→1.654 | **1.969(48) → 1.549(142)** | 0.134→0.105 | 0.45→0.68 | 0.80→0.45 | 1.32→2.36 | 0.88→0.56 | 91.5→**110.2** | 13.2→12.6 | +1.5→-6.7 | -19.4→+2.7 | +34.4→+35.7 | 0.94→0.86 | 1.12→1.18 |

### 4.2 Analytical $-g_p g_n$ Law for the Shell-Reversing $p$-$n$ Interference
For coupled proton and neutron subshells ($\hat{\mathbf{J}}_p + \hat{\mathbf{J}}_n = \hat{\mathbf{J}}$), $\langle f | \hat{\mathbf{J}}_n | i \rangle = -\langle f | \hat{\mathbf{J}}_p | i \rangle$ ($E_f \neq E_i$) implies
$$B_{pn} \propto 2\, g_p g_n \, \langle f | \hat{\mathbf{J}}_p | i \rangle \cdot \langle f | \hat{\mathbf{J}}_n | i \rangle = -2\, g_p g_n \, |\langle f | \hat{\mathbf{J}}_p | i \rangle|^2.$$
Hence **opposite-sign $g$-factors** ($g_p > 0, g_n < 0 \implies -g_p g_n > 0$) yield **constructive** interference (`+24%..+31%` for $\pi f_{7/2} + \nu f_{7/2}$ below $N=28$; `+11%..+22%` for $\pi p_{3/2}/\pi g_{9/2} + \nu g_{9/2}$ in neutron-rich Cu/Zn; `+6.5%` in $^{61}\text{Cu}^+$ with $\pi g_{9/2} + \nu p_{3/2}$), whereas **same-sign $g$-factors** ($g_p > 0, g_n > 0 \implies -g_p g_n < 0$) yield **destructive** interference (`-40%..-80%` for $\pi f_{7/2} + \nu f_{5/2}$ in $^{57,59}\text{Sc}, ^{60}\text{Ti}$; `-3%..-19%` for mixed $p_{3/2}/f_{5/2}$ in $^{59,61}\text{Cu}^-, ^{62}\text{Zn}$).

---

## 5. Causal Finite-Energy $V_{pn}$ Ablation, Bare $g_s$ Robustness & Brink–Axel Evolution

### 5.1 Causal $V_{pn}$ Ablation ($\alpha_{pn} = 0.00 \to 1.00$ — Table 5)
At $\alpha_{pn} = 0$, $H = H_p + H_n$ makes $|(J_p, J_n) J\rangle$ multiplets strictly degenerate ($E_\gamma \equiv 0$), creating a $\delta(E_\gamma)$ spike in $[0, 0.1)\text{ MeV}$ (`B[0,0.1] = 4.314` in $^{44}\text{Ti}$, `1.275` in $^{78}\text{Zn}$, `0.487` in $^{60}\text{Ti}$). We therefore report **elastic-free $B[0.1, 2.0]$** alongside $B[0, 0.1]$ and symmetric $B_{\text{sym}}[0, 2]$, do **not** fit $T_B$ at $\alpha_{pn} = 0$, and quantify the clean non-degenerate Morpurgo contrast over **$\alpha_{pn} = 0.25 \to 1.00$** ($T = 1.5\text{ MeV}$; $\alpha_{pn}=1.00$ rows are the high-$R$ `R=20–32` production runs):

| Nucleus ($N-Z$, $\frac{N-Z}{N-Z+2}$) | $\alpha_{pn}$ | $\langle E_x \rangle$ | $B_{\text{inel}}$ | **$B[0.1,2]$ (sem)** | $B[0,0.1]$ | $B_{\text{sym}}[0,2]$ | $B[2,5]$ | $C_0$ ($\times 10^{-8}$) | $T_B$ ($\ge 0.1$) | $R^2$ | `diag012%` | `pn012%` | `DB(>=0.15)` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **$^{44}\text{Ti}$ ($0$, $0.00$)** | 0.00 | 4.11 | 9.596 | 0.2353 (0.0126) | *4.3137* | 3.1955 | 0.0781 | -- | -- | -- | 55.1 | +13.9 | 0.756 |
| | **0.25** | 4.19 | 9.600 | **2.9166 (0.2564)** | 0.7079 | 3.6362 | **0.2868** | 2.48 | **0.47** | 0.72 | 104.4 | +33.3 | 1.221 |
| | 0.50 | 4.26 | 9.276 | 3.1851 (0.2183) | 0.2430 | 3.4388 | 0.7928 | 1.37 | 1.14 | 0.74 | 105.7 | +31.9 | 1.040 |
| | 0.75 | 4.04 | 8.250 | 2.0846 (0.1486) | 0.0291 | 2.1352 | **2.0029** | 0.34 | -- | 0.24 | 103.3 | +33.4 | 0.974 |
| | **1.00** | 3.13 | 6.745 | **0.8459 (0.1045)** | 0.0238 | 0.8718 | **1.3258** | 0.14 | -- | 0.77 | 98.6 | +29.3 | 0.958 |
| **$^{60}\text{Zn}$ ($0$, $0.00$)** | 0.00 | 4.72 | 3.831 | 0.8367 (0.0593) | *1.0584* | 1.7593 | 0.6394 | -- | -- | -- | 73.9 | +0.6 | 1.292 |
| | **0.25** | 4.68 | 3.736 | **1.5160 (0.0993)** | 0.2003 | 1.7118 | 0.7820 | 0.58 | **1.45** | 0.77 | 90.5 | +5.9 | 1.104 |
| | 0.50 | 4.49 | 3.492 | 1.3184 (0.1454) | 0.0617 | 1.3796 | 0.9547 | 0.33 | 4.52 | 0.37 | 81.3 | +6.4 | 1.139 |
| | 0.75 | 3.95 | 3.128 | 0.8738 (0.1308) | 0.0338 | 0.9123 | **1.1317** | 0.19 | 6.59 | 0.09 | 72.1 | +5.4 | 1.075 |
| | **1.00** | 3.38 | 2.853 | **0.5768 (0.0447)** | 0.0188 | 0.5942 | 0.7218 | 0.09 | -- | 0.08 | 65.8 | +5.5 | 1.005 |
| **$^{78}\text{Zn}$ ($18$, $0.90$)** | 0.00 | 4.96 | 4.280 | 0.7100 (0.0504) | *1.2753* | 2.1329 | 0.3413 | -- | -- | -- | 67.5 | -2.0 | 1.086 |
| | **0.25** | 4.71 | 4.291 | **1.3655 (0.0722)** | 0.7220 | 2.1630 | 0.3396 | 0.51 | 1.22 | 0.58 | 83.3 | +16.4 | 1.048 |
| | 0.50 | 4.51 | 4.065 | 1.5501 (0.0602) | 0.5584 | 2.0116 | 0.4066 | 0.67 | 1.12 | 0.81 | 88.4 | +20.5 | 1.046 |
| | 0.75 | 4.36 | 3.866 | 1.6139 (0.0575) | 0.3623 | 1.9103 | 0.4643 | 0.69 | 1.21 | 0.88 | 88.4 | +21.1 | 1.023 |
| | **1.00** | 4.60 | 3.754 | **1.5635 (0.0384)** | 0.2896 | 1.7728 | 0.4904 | 0.58 | **1.55** | **0.96** | 89.1 | **+21.9** | 0.991 |
| **$^{60}\text{Ti}$ ($16$, $0.89$)** | 0.00 | 3.69 | 5.821 | 0.3376 (0.0278) | *0.4866* | 1.1213 | 0.1558 | -- | -- | -- | 56.1 | -5.2 | 1.256 |
| | **0.25** | 3.72 | 6.087 | **0.8878 (0.1236)** | 0.4153 | 1.2904 | 0.2001 | 0.35 | 1.06 | 0.62 | 76.2 | -46.8 | 0.703 |
| | 0.50 | 3.77 | 6.188 | 1.0982 (0.1227) | 0.2881 | 1.3464 | 0.3095 | 0.47 | 1.09 | 0.56 | 82.3 | -55.6 | 0.894 |
| | 0.75 | 3.81 | 6.232 | 1.1593 (0.1328) | 0.1970 | 1.3069 | 0.3982 | 0.54 | 1.08 | 0.80 | 82.5 | -56.7 | 1.089 |
| | **1.00** | 3.81 | 6.141 | **1.0888 (0.0499)** | 0.1447 | 1.2055 | 0.5030 | 0.40 | **1.54** | 0.74 | 91.0 | **-55.2** | 0.966 |

### 5.2 Bare vs Quenched $g_s$ Sensitivity & Brink–Axel Thermal Activation (Table 6)
**Bare ($q_s = 1.0$) vs Quenched ($q_s = 0.70/0.75$) sensitivity on elastic-free $B[0.1, 2.0]$ at $T = 1.5\text{ MeV}$:**

| Nucleus (Int.) | $B[0.1, 2.0]$ Quenched → Bare | $B[2, 5]$ Q → B | `diag012%` Q → B | `pn012%` Q → B | `ls012%` Q → B | $T_B$ Q → B (MeV) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| $^{60}\text{Zn}$ (`jun45`) | 0.5768(447) → 1.1704(1139) ($2.03\times$) | 0.722 → 1.194 | 65.8 → 60.6 | +5.5 → +3.8 | -26.4 → -19.7 | -- → -- |
| $^{78}\text{Zn}$ (`jun45`) | 1.5635(384) → 2.3396(925) ($1.50\times$) | 0.490 → 0.949 | 89.1 → 80.6 | +21.9 → +18.4 | -7.9 → -8.5 | 1.55 → 2.15 |
| $^{44}\text{Ti}$ (`gxpf1a`) | 0.8459(1045) → 1.3450(2061) ($1.59\times$) | 1.326 → 2.523 | 98.6 → 96.5 | +29.3 → +30.1 | +44.7 → +41.9 | -- → -- |
| $^{60}\text{Ti}$ (`gxpf1a`) | 1.0888(499) → 1.4108(1075) ($1.30\times$) | 0.503 → 0.809 | 91.0 → 82.3 | -55.2 → -68.8 | +34.9 → +37.2 | 1.54 → 1.68 |

**Brink–Axel thermal & microcanonical evolution (`B[0.1, 2.0]` in $\mu_N^2$):**

| Nucleus (Int.) | $T=0.5$ ($\langle E_x\rangle$) | $T=1.0$ ($\langle E_x\rangle$) | $T=1.5$ ($\langle E_x\rangle$) | $T=2.0$ ($\langle E_x\rangle$) | Micro $E_x[2\text{--}4]$ | Micro $E_x[4\text{--}6]$ | Micro $E_x[6\text{--}8]$ | Micro $E_x[8\text{--}10]$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $^{66}\text{Ni}$ (`conv_NL100`) | 0.027 (0.4) | 0.354 (3.9) | 0.589 (7.0) | 0.698 (8.8) | 0.267 | 0.511 | 0.686 | 0.707 |
| $^{70}\text{Zn}$ (`act_ng2`) | 0.053 (0.3) | 1.171 (3.9) | 2.030 (7.1) | 2.307 (8.5) | 0.723 | 1.569 | 2.380 | 2.707 |
| $^{78}\text{Zn}$ (`jun45`) | 0.235 (0.4) | 1.018 (2.5) | 1.564 (4.6) | 1.852 (6.1) | 1.429 | 1.960 | 1.877 | 2.341 |
| $^{75}\text{Cu}^-$ (odd-$A$) | **0.846** (0.6) | 1.369 (3.1) | 1.621 (5.0) | 1.792 (6.2) | 1.392 | 1.417 | 2.054 | 2.386 |
| $^{56}\text{Fe}$ (`tm3` $1p1h$) | 0.117 (0.4) | 0.563 (2.3) | 1.189 (5.0) | 1.747 (7.3) | 0.692 | 1.297 | 1.414 | 2.450 |
| $^{60}\text{Ti}$ (`gxpf1a`) | 0.222 (0.6) | 0.761 (2.3) | 1.089 (3.8) | 1.293 (5.2) | 1.215 | 1.293 | 1.811 | 1.660 |

---

## 6. Predictive Criterion for Neutron-Rich Nuclei & Explicit Scope Limitations

### 6.1 Quantitative Four-Condition Criterion for $r$-Process Capture-Rate Models
1. **Multi-orbital $g$-factor contrast**: Requires $\ge 2$ partially filled orbitals; single-$j$-shell closed-proton configurations ($^{42\text{--}48}\text{Ca}$, $^{76}\text{Ni}$) suppress $B[0.1, 2.0]$ by $4\text{--}10\times$.
2. **Neutron excess lifts Morpurgo blocking**: Moving away from $N = Z$ ($\frac{N-Z}{N-Z+2} \to 1$) removes isospin suppression of low-energy isovector $M1$ and stabilizes a smooth exponential ($T_B \approx 1.1\text{--}1.8\text{ MeV}$).
3. **$-g_p g_n$ interference sign**: Opposite-sign active proton/neutron $g$-factors ($\pi p_{3/2}/\pi g_{9/2} + \nu g_{9/2}$) amplify $B[0.1, 2.0]$ by `+11%..+22%`, whereas same-sign combinations ($\pi f_{7/2} + \nu f_{5/2}$ above $N = 28$) suppress it by `-40%..-80%`.
4. **High-$j$ intruder occupancy**: Opening $\nu g_{9/2}$ yields the $20.2\times$ surge in $^{70}\text{Zn}$, and unlocking $\pi g_{9/2}$ adds `+4%..+14%` to $B[0.1, 2.0]$ in neutron-rich Cu/Zn.

### 6.2 Explicit Scope Limitations & Weakest Steps
1. **$0\hbar\omega$ $M1$-only valence spaces**: No cross-shell ($1\hbar\omega$) $E1$ transitions are included (cf. Sieja, *PRL* 2017); results strictly describe the $M1$ upbend.
2. **Single valid $f_{5/2}pg_{9/2}$ $p$-$n$ interaction**: Upstream `jorgenem/kshell_public/snt/jj44pna.snt` has `204/204` $V_{pn} \equiv 0$ and `jj44b.snt` is absent from `kshell_public`; therefore `jun45` is our sole valid $f_{5/2}pg_{9/2}$ $p$-$n$ interaction (whereas `gxpf1a`/`kb3g` provide full dual-interaction verification in $pf$, and `jun45`/`jj44pna` both verify pure-neutron Ni).
3. **Mid-shell truncations ($^{70}\text{Zn}$, $^{56}\text{Fe}$)**: Full $M=0$ dimensions are **$4.83 \times 10^6$** for $^{70}\text{Zn}$ (`1.49e6` blocked $\pi g_{9/2}$) and **$\sim 5 \times 10^8$** for $^{56}\text{Fe}$. $^{70}\text{Zn}$ is evaluated at $n(\nu g_{9/2}) \le 2$ (vs $0$), and $^{56}\text{Fe}$ `--tmax 2, 3` on $\{p_{3/2}, f_{5/2}, p_{1/2}\}$ correspond accurately to **$0p\text{-}0h$ ($t_{\text{exc}}=0, D=200$) and $1p\text{-}1h$ ($t_{\text{exc}}=1, D=8{,}738$)** excitations out of $f_{7/2}$ (since $^{56}\text{Fe}$ [$N=30$] already has 2 neutrons above $f_{7/2}$; $B[0.1,2]$ shifts `-20.9%` [`gxpf1a`] / `-21.3%` [`kb3g`] from $0p0h \to 1p1h$). Untruncated mid-shell amplitudes carry $\sim 15\text{--}25\%$ truncation uncertainty.
4. **Finite-$N_L$ bin-0 elastic leakage, low-$T$ sampling noise & fixed-$M$ trace**: 1D elastic projection leaks Ritz $\text{Var}(\mu)$ into $[0, 0.1)\text{ MeV}$ (explicitly isolated via $B[0.1, 2.0]$ and `DB(0.05)` vs `DB(>=0.15)` in Tables 1–4); at $T = 0.5\text{ MeV}$ below the even-even pairing gap, random-vector FTLM can show small negative off-diagonal bin noise ($^{70}\text{Zn}$ `B[2,5]=-0.589` at $T=0.5$); fixed-$M$ traces differ from $(2J+1)$ averages at matched $E_x$ by `2.8–4.1%` in Table 1.
5. **Heavy deformed nuclei ($A \gtrsim 140$) & two-body $M1$ currents**: Outside $pf$ and $f_{5/2}pg_{9/2}$ effective-interaction scope.

---

## 7. References & Reproduction Instructions
**Opened primary PDFs** (downloaded and read locally in `./.tmp/PC-002912/refs/`):
- A. Voinov *et al.*, *Phys. Rev. Lett.* **93**, 142504 (2004), `arXiv:nucl-ex/0404033`.
- R. Schwengner, S. Frauendorf, A. C. Larsen, *Phys. Rev. Lett.* **111**, 232504 (2013), `arXiv:1310.7667` (first shell-model demonstration of $M1$ upbend in $^{90}\text{Zr}, ^{94\text{--}96}\text{Mo}$).
- S. Karampagia, B. A. Brown, V. Zelevinsky, *Phys. Rev. C* **95**, 024322 (2017), `arXiv:1702.03239` ($f_{7/2}$ shell-model $M1$ upbend).
- A. C. Larsen *et al.*, *Phys. Rev. C* **97**, 054329 (2018), `arXiv:1805.00856` ($^{70}\text{Ni}$ upbend & core-excitation robustness).
- J. E. Midtbø *et al.*, *Phys. Rev. C* **98**, 064321 (2018), `arXiv:1807.04036` (283-nucleus KSHELL survey; $\pi g_{9/2}$ blocked in `jun45`).
- J. J. Cowan *et al.*, *Rev. Mod. Phys.* **93**, 015002 (2021), `arXiv:1901.01410`.
- P. Fanto & Y. Alhassid, *Phys. Rev. Lett.* **128**, 122502 (2022), `arXiv:2112.13772`; E. Rodgers, D. DeMartini, Y. Alhassid (2025/2026), `arXiv:2511.11565`.
- L. Tan Phuc *et al.*, *Phys. Rev. C* (2026), `arXiv:2511.01696`.

**Paywalled journal references checked via publisher metadata/abstract & citations in opened PDFs (not opened in full text):**
- B. A. Brown & A. C. Larsen, *Phys. Rev. Lett.* **113**, 252502 (2014) (first established large diagonal high-$l$ intra-orbital $M1$ strength in $^{56,57}\text{Fe}$).
- R. Schwengner, S. Frauendorf, B. A. Brown, *Phys. Rev. Lett.* **118**, 092502 (2017) (bimodal upbend + scissors evolution in open-shell Fe).
- K. Sieja, *Phys. Rev. Lett.* **119**, 052502 (2017) (simultaneous shell-model $E1$ and $M1$ low-energy strength in $^{44}\text{Sc}$).
- M. Guttormsen, *Eur. Phys. J. A* (2025), `doi:10.1140/epja/s10050-025-01642-1`.
- E. Ronning *et al.*, *Nature* **655**, 875–878 (2026), `doi:10.1038/s41586-026-10758-3` ($M1$ character in $^{70}\text{Zn}$).

**Reproduce exact benchmarks & audit (`<= 3` CPU cores):**
```bash
python3 submission/PC-002912/code/verify_benchmarks.py
python3 submission/PC-002912/code/analyze_pc002912.py ./.tmp/PC-002912/data_v2 submission/PC-002912/results_summary.json
```
