# PC-002220: Role of Metastable Ice 0 Intermediates in Homogeneous Ice Nucleation (Bulk mW, ML-mW, and ML-BOP)

## Executive Summary

We test the role of metastable **ice 0** ($P4_2/ncm$, $tP12$) intermediates in bulk homogeneous ice nucleation at $P = 1\text{ bar}$ across **three published monatomic coarse-grained water models** using a **single common, verified 3-tier order parameter**: Stillinger–Weber **mW** (Molinero & Moore 2009; $T_m \approx 273\text{ K}$, $\theta_0 = 109.47^\circ$), re-parameterized Stillinger–Weber **ML-mW** (Chan et al. 2019, `PMC6342926` Table 3; $T_m = 289\text{ K}$, $\theta_0 = 106.24^\circ$), and Tersoff **ML-BOP** (Chan et al. 2019, `PMC6342926` Table 3; $T_m = 273\text{ K}$).

> **Scope note (explicit):** All reactive-path and committor simulations here cover **monatomic coarse-grained models (`mW`, `ML-mW`, `ML-BOP`)**. Atomistic `TIP4P/Ice` reactive path sampling was infeasible on CPU without GPU acceleration (~105–110× higher core-second cost per `PMC6342926` Table 2; Zenodo returned HTTP 403). Accordingly, the verdict is **`partial`**: it resolves the CG ice-0 pathway, background artifact, surface enrichment, angle-sensitivity, and committor questions quantitatively while leaving atomistic `TIP4P/Ice` and full post-critical `A→B` paths above $\lambda=30$ explicitly open.

**Main findings:**
1. **Why literature estimates disagree — a 3-tier false-positive hierarchy:** On the exact Russo (2014) ice-0 crystal cell (`genice-dev/genice2`, $216$ molecules), relaxed ice 0 lies $\Delta H = +0.173$ (`mW`, $210\text{ K}$), $+0.180$ (`ML-mW`, $216\text{ K}$), and $+0.175\text{ kcal/mol}$ (`ML-BOP`, $210\text{ K}$) above $I_h$ with $3.3\text{–}3.7\%$ lower density. In **pure bulk supercooled liquid** (zero nucleation):
   - A relaxed **$\ge 5/6$-ring** ice-0 rule (`PMC11282091`) flags **$52.1\%$** (`mW 200 K`) and **$52.8\%$** (`ML-mW 206 K`) of liquid molecules (**$3.6\text{–}3.7\times$** above exact $6/6$!).
   - Exact **$6/6$-ring** topology $(5,5,5,5,6,6)$ or $(5,5,5,7,6,6)$ (`I0_ring`) flags **$10\text{–}16\%$** of bulk supercooled liquid molecules (`mW`: $13.4\%$ at $210\text{ K}$, $15.6\%$ at $200\text{ K}$ $A$-basin; `ML-mW`: $14.6\%$ at $206\text{ K}$; `ML-BOP`: $10.1\text{–}11.9\%$ at $150\text{–}210\text{ K}$), spontaneously percolating into connected clusters of **$10\text{–}37$ molecules** even without nucleation! Adding $q_{\mathrm{tet}} \ge 0.80$ (`I0_qt08`) reduces this only to **$7\text{–}13\%$**.
   - Requiring **both** exact $6/6$ ice-0 ring topology **and** coarse-grained $Q_{12}$ crystallinity (`S_ij = Q_12(i)·Q_12(j) > 0.75` for $\ge 13/16$ neighbors, exact `arXiv:1907.05465` criterion) yields **`I0_Q12` with $216/216$ ($100.0\%$) recall on thermal ice 0**, **$0/192$ ($0.0\%$) on thermal $I_h$**, and **$0/512$ ($0.00\%$) false positives in bulk liquid across $150\text{–}298\text{ K}$** (time-averaged $A$-basin fraction $2\text{–}4\times 10^{-5}$).
2. **Embedded crystalline `I0_Q12` depends strongly on tetrahedral angle, yet extended unit-cell ice-0 clusters never form:** Polymorph-neutral $Q_{12}$ Forward Flux Sampling (FFS, $100\%$ recall on $I_c$, $I_h$, and ice 0) yields:
   - **`mW` ($200\text{ K}$, $N=1000$, $160$ snapshots across $s_3\text{–}s_6$, $\lambda = 11\to 30$):** Nascent nuclei are stacking-disordered $I_c/I_h$ ($f_{I_c} = 0.46\text{–}0.49$, $n_{I_1,\max} = 11.9\text{–}21.7$). Embedded $I_{0,Q_{12}}$ occurs in $20\%$ (`s3`, $\bar{Q}_{12}=13.8$), $5\%$ (`s4`, $18.2$), $7\%$ (`s5`, $24.4$), and $30\%$ (`s6`, $31.5$) of snapshots ($\ge 2$: $0\text{–}7\%$; $\ge 4$: $0\%$ at `s3–s5`, $3\%$ [$1/40$, `s6_17.xyz`, connected size $4$] at `s6`; **$\ge 6$ or $\ge 12$ [1 unit cell]: $0/160 = 0.0\%$**).
   - **`ML-mW` ($206\text{ K}$, $N=1000$, $182$ snapshots across $s_4\text{–}s_8$, $\lambda = 10\to 25$):** With $\theta_0 = 106.24^\circ$ (only $1.76^\circ$ from a $108^\circ$ planar pentagon), `ML-mW` packs **$6\text{–}7\times$ more** embedded $I_{0,Q_{12}}$ defects at matched $\bar{Q}_{12} \approx 22\text{–}24$ (`s7`: $56\%$ $\ge 1$, mean $0.72$, vs `mW` `s5`: $7\%$, mean $0.10$) and holds a smaller $I_c/I_h$ core ($n_{I_1,\max} = 5.9$ vs $17.9$, $f_{I_c} = 0.36\text{–}0.41$). Still, **`n_c0_Q12_max <= 3`** across all $182$ snapshots (**$\ge 4, \ge 6, \ge 12$: $0/182 = 0.0\%$**).
   - **`ML-BOP` ($150\text{–}273\text{ K}$):** At matched $\Delta T = 63\text{ K}$ ($210\text{ K}$) and $\Delta H_m$ ($1.035$ vs $1.063\text{ kcal/mol}$ in `mW`), `ML-BOP` shows lower liquid pre-ordering ($I_1 = 0.31\text{–}2.00/512$, `I0_Q12 = 0.000/512`) and stalls in small-box $Q_{12}$ FFS (`195 K`: $N_0=1$ in $399\text{ ps}$, `3->5`: $0/120$; `185 K` `rc=i1`: $N_0=0$ in $150\text{ ps}$), consistent with `PMC6342926` observing nucleation in a `2-million-molecule` `ML-BOP_dih` system cooled from $275$ to $210\text{ K}$ over $130.4\text{ ns}$ and held at $210\text{ K}$ ($210.5\text{ K}$ in Fig. 4a) for $100\text{ ns}$.
3. **Exact ice-0 ring nodes are *depleted* at the growing $I_1$ interface, while mixed 5-ring motifs are $2\times$ *enriched*:** Relative to the bulk liquid concentration outside the nucleus shell, $E_{\mathrm{surf}}(\text{I0\_ring}) < 1$ at every nucleating stage in both models (**`mW 200 K` `S1–S6`: $0.21\text{–}0.27$**; **`ML-mW 206 K` `S2–S8`: $0.43\text{–}0.77$** in `seed 1001`, **$0.11\text{–}0.29$** in `seed 901`), whereas mixed/isolated 5-ring motifs (`iso_5ring`, $\ge 1$ 5-ring without a full ice-0 signature) are consistently **$2\times$ enriched** (**`mW`: $1.98\text{–}2.03$**, **`ML-mW`: $1.88\text{–}2.20$**).
4. **Committor shooting — embedded `I0_Q12` does *not* promote freezing (neutral to slightly inhibitory):**
   - **`mW 200 K`** (`16` exactly matched pairs, $\bar{Q}_{12} = 31.0$ vs $31.0$, $\bar{I}_1 = 21.1$ vs $21.0$, $16$ shots each): `inQ12 >= 1` gives **`4/119 = 0.034`** (incl. `s6_17` with `inQ12 = 5`: **`0/16 = 0.000`**!) vs `inQ12 = 0`: **`12/114 = 0.105`** ($\Delta p_B^{\mathrm{pool}} = -0.072$, Fisher $p = 0.0382$; snapshot-mean $\Delta p_B = -0.089$, MWU $p = 0.483$, Welch $p = 0.311$; HC1 slope controlling for $Q_{12}, I_1$: $\beta = -0.0185 \pm 0.0235$, $p = 0.446$). Matched `s6` triple at $Q_{12}=31$: `s6_29` ($I_1=23, \text{inQ12}=0$): $p_B=0.636$; `s6_39` ($I_1=24, \text{inQ12}=2$): $0.200$; `s6_11` ($I_1=22, \text{inQ12}=1$): $0.000$.
   - **`ML-mW 206 K` `s8`** (`20` snaps $\times$ `32` shots, $640/640$ decided, $0$ undecided): `inQ12 >= 2` gives **`0/96 = 0.000`**; `inQ12 >= 1` gives **`11/320 = 0.034`** vs `inQ12 = 0`: **`31/320 = 0.097`** ($22/288 = 0.076$ excluding `s8_31` at $Q_{12}=39$; $\Delta p_B^{\mathrm{pool}} = -0.062$, Fisher $p = 0.0021$; MWU $p = 0.229$, Welch $p = 0.125$; **HC1 slope controlling for $Q_{12}, I_1$: $\beta = -0.0344 \pm 0.0134$, $p = 0.0205$**). At matched $I_1 \in [18,22], Q_{12}=28\text{–}29$: `inQ12=1` $9/96 = 0.094$ vs `inQ12=0` $10/64 = 0.156$. Independent `comm16` check across `s6–s8`: `0/128 (0.000)` vs `3/127 (0.024)` (Fisher $p = 0.122$).
   - Disordered interfacial `I0_ring` / `I0_qt08` yields null slopes across all three committor sets (`ML-mW s8`: $+0.0058 \pm 0.0168$, $p = 0.74$; `mW`: $-0.0273 \pm 0.0235$, $p = 0.27$).
   - **Caveat on root/snapshot correlation:** Because FFS stages share common $A$-basin ancestors (`mW S6`: $10$ unique roots; `ML-mW S8`: $4$ unique roots; in `comm20_mlmw_s8`, $18/20$ snaps share `root=18`), pooled Fisher $p$-values understate uncertainty; snapshot-level tests (`MWU`/`Welch` $p = 0.13\text{–}0.48$) and root-clustered OLS (`G=3..6`, $p = 0.071\text{–}0.321$; §4) are reported alongside pooled counts. The robust conclusion is the **absence of any positive committor enhancement** from ice-0 defects across both models.

---

## 1. Literature Context & Open Sources Verified

Only primary sources actually opened and extracted during this session (HTML/XML full text saved in `./.tmp/triage-nucl/`) are cited:
- **Sosso et al. (2016), *Chem. Rev.* 116, 7078 (`arXiv:1611.06456`, full HTML opened):** Reviews homogeneous ice nucleation and poses the ice-0 vs direct-ice-I question referencing Russo et al. (2014) (in main text, citing a proposed ice polymorph $I_0$ bridging supercooled water and ice I).
- **Leoni, Shi, Tanaka & Russo (2019), *J. Chem. Phys.* (`arXiv:1907.05465`, full HTML opened):** Defines the exact coarse-grained $Q_{12}$ crystallinity criterion used here ($>12$ connected neighbors among the first $16$ nearest neighbors with $Q_{12}(i)\cdot Q_{12}(j) > 0.75$), characterizes $I_c$, $I_h$, and ice 0 in `mW` ($12$ O atoms/tetragonal cell, $c/a \approx 1.81$), and identifies a coherent ice-0/$I_c$ grain boundary promoting cross-nucleation of cubic ice.
- **Piaggi et al. (2022), *PNAS* (`arXiv:2203.01376`, full HTML opened):** Computes homogeneous ice nucleation in an ab initio SCAN-ML water model ($T_m = 312\text{ K}$), finding stacking-disordered $I_c/I_h$ critical clusters consistent with stacking-corrected CNT.
- **Chan et al. (2019), *Nat. Commun.* 10, 379 (`PMC6342926`, XML opened):** Publishes the exact `ML-BOP` (Tersoff, Table 3) and `ML-mW` (Stillinger–Weber, Table 3) parameters, Table 2 CPU benchmarks (`mW`: $3.6$, `ML-BOP`: $3.8$, `ML-mW`: $2.5$ vs `TIP4P/2005`: $400.0$ core-s per $256$ mol / $10\text{ ps}$), Table 5 thermodynamic properties, Table 6 `ML-BOP_dih` $I_h/I_c$ enthalpy at $260\text{ K}$ ($-0.39528 / -0.39506\text{ eV/mol}$), and reports homogeneous nucleation in a `2-million-molecule` `ML-BOP_dih` system cooled from $275$ to $210\text{ K}$ over $130.4\text{ ns}$ and held at $210\text{ K}$ ($210.5\text{ K}$ in Fig. 4a) for $100\text{ ns}$.
- **Nat. Commun. 15, 6083 (2024) (`PMC11282091`, XML opened):** Uses `Q_12` ($S_{ij} > 0.75$) and the ice-0 ring signatures $(5,5,5,5,6,6)$ and $(5,5,5,7,6,6)$, defining a molecule as ice-0-like when $\ge 5$ of its $6$ rings match.
- **GenIce2 `ice0.py` (`https://raw.githubusercontent.com/genice-dev/genice2/main/genice2/lattices/ice0.py`):** Open-source Russo (2014) tetragonal $P4_2/ncm$ $12$-molecule unit cell ($a = 5.8570\,\text{\AA}$, $c = 10.4558\,\text{\AA}$, $3\times 3\times 2 = 216$ molecules).

---

## 2. Engine Implementation & Validation

All simulations run in our self-contained C++17/OpenMP engine [water_ice0.cpp](file://water_ice0.cpp) (Verlet neighbor lists, skin $0.8\,\text{\AA}$; Velocity Verlet; exact Bussi–Donadio–Parrinello CSVR thermostat using Marsaglia–Tsang Gamma draws with $n_f = 3N-3$ and $\tau_T = 0.15\text{ ps}$; Berendsen barostat at $P=1\text{ bar}, \tau_P=2.0\text{ ps}$; orthonormal $Y_{12,m}$ via upward Legendre recurrence).

### 2.1 Force, Virial, Spherical-Harmonic, & NVE Validation

| Test | `mW` | `ML-mW` | `ML-BOP` |
|---|---|---|---|
| $Y_{12}$ addition theorem $\max |\sum \|Y_{12,m}\|^2 - 25/4\pi|/(25/4\pi)$ | $4.46\times 10^{-15}$ | $4.46\times 10^{-15}$ | $4.46\times 10^{-15}$ |
| Force vs central FD (`force_max_rel`) | $7.28\times 10^{-9}$ | $4.77\times 10^{-8}$ | $2.41\times 10^{-8}$ |
| Virial vs scaling FD (`virial_rel`) | $3.23\times 10^{-9}$ | $1.15\times 10^{-8}$ | $1.48\times 10^{-8}$ |
| NVE energy drift (`2000` steps, $I_h$ $N=192$) | $1.60\times 10^{-3}\text{ kcal/mol}$ ($5\text{ fs}$) | — (same SW kernel) | $3.33\times 10^{-4}\text{ kcal/mol}$ ($2\text{ fs}$) |
| EOS check vs `PMC6342926` Table 5 / 6 | $\rho_{298}=1.0008$ (`0.9973`), $\Delta H_{\mathrm{vap}}=10.67$ (`10.66`), $\Delta H_{\mathrm{melt}}=1.261$ (`1.26`) | $\rho_{298}=0.9956$ (`0.9970`), $\Delta H_{\mathrm{vap}}=10.308$ (`10.30`), $\rho_{T_m}=0.9977$ (`0.9985`) | $\rho_{298}=0.9983$ (`0.9956`), $\Delta H_{\mathrm{melt}}=1.214$ (`1.23`), $H_{I_h}(260\text{ K})=-0.3946\text{ eV}$ (`-0.3953` in T6 `ML-BOP_dih`) |

*(Note on `ML-BOP` $\Delta H_{\mathrm{vap}}$: `-U_liq(298 K) + RT = 8.46 + 0.59 = 9.05 kcal/mol` vs `PMC6342926` Table 5 `10.01 kcal/mol`, independently corroborated by `PC-007424`'s Tersoff implementation giving `9.02 kcal/mol` — a convention/model property rather than a force-kernel bug; our `ML-BOP` `rho_298`, `rho_273`, `rho_Ih`, `dH_melt`, and `H_Ih(260 K)` all match Tables 5–6 to $0.1\text{–}1.3\%$.)*

Thermostat accuracy after fixing $n_f = 3N-3$ and $\tau_T = 0.15\text{ ps}$: mean $T_{\mathrm{avg}}$ across the entire $150\text{–}298\text{ K}$ liquid sweep lies within $0.01\text{–}0.39\text{ K}$ of target in `mW` and `ML-BOP` (e.g., `mW`: $190.05, 200.13, 205.15, 209.99, 214.83, 219.97, 229.95, 272.74\text{ K}$; `ML-BOP`: $150.39, 170.19, 195.23, 210.08, 273.09\text{ K}$).

### 2.2 Crystal Recall & Bulk Liquid False-Positive Benchmark

At finite supercooling ($1\text{ bar}$), all three models preserve exact crystal discrimination:

| Model ($T$) | Ice 0 ($N=216$): `I0_Q12` / `I0_ring` / `I1` | $I_h$ ($N=192$): `I1` / `I0_ring` / `I0_Q12` | $H(I_0)-H(I_h)$ (kcal/mol) | $\rho(I_0)/\rho(I_h)-1$ |
|---|---|---|---|---|
| `mW` ($210\text{ K}$) | **`216.00` / `216.0` / `0.00`** | **`192.00` / `0.0` / `0.00`** | $+0.173$ ($+0.41\,k_BT$) | $-3.7\%$ |
| `ML-mW` ($216\text{ K}$) | **`216.00` / `216.0` / `0.00`** | **`192.00` / `0.0` / `0.00`** | $+0.180$ ($+0.42\,k_BT$) | $-3.6\%$ |
| `ML-BOP` ($210\text{ K}$) | **`216.00` / `216.0` / `0.00`** | **`192.00` / `0.0` / `0.00`** | $+0.175$ ($+0.42\,k_BT$) | $-3.3\%$ |

Ideal 0 K unrelaxed crystals (`mW`, `ML-mW`, `ML-BOP`): `Ih(144)` gives `Ih=144, Q12=144, I0_ring=0, I0_Q12=0`; `Ic(216)` gives `Ic=216, Q12=216, I0_ring=0, I0_Q12=0`; `Ice0(216)` gives `Q12=216, I0_ring=216 (4a=72, 8i=144), I0_qt08=216, I0_Q12=216, iso5=0`.

In **bulk supercooled liquid** (`N=512`, Figure 1a):
- **`>= 5/6`-ring** (`PMC11282091`): **`52.1%`** (`mW 200 K`, $n=5$ snaps) and **`52.8%`** (`ML-mW 206 K`, $n=5$ snaps) — **$3.62\text{–}3.73\times$** higher than exact $6/6$!
- **Exact `6/6` `I0_ring`**: `mW` rises from $8.4\%$ ($273\text{ K}$) to $13.4\%$ ($210\text{ K}$) to $15.6\%$ ($190\text{ K}$); `ML-mW` from $7.3\%$ ($298\text{ K}$) to $14.4\%$ ($206\text{ K}$, `N=512` EOS; $14.6\%$ in `N=1000` `bg_segs`) to $15.4\%$ ($200\text{ K}$); `ML-BOP` from $6.9\%$ ($273\text{ K}$) to $10.1\%$ ($210\text{ K}$) to $11.9\%$ ($150\text{ K}$). In $10\text{ ps}$ $A$-basin liquid segments (`bg_segs`), connected `I0_ring` clusters reach mean $\max c_0 = 23.0$ (max $31$, `mW 200 K`) and $20.1$ (max $26$, `ML-mW 206 K`).
- **`I0_qt08`** ($q_{\mathrm{tet}} \ge 0.80$): `mW` $4.8\%\to 13.1\%$, `ML-mW` $3.6\%\to 12.2\%$, `ML-BOP` $4.2\%\to 8.8\%$.
- **`I0_Q12`** (`Q_12` $\ge 13/16$ AND exact $6/6$): **`0.000/512`** across all $27$ $(model, T)$ liquid EOS runs ($A$-basin time average $4\times 10^{-5}$ in `mW`, $2\times 10^{-5}$ in `ML-mW`).

---

## 3. Polymorph-Neutral $Q_{12}$ FFS & Embedded Ice-0 Content

We stage FFS on $n_{Q_{12},\max}$ (polymorph-neutral across $I_c$, $I_h$, and ice 0) with basin $A$ ceiling $\lambda_A = 1$.

### 3.1 FFS Transition Probabilities & Surface Enrichment (`N = 1000`)

**`mW` ($T=200\text{ K}, \Delta T=73\text{ K}$, $\lambda = 1,4,7,11,16,22,30$, `seed=501`):**
| Stage | $\lambda_k \to \lambda_{k+1}$ | `succ/shots` | $P_k$ | Cum. $P(\lambda\|\lambda_1)$ | Unique roots | $E_{\mathrm{surf}}(\text{I0\_ring})$ | $E_{\mathrm{surf}}(\text{iso5})$ |
|---|---|---|---|---|---|---|---|
| S1 | $1 \to 4$ | $40$ crossings | — | $1.000$ | $40$ | $0.241$ | $2.025$ |
| S2 | $4 \to 7$ | $60/120$ | $0.5000$ | $0.500$ | $40$ | $0.228$ | $2.029$ |
| S3 | $7 \to 11$ | $74/120$ | $0.6167$ | $0.308$ | $27$ | $0.266$ | $1.983$ |
| S4 | $11 \to 16$ | $68/120$ | $0.5667$ | $0.175$ | $23$ | $0.249$ | $1.986$ |
| S5 | $16 \to 22$ | $49/100$ | $0.4900$ | $0.0856$ | $15$ | $0.233$ | $1.984$ |
| S6 | $22 \to 30$ | $32/47$ | $0.6809$ | $0.0583$ | $10$ | $0.212$ | $1.984$ |

**`ML-mW` ($T=206\text{ K}, \Delta T=83\text{ K}$, $\lambda = 1,3,5,7,10,13,16,20,25$, `seed=1001`):**
| Stage | $\lambda_k \to \lambda_{k+1}$ | `succ/shots` | $P_k$ | Cum. $P(\lambda\|\lambda_1)$ | Unique roots | $E_{\mathrm{surf}}(\text{I0\_ring})$ | $E_{\mathrm{surf}}(\text{iso5})$ |
|---|---|---|---|---|---|---|---|
| S1 | $1 \to 3$ | $22$ crossings | — | $1.000$ | $22$ | $1.416$ (tiny $n$) | $1.685$ |
| S2 | $3 \to 5$ | $33/120$ | $0.2750$ | $0.275$ | $22$ | $0.566$ | $1.876$ |
| S3 | $5 \to 7$ | $48/120$ | $0.4000$ | $0.110$ | $10$ | $0.763$ | $1.934$ |
| S4 | $7 \to 10$ | $49/120$ | $0.4083$ | $0.0449$ | $8$ | $0.771$ | $1.934$ |
| S5 | $10 \to 13$ | $41/120$ | $0.3417$ | $0.0154$ | $5$ | $0.575$ | $1.984$ |
| S6 | $13 \to 16$ | $30/150$ | $0.2000$ | $3.07\times 10^{-3}$ | $5$ | $0.492$ | $2.008$ |
| S7 | $16 \to 20$ | $32/180$ | $0.1778$ | $5.46\times 10^{-4}$ | $5$ | $0.476$ | $2.011$ |
| S8 | $20 \to 25$ | $38/121$ | $0.3140$ | $1.71\times 10^{-4}$ | $4$ | $0.432$ | $1.992$ |

*(Independent replication `ML-mW 206 K seed=901`: `1->3`: $N_0=145$, $\Phi_0=1.47\times 10^{37}\text{ m}^{-3}\text{s}^{-1}$, `3->5`: $0.400$, `5->8`: $0.275$, `8->12`: $0.183$, `12->17`: $0.050$, `17->24`: $0/100$, $E_{\mathrm{surf}}(\text{I0\_ring})=0.285\to 0.105$, $E_{\mathrm{surf}}(\text{iso5})=2.14\to 2.20$. At `216 K`: `4->7` $0/120$; at `196 K`: `4->7` $0.038$, `7->11` $0.025$, `11->16` $0/80$; at `185 K`: `3->6` $0/100$ — placing `ML-mW`'s nucleation maximum near $204\text{–}208\text{ K}$.)*

*(Note on `mW 200 K` `S6` and `ML-mW 206 K` `S8` stopping: both runs reached past the barrier crest where $P_k$ turned upward — $0.49\to 0.68$ in `mW` and $0.18\to 0.31$ in `ML-mW` — and were halted before `B=85–96` to meet the wall-clock deadline; `mW`'s `ffs_mw_200_n1k.log` stdout remained buffered when halted, so `Phi0` is reported only from flushed runs `mW N=2000/4000` and `ML-mW seed=901`. Also note `succ`-vs-`fail` `max_c0_q12` comparisons suffer size/duration confounding; we report them solely as diagnostics and rely on fixed-snapshot committor shooting in §4.)*

### 3.2 Snapshot Ice-0 Fractions & Angle Sensitivity (Figure 2b)

| Model, Stage ($n$) | $\bar{Q}_{12,\max}$ | $\bar{I}_{1,\max}$ ($\bar{I}_c / \bar{I}_h$) | `I0_qt08_int>=1` | `I0_Q12_int>=1` | `inQ12` mean (max) | `inQ12>=1` | `inQ12>=2` | `inQ12>=4` | `c0_Q12>=6` |
|---|---|---|---|---|---|---|---|---|---|
| `mW 200K` `s3` ($40$) | $13.8$ | $11.9$ ($5.9/6.1$) | $55\%$ | $3\%$ | $0.20$ ($1$) | $20\%$ | $0\%$ | $0\%$ | $0\%$ |
| `mW 200K` `s4` ($40$) | $18.2$ | $14.4$ ($6.8/7.6$) | $62\%$ | $5\%$ | $0.08$ ($2$) | $5\%$ | $3\%$ | $0\%$ | $0\%$ |
| `mW 200K` `s5` ($40$) | $24.4$ | $17.9$ ($8.2/9.7$) | $68\%$ | $5\%$ | $0.10$ ($2$) | $7\%$ | $3\%$ | $0\%$ | $0\%$ |
| `mW 200K` `s6` ($40$) | $31.5$ | $21.7$ ($10.3/11.4$) | $70\%$ | $12\%$ | $0.45$ ($5$) | $30\%$ | $7\%$ | $3\%$ | $0\%$ |
| `ML-mW 206K` `s4` ($40$) | $11.9$ | $4.2$ ($1.4/2.8$) | $53\%$ | $7\%$ | $0.20$ ($2$) | $17\%$ | $3\%$ | $0\%$ | $0\%$ |
| `ML-mW 206K` `s5` ($40$) | $14.8$ | $4.1$ ($1.5/2.6$) | $57\%$ | $5\%$ | $0.33$ ($1$) | $33\%$ | $0\%$ | $0\%$ | $0\%$ |
| `ML-mW 206K` `s6` ($30$) | $17.4$ | $4.8$ ($1.9/2.9$) | $50\%$ | $10\%$ | $0.53$ ($2$) | $40\%$ | $13\%$ | $0\%$ | $0\%$ |
| `ML-mW 206K` `s7` ($32$) | $21.6$ | $5.9$ ($2.1/3.8$) | $50\%$ (`16/32`) | $12\%$ | $0.72$ ($3$) | $56\%$ | $12\%$ | $0\%$ | $0\%$ |
| `ML-mW 206K` `s8` ($40$) | $27.2$ | $9.7$ ($4.0/5.7$) | $45\%$ | $5\%$ | $0.60$ ($3$) | $50\%$ | $7\%$ | $0\%$ | $0\%$ |

Exact Wilson 95% CIs are stored in [summary_pc002220.json](file://data/summary_pc002220.json). The geometric mechanism behind the $6\text{–}7\times$ jump in embedded single/pair `I0_Q12` defects is transparent: `ML-mW`'s Stillinger–Weber target angle $\theta_0 = \arccos(-0.279667) = 106.24^\circ$ sits only $1.76^\circ$ from a planar pentagon ($108^\circ$), vs `mW`'s tetrahedral $109.47^\circ$.

---

## 4. Committor Shooting (Figure 3)

We shoot independent Maxwell–Boltzmann velocity trajectories from covariate-matched FFS snapshots between $Q_{12}$ absorbing boundaries `[A, B]`.

| Set | Boundaries `[A,B]` | Shots/snap | `inQ12=0` | `inQ12>=1` | `inQ12>=2` | $\Delta p_B^{\mathrm{pool}}$ (Fisher $p$) | $\Delta p_B^{\mathrm{snap}}$ (MWU / Welch $p$) | HC1 $\beta_{\text{inQ12}}\mid Q_{12},I_1$ ($p$) | HC1 $\beta_{\text{qt08\_int}}\mid Q_{12},I_1$ ($p$) |
|---|---|---|---|---|---|---|---|---|---|
| `mW 200K` `comm16` | `[12, 40]` | $16$ | `12/114` ($0.105$) | `4/119` ($0.034$) | `3/60` ($0.050$) | $-0.072$ ($0.0382$) | $-0.089$ ($0.483 / 0.311$) | $-0.0185\pm 0.0235$ ($0.446$) | $-0.0273\pm 0.0235$ ($0.268$) |
| `ML-mW 206K` `comm16` | `[10, 34]` | $16$ | `3/127` ($0.024$) | `0/128` ($0.000$) | `0/112` ($0.000$) | $-0.024$ ($0.1221$) | $-0.023$ ($0.171 / 0.197$) | $-0.0107\pm 0.0072$ ($0.161$) | $0.0000\pm 0.0053$ ($0.995$) |
| `ML-mW 206K s8` `comm20` | `[16, 33]` | $32$ | `31/320` ($0.097$)* | `11/320` ($0.034$) | `0/96` ($0.000$) | $-0.062$ ($0.0021$) | $-0.062$ ($0.229 / 0.125$) | **$-0.0344\pm 0.0134$ ($0.0205$)** | $+0.0058\pm 0.0168$ ($0.736$) |

*\*Excluding `s8_31.xyz` ($Q_{12}=39, I_1=18, p_B=9/32=0.281$): `22/288 = 0.076`.* Matching covariates: `mW comm16` has exact $\bar{Q}_{12}=31.0$ vs $31.0$, $\bar{I}_1=21.1$ vs $21.0$; `ML-mW comm16` has $\bar{Q}_{12}=23.2$ vs $22.8$, $\bar{I}_1=6.9$ vs $7.1$. Notably, **`s6_17.xyz`** (the single largest embedded ice-0 cluster in the entire dataset: `inQ12=5, c0_Q12=4, Q12=30, I1=16`) yielded **`0/16 = 0.000`** ($16/16$ melted back to `Q12 <= 12`).

**Root-clustered committor checks (verified independently by mapping snapshots to flushed `stage_stats.csv` roots):**
- **`ML-mW s8 comm20`:** `18/20` snapshots descend from a single root (`root=18`: `inQ12=0` `26/288=0.090` vs `>=1` `11/288=0.038`; `root=19`: $1$ snap; unflushed tail `s8_39`: $1$ snap). Root-clustered OLS gives $\beta_{\text{inQ12}} = -0.0344 \pm 0.0097$ ($G=3$, $p=0.0707$, vs HC1 $p=0.0205$).
- **`mW comm16`:** Root-clustered OLS gives $\beta_{\text{inQ12}} = -0.0185 \pm 0.0168$ ($G=6$, $p=0.321$; $3$ shared roots paired diff $-0.0446 \pm 0.0389$, $p=0.185$; unflushed tail `s6_34,36,39`).
- **`ML-mW comm16`:** Root-clustered OLS gives $\beta_{\text{inQ12}} = -0.0107 \pm 0.0057$ ($G=4$, $p=0.157$; $3$ shared roots paired diff $-0.0347 \pm 0.0318$, $p=0.199$).
*(Note: snapshots `s6_32..39` in `mW` and `s8_38..39` in `ML-mW` were written to disk by `save_xyz_box` before the buffered `stage_stats.csv` flushed on halt.)*

---

## 5. Sensitivity, Timestep, and Finite-Size Convergence

1. **Bond cutoff $r_{\mathrm{hb}} \in \{3.3, 3.5, 3.7\}\,\text{\AA}$ & $Q_{12}$ threshold $\in \{11, 12, 13\}$:**
   - `mW 200 K` `s5` ($n=40$, $q_{12,\min}=13$): **identical** across `3.3 / 3.5 / 3.7 Å` (`I0_Q12_int = 0.05`, `inQ12 = 0.10`, `>=1: 0.07`, `>=2: 0.03`, `>=4: 0.00`, `max_c0_Q12 = 2`). Loosening to $q_{12,\min}=11$ ($\bar{Q}_{12}=39.1$) still caps `max_c0_Q12 = 3`.
   - `ML-mW 206 K` `s7` ($n=32$, $q_{12,\min}=13$): `3.3 / 3.5 / 3.7 Å` give `inQ12 = 0.66 / 0.72 / 0.72`, `>=1: 0.53 / 0.56 / 0.56`, `>=2: 0.09 / 0.12 / 0.12`, `>=4: 0.00 / 0.00 / 0.00`, `max_c0_Q12 = 3 / 3 / 3`.
2. **Timestep convergence (`dt = 2.5 fs` vs `5.0 fs`, `mW 200 K`, `16` shots/snap, `seed=1601`):**
   - `s6_29.xyz` (`Q12=31, I1=23, inQ12=0`): **`0.643 (9/14)`** vs **`0.636 (7/11)`** (`+0.007`)
   - `s6_39.xyz` (`Q12=31, I1=24, inQ12=2`): **`0.125 (2/16)`** vs **`0.200 (3/15)`** (`-0.075`)
   - `s6_16.xyz` (`Q12=32, I1=20, inQ12=0`): **`0.000 (0/13)`** vs **`0.214 (3/14)`** (`-0.214`, note binomial SE $\approx 0.11$; `1.9σ` fluctuation across 13–14 independent velocity shots — discloses single-snapshot variance honestly)
   - `s6_17.xyz` (`Q12=30, I1=16, inQ12=5`): **`0.000 (0/16)`** vs **`0.000 (0/16)`** (`0.000`)
   - Across all 4 snapshots, pooled `toB/dec`: **`11/59 = 0.186`** (`dt=2.5 fs`) vs **`13/56 = 0.232`** (`dt=5.0 fs`, difference $-0.046 \pm 0.076$, consistent within $0.6\sigma$).
3. **Finite-size checks (`N = 512, 1000, 2000, 4000`) & density-relaxation disclosure:**
   - `mW 200 K` `N = 2000`: $N_0 = 10$ in $108.5\text{ ps}$, $\Phi_0(1\to 4) = 1.521\times 10^{36}\text{ m}^{-3}\text{s}^{-1}$, `4->8`: $2/40=0.050$, `8->13`: $1/40=0.025$, `13->20`: $0/30$.
   - `mW 200 K` `N = 4000`: $N_0 = 6$ in $56.0\text{ ps}$, $\Phi_0(1\to 4) = 8.844\times 10^{35}\text{ m}^{-3}\text{s}^{-1}$ (consistent with `N=2000` within Poisson SE $\pm 41\%$), `4->8`: $0/30$.
   - `ML-mW 206 K` `N = 2000`: $N_0 = 3$ in $123.0\text{ ps}$, $\Phi_0(1\to 3) = 3.903\times 10^{35}\text{ m}^{-3}\text{s}^{-1}$, `3->6`: $0/40$.
   - **Important `P_S2` gap & liquid-density relaxation:** Independent verification confirmed no `N=2000` kernel bug (`20 ps` EOS: `N=1000` $\rho=0.9962$, `N=2000` $\rho=0.9955$), yet `S2` differs sharply between the long `N=1000` runs and the shorter `N=2000/4000` runs: `mW 200 K` `N=1000` `60/120=0.500` (`s3` $\rho=0.9734, q_{\mathrm{tet}}=0.872$) vs `N=2000` `2/40=0.050` (Fisher $p=5.9\times 10^{-8}$, `s3_0.xyz` $\rho=0.9856, q_{\mathrm{tet}}=0.845$) and `N=4000` `0/30=0.000`; `ML-mW 206 K` `N=1000` `0.275/0.400` (`s4/s8` $\rho=0.931/0.933, q_{\mathrm{tet}}=0.878$) vs `N=2000` `0/40=0.000` (Fisher $p=2.6\times 10^{-5}$). This tracks the slow relaxation of bulk supercooled density between short `N=512` `tsweep` runs (`mW`: $0.994$, `ML-mW`: $0.976$) and longer `N=1000` FFS runs (`mW`: $0.973\text{–}0.975$, `ML-mW`: $0.931\text{–}0.939$). Accordingly, `N=2000/4000` validate **bulk `bg_segs` fractions and $\Phi_0$ order-of-magnitude only** — *not* $P_{S2}$ or $E_{\mathrm{surf}}$ (`n_esurf=2` at `N=4000`).
   - Background convergence across box size (`bg_segs`):
     - `mW 200 K` `N=1000 / 2000 / 4000`: $f_{I_0,\text{ring}} = 0.156 / 0.150 / 0.151$, $f_{I_0,q_t\ge 0.8} = 0.128 / 0.121 / 0.119$, $f_{I_0,Q_{12}} = 4\times 10^{-5} / 2\times 10^{-5} / 0$, $f_{\text{iso5}} = 0.400 / 0.413 / 0.409$; $E_{\mathrm{surf}}(\text{I0\_ring}) = 0.241$ (`n=525`) / $0.257$ (`n=88`) / $0.842$ (`n=2`), $E_{\mathrm{surf}}(\text{iso5}) = 1.996 / 2.047 / 1.870$.
     - `ML-mW 206 K` `N=1000 (s1001, s901) / 2000`: $f_{I_0,\text{ring}} = 0.146, 0.151 / 0.150$, $f_{I_0,q_t\ge 0.8} = 0.122, 0.125 / 0.122$, $f_{I_0,Q_{12}} = 2\times 10^{-5}, 4\times 10^{-5} / 2\times 10^{-5}$, $f_{\text{iso5}} = 0.420, 0.403 / 0.412$.

---

## 6. Files & Reproduction Commands

Files in `submission/PC-002220/`:
- `water_ice0.cpp` (self-contained C++17/OpenMP engine: `selftest`, `bench`, `eos`, `nucleate`, `liquid_bg`, `ffs`, `ffs_from`, `shoot`, `analyze`)
- `export_and_analyze.py`, `analyze_ice0.py`
- `data/` (`summary_pc002220.json`, all stage/bg/snapshot/committor/sensitivity CSVs)
- `figures/` (`fig1_validation_and_liquid_bg.png`, `fig2_ffs_and_pathway_contrast.png`, `fig3_committor_and_sensitivity.png` — note `fig3` plots committor panels only; the $r_{\mathrm{hb}}$ and $q_{12,\min}$ sensitivity table is in §5.1)

```bash
OMP_NUM_THREADS=2 TMPDIR=./.tmp/ice0 bash -c '
  g++ -O3 -std=c++17 -fopenmp submission/PC-002220/water_ice0.cpp -o .tmp/ice0/water_ice0
  .tmp/ice0/water_ice0 --mode selftest --cfg .tmp/ice0/ice0_ideal.xyz
  .tmp/ice0/water_ice0 --mode ffs --model mW --rc q12 --N 1000 --T 200 --P 1.0 --dt 0.005 --tauT 0.15 --eq 4000 --stride 100 --nruns 1 --n0steps 120000 --M0 40 --lams 1,4,7,11,16,22,30 --fshots 120,120,120,100,100 --segsteps 30000 --threads 1 --seed 501 --out .tmp/ice0/ffs_mw_200_n1k
  .tmp/ice0/water_ice0 --mode ffs --model ML-mW --rc q12 --N 1000 --T 206 --P 1.0 --dt 0.005 --tauT 0.15 --eq 4000 --stride 100 --nruns 1 --n0steps 60000 --M0 40 --lams 1,3,5,7,10,13,16,20,25 --fshots 120,120,120,120,150,180,200 --segsteps 24000 --threads 1 --seed 1001 --out .tmp/ice0/ffs_mlmw_206t_n1k
  python3 submission/PC-002220/export_and_analyze.py
'
```

## 7. Weakest Steps & Remaining Open Questions

1. **No atomistic `TIP4P/Ice` (or ab initio MLIP) reactive paths** — scope covers monatomic CG models (`mW`, `ML-mW`, and liquid/early-stage `ML-BOP`).
2. **FFS halted past the crest (`Q_12 = 30` in `mW`, `25` in `ML-mW`), not at `B = 85–96`**, and `mW N=1000` `Phi0` was buffered on cancellation; full `A→B` post-critical growth and end polymorph fractions remain unmeasured in `Q_12` FFS (`N=2000/4000` validate `bg_segs` and `Phi0` scale only, with a `10×` `P_S2` gap linked to liquid-density relaxation; §5.3).
3. **Common-ancestor correlation in FFS-harvested committor snapshots** (`n_roots = 10` in `mW S6`, `4` in `ML-mW S8`; `18/20` snaps in `comm20_mlmw_s8` share `root=18`), making snapshot-level (`MWU`/`Welch` $p = 0.13\text{–}0.48$) and root-clustered OLS tests (`G=3..6`, $p = 0.071\text{–}0.321$; §4) substantially less sharp than pooled-shot Fisher tests ($p = 0.0382, 0.0021$).
4. **`ML-BOP` $\Delta H_{\mathrm{vap}}$ offset** ($9.05$ vs `PMC6342926` Table 5 $10.01\text{ kcal/mol}$; corroborated independently as $9.02\text{ kcal/mol}$ in `PC-007424`) and inability to obtain full `ML-BOP` reactive paths in $N=1000$ small-box FFS on CPU.
5. **Committor boundaries** (`[12, 40]` in `mW`, `[16, 33]` in `ML-mW`) sit on the subcritical side ($\bar{p}_B \approx 0.03\text{–}0.10$), though the matched `s6_29`/`s6_39`/`s6_11` triple spans $p_B = 0.000\text{–}0.636$. Higher-power shooting with $N_{\mathrm{roots}} \ge 30$ independent unbiased trajectories centered on $p_B \approx 0.5$ would tighten the negative effect size.
