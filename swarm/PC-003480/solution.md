# PC-003480: Four-loop four-point divergence after the finite $U(1)$ subtraction in pure $\mathcal{N}=4$ supergravity

## Verdict: `partial`

We do **not** claim to close the full question ("Does the four-loop pole vanish?") for the complete nonlinear finite $U(1)$ counterterm $S_{\rm ct} = -\Gamma_{\rm U(1)}^{\rm local}$ of Bern, Parra-Martinez, and Roiban (`arXiv:1712.03928`, Phys. Rev. Lett. 121, 101604 (2018); note the typo `1711.00051` in some secondary pointers, while the platform links the PRL DOI). Instead, we deliver an **exact, reproducible, first-principles partial result**: the complete 12-graph $[3,1]$ double-copy insertion $\mathcal{N}=4\text{ SYM}\otimes(\text{YM}+1\,F^3)$ at total loop order 4 ($D^2 R^4$, 50 $\epsilon$-points modulo $P = 2^{61}-1$, both FDH and CDR, zero unreduced integrals, plus complete 12-graph generic-reference checks across all three helicity sectors `(--++)`, `(-+++)`, and `(++++)`). This yields an exact structural result for the $\zeta_3/\epsilon$ UV pole and sharply isolates every remaining open component separating $-\mathcal{O}_{F^3}$ from the full nonlinear $S_{\rm ct}$ subtraction.

### Headline Result ($\zeta_3/\epsilon$ UV Pole)

Write the four-loop four-point logarithmic UV divergence in the helicity-operator basis of Bern, Davies, Dennen, Smirnov, and Smirnov (`arXiv:1309.2498`, Eqs. (`SupergravityDivergence`), (`DivergentTensor`), (`HelicityOperators`)) and Bern, Kosower, and Parra-Martinez (`arXiv:1905.05151`, Eq. (`FourLoopDivergence`)):
$$\mathcal{M}_4^{(4)}\Big|_{\rm div} = \frac{1}{(4\pi)^8}\left(\frac{\kappa}{2}\right)^{10} \frac{1}{\epsilon}\, s t A^\tree_{\mathcal{N}=4} \Big( c_{(2,2)}\,\mathcal{O}^{--++} + c_{(1,3)}\,(-3\mathcal{O}^{-+++}) + c_{(0,4)}\,(+60\mathcal{O}^{++++}) \Big).$$
Here the helicity labels refer to the pure-YM side of the double copy ($n_-, n_+$ of the $\Phi^-, \Phi^+$ multiplets in `1712.03928`), and we denote the normalized 1-loop anomalous amplitudes of `1706.01486` Eq. (`eq:anomalousamp`) by $\widehat{M}_{4,0}^{(1,3)} = \frac{\langle 12\rangle^2\langle 13\rangle^2[23]^2[34]^4}{stu}$ and $\widehat{M}_{4,0}^{(0,4)} = [34]^4$, which satisfy (checked numerically to 15 digits):
$$s t A^\tree_{\mathcal{N}=4}\,(-3\mathcal{O}^{-+++}) = 36\,stu\,\widehat{M}_{4,0}^{(1,3)}, \qquad s t A^\tree_{\mathcal{N}=4}\,(+60\mathcal{O}^{++++}) = 180\,stu\,\widehat{M}_{4,0}^{(0,4)},$$
and $s t A^\tree_{\mathcal{N}=4}\,\mathcal{O}^{--++} = 4\,s^2 t u\, M^\tree_{4,0}$ (with $M^\tree_{4,0} = s t A^\tree_{\mathcal{N}=4} A^\tree_{\rm YM}/(stu)$).

Expanding the finite 1-loop counterterm deformation in loop counting as $\mathcal{M}_4^{(4),\rm full} = [4,0] + [3,1] + [2,2] + [1,3] + [0,4]$ (where $[L, r]$ denotes $L$ explicit loops and $r$ insertions of the 1-loop counterterm), and modeling the counterterm by the double-copy operator $-\mathcal{O}_{F^3} = \mathcal{N}=4\text{ SYM}\otimes\big(\frac{c_1}{6}f^{abc}F^a_\mu{}^\nu F^b_\nu{}^\rho F^c_\rho{}^\mu\big)$:

| Sector $(n_+, n_-)$ | Bare $[4,0]$ (`1309.2498`) | $[3,1]_{-\mathcal{O}_{F^3}}$ at $c_1=1$ | $[3,1]_{-\mathcal{O}_{F^3}}$ at $c_1=\pm 2$ | Ratio $[3,1]/[4,0]$ at $c_1=\pm 2$ | Sum if $c_1=-2$ | Sum if $c_1=+2$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| $(2,2)$: $\mathcal{O}^{--++}$ | $\frac{264}{288}=\frac{11}{12}$ | $0$ | $0$ | $0$ | $\frac{11}{12}$ | $\frac{11}{12}$ |
| $(1,3)$: $-3\mathcal{O}^{-+++}$ | $\frac{264}{288}=\frac{11}{12}$ | $\frac{22}{36}=\frac{11}{18}$ | $\pm\frac{11}{9}$ | $\pm\frac{4}{3}$ | $-\frac{11}{36}$ | $+\frac{77}{36}$ |
| $(0,4)$: $+60\mathcal{O}^{++++}$ | $\frac{264}{288}=\frac{11}{12}$ | $\frac{220}{180}=\frac{11}{9}$ | $\pm\frac{22}{9}$ | $\pm\frac{8}{3}$ | $-\frac{55}{36}$ | $+\frac{121}{36}$ |

Equivalently, in units of $stu\,\widehat{M}_{4,0}^{(n_+,n_-)}\frac{\zeta_3}{\epsilon}$:
- Bare $[4,0]$: $33\,\widehat{M}_{4,0}^{(1,3)}$ and $165\,\widehat{M}_{4,0}^{(0,4)}$.
- $[3,1]_{-\mathcal{O}_{F^3}}$ at $c_1 = \pm 2$: $\pm 44\,\widehat{M}_{4,0}^{(1,3)}$ and $\pm 440\,\widehat{M}_{4,0}^{(0,4)}$ (and $0$ on $\mathcal{O}^{--++}$).

**Key consequences:**
1. **No simultaneous cancellation under $-\mathcal{O}_{F^3}$ for any $c_1$:** Across the three helicity sectors $(2,2):(1,3):(0,4)$, the $[3,1]_{-\mathcal{O}_{F^3}}$ $\zeta_3/\epsilon$ shift has the exact $c_1$-independent ratio **$0 : 1 : 2$** ($= n_- - 2$), whereas the bare $[4,0]$ pole has ratio $1 : 1 : 1$. Thus **no value of $c_1$** can cancel the $264\zeta_3/288$ pole in all three sectors simultaneously.
2. **Exact explanation of the $1:2$ factor between $(1,3)$ and $(0,4)$:** Matching `1712.03928` Eq. (`eq:nptKLT`) ($M_{n,0}^{(0,n),\mathcal{O}} = i(n-2)!\delta^{(8)}(Q)$) against $S_{\rm ct} = -\Gamma_{\rm U(1)}^{\rm local}$ ($M_{n,0}^{(0,n),\Gamma} = i(n-3)!\delta^{(8)}(Q)$) gives $|c_1|=2$ at $n=3$ ($M_{3,0}^{(0,3),\mathcal{O}}/M_{3,0}^{(0,3),\Gamma} = 1$), and at $n=4$ gives magnitudes $|M_{4,0}^{(1,3),\mathcal{O}}/M_{4,0}^{(1,3),\Gamma}| = 1$ versus $|M_{4,0}^{(0,4),\mathcal{O}}/M_{4,0}^{(0,4),\Gamma}| = 2$ (with the literal $-1$ vs $+2$ relative sign in `1706.01486` noted below). That exact factor of $2$ accounts for $(0,4)$ receiving twice the relative $[3,1]$ shift of $(1,3)$ — and highlights why the 4-point difference $\Delta S = S_{\rm ct} + \mathcal{O}_{F^3}$ is directly relevant to the full $S_{\rm ct}$ calculation.
3. **Subdivergence-, scheme-, and reference-independence of $\zeta_3/\epsilon$ (directly verified across all three helicity sectors!):** We prove symbolically from the 2-loop equal-mass sunset IBP reduction that $[2,2]$, $[1,3]$, and 1-/2-loop subdivergences inside $[3,1]$ cannot generate a $\zeta_3/\epsilon$ UV pole. In our explicit 12-graph $[3,1]$ calculation, both $1/\epsilon^3 = 0$ and $\zeta_3/\epsilon$ (`0`, `22`, `220`) are strictly identical between FDH ($D_s=4$) and CDR ($D_s=4-2\epsilon$), invariant under $\overline{\rm MS}$ vs $\Gamma(1+\epsilon)^3$, **and strictly invariant under changing spinor reference momenta to generic values where all six $\varepsilon_i\cdot\varepsilon_j \neq 0$**: `(--++)` keeps $1/\epsilon^3 = 0, \zeta_3/\epsilon = 0$ across `refs=(2,2,0,0), (3,3,1,1), (1,0,3,2)` and seeds `s1, s2` (FDH & CDR); `(-+++)` keeps $1/\epsilon^3 = 0, \zeta_3/\epsilon = 22$ across `refs=(2,0,0,0)` and `refs=(2,3,0,1)` (all 12 graphs, FDH); and `(++++)` keeps $1/\epsilon^3 = 0, \zeta_3/\epsilon = 220$ across `refs=(1,0,0,0)` and `refs=(1,2,3,0)` (all 12 graphs, 50 $\epsilon$-points, both FDH & CDR) — even while $1/\epsilon^2$, $\text{rat}/\epsilon$, $S_2/\epsilon$, and $\text{FDH}-\text{CDR}\,(1/\epsilon)$ all shift strongly!
4. **Honest scope on the sign of $c_1$:** Both `c_1 = -2` and `c_1 = +2` are reported explicitly. Matching `1712.03928` Eq. (`eq:nptKLT`) and `1706.01486` Table `tab:f3kltvalues` fixes $|c_1|=2$ unambiguously (exact $1/2$ factor checked numerically against `A4_F3_co`, `A4_YM_co`, and 1-loop `M_{4,0}^{(0,4), (1,3)}`), while fixing the overall relative sign between `1309.2498` Eq. (`SupergravityDivergence`) (which omits explicit factors of $i$), `1202.3423` Eq. (`DoubleCopy`) / Table I, and `1706.01486` Eq. (`eq:anomalousamp`) vs Table `tab:f3kltvalues` (where `(1,3)` and `(0,4)` carry opposite relative signs) involves convention choices we do not silently assume. Crucially, the ratio $0:1:2$, the magnitude $4/3$ on $(1,3)$ (neither $-1$ nor $0$), and the non-cancellation across the three sectors hold for **both** signs.

---

## 1. Status in the Literature (Triage, Checked Through Dec 2026)

We checked the primary arXiv TeX sources and confirmed that PC-003480 remained **open through December 2026**:
- **Bern, Kosower, and Parra-Martinez (`arXiv:1905.05151`, Sec. "Implications at higher loops"):** Showed 2-loop $n$-point anomalous amplitudes cancel with $S_{\rm ct}$ up to IR-$\mathcal{O}(\epsilon)$ cross terms, and explicitly stated regarding Eq. (`FourLoopDivergence`): *"The all-loop conjecture above implies that adding the counterterm would eliminate the anomalous amplitudes from this ultraviolet divergence. The fate of the nonanomalous superamplitude on the right-hand side of Eq. (FourLoopDivergence) remains to be computed explicitly."*
- **Bern, Carrasco, Chiodaroli, Johansson, and Roiban (`arXiv:2304.07392`, `supergravity.tex`):** Reviews the status without any recomputed four-loop pole.
- **Bossard and Stelle (`arXiv:2503.01648`, `Sugra50.tex`):** Explicitly states: *"Whether or not the insertion of an appropriate counterterm can make $N=4$ supergravity finite up to four loops remains to be seen..."*
- **Kallosh and Tseytlin (`arXiv:2602.01328v4`, Feb 2026, `2602.01328v4.tex`):** Requotes the bare four-loop divergence (noting a typo $(\kappa^2/2)^{10}$ instead of $(\kappa/2)^{10}$ in Eq. (`a9`)) and quotes `1712.03928` stating the reanalysis has not been performed.
- **Ciceri and Sahoo (`arXiv:2612.41288`, Dec 2026, `mainv1.tex`):** Constructs the bosonic 4-derivative deformations of $\mathcal{N}=4$ Poincaré supergravity from conformal supergravity (Eq. (`eq:purePHD`)), parametrized by a holomorphic function $\mathcal{H}(\tau)$, explicitly leaving fermionic terms and the matching of $\mathcal{H}(\tau)$ to $S_{\rm ct}$ as open future work (Sec. `conclusion`).
- **Carrasco, Lewandowski, and Pavao (`arXiv:2203.03592`, `f3Ladder.tex`):** Shows tree-level $\text{YM}+F^3$ is color-dual at $\mathcal{O}(\alpha'^1)$ at 3- and 4-point, while color-kinematics duality breaks at $\mathcal{O}(\alpha'^2)$ 4-point without additional $\mathrm{Tr}(F^4)$ counterterms (relevant to higher-order double-copy extensions of $\mathcal{O}_{F^3}$).

---

## 2. Method and Verification Chain

We implemented the exact 3-loop 4-point BCJ double copy (`arXiv:1202.3423` Eq. (`DoubleCopy`)) in $D = 4 - 2\epsilon$ dimensions over $\mathbb{F}_P$ ($P = 2^{61}-1$) in C++ (`code/run3l.cpp`, `code/run3l_opt.cpp`), pairing the 12 color-dual $\mathcal{N}=4$ SYM cubic numerators (`arXiv:1004.0476` / `1202.3423`) with reverse-mapped Feynman-gauge diagrams of pure Yang-Mills plus zero or one insertion of $\mathcal{L}_{F^3} = \frac{c_1}{6} f^{abc} F^a_\mu{}^\nu F^b_\nu{}^\rho F^c_\rho{}^\mu$ (`code/graphs3l.py`, `code/gen_diagrams.py`, `code/feyn_ym_f3.py`). All diagrams include ghosts ($V^{\rm ghost}_3 = -p_{\rm out}^\mu$), $V_4^{\rm YM}$, and $V_3^{F^3}$ through $V_6^{F^3}$ mapped onto the cubic topologies by their exact color trees, with small-momentum expansion to logarithmic order ($D^2 R^4$, `orderk=6`) and uniform-mass IR regulation ($m=1$), tensor-reduced and IBP-reduced onto the 5 exact 3-loop $K_4$ vacuum masters $M_0,\dots,M_4$ (plus factorized $V_1^3$ and $V_1 T_2$ products) with **zero unreduced integrals**. Exact rational functions in $\epsilon$ are reconstructed via rational interpolation + Wang reconstruction (`code/decode_exact.py`, `code/decode_r31_full.py`) and expanded symbolically in $\mathbb{Q}$ over $\{1, S_2, \zeta_2, \zeta_3, T_{1\epsilon}, \dots\}$ (normalized by $\Gamma(1+\epsilon)^3$).

Every component was independently verified:
1. **Color-dressed Feynman rules through $n=6$ (`code/feyn_ym_f3.py`):** Exact $D=6$ $SU(3)$ Berends-Giele all-leg gauge invariance for $n_{F^3}=0$ (`sign_v4ym=+1`: rel. GI $1.14\times10^{-15}$, $4.50\times10^{-16}$, $1.66\times10^{-14}$ at $n=4,5,6$) and $n_{F^3}=1$ (`(c3,c4,c5,c6)=(1,-1,1,-1)`: rel. GI $1.68\times10^{-15}$, $1.77\times10^{-15}$, $6.36\times10^{-14}$ at $n=4,5,6$). After stripping contracted propagator factors $(+i)^k$ for $k=0,1,2,3$, the effective vertex signs entering `run3l_opt.cpp` are $(+1, -1, -1, -1)$, verified line by line.
2. **Exact $[3,0]$ reproduction of `1202.3423` Table I (`data/res_30_EXACT_s1.txt`):** Dividing `run3l` output by $-16 = -(\sqrt{2})^8$ (8 cubic vertices at 3 loops, since $V_{3,c} = \sqrt{2}\,V_{3,\rm std}$) reproduces all **12/12** graph entries of Table I (`DiagramResultsTable`) exactly on both $1/\epsilon^3$ and $\zeta_3/\epsilon$:
   - `(a)-(d)`: $0$
   - `(e)`: $(263/768)\epsilon^{-3} + (-5551/768)\zeta_3\epsilon^{-1}$
   - `(f)`: $(-175/2304)\epsilon^{-3} + (593/288)\zeta_3\epsilon^{-1}$
   - `(g)`: $(-11/36)\epsilon^{-3} + (10769/2304)\zeta_3\epsilon^{-1}$
   - `(h)`: $(-3/32)\epsilon^{-3} + (3227/2304)\zeta_3\epsilon^{-1}$
   - `(i)`: $(17/128)\epsilon^{-3} + (-2087/2304)\zeta_3\epsilon^{-1}$
   - `(j)`: $(-15/32)\epsilon^{-3} + (101/12)\zeta_3\epsilon^{-1}$
   - `(k)`: $(5/64)\epsilon^{-3} + (-377/144)\zeta_3\epsilon^{-1}$
   - `(l)`: $(25/64)\epsilon^{-3} + (-835/144)\zeta_3\epsilon^{-1}$
   The sum vanishes identically in **FDH**, in **CDR**, for generic `(--++)` spinor reference momenta `refs=(1,0,3,2)` (`data/chk30_r1032_30.txt`), and for generic `(++++)` spinor reference momenta `refs=(1,2,3,0)` (`data/chk30_pppp_r1230.txt`, both FDH and CDR), where all $\varepsilon_i\cdot\varepsilon_j \neq 0$.
3. **Exact $F^3$, KLT, and `1309.2498` operator normalizations:** With $\varepsilon_i^- = \sqrt{2}|i\rangle[q|/[qi]$, $\varepsilon_i^+ = -\sqrt{2}|q\rangle[i|/\langle qi\rangle$ ($\varepsilon_i^-\cdot\varepsilon_i^+ = -1$), we checked to 15 digits:
   - $A_4^{\rm YM, c}(--++) = 2\,\text{PT} \implies A_4^{\rm YM, std} = \text{PT}$;
   - $V_3^{F^3,c}(---) = -\frac{1}{\sqrt{2}}\langle 12\rangle\langle 23\rangle\langle 31\rangle \implies A_3^{F^3,\rm std}(---) = -\frac{c_1}{2}\langle 12\rangle\langle 23\rangle\langle 31\rangle$;
   - $A_4^{F^3,\rm std}(----) = -c_1\frac{stu}{[12][23][34][41]}$, $A_4^{F^3,\rm std}(-+++) = +\frac{c_1}{2}\frac{([23][34][42])^2}{[12][23][34][41]}$;
   - KLT products $-is A_4^{\rm SYM}(1243) A_4^{F^3,\rm std}(1234)$ match `1706.01486` Table `tab:f3kltvalues` ($-i\widehat{M}_{4,0}^{(1,3)}$ and $+2i\widehat{M}_{4,0}^{(0,4)}$) and `1712.03928` Eq. (`eq:nptKLT`) ($M_{3,0}^{(0,3),\mathcal{O}} = i\delta^{(8)}(Q)$, $M_{4,0}^{(0,4),\mathcal{O}} = 2i\delta^{(8)}(Q)$) at $|c_1| = 2$;
   - `1309.2498` operators satisfy $\mathcal{O}^{--++} = 4s^2 t\,\text{PT}$, $\mathcal{O}^{-+++} = -12 st\,\mathrm{ref}_{-+++}$, $\mathcal{O}^{++++} = +3 st\,\mathrm{ref}_{++++}$, giving $-3\mathcal{O}^{-+++} = +36 st\,\mathrm{ref}_{-+++}$ and $+60\mathcal{O}^{++++} = +180 st\,\mathrm{ref}_{++++}$ (all verified to $10^{-15}$).
4. **Coupling and loop-factor accounting:** Replacing one Einstein 3-pt vertex ($\kappa/2$) by one 1-loop $S_{\rm ct}$ 3-pt vertex ($(\kappa/2)^3/(4\pi)^2$) multiplies the 3-loop prefactor $(\kappa/2)^8/(4\pi)^6$ by $(\kappa/2)^2/(4\pi)^2$, yielding $(\kappa/2)^{10}/(4\pi)^8$, identical to bare 4-loop $[4,0]$. Every cubic graph at 3 loops has 8 cubic vertices, so `run3l_opt / (-16)` matches `1202.3423` Table I normalization for both $n_{F^3}=0$ and $n_{F^3}=1$.

---

## 3. Exact 12-Graph $[3,1]$ Results (`orderk=6`, $D^2 R^4$, $c_1=1$)

Primary runs evaluated $50$ $\epsilon$-points (`eps_start=100003, eps_step=10007`) across the 4 graph batches `abcd`, `ef`, `gh`, `ijkl`, yielding max rational-function degrees $(15,10)$ in FDH and $(18,10)$ in CDR ($\ge 21$ redundant verification points out of $50$). All values below are divided by $-16$ (and by $st\,\mathrm{ref}$ for `(-+++)` and `(++++)`, by $\langle 12\rangle^2[34]^2$ for `(--++)`).

### 3.1 Summary of Total 12-Graph Sums

- **`(-+++)` (`mppp_s1`, `refs=(2,0,0,0)`):**
  - $1/\epsilon^3 = 0$, $\quad 1/\epsilon^2 = 0$ (specific to `refs=(2,0,0,0)`; see Section 3.3!)
  - FDH $1/\epsilon$: $\displaystyle \frac{15547}{248832} - \frac{30635}{27648} S_2 + 22\zeta_3$
  - CDR $1/\epsilon$: $\displaystyle -\frac{171077}{248832} - \frac{30635}{27648} S_2 + 22\zeta_3$
  - $\text{FDH} - \text{CDR}\,(1/\epsilon) = \frac{3}{4}$
  - Dividing $+22\zeta_3$ by $36$ (for $-3\mathcal{O}^{-+++} = +36\,st\,\mathrm{ref}_{-+++}$) gives **`+11/18`** at $c_1=1$ (**`±11/9 = ±(4/3)(11/12)`** at $c_1=\pm 2$).

- **`(++++)` (`pppp_s1`, `refs=(1,0,0,0)`, equivalently `(2,0,0,0)`):**
  - $1/\epsilon^3 = 0$, $\quad 1/\epsilon^2 = -\frac{43}{960}$ (both FDH and CDR; specific to `refs=(1,0,0,0)`, see Section 3.4!)
  - FDH $1/\epsilon$: $\displaystyle \frac{101402857}{119439360} - \frac{84587}{5184} S_2 + 220\zeta_3$
  - CDR $1/\epsilon$: $\displaystyle -\frac{832077431}{119439360} - \frac{84587}{5184} S_2 + 220\zeta_3$
  - $\text{FDH} - \text{CDR}\,(1/\epsilon) = \frac{360139}{46080}$
  - Dividing $+220\zeta_3$ by $180$ (for $+60\mathcal{O}^{++++} = +180\,st\,\mathrm{ref}_{++++}$) gives **`+11/9`** at $c_1=1$ (**`±22/9 = ±(8/3)(11/12)`** at $c_1=\pm 2$).

- **`(--++)` (`mmpp_s1_r1`, `mmpp_s1_r2`, `mmpp_s2_r1`, `mmpp_s1_r1032`):**
  - $1/\epsilon^3 = 0$ and $\zeta_3/\epsilon = 0$ across **all** reference choices (`r2200`, `r3311`, `r1032`), both kinematic seeds (`s1`, `s2`), and both schemes (FDH, CDR).
  - Exact 50-$\epsilon$ raw-master match: `SUM(r2200) == SUM(r3311)` is **`True`** in both FDH and CDR.
  - **Gauge-variance artifact from uniform-mass regulator:** `SUM(r2200) != SUM(r1032)` on $1/\epsilon^2$, $\text{rat}/\epsilon$, and $S_2/\epsilon$ (both FDH and CDR). For `r2200`/`r3311`, fitting seeds `s1` and `s2` gives:
    - $1/\epsilon^2 = -\frac{355}{27648} u - \frac{443}{17280}\frac{st}{u}$,
    - $\text{FDH} - \text{CDR}\,(1/\epsilon) = -\frac{805}{20736} u + \frac{1133}{103680}\frac{st}{u}$,
    manifestly breaking $t \leftrightarrow u$ symmetry! (In Section 4.2 we confirm this is caused by the uniform-mass regulator breaking Feynman-gauge Ward identities in the presence of non-canceling subdivergences.)

### 3.2 Per-Graph Poles (`(-+++)` at `refs=(2,0,0,0)` and `(++++)`, FDH, divided by $-16\,st\,\mathrm{ref}$)

| Graph | `(-+++)` $1/\epsilon^3$ | `(-+++)` $1/\epsilon^2$ | `(-+++)` $\zeta_3/\epsilon$ | `(++++)` $1/\epsilon^3$ | `(++++)` $1/\epsilon^2$ | `(++++)` $\zeta_3/\epsilon$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| (a) | $0$ | $0$ | $0$ | $107941/55296$ | $-677711/221184$ | $0$ |
| (b) | $0$ | $0$ | $0$ | $-35267/55296$ | $1261319/221184$ | $0$ |
| (c) | $0$ | $0$ | $0$ | $-1267/2304$ | $223651/221184$ | $-10651/3072$ |
| (d) | $0$ | $0$ | $0$ | $-641/1024$ | $-491449/221184$ | $0$ |
| (e) | $-87431/207360$ | $-10122427/33177600$ | $2970983/460800$ | $2790577/3317760$ | $-29436577/4147200$ | $1291379/28800$ |
| (f) | $39559/184320$ | $-4119131/5529600$ | $519571/57600$ | $1260917/1105920$ | $10805347/33177600$ | $17603729/460800$ |
| (g) | $25189/3317760$ | $20236037/22118400$ | $635641/46080$ | $-7628183/3317760$ | $38934193/11059200$ | $634637/9216$ |
| (h) | $1529/12288$ | $2827/77760$ | $722167/153600$ | $116891/110592$ | $37941437/39813120$ | $2051821/153600$ |
| (i) | $49763/663552$ | $786473/7962624$ | $2312369/230400$ | $-582559/663552$ | $7047839/7962624$ | $3568711/115200$ |
| (j) | $11309/27648$ | $463/1728$ | $-209/24$ | $-30401/36864$ | $-37435/55296$ | $9449/768$ |
| (k) | $-9689/82944$ | $-1159/20736$ | $-2579/576$ | $23609/165888$ | $167519/331776$ | $21479/4608$ |
| (l) | $-12119/41472$ | $-4397/20736$ | $-5077/576$ | $226571/331776$ | $75047/663552$ | $11821/1152$ |
| **Sum** | **$0$** | **$0$** | **$22$** | **$0$** | **$-43/960$** | **$220$** |

### 3.3 Decisive Generic-Reference Gauge Check on `(-+++)` (`refs=(2,3,0,1)`, all 12 graphs, 32 $\epsilon$-points, FDH)

Unlike `refs=(2,0,0,0)` (where $\varepsilon_i^+\cdot\varepsilon_j^+ = 0$ kills graphs `(a)`–`(d)`), generic `refs=(2,3,0,1)` makes **all 12 graphs `(a)`–`(l)` nonzero**, including $\zeta_3/\epsilon$ in graph `(c)` (`390761632/817666859` mod $P$) and completely different values in `(h)` (`804624363/716273017` vs `722167/153600`!). Summing all 12 graphs (`data/r31m_{a,b,c,d,ef,g,h,ijkl}_r2301.txt`, divided by $-16\,st\,\mathrm{ref}_{-+++}$):

| Pole term | `refs=(2,0,0,0)` (FDH) | `refs=(2,3,0,1)` (FDH) | Match? |
| :--- | :---: | :---: | :---: |
| $1/\epsilon^3$ | $0$ | **$0$** | **YES (exact)** |
| $1/\epsilon^2$ | $0$ | $-552784373/828749410$ | NO (uniform-mass artifact) |
| $\text{rat}/\epsilon$ | $15547/248832$ | $364317005/917896427$ | NO (uniform-mass artifact) |
| $S_2/\epsilon$ | $-30635/27648$ | `MOD:2034892845151589053` | NO (uniform-mass artifact) |
| $\zeta_3/\epsilon$ | **$22$** | **$22$** | **YES (exact integer!)** |

(Note: the partial 8-graph sum `(e)`–`(l)` alone had nonzero `1/eps^3 = -842411861/703717147` and `z3/eps = 100835339/135714572`, which were **exactly cancelled / restored** to `0` and `22` when `(a)`–`(d)` were added!) This provides a striking, direct 12-graph confirmation of our theorem: $1/\epsilon^3 = 0$ and $\zeta_3/\epsilon = 22$ are strictly gauge-invariant and subdivergence-free, whereas $1/\epsilon^2$, $\text{rat}/\epsilon$, and $S_2/\epsilon$ are contaminated by the uniform-mass regulator in the presence of non-canceling subdivergences.

### 3.4 Decisive Generic-Reference Gauge Check on `(++++)` (`refs=(1,2,3,0)`, all 12 graphs, 50 $\epsilon$-points, FDH & CDR)

In the primary `(++++)` run `pppp_s1` (`refs=(1,0,0,0)`, equivalently `(2,0,0,0)`), three legs share reference spinor $q=0$, causing 3 of the 6 polarization dot products to vanish ($\varepsilon_1^+\cdot\varepsilon_2^+ = \varepsilon_1^+\cdot\varepsilon_3^+ = \varepsilon_2^+\cdot\varepsilon_3^+ = 0$) with a reciprocal zero pair $(0,1)$. To test full reference-momentum independence on `(++++)`, we ran all 12 graphs `(a)`–`(l)` at the cyclic generic reference choice `refs=(1,2,3,0)` (`data/r31_{abcd,ef,gh,ijkl}_pppp_s1_r1230.txt`, 50 $\epsilon$-points, both FDH and CDR), where **all 6 of 6** polarization dot products $\varepsilon_i^+\cdot\varepsilon_j^+ \neq 0$ and there are no reciprocal $\varepsilon_i\cdot k_j = \varepsilon_j\cdot k_i = 0$ pairs.

Every individual graph shifts strongly to reference-dependent kinematic values modulo $P = 2^{61}-1$ (e.g., in FDH, graph `(c)` $\zeta_3/\epsilon$ shifts from `-10651/3072` to `-274539948/388838687`, and graph `(e)` shifts from `1291379/28800` to `-191941476/541881205`). Moreover, the partial sums are individually nonzero and reference-dependent on both $1/\epsilon^3$ and $\zeta_3/\epsilon$:
- `SUM(a-d)` (FDH): $1/\epsilon^3 = \text{MOD:}1606388776841242962$, $\quad \zeta_3/\epsilon = -274539948/388838687$,
- `SUM(e-l)` (FDH): $1/\epsilon^3 = \text{MOD:}699454232372450989$, $\quad \zeta_3/\epsilon = \text{MOD:}465822813777163002$.

Yet summing all 12 graphs `(a)`–`(l)` (divided by $-16\,st\,\mathrm{ref}_{++++}$; max rational-function degrees `[(16,10), (13,7), (16,10), (13,7), (11,6)]` in FDH and `[(19,10), (16,7), (19,10), (16,7), (13,6)]` in CDR, $\ge 20$ redundant verification points, exact stability across `n_eps = 35, 42, 50`) yields:

| Pole term | `refs=(1,0,0,0)` (FDH / CDR) | `refs=(1,2,3,0)` (FDH / CDR) | Match? |
| :--- | :---: | :---: | :---: |
| $1/\epsilon^4$ | $0$ / $0$ | **$0$ / $0$** | **YES (exact)** |
| $1/\epsilon^3$ | $0$ / $0$ | **$0$ / $0$** | **YES (exact)** |
| $1/\epsilon^2$ | $-43/960$ (both) | $-522476981/747389270$ (both) | NO (uniform-mass artifact) |
| $\text{rat}/\epsilon$ (FDH) | $101402857/119439360$ | `MOD:1085086002117272780` | NO (uniform-mass artifact) |
| $\text{rat}/\epsilon$ (CDR) | $-832077431/119439360$ | $1028428696/405617909$ | NO (uniform-mass artifact) |
| $\text{FDH}-\text{CDR}\,(1/\epsilon)$ | $360139/46080$ | `MOD:534437620358858052` | NO (uniform-mass artifact) |
| $S_2/\epsilon$ | $-84587/5184$ (both) | $160521425/748101164$ (both) | NO (uniform-mass artifact) |
| $\zeta_3/\epsilon$ | **$220$ / $220$** | **$220$ / $220$** | **YES (exact integer!)** |

Thus, across all three helicity sectors `(--++)`, `(-+++)`, and `(++++)`, both $1/\epsilon^3 = 0$ and the $\zeta_3/\epsilon$ values (`0`, `22`, `220`) — and hence the `0 : 1 : 2` ratio and the `(++++)` shift $\pm 22/9$ at $|c_1|=2$ — are directly confirmed to be independent of spinor reference momenta as well as FDH vs CDR.

---

## 4. Auxiliary Checks: `orderk=4`, 2-Loop Ward Identities, and Transcendental-Weight Proof

### 4.1 $[3,1]$ at `orderk=4` ($m^2 R^4$ mass-dependent divergence, raw before $/-16$)
- `(--++)` (`r2200 == r3311`, seeds `s1 == s2`):
  - FDH: $\frac{155}{432}\epsilon^{-3} + \frac{70735}{20736}\epsilon^{-2} + \left(\frac{1434877}{124416} - \frac{13841}{432}S_2 - \frac{2243}{144}\zeta_3\right)\epsilon^{-1}$
  - CDR: $\frac{155}{432}\epsilon^{-3} + \frac{56383}{20736}\epsilon^{-2} + \left(\frac{744685}{124416} - \frac{13841}{432}S_2 - \frac{2243}{144}\zeta_3\right)\epsilon^{-1}$
  - `r1032` differs even at $\epsilon^{-3}$ ($1020300841/896391332$), confirming the uniform-mass term breaks gauge invariance on $m^2 R^4$ quadratic divergences.
- `(-+++)`: identically $0$ on all 12 graphs (`refs=(2,0,0,0)`).
- `(++++)` (divided by $\mathrm{ref}_{++++}\cdot(s^2+t^2+u^2)/(-u)$):
  - `refs=(1,0,0,0)` (`r31_k4_pppp_s1.txt`):
    - FDH: $\frac{79}{432}\epsilon^{-3} + \frac{92903}{41472}\epsilon^{-2} + \left(\frac{393815}{82944} - \frac{359}{16}S_2 - \frac{605}{96}\zeta_3\right)\epsilon^{-1}$
    - CDR: $\frac{79}{432}\epsilon^{-3} + \frac{84599}{41472}\epsilon^{-2} + \left(\frac{50519}{82944} - \frac{359}{16}S_2 - \frac{605}{96}\zeta_3\right)\epsilon^{-1}$
  - `refs=(1,2,3,0)` (`r31_k4_pppp_s1_r1230.txt`, 35 $\epsilon$-points, FDH & CDR) differs even at $\epsilon^{-3}$ (`-34813427/464857176`) and $\zeta_3/\epsilon$ (`708742484/871031247`), mirroring `r31_k4_mmpp_s1_r1032.txt` on mass-dependent $m^2 R^4$ divergences — in sharp contrast to the exact reference-invariance of $1/\epsilon^3 = 0$ and $\zeta_3/\epsilon = 220$ at logarithmic order `orderk=6` ($D^2 R^4$).

### 4.2 Two-Loop $[2,0]$, $[2,1]$ and Longitudinal Ward Identity (`code/gen_2l.py`, `code/run2l.cpp`, `code/run2l_ward.cpp`)
Using the planar double box $P$ and true nonplanar crossed double box $NP$ (SU(2) Jacobi $c_{NP} - c_T + c_U = 0$):
- Pure $[2,0]$ (`r20n_k2_r1`, `r20n_k4_r1`): $1/\epsilon^2 = 1/\epsilon = 0$ (FDH and CDR).
- $[2,1]$ at `orderk=4` (total loop order 3, $R^4$): $1/\epsilon^2 = 0$ and $\text{FDH} = \text{CDR}$ in all runs; `(-+++)` gives $0$; `(++++)` gives $-\frac{29}{144}\frac{s^2+t^2+u^2}{-u}\mathrm{ref}_{++++}/\epsilon$ at `refs=(1,0,0,0)` (`r21n_k4_pppp`) but shifts strongly at generic `refs=(1,2,3,0)` (`r21n_k4_pppp_r1230`, `MOD:909000044211934894`); `(--++)` gives $+\frac{1}{36}/\epsilon$ for `r2200`, `r3311`, and seed `s2`, but differs for `r1200`.
- **Longitudinal Ward identity ($\varepsilon_0 = k_0$):** `w20_k2 = 0` and `w20_k4 = 0` on both $1/\epsilon^2$ and $1/\epsilon$, whereas **`w21_k4` gives $1/\epsilon^2 = 0$ and $1/\epsilon \neq 0$** (`711912617/352625798` mod $P$). Similarly, in the `L+++` sector, `w21_k4_ppp` vanishes only trivially at `refs=(1,0,0,0)` (where legs 1,2,3 share reference 0 so all $\varepsilon_i^+\cdot\varepsilon_j^+ = \varepsilon_i^+\cdot k_0 = 0$), while at generic `refs=(1,2,3,0)` **`w21_k4_ppp_r1230` gives $1/\epsilon^2 = 0$ and $1/\epsilon = 231946418/721990381 \neq 0$** (FDH & CDR). This directly explains why `[3,0]` passes generic references (`SUM = 0` for both `(--++)` and `(++++)`) while `[3,1]` exhibits `refs`-dependence on $1/\epsilon^2$, $\text{rat}/\epsilon$, and $S_2/\epsilon$ across all three helicity sectors whenever 1-loop subdivergences do not cancel!

### 4.3 Transcendental-Weight Proof (Why $[2,2]$, $[1,3]$, and Subdivergences Cannot Shift $\zeta_3/\epsilon$)
In $D = 4 - 2\epsilon$, equal-mass 1- and 2-loop vacuum masters expand (normalized by $\Gamma(1+\epsilon)^L$) as:
$$V_1(1) = -\frac{1}{\epsilon} - 1 - \epsilon + \mathcal{O}(\epsilon^2), \qquad T_2(2,1,1) = \frac{1}{2\epsilon^2} + \frac{1}{2\epsilon} + \left(\frac{1}{2} - \frac{9}{2}S_2\right) + \mathcal{O}(\epsilon),$$
$$T_2(1,1,1) = -\frac{3}{2\epsilon^2} - \frac{9}{2\epsilon} + \left(-\frac{21}{2} + \frac{27}{2}S_2\right) + \mathcal{O}(\epsilon)$$
(verified numerically to $40$ digits, diff $4.59\times 10^{-41}$), and symbolic 2-loop IBP reduction (`reproduce_summary.py`, checked through $a+b+c = 6$) has denominators involving only $(D-2), (D-3)$ and integers (no $1/(D-4)$ poles), e.g., $T_2(2,1,1) = -\frac{D-3}{3}T_{111}$, $T_2(2,2,1) = \frac{(D-3)(D-2)}{9}T_{111} + \frac{(D-2)^2}{12}V_1^2$. Consequently:
- $[1,3]$ (1-loop with 3 local $S_{\rm ct}$ vertices): at most weight 0 at $1/\epsilon$ (no $\zeta_3/\epsilon$).
- $[2,2]$ (2-loop with 2 local $S_{\rm ct}$ vertices): at most weight 0 at $1/\epsilon$ and weight 2 ($S_2$) at $\epsilon^0$ (no $\zeta_3/\epsilon$).
- 1- and 2-loop subdivergence subtractions inside $[3,1]$ (`1202.3423` Eq. (`SubtractedDefinition`)): `Div[I_2]` has no $\zeta_3$, and inserting `Div[I_1] = c_1/\epsilon` into a 2-loop equal-mass integral hits at most $S_2$ at $\epsilon^0$ — never $\zeta_3/\epsilon$.
- $\overline{\rm MS}$ vs $\Gamma(1+\epsilon)^3$: since $\big(e^{\gamma_E\epsilon}\Gamma(1+\epsilon)\big)^3 = 1 + \frac{3}{2}\zeta_2\epsilon^2 - \zeta_3\epsilon^3 + \dots$, shifting from $\Gamma(1+\epsilon)^3$ to $\overline{\rm MS}$ shifts $1/\epsilon$ at most by $\frac{3}{2}\zeta_2\cdot(\text{coeff of }\epsilon^{-3})$ and cannot shift $\zeta_3/\epsilon$.
- Scale dependence: assigning $\mu^{2\epsilon}$ to each explicit loop (and $\mu^0$ to $S_{\rm ct}$) gives $\text{coeff}(\ln\mu^2) = 4c_{4,0} + 3c_{3,1} + 2c_{2,2} + c_{1,3}$ on the $1/\epsilon$ pole.

---

## 5. What Remains Open for the Full Nonlinear $S_{\rm ct} = -\Gamma_{\rm U(1)}^{\rm local}$

1. **4-point and higher-point difference $\Delta S = S_{\rm ct} + \mathcal{O}_{F^3}$:** Comparing `1712.03928` Eq. (`eq:countertermaction`) ($1 - \log(1-t) = 1 + t + \frac{1}{2}t^2 + \dots$) and Eq. (`eq:cttermKLT`) ($(1-t)^{-1} = 1 + t + t^2 + \dots$), the difference $\Delta S = S_{\rm ct} + \mathcal{O}_{F^3}$ begins at 4-point with $\mathcal{H}_\Delta(t) = +\frac{1}{4(4\pi)^2}t^2 + \mathcal{O}(t^3)$ (carrying $q_{U(1)} = \pm 4$, plus $\mathcal{D}\mathcal{H}_\Delta \propto t$ on $F^-F^-C^-$ and $\mathcal{D}^2\mathcal{H}_\Delta \propto 1$ on $(F^-)^4$ in `2612.41288` Eq. (`eq:purePHD`)). Three-loop diagrams with one $\Delta S_4$ vertex can contribute a $\zeta_3/\epsilon$ pole directly to $M^{(0,4)}$ (and potentially to $M^{(1,3)}$ and $M^{(2,2)}$ via $U(1)$-violating subdiagrams).
2. **Recursive subdivergence subtraction $\mathcal{S}[\ldots]$ for rational, $1/\epsilon^2$, and $S_2/\epsilon$ poles of $[3,1]$:** Required to eliminate the uniform-mass Ward-identity violation documented in Sections 3.1, 3.3, and 4.2 and extract the true gauge-invariant rational/$S_2$/$1/\epsilon^2$ coefficients (plus FDH vs CDR scheme conversion).
3. **$[2,2]$ and $[1,3]$ contributions at total loop order 4:** Zero contribution to $\zeta_3/\epsilon$, but generically nonzero rational, $1/\epsilon^2$, and $S_2/\epsilon$ contributions.
4. **Off-shell supersymmetric / fermionic completion of $S_{\rm ct}$:** Left open in `2612.41288` (Dec 2026).

---

## 6. Reproducibility

From the submission directory (1 CPU thread, ~1.5 minutes, reproduces `summary_results.json` and asserts every exact result above, including the 12-graph `(++++)` `refs=(1,2,3,0)` FDH & CDR check):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 reproduce_summary.py
```

To regenerate the 12-graph generic-reference `(++++)` modular data (`refs=(1,2,3,0)`, 50 $\epsilon$-points, both FDH and CDR) from scratch from the submission directory using the optimized C++ evaluator `code/run3l_opt.cpp` (bit-for-bit identical to `code/run3l.cpp`):
```bash
g++ -O3 -march=native -std=c++17 code/run3l_opt.cpp -o run3l_opt
./run3l_opt --data-dir data --nf3 1 --orderk 6 --graph abcd --eps-start 100003 --eps-step 10007 --eps-count 50 --ds both -v \
  --job ++++ 1 2 3 0 1 data/r31_abcd_pppp_s1_r1230.txt
./run3l_opt --data-dir data --nf3 1 --orderk 6 --graph ef   --eps-start 100003 --eps-step 10007 --eps-count 50 --ds both -v \
  --job ++++ 1 2 3 0 1 data/r31_ef_pppp_s1_r1230.txt
./run3l_opt --data-dir data --nf3 1 --orderk 6 --graph gh   --eps-start 100003 --eps-step 10007 --eps-count 50 --ds both -v \
  --job ++++ 1 2 3 0 1 data/r31_gh_pppp_s1_r1230.txt
./run3l_opt --data-dir data --nf3 1 --orderk 6 --graph ijkl --eps-start 100003 --eps-step 10007 --eps-count 50 --ds both -v \
  --job ++++ 1 2 3 0 1 data/r31_ijkl_pppp_s1_r1230.txt
```
(The primary `(++++)` data `data/r31_{abcd,ef,gh,ijkl}_pppp_s1.txt` are reproduced by the same four commands with `--job ++++ 1 0 0 0 1`.)

Key files in the submission directory:
- `solution.md` — this report
- `result.json` — machine-readable verdict, claim, and verification summary
- `reproduce_summary.py` — self-contained 1-thread exact verifier
- `summary_results.json` — machine-readable exact results
- `code/` — `graphs3l.py`, `gen_diagrams.py`, `run3l.cpp`, `run3l_opt.cpp`, `decode_exact.py`, `decode_r31_full.py`, `gen_2l.py`, `run2l.cpp`, `run2l_ward.cpp`, `feyn_ym_f3.py`, `loop12_check.py`
- `data/` — compact exact modular outputs (`res_30_EXACT_s1.txt`, `chk30_r1032_30.txt`, `chk30_pppp_r1230.txt`, `r31_*_*.txt` including `r31_{abcd,ef,gh,ijkl}_pppp_s1_r1230.txt`, `r31m_*_r2301.txt`, `r31_k4_*.txt` including `r31_k4_pppp_s1_r1230.txt`, `r20n_*.txt`, `r21n_*.txt` including `r21n_k4_pppp_r1230.txt`, `w20_*.txt`, `w21_*.txt` including `w21_k4_ppp_r1230.txt`, `graphs3l_diags.txt`, `graphs2l_diags.txt`, `perms3l.txt`)

## 7. Sources

Primary arXiv sources consulted directly:
1. Z. Bern, J. Parra-Martinez, and R. Roiban, *"Canceling the $U(1)$ Anomaly in the $S$ Matrix of $N=4$ Supergravity"*, `arXiv:1712.03928` (Phys. Rev. Lett. 121, 101604 (2018)).
2. Z. Bern, S. Davies, T. Dennen, and Y.-t. Huang, *"Absence of Three-Loop Four-Point Divergences in $N=4$ Supergravity"*, `arXiv:1202.3423` (Phys. Rev. Lett. 108, 201301 (2012)).
3. Z. Bern, S. Davies, T. Dennen, A. V. Smirnov, and V. A. Smirnov, *"Ultraviolet Properties of $N=4$ Supergravity at Four Loops"*, `arXiv:1309.2498` (Phys. Rev. Lett. 111, 231302 (2013)).
4. J. J. M. Carrasco, R. Kallosh, R. Roiban, and A. A. Tseytlin, *"On the $U(1)$ duality anomaly and the S-matrix of $N=4$ supergravity"*, `arXiv:1303.6219` (JHEP 07 (2013) 029).
5. J. Broedel and L. J. Dixon, *"Color-kinematics duality and double-copy construction for amplitudes from higher-dimension operators"*, `arXiv:1208.0876`.
6. Z. Bern, A. Edison, D. Kosower, and J. Parra-Martinez, *"Curvature-squared multiplets, evanescent effects, and the $U(1)$ anomaly in $N=4$ supergravity"*, `arXiv:1706.01486` (Phys. Rev. D 96, 066004 (2017)).
7. Z. Bern, D. Kosower, and J. Parra-Martinez, *"Two-loop $n$-point anomalous amplitudes in $N=4$ supergravity"*, `arXiv:1905.05151` (Proc. Roy. Soc. Lond. A 476, 20190722 (2020)).
8. J. J. M. Carrasco, M. Lewandowski, and N. H. Pavao, *"The Color-Dual Fates of $F^3$, $R^3$, and $\mathcal{N}=4$ Supergravity"*, `arXiv:2203.03592`.
9. Z. Bern, J. J. Carrasco, M. Chiodaroli, H. Johansson, and R. Roiban, *"Supergravity amplitudes, the double copy and ultraviolet behavior"*, `arXiv:2304.07392`.
10. G. Bossard and K. S. Stelle, *"The Ultraviolet Problem in Supergravity"*, `arXiv:2503.01648`.
11. R. Kallosh and A. A. Tseytlin, *"On anomaly-free 4d $\mathcal{N}=4$ and 6d $(2,0)$ conformal supergravities and UV finiteness of Poincaré supergravities"*, `arXiv:2602.01328v4` (Feb 2026).
12. F. Ciceri and B. Sahoo, *"Higher-derivative $N=4$ supergravity from conformal supergravity"*, `arXiv:2612.41288` (Dec 2026).
