# Continuum Normalization of Hot-QCD Topological Susceptibility Across Temperatures (PC-013894)

**Verdict:** `partial` (quantitative cross-formulation scheme alignment, artifact diagnosis, $N_f = 2+1 \to 2+1+1$ massive-charm matching, $\overline{\rm MS}$ DIGA $K$-factors, and a reconciled continuum curve on $T = 155\text{–}1000\text{ MeV}$ with explicit systematic budget; new first-principles lattice simulations are not performed here, so an independent continuum-extrapolated chiral-fermion curve covering $300\text{–}1000\text{ MeV}$ remains open).

---

## 1. Executive Summary & Common Physical Scheme

We reconcile published lattice determinations of the equilibrium pure-QCD ($\alpha_{\rm em} = 0$, $\theta = 0$, $\mu_q = 0$) continuum, infinite-volume topological susceptibility $\chi(T) = \lim_{V_4 \to \infty} \langle Q^2 \rangle_{\theta=0}/V_4$ from $T_c \simeq 155\text{ MeV}$ to $T = 1\text{ GeV}$ across staggered fixed-sector/eigenvalue-reweighted, staggered HISQ, staggered spectral-projector (SP), staggered parallel-tempering-on-boundary-conditions (PTBC), Wilson-clover twisted-mass (WTM), optimal/Möbius domain-wall (DWF/MDWF), and dynamical overlap formulations.

**Explicit common scheme:**
- Degenerate light quarks $m_u = m_d = m_\ell^{\rm phys}$ with physical strange-to-light mass ratio $H_{\rm phys}^{-1} \equiv m_s / m_\ell^{\rm phys} = 27.42(12)$ (as quoted in Ding et al., arXiv:2611.09150), and $\overline{\rm MS}$ scales $m_\ell(2\text{ GeV}) = 3.427(51)\text{ MeV}$ (quoted in Kotov et al., arXiv:2502.15407), $m_s(2\text{ GeV}) = 93.6\text{ MeV}$ (quoted in Petreczky et al., arXiv:1606.03145), $\bar m_c(\bar m_c) = 1.27(2)\text{ GeV}$, $\bar m_b(\bar m_b) = 4.18\text{ GeV}$, and $\alpha_s^{(5)}(M_Z) = 0.1180(9)$ ($M_Z = 91.1876\text{ GeV}$), which yield 4-loop matched $\Lambda_{\overline{\rm MS}}^{(5)} = 208.6(10.5)\text{ MeV}$, $\Lambda_{\overline{\rm MS}}^{(4)} = 290.4(13.1)\text{ MeV}$ (consistent with $\Lambda_{\overline{\rm MS}}^{(4)} = 292(16)\text{ MeV}$ in Boccaletti & Nógrádi, arXiv:2001.03383), $\Lambda_{\overline{\rm MS}}^{(3)} = 333.0(13.3)\text{ MeV}$, and $\alpha_s^{(3)}(1.5\text{ GeV}) = 0.3465$ (cf. $0.336^{+0.012}_{-0.008}$ used in arXiv:1606.03145).
- Flavor threshold: $N_f = 2+1$ for $T \le 250\text{ MeV}$ and $N_f = 2+1+1$ (physical dynamical charm) for $T > 250\text{ MeV}$, with explicit conversion columns for pure $N_f = 2+1$, pure $N_f = 2+1+1$, and physical isospin-broken ($m_u \ne m_d$) QCD.
- Isospin-breaking relation using $z = m_u/m_d = 0.48(3)$ (Grilli di Cortona et al., arXiv:1511.02867):
  - Two-flavor LO ChPT / leading DIGA:
    $$f_{\rm IB}^{(2f)} = \frac{4z}{(1+z)^2} = 0.8766 \pm 0.0192, \qquad \big[f_{\rm IB}^{(2f)}\big]^{1/4} = 0.9676 \pm 0.0053.$$
  - Three-flavor LO ChPT ($\chi \propto \Sigma / (m_u^{-1} + m_d^{-1} + m_s^{-1})$, with $m_u = \frac{2z}{1+z}m_\ell$, $m_d = \frac{2}{1+z}m_\ell$, $m_s = m_\ell/H_{\rm phys}$):
    $$f_{\rm IB}^{(3f)} = \frac{2z(2 + H_{\rm phys})}{(1+z)^2 + 2z H_{\rm phys}} = 0.8785 \pm 0.0190, \qquad \big[f_{\rm IB}^{(3f)}\big]^{1/4} = 0.9681 \pm 0.0052.$$
  - BMWc (arXiv:1606.07494, Table S9) multiplies its isospin-symmetric curve by the rounded constant $0.8800$ ($0.88^{1/4} = 0.9685$, $+0.39\%$ in $\chi$ relative to $f_{\rm IB}^{(2f)}$). We also note a header sign typo in arXiv:1606.07494 Table S9 (`som_ana.tex`), which labels the column `$-\log_{10}(\chi\,[\text{fm}^{-4}])$` while tabulating negative values ($\log_{10}(\chi\,[\text{fm}^{-4}]) = -1.66(5)$ at $100\text{ MeV}$ gives $\chi^{1/4} = 75.89(2.18)\text{ MeV}$, matching $T=0$ ChPT).

**Headline results:**
1. **Scheme alignment collapses the apparent staggered discrepancy.** After removing BMWc's $0.88$ isospin-breaking factor, shifting $H_{\rm sim}^{-1} \to 27.42$ via the non-perturbative chiral response $\mathcal{C}_{\rm top}(T) = \partial \ln \chi / \partial \ln m_\ell$ (arXiv:2611.09150), and applying the $N_f = 2+1 \to 2+1+1$ massive-charm matching factor $R_c(T)$, the Petreczky et al. (2016) vs. BMWc (2016) tension drops from $+1.75\sigma$ ($200\text{ MeV}$), $+2.95\sigma$ ($300$), $+2.04\sigma$ ($350$), $+1.37\sigma$ ($420$), $+0.97\sigma$ ($500$) to $-0.03\sigma$, $+1.48\sigma$, $+0.78\sigma$, $+0.23\sigma$, $-0.12\sigma$.
2. **Independent chiral and PTBC checks agree with the reconciled baseline.** Gavai et al. (2025, MDWF $N_\tau=8$ + overlap $Q$, $159\text{–}186\text{ MeV}$), Fodor et al. (2025, dynamical overlap slab $N_t=8$, $134.6\text{–}164.4\text{ MeV}$), Ding et al. (2026, HISQ continuum anchor at $210.8\text{ MeV}$), and Bonanno et al. (2024, PTBC gluonic continuum at $570\text{ MeV}$: $6.2(1.2)\text{ MeV}$ in $N_f=2+1 \to 5.72(1.11)\text{ MeV}$ in $N_f=2+1+1$) all lie within $[-1.61\sigma, +1.43\sigma]$ of BMWc (iso-symmetric).
3. **Quantitative root causes identified for discordant outliers.**
   - *Kotov et al. (2025, WTM, arXiv:2502.15407):* (a) Fig. 11 plots BMWc Table S9 *with* the $0.88$ IB factor still inside (max $|\text{plotted}/\text{Table S9} - 1| = 0.0000$ across all 8 extracted points, $170\text{–}600\text{ MeV}$) against isospin-symmetric WTM; (b) linear-$a^2$ extrapolations of $\chi_{\rm ferm}^{1/4}$ undershoot BMWc iso-symmetric by $-2.2\sigma$ ($300\text{ MeV}$), $-7.9\sigma$ ($400$), $-9.2\sigma$ ($500$, $\chi^2/\text{dof} = 9.22/1$), and $-10.0\sigma$ ($600$), consistent with a strongly concave-up Wilson-broken-zero-mode (WBZM) scaling $(1 + c^2 a^4 / m_\ell^2)^{-1/4}$ and severely sparse true $|Q|\ge 1$ counts on D96 ($N=1000$: $2.1$ at $347\text{ MeV}$, $0.31$ at $433\text{ MeV}$, $0.028$ at $578\text{ MeV}$); (c) a WBZM geometric-mean diagnostic $\chi_{\rm geom}^{1/4} = (\chi_{\rm gluo}^{1/4}\chi_{\rm ferm}^{1/4})^{1/2}$ yields $\text{geom}/\text{BMWc} \in [1.23, 1.70]$ across all 20 matched points ($154\text{–}578\text{ MeV}$) even where $\chi_{\rm gluo}^{1/4}/\chi_{\rm ferm}^{1/4}$ reaches $16.65\times$, with implied $\lambda_W(T=300\text{ MeV})$ scaling cleanly as $O(a^2)$ ($\lambda_W/a^2 = 6606, 7524, 6958\text{ MeV/fm}^2$ on D96, C80, B64).
   - *TWQCD (2022, optimal DWF, arXiv:2204.01556):* $4.20\text{–}6.17\times$ excess in $\chi^{1/4}$ ($312\text{–}1448\times$ in $\chi$) at $T = 310\text{–}516\text{ MeV}$ ($+23.6\sigma$ to $+55.1\sigma$). Inverting TWQCD's own Eq. (\ref{eq:W2}) ($W^{(2)}(\epsilon_{\rm eff})^{-1} = \chi_{\rm TW}/\chi_{\rm BMWc,iso}$) yields $\epsilon_{\rm eff} = 0.0131\text{–}0.0362$ for $T \ge 310\text{ MeV}$, matching their Zolotarev cutoff $\lambda_{\min} = 0.05$ ($40\times$ larger than $m_{ud}a = 0.00125$ at $\beta = 6.20$, where their Sec. VI confirms $0/78$ nontrivial configs retained a sea zero mode), compounded by $N_t = 6$ above $390\text{ MeV}$ and $\sqrt{8t}\,T = 2.0\text{–}6.7$.
   - *JLQCD (2026, preliminary MDWF, arXiv:2603.23022):* At $T = 250\text{ MeV}$, the finest large-volume point $64^3\times 16$ ($\chi^{1/4} = 26.26 \pm 1.29\text{ MeV}$) agrees with BMWc iso-symmetric ($26.54 \pm 0.91\text{ MeV}$), whereas naive continuum extrapolations of the 3 large-volume points ($N_t = 10,12,16$ at fixed $t/a^2 = 5.0$, unrounded $Q$, fixed $L_s = 12$) drop sharply below BMWc ($14.80 \pm 1.93\text{ MeV}$ linear-$a^2$, $11.71 \pm 3.14$ 2-pt $a^2$, $-6.55 \pm 3.54$ linear-$a$, and negative in $\chi$ vs. $a^2, a^4$).
4. **Charm-quark matching & DIGA audit.** Across $250\text{–}1000\text{ MeV}$, 1-loop massive-charm matching (using the exact Dunne–Hur–Lee–Min fermion determinant from arXiv:hep-th/0410190 and Boccaletti–Nógrádi screening from arXiv:2001.03383) yields a *suppression* $R_c(T) = \chi_{2+1+1}/\chi_{2+1} = 0.9647$ ($250\text{ MeV}$) $\to 0.9346$ ($300$) $\to 0.7370$ ($500$) $\to 0.5339$ ($1000\text{ MeV}$). We flag that Petreczky et al.'s (2016) remark quoting an `~11%` *increase* at $T = 1\text{ GeV}$ for light charm is inconsistent with matched $\Lambda_{\overline{\rm MS}}^{(4)} = 290.4\text{ MeV}$ vs. $\Lambda_{\overline{\rm MS}}^{(3)} = 333.0\text{ MeV}$ (which gives $\chi_4/\chi_3 = 0.5357$ at 2-loop $\overline{\rm MS}$ DIGA, matching our massive-charm $R_c = 0.5339$); holding $\Lambda = 332\text{ MeV}$ fixed across $N_f = 3,4$ instead reproduces $(\chi_4/\chi_3)^{1/4} = 1.0941$ ($+9.4\%$).
5. **Reconciled curve & slope.** Fitting $\chi_{\rm iso}^{1/4}(T) = A(T/400\text{ MeV})^{-b}$ to the reconciled curve yields $A = 10.46 \pm 0.23\text{ MeV}$, $b = 1.89 \pm 0.10$ ($\chi^2/\text{dof} = 0.07/6$) on $300\text{–}600\text{ MeV}$ and $b = 1.89 \pm 0.06$ ($\chi^2/\text{dof} = 0.08/9$) on $300\text{–}1000\text{ MeV}$ (fixed $b=2$: $A = 10.55 \pm 0.22\text{ MeV}$, $\chi^2/\text{dof} = 1.29/7$). Relative to 2-loop Boccaletti–Nógrádi $\overline{\rm MS}$ DIGA ($c_2^{\overline{\rm MS}} = 0.26144360$), $K_4(T) = \chi_{\rm lat}/\chi_{\rm DIGA}^{(4)}$ runs from $6.54 \pm 1.00$ ($\Lambda$: $[4.50, 9.72]$) at $400\text{ MeV}$ to $11.84 \pm 4.09$ ($[8.18, 17.55]$) at $1000\text{ MeV}$.

---

## 2. Verification of Semi-Classical Ingredients & Convergence Checks

### 2.1 Exact DHLM Massive-Quark Instanton Determinant (arXiv:hep-th/0410190)

The exact one-loop scalar action $\tilde\Gamma^S_{\rm ren}(m\rho)$ enters the Dirac quark weight via $e^{-\Gamma^F_{\rm ren}(A;m)} = (m\rho)(\mu\rho)^{-2/3} e^{2\tilde\Gamma^S_{\rm ren}(m\rho)}$. We extracted all 36 Mathematica `Mdot` points ($m\rho \in [0, 3.0]$) from `figure1.eps` of arXiv:hep-th/0410190 (axis calibration max residual $1.4\times 10^{-15}$ in $x$, $2.6\times 10^{-6}$ in $y$), pinned $m=0$ to exact $\alpha(1/2) = \frac{1}{6} - \frac{1}{6}\ln 2 - \frac{17}{72} - 2\zeta'(-1) = 0.1458733129$, and matched smoothly at $x = 3.0$ to the Schwinger–DeWitt series ($-\frac{1}{6}\ln x - \frac{1}{75 x^2} - \frac{17}{735 x^4} + \frac{232}{2835 x^6} - \frac{7916}{148225 x^8}$: `fig1` $-0.185462$ vs. series $-0.184765$, diff $-6.97\times 10^{-4}$).

As an independent check, we solved the log-radial transform ($t = \ln r$, $u = r S'$) of Eq. (nonlinear) in arXiv:hep-th/0410190,
$$u'_i(t) = -u_i^2 - 2 z \frac{I'_{\nu_i}(z)}{I_{\nu_i}(z)} u_i + \frac{r^2}{r^2+1}\!\left(c_i - \frac{3}{r^2+1}\right), \qquad z = m r,$$
with analytic large-$r$ tail $\int_{R_{\max}}^\infty (u_1 + u_2)\,dt = -1/(m R_{\max}^3)$ (note the $O(z^{-3})$ terms from $b_2 - b_1$ and $-u_1^2 - u_2^2$ cancel identically, leaving $-3/(m r^3)$ from $-6/(r^2+1)^2$). Using `DOP853` and Lentz continued fraction / `scipy.special.ive` for $z I'_\nu/I_\nu$:

| $m\rho$ | $L=15$ | $L=25$ | $L=40$ | Rich ($25,40$) | `figure1.eps` | Diff | Printed Eq. (`masslimit`) | $+m^2/4$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $0.1$ | $+0.147120$ | $+0.142772$ | $+0.140277$ | $+0.136118$ | $+0.135947$ | $+1.71\times 10^{-4}$ | $+0.133781$ | $+0.136281$ |
| $0.2$ | $+0.130959$ | $+0.126228$ | $+0.123513$ | $+0.118987$ | $+0.118677$ | $+3.10\times 10^{-4}$ | $+0.111366$ | $+0.121366$ |

For $m = 0$ exact partial-wave sums, the $O(1/L)$ finite-$L$ residual decays smoothly: $+2.76\times 10^{-3}$ at $L=60$ to $+1.67\times 10^{-4}$ at $L=1000$. **Typo note in arXiv:hep-th/0410190 Eq. (`masslimit`):** the published text prints $\alpha(\frac{1}{2}) + \frac{1}{2}(\ln m + \gamma - \ln 2)m^2$ (constant $\gamma - \ln 2 = -0.1159$), whereas `figure1.eps` dots at $m = 0.02, 0.03, 0.04, 0.05$ yield effective constants $0.3405, 0.3548, 0.3672, 0.3619$, consistent with the missing $+\frac{1}{2}$ inside the parentheses ($\gamma - \ln 2 + \frac{1}{2} = +0.3841$) and matching our direct ODE calculation.

### 2.2 Boccaletti & Nógrádi (arXiv:2001.03383) Benchmark & Charm-Matching Convergence

We verify $c_2^{\rm PV} = 2\alpha(1/2) = 0.29174663$, $c_2^{\overline{\rm MS}} = -4\zeta'(-1) - \frac{67}{396} - \frac{1}{3}\ln 2 = 0.26144360$, difference $c_2^{\rm PV} - c_2^{\overline{\rm MS}} = 1/33$. For the $N_f = 3+1$ benchmark at $T = 2000\text{ MeV}$ with $\Lambda_{\overline{\rm MS}}^{(4)} = 292\text{ MeV}$ and $\mu = \pi T$, using the exact collective-coordinate factor $(16\pi^2/g^2)^6 = (4\pi/\alpha_s)^6$ gives $\ln(\chi/\text{MeV}^4) = 1.029$ (1-loop) and $1.011$ (2-loop Morris factor with 4-loop running), consistent with the published $1.15(3)(46)$ (2-loop + 5-loop running).

*(Minor notation note: Petreczky et al., arXiv:1606.03145 Eq. (`eqn:diga`) prints $(2\pi/\alpha_s)^6$ instead of $(16\pi^2/g^2)^6 = (4\pi/\alpha_s)^6$; using $(2\pi/\alpha_s)^6$ suppresses $\chi_{\rm DIGA}$ by $2^6 = 64$, inflating $K$ by $64\times$.)*

**Heavy-quark decoupling check** ($T = 500\text{ MeV}$, fixed $m_c$): $R_c(m_c = 1.27, 2.0, 5.0, 20.0, 100.0\text{ GeV}) = 0.76041, 0.89670, 0.99636, 0.99985, 0.99999$. (Note: inserting an un-matched 2-loop $(\alpha_s^{(3)}/\alpha_s^{(4)})^6$ prefactor into the 1-loop matching violates decoupling, driving $R_c(100\text{ GeV}) \to 2.96$; we omit it in the 1-loop decoupling-exact ratio and compare directly against the full 2-loop $\overline{\rm MS}$ DIGA ratio at $T = 1\text{ GeV}$.)

**Quadrature convergence** (midpoint rule on $\lambda \in [0, 8]$, relied-on $N = 800$ plus extra size $N = 1600$):

| $N_{\rm grid}$ | $R_c(500\text{ MeV})$ | $R_c(1000\text{ MeV})$ |
|---:|---:|---:|
| 100 | 0.73701639 | 0.53386724 |
| 200 | 0.73701648 | 0.53386724 |
| 400 | 0.73701649 | 0.53386724 |
| 800 | 0.73701649 | 0.53386724 |
| 1600 | 0.73701649 | 0.53386724 |

---

## 3. $N_f = 2+1 \to 2+1+1$ Massive-Charm Matching $R_c(T)$

At fixed $\Lambda_{\overline{\rm MS}}^{(3)}$ (equivalently matched $\alpha_s^{(4)}(\bar m_c) = \alpha_s^{(3)}(\bar m_c)[1 - \frac{11}{72}(\alpha_s/\pi)^2]$ at 1-loop matching order where $e^{-2\pi/\alpha_s^{(4)} + 2\pi/\alpha_s^{(3)}}(\bar m_c(\mu)/\mu)^{2/3} = 1$), the 1-loop massive-charm ratio is:
$$R_c(T) = \frac{\int_0^\infty d\lambda\,\lambda^7 \exp\!\left[-3\lambda^2 - \frac{1}{3}\lambda^2 f_F(w) - 12A(\lambda)\!\left(1 - \frac{1}{6}f_F^{\rm det}(w)\right)\right] F_c\!\left(\frac{\bar m_c(\mu)\lambda}{\pi T}\right)}{\int_0^\infty d\lambda\,\lambda^7 \exp\!\left[-3\lambda^2 - 12A(\lambda)\right]},$$
where $w = \bar m_c(\mu)/T$, $f_F(w) = \frac{6}{\pi^2}\int_0^\infty dx\,\frac{2x^2+w^2}{\sqrt{x^2+w^2}(e^{\sqrt{x^2+w^2}}+1)}$ is the exact massive Dirac Debye fraction, $12A(\lambda)$ is from arXiv:2001.03383 Eq. (`param`), and $F_c(x) = x^{1/3} e^{2\tilde\Gamma^S_{\rm ren}(x)} \to 1 - \frac{2}{75 x^2} + \dots$ as $x \to \infty$. The systematic envelope spans $f_F^{\rm det} \in \{0, f_F(w), 1\}$, $\mu \in [\pi T/2, 2\pi T]$ (floored at $1.0\text{ GeV}$), $\bar m_c(\bar m_c) = 1.27 \pm 0.02\text{ GeV}$, and the PV-vs-$\overline{\rm MS}$ $e^{-1/33} = 0.970$ normalization shift.

| $T$ [MeV] | $R_c$ (cen) | Envelope $[\text{lo}, \text{hi}]$ | $R_c^{1/4} \pm \delta R_c^{1/4}$ | $\bar m_c(\mu)$ [MeV] | $f_F(w)$ | $R_c$ (fixed $1.27$) | $R_c$ ($e^{-1/33}$) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 250 | 0.9647 | [0.9094, 0.9676] | $0.9911 \pm 0.0076$ | 1413.8 | 0.049 | 0.9486 | 0.9359 |
| 300 | 0.9346 | [0.8762, 0.9404] | $0.9832 \pm 0.0086$ | 1413.8 | 0.100 | 0.9109 | 0.9067 |
| 350 | 0.8871 | [0.8174, 0.8992] | $0.9705 \pm 0.0115$ | 1350.2 | 0.185 | 0.8700 | 0.8606 |
| 400 | 0.8314 | [0.7651, 0.8624] | $0.9549 \pm 0.0142$ | 1275.3 | 0.291 | 0.8301 | 0.8066 |
| 430 | 0.8002 | [0.7376, 0.8408] | $0.9458 \pm 0.0154$ | 1240.3 | 0.352 | 0.8076 | 0.7763 |
| 500 | 0.7370 | [0.6844, 0.7939] | $0.9266 \pm 0.0172$ | 1176.5 | 0.481 | 0.7604 | 0.7150 |
| 570 | 0.6872 | [0.6433, 0.7531] | $0.9105 \pm 0.0180$ | 1129.2 | 0.584 | 0.7207 | 0.6667 |
| 600 | 0.6693 | [0.6285, 0.7374] | $0.9045 \pm 0.0181$ | 1112.4 | 0.621 | 0.7058 | 0.6494 |
| 720 | 0.6129 | [0.5814, 0.6690] | $0.8848 \pm 0.0156$ | 1058.7 | 0.734 | 0.6564 | 0.5946 |
| 860 | 0.5672 | [0.5422, 0.6086] | $0.8678 \pm 0.0126$ | 1013.9 | 0.816 | 0.6139 | 0.5503 |
| 1000 | 0.5339 | [0.5127, 0.5669] | $0.8548 \pm 0.0108$ | 980.4 | 0.868 | 0.5819 | 0.5179 |
| 1500 | 0.4593 | [0.4443, 0.4855] | $0.8232 \pm 0.0092$ | 905.7 | 0.947 | 0.5096 | 0.4456 |
| 2000 | 0.4145 | [0.4020, 0.4388] | $0.8024 \pm 0.0088$ | 862.8 | 0.972 | 0.4664 | 0.4021 |

**Caveat:** At $T \le 350\text{ MeV}$, $\mu = \pi T \lesssim 1.1\text{ GeV}$ is close to the non-perturbative regime, so $R_c(T)$ is semi-quantitative; crucially, the charm contribution itself is small there ($R_c^{1/4} \ge 0.97$, i.e. $\le 3\%$ in $\chi^{1/4}$, matching BMWc's observation in arXiv:1606.07494 that charm enters the EoS near $250\text{ MeV}$ and BMWc's reweighted charm condensate $m_c\langle\bar\psi\psi_c\rangle_{1-0} \approx 0.90\text{–}1.00$ for $T \ge 400\text{–}500\text{ MeV}$). Bottom-quark threshold effects in BMWc Table S9 are only turned on above $T_b \in \{1.0, 1.5, 2.0\}\text{ GeV}$ and therefore do not shift $T \le 1\text{ GeV}$.

**Audit of Petreczky et al. (2016) `+11%` charm remark (arXiv:1606.03145):** For $H = 1/20$ at $T = 1\text{ GeV}$, matched 2-loop $\overline{\rm MS}$ DIGA gives $\chi_4/\chi_3 = 0.5357$ (2-loop GPY PV with $\Lambda^{(4)}=292, \Lambda^{(3)}=332\text{ MeV}$ gives $0.5942$), confirming the suppression from charm Debye screening and $\Lambda_4^{25/3}/\Lambda_3^9$ scaling ($\chi_4/\chi_3 \propto (m_c/T)^{1/3} I_4/I_3$). Only holding $\Lambda = 332\text{ MeV}$ identical for both $N_f = 3$ and $N_f = 4$ yields $(\chi_4/\chi_3)^{1/4} = 1.0941$ ($\chi_4/\chi_3 = 1.4327$).

---

## 4. Formulation-by-Formulation Audits

### 4.1 Staggered Studies & Mass Rescaling (arXiv:1606.07494, 1606.03145, 2208.08921, 2404.14151, 2611.09150, 1512.06746, 1807.07954)

- **BMWc 2016 (arXiv:1606.07494):** $N_f=2+1+1$ directly at $130\text{–}300\text{ MeV}$, and $N_f=3+1$ fixed-sector integration + overlap bridge ($\frac{1}{2}m_{ud}\langle\bar\psi\psi_{ud}\rangle_{1-0} = 1.00(1)$) above $300\text{ MeV}$; $1/R = 27.63 \to 27.42$ gives only a $+0.38\%$ shift in $\chi^{1/4}$ at $T \ge 300\text{ MeV}$. Removing the $0.88$ IB factor raises $\chi^{1/4}$ by $+3.25\%$.
- **Ding et al. 2026 (arXiv:2611.09150):** Non-perturbative $\mathcal{C}_{\rm top}(T)$ rises from $0.980(21)$ at $70.2\text{ MeV}$ to $1.502(28)$ at $168.4\text{ MeV}$, continuum anchor $1.81(10)$ at $210.8\text{ MeV}$ ($\chi_{\rm phys}^{1/4} = 37.75 \pm 1.06\text{ MeV}$ vs. BMWc iso-symmetric $38.32 \pm 1.37\text{ MeV}$, $-0.33\sigma$), and $1.992(12)$ at $280.6\text{ MeV}$.
- **Petreczky et al. 2016 (arXiv:1606.03145, HISQ, $H = 1/20$):** Using $\mathcal{C}_{\rm top}(T)$ rescales $\chi^{1/4}$ by $0.8913$ ($165\text{ MeV}$), $0.8669$ ($211\text{ MeV}$), and $(20/27.42)^{1/2} = 0.8540$ ($T \ge 300\text{ MeV}$). The rescaled geometric mean $(\chi_{\rm gauge}\chi_{\rm ferm})^{1/2}$ ($N_f=2+1$) agrees with BMWc ($2+1$-equivalent via $R_c^{-1/4}$) within $0.962\text{–}1.084$ across $170\text{–}500\text{ MeV}$. Tension vs. BMWc (aligned $2+1+1$ iso-symmetric):

| $T$ [MeV] | Petreczky raw | BMWc Table S9 (IB) | Before | Petreczky aligned | BMWc iso-sym | After |
|---:|---:|---:|---:|---:|---:|---:|
| 200 | 48.82 | 41.23 | $+1.75\sigma$ | 42.58 | 42.71 | $-0.03\sigma$ |
| 300 | 25.54 | 17.29 | $+2.95\sigma$ | 21.45 | 17.92 | $+1.48\sigma$ |
| 350 | 18.13 | 12.89 | $+2.04\sigma$ | 15.03 | 13.36 | $+0.78\sigma$ |
| 420 | 12.20 | 9.12 | $+1.37\sigma$ | 9.88 | 9.46 | $+0.23\sigma$ |
| 500 | 8.43 | 6.61 | $+0.97\sigma$ | 6.67 | 6.85 | $-0.12\sigma$ |

- **Bonati et al. 2015/2018 & Athenodorou et al. 2022 & Bonanno et al. 2024 PTBC (arXiv:1512.06746, 1807.07954, 2208.08921, 2404.14151):** The flat slope $b = 0.671(40)$ of Bonati et al. (2015) was an $N_\tau = 6,8$ cutoff artifact (reproduced in arXiv:1606.03145 as $0.674(42)$). Bonati et al. (2018) multicanonical gluonic gives $3(3)(2)\text{ MeV}$ ($430\text{ MeV}$) and $7(5)(6)\text{ MeV}$ ($570\text{ MeV}$). Athenodorou et al. (2022) SP gives $49(11), 41(8), 26.5(5.5), 15(5), 8(6)\text{ MeV}$ at $230, 300, 365, 430, 570\text{ MeV}$ ($H^{-1} = 28.15$, shifted $+1.32\%$ in $\chi^{1/4}$ to $27.42$ at $T \ge 300\text{ MeV}$). Bonanno et al. (2024, PTBC + multicanonical down to $a = 0.0215\text{ fm}$) supersedes the gluonic $570\text{ MeV}$ point with $\chi^{1/4} = 6.2(1.2)\text{ MeV}$ ($N_f=2+1$), which converts to $5.72(1.11)\text{ MeV}$ in $N_f=2+1+1$ ($H^{-1}=27.42$) — $+0.31\sigma$ from BMWc iso-symmetric ($5.37 \pm 0.27\text{ MeV}$). (Authors caveat that the $a=0.0215\text{ fm}$ LCP was extrapolated.)

### 4.2 Wilson Twisted Mass (Kotov, Lombardo, Trunin, arXiv:2502.15407)

1. **Isospin-breaking mismatch:** All 8 BMWc points digitized from Fig. 11 (`chi_ferm_comparison.pdf`) match BMWc Table S9 *including* the $0.88$ factor (`max |ratio - 1| = 0.0000`), lowering BMWc by $-3.15\%$ in $\chi^{1/4}$ ($-12\%$ in $\chi$) relative to isospin-symmetric WTM.
2. **Continuum extrapolation bias & sparse statistics:**

| $T$ [MeV] | Published $\chi_{\rm ferm}^{1/4}$ | Linear $a^2$ ($\chi^2$) | Log-linear $a^2$ ($\chi^2$) | BMWc iso-sym | Tension (pub) |
|---:|---:|---:|---:|---:|---:|
| 200 | $40.79(2.83)$ | $40.79(2.83)$ ($0.25$) | $40.90(2.99)$ ($0.24$) | $42.71(1.48)$ | $-0.6\sigma$ |
| 300 | $14.65(1.32)$ | $14.65(1.32)$ ($2.65$) | $18.71(2.76)$ ($1.31$) | $17.92(0.62)$ | $-2.2\sigma$ |
| 400 | $5.45(0.48)$ | $5.45(0.48)$ ($0.91$) | $5.88(0.71)$ ($1.24$) | $10.37(0.40)$ | $-7.9\sigma$ |
| 500 | $2.72(0.32)$ | $2.72(0.32)$ ($9.22$) | $2.89(0.35)$ ($10.24$) | $6.85(0.32)$ | $-9.2\sigma$ |
| 600 | $2.18(0.09)$ | $2.18(0.09)$ ($0.55$) | $2.19(0.10)$ ($0.53$) | $4.88(0.25)$ | $-10.0\sigma$ |

At $T = 300\text{ MeV}$, the log-linear $a^2$ fit shifts up to $18.71(2.76)\text{ MeV}$ ($\chi^2 = 1.31$ vs. $2.65$), matching BMWc. For $N_{\rm conf} = 1000$ on D96 ($L_s = 5.46\text{ fm}$), the expected true $|Q|\ge 1$ count $\langle Q^2_{\rm true}\rangle N_{\rm conf}$ (at BMWc iso-symmetric $\chi$) falls to $7.28$ ($300\text{ MeV}$), $2.07$ ($347$), $0.312$ ($433$), $0.028$ ($578$), and $0.004$ ($722$), and D96 raw $\chi_{\rm ferm}^{1/4}$ flattens to $b_{\rm eff} = 1.64 \pm 0.13$ on $347\text{–}578\text{ MeV}$. (Note: `main.tex` Eqs. (3.2)–(3.3) mix 2-flavor $M_l$ notation with 1-flavor $\chi_{\rm disc}$ normalization, though the plotted $154\text{–}200\text{ MeV}$ values confirm 1-flavor normalization in the code.)
3. **WBZM dual-bias geometric-mean diagnostic (NOT a continuum replacement):** Under a leading Wilson-broken-zero-mode model with eigenvalue $\lambda_W$, $\chi_{\rm gluo} \approx R_\ell R_s R_c \chi_{\rm cont}$ and $\chi_{\rm ferm} \approx (R_s R_c / R_\ell) \chi_{\rm cont}$ with $R_f = 1 + (\lambda_W / m_f)^2$. Across all 20 matched points (`B64`, `C80`, `D96`, $T = 154\text{–}578\text{ MeV}$), $\chi_{\rm geom}^{1/4} = (\chi_{\rm gluo}^{1/4}\chi_{\rm ferm}^{1/4})^{1/2}$ lies within $[1.23, 1.70]\times$ BMWc iso-symmetric (and $R_s$-corrected $\chi_{\rm geom}^{1/4}/R_s^{1/4}$ within $[1.06, 1.69]\times$), even when $\chi_{\rm gluo}^{1/4}/\chi_{\rm ferm}^{1/4}$ reaches $16.65\times$! At fixed $T = 300\text{ MeV}$, the implied $\lambda_W = m_\ell\sqrt{(\chi_{\rm gluo}^{1/4}/\chi_{\rm ferm}^{1/4})^2 - 1}$ scales cleanly as $O(a^2)$: D96 $21.4\text{ MeV}$ ($\lambda_W/a^2 = 6606$), C80 $35.0\text{ MeV}$ ($7524$), B64 $44.1\text{ MeV}$ ($6958$). Selected $T \ge 300\text{ MeV}$ points:

| Ens | $T$ [MeV] | $\chi_{\rm ferm}^{1/4}$ | $\chi_{\rm gluo}^{1/4}$ | Ratio | $\chi_{\rm geom}^{1/4}$ | $\lambda_W$ [MeV] | $\chi_{\rm geom}^{1/4}/R_s^{1/4}$ | BMWc iso |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| B64 | 308.2 | 5.45 | 80.32 | 14.74 | 20.92(0.41) | 50.4 | 18.42 | 16.99 |
| B64 | 411.0 | 3.00 | 49.74 | 16.58 | 12.22(0.21) | 56.7 | 10.45 | 9.85 |
| C80 | 360.4 | 5.03 | 68.31 | 13.57 | 18.54(0.60) | 46.4 | 16.61 | 12.64 |
| C80 | 480.5 | 2.44 | 40.62 | 16.65 | 9.95(0.25) | 57.0 | 8.50 | 7.37 |
| D96 | 346.7 | 4.78 | 60.83 | 12.73 | 17.05(0.61) | 43.5 | 15.47 | 13.60 |
| D96 | 433.3 | 3.88 | 51.72 | 13.33 | 14.16(0.61) | 45.6 | 12.74 | 8.92 |
| D96 | 577.8 | 2.16 | 28.78 | 13.33 | 7.88(0.25) | 45.6 | 7.09 | 5.23 |

*Caveat:* $\chi_{\rm geom}^{1/4}/R_s^{1/4}$ is strictly a diagnostic showing why $\chi_{\rm ferm}$ undershoots and $\chi_{\rm gluo}$ overshoots; residual $\chi_{\rm disc} \ne \chi_{5,\rm disc}$, non-unit chirality, twisted heavy-doublet $R_s$ approximation, and non-WBZM dislocations preclude treating it as a continuum extrapolation. Hence it is excluded from the primary baseline and shown only in the sensitivity table. (We also checked Burger et al., arXiv:1805.06001, which had heavier-than-physical pions and informed WTM's earlier setup.)

### 4.3 Domain-Wall and Overlap Formulations (arXiv:2204.01556, 2411.10217, 2503.22243, 2603.23022)

- **TWQCD 2022 (arXiv:2204.01556, optimal DWF $N_s = 16, \lambda_{\min} = 0.05$):** Across all 15 ensembles, $\chi_{\rm TW}^{1/4}/\chi_{\rm BMWc,iso}^{1/4}$ grows from $1.24$ ($155\text{ MeV}$, $+5.1\sigma$) to $4.20\text{–}6.17$ ($310\text{–}516\text{ MeV}$, $+23.6\sigma$ to $+55.1\sigma$, corresponding to $\chi_{\rm TW}/\chi_{\rm BMWc,iso} = 312\text{–}1448$). Solving Eq. (\ref{eq:W2}) of arXiv:2204.01556 for a single near-zero mode defect ($n = 1$),
  $$W^{(2)}(\epsilon) = \left[\frac{m_{ud}}{m_{ud} + \epsilon(m_0 - m_{ud}/2)}\right]^2 \frac{m_s}{m_s + \epsilon(m_0 - m_s/2)} \frac{m_c}{m_c + \epsilon(m_0 - m_c/2)},$$
  gives $\epsilon_{\rm eff} = 0.00050$ ($155\text{ MeV}$), $0.0074\text{–}0.0081$ ($240\text{–}258\text{ MeV}$), $0.0131\text{–}0.0256$ ($310\text{–}387\text{ MeV}$), and $0.0256\text{–}0.0362$ ($438\text{–}516\text{ MeV}$), matching the Zolotarev floor $\lambda_{\min} = 0.05$. In addition, $N_t = 6$ above $390\text{ MeV}$, narrow $a \in [0.0636, 0.0748]\text{ fm}$, Wilson plaquette gauge action, and $\sqrt{8t}\,T = 2.0\text{–}6.7$ ($\sqrt{8t} = 2.56\text{ fm}$) leave large cutoff/smearing systematics. TWQCD is therefore excluded from the primary baseline.
- **Gavai et al. 2025 (arXiv:2411.10217, MDWF-DSDR $N_\tau = 8$ + overlap $Q$, $H^{-1} = 27.0$):** After rescaling $27.0 \to 27.42$ via $\mathcal{C}_{\rm top}(T)$, deviations from BMWc iso-symmetric across $159, 164, 168, 177, 186\text{ MeV}$ are $+0.49\sigma, +1.04\sigma, +1.43\sigma, -0.11\sigma, -0.95\sigma$.
- **Fodor et al. 2025 (arXiv:2503.22243, dynamical overlap slab $N_t = 8$, $N_s/N_t = 3,4,5 \to \infty$):** Infinite-volume points ($134.6\text{–}164.4\text{ MeV}$) deviate from BMWc iso-symmetric by $-1.22\sigma, -0.24\sigma, -0.17\sigma, -0.02\sigma, -1.61\sigma, -0.27\sigma, -0.20\sigma$. (Digitization caveat: the bottom of the $134.56\text{ MeV}$ error bar is clipped by the legend border in `topsus_slab.pdf`; symmetric `err_hi = 7.72 MeV` is used.)
- **JLQCD 2026 (arXiv:2603.23022, preliminary 3-stout MDWF $N_t = 10,12,16$, $t/a^2 = 5.0$ unrounded $Q$, fixed $L_s = 12$):** At $T = 250\text{ MeV}$, the finest large-volume point $64^3\times 16$ ($26.26 \pm 1.29\text{ MeV}$) agrees with BMWc iso-symmetric ($26.54 \pm 0.91\text{ MeV}$), while naive extrapolations of the 3 large-volume points (`64^3x16`, `48^3x12`, `40^3x10`) give:
  - $\chi^{1/4} = c_0 + c_2 a^2$: $c_0 = 14.80 \pm 1.93\text{ MeV}$ ($\chi^2/\text{dof} = 1.55/1$);
  - 2-point $N_t = 12,16$ linear-$a^2$: $c_0 = 11.71 \pm 3.14\text{ MeV}$;
  - $\chi^{1/4} = c_0 + c_1 a$: $c_0 = -6.55 \pm 3.54\text{ MeV}$ ($\chi^2/\text{dof} = 0.06/1$);
  - $\chi = c_0 + c_4 a^4$: $c_0 = (-2.50 \pm 1.26)\times 10^5\text{ MeV}^4$ ($\chi^2/\text{dof} = 0.08/1$);
  - $\chi = c_0 + c_2 a^2$: $c_0 = (-1.85 \pm 0.23)\times 10^6\text{ MeV}^4$ ($\chi^2/\text{dof} = 4.44/1$).
  Topology freezes at $T \simeq 400\text{ MeV}$ ($1/5649$) and $500\text{ MeV}$ ($0/5109$). We report these neutrally as reflecting fixed $t/a^2 = 5.0$, unrounded $Q$, fixed $L_s = 12$, finite-volume shifts ($48^3\times 16$: $23.49 \pm 1.48$ vs. $64^3\times 16$: $26.26 \pm 1.29\text{ MeV}$), $N_f=2+1$ vs. $2+1+1$, and/or a genuine discrepancy awaiting finer $N_t$ and fixed physical flow time; thus JLQCD is excluded pending continuum extrapolation.

---

## 5. Reconciled Continuum Curve $\chi^{1/4}(T)$ ($155\text{–}1000\text{ MeV}$)

Primary baseline combines inverse-variance weighted means (with PDG Birge-ratio inflation $S = \max(1, \sqrt{\chi^2/\text{dof}})$) of aligned continuum/fine-lattice determinations matched within $\le 5\text{ MeV}$: BMWc 2016 (`1606.07494`), Fodor 2025 (`2503.22243`), Gavai 2024 (`2411.10217`), Ding 2026 (`2611.09150`), Petreczky 2016 (`1606.03145`, `geom` for $T<290$, `cont_all` for $T\ge 290$), Athenodorou 2022 SP (`2208.08921`, $230, 300, 365, 430\text{ MeV}$), and Bonanno 2024 PTBC (`2404.14151`, $570\text{ MeV}$). Systematic budget adds in quadrature: (i) Birge-inflated stat/single-study error, (ii) scale setting ($\delta T/T = 1.5\%$ propagated via local $b_{\rm eff}(T) \in [1.0, 2.0]$), (iii) charm matching $\delta R_c^{1/4}$ for $T > 250\text{ MeV}$, and (iv) isospin breaking from $z = 0.48(3)$ for the physical IB column.

| $T$ [MeV] | Scheme | $n$ | $\chi_{\rm iso}^{1/4}$ [MeV] | Stat | Birge ($S$) | Scale | Charm | Total iso | Pure $2+1$ | Pure $2+1+1$ | Phys IB ($m_u \ne m_d$) |
|---:|:---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 155 | 2+1 | 3 | 66.08 | 2.22 | 2.53 (1.14) | 0.99 | 0.00 | 2.72 | 66.08 | 66.08 | 63.98 |
| 170 | 2+1 | 3 | 60.21 | 1.18 | 1.72 (1.46) | 1.35 | 0.00 | 2.19 | 60.21 | 60.21 | 58.30 |
| 200 | 2+1 | 2 | 42.69 | 1.36 | 1.36 (1.00) | 0.96 | 0.00 | 1.67 | 42.69 | 42.69 | 41.33 |
| 211 | 2+1 | 2 | 37.96 | 0.84 | 0.84 (1.00) | 0.85 | 0.00 | 1.20 | 37.96 | 37.89 | 36.73 |
| 230 | 2+1 | 3 | 32.32 | 1.06 | 1.20 (1.13) | 0.92 | 0.00 | 1.51 | 32.32 | 32.14 | 31.27 |
| 250 | 2+1 | 2 | 26.82 | 0.90 | 0.90 (1.00) | 0.76 | 0.00 | 1.18 | 26.82 | 26.58 | 25.96 |
| 290 | 2+1+1 | 2 | 19.49 | 0.64 | 1.05 (1.64) | 0.56 | 0.16 | 1.20 | 19.78 | 19.49 | 18.86 |
| 300 | 2+1+1 | 3 | 18.28 | 0.59 | 1.35 (2.27) | 0.55 | 0.16 | 1.46 | 18.60 | 18.28 | 17.69 |
| 350 | 2+1+1 | 2 | 13.43 | 0.45 | 0.45 (1.00) | 0.40 | 0.15 | 0.62 | 13.84 | 13.43 | 13.00 |
| 365 | 2+1+1 | 3 | 12.48 | 0.43 | 0.78 (1.83) | 0.37 | 0.16 | 0.88 | 12.92 | 12.48 | 12.08 |
| 420 | 2+1+1 | 2 | 9.47 | 0.37 | 0.37 (1.00) | 0.28 | 0.15 | 0.49 | 9.99 | 9.47 | 9.17 |
| 430 | 2+1+1 | 3 | 9.09 | 0.36 | 0.36 (1.00) | 0.27 | 0.15 | 0.48 | 9.62 | 9.09 | 8.80 |
| 500 | 2+1+1 | 2 | 6.84 | 0.31 | 0.31 (1.00) | 0.21 | 0.13 | 0.39 | 7.38 | 6.84 | 6.62 |
| 570 | 2+1+1 | 2 | 5.39 | 0.26 | 0.26 (1.00) | 0.16 | 0.11 | 0.32 | 5.92 | 5.39 | 5.21 |
| 600 | 2+1+1 | 1 | 4.88 | 0.25 | 0.25 (1.00) | 0.15 | 0.10 | 0.31 | 5.39 | 4.88 | 4.72 |
| 720 | 2+1+1 | 1 | 3.47 | 0.22 | 0.22 (1.00) | 0.10 | 0.06 | 0.25 | 3.93 | 3.47 | 3.36 |
| 860 | 2+1+1 | 1 | 2.47 | 0.19 | 0.19 (1.00) | 0.07 | 0.04 | 0.20 | 2.85 | 2.47 | 2.39 |
| 1000 | 2+1+1 | 1 | 1.85 | 0.16 | 0.16 (1.00) | 0.06 | 0.02 | 0.17 | 2.17 | 1.85 | 1.79 |

*(Note: $T = 600\text{–}1000\text{ MeV}$ rests solely on BMWc 2016 after scheme alignment; $S$ reaches $2.27$ at $300\text{ MeV}$ driven by Petreczky `cont_all` and Athenodorou SP sitting above BMWc.)*

### 5.1 Leave-One-Out & Inclusion Sensitivity ($\chi^{1/4}$ [MeV], Birge-inflated stat error)

| $T$ [MeV] | Baseline | $-$BMWc | $+$Kotov raw | $+$Kotov geom(D96) | $+$TWQCD |
|---:|---:|---:|---:|---:|---:|
| 200 | 42.69(1.36) [$S$=1.00] | 42.58(3.58) | 42.33(1.23) [$S$=1.00] | 50.18(6.22) [$S$=5.99] | 68.68(13.30) [$S$=16.63] |
| 300 | 18.28(1.35) [$S$=2.27] | 22.94(5.16) | 17.67(1.27) [$S$=2.35] | 21.19(2.65) [$S$=5.37] | 18.28(1.35) [$S$=2.27] |
| 350 | 13.43(0.45) [$S$=1.00] | 15.03(2.10) | 13.43(0.45) [$S$=1.00] | 14.15(0.63) [$S$=1.83] | 13.43(0.45) [$S$=1.00] |
| 430 | 9.09(0.36) [$S$=1.00] | 9.96(1.65) | 9.09(0.36) [$S$=1.00] | 10.25(1.04) [$S$=3.41] | 12.63(6.65) [$S$=19.14] |
| 500 | 6.84(0.31) [$S$=1.00] | 6.67(1.47) | 4.84(1.46) [$S$=6.58] | 6.84(0.31) [$S$=1.00] | 6.84(0.31) [$S$=1.00] |
| 570 | 5.39(0.26) [$S$=1.00] | 5.72(1.11) | 5.39(0.26) [$S$=1.00] | 6.44(0.67) [$S$=3.86] | 5.39(0.26) [$S$=1.00] |

Removing BMWc shifts every node from $200$ to $570\text{ MeV}$ by $<1\sigma$ (all within uncertainties), confirming that the reconciled amplitude does not depend solely on BMWc below $570\text{ MeV}$. Adding Kotov raw spikes $S$ to $6.58$ at $500\text{ MeV}$; adding TWQCD spikes $S$ to $16.6\text{–}19.1$.

### 5.2 Power-Law Fits ($300\text{–}600\text{ MeV}$) & Updated $\overline{\rm MS}$ DIGA $K$-Factors

Fitting $\chi^{1/4}(T) = A(T/400\text{ MeV})^{-b}$:
- BMWc iso-sym ($290\text{–}600$, $2+1+1$): $A = 10.42(0.19)$, $b = 1.89(0.07)$ ($\chi^2/\text{dof} = 0.06/3$); fixed $b=2$: $A = 10.39(0.19)$ ($\chi^2 = 2.47/4$).
- Petreczky `cont_all` rescaled ($2+1$): $A = 11.62(0.93)$, $b = 2.18(0.38)$; with $R_c$ ($2+1+1$): $A = 11.08(0.88)$, $b = 2.29(0.38)$.
- Petreczky `geom` rescaled ($2+1$): $A = 11.08(0.87)$, $b = 2.00(0.39)$.
- Athenodorou SP ($2+1$): $A = 20.00(3.46)$, $b = 2.61(0.83)$; fixed $b=2$: $A = 21.79(2.81)$ ($\chi^2 = 0.70/3$).
- Kotov `cont_extr` ($300\text{–}600$): $A = 6.15(0.28)$, $b = 2.64(0.13)$ ($\chi^2 = 7.78/2$; fixed $b=2$: $A = 5.30(0.18)$, $\chi^2 = 30.98/3$).
- Kotov `geom/R_s^{1/2}` [diag]: $A = 11.96(0.11)$, $b = 1.65(0.05)$ ($\chi^2 = 81.00/5$).
- **Reconciled baseline ($300\text{–}600$):** $A = 10.46(0.23)$, $b = 1.89(0.10)$ ($\chi^2 = 0.07/6$); fixed $b=2$: $A = 10.55(0.22)$ ($\chi^2 = 1.29/7$).
- **Reconciled baseline ($300\text{–}1000$):** $A = 10.46(0.23)$, $b = 1.89(0.06)$ ($\chi^2 = 0.08/9$); fixed $b=2$: $A = 10.68(0.20)$ ($\chi^2 = 3.65/10$).

| $T$ [MeV] | BMWc iso $\chi^{1/4}$ | DIGA 2L $\overline{\rm MS}$ ($N_f=4$) | $K_4 = \chi_{\rm lat}/\chi_{\rm DIGA}^{(4)}$ | $\Lambda^{(4)}\pm 16\text{ MeV}$ range | $K_3$ (via $R_c$) |
|---:|---:|---:|---:|---:|---:|
| 400 | 10.37 | 6.48 | $6.54 \pm 1.00$ | $[4.50, 9.72]$ | 6.31 |
| 500 | 6.85 | 4.11 | $7.74 \pm 1.43$ | $[5.34, 11.49]$ | 7.59 |
| 600 | 4.88 | 2.83 | $8.82 \pm 1.83$ | $[6.09, 13.08]$ | 8.77 |
| 1000 | 1.85 | 1.00 | $11.84 \pm 4.09$ | $[8.18, 17.55]$ | 11.88 |

---

## 6. Open Limitations & Caveats

1. **No new lattice simulations.** No continuum-extrapolated chiral-fermion (DWF or overlap) curve currently covers $300\text{–}1000\text{ MeV}$.
2. **High-$T$ single-group reliance.** Above $570\text{ MeV}$, the curve relies solely on BMWc 2016 (`1606.07494`), whose $T \ge 300\text{ MeV}$ segment uses $N_f = 3+1$ fixed-sector integration + overlap bridge rather than direct physical-point $N_f = 2+1+1$ simulations.
3. **WTM and MDWF open issues.** The WBZM geometric mean for Kotov et al. (2025) is strictly a diagnostic; a definitive WTM continuum limit requires finer $a < 0.05\text{ fm}$, higher statistics/PTBC or multicanonical sampling, and non-linear-$a^2$ WBZM modeling. JLQCD (2026) remains preliminary without fixed physical flow time, larger $L_s$, or finer $N_t$.
4. **Semi-classical charm matching below $\sim 350\text{ MeV}$.** Perturbative running of $\bar m_c(\mu)$ at $\mu = \pi T \sim 1\text{ GeV}$ has $O(\alpha_s^2)$ corrections beyond the 1-loop decoupling formula, and the PV-vs-$\overline{\rm MS}$ $1/33$ shift is tracked in the envelope.
5. **Digitization & data notes.** `fodor2025_overlap.json` at $134.56\text{ MeV}$ uses symmetric `err_hi = 7.72 MeV` because the lower bar hits the legend border. All other digitized datasets come from exact vector PDF/EPS coordinates (`kotov2025_wtm.json`, `gavai2024_mdwf.json`, `jlqcd2026_mdwf.json`, `ding2026_hisq_chiral_response.json`, `dhlm2005_fig1.json`) or published LaTeX/ASCII tables (`bmwc2016_table_s9.json`, `petreczky2016_data.json`, `athenodorou2022_table2.json`, `twqcd2022_table1.json`, `bonati2015_2018.json`, `bonanno2024_ptbc.json`).

---

## 7. Reproduction Commands

`analyze_chi.py` is 100% self-contained, reading only `submission/PC-013894/data/*.json` (no network or `./.tmp/` e-print dependencies; single-core, ~29 s, <200 MB RAM):

```bash
TMPDIR=./.tmp/PC-013894 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-013894/analyze_chi.py
```

Outputs `submission/PC-013894/results_summary.json`. To regenerate `submission/PC-013894/data/*.json` from downloaded arXiv e-prints under `.tmp/PC-013894/eprint/`:

```bash
TMPDIR=./.tmp/PC-013894 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-013894/extract_data.py
```

---

## 8. References (All Opened Directly)

1. S. Borsanyi et al. (BMWc), *Calculation of the axion mass based on high-temperature lattice quantum chromodynamics*, Nature 539 (2016) 69, arXiv:1606.07494 (`som_ana.tex`, `som_st.tex`, `som_ov.tex`, `som_zero.tex`, `som_axion.tex`, `figs/pbpT/pbpT_c.pdf`).
2. P. Petreczky, H.-P. Schadler, S. Sharma, *The topological susceptibility in finite temperature QCD and axion cosmology*, Phys. Lett. B 762 (2016) 498, arXiv:1606.03145 (`qcdtop9.tex`, `data_to_arxiv/*`).
3. A. Athenodorou, C. Bonanno, C. Bonati, G. Clemente, F. D'Angelo, M. D'Elia, L. Maio, G. Martinelli, F. Sanfilippo, A. Todaro, *Topological susceptibility of $N_f=2+1$ QCD from staggered fermions spectral projectors at high temperatures*, JHEP 10 (2022) 197, arXiv:2208.08921.
4. C. Bonanno, G. Clemente, M. D'Elia, L. Maio, L. Parente, *Full QCD with milder topological freezing*, JHEP 08 (2024) 236, arXiv:2404.14151.
5. A. Yu. Kotov, M. P. Lombardo, A. Trunin, *Topological observables and $\theta$ dependence in high temperature QCD from lattice simulations*, JHEP 09 (2025) 045, arXiv:2502.15407.
6. Y.-C. Chen, T.-W. Chiu, T.-H. Hsieh (TWQCD), *Topological susceptibility in finite temperature QCD with physical $(u/d,s,c)$ domain-wall quarks*, Phys. Rev. D 106 (2022) 074501, arXiv:2204.01556.
7. I. Kanamori, Y. Aoki, et al. (JLQCD), *Topological susceptibility and QCD phase transition with 2+1 flavor Möbius domain wall fermion at finite temperature*, PoS LATTICE2025, arXiv:2603.23022.
8. H.-T. Ding, J.-B. Gu, et al., *Chiral Response of QCD Topology across the Thermal Crossover*, arXiv:2611.09150.
9. R. V. Gavai, M. E. Jaensch, et al., *Aspects of the chiral crossover transition in $(2+1)$-flavor QCD with Möbius domain-wall fermions*, Phys. Rev. D 111 (2025) 034507, arXiv:2411.10217.
10. Z. Fodor, A. Yu. Kotov, et al., *QCD thermodynamics with dynamical chiral fermions*, PoS QCHSC24 (2025) 057, arXiv:2503.22243.
11. C. Bonati, M. D'Elia, et al., *Axion phenomenology and $\theta$-dependence from $N_f = 2+1$ lattice QCD*, JHEP 03 (2016) 155, arXiv:1512.06746.
12. C. Bonati, M. D'Elia, et al., *Topology in full QCD at high temperature: a multicanonical approach*, JHEP 11 (2018) 170, arXiv:1807.07954.
13. F. Burger, E.-M. Ilgenfritz, M. P. Lombardo, A. Trunin, *Chiral observables and topology in hot QCD with two families of quarks*, Phys. Rev. D 98 (2018) 094501, arXiv:1805.06001.
14. G. Grilli di Cortona, E. Hardy, J. Pardo Vega, G. Villadoro, *The QCD axion, precisely*, JHEP 01 (2016) 034, arXiv:1511.02867.
15. A. Boccaletti, D. Nógrádi, *The semi-classical approximation at high temperature revisited*, JHEP 03 (2020) 045, arXiv:2001.03383.
16. G. V. Dunne, J. Hur, C. Lee, H. Min, *Precise Quark Mass Dependence of Instanton Determinant*, Phys. Rev. Lett. 94 (2005) 072001, arXiv:hep-th/0410190.
17. C. Bonanno, C. Bonati, M. D'Elia, *Topological Susceptibility and QCD at Finite Theta Angle* (Encyclopedia chapter), arXiv:2604.28035; H.-T. Ding (review chapter), arXiv:2609.21907.
18. Background/earlier references opened during triage: J. Frison et al., JHEP 09 (2016) 021, arXiv:1606.07175; A. Yu. Kotov, M. P. Lombardo, A. Trunin, PLB 823 (2021) 136749, arXiv:2105.09842; A. Yu. Kotov, A. Trunin, M. P. Lombardo, PoS LATTICE2021, arXiv:2111.15421.
