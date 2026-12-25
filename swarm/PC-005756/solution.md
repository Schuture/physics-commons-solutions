# PC-005756: Exact One-Loop QED Scheme Conversions, Charge-Factor Audit, and 3D-Cutoff Analysis for the Inclusive Lattice $\tau \to \pi\pi\nu_\tau$ Framework

## Verdict and Scope

This submission provides a **`partial`** result targeting the *renormalization and continuum matching of the charged semileptonic operator* and the *UV/IR regularization of non-factorizable radiative corrections* explicitly left open in Bruno et al. (`arXiv:2607.00564`, Sec. 3.3, Sec. 4.3, and Sec. 5).

**What is solved here (strictly within scope):**
1. **Exact one-loop $\mathcal{O}(\alpha)$ analytic 3-way decomposition** of the $\overline{\mathrm{MS}} \leftrightarrow \overline{\mathrm{RI}}\text{-SMOM}_x$ and $W$-mass (asymptotic Pauli–Villars) conversion factors into the three IR-safe pieces of Eq. (ZO\_product) of `arXiv:2607.00564` — lepton wave-function factor $\sqrt{Z_\tau}$, charged vector bilinear $Z_{V,\mathrm{ud}}$, and triangle factor $Z_\triangle$ — in general $R_\xi$ gauge and for arbitrary projector parameter $x$, reproducing the numerical decimal result of Gorbahn et al. (`arXiv:2209.05289`) and the $-11/3$ $W$-mass matching constant in closed form.
2. **Exact finite-$(\Lambda/\mu)$ one-loop $\mathcal{O}(\alpha)$ conversion factors** between $\overline{\mathrm{RI}}\text{-SMOM}_x(\mu)$ and the Euclidean Pauli–Villars scheme $\mathrm{PV}_\Lambda$ (Eq. (PV) and Eq. (973) of `arXiv:2607.00564`) in Feynman gauge ($\xi=1$), including:
   - exact closed-form elementary expression for $Z_{V,\mathrm{ud}}^{\overline{\mathrm{RI}}\text{-SMOM}_x}(\mu)/Z_{V,\mathrm{ud}}^{\mathrm{PV}}(\Lambda)$ and $\sqrt{Z_\tau^{\overline{\mathrm{RI}}\text{-SMOM}}(\mu)/Z_\tau^{\mathrm{PV}}(\Lambda)}$ (valid for all $\Lambda/\mu > 0$ and all $x$),
   - exact pointwise proof that the same-side triangle integral vanishes identically at $\Lambda = \mu, m_\tau = 0$,
   - converged numerical table for $Z_\triangle^{\overline{\mathrm{RI}}\text{-SMOM}_x}(\mu)/Z_\triangle^{\mathrm{PV}}(\Lambda)$ over $r = \Lambda/\mu \in [0.25, 10]$ and $\partial_x$,
   - exact $m_\tau = 1.77686\text{ GeV}$ mass-correction table at $\mu \in [2, 6]\text{ GeV}$ ($\Lambda = \mu$), and
   - quantitative translation of the scheme shifts into $\Delta a_\mu^{\mathrm{HVP,LO}}[\pi\pi,\tau]$.
3. **Exact analysis of the smooth 3D spatial-momentum cutoff scheme** $\Theta_\Delta(\Lambda - |\boldsymbol{k}|) = \frac{1}{2}\big(1 + \tanh\frac{\Lambda - |\boldsymbol{k}|}{\Delta}\big)$ proposed in Eq. (expscheme) and Eq. (dGamma\_nonf) of `arXiv:2607.00564`:
   - proof of a **residual IR-divergence leak** proportional to $1 - \Theta_\Delta(\Lambda) = (e^{2\Lambda/\Delta}+1)^{-1}$ in Eq. (dGamma\_nonf) for any $\Delta > 0$ (fixed by normalizing $\widetilde{\Theta}_\Delta = \Theta_\Delta(\Lambda-|\boldsymbol{k}|)/\Theta_\Delta(\Lambda)$),
   - exact closed-form proof that even in the continuum UV limit $\Lambda/\mu \to \infty$, the sharp 3D spatial cutoff differs from $\mathrm{PV}_\Lambda$ by a **non-isotropic** rank-2 tensor $D_{\alpha\beta} = D_s\delta_{\alpha\beta}^{(3)} + D_4\delta_{\alpha 4}\delta_{\beta 4}$ with $D_4 - D_s = +1/6 \neq 0$, producing finite $\mathcal{O}(\alpha)$ Lorentz-violating operator splittings between spatial $\mathcal{O}_i$ and temporal $\mathcal{O}_4$ components (e.g., $+2/9$ in $Z_\triangle$, $+10/27$ in the full vertex) and orientation-dependent SMOM conversions.
4. **Targeted algebraic audit of `arXiv:2607.00564`**:
   - **Substantive defect found in Sec. 3.3 (Eq. for $\delta\Lambda^\triangle_{\mathrm{ud}}$, line 902 of the arXiv TeX source):** the prefactor $-\frac{e^2}{2} Q_\tau (Q_u + Q_d)[\Lambda^{\triangle,(c)} - \Lambda^{\triangle,(d)}]$ omits the isovector $\frac{Q_u - Q_d}{2}$ piece of the valence quark line, capturing only $+1/(2\epsilon)$ of the one-loop triangle UV pole (25% of the anomalous dimension and 0% of the gauge parameter $\xi$) and missing $+(3/2 + \xi)/\epsilon$ (75% of the anomalous dimension and 100% of $\xi$).
   - **Confirmed exact:** all 16 Wick-contraction charge factors in $G_{00}^\gamma, G_{01}^\gamma, G_{11}^\gamma, G^W$, and $\delta G_{11} = \frac{e^2}{4}(F - V)$, as well as the initial-state kernels $B_1(\hat s), B_2(\hat s)$ against Di Carlo et al. (`arXiv:2603.29016`).

**What is NOT solved (still open):**
- Non-perturbative lattice QCD+QED simulations of $\delta G_{11}(t,\mu)$ and the three-point non-factorizable correlator (no public QCD+QED $(V),(F)$ or 3-point correlator datasets were found on GitHub, Zenodo, or arXiv ancillary files; RBC/UKQCD `arXiv:2602.24132` shows blinded preliminary integrands only).
- Two-loop $\mathcal{O}(\alpha\alpha_s)$ conversion factors from $\overline{\mathrm{MS}}$ or $\overline{\mathrm{RI}}\text{-SMOM}_x$ to $\mathrm{PV}_\Lambda$ or $\Theta_\Delta$.
- Non-perturbative lattice runs for the double inverse problem ($\rho^+_{\mu\nu\alpha}$), $\mathrm{QED}_L$ vs $\mathrm{QED}_\infty$ finite-volume corrections, continuum extrapolation, and non-$2\pi$ channel subtraction.
- Note that the short-distance matching uncertainty in the *dispersive* $\tau \to \pi\pi\nu_\tau$ approach was recently rendered negligible ($\pm 0.1\times 10^{-10}$) by Cirigliano, Hoferichter, and Valori (`arXiv:2602.11253`, PRL 137, 051902 (2026)) combined with `arXiv:2511.07507`, leaving the form-factor IB ratio $|F_\pi^V/f_+|$ as the dominant uncertainty; and Bruno, Lehner, Parrino, and Wang (`arXiv:2611.41322`) computed the $>m_\tau$ intermediate-window contribution $a_\mu^{>,\mathrm{ID}}(m_\tau) = 11.5(2.4)_{\mathrm{stat}}(1.4)_{\mathrm{syst}}\times 10^{-10}$ in isoQCD only.

## Reproducibility

Both scripts are self-contained and run on 1 CPU core in ~15 seconds total:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 submission/PC-005756/reproduce_matching.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 submission/PC-005756/reproduce_theta_delta.py
```

---

## 1. Conventions and Exact One-Loop $\overline{\mathrm{MS}} \leftrightarrow \overline{\mathrm{RI}}\text{-SMOM}_x$ Decomposition

We use Euclidean signature matching Appendix A of `arXiv:2607.00564`: $\{\mathring\gamma_\mu, \mathring\gamma_\nu\} = 2\delta_{\mu\nu}$, $\gamma_5 = \mathring\gamma_1\mathring\gamma_2\mathring\gamma_3\mathring\gamma_4$, $P_{L,R} = (1 \mp \gamma_5)/2$, and NDR anticommuting $\gamma_5$ in $d = 4 - 2\epsilon$ dimensions. The symmetric momentum point satisfies $\mathring p_1^2 = \mathring p_2^2 = \mathring q^2 = \mu^2$ with $\mathring q = \mathring p_1 - \mathring p_2$ and $\mathring p_1 \cdot \mathring p_2 = \mu^2/2$. In $R_\xi$ gauge,
$$\mathring\Delta_{\alpha\beta}(\mathring k) = \frac{1}{\mathring k^2}\left(\delta_{\alpha\beta} - (1-\xi)\frac{\mathring k_\alpha \mathring k_\beta}{\mathring k^2}\right),$$
so $\xi = 0$ is Landau gauge and $\xi = 1$ is Feynman gauge (matching `arXiv:2209.05289`). The semileptonic operator is written as $\mathcal{O} = (\bar d \gamma_\mu P_L u)(\bar\nu_\ell \gamma^\mu P_L \ell)$ with incoming $u(\mathring p_1)$, outgoing $d(\mathring p_2)$, incoming $\ell(\mathring p_1)$, outgoing $\nu_\ell(\mathring p_2)$, and charges $Q_u = 2/3$, $Q_d = -1/3$, $Q_\ell = -1$, $Q_\nu = 0$ ($Q_\ell + Q_u = Q_d$). The double-trace $\overline{\mathrm{RI}}\text{-SMOM}_x$ projector from Boyle et al. (`arXiv:2606.04729`, proven equivalent via Fierz identity to Gorbahn et al. `arXiv:2209.05289`) is
$$\mathcal{P}[A \otimes B] = \sum_{\mu=1}^4 \mathrm{tr}[P^\mu_x P_R A]\,\mathrm{Tr}[\mathring\gamma_\mu P_R B], \qquad P^\mu_x = \frac{\mathring q^\mu}{6 N_c \mu^2}\big((x+1)\mathring{\slashed p}_1 + (x-2)\mathring{\slashed p}_2\big),$$
where $x = 1/2$ corresponds to the standard $\overline{\mathrm{RI}}\text{-SMOM}$ projector ($P^\mu_{1/2} = \frac{\mathring q^\mu \mathring{\slashed q}}{4 N_c \mu^2}$). Note the wave-function convention of `arXiv:2607.00564` Eq. (Zr) gives $Z_r = \sigma_r$ (inverse of $Z_{2,r}$ in `arXiv:2209.05289`), so $Z_\mathcal{O} = \sqrt{Z_\tau}\, Z_{V,\mathrm{ud}}\, Z_\triangle$ and $\mathcal{C}_\mathcal{O}^{\overline{\mathrm{MS}}\to\overline{\mathrm{RI}}\text{-SMOM}_x} = Z_\mathcal{O}^{\overline{\mathrm{MS}}}/Z_\mathcal{O}^{\overline{\mathrm{RI}}\text{-SMOM}_x}$.

### 1.1 Master Integrals and Evanescent Operators

Define $L \equiv \ln(\mu^2/\mu_R^2)$ and the exact symmetric-point triangle constant
$$\Phi \equiv \Phi^{(1)}(1,1) = \frac{4}{\sqrt{3}}\,\mathrm{Cl}_2\!\left(\frac{\pi}{3}\right) = \frac{4}{\sqrt{3}}\,\mathrm{Im}\,\mathrm{Li}_2\!\left(e^{i\pi/3}\right) = 2.34390723868945889\ldots$$
verified against Feynman-parameter integration to $<10^{-24}$. Using Passarino–Veltman reduction (where the symmetric-point and same-side scalar and tensor integrals reduce to $\Phi$, $\ln 2$, and $L$, and all $d$-dimensional tensor contractions are executed symbolically in `reproduce_matching.py`), the normalized bare one-loop integrals (coefficients of $\frac{\alpha}{4\pi}$ times the respective charge product) are:
- **Self-energy:** $\sigma_f^b = 1 + \frac{\alpha}{4\pi} Q_f^2\,\xi\left(\frac{1}{\epsilon} - L + 1\right)$.
- **Opposite-side vector bilinear ($u$–$d$):**
  $$I_{V,\mathrm{opp}} = \xi\left(\frac{1}{\epsilon} - L + 1\right),$$
  exact for all $x$ and $\xi$ (all $\Phi$ and $x$ terms cancel identically by the vector Ward identity).
- **Opposite-side 4-fermion vertex ($\ell$–$d$, with NDR rule $\gamma_\alpha\gamma_\rho\gamma_\mu P_L\otimes\gamma^\mu\gamma^\rho\gamma^\alpha P_L = (4-8\epsilon)\mathcal{O}+E_{\mathrm{LR}}$):**
  $$I_{\ell d} = \xi\left(\frac{1}{\epsilon} - L + 2 - \Phi\right) + \left(\frac{1}{3} - \frac{2x}{3}\right)\Phi - 2.$$
- **Same-side 4-fermion vertex ($\ell$–$u$, with $\gamma_\mu P_L\gamma_\rho\gamma_\alpha\otimes\gamma^\mu P_L\gamma^\rho\gamma^\alpha = (16-4\epsilon)\mathcal{O}+E_{\mathrm{LL}}$ as in Eq. (evanescent operator) of `arXiv:2209.05289`):**
  $$I_{\ell u} = -(3+\xi)\left(\frac{1}{\epsilon} - L\right) + \xi(4\ln 2 - 2) + 12\ln 2 - 7.$$

### 1.2 Exact 3-Way Decomposition of $Z_\mathcal{O}^{\overline{\mathrm{RI}}\text{-SMOM}_x}(\mu)/Z_\mathcal{O}^{\overline{\mathrm{MS}}}(\mu_R)$

Defining $Z_X^{\overline{\mathrm{RI}}\text{-SMOM}_x}(\mu)/Z_X^{\overline{\mathrm{MS}}}(\mu_R) = 1 + \frac{\alpha}{4\pi}\,\Delta Z_X$ with physical charges $Q_u = 2/3, Q_d = -1/3, Q_\ell = -1$ and the $\overline{\mathrm{MS}}$ counterterms $Z_{\tau^{1/2}}^{\overline{\mathrm{MS}}} = 1 + \frac{\alpha}{4\pi}\frac{\xi}{2\epsilon}$, $Z_{V,\mathrm{ud}}^{\overline{\mathrm{MS}}} = 1 + \frac{\alpha}{4\pi}\frac{\xi}{2\epsilon}$, $Z_\triangle^{\overline{\mathrm{MS}}} = 1 - \frac{\alpha}{4\pi}\frac{2+\xi}{\epsilon}$ (whose product is $Z_{\mathcal{O}\mathcal{O}}^{\overline{\mathrm{MS}}} = 1 - \frac{\alpha}{4\pi}\frac{2}{\epsilon}$, matching Eq. (ZOO MSbar) of `arXiv:2209.05289`):

| Factor $X$ | $\Delta Z_X = \big(Z_X^{\overline{\mathrm{RI}}\text{-SMOM}_x}(\mu)/Z_X^{\overline{\mathrm{MS}}}(\mu_R) - 1\big)/(\frac{\alpha}{4\pi})$ |
|---|---|
| $\sqrt{Z_\tau}$ | $\frac{1}{2}\xi(1 - L)$ |
| $Z_{V,\mathrm{ud}}$ | $\frac{1}{2}\xi(1 - L)$ |
| $Z_\triangle$ | $(2+\xi)L + \left(\frac{2x-1}{9} + \frac{\xi}{3}\right)\Phi + \left(8 + \frac{8\xi}{3}\right)\ln 2 - 4 - 2\xi$ |
| **Total $Z_\mathcal{O}$** | $2L + \left(\frac{2x-1}{9} + \frac{\xi}{3}\right)\Phi + \left(8 + \frac{8\xi}{3}\right)\ln 2 - 4 - \xi$ |

**Verification against `arXiv:2209.05289` Eq. (conversion SMOM):** Taking $\mathcal{C}_\mathcal{O}^{\overline{\mathrm{MS}}\to\overline{\mathrm{RI}}\text{-SMOM}_x} = 1 - \frac{\alpha}{4\pi}\Delta Z_\mathcal{O}$ gives
$$\mathcal{C}_\mathcal{O}^{\overline{\mathrm{MS}}\to\overline{\mathrm{RI}}\text{-SMOM}_x} = 1 + \frac{\alpha}{4\pi}\left[-2L - \left(\frac{\Phi}{3} + \frac{8}{3}\ln 2 - 1\right)\xi - \frac{2\Phi}{9}x - \left(4 - 8\ln 2 + \frac{\Phi}{9}\right)\right]$$
$$= 1 + \frac{\alpha}{4\pi}\big[-2L - 1.629695\,\xi - 0.520868\,x - 1.284743\big],$$
matching every printed digit of `arXiv:2209.05289` (`-2 ln(-p^2/mu^2) - 1.62969 xi - 0.520868 x - 1.28474`). Remarkably, at $x = 1/2, \xi = 0$, $\Phi^{(1)}(1,1)$ cancels identically, leaving the exact constant $4 - 8\ln 2 = -1.54517744\ldots$ (`-1.54518` in `arXiv:2209.05289`).

**Check of $\mu$-independence of `arXiv:2607.00564` Sec. 2.4:** In Feynman gauge ($\xi=1$), the $\ln(\mu^2)$ coefficients in the decay rate sum as $-4$ (from $[C_\mathcal{O}(\mu)]^2$) $-1$ (from $Z_\tau(\mu)$ in $d\Gamma^{\mathrm{init}}$) $-1$ (from $2Z_{V,\mathrm{ud}}(\mu)$ entering via $d\Gamma^{\mathrm{fin}}(\mu)$ and canceled by $\delta G_{11}$) $+6$ (from $2Z_\triangle(\mu)$ in $d\Gamma^{\mathrm{nonf}}$) $= 0$. In Landau gauge ($\xi=0$), $Z_{V,\mathrm{ud}}^{\overline{\mathrm{RI}}\text{-SMOM}_x}(\mu) = 1 + \mathcal{O}(\alpha\alpha_s)$ is completely independent of $\mu$ and $x$ at one loop, and the $\ln(\mu^2)$ balance simplifies to $-4 + 0 + 0 + 4 = 0$.

### 1.3 Asymptotic Pauli–Villars ($W$-Mass) Split ($\Lambda \gg \mu$, $\xi = 1$)

With $\mathring\Delta_{\alpha\beta}^{\mathrm{PV,UV}}(\mathring k) = \delta_{\alpha\beta}/(\mathring k^2 + \Lambda^2)$ and $L_P \equiv \ln(\Lambda^2/\mu_R^2)$:
- $\sigma_f^{b,\mathrm{PV,UV}} = I_{V,\mathrm{opp}}^{\mathrm{PV,UV}} = I_{\ell d}^{\mathrm{PV,UV}} = \frac{1}{\epsilon} - L_P - \frac{1}{2}$,
- $I_{\ell u}^{\mathrm{PV,UV}} = -\frac{4}{\epsilon} + 4L_P - 5$.

For the leptonic Fermi operator ($Q_e Q_\mu = +1$, opposite side), $I_{\ell d}^{\mathrm{PV,UV}} - \sigma_f^{b,\mathrm{PV,UV}} = 0$ identically, reproducing $\mathcal{C}_F^{W\text{-mass}\to\overline{\mathrm{MS}}} = 1$ from `arXiv:2209.05289`. For the semileptonic operator, the 3-way split of $Z_X^{\mathrm{PV,UV}}(\Lambda)/Z_X^{\overline{\mathrm{MS}}}(\mu_R) - 1$ (in units of $\frac{\alpha}{4\pi}$) is:
$$\sqrt{Z_\tau}:\; -\frac{1}{2}L_P - \frac{1}{4}, \qquad Z_{V,\mathrm{ud}}:\; -\frac{1}{2}L_P - \frac{1}{4}, \qquad Z_\triangle:\; 3L_P - \frac{19}{6},$$
summing to $\mathcal{C}_\mathcal{O}^{W\text{-mass}\to\overline{\mathrm{MS}}} = 1 + \frac{\alpha}{4\pi}\left(2\ln\frac{M_W^2}{\mu_R^2} - \frac{11}{3}\right)$, reproducing the exact $-11/3$ constant printed at $\mu_R = M_W$ ($L_P = 0$) in `arXiv:2209.05289` Eq. (converion MS W-Reg).

---

## 2. Exact Finite-$(\Lambda/\mu)$ Pauli–Villars Conversions (Feynman Gauge $\xi=1$)

For the Euclidean Pauli–Villars scheme of `arXiv:2607.00564` Eq. (PV), $\mathring\Delta_{\alpha\beta}^{\mathrm{PV,IR}}(\mathring k) = \delta_{\alpha\beta}\frac{\Lambda^2}{\mathring k^2(\mathring k^2 + \Lambda^2)} = \delta_{\alpha\beta}\left(\frac{1}{\mathring k^2} - \frac{1}{\mathring k^2 + \Lambda^2}\right)$, the scheme conversion ratio of Eq. (973) in `arXiv:2607.00564` is both UV- and IR-finite at $\mathring p_1^2 = \mathring p_2^2 = \mathring q^2 = \mu^2$:
$$\frac{Z_X^{\overline{\mathrm{RI}}\text{-SMOM}_x}(\mu)}{Z_X^{\mathrm{PV}}(\Lambda)} = 1 + \frac{\alpha}{4\pi}\,\delta_X(r, x) + \mathcal{O}(\alpha\alpha_s, \alpha^2), \qquad r \equiv \frac{\Lambda}{\mu}.$$

### 2.1 Closed-Form Identities

1. **Exact massive-photon Ward identity for all $r > 0$ and all $x$:**
   $$I_{V,\mathrm{opp}}^{\mathrm{PV}}(r) = I_\sigma^{\mathrm{PV}}(r) = -r^2 + \ln(1+r^2) + r^2(r^2+2)\ln\!\left(1 + \frac{1}{r^2}\right),$$
   yielding
   $$\delta_{\tau^{1/2}}(r) = \delta_{V,\mathrm{ud}}(r, x) = \frac{1}{2} I_\sigma^{\mathrm{PV}}(r), \qquad \delta_{V,\mathrm{ud}}(1, x) = 2\ln 2 - \frac{1}{2} = +0.886294361120.$$
   For $r \gg 1$, $\delta_{V,\mathrm{ud}}(r) = \frac{1}{2}\ln r^2 + \frac{3}{4} + \mathcal{O}(r^{-2}\ln r)$.
2. **Exact vanishing of the same-side triangle conversion at $\Lambda = \mu, m_\tau = 0$:**
   At $r = 1$ with Feynman parameters $u = a+b$, $w = 2v-1$, the $u$-integrated $l^0$ and $l^2$ pieces are
   $$f_{l^0}(w) = \frac{4\big[w^2 + (1-w^2)\ln(1-w^2)\big]}{w^4}, \qquad f_{l^2}(w) = -f_{l^0}(w),$$
   canceling **pointwise** for every $w \in [0,1]$, so $I_{\ell u}^{\mathrm{PV}}(1, m_\tau=0) = 0$ identically.

### 2.2 Converged Numerical Table and Cross-Checks

Using cosine-clustered Gauss–Legendre quadrature ($N\times N$ points on $(u, v) \in [0,1]^2$):
- **Convergence at $r=1, x=1/2, m_\tau=0$:** $N=24 \to \delta_\triangle = +0.057317878277$; $N=48 \to +0.057317873138$; $N=96, 128, 192 \to +0.057317873115$ (12 stable digits).
- **Independent 4D Euclidean momentum-space cross-check** (no Feynman parameters, hyperspherical coordinates $N_R=96, N_{\mathrm{ang}}=48$): max absolute difference across $\{I_\sigma, I_V, I_{\ell d}, I_{\ell u}, \delta_\triangle\}$ is $9.5\times 10^{-5}$ at $r=1$ and $1.5\times 10^{-4}$ at $r=2$.
- **Exact $r \to \infty$ asymptotic check** (at $x=1/2, m_\tau=0$): targets $\delta_{V,\mathrm{ud}} - \ln r = +\frac{3}{4}$, $\delta_\triangle + 6\ln r = -\frac{17}{6} + \frac{\Phi}{3} + \frac{32}{3}\ln 2 = +5.34153901$, $\delta_\mathcal{O} + 4\ln r = -\frac{4}{3} + \frac{\Phi}{3} + \frac{32}{3}\ln 2 = +6.84153901$; at $r = 1000$, we obtain $+0.75000017$, $+5.34146089$, and $+6.84146123$, respectively.

| $r = \Lambda/\mu$ | $\delta_{\tau^{1/2}}(r)$ | $\delta_{V,\mathrm{ud}}(r)$ | $\delta_\triangle(r, x=\frac{1}{2})$ | $\delta_\mathcal{O}(r, x=\frac{1}{2})$ | $\partial_x\delta_\triangle(r)$ |
|---:|---:|---:|---:|---:|---:|
| 0.25 | $+0.18167176$ | $+0.18167176$ | $+0.26581801$ | $+0.62916154$ | $+0.09880476$ |
| 0.50 | $+0.43922619$ | $+0.43922619$ | $+0.38714407$ | $+1.26559645$ | $+0.21340568$ |
| 1.00 | $+0.88629436$ | $+0.88629436$ | $+0.05731787$ | $+1.82990660$ | $+0.35569669$ |
| 1.50 | $+1.22251160$ | $+1.22251160$ | $-0.61090342$ | $+1.83411978$ | $+0.42329139$ |
| 2.00 | $+1.48244157$ | $+1.48244157$ | $-1.35621038$ | $+1.60867276$ | $+0.45784281$ |
| 3.00 | $+1.86663807$ | $+1.86663807$ | $-2.77639913$ | $+0.95687701$ | $+0.48907550$ |
| 5.00 | $+2.36603896$ | $+2.36603896$ | $-5.06610486$ | $-0.33402694$ | $+0.50841302$ |
| 10.00 | $+3.05424761$ | $+3.05424761$ | $-8.73565439$ | $-2.62715917$ | $+0.51760602$ |

Since $\delta_\triangle(r, x)$ is strictly linear in $x$, the last column gives the exact value for any $x \in \mathbb{R}$. Note that $\partial_x\delta_\triangle(r) \to \frac{2\Phi}{9} = +0.52086828$ as $r \to \infty$.

### 2.3 Physical $\tau$ Mass Correction at $\Lambda = \mu$ and Size in $a_\mu^{\mathrm{HVP,LO}}[\pi\pi,\tau]$

If the physical $\tau$ mass $m_\tau = 1.77686\text{ GeV}$ is kept inside the lattice $\tau$ propagator of $\Lambda^\triangle$ (while quarks remain massless; the numerator $m_\tau$ term vanishes under $\mathcal{P}$):

| $\mu$ [GeV] | $m_\tau/\mu$ | $\delta_\triangle(1, \frac{1}{2}; m_\tau)$ | Shift vs $m_\tau=0$ | $2\,\Delta\delta_\triangle\,\frac{\alpha}{4\pi}$ | $\Delta a_\mu$ [$10^{-10}$] |
|---:|---:|---:|---:|---:|---:|
| 2.00 | 0.8884 | $-0.23858728$ | $-0.29590515$ | $-3.437\times 10^{-4}$ | $-0.175$ |
| 2.50 | 0.7107 | $-0.18175421$ | $-0.23907208$ | $-2.777\times 10^{-4}$ | $-0.142$ |
| 3.00 | 0.5923 | $-0.13629172$ | $-0.19360960$ | $-2.249\times 10^{-4}$ | $-0.115$ |
| 4.00 | 0.4442 | $-0.07378406$ | $-0.13110193$ | $-1.523\times 10^{-4}$ | $-0.078$ |
| 6.00 | 0.2961 | $-0.01174934$ | $-0.06906721$ | $-8.022\times 10^{-5}$ | $-0.041$ |

Using the reference two-pion integral $\tilde a_\mu \simeq 510\times 10^{-10}$ (`arXiv:2511.07507`) and $\alpha/(4\pi) = 5.8070\times 10^{-4}$:
- Converting $\delta G_{11}^{\mathrm{PV}}(t,\Lambda) \to \delta G_{11}^{\overline{\mathrm{RI}}\text{-SMOM}_x}(t,\mu)$ shifts $\delta G_{11}(t,\mu) - \delta G_{11}^{\mathrm{PV}}(t,\Lambda) = -I_\sigma^{\mathrm{PV}}(\Lambda/\mu)\frac{\alpha}{4\pi}G^W_{\mathrm{QCD}}(t)$, which at $\Lambda = \mu$ is $-0.525\times 10^{-10}$ on the full $2\pi$ integral (and $-0.206\times 10^{-10}$ per $200\times 10^{-10}$ of the intermediate window).
- $2(Z_\triangle^{\overline{\mathrm{RI}}\text{-SMOM}_{1/2}}/Z_\triangle^{\mathrm{PV}} - 1)$ is $+0.034\times 10^{-10}$ at $\Lambda = \mu$ and $-0.803\times 10^{-10}$ at $\Lambda = 2\mu$.
- For reference, the total $\mathcal{O}(\alpha)$ conversion $2(\mathcal{C}_\mathcal{O}^{\overline{\mathrm{MS}}\to\overline{\mathrm{RI}}\text{-SMOM}_{1/2}}-1)$ at $\xi=1, \mu=\mu_R$ is $-1.881\times 10^{-10}$, and $2(\mathcal{C}_\mathcal{O}^{W\text{-mass}\to\overline{\mathrm{MS}}}-1)$ at $\mu_R = M_W$ is $-2.172\times 10^{-10}$.

---

## 3. Analysis of the Smooth 3D Spatial-Momentum Cutoff Scheme $\Theta_\Delta(\Lambda - |\boldsymbol{k}|)$

Equation (expscheme) of `arXiv:2607.00564` (written there with cutoff scale $\mu$ in $\Theta_\Delta(\mu - |\boldsymbol{k}|)$, denoted $\Lambda$ here to keep it distinct from the SMOM subtraction scale $\mu$) proposes regulating the photon propagator by
$$\frac{1}{\mathring k^2 + m_\gamma^2} \longrightarrow \frac{\Theta_\Delta(\Lambda - |\boldsymbol{k}|)}{\mathring k^2 + m_\gamma^2}, \qquad \Theta_\Delta(y) = \frac{1}{2}\left(1 + \tanh\frac{y}{\Delta}\right),$$
while keeping $\mathring k_4 \in (-\infty, \infty)$ unregulated (equivalently $k_0 \in (-\infty, \infty)$ in the hadronic rest frame in Eq. (dGamma\_nonf)). We identify two structural properties:

### 3.1 Residual IR-Divergence Leak in Eq. (dGamma\_nonf) for Any $\Delta > 0$

In Eq. (dGamma\_nonf) of `arXiv:2607.00564`, $\mathcal{G}_{\mathrm{real}}(m_\gamma)$ is multiplied by the sharp step function $\theta(m_\tau^* - |\boldsymbol{k}|)$ (which equals exactly $1$ at $|\boldsymbol{k}|=0$), whereas $\mathcal{G}_{\mathrm{virt},0}(m_\gamma)$ is multiplied by $\Theta_\Delta(\Lambda - |\boldsymbol{k}|)$, which satisfies
$$1 - \Theta_\Delta(\Lambda) = \frac{1}{e^{2\Lambda/\Delta} + 1} > 0.$$
Thus the soft $\ln(m_\gamma/m_\tau)$ IR divergence fails to cancel strictly for any $\Delta > 0$: e.g., $1 - \Theta_\Delta(\Lambda) = 2.06\times 10^{-9}$ at $\Delta/\Lambda = 0.10$, $4.54\times 10^{-5}$ at $\Delta/\Lambda = 0.20$, $1.27\times 10^{-3}$ at $\Delta/\Lambda = 0.30$, and $1.80\times 10^{-2}$ at $\Delta/\Lambda = 0.50$. **Minimal fix:** replace $\Theta_\Delta(\Lambda - |\boldsymbol{k}|)$ by $\widetilde\Theta_\Delta(\Lambda - |\boldsymbol{k}|) \equiv \Theta_\Delta(\Lambda - |\boldsymbol{k}|)/\Theta_\Delta(\Lambda)$ (or a flat-top smooth function identically $1$ on $[0, \Lambda_0]$ with $\Lambda_0 > 0$).

### 3.2 Exact $O(4) \to O(3)$ Lorentz-Violating Breaking Even as $\Lambda/\mu \to \infty$

In the sharp limit $\Delta \to 0$ with $\Lambda \gg \mu$, the difference between the 3D spatial cutoff $\theta(\Lambda - |\boldsymbol{k}|)/\mathring k^2$ and $\mathrm{PV}_\Lambda$ in the UV tensor integral $\hat\int [\mathring\Delta^{3\mathrm{D}} - \mathring\Delta^{\mathrm{PV,IR}}]\,(\mathring k_\alpha \mathring k_\beta)/\mathring k^4 = D_s\delta_{\alpha\beta}^{(3)} + D_4\delta_{\alpha 4}\delta_{\beta 4}$ is evaluated analytically by integrating $\mathring k_4 \in (-\infty, \infty)$ first and then $|\boldsymbol{k}| \in [0,\infty)$:
$$D_s = -\frac{7}{24} + \frac{1}{2}\ln 2 = +0.0549069236, \qquad D_4 = -\frac{1}{8} + \frac{1}{2}\ln 2 = +0.2215735903,$$
with $D_4 - D_s = +\frac{1}{6} \neq 0$ and $3D_s + D_4 = 2\ln 2 - 1$.

Consequently, **even in the continuum UV limit $\Lambda/\mu \to \infty$**, the 3D spatial cutoff is not a scalar operator renormalization: it splits $\mathcal{O} = \mathcal{O}_4 + \sum_{i=1}^3 \mathcal{O}_i$ diagonally (no off-diagonal mixing) into spatial and temporal components with finite $\mathcal{O}(\alpha)$ differences (coefficients of $\frac{\alpha}{4\pi}$ in $I_X^{\mathrm{3D}} - I_X^{\mathrm{PV}}$):

| Contribution | Spatial $\mathcal{O}_i$ | Temporal $\mathcal{O}_4$ | $\mathcal{O}_4 - \mathcal{O}_i$ |
|---|---|---|---:|
| $V_{ud}$ (unit charge) | $-\frac{5}{6} + 2\ln 2\;(+0.552961)$ | $-\frac{3}{2} + 2\ln 2\;(-0.113706)$ | $-\frac{2}{3}$ |
| $\ell$–$d$ (unit charge) | $-\frac{7}{6} + 2\ln 2\;(+0.219628)$ | $-\frac{1}{2} + 2\ln 2\;(+0.886294)$ | $+\frac{2}{3}$ |
| $\ell$–$u$ (unit charge) | $4 - 8\ln 2\;(-1.545177)$ | $4 - 8\ln 2\;(-1.545177)$ | $0$ |
| **Triangle total** | $-\frac{55}{18} + 6\ln 2\;(+1.103328)$ | $-\frac{17}{6} + 6\ln 2\;(+1.325550)$ | $+\frac{2}{9}$ |
| **All vertices total** | $-\frac{155}{54} + \frac{50}{9}\ln 2\;(+0.980447)$ | $-\frac{5}{2} + \frac{50}{9}\ln 2\;(+1.350818)$ | $+\frac{10}{27}$ |

Similarly, the fermion self-energy obeys $I_\sigma^{\mathrm{3D}}(\mathring p, \Lambda) - I_\sigma^{\mathrm{PV}}(\Lambda) \to -\frac{5}{6} + 2\ln 2 - \frac{2}{3}(\mathring p_4/\mu)^2$, with the exact closed form $I_\sigma^{\mathrm{3D}}(\mathring p=(0,0,0,\mu),\Lambda) = \ln(4\Lambda^2/\mu^2 + 1)$ verified for all $\Lambda > 0$.

At finite $\Lambda = \mu$ ($\Delta/\Lambda = 0.10, x = 1/2$, Lorentzian-flattening map $k_4 = |\boldsymbol{k}|\tan u$ split at $\{0, \pm\mathring p_{1,4}, \pm\mathring p_{2,4}\}$ with $N_{k_3}=80, N_{k_4}=80, N_{\mathrm{ang}}=32$; residual convergence error $<3\times 10^{-5}$ from $(48,48,20)\to(80,80,32)\to(112,112,40)$ and matching exact 1D/2D `mpmath` $k_4$-residue values of $I_\sigma$ to $\le 2\times 10^{-5}$ across all four orientations), the SMOM conversion depends strongly on the Euclidean orientation of $(\mathring p_1, \mathring p_2)$ relative to $\hat e_4$:

| SMOM Orientation ($\mathring p_1^2=\mathring p_2^2=\mathring q^2=\mu^2$) | $I_\sigma$ | $I_\sigma$ (exact res.) | $I_V$ | $\delta_\triangle$ |
|---|---:|---:|---:|---:|
| A: $\mathring p_1=(1,0,0,0),\,\mathring p_2=(\frac12,\frac{\sqrt3}{2},0,0)$ | $+1.95319$ | $+1.95321$ | $+1.95324$ | $+1.03833$ |
| B: $\mathring p_1=\frac{1}{\sqrt2}(1,1,0,0),\,\mathring p_2=\frac{1}{\sqrt2}(1,0,0,1)$ | $+1.95319$ | $+1.95321$ | $+1.75134$ | $+0.95238$ |
| C: $\mathring p_1=\frac{1}{\sqrt2}(1,0,0,1),\,\mathring p_2=\frac{1}{\sqrt2}(0,1,0,1)$ | $+1.80259$ | $+1.80259$ | $+2.05573$ | $+0.95519$ |
| D: $\mathring p_1=(0,0,0,1),\,\mathring p_2=(\frac{\sqrt3}{2},0,0,\frac12)$ | $+1.60552$ | $+1.60552$ | $+1.92863$ | $+0.78008$ |

Convergence at $\Lambda = \mu = 1, \Delta/\Lambda = 0.10$: Orientation A gives $\delta_\triangle = +1.038300$ $(48,48,20)$, $+1.038333$ $(80,80,32)$, $+1.038306$ $(112,112,40)$; Orientation D gives $+0.780071$, $+0.780077$, $+0.780078$. Across $\Delta/\Lambda \in \{0.02, 0.05, 0.10, 0.20, 0.30\}$, $\delta_\triangle(A)$ varies from $+1.06142$ to $+0.88852$ (with $D - A$ between $-0.26802$ and $-0.21756$).

At $\Lambda/\mu = 3, 6, 12$ (sharp $\Delta=0$), $\delta_\triangle^{\mathrm{3D}} - \delta_\triangle^{\mathrm{PV}}$ converges smoothly onto the exact analytic limits: Orientation A ($\hat q_4 = 0$): $-0.00632 \to -0.63913 \to -0.93535 \to -1.10333$ (and $I_V^{\mathrm{3D}}-I_V^{\mathrm{PV}}$: $+0.50764 \to +0.54152 \to +0.55014 \to +0.55296$); Orientation D ($\hat q_4 = 1/2$): $-0.15585 \to -0.72095 \to -0.99769 \to -1.15888$ (and $I_V^{\mathrm{3D}}-I_V^{\mathrm{PV}}$: $+0.35700 \to +0.37883 \to +0.38442 \to +0.38629$); difference $D - A$: $-0.14953 \to -0.08182 \to -0.06234 \to -1/18 = -0.05556$. Therefore, using $\Theta_\Delta(\Lambda-|\boldsymbol{k}|)$ in Eq. (dGamma\_nonf) requires either switching to an $O(4)$-covariant PV regulator (recommended) or accounting for the separate renormalization of $\mathcal{O}_0$ and $\mathcal{O}_i$ (since $R_{0|\nu\alpha}=0$ removes only $\mu=0$, not the weak index $\nu=0$).

---

## 4. Targeted Audit of `arXiv:2607.00564`

1. **Defect in $\delta\Lambda^\triangle_{\mathrm{ud}}$ (Sec. 3.3, line 902 of TeX source):** The formula
   $$\delta\Lambda_{\mathrm{ud}}^\triangle(\mathring p, \mathring p') = -\frac{e^2}{2} Q_\tau (Q_u + Q_d) Z_V^{\mathrm{QCD}}\big[\Lambda^{\triangle,(c)}(\mathring p, \mathring p') - \Lambda^{\triangle,(d)}(\mathring p, \mathring p')\big]$$
   assigns the isoscalar charge $\frac{1}{2}(Q_u+Q_d) = 1/6$ to the connected triangle diagram (and drops a factor of 2 or mis-weights the disconnected diagram relative to the connected one). In fact, for the weak current $\bar d \gamma_\mu^L u$, the two valence quark legs carry unequal charges $Q_u = +2/3$ and $Q_d = -1/3$ and correspond to inequivalent Dirac topologies (same-side $LL$ with UV pole $-(3+\xi)/\epsilon$ vs opposite-side $LR$ with UV pole $+\xi/\epsilon$). Decomposing $Q_u\Lambda^{\triangle,u} + Q_d\Lambda^{\triangle,d} = \frac{Q_u+Q_d}{2}(\Lambda^{\triangle,u}+\Lambda^{\triangle,d}) + \frac{Q_u-Q_d}{2}(\Lambda^{\triangle,u}-\Lambda^{\triangle,d})$:
   - The isoscalar piece gives $Q_\tau \frac{Q_u+Q_d}{2}[-(3+\xi)+\xi]/\epsilon = +\frac{1}{2\epsilon}$ (only 25% of the one-loop QED anomalous dimension $2/\epsilon$ and 0% of the gauge dependence $\xi/\epsilon$).
   - The omitted isovector piece gives $Q_\tau \frac{Q_u-Q_d}{2}[-(3+\xi)-\xi]/\epsilon = +(\frac{3}{2}+\xi)/\epsilon$ (75% of the anomalous dimension and 100% of $\xi/\epsilon$).
   - Only their sum $+(2+\xi)/\epsilon$ cancels $Z_{\mathcal{O}\mathcal{O}}^{\overline{\mathrm{MS}}} = -2/\epsilon$ and the gauge dependence from $Z_\tau^{1/2}$ and $Z_{V,\mathrm{ud}}$. (The disconnected sea-loop diagram $\Lambda^{\triangle,(d)}$ genuinely carries $Q_\tau(Q_u+Q_d)$.) Note also a minor labeling swap in Eq. (2.6) ($\mathcal{J}_\mu^{L,-} = \bar u \gamma_\mu^L d$ vs $\bar d \gamma_\mu^L u$ for $\tau^- \to \nu_\tau$).
2. **Confirmed exact:** All 16 Wick-contraction charge factors in $G_{00}^\gamma, G_{01}^\gamma, G_{11}^\gamma, G^W$, the exact cancellation $\delta G_{11} = \frac{e^2}{4}(F - V)$, and the full initial-state kernels $B_1(\hat s), B_2(\hat s)$ vs `arXiv:2603.29016`'s $g_T(\hat s)$ are all verified symbolically to zero error.
3. **Minor typos noticed while reading:** $\theta(\hat s - 1)$ should be $\theta(1 - \hat s)$ in the definition of $\mathfrak{L}(t)$ (Sec. 2.2, line 360 of the arXiv TeX source), and the $t$-integration interval $[(\mt-\mg)^2, s]$ in Sec. 4 (line 1063) should be $[s, (\mt-\mg)^2]$.

## References (all opened directly)

- M. Bruno, T. Izubuchi, C. Lehner, A. S. Meyer, J. Parrino, X. Tuo, *Isospin-breaking effects in inclusive hadronic $\tau$ data for the muon $(g-2)$ from first principles*, `arXiv:2607.00564` (2026).
- M. Gorbahn, S. Jäger, F. Moretti, E. van der Merwe, *Electroweak corrections to the semileptonic weak Hamiltonian in RI-(S)MOM schemes*, `arXiv:2209.05289` (2022).
- P. A. Boyle, M. Bruno, M. Gorbahn, S. Jäger, C. Lehner, F. Moretti, J. Parrino, *A note on momentum subtraction schemes for quark bilinears and semileptonic operators*, `arXiv:2606.04729` (2026).
- V. Cirigliano, M. Hoferichter, N. Valori, *Pion $\beta$ decay and $\tau\to\pi\pi\nu_\tau$ beyond leading logarithms*, `arXiv:2602.11253`, Phys. Rev. Lett. 137, 051902 (2026).
- G. Colangelo, M. Cottini, M. Hoferichter, S. Holz, *Radiative corrections to $\tau\to\pi\pi\nu_\tau$*, `arXiv:2511.07507` (2025/2026).
- M. Bruno, C. Lehner, J. Parrino, H.-Y. Wang, *Reconstructing the hadronic vacuum polarization above a timelike cut in lattice QCD*, `arXiv:2611.41322` (2026).
- M. Di Carlo et al., *First-principle evaluation of inclusive hadronic $\tau$ decays in QCD+QED*, `arXiv:2603.29016`, PoS(LATTICE2025)249 (2026).
- J. Parrino et al. (RBC/UKQCD), *Isospin breaking corrections to the hadronic vacuum polarization with stochastic coordinate sampling*, `arXiv:2602.24132`, PoS(LATTICE2025) (2026).
- V. Biloshytskyi, *Electromagnetic isospin breaking in hadronic vacuum polarization within a VMD model*, `arXiv:2610.11861` (2026).
- A. Bashir, G. López-Castro, K. Raya, *Isospin breaking in $\rho\pi\pi$ couplings: $\rho^{+,0}$ width difference and muon $g-2$*, `arXiv:2610.28506` (2026, abstract opened).
- M. Gorbahn, S. Jäger, F. Moretti, *Beyond Leading Logarithms in $g_V$: The Semileptonic Weak Hamiltonian at $\mathcal{O}(\alpha\alpha_s^2)$*, `arXiv:2510.27648` (2025, abstract opened).
- N. Allen, D. Boito, M. Golterman, K. Maltman, L. M. Mansur, S. Peris, *Comparison of the hadronic vacuum polarization between hadronic $\tau$-decay data and lattice QCD*, `arXiv:2605.12205` (2026, abstract opened).
- F. A. Bresciani, M. Bruno, M. T. Hansen, *Finite-volume effects on smeared spectral densities*, `arXiv:2606.14349` (2026, abstract opened).
