# Hot-QCD topological susceptibility in a common scheme · PC-013894

**Partial result.** From 300 to 1000 MeV the reference curve is essentially **BMWc 2016** in the specified mass and flavor scheme. BMWc supplies **92.74–95.69%** of the pointwise inverse-variance weight at 300–570 MeV and **100%** from 600 MeV. [Athenodorou et al., Secs. 3.2–3.3 and Fig. 11](https://arxiv.org/pdf/2208.08921#page=20) already compared their spectral-projector results with isospin-corrected BMWc and pion-mass-rescaled Petreczky et al. data and reported a 2.5–3σ tension with BMWc at 300 and 365 MeV; adding modeled charm-threshold matching and common $m_s/m_\ell=27.42$ alignment leaves these excesses essentially unchanged at **+2.87σ at 300 MeV** and **+2.52σ at 365 MeV** (§4.1). Differences in absolute normalization across formulations remain unresolved.

For $Y=\chi_{\rm iso}^{1/4}=A(T/400\,{\rm MeV})^{-b}$ the main result and the BMWc comparison are

| Data | $A$ [MeV] | $b$ | $\chi^2$/nominal dof |
|---|---:|---:|---:|
| Common scheme, 300–600 MeV, correlated fit | **10.45 ± 0.41** | **1.895 ± 0.095** | 0.195/6 |
| BMWc alone, 290–600 MeV, diagonal tabulated errors only | **10.42(19)** | **1.89(7)** | 0.055/3 |

The second row uses BMWc's five tabulated temperatures, including 290 MeV, and omits the added common allowances. It shows where the normalization comes from. The first row uses a **working covariance** for eight samples of overlapping curves. Its errors are conditional. For example, assuming a correlation of 0.5 between distinct BMWc table entries increases the amplitude error to 0.47 MeV (§5.2).

## 1. Observable and common scheme

In equilibrium QCD with $\alpha_{\rm em}=0$, $\theta=0$ and all $\mu_q=0$, the target is

$$
\chi(T)=\left.\partial_\theta^2 f(\theta,T)\right|_0
       =\lim_{V_4\to\infty}\frac{\langle Q^2\rangle}{V_4}
$$

in the continuum. We compare published estimates of $Y$ in MeV over 155–1000 MeV. Some inputs near the crossover are at finite lattice spacing. The comparison does not itself take a continuum or volume limit.

**Mass convention.** Use $m_u=m_d=m_\ell^{\rm phys}=(m_u^{\rm phys}+m_d^{\rm phys})/2$, physical strange and $H_{\rm phys}^{-1}=m_s/m_\ell^{\rm phys}=27.42(12)$. The target is $N_f=2+1$ through 250 MeV and $2+1+1$ with physical dynamical charm above 250 MeV. The switch specifies the comparison convention. Section 3 gives the model for converting between theories. The grid in §5 gives both flavor choices at every temperature.

At fixed $m_s$ let $h=m_s/m_\ell^{\rm sim}$. A constant response over the mass interval, $\mathcal C_{\rm top}=\partial\ln\chi/\partial\ln m_\ell$, gives the multiplicative conversion

$$
Y(h)\longmapsto Y(h)\left(\frac{h}{27.42}\right)^{\mathcal C_{\rm top}(T)/4}.
$$

[The HISQ study by Ding et al.](https://arxiv.org/pdf/2611.09150#page=7) uses $h=10$. Its continuum result near 211 MeV has $\mathcal C_{\rm top}=1.81(10)$, with the physical value inferred by rescaling. We interpolate the response linearly in $T$ through the rounded scan and continuum anchor in `module_A_scheme.ctop_table`. We take $\mathcal C_{\rm top}=2$ at and above 300 MeV, consistent with the light-mass dependence used in [BMWc, Sec. S10.2](https://arxiv.org/pdf/1606.07494#page=46). The upper-temperature factors are 0.8540 for Petreczky ($h=20$), 1.0132 for Athenodorou and Bonanno ($28.15$), and 1.0038 for BMWc ($27.63$). Errors of each input are multiplied by its conversion factor. The response assumption and the central value of $H_{\rm phys}$ are held fixed in the fits.

**Isospin.** For $z=m_u/m_d=0.48(3)$ [Grilli di Cortona et al.](https://arxiv.org/abs/1511.02867), keep the sum of light masses fixed. The leading two-flavor chiral result and leading dilute instanton gas approximation (DIGA) give

$$
f_2=\frac{\chi_{\rm IB}}{\chi_{\rm iso}}=\frac{4z}{(1+z)^2}
    =0.8766\pm0.0192,\qquad f_2^{1/4}=0.9676\pm0.0053 .
$$

At leading order in three-flavor chiral perturbation theory $\chi\propto(\sum_{u,d,s} m_f^{-1})^{-1}$, hence

$$
f_3=\frac{2z(2+H_{\rm phys})}{(1+z)^2+2zH_{\rm phys}}
    =0.8785\pm0.0190,\qquad f_3^{1/4}=0.9681\pm0.0052 .
$$

These estimates correspond to roughly 12% in $\chi$ and 3% in $Y$. The uncertainties shown propagate $z$ only. For the optional broken-isospin column we use $f_3$ through 210 MeV and $f_2$ above, a prescription for illustrating the conversion. The symmetric fit has no $z$ error.

[BMWc, Eq. (S30) and Table S7 in arXiv v2](https://arxiv.org/pdf/1606.07494#page=47) includes a factor of about 0.88 in $\chi$. We remove it with $0.88^{-1/4}$ before mass rescaling. We retain the original filename `bmwc2016_table_s9.json`. Its negative entries are used as $\log_{10}(\chi/{\rm fm}^{-4})$ despite the minus in the table heading. For example, $197.3269804\times10^{-1.66/4}=75.89$ MeV at 100 MeV and the entries become more negative above 120 MeV. A log error $\sigma_{10}$ gives $\sigma_Y/Y=\ln(10)\,\sigma_{10}/4$. The authors' bottom-quark threshold variations begin **above** 1, 1.5 or 2 GeV and give no central shift in our range.

## 2. Semiclassical ingredients and numerical checks

### 2.1 Massive determinant

For the zero-temperature one-loop determinant we use the 36 extracted points in `dhlm2005_fig1.json` from [Dunne, Hur, Lee and Min (DHLM)](https://arxiv.org/abs/hep-th/0410190). We interpolate the scalar action $\widetilde\Gamma^S_{\rm ren}(x)$ in $x=m\rho$ by a cubic spline, setting the first point to the analytic massless value $\alpha(1/2)=0.1458733129$. Above $x=3$ the code uses the large-mass series

$$
-\frac{\ln x}{6}-\frac{1}{75 x^2}-\frac{17}{735 x^4}
+\frac{232}{2835 x^6}-\frac{7916}{148225 x^8}.
$$

At the join the extracted value is $-0.185462$ and the series gives $-0.184765$. The small mismatch is retained. As a numerical check, `dhlm_ode_pair` integrates the paired log-radial equations in $t=\ln r$ with $u_i=rS_i'$, $z=mr$, $\nu_i=k+1,k+2$ and $c_i=\pm(2k+3)$,

$$
\frac{du_i}{dt}=-u_i^2-2z\frac{I'_{\nu_i}(z)}{I_{\nu_i}(z)}u_i
+\frac{r^2}{r^2+1}\left(c_i-\frac{3}{r^2+1}\right).
$$

The computation uses DOP853 and a leading asymptotic tail $-1/(mR_{\max}^3)$ for the summed logarithms. For a partial-wave cutoff $L$ the last column before the figure value cancels a leading $1/L$ error using $(40S_{40}-25S_{25})/15$.

| $m\rho$ | $L=15$ | $L=25$ | $L=40$ | Extrapolated | DHLM Fig. 1 | Difference |
|---:|---:|---:|---:|---:|---:|---:|
| 0.1 | 0.147120 | 0.142772 | 0.140277 | 0.136118 | 0.135947 | $+1.71\times10^{-4}$ |
| 0.2 | 0.130959 | 0.126228 | 0.123513 | 0.118987 | 0.118677 | $+3.10\times10^{-4}$ |

For the analytic $m=0$ partial waves the residual falls from $2.76\times10^{-3}$ at $L=60$ to $1.67\times10^{-4}$ at $L=1000$. These checks test the implementation at selected masses. They do not establish the thermal matching prescription.

### 2.2 DIGA normalization and numerical checks

The previous criticism of the power in [Petreczky, Schadler and Sharma, Eq. (9)](https://arxiv.org/pdf/1606.03145#page=13) was incorrect. For $SU(3)$ and $\alpha_s=g^2/(4\pi)$, write $C$ for the constant in [Boccaletti and Nógrádi (BN), Eqs. (2.5) and (3.3)](https://arxiv.org/pdf/2001.03383#page=4). Their convention has $C=\exp(c_0+3c_1+N_f c_2)/2$. At the same scheme and with the same flavor factor,

$$
d=2^6 C,\qquad
d\left(\frac{2\pi}{\alpha_s}\right)^6 =
C\left(\frac{4\pi}{\alpha_s}\right)^6 =
C\left(\frac{16\pi^2}{g^2}\right)^6 .
$$

For $N_f=0$, [Borsanyi et al., Eqs. (16)–(17)](https://arxiv.org/pdf/1508.06917#page=5) print $d_{\overline{\rm MS}}=e^{5/6-4.534122}/\pi^2$. The BN expression gives $C=3.91099956\times10^{-5}$ and $64 C=0.00250303972$. Inserting the printed exponent gives $d/(64C)=1.00000096$. Indeed, $c_0=5/6+\ln2-2\ln\pi$ and $3c_1+6\ln2=-4.5341229605\ldots$, which accounts for the finite-decimal difference. `check_diga_conventions` verifies the product identity using the analytic exponent, also multiplying both sides by the same flavor factor at $N_f=3,4$.

The choice of $2\pi$ or $4\pi$ with its respective constant **leaves $\chi_{\rm DIGA}$ and $K$ unchanged**. A separate issue is the flavor coefficient $c_2^{\overline{\rm MS}}=0.26144360$ versus $c_2^{\rm PV}=2\alpha(1/2)=0.29174663$, a difference of $1/33$ [BN, §3](https://arxiv.org/pdf/2001.03383#page=6). Section 5.3 consistently uses $C$ and the $\overline{\rm MS}$ coefficient.

For the BN $3+1$ test with three strange-mass quarks and a charm quark, $T=2$ GeV, $\Lambda^{(4)}=292$ MeV and $\mu=\pi T$, we find $\ln(\chi/{\rm MeV}^4)=1.029$ at one loop and $1.011$ with the two-loop renormalization-group factor and four-loop coupling running. The [BN benchmark](https://arxiv.org/pdf/2001.03383#page=10) is $1.15(3)(46)$ with a different running prescription.

For the matching model below, at 500 MeV with fixed charm masses $(1.27,2,5,20,100)$ GeV, $R_c=(0.76041,0.89670,0.99636,0.99985,0.99999)$. This tests heavy-quark decoupling of the central prescription. The midpoint rule on $0\le\lambda\le8$ gives the following convergence with running charm mass. We use 800 points.

| Grid size | $R_c(500\,{\rm MeV})$ | $R_c(1000\,{\rm MeV})$ |
|---:|---:|---:|
| 100 | 0.73701639 | 0.53386724 |
| 200 | 0.73701648 | 0.53386724 |
| 400 | 0.73701649 | 0.53386724 |
| 800 | 0.73701649 | 0.53386724 |
| 1600 | 0.73701649 | 0.53386724 |

## 3. Model for charm matching

Use $R_c(T)=\chi_{2+1+1}/\chi_{2+1}$ at matched low-energy parameters. Moving a $2+1$ input into $2+1+1$ multiplies $Y$ and its input error by $R_c^{1/4}$. The reverse conversion divides by that factor. BMWc already includes charm, so we do **not** multiply its high-temperature values by $R_c^{1/4}$.

The following is a one-loop-inspired estimate. It combines the massive **zero-temperature** determinant, a mass-dependent screening term and an ansatz for the remaining thermal determinant. Write $\lambda=\pi\rho T$, $\mu=\max(1\,{\rm GeV},\pi T)$, $w=\bar m_c(\mu)/T$ and $x=w\lambda/\pi$. With three light flavors, the density times the light-mass factors gives a power $\lambda^{9+3-5}=\lambda^7$. Matching at the heavy mass absorbs the leading change of the running in the instanton action. The remaining heavy factor is modeled by

$$
F_c(x)=x^{1/3} e^{2\widetilde\Gamma^S_{\rm ren}(x)}
\longrightarrow 1-\frac{2}{75x^2}+\cdots\quad(x\to\infty).
$$

In terms of $B(\lambda)=12A_{\rm BN}(\lambda)$ from [BN, §4](https://arxiv.org/pdf/2001.03383#page=9) and the massive Debye fraction

$$
f_F(w)=\frac{6}{\pi^2}\int_0^\infty
  \frac{2u^2+w^2}{\sqrt{u^2+w^2}\,[e^{\sqrt{u^2+w^2}}+1]}\,du ,
$$

we use

$$
R_c(T)=\frac{\displaystyle\int d\lambda\ \lambda^7 e^{-3\lambda^2-B(\lambda)}
  F_c(x)\exp[-\lambda^2 f_F(w)/3+B(\lambda)f_{\rm det}(w)/6]}
 {\displaystyle\int d\lambda\ \lambda^7 e^{-3\lambda^2-B(\lambda)}} .
$$

Both integrals are over positive $\lambda$, truncated as in §2.2. Setting $f_{\rm det}=f_F$ in the central model interpolates the thermal screening correction. The full finite-mass thermal determinant and higher-loop matching remain sources of uncertainty.

The running inputs are $\alpha_s^{(5)}(M_Z)=0.1180(9)$ with $M_Z=91.1876$ GeV, $\bar m_b(\bar m_b)=4.18$ GeV and $\bar m_c(\bar m_c)=1.27(2)$ GeV. The code runs the coupling at four loops and masses at three, using $\alpha_{\rm low}=\alpha_{\rm high}[1+(11/72)(\alpha_{\rm high}/\pi)^2]$ at the mass thresholds. Varying the initial coupling gives $\Lambda_{\overline{\rm MS}}^{(5,4,3)}=(208.6\pm10.5,290.4\pm13.1,333.0\pm13.3)$ MeV. This running prescription supplements the one-loop model.

**Matching sensitivity.** Vary one ingredient at a time, taking $f_{\rm det}=0,1$, $\mu=\pi T/2,2\pi T$ with the same 1 GeV floor, the charm input mass by 0.02 GeV in either direction, and a normalization variation $e^{-1/33}$ motivated by the flavor coefficient in §2.2. The last variation is a sensitivity test of finite-mass normalization. Only the central form is used for the decoupling test. The minimum and maximum including the central value define an envelope, not a statistical interval. The fixed-mass column is a separate check outside the envelope prescription.

| $T$ [MeV] | $R_c$ | Envelope | $R_c^{1/4}$ | $\bar m_c(\mu)$ [MeV] | $f_F$ | $R_c$ at fixed 1.27 GeV |
|---:|---:|:---:|---:|---:|---:|---:|
| 250 | 0.9647 | [0.9094, 0.9676] | 0.9911 | 1413.8 | 0.049 | 0.9486 |
| 300 | 0.9346 | [0.8762, 0.9404] | 0.9832 | 1413.8 | 0.100 | 0.9109 |
| 350 | 0.8871 | [0.8174, 0.8992] | 0.9705 | 1350.2 | 0.185 | 0.8700 |
| 400 | 0.8314 | [0.7651, 0.8624] | 0.9549 | 1275.3 | 0.291 | 0.8301 |
| 420 | 0.8103 | [0.7464, 0.8480] | 0.9488 | 1251.3 | 0.332 | 0.8150 |
| 430 | 0.8002 | [0.7376, 0.8408] | 0.9458 | 1240.3 | 0.352 | 0.8076 |
| 500 | 0.7370 | [0.6844, 0.7939] | 0.9266 | 1176.5 | 0.481 | 0.7604 |
| 570 | 0.6872 | [0.6433, 0.7531] | 0.9105 | 1129.2 | 0.584 | 0.7207 |
| 600 | 0.6693 | [0.6285, 0.7374] | 0.9045 | 1112.4 | 0.621 | 0.7058 |
| 720 | 0.6129 | [0.5814, 0.6690] | 0.8848 | 1058.7 | 0.734 | 0.6564 |
| 750 | 0.6017 | [0.5719, 0.6539] | 0.8807 | 1047.8 | 0.755 | 0.6462 |
| 860 | 0.5672 | [0.5422, 0.6086] | 0.8678 | 1013.9 | 0.816 | 0.6139 |
| 1000 | 0.5339 | [0.5127, 0.5669] | 0.8548 | 980.4 | 0.868 | 0.5819 |

The code interpolates $R_c$ and its half-width $\Delta R_c=(R_{\max}-R_{\min})/2$ as cubic splines in $\ln T$. For example, $R_c(365)=0.87052$. The common charm allowance for the fit is linearized as $\Delta R_c/(4R_c)$. The separate field `Rc14_err` reports half the span **after** taking fourth roots. Below 250 MeV we use a linear ramp from $R_c=1$ at 200 MeV to $R_c(250)$, holding it at unity below 200 MeV. This low-temperature convention is used for converting the BMWc input and for displaying alternative flavors. The pointwise budget below and at 250 MeV does not quantify the ramp uncertainty. Even at 250–350 MeV, $\mu$ is only about 1–1.1 GeV, so the matching is particularly uncertain.

[Petreczky et al., §5](https://arxiv.org/pdf/1606.03145#page=14) discuss treating charm as light at 1 GeV. In the separate light-flavor DIGA calculation with $h=20$ and our matched $\Lambda$ values, $\chi_4/\chi_3=0.5357$. In a comparison using the older screening parametrization, the PV value of $c_2$ and a common $\Lambda=332$ MeV for both theories, the ratio is 1.4327, or 1.0941 for the fourth root. These are different prescriptions and observables. Neither comparison identifies the authors' numerical choices nor establishes the physical threshold correction.

## 4. Comparisons by formulation

### 4.1 Staggered results

**BMWc.** [Borsanyi et al., supplementary §§S6–S10](https://arxiv.org/pdf/1606.07494#page=26) combine low-temperature physical-mass simulations and eigenvalue reweighting with high-temperature integration of sector weights in $3+1$ flavors. Here $3+1$ means three strange-mass quarks and charm. They use overlap information to relate this to the physical light masses. The values share a normalization and integrated temperature dependence. The overlap calculation used in this procedure is part of BMWc's determination.

**Petreczky et al.** The two HISQ estimators and their joint continuum fit come from [arXiv:1606.03145, §4](https://arxiv.org/pdf/1606.03145#page=12). For this comparison use the geometric mean of gauge and fermionic fourth roots at 200 MeV with the larger fractional error, and `cont_all` at 300–500 MeV. The table compares their input values to BMWc including isospin breaking (`Before`), isolates the effect of removing BMWc's 0.88 isospin factor and applying the $\mathcal C_{\rm top}(T)$ quark-mass conversion to $m_s/m_\ell=27.42$ without charm matching (`IB+mass, no R_c`), and finally adds the modeled $2+1\to2+1+1$ charm factor $R_c^{1/4}$ (`After`). Values are $Y$ in MeV. Each pull is the signed difference (HISQ minus BMWc) divided by the quadrature sum of the two corresponding input errors. The before column deliberately compares different schemes.

| $T$ [MeV] | HISQ raw | BMWc raw | Before | IB+mass, no $R_c$ | HISQ aligned | BMWc aligned | After |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 200 | 48.82 | 41.23 | +1.75σ | −0.03σ | 42.58 | 42.71 | −0.03σ |
| 300 | 25.54 | 17.29 | +2.95σ | +1.61σ | 21.45 | 17.92 | +1.48σ |
| 350 | 18.13 | 12.89 | +2.04σ | +0.96σ | 15.03 | 13.36 | +0.78σ |
| 420 | 12.20 | 9.12 | +1.37σ | +0.50σ | 9.88 | 9.46 | +0.23σ |
| 500 | 8.43 | 6.61 | +0.97σ | +0.21σ | 6.67 | 6.85 | −0.12σ |

This reduces the discrepancy in this particular comparison. For reference against the simpler pion-mass rescaling used in [Athenodorou et al., Secs. 3.2–3.3 and Fig. 11](https://arxiv.org/pdf/2208.08921#page=20), scaling Petreczky et al.'s gluonic curve (`cont_gauge.dat`) by a constant $135/160$ against isospin-removed BMWc gives pulls of −0.90σ at 200 MeV (where `cont_gauge.dat` sits lower with a smaller uncertainty than the gauge–fermion geometric mean and constant DIGA scaling overshoots downward because $\mathcal C_{\rm top}(200)\approx1.73<2$) and $+1.30\sigma$, $+1.12\sigma$, $+0.92\sigma$ and $+0.75\sigma$ at 300, 350, 420 and 500 MeV. Switching to `cont_all` at 300–500 MeV (and the geometric mean with $\mathcal C_{\rm top}(200)$ at 200 MeV) at $m_s/m_\ell=27.42$ without charm matching gives the `IB+mass, no R_c` column (`−0.03σ` at 200 MeV, `+1.61σ` at 300 MeV and $[+0.21,+0.96]\sigma$ at 350–500 MeV); adding $R_c^{1/4}$ then lowers the 350–500 MeV pulls further to $[-0.12,+0.78]\sigma$ (and 300 MeV to $+1.48\sigma$). Across the full charm-matching envelope $[R_{c,\min},R_{c,\max}]$ of §3, the 300–500 MeV pulls span $[+1.36,+1.50]\sigma$, $[+0.65,+0.80]\sigma$, $[+0.13,+0.29]\sigma$ and $[-0.21,-0.04]\sigma$. At 210.8 MeV the [Ding et al.](https://arxiv.org/pdf/2611.09150#page=7) continuum estimate after the assumed mass rescaling gives $37.75\pm1.06$ MeV. The $2+1$-equivalent BMWc value at 210.8 MeV is $38.40\pm1.38$ MeV, giving a pull of $-0.37\sigma$. The grid in §5 uses the nearby 211 MeV node, where BMWc gives $38.32\pm1.37$ MeV. The scan at other temperatures is at heavier light mass.

**Spectral projectors (SP).** [Athenodorou et al., Secs. 3.2–3.3 and Fig. 11](https://arxiv.org/pdf/2208.08921#page=20) already compared their $N_f=2+1$ spectral-projector determinations ([Table 3](https://arxiv.org/pdf/2208.08921#page=21), retained in `athenodorou2022_table2.json`) with BMWc after removing BMWc's 0.88 isospin-breaking factor (interpolating BMWc via $\chi^{1/4}\sim T^{-2}$, quoting e.g. $9.0(4)$ MeV and $\sim1.2\sigma$ at 430 MeV), and with Petreczky et al.'s gluonic data after rescaling them from $m_\pi\approx160$ MeV to 135 MeV via the DIGA scaling $\chi^{1/4}\sim m_\pi$. They already reported a $\sim2.5$–$3\sigma$ tension with BMWc (and a $\sim2$–$2.5\sigma$ tension with rescaled Petreczky et al.) at 300 and 365 MeV.

Our alignment and pulls add four concrete checks to that comparison: (i) modeled $N_f=2+1\to2+1+1$ charm-threshold matching $R_c(T)^{1/4}$ above 250 MeV (not applied in the earlier $2+1$ vs $2+1+1$ comparison), (ii) alignment of the differing physical lines of constant physics ($m_s/m_\ell=28.15$ for SP and $27.63$ for BMWc) to the common $m_s/m_\ell=27.42$ using $\mathcal C_{\rm top}(T)$ below 300 MeV, (iii) explicit signed pulls at all five SP temperatures (230–570 MeV) against a cubic log-log BMWc spline and at 230–430 MeV against aligned Petreczky et al. (geometric mean at 230 MeV, `cont_all` at 300–430 MeV), and (iv) side-by-side comparison with the 2022–2026 PTBC, Wilson twisted-mass, domain-wall and overlap datasets together with propagation of the 230–430 MeV aligned SP inputs into the §5 pointwise reference (with 300–430 MeV entering the correlated 300–600 MeV fit alongside BMWc, Petreczky et al. and 570 MeV PTBC, and 570 MeV SP kept comparison-only). For $T\ge300$ MeV the aligned SP value and input error are both multiplied by $\sqrt{28.15/27.42}\,R_c^{1/4}$ (at 230 MeV SP receives only the $\mathcal C_{\rm top}(230)$ mass shift while BMWc is converted to $2+1$ via $R_c^{-1/4}$). Compare directly with aligned BMWc using $z_{\rm SP}=(Y_{\rm SP}-Y_{\rm B})/\sqrt{e_{\rm SP}^2+e_{\rm B}^2}$; the column $z_{\rm SP}^{\text{IB-only}}$ evaluates Athenodorou et al.'s isospin-removal-only comparison on our BMWc spline (without $m_s/m_\ell$ or $R_c$ conversion), and $z_{\text{SP-Pet}}$ compares aligned SP with aligned Petreczky et al.

| $T$ [MeV] | SP raw [MeV] | SP aligned [MeV] | BMWc aligned [MeV] | $z_{\rm SP}^{\text{IB-only}}$ | $z_{\rm SP}$ | $z_{\text{SP-Pet}}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 230 | 49 ± 11 | 49.60 ± 11.14 | 32.04 ± 1.13 | +1.56 | +1.57 | +1.41 |
| 300 | 41 ± 8 | 40.85 ± 7.97 | 17.92 ± 0.62 | +2.88 | **+2.87** | +2.34 |
| 365 | 26.5 ± 5.5 | 25.94 ± 5.38 | 12.34 ± 0.44 | +2.58 | **+2.52** | +2.14 |
| 430 | 15 ± 5 | 14.37 ± 4.79 | 9.05 ± 0.37 | +1.19 | +1.11 | +0.98 |
| 570 | 8 ± 6 | 7.38 ± 5.54 | 5.37 ± 0.27 | +0.44 | +0.36 | — |

Quantitatively, adding charm matching and $m_s/m_\ell=27.42$ alignment changes the SP–BMWc pulls only slightly—from $+2.88\sigma$ and $+2.58\sigma$ (isospin removal alone) to $+2.87\sigma$ and $+2.52\sigma$ at 300 and 365 MeV (at 300 MeV the $+0.94\%$ relative $m_s/m_\ell$ shift and $-1.68\%$ charm shift mostly cancel), and from $+1.19\sigma$ to $+1.11\sigma$ at 430 MeV. Sweeping $R_c(T)$ across its entire §3 model envelope $[R_{c,\min},R_{c,\max}]$ moves the SP–BMWc pulls only over $[+2.83,+2.87]\sigma$ at 300 MeV and $[+2.47,+2.53]\sigma$ at 365 MeV, and adding the modeled charm-envelope error on SP together with an independent 3% scale allowance on each study leaves $+2.83\sigma$ and $+2.48\sigma$. Thus the $N_f=2+1$ vs $2+1+1$ charm threshold (within our semiclassical model) and $m_s/m_\ell$ convention differences do **not** explain the 2.5–3σ SP–BMWc excess already reported by Athenodorou et al. Against aligned Petreczky et al., the SP pulls are $+2.34\sigma$ at 300 MeV and $+2.14\sigma$ at 365 MeV (compared with $+2.36\sigma$ and $+1.99\sigma$ using `cont_gauge.dat` rescaled by $135/160$), quantitatively confirming their 2–2.5σ SP–HISQ tension in the common scheme. The aligned SP central values at 300 and 365 MeV remain more than double the corresponding BMWc values; in the §5 weighted average they drive the Birge scatter factors $S=2.27$ (300 MeV) and $S=1.83$ (365 MeV), while their small weight in the mean does not resolve the discrepancy. All tabulated pulls here are pointwise diagnostics before any added scale, charm or scatter allowance. They share inputs across temperatures and should not be combined as independent significances.

**Sampling and cutoff checks.** Petreczky et al. obtained a shallow $b=0.674(42)$ using a restricted lattice-spacing analysis similar to [Bonati et al.](https://arxiv.org/abs/1512.06746), illustrating sensitivity to the cutoff fit. The [2018 multicanonical analysis](https://arxiv.org/abs/1807.07954) had large errors at 430 and 570 MeV. At 570 MeV we use the gluonic estimate with parallel tempering on boundary conditions (PTBC) from [Bonanno et al., Eq. (3.3)](https://arxiv.org/pdf/2404.14151#page=18), $6.2\pm1.2$ MeV in $2+1$, hence $5.72\pm1.11$ MeV in $2+1+1$ (+0.31σ relative to BMWc). The authors flag extrapolated scale setting at the finest spacing. To avoid possible double counting we use only PTBC in the mean alongside BMWc there. The 570 MeV SP row is a comparison only.

### 4.2 Wilson twisted mass

[Kotov, Lombardo and Trunin, Fig. 9](https://arxiv.org/pdf/2502.15407#page=16) plot eight BMWc points that match the input table **including** the 0.88 factor. The maximum absolute fractional difference in the digitized fourth roots is $2.59\times10^{-5}$. Removing that factor alone increases the BMWc values by 3.25%. This convention accounts for little of the high-temperature disagreement.

The following refits use three digitized finite-spacing estimates per temperature. We compare an intercept from $Y=c_0+c_2a^2$ with $\exp(d_0)$ from $\ln Y=d_0+d_2a^2$, using the input errors or their linearized log equivalents. The linear intercepts reproduce the displayed fermionic continuum estimates to the precision shown. All fourth roots are in MeV. Each fit has one nominal degree of freedom.

| $T$ [MeV] | Linear in $a^2$ | $\chi^2$ | Log-linear | $\chi^2$ | BMWc symmetric | Linear vs BMWc |
|---:|---:|---:|---:|---:|---:|---:|
| 200 | 40.79 ± 2.83 | 0.25 | 40.90 ± 2.99 | 0.24 | 42.71 ± 1.48 | −0.6σ |
| 300 | 14.65 ± 1.32 | 2.65 | 18.71 ± 2.76 | 1.31 | 17.92 ± 0.62 | −2.2σ |
| 400 | 5.45 ± 0.48 | 0.91 | 5.88 ± 0.71 | 1.24 | 10.37 ± 0.40 | −7.9σ |
| 500 | 2.72 ± 0.32 | 9.22 | 2.89 ± 0.35 | 10.24 | 6.85 ± 0.32 | −9.2σ |
| 600 | 2.18 ± 0.09 | 0.55 | 2.19 ± 0.10 | 0.53 | 4.88 ± 0.25 | −10.0σ |

The fit form matters at 300 MeV and neither form removes the difference at 400–600 MeV. The last column ignores cutoff-model and sampling uncertainties. It is not a significance for a difference between continuum theories.

**Sampling scale.** With a spatial side of 5.46 fm, the BMWc prediction for $1000\,\chi L^3/T$ in consistent units is 7.28, 2.07, 0.312, 0.028 and 0.004 at 300, 347, 433, 577 and 722 MeV. For integer $Q$, $\Pr(|Q|\ge1)\le\langle Q^2\rangle$ with near equality if higher sectors are rare. These values bound the expected nonzero-sector count from above under the reference distribution. Actual sector visits and autocorrelations of the D96 simulations cannot be inferred from them.

**Cutoff diagnostic.** For paired gluonic and fermionic estimates $Y_g,Y_f$ consider a toy description of would-be zero modes displaced by $\lambda_W$. If the light determinant enhances $\chi_g$ by $R_\ell=1+(\lambda_W/m_\ell)^2$ and suppresses $\chi_f$ by its reciprocal, with other factors common, then $\lambda_W=m_\ell\sqrt{(Y_g/Y_f)^2-1}$ and $G=\sqrt{Y_gY_f}$ cancels these two factors. The code uses $m_\ell(2\,{\rm GeV})=3.427$ MeV [Kotov et al., Eq. (3.14)](https://arxiv.org/pdf/2502.15407#page=9). Across 20 matched pairs $G/Y_{\rm B}$ ranges from 1.23 to 1.70, while $Y_g/Y_f$ reaches 16.65. At 300 MeV, with interpolated gluonic values, the implied $\lambda_W/a^2$ is 6606, 7524 and 6958 MeV/fm² on D96, C80 and B64. These numbers illustrate the sensitivity to a light-mode shift. They do not measure the mode or establish a continuum scaling law.

The optional stress test in the code divides $G$ by $\sqrt{R_s}$ with $R_s=1+(\lambda_W/93.6\,{\rm MeV})^2$. This is a heuristic variation. A single common factor $R_s$ in **susceptibility** would instead enter $G$ as $R_s^{1/4}$. The heavy doublet and chiral properties of the measured modes are not determined here. Neither diagnostic nor the quoted Wilson extrapolation enters the reference.

### 4.3 Domain wall and overlap

- **TWQCD.** The 15 finite-spacing optimal domain-wall results in [Chen, Chiu and Hsieh, Table III](https://arxiv.org/pdf/2204.01556#page=16) use flow time $0.8192$ fm². At 310–516 MeV the raw ratios $Y_{\rm TW}/Y_{\rm B}$ are 4.20–6.17 (312–1448 in $\chi$). To indicate how strongly a near-zero-mode defect could affect the weight, insert the tabulated bare masses and $m_0=1.3$ into [their Eq. (38)](https://arxiv.org/pdf/2204.01556#page=27) with one mode,
  $$
  W^{(2)}(\epsilon)=\prod_{f=u,d,s,c}\frac{m_f}{m_f+\epsilon(m_0-m_f/2)} .
  $$
  Imposing $1/W^{(2)}=(Y_{\rm TW}/Y_{\rm B})^4$ gives $\epsilon_{\rm eff}=0.0131$–$0.0362$ in that range. This inversion assumes the entire excess has one cause. $\epsilon_{\rm eff}$ is a hypothetical eigenvalue displacement, distinct from the kernel cutoff $\lambda_{\min}=0.05$. The test neither establishes that mechanism nor corrects the data. The spacings span only 0.0636–0.0748 fm, with $N_t=6$ at the three highest temperatures. We exclude these inputs.
- **Near the crossover.** [Gavai et al.](https://arxiv.org/abs/2411.10217) use Möbius domain-wall fermions with overlap charge at $N_\tau=8$. The five mass-adjusted pulls against BMWc at 159–186 MeV span −0.95σ to +1.43σ. The [Fodor et al.](https://arxiv.org/abs/2503.22243) dynamical overlap slab results extrapolated in volume at $N_t=8$ give −1.61σ to −0.02σ at 134.6–164.4 MeV. Only the points near the low-temperature nodes in §5 enter the curve. These checks have no direct leverage on the 300–600 MeV fit.
- **JLQCD.** At 250 MeV the preliminary $2+1$ result on $64^3\times16$ gives $26.26\pm1.29$ MeV, near the $2+1$-equivalent BMWc value $26.78\pm0.92$ MeV ($26.54\pm0.91$ MeV before the flavor conversion). For the three large-volume points with $N_t=10,12,16$, a fit linear in $a^2$ to $Y$ gives $14.80\pm1.93$ MeV. The two finest points give $11.71\pm3.14$ MeV, and a linear-$a$ fit to all three gives an unphysical $-6.55\pm3.54$ MeV. These are exploratory extrapolations at fixed $t/a^2=5$ and $L_s=12$. [Kanamori et al., Fig. 3](https://arxiv.org/pdf/2603.23022#page=6) report only 1/5649 and 0/5109 configurations with nonzero rounded charge at 400 and 500 MeV. We exclude these data pending better sampling and continuum control.

## 5. Pointwise reference in the common scheme

At each $T_i$ the aligned fourth roots $Y_{ij}$ and input errors $e_{ij}$ define

$$
w_{ij}=\frac{e_{ij}^{-2}}{\sum_k e_{ik}^{-2}},\quad
y_i=\sum_j w_{ij}Y_{ij},\quad
u_i=\left(\sum_j e_{ij}^{-2}\right)^{-1/2},\quad
S_i=\max\left(1,\sqrt{\frac{\sum_j (Y_{ij}-y_i)^2/e_{ij}^2}{n_i-1}}\right)
$$

with $S_i=1$ for $n_i=1$. We assume different studies' input errors are independent within a node. $u_i$ may include published systematics. We use the Birge factor $S_i$ to allow extra scatter. Common uncertainties are added **after** weighting. These are weights for forming each point, distinct from the coefficients of the subsequent temperature fit.

BMWc is sampled with a cubic spline of $\ln Y$ against $\ln T$, and a second spline of the fractional error against $\ln T$. The Petreczky data are matched at 170, 200, 230 and 250 MeV using the geometric mean and at 290, 300, 350, 365, 420, 430 and 500 MeV using `cont_all`. We use the SP points at 230, 300, 365 and 430 MeV and PTBC at 570 MeV. Near the crossover we take the first available entry per other study within 5 MeV of the node (Fodor at 154.56, Gavai at 159 and 168, Ding at 210.8). No correction for these small temperature offsets is included.

**Reference grid.** All entries except the count $n$ and $S$ are in MeV. $Y$ is the reference in the target scheme of §1. The column $S u$ replaces $u$ in the error sum. The scale allowance is $y_i b_{\rm eff}\,0.015$ using $b_{\rm eff}=1,1.5,1.9,2$ at 155, 170–211, 230–290 and 300–1000 MeV, respectively. The charm allowance above 250 MeV is $y_i\Delta R_c/(4R_c)$. “Total” is the quadrature sum of $S u$, scale and charm at that temperature. The last three columns are alternative central values. IB uses the target flavor count and the broken light pair.

| $T$ | $n$ | $Y$ | $u$ | $S$ | $S u$ | Scale | Charm | Total | $2+1$ | $2+1+1$ | IB |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 155 | 3 | 66.08 | 2.22 | 1.14 | 2.53 | 0.99 | 0.00 | 2.72 | 66.08 | 66.08 | 63.98 |
| 170 | 3 | 60.21 | 1.18 | 1.46 | 1.72 | 1.35 | 0.00 | 2.19 | 60.21 | 60.21 | 58.30 |
| 200 | 2 | 42.69 | 1.36 | 1.00 | 1.36 | 0.96 | 0.00 | 1.67 | 42.69 | 42.69 | 41.33 |
| 211 | 2 | 37.96 | 0.84 | 1.00 | 0.84 | 0.85 | 0.00 | 1.20 | 37.96 | 37.89 | 36.73 |
| 230 | 3 | 32.32 | 1.06 | 1.13 | 1.20 | 0.92 | 0.00 | 1.51 | 32.32 | 32.14 | 31.27 |
| 250 | 2 | 26.82 | 0.90 | 1.00 | 0.90 | 0.76 | 0.00 | 1.18 | 26.82 | 26.58 | 25.96 |
| 290 | 2 | 19.49 | 0.64 | 1.64 | 1.05 | 0.56 | 0.16 | 1.20 | 19.78 | 19.49 | 18.86 |
| 300 | 3 | 18.28 | 0.59 | 2.27 | 1.35 | 0.55 | 0.16 | 1.46 | 18.60 | 18.28 | 17.69 |
| 350 | 2 | 13.43 | 0.45 | 1.00 | 0.45 | 0.40 | 0.15 | 0.62 | 13.84 | 13.43 | 13.00 |
| 365 | 3 | 12.48 | 0.43 | 1.83 | 0.78 | 0.37 | 0.16 | 0.88 | 12.92 | 12.48 | 12.08 |
| 420 | 2 | 9.47 | 0.37 | 1.00 | 0.37 | 0.28 | 0.15 | 0.49 | 9.99 | 9.47 | 9.17 |
| 430 | 3 | 9.09 | 0.36 | 1.00 | 0.36 | 0.27 | 0.15 | 0.48 | 9.62 | 9.09 | 8.80 |
| 500 | 2 | 6.84 | 0.31 | 1.00 | 0.31 | 0.21 | 0.13 | 0.39 | 7.38 | 6.84 | 6.62 |
| 570 | 2 | 5.39 | 0.26 | 1.00 | 0.26 | 0.16 | 0.11 | 0.32 | 5.92 | 5.39 | 5.21 |
| 600 | 1 | 4.88 | 0.25 | 1.00 | 0.25 | 0.15 | 0.10 | 0.31 | 5.39 | 4.88 | 4.72 |
| 720 | 1 | 3.47 | 0.22 | 1.00 | 0.22 | 0.10 | 0.06 | 0.25 | 3.93 | 3.47 | 3.36 |
| 860 | 1 | 2.47 | 0.19 | 1.00 | 0.19 | 0.07 | 0.04 | 0.20 | 2.85 | 2.47 | 2.39 |
| 1000 | 1 | 1.85 | 0.16 | 1.00 | 0.16 | 0.06 | 0.02 | 0.17 | 2.17 | 1.85 | 1.79 |

### 5.1 How much comes from BMWc?

The BMWc weight is $w_{i{\rm B}}=(u_i/e_{i{\rm B}})^2$. The last two columns give the pointwise estimates with the scatter-adjusted input errors $S u$, recomputed after removal in the last column. Both exclude added scale and charm terms.

| $T$ [MeV] | BMWc input | BMWc weight | BMWc $Y$ [MeV] | Reference [MeV] | Omit BMWc [MeV] |
|---:|:---|---:|---:|---:|---:|
| 300 | spline | 92.74% | 17.92 | 18.28 ± 1.35 | 22.94 ± 5.16 |
| 350 | table | 95.38% | 13.36 | 13.43 ± 0.45 | 15.03 ± 2.10 |
| 365 | spline | 95.00% | 12.34 | 12.48 ± 0.78 | 15.18 ± 4.07 |
| 420 | table | 95.69% | 9.46 | 9.47 ± 0.37 | 9.88 ± 1.80 |
| 430 | spline | 95.12% | 9.05 | 9.09 ± 0.36 | 9.96 ± 1.65 |
| 500 | table | 95.59% | 6.85 | 6.84 ± 0.31 | 6.67 ± 1.47 |
| 570 | spline | 94.51% | 5.37 | 5.39 ± 0.26 | 5.72 ± 1.11 |
| 600 | table | 100.00% | 4.88 | 4.88 ± 0.25 | — |
| 720 | table | 100.00% | 3.47 | 3.47 ± 0.22 | — |
| 860 | table | 100.00% | 2.47 | 2.47 ± 0.19 | — |
| 1000 | table | 100.00% | 1.85 | 1.85 ± 0.16 | — |

Removing BMWc leaves much less information. At 300 MeV the central value moves from 18.28 to 22.94 MeV and the input error grows from 1.35 to 5.16 MeV. At 365 MeV the error grows from 0.78 to 4.07 MeV. From 600 MeV on, the selection contains only BMWc. The two estimates in each row share the non-BMWc data. Overlap of these error bars supplies no independent validation of the amplitude.

The sensitivity output also records additions of excluded inputs. For example, adding the quoted Wilson result at 500 MeV gives $4.84\pm1.46$ MeV with $S=6.58$, and adding the nearby finite-spacing TWQCD point at 430 MeV gives $12.63\pm6.65$ MeV with $S=19.14$. These choices illustrate dependence on the selection and are not assigned probabilities.

### 5.2 Correlated power-law fits

**Statistical model.** The eight temperatures are 300, 350, 365, 420, 430, 500, 570 and 600 MeV. Four use the same underlying BMWc spline at temperatures between table entries. Petreczky's `cont_all` also samples a single continuum fit. The input files specify marginal errors. We construct a covariance that propagates reuse of these curves, preserves the pointwise error budget and tests alternatives for unknown correlations.

Write $z_i=\ln(y_i/{\rm MeV})$, $X_i=(1,-\ln(T_i/400\,{\rm MeV}))$, and $\beta=(\ln(A/{\rm MeV}),b)^\top$. At fixed $w_{ij},S_i$ we propagate fluctuations to first order. In the log covariance $V$ the independent terms are

1. **BMWc interpolation.** Let $L_{ik}$ be the not-a-knot cubic spline in $\ln T$ evaluated at node $i$ on unit data at BMWc table entry $k$ and zero elsewhere. We use all 20 table entries, the same basis as for the central values. Set $\tau_k=(\ln10/4)\sigma_{10,k}$, $a_i=w_{i{\rm B}}Y_{i{\rm B}}/y_i$ and
   $$
   J_{ik}=a_iL_{ik}\tau_k,\qquad d_i=w_{i{\rm B}}e_{i{\rm B}}/y_i .
   $$
   We start with uncorrelated fluctuations of the **tabulated** log values, giving $JJ^\top$ for their contribution to the **sampled** log means. The pointwise comparison interpolates fractional errors directly, so $d_i=\sum_kJ_{ik}$. To retain those marginals we add a diagonal remainder $d_i^2-(JJ^\top)_{ii}$. It is nonnegative on this grid and zero at table entries. This is an assumption about residual interpolation uncertainty. A check below removes it. Denote the resulting BMWc block by $V_{\rm B}$.
2. **Other inputs and scatter.** Define $p_i=w_{i{\rm P}}e_{i{\rm P}}/y_i$ for Petreczky (zero when absent). A single shared fluctuation of that curve contributes $pp^\top$. We put the SP and PTBC input variances and the excess Birge variance on the diagonal,
   $$
   D_{ii}=\sum_{j\in\{\rm SP,PTBC\}}\left(w_{ij}e_{ij}/y_i\right)^2
         +(S_i^2-1)(u_i/y_i)^2 .
   $$
3. **Scale and charm.** Use two independent nuisance parameters, each fully correlated across $T$. Their log shifts are $s_i=0.015\times2=0.030$ and $c_i=\Delta R_c(T_i)/(4R_c(T_i))$. We retain the original whole-curve charm allowance as a common modeling sensitivity, including at BMWc-only nodes. This goes beyond the direct conversion error, since BMWc has charm already. A separate test uses $c_i(1-a_i)$, the response at fixed weights of only the converted inputs.

The full matrix and its diagonal satisfy
$$
V=V_{\rm B}+pp^\top+D+ss^\top+cc^\top,\qquad
V_{ii}=(S_i u_i/y_i)^2+s_i^2+c_i^2 .
$$

For example, $\mathrm{Corr}(420,430)=0.964$ and $\mathrm{Corr}(570,600)=0.910$. The eight-node matrix has minimum eigenvalue $7.75\times10^{-5}$. The full numerical matrix is in `results_summary.json` under `module_DE_reconcile.fit_covariance.log_covariance`. Its leading $8\times8$ block is used here. The same prescription extends to 720, 860 and 1000 MeV.

![BMWc contributes 92.74–100% of the pointwise weight in the main fit. The modeled correlation reaches 0.96 between 420 and 430 MeV and 0.91 between 570 and 600 MeV.](fit_diagnostics.png)

**Estimation.** `correlated_fit.py` solves generalized least squares (GLS) by Cholesky whitening and QR. With $U=(X^\top V^{-1}X)^{-1}$ and $H=UX^\top V^{-1}$ we use $\hat\beta=Hz$, $\operatorname{Cov}(\hat\beta)=U$ and $\sigma_A=A\sqrt{U_{11}}$. For fixed $b=2$ we fit a constant to $z_i+2\ln(T_i/400\,{\rm MeV})$ using the same $V$. All fits use unrounded inputs. We use absolute errors without rescaling by the small residual $\chi^2$/dof.

| Fit range [MeV] | $A$ [MeV] | $b$ | Corr$(A,b)$ | $\chi^2$/dof | $A$ [MeV] at $b=2$ | $\chi^2$/dof at $b=2$ |
|---|---:|---:|---:|---:|---:|---:|
| 300–600 | **10.45 ± 0.41** | **1.895 ± 0.095** | 0.065 | 0.195/6 | 10.48 ± 0.41 | 1.416/7 |
| 300–1000 | 10.46 ± 0.41 | 1.885 ± 0.056 | 0.223 | 0.235/9 | 10.65 ± 0.41 | 4.474/10 |

For 300–600 MeV the linearized covariance of $(A/{\rm MeV},b)$ is

$$
\begin{pmatrix}
0.169566 & 0.002566\\
0.002566 & 0.009092
\end{pmatrix}.
$$

Propagating each covariance component $V_j$ through **the same** $H$ gives the following standard deviations from $H V_j H^\top$ with the intercept converted to $A$. Variances add. The common 3% scale shift lies along the intercept, giving $0.03A$ in amplitude and zero slope contribution.

| Component | $\sigma_A$ [MeV] | $\sigma_b$ |
|---|---:|---:|
| BMWc tabulated errors via spline | 0.2001 | 0.0863 |
| BMWc interpolation remainder | 0.0141 | 0.0113 |
| Petreczky curve | 0.0739 | 0.0056 |
| SP and PTBC | 0.0043 | 0.0084 |
| Extra scatter | 0.0614 | 0.0335 |
| Shared scale | 0.3135 | 0 |
| Shared charm allowance | 0.1477 | 0.0173 |
| **Total** | **0.4118** | **0.0954** |

**Dependence on the working covariance.** The first check gives the result of replacing just the independent scale and charm variances by their outer products, with all $S_i u_i/y_i$ errors otherwise diagonal. The next uses only the four temperatures tabulated by BMWc within 300–600 MeV, retaining other aligned inputs there. To test intrinsic correlations of the BMWc table we give distinct entries an equal correlation $\rho$. This replaces $V_{\rm B}$ by $(1-\rho)V_{\rm B}+\rho\,dd^\top$, preserving its diagonal since $J\mathbf1=d$.

| 300–600 MeV sensitivity, unless specified | $A$ [MeV] | $b$ |
|---|---:|---:|
| Shared scale and charm only | 10.454 ± 0.391 | 1.888 ± 0.082 |
| Only 350, 420, 500, 600 MeV | 10.428 ± 0.418 | 1.882 ± 0.105 |
| BMWc table $\rho=0.5$ | 10.451 ± 0.472 | 1.890 ± 0.075 |
| BMWc table $\rho=0.9$ | 10.468 ± 0.509 | 1.884 ± 0.049 |
| Direct spline propagation without remainder | 10.497 ± 0.411 | 1.902 ± 0.094 |
| Petreczky input errors diagonal | 10.449 ± 0.407 | 1.894 ± 0.096 |
| Charm on converted inputs only | 10.449 ± 0.384 | 1.895 ± 0.094 |

Shared shifts can increase the amplitude uncertainty while canceling in temperature differences. The tested correlations are scenarios, not bounds. A common normalization inherited from BMWc's integration could be important even between distinct table entries. The small residuals describe a smooth, BMWc-dominated curve. Nominal degrees of freedom count fitted samples minus parameters. The residuals are not an agreement test between independent formulations.

**BMWc-only comparator.** Fitting only the aligned BMWc entries at 290, 350, 420, 500 and 600 MeV with diagonal errors $\tau_k$ gives $A=10.42(19)$ MeV and $b=1.89(7)$. The 290 MeV point lies outside the main fit window. The errors in this comparator are intentionally input-only. They cannot replace the correlated uncertainties above. Other single-study diagonal fits in `power_law_fits` are descriptive, in particular where a study supplies a fitted curve.

### 5.3 DIGA ratios using BMWc

Here $K_4=Y_{\rm B}^4/\chi_{\rm DIGA}^{(4)}$ uses BMWc at the indicated temperature, independently of the power-law fit. We use the BN $\overline{\rm MS}$ constant and screening, $m_s(2\,{\rm GeV})=93.6$ MeV [Petreczky et al.](https://arxiv.org/pdf/1606.03145#page=13), $m_\ell=m_s/27.42$ and the running inputs in §3. The four-flavor comparison treats charm as light in the instanton density. With $\beta_0=11-2N_f/3$ and $\beta_1=102-38N_f/3$ the two-loop improvement multiplies the one-loop size distribution by $(\rho\mu)^{(\beta_1-12\beta_0+8N_f)\alpha_s/(4\pi)}$. This is a perturbative reference, particularly uncertain for $m_c/T$ of order one. $K_3$ uses $(Y_{\rm B}^4/R_c)/\chi_{\rm DIGA}^{(3)}$.

| $T$ [MeV] | $Y_{\rm B}$ [MeV] | $Y_{\rm DIGA}^{(4)}$ [MeV] | $K_4$ ± lattice error | $K_4$ varying $\Lambda^{(4)}$ by 16 MeV | $K_3$ |
|---:|---:|---:|---:|---:|---:|
| 400 | 10.37 | 6.48 | 6.54 ± 1.00 | [4.50, 9.72] | 6.31 |
| 500 | 6.85 | 4.11 | 7.74 ± 1.43 | [5.34, 11.49] | 7.59 |
| 600 | 4.88 | 2.83 | 8.82 ± 1.83 | [6.09, 13.08] | 8.77 |
| 1000 | 1.85 | 1.00 | 11.84 ± 4.09 | [8.18, 17.55] | 11.88 |

The quoted lattice component is $4K_4e_{\rm B}/Y_{\rm B}$, with the separate $\Lambda^{(4)}$ range modeled on the BN input uncertainty. The same normalization is used throughout, as checked in §2.2.

## 6. What remains open

- **Continuum normalization.** The high-temperature amplitude largely inherits BMWc's scale, initial normalization, sector integration and mass conversion. The SP excess, low Wilson estimates and large finite-spacing TWQCD values remain to be explained. The low-temperature domain-wall and overlap points and preliminary JLQCD scan do not supply an independent chiral continuum determination over 300–1000 MeV.
- **Error control.** The input files give marginal errors, with no joint resampling data used here. The correlation tests, Birge factors and common 1.5% temperature allowance are analysis choices. Published systematics may overlap the allowances. Neither the mass-response ansatz near the crossover nor digitization, cutoff, volume and topology-sampling effects are fully propagated. Summing the listed terms does not establish coverage for those effects.
- **Threshold matching.** The thermal ansatz, perturbative running near 1 GeV and the treatment of scales near $m_c$ require checks with matched $2+1$ and $2+1+1$ lattice data. In particular the charm envelope measures sensitivity within the model. The data in this selection do not independently calibrate it.
- **Evidence needed.** Resolving the absolute differences calls for joint errors across temperatures and estimators, physical-mass continuum studies with controlled flow and chiral symmetry, and evidence for adequate sector sampling at the highest temperatures. This reanalysis uses no new ensembles.

## 7. Reproduction and data

Run from the folder containing this file. The calculation uses Python 3 with NumPy, SciPy and mpmath and reads the included JSON tables offline.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 analyze_chi.py
python3 verify_revision.py
```

`analyze_chi.py` evaluates the determinant check, running, matching, formulation diagnostics, pointwise means and DIGA ratios. It calls `correlated_fit.py` for the correlated fits. `verify_revision.py` also runs on the supplied outputs without repeating the differential equations. The optional `verify_tables.py` checks rounding and transcription in all 13 numerical tables. Run `python3 plot_revision.py` with Matplotlib to regenerate the figure in §5.2. See [README.md](README.md) for the output map and optional extraction. The keys `module_DE_reconcile` and `reconciled_curve` in `results_summary.json` retain the original names for existing readers. They identify the comparison and reference curve described in §5.

We use tabulated numbers, supplied ASCII curves and digitized plots. `data/` includes source metadata and the rescaling inputs. The BMWc, SP and TWQCD filenames retain the original numbering even where the arXiv tables have different numbers. The bottom of the 134.56 MeV error bar in the overlap raster is obscured by the legend. Its upper error of 7.72 MeV is used symmetrically in the diagnostic, outside the 155–1000 MeV grid. Vector plot coordinates are also subject to rounding and graphical conventions.

## 8. Sources

- BMWc, [Lattice QCD for Cosmology](https://arxiv.org/abs/1606.07494), supplementary §§S1, S6–S10. Petreczky, Schadler and Sharma, [finite-temperature HISQ susceptibility](https://arxiv.org/abs/1606.03145), §§4–5 and data files.
- Athenodorou et al., [spectral projectors](https://arxiv.org/abs/2208.08921), §§3.2–3.3, Table 3 and Fig. 11. Bonanno et al., [PTBC](https://arxiv.org/abs/2404.14151). Bonati et al., [early staggered study](https://arxiv.org/abs/1512.06746) and [multicanonical sampling](https://arxiv.org/abs/1807.07954).
- Kotov, Lombardo and Trunin, [Wilson twisted mass](https://arxiv.org/abs/2502.15407). Chen, Chiu and Hsieh, [optimal domain wall](https://arxiv.org/abs/2204.01556). Kanamori et al., [preliminary Möbius domain wall](https://arxiv.org/abs/2603.23022).
- Gavai et al., [Möbius domain wall near the crossover](https://arxiv.org/abs/2411.10217). Fodor et al., [dynamical overlap](https://arxiv.org/abs/2503.22243). Ding et al., [chiral response](https://arxiv.org/abs/2611.09150). Grilli di Cortona et al., [light-quark mass ratio](https://arxiv.org/abs/1511.02867).
- Borsanyi et al., [DIGA in the quenched theory](https://arxiv.org/abs/1508.06917), Eqs. (16)–(17). Boccaletti and Nógrádi, [semiclassical calculation and scheme conversion](https://arxiv.org/abs/2001.03383), Eqs. (2.5), (2.6), (3.3) and §§4–5. Dunne, Hur, Lee and Min, [massive instanton determinant](https://arxiv.org/abs/hep-th/0410190).
