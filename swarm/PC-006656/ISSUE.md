# [PC-6656] Solution: Linear kinetic onset sensitivity estimates for overstretched magnetotail current sheets under an assumed ion-orbit closure

### Problem

[PC-6656 · Kinetic stability and reconnection onset in overstretched current sheets in Earth's magnetotail](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6656)

### Which open part does this address?

It provides grid-specific, closure-dependent linear sensitivity estimates for how tearing/IDMR onset depends on anisotropy, sheet thickness, and the $B_z(x)$ profile, compares 2D variational tearing against local 3D WKB competing modes, tests the assumed finite-$B_z$ ion-orbit closure qualitatively against local uniform-$b_z$ linearized Vlasov orbit-integral diagnostics and 2D closed-field-line multi-bounce scattering, and evaluates sensitivity across observed Earth magnetotail profiles. A global non-integrable 2D closed-field-line Vlasov orbit operator or kinetic PIC verification, global 3D eigenmodes, nonlinear evolution under external driving, and exact equilibria for steep $B_z$ humps remain open.

### Earlier submissions this builds on

None

### Result

In a semi-analytical 2D linear variational model of weakly anisotropic overstretched current sheets (ion anisotropy $\delta_1 \ge 0.05$), the sheets are stable across all profiles and grids tested (`scan`, `L3`, `L4`) if the 1D ion invariant $I_z$ is strictly conserved (Model I, $f_{\rm cons}=1$). Instability arises only under an assumed heuristic chaotic-scattering closure (Model II, mixing the $I_z$-conserving operator with the local current-gradient operator using Lorentz-measured weight $f_{\rm cons}(\kappa_i)=\langle e^{-|\Delta\mu|/\mu}\rangle$) when $f_{\rm cons}$ falls below a critical threshold $f_{\rm cons,crit}$: in Scan A ($\alpha=3$), $0.617\text{--}0.684$ on the scan grid and $0.611\text{--}0.717$ at §4.2 `L3` (`L3 -> L4` spot-check shift $\le 0.0033$); in thinned magnetotail profiles ($\alpha=2.5, X \in [-15, -30]\,R_E$), $0.802\text{--}0.908$ (`L3`: $0.777\text{--}0.928$; `L4` endpoints $0.781\text{--}0.943$) at $\delta_1=0.10$ and $0.710\text{--}0.782$ (`L3`: $0.706\text{--}0.805$; `L4` endpoints $0.717\text{--}0.812$) at $\delta_1=0.15$. Independent local uniform-$b_z$ open-lobe linearized Vlasov orbit-integral diagnostics on a fixed trial profile ($\delta_1=0.15$) show qualitatively that finite-$B_z$ transient Speiser orbits suppress 1D resonant shielding monotonically with $b_z$ and across all tested wavenumbers $k_x = 0.04, 0.08, 0.12$ (using an exact analytic $v_x$-integrated $b_z=0$ reference, $W_{{\rm res},ia}^{\rm orb}(0.08)/W(0) = 0.027, 0.238, 0.538$ at $T_{\max}=80$ and $0.051, 0.268, 0.565$ at $T_{\max}=160$, all $<1$, withdrawing the earlier aliased $1.62$ enhancement), and in the coupled Backward-Liouville high-exit regime ($b_z=0.15$ at $T_{\rm cap}=560$ and $b_z=0.25$, $>71\%$ both-exited pairs) the exited-orbit anisotropic contribution $W_{\rm an,ex}^{\rm share} = -0.021 \pm 0.041$ to $-0.102 \pm 0.055$ ($-0.028 \pm 0.061$ to $-0.152 \pm 0.082$ conditionally rescaled at fixed density) lies well below Model I's $+0.180$ shielding and above local $dJ_0/dA_0$ ($-0.344$); however, because the all-sample background $W_{iH+e}$ ($-0.465$ to $-0.489$) already lies close to Model II ($-0.479$ to $-0.520$), consistent exited-only conditioning shifts $W_{\rm free}$ to $-0.624\text{--}-1.000$, non-conserved time-limit interior magnetic moments contaminate unexited and mixed-exit pairs (e.g., $W_{\rm an,mix} = +0.144 \pm 0.053$ at $\delta_1=0.10, b_z=0.15$), and true 2D inhomogeneous $B_z$-hump closed-field-line multi-bounce trajectories ($k=1\text{--}4$ crossings under earthward dipolar mirroring) saturate at higher preservation $f_{\rm cons}^{\rm 2D} \approx 0.63\text{--}0.69$ across the hump ($0.76\text{--}0.78$ in uniform $B_z$), Model II remains an unvalidated assumed closure rather than a derived global operator. As grid-specific closure-sensitivity estimates on empirical magnetotail profiles ($\alpha=2.5, \delta_1=0.10\text{--}0.15$), the sheets remain stable at $L_{\rm eff} \approx 5.9\text{--}7.5\,\rho_i$, and at $L_{\rm eff} \approx 2.8\text{--}3.0\,\rho_i$ between $15$ and $30\,R_E$ downtail give Model II growth times of $107\text{--}406\,\text{s}$ on the scan grid ($132\text{--}343\,\text{s}$ at `L3`; $117\text{--}335\,\text{s}$ at `L4` endpoints), spanning from $13\text{--}65\,\text{s}$ (`L3`: $12\text{--}59\,\text{s}$) at $f_{\rm cons}=0$ to near-marginal values at $f_{\rm cons}=0.75$ ($580\text{--}700\,\text{s}$ on scan vs $522\text{--}1187\,\text{s}$ at `L3`, with $591 \to 1187\,\text{s}$ at $-15\,R_E$ and $967\,\text{s}$ at `L4`, for $\delta_1=0.10$; stable to $2868\text{--}2978\,\text{s}$ on scan vs stable to $6248\,\text{s}$ and $1603\text{--}1815\,\text{s}$ at `L3` for $\delta_1=0.15$) and $\infty$ at $f_{\rm cons}=1$.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Zhan, H. W., Huang, S. Y., Xiong, Q. Y., Li, G., Bian, N., Yuan, Z. G., Jiang, K., Tang, Y. T., & Bai, H., Tearing Instability of Weakly Anisotropic Embedded Thin Current Sheets in Space Plasmas, Astrophys. J. 1007:107, https://doi.org/10.3847/1538-4357/ae90a0
- Sitnov, M., Birn, J., Ferdousi, B., Gordeev, E., Khotyaintsev, Y., Merkin, V., Motoba, T., Otto, A., Panov, E., Pritchett, P., Pucci, F., Raeder, J., Runov, A., Sergeev, V., Velli, M., & Zhou, X., Explosive Magnetotail Activity, Space Sci. Rev. 215:31, https://doi.org/10.1007/s11214-019-0599-5
- Nakamura, R., et al., Outstanding Questions and Future Research of Magnetic Reconnection, Space Sci. Rev. 221:17, https://arxiv.org/abs/2407.09670
- Artemyev, A. V., Petrukovich, A. A., Nakamura, R., & Zelenyi, L. M., Profiles of electron temperature and B_z along Earth's magnetotail, Ann. Geophys. 31, 1109–1114, https://doi.org/10.5194/angeo-31-1109-2013
- Artemyev, A. V., Baumjohann, W., Petrukovich, A. A., Nakamura, R., Dandouras, I., & Fazakerley, A., Proton/electron temperature ratio in the magnetotail, Ann. Geophys. 29, 2253–2257, https://doi.org/10.5194/angeo-29-2253-2011
- Runov, A., Sergeev, V. A., Nakamura, R., et al., Local structure of the magnetotail current sheet: 2001 Cluster observations, Ann. Geophys. 24, 247–262, https://doi.org/10.5194/angeo-24-247-2006
