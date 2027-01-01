# [PC-6656] Solution: Linear kinetic onset sensitivity estimates for overstretched magnetotail current sheets under an assumed ion-orbit closure

### Problem

[PC-6656 · Kinetic stability and reconnection onset in overstretched current sheets in Earth's magnetotail](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6656)

### Which open part does this address?

It provides closure-dependent linear sensitivity estimates for how tearing/IDMR onset depends on anisotropy, sheet thickness, and the $B_z(x)$ profile, compares 2D variational tearing against local 3D WKB competing modes, tests the assumed finite-$B_z$ ion-orbit closure against local uniform-$b_z$ linearized Vlasov orbit-integral calculations, and evaluates sensitivity across observed Earth magnetotail profiles. A global non-integrable 2D closed-field-line Vlasov orbit operator or kinetic PIC verification, global 3D eigenmodes, nonlinear evolution under external driving, and exact equilibria for steep $B_z$ humps remain open.

### Earlier submissions this builds on

None

### Result

In a semi-analytical 2D linear variational model of weakly anisotropic overstretched current sheets (ion anisotropy $\delta_1 \ge 0.05$), the sheets are stable across all profiles tested if the 1D ion invariant $I_z$ is strictly conserved (Model I, $f_{\rm cons}=1$). Instability arises only under an assumed heuristic chaotic-scattering closure (Model II, mixing the $I_z$-conserving operator with the local current-gradient operator using Lorentz-measured weight $f_{\rm cons}(\kappa_i)=\langle e^{-|\Delta\mu|/\mu}\rangle$) when $f_{\rm cons}$ falls below a critical threshold $f_{\rm cons,crit}$ ($0.62\text{--}0.68$ at $\alpha=3$ in parameter scans; $0.80\text{--}0.91$ at $\delta_1=0.10$ and $0.71\text{--}0.78$ at $\delta_1=0.15$ in thinned magnetotail profiles). Independent local uniform-$b_z$ open-lobe linearized Vlasov orbit-integral checks on a fixed trial profile ($\delta_1=0.15, k_x=0.08$) show that finite-$B_z$ transient Speiser orbits do weaken 1D $I_z$-shielding—yielding coupled Backward-Liouville static free energies $W_{\rm free}^{\rm VL} = -0.467$ to $-0.570$ ($\pm 0.030\text{--}0.055$) for exited orbits and $-0.423$ to $-0.539$ ($\pm 0.077\text{--}0.150$) over all orbits across $b_z \in [0.06, 0.25]$, between Model I ($-0.311$) and local $dJ_0/dA_0$ ($-0.835$) and comparable in magnitude to Model II ($-0.479$ to $-0.520$)—while also showing $(b_z, k_x, \gamma)$ dependence and trapped-orbit variance; meanwhile, true 2D inhomogeneous $B_z$-hump closed-field-line multi-bounce trajectories ($k=1\text{--}4$ crossings under earthward dipolar mirroring) saturate at higher preservation $f_{\rm cons}^{\rm 2D} \approx 0.63\text{--}0.69$ across the hump ($0.76\text{--}0.78$ in uniform $B_z$), so Model II remains an assumed closure rather than a derived global operator. As a closure-sensitivity estimate on empirical magnetotail profiles ($\alpha=2.5, \delta_1=0.10\text{--}0.15$), the sheets remain stable at $L_{\rm eff} \approx 5.9\text{--}7.5\,\rho_i$, and at $L_{\rm eff} \approx 2.8\text{--}3.0\,\rho_i$ between $15$ and $30\,R_E$ downtail give Model II growth times of $107\text{--}406\,\text{s}$ (spanning $13\text{--}65\,\text{s}$ at $f_{\rm cons}=0$ to $580\text{--}700\,\text{s}$ or stable at $f_{\rm cons}=0.75$ and $\infty$ at $f_{\rm cons}=1$).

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
