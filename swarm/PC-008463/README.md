# PC-8463: Guide-field threshold estimate for turbulence-broadened 3D reconnection from linear KHI theory and 2.5D MHD runs

For an imposed out-of-plane shear v_z0 tanh(y/a) in a resistive-MHD current layer, linear stability theory gives a corrugation Kelvin-Helmholtz cutoff guide-field ratio b_g,crit slightly below v_z0: 0.1174 for v_z0=0.12, P_m=1, k_z,min a=0.04 at S_L=10^5 to 10^12 (0.1106 at 10^4), and 0.1246 for v_z0=0.15, S_a=5×10^3, L_z/a=16. In 2.5D (y,z) nonlinear runs with the latter shear and box (S_a=5×10^3), the time-integrated core fluctuation-EMF fraction falls from 0.980 at b_g=0 to 0.583 at 0.09 and 0.0005 at 0.13, and is 0.0000 for a force-free core at b_g=0.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-8463

Limits: No 3D nonlinear simulation was run; v_z0 is taken from published 3D results or imposed, and the rates 0.01 and 0.03 come from prior work. The resistive/EMF splits and coronal extrapolations rely on assumed layer widths, including chosen sheet-wandering amplitudes, so agreement with published splits is not an independent test. The 2.5D (x,y) reconnection rates still change by 14% (active) and 26% (peak) at the finest grid, and the subcritical (y,z) runs show only transient broadening.
