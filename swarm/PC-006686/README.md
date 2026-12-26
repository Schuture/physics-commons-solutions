# PC-6686: Numerical solver for relativistic three-neutron integral equations at P=0, pair l≤1, with leading K_df,3 terms

A numerical solver for the infinite-volume relativistic three-neutron integral equations of Draper et al. (ladder D, dressings, K_df,3 T matrix, antisymmetrization, J^P projection) is implemented for P=0, pair l≤1, M_π/M_N=0.15, E*<3M_N+M_π and the O(k^2) couplings c_A, c_B, with discrete D and T unitarity satisfied to ≤3.65e-15 and two contour methods agreeing to 0.164% (quadratic ε→0 fit) on a 1S0-only test at E*=3.10 M_N. At the momenta tested, the K_df,3 terms are numerically rank 1 and nonzero only in J^P=1/2^- and 3/2^-, and natural-size |c_A,B|~1 give |M_3,df|/|D|~1e-5 at E*=3.10 M_N.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-6686

Limits: The full antisymmetrized M_3 is not converged in J_max (56.1% shift from 5/2 to 7/2 at p=0.10, k=0.14 M_N) because the one-neutron-exchange Born term is not subtracted analytically. The ε→0 extrapolation spread reaches 13.8% in D_00 (J^P=1/2^+, E*=3.14 M_N), and truncating to l≤1 leaves 0.13%-0.31% l=2 Wigner-rotation leakage in K_A,B.
