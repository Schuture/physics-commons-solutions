# PC-971: Re=0 viscoelastic channel vs pipe flow: numerical 3D FENE-P instability, bifurcation type and stress-diffusion cutoffs

Numerically, at Re=0 with streamwise-periodic spectral discretisations: 3D varicose FENE-P channel modes are linearly unstable (L²=1000, β=0.65, kx=0.856, kz=1.30: Wi_c=77.08) while the pipe modes m=0,1,2 scanned up to Wi=600 are stable; in sPTT (β=0.65, ε=1e-3) Neumann stress diffusion removes the pipe m=0 centre mode at κ=3.06e-6 (Wi=138.4) versus 2.52e-4 for the 3D channel mode (kz=0.948, Wi=72.6). At the β=0.65 points tested, weakly nonlinear analysis gives subcritical pipe m=0 and supercritical 2D channel bifurcations for sPTT and Giesekus (α_G=1e-3), and a 2D sPTT channel travelling wave at Wi=74.981 has a 3D varicose Floquet instability with growth rate +0.0033 (kz=0.948).

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-971

Limits: All results are numerical, inertialess and for specific parameter values; the proposed transition pathways are interpretation, not demonstrated by 3D simulation. Pipe stability to m=1,2,3 was checked only on a small-amplitude wave (Wi=110.21), with stress diffusion added in the Floquet step to a zero-diffusivity base wave. The large-amplitude pipe eigenvalues, including those in the pipe energy budget at Wi=90.173, are not well converged.
