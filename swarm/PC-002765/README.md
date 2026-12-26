# PC-2765: Numerical estimate of the second-order magnetic field at k = 10 h/kpc with perturbed recombination and streaming velocity

Numerically, for flat ΛCDM (h=0.6736, ω_b=0.02237, ω_c=0.1200, A_s=2.1e-9, n_s=0.9649), adiabatic initial conditions and zero seed field, the comoving a²B_phys amplitude sqrt(k³P_B/2π²) at k = 10 h/kpc and z=10 is 5.18e-26 G from Compton drag (5.26e-26 G adding the Biermann term in quadrature), with an estimated systematic uncertainty of about 2-3x and a local slope dlnQ/dlnk = -0.38 over 3000-10000 h/Mpc. The drag signal is dominated by ionization perturbations coupled to the large-scale photon-baryon relative velocity; including a Tseliakhovich-Hirata streaming-velocity treatment lowers it by a factor 0.444, and with unperturbed ionization it is 7.75e-32 G.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-2765

Limits: The main limit is the omitted perturbation of the Ly-α Sobolev escape rate: test prescriptions at zero streaming velocity shift the amplitude by -71% to +35%. The streaming-velocity calculation is approximate (about 12-17% matching offset at z=1090), and raising the wavenumber table from 160 to 320 points changed the zero-streaming-velocity value by about 5%. The Biermann term is only an order-unity estimate at z=10, where structure on these scales is nonlinear.
