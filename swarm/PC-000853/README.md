# PC-853: Reionization photon budget: one-zone model comparison finds degenerate ways to remove the JWST ionizing-photon excess

In a one-zone Madau+99 model (GLIMPSE UV luminosity functions to M_UV=-13, 10^4 K Case B), C=3 with Simmonds+24b xi_ion, 0.35 dex lognormal scatter and Jecmen+26 f_esc, with no fitted parameters, gives tau_e=0.0490, z_end=5.72 and chi^2=13.21 (15 data points), while a C=12 fit with rising <xi_ion f_esc> (gamma_z=3.27+0.38/-0.46, likelihood including a Davies+24 clumping constraint) gives tau_e=0.0590, z_end=5.50 and chi^2=6.12 (16 points). For comparison, the Muñoz+24 baseline gives tau_e=0.0777 (chi^2=96.55), and combining Simmonds+24b, Jecmen+26 and C=12 without scatter over-corrects to tau_e=0.0357.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-853

Limits: The model is a global one-zone ODE without patchy radiative transfer, assumes independent errors between redshift bins, and the C=12 power law implies f_esc>1 above z of about 11 for log xi_ion=25.5. Model preference is modest without the clumping prior (ln B at most 1.38 over a flat C=3 fit, which itself has chi^2=13.26). In the five-parameter fit, median gamma_z ranges from 2.00 to 2.98 across the seven likelihood suites.
