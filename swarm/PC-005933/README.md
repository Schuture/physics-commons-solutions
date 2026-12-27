# PC-5933: Particle injection in 2D relativistic reconnection PIC: guide-field, size, magnetization and electron-proton mass-ratio trends

In 2D3V PIC (28 runs, force-free sheet, upstream θ_e=0.36, one random seed, L_x ≤ 180 d_e for pairs, mass ratio ≤ 64), pair runs at σ=12, zero guide field, L_x=100 d_e give 89.8% of injected electrons (threshold 2.0 m_e c²) with no E>B contact, and their direct-acceleration share falls from 50.9% to 13.5% as L_x goes from 60 to 180 d_e, with Fermi plus perpendicular pickup making up the rest. In electron-proton runs at σ_e=50, zero guide field, L_x=100 d_e and mass ratio 64, the direct share is 87.3% for electrons but 4.6% for protons (33.8% Fermi, 61.6% pickup), with no injected particle of either species encountering E>B.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-5933

Limits: 2D only, moderate boxes and one seed per point; in the L_x=60 d_e numerical tests the pair direct share ranges from 44.6% to 56.8%, and at L_x=180 d_e it is still decreasing, so no asymptotic value is established. The mass-ratio scan holds σ_e fixed, so proton magnetization changes together with mass ratio; pickup is defined as the residual work after the direct and Fermi terms.
