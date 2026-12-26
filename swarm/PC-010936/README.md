# PC-10936: Forecast: rest-UV stellar absorption can separate LyC leakers from recent-quenching impostors, but not confirm remnant leakers

In simulations assuming matched stellar-population models (Starburst99), a picket-fence escape model, step or burst star-formation histories and a JWST/NIRSpec noise model, a z=6, 0.2 Zsun leaker (f_esc=0.55) versus its PRISM-matched f_esc=0 quenched impostor goes from AUC=0.635 with PRISM summary observables to AUC=0.973 (SNR=10 per resolution element) and 1.000 (SNR=20) with G140M and ISM cores masked; at z=8.5 with a lambda<1300 A mask, G140H gives AUC=0.998 at SNR=10. For a JADES-GS8-RL-1-like remnant leaker (t_quench=30 Myr, f_esc=0.50), stellar absorption identifies the quenched history but leaves f_esc unconstrained (Fisher sigma 18.7-33.5 for G140M/G140H).

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-10936

Limits: No real grating spectra are fitted, and PRISM is represented by 3-4 summary observables, not the full pixel-level spectrum. Model mismatch can dominate photon noise (a BPASS leaker fitted with Starburst99 templates gives f_esc=0.005; a single-star f_esc=0 impostor fitted with binary templates gives f_esc=0.466 with an acceptable fit). Exposure times are steep: G140M SNR=10 takes about 1.8 h at m_AB=24 and 10.1 h at m_AB=25, but about 1075 h at m_AB=27.72.
