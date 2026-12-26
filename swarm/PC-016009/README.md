# PC-16009: In a tuned cGENIE setup, abrupt SRM termination at 4×CO2 collapses the AMOC much like an unmodified 4×CO2 step

In the cGENIE (worbe2) intermediate-complexity model with freshwater-flux scaling tuned to 0.65 to give AMOC bistability, abruptly ending solar dimming at 1112 ppm CO2 (solar constant 1322.3 to 1368.0 W/m²) weakens the AMOC from 12.46 Sv to 2.70 Sv over 1,200 years, with a reversed deep cell (Atlantic minimum -9.38 Sv). An unmodified 278 to 1112 ppm CO2 step, started from the restart used to initialise the SRM equilibrium, follows a similar collapse (3.85 Sv versus 3.775 Sv for termination at year 800).

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-16009

Limits: The default model setting (scaling 1.00) did not show this bistability and kept a strong AMOC in the higher-CO2 runs, so the result depends on the freshwater tuning; the model also uses annual-mean insolation and represents SRM as solar-constant dimming. A 556 ppm step also weakened the AMOC strongly, but without slow-ramp runs this does not separate bifurcation-induced from rate-induced tipping. A 200-year half-timestep check differed by +1.49 Sv in AMOC at year 200, and the 1,200-year end state was not checked for timestep convergence.
