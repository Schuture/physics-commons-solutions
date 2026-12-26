# PC-14239: Local quasilinear modelling of SMBI and gas-puff cold pulses: partial agreement for EAST and ADITYA-U, shortfall for HL-2A

In 1D cylindrical Te-Ti transport simulations driven by QLKNN-hyper-10D, with assumed Ohmic ion profiles (Ti/Te(0)=0.50, A_Ti/A_Te=0.45, P_ohm=0.50 MW) and measured density evolution, EAST SMBI discharge #75609 gives a core Te(ρ=0.08) reversal of +2.13% at 26.0 ms, compared with a measured mean of +2.87% over 28-35 ms (peak +3.61% at 39-40 ms). For the ADITYA-U #36136 gas puff the peak falls at 3.60-3.70 ms (+2.88% QLKNN, +1.92% collisional fluid ITG/TEM model; measured timing 3-4 ms), while a smoothed-profile HL-2A #37075 run with a scanned, assumed density pulse gives only about +1.0 to +1.4%, against a measured +15.6-18% at 14 ms.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-14239

Limits: The EAST result is highly sensitive to the density gradient (using the directly plotted a/Ln gives only +0.11%), and the density cutoff near 1.2-1.3e19 m^-3 appears only with an assumed density-dependent A_Ti/A_Te ramp, so it is not an independent threshold prediction. The local model does not reproduce the EAST core fluctuation spike; ADITYA-U collisionality exceeds the QLKNN training range, and holding the current profile frozen moves its peak to 4.9-6.2 ms.
