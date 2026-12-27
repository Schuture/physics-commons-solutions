# PC-003396 revision report

## Result

This is a partial result. The singlet-free scan has 120 inputs and 23 passes of the three original numerical screens. We evaluated all 23 at the three prescribed speeds on the domain-converged transport interval $-1000\le zT_n\le3000$ (uniform $\Delta(zT_n)=0.125$ on $[-20,30]$ with smoothly stretched geometric tails, 761 initial nodes, tolerance $10^{-6}$). The table gives the converged largest magnitudes with their signs preserved.

| Speed | Maximizer | Maximum $\lvert Y_B\rvert/Y_B^{\rm obs}$ | Signed $Y_B/Y_B^{\rm obs}$ | Signed $Y_B$ |
|---:|---|---:|---:|---:|
| 0.10 | Pass 10, grid 37 | 0.099871 | $+0.099871$ | $+8.68879\times10^{-12}$ |
| 0.30 | Pass 6, grid 14 | 0.127857 | $-0.127857$ | $-1.11235\times10^{-11}$ |
| 0.55 | Pass 6, grid 14 | 0.116618 | $-0.116618$ | $-1.01458\times10^{-11}$ |

The overall maximum is **0.127857** at $v_w=0.30$ and grid 14 ($\lambda_2=0.5$, $\lambda_4=\lambda_5=-1$, $\lambda_7=0$, $\rho_{tt}=0.5e^{i\pi/4}$). At $v_w=0.10$ the maximizer shifts to grid 37 ($\lambda_2=0.5$, $\lambda_4=\lambda_5=-2$, $\lambda_7=0$, $\rho_{tt}=0.2e^{i\pi/4}$), while grid 14 drops from the short-interval $[-30,50]$ artifact $-0.256741$ to $+0.060546$. Across all 69 evaluations, $[-1000,3000]$ Dirichlet boundary conditions agree to $\le2.71\times10^{-8}$ with exact infinite-domain invariant-subspace asymptotic boundary conditions plus the analytic symmetric-phase tail integral. At both grids 14 and 37, extending to $[-1500,4000]$ changes no value above $6\times10^{-9}$, and on $[-500,1500]$ the stretched grid matches a 16,001-node uniform grid to $3\times10^{-8}$ (`fig_convergence.png`, `scan_sensitivity.json`). Additional checks on $[-1000,3000]$ bound the sensitivity to $T_n$ root tolerance ($\le0.15\%$), CK fluid-coefficient quadrature ($\le0.24\%$), phase-freeze cutoff ($\le2.9\%$), radial+wall mesh refinement ($\le3.1\%$), and fully coupled 3-field bounce relaxation (maximizers unchanged at all three speeds). For the excluded thermal illustrations BM-A and BM-B, extending $[-30,50]$ to $[-1000,3000]$ shifts the hydrodynamic-state yields ($v_+\approx0.40\text{–}0.49$) by $+1.27\%\text{–}2.28\%$, and reduces the low-speed $v=0.10$ point of `fig_yb_vs_vw.png` by $15.2\%$.

The scan uses a one-dimensional $S_3/T\simeq140$ action proxy, transverse fields on that fixed profile and imposed velocities without percolation, reheating, dilution or washout. The 2,000-direction quartic screen misses a negative direction at $\Phi_2=i\Phi_1/500$ for all 23 points, so physical vacuum stability is not established.

In the gauged $U(1)_X$ extension, the leading-order charged-Higgs boxes give $\Delta M_s/\Delta M_s^{\rm SM}=1.086782$ (+8.68%) for BM-A and $1.084096$ (+8.41%) for BM-B, compared with $1.027454$ (+2.75%) at the approximate Fig. 5 boundary of $|\rho_{tt}|=0.30$ and $m_{H^\pm}=382$ GeV. Both benchmarks are excluded under that criterion and retained only as excluded thermal illustrations.

## Reproduction and checks

Run from the directory containing `solution.md` using Python 3.10, NumPy, SciPy and Matplotlib:

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 bs_mixing.py
python3 verify.py
python3 verify.py --recompute-cuts
python3 run_nogo_cc_g2hdm.py
python3 scan_sensitivity.py
python3 run_all.py
python3 washout_check.py
python3 bs_mixing.py
python3 summarize.py
python3 verify.py --write-csv
python3 plot_review.py
```

The first two commands use only the Python standard library. Spot checks of the two maximizing points run via `python3 run_nogo_cc_g2hdm.py --point 6` and `--point 10`. Vectorizing the linear WKB ODE with its exact analytical Jacobian in `transport.py` reproduces the unvectorized original solver to $<4\times10^{-12}$ on identical grids.

## Sources consulted

* Problem statement, review record and prior work listed on the platform: [arXiv:2611.16845](https://arxiv.org/abs/2611.16845), [arXiv:2603.07189](https://arxiv.org/abs/2603.07189) and [arXiv:2608.16399](https://arxiv.org/abs/2608.16399).
* [Nhi and Senaha, arXiv:2509.14708](https://arxiv.org/html/2509.14708v1#S3.F5) (Fig. 5 $B_s$ mixing criterion and singlet-free conformal 2HDM), [Modak and Oda, arXiv:2007.08141](https://arxiv.org/pdf/2007.08141#page=7) (Eqs. 47–50 charged-Higgs box functions), [Iguro and Tobe, arXiv:1708.06176](https://arxiv.org/pdf/1708.06176#page=58).
* [Albrecht et al., arXiv:2402.04224v1](https://arxiv.org/pdf/2402.04224v1#page=13), [HFLAV, arXiv:2411.18639](https://arxiv.org/pdf/2411.18639#page=49), [Roussy et al., arXiv:2212.11841](https://arxiv.org/abs/2212.11841), [Brod, Haisch and Zupan, arXiv:1310.1385](https://arxiv.org/pdf/1310.1385#page=3).
* [Aiko et al., arXiv:2504.07705](https://arxiv.org/abs/2504.07705), [Cline and Kainulainen, arXiv:2001.00568](https://arxiv.org/abs/2001.00568), [Laurent and Cline, arXiv:2204.13120](https://arxiv.org/abs/2204.13120), [Ai, Laurent and van de Vis, arXiv:2303.10171](https://arxiv.org/abs/2303.10171), [van de Vis, de Vries and Postma, arXiv:2508.09989](https://arxiv.org/abs/2508.09989).

## What remains open

The singlet-free grid gives production estimates at prescribed speeds without percolation, wall dynamics, reheating or washout, and the sampled quartic screen does not establish vacuum stability. The two singlet-extended benchmarks fail the cited $B_s$ mixing constraint and lack a complete three-loop electron-EDM evaluation. Exhibiting a phenomenologically allowed classically conformal model that produces $Y_B^{\rm obs}\approx8.7\times10^{-11}$ in a single self-consistent thermal history, or proving a class-wide exclusion, remains open.
