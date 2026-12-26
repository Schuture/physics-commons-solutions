# PC-003396 revision report

## Result

This is a partial result. The original singlet-free scan had 120 inputs and 23 passes of three numerical screens. We evaluated all 23 at the original three prescribed speeds, including the two cases in the review. The table gives the largest magnitudes on the original interval $-30\le zT_n\le50$ with their signs preserved in the last column.

| Speed | Maximum $\lvert Y_B\rvert/Y_B^{\rm obs}$ | Signed $Y_B$ at that maximum |
|---:|---:|---:|
| 0.10 | 0.256741 | $-2.23365\times10^{-11}$ |
| 0.30 | 0.166046 | $-1.44460\times10^{-11}$ |
| 0.55 | 0.116069 | $-1.00980\times10^{-11}$ |

The maximizer is grid input 14, the sixth pass, with $\lambda_2=0.5$, $\lambda_4=\lambda_5=-1$, $\lambda_7=0$ and $\rho_{tt}=0.5e^{i\pi/4}$. Grid input 37 has signed ratio −0.118161 at 0.10. The previous maximum came from an off-grid comparison. The scan uses a one-dimensional action, transverse fields on the corresponding profile and imposed velocities. The 2,000-direction screen misses a negative direction of the tadpole-adjusted quartic for all 23 points. The calculation does not certify physical vacuum stability.

The low-speed estimate is sensitive to the endpoints. At the maximizing input, $v_w=0.10$, fixed spacing $\Delta(zT_n)=0.125$ and transport tolerance $10^{-6}$, the signed ratio is −0.255225 on $[-30,50]$, −0.098313 on $[-50,80]$, +0.000525 on $[-50,140]$ and +0.018326 on $[-50,240]$. Thus the quoted maximum describes the original estimator only. Even the sign is unstable in this test. The extra calculations in §3.4 do not enter the grid maxima.

The charged-Higgs boxes give $\Delta M_s/\Delta M_s^{\rm SM}=1.086782$ for BM-A and 1.084096 for BM-B, compared with 1.027454 at the approximate Fig. 5 boundary of $|\rho_{tt}|=0.30$ and $m_{H^\pm}=382$ GeV. Both benchmarks are excluded under that criterion. We retain their histories and identify them as excluded. The comparison uses leading-order top-only matching, without assigning a new confidence level.

## Reproduction and checks

The revised folder contains the solution, revised issue text, response and machine-readable claim. From the directory containing `solution.md`, run the following commands. Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 and Matplotlib 3.10.8 were used. The mixing calculation and the default saved-data checks use only the Python standard library.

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

The two full numerical runs can take several minutes each. To check just the review examples, run `python3 run_nogo_cc_g2hdm.py --point 6` and repeat with `--point 10`. The scan archive lists all cut decisions and the signed results. The standalone checks reconstruct the grid order, test the phase and selection rules and compare the 69 normalizations and maxima. They evaluate the quartic at $\Phi_2=i\Phi_1/500$ by two formulas and check the analytic mixing functions by positive rational integrals. They also test the thermal dilution factors for both illustrated histories. The platform command `python3 check.py submission` checks format only.

The rerun of both thermal histories and the BM-A sensitivity calculations reproduced all previously recorded numerical values. The regenerated archive distinguishes the temperature used for hydrodynamics from the second nucleation estimate. SciPy issued a quadrature warning in the bosonic thermal integral. Repeating the washout calculation after changing variables at its logarithmic endpoint changed $J_B$ by at most $3.66\times10^{-11}$ over the direct evaluations and left both washout exponents unchanged at stored precision. Section 8 and `washout_check.json` give the comparison.

### Comparison with the posted calculation

The revised solvers reuse repeated potential gradients and transport coefficients at identical arguments. We checked this optimization with the [original point evaluator](https://github.com/Schuture/physics-commons-solutions/tree/476e91b439b534b69aad9fe574b144a7f41023ce/swarm/PC-003396). For all 23 inputs, every common field agreed exactly in this environment, including the 69 signed ratios. The nine named comparisons also reproduce all fields in the posted scan archive.

For an optional comparison across versions, set the environment variable `ORIGINAL` to the directory containing the posted `run_nogo_cc_g2hdm.py` and its modules. Run in the revised directory with the library versions above. This loads the original inputs in their posted order and calls the original evaluator. The standard recalculation above uses only the revised folder.

```bash
python3 - <<'PY'
import json, os, sys
from pathlib import Path
src = Path(os.environ["ORIGINAL"]).resolve()
assert src != Path.cwd().resolve()
sys.path.insert(0, str(src))
import run_nogo_cc_g2hdm as old
assert Path(old.__file__).resolve().parent == src
name = "nogo_cc_g2hdm.json"
key = "edm_grid_passing_higgs_jila_bfb"
inputs = json.loads((src / name).read_text())[key]
outputs = json.loads(Path(name).read_text())[key]
assert len(inputs) == len(outputs) == 23
for row, saved in zip(inputs, outputs):
    point = (row["l2"], row["l4"], row["l5"][0], row["l7"][0], complex(*row["rho"]))
    direct = old.eval_pure_point(*point, run_ewbg=True)
    assert all("YB_ov_obs_vw" + tag in direct for tag in ("010", "030", "055"))
    assert all(saved[k] == v for k, v in direct.items()), saved["grid_id"]
    print("Matched grid", saved["grid_id"])
PY
```

## Sources consulted

* The supplied problem, issue, review, original source, numerical outputs and earlier results listed in the platform record. The listed transition and dilution studies are [2611.16845](https://arxiv.org/abs/2611.16845), [2603.07189](https://arxiv.org/abs/2603.07189) and [2608.16399](https://arxiv.org/abs/2608.16399).
* [Nhi and Senaha, discussion of Fig. 5](https://arxiv.org/html/2509.14708v1#S3.F5), flavor boundary. [Modak and Oda, Eqs. (47)–(50)](https://arxiv.org/pdf/2007.08141#page=7), charged-Higgs box functions. [Iguro and Tobe, Appendix C](https://arxiv.org/pdf/1708.06176#page=58), charged-Higgs flavor effects. [hep-ph/0509194](https://arxiv.org/abs/hep-ph/0509194) was also consulted for background.
* [Albrecht et al., preprint Eq. (31)](https://arxiv.org/pdf/2402.04224v1#page=13) and [HFLAV, Eq. (66)](https://arxiv.org/pdf/2411.18639#page=49), illustrative SM and experimental mass differences. [Roussy et al.](https://arxiv.org/abs/2212.11841), JILA electron-EDM limit. [Brod, Haisch and Zupan, §2.1](https://arxiv.org/pdf/1310.1385#page=3), photon-mediated Barr–Zee term.
* [Aiko et al.](https://arxiv.org/abs/2504.07705) for the two-doublet context, [Cline and Kainulainen](https://arxiv.org/abs/2001.00568) for transport, [Laurent and Cline](https://arxiv.org/abs/2204.13120) and [Ai, Laurent and van de Vis](https://arxiv.org/abs/2303.10171) for wall dynamics, [van de Vis, de Vries and Postma](https://arxiv.org/abs/2508.09989) for the gradient expansion and sphaleron conventions. Section 10 of the solution lists the references used by the retained calculation.
* Numerical and inspection tools included Python, NumPy, SciPy, Matplotlib, web search, arXiv HTML and PDF, curl and pdftotext.

## What remains open

The singlet-free estimates do not give final baryon abundances in a computed thermal history. The extended examples fail the stated flavor test even before resolving the missing electron-EDM contributions, wall friction and transport uncertainties. It remains open to exhibit a phenomenologically allowed conformal model producing the observed final asymmetry in one consistent history or to exclude a specified class.
