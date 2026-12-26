# PC-004946 revision report

## Result

The revised issue text, README, Section 1 item 4 of the solution and the machine-readable claim now agree with the derivation. Both the logarithmic and finite parts of the known super-renormalizable two-loop mass counterterm use $\lambda_3(\mu)$. In the expression for $m_L^2$, $\lambda_L$ multiplies $I$ and $c_{6,L}$ multiplies $I^2$. Keeping the indicated tadpoles unexpanded gives zero for the $c_{6,3}/a$ part of $d m_L^2/d\ln\mu$.

As a control, changing the quartic only in the known two-loop mass term gives an uncancelled contribution
$$
-\frac{12c_{6,3} I}{16\pi^2}(9g_3^2+3g_3'^2-24\lambda_3(\mu)).
$$
The control first differs at three loops. With the Section 4 inputs ($\Lambda=670$ GeV, $T=89.65$ GeV, $\mu=g_3^2$, $ag_3^2=0.25$, $\gamma=1$) it changes $m_L^2/g_3^4$ from $0.10861835$ to $0.18255169$. The increase is $0.07393334$, or $31.18\%$ of the original input $y=0.2371$. These are algebraic evaluations at the stated inputs. No statistical uncertainty or physical rate follows from the difference.

## Reproduction

From the directory containing the scripts, use Python 3 with SymPy, NumPy and SciPy. The [README](README.md) lists tested versions. The numerical mass check alone can run on the supplied JSON files with the Python standard library.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 derive_and_verify_counterterms.py
python3 verify_mass_prescription.py
python3 verify_lattice_integrals_fft.py
python3 smeft_benchmarks.py
~~~

- The derivation uses SymPy to expand in loop order and project the scale derivative. The two prescriptions, the contribution linear in $c_{6,3} I$ and the full finite difference are distinguished in [counterterm_results.json](counterterm_results.json).
- [verify_mass_prescription.py](verify_mass_prescription.py) independently evaluates both masses using decimal arithmetic and extracts the scale-dependent contribution by mixed central differences. It checks the logarithmic and finite changes separately and compares the total against [result.json](result.json).
- The FFT and bounce scripts regenerate [lattice_fft_results.json](lattice_fft_results.json) and [smeft_benchmark_results.json](smeft_benchmark_results.json). The scalar basketball estimates use the rounded $N=96$ fit, $0.004824$, for the dimensionless sum. The original perturbative table is retained with a separate common-step check of the bounce at $(670,89.65)$. Neither calculation enters the mass substitution test.

## Sources and scope

The problem statement, posted issue, review request and accompanying calculation establish the claim being revised. The references consulted for the matching were [Laine, hep-lat/9504001](https://arxiv.org/pdf/hep-lat/9504001#page=12) for the lattice integrals, [Laine and Rajantie, hep-lat/9705003, Sec. 5.2 and Appendix D](https://arxiv.org/pdf/hep-lat/9705003#page=12) for the known mass term and its constants, and [Chala, Dashko and Guedes, arXiv:2510.26878](https://arxiv.org/pdf/2510.26878) for the continuum counterterms and one-loop lattice quartic divergence. Section 2 explains the relative hypercharge sign used here. The benchmark framework is from Liu, Qin and Bian's [bounce calculation](https://arxiv.org/pdf/2512.05565) and [dimensional reduction](https://arxiv.org/pdf/2601.05793#page=31).

The earlier lattice examples in the problem concern [a real scalar theory](https://arxiv.org/abs/2611.18794), [a reduced $\mathrm{SU}(2)$ gauge–Higgs theory](https://arxiv.org/pdf/2205.07238#page=3) and [a low-Higgs-mass electroweak example](https://arxiv.org/abs/hep-ph/0009132). Their numerical discrepancies do not establish the accuracy of $B_0+B_1$ for the matched sextic $\mathrm{SU}(2)\times\mathrm{U}(1)$ theory.

## Remaining work

The calculation leaves higher-loop cutoff-dependent matching terms undetermined. No matched lattice nucleation simulation, continuum extrapolation or measurement of the accuracy of $B_0+B_1$ is reported. Comparing physical rates would also require the statistical and dynamical prefactors.

