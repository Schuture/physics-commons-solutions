# PC-004946 · Two-loop mass matching in thermal SMEFT

This partial result gives lattice parameters for a future test of the perturbative bounce exponent $B_0+B_1$. A matched, continuum-extrapolated lattice measurement of the nucleation suppression and a rate calculation with statistical and dynamical prefactors remain open.

## Which quartic goes into the mass?

The known super-renormalizable two-loop mass term uses the **renormalized $\lambda_3(\mu)$** throughout, including the finite terms. In the mass relation, **$\lambda_L$ enters only the $I$ term and $c_{6,L}$ only the $I^2$ term**, with $I=\Sigma/(4\pi a)$.

$$
m_L^2=m_3^2(\mu)
-\left(\tfrac32g_3^2+\tfrac12g_3'^2+6\lambda_L\right)I
-36c_{6,L}I^2+\delta m_{\rm sr}^{2,(2)}\big(\lambda_3(\mu)\big).
$$

Use [Section 1, items 2–4 of the solution](solution.md) in order. Item 3 includes $-12c_{6,L} I$ in $\lambda_L$. The last term uses the two-loop part of [Laine and Rajantie, Eqs. (33)–(34)](https://arxiv.org/pdf/hep-lat/9705003#page=12). Their separate one-loop term is already accounted for in the expression above. The unexpanded $I$ and $I^2$ terms retain specific contributions beyond strict two-loop order.

With this choice the $c_{6,3}/a$ term in $d m_L^2/d\ln\mu$ cancels. As a check, replacing $\lambda_3(\mu)$ by the full $\lambda_L$ in the last term alone increases $m_L^2/g_3^4$ by $0.0739333$, or $31.18\%$ of $y=m_3^2(\mu)/g_3^4=0.2371$, for the original Section 4 inputs at $\Lambda=670$ GeV, $T=89.65$ GeV, $ag_3^2=0.25$ and $\mu=g_3^2$. This tests the mass prescription. It gives no estimate of the error in $B_0+B_1$.

The mass test fixes $x=-\lambda_3/g_3^2=0.1561$. Section 5 separately corrects the four-dimensional mass parameter used in the dimensional reduction of the quartic. It gives $x=0.18493$ at the same $\Lambda,T$. The benchmark script also reproduces the original input for comparison.

## Reproduction

For a quick check of the two mass values and their scale dependence run the following from this folder. It uses the supplied data and only the Python standard library.

~~~sh
python3 verify_mass_prescription.py
~~~

To regenerate the data and repeat the check, use the commands below. The derivation needs SymPy, the FFT script needs NumPy and the bounce script needs SymPy, NumPy and SciPy. The scripts write the data next to their source files.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 derive_and_verify_counterterms.py
python3 verify_mass_prescription.py
python3 verify_lattice_integrals_fft.py
python3 smeft_benchmarks.py
~~~

The calculations were tested with Python 3.10.19, SymPy 1.14.0, NumPy 2.2.6 and SciPy 1.15.3, and also with Python 3.10.12, SymPy 1.13.3, NumPy 1.26.4 and SciPy 1.13.1. Some last digits of the FFT results depend on the numerical libraries.

| Output | What to inspect |
|---|---|
| [counterterm_results.json](counterterm_results.json) | Symbolic checks, mass prescription comparison and counterterm tables |
| [lattice_fft_results.json](lattice_fft_results.json) | Numerical checks of lattice integrals and the scalar basketball fit |
| [smeft_benchmark_results.json](smeft_benchmark_results.json) | Perturbative bounce estimates for five example points |

The [revised issue text](issue.md), [claim](result.json), [reply](RESPONSE.md) and [report](report.md) accompany the [solution](solution.md).
