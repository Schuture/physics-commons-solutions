# PC-004480 revision report

## Result and scope

The revision credits [Moore and Bray, Sec. IV following Eq. (25)](https://arxiv.org/pdf/1102.1675#page=4) for both small-field coupling estimates in the result, Section 1 and Section 4.1. At fixed $6<D<8$, they give $w_1\sim |r_0|^{(D-6)/4}$ and $w_2\sim |r_0|^{3(D-6)/4}$. The AT-line crossover at eight dimensions is due to [Green, Moore and Bray (1983)](https://doi.org/10.1088/0022-3719/16/22/008) and [Fisher and Sompolinsky (1985)](https://doi.org/10.1103/PhysRevLett.54.1063).

Section 4.1 evaluates the one-loop quartic flow at fixed dimension. In those equations $y/w^4\to A/(8-D)$. Both matched couplings vanish and their ratio $w_2/w_1$ goes to zero. Local attraction then puts a low-field interval in the Gaussian basin if this matching applies to the lattice. If a continuous critical branch extends to a zero-temperature endpoint attracted to a distinct fixed point with an open critical basin, Section 4.3 gives at least one boundary at positive field and temperature. This is a conditional result.

The physical endpoint assignment, the persistence of the zero-temperature fixed point at $D=7$, and the location and number of boundaries remain open. The estimates in Section 3 depend on the leading Bethe distribution and diagram rules. Their quoted uncertainties cover sampling only. The central truncated beta function loses its nonzero real roots before $D=7$. The exact rational discriminant check in `verify_results.py` applies to that polynomial alone.

## Reproduction and checks

For a quick check, run the following command in the directory containing `solution.md`.

```bash
python3 verify_results.py
```

This standard-library check integrates the original quartic formula at two matching scales, checks the powers on both sides of eight dimensions and the marginal logarithm, recomputes the coefficients and sampling errors from stored data, and checks the reduced-flow and Bethe diagnostics. For $D=7$ the powers of $|r_0|$ in $w_1,w_2,w_2/w_1,H_{\rm AT}^2$ are $1/4,3/4,1/2,5/2$.

An optional test, `python3 verify_kernels.py`, compares the spin integrals with a direct enumeration of all edge subsets and spin states. On 16 test cases per graph, the maximum absolute difference is $5.12\times10^{-13}$ across the three kernels. The calculation of the three-spin field integral uses polygon areas as an independent check.

For a fresh calculation, use the following single-threaded commands. Section 8 lists the reference versions, data files and smaller test runs.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 mlayer_2loop_exact.py --outdir reproduced
python3 mlayer_2loop_mc.py --outdir reproduced
python3 mlayer_2loop_checks.py --outdir reproduced
python3 rg_flow_competition.py --outdir reproduced
python3 bethe_finiteT_dAT.py --outdir reproduced
python3 verify_results.py --data reproduced
```

The auxiliary checks now have a separate seeded generator. The six-mask tree contribution is $0.12632\pm0.00208$ against the analytic $1/8$. Sampling the full $K_{2,3}$ integral with Dirichlet parameter $0.35$ gives $0.02195\pm0.00086$, within $1.17$ combined standard errors of the main estimate. These checks are excluded from the fitted coefficients. The finite-radius flow scan records an inward classification at the outer test radius explicitly. In the Bethe output, undefined longitudinal ratios use JSON `null`.

### Verification performed

The format check and both verification scripts passed. The graph census, symbolic calculations, deterministic quadrature, auxiliary samples and reduced-flow scan were rerun. The regenerated data for these calculations match the supplied files. Both smaller `--smoke` runs passed as well.

The full two-loop Monte Carlo run reproduced the reported coefficients and sampling errors to the displayed precision. The largest absolute difference among numeric entries in `results_2loop.json` was below $5.54\times10^{-13}$, at the first node of the 24-point $G_{3,b}$ grid. The original main sample values have been retained. To compare a rerun with the supplied data, run the following from the same directory.

```bash
python3 - <<'PYTHON'
import json
from pathlib import Path

def differences(a, b):
    if isinstance(a, dict):
        assert a.keys() == b.keys()
        for key in a:
            yield from differences(a[key], b[key])
    elif isinstance(a, list):
        assert len(a) == len(b)
        for x, y in zip(a, b):
            yield from differences(x, y)
    else:
        yield abs(a - b)

data = Path('results_2loop.json')
original = json.loads(data.read_text())
rerun = json.loads((Path('reproduced') / data).read_text())
print(max(differences(original, rerun)))
PYTHON
```

For Table 6.1, the zero-field critical temperatures were recomputed and all ten displayed positive-temperature rows were recalculated at the saved fields. The population and chain estimates matched the stored values. These checks used the original seeds. The full search for the Bethe critical fields was not repeated. The data are numerical Bethe estimates and give no lattice basin boundary.

## Sources and tools

The materials reviewed include the problem statement, posted issue, review request, solution, scripts and data. The three references above supply the historical attribution. The following papers supply the equations and physical context.

- [Bray and Roberts (1980)](https://doi.org/10.1088/0022-3719/13/29/019) and [Moore and Read (2018), Eqs. (3)–(21) and (26)–(27)](https://arxiv.org/pdf/1801.09779) give the reduced theory and its one-loop matching.
- [Charbonneau et al. (2019), Eqs. (1)–(2) and Fig. 2](https://arxiv.org/pdf/1808.02767) give the two-loop replicon flow and its limitations.
- [Angelini et al. (2025), including the Supplementary Information](https://arxiv.org/pdf/2502.21089v2) give the zero-temperature normalization, leading Bethe distribution and one-loop exponents. Their [long-range study](https://arxiv.org/abs/2602.03488) discusses the outstanding finite-temperature question.
- [Angelini et al. (2022)](https://arxiv.org/abs/2103.17080) and [Angelini, Parisi and Ricci-Tersenghi (2018)](https://arxiv.org/abs/1708.09581) provide context for the zero-temperature and large-connectivity limits.

The numerical tools are Python, NumPy, SciPy and SymPy. The arithmetic checks use the Python standard library. Mistune, Beautiful Soup, latex2mathml and KaTeX were used to check the Markdown and mathematical markup.
