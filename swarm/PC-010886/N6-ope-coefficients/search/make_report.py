"""Assemble the two copies of the report using the checked decimal strings."""
from pathlib import Path
import re
sub=Path(__file__).resolve().parents[1]
base=sub.parent
notes=(sub/'NOTES.md').read_text()
start=notes[:notes.index('**Computer-assisted (certified).** The default verification')].strip()
start=start.replace('## Results and how to check them','## Certified regions')
replay=sub/'verify.log'
finish=''
if replay.exists():
    result=replay.read_text()
    job=re.search(r'PASS (\d+) obligations (\d+) distinct rows',result)
    if not job or 'PASS even spin-2 continuum from 3' not in result:raise ValueError('incomplete log')
    elapsed=(sub/'timing.log').read_text()
    finish=f"""**Computer-assisted (certified).** I ran the full proof on a fresh copy of the verifier with the data rebuilt from the archive. The four coarse tests passed, then all {job[1]} obligations passed with {job[2]} distinct rows after accounting for reuse. The elapsed time was **2,951.78 seconds** on eight logical CPUs. See [the replay output](verify.log) and [timing](timing.log).

"""
body=r"""
## Scope and assumptions

**Proved, conditional on the CFT axioms.** Assume a unitary three-dimensional conformal field theory with the radial state-operator correspondence, a unique identity, convergent OPE, reflection positivity and a $\mathbb Z_2$ symmetry. Take real scalar primaries normalized to unit two-point coefficient. Besides the identity, exactly one odd scalar $\sigma$ and at most one even scalar $\epsilon$ have dimension below three. Use the usual unitarity bounds on every spin. In the first row only, assume an even conserved stress tensor obeying the Ward identity, and dimension at least $11/2$ for every other even spin-two primary. Both rows include the initial N1 window $[.505,.5405]$. Neither row assumes a dimension interval for $\epsilon$, a central charge interval or a numerical OPE estimate.

**Proved.** The key sign in the mixed system is $(-1)^J$ on reversing the unequal scalar pair, where $J$ is the spin of the individual radial state. The two identical-pair sources give a positive semidefinite matrix of overlaps. An isolated low contribution takes the form $I+Xt^2+Ytu+Zu^2$ for $t=\lambda_{\sigma\sigma\epsilon}$, $u=\lambda_{\epsilon\epsilon\epsilon}$. The coefficient $X$ includes the permutation-related $\sigma$ exchange. An exclusion proves strict positivity on an unwanted region, while every other contribution groups into nonnegative terms. Finite sums use exact Casimir polynomials, with high energies and all sufficiently large spins checked directly on state polynomials. This avoids an assumed rate of decay for unknown OPE coefficients. The details of the block signs, the arithmetic and the chain of reductions are in [NOTES.md](NOTES.md).

**Computer-assisted (certified).** The earlier stages of the first branch already give two-sided OPE bounds using the direction of the stress couplings. Writing $c_B$ for the free real scalar normalization, a separate check gives $.94651<c_T/c_B<.94656$. The final step combines inequalities at the same dimensions, couplings and inverse central charge, also giving $C_BOUNDS$. The second branch drops the stress input and the gap. Its OPE bounds also extend to the wider starting window if just $\sigma\times\sigma$ has no spin-two exchange strictly between $3$ and $11/2$. The two independent covers in [FOURIER.md](FOURIER.md) improve this last sufficient condition to the open interval $(3,5)$.

**Computer-assisted (certified).** There is also a joint certificate for the polar coordinates of the two coefficients. For N1 it gives $1.4567214457<u/t<1.4571017096$ and $1.8585600345<\sqrt{t^2+u^2}<1.8588527024$. See [POLAR.md](POLAR.md) for both branches and comparisons with [Kos et al., (3.3)](https://arxiv.org/pdf/1603.04436v1) and Chang et al. I also ran this extension with both spectral proofs from a clean reconstruction. All tests passed in [3,380.29 seconds](polar_timing.log). See [the output](polar.log).

**Computer-assisted (certified).** A different set of mixed functionals allows extra relevant odd scalars and even dispenses with the internal symmetry. On $.5005\le x\le1.1$ allow at most one nonidentity scalar dimension below 3 in $\sigma\times\sigma$. Fix $\epsilon$ by the normalized vector of its coefficients. With the stress direction and next spin-two dimensions at least $11/2$ in $\sigma\times\sigma$ and 5 in $\epsilon\times\epsilon$, this gives $1.0515074<t<1.0529981$ and $1.527024<u<1.535487$. There is no other scalar count. With just the open spin-two gap $(3,11/2)$ in $\sigma\times\sigma$ and nonidentity scalars in $\epsilon\times\epsilon$ at dimension at least 1.37, without stress input, the conclusions are $1.0515074<t<1.0532961$ and $1.526036<u<1.541953$. Both formulations and all their inputs are in [ALL_ODD.md](ALL_ODD.md).

## Reproduction

Start in the submitted directory. The complete proof uses the standard library with Linux process forking. I used CPython 3.10.19. The checker builds its tables on the current run.

~~~sh
python3 -B -S verify.py --workers 8
~~~

FINISH**Computer-assisted (certified), expanded run.** For the primary claims, their polar extension, the weaker variants, the short derivations and countertests together, run @python3 -B -S polar.py --workers 8@ followed by @python3 -B -S supplements.py --workers 8@. The first includes the main proof. The second passed [11 separate checks](extras.log) in [394.02 seconds](extras_timing.log). Their two measured wall times sum to 3,774.31 seconds. I also isolated the main proof into [24 local Python modules and 69 exact inputs](search/proof_tree.log) and reran [the two short branches](search/standalone.log) with only these files.

**Computer-assisted (certified), quick independent proof.** The command @python3 -B -S fourier.py@ needs just [fourier.py](fourier.py), [level2.py](level2.py), [level2.json](level2.json) and [certificates/outer.json](certificates/outer.json). I ran it with only those files in 37.43 seconds on one logical CPU. A [single short note](QUICK.md) and those four files are in [quick-proof.zip](quick-proof.zip). The [replay after extraction](quick_archive.log) passed. Its proof from the initial window $.5005\le x\le1.1$ through the mixed calculation is in [FOURIER.md](FOURIER.md) and [LEVEL2.md](LEVEL2.md). It already suffices for both requested improvements.

The following checks can be run separately. Each command for a supplement states its own scope. Only the main verification command above is needed for the two primary intervals in the opening table.

| Command after @python3 -B -S@ | Scope |
|---|---|
| @verify.py --part short@ | Initial localization and a self-contained coarser OPE proof under N1 |
| @verify.py --part nogap-short@ | Initial localization and a coarser OPE proof without stress-tensor hypotheses |
| @margins.py@ | [Quantitative lower bounds](margins.log) for all four two-level signs on the whole rectangle |
| @level2.py@ | Independent proof with only two levels of scalar descendants and the stress primary on the #6652 rectangle |
| @elementary.py@ | Independent scalar norm method on the same rectangle |
| @direct.py --workers 4@ | [118 rows](direct.log) with full polynomials through $1.0514<t<1.057$ and $1.49<u<1.545$ |
| @direct_free.py --workers 4@ | [158 rows](direct_free.log) with full polynomials and no stress input on the original window |
| @five.py@ and @five_high.py --fourier@ | [Gap 5 throughout](FOURIER.md), including the starting dimension exclusion with no input on $y$ |
| @polar.py --workers 8@ | Both primary branches and the [joint ratio and norm](POLAR.md) |
| @relaxed_project.py --workers 3@ | [Both cases](relaxed_project.log) allowing other relevant scalars |
| @project_only.py@ | Last simultaneous bounds conditional on the preceding inequalities |
| @compare.py@ | Interval widths, comparison with the previous theorem and distances from the numerical centers |
| @compare_joint.py@ | Joint comparisons with the five numerical estimates and their uncertainties |
| @chain.py@ | [Certificate map](CHAIN.md) with each step and its conclusion |
| @inspect_rows.py --table@ | Exact proof list in logical order |
| @diagnostics/map_audit.py@ | [Independent check of the intermediate implications](diagnostics/map_audit.log) using the printed tables and exact closed cells |
| @search/rebuild.py@ | Reassemble the integer data from archived search vectors, with a comparison against the delivered JSON |
| @audit_exact.py --workers 3@ | Independent interval checks of the final low polynomials at selected points |
| @audit_spins.py --workers 3@ | Fourier interval checks of difficult spinning examples |
| @diagnostics/run_tests.py@ | [All 35 diagnostic programs](diagnostics/alltests.log), including the next two tests |
| @test_long_equal.py@ | Compare 990,600 radial coefficients to a second exact interpolation |
| @test_long_mixed.py --workers 3@ | Check 59,950 Casimir identities as polynomials in both dimensions |
| @audit_all.py --workers 2@ | Numerical diagnostic using a direct two-variable Casimir recursion |

**Computer-assisted (certified).** On $[.5095,.526]\times[1.26,1.48]$, the proof in [LEVEL2.md](LEVEL2.md) gives $.963<t<1.197$ and $.395<u<2.82$. Here the next even spin-two dimension only needs to be at least 5, given the rectangle. The two commands @five.py@ and @five_high.py --fourier@ also prove this rectangle with that gap for $.5005\le x\le1.1$. The short proof @verify.py --part short@ using the N1 gap includes localization from $1/2$ and gives $.97<t<1.19$ and $.5<u<2.4$. See also [ELEMENTARY.md](ELEMENTARY.md). Both improve both endpoints for $t$ in the earlier theorem. These results provide short separate checks of the N6 target.

**Computer-assisted (certified) checks.** At derivative order 47 I compared the retained coefficients of five mixed spinning tables with the full polynomial calculation, applying the shift in the squared dimension difference only at the end. All 17,347,200 entries agreed as integers. All 667,200 additional [absolute remainder checks](NOTES.md#shorter-external-polynomial-with-a-certified-remainder) passed. These tests are supplementary. The verifier derives the enclosures throughout the spectrum.

**Heuristic.** The search used numerical linear and second-order cone optimization with scaling, sampled constraints and iterative addition of failed tests. It included custom solvers and Python tools such as NumPy, SciPy, Clarabel and python-flint. There is no reliance on the optimizer, sampled feasibility, a floating-point extremal solution or a previously computed block table. The [search archive and reproduction notes](search/README.md) separate the research scripts from the proof. Some promising candidates failed exact signs.

**Refuted (computer-assisted, certified).** [test_rejection.py](test_rejection.py) checks two stress signs with exact inequalities. [test_cancel.py](test_cancel.py) proves three failures of finite primary positivity on a third rejected vector. [FULL_TAIL.md](FULL_TAIL.md) proves negative signs even for the infinite sums, using independent angular norm estimates. It also gives six countertests for functionals used outside their intended spectra.

## Sources and remaining questions

**Sources checked.** I used the supplied collection and prior issue files, [Reehorst, Theorem 2 and (8.3), §10 and Appendix G](https://arxiv.org/pdf/2610.20701v1), [Kos et al., (2.1)–(2.7)](https://arxiv.org/pdf/1603.04436v1), [Chang et al., Table 1 and (2.13)](https://arxiv.org/pdf/2411.15300v2), [Hogervorst and Rychkov, (3.1)–(3.12)](https://arxiv.org/pdf/1303.1111v2) and [Hogervorst, Osborn and Rychkov, (2.3)–(2.7)](https://arxiv.org/pdf/1305.1321v3). I opened and ran the Python certificates for [Physics Commons #6652, Theorem 1](https://github.com/OpenRSI-Foundation/physics-commons/issues/6652) and [#4312, Theorem 3](https://github.com/OpenRSI-Foundation/physics-commons/issues/4312). The former supplied the initial tile geometry. The latter is the strongest directly comparable earlier certified OPE bound I found. I used curl and PDF text extraction as well as literature and repository searches. [SOURCES.md](references/SOURCES.md) lists the precise works, links, checks and access limitations, including Zenodo. The cutoff was December 25, 2026. I make no priority claim.

**Limitations.** The proof gives necessary conditions and does not identify a lattice scaling limit. It does not settle global uniqueness, optimal endpoints or convergence of the numerical estimates. The detailed proof relies on the analytic CFT identities and a reviewable integer and interval checker. I have no machine formalization of those analytic identities. The most delicate step is matching the unequal-scalar external prefactors to the state signs. Direct substitution, the two independent short proofs, the mean-field tests and the diagnostic Fourier calculation check different aspects of that step.

**Refuted for the relaxed crossing system.** Dropping every stress-tensor hypothesis while simply extending the second starting window to $1.1$ would allow the generalized free scalar of dimension one. Its squared-field primary has dimension two and the two couplings are $\sqrt2$ and $2\sqrt2$. See the analytic construction in [NOTES.md](NOTES.md) and @test_window.py@. This example has no stress tensor at dimension three.
""".replace('@',chr(96)).replace('FINISH',finish)
import json
c=json.loads((sub/'chart12.json').read_text())['limits'][8:]
body=body.replace('C_BOUNDS','<c_T/c_B<'.join(c))
text='# N6 report on the 3D Ising OPE coefficients\n\n'+start+'\n'+body
def main():
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    parser.add_argument('--root',action='store_true',help='also include the workspace copy one level above submission')
    options=parser.parse_args()
    targets=[(sub/'report.md',text)]
    if options.root:
        s=re.sub(r'\]\((?!https?://)','](submission/',text)
        s=s.replace('Start in the submitted directory.', 'Start in '+chr(96)+'submission/'+chr(96)+'.')
        targets.append((base/'report.md',s))
    for path,content in targets:
        if options.write:path.write_text(content)
        if path.read_text()!=content:raise ValueError('mismatch '+str(path))
        print('PASS',path.parent.name+'/'+path.name,'matches report source')
if __name__=='__main__':main()
