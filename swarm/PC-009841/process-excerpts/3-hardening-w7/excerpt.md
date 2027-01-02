# Research process excerpt

- Agent: Codex CLI (0.177.3), model gpt-6.3-astra, reasoning effort "max"
- Run start 2027-01-01 04:45:23Z, end 2027-01-01 08:16:48Z (UTC; 3.52 h wall clock)
- Each entry: UTC timestamp, elapsed time since run start, then the item.
- Legend: **MSG** agent progress message · **CMD** command run (exit code, duration) with `→` output excerpt · **WEB** literature search/page open · **PATCH** file edit · **IMG** image viewed

**2027-01-01T04:45:31Z** (+0:00:08) **MSG**

> Then I’ll map each sampler step to code and build an independent reference law before measuring either branch. I’ll keep the paper and all work inside this directory.

**2027-01-01T04:46:00Z** (+0:00:37) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; head -n 27 files/paper/app_harmonics.tex; sed -n '13 …
```
→
```
Thu Dec 31 23:46:00 EST 2026
\section{Polynomial approximation in the clicked modes}\label{app:poly}
Use the same compact ratio assumptions as in C4. The Hilbert space in this appendix is $\mathcal H_n=\Sym^n\C^h$, of dimension $D_n(h)=D$. The map $\mathcal R_j$ traces out $n-j$ particles in the ordinary tensor power, a …
\[
 B^{[j]}_J=\frac{p_{M^{[j]}}(J)}{p_h(J)},\qquad
 L_j=T D\tr[M^{[j]}\Gamma(V)\zeta_W\Gamma(V)^\dagger],
\]
[… 106 lines omitted …]
    "not found": [
      "X86_V4",
      "AVX512_ICL",
      "AVX512_SPR"
    ]
  }
}
```

**2027-01-01T04:46:49Z** (+0:01:26) **MSG**

> The paper gives explicit finite formulas for the closed scores and the excursion kernel. Several informative-branch cutoffs are existential. I’ll make those choices visible in the code and measure the effects of truncation, clipping, and timeouts separately.

**2027-01-01T04:46:50Z** (+0:01:27) **CMD** (exit 0)

```
[wrote file NOTES.md, 16 lines]
[appended to file progress.md, 2 lines]
```
First lines of `NOTES.md` (16 lines):
```
# W7 running verdicts
| Module | Current status |
|---|---|
| C1,C7, reference | formulas identified, implementing |
| C2,C3,P0,C10,S1,S4 | finite score and kernels identified |
| F5,F8,F9,F12,F14 | numerical analogue planned |
| W4,W5,W9,W11 | designing exact contractions for a truncated harmonic sum |
| S2,P3, joint posterior | finite path identified |
| Asymptotic error, bit bounds | dependencies only, not W7 claims |
## 2026-12-31 23:46 EST
Read paper coordinates and task. Local files only, no external searches or services.
Aim to compare *laws*, including finite caps, against a full joint subset reference.
```
→
```
Thu Dec 31 23:46:50 EST 2026
[1 line(s) removed]
```

**2027-01-01T04:47:31Z** (+0:02:08) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; ./files/python -c 'import numpy as np;print(np.finfo …
```
→
```
Thu Dec 31 23:47:31 EST 2026
Machine parameters for float128
---------------------------------------------------------------
precision = 18   resolution = 1e-18
machep = -63   eps =        1.084202172485504434e-19
negep =  -64   epsneg =     5.42101086242752217e-20
minexp = -16382   tiny =       3.3621031431120935063e-4932
[… 33 lines omitted …]
\[
 A_J\le e^{-c_2J^3/m^2}.
\]
Indeed take $\log u$ between $c_3(J/m)^2/2$ and $2c_3(J/m)^2$ for small fixed $c_3$, possible on the grid since $n/m$ is bounded. At $|l|\le J/4$ the negative exponent from $u$ is at least $c_3J^3/(4m^2)$ in magnitude, w …
Here is the actual finite test. Write $P_*=\max_J |B^{[j]}_J|$, $R_J=p_I(J)p_M(J)/p_m(J)$. For any $0\le J_0\le J_1\le n$, a bound on $\E|L-L_j|$ is
\begin{align}
 e_{n,h}(j)={}&(1+\sqrt{P_*})(2N+1)/M_0+
```

**2027-01-01T04:47:55Z** (+0:02:32) **CMD** (exit 0)

```
[wrote file submission/code/common.py, 102 lines]
```

**2027-01-01T04:48:46Z** (+0:03:23) **MSG**

> I’ll use the full click marginal and keep a row for each retained photon total. Since the sampler has a finite cutoff, the exact target’s entire omitted tail contributes a known term to joint TV. That avoids estimating rare totals from samples.

**2027-01-01T04:48:46Z** (+0:03:23) **CMD** (exit 0)

```
[wrote file submission/code/Makefile, 16 lines]
```

**2027-01-01T04:48:46Z** (+0:03:23) **CMD** (exit 0)

```
[wrote file submission/code/series.cpp, 103 lines]
```

**2027-01-01T04:48:47Z** (+0:03:24) **CMD** (exit 0)

```
[wrote file submission/code/native.py, 45 lines]
```

**2027-01-01T04:48:51Z** (+0:03:28) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; export PYTHONDONTWRITEBYTECODE=1; py=$PWD/files/python; cd …
```
→
```
g++ -O3 -std=c++17 -Wall -Wextra -fPIC -ffp-contract=off -shared series.cpp -o libseries.so
Thu Dec 31 23:48:51 EST 2026
```

**2027-01-01T04:49:40Z** (+0:04:17) **CMD** (exit 0)

```
[wrote file submission/code/reference.py, 196 lines]
```

**2027-01-01T04:49:42Z** (+0:04:19) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; export PYTHONDONTWRITEBYTECODE=1; py=$PWD/files/python; cd …
date
```
→
```
3 0.0029304921627044678 {'negative': -0.0, 'impossible': 1.572601369872334e-17, 'total_error': 2.369974628313687e-16, 'mass_error': 2.220988150336556e-16, 'tail': 0.0001139136570955326, 'growth': 22.86746271287954, 'sing …
fock 9.005285632501518e-17
mpf 2.014349361754624e-17 2.8189256484623115e-17
4 0.0012053120881319046 {'negative': 1.0957048799092178e-16, 'impossible': 1.9394852206460617e-16, 'total_error': 2.457426809650753e-16, 'mass_error': 2.220446049250313e-16, 'tail': 0.00045724737082761767, 'growth': 58.8 …
fock 1.6414370905177308e-16
mpf 1.5051069122504343e-16 2.478486166301863e-16
6 0.0019520679488778114 {'negative': 1.3367539395553203e-15, 'impossible': 2.722976297296186e-15, 'total_error': 3.7841027511996417e-16, 'mass_error': 3.329584871702984e-16, 'tail': 0.001208779640983797, 'growth': 435.31 …
10 0.022706029005348682 {'negative': 8.972398646144972e-14, 'impossible': 1.783952507828382e-13, 'total_error': 9.392888112539233e-16, 'mass_error': 8.88124209591501e-16, 'tail': 0.004858332920611345, 'growth': 25292.851 …
12 0.13093413598835468 {'negative': 5.328786729953008e-13, 'impossible': 1.0683598271697222e-12, 'total_error': 3.3466898550398375e-15, 'mass_error': 7.771561172376096e-16, 'tail': 0.00828125793832241, 'growth': 189136.8 …
14 0.6908293925225735 {'negative': 2.7341106231549707e-12, 'impossible': 5.462258159058041e-12, 'total_error': 6.330216028010288e-15, 'mass_error': 2.220988150336556e-16, 'tail': 0.01313065368776712, 'growth': 1418741.24 …
Thu Dec 31 23:49:42 EST 2026
```

**2027-01-01T04:50:26Z** (+0:05:03) **MSG**

> The first reference tests agree with an independent Fock recursion and 75-digit determinants to about \(10^{-16}\) TV on three and four modes. I’ve started an 18-mode run to check how much cancellation grows under subset inversion.

**2027-01-01T04:50:27Z** (+0:05:04) **CMD** (exit 0)

```
[wrote file submission/code/spin.py, 129 lines]
```

**2027-01-01T04:50:27Z** (+0:05:04) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; export PYTHONDONTWRITEBYTECODE=1; py=$PWD/files/python; cd …
date
```
→
```
0 (Fraction(52885577421, 24525914875), Fraction(42715865, 25169452), Fraction(495522694649, 1079140254500))
2 (Fraction(52885577421, 24525914875), Fraction(639642725, 327202876), Fraction(2825868450437, 14028823308500))
3 (Fraction(52885577421, 24525914875), Fraction(17081557469, 8180071900), Fraction(955679225477, 14028823308500))
4 (Fraction(52885577421, 24525914875), Fraction(4313639437981, 2004117615500), Fraction(11014843789, 2805764661700))
6 (Fraction(52885577421, 24525914875), Fraction(2057021382938451, 953959984978000), Fraction(458183679, 27255999570800))
8 (Fraction(52885577421, 24525914875), Fraction(52885577421, 24525914875), Fraction(0, 1))
Thu Dec 31 23:50:27 EST 2026
```

**2027-01-01T04:50:39Z** (+0:05:16) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; export PYTHONDONTWRITEBYTECODE=1; py=$PWD/files/python; cd …
```
→
```
18 0.5 18.506882254965603 {'negative': 3.700443557008348e-11, 'impossible': 7.405382535101357e-11, 'total_error': 5.5376906370661886e-14, 'mass_error': 5.548946718780812e-16, 'tail': 7.519878009874977e-07, 'growth': 1738 …
9 4 17.570930333808064 {'negative': 2.4084139467802876e-12, 'impossible': 4.805137004454906e-12, 'total_error': 2.1447442424767815e-14, 'mass_error': 1.331725528463945e-15, 'tail': 0.21841535318373026, 'growth': 580557.4 …
5 0.5 17.000800957903266 {'negative': 6.887068630999055e-11, 'impossible': 1.377368883971597e-10, 'total_error': 7.359488954111018e-15, 'mass_error': 5.545694112263355e-17, 'tail': 6.68809530869098e-11, 'growth': 1587226 …
```

**2027-01-01T04:51:24Z** (+0:06:01) **CMD** (exit 0)

```
[wrote file submission/code/chain.py, 66 lines]
```

**2027-01-01T04:51:24Z** (+0:06:01) **CMD** (exit 0)

```
[wrote file submission/code/closed.py, 147 lines]
```

**2027-01-01T04:51:24Z** (+0:06:01) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; export PYTHONDONTWRITEBYTECODE=1; py=$PWD/files/python; cd …
date
```
→
```
3 1 0.5 13 0 {'joint': 0.024096301929853212, 'click': 0.02393262141871252} {'Z': 1.0137594278444144, 'timeout': 1.3664045809099584e-15, 'trials': 2.9592819732182236, 'negative': 0.0, 'clipped': 0.010663057141641903}
3 1 0.5 13 2 {'joint': 0.011060344841023396, 'click': 0.010455204644454055} {'Z': 0.9875608440411529, 'timeout': 4.054383611547759e-15, 'trials': 3.0377875126395493, 'negative': 0.0, 'clipped': 0.010663057141641903}
3 1 0.5 13 3 {'joint': 0.010782996340695364, 'click': 0.010133136661313174} {'Z': 0.9879302877684101, 'timeout': 3.993069063776946e-15, 'trials': 3.036651509871763, 'negative': 0.0, 'clipped': 0.010663057141641903}
4 4 2 46 0 {'joint': 0.06915248612479573, 'click': 0.05519714258825258} {'Z': 0.7966435092537416, 'timeout': 1.9657406225887453e-11, 'trials': 5.021066453762215, 'negative': 0.0, 'clipped': 0.0}
S4 {'joint': 0.06906941912242125, 'click': 0.05504675445054038} 1.0000000000000018
(8, 13)
4 4 2 46 2 {'joint': 0.02526101155633365, 'click': 0.02334481758242315} {'Z': 1.0171629634559824, 'timeout': 7.165037166368682e-15, 'trials': 3.9325065340653946, 'negative': 0.0, 'clipped': 0.0}
[… 11 lines omitted …]
8 8 0.5 20 0 {'joint': 0.13600952569622415, 'click': 0.13369698998308652} {'Z': 0.8862133813529911, 'timeout': 4.790800382783853e-12, 'trials': 9.027171297896665, 'negative': 0.0, 'clipped': 0.0}
8 8 0.5 20 2 {'joint': 0.05234912630239737, 'click': 0.0510894109133267} {'Z': 1.0036762275218711, 'timeout': 1.1888868994371134e-13, 'trials': 7.970697901006847, 'negative': 0.0, 'clipped': 0.0}
8 8 0.5 20 3 {'joint': 0.03542178355638566, 'click': 0.03429399876666031} {'Z': 0.9976807757510511, 'timeout': 1.4378909253744977e-13, 'trials': 8.018596924428532, 'negative': 0.0, 'clipped': 0.0}
12 6 0.5 18 0 {'joint': 0.21352495677261749, 'click': 0.20850959069069547} {'Z': 1.2417186787019405, 'timeout': 1.7801966414393511e-16, 'trials': 9.66402471495756, 'negative': 0.0, 'clipped': 0.00013837521372789003}
12 6 0.5 18 2 {'joint': 0.08279131676768632, 'click': 0.080950622066623} {'Z': 1.046681077358669, 'timeout': 6.934412441144858e-14, 'trials': 11.464810303327091, 'negative': 0.0010405726080057525, 'clipped': 0.0003995859 …
12 6 0.5 18 3 {'joint': 0.050360716327725125, 'click': 0.04798787185101106} {'Z': 0.9792293378084174, 'timeout': 5.323517537581819e-13, 'trials': 12.25453480269539, 'negative': 0.0025082695786342005, 'clipped': 0.0005112 …
Thu Dec 31 23:51:24 EST 2026
```

**2027-01-01T04:51:54Z** (+0:06:31) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; export PYTHONDONTWRITEBYTECODE=1; py=$PWD/files/python; cd …
date
```
→
```
0.5 0.5 0.1057 0.1914 0.0288 0.1763 2.2966 0.7034
0.5 1 0.0968 0.3809 0.0522 0.2966 4.5703 1.4297
0.375 1 0.2773 0.1518 0.1199 0.1736 1.8221 2.6779
0.25 0.5 0.3378 0.0451 0.0506 0.0637 0.5406 0.9594
0.25 2 0.4458 0.0738 0.2445 0.1176 0.8862 5.1138
0.4 1 0.2442 0.184 0.1119 0.1958 2.2076 2.5924
0.4 2 0.2169 0.3553 0.1924 0.3121 4.2634 5.3366
0.25 4 0.3783 0.1386 0.3885 0.1823 1.6636 10.3364
0.125 8 0.4989 0.0396 0.4605 0.0732 0.4747 11.5253
0.45 1 0.1734 0.2671 0.0875 0.2442 3.2055 2.1945
0.3 1 0.3703 0.0829 0.1295 0.1163 0.995 2.605
Thu Dec 31 23:51:54 EST 2026
```

**2027-01-01T04:53:07Z** (+0:07:44) **MSG**

> The 18-mode reference finished in about 17–19 seconds per circuit on one worker. The largest conservative error budget in those trials was \(2.5\times10^{-5}\) in \(\ell^1\). For the informative branch, I’ve derived a way to sum the retained rectangular harmonics with small matrices. It still sums over subsets of the clicks, so I’ll report that exponential cost explicitly.

**2027-01-01T04:54:01Z** (+0:08:38) **CMD** (exit 0)

```
[wrote file submission/code/rect.cpp, 176 lines]
```

**2027-01-01T04:54:02Z** (+0:08:39) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; export PYTHONDONTWRITEBYTECODE=1; py=$PWD/files/python; cd …
```
→
```
g++ -O3 -std=c++17 -Wall -Wextra -fPIC -ffp-contract=off -shared rect.cpp -o librect.so
Thu Dec 31 23:54:02 EST 2026
```

**2027-01-01T04:54:41Z** (+0:09:18) **CMD** (exit 0)

```
[wrote file submission/code/rect.py, 98 lines]
```

**2027-01-01T04:54:43Z** (+0:09:20) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; export PYTHONDONTWRITEBYTECODE=1; py=$PWD/files/python; cd …
$py - [inline script, 20 lines]
date
```
→
```
7 1 0.07510342635214329 max [[0. 0. 0. 0. 0. 0. 0.]
 [0. 0. 0. 0. 0. 0. 0.]
 [0. 0. 0. 0. 0. 0. 0.]] L1 [8.05348814e-16 8.05348814e-16 8.05348814e-16]
7 2 0.0748722879216075 max [[0. 0. 0. 0. 0. 0. 0.]
 [0. 0. 0. 0. 0. 0. 0.]
 [0. 0. 0. 0. 0. 0. 0.]] L1 [2.02702587e-15 2.02702587e-15 2.02702587e-15]
7 3 0.11744039226323366 max [[0.0000000e+00 1.7534179e-02 4.2689600e-03 2.2825070e-03 1.0131970e-03
[… 11 lines omitted …]
8 5 0.5851913373917341 max [[0.         0.00579569 0.00194448 0.00141639 0.00093052 0.00079381
  0.00054979]
 [0.         0.         0.00127768 0.00102553 0.00073064 0.00057202
  0.00036431]
 [0.         0.         0.00094833 0.00047076 0.00038643 0.0002986
  0.00028653]] L1 [0.26520652 0.12880392 0.05875833]
Thu Dec 31 23:54:43 EST 2026
```

**2027-01-01T04:55:43Z** (+0:10:20) **CMD** (exit 0)

```
[wrote file submission/code/field.py, 211 lines]
```

**2027-01-01T04:55:44Z** (+0:10:21) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; export PYTHONDONTWRITEBYTECODE=1; py=$PWD/files/python; cd …
date
```
→
```
0.5 0.5 0.10570028860626694 0.028799074811646452 0.02386438009525127 0.17627755570264825
{'fitted': 1, 'mismatch': 0.020818615156982245, 'v': 0.14102204456211861, 'nit': 3, 'residual': np.float64(8.173572254190646e-11), 'retry': 0, 'gap': np.float64(0.46389991089421634), 'xbar': 0.12597328715310976, 'at_nomi …
0.5 1 0.09677787169954434 0.05222390055172754 0.04293615055820288 0.29659898888065195
{'fitted': 1, 'mismatch': 0.05487367342819871, 'v': 0.23727919110452156, 'nit': 3, 'residual': np.float64(2.0900032429321044e-12), 'retry': 0, 'gap': np.float64(0.46389991089421634), 'xbar': 0.20796162016295106, 'at_nomi …
0.25 2 0.4458124333314426 0.2444987815957047 0.1862436022909777 0.11758359824390141
{'fitted': 1, 'mismatch': 0.3397383864014767, 'v': 0.14110031789268168, 'nit': 3, 'residual': np.float64(8.817952968747365e-11), 'retry': 0, 'gap': np.float64(0.24528654439827471), 'xbar': 0.1896573597163976, 'at_nominal …
0.25 4 0.3783016503286474 0.38850396934071973 0.31607175360142814 0.1823332042549346
{'fitted': 1, 'mismatch': 0.34284578264139576, 'v': 0.1763947180739045, 'nit': 7, 'residual': np.float64(2.4909159803952453e-16), 'retry': 0, 'gap': np.float64(0.24528654439827471), 'xbar': 0.24206874348429228, 'at_nomin …
0.25 0.5 0.33775269123317103 0.050641972496269894 0.03564293736193158 0.06369476726692946
{'fitted': 1, 'mismatch': 0.3403425911369229, 'v': 0.10869324680540045, 'nit': 4, 'residual': np.float64(3.0712735873509576e-16), 'retry': 0, 'gap': np.float64(0.24528654439827471), 'xbar': 0.22153488187570525, 'at_nomin …
0.375 1 0.2773391512260986 0.11991898326238404 0.08639339815353975 0.1736297983466747
{'fitted': 1, 'mismatch': 0.002736781739258287, 'v': 0.13890383867733977, 'nit': 3, 'residual': np.float64(3.874268048090065e-12), 'retry': 0, 'gap': np.float64(0.3366276347325361), 'xbar': 0.09097208303006395, 'at_nomin …
Thu Dec 31 23:55:44 EST 2026
```

**2027-01-01T04:56:21Z** (+0:10:58) **MSG**

> The spectral pilot, three nonlinear updates, and field solver are running. On small masks the nominal tilt can miss a nonzero root, so the solver also tries tilts derived from the observed leading singular value. I’ll track when it uses those alternatives and check the harmonic code against explicit Fock-space projections.

**2027-01-01T04:56:21Z** (+0:10:58) **CMD** (exit 0)

```
[wrote file submission/code/dense.py, 97 lines]
```

**2027-01-01T04:56:22Z** (+0:10:59) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; export PYTHONDONTWRITEBYTECODE=1; py=$PWD/files/python; cd …
date
```
→
```
3 2 (8, 1) [0.00115361 0.0011142  0.00112116 0.00112144] [0.00115361 0.0011142  0.00112116] 2.168404344971009e-19 6.071532165918825e-18
3 3 (8, 2) [0.00093202 0.00059509 0.0005907  0.00059341] [0.00093202 0.00059509 0.0005907 ] 7.589415207398531e-19 1.0842021724855044e-19
3 4 (8, 3) [0.00779222 0.00670205 0.00696221 0.00705082] [0.00779222 0.00670205 0.00696221] 2.0816681711721685e-17 7.979727989493313e-17
4 2 (8, 1) [0.02648616 0.02692708 0.02699592 0.0269952 ] [0.02648616 0.02692708 0.02699592] 3.469446951953614e-18 1.3877787807814457e-17
4 3 (8, 2) [0.06267493 0.06756551 0.06423263 0.06449678] [0.06267493 0.06756551 0.06423263] 6.938893903907228e-17 4.163336342344337e-17
4 4 (8, 3) [0.05465128 0.06006388 0.04610358 0.04860039] [0.05465128 0.06006388 0.04610358] 6.245004513516506e-17 1.3877787807814457e-17
5 2 (8, 1) [0.0134708  0.00815819 0.01037501 0.01048819] [0.0134708  0.00815819 0.01037501] 3.469446951953614e-18 3.8163916471489756e-17
5 3 (8, 2) [0.07702025 0.072934   0.07969743 0.07903004] [0.07702025 0.072934   0.07969743] 2.7755575615628914e-17 4.579669976578771e-16
5 4 (8, 3) [0.16563199 0.13587885 0.14667829 0.22249253] [0.16563199 0.13587885 0.14667829] 1.3877787807814457e-16 1.6653345369377348e-16
Thu Dec 31 23:56:22 EST 2026
```

**2027-01-01T04:56:45Z** (+0:11:22) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; export PYTHONDONTWRITEBYTECODE=1; py=$PWD/files/python; cd …
date
```
→
```
2 2.9 0.21 0.18 0.24 0.37
3 1.1 0.28 0.37 0.7 1.33
4 2.1 0.71 1.11 2.44 4.97
5 2.5 2.0 3.27 7.78 16.59
6 3.2 5.8 9.65 22.99 47.56
7 3.5 12.68 21.04 49.71 101.28
8 5.6 29.52 47.96 113.14 217.66
9 4.2 62.6 104.03 237.13 472.0
10 4.8 148.98 244.67 534.54 1025.54
11 6.5 0.0 512.58 1146.24 2199.69
12 0.7 0.01 1183.16 2606.02 4832.42
Thu Dec 31 23:56:45 EST 2026
```

**2027-01-01T04:57:14Z** (+0:11:51) **MSG**

> The new contraction agrees with independent dense Fock-space projections through degrees 0, 2, and 4 on nine small cases. The largest discrepancy was about \(1.4\times10^{-16}\). I’ll now use it to build the informative sampler and measure how much error comes from the degree and photon cutoffs.

**2027-01-01T04:57:28Z** (+0:12:05) **CMD** (exit 0)

```
[wrote file NOTES.md, 19 lines]
```
First lines of `NOTES.md` (19 lines):
```
# W7 running verdicts
| Module | Current status |
|---|---|
| C1,C7 reference | full mask marginal and joint coefficients implemented, SVD residual/error budget, tiny Fock + mp checks pass |
| C2,C3,P0,C10,S1,S4 | finite rational spin predictions, score (j=0,2,3), rejection + exact law, local propagation + path implemented |
| F5,F8,F9,F12,F14 | numerical full-read pilot, analytic Newton and adaptive tilt coded. No asymptotic claims |
| W4,W5,W9,W11 | W9 finite projection via exact series to degrees 0,2,4. Nine dense Fock/QR comparisons pass. Exponential in clicks |
| S2,P3, joint posterior | next |
| Asymptotic error, bit bounds | dependencies only, outside W7 |
## 2026-12-31 23:46 EST
Read paper coordinates and task. Local files only, no external searches or services.
Aim to compare *laws*, including finite caps, against a full joint subset reference.
```

**2027-01-01T04:57:39Z** (+0:12:16) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; export PYTHONDONTWRITEBYTECODE=1; py=$PWD/files/python; cd …
```
→
```
g++ (Ubuntu 11.4.0-1ubuntu1~22.04.5) 11.4.0
Copyright (C) 2021 Free Software Foundation, Inc.
This is free software; see the source for copying conditions.  There is NO
warranty; not even for MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
rm -f libseries.so librect.so
g++ -O3 -march=native -std=c++17 -Wall -Wextra -fPIC -ffp-contract=off -shared series.cpp -o libseries.so
g++ -O3 -march=native -std=c++17 -Wall -Wextra -fPIC -ffp-contract=off -shared rect.cpp -o librect.so
Thu Dec 31 23:57:39 EST 2026
```

**2027-01-01T04:58:26Z** (+0:13:03) **CMD** (exit 0)

```
[wrote file submission/code/informative.py, 124 lines]
```

**2027-01-01T04:59:29Z** (+0:14:06) **MSG**

> The first eight-mode runs show a clear degree effect. On one half-filled circuit at \(\nu=0.5\), joint TV fell from 0.093 at degree 0 to 0.017 at degree 2 and 0.0063 at degree 4. I’ll use a fixed grid of Haar seeds for the reported comparisons and keep those pilot runs separate.

**2027-01-01T04:59:29Z** (+0:14:06) **CMD** (exit 0)

```
[wrote file submission/code/bench.py, 204 lines]
```

**2027-01-01T04:59:30Z** (+0:14:07) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; export PYTHONDONTWRITEBYTECODE=1; py=$PWD/files/python; cd …
```
→
```
Thu Dec 31 23:59:29 EST 2026
[
  {
    "m": 6,
    "alpha": 0.5,
    "k": 3,
    "nu": 0.5,
[… 32 lines omitted …]
  },
  {
    "m": 6,
    "alpha": 0.5,
    "k": 3,
    "nu": 0.5,
    "rep": 0,
```

**2027-01-01T04:59:50Z** (+0:14:27) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; export PYTHONDONTWRITEBYTECODE=1; py=$PWD/files/python; cd …
$py - [inline script, 7 lines]
date
```
→
```
7 1.0842021724855044e-19 0.0003435030834739527 3.1563098692466844e-16
37 2.168404344971009e-19 0.0005569279221823096 3.8935098396111385e-16
95 1.478072492958754e-18 7.52258747778425e-06 1.9648458689564016e-13
142 1.9989977555201488e-19 2.8228468334147123e-05 7.0814956442465625e-15
362 4.811147140404426e-19 6.61952292854984e-05 7.268117645841313e-15
507 5.119837710119415e-18 9.039494280491699e-07 5.663854139681942e-12
Thu Dec 31 23:59:50 EST 2026
```

**2027-01-01T05:00:00Z** (+0:14:37) **MSG**

> The main informative grid is running on 14 workers. It covers three parameter points, five sizes through 14 modes, and six Haar draws per size. Each record includes joint and click TV, clipping losses, field-fit diagnostics, and the distance from the final chain law to stationarity.

**2027-01-01T05:00:00Z** (+0:14:37) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; export PYTHONDONTWRITEBYTECODE=1; py=$PWD/files/python; cd …
```
→
```
    604       6  0.1  3556 /usr/bin/bash -c export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSI …
    606       6  8.0 79624 files/python bench.py info --jobs 14
    607       6  101 70296 files/python bench.py info --jobs 14
    608       6 96.8 70360 files/python bench.py info --jobs 14
    609       6  101 70640 files/python bench.py info --jobs 14
    610       6 98.0 70680 files/python bench.py info --jobs 14
    611       6 98.8 69756 files/python bench.py info --jobs 14
[… 5 lines omitted …]
    617       6  101 70720 files/python bench.py info --jobs 14
    618       6  100 70716 files/python bench.py info --jobs 14
    619       6  100 70664 files/python bench.py info --jobs 14
    620       6  100 70668 files/python bench.py info --jobs 14
    624       0  0.0  3508 /usr/bin/bash -c export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSI …
    626       0  0.0  2064 grep -E bench.py|/files/python -$
Fri Jan  1 00:00:00 EST 2027
```

**2027-01-01T05:01:11Z** (+0:15:48) **CMD** (exit 0)

```
[wrote file submission/code/excursion.py, 189 lines]
```

**2027-01-01T05:01:11Z** (+0:15:48) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; tail -4 .tmp/{closed,info}.log; ps -U "$(id -un)" -o …
```
→
```
Fri Jan  1 00:01:11 EST 2027
tail: option used in invalid context -- 4
    573       02:45 99.4 python
    606       01:18  0.6 python
    607       01:18 95.5 python
    608       01:18 93.9 python
    609       01:18 99.1 python
[… 6 lines omitted …]
    616       01:18 99.0 python
    617       01:18 97.3 python
    618       01:18 98.6 python
    619       01:18 93.6 python
    620       01:18 98.7 python
    636       00:59  1.0 python
    637       00:58 99.5 python
```

**2027-01-01T05:02:23Z** (+0:17:00) **MSG**

> I’m adding a separate finite-bit example for the paper’s small-size fallback. It will use integer determinant coefficients and a fixed number of random bits, with an explicit TV budget for input rounding, the photon tail, and the final draw. I’ll keep its results separate from the projected samplers.

**2027-01-01T05:02:23Z** (+0:17:00) **CMD** (exit 0)

```
[wrote file submission/code/finite.py, 132 lines]
```

**2027-01-01T05:02:48Z** (+0:17:25) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; export PYTHONDONTWRITEBYTECODE=1; py=$PWD/files/python; cd …
```
→
```
6 3 0.1984394695609808 0.0001497574839490175 0.9824561403508771
1.0329362864039129 0.0 1.0000000000000004 {'joint': 0.09234509147422743, 'click': 0.09170072760860683} 8.486813538640459e-05
0.9915381768319604 -0.004068572550180051 0.9999999999999986 {'joint': 0.01084614267848742, 'click': 0.009564848944938021} 5.654358161592865e-05
0.999620538639888 -0.00015792574728790176 1.0000000000000002 {'joint': 0.003752427991334254, 'click': 0.0032057488327500087} 6.128965980666841e-05
8 4 1.3882004264742136 0.0003556368439770359 0.9635627530364372
0.9857002211845024 0.0 1.0 {'joint': 0.09252751128111389, 'click': 0.091266801796994} 7.859429550805909e-06
0.9967254335115769 -0.0002807723572362153 1.0000000000000004 {'joint': 0.016878833852112002, 'click': 0.016047916868220127} 4.8014595143621455e-06
[… 6 lines omitted …]
1.1899239078864954 0.0 1.0000000000000013 {'joint': 0.16416915210672814, 'click': 0.16216262827887737} 3.4960990206817867e-07
0.9875999736372136 -0.0018687065011462165 1.0000000000000016 {'joint': 0.030731457399542438, 'click': 0.029261852566172905} 1.0848702566333909e-07
0.9981872203417229 -0.0008145178046925652 1.0000000000000029 {'joint': 0.013459164693581086, 'click': 0.012636937541389701} 2.0932340906089143e-07
12 6 242.63537127617747 0.0013717421124828531 0.9804065638011267
1.2289803528767536 0.0 0.9999999999999991 {'joint': 0.17406818331032306, 'click': 0.17031568742342645} 1.9701060764629418e-08
0.9992802770814894 -0.0017454715186423669 0.9999999999999977 {'joint': 0.039220610641781874, 'click': 0.03743650476935439} 1.1405041754633084e-09
0.994667561587276 -0.0015042755245559417 0.999999999999999 {'joint': 0.020768387500424267, 'click': 0.01937178734840284} 1.6235118342772602e-09
```

**2027-01-01T05:02:55Z** (+0:17:32) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; export PYTHONDONTWRITEBYTECODE=1; py=$PWD/files/python; cd …
```
→
```
Fri Jan  1 00:02:51 EST 2027
[
  {
    "m": 6,
    "alpha": 0.5,
    "k": 3,
    "nu": 0.5,
[… 22 lines omitted …]
    "arrival_tv": 0.18506011087011162,
    "final_tv": 3.132173611973874e-05,
    "joint": 0.002618879280585581,
    "click": 0.0022975067807626893
  }
]
integer (0, 0) (32, 17) 1.793960109649636e-07
```

**2027-01-01T05:03:56Z** (+0:18:33) **MSG**

> The first six-mode excursion passed the finite-state check. Its arrival law was 0.185 TV from the fitted stationary law before the final 36 local steps and about \(3.1\times10^{-5}\) afterward. I’m also testing fresh random paths so the report can distinguish their output from results conditioned on one path.

**2027-01-01T05:05:01Z** (+0:19:38) **CMD** (exit 0)

```
[wrote file submission/code/fresh.py, 101 lines]
```

**2027-01-01T05:05:26Z** (+0:20:03) **MSG**

> For fresh paths, I can bound the effect of every possible arrival mask by propagating the top-layer kernel from every state. That leaves only the timeout probability to estimate from random trials. I’ll use an exact binomial-tail calculation for that confidence limit.

**2027-01-01T05:05:26Z** (+0:20:03) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; ps -p 742 -o pid,etime,pcpu; tail -n 2 .tmp/closed.l …
```
→
```
Fri Jan  1 00:05:26 EST 2027
    PID     ELAPSED %CPU
    742       01:36 99.2
closed 16 1.0 2.0 3 22.95
closed 16 0.5 2.0 3 17.58
[1 line(s) removed]
```

**2027-01-01T05:05:35Z** (+0:20:12) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; export PYTHONDONTWRITEBYTECODE=1; py=$PWD/files/python; cd …
```
→
```
tab 6 0.2643434051424265
adv 6 0.0036497581750154495 0.0006697021521744216
6 0 (0, 0, 42, 265, False) 0.6928610745817423
6 1 (0, 0, 1, 91, False) 0.2298785885795951
6 2 (4, 34, 49, 263, False) 0.2893889769911766
avg 0.404042880050838
tab 8 2.1502853725105524
[… 4 lines omitted …]
avg 2.9047649344429374
tab 10 25.318381193093956
adv 10 3.4550050981342793 3.084825367198864e-05
10 0 (0, 0, 75, 1021, False) 10.59630289580673
10 1 (0, 0, 196, 3244, False) 35.2268572403118
10 2 (0, 0, 130, 2379, False) 16.959542074240744
avg 20.927567403453093
```

**2027-01-01T05:05:35Z** (+0:20:12) **PATCH** apply_patch: submission/code/finite.py (update, +1/-1 lines); submission/code/common.py (update, +9/-0 lines); submission/code/reference.py (update, +1/-10 lines)

**2027-01-01T05:06:53Z** (+0:21:30) **CMD** (exit 0)

```
[wrote file submission/code/checks.py, 276 lines]
```

**2027-01-01T05:06:54Z** (+0:21:31) **CMD** (exit 1)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; export PYTHONDONTWRITEBYTECODE=1; py=$PWD/files/python; cd …
```
→
```
Fri Jan  1 00:06:53 EST 2027
Traceback (most recent call last):
  File "submission/code/checks.py", line 272, in <module>
    result = json.dumps(run(not opts.fast), indent=2)
                        ^^^^^^^^^^^^^^^^^^
  File "submission/code/checks.py", line 259, in run
    out = dict(references=references(rng), spin=spin_test(), rectangle=rectangle(rng),
[… 2 lines omitted …]
    q = independent(R, nu)
        ^^^^^^^^^^^^^^^^^^
  File "submission/code/reference.py", line 113, in independent
    vacuum = ((1+n)**2 - nu*(1+nu)*abs(np.diag(pair(R)))**2)**(-.5)
                                               ^^^^
NameError: name 'pair' is not defined
Fri Jan  1 00:06:54 EST 2027
```

**2027-01-01T05:06:58Z** (+0:21:35) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; cat .tmp/checks.log; date; tail -n 2 .tmp/closed.log; du - …
```
→
```
Traceback (most recent call last):
  File "submission/code/checks.py", line 272, in <module>
    result = json.dumps(run(not opts.fast), indent=2)
                        ^^^^^^^^^^^^^^^^^^
  File "submission/code/checks.py", line 259, in run
    out = dict(references=references(rng), spin=spin_test(), rectangle=rectangle(rng),
                          ^^^^^^^^^^^^^^^
[… 4 lines omitted …]
    vacuum = ((1+n)**2 - nu*(1+nu)*abs(np.diag(pair(R)))**2)**(-.5)
                                               ^^^^
NameError: name 'pair' is not defined
Fri Jan  1 00:06:58 EST 2027
closed 16 0.5 2.0 4 13.05
closed 16 0.5 4.0 4 24.17
44M	.
```

**2027-01-01T05:07:09Z** (+0:21:46) **MSG**

> The integer fallback runs on a small test case. I’m now checking every positive interval of random words against the sampler’s output, along with the closed score derivatives, spin predictions, and excursion transitions. The checks caught a missing import after I moved the subset inversion into shared code, and I’ve restored it.

**2027-01-01T05:07:29Z** (+0:22:06) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; export PYTHONDONTWRITEBYTECODE=1; py=$PWD/files/python; cd …
```
→
```
Fri Jan  1 00:07:03 EST 2027
{
  "references": {
    "fock_tv": 5.670784481849746e-16,
    "mp_tv": 1.3544395639775164e-15,
    "singleton": 1.457167719820518e-15,
    "markers": 6.394884621840902e-14,
[… 115 lines omitted …]
        4,
        1360
      ]
    }
  ]
}
Fri Jan  1 00:07:29 EST 2027
```

**2027-01-01T05:08:01Z** (+0:22:38) **PATCH** apply_patch: submission/code/rect.py (update, +6/-1 lines)

**2027-01-01T05:08:41Z** (+0:23:18) **CMD** (exit 0)

```
[wrote file submission/code/site_product.py, 139 lines]
```

**2027-01-01T05:08:45Z** (+0:23:22) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; export PYTHONDONTWRITEBYTECODE=1; py=$PWD/files/python; cd …
```
→
```
3 2 2 0.17083533201366663 5.551115123125783e-17 [[0.         0.11922111 0.05391206]
 [0.         0.14538964 0.05020021]
 [0.         0.14538964 0.05198929]] [[0.         0.11922111 0.05391206]
 [0.         0.14538964 0.05020021]
 [0.         0.14538964 0.05198929]]
3 3 2 0.1179048903286457 4.163336342344337e-17 [[0.         0.         0.06060075]
 [0.         0.         0.07652486]
[… 11 lines omitted …]
 [0.         0.         0.00818946]
 [0.         0.         0.0081917 ]]
3 4 3 2.9866871666163206 2.3592239273284576e-16 [[0.         0.         0.01535568 0.06734236]
 [0.         0.         0.02464711 0.10732443]
 [0.         0.         0.01704165 0.10245868]] [[0.         0.         0.01535568 0.06734236]
 [0.         0.         0.02464711 0.10732443]
 [0.         0.         0.01704165 0.10245868]]
```

**2027-01-01T05:09:14Z** (+0:23:51) **MSG**

> The independent checks passed. The exact integer examples now cover both branches through 12 modes, with TV budgets below \(2.5\times10^{-7}\). I also implemented a second informative weight calculation that multiplies site factors directly. It agrees with the subset method on the tiny cases tested and avoids enumerating subsets at fixed degree.

**2027-01-01T05:09:14Z** (+0:23:51) **PATCH** apply_patch: submission/code/informative.py (update, +19/-8 lines); submission/code/chain.py (update, +4/-2 lines); submission/code/excursion.py (update, +4/-4 lines)

**2027-01-01T05:09:37Z** (+0:24:14) **CMD** (exit 0)

```
[wrote file "$TMPDIR/probe", 0 lines]
$py -u - [inline script, 10 lines]
```
→
```
Fri Jan  1 00:09:22 EST 2027
closed 14 0.5 2.0 2 3.52
closed 14 0.5 4.0 2 7.87
closed 14 1.0 0.5 3 1.94
closed 14 1.0 2.0 3 4.63
comp 5.855859028175473 1.3010426069826053e-17
tv (64, 4) {'joint': 0.07052523476059526, 'click': 0.05417301471270701}
path (0, 0, 13, 139, False)
```

**2027-01-01T05:10:44Z** (+0:25:21) **MSG**

> The exact closed-branch test has a useful finite-size result. At \(\epsilon=\delta=1/64\), one two-photon sector alone makes the determinant test fail across the grid. The path test also fails its mixing budget. I’ll document why the paper would select fallback there and label the projected runs as experiments with those tests bypassed.

**2027-01-01T05:10:44Z** (+0:25:21) **CMD** (exit 0)

```
[wrote file submission/code/sample.py, 92 lines]
```

**2027-01-01T05:10:44Z** (+0:25:21) **CMD** (exit 0)

```
[wrote file submission/code/run.sh, 21 lines]
```

**2027-01-01T05:10:44Z** (+0:25:21) **CMD** (exit 0)

```
[wrote file submission/code/requirements.txt, 4 lines]
```

**2027-01-01T05:10:44Z** (+0:25:21) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; chmod +x submission/code/run.sh; cat submission/code/run.s …
```
→
```
#!/bin/bash
# Execute from any directory. Workers use one BLAS thread each.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
cd "$here"
root=$(cd ../.. && pwd)
if [[ -z "${PYTHON:-}" ]]; then
[… 10 lines omitted …]
export NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mkdir -p "$TMPDIR" "$XDG_CACHE_HOME" "$MPLCONFIGDIR"
make -s all
exec "$PYTHON" "$@"
Fri Jan  1 00:10:44 EST 2027
closed 4 0.5 2.0 5 0.0
closed 4 0.5 4.0 5 0.01
```

**2027-01-01T05:11:55Z** (+0:26:32) **MSG**

> The closed grid is complete. At 16 modes, mean joint TV over six circuits ranged from 0.068 to 0.220 for the determinant score and from 0.036 to 0.127 at degree 3. I’ll include the individual circuit results and a separate test of how the informative branch’s two count windows affect small systems.

**2027-01-01T05:12:14Z** (+0:26:51) **CMD** (exit 0)

```
[wrote file submission/code/calibrate.py, 67 lines]
```

**2027-01-01T05:12:14Z** (+0:26:51) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; tail -n 3 .tmp/reference18.log
```
→
```
Fri Jan  1 00:12:14 EST 2027
reference18 18 1.0 0.5 0 31.16
reference18 18 0.5 4.0 0 29.91
reference18 18 0.25 0.5 0 29.16
```

**2027-01-01T05:13:06Z** (+0:27:43) **CMD** (exit 0)

```
[wrote file submission/code/windows.py, 189 lines]
```

**2027-01-01T05:14:03Z** (+0:28:40) **MSG**

> I’ve added a tiny Fock-space experiment that applies the two count windows before detection, as the paper specifies. It compares open windows, the matched-count window alone, and both windows together. This will show how much a concrete cutoff can change the weights at these sizes.

**2027-01-01T05:14:03Z** (+0:28:40) **CMD** (exit 0)

```
[wrote file submission/code/timing.py, 92 lines]
```

**2027-01-01T05:14:17Z** (+0:28:54) **CMD** (exit 0)

```
[appended to file NOTES.md, 5 lines]
date; tail -n 2 .tmp/reference18.log; tail -n 2 .tmp/excursion.log
```
First lines of `NOTES.md` (5 lines):
```
## 2027-01-01 00:14 EST
The closed grid is done. Six circuits per m=4,6,...,16 at (1,.5),(1,2),(.5,2),(.5,4). Aggregate mean joint TV at m=16 for degrees 0 and 3 respectively .19714/.10411, .06793/.03630, .21995/.12712, .17623/.10511. Largest c
Compute sessions as of 00:14: info 14 workers, 78792; closed/reference18/path sequential 1 worker, 76771; fixed-path excursion 1 worker, 37598. Logs in .tmp/{info,closed,reference18,path,excursion}.log and resumable chec
```
→
```
Fri Jan  1 00:14:17 EST 2027
reference18 18 0.25 0.5 1 27.88
reference18 18 1.0 0.5 2 29.56
```

**2027-01-01T05:14:54Z** (+0:29:31) **CMD** (exit 0)

```
[wrote file submission/code/extra.py, 110 lines]
```

**2027-01-01T05:15:26Z** (+0:30:03) **MSG**

> The closed runs now include all 168 circuit and parameter combinations. The largest reference error budget there is \(8.9\times10^{-7}\) in \(\ell^1\). I’m adding higher-precision spot checks at large photon totals, where the projected score combines terms that can nearly cancel.

**2027-01-01T05:16:40Z** (+0:31:17) **CMD** (exit 0)

```
[wrote file submission/writeup.tex, 205 lines]
```

**2027-01-01T05:17:43Z** (+0:32:20) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; export PYTHONDONTWRITEBYTECODE=1; py=$PWD/files/python; cd …
```
→
```
Fri Jan  1 00:00:12 EST 2027
closed 4 0.5 4.0 5 0.01
Fri Jan  1 00:10:33 EST 2027
reference18 18 0.25 0.5 3 29.07
Fri Jan  1 00:16:27 EST 2027
path 4 0.5 2.0 5 0.05
Fri Jan  1 00:17:43 EST 2027
```

**2027-01-01T05:17:55Z** (+0:32:32) **MSG**

> The 18-mode sweep finished on 12 circuits. The largest total-sector mass discrepancy was \(7.4\times10^{-14}\), and the largest conservative \(\ell^1\) error budget was \(2.9\times10^{-5}\). I’ll report both because matching the total mass alone can hide errors across individual masks.

**2027-01-01T05:17:55Z** (+0:32:32) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 183 lines]
```

**2027-01-01T05:18:00Z** (+0:32:37) **CMD** (exit 1)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; export PYTHONDONTWRITEBYTECODE=1; py=$PWD/files/python; cd …
```
→
```
Fri Jan  1 00:17:59 EST 2027
Traceback (most recent call last):
  File "submission/code/windows.py", line 183, in <module>
    write(args.data/"w1.csv", w1_example())
                              ^^^^^^^^^^^^
  File "submission/code/windows.py", line 168, in w1_example
    target = exact(R, .5, 2)[1][3]
             ^^^^^^^^^^^^^^^
  File "submission/code/reference.py", line 97, in exact
    assert max(total_error, mass_error, raw_negative) < 1.e-6
           ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
AssertionError
```

**2027-01-01T05:18:04Z** (+0:32:41) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; tail -n 5 .tmp/windows.log; ls -lh submission/data;  …
```
→
```
Fri Jan  1 00:18:04 EST 2027
             ^^^^^^^^^^^^^^^
  File "submission/code/reference.py", line 97, in exact
    assert max(total_error, mass_error, raw_negative) < 1.e-6
           ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
AssertionError
total 157K
-rw-r--r-- 1 3.0K Jan  1 00:07 checks.json
-rw-r--r-- 1 209K Jan  1 00:10 closed.csv
-rw-r--r-- 1 68K Jan  1 00:17 path.csv
-rw-r--r-- 1 3.3K Jan  1 00:16 reference18.csv
m,alpha,k,nu,rep,N,reference_s,impossible,total_error,mass_error,tail,growth,singular_bound,ref_l1,ref_negative,independent,c1_click,c1_joint,score_tables_s,degree,Z,timeout,trials,negative,clipped,direct,start_timeout,p …
excursion 10 0.5 0.5 0 291.22
```

**2027-01-01T05:18:13Z** (+0:32:50) **PATCH** apply_patch: submission/code/reference.py (update, +4/-2 lines)

**2027-01-01T05:18:21Z** (+0:32:58) **MSG**

> A low-cutoff test exposed a reference bug. When the maximum retained photon number was smaller than the click count, the infeasible-sector filter could also erase the unrestricted marginal. I’ve fixed the column range. The main grids all retained enough photons to avoid that case, and I’ll add a regression test for it.

**2027-01-01T05:18:21Z** (+0:32:58) **PATCH** apply_patch: submission/code/checks.py (update, +2/-0 lines)

**2027-01-01T05:19:15Z** (+0:33:52) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; export PYTHONDONTWRITEBYTECODE=1; py=$PWD/files/python; cd …
```
→
```
Fri Jan  1 00:18:13 EST 2027
Fri Jan  1 00:18:28 EST 2027
Fri Jan  1 00:18:39 EST 2027
Fri Jan  1 00:19:15 EST 2027
  "site_warm_tv": {
    "joint": 0.07052523476059526,
    "click": 0.05417301471270701
[… 2 lines omitted …]
    0,
    0,
    13,
    139,
    false
  ]
}
```

**2027-01-01T05:19:33Z** (+0:34:10) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 213 lines]
```

**2027-01-01T05:20:43Z** (+0:35:20) **MSG**

> The corrected reference passed the low-cutoff test. The closed scores also agreed with 70-digit calculations on four stress cases through 280 photons, with the largest scaled discrepancy below \(1.6\times10^{-14}\). The two-window runs are complete, and I’m checking the command-line samplers before timing them.

**2027-01-01T05:21:45Z** (+0:36:22) **MSG**

> The site-product backend matched the subset backend across a complete six-mode table to \(1.3\times10^{-17}\) in the largest entrywise difference. I’m documenting the coefficient identity and its cost, including where the fixed-degree implementation stops short of the paper’s growing-degree argument.

**2027-01-01T05:21:45Z** (+0:36:22) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 166 lines]
```

**2027-01-01T05:22:41Z** (+0:37:18) **MSG**

> The window diagnostic shows why the finite choices matter. At eight modes, \(k=4,\nu=0.5\), with at most four photons retained, mean joint TV rose from 0.113 with open windows to 0.174 with both gates. I’ll report this as a small-size sensitivity result. It doesn’t test the asymptotic window bounds.

**2027-01-01T05:22:41Z** (+0:37:18) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 118 lines]
```

**2027-01-01T05:23:11Z** (+0:37:48) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; tail -n 2 .tmp/timing.log; tail -n 3 .tmp/excursion. …
```
→
```
Fri Jan  1 00:23:11 EST 2027
warm 12 0.5 0.5 4 0 17.70963
warm 14 0.5 0.5 4 0 25.896807
excursion 10 0.5 0.5 0 291.22
excursion 10 0.375 1.0 0 222.87
excursion 10 0.25 1.0 0 168.01
[{"m": 10, "alpha": 0.5, "k": 5, "nu": 0.5, "rep": 0, "N": 8, "reference_s": 0.06665611173957586, "impossible": 1.5512524022671692e-13, "total_error": 1.285450106852193e-15, "mass_error": 6.659711844492211e-16, "tail": 0 …
```

**2027-01-01T05:24:34Z** (+0:39:11) **MSG**

> The first 10-mode excursion results are in. On one half-filled circuit, the fixed path needed about 108 attempts on average. The final local steps reduced the arrival law’s distance to stationarity from 0.205 to \(2.2\times10^{-6}\). I’ll keep this mixing measurement separate from the remaining error against the physical law.

**2027-01-01T05:24:35Z** (+0:39:12) **CMD** (exit 0)

```
[wrote file submission/code/figures.py, 267 lines]
```

**2027-01-01T05:25:39Z** (+0:40:16) **MSG**

> I’m preparing separate plots for sampling time and the cost of enumerating output laws. The distinction is substantial. A single online draw visits only the masks its proposals or chain request, while exact TV requires a full table in these experiments.

**2027-01-01T05:25:40Z** (+0:40:17) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 153 lines]
```

**2027-01-01T05:26:10Z** (+0:40:47) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 78 lines]
```

**2027-01-01T05:28:15Z** (+0:42:52) **CMD** (exit 0)

```
[wrote file submission/code/tables.py, 142 lines]
```

**2027-01-01T05:28:16Z** (+0:42:53) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; tail -n 3 .tmp/timing.log; tail -n 2 .tmp/excursion. …
```
→
```
Fri Jan  1 00:28:16 EST 2027
warm 14 0.5 0.5 4 0 25.896807
warm 16 0.5 0.5 4 0 133.44852
warm 18 0.5 0.5 4 0 88.67808
excursion 10 0.25 1.0 0 168.01
excursion 10 0.5 0.5 1 283.0
```

**2027-01-01T05:28:21Z** (+0:42:58) **MSG**

> The control runs are complete. The spin experiment used 32,768 Haar frames per sector. Every nonzero prediction was within 2.13 empirical standard errors of the measured squared error. The exact rank-one checks remain separate, so the Monte Carlo comparison carries no proof claim.

**2027-01-01T05:28:38Z** (+0:43:15) **PATCH** apply_patch: submission/code/informative.py (update, +5/-3 lines)

**2027-01-01T05:28:38Z** (+0:43:15) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; sed -i 's/| S2,P3, joint posterior | next |/| S2,P3, joint …
[appended to file NOTES.md, 3 lines]
 date
```
First lines of `NOTES.md` (3 lines):
```
## 00:28 EST
All small tests incl. finite fallback pass. 18-mode reference grid, closed path, W1, W2 gates, stress checks and calibration done. Corrected zeroing of marginal column at photon cutoffs below h-1, after an assertion trig
```
→
```
Fri Jan  1 00:28:38 EST 2027
[1 line(s) removed]
```

**2027-01-01T05:29:44Z** (+0:44:21) **CMD** (exit 0)

```
[wrote file submission/code/README.md, 98 lines]
```
First lines of `submission/code/README.md` (98 lines):
```
# W7 numerical experiment
This directory contains two runnable projected samplers, an integer fallback, independent reference calculations, and the scripts for the numerical appendix. All computations are local. The scripts never read the paper o
## Quick start
Use a 64-bit Linux system, GNU make, g++ with C++17, and Python 3.12. The tested Python versions are in `requirements.txt`. The wrapper selects `../../files/python` in the supplied workspace. Elsewhere set `PYTHON` to th
~~~bash
./run.sh checks.py --fast
./run.sh sample.py --method reject --m 12 --alpha 1 --nu 2 --degree 3 --count 4
./run.sh sample.py --method path --m 6 --alpha 1/2 --nu 2
./run.sh sample.py --method fresh --m 6 --alpha 1/2 --nu 1/2
./run.sh sample.py --method warm --m 8 --alpha 3/8 --nu 1 --count 3
./run.sh sample.py --method integer --m 8 --alpha 1/2 --nu 4 --count 3
~~~
```

**2027-01-01T05:30:19Z** (+0:44:56) **MSG**

> The first 14-mode informative tables have finished. On one quarter-filled circuit at \(\nu=1\), degree 4 gave joint TV 0.0244, including a 0.0107 photon tail. The chain was already within \(4.2\times10^{-8}\) of its own stationary law. Here the weight approximation and cutoff matter much more than extra mixing.

**2027-01-01T05:30:19Z** (+0:44:56) **CMD** (exit 0)

```
[wrote file submission/paper_changes.md, 62 lines]
```

**2027-01-01T05:31:50Z** (+0:46:27) **CMD** (exit 0)

```
[wrote file submission/verdicts.md, 82 lines]
```

**2027-01-01T05:31:58Z** (+0:46:35) **MSG**

> I’ve mapped the code and checks to the paper’s labels in `verdicts.md`. The ledger distinguishes finite formulas that were checked, numerical substitutions such as the adaptive tilt, and proof-only dependencies such as T7 and the W8 certificate.

**2027-01-01T05:32:37Z** (+0:47:14) **CMD** (exit 0)

```
[wrote file submission/report.md, 26 lines]
```
First lines of `submission/report.md` (26 lines):
```
# W7 — numerical demonstration of the joint samplers
**Verdict — airtight within the finite W7 scope.** Both branches produce actual photon totals and masks from the circuit and sampler coins. There is an independent small-system reference, a separate finite-bit sampler wi
## Main findings
* The exact reference uses positive determinant coefficients and Möbius inversion for the joint law, plus the untruncated vacuum determinants for click TV. It handles all 262,144 masks at 18 modes. At that size the maxim
* The closed sampler draws the correct C1 proposals, evaluates the determinant and optionally its degree-two or degree-three harmonic correction, clips, and uses finite attempts with vacuum timeout. On six circuits at ea
* At ε = δ = 1/64 the paper's conservative closed tests select enumeration throughout this grid. A single sector proves failure of the first budget and a single mixing term proves failure of the second. Those tests were 
* The informative implementation uses a full-read spectral pilot, nonlinear iterations, a real-Jacobian field fit and count-mismatch selection. The fit chooses the matched subspace. Ordered residual-count interference is
* The two smooth gates are separately exercised on premeasurement Fock amplitudes. At eight modes with four active inputs and ν = 0.5, a four-photon diagnostic gave mean joint TV 0.113 with open windows, 0.163 with only 
## What the computation establishes
The reference, proposal, harmonic score and sampling laws are independently testable. There is no histogram-bias correction hidden in the primary TV numbers. Exact summation of the implemented laws is used where possible
The pilot and inverse use binary64, a small deterministic set of tilt candidates and explicit numerical fallbacks. The main informative tables use all split counts through eight pairs, with the two internal windows open.
The direct comparisons are descriptive at the chosen sizes. Rank at most two exhausts the active matched space, so particularly small errors there give little information about residual harmonics. Rounding k changes the 
```

**2027-01-01T05:32:38Z** (+0:47:15) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; sed -i 's/rank-one exception; no approximation/rank-one ex …
python3 - [inline script, 8 lines]
date; tail -n2 .tmp/timing.log; tail -n 3 .tmp/info.log
```
→
```
66
Fri Jan  1 00:32:38 EST 2027
warm 16 0.5 0.5 4 0 133.44852
warm 18 0.5 0.5 4 0 88.67808
info 14 0.25 1.0 2 1791.25
info 14 0.25 1.0 3 1825.08
info 14 0.25 1.0 1 1846.4
[1 line(s) removed]
```

**2027-01-01T05:34:12Z** (+0:48:49) **CMD** (exit 0)

```
date; ls -l submission; head submission/result.json; tail -n3 .tmp/{info,timing,excursion}.log; cat progress.md; wc -l submission/writeup.tex; cat NOTES.md
```
→
```
Fri Jan  1 00:34:12 EST 2027
total 112
drwxr-xr-x 2 33 Jan  1 00:29 code
drwxr-xr-x 2 10 Jan  1 00:19 data
drwxr-xr-x 2 2 Dec 31 23:46 figures
-rw-r--r-- 1 3872 Jan  1 00:30 paper_changes.md
-rw-r--r-- 1 6259 Jan  1 00:32 report.md
[… 44 lines omitted …]
18-mode full reference in about 17-19 s/core incl. long-double SVD residuals for N=24.
Analytic insight for informative: on E residual pair Z and matched M realified as antilinear, C=realified P_E, T subset clicks. z contracts residual bra-ket independently, w contracts measurement, t marks external measur …
## 2027-01-01 00:14 EST
The closed grid is done. Six circuits per m=4,6,...,16 at (1,.5),(1,2),(.5,2),(.5,4). Aggregate mean joint TV at m=16 for degrees 0 and 3 respectively .19714/.10411, .06793/.03630, .21995/.12712, .17623/.10511. Largest c …
Compute sessions as of 00:14: info 14 workers, 78792; closed/reference18/path sequential 1 worker, 76771; fixed-path excursion 1 worker, 37598. Logs in .tmp/{info,closed,reference18,path,excursion}.log and resumable chec …
## 00:28 EST
All small tests incl. finite fallback pass. 18-mode reference grid, closed path, W1, W2 gates, stress checks and calibration done. Corrected zeroing of marginal column at photon cutoffs below h-1, after an assertion trig …
```

**2027-01-01T05:34:20Z** (+0:48:57) **CMD** (exit 0)

```
[appended to file progress.md, 2 lines]
cat submission/code/fresh.py submission/code/timing.py; cat submission/report.md; cat submission/code/README.md
```
→
```
"""Finite-sample intervals for the default fresh-path P3 implementation.
Only the probability of exhaustion is estimated statistically. The effect
of every possible successful arrival is bounded by enumerating all starting
states at the top with a matrix power. The interval is for each circuit.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
[… 249 lines omitted …]
In the CSVs `N` counts pairs. `negative` is removed estimator mass and `ref_negative` is reference mass found below zero before cleaning. `ref_l1` is the numerical reference allowance. `eligible`, `fitted`, `nominal`, `a …
## Code map
* `common.py` has mask indices, Haar QR, the Möbius transform, C1 tables and joint error accounting. `reference.py` supplies the independent reference and marginal baseline. `finite.py` uses integer matrices and the exac …
* `spin.py` covers the rational occupation and spin systems. `series.cpp` with `native.py` computes the positive series and marker derivatives. `closed.py` contains the proposal and path samplers.
* `field.py` implements the scalar curve, real spectral initialization, nonlinear pilot, Newton steps and tilt trials. `rect.py`, `rect.cpp`, `site_product.py` and `dense.py` implement the matched split, two contractions …
* `chain.py` contains horizontal draws and a matrix-free propagator. `excursion.py` contains the S2 bridge, actual P3 moves and an independent sparse killed-chain propagation. `fresh.py` estimates the remaining timeout c …
* `sample.py` generates samples without the reference oracle. No sampler reads archived output data. No online call uses the target law to select a direction or tune its degree.
```

**2027-01-01T05:34:24Z** (+0:49:01) **MSG**

> The closed-branch grid and 18-mode reference runs are complete. The conservative closed-branch tests select enumeration at the trial budgets, so I’m reporting the projected sampler’s errors separately from the finite fallback guarantee. The informative runs are still collecting circuit-level results.

**2027-01-01T05:34:35Z** (+0:49:12) **PATCH** apply_patch: submission/code/fresh.py (update, +19/-2 lines)

**2027-01-01T05:34:35Z** (+0:49:12) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; cat submission/code/{run.sh,Makefile}; cat submission/pape …
```
→
```
#!/bin/bash
# Execute from any directory. Workers use one BLAS thread each.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
cd "$here"
root=$(cd ../.. && pwd)
if [[ -z "${PYTHON:-}" ]]; then
[… 99 lines omitted …]
    619  57       34:42 00:34:26 99.2 76812 python
    620  55       34:42 00:34:24 99.1 78000 python
    916   8       24:55 00:00:00  0.0 79736 python
    917  47       24:54 00:24:50 99.7 68300 python
   1264  47       14:21 00:00:00  0.0 79960 python
   1270  23       14:20 00:14:12 99.1 68224 python
.tmp
```

**2027-01-01T05:34:40Z** (+0:49:17) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; taskset -pc $$; cat /proc/self/status | grep Cpus; ls -lah …
```
→
```
pid 1670's current affinity list: 8-10,15,22-25,40-42,47,54-57
Cpus_allowed:	03c08700,03c08700
Cpus_allowed_list:	8-10,15,22-25,40-42,47,54-57
total 94K
drwxr-xr-x 6 17 Jan  1 00:20 .
drwxr-xr-x 8 12 Jan  1 00:28 ..
drwxr-xr-x 2 2 Dec 31 23:46 build
[… 366 lines omitted …]
    out = conditional((1-timeout)*mixed, top.table())
    out[0, 0] += timeout
    assert abs(out.sum()-1) < 1.e-9
    return out, dict(success=p, timeout=timeout, attempts=(1-timeout)/p,
                     mean_steps=total, max_horizon=horizon, survivor=worst,
                     propagation_error=remain*attempts, arrival_tv=tv(initial, w/w.sum()),
                     final_tv=tv(mixed, w/w.sum()))
```

**2027-01-01T05:35:01Z** (+0:49:38) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; pdflatex --version | head; kpsewhich article.cls; kpsewhic …
```
→
```
pdfTeX 3.141592653-2.6-1.40.25 (TeX Live 2023)
kpathsea version 6.3.5
Copyright 2023 Han The Thanh (pdfTeX) et al.
There is NO warranty.  Redistribution of this software is
covered by the terms of both the pdfTeX copyright and
the Lesser GNU General Public License.
For more information about these matters, see the file
[… 28 lines omitted …]
  \let\savedBibInput\@input@
  \let\@input@\@gobble
\fi
\bibliography{refs}
\ifdefined\savedBibInput\let\@input@\savedBibInput\fi
\makeatother
\end{document}
```

**2027-01-01T05:35:07Z** (+0:49:44) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; ps -o pid,pcpu,ni,etime,comm -u "$(id -un)" |tail -n …
```
→
```
Fri Jan  1 00:35:06 EST 2027
    613 99.2   0       35:13 python
    614 98.8   0       35:13 python
    615 99.6   0       35:13 python
    616 99.2   0       35:13 python
    617 97.9   0       35:13 python
    618 98.6   0       35:13 python
[… 51 lines omitted …]
52M	<path>
6ffe055852f8faf66c0acbe1a7fb27f87b869a90bad1204f3bf4d9683f597c7c.txt
article.cls 20144 988fb3e599df7e5b545e4253829dab11f0c7bd7827b79d32c2aaadfb52db6f6c
geometry.sty 41601 d5d36ad74051ad36288242b51438e2d9a5db2bd6c063b9b5704d0931fbc9f439
booktabs.sty 6078 3fe694a5406f84847143e56ba1841385364277cfe7694a9f4bc0072ca8656abc
microtype.sty 90503 ba8d47ade005b92c484f131f52a1e158fc0acfc86f6708f7c726f6bbce35c90c
revtex4-2.cls 202588 84c4c6023dce9f2093ed34eccaf5a32d8682aa7acdb71bb19857dfbfef5ab993
```

**2027-01-01T05:35:31Z** (+0:50:08) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; cd submission/code && nice -n 12 ./run.sh figures.py close …
```

**2027-01-01T05:35:36Z** (+0:50:13) **IMG** .tmp/closed.png

**2027-01-01T05:35:36Z** (+0:50:13) **IMG** .tmp/controls.png

**2027-01-01T05:35:52Z** (+0:50:29) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; mkdir -p .tmp/texhome .tmp/texconfig .tmp/build .tmp/testd …
```
→
```
total 298
-rw-r--r-- 1 35151 Jan  1 00:35 closed.pdf
-rw-r--r-- 1 248554 Jan  1 00:35 closed.png
Fri Jan  1 00:35:18 EST 2027
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "writeup.out" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/build/writeup.out` (2.57 KiB)
note: Writing `.tmp/build/writeup.log` (14.73 KiB)
note: Writing `.tmp/build/writeup.aux` (6.98 KiB)
note: Writing `.tmp/build/writeup.pdf` (171.95 KiB)
```

**2027-01-01T05:36:05Z** (+0:50:42) **MSG**

> I’ve checked the first two figures and found a useful finite-size effect. At eight modes, applying both count windows raised mean joint TV from 0.113 to 0.174 in the four-photon test. I’ll also run those windows inside the excursion sampler so the comparison includes the sampling steps.

**2027-01-01T05:36:17Z** (+0:50:54) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; cd submission/code; python3 - [inline script, 30 lines]
grep -nE 'warning|Overfull|Undefined' ../..//.tmp/build/writeup.log |tail
```
→
```
200:Package: infwarerr 2019/12/03 v1.5 Providing info/warning/error messages (HO)
```

**2027-01-01T05:36:33Z** (+0:51:10) **PATCH** apply_patch: submission/code/sample.py (update, +8/-3 lines); submission/code/informative.py (update, +15/-4 lines)

**2027-01-01T05:36:51Z** (+0:51:28) **CMD** (exit 0)

```
[wrote file submission/code/gated_p3.py, 63 lines]
```

**2027-01-01T05:37:31Z** (+0:52:08) **PATCH** apply_patch: submission/writeup.tex (update, +9/-4 lines)

**2027-01-01T05:37:44Z** (+0:52:21) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; python3 - [inline script, 13 lines]
tail -n3 .tmp/smokes.log |cut -c1-150; date
```
→
```
closed 504 ['m', 'alpha', 'k', 'nu', 'rep', 'N', 'reference_s', 'impossible', 'total_error', 'mass_error', 'tail', 'growth', 'singular_bound', 'ref_l1', 'ref_negative', 'independent', 'c1_click', 'c1_joint', 'score_table …
ref_l1 8.898439182802186e-07
tail 9.70533070685127e-11
ref_negative 7.848872973507104e-12
timeout 2.268631800093249e-09
1.0 0.5 0 joint 0.197137 click 0.191096 c1_joint 0.289 independent 0.331629 tail 8.74934e-11
1.0 0.5 1 joint 0.132146 click 0.127454 c1_joint 0.289 independent 0.331629 tail 8.74934e-11
[… 27 lines omitted …]
1.0 0.5 0 c1_joint 0.283383 independent 0.31846 tail 7.51988e-07
0.5 4.0 0 c1_joint 0.501771 independent 0.316212 tail 0.218415
0.25 0.5 0 c1_joint 0.261264 independent 0.480497 tail 6.6881e-11
Fri Jan  1 00:36:56 EST 2027
(6, 0.5, 0.5, 0) 171 2 1.08
{'m': 6, 'alpha': 0.5, 'k': 3, 'nu': 0.5, 'rep': 0, 'N': 8, 'attempts': 171, 'hits': 2, 'requested': 2, 'steps': 616, 'success_lower': 0.0002622604370
Fri Jan  1 00:37:44 EST 2027
```

**2027-01-01T05:38:00Z** (+0:52:37) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; cd submission/code; (set -e; date; nice -n 8 ./run.sh fres …
```
→
```
    "Z": 0.9944812717235325,
    "chain_s": 0.00630082655698061,
    "negative": 0.00010233026216560538,
    "pre_l1": 0.023945395051173022,
    "mixing": 7.391877903494947e-07,
    "stat_click": 0.013355137019038892,
    "stat_joint": 0.01417675870486034,
    "joint": 0.01417699592301749,
    "click": 0.013355386697838739
  }
]
Fri Jan  1 00:38:00 EST 2027
```

**2027-01-01T05:38:15Z** (+0:52:52) **PATCH** apply_patch: submission/code/gates.py (update, +23/-1 lines); submission/code/informative.py (update, +3/-3 lines)

**2027-01-01T05:38:23Z** (+0:53:00) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; cd submission/code; python3 - [inline script, 6 lines]
grep ^'def' gates.py; wc -l "$TMPDIR"/{timing,excursion,info}.log; date; sed -i 's/L_j={1\\over G_N}/L_j=\\frac{1}{G_N}/' ../writeup.tex
```
→
```
def regular(active, inactive, parts, diag):
def taper(x):
def apply_columns(V, occ, v, n):
def gated(ix, R, a, b, param, parts, n, eps3=.25, epsL=.375, degree=4):
  28 .tmp/timing.log
   7 .tmp/excursion.log
   4 .tmp/info.log
  39 total
Fri Jan  1 00:38:23 EST 2027
```

**2027-01-01T05:38:37Z** (+0:53:14) **MSG**

> The first six-mode excursion test with both gates completed. Its joint TV rose from 0.071 with open windows to 0.147 with both gates. I’ve added a runnable `--backend gates` option and will check the paired comparison on the remaining circuits.

**2027-01-01T05:38:57Z** (+0:53:34) **CMD** (exit 0)

```
[wrote file .tmp/run_queue.py, 82 lines]
```

**2027-01-01T05:39:09Z** (+0:53:46) **CMD** (exit 0)

```
[wrote file submission/code/build.sh, 27 lines]
```

**2027-01-01T05:39:10Z** (+0:53:47) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; chmod +x submission/code/build.sh; date; tail -n2 .tmp/que …
```
→
```
Fri Jan  1 00:39:09 EST 2027
waiting for capacity Fri Jan  1 00:38:59 2027 92
info 14 0.25 1.0 0 1788.71
info 14 0.25 1.0 2 1791.25
LANG=en_US.UTF-8
```

**2027-01-01T05:40:09Z** (+0:54:46) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 222 lines]
```

**2027-01-01T05:40:14Z** (+0:54:51) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; tail -n3 .tmp/{info,excursion,queue,timing}.log; gre …
```
→
```
Fri Jan  1 00:40:13 EST 2027
==> .tmp/info.log <==
info 14 0.25 1.0 2 1791.25
info 14 0.25 1.0 3 1825.08
info 14 0.25 1.0 1 1846.4
==> .tmp/excursion.log <==
excursion 10 0.375 1.0 1 222.23
[… 4 lines omitted …]
==> .tmp/timing.log <==
warm 16 0.5 0.5 4 0 133.44852
warm 18 0.5 0.5 4 0 88.67808
warm 20 0.5 0.5 4 0 490.079017
model name	: AMD EPYC 7302 16-Core Processor
55M	.tmp
{"method": "warm", "m": 20, "alpha": 0.5, "nu": 0.5, "k": 10, "rep": 0, "degree": 4, "N": 8, "samples": 1, "attempts": 0, "steps": 400, "cache_entries": 4198, "timeouts": 0, "seconds": 490.0790166584775, "cpu_s": 485.709 …
```

**2027-01-01T05:40:23Z** (+0:55:00) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; cat submission/code/calibrate.py; cat submission/data/{cal …
date
```
→
```
"""C2/C3/P0 second moments compared with a direct Haar Monte Carlo."""
from itertools import combinations
from math import comb, factorial, sqrt
from pathlib import Path
from fractions import Fraction as F
from time import perf_counter
import argparse
[… 71 lines omitted …]
shift,v,cap,reference,weight,error
0.0,0.1109470897350426,2,0.013664805542852102,0.0037247383426189016,0.0099400672002332
0.0,0.1109470897350426,4,0.013664805542852102,0.008440361977430491,0.005224443565421611
0.0,0.1109470897350426,8,0.013664805542852102,0.013184424170295845,0.0004803813725562569
0.0,0.1109470897350426,16,0.013664805542852102,0.013664274826645633,5.307162064694532e-07
dict_keys(['closed_mp', 'harmonic_extended', 'site_max', 'site_full', 'site_warm_tv', 'site_draw'])
Fri Jan  1 00:40:23 EST 2027
```

**2027-01-01T05:41:13Z** (+0:55:50) **CMD** (exit 0)

```
[wrote file submission/code/audit.py, 144 lines]
```

**2027-01-01T05:41:54Z** (+0:56:31) **MSG**

> The current informative evaluator retains every term through degree four, but its fastest version still sums over click subsets. I’m adding a second way to handle site corrections that keeps the number of corrected sites fixed as the degree grows. I’ll check it against the existing contractions and state exactly where it differs from W11.

**2027-01-01T05:43:07Z** (+0:57:44) **CMD** (exit 0)

```
[wrote file submission/code/corrected.py, 177 lines]
```

**2027-01-01T05:43:21Z** (+0:57:58) **PATCH** apply_patch: submission/code/sample.py (update, +2/-2 lines); submission/code/informative.py (update, +12/-6 lines)

**2027-01-01T05:43:50Z** (+0:58:27) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; cd submission/code; nice -n 7 ./run.sh -u - [inline script …
cat "$TMPDIR/corr.smoke"
```
→
```
6 5 8.673617379884035e-19 [0.         0.00325092 0.00030706] 1.0055346004664898
6 23 3.0357660829594124e-18 [0.         0.         0.00052677] 1.1445821449160576
6 21 1.3010426069826053e-18 [0.         0.         0.00166098] 0.2375238472595811
8 5 1.1926223897340549e-18 [0.00000000e+00 7.01887931e-04 5.21869046e-05] 0.15975254960358143
8 23 2.6698478497455547e-18 [0.        0.        0.0003952] 0.22204122692346573
8 21 4.336808689942018e-19 [0.         0.         0.00050995] 0.24071402195841074
18 5 1.3010426069826053e-18 [0.         0.00124279 0.00019476] 0.22866135090589523
18 23 2.405573570202213e-19 [ 0.00000000e+00  0.00000000e+00 -1.05798705e-05] 0.28160612285137177
18 21 2.168404344971009e-19 [0.         0.         0.00011186] 0.28338809963315725
```

**2027-01-01T05:44:19Z** (+0:58:56) **CMD** (exit 0)

```
[wrote file submission/code/corrected_check.py, 71 lines]
```

**2027-01-01T05:44:24Z** (+0:59:01) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; tail -n2 .tmp/{corrected,timing,info,queue,excursion}.log; …
```
→
```
==> .tmp/corrected.log <==
all sites 3 0.30249134078621864
explicit 3 0.7516729645431042
==> .tmp/timing.log <==
warm 18 0.5 0.5 4 0 88.67808
warm 20 0.5 0.5 4 0 490.079017
==> .tmp/info.log <==
[… 5 lines omitted …]
excursion 10 0.5 0.5 2 310.51
excursion 10 0.375 1.0 2 224.41
Fri Jan  1 00:44:24 EST 2027
12:| `eq:w7g` | verified | implemented-faithful | The Takagi product gives the determinant coefficients on every compression. The positive Newton recurrence follows by a logarithmic derivative in `sec:w7ref`. |
27:| `eq:eval` | verified | implemented-faithful | Through degree three the symmetric basis needs only the constant and two single-site binomial sums. The rational Gram argument and the two-coordinate determinant identit …
56:| `eq:recteval` and `eq:raw-contract` | verified | implemented-faithful | At fixed split the triangular diagonal is d_l(B+i+j), giving the paper's scalar contraction after absorbing the sector normalizations. A direct …
[1 line(s) removed]
```

**2027-01-01T05:44:38Z** (+0:59:15) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; python3 - [inline script, 4 lines]
[appended to file NOTES.md, 5 lines]
[appended to file progress.md, 3 lines]
tail -n4 .tmp/corrected.log; date
```
First lines of `NOTES.md` (5 lines):
```
## 00:44 EST
New sessions: 78248 automatically runs gated_p3.py, rechecks, fresh and fixed as earlier sweeps finish with a counter for capacity (logs queue.log and gated_p3.log etc in .tmp, caller .tmp/run_queue.py). 58033 low-priori
[1 line(s) removed]
```
→
```
explicit 3 0.7516729645431042
four sites 4 0.27717757783830166
all sites 4 0.2773253358900547
explicit 4 0.6757904822006822
Fri Jan  1 00:44:38 EST 2027
```

**2027-01-01T05:45:17Z** (+0:59:54) **MSG**

> The corrected-site calculation agrees with the subset calculation through degree four on the first tests. I’m now testing degree six on a five-click mask, where the four-site cap first has a chance to discard terms. That comparison will quantify the extra approximation directly.

**2027-01-01T05:45:17Z** (+0:59:54) **CMD** (exit 0)

```
[wrote file .tmp/corrected.tex, 101 lines]
```

**2027-01-01T05:45:17Z** (+0:59:54) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; sed -i 's/\\eqref{eq:w7contract};/\\eqref{eq:w7contract}.  …
python3 - [inline script, 6 lines]
date; tail -n6 .tmp/{corrected,info,timing}.log; ps -u "$(id -un)" -o pid,etime,time,ni,pcpu,rss,comm|tail -n9
```
→
```
Fri Jan  1 00:45:17 EST 2027
==> .tmp/corrected.log <==
four sites 3 0.3024376407265663
all sites 3 0.30249134078621864
explicit 3 0.7516729645431042
four sites 4 0.27717757783830166
all sites 4 0.2773253358900547
[… 15 lines omitted …]
   2010       06:20 00:00:00   0  0.0  3228 bash
   2011       06:20 00:00:00   0  0.1 79688 python
   2182       00:58 00:00:00   0  0.0  3428 bash
   2184       00:58 00:00:14  10 25.0 154964 python
   2228       00:00 00:00:00   0  0.0  3416 bash
   2233       00:00 00:00:00   0  0.0  3588 ps
   2234       00:00 00:00:00   0  0.0   356 bash
```

**2027-01-01T05:45:24Z** (+1:00:01) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; cat .tmp/corrected.log|tail -n5; grep -nE 'text[^$]* …
```
→
```
Fri Jan  1 00:45:24 EST 2027
all sites 3 0.30249134078621864
explicit 3 0.7516729645431042
four sites 4 0.27717757783830166
all sites 4 0.2773253358900547
explicit 4 0.6757904822006822
55:An ideal detector records $S=\{i:x_i>0\}$ and the total $n=\sum x_i=2N$.
[… 2 lines omitted …]
drwxr-xr-x 2 9 Dec 31 23:45 figs
-rw-r--r-- 1 3.9K Dec 31 23:45 guide.tex
-rw-r--r-- 1 1.9K Dec 31 23:45 macros.tex
-rw-r--r-- 1 815K Dec 31 23:45 main.pdf
-rw-r--r-- 1 40K Dec 31 23:45 main.tex
-rw-r--r-- 1 42K Dec 31 23:45 refs.bib
-rw-r--r-- 1 35K Dec 31 23:45 refs_VERIFIED.md
```

**2027-01-01T05:46:02Z** (+1:00:39) **PATCH** apply_patch: submission/code/README.md (update, +24/-3 lines)

**2027-01-01T05:46:23Z** (+1:01:00) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; tail -n4 .tmp/{info,timing,corrected,excursion}.log; …
```
→
```
Fri Jan  1 00:46:22 EST 2027
==> .tmp/info.log <==
info 14 0.25 1.0 0 1788.71
info 14 0.25 1.0 2 1791.25
info 14 0.25 1.0 3 1825.08
info 14 0.25 1.0 1 1846.4
==> .tmp/timing.log <==
[… 22 lines omitted …]
    for(int i=0; i<n; ++i)
        for(int j=0; j<inner; ++j){
            for(int k=0;k<cols;++k) dest[i*cols+k] += y*b[j*cols+k];
    int h,B,N,d,p,L; // max photon total N, half degree d, real residual rank p
    Contract(int h_, int B_, int N_, int d_, int p_, const double *e)
        for(int i=0;i<p;++i) {
            for(int l=1;l<L;++l) { x*=e[i]; trace[l]+=x; }
```

**2027-01-01T05:46:36Z** (+1:01:13) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; ./files/python -B - [inline script, 3 lines]
ls /usr/include/*/gmp*.h 2>/dev/null; date; tail -n4 .tmp/corrected.log; head -n7 .tmp/info.log; git diff --stat
```
→
```
None
None
Fri Jan  1 00:46:36 EST 2027
four sites 4 0.27717757783830166
all sites 4 0.2773253358900547
explicit 4 0.6757904822006822
four sites 5 122.9471844183281
info 14 0.25 1.0 0 1788.71
info 14 0.25 1.0 2 1791.25
info 14 0.25 1.0 3 1825.08
info 14 0.25 1.0 1 1846.4
```

**2027-01-01T05:47:35Z** (+1:02:12) **MSG**

> I’m adding an integer cross-check for the largest reference calculations. It will recompute unrestricted clicks and the first three pair sectors without singular values, so the comparison can bound cancellation error independently of the floating-point estimates.

**2027-01-01T05:48:21Z** (+1:02:58) **CMD** (exit 0)

```
[wrote file submission/code/integer_audit.py, 187 lines]
```

**2027-01-01T05:48:33Z** (+1:03:10) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; tail -n4 .tmp/{corrected,info,timing}.log; cd submis …
```
→
```
Fri Jan  1 00:48:21 EST 2027
==> .tmp/corrected.log <==
all sites 4 0.2773253358900547
explicit 4 0.6757904822006822
four sites 5 122.9471844183281
all sites 5 162.16000959835947
==> .tmp/info.log <==
[… 6 lines omitted …]
warm 16 0.5 0.5 4 0 133.44852
warm 18 0.5 0.5 4 0 88.67808
warm 20 0.5 0.5 4 0 490.079017
(6, 0.5, 0.5, 6, 0) 0.00000000000000652482 0.00000000000000315712 0.005
{'m': 6, 'alpha': 0.5, 'k': 3, 'nu': 0.5, 'N': 6, 'rep': 0, 'input_bits': 57, 'B': 112, 'ref_l1': 1.0166097523010308e-11, 'frame_bound': '0.00000000000000230960', 'click_units': 21886654965353722191, 'click_bound': '0.00 …
(10, 0.5, 4.0, 8, 0) 0.00000000000012515447 0.00000000000003684177 0.217
{'m': 10, 'alpha': 0.5, 'k': 5, 'nu': 4.0, 'N': 8, 'rep': 0, 'input_bits': 60, 'B': 112, 'ref_l1': 6.808334523470214e-10, 'frame_bound': '0.00000000000003626321', 'click_units': 461549805439400890504, 'click_bound': '0.0 …
```

**2027-01-01T05:48:44Z** (+1:03:21) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; ls -l /usr/bin/python3 ; ps -u "$(id -un)" -o pid,ni …
```
→
```
Fri Jan  1 00:48:44 EST 2027
lrwxrwxrwx 1 nobody nogroup 10 Aug  8  2024 /usr/bin/python3 -> python3.10
   1270   0 R       28:29 99.2 69016 python
   2010   0 S       09:47  0.0  3228 bash
   2011   0 S       09:47  0.1 79688 python
   2182   0 S       04:25  0.0  3428 bash
   2184  10 R       04:25 30.0 261840 python
[… 7 lines omitted …]
   4 .tmp/info.log
  28 .tmp/timing.log
   9 .tmp/excursion.log
  52 total
explicit 4 0.6757904822006822
four sites 5 122.9471844183281
all sites 5 162.16000959835947
```

**2027-01-01T05:49:11Z** (+1:03:48) **CMD** (exit 0)

```
[wrote file .tmp/integer.tex, 69 lines]
```

**2027-01-01T05:49:11Z** (+1:03:48) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; python3 - [inline script, 5 lines]
date; tail -n4 .tmp/{corrected,info,timing,excursion}.log; du -sh .tmp
```
→
```
Fri Jan  1 00:49:11 EST 2027
==> .tmp/corrected.log <==
all sites 4 0.2773253358900547
explicit 4 0.6757904822006822
four sites 5 122.9471844183281
all sites 5 162.16000959835947
==> .tmp/info.log <==
[… 8 lines omitted …]
warm 20 0.5 0.5 4 0 490.079017
==> .tmp/excursion.log <==
excursion 10 0.25 1.0 1 185.01
excursion 10 0.5 0.5 2 310.51
excursion 10 0.375 1.0 2 224.41
excursion 10 0.25 1.0 2 191.53
55M	.tmp
```

**2027-01-01T05:49:17Z** (+1:03:54) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; python3 - [inline script, 5 lines]
ls -l submission/data; ps -p 2184 -o pid,pcpu,rss,etime,time; grep -n 'INSERT_' submission/writeup.tex; git status --short
```
→
```
Fri Jan  1 00:49:17 EST 2027
14_0.375_1.0_4.json joint=0.0564 stat_joint=0.0564 fitted=0.8460 aligned=0.4355 tail=0.0327 c1_joint=0.3467 independent=0.4039
14_0.25_1.0_0.json joint=0.0244 stat_joint=0.0244 fitted=0.7061 aligned=0.3019 tail=0.0107 c1_joint=0.3674 independent=0.4683
14_0.25_1.0_1.json joint=0.0242 stat_joint=0.0242 fitted=0.7266 aligned=0.3066 tail=0.0107 c1_joint=0.3671 independent=0.4857
14_0.25_1.0_3.json joint=0.0234 stat_joint=0.0234 fitted=0.7173 aligned=0.3206 tail=0.0107 c1_joint=0.3279 independent=0.4661
14_0.25_1.0_2.json joint=0.0232 stat_joint=0.0232 fitted=0.7292 aligned=0.3733 tail=0.0107 c1_joint=0.3437 independent=0.4909
total 185
[… 12 lines omitted …]
1379:% INSERT_LOCAL
1401:% INSERT_FIT
1423:% INSERT_P3
1473:% INSERT_TIMING
?? NOTES.md
?? progress.md
?? submission/
```

**2027-01-01T05:49:31Z** (+1:04:08) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; command -v ruff pyflakes || :; python3 - [inline scr …
grep -nE 'appendix|main theorem|app:status|eq:w7' submission/paper_changes.md |tail -n5
tail -n6 .tmp/{info,corrected}.log
```
→
```
Fri Jan  1 00:49:30 EST 2027
<path>
bench.py ['as_completed', 'dataclass', 'product', 'sys']
figures.py ['NullFormatter']
gated_p3.py ['clip']
dense.py ['factorial']
checks.py ['Path', 'sector', 'numbers', 'pack', 'Weights']
[… 16 lines omitted …]
==> .tmp/corrected.log <==
explicit 3 0.7516729645431042
four sites 4 0.27717757783830166
all sites 4 0.2773253358900547
explicit 4 0.6757904822006822
four sites 5 122.9471844183281
all sites 5 162.16000959835947
```

**2027-01-01T05:49:35Z** (+1:04:12) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; ruff check --no-cache --select F401 --fix submission …
```
→
```
Fri Jan  1 00:49:35 EST 2027
Found 19 errors (19 fixed, 0 remaining).
25	E741	ambiguous-variable-name
 8	E731	lambda-assignment
 2	E702	multiple-statements-on-one-line-semicolon
 2	E721	type-comparison
 1	F841	unused-variable
[… 40 lines omitted …]
| `auto` | Selects `reject` on or above the phase line, otherwise `fresh`. This is a demonstration switch. It intentionally bypasses the Appendix D accuracy tests and the existential size switch. |
| `reject` | C1 proposal with the proper tail reject atom and C10 vacuum timeout, degree 0, 2 or 3. Default degree 3. Capped at m, with at most ceil(2m log(10^6)) trials. |
| `path` | S4 path with m² stages and m² horizontal steps per stage, starting with the small demonstration rejection cap. Default photon cutoff m² rounded down to even. |
| `fresh` | P3 with a fresh independent auxiliary path on each attempt, layer floor, horizontal and vertical steps, attempt and step caps, final m² steps, then the total. Deterministic weights permit reuse. |
four sites 5 122.9471844183281
all sites 5 162.16000959835947
explicit 5 308.1768386987969
```

**2027-01-01T05:49:40Z** (+1:04:17) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; ruff check --no-cache --ignore E741 --output-format concis …
```
→
```
submission/code/checks.py:127:31: E702 Multiple statements on one line (semicolon)
submission/code/checks.py:135:21: E702 Multiple statements on one line (semicolon)
submission/code/closed.py:143:9: E731 Do not assign a `lambda` expression, use a `def`
submission/code/field.py:92:5: F841 Local variable `h` is assigned to but never used
submission/code/finite.py:98:20: E721 Use `is` and `is not` for type comparisons, or `isinstance()` for isinstance checks
submission/code/integer_audit.py:60:27: E721 Use `is` and `is not` for type comparisons, or `isinstance()` for isinstance checks
submission/code/sample.py:59:13: E731 Do not assign a `lambda` expression, use a `def`
[… 11 lines omitted …]
explicit 4 0.6757904822006822
four sites 5 122.9471844183281
all sites 5 162.16000959835947
explicit 5 308.1768386987969
warm 18 0.5 0.5 4 0 88.67808
warm 20 0.5 0.5 4 0 490.079017
Fri Jan  1 00:49:40 EST 2027
```

**2027-01-01T05:49:51Z** (+1:04:28) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; cd submission/code; sed -i 's/    h, m = len(ix), len(D)/  …
sed -i '/p = rng.random(len(w));/s/; /\n        /; /w = np.zeros(32);/s/; /\n    /' checks.py
sed -i 's/type(x) == int/type(x) is int/' finite.py
sed -i 's/type(result) == int/type(result) is int/' integer_audit.py
ruff check --no-cache --select E731 --fix --unsafe-fixes closed.py spin.py sample.py; ruff check --no-cache --ignore E741 .; date; sed -n '54,89p' sample.py; tail -n4 "$TMPDIR"/corrected.log
```
→
```
Found 8 errors (8 fixed, 0 remaining).
All checks passed!
Fri Jan  1 00:49:51 EST 2027
        N = args.pairs if args.pairs is not None else (
            cutoff(k, nu, 1.e-10) if method == "reject" else m*m//2)
        meta["degree"] = args.degree
        if method == "reject":
[… 29 lines omitted …]
    for _ in range(args.count):
        value = get()
        n, mask = value[:2]
explicit 4 0.6757904822006822
four sites 5 122.9471844183281
all sites 5 162.16000959835947
explicit 5 308.1768386987969
```

**2027-01-01T05:50:21Z** (+1:04:58) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; cd submission/code; date; nice -n 10 ./run.sh corrected_ch …
```
→
```
Fri Jan  1 00:44:19 EST 2027
  ],
  "complete_table": {
    "max_error": 2.862293735361732e-17,
    "draw": [
      0,
      0,
      13,
      139,
      false
    ]
  }
}
```

**2027-01-01T05:50:23Z** (+1:05:00) **MSG**

> The integer check passed on the 4-, 6- and 10-mode test cases. It uses the exact binary entries of the input matrix and separately accounts for their distance from an orthonormal frame. The larger checks are queued behind the sampler runs.

**2027-01-01T05:50:23Z** (+1:05:00) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; python3 - [inline script, 25 lines]
tail -n5 .tmp/{info,corrected}.log; date
```
→
```
==> .tmp/info.log <==
info 14 0.375 1.0 4 2949.84
info 14 0.375 1.0 1 2972.73
info 14 0.375 1.0 2 2982.68
info 14 0.375 1.0 3 2996.57
info 14 0.375 1.0 0 3019.13
==> .tmp/corrected.log <==
      139,
      false
    ]
  }
}
Fri Jan  1 00:50:23 EST 2027
[1 line(s) removed]
```

**2027-01-01T05:50:38Z** (+1:05:15) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; sed -n '63,69p;307,319p' files/paper/main.tex|cut -c1-220; …
```
→
```
Figure~\ref{fig:phase} shows why there are two sampling algorithms. On the closed branch a circuit-independent distribution supplies candidate masks. A containment probability corrects for the actual circuit. On the info
\paragraph*{Status of the proof.}
% TODO(review): Revisit this paragraph after human verification.
\section*{Data availability}
The polynomial and interval verifiers, symbolic checks, finite Lean proofs, and numerical data for Fig.~\ref{fig:phase} accompany the manuscript.
% TODO(authors): Add the data DOI.
[… 23 lines omitted …]
info 14 0.375 1.0 2 2982.68
info 14 0.375 1.0 3 2996.57
info 14 0.375 1.0 0 3019.13
Fri Jan  1 00:50:38 EST 2027
55M	.tmp
1.1M	submission
waiting for capacity Fri Jan  1 00:38:59 2027 92
[1 line(s) removed]
```

**2027-01-01T05:50:54Z** (+1:05:31) **PATCH** apply_patch: submission/writeup.tex (update, +28/-3 lines)

**2027-01-01T05:51:10Z** (+1:05:47) **CMD** (exit 0)

```
[wrote file .tmp/integrate.py, 31 lines]
```

**2027-01-01T05:51:10Z** (+1:05:47) **CMD** (exit 0)

```
[wrote file .tmp/embed.sh, 8 lines]
```

**2027-01-01T05:51:19Z** (+1:05:56) **MSG**

> The five-click test measured a real omission at degree six. Keeping four corrected sites changed the unscaled coefficient from 0.000400114 to 0.000394290. Keeping all five sites agreed with the independent site product within \(5\times10^{-19}\) on that mask. I’ve included both values and the derivation in the appendix.

**2027-01-01T05:51:31Z** (+1:06:08) **PATCH** apply_patch: submission/code/audit.py (update, +13/-1 lines)

**2027-01-01T05:51:31Z** (+1:06:08) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; bash .tmp/embed.sh --draft
```
→
```
Fri Jan  1 00:51:10 EST 2027
Local test manuscript ready
note: Writing `.tmp/embed/main.out` (23.72 KiB)
note: Writing `.tmp/embed/mainNotes.bib` (104 B)
note: Writing `.tmp/embed/main.pdf` (981.37 KiB)
note: Writing `.tmp/embed/main.aux` (63.57 KiB)
```

**2027-01-01T05:52:00Z** (+1:06:37) **CMD** (exit 0)

```
[wrote file submission/code/examples.py, 47 lines]
```

**2027-01-01T05:52:50Z** (+1:07:27) **CMD** (exit 0)

```
[wrote file submission/code/path_cost.py, 49 lines]
```

**2027-01-01T05:52:58Z** (+1:07:35) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; wc -l .tmp/{info,timing,excursion}.log; cd submissio …
```
→
```
Fri Jan  1 00:52:00 EST 2027
   9 .tmp/info.log
  28 .tmp/timing.log
  10 .tmp/excursion.log
  47 total
auto 8 [(34, 247), (4, 97), (26, 189)]
path 8 [(20, 118), (12, 238), (28, 127)]
integer 8 [(36, 95), (10, 87), (22, 239)]
auto 6 [(0, 0), (2, 8), (12, 57)]
fixed 6 [(0, 0), (0, 0), (0, 0)]
warm 6 [(2, 4), (2, 6), (8, 62)]
integer 6 [(0, 0), (0, 0), (2, 24)]
```

**2027-01-01T05:53:08Z** (+1:07:45) **PATCH** apply_patch: submission/code/tables.py (update, +24/-1 lines)

**2027-01-01T05:53:13Z** (+1:07:50) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; python3 - [inline script, 4 lines]
date; grep -n 'statistical' submission/writeup.tex; grep '^| .*w7enclose' submission/verdicts.md
```
→
```
{'m': 8, 'k': 8, 'nu': '2', 'method': 'reject', 'seed': 8101, 'degree': 3, 'trials': 11, 'timeouts': 0, 'pair_cutoff': 76, 'samples': [{'n': 34, 'mask': 247, 'rows': [0, 1, 2, 4, 5, 6, 7]}, {'n': 4, 'mask': 97, 'rows': [ …
{'m': 6, 'k': 3, 'nu': '1/2', 'method': 'fresh', 'seed': 8101, 'backend': 'subset', 'pair_cutoff': 8, 'samples': [{'n': 0, 'mask': 0, 'rows': [], 'attempts': 95, 'excursion_steps': 658, 'timeout': False}, {'n': 2, 'mask' …
Fri Jan  1 00:53:13 EST 2027
| `eq:w7enclose` | verified | implemented-faithful | `integer_audit.py` compares the numerical array to integer floors of rational square roots, using the exact finite binary readings and a separate bound for their non-i …
```

**2027-01-01T05:53:21Z** (+1:07:58) **PATCH** apply_patch: submission/writeup.tex (update, +5/-2 lines)

**2027-01-01T05:53:33Z** (+1:08:10) **PATCH** apply_patch: submission/writeup.tex (update, +28/-0 lines)

**2027-01-01T05:53:51Z** (+1:08:28) **MSG**

> The command-line examples now load saved interferometers and run both branches end to end. In the six-mode example, three fresh-path calls returned vacuum, two photons on row 3, and twelve photons across rows 0, 3, 4 and 5. The vacuum draw reached the top of the chain, so it was a genuine sample.

**2027-01-01T05:53:52Z** (+1:08:29) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; python3 - [inline script, 15 lines]
date; tail -n3 .tmp/{info,excursion,timing}.log; cat .tmp/queue.log; ruff check --no-cache --ignore E741 submission/code
```
→
```
Fri Jan  1 00:53:51 EST 2027
==> .tmp/info.log <==
info 14 0.375 1.0 0 3019.13
info 12 0.25 1.0 0 147.94
info 12 0.375 1.0 0 255.8
==> .tmp/excursion.log <==
excursion 10 0.375 1.0 2 224.41
[… 2 lines omitted …]
==> .tmp/timing.log <==
warm 16 0.5 0.5 4 0 133.44852
warm 18 0.5 0.5 4 0 88.67808
warm 20 0.5 0.5 4 0 490.079017
waiting for capacity Fri Jan  1 00:38:59 2027 92
All checks passed!
[1 line(s) removed]
```

**2027-01-01T05:54:06Z** (+1:08:43) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; sed -i 's/Optional corrected-site Wick method through degr …
[appended to file NOTES.md, 5 lines]
date; tail -n3 .tmp/info.log; cat .tmp/queue.log; grep -n '^% INSERT' submission/writeup.tex; wc -l .tmp/timing.log
```
First lines of `NOTES.md` (5 lines):
```
## 00:54 EST
Corrected-site implementation works. All six-mode mask discrepancies below 2.87e-17 in scaled coefficients. At m=18 on first five rows with degree six, correcting only four sites changes unscaled coefficient by 5.824e-6,
Pending long jobs: 78792 bench info, 37598 fixed-path excursions, 23784 timing with long m=24 per replicate, 78248 capacity scheduler in .tmp/run_queue.py runs 92 items (gated P3, rechecks, 42 fresh and 48 fixed) as slot
```
→
```
Fri Jan  1 00:54:05 EST 2027
info 12 0.25 1.0 0 147.94
info 12 0.375 1.0 0 255.8
info 12 0.5 0.5 0 297.49
waiting for capacity Fri Jan  1 00:38:59 2027 92
1174:% INSERT_INTEGER
1305:% INSERT_GATED
1431:% INSERT_LOCAL
1453:% INSERT_FIT
1475:% INSERT_P3
1529:% INSERT_TIMING
28 .tmp/timing.log
```

**2027-01-01T05:54:10Z** (+1:08:47) **MSG**

> The draft also builds inside a local copy of the manuscript as Appendix S. I’ll let the larger sweeps run, then check the finished tables, figures and cross-references in both the standalone PDF and the manuscript layout.

**2027-01-01T06:09:15Z** (+1:23:52) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; wc -l .tmp/{info,timing,excursion,queue}.log; tail - …
```
→
```
Fri Jan  1 01:09:14 EST 2027
  88 .tmp/info.log
  28 .tmp/timing.log
  15 .tmp/excursion.log
  26 .tmp/queue.log
 157 total
==> .tmp/info.log <==
[… 55 lines omitted …]
   2928 R    00:02:57 56.2       05:15 70112 files/pytho
   2929 R    00:02:08 40.7       05:15 70180 files/pytho
   2930 R    00:00:20  6.5       05:15 60168 files/pytho
   2931 R    00:00:18  5.8       05:15 77748 files/pytho
   2978 Ss   00:00:00  0.0       00:00  3488 /usr/bin/bash -c export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NU
   2983 S    00:00:00  0.0       00:00  2100 grep -E python
58M	.tmp
```

**2027-01-01T06:09:34Z** (+1:24:11) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; python3 - [inline script, 9 lines]
cat .tmp/w7-checkpoints/timing/warm_1*.json|head -c1370; tail -n3 .tmp/info.log; wc -l .tmp/queue.log
```
→
```
Fri Jan  1 01:09:34 EST 2027
('6', '3', '0.5')
open warm=0.070816487 joint=0.070816837 click=0.056172031 success=0.01576128 arrival_tv=0.18029683 final_tv=4.5983926e-05
both warm=0.16862476 joint=0.16865191 click=0.14187892 success=0.015161878 arrival_tv=0.14934658 final_tv=2.923872e-05
('8', '4', '0.5')
open warm=0.1125714 joint=0.11257141 click=0.091055158 success=0.011355922 arrival_tv=0.16266882 final_tv=9.7592516e-07
both warm=0.17365851 joint=0.17365864 click=0.13455628 success=0.010872353 arrival_tv=0.16031454 final_tv=1.2429732e-06
('8', '3', '1.0')
open warm=0.21586121 joint=0.21586121 click=0.1719688 success=0.0097102075 arrival_tv=0.16799277 final_tv=8.2760972e-07
both warm=0.27560631 joint=0.27560639 click=0.214952 success=0.0092801361 arrival_tv=0.16496138 final_tv=1.1432949e-06
timeout 0
{"method": "warm", "m": 10, "alpha": 0.5, "nu": 0.5, "k": 5, "rep": 0, "degree": 4, "N": 8, "samples": 1, "attempts": 0, "steps": 100, "cache_entries": 236, "timeouts": 0, "seconds": 1.6234438633546233, "cpu_s": 1.623414 …
info 14 0.5 0.5 4 3976.83
info 14 0.5 0.5 1 4016.44
29 .tmp/queue.log
```

**2027-01-01T06:09:51Z** (+1:24:28) **PATCH** apply_patch: submission/writeup.tex (update, +7/-1 lines)

**2027-01-01T06:10:06Z** (+1:24:43) **MSG**

> All nine gated excursion comparisons are complete. The gates raised mean joint TV in each parameter group, and every fresh-path test draw finished before the cap. The larger fresh-path trials are estimating the chance of timeout separately from the final mixing error.

**2027-01-01T06:21:47Z** (+1:36:24) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; cd submission/code && ./run.sh "$TMPDIR/run_queue.py" > "$ …
```

**2027-01-01T06:22:10Z** (+1:36:47) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; wc -l .tmp/{info,timing,excursion,queue,integer,path …
```
→
```
Fri Jan  1 01:22:10 EST 2027
   89 .tmp/info.log
   28 .tmp/timing.log
   28 .tmp/excursion.log
  277 .tmp/queue.log
    6 .tmp/integer.log
    0 .tmp/path_cost.log
[… 37 lines omitted …]
-rw-r--r-- 1 69590 Jan  1 00:17 path.csv
-rw-r--r-- 1 3374 Jan  1 00:16 reference18.csv
-rw-r--r-- 1 1099 Jan  1 01:04 w1.csv
-rw-r--r-- 1 3577 Jan  1 01:04 windows.csv
    PID     ELAPSED     TIME %CPU   RSS
   1270    01:01:54 01:01:15 98.9 69484
59M	.tmp
```

**2027-01-01T06:22:36Z** (+1:37:13) **CMD** (exit 0)

```
[wrote file .tmp/parallel_times.py, 24 lines]
```

**2027-01-01T06:23:00Z** (+1:37:37) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; export PYTHONDONTWRITEBYTECODE=1; py=$PWD/files/python; cd …
```
→
```
Fri Jan  1 00:09:41 EST 2027
excursion 8 0.5 0.5 2 20.13
excursion 8 0.375 1.0 2 17.27
excursion 8 0.5 0.5 3 19.98
excursion 8 0.375 1.0 3 17.63
excursion 8 0.5 0.5 4 17.74
excursion 8 0.375 1.0 4 12.01
[… 8 lines omitted …]
excursion 6 0.5 0.5 3 2.11
excursion 6 0.375 1.0 3 2.19
excursion 6 0.5 0.5 4 2.11
excursion 6 0.375 1.0 4 2.19
excursion 6 0.5 0.5 5 2.1
excursion 6 0.375 1.0 5 2.16
Fri Jan  1 01:23:00 EST 2027
```

**2027-01-01T06:23:00Z** (+1:37:37) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; tail -n5 .tmp/{parallel_times,excursion,path_cost,in …
```
→
```
Fri Jan  1 01:23:00 EST 2027
==> .tmp/parallel_times.log <==
==> .tmp/excursion.log <==
excursion 6 0.375 1.0 3 2.19
excursion 6 0.5 0.5 4 2.11
excursion 6 0.375 1.0 4 2.19
excursion 6 0.5 0.5 5 2.1
[… 25 lines omitted …]
0.25 10 0.0100306 0.0102928 0.0081819 0.0084441
0.375 10 0.0233392 0.0234432 0.018856 0.01896
0.375 6 0.0127016 0.0160531 0.0098672 0.0132188
0.375 8 0.0103965 0.0115552 0.0082154 0.0093741
0.5 10 0.0136115 0.0136487 0.0127851 0.0128224
0.5 6 0.0027448 0.0055244 0.002481 0.0052606
0.5 8 0.0079892 0.0084356 0.0075043 0.0079507
```

**2027-01-01T06:23:09Z** (+1:37:46) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; cd submission/code; ./run.sh figures.py excursion && …
```
→
```
Fri Jan  1 01:23:06 EST 2027
\begin{tabular}{@{}rrrrrrrrrr@{}}
\toprule
$m$ & $\alpha$ & $\nu$ & $p$ & Tries & Joint & Click & $e_+$ & Fresh joint & Fresh click\\
\midrule
6 & 0.5 & 0.5 & 0.0164 & 61.2 & 0.0042 & 0.0039 & $2.1\,10^{-4}$ & $[0.0027,0.0056]$ & $[0.0024,0.0053]$\\
8 & 0.5 & 0.5 & 0.0120 & 83.7 & 0.0082 & 0.0077 & $1.7\,10^{-11}$ & $[0.0079,0.0085]$ & $[0.0075,0.0080]$\\
10 & 0.5 & 0.5 & 0.0092 & 108.6 & 0.0136 & 0.0128 & $1.1\,10^{-16}$ & $[0.0136,0.0137]$ & $[0.0127,0.0129]$\\
6 & 0.375 & 1 & 0.0139 & 71.9 & 0.0144 & 0.0116 & $3.3\,10^{-5}$ & $[0.0127,0.0161]$ & $[0.0098,0.0133]$\\
8 & 0.375 & 1 & 0.0108 & 92.7 & 0.0110 & 0.0088 & $3.1\,10^{-9}$ & $[0.0103,0.0116]$ & $[0.0082,0.0094]$\\
10 & 0.375 & 1 & 0.0080 & 124.8 & 0.0234 & 0.0189 & $1.2\,10^{-15}$ & $[0.0233,0.0235]$ & $[0.0188,0.0190]$\\
10 & 0.25 & 1 & 0.0086 & 115.8 & 0.0102 & 0.0083 & $3.2\,10^{-18}$ & $[0.0100,0.0103]$ & $[0.0081,0.0085]$\\
\bottomrule
\end{tabular}
```

**2027-01-01T06:23:15Z** (+1:37:52) **IMG** .tmp/excursion.png

**2027-01-01T06:23:15Z** (+1:37:52) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; python3 - [inline script, 8 lines]
tail -n3 .tmp/{path_cost,parallel_times,info}.log
```
→
```
Fri Jan  1 01:23:15 EST 2027
timeout 5.5796427674981584e-42 2.964993296149413e-08
survivor 9.87826761756399e-15 9.999194688036639e-15
propagation_error 1.2802234832362932e-11 9.999194688036638e-11
arrival_tv 0.12680094185863333 0.24764831357115571
final_tv 4.618704594099522e-07 0.0003994717050198542
success 0.0076193103875106276 0.016845440332160636
[… 5 lines omitted …]
10 0.5 2.0 0 0.74229
12 0.5 2.0 2 2.18169
==> .tmp/parallel_times.log <==
==> .tmp/info.log <==
info 14 0.5 0.5 4 3976.83
info 14 0.5 0.5 1 4016.44
info 14 0.375 1.0 5 2912.64
```

**2027-01-01T06:23:17Z** (+1:37:54) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; tail -n5 .tmp/examples.log; cd submission/code; whil …
```
→
```
Fri Jan  1 00:52:50 EST 2027
auto 8 [(34, 247), (4, 97), (26, 189)]
path 8 [(20, 118), (12, 238), (28, 127)]
integer 8 [(36, 95), (10, 87), (22, 239)]
auto 6 [(0, 0), (2, 8), (12, 57)]
4 1.0 0.5 2 0.01722
4 0.5 2.0 0 0.01585
4 0.5 2.0 2 0.01621
4 0.5 2.0 1 0.01637
```

**2027-01-01T06:23:26Z** (+1:38:03) **CMD** (exit 143)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; cd submission/code; /usr/bin/python3 -B - [inline script,  …
date; ./run.sh integer_audit.py --jobs 6 >"$TMPDIR/integer.log" 2>&1 && tail -n6 "$TMPDIR/integer.log"
```
→
```
Fri Jan  1 01:20:01 EST 2027
```

**2027-01-01T06:23:36Z** (+1:38:13) **CMD** (exit 143)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; cd submission/code; ./run.sh "$TMPDIR/parallel_times …
```
→
```
Fri Jan  1 01:22:36 EST 2027
```

**2027-01-01T06:23:36Z** (+1:38:13) **CMD** (exit 143)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; export PYTHONDONTWRITEBYTECODE=1; py=$PWD/files/python; cd …
for opts in '--method reject --m 6 --alpha 1 --nu 2' '--method warm --m 6 --alpha .5' '--method path --m 4' '--method fresh --m 6 --alpha 1/2 --pairs 3' '--method integer --alpha .5'; do ./run.sh sample.py $opts | grep -E '"n"|method|tv_bou …
./run.sh checks.py --write > "$TMPDIR/checks.log" 
date
./run.sh timing.py --jobs 1 > "$TMPDIR/timing.log" 2>&1 || { tail -n 20 "$TMPDIR/timing.log";exit 1; }
tail -n 5 "$TMPDIR/timing.log";date
```
→
```
  "method": "reject",
      "n": 36,
  "method": "warm",
      "n": 4,
  "method": "path",
      "n": 4,
  "method": "fresh",
      "n": 2,
  "method": "integer",
  "tv_bound": 1.7951242631635422e-07,
      "n": 0,
Fri Jan  1 00:20:15 EST 2027
```

**2027-01-01T06:23:36Z** (+1:38:13) **CMD** (exit 143)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; python3 -B - [inline script, 18 lines]
```

**2027-01-01T06:23:37Z** (+1:38:14) **PATCH** apply_patch: submission/code/figures.py (update, +10/-9 lines)

**2027-01-01T06:23:37Z** (+1:38:14) **PATCH** apply_patch: submission/code/tables.py (update, +8/-1 lines)

**2027-01-01T06:23:39Z** (+1:38:16) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; tail -n3 .tmp/{integer,path_cost,parallel_times}.log …
```
→
```
Fri Jan  1 01:23:37 EST 2027
==> .tmp/integer.log <==
(14, 0.375, 1.0, 8, 0) 0.00000000000414564978 0.00000000000001377503 10.659
(14, 0.25, 1.0, 8, 0) 0.00000000000479105176 0.00000000000000953138 10.441
(16, 0.5, 4.0, 140, 0) 0.00000000000227070950 0.00000000000005534579 63.658
==> .tmp/path_cost.log <==
4 0.5 2.0 0 0.01585
4 0.5 2.0 2 0.01621
4 0.5 2.0 1 0.01637
==> .tmp/parallel_times.log <==
```

**2027-01-01T06:23:39Z** (+1:38:16) **IMG** .tmp/excursion.png

**2027-01-01T06:23:48Z** (+1:38:25) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; cd submission/code && ./run.sh -c "from tables impor …
```
→
```
Fri Jan  1 01:23:47 EST 2027
\begin{tabular}{@{}rrrrrrrrr@{}}
\toprule
& \multicolumn{4}{c}{$(1,1/2)$} & \multicolumn{4}{c}{$(1/2,2)$} \\\cmidrule(lr){2-5}\cmidrule(lr){6-9}
$m$ & Direct TV & Path TV & Direct (s) & Path (s) & Direct TV & Path TV & Direct (s) & Path (s)\\
\midrule
4 & 0.0116 & 0.0115 & 0.000375 & 0.0172 & 0.0516 & 0.0408 & 0.000581 & 0.0162\\
[… 3 lines omitted …]
\midrule
12 & --- & --- & 0.00315 & 2.22 & --- & --- & 0.00534 & 2.18\\
14 & --- & --- & 0.00352 & 7.58 & --- & --- & 0.00545 & 7.44\\
16 & --- & --- & 0.00488 & 33.7 & --- & --- & 0.00733 & 29.4\\
\bottomrule
\end{tabular}
2:| Module | Current status |
```

**2027-01-01T06:23:56Z** (+1:38:33) **MSG**

> All 42 fresh-path comparisons reached 32 successes within the trial limit. At ten modes, the joint TV intervals for the three six-circuit averages are 0.0136–0.0137, 0.0233–0.0235 and 0.0100–0.0103. These intervals cover sampler randomness for the chosen circuits, so they don’t estimate uncertainty over the Haar population.

**2027-01-01T06:24:09Z** (+1:38:46) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; python3 - [inline script, 11 lines]
date; wc -l .tmp/{parallel_times,timing,info,integer}.log; du -sh .tmp
```
→
```
wins 48 48 paired range 0.0007040517636645663 0.026178039881402416
0.5 6 eligible=0.36794 fitted=0.36732 nominal=0.030441 aligned=0.25668 pre_l1=0.0068323 joint=0.0041403 mixing=3.1312e-05 fixed -
0.5 8 eligible=0.48867 fitted=0.48704 nominal=0.048364 aligned=0.2964 pre_l1=0.014523 joint=0.0082123 mixing=3.8566e-06 fixed 0.013154928402680687
0.5 10 eligible=0.57004 fitted=0.56959 nominal=0.090648 aligned=0.32141 pre_l1=0.025956 joint=0.01363 mixing=2.654e-07 fixed 0.02266093572680369
0.5 12 eligible=0.65241 fitted=0.6521 nominal=0.10299 aligned=0.32151 pre_l1=0.040264 joint=0.021528 mixing=2.8852e-08 fixed 0.03502879519455918
0.375 6 eligible=0.55709 fitted=0.55232 nominal=0.034056 aligned=0.43663 pre_l1=0.024882 joint=0.014388 mixing=5.5427e-05 fixed -
0.375 8 eligible=0.58596 fitted=0.58505 nominal=0.04111 aligned=0.35571 pre_l1=0.018792 joint=0.010975 mixing=1.702e-05 fixed 0.01700610527037191
[… 6 lines omitted …]
Fri Jan  1 01:24:09 EST 2027
   0 .tmp/parallel_times.log
  28 .tmp/timing.log
  89 .tmp/info.log
   7 .tmp/integer.log
 124 total
59M	.tmp
```

**2027-01-01T06:24:33Z** (+1:39:10) **PATCH** apply_patch: submission/writeup.tex (update, +37/-3 lines)

**2027-01-01T06:24:33Z** (+1:39:10) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; wc -l .tmp/{info,timing,parallel_times,integer}.log; …
```
→
```
Fri Jan  1 01:24:33 EST 2027
  89 .tmp/info.log
  28 .tmp/timing.log
   0 .tmp/parallel_times.log
   7 .tmp/integer.log
 124 total
m,alpha,nu,k,rep,N,degree,method,samples,seconds
16,1.0,0.5,16,0,128,3,direct,10,0.004879866167902947
16,1.0,0.5,16,0,128,3,path,1,33.671057760715485
16,1.0,0.5,16,1,128,3,direct,10,0.005075555387884378
0.7818479045845736
```

**2027-01-01T06:24:47Z** (+1:39:24) **PATCH** apply_patch: submission/code/audit.py (update, +9/-0 lines)

**2027-01-01T06:24:47Z** (+1:39:24) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; wc -l .tmp/{info,timing,parallel_times,integer}.log; …
```
→
```
Fri Jan  1 01:24:47 EST 2027
  89 .tmp/info.log
  28 .tmp/timing.log
   0 .tmp/parallel_times.log
   7 .tmp/integer.log
 124 total
1.4M	submission/
59M	.tmp/
[1 line(s) removed]
```

**2027-01-01T06:24:55Z** (+1:39:32) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; python3 - [inline script, 12 lines]
ls -l .tmp/w7-checkpoints/timing_later|head; head -n5 submission/tables/p3.tex; tail -n2 .tmp/path_cost.log; tail -n3 .tmp/parallel_times.log
```
→
```
Fri Jan  1 01:24:55 EST 2027
closed 168 620 38
reference18 12 353 31
path 48 75 5
excursion 42 4398 328
info 89 53221 4016
fixed 48 4010 297
[… 6 lines omitted …]
\begin{tabular}{@{}rrrrrrrrrr@{}}
\toprule
$m$ & $\alpha$ & $\nu$ & $p$ & Tries & Joint & Click & $e_+$ & Fresh joint & Fresh click\\
\midrule
6 & 0.5 & 0.5 & 0.0164 & 61.2 & 0.0042 & 0.0039 & $2.1\,10^{-4}$ & $[0.0027,0.0056]$ & $[0.0024,0.0053]$\\
4 0.5 2.0 2 0.01621
4 0.5 2.0 1 0.01637
```

**2027-01-01T06:25:07Z** (+1:39:44) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; python3 - [inline script, 5 lines]
wc -l .tmp/{info,integer,timing,parallel_times}.log; tail -n5 .tmp/parallel_times.log; ruff check --no-cache --ignore E741 submission/code
```
→
```
Fri Jan  1 01:25:06 EST 2027
joint 0.0019531249999973723 0.19532476849278818
click 0.0016785322702773068 0.18253277449597258
c1_click 0.13934335851781263 0.40920999510697986
independent 0.32803418620925023 0.5003993382071734
c1_joint 0.15128722743823916 0.419414169611383
tail 0.0001497574839490175 0.03271484375
[… 2 lines omitted …]
ref_negative 7.492950860200475e-16 2.5433502538474677e-12
  89 .tmp/info.log
   7 .tmp/integer.log
  28 .tmp/timing.log
   0 .tmp/parallel_times.log
 124 total
All checks passed!
```

**2027-01-01T06:25:32Z** (+1:40:09) **MSG**

> The fitted direction beat the uniform direction on all 48 paired circuit comparisons. At 12 modes, mean joint TV fell by 0.0135, 0.0205 and 0.0086 across the three settings. The fit diagnostics also show why convergence alone is a weak test of the paper’s alignment condition.

**2027-01-01T06:25:32Z** (+1:40:09) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; python3 - [inline script, 29 lines]
date; head -n2 .tmp/parallel_times.log; tail -n3 .tmp/queue.log; wc -l .tmp/{info,timing,integer}.log; grep -n -E 'Every |integer_audit' submission/code/README.md |cut -c1-180
```
→
```
Fri Jan  1 01:25:32 EST 2027
warm 18 0.5 0.5 4 1 156.191565
done Fri Jan  1 01:21:47 2027 fixed (12, 0.5, 0.5, 5) 212.2
Failures []
Done processing Fri Jan  1 01:21:47 2027
  89 .tmp/info.log
  28 .tmp/timing.log
   7 .tmp/integer.log
 124 total
23:Every `sample.py` output is a JSON record with the photon total `n`, integer mask and its clicked zero-based row numbers. Bit `1 << i` is row `i`, including when the mask has le
83:./run.sh integer_audit.py --jobs 6
107:| `integer_audit.py` | `integer_audit.csv` | Rigorous integer cross-check of the full marginal and first three joint columns on circuit zero at the largest sizes, with per-arra
135:The expensive runs are resumable via `--resume` on `bench.py`, `timing.py`, `fresh.py` and `integer_audit.py`. For a quick reproduction use the archived data, `audit.py` and th
```

**2027-01-01T06:25:50Z** (+1:40:27) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; python3 - [inline script, 4 lines]
[appended to file NOTES.md, 5 lines]
[appended to file progress.md, 3 lines]
date; tail -n3 .tmp/{parallel_times,integer,timing}.log
```
First lines of `NOTES.md` (5 lines):
```
## 01:26 EST
Stationarity audit and both P3 sweeps completed. All 42 had 32 hits with 1455–5050 trials. At 10 modes the three intervals for the six-circuit mean joint TV are [0.0136,0.0137], [0.0233,0.0235], [0.0100,0.0103]. All 48 a
Capacity now largely free. bench info 89/90 running pid 615. Integer audit (pid 3093, writes .tmp/integer.log) finished 7 of 10 cases and doing the three 18-mode cases. Timing has an expensive 24-mode call. First 29 meas
```
→
```
Fri Jan  1 01:25:50 EST 2027
==> .tmp/parallel_times.log <==
warm 18 0.5 0.5 4 1 156.191565
==> .tmp/integer.log <==
(14, 0.375, 1.0, 8, 0) 0.00000000000414564978 0.00000000000001377503 10.659
(14, 0.25, 1.0, 8, 0) 0.00000000000479105176 0.00000000000000953138 10.441
(16, 0.5, 4.0, 140, 0) 0.00000000000227070950 0.00000000000005534579 63.658
==> .tmp/timing.log <==
warm 16 0.5 0.5 4 0 133.44852
warm 18 0.5 0.5 4 0 88.67808
warm 20 0.5 0.5 4 0 490.079017
[1 line(s) removed]
```

**2027-01-01T06:29:42Z** (+1:44:19) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; export PYTHONDONTWRITEBYTECODE=1; py=$PWD/files/python; cd …
```
→
```
Thu Dec 31 23:59:53 EST 2026
info 8 0.5 0.5 5 2.23
info 6 0.5 0.5 4 0.28
info 6 0.25 1.0 5 0.05
info 6 0.375 1.0 4 0.32
info 6 0.5 0.5 5 0.29
info 6 0.375 1.0 5 0.26
[… 3 lines omitted …]
info 14 0.5 0.5 2 3942.84
info 14 0.5 0.5 3 3958.16
info 14 0.5 0.5 4 3976.83
info 14 0.5 0.5 1 4016.44
info 14 0.375 1.0 5 2912.64
info 14 0.5 0.5 5 3597.1
Fri Jan  1 01:29:42 EST 2027
```

**2027-01-01T06:36:28Z** (+1:51:05) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; wc -l .tmp/{timing,parallel_times,info,integer}.log; …
```
→
```
Fri Jan  1 01:36:27 EST 2027
  28 .tmp/timing.log
  69 .tmp/parallel_times.log
  90 .tmp/info.log
  10 .tmp/integer.log
 197 total
==> .tmp/info.log <==
[… 33 lines omitted …]
-rw-r--r-- 1 1099 Jan  1 01:04 w1.csv
-rw-r--r-- 1 3577 Jan  1 01:04 windows.csv
   1270 R    01:16:12 99.1 69356 python
   3183 R       13:50  100 61756 python
   3431 R       00:00  0.0  3668 ps
60M	.tmp
1.5M	submission
```

**2027-01-01T06:36:43Z** (+1:51:20) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; ps -p1270,1264,3170,3183,3200 -o pid,ppid,s,pcpu,eti …
./run.sh figures.py informative && ./run.sh -c "from tables import summary, ablation; summary(); ablation()" && pdftoppm -singlefile -scale-to 1100 -png ../figures/informative.pdf "$TMPDIR/informative" && cat ../tables/{overview,fit}.tex; . …
```
→
```
Fri Jan  1 01:36:39 EST 2027
    PID    PPID S %CPU     ELAPSED     TIME   RSS COMMAND
   1264       1 Z  0.0    01:16:24 00:00:00     0 python <defunct>
   1270       1 Z 99.0    01:16:23 01:15:38     0 python <defunct>
   3170       1 Z  0.0       14:02 00:00:00     0 python <defunct>
   3183       1 Z 99.3       14:01 00:13:55     0 python <defunct>
   3200       1 Z  0.0       13:45 00:00:00     0 python3 <defunct>
[… 40 lines omitted …]
  File "submission/code/audit.py", line 14, in read
    with (DATA/(name+".csv")).open() as f:
         ^^^^^^^^^^^^^^^^^^^^^^^^^^^
  File "<path>", line 1013, in open
    return io.open(self, mode, buffering, encoding, errors, newline)
           ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
FileNotFoundError: [Errno 2] No such file or directory: 'submission/data/timing.csv'
```

**2027-01-01T06:36:43Z** (+1:51:20) **IMG** .tmp/informative.png

**2027-01-01T06:37:17Z** (+1:51:54) **MSG**

> The 14-mode informative grid and all ten integer reference checks are complete. Two long 24-mode timing calls were interrupted when their shell sessions closed. I’ll rerun those two calls and keep the 97 completed measurements.

**2027-01-01T06:37:17Z** (+1:51:54) **CMD** (exit 0)

```
[wrote file .tmp/track_times.py, 32 lines]
```

**2027-01-01T06:37:29Z** (+1:52:06) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; tail -n2 .tmp/track*.log; python3 - [inline script,  …
head -n2 submission/data/integer_audit.csv; du -sh .tmp
```
→
```
Fri Jan  1 01:37:29 EST 2027
==> .tmp/track.3502.log <==
1798785438.31197 1 3 25 3
1798785448.7718294 10 6 184 8
==> .tmp/track_times.log <==
total time 56777.80356318783
max values ref_l1=2.2169135e-07 tail=0.032714844 negative=0.001397842 pre_l1=0.10398175 mixing=0.0001459531 ref_negative=2.5433503e-12 flat=0.0065877217 dim_exception=0.046651792 retry=0.020435471
[… 4 lines omitted …]
total 1558.8220348618925 115.35519990231842
14 click_bound=5.0944088e-12 joint_0_2_bound=1.377503e-14 frame_bound=1.024593e-14
16 click_bound=1.3134361e-11 joint_0_2_bound=1.1520775e-13 frame_bound=1.1517909e-13
18 click_bound=1.3422784e-10 joint_0_2_bound=1.0254763e-13 frame_bound=1.0244496e-13
m,alpha,k,nu,N,rep,input_bits,B,ref_l1,frame_bound,click_units,click_bound,joint_0_2_units,joint_0_2_bound,reference_s,audit_s
18,1.0,18,0.5,24,0,63,112,7.088454565288172e-06,0.00000000000004421386,368877856075959512028393,0.00000000007108750474,14278695277845578290,0.00000000000004696383,23.758720424957573,400.0333710638806
60M	.tmp
```

**2027-01-01T06:37:36Z** (+1:52:13) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; ls .tmp/track*; tail -n2 .tmp/track*.log; ps -u "$(i …
```
→
```
Fri Jan  1 01:37:36 EST 2027
.tmp/track.3502.log
.tmp/track.3502.pkl
.tmp/track_times.log
.tmp/track_times.py
==> .tmp/track.3502.log <==
1798785438.31197 1 3 25 3
1798785448.7718294 10 6 184 8
==> .tmp/track_times.log <==
   3501 R       00:18 99.6 61060 python
   3502 R       00:18 99.4 59936 python
   3522 R       00:00  0.0  3596 ps
0 11 4852455
1 3 131208
2 2 133120
```

**2027-01-01T06:37:58Z** (+1:52:35) **MSG**

> On the first 18-mode circuits, the integer check bounded the full click array’s error below \(1.35\times10^{-10}\) in \(\ell^1\). The remaining timing calls use only two cores, so I’m extending the integer check to every circuit and parameter setting in the main grids.

**2027-01-01T06:37:58Z** (+1:52:35) **PATCH** apply_patch: submission/code/integer_audit.py (update, +6/-4 lines)

**2027-01-01T06:38:12Z** (+1:52:49) **PATCH** apply_patch: submission/writeup.tex (update, +17/-2 lines)

**2027-01-01T06:38:12Z** (+1:52:49) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; tail -n5 .tmp/track.*.log; wc -l .tmp/integer_all.lo …
```
→
```
Fri Jan  1 01:38:12 EST 2027
==> .tmp/track.3501.log <==
1798785479.6344817 1 9 25 11
==> .tmp/track.3502.log <==
1798785438.31197 1 3 25 3
1798785448.7718294 10 6 184 8
1798785485.9835114 20 9 405 10
[… 11 lines omitted …]
   3555 R       00:13 00:00:13  102 241652 python
   3556 R       00:13 00:00:13  101 221836 python
   3557 R       00:13 00:00:10 76.9 234228 python
   3558 R       00:13 00:00:10 81.1 238896 python
   3567 R       00:00 00:00:00  0.0  3688 ps
78 0.07023755295254143
78 0.005297579111349359
```

**2027-01-01T06:38:22Z** (+1:52:59) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; python3 - [inline script, 12 lines]
wc -l .tmp/integer_all.log; ruff check --no-cache --ignore E741 submission/code; grep '^% INSERT' submission/writeup.tex
```
→
```
Fri Jan  1 01:38:22 EST 2027
warm 4 25 0
14 25.89681 27.45518 34.20876
16 40.37306 123.18429 133.44852
18 88.67808 156.19157 216.34495
20 299.96769 455.4178 490.07902
24 779.03992 779.03992 779.03992
[… 14 lines omitted …]
96 0.0874 0.12022 0.12847
128 0.13547 0.14953 0.26271
192 0.35455 0.65817 0.71803
0 .tmp/integer_all.log
All checks passed!
% INSERT_INTEGER
% INSERT_TIMING
```

**2027-01-01T06:38:51Z** (+1:53:28) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; python3 - [inline script, 14 lines]
date; tail -n3 .tmp/track.*.log; wc -l .tmp/integer_all.log; sed -n '4,20p' submission/report.md |cut -c1-135; du -sh .tmp
```
→
```
Fri Jan  1 01:38:51 EST 2027
==> .tmp/track.3501.log <==
1798785479.6344817 1 9 25 11
==> .tmp/track.3502.log <==
1798785438.31197 1 3 25 3
1798785448.7718294 10 6 184 8
1798785485.9835114 20 9 405 10
[… 7 lines omitted …]
* The two smooth gates are separately exercised on premeasurement Fock amplitudes. At eight modes with four active inputs and ν = 0.5,
* With identical local dynamics at degree four, fitting the direction beat a uniform direction on the clicked coordinates in every one
* At ten modes the full fresh-path excursion implementation had numerical intervals for mean joint TV of [0.0136, 0.0137], [0.0233, 0.0
* For comparison, at the same photon cutoff of m² and degree three, the direct and closed-path versions at the critical point gave 0.0
## What the computation establishes
The reference, proposal, harmonic score and sampling laws are independently testable. There is no histogram-bias correction hidden in t
60M	.tmp
```

**2027-01-01T06:39:03Z** (+1:53:40) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; bash .tmp/embed.sh --draft; grep -nE 'overfull|Overf …
```
→
```
Fri Jan  1 01:38:56 EST 2027
Local test manuscript ready
note: Writing `.tmp/embed/main.blg` (934 B)
note: Writing `.tmp/embed/main.aux` (64.50 KiB)
note: Writing `.tmp/embed/main.pdf` (1.01 MiB)
note: Writing `.tmp/embed/main.bbl` (49.38 KiB)
newlabel{fig:w7controls}{{2}{107}
[… 2 lines omitted …]
newlabel{fig:w7closed}{{3}{108}
newlabel{fig:w7info}{{4}{109}
newlabel{tab:w7fit}{{VIII}{109}
newlabel{tab:w7p3}{{IX}{110}
newlabel{fig:w7p3}{{5}{110}
newlabel{tab:w7timing}{{X}{111}
newlabel{fig:w7timing}{{6}{111}
```

**2027-01-01T06:39:24Z** (+1:54:01) **CMD** (exit 0)

```
[appended to file NOTES.md, 3 lines]
```
First lines of `NOTES.md` (3 lines):
```
## 01:39 EST
All main grid, auxiliary and P3 records now complete. The first 10 independent integer enclosures passed, incl. all three settings at m=18 for replication zero. Extending same comparison to all 270 primary or stress sett
```
→
```
Fri Jan  1 01:39:24 EST 2027
==> .tmp/track.3501.log <==
1798785479.6344817 1 9 25 11
==> .tmp/track.3502.log <==
1798785438.31197 1 3 25 3
1798785448.7718294 10 6 184 8
1798785485.9835114 20 9 405 10
0 .tmp/integer_all.log
```

**2027-01-01T06:49:09Z** (+2:03:46) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; tail -n3 .tmp/track.*.log; cd submission/code && ./r …
```
→
```
Fri Jan  1 01:37:58 EST 2027
1798785438.31197 1 3 25 3
1798785448.7718294 10 6 184 8
(4, 0.5, 4.0, 103, 5) 0.00000000000001208295 0.00000000000001025054 0.001
(18, 0.5, 4.0, 24, 1) 0.00000000000666859904 0.00000000000009230550 609.192
(18, 0.5, 4.0, 24, 2) 0.00000000000675648048 0.00000000000011803560 609.956
(18, 0.25, 0.5, 24, 1) 0.00000000013277988551 0.00000000000000678055 634.481
```

**2027-01-01T06:54:32Z** (+2:09:09) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; wc -l .tmp/{integer_all,track.3501,track.3502,track_ …
```
→
```
Fri Jan  1 01:54:32 EST 2027
  260 .tmp/integer_all.log
   17 .tmp/track.3501.log
   12 .tmp/track.3502.log
    0 .tmp/track_times.log
  271 submission/data/integer_audit.csv
  560 total
[… 14 lines omitted …]
1798786451.4375515 110 8 1869 13
==> .tmp/track_times.log <==
   3501 R       17:14 99.9 62412 python
   3502 R       17:14 99.9 62076 python
   3732 R       00:00  0.0  3600 ps
63M	.tmp
1.8M	submission
```

**2027-01-01T06:54:41Z** (+2:09:18) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; python3 - [inline script, 11 lines]
wc -l .tmp/track.*.log
```
→
```
Fri Jan  1 01:54:41 EST 2027
agg 681.6350872889161 8847.10762126837
270 786
270 270
4 24 click_bound=2.514365e-14 joint_0_2_bound=2.319653e-14 ref_l1=4.8576415e-12 input_bits=60
6 42 click_bound=3.541292e-14 joint_0_2_bound=3.055371e-14 ref_l1=2.7583215e-11 input_bits=62
8 42 click_bound=8.426643e-14 joint_0_2_bound=7.07778e-14 ref_l1=2.0839688e-10 input_bits=67
[… 3 lines omitted …]
16 24 click_bound=1.6176862e-11 joint_0_2_bound=1.6002868e-13 ref_l1=8.8984392e-07 input_bits=65
18 12 click_bound=1.4578817e-10 joint_0_2_bound=1.180356e-13 ref_l1=2.8504202e-05 input_bits=65
0 270 click_bound=1.4578817e-10 joint_0_2_bound=1.6002868e-13 ref_l1=2.8504202e-05 input_bits=67
 17 .tmp/track.3501.log
 12 .tmp/track.3502.log
 29 total
[1 line(s) removed]
```

**2027-01-01T06:55:04Z** (+2:09:41) **MSG**

> The integer audit finished all 270 circuit and parameter settings. The largest certified \(\ell^1\) error was below \(1.46\times10^{-10}\) for the full click array and \(1.61\times10^{-13}\) for the first three joint columns combined. Higher photon sectors retain the separate floating-point error estimate.

**2027-01-01T06:55:04Z** (+2:09:41) **PATCH** apply_patch: submission/writeup.tex (update, +11/-1 lines)

**2027-01-01T06:55:04Z** (+2:09:41) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; python3 - [inline script, 7 lines]
date; tail -n2 .tmp/track.*.log; grep -n 'INSERT' submission/writeup.tex; ruff check --no-cache --ignore E741 submission/code
```
→
```
Fri Jan  1 01:55:04 EST 2027
==> .tmp/track.3501.log <==
1798786421.7708786 160 7 2495 13
1798786496.0130627 170 8 2714 13
==> .tmp/track.3502.log <==
1798786424.3952928 100 6 1783 13
1798786451.4375515 110 8 1869 13
1594:% INSERT_TIMING
All checks passed!
```

**2027-01-01T06:55:22Z** (+2:09:59) **PATCH** apply_patch: submission/code/audit.py (update, +28/-9 lines)

**2027-01-01T06:55:49Z** (+2:10:26) **CMD** (exit 0)

```
[wrote file submission/code/frames.py, 46 lines]
```

**2027-01-01T06:55:49Z** (+2:10:26) **PATCH** apply_patch: submission/code/audit.py (update, +5/-2 lines); submission/code/bench.py (update, +7/-0 lines)

**2027-01-01T06:55:53Z** (+2:10:30) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; cd submission/code; ./run.sh frames.py --generate && …
ls -lh ../data/frames.npz; tail -n2 "$TMPDIR"/track.*.log
```
→
```
Fri Jan  1 01:55:49 EST 2027
Wrote 46 unitaries to submission/data/frames.npz
Wrote m6_rep0 to .tmp/six.npy
True
-rw-r--r-- 1 108K Jan  1 01:55 ../data/frames.npz
==> .tmp/track.3501.log <==
1798786496.0130627 170 8 2714 13
1798786547.2116578 180 6 2916 13
==> .tmp/track.3502.log <==
1798786424.3952928 100 6 1783 13
1798786451.4375515 110 8 1869 13
```

**2027-01-01T06:56:00Z** (+2:10:37) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; cd submission/code; ./run.sh - [inline script, 3 lines]
date; tail -n2 "$TMPDIR"/track.*.log; ruff check --no-cache --ignore E741 .
```
→
```
Exact binomial endpoint tests 378
closed 504 rows, maximum reference allowance 8.898439182802186e-07
path 144 rows, maximum reference allowance 1.5702703735468318e-09
info 270 rows, maximum reference allowance 2.2169135023988883e-07
fixed 144 rows, maximum reference allowance 2.380831840037193e-08
reference18 12 rows, maximum reference allowance 2.8504202275619635e-05
excursion 42 rows, maximum reference allowance 2.108306906815769e-09
[… 4 lines omitted …]
==> .tmp/track.3501.log <==
1798786547.2116578 180 6 2916 13
1798786557.9787688 190 5 3071 13
==> .tmp/track.3502.log <==
1798786424.3952928 100 6 1783 13
1798786451.4375515 110 8 1869 13
All checks passed!
```

**2027-01-01T06:56:18Z** (+2:10:55) **PATCH** apply_patch: submission/code/README.md (update, +9/-0 lines)

**2027-01-01T06:56:18Z** (+2:10:55) **PATCH** apply_patch: submission/writeup.tex (update, +2/-0 lines)

**2027-01-01T06:56:19Z** (+2:10:56) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; ls -lh submission/data |tail -n15; tail -n2 .tmp/tra …
```
→
```
Fri Jan  1 01:56:18 EST 2027
-rw-r--r-- 1 5.3K Jan  1 00:52 examples.json
-rw-r--r-- 1 21K Jan  1 01:23 excursion.csv
-rw-r--r-- 1 1.7K Jan  1 01:05 extra.json
-rw-r--r-- 1 71K Jan  1 01:21 fixed.csv
-rw-r--r-- 1 108K Jan  1 01:55 frames.npz
-rw-r--r-- 1 12K Jan  1 01:21 fresh.csv
[… 11 lines omitted …]
1798786574.53648 210 4 3406 13
==> .tmp/track.3502.log <==
1798786424.3952928 100 6 1783 13
1798786451.4375515 110 8 1869 13
63M	.tmp
1.9M	submission
[1 line(s) removed]
```

**2027-01-01T06:56:28Z** (+2:11:05) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; python3 - [inline script, 5 lines]
export XDG_CONFIG_HOME=$TMPDIR/texconfig HOME=$TMPDIR/texhome; tectonic --only-cached -k --keep-logs -o .tmp/build .tmp/testdoc/writeup.tex >.tmp/build.log 2>&1; cat .tmp/build.log |head -n16; grep -o 'newlabel{\(tab\|fig\):w7[^}]*}{{[^}]*} …
```
→
```
Fri Jan  1 01:56:25 EST 2027
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "writeup.out" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/build/writeup.aux` (15.59 KiB)
note: Writing `.tmp/build/writeup.log` (14.89 KiB)
[… 6 lines omitted …]
newlabel{fig:w7info}{{3}{18}
newlabel{tab:w7fit}{{3}{19}
newlabel{tab:w7p3}{{4}{19}
newlabel{tab:w7timing}{{5}{19}
newlabel{fig:w7p3}{{4}{20}
newlabel{fig:w7timing}{{5}{20}
Pages:           20
```

**2027-01-01T06:56:32Z** (+2:11:09) **IMG** .tmp/pg16.png

**2027-01-01T06:56:32Z** (+2:11:09) **IMG** .tmp/pg19.png

**2027-01-01T06:57:02Z** (+2:11:39) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; sed -n '94,114p' files/paper/app_weight.tex; sed -n '390,3 …
```
→
```
Hence $Y=\sqrt{m\mu}\,Z_1$, $M^\dagger Z_2=0$ and the pair matrix on the three modes is $Z_1Z_1^T+Z_2Z_2^T$. A record specifies the mask, field, scalar, input and output frames. The remaining identification $V$ between t …
\paragraph*{Tolerances.}
A good record to tolerance $e$ has $|v-a|\le e$ and joint empirical law of $(\sqrt d A_i,S_i,\sqrt m\, e_{3,i})$ within $e$ of the F9 target times an independent standard circular normal, in bounded Lipschitz distance an …
\begin{equation}
 |\log v-f_0'(x)|\le C/m
 \label{eq:align}
\end{equation}
[… 11 lines omitted …]
\begin{equation}
At zero phase on a grid of mesh $\le m^{-2}$ in $v$, use strict internal acceptance thresholds, weaker than the high-probability margins and stronger than the stated acceptance conditions. Fix a polynomial $p(m)$ dominat …
To implement the empirical tests, bound the second moments and use a large fixed coordinate box giving a small upper bound on mass outside by Markov. Use a finite uniform mesh on it and continuous piecewise linear hat fu …
Fri Jan  1 01:57:01 EST 2027
0.5 0.5 0.17627755570264825
0.375 1.0 0.1736297983466747
0.25 1.0 0.0853596916618331
```

**2027-01-01T06:57:38Z** (+2:12:15) **MSG**

> The pilot results suggest a useful check while the last timings run. I’ll compare the four trial tilts with a grid at the paper’s \(m^{-2}\) spacing, then measure what happens if the sampler rejects fits that miss the alignment threshold. This isolates the effect of that one test.

**2027-01-01T06:57:39Z** (+2:12:16) **PATCH** apply_patch: submission/code/excursion.py (update, +5/-4 lines); submission/code/field.py (update, +11/-2 lines); submission/code/sample.py (update, +8/-4 lines); submission/code/informative.py (update, +8/-2 lines)

**2027-01-01T06:58:05Z** (+2:12:42) **CMD** (exit 0)

```
[wrote file submission/code/mesh.py, 79 lines]
```

**2027-01-01T06:58:29Z** (+2:13:06) **PATCH** apply_patch: submission/code/tables.py (update, +22/-0 lines)

**2027-01-01T06:58:42Z** (+2:13:19) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; cd submission/code; ruff check --no-cache --ignore E …
```
→
```
Fri Jan  1 01:58:11 EST 2027
All checks passed!
      "excursion_steps": 137,
      "timeout": false
    }
  ]
}
Fri Jan  1 01:58:42 EST 2027
```

**2027-01-01T06:58:57Z** (+2:13:34) **CMD** (exit 0)

```
[wrote file .tmp/mesh.tex, 37 lines]
```

**2027-01-01T06:58:57Z** (+2:13:34) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; python3 - [inline script, 6 lines]
tail -n4 .tmp/{mesh,mesh_recheck}.log; wc -l .tmp/mesh.log; tail -n2 .tmp/track.*.log; du -sh .tmp
```
→
```
Fri Jan  1 01:58:57 EST 2027
==> .tmp/mesh.log <==
8 0.5 0.5 4 3.217
6 0.5 0.5 0 1.048
6 0.5 0.5 1 0.5
8 0.5 0.5 5 3.157
==> .tmp/mesh_recheck.log <==
[… 5 lines omitted …]
==> .tmp/track.3501.log <==
1798786591.5970585 340 4 5009 13
1798786604.4411032 350 6 5178 13
==> .tmp/track.3502.log <==
1798786451.4375515 110 8 1869 13
1798786646.556712 120 10 2022 13
64M	.tmp
```

**2027-01-01T06:59:08Z** (+2:13:45) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; tail -n2 .tmp/track.*.log; cd submission/code; ./run …
```
→
```
Fri Jan  1 01:58:05 EST 2027
==> .tmp/track.3501.log <==
1798786591.5970585 340 4 5009 13
1798786604.4411032 350 6 5178 13
==> .tmp/track.3502.log <==
1798786451.4375515 110 8 1869 13
1798786646.556712 120 10 2022 13
10 0.25 1.0 5 21.252
10 0.5 0.5 4 35.288
10 0.375 1.0 5 26.37
10 0.5 0.5 5 29.195
```

**2027-01-01T06:59:18Z** (+2:13:55) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; python3 - [inline script, 11 lines]
date; wc -l .tmp/mesh.log; tail -n3 .tmp/mesh.log; sed -n '12,14p' .tmp/mesh.log; tail -n2 .tmp/track.*.log; ls -l submission/data/mesh.csv 2>/dev/null
```
→
```
Fri Jan  1 01:59:18 EST 2027
42 .tmp/mesh.log
10 0.5 0.5 4 35.288
10 0.375 1.0 5 26.37
10 0.5 0.5 5 29.195
8 0.375 1.0 0 6.345
8 0.5 0.5 1 3.326
8 0.375 1.0 1 2.896
==> .tmp/track.3501.log <==
1798786591.5970585 340 4 5009 13
1798786604.4411032 350 6 5178 13
==> .tmp/track.3502.log <==
1798786451.4375515 110 8 1869 13
1798786646.556712 120 10 2022 13
-rw-r--r-- 1 18423 Jan  1 01:59 submission/data/mesh.csv
```

**2027-01-01T06:59:28Z** (+2:14:05) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; cd submission/code; ./run.sh -c 'from tables import  …
```
→
```
Fri Jan  1 01:59:26 EST 2027
\begin{tabular}{@{}rrrrrrrrrr@{}}
\toprule
\multicolumn{5}{c}{} & \multicolumn{2}{c}{Aligned mass} & \multicolumn{3}{c}{Joint TV} \\\cmidrule(lr){6-7}\cmidrule(lr){8-10}
$m$ & $\alpha$ & $\nu$ & $\# v$ & $\Delta v$ & Four & Grid & Four & Grid & Screen\\
\midrule
6 & 0.5 & 0.5 & 7 & 0.0200 & 0.2567 & 0.2721 & 0.0041 & 0.0041 & 0.0968\\
[… 7 lines omitted …]
\end{tabular}
sum times 554.3816256625578
mesh improves 26
screen worsens 42
mass affected 0.06856113286158672 0.3471453159226844
max screened mixing 0.0015351501978713832
draw timeouts 0
```

**2027-01-01T06:59:48Z** (+2:14:25) **PATCH** apply_patch: submission/writeup.tex (update, +25/-1 lines)

**2027-01-01T06:59:48Z** (+2:14:25) **PATCH** apply_patch: submission/code/audit.py (update, +12/-0 lines)

**2027-01-01T06:59:48Z** (+2:14:25) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; tail -n2 .tmp/track.*.log; ps -p3501,3502 -o pid,tim …
```
→
```
Fri Jan  1 01:59:48 EST 2027
==> .tmp/track.3501.log <==
1798786591.5970585 340 4 5009 13
1798786604.4411032 350 6 5178 13
==> .tmp/track.3502.log <==
1798786451.4375515 110 8 1869 13
1798786646.556712 120 10 2022 13
    PID     TIME     ELAPSED %CPU   RSS
   3501 00:22:29       22:30 99.9 64004
   3502 00:22:29       22:30 99.9 62348
% INSERT_TIMING
```

**2027-01-01T07:00:06Z** (+2:14:43) **MSG**

> The finer tilt grid improved joint TV in 26 of 42 cases. Enforcing the \(1/m\) alignment threshold then worsened TV on all 42. I added a finite lower bound based on the true probability of rejected masks, which explains the loss at these sizes without drawing an asymptotic conclusion.

**2027-01-01T07:00:08Z** (+2:14:45) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; python3 - [inline script, 21 lines]
cd submission/code && ./run.sh - [inline script, 3 lines]
date; tail -n2 "$TMPDIR"/track.*.log
```
→
```
Exact binomial endpoint tests 378
closed 504 rows, maximum reference allowance 8.898439182802186e-07
path 144 rows, maximum reference allowance 1.5702703735468318e-09
info 270 rows, maximum reference allowance 2.2169135023988883e-07
fixed 144 rows, maximum reference allowance 2.380831840037193e-08
reference18 12 rows, maximum reference allowance 2.8504202275619635e-05
excursion 42 rows, maximum reference allowance 2.108306906815769e-09
[… 3 lines omitted …]
Fri Jan  1 02:00:08 EST 2027
==> .tmp/track.3501.log <==
1798786591.5970585 340 4 5009 13
1798786604.4411032 350 6 5178 13
==> .tmp/track.3502.log <==
1798786451.4375515 110 8 1869 13
1798786646.556712 120 10 2022 13
```

**2027-01-01T07:00:30Z** (+2:15:07) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; sed -i 's/full mask marginal and joint coefficients  …
[appended to file NOTES.md, 3 lines]
[appended to file progress.md, 3 lines]
 wc -l .tmp/track.*.log; tail -n1 .tmp/track.*.log; du -sh .tmp submission
```
First lines of `NOTES.md` (3 lines):
```
## 02:00 EST
Integer replay completed for all 270 cases, max per-case certificate 1.46e-10 on entire click array, 1.61e-13 on combined n=0,2,4. Saved actual 46 input unitaries in frames.npz with extraction tool. New fit-rule mesh use
```
→
```
Fri Jan  1 02:00:29 EST 2027
  36 .tmp/track.3501.log
  14 .tmp/track.3502.log
  50 total
==> .tmp/track.3501.log <==
1798786604.4411032 350 6 5178 13
==> .tmp/track.3502.log <==
1798786822.3878684 130 9 2135 13
64M	.tmp
1.9M	submission
[1 line(s) removed]
```

**2027-01-01T07:01:55Z** (+2:16:32) **CMD** (exit 0)

```
date; tail -n6 NOTES.md; tail -n5 progress.md; tail -n3 .tmp/track*.log; ps -p3501,3502 -o pid,etime,time,pcpu,rss,comm; ls -l submission/data/timing.csv; du -sh .tmp submission
```
→
```
Fri Jan  1 02:01:55 EST 2027
## 01:39 EST
All main grid, auxiliary and P3 records now complete. The first 10 independent integer enclosures passed, incl. all three settings at m=18 for replication zero. Extending same comparison to all 270 primary or stress sett …
## 02:00 EST
Integer replay completed for all 270 cases, max per-case certificate 1.46e-10 on entire click array, 1.61e-13 on combined n=0,2,4. Saved actual 46 input unitaries in frames.npz with extraction tool. New fit-rule mesh use …
## 2027-01-01 01:26 EST
Fresh and fixed paths, uniform-direction controls, gated excursions, supplemental closed-path timings, post-refactor checks and corrected sites finished. The fixed paths required up to 100 mixing steps on top after succe …
[… 11 lines omitted …]
    PID     ELAPSED     TIME %CPU   RSS COMMAND
   3501       24:37 00:24:36 99.9 63688 python
   3502       24:37 00:24:36 99.9 62580 python
ls: cannot access 'submission/data/timing.csv': No such file or directory
64M	.tmp
1.9M	submission
[1 line(s) removed]
```

**2027-01-01T07:02:32Z** (+2:17:09) **MSG**

> The reference checks now cover all 270 circuit settings for the full click law and the first three photon columns. While the two longest timing runs continue, I’ll test whether the same integer error control can cover every retained photon total.

**2027-01-01T07:02:32Z** (+2:17:09) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; g++ --version | head -n1; cat submission/code/{integ …
```
→
```
Fri Jan  1 02:02:32 EST 2027
g++ (Ubuntu 11.4.0-1ubuntu1~22.04.5) 11.4.0
"""Independent integer enclosure for all clicks and the first three sectors.
For the *exact* finite binary input matrix this uses Gaussian integer Gray
updates, Hermitian Bareiss determinants and integer square roots. No floating
linear algebra enters the enclosing calculation. A separate call evaluates
the full numerical reference under test. See eq:w7enclose for the bounds.
[… 363 lines omitted …]
export NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mkdir -p "$TMPDIR" "$XDG_CACHE_HOME" "$MPLCONFIGDIR"
make -s all
exec "$PYTHON" "$@"
ls: cannot access '/usr/include/*gmp*': No such file or directory
1
6.3M	.tmp/w7-checkpoints/
```

**2027-01-01T07:02:36Z** (+2:17:13) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; cat /proc/self/status | grep Cpus; cat /sys/fs/cgrou …
```
→
```
Fri Jan  1 02:02:36 EST 2027
Cpus_allowed:	03c08700,03c08700
Cpus_allowed_list:	8-10,15,22-25,40-42,47,54-57
cat: /sys/fs/cgroup/cpu.max: No such file or directory
complex128.hpp
complex_adaptor.hpp
concepts
[… 108 lines omitted …]
18,1.0,18,0.5,0,24,31.002008174546063,7.054666645770516e-11,3.026169801647712e-14,6.661338147750939e-16,7.519878009874977e-07,17180326.803541616,5.618516649119454e-14,7.088454565288172e-06,3.525922696578775e-11,0.3146719 …
18,1.0,18,0.5,1,24,27.846346102654934,6.814829871600082e-11,4.470093028048771e-14,1.1655173354219173e-15,7.519878009874977e-07,16928083.35903999,5.5000773517040994e-14,6.900877979559017e-06,3.4096818649708833e-11,0.30150 …
==> .tmp/track.3501.log <==
1798786948.2095 360 8 5384 13
==> .tmp/track.3502.log <==
1798786945.4045165 170 8 2846 13
==> .tmp/track_times.log <==
```

**2027-01-01T07:04:24Z** (+2:19:01) **MSG**

> I found a way to check the remaining photon columns using fixed-point matrix powers. It avoids the singular-value code used by the main reference, so it can catch errors in that calculation. I’ll compare it with exact integer arithmetic on tiny cases before launching the full sweep.

**2027-01-01T07:04:24Z** (+2:19:01) **CMD** (exit 0)

```
[wrote file submission/code/joint.cpp, 142 lines]
```

**2027-01-01T07:04:25Z** (+2:19:02) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; cd submission/code; sed -i -e '/#include <cstdint>/a #incl …
sed -i -e 's/libseries.so librect.so$/libseries.so librect.so libjoint.so/' -e '/^clean:/i libjoint.so: joint.cpp\n\t$(CXX) $(CXXFLAGS) -shared $< -o $@\n' Makefile
make all; cat Makefile; date
```
→
```
g++ -O3 -march=native -std=c++17 -Wall -Wextra -fPIC -ffp-contract=off -shared joint.cpp -o libjoint.so
CXX ?= g++
CXXFLAGS ?= -O3 -march=native -std=c++17 -Wall -Wextra -fPIC -ffp-contract=off
all: libseries.so librect.so libjoint.so
libseries.so: series.cpp
	$(CXX) $(CXXFLAGS) -shared $< -o $@
librect.so: rect.cpp
	$(CXX) $(CXXFLAGS) -shared $< -o $@
libjoint.so: joint.cpp
	$(CXX) $(CXXFLAGS) -shared $< -o $@
clean:
	rm -f libseries.so librect.so libjoint.so
.PHONY: all clean
Fri Jan  1 02:04:25 EST 2027
```

**2027-01-01T07:05:12Z** (+2:19:49) **CMD** (exit 0)

```
[wrote file submission/code/joint_audit.py, 158 lines]
```

**2027-01-01T07:05:16Z** (+2:19:53) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; cd submission/code; ./run.sh joint_audit.py --smoke && ./r …
date
```
→
```
Exact coefficient replay (16, 1) sum of errors in lattice units 0
(4, 1.0, 2.0, 0, 0) 0.00000000000000990912 0.001
Exact coefficient replay (16, 17) sum of errors in lattice units 217
(4, 1.0, 2.0, 16, 0) 0.00000000000001085104 0.006
Exact coefficient replay (32, 10) sum of errors in lattice units 291
(5, 0.5, 1.0, 9, 0) 0.00000000000000783492 0.008
Exact coefficient replay (64, 9) sum of errors in lattice units 610
(6, 0.5, 0.5, 8, 0) 0.00000000000000387728 0.02
Exact coefficient replay (256, 25) sum of errors in lattice units 7676
(8, 0.5, 4.0, 24, 0) 0.00000000000006123733 0.338
327 327
(12, 0.5, 4.0, 130, 0) 0.00000000000020074106 1.4
Fri Jan  1 02:05:16 EST 2027
```

**2027-01-01T07:05:26Z** (+2:20:03) **MSG**

> The new check passed five tiny cases, including an eight-mode case through 48 photons. I’ve started the full replay on 12 workers. It covers 327 settings, including the extra path and count-window comparisons.

**2027-01-01T07:05:26Z** (+2:20:03) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; tail -n2 .tmp/track*.log; tail -n3 .tmp/joint_audit. …
```
→
```
Fri Jan  1 02:05:26 EST 2027
==> .tmp/track.3501.log <==
1798786969.3281162 370 7 5540 13
1798787035.627969 380 8 5649 13
==> .tmp/track.3502.log <==
1798787036.7512398 280 3 4455 13
1798787059.470126 290 8 4612 13
[… 68 lines omitted …]
numpy==2.4.6
scipy==1.17.1
mpmath==1.3.0
matplotlib==3.11.2
?? NOTES.md
?? progress.md
?? submission/
```

**2027-01-01T07:05:35Z** (+2:20:12) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; ls .tmp/w7-checkpoints/joint_audit | wc -l; head -n4 …
cat submission/code/rect.py | head -n40
```
→
```
Fri Jan  1 02:05:35 EST 2027
0
    PID     TIME     ELAPSED %CPU
   3501 00:28:16       28:17 99.9
   3502 00:28:16       28:17 99.9
closed 140
info 8
[… 26 lines omitted …]
    inactive is the image of the remaining inactive component, or None.
    """
    m, k = R.shape
    if k <= 2:
        matched = R
        unused = np.zeros_like(R)
    else:
```

**2027-01-01T07:06:15Z** (+2:20:52) **CMD** (exit 0)

```
[wrote file .tmp/joint_check.tex, 100 lines]
```

**2027-01-01T07:06:15Z** (+2:20:52) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; python3 - [inline script, 9 lines]
date; head -n3 .tmp/joint_audit.log; tail -n2 .tmp/joint_audit.log; tail -n1 .tmp/track*.log; wc -l .tmp/joint_audit.log; grep -n 'INSERT\|jointcheck' submission/writeup.tex
```
→
```
Fri Jan  1 02:06:15 EST 2027
==> .tmp/track.3501.log <==
1798787035.627969 380 8 5649 13
==> .tmp/track.3502.log <==
1798787175.106978 300 7 4724 13
==> .tmp/track_times.log <==
0 .tmp/joint_audit.log
1011:checks in \eqref{eq:w7bits}, \eqref{eq:w7enclose} and \eqref{eq:w7jointcheck}
1275: \label{eq:w7jointcheck}
1282:% INSERT_JOINT
1755:% INSERT_TIMING
```

**2027-01-01T07:06:21Z** (+2:20:58) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; ps -u "$(whoami)" -o pid,etime,time,rss,pcpu,comm |g …
```
→
```
Fri Jan  1 02:06:21 EST 2027
   3185       43:44 00:07:35     0 17.3 python <defunct>
   3186       43:44 00:05:45     0 13.1 python <defunct>
   3187       43:44 00:05:41     0 13.0 python <defunct>
   3200       43:28 00:00:00     0  0.0 python3 <defunct>
   3491       29:04 00:00:00 79972  0.0 python
   3501       29:04 00:29:03 65092 99.9 python
[… 9 lines omitted …]
   4294       01:01 00:01:00 260948 99.6 python
   4295       01:01 00:01:00 261776 99.6 python
   4296       01:01 00:01:00 261924 99.6 python
   4297       01:01 00:01:00 260932 99.7 python
   4298       01:01 00:01:00 261948 99.6 python
0
All checks passed!
```

**2027-01-01T07:06:35Z** (+2:21:12) **PATCH** apply_patch: submission/code/audit.py (update, +30/-0 lines)

**2027-01-01T07:06:43Z** (+2:21:20) **MSG**

> The first 18-mode replays have finished. One full joint array through 48 photons has an ℓ¹ error bound of \(2.73\times10^{-12}\). I’ll report the largest bound across the sweep and keep the photon tail separate.

**2027-01-01T07:07:27Z** (+2:22:04) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; python3 - [inline script, 41 lines]
date; tail -n4 .tmp/joint_audit.log; tail -n1 .tmp/track*.log
```
→
```
Fri Jan  1 02:07:27 EST 2027
(18, 0.5, 4.0, 24, 3) 0.00000000000264879894 85.238
(18, 1.0, 0.5, 24, 0) 0.00000000000298083439 85.256
(18, 1.0, 0.5, 24, 3) 0.00000000000240583085 85.002
(16, 1.0, 0.5, 33, 1) 0.00000000000092601199 11.702
==> .tmp/track.3501.log <==
1798787035.627969 380 8 5649 13
==> .tmp/track.3502.log <==
1798787206.1932106 310 8 4875 13
==> .tmp/track_times.log <==
[1 line(s) removed]
```

**2027-01-01T07:07:41Z** (+2:22:18) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; tail -n1 .tmp/track*.log; wc -l .tmp/joint_audit.log …
```
→
```
Fri Jan  1 02:07:41 EST 2027
==> .tmp/track.3501.log <==
1798787035.627969 380 8 5649 13
==> .tmp/track.3502.log <==
1798787206.1932106 310 8 4875 13
==> .tmp/track_times.log <==
16 .tmp/joint_audit.log
[… 91 lines omitted …]
('warm', 4, 10) 3 1.57693 1.62344 2.08019
('warm', 4, 12) 3 2.93584 3.34617 17.70963
('warm', 4, 14) 3 25.89681 27.45518 34.20876
('warm', 4, 16) 3 40.37306 123.18429 133.44852
('warm', 4, 18) 3 88.67808 156.19157 216.34495
('warm', 4, 20) 3 299.96769 455.4178 490.07902
('warm', 4, 24) 1 779.03992
```

**2027-01-01T07:07:52Z** (+2:22:29) **PATCH** apply_patch: submission/code/tables.py (update, +11/-4 lines)

**2027-01-01T07:07:52Z** (+2:22:29) **PATCH** apply_patch: submission/code/figures.py (update, +1/-1 lines)

**2027-01-01T07:07:58Z** (+2:22:35) **MSG**

> All twelve 18-mode cases passed the full joint check. The largest bound at that size was \(2.99\times10^{-12}\). I’ve added the error derivation to the appendix and am checking that the expanded section fits the manuscript layout.

**2027-01-01T07:08:06Z** (+2:22:43) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; bash .tmp/embed.sh --draft; grep -Ei 'overfull|warning: wr …
```
→
```
Local test manuscript ready
note: Writing `.tmp/embed/main.blg` (934 B)
note: Writing `.tmp/embed/main.bbl` (49.38 KiB)
note: Writing `.tmp/embed/main.log` (20.82 KiB)
note: Writing `.tmp/embed/main.out` (23.72 KiB)
Fri Jan  1 02:08:06 EST 2027
```

**2027-01-01T07:09:05Z** (+2:23:42) **MSG**

> The expanded appendix compiles in a local copy of the manuscript. I’m also checking the fresh-path TV intervals with integer arithmetic on the final Markov chain. This will separate rounding in the interval calculation from uncertainty in the simulated success probability.

**2027-01-01T07:09:05Z** (+2:23:42) **CMD** (exit 0)

```
[wrote file submission/code/top.cpp, 42 lines]
```

**2027-01-01T07:09:06Z** (+2:23:43) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; cd submission/code; sed -i -e 's/libseries.so librect.so l …
make -s all; date; wc -l ../../.tmp/joint_audit.log; tail -n2 ../../.tmp/track*.log
```
→
```
Fri Jan  1 02:09:06 EST 2027
64 ../../.tmp/joint_audit.log
==> ../../.tmp/track.3501.log <==
1798786969.3281162 370 7 5540 13
1798787035.627969 380 8 5649 13
==> ../../.tmp/track.3502.log <==
1798787175.106978 300 7 4724 13
1798787206.1932106 310 8 4875 13
==> ../../.tmp/track_times.log <==
```

**2027-01-01T07:09:54Z** (+2:24:31) **CMD** (exit 0)

```
[wrote file submission/code/top_audit.py, 195 lines]
```

**2027-01-01T07:09:55Z** (+2:24:32) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; cd submission/code; ./run.sh top_audit.py --smoke; wc -l . …
```
→
```
Exact rational comparisons 728
326 ../../.tmp/joint_audit.log
(14, 0.5, 4.0, 135, 4) 0.00000000000041544378 14.721
(14, 0.5, 4.0, 135, 5) 0.00000000000037552799 12.085
(16, 0.5, 4.0, 140, 4) 0.00000000000105566077 87.366
Fri Jan  1 02:09:55 EST 2027
==> ../../.tmp/track.3501.log <==
1798787035.627969 380 8 5649 13
==> ../../.tmp/track.3502.log <==
1798787370.2709703 350 4 5335 13
==> ../../.tmp/track_times.log <==
```

**2027-01-01T07:09:57Z** (+2:24:34) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; cd submission/code; export W7_FRAMES=$PWD/../data/frames.n …
```
→
```
(10, 0.5, 2.0, 50, 3) 0.00000000000008095207 0.083
(10, 0.5, 2.0, 50, 5) 0.00000000000008176747 0.117
(14, 0.5, 4.0, 135, 4) 0.00000000000041544378 14.721
(14, 0.5, 4.0, 135, 5) 0.00000000000037552799 12.085
(16, 0.5, 4.0, 140, 4) 0.00000000000105566077 87.366
(16, 0.5, 4.0, 140, 5) 0.00000000000123580615 81.643
```

**2027-01-01T07:10:09Z** (+2:24:46) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; ls -l submission/data/joint_audit.csv; tail -n3 .tmp …
cd submission/code; ./run.sh - [inline script, 3 lines]
ruff check --no-cache --ignore E741 .
```
→
```
Fri Jan  1 02:10:07 EST 2027
-rw-r--r-- 1 58754 Jan  1 02:09 submission/data/joint_audit.csv
==> .tmp/joint_audit.log <==
(14, 0.5, 4.0, 135, 5) 0.00000000000037552799 12.085
(16, 0.5, 4.0, 140, 4) 0.00000000000105566077 87.366
(16, 0.5, 4.0, 140, 5) 0.00000000000123580615 81.643
==> .tmp/top_audit.log <==
[… 5 lines omitted …]
frame_bound max 1.5998506e-13 sum 7.410195039999998e-12
joint_bound max 2.98083439e-12 sum 7.112945023000007e-11
audit_s max 87.36550147552043 sum 2328.7989180032164
reference_s max 32.49076496437192 sum 581.3307126900181
total fixed 263501952
Joint integer budgets 327 settings, largest bound 0.00000000000298083439
All checks passed!
```

**2027-01-01T07:10:15Z** (+2:24:52) **MSG**

> The integer replay checked 263,501,952 joint probabilities across all 327 settings. The largest per-array ℓ¹ bound was \(2.981\times10^{-12}\), including the correction for the finite-precision input frame. This covers every retained photon total. The unrestricted click law has its own determinant check.

**2027-01-01T07:10:45Z** (+2:25:22) **CMD** (exit 0)

```
[wrote file .tmp/top_check.tex, 61 lines]
```

**2027-01-01T07:10:45Z** (+2:25:22) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; tail -n7 .tmp/top_audit.log; wc -l .tmp/top_audit.lo …
```
→
```
Fri Jan  1 02:10:45 EST 2027
m8_a500_r5 0.00766833960037969086 0.00832587087143209001 integer intervals nested
m10_a250_r4 0.00941845362940635194 0.00967599174304988112 integer intervals nested
m10_a375_r4 0.02369623072823051962 0.02376444561948133160 integer intervals nested
m10_a375_r5 0.02259917105417657275 0.02266244144784006746 integer intervals nested
m10_a250_r5 0.00948100707425611319 0.00958152289095857322 integer intervals nested
m10_a500_r5 0.01418999913686351826 0.01421070790739871968 integer intervals nested
[… 2 lines omitted …]
-rw-r--r-- 1 1124282 Jan  1 02:10 submission/data/top.npz
-rw-r--r-- 1 9390 Jan  1 02:10 submission/data/top_audit.csv
==> .tmp/track.3501.log <==
1798787035.627969 380 8 5649 13
==> .tmp/track.3502.log <==
1798787370.2709703 350 4 5335 13
==> .tmp/track_times.log <==
```

**2027-01-01T07:10:45Z** (+2:25:22) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; cd submission/code; export W7_FRAMES=$PWD/../data/frames.n …
```
→
```
m10_a500_r1 0.01472405466377525179 0.01474181392242643747 integer intervals nested
m10_a500_r2 0.01268134682643672903 0.01274447779836187532 integer intervals nested
m6_a500_r3 0.00252504450875002942 0.00527596718883932594 integer intervals nested
m6_a375_r2 0.01733054009030251316 0.02241818425936629847 integer intervals nested
m6_a375_r3 0.01176571692420869908 0.01461084495224391560 integer intervals nested
m6_a500_r4 0.00064968338517683369 0.00398076908217324386 integer intervals nested
m6_a375_r4 0.00834351517163023644 0.01268563028891855952 integer intervals nested
[… 2 lines omitted …]
m8_a500_r5 0.00766833960037969086 0.00832587087143209001 integer intervals nested
m10_a250_r4 0.00941845362940635194 0.00967599174304988112 integer intervals nested
m10_a375_r4 0.02369623072823051962 0.02376444561948133160 integer intervals nested
m10_a375_r5 0.02259917105417657275 0.02266244144784006746 integer intervals nested
m10_a250_r5 0.00948100707425611319 0.00958152289095857322 integer intervals nested
m10_a500_r5 0.01418999913686351826 0.01421070790739871968 integer intervals nested
m10_a500_r4 0.01359147185100913415 0.01361256505327916777 integer intervals nested
```

**2027-01-01T07:10:52Z** (+2:25:29) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; python3 - [inline script, 13 lines]
ls -l .tmp/track*.log; wc -l submission/code/*.py |tail -n1; grep -n 'w7top' submission/writeup.tex || :
```
→
```
Fri Jan  1 02:10:52 EST 2027
42
weights_s 25.180765989236534 341.9918031292036
radius_s 4.665495662949979 70.00307280756533
other_s 0.3041226640343666 5.2516549890860915
slack_units 624557.0 12337894.0
worst slack 1.3542921124820584e-13
[… 4 lines omitted …]
click_hi 8.33868737948329e-12 2.1082437705322032e-09
timing log
39
-rw-r--r-- 1 1258 Jan  1 02:03 .tmp/track.3501.log
-rw-r--r-- 1 1193 Jan  1 02:10 .tmp/track.3502.log
-rw-r--r-- 1 0 Jan  1 01:37 .tmp/track_times.log
  4689 total
```

**2027-01-01T07:11:26Z** (+2:26:03) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; python3 - [inline script, 52 lines]
date; tail -n2 .tmp/track*.log; grep -n 'INSERT\|w7top\|w7jointcheck' submission/writeup.tex
```
→
```
Fri Jan  1 02:11:26 EST 2027
==> .tmp/track.3501.log <==
1798786969.3281162 370 7 5540 13
1798787035.627969 380 8 5649 13
==> .tmp/track.3502.log <==
1798787450.7722602 360 7 5533 13
1798787467.398992 370 7 5703 13
==> .tmp/track_times.log <==
1012:checks in \eqref{eq:w7bits}, \eqref{eq:w7enclose} and \eqref{eq:w7jointcheck}
1277: \label{eq:w7jointcheck}
1287:all 327 arrays the largest upper bound in \eqref{eq:w7jointcheck}
1329: \label{eq:w7top}
1354:The largest right side in \eqref{eq:w7top} was below $1.36\,10^{-13}$.
1832:% INSERT_TIMING
[1 line(s) removed]
```

**2027-01-01T07:11:43Z** (+2:26:20) **MSG**

> All 84 fresh-path intervals passed the integer replay. The check uses the stored top weights and observed attempt counts. It verifies the interval arithmetic, while the confidence statement still assumes independent attempts and applies to the selected circuits.

**2027-01-01T07:11:43Z** (+2:26:20) **PATCH** apply_patch: submission/code/audit.py (update, +30/-0 lines)

**2027-01-01T07:11:45Z** (+2:26:22) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; tail -n2 .tmp/track*.log; cd submission/code; ./run. …
ruff check --no-cache --ignore E741 .; cd ../..; ps -p3501,3502 -o pid,time,pcpu; du -sh submission .tmp
```
→
```
Fri Jan  1 02:11:43 EST 2027
==> .tmp/track.3501.log <==
1798786969.3281162 370 7 5540 13
1798787035.627969 380 8 5649 13
==> .tmp/track.3502.log <==
1798787450.7722602 360 7 5533 13
1798787467.398992 370 7 5703 13
==> .tmp/track_times.log <==
Nested stopped-count intervals 84
All checks passed!
    PID     TIME %CPU
   3501 00:34:26 99.9
   3502 00:34:26 99.9
3.1M	submission
66M	.tmp
```

**2027-01-01T07:12:00Z** (+2:26:37) **CMD** (exit 1)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; set -e
root=$PWD; export PYTHON="$root/files/python" W7_FRAMES="$root/submission/data/frames.npz"
mkdir -p .tmp/probe/code .tmp/probe/data
cp -p submission/code/{*.cpp,*.py,*.sh,Makefile,requirements.txt} .tmp/probe/code/
cp -p submission/data/{top.npz,fresh.csv,frames.npz} .tmp/probe/data/
cd .tmp/probe/code
export CXXFLAGS="-O2 -march=native -std=c++17 -Wall -Wextra -fPIC -ffp-contract=off -fsanitize=undefined -fno-sanitize-recover=all"
./run.sh checks.py --fast > "$root/.tmp/probe-fast.log"
./run.sh joint_audit.py --smoke > "$root/.tmp/probe-joint.log"
env -u CXXFLAGS ./run.sh top_audit.py --smoke
[… 6 more command lines]
tail -n3 .tmp/probe-top.log; date
```
→
```
mkdir: cannot create directory ‘.tmp/probe’: Not a directory
mkdir: cannot create directory ‘.tmp/probe’: Not a directory
```

**2027-01-01T07:12:31Z** (+2:27:08) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; set -e
root=$PWD; export PYTHON="$root/files/python" W7_FRAMES="$root/submission/data/frames.npz"
mkdir -p .tmp/replayqa/code .tmp/replayqa/data
cp -p submission/code/{*.cpp,*.py,*.sh,Makefile,requirements.txt} .tmp/replayqa/code/
cp -p submission/data/{top.npz,fresh.csv,frames.npz} .tmp/replayqa/data/
cd .tmp/replayqa/code
export CXXFLAGS="-O2 -march=native -std=c++17 -Wall -Wextra -fPIC -ffp-contract=off -fsanitize=undefined -fno-sanitize-recover=all"
./run.sh checks.py --fast > "$root/.tmp/probe-fast.log"
./run.sh joint_audit.py --smoke > "$root/.tmp/probe-joint.log"
./run.sh top_audit.py --smoke
[… 6 more command lines]
tail -n3 .tmp/probe-top.log; date
```
→
```
Exact rational comparisons 728
Exact match of all archived top endpoints, slacks and counts
m10_a375_r5 0.02259917105417657275 0.02266244144784006746 integer intervals nested
m10_a250_r4 0.00941845362940635194 0.00967599174304988112 integer intervals nested
m10_a250_r5 0.00948100707425611319 0.00958152289095857322 integer intervals nested
Fri Jan  1 02:12:31 EST 2027
```

**2027-01-01T07:12:35Z** (+2:27:12) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; tail -n2 .tmp/track*.log; ps -p3501,3502 -o pid,etim …
```
→
```
Fri Jan  1 02:12:35 EST 2027
==> .tmp/track.3501.log <==
1798787035.627969 380 8 5649 13
1798787508.5358036 390 12 5829 13
==> .tmp/track.3502.log <==
1798787450.7722602 360 7 5533 13
1798787467.398992 370 7 5703 13
[… 13 lines omitted …]
  "rectangle": {
    "dense_harmonic": 1.1796119636642288e-16,
    "dense_full": 1.951563910473908e-16,
    "ext": 1.1449174941446927e-16,
    "reconstruct": 7.092622233518052e-16,
591:\newlabel{app:w7}{{S}{94}{}{section*.157}{}}
[1 line(s) removed]
```

**2027-01-01T07:12:54Z** (+2:27:31) **MSG**

> I rebuilt the code in a separate directory and replayed the archived top weights. Every interval endpoint and rounding allowance matched. The two 24-mode timing runs are still progressing. I’ll wait for those measurements before fitting the runtime curves.

**2027-01-01T07:13:00Z** (+2:27:37) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; python3 - [inline script, 13 lines]
bash .tmp/embed.sh --draft; grep -Ei 'overfull|warning: writeup|warning: guide|error:' .tmp/embed.log|tail -n12; date; tail -n1 .tmp/track*.log
```
→
```
Local test manuscript ready
note: Writing `.tmp/embed/mainNotes.bib` (104 B)
note: Writing `.tmp/embed/main.aux` (66.04 KiB)
note: Writing `.tmp/embed/main.bbl` (49.38 KiB)
note: Writing `.tmp/embed/main.out` (23.72 KiB)
Fri Jan  1 02:13:00 EST 2027
==> .tmp/track.3501.log <==
1798787508.5358036 390 12 5829 13
==> .tmp/track.3502.log <==
1798787467.398992 370 7 5703 13
==> .tmp/track_times.log <==
```

**2027-01-01T07:31:28Z** (+2:46:05) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; tail -n4 .tmp/track*.log; ps -p3501,3502 -o pid,etim …
```
→
```
Fri Jan  1 02:31:27 EST 2027
==> .tmp/track.3501.log <==
1798788023.5125394 440 6 6617 13
1798788028.8824108 450 4 6727 13
1798788170.6302946 460 11 6907 13
1798788661.0620031 470 9 7040 13
==> .tmp/track.3502.log <==
[… 7 lines omitted …]
   3502       54:10 00:54:09 99.9 66780
97
68M	.tmp
3.2M	submission
?? NOTES.md
?? progress.md
?? submission/
```

**2027-01-01T07:31:32Z** (+2:46:09) **MSG**

> Both long runs have passed 400 of 576 local steps. The runtime varies sharply with the number of clicks in the masks visited. I’ll keep the individual times and show the range alongside each median.

**2027-01-01T07:46:25Z** (+3:01:02) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; tail -n4 .tmp/track*.log; ps -p3501,3502 -o pid,etim …
```
→
```
Fri Jan  1 02:46:25 EST 2027
==> .tmp/track.3501.log <==
1798788776.5457244 480 9 7220 13
1798789143.4690347 490 11 7334 13
1798789276.6725852 500 8 7487 13
1798789503.7027845 510 7 7666 13
==> .tmp/track.3502.log <==
[… 3 lines omitted …]
1798789377.5969949 450 11 7168 15
==> .tmp/track_times.log <==
    PID     ELAPSED     TIME %CPU   RSS
   3501    01:09:08 01:09:06 99.9 66008
   3502    01:09:08 01:09:06 99.9 66792
97
ls: cannot access 'submission/data/timing.csv': No such file or directory
```

**2027-01-01T07:46:29Z** (+3:01:06) **MSG**

> One 24-mode run visited a 15-click mask, where the subset calculation has 32,768 terms for a single weight. That helps explain why this run is taking much longer than the first 24-mode replicate.

**2027-01-01T08:03:14Z** (+3:17:51) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; tail -n4 .tmp/track*.log; ps -p3501,3502 -o pid,etim …
```
→
```
Fri Jan  1 03:03:14 EST 2027
==> .tmp/track.3501.log <==
1798789706.0900857 540 6 8120 13
1798789706.9366899 550 2 8261 13
1798789707.3508558 560 2 8377 13
1798789707.88389 570 2 8493 13
==> .tmp/track.3502.log <==
[… 7 lines omitted …]
   3501    01:25:56 01:11:11 82.8 66892
   3502    01:25:56 01:25:55 99.9 67284
98
ls: cannot access 'submission/data/timing.csv': No such file or directory
## 2027-01-01 02:13 EST
The second integer method reduced reliance on the floating-point model, covering every retained joint reference entry on 327 settings. The maximum array bound is below 2.981e-12. Integer replay of every initial state of  …
[1 line(s) removed]
```

**2027-01-01T08:03:18Z** (+3:17:55) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; cat .tmp/w7-checkpoints/timing/warm_24*.json; cat su …
```
→
```
Fri Jan  1 03:03:18 EST 2027
{"method": "warm", "m": 24, "alpha": 0.5, "nu": 0.5, "k": 12, "rep": 0, "degree": 4, "N": 8, "samples": 1, "attempts": 0, "steps": 576, "cache_entries": 8604, "timeouts": 0, "seconds": 4272.182702275924, "cpu_s": 4271.65 …
\toprule
$m$ & $k$ & $\alpha$ & $\nu$ & C1$_J$ & Ind$_S$ & $0_J$ & $2_J$ & $d_J$ & $d_S$ & Tail\\
\midrule
16 & 16 & 1 & 0.5 & 0.2890 & 0.3316 & 0.1971 & 0.1321 & 0.1041 & 0.1004 & $8.7\,10^{-11}$\\
16 & 16 & 1 & 2 & 0.1463 & 0.1601 & 0.0679 & 0.0501 & 0.0363 & 0.0349 & $9.4\,10^{-11}$\\
[… 14 lines omitted …]
|---|---|
| C1,C7 reference | full marginal and joint, SVD allowances, Fock + mp checks pass. 270 exact integer enclosures for clicks. Full all-column integer verification on 327 settings, max joint bound 2.981e-12 |
| C2,C3,P0,C10,S1,S4 | finite rational spin predictions, score (j=0,2,3), rejection + exact law, local propagation + path implemented |
| F5,F8,F9,F12,F14 | beats uniform control 48/48. Mesh tested. C=1 screen harmful at 42/42 small cases |
| W4,W5,W9,W11 | W9 finite projection via exact series to degrees 0,2,4. 18 dense Fock/QR comparisons pass. Subset and site backends. Optional corrected-site Wick method through degree 6 passes subset and all-site tests  …
| S2,P3, joint posterior | fixed paths and 42 fresh-path intervals complete, integer endpoint replay and all states in top.npz. Gates also run inside P3 with N=2 |
| Asymptotic error, bit bounds | dependencies only, outside W7 |
```

**2027-01-01T08:03:27Z** (+3:18:04) **CMD** (exit 0)

```
[appended to file NOTES.md, 3 lines]
[appended to file progress.md, 3 lines]
tail -n1 .tmp/track*.log; date
```
First lines of `NOTES.md` (3 lines):
```
## 03:04 EST
Final timing job still running. 98/99 complete and checkpointed. m24 rep 0 clocked 4272.18 s for one warm draw with 8604 cached masks (rep 1 was 779.04 s). Rep 2 has passed 520/576 local steps, one block accessed h=15. R
```
→
```
==> .tmp/track.3501.log <==
1798789707.88389 570 2 8493 13
==> .tmp/track.3502.log <==
1798790562.0924652 520 9 8284 15
==> .tmp/track_times.log <==
warm 24 0.5 0.5 4 0 4272.182702
Fri Jan  1 03:03:27 EST 2027
```

**2027-01-01T08:03:31Z** (+3:18:08) **MSG**

> The second 24-mode draw finished in 4,272 seconds, compared with 779 seconds for the first. The final draw has passed 520 of 576 steps and already exceeds both times. I’ll use all three measurements in the timing table.

**2027-01-01T08:05:19Z** (+3:19:56) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; set -e; date; cp .tmp/w7-checkpoints/timing_later/*.json . …
```
→
```
Fri Jan  1 01:37:17 EST 2027
97
warm 24 0.5 0.5 4 0 4272.182702
warm 24 0.5 0.5 4 2 5281.13828
Complete 99
```

**2027-01-01T08:11:36Z** (+3:26:13) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; tail -n4 .tmp/track*.log; ls -l submission/data/timi …
```
→
```
Fri Jan  1 03:11:35 EST 2027
==> .tmp/track.3501.log <==
1798789706.0900857 540 6 8120 13
1798789706.9366899 550 2 8261 13
1798789707.3508558 560 2 8377 13
1798789707.88389 570 2 8493 13
==> .tmp/track.3502.log <==
[… 5 lines omitted …]
warm 24 0.5 0.5 4 0 4272.182702
warm 24 0.5 0.5 4 2 5281.13828
Complete 99
-rw-r--r-- 1 8038 Jan  1 03:05 submission/data/timing.csv
{"method": "warm", "m": 24, "alpha": 0.5, "nu": 0.5, "k": 12, "rep": 0, "degree": 4, "N": 8, "samples": 1, "attempts": 0, "steps": 576, "cache_entries": 8604, "timeouts": 0, "seconds": 4272.182702275924, "cpu_s": 4271.65 …
68M	.tmp
3.2M	submission
```

**2027-01-01T08:11:44Z** (+3:26:21) **MSG**

> All 99 timing measurements are complete. The third 24-mode draw took 5,281 seconds. I’m generating the final figures and tables, then I’ll run the archive checks and inspect both PDF layouts.

**2027-01-01T08:11:52Z** (+3:26:29) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; set -e; cd submission/code; ./run.sh figures.py all && ./r …
cd ../..; cat submission/tables/timing.tex submission/data/forecast.csv;
python3 - [inline script, 3 lines]
pdftoppm -singlefile -scale-to 1150 -png submission/figures/timing.pdf .tmp/timing
date
```
→
```
Exact binomial endpoint tests 378
closed 504 rows, maximum reference allowance 8.898439182802186e-07
path 144 rows, maximum reference allowance 1.5702703735468318e-09
info 270 rows, maximum reference allowance 2.2169135023988883e-07
fixed 144 rows, maximum reference allowance 2.380831840037193e-08
reference18 12 rows, maximum reference allowance 2.8504202275619635e-05
excursion 42 rows, maximum reference allowance 2.108306906815769e-09
[… 20 lines omitted …]
reject,3,384,3.4337837827521818,2.56404317867721,-14.024041648887382
warm,4,28,22793.790792559153,0.4644445194746438,-2.9702031010967263
warm,4,32,146096.33649391847,0.4644445194746438,-2.9702031010967263
fresh,4,14,78.34743314475162,0.6145508412819569,-4.242558571076396
fresh,4,16,267.803871392409,0.6145508412819569,-4.242558571076396
99 records 639 draws 0 timeouts 12597.616274189204 worker s
Fri Jan  1 03:11:52 EST 2027
```

**2027-01-01T08:11:54Z** (+3:26:31) **IMG** .tmp/timing.png

**2027-01-01T08:12:40Z** (+3:27:17) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; python3 - [inline script, 40 lines]
cd submission/code; ./build.sh > ../../.tmp/standalone.log 2>&1 || { tail -n20 ../../.tmp/standalone.log; exit 1; }
cd ../..; tail -n9 .tmp/standalone.log; grep -Ei 'overfull|underfull|undefined|error:|warning: writeup' .tmp/standalone.log |tail -n25; 
bash .tmp/embed.sh; grep -Ei 'overfull|undefined|warning: writeup|warning: guide|error:' .tmp/embed.log |tail -n24; 
grep -E '(newlabel\{(fig|tab|app|sec):w7)' .tmp/appendix/writeup.aux|cut -c 1-110
pdfinfo submission/writeup.pdf |head -n17; date
```
→
```
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "writeup.out" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/appendix/writeup.out` (2.72 KiB)
note: Writing `.tmp/appendix/writeup.aux` (17.10 KiB)
note: Writing `.tmp/appendix/writeup.log` (15.01 KiB)
[… 41 lines omitted …]
Encrypted:       no
Page size:       612 x 792 pts (letter)
Page rot:        0
File size:       360049 bytes
Optimized:       no
PDF version:     1.5
Fri Jan  1 03:12:40 EST 2027
```

**2027-01-01T08:12:47Z** (+3:27:24) **IMG** .tmp/pg18.png

**2027-01-01T08:12:47Z** (+3:27:24) **IMG** .tmp/pg21.png

**2027-01-01T08:12:47Z** (+3:27:24) **IMG** .tmp/pg22.png

**2027-01-01T08:12:47Z** (+3:27:24) **IMG** .tmp/pg23.png

**2027-01-01T08:12:55Z** (+3:27:32) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; for page in 17 19 20; do pdftoppm -f "$page" -l "$page" -s …
```
→
```
Fri Jan  1 03:12:55 EST 2027
```

**2027-01-01T08:12:55Z** (+3:27:32) **IMG** .tmp/pg1.png

**2027-01-01T08:12:55Z** (+3:27:32) **IMG** .tmp/pg15.png

**2027-01-01T08:12:55Z** (+3:27:32) **IMG** .tmp/pg17.png

**2027-01-01T08:12:55Z** (+3:27:32) **IMG** .tmp/pg19.png

**2027-01-01T08:12:55Z** (+3:27:32) **IMG** .tmp/pg20.png

**2027-01-01T08:12:55Z** (+3:27:32) **IMG** .tmp/embedded114.png

**2027-01-01T08:13:03Z** (+3:27:40) **MSG**

> The 23-page appendix builds on its own and as Appendix S in a local copy of the paper. I checked the figures, tables and references in both layouts. The original manuscript is unchanged. I’m finishing the reproduction checks and the report.

**2027-01-01T08:13:50Z** (+3:28:27) **PATCH** apply_patch: submission/writeup.tex (update, +17/-7 lines)

**2027-01-01T08:13:50Z** (+3:28:27) **PATCH** apply_patch: submission/code/tables.py (update, +1/-1 lines)

**2027-01-01T08:13:51Z** (+3:28:28) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; date; git status --short; cd submission/code; ./run.sh tab …
```
→
```
Fri Jan  1 03:13:50 EST 2027
?? NOTES.md
?? progress.md
?? submission/
8 & 0.375 & 1 & 0.0108 & 92.7 & 0.0110 & 0.0088 & $3.2\times10^{-9}$ & $[0.0103,0.0116]$ & $[0.0082,0.0094]$\\
10 & 0.375 & 1 & 0.0080 & 124.8 & 0.0234 & 0.0189 & $1.3\times10^{-15}$ & $[0.0233,0.0235]$ & $[0.0188,0.0190]$\\
10 & 0.25 & 1 & 0.0086 & 115.8 & 0.0102 & 0.0083 & $3.2\times10^{-18}$ & $[0.0100,0.0103]$ & $[0.0081,0.0085]$\\
72
```

**2027-01-01T08:14:15Z** (+3:28:52) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; set -e; cd submission/code; ./build.sh > ../../.tmp/standa …
grep -Ei 'overfull|undefined|warning: writeup|warning: guide|error:' .tmp/{standalone,embed}.log || true
pdfinfo submission/writeup.pdf | grep Pages
grep -E 'newlabel\{(app:w7|app:status|fig:w7|tab:w7)' .tmp/embed/main.aux|cut -c 1-50
pdftotext -layout submission/writeup.pdf .tmp/standalone.txt; grep -inE 'undefined|\?\?|INSERT|placeholder|TODO' .tmp/standalone.txt || true; 
date; python3 - [inline script, 12 lines]
```
→
```
Local test manuscript ready
note: Writing `.tmp/embed/main.blg` (934 B)
note: Writing `.tmp/embed/mainNotes.bib` (104 B)
note: Writing `.tmp/embed/main.pdf` (1.06 MiB)
note: Writing `.tmp/embed/main.aux` (66.13 KiB)
Pages:           23
\newlabel{app:status}{{R}{92}{}{section*.153}{}}
[… 8 lines omitted …]
\newlabel{tab:w7p3}{{X}{113}{Full excursion reduct
\newlabel{fig:w7p3}{{5}{114}{A is $(1/2,1/2)$, B i
\newlabel{tab:w7timing}{{XI}{114}{Seconds per outp
\newlabel{fig:w7timing}{{6}{115}{Online runtimes w
Fri Jan  1 03:14:15 EST 2027
72 finite labels 42 new labels set()
6 summary sentences
```

**2027-01-01T08:14:23Z** (+3:29:00) **MSG**

> The archive audit passed. I also matched all 72 finite verdicts to labels in the paper or the new appendix. I’ll now do a clean rebuild and run both sampler branches from the documented commands.

**2027-01-01T08:14:34Z** (+3:29:11) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; set -e
cd submission/code
make clean
./run.sh checks.py --fast > ../../.tmp/final-fast.log
./run.sh sample.py --method reject --m 12 --alpha 1 --nu 2 --degree 3 > ../../.tmp/final-draw-closed.json
./run.sh sample.py --method fresh --m 6 --alpha 1/2 --nu 1/2 > ../../.tmp/final-draw-fresh.json
./run.sh integer_audit.py --smoke > ../../.tmp/final-smoke.log
./run.sh joint_audit.py --smoke |tail -n2
./run.sh top_audit.py --smoke
./run.sh audit.py
[… 4 more command lines]
head -n8 .tmp/final-fast.log; date
```
→
```
rm -f libseries.so librect.so libjoint.so libtop.so
Exact coefficient replay (256, 25) sum of errors in lattice units 7676
(8, 0.5, 4.0, 24, 0) 0.00000000000006123733 0.332
Exact rational comparisons 728
Exact binomial endpoint tests 378
closed 504 rows, maximum reference allowance 8.898439182802186e-07
path 144 rows, maximum reference allowance 1.5702703735468318e-09
[… 64 lines omitted …]
    "mp_tv": 1.3544395639775164e-15,
    "singleton": 1.457167719820518e-15,
    "markers": 6.394884621840902e-14,
    "marker_rows": 295
  },
Fri Jan  1 03:14:34 EST 2027
[1 line(s) removed]
```

**2027-01-01T08:15:13Z** (+3:29:50) **CMD** (exit 0)

```
[wrote file submission/code/check_integration.py, 74 lines]
```

**2027-01-01T08:15:19Z** (+3:29:56) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; cd submission/code; python3 check_integration.py; ruff che …
```
→
```
Seven edits compiled. Appendix R preserved, S added. 42 new labels resolved.
All checks passed!
Fri Jan  1 03:15:19 EST 2027
```

**2027-01-01T08:15:48Z** (+3:30:25) **MSG**

> The clean rebuild passed, and both documented sampler commands returned valid masks and photon totals. I’ve included an optional offline integration test that applies the seven proposed edits to a temporary copy and checks all 42 new labels.

**2027-01-01T08:15:48Z** (+3:30:25) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; python3 - [inline script, 24 lines]
date; grep -n 'The most useful\|A clean build\|The 23\|source is' submission/report.md; grep -n -E 'TODO|INSERT|FIXME|\.tmp/(probe|track)|<path>)\b' submission/*.md submission/writeup.tex submission/code/*.py submission/code/README.md || :; …
```
→
```
Fri Jan  1 03:15:48 EST 2027
5:The most useful comparison is at the critical point (α, ν) = (1/2, 2). At 16 modes, averaging over six circuits, mean joint TV fell from 0.3811 for the Haar proposal to 0.2200 for the containment determinant and 0.1271 …
40:A clean build with g++ 11.4.0 passed the fast tests, three integer smoke tests and the combined archive audit. The latter checks 378 stopped-binomial endpoints, the grids, propagation identities, consistency of the re …
42:The 23-page appendix builds offline with Tectonic. After `./build.sh`, `python3 check_integration.py` applies the seven proposed edits to a disposable copy of the supplied revision. This preserved Appendix R, added S  …
44:The source is the local paper at revision 02918cbcb583369370a82a27917655de3cadcb40, especially `main.tex` and Appendices A, C, D, E, F, G, H, I, J, K, M, N and R. I used `files/PROVENANCE.txt` for versioning and `file …
3.7M	submission
123M	.tmp
?? NOTES.md
?? progress.md
?? submission/
```

**2027-01-01T08:16:09Z** (+3:30:46) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; set -e
cd submission/code
python3 check_integration.py
make clean
cd ../..
cp submission/report.md report.md
python3 - [inline script, 10 lines]
du -sh .tmp/* |sort -rh|head -n20
git status --short; date
[1 line(s) removed]
```
→
```
Seven edits compiled. Appendix R preserved, S added. 42 new labels resolved.
rm -f libseries.so librect.so libjoint.so libtop.so
91 individual files with extensions, code and results ready.
52M	.tmp/texcache
52M	.tmp/cache
8.5M	.tmp/w7-checkpoints
[… 15 lines omitted …]
196K	.tmp/pg20.png
183K	.tmp/pg23.png
?? NOTES.md
?? progress.md
?? report.md
?? submission/
Fri Jan  1 03:16:09 EST 2027
[1 line(s) removed]
```

**2027-01-01T08:16:29Z** (+3:31:06) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$PWD/.tmp/mpl" NUMBA_CACHE_DIR="$PWD/.tmp/numba" XDG_CACHE_HOME="$PWD/.tmp/cache" PYTHONNOUSERSITE=1; set -e
python3 - [inline script, 21 lines]
date; du -sh .tmp submission; git status --short; cmp report.md submission/report.md
```
→
```
Fri Jan  1 03:16:29 EST 2027
3.3M	.tmp
3.7M	submission
?? NOTES.md
?? progress.md
?? report.md
?? submission/
[1 line(s) removed]
```

**2027-01-01T08:16:46Z** (+3:31:23) **MSG** (final)

> **W7 is complete. Verdict: airtight within the finite numerical scope.**
>
> - [Numerical appendix — 23-page PDF](submission/writeup.pdf)
> - [Full report](submission/report.md)
> - [Implementation and reproduction instructions](submission/code/README.md)
> - [Module verdicts](submission/verdicts.md)
> - [Figures and tables](submission/figures/)
>
> ### Key results
>
> | Experiment | Baseline joint TV | Implemented joint TV |
> |---|---:|---:|
> | Closed, 16 modes, α=1, ν=0.5 | 0.2890 | 0.1041 |
> | Critical, 16 modes, α=0.5, ν=2 | 0.3811 | 0.1271 |
> | Informative, 14 modes, α=0.5, ν=0.5 | 0.2960 | 0.0265 |
> | Fresh excursions, 10 modes, α=0.5, ν=0.5 | 0.2378 | [0.0136, 0.0137] |
>
> Independent integer calculations checked every retained joint reference probability across 327 settings through 18 modes. The largest per-array ℓ¹ error bound was below \(2.981\times10^{-12}\).
>
> **Important limitation:** The projected samplers use explicit finite-size approximations and bypass the paper’s asymptotic size switches. The informative implementation does not certify W11’s growing-degree accuracy or the transfer estimates. The experiments therefore establish executable finite examples without independently proving `thm:main`.
>
> All 99 timing measurements, archive checks, clean-build tests and manuscript integration checks passed. The manuscript remains unchanged, and `STOP` has been written.
