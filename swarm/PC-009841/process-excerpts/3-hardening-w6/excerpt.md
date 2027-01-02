# Research process excerpt

- Agent: Codex CLI (0.177.3), model gpt-6.3-astra, reasoning effort "max"
- Run start 2027-01-01 04:45:23Z, end 2027-01-01 06:46:28Z (UTC; 2.02 h wall clock)
- Each entry: UTC timestamp, elapsed time since run start, then the item.
- Legend: **MSG** agent progress message · **CMD** command run (exit code, duration) with `→` output excerpt · **WEB** literature search/page open · **PATCH** file edit · **IMG** image viewed

**2027-01-01T04:45:31Z** (+0:00:08) **MSG**

> I’ll start by checking the paper’s definitions, the earlier reviews, and the run instructions. Then I’ll work through the three proofs and build independent numerical checks, keeping the paper and all outputs local.

**2027-01-01T04:46:05Z** (+0:00:42) **CMD** (exit 0)

```
date; cat files/paper/app_info.tex | sed -n '109,116p'; ls -a .tmp; mkdir -p submission/code
```
→
```
Thu Dec 31 23:46:05 EST 2026
\subsection{Branch selection with two measurement types}
\begin{plemma}{F1}{scalar maximizer, proved with a finite polynomial check}\label{lem:F1}
For $g=0$ the maximizer in \eqref{eq:Ffg} is zero when $f\beta\le1$ and otherwise is the unique positive solution of $z=f\phi'(K'(z))$. For $0<g<1,\ f+g\le1$ it is the unique solution in $(0,1)$ of $z=g+f\phi'(K'(z))$. T …
\end{plemma}
\pf Use $0<t<\rho$ as in \eqref{eq:J}, $K'(z(t))=\log(1+t)$, $q=t/(1+t)$, $h=t/(\rho-t)$ and $a=d(1+t)$. We give the slope argument in detail. First,
\begin{equation}
 J<h/(1+h),\qquad tJ'/J<1-q+h-(1+h)J.
.
..
```

**2027-01-01T04:46:36Z** (+0:01:13) **CMD** (exit 0)

```
[wrote file NOTES.md, 10 lines]
[appended to file progress.md, 2 lines]
date; command -v pdfinfo; command -v pdftotext
```
First lines of `NOTES.md` (10 lines):
```
# W6 — current verdict table
| Item | Current verdict | Next check |
|---|---|---|
| (a) fixed sector | Likely true for fixed positive density. Need a precise finite-string construction. | Local mass constants, rejection and supplied inputs, exact enumeration. |
| (b) thm:gap / lem:S1 / eq:nbhd | Original argument plausible. A shorter energy proof uses a mixture of attenuated photon-subtracted vectors. | Check it, original constants, and whether a stronger direct estimate is pos
| (c) thm:transition | Valid conditional on F1/F2. C6 is a separate sector claim. | Spell out random list and converse. |
## 2026-12-31 23:46 EST
Started at 23:45 EST with no early stop before 01:45:31 EST. Inputs at 02918cbcb583369370a82a27917655de3cadcb40. Read main statement, access promise, Appendix D/E proofs, C1/C6/F1/F2 statements, downstream calls in D/F/I
```
→
```
Thu Dec 31 23:46:36 EST 2026
<path>
<path>
```

**2027-01-01T04:47:13Z** (+0:01:50) **MSG**

> The sector formula confirms that equal squeezing cancels after conditioning. I also found a way to undo the photon-count bias in S1 with a positive integral. I’ll check whether that shortens the proof and improves the gap constant. The review digest gives three rounded gaps without a sampling protocol, so I’ll test what those numbers can establish.

**2027-01-01T04:47:32Z** (+0:02:09) **CMD** (exit 0)

```
date; echo "$HOME"; command -v g++; command -v taskset; ls /usr/include | grep -E 'eigen|lapack|blas'; mkdir -p .tmp/tex; env | grep -Ei 'BLAS|MKL|OMP_NUM|XDG'
```
→
```
Thu Dec 31 23:47:32 EST 2026
<path>
/usr/bin/g++
/usr/bin/taskset
XDG_SESSION_TYPE=tty
XDG_SESSION_ID=442579
XDG_DATA_DIRS=/usr/local/share:/usr/share:/var/lib/snapd/desktop
[2 line(s) removed]
```

**2027-01-01T04:48:38Z** (+0:03:15) **MSG**

> The integral gives a stronger result than I expected. My current derivation gives a gap of at least \(1/[17m(1+\sinh^2 r)]\), even when some outputs go unread. I’ll check the operator identities and test the dependence on squeezing against a family of simple interferometers. I’ll also verify the draft’s original constants separately.

**2027-01-01T04:48:38Z** (+0:03:15) **CMD** (exit 0)

```
[appended to file NOTES.md, 3 lines]
ls -a .tmp
```
First lines of `NOTES.md` (3 lines):
```
## 23:49 EST — analytic lead
For a record t with l clicks, compress dark vacuum and write T=product of physical annihilators at clicked sites. The direct integral Jv(x) = Gamma(X)Tv with X=diag(sqrt(x_i),1 on unread), dx on the unit l-cube is an iso
```
→
```
Thu Dec 31 23:48:38 EST 2026
.
..
tex
```

**2027-01-01T04:48:55Z** (+0:03:32) **CMD** (exit 0)

```
pwd; date; ls /usr/lib/x86_64-linux-gnu/lib{lapack,openblas,blas,mpfr,gmp}*; lscpu | head -24; cat /sys/fs/cgroup/cpu.max; cat /sys/fs/cgroup/memory.max; ./files/python - [inline script, 2 lines]
```
→
```
Thu Dec 31 23:48:55 EST 2026
/usr/lib/x86_64-linux-gnu/libblas.a
/usr/lib/x86_64-linux-gnu/libblas.so
/usr/lib/x86_64-linux-gnu/libblas.so.3
/usr/lib/x86_64-linux-gnu/libgmp.so.10
/usr/lib/x86_64-linux-gnu/libgmp.so.10.4.1
/usr/lib/x86_64-linux-gnu/liblapack.a
[… 36 lines omitted …]
machep = -63   eps =        1.084202172485504434e-19
negep =  -64   epsneg =     5.42101086242752217e-20
minexp = -16382   tiny =       3.3621031431120935063e-4932
maxexp = 16384   max =        1.189731495357231765e+4932
nexp =   15   min =        -max
smallest_normal = 3.3621031431120935063e-4932   smallest_subnormal = 4e-4951
---------------------------------------------------------------
```

**2027-01-01T04:50:34Z** (+0:05:11) **CMD** (exit 0)

```
[wrote file submission/code/clicks.cpp, 43 lines]
[wrote file submission/code/optics.py, 160 lines]
g++ -shared -fPIC -O3 -Wall -Wextra -std=c++17 submission/code/clicks.cpp -o .tmp/clicks.so
PYTHONPATH=submission/code ./files/python - [inline script, 13 lines]
```
→
```
Thu Dec 31 23:50:31 EST 2026
1 0.4992249542847276 [0.06847001 0.07004315 0.07143577 0.07350651 0.07622643 0.08075672
 0.08638938 0.11896142] [0.08204482612427166, 0.083230790587833, 0.08264988308842847, 0.08936429493756437] (0.09139005516575915, 4.4136373679535375e-16)
2 0.5509343957528472 [0.07390251 0.07744176 0.08072897 0.08246801 0.08701116 0.09106626
 0.09596018 0.12183204] [0.09620488999139731, 0.08060155977230865, 0.09521619084544763, 0.08869388118210308] (0.11226987523333087, 5.892021328218703e-16)
4 0.5813074484467506 [0.10030516 0.10080872 0.10318069 0.10456873 0.10713677 0.11032967
 0.11472569 0.12503777] [0.11745734380007344, 0.10997683788822477, 0.108520561891153, 0.10669538253027566] (0.11343609009570199, 4.980276789631456e-16)
8 0.640777200460434 [0.14806835 0.15131193 0.15366248 0.15429346 0.15545982 0.15668385
 0.15777309 0.16263495] [0.15649540600601408, 0.1550960515596087, 0.15905813933247748, 0.1573845991303645] (0.15742840795282287, 5.768042068970766e-16)
(np.float64(2.5042503310324462e-09), 0.0024509803921568627)
```

**2027-01-01T04:50:51Z** (+0:05:28) **MSG**

> Each value was beaten in a 300-circuit sample, so none can be the global minimum over circuits. I’ll look for a common sampling protocol and verify lower examples independently with high-precision arithmetic.

**2027-01-01T04:50:52Z** (+0:05:29) **CMD** (exit 0)

```
[wrote file .tmp/search.py, 33 lines]
PYTHONPATH=submission/code ./files/python .tmp/search.py
```
→
```
Thu Dec 31 23:50:47 EST 2026
```

**2027-01-01T04:51:09Z** (+0:05:46) **CMD** (exit 0)

```
date; ls -l /usr/include/*gmp*; cat files/repair/code/clicks.py | head -44; fc-list | head -2
```
→
```
Thu Dec 31 23:51:08 EST 2026
ls: cannot access '/usr/include/*gmp*': No such file or directory
"""Finite click-law test. BLAS should be single-threaded.
Each draw integrates all proposal randomness, including a bounded timeout.
The true law uses the vacuum inclusion-exclusion formula with no number truncation.
"""
from math import comb, ceil, log
[… 34 lines omitted …]
        A=Q[:,:,:k]*(phases/abs(phases))[:,None,:k]
        pair=<email>(0,2,1)
        weights=np.full((b,1<<m),vac)
        true=weights.copy()
        for h in range(1,m+1):
/usr/share/fonts/truetype/dejavu/DejaVuSerif-Bold.ttf: DejaVu Serif:style=Bold
/usr/share/fonts/X11/misc/clR6x6.pcf.gz: Clean:style=Regular
```

**2027-01-01T04:51:49Z** (+0:06:26) **CMD** (exit 0)

```
PYTHONPATH=submission/code ./files/python - [inline script, 17 lines]
date
```
→
```
2 1 {'gap': 0.07765070800143081, 'residual': 3.776441610588926e-16, 'support': 128, 'min_p': 0.0018474817236427113, 'mpdiff': None}
2 2 {'gap': 0.06769227218735363, 'residual': 7.190632828598681e-16, 'support': 190, 'min_p': 2.6933850463262037e-05, 'mpdiff': None}
2 3 {'gap': 0.06289813698153679, 'residual': 4.952362092350323e-16, 'support': 218, 'min_p': 1.4375510688613468e-05, 'mpdiff': None}
2 4 {'gap': 0.06147843375164275, 'residual': 7.760760046685785e-16, 'support': 226, 'min_p': 3.7643515904385495e-05, 'mpdiff': None}
2 5 {'gap': 0.06289813698153657, 'residual': 4.917918108262993e-16, 'support': 218, 'min_p': 1.4375510688613324e-05, 'mpdiff': None}
2 6 {'gap': 0.06769227218735496, 'residual': 9.944793112816125e-16, 'support': 190, 'min_p': 2.6933850463262363e-05, 'mpdiff': None}
2 7 {'gap': 0.0776507080014307, 'residual': 3.137116831713281e-16, 'support': 128, 'min_p': 0.001847481723642711, 'mpdiff': None}
[… 6 lines omitted …]
6 2 {'gap': 0.07887635396589876, 'residual': 5.439927975182328e-16, 'support': 40, 'min_p': 0.0037037037037037047, 'mpdiff': None}
6 3 {'gap': 0.08492837193687341, 'residual': 5.766070531237014e-16, 'support': 32, 'min_p': 0.008465608465608475, 'mpdiff': None}
8 1 {'gap': 0.12499999999999978, 'residual': 3.877097266763161e-16, 'support': 16, 'min_p': 0.012345679012345706, 'mpdiff': None}
2 eqsplit {'gap': 0.061478433751642636, 'residual': 8.847391078732713e-13, 'support': 226, 'min_p': 3.7643515904385495e-05, 'mpdiff': None}
4 eqsplit {'gap': 0.07888024095238932, 'residual': 7.587471671742016e-15, 'support': 100, 'min_p': 0.0011111111111111094, 'mpdiff': None}
8 eqsplit {'gap': 0.12499999999999978, 'residual': 3.877097266763161e-16, 'support': 16, 'min_p': 0.012345679012345706, 'mpdiff': None}
Thu Dec 31 23:51:49 EST 2026
```

**2027-01-01T04:51:57Z** (+0:06:34) **CMD** (exit 0)

```
PYTHONPATH=submission/code ./files/python - [inline script, 11 lines]
date
```
→
```
2 0.0628016016432495
2 0.11111111111111086
2 0.06802334113069057
4 0.06928405227502574
4 0.10887096774193539
4 0.07251690551547105
8 0.12500000000000006
8 0.12500000000000006
8 0.1249999999999995
Thu Dec 31 23:51:57 EST 2026
```

**2027-01-01T04:52:06Z** (+0:06:43) **CMD** (exit 0)

```
date; ./files/python - [inline script, 3 lines]
ls /usr/include/boost/multiprecision | head; ls .tmp; command -v python3; cat submission/code/data/scan.txt; du -sh .
```
→
```
Thu Dec 31 23:52:06 EST 2026
flint None
gmpy2 None
mpmath ModuleSpec(name='mpmath', loader=<_frozen_importlib_external.SourceFileLoader object at 0x7fcdcadd26c0>, origin='<path>', submodule_search_locations=['<path>'])
pybind11 None
complex128.hpp
complex_adaptor.hpp
[… 6 lines omitted …]
cpp_int.hpp
debug_adaptor.hpp
clicks.so
search.py
tex
<path>
43M	.
```

**2027-01-01T04:53:01Z** (+0:07:38) **MSG**

> I found explicit circuits that beat all three review values. They use two-mode squeezed pairs, with one pair spread over two groups of outputs. Their click probabilities are rational at \(\nu=2\), so I can certify the comparison exactly with a test function. I’m also running a larger Haar sample to see how often the quoted decimals occur.

**2027-01-01T04:53:02Z** (+0:07:39) **CMD** (exit 0)

```
date; cat submission/code/data/scan.txt; ls -lh submission/code/data; df -h .; ./files/python - [inline script, 3 lines]
```
→
```
Thu Dec 31 23:53:01 EST 2026
total 512
-rw-r--r-- 1 0 Dec 31 23:51 scan.txt
Filesystem                                                                    Size  Used Avail Use% Mounted on
<host>:   20T   11T  9.1T  55%
(DomainMatrix({0: {0: 1, 1: -2}, 1: {1: 1, 0: -3}}, (2, 2), ZZ), -5)
```

**2027-01-01T04:54:00Z** (+0:08:37) **CMD** (exit 0)

```
[wrote file submission/code/certify.py, 253 lines]
date; cat submission/code/data/scan.txt; ls -lh submission/code/data; time ./files/python submission/code/certify.py --pairs-only
```
→
```
Thu Dec 31 23:53:58 EST 2026
settings 80376 extra False
k2 hitting prefixes (before choice to restart or continue) 266
k2 and k4 hitting prefixes 2
triple hits [((491, 0, 0, 0, 0), 3, True)]
total 7.0K
-rw-r--r-- 1 162 Dec 31 23:53 scan.txt
{'k': 2, 'case': 'pairs', 'rayleigh': '15388071057446433431872048227548717/245026729491069229791712588692909180', 'lower': '0.06147843374', 'upper': '0.06147843376', 'support': 226}
{'k': 4, 'case': 'pairs', 'rayleigh': '1093554425262792658696259/15783638360555099420040600', 'lower': '0.06706412996', 'upper': '0.06706412998', 'support': 100}
{'k': 8, 'case': 'pairs', 'rayleigh': '1/8', 'lower': '0.12499999999', 'upper': '0.12500000001', 'support': 16}
real	0m2.221s
```

**2027-01-01T04:54:14Z** (+0:08:51) **CMD** (exit 0)

```
date; PYTHONPATH=submission/code ./files/python - [inline script, 9 lines]
cat submission/code/data/scan.txt; ls submission/code/data; date
```
→
```
Thu Dec 31 23:54:13 EST 2026
2 [0.08864710032578782, 0.09283002440274046, 0.08971031259306517] 0.08865
4 [0.10614095725199535, 0.1139292279665769, 0.12132898488164412] 0.10614
8 [0.1560372210605293, 0.15971790717616097, 0.1559327177232115] 0.15593
settings 80376 extra False
k2 hitting prefixes (before choice to restart or continue) 266
k2 and k4 hitting prefixes 2
triple hits [((491, 0, 0, 0, 0), 3, True)]
scan.txt
Thu Dec 31 23:54:14 EST 2026
```

**2027-01-01T04:54:18Z** (+0:08:55) **MSG**

> I reproduced all three quoted gaps with one protocol. NumPy’s `default_rng(491)` generates three consecutive Haar circuits for each of \(k=2,4,8\), and the minimum in each group rounds to the review value. The digest doesn’t identify the seed, so I’ll document this as a matching reconstruction and include all nine gaps.

**2027-01-01T04:54:29Z** (+0:09:06) **CMD** (exit 0)

```
[wrote file submission/code/review_scan.py, 83 lines]
date; time ./files/python submission/code/review_scan.py >submission/code/data/scan.txt && time ./files/python submission/code/review_scan.py --extra >>submission/code/data/scan.txt; cat submission/code/data/scan.txt; date
```
→
```
Thu Dec 31 23:51:36 EST 2026
real	1m27.599s
real	1m25.804s
settings 80376 extra False
k2 hitting prefixes (before choice to restart or continue) 266
k2 and k4 hitting prefixes 2
triple hits [((491, 0, 0, 0, 0), 3, True)]
settings 51840 extra True
k2 hitting prefixes (before choice to restart or continue) 166
k2 and k4 hitting prefixes 0
triple hits []
Thu Dec 31 23:54:29 EST 2026
```

**2027-01-01T04:54:39Z** (+0:09:16) **CMD** (exit 0)

```
[wrote file submission/code/haar_batch.py, 58 lines]
time ./files/python submission/code/haar_batch.py >.tmp/haar.log; date
```
→
```
Thu Dec 31 23:52:54 EST 2026
real	1m45.582s
Thu Dec 31 23:54:39 EST 2026
```

**2027-01-01T04:55:25Z** (+0:10:02) **CMD** (exit 0)

```
[wrote file .tmp/update_cert.py, 94 lines]
./files/python .tmp/update_cert.py; date; time ./files/python submission/code/certify.py --generate
```
→
```
Thu Dec 31 23:55:15 EST 2026
{'k': 2, 'case': 'pairs', 'rayleigh': '15388071057446433431872048227548717/245026729491069229791712588692909180', 'lower': '0.06147843374', 'upper': '0.06147843376', 'support': 226}
{'k': 4, 'case': 'pairs', 'rayleigh': '1093554425262792658696259/15783638360555099420040600', 'lower': '0.06706412996', 'upper': '0.06706412998', 'support': 100}
{'k': 8, 'case': 'pairs', 'rayleigh': '1/8', 'lower': '0.12499999999', 'upper': '0.12500000001', 'support': 16}
{'k': 2, 'case': 'review1', 'lower': '0.08864710032', 'upper': '0.08864710034', 'support': 256}
{'k': 2, 'case': 'review2', 'lower': '0.09283002439', 'upper': '0.09283002441', 'support': 256}
{'k': 2, 'case': 'review3', 'lower': '0.08971031258', 'upper': '0.08971031260', 'support': 256}
[… 3 lines omitted …]
{'k': 8, 'case': 'review1', 'lower': '0.15603722105', 'upper': '0.15603722107', 'support': 256}
{'k': 8, 'case': 'review2', 'lower': '0.15971790717', 'upper': '0.15971790719', 'support': 256}
{'k': 8, 'case': 'review3', 'lower': '0.15593271771', 'upper': '0.15593271773', 'support': 256}
{'k': 2, 'case': 'batch_min', 'lower': '0.06928915551', 'upper': '0.06928915553', 'support': 256}
{'k': 4, 'case': 'batch_min', 'lower': '0.09578493350', 'upper': '0.09578493352', 'support': 256}
{'k': 8, 'case': 'batch_min', 'lower': '0.14280328298', 'upper': '0.14280328300', 'support': 256}
real	0m9.979s
```

**2027-01-01T04:56:02Z** (+0:10:39) **CMD** (exit 0)

```
[appended to file NOTES.md, 3 lines]
ls -l submission/code/data; du -sh .
```
First lines of `NOTES.md` (3 lines):
```
## 23:56 EST — reconstructed spectrum protocol and exact certificates
Single NumPy default_rng(491), three consecutive complex square Gaussian QR frames per k=2,4,8, first k columns. The three minima round exactly as quoted (trials 1, 1, 3). This is a reconstruction, not attributable prove
```
→
```
Thu Dec 31 23:56:01 EST 2026
total 42
-rw-r--r-- 1 4854 Dec 31 23:54 haar.json
-rw-r--r-- 1 42195 Dec 31 23:55 qr_inputs.json
-rw-r--r-- 1 295 Dec 31 23:54 scan.txt
44M	.
```

**2027-01-01T04:56:54Z** (+0:11:31) **MSG**

> The nine reconstructed examples now have integer-checked gap intervals of width \(2\times10^{-11}\). The check starts from the generated Gaussian matrices and treats their entries as exact binary fractions. Next I’ll optimize over unitaries, then check the best candidates against the actual click law.

**2027-01-01T04:56:56Z** (+0:11:33) **CMD** (exit 0)

```
[wrote file submission/code/optimize.py, 130 lines]
date; PYTHONPATH=submission/code ./files/python - [inline script, 6 lines]
```
→
```
Thu Dec 31 23:56:54 EST 2026
[3.4404541715549186e-11, 1.7009649765087342e-11, 7.24576739753735e-11, 2.172128163370913e-11, 5.422332548243869e-11]
{'seed': 452, 'smoothed': 0.061478433804385, 'initial': 0.09071740845439558, 'steps': 20, 'evals': 25, 'message': 'CONVERGENCE: NORM OF PROJECTED GRADIENT <= PGTOL', 'gradinf': 6.802124696836387e-10}
[[0.   0.   0.25 0.25 0.25 0.   0.   0.25]
 [0.   0.   0.25 0.25 0.25 0.   0.   0.25]
 [0.25 0.25 0.   0.   0.   0.25 0.25 0.  ]
 [0.25 0.25 0.   0.   0.   0.25 0.25 0.  ]
[… 15 lines omitted …]
 [0.013 0.098 0.006 0.    0.718 0.02  0.688 0.   ]
 [0.209 0.006 0.024 0.    0.013 0.977 0.013 0.   ]
 [0.    0.    0.    0.    0.    0.    0.    1.   ]
 [0.011 0.718 0.013 0.    0.432 0.006 0.545 0.   ]
 [0.208 0.02  0.977 0.    0.006 0.026 0.003 0.   ]
 [0.013 0.688 0.013 0.    0.545 0.003 0.479 0.   ]
 [0.    0.    0.    1.    0.    0.    0.    0.   ]]
```

**2027-01-01T04:57:17Z** (+0:11:54) **CMD** (exit 0)

```
date; time ./files/python submission/code/optimize.py --starts 64 --workers 5
```
→
```
Thu Dec 31 23:57:06 EST 2026
gradient error [3.4404541715549186e-11, 1.7009649765087342e-11, 7.24576739753735e-11, 2.172128163370913e-11, 5.422332548243869e-11]
search 8.655966151505709
8 2 2.0 1638028 0.0614784337516433 0.06147843380438467 6.394617379818512e-35
8 4 2.0 1658004 0.06706412996796851 0.06706413003458112 5.431736876783408e-35
8 8 2.0 1698054 0.11677377855022653 0.11677377865883132 3.1083220211196115e-36
real	0m10.940s
```

**2027-01-01T04:57:50Z** (+0:12:27) **CMD** (exit 0)

```
date; PYTHONPATH=submission/code ./files/python - [inline script, 7 lines]
sed -i 's/SCALE = 1 [inline script, 1 lines]
```
→
```
Thu Dec 31 23:57:32 EST 2026
2 [(0.0614784, 40), (0.0628981, 24)]
[[0.     0.     0.0625 0.0625 0.0625 0.     0.0625 0.    ]
 [0.     0.     0.0625 0.0625 0.0625 0.     0.0625 0.    ]
 [0.0625 0.0625 0.     0.     0.     0.0625 0.     0.0625]
 [0.0625 0.0625 0.     0.     0.     0.0625 0.     0.0625]
 [0.0625 0.0625 0.     0.     0.     0.0625 0.     0.0625]
[… 21 lines omitted …]
real	0m16.592s
{'k': 4, 'case': 'batch_min', 'lower': '0.09578493350', 'upper': '0.09578493352', 'support': 256}
{'k': 8, 'case': 'batch_min', 'lower': '0.14280328298', 'upper': '0.14280328300', 'support': 256}
{'k': 2, 'case': 'LBFGS', 'lower': '0.06147843374', 'upper': '0.06147843376', 'support': 256}
{'k': 4, 'case': 'LBFGS', 'lower': '0.06706412996', 'upper': '0.06706412998', 'support': 256}
{'k': 8, 'case': 'LBFGS', 'lower': '0.11677377854', 'upper': '0.11677377856', 'support': 256}
Thu Dec 31 23:57:50 EST 2026
```

**2027-01-01T04:58:27Z** (+0:13:04) **CMD** (exit 0)

```
[wrote file .tmp/next.log, 1 lines]
ls -lh submission/code/data
```
→
```
Thu Dec 31 23:58:27 EST 2026
Fri Jan  1 04:58:27 UTC 2027
total 83K
-rw-r--r-- 1 2.4K Dec 31 23:57 certified.json
-rw-r--r-- 1 4.8K Dec 31 23:54 haar.json
-rw-r--r-- 1 48K Dec 31 23:57 optim.json
-rw-r--r-- 1 12K Dec 31 23:57 optimized_qr.json
-rw-r--r-- 1 42K Dec 31 23:55 qr_inputs.json
-rw-r--r-- 1 295 Dec 31 23:54 scan.txt
```

**2027-01-01T04:59:50Z** (+0:14:27) **MSG**

> The optimization found gaps of about 0.06148, 0.06706, and 0.11677 at \(m=8,\nu=2\). All three passed the integer checks. I also found a way to extend the list bound to fixed photon number. S1 controls fluctuations at each circuit, which matters because the event we condition on has probability only of order \(m^{-1/2}\).

**2027-01-01T05:00:27Z** (+0:15:04) **MSG**

> The exact sector checks passed for 90 sectors at three squeezing strengths. Two independent amplitude calculations agreed on every occupation and mask. The conditioning inequality also passed 25,740 rational four-outcome tests, including zero acceptance probability. The tests confirm that the factor of two in the proposed TV bound can be removed.

**2027-01-01T05:02:04Z** (+0:16:41) **CMD** (exit 0)

```
date; which pdflatex; pdflatex --version | head; kpsewhich article.cls; kpsewhich amsmath.sty; which tectonic; tectonic --version; ls -l ~/.cache/Tectonic 2>/dev/null; du -sh ~/.cache/Tectonic ~/.cache/tectonic 2>/dev/null; ls -la <path> |  …
```
→
```
Fri Jan  1 00:02:04 EST 2027
<path>
pdfTeX 3.141592653-2.6-1.40.25 (TeX Live 2023)
kpathsea version 6.3.5
Copyright 2023 Han The Thanh (pdfTeX) et al.
There is NO warranty.  Redistribution of this software is
covered by the terms of both the pdfTeX copyright and
[… 36 lines omitted …]
| `app_weight` | Coherent cutoffs, W7, F14 full and reduced derivative, W2–W5 with the separate third occupation window and pinned overlap. |
| `app_transfer` | T1–T9. Includes the integration measure, clipped logs, phase-uniform localization, restricted divergence, joint window removal, acceptance and total error. |
| `app_spin` | Strict spin region and a local analytic proof near transition, empirically tuned input tilt, measurement and moment bounds. |
| `app_rect` | Rectangular harmonic reduction and W9 truncation for unequal counts. |
| `app_cost` | W11 via an analytic sum in the Fischer norm and Gaussian contraction. Closes the informative theorem on the strict spin region and extends it to the total. |
| `app_cert` | W8 for the entire informative region. Includes both phase charts, analytic limit, rounding and coverage for the replacement interval code. |
| `app_access` | Local uniformity, finite covers, near-minimal mean precision, Gaussian perturbation and polar projection for logarithmic data. |
```

**2027-01-01T05:02:20Z** (+0:16:57) **CMD** (exit 0)

```
[wrote file .tmp/tex/test.tex, 5 lines]
XDG_CACHE_HOME="$PWD/.tmp/cache" XDG_CONFIG_HOME="$PWD/.tmp/config" tectonic --only-cached .tmp/tex/test.tex | tail -15; ls -la .tmp/tex; date
```
→
```
Fri Jan  1 00:02:10 EST 2027
warning: internal consistency problem when checking if test.bbl changed
warning: internal consistency problem when checking if test.bbl changed
warning: internal consistency problem when checking if test.bbl changed
warning: internal consistency problem when checking if test.bbl changed
warning: internal consistency problem when checking if test.bbl changed
warning: internal consistency problem when checking if test.bbl changed
[… 13 lines omitted …]
note: Skipped writing 4 intermediate files (use --keep-intermediates to keep them)
total 22
drwxr-xr-x 2 4 Jan  1 00:02 .
drwxr-xr-x 5 16 Jan  1 00:02 ..
-rw-r--r-- 1 2666 Jan  1 00:02 test.pdf
-rw-r--r-- 1 169 Jan  1 00:02 test.tex
Fri Jan  1 00:02:20 EST 2027
```

**2027-01-01T05:02:23Z** (+0:17:00) **MSG**

> I’m drafting the replacement text with two input options. The basic reduction uses the joint sampler’s mean reading. A second version computes the auxiliary mean \(n/k\) from the supplied counts and uses the paper’s compact-uniformity and critical-band guarantees. I’ll identify exactly where those extra hypotheses enter.

**2027-01-01T05:04:16Z** (+0:18:53) **CMD** (exit 0)

```
[wrote file submission/writeup.tex, 208 lines]
date; wc -c submission/writeup.tex
```
→
```
Fri Jan  1 00:04:16 EST 2027
16597 submission/writeup.tex
```

**2027-01-01T05:06:29Z** (+0:21:06) **MSG**

> The fixed-total proof now includes an explicit finite-size lower bound on the event probability and a cap that handles zero acceptance. For S1, I’ll give both the original constant check and the stronger proof. The stronger proof also explains why the gap can scale as \(1/[m(1+\nu)]\) when squeezing grows.

**2027-01-01T05:07:55Z** (+0:22:32) **MSG**

> I’ve written out the local proof, including how the redraw behaves off support and why unread modes don’t enter the constant. The upper-bound examples show the order is sharp over circuits and active counts when \(m\) is large enough relative to \(\nu\). I’ll now separate the list argument’s assumptions from the sector second-moment claims.

**2027-01-01T05:08:27Z** (+0:23:04) **MSG**

> The list proof now gives finite-size inequalities in both directions. The lower bound allows correlated entries and circuit-dependent choice of index. The converse uses exact probabilities and unrestricted computation. It also returns a listed entry on timeout, so it stays within the same selection model.

**2027-01-01T05:09:59Z** (+0:24:36) **CMD** (exit 0)

```
[wrote file submission/code/sweep.py, 191 lines]
date; time ./files/python submission/code/sweep.py >.tmp/sweep.log 2>&1; tail -18 .tmp/sweep.log
```
→
```
Fri Jan  1 00:09:53 EST 2027
real	0m5.820s
cases 1086 min gap {'kind': 'split', 'd': 12, 'k': 1, 'nu': 1000.0, 'seed': 1489710348, 'measured': 12, 'support': 4096, 'unreachable': 0, 'min_p': 9.258126193501243e-06, 'precision': 'longdouble', 'gap': 0.0082806107623 …
min ratio {'kind': 'identity', 'd': 1, 'k': 0, 'nu': 0, 'seed': 710389792, 'measured': 1, 'support': 1, 'unreachable': 0, 'min_p': 1.0, 'precision': 'longdouble', 'gap': 1.0, 'residual': 0.0, 'draft': np.float64(1.858943 …
largest residual 2.776129157755865e-12
sparse 219
unreachable 149
```

**2027-01-01T05:11:18Z** (+0:25:55) **MSG**

> The sweep finished 1,086 cases through 12 modes. It included sparse supports, cases with unreachable auxiliary masks, unequal squeezing, and partially observed circuits. Every computed gap exceeded both bounds. I’m checking additional finite identities in Lean and running the slower integer certificates for the largest examples.

**2027-01-01T05:11:18Z** (+0:25:55) **CMD** (exit 0)

```
[wrote file submission/code/W6.lean, 152 lines]
date; bash .tmp/testlean.sh; head -110 .tmp/lean_w6.log; date
```
→
```
Fri Jan  1 00:11:18 EST 2027
bash: .tmp/testlean.sh: No such file or directory
head: cannot open '.tmp/lean_w6.log' for reading: No such file or directory
Fri Jan  1 00:11:18 EST 2027
```

**2027-01-01T05:11:40Z** (+0:26:17) **CMD** (exit 0)

```
date; cp submission/writeup.tex .tmp/tex/draft.tex; echo '\end{document}' >>.tmp/tex/draft.tex; XDG_CACHE_HOME="$PWD/.tmp/cache" XDG_CONFIG_HOME="$PWD/.tmp/config" tectonic --only-cached --keep-logs .tmp/tex/draft.tex >.tmp/tex/draftcompile …
```
→
```
Fri Jan  1 00:11:38 EST 2027
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "draft.aux" changed ...
error: draft.tex:71: LaTeX Error: Undefined color `blue!45!black'.
See the LaTeX manual or LaTeX Companion for explanation.
Type  H <return>  for immediate help
note: Writing `.tmp/tex/draft.log` (13.25 KiB)
error: halted on potentially-recoverable error as specified
```

**2027-01-01T05:11:56Z** (+0:26:33) **CMD** (exit 0)

```
tail -12 submission/code/W6.lean; sed -i '/^PY$/,$d' submission/code/W6.lean
[wrote file .tmp/testlean.sh, 6 lines]
date; bash .tmp/testlean.sh; head -130 .tmp/lean_w6.log; date
```
→
```
#print axioms W6.fiber
#print axioms W6.positive_redraw
#print axioms W6.block
PY
sed -i '$ { /^PY$/d; }' submission/code/W6.lean
cat >.tmp/testlean.sh <<'EOF'
set -e
[… 6 lines omitted …]
real	0m32.950s
'W6.conditional_max' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.cap' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.fiber' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.positive_redraw' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.block' depends on axioms: [propext, Classical.choice, Quot.sound]
Fri Jan  1 00:11:56 EST 2027
```

**2027-01-01T05:12:50Z** (+0:27:27) **CMD** (exit 0)

```
date; ./files/python - [inline script, 32 lines]
bash .tmp/testlean.sh; cat .tmp/lean_w6.log; date
```
→
```
Fri Jan  1 00:12:19 EST 2027
real	0m30.433s
'W6.conditional_max' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.cap' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.fiber' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.positive_redraw' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.block' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.list_hit' depends on axioms: [propext, Classical.choice, Quot.sound]
Fri Jan  1 00:12:50 EST 2027
```

**2027-01-01T05:13:03Z** (+0:27:40) **CMD** (exit 0)

```
date; cp .tmp/lean_w6.log submission/code/data/lean.txt; ls -lh submission/code/data; tail -3 .tmp/cert12_{6,12}.log; ./files/python - [inline script, 6 lines]
pdfinfo .tmp/tex/draft.pdf | head -18
pdftotext -layout .tmp/tex/draft.pdf .tmp/draft.txt; head -65 .tmp/draft.txt
```
→
```
Fri Jan  1 00:13:03 EST 2027
total 355K
-rw-r--r-- 1 2.4K Dec 31 23:57 certified.json
-rw-r--r-- 1 4.8K Dec 31 23:54 haar.json
-rw-r--r-- 1 5.1K Jan  1 00:01 large_10_2.json
-rw-r--r-- 1 6.2K Jan  1 00:07 large_11_4.json
-rw-r--r-- 1 441 Jan  1 00:13 lean.txt
[… 78 lines omitted …]
vacua, with ﬁxed phases and any common positive squeezing. The bit cost on every string and coin
sequence is polynomial in m and the tolerance lengths, for the ﬁxed tuple. Suﬃcient circuit precision
per real component is
                               3 log2 (m + 1) + 2 log2 (1/(ϵδ)) + O(1)
fractional places. With Proposition A the count data suﬃce to construct the auxiliary mean reading
internally. Alternatively, use a supplied reading of ν = ρ/α at the inner precision. The proof is in
Sec. 1.1.
```

**2027-01-01T05:13:19Z** (+0:27:56) **CMD** (exit 0)

```
date; head -6 submission/code/data/large_10_2.json; tail -n 4 .tmp/cert12_6.log; tail -n 4 .tmp/cert12_12.log; cat submission/code/large_cert.py; du -sh .
```
→
```
Fri Jan  1 00:13:19 EST 2027
{
 "m": 10,
 "k": 2,
 "lower": "0.07308427746",
 "upper": "0.07308427748",
 "support": 1024,
[… 30 lines omitted …]
    res = c.enclose(lo,hi)
    print(res,round(perf_counter()-start,2),flush=True)
    path.write_text(json.dumps(dict(m=m,k=k,**res,qr=spec),indent=1)+'\n')
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Do not disable assertions')
    run(*map(int,sys.argv[1:]))
97M	.
```

**2027-01-01T05:14:22Z** (+0:28:59) **CMD** (exit 0)

```
[wrote file submission/code/rankone.py, 73 lines]
time ./files/python submission/code/rankone.py >.tmp/rankone.log 2>&1; tail -25 .tmp/rankone.log; date
```
→
```
Fri Jan  1 00:14:04 EST 2027
==> .tmp/hard12.log <==
==> .tmp/hard2.log <==
real	0m18.709s
8 uniform 0.131833586369822 best from random starts 0.13183358636982156
10 uniform 0.1058245641639689 best from random starts 0.10582456416396768
12 uniform 0.08851457758407322 best from random starts 0.08851457758407255
Fri Jan  1 00:14:22 EST 2027
```

**2027-01-01T05:14:23Z** (+0:29:00) **MSG**

> Six finite lemmas passed Lean, covering the conditioning and cap inequalities, posterior variance, positivity, a norm comparison, and the list hit bound. One numerical issue surfaced in the wider search. Adding a tiny uniform floor to stabilize optimization changed some low-brightness gaps substantially. I’m rerunning those cases without a floor.

**2027-01-01T05:14:23Z** (+0:29:00) **CMD** (exit 0)

```
date; cat .tmp/rankone.log; head .tmp/hard2.log; head .tmp/hard12.log; ./files/python - [inline script, 15 lines]
date
```
→
```
Fri Jan  1 00:14:23 EST 2027
8 uniform 0.131833586369822 best from random starts 0.13183358636982156
10 uniform 0.1058245641639689 best from random starts 0.10582456416396768
12 uniform 0.08851457758407322 best from random starts 0.08851457758407255
all exact input bounds 12 2 40.76 2.4068091716431952e-48
diagnostic gap (0.037786139816094466, 1.5304324530850464e-12)
row 0 of 4096 elapsed 0.0
row 256 of 4096 elapsed 0.8
Fri Jan  1 00:14:23 EST 2027
```

**2027-01-01T05:16:04Z** (+0:30:41) **MSG**

> The search without a floor converged to equal splitting in all three weak-squeezer cases. At 12 modes and \(\nu=0.2\), the gap was about 0.08851. I’ll report this alongside the smoothing discrepancy and keep the numerical search results separate from the proofs.

**2027-01-01T05:16:04Z** (+0:30:41) **CMD** (exit 0)

```
date; ./files/python - [inline script, 5 lines]
ls submission/code/data/forms.json; tail -6 .tmp/hard2.log; du -sh .
```
→
```
Fri Jan  1 00:16:04 EST 2027
8 0.13183358636982156 0.13183358636982234 2.5204525383459853e-08
10 0.10582456416396768 0.10582456416397035 8.052336414321459e-08
12 0.08851457758407255 0.08851457758407388 2.7976413685681933e-08
ls: cannot access 'submission/code/data/forms.json': No such file or directory
row 0 of 4096 elapsed 0.0
row 256 of 4096 elapsed 0.8
row 512 of 4096 elapsed 5.3
row 768 of 4096 elapsed 17.6
row 1024 of 4096 elapsed 41.2
row 1280 of 4096 elapsed 80.8
98M	.
```

**2027-01-01T05:16:44Z** (+0:31:21) **CMD** (exit 0)

```
[wrote file submission/code/forms.py, 100 lines]
date; time ./files/python submission/code/forms.py
```
→
```
Fri Jan  1 00:15:40 EST 2027
circuits 27
largest energy / bound 0.5467462673561689
largest stable squared cost / m pi 1.1296181273332773
real	1m4.076s
```

**2027-01-01T05:17:21Z** (+0:31:58) **CMD** (exit 0)

```
./files/python - [inline script, 14 lines]
[appended to file submission/writeup.tex, 73 lines]
date
```
→
```
Fri Jan  1 00:17:21 EST 2027
```

**2027-01-01T05:18:22Z** (+0:32:59) **MSG**

> I found a useful boundary case for the paper. With three modes and two photons, a legal squeezed-vacuum sector can have only the masks \(\{1\}\) and \(\{2,3\}\). The local chain cannot move between them. I’ve added the example to explain why fixed-total sampling uses rejection from the joint sampler.

**2027-01-01T05:18:26Z** (+0:33:03) **CMD** (exit 0)

```
[appended to file submission/writeup.tex, 62 lines]
date; sed -i 's/the first inequality with the final TV bound in/equality with the final TV bound in/' submission/writeup.tex
export XDG_CACHE_HOME="$PWD/.tmp/cache" XDG_CONFIG_HOME="$PWD/.tmp/config"; tectonic --only-cached --outdir .tmp/tex --keep-logs submission/writeup.tex >.tmp/tex/w.log 2>&1; cat .tmp/tex/w.log; date
```
→
```
Fri Jan  1 00:18:23 EST 2027
note: using only cached resource files
note: Running TeX ...
warning: writeup.tex:545: Overfull \hbox (3.67471pt too wide) in paragraph at lines 544--545
note: Rerunning TeX because "writeup.out" changed ...
warning: writeup.tex:545: Overfull \hbox (3.67471pt too wide) in paragraph at lines 544--545
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
note: Running xdvipdfmx ...
note: Writing `.tmp/tex/writeup.log` (14.08 KiB)
note: Writing `.tmp/tex/writeup.pdf` (172.61 KiB)
note: Skipped writing 2 intermediate files (use --keep-intermediates to keep them)
Fri Jan  1 00:18:26 EST 2027
```

**2027-01-01T05:18:32Z** (+0:33:09) **CMD** (exit 0)

```
date; grep -n -E 'positive-error|equality with|::|[;]' submission/writeup.tex; nl -ba submission/writeup.tex | sed -n '530,560p'; grep -n -C2 'Overfull' .tmp/tex/writeup.log; cat .tmp/hard2.log | tail -4; pdfinfo .tmp/tex/writeup.pdf | head …
```
→
```
Fri Jan  1 00:18:32 EST 2027
526:with zero coefficients omitted. This follows by differentiating $F$. The weight is the vacuum probability times $|d_x|^2/\prod_jx_j!$. At $\lambda=3/5,4/5,12/13$ the vacuum factors and squared weights are rational. A …
   530	\begin{equation}
   531	 F(A)=\Pr(S\subseteq A)
   532	 =\|u_A\|^2=
   533	 \frac{\prod_j(1+\sinh^2 r_j)^{-1/2}}
   534	      {\sqrt{\det(I-B_A^* B_A)}} .
[… 72 lines omitted …]
420: \label{eq:list-low}
433: \label{eq:list-high}
477: \label{eq:fixed-information}
486:\label{sec:legacy}
518:\label{sec:calculations}
535: \label{eq:finite-clicks}
596:\label{sec:integer}
```

**2027-01-01T05:19:02Z** (+0:33:39) **CMD** (exit 0)

```
[wrote file .tmp/polish.py, 21 lines]
./files/python .tmp/polish.py; date; rg -n 'underline|extra.*place' submission/writeup.tex; tail -4 .tmp/hard2.log
```
→
```
Fri Jan  1 00:19:02 EST 2027
151: \underline b_m=b_0\,2^{-\lceil(\log_2 m)/2\rceil}.
155: b_0/(2\sqrt m)<\underline b_m\le b(y).\label{eq:fixed-floor}
181: \epsilon'=\epsilon \underline b_m/2,\qquad \delta'=\delta,\qquad
182: R_*=\lceil\log_2(2/(\epsilon\delta))\rceil/\underline b_m .
185:Both tolerances are dyadic and at least $(cb_0/4)(m+1)^{-a-1/2}$. Use the theorem with these new fixed lower-bound parameters. The integer cap is computed by bit comparisons, and $w\le e^{-\underline b_mR_*}\le\epsil …
207:In all cases use the larger requested circuit length, rounding to the nearest coarser dyadic if required. At least one extra place pays for the half-unit rounding error. The extra length for the enumeration test fits …
row 1024 of 4096 elapsed 41.2
row 1280 of 4096 elapsed 80.8
row 1536 of 4096 elapsed 163.6
row 1792 of 4096 elapsed 242.5
```

**2027-01-01T05:20:08Z** (+0:34:45) **CMD** (exit 0)

```
[wrote file submission/code/integrate.py, 87 lines]
date; python3 submission/code/integrate.py >.tmp/path.txt && cat .tmp/path.txt; date
```
→
```
Fri Jan  1 00:20:08 EST 2027
.tmp/integrated-yzjhmrdh/paper
Fri Jan  1 00:20:08 EST 2027
```

**2027-01-01T05:20:24Z** (+0:35:01) **CMD** (exit 0)

```
date; export XDG_CACHE_HOME="$PWD/.tmp/cache" XDG_CONFIG_HOME="$PWD/.tmp/config"; tectonic --only-cached --keep-logs --keep-intermediates "$(cat .tmp/path.txt)/main.tex" >.tmp/integrated.log 2>&1; grep -Ei 'overfull|underfull|error|unresolv …
```
→
```
Fri Jan  1 00:20:14 EST 2027
warning: main.tex:47: Underfull \hbox (badness 1173) in paragraph at lines 47--47
warning: main.tex:49: Underfull \hbox (badness 1231) in paragraph at lines 49--49
warning: app_cert:268: Underfull \hbox (badness 10000) in paragraph at lines 268--268
warning: app_status:36: Underfull \hbox (badness 1158) in paragraph at lines 35--36
warning: app_status:37: Underfull \hbox (badness 2173) in paragraph at lines 37--37
warning: app_status:40: Underfull \hbox (badness 4913) in paragraph at lines 40--40
[… 29 lines omitted …]
note: Writing `.tmp/integrated-yzjhmrdh/paper/main.blg` (934 B)
note: Writing `.tmp/integrated-yzjhmrdh/paper/main.bbl` (49.38 KiB)
note: Writing `.tmp/integrated-yzjhmrdh/paper/main.out` (21.37 KiB)
note: Writing `.tmp/integrated-yzjhmrdh/paper/main.aux` (52.97 KiB)
note: Writing `.tmp/integrated-yzjhmrdh/paper/main.log` (20.53 KiB)
note: Writing `.tmp/integrated-yzjhmrdh/paper/main.pdf` (871.45 KiB)
Fri Jan  1 00:20:24 EST 2027
```

**2027-01-01T05:20:35Z** (+0:35:12) **CMD** (exit 0)

```
date; P="$(cat .tmp/path.txt)"; grep -iE 'warning|error|unresolved|undefined|multiply defined|duplicated|float too|overfull|missing character' "$P/main.log" | head -35; cat "$P/main.blg" | head -22; grep -E 'newlabel\{(thm:gap|lem:S1|eq:nbh …
```
→
```
Fri Jan  1 00:20:34 EST 2027
Package: infwarerr 2019/12/03 v1.5 Providing info/warning/error messages (HO)
This is BibTeX, Version 0.99d
Capacity: max_strings=35307, hash_size=35307, hash_prime=30011
The top-level auxiliary file: main.aux
The style file: apsrev4-2.bst
Database file #1: mainNotes.bib
[… 31 lines omitted …]
2154:Proposition 9 (Statistical transition and scope of the list bound). Fix 0 < α ≤ 1, 0 < ν < ∞, k = dαme, ρ = αν
2157:among its entries. The selector can use U , the whole list and arbitrary additional information and randomness, but
2226:   Joint output. Under the true joint law the additional log likelihood is log PU (n | S) − log P (n | S). Its expected
row 1280 of 4096 elapsed 81.9
row 1536 of 4096 elapsed 140.1
row 1792 of 4096 elapsed 220.9
row 2048 of 4096 elapsed 326.9
```

**2027-01-01T05:21:03Z** (+0:35:40) **MSG**

> The four replacement blocks compile in a scratch copy of the full RevTeX paper. The new corollary is numbered 5 there, and the existing gap and list results move to 7 and 9. Their labels still resolve. I’m checking the surrounding text and status table for claims that need to track those changes.

**2027-01-01T05:21:41Z** (+0:36:18) **CMD** (exit 0)

```
[wrote file .tmp/final_tweaks.py, 22 lines]
./files/python .tmp/final_tweaks.py; date; python3 submission/code/integrate.py >.tmp/path2.txt; grep -n 'Proof of Corollary' submission/writeup.tex; cat .tmp/path2.txt
```
→
```
Fri Jan  1 00:21:41 EST 2027
Fri Jan  1 00:21:41 EST 2027
89:\noindent\emph{Proof of Corollary~\ref{cor:fixed}.}\quad
.tmp/integrated-yd3nsrb5/paper
```

**2027-01-01T05:22:13Z** (+0:36:50) **CMD** (exit 0)

```
[wrote file submission/code/make_note.py, 34 lines]
python3 submission/code/make_note.py
export XDG_CACHE_HOME="$PWD/.tmp/cache" XDG_CONFIG_HOME="$PWD/.tmp/config"
for paper in local_gap writeup; do tectonic --only-cached --keep-logs --outdir .tmp/tex "submission/$paper.tex" >".tmp/tex/$paper-build.log" 2>&1 && cp ".tmp/tex/$paper.pdf" submission && pdfinfo ".tmp/tex/$paper.pdf" | grep Pages; cat ".tm …
P="$(cat .tmp/path2.txt)"
tectonic --only-cached --keep-logs --keep-intermediates "$P/main.tex" >.tmp/integrated2.log 2>&1 && pdfinfo "$P/main.pdf" | grep Pages
grep -iE 'overfull|undefined|multiply|Missing|Error:' .tmp/integrated2.log "$P/main.log" | head
date
```
→
```
Fri Jan  1 00:21:59 EST 2027
Pages:           5
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "local_gap.aux" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/tex/local_gap.pdf` (76.90 KiB)
[… 5 lines omitted …]
note: Rerunning TeX because "writeup.out" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/tex/writeup.pdf` (173.59 KiB)
note: Writing `.tmp/tex/writeup.log` (13.86 KiB)
note: Skipped writing 2 intermediate files (use --keep-intermediates to keep them)
Pages:           102
Fri Jan  1 00:22:13 EST 2027
```

**2027-01-01T05:22:31Z** (+0:37:08) **CMD** (exit 0)

```
date; time ./files/python submission/code/certify.py --optimized >.tmp/cert_compact.log 2>&1; tail -4 .tmp/cert_compact.log; ls -la submission | head; date
```
→
```
Fri Jan  1 00:22:06 EST 2027
real	0m25.150s
{'k': 8, 'case': 'batch_min', 'lower': '0.14280328298', 'upper': '0.14280328300', 'support': 256}
{'k': 2, 'case': 'LBFGS', 'lower': '0.06147843374', 'upper': '0.06147843376', 'support': 256}
{'k': 4, 'case': 'LBFGS', 'lower': '0.06706412996', 'upper': '0.06706412998', 'support': 256}
{'k': 8, 'case': 'LBFGS', 'lower': '0.11677377854', 'upper': '0.11677377856', 'support': 256}
total 368
drwxr-xr-x 3 7 Jan  1 00:22 .
drwxr-xr-x 8 12 Dec 31 23:46 ..
drwxr-xr-x 4 19 Jan  1 00:21 code
-rw-r--r-- 1 78747 Jan  1 00:22 local_gap.pdf
-rw-r--r-- 1 18273 Jan  1 00:21 local_gap.tex
-rw-r--r-- 1 177753 Jan  1 00:22 writeup.pdf
-rw-r--r-- 1 63383 Jan  1 00:21 writeup.tex
Fri Jan  1 00:22:31 EST 2027
```

**2027-01-01T05:23:09Z** (+0:37:46) **MSG**

> The 18-page write-up and a separate five-page note on the gap both build offline. The note includes the examples that establish the worst-case scaling and the three-mode fixed-sector counterexample. I’m recording the exact edits and the dependencies that remain outside W6.

**2027-01-01T05:23:09Z** (+0:37:46) **CMD** (exit 0)

```
[wrote file submission/paper_changes.md, 62 lines]
date; wc -c submission/paper_changes.md
```
→
```
Fri Jan  1 00:23:09 EST 2027
Fri Jan  1 00:23:09 EST 2027
9847 submission/paper_changes.md
```

**2027-01-01T05:23:25Z** (+0:38:02) **CMD** (exit 0)

```
date; tail -n 3 .tmp/cert12_6.log; tail -n 3 .tmp/cert12_12.log; tail -n 3 .tmp/hard2.log; tail -n 3 .tmp/hard12.log; ls -lh submission/code/data; grep -E "(warning|error|overfull|undefined)" .tmp/tex/writeup-build.log | head
```
→
```
Fri Jan  1 00:23:25 EST 2027
row 3072 of 4096 elapsed 834.1
row 3328 of 4096 elapsed 1036.8
row 3584 of 4096 elapsed 1275.2
row 2816 of 4096 elapsed 562.9
row 3072 of 4096 elapsed 726.9
row 3328 of 4096 elapsed 924.8
[… 15 lines omitted …]
-rw-r--r-- 1 12K Dec 31 23:57 optimized_qr.json
-rw-r--r-- 1 42K Dec 31 23:55 qr_inputs.json
-rw-r--r-- 1 16K Jan  1 00:14 rankone.json
-rw-r--r-- 1 295 Dec 31 23:54 scan.txt
-rw-r--r-- 1 2.8K Dec 31 23:59 sectors.txt
-rw-r--r-- 1 181K Jan  1 00:09 sweep.csv
[1 line(s) removed]
```

**2027-01-01T05:24:14Z** (+0:38:51) **CMD** (exit 0)

```
[wrote file submission/verdicts.md, 53 lines]
date; wc -c submission/verdicts.md
```
→
```
Fri Jan  1 00:24:14 EST 2027
9725 submission/verdicts.md
```

**2027-01-01T05:24:36Z** (+0:39:13) **CMD** (exit 0)

```
date; head -10 submission/verdicts.md; wc -l submission/writeup.tex; du -sh .; for f in .tmp/{hard2,hard12,cert12_6,cert12_12}.log; do echo "$f"; tail -2 "$f"; done; git status --short
```
→
```
Fri Jan  1 00:24:35 EST 2027
# W6 verdicts
**Airtight within scope.** Section numbers refer to [the replacement proof](writeup.pdf). “Verified” for a new statement means that the supplied proof establishes it, with any stated premises. The more general theorems u …
## Fixed total
| Label | Verdict | Reason and proof location |
|---|---|---|
| `eq:state` (sector extraction) | verified | §1.1 expands the exponential, identifies the scalar multiplier on every even sector and computes the norm by orthogonal allocations before the passive rotation. This handles  …
[… 11 lines omitted …]
row 3584 of 4096 elapsed 1275.2
.tmp/cert12_12.log
row 3072 of 4096 elapsed 726.9
row 3328 of 4096 elapsed 924.8
?? NOTES.md
?? progress.md
?? submission/
```

**2027-01-01T05:25:42Z** (+0:40:19) **CMD** (exit 0)

```
date; sed -i 's/Passenger vacuum modes/Inactive vacuum modes/' submission/verdicts.md
sed -i '/from functools import reduce/d;/from operator import mul/d;s/import json, csv, argparse/import csv, argparse/;s/# High-precision Schur recursion. Independent complex determinants/# High-precision Schur recursion. Independent comple …
sed -i '/^import functools$/d;/^import re$/!b' submission/code/review_scan.py
[wrote file submission/code/README.md, 97 lines]
date; wc -c submission/code/README.md
```
First lines of `submission/code/README.md` (97 lines):
```
# Reproducing the W6 checks
Run from the workspace root. The scripts use the supplied Python 3.12 environment with NumPy 2.4.6, SciPy 1.17.1 and mpmath 1.3.0. There are no downloads. Use normal Python with assertions enabled. A C++17 compiler is ne
## Short replay
'''bash
mkdir -p .tmp
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
g++ -shared -fPIC -O3 -Wall -Wextra -std=c++17 submission/code/clicks.cpp -o .tmp/clicks.so
./files/python submission/code/sector_exact.py
./files/python submission/code/certify.py --optimized
./files/python submission/code/sweep.py
./files/python submission/code/forms.py
```
→
```
Fri Jan  1 00:25:42 EST 2027
Fri Jan  1 00:25:42 EST 2027
10971 submission/code/README.md
```

**2027-01-01T05:26:43Z** (+0:41:20) **MSG**

> The independent optical checks passed on 27 circuits. They used determinant derivatives for conditional energy and a separate overlap calculation for the part of the operator that preserves a mask. I’ve also documented the 21 manuscript edits and which claims rely on the joint sampler, F1/F2, or C6.

**2027-01-01T05:26:43Z** (+0:41:20) **CMD** (exit 0)

```
[wrote file submission/report.md, 65 lines]
cp submission/report.md report.md
./files/python - [inline script, 14 lines]
date
```
First lines of `submission/report.md` (65 lines):
```
# W6 report
**Verdict — airtight within the assigned scope.** Both existing results survive. I proved the fixed-total corollary assuming the stated joint sampler, obtained a stronger circuit-uniform spectral gap, and proved both sid
The main files are the [replacement proofs](writeup.pdf), [TeX source](writeup.tex), [standalone note on the local chain](local_gap.pdf), [verdict table](verdicts.md), [manuscript edits](paper_changes.md) and [replay ins
## A prescribed total
For fixed $0<\alpha\le1$, $\rho>0$ and bounded rounding, supply $k=\lceil\alpha m\rceil$ and an even $n_*=\rho m+O(1)$ before drawing the circuit. The normalized sector of the equal squeezed vacua is independent of the c
$$
\Pr(n=n_*)=\frac{1+O_{\alpha,\rho,D}(m^{-1})}{\sqrt{\pi\rho(1+\nu)m}},
\qquad D\ge |n_*-\rho m|.
$$
Section 1 gives explicit remainder and rounding constants, including the even lattice factor. It also proves the same estimate at the computable finite match $n_*/k$. The latter means that the two integer counts suffice 
For an event of true mass $p$ and estimated mass $q$, conditional TV is at most joint TV divided by $\max(p,q)$. The constant one is sharp. A coupling stopped at the first capped ideal hit handles even $q=0$. If $b$ is t
**Qualification on expected work.** The capped procedure uses $O(\sqrt m)$ calls averaged over Haar and coins, with $O(\sqrt m\log(m+1))$ calls in the worst case. Outside the exceptional fraction, the uncapped procedure 
```
→
```
Fri Jan  1 00:26:43 EST 2027
29 dict_keys(['eq:state', 'lem:C1', 'eq:pairlaw', 'cor:fixed', 'eq:fixed-guarantee', 'eq:fixed-local', 'eq:fixed-constant', 'eq:fixed-floor', 'eq:fixed-cond', 'eq:fixed-cap', 'eq:fixed-budget', 'thm:gap', 'lem:S1', 'eq:n …
Fri Jan  1 00:26:43 EST 2027
[1 line(s) removed]
```

**2027-01-01T05:27:45Z** (+0:42:22) **CMD** (exit 0)

```
[appended to file progress.md, 3 lines]
[appended to file NOTES.md, 3 lines]
date; tail -2 .tmp/cert12_6.log; tail -2 .tmp/cert12_12.log; tail -2 .tmp/hard2.log; tail -2 .tmp/hard12.log
```
First lines of `NOTES.md` (3 lines):
```
## 00:28 EST
All required files in the submission pass the format check. Main old labels unchanged in scratch RevTeX integration. Expected conditional TV proof has an independent finite Lean check via a recursion. The full check outp
```
→
```
Fri Jan  1 00:27:45 EST 2027
Fri Jan  1 00:27:45 EST 2027
row 3584 of 4096 elapsed 1275.2
row 3840 of 4096 elapsed 1549.7
row 3328 of 4096 elapsed 924.8
row 3584 of 4096 elapsed 1152.4
row 2304 of 4096 elapsed 485.3
row 2560 of 4096 elapsed 655.0
row 2304 of 4096 elapsed 475.5
row 2560 of 4096 elapsed 650.4
```

**2027-01-01T05:28:11Z** (+0:42:48) **MSG**

> That confirms the file structure only. Four 4,096-state integer checks are still running, including optimized circuits with mask probabilities below \(10^{-47}\). I’ll finish those and review the proof and result tables against the saved outputs.

**2027-01-01T05:28:41Z** (+0:43:18) **CMD** (exit 0)

```
[wrote file .tmp/integral_snippet, 60 lines]
cat .tmp/integraltest.log | head -30; date
```
→
```
intervalIntegral.integral_congr.{u_5} {E : Type u_5} [NormedAddCommGroup E] [NormedSpace ℝ E] {f g : ℝ → E}
  {μ : Measure ℝ} {a b : ℝ} (h : Set.EqOn f g [[a, b]]) : ∫ (x : ℝ) in a..b, f x ∂μ = ∫ (x : ℝ) in a..b, g x ∂μ
intervalIntegral.integral_const_mul.{u_2} {𝕜 : Type u_2} {a b : ℝ} {μ : Measure ℝ} [NormedDivisionRing 𝕜]
  [NormedAlgebra ℝ 𝕜] (r : 𝕜) (f : ℝ → 𝕜) : ∫ (x : ℝ) in a..b, r * f x ∂μ = r * ∫ (x : ℝ) in a..b, f x ∂μ
integral_pow {a b : ℝ} (n : ℕ) : ∫ (x : ℝ) in a..b, x ^ n = (b ^ (n + 1) - a ^ (n + 1)) / (↑n + 1)
Set.uIcc_of_le.{u_1} {α : Type u_1} [Lattice α] {a b : α} (h : a ≤ b) : [[a, b]] = Set.Icc a b
Real.sq_sqrt {x : ℝ} (h : 0 ≤ x) : √x ^ 2 = x
Real.sqrt_pos_of_pos {x : ℝ} : 0 < x → 0 < √x
Real.sqrt_mul {x : ℝ} (hx : 0 ≤ x) (y : ℝ) : √(x * y) = √x * √y
pow_add.{u_2} {M : Type u_2} [Monoid M] (a : M) (m n : ℕ) : a ^ (m + n) = a ^ m * a ^ n
intervalIntegral.integral_eq_sub_of_hasDerivAt.{u_3} {E : Type u_3} [NormedAddCommGroup E] [NormedSpace ℝ E] {a b : ℝ}
  [CompleteSpace E] {f f' : ℝ → E} (hderiv : ∀ x ∈ [[a, b]], HasDerivAt f (f' x) x)
  (hint : IntervalIntegrable f' volume a b) : ∫ (y : ℝ) in a..b, f' y = f b - f a
Fri Jan  1 00:28:41 EST 2027
```

**2027-01-01T05:28:43Z** (+0:43:20) **CMD** (exit 0)

```
[wrote file .tmp/lean/IntegralTest.lean, 12 lines]
source <path> export LEAN_NUM_THREADS=1; cd .tmp/lean; time lake env lean IntegralTest.lean >../integraltest.log; head -60 ../integraltest.log; date
```
→
```
Fri Jan  1 00:28:11 EST 2027
real	0m32.361s
intervalIntegral.integral_congr.{u_5} {E : Type u_5} [NormedAddCommGroup E] [NormedSpace ℝ E] {f g : ℝ → E}
  {μ : Measure ℝ} {a b : ℝ} (h : Set.EqOn f g [[a, b]]) : ∫ (x : ℝ) in a..b, f x ∂μ = ∫ (x : ℝ) in a..b, g x ∂μ
intervalIntegral.integral_const_mul.{u_2} {𝕜 : Type u_2} {a b : ℝ} {μ : Measure ℝ} [NormedDivisionRing 𝕜]
  [NormedAlgebra ℝ 𝕜] (r : 𝕜) (f : ℝ → 𝕜) : ∫ (x : ℝ) in a..b, r * f x ∂μ = r * ∫ (x : ℝ) in a..b, f x ∂μ
integral_pow {a b : ℝ} (n : ℕ) : ∫ (x : ℝ) in a..b, x ^ n = (b ^ (n + 1) - a ^ (n + 1)) / (↑n + 1)
[… 2 lines omitted …]
Real.sqrt_pos_of_pos {x : ℝ} : 0 < x → 0 < √x
Real.sqrt_mul {x : ℝ} (hx : 0 ≤ x) (y : ℝ) : √(x * y) = √x * √y
pow_add.{u_2} {M : Type u_2} [Monoid M] (a : M) (m n : ℕ) : a ^ (m + n) = a ^ m * a ^ n
intervalIntegral.integral_eq_sub_of_hasDerivAt.{u_3} {E : Type u_3} [NormedAddCommGroup E] [NormedSpace ℝ E] {a b : ℝ}
  [CompleteSpace E] {f f' : ℝ → E} (hderiv : ∀ x ∈ [[a, b]], HasDerivAt f (f' x) x)
  (hint : IntervalIntegrable f' volume a b) : ∫ (y : ℝ) in a..b, f' y = f b - f a
Fri Jan  1 00:28:43 EST 2027
```

**2027-01-01T05:29:12Z** (+0:43:49) **CMD** (exit 0)

```
[wrote file .tmp/list_edits.py, 17 lines]
python3 .tmp/list_edits.py; date
```
→
```
Fri Jan  1 00:29:12 EST 2027
W6second.lean:186:10: error: Tactic `rewrite` failed: Did not find an occurrence of the pattern
  (?a * ?b) ^ ?n
in the target expression
  (fun x => (√(↑n + 1) * √x ^ n) ^ 2) x = (fun x => (↑n + 1) * x ^ n) x
n : ℕ
x : ℝ
[… 8 lines omitted …]
'W6.norm_J' depends on axioms: [propext, sorryAx, Classical.choice, Quot.sound]
'W6.lowering_J' depends on axioms: [propext, Classical.choice, Quot.sound]
row 2560 of 4096 elapsed 655.0
row 2816 of 4096 elapsed 861.8
row 3584 of 4096 elapsed 1275.2
row 3840 of 4096 elapsed 1549.7
Fri Jan  1 00:29:12 EST 2027
```

**2027-01-01T05:29:19Z** (+0:43:56) **CMD** (exit 0)

```
cp submission/code/W6.lean .tmp/lean/W6first.lean; ./files/python - [inline script, 4 lines]
[wrote file .tmp/checksecond.sh, 5 lines]
date; bash .tmp/checksecond.sh; date
```
→
```
Fri Jan  1 00:28:48 EST 2027
real	0m31.882s
W6second.lean:186:10: error: Tactic `rewrite` failed: Did not find an occurrence of the pattern
  (?a * ?b) ^ ?n
in the target expression
  (fun x => (√(↑n + 1) * √x ^ n) ^ 2) x = (fun x => (↑n + 1) * x ^ n) x
n : ℕ
[… 5 lines omitted …]
'W6.fiber' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.positive_redraw' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.block' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.list_hit' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.norm_J' depends on axioms: [propext, sorryAx, Classical.choice, Quot.sound]
'W6.lowering_J' depends on axioms: [propext, Classical.choice, Quot.sound]
Fri Jan  1 00:29:19 EST 2027
```

**2027-01-01T05:29:56Z** (+0:44:33) **CMD** (exit 0)

```
date; sed -i '186i\      dsimp only' .tmp/lean/W6second.lean; bash .tmp/checksecond.sh; date
```
→
```
Fri Jan  1 00:29:23 EST 2027
real	0m33.424s
'W6.conditional_max' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.cap' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.fiber' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.positive_redraw' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.block' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.list_hit' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.norm_J' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.lowering_J' depends on axioms: [propext, Classical.choice, Quot.sound]
Fri Jan  1 00:29:56 EST 2027
```

**2027-01-01T05:31:30Z** (+0:46:07) **CMD** (exit 0)

```
date; head -60 .tmp/second.log; tail -n 3 .tmp/{*hard*.log,cert12*.log}; cat NOTES.md; cat progress.md
```
→
```
Fri Jan  1 00:31:30 EST 2027
'W6.conditional_max' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.cap' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.fiber' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.positive_redraw' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.block' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.list_hit' depends on axioms: [propext, Classical.choice, Quot.sound]
[… 32 lines omitted …]
Ran two exact occupation methods, a rational TV grid, 1086 circuit checks, 64 restarts at each of three main parameter points and 24 restarts on 60 more points. A smoothed search can badly mislead for one weak squeezer,  …
## 00:28 EST
All required files in the submission pass the format check. Main old labels unchanged in scratch RevTeX integration. Expected conditional TV proof has an independent finite Lean check via a recursion. The full check outp …
## 2026-12-31 23:46 EST
## 2027-01-01 00:28 EST
[2 line(s) removed]
```

**2027-01-01T05:31:40Z** (+0:46:17) **MSG**

> Lean now verifies the two one-mode integrals behind the optical proof, bringing the total to eight checked lemmas. I’ll update the manuscript notes to distinguish those checks from the operator argument, which still needs human review.

**2027-01-01T05:32:12Z** (+0:46:49) **CMD** (exit 0)

```
cat .tmp/testlean.sh; cp .tmp/lean/W6second.lean submission/code/W6.lean; bash .tmp/testlean.sh
```
→
```
set -e
cp submission/code/W6.lean .tmp/lean/W6.lean
source <path>
export LEAN_NUM_THREADS=1
cd .tmp/lean
time lake env lean W6.lean > ../lean_w6.log 2>&1
real	0m39.541s
```

**2027-01-01T05:32:16Z** (+0:46:53) **CMD** (exit 0)

```
[wrote file .tmp/scale_cert.py, 14 lines]
./files/python .tmp/scale_cert.py
[wrote file submission/code/large_cert.py, 30 lines]
date; time ./files/python submission/code/large_cert.py 12 6 >.tmp/cert12_6.log 2>&1; tail .tmp/cert12_6.log; date
```
→
```
Fri Jan  1 00:00:57 EST 2027
real	31m19.182s
row 1792 of 4096 elapsed 218.3
row 2048 of 4096 elapsed 322.5
row 2304 of 4096 elapsed 419.1
row 2560 of 4096 elapsed 531.3
row 2816 of 4096 elapsed 665.8
row 3072 of 4096 elapsed 834.1
row 3328 of 4096 elapsed 1036.8
row 3584 of 4096 elapsed 1275.2
row 3840 of 4096 elapsed 1549.7
{'lower': '0.07448098025', 'upper': '0.07448098027', 'support': 4096} 1878.38
Fri Jan  1 00:32:16 EST 2027
```

**2027-01-01T05:32:24Z** (+0:47:01) **CMD** (exit 0)

```
[wrote file .tmp/update1.py, 25 lines]
python3 .tmp/update1.py; date; tail .tmp/lean_w6.log; tail -n 2 .tmp/cert12_6.log | cut -c1-200
```
→
```
Fri Jan  1 00:32:24 EST 2027
'W6.conditional_max' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.cap' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.fiber' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.positive_redraw' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.block' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.list_hit' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.norm_J' depends on axioms: [propext, Classical.choice, Quot.sound]
'W6.lowering_J' depends on axioms: [propext, Classical.choice, Quot.sound]
row 3840 of 4096 elapsed 1549.7
{'lower': '0.07448098025', 'upper': '0.07448098027', 'support': 4096} 1878.38
```

**2027-01-01T05:32:27Z** (+0:47:04) **CMD** (exit 0)

```
cp .tmp/lean_w6.log submission/code/data/lean.txt; cat submission/code/{large_cert,hard_cert}.py; cat submission/code/certify.py
```
→
```
"""Optional large integer diagonal-dominance checks for dense 10-12 mode QR examples."""
import certify as c
from optics import *
import json,sys
from time import perf_counter
def run(m,k):
    assert m in (10,11,12) and 1<=k<=m
[… 293 lines omitted …]
    p.add_argument('--optimized',action='store_true')
    args = p.parse_args()
    if not __debug__:
        raise RuntimeError('Assertions are required')
    if args.generate:
        generate()
    main(args.pairs_only,args.optimized)
```

**2027-01-01T05:32:35Z** (+0:47:12) **CMD** (exit 0)

```
sed -n '1,175p' submission/code/optimize.py; sed -n '1,78p' submission/code/optics.py; ./files/python - [inline script, 3 lines]
cat .tmp/hard2.log | head -n 4; date
```
→
```
"""Unitary optimization. Smoothed objective for search only. The selected
m=8,nu=2,k=2,4,8 circuits are certified independently by certify.py."""
from optics import *
from scipy.optimize import minimize
import multiprocessing as mp
import json
import argparse
[… 195 lines omitted …]
        for i in range(len(p)):
{'m': 12, 'k': 1, 'nu': 0.2, 'eta': 1e-08, 'nit': 120, 'selected': {'seed': 656011700, 'smoothed': 0.06538716935512745, 'initial': 0.1048266154366555, 'steps': 120, 'evals': 177, 'message': 'STOP: TOTAL NO. OF ITERATIONS …
all exact input bounds 12 2 40.76 2.4068091716431952e-48
diagnostic gap (0.037786139816094466, 1.5304324530850464e-12)
row 0 of 4096 elapsed 0.0
row 256 of 4096 elapsed 0.8
Fri Jan  1 00:32:35 EST 2027
```

**2027-01-01T05:33:13Z** (+0:47:50) **CMD** (exit 0)

```
sed -i 's/ACC = 10\*\*11$/ACC = 10**11\nV_BITS = 53/;s/round(t\*2\*\*53)/round(t*2**V_BITS)/' submission/code/certify.py
[wrote file submission/code/weak_cert.py, 80 lines]
export PYTHONDONTWRITEBYTECODE=1
time ./files/python submission/code/weak_cert.py generate; head -n6 submission/code/data/weak_input.json; date
```
→
```
real	0m10.724s
{
 "seed": 656011700,
 "intensities": [
  214559749790263251911823689718654818631349698560,
  2484783045911775480683109964594803194827900977152,
  739683223607652489617320552075102611395533864960,
Fri Jan  1 00:33:13 EST 2027
```

**2027-01-01T05:33:31Z** (+0:48:08) **MSG**

> The first 4,096-state check certified a gap between 0.07448098025 and 0.07448098027. I’m also checking a weak single-squeezer example twice, with and without the optimizer’s probability floor. The preliminary gaps differ by about 40%, so this matters for interpreting the search.

**2027-01-01T05:35:30Z** (+0:50:07) **MSG**

> The list argument also covers a selector that decides when to stop reading a circuit-independent sequence. I’ll include the truncation proof and spell out why a circuit-independent random seed alone doesn’t put a sampler in this class.

**2027-01-01T05:35:38Z** (+0:50:15) **CMD** (exit 0)

```
[wrote file .tmp/example.py, 54 lines]
python3 .tmp/example.py
export PYTHONDONTWRITEBYTECODE=1; time ./files/python submission/code/sector_exact.py >.tmp/sectors-final.txt && cp .tmp/sectors-final.txt submission/code/data/sectors.txt; head -n2 .tmp/sectors-final.txt; date
```
→
```
real	0m7.873s
m=2 k=1 n=2 example | event masses 18/125 24/125 360/2197 | normalized weights 81,288,256 over 625 | equality TV 81/625
m=1..5 k=1..m n=0,2,...,10 tanh(r)=3/5,4/5,12/13
Fri Jan  1 00:35:38 EST 2027
```

**2027-01-01T05:36:11Z** (+0:50:48) **CMD** (exit 0)

```
python3 - [inline script, 5 lines]
[wrote file .tmp/rebuild.sh, 20 lines]
bash .tmp/rebuild.sh
```
→
```
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "local_gap.aux" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/tex/local_gap.aux` (1.39 KiB)
note: Writing `.tmp/tex/local_gap.log` (13.66 KiB)
note: Not writing `local_gap.out`: it would be empty.
[… 14 lines omitted …]
\newlabel{thm:gap}{{7}{22}{F12(a,b) and S1, local chain}{theorem.7}{}}
\newlabel{lem:S1}{{7}{22}{F12(a,b) and S1, local chain}{theorem.7}{}}
\newlabel{eq:nbhd}{{D4}{23}{}{equation.D.4}{}}
\newlabel{thm:transition}{{9}{33}{Statistical transition and scope of the list bound}{theorem.9}{}}
Pages:           102
Fri Jan  1 00:36:11 EST 2027
[1 line(s) removed]
```

**2027-01-01T05:36:18Z** (+0:50:55) **CMD** (exit 0)

```
date; tail -n2 .tmp/{cert12_12,replay}.log; grep -iE 'overfull|undefined|multiply|Missing|Error:' .tmp/tex/{writeup,local_gap}.log .tmp/integrated-final.log "$(cat .tmp/lastpath)/main.log" || true; python3 - [inline script, 5 lines]
```
→
```
Fri Jan  1 00:36:18 EST 2027
==> .tmp/cert12_12.log <==
row 3584 of 4096 elapsed 1152.4
row 3840 of 4096 elapsed 1422.7
==> .tmp/replay.log <==
Fri Jan  1 00:35:19 EST 2027
writeup 1 38 Fixed photon totals, a local spectral gap and the co 4 · 2−bν ≤ ℓ,     m2−2bν ≤ τ 2 ℓ/2,       2m 2−bin ≤ τ 2 /[64(2 + u)
[… 15 lines omitted …]
writeup 17 49 For search only we mixed in uniform mass 10−9 at the Schmidt operation scaled positively. The summand of the pair matrix
writeup 18 55 p tests or the full paper.
local_gap 1 49 A spectral gap for local sampling of threshold recor 2
local_gap 2 54 In particular one can use Gr throughout. The display (unitaries on each symmetric tensor power) give the claim in ﬁnite d
local_gap 3 48 The normalized joint b-vacuum has series proportiona is tr(F ∗ F )kgx k2 + kF bgx k2 . This estimate does not cost the nu
local_gap 4 54 ∫ is at most d− =                        2
local_gap 5 38 ∑ vacuum sector is a singleton at every size.
```

**2027-01-01T05:36:45Z** (+0:51:22) **CMD** (exit 0)

```
date; tail -n 6 .tmp/replay.log; tail -n 1 .tmp/{cert12_12,hard2,hard12,weak_true,weak_floor}.log; cat .tmp/testlean.sh
```
→
```
Fri Jan  1 00:36:45 EST 2027
Fri Jan  1 00:36:23 EST 2027
real	0m19.341s
Fri Jan  1 00:36:42 EST 2027
==> .tmp/cert12_12.log <==
row 3840 of 4096 elapsed 1422.7
==> .tmp/hard2.log <==
[… 6 lines omitted …]
row 1792 of 4096 elapsed 174.8
set -e
cp submission/code/W6.lean .tmp/lean/W6.lean
source <path>
export LEAN_NUM_THREADS=1
cd .tmp/lean
time lake env lean W6.lean > ../lean_w6.log 2>&1
```

**2027-01-01T05:36:58Z** (+0:51:35) **CMD** (exit 0)

```
python3 - [inline script, 3 lines]
[wrote file .tmp/clean.sh, 24 lines]
bash .tmp/clean.sh > .tmp/replay.log 2>&1; cat .tmp/replay.log
```
→
```
Fri Jan  1 00:34:18 EST 2027
real	0m7.965s
{'k': 2, 'case': 'pairs', 'rayleigh': '15388071057446433431872048227548717/245026729491069229791712588692909180', 'lower': '0.06147843374', 'upper': '0.06147843376', 'support': 226}
{'k': 4, 'case': 'pairs', 'rayleigh': '1093554425262792658696259/15783638360555099420040600', 'lower': '0.06706412996', 'upper': '0.06706412998', 'support': 100}
{'k': 8, 'case': 'pairs', 'rayleigh': '1/8', 'lower': '0.12499999999', 'upper': '0.12500000001', 'support': 16}
{'k': 2, 'case': 'review1', 'lower': '0.08864710032', 'upper': '0.08864710034', 'support': 256}
{'k': 2, 'case': 'review2', 'lower': '0.09283002439', 'upper': '0.09283002441', 'support': 256}
[… 15 lines omitted …]
real	1m4.138s
Fri Jan  1 00:36:23 EST 2027
real	0m19.341s
Fri Jan  1 00:36:42 EST 2027
real	0m15.520s
Fri Jan  1 00:36:58 EST 2027
CLEAN VERIFICATION COMPLETE
```

**2027-01-01T05:37:17Z** (+0:51:54) **MSG**

> I found a way to recover the uncapped \(O(\sqrt m)\) Haar-mean guarantee too. A tiny dyadic chance of returning a fallback hit prevents infinite waits on exceptional circuits and fits inside the TV budget. I’ll include that variant and a finite-string counterexample showing why the unmodified sampler still needs a cap for this guarantee.

**2027-01-01T05:37:17Z** (+0:51:54) **CMD** (exit 0)

```
[wrote file .tmp/uncapped.py, 33 lines]
python3 .tmp/uncapped.py; date; tail -n 4 .tmp/replay.log; tail -n2 .tmp/cert12_12.log; tail -n2 .tmp/hard2.log
```
→
```
Fri Jan  1 00:37:17 EST 2027
Fri Jan  1 00:36:58 EST 2027
CLEAN VERIFICATION COMPLETE
row 3584 of 4096 elapsed 1152.4
row 3840 of 4096 elapsed 1422.7
row 2816 of 4096 elapsed 861.8
row 3072 of 4096 elapsed 1110.1
```

**2027-01-01T05:37:49Z** (+0:52:26) **CMD** (exit 0)

```
sed -i 's#.tmp/tex/\*.log#.tmp/tex/{writeup,local_gap}.log#' .tmp/rebuild.sh
bash .tmp/rebuild.sh >.tmp/build-next.log 2>&1; tail -n 16 .tmp/build-next.log
```
→
```
note: Running TeX ...
note: Rerunning TeX because "writeup.aux" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/tex/writeup.aux` (4.38 KiB)
note: Writing `.tmp/tex/writeup.log` (13.86 KiB)
note: Writing `.tmp/tex/writeup.out` (2.21 KiB)
note: Writing `.tmp/tex/writeup.pdf` (181.11 KiB)
[… 2 lines omitted …]
\newlabel{thm:gap}{{7}{23}{F12(a,b) and S1, local chain}{theorem.7}{}}
\newlabel{lem:S1}{{7}{23}{F12(a,b) and S1, local chain}{theorem.7}{}}
\newlabel{eq:nbhd}{{D4}{23}{}{equation.D.4}{}}
\newlabel{thm:transition}{{9}{33}{Statistical transition and scope of the list bound}{theorem.9}{}}
Pages:           102
Fri Jan  1 00:37:49 EST 2027
[1 line(s) removed]
```

**2027-01-01T05:38:27Z** (+0:53:04) **MSG**

> A clean scratch replay reproduced the eight-mode certificates, the 1,086-case sweep and the optical diagnostics. Both random 12-mode certificates passed. I’ll now use the symmetry of an evenly split squeezer to check the smallest gap in the sweep independently, with rational arithmetic and no floating-point eigensolver.

**2027-01-01T05:39:48Z** (+0:54:25) **CMD** (exit 0)

```
[wrote file submission/code/levels.py, 160 lines]
time python3 submission/code/levels.py >.tmp/levels.log 2>&1; cat .tmp/levels.log; date
```
→
```
real	0m30.783s
11 product circuits at mean 3 checked against exact spectrum
m 2 nu=1000 bracket ['0.534724726995', '0.534724726996']
m 3 nu=1000 bracket ['0.132796910182', '0.132796910183']
m 4 nu=1000 bracket ['0.077052200776', '0.077052200777']
m 5 nu=1000 bracket ['0.047917854019', '0.047917854020']
m 6 nu=1000 bracket ['0.033071167919', '0.033071167920']
m 7 nu=1000 bracket ['0.024197814572', '0.024197814573']
m 8 nu=1000 bracket ['0.018509038998', '0.018509038999']
m 9 nu=1000 bracket ['0.014631888811', '0.014631888812']
m 10 nu=1000 bracket ['0.011869548697', '0.011869548698']
m 11 nu=1000 bracket ['0.009830127576', '0.009830127577']
m 12 nu=1000 bracket ['0.008280610762', '0.008280610763']
rational gap intervals 77 sweep comparisons 39
Fri Jan  1 00:39:48 EST 2027
```

**2027-01-01T05:39:54Z** (+0:54:31) **CMD** (exit 0)

```
python3 - [inline script, 5 lines]
date; grep -n '[Ss]ect.*5\|§5.' submission/{report.md,verdicts.md,code/README.md} | cut -c1-200
```
→
```
Counter({'0': 77})
1/1000000000000
{'m': '12', 'nu': '1/10000', 'lower': '0.102905626018', 'upper': '0.102905626019', 'negative_strings': '0'}
{'m': '12', 'nu': '1/5', 'lower': '0.088514577584', 'upper': '0.088514577585', 'negative_strings': '0'}
{'m': '12', 'nu': '1/4', 'lower': '0.085484826169', 'upper': '0.085484826170', 'negative_strings': '0'}
{'m': '12', 'nu': '2', 'lower': '0.040390944340', 'upper': '0.040390944341', 'negative_strings': '0'}
{'m': '12', 'nu': '12', 'lower': '0.017122261644', 'upper': '0.017122261645', 'negative_strings': '0'}
{'m': '12', 'nu': '25', 'lower': '0.013478002667', 'upper': '0.013478002668', 'negative_strings': '0'}
{'m': '12', 'nu': '1000', 'lower': '0.008280610762', 'upper': '0.008280610763', 'negative_strings': '0'}
Fri Jan  1 00:39:54 EST 2027
submission/report.md:55:The broader sweep covered 1,086 cases through 12 modes with no violation, including sparse support and unread modes. In 60 further settings I tested 24 optimization starts each
submission/verdicts.md:35:| `eq:finite-clicks` (new, audit only) | verified | §5.2 projects onto vacuum outside a subset and diagonalizes the compressed matrix. Inclusion and exclusion recovers the e
submission/code/README.md:22:| `sector_exact.py` | 7 s | Stdout, saved as `sectors.txt`. Two independent Gaussian-integer amplitude recurrences at $1\le k\le m\le5$, $n=0,2,\ldots,10$, and three ratio
submission/code/README.md:31:A positive-definiteness test at the lower candidate gap and a negative quadratic form at the upper candidate give the bracket. Both are checked using integers after Loewne
submission/code/README.md:33:`optics.py` contains the common proposal, symmetric transfer matrix and eigensolver. `clicks.cpp` performs paired-coordinate Schur updates in long double, then Boolean inc
```

**2027-01-01T05:40:35Z** (+0:55:12) **MSG**

> The exact symmetry check placed the smallest sweep gap between 0.008280610762 and 0.008280610763 at 12 modes and mean 1,000. It checked all symmetry sectors, including functions that distinguish masks with the same click count. All 39 overlapping cases agreed with the full-matrix calculation.

**2027-01-01T05:40:50Z** (+0:55:27) **CMD** (exit 0)

```
[wrote file .tmp/symmetric.tex, 32 lines]
python3 - [inline script, 19 lines]
date; tail -n1 .tmp/{hard*,weak*}.log; bash .tmp/rebuild.sh >.tmp/symmetric-build.log 2>&1 && tail -n12 .tmp/symmetric-build.log
```
→
```
Fri Jan  1 00:40:36 EST 2027
==> .tmp/hard12.log <==
row 3328 of 4096 elapsed 1431.0
==> .tmp/hard2.log <==
row 3328 of 4096 elapsed 1506.0
==> .tmp/weak_floor.log <==
row 2304 of 4096 elapsed 344.7
[… 7 lines omitted …]
\newlabel{thm:gap}{{7}{23}{F12(a,b) and S1, local chain}{theorem.7}{}}
\newlabel{lem:S1}{{7}{23}{F12(a,b) and S1, local chain}{theorem.7}{}}
\newlabel{eq:nbhd}{{D4}{23}{}{equation.D.4}{}}
\newlabel{thm:transition}{{9}{33}{Statistical transition and scope of the list bound}{theorem.9}{}}
Pages:           102
Fri Jan  1 00:40:50 EST 2027
[1 line(s) removed]
```

**2027-01-01T05:41:10Z** (+0:55:47) **CMD** (exit 0)

```
python3 - [inline script, 17 lines]
[appended to file progress.md, 3 lines]
date; tail -n1 .tmp/{weak*,hard*}.log; cat .tmp/tex/writeup-build.log | head -n8
```
→
```
Fri Jan  1 00:41:10 EST 2027
==> .tmp/weak_floor.log <==
row 2560 of 4096 elapsed 459.7
==> .tmp/weak_true.log <==
row 2048 of 4096 elapsed 377.5
==> .tmp/hard12.log <==
row 3328 of 4096 elapsed 1431.0
[… 3 lines omitted …]
note: Running TeX ...
note: Rerunning TeX because "writeup.aux" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/tex/writeup.pdf` (187.70 KiB)
note: Writing `.tmp/tex/writeup.log` (13.87 KiB)
note: Writing `.tmp/tex/writeup.out` (2.50 KiB)
note: Writing `.tmp/tex/writeup.aux` (4.52 KiB)
```

**2027-01-01T05:41:19Z** (+0:55:56) **CMD** (exit 0)

```
export OPENBLAS_NUM_THREADS=1
./files/python - [inline script, 5 lines]
date
```
→
```
k= 2
[[0.   0.   0.25 0.25 0.25 0.   0.25 0.  ]
 [0.   0.   0.25 0.25 0.25 0.   0.25 0.  ]
 [0.25 0.25 0.   0.   0.   0.25 0.   0.25]
 [0.25 0.25 0.   0.   0.   0.25 0.   0.25]
 [0.25 0.25 0.   0.   0.   0.25 0.   0.25]
 [0.   0.   0.25 0.25 0.25 0.   0.25 0.  ]
[… 14 lines omitted …]
 [0.      0.      0.      0.      0.70711 0.70711 0.      0.     ]
 [0.      0.      0.      0.      0.70711 0.70711 0.      0.     ]
 [0.      0.      0.70711 0.70711 0.      0.      0.      0.     ]
 [0.      0.      0.70711 0.70711 0.      0.      0.      0.     ]
 [1.      0.      0.      0.      0.      0.      0.      0.     ]
 [0.      1.      0.      0.      0.      0.      0.      0.     ]]
Fri Jan  1 00:41:19 EST 2027
```

**2027-01-01T05:41:47Z** (+0:56:24) **CMD** (exit 0)

```
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="$PWD/submission/code"; ./files/python - [inline script, 20 lines]
date; tail -n1 .tmp/{hard*,weak*}.log
```
→
```
1 40
{'lower': '0.11677377854', 'upper': '0.11677377856', 'support': 40}
581/3960 0.14671717171717172
Fri Jan  1 00:41:47 EST 2027
==> .tmp/hard12.log <==
row 3328 of 4096 elapsed 1431.0
==> .tmp/hard2.log <==
row 3328 of 4096 elapsed 1506.0
==> .tmp/weak_floor.log <==
row 2560 of 4096 elapsed 459.7
==> .tmp/weak_true.log <==
row 2048 of 4096 elapsed 377.5
```

**2027-01-01T05:42:35Z** (+0:57:12) **MSG**

> The optimized eight-mode circuits have simple counterparts. At full filling, mixing one leg from each of two pairs on a balanced beam splitter reproduces the optimized gap to ten digits. I’ll check that circuit and the two lower-filling examples with exact characteristic polynomials.

**2027-01-01T05:42:37Z** (+0:57:14) **CMD** (exit 0)

```
[wrote file submission/code/polynomial.py, 121 lines]
export PYTHONDONTWRITEBYTECODE=1; time ./files/python submission/code/polynomial.py >.tmp/poly.log 2>&1; cat .tmp/poly.log; date
```
→
```
real	0m1.859s
2 split 226 0.06147843374 0.06147843376 degree 10
[86612386257136927007449984207002009600, -556999651402279550636866687574820782080, 1569382898980439057288830200908717817856, -2539073365956456732205069081011580182528, 2595830350939143041086363040033090448640, -173738746 …
4 split 100 0.06706412996 0.06706412998 degree 6
[18833233624596515104358400, -55719003848704083109527552, 64361667989093170624919040, -36342317272110369677925696, 10205604453002559295359880, -1268932806671597950473647, 48932956747718834679000]
8 balanced 40 0.11677377854 0.11677377856 degree 3
[10560, -11004, 3299, -252]
Fri Jan  1 00:42:37 EST 2027
```

**2027-01-01T05:42:47Z** (+0:57:24) **CMD** (exit 0)

```
python3 - [inline script, 3 lines]
tail -n1 .tmp/{weak*,hard*}.log; date
```
→
```
{'k': 8, 'case': 'balanced', 'support': 40, 'lower': '0.11677377854', 'upper': '0.11677377856', 'classes': [[0, 0], [1, 1], [1, 2], [2, 2]], 'kernel': [['7/8', '1/8', '0', '0'], ['1/16', '347/528', '17/66', '1/44'], ['0' …
==> .tmp/weak_floor.log <==
row 2560 of 4096 elapsed 459.7
==> .tmp/weak_true.log <==
row 2048 of 4096 elapsed 377.5
==> .tmp/hard12.log <==
row 3328 of 4096 elapsed 1431.0
==> .tmp/hard2.log <==
row 3328 of 4096 elapsed 1506.0
Fri Jan  1 00:42:47 EST 2027
```

**2027-01-01T05:43:29Z** (+0:58:06) **CMD** (exit 0)

```
date; tail -n 1 .tmp/{weak*,hard*}.log; head -n 16 .tmp/poly-build.log; tail -n 5 .tmp/tex/writeup.log; du -sh .
```
→
```
Fri Jan  1 00:43:28 EST 2027
==> .tmp/weak_floor.log <==
row 2816 of 4096 elapsed 590.8
==> .tmp/weak_true.log <==
row 2048 of 4096 elapsed 377.5
==> .tmp/hard12.log <==
row 3328 of 4096 elapsed 1431.0
[… 17 lines omitted …]
note: Writing `.tmp/tex/writeup.out` (2.50 KiB)
[14] [15] [16] [17] [18] [19] [20] [21] (writeup.aux)
Package rerunfilecheck Info: File `writeup.out' has not changed.
(rerunfilecheck)             Checksum: AC1BD96109851F2E0895AE24A94458E2;2556.
 )
Output written on writeup.xdv (21 pages, 140624 bytes).
111M	.
```

**2027-01-01T05:43:32Z** (+0:58:09) **CMD** (exit 0)

```
[wrote file .tmp/poly.tex, 27 lines]
[wrote file .tmp/docpoly.py, 21 lines]
python3 .tmp/docpoly.py; bash .tmp/rebuild.sh >.tmp/poly-build.log 2>&1; tail -n18 .tmp/poly-build.log
```
→
```
Pages:           5
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "writeup.out" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/tex/writeup.aux` (4.52 KiB)
note: Writing `.tmp/tex/writeup.log` (13.87 KiB)
[… 4 lines omitted …]
\newlabel{thm:gap}{{7}{23}{F12(a,b) and S1, local chain}{theorem.7}{}}
\newlabel{lem:S1}{{7}{23}{F12(a,b) and S1, local chain}{theorem.7}{}}
\newlabel{eq:nbhd}{{D4}{23}{}{equation.D.4}{}}
\newlabel{thm:transition}{{9}{33}{Statistical transition and scope of the list bound}{theorem.9}{}}
Pages:           102
Fri Jan  1 00:43:32 EST 2027
[1 line(s) removed]
```

**2027-01-01T05:44:10Z** (+0:58:47) **CMD** (exit 0)

```
date; tail -n 1 .tmp/{hard*,weak*,regenerate}.log; git status --short; grep -iw 'update\|pending\|running\|failed\|timing' submission/{report.md,verdicts.md,writeup.tex,code/README.md,paper_changes.md} | cut -c1-270; python3 - [inline scrip …
```
→
```
Fri Jan  1 00:44:10 EST 2027
==> .tmp/hard12.log <==
row 3328 of 4096 elapsed 1431.0
==> .tmp/hard2.log <==
row 3328 of 4096 elapsed 1506.0
==> .tmp/weak_floor.log <==
row 2816 of 4096 elapsed 590.8
[… 6 lines omitted …]
?? report.md
?? submission/
submission/writeup.tex:represents $z\mapsto B\bar z$. The diagonalization in Section~2 proves $\det(I-M_B)=\det(I-B^*B)$. With integer scale $Q$, truncate the entries of $QM_B$ toward zero by integer square roots using $ …
submission/code/README.md:The first three Python commands also work without compiling C++. Local wall times are approximate and contention dependent. The scripts limit BLAS to one thread per process. Running the commands …
submission/paper_changes.md:| 4 | `main.tex:67`, proof status | Replace the count of three Lean lemmas by the scope statement “Lean checks cover selected signs, normalization, conditioning, optical integrals, local updat …
submission/paper_changes.md:| 8 | `main.tex:284`, local equilibration | Keep the update and the S3 sentence. Replace the reversibility and order-of-gap sentences by the local statement below. | Promotes a uniform analyti …
{(8, 1, 0.2): (0.14309617580816925, 0.09465690669705329), (10, 1, 0.2): (0.11159178812809012, 0.07737836391388309), (12, 1, 0.2): (0.10894838267906759, 0.06538716935512745)}
```

**2027-01-01T05:44:55Z** (+0:59:32) **MSG**

> The three structured examples passed the polynomial checks. The full-filling gap is the unique root of \(10560x^3-11004x^2+3299x-252\) in \((0.11677377854,0.11677377856)\). I’ve started a fresh replay of the searches and short checks from source while the four long integer tests finish.

**2027-01-01T05:44:56Z** (+0:59:33) **CMD** (exit 0)

```
[wrote file .tmp/replaydocs.py, 34 lines]
python3 .tmp/replaydocs.py; date; tail -n1 .tmp/{hard*,weak*,regenerate}.log; grep -n 'replacing.*length\|binary counts' submission/writeup.tex | cut -c1-300
[wrote file .tmp/rootcopy.py, 5 lines]
sed -i 's#cp submission/report.md report.md#python3 .tmp/rootcopy.py#' .tmp/rebuild.sh
python3 .tmp/rootcopy.py
[1 line(s) removed]
```
→
```
Fri Jan  1 00:44:55 EST 2027
==> .tmp/hard12.log <==
row 3584 of 4096 elapsed 1781.6
==> .tmp/hard2.log <==
row 3328 of 4096 elapsed 1506.0
==> .tmp/weak_floor.log <==
row 2816 of 4096 elapsed 590.8
==> .tmp/weak_true.log <==
row 2304 of 4096 elapsed 604.5
==> .tmp/regenerate.log <==
.tmp/w6-replay-XStlP5
71:Fix $0<\alpha\le1$, $\rho>0$, $D\ge0$, $a\ge0$, $c>0$. At each $m\ge1$ supply binary counts $k=\lceil\alpha m\rceil$ and even $n_*\ge0$ with $|n_*-\rho m|\le D$, chosen before the circuit. Use dyadic tolerances $\epsi …
212:For the earlier informative sizes enumerate occupations at $n_*$ directly. For a circuit reading with operator error $s\le 2m\,2^{-b_{\rm in}}\le\epsilon\delta/[64(n_*+1)]$ the error in the image of the normalized in …
429:The first inequality uses actual membership on each run. The second uses independence of the list from $U$ and nonnegative summation. More generally, replacing $\E[\text{length}]$ here and in \eqref{eq:list-low} by $ …
[1 line(s) removed]
```

**2027-01-01T05:45:05Z** (+0:59:42) **CMD** (exit 0)

```
python3 - [inline script, 5 lines]
date; ps -C python -o nlwp,pcpu,rss,etime | tail -12
tail -n1 .tmp/{hard*,weak*,regenerate}.log
```
→
```
forms 27 dict_keys(['kind', 'd', 'k', 'nu', 'observed', 'seed', 'max_per_click', 'limit', 'max_stay_over_mpi'])
{'kind': 'Haar', 'd': 4, 'k': 1, 'nu': 0.25, 'observed': 4, 'seed': 97001, 'max_per_click': 2.114209043837984, 'limit': 4.331138830084189, 'max_stay_over_mpi': 0.5260568851741384}
optim 3 dict_keys(['m', 'k', 'nu', 'eta', 'nit', 'selected', 'ns', 'gap', 'residual', 'min_p', 'draft', 'improved', 'unitarity', 'all'])
{'m': 8, 'k': 2, 'nu': 2.0, 'eta': 1e-09, 'nit': 250, 'selected': {'seed': 1638028, 'smoothed': 0.06147843380438467, 'initial': 0.08944824400782048, 'steps': 15, 'evals': 16, 'message': 'CONVERGENCE: NORM OF PROJECTED GR …
haar 3 dict_keys(['k', 'seed', 'n', 'target', 'best_index', 'best', 'max_residual', 'min_p', 'below', 'rounded_hits', 'triple_hits', 'matches', 'quantiles'])
{'k': 2, 'seed': 20261233, 'n': 32768, 'target': 0.08865, 'best_index': 16002, 'best': {'gap': 0.06928915551864012, 'residual': 7.052346983626437e-16, 'support': 256, 'min_p': 2.760501137557202e-06, 'mpdiff': 3.469446951 …
certified 18 dict_keys(['k', 'case', 'rayleigh', 'lower', 'upper', 'support'])
[… 16 lines omitted …]
row 3328 of 4096 elapsed 1506.0
==> .tmp/weak_floor.log <==
row 2816 of 4096 elapsed 590.8
==> .tmp/weak_true.log <==
row 2304 of 4096 elapsed 604.5
==> .tmp/regenerate.log <==
.tmp/w6-replay-XStlP5
```

**2027-01-01T05:45:15Z** (+0:59:52) **CMD** (exit 0)

```
python3 - [inline script, 8 lines]
date
```
→
```
[(8, None), (8, None)]
sweep {'kind': 'split', 'd': '12', 'k': '1', 'nu': '1000.0', 'seed': '1489710348', 'measured': '12', 'support': '4096', 'unreachable': '0', 'min_p': '9.258126193501243e-06', 'precision': 'longdouble', 'gap': '0.008280610 …
sparse 219 unr 149 unread 66
haar [(2, 0.09028328976646599), (4, 0.11046439369820338), (8, 0.1567503286862642)]
forms 0.5467462673561689 1.1296181273332773
Fri Jan  1 00:45:15 EST 2027
```

**2027-01-01T05:46:02Z** (+1:00:39) **CMD** (exit 0)

```
[wrote file submission/code/summary.py, 105 lines]
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="$PWD/submission/code"
python3 -c "import summary; summary.review(); summary.sweep(); summary.extended()"; date; tail -n1 .tmp/{hard*,weak*,regenerate}.log
```
→
```
m=8, nu=2. Trial centers, winning index, batch median and minimum, structured and optimized
2 0.08864710033 0.09283002440 0.08971031259 1 0.09028 0.06928915552 0.06147843375 0.06147843375
4 0.10614095725 0.11392922797 0.12132898488 1 0.11046 0.09578493351 0.06706412997 0.06706412997
8 0.15603722106 0.15971790718 0.15593271772 3 0.15675 0.14280328299 0.12500000000 0.11677377855
old and new rational-choice bounds 2.5042503310324462e-09 0.0024509803921568627
total, sparse, zero auxiliary columns, unread 1086 219 149 66
max residual 2.776129157755865e-12 smallest reported split 12 1000.0 0.008280610762346985
[… 12 lines omitted …]
row 3328 of 4096 elapsed 1506.0
==> .tmp/weak_floor.log <==
row 2816 of 4096 elapsed 590.8
==> .tmp/weak_true.log <==
row 2304 of 4096 elapsed 604.5
==> .tmp/regenerate.log <==
.tmp/w6-replay-XStlP5
```

**2027-01-01T05:46:14Z** (+1:00:51) **MSG**

> The saved-data check confirms three material discrepancies between the smoothed and true optimization objectives. All three occur with one weak squeezer. The dedicated rank-one searches agree with the exact uniform-split brackets. I’ll let the remaining integer calculations and the fresh replay run.

**2027-01-01T05:51:22Z** (+1:05:59) **CMD** (exit 0)

```
d="$(head -n1 .tmp/regenerate.log)"; diff -u submission/code/data/optim.json "$d"/data/optim.json | head -n 75; cat submission/code/optics.py | sed -n '88,160p'; date
```
→
```
--- submission/code/data/optim.json	2026-12-31 23:57:17.570258347 -0500
+++ .tmp/w6-replay-XStlP5/data/optim.json	2027-01-01 00:50:51.253817502 -0500
@@ -15,6 +15,7 @@
    "gradinf": 8.031403302827256e-10
   },
   "ns": 64,
+  "digits": 80,
[… 81 lines omitted …]
                mpdiff=mpdiff)
def bounds(m,nu):
    e = (np.sqrt(1+nu)+np.sqrt(nu))**2
    c1 = 40*e+1
    cr = 8*c1*c1
    return (1/(2*e*(2*cr+1)*m),1/(17*(1+nu)*m))
Fri Jan  1 00:51:22 EST 2027
```

**2027-01-01T05:51:50Z** (+1:06:27) **MSG**

> The fresh replay reproduced the review scan, Haar batches and optimized circuit matrices byte for byte. It also exposed a missing precision field in the older optimization summary. I restored the recorded 80-digit precision and verified that every numerical value was unchanged.

**2027-01-01T05:51:50Z** (+1:06:27) **CMD** (exit 0)

```
python3 - [inline script, 7 lines]
date; tail -n2 .tmp/hard12.log; ls -l submission/code | tail -n23; ls -la submission/
```
→
```
Fri Jan  1 00:51:50 EST 2027
row 3328 of 4096 elapsed 1431.0
row 3584 of 4096 elapsed 1781.6
-rw-r--r-- 1 14476 Jan  1 00:51 README.md
-rw-r--r-- 1 9813 Jan  1 00:31 W6.lean
drwxr-xr-x 2 7 Jan  1 00:15 __pycache__
-rw-r--r-- 1 9239 Jan  1 00:33 certify.py
[… 24 lines omitted …]
-rw-r--r-- 1 18633 Jan  1 00:43 local_gap.tex
-rw-r--r-- 1 9932 Jan  1 00:35 paper_changes.md
-rw-r--r-- 1 11567 Jan  1 00:43 report.md
-rw-r--r-- 1 1940 Jan  1 00:26 result.json
-rw-r--r-- 1 10232 Jan  1 00:40 verdicts.md
-rw-r--r-- 1 197658 Jan  1 00:43 writeup.pdf
-rw-r--r-- 1 76120 Jan  1 00:44 writeup.tex
```

**2027-01-01T06:03:10Z** (+1:17:47) **CMD** (exit 0)

```
date; time ./files/python submission/code/hard_cert.py 12 >.tmp/hard12.log 2>&1; tail -5 .tmp/hard12.log; date
```
→
```
Fri Jan  1 00:13:38 EST 2027
real	49m32.691s
row 3072 of 4096 elapsed 1126.6
row 3328 of 4096 elapsed 1431.0
row 3584 of 4096 elapsed 1781.6
row 3840 of 4096 elapsed 2279.7
{'lower': '0.07935355477', 'upper': '0.07935355479', 'support': 4096} 2964.1
Fri Jan  1 01:03:10 EST 2027
```

**2027-01-01T06:03:25Z** (+1:18:02) **MSG**

> The optimized 12-input circuit passed the full 4,096-state certificate. Its gap lies between 0.07935355477 and 0.07935355479, even though some masks have probability below \(10^{-52}\). The two-input example and both weak-squeezer checks are still running.

**2027-01-01T06:04:25Z** (+1:19:02) **CMD** (exit 0)

```
python3 - [inline script, 10 lines]
bash .tmp/rebuild.sh >.tmp/rebuild-v3.log 2>&1; tail -n 20 .tmp/rebuild-v3.log; date
```
→
```
note: Writing `.tmp/tex/local_gap.aux` (1.39 KiB)
note: Not writing `local_gap.out`: it would be empty.
Pages:           6
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "writeup.aux" changed ...
note: Running xdvipdfmx ...
[… 7 lines omitted …]
\newlabel{lem:S1}{{7}{23}{F12(a,b) and S1, local chain}{theorem.7}{}}
\newlabel{eq:nbhd}{{D4}{23}{}{equation.D.4}{}}
\newlabel{thm:transition}{{9}{34}{Statistical transition and scope of the list bound}{theorem.9}{}}
Pages:           103
Fri Jan  1 01:04:25 EST 2027
Fri Jan  1 01:04:25 EST 2027
[1 line(s) removed]
```

**2027-01-01T06:04:42Z** (+1:19:19) **CMD** (exit 0)

```
python3 - [inline script, 6 lines]
export XDG_CACHE_HOME="$PWD/.tmp/cache" XDG_CONFIG_HOME="$PWD/.tmp/config"
python3 submission/code/make_note.py
tectonic --only-cached --keep-logs --outdir .tmp/tex submission/local_gap.tex >.tmp/tex/local_gap-build.log 2>&1 && cp .tmp/tex/local_gap.pdf submission/local_gap.pdf
cat .tmp/tex/local_gap-build.log; pdfinfo submission/local_gap.pdf | grep Pages
pdftotext -layout submission/local_gap.pdf .tmp/local_gap.txt; tail -n10 .tmp/local_gap.txt; date
```
→
```
note: using only cached resource files
note: Running TeX ...
warning: local_gap.tex:120: Underfull \hbox (badness 1147) in paragraph at lines 119--120
note: Rerunning TeX because "local_gap.aux" changed ...
warning: local_gap.tex:120: Underfull \hbox (badness 1147) in paragraph at lines 119--120
warning: warnings were issued by the TeX engine; use --print and/or --keep-logs for details.
note: Running xdvipdfmx ...
[… 3 lines omitted …]
Pages:           5
one neighborhoods are disjoint, so both masks are absorbing. This is minimal in mode count for
reducibility on the support. For m ≤ 2 any two masks have a common possible intermediate mask
and the posterior assigns positive probability to each positive-weight predecessor. The vacuum sector
is a singleton at every size.
                                                     5
Fri Jan  1 01:04:42 EST 2027
```

**2027-01-01T06:04:50Z** (+1:19:27) **CMD** (exit 0)

```
sed -i "s/'margin=23mm'/'hmargin=25mm,vmargin=22mm'/" submission/code/make_note.py
export XDG_CACHE_HOME="$PWD/.tmp/cache" XDG_CONFIG_HOME="$PWD/.tmp/config"
python3 submission/code/make_note.py
tectonic --only-cached --keep-logs --outdir .tmp/tex submission/local_gap.tex >.tmp/tex/local_gap-build.log 2>&1 && cp .tmp/tex/local_gap.pdf submission/local_gap.pdf
cat .tmp/tex/local_gap-build.log; pdfinfo submission/local_gap.pdf | grep Pages
pdftotext -layout submission/local_gap.pdf .tmp/local_gap.txt; tail -n7 .tmp/local_gap.txt
date; tail -n2 .tmp/{weak*,hard2}.log
```
→
```
note: using only cached resource files
note: Running TeX ...
note: Rerunning TeX because "local_gap.aux" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/tex/local_gap.pdf` (77.90 KiB)
note: Writing `.tmp/tex/local_gap.log` (13.66 KiB)
note: Skipped writing 2 intermediate files (use --keep-intermediates to keep them)
[… 6 lines omitted …]
row 3840 of 4096 elapsed 1786.9
==> .tmp/weak_true.log <==
row 2816 of 4096 elapsed 1234.7
row 3072 of 4096 elapsed 1652.6
==> .tmp/hard2.log <==
row 3584 of 4096 elapsed 2053.1
row 3840 of 4096 elapsed 2684.1
```

**2027-01-01T06:05:26Z** (+1:20:03) **CMD** (exit 0)

```
sed -i '/^old=/i new.remove("#2")' .tmp/document_check.py
python3 .tmp/document_check.py; date
```
→
```
verified 29 verdict labels and 28 unique literal labels in the proof source
scratch integration paper
clean references and no overflow writeup.log
clean references and no overflow local_gap.log
clean references and no overflow main.log
page counts 21 5 103
verbatim proof blocks in all target files
Fri Jan  1 01:05:26 EST 2027
```

**2027-01-01T06:05:30Z** (+1:20:07) **MSG**

> The revised proofs compile in the paper’s RevTeX setup. I checked that all four manuscript inserts match the source verbatim, all 29 verdicts agree with `result.json`, and the standalone and integrated builds have no unresolved references or overfull boxes.

**2027-01-01T06:08:46Z** (+1:23:23) **CMD** (exit 0)

```
export PYTHONDONTWRITEBYTECODE=1; time ./files/python submission/code/weak_cert.py floor >.tmp/weak_floor.log 2>&1; tail .tmp/weak_floor.log; date
```
→
```
real	35m25.618s
row 1792 of 4096 elapsed 174.8
row 2048 of 4096 elapsed 253.5
row 2304 of 4096 elapsed 344.7
row 2560 of 4096 elapsed 459.7
row 2816 of 4096 elapsed 590.8
row 3072 of 4096 elapsed 808.1
row 3328 of 4096 elapsed 1086.6
row 3584 of 4096 elapsed 1407.4
row 3840 of 4096 elapsed 1786.9
{'lower': '0.06538716934', 'upper': '0.06538716936', 'support': 4096} 2125.14
Fri Jan  1 01:08:46 EST 2027
```

**2027-01-01T06:09:56Z** (+1:24:33) **CMD** (exit 0)

```
[wrote file submission/code/hard_cert.py, 36 lines]
time ./files/python submission/code/hard_cert.py 2 >.tmp/hard2.log 2>&1; tail -5 .tmp/hard2.log; date
```
→
```
Fri Jan  1 00:13:34 EST 2027
real	56m21.736s
row 3072 of 4096 elapsed 1110.1
row 3328 of 4096 elapsed 1506.0
row 3584 of 4096 elapsed 2053.1
row 3840 of 4096 elapsed 2684.1
{'lower': '0.03778613981', 'upper': '0.03778613983', 'support': 4096} 3379.53
Fri Jan  1 01:09:56 EST 2027
```

**2027-01-01T06:10:23Z** (+1:25:00) **MSG**

> Both optimized 12-mode circuits are now certified. The two-input example has gap \((0.03778613981,0.03778613983)\). I’m checking the smallest mask probabilities separately so the report can give rigorous ranges for those too.

**2027-01-01T06:12:03Z** (+1:26:40) **CMD** (exit 0)

```
python3 - [inline script, 33 lines]
date; export PYTHONDONTWRITEBYTECODE=1
time ./files/python submission/code/summary.py --masses > .tmp/probmins.log 2>&1 && cp .tmp/probmins.log submission/code/data/mass_intervals.txt; cat .tmp/probmins.log; date
```
→
```
Fri Jan  1 01:10:16 EST 2027
real	1m46.347s
12 modes, k=2, exact minimum probability in [2406809,2406810] * 10^(-54)
12 modes, k=12, exact minimum probability in [3865608,3865609] * 10^(-59)
12 modes, k=1, exact minimum probability in [4479939,4479940] * 10^(-70)
Fri Jan  1 01:12:03 EST 2027
```

**2027-01-01T06:12:41Z** (+1:27:18) **CMD** (exit 0)

```
[wrote file .tmp/addmins.py, 22 lines]
python3 .tmp/addmins.py
[appended to file NOTES.md, 3 lines]
[appended to file progress.md, 3 lines]
date; tail -n1 .tmp/weak_true.log; tail -n5 .tmp/regenerate.log
```
First lines of `NOTES.md` (3 lines):
```
## 01:12 EST
The k=8 optimization at mean 2 has a simple structured counterpart, four pairs with one Hadamard mixer connecting two left legs. The gap is the root of 10560x^3−11004x^2+3299x−252 in (0.11677377854,0.11677377856). polyno
```
→
```
Fri Jan  1 01:12:41 EST 2027
row 3328 of 4096 elapsed 2047.0
byte match sectors.txt
byte match polynomial.json
byte match qr_inputs.json
byte match certified.json
byte match sweep.csv
```

**2027-01-01T06:13:08Z** (+1:27:45) **CMD** (exit 0)

```
sed -i 's/Four QR checks through 12 modes and 77 permutation-invariant examples certified. Optimized 12-mode and floor sensitivity tests running./Six QR checks through 12 modes and 77 symmetric examples certified. Awaiting final weak rank-o …
date; bash .tmp/rebuild.sh > .tmp/next-build.log 2>&1 && python3 .tmp/document_check.py; tail -n15 .tmp/next-build.log; date
```
→
```
Fri Jan  1 01:12:51 EST 2027
verified 29 verdict labels and 28 unique literal labels in the proof source
scratch integration paper
clean references and no overflow writeup.log
clean references and no overflow local_gap.log
clean references and no overflow main.log
page counts 22 5 103
[… 10 lines omitted …]
\newlabel{lem:S1}{{7}{23}{F12(a,b) and S1, local chain}{theorem.7}{}}
\newlabel{eq:nbhd}{{D4}{23}{}{equation.D.4}{}}
\newlabel{thm:transition}{{9}{34}{Statistical transition and scope of the list bound}{theorem.9}{}}
Pages:           103
Fri Jan  1 01:13:07 EST 2027
Fri Jan  1 01:13:08 EST 2027
[1 line(s) removed]
```

**2027-01-01T06:13:17Z** (+1:27:54) **MSG**

> The minimum-probability calculation confirms that the weak single-squeezer example reaches about \(4.48\times10^{-64}\). The check of its true gap is still running. The full replay has also reproduced all 60 extended optimization results and the selected weak-squeezer input exactly.

**2027-01-01T06:14:29Z** (+1:29:06) **CMD** (exit 1)

```
[wrote file submission/code/replay.sh, 60 lines]
chmod +x submission/code/replay.sh
date; time bash submission/code/replay.sh --search >.tmp/regenerate.log 2>&1; result=$?; cat .tmp/regenerate.log; date; exit "$result"
```
→
```
Fri Jan  1 00:44:01 EST 2027
real	30m28.210s
.tmp/w6-replay-XStlP5
byte match scan.txt
byte match haar.json
submission/code/data/optim.json .tmp/w6-replay-XStlP5/data/optim.json differ: byte 330, line 18
different bytes optim.json. Check platform-dependent floating-point data.
[… 5 lines omitted …]
byte match qr_inputs.json
byte match certified.json
byte match sweep.csv
byte match levels.csv
byte match forms.json
byte match rankone.json
Fri Jan  1 01:14:29 EST 2027
```

**2027-01-01T06:14:34Z** (+1:29:11) **CMD** (exit 0)

```
date; tail -n 2 .tmp/weak_true.log; cat .tmp/final-replay.log; d="$(head -n1 .tmp/regenerate.log)"; for p in "$d"/data/*; do cmp "submission/code/data/$(basename "$p")" "$p" || exit 1; done; echo 'All currently submitted files generated by  …
```
→
```
Fri Jan  1 01:14:34 EST 2027
row 3328 of 4096 elapsed 2047.0
row 3584 of 4096 elapsed 2452.0
.tmp/w6-replay-NatUbC
byte match scan.txt
All currently submitted files generated by first scratch replay match
1.2M	submission
70M	.tmp
```

**2027-01-01T06:29:18Z** (+1:43:55) **CMD** (exit 0)

```
export PYTHONDONTWRITEBYTECODE=1; time ./files/python submission/code/weak_cert.py true >.tmp/weak_true.log 2>&1; tail .tmp/weak_true.log; date
```
→
```
real	55m57.598s
row 1792 of 4096 elapsed 260.8
row 2048 of 4096 elapsed 377.5
row 2304 of 4096 elapsed 604.5
row 2560 of 4096 elapsed 888.1
row 2816 of 4096 elapsed 1234.7
row 3072 of 4096 elapsed 1652.6
row 3328 of 4096 elapsed 2047.0
row 3584 of 4096 elapsed 2452.0
row 3840 of 4096 elapsed 2872.2
{'lower': '0.10894838267', 'upper': '0.10894838269', 'support': 4096} 3357.13
Fri Jan  1 01:29:18 EST 2027
```

**2027-01-01T06:29:25Z** (+1:44:02) **MSG**

> The last 4,096-state test passed. For the same 12-mode input, the true gap is between 0.10894838267 and 0.10894838269. Adding uniform mass \(10^{-8}\) puts it between 0.06538716934 and 0.06538716936. I’ll record both intervals and keep the artificial law separate from the optical results.

**2027-01-01T06:29:58Z** (+1:44:35) **CMD** (exit 0)

```
[wrote file .tmp/last-certificate.py, 26 lines]
python3 .tmp/last-certificate.py
date; export PYTHONDONTWRITEBYTECODE=1
python3 submission/code/summary.py >submission/code/data/summary.txt
bash .tmp/rebuild.sh >.tmp/lastbuild.log 2>&1 && python3 .tmp/document_check.py; tail -n13 .tmp/lastbuild.log; date
```
→
```
Fri Jan  1 01:29:45 EST 2027
verified 29 verdict labels and 28 unique literal labels in the proof source
scratch integration paper
clean references and no overflow writeup.log
clean references and no overflow local_gap.log
clean references and no overflow main.log
page counts 22 5 103
[… 8 lines omitted …]
\newlabel{lem:S1}{{7}{23}{F12(a,b) and S1, local chain}{theorem.7}{}}
\newlabel{eq:nbhd}{{D4}{23}{}{equation.D.4}{}}
\newlabel{thm:transition}{{9}{34}{Statistical transition and scope of the list bound}{theorem.9}{}}
Pages:           103
Fri Jan  1 01:29:58 EST 2027
Fri Jan  1 01:29:58 EST 2027
[1 line(s) removed]
```

**2027-01-01T06:30:42Z** (+1:45:19) **CMD** (exit 0)

```
[wrote file .tmp/formal_map.tex, 19 lines]
python3 - [inline script, 4 lines]
date; bash .tmp/rebuild.sh > .tmp/map-build.log 2>&1; tail -n15 .tmp/map-build.log; python3 .tmp/document_check.py
```
→
```
Fri Jan  1 01:30:31 EST 2027
note: Rerunning TeX because "writeup.aux" changed ...
note: Running xdvipdfmx ...
note: Writing `.tmp/tex/writeup.pdf` (200.96 KiB)
note: Writing `.tmp/tex/writeup.out` (2.50 KiB)
note: Writing `.tmp/tex/writeup.log` (13.88 KiB)
note: Writing `.tmp/tex/writeup.aux` (4.52 KiB)
[… 9 lines omitted …]
verified 29 verdict labels and 28 unique literal labels in the proof source
scratch integration paper
clean references and no overflow writeup.log
clean references and no overflow local_gap.log
clean references and no overflow main.log
page counts 22 5 103
verbatim proof blocks in all target files
```

**2027-01-01T06:31:37Z** (+1:46:14) **CMD** (exit 1)

```
[wrote file .tmp/final-mathlib.sh, 10 lines]
bash .tmp/final-mathlib.sh
```
→
```
Fri Jan  1 01:30:57 EST 2027
cmp: EOF on submission/code/data/lean.txt after byte 587, line 8
```

**2027-01-01T06:31:53Z** (+1:46:30) **CMD** (exit 0)

```
pdftoppm -f 22 -l 22 -r 88 -png -singlefile submission/writeup.pdf .tmp/final-formal; pdftoppm -f 1 -l 1 -r 88 -png -singlefile submission/local_gap.pdf .tmp/final-note; date; tail -n 5 .tmp/final-replay.log
```
→
```
Fri Jan  1 01:31:53 EST 2027
byte match optimized_qr.json
byte match optim_extended.json
byte match weak_input.json
byte match sectors.txt
byte match polynomial.json
```

**2027-01-01T06:31:56Z** (+1:46:33) **IMG** .tmp/final-formal.png

**2027-01-01T06:31:56Z** (+1:46:33) **IMG** .tmp/final-note.png

**2027-01-01T06:32:06Z** (+1:46:43) **CMD** (exit 0)

```
date; pdfinfo submission/local_gap.pdf | grep 'Page size'; for f in local_gap writeup; do pdftotext -bbox submission/$f.pdf .tmp/$f-bbox.xml; done
python3 - [inline script, 11 lines]
tail -n3 .tmp/final-replay.log
```
→
```
Fri Jan  1 01:32:06 EST 2027
Page size:       612 x 792 pts (letter)
local_gap [(721.016952, 728.094412, '2'), (721.225992, 728.303452, '17'), (723.481573, 733.168843, '(1'), (723.481573, 733.168843, '+'), (723.481573, 733.168843, '.'), (723.481573, 733.168843, 'G'), (723.481573, 733.1688 …
Traceback (most recent call last):
  File "<stdin>", line 3, in <module>
  File "<path>", line 1222, in parse
    tree.parse(source, parser)
  File "<path>", line 580, in parse
    self._root = parser._parse_whole(source)
xml.etree.ElementTree.ParseError: not well-formed (invalid token): line 1131, column 81
byte match qr_inputs.json
byte match certified.json
byte match sweep.csv
```

**2027-01-01T06:32:15Z** (+1:46:52) **CMD** (exit 0)

```
python3 - [inline script, 9 lines]
sed -n '1129,1133p' .tmp/writeup-bbox.xml | cat -v; date
```
→
```
local_gap 5 footer clearance min 15.594250999999986
writeup 22 footer clearance min 16.301943999999935
    <word xMin="311.940510" yMin="116.513573" xMax="320.700508" yMax="126.200843">N</word>
    <word xMin="321.895030" yMin="116.513573" xMax="324.916847" yMax="126.200843">!</word>
    <word xMin="335.232070" yMin="90.855816" xMax="343.261159" yMax="105.037631">^R</word>
    <word xMin="353.851820" yMin="101.650413" xMax="359.197273" yMax="111.337683">y</word>
    <word xMin="344.457910" yMin="116.513573" xMax="360.810633" yMax="126.200843">1+</word>
Fri Jan  1 01:32:15 EST 2027
```

**2027-01-01T06:32:21Z** (+1:46:58) **CMD** (exit 0)

```
sed -i 's/^time (cd /(cd /' .tmp/final-mathlib.sh
head -n8 .tmp/new-lean.log | cmp - submission/code/data/lean.txt
date; time bash .tmp/final-mathlib.sh
```
→
```
Fri Jan  1 01:31:45 EST 2027
Eight formal checks confirmed in a fresh template
Fri Jan  1 01:32:21 EST 2027
real	0m36.137s
```

**2027-01-01T06:32:41Z** (+1:47:18) **CMD** (exit 0)

```
python3 - [inline script, 14 lines]
find submission/code/__pycache__ -maxdepth 1 -name '*.pyc' -delete && rmdir submission/code/__pycache__
date; tail -n6 .tmp/final-replay.log; python3 .tmp/document_check.py
```
→
```
Fri Jan  1 01:32:41 EST 2027
byte match sectors.txt
byte match polynomial.json
byte match qr_inputs.json
byte match certified.json
byte match sweep.csv
byte match levels.csv
verified 29 verdict labels and 28 unique literal labels in the proof source
scratch integration paper
clean references and no overflow writeup.log
clean references and no overflow local_gap.log
clean references and no overflow main.log
page counts 22 5 103
verbatim proof blocks in all target files
[1 line(s) removed]
```

**2027-01-01T06:32:49Z** (+1:47:26) **MSG**

> All eight Lean checks reproduced in a fresh Mathlib template. The write-up now maps each one to its mathematical step. The second clean numerical replay has matched the corrected optimization summary, both circuit searches and the exact eight-mode certificates.

**2027-01-01T06:33:30Z** (+1:48:07) **CMD** (exit 0)

```
date; time bash submission/code/replay.sh --search >.tmp/final-replay.log 2>&1; result=$?; cat .tmp/final-replay.log; date; exit "$result"
```
→
```
Fri Jan  1 01:09:01 EST 2027
real	24m29.803s
.tmp/w6-replay-NatUbC
byte match scan.txt
byte match haar.json
byte match optim.json
byte match optimized_qr.json
[… 4 lines omitted …]
byte match qr_inputs.json
byte match certified.json
byte match sweep.csv
byte match levels.csv
byte match forms.json
byte match rankone.json
Fri Jan  1 01:33:30 EST 2027
```

**2027-01-01T06:33:39Z** (+1:48:16) **CMD** (exit 0)

```
date; ls -ld files/python; readlink -f files/python; head -n2 .tmp/final-replay.log; git status --short; find submission -type f -printf '%s %P\n' | sort -nr | head -n12; du -sh files/paper .tmp/cache
```
→
```
Fri Jan  1 01:33:38 EST 2027
lrwxrwxrwx 1 36 Dec 31 23:45 files/python -> <path>
<path>
.tmp/w6-replay-NatUbC
byte match scan.txt
?? NOTES.md
?? progress.md
[… 9 lines omitted …]
19196 local_gap.tex
15548 code/data/rankone.json
15396 code/README.md
12424 report.md
11437 code/data/optimized_qr.json
1.7M	files/paper
52M	.tmp/cache
```

**2027-01-01T06:36:04Z** (+1:50:41) **CMD** (exit 0)

```
date
tail -n+2 .tmp/final-replay.log >submission/code/data/search_replay.txt
python3 - [inline script, 10 lines]
python3 .tmp/rootcopy.py
[wrote file .tmp/clean-final.sh, 29 lines]
bash .tmp/clean-final.sh >.tmp/clean-final.log 2>&1; ret=$?; cat .tmp/clean-final.log; exit $ret
```
→
```
Fri Jan  1 01:33:56 EST 2027
Fri Jan  1 01:33:56 EST 2027
.tmp/check-final-HK1KuT/.tmp/w6-replay-3tifbI
byte match sectors.txt
byte match polynomial.json
byte match qr_inputs.json
[… 2 lines omitted …]
byte match levels.csv
byte match forms.json
byte match rankone.json
real	1m54.930s
PASS new job root, bytewise data and PDF text comparisons
Fri Jan  1 01:36:04 EST 2027
[2 line(s) removed]
```

**2027-01-01T06:36:19Z** (+1:50:56) **MSG**

> The clean-copy validation passed. The full replay matched all 14 saved outputs byte for byte. A separate run in a fresh job directory reproduced the PDF text for the 22-page write-up, the five-page note and the integrated manuscript.

**2027-01-01T06:36:42Z** (+1:51:19) **CMD** (exit 0)

```
date; python3 - [inline script, 6 lines]
python3 .tmp/rootcopy.py
python3 .tmp/document_check.py
python3 submission/code/summary.py | cmp - submission/code/data/summary.txt
p="$(cat .tmp/clean-final-path)"
cp submission/code/README.md "$p/submission/code/README.md"
cp submission/report.md "$p/submission/report.md"
diff -r submission "$p/submission"
root="$PWD"
[… 3 more command lines]
du -sh submission
[1 line(s) removed]
```
→
```
Fri Jan  1 01:36:42 EST 2027
verified 29 verdict labels and 28 unique literal labels in the proof source
scratch integration paper
clean references and no overflow writeup.log
clean references and no overflow local_gap.log
clean references and no overflow main.log
page counts 22 5 103
verbatim proof blocks in all target files
1.2M	submission
[2 line(s) removed]
```

**2027-01-01T06:36:54Z** (+1:51:31) **CMD** (exit 0)

```
python3 - [inline script, 13 lines]
date; du -sh .tmp submission .; git status --short; find submission -type f | wc -l; wc -l NOTES.md progress.md report.md
```
→
```
Traceback (most recent call last):
  File "<stdin>", line 8, in <module>
AssertionError: .tmp/integrated-final.log
Fri Jan  1 01:36:54 EST 2027
82M	.tmp
1.2M	submission
47M	.
[… 2 lines omitted …]
?? report.md
?? submission/
55
   40 NOTES.md
   11 progress.md
   69 report.md
  120 total
```

**2027-01-01T06:37:03Z** (+1:51:40) **CMD** (exit 0)

```
python3 - [inline script, 13 lines]
date; du -sh .tmp submission; git status --short; python3 submission/code/summary.py | cmp - submission/code/data/summary.txt
```
→
```
Cleared 19 scratch directories, preserving original data and logs.
Fri Jan  1 01:37:02 EST 2027
473K	.tmp
1.2M	submission
?? NOTES.md
?? progress.md
?? report.md
?? submission/
[1 line(s) removed]
```

**2027-01-01T06:37:08Z** (+1:51:45) **MSG**

> I’ve removed the large scratch files. I’ll keep the run open until your two-hour minimum, then make the final status check and write `STOP`.

**2027-01-01T06:46:03Z** (+2:00:40) **CMD** (exit 0)

```
date; date -d '2026-12-31 23:45:31 EST' +%s; date +%s; ls -l submission; git status --short; python3 submission/code/summary.py | cmp - submission/code/data/summary.txt files
```
→
```
Fri Jan  1 01:46:03 EST 2027
1798778731
1798785963
total 422
drwxr-xr-x 3 24 Jan  1 01:32 code
-rw-r--r-- 1 79774 Jan  1 01:30 local_gap.pdf
-rw-r--r-- 1 19196 Jan  1 01:30 local_gap.tex
[… 4 lines omitted …]
-rw-r--r-- 1 205778 Jan  1 01:30 writeup.pdf
-rw-r--r-- 1 80887 Jan  1 01:30 writeup.tex
?? NOTES.md
?? progress.md
?? report.md
?? submission/
[1 line(s) removed]
```

**2027-01-01T06:46:27Z** (+2:01:04) **MSG** (final)

> **W6 verdict: airtight within the assigned scope.** No weakening of `thm:main` is required.
>
> - **Fixed photon number.** Proved the corollary with explicit local-limit constants, sharp conditioning inequality, capped rejection and worst-case polynomial bit complexity.
> - **Local spectral gap.** Verified the original proof and obtained the stronger standalone bound
>   \[
>   \operatorname{gap}(K_\pi)\ge\frac{1}{17m(1+\sinh^2r)},
>   \]
>   including unequal squeezing strengths and unread modes.
> - **List bound.** Verified the selection threshold and its precise algorithmic scope, with extensions to joint outputs and prescribed photon totals.
>
> Exact certificates establish smaller examples.
>
> The numerical replay, eight Lean checks, LaTeX builds and clean-copy format checks passed. The joint sampler and F1/F2 remain explicit dependencies outside W6.
>
> **Deliverables:** [Report](submission/report.md) · [Replacement proofs](submission/writeup.pdf) · [Standalone gap theorem](submission/local_gap.pdf) · [Verdicts](submission/verdicts.md) · [Paper changes](submission/paper_changes.md) · [Reproduction instructions](submission/code/README.md)
>
> The original manuscript is unchanged. `STOP` was written after the two-hour minimum.
